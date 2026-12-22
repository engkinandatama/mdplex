"""Build one system with PDBFixer, Packmol, and OpenFF.

Import this module only when preparing: it needs the conda environment.
"""

from __future__ import annotations

import json
import math
import random
from collections import Counter
from importlib.metadata import version
from pathlib import Path
from typing import Any

import numpy as np
import openmm
from openff.interchange import Interchange
from openff.packmol import pack_box
from openff.toolkit import ForceField, Molecule, Quantity, Topology
from openmm import app, unit
from pdbfixer import PDBFixer
from rdkit import Chem
from scipy.spatial import ConvexHull
from scipy.spatial.distance import cdist, pdist

from mdplex.config.schema import Experiment, Ligand
from mdplex.plan import SWITCH_WIDTH_NM
from mdplex.prepare import PrepareError
from mdplex.prepare.solvent import box_vectors, box_volume, composition
from mdplex.prepare.topology import add_position_restraints, sort_interactions

LIGAND_FILES = {"openff-2.3.0": "openff-2.3.0.offxml"}
PROTEIN_FILES = {"amber/ff14SB": "ff14sb_off_impropers_0.0.4.offxml"}
CATIONS = {"NaCl": ("[Na+]", "NA"), "KCl": ("[K+]", "K")}

DEFAULT_HYDROGEN_MASS = 1.007947
BACKBONE = {"N", "CA", "C", "O"}
MAX_PEPTIDE_BOND_NM = 0.2
CLASH_NM = 0.1
CONTACT_NM = 0.6
BOX_STEP_NM = 0.05


def build_system(experiment: Experiment, config_dir: Path, out: Path) -> dict[str, Any]:
    """Write the prepared files into `out` and return a summary of the system."""
    system = experiment.system
    changes: list[str] = []
    warnings: list[str] = []

    protein_file = out / "protein.pdb"
    protonation = _prepare_protein(
        config_dir / system.receptor, protein_file, system.ph, changes, warnings
    )
    solute = _load_protein(protein_file)
    protein_count = solute.n_molecules
    ligands = [_load_ligand(ligand, config_dir) for ligand in system.ligands]
    _check_poses(solute, ligands, warnings)
    for number, (ligand, molecule) in enumerate(zip(system.ligands, ligands, strict=True), 1):
        _name_molecule(molecule, ligand.name, number, "L")
        solute.add_molecule(molecule)

    topology, ions = _solvate(experiment, solute)
    interchange = _parametrize(experiment, topology, ligands)
    net_charge = round(sum(molecule.total_charge.m for molecule in topology.molecules))
    if net_charge:
        warnings.append(f"the system has a net charge of {net_charge:+d}")

    _export(experiment, interchange, protein_count, len(ligands), out)
    vectors = topology.box_vectors.m_as("nanometer")
    return {
        "atoms": topology.n_atoms,
        "protein_chains": protein_count,
        "ligands": {ligand.name: str(m.total_charge.m) for ligand, m in _pairs(system, ligands)},
        **ions,
        "net_charge": net_charge,
        "box_vectors_nm": [[round(float(x), 5) for x in row] for row in vectors],
        "protonation": protonation,
        "changes": changes,
        "warnings": warnings,
        "force_field": experiment.forcefield.model_dump(),
        "force_field_files": [
            LIGAND_FILES[experiment.forcefield.ligand],
            PROTEIN_FILES[experiment.forcefield.protein],
        ],
        "versions": {
            "openmm": openmm.version.version,
            "openff-toolkit": version("openff-toolkit"),
            "openff-interchange": version("openff-interchange"),
        },
    }


def _pairs(system: Any, ligands: list[Any]) -> Any:
    return zip(system.ligands, ligands, strict=True)


def _label(residue: Any) -> str:
    return f"{residue.chain.id}:{residue.name}{residue.id}"


def _prepare_protein(
    source: Path, target: Path, ph: float, changes: list[str], warnings: list[str]
) -> dict[str, str]:
    """Repair the receptor, write it to `target`, and return notable protonation states."""
    text = source.read_text(encoding="utf-8", errors="replace")
    if any(line.startswith("ATOM") and line[16:17].strip() for line in text.splitlines()):
        warnings.append("the receptor has alternate locations; only the first one is kept")

    # PDBFixer places new atoms at random and relaxes them. A fixed seed and one
    # deterministic thread make the same input give the same structure.
    random.seed(0)
    cpu = openmm.Platform.getPlatformByName("CPU")
    cpu.setPropertyDefaultValue("Threads", "1")
    cpu.setPropertyDefaultValue("DeterministicForces", "true")
    fixer = PDBFixer(filename=str(source), platform=cpu)
    fixer.findMissingResidues()
    chains = list(fixer.topology.chains())
    for (chain, position), names in fixer.missingResidues.items():
        if position in (0, len(list(chains[chain].residues()))):
            changes.append(
                f"left out {len(names)} unresolved terminal residue(s) of chain {chains[chain].id}"
            )
    # Terminal residues stay out. Internal gaps are caught by _check_gaps below.
    fixer.missingResidues = {}

    fixer.findNonstandardResidues()
    for residue, replacement in fixer.nonstandardResidues:
        changes.append(f"replaced {_label(residue)} with {replacement}")
    fixer.replaceNonstandardResidues()

    before = Counter(residue.name for residue in fixer.topology.residues())
    fixer.removeHeterogens(keepWater=False)
    before.subtract(residue.name for residue in fixer.topology.residues())
    removed = {name: count for name, count in sorted(before.items()) if count > 0}
    if removed:
        listing = ", ".join(f"{count} {name}" for name, count in removed.items())
        changes.append(f"removed from the receptor: {listing}")
    if not list(fixer.topology.residues()):
        raise PrepareError(f"{source} has no protein residues")

    _check_gaps(fixer.topology, fixer.positions)
    fixer.findMissingAtoms()
    for residue, atoms in fixer.missingAtoms.items():
        changes.append(f"added {', '.join(a.name for a in atoms)} to {_label(residue)}")
    for residue, atoms in fixer.missingTerminals.items():
        changes.append(f"added terminal {', '.join(atoms)} to {_label(residue)}")
    fixer.addMissingAtoms(seed=0)
    fixer.addMissingHydrogens(ph)
    warnings.append(
        f"protonation at pH {ph:g} uses standard pKa values, not the protein environment; "
        "check the residues near the ligand"
    )

    numbers = [int(residue.id) for residue in fixer.topology.residues()]
    keep_ids = min(numbers) > 0
    if not keep_ids:
        changes.append("renumbered residues from 1, because GROMACS needs positive numbers")
    with target.open("w", encoding="utf-8") as handle:
        app.PDBFile.writeFile(fixer.topology, fixer.positions, handle, keepIds=keep_ids)
    return _protonation(app.PDBFile(str(target)).topology)


def _check_gaps(topology: Any, positions: Any) -> None:
    xyz = np.array(positions.value_in_unit(unit.nanometer))
    for chain in topology.chains():
        residues = list(chain.residues())
        for first, second in zip(residues, residues[1:], strict=False):
            carbon = next((a.index for a in first.atoms() if a.name == "C"), None)
            nitrogen = next((a.index for a in second.atoms() if a.name == "N"), None)
            if carbon is None or nitrogen is None:
                raise PrepareError(f"{_label(first)} or {_label(second)} lacks backbone atoms")
            distance = float(np.linalg.norm(xyz[carbon] - xyz[nitrogen]))
            if distance > MAX_PEPTIDE_BOND_NM:
                raise PrepareError(
                    f"the chain is broken between {_label(first)} and {_label(second)} "
                    f"({distance:.2f} nm apart); model the missing residues first"
                )


def _protonation(topology: Any) -> dict[str, str]:
    """Report histidines and every acid or base that is not in its usual state."""
    states = {}
    for residue in topology.residues():
        names = {atom.name for atom in residue.atoms()}
        state = None
        if residue.name == "HIS":
            state = {(True, True): "HIP", (True, False): "HID"}.get(
                ("HD1" in names, "HE2" in names), "HIE"
            )
        elif residue.name == "ASP" and names & {"HD1", "HD2"}:
            state = "ASH"
        elif residue.name == "GLU" and names & {"HE1", "HE2"}:
            state = "GLH"
        elif residue.name == "LYS" and not {"HZ1", "HZ2", "HZ3"} <= names:
            state = "LYN"
        if state:
            states[_label(residue)] = state
    return states


def _load_protein(path: Path) -> Any:
    try:
        topology = Topology.from_pdb(str(path))
    except Exception as error:
        # The toolkit raises many error types here; all mean the protein is unsupported.
        raise PrepareError(f"OpenFF cannot read the repaired protein: {error}") from error
    # Drop the crystal cell; the solvation box is set from the padding.
    topology.box_vectors = None
    return topology


def _load_ligand(ligand: Ligand, config_dir: Path) -> Any:
    path = config_dir / ligand.file
    molecules = [m for m in Chem.SDMolSupplier(str(path), removeHs=False)]
    if len(molecules) != 1 or molecules[0] is None:
        raise PrepareError(f"{path} must hold exactly one readable molecule")
    molecule = molecules[0]
    if any(atom.GetNumImplicitHs() + atom.GetNumExplicitHs() for atom in molecule.GetAtoms()):
        raise PrepareError(f"{path} lacks hydrogens; add them at the right protonation state")
    if len(Chem.GetMolFrags(molecule)) != 1:
        raise PrepareError(f"{path} holds more than one fragment; remove salts and solvent")
    if (
        molecule.GetNumAtoms() > 3
        and np.ptp(molecule.GetConformer().GetPositions(), axis=0).max() < 0.1
    ):
        raise PrepareError(f"{path} has no 3D coordinates")
    try:
        return Molecule.from_rdkit(molecule)
    except Exception as error:
        # Undefined stereochemistry is the usual cause, and its message names the atoms.
        raise PrepareError(f"OpenFF cannot read {path}: {error}") from error


def _check_poses(protein: Any, ligands: list[Any], warnings: list[str]) -> None:
    """Catch poses that clash or were docked in another coordinate frame."""
    others = protein.get_positions().m_as("nanometer")
    for index, ligand in enumerate(ligands, start=1):
        xyz = ligand.conformers[0].m_as("nanometer")
        closest = float(cdist(xyz, others).min())
        if closest < CLASH_NM:
            raise PrepareError(
                f"ligand {index} is {closest:.3f} nm from another atom; the pose clashes"
            )
        if closest > CONTACT_NM:
            warnings.append(
                f"ligand {index} is {closest:.1f} nm from the protein; "
                "check that both files share one coordinate frame"
            )
        others = np.vstack([others, xyz])


def _name_molecule(
    molecule: Any, residue: str, number: int, chain: str, atom_names: tuple[str, ...] = ()
) -> None:
    """Give every atom a name and residue data, which both exporters need."""
    if atom_names:
        for atom, name in zip(molecule.atoms, atom_names, strict=True):
            atom.name = name
    else:
        molecule.generate_unique_atom_names()
    molecule.name = residue
    for atom in molecule.atoms:
        atom.metadata.update(residue_name=residue, residue_number=str(number), chain_id=chain)


def _solvate(experiment: Experiment, solute: Any) -> tuple[Any, dict[str, int]]:
    system = experiment.system
    salt = system.solvent.ions
    smiles, cation_name = CATIONS[salt.salt]
    water, cation, anion = (Molecule.from_smiles(s) for s in ("O", smiles, "[Cl-]"))

    xyz = solute.get_positions().m_as("nanometer")
    length = float(pdist(xyz[ConvexHull(xyz).vertices]).max())
    # Rounded up, so tiny coordinate differences between CPUs do not change the water count.
    distance = math.ceil((length + 2 * system.box.padding_nm) / BOX_STEP_NM) * BOX_STEP_NM
    vectors = box_vectors(system.box.shape, distance)

    def mass(molecule: Any) -> float:
        return float(sum(atom.mass.m_as("dalton") for atom in molecule.atoms))

    counts = composition(
        volume_nm3=box_volume(vectors),
        solute_mass=sum(mass(molecule) for molecule in solute.molecules),
        solute_charge=round(sum(molecule.total_charge.m for molecule in solute.molecules)),
        salt_mass=mass(cation) + mass(anion),
        conc_M=salt.conc_M,
        neutralize=salt.neutralize,
    )
    solute_count = solute.n_molecules
    kinds = [
        (water, counts.waters, "HOH", ("O", "H1", "H2")),
        (cation, counts.cations, cation_name, (cation_name,)),
        (anion, counts.anions, "CL", ("CL",)),
    ]
    present = [kind for kind in kinds if kind[1] > 0]
    topology = pack_box(
        [kind[0] for kind in present],
        [kind[1] for kind in present],
        solute=solute,
        box_vectors=Quantity(np.array(vectors), "nanometer"),
    )
    labels = [kind[2:] for kind in present for _ in range(kind[1])]
    solvent = list(topology.molecules)[solute_count:]
    for number, (molecule, (residue, names)) in enumerate(
        zip(solvent, labels, strict=True), start=1
    ):
        _name_molecule(molecule, residue, number, "W", names)
    return topology, {"waters": counts.waters, "cations": counts.cations, "anions": counts.anions}


def _parametrize(experiment: Experiment, topology: Any, ligands: list[Any]) -> Any:
    names = experiment.forcefield
    ligand_file, protein_file = LIGAND_FILES[names.ligand], PROTEIN_FILES[names.protein]
    # Later files take precedence, so the protein force field must come last.
    combined = ForceField(ligand_file, protein_file)
    small_molecule = ForceField(ligand_file)
    for ligand in ligands:
        _check_ligand_parameters(ligand, combined, small_molecule)

    try:
        interchange = Interchange.from_smirnoff(combined, topology)
    except Exception as error:
        # Missing parameters and failed charges raise many types; the message says which.
        raise PrepareError(f"parametrization failed: {error}") from error
    cutoff = Quantity(experiment.protocol.defaults.cutoff_nm, "nanometer")
    interchange["vdW"].cutoff = cutoff
    interchange["vdW"].switch_width = Quantity(SWITCH_WIDTH_NM, "nanometer")
    interchange["Electrostatics"].cutoff = cutoff
    return interchange


def _check_ligand_parameters(ligand: Any, combined: Any, small_molecule: Any) -> None:
    """Make sure a peptide-like ligand does not pick up protein parameters."""

    def energy(force_field: Any) -> float:
        try:
            system = force_field.create_interchange(ligand.to_topology()).to_openmm_system()
        except Exception as error:
            raise PrepareError(f"cannot parametrize {ligand.name}: {error}") from error
        context = openmm.Context(
            system, openmm.VerletIntegrator(0.001), openmm.Platform.getPlatformByName("Reference")
        )
        context.setPositions(ligand.conformers[0].to_openmm())
        state = context.getState(energy=True)
        return float(state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole))

    expected, found = energy(small_molecule), energy(combined)
    if abs(found - expected) > 1e-5 * max(1.0, abs(expected)):
        raise PrepareError(
            f"{ligand.name} matches protein force field parameters; "
            "ligands that contain amino acid residues are not supported yet"
        )


def _export(
    experiment: Experiment, interchange: Any, protein_count: int, ligand_count: int, out: Path
) -> None:
    hydrogen_mass = experiment.protocol.defaults.hydrogen_mass_da or DEFAULT_HYDROGEN_MASS
    topology = interchange.topology

    system = interchange.to_openmm_system(hydrogen_mass=hydrogen_mass)
    (out / "system.xml").write_text(openmm.XmlSerializer.serialize(system), encoding="utf-8")
    with (out / "system.cif").open("w", encoding="utf-8") as handle:
        app.PDBxFile.writeFile(
            topology.to_openmm(ensure_unique_atom_names=False),
            interchange.positions.to_openmm(),
            handle,
            keepIds=True,
        )

    molecules = list(topology.molecules)
    selections: list[dict[str, list[int]]] = []
    for index, molecule in enumerate(molecules):
        if index >= protein_count + ligand_count:
            selections.append({})
            continue
        atoms = list(enumerate(molecule.atoms))
        selection = {"heavy-atoms": [i for i, atom in atoms if atom.atomic_number > 1]}
        if index < protein_count:
            selection["backbone"] = [i for i, atom in atoms if atom.name in BACKBONE]
        selections.append(selection)

    restraints: dict[str, list[int]] = {"backbone": [], "heavy-atoms": []}
    offset = 0
    for molecule, selection in zip(molecules, selections, strict=True):
        for name, indices in selection.items():
            restraints[name] += [offset + i for i in indices]
        offset += molecule.n_atoms
    (out / "restraints.json").write_text(json.dumps(restraints), encoding="utf-8")

    # GROMACS stores each distinct molecule once and assumes all copies share its atom order.
    groups = topology.identical_molecule_groups
    for copies in groups.values():
        for index, atom_map in copies:
            if index < protein_count + ligand_count and any(a != b for a, b in atom_map.items()):
                raise PrepareError("identical molecules list their atoms in different orders")

    # Five decimals: the default of three moves atoms enough to change the energy.
    interchange.to_gromacs(prefix=str(out / "system"), decimal=5, hydrogen_mass=hydrogen_mass)
    # Interchange guesses the settings in this file; mdplex writes its own.
    (out / "system_pointenergy.mdp").unlink(missing_ok=True)
    top = out / "system.top"
    macros = [
        {"POSRES_" + name.upper().replace("-", "_"): atoms for name, atoms in selection.items()}
        for selection in (selections[index] for index in sorted(groups))
    ]
    top.write_text(
        add_position_restraints(sort_interactions(top.read_text()), macros), encoding="utf-8"
    )
