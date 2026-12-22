"""Can one parametrized system be exported to GROMACS and OpenMM unchanged?

System: T4 lysozyme L99A with benzene (PDB 181L), ff14SB, OpenFF Sage, TIP3P.
The script parametrizes it once with OpenFF Interchange, minimizes it, and
compares the single-point energy of the same coordinates in both engines. It
also checks the protein parameters against OpenMM's own copy of ff14SB, because
a wrong force field order would give both engines the same wrong parameters.

The pass limits below were set before the first run.
"""

import json
import os
import platform
import resource
import subprocess
import sys
import time
import urllib.request
from contextlib import contextmanager
from importlib.metadata import version
from pathlib import Path

import numpy as np
import openmm
import openmm.app
from openff.interchange import Interchange
from openff.interchange.components.mdconfig import MDConfig
from openff.interchange.drivers import get_gromacs_energies, get_openmm_energies
from openff.packmol import solvate_topology
from openff.toolkit import ForceField, Molecule, Quantity, Topology
from openmm import unit
from pdbfixer import PDBFixer
from rdkit import Chem
from rdkit.Chem import AllChem

PDB_URL = "https://files.rcsb.org/download/181L.pdb"
# Later files take precedence, so ff14SB must come last to cover the protein.
FORCE_FIELD = ("openff-2.3.0.offxml", "ff14sb_off_impropers_0.0.4.offxml")

MAX_RELATIVE_ENERGY_DIFFERENCE = 1e-4
MAX_CHARGE_DIFFERENCE_E = 1e-4
MAX_RELATIVE_LJ_DIFFERENCE = 1e-4

steps: list[dict] = []


@contextmanager
def step(name):
    print(f"{name} ...", flush=True)
    start = time.perf_counter()
    yield
    record = {
        "step": name,
        "seconds": round(time.perf_counter() - start, 1),
        # Highest value so far, not the memory of this step alone.
        "peak_python_gb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6, 2),
        "peak_child_gb": round(resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1e6, 2),
    }
    steps.append(record)
    print(f"  {record}", flush=True)


def prepare_protein(source: Path, target: Path) -> None:
    fixer = PDBFixer(filename=str(source))
    fixer.removeHeterogens(keepWater=False)
    # The two unresolved C-terminal residues are left out, not modelled.
    fixer.missingResidues = {}
    fixer.findNonstandardResidues()
    assert not fixer.nonstandardResidues
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    fixer.addMissingHydrogens(7.4)
    with target.open("w") as handle:
        openmm.app.PDBFile.writeFile(fixer.topology, fixer.positions, handle, keepIds=True)


def load_benzene(source: Path) -> Molecule:
    records = [
        line
        for line in source.read_text().splitlines()
        if line.startswith("HETATM") and line[17:20] == "BNZ"
    ]
    crystal = Chem.MolFromPDBBlock("\n".join(records))
    template = Chem.MolFromSmiles("c1ccccc1")
    benzene = Chem.AddHs(AllChem.AssignBondOrdersFromTemplate(template, crystal), addCoords=True)
    assert benzene.GetNumAtoms() == 12
    molecule = Molecule.from_rdkit(benzene)
    # RDKit gives the added hydrogens no residue data, and the GROMACS export
    # rejects a molecule where only some atoms have it.
    for atom in molecule.atoms:
        atom.metadata.update(residue_name="BNZ", residue_number="1", chain_id="B")
    molecule.generate_unique_atom_names()
    molecule.name = "BNZ"
    return molecule


def name_solvent(topology: Topology) -> None:
    """Name water and ions; unnamed atoms make the exported CIF file unreadable."""
    names = {8: ("HOH", ("O", "H1", "H2")), 11: ("NA", ("NA",)), 17: ("CL", ("CL",))}
    for number, molecule in enumerate(list(topology.molecules)[2:], start=1):
        residue, atom_names = names[molecule.atom(0).atomic_number]
        for atom, atom_name in zip(molecule.atoms, atom_names, strict=True):
            atom.name = atom_name
            atom.metadata.update(residue_name=residue, residue_number=str(number), chain_id="W")


def minimize(interchange: Interchange) -> None:
    system = interchange.to_openmm_system()
    integrator = openmm.VerletIntegrator(0.001)
    context = openmm.Context(system, integrator, openmm.Platform.getPlatformByName("CPU"))
    context.setPositions(interchange.positions.to_openmm())
    openmm.LocalEnergyMinimizer.minimize(context, maxIterations=200)
    positions = context.getState(getPositions=True).getPositions(asNumpy=True)
    interchange.positions = Quantity(positions.value_in_unit(unit.nanometer), "nanometer")


def compare_energies(interchange: Interchange) -> dict:
    reports = {
        "openmm": get_openmm_energies(interchange, round_positions=8),
        "gromacs": get_gromacs_energies(interchange),
    }
    energies = {}
    for engine, report in reports.items():
        terms = {key: value.m_as("kilojoule / mole") for key, value in report.energies.items()}
        nonbonded = sum(terms.get(key, 0) for key in ("Nonbonded", "vdW", "Electrostatics"))
        torsion = terms["Torsion"] + terms.get("RBTorsion", 0)
        energies[engine] = {
            "Bond": terms["Bond"],
            "Angle": terms["Angle"],
            "Torsion": torsion,
            "Nonbonded": nonbonded,
        }
    rows = {}
    for term, reference in energies["openmm"].items():
        other = energies["gromacs"][term]
        rows[term] = {
            "openmm_kj_mol": float(reference),
            "gromacs_kj_mol": float(other),
            "difference_kj_mol": float(other - reference),
            "relative": float(abs(other - reference) / abs(reference)),
        }
    return rows


def check_protein_parameters(interchange: Interchange, pdb: Path) -> dict:
    """Compare per-atom protein parameters with OpenMM's own ff14SB."""

    def nonbonded(system, count):
        force = next(f for f in system.getForces() if isinstance(f, openmm.NonbondedForce))
        return np.array(
            [
                [
                    p.value_in_unit_system(unit.md_unit_system)
                    for p in force.getParticleParameters(i)
                ]
                for i in range(count)
            ]
        )

    structure = openmm.app.PDBFile(str(pdb))
    count = structure.topology.getNumAtoms()
    names = [f"{a.residue.name}{a.residue.id}:{a.name}" for a in structure.topology.atoms()]
    elements = [atom.element.atomic_number for atom in structure.topology.atoms()]
    protein = interchange.topology.molecule(0)
    assert [atom.atomic_number for atom in protein.atoms] == elements, "atom order differs"

    reference_ff = openmm.app.ForceField("amber14/protein.ff14SB.xml")
    reference = nonbonded(reference_ff.createSystem(structure.topology), count)
    ours = nonbonded(interchange.to_openmm_system(), count)

    charge = np.abs(ours[:, 0] - reference[:, 0])
    # Sigma has no meaning where epsilon is zero.
    active = reference[:, 2] > 0
    sigma = np.abs(ours[active, 1] / reference[active, 1] - 1)
    epsilon = np.abs(ours[active, 2] / reference[active, 2] - 1)
    worst = np.argsort(charge)[::-1][:5]
    return {
        "atoms": count,
        "max_charge_difference_e": float(charge.max()),
        "max_relative_sigma_difference": float(sigma.max()),
        "max_relative_epsilon_difference": float(epsilon.max()),
        "epsilon_zero_atoms_match": bool(np.allclose(ours[~active, 2], 0)),
        "largest_charge_differences": {names[i]: float(charge[i]) for i in worst},
    }


def strict_grompp(interchange: Interchange, folder: Path) -> dict:
    """Run grompp without -maxwarn, so no warning is hidden."""
    folder.mkdir(exist_ok=True)
    interchange.to_gromacs(prefix=str(folder / "system"))
    MDConfig.from_interchange(interchange).write_mdp_file(str(folder / "energy.mdp"))
    command = "gmx grompp -f energy.mdp -c system.gro -p system.top -o system.tpr".split()
    result = subprocess.run(command, cwd=folder, capture_output=True, text=True)
    (folder / "grompp.log").write_text(result.stderr)
    lines = result.stderr.splitlines()
    notices = [
        " ".join(part.strip() for part in lines[i : i + 6])
        for i, line in enumerate(lines)
        if line.startswith(("WARNING ", "NOTE ", "ERROR "))
    ]
    top = (folder / "system.top").read_text()
    atom_types = top.split("[ atomtypes ]")[1].split("[")[0].strip().splitlines()
    return {
        "return_code": result.returncode,
        "notices": notices,
        "atom_type_count": sum(1 for line in atom_types if line and line[0] != ";"),
        "top_size_mb": round((folder / "system.top").stat().st_size / 1e6, 1),
    }


def export_prepared(interchange: Interchange, folder: Path) -> None:
    """Write the prepared files that the mdplex dry-run scripts expect."""
    folder.mkdir(exist_ok=True)
    protein, ligand = (interchange.topology.molecule(i) for i in range(2))
    offset = protein.n_atoms
    backbone = [i for i, atom in enumerate(protein.atoms) if atom.name in ("N", "CA", "C", "O")]
    protein_heavy = [i for i, atom in enumerate(protein.atoms) if atom.atomic_number > 1]
    ligand_heavy = [i for i, atom in enumerate(ligand.atoms) if atom.atomic_number > 1]

    system = interchange.to_openmm_system()
    (folder / "system.xml").write_text(openmm.XmlSerializer.serialize(system))
    with (folder / "system.cif").open("w") as handle:
        openmm.app.PDBxFile.writeFile(
            interchange.topology.to_openmm(ensure_unique_atom_names=False),
            interchange.positions.to_openmm(),
            handle,
        )
    heavy = protein_heavy + [offset + i for i in ligand_heavy]
    (folder / "restraints.json").write_text(
        json.dumps({"backbone": backbone, "heavy-atoms": heavy})
    )

    def block(macro, atoms):
        rows = [f"{i + 1} 1 POSRES_FC POSRES_FC POSRES_FC" for i in atoms]
        return "\n".join([f"#ifdef {macro}", "[ position_restraints ]", *rows, "#endif", ""])

    interchange.to_gromacs(prefix=str(folder / "system"))
    top = folder / "system.top"
    marker = "[ moleculetype ]"
    # The protein is the first molecule type and the ligand is the second.
    head, first, second, *rest = top.read_text().split(marker)
    first += block("POSRES_BACKBONE", backbone) + block("POSRES_HEAVY_ATOMS", protein_heavy)
    second += block("POSRES_HEAVY_ATOMS", ligand_heavy)
    top.write_text(marker.join([head, first, second, *rest]))


def main() -> int:
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    raw, prepared = out / "181L.pdb", out / "protein.pdb"

    with step("download"):
        urllib.request.urlretrieve(PDB_URL, raw)
    with step("prepare protein and ligand"):
        prepare_protein(raw, prepared)
        benzene = load_benzene(raw)
        solute = Topology.from_pdb(str(prepared))
        assert solute.n_molecules == 1
        solute.add_molecule(benzene)
        # Drop the crystal cell; the solvation box is set from the padding.
        solute.box_vectors = None
    with step("solvate"):
        topology = solvate_topology(
            solute,
            nacl_conc=Quantity(0.15, "mole / liter"),
            padding=Quantity(1.0, "nanometer"),
        )
        name_solvent(topology)
    with step("parametrize"):
        interchange = Interchange.from_smirnoff(ForceField(*FORCE_FIELD), topology)
    with step("check protein parameters"):
        parameters = check_protein_parameters(interchange, prepared)
    with step("grompp without -maxwarn"):
        grompp = strict_grompp(interchange, out / "gromacs")
    with step("minimize"):
        minimize(interchange)
    with step("compare energies"):
        energies = compare_energies(interchange)

    with step("export prepared files"):
        export_prepared(interchange, out / "prepared")

    charges = interchange["Electrostatics"].charges.values()
    net_charge = float(sum(charge.m_as("elementary_charge") for charge in charges))
    checks = {
        f"{term} energy": row["relative"] <= MAX_RELATIVE_ENERGY_DIFFERENCE
        for term, row in energies.items()
    }
    checks |= {
        "protein charges": parameters["max_charge_difference_e"] <= MAX_CHARGE_DIFFERENCE_E,
        "protein sigma": parameters["max_relative_sigma_difference"] <= MAX_RELATIVE_LJ_DIFFERENCE,
        "protein epsilon": parameters["max_relative_epsilon_difference"]
        <= MAX_RELATIVE_LJ_DIFFERENCE
        and parameters["epsilon_zero_atoms_match"],
        "neutral system": abs(net_charge) < 1e-3,
        "grompp without warnings": grompp["return_code"] == 0,
    }
    gmx = subprocess.run(["gmx", "--version"], capture_output=True, text=True).stdout
    result = {
        "passed": all(checks.values()),
        "checks": checks,
        "energies": energies,
        "protein_parameters": parameters,
        "grompp": grompp,
        "system": {
            "atoms": interchange.topology.n_atoms,
            "molecules": interchange.topology.n_molecules,
            "net_charge_e": net_charge,
        },
        "steps": steps,
        "versions": {
            "python": platform.python_version(),
            "openmm": openmm.version.version,
            "gromacs": next(
                line.split(":")[1].strip()
                for line in gmx.splitlines()
                if line.startswith("GROMACS version")
            ),
            "openff-toolkit": version("openff-toolkit"),
            "openff-interchange": version("openff-interchange"),
        },
        "force_field": FORCE_FIELD,
    }
    text = json.dumps(result, indent=2)
    (out / "result.json").write_text(text)
    print(text)
    write_summary(result)
    return 0 if result["passed"] else 1


def write_summary(result: dict) -> None:
    path = os.environ.get("GITHUB_STEP_SUMMARY")
    if not path:
        return
    lines = ["| Term | OpenMM | GROMACS | Difference | Relative |", "|---|---:|---:|---:|---:|"]
    lines += [
        f"| {term} | {row['openmm_kj_mol']:.3f} | {row['gromacs_kj_mol']:.3f} "
        f"| {row['difference_kj_mol']:.3f} | {row['relative']:.1e} |"
        for term, row in result["energies"].items()
    ]
    lines += ["", "Energies in kJ/mol.", ""]
    lines += [f"- {'pass' if ok else 'FAIL'}: {name}" for name, ok in result["checks"].items()]
    with open(path, "a") as handle:
        handle.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    sys.exit(main())
