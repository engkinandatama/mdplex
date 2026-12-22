"""End-to-end check with the real chemistry stack and both engines.

System: T4 lysozyme L99A with benzene (PDB 181L). The script runs
`mdplex prepare` and `mdplex run --dry-run`, then checks that

- broken inputs are refused;
- protein parameters match OpenMM's own copy of ff14SB;
- both engines give the same energy for the same coordinates, using the
  prepared files and the .mdp settings that mdplex wrote;
- atom masses agree, which covers hydrogen mass repartitioning;
- every stage runs on both engines with its position restraints.

The runs last 0.2 ps per stage, far too short to say anything about the physics.

Usage: check.py {default,hmr} {prepare,energy,runs} FOLDER
"""

import csv
import difflib
import json
import os
import re
import subprocess
import sys
import urllib.request
from pathlib import Path

import numpy as np
import openmm
import pyedr
import yaml
from openmm import app, unit
from rdkit import Chem
from rdkit.Chem import AllChem

PDB_URL = "https://files.rcsb.org/download/181L.pdb"
KJ_MOL = unit.kilojoule_per_mole

# Set before the first run.
MAX_RELATIVE_ENERGY_DIFFERENCE = 1e-4
MAX_CHARGE_DIFFERENCE_E = 1e-4
MAX_RELATIVE_LJ_DIFFERENCE = 1e-4
MAX_MASS_DIFFERENCE_DA = 1e-3
# Wide, because 0.6 ps is too short to equilibrate. It catches runs that blow up.
TEMPERATURE_RANGE_K = (200, 400)

VARIANTS = {
    "default": {},
    "hmr": {
        "system": {"box": {"shape": "octahedron"}, "solvent": {"ions": {"salt": "KCl"}}},
        "defaults": {"timestep_fs": 4, "hydrogen_mass_da": 3},
    },
}


def check(condition: bool, message: str) -> None:
    print(f"{'pass' if condition else 'FAIL'}: {message}", flush=True)
    if not condition:
        sys.exit(1)


def write_inputs(folder: Path) -> None:
    source = folder / "181L.pdb"
    urllib.request.urlretrieve(PDB_URL, source)
    lines = source.read_text().splitlines()
    records = [line for line in lines if line.startswith("HETATM") and line[17:20] == "BNZ"]
    crystal = Chem.MolFromPDBBlock("\n".join(records))
    benzene = AllChem.AssignBondOrdersFromTemplate(Chem.MolFromSmiles("c1ccccc1"), crystal)
    Chem.MolToMolFile(benzene, str(folder / "no_hydrogens.sdf"))
    benzene = Chem.AddHs(benzene, addCoords=True)
    Chem.MolToMolFile(benzene, str(folder / "benzene.sdf"))

    gap = [x for x in lines if not (x.startswith("ATOM") and 50 <= int(x[22:26]) <= 52)]
    (folder / "gap.pdb").write_text("\n".join(gap))
    # Put the first carbon on top of a protein atom.
    target = next(x for x in lines if x.startswith("ATOM"))
    goal = np.array([float(target[i : i + 8]) for i in (30, 38, 46)])
    conformer = benzene.GetConformer()
    shifted = conformer.GetPositions() + goal - conformer.GetPositions()[0]
    for index, position in enumerate(shifted):
        conformer.SetAtomPosition(index, position.tolist())
    Chem.MolToMolFile(benzene, str(folder / "clash.sdf"))


def config(variant: dict) -> dict:
    system = {"receptor": "181L.pdb", "ligands": [{"file": "benzene.sdf", "name": "BNZ"}]}
    restrained = {"time_ns": 2e-4, "save_every_ps": 0.1}
    return {
        "schema_version": 1,
        "project": "check",
        "system": system | variant.get("system", {}),
        "engine": {"name": "openmm", "platform": "CPU"},
        "protocol": {
            "defaults": variant.get("defaults", {}),
            "stages": [
                {"stage": "minimize", "max_steps": 500},
                {"stage": "nvt", "restraints": "heavy-atoms", **restrained},
                {"stage": "npt", "restraints": "backbone", **restrained},
                {"stage": "production", **restrained},
            ],
        },
        "sweep": {"engine.name": ["openmm", "gromacs"]},
    }


def mdplex(
    folder: Path, data: dict, *command: str, output: str = "runs"
) -> subprocess.CompletedProcess:
    path = folder / "experiment.yaml"
    path.write_text(yaml.safe_dump(data, sort_keys=False))
    name, *options = command
    return subprocess.run(
        ["mdplex", name, str(path), *options, "--output", str(folder / output)],
        capture_output=True,
        text=True,
    )


def check_refusals(folder: Path) -> None:
    for key, file, message in (
        ("receptor", "gap.pdb", "the chain is broken between A:"),
        ("ligand", "no_hydrogens.sdf", "lacks hydrogens"),
        ("ligand", "clash.sdf", "the pose clashes"),
    ):
        data = config({})
        if key == "receptor":
            data["system"]["receptor"] = file
        else:
            data["system"]["ligands"][0]["file"] = file
        result = mdplex(folder, data, "prepare")
        print(result.stderr.strip())
        check(result.returncode == 1 and message in result.stderr, f"{file} is refused")


def nonbonded(system: openmm.System) -> openmm.NonbondedForce:
    return next(f for f in system.getForces() if isinstance(f, openmm.NonbondedForce))


def check_protein_parameters(prepared: Path, system: openmm.System) -> None:
    structure = app.PDBFile(str(prepared / "protein.pdb"))
    count = structure.topology.getNumAtoms()

    def table(source):
        rows = (nonbonded(source).getParticleParameters(i) for i in range(count))
        return np.array([[x.value_in_unit_system(unit.md_unit_system) for x in r] for r in rows])

    reference = table(app.ForceField("amber14/protein.ff14SB.xml").createSystem(structure.topology))
    ours = table(system)
    active = reference[:, 2] > 0
    ratio = np.abs(ours[active, 1:] / reference[active, 1:] - 1)
    check(np.abs(ours[:, 0] - reference[:, 0]).max() < MAX_CHARGE_DIFFERENCE_E, "protein charges")
    check(ratio.max() < MAX_RELATIVE_LJ_DIFFERENCE, "protein Lennard-Jones parameters")
    check(np.allclose(ours[~active, 2], 0), "protein atoms without Lennard-Jones terms")


def check_masses(prepared: Path, system: openmm.System, hydrogen_mass: float | None) -> None:
    top = (prepared / "system.top").read_text()
    atoms = re.split(r"\[ atoms \]", top)[1].split("[")[0].splitlines()
    rows = [line.split() for line in atoms if line.strip() and line.strip()[0] not in ";#"]
    gromacs = np.array([float(row[7]) for row in rows])
    masses = [system.getParticleMass(i).value_in_unit(unit.dalton) for i in range(len(rows))]
    check(np.abs(gromacs - masses).max() < MAX_MASS_DIFFERENCE_DA, "protein masses agree")
    expected = hydrogen_mass or 1.008
    check(abs(gromacs.min() - expected) < 0.01, f"the lightest atom weighs {expected} Da")


def minimized_positions(system: openmm.System, structure: app.PDBxFile) -> np.ndarray:
    context = openmm.Context(
        system, openmm.VerletIntegrator(0.001), openmm.Platform.getPlatformByName("CPU")
    )
    context.setPositions(structure.positions)
    openmm.LocalEnergyMinimizer.minimize(context, maxIterations=200)
    positions = context.getState(positions=True).getPositions(asNumpy=True)
    return np.round(positions.value_in_unit(unit.nanometer), 6)


def openmm_energies(system: openmm.System, positions: np.ndarray) -> dict[str, float]:
    kinds = {"HarmonicBondForce": "Bond", "HarmonicAngleForce": "Angle"}
    kinds |= {"PeriodicTorsionForce": "Torsion", "NonbondedForce": "Nonbonded"}
    names = [kinds.get(type(force).__name__) for force in system.getForces()]
    for index, force in enumerate(system.getForces()):
        force.setForceGroup(index)
    context = openmm.Context(
        system, openmm.VerletIntegrator(0.001), openmm.Platform.getPlatformByName("Reference")
    )
    context.setPositions(positions)
    return {
        name: context.getState(energy=True, groups={index})
        .getPotentialEnergy()
        .value_in_unit(KJ_MOL)
        for index, name in enumerate(names)
        if name
    }


def gromacs_energies(
    folder: Path, prepared: Path, mdp: Path, positions: np.ndarray
) -> dict[str, float]:
    folder.mkdir()
    lines = (prepared / "system.gro").read_text().splitlines()
    atoms = [
        line[:20] + "".join(f"{x:11.6f}" for x in xyz)
        for line, xyz in zip(lines[2:-1], positions, strict=True)
    ]
    (folder / "point.gro").write_text("\n".join([*lines[:2], *atoms, lines[-1], ""]))
    # The production settings that mdplex wrote, for zero steps from fixed coordinates.
    text = re.sub(r"(?m)^nsteps .*$", "nsteps = 0", mdp.read_text())
    (folder / "point.mdp").write_text(re.sub(r"(?m)^pcoupl .*$", "pcoupl = no", text))
    top = (prepared / "system.top").resolve()
    for command in (
        f"gmx grompp -f point.mdp -c point.gro -p {top} -o point.tpr",
        "gmx mdrun -deffnm point -nb cpu",
    ):
        subprocess.run(command.split(), cwd=folder, check=True, capture_output=True)
    terms = {
        key: float(values[0]) for key, values in pyedr.edr_to_dict(folder / "point.edr").items()
    }
    energies = {"Bond": terms["Bond"], "Angle": terms["Angle"]}
    energies["Torsion"] = sum(value for key, value in terms.items() if key.endswith("Dih."))
    energies["Nonbonded"] = terms["Potential"] - sum(energies.values())
    return energies


def check_energies(folder: Path, prepared: Path, mdp: Path, xml: str) -> list[str]:
    system = openmm.XmlSerializer.deserialize(xml)
    positions = minimized_positions(system, app.PDBxFile(str(prepared / "system.cif")))
    ours = openmm_energies(openmm.XmlSerializer.deserialize(xml), positions)
    theirs = gromacs_energies(folder / "point", prepared, mdp, positions)
    check(set(ours) == set(theirs) == {"Bond", "Angle", "Torsion", "Nonbonded"}, "all terms found")
    table = ["| Term | OpenMM | GROMACS | Difference | Relative |", "|---|---:|---:|---:|---:|"]
    for term, value in ours.items():
        difference = theirs[term] - value
        relative = abs(difference / value)
        table.append(
            f"| {term} | {value:.3f} | {theirs[term]:.3f} | {difference:.3f} | {relative:.1e} |"
        )
    print("\n".join(table), flush=True)
    for term, value in ours.items():
        relative = abs(theirs[term] / value - 1)
        check(relative < MAX_RELATIVE_ENERGY_DIFFERENCE, f"{term} energy")
    return table


def restraint_constant(stage: Path) -> float | None:
    state = openmm.XmlSerializer.deserialize((stage / "stage.xml").read_text())
    return dict(state.getParameters()).get("k")


def check_runs(project: Path) -> None:
    for run in sorted(path for path in project.iterdir() if path.name != "systems"):
        engine = json.loads((run / "run.json").read_text())["engine"]
        script = [sys.executable, "run.py"] if engine == "openmm" else ["bash", "run.sh"]
        with (run / "output.log").open("w") as log:
            code = subprocess.run(script, cwd=run, stdout=log, stderr=log).returncode
        if code:
            print((run / "output.log").read_text()[-3000:])
        check(code == 0, f"every stage runs on {engine}")

        nvt, npt, production = (run / "stages" / n for n in ("02-nvt", "03-npt", "04-production"))
        check((production / "stage.xtc").stat().st_size > 0, f"{engine} writes a trajectory")
        if engine == "openmm":
            rows = list(csv.DictReader((production / "stage.csv").open()))
            temperature = [float(row["Temperature (K)"]) for row in rows]
            constants = [restraint_constant(stage) for stage in (nvt, npt, production)]
            check(constants == [1000, 1000, None], "openmm restrains NVT and NPT only")
        else:
            energies = [pyedr.edr_to_dict(s / "stage.edr") for s in (nvt, npt, production)]
            temperature = list(energies[2]["Temperature"])
            restrained = ["Position Rest." in energy for energy in energies]
            check(restrained == [True, True, False], "gromacs restrains NVT and NPT only")
        print(f"{engine} production temperature: {[round(float(t), 1) for t in temperature]} K")
        low, high = TEMPERATURE_RANGE_K
        check(all(low < t < high for t in temperature), f"{engine} temperature is plausible")


def check_reproducible(folder: Path, data: dict, prepared: Path) -> None:
    """Prepare again from scratch and compare every file."""
    result = mdplex(folder, data, "prepare", output="again")
    check(result.returncode == 0, "mdplex prepare, second time")
    again = folder / "again" / "check" / "systems" / prepared.name
    first, second = (
        json.loads((path / "system.json").read_text())["files"] for path in (prepared, again)
    )
    different = [name for name in first if first[name] != second[name]]
    for name in different:
        old, new = ((path / name).read_text().splitlines() for path in (prepared, again))
        print(f"{name}: same lines in another order: {sorted(old) == sorted(new)}")
        print("\n".join(list(difflib.unified_diff(old, new, lineterm="", n=2))[:40]))
    check(not different, f"preparing twice gives identical files {different or ''}")


def main() -> None:
    name, part, folder = sys.argv[1], sys.argv[2], Path(sys.argv[3])
    folder.mkdir(parents=True)
    variant = VARIANTS[name]
    write_inputs(folder)
    if name == "default" and part == "prepare":
        check_refusals(folder)

    result = mdplex(folder, config(variant), "prepare")
    print(result.stdout, result.stderr, flush=True)
    check(result.returncode == 0, "mdplex prepare")
    result = mdplex(folder, config(variant), "run", "--dry-run")
    check(result.returncode == 0, "mdplex run --dry-run")

    project = folder / "runs" / "check"
    (prepared,) = (project / "systems").iterdir()
    xml = (prepared / "system.xml").read_text()
    if part == "prepare":
        check_reproducible(folder, config(variant), prepared)
        return
    if part == "runs":
        check_runs(project)
        return
    system = openmm.XmlSerializer.deserialize(xml)
    check(json.loads((prepared / "system.json").read_text())["net_charge"] == 0, "neutral system")
    check_protein_parameters(prepared, system)
    check_masses(prepared, system, variant.get("defaults", {}).get("hydrogen_mass_da"))
    (gromacs_run,) = project.glob("gromacs*")
    mdp = gromacs_run / "stages" / "04-production" / "stage.mdp"
    table = check_energies(folder, prepared, mdp, xml)

    if summary := os.environ.get("GITHUB_STEP_SUMMARY"):
        with open(summary, "a") as handle:
            handle.write(
                "\n".join(
                    [f"{name}: parameters and energies agree. Energies in kJ/mol.", "", *table]
                )
            )


if __name__ == "__main__":
    main()
