"""Run every stage of protocol.json in order with OpenMM.

Written by mdplex. Usage: python run.py
"""

import json
import sys
from pathlib import Path

import openmm
from openmm import app, unit

ROOT = Path(__file__).resolve().parent
KJ_MOL_NM2 = unit.kilojoule_per_mole / unit.nanometer**2


def load_system(xml, protocol):
    """Return a fresh system, after checking it matches the protocol's cutoffs."""
    system = openmm.XmlSerializer.deserialize(xml)
    for force in system.getForces():
        if isinstance(force, openmm.NonbondedForce):
            cutoff = force.getCutoffDistance().value_in_unit(unit.nanometer)
            switch = force.getSwitchingDistance().value_in_unit(unit.nanometer)
            expected = (protocol["cutoff_nm"], protocol["switch_nm"])
            if not force.getUseSwitchingFunction() or any(
                abs(a - b) > 1e-6 for a, b in zip((cutoff, switch), expected, strict=True)
            ):
                sys.exit(f"system.xml has cutoff {cutoff} and switch {switch}, not {expected}")
    return system


def add_restraints(system, atoms, reference, k):
    force = openmm.CustomExternalForce("0.5*k*periodicdistance(x, y, z, x0, y0, z0)^2")
    force.addGlobalParameter("k", k * KJ_MOL_NM2)
    for name in ("x0", "y0", "z0"):
        force.addPerParticleParameter(name)
    for atom in atoms:
        force.addParticle(atom, reference[atom].value_in_unit(unit.nanometer))
    system.addForce(force)


def run_stage(stage, protocol, xml, structure, restraints, state):
    folder = ROOT / "stages" / stage["name"]
    folder.mkdir(parents=True, exist_ok=True)
    system = load_system(xml, protocol)
    if stage["restraints"] != "none":
        atoms = restraints[stage["restraints"]]
        add_restraints(system, atoms, structure.positions, stage["restraint_k_kj_mol_nm2"])
    if stage["pressure_bar"] is not None:
        barostat = openmm.MonteCarloBarostat(
            stage["pressure_bar"] * unit.bar, stage["temperature_K"] * unit.kelvin
        )
        barostat.setRandomNumberSeed(stage["seed"])
        system.addForce(barostat)

    # Minimization ignores the temperature, but the integrator needs one.
    integrator = openmm.LangevinMiddleIntegrator(
        (stage["temperature_K"] or 300) * unit.kelvin,
        protocol["friction_per_ps"] / unit.picosecond,
        protocol["timestep_fs"] * unit.femtosecond,
    )
    integrator.setRandomNumberSeed(stage["seed"])
    platform = None
    if protocol["platform"] != "auto":
        platform = openmm.Platform.getPlatformByName(protocol["platform"])
    simulation = app.Simulation(structure.topology, system, integrator, platform)

    if state is None:
        simulation.context.setPositions(structure.positions)
    else:
        simulation.context.setPeriodicBoxVectors(*state.getPeriodicBoxVectors())
        simulation.context.setPositions(state.getPositions())

    if stage["kind"] == "minimize":
        simulation.minimizeEnergy(maxIterations=stage["steps"])
    else:
        if stage["generate_velocities"]:
            simulation.context.setVelocitiesToTemperature(
                stage["temperature_K"] * unit.kelvin, stage["seed"]
            )
        else:
            simulation.context.setVelocities(state.getVelocities())
        every = stage["save_steps"]
        simulation.reporters += [
            app.XTCReporter(str(folder / "stage.xtc"), every),
            app.StateDataReporter(
                str(folder / "stage.csv"),
                every,
                step=True,
                time=True,
                potentialEnergy=True,
                temperature=True,
                volume=True,
                density=True,
                speed=True,
            ),
        ]
        simulation.step(stage["steps"])

    state = simulation.context.getState(
        positions=True, velocities=True, energy=True, parameters=True
    )
    (folder / "stage.xml").write_text(openmm.XmlSerializer.serialize(state))
    return state


def main():
    protocol = json.loads((ROOT / "protocol.json").read_text())
    prepared = ROOT / protocol["system"]
    for name in ("system.xml", "system.cif", "restraints.json"):
        if not (prepared / name).is_file():
            sys.exit(f"missing {prepared / name}: run mdplex prepare first")
    xml = (prepared / "system.xml").read_text()
    structure = app.PDBxFile(str(prepared / "system.cif"))
    restraints = json.loads((prepared / "restraints.json").read_text())

    state = None
    for stage in protocol["stages"]:
        print(f"{protocol['run_id']}: {stage['name']}", flush=True)
        state = run_stage(stage, protocol, xml, structure, restraints, state)


if __name__ == "__main__":
    main()
