"""GROMACS adapter: one .mdp file per stage and a shell script that runs them.

The script reads `system.gro` and `system.top` from the shared system folder
that `mdplex prepare` writes. The topology provides position restraints behind
`#ifdef POSRES_BACKBONE` and `#ifdef POSRES_HEAVY_ATOMS`, with POSRES_FC as the
force constant.
"""

from __future__ import annotations

from mdplex.plan import RunPlan, StagePlan

_MDRUN_FLAGS = {"auto": "", "CPU": " -nb cpu", "CUDA": " -nb gpu", "OpenCL": " -nb gpu"}


def render(run: RunPlan) -> dict[str, str]:
    files = {f"stages/{stage.name}/stage.mdp": _mdp(run, stage) for stage in run.stages}
    files["run.sh"] = _script(run)
    return files


def _mdp(run: RunPlan, stage: StagePlan) -> str:
    options: dict[str, object] = {}
    if stage.restraints != "none":
        macro = "POSRES_" + stage.restraints.upper().replace("-", "_")
        options["define"] = f"-D{macro} -DPOSRES_FC={stage.restraint_k_kj_mol_nm2:g}"

    if stage.kind == "minimize":
        options |= {"integrator": "steep", "nsteps": stage.steps, "emtol": 1000, "emstep": 0.01}
    else:
        options |= {
            "integrator": "sd",
            "dt": f"{run.timestep_fs / 1000:g}",
            "nsteps": stage.steps,
            "nstxout-compressed": stage.save_steps,
            "nstenergy": stage.save_steps,
            "nstlog": stage.save_steps,
            "tc-grps": "System",
            "tau-t": f"{1 / run.friction_per_ps:g}",
            "ref-t": f"{stage.temperature_K:g}",
            "ld-seed": stage.seed,
        }
        if stage.generate_velocities:
            options |= {
                "continuation": "no",
                "gen-vel": "yes",
                "gen-temp": f"{stage.temperature_K:g}",
                "gen-seed": stage.seed,
            }
        else:
            options |= {"continuation": "yes", "gen-vel": "no"}
        if stage.pressure_bar is None:
            options["pcoupl"] = "no"
        else:
            options |= {
                "pcoupl": "C-rescale",
                "pcoupltype": "isotropic",
                "tau-p": 5,
                "ref-p": f"{stage.pressure_bar:g}",
                "compressibility": "4.5e-5",
            }
            if stage.restraints != "none":
                options["refcoord-scaling"] = "com"

    options |= {
        "cutoff-scheme": "Verlet",
        "coulombtype": "PME",
        # The tolerance the OpenMM system uses. The GROMACS default of 1e-5 needs a
        # finer grid than this spacing: it was off by 20 kJ/mol for 30,000 atoms.
        "ewald-rtol": "1e-4",
        "fourierspacing": 0.12,
        "rcoulomb": f"{run.cutoff_nm:g}",
        "vdwtype": "Cut-off",
        "vdw-modifier": "Potential-switch",
        "rvdw-switch": f"{run.switch_nm:g}",
        "rvdw": f"{run.cutoff_nm:g}",
        "DispCorr": "EnerPres",
        "constraints": run.constraints,
        "constraint-algorithm": "lincs",
        "lincs-iter": 2,
    }
    lines = [f"{key:<21}= {value}" for key, value in options.items()]
    return "\n".join([f"; {run.run_id}, stage {stage.name}", *lines, ""])


def _script(run: RunPlan) -> str:
    flags = _MDRUN_FLAGS[run.experiment.engine.platform]
    lines = [
        "#!/usr/bin/env bash",
        f"# {run.run_id}: runs every stage in order and stops at the first error.",
        "set -euo pipefail",
        'cd "$(dirname "$0")"',
        "",
        f"system=../systems/{run.system_id}",
        'for file in "$system/system.gro" "$system/system.top"; do',
        '  [ -f "$file" ] || { echo "missing $file: run mdplex prepare first" >&2; exit 1; }',
        "done",
    ]
    previous: StagePlan | None = None
    for stage in run.stages:
        folder = f"stages/{stage.name}"
        start = f"stages/{previous.name}/stage.gro" if previous else '"$system/system.gro"'
        grompp = [
            f'gmx grompp -f {folder}/stage.mdp -p "$system/system.top"',
            f'-c {start} -r "$system/system.gro"',
        ]
        if previous and stage.kind != "minimize" and not stage.generate_velocities:
            grompp.append(f"-t stages/{previous.name}/stage.cpt")
        grompp.append(f"-o {folder}/stage.tpr -po {folder}/mdout.mdp")
        lines += ["", " \\\n  ".join(grompp), f"gmx mdrun -deffnm {folder}/stage{flags}"]
        previous = stage
    return "\n".join([*lines, ""])
