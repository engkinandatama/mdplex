"""Run the files written by `mdplex run --dry-run` for 0.2 ps per stage.

This shows that both engines accept the generated inputs and apply the position
restraints. The runs are far too short to say anything about the physics.
"""

import csv
import json
import math
import shutil
import subprocess
import sys
from pathlib import Path

import yaml

CONFIG = {
    "schema_version": 1,
    "project": "smoke",
    "system": {"receptor": "181L.pdb", "ligands": [{"file": "benzene.sdf", "name": "BNZ"}]},
    "engine": {"name": "openmm", "platform": "CPU"},
    "protocol": {
        "stages": [
            {"stage": "minimize", "max_steps": 50},
            {"stage": "nvt", "time_ns": 2e-4, "save_every_ps": 0.1, "restraints": "heavy-atoms"},
            {"stage": "npt", "time_ns": 2e-4, "save_every_ps": 0.1, "restraints": "backbone"},
            {"stage": "production", "time_ns": 2e-4, "save_every_ps": 0.1},
        ]
    },
    "sweep": {"engine.name": ["openmm", "gromacs"]},
}


def check(condition: bool, message: str) -> None:
    if not condition:
        sys.exit(f"FAIL: {message}")


def gromacs_energy(edr: Path, term: str) -> list[float]:
    xvg = edr.with_name(f"{term}.xvg")
    command = ["gmx", "energy", "-f", str(edr), "-o", str(xvg)]
    subprocess.run(command, input=f"{term}\n\n", text=True, check=True, capture_output=True)
    return [float(line.split()[1]) for line in xvg.read_text().splitlines() if line[0] not in "#@"]


def main() -> None:
    prepared, output = Path(sys.argv[1]), Path(sys.argv[2])
    output.mkdir(parents=True)
    config = output / "experiment.yaml"
    config.write_text(yaml.safe_dump(CONFIG, sort_keys=False))
    subprocess.run(
        ["mdplex", "run", str(config), "--dry-run", "--skip-files", "--output", str(output)],
        check=True,
    )

    result = {}
    for run in sorted((output / "smoke").iterdir()):
        engine = json.loads((run / "run.json").read_text())["engine"]
        shutil.copytree(prepared, run / "prepared")
        script = [sys.executable, "run.py"] if engine == "openmm" else ["bash", "run.sh"]
        print(f"running {run.name}", flush=True)
        subprocess.run(script, cwd=run, check=True)

        stages = run / "stages"
        final = stages / "04-production"
        check((final / "stage.xtc").stat().st_size > 0, f"{engine} wrote no trajectory")
        if engine == "openmm":
            rows = list(csv.DictReader((final / "stage.csv").open()))
            temperature = [float(row["Temperature (K)"]) for row in rows]
        else:
            temperature = gromacs_energy(final / "stage.edr", "Temperature")
            for name in ("02-nvt", "03-npt"):
                energy = gromacs_energy(stages / name / "stage.edr", "Position-Rest.")
                check(energy[-1] > 0, f"{name} has no position restraint energy")
        check(all(map(math.isfinite, temperature)), f"{engine} temperature is not finite")
        result[engine] = {"production_temperature_K": temperature}

    check(set(result) == {"openmm", "gromacs"}, "one engine did not run")
    (output / "result.json").write_text(json.dumps(result, indent=2))
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
