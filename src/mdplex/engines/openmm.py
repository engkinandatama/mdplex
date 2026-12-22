"""OpenMM adapter: a fixed runner script plus a JSON file with the protocol.

The script reads `system.xml`, `system.cif`, and `restraints.json` from the
shared system folder that `mdplex prepare` writes. The last one maps each
restraint selection to atom indices.
"""

from __future__ import annotations

import dataclasses
import json
from importlib.resources import files

from mdplex.plan import RunPlan


def render(run: RunPlan) -> dict[str, str]:
    protocol = {
        "run_id": run.run_id,
        "system": f"../systems/{run.system_id}",
        "platform": run.experiment.engine.platform,
        "timestep_fs": run.timestep_fs,
        "friction_per_ps": run.friction_per_ps,
        "cutoff_nm": run.cutoff_nm,
        "switch_nm": run.switch_nm,
        "stages": [dataclasses.asdict(stage) for stage in run.stages],
    }
    return {
        "protocol.json": json.dumps(protocol, indent=2) + "\n",
        "run.py": files("mdplex").joinpath("templates/openmm_run.py").read_text("utf-8"),
    }
