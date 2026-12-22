"""Write every input file of an experiment without running anything."""

from __future__ import annotations

import dataclasses
import json
import os
from pathlib import Path

from mdplex import __version__
from mdplex.config.loader import LoadedConfig, dump_yaml
from mdplex.config.schema import Experiment
from mdplex.engines import render
from mdplex.plan import RunPlan, plan_runs


def write_dry_run(config: LoadedConfig, config_dir: Path, output: Path) -> list[Path]:
    """Write one folder per run and return the folders.

    Raises FileExistsError, before writing anything, if a run folder exists.
    """
    runs = plan_runs(config)
    folders = [output / config.experiment.project / run.run_id for run in runs]
    for folder in folders:
        if folder.exists():
            raise FileExistsError(f"{folder} already exists")

    for run, folder in zip(runs, folders, strict=True):
        experiment = _relocate_inputs(run.experiment, config_dir, folder)
        contents = render(run) | {
            "config.resolved.yaml": dump_yaml(experiment),
            "run.json": _run_record(run),
        }
        for name, text in contents.items():
            path = folder / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(text, encoding="utf-8", newline="\n")
    return folders


def _run_record(run: RunPlan) -> str:
    record = {
        "mdplex_version": __version__,
        "run_id": run.run_id,
        "system_id": run.system_id,
        "replica": run.replica,
        "engine": run.experiment.engine.name,
        "overrides": run.overrides,
        "status": "planned",
        "stages": [dataclasses.asdict(stage) for stage in run.stages],
    }
    return json.dumps(record, indent=2, default=str) + "\n"


def _relocate_inputs(experiment: Experiment, config_dir: Path, folder: Path) -> Experiment:
    """Rewrite input paths so they are relative to the run folder."""

    def move(path: Path) -> Path:
        return Path(os.path.relpath(config_dir / path, folder))

    system = experiment.system
    ligands = tuple(
        ligand.model_copy(update={"file": move(ligand.file)}) for ligand in system.ligands
    )
    system = system.model_copy(update={"receptor": move(system.receptor), "ligands": ligands})
    return experiment.model_copy(update={"system": system})
