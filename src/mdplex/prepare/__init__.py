"""System preparation: raw structures in, simulation-ready files out.

Each distinct system is built once and shared by every engine and replica that
uses it, so all of them see identical parameters and coordinates.
"""

from __future__ import annotations

import hashlib
import json
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from mdplex import __version__
from mdplex.config.loader import LoadedConfig
from mdplex.config.schema import Experiment
from mdplex.plan import system_id


class PrepareError(Exception):
    """The system cannot be prepared from these inputs."""


@dataclass(frozen=True)
class PreparedSystem:
    folder: Path
    summary: dict[str, Any]
    reused: bool


def prepare_systems(config: LoadedConfig, config_dir: Path, output: Path) -> list[PreparedSystem]:
    """Build every distinct system of the experiment, reusing finished ones."""
    root = output / config.experiment.project / "systems"
    systems = {system_id(variant.experiment): variant.experiment for variant in config.variants}
    return [_prepare(experiment, config_dir, root / name) for name, experiment in systems.items()]


def _prepare(experiment: Experiment, config_dir: Path, folder: Path) -> PreparedSystem:
    inputs = _input_hashes(experiment, config_dir)
    record = folder / "system.json"
    if folder.exists():
        try:
            summary: dict[str, Any] = json.loads(record.read_text(encoding="utf-8"))
        except (OSError, ValueError) as error:
            raise PrepareError(f"{folder} exists but has no readable system.json") from error
        if summary.get("inputs") != inputs:
            raise PrepareError(
                f"{folder} was built from different input files; "
                "move it away or choose another --output"
            )
        return PreparedSystem(folder, summary, reused=True)

    # Imported here so every other command works without the chemistry stack.
    try:
        from mdplex.prepare.build import build_system
    except ImportError as error:
        raise PrepareError(
            f"{error}; `mdplex prepare` needs the conda environment in environment.yml"
        ) from error

    folder.parent.mkdir(parents=True, exist_ok=True)
    # Build beside the target and move it at the end, so a failure leaves nothing behind.
    with tempfile.TemporaryDirectory(dir=folder.parent, prefix=".building-") as temporary:
        work = Path(temporary) / folder.name
        work.mkdir()
        summary = {
            "mdplex_version": __version__,
            "system_id": folder.name,
            "inputs": inputs,
            **build_system(experiment, config_dir, work),
        }
        summary["files"] = {path.name: _sha256(path) for path in sorted(work.iterdir())}
        text = json.dumps(summary, indent=2) + "\n"
        (work / record.name).write_text(text, encoding="utf-8")
        work.rename(folder)
    return PreparedSystem(folder, summary, reused=False)


def _input_hashes(experiment: Experiment, config_dir: Path) -> dict[str, str]:
    system = experiment.system
    paths = [system.receptor, *(ligand.file for ligand in system.ligands)]
    return {str(path): _sha256(config_dir / path) for path in paths}


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()
