"""Engine adapters: turn a run plan into input files."""

from __future__ import annotations

from mdplex.engines import gromacs, openmm
from mdplex.plan import RunPlan

_ADAPTERS = {"gromacs": gromacs.render, "openmm": openmm.render}


def render(run: RunPlan) -> dict[str, str]:
    """Return the engine inputs of a run as {relative path: text}."""
    return _ADAPTERS[run.experiment.engine.name](run)
