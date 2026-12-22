"""Engine-neutral run plans: what each run does, before any engine syntax."""

from __future__ import annotations

import hashlib
import json
import re
from dataclasses import dataclass
from typing import Any, Literal

from mdplex.config.loader import LoadedConfig, Variant
from mdplex.config.schema import Dynamics, Experiment, Minimize, Npt, Production

# Width of the Lennard-Jones switching region below the cutoff, as in OpenFF Sage.
SWITCH_WIDTH_NM = 0.1

# These do not change the physics of a run, so they do not change its ID.
NOT_IN_RUN_ID = {"project", "replicas", "analysis", "report", "sweep"}


@dataclass(frozen=True)
class StagePlan:
    """One protocol stage in physical units. Dynamics fields are None for minimization."""

    name: str
    kind: Literal["minimize", "nvt", "npt", "production"]
    steps: int
    restraints: str
    restraint_k_kj_mol_nm2: float
    seed: int
    generate_velocities: bool = False
    save_steps: int | None = None
    temperature_K: float | None = None
    pressure_bar: float | None = None


@dataclass(frozen=True)
class RunPlan:
    """One replica of one sweep variant."""

    run_id: str
    system_id: str
    replica: int
    overrides: dict[str, Any]
    experiment: Experiment
    stages: tuple[StagePlan, ...]
    timestep_fs: float
    friction_per_ps: float
    constraints: Literal["h-bonds"]
    cutoff_nm: float
    switch_nm: float


def plan_runs(config: LoadedConfig) -> list[RunPlan]:
    """Return every run of the experiment, one per variant and replica."""
    return [
        _plan_run(variant, replica)
        for variant in config.variants
        for replica in range(1, variant.experiment.replicas + 1)
    ]


def _plan_run(variant: Variant, replica: int) -> RunPlan:
    experiment = variant.experiment
    defaults = experiment.protocol.defaults
    assert isinstance(defaults.cutoff_nm, float), "the experiment must be resolved"
    run_id = _run_id(variant, replica)

    stages = []
    needs_velocities = True
    for index, stage in enumerate(experiment.protocol.stages, start=1):
        name = f"{index:02d}-{stage.stage}"
        seed = _seed(experiment.seed, run_id, name)
        if isinstance(stage, Minimize):
            # Minimization discards velocities, so the next dynamics stage draws new ones.
            needs_velocities = True
            stages.append(
                StagePlan(name, "minimize", stage.max_steps, stage.restraints, 1000.0, seed)
            )
            continue
        assert isinstance(stage, Dynamics)
        stages.append(
            StagePlan(
                name=name,
                kind=stage.stage,
                steps=round(stage.time_ns * 1e6 / defaults.timestep_fs),
                restraints=stage.restraints,
                restraint_k_kj_mol_nm2=stage.restraint_k_kj_mol_nm2,
                seed=seed,
                generate_velocities=needs_velocities,
                save_steps=round(stage.save_every_ps * 1e3 / defaults.timestep_fs),
                temperature_K=stage.temperature_K,
                pressure_bar=stage.pressure_bar if isinstance(stage, Npt | Production) else None,
            )
        )
        needs_velocities = False

    return RunPlan(
        run_id=run_id,
        system_id=system_id(experiment),
        replica=replica,
        overrides=variant.overrides,
        experiment=experiment,
        stages=tuple(stages),
        timestep_fs=defaults.timestep_fs,
        friction_per_ps=defaults.friction_per_ps,
        constraints=defaults.constraints,
        cutoff_nm=defaults.cutoff_nm,
        switch_nm=round(defaults.cutoff_nm - SWITCH_WIDTH_NM, 6),
    )


def system_id(experiment: Experiment) -> str:
    """Name the prepared system. Runs that share it differ only in how they simulate."""
    defaults = experiment.protocol.defaults
    data = {
        "system": experiment.system.model_dump(mode="json"),
        "forcefield": experiment.forcefield.model_dump(mode="json"),
        "hydrogen_mass_da": defaults.hydrogen_mass_da,
        "cutoff_nm": defaults.cutoff_nm,
    }
    return f"system_{_digest(data)}"


def _digest(data: dict[str, Any]) -> str:
    return hashlib.sha256(json.dumps(data, sort_keys=True).encode()).hexdigest()[:8]


def _run_id(variant: Variant, replica: int) -> str:
    """Readable name, short hash of the physics, and replica number."""
    parts: list[str] = [variant.experiment.engine.name]
    for key, value in variant.overrides.items():
        if key != "engine.name":
            text = f"{key.split('.')[-1]}-{value}"
            parts.append(re.sub(r"[^A-Za-z0-9.-]+", "-", text).strip("-.")[:40])
    data = variant.experiment.model_dump(mode="json", exclude=NOT_IN_RUN_ID)
    return "_".join([*parts, _digest(data), f"r{replica}"])


def _seed(base: int, run_id: str, stage: str) -> int:
    """Derive an independent, reproducible seed in the range both engines accept."""
    digest = hashlib.sha256(f"{base}:{run_id}:{stage}".encode()).digest()
    return int.from_bytes(digest[:8]) % (2**31 - 2) + 1
