"""Experiment config schema: types, units, and single-config consistency rules."""

from __future__ import annotations

from collections.abc import Mapping
from pathlib import Path
from typing import Annotated, Any, Literal

from pydantic import BaseModel, BeforeValidator, ConfigDict, Field, field_validator, model_validator

SCHEMA_VERSION = 1

PROTEIN_FORCE_FIELDS = ("amber/ff14SB",)
LIGAND_FORCE_FIELDS = ("openff-2.3.0",)
WATER_MODELS = ("tip3p",)

# Nonbonded cutoff each ligand force field was fitted with.
FORCE_FIELD_CUTOFF_NM = {"openff-2.3.0": 0.9}

Positive = Annotated[float, Field(gt=0)]
Selection = Literal["protein-backbone", "protein-ca", "protein-heavy", "ligand"]
Restraints = Literal["none", "backbone", "heavy-atoms"]


class Model(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True, allow_inf_nan=False)


class Ligand(Model):
    file: Path
    name: str = Field(pattern=r"^[A-Z0-9]{1,3}$")


class Box(Model):
    shape: Literal["cubic", "dodecahedron", "octahedron"] = "dodecahedron"
    padding_nm: Positive = 1.0


class Ions(Model):
    salt: Literal["NaCl", "KCl"] = "NaCl"
    conc_M: float = Field(default=0.15, ge=0, le=5)
    neutralize: bool = True


class Solvent(Model):
    ions: Ions = Ions()


class System(Model):
    receptor: Path
    ligands: tuple[Ligand, ...] = Field(min_length=1)
    ph: float = Field(default=7.4, ge=0, le=14)
    box: Box = Box()
    solvent: Solvent = Solvent()

    @model_validator(mode="after")
    def _unique_ligand_names(self) -> System:
        names = [ligand.name for ligand in self.ligands]
        if len(set(names)) != len(names):
            raise ValueError("ligand names must be unique")
        return self


class ForceField(Model):
    protein: str = "amber/ff14SB"
    ligand: str = "openff-2.3.0"
    water: str = "tip3p"

    @field_validator("protein", "ligand", "water")
    @classmethod
    def _supported(cls, value: str, info: Any) -> str:
        supported = {
            "protein": PROTEIN_FORCE_FIELDS,
            "ligand": LIGAND_FORCE_FIELDS,
            "water": WATER_MODELS,
        }[info.field_name]
        if value not in supported:
            raise ValueError(f"{value!r} is not supported yet; choose from: {', '.join(supported)}")
        return value


class Engine(Model):
    name: Literal["gromacs", "openmm"]
    platform: Literal["auto", "CUDA", "OpenCL", "CPU"] = "auto"


class ProtocolDefaults(Model):
    timestep_fs: float = Field(default=2.0, gt=0, le=4)
    constraints: Literal["none", "h-bonds"] = "h-bonds"
    hydrogen_mass_da: float | None = Field(default=None, ge=1.008, le=4)
    cutoff_nm: Annotated[float, Field(ge=0.8, le=2)] | Literal["auto"] = "auto"
    temperature_K: Positive = 300.0
    pressure_bar: Positive = 1.0
    friction_per_ps: Positive = 1.0

    @model_validator(mode="after")
    def _stable_timestep(self) -> ProtocolDefaults:
        if self.constraints == "none" and self.timestep_fs > 1:
            raise ValueError("timestep_fs above 1 requires constraints: h-bonds")
        if self.timestep_fs > 2 and (self.hydrogen_mass_da or 0) < 3:
            raise ValueError(
                "timestep_fs above 2 requires hydrogen mass repartitioning "
                "(set hydrogen_mass_da to 3 or more)"
            )
        return self


class Minimize(Model):
    stage: Literal["minimize"]
    max_steps: int = Field(default=50_000, gt=0)
    restraints: Restraints = "none"


class Dynamics(Model):
    time_ns: Positive
    save_every_ps: Positive = 10.0
    temperature_K: Positive | None = None
    restraints: Restraints = "none"
    restraint_k_kj_mol_nm2: Positive = 1000.0


class Nvt(Dynamics):
    stage: Literal["nvt"]


class Npt(Dynamics):
    stage: Literal["npt"]
    pressure_bar: Positive | None = None


class Production(Dynamics):
    """Production always runs at constant pressure."""

    stage: Literal["production"]
    pressure_bar: Positive | None = None


Stage = Annotated[Minimize | Nvt | Npt | Production, Field(discriminator="stage")]


def _is_multiple(value: float, step: float) -> bool:
    ratio = value / step
    return round(ratio) >= 1 and abs(ratio - round(ratio)) < 1e-6 * max(1.0, ratio)


class Protocol(Model):
    defaults: ProtocolDefaults = ProtocolDefaults()
    stages: tuple[Stage, ...] = Field(min_length=1)

    @model_validator(mode="after")
    def _whole_steps(self) -> Protocol:
        dt = self.defaults.timestep_fs
        for index, stage in enumerate(self.stages):
            if isinstance(stage, Minimize):
                continue
            where = f"stage {index + 1} ({stage.stage})"
            if not _is_multiple(stage.time_ns * 1e6, dt):
                raise ValueError(f"{where}: time_ns is not a whole number of {dt} fs steps")
            if not _is_multiple(stage.save_every_ps * 1e3, dt):
                raise ValueError(f"{where}: save_every_ps is not a whole number of {dt} fs steps")
            if stage.save_every_ps > stage.time_ns * 1e3:
                raise ValueError(f"{where}: save_every_ps is longer than the stage")
        return self

    @model_validator(mode="after")
    def _defaults_are_used(self) -> Protocol:
        """Reject a default that the first relevant stage silently replaces."""
        for name in ("temperature_K", "pressure_bar"):
            stage = next((s for s in self.stages if hasattr(s, name)), None)
            own = getattr(stage, name, None)
            default = getattr(self.defaults, name)
            if name in self.defaults.model_fields_set and own is not None and own != default:
                raise ValueError(
                    f"defaults.{name} is {default}, but the first stage that uses it sets {own}; "
                    "set it in one place"
                )
        return self


class Rmsd(Model):
    kind: Literal["rmsd"]
    selection: Selection = "protein-backbone"
    fit: Selection = "protein-backbone"


class Rmsf(Model):
    kind: Literal["rmsf"]
    selection: Selection = "protein-ca"


class RadiusOfGyration(Model):
    kind: Literal["radius-of-gyration"]


class Contacts(Model):
    kind: Literal["contacts"]
    cutoff_nm: Positive = 0.4


class Hbonds(Model):
    kind: Literal["hbonds"]


def _analysis_shorthand(value: Any) -> Any:
    """Accept `rmsf` and `rmsd: {...}` as well as the explicit `kind` form."""
    if isinstance(value, str):
        return {"kind": value}
    if isinstance(value, Mapping) and "kind" not in value and len(value) == 1:
        ((kind, options),) = value.items()
        if options is None:
            return {"kind": kind}
        if isinstance(options, Mapping):
            return {**options, "kind": kind}
    return value


Analysis = Annotated[
    Annotated[Rmsd | Rmsf | RadiusOfGyration | Contacts | Hbonds, Field(discriminator="kind")],
    BeforeValidator(_analysis_shorthand),
]


class Experiment(Model):
    schema_version: Literal[1]
    project: str = Field(pattern=r"^[A-Za-z0-9][A-Za-z0-9_-]*$")
    system: System
    forcefield: ForceField = ForceField()
    engine: Engine
    protocol: Protocol
    replicas: int = Field(default=1, ge=1)
    seed: int = Field(default=42, ge=0, lt=2**31)
    sweep: dict[str, Annotated[list[Any], Field(min_length=1)]] = Field(default_factory=dict)
    analysis: tuple[Analysis, ...] = ()
    report: Literal["html", "none"] = "html"


def resolve(experiment: Experiment) -> Experiment:
    """Fill in every value that depends on another one.

    A stage without its own temperature or pressure keeps the previous stage's
    value, so a protocol never changes conditions unless the config says so.
    The resolved defaults hold the conditions the first stages really use.
    """
    defaults = experiment.protocol.defaults
    if defaults.cutoff_nm == "auto":
        cutoff = FORCE_FIELD_CUTOFF_NM[experiment.forcefield.ligand]
        defaults = defaults.model_copy(update={"cutoff_nm": cutoff})

    first: dict[str, float] = {}
    for stage in experiment.protocol.stages:
        for name in ("temperature_K", "pressure_bar"):
            if hasattr(stage, name):
                first.setdefault(name, getattr(stage, name) or getattr(defaults, name))
    defaults = defaults.model_copy(update=first)

    temperature, pressure = defaults.temperature_K, defaults.pressure_bar
    stages: list[Any] = []
    for stage in experiment.protocol.stages:
        if isinstance(stage, Dynamics):
            temperature = stage.temperature_K or temperature
            update = {"temperature_K": temperature}
            if isinstance(stage, Npt | Production):
                pressure = stage.pressure_bar or pressure
                update["pressure_bar"] = pressure
            stage = stage.model_copy(update=update)
        stages.append(stage)

    protocol = experiment.protocol.model_copy(
        update={"defaults": defaults, "stages": tuple(stages)}
    )
    return experiment.model_copy(update={"protocol": protocol})
