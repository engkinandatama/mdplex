"""Load a config file, expand its sweep, and report every problem found."""

from __future__ import annotations

import copy
import itertools
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import yaml
from pydantic import ValidationError

from mdplex.config.schema import (
    FORCE_FIELD_CUTOFF_NM,
    SCHEMA_VERSION,
    Dynamics,
    Experiment,
    Minimize,
    resolve,
)

# Settings that define the experiment itself and so cannot vary within it.
NOT_SWEEPABLE = {"schema_version", "project", "sweep", "replicas", "seed", "analysis", "report"}


class ConfigError(Exception):
    """The config cannot be used. `problems` holds one message per problem."""

    def __init__(self, problems: list[str]) -> None:
        super().__init__("\n".join(problems))
        self.problems = problems


@dataclass(frozen=True)
class Variant:
    """One sweep combination, fully resolved."""

    overrides: dict[str, Any]
    experiment: Experiment


@dataclass(frozen=True)
class LoadedConfig:
    experiment: Experiment
    variants: list[Variant]
    warnings: list[str] = field(default_factory=list)

    @property
    def run_count(self) -> int:
        return len(self.variants) * self.experiment.replicas


class _UniqueKeyLoader(yaml.SafeLoader):
    """SafeLoader that rejects repeated keys instead of keeping the last one."""

    def construct_mapping(self, node: yaml.MappingNode, deep: bool = False) -> dict[Any, Any]:
        seen: set[str] = set()
        for key_node, _ in node.value:
            if isinstance(key_node, yaml.ScalarNode) and key_node.value != "<<":
                if key_node.value in seen:
                    raise yaml.constructor.ConstructorError(
                        None, None, f"duplicate key {key_node.value!r}", key_node.start_mark
                    )
                seen.add(key_node.value)
        return super().construct_mapping(node, deep=deep)


def load_config(path: Path, check_files: bool = True) -> LoadedConfig:
    """Validate the config at `path` and every combination in its sweep."""
    raw = _read_yaml(path)
    version = raw.get("schema_version")
    if version != SCHEMA_VERSION or isinstance(version, bool):
        found = "missing" if version is None else repr(version)
        raise ConfigError(
            [f"schema_version: {found}; this mdplex version reads schema_version {SCHEMA_VERSION}"]
        )

    experiment = _build(raw)
    variants, problems = _expand(raw, experiment)
    if check_files:
        for variant in variants:
            problems += _missing_files(variant.experiment, path.parent)
    if problems:
        raise ConfigError(list(dict.fromkeys(problems)))

    warnings = [w for variant in variants for w in _warnings(variant.experiment)]
    return LoadedConfig(experiment, variants, list(dict.fromkeys(warnings)))


def dump_yaml(experiment: Experiment) -> str:
    """Serialize an experiment to YAML that loads back to the same experiment."""
    return yaml.safe_dump(experiment.model_dump(mode="json"), sort_keys=False)


def _read_yaml(path: Path) -> dict[str, Any]:
    try:
        # _UniqueKeyLoader extends SafeLoader, so no arbitrary objects are built.
        raw = yaml.load(path.read_text(encoding="utf-8"), Loader=_UniqueKeyLoader)
    except (OSError, UnicodeDecodeError) as error:
        raise ConfigError([f"cannot read {path}: {error}"]) from error
    except yaml.YAMLError as error:
        raise ConfigError([f"invalid YAML: {error}"]) from error
    if not isinstance(raw, dict):
        raise ConfigError(["the config must be a YAML mapping"])
    return raw


def _build(raw: dict[str, Any]) -> Experiment:
    try:
        return resolve(Experiment.model_validate(raw))
    except ValidationError as error:
        problems = []
        for item in error.errors():
            where = ".".join(str(part) for part in item["loc"])
            message = item["msg"].removeprefix("Value error, ")
            problems.append(f"{where}: {message}" if where else message)
        raise ConfigError(problems) from error


def _expand(raw: dict[str, Any], experiment: Experiment) -> tuple[list[Variant], list[str]]:
    sweep = experiment.sweep
    problems = [
        f"sweep.{key}: this setting cannot be swept"
        for key in sweep
        if key.split(".")[0] in NOT_SWEEPABLE
    ]
    for key, values in sweep.items():
        if any(value in values[:index] for index, value in enumerate(values)):
            problems.append(f"sweep.{key}: values must be unique")
    if problems:
        return [], problems

    variants = []
    for combination in itertools.product(*sweep.values()):
        overrides = dict(zip(sweep, combination, strict=True))
        variant_raw = copy.deepcopy(raw)
        variant_raw.pop("sweep", None)
        try:
            for key, value in overrides.items():
                _set_path(variant_raw, key, value)
            variants.append(Variant(overrides, _build(variant_raw)))
        except ConfigError as error:
            label = ", ".join(f"{key}={value}" for key, value in overrides.items())
            problems += [f"sweep [{label}]: {problem}" for problem in error.problems]
    return variants, problems


def _set_path(raw: dict[str, Any], key: str, value: Any) -> None:
    *parents, last = key.split(".")
    target = raw
    for part in parents:
        child = target.setdefault(part, {})
        if not isinstance(child, dict):
            raise ConfigError([f"{key}: {part!r} is not a mapping"])
        target = child
    target[last] = value


def _missing_files(experiment: Experiment, base: Path) -> list[str]:
    system = experiment.system
    inputs = [("system.receptor", system.receptor, ".pdb")]
    inputs += [
        (f"system.ligands.{index}.file", ligand.file, ".sdf")
        for index, ligand in enumerate(system.ligands)
    ]
    problems = []
    for where, file, suffix in inputs:
        if file.suffix.lower() != suffix:
            problems.append(f"{where}: expected a {suffix} file, got {file}")
        elif not (base / file).is_file():
            problems.append(f"{where}: file not found: {base / file}")
    return problems


def _warnings(experiment: Experiment) -> list[str]:
    warnings = []
    stages = experiment.protocol.stages
    cutoff = experiment.protocol.defaults.cutoff_nm
    ligand = experiment.forcefield.ligand
    expected = FORCE_FIELD_CUTOFF_NM[ligand]
    if cutoff != expected:
        warnings.append(f"cutoff_nm is {cutoff}, but {ligand} was fitted with {expected}")
    if isinstance(cutoff, float) and experiment.system.box.padding_nm < cutoff:
        warnings.append(
            "box padding is smaller than the cutoff; "
            "the solute may interact with its periodic image"
        )
    if not isinstance(stages[0], Minimize):
        warnings.append("the protocol does not start with a minimize stage")
    if any(
        isinstance(stage, Dynamics) and stage.stage == "production" and stage.restraints != "none"
        for stage in stages
    ):
        warnings.append("a production stage has position restraints")
    return warnings
