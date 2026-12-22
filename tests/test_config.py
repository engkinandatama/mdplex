import pytest
import yaml

from mdplex.config import ConfigError, dump_yaml, load_config


def load(write, raw):
    return load_config(write(raw), check_files=False)


def problems(write, raw, **kwargs):
    with pytest.raises(ConfigError) as caught:
        load_config(write(raw), **({"check_files": False} | kwargs))
    return "\n".join(caught.value.problems)


def test_template_is_valid_without_warnings(write, raw):
    config = load(write, raw)
    assert config.warnings == []
    assert [v.experiment.engine.name for v in config.variants] == ["openmm", "gromacs"]
    assert config.run_count == 6


def test_resolved_config_loads_back_unchanged(write, raw, tmp_path):
    resolved = load(write, raw).experiment
    path = tmp_path / "resolved.yaml"
    path.write_text(dump_yaml(resolved), encoding="utf-8")
    assert load_config(path, check_files=False).experiment == resolved


def test_auto_cutoff_comes_from_force_field(write, raw):
    assert load(write, raw).experiment.protocol.defaults.cutoff_nm == 0.9


def test_conditions_carry_over_between_stages(write, raw):
    raw["protocol"]["defaults"] = {}
    raw["protocol"]["stages"][1]["temperature_K"] = 310
    raw["protocol"]["stages"][2]["pressure_bar"] = 2
    resolved = load(write, raw).experiment
    assert resolved.protocol.defaults.temperature_K == 310
    path = write(yaml.safe_load(dump_yaml(resolved)))
    assert load_config(path, check_files=False).experiment == resolved
    _, nvt, npt, production = resolved.protocol.stages
    assert [s.temperature_K for s in (nvt, npt, production)] == [310, 310, 310]
    assert [s.pressure_bar for s in (npt, production)] == [2, 2]


@pytest.mark.parametrize(
    ("defaults", "message"),
    [
        ({"timestep_fs": 4}, "hydrogen mass repartitioning"),
        ({"timestep_fs": 4, "hydrogen_mass_da": 1.5}, "hydrogen mass repartitioning"),
        ({"timestep_fs": 5, "hydrogen_mass_da": 3}, "less than or equal to 4"),
        ({"timestep_fs": 2, "constraints": "none"}, "requires constraints"),
        ({"timestep_fs": 0}, "greater than 0"),
        ({"temperature_K": float("nan")}, "finite number"),
    ],
)
def test_unphysical_defaults_are_rejected(write, raw, defaults, message):
    raw["protocol"]["defaults"] = defaults
    assert message in problems(write, raw)


def test_hmr_allows_4_fs(write, raw):
    raw["protocol"]["defaults"] = {"timestep_fs": 4, "hydrogen_mass_da": 3}
    load(write, raw)


@pytest.mark.parametrize(
    ("change", "message"),
    [
        ({"save_every_ps": 0.003}, "save_every_ps is not a whole number"),
        ({"time_ns": 0.0000031}, "time_ns is not a whole number"),
        ({"time_ns": 0.001}, "longer than the stage"),
    ],
)
def test_stage_lengths_must_fit_the_timestep(write, raw, change, message):
    raw["protocol"]["stages"][3].update(change)
    assert message in problems(write, raw)


def test_nvt_rejects_pressure(write, raw):
    raw["protocol"]["stages"][1]["pressure_bar"] = 1
    assert "pressure_bar: Extra inputs" in problems(write, raw)


def test_unknown_field_is_rejected(write, raw):
    raw["system"]["pH"] = 7
    assert "system.pH: Extra inputs" in problems(write, raw)


def test_unsupported_force_field_lists_the_choices(write, raw):
    raw["forcefield"]["protein"] = "amber/ff19SB"
    assert "choose from: amber/ff14SB" in problems(write, raw)


@pytest.mark.parametrize("version", [None, 2, "1", True])
def test_other_schema_versions_are_rejected(write, raw, version):
    raw["schema_version"] = version
    assert "reads schema_version 1" in problems(write, raw)


def test_duplicate_key_is_rejected(tmp_path):
    path = tmp_path / "experiment.yaml"
    path.write_text("schema_version: 1\nseed: 1\nseed: 2\n", encoding="utf-8")
    with pytest.raises(ConfigError, match="duplicate key 'seed'"):
        load_config(path)


@pytest.mark.parametrize("text", ["", "- a\n", "a: [\n"])
def test_non_mapping_yaml_is_rejected(tmp_path, text):
    path = tmp_path / "experiment.yaml"
    path.write_text(text, encoding="utf-8")
    with pytest.raises(ConfigError):
        load_config(path)


def test_sweep_expands_every_combination(write, raw):
    raw["sweep"]["protocol.defaults.temperature_K"] = [300, 310]
    config = load(write, raw)
    assert len(config.variants) == 4
    assert config.run_count == 12
    assert config.variants[1].overrides == {
        "engine.name": "openmm",
        "protocol.defaults.temperature_K": 310,
    }


def test_swept_default_reaches_the_stages(write, raw):
    raw["sweep"] = {"protocol.defaults.temperature_K": [300, 310]}
    variants = load(write, raw).variants
    assert [v.experiment.protocol.stages[3].temperature_K for v in variants] == [300, 310]


def test_default_hidden_by_a_stage_is_rejected(write, raw):
    raw["protocol"]["stages"][1]["temperature_K"] = 300
    raw["sweep"] = {"protocol.defaults.temperature_K": [300, 310]}
    assert "set it in one place" in problems(write, raw)


def test_no_sweep_gives_one_variant(write, raw):
    del raw["sweep"]
    assert len(load(write, raw).variants) == 1


@pytest.mark.parametrize(
    ("sweep", "message"),
    [
        ({"engine.name": ["openmm", "namd"]}, "sweep [engine.name=namd]: engine.name"),
        ({"engine.nam": ["openmm"]}, "engine.nam: Extra inputs"),
        ({"seed": [1, 2]}, "cannot be swept"),
        ({"engine.name": ["openmm", "openmm"]}, "must be unique"),
        ({"engine.name": []}, "at least 1 item"),
        ({"protocol.stages.time_ns": [1]}, "is not a mapping"),
    ],
)
def test_bad_sweeps_are_rejected(write, raw, sweep, message):
    raw["sweep"] = sweep
    assert message in problems(write, raw)


def test_input_files_are_checked_relative_to_the_config(write, raw, tmp_path):
    message = problems(write, raw, check_files=True)
    assert "system.receptor: file not found" in message
    assert "system.ligands.0.file: file not found" in message

    (tmp_path / "inputs").mkdir()
    (tmp_path / "inputs/receptor.pdb").touch()
    (tmp_path / "inputs/ligand.sdf").touch()
    load_config(write(raw))


def test_wrong_input_format_is_rejected(write, raw):
    raw["system"]["ligands"][0]["file"] = "inputs/ligand.pdb"
    assert "expected a .sdf file" in problems(write, raw, check_files=True)


def test_warnings(write, raw):
    raw["protocol"]["defaults"]["cutoff_nm"] = 1.2
    raw["protocol"]["stages"][3]["restraints"] = "backbone"
    del raw["protocol"]["stages"][0]
    text = "\n".join(load(write, raw).warnings)
    for expected in ("fitted with 0.9", "periodic image", "minimize stage", "position restraints"):
        assert expected in text
