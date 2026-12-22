import json

import pytest

from mdplex.config import load_config
from mdplex.plan import plan_runs
from mdplex.prepare import PrepareError, prepare_systems
from mdplex.prepare.solvent import box_vectors, box_volume, composition
from mdplex.prepare.topology import add_position_restraints, sort_interactions

NACL = 58.44


@pytest.mark.parametrize(
    ("shape", "volume"), [("cubic", 1.0), ("dodecahedron", 0.7071), ("octahedron", 0.7698)]
)
def test_box_shapes_have_the_known_volume_and_image_distance(shape, volume):
    vectors = box_vectors(shape, 5.0)
    assert box_volume(vectors) / 125 == pytest.approx(volume, abs=1e-4)
    for a in vectors:
        assert sum(x * x for x in a) ** 0.5 == pytest.approx(5.0)
    # Reduced form, required by both engines.
    (ax, _, _), (bx, by, _), (cx, cy, _) = vectors
    assert ax >= 2 * abs(bx) - 1e-9 and ax >= 2 * abs(cx) - 1e-9 and by >= 2 * abs(cy) - 1e-9


@pytest.mark.parametrize("charge", [-7, 0, 8])
def test_ions_neutralize_the_solute(charge):
    counts = composition(300, 18000, charge, NACL, 0.15, neutralize=True)
    assert charge + counts.cations - counts.anions == 0
    assert counts.waters > 7000


def test_bulk_salt_concentration():
    counts = composition(1000, 0, 0, NACL, 0.15, neutralize=True)
    assert counts.cations == counts.anions
    assert counts.cations / counts.waters * 55.4 == pytest.approx(0.15, rel=0.02)


def test_without_neutralizing_or_salt_no_ions_are_added():
    counts = composition(300, 18000, 8, NACL, 0, neutralize=False)
    assert (counts.cations, counts.anions) == (0, 0)


def test_zero_salt_still_neutralizes():
    counts = composition(300, 18000, 8, NACL, 0, neutralize=True)
    assert (counts.cations, counts.anions) == (0, 8)


def test_a_box_without_room_is_rejected():
    with pytest.raises(ValueError, match="too small"):
        composition(1, 18000, 0, NACL, 0.15, neutralize=True)


TOP = "[ atomtypes ]\nA\n[ moleculetype ]\nPROT\n[ moleculetype ]\nLIG\n[ system ]\nS\n"


def test_restraints_go_into_their_own_molecule_type():
    top = add_position_restraints(TOP, [{"POSRES_BACKBONE": [0, 4]}, {"POSRES_HEAVY_ATOMS": [2]}])
    _, protein, ligand = top.split("[ moleculetype ]")
    assert "#ifdef POSRES_BACKBONE" in protein and "\n5 1 POSRES_FC" in protein
    assert "POSRES_BACKBONE" not in ligand
    assert ligand.index("\n3 1 POSRES_FC") < ligand.index("[ system ]")


def test_interactions_are_sorted_within_their_own_section():
    top = "\n".join(
        ["[ pairs ]", ";ai aj", " 10 12 1", " 2 5 1", "", "[ bonds ]", "9 1", "1 2", ""]
        + ["[ dihedrals ]", ";i", "9 8 7 6 4 180.0", "1 2 3 4 4 180.0", "", "end"]
    )
    expected = "\n".join(
        ["[ pairs ]", ";ai aj", " 2 5 1", " 10 12 1", "", "[ bonds ]", "9 1", "1 2", ""]
        + ["[ dihedrals ]", ";i", "1 2 3 4 4 180.0", "9 8 7 6 4 180.0", "", "end"]
    )
    assert sort_interactions(top) == expected


def test_unexpected_molecule_types_are_rejected():
    with pytest.raises(ValueError, match="found 2 molecule types"):
        add_position_restraints(TOP, [{}])


@pytest.fixture
def config(write, raw, tmp_path):
    (tmp_path / "inputs").mkdir()
    (tmp_path / "inputs/receptor.pdb").write_text("receptor")
    (tmp_path / "inputs/ligand.sdf").write_text("ligand")
    return load_config(write(raw))


def test_engines_and_replicas_share_one_system(config):
    runs = plan_runs(config)
    assert len(runs) == 6
    assert len({run.system_id for run in runs}) == 1


def test_simulation_settings_do_not_change_the_system(write, raw):
    raw["sweep"] = {"protocol.defaults.temperature_K": [300, 310], "system.ph": [5, 7]}
    runs = plan_runs(load_config(write(raw), check_files=False))
    assert len({run.system_id for run in runs}) == 2


@pytest.fixture
def fake_build(monkeypatch):
    """Stand in for the chemistry stack, which these tests do not need."""
    import sys
    import types

    calls = []

    def build_system(experiment, config_dir, out):
        calls.append(out)
        (out / "system.xml").write_text("built")
        return {"atoms": 1}

    module = types.ModuleType("mdplex.prepare.build")
    module.build_system = build_system
    monkeypatch.setitem(sys.modules, "mdplex.prepare.build", module)
    return calls


def test_a_finished_system_is_reused(config, tmp_path, fake_build):
    first = prepare_systems(config, tmp_path, tmp_path / "runs")
    second = prepare_systems(config, tmp_path, tmp_path / "runs")
    assert len(fake_build) == 1
    assert [system.reused for system in first + second] == [False, True]
    assert (first[0].folder / "system.xml").read_text() == "built"
    assert first[0].summary == second[0].summary


def test_changed_inputs_are_not_reused(config, tmp_path, fake_build):
    prepare_systems(config, tmp_path, tmp_path / "runs")
    (tmp_path / "inputs/ligand.sdf").write_text("another pose")
    with pytest.raises(PrepareError, match="different input files"):
        prepare_systems(config, tmp_path, tmp_path / "runs")


def test_a_failed_build_leaves_nothing_behind(config, tmp_path, fake_build, monkeypatch):
    import sys

    def fail(*_):
        raise PrepareError("broken")

    monkeypatch.setattr(sys.modules["mdplex.prepare.build"], "build_system", fail)
    with pytest.raises(PrepareError, match="broken"):
        prepare_systems(config, tmp_path, tmp_path / "runs")
    assert list((tmp_path / "runs/example-complex/systems").iterdir()) == []


def test_the_summary_records_the_inputs(config, tmp_path, fake_build):
    (system,) = prepare_systems(config, tmp_path, tmp_path / "runs")
    summary = json.loads((system.folder / "system.json").read_text())
    assert set(summary["inputs"]) == {"inputs/receptor.pdb", "inputs/ligand.sdf"}
