import json
import subprocess

import pytest

from mdplex.cli import main
from mdplex.config import load_config
from mdplex.engines import render
from mdplex.plan import plan_runs


def plans(write, raw):
    return plan_runs(load_config(write(raw), check_files=False))


def mdp(text):
    lines = [line for line in text.splitlines() if not line.startswith(";")]
    return {key.strip(): value.strip() for key, value in (line.split("=", 1) for line in lines)}


@pytest.fixture
def by_engine(write, raw):
    return {run.experiment.engine.name: run for run in plans(write, raw) if run.replica == 1}


def test_every_run_has_its_own_id_and_seeds(write, raw):
    runs = plans(write, raw)
    seeds = [stage.seed for run in runs for stage in run.stages]
    assert len({run.run_id for run in runs}) == 6
    assert len(set(seeds)) == len(seeds) == 24
    assert all(0 < seed < 2**31 for seed in seeds)


def test_plans_are_reproducible(write, raw):
    assert plans(write, raw) == plans(write, raw)


def test_adding_replicas_or_analyses_keeps_existing_ids(write, raw):
    before = {run.run_id for run in plans(write, raw)}
    raw["replicas"] = 5
    raw["analysis"] = []
    assert before < {run.run_id for run in plans(write, raw)}


def test_changing_the_physics_changes_the_id(write, raw):
    before = {run.run_id for run in plans(write, raw)}
    raw["system"]["ph"] = 6.5
    assert before.isdisjoint(run.run_id for run in plans(write, raw))


def test_run_id_is_a_safe_folder_name(write, raw):
    raw["sweep"] = {"system.receptor": ["../a b.pdb", "../a_b.pdb"]}
    ids = [run.run_id for run in plans(write, raw) if run.replica == 1]
    assert len(set(ids)) == 2
    assert all("/" not in run_id and " " not in run_id for run_id in ids)


def test_gromacs_inputs(by_engine):
    run = by_engine["gromacs"]
    files = render(run)
    minimize, nvt, npt, production = (
        mdp(files[f"stages/{stage.name}/stage.mdp"]) for stage in run.stages
    )
    assert minimize["integrator"] == "steep"
    assert "define" not in minimize

    assert nvt["nsteps"] == "50000"
    assert nvt["define"] == "-DPOSRES_HEAVY_ATOMS -DPOSRES_FC=1000"
    assert (nvt["gen-vel"], nvt["continuation"], nvt["pcoupl"]) == ("yes", "no", "no")

    assert npt["define"] == "-DPOSRES_BACKBONE -DPOSRES_FC=1000"
    assert (npt["gen-vel"], npt["continuation"], npt["pcoupl"]) == ("no", "yes", "C-rescale")
    assert npt["refcoord-scaling"] == "com"

    assert production["nsteps"] == "50000000"
    assert production["nstxout-compressed"] == "5000"
    assert "define" not in production and "refcoord-scaling" not in production

    for stage in (nvt, npt, production):
        assert (stage["integrator"], stage["dt"], stage["tau-t"]) == ("sd", "0.002", "1")
        assert (stage["rvdw-switch"], stage["rvdw"], stage["rcoulomb"]) == ("0.8", "0.9", "0.9")
        assert (stage["ewald-rtol"], stage["fourierspacing"]) == ("1e-4", "0.12")
        assert stage["constraints"] == "h-bonds"


def test_gromacs_script_chains_the_stages(by_engine, tmp_path):
    script = render(by_engine["gromacs"])["run.sh"]
    assert script.count("gmx grompp") == script.count("gmx mdrun") == 4
    assert "-maxwarn" not in script
    # New velocities are drawn after minimization, so only later stages read a checkpoint.
    assert "01-minimize/stage.cpt" not in script
    assert "-t stages/02-nvt/stage.cpt" in script
    assert "-t stages/03-npt/stage.cpt" in script

    path = tmp_path / "run.sh"
    path.write_text(script, encoding="utf-8")
    subprocess.run(["bash", "-n", path], check=True)
    result = subprocess.run(["bash", path], capture_output=True, text=True)
    assert result.returncode == 1
    assert "run mdplex prepare first" in result.stderr


def test_both_engines_get_the_same_protocol(by_engine):
    openmm = json.loads(render(by_engine["openmm"])["protocol.json"])
    gromacs = by_engine["gromacs"]
    for ours, theirs in zip(openmm["stages"], gromacs.stages, strict=True):
        for key in ("name", "steps", "save_steps", "temperature_K", "pressure_bar", "restraints"):
            assert ours[key] == getattr(theirs, key)


def test_openmm_script_compiles(by_engine):
    compile(render(by_engine["openmm"])["run.py"], "run.py", "exec")


def test_minimizing_again_draws_new_velocities(write, raw):
    stages = raw["protocol"]["stages"]
    stages.insert(2, {"stage": "minimize"})
    run = next(run for run in plans(write, raw) if run.experiment.engine.name == "gromacs")
    assert [stage.generate_velocities for stage in run.stages] == [False, True, False, True, False]


def test_dry_run_writes_loadable_configs(tmp_path, capsys):
    config, output = tmp_path / "experiment.yaml", tmp_path / "out" / "runs"
    main(["init", str(config)])
    (tmp_path / "inputs").mkdir()
    (tmp_path / "inputs/receptor.pdb").touch()
    (tmp_path / "inputs/ligand.sdf").touch()
    command = ["run", str(config), "--dry-run", "--output", str(output)]
    assert main(command) == 0
    assert "no simulation was run" in capsys.readouterr().out

    folders = list((output / "example-complex").iterdir())
    assert len(folders) == 6
    for folder in folders:
        # Input paths are rewritten, so they still resolve from the run folder.
        load_config(folder / "config.resolved.yaml", check_files=True)
        assert json.loads((folder / "run.json").read_text())["status"] == "planned"

    assert main(command) == 1
    assert "already exists" in capsys.readouterr().err


def test_real_runs_are_refused(tmp_path, capsys):
    config = tmp_path / "experiment.yaml"
    main(["init", str(config)])
    assert main(["run", str(config)]) == 2
    assert "not available yet" in capsys.readouterr().err
