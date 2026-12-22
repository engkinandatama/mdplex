import yaml

from mdplex.cli import main


def test_init_then_validate(tmp_path, capsys):
    path = tmp_path / "experiment.yaml"
    assert main(["init", str(path)]) == 0
    assert main(["validate", str(path), "--skip-files"]) == 0
    assert "2 variant(s) x 3 replica(s) = 6 run(s)" in capsys.readouterr().out


def test_init_does_not_overwrite(tmp_path):
    path = tmp_path / "experiment.yaml"
    path.write_text("keep me", encoding="utf-8")
    assert main(["init", str(path)]) == 1
    assert path.read_text(encoding="utf-8") == "keep me"


def test_validate_reports_problems(tmp_path, capsys):
    path = tmp_path / "experiment.yaml"
    main(["init", str(path)])
    assert main(["validate", str(path)]) == 1
    assert "error: system.receptor: file not found" in capsys.readouterr().err


def test_show_resolved_prints_only_yaml(tmp_path, capsys):
    path = tmp_path / "experiment.yaml"
    main(["init", str(path)])
    capsys.readouterr()
    assert main(["validate", str(path), "--skip-files", "--show-resolved"]) == 0
    resolved = yaml.safe_load(capsys.readouterr().out)
    assert resolved["protocol"]["defaults"]["cutoff_nm"] == 0.9
