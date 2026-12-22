from collections.abc import Callable
from importlib.resources import files
from pathlib import Path
from typing import Any

import pytest
import yaml


@pytest.fixture
def raw() -> dict[str, Any]:
    """The shipped template as a dictionary."""
    text = files("mdplex").joinpath("templates/protein-ligand.yaml").read_text("utf-8")
    return yaml.safe_load(text)


@pytest.fixture
def write(tmp_path: Path) -> Callable[[dict[str, Any]], Path]:
    def _write(data: dict[str, Any]) -> Path:
        path = tmp_path / "experiment.yaml"
        path.write_text(yaml.safe_dump(data, sort_keys=False), encoding="utf-8")
        return path

    return _write
