"""Command-line interface."""

from __future__ import annotations

import argparse
import sys
from collections.abc import Sequence
from importlib.resources import files
from pathlib import Path

from mdplex import __version__
from mdplex.config import ConfigError, LoadedConfig, dump_yaml, load_config
from mdplex.dryrun import write_dry_run
from mdplex.prepare import PrepareError, prepare_systems


def main(argv: Sequence[str] | None = None) -> int:
    args = _parser().parse_args(argv)
    if args.command == "init":
        return _init(args.path)
    if args.command == "prepare":
        return _prepare(args.config, args.output)
    if args.command == "run":
        return _run(args.config, args.dry_run, args.skip_files, args.output)
    return _validate(args.config, args.skip_files, args.show_resolved)


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="mdplex", description="Config-driven molecular dynamics.")
    parser.add_argument("--version", action="version", version=f"mdplex {__version__}")
    commands = parser.add_subparsers(dest="command", required=True)

    init = commands.add_parser("init", help="create a template config")
    init.add_argument("path", type=Path, nargs="?", default=Path("experiment.yaml"))

    validate = commands.add_parser("validate", help="check a config without running anything")
    validate.add_argument("config", type=Path)
    validate.add_argument(
        "--skip-files", action="store_true", help="do not check that input files exist"
    )
    validate.add_argument(
        "--show-resolved", action="store_true", help="print the config with all defaults filled in"
    )

    prepare = commands.add_parser("prepare", help="build the simulation-ready systems")
    prepare.add_argument("config", type=Path)
    prepare.add_argument("--output", type=Path, default=Path("runs"), help="default: runs")

    run = commands.add_parser("run", help="write the inputs of every run (needs --dry-run for now)")
    run.add_argument("config", type=Path)
    run.add_argument("--dry-run", action="store_true", help="write all inputs, run nothing")
    run.add_argument(
        "--skip-files", action="store_true", help="do not check that input files exist"
    )
    run.add_argument("--output", type=Path, default=Path("runs"), help="default: runs")
    return parser


def _init(path: Path) -> int:
    template = files("mdplex").joinpath("templates/protein-ligand.yaml").read_text("utf-8")
    try:
        with path.open("x", encoding="utf-8") as handle:
            handle.write(template)
    except FileExistsError:
        print(f"error: {path} already exists", file=sys.stderr)
        return 1
    except OSError as error:
        print(f"error: cannot write {path}: {error}", file=sys.stderr)
        return 1
    print(f"Created {path}")
    return 0


def _load(path: Path, skip_files: bool) -> LoadedConfig | None:
    """Load a config and print its problems and warnings. None means it is invalid."""
    try:
        config = load_config(path, check_files=not skip_files)
    except ConfigError as error:
        for problem in error.problems:
            print(f"error: {problem}", file=sys.stderr)
        return None
    for warning in config.warnings:
        print(f"warning: {warning}", file=sys.stderr)
    return config


def _validate(path: Path, skip_files: bool, show_resolved: bool) -> int:
    config = _load(path, skip_files)
    if config is None:
        return 1
    if show_resolved:
        # Only YAML goes to stdout, so the output can be redirected to a file.
        print(dump_yaml(config.experiment), end="")
        return 0
    print(
        f"{path} is valid: {len(config.variants)} variant(s) x "
        f"{config.experiment.replicas} replica(s) = {config.run_count} run(s)"
    )
    return 0


def _prepare(path: Path, output: Path) -> int:
    config = _load(path, skip_files=False)
    if config is None:
        return 1
    try:
        systems = prepare_systems(config, path.parent, output)
    except (PrepareError, OSError) as error:
        print(f"error: {error}", file=sys.stderr)
        return 1
    for system in systems:
        summary = system.summary
        print(f"{'Already prepared' if system.reused else 'Prepared'}: {system.folder}")
        print(
            f"  {summary['atoms']} atoms, {summary['waters']} waters, "
            f"{summary['cations']} cations, {summary['anions']} anions, "
            f"net charge {summary['net_charge']}"
        )
        for change in summary["changes"]:
            print(f"  changed: {change}")
        for residue, state in summary["protonation"].items():
            print(f"  protonation: {residue} is {state}")
        for warning in summary["warnings"]:
            print(f"warning: {warning}", file=sys.stderr)
    return 0


def _run(path: Path, dry_run: bool, skip_files: bool, output: Path) -> int:
    if not dry_run:
        print("error: running simulations is not available yet; use --dry-run", file=sys.stderr)
        return 2
    config = _load(path, skip_files)
    if config is None:
        return 1
    try:
        folders = write_dry_run(config, path.parent, output)
    except OSError as error:
        print(f"error: {error}", file=sys.stderr)
        return 1
    print("Wrote inputs only; no simulation was run:")
    for folder in folders:
        print(f"  {folder}")
    return 0
