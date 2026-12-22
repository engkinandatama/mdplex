# mdplex

Config-driven molecular dynamics for protein–ligand complexes. One YAML file
describes the experiment; mdplex expands it across engines, force fields, and
replicas.

**Status: pre-alpha.** mdplex can validate configs, prepare protein–ligand
systems, and write the GROMACS and OpenMM inputs of every run. It does not run
or analyze simulations itself yet, and it has not been validated for
production use. The roadmap is in [docs/PRD.md](docs/PRD.md).

## Try it

```bash
git clone https://github.com/engkinandatama/mdplex.git && cd mdplex
python3.12 -m venv .venv && source .venv/bin/activate
pip install -e ".[dev]"

mdplex init experiment.yaml
mdplex validate experiment.yaml --skip-files --show-resolved
mdplex run experiment.yaml --dry-run --skip-files
```

`validate` checks types, units, file paths, physical consistency, and every
combination in the sweep. `--show-resolved` prints the config with all defaults
filled in. `--skip-files` leaves out the check that input files exist.

`run --dry-run` writes one folder per run under `runs/`, with the resolved
config, the engine inputs, and a script that runs them. The script stops with a
message until the prepared system files exist.

## Prepare a system

`mdplex prepare` needs OpenFF, OpenMM, PDBFixer, and Packmol from conda-forge:

```bash
conda env create -f environment.yml && conda activate mdplex
pip install --no-deps -e .
mdplex prepare experiment.yaml
```

It repairs the receptor, adds hydrogens, solvates, and parametrizes everything
once for both engines. It lists every change it makes and refuses chains with
gaps, ligands without hydrogens, and clashing poses. Protonation uses standard
pKa values, so check the residues near your ligand.

## License

MIT
