# mdplex: Product Requirements Document

Status: Draft v0.2 (for discussion)
Author: Engki Nandatama
Last updated: 2026-12-22

## 1. Summary

mdplex is a config-driven toolkit, CLI, and pipeline for molecular dynamics (MD)
simulation. One declarative config file describes the whole experiment: the
system, force field, simulation engine, protocol, parameters, and analysis.
Switching from GROMACS to OpenMM, or from AMBER to CHARMM, means editing a few
lines of config instead of rewriting scripts.

The name reads two ways, and both are intended:

- **MD complex**: it handles molecular complexes (protein–ligand first, then
  protein–protein, membranes, nucleic acids, and beyond).
- **MD multiplex**: one experiment definition is multiplexed across engines,
  force fields, and replicas.

Tagline (draft): *One config. Any engine. Reproducible MD.*

The question mdplex helps answer: **does a protein–ligand conclusion survive a
change of force field, engine, or replica?** It starts from a raw PDB and a
docked pose, and treats the comparison as the main output.

## 2. Problem

Running MD today means committing to an engine and force field early, then
writing engine-specific glue code:

- GROMACS needs `.mdp` files, `gmx` command chains, and topology handling.
  OpenMM needs Python scripts. The same protocol is written twice in two
  different languages.
- Ligand parametrization (GAFF2, OpenFF) uses separate tools whose outputs must
  be converted per engine, and conversion errors are silent.
- Comparing force fields or engines for the same system requires duplicating
  and hand-editing pipelines, so it is rarely done.
- Provenance is weak. Months later it is hard to know exactly which parameters,
  software versions, and seeds produced a trajectory.
- Analysis is ad hoc: every project re-implements RMSD, RMSF, contacts, and
  plots.

## 3. Goals and non-goals

### Goals

1. A single validated config file defines a complete MD experiment.
2. The same config runs on GROMACS or OpenMM with physically equivalent
   settings and identical parameters.
3. Protein–ligand systems work end to end by v0.3, from input structures to
   an analysis report.
4. Every run is reproducible: resolved config, software versions, seeds, and
   input hashes are recorded automatically.
5. Sweeps (force field × engine × replica) and their comparison are part of the
   first releases. Users can plan and inspect them without running any MD.
6. A standard analysis suite and report come out of every run.
7. Released as a public tool (PyPI, bioconda, container images), following the
   same release standard as primerlab.

### Non-goals

- Writing a new MD engine. Integrators, PME, and constraints come from
  GROMACS and OpenMM. mdplex is the orchestration layer.
- Writing new force fields or a new parametrization method. mdplex wraps
  established ones (OpenFF, GAFF2, AMBER, CHARMM).
- A GUI in the first releases. The CLI and config are the interface; an HTML
  report covers visualization.
- Docking. mdplex takes docked poses as input.

## 4. Target users

- Computational biology and chemistry researchers who run MD regularly and
  are tired of rewriting pipelines (primary; including the author).
- Students and new MD users who need best-practice defaults without knowing
  every engine flag.
- Method developers who need fair engine or force-field comparisons.

## 5. Prior art and positioning

| Tool | What it does | Difference from mdplex |
|------|--------------|------------------------|
| PolyzyMD | One YAML config on OpenMM or GROMACS through Interchange, with replicates, provenance, SLURM, and engine parity tests in CI | Closest tool. Focused on enzyme–polymer systems and comparing conditions; expects a prepared PDB; no GAFF or ff19SB found in its source |
| BioSimSpace | Cross-engine interoperability via a Python API | No declarative config found |
| drMD | YAML-driven OpenMM runs | Single engine |
| StreaMD, CHAPERONg | Automated GROMACS pipelines | Single engine |
| OpenFE | Free energy workflows | Focused on FEP, not general MD |
| MDAnalysis, MDTraj | Trajectory analysis libraries | Analysis only, no orchestration |

PolyzyMD was checked against its repository on 2026-12-22. The other rows still
need verification before the README and paper are written.

One config on two engines, shared parameters, and provenance are therefore
expected features, not differentiators. mdplex should own:

1. Robustness of protein–ligand conclusions across force fields, engines, and
   replicas, through sweeps and `mdplex compare`.
2. Preparation from a raw PDB plus a docked pose, with every change reported.
3. A full experiment plan (`--dry-run`) that can be reviewed without running MD.

## 6. Design principles

- **Engine-neutral core.** The internal model describes physics (ensemble,
  temperature, timestep, restraints), never engine syntax. Adapters translate.
- **Fail before running.** Invalid or physically inconsistent configs are
  rejected at validation, not after ten hours on a cluster.
- **Best-practice defaults, everything overridable.** A minimal config should
  produce a sound simulation.
- **Explicit over magic.** Every default that mdplex fills in is written to the
  resolved config so the user can see it.
- **Reproducible by construction.** Same config and seed give the same inputs.
- **Small working path first.** One complete path end to end beats many
  half-supported options.

## 7. Scope by release

The pipeline order is config, preprocessing, MD, then analysis. Releases follow
the same order.

### v0.1: Config and experiment planner

- Feasibility check first, in CI: T4 lysozyme L99A with benzene, ff14SB plus
  Sage, exported to both engines, comparing single-point energies and recording
  peak memory. If it fails, revisit the architecture before building on it.
  **Passed on 2026-12-22**, see section 11.
- Repository scaffold, packaging, CI, linting, type checks.
- Config schema (Pydantic), `init`, and `validate`.
- Engine-neutral internal model of the protocol, and sweep expansion.
- `run --dry-run`: resolved config, `.mdp` files, OpenMM scripts, `gmx` command
  list, SLURM scripts. No simulation is run.

### v0.2: Preprocessing

- Input: protein PDB plus ligand SDF (for example a docked pose).
- Missing atoms, protonation at a target pH, ligand parametrization, solvation,
  ions, neutralization.
- Force fields: ff14SB plus OpenFF Sage with TIP3P. OpenFF 3.0 (Rosemary, with
  OPC3) once its final release is out. GAFF2 follows.
- Topologies for both engines, with an energy equivalence test in CI.

### v0.3: MD, analysis, and comparison

- Protocol: minimization, NVT and NPT with restraints, release, production.
- Local sequential execution on both engines, with checkpoint and resume.
- Analysis: protein and ligand RMSD, RMSF, radius of gyration, contacts,
  hydrogen bonds, ligand–pocket distance, and thermodynamic time series.
- Replicas, `mdplex compare`, provenance record, HTML report.
- Tested only with very short runs of small systems.

### v1.0: Scientific validation (needs HPC or cloud GPU)

- Ensemble equivalence and the long case study runs (section 11).
- Snakemake backend for cluster execution, `mdplex rerun`, JOSS paper.

### Later

- MM-GBSA and MM-PBSA, ProLIF fingerprints, clustering, PCA.
- Protein only, protein–protein, nucleic acids, membranes, metals, covalent
  ligands.
- ff19SB and CHARMM36m. Both use CMAP terms, which Interchange cannot import
  from OpenMM as of 2026-12-22, so they need another parametrization route.
- Enhanced sampling, and free energy through tools such as OpenFE.

### Compute policy

- Default local work is limited to unit tests, dry runs, and golden-file tests.
- Parametrization, single-point energies, and picosecond runs go to GitHub
  Actions. Running them locally is opt-in, with capped threads.
- Production MD is never part of the tests or the release process before v1.0.
- Every example output in the repository is produced by the code. Synthetic test
  data is labelled as synthetic. The README states that production use is not
  yet validated until v1.0.

## 8. Functional requirements (v0.1 to v0.3)

### 8.1 Config

- FR-1: The experiment is defined in a single YAML file.
- FR-2: The schema is versioned (`schema_version`) so old configs keep
  working or fail with a clear migration message.
- FR-3: `mdplex validate` checks types, units, file existence, and physical
  consistency (for example, a 4 fs timestep requires hydrogen mass
  repartitioning; NPT requires a barostat).
- FR-4: Units are explicit in field names or values (`time_ns`,
  `temperature_K`), never implied.
- FR-5: `mdplex init` writes a commented template config for a chosen system
  type.

Draft config:

```yaml
schema_version: 1
project: example-complex

system:
  receptor: inputs/receptor.pdb
  ligands:
    - {file: inputs/ligand.sdf, name: LIG}
  ph: 7.4
  box: {shape: dodecahedron, padding_nm: 1.0}
  solvent: {ions: {salt: NaCl, conc_M: 0.15, neutralize: true}}

forcefield:
  protein: amber/ff14SB
  ligand: openff-2.3.0
  water: tip3p
  # alternative: a single force field for protein, ligand, and water
  # unified: openff-3.0.0

engine:
  name: gromacs                 # or openmm
  platform: auto                # CUDA, OpenCL, CPU

protocol:
  defaults: {timestep_fs: 2, constraints: h-bonds, cutoff_nm: auto}  # auto: from the force field
  stages:
    - {stage: minimize, max_steps: 50000}
    - {stage: nvt, time_ns: 0.1, temperature_K: 300, restraints: heavy-atoms}
    - {stage: npt, time_ns: 1.0, pressure_bar: 1.0, restraints: backbone}
    - {stage: production, time_ns: 100, save_every_ps: 10}

replicas: 3
seed: 42

sweep:                          # optional, expands to one run per combination
  engine.name: [gromacs, openmm]

analysis:
  - rmsd: {selection: protein-backbone}
  - rmsd: {selection: ligand, fit: protein-backbone}
  - rmsf
  - contacts: {cutoff_nm: 0.4}
  - hbonds

report: html
```

### 8.2 System preparation

- FR-6: Fix missing atoms and add hydrogens (PDBFixer), with protonation at
  the configured pH. The first version uses standard pKa values and warns about
  it; PROPKA follows. Chains with internal gaps are refused, not modelled.
- FR-7: Parametrize once with OpenFF (GAFF2 later), then export the full
  system to each engine from the same parametrized object (OpenFF
  Interchange), so both engines see identical parameters.
- FR-8: Solvate, add ions, and neutralize according to config.
- FR-9: Write a prepared-system summary: atom counts, net charge, box size,
  force field versions, and any warnings.

### 8.3 Simulation

- FR-10: Each protocol stage maps to engine-specific inputs through an
  adapter: `.mdp` and `gmx` commands for GROMACS, a `Simulation` object for
  OpenMM.
- FR-11: Both engines use Langevin dynamics with the same friction, so a
  comparison is not blurred by different thermostats (`sd` in GROMACS,
  `LangevinMiddleIntegrator` in OpenMM). Pressure coupling differs by necessity:
  C-rescale in GROMACS, Monte Carlo in OpenMM. Both sample the NPT ensemble.
- FR-12: Positional restraints with configurable selections and force
  constants, released gradually across stages.
- FR-13: Optional hydrogen mass repartitioning to allow 4 fs timesteps.
- FR-14: Checkpointing so interrupted runs resume.
- FR-15: GPU detection with fallback to CPU.

### 8.4 Analysis and report

- FR-16: Analysis runs on any engine's output through a common trajectory
  layer (MDAnalysis), after automatic imaging, centering, and fitting.
- FR-17: Every analysis writes tidy tables (CSV or Parquet) and figures.
- FR-18: `mdplex report` produces a single HTML report with system summary,
  equilibration checks, and analysis results.

### 8.5 Provenance

- FR-19: Each run stores the resolved config (all defaults filled in),
  versions of mdplex, engine, force fields, and key libraries, seeds, input
  file hashes, host and GPU info, and wall-clock time.
- FR-20: `mdplex rerun <run_dir>` repeats a run from its provenance record
  (v1.0). Results agree statistically; identical trajectories are not promised.
- FR-21: `mdplex run --dry-run` writes every engine input and command without
  running a simulation.

### 8.6 CLI

```
mdplex init        create a template config
mdplex validate    check a config without running anything
mdplex prepare     build the simulation-ready system
mdplex run         run the protocol (--dry-run writes the inputs only)
mdplex analyze     run the configured analyses
mdplex report      build the HTML report
mdplex compare     compare runs across engines or force fields
mdplex rerun       reproduce a run from its provenance           (v1.0)
```

### 8.7 Output layout

Every engine and replica that simulates the same system shares one prepared
folder, so all of them see identical parameters.

```
runs/<project>/systems/<system_id>/
  system.json       summary, changes, warnings, versions, file hashes
  system.*          topology, coordinates, and parameters for both engines
runs/<project>/<run_id>/
  config.resolved.yaml
  provenance.json
  stages/           one folder per protocol stage, with logs and checkpoints
  trajectory/       production trajectory and processed (imaged, fitted) copy
  analysis/         tables and figures
  report.html
```

## 9. Architecture

```
config.yaml
   |
   v
Config layer (Pydantic schema, validation, defaults resolution)
   |
   v
Engine-neutral model (System, ForceFieldSpec, Protocol, Stage)
   |
   v
Preparation (PDBFixer, protonation, OpenFF, Interchange)
   |
   +--> GROMACS adapter --> gmx
   +--> OpenMM adapter  --> openmm
   |
   v
Trajectory layer (MDAnalysis) --> Analysis plugins --> Report
```

- Adapters implement one interface, so adding an engine does not touch the
  core.
- Analyses are plugins registered by name, so the config can list them and
  third parties can add their own.
- Execution has two modes: local sequential (v0.3) and Snakemake-backed for
  clusters (v1.0).

## 10. Non-functional requirements

- Python 3.12+ (required by current OpenFF Interchange), typed, with `mypy` and `ruff` in CI.
- Tests:
  - unit tests for schema and adapters (no engine needed);
  - golden-file tests comparing generated `.mdp` files and OpenMM system XML;
  - small integration tests (alanine dipeptide, a small protein–ligand
    complex) with very short runs in CI;
  - a cross-engine equivalence test: same system, single-point energy
    within tolerance in GROMACS and OpenMM.
- Distribution: PyPI, bioconda, Docker and Apptainer images (as for primerlab).
- Documentation: quickstart, config reference generated from the schema,
  tutorials, and a "how mdplex maps your config to each engine" page.
- License: MIT (proposed).
- Citation: `CITATION.cff`, and a JOSS paper after v1.0 validation.

## 11. Validation strategy

Scientific correctness matters more than features. mdplex must show that its
defaults produce sound simulations. Item 1 runs in CI from v0.2; items 2 and 3
need HPC or cloud GPU and gate v1.0:

1. Energy equivalence: identical parametrized systems give matching
   single-point energies in both engines.
2. Ensemble equivalence: short runs of a benchmark system give matching
   average temperature, density, and energy distributions in both engines.
3. Literature reproduction: reproduce a published protein–ligand MD result
   (RMSD behaviour, key contacts) as a case study for the docs and paper.
   Proposed system: T4 lysozyme L99A with benzene.

Feasibility result (2026-12-22, commit 7c8cbe3): the solvated 30,702-atom
T4L/benzene system, parametrized once, gave GROMACS 2026.3 and OpenMM 8.6.1
energies within 2e-6 relative for every term (limit 1e-4). Protein charges and
Lennard-Jones parameters matched OpenMM's own ff14SB. Peak memory was 1.9 GB.
Dynamics and the benzene parameters were not checked. Consequences for the code:

- Every atom needs a name and residue data, including water and ions. Without
  them the GROMACS export fails for the ligand and the CIF file is unreadable.
- Interchange guesses the constraints it writes to `.mdp`, so mdplex writes its
  own `.mdp` files from the config.
- ff14SB must be loaded after Sage, because later files take precedence.

`integration/check.py` repeats these checks on every change, using the files
that `mdplex prepare` and `run --dry-run` write. What it has shown so far:

- GROMACS at its default PME tolerance (1e-5) and a 0.12 nm grid was off by
  about 20 kJ/mol for 30,000 atoms, so mdplex sets 1e-4, as in OpenMM.
- Mixed-precision GROMACS adds a rounding error of about 25 kJ/mol to the
  total. In double precision with a fine grid the engines agreed to 2 kJ/mol.
- Preparing twice on one machine gives identical files. Other CPU models may
  change coordinates in the last digits.

## 12. Success metrics

- A new user goes from install to a finished protein–ligand run and report
  with only a config edit and two commands.
- The same config runs unchanged on GROMACS and OpenMM, and `compare` shows
  equivalence within documented tolerance.
- Switching engine requires changing one config line.
- Every run in the repository examples can be repeated with `rerun` (v1.0).

## 13. Risks

| Risk | Mitigation |
|------|------------|
| Engine settings do not map one to one (thermostats, cutoffs, dispersion correction) | Document each mapping; validation test per setting; warn where equivalence is approximate |
| Ligand parametrization fails on unusual chemistry | Clear errors, user-supplied parameter override, GAFF2 path later |
| Dependency weight (OpenFF, AmberTools, GROMACS) makes installation painful | Conda environment and containers as the primary install route |
| Scope creep | Strict release gates; nothing from the next release before the current one ships |
| Overlap with existing tools, above all PolyzyMD | Lead with the differentiators in section 5; recheck before each release |
| No HPC access yet | Compute policy in section 7; long runs gate v1.0 only |
| Interchange export problems or high memory use | Feasibility check at the start of v0.1 |

## 14. Decisions and open questions

Proposed defaults, open to change:

- CLI on top of a thin Python API.
- Sage as the default ligand force field.
- Run IDs: readable name plus a short config hash.
- Local execution first, Snakemake for v1.0.
- License: MIT.

Still open:

1. Minimum GROMACS and OpenMM versions (only 2026.3 and 8.6.1 tested so far).
2. Which published result to reproduce for the v1.0 case study.
3. Where the long runs will happen (HPC or cloud GPU).
