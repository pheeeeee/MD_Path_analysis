# PLAN — gcpaths

Development plan of the repository, one section per stage of the pipeline in `README.md`. Version 1.2 (2026-11-30):
section 1, stage 1 `graphs`, confirmed by the user and implemented, with the entry function of 1.9 (revision log). Points marked **[confirm]** are
proposals with a default; no code is written before the user confirms.

## 1. Stage 1 `graphs`: MD trajectory → GC-weighted graphs

### 1.1 Goal

Given MD trajectories and one YAML settings file, compute one GC-weighted residue graph per time window of every run
and store the graphs in a folder the user names (folder A). With the settings of the TCR–CD3 project, the output must
equal the graphs stored by the project's pipeline `dynetan_gc` (implementation 1.2.0), number for number (section 1.7).

### 1.2 Source

Ported from the project's pipeline `tcr_cd3_network_results/methods/dynetan_gc/code/` (implementation 1.2.0):
`preprocess_run.py` (sha256 a76b8cac78e1bf4e…), `pbc.py` (53fba39b505d5ec2…) and the tests `test_warmup.py`
(62446781eb9ae1b4…) and `test_node_coordinates.py` (17cd0f5dc07bc556…). The method stays as it is. The code is split
into modules, and what is specific to TCR–CD3 moves into the settings (section 1.4). dynetan stays an external
dependency and is not copied.

### 1.3 Layout **[confirm C1, C2]**

```
gcpaths/                      repository
├── README.md, PLAN.md
├── pyproject.toml            package, dependencies, command `gcpaths`
├── environment.yml           conda environment with fixed versions (section 1.8)
├── gcpaths/                  Python package
│   ├── cli.py                `gcpaths graphs …` (later: paths, analysis, report)
│   └── graphs/               stage 1
│       ├── config.py         read and check the settings, fill the defaults, settings hash
│       ├── trajectory.py     read topology and trajectory (MDAnalysis), select atoms, residue table (nodes)
│       ├── pbc.py            periodic-boundary repair (ported)
│       ├── frames.py         warm-up, end of the run, windows
│       ├── gc.py             every call to dynetan: alignment, contacts, correlation, weight check
│       ├── store.py          folder A: settings guard, index, per-run tables, provenance, atomic write
│       └── run.py            one run from start to end, in the order of section 1.5
├── configs/
│   └── graphs_tcr_cd3.yaml   annotated example: the settings of the TCR–CD3 project
└── tests/                    fast tests on synthetic data, and the regression test (section 1.7)
```

The stage directory is `gcpaths/graphs/`: the later stages become `gcpaths/paths/`, `gcpaths/analysis/` and
`gcpaths/report/` beside it, inside one installable package.

### 1.4 Settings **[confirm C3]**

```yaml
output: /path/to/folderA
system:
  selection: protein                   # heavy atoms only; hydrogens are always left out
  exclude_resnames: [ACE, NME]
  chains:                              # optional, per segid: label (node ids "d:22"), name, unit
    A: {label: d, name: CD3 delta, unit: CD3de}
    # …
  groups: {TCR: [E, F], CD3: [A, B, C, D]}
runs:
  - {id: tcr_cd3_de_ge.cmd.original, condition: unforced, topology: …/structure.pdb, trajectory: …/trajectory.xtc}
  - {id: …ramp…run04, condition: ramp, topology: …, trajectory: …, warmup_ns: 0}     # per-run override
frames:
  warmup_ns: 45                        # frames with t < 45 ns are left out
  end: {dissociation: [TCR, CD3], cutoff_A: 6.0, margin_ns: 2.0}     # or {time_ns: …}, or left out
windows: 4                             # N equal consecutive windows of the kept frames
edges: {cutoff_A: 4.5, persistence: 0.75, exclude_sequence_neighbours: true}
gc: {k: 7}
```

- Defaults: no warm-up, no end cut, chain label = segid; `output`, `runs` and `windows` must be given.
- Dissociation is the first frame in which no heavy atom of the first group lies within `cutoff_A` of a heavy atom of
  the second. This is the same frame as the rupture of 1.2.0, where every CD3 chain has no TCR heavy atom within 6 Å.
- Windows: N equal consecutive blocks of the kept frames; frames after the last block are dropped; N = 1 is the whole
  run **[confirm C7]**. A window must have more frames than k.
- Fixed in the code, as in 1.2.0: one node per residue at its C-alpha; a mass-weighted fit of all selected heavy atoms
  onto the first kept frame; same-residue pairs are never edges; the weight is r = sqrt(1 − exp(−2I/3)).

### 1.5 One run, in order (as in 1.2.0)

1. Read the topology and the trajectory; select the heavy atoms; one node per residue (`trajectory.py`).
2. Repair the periodic boundary in every frame; check that consecutive C-alpha atoms are closer than 5 Å (`pbc.py`).
3. Find the end of the run (dissociation or the given time); keep the frames with t ≥ warm-up and t < end − margin;
   cut them into N windows (`frames.py`).
4. dynetan (`gc.py`, the only module that imports it):
   - hand over the kept frames as an in-memory universe;
   - fit them onto the first kept frame;
   - count the frames in contact per window with dynetan's kernel; an edge is a pair in contact in more than
     persistence × L frames;
   - leave out same-residue and sequence-neighbour pairs;
   - compute the mutual information and r on a universe of the C-alpha atoms only, as 1.2.0 does;
   - recompute 50 random weights per window from the C-alpha coordinates; they must agree to 1e−10.
5. Build the tables and run the 14 validation checks of 1.2.0, then write into folder A (`store.py`).

### 1.6 Folder A **[confirm C4]**

```
folderA/
├── settings.yaml          the settings in full, their hash, the code version and the dynetan commit
├── index.csv              one row per run: run_id, condition, windows, edges, status
└── runs/<run_id>/
    ├── nodes.parquet      one row per residue
    ├── graphs.parquet     one row per window
    ├── edges.parquet      one row per edge and window: residue pair, r, mutual information, contact frames
    └── provenance.json    input files with sha256, settings, code identity, steps and timings, checks, status
```

- **Columns.** The tables have the columns of 1.2.0. `graphs.parquet` drops six columns that describe the project's
  data set and are constant in it (`is_partial`, `has_gap`, `has_discontinuity`, `protocol_mixed`, `protocol_regime`,
  `segments`) and keeps the run's condition. `edges.parquet` is one file, not `edges/part_*.parquet`.
- **Settings guard.** A run is written only when folder A's settings hash equals that of the current settings. New
  settings need a new folder, so results of different settings never mix.
- **Writing.** Each run is written to a temporary folder and then renamed into place. A run that is already complete
  is skipped; `--force` recomputes it.

### 1.7 Tests and acceptance **[confirm C8]**

- **Fast tests** on synthetic data, no MD files:
  - settings: checks and defaults;
  - frame selection: warm-up, end, margin, windows, windows that are too short;
  - store: refuses other settings, skips complete runs, writes atomically;
  - PBC repair of a chain split across a synthetic box.
- **Regression test**, slow; it needs the TCR–CD3 data and runs on PACE. Two runs are computed with the settings of
  the stored `pre4` graphs (`dynetan_gc__win-prerupture-2ns-4equal_wu-cmd45-clamp45-ramp0ns_d-4.5A_p-75pct_k-7__b2409f40`):
  - **runs:** ramp `run04` (no warm-up, 8 ps frames) and 200 pN `run01` (45 ns warm-up, 48 ps frames); both end with
    a dissociation;
  - **pass:** nodes identical, with the chain labels of the example settings; the same windows (frames, times); the
    same edge set; weights, mutual information and contact counts identical.
- Stage 1 is done when every test passes.

### 1.8 Environment **[confirm C5, C6]**

- Python 3.9 with the versions recorded in the 1.2.0 graphs: numpy 1.26.4, scipy 1.13.1, numba 0.60.0, pandas 2.3.1,
  pyarrow 21.0.0, MDAnalysis 2.7.0, pyyaml 6.0.3.
- dynetan 2.2.1 from `git+https://github.com/melomcr/dynetan.git@a99905a` (2.2.1 is not on PyPI; the commit is the
  public archive's head). Only `gcpaths/graphs/gc.py` imports it, so an upgrade later touches one file.
- `environment.yml` creates the environment; `pip install -e .` installs the package and the command `gcpaths`.
- Development runs in a new conda environment on project storage, not in the project's `md` environment.

### 1.9 Function and command (v1.2)

Stage 1 is one function, `gcpaths.build_graphs(settings, runs=None, cores=1, force=False, dry_run=False)`:

- `settings` is the path of a YAML settings file, or a dict with the same keys (one schema, one set of checks;
  relative paths in a dict are taken from the current folder; the dict is not changed).
- It returns a result with `folder` (folder A), `index` (one row per run of folder A; with `dry_run`, the planned
  frames and windows) and `failed` (the runs that failed in this call).
- Bad settings, unknown run ids and a folder A of other settings raise an exception. A run that fails is recorded with
  status failed in its provenance and listed in `failed`; the other runs go on.
- The modules behind it stay separate (section 1.3); the function only drives them.

The command `gcpaths graphs settings.yaml [--run RUN_ID] [--cores N] [--force] [--dry-run]` calls this function and
turns the result into an exit code. Many runs are best run as one SLURM array task per run (`--run`). `--dry-run`
prints each run's kept frames and windows without computing.

### 1.10 Git **[confirm C9]**

- `git init` in `github/gcpaths` (branch `main`); the first commit after the stage-1 tests pass; no GitHub remote yet.
- `github/*/` is added to `MD_TCR_new/.gitignore`, as `overleaf/` and `external/*/` (separate repositories).

### 1.11 Not in stage 1

The paths, analysis and report stages; windows of a fixed number of frames (the project's 625-frame plan); a newer
dynetan; the licence (to be chosen before publishing; dynetan is GPL-3.0-or-later).

### 1.12 Points to confirm

- **C1** Name of stage 1: `graphs`, as in `README.md`; command `gcpaths graphs`.
- **C2** Layout: one installable package `gcpaths/` with one directory per stage, `configs/` and `tests/` at the top.
- **C3** Settings: one YAML file listing the runs, chains, groups, frames, windows, edges and k.
- **C4** Folder A: settings guard, `index.csv`, `runs/<run_id>/` with the tables of 1.2.0 (six bookkeeping columns
  dropped, edges in one file).
- **C5** dynetan 2.2.1 pinned to commit a99905a; all calls in `gc.py`.
- **C6** Python 3.9 and the package versions of the 1.2.0 graphs, in a new environment.
- **C7** Windows: N equal windows only (N = 1 = whole run).
- **C8** Regression: ramp `run04` and 200 pN `run01`, identical to the stored `pre4` graphs.
- **C9** Git: `git init` here, and `github/*/` in the project's `.gitignore`.

## Revision log

- v1.0 (2026-11-30): section 1, stage 1 `graphs`; draft for confirmation.
- v1.0 confirmed by the user (2026-11-30, "계획대로 진행하자"): C1–C9 as proposed.
- v1.1 (2026-11-30): implementation details of section 1, no change of the method.
  1. Settings: besides `end: {dissociation}`, `end: {time_ns, margin_ns}`; `data_root` for relative run paths; a
     relative `output` is taken from the settings file's folder; a run's `end: null` switches the end cut off.
  2. Guard: the hash of `settings.yaml` covers the method settings, the gcpaths version and the dynetan version and
     commit. The sha256 of every stage-1 module is recorded in each run's provenance, not hashed, so a code change
     that alters numbers needs a new gcpaths version.
  3. `--dry-run` reads and repairs each trajectory and finds its end, then prints the kept frames and windows; it runs
     no dynetan step and writes nothing.
  4. `index.csv` is rebuilt from the provenance files after every run.
  5. Frames without a periodic box are not repaired (the project's trajectories all have one).
  6. 1.2.0 ran 14 validation checks, not 13 as v1.0 said; all 14 and the weight check are kept.
  7. Environment `~/r-jli3175-0/conda_envs/gcpaths`: Python 3.9.23 from conda-forge and PyPI wheels pinned to the
     versions of the project's `md` environment (which has Python 3.9.25 and conda-forge builds of numpy, scipy and
     MDAnalysis); dynetan installed from the git commit with `--no-deps`, since its declared dependency nglview (for
     notebooks) pulls in Jupyter. `environment.yml` lists the complete package set.
  8. The example settings `configs/graphs_tcr_cd3.yaml` are the regression settings: 13 runs, `selection: all` (the
     trajectories hold the protein only; with the caps and hydrogens left out this is the atom set of 1.2.0).
- Stage 1 tested (2026-11-30), in the environment of v1.1 (7):
  - 24 fast tests pass (settings, frames, store, periodic-boundary repair).
  - Regression (section 1.7), 8 cores, 19 min: ramp `run04` and 200 pN `run01` equal the stored `pre4` graphs exactly
    (nodes; windows: 4 × 294 and 4 × 967 frames, 938 frames of warm-up removed at 200 pN; 9,732 and 9,410 edges with
    their weights, mutual information and contact counts).
  - Two later fixes outside the computation: `output` and `data_root` must be paths; the index skips runs being
    written. All 26 tests pass again (regression on ramp `run04`).
- v1.2 (2026-11-30): user asked whether stage 1 can be one function and whether that is advisable; proposal (one
  entry function in front of the unchanged modules, settings as a path or a dict of the same keys) confirmed
  ("진행해"). Section 1.9 rewritten; the command calls the function.
  - Code: `gcpaths.build_graphs` (`graphs/run.py`, re-exported by the package) returns a `GraphsResult`;
    `config.resolve` takes a path or a dict (`config.from_dict`; pathlib paths accepted); the command's exit code is 0
    when every run succeeds, 1 when one fails, 2 when the settings cannot be used.
  - Tests (2026-11-30): 32 fast tests pass (new: dict = YAML settings, the dict is not changed, what raises and what is
    a failed run, the command's exit codes); the regression test, now through `gcpaths.build_graphs`, passes on
    ramp `run04` (34 passed). The 200 pN equality of v1.1 was not rerun: the computation did not change.
- Demo notebook (2026-11-30, user: "Make ipynb notebook file to demonstrate the work of this repo. First, make a code
  session with our first step."): `notebooks/demo.ipynb`, section 1 = stage 1 on three runs (unforced `cmd.original`,
  200 pN `run01`, ramp `run04`): settings, dry run, computation, folder A, Figures 1–3 (frames used, edges and
  weights per window, contact maps), a weight matrix with the strongest TCR–CD3 contacts, rerun and settings guard,
  and the comparison with the project's stored graphs. Its results go to `notebooks/demo_output/` (ignored by git).
  The environment gained ipykernel 6.31.0 and nbconvert 7.17.2 (and their dependencies) with every package of
  `environment.yml` unchanged; `pyproject.toml` lists them as the optional `notebook` extra. The notebook hides
  tqdm's "IProgress not found" warning (MDAnalysis imports `tqdm.auto`; no progress bar is used).
