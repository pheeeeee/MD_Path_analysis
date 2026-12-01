# PLAN — gcpaths

Development plan of the repository, one section per stage of the pipeline in `README.md`. Version 1.3 (2026-11-30):
section 1, stage 1 `graphs`, confirmed by the user and implemented, with the entry function of 1.9; section 2, stage 2
`paths`, draft for confirmation (revision log). Points marked **[confirm]** are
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

## 2. Stage 2 `paths`: GC-weighted graphs → optimal and near-optimal paths

### 2.1 Goal

Given folder A, a residue set A, a residue set B and a list of tolerances D, find for every window of every run the
optimal path, and if asked the near-optimal paths, between each residue of A and each residue of B. Store what the
later analysis needs in a folder the user names (folder B), or every path if asked (`saving_all`). Function and inputs
as specified by the user (2026-11-30): folder A, A, B, D (default 0), `saving_all`, `saving_dir`.

With the settings of the TCR–CD3 project, the results must equal those of the project's path code (the redo study,
`studies/2026_11_20_full_gc_weighted_graph_analysis_redo/results/subopt/`) number for number (section 2.9).

### 2.2 Source

Ported from the TCR–CD3 project, method unchanged:

| file | sha256 | what is taken |
|---|---|---|
| redo study `scripts/subopt/subopt_core.py` | 00897da3fac8013c… | the exact enumeration of near-optimal paths (depth-first search bounded by the distance to the target, nested D bins, cap with fallback), its router, edge and region counters, the path lists and their check |
| redo study `scripts/subopt/subopt_paths.py` | f1b983a8a21d42d7… | the driver of one window: graph, Dijkstra, enumeration, checks, tables |
| redo study `scripts/subopt/region_subopt.py` | e8eec41b083f3b64… | region shares at every D |
| redo study `scripts/subopt/test_subopt_core.py` | 3de775a2c0364e0a… | brute-force tests of the enumeration (networkx) |
| router-redundancy study `scripts/redundancy/rr_core.py` | 9848f656b7352bb9… | `d0_shares`: exact shares at D = 0 with every tied optimal path counted |
| router-redundancy study `scripts/redundancy/test_rr_core.py` | d48d712aff7f095c… | its tests, tied graphs included |

Not taken: the redo study's extra per-pair statistics (redundancy ρ, paths with more than one TCR–CD3 contact,
distinct and effective contacts), its closeness and betweenness tables over all pairs, and its TCR–CD3 crossing and
entry tables. Neither the redo study's report nor the router-redundancy study used the first two; the crossing and
entry shares follow from the edge shares in stage 3.

### 2.3 Layout **[confirm C10]**

```
gcpaths/paths/
├── selection.py    A, B and regions: residue specifications → node indices of folder A (2.4)
├── core.py         Numba kernels: enumeration, counters, path lists, exact D = 0 shares (ported, 2.2)
├── window.py       one window: graph, Dijkstra, trees, shares, enumeration, checks (2.6, 2.8)
├── store.py        folder B: settings guard, tables, index, provenance, atomic writing (2.7)
└── run.py          find_paths: every run of folder A in turn (2.4)
```

`gcpaths/graphs/store.py` gains a reader of folder A (tables of a run, the weights of a window), used here and by
stage 3.

### 2.4 Function and inputs **[confirm C11, C12, C13]**

```python
gcpaths.find_paths(
    graphs_dir,                 # folder A, written by stage 1
    A, B,                       # residue specifications (below)
    D=0,                        # 0, or a list of tolerances, each 0 <= D <= 1, in units of -ln r
    saving_all=False,           # True: save every path (limit below)
    saving_dir=None,            # folder B (required)
    runs=None,                  # run ids of folder A (default: every complete run)
    cores=1,
    cap=1_000_000,              # paths per pair at most; see 2.6
    max_saved_paths=10_000_000, # saving_all: paths per window at most
    regions=None,               # optional: {name: residue specification}, at most 64 regions
    force=False,                # recompute runs that are already complete
)                               # -> PathsResult: folder, index, failed
```

The command `gcpaths paths settings.yaml [--run RUN_ID ...] [--cores N] [--force]` reads the same keys from a YAML
file and calls the function; `configs/paths_tcr_cd3.yaml` and `configs/paths_cdr_stalk.yaml` will be the examples.

- **Residues.** Residue numbers repeat across chains (in the TCR–CD3 graphs 216 of 248 do: residue 25 is `d:25`,
  `g:25` and `n:25`), so a residue is named with its chain. A residue specification is a list whose items are:
  - `"n:230"`: a node id of folder A (chain label and residue number);
  - `["F", 230]`: a segid and a residue number;
  - `["F", 224, 232]`: a segid and an inclusive range of residue numbers;
  - `["F"]`: a whole chain;
  - `"TCR"`: a group of folder A's settings (`system.groups`).

  Every residue must exist in folder A, and all runs used must share one node table; otherwise the call stops before
  any computation.
- **Pairs.** The pairs are the unordered pairs {s, t} with s in A, t in B and s ≠ t, each counted once (the graph has
  no direction). A pair is stored with its A residue as source; a pair whose two residues are both in A and in B is
  stored with the lower node index as source.
- **D.** D = 0 alone: optimal paths only. A list: D = 0 is always added (the near-optimal paths are measured from the
  optimal length), and the values are sorted and deduplicated. A path within D has a strength exp(−L) of at least
  exp(−D) times that of the optimal path: 95, 90 and 82 % for D = 0.05, 0.1 and 0.2.
- **One pair set per call**, one folder B per pair set (for TCR–CD3: one folder for TCR → CD3, one for CDR → stalk).
- **Result.** As `build_graphs`: bad inputs, unknown residues or runs and a folder B of other settings raise; a run
  that fails is recorded with status failed and listed in `failed`; complete runs are skipped.

### 2.5 Definitions (as the project's path code, redo study PLAN2.md 2.1–2.4)

For window m of a run: graph G_m with the edges and weights r of folder A; edge length d = max(−ln clip(r, 1e−12, 1),
1e−9). A path P is simple (no residue twice); L(P) = Σ d along P; L*(s, t) = min L (Dijkstra); the pair is reachable
when L* < ∞. For D ≥ 0, S_D(s, t) = {P : L(P) ≤ L*(s, t) + D}, with lengths compared to 1e−9, and N_D = |S_D|; S_0 holds
every optimal path, ties included.

A pair enters at D when it is reachable and not capped at D (2.6); R_D is the set of entering pairs of the window. Each
entering pair counts 1, and each of its N_D paths 1/N_D:

- **router share** of residue v: b_D(v) = (1/|R_D|) Σ_{(s,t) ∈ R_D} (1/N_D) Σ_{P ∈ S_D} 1[v is an interior residue of P];
- **edge share** of edge e: f_D(e), the same with 1[e ∈ P]; Σ_e f_D(e) − Σ_v b_D(v) = 1 in every window with entering
  pairs;
- **region share** of region G (if regions are given): g_D(G), the same with 1[P has an interior residue in G], so a path
  through several residues of G counts once.

The raw counts (paths through v, along e, through G, without the 1/N_D weights) are stored as well.

### 2.6 One window, in order

1. Build the graph of the window from folder A; number its edges.
2. Dijkstra from every target residue (scipy): distances and the predecessor trees. A tree gives, for each residue, the
   next residue on its way to the target, so one optimal path of every pair can be rebuilt from it.
3. D = 0: the exact router and edge shares with every tied optimal path counted, by path counting on the shortest-path
   graph (`d0_shares`, Brandes 2001), and the number of optimal paths of each pair (1 unless there are ties; the
   project's GC graphs had none).
4. D > 0, if asked: the exact enumeration of the project's code, one search per pair with the largest D: a partial path
   is extended only while its length plus the distance to the target stays within L* + D; each path goes into the bin
   of the smallest D that holds it. A pair that reaches `cap` paths is searched again with the next smaller D and
   counts as capped at the larger D. Pairs are processed in a fixed shuffled order (seed 0) in parallel chunks.
5. Regions, if given: a second search with the same order, D and cap counts the region shares (as the project's
   `region_subopt.py`; regions are bit masks, hence at most 64). A call with regions takes about twice as long.
6. `saving_all`: the paths are counted first, then listed for every D whose path total in the window stays within
   `max_saved_paths` (the sets are nested, so the saved D are the smallest ones); a larger D is not listed, and the
   summary and the provenance say so. At D = 0 the window has one path per pair unless there are ties.
7. Checks (2.8), then the tables of the window.

Cost, from the project's runs on 8 cores: a run of four windows with both TCR–CD3 pair sets and D up to 0.2 took 0.5–2
minutes, and 12.5 minutes for the 150 pN run, whose last window has the shortest edges. With `saving_all`, a path takes
about 18 bytes on disk (Parquet), so the default limit of 10⁷ paths is about 180 MB per window.

### 2.7 Folder B **[confirm C14]**

```
folderB/
├── settings.yaml        A and B as resolved node lists, D, cap, saving_all, max_saved_paths, regions; folder A's path
│                        and settings hash; gcpaths version; the hash of all of these
├── index.csv            one row per run: status, windows, pairs, reachable, capped at the largest D, minutes
└── runs/<run_id>/
    ├── routers.parquet  window, D, node_index, node_id, share, paths            (residues with paths only)
    ├── edges.parquet    window, D, source_index, target_index, weight r, share, paths   (edges with paths only)
    ├── pairs.parquet    window, source_index, target_index, reachable, L_opt, n_edges (of the tree's optimal path),
    │                    ties (optimal paths), and per D > 0: N_d<D>, capped_d<D>
    ├── trees.parquet    window, target_index, node_index, next_index (-1: the target itself, or unreachable)
    ├── summary.csv      window, D: pairs, reachable, entering, capped, paths, median and largest N, paths saved
    ├── regions.parquet  window, D, region, share, paths                         (only with regions)
    ├── paths.parquet    window, source_index, target_index, length, excess, d_bin, nodes   (only with saving_all)
    └── provenance.json  folder A run and its provenance sha256, settings, code identity, timings, checks, status
```

- Residues are given by `node_index`, the row of folder A's `nodes.parquet`, with `node_id` where it helps reading.
- **Guard**: folder B takes runs of one set of settings only (the hash of `settings.yaml`), and only from the folder A
  it names (its settings hash).
- **Skipping**: a complete run is skipped only if its folder A run is unchanged (the same provenance sha256); a run
  whose folder A run was recomputed is computed again.
- Writing per run into a temporary folder renamed into place, and `index.csv` rebuilt from the provenance files, as in
  folder A.
- Size, from the project's outputs for one run of four windows with D up to 0.2: about 15,000 router rows and 41,000
  edge rows for both pair sets together; for TCR → CD3, 620,000 pair rows (18 MB in the project's table, which has more
  columns) and 1.1 million tree rows (342 targets × 802 residues × 4 windows).

### 2.8 Checks (every window; the run's status is `complete` only if all pass)

1. Reachability: the pairs reachable in the enumeration are those reachable by Dijkstra.
2. D = 0 against the enumeration (when D > 0 is asked or `saving_all`): the same number of optimal paths for every
   pair, and the same router and edge shares (1e−12).
3. Identities at every D with entering pairs: Σ_e f_D(e) − Σ_v b_D(v) = 1 (1e−9); raw counts: paths along edges minus
   paths through interior residues = number of paths, exactly.
4. Trees: for every reachable pair, the path rebuilt from the tree has length L* (1e−9) and `n_edges` edges.
5. Path lists (`saving_all`): right ends, no residue twice, every step an edge, length and D bin right; the counts of
   paths, of routers and of edges recounted from the lists equal the counters.
6. Regions: with D = 0, the region counts recounted from the trees equal the region counter.

### 2.9 Tests and acceptance **[confirm C15]**

- **Fast tests** (synthetic, no MD data): the ported brute-force tests (networkx enumeration of every simple path on
  random graphs, tied graphs and the cap fallback included); residue specifications (every form, unknown residues and
  overlapping A and B); the guard and the skipping rule of folder B; the `saving_all` limit; trees.
- **Regression test** (needs the project's data; skipped otherwise): `find_paths` on the folder A of the demo notebook
  (unforced `cmd.original`, 200 pN `run01`, ramp `run04`; equal to the project's graphs) with D = [0, 0.05, 0.1, 0.2],
  for both pair sets of the project: TCR → CD3 (groups `TCR` and `CD3`) and CDR → stalk (the 46 CDR residues and the
  last 12 residues of each CD3 chain, from the redo study's `residue_sets.json`). Pass: router and edge shares equal
  the redo study's `results/subopt` to 1e−12 and their path counts exactly; entering, capped and path totals per
  window exactly; with `saving_all` up to D = 0.1, the CDR → stalk paths equal the redo study's stored path lists. With
  the project's region file (outside the repository), the region shares equal the redo study's `results/region_subopt`.
- Stage 2 is done when every test passes; then section 2 of the demo notebook.

### 2.10 Not in stage 2

Averaging windows → runs → conditions, top routers, entry and crossing shares, region shares at D = 0 from the trees,
changes with force (stage 3); a tolerance scaled by the window's mean edge length (an option for later); betweenness
over all pairs and closeness; hop-only and shuffled graphs (router-redundancy study).

### 2.11 Points to confirm

- **C10** Layout: `gcpaths/paths/` with selection, core, window, store and run; a folder A reader in `graphs/store.py`.
- **C11** Residue specifications: node ids, [segid, resid], [segid, first, last], [segid], group names; unknown
  residues stop the call.
- **C12** Pairs: unordered A × B pairs without s = t, each counted once; one pair set per call and folder B.
- **C13** D: tolerances in units of −ln r, each between 0 and 1, D = 0 always included; cap of 10⁶ paths per pair with
  fallback, as in the project; regions optional, at most 64, counted by a second search; `saving_all` with a limit of
  10⁷ paths per window.
- **C14** Folder B as in 2.7: routers, edges, pairs, trees and summary always; regions and paths when asked; the guard
  and skipping rules.
- **C15** Regression on the three runs of the demo notebook against the redo study's results, both pair sets, D up
  to 0.2.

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
- v1.3 (2026-11-30): section 2, stage 2 `paths`, from the user's specification of the function (folder A, A, B, D with
  default 0, `saving_all`, `saving_dir`) and the additions agreed in chat (residues named with their chain, D always
  with 0 and a cap per pair, a size limit for `saving_all`, every run and window of folder A, pair counts per window,
  optional regions, unordered pairs, a result object); draft for confirmation (C10–C15).
