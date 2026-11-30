# gcpaths

From a molecular dynamics (MD) trajectory to generalized-correlation residue graphs, their optimal paths, and the
residues that route them.

## The idea

Residues of a protein move together. gcpaths turns an MD trajectory into one graph per time window:

- **node**: a residue;
- **edge**: two residues that stay in contact;
- **weight**: how strongly their motions are correlated, the generalized correlation r, from 0 (independent) to 1
  (fully coupled).

A chain of strongly correlated contacts between two parts of the protein is an **optimal path**. A residue that many
optimal paths pass through is a **router**.

## Pipeline

```
MD trajectory + hyperparameters
   │
   ▼  1. graphs
GC-weighted graphs          saved to folder A
   │
   ▼  2. paths
path results                saved to folder B
   │
   ▼  3. analysis   (routers, ...)
analysis results            saved to folder C
   │
   ▼  4. report
report
```

Each stage reads only the folder of the stage before it, so each can be rerun on its own.

### 1. graphs: GC-weighted graphs

You give the trajectory and its topology, the hyperparameters and folder A.

1. Make the molecules whole across the periodic box; optionally skip a warm-up and stop at a chosen time.
2. Split the frames into N equal time windows. Each window becomes one graph.
3. Fit every frame onto the first one, so that only the internal motion is left.
4. Join two residues (not neighbours in sequence) by an edge when their closest heavy atoms are within the cutoff in
   more than the persistence fraction of the window's frames.
5. Weight each edge by the generalized correlation r of the two C-alpha motions in that window, computed from their
   mutual information.

Folder A gets the residues, the edges of every window with their r, and a record of every setting.

### 2. paths: optimal paths

You give folder A, a set of source residues and a set of target residues (for example every residue of one protein
to every residue of its partner), and folder B.

- Edge length = −ln r, so a short path is a chain of strongly correlated contacts.
- The optimal path from s to t is the shortest path between them, found for every source–target pair in every window.
- Optionally, the near-optimal paths: all paths within D of the optimal length.

Folder B gets, per window, the router share of every residue (the fraction of the paths that pass through it), the
edge share of every edge (the fraction of the paths that use it) and path statistics.

### 3. analysis: routers and more

You give folder B, which windows belong to which run and condition, and folder C.

- Average the shares window → run → condition.
- Find the top routers of each condition, the regions they lie in, and how they change between conditions.
- Further analyses of the path results are added here.

Folder C gets the result tables.

### 4. report

You give folder C.

- Draw the figures and tables and assemble the report.

## Hyperparameters

| hyperparameter | meaning | used for TCR–CD3 |
|---|---|---|
| windows N | number of equal time windows, one graph each | 4 |
| contact cutoff | closest heavy-atom distance of a contact | 4.5 Å |
| persistence | fraction of a window's frames in contact | > 75 % |
| k | neighbours of the mutual-information estimator | 7 |
| warm-up, end | frames left out at the start and the end | first 45 ns (none in ramp runs); from 2 ns before dissociation |
| D | tolerance of the near-optimal paths (length units of −ln r) | 0, 0.05, 0.1, 0.2 |

## Reading the results

- A path marks where motions are strongly correlated, not a signal sent along it.
- A residue can be a router because its contacts are strongly correlated, or simply because the contacts leave few
  other routes. Telling the two apart needs a separate test.

## Built on

dynetan (Melo, Bernardi, de la Fuente-Nunez and Luthey-Schulten, *J. Chem. Phys.* **153**, 134104, 2020) for the
alignment, the contacts and the generalized correlation (Lange and Grubmüller, *Proteins* **62**, 1053, 2006); SciPy
for the shortest paths.

## Install

```
conda env create -f environment.yml -p <prefix>
conda activate <prefix>
pip install --no-deps "dynetan @ git+https://github.com/melomcr/dynetan.git@a99905a46b522486221b9e312a8681069fb8a3da"
pip install --no-deps -e .
```

The demo notebook also needs a Jupyter kernel: `pip install ipykernel` (and `nbconvert` to run it from the shell).

## Use

Stage 1 is one function. It takes a YAML settings file, or a dict with the same keys;
`configs/graphs_tcr_cd3.yaml` is an annotated example.

```python
import gcpaths

result = gcpaths.build_graphs("settings.yaml", cores=8)
result.folder      # folder A
result.index       # one row per run: status, windows, edges, ...
result.failed      # runs that failed in this call
```

The same from the shell:

```
gcpaths graphs settings.yaml --dry-run            # frames and windows of every run, nothing computed
gcpaths graphs settings.yaml --cores 16           # every run
gcpaths graphs settings.yaml --run <run id>       # one run, e.g. one SLURM array task
```

Folder A then holds `settings.yaml`, `index.csv` and `runs/<run id>/` with `nodes.parquet`, `graphs.parquet`,
`edges.parquet` and `provenance.json`. A folder takes runs of one set of method settings only.

`notebooks/demo.ipynb` walks through the pipeline on three TCR–CD3 runs (one without force, one at 200 pN, one ramp),
with figures; its section 1 covers stage 1.

Tests: `pytest` runs the fast tests; `pytest -m regression` compares stage 1 with the stored TCR–CD3 graphs and needs
their data (see `tests/test_regression_graphs.py`).

## Status

Under construction (2026-11-30). Stage 1 (graphs) is written and tested: with `configs/graphs_tcr_cd3.yaml` it
reproduces the stored TCR–CD3 graphs value for value. Stages 2–4 follow. The code is ported stage by stage from the
tested analysis scripts of the TCR–CD3 project (`PLAN.md`).
