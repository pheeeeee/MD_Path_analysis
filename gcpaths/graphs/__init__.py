"""Stage 1 of gcpaths: generalized-correlation residue graphs from MD trajectories (PLAN.md section 1).

Modules, in the order a run passes through them (run.py drives them):
    config.py      settings: read, fill the defaults, check, hash
    trajectory.py  read the topology and trajectory, select the atoms, repair the periodic boundary
    pbc.py         periodic-boundary repair of one frame
    frames.py      warm-up, end of the run, windows
    gc.py          every call to dynetan: alignment, contacts, generalized correlation, weight check
    store.py       folder A: settings guard, per-run tables and checks, atomic writing, index
"""
