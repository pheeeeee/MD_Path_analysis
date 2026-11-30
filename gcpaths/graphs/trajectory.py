"""Read a run, select its atoms and repair the periodic boundary (PLAN.md 1.5 steps 1-2).

Ported from dynetan_gc 1.2.0 (preprocess_run.py: repair_trajectory, max_consecutive_ca_gap). The atoms come from the
settings (system.selection without hydrogens and without system.exclude_resnames) instead of the project's data set;
frames without a periodic box are left as they are.
"""
from __future__ import annotations

import numpy as np

from .pbc import repair_frame

HYDROGEN_SEL = "(name H* or name [123]H*)"    # dynetan's own hydrogen rule
PBC_GAP_THRESHOLD_A = 5.0                      # a consecutive-CA gap above this means a chain is still split


def selection_string(system):
    s = f"({system['selection']}) and not {HYDROGEN_SEL}"
    if system["exclude_resnames"]:
        s += f" and not resname {' '.join(system['exclude_resnames'])}"
    return s


def max_consecutive_ca_gap(pos_ca, ca_chain):
    gaps = [float(np.linalg.norm(np.diff(pos_ca[ix], axis=0), axis=1).max()) for ix in ca_chain if len(ix) > 1]
    return max(gaps) if gaps else 0.0


def read_and_repair(topology, trajectory, system):
    """The selected heavy atoms of every frame, periodic boundary repaired.

    Returns (atom group, segids in file order, coordinates (frames, atoms, 3) float32, frame times in ps, stats)."""
    import MDAnalysis as mda
    u = mda.Universe(str(topology), *[str(t) for t in trajectory])
    sel = u.select_atoms(selection_string(system))
    if sel.n_atoms == 0:
        raise RuntimeError(f"the selection {selection_string(system)!r} holds no atom")
    segids = [s.segid for s in sel.segments]
    if system["chains"]:
        missing = [s for s in segids if s not in system["chains"]]
        if missing:
            raise RuntimeError(f"segids {missing} are not in system.chains")
    for g, members in system["groups"].items():
        absent = [s for s in members if s not in segids]
        if absent:
            raise RuntimeError(f"system.groups.{g}: segids {absent} have no selected atom")
    chain_ix = [np.where(sel.segids == s)[0] for s in segids]
    ca_mask = sel.names == "CA"
    ca_chain = [np.where(sel.segids[ca_mask] == s)[0] for s in segids]
    n = u.trajectory.n_frames
    coords = np.empty((n, sel.n_atoms, 3), dtype=np.float32)
    times = np.empty(n)
    gap_b = np.empty(n)
    gap_a = np.empty(n)
    prev = None
    repaired = 0
    for k, ts in enumerate(u.trajectory):
        pos = sel.positions.astype(np.float64)
        gap_b[k] = max_consecutive_ca_gap(pos[ca_mask], ca_chain)
        box = ts.dimensions
        if box is not None and np.all(box[:3] > 0):
            rep, prev = repair_frame(pos, box[:3].astype(np.float64), chain_ix, prev)
            repaired += 1
        else:
            rep = pos
        gap_a[k] = max_consecutive_ca_gap(rep[ca_mask], ca_chain)
        coords[k] = rep
        times[k] = ts.time
    if not (gap_a < PBC_GAP_THRESHOLD_A).all():
        raise RuntimeError(f"a chain is still split after the periodic-boundary repair (max C-alpha gap {gap_a.max():.1f} A)")
    steps = np.diff(times)
    if len(steps) and not np.allclose(steps, steps[0], atol=1e-3):
        raise RuntimeError("the frame spacing is not uniform")
    stats = {"n_frames": int(n), "n_atoms_selected": int(sel.n_atoms), "n_residues_selected": int(sel.n_residues),
             "n_atoms_structure": int(u.atoms.n_atoms), "selection": selection_string(system),
             "frames_repaired": int(repaired),
             "frames_with_split_chain_before": int((gap_b > PBC_GAP_THRESHOLD_A).sum()),
             "frames_with_split_chain_after": int((gap_a > PBC_GAP_THRESHOLD_A).sum()),
             "max_consecutive_ca_gap_before_A": float(gap_b.max()), "max_consecutive_ca_gap_after_A": float(gap_a.max()),
             "gap_threshold_A": PBC_GAP_THRESHOLD_A, "step_ps": float(steps[0]) if len(steps) else None,
             "t_first_ps": float(times[0]), "t_last_ps": float(times[-1])}
    return sel, segids, coords, times, stats
