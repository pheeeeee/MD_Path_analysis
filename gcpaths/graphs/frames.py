"""Which frames of a run make the graphs (PLAN.md 1.4, 1.5 step 3): warm-up, end of the run, windows.

Ported from dynetan_gc 1.2.0 (preprocess_run.py: first_kept_frame, rupture_analysis, plan_windows). The rupture of
1.2.0 becomes the dissociation of two groups of chains; with the groups TCR and CD3 and a cutoff of 6 A it is the same
frame. Order, as in 1.2.0: the end is found on all frames, the warm-up frames are removed, and the frames left before
the end (minus its margin) are cut into the windows.
"""
from __future__ import annotations

import numpy as np

WARMUP_TOL_PS = 1e-3     # frame times are float32 in XTC files; t >= T_w - this counts as t >= T_w


def first_kept_frame(times, warmup_ns):
    """Index of the first frame with t >= the warm-up (frame times in ps, increasing)."""
    t_w_ps = 1000.0 * float(warmup_ns)
    if t_w_ps <= 0:
        return 0
    idx = np.flatnonzero(times >= t_w_ps - WARMUP_TOL_PS)
    if idx.size == 0:
        raise RuntimeError(f"no frame at or after the warm-up ({t_w_ps / 1000:g} ns; the run ends at {times[-1] / 1000:g} ns)")
    return int(idx[0])


def dissociation(atom_segids, coords, times, first, second, cutoff_A):
    """First frame in which no atom of the chains `first` lies within cutoff_A of an atom of the chains `second`.

    Per frame and chain of `second`: the chain is open when no (first, chain) atom pair is within the cutoff. The
    dissociation is the first frame with every chain of `second` open, as the rupture of dynetan_gc 1.2.0.
    Returns (time in ps or None, details)."""
    from MDAnalysis.lib.distances import capped_distance
    atom_segids = np.asarray(atom_segids)
    a = np.isin(atom_segids, list(first))
    chains = sorted(set(second))
    masks = [atom_segids == s for s in chains]
    if not a.any() or not all(m.any() for m in masks):
        raise RuntimeError("a chain of the dissociation groups has no selected atom")
    n = len(times)
    open_flags = np.zeros((n, len(chains)), dtype=bool)
    for k in range(n):
        xyz = coords[k].astype(np.float64)
        for c, m in enumerate(masks):
            pairs = capped_distance(xyz[a], xyz[m], max_cutoff=float(cutoff_A), return_distances=False)
            open_flags[k, c] = len(pairs) == 0
    all_open = open_flags.all(axis=1)
    k_end = int(np.argmax(all_open)) if all_open.any() else None
    first_open = {s: (float(times[int(np.argmax(open_flags[:, c]))]) if open_flags[:, c].any() else None)
                  for c, s in enumerate(chains)}
    details = {"rule": "first frame with no atom of the first group within cutoff_A of an atom of the second",
               "first_segids": sorted(first), "second_segids": chains, "cutoff_A": float(cutoff_A),
               "implementation": "MDAnalysis.lib.distances.capped_distance(max_cutoff=cutoff_A) on the repaired "
                                 "coordinates, per chain of the second group",
               "first_open_ps_per_chain": first_open, "frame": k_end,
               "time_ps": float(times[k_end]) if k_end is not None else None, "frames_all_open": int(all_open.sum())}
    return (float(times[k_end]) if k_end is not None else None), details


def end_of_run(end, atom_segids, coords, times, groups):
    """(cut in ps or None, details): the frames with t < cut are kept. end None, or no dissociation: no cut."""
    if end is None:
        return None, {"rule": "none"}
    margin_ps = 1000.0 * end["margin_ns"]
    if "dissociation" in end:
        g1, g2 = end["dissociation"]
        t_end, details = dissociation(atom_segids, coords, times, groups[g1], groups[g2], end["cutoff_A"])
        details.update({"groups": [g1, g2], "margin_ns": end["margin_ns"]})
        return (None if t_end is None else t_end - margin_ps), details
    return 1000.0 * end["time_ns"] - margin_ps, {"rule": "time", "time_ns": end["time_ns"], "margin_ns": end["margin_ns"]}


def plan_windows(n_windows, k, times, cut_ps):
    """N equal consecutive windows of the frames with t < cut_ps (every frame when cut_ps is None); the frames after
    the last window are dropped. `times` are the frames left after the warm-up."""
    n_frames = len(times)
    n_kept = n_frames if cut_ps is None else int((times < cut_ps).sum())
    if n_kept <= 0:
        raise RuntimeError(f"no frame before the end of the run (cut at {cut_ps} ps)")
    L = n_kept // int(n_windows)
    if L <= k:
        raise RuntimeError(f"a window of {L} frames is not longer than gc.k = {k}")
    n_analysed = int(n_windows) * L
    return {"n_frames_after_warmup": int(n_frames), "cut_ps": cut_ps, "frames_kept_before_cut": int(n_kept),
            "frames_dropped_at_cut": int(n_frames - n_kept), "n_windows": int(n_windows), "window_frames": int(L),
            "frames_analysed": int(n_analysed), "frames_dropped_tail": int(n_kept - n_analysed),
            "windows_below_100_frames": bool(L < 100)}
