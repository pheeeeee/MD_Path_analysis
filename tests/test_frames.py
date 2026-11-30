"""Frame selection of stage 1: warm-up, end of the run (dissociation, time), windows."""
from __future__ import annotations

import numpy as np
import pytest

from gcpaths.graphs import frames


def test_first_kept_frame():
    times = np.arange(0, 100.0, 8.0)                      # ps
    assert frames.first_kept_frame(times, 0) == 0
    assert frames.first_kept_frame(times, 0.016) == 2     # 16 ps exactly is kept
    assert frames.first_kept_frame(times, 0.017) == 3
    with pytest.raises(RuntimeError, match="no frame"):
        frames.first_kept_frame(times, 1.0)


def separating_pair(n_frames=10, start_ps=0.0, step_ps=10.0, open_at=6):
    """Two groups: chain X at the origin; chains Y and Z start 3 A away and move to 20 A from frame `open_at` on
    (Z one frame later)."""
    segids = np.array(["X", "Y", "Z"])
    coords = np.zeros((n_frames, 3, 3), np.float32)
    for k in range(n_frames):
        coords[k, 1, 0] = 20.0 if k >= open_at else 3.0
        coords[k, 2, 1] = 20.0 if k >= open_at + 1 else 3.0
    times = start_ps + step_ps * np.arange(n_frames)
    return segids, coords, times


def test_dissociation_needs_every_chain_open():
    segids, coords, times = separating_pair()
    t, det = frames.dissociation(segids, coords, times, ["X"], ["Y", "Z"], 6.0)
    assert t == 70.0 and det["frame"] == 7                # Y opens at frame 6, Z at 7
    assert det["first_open_ps_per_chain"] == {"Y": 60.0, "Z": 70.0}


def test_no_dissociation():
    segids, coords, times = separating_pair(open_at=99)
    t, det = frames.dissociation(segids, coords, times, ["X"], ["Y", "Z"], 6.0)
    assert t is None and det["frame"] is None


def test_end_of_run():
    segids, coords, times = separating_pair()
    groups = {"A": ["X"], "B": ["Y", "Z"]}
    cut, det = frames.end_of_run({"dissociation": ["A", "B"], "cutoff_A": 6.0, "margin_ns": 0.02}, segids, coords,
                                 times, groups)
    assert cut == pytest.approx(50.0) and det["groups"] == ["A", "B"]
    cut, det = frames.end_of_run({"time_ns": 0.05, "margin_ns": 0.0}, segids, coords, times, groups)
    assert cut == pytest.approx(50.0) and det["rule"] == "time"
    assert frames.end_of_run(None, segids, coords, times, groups) == (None, {"rule": "none"})


def test_plan_windows():
    times = np.arange(103) * 10.0
    p = frames.plan_windows(4, 7, times, None)
    assert (p["window_frames"], p["frames_analysed"], p["frames_dropped_tail"]) == (25, 100, 3)
    p = frames.plan_windows(4, 7, times, 505.0)            # frames with t < 505 ps: 51
    assert (p["frames_kept_before_cut"], p["window_frames"], p["frames_dropped_at_cut"]) == (51, 12, 52)
    p = frames.plan_windows(1, 7, times, None)
    assert p["window_frames"] == 103 and p["frames_dropped_tail"] == 0
    with pytest.raises(RuntimeError, match="not longer than"):
        frames.plan_windows(20, 7, times, None)            # 5 frames per window
    with pytest.raises(RuntimeError, match="no frame before"):
        frames.plan_windows(4, 7, times, 0.0)
