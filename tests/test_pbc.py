"""Periodic-boundary repair: a chain split across the box is made whole, and a wrapping jump in time is undone."""
from __future__ import annotations

import numpy as np

from gcpaths.graphs.pbc import repair_frame, unwrap_walk

BOX = np.array([10.0, 10.0, 10.0])


def chain(n=8, start=6.0, step=1.5):
    return np.column_stack([start + step * np.arange(n), np.full(n, 5.0), np.full(n, 5.0)])


def test_unwrap_walk_makes_a_split_chain_whole():
    whole = chain()
    wrapped = whole.copy()
    wrapped[:, 0] %= BOX[0]                                 # atoms past x = 10 reappear at small x
    assert np.abs(np.diff(wrapped[:, 0])).max() > 5         # split
    out = unwrap_walk(wrapped, BOX)
    assert np.allclose(np.diff(out[:, 0]), 1.5)
    assert np.allclose(out, whole)


def test_repair_frame_keeps_chains_together_and_continuous():
    box = np.array([20.0, 20.0, 20.0])
    a, b = chain(4, 1.0), chain(4, 7.0)                      # two chains side by side, centres 6 A apart
    pos0 = np.vstack([a, b])
    ix = [np.arange(4), np.arange(4, 8)]
    out0, com0 = repair_frame(pos0, box, ix, None)
    assert np.allclose(out0, pos0)
    pos1 = pos0.copy()
    pos1[4:, 0] -= 20.0                                      # chain b jumps by one box length (a wrap)
    out1, _ = repair_frame(pos1, box, ix, com0)
    assert np.allclose(out1, pos0)                           # the jump is undone
    pos2 = pos0.copy()
    pos2[4:, 0] += 3.0                                       # a real move smaller than half the box survives
    out2, _ = repair_frame(pos2, box, ix, com0)
    assert np.allclose(out2, pos2)


def test_first_frame_places_chains_in_the_first_chain_image():
    a, b = chain(4, 1.0), chain(4, 7.0) + np.array([10.0, 0.0, 0.0])   # b one box length too far
    out, _ = repair_frame(np.vstack([a, b]), BOX, [np.arange(4), np.arange(4, 8)], None)
    assert np.allclose(out[:4], a)
    assert abs(out[4:, 0].mean() - a[:, 0].mean()) <= BOX[0] / 2
