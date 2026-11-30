"""Periodic-boundary repair of one frame.

Ported from the TCR-CD3 project's pipeline dynetan_gc (implementation 1.2.0, pbc.py, sha256 53fba39b505d5ec2...):
unwrap_walk and repair_frame unchanged; the fitting helpers that the graphs do not use are left out.

unwrap_walk puts every atom of a chain in the periodic image nearest to the previous atom in file order, which makes
the chain whole without a bond list. It assumes that consecutive atoms of a chain in file order are closer than half
the box, which holds for proteins in any usual box. repair_frame then puts the chains in one image and keeps each
chain's centre of mass continuous in time, so that a real separation (for example under force) survives and only a
wrapping jump is undone.
"""
from __future__ import annotations

import numpy as np


def unwrap_walk(pos: np.ndarray, box: np.ndarray) -> np.ndarray:
    """Make one molecule whole by walking its atoms in file order."""
    d = np.diff(pos, axis=0)
    d -= box * np.rint(d / box)
    return np.vstack([pos[:1], pos[:1] + np.cumsum(d, axis=0)])


def repair_frame(pos: np.ndarray, box: np.ndarray, chain_ix, prev_com):
    """Whole chains, one consistent periodic image, and no jump in time.

    At the first frame (prev_com is None) the chains are placed in the minimum image of the
    first chain, which reconstructs the assembly. Afterwards each chain is kept continuous with
    its own previous centre of mass, so a real separation under force survives and only a
    wrapping jump is undone. Returns (repaired positions, centres of mass for the next frame).
    """
    out = pos.copy()
    for ix in chain_ix:
        out[ix] = unwrap_walk(pos[ix], box)
    com = np.array([out[ix].mean(0) for ix in chain_ix])
    if prev_com is None:
        shift = box * np.rint((com[0] - com) / box)
        shift[0] = 0.0
    else:
        shift = box * np.rint((prev_com - com) / box)
    for i, ix in enumerate(chain_ix):
        if shift[i].any():
            out[ix] += shift[i]
    return out, com + shift
