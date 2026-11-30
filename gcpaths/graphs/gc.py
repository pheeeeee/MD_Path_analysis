"""Every call to dynetan (PLAN.md 1.5 step 4, 1.8): alignment, contacts, generalized correlation, weight check.

The only module of gcpaths that imports dynetan, so that a change of dynetan touches this file only. Ported from
dynetan_gc 1.2.0 (preprocess_run.py: run_dynetan, node_coordinates, node_universe, check_weights_from_node_atoms,
dynetan_identity, quiet), with the settings passed as arguments. dynetan 2.2.1 is required: the contact kernel
(_contactTraj) and the matrix builder (_genContactMatrix) are internal functions of that version.
"""
from __future__ import annotations

import contextlib
import io
import json
import time
from pathlib import Path

import numpy as np

DYNETAN_REQUIRED_VERSION = "2.2.1"
DYNETAN_SOURCE = "https://github.com/melomcr/dynetan.git"
DYNETAN_SOURCE_COMMIT = "a99905a46b522486221b9e312a8681069fb8a3da"
WEIGHT_CHECK_PAIRS = 50          # contact pairs per window whose weight is recomputed from the C-alpha coordinates
WEIGHT_CHECK_TOL = 1e-10         # same estimator on the same numbers: the difference must be rounding at most
CONTACT_STRIDE = 1               # every frame of a window is checked for contacts
DISTANCE_MODE = "all"            # dynetan: every atom pair of the two residues
MI_DIMENSION = 3                 # C-alpha position vectors


@contextlib.contextmanager
def quiet():
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf), contextlib.redirect_stderr(buf):
        yield buf


def identity():
    """Version and source of the installed dynetan; refuses another version or another source commit."""
    import dynetan
    if dynetan.__version__ != DYNETAN_REQUIRED_VERSION:
        raise RuntimeError(f"dynetan {dynetan.__version__} found, {DYNETAN_REQUIRED_VERSION} required")
    installed = None
    try:
        from importlib.metadata import distribution
        text = distribution("dynetan").read_text("direct_url.json")
        installed = json.loads(text) if text else None
    except Exception:  # noqa: BLE001  (metadata is optional; a wheel from an index has none)
        installed = None
    commit = ((installed or {}).get("vcs_info") or {}).get("commit_id")
    if commit and commit != DYNETAN_SOURCE_COMMIT:
        raise RuntimeError(f"dynetan was installed from commit {commit}, {DYNETAN_SOURCE_COMMIT} required")
    return {"package": "dynetan", "version": dynetan.__version__, "file": str(Path(dynetan.__file__).resolve()),
            "source": DYNETAN_SOURCE, "source_commit": DYNETAN_SOURCE_COMMIT, "installed_from": installed}


def compute(sel, coords_analysed, plan, cutoff_A, persistence, exclude_sequence_neighbours, k, n_cores):
    """Alignment, contacts and generalized correlation of the analysed frames (frames, atoms, 3) of a run.

    Returns (dynetan object, contact counts (windows, nodes, nodes), frames visited per window, count threshold,
    timings, aligned C-alpha coordinates (frames, nodes, 3))."""
    import MDAnalysis as mda
    from MDAnalysis.coordinates.memory import MemoryReader
    from dynetan.proctraj import DNAproc
    u_rep = mda.Merge(sel)
    u_rep.load_new(np.ascontiguousarray(coords_analysed), format=MemoryReader, order="fac")
    dims = u_rep.trajectory.ts.dimensions
    if dims is not None and np.any(dims):
        raise RuntimeError("in-memory universe unexpectedly carries a box")
    dnap = DNAproc(notebookMode=False)
    dnap.workU = u_rep
    dnap.setSegIDs(sorted(set(sel.segids)))
    dnap.setSolvNames(["SOL", "HOH", "TIP3"])      # none present; dynetan's API requires a list
    dnap.setNumWinds(plan["n_windows"])
    dnap.setNumSampledFrames(1)
    dnap.setCutoffDist(float(cutoff_A))
    dnap.setContactPersistence(float(persistence))
    dnap.setDistanceMode(DISTANCE_MODE)
    dnap.kNeighb = int(k)
    t = {}
    t0 = time.time()
    with quiet():
        dnap.checkSystem()
        dnap.selectSystem(inputSelStr="all")
        dnap.prepareNetwork(verbose=0)
    if dnap.workU.trajectory.n_frames != plan["frames_analysed"]:
        raise RuntimeError("dynetan universe frame count differs from the plan")
    with quiet():
        dnap.alignTraj(verbose=0)
    t["align_s"] = round(time.time() - t0, 1)

    n, W, L, stride = dnap.numNodes, plan["n_windows"], plan["window_frames"], CONTACT_STRIDE
    t0 = time.time()
    counts = np.zeros((W, n, n), dtype=np.int64)
    for w in range(W):
        cm = np.zeros((n, n), dtype=np.int64)
        with quiet():
            dnap._contactTraj(cm, w * L, (w + 1) * L, stride, 0, 1)
        counts[w] = cm + cm.T
    frames_visited = len(range(0, L, stride))
    threshold = (L / stride) * float(persistence)     # dynetan: contact if count > threshold
    binary = np.where(counts > threshold, 1, 0).astype(np.int64)
    for w in range(W):
        np.fill_diagonal(binary[w], 0)
    dnap.contactMatAll = binary
    dnap._genContactMatrix()
    with quiet():
        dnap.filterContacts(notSameRes=True, notConsecutiveRes=bool(exclude_sequence_neighbours),
                            removeIsolatedNodes=False, verbose=0)
    t["contacts_s"] = round(time.time() - t0, 1)

    # dynetan 2.2.1 calcCor takes node i's coordinates from atom i of workU (gencor.prep_mi_c copies
    # ts.positions[0:numNodes]). workU holds every selected heavy atom, so calcCor gets a universe of the node atoms
    # only, in node order, with their aligned coordinates (dynetan 2.7.0 does this mapping itself).
    t0 = time.time()
    ca_xyz = node_coordinates(dnap)
    full_u = dnap.workU
    dnap.workU = node_universe(dnap, ca_xyz)
    try:
        with quiet():
            dnap.calcCor(ncores=int(n_cores), verbose=0)
    finally:
        dnap.workU = full_u
    t["correlation_s"] = round(time.time() - t0, 1)
    return dnap, counts, frames_visited, float(threshold), t, ca_xyz


def node_coordinates(dnap):
    """Aligned coordinates of the node atoms, (frames, nodes, 3), node order, read frame by frame exactly as
    gencor.prep_mi_c reads positions."""
    na = dnap.nodesAtmSel
    if not (na.names == "CA").all():
        raise RuntimeError("a node representative is not a CA atom")
    if na.universe is not dnap.workU:
        raise RuntimeError("the node atoms do not belong to dynetan's working universe")
    return np.ascontiguousarray(np.stack([na.positions.copy() for _ in dnap.workU.trajectory]))


def node_universe(dnap, ca_xyz):
    """In-memory universe of the node atoms in node order (atom i = node i), carrying ca_xyz."""
    import MDAnalysis as mda
    from MDAnalysis.coordinates.memory import MemoryReader
    na = dnap.nodesAtmSel
    u = mda.Merge(na)
    u.load_new(ca_xyz, format=MemoryReader, order="fac")
    same = (u.atoms.n_atoms == dnap.numNodes and u.trajectory.n_frames == dnap.workU.trajectory.n_frames
            and np.array_equal(u.atoms.names, na.names) and np.array_equal(u.atoms.resids, na.resids)
            and np.array_equal(u.atoms.segids, na.segids))
    if not same:
        raise RuntimeError("the universe handed to calcCor does not hold the node atoms in node order")
    return u


def check_weights(dnap, ca_xyz, plan, k, n_pairs=WEIGHT_CHECK_PAIRS, seed=0):
    """Recompute the correlation of a random sample of contact pairs per window directly from the node C-alpha
    coordinates with dynetan's own estimator, independently of the universe handed to calcCor, and compare with
    calcCor's matrix. Guards the node-to-atom mapping (and dynetan's early `break` on an empty window)."""
    from dynetan import gencor as gc
    W, L = plan["n_windows"], plan["window_frames"]
    psi, phi = dnap._prep_phi_psi(L)
    rng = np.random.default_rng(seed)
    iu = np.triu_indices(dnap.numNodes, 1)
    worst, n_checked = 0.0, 0
    for w in range(W):
        pairs = np.flatnonzero(dnap.contactMatAll[w][iu] > 0)
        for p in rng.choice(pairs, size=min(n_pairs, len(pairs)), replace=False):
            i, j = int(iu[0][p]), int(iu[1][p])
            tr = np.ascontiguousarray(np.stack([ca_xyz[w * L:(w + 1) * L, i, :].T,
                                                ca_xyz[w * L:(w + 1) * L, j, :].T]).astype(np.float64))
            gc.stand_vars_c(tr, 2, MI_DIMENSION)
            r = gc.mir_to_corr(gc.calc_mir_numba_2var(tr, L, MI_DIMENSION, int(k), psi, phi))
            worst = max(worst, abs(r - float(dnap.corrMatAll[w, i, j])))
            n_checked += 1
    return {"pairs_per_window": int(n_pairs), "pairs_checked": n_checked, "max_abs_diff": float(worst),
            "tolerance": WEIGHT_CHECK_TOL, "seed": seed,
            "how": "dynetan.gencor stand_vars_c + calc_mir_numba_2var + mir_to_corr on the two nodes' CA coordinates"}
