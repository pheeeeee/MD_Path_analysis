"""Folder A (PLAN.md 1.6): the settings guard, the per-run tables and their checks, atomic writing, the index.

    folderA/settings.yaml      method settings, their hash, gcpaths version, dynetan version and commit
    folderA/index.csv          one row per run, rebuilt from the provenance files
    folderA/runs/<run_id>/     nodes.parquet, graphs.parquet, edges.parquet, provenance.json

The tables are those of dynetan_gc 1.2.0 (preprocess_run.py: build_tables, validate_tables, write_outputs), with the
same columns, except that graphs.parquet drops six columns that described the project's data set (is_partial,
has_gap, has_discontinuity, protocol_mixed, protocol_regime, segments) and gains `condition`, and that the edges are
one file. A run is written only into a folder made with the same method settings, gcpaths version and dynetan commit.
"""
from __future__ import annotations

import hashlib
import json
import os
import shutil
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from .config import method_settings
from .frames import WARMUP_TOL_PS

SETTINGS_FILE = "settings.yaml"
INDEX_FILE = "index.csv"
RUNS = "runs"
INDEX_COLS = ["run_id", "condition", "status", "windows", "window_frames", "edges", "warmup_ns", "cut_ns", "finished",
              "error"]
EDGE_COLS = ["graph_id", "source", "target", "source_index", "target_index", "weight", "mi_nats", "contact_frames",
             "window_frames"]


class GuardError(RuntimeError):
    """Folder A was made with other settings, another gcpaths version or another dynetan."""


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_text(text):
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def canonical(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), default=str)


# ----------------------------------------------------------------------------------------------- settings guard
def settings_record(cfg, ident):
    """What settings.yaml holds; `hash` covers the method settings, the gcpaths version and the dynetan commit."""
    method = method_settings(cfg)
    key = {"method": method, "gcpaths_version": ident["gcpaths_version"],
           "dynetan": {"version": ident["dynetan"]["version"], "commit": ident["dynetan"]["source_commit"]}}
    return {"hash": sha256_text(canonical(key)), **key}


def prepare(folder, record):
    """Create folder A with its settings file, or check that an existing one was made with the same settings."""
    folder = Path(folder)
    f = folder / SETTINGS_FILE
    if f.exists():
        old = yaml.safe_load(open(f)) or {}
        if old.get("hash") != record["hash"]:
            raise GuardError(f"{folder} holds graphs made with other settings, gcpaths version or dynetan "
                             f"(hash {str(old.get('hash'))[:12]}, now {record['hash'][:12]}); use a new output folder")
        return
    (folder / RUNS).mkdir(parents=True, exist_ok=True)
    header = ("# gcpaths stage 1 (graphs): the settings of this folder. Runs are written here only with the same method\n"
              "# settings, gcpaths version and dynetan commit (hash below); other settings need a new folder.\n")
    tmp = f.with_name(f".{SETTINGS_FILE}.tmp.{os.getpid()}")
    tmp.write_text(header + yaml.safe_dump(record, sort_keys=False))
    os.replace(tmp, f)


# ----------------------------------------------------------------------------------------------- runs
def run_dir(folder, run_id):
    return Path(folder) / RUNS / run_id


def is_complete(folder, run_id):
    p = run_dir(folder, run_id) / "provenance.json"
    return p.exists() and json.load(open(p)).get("status") == "complete"


def build_tables(run_id, condition, dnap, chains, counts, frames_visited, threshold, times_analysed, plan,
                 frame_offset, dimension=3):
    """nodes, graphs and edges tables of one run (the columns of dynetan_gc 1.2.0, see the module docstring)."""
    na = dnap.nodesAtmSel
    if not (na.names == "CA").all():
        raise RuntimeError("a node representative is not a CA atom")
    rows = []
    for idx, atom in enumerate(na):
        res = atom.residue
        ch = chains.get(atom.segid, {})
        label = ch.get("label", atom.segid)
        rows.append({"node_index": idx, "node_id": f"{label}:{res.resid}", "component": ch.get("name", atom.segid),
                     "native_chain": label, "pdb_chain": atom.chainID if hasattr(atom, "chainID") else atom.segid,
                     "segid": atom.segid, "resid": int(res.resid), "icode": "", "resname": res.resname,
                     "unit": ch.get("unit", atom.segid), "n_atoms": int(res.atoms.n_atoms),
                     "n_heavy_atoms": int(res.atoms.n_atoms), "has_ca": True,
                     "first_atom_index": int(res.atoms.ix.min()), "last_atom_index": int(res.atoms.ix.max())})
    nodes = pd.DataFrame(rows)
    if nodes.node_id.duplicated().any():
        raise RuntimeError("duplicate node_id")
    n = dnap.numNodes
    W, L = plan["n_windows"], plan["window_frames"]
    iu = np.triu_indices(n, 1)
    graph_rows, edge_frames = [], []
    for w in range(W):
        C = dnap.corrMatAll[w]
        if not np.allclose(C, C.T):
            raise RuntimeError(f"window {w}: correlation matrix not symmetric")
        if np.isnan(C).any():
            raise RuntimeError(f"window {w}: NaN correlation")
        cw = C[iu]
        contact = dnap.contactMatAll[w][iu] > 0
        m = cw > 0
        if (m & ~contact).any():
            raise RuntimeError(f"window {w}: a correlation outside the contact mask")
        gid = f"{run_id}|w{w:05d}"
        first, last = w * L, (w + 1) * L - 1
        graph_rows.append({"graph_id": gid, "window_index": w, "window_first_frame": first, "window_last_frame": last,
                           "run_first_frame": first + int(frame_offset), "run_last_frame": last + int(frame_offset),
                           "window_frames": L, "frames_visited_for_contacts": int(frames_visited),
                           "contact_count_threshold": threshold,
                           "t_first_frame_ns": float(times_analysed[first] / 1000.0),
                           "t_last_frame_ns": float(times_analysed[last] / 1000.0),
                           "n_edges": int(m.sum()), "n_contact_pairs": int(contact.sum()),
                           "n_contact_pairs_zero_correlation": int((contact & ~m).sum()),
                           "n_isolated_nodes": int((C.sum(axis=1) == 0).sum()), "condition": condition})
        cwm = cw[m].astype(np.float64)
        edge_frames.append(pd.DataFrame({
            "graph_id": gid, "source": nodes.node_id.values[iu[0][m]], "target": nodes.node_id.values[iu[1][m]],
            "source_index": iu[0][m].astype(np.int64), "target_index": iu[1][m].astype(np.int64),
            "weight": cwm, "mi_nats": -(dimension / 2.0) * np.log1p(-np.square(cwm)),
            "contact_frames": counts[w][iu][m].astype(np.int64), "window_frames": np.int64(frames_visited)}))
    graphs = pd.DataFrame(graph_rows)
    edges = pd.concat(edge_frames, ignore_index=True) if edge_frames else pd.DataFrame(columns=EDGE_COLS)
    return nodes, graphs, edges


def validate_tables(nodes, graphs, edges, plan, times, frame_offset, warmup_ps):
    """The validation checks of dynetan_gc 1.2.0 (all must be true)."""
    checks = {}
    checks["node_id_unique"] = bool(nodes.node_id.is_unique) and bool(nodes.node_index.is_unique)
    checks["graph_id_unique"] = bool(graphs.graph_id.is_unique)
    checks["graph_count_matches_plan"] = len(graphs) == plan["n_windows"]
    checks["edge_graph_ids_exist"] = bool(set(edges.graph_id).issubset(set(graphs.graph_id)))
    ids = set(nodes.node_id)
    checks["edge_endpoints_valid"] = bool(set(edges.source).issubset(ids) and set(edges.target).issubset(ids))
    checks["edge_orientation_source_lt_target"] = bool((edges.source_index < edges.target_index).all()) if len(edges) else True
    checks["edge_weights_in_(0,1]"] = bool(((edges.weight > 0) & (edges.weight <= 1)).all()) if len(edges) else True
    checks["edge_weights_finite"] = bool(np.isfinite(edges.weight).all()) if len(edges) else True
    per_graph = edges.groupby("graph_id").size().reindex(graphs.graph_id, fill_value=0).values
    checks["n_edges_matches_edge_rows"] = bool((per_graph == graphs.n_edges.values).all())
    checks["windows_contiguous_equal_length"] = bool(
        ((graphs.window_last_frame - graphs.window_first_frame + 1) == plan["window_frames"]).all()
        and (graphs.window_first_frame.values == np.arange(len(graphs)) * plan["window_frames"]).all())
    checks["frames_analysed_matches_plan"] = (int(graphs.window_last_frame.max()) + 1 == plan["frames_analysed"]
                                              if len(graphs) else False)
    checks["no_duplicate_edges"] = not edges.duplicated(["graph_id", "source_index", "target_index"]).any()
    k0 = int(frame_offset)
    checks["warmup_respected"] = bool(times[k0] >= warmup_ps - WARMUP_TOL_PS
                                      and (k0 == 0 or times[k0 - 1] < warmup_ps - WARMUP_TOL_PS))
    checks["run_frames_consistent"] = bool(((graphs.run_first_frame - graphs.window_first_frame) == k0).all()
                                           and ((graphs.run_last_frame - graphs.window_last_frame) == k0).all())
    return checks


def _replace_dir(tmp, out):
    if out.exists():
        shutil.rmtree(out)
    os.replace(tmp, out)


def write_run(folder, run_id, nodes, graphs, edges, prov):
    """Write a complete run into a temporary folder, then rename it into place."""
    out = run_dir(folder, run_id)
    tmp = out.parent / f".{run_id}.tmp.{os.getpid()}"
    if tmp.exists():
        shutil.rmtree(tmp)
    tmp.mkdir(parents=True)
    files = {}
    for name, df in (("nodes.parquet", nodes), ("graphs.parquet", graphs), ("edges.parquet", edges)):
        df.to_parquet(tmp / name, index=False)
        files[name] = {"rows": int(len(df)), "sha256": sha256_file(tmp / name)}
    prov = {**prov, "outputs": {"files": files}}
    json.dump(prov, open(tmp / "provenance.json", "w"), indent=1, default=str)
    _replace_dir(tmp, out)


def write_failed(folder, run_id, prov):
    """Replace a run's folder by its provenance with status failed (no tables)."""
    out = run_dir(folder, run_id)
    tmp = out.parent / f".{run_id}.tmp.{os.getpid()}"
    if tmp.exists():
        shutil.rmtree(tmp)
    tmp.mkdir(parents=True)
    json.dump(prov, open(tmp / "provenance.json", "w"), indent=1, default=str)
    _replace_dir(tmp, out)


def rebuild_index(folder):
    """index.csv from the provenance files of every run folder (atomic replace)."""
    folder = Path(folder)
    rows = []
    for p in sorted((folder / RUNS).glob("*/provenance.json")):
        if p.parent.name.startswith("."):          # a run being written by another process
            continue
        pv = json.load(open(p))
        win = (pv.get("processing") or {}).get("windows") or {}
        cut = win.get("cut_ps")
        rows.append({"run_id": pv.get("run_id"), "condition": pv.get("condition"), "status": pv.get("status"),
                     "windows": win.get("n_windows"), "window_frames": win.get("window_frames"),
                     "edges": ((pv.get("outputs") or {}).get("files") or {}).get("edges.parquet", {}).get("rows"),
                     "warmup_ns": (pv.get("run_settings") or {}).get("warmup_ns"),
                     "cut_ns": cut / 1000.0 if cut is not None else None,
                     "finished": pv.get("finished"), "error": pv.get("error")})
    tmp = folder / f".{INDEX_FILE}.tmp.{os.getpid()}"
    pd.DataFrame(rows, columns=INDEX_COLS).to_csv(tmp, index=False)
    os.replace(tmp, folder / INDEX_FILE)
