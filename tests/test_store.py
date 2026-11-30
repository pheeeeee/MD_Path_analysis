"""Folder A: the settings guard, atomic writing of a run, failed runs, the index."""
from __future__ import annotations

import json

import pandas as pd
import pytest
import yaml

from gcpaths.graphs import config, store

IDENT = {"gcpaths_version": "0.1.0", "dynetan": {"version": "2.2.1", "source_commit": "a99905a"}}


def settings(tmp_path, **over):
    d = {"output": "folderA", "windows": 4,
         "runs": [{"id": "r1", "condition": "c", "topology": "a.pdb", "trajectory": "a.xtc"}]}
    d.update(over)
    p = tmp_path / "settings.yaml"
    p.write_text(yaml.safe_dump(d))
    return config.load(p)


def tables():
    nodes = pd.DataFrame({"node_index": [0, 1], "node_id": ["A:1", "A:3"]})
    graphs = pd.DataFrame({"graph_id": ["r1|w00000"], "n_edges": [1]})
    edges = pd.DataFrame({"graph_id": ["r1|w00000"], "source_index": [0], "target_index": [1], "weight": [0.5]})
    return nodes, graphs, edges


def test_guard(tmp_path):
    cfg = settings(tmp_path)
    folder = tmp_path / "folderA"
    rec = store.settings_record(cfg, IDENT)
    store.prepare(folder, rec)
    assert (folder / "settings.yaml").exists() and (folder / "runs").is_dir()
    store.prepare(folder, rec)                                         # same settings: fine
    more_runs = settings(tmp_path, runs=[{"id": "r2", "condition": "c", "topology": "b.pdb", "trajectory": "b.xtc"}])
    store.prepare(folder, store.settings_record(more_runs, IDENT))     # other runs, same method: fine
    other = settings(tmp_path, edges={"cutoff_A": 5.0})
    with pytest.raises(store.GuardError, match="other settings"):
        store.prepare(folder, store.settings_record(other, IDENT))
    newer = dict(IDENT, gcpaths_version="0.2.0")
    with pytest.raises(store.GuardError):
        store.prepare(folder, store.settings_record(cfg, newer))


def test_write_run_and_index(tmp_path):
    folder = tmp_path / "folderA"
    (folder / "runs").mkdir(parents=True)
    nodes, graphs, edges = tables()
    prov = {"run_id": "r1", "condition": "c", "status": "complete", "run_settings": {"warmup_ns": 45.0},
            "processing": {"windows": {"n_windows": 1, "window_frames": 100, "cut_ps": 2000.0}}}
    store.write_run(folder, "r1", nodes, graphs, edges, prov)
    out = folder / "runs" / "r1"
    assert sorted(p.name for p in out.iterdir()) == ["edges.parquet", "graphs.parquet", "nodes.parquet",
                                                    "provenance.json"]
    assert store.is_complete(folder, "r1")
    pv = json.load(open(out / "provenance.json"))
    assert pv["outputs"]["files"]["edges.parquet"]["rows"] == 1
    pd.testing.assert_frame_equal(pd.read_parquet(out / "edges.parquet"), edges)
    assert not list((folder / "runs").glob(".*"))                     # no temporary folder left
    store.write_failed(folder, "r2", {"run_id": "r2", "condition": "c", "status": "failed", "error": "boom"})
    assert not store.is_complete(folder, "r2")
    busy = folder / "runs" / ".r3.tmp.1"                              # another process writing run r3
    busy.mkdir()
    json.dump({"run_id": "r3", "status": "complete"}, open(busy / "provenance.json", "w"))
    store.rebuild_index(folder)
    idx = pd.read_csv(folder / "index.csv")
    assert idx.run_id.tolist() == ["r1", "r2"] and idx.status.tolist() == ["complete", "failed"]
    assert idx.loc[0, "cut_ns"] == 2.0 and idx.loc[0, "edges"] == 1 and idx.loc[1, "error"] == "boom"
    busy.joinpath("provenance.json").unlink()
    busy.rmdir()
    store.write_run(folder, "r1", nodes, graphs, edges.iloc[:0], prov)  # a rerun replaces the old folder
    assert len(pd.read_parquet(out / "edges.parquet")) == 0
