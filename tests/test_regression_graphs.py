"""Regression of stage 1 against the graphs stored by the TCR-CD3 project (PLAN.md 1.7).

gcpaths.build_graphs computes two runs with configs/graphs_tcr_cd3.yaml, and the result must equal, value for value, the graphs
that the project's pipeline dynetan_gc 1.2.0 stored for plan pre4: the same nodes, the same windows, the same edge
set, the same weights, mutual information and contact counts. The test needs those data and is skipped unless the
first two variables are set:

    GCPATHS_TCR_CD3_DATA     <...>/TCR-CD3-undersampled/trajectories/tcr_cd3_de_ge
    GCPATHS_TCR_CD3_GRAPHS   <...>/graphs/dynetan_gc__win-prerupture-2ns-4equal_wu-cmd45-clamp45-ramp0ns_d-4.5A_p-75pct_k-7__b2409f40/tcr_cd3_de_ge
    GCPATHS_TEST_RUNS        optional, comma-separated run ids (default: ramp run04 and 200 pN run01)
    GCPATHS_TEST_CORES       optional, cores for the correlation (default: all of the machine)

    pytest -m regression -v tests/test_regression_graphs.py --basetemp <a scratch folder>

The two default runs cover a run without warm-up (ramp, 8 ps frames) and one with the 45 ns warm-up (200 pN, 48 ps
frames); both end with a dissociation.
"""
from __future__ import annotations

import glob
import os
from pathlib import Path

import pandas as pd
import pytest
import yaml

import gcpaths

EXAMPLE = Path(__file__).resolve().parents[1] / "configs" / "graphs_tcr_cd3.yaml"
DATA = os.environ.get("GCPATHS_TCR_CD3_DATA")
GRAPHS = os.environ.get("GCPATHS_TCR_CD3_GRAPHS")
RUNS = os.environ.get("GCPATHS_TEST_RUNS", "tcr_cd3_de_ge.smd_ramp.k70pNnm_v1nmns.run04,"
                                           "tcr_cd3_de_ge.smd_clamp.200pN.run01").split(",")
CORES = int(os.environ.get("GCPATHS_TEST_CORES", os.cpu_count() or 1))
DROPPED = ["is_partial", "has_gap", "has_discontinuity", "protocol_mixed", "protocol_regime", "segments"]

pytestmark = [pytest.mark.regression,
              pytest.mark.skipif(not (DATA and GRAPHS), reason="GCPATHS_TCR_CD3_DATA and GCPATHS_TCR_CD3_GRAPHS not set")]


@pytest.fixture(scope="module")
def computed(tmp_path_factory):
    tmp = tmp_path_factory.mktemp("regression")
    s = yaml.safe_load(open(EXAMPLE))
    s["data_root"], s["output"] = DATA, str(tmp / "folderA")
    s["runs"] = [r for r in s["runs"] if r["id"] in RUNS]
    assert sorted(r["id"] for r in s["runs"]) == sorted(RUNS), "a test run is not in the example settings"
    settings = tmp / "settings.yaml"
    settings.write_text(yaml.safe_dump(s, sort_keys=False))
    result = gcpaths.build_graphs(settings, cores=CORES)
    return result, {r["id"]: Path(r["topology"]).parent for r in s["runs"]}


def stored(run_rel):
    d = Path(GRAPHS) / run_rel
    edges = pd.concat([pd.read_parquet(p) for p in sorted(glob.glob(str(d / "edges" / "part_*.parquet")))],
                      ignore_index=True)
    return pd.read_parquet(d / "nodes.parquet"), pd.read_parquet(d / "graphs.parquet"), edges


def test_every_run_completes(computed):
    result, _ = computed
    assert result.ok and result.failed == []
    assert sorted(result.index.run_id) == sorted(RUNS) and (result.index.status == "complete").all()
    assert result.index.equals(pd.read_csv(result.folder / "index.csv"))


@pytest.mark.parametrize("run_id", RUNS)
def test_graphs_equal_the_stored_ones(computed, run_id):
    result, rel = computed
    out = result.folder / "runs" / run_id
    nodes, graphs, edges = (pd.read_parquet(out / f) for f in ("nodes.parquet", "graphs.parquet", "edges.parquet"))
    o_nodes, o_graphs, o_edges = stored(rel[run_id])
    pd.testing.assert_frame_equal(nodes, o_nodes, check_exact=True)
    assert set(o_graphs.columns) - set(graphs.columns) == set(DROPPED)
    cols = [c for c in graphs.columns if c != "condition"]
    pd.testing.assert_frame_equal(graphs[cols], o_graphs[cols], check_exact=True)
    assert len(edges) == len(o_edges), f"{len(edges)} edges against {len(o_edges)} stored"
    diff = (edges.weight - o_edges.weight).abs().max() if len(edges) else 0.0
    pd.testing.assert_frame_equal(edges, o_edges, check_exact=True, obj=f"edges (max |weight diff| {diff:.3g})")
