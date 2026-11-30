"""Stage 1 driver (PLAN.md 1.5, 1.9): each run from its trajectory to its graphs in folder A.

    build_graphs(settings, runs=None, cores=1, force=False, dry_run=False)    stage 1 in one call
    gcpaths graphs settings.yaml [--run RUN_ID ...] [--cores N] [--force] [--dry-run]    the same from the shell

Ported from dynetan_gc 1.2.0 (preprocess_run.py: process_run, main), in the same order of operations:
read and repair -> end of the run on all frames -> warm-up -> windows -> dynetan (alignment on the first kept frame,
contacts, generalized correlation) -> weight check -> tables and checks -> folder A. A run that fails gets a
provenance with status failed and no tables; a complete run is skipped unless force.
"""
from __future__ import annotations

import datetime as dt
import os
import platform
import socket
import time
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd

from .. import __version__
from . import config, frames, gc, store, trajectory


@dataclass
class GraphsResult:
    """What build_graphs returns."""
    folder: Path                                   # folder A
    index: pd.DataFrame                            # one row per run of folder A; dry run: the planned frames, windows
    failed: list = field(default_factory=list)     # run ids that failed in this call
    dry_run: bool = False

    @property
    def ok(self):
        return not self.failed


def now_iso():
    return dt.datetime.now().astimezone().isoformat(timespec="seconds")


def log(msg):
    print(f"[{dt.datetime.now():%H:%M:%S}] {msg}", flush=True)


def code_identity():
    """sha256 of every module of stage 1 and of their combination."""
    here = Path(__file__).resolve().parent
    files = {p.name: store.sha256_file(p) for p in sorted(here.glob("*.py"))}
    return {"files": files, "combined_sha256": store.sha256_text("".join(f"{k}:{v}\n" for k, v in files.items()))}


def library_versions():
    import MDAnalysis
    import numba
    import numpy
    import pandas
    import pyarrow
    import scipy
    import yaml
    return {"MDAnalysis": MDAnalysis.__version__, "numpy": numpy.__version__, "pandas": pandas.__version__,
            "numba": numba.__version__, "scipy": scipy.__version__, "pyarrow": pyarrow.__version__,
            "pyyaml": yaml.__version__}


def identity():
    return {"gcpaths_version": __version__, "code": code_identity(), "dynetan": gc.identity(),
            "libraries": library_versions(), "python": platform.python_version()}


def input_files(run):
    out = []
    for p in [run["topology"], *run["trajectory"]]:
        p = Path(p)
        out.append({"path": str(p), "bytes": p.stat().st_size, "sha256": store.sha256_file(p)})
    return out


def process_run(cfg, run, ident, n_cores, force=False, dry_run=False):
    """One run; returns its summary: run_id, status (complete, skipped, planned, failed) and, once known, its frames
    and windows (and the error of a failed run)."""
    folder, rid = Path(cfg["output"]), run["id"]
    if not dry_run and not force and store.is_complete(folder, rid):
        log(f"{rid}: already complete in {folder}, skipped (force to recompute)")
        return {"run_id": rid, "status": "skipped"}
    summary = {"run_id": rid, "condition": run["condition"]}
    rs = config.run_settings(cfg, run)
    clock = time.time()
    base = {"run_id": rid, "condition": run["condition"], "settings_file": cfg["settings_file"], "run_settings": rs,
            "method": config.method_settings(cfg), "identity": ident, "host": socket.gethostname(),
            "slurm_job_id": os.environ.get("SLURM_JOB_ID"), "n_cores": int(n_cores), "created": now_iso()}
    events = []
    try:
        missing = [p for p in [run["topology"], *run["trajectory"]] if not Path(p).is_file()]
        if missing:
            raise FileNotFoundError(f"input files not found: {missing}")
        log(f"{rid}: reading and repairing {run['trajectory']}")
        t0 = time.time()
        sel, segids, coords, times, pbc = trajectory.read_and_repair(run["topology"], run["trajectory"], cfg["system"])
        events.append({"step": "read_and_repair", "elapsed_s": round(time.time() - t0, 1)})
        t0 = time.time()
        cut_ps, end = frames.end_of_run(rs["end"], sel.segids, coords, times, cfg["system"]["groups"])
        events.append({"step": "end_of_run", "elapsed_s": round(time.time() - t0, 1)})
        k0 = frames.first_kept_frame(times, rs["warmup_ns"])
        warm = {"warmup_ns": rs["warmup_ns"], "tolerance_ps": frames.WARMUP_TOL_PS, "frames_discarded": k0,
                "first_kept_frame": k0, "first_kept_ps": float(times[k0])}
        plan = frames.plan_windows(cfg["windows"], cfg["gc"]["k"], times[k0:], cut_ps)
        log(f"{rid}: {len(times)} frames, warm-up {rs['warmup_ns']:g} ns ({k0} frames removed), "
            f"cut {'none' if cut_ps is None else f'{cut_ps / 1000:g} ns'}; {plan['n_windows']} window(s) of "
            f"{plan['window_frames']} frames, {plan['frames_dropped_at_cut']} dropped at the cut, "
            f"{plan['frames_dropped_tail']} at the tail")
        summary.update({"frames": len(times), "warmup_frames": k0,
                        "cut_ns": None if cut_ps is None else cut_ps / 1000.0, "windows": plan["n_windows"],
                        "window_frames": plan["window_frames"], "frames_dropped_at_cut": plan["frames_dropped_at_cut"],
                        "frames_dropped_tail": plan["frames_dropped_tail"]})
        if dry_run:
            return {**summary, "status": "planned"}
        e, k = cfg["edges"], cfg["gc"]["k"]
        n_an = plan["frames_analysed"]
        dnap, counts, visited, threshold, timings, ca_xyz = gc.compute(
            sel, coords[k0:k0 + n_an], plan, e["cutoff_A"], e["persistence"], e["exclude_sequence_neighbours"], k,
            n_cores)
        log(f"{rid}: {dnap.numNodes} nodes; align {timings['align_s']} s, contacts {timings['contacts_s']} s, "
            f"correlation {timings['correlation_s']} s")
        t0 = time.time()
        weight_check = gc.check_weights(dnap, ca_xyz, plan, k)
        weight_check["elapsed_s"] = round(time.time() - t0, 1)
        nodes, graphs, edges = store.build_tables(rid, run["condition"], dnap, cfg["system"]["chains"], counts, visited,
                                                  threshold, times[k0:k0 + n_an], plan, k0)
        checks = store.validate_tables(nodes, graphs, edges, plan, times, k0, 1000.0 * rs["warmup_ns"])
        checks["weights_recomputed_from_node_ca"] = weight_check["max_abs_diff"] <= gc.WEIGHT_CHECK_TOL
        failed = [name for name, ok in checks.items() if not ok]
        if failed:
            raise RuntimeError(f"validation failed: {failed}")
        prov = {**base, "input": input_files(run),
                "processing": {"pbc_repair": pbc, "end": end, "warmup": warm, "windows": plan,
                               "contacts": {"cutoff_A": e["cutoff_A"], "persistence": e["persistence"],
                                            "count_threshold_strict_gt": threshold, "frames_visited_per_window": visited,
                                            "stride": gc.CONTACT_STRIDE, "distance_mode": gc.DISTANCE_MODE},
                               "timings_s": timings, "weight_check": weight_check,
                               "time_convention": "frame times are the trajectory's own (ps); window_first/last_frame "
                                                  "count the analysed frames from 0 (the first kept frame), "
                                                  "run_first/last_frame are trajectory frame indices"},
                "validation": checks, "events": events, "status": "complete", "finished": now_iso(),
                "elapsed_s": round(time.time() - clock, 1)}
        store.write_run(folder, rid, nodes, graphs, edges, prov)
        log(f"{rid}: complete ({len(graphs)} graphs, {len(edges)} edges, {prov['elapsed_s']} s)")
        return {**summary, "status": "complete", "edges": len(edges)}
    except Exception as exc:  # noqa: BLE001
        error = f"{type(exc).__name__}: {exc}"
        log(f"{rid}: FAILED {error}")
        if not dry_run:
            store.write_failed(folder, rid, {**base, "status": "failed", "error": error, "events": events,
                                             "finished": now_iso(), "elapsed_s": round(time.time() - clock, 1)})
        return {**summary, "status": "failed", "error": error}


def build_graphs(settings, runs=None, cores=1, force=False, dry_run=False):
    """Stage 1 in one call: the GC-weighted graphs of every run (or of `runs`) into folder A.

    settings  the path of a YAML settings file, or a dict with the same keys (configs/graphs_tcr_cd3.yaml is an
              annotated example); relative paths in a dict are taken from the current folder
    runs      run ids to compute (default: every run of the settings)
    cores     cores for the correlation
    force     recompute runs that are already complete
    dry_run   read and repair each trajectory and find its end, frames and windows; compute and write nothing else

    Returns a GraphsResult (folder, index, failed). Bad settings, unknown run ids and a folder A made with other
    settings raise; a run that fails is recorded with status failed, listed in `failed`, and the other runs go on."""
    cfg = config.resolve(settings)
    selected = cfg["runs"]
    if runs is not None:
        wanted = [runs] if isinstance(runs, str) else list(runs)
        unknown = [r for r in wanted if r not in {x["id"] for x in selected}]
        if unknown:
            raise ValueError(f"run ids not in the settings: {unknown}")
        selected = [r for r in selected if r["id"] in set(wanted)]
    ident = identity()
    folder = Path(cfg["output"])
    if not dry_run:
        store.prepare(folder, store.settings_record(cfg, ident))
    summaries = []
    for run in selected:
        summaries.append(process_run(cfg, run, ident, int(cores), force=force, dry_run=dry_run))
        if not dry_run:
            store.rebuild_index(folder)
    failed = [s["run_id"] for s in summaries if s["status"] == "failed"]
    index = pd.DataFrame(summaries) if dry_run else pd.read_csv(folder / store.INDEX_FILE)
    return GraphsResult(folder=folder, index=index, failed=failed, dry_run=dry_run)
