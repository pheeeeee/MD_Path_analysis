"""Settings of stage 1 (PLAN.md 1.4): read a YAML file or a mapping, fill the defaults, resolve the paths, check
every value.

    resolve(settings)       the settings, ready to use, from a YAML path (load) or a mapping (from_dict)
    method_settings(cfg)    the part that changes the numbers of a graph (hashed for the guard of folder A)
    run_settings(cfg, run)  warm-up and end of one run: its own values, or the defaults of `frames`

The YAML file (configs/graphs_tcr_cd3.yaml is an annotated example):

    output       folder A (a relative path is taken from the settings file's folder)
    data_root    optional: relative topology and trajectory paths are taken from here
    system       selection (MDAnalysis), exclude_resnames, chains (segid -> label, name, unit),
                 groups (name -> list of segids)
    runs         list of {id, condition, topology, trajectory, optional warmup_ns and end}
    frames       warmup_ns, end: null | {dissociation: [group, group], cutoff_A, margin_ns} | {time_ns, margin_ns}
    windows      N, the number of equal windows of a run
    edges        cutoff_A, persistence, exclude_sequence_neighbours
    gc           k, the neighbours of the mutual-information estimator
"""
from __future__ import annotations

import copy
import os
from pathlib import Path

import yaml

DEFAULTS = {
    "data_root": None,
    "system": {"selection": "protein", "exclude_resnames": [], "chains": {}, "groups": {}},
    "frames": {"warmup_ns": 0.0, "end": None},
    "edges": {"cutoff_A": 4.5, "persistence": 0.75, "exclude_sequence_neighbours": True},
    "gc": {"k": 7},
}
REQUIRED = ("output", "runs", "windows")
TOP_KEYS = {"output", "data_root", "system", "runs", "frames", "windows", "edges", "gc"}
SECTION_KEYS = {"system": {"selection", "exclude_resnames", "chains", "groups"},
                "frames": {"warmup_ns", "end"},
                "edges": {"cutoff_A", "persistence", "exclude_sequence_neighbours"},
                "gc": {"k"}}
RUN_KEYS = {"id", "condition", "topology", "trajectory", "warmup_ns", "end"}
CHAIN_KEYS = {"label", "name", "unit"}
METHOD_KEYS = ("system", "frames", "windows", "edges", "gc")


class SettingsError(ValueError):
    """A settings file that cannot be used; the message names the key."""


def _number(x):
    return isinstance(x, (int, float)) and not isinstance(x, bool)


def _merge(base, over):
    out = copy.deepcopy(base)
    for k, v in over.items():
        out[k] = _merge(out[k], v) if isinstance(v, dict) and isinstance(out.get(k), dict) else copy.deepcopy(v)
    return out


def _require(cond, msg):
    if not cond:
        raise SettingsError(msg)


def check_end(end, groups, where):
    """The end of a run, with margin_ns filled (default 0); None = no end cut."""
    if end is None:
        return None
    _require(isinstance(end, dict), f"{where}: end must be a mapping or null")
    kinds = [k for k in ("dissociation", "time_ns") if k in end]
    _require(len(kinds) == 1, f"{where}: end needs exactly one of dissociation, time_ns")
    allowed = {"dissociation", "cutoff_A", "margin_ns"} if kinds[0] == "dissociation" else {"time_ns", "margin_ns"}
    _require(set(end) <= allowed, f"{where}: unknown keys {sorted(set(end) - allowed)} in end")
    out = dict(end)
    out["margin_ns"] = float(end.get("margin_ns", 0.0)) if _number(end.get("margin_ns", 0.0)) else None
    _require(out["margin_ns"] is not None and out["margin_ns"] >= 0, f"{where}: end.margin_ns must be a number >= 0")
    if kinds[0] == "dissociation":
        pair = end["dissociation"]
        _require(isinstance(pair, list) and len(pair) == 2 and pair[0] != pair[1],
                 f"{where}: end.dissociation must name two different groups")
        _require(all(g in groups for g in pair), f"{where}: end.dissociation names groups {pair}, not all in system.groups")
        _require(_number(end.get("cutoff_A")) and end["cutoff_A"] > 0, f"{where}: end.cutoff_A must be a number > 0")
        out["cutoff_A"] = float(end["cutoff_A"])
    else:
        _require(_number(end["time_ns"]) and end["time_ns"] > 0, f"{where}: end.time_ns must be a number > 0")
        out["time_ns"] = float(end["time_ns"])
    return out


def check(cfg):
    """Check every value of filled settings (raises SettingsError)."""
    _require(isinstance(cfg["output"], str) and cfg["output"], "output must be a path")
    _require(cfg["data_root"] is None or (isinstance(cfg["data_root"], str) and cfg["data_root"]),
             "data_root must be a path")
    s = cfg["system"]
    _require(isinstance(s["selection"], str) and s["selection"].strip(), "system.selection must be a non-empty string")
    _require(isinstance(s["exclude_resnames"], list) and all(isinstance(x, str) for x in s["exclude_resnames"]),
             "system.exclude_resnames must be a list of residue names")
    _require(isinstance(s["chains"], dict), "system.chains must be a mapping segid -> {label, name, unit}")
    for seg, c in s["chains"].items():
        _require(isinstance(c, dict) and set(c) <= CHAIN_KEYS and all(isinstance(v, str) and v for v in c.values()),
                 f"system.chains.{seg}: keys among {sorted(CHAIN_KEYS)}, values non-empty strings")
    labels = [c.get("label", seg) for seg, c in s["chains"].items()]
    _require(len(labels) == len(set(labels)), "system.chains: labels must differ between chains")
    _require(isinstance(s["groups"], dict), "system.groups must be a mapping name -> list of segids")
    for g, members in s["groups"].items():
        _require(isinstance(members, list) and members and all(isinstance(x, str) for x in members),
                 f"system.groups.{g} must be a non-empty list of segids")
    f = cfg["frames"]
    _require(_number(f["warmup_ns"]) and f["warmup_ns"] >= 0, "frames.warmup_ns must be a number >= 0")
    f["warmup_ns"] = float(f["warmup_ns"])
    f["end"] = check_end(f["end"], s["groups"], "frames")
    _require(isinstance(cfg["windows"], int) and not isinstance(cfg["windows"], bool) and cfg["windows"] >= 1,
             "windows must be an integer >= 1")
    e = cfg["edges"]
    _require(_number(e["cutoff_A"]) and e["cutoff_A"] > 0, "edges.cutoff_A must be a number > 0")
    _require(_number(e["persistence"]) and 0 < e["persistence"] < 1, "edges.persistence must lie between 0 and 1")
    _require(isinstance(e["exclude_sequence_neighbours"], bool), "edges.exclude_sequence_neighbours must be true or false")
    k = cfg["gc"]["k"]
    _require(isinstance(k, int) and not isinstance(k, bool) and k >= 1, "gc.k must be an integer >= 1")
    _require(isinstance(cfg["runs"], list) and cfg["runs"], "runs must be a non-empty list")
    ids = set()
    for i, r in enumerate(cfg["runs"]):
        where = f"runs[{i}]"
        _require(isinstance(r, dict), f"{where} must be a mapping")
        _require(set(r) <= RUN_KEYS, f"{where}: unknown keys {sorted(set(r) - RUN_KEYS)}")
        for key in ("id", "condition", "topology", "trajectory"):
            _require(key in r, f"{where}: {key} is required")
        rid = r["id"]
        _require(isinstance(rid, str) and rid and "/" not in rid and not rid.startswith("."),
                 f"{where}: id must be a non-empty string without '/' that does not start with '.'")
        _require(rid not in ids, f"{where}: run id {rid!r} appears twice")
        ids.add(rid)
        _require(isinstance(r["condition"], str) and r["condition"], f"{where}: condition must be a non-empty string")
        _require(isinstance(r["topology"], str), f"{where}: topology must be a path")
        traj = r["trajectory"]
        _require(isinstance(traj, str) or (isinstance(traj, list) and traj and all(isinstance(t, str) for t in traj)),
                 f"{where}: trajectory must be a path or a list of paths")
        if "warmup_ns" in r:
            _require(_number(r["warmup_ns"]) and r["warmup_ns"] >= 0, f"{where}: warmup_ns must be a number >= 0")
            r["warmup_ns"] = float(r["warmup_ns"])
        if "end" in r:
            r["end"] = check_end(r["end"], s["groups"], where)
    return cfg


def resolve(settings):
    """Checked settings from the path of a YAML file or from a mapping with the same keys."""
    if isinstance(settings, dict):
        return from_dict(settings)
    if isinstance(settings, (str, os.PathLike)):
        return load(settings)
    raise SettingsError("settings must be the path of a YAML file or a mapping")


def load(path):
    """Settings from a YAML file; relative paths are taken from the file's folder."""
    path = Path(path).resolve()
    user = yaml.safe_load(open(path)) or {}
    return from_dict(user, base_dir=path.parent, source=str(path))


def from_dict(user, base_dir=None, source="<dict>"):
    """Settings from a mapping with the keys of the YAML file: defaults filled, paths resolved and absolute, every
    value checked. Relative paths are taken from base_dir (default: the current folder). The mapping is not changed."""
    _require(isinstance(user, dict), "the settings must be a mapping")
    user = copy.deepcopy(user)
    for key in ("output", "data_root"):                    # a dict may carry pathlib paths
        if isinstance(user.get(key), os.PathLike):
            user[key] = os.fspath(user[key])
    for r in user.get("runs") or []:
        if isinstance(r, dict):
            for key in ("topology", "trajectory"):
                v = r.get(key)
                if isinstance(v, os.PathLike):
                    r[key] = os.fspath(v)
                elif isinstance(v, list):
                    r[key] = [os.fspath(t) if isinstance(t, os.PathLike) else t for t in v]
    _require(set(user) <= TOP_KEYS, f"unknown keys {sorted(set(user) - TOP_KEYS)}")
    for key in REQUIRED:
        _require(key in user, f"{key} is required")
    for sec, keys in SECTION_KEYS.items():
        if sec in user:
            _require(isinstance(user[sec], dict), f"{sec} must be a mapping")
            _require(set(user[sec]) <= keys, f"{sec}: unknown keys {sorted(set(user[sec]) - keys)}")
    cfg = check(_merge(DEFAULTS, user))
    here = Path(base_dir).resolve() if base_dir is not None else Path.cwd()
    cfg["output"] = str((here / cfg["output"]).resolve())
    root = (here / cfg["data_root"]).resolve() if cfg["data_root"] else here
    cfg["data_root"] = str(root) if cfg["data_root"] else None
    for r in cfg["runs"]:
        r["topology"] = str((root / r["topology"]).resolve())
        trajs = r["trajectory"] if isinstance(r["trajectory"], list) else [r["trajectory"]]
        r["trajectory"] = [str((root / t).resolve()) for t in trajs]
    cfg["settings_file"] = source
    return cfg


def method_settings(cfg):
    """Everything that changes the numbers of a graph: system, frames, windows, edges, gc."""
    return {k: copy.deepcopy(cfg[k]) for k in METHOD_KEYS}


def run_settings(cfg, run):
    """Warm-up (ns) and end of one run: the run's own values, otherwise those of `frames`."""
    return {"warmup_ns": run.get("warmup_ns", cfg["frames"]["warmup_ns"]),
            "end": run["end"] if "end" in run else cfg["frames"]["end"]}
