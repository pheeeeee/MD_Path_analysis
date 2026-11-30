"""Settings of stage 1: the example file loads, defaults are filled, paths resolve, bad values are refused."""
from __future__ import annotations

import copy
from pathlib import Path

import pytest
import yaml

from gcpaths.graphs import config

EXAMPLE = Path(__file__).resolve().parents[1] / "configs" / "graphs_tcr_cd3.yaml"


def write(tmp_path, data, name="settings.yaml"):
    p = tmp_path / name
    p.write_text(yaml.safe_dump(data))
    return p


def minimal(**over):
    d = {"output": "out", "windows": 4,
         "runs": [{"id": "r1", "condition": "c", "topology": "a.pdb", "trajectory": "a.xtc"}]}
    d.update(over)
    return d


def test_example_loads():
    cfg = config.load(EXAMPLE)
    assert len(cfg["runs"]) == 13
    assert cfg["windows"] == 4
    assert cfg["frames"]["end"] == {"dissociation": ["TCR", "CD3"], "cutoff_A": 6.0, "margin_ns": 2.0}
    ramp = [r for r in cfg["runs"] if "smd_ramp" in r["id"]]
    assert len(ramp) == 5 and all(config.run_settings(cfg, r)["warmup_ns"] == 0.0 for r in ramp)
    assert config.run_settings(cfg, cfg["runs"][0])["warmup_ns"] == 45.0
    assert all(Path(r["topology"]).is_absolute() and len(r["trajectory"]) == 1 for r in cfg["runs"])


def test_defaults_and_paths(tmp_path):
    cfg = config.load(write(tmp_path, minimal()))
    assert cfg["edges"] == {"cutoff_A": 4.5, "persistence": 0.75, "exclude_sequence_neighbours": True}
    assert cfg["gc"] == {"k": 7} and cfg["frames"] == {"warmup_ns": 0.0, "end": None}
    assert cfg["output"] == str(tmp_path / "out")
    assert cfg["runs"][0]["trajectory"] == [str(tmp_path / "a.xtc")]
    rs = config.run_settings(cfg, cfg["runs"][0])
    assert rs == {"warmup_ns": 0.0, "end": None}


def test_data_root_and_run_override(tmp_path):
    d = minimal(data_root="data", frames={"warmup_ns": 10, "end": {"time_ns": 50}})
    d["runs"][0].update({"warmup_ns": 0, "end": None})
    cfg = config.load(write(tmp_path, d))
    assert cfg["runs"][0]["topology"] == str(tmp_path / "data" / "a.pdb")
    assert cfg["frames"]["end"] == {"time_ns": 50.0, "margin_ns": 0.0}
    assert config.run_settings(cfg, cfg["runs"][0]) == {"warmup_ns": 0.0, "end": None}


def test_dict_gives_the_same_settings_as_yaml():
    from_yaml = config.load(EXAMPLE)
    from_dict = config.from_dict(yaml.safe_load(open(EXAMPLE)), base_dir=EXAMPLE.parent)
    assert from_dict.pop("settings_file") == "<dict>" and from_yaml.pop("settings_file") == str(EXAMPLE)
    assert from_dict == from_yaml


def test_dict_is_not_changed_and_paths_may_be_pathlib(tmp_path, monkeypatch):
    d = minimal(output=tmp_path / "out")
    d["runs"][0]["trajectory"] = [tmp_path / "a.xtc"]
    snapshot = copy.deepcopy(d)
    monkeypatch.chdir(tmp_path)
    cfg = config.resolve(d)
    assert d == snapshot                                                   # the caller's dict is unchanged
    assert cfg["output"] == str(tmp_path / "out")
    assert cfg["runs"][0]["topology"] == str(tmp_path / "a.pdb")          # relative: from the current folder
    assert cfg["runs"][0]["trajectory"] == [str(tmp_path / "a.xtc")]
    with pytest.raises(config.SettingsError, match="path of a YAML file or a mapping"):
        config.resolve(42)


def test_method_settings_leave_out_runs_and_paths(tmp_path):
    cfg = config.load(write(tmp_path, minimal()))
    assert set(config.method_settings(cfg)) == {"system", "frames", "windows", "edges", "gc"}


@pytest.mark.parametrize("change, message", [
    ({"windows": 0}, "windows"),
    ({"edges": {"persistence": 1.0}}, "persistence"),
    ({"edges": {"cutoff_A": -1}}, "cutoff_A"),
    ({"gc": {"k": 0}}, "gc.k"),
    ({"frames": {"warmup_ns": -5}}, "warmup_ns"),
    ({"frames": {"end": {"dissociation": ["A", "B"], "cutoff_A": 6}}}, "system.groups"),
    ({"frames": {"end": {"time_ns": 5, "dissociation": ["A", "B"]}}}, "exactly one"),
    ({"extra": 1}, "unknown keys"),
    ({"edges": {"cutof_A": 4.5}}, "unknown keys"),
])
def test_bad_values_are_refused(tmp_path, change, message):
    with pytest.raises(config.SettingsError, match=message):
        config.load(write(tmp_path, minimal(**change)))


def test_bad_runs_are_refused(tmp_path):
    d = minimal()
    d["runs"].append(dict(d["runs"][0]))
    with pytest.raises(config.SettingsError, match="appears twice"):
        config.load(write(tmp_path, d))
    d = minimal()
    del d["runs"][0]["condition"]
    with pytest.raises(config.SettingsError, match="condition is required"):
        config.load(write(tmp_path, d))
    d = minimal()
    d["runs"][0]["id"] = "a/b"
    with pytest.raises(config.SettingsError, match="id must be"):
        config.load(write(tmp_path, d))
    with pytest.raises(config.SettingsError, match="windows is required"):
        d = minimal()
        del d["windows"]
        config.load(write(tmp_path, d))
