"""The entry function of stage 1 (PLAN.md 1.9) and the command that calls it: what raises, what is refused.

The computing path is tested by tests/test_regression_graphs.py, which calls gcpaths.build_graphs on real data.
"""
from __future__ import annotations

import pytest
import yaml

import gcpaths
from gcpaths import cli
from gcpaths.graphs import config, run, store


def settings(tmp_path, **over):
    d = {"output": str(tmp_path / "folderA"), "windows": 4,
         "runs": [{"id": "r1", "condition": "c", "topology": "a.pdb", "trajectory": "a.xtc"}]}
    d.update(over)
    return d


def test_exported():
    assert gcpaths.build_graphs is run.build_graphs
    assert gcpaths.GraphsResult is run.GraphsResult


def test_bad_settings_raise(tmp_path):
    with pytest.raises(config.SettingsError, match="windows"):
        gcpaths.build_graphs(settings(tmp_path, windows=0))


def test_unknown_run_raises(tmp_path):
    with pytest.raises(ValueError, match="not in the settings"):
        gcpaths.build_graphs(settings(tmp_path), runs=["r2"])


def test_folder_of_other_settings_raises(tmp_path):
    s = settings(tmp_path)
    folder = tmp_path / "folderA"
    store.prepare(folder, store.settings_record(config.resolve(settings(tmp_path, windows=2)), run.identity()))
    with pytest.raises(store.GuardError):
        gcpaths.build_graphs(s)


def test_missing_input_is_a_failed_run_not_an_exception(tmp_path):
    result = gcpaths.build_graphs(settings(tmp_path))
    assert not result.ok and result.failed == ["r1"]
    assert result.index.status.tolist() == ["failed"]
    assert "input files not found" in result.index.error.iloc[0]
    assert not store.is_complete(result.folder, "r1")


def test_command_exit_codes(tmp_path, capsys):
    p = tmp_path / "s.yaml"
    p.write_text(yaml.safe_dump(settings(tmp_path, windows=0)))
    assert cli.main(["graphs", str(p)]) == 2
    assert "windows" in capsys.readouterr().err
    p.write_text(yaml.safe_dump(settings(tmp_path)))
    assert cli.main(["graphs", str(p)]) == 1                    # the input files do not exist: one failed run
    assert cli.main(["graphs", str(tmp_path / "missing.yaml")]) == 2
