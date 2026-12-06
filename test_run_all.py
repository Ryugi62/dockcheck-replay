"""Fast checks for the replay runner (the full replay is `python3 run_all.py`, ~5 min)."""
import os, shutil, sys, tempfile
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_all


def test_counts_match_readme():
    assert len(run_all.INPUTS) == 8 and len(run_all.SCRIPTS) == 6
    rd = open(os.path.join(HERE, "README.md"), encoding="utf-8").read()
    assert "8/8 inputs + 6/6 results" in rd
    for s in run_all.SCRIPTS.values():
        assert os.path.exists(os.path.join(HERE, s)) and s in rd


def test_expected_results_present():
    for name in run_all.SCRIPTS:
        assert os.path.exists(os.path.join(HERE, "expected", name)), name


def test_bundled_inputs_match_sha256():
    assert run_all.check_inputs() == []


def test_changed_input_is_named(monkeypatch):
    t = tempfile.mkdtemp()
    try:
        shutil.copytree(run_all.DATA, os.path.join(t, "data"))
        open(os.path.join(t, "data/zenodo3614035/LF-785.zip"), "ab").write(b" ")
        monkeypatch.setattr(run_all, "DATA", os.path.join(t, "data"))
        bad = run_all.check_inputs()
        assert len(bad) == 1 and "LF-785.zip" in bad[0]
    finally:
        shutil.rmtree(t, ignore_errors=True)


def test_diff_catches_changed_number():
    assert run_all.diff({"a": [0.5, 1.0]}, {"a": [0.5, 1.0]}) == []
    assert run_all.diff({"a": [0.5, 1.0]}, {"a": [0.5, 0.99]}) != []
