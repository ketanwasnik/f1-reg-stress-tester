"""Decision 81 (c): Melbourne references-only ladder, K = 8 forced in both worlds.

pending() is run with no laps on disk (loaders stubbed): a forced-K8 world needs all
eight starts; --refs-only drops every envelope job and nothing else. Suzuka / Monza
forcing and job lists are unchanged. main() refuses --refs-only off Melbourne, a
--refs-only report, and any Melbourne window other than W3.
"""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import ladder_w8 as lw  # noqa: E402


@pytest.fixture
def empty_disk(monkeypatch):
    monkeypatch.setattr(lw, "load_ref_lite", lambda *a, **k: None)
    monkeypatch.setattr(lw, "_npz", lambda *a, **k: None)


def _ctx(monkeypatch, circuit, world, refs_only=False):
    monkeypatch.setattr(lw, "CIRCUIT", circuit)
    monkeypatch.setattr(lw, "WORLD", world)
    monkeypatch.setattr(lw, "REFS_ONLY", refs_only)


def test_force_k8_table():
    assert lw.FORCE_K8["melbourne"] == ("fast", "slow")
    assert lw.FORCE_K8["suzuka"] == ("slow",) and lw.FORCE_K8["monza"] == ("slow",)
    assert lw.MEL_SETS == ("r26",) and lw.MEL_WINDOW == 3 and lw.REFS_ONLY is False


@pytest.mark.parametrize("world", ["fast", "slow"])
def test_melbourne_refs_only_plans_8_refs_no_envelopes(monkeypatch, empty_disk, world):
    _ctx(monkeypatch, "melbourne", world, refs_only=True)
    assert lw.force_k8()
    refs, envs = lw.pending("r26", None)
    assert refs == [(7.0, k) for k in lw.STARTS_K8] and len(refs) == 8
    assert envs == []


@pytest.mark.parametrize("world", ["fast", "slow"])
def test_flag_drops_only_the_envelopes(monkeypatch, empty_disk, world):
    _ctx(monkeypatch, "melbourne", world, refs_only=False)
    refs_full, envs_full = lw.pending("r26", None)
    _ctx(monkeypatch, "melbourne", world, refs_only=True)
    refs_only, envs_only = lw.pending("r26", None)
    assert refs_full == refs_only
    assert len(envs_full) == len(lw.ENV_STARTS) * len(lw.SIDES) == 4 and envs_only == []


def test_melbourne_r27_refused_before_any_job(monkeypatch, empty_disk):
    _ctx(monkeypatch, "melbourne", "fast", refs_only=True)
    with pytest.raises(ValueError, match="not allowed"):
        lw.pending("r27", None)


@pytest.mark.parametrize("circuit, world, k8", [("suzuka", "fast", False),
                                                ("suzuka", "slow", True),
                                                ("monza", "fast", False),
                                                ("monza", "slow", True)])
def test_suzuka_monza_job_lists_unchanged(monkeypatch, empty_disk, circuit, world, k8):
    _ctx(monkeypatch, circuit, world)
    assert lw.force_k8() is k8
    refs, envs = lw.pending("r26", None)
    assert {c for c, _ in refs} == {8.5, 4.0}
    assert len(envs) == 2 * len(lw.ENV_STARTS) * len(lw.SIDES)


@pytest.mark.parametrize("argv, msg", [
    (["plan", "--circuit", "monza", "--window", "6", "--world", "fast", "--refs-only"],
     "Melbourne only"),
    (["plan", "--refs-only"], "Melbourne only"),
    (["report", "--circuit", "melbourne", "--window", "3", "--refs-only"], "no ladder report"),
    (["plan", "--circuit", "melbourne", "--window", "4", "--world", "fast"], "runs W3"),
])
def test_main_refusals(monkeypatch, argv, msg):
    monkeypatch.setattr(sys, "argv", ["ladder_w8.py"] + argv)
    monkeypatch.setattr(lw, "REFS_ONLY", False)
    monkeypatch.setattr(lw, "CIRCUIT", "suzuka")
    monkeypatch.setattr(lw, "WINDOW", 8)
    monkeypatch.setattr(lw, "WORLD", None)
    with pytest.raises(SystemExit, match=msg):
        lw.main()