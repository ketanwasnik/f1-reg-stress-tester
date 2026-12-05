"""the r27 slow 8.5 MJ extra start 'wref' (ladder_w8_wref.py) and how
ladder_w8 counts it (EXTRA_STARTS: only if it solved)."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

import ladder_w8 as lw                                            # noqa: E402
import ladder_w8_wref as wr                                       # noqa: E402

CAPS = (8.5, 4.0)
# run-1 slow r27 8.5 MJ laps (ladder_suzuka_slow_run.txt) and a5 pert1
K8 = {"base": 94.838, "pert": 94.841, "pert1": 94.825, "pert2": 94.838,
      "pert3": 94.842, "pert4": 94.838, "pert5": 94.838, "pert6": 94.838}
A5 = 94.786


# --------------------------------------------------------------- judge --------
def test_judge_pass_and_new_best():
    r = wr.judge(K8, 94.780, A5)
    assert r["w46"] is True and r["changed"]
    assert r["old_best"] == ("pert1", 94.825) and r["new_best"] == ("wref", 94.780)


@pytest.mark.parametrize("lap, w46", [(A5 + 0.0009, True), (A5 + 0.0011, False)])
def test_judge_tolerance_edge(lap, w46):
    assert wr.judge(K8, lap, A5)["w46"] is w46


def test_judge_missed_but_still_better():
    r = wr.judge(K8, 94.800, A5)                  # misses W46, still beats pert1
    assert r["w46"] is False and r["changed"] and r["new_best"][0] == "wref"


def test_judge_worse_than_k8_keeps_reference():
    r = wr.judge(K8, 94.830, A5)
    assert r["w46"] is False and not r["changed"]
    assert r["new_best"] == ("pert1", 94.825)


def test_judge_failed_wref():
    r = wr.judge(K8, None, A5)
    assert r["w46"] is None and not r["changed"] and r["new_best"] == ("pert1", 94.825)


# ------------------------------------------------------------ archive ---------
def _env(path, ref_start):
    path.parent.mkdir(parents=True, exist_ok=True)
    np.savez(path, ref_start=ref_start, phi=80.0)


def test_archive_moves_only_other_reference(tmp_path):
    a, b, c = tmp_path / "e_max_ref.npz", tmp_path / "e_min_ref.npz", tmp_path / "e_max_xs.npz"
    _env(a, "pert1")
    _env(b, "wref")
    _env(c, "pert1")
    moved = wr.archive_envelopes([a, b, c, tmp_path / "absent.npz"], "wref")
    assert sorted(m.name for m in moved) == ["e_max_ref.npz", "e_max_xs.npz"]
    assert not a.exists() and b.exists() and not c.exists()
    assert (tmp_path / "run1" / "e_max_ref.npz").exists()
    assert wr.archive_envelopes([a, b, c], "wref") == []       # second call: nothing


def test_archive_never_overwrites(tmp_path):
    a = tmp_path / "e_max_ref.npz"
    _env(a, "pert1")
    _env(tmp_path / "run1" / "e_max_ref.npz", "pert1")
    with pytest.raises(FileExistsError):
        wr.archive_envelopes([a], "wref")
    assert a.exists()


# ------------------------------------------------- ladder counts the start ----
def test_extra_start_context():
    old = (lw.CIRCUIT, lw.WORLD, lw.WINDOW)
    try:
        wr.set_context()
        assert lw.ref_starts("r27", 8.5) == lw.STARTS_K8 + ("wref",)
        assert lw.ref_starts("r27", 4.0) == lw.STARTS_K8
        assert lw.ref_starts("r27_a5", 8.5) == lw.STARTS_K8
        lw.WORLD = "fast"
        assert lw.ref_starts("r27", 8.5) == lw.STARTS_K8
    finally:
        lw.CIRCUIT, lw.WORLD, lw.WINDOW = old


def _lite(lap, ok=True):
    return dict(failed=not ok, success=ok, form_ok=True, eps_final=0.18,
                eps_nominal=0.18, lap=lap if ok else np.nan, j_reg=lap, phi_w8=80.0)


def _inp(wref):
    refs = {c: {k: _lite(v) for k, v in K8.items()} for c in CAPS}
    if wref is not None:
        refs[8.5]["wref"] = wref
    return dict(caps_ref=CAPS, dT=0.0249, w8_nodes=np.arange(3), published={},
                sets={"r27": dict(caps=CAPS, refs=refs, env={})}, force_k8=True)


def test_analyse_counts_a_solved_wref():
    r = lw.analyse(_inp(_lite(94.780)))
    assert r["checks"]["L1"][0]
    assert r["rows"]["r27"]["ref"][8.5]["start"] == "wref"
    assert r["rows"]["r27"]["ref"][4.0]["start"] != "wref"


def test_analyse_ignores_a_failed_wref():
    r = lw.analyse(_inp(_lite(np.nan, ok=False)))
    assert r["checks"]["L1"][0]                     # a failed extra start is not required
    assert r["rows"]["r27"]["ref"][8.5]["start"] == "pert1"


def test_analyse_without_wref_unchanged():
    r = lw.analyse(_inp(None))
    assert r["rows"]["r27"]["ref"][8.5]["start"] == "pert1"


# --------------------------------------------------------------- smoke --------
def test_main_smoke_wref_on_disk(tmp_path, monkeypatch, capsys):
    """wref already solved and better: no solve, W46 judged, run-1 envelopes moved."""
    import types
    laps = {("r27_a5", "pert1"): A5, ("r27", "wref"): 94.781,
            **{("r27", k): v for k, v in K8.items()}}
    monkeypatch.setattr(lw, "w8_window",
                        lambda: (types.SimpleNamespace(nodes=np.arange(3)), None))
    monkeypatch.setattr(wr, "lite_lap", lambda stem, start, nodes8: laps.get((stem, start)))
    monkeypatch.setattr(lw, "ref_file", lambda stem, cap, start: tmp_path / f"{stem}_{start}.npz")
    monkeypatch.setattr(lw, "env_dir", lambda stem: tmp_path / "env")
    monkeypatch.setattr(lw, "env_file", lambda stem, cap, side, est:
                        tmp_path / "env" / f"{side}_r{cap:g}_{est}.npz")
    (tmp_path / "r27_wref.npz").write_bytes(b"")
    for side in lw.SIDES:
        for est in lw.ENV_STARTS:
            _env(tmp_path / "env" / f"{side}_r8.5_{est}.npz", "pert1")
    old = (lw.CIRCUIT, lw.WORLD, lw.WINDOW)
    try:
        wr.main()
    finally:
        lw.CIRCUIT, lw.WORLD, lw.WINDOW = old
    out = capsys.readouterr().out
    assert "already on disk" in out and "W46: PASS" in out
    assert "pert1 94.825 s -> wref 94.781 s" in out
    assert len(list((tmp_path / "env" / "run1").glob("*.npz"))) == 4