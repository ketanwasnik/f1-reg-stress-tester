"""Grid pre-flight in the lambda worlds: GPL1 / GPL2 and the separate saved file."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

import grid_preflight as gp                                      # noqa: E402

TOL = gp.C1_TOL_MS


def test_sets_and_circuits():
    assert gp.LAMBDA_SETS == ("r26", "r27")
    assert gp.LAMBDA_KEYS == ("suzuka", "monza")
    assert gp.WORLD_NAMES == ("fast", "slow")


@pytest.mark.parametrize("peak,ok", [
    (90.0, True), (95.0, True), (85.0, True),            # inside / on the ends
    (85.0 - TOL, True), (95.0 + TOL, True),              # on the widened edges
    (85.0 - TOL - 1e-6, False), (95.0 + TOL + 1e-6, False)])
def test_gpl2_range(peak, ok):
    assert gp.judge_gpl2(peak, (85.0, 95.0)) is ok
    assert gp.judge_gpl2(peak, (95.0, 85.0)) is ok       # order of ends irrelevant


def test_gpl2_without_endpoints_not_judged():
    assert gp.judge_gpl2(90.0, None) is None


def _case(peak, g0=True):
    return dict(G0=g0, peak=peak)


def test_judge_lambda_aggregates():
    ends = {("monza", "r26"): (95.0, 98.0), ("monza", "r27"): (97.0, 113.0)}
    cases = {("monza", "r26", "lam25"): _case(95.5),
             ("monza", "r27", "lam25"): _case(100.0)}
    gpl, per = gp.judge_lambda(cases, ends)
    assert gpl == dict(GPL1=True, GPL2=True)
    cases[("monza", "r27", "lam75")] = _case(120.0, g0=False)
    gpl, per = gp.judge_lambda(cases, ends)
    assert gpl == dict(GPL1=False, GPL2=False)
    assert per[("monza", "r27", "lam75")] is False


def test_judge_lambda_gpl2_not_judged_if_any_end_missing():
    cases = {("monza", "r26", "lam25"): _case(95.5),
             ("suzuka", "r26", "lam25"): _case(90.0)}
    gpl, per = gp.judge_lambda(cases, {("monza", "r26"): (95.0, 98.0)})
    assert gpl["GPL2"] is None and gpl["GPL1"] is True
    assert per[("suzuka", "r26", "lam25")] is None
    assert gp.judge_lambda({}, {})[0] == dict(GPL1=None, GPL2=None)


def test_gp_predictions_ignore_lambda_cases():
    base = {("monza", "r26", "fast"): _case(98.0), ("monza", "r26", "slow"): _case(95.0)}
    lam = {**base, ("monza", "r26", "lam50"): _case(130.0, g0=False)}
    assert gp.judge_predictions(lam) == gp.judge_predictions(base)


def _save(out, key, suffix, sets, worlds, peaks):
    n = (len(sets), len(worlds))
    out.mkdir(parents=True, exist_ok=True)
    np.savez(out / f"grid_preflight_{key}{suffix}.npz", sets=np.array(sets),
             worlds=np.array(worlds), rules=np.array([f"{s}:x" for s in sets]),
             s=np.linspace(0, 100, 5), v=np.full(n + (5,), 80.0),
             peak=np.array(peaks, float), s_peak=np.zeros(n), vt_flat=np.full(n, 99.0),
             vt_desc=np.full(n, 99.0), q_d=np.full(n, 0.5), mu=np.full(n, 1.657),
             q_l=np.full(n, 3.9), theta_min=-0.01, m=772.0, v_grid_hi=120.0,
             v_ceiling_default=120.0, v_ceil_preflight=150.0)


def test_endpoint_peaks_read_slow_then_fast(tmp_path, monkeypatch):
    monkeypatch.setattr(gp, "OUT_DIR", tmp_path)
    _save(tmp_path, "monza", "", ["r26", "r27", "r27_a5"], ["fast", "slow"],
          [[98.2, 95.1], [112.9, 97.2], [96.5, 91.1]])
    assert gp.endpoint_peaks("monza") == {("monza", "r26"): (95.1, 98.2),
                                          ("monza", "r27"): (97.2, 112.9)}
    assert gp.endpoint_peaks("suzuka") == {}


def test_report_lambda_smoke(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(gp, "OUT_DIR", tmp_path)
    monkeypatch.setattr(gp, "HERE", tmp_path)
    _save(tmp_path, "monza", "", ["r26", "r27"], ["fast", "slow"],
          [[98.2, 95.1], [112.9, 97.2]])
    _save(tmp_path, "monza", "_lambda", ["r26", "r27"], ["lam25", "lam50", "lam75"],
          [[95.9, 96.7, 97.5], [100.0, 104.0, 108.0]])
    gp.report_lambda(["monza"])
    out = capsys.readouterr().out
    assert "GPL1: PASS" in out and "GPL2: PASS" in out
    assert "G0: PASS  (6/6 cases)" in out
    assert (tmp_path / "grid_preflight_monza_lambda_validation.png").exists()
    assert (tmp_path / "grid_preflight_lambda_engineering.png").exists()
    assert not (tmp_path / "grid_preflight_monza_validation.png").exists()