"""Crossover report: signs, crossing intervals, metric definitions, predictions."""
from __future__ import annotations

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

import cx_report as cr                                           # noqa: E402

RES_T = 0.0352


def test_resolutions_are_the_forecast_ones():
    assert cr.resolution("L2") == 0.6
    assert cr.resolution("D2") == pytest.approx(RES_T, abs=5e-5)


@pytest.mark.parametrize("x,s", [(0.04, 1), (-0.04, -1), (0.0, 0), (RES_T, 0),
                                 (-RES_T, 0), (RES_T + 1e-9, 1), (-RES_T - 1e-9, -1)])
def test_sign(x, s):
    assert cr.sign(x, RES_T) == s


def test_crossing_skips_an_unresolved_point():
    pts = [(0.0, -1.331), (0.25, -0.863), (0.5, -0.338), (0.75, 0.032), (1.0, 0.387)]
    xs = cr.crossings(pts, RES_T)
    assert len(xs) == 1
    x = xs[0]
    assert (x["lo"], x["hi"], x["inside"]) == (0.5, 1.0, [0.75])
    assert x["estimate"] == pytest.approx(0.5 + 0.5 * 0.338 / (0.338 + 0.387))


def test_crossing_between_neighbours():
    xs = cr.crossings([(1.0, 10.0), (0.0, -2.0), (0.25, 1.0)], 0.6)   # unsorted input
    assert [(x["lo"], x["hi"], x["inside"]) for x in xs] == [(0.0, 0.25, [])]
    assert xs[0]["estimate"] == pytest.approx(0.25 * 2.0 / 3.0)


def test_no_and_double_crossings():
    assert cr.crossings([(0.0, -1.0), (0.5, 0.01), (1.0, -2.0)], 0.6) == []
    xs = cr.crossings([(0.0, -1.0), (0.5, 2.0), (1.0, -2.0)], 0.6)
    assert [(x["lo"], x["hi"]) for x in xs] == [(0.0, 0.5), (0.5, 1.0)]


def test_metric_definitions():
    assert cr.l2_value(340.0, 345.5) == pytest.approx(5.5)
    # dT_EM(r27) - dT_EM(r26) = (77.051 - 75.071) - (77.761 - 75.443)
    assert cr.d2_value(77.761, 75.443, 77.051, 75.071) == pytest.approx(-0.338)


def test_judge():
    v = {("L2", "lam25"): 1.0, ("L2", "lam50"): 4.0, ("L2", "lam75"): 7.0,
         ("D2", "lam25"): -0.86, ("D2", "lam50"): -0.34, ("D2", "lam75"): 0.032}
    assert cr.judge(v, 0.6, RES_T) == dict(PL2=True, PD2=True)
    assert cr.judge({**v, ("L2", "lam25"): 0.6}, 0.6, RES_T)["PL2"] is False
    assert cr.judge({**v, ("D2", "lam75"): RES_T + 1e-6}, 0.6, RES_T)["PD2"] is False
    assert cr.judge({**v, ("D2", "lam50"): -RES_T}, 0.6, RES_T)["PD2"] is False
    assert cr.judge({**v, ("D2", "lam25"): None}, 0.6, RES_T)["PD2"] is None
    assert cr.judge({}, 0.6, RES_T) == dict(PL2=None, PD2=None)


# ------------------------------------------------ stand-in smoke (no solver) ---
@pytest.fixture
def world_on_disk(tmp_path, monkeypatch):
    import numpy as np
    import cx_run as cx
    import dc_points
    import flatout_index as fi
    import ladder_w8 as lw
    import mesh_convergence as mc
    from stresstest.physics.collocation import MODEL_FORM
    from stresstest.physics.setup_stamp import make_stamp
    from stresstest.rulebook.loader import load_rulebook
    for mod in (fi, lw):
        monkeypatch.setattr(mod, "CIRCUIT", mod.CIRCUIT)
        monkeypatch.setattr(mod, "WORLD", mod.WORLD)
    q = (0.5, 1.657, 3.905)
    monkeypatch.setattr(mc, "OUT_ROOT", tmp_path / "data")
    monkeypatch.setattr(dc_points, "world_values", lambda c, w: q)
    monkeypatch.setattr(cr, "HERE", tmp_path)
    lap = {("r26", 8.5): 80.0, ("r27", 8.5): 79.0, ("r26", 40.0): 78.0, ("r27", 40.0): 77.5}
    peak = {"r26": 95.0, "r27": 96.0}                         # m/s; L2 = +3.6 km/h

    def setup(stem, c, w):
        return dict(version=load_rulebook(stem).name, stem=stem, soc=4.0)

    def solve_one(ctx, ds, cap, k, warm_src=None, warm_meta=None):
        s = np.linspace(0.0, 5000.0, 11)
        v = np.full(11, 60.0)
        v[4] = peak[ctx["stem"]]
        np.savez(mc.OUT / f"ds{ds:g}_r{cap:g}_{k}.npz", failed=False, success=True,
                 model_form=MODEL_FORM, h=6.0, eps_final=mc.EPS_COEF * 6.0 / mc.POLISH_RATIO,
                 lap=lap[(ctx["stem"], cap)], s=s, v=v, E=np.linspace(4.0, 0.5, 11),
                 **make_stamp(load_rulebook(ctx["stem"]), 772.0, *q))
    monkeypatch.setattr(mc, "setup", setup)
    monkeypatch.setattr(mc, "solve_one", solve_one)
    cx.run(cx.order_now())
    return tmp_path


def test_report_end_to_end(world_on_disk, capsys):
    cells, values, ends, j = cr.report()
    assert values[("L2", "lam50")] == pytest.approx(3.6)
    # (79.0 - 77.5) - (80.0 - 78.0) = -0.5
    assert values[("D2", "lam50")] == pytest.approx(-0.5)
    assert j == dict(PL2=True, PD2=True)                # -0.5 s everywhere: < -RES_T
    out = capsys.readouterr().out
    assert "crossing: lambda in (0.75, 1.00)" in out    # D2: -0.5 at lam75, +0.387 fast
    assert "crossing: lambda in (0.00, 0.25)" in out    # L2: -1.767 slow, +3.6 at lam25
    assert (world_on_disk / "cx_report_validation.png").exists()
    assert (world_on_disk / "cx_report_engineering.png").exists()


def test_line_points_slow_at_zero_fast_at_one():
    ends = {"monza": (-1.331, 0.387)}
    vals = {("D2", "lam50"): -0.338, ("L2", "lam50"): 9.9, ("D2", "lam75"): None}
    assert cr.line_points("D2", "monza", vals, ends) == [(0.0, -1.331), (0.5, -0.338),
                                                         (1.0, 0.387)]