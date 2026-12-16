"""D-C metrics: kernels, derive, predictions, report smoke."""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import dc_metrics as dm  # noqa: E402
import dc_points as dp  # noqa: E402


def _p(knob, ctx=False):
    return next(p for p in dp.POINTS if p.knob == knob and p.context == ctx)


def test_constants_pinned():
    import h1_map_v20 as hm
    from stresstest.hazard import flatout as fo
    assert dm.RES_A_KMH == hm.PRED["P4_PEAK_RES_KMH"] == 1.0
    assert dm.RES_F == fo.RES_F == 0.02
    assert dm.DT_S == 0.0249 and dm.TENTH_S == 0.1
    assert dm.PDB1_SIGN == {"C5.2.10": -1, "C5.2.9": -1, "C5.2.7": 1, "C5.2.8": 1}


def test_worst_window():
    rows = [dict(bound=100.0, w=3, rej_m=0), dict(bound=float("nan"), w=5, rej_m=0),
            dict(bound=140.0, w=8, rej_m=2)]
    assert dm.worst_window(rows) == (140.0, 8, True)
    assert dm.worst_window([dict(bound=float("nan"), w=1, rej_m=0)]) is None


def test_res_b_and_score():
    a, b = dict(s1=0.019, floor=0.0), dict(s1=0.01, floor=0.031)
    assert dm.res_b(a, b) == 0.031
    assert dm.res_b(dict(s1=0, floor=0), dict(s1=0, floor=0)) == 0.02
    assert dm.score(10.0, 0.5) == pytest.approx(2.0)
    assert dm.score(10.0, 0.0249) == pytest.approx(10.0 / 0.249)
    assert dm.score(10.0, 0.0248) is None and dm.score(None, 0.5) is None


def test_ranking_excludes_context_and_unranked():
    a, b, c = _p("C5.2.7"), _p("C5.2.10"), _p("C5.2.7", True)
    assert dm.ranking([(a, 1.0), (b, 3.0), (c, 9.0), (_p("C5.2.9"), None)]) == \
        [(b, 3.0), (a, 1.0)]


def test_judge_sign():
    up, ctx = _p("C5.2.7"), _p("C5.2.7", True)
    sign = lambda p: 1  # noqa: E731
    assert dm.judge_sign([(up, 5.0, True, 1.0), (ctx, -5.0, True, 1.0)], sign) == \
        (True, 2, [])
    v, n, miss = dm.judge_sign([(up, -5.0, True, 1.0), (ctx, 5.0, True, 1.0)], sign)
    assert v is False and n == 2 and miss == [up, ctx]
    assert dm.judge_sign([(up, -0.9, True, 1.0)], sign) == (None, 0, [])     # resolution
    assert dm.judge_sign([(up, -1.0, True, 1.0)], sign) == (None, 0, [])     # at edge
    assert dm.judge_sign([(up, -5.0, False, 1.0)], sign) == (None, 0, [])    # not ok


def test_judge_pda2():
    a7, a10, a9 = _p("C5.2.7"), _p("C5.2.10"), _p("C5.2.9")
    assert dm.judge_pda2({"x": [(a7, 3), (a10, 1)]}) == (True, 1, [])
    assert dm.judge_pda2({"x": [(a9, 5), (a10, 3), (a7, 1)]}) == (False, 1, ["x"])
    assert dm.judge_pda2({"x": [(a7, 3)], "y": []}) == (None, 0, [])


def _cell():
    pts = []
    for p in dp.POINTS:
        cost = -0.1 if p.context else (0.01 if p.knob == "C5.2.8" else 0.5)
        pts.append(dict(p=p, st="REUSE", lap=90.0 + cost,
                        A=dict(H=150.0 - (-3 if p.context else (8 if p.knob == "C5.2.7" else 5)),
                               ok=True),
                        B=dict(H=0.30 + (0.05 if p.knob in ("C5.2.10", "C5.2.9")
                                         else -0.05) * (-1 if p.context else 1),
                               s1=0.0, floor=0.0, ok=True)))
    return dict(anchor=dict(lap=90.0, A=dict(H=150.0, ok=True),
                            B=dict(H=0.30, s1=0.0, floor=0.0, ok=True)), points=pts)


def test_derive():
    rows = {d["p"]: d for d in dm.derive(_cell())}
    d = rows[_p("C5.2.7")]
    assert d["cost"] == pytest.approx(0.5) and d["rA"] == pytest.approx(8.0)
    assert d["sA"] == pytest.approx(1.6) and d["rB"] == pytest.approx(5.0)
    assert rows[_p("C5.2.8")]["sA"] is None                       # 10 ms: NOT RANKED
    assert rows[_p("C5.2.10")]["rB"] == pytest.approx(-5.0)
    assert rows[_p("C5.2.7", True)]["rA"] == pytest.approx(-3.0)
    bad = _cell()
    bad["anchor"]["A"]["ok"] = False
    assert all(d["rA"] is None and d["sA"] is None for d in dm.derive(bad))


def test_report_predictions_on_stand_in(monkeypatch, capsys, tmp_path):
    data = {(c, w): _cell() for c in dp.CIRCUITS for w in dp.WORLDS}
    for v in data.values():
        v["anchor"]["A"].update(w=8, cens=False, fails=[])
        for r in v["points"]:
            r["A"].update(w=8, cens=False, fails=[], e1=0.5)
    monkeypatch.setattr(dm, "collect", lambda: data)
    monkeypatch.setattr(dm, "HERE", tmp_path)
    dm.report()
    out = capsys.readouterr().out
    assert "Prediction PD-A1 (sign, D-A): PASS" in out
    assert "Prediction PD-A2 (C5.2.7 above C5.2.10): PASS" in out
    assert "Prediction PD-B1 (sign, D-B): PASS" in out
    assert (tmp_path / "dc_metrics_validation.png").exists()
    assert (tmp_path / "dc_metrics_engineering.png").exists()


def test_db_lap_is_one_minus_flat(monkeypatch):
    import types
    fi = types.SimpleNamespace(
        geometry=lambda stem: {"stem": stem},
        analyse_lap=lambda lap, geo: dict(sh={"time": {"flat": 0.7}}, s1=0.01,
                                          floor=0.005, c0=True, c1=True))
    monkeypatch.setitem(sys.modules, "flatout_index", fi)
    geos = {}
    r = dm.db_lap({}, "r26", geos)
    assert r == dict(H=pytest.approx(0.3), s1=0.01, floor=0.005, ok=True)
    assert geos == {"r26": {"stem": "r26"}}