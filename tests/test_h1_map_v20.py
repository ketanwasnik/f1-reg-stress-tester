"""h1_map_v20.py pure helpers: one window row on stand-in tables, cell checks, ranks,
cross-world window matching, the H0 input guard, the registration guard."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

import h1_map_v20 as hm  # noqa: E402
from stresstest.hazard.energy_state import table_power_jump_w  # noqa: E402

H = 6.0


def _window(n=200):
    kap = np.zeros(n)
    kap[:3], kap[-3:] = 1 / 80, 1 / 60
    return kap, np.zeros(n)


def _phys(v_hi=120.0, q_d=0.6311, mu=1.491, ice_kw=375.0):
    vg = np.linspace(5.0, v_hi, 400)
    pice = np.full_like(vg, ice_kw * 1e3)
    taper = np.clip((95.0 - vg) / 10.0, 0.0, 1.0)        # deploy -> 0 near 342 km/h
    har = np.full_like(vg, 350.0)
    phys = dict(m=772.0, mu=mu, q_l=3.905, q_d=q_d, c_rr=0.012, g=9.80665, eta_dt=0.95,
                eff_corr=0.97, v_grid=vg, pice_grid=pice, tq_har_grid=har)
    return phys, taper


def _fast(phys, taper, kap, th):
    from stresstest.hazard.energy_state import window_pass
    pk = np.full(len(kap), 350.0)
    r = window_pass(30.0, kap, th, H, mode="pinned", p_dc_pinned=pk, **phys)
    pk = 350.0 * np.interp(r.v, phys["v_grid"], taper)
    r = window_pass(30.0, kap, th, H, mode="pinned", p_dc_pinned=pk, **phys)
    return r.v, pk


def _row(phys, taper, budget=4.0):
    kap, th = _window()
    vf, pk = _fast(phys, taper, kap, th)
    dp = table_power_jump_w(phys["v_grid"], phys["pice_grid"], phys["tq_har_grid"], 0.97)
    return hm.window_row(vf, pk, kap, th, H, budget_mj=budget,
                         v_valid=float(phys["v_grid"][0]),
                         v_top=float(phys["v_grid"][-1]), dp_jump=dp, phys=phys)


def test_window_row_checks_and_bound():
    phys, taper = _phys()
    r = _row(phys, taper)
    assert r["e1"] <= hm.E1_TOL_KMH
    assert r["e2a"] and r["e6"] and r["e9"] and r["e11"] and r["e13"] and r["top_ok"]
    assert r["bound"] == pytest.approx(max(r["hsm"], r["hsp"]))
    assert r["hsm"] >= r["hm"] - 1e-9 and r["hsp"] >= r["hp"] - 1e-9
    assert 0.0 <= r["h0"] <= r["bound"] + 1e-9
    assert all(np.isfinite([r["h0"], r["bound"], r["peak_fast"]]))


def test_window_row_flags_profile_above_table_top():
    # stand-in table top below the fast car's speed: H7 must fail, not clip quietly
    phys, taper = _phys(v_hi=70.0)
    r = _row(phys, np.clip((65.0 - phys["v_grid"]) / 5.0, 0.0, 1.0))
    assert r["v_hi"] > 70.0 * 3.6 and not r["top_ok"]


def test_cell_checks_names_every_failure():
    good = dict(e1=1.0, e2a=True, e6=True, e9=True, e11=True, e13=True, top_ok=True)
    assert all(hm.cell_checks([good, good]).values())
    for k, h in (("e1", "H1"), ("e2a", "H2"), ("e6", "H3"), ("e9", "H4"),
                 ("e11", "H5"), ("e13", "H6"), ("top_ok", "H7")):
        bad = dict(good, **{k: 99.0 if k == "e1" else False})
        chk = hm.cell_checks([good, bad])
        assert not chk[h] and sum(not v for v in chk.values()) == 1


def test_pick_bound():
    a, b = object(), object()
    assert hm.pick_bound([(10.0, "S-", a, 3), (12.0, "S-+", b, 7)]) == (12.0, "S-+", 7)
    assert hm.pick_bound([(10.0, "S-", a, 3), (12.0, "S-+", None, 7)]) == (10.0, "S-", 3)
    h, nm, k = hm.pick_bound([(10.0, "S-", None, 3), (12.0, "S-+", None, 7)])
    assert np.isnan(h) and (nm, k) == ("none", 0)


def test_rank_desc():
    assert list(hm.rank_desc([10.0, 30.0, np.nan, 20.0])) == [3, 1, 4, 2]
    assert list(hm.rank_desc([np.nan, 10.0, 20.0])) == [3, 2, 1]
    assert list(hm.rank_desc([5.0, 5.0, 1.0])) == [1, 2, 3]


def test_match_windows_cyclic_and_split():
    L = 5793.0
    fast = [(882, 913), (913, 2090), (2090, 2496), (5090, 882)]
    slow = [(882, 913), (913, 2090), (2090, 2124), (2124, 2496), (5091.5, 881.0)]
    pairs = hm.match_windows(fast, slow, L)
    assert pairs == [(0, 0), (1, 1), (3, 4)]          # split W2 matched to nothing
    assert hm.match_windows([(L - 1.0, 10.0)], [(1.0, 10.0)], L) == [(0, 0)]


def test_input_problem():
    s = np.linspace(0.0, 60.0, 11)
    lap = dict(stamp_q_d=0.4798, stamp_mu=1.657, stamp_q_l=3.33)
    args = (0.4798, 1.657, 3.33, s, s)
    assert hm.input_problem(lap, "a", "a", *args) is None
    assert "frozen" in hm.input_problem(lap, "a", None, *args)
    assert "hash" in hm.input_problem(lap, "a", "b", *args)
    assert "stamp_q_d" in hm.input_problem(dict(lap, stamp_q_d=0.9347), "a", "a", *args)
    assert "no stamp_mu" in hm.input_problem(
        {k: v for k, v in lap.items() if k != "stamp_mu"}, "a", "a", *args)
    assert "mesh" in hm.input_problem(lap, "a", "a", 0.4798, 1.657, 3.33, s, s[:-1])


def test_run_refuses_until_registered(monkeypatch):
    monkeypatch.setattr(hm, "PRED", None)
    with pytest.raises(SystemExit):
        hm.require_registration()
    monkeypatch.setattr(hm, "PRED", {"registered": True})
    hm.require_registration()


def _cell(ws, bound, peak, ladder_w, good=True):
    return dict(w=np.array(ws), bound=np.array(bound, float),
                peak_fast=np.array(peak, float), ladder_w=ladder_w, checks_ok=good)


def _cells():
    ws = [5, 6, 8, 10, 14]
    cells = {}
    for c, lw in (("suzuka", 8), ("monza", 6)):
        for w in hm.WORLDS:
            for cap in hm.CAPS:
                cells[(c, w, "r26", cap)] = _cell(ws, [50, 60, 120, 130, 140], [300, 310, 330, 340, 345], lw)
                cells[(c, w, "r27", cap)] = _cell(ws, [55, 65, 130, 140, 150], [305, 320, 340, 350, 355], lw)
                cells[(c, w, "r27_a5", cap)] = _cell(ws, [55, 60, 125, 140, 150], [305, 315, 335, 350, 355], lw)
    return cells


def test_judge_predictions_all_pass():
    res = hm.judge_predictions(_cells(), hm.PRED)
    assert res and all(f is True for _, _, f in res)
    names = [n for n, _, _ in res]
    assert names.count("P1") == 12 and names.count("P5") == 12    # suzuka cells
    assert names.count("P3") == 8 and names.count("P4") == 8


def test_judge_predictions_misses_and_skips():
    cells = _cells()
    cells[("suzuka", "fast", "r26", 8.5)]["bound"][0] = 500.0     # W5 into top 3, W8 out of band
    cells[("monza", "slow", "r27", 4.0)]["bound"][1] = 10.0       # r27 < r26 on ladder W6
    cells[("suzuka", "slow", "r27", 4.0)]["checks_ok"] = False
    a5 = cells[("monza", "fast", "r27_a5", 8.5)]
    a5["peak_fast"][1] = 319.5                                     # |gap| < 1 km/h: no P4
    res = {(n, t): f for n, t, f in hm.judge_predictions(cells, hm.PRED)}
    assert res[("P1", "suzuka/fast r26 8.5 MJ")] is False
    assert res[("P3", "monza/slow 4 MJ")] is False
    assert res[("P1", "suzuka/slow r27 4 MJ")] is None
    assert res[("P3", "suzuka/slow 4 MJ")] is None
    assert ("P4", "monza/fast 8.5 MJ") not in res
    cells[("suzuka", "fast", "r26", 8.5)]["bound"][2] = 300.0
    res = {(n, t): f for n, t, f in hm.judge_predictions(cells, hm.PRED)}
    assert res[("P5", "suzuka/fast r26 8.5 MJ")] is False


def test_registered_predictions():
    assert hm.PRED["P1_TOP3_SUZUKA"] == (8, 10, 14) and hm.PRED["P3_SIGN"] == 1
    assert hm.PRED["P5_W8_BAND_KMH"] == (80.0, 250.0) and hm.PRED["P4_PEAK_RES_KMH"] == 1.0


def test_plan_constants_match_the_frozen_forecast():
    import freeze_forecast as ff
    assert tuple(hm.LADDER_WINDOW.items()) == ff.LADDER_CTX
    assert hm.CAPS == ff.CAPS and hm.SETS == ff.LADDER_SETS and hm.WORLDS == ff.WORLDS


def test_ladder_window_named_by_nominal_index():
    # Monza plan: nominal W6 = 5090 -> 882 m; it is W6 at mu x1.1 and W7 at mu x0.9
    L = 5793.0
    nominal = {5: (3890, 5090), 6: (5090, 882)}
    fast = [(882, 913), (913, 2090), (2090, 2496), (2496, 2813), (2813, 3890),
            (3890, 5090), (5090, 882)]
    slow = fast[:2] + [(2090, 2124), (2124, 2496)] + fast[3:]
    assert hm.ladder_in_worlds(nominal, {"fast": fast, "slow": slow}, 6, L) == \
        {"fast": 6, "slow": 7}
    assert hm.ladder_in_worlds(nominal, {"slow": slow[:-1]}, 6, L) == {"slow": None}


def test_judge_p4_sign_mismatch_is_a_miss():
    cells = _cells()
    a5 = cells[("suzuka", "fast", "r27_a5", 4.0)]
    a5["bound"][2] = 200.0          # a5 above r27 while its W8 peak is 5 km/h lower
    res = {(n, t): f for n, t, f in hm.judge_predictions(cells, hm.PRED)}
    assert res[("P4", "suzuka/fast 4 MJ")] is False


def test_censored_and_names_like():
    assert list(hm.censored(dict(rej_m=np.array([0, 5, 0, 1])))) == [False, True, False, True]
    L = 5793.0
    fast = [(0, 882, 913), (1, 913, 2090), (2, 2090, 2496), (3, 2496, 2813),
            (4, 2813, 3890), (5, 3890, 5090), (6, 5090, 882)]
    slow = [(0, 882, 913), (1, 913, 2090), (2, 2090, 2124), (3, 2124, 2496),
            (4, 2496, 2813), (5, 2813, 3890), (6, 3890, 5090), (7, 5090, 882)]
    assert hm.names_like(fast, slow, L) == ["W0", "W1", "W2a", "W2b", "W3", "W4",
                                            "W5", "W6"]
    assert hm.names_like(fast, fast, L) == [f"W{k}" for k in range(7)]