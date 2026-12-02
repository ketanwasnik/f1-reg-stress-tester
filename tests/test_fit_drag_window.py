"""Decision 33 (c): drag fit on the full-deploy window (scripts/fit_drag_window.py).

Pins:
1. The window edge is read from the rulebook: 290 km/h under R26, where C5.2.8 i
   (clipped) leaves the C5.2.7 cap; below it both quali readings give 350 kW, so the
   fit does not depend on A2.
2. Window mask and run splitting: consecutive samples, each run cut at its peak,
   short runs dropped.
3. The pooled work-energy fit (one intercept per run) recovers a known q_d on
   synthetic runs: exactly on dense noise-free samples, within 2 sigma on
   OpenF1-like samples (0.27 s, integer km/h, +-0.6 km/h).
4. A deploy cut inside the window (the premise broken) is flagged by C3.
5. Trap bracket and implied deploy share are consistent: a synthetic trap at a known
   share returns it.
6. The fit refuses to run before N_FIT_MIN / C3_FLOOR are registered.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

import fit_drag_window as fw                                  # noqa: E402
from stresstest.physics import powertrain as pt              # noqa: E402
from stresstest.physics.eom import C_RR_DEFAULT              # noqa: E402
from stresstest.physics.grip import G_STD, normal_load       # noqa: E402
from stresstest.rulebook.loader import load_rulebook         # noqa: E402

M = 772.0
ICE_W = 400e3


def _full(v):
    return float(pt.drive_force(v, ICE_W, 350.0))


def _th0(x):
    return np.zeros_like(np.asarray(x, float))


def test_knee_from_rulebook():
    assert fw.knee_kmh(load_rulebook("r26")) == pytest.approx(290.0)


def test_both_readings_at_cap_below_knee_only():
    rb = load_rulebook("r26")
    modes, cap = rb.values["C5.2.8"].value, rb.values["C5.2.7"].value
    for v in (250.0, 270.0, 290.0):
        a = pt.mguk_deploy_dc(v, modes["overtake_inactive"], cap)
        b = pt.mguk_deploy_dc(v, modes["overtake_active"], cap)
        assert float(a) == float(b) == pytest.approx(350.0)
    assert float(pt.mguk_deploy_dc(300.0, modes["overtake_inactive"], cap)) < 350.0
    assert float(pt.mguk_deploy_dc(300.0, modes["overtake_active"], cap)) == 350.0


def test_window_mask():
    v = np.array([240, 250, 270, 290, 291, 270]) / 3.6
    ones = np.ones(6)
    mk = fw.window_mask(v, 100 * ones, 0 * ones, 0 * ones, np.zeros(6, bool),
                        np.ones(6, bool), 250 / 3.6, 290 / 3.6)
    assert mk.tolist() == [False, True, True, True, False, True]
    bad = np.array([0, 0, 1, 0, 0, 0], bool)
    mk = fw.window_mask(v, 100 * ones, 0 * ones, 0 * ones, bad, np.ones(6, bool),
                        250 / 3.6, 290 / 3.6)
    assert mk.tolist() == [False, True, False, True, False, True]
    thr = np.array([100, 100, 90, 100, 100, 100])
    assert not fw.window_mask(v, thr, 0 * ones, 0 * ones, np.zeros(6, bool),
                              np.ones(6, bool), 250 / 3.6, 290 / 3.6)[2]


def test_split_runs_cut_at_peak_and_drop_short():
    mask = np.array([1, 1, 1, 1, 1, 0, 1, 1, 0, 1, 1, 1], bool)
    v = np.array([70, 72, 74, 73, 72, 0, 70, 71, 0, 70, 71, 72], float)
    kept, dropped = fw.split_runs(mask, v, n_min=3)
    assert [r.tolist() for r in kept] == [[0, 1, 2], [9, 10, 11]]
    assert [r.tolist() for r in dropped] == [[6, 7]]


def test_pooled_ols_exact_on_dense_clean_runs():
    rng = np.random.default_rng(0)
    raw = []
    for v0 in (250.0, 255.0, 262.0):
        t, s, _ = fw.synth_run(0.62, v0 / 3.6, 40, 0.05, 0.0, _full, M, 0.0, rng)
        # exact (unrounded) speeds: re-integrate on the same grid
        tg = np.arange(0.0, t[-1] + 1e-3, 1e-3)
        vg, sg = np.empty_like(tg), np.empty_like(tg)
        vg[0], sg[0] = v0 / 3.6, 0.0
        for i in range(len(tg) - 1):
            a = (_full(vg[i]) - 0.62 * vg[i] ** 2
                 - C_RR_DEFAULT * float(normal_load(M, vg[i], 0.0, fw.QL_DRAG))) / M
            vg[i + 1], sg[i + 1] = vg[i] + 1e-3 * a, sg[i] + 1e-3 * vg[i]
        raw.append((t, np.interp(t, tg, sg), np.interp(t, tg, vg)))
    f = fw.fit_runs(raw, M, fw.QL_DRAG, _full, _th0)
    assert f["q"] == pytest.approx(0.62, rel=2e-3)
    assert f["K"] == 3 and len(f["res"]) == 3


@pytest.mark.parametrize("q_true", [0.36, 0.73])
def test_pooled_ols_within_two_sigma_on_openf1_like_runs(q_true):
    hits = 0
    for seed in range(6):
        rng = np.random.default_rng(seed)
        raw = [fw.synth_run(q_true, v0 / 3.6, n, 0.27, 0.09 * (seed % 3), _full, M,
                            0.6, rng) for v0, n in ((250, 6), (252, 5), (255, 6))]
        f = fw.fit_runs(raw, M, fw.QL_DRAG, _full, _th0)
        hits += abs(f["q"] - q_true) <= 2.0 * f["sig"]
    assert hits >= 5                         # 2 sigma covers ~95 %


def test_deploy_cut_inside_window_flagged_by_c3():
    def cut(v):                              # premise broken: 150 kW above 270 km/h
        return float(pt.drive_force(v, ICE_W, 350.0 if v < 75.0 else 150.0))
    for seed in range(3):
        rng = np.random.default_rng(seed)
        raw = [fw.synth_run(0.73, 250 / 3.6, n, 0.27, 0.09 * seed, cut, M, 0.6, rng)
               for n in (6, 5, 6)]
        f = fw.fit_runs(raw, M, fw.QL_DRAG, _full, _th0)   # fitted as if full deploy
        dq, bound, _ = fw.halves(f["runs"], M, 0.0)
        assert abs(dq) > bound


def test_trap_bracket_and_implied_share_round_trip():
    v_t, th, q_l = 320 / 3.6, 0.0, fw.QL_DRAG

    def f_k(v):
        return float(pt.drive_force(v, 0.0, 200.0))       # legal 200 kW at v*

    def f_full(v):
        return float(pt.drive_force(v, ICE_W, 200.0))

    q_lo, q_hi = fw.trap_bracket(f_full, f_k, M, v_t, th, q_l)
    assert q_lo < q_hi
    share = 0.4                              # car at 40 % of legal deploy at the trap
    f_drive = f_full(v_t) - (1 - share) * f_k(v_t)
    q_true = (f_drive - C_RR_DEFAULT * float(normal_load(M, v_t, th, q_l))
              - M * G_STD * np.sin(th)) / v_t ** 2
    r, se = fw.implied_share(q_true, 0.01, f_full, f_k, M, v_t, th, q_l)
    assert r == pytest.approx(share, abs=1e-9)
    assert se > 0
    assert fw.implied_share(q_lo, 0.0, f_full, f_k, M, v_t, th, q_l)[0] == pytest.approx(0.0, abs=1e-9)
    assert fw.implied_share(q_hi, 0.0, f_full, f_k, M, v_t, th, q_l)[0] == pytest.approx(1.0, abs=1e-9)
    assert fw.c4_ok(q_true, 0.0, q_lo, q_hi, v_t)[0]
    assert not fw.c4_ok(q_hi * 1.2, 0.0, q_lo, q_hi, v_t)[0]


def test_registered_values():
    assert fw.N_FIT_MIN == 8
    assert fw.C3_FLOOR == pytest.approx(0.102)


def test_design_sweep_layout_and_columns():
    rows = fw.design_sweep([(256, 288, 7), (263, 288, 15)], q_true=(0.40,),
                           ice_kw=(400.0,), phases=1)
    (q, ice, ph, q_hat, bias, dq, err, z), = rows
    assert q == 0.40 and abs(bias) < 0.15 and dq >= 0 and err >= 0 and z >= 0


def test_fit_refuses_before_registration(monkeypatch):
    monkeypatch.setattr(fw, "N_FIT_MIN", None)
    with pytest.raises(SystemExit, match="not registered"):
        fw.fit(["suzuka"])