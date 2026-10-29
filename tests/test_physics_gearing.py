"""Gear-ratio fit tests under slip/braking contamination (no network)."""
import numpy as np

from stresstest.physics.gearing import ROLLING_RADIUS_M, fit_gear_ratios

TRUE_G = [15.0, 11.5, 9.4, 7.9, 6.8, 6.0, 5.2, 4.6]


def _synthetic(seed=2, slip=0.35, braking=0.25):
    rng = np.random.default_rng(seed)
    factor = np.pi * ROLLING_RADIUS_M / 30.0
    sp, rp, ge, br = [], [], [], []
    for gi, G in enumerate(TRUE_G, start=1):
        k = G / factor
        vg = np.linspace(60, 60 + gi * 25, 400)
        N = k * (vg / 3.6)
        bad = rng.random(len(vg)) < slip
        N[bad] *= 1 + rng.uniform(-0.30, 0.30, bad.sum())
        brake = np.where(rng.random(len(vg)) < braking, 100.0, 0.0)
        N[brake > 0] *= rng.uniform(0.7, 0.95, (brake > 0).sum())
        sp += vg.tolist()
        rp += (N + rng.normal(0, 40, len(vg))).tolist()
        ge += [gi] * len(vg)
        br += brake.tolist()
    return sp, rp, ge, br


def test_recovers_ratios_under_slip():
    sp, rp, ge, br = _synthetic()
    fits = fit_gear_ratios(sp, rp, ge, brake=br)
    assert len(fits) == 8
    for f in fits:
        assert abs(f.ratio - TRUE_G[f.gear - 1]) < 0.1


def test_slopes_strictly_decrease():
    sp, rp, ge, br = _synthetic()
    ks = [f.k for f in fit_gear_ratios(sp, rp, ge, brake=br)]
    assert ks == sorted(ks, reverse=True)


def test_braking_filter_excludes_points():
    sp, rp, ge, br = _synthetic()
    with_b = sum(f.n_used for f in fit_gear_ratios(sp, rp, ge, brake=br))
    without = sum(f.n_used for f in fit_gear_ratios(sp, rp, ge, brake=None))
    assert with_b < without


def test_clean_fraction_in_range():
    sp, rp, ge, br = _synthetic()
    for f in fit_gear_ratios(sp, rp, ge, brake=br):
        assert 0.0 <= f.clean_frac <= 1.0


def test_ci_brackets_estimate():
    sp, rp, ge, br = _synthetic()
    for f in fit_gear_ratios(sp, rp, ge, brake=br):
        assert f.k_lo <= f.k <= f.k_hi
        assert f.ratio_lo <= f.ratio <= f.ratio_hi


def test_shift_transients_excluded():
    rng = np.random.default_rng(0)
    factor = np.pi * ROLLING_RADIUS_M / 30.0
    k = 7.9 / factor
    v = np.linspace(80, 200, 300)
    N = k * (v / 3.6) + rng.normal(0, 30, len(v))
    gear = np.full(len(v), 4)
    gear[::20] = 3   # sprinkle shift-adjacent labels
    g4 = next(f for f in fit_gear_ratios(v, N, gear) if f.gear == 4)
    assert abs(g4.ratio - 7.9) < 0.1