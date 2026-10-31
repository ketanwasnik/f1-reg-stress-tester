"""Synthetic-recovery tests for the aero + grip fit.

The real fit runs on OpenF1 Suzuka data (user's machine); here we prove the
estimators recover KNOWN mu, q_l, q_d from data generated to satisfy the exact
relations, so the fit code is validated independently of the real telemetry.
"""

import numpy as np
import pytest

from stresstest.physics import aero
from stresstest.physics.grip import G_STD, normal_load

M = 798.0  # synthetic car mass [kg]


def _corner(mu, q_l, kappa, theta=0.0, m=M, g=G_STD):
    """A grip-limited corner sample consistent with (mu, q_l) at given kappa."""
    v2 = mu * m * g * np.cos(theta) / (m * abs(kappa) - mu * q_l)
    return aero.CornerSample(s=0.0, v=float(np.sqrt(v2)), kappa=kappa,
                             theta=theta, brake=0.0, flat=False)


# --- corner regression recovery -------------------------------------------

def test_recovers_mu_and_ql_flat_road():
    mu, q_l = 1.6, 2.5
    kappas = [0.05, 0.03, 0.02, 0.012, 0.008]  # hairpin -> fast, spread for id.
    samples = [_corner(mu, q_l, k) for k in kappas]
    fit = aero.fit_corner_grip(samples, M, n_boot=100)
    assert fit.mu == pytest.approx(mu, rel=1e-6)
    assert fit.q_l == pytest.approx(q_l, rel=1e-6)
    assert fit.r2 == pytest.approx(1.0, abs=1e-9)
    assert fit.n == 5


def test_recovers_with_grade():
    mu, q_l = 1.55, 3.0
    specs = [(0.05, 0.02), (0.03, -0.01), (0.02, 0.0), (0.012, 0.03), (0.008, -0.02)]
    samples = [_corner(mu, q_l, k, theta=t) for k, t in specs]
    fit = aero.fit_corner_grip(samples, M, n_boot=100)
    assert fit.mu == pytest.approx(mu, rel=1e-6)
    assert fit.q_l == pytest.approx(q_l, rel=1e-6)


def test_bootstrap_ci_brackets_truth_with_noise():
    mu, q_l = 1.6, 2.5
    rng = np.random.default_rng(1)
    kappas = np.r_[np.linspace(0.05, 0.008, 12)]
    samples = []
    for k in kappas:
        c = _corner(mu, q_l, k)
        v_noisy = c.v * (1.0 + rng.normal(0, 0.01))  # 1% speed noise
        samples.append(aero.CornerSample(s=0.0, v=v_noisy, kappa=k, theta=0.0,
                                         brake=0.0, flat=False))
    fit = aero.fit_corner_grip(samples, M, n_boot=800, seed=2)
    assert fit.mu_lo <= mu <= fit.mu_hi
    assert fit.q_l_lo <= q_l <= fit.q_l_hi


def test_flat_corners_excluded_from_fit():
    mu, q_l = 1.6, 2.5
    good = [_corner(mu, q_l, k) for k in (0.05, 0.03, 0.02, 0.012)]
    flat = [aero.CornerSample(s=0, v=90.0, kappa=0.004, theta=0, brake=0, flat=True)]
    fit = aero.fit_corner_grip(good + flat, M, n_boot=100)
    assert fit.n == 4  # the flat one is dropped
    assert fit.mu == pytest.approx(mu, rel=1e-6)


def test_too_few_corners_raises():
    samples = [_corner(1.6, 2.5, 0.05), _corner(1.6, 2.5, 0.03)]
    with pytest.raises(ValueError):
        aero.fit_corner_grip(samples, M)


# --- corner-sample building (v_min location + flat detection) --------------

def test_build_finds_speed_minimum_in_corner():
    s_grid = np.linspace(0, 400, 401)
    kappa_grid = np.where((s_grid >= 100) & (s_grid <= 200), 0.02, 0.0)
    theta_grid = np.zeros_like(s_grid)
    aligned_s = np.linspace(90, 210, 25)
    # parabolic speed dip, min at s=150
    aligned_v = 30.0 + 0.02 * (aligned_s - 150.0) ** 2
    aligned_brake = np.zeros_like(aligned_s)
    samples = aero.build_corner_samples([(100.0, 200.0)], s_grid, kappa_grid,
                                        theta_grid, aligned_s, aligned_v,
                                        aligned_brake, lap_length=400.0)
    assert len(samples) == 1
    assert samples[0].v == pytest.approx(30.0, abs=0.5)
    assert samples[0].s == pytest.approx(150.0, abs=6.0)
    assert samples[0].kappa == pytest.approx(0.02, abs=1e-6)
    assert not samples[0].flat
    assert samples[0].reason == "ok"


def test_build_flags_flat_corner_no_dip():
    s_grid = np.linspace(0, 400, 401)
    kappa_grid = np.full_like(s_grid, 0.004)
    theta_grid = np.zeros_like(s_grid)
    aligned_s = np.linspace(100, 200, 25)
    aligned_v = np.linspace(85.0, 86.0, 25)  # monotonic, ~flat
    aligned_brake = np.zeros_like(aligned_s)
    samples = aero.build_corner_samples([(100.0, 200.0)], s_grid, kappa_grid,
                                        theta_grid, aligned_s, aligned_v,
                                        aligned_brake, lap_length=400.0)
    assert samples[0].flat  # tiny dip + edge minimum -> excluded
    assert ("dip" in samples[0].reason) or ("edge" in samples[0].reason)


def test_widen_recovers_apex_near_segment_edge():
    # apex at s=147.5, in the last 15% of the strict span [100,150]
    s_grid = np.linspace(0, 400, 401)
    kappa_grid = np.where((s_grid >= 100) & (s_grid <= 165), 0.02, 0.0)
    theta_grid = np.zeros_like(s_grid)
    aligned_s = np.linspace(95, 175, 33)
    aligned_v = 30.0 + 0.05 * (aligned_s - 147.5) ** 2
    aligned_brake = np.zeros_like(aligned_s)
    # no widening -> edge-excluded
    strict = aero.build_corner_samples([(100.0, 150.0)], s_grid, kappa_grid,
                                       theta_grid, aligned_s, aligned_v,
                                       aligned_brake, lap_length=400.0,
                                       span_margin_frac=0.0)
    assert strict[0].flat and "edge" in strict[0].reason
    # explicit widening -> recovered (off-brake, real dip, now interior).
    # (span_margin_frac is OFF by default; this exercises the mechanism only.)
    wide = aero.build_corner_samples([(100.0, 150.0)], s_grid, kappa_grid,
                                     theta_grid, aligned_s, aligned_v,
                                     aligned_brake, lap_length=400.0,
                                     span_margin_frac=0.4)
    assert not wide[0].flat
    assert wide[0].reason == "ok"
    assert wide[0].v == pytest.approx(30.0, abs=0.6)


def test_brake_exclusion_recorded_in_reason():
    s_grid = np.linspace(0, 400, 401)
    kappa_grid = np.where((s_grid >= 100) & (s_grid <= 200), 0.02, 0.0)
    theta_grid = np.zeros_like(s_grid)
    aligned_s = np.linspace(90, 210, 25)
    aligned_v = 30.0 + 0.02 * (aligned_s - 150.0) ** 2   # clean interior dip
    aligned_brake = np.full_like(aligned_s, 100.0)       # but braking hard throughout
    samples = aero.build_corner_samples([(100.0, 200.0)], s_grid, kappa_grid,
                                        theta_grid, aligned_s, aligned_v,
                                        aligned_brake, lap_length=400.0)
    assert samples[0].flat
    assert "brake" in samples[0].reason


# --- coast-down drag recovery ---------------------------------------------

def test_fit_drag_recovers_known_qd():
    # integrate the coast ODE with known q_d, then recover it
    q_d_true, q_l, c_rr, m = 0.80, 2.5, 0.012, M
    ds = 0.5
    s = np.arange(0.0, 600.0, ds)
    v = np.empty_like(s)
    v[0] = 95.0
    for i in range(1, len(s)):
        N = normal_load(m, v[i - 1], 0.0, q_l)
        resist = q_d_true * v[i - 1] ** 2 + c_rr * N          # theta = 0
        dvds = -resist / (m * v[i - 1])
        v[i] = v[i - 1] + dvds * ds
    thr = np.zeros_like(s)
    brk = np.zeros_like(s)
    s_grid = np.array([0.0, 600.0])
    theta_grid = np.array([0.0, 0.0])
    fit = aero.fit_drag(s, v, thr, brk, s_grid, theta_grid,
                        mode_bounds=[(0.0, 600.0)], mode="straight", m=m,
                        q_l=q_l, lap_length=600.0, min_speed_kmh=100.0,
                        n_boot=200)
    assert fit.sufficient
    assert fit.q_d == pytest.approx(q_d_true, rel=0.03)


def test_fit_drag_insufficient_flagged():
    s = np.array([0.0, 1.0, 2.0, 3.0])
    v = np.array([95.0, 94.5, 94.0, 93.5])
    thr = np.zeros_like(s)
    brk = np.zeros_like(s)
    fit = aero.fit_drag(s, v, thr, brk, np.array([0.0, 3.0]), np.array([0.0, 0.0]),
                        mode_bounds=[(0.0, 3.0)], mode="straight", m=M, q_l=2.5,
                        lap_length=3.0, min_speed_kmh=100.0, min_samples=8)
    assert not fit.sufficient


def test_fit_drag_no_coast_samples():
    s = np.linspace(0, 100, 50)
    v = np.full_like(s, 90.0)
    thr = np.full_like(s, 100.0)  # full throttle everywhere -> no coasting
    brk = np.zeros_like(s)
    fit = aero.fit_drag(s, v, thr, brk, np.array([0.0, 100.0]), np.array([0.0, 0.0]),
                        mode_bounds=[(0.0, 100.0)], mode="straight", m=M, q_l=2.5,
                        lap_length=100.0)
    assert fit.n == 0
    assert not fit.sufficient
    assert np.isnan(fit.q_d)