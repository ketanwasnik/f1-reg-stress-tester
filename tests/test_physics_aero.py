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

# --- build_apex_samples (decision 23a: the solver's curvature definition) -----------
def _apex_world(mu=1.7, q_l=5.0, offset=30.0, L=3000.0, m=M):
    """Two corners on a 3 km lap: a slow hairpin-like and a fast one. The measured
    speed minimum sits `offset` m after each curvature peak (as on a real lap), and
    equals the grip-limited speed AT THE PEAK curvature, so a fit on the peak
    recovers (mu, q_l) exactly; kappa at the minimum is lower than the peak."""
    s_grid = np.arange(0.0, L, 16.0)
    kap = np.zeros_like(s_grid)
    peaks = [(800.0, 0.040), (2000.0, -0.012)]      # a left- and a right-hander
    for sp, kp in peaks:
        kap += kp * np.exp(-0.5 * ((s_grid - sp) / 40.0) ** 2)
    th = np.zeros_like(s_grid)
    sa = np.arange(0.0, L, 5.0)
    va = np.full_like(sa, 120.0)                 # above both corners' v_c (111, 34 m/s)
    ta = np.full_like(sa, 100.0)
    ba = np.zeros_like(sa)
    for sp, _ in peaks:
        kg = np.abs(kap[np.argmin(np.abs(s_grid - sp))])
        k_node = float(np.max(np.abs(kap[np.abs(s_grid - sp) <= 100.0])))
        assert k_node == kg
        vc = np.sqrt(mu * G_STD * m / (m * k_node - mu * q_l))
        nb = np.abs(sa - (sp + offset)) <= 60.0
        va[nb] = vc + 0.02 * (sa[nb] - (sp + offset)) ** 2 / 60.0   # min at sp+offset
        ta[nb] = 40.0
    bounds = [(sp - 150.0, sp + 150.0) for sp, _ in peaks]
    return dict(bounds=bounds, s_grid=s_grid, kap=kap, th=th, sa=sa, va=va, ta=ta,
                ba=ba, L=L, peaks=peaks)


def _apex(w, **kw):
    return aero.build_apex_samples(w["bounds"], w["s_grid"], w["kap"], w["th"], w["sa"],
                                   w["va"], w["ta"], w["ba"], w["L"], gap_tol=25.0, **kw)


def test_apex_samples_take_the_grid_peak_not_the_minimum():
    w = _apex_world()
    smp = _apex(w)
    for c, (sp, _) in zip(smp, w["peaks"]):
        nodes = np.abs(w["s_grid"] - sp) <= 150.0
        assert c.reason == "ok"
        assert abs(c.kappa) == pytest.approx(np.max(np.abs(w["kap"][nodes])), abs=0)
        assert c.s == pytest.approx(w["s_grid"][nodes][np.argmax(np.abs(w["kap"][nodes]))])


def test_apex_fit_recovers_mu_and_ql_where_the_minimum_is_off_peak():
    # the key consistency property: minimum 30 m past the peak, fit still exact
    w = _apex_world(mu=1.7, q_l=5.0, offset=30.0)
    smp = _apex(w)
    smp = smp + [aero.CornerSample(s=c.s, v=c.v, kappa=c.kappa, theta=0.0, brake=0.0,
                                   flat=False) for c in smp]   # 4 rows for a residual
    fit = aero.fit_corner_grip(smp, M, n_boot=20)
    assert fit.mu == pytest.approx(1.7, rel=1e-3)
    assert fit.q_l == pytest.approx(5.0, rel=1e-3)


def test_apex_flat_when_throttle_full_and_no_brake():
    w = _apex_world()
    nb = np.abs(w["sa"] - 2030.0) <= 60.0
    w["ta"][nb] = 100.0                       # flat out through the fast corner
    smp = _apex(w)
    assert smp[0].reason == "ok"
    assert smp[1].reason == "flat" and smp[1].flat


def test_apex_braking_at_the_minimum_is_excluded_not_flat():
    w = _apex_world()
    nb = np.abs(w["sa"] - 2030.0) <= 60.0
    w["ta"][nb] = 100.0
    w["ba"][nb] = 100.0                       # full brake: not pure-lateral
    c = _apex(w)[1]
    assert c.reason == "brake" and c.flat


def test_apex_light_trail_brake_is_kept():
    w = _apex_world()
    nb = np.abs(w["sa"] - 2030.0) <= 60.0
    w["ba"][nb] = 30.0                        # below max_brake: kept
    assert _apex(w)[1].reason == "ok"


def test_apex_unmeasured_on_a_sample_gap():
    w = _apex_world()
    keep = ~((w["sa"] > 790.0) & (w["sa"] < 830.0))     # 40 m hole at the apex
    w["sa"], w["va"], w["ta"], w["ba"] = (w[k][keep] for k in ("sa", "va", "ta", "ba"))
    smp = _apex(w)
    assert smp[0].reason == "unmeasured" and smp[0].flat
    assert smp[1].reason == "ok"


def test_apex_corner_wrapping_s0():
    w = _apex_world()
    L = w["L"]
    sh = 2192.0                    # hairpin peak -> s = 2992; its minimum (+30 m) wraps to 22
    w["s_grid"] = (w["s_grid"] + sh) % L
    o = np.argsort(w["s_grid"])
    w["s_grid"], w["kap"], w["th"] = w["s_grid"][o], w["kap"][o], w["th"][o]
    w["sa"] = (w["sa"] + sh) % L
    o = np.argsort(w["sa"])
    w["sa"], w["va"], w["ta"], w["ba"] = (w[k][o] for k in ("sa", "va", "ta", "ba"))
    w["bounds"] = [((800.0 + sh - 150.0) % L, (800.0 + sh + 150.0) % L)]   # wraps
    c = _apex(w)[0]
    assert c.reason == "ok"
    assert c.s == pytest.approx((800.0 + sh) % L)
    k0 = np.abs(w["s_grid"] - c.s) < 1e-9
    vc = np.sqrt(1.7 * G_STD * M / (M * 0.040 - 1.7 * 5.0))
    assert c.v == pytest.approx(vc, rel=1e-6)              # minimum found across s = 0
    assert k0.any()
    assert abs(c.kappa) == pytest.approx(0.040, rel=1e-6)


def test_apex_one_sample_per_corner_even_without_a_grid_node():
    # a corner span shorter than the grid spacing must still yield a sample (callers
    # zip samples with bounds); run 1 of grip_fit_peak misaligned and crashed on it
    w = _apex_world()
    w["bounds"] = [w["bounds"][0], (1400.0, 1405.0), w["bounds"][1]]   # no node in 1400-1405
    smp = _apex(w)
    assert len(smp) == len(w["bounds"])
    assert smp[1].reason == "no-node" and smp[1].flat
    assert smp[0].reason == "ok" and smp[2].reason == "ok"