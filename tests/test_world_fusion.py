"""Multi-lap geometry fusion (world/fusion.py) against an analytic closed track.

Truth: polar curve r(t) = R0 + a cos(3t) + b sin(5t), whose signed curvature is
kappa = (r^2 + 2 r'^2 - r r'') / (r^2 + r'^2)^(3/2)  (CCW traversal), sampled densely
for arc length. Laps: points at ~16 m spacing with a random phase per lap (unsynced
4 Hz sampling) and isotropic position noise.
"""
import numpy as np
import pytest

from stresstest.world.fusion import dense_reference, fuse_traces, project_onto
from stresstest.world.geometry import TrackGeometry, arc_length

R0, A, B = 800.0, 160.0, 60.0


def _truth(n=200_000):
    t = np.linspace(0.0, 2 * np.pi, n, endpoint=False)
    r = R0 + A * np.cos(3 * t) + B * np.sin(5 * t)
    r1 = -3 * A * np.sin(3 * t) + 5 * B * np.cos(5 * t)
    r2 = -9 * A * np.cos(3 * t) - 25 * B * np.sin(5 * t)
    x, y = r * np.cos(t), r * np.sin(t)
    k = (r * r + 2 * r1 * r1 - r * r2) / (r * r + r1 * r1) ** 1.5
    xc, yc = np.r_[x, x[0]], np.r_[y, y[0]]
    s = arc_length(xc, yc)
    geo = TrackGeometry(s=s, kappa=np.r_[k, k[0]], x=xc, y=yc, u=s / s[-1])
    return geo


TRUTH = _truth()
L = float(TRUTH.s[-1])


def _lap(rng, sigma, spacing=16.0, offset=0.0):
    s0 = rng.uniform(0.0, spacing)
    s = np.arange(s0, L, spacing)
    x = np.interp(s, TRUTH.s, TRUTH.x)
    y = np.interp(s, TRUTH.s, TRUTH.y)
    if offset:
        tx, ty = np.gradient(x), np.gradient(y)
        nrm = np.hypot(tx, ty)
        x, y = x - offset * ty / nrm, y + offset * tx / nrm       # + left of travel
    return x + rng.normal(0, sigma, s.size), y + rng.normal(0, sigma, s.size)


REF_TRUTH = dense_reference(TRUTH)


def _kappa_err(fg, trim=0.02):
    """RMS and max |kappa_fused - kappa_true|, each fused point compared with the
    truth at its PROJECTED arc length (a scaled-s comparison turns any along-track
    offset into spurious error x dkappa/ds); ends trimmed."""
    s, _ = project_onto(fg.geo.x, fg.geo.y, REF_TRUTH)
    kt = np.interp(s, TRUTH.s, TRUTH.kappa)
    m = (s > trim * L) & (s < (1 - trim) * L)
    d = fg.geo.kappa[m] - kt[m]
    return float(np.sqrt(np.mean(d * d))), float(np.max(np.abs(d)))


def test_projection_on_a_circle():
    R = 300.0
    th = np.linspace(0, 2 * np.pi, 20_000, endpoint=False)
    x, y = R * np.cos(th), R * np.sin(th)
    xc, yc = np.r_[x, x[0]], np.r_[y, y[0]]
    s = arc_length(xc, yc)
    ref = dense_reference(TrackGeometry(s=s, kappa=np.full(s.size, 1 / R), x=xc, y=yc,
                                        u=s / s[-1]))
    ang = np.array([0.3, 1.7, 4.0])
    off = np.array([2.0, -1.5, 0.7])                 # + = outward = RIGHT of CCW travel
    sp, e = project_onto((R + off) * np.cos(ang), (R + off) * np.sin(ang), ref)
    assert sp == pytest.approx(R * ang, abs=0.6)     # within the dense spacing
    assert e == pytest.approx(-off, abs=0.02)


def test_sigma_estimated_from_lateral_scatter():
    rng = np.random.default_rng(0)
    fg = fuse_traces([_lap(rng, 0.8) for _ in range(10)], TRUTH)
    assert fg.sigma_lat == pytest.approx(0.8, rel=0.15)
    assert fg.n_laps == 10


def _draws(n_laps, n_draws=8, sigma=0.8):
    """kappa on a common s grid for independent draws of n_laps laps each."""
    sg = np.linspace(0.05 * L, 0.95 * L, 600)
    ks = []
    for d in range(n_draws):
        rng = np.random.default_rng(100 + d)
        fg = fuse_traces([_lap(rng, sigma) for _ in range(n_laps)], TRUTH)
        s, _ = project_onto(fg.geo.x, fg.geo.y, REF_TRUTH)
        o = np.argsort(s)
        ks.append(np.interp(sg, s[o], fg.geo.kappa[o]))
    return sg, np.array(ks)


def test_pooling_laps_reduces_curvature_noise_not_just_error():
    # NOISE = spread of kappa across independent lap draws (what pooling should cut);
    # BIAS = mean draw vs truth (set by the smoothing, not by N). Measured on this
    # track: noise 1.56e-4 -> 7.6e-5 (x0.48) from 1 to 16 laps, bias ~1.1e-4 (~1.5 %
    # of the peak); the ideal 1/sqrt(16) = 0.25 is not reached because the
    # discrepancy rule lets the spline follow finer detail as points accumulate.
    sg, k1 = _draws(1)
    _, k16 = _draws(16)
    kt = np.interp(sg, TRUTH.s, TRUTH.kappa)
    noise1 = np.sqrt(np.mean(k1.var(axis=0)))
    noise16 = np.sqrt(np.mean(k16.var(axis=0)))
    bias16 = np.sqrt(np.mean((k16.mean(axis=0) - kt) ** 2))
    peak = np.max(np.abs(kt))
    assert noise16 <= 0.6 * noise1
    assert bias16 <= 0.03 * peak
    sd1 = np.std([np.max(np.abs(k)) for k in k1])
    sd16 = np.std([np.max(np.abs(k)) for k in k16])
    assert sd16 <= 0.6 * sd1                         # the peak is what sets v_c


def test_periodic_closure_has_no_kink():
    rng = np.random.default_rng(2)
    fg = fuse_traces([_lap(rng, 0.8) for _ in range(8)], TRUTH)
    k = fg.geo.kappa
    span = np.max(np.abs(TRUTH.kappa))
    assert abs(k[0] - k[-1]) <= 0.02 * span
    assert np.hypot(fg.geo.x[0] - fg.geo.x[-1], fg.geo.y[0] - fg.geo.y[-1]) < 1e-6


def test_two_offset_lines_fuse_to_their_mean():
    # worst case for the difference estimator: two tight clusters of lines +-1 m apart.
    # Measured: sigma 1.23 (true scatter about the mean line 1.02) -> conservative
    # over-smoothing; the fused line still runs a median 0.21 m from the mean line,
    # against 1.0 m for either driven line
    rng = np.random.default_rng(3)
    laps = [_lap(rng, 0.2, offset=+1.0) for _ in range(4)] + \
           [_lap(rng, 0.2, offset=-1.0) for _ in range(4)]
    fg = fuse_traces(laps, TRUTH)
    _, e = project_onto(fg.geo.x, fg.geo.y, REF_TRUTH)
    assert float(np.median(np.abs(e))) <= 0.3        # the mean line, not either line
    assert 1.0 <= fg.sigma_lat <= 1.3                 # over-reads, never under-reads


def test_realistic_pool_of_own_lines():
    # 20 laps, each on its own line (offset N(0, 0.7 m)) with 0.4 m noise -- the
    # Suzuka-like case. Measured: sigma 0.94 vs true 0.87 (+8 %, the N/(N-1) line
    # term and clustering), fused line within 0.54 m of the mean line at P90
    rng = np.random.default_rng(9)
    offs = rng.normal(0.0, 0.7, 20)
    laps = [_lap(rng, 0.4, offset=o) for o in offs]
    fg = fuse_traces(laps, TRUTH)
    true_sigma = np.sqrt(np.var(offs) + 0.4 ** 2)
    assert true_sigma <= fg.sigma_lat <= 1.15 * true_sigma
    _, e = project_onto(fg.geo.x, fg.geo.y, REF_TRUTH)
    assert float(np.percentile(np.abs(e - offs.mean()), 90)) <= 0.75


def test_needs_a_trace():
    with pytest.raises(ValueError):
        fuse_traces([], TRUTH)


def test_closure_when_the_first_points_are_far_from_s0():
    # splprep per=1 takes the period as u_last - u_first: with a 200 m gap at the start
    # (u_0 ~ 3.6 %) a period of 1 - u_0 would kink the curve at the lap start
    rng = np.random.default_rng(4)
    laps = []
    for _ in range(8):
        x, y = _lap(rng, 0.5)
        s, _ = project_onto(x, y, REF_TRUTH)
        keep = s > 200.0
        laps.append((x[keep], y[keep]))
    fg = fuse_traces(laps, TRUTH)
    assert np.hypot(fg.geo.x[0] - fg.geo.x[-1], fg.geo.y[0] - fg.geo.y[-1]) < 1e-6
    k = fg.geo.kappa
    assert abs(k[0] - k[-1]) <= 0.02 * float(np.max(np.abs(TRUTH.kappa)))
    s, _ = project_onto(fg.geo.x, fg.geo.y, REF_TRUTH)
    assert fg.geo.s[-1] == pytest.approx(L, rel=2e-3)          # one full lap, no more


def test_sigma_does_not_inherit_the_reference_line():
    # a reference whose line weaves +-1.5 m about the drivers' (a single lap's line
    # does): a residual about the reference would read that weave as scatter; the
    # difference estimator sees only the 0.3 m noise
    rng = np.random.default_rng(5)
    x, y = TRUTH.x, TRUTH.y
    tx, ty = np.gradient(x), np.gradient(y)
    nrm = np.hypot(tx, ty)
    d = 1.5 * np.sin(2 * np.pi * 7 * TRUTH.s / L)
    off = TrackGeometry(s=TRUTH.s, kappa=TRUTH.kappa, x=x - d * ty / nrm,
                        y=y + d * tx / nrm, u=TRUTH.u)
    fg = fuse_traces([_lap(rng, 0.3) for _ in range(8)], off)
    assert fg.sigma_lat == pytest.approx(0.3, rel=0.3)


def test_open_reference_is_closed_before_projection():
    # a single lap's spline stops one sample gap short of its start: fusing against
    # such an OPEN reference must still give one closed lap of the right length
    rng = np.random.default_rng(6)
    cut = TRUTH.s <= L - 15.0
    open_ref = TrackGeometry(s=TRUTH.s[cut], kappa=TRUTH.kappa[cut], x=TRUTH.x[cut],
                             y=TRUTH.y[cut], u=TRUTH.u[cut])
    fg = fuse_traces([_lap(rng, 0.6) for _ in range(12)], open_ref)
    assert fg.geo.s[-1] == pytest.approx(L, rel=2e-3)
    assert dense_reference(open_ref)[5] == pytest.approx(L, rel=1e-4)