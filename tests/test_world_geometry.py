"""Analytic verification of the geometry kernel (no FastF1 dependency).

Circle of radius R -> |kappa| = 1/R exactly; straight line -> kappa = 0;
cumulative chord length -> 2*pi*R / line length. Sign follows traverse
direction (CCW +, CW -).
"""
import numpy as np
import pytest

from stresstest.world.geometry import (
    arc_length,
    curvature_fd,
    curvature_spline,
    elevation_grade,
    repeat_mask,
    smooth_xy,
    track_geometry,
)

def _circle(R, n, ccw=True, closed=False):
    end = 2 * np.pi
    theta = np.linspace(0.0, end, n, endpoint=closed)
    if not ccw:
        theta = -theta
    return R * np.cos(theta), R * np.sin(theta)


# --- arc length ------------------------------------------------------------

def test_arc_length_starts_at_zero():
    x, y = _circle(50.0, 2000)
    s = arc_length(x, y)
    assert s[0] == 0.0
    assert np.all(np.diff(s) >= 0.0)  # monotone non-decreasing


def test_arc_length_circle_circumference():
    R, n = 50.0, 20000
    x, y = _circle(R, n, closed=True)
    s = arc_length(x, y)
    assert s[-1] == pytest.approx(2 * np.pi * R, rel=1e-4)


def test_arc_length_straight_line():
    x = np.linspace(0.0, 1000.0, 500)
    y = np.zeros_like(x)
    s = arc_length(x, y)
    assert s[-1] == pytest.approx(1000.0, rel=1e-12)


# --- finite-difference curvature ------------------------------------------

def test_curvature_fd_circle_magnitude():
    R, n = 80.0, 4000
    x, y = _circle(R, n)
    k = curvature_fd(x, y)
    interior = k[5:-5]  # drop one-sided-difference endpoints
    assert np.allclose(interior, 1.0 / R, rtol=1e-3)


def test_curvature_fd_sign_ccw_positive():
    x, y = _circle(60.0, 4000, ccw=True)
    k = curvature_fd(x, y)[5:-5]
    assert np.median(k) > 0.0


def test_curvature_fd_sign_cw_negative():
    x, y = _circle(60.0, 4000, ccw=False)
    k = curvature_fd(x, y)[5:-5]
    assert np.median(k) < 0.0


def test_curvature_fd_straight_line_is_zero():
    x = np.linspace(0.0, 1000.0, 500)
    y = np.zeros_like(x)
    k = curvature_fd(x, y)
    assert np.allclose(k, 0.0, atol=1e-9)


def test_curvature_radius_scales_inverse():
    # Doubling R halves kappa.
    k1 = np.median(curvature_fd(*_circle(40.0, 4000))[5:-5])
    k2 = np.median(curvature_fd(*_circle(80.0, 4000))[5:-5])
    assert k1 / k2 == pytest.approx(2.0, rel=2e-3)


# --- spline pipeline -------------------------------------------------------

def test_track_geometry_circle_curvature_and_length():
    R, n = 70.0, 3000
    x, y = _circle(R, n)
    geo = track_geometry(x, y, smooth=0.0, n_eval=n)
    interior = geo.kappa[5:-5]
    assert np.allclose(interior, 1.0 / R, rtol=5e-3)
    assert geo.s[-1] == pytest.approx(2 * np.pi * R, rel=5e-3)


def test_track_geometry_output_shapes():
    x, y = _circle(50.0, 1500)
    geo = track_geometry(x, y, smooth=0.0, n_eval=1200)
    assert geo.kappa.shape == (1200,)
    assert geo.x.shape == (1200,)
    assert geo.s.shape == (1200,)
    assert geo.u[0] == 0.0 and geo.u[-1] == 1.0


@pytest.mark.parametrize("sigma", [0.05, 0.1, 0.5])
def test_smoothing_rejects_added_noise(sigma):
    # Correctly scaled smoothing recovers 1/R from a noisy circle; raw finite
    # differences of the noise do not. splprep's smoothing condition is
    # sum(residual^2) <= s, so s must scale as m*(sx^2 + sy^2) = 2*n*sigma^2
    # (Reinsch 1967; de Boor, A Practical Guide to Splines 1978).
    rng = np.random.default_rng(0)
    R, n = 70.0, 3000
    x, y = _circle(R, n)
    xn = x + rng.normal(0.0, sigma, n)
    yn = y + rng.normal(0.0, sigma, n)
    k_raw = np.abs(curvature_fd(xn, yn)[5:-5])
    _, _, u_eval, tck = smooth_xy(xn, yn, smooth=2 * n * sigma ** 2)
    k_sm = np.abs(curvature_spline(u_eval, tck)[5:-5])
    assert np.median(k_sm) == pytest.approx(1.0 / R, rel=0.1)  # within 10% of truth
    assert np.median(k_sm) < 0.1 * np.median(k_raw)            # and far below raw

    # --- elevation grade -------------------------------------------------------

def test_grade_constant_incline():
    s = np.linspace(0, 1000, 500)
    _, grade, theta = elevation_grade(s, 0.05 * s, smooth=0.0)
    assert np.allclose(grade[5:-5], 0.05, atol=1e-4)
    assert np.allclose(theta[5:-5], np.arctan(0.05), atol=1e-4)


def test_grade_flat():
    s = np.linspace(0, 1000, 500)
    _, grade, _ = elevation_grade(s, np.full_like(s, 37.0), smooth=0.0)
    assert np.allclose(grade, 0.0, atol=1e-6)


def test_grade_sinusoid_derivative():
    L, A = 1000.0, 20.0
    s = np.linspace(0, L, 2000)
    z = A * np.sin(2 * np.pi * s / L)
    _, grade, _ = elevation_grade(s, z, smooth=0.0)
    expected = A * (2 * np.pi / L) * np.cos(2 * np.pi * s / L)
    assert np.allclose(grade[10:-10], expected[10:-10], atol=5e-4)


def test_grade_sign():
    s = np.linspace(0, 100, 200)
    up = elevation_grade(s, 0.08 * s, smooth=0.0)[1]
    down = elevation_grade(s, -0.08 * s, smooth=0.0)[1]
    assert np.median(up) > 0 and np.median(down) < 0


def test_grade_gravity_component_5pct():
    s = np.linspace(0, 100, 200)
    _, _, theta = elevation_grade(s, 0.05 * s, smooth=0.0)
    a_grav = 9.81 * np.sin(theta)
    assert np.allclose(a_grav[5:-5], 0.49, atol=0.02)  # ~0.49 m/s2 at 5%


def test_grade_smoothing_rejects_noise():
    rng = np.random.default_rng(1)
    L, A, n, sigma = 1000.0, 20.0, 1500, 1.5
    s = np.linspace(0, L, n)
    z = A * np.sin(2 * np.pi * s / L) + rng.normal(0, sigma, n)
    _, grade_sm, _ = elevation_grade(s, z, smooth=2 * n * sigma ** 2)
    true = A * (2 * np.pi / L) * np.cos(2 * np.pi * s / L)
    assert np.corrcoef(grade_sm[20:-20], true[20:-20])[0, 1] > 0.95

# --- repeated consecutive positions (Monza 2026 Q pole lap: 2 of 313) ------------

def _with_repeats(x, y, at=(100, 400)):
    idx = np.sort(np.r_[np.arange(len(x)), list(at)])   # duplicate the samples at `at`
    return x[idx], y[idx]


def test_raw_splprep_rejects_a_repeated_point():
    # the failure mechanism, measured: why repeat_mask exists
    from scipy.interpolate import splprep
    x, y = _with_repeats(*_circle(60.0, 600))
    with pytest.raises(ValueError):
        splprep([x, y], s=0.0, per=1)


def test_repeat_mask_flags_only_repeats():
    x, y = _with_repeats(*_circle(60.0, 600))
    keep = repeat_mask(x, y)
    assert keep[0] and (~keep).sum() == 2
    assert np.array_equal(arc_length(x[keep], y[keep])[-1:], arc_length(x, y)[-1:])


def test_smooth_xy_with_repeats_equals_without():
    x0, y0 = _circle(60.0, 600)
    x1, y1 = _with_repeats(x0, y0)
    for per in (False, True):
        a = smooth_xy(x0, y0, 1.0, n_eval=800, periodic=per)
        b = smooth_xy(x1, y1, 1.0, n_eval=800, periodic=per)
        assert np.array_equal(a[0], b[0]) and np.array_equal(a[1], b[1])


def test_smooth_xy_without_repeats_is_the_plain_fit():
    # a trace with no repeats (Suzuka) is fitted exactly as before the mask
    from scipy.interpolate import splev, splprep
    x, y = _circle(60.0, 600)
    rng = np.random.default_rng(1)
    x, y = x + 0.1 * rng.standard_normal(600), y + 0.1 * rng.standard_normal(600)
    tck, _ = splprep([x, y], s=12.0, per=1)
    ref = splev(np.linspace(0.0, 1.0, 900), tck)
    got = smooth_xy(x, y, 12.0, n_eval=900, periodic=True)
    assert np.array_equal(got[0], np.asarray(ref[0])) and np.array_equal(got[1], np.asarray(ref[1]))