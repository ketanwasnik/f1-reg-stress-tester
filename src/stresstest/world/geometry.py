"""Track geometry from planar position telemetry.

Pure, dependency-light kernel: arc length s and signed curvature kappa(s)
from sampled (x, y) positions. No I/O and no plotting here (Rule 3 / Rule 15),
so this module is unit-testable against analytic curves with no network
dependency. FastF1 ingest lives in the plot/ingest script, not in the kernel.

Signed curvature of a plane curve in an arbitrary parameter t:
    kappa = (x' y'' - y' x'') / (x'^2 + y'^2)^(3/2)    [units 1/m]
kappa > 0 for a left turn (CCW) in a right-handed x-y frame, < 0 for right.
The formula is parameterisation-invariant, so differentiating in sample
index is valid (do Carmo, Differential Geometry of Curves & Surfaces, 1-5;
Pressley, Elementary Differential Geometry, Prop. 2.2.1).
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.interpolate import splev, splprep


@dataclass(frozen=True)
class TrackGeometry:
    s: np.ndarray      # arc length along lap, metres, s[0] = 0
    kappa: np.ndarray  # signed curvature, 1/m (+ = left / CCW)
    x: np.ndarray      # smoothed x, metres
    y: np.ndarray      # smoothed y, metres
    u: np.ndarray      # spline parameter in [0, 1]


def arc_length(x, y):
    """Cumulative chord length of the polyline (x, y), metres. s[0] = 0."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    ds = np.hypot(np.diff(x), np.diff(y))
    return np.concatenate(([0.0], np.cumsum(ds)))


def curvature_fd(x, y):
    """Signed curvature by central finite differences in sample index, 1/m."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    dx = np.gradient(x)
    dy = np.gradient(y)
    ddx = np.gradient(dx)
    ddy = np.gradient(dy)
    num = dx * ddy - dy * ddx
    den = (dx * dx + dy * dy) ** 1.5
    return num / den


def repeat_mask(x, y):
    """True for each point kept: the first point, and every point whose chord step
    from the previous point is non-zero. A repeated consecutive position (OpenF1
    2026 Monza Q pole lap: 2 of 313 points) gives splprep a repeated chord-length
    parameter, which it rejects ("Error on input data"). A repeat adds no arc
    length, so dropping it moves no position along s."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    keep = np.ones(len(x), bool)
    keep[1:] = np.hypot(np.diff(x), np.diff(y)) > 0.0
    return keep


def smooth_xy(x, y, smooth, n_eval=None, periodic=False):
    """Fit a smoothing spline to (x, y) and resample on a uniform parameter grid.

    smooth : scipy splprep smoothing factor s (>= 0); larger is smoother.
             This is the exposed regularisation parameter (Rule 24): s = 0
             interpolates, s > 0 trades fidelity for noise rejection. splprep's
             condition is sum(residual^2) <= s, so for isotropic position noise
             of std sigma over n points, s should scale as ~ 2 * n * sigma^2
             (Reinsch, Numer. Math. 10 (1967) 177; de Boor, 1978).
    Repeated consecutive positions are dropped before the fit (repeat_mask); a
    trace without repeats is fitted exactly as before. n_eval defaults to the
    number of points kept.
    Returns (xs, ys, u_eval, tck).
    """
    keep = repeat_mask(x, y)
    x = np.asarray(x, float)[keep]
    y = np.asarray(y, float)[keep]
    per = 1 if periodic else 0
    tck, _ = splprep([x, y], s=smooth, per=per)
    if n_eval is None:
        n_eval = len(x)
    u_eval = np.linspace(0.0, 1.0, n_eval)
    xs, ys = splev(u_eval, tck)
    return np.asarray(xs, float), np.asarray(ys, float), u_eval, tck


def curvature_spline(u_eval, tck):
    """Signed curvature from a parametric spline at parameters u_eval, 1/m."""
    dx, dy = splev(u_eval, tck, der=1)
    ddx, ddy = splev(u_eval, tck, der=2)
    dx = np.asarray(dx, float)
    dy = np.asarray(dy, float)
    ddx = np.asarray(ddx, float)
    ddy = np.asarray(ddy, float)
    num = dx * ddy - dy * ddx
    den = (dx * dx + dy * dy) ** 1.5
    return num / den


def track_geometry(x, y, smooth, n_eval=None, periodic=False):
    """Full pipeline: smooth (x, y) -> signed curvature and arc length.

    Returns a TrackGeometry with kappa on the resampled grid and s the
    cumulative chord length of the smoothed curve.
    """
    xs, ys, u_eval, tck = smooth_xy(x, y, smooth, n_eval=n_eval, periodic=periodic)
    kappa = curvature_spline(u_eval, tck)
    s = arc_length(xs, ys)
    return TrackGeometry(s=s, kappa=kappa, x=xs, y=ys, u=u_eval)

def elevation_grade(s, z, smooth):
    """Road grade and slope angle from elevation z sampled at arc length s.

    grade = dz/ds (rise/run, dimensionless); theta = arctan(grade) [rad].
    A 1-D smoothing spline is fit to z(s) and differentiated analytically, so
    first-derivative noise is controlled. smooth is the UnivariateSpline
    Reinsch factor (sum(residual^2) <= smooth); the exposed knob (Rule 24).
    Returns (z_smooth, grade, theta), each aligned to the input s.
    """
    from scipy.interpolate import UnivariateSpline

    s = np.asarray(s, float)
    z = np.asarray(z, float)
    keep = np.concatenate(([True], np.diff(s) > 0.0))  # strictly increasing for the spline
    spl = UnivariateSpline(s[keep], z[keep], s=smooth)
    z_smooth = spl(s)
    grade = spl.derivative()(s)
    theta = np.arctan(grade)
    return z_smooth, grade, theta