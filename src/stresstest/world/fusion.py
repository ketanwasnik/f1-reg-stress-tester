"""Multi-lap track geometry: pool several laps' (x, y) traces into one curvature profile.

Why (decision 24b). A single 4 Hz lap trace gives a spline whose curvature PEAKS are
noisy: on R26 Suzuka Q the hairpin peak moved 21.7 % with the smoothing, non-
monotonically, and the measured corner speeds implied 7.5 g lateral at T1 on the peak
(corner_speed_diag.py) -- beyond the ~6-6.5 g a modern F1 car develops. A grip fit on
that curvature absorbs the over-read into q_l and becomes unphysical (grip_fit_peak.py:
~9.5 g lateral, ~9.9 g braking). The cure is less curvature noise, not another fit.

Method.
  Every car's position is reported in ONE session frame (OpenF1 x/y), so other laps
  need no registration, only a parameter: each point is projected onto a dense
  reference curve (the reference lap's own smoothed spline) to give its arc length s
  and signed lateral offset e (positive to the left of travel). Sample instants are
  not synchronised between cars (~4 Hz each), so N laps give ~N x the point density
  along s. All points are pooled, ordered by s, and ONE periodic smoothing spline is
  fitted (scipy splprep, per=1, parameter u = s / L).
  Smoothing from the data, not assumed: splprep enforces sum(residual^2) <= s_f
  (Reinsch, Numer. Math. 10 (1967) 177; de Boor, A Practical Guide to Splines, 1978).
  Each point's parameter u is its PROJECTED arc length, so the along-track component
  of its error is absorbed into u and only the lateral component stays in the
  residual: E[sum] = n sigma_lat^2 -- not the 2 n sigma^2 of geometry.smooth_xy, whose
  u is the raw chord length (a first draft used 2 n sigma^2; the offset-lines test
  showed it over-smooths and cuts corners by ~2 m).
  sigma_lat by a DIFFERENCE estimator (Rice, Ann. Stat. 12 (1984) 1215; Gasser, Sroka &
  Jennen-Steinmetz, Biometrika 73 (1986) 625): with the pooled points ordered by s,
  d_i = e_(i+1) - e_i; neighbours are ~spacing / N apart, so every smooth component --
  the curve, the reference's own offset or weave -- cancels, and sigma^2 = mean(d^2)/2.
  Line differences BETWEEN laps survive the differencing (neighbours come from
  different laps), so sigma is the scatter about the MEAN racing line of the pooled
  laps -- the line a point mass is asked to follow. No trimming beyond gross errors
  (|d| > GROSS_D_M): the plain estimator is unbiased for any scatter distribution,
  two-line mixtures included; a 1 % trim biased sigma ~4 % low, and a robust-sigma
  trim would drop genuine line differences (for two lines +-1 m apart most
  neighbour differences are ~0 and the rest ~2 m). Drafts that measured sigma as a residual about the reference or about a
  first fused pass were rejected: they inherit that curve's own error (a reference
  weaving +-1.5 m read 1.10 -> 0.84 -> 0.69 -> 0.55 m over passes 1-4 for a true
  0.3 m). Being shape-free, one pass suffices; the reference only orders the points.
  Known bias (measured, conservative): neighbours come from DIFFERENT laps more often
  than independent draws would, so the line-spread part of sigma is over-read ~N/(N-1)
  and more for clustered lines -- 20 laps on their own lines: +8 %; two tight clusters
  +-1 m: +15-20 %. Over-reading sigma over-smooths (curvature peaks under-read, i.e.
  corners EASIER), so a downstream g-limit check must not be passable by smoothing:
  scripts/fused_geometry_suzuka.py bins the points' residuals about the fused line
  and flags systematic corner-cutting.
  Budget margin: sum(e^2) ~ sigma^2 chi^2_n, relative SD sqrt(2/n), and the fit has a
  CLIFF -- with s_f below the realised noise sum FITPACK fits noise and the
  curvature explodes (analytic track, 16 laps: x0.95 -> 0.14 1/m max error; x1.08 ->
  6e-4), while above it the error grows only gently (bias). So s_f sits at the upper
  confidence bound of the noise sum, s_f = n sigma^2 (1 + Z_SF sqrt(2 / n)) -- +5.7 %
  at n = 5600, +23 % for one lap (FITPACK's own guidance: s in n +- sqrt(2 n) for
  unit-variance weights; Dierckx, Curve and Surface Fitting with Splines, 1993).
  Periodicity: splprep per=1 takes the period as u_last - u_first, so the curve is
  closed at u_0 + 1 (u_0 = the first pooled point's parameter) and evaluated over one
  full period, mapped back to [0, 1).
  Gain: at a FIXED smoothing scale the curvature noise would fall ~ 1 / sqrt(N); with
  the discrepancy rule the spline also sharpens as points accumulate, so the measured
  gain is smaller -- on the analytic test track (sigma 0.8 m, 16 m spacing) curvature
  noise across independent lap draws falls x0.48 from 1 to 16 laps (ideal 0.25), the
  spread of the curvature PEAK halves (9 % -> 4.5 % of the peak), and the smoothing
  bias stays ~1.5 % of the peak (test_pooling_laps_reduces_curvature_noise_not_just_
  error).

Assumptions (Rule 7): the session frame is common to all cars (OpenF1 location is one
timing-system frame -- ASSUMED, checked by the lateral-offset spread); the laps follow
lines close enough that their mean is a drivable line (checked: sigma_hat reported).

RESULT on R26 Suzuka Q (scripts/fused_geometry_suzuka.py, 21 Nov 2026): 14 drivers'
fastest laps pooled to sigma_lat 0.050 m -- the OpenF1 x/y of different cars lie on
(almost) one common path, so the independent-noise premise above fails there and
pooling adds no curvature information (gate failed). Kept as a tested kernel for a
source whose per-car positions ARE independent; check sigma_lat before trusting it.

Pure numpy / scipy; no I/O (world/openf1.py fetches the laps).
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.interpolate import splev, splprep
from scipy.spatial import cKDTree

from .geometry import TrackGeometry, arc_length, curvature_spline

MAD_TO_SIGMA = 1.4826        # normal-consistent MAD scale (Huber 1981)
REF_DS_M = 0.5               # dense reference resolution for the projection, m
MIN_DS_FRAC = 1e-9           # points closer than this x L in s are merged (u strictly up)
GROSS_D_M = 10.0             # neighbour lateral jumps above this are glitches, m
                             # (ASSUMED: beyond any two racing lines' separation)
Z_SF = 3.0                   # budget at the upper 3-SD bound of the noise sum


@dataclass(frozen=True)
class FusedGeometry:
    geo: TrackGeometry       # fused curve: s, kappa, x, y, u
    sigma_lat: float         # robust lateral scatter of the pooled points about the ref, m
    n_points: int            # pooled points used
    n_laps: int
    smooth: float            # splprep s_f actually used


def dense_reference(geo: TrackGeometry, ds=REF_DS_M):
    """Resample a reference TrackGeometry to ~ds spacing: (x, y, s, tx, ty, L).

    The reference is CLOSED first: a single lap's spline is an open curve that stops
    one sample gap short of its start (~13 m at 4 Hz), and points of other laps in
    that gap would fold onto its ends, zig-zag the parameter and lengthen the fused
    curve (seen: +1 % on a synthetic lap before this closure). The closing chord is
    appended; L is the closed length."""
    gs, gx, gy = (np.asarray(a, float) for a in (geo.s, geo.x, geo.y))
    gap = float(np.hypot(gx[-1] - gx[0], gy[-1] - gy[0]))
    if gap > 1e-6:
        gs, gx, gy = np.r_[gs, gs[-1] + gap], np.r_[gx, gx[0]], np.r_[gy, gy[0]]
    L = float(gs[-1])
    s_d = np.arange(0.0, L, ds)
    x = np.interp(s_d, gs, gx)
    y = np.interp(s_d, gs, gy)
    tx = np.gradient(x)
    ty = np.gradient(y)
    nrm = np.hypot(tx, ty)
    return x, y, s_d, tx / nrm, ty / nrm, L


def project_onto(px, py, ref):
    """Arc length and signed lateral offset (+ left of travel) of points on a dense
    reference (from dense_reference). Nearest-node projection refined along the local
    tangent: s = s_k + t.(p - r_k); e = (t x (p - r_k))_z."""
    rx, ry, rs, tx, ty, L = ref
    tree = cKDTree(np.column_stack([rx, ry]))
    _, k = tree.query(np.column_stack([px, py]))
    dx, dy = np.asarray(px) - rx[k], np.asarray(py) - ry[k]
    along = dx * tx[k] + dy * ty[k]
    e = tx[k] * dy - ty[k] * dx
    return np.mod(rs[k] + along, L), e


def lateral_sigma(s, e, L):
    """Difference-based scatter of lateral offsets e about the mean line (Rice 1984):
    points ordered by s (cyclic), d = diff(e), gross jumps |d| > GROSS_D_M dropped,
    sigma = sqrt(mean(d^2) / 2). Returns (sigma, n_dropped)."""
    o = np.argsort(np.mod(s, L), kind="stable")
    eo = np.asarray(e, float)[o]
    d = np.diff(np.r_[eo, eo[0]])
    keep = np.abs(d) <= GROSS_D_M
    return float(np.sqrt(np.mean(d[keep] ** 2) / 2.0)), int((~keep).sum())


def _spline_pass(x, y, s, L, sigma, smooth_factor, n_eval):
    """One periodic smoothing spline through points ordered by s (projected)."""
    o = np.argsort(s, kind="stable")
    x, y, s = x[o], y[o], s[o]
    keep = np.r_[True, np.diff(s) > MIN_DS_FRAC * L]
    x, y, s = x[keep], y[keep], s[keep]
    n = len(x)
    u = s / L
    u0 = float(u[0])
    up = np.r_[u, u0 + 1.0]                       # close at u0 + 1 (period exactly 1)
    xp, yp = np.r_[x, x[0]], np.r_[y, y[0]]
    s_f = smooth_factor * n * sigma ** 2 * (1.0 + Z_SF * np.sqrt(2.0 / n))
    tck, _ = splprep([xp, yp], u=up, s=s_f, per=1)
    u_eval = np.linspace(0.0, 1.0, n_eval)
    u_q = np.where(u_eval < u0, u_eval + 1.0, u_eval)   # one period, from s = 0
    xe, ye = splev(u_q, tck)
    xe = np.asarray(xe, float)
    ye = np.asarray(ye, float)
    kappa = curvature_spline(u_q, tck)
    geo = TrackGeometry(s=arc_length(xe, ye), kappa=kappa, x=xe, y=ye, u=u_eval)
    return geo, n, s_f


def fuse_traces(traces_xy, ref_geo: TrackGeometry, n_eval=None, smooth_factor=1.0):
    """Pool lap traces [(x, y), ...] (same frame) into one periodic smoothing spline.

    smooth_factor scales s_f = n sigma_hat^2 (1 + Z_SF sqrt(2/n)) (Rule 24 knob; 1.0 =
    the upper bound of the measured noise sum). The points are ordered by their projection onto ref_geo.
    Returns FusedGeometry with geo on a uniform-u grid (n_eval
    points; default max(4000, n_points / 4)), arc length from s = 0 at the reference's
    start."""
    if len(traces_xy) < 1:
        raise ValueError("fuse_traces needs at least one trace")
    x = np.concatenate([np.asarray(t[0], float) for t in traces_xy])
    y = np.concatenate([np.asarray(t[1], float) for t in traces_xy])
    if n_eval is None:
        n_eval = max(4000, x.size // 4)
    ref = dense_reference(ref_geo)
    L = ref[5]
    s, e = project_onto(x, y, ref)
    sigma, _ = lateral_sigma(s, e, L)
    geo, n, s_f = _spline_pass(x, y, s, L, sigma, smooth_factor, n_eval)
    return FusedGeometry(geo=geo, sigma_lat=sigma, n_points=n, n_laps=len(traces_xy),
                         smooth=s_f)