"""Aero + grip fit from a single aligned lap (FITTED deferral C10.8.2 grip).

Two fits, both on groups that the QSS force balance uses directly (rho-immune,
as with k_g in gearing):

CORNER REGRESSION  ->  mu  and  q_l^C = 0.5*rho*C_lA  (Corner-Mode downforce)
  At a grip-limited apex (pure lateral, v' ~ 0) the friction circle gives
      m*v^2*|kappa| = mu*(m*g*cos(theta) + q_l*v^2).
  Written with the measured lateral force on the left and the two unknowns
  entering linearly:
      y_i = mu*(m*g*cos(theta_i)) + (mu*q_l)*v_i^2 ,   y_i = m*v_i^2*|kappa_i|.
  Ordinary least squares on regressors [m*g*cos(theta), v^2] returns a = mu and
  b = mu*q_l directly, so q_l = b/a. Slow corners (small v^2 term) pin mu; fast
  corners (large downforce) pin mu*q_l -> both identifiable only across a speed
  range (Milliken RCVD Ch.2; Pacejka). Sampled at each corner's speed MINIMUM
  (where v' ~ 0, the pure-lateral assumption holds); flat / non-grip-limited
  corners are excluded.

COAST-DOWN  ->  q_d = 0.5*rho*C_dA  (drag), split Straight- vs Corner-Mode
  Where throttle ~ 0 and brake ~ 0 the drive force is zero, so the EOM isolates
  resistances:
      -m*v*dv/ds = q_d*v^2 + c_rr*(m*g*cos(theta)+q_l*v^2) + m*g*sin(theta).
  Solve per coast sample for q_d (q_l already fitted; c_rr assumed). Robust
  median over samples (the Rule-5 lesson). Reported separately for the two
  Straight-Mode Zones (low-drag) and Corner-Mode regions; q_d^S is the number
  top speed and closing speed care about. F1 cars coast little in quali, so the
  clean-sample count is reported and the fit is flagged insufficient below a
  floor (joint drag+power fallback then waits for the powertrain module).

All fits take plain arrays (like gearing.py), keeping physics/ decoupled from
world/; the plot/driver script does the gluing. Ref: Gillespie Ch.1/Ch.4;
Katz, Race Car Aerodynamics; coast-down method after SAE J2263 (adapted to one
public lap, hence an honest scatter band not a tight CI).
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .grip import G_STD, normal_load

# Rolling-resistance coefficient reused from the EOM module's assumption.
from .eom import C_RR_DEFAULT


@dataclass(frozen=True)
class CornerSample:
    s: float          # arc length of the speed-minimum, m
    v: float          # speed there, m/s
    kappa: float      # signed curvature there, 1/m
    theta: float      # road grade angle there, rad
    brake: float      # brake channel there
    flat: bool        # True = excluded (not grip-limited: no interior min / tiny dip / braking)
    reason: str = "ok"  # which exclusion fired: ok | edge | dip | brake (joined by +)
    dip: float = 0.0    # speed dip (v_max - v_min) / v_max within the corner


@dataclass(frozen=True)
class GripFit:
    mu: float
    q_l: float            # kg/m, Corner-Mode downforce group
    mu_lo: float
    mu_hi: float
    q_l_lo: float
    q_l_hi: float
    r2: float
    n: int                # corners used (non-flat)
    residuals: np.ndarray  # measured - predicted lateral force, N


@dataclass(frozen=True)
class DragFit:
    mode: str             # "straight" or "corner"
    q_d: float            # kg/m
    q_d_lo: float
    q_d_hi: float
    n: int                # clean coast samples used
    sufficient: bool
    v_min_kmh: float
    v_max_kmh: float


def _in_range(s, s0, s1, lap_length):
    """Boolean mask for arc lengths inside [s0, s1], handling a wrap past s=0."""
    s = np.asarray(s, float)
    if s1 >= s0:
        return (s >= s0) & (s <= s1)
    return (s >= s0) | (s <= s1)   # wrapped segment


def _widen(s0, s1, frac, lap_length):
    """Extend a corner span by frac of its length on each side (wrap-aware)."""
    span = (s1 - s0) if s1 >= s0 else ((lap_length - s0) + s1)
    margin = frac * span
    return (s0 - margin) % lap_length, (s1 + margin) % lap_length


def build_corner_samples(corner_bounds, s_grid, kappa_grid, theta_grid,
                         aligned_s, aligned_v, aligned_brake, lap_length,
                         edge_frac=0.15, min_dip=0.03, max_brake=50.0,
                         span_margin_frac=0.0):
    """Locate each corner's speed minimum and sample (v, kappa, theta) there.

    corner_bounds : list of (s0, s1) arc-length spans of corners.
    s_grid/kappa_grid/theta_grid : geometry arrays (kappa, theta vs s).
    aligned_s/aligned_v/aligned_brake : aligned telemetry (v in m/s).
    A corner is flagged flat (excluded) when the minimum sits within edge_frac
    of the span ends (no interior apex), the speed dip (v_max-v_min)/v_max is
    below min_dip (taken ~flat), or the car is braking harder than max_brake
    there (combined slip). All knobs exposed (Rule 24).

    span_margin_frac widens the search window by that fraction of each span on
    both sides. OFF by default (0.0), from the Suzuka diagnostic: fast open
    corners have no interior speed trough (the car carries speed, so the minimum
    just chases the nearer braking zone), so widening cannot recover them; and a
    wider window inflates v_max, corrupting the dip test into false recoveries.
    The high-downforce regime is instead sampled via the combined-slip
    extension (braking/accel phases) once the brake force model exists. The
    parameter is retained for that work; leave it 0.0 for the pure-lateral fit.
    """
    s_grid = np.asarray(s_grid, float)
    kappa_grid = np.asarray(kappa_grid, float)
    theta_grid = np.asarray(theta_grid, float)
    aligned_s = np.asarray(aligned_s, float)
    aligned_v = np.asarray(aligned_v, float)
    aligned_brake = np.asarray(aligned_brake, float)

    samples = []
    for s0, s1 in corner_bounds:
        s0w, s1w = _widen(s0, s1, span_margin_frac, lap_length)
        m = _in_range(aligned_s, s0w, s1w, lap_length)
        if m.sum() < 3:
            continue
        s_sel = aligned_s[m]
        # order by traversal position so frac is meaningful even across a wrap
        if s1w >= s0w:
            s_trav = s_sel
        else:
            s_trav = np.where(s_sel >= s0w, s_sel, s_sel + lap_length)
        order = np.argsort(s_trav)
        vv = aligned_v[m][order]
        ss = s_sel[order]
        brk = aligned_brake[m][order]
        k = int(np.argmin(vv))
        v_min = float(vv[k])
        v_max = float(vv.max())
        frac = k / (len(vv) - 1)
        s_vmin = float(ss[k])
        brake_at = float(brk[k])
        kappa_at = float(np.interp(s_vmin, s_grid, kappa_grid))
        theta_at = float(np.interp(s_vmin, s_grid, theta_grid))
        dip = (v_max - v_min) / v_max if v_max > 0 else 0.0
        reasons = []
        if frac < edge_frac or frac > 1.0 - edge_frac:
            reasons.append("edge")      # min at the span edge: no interior apex
        if dip < min_dip:
            reasons.append("dip")       # too little speed drop: taken ~flat
        if brake_at > max_brake:
            reasons.append("brake")     # braking hard here: combined slip, not pure lateral
        flat = bool(reasons)
        reason = "+".join(reasons) if reasons else "ok"
        samples.append(CornerSample(s=s_vmin, v=v_min, kappa=kappa_at,
                                    theta=theta_at, brake=brake_at, flat=flat,
                                    reason=reason, dip=dip))
    return samples


APEX_HALF_M = 50.0      # m; measured-minimum search half-width around the
                        # curvature peak (as the step-6 / diagnosis corner minima)
FLAT_THROTTLE = 98.0    # throttle (0-100) at or above which, with no brake, the
                        # measured minimum is taken flat (not grip-limited)
BRAKE_ON = 1.0          # brake channel above this = braking (0/100 channel)
MAX_BRAKE_APEX = 50.0   # brake above this at the minimum: not pure-lateral (as the
                        # old build_corner_samples max_brake) -> excluded


def build_apex_samples(corner_bounds, s_grid, kappa_grid, theta_grid,
                       aligned_s, aligned_v, aligned_throttle, aligned_brake,
                       lap_length, gap_tol, half=APEX_HALF_M,
                       flat_throttle=FLAT_THROTTLE, brake_on=BRAKE_ON,
                       max_brake=MAX_BRAKE_APEX):
    """Corner samples on the SOLVER's curvature definition (decision 23a).

    The QSS / collocation solvers interpolate kappa linearly between the grid
    nodes (world kappa_on_raw at the raw trace points), so the tightest curvature
    any solver mesh can see in a corner -- the one that sets its grip-limited
    speed, v_c = sqrt(mu m g cos(theta) / (m |kappa| - mu q_l)) -- is the largest
    |kappa| at a grid node inside the corner, reached as the mesh is refined. The
    fit must use the same number, or its mu / q_l are calibrated to a different
    curvature than the solver applies (the corner-speed diagnosis: kappa at the
    measured minimum is a median 0.66 of the peak; committed corners -50 km/h).

    Per corner (s0, s1): the grid node of max |kappa| inside the span gives
    (s_pk, kappa_pk, theta_pk); the measured speed minimum within +-half of s_pk
    gives v. Classes (reason):
      "unmeasured"  fewer than 3 samples, or a sample gap > gap_tol, in +-half
      "flat"        throttle >= flat_throttle and brake <= brake_on at the
                    minimum: the driver is flat out, the speed is not grip-
                    limited (independent of mu / q_l -- no circularity; replaces
                    the dip / edge tests, which excluded every fast corner)
      "brake"       brake > max_brake at the minimum: the regression assumes pure
                    lateral load (v' ~ 0, F_x ~ 0); a minimum set while braking --
                    often for the NEXT corner -- is not this corner's grip limit
                    (stage-1 run 1: one such corner, 2776 m, sent mu to 1.09)
      "no-node"     no grid node inside the span (shorter than the node spacing):
                    the solvers' curvature has no peak here
      "ok"          used
    Exactly one sample per corner, in corner order (callers zip with the bounds).
    brake at the minimum is recorded (a brake-included variant is a sensitivity).
    Returns CornerSample list (s = s_pk, kappa = kappa_pk signed); dip is the
    measured (v_max - v_min) / v_max within +-half, for information.
    """
    s_grid = np.asarray(s_grid, float)
    kappa_grid = np.asarray(kappa_grid, float)
    theta_grid = np.asarray(theta_grid, float)
    sa = np.asarray(aligned_s, float)
    va = np.asarray(aligned_v, float)
    ta = np.asarray(aligned_throttle, float)
    ba = np.asarray(aligned_brake, float)
    L = float(lap_length)
    out = []
    for s0, s1 in corner_bounds:
        on = _in_range(s_grid, s0, s1, L)
        if not on.any():
            # span shorter than the grid spacing: no node inside, so the solvers'
            # curvature has no peak in this corner -- keep one sample per corner
            # (callers pair samples with bounds) and exclude it from the fit
            span = (s1 - s0) % L
            out.append(CornerSample(s=float((s0 + span / 2.0) % L), v=float("nan"),
                                    kappa=0.0, theta=0.0, brake=float("nan"),
                                    flat=True, reason="no-node"))
            continue
        idx = np.flatnonzero(on)
        k = idx[int(np.argmax(np.abs(kappa_grid[idx])))]
        s_pk, k_pk, th_pk = float(s_grid[k]), float(kappa_grid[k]), float(theta_grid[k])
        d = (sa - s_pk + L / 2.0) % L - L / 2.0          # signed cyclic offset
        near = np.abs(d) <= half
        if near.sum() < 3:
            out.append(CornerSample(s=s_pk, v=float("nan"), kappa=k_pk, theta=th_pk,
                                    brake=float("nan"), flat=True, reason="unmeasured"))
            continue
        dd = np.sort(d[near])
        gaps = np.diff(np.r_[-half, dd, half])
        j = np.flatnonzero(near)[int(np.argmin(va[near]))]
        v_min, v_max = float(va[j]), float(np.max(va[near]))
        dip = (v_max - v_min) / v_max if v_max > 0 else 0.0
        if gaps.max() > gap_tol:
            reason = "unmeasured"
        elif ta[j] >= flat_throttle and ba[j] <= brake_on:
            reason = "flat"
        elif ba[j] > max_brake:
            reason = "brake"
        else:
            reason = "ok"
        out.append(CornerSample(s=s_pk, v=v_min, kappa=k_pk, theta=th_pk,
                                brake=float(ba[j]), flat=reason != "ok",
                                reason=reason, dip=dip))
    return out


def fit_corner_grip(samples, m, g=G_STD, n_boot=500, seed=0):
    """OLS fit of mu and q_l^C from non-flat corner samples; bootstrap CI.

    y = mu*(m*g*cos(theta)) + (mu*q_l)*v^2 ,  y = m*v^2*|kappa|.
    Returns a GripFit. Raises ValueError with fewer than 3 usable corners
    (2 params + 1 for a residual).
    """
    use = [c for c in samples if not c.flat]
    if len(use) < 3:
        raise ValueError(f"need >=3 grip-limited corners, got {len(use)}")
    v = np.array([c.v for c in use])
    kap = np.array([abs(c.kappa) for c in use])
    th = np.array([c.theta for c in use])
    X = np.column_stack([m * g * np.cos(th), v**2])
    y = m * v**2 * kap

    def solve(Xs, ys):
        coef, *_ = np.linalg.lstsq(Xs, ys, rcond=None)
        a, b = float(coef[0]), float(coef[1])
        return a, b / a   # mu, q_l

    mu, q_l = solve(X, y)
    pred = X @ np.array([mu, mu * q_l])
    resid = y - pred
    ss_res = float(np.sum(resid**2))
    ss_tot = float(np.sum((y - y.mean())**2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 0.0

    rng = np.random.default_rng(seed)
    n = len(use)
    bmu, bql = [], []
    for _ in range(n_boot):
        idx = rng.integers(0, n, n)
        try:
            a, q = solve(X[idx], y[idx])
            bmu.append(a)
            bql.append(q)
        except np.linalg.LinAlgError:
            continue
    mu_lo, mu_hi = (float(x) for x in np.percentile(bmu, [2.5, 97.5]))
    q_l_lo, q_l_hi = (float(x) for x in np.percentile(bql, [2.5, 97.5]))
    return GripFit(mu=mu, q_l=q_l, mu_lo=mu_lo, mu_hi=mu_hi,
                   q_l_lo=q_l_lo, q_l_hi=q_l_hi, r2=r2, n=n, residuals=resid)


def fit_drag(aligned_s, aligned_v, aligned_throttle, aligned_brake,
             s_grid, theta_grid, mode_bounds, mode, m, q_l, lap_length,
             c_rr=C_RR_DEFAULT, g=G_STD, max_throttle=2.0, max_brake=2.0,
             min_speed_kmh=200.0, min_samples=8, n_boot=500, seed=0):
    """Coast-down drag group q_d over samples inside mode_bounds.

    Keeps samples with throttle<max_throttle and brake<max_brake (coasting),
    inside any span in mode_bounds, above min_speed_kmh (drag-dominant). Within
    each contiguous coast run computes dv/ds; per sample
        q_d = (-m*v*dv/ds - c_rr*N - m*g*sin(theta)) / v^2 .
    Robust median over samples; bootstrap CI. sufficient=False (and the median
    still returned, flagged) below min_samples.
    """
    aligned_s = np.asarray(aligned_s, float)
    aligned_v = np.asarray(aligned_v, float)
    thr = np.asarray(aligned_throttle, float)
    brk = np.asarray(aligned_brake, float)
    s_grid = np.asarray(s_grid, float)
    theta_grid = np.asarray(theta_grid, float)

    coast = (thr < max_throttle) & (brk < max_brake) & (aligned_v * 3.6 > min_speed_kmh)
    in_mode = np.zeros(len(aligned_s), bool)
    for s0, s1 in mode_bounds:
        in_mode |= _in_range(aligned_s, s0, s1, lap_length)
    sel = coast & in_mode

    # dv/ds within contiguous coast runs only (gradient across gaps is invalid)
    qd = []
    idx = np.where(sel)[0]
    if len(idx):
        runs = np.split(idx, np.where(np.diff(idx) != 1)[0] + 1)
        for run in runs:
            if len(run) < 3:
                continue
            s_r = aligned_s[run]
            v_r = aligned_v[run]
            order = np.argsort(s_r)
            s_r, v_r, run = s_r[order], v_r[order], run[order]
            dvds = np.gradient(v_r, s_r)
            th_r = np.interp(s_r, s_grid, theta_grid)
            N = normal_load(m, v_r, th_r, q_l, g)
            q = (-m * v_r * dvds - c_rr * N - m * g * np.sin(th_r)) / v_r**2
            qd.extend(q.tolist())

    qd = np.array(qd, float)
    n = len(qd)
    if n == 0:
        return DragFit(mode=mode, q_d=float("nan"), q_d_lo=float("nan"),
                       q_d_hi=float("nan"), n=0, sufficient=False,
                       v_min_kmh=float("nan"), v_max_kmh=float("nan"))
    q_d = float(np.median(qd))
    rng = np.random.default_rng(seed)
    boot = np.array([np.median(rng.choice(qd, n, replace=True)) for _ in range(n_boot)])
    q_lo, q_hi = (float(x) for x in np.percentile(boot, [2.5, 97.5]))
    v_sel = aligned_v[sel] * 3.6
    return DragFit(mode=mode, q_d=q_d, q_d_lo=q_lo, q_d_hi=q_hi, n=n,
                   sufficient=n >= min_samples,
                   v_min_kmh=float(v_sel.min()), v_max_kmh=float(v_sel.max()))