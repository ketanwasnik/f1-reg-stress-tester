"""Hazard windows for the D-A closing-speed envelope (H1).

Pure kernel: no I/O, no print, no plot (Rule 3).

A hazard window is the stretch of lap over which a speed peak can sit, wherever an
allocation of energy moves the braking point. It is bounded by corners that FORCE
braking:

    W_k = [a_k, a_{k+1}]  (cyclic in s),  a_k = apex of the k-th NON-FLAT corner

so W_k holds the corner exit, everything up to the next braking corner, and its
braking zone. Braking for corner k+1 cannot run past its apex, so the peak always
lies inside W_k.

Flat test (point-mass friction circle with aero load -- the same circle grip.py
uses and aero.py's corner regression fits mu and q_l on; Milliken & Milliken,
Race Car Vehicle Dynamics, ch. 2):

    m v^2 |kappa| <= mu (m g + q_l v^2)
    =>  v_c^2 = mu g m / (m |kappa| - mu q_l)        if |kappa| > mu q_l / m
        v_c   = inf                                   otherwise

A corner k is non-flat iff it forces the car to slow down from the speed it actually
reaches on its approach:

    non-flat_k  <=>  v_c(kappa_k) < max v_meas(s) over s in [a_{k-1}, a_k]

with a_{k-1} the apex of the previous DETECTED corner (flat or not, so no iteration)
and v_meas the MEASURED lap speed. A genuine braking corner is taken at ~v_c after
decelerating, so its approach always holds a measured speed above v_c, even when a
flat kink sits between the two corners. A lap-wide top-speed ceiling was tried first
and misclassified a corner (v_c 301 km/h) that the car only ever approaches at
~250 km/h (Suzuka 1076 m), splitting a window at a point where the car is flat.
Grade is ignored at the apex (cos theta ~ 1). Corners whose radius exceeds
m / (mu q_l) are flat at ANY speed: aero load outgrows lateral demand.

Unmeasured approaches. Telemetry has holes (the flatline guard removes held
samples). An approach counts as measured only if no gap in it exceeds
GAP_FACTOR x the median sample spacing of the trace; otherwise the corner is
classed NON-FLAT (no evidence that it is flat) and reported. The two errors are
not symmetric: a wrong extra boundary splits a window (visible as a peak on the
boundary), a wrong merge puts two peaks in one window and hides the lower hazard.
A corner flat at any speed (v_c = inf) stays flat whatever the data.

Corner detection reuses world/segment.py. Its cutoff R_c is a detection setting
only: any corner that can be non-flat has |kappa| > mu q_l / m, so as long as
1/R_c < mu q_l / m every candidate is detected and the result does not depend on
R_c. That condition is checked (ValueError otherwise).

Everything here is world + fitted car + measured speed, never a model lap, so the
windows are identical for every rule version and recharge cap: hazards from
different rule versions are compared on the same stretches of track. Windows with
fewer than MIN_NODES mesh nodes are dropped (the envelope kernel needs >= 2 and an
interior peak needs >= 3) and returned separately so the caller can report them.

A window is defined by its two apex positions, not by a mesh: window_nodes() maps an
apex interval onto any collocation mesh (nodes with apex_in <= s <= apex_out, wrapped
across s = 0 where needed). hazard_windows() uses it, so a window rebuilt on another
mesh (the ds-4 mesh-bias check) applies exactly the criterion that built it.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

MIN_NODES = 3
GAP_FACTOR = 5.0      # approach unmeasured if a gap > GAP_FACTOR x median sample
                      # spacing. Disclosed knob (Rule 24); the Suzuka hole is
                      # ~1.75 km, ~100x the spacing, so 3..20 give the same result


@dataclass(frozen=True)
class HazardWindow:
    index: int             # 0.. in order of window start
    apex_in: float         # window start = apex of the non-flat corner before, m
    apex_out: float        # window end = apex of the next non-flat corner, m
    window_len: float      # apex_in -> apex_out along the lap, m
    vc_in: float           # grip-limited speed of the entry corner, m/s
    vc_out: float          # grip-limited speed of the exit corner, m/s
    nodes: np.ndarray      # unique mesh node indices (0..N-1), in travel order
    wraps: bool            # window crosses s = 0


def corner_speed(kappa, m, mu, q_l, g):
    """Grip-limited point-mass speed v_c [m/s] for curvature kappa (inf if flat at
    any speed)."""
    k = np.abs(np.asarray(kappa, float))
    den = m * k - mu * q_l
    with np.errstate(divide="ignore", invalid="ignore"):
        vc = np.sqrt(mu * g * m / den)
    return np.where(den > 0.0, vc, np.inf)


def approach_max(s_meas, v_meas, a_prev, a_k, L, gap_tol):
    """(max measured speed over the approach [a_prev, a_k] cyclic in s [m/s],
    measured?) -- measured is False if any gap in the approach, including the
    stretches before the first and after the last sample, exceeds gap_tol [m]."""
    span = (a_k - a_prev) % L
    d = (np.asarray(s_meas, float) - a_prev) % L
    msk = d <= span
    if not msk.any():
        return float("nan"), False
    ds = np.sort(d[msk])
    gaps = np.diff(np.r_[0.0, ds, span])
    return float(np.max(v_meas[msk])), bool(gaps.max() <= gap_tol)


def window_nodes(apex_in, apex_out, s_nodes, lap_length):
    """Unique mesh nodes of the window apex_in -> apex_out, in travel order.

    s_nodes     mesh nodes 0..L (N+1, node N at s = L, as collo_world builds them;
                a mesh without the closing node is accepted too).
    Returns (idx, wraps, window_len): idx int node indices (0..N-1), wraps True when
    the window crosses s = 0 (apex_out <= apex_in), window_len in m along the lap."""
    L = float(lap_length)
    s = np.asarray(s_nodes, float)
    n_uniq = len(s) - 1 if np.isclose(s[-1], L) else len(s)
    su = s[:n_uniq]
    a_in, a_out = float(apex_in), float(apex_out)
    wraps = a_out <= a_in
    if wraps:
        idx = np.r_[np.flatnonzero(su >= a_in), np.flatnonzero(su <= a_out)]
        wlen = (L - a_in) + a_out
    else:
        idx = np.flatnonzero((su >= a_in) & (su <= a_out))
        wlen = a_out - a_in
    return idx.astype(int), bool(wraps), float(wlen)


def hazard_windows(segs, s_nodes, lap_length, *, m, mu, q_l, s_meas, v_meas, g,
                   r_detect, scale=1.0):
    """Hazard windows on a collocation mesh.

    segs        list of world.segment.Segment on the segmentation arc-length axis.
    s_nodes     mesh nodes 0..L (N+1, node N at s = L, as collo_world builds them).
    lap_length  L, m (mesh axis).
    m, mu, q_l  car mass [kg], fitted grip coefficient, fitted Corner-Mode q_l^C.
    s_meas, v_meas  measured lap speed [m/s] on the MESH axis (invalid samples
                already removed).
    g           gravity, m/s^2.
    r_detect    the R_c segment_track was run with, m (checked, see module doc).
    scale       segmentation axis -> mesh axis factor (world["scale"]).

    Returns (windows, dropped, unmeasured): windows as HazardWindow list ordered
    by start; dropped as (apex_in, apex_out, n_nodes) too short to hold a peak;
    unmeasured as (apex, v_c) corners whose approach had a data gap and were
    classed non-flat by default.
    """
    if not 1.0 / r_detect < mu * q_l / m:
        raise ValueError(
            f"detection cutoff 1/R_c = {1.0 / r_detect:.5f} 1/m is not below the "
            f"flat limit mu q_l / m = {mu * q_l / m:.5f} 1/m: a non-flat corner "
            "could go undetected")
    L = float(lap_length)
    s = np.asarray(s_nodes, float)

    sm = np.mod(np.asarray(s_meas, float), L)
    vm = np.asarray(v_meas, float)
    gap_tol = GAP_FACTOR * float(np.median(np.diff(np.sort(sm))))
    apexes = sorted((float(np.mod(c.apex_s * scale, L)), float(c.apex_kappa))
                    for c in segs if c.kind == "corner")
    nf, unmeasured = [], []
    for k, (a_k, kap) in enumerate(apexes):
        vc = float(corner_speed(kap, m, mu, q_l, g))
        if np.isinf(vc):
            continue                                  # flat at any speed
        a_prev = apexes[k - 1][0]                     # cyclic: k = 0 -> last corner
        va, measured = approach_max(sm, vm, a_prev, a_k, L, gap_tol)
        if not measured:
            unmeasured.append((a_k, vc))
            nf.append((a_k, vc))                      # no evidence of flat
        elif vc < va:
            nf.append((a_k, vc))
    if len(nf) < 2:
        raise ValueError("fewer than two non-flat corners: no window can be bounded")

    wins, dropped = [], []
    for k in range(len(nf)):
        (a_in, vc_in), (a_out, vc_out) = nf[k], nf[(k + 1) % len(nf)]
        idx, wraps, wlen = window_nodes(a_in, a_out, s, L)
        if idx.size < MIN_NODES:
            dropped.append((a_in, a_out, int(idx.size)))
            continue
        wins.append(HazardWindow(
            index=len(wins), apex_in=a_in, apex_out=a_out, window_len=float(wlen),
            vc_in=vc_in, vc_out=vc_out, nodes=idx.astype(int), wraps=bool(wraps)))
    return wins, dropped, unmeasured