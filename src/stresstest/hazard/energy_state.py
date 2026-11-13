"""Energy-state slow cars for the H1 closing-speed hazard (D-A output B).

Pure kernel: no I/O, no print, no plot (Rule 3).

Over one hazard window W (hazard/windows.py) the slow car is the same car with its
MGU-K pinned to a legal energy extreme while the ICE sits at its fuel-flow ceiling:

  S0  depleted       P_dc = 0                      (SoC at the window floor, C5.2.9)
  S-  max harvest    P_dc = -tq_har(v)              (C5.2.11 harvest table, already
                                                     clipped at the C5.2.7 cap)
                     until the window harvest reaches B = min(R_cap, SoC window)
                     (C5.2.10 per lap, C5.2.9 store swing from empty), then 0.
  S-+ max harvest with net crank power >= 0:
                     P_dc = -min(tq_har(v), 0.97 P_ice,max(v)), i.e. the harvest
                     absorbed at the crank (P_dc / 0.97) never exceeds the ICE power.
                     Same budget B. Drag can still slow the car: this rules out
                     negative net CRANK power, not deceleration. With the R26 ICE at
                     ~375 kW against 350/0.97 = 361 kW of crank harvest it binds only
                     where the ICE is below 361 kW (low rpm, C5.2.4).

Both cars leave the entry apex at the same speed (grip-limited; energy state cannot
raise it), and both meet the exit apex at the fast car's speed there. The profile
is the standard quasi-steady envelope (as qss._forward_sweep / _backward_sweep),
integrated with Heun (trapezoidal predictor-corrector) on v^2, second order in h:

  forward   d(v^2)/ds =  2 (min(F_drive, F_grip) - F_res) / m_eff
  backward  d(v^2)/ds = -2 (F_grip + F_res) / m_eff               from the exit apex
  v = min(forward, backward, lateral ceiling)

A first-order (Euler) version missed the collocation lap by 5-6 km/h on hard corner
exits at ds 6 (Suzuka W8, W12); H1 subtracts two profiles, so the caller runs the
fast car through this same pass (mode "pinned", its own P_k) and the remaining
scheme error cancels in the difference.

  F_drive = eta_dt (P_ice,max(v) + P_K,mech) / v

C5.2.21 applies the 0.97 correction "or its inverse where appropriate": deploy (DC
-> mechanical) P_K,mech = 0.97 P_dc; harvest (mechanical -> DC) P_K,mech = P_dc/0.97
(the same asymmetry as the C4 torque derivation). powertrain.drive_force and the
collocation use the same inverse (the collocation smoothed at P_dc = 0, <= 28 W),
so harvest_inverse=True is the form for every car, the pinned fast car included;
harvest_inverse=False (0.97 P_dc for both signs) reproduces laps solved before
that fix and is kept only for them.

Rate limits: C5.12.6 binds only while the ERS-K DC power is ABOVE 100 kW (harvest is
negative) and C5.12.7 exempts car speeds below 210 kph (every corner exit), so the
switch into harvest at corner exit is unconstrained. When B binds, harvesting from
the window start (greedy) is one legal placement, not the worst: Suzuka W8 showed a
gentler harvester (S-+, also a legal S- policy) crawling longer and giving a 73 km/h
larger H1. scan_harvest_start therefore scans the start of the harvest interval;
the result is still a lower bound on the legal worst (one contiguous interval).
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from ..physics.eom import effective_mass, resistive_force
from ..physics.grip import apex_speed, max_long_force

V_FLOOR = 1.0               # m/s; integration floor (as qss.V_FLOOR)
V_CEILING = 120.0           # m/s; clamp for flat nodes (as qss.V_CEILING_DEFAULT)


@dataclass(frozen=True)
class SlowCar:
    v: np.ndarray            # slow-car speed on the window nodes, m/s
    v_fwd: np.ndarray        # forward (traction-only) profile; v < v_fwd = braking
    p_dc: np.ndarray         # MGU-K DC power used, kW (signed; <0 harvest)
    harvest_mj: float        # harvest over the window, MJ (DC)
    budget_mj: float         # B, MJ (inf if not budgeted)
    budget_binds: bool       # harvest reached B before the window ended


def k_mech_w(p_dc_kw, eff_corr, harvest_inverse=True):
    """MGU-K mechanical power at the crank [W] from DC power [kW], C5.2.21."""
    p = np.asarray(p_dc_kw, float)
    if harvest_inverse:
        return np.where(p >= 0.0, eff_corr * p, p / eff_corr) * 1.0e3
    return eff_corr * p * 1.0e3


def window_pass(v_entry, kappa, theta, h, *, m, mu, q_l, q_d, c_rr, g, eta_dt,
                eff_corr, v_grid, pice_grid, mode, tq_har_grid=None,
                budget_mj=np.inf, p_dc_pinned=None, harvest_inverse=True,
                v_exit=np.inf, harvest_start=0, gamma=0.0):
    """Slow-car speed over one window (nodes in travel order, uniform spacing h).

    mode    "S0" (P_dc = 0), "S-" (max harvest within budget_mj), "S-+" (max
            harvest with crank harvest <= ICE power, within budget_mj), or
            "pinned" (P_dc = p_dc_pinned per node; the validation leg / fast car).
    v_entry speed at node 0 (the entry apex), m/s.
    v_exit  speed cap at the last node (the exit apex), m/s; pass the fast car's
            exit-node speed so both cars meet the same grip-limited apex speed.
    harvest_start  S- / S-+ only: first node of the harvest interval; P_dc = 0
            before it (start-delay family, see scan_harvest_start).

    Integration: Heun (trapezoidal predictor-corrector) on v^2, second order in h,
    forward and backward. The energy ledger is the node rectangle |P_dc| h / v.
    """
    if mode not in ("S0", "S-", "S-+", "pinned"):
        raise ValueError(f"unknown mode {mode!r}")
    kappa = np.asarray(kappa, float)
    theta = np.asarray(theta, float)
    n = len(kappa)
    m_eff = effective_mass(m, gamma)
    v1 = np.minimum(apex_speed(m, kappa, theta, mu, q_l, g), V_CEILING)
    pin = None if p_dc_pinned is None else np.asarray(p_dc_pinned, float)

    def p_of(v, i):
        if mode == "S0":
            return 0.0
        if mode == "S-":
            return -float(np.interp(v, v_grid, tq_har_grid))
        if mode == "S-+":
            return -min(float(np.interp(v, v_grid, tq_har_grid)),
                        eff_corr * float(np.interp(v, v_grid, pice_grid)) / 1.0e3)
        return float(pin[i])

    def acc(v, i, pk):                       # d(v^2)/ds, traction phase
        p_ice = float(np.interp(v, v_grid, pice_grid))
        f_drive = eta_dt * (p_ice + float(k_mech_w(pk, eff_corr, harvest_inverse))) / v
        f_grip = max_long_force(m, v, kappa[i], theta[i], mu, q_l, g)
        f_res = resistive_force(m, v, theta[i], q_d, q_l, c_rr, g)
        return 2.0 * (min(f_drive, f_grip) - f_res) / m_eff

    def dec(v, i):                           # -d(v^2)/ds, braking phase
        f_brake = max_long_force(m, v, kappa[i], theta[i], mu, q_l, g)
        f_res = resistive_force(m, v, theta[i], q_d, q_l, c_rr, g)
        return 2.0 * (f_brake + f_res) / m_eff

    def root(w):
        return np.sqrt(w) if w > V_FLOOR ** 2 else V_FLOOR

    v = np.empty(n)
    p = np.zeros(n)
    v[0] = min(v_entry, v1[0])
    e_used = 0.0
    binds = False
    for i in range(1, n):
        vp = v[i - 1]
        harvesting = mode in ("S-", "S-+") and (i - 1) >= harvest_start
        pk0 = p_of(vp, i - 1) if (mode in ("S0", "pinned") or harvesting) else 0.0
        frac = 1.0
        if mode in ("S-", "S-+"):
            de = -pk0 * (h / vp) / 1.0e3                       # kW * s -> MJ
            if e_used + de > budget_mj:
                frac = max(budget_mj - e_used, 0.0) / de if de > 0 else 0.0
                binds = True
            e_used += frac * de
        pk0 *= frac
        a0 = acc(vp, i - 1, pk0)
        vs = min(root(vp * vp + h * a0), v1[i])                # predictor
        pk1 = (p_of(vs, i) if (mode in ("S0", "pinned") or harvesting) else 0.0) * frac
        a1 = acc(vs, i, pk1)
        v[i] = min(root(vp * vp + 0.5 * h * (a0 + a1)), v1[i])  # corrector
        p[i - 1] = pk0
    p[-1] = p[-2] if n > 1 else 0.0
    # backward (braking) pass from the exit apex
    vb = v.copy()
    vb[-1] = min(v[-1], v1[-1], v_exit)
    for i in range(n - 2, -1, -1):
        vd = vb[i + 1]
        b0 = dec(vd, i + 1)
        vs = root(vd * vd + h * b0)
        vb[i] = min(root(vd * vd + 0.5 * h * (b0 + dec(vs, i))), v[i])
    # under braking the force is grip-limited, so the MGU-K cannot change the speed
    # there: report P_dc = 0 on braking steps and count harvest on the final
    # profile (traction phase only), so the ledger matches the returned v
    braking = vb < v - 1e-12
    p[braking] = 0.0
    harvest = float(np.sum(np.maximum(-p[:-1], 0.0) * h / vb[:-1]) / 1.0e3)
    return SlowCar(v=vb, v_fwd=v, p_dc=p, harvest_mj=harvest,
                   budget_mj=float(budget_mj), budget_binds=bool(binds))


def scan_harvest_start(v_fast, v_entry, kappa, theta, h, *, mode, budget_mj,
                       v_valid=0.0, **kw):
    """Worst start of the harvest interval for S- / S-+ (start-delay family).

    The slow car runs P_dc = 0 up to node a, then harvests at its mode's full rate
    until budget_mj is spent. Returns (SlowCar, a*, H1 [m/s], node of H1) with a*
    maximising H1 = max (v_fast - v_slow). a = 0 is the greedy policy, so the scan
    is never below it. If the greedy pass does not reach the budget, delaying only
    removes harvest and (comparison principle: less harvest -> larger drive force
    -> v(s; a) >= v(s; 0) everywhere) a = 0 is optimal, so the scan is skipped.
    Still a lower bound on the legal worst: one contiguous interval, fixed rate law.

    v_valid [m/s]: a candidate whose slow-car speed drops below v_valid anywhere is
    outside the model (cap/gear tables start at v_grid[0]; below it they are
    extrapolated and the integrator floor takes over) and is rejected. Returns
    (SlowCar | None, a*, H1, node, n_rejected); None / nan if no start is valid.
    """
    if mode not in ("S-", "S-+"):
        raise ValueError("scan_harvest_start is for mode 'S-' or 'S-+'")
    vf = np.asarray(v_fast, float)
    best, a_best, h_best, k_best, n_rej = None, 0, float("nan"), 0, 0
    greedy = window_pass(v_entry, kappa, theta, h, mode=mode, budget_mj=budget_mj,
                         harvest_start=0, **kw)
    # the a = 0 shortcut (comparison principle) only holds if greedy is also valid
    full = greedy.budget_binds or greedy.v.min() < v_valid
    starts = range(0, len(kappa) - 1) if full else range(0, 1)
    for a in starts:
        r = greedy if a == 0 else window_pass(
            v_entry, kappa, theta, h, mode=mode, budget_mj=budget_mj,
            harvest_start=a, **kw)
        if r.v.min() < v_valid:
            n_rej += 1
            continue
        hh, kk = closing_speed(vf, r.v)
        if best is None or hh > h_best:
            best, a_best, h_best, k_best = r, a, hh, kk
    return best, a_best, h_best, k_best, n_rej


def table_power_jump_w(v_grid, pice_grid, tq_har_grid, eff_corr):
    """Largest step between adjacent table entries in the crank-power terms that
    drive the pass [W]: max(|dP_ice|, |d tq_har| / eff_corr * 1e3)."""
    dp_ice = np.max(np.abs(np.diff(np.asarray(pice_grid, float))))
    dp_har = np.max(np.abs(np.diff(np.asarray(tq_har_grid, float)))) / eff_corr * 1e3
    return float(max(dp_ice, dp_har))


def sliding_chatter_bound(v, h, m, eta_dt, dp_jump_w):
    """Bound on how far a Heun step can overshoot a switching speed [m/s].

    Point-mass gear selection has no hysteresis, so the ICE power (and the harvest
    torque cap) jump at every shift speed. If the net drive changes sign across a
    jump, the exact solution slides along the shift speed (a Filippov sliding mode)
    and the discrete pass chatters around it: one step changes v^2 by h a with
    a = 2 eta P_net / (m v), |P_net| <= dp_jump on either side, so
        delta_v = h a / (2 v) <= h eta dp_jump / (m v^2).
    Two trajectories pinned to the same shift speed are ordered only to within this
    band; it is the resolution of point-wise ordering checks.
    """
    v = np.asarray(v, float)
    return h * eta_dt * dp_jump_w / (m * v * v)


def closing_speed(v_fast, v_slow):
    """H1 on one window: (max of v_fast - v_slow [m/s], node index of the max)."""
    d = np.asarray(v_fast, float) - np.asarray(v_slow, float)
    k = int(np.argmax(d))
    return float(d[k]), k