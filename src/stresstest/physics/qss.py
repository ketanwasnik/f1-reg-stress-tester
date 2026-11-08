"""Quasi-steady-state lap solver: fixed-policy three-pass (Gate 1, section 5).

Pure solver (Rule 3: no I/O, no print, no plot). Given the built-once world
(kappa(s), theta(s) on a uniform arc-length mesh), the fitted vehicle (m, mu,
q_l, q_d) and a powertrain drive-force callable, it produces the QSS speed
profile v(s) as the pointwise minimum of three passes, plus the lap time.

Method -- the standard QSS "critical-point / three-sweep" generator
(Brayshaw & Harrison 2005, Proc. IMechE Part D 219(6); Casanova 2000, Cranfield
PhD):

  Pass 1  lateral ceiling     v1(s) = apex_speed(m, kappa, theta, mu, q_l)
          grip-limited corner speed; +inf where downforce-limited (flat corner,
          the H2 case) -> clamped to v_ceiling so the longitudinal passes carry a
          finite cap that is then set, physically, by power and drag.
  Pass 2  forward, accel-limited   from the v1 minima, integrate downstream
          dv/ds = (F_drive,avail - F_res)/(m_eff v), with
          F_drive,avail = min( drive_force_at(v), max_long_force(...) ) -- the
          smaller of powertrain push and the friction-circle longitudinal
          remainder after the lateral demand. Clamped to v1.
  Pass 3  backward, brake-limited  integrate upstream, the tyre's longitudinal
          grip (friction-circle remainder) decelerating, drag+grade assisting
          via resistive_force (signed, so a descent correctly reduces the
          allowable entry). Clamped to min(v1, v2). No brake-system/engine-brake
          model: the brakes are assumed able to saturate the tyre (the standard
          QSS closure, and exactly the friction circle the collocation enforces).

  v(s) = min(v1, v2, v3);   t = int ds/v (trapezoid on 1/v around the loop).

Discretisation -- the work/kinetic-energy form integrated explicitly per step,
  v_i^2 = v_{i-1}^2 + 2 (F_net / m_eff) ds        (forward)
  v_i^2 = v_{i+1}^2 + 2 (F_dec / m_eff) ds        (backward)
from m_eff v dv = F ds = d(1/2 m_eff v^2). F is evaluated at the known upstream
(fwd) / downstream (bwd) node -- explicit Euler on KE, the standard QSS step; its
O(ds) bias folds into the ~2-2.5% QSS budget (R3) at ds ~ 2 m.

Closed lap -- the circuit is periodic, so each sweep wraps (node 0's upstream
neighbour is node N-1) and is repeated until the profile stops changing
(max|dv| < tol): periodic convergence, reported back (Rule 26).

Deploy policy (fixed; for the budget REPORT only, NOT enforced here -- enforcing
the Pontryagin optimum is the collocation's job, section 4c): full MGU-K deploy
wherever the car is on-power and not grip-limited (v below the lateral cap and
not decelerating); zero in grip-limited corners and under braking. solve_qss
returns the resulting deploy power profile so the caller can check it against the
ledger (feasibility flags) -- it does not clip deploy to make the lap feasible.

q_d note -- the drag group is a PARAMETER here. For the first pass it is the
a-priori provisional (QD_BAND centre); the measured top speed then closes q_d^S
analytically at the speed trap (F_drive = F_res at dv/ds = 0) -- the joint drag
fit (Gate-1 step 4), run once this pass confirms the trace shape.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .eom import C_RR_DEFAULT, effective_mass, resistive_force
from .grip import G_STD, apex_speed, max_long_force

V_CEILING_DEFAULT = 120.0   # m/s (432 km/h): clamp for downforce-limited apexes.
                            # Generous, so the real straight cap is set by power +
                            # drag in the forward pass, not by this number.
                            # Exposed knob (Rule 24).
V_FLOOR = 1.0               # m/s: integration floor; keeps dv/ds finite. Callers
                            # seed from v > 0 and corners never stop, so the floor
                            # only guards arithmetic, it is never the lap speed.


@dataclass(frozen=True)
class QSSResult:
    s: np.ndarray            # arc-length mesh, m (uniform, s[0] = 0)
    ds: float                # mesh step, m
    lap_length: float        # closed-lap length, m (s[-1] + ds)
    v1: np.ndarray           # Pass 1 lateral ceiling, m/s (v_ceiling where flat)
    v2: np.ndarray           # after Pass 2 (forward accel), m/s
    v3: np.ndarray           # after Pass 3 (backward brake), m/s
    v: np.ndarray            # min(v1, v2, v3) -- the QSS lap, m/s
    lap_time_s: float        # int ds/v around the loop
    loops_fwd: int           # periodic sweeps to converge (forward)
    loops_bwd: int           # periodic sweeps to converge (backward)
    converged: bool          # both sweeps reached tol within max_loops
    deploy_kw: np.ndarray     # fixed-policy MGU-K DC deploy per node, kW
    deploy_mask: np.ndarray   # bool: on-power and not grip-limited


def build_uniform_grid(lap_length, ds):
    """Uniform periodic mesh on [0, lap_length). s[-1] + ds wraps to 0.

    Returns (s, ds_actual): node count is round(lap_length/ds), and ds_actual is
    lap_length / node_count (the requested ds snapped so the loop closes exactly).
    """
    n = max(2, int(round(lap_length / ds)))
    s = np.linspace(0.0, lap_length, n, endpoint=False)
    return s, float(lap_length / n)


def lateral_ceiling(m, kappa, theta, mu, q_l, v_ceiling=V_CEILING_DEFAULT, g=G_STD):
    """Pass 1: grip-limited apex speed per node, +inf (flat) clamped to v_ceiling."""
    v1 = apex_speed(m, kappa, theta, mu, q_l, g)
    return np.minimum(v1, v_ceiling)


def _forward_sweep(v1, kappa, theta, m, mu, q_l, q_d, drive_force_at, ds,
                   c_rr, g, max_loops, tol):
    """Accel-limited forward profile v2 <= v1 (periodic fixpoint).

    Starts at the lateral ceiling and lowers every node the car cannot reach by
    accelerating from its (already lowered) upstream neighbour -- the standard
    forward envelope. Repeated around the loop until no node drops by more than
    tol; the wrap carries the constraint across the s = 0 seam.
    """
    n = len(v1)
    m_eff = effective_mass(m)
    v = v1.copy()
    for loop in range(max_loops):
        change = 0.0
        for i in range(n):
            j = i - 1                      # i = 0 -> j = -1 == n-1 (wrap upstream)
            v_prev = v[j]
            f_drive = drive_force_at(v_prev, j)
            f_grip = max_long_force(m, v_prev, kappa[j], theta[j], mu, q_l, g)
            f_avail = min(f_drive, f_grip)   # powertrain vs friction-circle long.
            f_res = resistive_force(m, v_prev, theta[j], q_d, q_l, c_rr, g)
            v2sq = v_prev * v_prev + 2.0 * (f_avail - f_res) / m_eff * ds
            v_new = np.sqrt(v2sq) if v2sq > V_FLOOR * V_FLOOR else V_FLOOR
            if v_new < v1[i]:
                pass
            else:
                v_new = v1[i]                # cannot exceed the lateral cap
            if v_new < v[i]:
                change = max(change, v[i] - v_new)
                v[i] = v_new
        if change < tol:
            return v, loop + 1, True
    return v, max_loops, False


def _backward_sweep(v2, kappa, theta, m, mu, q_l, q_d, ds, c_rr, g,
                    max_loops, tol):
    """Brake-limited backward profile v3 <= v2 (periodic fixpoint).

    For each node, the maximum entry speed from which the car can still brake
    down to its downstream neighbour over ds: the tyre's longitudinal grip
    remainder decelerates, drag + grade assist (resistive_force, signed). Lowers
    any node above that, clamped to v2; repeated around the loop to tol.
    """
    n = len(v2)
    m_eff = effective_mass(m)
    v = v2.copy()
    for loop in range(max_loops):
        change = 0.0
        for i in range(n - 1, -1, -1):
            j = (i + 1) % n                  # downstream neighbour (wrap)
            v_down = v[j]
            f_brake = max_long_force(m, v_down, kappa[j], theta[j], mu, q_l, g)
            f_res = resistive_force(m, v_down, theta[j], q_d, q_l, c_rr, g)
            v2sq = v_down * v_down + 2.0 * (f_brake + f_res) / m_eff * ds
            v_new = np.sqrt(v2sq) if v2sq > V_FLOOR * V_FLOOR else V_FLOOR
            if v_new > v2[i]:
                v_new = v2[i]                # cannot exceed the forward profile
            if v_new < v[i]:
                change = max(change, v[i] - v_new)
                v[i] = v_new
        if change < tol:
            return v, loop + 1, True
    return v, max_loops, False


def lap_time_s(s, v, lap_length):
    """Lap time int ds/v, trapezoid on 1/v, closing the loop back to s = 0."""
    inv = 1.0 / np.asarray(v, float)
    s = np.asarray(s, float)
    seg = np.diff(s)
    t = float(np.sum(0.5 * (inv[1:] + inv[:-1]) * seg))
    ds_close = lap_length - s[-1]            # last node -> s = 0 (one mesh step)
    t += 0.5 * (inv[0] + inv[-1]) * ds_close
    return t


def _deploy_report(s, v, v1, deploy_dc_at, grip_margin, decel_tol):
    """Fixed-policy deploy power per node [kW] and its on-power mask.

    Deploying where the car is NOT grip-limited (v below the lateral cap by
    grip_margin) and NOT braking (dv/ds >= -decel_tol): straights and accel/
    hold zones. Zero at apexes and under braking. deploy_dc_at(v, i) -> kW gives
    the regulation deploy cap at that speed (quali = OT-active); None -> zeros.
    """
    v = np.asarray(v, float)
    dvds = np.gradient(v, np.asarray(s, float))
    mask = ((v1 - v) > grip_margin) & (dvds > -decel_tol)
    if deploy_dc_at is None:
        return np.zeros_like(v), mask
    dep = np.array([float(deploy_dc_at(v[i], i)) for i in range(len(v))])
    return np.where(mask, dep, 0.0), mask


def solve_qss(s, kappa, theta, m, mu, q_l, q_d, drive_force_at,
              deploy_dc_at=None, *, v_ceiling=V_CEILING_DEFAULT,
              c_rr=C_RR_DEFAULT, g=G_STD, lap_length=None,
              max_loops=8, tol=1e-3, grip_margin=0.5, decel_tol=1e-3):
    """Fixed-policy three-pass QSS lap on a uniform periodic mesh.

    s, kappa, theta : uniform arc-length mesh and the world on it (SI; theta rad).
    m, mu, q_l, q_d : fitted vehicle (kg, -, kg/m, kg/m). q_d provisional first
                      pass; closed by the drag fit (step 4).
    drive_force_at(v_ms, i) -> N  : powertrain wheel force at node i, speed v
                      (closure over gearsel + powertrain + loaded rulebook; keeps
                      this kernel rulebook-free, Rule 23).
    deploy_dc_at(v_ms, i) -> kW   : regulation MGU-K DC deploy cap at node i,
                      speed v (quali OT-active); optional, for the budget report.
    Returns QSSResult. Raises ValueError if a sweep fails to converge (surfaces a
    bad mesh / knob rather than returning a silent non-lap, Rule 12/26).
    """
    s = np.asarray(s, float)
    kappa = np.asarray(kappa, float)
    theta = np.asarray(theta, float)
    ds = float(s[1] - s[0])
    if lap_length is None:
        lap_length = float(s[-1] + ds)

    v1 = lateral_ceiling(m, kappa, theta, mu, q_l, v_ceiling, g)
    v2, lf, cf = _forward_sweep(v1, kappa, theta, m, mu, q_l, q_d,
                                drive_force_at, ds, c_rr, g, max_loops, tol)
    v3, lb, cb = _backward_sweep(v2, kappa, theta, m, mu, q_l, q_d, ds,
                                 c_rr, g, max_loops, tol)
    v = np.minimum(np.minimum(v1, v2), v3)   # == v3 after convergence; explicit
    converged = bool(cf and cb)
    if not converged:
        raise ValueError(
            f"QSS sweeps did not converge in max_loops={max_loops} "
            f"(forward converged={cf} in {lf}, backward converged={cb} in {lb}); "
            f"raise max_loops or check the mesh/knobs.")

    t = lap_time_s(s, v, lap_length)
    deploy_kw, mask = _deploy_report(s, v, v1, deploy_dc_at, grip_margin, decel_tol)

    return QSSResult(s=s, ds=ds, lap_length=lap_length, v1=v1, v2=v2, v3=v3, v=v,
                     lap_time_s=t, loops_fwd=lf, loops_bwd=lb, converged=converged,
                     deploy_kw=deploy_kw, deploy_mask=mask)