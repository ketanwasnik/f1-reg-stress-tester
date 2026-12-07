"""Flat-out index (D-B, hazard H2; decision 31 (a) + (b)): where a legal lap is not
flat out, and what energy management costs it in lap time.

Pure functions only (Rule 3: no I/O, no print, no plot). SI units unless stated
(P_k in kW, as in the collocation kernel).

Derivation (decision 31; references in brackets):

1. Where a lap SHOULD be flat out. Per node of a solved lap (v, F_x, P_k):
     friction use  u = sqrt(F_x^2 + (m v^2 kappa)^2) / (mu N),
                   N = m g cos(theta) + q_l v^2
   -- the kernel's own C5 friction circle (collocation._grip_sq_margin; Milliken &
   Milliken, RCVD Ch.2; N as grip.normal_load, Gillespie Ch.1 / Katz). Each node is
   exactly one of
     BRAKE  F_x < 0
     GRIP   F_x >= 0 and u >= 1 - tol_g           (speed set by the tyre)
     Omega_P (power-limited) otherwise             (speed set by power)
   -- the QSS critical-point split (Brayshaw & Harrison 2005, Proc. IMechE D
   219(6)). Only on Omega_P can "flat out" be judged.

2. What "flat" means, against the LEGAL ceiling (decision 31: a tapered cap of 0
   counts as flat; the index measures energy management, not the deploy curve).
   The kernel pins P_ice at P_ice,max(v) and carries the throttle in the
   inequality F_x <= F_avail (C3), so on Omega_P:
     F_avail = eta_dt (P_ice,max(v) + 1e3 P_k,mech) / v,
     P_k,mech = c P_k - (1/c - c) softplus(-P_k)        (collocation._drive_force)
     P_ceil  = min(deploy_cap(v), C5.2.7 cap, torque cap(v))
   and
     LIFT   F_x < (1 - tol_f) F_avail              (not using the force available)
     SUPER  on the force ceiling, P_k < -tol_p     (harvesting at full throttle)
     PART   on the force ceiling, -tol_p <= P_k < P_ceil - tol_p
     FLAT   on the force ceiling, P_k >= P_ceil - tol_p
   with ONE tolerance on one scale: tol_p(v) = tol_f (P_ice,max(v)/1e3 + P_ceil(v))
   [kW], i.e. "on the ceiling" means within tol_f of the total propulsive power for
   both the force and the deploy (about 3.5 kW at tol_f = 0.5 %).
   PART is expected, not an artefact: the optimal deploy is bang-singular, interior
   on singular arcs where energy is rationed (Limebeer, Perantoni & Rao, Int. J.
   Control 87(10) 2014; Bryson & Ho 1975).

3. Shares over Omega_P, by distance and by time (primary):
     f_c = sum_{c} h / sum_{Omega_P} h,   f_c^t = sum_{c} h/v / sum_{Omega_P} h/v
   on a uniform periodic mesh (node N duplicates node 0 and is dropped).

4. Time cost of energy management: dT_EM = T_ref(set, cap) - T_free(set), T_free
   the same OCP with the C5.2.9 window and the C5.2.10 cap made slack (shown slack,
   not assumed: relaxed_ok). T is the t state (lap_time_s), not J_reg.

Tolerances are knobs (Rule 24), disclosed and checked by sensitivity() (x0.5 and
x2). Basis (sandbox, synthetic 800 m lap, 27 Nov 2026 kernel): the eps switching
penalty holds P_k ~0.8 kW under a SLOPED cap and ramps it over ~1 node before a
brake point (2.65 kW short on an energy-free lap). A deploy tolerance inside that
floor classifies the regulariser, not the lap; x0.2 sweeps reach into it. The
index resolution is therefore MEASURED: RES_F_eff = max(RES_F, worst S1).
ramp_ok() is the structural V1 test: on an energy-free lap every non-FLAT
power-limited node must be a regulariser ramp next to a brake / grip node.

5. v20 classifier fixes (decisions 51-53, registered before the run).
   Decision 51 (a), grip at the downstream midpoint. The kernel enforces C5 at the
   Hermite-Simpson midpoints as well as the nodes (collocation, "midpoint grip"),
   with the midpoint speed taken from the cubic, not the chord:
     v_m,k = (v_k + v_k+1)/2 + (h/8)(v'_k - v'_k+1),
     v' = (F_x - F_res)/(m_eff v),  F_res = q_d v^2 + c_rr N + m g sin(theta)
   (collocation._node_rhs; Betts 2010, Practical Methods for Optimal Control,
   2nd ed., sec. 4.6, Hermite-Simpson separated form). dv_m,k/dF_x,k = h/(8 m_eff
   v_k) > 0 and dv_m,k-1/dF_x,k < 0: drive at node k raises the speed of the
   midpoint AFTER it only. So node k is grip-limited if u_k >= 1 - tol_g OR
   u_m,k >= 1 - tol_g, with u_m,k from v_m,k, the stored midpoint force F_xm,k and
   the averaged kappa / theta (as the kernel). Node N duplicates node 0 and takes
   midpoint 0. midpoint_use() is the numpy twin; classify(u_mid=...) applies it.
   Decision 52 (a), LIFT ramp. ramp_ok() excuses LIFT exactly as PART: within
   n_ramp nodes (periodic) of a BRAKE / GRIP node. SUPER is never excused. A real
   lift-and-coast arc is far longer than n_ramp nodes, so its interior still fails.
   The rule applies to V1 on energy-free laps only; reference shares keep raw LIFT.
   Decision 53 (c), the ramp floor sets the resolution. ramp_floor() is the time
   share of Omega_P that ramp_ok() excuses; the index resolution becomes
   RES_F_eff = max(RES_F, worst S1, worst free-lap ramp floor).
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from ..physics.grip import G_STD

BRAKE, GRIP, LIFT, SUPER, PART, FLAT = range(6)
CLASS_NAMES = ("brake", "grip", "lift", "super", "part", "flat")
OMEGA_P = (LIFT, SUPER, PART, FLAT)          # the power-limited classes

# Resolutions (DERIVED, decision 31). RES_F: a share is read to 2 percentage
# points; checked, not assumed (start-to-start and sensitivity checks).
# RES_T: dT_EM differences two best-of-K laps, each sigma = dT/2 = 12.45 ms
# (decision 27): sigma_diff = sigma sqrt(2) = 17.6 ms, RES_T = 2 sigma_diff.
RES_F = 0.02
SIGMA_LAP_S = 0.01245
RES_T_S = 2.0 * SIGMA_LAP_S * np.sqrt(2.0)


@dataclass(frozen=True)
class Tol:
    """Class-boundary tolerances (decision 31; Rule 24 knobs).
    g     friction use: GRIP if u >= 1 - g. IPOPT feasibility (~1e-8) is far
          below; the real edge is near-active grip at corner exits.
    f     on-the-ceiling tolerance, a fraction of the total propulsive power:
          LIFT if F_x < (1 - f) F_avail; PART if P_k < P_ceil - f (P_ice,max/1e3 +
          P_ceil). P_ice,max is the solver's own b-spline and the MGU-K caps its
          linear interpolants (np.interp reproduces them exactly), so only solver
          tolerance and the eps regulariser sit under it (module docstring)."""
    g: float = 0.005
    f: float = 0.005

    def scaled(self, k):
        return Tol(self.g * k, self.f * k)

    def p_kw(self, p_ice_max_w, p_ceil_kw):
        return self.f * (np.asarray(p_ice_max_w, float) / 1e3
                         + np.maximum(np.asarray(p_ceil_kw, float), 0.0))


def softplus(x, beta=1.5):
    """numpy twin of collocation._softplus (beta in kW^-1), overflow-safe."""
    x = np.asarray(x, float)
    return np.logaddexp(0.0, beta * x) / beta


def drive_force_avail(v, p_ice_max_w, p_k_kw, eta_dt, eff_corr):
    """The C3 ceiling F_avail [N]: numpy twin of collocation._drive_force."""
    p_mech = eff_corr * p_k_kw - (1.0 / eff_corr - eff_corr) * softplus(-p_k_kw)
    return eta_dt * (p_ice_max_w + p_mech * 1.0e3) / v


def friction_use(v, f_x, kappa, theta, m, mu, q_l, g=G_STD):
    """u = sqrt(F_x^2 + F_y^2) / (mu N), F_y = m v^2 |kappa|."""
    n = m * g * np.cos(theta) + q_l * v * v
    return np.hypot(f_x, m * v * v * np.abs(kappa)) / (mu * n)


def node_dvds(v, f_x, theta, *, m, m_eff, q_d, q_l, c_rr, g=G_STD):
    """dv/ds per node [1/m]: numpy twin of collocation._node_rhs[0]."""
    v, f_x, theta = (np.asarray(a, float) for a in (v, f_x, theta))
    n = m * g * np.cos(theta) + q_l * v * v
    f_res = q_d * v * v + c_rr * n + m * g * np.sin(theta)
    return (f_x - f_res) / (m_eff * v)


def midpoint_speed(v, f_x, theta, h, *, m, m_eff, q_d, q_l, c_rr, g=G_STD):
    """Hermite-Simpson midpoint speed of each interval (N values from the N + 1
    nodes): the kernel's own cubic, not the chord (decision 51)."""
    v = np.asarray(v, float)
    dv = node_dvds(v, f_x, theta, m=m, m_eff=m_eff, q_d=q_d, q_l=q_l, c_rr=c_rr, g=g)
    return 0.5 * (v[:-1] + v[1:]) + (h / 8.0) * (dv[:-1] - dv[1:])


def midpoint_use(v, f_x, f_xm, kappa, theta, h, *, m, mu, q_l, m_eff, q_d, c_rr,
                 g=G_STD):
    """Friction use at each interval midpoint (N values), as the kernel enforces it:
    v_m from the cubic, F_xm the midpoint control, kappa and theta averaged."""
    kappa, theta = np.asarray(kappa, float), np.asarray(theta, float)
    vm = midpoint_speed(v, f_x, theta, h, m=m, m_eff=m_eff, q_d=q_d, q_l=q_l,
                        c_rr=c_rr, g=g)
    km = 0.5 * (kappa[:-1] + kappa[1:])
    thm = 0.5 * (theta[:-1] + theta[1:])
    return friction_use(vm, np.asarray(f_xm, float), km, thm, m, mu, q_l, g)


def classify(v, f_x, p_k_kw, kappa, theta, *, m, mu, q_l, p_ice_max_w, p_ceil_kw,
             eta_dt, eff_corr, tol=Tol(), g=G_STD, u_mid=None):
    """Class code per node (BRAKE .. FLAT). p_ice_max_w and p_ceil_kw are the
    ceilings evaluated at v (arrays), so this stays table-free. u_mid: friction use
    at the N interval midpoints of the N + 1 periodic nodes (midpoint_use); node k
    is also GRIP when its downstream midpoint k is (decision 51). None: node-only
    (the v19 classifier)."""
    v, f_x, p_k = (np.asarray(a, float) for a in (v, f_x, p_k_kw))
    u = friction_use(v, f_x, kappa, theta, m, mu, q_l, g)
    grip = u >= 1.0 - tol.g
    if u_mid is not None:
        um = np.asarray(u_mid, float)
        if um.shape != (v.size - 1,):
            raise ValueError("u_mid needs one value per interval (N for N + 1 nodes)")
        grip = grip | (np.append(um, um[0]) >= 1.0 - tol.g)
    f_av = drive_force_avail(v, np.asarray(p_ice_max_w, float), p_k, eta_dt, eff_corr)
    out = np.full(v.shape, FLAT, dtype=int)
    on_ceiling = f_x >= (1.0 - tol.f) * f_av
    p_ceil = np.asarray(p_ceil_kw, float)
    dp = tol.p_kw(p_ice_max_w, p_ceil)
    out[on_ceiling & (p_k < p_ceil - dp)] = PART
    out[on_ceiling & (p_k < -dp)] = SUPER
    out[~on_ceiling] = LIFT
    out[grip] = GRIP
    out[f_x < 0.0] = BRAKE
    return out


def periodic_weights(s, v):
    """Distance and time weights per node of a uniform periodic mesh (s[0]..s[N],
    node N == node 0 dropped). Returns (keep slice length N, w_ds, w_dt)."""
    s = np.asarray(s, float)
    h = np.diff(s)
    if not np.allclose(h, h[0], rtol=1e-9, atol=1e-9):
        raise ValueError("flatout needs a uniform mesh")
    n = len(s) - 1
    w_ds = np.full(n, h[0])
    return n, w_ds, w_ds / np.asarray(v, float)[:n]


def shares(codes, s, v):
    """{'dist': {class: share}, 'time': {...}, 'omega_m': m, 'omega_s': s} over
    Omega_P, plus the lap-level fractions of every class ('lap_dist')."""
    n, w_ds, w_dt = periodic_weights(s, v)
    c = np.asarray(codes)[:n]
    om = np.isin(c, OMEGA_P)
    tot_d, tot_t = w_ds[om].sum(), w_dt[om].sum()
    if tot_d <= 0.0:
        raise ValueError("no power-limited distance: the index is undefined")
    out = {"dist": {}, "time": {}, "lap_dist": {},
           "omega_m": float(tot_d), "omega_s": float(tot_t)}
    for k, name in enumerate(CLASS_NAMES):
        sel = c == k
        out["lap_dist"][name] = float(w_ds[sel].sum() / w_ds.sum())
        if k in OMEGA_P:
            out["dist"][name] = float(w_ds[sel].sum() / tot_d)
            out["time"][name] = float(w_dt[sel].sum() / tot_t)
    return out


def partition_ok(sh, tol=1e-9):
    """C1: the Omega_P shares sum to 1 (both weightings)."""
    return all(abs(sum(sh[w].values()) - 1.0) <= tol for w in ("dist", "time"))


def sensitivity(lap_args, tol=Tol(), scales=(0.5, 2.0)):
    """S1: largest change of any Omega_P time share when every tolerance is scaled
    by each factor. lap_args: classify() kwargs plus 's'. Returns (max |dshare|,
    {scale: shares})."""
    a = dict(lap_args)
    s = a.pop("s")
    base = shares(classify(**a, tol=tol), s, a["v"])
    worst, per = 0.0, {}
    for k in scales:
        sh = shares(classify(**a, tol=tol.scaled(k)), s, a["v"])
        per[k] = sh
        worst = max(worst, max(abs(sh["time"][n] - base["time"][n])
                               for n in base["time"]))
    return worst, per


def _trim(codes):
    c = np.asarray(codes)
    n = len(c) - 1 if len(c) > 1 and c[-1] == c[0] else len(c)
    return c[:n]


def _excused(c, n_ramp):
    """LIFT / PART within n_ramp nodes (periodic) of a BRAKE / GRIP node, on codes
    already reduced to the N distinct nodes."""
    edge = np.isin(c, (BRAKE, GRIP))
    near = np.zeros(len(c), bool)
    for k in range(-n_ramp, n_ramp + 1):
        near |= np.roll(edge, k)
    return np.isin(c, (LIFT, PART)) & near


def ramp_mask(codes, n_ramp=2):
    """The nodes V1 excuses: LIFT or PART within n_ramp nodes (periodic) of a BRAKE
    or GRIP node (decision 52: LIFT as PART). Array over the trimmed codes."""
    return _excused(_trim(codes), n_ramp)


def ramp_ok(codes, n_ramp=2):
    """V1 (structural): on an energy-free lap there is no SUPER, and every LIFT and
    PART node lies within n_ramp nodes (periodic) of a BRAKE or GRIP node, i.e. it is
    the ramp at a switch, not energy management (decision 52). Returns (ok, the
    indices of the nodes NOT excused)."""
    c = _trim(codes)
    bad = np.flatnonzero((c == SUPER) | (np.isin(c, (LIFT, PART)) & ~_excused(c, n_ramp)))
    return bad.size == 0, bad


def ramp_floor(codes, s, v, n_ramp=2):
    """Time share of Omega_P that ramp_ok excuses (decision 53: it enters RES_F_eff).
    codes on the N + 1 periodic nodes (node N dropped by the weights)."""
    n, _, w_dt = periodic_weights(s, v)
    c = np.asarray(codes)[:n]
    om = np.isin(c, OMEGA_P)
    tot = w_dt[om].sum()
    if tot <= 0.0:
        raise ValueError("no power-limited distance: the index is undefined")
    return float(w_dt[_excused(c, n_ramp)].sum() / tot)


def dt_em(t_ref_s, t_free_s):
    """Time cost of energy management [s] (decision 31 (b))."""
    return float(t_ref_s) - float(t_free_s)


def relaxed_ok(e_mj, shadow_s_per_mj, e_margin_mj=0.5, shadow_eps=1e-3):
    """C3: the energy-free lap really is free: the store never nears empty and the
    recharge cap's shadow price is ~0."""
    return bool(np.min(e_mj) > e_margin_mj and abs(shadow_s_per_mj) < shadow_eps)


def attribution(x_base, x_full, x_rungs):
    """Single-rule ladder on any scalar (as ladder_w8): Delta_i = x(rung_i) - x(base),
    Delta = x(full) - x(base), I = Delta - sum Delta_i."""
    d = {k: x - x_base for k, x in x_rungs.items()}
    total = x_full - x_base
    return {"delta": total, "rungs": d, "interaction": total - sum(d.values())}