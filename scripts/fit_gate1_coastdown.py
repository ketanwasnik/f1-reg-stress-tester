# scripts/fit_gate1_coastdown.py
"""Gate 1, step 4 (Fork 1): close q_d by a deploy-free coast-down slope fit.

On a flying lap the brief throttle-off / brake-off lifts before braking are the
only deploy-free windows. The coast EOM there is

    m_eff*v*dv/ds = -(q_d*v^2 + c_rr*N + m*g*sin(th)),  N = m*g*cos(th) + q_l*v^2

An F1 coast is NOT drag-only: engine overrun braking (C5.12.3 min-torque) and any
MGU-K harvest retard the car. Both are ~constant force in a fixed gear, so fitting
the SLOPE of grade-corrected decel force vs v^2 puts them in the INTERCEPT and
leaves q_d (the slope minus c_rr*q_l) robust to them. The intercept is reported as
the mean overrun+harvest force -- a crazy value flags a contaminated coast.

Payoff: q_d here is deploy-free, so the deploy the car MUST have run to hold the
measured top speed falls straight out -- resolving A2 (OT-active vs not-active
quali deploy) empirically.

Reuses the VALIDATED Gate-1 build via plot_gate1_qss (one source of truth).
Runs on the user's device (OpenF1 reachable there, not from the sandbox).

Figure A (validation) : grade-corrected coast decel force vs v^2, points + slope.
Figure B (engineering): implied MGU-K DC deploy over the main straight vs the two
                        candidate reg curves (overtake_inactive / overtake_active)
                        -- which curve the points lie on IS the A2 answer.

Run:  .venv\\Scripts\\python scripts\\fit_gate1_coastdown.py
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from plot_gate1_qss import (  # noqa: E402
    YEAR, COUNTRY, SESSION, RULE_VERSION, ETA_TH,
    build_world, fit_grip, build_gears, make_closures, held_value_mask,
)

from stresstest.physics import powertrain as pt                    # noqa: E402
from stresstest.physics.eom import C_RR_DEFAULT, resistive_force   # noqa: E402
from stresstest.physics.grip import G_STD                          # noqa: E402
from stresstest.physics.gearsel import engine_speed_geared         # noqa: E402
from stresstest.physics.mass import min_mass                        # noqa: E402
from stresstest.rulebook.loader import load_rulebook                # noqa: E402
from stresstest.world.align import align_car_data                   # noqa: E402
from stresstest.world.openf1 import load_car_data, load_fastest_lap_xy  # noqa: E402

HERE = Path(__file__).resolve().parent

# --- pre-registered (Rule 25) --------------------------------------------------
QD_APRIORI = 0.73
QD_BAND = (0.60, 0.85)
INTERCEPT_BAND = (-200.0, 1500.0)   # N, engine overrun + harvest lump
R2_MIN = 0.60
N_COAST_MIN = 12
# coast-window knobs (Rule 24)
THR_MAX = 2.0           # throttle <= this (0-100) == off
BRK_MAX = 2.0           # brake <= this == off
V_FLOOR = 55.0          # m/s; stay drag-dominated, out of slow corners
KAPPA_MAX = 2.5e-3      # 1/m; |kappa| <= this == effectively straight (R >= 400 m)
# A2 verdict tolerance
DEPLOY_MATCH_KW = 40.0
STRAIGHT_PAD_M = 300.0  # main-straight window for Figure B


def coast_samples(aligned, bad, kappa_on_raw, s_raw, theta_raw):
    """Pool deploy-free coast points lap-wide: (v, dvds, theta) per sample.

    Consecutive throttle-off / brake-off / high-v / near-straight runs; dv/ds by
    np.gradient within each run; keep only decelerating samples (dv/ds < 0).
    """
    thr = np.asarray(aligned.throttle, float)
    brk = np.asarray(aligned.brake, float)
    v = np.asarray(aligned.speed, float)
    s = np.asarray(aligned.s, float)
    kap = np.interp(s, s_raw, kappa_on_raw)
    th = np.interp(s, s_raw, theta_raw)
    ok = ((~bad) & (thr <= THR_MAX) & (brk <= BRK_MAX)
          & (v >= V_FLOOR) & (np.abs(kap) <= KAPPA_MAX))

    vv, dd, tt, runs = [], [], [], []
    i, n = 0, len(ok)
    while i < n:
        if not ok[i]:
            i += 1
            continue
        j = i + 1
        while j < n and ok[j]:
            j += 1
        if j - i >= 2:
            sr, vr, tr = s[i:j], v[i:j], th[i:j]
            dvds = np.gradient(vr, sr)
            keep = dvds < 0.0
            vv.extend(vr[keep]); dd.extend(dvds[keep]); tt.extend(tr[keep])
            runs.append((float(sr[0]), float(sr[-1]), int(keep.sum())))
        i = j
    return np.array(vv), np.array(dd), np.array(tt), runs


def main():
    trace = load_fastest_lap_xy(YEAR, COUNTRY, SESSION)
    car = load_car_data(YEAR, COUNTRY, SESSION)
    rb = load_rulebook(RULE_VERSION)

    m = min_mass("qualifying")
    world = build_world(trace)
    aligned = align_car_data(trace, car)
    bad = held_value_mask(aligned.speed)
    grip = fit_grip(world, aligned, m)
    sched, _ = build_gears(car, trace)
    drive_force_at, _ = make_closures(rb, sched)
    q_l_c = grip.q_l

    # rulebook pieces for ICE power + both candidate deploy curves
    fuel_curve = rb.values["C5.2.4"].value
    fuel_ceil = rb.values["C5.2.3"].value["fuel_energy_flow_max"]
    ers_cap = rb.values["C5.2.7"].value
    curve_inactive = rb.values["C5.2.8"].value["overtake_inactive"]
    curve_active = rb.values["C5.2.8"].value["overtake_active"]
    eta_dt, eff = pt.ETA_DT_DEFAULT, pt.EFF_CORR_C5_2_21

    def p_ice_at(v_ms):
        _, N = engine_speed_geared(sched, v_ms)
        return pt.ice_power(N, fuel_curve, fuel_ceil, eta_th=ETA_TH)

    def implied_pk_dc(v_ms, dvds, theta, q_d):
        """MGU-K DC [kW] the car must run for this (v, dv/ds) given q_d."""
        f_res = resistive_force(m, v_ms, theta, q_d, q_l_c)
        f_drive = f_res + m * v_ms * dvds
        p_wheel = f_drive * v_ms
        return (p_wheel / eta_dt - p_ice_at(v_ms)) / (eff * 1.0e3)

    # --- coast-down slope fit --------------------------------------------------
    v_c, dvds_c, th_c, runs = coast_samples(
        aligned, bad, world["kappa_on_raw"], world["s_raw"], world["theta_raw"])
    n_coast = len(v_c)

    q_d = r2 = intercept = slope = np.nan
    if n_coast >= 2:
        # y = -m v dv/ds - c_rr m g cos(th) - m g sin(th)  (grade/static removed)
        decel_force = -m * v_c * dvds_c
        y = decel_force - C_RR_DEFAULT * m * G_STD * np.cos(th_c) - m * G_STD * np.sin(th_c)
        x = v_c ** 2
        slope, intercept = np.polyfit(x, y, 1)
        yhat = slope * x + intercept
        ss_res = float(np.sum((y - yhat) ** 2))
        ss_tot = float(np.sum((y - y.mean()) ** 2))
        r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else np.nan
        q_d = float(slope - C_RR_DEFAULT * q_l_c)   # remove downforce-rolling v^2 term

    # q_l^S sensitivity on q_d: exactly -c_rr * delta(q_l) (q_l is in the slope)
    qd_qls_lo = q_d - C_RR_DEFAULT * (0.6 - 1.0) * q_l_c   # if true q_l^S = 0.6 q_l^C

    # --- A2 verdict: implied deploy at the measured trap (dv/ds ~ 0) ------------
    thr = np.asarray(aligned.throttle, float); brk = np.asarray(aligned.brake, float)
    onp = (~bad) & (thr >= 98.0) & (brk <= BRK_MAX)
    v_meas = np.asarray(aligned.speed, float)
    s_meas = np.asarray(aligned.s, float)
    i_t = int(np.argmax(np.where(onp, v_meas, -np.inf)))
    s_star, v_star = float(s_meas[i_t]), float(v_meas[i_t])
    th_star = float(np.interp(s_star, world["s_raw"], world["theta_raw"]))
    pk_trap = float(implied_pk_dc(v_star, 0.0, th_star, q_d)) if np.isfinite(q_d) else np.nan
    pk_inactive = float(pt.mguk_deploy_dc(v_star * 3.6, curve_inactive, ers_cap))
    pk_active = float(pt.mguk_deploy_dc(v_star * 3.6, curve_active, ers_cap))
    a2 = "inactive" if abs(pk_trap - pk_inactive) <= DEPLOY_MATCH_KW else (
         "active" if abs(pk_trap - pk_active) <= DEPLOY_MATCH_KW else "neither")

    # --- booleans (Rule 12) ----------------------------------------------------
    b_n = n_coast >= N_COAST_MIN
    b_band = np.isfinite(q_d) and QD_BAND[0] <= q_d <= QD_BAND[1]
    b_int = np.isfinite(intercept) and INTERCEPT_BAND[0] <= intercept <= INTERCEPT_BAND[1]
    b_r2 = np.isfinite(r2) and r2 >= R2_MIN
    b_decel = bool(np.all(dvds_c < 0)) if n_coast else False
    b_a2 = a2 in ("inactive", "active")

    # --- report ----------------------------------------------------------------
    print(f"=== Gate-1 step 4 Fork 1: coast-down drag fit  [{RULE_VERSION}] ===")
    print(f"a-priori: q_d ~ {QD_APRIORI:.2f}  band {QD_BAND}")
    print(f"grip (live): mu={grip.mu:.3f}  q_l^C={q_l_c:.3f} kg/m")
    print(f"coast windows (s0, s1, kept): {runs}")
    print(f"pooled coast samples: n_coast = {n_coast}")
    if n_coast >= 2:
        print(f"slope = {slope:.5f}  intercept = {intercept:+.1f} N  R^2 = {r2:.3f}")
        print(f">>> q_d (coast) = {q_d:.4f} kg/m   (C_dA ~ {2*q_d/1.2:.2f} m^2 @ rho=1.2)")
        print(f"    q_l^S sens: q_d(q_l^S=0.6 q_l^C) = {qd_qls_lo:.4f}  "
              f"(shift {qd_qls_lo - q_d:+.4f}, = -c_rr*dq_l)")
        print(f"    intercept (mean overrun+harvest force) = {intercept:+.0f} N")
    print(f"A2 trap: s*={s_star:.1f} m  v*={v_star*3.6:.1f} km/h  theta*={np.degrees(th_star):+.2f} deg")
    print(f"    implied MGU-K DC to hold v* = {pk_trap:.0f} kW")
    print(f"    reg curves at v*:  inactive = {pk_inactive:.0f} kW   active = {pk_active:.0f} kW")
    print(f"    >>> A2 verdict: quali deploy = {a2.upper()}")
    print("booleans:")
    for name, ok in [("n_coast>=12", b_n), ("q_d_in_band", b_band),
                     ("intercept_physical", b_int), ("r2>=0.6", b_r2),
                     ("all_decel", b_decel), ("A2_matches_a_curve", b_a2)]:
        print(f"    [{'PASS' if ok else 'FAIL'}] {name}")
    if n_coast < N_COAST_MIN:
        print("\n*** THIN COAST DATA -> fall back to Fork 2 (resolve A2 by TR, "
              "re-run the top-speed trap under the not-active deploy curve). ***")

    # --- Figure A: coast decel force vs v^2 (validation) -----------------------
    figA, axA = plt.subplots(figsize=(7.0, 4.4))
    if n_coast >= 2:
        xg = np.linspace(x.min(), x.max(), 100)
        axA.plot(x, y, "o", ms=4, label="coast samples (grade-corrected)")
        axA.plot(xg, slope * xg + intercept, "-",
                 label=f"fit: slope={slope:.4f} -> q_d={q_d:.3f}")
    axA.set_xlabel("v^2 [m^2/s^2]")
    axA.set_ylabel("-m v dv/ds - static roll - grade  [N]")
    axA.set_title(f"Coast-down drag fit  [{RULE_VERSION}]  (engine brake -> intercept)")
    axA.legend(fontsize=8); axA.grid(True, alpha=0.3)
    figA.tight_layout()
    figA.savefig(HERE / "fit_gate1_coastdown_A_slope.png", dpi=140)

    # --- Figure B: implied deploy over the main straight vs reg curves ----------
    sw = onp & (s_meas >= s_star - STRAIGHT_PAD_M) & (s_meas <= s_star + STRAIGHT_PAD_M)
    figB, axB = plt.subplots(figsize=(7.6, 4.4))
    if sw.sum() >= 4 and np.isfinite(q_d):
        ss, vs = s_meas[sw], v_meas[sw]
        order = np.argsort(ss); ss, vs = ss[order], vs[order]
        cf = np.polyfit(ss, vs, 3)                 # smooth v(s) -> analytic dv/ds
        dvds_s = np.polyval(np.polyder(cf), ss)
        th_s = np.interp(ss, world["s_raw"], world["theta_raw"])
        pk_imp = np.array([implied_pk_dc(vi, di, ti, q_d)
                           for vi, di, ti in zip(vs, dvds_s, th_s)])
        axB.plot(vs * 3.6, pk_imp, "o", ms=4, label="implied MGU-K DC (from q_d coast)")
    vg = np.linspace(V_FLOOR, max(95.0, v_star + 2.0), 200)
    axB.plot(vg * 3.6, pt.mguk_deploy_dc(vg * 3.6, curve_inactive, ers_cap),
             label="C5.2.8 i  overtake_inactive (1800-5v)")
    axB.plot(vg * 3.6, pt.mguk_deploy_dc(vg * 3.6, curve_active, ers_cap),
             label="C5.2.8 ii overtake_active (7100-20v, cap 350)")
    axB.axvline(v_star * 3.6, color="k", ls=":", lw=1, label=f"v* = {v_star*3.6:.0f} km/h")
    axB.set_xlabel("car speed [km/h]"); axB.set_ylabel("MGU-K DC power [kW]")
    axB.set_title("Implied quali deploy vs reg curves -- the A2 answer")
    axB.legend(fontsize=8); axB.grid(True, alpha=0.3)
    figB.tight_layout()
    figB.savefig(HERE / "fit_gate1_coastdown_B_deploy.png", dpi=140)

    print("\nsaved: fit_gate1_coastdown_A_slope.png, fit_gate1_coastdown_B_deploy.png")


if __name__ == "__main__":
    main()