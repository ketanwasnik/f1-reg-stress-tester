# scripts/fit_gate1_drag.py
"""Gate 1, step 4: close the Straight-Mode drag coefficient q_d^S.

Single-point trap equilibrium on the clean 2026 Suzuka Q straight. At a speed
extremum (dv/ds = 0, v != 0) the inertia term of the longitudinal EOM vanishes,
so F_drive(v*) = F_res(v*) exactly and q_d^S closes in one line -- independent of
m_eff and of the ds KE-step (it is a pointwise balance, not an integration).

    q_d^S = [ F_drive(v*) - c_rr*m*g*cos(th*) - c_rr*q_l^S*v*^2 - m*g*sin(th*) ] / v*^2

Reuses the VALIDATED Gate-1 world/grip/gear/closure build by importing it from
plot_gate1_qss (one source of truth). Runs on the user's device (OpenF1 reachable
there, not from the sandbox).

Figure A (validation) : F_drive(v) and F_res(v; q_d^S) vs v -- they cross at v*.
Figure B (engineering): main-straight v(s), three-pass before (q_d=0.75) and after
                        (q_d^S), over measured -- does the one-point coefficient
                        bring the WHOLE straight onto measured, not just v*.

Run:  .venv\\Scripts\\python scripts\\fit_gate1_drag.py
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# -- one source of truth: the validated Gate-1 driver (import-safe; main() guarded)
sys.path.insert(0, str(Path(__file__).resolve().parent))
from plot_gate1_qss import (  # noqa: E402
    YEAR, COUNTRY, SESSION, RULE_VERSION, DS_MESH, Q_D_PROVISIONAL,
    build_world, fit_grip, build_gears, make_closures, held_value_mask, resample,
)

from stresstest.physics.eom import C_RR_DEFAULT, resistive_force  # noqa: E402
from stresstest.physics.grip import G_STD                          # noqa: E402
from stresstest.physics import qss                                 # noqa: E402
from stresstest.physics.mass import min_mass                        # noqa: E402
from stresstest.rulebook.loader import load_rulebook                # noqa: E402
from stresstest.world.align import align_car_data                   # noqa: E402
from stresstest.world.openf1 import load_car_data, load_fastest_lap_xy  # noqa: E402

HERE = Path(__file__).resolve().parent

# --- pre-registered (Rule 25) --------------------------------------------------
QD_APRIORI = 0.80
QD_ACCEPT = (0.78, 0.82)
QLS_RATIOS = (1.0, 0.8, 0.6)       # q_l^S / q_l^C sweep; 1.0 = hold = Corner-Mode
QLS_SLOPE_EXPECTED = -C_RR_DEFAULT  # dq_d^S/dq_l^S is exactly -c_rr
ONPOWER_THR = 95.0                  # throttle >= this (0-100) at a flat-out trap
ONPOWER_BRK = 5.0                   # brake <= this
DVDS_TOL = 0.02                     # |dv/ds| [1/s] at a genuine extremum (2 m cell)
CROSSCHECK_SPREAD = 0.03            # other straights' implied q_d within this of head
STRAIGHT_PAD_M = 250.0             # +/- window around the trap for Figure B


def local_dvds(s, v, s_star, half=20.0):
    """Central dv/ds [1/s] over +/- half metres around s_star (held-value clean v)."""
    lo, hi = s_star - half, s_star + half
    m = (s >= lo) & (s <= hi)
    if m.sum() < 3:
        return np.nan
    p = np.polyfit(s[m], v[m], 1)
    return float(p[0])


def pick_trap(aligned, bad):
    """Clean, on-power global speed-max -> (idx, s*, v*). Excludes held runs."""
    thr = np.asarray(aligned.throttle, float)
    brk = np.asarray(aligned.brake, float)
    ok = (~bad) & (thr >= ONPOWER_THR) & (brk <= ONPOWER_BRK)
    if not ok.any():                      # fall back to clean-only if channels sparse
        ok = ~bad
    v = np.where(ok, aligned.speed, -np.inf)
    i = int(np.argmax(v))
    return i, float(aligned.s[i]), float(aligned.speed[i])


def crosscheck_traps(aligned, bad, theta_of_s, drive_force_at, m, q_l_s, s_star,
                     min_gap=300.0, top_frac=0.985):
    """q_d implied at other clean on-power near-peak points, >= min_gap from s*.

    Local maxima of clean speed above top_frac * v_global, each solved the same
    way. Returned as a spread, never averaged into the headline (Rule 22 spirit).
    """
    thr = np.asarray(aligned.throttle, float)
    brk = np.asarray(aligned.brake, float)
    ok = (~bad) & (thr >= ONPOWER_THR) & (brk <= ONPOWER_BRK)
    v = np.asarray(aligned.speed, float)
    s = np.asarray(aligned.s, float)
    vmax = v[ok].max() if ok.any() else v.max()
    out = []
    for i in range(1, len(v) - 1):
        if not ok[i] or abs(s[i] - s_star) < min_gap:
            continue
        if v[i] >= top_frac * vmax and v[i] >= v[i - 1] and v[i] >= v[i + 1]:
            qd = solve_qd(drive_force_at(v[i], i), m, v[i], theta_of_s(s[i]), q_l_s)
            out.append((float(s[i]), float(v[i]), qd))
    return out


def solve_qd(f_drive, m, v, theta, q_l_s, c_rr=C_RR_DEFAULT, g=G_STD):
    """Closed-form Straight-Mode drag group at a trap equilibrium [kg/m]."""
    roll_static = c_rr * m * g * np.cos(theta)
    roll_df = c_rr * q_l_s * v * v
    grade = m * g * np.sin(theta)
    return (f_drive - roll_static - roll_df - grade) / (v * v)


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
    drive_force_at, deploy_dc_at = make_closures(rb, sched)

    q_l_c = grip.q_l                              # fitted Corner-Mode downforce group
    theta_of_s = lambda s: float(np.interp(s, world["s_raw"], world["theta_raw"]))

    # --- trap ------------------------------------------------------------------
    i_t, s_star, v_star = pick_trap(aligned, bad)
    theta_star = theta_of_s(s_star)
    f_drive_star = float(drive_force_at(v_star, i_t))
    dvds = local_dvds(aligned.s[~bad], aligned.speed[~bad], s_star)

    # --- headline fit (q_l^S = q_l^C, ratio 1.0) + q_l^S sweep -----------------
    q_d_head = solve_qd(f_drive_star, m, v_star, theta_star, q_l_c)
    sweep = [(r, solve_qd(f_drive_star, m, v_star, theta_star, r * q_l_c))
             for r in QLS_RATIOS]
    # empirical slope dq_d/dq_l^S from the two extreme sweep points (expect -c_rr)
    slope = (sweep[-1][1] - sweep[0][1]) / ((QLS_RATIOS[-1] - QLS_RATIOS[0]) * q_l_c)

    # --- cross-check straights (spread, not averaged) --------------------------
    xchecks = crosscheck_traps(aligned, bad, theta_of_s, drive_force_at, m,
                               q_l_c, s_star)

    # --- resist breakdown at the trap (for the record) -------------------------
    roll_static = C_RR_DEFAULT * m * G_STD * np.cos(theta_star)
    roll_df = C_RR_DEFAULT * q_l_c * v_star ** 2
    grade = m * G_STD * np.sin(theta_star)
    drag = q_d_head * v_star ** 2

    # --- booleans (Rule 12) ----------------------------------------------------
    b_clean = not bool(bad[i_t])
    b_onpower = (aligned.throttle[i_t] >= ONPOWER_THR) and (aligned.brake[i_t] <= ONPOWER_BRK)
    b_extremum = np.isfinite(dvds) and abs(dvds) <= DVDS_TOL
    b_band = QD_ACCEPT[0] <= q_d_head <= QD_ACCEPT[1]
    b_near = abs(q_d_head - QD_APRIORI) <= 0.02
    b_slope = abs(slope - QLS_SLOPE_EXPECTED) <= 1e-6
    b_xspread = (len(xchecks) == 0) or (
        max(q for _, _, q in xchecks) - min(q for _, _, q in xchecks) <= CROSSCHECK_SPREAD
        and all(abs(q - q_d_head) <= CROSSCHECK_SPREAD for _, _, q in xchecks))

    # --- after-fit three-pass: before (0.75) vs after (q_d^S) -------------------
    s_u, kappa_u, theta_u, v_meas_u, span = resample(world, aligned, bad, DS_MESH)
    kw = dict(lap_length=world["lap_length"])
    res_before = qss.solve_qss(s_u, kappa_u, theta_u, m, grip.mu, q_l_c,
                               Q_D_PROVISIONAL, drive_force_at, deploy_dc_at, **kw)
    res_after = qss.solve_qss(s_u, kappa_u, theta_u, m, grip.mu, q_l_c,
                              q_d_head, drive_force_at, deploy_dc_at, **kw)
    # modeled peak near the trap, after the fit, vs measured v_star
    win = (s_u >= s_star - STRAIGHT_PAD_M) & (s_u <= s_star + STRAIGHT_PAD_M)
    peak_after_kph = float(np.nanmax(res_after.v[win])) * 3.6
    peak_before_kph = float(np.nanmax(res_before.v[win])) * 3.6
    b_peak = abs(peak_after_kph - v_star * 3.6) <= 1.0

    # --- report ----------------------------------------------------------------
    print(f"=== Gate-1 step 4: drag fit q_d^S  [{RULE_VERSION}] ===")
    print(f"a-priori: q_d^S ~ {QD_APRIORI:.2f}  accept {QD_ACCEPT}  "
          f"(provisional q_d = {Q_D_PROVISIONAL})")
    print(f"grip (live): mu={grip.mu:.3f}  q_l^C={q_l_c:.3f} kg/m")
    print(f"trap: s*={s_star:.1f} m  v*={v_star*3.6:.1f} km/h  "
          f"theta*={np.degrees(theta_star):+.2f} deg  dv/ds={dvds:+.4f} 1/s")
    print(f"      throttle={aligned.throttle[i_t]:.0f}  brake={aligned.brake[i_t]:.0f}  "
          f"held={bool(bad[i_t])}")
    print(f"F_drive(v*) = {f_drive_star:8.1f} N")
    print(f"  drag     q_d*v*^2        = {drag:8.1f} N")
    print(f"  roll(wt) c_rr*m*g*cos    = {roll_static:8.1f} N")
    print(f"  roll(df) c_rr*q_l*v*^2   = {roll_df:8.1f} N")
    print(f"  grade    m*g*sin         = {grade:8.1f} N")
    print(f">>> q_d^S (q_l^S=q_l^C) = {q_d_head:.4f} kg/m")
    print("q_l^S sweep (ratio -> q_d^S):")
    for r, q in sweep:
        print(f"    {r:4.2f} * q_l^C = {r*q_l_c:5.3f}  ->  q_d^S = {q:.4f}")
    print(f"    slope dq_d/dq_l^S = {slope:+.5f}  (expected {QLS_SLOPE_EXPECTED:+.5f})")
    if xchecks:
        print("cross-check straights (s, v km/h, q_d) -- spread, NOT averaged:")
        for s_x, v_x, q_x in xchecks:
            print(f"    s={s_x:7.1f}  v={v_x*3.6:5.1f}  q_d={q_x:.4f}")
    else:
        print("cross-check straights: none above threshold (single dominant straight)")
    print(f"after-fit three-pass peak near trap: "
          f"before={peak_before_kph:.1f}  after={peak_after_kph:.1f}  "
          f"meas={v_star*3.6:.1f} km/h")
    print("booleans:")
    for name, ok in [("trap_clean", b_clean), ("on_power", b_onpower),
                     ("extremum_dvds", b_extremum), ("in_accept_band", b_band),
                     ("near_apriori_0.80", b_near), ("qls_slope_is_-c_rr", b_slope),
                     ("crosscheck_spread", b_xspread), ("peak_within_1kmh", b_peak)]:
        print(f"    [{'PASS' if ok else 'FAIL'}] {name}")

    # --- Figure A: force balance crossing (validation) -------------------------
    vv = np.linspace(60.0, max(95.0, v_star + 3.0), 400)
    f_dr = np.array([float(drive_force_at(v, i_t)) for v in vv])
    f_rs = resistive_force(m, vv, theta_star, q_d_head, q_l_c)
    figA, axA = plt.subplots(figsize=(7.2, 4.4))
    axA.plot(vv * 3.6, f_dr, label="F_drive(v)  (full power, OT-active quali)")
    axA.plot(vv * 3.6, f_rs, label=f"F_res(v; q_d^S={q_d_head:.3f})")
    axA.axvline(v_star * 3.6, color="k", ls=":", lw=1,
                label=f"measured v* = {v_star*3.6:.1f} km/h")
    axA.plot([v_star * 3.6], [f_drive_star], "ko", ms=5)
    axA.set_xlabel("car speed [km/h]")
    axA.set_ylabel("tangential force [N]")
    axA.set_title(f"Gate-1 step 4 drag fit -- trap equilibrium  [{RULE_VERSION}]")
    axA.legend(fontsize=8)
    axA.grid(True, alpha=0.3)
    figA.tight_layout()
    figA.savefig(HERE / "fit_gate1_drag_A_balance.png", dpi=140)

    # --- Figure B: main-straight v(s) before/after over measured (engineering) --
    figB, axB = plt.subplots(figsize=(7.6, 4.4))
    sw = (s_u >= s_star - STRAIGHT_PAD_M) & (s_u <= s_star + STRAIGHT_PAD_M)
    axB.plot(s_u[sw], v_meas_u[sw] * 3.6, "k.", ms=3, label="measured (clean)")
    axB.plot(s_u[sw], res_before.v[sw] * 3.6, label=f"model q_d={Q_D_PROVISIONAL}")
    axB.plot(s_u[sw], res_after.v[sw] * 3.6, label=f"model q_d^S={q_d_head:.3f}")
    axB.axvline(s_star, color="0.5", ls=":", lw=1)
    axB.set_xlabel("arc length s [m]")
    axB.set_ylabel("speed [km/h]")
    axB.set_title("Main straight: three-pass before/after drag fit vs measured")
    axB.legend(fontsize=8)
    axB.grid(True, alpha=0.3)
    figB.tight_layout()
    figB.savefig(HERE / "fit_gate1_drag_B_straight.png", dpi=140)

    print("\nsaved: fit_gate1_drag_A_balance.png, fit_gate1_drag_B_straight.png")


if __name__ == "__main__":
    main()