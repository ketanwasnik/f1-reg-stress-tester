# scripts/fit_gate1_drag_accel.py
"""Gate 1, step 4 (Fork 2): q_d from the on-power straight acceleration, and the
A2 deploy-curve verdict, in one fit.

Fork 1 (coast-down) returned no deploy-free samples on a quali lap. Here we use
the data that DOES exist -- the full on-power main-straight acceleration -- to fit
q_d and, at the same time, discriminate the quali deploy curve (A2):

  Newton (gamma=0):  m*v*dv/ds = F_drive(v; curve) - F_res(v; q_d)
  residual:          R_i = B_i - q_d*v_i^2
                     B_i = F_drive(v_i;curve) - c_rr*N_i - m*g*sin(th_i) - m*v_i*(dv/ds)_i
  least squares:     q_d = sum(B_i v_i^2) / sum(v_i^4)   (linear in q_d)

Run this for BOTH candidate deploy curves (overtake_inactive, overtake_active).
The curve giving a PHYSICAL q_d and the lower residual is the one the car ran.
The two curves are identical below ~290 km/h (both at the 350 cap), so the
discriminating leverage is the top ~30 km/h -- the verdict may be soft on one lap,
in which case the TR reading (quali = not-active) decides.

Reuses the VALIDATED Gate-1 build via plot_gate1_qss (one source of truth).
Builds its OWN F_drive closures (one per candidate curve) mirroring make_closures.
Runs on the user's device (OpenF1 reachable there, not from the sandbox).

Figure A (validation) : per-sample residual force vs v for both (curve, q_d) fits
                        -- the winner sits on zero, the loser shows structure.
Figure B (engineering): forward-integrated v(s) on the straight for both fits over
                        measured -- the winner tracks, the loser diverges.

Run:  .venv\\Scripts\\python scripts\\fit_gate1_drag_accel.py
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from plot_gate1_qss import (  # noqa: E402
    YEAR, COUNTRY, SESSION, RULE_VERSION, ETA_TH,
    build_world, fit_grip, build_gears, held_value_mask,
)

from stresstest.physics import powertrain as pt                    # noqa: E402
from stresstest.physics.eom import C_RR_DEFAULT, resistive_force   # noqa: E402
from stresstest.physics.grip import G_STD, normal_load             # noqa: E402
from stresstest.physics.gearsel import engine_speed_geared         # noqa: E402
from stresstest.physics.mass import min_mass                        # noqa: E402
from stresstest.rulebook.loader import load_rulebook                # noqa: E402
from stresstest.world.align import align_car_data                   # noqa: E402
from stresstest.world.openf1 import load_car_data, load_fastest_lap_xy  # noqa: E402

HERE = Path(__file__).resolve().parent

# --- pre-registered (Rule 25) --------------------------------------------------
QD_INACTIVE_APRIORI = (0.68, 0.78)
QD_ACTIVE_APRIORI = (0.88, 0.98)
RMS_SOFT_FRAC = 0.15        # |RMS_a - RMS_i| / min < this -> verdict SOFT, TR decides
INTEG_TOL_KMH = 2.0
# straight-window knobs (Rule 24)
V_FIT_FLOOR = 69.4          # m/s (~250 km/h); clean high-v, drag-dominated
THR_MIN = 98.0
BRK_MAX = 2.0
KAPPA_MAX = 2.5e-3          # 1/m; near-straight
POLY_DEG = 4               # smoothing degree for v(s) -> dv/ds


def make_drive(rb, sched, curve_key):
    """F_drive(v_ms) closure under a named C5.2.8 deploy curve (mirrors make_closures)."""
    fuel_curve = rb.values["C5.2.4"].value
    fuel_ceil = rb.values["C5.2.3"].value["fuel_energy_flow_max"]
    deploy_curve = rb.values["C5.2.8"].value[curve_key]
    ers_cap = rb.values["C5.2.7"].value

    def f_drive(v_ms):
        _, N = engine_speed_geared(sched, v_ms)
        p_ice = pt.ice_power(N, fuel_curve, fuel_ceil, eta_th=ETA_TH)
        p_k = pt.mguk_deploy_dc(v_ms * 3.6, deploy_curve, ers_cap)
        return pt.drive_force(v_ms, p_ice, p_k)

    return f_drive


def straight_run(aligned, bad, kappa_on_raw, s_raw):
    """Contiguous on-power near-straight run containing the top-speed sample."""
    thr = np.asarray(aligned.throttle, float); brk = np.asarray(aligned.brake, float)
    v = np.asarray(aligned.speed, float); s = np.asarray(aligned.s, float)
    kap = np.interp(s, s_raw, kappa_on_raw)
    onp = ((~bad) & (thr >= THR_MIN) & (brk <= BRK_MAX)
           & (v >= V_FIT_FLOOR) & (np.abs(kap) <= KAPPA_MAX))
    i_t = int(np.argmax(np.where(onp, v, -np.inf)))
    # grow a contiguous True run around i_t
    lo = i_t
    while lo - 1 >= 0 and onp[lo - 1]:
        lo -= 1
    hi = i_t
    while hi + 1 < len(onp) and onp[hi + 1]:
        hi += 1
    idx = np.arange(lo, hi + 1)
    return idx, i_t


def fit_qd(B, v2):
    q = float(np.sum(B * v2) / np.sum(v2 * v2))
    rms = float(np.sqrt(np.mean((B - q * v2) ** 2)))
    return q, rms


def integrate_v(s_grid, f_drive, m, q_l_c, theta_grid, q_d, v0):
    """Forward KE march v(s) from v0 using F_drive - F_res; ds from s_grid."""
    v = np.empty_like(s_grid); v[0] = v0
    for k in range(len(s_grid) - 1):
        ds = s_grid[k + 1] - s_grid[k]
        fr = resistive_force(m, v[k], theta_grid[k], q_d, q_l_c)
        fd = f_drive(v[k])
        v2n = v[k] ** 2 + 2.0 * (fd - fr) / m * ds
        v[k + 1] = np.sqrt(max(v2n, 1.0))
    return v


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
    q_l_c = grip.q_l

    f_drive_i = make_drive(rb, sched, "overtake_inactive")
    f_drive_a = make_drive(rb, sched, "overtake_active")

    idx, i_t = straight_run(aligned, bad, world["kappa_on_raw"], world["s_raw"])
    n_fit = len(idx)
    s = np.asarray(aligned.s, float)[idx]
    v = np.asarray(aligned.speed, float)[idx]
    order = np.argsort(s); s, v = s[order], v[order]
    th = np.interp(s, world["s_raw"], world["theta_raw"])

    # smooth v(s) -> analytic dv/ds
    deg = min(POLY_DEG, max(1, n_fit - 2))
    cf = np.polyfit(s, v, deg)
    v_smooth = np.polyval(cf, s)
    dvds = np.polyval(np.polyder(cf), s)

    v2 = v_smooth ** 2
    N = normal_load(m, v_smooth, th, q_l_c)
    base = -C_RR_DEFAULT * N - m * G_STD * np.sin(th) - m * v_smooth * dvds

    B_i = np.array([f_drive_i(vi) for vi in v_smooth]) + base
    B_a = np.array([f_drive_a(vi) for vi in v_smooth]) + base
    q_i, rms_i = fit_qd(B_i, v2)
    q_a, rms_a = fit_qd(B_a, v2)

    soft = abs(rms_a - rms_i) / max(min(rms_a, rms_i), 1e-9) < RMS_SOFT_FRAC
    data_winner = "inactive" if rms_i <= rms_a else "active"
    tr_reading = "inactive"           # B7.2.2/3 tie Overtake to race/sprint; R26 quali -> C5.2.8 i
    verdict = tr_reading if soft else data_winner
    q_d = q_i if verdict == "inactive" else q_a
    f_drive = f_drive_i if verdict == "inactive" else f_drive_a
    f_drive_other = f_drive_a if verdict == "inactive" else f_drive_i
    q_other = q_a if verdict == "inactive" else q_i

    # forward integration over the straight (winner + loser) from measured entry
    v_mod = integrate_v(s, f_drive, m, q_l_c, th, q_d, float(v_smooth[0]))
    v_mod_o = integrate_v(s, f_drive_other, m, q_l_c, th, q_other, float(v_smooth[0]))
    integ_err = float(np.max(np.abs(v_mod - v) * 3.6))

    # --- booleans (Rule 12) ----------------------------------------------------
    b_n = n_fit >= 6
    b_qi = QD_INACTIVE_APRIORI[0] <= q_i <= QD_INACTIVE_APRIORI[1]
    b_qa = QD_ACTIVE_APRIORI[0] <= q_a <= QD_ACTIVE_APRIORI[1]
    b_tr_data = (data_winner == tr_reading) or soft
    b_integ = integ_err <= INTEG_TOL_KMH

    # --- report ----------------------------------------------------------------
    print(f"=== Gate-1 step 4 Fork 2: straight-accel drag fit + A2  [{RULE_VERSION}] ===")
    print(f"grip (live): mu={grip.mu:.3f}  q_l^C={q_l_c:.3f} kg/m")
    print(f"on-power straight run: n_fit={n_fit}  s=[{s[0]:.0f},{s[-1]:.0f}] m  "
          f"v=[{v[0]*3.6:.0f},{v[-1]*3.6:.0f}] km/h  (smoothing deg {deg})")
    print(f"fit under overtake_inactive: q_d={q_i:.4f}  (C_dA~{2*q_i/1.2:.2f})  RMS={rms_i:.0f} N")
    print(f"fit under overtake_active  : q_d={q_a:.4f}  (C_dA~{2*q_a/1.2:.2f})  RMS={rms_a:.0f} N")
    print(f"data verdict (lower RMS): {data_winner.upper()}"
          + ("  [SOFT: RMS within {:.0f}%]".format(RMS_SOFT_FRAC*100) if soft else ""))
    print(f"TR reading (B7.2.2/3, R26 C5.2.8 i): quali = {tr_reading.upper()}")
    print(f">>> A2 verdict: quali deploy = {verdict.upper()}   ->   q_d^S = {q_d:.4f} kg/m")
    print(f"forward-integration max error over straight: winner={integ_err:.2f} km/h")
    print("booleans:")
    for name, ok in [("n_fit>=6", b_n), ("q_d|inactive_physical", b_qi),
                     ("q_d|active_in_hi_band", b_qa),
                     ("data_matches_TR_or_soft", b_tr_data),
                     ("winner_integ<=2kmh", b_integ)]:
        print(f"    [{'PASS' if ok else 'FAIL'}] {name}")

    # --- Figure A: residual vs v for both fits (validation/discrimination) ------
    figA, axA = plt.subplots(figsize=(7.2, 4.4))
    axA.axhline(0, color="0.5", lw=1)
    axA.plot(v_smooth * 3.6, B_i - q_i * v2, "o", ms=4,
             label=f"inactive fit (q_d={q_i:.3f}, RMS={rms_i:.0f})")
    axA.plot(v_smooth * 3.6, B_a - q_a * v2, "s", ms=4,
             label=f"active fit (q_d={q_a:.3f}, RMS={rms_a:.0f})")
    axA.set_xlabel("car speed [km/h]"); axA.set_ylabel("residual force [N]")
    axA.set_title(f"Straight-accel drag fit -- residual per deploy curve  [{RULE_VERSION}]")
    axA.legend(fontsize=8); axA.grid(True, alpha=0.3)
    figA.tight_layout()
    figA.savefig(HERE / "fit_gate1_drag_accel_A_residual.png", dpi=140)

    # --- Figure B: forward-integrated v(s) vs measured (engineering) ------------
    figB, axB = plt.subplots(figsize=(7.6, 4.4))
    axB.plot(s, v * 3.6, "k.", ms=4, label="measured (smoothed)")
    axB.plot(s, v_mod * 3.6, "-", label=f"{verdict} q_d={q_d:.3f} (winner)")
    axB.plot(s, v_mod_o * 3.6, "--", label=f"other q_d={q_other:.3f}")
    axB.set_xlabel("arc length s [m]"); axB.set_ylabel("speed [km/h]")
    axB.set_title("Straight v(s): forward-integrated fits vs measured")
    axB.legend(fontsize=8); axB.grid(True, alpha=0.3)
    figB.tight_layout()
    figB.savefig(HERE / "fit_gate1_drag_accel_B_straight.png", dpi=140)

    print("\nsaved: fit_gate1_drag_accel_A_residual.png, fit_gate1_drag_accel_B_straight.png")


if __name__ == "__main__":
    main()