"""Gear-selection model on the 2026 Suzuka Qualifying lap (§4 gear map).

Fits the per-gear k_g (committed gearing module), measures the upshift rev limit
from the telemetry, builds the gear schedule, and draws (Rule 14):
  A (validation) : modeled gear(v) vs the measured n_gear channel over the lap,
                   with the match fraction -- does the instantaneous-speed gear
                   map reproduce the real gearbox?
  B (engineering): the N(v) sawtooth (modeled, coloured by gear) over the
                   measured (speed, rpm) scatter, with the measured shift rpm and
                   the 10500 rpm fuel-flow knee marked -- where each gear sits
                   relative to the power plateau (§4a).

IMPORTANT -- flying-lap window. load_car_data returns the WHOLE session (pit
stops, out/in/slow laps), but the gear map is a FLAT-OUT model: on an out-lap
the driver cruises (tall gear, low revs) and parked in the pit the gearbox is in
neutral. Both the shift-rpm calibration and the gear-map validation are
therefore restricted to the fastest lap's time window (the same lap Gate 1
validates against), using the LapTrace timestamps to mask car_data. k_g itself
is lap-independent, so the gearing fit still uses the whole session.

Run:  .venv\\Scripts\\python scripts\\plot_suzuka_gearsel.py
"""
from dataclasses import replace
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from stresstest.physics.gearing import ROLLING_RADIUS_M, fit_gear_ratios
from stresstest.physics.gearsel import (build_schedule, engine_speed_geared,
                                        estimate_shift_rpm, select_gear)
from stresstest.world.openf1 import load_car_data, load_fastest_lap_xy

HERE = Path(__file__).resolve().parent
YEAR, COUNTRY, SESSION = 2026, "Japan", "Qualifying"
FUEL_KNEE_RPM = 10500.0   # C5.2.4: fuel-flow cap plateaus at/above this (§4a)


def window_to_lap(cd, trace):
    """Mask car_data to the fastest lap's time window (via shared t_abs clock).

    Returns a new CarData holding only the samples recorded during the flying
    lap, so the flat-out gear model is calibrated and validated on the lap it is
    meant for -- not on pit/out/in/slow-lap samples.
    """
    t = np.asarray(cd.t_abs, float)
    tl = np.asarray(trace.t_abs, float)
    t0, t1 = np.nanmin(tl), np.nanmax(tl)
    m = np.isfinite(t) & (t >= t0) & (t <= t1)
    return replace(cd, speed=cd.speed[m], rpm=cd.rpm[m], n_gear=cd.n_gear[m],
                   throttle=cd.throttle[m], brake=cd.brake[m], drs=cd.drs[m],
                   t_abs=t[m]), int(m.sum())


def build_and_report(cd_full, cd_lap):
    """Fit gears (whole session, k_g is lap-independent), then calibrate the
    shift rpm and validate the gear map on the flying-lap window only."""
    fits = fit_gear_ratios(cd_full.speed, cd_full.rpm, cd_full.n_gear,
                           brake=cd_full.brake, r_rolling=ROLLING_RADIUS_M)
    shift_rpm = estimate_shift_rpm(cd_lap.rpm, cd_lap.n_gear, brake=cd_lap.brake)
    sched = build_schedule(fits, shift_rpm)

    v_ms = np.asarray(cd_lap.speed, float) / 3.6
    g_model = select_gear(sched, v_ms)
    g_meas = np.round(np.asarray(cd_lap.n_gear, float))
    valid = np.isfinite(g_meas) & (g_meas >= 1) & np.isfinite(v_ms) & (v_ms > 0)
    match = float(np.mean(g_model[valid] == g_meas[valid])) if valid.any() else float("nan")
    within1 = float(np.mean(np.abs(g_model[valid] - g_meas[valid]) <= 1)) if valid.any() else float("nan")
    return dict(fits=fits, sched=sched, shift_rpm=shift_rpm, v_ms=v_ms,
                g_model=g_model, g_meas=g_meas, valid=valid, match=match,
                within1=within1, n_lap=int(valid.sum()))


def report(cd_lap, res):
    sched = res["sched"]
    print(f"=== Suzuka gear selection ({YEAR} {SESSION}, driver #{cd_lap.driver_number}) ===")
    print(f"flying-lap samples (in gear) : {res['n_lap']}")
    print(f"measured shift rev limit N_lim : {res['shift_rpm']:.0f} rpm")
    print(f"gears: {sched.gears}")
    print(f"{'g':>2} {'k rpm/(m/s)':>12} {'upshift v km/h':>15} {'N at upshift':>12}")
    for g, k, vu in zip(sched.gears, sched.k, sched.upshift_v):
        print(f"{g:>2} {k:>12.1f} {vu*3.6:>15.1f} {k*vu:>12.0f}")
    print(f"gear-map match vs telemetry : {res['match']*100:.1f}% exact, "
          f"{res['within1']*100:.1f}% within 1 gear")


def make_figures(cd_lap, res):
    sched, v_ms = res["sched"], res["v_ms"]
    t = np.asarray(cd_lap.t_abs, float)
    t = t - np.nanmin(t)
    order = np.argsort(t)

    figA, axA = plt.subplots(figsize=(12, 4.5))
    axA.plot(t[order], res["g_meas"][order], lw=1.4, color="tab:blue",
             label="measured n_gear", drawstyle="steps-post")
    axA.plot(t[order], res["g_model"][order], lw=1.2, color="tab:red", alpha=0.8,
             label="modeled gear(v)", drawstyle="steps-post")
    axA.set_xlabel("time into lap  [s]")
    axA.set_ylabel("gear")
    axA.set_yticks(range(1, max(sched.gears) + 1))
    axA.set_ylim(0.5, max(sched.gears) + 0.5)
    axA.set_title(f"Validation: modeled gear(v) vs telemetry, flying lap "
                  f"({res['match']*100:.1f}% exact, {res['within1']*100:.1f}% within 1)")
    axA.legend(loc="lower right")
    axA.grid(True, alpha=0.3)
    figA.tight_layout()
    outA = HERE / "plot_suzuka_gearsel_validation.png"
    figA.savefig(outA, dpi=130)

    figB, axB = plt.subplots(figsize=(11, 6))
    axB.scatter(cd_lap.speed, cd_lap.rpm, s=6, color="0.7", alpha=0.55,
                label="flying-lap telemetry (v, rpm)")
    vgrid = np.linspace(5.0, np.nanmax(v_ms) * 1.01, 1200)
    gg, NN = engine_speed_geared(sched, vgrid)
    cmap = plt.get_cmap("viridis", max(sched.gears))
    for g in sched.gears:
        m = gg == g
        if m.any():
            axB.plot(vgrid[m] * 3.6, NN[m], lw=2.2, color=cmap(g - 1), label=f"gear {g}")
    axB.axhline(res["shift_rpm"], color="tab:red", ls="--", lw=1.2,
                label=f"measured N_lim {res['shift_rpm']:.0f}")
    axB.axhline(FUEL_KNEE_RPM, color="tab:orange", ls=":", lw=1.4,
                label=f"fuel-flow knee {FUEL_KNEE_RPM:.0f} (§4a)")
    axB.set_xlabel("car speed  [km/h]")
    axB.set_ylabel("engine speed N  [rpm]")
    axB.set_title("Engineering: N(v) gear sawtooth over flying-lap telemetry")
    axB.legend(loc="lower right", fontsize=8, ncol=2)
    axB.grid(True, alpha=0.3)
    figB.tight_layout()
    outB = HERE / "plot_suzuka_gearsel_engineering.png"
    figB.savefig(outB, dpi=130)
    print(f"wrote {outA.name} and {outB.name} into scripts/")


def main():
    trace = load_fastest_lap_xy(YEAR, COUNTRY, SESSION)
    cd_full = load_car_data(YEAR, COUNTRY, SESSION)
    cd_lap, n_win = window_to_lap(cd_full, trace)
    print(f"windowed car_data to flying lap: {n_win} of {len(cd_full.speed)} session samples")
    res = build_and_report(cd_full, cd_lap)
    report(cd_lap, res)
    make_figures(cd_lap, res)


if __name__ == "__main__":
    main()