"""Gate 1: fixed-policy three-pass QSS vs the measured 2026 Suzuka Q trace.

Rebuilds the committed Suzuka world with the SAME knobs as plot_suzuka_aero.py / _segments,
re-fits grip live (mu, q_l^C), builds the gear schedule as plot_suzuka_gearsel.py
does, wires the powertrain force from the loaded rulebook (no re-encoding), runs
the three-pass solver (physics/qss.py) on a uniform mesh, and draws (Rule 14):

  Figure A (validation) : modeled v(s) over measured v(s), with the residual
                          (modeled - measured) below.
  Figure B (engineering): the three passes with the on-power deploy mask shaded.

Measured-channel guard: the OpenF1 car_data speed channel can flatline (a held /
dropped value) over part of a lap. held_value_mask detects those runs; the driver
excludes them from the overlay and the residual stats, shades the excluded arc on
Figure A, and takes the measured top speed (the drag-fit reference, step 4) from
the clean straight peak, not the dead stretch. The modeled side and the grip fit
are unaffected (flatlined corners are not grip-limited, so the fit excludes them).

q_d is the a-priori provisional here (QD_BAND centre); the drag fit closes q_d^S
next, off the clean measured straight peak. eta_th is the 0.45 default.

Run:  .venv\\Scripts\\python scripts\\plot_gate1_qss.py
"""
from dataclasses import replace
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from stresstest.physics import aero
from stresstest.physics import powertrain as pt
from stresstest.physics import qss
from stresstest.physics.gearing import ROLLING_RADIUS_M, fit_gear_ratios
from stresstest.physics.gearsel import (build_schedule, engine_speed_geared,
                                        estimate_shift_rpm)
from stresstest.physics.ledger import (deploy_energy_mj, full_deploy_seconds,
                                       resolve_ledger)
from stresstest.physics.mass import min_mass
from stresstest.rulebook.loader import load_rulebook
from stresstest.rulebook.session import quali_deploy_curve
from stresstest.world.align import align_car_data
from stresstest.world.circuits import get_circuit
from stresstest.world.geometry import (arc_length, elevation_grade, repeat_mask,
                                       track_geometry)
from stresstest.world.openf1 import load_car_data, load_fastest_lap_xy
from stresstest.world.segment import segment_track

HERE = Path(__file__).resolve().parent

_SUZUKA = get_circuit("suzuka")   # one source (world/circuits.py); values unchanged
YEAR, COUNTRY, SESSION = _SUZUKA.year, _SUZUKA.country, _SUZUKA.session
SMOOTH_PER_POINT = 0.5
ELEV_SMOOTH_PER_POINT = 2.0
R_CORNER = 200.0
MIN_STRAIGHT = 150.0

DS_MESH = 2.0
ETA_TH = 0.45
Q_D_PROVISIONAL = _SUZUKA.q_d   # v20: None (Suzuka carries a q_d bracket, decision 33 (b));
                                # v19: 0.73, Gate-1 step 4 (A2 deploy, top-speed equil.).
                                # Gate-1 scripts using it are superseded (re-run by decision).
RULE_VERSION = "r26"
HELD_MIN_RUN = 12              # >= this many identical consecutive speed samples
                               # = a dropped/held telemetry channel, not driving

LAP_OPTIMISM = (0.020, 0.025)
MU_BAND = (1.5, 1.7)
QL_BAND = (1.8, 3.6)


def _scaled_bounds(seg, scale):
    return (seg.s0 * scale, seg.s1 * scale)


def held_value_mask(v, min_run=HELD_MIN_RUN):
    """True where speed sits in a run of >= min_run identical consecutive samples.

    A held/dropped telemetry channel repeats one value exactly; real driving never
    holds a speed bit-identical for that many samples. Flags those as invalid.
    """
    v = np.asarray(v, float)
    n = len(v)
    bad = np.zeros(n, bool)
    i = 0
    while i < n:
        j = i + 1
        while j < n and v[j] == v[i]:
            j += 1
        if j - i >= min_run:
            bad[i:j] = True
        i = j
    return bad


def window_to_lap(cd, trace):
    t = np.asarray(cd.t_abs, float)
    tl = np.asarray(trace.t_abs, float)
    m = np.isfinite(t) & (t >= np.nanmin(tl)) & (t <= np.nanmax(tl))
    return replace(cd, speed=cd.speed[m], rpm=cd.rpm[m], n_gear=cd.n_gear[m],
                   throttle=cd.throttle[m], brake=cd.brake[m], drs=cd.drs[m],
                   t_abs=t[m])


def build_world(trace):
    x, y, z = trace.x, trace.y, trace.z
    n = len(x)
    n_xy = int(repeat_mask(x, y).sum())   # distinct positions = observations the
                                          # smoothing budget counts (== n on Suzuka)
    geo = track_geometry(x, y, smooth=SMOOTH_PER_POINT * n_xy, n_eval=max(2000, n_xy))
    segs = segment_track(geo.s, geo.kappa, r_corner=R_CORNER,
                         min_straight=MIN_STRAIGHT)
    corners = [sg for sg in segs if sg.kind == "corner"]
    s_raw = arc_length(x, y)
    _, _, theta_raw = elevation_grade(s_raw, z, smooth=ELEV_SMOOTH_PER_POINT * n)
    scale = s_raw[-1] / geo.s[-1]
    kappa_on_raw = np.interp(s_raw, geo.s * scale, geo.kappa)
    return dict(geo=geo, corners=corners, s_raw=s_raw, theta_raw=theta_raw,
                kappa_on_raw=kappa_on_raw, scale=scale, lap_length=float(s_raw[-1]))


def corner_samples(world, aligned):
    """Per-corner speed-minimum samples (one source for fit_grip and the per-circuit
    grip fit, decision 29e)."""
    corner_bounds = [_scaled_bounds(sg, world["scale"]) for sg in world["corners"]]
    return aero.build_corner_samples(
        corner_bounds, world["s_raw"], world["kappa_on_raw"], world["theta_raw"],
        aligned.s, aligned.speed, aligned.brake, world["lap_length"])


def fit_grip(world, aligned, m):
    return aero.fit_corner_grip(corner_samples(world, aligned), m)


def build_gears(car_full, trace):
    cd_lap = window_to_lap(car_full, trace)
    fits = fit_gear_ratios(car_full.speed, car_full.rpm, car_full.n_gear,
                           brake=car_full.brake, r_rolling=ROLLING_RADIUS_M)
    shift_rpm = estimate_shift_rpm(cd_lap.rpm, cd_lap.n_gear, brake=cd_lap.brake)
    return build_schedule(fits, shift_rpm), shift_rpm


def make_closures(rb, sched):
    fuel_curve = rb.values["C5.2.4"].value
    fuel_ceil = rb.values["C5.2.3"].value["fuel_energy_flow_max"]
    deploy_curve = quali_deploy_curve(rb)   # one source: R26 -> overtake_active (C5.2.8 ii; A2 withdrawn, decision 32); R27 -> power_limited_quali (25a)
    ers_cap = rb.values["C5.2.7"].value

    def drive_force_at(v_ms, i):
        _, N = engine_speed_geared(sched, v_ms)
        p_ice = pt.ice_power(N, fuel_curve, fuel_ceil, eta_th=ETA_TH)
        p_k = pt.mguk_deploy_dc(v_ms * 3.6, deploy_curve, ers_cap)
        return pt.drive_force(v_ms, p_ice, p_k)

    def deploy_dc_at(v_ms, i):
        return pt.mguk_deploy_dc(v_ms * 3.6, deploy_curve, ers_cap)

    return drive_force_at, deploy_dc_at


def resample(world, aligned, bad, ds):
    """World + CLEAN measured speed on a uniform periodic mesh (period = lap).

    Measured speed is interpolated from valid (non-held) aligned samples only; the
    arc covered by the flatline is set NaN so it is drawn and scored as a gap.
    Returns s_u, kappa_u, theta_u, v_meas_u(m/s, NaN in the excluded span),
    and the excluded [s_lo, s_hi] span (or None).
    """
    L = world["lap_length"]
    s_u, _ = qss.build_uniform_grid(L, ds)
    kappa_u = np.interp(s_u, world["s_raw"], world["kappa_on_raw"], period=L)
    theta_u = np.interp(s_u, world["s_raw"], world["theta_raw"], period=L)
    sv, vv = aligned.s[~bad], aligned.speed[~bad]
    v_meas_u = np.interp(s_u, sv, vv)
    span = None
    if bad.any():
        lo, hi = float(aligned.s[bad].min()), float(aligned.s[bad].max())
        v_meas_u[(s_u >= lo) & (s_u <= hi)] = np.nan
        span = (lo, hi)
    return s_u, kappa_u, theta_u, v_meas_u, span


def report(trace, grip, shift_rpm, m, res, v_meas_u, span, rb):
    t_meas, t_mod = float(trace.lap_duration), res.lap_time_s
    d = (t_meas - t_mod) / t_meas
    lo, hi = LAP_OPTIMISM
    ledger = resolve_ledger(rb, recharge_case="base")   # quali (LTCS): no C5.2.10 iii bonus
    w_dep = deploy_energy_mj(res.deploy_kw, res.v, res.s)
    k = int(np.nanargmax(v_meas_u))                     # clean measured straight peak
    v_meas_pk, s_pk, v_mod_pk = v_meas_u[k] * 3.6, res.s[k], res.v[k] * 3.6
    v_res = (res.v - v_meas_u) * 3.6

    def band(v, b):
        return "in band" if b[0] <= v <= b[1] else "OUT OF BAND"

    print(f"=== Gate 1: three-pass QSS vs measured ({YEAR} {SESSION}, {RULE_VERSION}) ===")
    print(f"mesh: ds={res.ds:.3f} m, {len(res.s)} nodes, lap_length={res.lap_length:.0f} m")
    print(f"converged: fwd {res.loops_fwd} loop(s), bwd {res.loops_bwd} loop(s)")
    print(f"mass m = {m:.0f} kg   mu = {grip.mu:.3f} ({band(grip.mu, MU_BAND)})   "
          f"q_l^C = {grip.q_l:.3f} kg/m ({band(grip.q_l, QL_BAND)})   N_lim = {shift_rpm:.0f} rpm")
    if span is not None:
        frac = (span[1] - span[0]) / res.lap_length * 100
        print(f"!! measured channel FLATLINED, excluded from residual: "
              f"s=[{span[0]:.0f}, {span[1]:.0f}] m ({frac:.0f}% of lap) -- OpenF1 car_data dropout")
    print("-- lap time (unaffected by the overlay) --")
    print(f"measured = {t_meas:.3f} s   modeled = {t_mod:.3f} s   "
          f"modeled quick by {d*100:+.2f}%   (a-priori {lo*100:.1f}-{hi*100:.1f}% quick)  "
          f"{'WITHIN' if lo <= d <= hi else 'OUTSIDE band'}")
    print("-- top speed / drag signal at the clean straight peak (step 4) --")
    print(f"at s={s_pk:.0f} m: measured = {v_meas_pk:.1f} km/h   modeled = {v_mod_pk:.1f} km/h   "
          f"gap (meas-mod) = {v_meas_pk - v_mod_pk:+.1f} km/h  [q_d provisional {Q_D_PROVISIONAL}]")
    print("-- fixed deploy policy vs C5.2.10 budget (reported, not enforced) --")
    print(f"W_deploy = {w_dep:.2f} MJ   budget = {ledger.recharge_mj:.2f} MJ   "
          f"{'within' if w_dep <= ledger.recharge_mj else 'OVER (collocation must clip)'}   "
          f"(full-deploy {full_deploy_seconds(ledger):.1f} s of {t_mod:.0f} s)")
    print(f"-- v(s) residual on CLEAN arc -- RMS={np.sqrt(np.nanmean(v_res**2)):.1f} km/h  "
          f"max|.|={np.nanmax(np.abs(v_res)):.1f} km/h")


def make_figures(res, v_meas_u, span, grip):
    s_km = res.s / 1000.0
    v_mod, v_meas = res.v * 3.6, v_meas_u * 3.6

    figA, (axv, axr) = plt.subplots(2, 1, figsize=(13, 7), sharex=True,
                                    gridspec_kw={"height_ratios": [3, 1]})
    for ax in (axv, axr):
        if span is not None:
            ax.axvspan(span[0] / 1000.0, span[1] / 1000.0, color="0.88",
                       label="measured flatline (excluded)" if ax is axv else None)
    axv.plot(s_km, v_meas, color="0.45", lw=1.6, label="measured v(s)")
    axv.plot(s_km, v_mod, color="tab:red", lw=1.4, label="modeled v(s) (three-pass)")
    axv.set_ylabel("speed [km/h]")
    axv.set_title(f"Gate 1 validation: modeled vs measured (mu={grip.mu:.2f}, "
                  f"q_l={grip.q_l:.2f})")
    axv.legend(loc="lower right")
    axv.grid(True, alpha=0.3)
    axr.axhline(0, color="0.5", lw=0.8)
    axr.plot(s_km, v_mod - v_meas, color="tab:purple", lw=1.0)
    axr.set_ylabel("resid [km/h]")
    axr.set_xlabel("arc length s [km]")
    axr.grid(True, alpha=0.3)
    figA.tight_layout()
    outA = HERE / "plot_gate1_qss_validation.png"
    figA.savefig(outA, dpi=130)

    figB, axB = plt.subplots(figsize=(13, 5.5))
    axB.plot(s_km, np.minimum(res.v1, 400.0 / 3.6) * 3.6, color="0.7", lw=1.0,
             ls="--", label="v1 lateral ceiling")
    axB.plot(s_km, res.v2 * 3.6, color="tab:blue", lw=1.0, alpha=0.7,
             label="v2 forward (accel)")
    axB.plot(s_km, res.v * 3.6, color="tab:red", lw=1.4, label="v3 = v (lap)")
    ymax = (res.v.max() * 3.6) * 1.05
    axB.fill_between(s_km, 0, ymax, where=res.deploy_mask, color="tab:green",
                     alpha=0.12, step="mid", label="deploy on (fixed policy)")
    axB.set_ylim(0, ymax)
    axB.set_xlabel("arc length s [km]")
    axB.set_ylabel("speed [km/h]")
    axB.set_title("Gate 1 structure: three passes and the on-power deploy mask")
    axB.legend(loc="lower right", fontsize=8, ncol=2)
    axB.grid(True, alpha=0.3)
    figB.tight_layout()
    outB = HERE / "plot_gate1_qss_engineering.png"
    figB.savefig(outB, dpi=130)
    print(f"wrote {outA.name} and {outB.name} into scripts/")


def main():
    trace = load_fastest_lap_xy(YEAR, COUNTRY, SESSION)
    car = load_car_data(YEAR, COUNTRY, SESSION)
    rb = load_rulebook(RULE_VERSION)

    m = min_mass("qualifying")
    world = build_world(trace)
    aligned = align_car_data(trace, car)
    bad = held_value_mask(aligned.speed)
    grip = fit_grip(world, aligned, m)
    sched, shift_rpm = build_gears(car, trace)
    drive_force_at, deploy_dc_at = make_closures(rb, sched)

    s_u, kappa_u, theta_u, v_meas_u, span = resample(world, aligned, bad, DS_MESH)
    res = qss.solve_qss(s_u, kappa_u, theta_u, m, grip.mu, grip.q_l,
                        Q_D_PROVISIONAL, drive_force_at, deploy_dc_at,
                        lap_length=world["lap_length"])

    report(trace, grip, shift_rpm, m, res, v_meas_u, span, rb)
    make_figures(res, v_meas_u, span, grip)


if __name__ == "__main__":
    main()