"""Aero + grip fit on the 2026 Suzuka Qualifying lap (FITTED C10.8.2 grip).

Rebuilds the committed Suzuka world (geometry -> segmentation) with the SAME
knobs as plot_world_suzuka_segments.py, puts curvature and grade on one arc-
length axis, aligns car_data onto s, then runs:
  - corner regression  -> mu, q_l^C   (sampled at each corner's speed minimum)
  - coast-down         -> q_d^S (Straight Mode), q_d^C (Corner Mode)
Prints the fitted values against the a-priori bands and draws:
  Figure A (grip)  : validation (predicted vs measured lateral force) +
                     engineering (fitted apex-speed curve over corner points)
  Figure B (drag)  : per-sample q_d vs speed per mode, medians + a-priori band

The smoothed geometry axis (~5759 m) and the raw/aligned axis (~5807 m) differ
by ~0.8%; a single linear scale maps one onto the other so kappa, theta and
speed share a grid (disclosed limit, not corrected further in v1).

Run:  .venv\\Scripts\\python scripts\\plot_suzuka_aero.py
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from stresstest.physics import aero
from stresstest.physics.grip import G_STD, apex_speed
from stresstest.physics.mass import min_mass
from stresstest.world.align import align_car_data
from stresstest.world.geometry import arc_length, elevation_grade, track_geometry
from stresstest.world.openf1 import load_car_data, load_fastest_lap_xy
from stresstest.world.segment import segment_track

HERE = Path(__file__).resolve().parent

YEAR, COUNTRY, SESSION = 2026, "Japan", "Qualifying"
SMOOTH_PER_POINT = 0.5          # matches plot_world_suzuka_segments.py
ELEV_SMOOTH_PER_POINT = 2.0     # matches the committed elevation module
R_CORNER = 200.0
MIN_STRAIGHT = 150.0

MU_BAND = (1.5, 1.7)            # a-priori (Rule 13)
QL_BAND = (1.8, 3.6)           # kg/m
QD_BAND = (0.6, 0.9)           # kg/m


def _scaled_bounds(seg, scale):
    return (seg.s0 * scale, seg.s1 * scale)


def build_world_and_fit(trace, car):
    """Rebuild the world, align telemetry, run both fits. Returns a dict."""
    x, y, z = trace.x, trace.y, trace.z
    n = len(x)
    geo = track_geometry(x, y, smooth=SMOOTH_PER_POINT * n, n_eval=max(2000, n))
    segs = segment_track(geo.s, geo.kappa, r_corner=R_CORNER,
                         min_straight=MIN_STRAIGHT)
    corners = [sg for sg in segs if sg.kind == "corner"]
    straights = sorted((sg for sg in segs if sg.kind == "straight"),
                       key=lambda s: s.length, reverse=True)

    s_raw = arc_length(x, y)
    _, _, theta_raw = elevation_grade(s_raw, z, smooth=ELEV_SMOOTH_PER_POINT * n)
    aligned = align_car_data(trace, car)

    # reconcile smoothed geo axis with raw axis; put kappa on the raw grid
    scale = s_raw[-1] / geo.s[-1]
    kappa_on_raw = np.interp(s_raw, geo.s * scale, geo.kappa)
    lap_length = float(s_raw[-1])

    m = min_mass("qualifying")   # 772 kg (C4.1 726 + NTM 46)

    samples = aero.build_corner_samples(
        [_scaled_bounds(sg, scale) for sg in corners],
        s_raw, kappa_on_raw, theta_raw,
        aligned.s, aligned.speed, aligned.brake, lap_length)
    grip = aero.fit_corner_grip(samples, m)

    straight_bounds = [_scaled_bounds(sg, scale) for sg in straights[:2]]
    corner_bounds = [_scaled_bounds(sg, scale) for sg in corners]
    drag_s = aero.fit_drag(aligned.s, aligned.speed, aligned.throttle,
                           aligned.brake, s_raw, theta_raw, straight_bounds,
                           "straight", m, grip.q_l, lap_length)
    drag_c = aero.fit_drag(aligned.s, aligned.speed, aligned.throttle,
                           aligned.brake, s_raw, theta_raw, corner_bounds,
                           "corner", m, grip.q_l, lap_length)

    return dict(geo=geo, s_raw=s_raw, corners=corners, straights=straights,
                aligned=aligned, m=m, samples=samples, grip=grip,
                drag_s=drag_s, drag_c=drag_c)


def _band(v, lo, hi):
    return "in band" if lo <= v <= hi else "OUT OF BAND"


def report(res):
    geo, grip = res["geo"], res["grip"]
    ds, dc = res["drag_s"], res["drag_c"]
    used = [c for c in res["samples"] if not c.flat]
    print(f"=== Suzuka aero + grip fit ({YEAR} {SESSION}) ===")
    print(f"geometry arc length : {geo.s[-1]:.0f} m (smoothed)  |  raw {res['s_raw'][-1]:.0f} m")
    print(f"corners detected    : {len(res['corners'])}   straights: {len(res['straights'])}")
    print(f"corner samples used : {len(used)} grip-limited of {len(res['samples'])}")
    print(f"mass m              : {res['m']:.0f} kg")
    print("-- corner regression --")
    print(f"mu    = {grip.mu:.3f}  [{grip.mu_lo:.3f}, {grip.mu_hi:.3f}]   {_band(grip.mu, *MU_BAND)}")
    print(f"q_l^C = {grip.q_l:.3f}  [{grip.q_l_lo:.3f}, {grip.q_l_hi:.3f}] kg/m   {_band(grip.q_l, *QL_BAND)}")
    print(f"R^2   = {grip.r2:.4f}")
    print("-- per-corner diagnostic (why each was kept/excluded) --")
    print(f"{'s (m)':>7} {'v(km/h)':>8} {'R (m)':>7} {'brake':>6} {'dip%':>6}  reason")
    for c in sorted(res["samples"], key=lambda c: c.s):
        R = 1.0 / abs(c.kappa) if c.kappa else float("inf")
        print(f"{c.s:7.0f} {c.v*3.6:8.1f} {R:7.0f} {c.brake:6.0f} "
              f"{c.dip*100:6.1f}  {c.reason}")
    print("-- coast-down drag --")
    for d in (ds, dc):
        flag = "OK" if d.sufficient else "INSUFFICIENT (fallback: joint fit later)"
        qd = f"{d.q_d:.3f} [{d.q_d_lo:.3f}, {d.q_d_hi:.3f}]" if d.n else "n/a"
        band = _band(d.q_d, *QD_BAND) if (d.sufficient and np.isfinite(d.q_d)) else ""
        print(f"q_d^{d.mode[0].upper()} = {qd} kg/m   n={d.n}  {flag}  {band}")


def make_figures(res):
    grip = res["grip"]
    used = [c for c in res["samples"] if not c.flat]
    m = res["m"]
    v = np.array([c.v for c in used])
    kap = np.array([abs(c.kappa) for c in used])
    th = np.array([c.theta for c in used])
    y_meas = m * v**2 * kap
    y_pred = m * G_STD * np.cos(th) * grip.mu + grip.mu * grip.q_l * v**2

    # --- Figure A: grip fit ---
    figA, (axv, axe) = plt.subplots(1, 2, figsize=(13.5, 5.3))
    lim = [0, max(y_meas.max(), y_pred.max()) * 1.05]
    axv.plot(lim, lim, "k--", lw=1, alpha=0.6, label="1:1")
    axv.scatter(y_meas / 1e3, y_pred / 1e3, c="tab:blue", s=40, zorder=3)
    axv.set_xlim(np.array(lim) / 1e3)
    axv.set_ylim(np.array(lim) / 1e3)
    axv.set_xlabel("measured lateral force  m v²|κ|  [kN]")
    axv.set_ylabel("fitted  μ(mg cosθ) + μ q_l v²  [kN]")
    axv.set_title(f"Validation: predicted vs measured lateral force (R² = {grip.r2:.3f})")
    axv.legend(loc="upper left")
    axv.grid(True, alpha=0.3)

    R_meas = 1.0 / kap
    Rg = np.linspace(R_meas.min() * 0.8, R_meas.max() * 1.2, 400)
    v_curve = apex_speed(m, 1.0 / Rg, 0.0, mu=grip.mu, q_l=grip.q_l)
    axe.plot(Rg, v_curve * 3.6, "-", color="tab:green", lw=2,
             label=f"fitted apex speed (μ={grip.mu:.2f}, q_l={grip.q_l:.2f})")
    axe.scatter(R_meas, v * 3.6, c="tab:blue", s=40, zorder=3,
                label="measured corner v_min")
    axe.set_xlabel("corner radius R = 1/|κ|  [m]")
    axe.set_ylabel("apex speed  [km/h]")
    axe.set_title("Engineering: fitted apex-speed curve over measured corners")
    axe.legend(loc="lower right")
    axe.grid(True, alpha=0.3)
    figA.tight_layout()
    outA = HERE / "plot_suzuka_aero_grip.png"
    figA.savefig(outA, dpi=130)

    # --- Figure B: coast-down drag diagnostic ---
    figB, axd = plt.subplots(figsize=(9, 5))
    axd.axhspan(QD_BAND[0], QD_BAND[1], color="0.85", alpha=0.6,
                label=f"a-priori q_d {QD_BAND[0]}–{QD_BAND[1]} kg/m")
    for d, col in ((res["drag_s"], "tab:red"), (res["drag_c"], "tab:purple")):
        if d.n and np.isfinite(d.q_d):
            axd.axhline(d.q_d, color=col, lw=2,
                        label=f"{d.mode}-mode median q_d={d.q_d:.3f} (n={d.n}"
                              f"{'' if d.sufficient else ', INSUFFICIENT'})")
    axd.set_xlabel("(coast samples; per-mode medians shown)")
    axd.set_ylabel("q_d  [kg/m]")
    axd.set_title("Coast-down drag: fitted q_d per mode vs a-priori")
    axd.legend(loc="best", fontsize=9)
    axd.grid(True, alpha=0.3)
    figB.tight_layout()
    outB = HERE / "plot_suzuka_aero_drag.png"
    figB.savefig(outB, dpi=130)
    print(f"\nwrote {outA.name} and {outB.name} into scripts/")


def main():
    trace = load_fastest_lap_xy(YEAR, COUNTRY, SESSION)
    car = load_car_data(YEAR, COUNTRY, SESSION)
    res = build_world_and_fit(trace, car)
    report(res)
    make_figures(res)


if __name__ == "__main__":
    main()