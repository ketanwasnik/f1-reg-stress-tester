"""Circuit data probe: what a new circuit's OpenF1 qualifying data gives, before any fit.

Decision 29 (a) / 29a (i), build step 1. No solve, no fit, rule-free (no rule version
applies: measured data only).

Why. Every Suzuka fit was premised on what the Suzuka data showed. A new circuit has
to show the same before the build carries over:
  - the world builds (lap closes, car_data covers the lap, held-value spans known);
  - the segmentation finds the straights the FIA map puts Straight Mode Zones on
    (Monza: four, press: F1.com circuit guide, 2026);
  - the drag fit's premise holds. fit_gate1_drag.py closes q_d^S from a TRAP
    EQUILIBRIUM: at the on-power speed maximum dv/ds = 0, so F_drive(v*) = F_res(v*),
    with F_drive the rulebook-maximum powertrain at v*. That is true only if the car
    is deploying at the rule maximum there. A car that runs out of energy and derates
    (speed FALLING at full throttle, "clipping") sits at dv/ds < 0 with F_drive below
    the rule maximum, and the fit would over-read the drag. Monza 2026 Q ran a
    reported 5 MJ recharge limit (press, PUBLIC), the season's lowest, so this is
    measured here, not assumed (Rule 4). Suzuka is the control: the v10 fit closed on
    its main-straight trap.

Per straight (segment_track with the Gate-1 knobs, R_CORNER / MIN_STRAIGHT), over
clean (non-held) samples, on-power = throttle >= ONPOWER_THR and brake <= ONPOWER_BRK
(the drag fit's own thresholds, imported):
  v_peak    on-power speed maximum [km/h]
  decay     v_peak - speed at the LAST on-power sample of the run that holds the peak
            [km/h]: ~0 when the car accelerates (or holds) to the braking point; > 0
            when it slows at full throttle (derate)
  plateau   length [m] of that run within PLATEAU_KMH of v_peak
At the global trap (fit_gate1_drag.pick_trap): dv/ds by fit_gate1_drag.local_dvds and
the |dv/ds| <= DVDS_TOL test the drag fit applies, over the drag fit's +-20 m window
and a +-60 m window, each with its sample count (found in the sandbox smoke run: at
~25 m sample spacing the 20 m window can be empty -> reported n/a, never silent).

Position stream (reported, no threshold registered): repeated consecutive points
(dropped before the spline by geometry.repeat_mask -- found on the first Monza run,
which crashed in splprep on 2 of 313) and the largest step between position points
with its lap position and whether it lies in a corner (a dropout there is a chord
across the corner in the world geometry).

Checks (PASS/FAIL, correctness of the probe's inputs):
  C1  lap closes: first-to-last position gap <= CLOSE_GAP_M
  C2  aligned car_data covers >= COVER_MIN of the lap
  C3  held-value spans cover <= HELD_MAX of the lap (else the probe is blind there)
Predictions (registered before the run, Rule 13; PASS / PREDICTION MISSED):
  V1  control, Suzuka: main-straight decay <= V1_DECAY_KMH (the v10 trap was valid)
  M1  Monza lap length within M1_TOL of 5793 m (F1.com circuit guide: 5.793 km)
  M2  Monza: >= 4 straights (four Straight Mode Zones on the 2026 map)
  M3  Monza: decay >= M3_DECAY_KMH on >= 2 straights (energy-starved quali)
The measured pole lap is reported; no a-priori number is registered for it.

Figures 
  probe_<key>_validation.png   x-y trace, straights numbered and coloured, closure gap
  probe_<key>_engineering.png  v(s) with on-power shading, per-straight peak / end of
                               run marked, throttle below

RUN RECORD 
First Monza run crashed in splprep ("Error on input data"): 2 repeated consecutive
positions in 313 (measured: one-line diagnostic). Fixed in geometry.smooth_xy
(repeat_mask; Suzuka bit-identical, pinned in test_world_geometry); re-run below.

Suzuka (control; output identical to the pre-fix run): session 11249, pole #12 lap 11
88.778 s, 348 points, 0 repeats, max step 68.8 m at 4987 m (telemetry hole, not a
corner). L 5761.9 m, 21 corners, 8 straights. C1 10.0 m / C2 0.994 / C3 0.309: PASS.
Trap s* 321 m, v* 321 km/h; +-20 m window 1 sample (n/a), +-60 m 4 samples dv/ds
+0.0056 <= 0.02. V1 main-straight decay 1.0 km/h: PASS. Straight 6 (hairpin ->
Spoon approach) decays 23 km/h at full throttle (301 -> 278): a mid-lap derate even
at Suzuka. Straights 7-8 inside the 3998-5752 m hole (no clean on-power sample).
Finding: the drag fit's own +-20 m dv/ds test held < 3 samples at Suzuka's trap, so
it was never exercised in v10; the +-60 m window now confirms the trap post hoc.

Monza: session 11357, pole #10 lap 17 81.786 s, 313 points, 2 repeats, max step
92.8 m at 4640 m (straight 6, not a corner). L 5746.3 m, 10 corners, 6 straights.
C1 13.9 m / C2 0.993 / C3 0.052: PASS. M1 L within 1.5 % of 5793 (-0.8 %; Suzuka is
-0.8 % of its 5807 m too): PASS. M2 6 straights >= 4: PASS. M3 2 straights with decay
>= 5 km/h: PASS -- straight 1 (main, wraps) peak 342 km/h at 431 m then 9 km/h down at
full throttle to the end of the run; straight 5 5 km/h; straight 6 4 km/h; 2-4 none.
Trap s* 431 m, v* 342 km/h: +-20 m 2 samples (n/a), +-60 m 5 samples dv/ds -0.0039.
Reading: the Monza trap is the START of a full-throttle decay, not a held top speed
(Suzuka's: plateau 184 m, decay 1 km/h). The trap-equilibrium premise (rule-maximum
deploy at v*) is therefore not shown at Monza; the q_d method is decision 29c.

Melbourne 
  AU1  lap length within 1.5 % of 5278 m (centreline; Suzuka and Monza read -0.8 %)
  AU2  >= 5 straights (five Straight Mode zones: start/finish, T2-T3, T5-T6, T8-T9,
       T10-T11)
  AU3  decay >= 5 km/h at full throttle on >= 2 straights (super clipping, 7 MJ cap)
  AU4  the largest decay >= 20 km/h (press: up to 50 km/h lost on a straight)
This run is also Gate 2b's measured observation: decay at full throttle per straight
is the super-clipping signature, read from throttle and speed (OpenF1 car_data), not
from the car's line (Gate 2a showed OpenF1 x, y cannot show a line).

Melbourne RUN RECORD (data\\probe_melbourne.txt): session 11230, pole #63 lap 21
78.518 s, 293 points, 0 repeats, max step 42.2 m at 1553 m (not a corner). L 5239.1 m,
15 corners, 7 straights. C1 1.6 m / C2 0.987 / C3 0.000: PASS. AU1 5239 within 1.5 %
of 5278 (-0.7 %): PASS. AU2 7 >= 5: PASS. AU3 3 straights with decay >= 5 km/h: PASS.
AU4 largest decay 52.0 km/h: PASS. Per straight (peak -> end of the on-power run):
  1  527-1018 m   304 -> 304 (0)       5  3432-4044 m  301 -> 292 (9)
  2  1478-1807 m  269 -> 262 (7)       6  4145-4314 m  234 -> 234 (0)
  3  2149-2743 m  327 -> 327 (0)       7  4827-302 m   298 -> 298 (0), plateau 262 m
  4  2754-3232 m  326 -> 274 (52)
Straights 3 and 4 are one full-throttle run (T6 exit through the T8 kink to T9) that
segment_track splits at the kink; on it the car peaks at 327 km/h (2619 m) and loses
52 km/h at 100 % throttle before T9: the reported T8-T9 super clipping, measured.
Trap s* 2619 m, v* 327.0 km/h: +-20 m 1 sample (n/a), +-60 m 3 samples dv/ds +0.0133.
Reading for the drag method (decision 76): the trap is the START of the 52 km/h
decay (deploy -> harvest there), and the one plateau (main straight) holds 298 km/h,
below the 327 reached elsewhere, so no measured trap is at a known deploy level;
decision 76 (a): Melbourne carries Suzuka's drag bracket, ASSUMED transfer.

Run (repo root):
  .venv\\Scripts\\python scripts\\probe_circuit.py --circuit suzuka > data\\probe_suzuka.txt 2>&1
  .venv\\Scripts\\python scripts\\probe_circuit.py --circuit monza  > data\\probe_monza.txt 2>&1
  .venv\\Scripts\\python scripts\\probe_circuit.py --circuit melbourne > data\\probe_melbourne.txt 2>&1
"""
import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fit_gate1_drag import (DVDS_TOL, ONPOWER_BRK, ONPOWER_THR,  # noqa: E402
                            local_dvds, pick_trap)
from plot_gate1_qss import (MIN_STRAIGHT, R_CORNER, build_world,  # noqa: E402
                            held_value_mask)

from stresstest.world.align import align_car_data                  # noqa: E402
from stresstest.world.circuits import get_circuit                  # noqa: E402
from stresstest.world.openf1 import load_car_data, load_fastest_lap_xy  # noqa: E402
from stresstest.world.segment import segment_track                 # noqa: E402

HERE = Path(__file__).resolve().parent
MS_TO_KMH = 3.6
PLATEAU_KMH = 1.0          # plateau = on-power run within this of v_peak
TRAP_HALF_FIT = 20.0       # m; local_dvds default, the window fit_gate1_drag uses
TRAP_HALF_WIDE = 60.0      # m; car_data (~3.7 Hz) is ~25 m apart at 330 km/h, so the
                           # 20 m window can hold < 3 samples (then n/a, reported)
# ---- checks / predictions, registered before the run (Rules 13, 25) ----
CLOSE_GAP_M = 30.0         # C1 (Suzuka's open reference was ~13 m short, Debug #46)
COVER_MIN = 0.95           # C2
HELD_MAX = 0.40            # C3 (Suzuka's hole 3998-5752 m is ~30 % of the lap)
V1_DECAY_KMH = 2.0
M1_LEN_M, M1_TOL = 5793.0, 0.015
M3_DECAY_KMH, M3_MIN_N = 5.0, 2
AU1_LEN_M, AU1_TOL = 5278.0, 0.015   # FIA event circuit map: centreline 5.278 km
AU2_MIN_STRAIGHTS = 5                # five Straight Mode zones (F1.com circuit guide)
AU3_DECAY_KMH, AU3_MIN_N = 5.0, 2    # super clipping at full throttle (press)
AU4_MAX_DECAY_KMH = 20.0             # press: up to 50 km/h lost on a straight


# ----------------------------------------------------------------- kernel -------
def in_span(s, s0, s1, wraps):
    """Mask of s inside a segment [s0, s1] on the lap axis (wrapping across s = 0)."""
    s = np.asarray(s, float)
    return ((s >= s0) | (s <= s1)) if wraps else ((s >= s0) & (s <= s1))


def unwrap_order(s, mask, s0, wraps, L):
    """Indices of the masked samples in driving order (a wrapped segment's part
    after s = 0 follows its part before)."""
    idx = np.flatnonzero(mask)
    key = np.asarray(s, float)[idx]
    if wraps:
        key = np.where(key >= s0, key - s0, key + L - s0)
    return idx[np.argsort(key, kind="stable")]


def straight_profile(s, v_kmh, on, ok, s0, s1, wraps, L):
    """Peak / decay / plateau of one straight. s, v_kmh, on (on-power), ok (clean)
    are per-sample arrays on the lap axis. Returns None if the straight holds no clean
    on-power sample."""
    idx = unwrap_order(s, in_span(s, s0, s1, wraps) & ok, s0, wraps, L)
    if len(idx) == 0:
        return None
    on_i = on[idx]
    if not on_i.any():
        return None
    v_i = v_kmh[idx]
    k_pk = int(np.argmax(np.where(on_i, v_i, -np.inf)))
    a = k_pk
    while a - 1 >= 0 and on_i[a - 1]:
        a -= 1
    b = k_pk
    while b + 1 < len(idx) and on_i[b + 1]:
        b += 1
    run = np.arange(a, b + 1)
    s_run = np.asarray(s, float)[idx[run]]
    if wraps:
        s_run = np.where(s_run >= s0, s_run - s0, s_run + L - s0)
    near = run[v_i[run] >= v_i[k_pk] - PLATEAU_KMH]
    s_near = np.asarray(s, float)[idx[near]]
    if wraps:
        s_near = np.where(s_near >= s0, s_near - s0, s_near + L - s0)
    return dict(v_peak=float(v_i[k_pk]), s_peak=float(s[idx[k_pk]]),
                v_end=float(v_i[b]), s_end=float(s[idx[b]]),
                decay=float(v_i[k_pk] - v_i[b]),
                plateau=float(s_near.max() - s_near.min()),
                run_len=float(s_run.max() - s_run.min()))


def verdict(ok):
    return "PASS" if ok else "FAIL"


def pred(ok):
    return "PASS" if ok else "PREDICTION MISSED"


# ----------------------------------------------------------------- driver -------
def probe(key):
    circ = get_circuit(key)
    trace = load_fastest_lap_xy(circ.year, circ.country, circ.session,
                                circuit=circ.openf1_short)
    car = load_car_data(circ.year, circ.country, circ.session, circuit=circ.openf1_short)
    world = build_world(trace)
    aligned = align_car_data(trace, car)
    bad = held_value_mask(aligned.speed)
    L = world["lap_length"]
    geo, scale = world["geo"], world["scale"]
    segs = segment_track(geo.s, geo.kappa, r_corner=R_CORNER, min_straight=MIN_STRAIGHT)
    straights = [sg for sg in segs if sg.kind == "straight"]

    s = np.asarray(aligned.s, float)
    v_kmh = np.asarray(aligned.speed, float) * MS_TO_KMH
    thr = np.asarray(aligned.throttle, float)
    brk = np.asarray(aligned.brake, float)
    ok = ~bad
    on = (thr >= ONPOWER_THR) & (brk <= ONPOWER_BRK)

    gap = float(np.hypot(trace.x[-1] - trace.x[0], trace.y[-1] - trace.y[0]))
    step = np.hypot(np.diff(trace.x), np.diff(trace.y))
    i_mx = int(np.argmax(step))
    s_mx = float(world["s_raw"][i_mx])           # step from this point to the next
    in_corner = any(in_span(np.array([s_mx + 0.5 * step[i_mx]]), sg.s0 * scale,
                            sg.s1 * scale, sg.wraps)[0] for sg in segs if sg.kind == "corner")
    dropout = dict(n_repeat=int(np.sum(step == 0.0)), step_med=float(np.median(step)),
                   step_max=float(step[i_mx]), s_max=s_mx, i_max=i_mx, in_corner=in_corner)
    cover = float((s.max() - s.min()) / L) if len(s) > 1 else 0.0
    held = float(np.sum(np.diff(s)[bad[1:]]) / L) if bad.any() else 0.0

    rows = []
    for n, sg in enumerate(straights, 1):
        s0, s1 = sg.s0 * scale, sg.s1 * scale
        prof = straight_profile(s, v_kmh, on, ok, s0, s1, sg.wraps, L)
        rows.append(dict(n=n, s0=s0, s1=s1, length=sg.length * scale, wraps=sg.wraps,
                         prof=prof))

    i_t, s_t, v_t = pick_trap(aligned, bad)
    v_ok = np.asarray(aligned.speed, float)[ok]
    trap_d = []
    for half in (TRAP_HALF_FIT, TRAP_HALF_WIDE):
        n_pts = int(np.sum(np.abs(s[ok] - s_t) <= half))
        trap_d.append((half, n_pts, local_dvds(s[ok], v_ok, s_t, half=half)))
    return dict(circ=circ, trace=trace, world=world, aligned=aligned, bad=bad, L=L,
                rows=rows, s=s, v_kmh=v_kmh, thr=thr, on=on, ok=ok, gap=gap,
                cover=cover, held=held, dropout=dropout, trap=(s_t, v_t * MS_TO_KMH, trap_d),
                n_corners=len(world["corners"]))


def report(r):
    c, tr = r["circ"], r["trace"]
    print(f"=== probe {c.name}: {c.year} {c.country} {c.session} (rule-free data probe) ===")
    print(f"OpenF1 session {tr.session_key}, circuit_short_name {tr.circuit!r}, "
          f"fastest lap #{tr.driver_number} lap {tr.lap_number}: {tr.lap_duration:.3f} s "
          f"(measured pole), {tr.n_raw} position points")
    print(f"lap length {r['L']:.1f} m; corners {r['n_corners']}; straights "
          f"{len(r['rows'])} (R_CORNER {R_CORNER:g} m, MIN_STRAIGHT {MIN_STRAIGHT:g} m)")
    d = r["dropout"]
    print(f"position stream: {d['n_repeat']} repeated points (dropped before the spline, "
          f"geometry.repeat_mask); step median {d['step_med']:.1f} m, max "
          f"{d['step_max']:.1f} m at s {d['s_max']:.0f} m "
          f"({'IN A CORNER: the chord cuts it' if d['in_corner'] else 'not in a corner'})")
    print(f"C1 closure gap {r['gap']:.1f} m <= {CLOSE_GAP_M:g}        : {verdict(r['gap'] <= CLOSE_GAP_M)}")
    print(f"C2 car_data covers {r['cover']:.3f} of lap >= {COVER_MIN:g} : {verdict(r['cover'] >= COVER_MIN)}")
    print(f"C3 held spans {r['held']:.3f} of lap <= {HELD_MAX:g}       : {verdict(r['held'] <= HELD_MAX)}")
    print("\n  #  s0      s1      len[m] wrap  v_peak  s_peak   v_end  decay  plateau run[m]")
    for w in r["rows"]:
        p = w["prof"]
        head = f"  {w['n']}  {w['s0']:6.0f}  {w['s1']:6.0f}  {w['length']:6.0f}  {'y' if w['wraps'] else ' '}  "
        if p is None:
            print(head + "  (no clean on-power sample)")
            continue
        print(head + f"  {p['v_peak']:6.1f}  {p['s_peak']:6.0f}  {p['v_end']:6.1f}  "
              f"{p['decay']:5.1f}  {p['plateau']:6.0f}  {p['run_len']:6.0f}")
    s_t, v_t, trap_d = r["trap"]
    print(f"\ntrap (fit_gate1_drag.pick_trap): s* {s_t:.0f} m, v* {v_t:.1f} km/h")
    for half, n_pts, dvds in trap_d:
        tag = "drag-fit window" if half == TRAP_HALF_FIT else "wide window"
        res = ("n/a (< 3 samples)" if not np.isfinite(dvds) else
               ("yes" if abs(dvds) <= DVDS_TOL else "NO"))
        print(f"  dv/ds over +-{half:g} m ({tag}, {n_pts} samples): {dvds:+.4f} 1/s; "
              f"|dv/ds| <= {DVDS_TOL:g} : {res}")

    profs = [w for w in r["rows"] if w["prof"] is not None]
    if c.key == "suzuka":
        main = next((w for w in profs if w["wraps"]),
                    max(profs, key=lambda w: w["length"], default=None))
        ok_v1 = main is not None and main["prof"]["decay"] <= V1_DECAY_KMH
        print(f"V1 main-straight decay {main['prof']['decay'] if main else float('nan'):.1f} "
              f"<= {V1_DECAY_KMH:g} km/h : {pred(ok_v1)}")
    if c.key == "monza":
        ok_m1 = abs(r["L"] / M1_LEN_M - 1.0) <= M1_TOL
        print(f"M1 lap length {r['L']:.0f} within {M1_TOL:.1%} of {M1_LEN_M:g} : {pred(ok_m1)}")
        print(f"M2 straights {len(r['rows'])} >= 4 : {pred(len(r['rows']) >= 4)}")
        n_dec = sum(w["prof"]["decay"] >= M3_DECAY_KMH for w in profs)
        print(f"M3 straights with decay >= {M3_DECAY_KMH:g} km/h: {n_dec} >= {M3_MIN_N} : "
              f"{pred(n_dec >= M3_MIN_N)}")
    if c.key == "melbourne":
        ok_a1 = abs(r["L"] / AU1_LEN_M - 1.0) <= AU1_TOL
        print(f"AU1 lap length {r['L']:.0f} within {AU1_TOL:.1%} of {AU1_LEN_M:g} : {pred(ok_a1)}")
        print(f"AU2 straights {len(r['rows'])} >= {AU2_MIN_STRAIGHTS} : "
              f"{pred(len(r['rows']) >= AU2_MIN_STRAIGHTS)}")
        n_dec = sum(w["prof"]["decay"] >= AU3_DECAY_KMH for w in profs)
        print(f"AU3 straights with decay >= {AU3_DECAY_KMH:g} km/h: {n_dec} >= {AU3_MIN_N} : "
              f"{pred(n_dec >= AU3_MIN_N)}")
        mx = max((w["prof"]["decay"] for w in profs), default=float("nan"))
        print(f"AU4 largest decay {mx:.1f} >= {AU4_MAX_DECAY_KMH:g} km/h : "
              f"{pred(mx >= AU4_MAX_DECAY_KMH)}")


def make_figures(r):
    import matplotlib.pyplot as plt
    key, name = r["circ"].key, r["circ"].name
    tr, L = r["trace"], r["L"]
    colors = plt.cm.tab10.colors

    # validation: the world the probe measured
    fig, ax = plt.subplots(figsize=(7.5, 7))
    ax.plot(tr.x, tr.y, color="0.6", lw=1.0, label="fastest-lap position trace")
    sr = r["world"]["s_raw"]
    for w in r["rows"]:
        m = in_span(sr, w["s0"], w["s1"], w["wraps"])
        col = colors[(w["n"] - 1) % 10]
        ax.plot(np.where(m, tr.x, np.nan), np.where(m, tr.y, np.nan), color=col, lw=3,
                label=f"straight {w['n']} ({w['length']:.0f} m)")
        j = np.flatnonzero(m)
        if len(j):
            jm = j[len(j) // 2]
            ax.annotate(str(w["n"]), (tr.x[jm], tr.y[jm]), fontsize=11, weight="bold",
                        color=col, xytext=(6, 6), textcoords="offset points")
    ax.plot([tr.x[0], tr.x[-1]], [tr.y[0], tr.y[-1]], "r-", lw=2,
            label=f"closure gap {r['gap']:.1f} m")
    d = r["dropout"]
    j = d["i_max"]
    ax.plot(tr.x[j:j + 2], tr.y[j:j + 2], "m-", lw=2.5,
            label=f"largest position step {d['step_max']:.1f} m")
    ax.set_aspect("equal")
    ax.set_xlabel("x [m]")
    ax.set_ylabel("y [m]")
    ax.set_title(f"{name} 2026 Q world: straights from segment_track (rule-free)")
    ax.legend(fontsize=8, loc="best")
    fig.tight_layout()
    fig.savefig(HERE / f"probe_{key}_validation.png", dpi=130)
    plt.close(fig)

    # engineering: does speed hold or fall at full throttle on each straight?
    s, v, thr, on, ok = r["s"], r["v_kmh"], r["thr"], r["on"], r["ok"]
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(11, 6.5), sharex=True,
                                 gridspec_kw=dict(height_ratios=(3, 1)))
    a1.plot(s, np.where(ok, v, np.nan), color="k", lw=1.0, label="measured speed (clean)")
    a1.plot(s, np.where(ok, np.nan, v), color="0.75", lw=1.0, label="held value (excluded)")
    a1.fill_between(s, 0, 1, where=on & ok, transform=a1.get_xaxis_transform(),
                    color="tab:green", alpha=0.12, label="on-power")
    for w in r["rows"]:
        p = w["prof"]
        if p is None:
            continue
        col = colors[(w["n"] - 1) % 10]
        a1.plot(p["s_peak"], p["v_peak"], "v", color=col, ms=8)
        a1.plot(p["s_end"], p["v_end"], "o", color=col, ms=6, mfc="none")
        a1.annotate(f"{w['n']}: decay {p['decay']:.1f}", (p["s_peak"], p["v_peak"]),
                    xytext=(0, 8), textcoords="offset points", ha="center", fontsize=8,
                    color=col)
    a1.set_ylabel("speed [km/h]")
    a1.set_title(f"{name} 2026 Q: on-power peak (v) and end of run (o); label = decay "
                 f"at full throttle [km/h]")
    a1.legend(fontsize=8, loc="lower right")
    a2.plot(s, thr, color="tab:blue", lw=0.8)
    a2.axhline(ONPOWER_THR, color="tab:blue", ls=":", lw=0.8)
    a2.set_ylabel("throttle [%]")
    a2.set_xlabel("lap distance s [m]")
    a2.set_xlim(0, L)
    fig.tight_layout()
    fig.savefig(HERE / f"probe_{key}_engineering.png", dpi=130)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--circuit", default="suzuka")
    a = ap.parse_args()
    r = probe(a.circuit)
    report(r)
    make_figures(r)
    print(f"figures: scripts/probe_{r['circ'].key}_{{validation,engineering}}.png")


if __name__ == "__main__":
    main()