"""Gate 1 step 6: optimal v(s) vs three-pass vs measured on the ds-4 best laps, with
the lap-time gap split by where it sits (R26 Suzuka Q, T2 laps vs the real lap).

Why. Step 5 drew this overlay on the old ds-10 lap. The laps now trusted are the ds-4
best-of-starts laps (mesh_convergence.load_best: 8.5 MJ base 92.962 s, 4 MJ cont
94.928 s). At lap level the gap to the real car is known (measured 88.78 s, three-pass
91.781 s, the -3.38 % point-mass apex bias); WHERE along the lap it sits is not. Output
A's headline is a peak speed on the long straights (W8, W10, W14), so it is credible
only if the model's straights look like the real car's and the deficit lives where the
point mass is known to be wrong (the tyre-limited arcs). No solve is run here.

Design
  laps      measured: data/mesh_conv/R26-<form>/measured.npz (written by
            mesh_convergence.setup(): the flatline-guarded measured speed on the ds-2
            grid, NaN over the excluded span, and the three-pass on the same grid);
            optimal: load_best(RES, 4, cap) for both caps; measured lap time and the
            windows from the cached OpenF1 lap (hazard_windows_suzuka.build_windows).
  mesh      everything compared on the ds-4 collocation nodes 0..N-1 (unique, uniform
            h = L/N): the optimal laps live there; measured and three-pass are
            interpolated onto them (linear; measured from finite samples only, then
            NaN again over the excluded span). A node is CLEAN iff it lies outside the
            span; every gap figure is over clean nodes only.
  windows   a window is its apex interval (hazard.windows.window_nodes), mapped to the
            ds-4 mesh -- the same stretches of track as output A. A window is CLEAN if
            all its nodes are clean, PARTIAL if some are, UNMEASURED if none.

Derivation
  Lap-time gap. With t = int ds / v (dt/ds = 1/v; Casanova 2000, Cranfield PhD, ch. 3),
  the time gap of a model lap to the measured one over an arc set S is
      dT(S) = int_S (1/v_model - 1/v_meas) ds  ~=  sum_{i in S} h (1/v_mod,i - 1/v_meas,i)
  -- the node rule on a uniform periodic mesh, identical to the trapezoid on a closed
  lap (v_N = v_0). It is additive over any partition of S, so splitting the clean arc
  into classes splits the gap exactly (C3).
  Class map. One map for every comparison, from the 8.5 MJ optimal lap's own regime:
  a node is TYRE-LIMITED iff its friction-circle utilisation
      u = sqrt(F_x^2 + F_y^2) / (mu N),  F_y = m v^2 |kappa|,  N = m g cos(theta) + q_l v^2
  (grip.normal_load / grip.lateral_force; the kernel's own circle, collocation
  _grip_sq_margin; Milliken & Milliken, RCVD ch. 2) is >= U_GRIP, else POWER-LIMITED
  (powertrain, drag, energy or coasting set the speed). The QSS critical-point
  picture (Brayshaw & Harrison 2005) says the point-mass apex bias acts where the tyre
  is the limit and the energy cap acts where the powertrain is: the split tests that.
  One map for all pairs keeps the partition identical, so class shares of different
  pairs can be compared.
  Known coupling (disclosed, not removed): a slower corner exit lowers speed on the
  following straight, so part of the corner deficit is booked as power-limited time
  (carry-over). It decays along a straight as v approaches the drag-power equilibrium,
  which is why the per-window PEAK speed is reported separately from the gap.
  Apex speed. Minimum speed within +-APEX_HALF_M of each non-flat apex (the window
  ends), for each lap: a corner-minimum metric that does not need the measured line's
  apex to sit on the geometric one.
  Peak speed. Node maximum over each window (as output A's phi, unsmoothed).

Correctness (PASS / FAIL), registered before the run:
  C1 inputs: both ds-4 laps success at nominal eps on the collo_world ds-4 mesh
     (|ds| <= 1e-6 m); one lap length across measured.npz, laps and world (1e-6 m);
     references reproduce: three-pass 91.781 s, laps 92.962 / 94.928 s, measured
     88.78 s (each to TOL_REF_S)
  C2 integration: |sum h / v - lap| <= REL_INT x lap for both optimal laps and the
     three-pass interpolated onto the ds-4 nodes
  C3 partition: every clean node in exactly one class; class gaps sum to the total
     (1e-9 s)
  C4 windows: 15 windows; every window has >= MIN_NODES ds-4 nodes; every ds-4 node
     belongs to at least one window (the windows tile the lap)
  C5 optimal laps grip-feasible: max u <= 1 + U_FEAS_TOL
  A failed check blocks the verdicts, not the data (Debug #34): tables and figures are
  still produced, labelled PARTIAL.

A-priori, registered before the run:
  P1 clean-arc gap, three-pass - measured, in CLEAN_GAP_3P_S (full lap 3.00 s; the
     excluded span is 30 % of the distance)
  P2 clean-arc gap, optimal 8.5 - three-pass (the energy cost; 1.18 s full lap), in
     CLEAN_GAP_E85_S
  P3 tyre-limited share of the three-pass - measured gap in SHARE_GRIP_3P (apex bias
     lives in tyre-limited arcs; carry-over books some on the straights)
  P4 power-limited share >= SHARE_POWER_MIN of the optimal 8.5 - three-pass gap AND of
     the optimal 4 - optimal 8.5 gap (energy costs live on the straights)
  P5 corner minima: median (three-pass - measured) over clean apexes in APEX_DEF_KMH,
     and >= APEX_NEG_FRAC of clean apexes negative
  P6 corner minima: median |optimal 8.5 - three-pass| over clean apexes <= APEX_OPT_3P_KMH
     (same lateral ceiling)
  P7 optimal 8.5 <= three-pass + BOUND_KMH on >= BOUND_FRAC of clean power-limited nodes
     (the three-pass deploys the full C5.2.8 curve everywhere on power, unbudgeted)
  P8 window coverage: W8 and W10 CLEAN, W14 PARTIAL
  P9 headline peaks, on each CLEAN headline window: optimal 8.5 - measured in
     PEAK_OPT85_KMH, and optimal 4 <= optimal 8.5 + PEAK_OPT4_TOL_KMH
  Reported, not judged: the window holding the clean measured top speed is where q_d
  was closed (Gate-1 step 4), so the three-pass peak there agrees BY CONSTRUCTION; it
  is labelled, never counted as validation.

Two graphs, into scripts/:
  gate1_step6_validation.png   v(s): measured, three-pass, optimal 8.5 / 4, span and
                               windows marked; residuals to measured below
  gate1_step6_engineering.png  cumulative clean-arc gap vs measured with tyre-limited
                               arcs shaded; per-window peak-speed difference to measured

RESULTS (R26 Suzuka Q, ds 4; recorded)
  Run 1 (19 Nov 2026). C1-C5 PASS. P2, P4, P6, P7 PASS; P1, P3, P5, P8, P9 MISSED.
  Two faults found from its figures, fixed before run 2 (predictions unchanged):
    (i)  measured mask: the ds-2 resample's linear bridge across the flatline leaked
         into the nodes past the span edges (a 184 km/h stub, +110 km/h residual);
         now the raw guarded samples + the hazard.windows gap rule.
    (ii) PARTIAL window peaks compared the model over the whole window with the
         measured over its clean part (W10 read +130 km/h); now both over clean nodes.
  Run 2 (20 Nov 2026), the record. C1-C5 PASS (references reproduced; node rule
  +0.1 ms; max u 1.00000). Clean nodes 987 / 1440 (68.5 %).
    clean-arc gap [s]      total   tyre   power      (u >= 0.99 on 23.5 % of nodes)
      three-pass - meas    3.105  3.753  -0.648
      opt 8.5 - meas       3.963  3.614   0.349
      opt 4 - meas         5.375  3.629   1.745
      opt 8.5 - three-pass 0.858 -0.139   0.996
      opt 4 - opt 8.5      1.411  0.015   1.396      (shares stable at u 0.98 / 0.995)
    P1 3.105 s (1.6-2.8) MISSED: the whole 3.0 s lap gap sits on the clean arc.
    P2 0.858 s PASS.  P3 tyre share 1.21 (0.45-0.85) MISSED: the model loses 3.75 s
    in tyre-limited arcs and gains 0.65 s on the straights.
    P4 power share 1.16 / 0.99 PASS: both energy costs live on the straights.
    P5 corner minima 3p - meas median -52.1 km/h, all 11 negative MISSED (hairpin
    -1.8; T1 -76; Esses -48..-75; Dunlop -55; Degner -61; Spoon entry -39).
    P6 0.51 km/h PASS.  P7 0.995 (worst +3.0 km/h) PASS.
    P8 MISSED: W10 starts at 3906 m, 92 m before the span (should have been counted
    from the code path, not predicted).  P9 W8 opt 8.5 - meas +9.8 km/h MISSED
    (opt 4 - opt 8.5 -20.3 held).
  Verdict: correctness PASS; internal consistency PASS (energy acts on the
  straights, the optimum respects the full-deploy bound, apex speeds identical
  across laps); realism MISSED -- corners far too slow (median -52 km/h, beyond
  any point-mass apex bias; the -3.4 % lap agreement is two opposite errors), and
  straights too fast after them (W5 311 vs 283 km/h from a 55 km/h slower exit).
  Output A: W8 (hairpin exit, the one matching corner) is the credible headline
  window; W10 starts from a Spoon exit 39 km/h slow; W14's entry is unmeasured.
  Next: corner-speed diagnosis (curvature vs grip fit), handover decision 22.

Run:  .venv\\Scripts\\python scripts\\gate1_step6.py > data\\gate1_step6.txt
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from stresstest.hazard.windows import GAP_FACTOR, MIN_NODES, window_nodes
from stresstest.physics.grip import G_STD, lateral_force, normal_load

HERE = Path(__file__).resolve().parent

VERSION = "R26"                     # rule version of the laps (Rule 21)
DS = 4.0                            # m; the trusted mesh
CAPS = (8.5, 4.0)                   # C5.2.10 sweep values on disk, MJ
CLASS_CAP = 8.5                     # the lap whose regime defines the class map
HEADLINE = (8, 10, 14)              # output A headline windows
N_WIN = 15                          # the committed Group-3 window count
MS_TO_KMH = 3.6

# references (handover v12 / v14), C1
REF_3P_S = 91.781
REF_LAP_S = {8.5: 92.962, 4.0: 94.928}
REF_MEAS_S = 88.78
TOL_REF_S = 0.005                   # the refs are quoted to 1 ms (measured to 10 ms)
TOL_S_M = 1e-6
REL_INT = 1e-3                      # C2: 0.1 % of the lap (mesh_convergence REL_TOL)
TOL_SUM_S = 1e-9                    # C3
U_FEAS_TOL = 1e-3                   # C5

# knobs (Rule 24): diagnostics only, sensitivity printed
U_GRIP = 0.99                       # tyre-limited if utilisation >= this
U_GRIP_SENS = (0.98, 0.995)
APEX_HALF_M = 50.0                  # corner-minimum neighbourhood, +- m

# a-priori (Rule 13)
CLEAN_GAP_3P_S = (1.6, 2.8)         # P1
CLEAN_GAP_E85_S = (0.6, 1.1)        # P2
SHARE_GRIP_3P = (0.45, 0.85)        # P3
SHARE_POWER_MIN = 0.70              # P4
APEX_DEF_KMH = (-25.0, -3.0)        # P5
APEX_NEG_FRAC = 0.75                # P5
APEX_OPT_3P_KMH = 3.0               # P6
BOUND_KMH = 2.0                     # P7
BOUND_FRAC = 0.95                   # P7
COVER_PRED = {8: "CLEAN", 10: "CLEAN", 14: "PARTIAL"}   # P8
PEAK_OPT85_KMH = (-15.0, 3.0)       # P9
PEAK_OPT4_TOL_KMH = 0.5             # P9


# ----------------------------------------------------------------------------- inputs
def load_inputs():
    """Everything the analysis needs, from disk + the cached OpenF1 lap (user's machine)."""
    from collocate_gate1 import collo_world
    from hazard_windows_suzuka import build_windows
    from mesh_convergence import EPS_COEF, POLISH_RATIO, load_best, results_dir
    from plot_gate1_qss import COUNTRY, SESSION, YEAR
    from stresstest.world.openf1 import load_fastest_lap_xy

    res_dir = results_dir(VERSION)
    meas = dict(np.load(res_dir / "measured.npz", allow_pickle=False))
    from stresstest.physics.setup_stamp import check_stamp
    check_stamp(meas, "measured.npz")
    b = build_windows()
    s4, kappa4, theta4, L = collo_world(b["world"], DS)
    laps = {}
    for cap in CAPS:
        try:
            d, start = load_best(res_dir, DS, cap)
        except FileNotFoundError as e:
            print(f"!! {e}")
            continue
        if "f_x" not in d:
            raise KeyError(f"ds{DS:g} {cap:g} MJ best lap ({start}) has no f_x: the class "
                           "map needs the tyre force (re-save the lap with every field)")
        laps[cap] = dict(s=d["s"], v=d["v"], f_x=d["f_x"], lap=float(d["lap"]),
                         start=start, success=bool(d["success"]),
                         eps_final=float(d["eps_final"]), h=float(d["h"]),
                         eps_nominal=EPS_COEF * float(d["h"]) / POLISH_RATIO)
    trace = load_fastest_lap_xy(YEAR, COUNTRY, SESSION)
    return dict(res_dir=res_dir, L=float(L), s4=s4, kappa4=kappa4, theta4=theta4,
                m=b["m"], mu=b["grip"].mu, q_l=b["grip"].q_l,
                s_u=meas["s"], v_meas_u=meas["v_meas"], span=meas["span"],
                s_3p=meas["s_3p"], v_3p=meas["v_3p"], lap_3p=float(meas["lap_3p"]),
                L_meas=float(meas["L"]), lap_meas=float(trace.lap_duration),
                s_raw=b["s_meas"], v_raw=b["v_meas"],
                wins=[(w.index, w.apex_in, w.apex_out) for w in b["wins"]], laps=laps)


# --------------------------------------------------------------------------- analysis
def utilisation(m, v, kappa, theta, mu, q_l, f_x):
    """Friction-circle utilisation sqrt(F_x^2 + F_y^2) / (mu N) (the kernel's circle)."""
    n = normal_load(m, v, theta, q_l, G_STD)
    return np.hypot(f_x, lateral_force(m, v, kappa)) / (mu * n)


def _clean_mask(s, span):
    lo, hi = float(span[0]), float(span[1])
    if not (np.isfinite(lo) and np.isfinite(hi)):
        return np.ones(len(s), bool)
    return ~((s >= lo) & (s <= hi))


def _in_gap(s, s_samples, L):
    """True where node s lies in a gap between consecutive samples (cyclic) longer than
    GAP_FACTOR x the median sample spacing (hazard.windows approach rule)."""
    ss = np.sort(np.mod(np.asarray(s_samples, float), L))
    gaps = np.diff(np.r_[ss, ss[0] + L])
    tol = GAP_FACTOR * float(np.median(gaps))
    k = np.searchsorted(ss, np.mod(s, L), side="right") - 1      # sample before s
    return gaps[k % len(ss)] > tol


def analyse(inp):
    """All numbers of the report, from the inputs dict (pure: no I/O, no print)."""
    L, s4 = inp["L"], np.asarray(inp["s4"], float)
    n = len(s4) - 1 if np.isclose(s4[-1], L) else len(s4)
    s = s4[:n]
    h = L / n
    kap, th = np.asarray(inp["kappa4"])[:n], np.asarray(inp["theta4"])[:n]
    # measured onto the ds-4 nodes, from the raw guarded samples (held values already
    # removed): a node is CLEAN unless it lies inside a sample gap longer than
    # GAP_FACTOR x the median spacing -- the hazard.windows rule, one source. (Run 1
    # used the ds-2 resample, whose linear bridge across the flatline leaked into the
    # few nodes past the span edge.)
    clean = _clean_mask(s, inp["span"]) & ~_in_gap(s, inp["s_raw"], L)
    sr = np.mod(np.asarray(inp["s_raw"], float), L)
    o = np.argsort(sr)
    v_meas = np.interp(s, sr[o], np.asarray(inp["v_raw"], float)[o], period=L)
    v_meas[~clean] = np.nan
    v_3p = np.interp(s, np.asarray(inp["s_3p"], float), np.asarray(inp["v_3p"], float),
                     period=L)

    out = dict(L=L, n=n, h=h, s=s, clean=clean, v_meas=v_meas, v_3p=v_3p, laps={},
               checks={}, notes=[])
    ck = out["checks"]

    # C1 / C2 / C5 per optimal lap
    c1, c2, c5 = [], [], []
    for cap, d in inp["laps"].items():
        sl = np.asarray(d["s"], float)
        same_mesh = len(sl) == len(s4) and float(np.max(np.abs(sl - s4))) <= TOL_S_M
        nominal = np.isclose(d["eps_final"], d["eps_nominal"])
        ref_ok = abs(d["lap"] - REF_LAP_S[cap]) <= TOL_REF_S
        c1.append(same_mesh and d["success"] and bool(nominal) and ref_ok
                  and abs(sl[-1] - L) <= TOL_S_M)
        v = np.asarray(d["v"], float)[:n]
        fx = np.asarray(d["f_x"], float)[:n]
        lap_int = float(np.sum(h / v))
        c2.append(abs(lap_int - d["lap"]) <= REL_INT * d["lap"])
        u = utilisation(inp["m"], v, kap, th, inp["mu"], inp["q_l"], fx)
        c5.append(float(np.max(u)) <= 1.0 + U_FEAS_TOL)
        out["laps"][cap] = dict(v=v, u=u, lap=d["lap"], lap_int=lap_int,
                                start=d["start"], same_mesh=same_mesh,
                                nominal=bool(nominal), ref_ok=ref_ok,
                                u_max=float(np.max(u)))
    lap3_int = float(np.sum(h / v_3p))
    out["lap3_int"] = lap3_int
    c1.append(abs(inp["lap_3p"] - REF_3P_S) <= TOL_REF_S)
    c1.append(abs(inp["lap_meas"] - REF_MEAS_S) <= TOL_REF_S)
    c1.append(abs(inp["L_meas"] - L) <= TOL_S_M)
    c2.append(abs(lap3_int - inp["lap_3p"]) <= REL_INT * inp["lap_3p"])
    complete = all(c in inp["laps"] for c in CAPS)
    ck["C1"] = all(c1) and complete
    ck["C2"] = all(c2) and complete
    ck["C5"] = all(c5) and complete

    # class map (from the CLASS_CAP lap) and gaps
    cls_lap = out["laps"].get(CLASS_CAP)
    if cls_lap is not None:
        grip_m = cls_lap["u"] >= U_GRIP
    else:
        grip_m = np.zeros(n, bool)
        out["notes"].append(f"no {CLASS_CAP:g} MJ lap: class map unavailable")
    out["grip"] = grip_m
    curves = {"three-pass": v_3p}
    curves.update({f"opt {c:g}": out["laps"][c]["v"] for c in CAPS if c in out["laps"]})

    def dt_nodes(va, vb):            # per-node gap of a vs b on clean nodes, s
        g = h * (1.0 / va - 1.0 / vb)
        return np.where(clean, g, 0.0)

    pairs = {"three-pass - meas": ("three-pass", None),
             "opt 8.5 - meas": ("opt 8.5", None),
             "opt 4 - meas": ("opt 4", None),
             "opt 8.5 - three-pass": ("opt 8.5", "three-pass"),
             "opt 4 - opt 8.5": ("opt 4", "opt 8.5")}
    gaps, cum = {}, {}
    c3 = True
    for name, (a, b) in pairs.items():
        if a not in curves or (b is not None and b not in curves):
            continue
        vb = np.where(clean, v_meas, 1.0) if b is None else curves[b]
        g = dt_nodes(curves[a], vb)
        tot = float(g.sum())
        gr = float(g[grip_m].sum())
        pw = float(g[~grip_m].sum())
        c3 &= abs(gr + pw - tot) <= TOL_SUM_S
        sens = {}
        for ug in U_GRIP_SENS:
            if cls_lap is not None:
                mg = cls_lap["u"] >= ug
                sens[ug] = float(g[mg].sum()) / tot if tot != 0 else np.nan
        gaps[name] = dict(total=tot, grip=gr, power=pw,
                          share_grip=gr / tot if tot != 0 else np.nan, sens=sens)
        cum[name] = np.cumsum(g)
    # every clean node in exactly one class: grip_m and ~grip_m are complements
    ck["C3"] = bool(c3) and cls_lap is not None
    out["gaps"], out["cum"], out["curves"] = gaps, cum, curves

    # windows on the ds-4 mesh
    wrows, covered = [], np.zeros(n, int)
    c4 = len(inp["wins"]) == N_WIN
    i_pk = int(np.nanargmax(v_meas)) if np.isfinite(v_meas).any() else -1
    for (k, a_in, a_out) in inp["wins"]:
        idx, wraps, wlen = window_nodes(a_in, a_out, s4, L)
        c4 &= idx.size >= MIN_NODES
        covered[idx] += 1
        cf = float(np.mean(clean[idx])) if idx.size else 0.0
        cov = "CLEAN" if cf == 1.0 else ("UNMEASURED" if cf == 0.0 else "PARTIAL")
        row = dict(w=k, a_in=a_in, a_out=a_out, len=wlen, cov=cov, clean_frac=cf,
                   fit=i_pk in set(idx.tolist()))
        # peaks over the window's CLEAN nodes for every lap (identical to the whole
        # window when CLEAN); an UNMEASURED window shows model peaks over all nodes
        # and no difference. (Run 1 took the model over the whole window but the
        # measured over the clean part only -- W10 read +130 km/h.)
        idc = idx[clean[idx]] if cf > 0 else idx
        row["pk_meas"] = (float(np.nanmax(v_meas[idc])) * MS_TO_KMH
                          if cf > 0 else np.nan)
        for nm, v in curves.items():
            row[f"pk_{nm}"] = float(np.max(v[idc])) * MS_TO_KMH
        for nm in ("three-pass - meas", "opt 8.5 - meas"):
            if nm in gaps:
                a, _ = pairs[nm]
                row[f"dt_{nm}"] = float(dt_nodes(curves[a], np.where(clean, v_meas, 1.0))
                                        [idx].sum())
        wrows.append(row)
    ck["C4"] = bool(c4) and bool(np.all(covered >= 1))
    out["wins"], out["covered"] = wrows, covered

    # corner minima at the non-flat apexes (window ends, unique)
    apexes = sorted({round(a, 6) for (_, a, _) in inp["wins"]})
    arows = []
    for a in apexes:
        dd = np.abs((s - a + L / 2) % L - L / 2)
        nb = dd <= APEX_HALF_M
        row = dict(apex=a, clean=bool(np.all(clean[nb])) and nb.any())
        row["min_meas"] = (float(np.nanmin(v_meas[nb])) * MS_TO_KMH
                           if row["clean"] else np.nan)
        for nm, v in curves.items():
            row[f"min_{nm}"] = float(np.min(v[nb])) * MS_TO_KMH
        arows.append(row)
    out["apexes"] = arows

    # P7 bound: opt 8.5 <= three-pass + BOUND on clean power-limited nodes
    if "opt 8.5" in curves:
        sel = clean & ~grip_m
        exc = (curves["opt 8.5"] - v_3p) * MS_TO_KMH
        out["bound_frac"] = float(np.mean(exc[sel] <= BOUND_KMH)) if sel.any() else np.nan
        out["bound_worst"] = float(np.max(exc[sel])) if sel.any() else np.nan
    out["fit_window"] = next((r["w"] for r in wrows if r["fit"]), None)
    out["complete"] = complete
    return out


# ----------------------------------------------------------------------------- report
def _pf(flag):
    return "PASS" if flag else "FAIL"


def _pm(flag):
    return "PASS" if flag else "PREDICTION MISSED"


def _inb(x, band):
    return bool(np.isfinite(x) and band[0] <= x <= band[1])


def report(inp, out):
    ck = out["checks"]
    print(f"=== Gate 1 step 6 [{VERSION}]: ds {DS:g} best laps vs three-pass vs measured ===")
    print(f"mesh {out['n']} nodes, h {out['h']:.4f} m, L {out['L']:.3f} m; clean nodes "
          f"{int(out['clean'].sum())} ({100 * out['clean'].mean():.1f} %); span "
          f"[{inp['span'][0]:.0f}, {inp['span'][1]:.0f}] m excluded")
    print(f"measured {inp['lap_meas']:.3f} s   three-pass {inp['lap_3p']:.3f} s "
          f"(node rule on ds 4: {out['lap3_int']:.3f})")
    for cap in CAPS:
        d = out["laps"].get(cap)
        if d is None:
            print(f"opt {cap:g} MJ: MISSING")
            continue
        print(f"opt {cap:g} MJ ({d['start']}): {d['lap']:.3f} s (node rule "
              f"{d['lap_int']:.3f}; {d['lap_int'] - d['lap']:+.4f})  mesh "
              f"{'ok' if d['same_mesh'] else 'DIFFERS'}  eps "
              f"{'nominal' if d['nominal'] else 'NOT nominal'}  ref "
              f"{'ok' if d['ref_ok'] else 'DIFFERS'}  max u {d['u_max']:.5f}")
    for c in ("C1", "C2", "C3", "C4", "C5"):
        print(f"{c} {_pf(ck[c])}")
    gate = all(ck.values())
    if not gate:
        print("!! a correctness check FAILED -> verdicts blocked; data below is PARTIAL")
    for nt in out["notes"]:
        print(f"!! {nt}")

    g = out["gaps"]
    print(f"--- clean-arc gap, class map from opt {CLASS_CAP:g} (tyre-limited: u >= "
          f"{U_GRIP}; {100 * np.mean(out['grip'][out['clean']]):.1f} % of clean nodes) ---")
    print("   pair                    total [s]   tyre [s]  power [s]  tyre share  "
          + "  ".join(f"share@{u:g}" for u in U_GRIP_SENS))
    for nm, r in g.items():
        sens = "  ".join(f"{r['sens'].get(u, np.nan):10.2f}" for u in U_GRIP_SENS)
        print(f"   {nm:22s} {r['total']:9.3f}  {r['grip']:9.3f}  {r['power']:9.3f}  "
              f"{r['share_grip']:10.2f}  {sens}")

    print("--- windows (ds-4 nodes; peaks km/h; dt clean-arc s) ---")
    print("    W  apex_in apex_out   len  coverage  meas    3p  opt8.5  opt4  "
          "3p-m  o85-m  dt3p   dt85")
    for r in out["wins"]:
        tag = " <- q_d fit (by construction)" if r["fit"] else ""
        print(f"   {r['w']:2d} {r['a_in']:8.0f} {r['a_out']:8.0f} {r['len']:5.0f}  "
              f"{r['cov']:10s} {r['pk_meas']:5.1f} {r.get('pk_three-pass', np.nan):5.1f} "
              f"{r.get('pk_opt 8.5', np.nan):6.1f} {r.get('pk_opt 4', np.nan):5.1f} "
              f"{r.get('pk_three-pass', np.nan) - r['pk_meas']:5.1f} "
              f"{r.get('pk_opt 8.5', np.nan) - r['pk_meas']:6.1f} "
              f"{r.get('dt_three-pass - meas', np.nan):5.3f} "
              f"{r.get('dt_opt 8.5 - meas', np.nan):6.3f}{tag}")

    ap = [a for a in out["apexes"] if a["clean"]]
    print(f"--- corner minima (+-{APEX_HALF_M:g} m of each non-flat apex; "
          f"{len(ap)}/{len(out['apexes'])} clean) ---")
    for a in out["apexes"]:
        print(f"   apex {a['apex']:7.0f} m  {'clean' if a['clean'] else 'span '}  meas "
              f"{a['min_meas']:6.1f}  3p {a.get('min_three-pass', np.nan):6.1f}  opt8.5 "
              f"{a.get('min_opt 8.5', np.nan):6.1f}  opt4 {a.get('min_opt 4', np.nan):6.1f}")

    # ---------------- predictions
    if not gate:
        print("predictions not judged (correctness gate failed)")
        return
    t3 = g["three-pass - meas"]
    e85 = g["opt 8.5 - three-pass"]
    e4 = g["opt 4 - opt 8.5"]
    print(f"P1 clean gap 3p - meas {t3['total']:.3f} s in {CLEAN_GAP_3P_S}: "
          f"{_pm(_inb(t3['total'], CLEAN_GAP_3P_S))}")
    print(f"P2 clean gap opt8.5 - 3p {e85['total']:.3f} s in {CLEAN_GAP_E85_S}: "
          f"{_pm(_inb(e85['total'], CLEAN_GAP_E85_S))}")
    print(f"P3 tyre share of 3p - meas {t3['share_grip']:.2f} in {SHARE_GRIP_3P}: "
          f"{_pm(_inb(t3['share_grip'], SHARE_GRIP_3P))}")
    p4a, p4b = 1 - e85["share_grip"], 1 - e4["share_grip"]
    print(f"P4 power share opt8.5 - 3p {p4a:.2f}, opt4 - opt8.5 {p4b:.2f} (>= "
          f"{SHARE_POWER_MIN}): {_pm(p4a >= SHARE_POWER_MIN and p4b >= SHARE_POWER_MIN)}")
    d3 = np.array([a["min_three-pass"] - a["min_meas"] for a in ap])
    do = np.array([abs(a["min_opt 8.5"] - a["min_three-pass"]) for a in ap])
    med3 = float(np.median(d3)) if d3.size else np.nan
    neg = float(np.mean(d3 < 0)) if d3.size else np.nan
    print(f"P5 corner minima 3p - meas: median {med3:+.1f} km/h in {APEX_DEF_KMH}, "
          f"negative {neg:.2f} (>= {APEX_NEG_FRAC}): "
          f"{_pm(_inb(med3, APEX_DEF_KMH) and neg >= APEX_NEG_FRAC)}")
    medo = float(np.median(do)) if do.size else np.nan
    print(f"P6 corner minima |opt8.5 - 3p|: median {medo:.2f} km/h (<= "
          f"{APEX_OPT_3P_KMH}): {_pm(np.isfinite(medo) and medo <= APEX_OPT_3P_KMH)}")
    print(f"P7 opt8.5 <= 3p + {BOUND_KMH} km/h on {out['bound_frac']:.3f} of clean "
          f"power-limited nodes (>= {BOUND_FRAC}; worst {out['bound_worst']:+.1f} km/h): "
          f"{_pm(out['bound_frac'] >= BOUND_FRAC)}")
    cov = {r["w"]: r["cov"] for r in out["wins"]}
    p8 = all(cov.get(w) == c for w, c in COVER_PRED.items())
    print("P8 coverage " + ", ".join(f"W{w} {cov.get(w)}" for w in COVER_PRED)
          + f" (predicted {COVER_PRED}): {_pm(p8)}")
    rows9 = [r for r in out["wins"] if r["w"] in HEADLINE and r["cov"] == "CLEAN"]
    ok9, txt = True, []
    for r in rows9:
        d85 = r["pk_opt 8.5"] - r["pk_meas"]
        d4 = r["pk_opt 4"] - r["pk_opt 8.5"]
        ok9 &= _inb(d85, PEAK_OPT85_KMH) and d4 <= PEAK_OPT4_TOL_KMH
        txt.append(f"W{r['w']} o85-m {d85:+.1f}, o4-o85 {d4:+.1f}")
    print(f"P9 headline peaks ({'; '.join(txt) or 'no clean headline window'}): "
          f"{_pm(ok9 and bool(rows9))}")
    if out["fit_window"] is not None:
        print(f"   note: W{out['fit_window']} holds the clean measured top speed -- the "
              f"q_d fit point; its three-pass peak agrees by construction")


# ---------------------------------------------------------------------------- figures
def make_figures(inp, out, partial):
    s_km = out["s"] / 1e3
    span = inp["span"]
    lab = " [PARTIAL]" if partial else ""
    col = {"three-pass": "tab:blue", "opt 8.5": "tab:red", "opt 4": "tab:orange"}

    figA, (ax, axr) = plt.subplots(2, 1, figsize=(13, 7.5), sharex=True,
                                   gridspec_kw={"height_ratios": [3, 1.3]})
    for a in (ax, axr):
        if np.all(np.isfinite(span)):
            a.axvspan(span[0] / 1e3, span[1] / 1e3, color="0.88",
                      label="measured flatline (excluded)" if a is ax else None)
        for r in out["wins"]:
            a.axvline(r["a_in"] / 1e3, color="0.6", lw=0.6, ls=":")
    for r in out["wins"]:
        mid = (r["a_in"] + r["len"] / 2) % out["L"]
        ax.text(mid / 1e3, 62, f"W{r['w']}", ha="center", fontsize=7, color="0.35")
    ax.plot(s_km, out["v_meas"] * MS_TO_KMH, color="0.3", lw=1.6, label="measured")
    for nm, v in out["curves"].items():
        ax.plot(s_km, v * MS_TO_KMH, color=col[nm], lw=1.0, label=nm)
    ax.set_ylabel("speed [km/h]")
    ax.set_ylim(50, None)
    ax.set_title(f"Gate 1 step 6: ds-{DS:g} best laps vs three-pass vs measured "
                 f"({VERSION} Suzuka Q){lab}")
    ax.legend(loc="lower right", fontsize=8, ncol=3)
    ax.grid(True, alpha=0.3)
    axr.axhline(0, color="0.5", lw=0.8)
    for nm in ("three-pass", "opt 8.5"):
        if nm in out["curves"]:
            axr.plot(s_km, (out["curves"][nm] - out["v_meas"]) * MS_TO_KMH,
                     color=col[nm], lw=0.9, label=f"{nm} - measured")
    axr.set_ylabel("model - meas [km/h]")
    axr.set_xlabel("arc length s [km]")
    axr.legend(loc="lower right", fontsize=8)
    axr.grid(True, alpha=0.3)
    figA.tight_layout()
    outA = HERE / "gate1_step6_validation.png"
    figA.savefig(outA, dpi=130)

    figB, (axc, axp) = plt.subplots(2, 1, figsize=(13, 8),
                                    gridspec_kw={"height_ratios": [1.2, 1]})
    grip = out["grip"] & out["clean"]
    for nm, c in out["cum"].items():
        if nm.endswith("- meas"):
            axc.plot(s_km, c, color=col[nm.split(" - ")[0]], lw=1.3, label=nm)
    ymax = max([float(np.max(c)) for c in out["cum"].values()] + [0.1]) * 1.05
    axc.fill_between(s_km, 0, ymax, where=grip, color="tab:green", alpha=0.12,
                     step="mid", label=f"tyre-limited (opt {CLASS_CAP:g}, u >= {U_GRIP})")
    if np.all(np.isfinite(span)):
        axc.axvspan(span[0] / 1e3, span[1] / 1e3, color="0.88")
    axc.set_ylim(min(0.0, min(float(np.min(c)) for c in out["cum"].values())), ymax)
    axc.set_xlabel("arc length s [km]")
    axc.set_ylabel("cumulative gap to measured [s]")
    axc.set_title(f"Where the lap-time gap sits (clean arc only){lab}")
    axc.legend(loc="upper left", fontsize=8)
    axc.grid(True, alpha=0.3)

    rows = out["wins"]
    x = np.arange(len(rows))
    wbar = 0.27
    for j, nm in enumerate(("three-pass", "opt 8.5", "opt 4")):
        if nm not in out["curves"]:
            continue
        y = np.array([r[f"pk_{nm}"] - r["pk_meas"] for r in rows])
        bars = axp.bar(x + (j - 1) * wbar, np.nan_to_num(y), wbar, color=col[nm],
                       label=f"{nm} - measured")
        for b, r in zip(bars, rows):
            if r["cov"] != "CLEAN":
                b.set_hatch("//")
                b.set_alpha(0.45)
    axp.axhline(0, color="0.4", lw=0.8)
    axp.set_xticks(x)
    axp.set_xticklabels([f"W{r['w']}" + ("*" if r["fit"] else "")
                         + ("" if r["cov"] == "CLEAN" else "\n(" + r["cov"].lower() + ")")
                         for r in rows], fontsize=7)
    axp.set_ylabel("window peak, model - measured [km/h]")
    axp.set_title("Per-window peak speed (hatched: not fully measured; * q_d fit window, "
                  "agrees by construction)")
    axp.legend(loc="upper left", bbox_to_anchor=(1.005, 1.0), fontsize=8)
    axp.grid(True, axis="y", alpha=0.3)
    figB.tight_layout()
    outB = HERE / "gate1_step6_engineering.png"
    figB.savefig(outB, dpi=130)
    plt.close("all")
    print(f"figures: {outA.name}, {outB.name} in scripts/")


def main():
    inp = load_inputs()
    print(f"[{VERSION}] laps: {inp['res_dir']}")
    out = analyse(inp)
    report(inp, out)
    make_figures(inp, out, partial=not all(out["checks"].values()))


if __name__ == "__main__":
    main()