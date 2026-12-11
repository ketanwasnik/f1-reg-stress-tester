"""Gate 2a: hindcast of the D-A map against the 2026 Japanese GP Spoon incident.

Decisions 72 (a) and 73 (a). Gate 2 is split: 2a here (Suzuka, Spoon, data on disk),
2b (Melbourne lift-and-coast) a later step that starts from a sourced observation.

THE OBSERVATION: in the race, on lap 22 of 53 (one report: lap 21), Bearman (Haas) closed on Colapinto (Alpine) on the
run to Spoon while the Alpine was harvesting, left the track onto the grass and hit
the barrier on the outside of Spoon. Reported speed difference ~45-50 km/h.

GATE 2a PASS = both parts (decision 73 (a); registered before the run):
  G2a-1  NEW. The position where Bearman's car leaves the track on the crash lap,
         from 2026 OpenF1 race location data mapped onto the project's Suzuka lap
         distance, lies inside W8 (registered apexes 2875 -> 3771 m, the window into
         Spoon's first apex). Outside W8: Gate 2a FAILS whatever the ranking says.
  G2a-2  ALREADY MEASURED (D-A run 1, h1_map_v20.py): W8 ranks <= 3 by the S- bound in
         every passing Suzuka cell. The sentence was written into P1 before that run;
         it held 12 / 12. Re-read here from the saved cells, reported as measured.
A-priori for G2a-1: the departure lies late in W8, about 3500-3770 m ("the short
straight that leads to" Spoon; "on the entry into the Spoon curve"). Crash lap: 22.
Disclosed with any verdict: one event; race rules (TTCS, Overtake, Boost) against a
qualifying model; the test is WHERE, not how big (the model's T2 bound is 230-258
km/h against the reported 45-50).

METHOD (G2a-1)
  Lap distance. The project's s is the chord length along the reference qualifying
  lap's (x, y) trace from the line (plot_gate1_qss.build_world: s_raw; the windows
  and the collocation mesh use the same s, L = s_raw[-1]). Race and qualifying
  location share OpenF1's circuit frame, so a race sample is mapped to s by its
  orthogonal projection onto the reference polyline (closed loop), and its offset d
  is the distance to it.
  Crossover. Suzuka crosses itself at the bridge (130R over the Degner-hairpin
  section), so a nearest-point projection can snap to the other branch. Each sample
  is projected only onto segments within [s_prev - BACK_M, s_prev + AHEAD_M] of the
  previous sample (cyclic), starting at the lap's line crossing (s = 0).
  Leaving the track, from data, not an assumed track width. Envelope env(s): the
  largest offset in each BIN_M bin over Bearman's own clean race laps (timed, not a
  pit-out lap, not a pit-in lap, not lap 1, not the crash lap). Departure: the first
  crash-lap sample whose offset exceeds env(bin) + MARGIN_M for N_CONSEC consecutive
  samples; the first of them is the departure point.
  Resolution: the location stream is ~3.7 Hz, so one sample spacing at ~300 km/h is
  ~20-25 m. A departure within one spacing of a W8 boundary is printed as such.

CHECKS (PASS / FAIL)
  K1  the reference trace projects onto itself: offset < K1_TOL_M at every point
  K2  at least N_CLEAN_MIN clean laps build the envelope
  K3  every clean lap tracks the whole lap (s rises by > 0.95 L without a jump
      larger than JUMP_M between samples)
  K4  a departure is found on the crash lap
  K5  W8 in the window build equals the registered apexes within MATCH_M
G2a-1 / G2a-2 print PASS or PREDICTION MISSED (recorded), never re-tuned.

RUN RECORD, run 1 (data\\gate2a_run.txt)
  Reference: 348 points, L 5761.9 m; K5 W8 2875 -> 3771 m PASS; K1 max offset 0.000 m
  PASS. Race: Oliver BEARMAN #87, session 11253; last lap started 21 (a-priori 22:
  PREDICTION MISSED, recorded; the one report giving lap 21 agrees with OpenF1); pit
  laps [16]. K2 17 clean laps PASS; K3 PASS; K4 FAIL: no departure on lap 21.
  Why (measured, validation figure): over the 17 clean laps the offset from the
  qualifying reference line is under ~1 m almost everywhere and under 3 m everywhere
  except 5000-5100 m. A car racing, passing and defending for 17 laps does not hold a
  line that closely: OpenF1 (x, y) behaves as a position constrained to a path, so a
  departure of a few metres onto the grass cannot appear. The method assumed a
  lateral signal the data does not carry. The ~40 m spike at 5000-5100 m is probably
  the in-lap before the lap-16 stop kept as clean (if OpenF1 numbers the stop on the
  out-lap; not checked); it lies outside W8 and leaves W8's envelope unchanged.
  Lap distance works: on the track map the crash lap follows the circuit from the line
  through the hairpin into W8, and its location stream ends inside W8, short of Spoon.
  That was seen in the figure after the run: context, not a test.
  G2a-2 (measured in D-A run 1): W8 rank 1 in 10 Suzuka cells, 2 in 2 (fast r27 and
  r27_a5 8.5 MJ): PASS.
  DECISION 74 (a): G2a-1 NOT JUDGED; GATE 2a NOT PASSED (inconclusive on location).
  The location half of the hindcast cannot be measured from public OpenF1 location as
  this method reads it. No longitudinal redefinition was registered after the run (the
  trace end had been seen, so a speed-based point would have been close to decided).

OUTPUT (data/, gitignored)
  data/gate2a/gate2a_validation.png   offset vs s: clean-lap envelope and the crash lap
  data/gate2a/gate2a_engineering.png  track map: W8 shaded, crash lap path, departure

Run (repo root; fetches and caches the 2026 Japanese GP race from OpenF1 on the
first run, then works offline):
  .venv\\Scripts\\python scripts\\gate2a_spoon.py > data\\gate2a_run.txt 2>&1
"""
import sys
from datetime import datetime
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))

OUT = ROOT / "data" / "gate2a"
W8_REGISTERED = (2875.0, 3771.0)      # plan / run 1: Suzuka W8 apex_in -> apex_out [m]
LADDER_W = 8
DRIVER_ACRONYM = "BEA"
SESSION = "Race"
LAP_PRESS = 22                        # a-priori; one report says 21
BACK_M = 50.0                         # projection search behind the previous sample
AHEAD_M = 400.0                       # ... and ahead of it (one sample at 350 km/h ~26 m)
BIN_M = 20.0                          # envelope bin
MARGIN_M = 2.0                        # above the envelope
N_CONSEC = 2                          # samples beyond it in a row
N_CLEAN_MIN = 10
JUMP_M = 200.0
K1_TOL_M = 0.5
MATCH_M = 3.0
SEARCH_S = 150.0                      # crash-lap search length after its line crossing [s]
A_PRIORI_M = (3500.0, 3770.0)


def ok(flag):
    return "PASS" if flag else "FAIL"


def pred(flag):
    return "PASS" if flag else "PREDICTION MISSED (recorded)"


# ------------------------------------------------------------------ pure ----
def cyc(x, L):
    return np.mod(x, L)


def project(xr, yr, sr, L, xq, yq, s_lo=None, s_hi=None):
    """(s, d) of the orthogonal projection of (xq, yq) onto the closed polyline
    (xr, yr) with arc length sr (sr[0] = 0, lap length L), pure. Only segments whose
    start lies in the cyclic interval [s_lo, s_hi] are candidates (None = all)."""
    xa, ya = np.asarray(xr, float), np.asarray(yr, float)
    xb, yb = np.roll(xa, -1), np.roll(ya, -1)
    sa = np.asarray(sr, float)
    seg = np.hypot(xb - xa, yb - ya)
    if s_lo is not None:
        lo, hi = cyc(s_lo, L), cyc(s_hi, L)
        span = cyc(hi - lo, L)
        mask = cyc(sa - lo, L) <= span
    else:
        mask = np.ones(len(xa), bool)
    idx = np.flatnonzero(mask & (seg > 0))
    dx, dy = xb[idx] - xa[idx], yb[idx] - ya[idx]
    t = ((xq - xa[idx]) * dx + (yq - ya[idx]) * dy) / (seg[idx] ** 2)
    t = np.clip(t, 0.0, 1.0)
    px, py = xa[idx] + t * dx, ya[idx] + t * dy
    dd = np.hypot(xq - px, yq - py)
    k = int(np.argmin(dd))
    return float(cyc(sa[idx[k]] + t[k] * seg[idx[k]], L)), float(dd[k])


def track(xr, yr, sr, L, xq, yq, s0=0.0, back=BACK_M, ahead=AHEAD_M):
    """Project a time-ordered pass sample by sample, each within [s_prev - back,
    s_prev + ahead] (the crossover guard). Returns (s, d) arrays (pure)."""
    s_out, d_out, sp = [], [], s0
    for x, y in zip(xq, yq):
        s, d = project(xr, yr, sr, L, x, y, sp - back, sp + ahead)
        s_out.append(s)
        d_out.append(d)
        sp = s
    return np.array(s_out), np.array(d_out)


def progress(s, L):
    """Cumulative forward progress of a tracked pass [m] and its largest single step
    (pure): steps are taken cyclically in (-L/2, L/2]."""
    st = np.diff(np.asarray(s, float))
    st = (st + L / 2) % L - L / 2
    return float(np.sum(st)), float(np.max(np.abs(st))) if st.size else 0.0


def envelope(s, d, L, bin_m=BIN_M):
    """Largest offset per s bin over the given samples (pure); bins with no sample
    are filled from the nearest filled bin. Returns (bin edges, env)."""
    nb = int(np.ceil(L / bin_m))
    env = np.full(nb, np.nan)
    b = np.minimum((np.asarray(s) // bin_m).astype(int), nb - 1)
    for k, dk in zip(b, d):
        env[k] = dk if np.isnan(env[k]) else max(env[k], dk)
    good = np.flatnonzero(~np.isnan(env))
    if good.size == 0:
        raise ValueError("empty envelope")
    for k in np.flatnonzero(np.isnan(env)):
        env[k] = env[good[np.argmin(np.minimum(abs(good - k), nb - abs(good - k)))]]
    return np.arange(nb + 1) * bin_m, env


def departure(s, d, env, bin_m=BIN_M, margin=MARGIN_M, n_consec=N_CONSEC):
    """Index of the first sample whose offset exceeds env(bin) + margin for n_consec
    samples in a row, or None (pure)."""
    nb = len(env)
    b = np.minimum((np.asarray(s) // bin_m).astype(int), nb - 1)
    over = np.asarray(d) > env[b] + margin
    run = 0
    for i, o in enumerate(over):
        run = run + 1 if o else 0
        if run >= n_consec:
            return i - n_consec + 1
    return None


def in_window(s, a, b, L):
    """True iff s lies in the cyclic window [a, b] (pure)."""
    return cyc(s - a, L) <= cyc(b - a, L)


def boundary_gap(s, a, b, L):
    """Distance from s to the nearer window boundary [m] (pure)."""
    return float(min(abs((s - a + L / 2) % L - L / 2), abs((s - b + L / 2) % L - L / 2)))


# ------------------------------------------------------------------- I/O ----
def epoch(t):
    return datetime.fromisoformat(t).timestamp()


def reference():
    """Suzuka reference lap, lap distance and W8, as the windows are built."""
    from hazard_windows_suzuka import build_windows
    from stresstest.world.geometry import arc_length
    b = build_windows()
    tr = b["trace"]
    s_raw = arc_length(tr.x, tr.y)
    L = float(b["world"]["lap_length"])
    w8 = {w.index: w for w in b["wins"]}[LADDER_W]
    return dict(x=np.asarray(tr.x, float), y=np.asarray(tr.y, float), s=s_raw, L=L,
                w8=(float(w8.apex_in), float(w8.apex_out)), circ=b["circ"])


def race(circ):
    """Bearman's race laps, pit laps, location and car data (cached by openf1._get)."""
    from stresstest.world.openf1 import POS_UNIT_TO_M, _get, _session
    sk, _ = _session(circ.year, circ.country, SESSION, circ.openf1_short)
    drv = [d for d in _get("drivers", session_key=sk) if d.get("name_acronym") == DRIVER_ACRONYM]
    if len(drv) != 1:
        raise RuntimeError(f"OpenF1: {len(drv)} drivers with acronym {DRIVER_ACRONYM}")
    dn = int(drv[0]["driver_number"])
    laps = _get("laps", session_key=sk, driver_number=dn)
    pits = {int(p["lap_number"]) for p in _get("pit", session_key=sk, driver_number=dn)
            if p.get("lap_number") is not None}
    loc = [p for p in _get("location", session_key=sk, driver_number=dn)
           if p.get("x") is not None and p.get("y") is not None and p.get("date")]
    loc.sort(key=lambda p: p["date"])
    t = np.array([epoch(p["date"]) for p in loc])
    x = np.array([p["x"] for p in loc], float) * POS_UNIT_TO_M
    y = np.array([p["y"] for p in loc], float) * POS_UNIT_TO_M
    car = [c for c in _get("car_data", session_key=sk, driver_number=dn) if c.get("date")]
    car.sort(key=lambda c: c["date"])
    tc = np.array([epoch(c["date"]) for c in car])
    vc = np.array([float(c.get("speed") or 0.0) for c in car])
    return dict(sk=sk, dn=dn, name=drv[0].get("full_name", DRIVER_ACRONYM), laps=laps,
                pits=pits, t=t, x=x, y=y, tc=tc, vc=vc)


def lap_slice(rc, lap, t_end=None):
    t0 = epoch(lap["date_start"])
    t1 = t0 + float(lap["lap_duration"]) if t_end is None else t_end
    m = (rc["t"] >= t0) & (rc["t"] <= t1)
    return np.flatnonzero(m)


def clean_laps(rc, crash_n):
    keep = []
    for lp in rc["laps"]:
        n = int(lp.get("lap_number") or 0)
        if (lp.get("lap_duration") and lp.get("date_start") and n > 1 and n != crash_n
                and not lp.get("is_pit_out_lap") and n not in rc["pits"]):
            keep.append(lp)
    return keep


def g2a2():
    """G2a-2 re-read from the saved D-A cells: [(tag, rank of W8 or None)]."""
    import h1_map_v20 as hm
    out = []
    for w in hm.WORLDS:
        for st in hm.SETS:
            for cap in hm.CAPS:
                d = hm.load_cell("suzuka", w, st, cap)
                tag = f"suzuka/{w} {st} {cap:g} MJ"
                if d is None or not bool(d["checks_ok"]):
                    out.append((tag, None))
                    continue
                rk = hm.rank_desc(d["bound"])
                i = np.flatnonzero(np.asarray(d["w"]) == LADDER_W)
                out.append((tag, int(rk[i[0]]) if i.size else None))
    return out


def main():
    ref = reference()
    L = ref["L"]
    print(f"Suzuka reference lap: {len(ref['x'])} points, L {L:.1f} m; W8 "
          f"{ref['w8'][0]:.0f} -> {ref['w8'][1]:.0f} m")
    k5 = all(abs(a - b) <= MATCH_M for a, b in zip(ref["w8"], W8_REGISTERED))
    print(f"K5 W8 equals the registered apexes {W8_REGISTERED}: {ok(k5)}")
    d_self = [project(ref["x"], ref["y"], ref["s"], L, x, y)[1]
              for x, y in zip(ref["x"], ref["y"])]
    k1 = max(d_self) < K1_TOL_M
    print(f"K1 reference projects onto itself (max offset {max(d_self):.3f} m): {ok(k1)}")

    rc = race(ref["circ"])
    timed = [lp for lp in rc["laps"] if lp.get("date_start")]
    crash = max(timed, key=lambda lp: int(lp["lap_number"]))
    crash_n = int(crash["lap_number"])
    print(f"{rc['name']} #{rc['dn']}, session {rc['sk']}: last lap started = {crash_n} "
          f"(a-priori {LAP_PRESS}; press 21-22); pit laps {sorted(rc['pits'])}")

    cl = clean_laps(rc, crash_n)
    S, D, k3_bad = [], [], []
    for lp in cl:
        ix = lap_slice(rc, lp)
        s, d = track(ref["x"], ref["y"], ref["s"], L, rc["x"][ix], rc["y"][ix])
        prog, jump = progress(s, L)
        if not (prog > 0.95 * L and jump <= JUMP_M):
            k3_bad.append((int(lp["lap_number"]), round(prog), round(jump)))
            continue
        S.append(s)
        D.append(d)
    print(f"K2 clean laps for the envelope: {len(S)} (>= {N_CLEAN_MIN}): {ok(len(S) >= N_CLEAN_MIN)}")
    print(f"K3 every clean lap tracks the whole lap: {ok(not k3_bad)}"
          + (f"  dropped (lap, progress, max step): {k3_bad}" if k3_bad else ""))
    edges, env = envelope(np.concatenate(S), np.concatenate(D), L)

    t0 = epoch(crash["date_start"])
    ix = lap_slice(rc, crash, t_end=t0 + SEARCH_S)
    sc, dc = track(ref["x"], ref["y"], ref["s"], L, rc["x"][ix], rc["y"][ix])
    i = departure(sc, dc, env)
    print(f"K4 departure found on lap {crash_n}: {ok(i is not None)}")
    if i is None:
        print("G2a-1: NOT JUDGED (no departure; decision 74: OpenF1 location is too "
              "constrained laterally to show one)")
    else:
        s_dep, t_dep = sc[i], rc["t"][ix][i]
        sp = np.abs(np.diff(sc))
        spacing = float(np.median(sp[sp < JUMP_M])) if sp.size else float("nan")
        v_dep = float(np.interp(t_dep, rc["tc"], rc["vc"]))
        gap = boundary_gap(s_dep, *ref["w8"], L)
        b = int(min(s_dep // BIN_M, len(env) - 1))
        print(f"departure: s {s_dep:.0f} m, offset {dc[i]:.1f} m (envelope {env[b]:.1f} + "
              f"{MARGIN_M:g}), {t_dep - t0:.2f} s into lap {crash_n}, car_data speed "
              f"{v_dep:.0f} km/h; sample spacing ~{spacing:.0f} m; nearer W8 boundary "
              f"{gap:.0f} m away{' (within one sample)' if gap <= spacing else ''}")
        print(f"a-priori 3500-3770 m: {pred(A_PRIORI_M[0] <= s_dep <= A_PRIORI_M[1])}")
        print(f"G2a-1 departure inside W8 {ref['w8'][0]:.0f} -> {ref['w8'][1]:.0f} m: "
              f"{pred(in_window(s_dep, *ref['w8'], L))}")
    ranks = g2a2()
    for tag, r in ranks:
        print(f"   W8 rank [{tag}]: {r if r is not None else 'not judged'}")
    judged = [r for _, r in ranks if r is not None]
    print(f"G2a-2 W8 rank <= 3 in every passing Suzuka cell ({len(judged)} judged; measured "
          f"in D-A run 1): {pred(bool(judged) and all(r <= 3 for r in judged))}")
    if i is not None:
        both = in_window(s_dep, *ref["w8"], L) and bool(judged) and all(r <= 3 for r in judged)
        print(f"GATE 2a: {'PASS' if both else 'FAIL'}")
    else:
        print("GATE 2a: NOT PASSED (inconclusive on location: G2a-1 not judged)")
    figures(ref, edges, env, S, D, sc, dc, i, rc, ix)


def figures(ref, edges, env, S, D, sc, dc, i, rc, ix):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    OUT.mkdir(parents=True, exist_ok=True)
    tag = "v20 · Gate 2a · 2026 Japanese GP race (OpenF1) · Suzuka reference lap"
    a, b = ref["w8"]
    fig, ax = plt.subplots(figsize=(11, 4.5))
    for s, d in zip(S, D):
        ax.plot(s, d, ".", ms=1.5, color="0.7")
    ax.step(edges[:-1], env, where="post", color="k", lw=0.8, label="clean-lap envelope")
    ax.step(edges[:-1], env + MARGIN_M, where="post", color="k", lw=0.8, ls="--",
            label=f"envelope + {MARGIN_M:g} m")
    ax.plot(sc, dc, "o-", ms=2.5, lw=0.8, color="C3", label="crash lap")
    if i is not None:
        ax.plot(sc[i], dc[i], "kx", ms=10, mew=2, label="departure")
    ax.axvspan(a, b, color="C0", alpha=0.12, label="W8")
    ax.set_xlim(0, ref["L"])
    ax.set_ylim(0, max(30.0, float(np.nanmax(env)) * 1.5))
    ax.set_xlabel("lap distance s [m]")
    ax.set_ylabel("offset from reference lap [m]")
    ax.set_title("Bearman: offset from the reference lap, clean race laps vs the crash lap")
    ax.legend(fontsize=7, loc="upper left")
    fig.text(0.99, 0.01, tag, ha="right", va="bottom", fontsize=7, color="0.45")
    fig.tight_layout()
    fig.savefig(OUT / "gate2a_validation.png", dpi=150)
    plt.close(fig)
    fig, ax = plt.subplots(figsize=(8, 7))
    ax.plot(ref["x"], ref["y"], color="0.6", lw=1, label="reference lap")
    m = in_window(ref["s"], a, b, ref["L"])
    ax.plot(ref["x"][m], ref["y"][m], color="C0", lw=4, alpha=0.5, label="W8")
    ax.plot(rc["x"][ix], rc["y"][ix], "-", color="C3", lw=1, label="crash lap")
    if i is not None:
        ax.plot(rc["x"][ix][i], rc["y"][ix][i], "kx", ms=12, mew=2, label="departure")
    ax.set_aspect("equal")
    ax.set_xlabel("x [m]")
    ax.set_ylabel("y [m]")
    ax.set_title("Suzuka: W8 (into Spoon) and Bearman's crash lap")
    ax.legend(fontsize=8)
    fig.text(0.99, 0.01, tag, ha="right", va="bottom", fontsize=7, color="0.45")
    fig.tight_layout()
    fig.savefig(OUT / "gate2a_engineering.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main()