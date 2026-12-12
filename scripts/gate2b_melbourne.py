"""Gate 2b (Melbourne hindcast): does the model put its energy recovery where the real
car lost speed at full throttle? Decisions 72 (a), 75 (a), 83 (a), 85.

Observation (MEASURED, probe_circuit.py Melbourne record; sources there): 2026
Australian GP qualifying, pole lap (session 11230, #63, 78.518 s). On the T6 -> T8 ->
T9 run (straights 3 + 4, 2149 -> 3232 m) the car peaks at 327 km/h at 2619 m and loses
52 km/h at 100 % throttle by 3232 m; straight 5 loses 9 km/h, straight 2 7 km/h, the
others 0 (the main straight holds a 298 km/h plateau). Press: super clipping and lifting
at the end of straights, T8-T9 / the back straight, up to ~50 km/h lost. OpenF1 gives
speed and throttle only, so the measured side cannot separate super clipping
(harvest) from clipping (deploy cut to 0).

Model (T2 legal bound, fixed car): the R26 (Issue 21) 7 MJ references of
ladder_w8 --refs-only (decision 81 (c): W3, K = 8 forced in both worlds of the
Suzuka-car transfer), ranked by flatout_index.ref_ranked, classified per node by the
D-B classifier (flatout_index.analyse_lap: stresstest.hazard.flatout.classify with the
decision 51 midpoint grip). SUPER = harvesting at full force, LIFT = force left unused.

Why location, not magnitude (decision 83 (a)): the model may super clip at 350 kW
(Issue 21: C5.2.7 / C5.2.11 only), the event may have been held to 250 kW (press,
unverified), and grip is not validated at Melbourne (decision 78 (a)). Both change how
far the car must recover energy, not on which straight it runs out.

REGISTERED BEFORE ANY REFERENCE BEYOND THE CAP CHECK IS SOLVED (decision 85)
[grip not validated at Melbourne]
  Section  a maximal run of SUPER or LIFT nodes along s (periodic), bridging gaps of up
           to GAP_NODES (2 = flatout_index.N_RAMP, 12 m at ds 6) nodes that are PART or
           FLAT; a BRAKE or GRIP node always ends a section. Size = its length in m
           (nodes x h).
  G2b-1  per world, on the best-of reference: the largest section has >= FRAC_MIN
         (50 %) of its length inside the T6 -> T9 run RUN_M (2149 -> 3232 m). No
         section at all -> FAIL.
  G2b-R  per world, G2b-1 also holds on the second-best reference (K = 8 gives eight
         laps anyway; no envelope solves: decision 81 (c) closed, the W3 envelopes are
         not run).
  Gate 2b PASS iff G2b-1 and G2b-R hold in both worlds. NOT JUDGED (Gate 2b NOT
  PASSED, inconclusive) if a world's eight starts are not all on disk, a world has
  fewer than two successful references, or the 7 MJ cap is not binding on a world's
  best-of (cap check stop rule, decision 84 (a)).
  Prediction (a-priori): Gate 2b PASS in both worlds. Basis: on an energy-limited lap
  the optimal recovery at speed sits where the drag cost of slowing is highest, at the
  end of the longest high-speed run (Limebeer, Perantoni & Rao, Int. J. Control 87(10)
  2014), and the T6 -> T9 run is Melbourne's longest (W3, 1402 m apex to apex).
  Context, printed, never judged: the share of the measured decay arc DECAY_M (2619 ->
  3232 m) covered by SUPER or LIFT; per probe straight, the model's SUPER / LIFT / PART
  metres beside the measured decay; the PART share of the main straight (does the
  model clip where the real car held a 298 km/h plateau?).
  Wording: fixed car, T2 legal bound, R26 Issue 21, 7 MJ, both bracket worlds. A PASS
  says the model recovers energy where the real car lost speed; it validates neither
  the car nor the magnitude.

FIGURES (scripts/, never committed)
  gate2b_melbourne_validation.png   v(s) of the best and second-best reference per
                                    world, SUPER / LIFT / PART nodes marked, the run
                                    and the decay arc shaded
  gate2b_melbourne_engineering.png  per probe straight: model SUPER / LIFT / PART
                                    metres (best-of, each world) beside the measured
                                    full-throttle decay

Modes (repo root):
  plan    which of the eight references per world are on disk (no OpenF1)
  report  judge and draw (needs the world build: OpenF1 cached)
  .venv\\Scripts\\python scripts\\gate2b_melbourne.py plan
  .venv\\Scripts\\python scripts\\gate2b_melbourne.py report > data\\gate2b_melbourne_report.txt 2>&1

RUN 1 RECORD (data\\gate2b_melbourne_report.txt) [grip not validated at Melbourne].
R26 Issue 21, 7 MJ, K = 8 all on disk in both worlds, 7 MJ binding on both best-ofs.
  fast  best-of 'base' 76.525 s, second 'pert2' 76.537 s; 13 sections; largest 240 m
        (2983 -> 3217 m) / 246 m (2977 -> 3217 m), 100 % inside the run:
        G2b-1 PASS, G2b-R PASS
  slow  best-of 'pert5', second 'pert2', both 87.186 s; 14 sections; largest 90 m
        (870 -> 954 m, the end of straight 1) on both, 0 % inside the run:
        G2b-1 FAIL, G2b-R FAIL
GATE 2b: FAIL. Prediction (PASS in both worlds): PREDICTION MISSED (recorded).
Context as printed (best-of): decay arc covered by SUPER/LIFT fast 39 %, slow 20 %;
main straight PART fast 49 %, slow 62 %. SUPER metres per straight 1..7: fast 162,
156, 0, 240, 192, 72, 90; slow 90, 126, 0, 120, 84, 66, 48. LIFT 0 on every straight
in both worlds.
Read from the figures after the run (context only; never a re-judgement, no
redefinition):
  (1) the model recovers energy at the end of every straight (13-14 short SUPER
      sections, LIFT nowhere); the real car's loss is concentrated on the T6 -> T9
      run (52 km/h against 9 and 7 elsewhere);
  (2) slow world: the 120 m of SUPER on straight 4 is interleaved with PART in gaps
      longer than GAP_NODES, so no section there exceeds the 90 m one on straight 1
      (PART on singular arcs is expected: stresstest.hazard.flatout docstring);
  (3) both worlds do lose about 45-50 km/h at full force on the run before T9 (fast
      about 348 -> 300, slow about 285 -> 240 km/h, read off the validation figure),
      against the measured 52 km/h, mostly as PART (deploy cut to 0) rather than
      SUPER. The criterion counted SUPER or LIFT by registration; the measured trace
      cannot separate clipping from super clipping (stated at registration).
  (4) main straight mostly PART in the model, consistent with the measured 298 km/h
      plateau.
A test built on (3) would be designed after this run: it can be registered only as a
new, labelled post-hoc test and cannot change this verdict.
"""
import argparse
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from stresstest.hazard import flatout as fo  # noqa: E402

CIRCUIT, SET = "melbourne", "r26"
WORLDS = ("fast", "slow")
GAP_NODES = 2                                   # = flatout_index.N_RAMP (test)
FRAC_MIN = 0.5
RUN_M = (2149.0, 3232.0)                        # = windows_circuit.MEL_RUN_M (test)
DECAY_M = (2619.0, 3232.0)                      # probe: trap peak -> end of on-power run
MEMBER = (fo.SUPER, fo.LIFT)
BRIDGE = (fo.PART, fo.FLAT)
# probe_circuit.py Melbourne record: (straight, s0, s1, measured decay km/h)
MEASURED = ((1, 527.0, 1018.0, 0.0), (2, 1478.0, 1807.0, 7.0), (3, 2149.0, 2743.0, 0.0),
            (4, 2754.0, 3232.0, 52.0), (5, 3432.0, 4044.0, 9.0), (6, 4145.0, 4314.0, 0.0),
            (7, 4827.0, 302.0, 0.0))
MAIN_STRAIGHT = 7
MEL_LABEL = "grip not validated at Melbourne"
PRED_PASS = True                                # Gate 2b PASS in both worlds


# ----------------------------------------------------------------- kernel -------
def in_arc(s, a, b, L):
    """Mask of s inside the cyclic arc a -> b on a lap of L."""
    s = np.mod(np.asarray(s, float), L)
    a, b = a % L, b % L
    return ((s >= a) & (s <= b)) if a <= b else ((s >= a) | (s <= b))


def sections(codes, gap=GAP_NODES):
    """Sections over N distinct periodic nodes (codes of length N): list of node-index
    arrays, each a maximal SUPER/LIFT run with gaps of <= gap PART/FLAT nodes bridged,
    in travel order; a run crossing s = 0 is one section. Pure."""
    c = np.asarray(codes, int)
    n = c.size
    mem = np.isin(c, MEMBER)
    if not mem.any():
        return []
    if mem.all():
        return [np.arange(n)]
    bridge = np.isin(c, BRIDGE)
    # bridge short gaps between members (periodic)
    fill = mem.copy()
    i0 = int(np.flatnonzero(~mem)[0])            # start scanning at a non-member
    k = 0
    while k < n:
        j = (i0 + k) % n
        if mem[j]:
            k += 1
            continue
        run = []
        while k < n and not mem[(i0 + k) % n]:
            run.append((i0 + k) % n)
            k += 1
        before, after = (run[0] - 1) % n, (run[-1] + 1) % n
        if (len(run) <= gap and mem[before] and mem[after]
                and all(bridge[r] for r in run)):
            fill[run] = True
    if fill.all():
        return [np.arange(n)]
    start = int(np.flatnonzero(~fill)[0])
    out, cur = [], []
    for k in range(1, n + 1):
        j = (start + k) % n
        if fill[j]:
            cur.append(j)
        elif cur:
            out.append(np.array(cur))
            cur = []
    if cur:
        out.append(np.array(cur))
    return out


def largest(secs, h):
    """(index, length m) of the longest section (first on a tie); (None, 0.0) if none."""
    if not secs:
        return None, 0.0
    lens = [len(x) * h for x in secs]
    i = int(np.argmax(lens))
    return i, float(lens[i])


def g2b1(codes, s, L, arc=RUN_M, frac_min=FRAC_MIN, gap=GAP_NODES):
    """G2b-1 on one lap. codes, s over the N distinct nodes; uniform h. Pure."""
    s = np.asarray(s, float)
    h = float(s[1] - s[0])
    secs = sections(codes, gap)
    i, length = largest(secs, h)
    if i is None:
        return dict(ok=False, n_sec=0, length=0.0, frac=0.0, s0=None, s1=None)
    nodes = secs[i]
    frac = float(np.mean(in_arc(s[nodes], arc[0], arc[1], L)))
    return dict(ok=bool(frac >= frac_min), n_sec=len(secs), length=length, frac=frac,
                s0=float(s[nodes[0]]), s1=float(s[nodes[-1]]))


def coverage(codes, s, L, arc, classes):
    """Share of the arc's nodes whose class is in `classes`. Pure."""
    m = in_arc(s, arc[0], arc[1], L)
    return float(np.mean(np.isin(np.asarray(codes)[m], classes))) if m.any() else 0.0


def per_straight(codes, s, L):
    """{straight: (SUPER m, LIFT m, PART m, measured decay km/h)}. Pure."""
    c = np.asarray(codes, int)
    h = float(s[1] - s[0])
    out = {}
    for n, a, b, dec in MEASURED:
        m = in_arc(s, a, b, L)
        out[n] = (float(np.sum(m & (c == fo.SUPER)) * h), float(np.sum(m & (c == fo.LIFT)) * h),
                  float(np.sum(m & (c == fo.PART)) * h), dec)
    return out


def judge(worlds):
    """worlds: {world: dict(complete, binding, laps=[(start, codes, s, L), ...] fastest
    first)}. Returns the registered rows and the verdict. Pure."""
    rows, reasons = {}, []
    for w, d in worlds.items():
        r = dict(best=None, second=None, g1=None, gr=None)
        if not d["complete"]:
            reasons.append(f"{w}: not all eight starts on disk")
        elif d["binding"] is False:
            reasons.append(f"{w}: 7 MJ not binding on the best-of (cap check stop rule)")
        elif len(d["laps"]) < 2:
            reasons.append(f"{w}: fewer than two successful references")
        else:
            (k1, c1, s1, L1), (k2, c2, s2, L2) = d["laps"][:2]
            r.update(best=k1, second=k2, b1=g2b1(c1, s1, L1), b2=g2b1(c2, s2, L2))
            r["g1"], r["gr"] = r["b1"]["ok"], r["b2"]["ok"]
        rows[w] = r
    if reasons or set(worlds) != set(WORLDS):
        if set(worlds) != set(WORLDS):
            reasons.append(f"worlds {sorted(worlds)} != {list(WORLDS)}")
        return dict(rows=rows, verdict=None, reasons=reasons)
    ok = all(r["g1"] and r["gr"] for r in rows.values())
    return dict(rows=rows, verdict=bool(ok), reasons=[])


# ----------------------------------------------------------------- driver -------
def _set_world(w):
    import flatout_index as fi
    fi.CIRCUIT, fi.WORLD = CIRCUIT, w
    return fi


def cap():
    from collocate_gate1 import energy_rules
    from stresstest.rulebook.loader import load_rulebook
    (c,) = energy_rules(load_rulebook(SET), CIRCUIT)["recharge_caps"]
    return float(c)


def on_disk(w):
    """{start: True/False} for the eight K = 8 starts (file present)."""
    import ladder_w8 as lw
    fi = _set_world(w)
    return {k: fi.lap_file(fi.ref_dir(SET), cap(), k).exists() for k in lw.STARTS_K8}


def plan():
    print(f"=== Gate 2b references (R26, {cap():g} MJ, K = 8) [{MEL_LABEL}] ===")
    for w in WORLDS:
        d = on_disk(w)
        print(f"  {w}: {sum(d.values())}/8 on disk; missing: "
              f"{[k for k, v in d.items() if not v] or 'none'}")


def collect():
    """World data for judge(), plus what the figures need."""
    import cap_check_circuit as cc
    out, fig = {}, {}
    for w in WORLDS:
        fi = _set_world(w)
        complete = all(on_disk(w).values())
        rk, _, _ = fi.ref_ranked(SET, cap())
        geo = fi.geometry(SET) if rk else None
        laps, binding = [], None
        for k, d in rk[:2]:
            a = fi.analyse_lap(d, geo)
            s = np.asarray(d["s"], float)
            n = s.size - 1                      # node N duplicates node 0
            laps.append((k, a["codes"][:n], s[:n], float(s[-1])))
            fig.setdefault(w, []).append((k, s[:n], np.asarray(d["v"], float)[:n],
                                          a["codes"][:n], float(d["lap"])))
        if rk:
            d0 = rk[0][1]
            binding = cc.binding(float(d0["harvest"]), float(d0["shadow"]), cap())
        out[w] = dict(complete=complete, binding=binding, laps=laps)
    return out, fig


def tag(ok, pred=False):
    if ok is None:
        return "NOT JUDGED"
    return "PASS" if ok else ("PREDICTION MISSED" if pred else "FAIL")


def report():
    worlds, fig = collect()
    j = judge(worlds)
    print(f"=== Gate 2b, Melbourne: R26 Issue 21, {cap():g} MJ, K = 8, both worlds "
          f"(decision 85) [{MEL_LABEL}] ===")
    for w in WORLDS:
        r, d = j["rows"].get(w, {}), worlds[w]
        print(f"--- {w}: all eight on disk {d['complete']}; 7 MJ binding on best-of "
              f"{d['binding']}")
        for key, lab in (("b1", "best-of"), ("b2", "second")):
            if key not in r:
                continue
            b = r[key]
            st = r["best"] if key == "b1" else r["second"]
            span = "none" if b["s0"] is None else f"{b['s0']:.0f} -> {b['s1']:.0f} m"
            print(f"    {lab} '{st}': {b['n_sec']} sections; largest {b['length']:.0f} m "
                  f"({span}), {100 * b['frac']:.0f} % inside {RUN_M[0]:.0f} -> "
                  f"{RUN_M[1]:.0f} m")
        print(f"    G2b-1 (best-of)      : {tag(r.get('g1'))}")
        print(f"    G2b-R (second-best)  : {tag(r.get('gr'))}")
        for k, s, v, codes, lap in fig.get(w, [])[:1]:
            L = float(s[-1] + (s[1] - s[0]))
            print(f"    context: decay arc {DECAY_M[0]:.0f} -> {DECAY_M[1]:.0f} m covered by "
                  f"SUPER/LIFT {100 * coverage(codes, s, L, DECAY_M, MEMBER):.0f} %; main "
                  f"straight PART "
                  f"{100 * coverage(codes, s, L, MEASURED[-1][1:3], (fo.PART,)):.0f} %")
            print("    context per straight (best-of): straight  SUPER  LIFT  PART [m]  "
                  "measured decay [km/h]")
            for n, (su, li, pa, dec) in per_straight(codes, s, L).items():
                print(f"      {n}  {su:6.0f} {li:5.0f} {pa:5.0f}   {dec:5.0f}")
    if j["verdict"] is None:
        print(f"Gate 2b: NOT JUDGED -> NOT PASSED (inconclusive): {'; '.join(j['reasons'])}")
    else:
        print(f"Gate 2b: {'PASS' if j['verdict'] else 'FAIL'}")
        print(f"Prediction (Gate 2b PASS in both worlds): "
              f"{tag(j['verdict'] == PRED_PASS, True)}")
    make_figures(fig)
    return j


def make_figures(fig):
    import matplotlib.pyplot as plt
    if not fig:
        return
    cols = {fo.SUPER: "tab:red", fo.LIFT: "tab:orange", fo.PART: "tab:purple"}
    f, axs = plt.subplots(len(fig), 1, figsize=(12, 3.6 * len(fig)), squeeze=False)
    for ax, (w, laps) in zip(axs[:, 0], fig.items()):
        for i, (k, s, v, codes, lap) in enumerate(laps):
            ax.plot(s, v * 3.6, lw=1.3 if i == 0 else 0.7, color="k" if i == 0 else "0.5",
                    label=f"{'best' if i == 0 else 'second'} '{k}' {lap:.3f} s")
            if i == 0:
                for c, col in cols.items():
                    m = codes == c
                    ax.plot(s[m], v[m] * 3.6, ".", ms=3, color=col,
                            label=fo.CLASS_NAMES[c].upper())
        ax.axvspan(*RUN_M, color="tab:blue", alpha=0.08, label="T6 -> T9 run")
        ax.axvspan(*DECAY_M, color="tab:red", alpha=0.08, label="measured decay arc")
        ax.set_ylabel(f"{w}: v [km/h]")
        ax.legend(fontsize=7, ncol=3, loc="lower left")
        ax.grid(alpha=0.3)
    axs[-1, 0].set_xlabel("lap distance s [m]")
    axs[0, 0].set_title(f"Gate 2b: model energy recovery vs the measured decay [{MEL_LABEL}]",
                        fontsize=9)
    f.tight_layout()
    f.savefig(HERE / "gate2b_melbourne_validation.png", dpi=130)
    plt.close(f)

    f, ax = plt.subplots(figsize=(10, 4.2))
    x = np.arange(len(MEASURED))
    wdt = 0.35
    for i, (w, laps) in enumerate(fig.items()):
        k, s, v, codes, lap = laps[0]
        L = float(s[-1] + (s[1] - s[0]))
        ps = per_straight(codes, s, L)
        su = np.array([ps[n][0] for n, *_ in MEASURED])
        li = np.array([ps[n][1] for n, *_ in MEASURED])
        pa = np.array([ps[n][2] for n, *_ in MEASURED])
        xo = x + (i - 0.5) * wdt
        ax.bar(xo, su, wdt, color="tab:red", alpha=0.9 if i == 0 else 0.5,
               label=f"{w} SUPER")
        ax.bar(xo, li, wdt, bottom=su, color="tab:orange", alpha=0.9 if i == 0 else 0.5,
               label=f"{w} LIFT")
        ax.bar(xo, pa, wdt, bottom=su + li, color="tab:purple",
               alpha=0.9 if i == 0 else 0.5, label=f"{w} PART")
    ax.set_xticks(x, [f"straight {n}" for n, *_ in MEASURED])
    ax.set_ylabel("model distance per class [m] (best-of)")
    ax2 = ax.twinx()
    ax2.plot(x, [m[3] for m in MEASURED], "ks--", label="measured decay [km/h]")
    ax2.set_ylabel("measured full-throttle decay [km/h]")
    ax.legend(fontsize=7, ncol=2, loc="upper left")
    ax2.legend(fontsize=7, loc="upper right")
    ax.set_title(f"Where the model manages energy vs where the real car lost speed "
                 f"[{MEL_LABEL}]", fontsize=9)
    f.tight_layout()
    f.savefig(HERE / "gate2b_melbourne_engineering.png", dpi=130)
    plt.close(f)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("mode", choices=("plan", "report"))
    a = ap.parse_args()
    if a.mode == "plan":
        plan()
    else:
        report()


if __name__ == "__main__":
    main()