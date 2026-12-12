"""Is the 8.5 MJ recharge cap reachable at a second circuit? (decision 29b's measurement)

Decision 29 / 29b: before choosing Monza's recharge caps, measure whether the C5.2.10
8.5 MJ per-lap limit even binds there (Rule 4). C5.2.10 i lets the FIA cut the limit
to 7 MJ "where ... the maximum possible energy harvested per lap attributable under
braking and in partial load is no more than 7MJ"; Monza 2026 Q ran a reported 5 MJ
(press, PUBLIC). If T2 cannot harvest 8.5 MJ at Monza, the 8.5 MJ cap is slack and an
"8.5 MJ" Monza lap is an uncapped lap.

What runs: ONE R26 T2 reference solve per Monza bracket world (decision 29g: 'fast' =
q_lo, mu x1.1; 'slow' = q_hi, mu x0.9), ds 6, start 'base', cap 8.5 MJ, via
mesh_convergence.setup / solve_one -- the same files the ladder runner will reuse as
its first reference start (data/mesh_conv/monza/<world>/R26-<FORM>/ds6_r8.5_base.npz).
Resumable: an existing lap is not re-solved. Suzuka control: the R26 8.5 MJ laps
ALREADY on disk (every saved ds-6 start), no solve.

The collocation reports harvest_mj (= int max(-P_k, 0) / (1000 v) ds) and
recharge_shadow_s_per_mj (the shadow price of the C5.2.10 constraint: lap time saved per
extra MJ of allowance; > 0 when the cap binds, ~0 when slack).

PRE-REGISTERD
  BINDING iff shadow > SHADOW_EPS (0.001 s/MJ) AND harvest >= cap - HARV_TOL (0.05 MJ)
  C1  harvest integrated from the saved P_k(s) matches the solver's harvest within
      C1_TOL (0.1 MJ: trapezoid vs the solver's Simpson + smooth max)
  P-B Monza: 8.5 MJ NOT binding in either world
  P-S Suzuka control: 8.5 MJ binding on the best-of lap

FIGURES
  cap_check_<key>_validation.png   T2 v(s) of each world's 8.5 MJ lap
  cap_check_<key>_engineering.png  cumulative harvest vs s, each world + Suzuka, with
                                   the 8.5 MJ cap

RUN RECORD: R26, ds 6, 'base', 8.5 MJ. Both Solve_Succeeded (cv 4e-8).
  Monza fast (q_d 0.3518, mu 1.823): lap 75.122 s, harvest 4.414 MJ, shadow 0.000
     (777 iterations, 32.1 min)
  Monza slow (q_d 0.4163, mu 1.491): lap 79.030 s, harvest 6.838 MJ, shadow 0.000
     (169 iterations, 6.7 min)
  Suzuka control, 8 laps on disk: harvest 8.499-8.501 MJ, shadow 0.118-0.194 s/MJ;
     best-of pert1 92.992 s binding.
P-B PASS (not binding in either Monza world), P-S PASS, C1 PASS (integrated = solver).
Reading. A zero shadow price means extra allowance buys no lap time: at Monza an
"8.5 MJ" lap is an UNCAPPED lap (not "cannot harvest more": the lap-time-optimal car
does not choose to). The fast world harvests less (faster corner minima, less braking
energy). Both worlds' optimal harvest is below 7 MJ -- the same direction as the FIA's
C5.2.10 i reduction for Monza, but a different quantity (FIA: maximum possible
harvest; here: lap-time-optimal harvest). Not a validation.
Realism note (recorded, not judged): these T2 laps are 2.8-6.7 s FASTER than the
measured pole 81.786 s (Suzuka's T2 is slower than measured). Expected direction: the
measured lap ran under a reported 5 MJ cap with deploy held to the line; these are
effectively uncapped. Monza realism (build step 4) stays open.
These two laps are the first 8.5 MJ reference starts of the Monza ladder (same files).
CORRECTION (26 Nov 2026, from the ladder's K = 8 starts and grid_check_circuit.py): the
fast world's 'base' lap above (75.122 s) is a slow LOCAL optimum; the best-of R26 fast
8.5 MJ lap is 74.203 s with harvest 5.44 MJ (shadow 0 in every start). The conclusion
stands (8.5 MJ slack in both worlds); the fast-world optimal harvest is 5.44, not 4.41
MJ, so a 5 MJ cap WOULD bind in the fast world too. Lesson: a single start is not the
optimum -- read caps off the best-of.

The record above is the v19 baseline (A2, NTM 44, q_d [0.3518, 0.4163], one start).

v20 (decision 39 (b), registered BEFORE the run). The car changed: C5.2.8 ii deploys
350 kW up to 337.5 km/h (A2 tapered from 290), m 772 kg, Monza q_d [0.3516, 0.6311]
(the slow world is far draggier than v19's 0.4163), q_l^C 3.905. More deploy demand
and more drag both point to more harvest, so "8.5 MJ is slack" is re-measured, and on
the BEST-OF of three starts per world (the v19 correction: one start can be a slow
local optimum). Starts: base, pert, pert1 = ladder_w8.STARTS_K3, saved where the Step 5
ladder reads its R26 Monza references (data/mesh_conv/monza/<world>/R26-<FORM>/), so no
solve is wasted. Best-of = the fastest successful lap at the nominal final eps (the
mesh_convergence.load_best rule). Suzuka control: each world's R26 8.5 MJ laps from
the noise-floor run (8 starts), best-of per world; no solve.
Stop rule: a world whose three starts all fail is recorded and the check stops for
that world; the decision 31b warm start is used only by a separate decision.
Checks (PASS / FAIL):
  C1  every Monza lap: harvest integrated from the saved P_k(s) within C1_TOL (0.1 MJ)
      of the solver's harvest
Predictions (PASS / PREDICTION MISSED):
  P-B  the Monza best-of 8.5 MJ lap is NOT binding in either world
  P-H  the Monza best-of harvest rises above v19 in both worlds: fast > 5.44 MJ (the
       v19 best-of), slow > 6.838 MJ (the v19 'base' lap; its best-of is not recorded)
  P-S  the Suzuka control best-of is binding in both worlds
Figures: cap_check_monza_validation.png (best-of v(s) per world, other starts thin);
cap_check_monza_engineering.png (cumulative harvest of each best-of, Monza and Suzuka,
with the cap).

v20 RUN RECORD (decision 39 (b)). R26, ds 6, 8.5 MJ; every lap C1 PASS.
  Monza fast (q_d 0.3516, mu 1.823): base / pert / pert1 all 73.800 s, Solve_Succeeded,
     harvest 6.557 MJ, shadow 0.000 (one optimum; 9.0-9.9 min each) -> NOT binding
  Monza slow (q_d 0.6311, mu 1.491): base 82.379 s (shadow 0.101), pert / pert1 82.294 s
     (shadow 0.146), all Solved_To_Acceptable_Level (cv 8.5e-8; 15.3-16.1 min), harvest
     8.495-8.496 MJ -> BINDING. 'base' is a slower local optimum (+85 ms): it holds
     ~281 km/h along s 3000-3800 m where the best-of accelerates to ~318 km/h.
  Suzuka control: fast 8 laps harvest 8.498-8.499 MJ, shadow 0.153-0.154, best-of 'pert'
     90.226 s; slow 8 laps 8.497-8.501 MJ, shadow 0.149-0.241, best-of 'pert6' 95.289 s;
     both BINDING.
C1 PASS. P-B PREDICTION MISSED (the slow world binds). P-H PASS (fast 6.557 > 5.44,
slow 8.495 > 6.838). P-S PASS.
Reading. Under C5.2.8 ii the car deploys more on Monza's straights, and the slow world
(q_d 0.6311, mu x0.9) needs more deploy per straight and brakes harder: its optimal lap
wants more than 8.5 MJ, so at Monza "8.5 MJ" is a binding cap in the slow world and an
uncapped lap in the fast world. The slow lap reaches the cap at ~88 % of the lap, in
the Parabolica braking zone (the start of the ladder window W6); the fast lap still
harvests 6.56 MJ, above the reported 5 MJ Monza limit, so a 5 MJ cap would bind in both
worlds. Realism note (recorded, not judged): the measured pole 81.786 s now sits inside
the bracket (fast 8.0 s faster, slow 0.51 s slower); in v19 both worlds were faster.
The 'uncapped' framing of 8.5 MJ in ladder_w8.py (decision 29b (a)) and MZ4 rest on the
v19 result; their v20 form is a separate decision.

Run (repo root; up to 6 solves, ~10-35 min each in v19; one world per terminal is fine:
  --world fast / --world slow)
  .venv\\Scripts\\python -u scripts\\cap_check_circuit.py run > data\\cap_check_v20_run.txt 2>&1
  .venv\\Scripts\\python scripts\\cap_check_circuit.py report > data\\cap_check_v20_report.txt 2>&1

MELBOURNE (Gate 2b, decision 84 (a), registered BEFORE the run) [grip not validated at
Melbourne]. --circuit melbourne (default monza: the v20 run above, unchanged).
Why first: the model super clips only when the lap is short of energy. If the 7 MJ cap
does not bind, the model has no reason to super clip on the T6 -> T8 -> T9 run, Gate 2b
would almost surely fail, and the other five K = 8 starts per world would be wasted.
What runs: R26 (Issue 21, decision 83 (a)), ds 6, cap 7.0 MJ (registry via
energy_rules; FIA event document, decisions 79 (a') / 83), starts base / pert / pert1
(= ladder_w8.STARTS_K3) in both worlds of the Suzuka-car transfer (fast q_d 0.4798, mu
x1.1; slow q_d 0.9347, mu x0.9), saved as ds6_r7_<start>.npz in
data/mesh_conv/melbourne/<world>/R26-<FORM>/ -- the files ladder_w8 --refs-only reads as
3 of its 8 references (decision 81 (c)). No Suzuka control (its laps are at 8.5 / 4 MJ).
  BINDING  shadow > SHADOW_EPS (0.001 s/MJ) AND harvest >= 7 - HARV_TOL (0.05 MJ), judged
           on the best-of per world (the v19 lesson: one start can be a slow local optimum)
  C1   (check) every solved lap: integrated harvest within C1_TOL (0.1 MJ) of the solver's
  P-M  (prediction) the best-of is BINDING in both worlds. Basis: the same car binds at
       8.5 MJ at Suzuka in both worlds (v20 record above); press calls Albert Park
       harvest-poor; the FIA cut used C5.2.10 ii, the clause for harvesting strategies
       judged excessive; the measured pole lap loses 52 km/h at full throttle on the
       T6 -> T9 run (probe record).
  Stop rule: a world whose best-of is NOT binding runs no further references (a new
  decision follows); a world whose three starts all fail is recorded and stops.
  .venv\\Scripts\\python -u scripts\\cap_check_circuit.py run --circuit melbourne --world fast > data\\cap_check_melbourne_fast.txt 2>&1
  .venv\\Scripts\\python -u scripts\\cap_check_circuit.py run --circuit melbourne --world slow > data\\cap_check_melbourne_slow.txt 2>&1
  .venv\\Scripts\\python scripts\\cap_check_circuit.py report --circuit melbourne > data\\cap_check_melbourne_report.txt 2>&1

Melbourne RUN RECORD (data\\cap_check_melbourne_report.txt; run logs
data\\cap_check_melbourne_{fast,slow}.txt) [grip not validated at Melbourne]. R26, ds 6,
7 MJ; every lap Solved_To_Acceptable_Level (cv 7.0-7.1e-8), nominal eps, comparable.
  fast (q_d 0.4798, mu 1.823): base 76.525 s (396 it, 11.6 min), pert 76.623 (388,
     11.7), pert1 76.550 (578, 16.6); harvest 6.994-6.995 MJ, shadow 0.151-0.172 s/MJ;
     best-of 'base' 76.525 s BINDING
  slow (q_d 0.9347, mu 1.492): base / pert / pert1 all 87.186 s (876 / 917 / 897 it;
     29.1 / 20.4 / 15.3 min); harvest 6.993 MJ, shadow 0.262-0.268; best-of 'pert1'
     BINDING (one optimum)
C1 PASS (6/6). P-M PASS. Stop rule: go in both worlds (the remaining five K = 8 starts,
ladder_w8 --refs-only). Fast-world starts spread 98 ms ('base' and 'pert1' 25 ms apart):
the case K = 8 is for.
Reading (context, not judged): the slow world prices recharge higher (0.26 vs 0.17 s/MJ;
Suzuka at 8.5 MJ: 0.15) -- more drag needs more deploy per straight. The measured pole
78.518 s sits inside the bracket (fast 2.0 s faster, slow 8.7 s slower).
Code fix after the run (no number changes): each per-world run printed "P-M ... both
worlds: PASS" after judging only its own world (judge_melbourne read "every world
present" as "both"). P-M now needs both worlds present; the registered verdict is the
two-world report above.
"""
import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import mesh_convergence as mc                                          # noqa: E402

from stresstest.world.circuits import WORLDS                          # noqa: E402

HERE = Path(__file__).resolve().parent
KEY = "monza"
VERSION_STEM, VERSION = "r26", "R26"
DS, CAP = 6.0, 8.5
STARTS = ("base", "pert", "pert1")          # = ladder_w8.STARTS_K3 (test)
SHADOW_EPS = 1e-3
HARV_TOL = 0.05
C1_TOL = 0.1
V19_HARVEST = {"fast": 5.44, "slow": 6.838}  # P-H basis (fast best-of, slow 'base')
NAME = "Monza"                               # printed circuit name (set_circuit)
MEL_LABEL = "grip not validated at Melbourne"     # decision 78 (a)


def set_circuit(key):
    """Select the circuit (decision 84 (a)): 'monza' (default, the v20 run, unchanged)
    or 'melbourne' (one cap from the registry via energy_rules: 7 MJ, R26 only). Sets
    the module globals KEY, CAP, NAME; monza_dir / lap_file follow KEY and CAP."""
    global KEY, CAP, NAME
    if key == "monza":
        KEY, CAP, NAME = "monza", 8.5, "Monza"
        return
    if key != "melbourne":
        raise ValueError(f"cap check: no registration for circuit {key!r}")
    from collocate_gate1 import energy_rules
    from stresstest.rulebook.loader import load_rulebook
    caps = energy_rules(load_rulebook(VERSION_STEM), "melbourne")["recharge_caps"]
    if len(caps) != 1:
        raise ValueError(f"Melbourne: one cap expected (decision 75 (a)), got {caps}")
    KEY, CAP, NAME = "melbourne", float(caps[0]), "Melbourne"


# ----------------------------------------------------------------- kernel -------
def cumulative_harvest(s, v, p_k):
    """Cumulative harvest [MJ] along s: trapezoid of max(-P_k, 0) / (1000 v)."""
    s, v, p_k = (np.asarray(x, float) for x in (s, v, p_k))
    g = np.maximum(-p_k, 0.0) / (1000.0 * v)
    return np.concatenate(([0.0], np.cumsum(0.5 * (g[1:] + g[:-1]) * np.diff(s))))


def binding(harvest, shadow, cap):
    return bool(shadow > SHADOW_EPS and harvest >= cap - HARV_TOL)


def lap_ok(d):
    """Counts for the best-of: solved, successful, at the nominal final eps."""
    return (d is not None and not d["failed"] and d["success"]
            and bool(np.isclose(d["eps_final"], mc.EPS_COEF * d["h"] / mc.POLISH_RATIO)))


def best_of(laps):
    """Start name of the fastest lap_ok lap in {start: lap dict}, or None."""
    ok = [k for k, d in laps.items() if lap_ok(d)]
    return min(ok, key=lambda k: laps[k]["lap"]) if ok else None


# ----------------------------------------------------------------- driver -------
def monza_dir(world):
    return mc.results_dir(VERSION, KEY, world)


def lap_file(world, start):
    return monza_dir(world) / f"ds{DS:g}_r{CAP:g}_{start}.npz"


def run(worlds=WORLDS):
    for w in worlds:
        todo = [st for st in STARTS if not mc.stamped_exists(lap_file(w, st))]
        if not todo:
            print(f"--- {KEY}/{w}: all {len(STARTS)} starts on disk, none re-solved",
                  flush=True)
            continue
        mc.OUT = monza_dir(w)
        mc.OUT.mkdir(parents=True, exist_ok=True)
        ctx = mc.setup(VERSION_STEM, KEY, w)
        for st in todo:
            mc.solve_one(ctx, DS, CAP, st)


def load(f):
    from stresstest.physics.setup_stamp import check_stamp
    d = dict(np.load(f, allow_pickle=False))
    check_stamp(d, f.name)                # a stale lap raises
    if bool(d["failed"]):
        return dict(failed=True, name=f.name)
    cum = cumulative_harvest(d["s"], d["v"], d["p_k"])
    return dict(failed=False, name=f.name, success=bool(d["success"]), lap=float(d["lap"]),
                harvest=float(d["harvest"]), shadow=float(d["shadow"]), s=d["s"],
                v=d["v"], cum=cum, eps_final=float(d["eps_final"]), h=float(d["h"]))


def collect(worlds=WORLDS):
    """({world: {start: lap or None}} for the circuit, {world: {start: lap}} Suzuka
    control; no control off Monza: the Suzuka laps are at 8.5 / 4 MJ, not 7)."""
    mz, sz = {}, {}
    for w in worlds:
        mz[w] = {st: (load(lap_file(w, st)) if lap_file(w, st).exists() else None)
                 for st in STARTS}
        if KEY != "monza":
            continue
        sz[w] = {f.stem.split("_", 2)[2]: load(f) for f in
                 sorted(mc.results_dir(VERSION, "suzuka", w).glob(f"ds{DS:g}_r{CAP:g}_*.npz"))}
    return mz, sz


def tag(ok, pred=True):
    return "PASS" if ok else ("PREDICTION MISSED" if pred else "FAIL")


def judge_melbourne(mz, cap=None):
    """Decision 84 (a) rows, pure. mz {world: {start: lap or None}}. Per world: C1 on
    every solved lap, the best-of, its binding verdict, and the stop rule. P-M is None
    until both worlds have a best-of."""
    cap = CAP if cap is None else cap
    out = {}
    for w, laps in mz.items():
        done = {k: d for k, d in laps.items() if d is not None}
        solved = {k: d for k, d in done.items() if not d["failed"]}
        c1 = {k: bool(abs(d["cum"][-1] - d["harvest"]) <= C1_TOL) for k, d in solved.items()}
        bk = best_of(laps)
        b = None if bk is None else binding(laps[bk]["harvest"], laps[bk]["shadow"], cap)
        all_failed = len(done) == len(STARTS) and bk is None
        if b is True:
            stop = "go: run the remaining K = 8 references (ladder_w8 --refs-only)"
        elif b is False:
            stop = f"STOP: {cap:g} MJ not binding -> no further references; a new decision"
        elif all_failed:
            stop = "STOP: no successful comparable start (recorded)"
        else:
            stop = "pending: not every start solved yet"
        out[w] = dict(best=bk, binding=b, c1=c1, stop=stop)
    both = set(out) == set(WORLDS)          # a one-world run cannot judge P-M
    pm = (all(o["binding"] for o in out.values())
          if both and all(o["binding"] is not None for o in out.values()) else None)
    return dict(worlds=out, pm=pm,
                c1=all(v for o in out.values() for v in o["c1"].values()))


def report_melbourne(mz):
    print(f"=== recharge cap check: {NAME}, {CAP:g} MJ (FIA event document), {VERSION}, "
          f"ds {DS:g}, starts {', '.join(STARTS)}, best-of per world (decision 84 (a)) "
          f"[{MEL_LABEL}] ===")
    j = judge_melbourne(mz)
    for w, laps in mz.items():
        for st, d in laps.items():
            if d is None:
                print(f"--- {NAME}/{w} {st}: no lap yet (run first)")
                continue
            if d["failed"]:
                print(f"--- {NAME}/{w} {st}: solve FAILED ({d['name']})")
                continue
            b = binding(d["harvest"], d["shadow"], CAP)
            print(f"--- {NAME}/{w} {st}: lap {d['lap']:.3f} s (success {d['success']}, "
                  f"{'comparable' if lap_ok(d) else 'NOT comparable'}), harvest "
                  f"{d['harvest']:.3f} MJ, shadow {d['shadow']:.4f} s/MJ -> "
                  f"{'BINDING' if b else 'NOT binding'}; integrated {d['cum'][-1]:.3f} MJ "
                  f"(C1 {tag(j['worlds'][w]['c1'][st], False)})")
        o = j["worlds"][w]
        if o["best"] is not None:
            db = laps[o["best"]]
            print(f"    {NAME}/{w} best-of '{o['best']}': {db['lap']:.3f} s, harvest "
                  f"{db['harvest']:.3f} MJ, shadow {db['shadow']:.4f} -> "
                  f"{'BINDING' if o['binding'] else 'NOT binding'}")
        print(f"    {NAME}/{w} stop rule: {o['stop']}")
    print(f"C1 harvest consistency (every {NAME} lap)      : {tag(j['c1'], False)}")
    if j["pm"] is None:
        print("P-M: not judged (needs both worlds, each with a best-of)")
    else:
        print(f"P-M {NAME} best-of BINDING at {CAP:g} MJ in both worlds : {tag(j['pm'])}")
    return j


def report(mz, sz):
    if KEY == "melbourne":
        return report_melbourne(mz)
    print(f"=== recharge cap check v20: {CAP:g} MJ, {VERSION}, ds {DS:g}, starts "
          f"{', '.join(STARTS)}, best-of per world (decision 39 (b)) ===")
    ok_c1, pb, ph, ps = True, {}, {}, {}
    for w, laps in mz.items():
        for st, d in laps.items():
            if d is None:
                print(f"--- Monza/{w} {st}: no lap yet (run first)")
                continue
            if d["failed"]:
                print(f"--- Monza/{w} {st}: solve FAILED ({d['name']})")
                continue
            c1 = abs(d["cum"][-1] - d["harvest"]) <= C1_TOL
            ok_c1 &= c1
            b = binding(d["harvest"], d["shadow"], CAP)
            print(f"--- Monza/{w} {st}: lap {d['lap']:.3f} s (success {d['success']}, "
                  f"{'comparable' if lap_ok(d) else 'NOT comparable'}), harvest "
                  f"{d['harvest']:.3f} MJ, shadow {d['shadow']:.4f} s/MJ -> "
                  f"{'BINDING' if b else 'NOT binding'}; integrated {d['cum'][-1]:.3f} MJ "
                  f"(C1 {tag(c1, False)})")
        bk = best_of(laps)
        done = [d for d in laps.values() if d is not None]
        if bk is None:
            if len(done) == len(STARTS):
                print(f"    Monza/{w}: STOP -- no successful comparable start (recorded; "
                      f"the 31b warm start only by a separate decision)")
            else:
                print(f"    Monza/{w}: no best-of yet")
            continue
        db = laps[bk]
        pb[w] = not binding(db["harvest"], db["shadow"], CAP)
        ph[w] = db["harvest"] > V19_HARVEST[w]
        print(f"    Monza/{w} best-of '{bk}': {db['lap']:.3f} s, harvest {db['harvest']:.3f} MJ "
              f"(v19 {V19_HARVEST[w]:g}), shadow {db['shadow']:.4f} -> "
              f"{'NOT binding' if pb[w] else 'BINDING'}")
    for w, laps in sz.items():
        bk = best_of(laps)
        if bk is None:
            print(f"--- Suzuka/{w} control: no R26 {CAP:g} MJ ds-{DS:g} lap found")
            continue
        db = laps[bk]
        ps[w] = binding(db["harvest"], db["shadow"], CAP)
        hv = [d["harvest"] for d in laps.values() if lap_ok(d)]
        sh = [d["shadow"] for d in laps.values() if lap_ok(d)]
        print(f"--- Suzuka/{w} control ({len(hv)} laps): harvest {min(hv):.3f}-{max(hv):.3f} "
              f"MJ, shadow {min(sh):.3f}-{max(sh):.3f} s/MJ; best-of '{bk}' {db['lap']:.3f} s "
              f"{'BINDING' if ps[w] else 'NOT binding'}")
    print(f"C1 harvest consistency (every Monza lap)        : {tag(ok_c1, False)}")
    worlds = list(mz)
    if all(w in pb for w in worlds):
        print(f"P-B Monza best-of NOT binding in either world  : {tag(all(pb.values()))}")
        print(f"P-H Monza best-of harvest above v19, both worlds : {tag(all(ph.values()))}")
    else:
        print("P-B / P-H: not judged (a world has no best-of)")
    if all(w in ps for w in sz):
        print(f"P-S Suzuka control binding in both worlds       : {tag(all(ps.values()))}")


def make_figures(mz, sz):
    import matplotlib.pyplot as plt
    cols = {"fast": "tab:blue", "slow": "tab:orange"}
    fig, ax = plt.subplots(figsize=(11, 4.2))
    for w, laps in mz.items():
        bk = best_of(laps)
        for st, d in laps.items():
            if not lap_ok(d):
                continue
            best = st == bk
            ax.plot(d["s"], d["v"] * 3.6, color=cols.get(w), lw=1.3 if best else 0.5,
                    alpha=1.0 if best else 0.5,
                    label=f"{NAME} {w} {st}: {d['lap']:.3f} s" + (" (best-of)" if best else ""))
    ax.set_xlabel("lap distance s [m]")
    ax.set_ylabel("T2 speed [km/h]")
    ax.set_title(f"{NAME} {VERSION} T2 laps at {CAP:g} MJ (ds {DS:g}); thick = best-of per world")
    ax.legend(fontsize=7, ncol=2)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(HERE / f"cap_check_{KEY}_validation.png", dpi=130)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(11, 4.2))
    for w, laps in mz.items():
        bk = best_of(laps)
        if bk:
            d = laps[bk]
            ax.plot(d["s"] / d["s"][-1], d["cum"], color=cols.get(w), lw=1.4,
                    label=f"{NAME} {w} ({bk}): {d['harvest']:.2f} MJ, shadow {d['shadow']:.3f}")
    for w, laps in sz.items():
        bk = best_of(laps)
        if bk:
            d = laps[bk]
            ax.plot(d["s"] / d["s"][-1], d["cum"], "--", color=cols.get(w), lw=1.0,
                    label=f"Suzuka {w} ({bk}): {d['harvest']:.2f} MJ, shadow {d['shadow']:.3f}")
    ax.axhline(CAP, color="tab:red", lw=1, label=f"C5.2.10 cap {CAP:g} MJ")
    ax.set_xlabel("fraction of the lap")
    ax.set_ylabel("cumulative harvest [MJ]")
    ax.set_title("Where the lap harvests, and whether it reaches the cap (best-of per world)")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(HERE / f"cap_check_{KEY}_engineering.png", dpi=130)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("cmd", choices=("run", "report"))
    ap.add_argument("--world", nargs="+", choices=WORLDS, default=list(WORLDS))
    ap.add_argument("--circuit", choices=("monza", "melbourne"), default="monza")
    a = ap.parse_args()
    set_circuit(a.circuit)
    worlds = tuple(a.world)
    if a.cmd == "run":
        run(worlds)
    mz, sz = collect(worlds)
    report(mz, sz)
    make_figures(mz, sz)
    print(f"\nfigures: scripts/cap_check_{KEY}_{{validation,engineering}}.png")


if __name__ == "__main__":
    main()