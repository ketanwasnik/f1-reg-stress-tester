"""Gate 1 step 5 / Rule 26: mesh convergence of the collocation lap, judged against a
measured solver-noise floor (2026 Suzuka Q; rule version = plot_gate1_qss.RULE_VERSION).

Why a noise floor: the OCP is non-convex (bang-bang deploy, many switch structures)
and the objective trades lap time against the eps switching penalty, so IPOPT lands on
slightly different local optima from slightly different starts. Adding only INACTIVE
constraints (the C5.2.11 torque cap, never reached: v_min 20.3 m/s > 16 m/s) moved the
8.5 MJ lap by 68 ms. A mesh step smaller than that spread cannot be told from noise, so
at every ds each recharge cap is solved twice:

  base : three-pass warm start (exactly as collocate_gate1.py)
  pert : warm-start v(s) * (1 + PERTURB_AMP * n(s)), n smooth periodic seeded noise

|T_base - T_pert| is a direct sample of the local-optimum spread. Further seeded
starts pertK (seed K, same amplitude and length) are solved by noise_floor.py; 5e
itself uses base and pert only.

Hermite-Simpson is 4th order for smooth solutions
(Betts 2010 Ch.4; Hager, Numer. Math. 87, 2000) but bang-bang switches reduce the global
error to O(h) (Betts 2010 s4.7); eps = eps_coef*h adds an O(h) switch bias by design; and
node-sampled curvature under-reads narrow kappa peaks by ~(h/2)^2/(2w^2), so a coarse
mesh has fast apexes and a fast lap -> T rises as ds falls. Richardson model
T(h) = T* + C h^p; with h = 10, 6, 4: (T10-T6)/(T6-T4) = (10^p-6^p)/(6^p-4^p).

Two modes, so the long fine-mesh solves can run in separate sittings:

  run    : solve every missing (ds, cap, start) and save one .npz each under
           data/mesh_conv/<VERSION>-<MODEL_FORM>/ (gitignored; results_dir). Existing
           results are skipped (resume). Laps of an older force model live in a
           different folder and are never reused.
  report : load all saved results, print the pre-registered judge lines, and write
           Figure A (validation: v(s) per ds vs measured, residual vs finest mesh) and
           Figure B (engineering: lap time and D-C sensitivity vs ds with noise bars)
           into scripts/ (gitignored).

D-C continuation (open item after 5e: the D-C step ds 6 -> 4 was 101 ms > 74 ms while
each lap converged -- the 8.5 MJ lap moved -36 ms, the 4 MJ lap +65 ms). Question: is
that discretisation error, or a different local optimum on the finer mesh? Start
'cont' fixes the solution STRUCTURE and changes only the mesh: the ds-4 solve is warm-
started from the FULL best-of-K ds-6 solution (v, E, t, P_k, F_x and the midpoint
controls, interpolated in s; cont_warm) and solved in ONE stage directly at the
nominal final eps = (EPS_COEF / POLISH_RATIO) * h -- the same NLP (objective,
constraints, eps_final) as base / pert, so the lap is comparable; only the starting
point differs. Stage 1 at EPS_COEF * h is skipped on purpose: at ds 4 it regularises
~7x harder than the ds-6 lap's final eps and could move the solution out of the basin.

D-C definition for this verdict (locked with option c): at each mesh,
D-C = best-of-all-starts T(4 MJ) - best-of-all-starts T(8.5 MJ) (load_best, the D-A
reference convention). Tolerance unchanged from the K = 8 record:
2 * hypot(sigma_8.5, sigma_4) (noise_floor.lap_sigma at ds 6) = 74 ms.
A-priori (registered before the cont run):
  Q1 (correctness) both cont solves converge, comparable (eps nominal, model form)
  Q2 structure held, mesh shift small: |T_cont(4) - T_best(6)| <= 40 ms per cap (the 5e
     lap step 36 ms bounds the discretisation shift)
  Q3 basin hypothesis: the 4 MJ cont lap beats the faster of base / pert at ds 4 by
     >= 30 ms (the +65 ms was a worse optimum, not mesh error)
  Q4 D-C converged: |D-C_best(4) - D-C_best(6)| <= 74 ms, with D-C_best(4) in
     [1.85, 1.95] s
  If Q4 fails, the step is real mesh error -> ds 3 by continuation from ds 4 (next).
Outcome (recorded): Q1 PASS; Q2, Q3, Q4 MISSED -- the cont laps reproduce base / pert at
ds 4 to <= 1 ms, so the 93 ms step is discretisation error, not a worse optimum.

ds 3 + three-mesh Richardson on D-C (locked as option b). The ds 6 / 4 / 3 laps share
one structure (continuation chain), so D-C(h) = D-C* + C h^p is fitted to the step
ratio (D-C6 - D-C4) / (D-C4 - D-C3) = (6^p - 4^p) / (4^p - 3^p), p searched in
[0.2, 4]; a match on the search bound -> not identified. Identification also needs
both steps > RICH_NOISE_S with one sign. RICH_NOISE_S = 5 ms is >= 5x the measured
cont-vs-base agreement at ds 4 (0.7 / 0.9 ms); the K = 8 sigma is NOT the noise here
(it measures random starts that hop between optima, which the chain excludes) and
stays only in the tolerance. Verdict: converged iff the estimated residual at ds 3,
|D-C3 - D-C*| = |C 3^p|, <= 2 hypot(sigma) = 74 ms. Not identified -> D-C3 reported
with the p = 1 and p = 2 extrapolations of the last step as a band.
A-priori (registered before the ds-3 run; from the +93 ms ds 6 -> 4 step and the
switch-limited O(h) derivation above):
  R1 (correctness) both ds-3 cont solves converge, comparable
  R2 mesh shift T_cont(3) - T_best(4): 8.5 MJ in [-20, -5] ms, 4 MJ in [+15, +40] ms
  R3 D-C step ds 4 -> 3 in [+25, +55] ms
  R4 observed order p in [0.7, 1.4]  (p = 1.5 would already give |C 3^p| 72 ms < 74)
  R5 NOT CONVERGED at ds 3 (|C 3^p| > 74 ms), D-C* in [2.05, 2.25] s

Outcome of the ds-3 run (recorded): R1 PASS, R2 MISSED, R3 PASS, R4 MISSED (p 0.65),
R5 MISSED; verdict NOT CONVERGED. The D-C* = 2.277 s fit is NOT trusted: each cap's
own lap sequence is irregular (8.5 MJ steps -29.1 then -56.7 ms, i.e. growing per
metre of refinement; 4 MJ +63.4 then -3.9 ms, a sign change), so the two laps are not
in the asymptotic range and their monotone difference is a coincidence of two
irregular sequences. Rule added (Debug #30): D-C* is reported only if EACH cap's lap
sequence is itself identified by richardson3 (same noise, same search range).

Strict re-polish of the D-C chain (mode 'strict', locked as option a). Every lap of
the chain stopped at IPOPT's DEFAULT acceptable level (acceptable_iter 15; constr.
violation allowed up to 1e-2). Hypothesis under test: the irregularity comes from
those stops. Each chain lap (best ds 6, ds-4 base and cont, ds-3 cont; both caps) is
re-solved on its own mesh, warm-started from itself (cont_warm onto the same mesh is
exact), ONE stage at the nominal eps, ipopt_options STRICT_OPTS = acceptable_iter 0
(acceptable heuristic off: strict tol only). Saved under OUT/strict/ so load_best's
non-recursive glob can never mix a strict lap into a D-A reference. Recorded per
solve: return_status, constr_viol (max violation from g and its bounds, unscaled),
inf_du. A-priori (registered before the strict run):
  S1 (correctness) all 8 strict solves end Solve_Succeeded
  S2 strict constr_viol <= 1e-4 (bound_relax_factor 1e-8 x the largest bounds ~1e4)
  S3 |T_strict - T_acceptable| <= 2 ms for every lap (the acceptable stops did NOT
     move the laps: IPOPT's default acceptable level still needs overall error 1e-6)
  S4 the strict chain keeps the pattern: neither cap's lap sequence is identified,
     and D-C_strict is within 5 ms of D-C_acceptable at every mesh -> hypothesis
     rejected; the eps schedule (eps = 0.03 h, a different NLP per mesh) is next.
Outcome of the strict run (recorded): 6 of 8 Solve_Succeeded, |T_strict - T_acc|
<= 1.5 ms, constr_viol 4-9e-8; the two 4 MJ laps ds 4 base and ds 3 cont ended
Maximum_Iterations_Exceeded (5000 its, 39 / 49 min: the 4 MJ dual-infeasibility
crawl, Debug #22) -> S1 FAIL. The 8.5 MJ strict sequence alone is unidentified, so
the acceptable-stop hypothesis is rejected without the two.

Tight-acceptable completion (mode 'strict --tight', locked as option b): the failed
strict laps are re-solved exactly like the strict ones but with the envelope's
pre-registered criteria envelope_run.ACCEPTABLE (D-A decision 7; constr. violation
<= 1e-8 vs IPOPT's default 1e-2, validated in Group 8 against 5000-iteration runs).
Saved in place of the failed strict file with term = "tight" and the strict failure
kept (strict_fail_msg, strict_fail_wall_s). A-priori (registered before the run):
  T1 (correctness) both tight solves converge (ok / acc) with constr_viol <= 1e-7
     (this measure counts against the ORIGINAL bounds; the strict laps read 4-9e-8)
  T2 |T_tight - T_acceptable| <= 2 ms (94.930 s ds 4 base, 94.924 s ds 3 cont)
  T3 D-C at ds 3 from the chain (strict + tight) within 5 ms of 2.019 s
Outcome (recorded): S1 FAIL (6 of 8 strict, as above); T1, T2, T3, S2, S3, S4 PASS --
tight solves 334 / 58 iterations, constr_viol 4e-8, laps within 0.56 ms; D-C moves
-0.8 / +0.2 / +0.7 ms at ds 6 / 4 / 3. The acceptable-stop hypothesis is REJECTED on
the full chain; both cap sequences keep their pattern.

Fixed-eps chain (mode 'fixeps', locked as option a). The nominal laps solve a
different NLP on every mesh: J = T + eps R with eps = (EPS_COEF / POLISH_RATIO) h, so
a mesh step mixes discretisation with a change of problem. Here eps is held at
EPS_FIX = 0.09 (the ds-3 nominal) on ds 6 / 4 / 3. Per cap, one chain lap per mesh
(fixeps_chain: ds-6 best; the faster re-polished of base / cont at ds 4; ds-3 cont),
warm-started from its own re-polished lap (strict or tight), ONE stage, criteria
envelope_run.ACCEPTABLE. Saved under OUT/fixeps/; its loader judges "comparable"
against EPS_FIX, never against the nominal eps, so these laps cannot pass as nominal.
Derivation (eps monotonicity, a standard parametric-optimisation argument): for
eps1 < eps2 with optima x1, x2, optimality gives T1 + eps1 R1 <= T2 + eps1 R2 and
T2 + eps2 R2 <= T1 + eps2 R1; adding, (eps2 - eps1)(R2 - R1) <= 0, so R2 <= R1 and
T2 - T1 >= eps1 (R1 - R2) >= 0: lap time is non-decreasing in eps (global optima;
for continuation along one local branch it is a prediction).
Risk disclosed: at ds 6, eps / h = 0.015 is half the nominal ratio that was chosen
to suppress chatter; a chatter diagnostic (total variation of P_k, fixed / nominal)
is printed for every lap.
A-priori 
  F1 (correctness) all 6 converge (ok / acc), eps_final == EPS_FIX, constr_viol
     <= 1e-7
  F2 (correctness, identity) ds 3: eps 0.09 IS the nominal there, so
     |T_fix - T_repolished| <= 2 ms for both caps
  F3 (eps monotonicity) ds 6 and ds 4: T_fix <= T_repolished + 0.5 ms, both caps
  F4 BOTH caps' fixed-eps sequences ARE identified (eps is the dominant cause).
     REVISED before the run, after the hairpin de-risk: the first draft predicted
     "8.5 MJ still NOT identified, 4 MJ identified", reasoning that holding eps
     removes only a term linear in h. The de-risk contradicted that premise: on the
     synthetic hairpin, from its own lap, eps x0.5 gives -4.3 ms and eps x0.25 gives
     -21.3 ms -- the eps effect accelerates as eps falls, the same shape as the
     8.5 MJ steps per metre (-15.5 then -56.7 ms/m) under eps = 0.03 h.
  Verdict rule: both caps identified AND D-C_fix identified -> converged at fixed
  eps iff |C 3^p| <= 74 ms; report D-C_fix* with the eps sensitivity. Otherwise the
  irregularity is discretisation itself -> D-C recorded as NOT mesh-converged:
  D-C(ds 3) with the measured ds 6 -> 4 -> 3 trend.
Outcome (recorded): F1, F2, F3 PASS (eps 0.18 -> 0.09 at ds 6: -146.5 ms 8.5 MJ,
-60.3 ms 4 MJ; D-C -86 ms); F4 MISSED (8.5 MJ +75.2 / -16.4 ms, sign change; 4 MJ
+109.4 / +10.9 ms, order on the search bound; the pre-revision draft would also have
missed). Verdict: irregular with eps held -> D-C NOT mesh-converged, D-C(3) 2.020 s.
At fixed eps the coarse mesh is FASTER (apex under-read), hidden at nominal eps.

Fixed-eps chain at EPS_FIX2 = 0.18 (locked as option a; the last D-C test -- STOP
RULE: D-C closes after this run whatever it shows). Hypothesis under test: at eps
0.09 the coarse meshes are under-regularised (eps / h = 0.015 at ds 6) and the
optimiser exploits the discretisation (ds-6 eps gain 3.6x the ds-4 gain; P_k total
variation +10 % at ds 6; the gains are apex spikes up to +4.3 km/h). At 0.18, eps / h
>= 0.03 on every mesh (the nominal ratio). Same procedure as eps 0.09; saved under
OUT/fixeps_0.18/ (OUT/fixeps/ keeps the 0.09 laps). eps 0.18 is the ds-6 nominal, so
the identity anchor moves to ds 6, and eps monotonicity reverses at ds 4 / 3 (eps
above nominal -> lap no faster). A-priori (registered before the run):
  E1 (correctness) all 6 converge (ok / acc), eps_final == 0.18, constr_viol <= 1e-7
  E2 (correctness, identity) ds 6: |T_fix - T_repolished| <= 2 ms for both caps
  E3 (eps monotonicity) ds 4 and ds 3: T_fix >= T_repolished - 0.5 ms, both caps
  E4 (the hypothesis) both caps' sequences at eps 0.18 ARE identified
  Verdict rule as for eps 0.09, at eps 0.18; otherwise D-C closes NOT mesh-converged.

Termination policy (v15, locked). Every solve this driver runs -- base / pert /
pertK (noise_floor), cont, tight, fixeps -- passes collocation.ACCEPTABLE_TIGHT
(the D-A decision 7 criteria; constraint violation <= 1e-8 against IPOPT's default
1e-2), and saves term_policy = "tight". The strict re-polish keeps STRICT_OPTS on
purpose (it measures the strict optimum). Laps saved before v15 carry no term_policy
and stopped at IPOPT's default acceptable level; they are NOT re-run: re-polishing
every D-C chain lap moved it by <= 1.5 ms, below every tolerance in the project.
collocate_gate1.py (Gate 1, recorded) is left as it ran.

Run:
  .venv\\Scripts\\python -u scripts\\mesh_convergence.py run --ds 10 > data\\mesh_ds10.txt 2>&1
  .venv\\Scripts\\python -u scripts\\mesh_convergence.py run --ds 6  > data\\mesh_ds6.txt 2>&1
  .venv\\Scripts\\python -u scripts\\mesh_convergence.py run --ds 4  > data\\mesh_ds4.txt 2>&1
  .venv\\Scripts\\python scripts\\mesh_convergence.py report
  .venv\\Scripts\\python -u scripts\\mesh_convergence.py run --ds 4 --starts cont > data\\mesh_ds4_cont.txt 2>&1
  .venv\\Scripts\\python -u scripts\\mesh_convergence.py run --ds 3 --starts cont > data\\mesh_ds3_cont.txt 2>&1
  .venv\\Scripts\\python -u scripts\\mesh_convergence.py strict > data\\mesh_strict.txt 2>&1
  .venv\\Scripts\\python -u scripts\\mesh_convergence.py strict --tight > data\\mesh_tight.txt 2>&1
  .venv\\Scripts\\python -u scripts\\mesh_convergence.py fixeps > data\\mesh_fixeps.txt 2>&1
  .venv\\Scripts\\python -u scripts\\mesh_convergence.py fixeps --eps 0.18 > data\\mesh_fixeps018.txt 2>&1
"""
import argparse
import time
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
OUT_ROOT = HERE.parent / "data" / "mesh_conv"
OUT = OUT_ROOT / "R26"           # set per rule version in main(): results of different
VERSION = "R26"                  # versions never share (or overwrite) a folder

DS_LIST = (10.0, 6.0, 4.0)       # m; Rule 26 sweep (2 m only if 4 m is tractable)
STARTS = ("base", "pert")
PERTURB_AMP = 0.02               # +-2 % of v: a realistic warm-start error, small
                                 # enough not to push many nodes over the grip circle
PERTURB_LEN_M = 100.0            # m; correlation length of n(s) (corner scale)
PERTURB_SEED = 0                 # fixed: the perturbation is pre-registered (Rule 25)
MAX_ITER = 5000                  # as collocate_gate1.py
EPS_COEF, POLISH_RATIO = 0.3, 10.0   # kernel defaults; nominal eps_final = 0.3*h/10

# ---- a-priori (Rule 13/25), registered BEFORE the run ----
REF_DS10 = {8.5: 93.194, 4.0: 94.886}   # R26 ONLY: ds-10 base laps of the SYMMETRIC
                                        # C5.2.21 model (0.97 P_k both signs), s
SIGMA_OLD_S = {8.5: 0.080, 4.0: 0.016}  # R26 noise floor of that model (5e), s
TOTAL_BAND_S = (0.1, 0.6)               # P3: T85(4) - T85(10)
NOISE_MAX_S = 0.1                       # P5: sigma per cap
DC_DRIFT_MAX_S = 0.15                   # P6: |dT_DC(4) - dT_DC(10)|
REL_TOL = 1e-3                          # verdict: 0.1 % of the lap
DC_TOL_S = 0.05                         # verdict: D-C step tolerance floor
# D-C continuation (module docstring), registered before the cont run
CONT_FROM = {4.0: 6.0, 3.0: 4.0}        # cont at ds -> warm from best-of-K at this ds
Q2_SHIFT_MAX_S = 0.040                  # Q2 |T_cont(4) - T_best(6)| per cap
Q3_BASIN_MIN_S = 0.030                  # Q3 4 MJ: min(base, pert)(4) - T_cont(4)
Q4_DC_BAND_S = (1.85, 1.95)             # Q4 D-C_best(4)
RICH_H = (6.0, 4.0, 3.0)                # Richardson meshes (one structure)
RICH_NOISE_S = 0.005                    # identification: |step| > this, one sign
P_SEARCH = (0.2, 4.0)
R2_SHIFT_S = {8.5: (-0.020, -0.005), 4.0: (0.015, 0.040)}
R3_STEP_S = (0.025, 0.055)
R4_P = (0.7, 1.4)
R5_DCSTAR_S = (2.05, 2.25)
# strict re-polish (module docstring), registered before the strict run
STRICT_OPTS = {"acceptable_iter": 0}    # IPOPT acceptable heuristic off
S2_CV_MAX = 1e-4
S3_DLAP_MAX_S = 0.002
S4_DDC_MAX_S = 0.005
# tight-acceptable completion (module docstring), registered before the tight run
T1_CV_MAX = 1e-7
T2_DLAP_MAX_S = 0.002
T3_DC3_REF_S, T3_DDC_MAX_S = 2.019, 0.005
# fixed-eps chain (module docstring), registered before the fixeps run
EPS_FIX = 0.09                          # = (EPS_COEF / POLISH_RATIO) * 3 m (ds-3 nominal)
F1_CV_MAX = 1e-7
F2_ID_MAX_S = 0.002
F3_SLACK_S = 0.0005
EPS_FIX2 = 0.18                         # = (EPS_COEF / POLISH_RATIO) * 6 m (ds-6 nominal)
FIX_LABEL = {EPS_FIX: "F", EPS_FIX2: "E"}   # check prefixes as registered per eps


def results_dir(version, circuit=None, world=None):
    """Folder of one rule version's laps for the kernel's CURRENT force model
    (collocation.MODEL_FORM). Shared by the H1 and hazard-window drivers.
    circuit: world/circuits.py key (None = Suzuka) -> OUT_ROOT/<key>/<VERSION>-<FORM>;
    a bracket world (decision 29g) -> OUT_ROOT/<key>/<world>/<VERSION>-<FORM>. Since
    v20 both circuits are bracketed, so world is required (bracket_world raises
    without it); v19 Suzuka used OUT_ROOT/<VERSION>-<FORM> (archived as *_v19)."""
    from stresstest.physics.collocation import MODEL_FORM
    from stresstest.world.circuits import bracket_world, get_circuit, results_root
    circ = get_circuit(circuit)
    bracket_world(circ, world)            # a bracketed circuit without a world raises
    return results_root(OUT_ROOT, circ, world) / f"{version}-{MODEL_FORM}"


def _feps(fixeps):
    """fixeps flag -> the fixed eps (None when not a fixed-eps lap; True = EPS_FIX)."""
    if fixeps is False or fixeps is None:
        return None
    return EPS_FIX if fixeps is True else float(fixeps)


def _fixdir(eps):
    """Folder of a fixed-eps chain: OUT/fixeps for EPS_FIX (as first run), else
    OUT/fixeps_<eps>."""
    return OUT / ("fixeps" if np.isclose(eps, EPS_FIX) else f"fixeps_{eps:g}")


def _fname(ds, rcap, start, strict=False, fixeps=False):
    fe = _feps(fixeps)
    sub = _fixdir(fe) if fe is not None else (OUT / "strict" if strict else OUT)
    return sub / f"ds{ds:g}_r{rcap:g}_{start}.npz"


def fixeps_chain(rcap):
    """One D-C chain lap per mesh for the fixed-eps pass: (ds, start) pairs; at ds 4
    the faster re-polished of base / cont."""
    out = []
    for ds in RICH_H:
        cands = [st for d_, st in strict_chain(rcap) if d_ == ds]
        laps = {st: _load(ds, rcap, st, strict=True) for st in cands}
        laps = {st: z for st, z in laps.items() if _ok(z)}
        if laps:
            out.append((ds, min(laps, key=lambda st: laps[st]["lap"])))
    return out


def strict_chain(rcap):
    """The laps that make up the D-C chain for one cap: (ds, start) pairs."""
    _, st6 = load_best(OUT, 6.0, rcap)
    return [(6.0, st6), (4.0, "base"), (4.0, "cont"), (3.0, "cont")]


def smooth_periodic_noise(n_nodes, h, length_m, seed):
    """Zero-mean periodic noise on n_nodes unique nodes, Gaussian-smoothed with
    standard deviation length_m (circular convolution via FFT), scaled to max |n| = 1.
    Deterministic for a given seed."""
    rng = np.random.default_rng(seed)
    w = rng.standard_normal(n_nodes)
    k = np.fft.rfftfreq(n_nodes, d=h)                       # cycles per metre
    w = np.fft.irfft(np.fft.rfft(w) * np.exp(-2.0 * (np.pi * k * length_m) ** 2),
                     n=n_nodes)
    w -= w.mean()
    return w / np.max(np.abs(w))


def setup(rule_version=None, circuit=None, world=None):
    """World, vehicle, three-pass warm start and cap tables -- the same build as
    collocate_gate1.main(), imported, not retyped. rule_version: a rulebook file stem
    (e.g. 'r27', 'r26_l_deploy'); None = plot_gate1_qss.RULE_VERSION (every existing
    caller). Only the rulebook moves with it: world, grip fit, gears and q_d are
    rule-free; the three-pass warm start, the cap tables and the energy rules are
    rebuilt under the given version (deploy curve via rulebook.session).
    circuit: world/circuits.py key; None = Suzuka. Since v20 every circuit is
    bracketed, so a world is required (an old caller passing none is refused). The circuit sets the OpenF1 session and the fitted
    q_d^S; a circuit without a fitted q_d^S is refused here, before any download, and
    so is a non-Suzuka circuit whose output folder OUT is not inside its own subtree
    (callers set OUT = results_dir(version, circuit) first). The grip fit and the
    gear schedule are re-fitted live from that circuit's telemetry, as for Suzuka.
    world: a bracket world of a bracketed circuit (decision 29g: Monza 'fast' /
    'slow', world/circuits.py bracket_world): its q_d and mu multiplier, with the
    circuit's fixed grip (grip_fixed, decision 29e) instead of the live corner fit."""
    from stresstest.physics import qss
    from stresstest.physics.mass import min_mass
    from stresstest.physics.setup_stamp import make_stamp
    from stresstest.rulebook.loader import load_rulebook
    from stresstest.world.align import align_car_data
    from stresstest.world.openf1 import load_car_data, load_fastest_lap_xy
    from plot_gate1_qss import (DS_MESH, RULE_VERSION, build_gears, build_world,
                                fit_grip, held_value_mask, make_closures, resample)
    from collocate_gate1 import build_cap_tables, energy_rules
    from types import SimpleNamespace
    from stresstest.world.circuits import bracket_world, check_results_dir, get_circuit

    circ = get_circuit(circuit)
    wld = bracket_world(circ, world)      # the ARGUMENT world (a name); the local
                                          # world below is the built track world
    q_d = wld["q_d"]
    check_results_dir(OUT, OUT_ROOT, circ, None if wld["name"] == "nominal" else wld["name"])
    trace = load_fastest_lap_xy(circ.year, circ.country, circ.session,
                                circuit=circ.openf1_short)
    car = load_car_data(circ.year, circ.country, circ.session, circuit=circ.openf1_short)
    rb = load_rulebook(rule_version or RULE_VERSION)
    m = min_mass("qualifying")
    world = build_world(trace)
    aligned = align_car_data(trace, car)
    bad = held_value_mask(aligned.speed)
    if circ.grip_fixed is None:
        grip = fit_grip(world, aligned, m)                # live fit (Suzuka, v18)
    else:
        grip = SimpleNamespace(mu=circ.grip_fixed[0] * wld["mu_scale"],
                               q_l=circ.grip_fixed[1])
    sched, shift_rpm = build_gears(car, trace)
    drive_force_at, deploy_dc_at = make_closures(rb, sched)
    s_u, kappa_u, theta_u, v_meas_u, span = resample(world, aligned, bad, DS_MESH)
    res = qss.solve_qss(s_u, kappa_u, theta_u, m, grip.mu, grip.q_l,
                        q_d, drive_force_at, deploy_dc_at,
                        lap_length=world["lap_length"])
    rules = energy_rules(rb)
    v_grid, pice, dep, tq_dep, tq_har = build_cap_tables(rb, sched,
                                                         v_grid_hi=circ.v_grid_hi)
    stamp = make_stamp(rb, m, q_d=q_d, mu=grip.mu, q_l=grip.q_l,
                       v_grid_hi=float(v_grid[-1]))      # recorded only (decision 37 (b))
    OUT.mkdir(parents=True, exist_ok=True)
    np.savez(OUT / "measured.npz", s=s_u, v_meas=v_meas_u, s_3p=res.s, v_3p=res.v,
             span=np.array(span if span is not None else (np.nan, np.nan)),
             lap_3p=res.lap_time_s, L=world["lap_length"], **stamp)
    print(f"=== setup [{circ.name}, world {wld['name']}: q_d {q_d:.4f}, mu {grip.mu:.3f}, "
          f"q_l {grip.q_l:.3f}]: three-pass {res.lap_time_s:.3f} s, mu={grip.mu:.3f}, "
          f"N_lim={shift_rpm:.0f} ===", flush=True)
    return dict(world=world, m=m, grip=grip, res=res, q_d=q_d, version=rb.name,
                circuit=circ.key, world_name=wld["name"], stamp=stamp,
                soc=rules["soc_window"], ers=rules["ers_cap"], tables=dict(
                    v_grid=v_grid, pice_max_grid=pice, deploy_cap_grid=dep,
                    torque_cap_dep_grid=tq_dep, torque_cap_har_grid=tq_har))


def cont_warm(d, s_fine):
    """Full warm start on the mesh s_fine from a saved lap d (another mesh, same lap
    length): node arrays (v, E, P_k, F_x) interpolated at the fine nodes, midpoint
    controls (P_km, F_xm) at the fine midpoints from the coarse midpoints, t rebuilt
    by the trapezoid of 1/v. Linear, non-periodic (both meshes hold s = 0 and s = L;
    E is not periodic). Returns an object with the attributes the kernel's warm path
    reads (collocation.solve_collocation, warm=)."""
    from types import SimpleNamespace
    s_c = np.asarray(d["s"], float)
    s_f = np.asarray(s_fine, float)
    if not np.isclose(s_c[-1], s_f[-1], rtol=0.0, atol=1e-6):
        raise ValueError(f"lap lengths differ: {s_c[-1]} vs {s_f[-1]} m")
    m_c = 0.5 * (s_c[:-1] + s_c[1:])
    m_f = 0.5 * (s_f[:-1] + s_f[1:])
    v = np.interp(s_f, s_c, np.asarray(d["v"], float))
    t = np.concatenate(([0.0], np.cumsum(0.5 * np.diff(s_f) * (1.0 / v[:-1]
                                                               + 1.0 / v[1:]))))
    return SimpleNamespace(
        v=v, t=t,
        E=np.interp(s_f, s_c, np.asarray(d["E"], float)),
        p_k=np.interp(s_f, s_c, np.asarray(d["p_k"], float)),
        f_x=np.interp(s_f, s_c, np.asarray(d["f_x"], float)),
        p_km=np.interp(m_f, m_c, np.asarray(d["p_km"], float)),
        f_xm=np.interp(m_f, m_c, np.asarray(d["f_xm"], float)))


def start_seed(start):
    """Perturbation seed of a start name: 'pert' -> PERTURB_SEED, 'pertK' -> K,
    'base' -> None (unperturbed)."""
    if start == "base":
        return None
    if start == "pert":
        return PERTURB_SEED
    if start.startswith("pert") and start[4:].isdigit():
        return int(start[4:])
    raise ValueError(f"unknown start {start!r}")


def load_best(res_dir, ds, cap):
    """Best-of-K reference at one mesh: the fastest comparable lap over EVERY saved
    start (base, pert, pertK) for one cap. Returns (dict of the .npz, start name).
    Laps of another force model, or without the current setup stamp
    (physics.setup_stamp), raise (never paired); failed / unsuccessful solves
    and laps at a non-nominal eps are skipped. Shared by the H1 and window drivers."""
    from stresstest.physics.collocation import MODEL_FORM
    from stresstest.physics.setup_stamp import check_stamp
    best = None
    for f in sorted(res_dir.glob(f"ds{ds:g}_r{cap:g}_*.npz")):
        d = dict(np.load(f, allow_pickle=False))
        check_stamp(d, f.name)            # a stale lap raises, failed or not
        if bool(d["failed"]):
            continue
        form = str(d["model_form"]) if "model_form" in d else None
        if form != MODEL_FORM:
            raise ValueError(f"{f.name}: model_form {form!r}, kernel {MODEL_FORM!r} "
                             f"-- re-run mesh_convergence")
        if not (bool(d["success"]) and np.isclose(float(d["eps_final"]),
                                                  EPS_COEF * float(d["h"]) / POLISH_RATIO)):
            continue
        start = f.stem.split("_", 2)[2]
        if best is None or float(d["lap"]) < float(best[0]["lap"]):
            best = (d, start)
    if best is None:
        raise FileNotFoundError(f"no ds{ds:g} results for {cap:g} MJ in {res_dir}")
    return best


def solve_one(ctx, ds, rcap, start, strict=False, tight=False, fixeps=False,
              warm_src=None, warm_meta=None):
    """One lap. strict=True: re-solve the SAVED lap (ds, rcap, start) on its own mesh,
    warm-started from itself, one stage at the nominal eps, acceptable heuristic off
    (STRICT_OPTS); saved under OUT/strict/ (module docstring).
    warm_src: a saved lap dict on THIS mesh to warm-start from fully (the 'cont' path:
    one stage at the nominal eps). Start 'wref' = the lap as given, 'wpert' / 'wpertK'
    = it with the registered +-2 % v perturbation (seed as 'pert' / 'pertK').
    flatout_index decision 31b; None (default) changes nothing."""
    from stresstest.physics import collocation as co
    from collocate_gate1 import collo_world

    s_c, kappa_c, theta_c, L = collo_world(ctx["world"], ds)
    res = ctx["res"]
    v_warm = np.interp(s_c, res.s, res.v, period=L)
    pk_warm = np.interp(s_c, res.s, res.deploy_kw, period=L)
    h = float(s_c[1] - s_c[0])
    tight_opts = dict(co.ACCEPTABLE_TIGHT)            # the v15 policy (docstring)
    extra = dict(polish=True, ipopt_options=tight_opts)
    cont_meta = {}
    fe = _feps(fixeps)
    if fe is not None:
        # eps held at fe, warm from this lap's own re-polished solution
        src = _load(ds, rcap, start, strict=True)
        if not _ok(src):
            raise ValueError(f"fixeps: no re-polished source lap ds{ds:g} {rcap:g} {start}")
        if not np.allclose(np.asarray(src["s"]), s_c, rtol=0.0, atol=1e-9):
            raise ValueError("fixeps: the source lap is not on this mesh")
        extra = dict(polish=False, eps_coef=fe / h, warm=cont_warm(src, s_c),
                     ipopt_options=tight_opts)
        cont_meta = dict(src_lap=float(src["lap"]), src_term=str(src.get("term", "")),
                         eps_fix=fe, term="tight")
    elif strict:
        src = _load(ds, rcap, start)
        if not _ok(src):
            raise ValueError(f"strict: no comparable source lap ds{ds:g} {rcap:g} {start}")
        if not np.allclose(np.asarray(src["s"]), s_c, rtol=0.0, atol=1e-9):
            raise ValueError("strict: the source lap is not on this mesh")
        opts = tight_opts if tight else STRICT_OPTS
        extra = dict(polish=False, eps_coef=EPS_COEF / POLISH_RATIO,
                     warm=cont_warm(src, s_c), ipopt_options=opts)
        cont_meta = dict(src_lap=float(src["lap"]),
                         src_status=str(src["status"]) if "status" in src else "",
                         term="tight" if tight else "strict")
        old = _load(ds, rcap, start, strict=True) if tight else None
        if old is not None and old["failed"]:
            cont_meta.update(strict_fail_msg=str(old["msg"])[-300:],
                             strict_fail_wall_s=float(old["wall_s"]))
    elif start == "cont":
        # structure held, mesh changed: full warm from the best-of-K lap of the
        # coarser mesh, ONE stage at the nominal final eps (module docstring)
        if ds not in CONT_FROM:
            raise ValueError(f"no continuation source for ds {ds:g}")
        dc_, st_ = load_best(OUT, CONT_FROM[ds], rcap)
        extra = dict(polish=False, eps_coef=EPS_COEF / POLISH_RATIO,
                     warm=cont_warm(dc_, s_c), ipopt_options=tight_opts)
        cont_meta = dict(cont_from_ds=CONT_FROM[ds], cont_from_start=st_,
                         cont_from_lap=float(dc_["lap"]))
    elif warm_src is not None:
        if not np.allclose(np.asarray(warm_src["s"]), s_c, rtol=0.0, atol=1e-9):
            raise ValueError("warm_src: the source lap is not on this mesh")
        if start != "wref" and not start.startswith("wpert"):
            raise ValueError(f"warm_src starts are 'wref' / 'wpert[K]', not {start!r}")
        w = cont_warm(warm_src, s_c)
        seed = None if start == "wref" else start_seed(start[1:])
        if seed is not None:
            n = smooth_periodic_noise(len(s_c) - 1, h, PERTURB_LEN_M, seed)
            w.v = w.v * (1.0 + PERTURB_AMP * np.append(n, n[0]))
            w.t = np.concatenate(([0.0], np.cumsum(0.5 * h * (1.0 / w.v[:-1]
                                                               + 1.0 / w.v[1:]))))
        extra = dict(polish=False, eps_coef=EPS_COEF / POLISH_RATIO, warm=w,
                     ipopt_options=tight_opts)
        cont_meta = dict(warm_meta or {})
    else:
        seed = start_seed(start)
        if seed is not None:
            n = smooth_periodic_noise(len(s_c) - 1, h, PERTURB_LEN_M, seed)
            v_warm = v_warm * (1.0 + PERTURB_AMP * np.append(n, n[0]))
    t0 = time.perf_counter()
    try:
        r = co.solve_collocation(
            s_c, kappa_c, theta_c, ctx["m"], ctx["grip"].mu, ctx["grip"].q_l,
            recharge_cap_mj=rcap, v_warm=v_warm, pk_warm=pk_warm,
            soc_window_mj=ctx["soc"], ers_abs_cap_kw=ctx["ers"], q_d=ctx["q_d"],
            max_iter=MAX_ITER, verbose=False, **extra, **ctx["tables"])
    except RuntimeError as e:          # recorded, NOT retried at another eps
        wall = time.perf_counter() - t0
        np.savez(_fname(ds, rcap, start, strict, fixeps), failed=True, wall_s=wall, h=h,
                 msg=str(e)[:500], **ctx["stamp"])
        print(f"   ds={ds:g} R={rcap:g} {start}: FAILED after {wall/60:.1f} min",
              flush=True)
        return
    wall = time.perf_counter() - t0
    check_grid(r.v, ctx, f"ds{ds:g} R{rcap:g} {start}")     # decision 36 (c)
    np.savez(_fname(ds, rcap, start, strict, fixeps), failed=False, wall_s=wall, h=h,
             model_form=co.MODEL_FORM,
             s=r.s, v=r.v, E=r.E, p_k=r.p_k, lap=r.lap_time_s,
             # full solution: lets a saved ds-6 lap serve as the envelope reference
             # (warm needs p_km / f_xm; the budget needs j_reg) without a re-solve
             f_x=r.f_x, p_km=r.p_km, f_xm=r.f_xm, p_ice=r.p_ice,
             reg_penalty=r.reg_penalty, j_reg=r.j_reg,
             deploy=r.deploy_mj, harvest=r.harvest_mj,
             shadow=r.recharge_shadow_s_per_mj, eps_final=r.eps_final,
             iters=r.iters, success=r.success, status=r.return_status,
             constr_viol=r.constr_viol, inf_du=r.inf_du,
             term_policy="strict" if (strict and not tight and _feps(fixeps) is None)
             else "tight", **cont_meta, **ctx["stamp"])
    tag = (f"{start} fixeps {fe:g}" if fe is not None else
           f"{start} {'tight' if tight else 'strict'}" if strict else start)
    print(f"   ds={ds:g} R={rcap:g} {tag}: lap {r.lap_time_s:.3f} s  "
          f"iters {r.iters}  {r.return_status}  cv {r.constr_viol:.1e}  "
          f"eps {r.eps_final:.3g}  harvest {r.harvest_mj:.2f}  "
          f"shadow {r.recharge_shadow_s_per_mj:.3f}  ({wall/60:.1f} min)", flush=True)


def run(ds_list, caps, force, starts=STARTS):
    todo = [(ds, rc, st) for ds in ds_list for rc in caps for st in starts
            if not stamped_exists(_fname(ds, rc, st)) or force]
    if not todo:
        print("nothing to run (all results present; --force to redo)")
        return
    ctx = setup()
    for ds, rc, st in todo:
        solve_one(ctx, ds, rc, st)


# ------------------------------------------------------------------ report ----
def run_strict(caps, force, tight=False):
    """Strict re-polish of every D-C chain lap (resumable). tight=True: re-solve only
    the chain laps whose strict solve FAILED, with envelope_run.ACCEPTABLE."""
    (OUT / "strict").mkdir(parents=True, exist_ok=True)
    todo = []
    for rc in caps:
        for ds, st in strict_chain(rc):
            z = _load(ds, rc, st, strict=True)
            if tight:
                if z is not None and (z["failed"] or (force and z.get("term") == "tight")):
                    todo.append((ds, rc, st))
            elif force or z is None:
                todo.append((ds, rc, st))
    print(f"{'tight-acceptable' if tight else 'strict'} re-polish: {len(todo)} solves "
          f"to run: {todo}", flush=True)
    if not todo:
        return
    ctx = setup()
    for ds, rc, st in todo:
        solve_one(ctx, ds, rc, st, strict=True, tight=tight)


def run_fixeps(caps, force, eps=EPS_FIX):
    """Fixed-eps chain at eps (resumable)."""
    _fixdir(eps).mkdir(parents=True, exist_ok=True)
    todo = [(ds, rc, st) for rc in caps for ds, st in fixeps_chain(rc)
            if not stamped_exists(_fname(ds, rc, st, fixeps=eps)) or force]
    print(f"fixed-eps chain (eps {eps:g}): {len(todo)} solves to run: {todo}",
          flush=True)
    if not todo:
        return
    ctx = setup()
    for ds, rc, st in todo:
        solve_one(ctx, ds, rc, st, fixeps=eps)


def _load(ds, rcap, start, strict=False, fixeps=False):
    f = _fname(ds, rcap, start, strict, fixeps)
    if not f.exists():
        return None
    d = dict(np.load(f, allow_pickle=False))
    d = {k: (v.item() if np.ndim(v) == 0 else v) for k, v in d.items()}
    from stresstest.physics.setup_stamp import check_stamp
    check_stamp(d, f.name)                # a stale lap raises, failed or not
    if not d["failed"]:
        from stresstest.physics.collocation import MODEL_FORM
        fe = _feps(fixeps)
        eps_ref = fe if fe is not None else EPS_COEF * d["h"] / POLISH_RATIO
        d["comparable"] = bool(np.isclose(d["eps_final"], eps_ref)
                               and d.get("model_form") == MODEL_FORM)
    return d


def stamped_exists(f):
    """True if the result file f exists and carries the current setup stamp; False
    if it does not exist. A file without the stamp, or with another one, raises
    (setup_stamp.StaleLapError): a planner never counts it as done and never
    overwrites it, even with --force."""
    if not f.exists():
        return False
    from stresstest.physics.setup_stamp import check_stamp
    check_stamp(dict(np.load(f, allow_pickle=False)), f.name)
    return True


class GridBreachError(ValueError):
    """A solved lap reached the top of the cap-table speed grid (decision 36 (c))."""


def check_grid(v, ctx, where):
    """Decision 36 (c): refuse a solved lap whose peak speed is inside the headroom
    below the cap-table grid top (collocate_gate1.grid_headroom_ok). Above the last
    grid point the CasADi interpolants extrapolate silently, so such a lap ran on caps
    that were never tabulated. Called after every solve and BEFORE the save: the lap
    is not written, so a planner still lists it as pending once the grid is raised.
    Raising stops the run (the solve loops catch RuntimeError only): a breach is a
    stop-and-decide event, never a silent re-grid."""
    from collocate_gate1 import GRID_MARGIN_MS, grid_headroom_ok
    v_hi = float(ctx["tables"]["v_grid"][-1])
    v_pk = float(np.max(np.asarray(v, float)))
    if not grid_headroom_ok(v_pk, v_hi):
        raise GridBreachError(
            f"{where}: lap peak {v_pk:.2f} m/s ({3.6*v_pk:.1f} km/h) is within "
            f"{GRID_MARGIN_MS:g} m/s of the cap-table grid top {v_hi:g} m/s "
            f"({ctx.get('version', '?')}, {ctx.get('circuit', '?')}, world "
            f"{ctx.get('world_name', '?')}). Not saved. Stop and decide on the grid "
            f"(grid_preflight.py failure rule).")


def _ok(d):
    return d is not None and not d["failed"] and d["success"] and d["comparable"]


def report(caps):
    print(f"=== mesh convergence ({VERSION}, Suzuka Q, quali deploy, point mass) ===")
    R = {(ds, rc, st): _load(ds, rc, st) for ds in DS_LIST for rc in caps
         for st in STARTS}
    print(f"{'ds':>4} {'R':>4} {'start':>5} {'lap [s]':>9} {'iters':>6} "
          f"{'harv':>5} {'shadow':>7} {'wall':>5}  status  (wall in min)")
    for (ds, rc, st), d in R.items():
        if d is None:
            print(f"{ds:4g} {rc:4g} {st:>5}   -- not run --")
        elif d["failed"]:
            print(f"{ds:4g} {rc:4g} {st:>5}   FAILED ({d['wall_s']/60:.1f} min)")
        else:
            flag = "ok" if _ok(d) else ("NOT COMPARABLE" if not d["comparable"]
                                        else "not success")
            print(f"{ds:4g} {rc:4g} {st:>5} {d['lap']:9.3f} {d['iters']:6d} "
                  f"{d['harvest']:5.2f} {d['shadow']:7.3f} {d['wall_s']/60:5.1f}  {flag}")

    T = {k: R[k]["lap"] for k in R if _ok(R[k])}
    # P5 noise floor per cap: max |base - pert| over ds
    sigma = {}
    for rc in caps:
        dev = [abs(T[(ds, rc, "base")] - T[(ds, rc, "pert")]) for ds in DS_LIST
               if (ds, rc, "base") in T and (ds, rc, "pert") in T]
        sigma[rc] = max(dev) if dev else np.nan
        print(f"P5 noise floor R={rc:g}: sigma = {sigma[rc]*1e3:.0f} ms over "
              f"{len(dev)} pairs  (a-priori <= {NOISE_MAX_S*1e3:.0f} ms)  "
              f"{'PASS' if dev and sigma[rc] <= NOISE_MAX_S else 'FAIL/NA'}")

    # P1 (re-registered with the C5.2.21 harvest fix). The old line checked that ds 10
    # reproduced the symmetric model to 1 ms; under the fixed model it measures the
    # fix. The new force ceiling is <= the old one everywhere (harvest P/0.97 <
    # 0.97 P; deploy lower by <= 28 W), so the feasible set shrinks and the global
    # optimum cannot get faster; a different local optimum can move by the start
    # noise. Prediction: dT = T_new - T_old >= -sigma_old.
    for rc in caps:
        k = (10.0, rc, "base")
        if VERSION == "R26" and k in T and rc in REF_DS10:
            dd = T[k] - REF_DS10[rc]
            print(f"P1 ds10 fix effect R={rc:g}: {T[k]:.3f} vs symmetric "
                  f"{REF_DS10[rc]:.3f} ({dd*1e3:+.1f} ms; predicted >= "
                  f"{-SIGMA_OLD_S[rc]*1e3:.0f} ms)  "
                  f"{'PASS' if dd >= -SIGMA_OLD_S[rc] else 'PREDICTION MISSED'}")

    def tb(ds, rc):
        return T.get((ds, rc, "base"), np.nan)

    # P2-P4 on the 8.5 MJ lap
    rc0 = caps[0]
    t10, t6, t4 = tb(10.0, rc0), tb(6.0, rc0), tb(4.0, rc0)
    if np.isfinite([t10, t6, t4]).all():
        d1, d2 = t6 - t10, t4 - t6
        print(f"P2 monotone R={rc0:g}: T10 {t10:.3f} < T6 {t6:.3f} < T4 {t4:.3f}  "
              f"{'PASS' if (d1 > 0 and d2 > 0) else 'FAIL'}")
        lo, hi = TOTAL_BAND_S
        print(f"P3 total T4-T10 = {t4-t10:+.3f} s  (a-priori {lo}-{hi})  "
              f"{'PASS' if lo <= t4 - t10 <= hi else 'FAIL'}")
        print(f"P4 convergent |T4-T6| {abs(d2):.3f} < |T6-T10| {abs(d1):.3f}  "
              f"{'PASS' if abs(d2) < abs(d1) else 'FAIL'}")
        sg = sigma.get(rc0, np.nan)
        if np.isfinite(sg) and abs(d1) > 2 * sg and abs(d2) > 2 * sg and d1 * d2 > 0:
            ratio = d1 / d2
            ps = np.linspace(0.2, 4.0, 3801)
            f = (10 ** ps - 6 ** ps) / (6 ** ps - 4 ** ps)
            i = int(np.argmin(np.abs(f - ratio)))
            p = ps[i]
            if i in (0, len(ps) - 1):       # best match on the search bound: the
                print(f"   Richardson: ratio {ratio:.2f} -> order at the search bound "
                      f"(p {p:.2f}): not identified; no T* reported")
            else:
                print(f"   Richardson: ratio {ratio:.2f} -> observed order p = {p:.2f} "
                      f"(1 = switch-limited O(h), 2 = geometry O(h^2))")
                c_h = d2 / (6.0 ** p - 4.0 ** p)            # T = T* + C h^p
                t_star = t4 - c_h * 4.0 ** p
                print(f"   extrapolated T* = {t_star:.3f} s -> residual mesh error at "
                      f"ds 4 = {(t4 - t_star)*1e3:+.0f} ms (report alongside T4)")
        else:
            print("   Richardson: a difference is within 2 sigma (or sign change) -- "
                  "order p not identifiable")
    else:
        print("P2-P4: need ok base solves at ds 10, 6, 4 for R="
              f"{rc0:g}")

    # P6 + verdict on D-C (needs both caps)
    if len(caps) >= 2:
        rcA, rcB = caps[0], caps[1]
        dc = {ds: tb(ds, rcB) - tb(ds, rcA) for ds in DS_LIST}
        for ds in DS_LIST:
            print(f"   D-C dT({rcA:g}->{rcB:g} MJ) at ds {ds:g}: {dc[ds]:+.3f} s")
        if np.isfinite([dc[10.0], dc[4.0]]).all():
            drift = dc[4.0] - dc[10.0]
            print(f"P6 D-C drift ds10->4 = {drift:+.3f} s  (a-priori within "
                  f"+-{DC_DRIFT_MAX_S})  {'PASS' if abs(drift) <= DC_DRIFT_MAX_S else 'FAIL'}")
        sdc = np.hypot(sigma.get(rcA, np.nan), sigma.get(rcB, np.nan))
        if np.isfinite([t6, t4, dc[6.0], dc[4.0], sdc]).all():
            tol_t = max(2 * sigma[rcA], REL_TOL * t4)
            tol_dc = max(2 * sdc, DC_TOL_S)
            ok_t = abs(t4 - t6) <= tol_t
            ok_dc = abs(dc[4.0] - dc[6.0]) <= tol_dc
            print(f"VERDICT lap |T4-T6| {abs(t4-t6)*1e3:.0f} ms <= {tol_t*1e3:.0f} ms: "
                  f"{ok_t};  D-C |step| {abs(dc[4.0]-dc[6.0])*1e3:.0f} ms <= "
                  f"{tol_dc*1e3:.0f} ms: {ok_dc}  ->  "
                  f"{'CONVERGED at ds 4' if ok_t and ok_dc else 'NOT CONVERGED'}")

    if any(_fname(ds, rc, "cont").exists() for ds in CONT_FROM for rc in caps):
        cont_section(caps)
    if (OUT / "strict").is_dir() and any((OUT / "strict").glob("*.npz")):
        strict_section(caps)
    for eps in FIX_LABEL:
        if _fixdir(eps).is_dir() and any(_fixdir(eps).glob("*.npz")):
            fixeps_section(caps, eps)
    make_figures(R, caps, sigma)


def _cont_row(ds_f, rc):
    """(cont lap dict, coarse best dict, coarse start, base/pert best lap) or None."""
    d = _load(ds_f, rc, "cont")
    if not _ok(d):
        print(f"   ds {ds_f:g} {rc:g} MJ cont: "
              f"{'not run' if d is None else 'FAILED / not comparable'}")
        return None
    bc, stc = load_best(OUT, CONT_FROM[ds_f], rc)
    bp = [_load(ds_f, rc, st) for st in STARTS]
    tbp = min((x["lap"] for x in bp if _ok(x)), default=np.nan)
    vc = np.interp(d["s"], np.asarray(bc["s"]), np.asarray(bc["v"]))
    dv = (np.asarray(d["v"]) - vc) * 3.6
    shift = d["lap"] - float(bc["lap"])
    print(f"   ds {ds_f:g} {rc:g} MJ: cont {d['lap']:.3f} s ({d['iters']} iters, "
          f"{d.get('status', '')}) from ds {CONT_FROM[ds_f]:g} {stc} "
          f"{float(bc['lap']):.3f} s -> mesh shift {shift*1e3:+.1f} ms; base/pert best "
          f"{tbp:.3f} s (cont {(d['lap'] - tbp)*1e3:+.1f} ms); |v_cont - "
          f"v_ds{CONT_FROM[ds_f]:g}| rms {np.sqrt(np.mean(dv**2)):.2f}, max "
          f"{np.max(np.abs(dv)):.1f} km/h")
    return d, bc, stc, tbp, shift


def _dc_best(ds, rcA, rcB, show=True):
    (a, sa), (b, sb) = load_best(OUT, ds, rcA), load_best(OUT, ds, rcB)
    dc = float(b["lap"]) - float(a["lap"])
    if show:
        print(f"   D-C_best at ds {ds:g}: {dc:+.3f} s ({rcB:g} MJ {sb} "
              f"{float(b['lap']):.3f} - {rcA:g} MJ {sa} {float(a['lap']):.3f})")
    return dc


def richardson3(dc, hs=RICH_H, noise=RICH_NOISE_S, p_range=P_SEARCH):
    """Three-mesh Richardson for D-C(h) = D-C* + C h^p (h1 > h2 > h3). Returns a dict:
    identified (bool), why, p, c, dc_star, resid (= D-C(h3) - D-C*)."""
    h1, h2, h3 = hs
    d1, d2 = dc[h2] - dc[h1], dc[h3] - dc[h2]
    out = dict(identified=False, why="", p=np.nan, c=np.nan, dc_star=np.nan,
               resid=np.nan, d1=d1, d2=d2)
    if not (abs(d1) > noise and abs(d2) > noise):
        out["why"] = f"a step is within the {noise*1e3:g} ms identification noise"
        return out
    if d1 * d2 <= 0:
        out["why"] = "the steps change sign (not monotone)"
        return out
    ps = np.linspace(p_range[0], p_range[1], 3801)
    f = (h1 ** ps - h2 ** ps) / (h2 ** ps - h3 ** ps)
    i = int(np.argmin(np.abs(f - d1 / d2)))
    if i in (0, len(ps) - 1):
        out["why"] = f"step ratio {d1/d2:.2f} -> order on the search bound"
        return out
    p = float(ps[i])
    c = d2 / (h3 ** p - h2 ** p)
    out.update(identified=True, p=p, c=c, dc_star=dc[h3] - c * h3 ** p,
               resid=c * h3 ** p)
    return out


def _print_cap_seq(rc, seq):
    """One cap's three-mesh lap sequence, its per-metre steps and richardson3."""
    h1, h2, h3 = RICH_H
    r = richardson3(seq)
    st = (seq[h2] - seq[h1], seq[h3] - seq[h2])
    pm = (st[0] / (h1 - h2), st[1] / (h2 - h3))
    print(f"     {rc:g} MJ: T " + " / ".join(f"{seq[h]:.3f}" for h in RICH_H)
          + f" s; steps {st[0]*1e3:+.1f} / {st[1]*1e3:+.1f} ms ({pm[0]*1e3:+.1f} / "
          f"{pm[1]*1e3:+.1f} ms per m); "
          + (f"identified, p = {r['p']:.2f}" if r["identified"]
             else f"NOT identified ({r['why']})"))
    return r


def strict_section(caps):
    """Strict re-polish of the D-C chain: S1-S4, then the tight-acceptable completion
    T1-T3 (module docstring). A failed correctness gate blocks its verdicts, not the
    data: converged laps are always tabled and plotted, a gap is labelled PARTIAL."""
    rcA, rcB = caps[0], caps[1]
    print("--- strict re-polish of the D-C chain (acceptable heuristic off) ---")
    print("     ds  R   start  term    acceptable [s] (status)   re-polished [s]  "
          "d [ms]  iters  status            constr_viol  inf_du")
    rows, s1, tight_keys = {}, True, []
    for rc in (rcA, rcB):
        for ds, st in strict_chain(rc):
            a, z = _load(ds, rc, st), _load(ds, rc, st, strict=True)
            if z is None or z["failed"]:
                s1 = False
                print(f"   {ds:4g} {rc:3g} {st:>6}  strict "
                      f"{'not run' if z is None else 'FAILED: ' + str(z['msg'])[-60:]}")
                continue
            term = z.get("term", "strict")
            if term == "tight":
                s1 = False                       # the strict solve of this lap failed
                tight_keys.append((ds, rc, st))
            rows[(ds, rc, st)] = (a, z)
            d = (z["lap"] - a["lap"]) * 1e3
            print(f"   {ds:4g} {rc:3g} {st:>6}  {term:6s}  {a['lap']:.4f} "
                  f"({str(a.get('status', '?'))[:12]})   {z['lap']:.4f}  {d:+7.2f}  "
                  f"{z['iters']:5d}  {z['status'][:16]:16s}  {z['constr_viol']:.1e}   "
                  f"{z['inf_du']:.1e}")
            if term == "tight" and "strict_fail_msg" in z:
                print(f"        (strict attempt: {str(z['strict_fail_msg']).split()[-1]} "
                      f"after {float(z['strict_fail_wall_s'])/60:.1f} min)")
    n_all = sum(len(strict_chain(rc)) for rc in (rcA, rcB))
    strict_ok = {k: v for k, v in rows.items() if v[1].get("term", "strict") == "strict"}
    print(f"S1 every strict solve ended Solve_Succeeded (comparable): "
          f"{'PASS' if s1 else 'FAIL'} ({len(strict_ok)} of {n_all} strict)")
    cv = [v[1]["constr_viol"] for v in rows.values()]
    dl = [abs(v[1]["lap"] - v[0]["lap"]) for v in rows.values()]
    part = "" if len(rows) == n_all else f" [PARTIAL: {len(rows)} of {n_all} laps]"
    print(f"S2 re-polished constr_viol <= {S2_CV_MAX:g} (max {max(cv):.1e}){part}: "
          f"{'PASS' if max(cv) <= S2_CV_MAX else 'PREDICTION MISSED (recorded)'}")
    print(f"S3 |T_re-polished - T_acceptable| <= {S3_DLAP_MAX_S*1e3:g} ms for every lap "
          f"(max {max(dl)*1e3:.2f} ms){part}: "
          f"{'PASS' if max(dl) <= S3_DLAP_MAX_S else 'PREDICTION MISSED (recorded)'}")
    if tight_keys:
        tz = [rows[k][1] for k in tight_keys]
        t1 = all(bool(z["success"]) and bool(z["comparable"])
                 and z["constr_viol"] <= T1_CV_MAX for z in tz)
        print(f"T1 tight solves converged with constr_viol <= {T1_CV_MAX:g}: "
              f"{'PASS' if t1 else 'FAIL'}")
        t2 = max(abs(rows[k][1]["lap"] - rows[k][0]["lap"]) for k in tight_keys)
        print(f"T2 |T_tight - T_acceptable| <= {T2_DLAP_MAX_S*1e3:g} ms (max "
              f"{t2*1e3:.2f} ms): "
              f"{'PASS' if t2 <= T2_DLAP_MAX_S else 'PREDICTION MISSED (recorded)'}")

    def best(ds, rc, rep_):
        laps = [(z if rep_ else a)["lap"] for (d_, r_, _), (a, z) in rows.items()
                if d_ == ds and r_ == rc]
        return min(laps) if laps else np.nan
    dcs = {h: best(h, rcB, True) - best(h, rcA, True) for h in RICH_H}
    dca = {h: best(h, rcB, False) - best(h, rcA, False) for h in RICH_H}
    for h in RICH_H:
        print(f"   D-C at ds {h:g}: acceptable {dca[h]:.4f} s, re-polished "
              f"{dcs[h]:.4f} s ({(dcs[h] - dca[h])*1e3:+.2f} ms)")
    if tight_keys:
        t3 = abs(dcs[3.0] - T3_DC3_REF_S)
        print(f"T3 D-C at ds 3 {dcs[3.0]:.4f} s within {T3_DDC_MAX_S*1e3:g} ms of "
              f"{T3_DC3_REF_S} s: "
              f"{'PASS' if t3 <= T3_DDC_MAX_S else 'PREDICTION MISSED (recorded)'}")
    print("   per-cap re-polished lap sequences:")
    ident = []
    for rc in (rcA, rcB):
        seq = {h: best(h, rc, True) for h in RICH_H}
        if np.isfinite(list(seq.values())).all():
            ident.append(_print_cap_seq(rc, seq)["identified"])
        else:
            print(f"     {rc:g} MJ: incomplete sequence {seq}")
    if np.isfinite(list(dcs.values())).all():
        rich = richardson3(dcs)
        if rich["identified"]:
            trusted = len(ident) == 2 and all(ident)
            print(f"   D-C re-polished Richardson: p = {rich['p']:.2f}, D-C* = "
                  f"{rich['dc_star']:.3f} s, residual at ds 3 {rich['resid']*1e3:+.0f} ms"
                  + ("" if trusted else "  -- NOT trusted: a cap's lap sequence is not "
                     "identified (Debug #30 rule)"))
        else:
            print(f"   D-C re-polished Richardson NOT IDENTIFIED ({rich['why']})")
    same = all(abs(dcs[h] - dca[h]) <= S4_DDC_MAX_S for h in RICH_H
               if np.isfinite(dcs[h]))
    print(f"S4 no cap's re-polished sequence identified, and D-C re-polished within "
          f"{S4_DDC_MAX_S*1e3:g} ms of D-C acceptable at every mesh{part}: "
          f"{'PASS' if (not any(ident)) and same else 'PREDICTION MISSED (recorded)'}"
          f"  -> acceptable-stop hypothesis "
          f"{'REJECTED' if same and not any(ident) else 'NOT rejected -- see above'}")
    make_strict_figure(caps, rows, dca, dcs)


def make_strict_figure(caps, rows, dca, dcs):
    """Validation: T_re-polished - T_acceptable per chain lap (hatched = tight
    acceptable), with the constraint violation. Engineering: D-C vs mesh, acceptable
    vs re-polished."""
    fig, (axl, axs) = plt.subplots(1, 2, figsize=(14, 4.6))
    keys = list(rows)
    d = [(rows[k][1]["lap"] - rows[k][0]["lap"]) * 1e3 for k in keys]
    x = np.arange(len(keys))
    bars = axl.bar(x, d, color=["tab:blue" if k[1] == caps[0] else "tab:orange"
                                for k in keys])
    for b_, k in zip(bars, keys):
        if rows[k][1].get("term", "strict") == "tight":
            b_.set_hatch("//")
    axl.axhspan(-S3_DLAP_MAX_S * 1e3, S3_DLAP_MAX_S * 1e3, color="0.85", zorder=0,
                label=f"S3 band +-{S3_DLAP_MAX_S*1e3:g} ms (hatched = tight acceptable)")
    for i, k in enumerate(keys):
        axl.annotate(f"cv {rows[k][1]['constr_viol']:.0e}", (i, d[i]), fontsize=6,
                     ha="center", va="bottom" if d[i] >= 0 else "top")
    axl.set_xticks(x)
    axl.set_xticklabels([f"ds{k[0]:g}\n{k[1]:g} MJ\n{k[2]}" for k in keys], fontsize=7)
    axl.set_ylabel("T_re-polished - T_acceptable [ms]")
    axl.set_title("Re-polish (validation): lap change per chain lap")
    axl.grid(alpha=0.3, axis="y")
    axl.legend(fontsize=7)
    hs = list(RICH_H)
    for lab, dc, mk in (("acceptable", dca, "o--"), ("re-polished", dcs, "s-")):
        axs.plot(hs, [dc[h] for h in hs], mk, label=f"D-C, {lab}")
    axs.invert_xaxis()
    axs.set_xlabel("mesh spacing ds [m] (finer ->)")
    axs.set_ylabel(f"D-C: T({caps[1]:g} MJ) - T({caps[0]:g} MJ) [s]")
    axs.set_title("D-C vs mesh, acceptable vs re-polished (engineering)")
    axs.grid(alpha=0.3)
    axs.legend(fontsize=7)
    fig.suptitle(f"Re-polish of the D-C chain ({VERSION}, T2, Suzuka Q)")
    fig.tight_layout()
    f = HERE / "mesh_strict_repolish.png"
    fig.savefig(f, dpi=130)
    plt.close(fig)
    print(f"wrote {f.name} into scripts/")


def _tv(p):
    """Total variation of a control trace (chatter diagnostic)."""
    return float(np.sum(np.abs(np.diff(np.asarray(p, float)))))


def fixeps_section(caps, eps=EPS_FIX):
    """Fixed-eps chain at eps: checks <L>1-<L>4 (L = FIX_LABEL[eps]: F for 0.09, E
    for 0.18) and the verdict rule (module docstring). The identity anchor is the
    mesh whose nominal eps equals eps; monotonicity is judged on the other meshes in
    the direction set by nominal eps vs eps."""
    rcA, rcB = caps[0], caps[1]
    lab = next(v for k, v in FIX_LABEL.items() if np.isclose(k, eps))
    eps_nom = EPS_COEF / POLISH_RATIO
    ds_id = float(np.round(eps / eps_nom, 6))
    mon_ds = [h for h in RICH_H if not np.isclose(h, ds_id)]
    down = [eps_nom * h > eps for h in mon_ds]          # fixed eps below nominal
    if len(set(down)) != 1:
        raise ValueError("monotonicity direction differs between meshes")
    down = down[0]
    print(f"--- fixed-eps chain (eps = {eps:g} on every mesh; nominal eps = "
          f"{EPS_COEF / POLISH_RATIO:g} h) ---")
    print("     ds  R   start  eps nom  T_repolished [s]  T_fix [s]  T_fix - T_rep [ms]"
          "  iters  status            constr_viol  TV(P_k) fix/nom")
    rows, f1 = {}, True
    for rc in (rcA, rcB):
        for ds, st in fixeps_chain(rc):
            r_ = _load(ds, rc, st, strict=True)
            z = _load(ds, rc, st, fixeps=eps)
            if z is None or z["failed"]:
                f1 = False
                print(f"   {ds:4g} {rc:3g} {st:>6}  fixeps "
                      f"{'not run' if z is None else 'FAILED: ' + str(z['msg'])[-60:]}")
                continue
            rows[(ds, rc)] = (r_, z, st)
            f1 &= (bool(z["success"]) and bool(z["comparable"])
                   and z["constr_viol"] <= F1_CV_MAX)
            tvr = _tv(z["p_k"]) / max(_tv(r_["p_k"]), 1e-12)
            print(f"   {ds:4g} {rc:3g} {st:>6}  {EPS_COEF / POLISH_RATIO * ds:7.3f}  "
                  f"{r_['lap']:.4f}          {z['lap']:.4f}  "
                  f"{(z['lap'] - r_['lap'])*1e3:+9.2f}          {z['iters']:5d}  "
                  f"{z['status'][:16]:16s}  {z['constr_viol']:.1e}      {tvr:.2f}")
    n_all = sum(len(fixeps_chain(rc)) for rc in (rcA, rcB))
    print(f"{lab}1 all fixed-eps solves converged, eps_final == {eps:g}, constr_viol "
          f"<= {F1_CV_MAX:g}: {'PASS' if f1 and len(rows) == n_all else 'FAIL'} "
          f"({len(rows)} of {n_all})")
    part = "" if len(rows) == n_all else f" [PARTIAL: {len(rows)} of {n_all}]"
    idm = [(rc, (rows[(ds_id, rc)][1]["lap"] - rows[(ds_id, rc)][0]["lap"]) * 1e3)
           for rc in (rcA, rcB) if (ds_id, rc) in rows]
    f2 = bool(idm) and all(abs(d) <= F2_ID_MAX_S * 1e3 for _, d in idm)
    print(f"{lab}2 identity at ds {ds_id:g} (eps {eps:g} is nominal there) |T_fix - T_rep| <= "
          f"{F2_ID_MAX_S*1e3:g} ms: {[(rc, round(d, 2)) for rc, d in idm]}{part}: "
          f"{'PASS' if f2 and len(idm) == 2 else 'FAIL'}")
    mon = [(ds, rc, round((rows[(ds, rc)][1]["lap"] - rows[(ds, rc)][0]["lap"]) * 1e3, 2))
           for rc in (rcA, rcB) for ds in mon_ds if (ds, rc) in rows]
    if down:
        f3 = all(d <= F3_SLACK_S * 1e3 for _, _, d in mon)
        rel = f"T_fix <= T_rep + {F3_SLACK_S*1e3:g} ms"
    else:
        f3 = all(d >= -F3_SLACK_S * 1e3 for _, _, d in mon)
        rel = f"T_fix >= T_rep - {F3_SLACK_S*1e3:g} ms"
    print(f"{lab}3 eps monotonicity, {rel} at ds {' / '.join(f'{h:g}' for h in mon_ds)} "
          f"(ds, cap, ms): {mon}{part}: "
          f"{'PASS' if f3 else 'PREDICTION MISSED (recorded)'}")
    seqs, ident = {}, {}
    print(f"   per-cap fixed-eps lap sequences (eps {eps:g}):")
    for rc in (rcA, rcB):
        sq = {h: rows[(h, rc)][1]["lap"] for h in RICH_H if (h, rc) in rows}
        if len(sq) == 3:
            seqs[rc] = sq
            ident[rc] = _print_cap_seq(rc, sq)["identified"]
        else:
            print(f"     {rc:g} MJ: incomplete sequence")
    if len(ident) == 2:
        f4 = ident[rcA] and ident[rcB]
        print(f"{lab}4 both caps' fixed-eps sequences identified: "
              f"{'PASS' if f4 else 'PREDICTION MISSED (recorded)'}")
        dcf = {h: seqs[rcB][h] - seqs[rcA][h] for h in RICH_H}
        for h in RICH_H:
            dn = rows[(h, rcB)][0]["lap"] - rows[(h, rcA)][0]["lap"]
            print(f"   D-C at ds {h:g}: nominal eps {dn:.4f} s, fixed eps {dcf[h]:.4f} s "
                  f"(eps effect on D-C {(dn - dcf[h])*1e3:+.1f} ms)")
        rich = richardson3(dcf)
        tol = None
        try:
            import noise_floor as nf
            nf.mc.OUT, nf.mc.VERSION = OUT, VERSION
            tol = 2.0 * np.hypot(nf.lap_sigma(rcA)[0], nf.lap_sigma(rcB)[0])
        except Exception as e:                          # report, never hide
            print(f"   (tolerance unavailable: {e})")
        if all(ident.values()) and rich["identified"] and tol is not None:
            conv = abs(rich["resid"]) <= tol
            print(f"VERDICT D-C at fixed eps: p = {rich['p']:.2f}, D-C_fix* = "
                  f"{rich['dc_star']:.3f} s, |residual at ds 3| "
                  f"{abs(rich['resid'])*1e3:.0f} ms <= {tol*1e3:.0f} ms: "
                  f"{'CONVERGED at fixed eps' if conv else 'NOT CONVERGED at fixed eps'}")
        else:
            why = ("a cap's fixed-eps sequence is not identified"
                   if not all(ident.values()) else
                   f"D-C_fix not identified ({rich['why']})")
            print(f"VERDICT D-C: irregular with eps held ({why}) -> the irregularity is "
                  f"discretisation itself; D-C NOT mesh-converged: D-C(ds 3) = "
                  f"{rows[(3.0, rcB)][0]['lap'] - rows[(3.0, rcA)][0]['lap']:.3f} s, "
                  f"trend ds 6 -> 4 -> 3 as tabled"
                  + ("" if np.isclose(eps, EPS_FIX) else
                     " (stop rule: D-C closes after this run)"))
        make_fixeps_figure(caps, rows, seqs, dcf, eps)
    else:
        make_fixeps_figure(caps, rows, seqs, None, eps)


def make_fixeps_figure(caps, rows, seqs, dcf, eps=EPS_FIX):
    """Validation: v_fix - v_repolished per lap (ds 3 must be ~0: identity).
    Engineering: per-cap T(h) - T(3) at nominal and fixed eps; D-C(h) both."""
    fig, (axv, axt, axd) = plt.subplots(1, 3, figsize=(16, 4.6),
                                        gridspec_kw={"width_ratios": [2, 1, 1]})
    for (ds, rc), (r_, z, st) in sorted(rows.items()):
        vr = np.interp(z["s"], np.asarray(r_["s"]), np.asarray(r_["v"]))
        axv.plot(np.asarray(z["s"]) / 1e3, (np.asarray(z["v"]) - vr) * 3.6, lw=0.7,
                 ls={6.0: "-", 4.0: "--", 3.0: ":"}[ds],
                 color="tab:blue" if rc == caps[0] else "tab:orange",
                 label=f"{rc:g} MJ ds {ds:g}")
    axv.axhline(0.0, color="0.5", lw=0.8)
    axv.set_xlabel("arc length s [km]")
    axv.set_ylabel("v_fix - v_nominal-eps [km/h]")
    axv.set_title(f"Fixed eps {eps:g} (validation): speed change vs nominal eps")
    axv.grid(alpha=0.3)
    axv.legend(fontsize=7, ncol=2)
    hs = list(RICH_H)
    for rc, col in zip(caps[:2], ("tab:blue", "tab:orange")):
        if (3.0, rc) in rows:
            nom = [rows[(h, rc)][0]["lap"] - rows[(3.0, rc)][0]["lap"]
                   for h in hs if (h, rc) in rows]
            axt.plot([h for h in hs if (h, rc) in rows], np.array(nom) * 1e3, "o--",
                     color=col, label=f"{rc:g} MJ nominal eps")
        if rc in seqs:
            axt.plot(hs, [(seqs[rc][h] - seqs[rc][3.0]) * 1e3 for h in hs], "s-",
                     color=col, label=f"{rc:g} MJ eps {eps:g}")
    axt.invert_xaxis()
    axt.set_xlabel("ds [m] (finer ->)")
    axt.set_ylabel("T(ds) - T(ds 3) [ms]")
    axt.set_title("Per-cap lap sequences (engineering)")
    axt.grid(alpha=0.3)
    axt.legend(fontsize=7)
    if dcf is not None:
        dn = [rows[(h, caps[1])][0]["lap"] - rows[(h, caps[0])][0]["lap"] for h in hs]
        axd.plot(hs, dn, "o--", label="D-C, nominal eps")
        axd.plot(hs, [dcf[h] for h in hs], "s-", label=f"D-C, eps {eps:g}")
        axd.legend(fontsize=7)
    axd.invert_xaxis()
    axd.set_xlabel("ds [m] (finer ->)")
    axd.set_ylabel(f"D-C: T({caps[1]:g}) - T({caps[0]:g} MJ) [s]")
    axd.set_title("D-C vs mesh (engineering)")
    axd.grid(alpha=0.3)
    fig.suptitle(f"Fixed-eps D-C chain ({VERSION}, T2, Suzuka Q)")
    fig.tight_layout()
    f = HERE / ("mesh_fixeps.png" if np.isclose(eps, EPS_FIX)
                else f"mesh_fixeps_{eps:g}.png")
    fig.savefig(f, dpi=130)
    plt.close(fig)
    print(f"wrote {f.name} into scripts/")


def cont_section(caps):
    """D-C continuation: ds-4 verdict and Q1-Q4; ds-3 Richardson and R1-R5 (module
    docstring). Each check is scoped to the run it was registered on."""
    import noise_floor as nf
    nf.mc.OUT, nf.mc.VERSION = OUT, VERSION   # nf imports this file as a separate
    #                                           module object: point it at our folder
    rcA, rcB = caps[0], caps[1]
    sig = {rc: nf.lap_sigma(rc)[0] for rc in (rcA, rcB)}
    tol = 2.0 * np.hypot(sig[rcA], sig[rcB])
    print("--- D-C continuation, ds 6 -> 4 (structure held; D-C = best-of-all-starts) ---")
    rows = {}
    for rc in (rcA, rcB):
        r = _cont_row(4.0, rc)
        if r is not None:
            rows[(4.0, rc)] = r
    q1 = all((4.0, rc) in rows for rc in (rcA, rcB))
    print(f"Q1 both cont solves converged and comparable: {'PASS' if q1 else 'FAIL'}")
    if not q1:
        return
    q2 = all(abs(rows[(4.0, rc)][4]) <= Q2_SHIFT_MAX_S for rc in (rcA, rcB))
    print(f"Q2 mesh shift |T_cont - T_best(coarse)| <= {Q2_SHIFT_MAX_S*1e3:.0f} ms "
          f"per cap: {'PASS' if q2 else 'PREDICTION MISSED (recorded)'}")
    d4, _, _, t4bp, _ = rows[(4.0, rcB)]
    gap = t4bp - d4["lap"]
    print(f"Q3 {rcB:g} MJ cont beats base/pert at ds 4 by {gap*1e3:+.1f} ms (>= "
          f"{Q3_BASIN_MIN_S*1e3:.0f}): "
          f"{'PASS' if gap >= Q3_BASIN_MIN_S else 'PREDICTION MISSED (recorded)'}")
    dc = {ds: _dc_best(ds, rcA, rcB) for ds in (6.0, 4.0)}
    step = dc[4.0] - dc[6.0]
    conv = abs(step) <= tol
    lo, hi = Q4_DC_BAND_S
    print(f"VERDICT D-C |step| ds 6 -> 4 {abs(step)*1e3:.0f} ms <= 2 hypot(sigma) "
          f"{tol*1e3:.0f} ms (K = 8 sigma {sig[rcA]*1e3:.1f} / {sig[rcB]*1e3:.1f} ms): "
          f"{'CONVERGED at ds 4' if conv else 'NOT CONVERGED -> ds 3 by continuation'}")
    print(f"Q4 converged with D-C_best(4) {dc[4.0]:.3f} s in [{lo}, {hi}]: "
          f"{'PASS' if conv and lo <= dc[4.0] <= hi else 'PREDICTION MISSED (recorded)'}")
    rich = None
    if any(_fname(3.0, rc, "cont").exists() for rc in (rcA, rcB)):
        print("--- D-C continuation, ds 4 -> 3 + three-mesh Richardson (ds 6 / 4 / 3) ---")
        for rc in (rcA, rcB):
            r = _cont_row(3.0, rc)
            if r is not None:
                rows[(3.0, rc)] = r
        r1 = all((3.0, rc) in rows for rc in (rcA, rcB))
        print(f"R1 both ds-3 cont solves converged and comparable: "
              f"{'PASS' if r1 else 'FAIL'}")
        if r1:
            sh = {rc: rows[(3.0, rc)][4] for rc in (rcA, rcB)}
            r2 = all(R2_SHIFT_S[rc][0] <= sh[rc] <= R2_SHIFT_S[rc][1] for rc in sh)
            print("R2 mesh shift ds 4 -> 3 in band: " + ", ".join(
                f"{rc:g} MJ {sh[rc]*1e3:+.1f} ms in [{R2_SHIFT_S[rc][0]*1e3:+.0f}, "
                f"{R2_SHIFT_S[rc][1]*1e3:+.0f}]" for rc in sh)
                + f": {'PASS' if r2 else 'PREDICTION MISSED (recorded)'}")
            dc[3.0] = _dc_best(3.0, rcA, rcB)
            st3 = dc[3.0] - dc[4.0]
            print(f"R3 D-C step ds 4 -> 3 {st3*1e3:+.1f} ms in [{R3_STEP_S[0]*1e3:+.0f}, "
                  f"{R3_STEP_S[1]*1e3:+.0f}]: "
                  f"{'PASS' if R3_STEP_S[0] <= st3 <= R3_STEP_S[1] else 'PREDICTION MISSED (recorded)'}")
            rich = richardson3(dc)
            print("   per-cap lap sequences (added after the ds-3 run, Debug #30; "
                  "diagnostic, not a registered verdict):")
            for rc in (rcA, rcB):
                seq = {h: float(load_best(OUT, h, rc)[0]["lap"]) for h in RICH_H}
                _print_cap_seq(rc, seq)
            if rich["identified"]:
                p_ok = R4_P[0] <= rich["p"] <= R4_P[1]
                print(f"   Richardson: steps {rich['d1']*1e3:+.1f} / {rich['d2']*1e3:+.1f} ms"
                      f" -> p = {rich['p']:.2f}, D-C* = {rich['dc_star']:.3f} s, residual"
                      f" at ds 3 = {rich['resid']*1e3:+.0f} ms")
                print(f"R4 observed order p {rich['p']:.2f} in [{R4_P[0]}, {R4_P[1]}]: "
                      f"{'PASS' if p_ok else 'PREDICTION MISSED (recorded)'}")
                conv3 = abs(rich["resid"]) <= tol
                print(f"VERDICT D-C (Richardson) |D-C3 - D-C*| {abs(rich['resid'])*1e3:.0f} ms"
                      f" <= {tol*1e3:.0f} ms: "
                      f"{'CONVERGED at ds 3' if conv3 else 'NOT CONVERGED at ds 3'}; report "
                      f"D-C* = {rich['dc_star']:.3f} s (D-C3 = {dc[3.0]:.3f} s)")
                r5 = (not conv3) and R5_DCSTAR_S[0] <= rich["dc_star"] <= R5_DCSTAR_S[1]
                print(f"R5 NOT CONVERGED at ds 3 and D-C* in [{R5_DCSTAR_S[0]}, "
                      f"{R5_DCSTAR_S[1]}] s: {'PASS' if r5 else 'PREDICTION MISSED (recorded)'}")
            else:
                d2 = rich["d2"]
                band = [dc[3.0] - d2 * 3.0 ** q / (3.0 ** q - 4.0 ** q) for q in (1, 2)]
                print(f"   Richardson NOT IDENTIFIED ({rich['why']}); D-C3 = "
                      f"{dc[3.0]:.3f} s, last-step extrapolation p = 1 -> {band[0]:.3f} s,"
                      f" p = 2 -> {band[1]:.3f} s")
                print("R4 order identified: PREDICTION MISSED (recorded)")
                print("VERDICT D-C (Richardson): NOT IDENTIFIED -- no residual estimate")
                print("R5: PREDICTION MISSED (recorded) (needs an identified order)")
    make_cont_figure(caps, rows, dc, tol, rich)


def make_cont_figure(caps, rows, dc, tol, rich=None):
    """Validation: v_cont(ds) - v_best(coarser ds) per cap and mesh step (structure
    held?). Engineering: D-C vs mesh, base-start series (5e), best-of-all-starts with
    the tolerance, and the Richardson fit D-C* + C h^p when identified."""
    fig, (axv, axd) = plt.subplots(1, 2, figsize=(14, 4.6),
                                   gridspec_kw={"width_ratios": [2, 1]})
    for (ds_f, rc), (d, bc, stc, _, _) in sorted(rows.items(), reverse=True):
        vc = np.interp(d["s"], np.asarray(bc["s"]), np.asarray(bc["v"]))
        axv.plot(np.asarray(d["s"]) / 1e3, (np.asarray(d["v"]) - vc) * 3.6, lw=0.8,
                 ls="-" if ds_f == 4.0 else "--",
                 label=f"{rc:g} MJ: cont ds {ds_f:g} - best ds {CONT_FROM[ds_f]:g} ({stc})")
    axv.axhline(0.0, color="0.5", lw=0.8)
    axv.set_xlabel("arc length s [km]")
    axv.set_ylabel("dv [km/h]")
    axv.set_title("Continuation (validation): speed change per mesh step, "
                  "structure held")
    axv.grid(alpha=0.3)
    axv.legend(fontsize=7)
    rcA, rcB = caps[0], caps[1]
    xb, yb = [], []
    for ds in DS_LIST:
        a, b = _load(ds, rcA, "base"), _load(ds, rcB, "base")
        if _ok(a) and _ok(b):
            xb.append(ds)
            yb.append(b["lap"] - a["lap"])
    axd.plot(xb, yb, "o--", color="0.5", label="base starts (5e)")
    xs = sorted(dc, reverse=True)
    axd.errorbar(xs, [dc[x] for x in xs], yerr=tol, fmt="s-", color="tab:purple",
                 capsize=4, label=f"best of all starts (+-{tol*1e3:.0f} ms tol)")
    if rich is not None and rich["identified"]:
        hh = np.linspace(0.0, 10.0, 200)
        axd.plot(hh, rich["dc_star"] + rich["c"] * hh ** rich["p"], ":",
                 color="tab:red", lw=1.0,
                 label=f"Richardson p = {rich['p']:.2f}")
        axd.plot([0.0], [rich["dc_star"]], "r*", ms=10,
                 label=f"D-C* = {rich['dc_star']:.3f} s")
    axd.invert_xaxis()
    axd.set_xlabel("mesh spacing ds [m] (finer ->)")
    axd.set_ylabel(f"D-C: T({rcB:g} MJ) - T({rcA:g} MJ) [s]")
    axd.set_title("D-C vs mesh (engineering)")
    axd.grid(alpha=0.3)
    axd.legend(fontsize=7)
    fig.suptitle(f"D-C mesh convergence by continuation ({VERSION}, T2, Suzuka Q)")
    fig.tight_layout()
    f = HERE / "mesh_dc_continuation.png"
    fig.savefig(f, dpi=130)
    plt.close(fig)
    print(f"wrote {f.name} into scripts/")


def make_figures(R, caps, sigma):
    meas_f = OUT / "measured.npz"
    if not meas_f.exists():
        print("no measured.npz (run mode writes it) -- figures skipped")
        return
    M = dict(np.load(meas_f))
    from stresstest.physics.setup_stamp import check_stamp
    check_stamp(M, meas_f.name)
    span = M["span"]
    rc0 = caps[0]
    colors = {10.0: "tab:orange", 6.0: "tab:green", 4.0: "tab:red"}
    ok = [ds for ds in DS_LIST if _ok(R[(ds, rc0, "base")])]
    if not ok:
        print("no ok base solves -- figures skipped")
        return
    fin = min(ok)
    rf = R[(fin, rc0, "base")]
    L = float(M["L"])

    # Figure A (validation): v(s) per ds vs measured; residual vs finest mesh
    figA, (axv, axr) = plt.subplots(2, 1, figsize=(13, 7), sharex=True,
                                    gridspec_kw={"height_ratios": [3, 1]})
    if np.isfinite(span).all():
        for ax in (axv, axr):
            ax.axvspan(span[0] / 1e3, span[1] / 1e3, color="0.88")
    axv.plot(M["s"] / 1e3, M["v_meas"] * 3.6, color="0.45", lw=1.4, label="measured")
    for ds in ok:
        d = R[(ds, rc0, "base")]
        axv.plot(d["s"] / 1e3, d["v"] * 3.6, color=colors[ds], lw=1.0,
                 label=f"collocation ds={ds:g} m ({d['lap']:.3f} s)")
        if ds != fin:
            vf = np.interp(d["s"], rf["s"], rf["v"], period=L)
            axr.plot(d["s"] / 1e3, (d["v"] - vf) * 3.6, color=colors[ds], lw=0.9,
                     label=f"ds {ds:g} - ds {fin:g}")
    axv.set_ylabel("speed [km/h]")
    axv.set_title(f"Mesh convergence: optimal v(s) per mesh vs measured "
                  f"(R_cap={rc0:g} MJ, {VERSION} Suzuka Q)")
    axv.legend(loc="lower right", fontsize=8); axv.grid(True, alpha=0.3)
    axr.axhline(0, color="0.5", lw=0.8)
    axr.set_ylabel("dv [km/h]"); axr.set_xlabel("arc length s [km]")
    axr.legend(loc="upper right", fontsize=8); axr.grid(True, alpha=0.3)
    figA.tight_layout()
    outA = HERE / "mesh_convergence_validation.png"
    figA.savefig(outA, dpi=130)

    # Figure B (engineering): lap time per cap and D-C sensitivity vs ds
    figB, (axt, axd) = plt.subplots(1, 2, figsize=(13, 5))
    mk = {caps[0]: "o", caps[-1]: "s"}
    for rc in caps:
        xs, tb_, tp_ = [], [], []
        for ds in DS_LIST:
            b, p = R[(ds, rc, "base")], R[(ds, rc, "pert")]
            if _ok(b):
                xs.append(ds); tb_.append(b["lap"])
                tp_.append(p["lap"] if _ok(p) else np.nan)
        if not xs:
            continue
        axt.plot(xs, tb_, marker=mk.get(rc, "o"), lw=1.2, label=f"R={rc:g} MJ base")
        axt.plot(xs, tp_, marker="x", ls="none", color="k", ms=7,
                 label="perturbed start" if rc == caps[0] else None)
    axt.invert_xaxis()
    axt.set_xlabel("mesh spacing ds [m] (finer ->)"); axt.set_ylabel("lap time [s]")
    axt.set_title("Lap time vs mesh (x = perturbed-start solve: noise floor)")
    axt.grid(True, alpha=0.3); axt.legend(fontsize=8)
    if len(caps) >= 2:
        rcA, rcB = caps[0], caps[1]
        sdc = np.hypot(sigma.get(rcA, np.nan), sigma.get(rcB, np.nan))
        xs, dcs = [], []
        for ds in DS_LIST:
            a, b = R[(ds, rcA, "base")], R[(ds, rcB, "base")]
            if _ok(a) and _ok(b):
                xs.append(ds); dcs.append(b["lap"] - a["lap"])
        if xs:
            axd.errorbar(xs, dcs, yerr=(2 * sdc if np.isfinite(sdc) else None),
                         marker="o", capsize=4, lw=1.2, color="tab:purple")
        axd.invert_xaxis()
        axd.set_xlabel("mesh spacing ds [m] (finer ->)")
        axd.set_ylabel(f"dT  {rcA:g} -> {rcB:g} MJ recharge cap [s]")
        axd.set_title("D-C sensitivity vs mesh (bars = +-2 sigma noise)")
        axd.grid(True, alpha=0.3)
    figB.tight_layout()
    outB = HERE / "mesh_convergence_engineering.png"
    figB.savefig(outB, dpi=130)
    print(f"wrote {outA.name} and {outB.name} into scripts/")


def main():
    global OUT, VERSION
    from stresstest.rulebook.loader import load_rulebook
    from plot_gate1_qss import RULE_VERSION
    from collocate_gate1 import energy_rules
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("mode", choices=("run", "report", "strict", "fixeps"))
    ap.add_argument("--ds", type=float, nargs="+", default=list(DS_LIST),
                    help="mesh spacings to run (subset of DS_LIST)")
    ap.add_argument("--force", action="store_true", help="redo existing results")
    ap.add_argument("--eps", type=float, default=EPS_FIX,
                    help=f"fixeps mode: the fixed eps (registered: {tuple(FIX_LABEL)})")
    ap.add_argument("--tight", action="store_true",
                    help="strict mode: re-solve the FAILED strict laps with "
                         "envelope_run.ACCEPTABLE")
    ap.add_argument("--starts", nargs="+", choices=STARTS + ("cont",),
                    default=list(STARTS), help="starts to run (cont: D-C continuation)")
    a = ap.parse_args()
    rules = energy_rules(load_rulebook(RULE_VERSION))
    VERSION = rules["version"]
    OUT = results_dir(VERSION)
    caps = rules["recharge_caps"]
    print(f"[{VERSION}] results folder: {OUT}  caps {caps} MJ")
    if a.mode == "run":
        bad = [d for d in a.ds if d not in DS_LIST
               and not (d in CONT_FROM and set(a.starts) == {"cont"})]
        if bad:
            ap.error(f"--ds must be in {DS_LIST} (or a cont-only mesh in "
                     f"{tuple(CONT_FROM)} with --starts cont), got {bad}")
        bad = [d for d in a.ds if "cont" in a.starts and d not in CONT_FROM]
        if bad:
            ap.error(f"cont needs a continuation source; ds {bad} not in {CONT_FROM}")
        run(a.ds, caps, a.force, tuple(a.starts))
    elif a.mode == "strict":
        run_strict(caps, a.force, a.tight)
    elif a.mode == "fixeps":
        if not any(np.isclose(a.eps, e) for e in FIX_LABEL):
            ap.error(f"--eps must be one of the registered {tuple(FIX_LABEL)}")
        run_fixeps(caps, a.force, a.eps)
    else:
        report(caps)


if __name__ == "__main__":
    main()