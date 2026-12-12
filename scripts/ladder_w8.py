"""R26 -> R27 single-change ladder on W8: which R27 rule moves the
output A headline ratio R(W8), Suzuka Q, T2, ds 6.

Why. Output A's headline is R(W) = S_4(W) / S_8.5(W), the spread of near-optimal peak
speeds over a long-straight window at the 4 MJ vs the 8.5 MJ recharge cap, at one
common lap-time budget (R26 W8: 22.99 / 12.47 = 1.84).

Rule sets (rulebook file stems; R26 published W8 is NOT reused -- R26 is re-run under
this protocol so every row is solved the same way, and its 'ref' start doubles as a
reproduction check, L4):
  r26                              base
  r26_l_fuel, r26_l_deploy, r26_l_soc   the three single changes (REG)
  r27                              all changes; the primary (flat 300 kW, REG; 25b (i))
  r27_a5                           bracket: DOC-111 restores the R26 taper (ASSUMED)
  r27_a7                           bracket: literal C5.2.8 ii, 375 kW quali (DERIVED, A7)

Protocol
  window    W8 only (the credible headline window, v17), the committed window
            (hazard_windows_suzuka.build_windows) -- the SAME stretch of track for
            every rule set (windows are rule-free: geometry, grip, measured speed).
  reference per set and cap, K = 3 starts (base, pert, pert1) of mesh_convergence.
            solve_one at ds 6, each set's OWN three-pass warm start (setup is rebuilt
            under the set's rulebook) -- no set is warm-started from an R26 lap.
            Reference = the fastest successful lap of the starts used.
  escalate  pre-registered: if fewer than 3 starts succeed, or the best two differ by
            more than ESC_GAP_S = 5 ms, that (set, cap) runs pert2..pert6 too (K = 8,
            the noise_floor sample). Basis: the R26 K = 8 laps split into a tight group
            (6 within 5.9 ms at 8.5 MJ; 7 within 1.1 ms at 4 MJ) and <= 2 outliers 36-86
            ms slower; best-of-3 = best-of-8 to 0.0 ms at both caps.
  budget    dT = the R26 common value, 2 x min over caps of the R26 ds-6 noise-floor
            sigma (noise_floor.lap_sigma) = 24.9 ms, HELD for every set and cap: R is
            compared at one lap-time tolerance, so a change in R is a rule effect, not
            a change in solver noise (cf. decision 18a). Each set's own sd over its
            starts is printed as a check only (K = 3: a noisy estimate, not used).
  envelope  collocation envelope mode, max and min of the peak speed over W8, budget
            J*_reg + dT, eps = the reference's eps_final, termination
            collocation.ACCEPTABLE_TIGHT (the v15 policy). Two starts per side:
              'ref'  warm-started from the set's reference;
              SECOND_START = 'xs':
              warm started from the OTHER side's 'ref' lap (cross-side; legal, same budget,
              structurally different by ~one spread). Locked wording was 'ref2' (the
              second-fastest reference lap), kept as an option; amended because the
              escalation rule keeps the best two laps within 5 ms, so 'ref2' would
              usually repeat the first start. The report prints the best-vs-second
              reference |dv| over W8, so the reason is measured, not assumed.
            The value per side is the more extreme of the two (option-b logic,
            decision 10: any converged in-budget lap is a legal inner bound).
  output    per set: S_c = phi_max - phi_min per cap, R = S_4 / S_8.5, the reference
            W8 peak phi_ref, the reference lap time.

SECOND CIRCUIT. The same protocol runs on another circuit,
window and bracket world: --circuit monza --window 6 --world fast|slow. Run context
CIRCUIT / WORLD / WINDOW (module globals).Suzuka is a
bracketed circuit too: CIRCUIT "suzuka", WINDOW 8, WORLD fast | slow (q_d 0.4798 /
0.9347, live grip), with the Suzuka set list, rungs and attribution kept. Folders:
references data/mesh_conv/suzuka/<world>/, envelopes
data/envelope/ladder_suzuka_W08/<world>/; figures ladder_suzuka_w08_<world>_*. The
v19 Suzuka runs used CIRCUIT None (no world) and data/envelope/ladder_w8/ (archived
as ladder_w8_v19).
  sets      r26, r27 (decision 29a (i)); caps 8.5 / 4 MJ (29b (a), kept by decision
            40 (a)). v19: "8.5" was UNCAPPED at Monza (cap_check_circuit.py shadow 0 in
            both worlds). v20 (cap_check_circuit.py v20 record): the R26 8.5 MJ lap is
            uncapped in the fast world (harvest 6.56 MJ, shadow 0) and BINDING in the
            slow world (8.50 MJ, shadow 0.146 s/MJ) -- so the Monza ladder compares
            "uncapped vs 4 MJ" in the fast world and two capped laps in the slow world.
  worlds    v19: fast (q_d 0.3518, mu 1.657 x1.1) / slow (q_d 0.4163, mu x0.9), q_l^C
            3.895. v20: fast 0.3516 / slow 0.6311, q_l^C 3.905 (world/circuits.py
            bracket_world); mesh_convergence.setup(set, circuit, world)
  window    W6 = the main straight, Parabolica -> Rettifilo (5090 -> 882 m, wraps):
            credible (windows_circuit.py). Named by its index in the NOMINAL (mu x1.0)
            build and required to be the same apex pair in the world's build -- at mu
            x0.9 an extra boundary shifts later indices by one.
  dT        Suzuka's R26 24.9 ms, held (decision 27 extended to every circuit/world)
  folders   references data/mesh_conv/monza/<world>/<VER>-<FORM>/ (the cap-check 8.5
            'base' laps are reused); envelopes data/envelope/ladder_monza_W06/<world>/
  figures   ladder_monza_w06_<world>_{validation,engineering}.png
  report    without --world: both worlds, then MZ1-MZ4
PREDICTIONS, judged at RES_R / RES_S_KMH:
  MZ1[w]  R(r27) - R(r26) > RES_R (0.20), each world (the Suzuka W8 pattern, 1.83 ->
          2.34)
  MZ2[w]  S_4(r27) - S_4(r26) > RES_S_KMH (1.2 km/h), each world
  MZ3     dR has the same sign in fast and slow: the R26 -> R27 conclusion survives
          the Monza world brackets (two agreeing extremes = robustness evidence, not
          proof: the spread need not be monotonic in the world parameters)
  MZ4[w]  v19: every set's 8.5 MJ reference has shadow <= 0.001 s/MJ (uncapped in r27
          too). v20 (decision 40 (a), registered before the Step 5 run): per world,
          MZ4_V20 -- fast: r26 and r27 8.5 MJ references UNCAPPED (shadow <= 0.001
          s/MJ); slow: r26 and r27 BINDING (shadow > 0.001 s/MJ). Basis: the v20 cap
          check (R26 fast 0.000 / slow 0.146 s/MJ); R27 is faster than R26 and in v19
          already bound in the slow world (0.067 s/MJ).
Run (repo root), per world:
  .venv\\Scripts\\python scripts\\ladder_w8.py plan --circuit monza --window 6 --world fast
  .venv\\Scripts\\python -u scripts\\ladder_w8.py run --circuit monza --window 6 --world fast > data\\ladder_monza_fast_run.txt 2>&1
  (then the same with --world slow), and:
  .venv\\Scripts\\python scripts\\ladder_w8.py report --circuit monza --window 6 > data\\ladder_monza_report.txt 2>&1

MONZA W6 RUN RECORD. Cap tables to 120 m/s (decision 29h); R26 + R27 both on
that grid (G1 outcome). First attempt (100 m/s grid): every R27 reference failed
(Maximum_Iterations_Exceeded), kept in *_failed_grid100 folders.
Checks: L0-L3 PASS both worlds, L4 n/a. G2 PASS (R27 references 3/3 per cap converged,
both worlds). Prediction "R27 W6 peak > 360 km/h": PASS (reference peak fast 399.6,
slow 383.9 km/h).
            S_8.5   S_4    R     ref peak 8.5 MJ   lap 8.5 / 4 MJ [s]
  fast r26   1.5    3.8   2.52     344.6            74.203 / 74.620
  fast r27   9.8   27.3   2.77     399.6            72.685 / 73.803
  slow r26   1.8   15.1   8.40     342.0            79.020 / 80.022
  slow r27   9.4   28.9   3.07     383.9            77.757 / 79.195
MZ1 fast PASS (dR +0.26), slow PREDICTION MISSED (dR -5.34). MZ2 PASS both (S_4 +23.5 /
+13.9 km/h). MZ3 PREDICTION MISSED (dR changes sign across the worlds). MZ4 fast PASS,
slow PREDICTION MISSED (R27 slow 8.5 MJ reference harvests 8.50 MJ, shadow 0.067 s/MJ:
the faster R27 car recovers more braking energy; "8.5" is no longer uncapped there).
Reading. The ratio R does not survive the bracket worlds: R26's 8.5 MJ spread is tiny
(1.5-1.8 km/h) because R26's W6 top speed is pinned by its deploy cut-off (345 km/h),
so R swings with a near-zero denominator (v18 metric note: never quote R alone). The
SPREADS do survive: R27 widens S_4 to 27-29 km/h in both worlds (world-independent at
R27; registered, MZ2) and S_8.5 about 6x in both (observation). With Suzuka W8 (S_4
23.0 -> 34.7): R27 widens the 4 MJ near-optimal peak-speed spread on the headline
window at both circuits and both Monza extremes.
Regulator reading (T2 legal bound; primary R27 reading = flat 300 kW quali cap, no
DOC-111 taper; bracketed Monza car; gearing extrapolated above the measured top gear):
the R27 car reaches 384-402 km/h at the end of Monza's main straight (+42 to +55 km/h
over R26). Whether that is real depends entirely on the unpublished FIA-F1-DOC-111
curve (r27_a5 bracket: not yet run at Monza).

R27_A5 MONZA W6 RUN RECORD (decision 29i (a): r27_a5 on W6, both worlds, same
protocol, 120 m/s grid). PREDICTIONS registered 27 Nov 2026, before the run (Rule 13):
  A5M1[w]  the r27_a5 W6 reference peak (8.5 MJ) is <= 350 km/h. Basis: the taper
           restores R26's 345 km/h deploy cut-off; R27's +5 % fuel flow (C5.2.3, 3150
           vs 3000 MJ/h) may carry the car slightly past 345 on the ICE alone.
  A5M2[w]  S_4(r26) < S_4(a5) < S_4(r27): fast 3.8 < S_4 < 27.3, slow 15.1 < S_4 < 28.9
           km/h (Suzuka W8 precedent 23.0 < 32.4 < 34.7).
Run: data/ladder_monza_{fast,slow}_a5.txt, report data/ladder_monza_report_a5.txt
(--sets r26 r27 r27_a5). Checks: L0-L3 PASS both worlds, L4 n/a. Every 'xs' envelope
equals its 'ref' start (no gain on any side, both worlds).
  Escalation: fast fired at both caps (8.5 MJ best two 73.927 / 73.940 s, 13 ms; 4 MJ
  73.968 / 73.975 s, 7 ms) -> K = 8, 16 references + 8 envelopes. Fast 4 MJ: 3 of 8
  starts (pert1, pert2, pert5) ended ~0.7 s slower at eps 1.8, harvest 3.54 MJ, shadow
  0 -- a separate solution, not selected. Slow did not escalate: 6 references + 8
  envelopes; 4 MJ best two 79.243 / 79.248 s print 5 ms apart, judged <= ESC_GAP_S by
  the code (BORDERLINE, recorded; all three starts in one cluster, harvest 3.99 MJ,
  shadow 0.416-0.422 s/MJ). 8.5 MJ uncapped for a5 in both worlds (harvest 4.21 /
  5.78 MJ, shadow 0).
            S_8.5   S_4    R     ref peak 8.5 MJ   lap 8.5 / 4 MJ [s]
  fast a5    2.0    2.2   1.09     347.0            73.927 / 73.968
  slow a5    1.5    6.3   4.10     342.8            78.720 / 79.243
A5M1 PASS both worlds (fast 347.0, slow 342.8 km/h). A5M2 PREDICTION MISSED both
worlds, on the LOW side: S_4(a5) is below S_4(r26) (fast 2.2 < 3.8, slow 6.3 < 15.1;
-1.6 / -8.8 km/h, both beyond RES_S_KMH). The Suzuka precedent did not transfer.
Reading. The DOC-111 taper removes the R27 Monza top speed entirely: reference peak
r26 -> r27 -> a5 is 344.6 -> 399.6 -> 347.0 (fast) and 342.0 -> 383.9 -> 342.8 km/h
(slow), i.e. +2.4 / +0.8 km/h over R26. Lap time: the share of the R26 -> R27 gain
that a5 keeps is 18 % (fast) / 24 % (slow) at 8.5 MJ but 80 % / 94 % at 4 MJ -- at
8.5 MJ R27's Monza gain is top speed (removed by the taper), at 4 MJ it is energy
(fuel flow, SoC window, 375 kW: kept). INFERRED (not tested): the taper pins the
peak at the cut-off from above, and the stronger R27 ICE brings even low-energy laps
near it, so near-optimal laps have little peak speed left to trade -> S_4 narrows
below R26. R stays non-robust (1.09 / 4.10; S_8.5 ~2 km/h again).
Regulator reading (T2 legal bound, bracketed Monza car): the cross-circuit headline
"R27 widens S_4 at both circuits and both Monza extremes" holds under the primary R27
reading only. Under the a5 bracket it REVERSES at Monza (S_4 narrows below R26 in both
worlds), while Suzuka W8 widens under both readings (a5 32.4 > r26 23.0). The R27
Monza top speed (384-402 km/h flat cap; 343-347 km/h with an R26-shaped taper) and
the direction of the Monza S_4 change both depend on the unpublished FIA-F1-DOC-111
curve. Cosmetic, not fixed: the Monza report and the B2 axis label still say "over
W8"; the empty attribution panel is expected off Suzuka.

Attribution 
  Delta_i = X(rung_i) - X(r26),  Delta = X(r27) - X(r26),  I = Delta - sum_i Delta_i
  for X in {R, S_8.5, S_4, phi_ref(8.5), phi_ref(4)}.
  Resolution (DERIVED): the W8 multi-start (decision 20a) made a peak at most 0.57
  km/h more extreme -> each phi +-0.6 km/h, each spread +-1.2 km/h ->
  dR = R sqrt((1.2/22.99)^2 + (1.2/12.47)^2) = 0.20. A rule moves R only if
  |Delta_i| > RES_R; smaller is "below resolution".

Correctness (PASS / FAIL), registered before the run:
  L0 every set has the R26 recharge caps (C5.2.10 base and quali floor unchanged in
     every file) -> the 8.5 / 4 MJ comparison exists in every row
  L1 references: every (set, cap) has >= 3 successful nominal-eps ds-6 laps of the
     current force model among the starts used, and the escalation rule was applied
     wherever it triggers (all K = 8 starts present)
  L2 budget: every envelope file's delta_t equals the R26 common dT to 1e-9 s, its
     budget equals its reference's j_reg + dT to 1e-9 s, and its eps equals the
     reference's eps_final
  L3 every envelope solve converged (ok / acc), within budget (J_reg <= budget + 1e-5
     s), on the W8 nodes, at least as extreme as its set's reference W8 peak to
     within the LSE bias (0.1 m/s). A row is complete once every envelope file exists
     and each side has >= 1 such solve (a failed start is recorded, not retried, and
     fails L3; the value comes from the start that passed)
  L4 R26 reproduction: where the R26 'ref' start uses the same reference lap as the
     published W8 file (8.5 MJ x2, 4 MJ d2), phi reproduces it to <= 0.05 km/h
     (IPOPT is deterministic on one machine); otherwise n/a (printed)

A-priori 
  P1 fuel: phi_ref(W8) rises at both caps, and |Delta_fuel R| <= 0.20
     (~5 % more ICE power at the C5.2.3 cap acts on both caps alike)
  P2 deploy: Delta_deploy R < -0.20 (R falls). At 8.5 MJ the R26 long-straight peaks
     sit at the C5.2.8 taper ceiling (envelope_mesh_bias M2); R27's flat 300 kW
     removes it, so the 8.5 MJ max side rises and S_8.5 grows
  P3 SoC window 4 -> 4.5 MJ: |Delta_soc R| <= 0.20 (no strong prior)
  P4 interaction: |I_R| <= 0.25 |Delta R| (deploy should dominate); if |Delta R| <=
     RES_R, judged as |I_R| <= RES_R
  P5 a5 (taper back): R(a5) between R(r26) and R(r27), inclusive
  P6 a7 (375 kW): R(a7) <= R(r27)
  Likeliest miss: P3.

RUN 1 RECORD (three rungs, SECOND_START 'xs'; 92 + 15 escalation
solves, all Solved_To_Acceptable_Level, budget slack <= 1e-6 s):
  L0-L3 PASS; L4 PASS at 8.5 MJ (both sides reproduce the published x2 phi); 4 MJ
  n/a (published ref pert6, protocol ref base; 0.0 ms apart).
  Escalation fired 3x: fuel 8.5 (6 ms), SoC 8.5 (13 ms; pert6 92.799 s beat the K = 3
  best), SoC 4 (24 ms). Outlier starts 135-248 ms slow; references all in the tight
  group.
          S_8.5   S_4    R     lap_8.5  lap_4  (km/h, s)
  r26     12.5   23.0  1.83   92.992  94.865   (restated v16 headline 1.84)
  r27     14.8   34.7  2.34   92.528  94.131
  deploy  15.2   24.3  1.60   93.253  95.001
  fuel    12.3   28.4  2.31   92.463  94.236
  soc     11.1   28.8  2.61   92.799  94.576
  a5       9.1   32.4  3.54   92.589  94.130
  a7      20.9   37.2  1.78   92.020  93.910
  Attribution of R (3 rungs): Delta +0.51 = fuel +0.47, deploy -0.24, soc +0.78,
  I -0.50. P1 MISSED (phi_ref at 4 MJ did not rise; Delta_fuel R +0.47); P2 PASS
  (-0.24, just past resolution); P3 MISSED (+0.78); P4 MISSED (|I| ~ |Delta|);
  P5 MISSED (a5 3.54, outside both: the restored taper compresses S_8.5 to 9.1, and
  R divides by it); P6 PASS.
  Second start: best-vs-second reference |dv| over W8 0.01-1.5 km/h ('ref2' would
  mostly have repeated the first start); every 'xs' gain < 0.6 km/h (max 0.57, r26
  4 MJ min -- recovering the v16 multi-start 278.56).
  At 4 MJ the min side barely moves across sets (278.6-280.4 km/h): every change in
  S_4 is on the max side. The R ratio is denominator-sensitive (a5): report S_8.5 and
  S_4 beside R, never R alone.
  DESIGN ERROR (Debug #48): C5.2.7 was listed inert. The solver bounds |P_k| by
  C5.2.7 on both signs, and under R26 the quali deploy plateau IS C5.2.7. Measured
  (ladder_w8_harvest.py): harvest at the bound 228-360 m at 8.5 MJ in every set;
  deploy at the bound 744-1254 m in the R26-structure sets. So "I" above holds a
  single-rule effect. At 4 MJ no rung and no R27-structure set touches the harvest
  bound, so C5.2.7 harvest does NOT explain the 4 MJ reference peak jump (290.5 ->
  303.4 km/h, all in I): that stays unexplained here (ladder_w8_traces.py looks).

DECISION 28 (c): add rung r26_l_ers (C5.2.7 alone), and stop after it -- no pairwise
rungs without a new decision. P1-P6 stay judged on the three-rung attribution
(attrib3); the four-rung attribution (attrib) is judged by, registered 23 Nov 2026
before the rung runs:
  Q1 the C5.2.7 rung moves S_4 beyond resolution: |Delta_ers S_4| > 1.2 km/h. (Revised
     before any run from "below resolution at 4 MJ": the rung also lifts R26 deploy
     350 -> 375 kW below 285 kph, used 744-804 m of the 4 MJ R26-structure laps.)
  Q2 at 8.5 MJ it is beyond resolution: |Delta_ers S_8.5| > 1.2 km/h or
     |Delta_ers phi_ref(8.5)| > 0.6 km/h
  Q3 with four rungs the interaction shrinks: |I_R(4)| < |I_R(3)| = 0.50

RUN 2 RECORD (+ r26_l_ers: 6 references + 8 envelopes, no escalation,
all Solved_To_Acceptable_Level; every other set skipped as complete):
  L0-L4 as run 1 (PASS; L4 4 MJ n/a). r26_l_ers: S_8.5 13.0, S_4 26.2, R 2.01, laps
  92.854 / 94.802 s (one 8.5 MJ outlier start +152 ms; best two within 5 ms -> K = 3).
  Attribution of R (4 rungs): Delta +0.51 = fuel +0.47, deploy -0.24, soc +0.78,
  ers +0.18, I -0.68.
  Q1 PASS (Delta_ers S_4 +3.2 km/h: the rung lifts R26 deploy to 375 kW below 285
  kph). Q2 MISSED (at 8.5 MJ Delta_ers S_8.5 +0.50, phi_ref -0.12: harvest at the
  bound on 228-360 m moves nothing beyond resolution). Q3 MISSED (|I_R| 0.50 -> 0.68:
  C5.2.7 was not the missing piece; the interaction is genuine).
  The 4 MJ reference W8 peak: 290.4-290.5 km/h in r26 and ALL FOUR rungs, 303.4 in
  r27 -> +12.97 km/h interaction, measured by ladder_w8_traces.py (T1-T3 PASS):
  r27 deploys 1.94 MJ inside W8 vs <= 1.78 for r26 and every rung, at its cap over
  360 m vs <= 264, entry speed identical (73.0 km/h), entering with 4.11 MJ stored.
  The SoC rung enters W8 with as much energy (4.14 MJ) but stops deploying at the
  same point as r26 and leaves W8 holding 2.88 MJ (r26 2.57); the deploy rung has the
  flat 300 kW curve but enters with 3.80 MJ. INFERRED (not tested): the jump needs
  both -- the flat R27 deploy cap keeps high-speed deploy at full value above 290
  kph (R26's C5.2.8 i curve tapers from 290 kph, where every R26-curve peak sits),
  and the 4.5 MJ window supplies the energy to spend it on W8. A deploy + SoC pair
  rung would test it (not run: decision 28c stop rule).

VERDICT (Group 24, T2 legal bound, Suzuka Q, W8 only, R26 -> R27, rule tags as
above): R27 widens the 4 MJ near-optimal peak-speed spread on W8 from 23.0 to 34.7
km/h (+51 %) and the 8.5 MJ spread from 12.5 to 14.8 (+18 %); R 1.83 -> 2.34. The
change is NOT the sum of single-rule effects (|I_R| 0.68 > |Delta R| 0.51). Fuel flow
and the SoC window each widen S_4 by ~5.5-5.9 km/h alone; the deploy cap alone
narrows R. Judging the R27 package one rule at a time misjudges it. Every change in
S_4 is on the max side (min side 278.6-280.6 km/h in all eight sets). Limits: one
window, one circuit, T2 only; corner speeds -52 km/h median (v17) -- W8 starts at the
hairpin exit, the one corner the model matches; R ratio is denominator-sensitive
(a5 3.54): quote S_8.5 and S_4 with it.
(Everything above from "A-priori" down -- P1-P6, Q1-Q3, the run records and the
verdict -- is v19, solved under the withdrawn A2 reading; kept as written.)

v20 SUZUKA W8 REGISTRATION (decisions 41-45), registered before the run. Worlds fast
(q_d 0.4798) / slow (q_d 0.9347), live grip, Suzuka cap grid 112.1429 m/s, dT the
declared 24.9 ms. Every v20 Suzuka result carries the world tag.
  41 (b)  v20 gets its own predictions (V1-V14) and checks (B-*), judged per world.
          P1-P6 / Q1-Q3 rest on the A2 curve (knee 290 kph, cut-off 345); the report
          prints them as "v19-registered, for comparison only, NOT a v20 verdict".
  42 (c)  slow world: K = 8 for every set and cap, reference = best of 8 (the 5 ms
          gate is then redundant, printed so). Basis: the R26 slow noise floor --
          at 4 MJ base / pert / pert1 97.347 / 97.347 / 97.349 s sit in one basin
          27 ms above pert6 (97.320 s), which the 5 ms gate cannot see; at 8.5 MJ the
          gate fired only because pert landed 78 ms away. Fast world unchanged (one
          optimum, best-of-8 range <= 3 ms).
Quali deploy caps (kW, v in kph; rulebook files):
  r26            min(350, 7100 - 20v): 350 to 337.5, 0 at 355
  r26_l_deploy, r27   flat 300 (crosses r26 at 7100 - 20v = 300: v = 340)
  r26_l_ers      min(375, 7100 - 20v): 375 to 336.25, = r26 from 337.5
  r27_a5         300 to 300, 1800 - 5v to 340, 6900 - 20v, 0 at 345 (<= r27 everywhere)
  r27_a7         flat 375 (>= r27 everywhere)
R26 W8 reference peaks (noise-floor laps): fast 337.7 / 312.9, slow 290.4 / 283.7
km/h (8.5 / 4 MJ). G0 QSS lap peaks: grid_preflight.py.
Nested pairs (NEST_PAIRS, sup / sub: every lap legal under sub is legal under sup,
so sup cannot be slower):
  dep   r26 / r26_l_deploy  slow only: both QSS laps stay below 340 (317.2 / 309.9),
                            where 300 <= the r26 curve; fast laps pass 340 (no nesting)
  ers   r26_l_ers / r26     deploy and harvest bound (C5.2.7, both signs) raised, any speed
  fuel  r26_l_fuel / r26    C5.2.3 +5 %; C5.2.4 0.284N + 168 >= 0.27N + 165 at every rpm
                            (both meet their cap at 10500); C5.2.5 identical; P_ice,max
                            only loosens the traction and partial-load harvest bounds
  soc   r26_l_soc / r26     box 0 <= E <= window, E(0) full, E(L) free: an R26 lap
                            shifted up 0.5 MJ is legal -> +0.5 MJ usable energy
  a7    r27_a7 / r27        375 >= 300 at every speed
  a5    r27 / r27_a5        a5 <= 300 at every speed
Checks (PASS / FAIL; a FAIL is a solver-basin finding, not physics), both caps:
  B-<pair>[w]  lap(sup) - lap(sub) <= +5 ms (NEST_GAP_S), in each world the pair nests
  B-qss[w]     every set's reference max v <= its G0 QSS peak + 0.6 km/h (QSS deploys
               at the cap with no energy limit: an upper bound)
Predictions (PASS / PREDICTION MISSED), both caps unless stated; lap margins 5 ms,
phi resolution 0.6 km/h, S resolution 1.2 km/h:
  V1[slow]  lap(r26_l_deploy) - lap(r26) > +5 ms (margin is noise only, no magnitude)
  V2[w]     phi_ref(r26_l_deploy) < phi_ref(r26) - 0.6: 50 kW less below 340 kph and
            every R26 W8 peak sits below 340. Likeliest miss: fast 8.5 MJ (peak 337.7,
            the binding cap may move energy onto W8)
  V3[w]     lap(r26) - lap(r26_l_ers) > +5 ms. Zero if the R26 lap never touches the
            350 kW bound: the report prints the metres at the C5.2.7 bound (deploy /
            harvest) per reference, so a miss can be read
  V4[w]     phi_ref(r26_l_ers) > phi_ref(r26) + 0.6 (+25 kW on every W8 run-up).
            Likeliest miss: 4 MJ (energy, not power, binds)
  V5[w]     lap(r26) - lap(r26_l_fuel) > +5 ms
  V6[w]     phi_ref(r26_l_fuel) > phi_ref(r26) + 0.6. Likeliest miss: 4 MJ (the v19
            equivalent missed there). Disclosed: +5 % fuel -> +5 % power only at fixed
            eta_th (ASSUMED)
  V7[w]     lap(r26) - lap(r26_l_soc) > +5 ms (order 0.1 s expected; not a threshold)
  V8[w]     phi_ref(r26_l_soc) > phi_ref(r26) + 0.6. Likeliest miss: fast 8.5 MJ
            (peak on the 337.5 knee; above it deploy falls 20 kW per kph). Disclosed:
            "+0.5 MJ free" rests on E(0) full / E(L) free (T2 quali reading)
  V9[w]     S_4(r27) - S_4(r26) > +1.2 km/h (decision 43 (i): re-tests the v19
            hypothesis). Likeliest miss: slow (the deploy rung costs 50 kW at every W8
            speed; the prior on the direction is two-sided)
  V10[w]    lap(r27) - lap(r27_a7) > +5 ms AND phi_ref(r27_a7) > phi_ref(r27) + 0.6
  V11[w]    lap(r27_a5) - lap(r27) > +5 ms (both worlds' laps pass 300 kph: QSS a5
            341.3 / 308.4, r27 368.4 / 312.7)
  V12[fast] phi_ref(r27_a5) < phi_ref(r27) - 0.6 (R26 fast W8 peaks sit above 300,
            where a5 gives 115-300 kW)
  V13[slow] |S_4(r27_a5) - S_4(r27)| <= 1.2 AND |phi_ref_4(a5) - phi_ref_4(r27)| <=
            0.6 km/h (decision 44 (i): identical caps below 300 kph). Likeliest miss:
            r27's 4 MJ max-side W8 peak passes 300 kph (printed beside the verdict)
  V14[fast] the reference max v of r26_l_deploy, r27, r27_a7 > 355 km/h (decision 45
            (i): R26's own C5.2.8 ii cut-off, REG). QSS allows 365.2 / 368.4 / 380.5.
            Likeliest miss: 4 MJ
No prior, printed only: every rung's spreads; S_8.5 and R in both worlds (slow world
also flagged REFERENCE-SENSITIVE, decision 35); fast-world lap of r26_l_deploy; r27
lap and peaks; every top speed outside V14.
Run (per world; one run per world at a time):
  .venv\\Scripts\\python scripts\\ladder_w8.py plan --world fast
  .venv\\Scripts\\python -u scripts\\ladder_w8.py run --world fast > data\\ladder_suzuka_fast_run.txt 2>&1
  (then --world slow), and:
  .venv\\Scripts\\python scripts\\ladder_w8.py report > data\\ladder_suzuka_report.txt 2>&1

v20 SUZUKA RUN 1 RECORD (both worlds; every solve converged, no grid breach). L0-L3
PASS in both worlds.
  fast  checks B-ers, B-fuel, B-soc, B-a7, B-a5, B-qss PASS (largest v_max - QSS
        -0.43 km/h). One basin per set; second envelope start gains <= 0.3 km/h.
        PASS: V3, V5, V6, V7, V8, V11.
        PREDICTION MISSED (recorded): V2 (8.5 -0.9, 4 MJ +0.7 km/h: wrong way at 4),
        V4 (+0.000 / -0.006 km/h: the W8 peak does not move), V9 (S_4 24.23 -> 25.43,
        +1.198 against 1.2: below resolution), V10 (a7 W8 peaks -1.0 / -1.9 km/h with
        laps 614 / 286 ms faster), V12 (8.5 -10.0, 4 MJ +1.0 km/h), V14 (8.5 MJ:
        r26_l_deploy 353.4; 4 MJ: all 329-336 km/h).
        R26 -> R27: lap -214 / -587 ms, phi_ref +5.8 / +8.2 km/h, S_8.5 -2.5, S_4 +1.2
        km/h, R 1.23 -> 1.48. Lap attribution: fuel -458 / -545, deploy +386 / +183,
        soc -154 / -260, ers -173 / -72 ms. r27_a5 8.5 MJ: harvest 7.61 MJ, shadow 0
        (the taper removes the energy demand; the cap no longer binds).
  slow  checks B-dep, B-ers, B-fuel, B-soc, B-a7, B-qss PASS; B-a5 FAIL: lap(r27_a5)
        - lap(r27) = -38.7 ms at 8.5 MJ (a5 pert1 94.786 s, r27 best of 8 pert1 94.825
        s). Every a5 lap is legal under r27, so r27's 8 starts missed a basin >= 38.7
        ms better (more than dT): a solver-basin finding. 4 MJ: tie (96.447 s).
        PASS: V1, V3, V5, V7, V13 (S_4 +0.1 km/h, phi_ref 0.00; r27 4 MJ max side
        295.2 km/h, below the a5 knee).
        PREDICTION MISSED (recorded): V2 (8.5 +5.6 wrong way, 4 MJ -2.1), V4 (0.0 /
        -0.5), V6 (+0.1 / +1.2), V8 (+0.1 / +3.3), V9 (S_4 23.71 -> 21.82, -1.9 km/h:
        the stated likeliest miss), V10 (+1.5 / +0.2), V11 (8.5 -38.7 ms = the B-a5
        failure; 4 MJ 0.0 ms).
  Lessons (bases, recorded; nothing re-judged):
  - The W8 peak is set by energy allocation, not by power on the run-up: power rungs
    (ers, a7, deploy) leave it flat or move it the wrong way; the energy rungs (fuel,
    soc) raise it in the fast world. A cap that blocks deploy elsewhere (a5 at 4 MJ,
    the deploy rung at 4 MJ) frees energy for W8.
  - V11's basis used QSS peaks, which ignore the energy limit: at slow 4 MJ every set
    tops out at 290.4 km/h (identical across sets: probably a grip-limited corner,
    not verified), so the lap never reaches the a5 knee and a5 = r27.
  - Slow 8.5 MJ phi_ref depends on the basin (best vs second-best reference W8 traces
    differ by 4.4-14.1 km/h); the decision-35 flag should have covered phi_ref at
    8.5 MJ as well as S_8.5 and R. Slow 8.5 MJ references are certified only where a
    nested pair exists.
DECISION 46 (b), registered before the run: one extra start for r27 slow 8.5 MJ,
'wref', warm-started from r27_a5 pert1 (legal under r27), one stage at the nominal
eps (mesh_convergence.solve_one warm_src path); ladder_w8_wref.py. Prediction W46:
lap(r27 wref) <= lap(r27_a5 pert1) + 1 ms (solver tolerance). Stop rule: one start,
accepted as it comes. If wref becomes r27's best start, r27's four 8.5 MJ envelope
files move to <env dir>/run1/ (kept) and the ladder re-runs them on the new
reference; run 1 verdicts stay as recorded above, and the affected verdicts (B-a5,
V10[slow], V11[slow], the r27 slow 8.5 MJ rows) are re-judged as run 2 beside them.

v20 SUZUKA RUN 2 RECORD (decision 46 (b); slow world, r27 8.5 MJ only; fast unchanged).
  wref: 94.779 s, Solved_To_Acceptable_Level, 273 iters. W46 PASS (<= 94.786 + 1 ms).
  r27 slow 8.5 MJ reference pert1 94.825 -> wref 94.779 s: all 8 K = 8 starts sat
  46-62 ms above a basin the a5 warm start reached (about twice dT). The 4 run-1
  envelope files are kept in <env dir>/run1/; the 4 re-solved on wref all converged.
  L0-L3 PASS. B-a5[slow] PASS (8.5 MJ +6.8 ms, 4 MJ 0.0 ms).
  Re-judged: V10[slow] still PREDICTION MISSED (phi +2.5 at 8.5 now passes; 4 MJ
  +0.2 km/h below resolution); V11[slow] still PREDICTION MISSED (8.5 MJ +6.8 ms
  passes; 4 MJ 0.0 ms). Every other verdict as run 1.
  r27 slow 8.5 MJ, run 1 -> run 2 (printed, not judged): phi_ref 301.0 -> 300.0,
  S_8.5 14.6 -> 16.0 km/h, R 1.50 -> 1.36 (R26 -> R27 dR 0.43 -> 0.29), lap
  attribution total -464 -> -509 ms. The min-side second envelope start still gains
  1.5 km/h (> 0.6): slow 8.5 MJ envelopes are not converged at resolution, as for
  every set in this world.
  Standing caveat: slow 8.5 MJ references are certified only where a nested pair
  exists; r27 shows that 8 starts can sit about twice dT above the basin.

v20 MONZA W6 REGISTRATION (decisions 47-50, registered before the run). Car and world as
v20 Steps 1-4: R26 quali on C5.2.8 ii, m 772 kg, Monza q_d 0.3516 / 0.6311, q_l^C 3.905,
mu x1.1 / x0.9, cap grid 120 m/s; dT 24.9 ms declared; caps 8.5 / 4 MJ (decision 40 (a)).
  Form (decision 47 (b)): new MV-keys per world, from v20 bases. MZ1-MZ3 and A5M1 / A5M2
  rest on the v19 car (A2: R26 cut off at 345 km/h) and are printed "for comparison
  only, NOT a v20 verdict" (monza_comparison). MZ4 keeps its v20 form (decision 40 (a))
  and is judged.
  Sets: r26, r27, r27_a5 (MV_SETS, the default off Suzuka).
  Quali deploy caps (kW, v in kph; rulebook files):
    r26      min(350, 7100 - 20v): 350 to 337.5, 0 at 355
    r27      flat 300
    r27_a5   300 to 300, 1800 - 5v to 340, 6900 - 20v, 0 at 345
    a5 <= r27 and a5 <= r26 at every speed (at 340 kph: r26 300, a5 100 kW).
  K (decision 48 (b)): slow world K = 8 for every set and cap, reference = best of 8
  (FORCE_K8). The v20 cap check found two R26 8.5 MJ basins 85 ms apart (base 82.379,
  pert / pert1 82.294 s) that the 5 ms gate cannot see (the best two agree); at Suzuka
  slow the best of 3 missed by 27 ms and r27's best of 8 by 46-62 ms. Fast world K = 3
  + gate (one optimum in the cap check; the gate fired for a5 in v19).
  Nested pair (decision 49 (b)): only a5 nests at Monza (sup r27, sub r27_a5: same set
  but for the quali deploy cap, a5 <= 300 kW). r26 / r27 and r26 / a5 do not nest (R27
  loosens fuel flow, the ERS-K bound and the SoC window). The check cannot see an a5
  basin failure (disclosed). Pre-registered repair for each (world, cap) where B-a5
  FAILs: one r27 'wref' start warm from r27_a5's best start in that cell, one stage at
  the nominal eps (ladder_w8_wref.py --circuit monza --world <w> --cap <c>; the script
  refuses a cell whose check did not fail). Prediction W49: lap(r27 wref) <=
  lap(r27_a5 best) + 1 ms. Stop rule: one start, accepted as it comes. If wref becomes
  r27's best, that cell's r27 envelopes move to <env dir>/run1/ (kept) and are re-solved;
  the affected verdicts are re-judged as run 2 beside run 1.
  Bases (decision 50): v20 G0 QSS peaks (grid_preflight.py), fast / slow: r26 353.5 /
  342.3, r27 406.6 / 349.8, r27_a5 347.4 / 327.8 km/h (upper bounds: no energy limit;
  never a threshold); the v20 cap check (R26 8.5 MJ uncapped fast, binding slow); v19
  Monza runs for directions only. Peak predictions reason from energy allocation, except
  where the cap is slack (fast r26 / r27 8.5 MJ by MZ4_V20; a5 8.5 MJ, uncapped in both
  v19 worlds), where power against drag sets the peak.
Checks (PASS / FAIL): L0-L3 as Suzuka (L4 n/a), both caps:
  B-a5[w]   lap(r27) - lap(r27_a5) <= +5 ms (NEST_GAP_S)
  B-qss[w]  every reference max v <= its set's G0 QSS peak + 0.6 km/h
Predictions (PASS / PREDICTION MISSED); margins 5 ms, phi 0.6 km/h, S 1.2 km/h:
  MV1[w]    lap(r26) - lap(r27) > +5 ms, both caps. R27 loosens fuel flow, the ERS-K
            bound, the SoC window and the deploy cut-off; R26's one advantage (350 vs
            300 kW) is below 340 kph, and Monza's long straights sit above it. Low
            information, kept as the headline lap direction. Likeliest miss: slow 8.5 MJ
  MV2[w]    phi_ref(r27) > phi_ref(r26) + 0.6: fast both caps, slow 4 MJ only
            (decision 50 amendment, below). Fast 8.5 MJ: slack cap, R26 cut off at 355,
            R27 none. Elsewhere: R27 has more energy for W6 (SoC +0.5 MJ, fuel +5 %);
            Suzuka fast +5.8 / +8.2 km/h. Likeliest miss: slow 4 MJ (both laps
            energy-starved; the allocation decides)
  MV3[fast] phi_ref(r27_a5) < phi_ref(r26) - 0.6, 8.5 MJ (slow printed only, decision 50
            amendment). a5's cap <= r26's at every speed; above 300 kph the gap far
            exceeds a5's +5 % fuel (about +19 kW ICE at eta_th 0.45, ASSUMED); a5
            uncapped at 8.5 MJ in v19, so power decides. Likeliest miss: none stated
            beyond a basin failure (QSS a5 347.4 vs r26 353.5)
  MV4[w]    S_4(r27) - S_4(r26) > +1.2 km/h. Fast: R26's max side is held below its 355
            cut-off, R27's is not (v19 +23.5 / +13.9). Likeliest miss: slow (QSS 342 /
            350 never reach the cut-off; Suzuka slow V9 missed, -1.9)
  MV5[w]    S_4(r27_a5) < S_4(r26) - 1.2 km/h. a5 pins the peak at its 345 cut-off, so
            near-optimal laps have little peak speed to trade; v20 R26 has room to 355;
            v19 a5 was already below r26 in both worlds. Likeliest miss: slow
  MV6[w]    lap(r26) - lap(r27_a5) > +5 ms at 4 MJ only. Energy binds there and a5
            keeps R27's energy gains (v19: a5 kept 80-94 % of the R27 lap gain at 4 MJ,
            18-24 % at 8.5). 8.5 MJ: two-sided, printed only. Likeliest miss: fast (v20
            R26 is stronger on the straights than v19's)
  MV7[w]    lap(r27_a5) - lap(r27) > +5 ms, both caps (a size on the B-a5 sign). Monza
            laps run above 300 kph, where a5 loses deploy (v19 4 MJ gaps 165 / 48 ms).
            Likeliest miss: slow 4 MJ (Suzuka slow V11 4 MJ was 0.0 ms)
  MV8[fast] r27 reference max v > 355 km/h (MV8_KMH, R26's C5.2.8 ii cut-off, REG),
            8.5 MJ. Slack cap, flat 300 kW; v19 399.6, v20 QSS 406.6. Slow not
            registered (QSS 349.8 < 355). 4 MJ printed only
  MZ4[w]    as decision 40 (a): fast r26 and r27 8.5 MJ uncapped, slow both binding
No prior, printed only: S_8.5 and R in both worlds (slow flagged REFERENCE-SENSITIVE);
the slow-world 8.5 MJ reference peaks (MV2 and MV3 values printed beside the verdicts);
MV6 at 8.5 MJ; every top speed outside MV8; MZ1-MZ3, A5M1, A5M2 for comparison.
DECISION 50 AMENDMENT (registered before the run, after the commit of the draft): the
draft judged the slow-world 8.5 MJ reference W6 peak through MV2[slow] and MV3[slow]
while also listing it as printed only. Resolved toward printed only: the slow 8.5 MJ R26
lap is binding with two basins 85 ms apart (cap check), and at Suzuka the slow 8.5 MJ
peaks moved 4.4-14.1 km/h between basins. MV2[slow] is judged at 4 MJ only; MV3 is
fast-only. No other key changes.
Run (repo root; one run per world at a time; plan first, the slow plan lists K = 8):
  .venv\\Scripts\\python scripts\\ladder_w8.py plan --circuit monza --window 6 --world fast
  .venv\\Scripts\\python -u scripts\\ladder_w8.py run --circuit monza --window 6 --world fast > data\\ladder_monza_fast_run_v20.txt 2>&1
  (then the same with --world slow, log ladder_monza_slow_run_v20.txt), and:
  .venv\\Scripts\\python scripts\\ladder_w8.py report --circuit monza --window 6 > data\\ladder_monza_report_v20.txt 2>&1

v20 MONZA W6 RUN 1 RECORD (both worlds; logs data\\ladder_monza_fast_run_v20.txt,
data\\ladder_monza_slow_run_v20.txt; report data\\ladder_monza_report_v20.txt).
  Solves: every reference and envelope solve converged (Solve_Succeeded or
  Solved_To_Acceptable_Level); no grid breach. One fast r27_a5 4 MJ start ('pert')
  stopped at eps 1.8 (lap 74.694 s, harvest 3.54 MJ, shadow 0): not a nominal-eps lap,
  excluded by L1, so the gate escalated that cell to K = 8 (the same a5 4 MJ failure as
  the v19 record above). Slow world K = 8 throughout (decision 48 (b)).
  Checks: L0-L3 PASS both worlds. B-a5 PASS both: lap(a5) - lap(r27) fast +1249.5 /
  +165.1 ms, slow +288.0 / -4.1 ms (8.5 / 4 MJ). B-qss PASS (largest v_max - QSS -0.35
  km/h fast r26 8.5 MJ, -0.45 slow r27_a5 8.5 MJ). The W49 repair was not triggered.
  Predictions: fast MV1-MV8 all PASS. Slow MV1, MV2, MV4, MV5, MV6 PASS; MV7[slow]
  PREDICTION MISSED (4 MJ: a5 - r27 = -4.1 ms; the registered likeliest miss). MZ4 PASS
  both worlds (fast r26 / r27 8.5 MJ shadow 0; slow 0.146 / 0.118 s/MJ).
  References (lap s, start, whole-lap v_max km/h), 8.5 | 4 MJ:
    fast r26     73.800 pert  353.1 | 74.604 pert1 352.5
         r27     72.711 pert1 399.5 | 73.835 pert1 373.6
         r27_a5  73.961 pert  347.0 | 74.000 base  347.0
    slow r26     82.294 pert  341.1 | 84.261 pert5 312.0
         r27     81.446 pert1 346.8 | 83.162 pert1 323.1
         r27_a5  81.734 pert2 327.3 | 83.158 base  320.7
  W6 peak (ref) and spread S, 8.5 | 4 MJ [km/h]:
    fast r26 353.1 S 1.7 | 352.5 S 8.4;  r27 399.5 S 9.8 | 373.6 S 28.1;
         r27_a5 347.0 S 2.0 | 347.0 S 2.2
    slow r26 341.1 S 8.6 | 312.0 S 22.2; r27 346.8 S 8.0 | 323.1 S 28.5;
         r27_a5 327.3 S 2.4 | 320.7 S 20.4
  Judged values: MV1 lap(r26) - lap(r27) fast +1088.4 / +769.1, slow +848.4 / +1099.4
  ms. MV2 phi(r27) - phi(r26) fast +46.4 / +21.1, slow 4 MJ +11.1 km/h (8.5 MJ +5.6,
  printed). MV3[fast] -6.2 km/h (slow -13.8, printed). MV4 S_4 r26 -> r27 fast +19.7,
  slow +6.4. MV5 S_4 a5 - r26 fast -6.2, slow -1.8. MV6 at 4 MJ fast +603.9, slow
  +1103.5 ms (8.5 MJ -161.2 / +560.3, printed). MV8 r27 v_max 399.5 km/h (4 MJ 373.6).
  v19 keys on v20 data (comparison only, NOT a v20 verdict): MZ1[slow], MZ2[fast],
  MZ2[slow], A5M1[fast], A5M1[slow] held; MZ1[fast], MZ3, A5M2[fast], A5M2[slow] did
  not hold (a5 is now below r26 at every speed, so A5M2's ordering has no basis).
  Reading (fast world, one basin per set): R27 lifts the W6 peak by 46 km/h at 8.5 MJ
  (R26 sits 2 km/h under its 355 cut-off; R27 runs to 400 on a flat 300 kW) and widens
  the 4 MJ near-optimal spread 3.3x (8.4 -> 28.1 km/h). The a5 taper restores an R26-like
  peak (347) and spread (2.2) at +1.25 s / +165 ms against r27.
  Basin structure in the slow world (why K = 8): r26 4 MJ -- one start of 8 (pert5,
  84.261 s) found a basin 41-59 ms below the other seven (K = 3 would have kept 84.302,
  41 ms off, beyond dT); r27_a5 8.5 MJ -- pert2 81.734 s, the other seven 81.742 (8 ms);
  r26 8.5 MJ -- seven of eight at 82.294, base 82.379 (the cap-check basin); r27_a5 4 MJ
  -- pert3 232 ms above the rest.
  Disclosed with the results:
  (1) r27 slow 4 MJ is at least 4.1 ms above its own optimum (a5 is a subset of r27):
      inside the 5 ms tolerance, certified to that bound by the nested pair only.
  (2) r26 slow 4 MJ is uncertified: its best basin came from one start of eight and no
      nested pair bounds r26 at Monza.
  (3) Slow 4 MJ envelopes are not converged at resolution on the min side: the 'xs'
      start still gains +1.1 (r26) and +2.2 (r27) km/h over 'ref' (r27_a5 +0.42). The
      slow S_4 values are lower bounds; MV4[slow] (+6.4) and MV5[slow] (-1.8 against a
      1.2 margin) carry that uncertainty, MV5[slow] most.
  (4) Slow 4 MJ best vs second-best reference W6 |dv| up to 1.97 km/h (r26).
  (5) r27_a5 max-side envelopes end with slack +6e-6 s and dual 0: the W6 peak cannot be
      raised within dT (347.0 fast, QSS 347.4): the a5 peak is pinned, not searched.
  Lessons:
  - Taper effects follow energy, a second time: at slow 4 MJ r27 tops out at 323 km/h,
    so a5's taper (above 300 kph) costs nothing (MV7[slow], as Suzuka V11). Write taper
    and knee predictions from energy-limited reference laps.
  - Forced K = 8 paid off again: two slow cells (r26 4 MJ, 41 ms; a5 8.5 MJ, 8 ms) had
    their best basin outside the first three starts.
  - Report and figure labels now name the run's window (they read "W8" at Monza).

Modes:
  plan   : list every pending solve (references, escalations, envelopes), no solve
  run    : solve what is missing, resumable; one .npz per solve. References land in
           data/mesh_conv/<VERSION>-<MODEL_FORM>/ (beside the R26 laps; versions never
           share a folder), envelopes in data/envelope/ladder_w8/<VERSION>-<MODEL_FORM>/
           (gitignored). A failed solve is recorded, not retried.
  report : judge L0-L4, P1-P6 (3 rungs) and Q1-Q3 (4 rungs), print both attribution
           tables, write Figure A
           (validation: reference laps per start with the escalation gap; the two
           envelope starts per side) and Figure B (engineering: R waterfall
           r26 -> rungs -> interaction -> r27 with the resolution band and the two
           brackets; spreads per set and cap) into scripts/. A gate blocks its
           verdicts, not the data (Debug #34).

Run (order: core claim first, brackets last):
  .venv\\Scripts\\python scripts\\ladder_w8.py plan
  .venv\\Scripts\\python -u scripts\\ladder_w8.py run > data\\ladder_w8_run.txt 2>&1
  .venv\\Scripts\\python scripts\\ladder_w8.py report > data\\ladder_w8_report.txt 2>&1
Progress in a second window: type data\\ladder_w8_run.txt

MELBOURNE (Gate 2b; decisions 75 (a), 80 (a), 81 (c)) [grip not validated at Melbourne]
  W3 only (the window decision 80 (a) named by containment; any other --window exits),
  set r26 only by default (decision 75 (a); an R27 set is refused by energy_rules
  before any solve), cap 7 MJ from the registry (decision 79 (a')), K = 8 forced in
  both worlds (FORCE_K8). --refs-only (Melbourne only) solves the reference laps and
  no window envelope; whether the W3 envelopes run is for the Gate 2b criterion to
  register before any solve. --refs-only has no ladder report: D-B (flatout_index)
  judges the references. The references are identical with or without the flag (they
  are solved first; the envelopes only read them).
  plan a-priori, each world: "r26 [R26] references 8 envelopes 0", the refs-only line,
  "total pending: 8 reference + 0 envelope solves (K = 8 forced ...)".
  .venv\\Scripts\\python scripts\\ladder_w8.py plan --circuit melbourne --window 3 --world fast --refs-only
  .venv\\Scripts\\python scripts\\ladder_w8.py plan --circuit melbourne --window 3 --world slow --refs-only
"""
import argparse
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

# ---------------------------------------------------------------- protocol ----
BASE = "r26"
RUNGS3 = ("r26_l_fuel", "r26_l_deploy", "r26_l_soc")   # first run: P1-P6 judged on these
RUNGS = RUNGS3 + ("r26_l_ers",)                         # decision 28c: + C5.2.7
FULL = "r27"
BRACKETS = ("r27_a5", "r27_a7")
SETS = (BASE, FULL, "r26_l_deploy", "r26_l_fuel", "r26_l_soc") + BRACKETS \
    + ("r26_l_ers",)                                                      # run order
RUNG_LABEL = {"r26_l_fuel": "fuel", "r26_l_deploy": "deploy", "r26_l_soc": "soc",
              "r26_l_ers": "ers"}
WINDOW = 8
DS = 6.0
STARTS_K3 = ("base", "pert", "pert1")
STARTS_K8 = STARTS_K3 + tuple(f"pert{k}" for k in range(2, 7))   # = noise_floor.STARTS
ESC_GAP_S = 0.005
SIDES = ("max", "min")
OTHER = {"max": "min", "min": "max"}
SECOND_START = "xs"              # decision 27 amendment (22 Nov): cross-side start
ENV_STARTS = ("ref", SECOND_START)
PUBLISHED_TAG = {8.5: "x2", 4.0: "d2"}   # R26 ds-6 W8 headline files (common dT)
TOL_BUDGET_S = 1e-5
TOL_EQ_S = 1e-9
LSE_BIAS_MS = 0.1
REPRO_KMH = 0.05
RES_R = 0.20
RES_S_KMH = 1.2
RES_PHI_KMH = 0.6
P4_FRAC = 0.25
MS_TO_KMH = 3.6
STATUS_OK = ("Solve_Succeeded", "Solved_To_Acceptable_Level")
# Run context (decision 29g; v20: Suzuka bracketed too). main() sets it from
# --circuit / --world / --window; WORLD is required for plan / run.
CIRCUIT = "suzuka"
WORLD = None
SHADOW_EPS = 1e-3          # s/MJ; MZ4 "uncapped" test (cap_check_circuit.py)
MZ4_V20 = {"fast": "uncapped", "slow": "binding"}   # decision 40 (a): MZ4 per world
# Monza predictions (decision 29g, registered before the run; Rule 13)
MZ_SETS = ("r26", "r27")   # decision 29a (i)
# Suzuka W8 v20 registration (decisions 41-45, registered before the Step 5 run)
# K = 8 for every set and cap in these worlds: decision 42 (c) (Suzuka), 48 (b) (Monza)
FORCE_K8 = {"suzuka": ("slow",), "monza": ("slow",),
            "melbourne": ("fast", "slow")}      # decision 81 (c): K = 8 in both worlds
NEST_GAP_S = ESC_GAP_S            # nested-pair checks and lap predictions: 5 ms margin
V14_KMH = 355.0                   # REG: R26 C5.2.8 ii cut-off (decision 45 (i))
V14_SETS = ("r26_l_deploy", "r27", "r27_a7")
A5_KNEE_KMH = 300.0               # r27_a5 quali knee (rulebook file; printed beside V13)
# Decision 46 (b): one extra reference start where a nested-pair check FAILED, warm-
# started from the sub set's better lap (ladder_w8_wref.py). Counted only if it solved.
EXTRA_STARTS = {("suzuka", "slow", "r27", 8.5): ("wref",)}
# Decision 49 (b), Monza: the same repair pre-registered for every r27 cell. A 'wref'
# file exists only after a recorded B-a5 FAIL in that cell (ladder_w8_wref.py refuses a
# cell whose check did not fail); until then the entry reads nothing.
EXTRA_STARTS.update({("monza", w, "r27", c): ("wref",)
                     for w in ("fast", "slow") for c in (8.5, 4.0)})
# Monza W6 v20 registration (decisions 47-50, registered before the run)
MV_SETS = ("r26", "r27", "r27_a5")   # decision 47 (b): the v20 Monza set list
MEL_SETS = ("r26",)                  # decision 75 (a): Melbourne runs R26 only
MEL_WINDOW = 3                       # decision 80 (a) run 1: W3 by containment
REFS_ONLY = False                    # decision 81 (c): --refs-only, Melbourne only
MV8_KMH = V14_KMH                    # REG: R26 C5.2.8 ii cut-off, 355 kph
A5M1_KMH = 350.0                     # v19 A5M1 bound (printed for comparison only)
# Nested pairs (sup, sub): every lap legal under sub is legal under sup, so sup cannot
# be slower. Worlds where the nesting holds; the derivation is in the docstring.
NEST_PAIRS = {"dep": ("r26", "r26_l_deploy", ("slow",)),
              "ers": ("r26_l_ers", "r26", ("fast", "slow")),
              "fuel": ("r26_l_fuel", "r26", ("fast", "slow")),
              "soc": ("r26_l_soc", "r26", ("fast", "slow")),
              "a7": ("r27_a7", "r27", ("fast", "slow")),
              "a5": ("r27", "r27_a5", ("fast", "slow"))}


def suzuka_ctx():
    """Suzuka W8: the full set list, the rungs, the attribution, P1-P6 / Q1-Q3."""
    return CIRCUIT == "suzuka"


def ref_starts(stem, cap):
    """Reference starts read for one (set, cap): K = 8 plus any decision-46 extra."""
    return STARTS_K8 + EXTRA_STARTS.get((CIRCUIT, WORLD, stem, cap), ())


def force_k8():
    """K = 8 for every set and cap in the run's world: decision 42 (c) (Suzuka slow),
    decision 48 (b) (Monza slow)."""
    return WORLD in FORCE_K8.get(CIRCUIT, ())


def ctx_label():
    from stresstest.world.circuits import get_circuit
    return f"W{WINDOW}, {get_circuit(CIRCUIT).name} Q, world {WORLD}"


def file_tag():
    """Figure-name tag: <key>_w<NN>_<world> (v19 Suzuka figures were 'w8')."""
    return f"{CIRCUIT}_w{WINDOW:02d}_{WORLD}"
PUB_ROOT = HERE.parent / "data" / "envelope"


def ok(flag):
    return "PASS" if flag else "FAIL"


def pred(flag):
    return "PASS" if flag else "PREDICTION MISSED (recorded)"


def _scalar(d):
    return {k: (v.item() if np.ndim(v) == 0 else v) for k, v in d.items()}


def _npz(f):
    """A saved lap as a dict, or None if absent. A lap without the current setup
    stamp raises (physics.setup_stamp): never counted as done, never reported."""
    if not f.exists():
        return None
    from stresstest.physics.setup_stamp import check_stamp
    d = dict(np.load(f, allow_pickle=False))
    check_stamp(d, f.name)
    return _scalar(d)


# ------------------------------------------------------------ pure helpers ----
def ref_ok(d):
    """A saved reference lap counts: solved, successful, current force model, nominal
    eps (the mesh_convergence.load_best rule). d is a lite ref dict."""
    return (d is not None and not bool(d["failed"]) and bool(d["success"])
            and bool(d["form_ok"])
            and bool(np.isclose(float(d["eps_final"]), float(d["eps_nominal"]))))


def starts_used(laps_ok, attempted, force=False):
    """The pre-registered start set for one (set, cap). laps_ok: {start: lap_s} of the
    solved-and-OK starts; attempted: every start with a file on disk (failed too).
    Escalation is judged only once all K = 3 starts were attempted (Debug: judged on
    an empty folder it escalated every set). force (decision 42 (c), Suzuka slow
    world): K = 8 from the start, the 5 ms gate redundant. Returns (starts required,
    escalated?)."""
    if force:
        return STARTS_K8, True
    if not all(s in attempted for s in STARTS_K3):
        return STARTS_K3, False
    k3 = {s: laps_ok[s] for s in STARTS_K3 if s in laps_ok}
    if len(k3) < 3:
        return STARTS_K8, True
    best2 = sorted(k3.values())[:2]
    if best2[1] - best2[0] > ESC_GAP_S:
        return STARTS_K8, True
    return STARTS_K3, False


def ranked(laps_ok, starts):
    """Starts of `starts` that are OK, fastest first: [(start, lap)]."""
    return sorted(((s, laps_ok[s]) for s in starts if s in laps_ok), key=lambda x: x[1])


def env_ok(d):
    return (d is not None and not bool(d["failed"]) and bool(d["success"])
            and str(d["status"]) in STATUS_OK)


# --------------------------------------------------------------- analyse ------
def analyse(inp):
    """Pure judgement of one ladder state (no I/O). inp keys:
      caps_ref   the R26 recharge caps (tuple)
      dT         the R26 common budget [s]
      w8_nodes   W8 node indices (array)
      published  {cap: {"phi": m/s, "ref_start": str}} or {} (R26 W8 headline files)
      sets       {stem: {"caps": tuple, "refs": {cap: {start: lite ref dict}},
                         "env": {(cap, side, start): lite env dict}}}
    Lite ref dict: failed, success, lap, eps_final, form_ok, j_reg, phi_w8 (m/s),
      v_w8 (m/s over the W8 nodes, optional), eps_nominal. Lite env dict: failed, success, status, j_reg, budget, delta_t,
      eps, nodes, phi (m/s), ref_start, warm_start, warm_phi (m/s).
    Returns a dict of check verdicts, per-set results and the attribution."""
    caps = tuple(inp["caps_ref"])
    dT = float(inp["dT"])
    nodes8 = np.asarray(inp["w8_nodes"], int)
    out = dict(checks={}, rows={}, notes=[], attrib=None, attrib3=None, preds={})

    # L0
    l0 = {st: tuple(s["caps"]) == caps for st, s in inp["sets"].items()}
    out["checks"]["L0"] = (all(l0.values()) and len(l0) > 0, l0)

    l1, l2, l3 = {}, {}, {}
    for st, s in inp["sets"].items():
        row = dict(ref={}, phi={}, S={}, R=None, esc={}, sd={}, complete=True,
                   starts={}, dv12={})
        for cap in caps:
            refs = s["refs"].get(cap, {})
            laps_ok = {k: float(d["lap"]) for k, d in refs.items() if ref_ok(d)}
            need, esc = starts_used(laps_ok, set(refs), bool(inp.get("force_k8", False)))
            # decision 46 (b): an extra start joins the ranking only if it solved
            need = tuple(need) + tuple(k for k in laps_ok if k not in STARTS_K8)
            row["esc"][cap] = esc
            have_all = all(k in refs for k in need)
            rk = ranked(laps_ok, need)
            good = have_all and len(rk) >= 3
            l1[(st, cap)] = good
            row["starts"][cap] = rk
            if len(rk) >= 2:
                row["sd"][cap] = float(np.std([x[1] for x in rk], ddof=1))
                v1, v2 = refs[rk[0][0]].get("v_w8"), refs[rk[1][0]].get("v_w8")
                if v1 is not None and v2 is not None:   # how different is the 2nd lap
                    row["dv12"][cap] = float(np.max(np.abs(v1 - v2))) * MS_TO_KMH
            if not rk:
                row["complete"] = False
                continue
            best = refs[rk[0][0]]
            row["ref"][cap] = dict(start=rk[0][0], lap=float(best["lap"]),
                                   j_reg=float(best["j_reg"]),
                                   eps=float(best["eps_final"]),
                                   phi=float(best["phi_w8"]))
            for side in SIDES:
                vals = []
                for est in ENV_STARTS:
                    d = s["env"].get((cap, side, est))
                    if d is None:                  # not yet attempted
                        row["complete"] = False
                        continue
                    key = (st, cap, side, est)
                    l2[key] = (abs(float(d["delta_t"]) - dT) <= TOL_EQ_S
                               and abs(float(d["budget"]) - (row["ref"][cap]["j_reg"] + dT))
                               <= TOL_EQ_S
                               and bool(np.isclose(float(d["eps"]), row["ref"][cap]["eps"],
                                                   rtol=0.0, atol=1e-12))
                               and str(d["ref_start"]) == row["ref"][cap]["start"])
                    if not env_ok(d):
                        l3[key] = False
                        continue
                    bound = row["ref"][cap]["phi"]
                    extreme = (float(d["phi"]) >= bound - LSE_BIAS_MS if side == "max"
                               else float(d["phi"]) <= bound + LSE_BIAS_MS)
                    l3[key] = (float(d["j_reg"]) <= float(d["budget"]) + TOL_BUDGET_S
                               and np.array_equal(np.asarray(d["nodes"], int), nodes8)
                               and extreme)
                    if l3[key]:
                        vals.append(float(d["phi"]))
                if vals:                           # a failed start is recorded
                    row["phi"][(cap, side)] = (max(vals) if side == "max" else min(vals))
                else:                              # (L3 FAIL), not retried
                    row["complete"] = False
            if (cap, "max") in row["phi"] and (cap, "min") in row["phi"]:
                row["S"][cap] = (row["phi"][(cap, "max")]
                                 - row["phi"][(cap, "min")]) * MS_TO_KMH
        if len(caps) == 2 and all(c in row["S"] for c in caps):
            hi, lo = max(caps), min(caps)
            row["R"] = row["S"][lo] / row["S"][hi] if row["S"][hi] > 0 else np.nan
        out["rows"][st] = row
    out["checks"]["L1"] = (bool(l1) and all(l1.values()), l1)
    out["checks"]["L2"] = (bool(l2) and all(l2.values()), l2)
    out["checks"]["L3"] = (bool(l3) and all(l3.values()), l3)

    # L4 (R26 reproduction of the published 'ref'-warm solves)
    l4 = {}
    base = inp["sets"].get(BASE)
    if base is not None:
        for cap, pub in inp.get("published", {}).items():
            for side in SIDES:
                p = pub.get(side)
                d = base["env"].get((cap, side, "ref"))
                if p is None or d is None or not env_ok(d):
                    continue
                if str(p["ref_start"]) != str(d["ref_start"]):
                    out["notes"].append(f"L4 {cap:g} MJ {side}: n/a (published ref "
                                        f"{p['ref_start']}, protocol ref {d['ref_start']})")
                    continue
                l4[(cap, side)] = abs(float(d["phi"]) - float(p["phi"])) * MS_TO_KMH \
                    <= REPRO_KMH
    out["checks"]["L4"] = (all(l4.values()) if l4 else None, l4)

    # attribution: three rungs (the registered P1-P4 basis) and four (decision 28c)
    rows = out["rows"]
    hi, lo = (max(caps), min(caps)) if len(caps) == 2 else (None, None)

    def X(st):
        r = rows[st]
        return dict(R=r["R"], S_hi=r["S"][hi], S_lo=r["S"][lo],
                    phi_hi=r["ref"][hi]["phi"] * MS_TO_KMH,
                    phi_lo=r["ref"][lo]["phi"] * MS_TO_KMH,
                    lap_hi=r["ref"][hi]["lap"], lap_lo=r["ref"][lo]["lap"])

    def attribution(rungs):
        need = (BASE, FULL) + tuple(rungs)
        if hi is None or not all(st in rows and rows[st]["R"] is not None
                                 and rows[st]["complete"] for st in need):
            return None
        x0, xf = X(BASE), X(FULL)
        att = {}
        for k in x0:
            d_i = {RUNG_LABEL[r]: X(r)[k] - x0[k] for r in rungs}
            tot = xf[k] - x0[k]
            att[k] = dict(base=x0[k], full=xf[k], total=tot, single=d_i,
                          interaction=tot - sum(d_i.values()))
        return att

    out["attrib3"] = att3 = attribution(RUNGS3)
    out["attrib"] = att4 = attribution(RUNGS)
    if att4 is not None:
        out["preds"]["Q1"] = (abs(att4["S_lo"]["single"]["ers"]) > RES_S_KMH)
        out["preds"]["Q2"] = (abs(att4["S_hi"]["single"]["ers"]) > RES_S_KMH
                              or abs(att4["phi_hi"]["single"]["ers"]) > RES_PHI_KMH)
        out["preds"]["Q3"] = abs(att4["R"]["interaction"]) < abs(att3["R"]["interaction"])
    if att3 is not None:
        att = att3
        a = att["R"]
        out["preds"]["P1"] = (att["phi_hi"]["single"]["fuel"] > 0
                              and att["phi_lo"]["single"]["fuel"] > 0
                              and abs(a["single"]["fuel"]) <= RES_R)
        out["preds"]["P2"] = a["single"]["deploy"] < -RES_R
        out["preds"]["P3"] = abs(a["single"]["soc"]) <= RES_R
        lim = P4_FRAC * abs(a["total"]) if abs(a["total"]) > RES_R else RES_R
        out["preds"]["P4"] = abs(a["interaction"]) <= lim
    r26 = rows.get(BASE, {}).get("R")
    r27 = rows.get(FULL, {}).get("R")
    for st, key in (("r27_a5", "P5"), ("r27_a7", "P6")):
        rb_ = rows.get(st, {}).get("R")
        if None in (r26, r27, rb_) or not rows[st]["complete"]:
            continue
        out["preds"][key] = (min(r26, r27) <= rb_ <= max(r26, r27) if key == "P5"
                             else rb_ <= r27)
    return out


def _accessors(res, inp):
    """Reference accessors shared by the v20 judges (pure): ref, lap_ms, phi (reference
    window peak, km/h), spread, v_max (whole-lap top speed, km/h), per_cap, fmt."""
    caps = tuple(inp["caps_ref"])
    rows = res["rows"]

    def ref(st, c):
        r = rows.get(st)
        return r["ref"].get(c) if r else None

    def lap_ms(st, c):
        x = ref(st, c)
        return None if x is None else x["lap"] * 1e3

    def phi(st, c):                                    # reference W8 peak [km/h]
        x = ref(st, c)
        return None if x is None else x["phi"] * MS_TO_KMH

    def spread(st, c):
        r = rows.get(st)
        return r["S"].get(c) if r and r["complete"] else None

    def v_max(st, c):                                  # whole-lap top speed [km/h]
        x = ref(st, c)
        if x is None:
            return None
        d = inp["sets"][st]["refs"][c].get(x["start"])
        v = None if d is None else d.get("v_max")
        return None if v is None or not np.isfinite(v) else v * MS_TO_KMH

    def per_cap(f):
        """[f(c) for both caps], or None if any is n/a."""
        out = [f(c) for c in caps]
        return None if any(x is None for x in out) else out

    def fmt(vals, unit):
        return ", ".join(f"{c:g} MJ {v:+.1f} {unit}" for c, v in zip(caps, vals))

    return ref, lap_ms, phi, spread, v_max, per_cap, fmt


def _qss_check(rows, inp, caps, world, v_max, checks, info):
    """B-qss[world]: no reference lap above its set's G0 QSS upper bound (+0.6 km/h)."""
    qss = inp.get("qss_peak", {})
    pairs = [(st, c) for st in rows for c in caps if v_max(st, c) is not None]
    if qss and pairs and all(st in qss for st, _ in pairs):
        over = {(st, c): v_max(st, c) - qss[st] * MS_TO_KMH for st, c in pairs}
        checks[f"B-qss[{world}]"] = all(x <= RES_PHI_KMH for x in over.values())
        worst = max(over, key=over.get)
        info[f"B-qss[{world}]"] = (f"largest v_max - QSS peak {over[worst]:+.2f} km/h "
                                   f"({worst[0]} {worst[1]:g} MJ)")
    else:
        checks[f"B-qss[{world}]"] = None


def v20_judge(res, inp, world):
    """Suzuka W8 v20 checks (B-*) and predictions (V1-V14) for one world (decisions
    41-45). Pure: reads analyse()'s rows and the lite references in inp; inp may carry
    qss_peak {stem: m/s}. Returns (checks, preds, info): {key: True / False / None
    (n/a)}, info {key: text with the numbers behind the verdict}. Keys outside the
    world they were registered for are absent."""
    caps = tuple(inp["caps_ref"])
    lo = min(caps)
    rows = res["rows"]
    gap_ms = NEST_GAP_S * 1e3
    checks, preds, info = {}, {}, {}

    ref, lap_ms, phi, spread, v_max, per_cap, fmt = _accessors(res, inp)

    # nested pairs: check (wrong way <= 5 ms) and lap prediction (right way > 5 ms)
    lap_pred = {"dep": "V1", "ers": "V3", "fuel": "V5", "soc": "V7", "a7": "V10",
                "a5": "V11"}
    lap_gain = {}
    for name, (sup, sub, worlds) in NEST_PAIRS.items():
        if world not in worlds:
            continue
        g = per_cap(lambda c: None if None in (lap_ms(sub, c), lap_ms(sup, c))
                    else lap_ms(sub, c) - lap_ms(sup, c))   # + = sup faster
        k = f"B-{name}[{world}]"
        checks[k] = None if g is None else all(-x <= gap_ms for x in g)
        lap_gain[name] = None if g is None else all(x > gap_ms for x in g)
        if g is not None:
            info[k] = f"lap({sub}) - lap({sup}): {fmt(g, 'ms')}"
    for name, key in lap_pred.items():
        if name in lap_gain and key != "V10":
            preds[f"{key}[{world}]"] = lap_gain[name]

    def dphi(a, b):                                   # phi(a) - phi(b) per cap
        return per_cap(lambda c: None if None in (phi(a, c), phi(b, c))
                       else phi(a, c) - phi(b, c))

    for key, st, sign in (("V2", "r26_l_deploy", -1), ("V4", "r26_l_ers", +1),
                          ("V6", "r26_l_fuel", +1), ("V8", "r26_l_soc", +1)):
        d = dphi(st, BASE)
        preds[f"{key}[{world}]"] = (None if d is None
                                    else all(sign * x > RES_PHI_KMH for x in d))
        if d is not None:
            info[f"{key}[{world}]"] = f"phi({st}) - phi(r26): {fmt(d, 'km/h')}"
    # V9: R26 -> R27 S_4
    s27, s26 = spread(FULL, lo), spread(BASE, lo)
    preds[f"V9[{world}]"] = None if None in (s27, s26) else (s27 - s26 > RES_S_KMH)
    if None not in (s27, s26):
        info[f"V9[{world}]"] = f"S_{lo:g}: r26 {s26:.1f} -> r27 {s27:.1f} km/h " \
                               f"({s27 - s26:+.1f})"
    # V10: a7 faster and higher W8 peak than r27
    d7 = dphi("r27_a7", FULL)
    v10 = lap_gain.get("a7")
    preds[f"V10[{world}]"] = (None if v10 is None or d7 is None
                              else bool(v10 and all(x > RES_PHI_KMH for x in d7)))
    if d7 is not None:
        info[f"V10[{world}]"] = f"phi(r27_a7) - phi(r27): {fmt(d7, 'km/h')}"
    if world == "fast":                               # V12: a5 lowers the W8 peak
        d5 = dphi("r27_a5", FULL)
        preds["V12[fast]"] = None if d5 is None else all(x < -RES_PHI_KMH for x in d5)
        if d5 is not None:
            info["V12[fast]"] = f"phi(r27_a5) - phi(r27): {fmt(d5, 'km/h')}"
        vm = {st: per_cap(lambda c, st=st: v_max(st, c)) for st in V14_SETS}
        preds["V14[fast]"] = (None if any(v is None for v in vm.values())
                              else all(x > V14_KMH for v in vm.values() for x in v))
        info["V14[fast]"] = "; ".join(
            f"{st} " + ("n/a" if v is None else
                        "/".join(f"{x:.1f}" for x in v)) for st, v in vm.items()) \
            + f" km/h (> {V14_KMH:g})"
    if world == "slow":                               # V13: a5 = r27 on W8 at 4 MJ
        sa5, pa5, p27 = spread("r27_a5", lo), phi("r27_a5", lo), phi(FULL, lo)
        if None in (sa5, s27, pa5, p27):
            preds["V13[slow]"] = None
        else:
            preds["V13[slow]"] = (abs(sa5 - s27) <= RES_S_KMH
                                  and abs(pa5 - p27) <= RES_PHI_KMH)
            mx = rows[FULL]["phi"].get((lo, "max"))
            info["V13[slow]"] = (f"S_{lo:g} a5 - r27 {sa5 - s27:+.1f} km/h, phi_ref "
                                 f"{pa5 - p27:+.2f} km/h; r27 {lo:g} MJ max side "
                                 f"{mx * MS_TO_KMH:.1f} km/h (a5 knee "
                                 f"{A5_KNEE_KMH:g})" if mx else "")
    _qss_check(rows, inp, caps, world, v_max, checks, info)
    return checks, preds, info


def monza_v20_judge(res, inp, world):
    """Monza W6 v20 checks (B-a5, B-qss) and predictions (MV1-MV8) for one world
    (decisions 47-50 and the decision 50 amendment). Pure, as v20_judge: (checks,
    preds, info), a key n/a -> None; MV3 and MV8 only in the fast world, MV2[slow] at
    the low cap only. MZ4 is judged across the worlds (monza_preds)."""
    caps = tuple(inp["caps_ref"])
    hi, lo = max(caps), min(caps)
    rows = res["rows"]
    ref, lap_ms, phi, spread, v_max, per_cap, fmt = _accessors(res, inp)
    gap_ms = NEST_GAP_S * 1e3
    a5 = "r27_a5"
    checks, preds, info = {}, {}, {}

    def dlap(a, b, c):                                 # lap(a) - lap(b) [ms]
        x, y = lap_ms(a, c), lap_ms(b, c)
        return None if None in (x, y) else x - y

    def dphi(a, b, c):                                 # phi(a) - phi(b) [km/h]
        x, y = phi(a, c), phi(b, c)
        return None if None in (x, y) else x - y

    # B-a5: r27 (sup) cannot be slower than r27_a5 (sub) by more than 5 ms
    sup, sub, _ = NEST_PAIRS["a5"]
    g = per_cap(lambda c: dlap(sub, sup, c))           # + = r27 faster
    k = f"B-a5[{world}]"
    checks[k] = None if g is None else all(-x <= gap_ms for x in g)
    if g is not None:
        info[k] = f"lap({sub}) - lap({sup}): {fmt(g, 'ms')}"
    # MV1: r27 faster than r26 at both caps
    d = per_cap(lambda c: dlap(BASE, FULL, c))
    preds[f"MV1[{world}]"] = None if d is None else all(x > gap_ms for x in d)
    if d is not None:
        info[f"MV1[{world}]"] = f"lap(r26) - lap(r27): {fmt(d, 'ms')}"
    # MV2: r27 W6 peak above r26; both caps in the fast world, the low cap only in the
    # slow world (decision 50 amendment: no verdict on a slow high-cap reference peak)
    jc = caps if world == "fast" else (lo,)
    d = per_cap(lambda c: dphi(FULL, BASE, c))
    preds[f"MV2[{world}]"] = (None if d is None else
                              all(x > RES_PHI_KMH for c, x in zip(caps, d) if c in jc))
    if d is not None:
        info[f"MV2[{world}]"] = (f"phi(r27) - phi(r26): {fmt(d, 'km/h')}"
                                 + ("" if world == "fast" else
                                    f" ({hi:g} MJ printed only)"))
    # MV3 (fast): a5 W6 peak below r26 at the high cap; the slow value printed only
    d = dphi(a5, BASE, hi)
    if world == "fast":
        preds["MV3[fast]"] = None if d is None else d < -RES_PHI_KMH
        if d is not None:
            info["MV3[fast]"] = f"phi(r27_a5) - phi(r26) at {hi:g} MJ: {d:+.1f} km/h"
    elif d is not None:
        info["phi a5 - r26 [slow]"] = (f"phi(r27_a5) - phi(r26) at {hi:g} MJ: "
                                       f"{d:+.1f} km/h (printed only)")
    # MV4 / MV5: S at the low cap, r27 wider than r26, a5 narrower than r26
    s26, s27, s5 = spread(BASE, lo), spread(FULL, lo), spread(a5, lo)
    preds[f"MV4[{world}]"] = None if None in (s26, s27) else s27 - s26 > RES_S_KMH
    if None not in (s26, s27):
        info[f"MV4[{world}]"] = (f"S_{lo:g}: r26 {s26:.1f} -> r27 {s27:.1f} km/h "
                                 f"({s27 - s26:+.1f})")
    preds[f"MV5[{world}]"] = None if None in (s26, s5) else s5 - s26 < -RES_S_KMH
    if None not in (s26, s5):
        info[f"MV5[{world}]"] = (f"S_{lo:g}: r26 {s26:.1f}, r27_a5 {s5:.1f} km/h "
                                 f"({s5 - s26:+.1f})")
    # MV6: a5 faster than r26 at the low cap (the high cap is printed, not judged)
    d = dlap(BASE, a5, lo)
    preds[f"MV6[{world}]"] = None if d is None else d > gap_ms
    dh = dlap(BASE, a5, hi)
    if d is not None:
        info[f"MV6[{world}]"] = (f"lap(r26) - lap(r27_a5) at {lo:g} MJ: {d:+.1f} ms"
                                 + ("" if dh is None else
                                    f" ({hi:g} MJ {dh:+.1f} ms, printed only)"))
    # MV7: a5 slower than r27 by more than 5 ms at both caps (size on the B-a5 sign)
    preds[f"MV7[{world}]"] = None if g is None else all(x > gap_ms for x in g)
    if g is not None:
        info[f"MV7[{world}]"] = f"lap(r27_a5) - lap(r27): {fmt(g, 'ms')}"
    # MV8 (fast): r27 passes R26's 355 kph cut-off at the high cap
    if world == "fast":
        vm = v_max(FULL, hi)
        preds["MV8[fast]"] = None if vm is None else vm > MV8_KMH
        if vm is not None:
            vm_lo = v_max(FULL, lo)
            info["MV8[fast]"] = (f"r27 v_max {vm:.1f} km/h at {hi:g} MJ (> {MV8_KMH:g})"
                                 + ("" if vm_lo is None else
                                    f"; {lo:g} MJ {vm_lo:.1f} printed only"))
    _qss_check(rows, inp, caps, world, v_max, checks, info)
    return checks, preds, info


# ----------------------------------------------------------------- I/O --------
def version_of(stem):
    from stresstest.rulebook.loader import load_rulebook
    return load_rulebook(stem).name


def ref_dir(stem):
    import mesh_convergence as mc
    return mc.results_dir(version_of(stem), CIRCUIT, WORLD)


def env_dir(stem):
    from stresstest.physics.collocation import MODEL_FORM
    root = HERE.parent / "data" / "envelope" / f"ladder_{CIRCUIT}_W{WINDOW:02d}"
    return root / str(WORLD) / f"{version_of(stem)}-{MODEL_FORM}"


def ref_file(stem, cap, start):
    return ref_dir(stem) / f"ds{DS:g}_r{cap:g}_{start}.npz"


def env_file(stem, cap, side, start):
    return env_dir(stem) / f"ds{DS:g}_W{WINDOW:02d}_{side}_r{cap:g}_{start}.npz"


def caps_of(stem):
    from stresstest.rulebook.loader import load_rulebook
    from collocate_gate1 import energy_rules
    return tuple(energy_rules(load_rulebook(stem), CIRCUIT)["recharge_caps"])


def common_dt():
    """One lap-time budget for every set, circuit and world (decision 27, extended by
    29g). v20: the DECLARED 24.9 ms (decision 35 (c), noise_floor.DT_DECLARED_S),
    after the measured rule of decision 34 (a) failed its cross-world check W1.
    v19: 24.9 ms measured from the world-less Suzuka noise floor."""
    import noise_floor as nf
    return nf.DT_DECLARED_S


def ers_cap_of(stem):
    from stresstest.rulebook.loader import load_rulebook
    from collocate_gate1 import energy_rules
    return float(energy_rules(load_rulebook(stem))["ers_cap"])


def bound_metres(d, cap_kw):
    """Metres of a saved lap at the C5.2.7 bound, deploy and harvest (nodes; the
    ladder_w8_harvest.bound_use rule). Printed beside V3 (decision: fork (i))."""
    from ladder_w8_harvest import bound_use
    if "p_k" not in d or "s" not in d:
        return None
    b = bound_use(np.asarray(d["s"], float), d["p_k"], d.get("p_km"), cap_kw)
    return dict(m_dep=b["node"]["m_dep"], m_harv=b["node"]["m_harv"])


def load_ref_lite(stem, cap, start, nodes8):
    import mesh_convergence as mc
    from stresstest.physics.collocation import MODEL_FORM
    d = _npz(ref_file(stem, cap, start))
    if d is None:
        return None
    if bool(d["failed"]):
        return dict(failed=True, success=False, lap=np.nan, eps_final=np.nan,
                    form_ok=False, j_reg=np.nan, phi_w8=np.nan, v_w8=None,
                    eps_nominal=np.nan, v_max=np.nan, bound=None)
    return dict(failed=False, success=bool(d["success"]), lap=float(d["lap"]),
                v_max=float(np.max(np.asarray(d["v"], float))),
                bound=bound_metres(d, ers_cap_of(stem)),
                eps_final=float(d["eps_final"]),
                form_ok=str(d.get("model_form", "")) == MODEL_FORM,
                j_reg=float(d["j_reg"]), phi_w8=float(np.max(np.asarray(d["v"])[nodes8])),
                v_w8=np.asarray(d["v"], float)[nodes8],
                eps_nominal=mc.EPS_COEF * float(d["h"]) / mc.POLISH_RATIO,
                shadow=float(d.get("shadow", np.nan)))


def load_env_lite(stem, cap, side, start):
    d = _npz(env_file(stem, cap, side, start))
    if d is None:
        return None
    base = dict(failed=bool(d["failed"]), delta_t=float(d["delta_t"]),
                budget=float(d["budget"]), eps=float(d["eps_spec"]),
                nodes=np.asarray(d["nodes"], int), ref_start=str(d["ref_start"]),
                warm_start=str(d["warm_start"]))
    if base["failed"]:
        base.update(success=False, status="failed", j_reg=np.nan, phi=np.nan)
        return base
    base.update(success=bool(d["success"]), status=str(d["status"]),
                j_reg=float(d["j_reg"]), phi=float(d["phi"]))
    return base


def load_published(nodes8):
    """R26 ds-6 W8 headline files (envelope_run, common dT): phi and reference start.
    Suzuka only (no published headline elsewhere): {} in any other run context."""
    from stresstest.physics.collocation import MODEL_FORM
    if not suzuka_ctx() or WORLD is not None:
        # v20: Suzuka runs in bracket worlds; the envelope_run headline has no world
        # (D-A is re-run only by decision), so nothing is paired with it
        return {}
    folder = PUB_ROOT / f"{version_of(BASE)}-{MODEL_FORM}"
    pub = {}
    for cap, tag in PUBLISHED_TAG.items():
        for side in SIDES:
            d = _npz(folder / f"ds{DS:g}_W{WINDOW:02d}_{side}_r{cap:g}_{tag}.npz")
            if d is None or bool(d["failed"]):
                continue
            pub.setdefault(cap, {})[side] = dict(phi=float(d["phi"]),
                                                 ref_start=str(d["ref_start"]))
    return pub


def gather(sets, nodes8, dT):
    data = {}
    for st in sets:
        caps = caps_of(st)
        refs = {c: {k: d for k in ref_starts(st, c)
                    if (d := load_ref_lite(st, c, k, nodes8)) is not None} for c in caps}
        env = {(c, sd, e): d for c in caps for sd in SIDES for e in ENV_STARTS
               if (d := load_env_lite(st, c, sd, e)) is not None}
        data[st] = dict(caps=caps, refs=refs, env=env)
    return dict(caps_ref=caps_of(BASE), dT=dT, w8_nodes=nodes8,
                published=load_published(nodes8), sets=data, force_k8=force_k8(),
                qss_peak=load_qss_peaks())


def load_qss_peaks():
    """G0 QSS peak per set [m/s] for the run's circuit and world (grid_preflight.py
    saved run); {} if that file or the world is absent (B-qss then n/a)."""
    import grid_preflight as gp
    d = gp.load_saved(CIRCUIT)
    if d is None or WORLD is None:
        return {}
    worlds = [str(w) for w in d["worlds"]]
    if WORLD not in worlds:
        return {}
    j = worlds.index(WORLD)
    return {str(st): float(d["peak"][i, j]) for i, st in enumerate(d["sets"])}


def w8_window():
    """The run's window (name kept: every caller). Suzuka: build_windows() exactly as
    committed. Other circuits: build_windows(circuit, the world's mu multiplier) --
    the window the world's car is solved in (windows_circuit.py M3: the credible
    Monza windows are identical across the mu bracket)."""
    from hazard_windows_suzuka import build_windows
    if suzuka_ctx():
        b = build_windows()
    else:
        # The window is named by its index in the NOMINAL (mu x1.0) build and must be
        # the SAME stretch (apex pair) in the world's own build: at mu x0.9 an extra
        # boundary (2nd Roggia apex) shifts every later index by one, so an index taken
        # from the world's build would pick the wrong window (found in the sandbox).
        from stresstest.world.circuits import bracket_world, get_circuit
        nom = build_windows(CIRCUIT, 1.0)
        w_nom = {w.index: w for w in nom["wins"]}[WINDOW]
        b = build_windows(CIRCUIT, bracket_world(get_circuit(CIRCUIT), WORLD)["mu_scale"])
        match = [w for w in b["wins"] if np.isclose(w.apex_in, w_nom.apex_in)
                 and np.isclose(w.apex_out, w_nom.apex_out)]
        if len(match) != 1:
            raise ValueError(f"W{WINDOW} ({w_nom.apex_in:.0f} -> {w_nom.apex_out:.0f} m) "
                             f"is not a window of world {WORLD}")
        if not np.array_equal(match[0].nodes, w_nom.nodes):
            raise ValueError(f"W{WINDOW}: nodes differ between the nominal and {WORLD} builds")
        return match[0], b["s_c"]
    win = {w.index: w for w in b["wins"]}[WINDOW]
    return win, b["s_c"]


# ------------------------------------------------------------------ jobs -------
def pending(stem, nodes8):
    """(reference jobs, envelope jobs) still to run for one set, in run order. The
    escalation is judged on what is on disk, so 'plan' shows it once K = 3 is done."""
    ref_jobs, env_jobs = [], []
    for cap in caps_of(stem):
        refs = {k: load_ref_lite(stem, cap, k, nodes8) for k in STARTS_K8}
        laps_ok = {k: d["lap"] for k, d in refs.items() if ref_ok(d)}
        need, _ = starts_used(laps_ok, {k for k, d in refs.items() if d is not None},
                                force_k8())
        ref_jobs += [(cap, k) for k in need if refs[k] is None]
        if REFS_ONLY:
            continue
        for est in ENV_STARTS:
            for side in SIDES:
                if _npz(env_file(stem, cap, side, est)) is None:
                    env_jobs.append((cap, side, est))
    return ref_jobs, env_jobs


def plan(sets):
    win, _ = w8_window()
    nodes8 = np.asarray(win.nodes, int)
    tot_r = tot_e = 0
    print(f"=== ladder {ctx_label()} plan: second start '{SECOND_START}', dT "
          f"{common_dt()*1e3:.1f} ms ===")
    for st in sets:
        rj, ej = pending(st, nodes8)
        tot_r += len(rj)
        tot_e += len(ej)
        print(f"  {st:<13s} [{version_of(st)}]  references {len(rj):2d}  envelopes {len(ej):2d}"
              + (f"   refs: {', '.join(f'{c:g}/{k}' for c, k in rj)}" if rj else ""))
    if REFS_ONLY:
        print("  references only (decision 81 (c)): no envelope solves are planned")
    print(f"  total pending: {tot_r} reference + {tot_e} envelope solves "
          + ("(K = 8 forced in this world, decisions 42 (c) / 48 (b))" if force_k8() else
             "(escalations appear here once a set's K = 3 laps are on disk)"))


def run(sets, verbose=False):
    import mesh_convergence as mc
    import envelope_run as er
    from stresstest.physics import collocation as co
    from collocate_gate1 import collo_world

    win, s_win = w8_window()
    nodes8 = np.asarray(win.nodes, int)
    dT = common_dt()
    print(f"=== ladder {ctx_label()}: dT {dT*1e3:.2f} ms (R26 common, held), second start "
          f"'{SECOND_START}', sets {list(sets)} ===", flush=True)
    for st in sets:
        ref_jobs, env_jobs = pending(st, nodes8)
        if not ref_jobs and not env_jobs:
            print(f"--- {st}: complete", flush=True)
            continue
        mc.OUT = ref_dir(st)
        mc.OUT.mkdir(parents=True, exist_ok=True)
        ctx = mc.setup(st, CIRCUIT, WORLD)
        print(f"--- {st} [{ctx['version']}]: soc {ctx['soc']:g} MJ, ers {ctx['ers']:g} kW",
              flush=True)
        s_c, kappa_c, theta_c, _ = collo_world(ctx["world"], DS)
        if not np.allclose(s_c, s_win):
            raise ValueError("W8 mesh and solve mesh differ")
        # references, then any escalation the K = 3 laps trigger
        while ref_jobs:
            for cap, k in ref_jobs:
                mc.solve_one(ctx, DS, cap, k)
            ref_jobs, env_jobs = pending(st, nodes8)
        if REFS_ONLY:
            continue
        env_dir(st).mkdir(parents=True, exist_ok=True)
        order = [j for j in env_jobs if j[2] == "ref"] + \
                [j for j in env_jobs if j[2] != "ref"]
        for cap, side, est in order:
            refs = {k: _npz(ref_file(st, cap, k)) for k in ref_starts(st, cap)}
            lite = {k: load_ref_lite(st, cap, k, nodes8) for k in ref_starts(st, cap)}
            laps_ok = {k: d["lap"] for k, d in lite.items() if ref_ok(d)}
            need, _ = starts_used(laps_ok, {k for k, d in lite.items() if d is not None},
                                force_k8())
            need = tuple(need) + tuple(k for k in laps_ok if k not in STARTS_K8)
            rk = ranked(laps_ok, need)
            if not rk:                                     # every reference failed:
                print(f"   {st} {cap:g} MJ {side} {est}: skipped (no successful "
                      f"reference at {cap:g} MJ; see the reference failures above)",
                      flush=True)
                continue                                   # recorded, not retried
            ref = er.result_from_npz(refs[rk[0][0]])
            if est == "ref":
                warm, warm_name = ref, rk[0][0]
            elif est == "ref2":
                warm, warm_name = er.result_from_npz(refs[rk[1][0]]), rk[1][0]
            else:                                            # xs: the other side's lap
                d_o = _npz(env_file(st, cap, OTHER[side], "ref"))
                if not env_ok(d_o):
                    print(f"   {st} {cap:g} MJ {side} xs: skipped (no converged "
                          f"{OTHER[side]} 'ref' lap)", flush=True)
                    continue
                warm, warm_name = er.result_from_npz(d_o), f"{OTHER[side]}_ref"
            spec = co.EnvelopeSpec(nodes=nodes8, sense=side, j_budget=ref.j_reg + dT,
                                   eps=ref.eps_final)
            meta = dict(window=WINDOW, sense=side, recharge_cap=cap, start=est,
                        delta_t=dT, budget=spec.j_budget, eps_spec=ref.eps_final,
                        ref_start=rk[0][0], ref_lap=ref.lap_time_s, ref_jreg=ref.j_reg,
                        warm_start=warm_name, nodes=nodes8, rules=version_of(st),
                        model_form=co.MODEL_FORM, **ctx["stamp"])
            f = env_file(st, cap, side, est)
            t0 = time.perf_counter()
            try:
                r = co.solve_collocation(
                    s_c, kappa_c, theta_c, ctx["m"], ctx["grip"].mu, ctx["grip"].q_l,
                    recharge_cap_mj=cap, v_warm=warm.v, pk_warm=warm.p_k,
                    soc_window_mj=ctx["soc"], ers_abs_cap_kw=ctx["ers"], q_d=ctx["q_d"],
                    polish=True, max_iter=mc.MAX_ITER, verbose=verbose, envelope=spec,
                    warm=warm, ipopt_options=co.ACCEPTABLE_TIGHT, **ctx["tables"])
            except RuntimeError as e:                      # recorded, not retried
                wall = time.perf_counter() - t0
                np.savez(f, failed=True, wall_s=wall, msg=str(e)[:500], **meta)
                print(f"   {st} {cap:g} MJ {side} {est}: FAILED after {wall/60:.1f} min",
                      flush=True)
                continue
            wall = time.perf_counter() - t0
            mc.check_grid(r.v, ctx, f"{st} {cap:g} MJ {side} {est}")   # decision 36 (c)
            np.savez(f, failed=False, wall_s=wall, s=r.s, v=r.v, E=r.E, t=r.t,
                     p_k=r.p_k, p_ice=r.p_ice, f_x=r.f_x, p_km=r.p_km, f_xm=r.f_xm,
                     lap=r.lap_time_s, j_reg=r.j_reg, reg_penalty=r.reg_penalty,
                     eps_final=r.eps_final, iters=r.iters, success=r.success,
                     phi=r.phi_exact_ms, dual=r.budget_dual, deploy=r.deploy_mj,
                     harvest=r.harvest_mj, shadow=r.recharge_shadow_s_per_mj,
                     status=r.return_status, constr_viol=r.constr_viol,
                     inf_du=r.inf_du, **meta)
            print(f"   {st} {cap:g} MJ {side} {est} (warm {warm_name}): phi "
                  f"{r.phi_exact_ms*MS_TO_KMH:.1f} km/h (ref "
                  f"{np.max(ref.v[nodes8])*MS_TO_KMH:.1f}), slack "
                  f"{spec.j_budget - r.j_reg:+.1e} s, dual {r.budget_dual:.2f}, "
                  f"iters {r.iters}, {r.return_status} ({wall/60:.1f} min)", flush=True)


# --------------------------------------------------------------- report -------
def print_report(res, inp):
    caps = tuple(inp["caps_ref"])
    print(f"=== ladder {ctx_label()} report: dT {inp['dT']*1e3:.2f} ms (R26 common, held), "
          f"second start '{SECOND_START}' ===")
    for key in ("L0", "L1", "L2", "L3"):
        flag, det = res["checks"][key]
        bad = [k for k, v in (det.items() if isinstance(det, dict) else []) if not v]
        print(f"{key}: {ok(flag)}" + (f"  failing: {bad}" if bad else ""))
    flag, det = res["checks"]["L4"]
    print(f"L4: {'n/a' if flag is None else ok(flag)}  {det}")
    for n in res["notes"]:
        print(f"    {n}")
    print("--- per set (phi km/h; S = phi_max - phi_min; R = S_4 / S_8.5) ---")
    hdr = "  set            " + "  ".join(
        f"{c:g}MJ: lap   ref  esc  sd_ms   max    min     S " for c in caps) + "    R"
    print(hdr)
    for st, row in res["rows"].items():
        cells = []
        for c in caps:
            rf = row["ref"].get(c)
            mx = row["phi"].get((c, "max"))
            mn = row["phi"].get((c, "min"))
            f = (lambda v, w=6, p=1: f"{v:{w}.{p}f}" if v is not None and np.isfinite(v)
                 else " " * (w - 3) + "n/a")
            cells.append(
                f"{f(rf['lap'] if rf else None, 7, 3)} "
                f"{(rf['start'] if rf else '-'):>5s} {'Y' if row['esc'].get(c) else 'n':>3s} "
                f"{f(row['sd'].get(c, np.nan) * 1e3, 5)} "
                f"{f(mx * MS_TO_KMH if mx else None)} {f(mn * MS_TO_KMH if mn else None)} "
                f"{f(row['S'].get(c))}")
        r = row["R"]
        r_txt = f"{r:5.2f}" if r is not None and np.isfinite(r) else "  n/a"
        print(f"  {st:<14s} " + "  ".join(cells) + f"  {r_txt}"
              + ("" if row["complete"] else "  (partial)"))
    print(f"--- best vs second-best reference over W{WINDOW}: max |dv| [km/h] (how different "
          "the 'ref2' start is) ---")
    for st, row in res["rows"].items():
        print(f"  {st:<14s} " + "  ".join(
            f"{c:g} MJ {row['dv12'][c]:6.2f}" if c in row["dv12"] else f"{c:g} MJ    n/a"
            for c in caps))
    for key, n, basis in (("attrib3", 3, "P1-P4"), ("attrib", 4, "Q1-Q3")):
        att = res[key]
        if att is None:
            print(f"--- attribution, {n} rungs: n/a (needs r26, the rungs and r27 complete)")
            continue
        labs = list(next(iter(att.values()))["single"])
        print(f"--- attribution, {n} rungs ({basis}): Delta_i = X(rung) - X(r26); "
              f"I = Delta - sum Delta_i ---")
        print("  X           r26      r27    Delta " + "".join(f"{x:>8s}" for x in labs)
              + "       I")
        for k, a in att.items():
            print(f"  {k:<8s} {a['base']:8.3f} {a['full']:8.3f} {a['total']:+7.3f} "
                  + "".join(f"{a['single'][x]:+8.3f}" for x in labs)
                  + f" {a['interaction']:+7.3f}")
    print(f"  resolution: R {RES_R:.2f}, S {RES_S_KMH:.1f} km/h, phi {RES_PHI_KMH:.1f} "
          f"km/h; a single change below it is 'below resolution'")
    gate = all(res["checks"][k][0] for k in ("L0", "L1", "L2", "L3"))
    if not suzuka_ctx():
        if CIRCUIT == "monza" and WORLD is not None:
            print_v20(res, inp, gate, monza_v20_judge)      # decisions 47-50
        print("(P1-P6, Q1-Q3 are Suzuka W8's registered predictions: not judged here; "
              "MZ4 and the v19 Monza keys follow in the two-world report)")
        return
    if WORLD is not None:
        print_v20(res, inp, gate)
    print("--- v19-registered P1-P6 / Q1-Q3 (decision 41 (b)): for comparison only, "
          "NOT a v20 verdict ---")
    for k in ("P1", "P2", "P3", "P4", "P5", "P6", "Q1", "Q2", "Q3"):
        if k not in res["preds"]:
            print(f"  {k}: n/a (rows incomplete)")
        elif not gate:
            print(f"  {k}: withheld (a correctness check failed; data above stands)")
        else:
            print(f"  {k}: {'held' if res['preds'][k] else 'did not hold'} on v20 data")


def print_v20(res, inp, gate, judge=None):
    """The v20 block for the run's world: references, top speed, C5.2.7 contact, then
    the checks and predictions of `judge` (default v20_judge: Suzuka W8, decisions
    41-45; monza_v20_judge: Monza W6, decisions 47-50)."""
    judge = judge or v20_judge
    caps = tuple(inp["caps_ref"])
    print(f"--- v20 references, world {WORLD} (K = 8 forced: "
          f"{'yes, 5 ms gate redundant' if inp.get('force_k8') else 'no'}) ---")
    print("  set            " + "  ".join(
        f"{c:g}MJ: start  v_max  QSS   dep_m  harv_m" for c in caps))
    qss = inp.get("qss_peak", {})
    for st, row in res["rows"].items():
        cells = []
        for c in caps:
            x = row["ref"].get(c)
            d = inp["sets"][st]["refs"][c].get(x["start"]) if x else None
            vm = d.get("v_max") if d else None
            b = d.get("bound") if d else None
            q = qss.get(st)
            cells.append(f"{(x['start'] if x else '-'):>6s} "
                         + (f"{vm * MS_TO_KMH:6.1f}" if vm is not None and np.isfinite(vm)
                            else "   n/a")
                         + (f" {q * MS_TO_KMH:5.1f}" if q else "   n/a")
                         + (f" {b['m_dep']:6.0f} {b['m_harv']:6.0f}" if b else
                            "    n/a    n/a"))
        print(f"  {st:<14s} " + "  ".join(cells))
    if WORLD == "slow" and suzuka_ctx():
        print("  FLAG: slow world, REFERENCE-SENSITIVE (decision 35): alternative optima "
              "+25-32 ms sit at the dT budget edge; S_8.5 and R are printed, not judged")
    elif WORLD == "slow":
        print("  FLAG: slow world, REFERENCE-SENSITIVE (cap check: two R26 8.5 MJ basins "
              "85 ms apart; K = 8, decision 48 (b)); S_8.5 and R are printed, not judged")
    checks, preds, info = judge(res, inp, WORLD)
    for k, v in checks.items():
        print(f"{k}: {'n/a' if v is None else ok(v)}" + (f"   {info[k]}" if k in info else ""))
    for k, v in preds.items():
        txt = ("n/a (rows incomplete)" if v is None else
               "withheld (a correctness check failed; data above stands)" if not gate
               else pred(v))
        print(f"{k}: {txt}" + (f"   {info[k]}" if k in info else ""))
    for k, v in info.items():                          # printed, not judged
        if k not in checks and k not in preds:
            print(f"  {k}: {v}")


def make_figures(res, inp):
    import matplotlib.pyplot as plt
    caps = tuple(inp["caps_ref"])
    rows = res["rows"]
    sets = list(rows)
    # Rule 3: ranges validated before plotting
    for st in sets:
        for c, rk in rows[st]["starts"].items():
            if not all(np.isfinite(x[1]) and 60.0 < x[1] < 140.0 for x in rk):
                raise ValueError(f"{st} {c:g} MJ: reference lap outside 60-140 s")
    # Figure A -- validation
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.8))
    for j, c in enumerate(caps):
        for i, st in enumerate(sets):
            rk = rows[st]["starts"].get(c, [])
            if not rk:
                continue
            best = rk[0][1]
            y = [(x[1] - best) * 1e3 for x in rk]
            ax[0].scatter([i + (j - 0.5) * 0.25] * len(y), y, s=18, color=f"C{j}",
                          marker="o" if j == 0 else "s",
                          label=f"{c:g} MJ" if i == 0 else None)
    ax[0].axhline(ESC_GAP_S * 1e3, ls="--", lw=0.8, color="k",
                  label=f"escalation gap {ESC_GAP_S*1e3:g} ms")
    ax[0].set_xticks(range(len(sets)), sets, rotation=30, ha="right", fontsize=8)
    ax[0].set_ylabel("reference lap - best of the set [ms]")
    ax[0].set_title("A1  reference starts per set (K = 3, or 8 if escalated)")
    ax[0].legend(fontsize=8, loc="upper left")
    w = 0.18
    k = 0
    for c in caps:
        for side in SIDES:
            g = []
            for st in sets:
                env = inp["sets"][st]["env"]
                a = env.get((c, side, "ref"))
                b = env.get((c, side, SECOND_START))
                if env_ok(a) and env_ok(b):
                    sgn = 1.0 if side == "max" else -1.0
                    g.append(sgn * (float(b["phi"]) - float(a["phi"])) * MS_TO_KMH)
                else:
                    g.append(np.nan)
            ax[1].bar(np.arange(len(sets)) + (k - 1.5) * w, g, w,
                      label=f"{c:g} MJ {side}")
            k += 1
    ax[1].axhline(RES_PHI_KMH, ls="--", lw=0.8, color="k", label=f"+{RES_PHI_KMH} km/h")
    ax[1].axhline(0.0, lw=0.6, color="k")
    ax[1].set_xticks(range(len(sets)), sets, rotation=30, ha="right", fontsize=8)
    ax[1].set_ylabel(f"'{SECOND_START}' gain over 'ref' start [km/h] (+ = more extreme)")
    ax[1].set_title("A2  second envelope start vs the first, per side")
    ax[1].legend(fontsize=7, ncol=2)
    fig.suptitle(f"Ladder validation -- {ctx_label()}, T2, ds {DS:g}, dT "
                 f"{inp['dT']*1e3:.1f} ms (R26 common)")
    fig.tight_layout()
    fa = HERE / f"ladder_{file_tag()}_validation.png"
    fig.savefig(fa, dpi=130)
    plt.close(fig)
    # Figure B -- engineering
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.8))
    att = res["attrib"] if res["attrib"] is not None else res["attrib3"]
    if att is not None:
        a = att["R"]
        steps = [("r26", a["base"], None)] + \
                [(lab, a["single"][lab], True) for lab in a["single"]] + \
                [("interaction", a["interaction"], True), ("r27", a["full"], None)]
        level = a["base"]
        for i, (lab, val, inc) in enumerate(steps):
            if inc is None:
                ax[0].bar(i, val, 0.6, color="0.45")
                ax[0].text(i, val, f"{val:.2f}", ha="center", va="bottom", fontsize=8)
            else:
                ax[0].bar(i, val, 0.6, bottom=level, color="C0" if val >= 0 else "C3")
                ax[0].text(i, level + val, f"{val:+.2f}", ha="center",
                           va="bottom" if val >= 0 else "top", fontsize=8)
                ax[0].fill_between([i - 0.3, i + 0.3], level - RES_R, level + RES_R,
                                   color="0.85", zorder=0)
                level += val
        for j, st in enumerate(BRACKETS):
            r = rows.get(st, {}).get("R")
            if r is not None:
                ax[0].plot(len(steps) - 1 + 0.35 + 0.15 * j, r, "D" if j else "^",
                           ms=7, label=f"{st} {r:.2f}")
        ax[0].set_xticks(range(len(steps)), [s[0] for s in steps], fontsize=8)
        ax[0].set_ylabel(f"R(W{WINDOW}) = S_4 / S_8.5")
        ax[0].set_title(f"B1  R26 -> R27 by rule, {len(a['single'])} rungs "
                        f"(grey: +-{RES_R:.2f} resolution)")
        ax[0].legend(fontsize=8)
    else:
        ax[0].text(0.5, 0.5, "attribution n/a (rows incomplete)", ha="center",
                   transform=ax[0].transAxes)
    w = 0.38
    for j, c in enumerate(caps):
        y = [rows[st]["S"].get(c, np.nan) for st in sets]
        ax[1].bar(np.arange(len(sets)) + (j - 0.5) * w, y, w, label=f"{c:g} MJ")
    ax[1].set_xticks(range(len(sets)), sets, rotation=30, ha="right", fontsize=8)
    ax[1].set_ylabel(f"peak-speed spread over W{WINDOW}, S [km/h]")
    ax[1].set_title("B2  near-optimal spread per rule set and recharge cap")
    top = np.nanmax([rows[st]["S"].get(c, np.nan) for st in sets for c in caps] + [1.0])
    ax[1].set_ylim(0.0, 1.25 * top)
    ax[1].legend(fontsize=8, loc="upper left", ncol=2)
    fig.suptitle(f"Ladder engineering -- {ctx_label()}: which R27 rule moves the "
                 f"energy-cap effect")
    fig.tight_layout()
    fb = HERE / f"ladder_{file_tag()}_engineering.png"
    fig.savefig(fb, dpi=130)
    plt.close(fig)
    print(f"figures: {fa.name}, {fb.name} in scripts/")


def report(sets):
    win, _ = w8_window()
    nodes8 = np.asarray(win.nodes, int)
    inp = gather(sets, nodes8, common_dt())
    res = analyse(inp)
    print_report(res, inp)
    make_figures(res, inp)
    return res, inp


# ---------------------------------------------- second circuit (decision 29g) --
def world_summary(res, inp):
    """Per-world Monza quantities (pure): R, S per cap, the high-cap reference W6 peak
    [km/h] and the high-cap reference shadow (MZ4) of every MV set present."""
    caps = tuple(inp["caps_ref"])
    hi, lo = max(caps), min(caps)
    rows = res["rows"]
    out = dict(R={}, S={}, complete={}, shadow={}, phi_hi={})
    for st in MV_SETS:
        r = rows.get(st)
        if st not in MZ_SETS and r is None:
            continue                                   # r27_a5 not in this report
        out["complete"][st] = bool(r and r["complete"] and r["R"] is not None)
        out["R"][st] = r["R"] if r else None
        out["S"][st] = dict(r["S"]) if r else {}
        x = r["ref"].get(hi) if r else None
        out["phi_hi"][st] = None if x is None else x["phi"] * MS_TO_KMH
        refs = inp["sets"].get(st, {}).get("refs", {}).get(hi, {})
        rk = r["starts"].get(hi, []) if r else []
        out["shadow"][st] = (float(refs[rk[0][0]]["shadow"]) if rk else np.nan)
    out["caps"] = (hi, lo)
    return out


def monza_preds(summ):
    """MZ1-MZ4 (registered, decision 29g; MZ4 in its v20 per-world form, decision
    40 (a)) from {world: world_summary}. Pure.
    Returns {key: True / False / None (n/a)}."""
    p = {}
    dR = {}
    for w, sm in summ.items():
        hi, lo = sm["caps"]
        if sm["complete"]["r26"] and sm["complete"]["r27"]:
            dR[w] = sm["R"]["r27"] - sm["R"]["r26"]
            p[f"MZ1[{w}]"] = dR[w] > RES_R
            p[f"MZ2[{w}]"] = (sm["S"]["r27"][lo] - sm["S"]["r26"][lo]) > RES_S_KMH
        else:
            p[f"MZ1[{w}]"] = p[f"MZ2[{w}]"] = None
        sh = [sm["shadow"][st] for st in MZ_SETS]
        if not all(np.isfinite(sh)) or w not in MZ4_V20:
            p[f"MZ4[{w}]"] = None
        elif MZ4_V20[w] == "uncapped":
            p[f"MZ4[{w}]"] = all(x <= SHADOW_EPS for x in sh)
        else:
            p[f"MZ4[{w}]"] = all(x > SHADOW_EPS for x in sh)
    p["MZ3"] = (np.sign(dR["fast"]) == np.sign(dR["slow"])
                if {"fast", "slow"} <= set(dR) else None)
    return p, dR


def monza_comparison(summ, p):
    """The v19-registered Monza keys on v20 data (decision 47 (b): for comparison only,
    NOT a v20 verdict). p: monza_preds output (MZ1-MZ3 taken from it). Pure.
    Returns {key: True (held) / False (did not hold) / None (n/a)}."""
    out = {k: p.get(k) for k in ("MZ1[fast]", "MZ1[slow]", "MZ2[fast]", "MZ2[slow]",
                                 "MZ3")}
    for w, sm in summ.items():
        lo = sm["caps"][1]
        ph = sm.get("phi_hi", {}).get("r27_a5")
        out[f"A5M1[{w}]"] = None if ph is None else ph <= A5M1_KMH
        trio = [sm["S"].get(st, {}).get(lo) for st in ("r26", "r27_a5", "r27")]
        ok3 = all(sm["complete"].get(st) for st in ("r26", "r27_a5", "r27"))
        out[f"A5M2[{w}]"] = (trio[0] < trio[1] < trio[2]
                             if ok3 and None not in trio else None)
    return out


def report_bracketed(sets):
    """Both worlds of a bracketed circuit, then MZ1-MZ4 (Monza only)."""
    global WORLD
    from stresstest.world.circuits import WORLDS
    summ = {}
    for w in WORLDS:
        WORLD = w
        print()
        res, inp = report(sets)
        summ[w] = world_summary(res, inp)
    p, dR = monza_preds(summ)
    print(f"\n=== {CIRCUIT} W{WINDOW}: R26 -> R27 across the bracket worlds ===")
    for w, sm in summ.items():
        hi, lo = sm["caps"]
        f = (lambda v: f"{v:6.2f}" if v is not None and np.isfinite(v) else "   n/a")
        print(f"  {w:5s}: R r26 {f(sm['R']['r26'])} -> r27 {f(sm['R']['r27'])}"
              f" (dR {f(dR.get(w))});  S_{lo:g} r26 {f(sm['S']['r26'].get(lo))} -> r27 "
              f"{f(sm['S']['r27'].get(lo))} km/h;  {hi:g} MJ ref shadow r26 "
              f"{sm['shadow']['r26']:.4f}, r27 {sm['shadow']['r27']:.4f} s/MJ")
    if CIRCUIT != "monza":
        print("(MZ1-MZ4 are Monza's registered predictions: not judged here)")
        return
    if "r27_a5" in summ[next(iter(summ))]["S"]:
        print("  S_4 r27_a5: " + ", ".join(
            f"{w} {sm['S']['r27_a5'].get(sm['caps'][1], np.nan):.1f} km/h"
            for w, sm in summ.items()))
    print("--- MZ4 (decision 40 (a)): v20 verdict ---")
    for k in ("MZ4[fast]", "MZ4[slow]"):
        v = p.get(k)
        print(f"{k}: {'n/a (rows incomplete)' if v is None else pred(bool(v))}")
    print("--- v19-registered MZ1-MZ3, A5M1, A5M2 (decision 47 (b)): for comparison "
          "only, NOT a v20 verdict ---")
    for k, v in monza_comparison(summ, p).items():
        print(f"  {k}: " + ("n/a (rows incomplete)" if v is None else
                            "held" if v else "did not hold") + " on v20 data")


def main():
    global CIRCUIT, WORLD, WINDOW, REFS_ONLY
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("mode", choices=("plan", "run", "report"))
    ap.add_argument("--sets", nargs="+", choices=SETS, default=None,
                    help="rule sets (default: all Suzuka sets; r26 r27 r27_a5 at Monza)")
    ap.add_argument("--circuit", default=None,
                    help="world/circuits.py key (default: Suzuka, the committed W8 run)")
    ap.add_argument("--world", default=None, help="bracket world (fast / slow)")
    ap.add_argument("--window", type=int, default=None, help="window index")
    ap.add_argument("--verbose", action="store_true", help="print the IPOPT log")
    ap.add_argument("--refs-only", action="store_true",
                    help="reference laps only, no window envelopes (Melbourne only, "
                         "decision 81 (c))")
    a = ap.parse_args()
    REFS_ONLY = a.refs_only
    if REFS_ONLY and (a.circuit or "suzuka").lower() != "melbourne":
        raise SystemExit("--refs-only is for Melbourne only (decision 81 (c))")
    if REFS_ONLY and a.mode == "report":
        raise SystemExit("--refs-only has no ladder report (it needs the window "
                         "envelopes); the references are judged by flatout_index (D-B)")
    if a.circuit not in (None, "suzuka"):
        from stresstest.world.circuits import bracket_world, get_circuit
        CIRCUIT = get_circuit(a.circuit).key
        if a.window is None:
            raise SystemExit("--window is required off Suzuka")
        WINDOW = a.window
        sets = a.sets or list(MV_SETS)            # decision 47 (b)
        if CIRCUIT == "melbourne":
            if WINDOW != MEL_WINDOW:
                raise SystemExit(f"Melbourne runs W{MEL_WINDOW} (decision 80 (a))")
            sets = a.sets or list(MEL_SETS)       # decision 75 (a)
        if a.mode == "report" and a.world is None:
            report_bracketed(sets)
            return
        bracket_world(get_circuit(CIRCUIT), a.world)    # validates the world
        WORLD = a.world
    else:
        from stresstest.world.circuits import bracket_world, get_circuit
        if a.window not in (None, 8):
            raise SystemExit("Suzuka runs W8")
        CIRCUIT, WINDOW = "suzuka", 8
        sets = a.sets or list(SETS)
        if a.mode == "report" and a.world is None:
            report_bracketed(sets)
            return
        bracket_world(get_circuit(CIRCUIT), a.world)    # validates: fast | slow
        WORLD = a.world
    if a.mode == "plan":
        plan(sets)
    elif a.mode == "run":
        run(sets, a.verbose)
    else:
        report(sets)


if __name__ == "__main__":
    main()