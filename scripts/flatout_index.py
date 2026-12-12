"""Flat-out index (D-B, hazard H2; decision 31 (a) + (b)): where a legal T2 qualifying
lap is NOT flat out, and how much lap time energy management costs, per circuit,
world and rule version.

Why. The FIA's stated aim for the 2027 power-unit changes is a more flat-out
qualifying lap. D-B tests that aim on the T2 legal bound: on the stored best-of-K
reference laps (no new solves) it measures where the lap backs off, and with one
energy-free lap per (circuit, world, set) it prices that in seconds.

Method (kernel: stresstest/hazard/flatout.py, whose docstring holds the derivation
and references):
  (a) index   every node of the best reference lap at each cap (8.5 / 4 MJ) is
              BRAKE, GRIP or power-limited (Omega_P); on Omega_P it is FLAT (force
              and deploy at the LEGAL ceiling -- a tapered cap of 0 counts as flat,
              decision 31), PART (deploy below the ceiling), SUPER (harvesting at
              full throttle) or LIFT (force below the C3 ceiling). Shares over
              Omega_P, by time (primary) and distance. Ceilings are the set's own cap
              tables: P_ice,max(v) through the solver's own b-spline, the MGU-K
              ceiling min(C5.2.8 deploy cap, C5.2.7, C5.2.11 torque cap) through
              np.interp (the solver's linear interpolants, reproduced exactly).
  (b) dT_EM   T_ref(set, cap) - T_free(set). T_free: the same OCP, the same mesh and
              starts, with the C5.2.9 window and the C5.2.10 cap set to W_RELAX =
              R_RELAX = 40 MJ. DERIVED slack bound: no lap can deploy more than the
              C5.2.7 cap for its whole duration, 375 kW x 95 s = 35.6 MJ. Shown slack
              by C3, not assumed. T is the t state (lap_time_s), not J_reg.
  Starts: K = 3 (base, pert, pert1) + the ladder escalation (ladder_w8.starts_used:
  best two > 5 ms apart or a failed start -> K = 8), for the free laps as for the
  references. Free laps land in <reference folder>/free/ds6_r40_<start>.npz.

Sets:
  Suzuka (W8 ladder sets):  index on r26, r26_l_{fuel,deploy,soc,ers}, r27, r27_a5,
                            r27_a7 (all references exist); free laps on r26, r27,
                            r27_a5, r27_a7 (dT_EM for the rungs: not in decision 31).
  Monza (fast / slow):      index and free laps on r26, r27, r27_a5.

Resolutions (flatout.py): RES_F = 2 percentage points, made effective as RES_F_eff
= max(RES_F, worst S1 over every lap read, worst free-lap ramp floor) -- the index
resolution is measured (the ramp floor term: decision 53, v20);
RES_T = 2 sqrt(2) sigma_lap = 35.2 ms (sigma_lap = dT/2 = 12.45 ms, decision 27).

Correctness (PASS / FAIL)
  C0  every lap read is feasible as read: friction use u <= 1 + 1e-4 at every node
  C0m the same at every interval midpoint, rebuilt as the kernel builds it (v20,
      decision 51; a FAIL means the rebuild is wrong, not the lap)
  C1  the Omega_P class shares sum to 1 (both weightings), every lap
  C2  removing a constraint cannot slow the lap: T_free <= T_ref(8.5) + RES_T and
      T_ref(8.5) <= T_ref(4) + RES_T, per set
  C3  every free lap is relaxed: min E > 0.5 MJ and recharge shadow < 0.001 s/MJ
  V1  structural: on every free lap SUPER = 0 and every LIFT and PART node lies
      within 2 nodes of a BRAKE / GRIP node (the ramp at a switch; v19 excused PART
      only, decision 52 excuses LIFT too). Its excused time share is the ramp floor,
      which enters RES_F_eff (decision 53)
  V2  |T_free - T_three-pass| / T_three-pass <= 2.5 % (the QSS budget R3; the same
      full-deploy policy on two transcriptions)
  S1  per lap, the largest time-share change when both tolerances are scaled x0.5
      and x2 (printed; sets RES_F_eff)
  LS  start-to-start: |f_flat^t(best) - f_flat^t(second start)| < RES_F_eff for every
      reference with a second successful start

PREDICTIONS (v19-registered; since decision 54 (b) printed for comparison only, the
v20 keys are DB1-DB5 below), judged at RES_F_eff / RES_T, per circuit and world:
  B1  f_lift^t <= RES_F_eff on EVERY reference lap. Basis: in qualifying the ICE has
      a flow limit but no per-lap energy limit, so lifting saves nothing the model
      counts; harvesting is done by SUPER with the throttle open. If it holds, the
      lift-and-coast seen in real 2026 qualifying is a T1 behaviour, not a T2 optimum.
  B2  dT_EM(r27) < dT_EM(r26) - RES_T at each cap (the FIA's stated 2027 aim). Likeliest
      miss: Monza slow at 8.5 MJ (R27 binds the cap there, R26 does not).
  B3  f_flat^t(r27) > f_flat^t(r26) + RES_F_eff at each cap.
  B4  dT_EM(r27_a5) <= dT_EM(r27) + RES_T at each cap (the taper removes deploy that
      the energy-free a5 lap loses too: it costs top speed, not energy-management time).

V1 DIAGNOSTIC (decision 31a, registered 1 Dec 2026 after the Suzuka V1 FAIL, before
the diagnostic run): the kernel enforces grip at interval MIDPOINTS as well as nodes,
the classifier tests nodes only.
  D1  every LIFT node of every free lap lies within N_RAMP nodes of a BRAKE / GRIP node,
      or next to a midpoint with friction use >= 1 - tol_g.
  Stop rule: one diag run. D1 holds -> V1 FAIL recorded as a check-design flaw (node-
  only grip test), lift shares reported as a floor, registered verdicts unchanged.
  D1 fails -> the free-lap lift is recorded as unexplained.

DECISION 31b (after the first Monza run, before any re-solve): all 8
protocol starts of the R26 energy-free lap failed (Maximum_Iterations_Exceeded) in BOTH
Monza worlds; r27 / r27_a5 free laps solved in 1-3 min, Suzuka's in ~2 min. Failed
files are kept as the record.
  H31b (inferred mechanism): with unlimited energy the R26 optimum sits on the steep
       last C5.2.8 segment (6900 - 20 v, 340 -> 345 km/h; linear-table kinks at 340 and
       345) along Monza's long straights, a non-smooth region the NLP cycles in. r27_a5
       escapes (its ICE alone passes 345, A5M1), the capped references ration energy.
  Fix (b): ONE attempt per world, K = 3 starts warm-started from the R26 8.5 MJ
       best reference (feasible for the relaxed problem; E shifted so E(0) = W_RELAX):
       'wref' (as given), 'wpert', 'wpert1' (the registered +-2 % perturbation, seeds as
       'pert' / 'pert1'); mesh_convergence.solve_one(warm_src=...), the 'cont' path:
       one stage at the nominal eps. No escalation. A start only seeds the solve, so
       dT_EM stays comparable; the departure from the start protocol is disclosed.
  Stop rule: if all three fail, outcome (a) is recorded: B2 not judged at Monza,
       dT_EM there for r27 / r27_a5 only. No further tuning.
  H31b test (judged by diag, registered now): the share of free-lap DISTANCE at
       340 <= v < 345 km/h is >= 5 % on the warm-started R26 Monza free lap (each
       world) and <= 1 % on every Suzuka free lap.

RUN RECORD -- v19 BASELINE (run 30 Nov - 1 Dec 2026).
These runs used the v19 world: R26 qualifying on the Overtake-NOT-active C5.2.8 i curve
(A2, since withdrawn: Qualifying is an LTCS, B4 / B4.3, so B7.2.2 a + B7.2.3 b i make
Overtake active and R26 quali runs on C5.2.8 ii) and NTM 44 kg. A2 also entered every
drag fit (make_closures), so the v20 re-baseline (decision 32 (b)) re-fits the world and
re-runs every set. Nothing below is quoted as a result; it is kept as the record.

Suzuka (nominal world). Time shares over Omega_P; dT_EM in s.
  set           cap   lap [s]  flat   part   super  lift   dT_EM
  r26           8.5   92.992   0.438  0.300  0.262  0.000  1.650
  r26           4     94.865   0.216  0.645  0.137  0.002  3.523
  r26_l_fuel    8.5   92.463   0.464  0.282  0.251  0.002    -
  r26_l_fuel    4     94.236   0.226  0.630  0.145  0.000    -
  r26_l_deploy  8.5   93.253   0.468  0.279  0.250  0.002    -
  r26_l_deploy  4     95.001   0.260  0.591  0.146  0.003    -
  r26_l_soc     8.5   92.799   0.472  0.276  0.248  0.004    -
  r26_l_soc     4     94.576   0.235  0.610  0.153  0.002    -
  r26_l_ers     8.5   92.854   0.419  0.331  0.250  0.000    -
  r26_l_ers     4     94.802   0.182  0.673  0.143  0.002    -
  r27           8.5   92.528   0.515  0.255  0.230  0.000  1.139
  r27           4     94.131   0.296  0.558  0.145  0.000  2.741
  r27_a5        8.5   92.589   0.568  0.223  0.209  0.000  0.899
  r27_a5        4     94.130   0.305  0.549  0.145  0.000  2.440
  r27_a7        8.5   92.020   0.376  0.370  0.252  0.002  2.108
  r27_a7        4     93.910   0.201  0.657  0.142  0.000  3.999
  Free laps (K = 3, identical, no escalation): r26 91.342, r27 91.389, r27_a5 91.690,
  r27_a7 89.911 s; min E 6.3-14.0 MJ, shadow 0; three-pass deviation 0.48-0.49 %.
  f_flat attribution: 8.5 MJ Delta +0.077 = fuel +0.027, deploy +0.031, soc +0.035,
  ers -0.019, I +0.003; 4 MJ Delta +0.080 = fuel +0.010, deploy +0.044, soc +0.019,
  ers -0.034, I +0.042.
  C0 C1 C2 C3 PASS. V1 FAIL. V2 PASS. S1 worst 1.91 pp -> RES_F_eff 2.00 pp. LS PASS
  (worst 1.82 pp). B1 PASS (worst lift 0.37 %). B2 PASS both caps (1.650 -> 1.139,
  3.523 -> 2.741 s). B3 PASS both caps (0.438 -> 0.515, 0.216 -> 0.296). B4 PASS both
  caps (0.899 vs 1.139, 2.440 vs 2.741 s).

Monza (bracket worlds).
  world set     cap   lap [s]  flat   part   super  lift   dT_EM
  fast  r26     8.5   74.203   0.682  0.102  0.213  0.003  0.850
  fast  r26     4     74.620   0.405  0.436  0.157  0.003  1.267
  fast  r27     8.5   72.685   0.614  0.136  0.250  0.000  1.770
  fast  r27     4     73.803   0.330  0.514  0.153  0.003  2.888
  fast  r27_a5  8.5   73.927   0.792  0.047  0.159  0.003  0.417
  fast  r27_a5  4     73.968   0.762  0.081  0.153  0.003  0.458
  slow  r26     8.5   79.020   0.697  0.109  0.194  0.000  0.892
  slow  r26     4     80.022   0.309  0.570  0.121  0.000  1.894
  slow  r27     8.5   77.757   0.618  0.147  0.230  0.004  1.370
  slow  r27     4     79.195   0.330  0.551  0.119  0.000  2.809
  slow  r27_a5  8.5   78.720   0.779  0.071  0.151  0.000  0.389
  slow  r27_a5  4     79.243   0.472  0.413  0.116  0.000  0.912
  Free laps: R26 protocol starts 8/8 Maximum_Iterations_Exceeded in both worlds (files
  kept); decision 31b warm starts 3/3 identical in both worlds, ~1 min each: fast
  73.353, slow 78.129 s. r27 70.915 / 76.387 s. r27_a5 73.510 / 78.331 s (fast
  escalated; 5 of its 8 starts ended at eps 1.8, not comparable, best nominal 73.510).
  Min E >= 17.1 MJ, shadow 0; three-pass deviation 0.38-0.42 %.
  C0 C1 C2 C3 PASS. V1 FAIL. V2 PASS. S1 worst 1.96 / 1.03 pp -> RES_F_eff 2.00 pp.
  LS PASS (worst 0.50 / 0.91 pp). B1 PASS both worlds (worst lift 0.38 %).
  B2 PREDICTION MISSED in all four (fast 0.850 -> 1.770, 1.267 -> 2.888; slow
  0.892 -> 1.370, 1.894 -> 2.809 s). B3 PREDICTION MISSED fast both caps (0.682 ->
  0.614, 0.405 -> 0.330) and slow 8.5 MJ (0.697 -> 0.618); PASS slow 4 MJ (0.309 ->
  0.330, +2.1 pp against 2.0). B4 PASS in all four (a5 0.417 / 0.458 / 0.389 / 0.912 s).

V1 diagnostic. D1 PASS at Suzuka and in both Monza worlds: every free-lap LIFT node is
1-2 nodes from a BRAKE / GRIP node. Suzuka: corner exits held by grip at the next
MIDPOINT (u_mid 1.0004-1.0109). Monza: the pre-brake ramp at 342-345 km/h (F_x / F_avail
0.98-0.99). V1 is recorded as FAIL and as mis-designed: the grip test is node-only and
ramp_ok excuses PART but not LIFT next to an edge. Lift is therefore a numerical floor
(<= 0.38 % of power-limited time), not throttle. H31b: Monza PASS (R26 free laps 38.83 /
28.71 % of distance at 340-345 km/h); Suzuka PREDICTION MISSED (r27_a7 5.10 %; r26,
r27, r27_a5 0.00 %). The mechanism is not established: the slow a5 free lap spent
31.84 % in the band and solved in 1.8-3.2 min, while fast a5 (13.26 %) reached the
nominal eps on only 3 of 8 starts. Band time goes with difficulty but does not explain it.

Reading (v19 world only). R27 made Suzuka qualifying more flat-out (energy management
0.5-0.8 s cheaper) but Monza less (0.5-1.6 s dearer), while the R26-shaped taper
(r27_a5) was the most flat-out set at both. On the T2 optimum, backing off was part-
deploy and super-clip (14-26 % of power-limited time), never lift. A tapered cap of 0
counts as flat (decision 31), so a5's flat share includes speed-capped running.
Whether these readings survive the corrected R26 curve, the re-fitted drag and NTM
46 kg is a v20 question.

V20 CLASSIFIER FIXES (decisions 51-53, registered before the run). The v19 V1 FAIL
was a check-design flaw (V1 diagnostic below). A further flaw found on re-reading:
the v19 diag rebuilt the midpoint speed as the chord (v_k + v_k+1)/2, while the
kernel uses the Hermite-Simpson cubic, so its u_mid 1.0004-1.0109 were not the
kernel's midpoint state. Derivations: flatout.py docstring, item 5.
  Decision 51 (a)  classify(): node k is also GRIP when its DOWNSTREAM midpoint k has
                   u_m >= 1 - tol_g (v_m from the kernel's cubic, F_xm the stored
                   midpoint force, kappa / theta averaged). diag uses the same rebuild.
  Decision 52 (a)  ramp_ok(): LIFT within N_RAMP nodes of a BRAKE / GRIP node is
                   excused as PART is; SUPER never. V1 on free laps only; B1 keeps the
                   raw reference LIFT share.
  Decision 53 (c)  RES_F_eff = max(RES_F, worst S1, worst free-lap ramp floor).
  Check
    C0m  every midpoint of every lap read: u_m <= 1 + 1e-4.
  Predictions (v20 best references; node-only classifier vs decision 51)
    D51-1  |change| of every Omega_P time share <= 2 pp (RES_F, the lower bound of
           RES_F_eff; diag computes no S1) on every reference. Basis: the fix adds at
           most one node per grip arc, at its downstream edge; v19 LIFT <= 0.38 %.
    D51-2  Suzuka: f_lift^t <= 0.1 % on every reference (both worlds). Basis: the v19
           Suzuka lifts were corner exits held by grip at the next midpoint. Monza
           keeps some LIFT (the pre-brake ramp, decision 52's case): printed, not
           judged.
  Predictions (v20 free laps, under 51 + 52)
    D52-1  V1 PASS on every free lap. Basis: v19 D1 (every LIFT node 1-2 nodes from an
           edge). Likeliest miss: r26 (v20 cap 7100 - 20 v, 337.5 -> 355 km/h, steep
           across Monza's whole top-speed band).
    D52-2  at every LIFT node whose nearest downstream edge is BRAKE, the downstream
           midpoint deploys at its own cap: P_km >= cap(v_m) - tol_p(v_m). Basis
           (inferred): the brake node's v' << 0 lifts v_m by (h/8)(v'_k - v'_k+1);
           on a steep cap a higher v_m lowers the midpoint cap and node force is
           given up to hold P_km on it.
    D52-3  no r27 free lap has a pre-brake LIFT node. Basis: r27's ceiling is flat
           (300 kW) there, so v_m does not move the cap. The falsifying test of D52-2.
  Stop rules
    C0m FAIL -> the rebuild is a code bug: fix it and re-check; tol_g and the rule
    are not changed. D51-1 / D51-2 missed -> recorded; both classifiers' shares
    printed side by side; no retuning. D52-2 / D52-3 missed -> mechanism recorded as
    unexplained; rule 52 (a) stands (it does not rest on the mechanism). V1 FAIL on
    an interior LIFT or any SUPER -> recorded as a finding (throttle backed off on an
    energy-free lap), its own registered diagnostic as decision 46; no rule change.
  The v20 diag replaces D1 and H31b (v19 diagnostics; their verdicts stand below).

RUN RECORD -- v20 classifier diag (decisions 51-53). Read-only, on the v20 best
references (no v20 free laps yet). Logs: data\\flatout_suzuka_diag_v20.txt,
data\\flatout_monza_diag_v20.txt.
  world        refs  max midpoint u  worst |d share| [pp]   f_lift^t node-only -> d51
  suzuka fast   16   1.00000         0.80 (r27 8.5 MJ)      <= 0.44 %  -> 0.000 % all
  suzuka slow   16   1.00000         0.75 (r27_a5 8.5 MJ)   <= 0.52 %  -> 0.000 % all
  monza fast     6   1.00000         0.32                   <= 0.32 %  -> 0.000 % all
  monza slow     6   1.00000         0.45 (r26 8.5 MJ)      <= 0.26 %  -> 0.000 % all
  C0m PASS (44 laps). D51-1 PASS (worst 0.80 pp vs 2). D51-2 PASS both Suzuka worlds
  (0.000 %). D52-1..3 not judged (no free laps).
  Unjudged expectation MISSED: "Monza keeps some LIFT" did not hold on the
  references -- every reference LIFT node, at both circuits, was a node whose
  downstream midpoint sits on the friction circle. The v19 Monza pre-brake LIFT was
  seen on FREE laps; whether it remains there is D52's test.
  Readings: (1) the kernel's midpoint grip is exactly active (u_m = 1.00000), so the
  v19 diag's u_mid 1.0004-1.0109 were the chord rebuild, not the lap. (2) Reference
  LIFT under the node-only classifier (<= 0.52 % of power-limited time) was
  entirely this classifier artefact; on the v20 references the T2 optimum never
  lifts. (3) Nodes that leave Omega_P for GRIP renormalise every share; f_flat
  never falls (+0.00 to +0.80 pp on every reference). (4) Suzuka slow
  4 MJ: r27 and r27_a5 shares agree to 1e-4 (the lap tops out below the a5 taper,
  290 km/h), consistent with the Step 5 slow-world records.

V20 PREDICTIONS (decision 54 (b), registered before the free-lap run). New keys per
circuit and world from v20 bases; the v19 B1-B4 are printed "for comparison only".
  Measured, not predicted (the reference-side index was already printed by the v20
  diag above, so it cannot be predicted):
    DB1  f_lift^t on every best reference (diag: 0.000 % on all 44).
    DB3  f_flat^t r26 -> r27 per cap; a change within RES_F_eff is flagged "below
         resolution" (diag: Monza fast 8.5 MJ +0.5 pp).
  Basis for the dT_EM keys: a data-only estimate, no solve. The three-pass lap (full
  deploy, energy ignored; setup line of every diag set) stands in for T_free. In v19
  |T_free - T_3p| / T_3p was nearly set-independent (Suzuka 0.48-0.49 %, Monza
  0.38-0.42 %), so it cancels in a difference of two sets:
    dT_EM(X) - dT_EM(Y) ~ [T_ref(X) - T_ref(Y)] - [T_3p(X) - T_3p(Y)]
  error budget 0.04 % x T_3p = 29-37 ms (the v19 spread across sets). T_ref: the best
  references of the Step 5 ladder reports (Suzuka: ladder_suzuka_report2, run 2).
  Estimates [s], 8.5 / 4 MJ (DB_EST):
    circuit world   DB2 r27-r26      DB4 a5-r27       DB5 a7-r27     error
    suzuka  fast    -0.458 / -0.832  -0.273 / -0.602  +0.740 / +1.069  36 ms
    suzuka  slow    -1.190 / -1.553  -0.054 / -0.061  +1.115 / +1.398  37 ms
    monza   fast    +0.375 / +0.695  -1.325 / -2.410      -            29 ms
    monza   slow    -1.328 / -1.579  -0.824 / -1.116      -            32 ms
  Predictions (each cap, margin RES_T = 35.2 ms):
    DB2[w]  Suzuka fast, Suzuka slow, Monza slow: dT_EM(r27) < dT_EM(r26) - RES_T.
            Monza fast REVERSED: dT_EM(r27) > dT_EM(r26) + RES_T (the drag bracket
            splits the sign at Monza). Likeliest miss: Monza fast 8.5 MJ (the R26
            free lap needs a warm start there, decision 31b; the cancellation is
            least certain).
    DB4[w]  dT_EM(r27_a5) < dT_EM(r27) - RES_T. Likeliest miss: Suzuka slow, both
            caps (estimate 54-61 ms against 35 ms with a 37 ms error budget: close to
            a coin-flip; the energy-starved reference barely reaches the a5 taper,
            the free lap pays it).
    DB5[suzuka, w]  dT_EM(r27_a7) > dT_EM(r27) + RES_T (375 kW: more deploy power,
            more energy to ration).
  Printed, not judged: the free-lap deviation from the three-pass per set (V2 line),
  i.e. the measured error budget of the basis.
  Stop rule: misses are recorded with the estimate printed beside the verdict; the
  thresholds and the basis are not changed after the free laps are solved.

DECISION 55 (b) (registered before the free-lap run): the R26 Monza free laps run the
three protocol starts (base, pert, pert1) once, without escalation; only if all three
fail do the three decision-31b warm starts run (from the R26 8.5 MJ best reference,
E shifted to W_RELAX), once each, no further tuning. If one protocol start solves, R26
is solved like every other set (no departure to disclose).
  P55  the three R26 protocol starts fail in at least one Monza world. Basis: v19,
       16 of 16 protocol starts failed (Maximum_Iterations_Exceeded) on a curve with
       a steep 340-345 km/h segment (H31b, inferred, not established); the v20 R26
       curve keeps a sloped stretch (7100 - 20 v, 337.5 -> 355 km/h) that an
       energy-free Monza lap rides along the straights.
  Stop rule: P55 judged once; if the warm starts also fail in a world, decision 31b
  outcome (a) applies there: DB2 not judged for that world.

RUN RECORD -- v20 D-B run 1 (free laps + report). Logs: data\\flatout_{suzuka,monza}_
{fast,slow}_run_v20.txt, data\\flatout_{suzuka,monza}_report_v20.txt,
data\\flatout_monza_diag2_v20.txt.
  Free laps (best, three-pass dev): Suzuka fast r26 88.972 (0.52 %), r27 89.219
  (0.51 %), r27_a7 87.855 (0.53 %), r27_a5 ALL 8 STARTS FAILED (29-53 min each).
  Suzuka slow r26 92.531 (0.46 %), r27 93.218 (0.45 %), r27_a5 93.279 (0.45 %), r27_a7
  91.633 (0.47 %). Monza fast r26 72.418 wpert (0.39 %), r27 70.943 (0.42 %), r27_a5
  73.529 (0.39 %; escalated, pert1 and pert5 FAILED, pert3 only at eps 1.8). Monza
  slow r26 78.903 (0.37 %), r27 79.386 (0.37 %), r27_a5 80.501 (0.36 %).
  CODE FLAW found in run 1: ranked_laps read the references with the K = 3 + 5 ms gate
  and no extra starts in every world, i.e. before decisions 42 (c) / 48 (b) (K = 8
  forced, slow worlds) and 46 / 49 (wref). Fast worlds unaffected; the slow-world
  index and dT_EM used non-certified references (e.g. Suzuka slow r27 8.5 MJ pert1
  94.825 for wref 94.779; Monza slow r26 4 MJ 84.302 for 84.261). Fixed: ref_ranked()
  uses ladder_w8.ref_starts / force_k8. Run 1's slow-world numbers are kept below as
  read; report 2 (no solves) re-reads the certified references.
  Verdicts, run 1 (as read): C0, C0m, C1, C2, C3 PASS all four worlds; V2 PASS (0.36-
  0.53 %). V1 FAIL Suzuka fast (r26: 1 node not excused) and Monza fast (r26: 7,
  r27_a5: 1); PASS both slow worlds. LS PASS except Suzuka slow FAIL (3.43 pp, r26 8.5
  MJ: on the non-certified references). RES_F_eff 2.21 pp Suzuka fast (S1), else 2.00.
  P55 PASS (Monza fast: the 3 R26 protocol starts reached Solve_Succeeded only at eps
  1.8, never nominal, 37-51 min each, so none counted; warm starts solved in 1.4-12.8
  min, lap 72.418 vs 72.457 at eps 1.8. Monza slow: protocol solved).
  DB2 PASS all 8 cells: Suzuka fast -0.461 / -0.834, Suzuka slow -1.150 / -1.587
  (run 1 refs), Monza fast +0.387 / +0.707, Monza slow -1.331 / -1.623 (run 1 refs).
  DB4 PASS 6 cells (Monza fast -1.337 / -2.421, Monza slow -0.820 / -1.120, Suzuka slow
  -0.100 / -0.061 on run 1 refs); Suzuka fast not judged (no a5 free lap). DB5 PASS
  4 cells (+0.750 / +1.078 fast, +1.166 / +1.415 slow). DB1 0.000 % everywhere; DB3 as
  the diag record. Diag2, Monza: D52-1 MISSED (fast: r26 FAIL, r27_a5 FAIL; slow PASS);
  D52-2 PASS (2 of 2 pre-brake LIFT nodes on their midpoint cap: Monza fast r26 wpert,
  353.3 / 352.9 km/h, F_x/F_avail 0.55 / 0.13, P_km = cap 36.8 / 47.4 kW, right at the
  R26 355 km/h cut-off); D52-3 PASS. Suzuka D52 pending (diag on the fixed code).
  Readings: (1) the three-pass basis matched the free-lap dT_EM gaps within 12 ms on
  the fast-world (certified) references: DB2 / DB4 / DB5 test the cancellation as
  much as the physics -- disclose at Step 6. (2) R27 lowers energy-management time
  everywhere except Monza fast, where it raises it (+0.39 / +0.71 s): the sign at
  Monza follows the drag bracket. (3) Convergence trouble sits where an energy-free
  lap rides a SLOPED deploy cap along the straights, fast worlds only: R26 at Monza
  (337.5 -> 355 km/h), r27_a5 at Monza and Suzuka (300 -> 345 km/h). A third case
  for H31b; still inferred, not established.

DECISION 56 (b) (registered before the run): the Suzuka fast r27_a5 free lap gets the
decision 55 fallback -- its K = 3 protocol starts failed in run 1, so the three
decision-31b warm starts (wref, wpert, wpert1) run once each from the r27_a5 8.5 MJ
best reference, no tuning. WARM_SETS gains suzuka r27_a5; the slow world is unchanged
(its protocol solved). DB4[suzuka fast] is then judged against its registered
estimates (-0.273 / -0.602), unchanged.
  W56  at least one warm start solves at nominal eps, lap 89.84 +- 0.050 s. Basis:
       three-pass 90.314 s x (1 - 0.52 %), the V2 deviation of the other Suzuka fast
       free laps (0.51-0.53 %).
  Stop rule: if all three fail, outcome (a): DB4[suzuka fast] not judged, disclosed
  with the 8 + 3 failures. No further starts.

DECISION 57 (a) (registered before the run): a read-only diagnostic of the V1
failures. Run 1 showed that the Monza fast non-excused nodes are NOT LIFT (r26: 7
non-excused, its only 2 LIFT nodes both excused; r27_a5: 1 non-excused, 0 LIFT), so the
decision 52 stop rule (interior LIFT or SUPER) did not foresee them. diag now lists
every node ramp_ok does not excuse on each free lap: class, s, v, P_k against its
ceiling, the gap in units of tol_p, F_x / F_avail, the distance to the nearest edge,
d cap / dv, and whether v lies on the set's sloped cap stretch (SLOPE_BAND_KMH).
  P57-1  every non-excused node is PART (none SUPER).
  P57-2  every non-excused node lies on its set's sloped cap stretch (R26 337.5-355
         km/h; r27_a5 300-345 km/h). Basis (inferred): on an energy-free lap still
         accelerating along a straight the cap falls node by node (R26 20 kW per km/h,
         a5 5 kW per km/h); the regulariser penalises P_k jumps, so deploy trails just
         below the falling cap and reads as PART. The same sloped stretches are where
         the free laps failed to converge (run 1 reading 3).
  Judged over every free lap of a context (both circuits, both worlds; a context with
  no non-excused node prints n/a). Stop rule: the finding is recorded; any change to V1
  or to the classifier is a separate decision taken after this measurement.

RUN RECORD -- v20 D-B run 2 (decision 56 warm starts; report 2 and diag on the fixed
reference reader; decision 57 diagnostic). Logs: data\\flatout_suzuka_fast_run2_v20.txt,
data\\flatout_{suzuka,monza}_report2_v20.txt, data\\flatout_suzuka_diag3_v20.txt (diag4
identical), data\\flatout_monza_diag4_v20.txt.
  W56 PREDICTION MISSED: the three r27_a5 warm starts (from pert1, 90.375 s) FAILED
  after 32.9 / 36.7 / 45.3 min. Stop rule: decision 56 outcome (a) -- DB4[suzuka fast]
  NOT JUDGED (8 protocol/escalation + 3 warm starts failed). Disclose.
  Report 2, certified references. Fast worlds identical to run 1 (unaffected). Slow:
    Suzuka slow  DB2 -1.196 / -1.560 (estimate -1.190 / -1.553), DB4 -0.054 / -0.061
                 (estimate -0.054 / -0.061; the coin-flip cell passes by 19 ms at 8.5),
                 DB5 +1.124 / +1.407 (+1.115 / +1.398); DB3 +13.7 / +9.4 pp (run 1 and
                 the diag record: +10.0 / +8.6 on non-certified references). LS FAIL
                 6.85 pp (r26_l_deploy 8.5 MJ; r27 3.67, r26 3.43, r27_a7 2.28): the
                 slow 8.5 MJ reference sensitivity already flagged (decision 35);
                 DB3[8.5] +13.7 pp stays ~2x the sum of the r26 and r27 LS. S1 1.96 pp,
                 RES_F_eff 2.00 pp.
    Monza slow   DB2 -1.331 / -1.582 (estimate -1.328 / -1.579), DB4 -0.827 / -1.120
                 (-0.824 / -1.116); LS PASS 0.62 pp; S1 0.91 pp.
  Every DB verdict of run 1 holds: DB2 PASS 8 of 8, DB4 PASS 6 of 6 judged (Suzuka fast
  not judged), DB5 PASS 4 of 4. Estimate error on certified references: <= 12 ms fast
  worlds, <= 9 ms slow worlds.
  Diag on certified references: D51-1 PASS (worst 0.80 / 0.75 Suzuka, 0.32 / 0.45 Monza
  pp), D51-2 PASS (0.000 %), C0m PASS. D52-1 MISSED in both fast worlds (Suzuka r26;
  Monza r26, r27_a5), PASS both slow. D52-2 MISSED at Suzuka fast (4 of 6 on cap; the
  2 misses, k 99 and 811, are the LAST node before braking: their downstream midpoint
  is already in the brake onset, u_m 0.97 / 0.56, v_m on a higher, slack part of the
  cap), PASS at Monza fast (2 of 2). D52-3 PASS everywhere.
  Decision 57: P57-1 PASS everywhere (9 of 9 non-excused nodes PART, F_x / F_avail
  1.0000, 59-73 nodes from any edge). P57-2 MISSED at Monza fast (5 of 8 in the REG
  band), PASS at Suzuka fast (1 of 1). Reading: all 9 sit within 1 km/h of a cap
  KNEE (R26 336.9-338.2 km/h about 337.5; r27_a5 300.6 about 300), 1.09-2.12 x tol_p
  short of the ceiling, in pairs on Monza's straights. The 3 "off-band" nodes sit on
  the slope as implemented: the cap table step is 0.2381 m/s (0.857 km/h), the knee
  lies between grid points 336.86 and 337.71 km/h, and linear interpolation starts
  the fall at 336.86 (ceiling 349.8 kW at 336.9, 348.8 at 337.1). The kernel
  interpolates the deploy cap linearly on the same table (collocation, "linear"), so
  the gap is not an interpolant mismatch: the solution rounds the corner of the cap
  (regulariser vs a kink), at full throttle -- an artefact, not energy management.
  Also measured: the basis of P57-2 (deploy trailing DOWN the slope) was wrong in
  where it placed the nodes; they sit at the knee only.

DECISION 58 (a): V1 stays as registered (FAIL in both fast worlds, recorded), and the
report prints the time share of Omega_P held by the nodes V1 does not excuse
(bad_share), against RES_F_eff, so the knee artefact is disclosed with its size. No
knee rule (it would pass these laps by construction) and no kernel change. Report 3
(no solves) prints the share.

RUN RECORD -- v20 D-B report 3 (decision 58 print; no solves). Logs:
data\\flatout_{suzuka,monza}_report3_v20.txt. Every verdict and number as report 2.
  V1 not-excused time share: Monza fast r26 0.74 %, r27_a5 0.12 %; Suzuka fast r26
  0.12 %; 0.00 % on every other free lap. Worst 0.74 pp against RES_F_eff 2.00 pp
  (Monza fast) and 0.12 pp against 2.21 pp (Suzuka fast): the knee artefact behind the
  V1 FAILs is below the index resolution everywhere.
  Engineering figures (flatout_{suzuka,monza}_{fast,slow}_engineering.png) checked
  against the reports: B1 shares and B2 dT_EM agree to the printed digits; no LIFT
  share is visible anywhere (DB1). Readable at a glance: the r27 dT_EM bar sits below
  r26 in every world except Monza fast; the a5 bars are the lowest in both Monza
  worlds. For Step 6: Suzuka fast shows no r27_a5 bar without saying why (no free
  lap; DB4 not judged) -- annotate it in the Step 6 figure.
Step 5.3 (D-B) CLOSED. Carry into Step 6: DB4[suzuka fast] not judged (11 failed
starts); V1 FAIL in both fast worlds (cap-knee PART artefact, <= 0.74 pp); the DB keys
tested the three-pass cancellation as much as the physics; Suzuka slow LS FAIL (the
known slow 8.5 MJ reference sensitivity); fast-world convergence trouble on sloped /
kinked caps (R26 Monza, r27_a5 both circuits).

Figures, in scripts/:
  flatout_<tag>_validation.png   A1 free-lap class shares (V1: all FLAT but the ramp
                                 floor); A2 per reference S1 and start-to-start |df|
                                 against RES_F
  flatout_<tag>_engineering.png  B1 time shares FLAT / PART / SUPER / LIFT per set and
                                 cap; B2 dT_EM per set and cap with the RES_T band
  <tag> = suzuka, or <circuit>_<world>.

Modes (repo root):
  plan    list pending free solves (no solve)
  run     solve the pending free laps, resumable (one .npz per solve; a failed solve
          is recorded, not retried); one terminal per world
  diag    read-only classifier diagnostic (v20: C0m, D51-1, D51-2 on the best
          references; D52-1..3 on the free laps once they exist): every LIFT node with
          its friction use at the node and both Hermite midpoints, its downstream
          edge, and the downstream midpoint's P_km against cap(v_m). v19 diag judged
          D1 / H31b (chord midpoints).
  report  judge C0-C3, V1, V2, S1, LS, B1-B4, print the tables, draw the figures.
          Rebuilds each set's world and cap tables (mc.setup), ~1 min per set.
  .venv\\Scripts\\python scripts\\flatout_index.py plan
  (v19 commands below; since v20 Suzuka needs --world fast | slow as well, and its
  files are tagged suzuka_<world>)
  .venv\\Scripts\\python -u scripts\\flatout_index.py run > data\\flatout_suzuka_run.txt 2>&1
  .venv\\Scripts\\python -u scripts\\flatout_index.py run --circuit monza --world fast > data\\flatout_monza_fast_run.txt 2>&1
  .venv\\Scripts\\python -u scripts\\flatout_index.py run --circuit monza --world slow > data\\flatout_monza_slow_run.txt 2>&1
  .venv\\Scripts\\python scripts\\flatout_index.py diag > data\\flatout_suzuka_diag.txt 2>&1
  .venv\\Scripts\\python scripts\\flatout_index.py report > data\\flatout_suzuka_report.txt 2>&1
  .venv\\Scripts\\python scripts\\flatout_index.py report --circuit monza > data\\flatout_monza_report.txt 2>&1
"""
import argparse
import inspect
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from stresstest.hazard import flatout as fo  # noqa: E402

# ---------------------------------------------------------------- protocol ----
DS = 6.0
CAPS = (8.5, 4.0)                 # Suzuka / Monza (rulebook key sweep)


def caps():
    """C5.2.10 caps of the active circuit (decision 79 (a')): the registry's own
    recharge_caps_mj where set (Melbourne 7 MJ), else CAPS."""
    from stresstest.world.circuits import get_circuit
    own = get_circuit(CIRCUIT).recharge_caps_mj
    return CAPS if own is None else tuple(float(c) for c in own)
W_RELAX = R_RELAX = 40.0          # MJ, DERIVED slack bound (docstring)
U_FEAS = 1e-4                     # C0 friction-use feasibility margin
E_MARGIN_MJ, SHADOW_EPS = 0.5, 1e-3   # C3
N_RAMP = 2                        # V1 ramp width [nodes]
QSS_BUDGET = 0.025                # V2 (R3)
SUZUKA_INDEX = ("r26", "r26_l_fuel", "r26_l_deploy", "r26_l_soc", "r26_l_ers", "r27",
                "r27_a5", "r27_a7")
SUZUKA_FREE = ("r26", "r27", "r27_a5", "r27_a7")
SUZUKA_RUNGS = ("r26_l_fuel", "r26_l_deploy", "r26_l_soc", "r26_l_ers")
MONZA_SETS = ("r26", "r27", "r27_a5")
CLASSES_P = ("flat", "part", "super", "lift")
# decisions 31b / 55 (b) / 56 (b): the warm-start FALLBACK sets (protocol K = 3 once,
# then the decision-31b warm starts only if all three failed)
WARM_SETS = {"monza": ("r26",), "suzuka": ("r27_a5",)}
W56_LAP_S = 89.84      # W56: three-pass 90.314 s x (1 - 0.52 %), the Suzuka fast V2 dev
W56_TOL_S = 0.050
# decision 57 (a), P57-2: the sloped stretch of each set's quali deploy cap [km/h]
# (REG: R26 C5.2.8 ii 7100 - 20 v clipped by C5.2.7 350 kW -> 337.5 to 355; r27_a5
# rulebook file 1800 - 5 v from 300 to 0 at 345). A set not listed has no sloped
# stretch, so a non-excused node there misses P57-2.
SLOPE_BAND_KMH = {"r26": (337.5, 355.0), "r27_a5": (300.0, 345.0)}
DV_SLOPE_MS = 0.1      # central difference for d cap / dv (diagnostic print only)
WARM_STARTS = ("wref", "wpert", "wpert1")
WARM_CAP = 8.5                    # MJ: the reference the warm start is taken from
D51_MAX_DSHARE = 0.02             # D51-1: = RES_F (2 pp)
D51_SUZUKA_LIFT_MAX = 0.001       # D51-2: f_lift^t <= 0.1 %
# decision 54 (b): registered sign of DB2 = dT_EM(r27) - dT_EM(r26) per (circuit, world)
DB2_SIGN = {("suzuka", "fast"): -1, ("suzuka", "slow"): -1,
            ("monza", "fast"): +1, ("monza", "slow"): -1}
# registered basis estimates [s] per cap: (DB2 r27-r26, DB4 a5-r27, DB5 a7-r27 or None)
DB_EST = {("suzuka", "fast"): {8.5: (-0.458, -0.273, 0.740), 4.0: (-0.832, -0.602, 1.069)},
          ("suzuka", "slow"): {8.5: (-1.190, -0.054, 1.115), 4.0: (-1.553, -0.061, 1.398)},
          ("monza", "fast"): {8.5: (0.375, -1.325, None), 4.0: (0.695, -2.410, None)},
          ("monza", "slow"): {8.5: (-1.328, -0.824, None), 4.0: (-1.579, -1.116, None)}}
CIRCUIT = "suzuka"                # v20: every circuit runs in bracket worlds
WORLD = None                      # set by main(): fast | slow


def ok(flag):
    return "PASS" if flag else "FAIL"


def pred(flag):
    return "PASS" if flag else "PREDICTION MISSED (recorded)"


def suzuka_ctx():
    """Suzuka: the full index set list, the rung attribution, H31b[suzuka]."""
    return CIRCUIT == "suzuka"


def tag():
    """<circuit>_<world> (the v19 Suzuka run had no world: tag 'suzuka')."""
    return f"{CIRCUIT}_{WORLD}"


def index_sets():
    return SUZUKA_INDEX if suzuka_ctx() else MONZA_SETS


def free_sets():
    return SUZUKA_FREE if suzuka_ctx() else MONZA_SETS


# ------------------------------------------------------------------ files ----
def version_of(stem):
    from stresstest.rulebook.loader import load_rulebook
    return load_rulebook(stem).name


def ref_dir(stem):
    import mesh_convergence as mc
    return mc.results_dir(version_of(stem), CIRCUIT, WORLD)


def free_dir(stem):
    return ref_dir(stem) / "free"


def lap_file(folder, cap, start):
    return folder / f"ds{DS:g}_r{cap:g}_{start}.npz"


def _load(f):
    """A saved lap as a dict, or None if absent. A lap without the current setup
    stamp raises (physics.setup_stamp): never counted as done, never reported."""
    if not f.exists():
        return None
    from stresstest.physics.setup_stamp import check_stamp
    d = dict(np.load(f, allow_pickle=False))
    check_stamp(d, f.name)
    return {k: (v.item() if np.ndim(v) == 0 else v) for k, v in d.items()}


def lap_ok(d):
    """The mesh_convergence.load_best rule: solved, successful, current force model,
    nominal eps."""
    import mesh_convergence as mc
    from stresstest.physics.collocation import MODEL_FORM
    if d is None or bool(d["failed"]) or not bool(d["success"]):
        return False
    if str(d.get("model_form", "")) != MODEL_FORM:
        return False
    return bool(np.isclose(float(d["eps_final"]),
                           mc.EPS_COEF * float(d["h"]) / mc.POLISH_RATIO))


def ranked_laps(folder, cap, starts=None, pool=None, force=False):
    """[(start, lap dict)] fastest first, over the pre-registered start set
    (ladder_w8.starts_used over `pool`, K = 8 forced if `force`; or exactly `starts`,
    no escalation), and the set itself. A pool start outside K = 8 (a decision 46 / 49
    extra) joins the ranking only if it solved, as in ladder_w8.analyse."""
    from ladder_w8 import STARTS_K8, starts_used
    laps = {k: _load(lap_file(folder, cap, k)) for k in (starts or pool or STARTS_K8)}
    attempted = {k for k, d in laps.items() if d is not None}
    good = {k: float(d["lap"]) for k, d in laps.items() if lap_ok(d)}
    if starts:
        need, esc = list(starts), False
    else:
        need, esc = starts_used(good, attempted, force)
        need = list(need) + [k for k in good if k not in STARTS_K8]
    order = sorted((k for k in need if k in good), key=lambda k: good[k])
    return [(k, laps[k]) for k in order], need, esc


def ref_ranked(stem, cap):
    """The best references by the ladder's registered rule: K = 8 forced in the worlds
    of decisions 42 (c) / 48 (b), plus the decision 46 / 49 extra starts. (Run 1 of the
    v20 D-B report read K = 3 + gate without the extras: a code flaw, see the record.)"""
    import ladder_w8 as lw
    lw.CIRCUIT, lw.WORLD = CIRCUIT, WORLD
    return ranked_laps(ref_dir(stem), cap, pool=lw.ref_starts(stem, cap),
                       force=lw.force_k8())


def fallback_set(stem):
    """Decisions 55 (b) / 56 (b): a set whose free lap runs the K = 3 protocol starts
    once (no escalation) and falls back to the decision-31b warm starts only if all
    three fail. Where the protocol solved (Monza slow r26, Suzuka slow r27_a5) nothing
    changes: the same three starts, the same best lap."""
    return stem in WARM_SETS.get(CIRCUIT, ())


def proto_failed(stem):
    """All three protocol starts attempted (a file on disk) and none OK."""
    from ladder_w8 import STARTS_K3
    laps = [_load(lap_file(free_dir(stem), R_RELAX, k)) for k in STARTS_K3]
    return all(d is not None for d in laps) and not any(lap_ok(d) for d in laps)


def warm_set(stem):
    """The free lap comes from the decision-31b warm starts (decision 55 fallback)."""
    return fallback_set(stem) and proto_failed(stem)


def free_starts(stem):
    """The start set of a free lap: warm starts after a failed protocol, the three
    protocol starts exactly (no escalation) for a fallback set, else the ladder rule."""
    from ladder_w8 import STARTS_K3
    if warm_set(stem):
        return WARM_STARTS
    return STARTS_K3 if fallback_set(stem) else None


def free_ranked(stem):
    return ranked_laps(free_dir(stem), R_RELAX, free_starts(stem))


def warm_source(stem):
    """The 8.5 MJ best reference with E shifted so E(0) = W_RELAX (decision 31b)."""
    rk, _, _ = ref_ranked(stem, WARM_CAP)
    if not rk:
        raise FileNotFoundError(f"{stem}: no {WARM_CAP:g} MJ reference to warm from")
    k, d = rk[0]
    d = dict(d)
    d["E"] = np.asarray(d["E"], float) + (W_RELAX - float(d["E"][0]))
    return d, dict(warm_from_cap=WARM_CAP, warm_from_start=k, warm_from_lap=float(d["lap"]))


def pending_free(stem):
    _, need, _ = free_ranked(stem)
    return [k for k in need if _load(lap_file(free_dir(stem), R_RELAX, k)) is None]


# ----------------------------------------------------------- per-set geometry ----
def geometry(stem):
    """World on the ds-6 mesh, vehicle and the ceiling functions for one set."""
    import mesh_convergence as mc
    from stresstest.physics import collocation as co
    from collocate_gate1 import collo_world
    mc.OUT = free_dir(stem)
    mc.OUT.mkdir(parents=True, exist_ok=True)
    ctx = mc.setup(stem, CIRCUIT, WORLD)
    s_c, kappa_c, theta_c, _ = collo_world(ctx["world"], DS)
    tb = ctx["tables"]
    pice = co._interp("pice_max", tb["v_grid"], tb["pice_max_grid"], "bspline")
    sig = inspect.signature(co.solve_collocation).parameters
    from stresstest.physics.eom import effective_mass

    def p_ice_max(v):
        return np.array(pice(np.asarray(v, float))).ravel()

    def p_ceil(v):
        v = np.asarray(v, float)
        c = np.minimum(np.interp(v, tb["v_grid"], tb["deploy_cap_grid"]), ctx["ers"])
        if tb.get("torque_cap_dep_grid") is not None:
            c = np.minimum(c, np.interp(v, tb["v_grid"], tb["torque_cap_dep_grid"]))
        return c

    # the midpoint rebuild (decision 51) needs the kernel's own force model: the
    # solves pass none of these, so they run at the solve_collocation defaults
    veh = dict(m_eff=effective_mass(ctx["m"], sig["gamma"].default), q_d=ctx["q_d"],
               c_rr=sig["c_rr"].default, g=sig["g"].default)
    return dict(ctx=ctx, s=s_c, kappa=kappa_c, theta=theta_c, m=ctx["m"],
                mu=ctx["grip"].mu, q_l=ctx["grip"].q_l, p_ice_max=p_ice_max,
                p_ceil=p_ceil, eta_dt=sig["eta_dt"].default,
                eff_corr=sig["eff_corr"].default, t3p=float(ctx["res"].lap_time_s),
                veh=veh)


def u_mid_of(d, geo):
    """Friction use at the N interval midpoints, as the kernel enforces it."""
    s = np.asarray(d["s"], float)
    return fo.midpoint_use(np.asarray(d["v"], float), np.asarray(d["f_x"], float),
                           np.asarray(d["f_xm"], float), geo["kappa"], geo["theta"],
                           float(s[1] - s[0]), m=geo["m"], mu=geo["mu"], q_l=geo["q_l"],
                           **geo["veh"])


def lap_args(d, geo, midpoint=True):
    """classify() kwargs plus 's'. midpoint=False: the v19 node-only classifier."""
    s = np.asarray(d["s"], float)
    if len(s) != len(geo["s"]) or not np.allclose(s, geo["s"], atol=1e-6):
        raise ValueError("lap mesh and geometry mesh differ")
    v = np.asarray(d["v"], float)
    return dict(s=s, v=v, f_x=np.asarray(d["f_x"], float),
                p_k_kw=np.asarray(d["p_k"], float), kappa=geo["kappa"],
                theta=geo["theta"], m=geo["m"], mu=geo["mu"], q_l=geo["q_l"],
                p_ice_max_w=geo["p_ice_max"](v), p_ceil_kw=geo["p_ceil"](v),
                eta_dt=geo["eta_dt"], eff_corr=geo["eff_corr"],
                u_mid=u_mid_of(d, geo) if midpoint else None)


def bad_share(codes, s, v, bad):
    """Decision 58 (a): time share of Omega_P held by the nodes V1 does not excuse
    (indices `bad` over the N distinct nodes). Pure."""
    n, _, w_dt = fo.periodic_weights(np.asarray(s, float), np.asarray(v, float))
    om = np.isin(np.asarray(codes)[:n], fo.OMEGA_P)
    tot = w_dt[om].sum()
    if tot <= 0.0:
        raise ValueError("no power-limited distance: the index is undefined")
    return float(w_dt[np.asarray(bad, int)].sum() / tot) if len(bad) else 0.0


def analyse_lap(d, geo):
    """Pure judgement of one lap: codes, shares, S1, C0, C0m, C1, ramp floor."""
    a = lap_args(d, geo)
    kw = {k: v for k, v in a.items() if k != "s"}
    codes = fo.classify(**kw)
    sh = fo.shares(codes, a["s"], a["v"])
    s1, _ = fo.sensitivity(a)
    u = fo.friction_use(a["v"], a["f_x"], a["kappa"], a["theta"], a["m"], a["mu"],
                        a["q_l"])
    return dict(codes=codes, sh=sh, s1=s1, c0=bool(np.max(u) <= 1.0 + U_FEAS),
                c0m=bool(np.max(a["u_mid"]) <= 1.0 + U_FEAS),
                u_mid_max=float(np.max(a["u_mid"])), c1=fo.partition_ok(sh),
                floor=fo.ramp_floor(codes, a["s"], a["v"], N_RAMP),
                lap=float(d["lap"]))


# ---------------------------------------------------------------- analyse ----
def analyse_context(geos):
    """Everything for one (circuit, world). geos: {stem: geometry}. Pure apart from
    reading the saved laps."""
    out = {"ref": {}, "free": {}, "notes": []}
    for st in index_sets():
        for cap in caps():
            rk, _, esc = ref_ranked(st, cap)
            if not rk:
                out["notes"].append(f"{st} {cap:g} MJ: no successful reference")
                continue
            best = analyse_lap(rk[0][1], geos[st])
            best.update(start=rk[0][0], esc=esc)
            if len(rk) > 1:
                sec = analyse_lap(rk[1][1], geos[st])
                best["ls"] = abs(best["sh"]["time"]["flat"] - sec["sh"]["time"]["flat"])
            else:
                best["ls"] = np.nan
            out["ref"][(st, cap)] = best
    for st in free_sets():
        rk, _, esc = free_ranked(st)
        out.setdefault("warm", {})[st] = warm_set(st)
        if warm_set(st):
            out["notes"].append(f"{st} free: all 3 protocol starts failed; warm-started "
                                f"from the {WARM_CAP:g} MJ reference (decision 55 (b) "
                                f"fallback, decision 31b starts)")
        elif fallback_set(st):
            out["notes"].append(f"{st} free: protocol starts, K = 3 without escalation "
                                f"(decision 55 (b))")
        if not rk:
            out["notes"].append(f"{st} free: no successful free lap"
                                + (" -- decision 31b outcome (a)" if warm_set(st) else ""))
            continue
        miss = pending_free(st)
        if miss:
            out["notes"].append(f"{st} free: INCOMPLETE, starts still pending {miss} "
                                f"(run again before judging)")
        d = rk[0][1]
        fr = analyse_lap(d, geos[st])
        v1, bad = fo.ramp_ok(fr["codes"], N_RAMP)
        fr.update(start=rk[0][0], esc=esc, v1=v1, v1_bad=bad,
                  v1_share=bad_share(fr["codes"], d["s"], d["v"], bad),
                  c3=fo.relaxed_ok(d["E"], float(d["shadow"]), E_MARGIN_MJ, SHADOW_EPS),
                  v2=abs(fr["lap"] - geos[st]["t3p"]) / geos[st]["t3p"],
                  e_min=float(np.min(d["E"])), shadow=float(d["shadow"]))
        out["free"][st] = fr
    s1s = [r["s1"] for r in list(out["ref"].values()) + list(out["free"].values())]
    floors = [f["floor"] for f in out["free"].values()]
    out["res_f_parts"] = dict(res_f=fo.RES_F, s1=max(s1s) if s1s else 0.0,
                              floor=max(floors) if floors else 0.0)
    out["res_f"] = max(out["res_f_parts"].values())          # decision 53
    out["dtem"] = {(st, cap): fo.dt_em(out["ref"][(st, cap)]["lap"], out["free"][st]["lap"])
                   for st in out["free"] for cap in caps() if (st, cap) in out["ref"]}
    return out


def judge(res):
    """C0-C3, V1, V2, S1, LS check lines, then the decision 54 keys (db_lines)."""
    L, rf, rt = [], res["res_f"], fo.RES_T_S
    ref, free = res["ref"], res["free"]
    L.append(f"C0: {ok(all(r['c0'] for r in list(ref.values()) + list(free.values())))}")
    L.append(f"C0m: {ok(all(r['c0m'] for r in list(ref.values()) + list(free.values())))}"
             f"  (max midpoint u {max(r['u_mid_max'] for r in list(ref.values()) + list(free.values())):.5f})")
    L.append(f"C1: {ok(all(r['c1'] for r in list(ref.values()) + list(free.values())))}")
    c2 = [(st, free[st]["lap"] <= ref[(st, 8.5)]["lap"] + rt
           and ref[(st, 8.5)]["lap"] <= ref[(st, 4.0)]["lap"] + rt)
          for st in free if (st, 8.5) in ref and (st, 4.0) in ref]
    L.append(f"C2: {ok(all(f for _, f in c2)) if c2 else 'n/a'}  {c2 if not all(f for _, f in c2) else ''}")
    L.append(f"C3: {ok(all(f['c3'] for f in free.values())) if free else 'n/a'}")
    L.append(f"V1: {ok(all(f['v1'] for f in free.values())) if free else 'n/a'}  "
             f"(ramp floor, excused LIFT + PART time share on free laps: "
             f"{ {st: round(f['floor'], 4) for st, f in free.items()} }; "
             f"not excused: { {st: len(f['v1_bad']) for st, f in free.items()} })")
    if free:                                   # decision 58 (a): the size of a V1 FAIL
        shr = {st: f"{100 * f['v1_share']:.2f} %" for st, f in free.items()}
        worst = 100 * max(f["v1_share"] for f in free.values())
        L.append(f"V1 not-excused time share (decision 58, info): {shr}; worst "
                 f"{worst:.2f} pp vs RES_F_eff {100 * rf:.2f} pp")
    L.append(f"V2: {ok(all(f['v2'] <= QSS_BUDGET for f in free.values())) if free else 'n/a'}"
             f"  { {st: f'{100 * f['v2']:.2f} %' for st, f in free.items()} }")
    ls = [r["ls"] for r in ref.values() if np.isfinite(r["ls"])]
    pt = res["res_f_parts"]
    L.append(f"S1: worst {100 * pt['s1']:.2f} pp, ramp floor {100 * pt['floor']:.2f} pp"
             f" -> RES_F_eff = max(RES_F {100 * pt['res_f']:.2f}, S1, floor) "
             f"= {100 * rf:.2f} pp")
    L.append(f"LS: {ok(all(x < rf for x in ls)) if ls else 'n/a'}  "
             f"(worst {100 * max(ls):.2f} pp)" if ls else "LS: n/a")
    return L + w56_lines(res) + db_lines(res)


def w56_lines(res, circuit=None, world=None):
    """W56 (decision 56 (b)): the Suzuka fast r27_a5 warm-started free lap solves at
    nominal eps with lap W56_LAP_S +- W56_TOL_S. Pure."""
    circuit, world = circuit or CIRCUIT, world or WORLD
    if (circuit, world) != ("suzuka", "fast"):
        return []
    if not res.get("warm", {}).get("r27_a5"):
        return ["W56: not judged (r27_a5 free lap not warm-started)"]
    f = res["free"].get("r27_a5")
    if f is None:
        return ["W56: PREDICTION MISSED (recorded)  no warm start solved: decision 56 "
                "outcome (a), DB4[fast] not judged"]
    d = f["lap"] - W56_LAP_S
    return [f"W56: {pred(abs(d) <= W56_TOL_S)}  warm free lap {f['lap']:.3f} s "
            f"(registered {W56_LAP_S:.2f} +- {W56_TOL_S:.3f}; {1e3 * d:+.0f} ms)"]


def held(flag):
    return "held on v20 data" if flag else "did not hold on v20 data"


def db_lines(res, circuit=None, world=None):
    """Decision 54 (b): DB1 / DB3 measured, DB2 / DB4 / DB5 judged (estimate printed
    beside each), then the v19 B1-B4 for comparison only. Pure."""
    circuit, world = circuit or CIRCUIT, world or WORLD
    L, rf, rt = [], res["res_f"], fo.RES_T_S
    ref, dtem = res["ref"], res["dtem"]
    if (circuit, world) not in DB_EST:
        return [f"DB1-DB5: not registered for {circuit} / {world} (decision 54)"]
    est = DB_EST[(circuit, world)]
    sign = DB2_SIGN[(circuit, world)]
    if ref:
        L.append(f"DB1 (measured): worst f_lift^t "
                 f"{100 * max(r['sh']['time']['lift'] for r in ref.values()):.3f} %")
    for cap in caps():
        if ("r26", cap) in ref and ("r27", cap) in ref:
            a, b = (ref[(s, cap)]["sh"]["time"]["flat"] for s in ("r26", "r27"))
            flag = "" if abs(b - a) > rf else "  below resolution"
            L.append(f"DB3[{cap:g}] (measured): f_flat r26 {a:.3f} -> r27 {b:.3f} "
                     f"({100 * (b - a):+.1f} pp){flag}")
    for cap in caps():
        e2, e4, e5 = est[cap]
        if ("r26", cap) in dtem and ("r27", cap) in dtem:
            d = dtem[("r27", cap)] - dtem[("r26", cap)]
            hit = d < -rt if sign < 0 else d > rt
            L.append(f"DB2[{world},{cap:g}]: {pred(hit)}  dT_EM r27 - r26 {d:+.3f} s "
                     f"(registered {'<' if sign < 0 else '>'} {sign * rt:+.4f}; "
                     f"estimate {e2:+.3f})")
        else:
            L.append(f"DB2[{world},{cap:g}]: not judged (free lap or reference missing)")
        if ("r27", cap) in dtem and ("r27_a5", cap) in dtem:
            d = dtem[("r27_a5", cap)] - dtem[("r27", cap)]
            L.append(f"DB4[{world},{cap:g}]: {pred(d < -rt)}  dT_EM a5 - r27 {d:+.3f} s "
                     f"(estimate {e4:+.3f})")
        else:
            L.append(f"DB4[{world},{cap:g}]: not judged (free lap or reference missing)")
        if e5 is not None:
            if ("r27", cap) in dtem and ("r27_a7", cap) in dtem:
                d = dtem[("r27_a7", cap)] - dtem[("r27", cap)]
                L.append(f"DB5[{world},{cap:g}]: {pred(d > rt)}  dT_EM a7 - r27 "
                         f"{d:+.3f} s (estimate {e5:+.3f})")
            else:
                L.append(f"DB5[{world},{cap:g}]: not judged (free lap or reference missing)")
    L.append("--- v19-registered B1-B4 (decision 54 (b)): for comparison only, NOT a v20 "
             "verdict ---")
    if ref:
        L.append(f"  B1: {held(all(r['sh']['time']['lift'] <= rf for r in ref.values()))}")
    for cap in caps():
        if ("r26", cap) in dtem and ("r27", cap) in dtem:
            L.append(f"  B2[{cap:g}]: {held(dtem[('r27', cap)] < dtem[('r26', cap)] - rt)}")
        if ("r26", cap) in ref and ("r27", cap) in ref:
            a, b = (ref[(s, cap)]["sh"]["time"]["flat"] for s in ("r26", "r27"))
            L.append(f"  B3[{cap:g}]: {held(b > a + rf)}")
        if ("r27", cap) in dtem and ("r27_a5", cap) in dtem:
            L.append(f"  B4[{cap:g}]: {held(dtem[('r27_a5', cap)] <= dtem[('r27', cap)] + rt)}")
    return L


def table(res):
    L = ["  set            cap   ref     lap [s]  Omega_P [m]  flat   part   super  lift"
         "   S1[pp]  LS[pp]  dT_EM [s]"]
    for (st, cap), r in res["ref"].items():
        t = r["sh"]["time"]
        dt = res["dtem"].get((st, cap), np.nan)
        L.append(f"  {st:<14} {cap:>4g}  {r['start']:<6} {r['lap']:8.3f}  "
                 f"{r['sh']['omega_m']:10.0f}  {t['flat']:.3f}  {t['part']:.3f}  "
                 f"{t['super']:.3f}  {t['lift']:.3f}  {100 * r['s1']:6.2f}  "
                 f"{100 * r['ls']:6.2f}  {dt:9.3f}")
    L.append("  free laps (energy limits relaxed to 40 MJ):")
    for st, f in res["free"].items():
        L.append(f"  {st:<14} free  {f['start']:<6} {f['lap']:8.3f}  min E {f['e_min']:.1f} MJ"
                 f"  shadow {f['shadow']:.4f}  flat {f['sh']['time']['flat']:.3f}  "
                 f"floor {f['floor']:.4f}  three-pass dev {100 * f['v2']:.2f} %  "
                 f"esc {'Y' if f['esc'] else 'n'}")
    if suzuka_ctx() and all((s, c) in res["ref"] for s in ("r26", "r27") + SUZUKA_RUNGS
                            for c in caps()):
        L.append("  attribution of f_flat^t (Suzuka rungs; I = interaction):")
        for cap in caps():
            x = {s: res["ref"][(s, cap)]["sh"]["time"]["flat"]
                 for s in ("r26", "r27") + SUZUKA_RUNGS}
            at = fo.attribution(x["r26"], x["r27"], {k: x[k] for k in SUZUKA_RUNGS})
            rungs = ", ".join(f"{k.split('_')[-1]} {v:+.3f}" for k, v in at["rungs"].items())
            L.append(f"    {cap:g} MJ: Delta {at['delta']:+.3f} = {rungs}, "
                     f"I {at['interaction']:+.3f}")
    return L


# ---------------------------------------------------------------- figures ----
def figures(res):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    rf, title = res["res_f"], f"{CIRCUIT} Q, world {WORLD}"
    colors = {"flat": "#2a7f62", "part": "#e0a030", "super": "#7b5ea7", "lift": "#c0392b"}
    keys = list(res["ref"])
    lab = [f"{s}\n{c:g}" for s, c in keys]
    # validation
    fig, ax = plt.subplots(1, 2, figsize=(14, 4.8))
    fst = list(res["free"])
    bottom = np.zeros(len(fst))
    for c in CLASSES_P:
        val = np.array([res["free"][s]["sh"]["time"][c] for s in fst])
        ax[0].bar(fst, val, bottom=bottom, color=colors[c], label=c)
        bottom += val
    lo = min([0.9] + [res["free"][s]["sh"]["time"]["flat"] - 0.02 for s in fst])
    ax[0].set_ylim(lo, 1.0 + 1e-3)
    ax[0].set_ylabel("time share of power-limited distance")
    ax[0].set_title("A1  energy-free laps: FLAT except the regulariser ramp (V1)")
    ax[0].legend(fontsize=8)
    x = np.arange(len(keys))
    ax[1].bar(x - 0.2, [100 * res["ref"][k]["s1"] for k in keys], 0.4, label="S1 (tol x0.5 / x2)")
    ax[1].bar(x + 0.2, [100 * np.nan_to_num(res["ref"][k]["ls"]) for k in keys], 0.4,
              label="best vs second start")
    ax[1].axhline(100 * rf, ls="--", c="k", lw=1, label=f"RES_F_eff {100 * rf:.1f} pp")
    ax[1].set_xticks(x, lab, fontsize=7, rotation=60, ha="right")
    ax[1].set_ylabel("|change of a time share| [pp]")
    ax[1].set_title("A2  index resolution per reference lap")
    ax[1].legend(fontsize=8)
    fig.suptitle(f"Flat-out index validation -- {title}, T2, ds 6")
    fig.tight_layout()
    fig.savefig(HERE / f"flatout_{tag()}_validation.png", dpi=130)
    plt.close(fig)
    # engineering
    fig, ax = plt.subplots(1, 2, figsize=(14, 4.8))
    bottom = np.zeros(len(keys))
    for c in CLASSES_P:
        val = np.array([res["ref"][k]["sh"]["time"][c] for k in keys])
        ax[0].bar(x, val, bottom=bottom, color=colors[c], label=c)
        bottom += val
    ax[0].set_xticks(x, lab, fontsize=7, rotation=60, ha="right")
    ax[0].set_ylabel("time share of power-limited distance")
    ax[0].set_title("B1  how flat out the legal optimum is, per set and recharge cap")
    ax[0].legend(fontsize=8, ncol=4)
    dk = [k for k in keys if k in res["dtem"]]
    xd = np.arange(len(dk))
    ax[1].bar(xd, [res["dtem"][k] for k in dk], yerr=fo.RES_T_S, capsize=3,
              color=["#1f77b4" if k[1] == 8.5 else "#ff7f0e" for k in dk])
    ax[1].set_xticks(xd, [f"{s}\n{c:g}" for s, c in dk], fontsize=7)
    ax[1].set_ylabel("dT_EM = T_ref - T_free [s]")
    ax[1].set_title("B2  lap time energy management costs (error bar = RES_T)")
    fig.suptitle(f"Flat-out index engineering -- {title}, T2 legal bound")
    fig.tight_layout()
    fig.savefig(HERE / f"flatout_{tag()}_engineering.png", dpi=130)
    plt.close(fig)
    return [f"flatout_{tag()}_validation.png", f"flatout_{tag()}_engineering.png"]


# ------------------------------------------------------------------ diag -----
def downstream_edge(codes, k):
    """(nodes ahead, 'B' | 'G') to the first BRAKE / GRIP node after node k
    (periodic over the N distinct nodes), or (n, '-') if there is none."""
    n = len(codes)
    for j in range(1, n):
        c = codes[(k + j) % n]
        if c in (fo.BRAKE, fo.GRIP):
            return j, "B" if c == fo.BRAKE else "G"
    return n, "-"


def lift_nodes(d, geo):
    """Every LIFT node of one lap (decision 51 classifier), as dicts: k, s, v_kmh,
    u_node, u_mid- / u_mid+ (the Hermite midpoints before / after), fx_ratio
    (F_x / F_avail), to_edge (nearest BRAKE / GRIP, either side), ahead + kind (the
    first edge downstream), and at the downstream midpoint P_km, cap(v_m), tol_p(v_m)
    and on_cap (P_km >= cap - tol_p, D52-2). Pure."""
    a = lap_args(d, geo)
    kw = {k: v for k, v in a.items() if k != "s"}
    n = len(a["s"]) - 1
    c = fo.classify(**kw)[:n]
    u = fo.friction_use(a["v"], a["f_x"], a["kappa"], a["theta"], a["m"], a["mu"], a["q_l"])
    fav = fo.drive_force_avail(a["v"], a["p_ice_max_w"], a["p_k_kw"], a["eta_dt"],
                               a["eff_corr"])
    um = a["u_mid"]
    vm = fo.midpoint_speed(a["v"], a["f_x"], a["theta"], float(a["s"][1] - a["s"][0]),
                           m=a["m"], q_l=a["q_l"], **geo["veh"])
    cap_m = geo["p_ceil"](vm)
    tol_m = fo.Tol().p_kw(geo["p_ice_max"](vm), cap_m)
    pkm = np.asarray(d["p_km"], float)
    edge = np.flatnonzero(np.isin(c, (fo.BRAKE, fo.GRIP)))
    rows = []
    for k in np.flatnonzero(c == fo.LIFT):
        dist = int(np.min(np.minimum(np.abs(edge - k), n - np.abs(edge - k)))) if edge.size else n
        ahead, kind = downstream_edge(c, k)
        rows.append(dict(k=int(k), s=float(a["s"][k]), v_kmh=3.6 * float(a["v"][k]),
                         u_node=float(u[k]), u_mid_b=float(um[k - 1]), u_mid_a=float(um[k]),
                         fx_ratio=float(a["f_x"][k] / fav[k]), to_edge=dist,
                         ahead=ahead, kind=kind, p_km=float(pkm[k]),
                         cap_m=float(cap_m[k]), tol_m=float(tol_m[k]),
                         on_cap=bool(pkm[k] >= cap_m[k] - tol_m[k])))
    return rows


def pre_brake(rows):
    """D52-2 / D52-3 population: LIFT nodes whose first downstream edge is BRAKE."""
    return [r for r in rows if r["kind"] == "B"]


def d51_compare(d, geo):
    """Node-only (v19) vs decision 51 classifier on one lap: the Omega_P time shares
    of both, and the largest |change| (D51-1)."""
    a1 = lap_args(d, geo)
    a0 = dict(a1, u_mid=None)
    sh = {}
    for name, a in (("node", a0), ("d51", a1)):
        kw = {k: v for k, v in a.items() if k != "s"}
        sh[name] = fo.shares(fo.classify(**kw), a["s"], a["v"])["time"]
    worst = max(abs(sh["d51"][c] - sh["node"][c]) for c in CLASSES_P)
    return sh, worst


def v1_nodes(d, geo, stem):
    """Decision 57 (a): every node V1 does NOT excuse on one free lap, as dicts: k, cls,
    s, v_kmh, p_k, p_ceil, gap (P_k short of its ceiling, in units of tol_p: PART when
    > 1), fx_ratio, to_edge, slope (d cap / dv, kW per m/s), on_slope (v inside the
    set's SLOPE_BAND_KMH). Pure."""
    a = lap_args(d, geo)
    kw = {k: v for k, v in a.items() if k != "s"}
    n = len(a["s"]) - 1
    c = fo.classify(**kw)[:n]
    _, bad = fo.ramp_ok(c, N_RAMP)
    v = a["v"]
    p_ceil = np.asarray(a["p_ceil_kw"], float)
    dp = fo.Tol().p_kw(a["p_ice_max_w"], p_ceil)
    fav = fo.drive_force_avail(v, a["p_ice_max_w"], a["p_k_kw"], a["eta_dt"], a["eff_corr"])
    slope = (geo["p_ceil"](v + DV_SLOPE_MS) - geo["p_ceil"](v - DV_SLOPE_MS)) / (2 * DV_SLOPE_MS)
    edge = np.flatnonzero(np.isin(c, (fo.BRAKE, fo.GRIP)))
    band = SLOPE_BAND_KMH.get(stem)
    rows = []
    for k in bad:
        vk = 3.6 * float(v[k])
        dist = int(np.min(np.minimum(np.abs(edge - k), n - np.abs(edge - k)))) if edge.size else n
        rows.append(dict(k=int(k), cls=fo.CLASS_NAMES[c[k]], s=float(a["s"][k]), v_kmh=vk,
                         p_k=float(a["p_k_kw"][k]), p_ceil=float(p_ceil[k]),
                         gap=float((p_ceil[k] - a["p_k_kw"][k]) / dp[k]),
                         fx_ratio=float(a["f_x"][k] / fav[k]), to_edge=dist,
                         slope=float(slope[k]),
                         on_slope=bool(band is not None and band[0] <= vk <= band[1])))
    return rows


def p57_lines(rows_by_set):
    """P57-1 (every non-excused node is PART) and P57-2 (every one lies on its set's
    sloped cap stretch) over all free laps of a context. Pure."""
    rows = [r for rs in rows_by_set.values() for r in rs]
    if not rows:
        return ["P57-1, P57-2: n/a (no node outside the V1 ramp rule)"]
    n_part = sum(r["cls"] == "part" for r in rows)
    n_slope = sum(r["on_slope"] for r in rows)
    return [f"P57-1: {pred(n_part == len(rows))}  ({n_part} of {len(rows)} PART; "
            f"classes { {r['cls'] for r in rows} })",
            f"P57-2: {pred(n_slope == len(rows))}  ({n_slope} of {len(rows)} on the "
            f"sloped cap stretch)"]


def _print_v1_table(rows, limit=40):
    print("    not excused by V1 (decision 57):")
    print("      k   class     s [m]   v [km/h]   P_k   ceiling  gap/tol_p  Fx/Favail  "
          "edge  dcap/dv  on slope")
    for r in rows[:limit]:
        print(f"   {r['k']:5d}  {r['cls']:<5}  {r['s']:8.1f}  {r['v_kmh']:8.1f}  "
              f"{r['p_k']:6.1f}  {r['p_ceil']:6.1f}  {r['gap']:9.2f}  {r['fx_ratio']:9.4f}  "
              f"{r['to_edge']:4d}  {r['slope']:7.1f}  {'Y' if r['on_slope'] else 'n'}")
    if len(rows) > limit:
        print(f"   ... {len(rows) - limit} more")


def _print_lift_table(rows, limit=40):
    print("      k       s [m]   v [km/h]  u_node  u_mid-  u_mid+  Fx/Favail  edge  "
          "ahead  P_km   cap(v_m)  on cap")
    for r in rows[:limit]:
        print(f"   {r['k']:5d}  {r['s']:8.1f}  {r['v_kmh']:8.1f}  {r['u_node']:.4f}  "
              f"{r['u_mid_b']:.4f}  {r['u_mid_a']:.4f}  {r['fx_ratio']:9.4f}  "
              f"{r['to_edge']:4d}  {r['ahead']:3d}{r['kind']}  {r['p_km']:6.1f}  "
              f"{r['cap_m']:7.1f}  {'Y' if r['on_cap'] else 'n'}")
    if len(rows) > limit:
        print(f"   ... {len(rows) - limit} more")


def diag():
    """v20 classifier diagnostic: C0m and D51-1 / D51-2 on the best references,
    D52-1..3 on the free laps (judged only once free laps exist). Read-only."""
    print(f"=== classifier diagnostic (decisions 51-53), {tag()} ===")
    c0m, d511, d512, n_ref = [], [], [], 0
    free_rows, v1, v1_rows = {}, {}, {}
    for st in sorted(set(index_sets()) | set(free_sets()), key=list(index_sets()).index):
        geo = geometry(st)
        for cap in (caps() if st in index_sets() else ()):
            rk = ref_ranked(st, cap)[0]
            if not rk:
                print(f"--- {st} {cap:g} MJ: no successful reference")
                continue
            n_ref += 1
            d = rk[0][1]
            um = u_mid_of(d, geo)
            c0m.append(float(np.max(um)))
            sh, worst = d51_compare(d, geo)
            d511.append(worst)
            lift = sh["d51"]["lift"]
            if suzuka_ctx():
                d512.append(lift)
            rows = lift_nodes(d, geo)
            print(f"--- {st} {cap:g} MJ ({rk[0][0]}): max midpoint u {np.max(um):.5f}; "
                  f"node-only -> d51 time shares " + ", ".join(
                      f"{c} {sh['node'][c]:.4f}->{sh['d51'][c]:.4f}" for c in CLASSES_P)
                  + f"; max |change| {100 * worst:.2f} pp; {len(rows)} LIFT nodes "
                  f"({len(pre_brake(rows))} pre-brake)")
            _print_lift_table(rows, 10)
        if st in free_sets():
            rk = free_ranked(st)[0]
            if not rk:
                print(f"--- {st} free: none solved yet")
                continue
            d = rk[0][1]
            um = u_mid_of(d, geo)
            c0m.append(float(np.max(um)))
            a = lap_args(d, geo)
            kw = {k: v for k, v in a.items() if k != "s"}
            codes = fo.classify(**kw)
            v1[st], bad = fo.ramp_ok(codes, N_RAMP)
            rows = lift_nodes(d, geo)
            free_rows[st] = rows
            v1_rows[st] = v1_nodes(d, geo, st)
            print(f"--- {st} free ({rk[0][0]}): max midpoint u {np.max(um):.5f}; V1 "
                  f"{ok(v1[st])} ({len(bad)} nodes not excused); ramp floor "
                  f"{100 * fo.ramp_floor(codes, a['s'], a['v'], N_RAMP):.2f} pp; "
                  f"{len(rows)} LIFT nodes ({len(pre_brake(rows))} pre-brake)")
            _print_lift_table(rows)
            if v1_rows[st]:
                _print_v1_table(v1_rows[st])
    print(f"C0m: {ok(all(x <= 1.0 + U_FEAS for x in c0m)) if c0m else 'n/a'}"
          + (f"  (max {max(c0m):.5f} over {len(c0m)} laps)" if c0m else ""))
    print(f"D51-1: {pred(all(w <= D51_MAX_DSHARE for w in d511)) if d511 else 'n/a'}"
          + (f"  (worst {100 * max(d511):.2f} pp over {n_ref} references)" if d511 else ""))
    if suzuka_ctx():
        print(f"D51-2: {pred(all(x <= D51_SUZUKA_LIFT_MAX for x in d512)) if d512 else 'n/a'}"
              + (f"  (worst f_lift^t {100 * max(d512):.3f} %)" if d512 else ""))
    else:
        print("D51-2: Suzuka only (Monza residual LIFT printed above, not judged)")
    if not free_rows:
        print("D52-1, D52-2, D52-3: not judged (no free laps yet)")
        return
    print(f"D52-1: {pred(all(v1.values()))}  (V1 per free lap: "
          f"{ {s: ok(f) for s, f in v1.items()} })")
    pb = [r for rows in free_rows.values() for r in pre_brake(rows)]
    print(f"D52-2: {pred(all(r['on_cap'] for r in pb)) if pb else 'n/a (no pre-brake LIFT nodes)'}"
          + (f"  ({sum(r['on_cap'] for r in pb)} of {len(pb)} on cap)" if pb else ""))
    if "r27" in free_rows:
        n27 = len(pre_brake(free_rows["r27"]))
        print(f"D52-3: {pred(n27 == 0)}  ({n27} pre-brake LIFT nodes on the r27 free lap)")
    else:
        print("D52-3: not judged (no r27 free lap)")
    print("\n".join(p57_lines(v1_rows)))


# ------------------------------------------------------------------ modes ----
def plan():
    tot = 0
    for st in free_sets():
        p = pending_free(st)
        tot += len(p)
        print(f"  {st:<8} free laps pending: {p if p else 'none'}  ({free_dir(st)})")
    print(f"=== {tag()}: {tot} free solves pending (K = 3 first; escalation re-plans) ===")


def run():
    import mesh_convergence as mc
    print(f"=== flat-out index, free laps, {tag()}: W_RELAX = R_RELAX = {W_RELAX:g} MJ ===",
          flush=True)
    for st in free_sets():
        todo = pending_free(st)
        if not todo:
            print(f"--- {st}: complete", flush=True)
            continue
        geo = geometry(st)
        ctx = dict(geo["ctx"], soc=W_RELAX)
        print(f"--- {st} [{ctx['version']}]: ers {ctx['ers']:g} kW", flush=True)
        if fallback_set(st):              # decision 55 (b)
            if not warm_set(st):
                print("    protocol starts first, K = 3, no escalation (decision 55 (b))",
                      flush=True)
                for k in todo:
                    mc.solve_one(ctx, DS, R_RELAX, k)
                if not warm_set(st):
                    continue
                todo = pending_free(st)
            src, meta = warm_source(st)
            print(f"    all 3 protocol starts failed: warm-started from the {WARM_CAP:g} MJ "
                  f"reference ({meta['warm_from_start']}, {meta['warm_from_lap']:.3f} s), "
                  f"decision 31b starts", flush=True)
            for k in todo:
                mc.solve_one(ctx, DS, R_RELAX, k, warm_src=src, warm_meta=meta)
            continue                      # one attempt each, no escalation (stop rule)
        while todo:
            for k in todo:
                mc.solve_one(ctx, DS, R_RELAX, k)
            todo = pending_free(st)


def report_one():
    stems = sorted(set(index_sets()) | set(free_sets()), key=list(index_sets()).index)
    geos = {st: geometry(st) for st in stems}
    res = analyse_context(geos)
    print(f"\n=== flat-out index (D-B), {tag()}: T2 qualifying, ds {DS:g}, "
          f"RES_T {1e3 * fo.RES_T_S:.1f} ms ===")
    for n in res["notes"]:
        print("  note:", n)
    print("\n".join(table(res)))
    print("\n".join(judge(res)))
    print("figures:", ", ".join(figures(res)), "in scripts/")
    res["proto_failed"] = {st: proto_failed(st) for st in free_sets() if fallback_set(st)}
    return res


def p55_line(per_world):
    """P55 (decision 55 (b)): the R26 protocol starts fail in at least one Monza world.
    per_world: {world: {set: protocol failed?}}. Pure."""
    if not per_world or any("r26" not in v for v in per_world.values()):
        return "P55: not judged (R26 protocol starts not run in every world)"
    hit = any(v["r26"] for v in per_world.values())
    return (f"P55: {pred(hit)}  (all 3 R26 protocol starts failed: "
            f"{ {w: v['r26'] for w, v in per_world.items()} })")


def main():
    global CIRCUIT, WORLD
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("mode", choices=("plan", "run", "report", "diag"))
    ap.add_argument("--circuit", default=None)
    ap.add_argument("--world", default=None)
    a = ap.parse_args()
    from stresstest.world.circuits import WORLDS, bracket_world, get_circuit
    CIRCUIT = get_circuit(a.circuit or "suzuka").key      # v20: Suzuka bracketed too
    if a.world is None and a.mode == "run":
        raise SystemExit("run one world per terminal: --world fast | slow")
    worlds = [a.world] if a.world else list(WORLDS)
    for w in worlds:
        bracket_world(get_circuit(CIRCUIT), w)
    out = {}
    for w in worlds:
        WORLD = w
        out[w] = {"plan": plan, "run": run, "report": report_one, "diag": diag}[a.mode]()
    if a.mode == "report" and CIRCUIT == "monza" and len(worlds) == len(WORLDS):
        print(p55_line({w: r["proto_failed"] for w, r in out.items()}))


if __name__ == "__main__":
    main()