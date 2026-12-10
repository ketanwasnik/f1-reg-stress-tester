# R27 forecast, v20 re-baseline (frozen)

- **Frozen:** 2026-12-10
- **Commit:** `1f4db98fb492e5a66415537955b714d1a4934e9f`
- **Inputs:** 407 saved laps, SHA-256 digest `99fd675c353192fd69da5fe174c8738825fab5c007910a64706acd69dc584a36` (per-file hashes in the JSON beside this file)

## What this is

A fixed-car regulation diff. One model car (v20 world registry, 772 kg) is solved for its near-optimal legal qualifying laps under the 2026 rules (R26) and the 2027 rules (R27), at Suzuka (window W8, to Spoon's first apex) and Monza (window W6). Two drag brackets span the unknown car drag: world *fast* (low drag) and *slow* (high drag). Two recharge caps: 8.5 and 4 MJ per lap. The set *a5* brackets the speed taper of FIA-F1-DOC-111, which is not published.

A 2027 car will not be this car. A row whose 2027 test reads *direction* says which way the rule change moves that quantity on the same car; *model-only* rows exist only inside the model. This is not a lap-time forecast: lap time (L5) is context.

## Rows

| Row | Quantity | Circuit | Cap [MJ] | fast | slow | Across the drag bracket | 2027 test | Flags |
|---|---|---|---|---|---|---|---|---|
| L1 | window peak phi_ref, r27 - r26 [km/h] | suzuka | 8.5 | +5.8 | +9.6 | same sign in both worlds | direction: quali speed trace through the window | RS[slow] |
| L1 | window peak phi_ref, r27 - r26 [km/h] | suzuka | 4 | +8.2 | +4.7 | same sign in both worlds | direction: quali speed trace through the window | - |
| L1 | window peak phi_ref, r27 - r26 [km/h] | monza | 8.5 | +46.4 | +5.6 | same sign in both worlds | direction: quali speed trace through the window | P50[slow] |
| L1 | window peak phi_ref, r27 - r26 [km/h] | monza | 4 | +21.1 | +11.1 | same sign in both worlds | direction: quali speed trace through the window | U2[slow] |
| L2 | whole-lap top speed v_max, r26 -> r27 [km/h] | suzuka | 8.5 | 348.1 -> 358.7 (+10.6) | 310.6 -> 308.8 (-1.8) | SIGN FLIPS with drag | direction: quali top speed (speed trap) | RS[slow] |
| L2 | whole-lap top speed v_max, r26 -> r27 [km/h] | suzuka | 4 | 329.3 -> 336.0 (+6.7) | 290.4 -> 290.4 (-0.0) | below resolution in the slow world | direction: quali top speed (speed trap) | - |
| L2 | whole-lap top speed v_max, r26 -> r27 [km/h] | monza | 8.5 | 353.1 -> 399.5 (+46.4) | 341.1 -> 346.8 (+5.6) | same sign in both worlds | direction: quali top speed (speed trap) | - |
| L2 | whole-lap top speed v_max, r26 -> r27 [km/h] | monza | 4 | 352.5 -> 373.6 (+21.1) | 312.0 -> 323.1 (+11.1) | same sign in both worlds | direction: quali top speed (speed trap) | U2[slow] |
| L3 | near-optimal spread S_4, r27 - r26 [km/h] | suzuka | 4 | +1.2 | -1.9 | below resolution in the fast world | model-only | - |
| L3 | near-optimal spread S_4, r27 - r26 [km/h] | monza | 4 | +19.7 | +6.4 | same sign in both worlds | model-only | LB[slow] |
| L4a | window peak phi_ref, a5 - r27 [km/h] | suzuka | 8.5 | -10.0 | +0.2 | below resolution in the slow world | only if DOC-111 enacts a taper (top speed held near 345 km/h) | RS[slow], TAP |
| L4a | window peak phi_ref, a5 - r27 [km/h] | suzuka | 4 | +1.0 | -0.0 | below resolution in the slow world | only if DOC-111 enacts a taper (top speed held near 345 km/h) | TAP |
| L4a | window peak phi_ref, a5 - r27 [km/h] | monza | 8.5 | -52.5 | -19.4 | same sign in both worlds | only if DOC-111 enacts a taper (top speed held near 345 km/h) | P50[slow], TAP |
| L4a | window peak phi_ref, a5 - r27 [km/h] | monza | 4 | -26.7 | -2.4 | same sign in both worlds | only if DOC-111 enacts a taper (top speed held near 345 km/h) | TAP |
| L4b | whole-lap top speed v_max, r27 -> a5 [km/h] | suzuka | 8.5 | 358.7 -> 340.6 (-18.1) | 308.8 -> 307.1 (-1.8) | same sign in both worlds | only if DOC-111 enacts a taper (top speed held near 345 km/h) | RS[slow], TAP |
| L4b | whole-lap top speed v_max, r27 -> a5 [km/h] | suzuka | 4 | 336.0 -> 332.8 (-3.2) | 290.4 -> 290.4 (+0.0) | below resolution in the slow world | only if DOC-111 enacts a taper (top speed held near 345 km/h) | TAP |
| L4b | whole-lap top speed v_max, r27 -> a5 [km/h] | monza | 8.5 | 399.5 -> 347.0 (-52.5) | 346.8 -> 327.3 (-19.4) | same sign in both worlds | only if DOC-111 enacts a taper (top speed held near 345 km/h) | TAP |
| L4b | whole-lap top speed v_max, r27 -> a5 [km/h] | monza | 4 | 373.6 -> 347.0 (-26.7) | 323.1 -> 320.7 (-2.4) | same sign in both worlds | only if DOC-111 enacts a taper (top speed held near 345 km/h) | TAP |
| L4c | lap, a5 - r27 [ms] | suzuka | 8.5 | +362.3 | +6.8 | same sign in both worlds | only if DOC-111 enacts a taper (top speed held near 345 km/h) | RS[slow], TAP |
| L4c | lap, a5 - r27 [ms] | suzuka | 4 | +33.5 | -0.0 | below resolution in the slow world | only if DOC-111 enacts a taper (top speed held near 345 km/h) | TAP |
| L4c | lap, a5 - r27 [ms] | monza | 8.5 | +1249.5 | +288.0 | same sign in both worlds | only if DOC-111 enacts a taper (top speed held near 345 km/h) | TAP |
| L4c | lap, a5 - r27 [ms] | monza | 4 | +165.1 | -4.1 | below resolution in the slow world | only if DOC-111 enacts a taper (top speed held near 345 km/h) | N1[slow], TAP |
| L5 | lap, r27 - r26 [ms] | suzuka | 8.5 | -214.1 | -509.5 | same sign in both worlds | context only, never the headline | RS[slow] |
| L5 | lap, r27 - r26 [ms] | suzuka | 4 | -587.4 | -873.8 | same sign in both worlds | context only, never the headline | - |
| L5 | lap, r27 - r26 [ms] | monza | 8.5 | -1088.4 | -848.4 | same sign in both worlds | context only, never the headline | - |
| L5 | lap, r27 - r26 [ms] | monza | 4 | -769.1 | -1099.4 | same sign in both worlds | context only, never the headline | U2[slow], N1[slow] |
| D2 | DB2: energy-management time dT_EM, r27 - r26 [s] | suzuka | 8.5 | -0.461 | -1.196 | same sign in both worlds | model-only | RS[slow], DBB |
| D2 | DB2: energy-management time dT_EM, r27 - r26 [s] | suzuka | 4 | -0.834 | -1.560 | same sign in both worlds | model-only | DBB |
| D2 | DB2: energy-management time dT_EM, r27 - r26 [s] | monza | 8.5 | +0.387 | -1.331 | SIGN FLIPS with drag | model-only | DBB, W55[fast] |
| D2 | DB2: energy-management time dT_EM, r27 - r26 [s] | monza | 4 | +0.707 | -1.582 | SIGN FLIPS with drag | model-only | U2[slow], DBB, W55[fast] |
| D3 | DB3: flat-out time share f_flat, r27 - r26 (measured) [pp] | suzuka | 8.5 | 45.6 -> 56.4 (+10.8) | 35.2 -> 48.9 (+13.7) | same sign in both worlds | model-only | RS[slow], LS[slow], V1F[fast] |
| D3 | DB3: flat-out time share f_flat, r27 - r26 (measured) [pp] | suzuka | 4 | 22.0 -> 31.7 (+9.7) | 14.8 -> 24.1 (+9.4) | same sign in both worlds | model-only | V1F[fast] |
| D3 | DB3: flat-out time share f_flat, r27 - r26 (measured) [pp] | monza | 8.5 | 60.9 -> 61.4 (+0.5) | 42.9 -> 58.5 (+15.6) | below resolution in the fast world | model-only | V1F[fast] |
| D3 | DB3: flat-out time share f_flat, r27 - r26 (measured) [pp] | monza | 4 | 27.9 -> 33.1 (+5.1) | 21.0 -> 29.0 (+8.0) | same sign in both worlds | model-only | U2[slow], V1F[fast] |
| D4 | DB4: energy-management time dT_EM, a5 - r27 [s] | suzuka | 8.5 | n/a | -0.054 | n/a: not judged in the fast world | model-only | RS[slow], TAP, DBB, NJ[fast] |
| D4 | DB4: energy-management time dT_EM, a5 - r27 [s] | suzuka | 4 | n/a | -0.061 | n/a: not judged in the fast world | model-only | TAP, DBB, NJ[fast] |
| D4 | DB4: energy-management time dT_EM, a5 - r27 [s] | monza | 8.5 | -1.337 | -0.827 | same sign in both worlds | model-only | TAP, DBB |
| D4 | DB4: energy-management time dT_EM, a5 - r27 [s] | monza | 4 | -2.421 | -1.120 | same sign in both worlds | model-only | TAP, DBB |

**D1** DB1: worst LIFT time share over every reference (measured): no LIFT on any of 44 references (worst 0.000 %). Per context: monza/fast 0.000 %, monza/slow 0.000 %, suzuka/fast 0.000 %, suzuka/slow 0.000 %. 2027 test: quali telemetry: lift-and-coast on push laps.

## Flags

- **DBB**: DB2 / DB4 were registered on data-only bases that matched within 12 ms: they test the three-pass cancellation as much as the physics (D-B1)
- **LB**: Monza slow S_4: lower bounds; min-side envelopes not converged at resolution (Monza disclosure 3)
- **LS**: Suzuka slow 8.5 MJ: LS FAIL 6.85 pp, the reference sensitivity (D-B5)
- **N1**: Monza slow r27 4 MJ: at least 4.1 ms above its own optimum, inside the 5 ms tolerance (Monza disclosure 1)
- **NJ**: Suzuka fast DB4 not judged: the r27_a5 free lap never solved, 11 starts (D-B2)
- **P50**: Monza slow 8.5 MJ window peak: printed only, never judged in the ladder (decision 50 amendment: two R26 basins 85 ms apart)
- **RS**: Suzuka slow 8.5 MJ: reference-sensitive (decision 35); references certified only where a nested pair exists (ladder run 2 record)
- **TAP**: a5 brackets the unpublished FIA-F1-DOC-111 taper; it is not the R27 text
- **U2**: Monza slow r26 4 MJ: uncertified; its best basin came from one start of eight and no nested pair bounds r26 at Monza (Monza disclosure 2)
- **V1F**: V1 FAIL in this world: non-excused nodes <= 0.74 pp of power-limited time, below RES_F_eff (D-B3)
- **W55**: Monza fast R26 free lap from warm starts, the decision 55 fallback (D-B7)

## Checks at the freeze

- A1 Suzuka fast phi r27 - r26, 8.5 MJ [km/h]: 5.7789 (recorded 5.8 +- 0.05) PASS
- A2 Suzuka fast lap r27 - r26, 4 MJ [ms]: -587.4483 (recorded -587 +- 0.5) PASS
- A3 Suzuka slow lap a5 - r27, 8.5 MJ [ms] (run 2): 6.7942 (recorded 6.8 +- 0.05) PASS
- A4 Monza fast phi r27 - r26, 8.5 MJ [km/h]: 46.3574 (recorded 46.4 +- 0.05) PASS
- A5 Monza fast S_4 r27 - r26 [km/h]: 19.7080 (recorded 19.7 +- 0.05) PASS
- A6 Monza fast r27 v_max, 8.5 MJ [km/h]: 399.5032 (recorded 399.5 +- 0.05) PASS
- A7 Monza slow r26 lap, 8.5 MJ [ms]: 82294.3391 (recorded 82294 +- 0.5) PASS
- A8 Monza fast DB2 dT_EM r27 - r26, 8.5 MJ [s]: 0.3872 (recorded 0.387 +- 0.0005) PASS
- A9 Suzuka slow DB2 dT_EM r27 - r26, 4 MJ [s]: -1.5603 (recorded -1.56 +- 0.0005) PASS
- A10 Monza slow dT_EM r26, 8.5 MJ [s]: 3.3911 (recorded 3.391 +- 0.0005) PASS
- A11 Suzuka fast DB3 f_flat r27 - r26, 8.5 MJ [pp]: 10.8086 (recorded 10.8 +- 0.05) PASS
- A12 DB1 worst LIFT over every reference [%]: 0.0000 (recorded 0 +- 0.0005) PASS
- L1[monza/fast]: PASS
- L2[monza/fast]: PASS
- L3[monza/fast]: PASS
- L1[monza/slow]: PASS
- L2[monza/slow]: PASS
- L3[monza/slow]: PASS
- L1[suzuka/fast]: PASS
- L2[suzuka/fast]: PASS
- L3[suzuka/fast]: PASS
- L1[suzuka/slow]: PASS
- L2[suzuka/slow]: PASS
- L3[suzuka/slow]: PASS
- D-B complete[monza/fast]: PASS
- D-B complete[monza/slow]: PASS
- D-B complete[suzuka/fast]: PASS
- D-B complete[suzuka/slow]: PASS

## Verify

`python scripts/freeze_forecast.py verify` re-hashes every input listed in the JSON and reports any changed or missing file.
