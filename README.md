# F1 Regulation Stress-Tester (2026–28)

A public, regulator-side stress-tester for the F1 energy and active-aero
regulations. For a given circuit and rule version it asks: **of all the laps the
Technical Regulations allow, how different can the near-optimal ones be?** It then
reports that spread (peak speeds on a straight, and the closing speeds they imply)
per circuit and per rule version, so two rule versions can be compared on the
same footing.

It is **not** a lap-time optimiser, a team strategy tool or a race predictor.
The lap-time optimum is only the reference point; the output is the set of legal
laps around it.

> **Status: research build, not a finished product.** The results below are a
> legal bound from a public-data car model (tier T2). They are not predictions of
> what teams will do. Every number carries its rule version, circuit and model
> world; the limits are listed further down.

---

## The question

The 2026 power units are about half electric, and the battery energy per lap is
capped. The deploy and recharge rules therefore leave a lot of freedom in *where*
on the lap the energy is spent. Two cars running equally fast, fully legal laps can
reach very different speeds at the same point on a straight. In a race that
difference is a closing speed; in 2026 it contributed to at least one major
accident (Suzuka, March 2026).

The regulator's questions are:
- How large can that legal spread be, on each straight of each circuit?
- Does a proposed rule change (for example the 2027 package) widen it or narrow it?
- Which single rule moves it, and do the rules interact?

## Method, in one paragraph

A minimum-lap-time optimal-control problem (direct collocation, CasADi + IPOPT)
is solved on a circuit built from public telemetry (OpenF1 / FastF1), under a
rulebook written as code. Each regulation value is versioned, tagged with its
article and issue, and labelled REG / DERIVED / FITTED / ASSUMED. The fastest
legal lap J\* is the reference. An **envelope solve** then maximises and
minimises the peak speed over a chosen straight, subject to every rule and to a
lap time within J\* + ΔT. ΔT (24.9 ms) is held across every circuit and rule
version and is set from the measured solver noise floor. The spread
S = φ_max − φ_min is reported at two recharge caps (8.5 MJ and the 4 MJ
qualifying floor). Every run is multi-start, has a pre-registered prediction and
pass/fail checks, and is recorded (including misses) in its script's docstring.

## Results so far (T2 legal bound, qualifying, ds 6)

**R26 → R27 on the headline straight of two circuits.** S₄ is the 4 MJ
near-optimal peak-speed spread, in km/h.

| Circuit / window / world | R26 | R27 (flat 300 kW) | R27_a5 (R26 taper kept) |
|---|---|---|---|
| Suzuka W8 | 23.0 | 34.7 | 32.4 |
| Monza W6 (main straight), fast world | 3.8 | 27.3 | 2.2 |
| Monza W6 (main straight), slow world | 15.1 | 28.9 | 6.3 |

- **Under the published 2027 text (no speed taper), R27 widens the spread at both
  circuits and in both Monza model worlds.**
- **The Monza result depends on the speed taper.** The 2027 Technical
  Regulations no longer contain the R26 speed-dependent deploy curve; they refer
  speed-dependent limits to FIA-F1-DOC-111, which is not public. If that document
  keeps an R26-shaped taper (bracket `r27_a5`, ASSUMED), the Monza spread narrows
  *below* R26 in both worlds. At Suzuka it widens under both readings.
- **R27 Monza top speed:** 384–402 km/h at the end of the main straight with the
  flat 300 kW cap, and 343–347 km/h with the R26-shaped taper (R26: 342–345).
- **The R27 package is not the sum of its rules** (Suzuka W8, four-rung ladder):
  the interaction term is larger than the total change in the S₄/S₈.₅ ratio.
- The ratio S₄/S₈.₅ is not robust across model worlds (its denominator can be about
  2 km/h). Always quote the spreads, not the ratio alone.

Full run records, checks and missed predictions: the docstring of
`scripts/ladder_w8.py`.

## Rule versions

| Stem | What it is | Tag |
|---|---|---|
| `r26` | 2026 Section C Issue 21 / Section B Issue 09 | REG |
| `r27` | 2027 Section C Issue 04 / Section B Issue 01; qualifying deploy flat 300 kW over the whole lap | REG (mapping decided and recorded) |
| `r27_a5` | R27 with the R26 speed taper kept (the DOC-111 content is not public) | ASSUMED, bracket |
| `r27_a7` | literal 375 kW reading | DERIVED, bracket |
| `r26_l_{fuel,deploy,soc,ers}` | R26 with exactly one R27 change | REG, single-rule rungs |


## Limits (read before quoting a number)

- **T2 only.** These are legal bounds for a public-data car model, not realistic
  team laps (tier T1 is not built). The two tiers are never mixed.
- **Car model.** Drag, grip and lift are fitted to public telemetry. At Monza the
  drag fit failed its registered check, so the car is carried as two bracket
  worlds (fast / slow) rather than one point estimate. Gearing above the measured
  top gear is extrapolated.
- **Geometry.** Corner speeds at Suzuka read about 52 km/h low (median), from the
  curvature resolution of the public position data. The headline windows start at
  corners where the model matches.
- **Realism.** Suzuka T2 laps are slower than the measured pole; Monza T2 laps are
  2.8–6.7 s faster than the measured pole, which was run under a reduced event
  recharge limit, not the 8.5 MJ modelled here.
- **Unpublished documents.** FIA-F1-DOC-034, -058 and -111 and the per-event
  B7.2.1 values are not public. Wherever a result depends on them, it is
  bracketed and labelled ASSUMED.
- **Coverage.** Two circuits and one window each for the rule comparison. The flat-out
  index (D-B) and the hindcast (D-D) are not built yet.


## Repository

```
src/stresstest/rulebook/   rulebook as code: versioned, article-tagged values
src/stresstest/world/      circuits (registry, bracket worlds), OpenF1 loading, geometry
src/stresstest/physics/    vehicle, powertrain, collocation and envelope kernels
src/stresstest/hazard/     hazard windows (credible straights per circuit)
src/stresstest/scenarios/, sweep/   scenario and sweep scaffolding
scripts/                   one script per study; each docstring holds its derivation,
                           registered predictions, checks and run record
tests/                     pytest suite
```

Data (telemetry caches, solver outputs) and figures are not committed.

## Environment

```
uv sync --extra dev
uv run pytest -q
```

Python 3.12, CasADi 3.8. Telemetry comes from OpenF1 / FastF1 and is fetched
locally. Long solves are resumable (one `.npz` per solve); for example:

```
uv run python scripts/ladder_w8.py plan   --circuit monza --window 6 --world fast
uv run python scripts/ladder_w8.py run    --circuit monza --window 6 --world fast
uv run python scripts/ladder_w8.py report --circuit monza --window 6
```