# F1 Regulation Stress-Tester (2026–28)

A regulator-side stress-tester for the F1 energy and active-aero regulations. For a
given circuit and rule version it asks: **of all the laps the Technical Regulations
allow, how different can the near-optimal ones be, and how much of the lap is spent
managing energy rather than flat out?** It solves both questions under the 2026 and
the 2027 rules on the same model car, so the two rule versions can be compared on
the same footing.

It is **not** a lap-time optimiser, a team strategy tool or a race predictor. The
lap-time optimum is only the reference point; the output is the set of legal laps
around it.

> **Status: Phase 1 (v20 re-baseline): R27 forecast frozen; figures and findings
> write-up in progress. Phase 2 follows.** The results
> below are a legal bound from a public-data car model (tier T2). They are not
> predictions of what teams will do. Every number carries its rule version,
> circuit and model world; the limits are listed further down.

---

## The question

The 2026 power units are about half electric, and the battery energy per lap is
capped. The deploy and recharge rules therefore leave a lot of freedom in *where*
on the lap the energy is spent. Two cars running equally fast, fully legal laps can
reach very different speeds at the same point on a straight, and in a race that
difference becomes a closing speed between cars.

The regulator's questions are:
- How large can that legal spread be, on a given straight of a given circuit?
- Does a rule change (for example the 2027 package) widen it or narrow it?
- How much of a legal optimal lap is spent rationing energy rather than flat out?

## Method, in one paragraph

A minimum-lap-time optimal-control problem (direct collocation, CasADi + IPOPT)
is solved on a circuit built from public telemetry (OpenF1 / FastF1), under a
rulebook written as code. Each regulation value is versioned, tagged with its
article and issue, and labelled REG / DERIVED / FITTED / ASSUMED / PUBLIC. The
fastest legal lap J\* is the reference. An **envelope solve** then maximises and
minimises the peak speed over a chosen straight (a "window"), subject to every
rule and to a lap time within J\* + ΔT, with ΔT a declared 24.9 ms held across
every circuit, world and rule version. The spread S = φ_max − φ_min is reported at
two recharge caps (8.5 MJ and the 4 MJ qualifying floor). The **flat-out index**
classifies every power-limited point of the reference lap (flat out, part
throttle, harvesting at full throttle, lift) and prices energy management as
dT_EM = T_ref − T_free, where T_free is the same problem with the energy limits
made slack. Every run is multi-start (3 or 8 starts, with nested-pair checks where
two rule sets nest), has a pre-registered prediction and pass/fail checks, and is
recorded, misses included, in its script's docstring.

## Results (v20, T2 legal bound, qualifying)

**The R27 forecast is frozen:** [`forecast/r27_v20_forecast.md`](forecast/r27_v20_forecast.md)
(frozen 2026-12-10, commit `1f4db98`, 407 saved laps, SHA-256 digest
`99fd675c353192fd69da5fe174c8738825fab5c007910a64706acd69dc584a36`). It holds every
row below with its flags and certification notes; `python scripts/freeze_forecast.py
verify` re-hashes its inputs. The same model car is solved under both rule
versions, so each row is a **fixed-car** difference: which way the rule change
moves a quantity on the same car, not what a 2027 car will do.

Worlds *fast* and *slow* bracket the car's drag, which public data cannot fix.

**1. On the same car, R27 raises the peak speed through both windows, in both
worlds and at both caps** (window peak φ_ref, R27 − R26, km/h):

| Window | Cap | fast | slow |
|---|---|---|---|
| Suzuka W8 (to Spoon) | 8.5 MJ | +5.8 | +9.6 |
| Suzuka W8 | 4 MJ | +8.2 | +4.7 |
| Monza W6 (main straight) | 8.5 MJ | +46.4 | +5.6 |
| Monza W6 | 4 MJ | +21.1 | +11.1 |

**2. Whether R27 adds or removes energy management at Monza depends on the car's
drag** (dT_EM, R27 − R26, s; model-only):

| Circuit | Cap | fast | slow |
|---|---|---|---|
| Suzuka | 8.5 MJ | −0.461 | −1.196 |
| Suzuka | 4 MJ | −0.834 | −1.560 |
| Monza | 8.5 MJ | **+0.387** | −1.331 |
| Monza | 4 MJ | **+0.707** | −1.582 |

On the low-drag car, R27's energy-free Monza lap runs much faster on the
straights, so the energy-limited lap has more speed to ration. The sign therefore
follows a parameter that only the teams know.

**3. The legal optimum never lifts and coasts:** no LIFT on any of the 44
reference laps (worst 0.000 %).

**4. Top speed at Monza, and the unpublished taper.** The 2027 Technical
Regulations refer speed-dependent deploy limits to FIA-F1-DOC-111, which is not
public. With the flat 300 kW quali cap, whole-lap top speed at 8.5 MJ goes from
353.1 to 399.5 km/h (fast) and from 341.1 to 346.8 km/h (slow). If DOC-111 keeps a
taper like bracket `r27_a5`, it falls to 347.0 (fast) and 327.3 km/h (slow).

**5. The spread does not move the same way at both circuits.** The 4 MJ spread S₄
widens at Monza (+19.7 km/h fast, +6.4 slow) but not at Suzuka (+1.2 fast, below
resolution; −1.9 slow).

Rows that rest on less certain laps are flagged in the forecast file (for example
Suzuka slow at 8.5 MJ, which is reference-sensitive). Full run records, checks and
missed predictions: the docstrings of `scripts/ladder_w8.py` (spread) and
`scripts/flatout_index.py` (flat-out index).

> **Correction.** Earlier versions of this README quoted results computed under
> readings of the 2026 qualifying rules that were later withdrawn: the deploy curve,
> the +0.5 MJ Recharge and the minimum mass (see Rule versions). Those results are
> superseded and should not be quoted; their records stay in the script
> docstrings, labelled v19.

## Rule versions

| Stem | What it is | Tag |
|---|---|---|
| `r26` | 2026 Section C Issue 21 / Section B Issue 09. Qualifying is a lap-time classified session, so Overtake is enabled and active: deploy follows C5.2.8 ii clipped by C5.2.7 (350 kW to 337.5 km/h, 0 at 355). No +0.5 MJ Recharge in qualifying (B7.2.1 b v applies to total-time classified sessions only). | REG |
| `r27` | 2027 Section C Issue 04 / Section B Issue 01; qualifying deploy C5.2.8 ii, flat 300 kW | REG |
| `r27_a5` | R27 capped by an R26-shaped speed taper (300 kW to 300 km/h, 0 at 345), standing in for the unpublished DOC-111 curves | ASSUMED, bracket |
| `r27_a7` | literal 375 kW reading (C5.2.7) | DERIVED, bracket |
| `r26_l_{fuel,deploy,soc,ers}` | R26 with exactly one R27 change | REG, single-rule rungs |

Car mass in qualifying: 726 kg + 46 kg Nominal Tyre Mass = 772 kg (C4.1; the tyre
mass is a public estimate, tagged PUBLIC).

## Limits (read before quoting a number)

- **T2 only.** These are legal bounds for a public-data car model, not realistic
  team laps (tier T1 is not built). The two tiers are never mixed.
- **One fixed car.** A 2027 car will differ from the model car. Rows tagged
  *direction* in the forecast say which way the rule moves a quantity on the same
  car; rows tagged *model-only* (spread, dT_EM, flat-out share) exist only inside
  the model.
- **Car model.** Drag could not be fitted reliably from public telemetry, so every
  circuit is solved in two bracket worlds (fast / slow) rather than one point
  estimate. Grip is fitted to Suzuka telemetry; at Monza it is bracketed with the
  drag (×1.1 in the fast world, ×0.9 in the slow). Gearing above the measured top
  gear is extrapolated.
- **Geometry.** Corner speeds at Suzuka read low, from the curvature resolution of
  the public position data. The headline windows start at corners where the model
  matches.
- **Unpublished documents.** FIA-F1-DOC-034, -058 and -111 and the per-event
  B7.2.1 values are not public. Wherever a result depends on them, it is
  bracketed and labelled ASSUMED. The R26 qualifying curve is the regulation text
  before any per-circuit adjustment under B7.2.1 b ii.
- **Coverage.** Two circuits, one window each, qualifying only.

## What comes next (Phase 2)

1. **Gate 1:** one fitted 2026 car whose drag and power are identified separately,
   which would settle result 2's sign at Monza.
2. **D-A:** a two-car closing-speed map.
3. **Hindcast** against the 2026 season.
4. **D-C:** a rule-knob sweep, ranked by hazard removed per tenth of lap time.
5. A full forecast, write-up and results explorer.

## Repository

```
src/stresstest/rulebook/   rulebook as code: versioned, article-tagged values
src/stresstest/world/      circuits (registry, bracket worlds), OpenF1 loading, geometry
src/stresstest/physics/    vehicle, powertrain, collocation and envelope kernels
src/stresstest/hazard/     hazard windows (credible straights) and the flat-out index
src/stresstest/scenarios/, sweep/   scenario and sweep scaffolding
scripts/                   one script per study; each docstring holds its derivation,
                           registered predictions, checks and run record
tests/                     pytest suite
forecast/                  the frozen R27 forecast (Markdown + JSON with input hashes)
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
uv run python scripts/freeze_forecast.py verify
```