# F1 Regulation Stress-Tester (2026–28)

The 2026 F1 cars run about half on electric power, and the rules limit how much
battery energy each lap can use. That leaves teams a lot of freedom in *where*
on the lap they spend it. Two cars can be equally fast and fully legal, yet be
travelling at very different speeds on the same straight.

This project asks how big that gap can get, and whether the 2027 rules make it
bigger or smaller. It solves the fastest legal qualifying lap for the same model
car under the 2026 and 2027 rules, then looks at how far the legal laps around
it can spread.

**See the results:** <https://ketanwasnik.pages.dev/stress-tester/>. The website
explains each study, with its figures, assumptions and limits.

All other figures are in a seperate folder within the repo.

It is **not** a lap-time predictor, a team strategy tool or a race simulator.

## The 2027 forecast

Before any 2027 running, I froze a dated prediction of which way each quantity
moves under the 2027 rules (frozen on 10 December 2026). It is never edited, so real 2027 qualifying data can
prove it right or wrong.

## How it works

- The F1 Technical Regulations are written as code. Each value carries its
  article number and is labelled as taken from the rules, derived, fitted or
  assumed.
- Circuits are built from public telemetry (OpenF1 / FastF1).
- An optimal-control solver finds the fastest legal lap, then pushes speed up and
  down on each straight while staying within a small lap-time margin.
- Every run has its expected result written down beforehand, with pass/fail
  checks. Misses are recorded too.

## Limits

- **A model car, not a real one.** Results compare the two rule sets on the same
  car. A real 2027 car will differ.
- **Drag is unknown.** Public data can't pin down the car's drag, so every result
  is shown for a low-drag and a high-drag car.
- **Reality checks didn't all pass.** The model couldn't be fitted to the real
  2026 car, and at Melbourne it spread its energy saving differently from the
  real car. The website explains each check.
- **Some FIA documents are unpublished.** Where a result depends on them, it is
  shown as a range and labelled as an assumption.
- **Coverage.** Two circuits, qualifying laps only.

## Running it

Python 3.12 and [uv](https://docs.astral.sh/uv/):

```
uv sync --extra dev
uv run pytest -q
```

Telemetry is downloaded locally and is not stored in this repository.

## Folders

```
src/        the rulebook, circuits and physics
scripts/    one script per study
tests/      test suite
forecast/   the frozen 2027 forecast
```

## License

- **Code:** [MIT](LICENSE).
- **Not included:** the FIA regulations belong to the FIA, and only values with
  their article numbers are stored here. OpenF1 / FastF1 data stays under its own
  terms.