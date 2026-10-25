# F1 Regulation Stress-Tester (2026–28)

A public, adversarial stress-tester for F1 energy and active-aero regulations.
It searches the space of everything the Technical Regulations legally allow and
finds the worst outcomes — safety and spectacle — per circuit, per rule version.

This is a **regulator-side tool**, not a lap-time optimiser, a team strategy
tool, or a race predictor.

> Stub README. The full write-up (goal, prior art, rulebook citations,
> ambiguities and limits) is produced at Stage 9.

## Status

Stage 0–1: repository, environment, and rulebook-as-code.

## Environment

```
uv sync --extra dev
```

Python 3.12. Run modules and tests with:

```
uv run python -m stresstest.<module>
uv run pytest tests/test_<module>.py
```

## Rulebook-as-code

Regulation values live as versioned, article-tagged, machine-readable
constraints under `src/stresstest/rulebook/versions/`. Every value carries its
article, issue and a provenance tag (REG / DERIVED / FITTED / ASSUMED); an
untagged value is a defect and fails to load.

Verbatim regulation clause text is **not** in this repository — only the
extracted values with their article references.
