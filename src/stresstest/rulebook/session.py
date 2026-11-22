"""Session -> C5.2.8 deploy-curve mapping (one source for every solver and script).

Qualifying is the only session the T2 tier solves. Which C5.2.8 mode governs a
qualifying flying lap is a reading of the regulations, recorded as a decision,
and it differs by rule STRUCTURE rather than by version name:

  R26 structure (no Quali-specific mode):
      quali -> "overtake_inactive"   (A2, handover v10: B7.2.2 / B7.2.3 tie
      Overtake to the race / sprint, so a qualifying lap is Overtake-not-active,
      C5.2.8 i).
  R27 structure (C5.2.8 ii states a Quali/SQ cap):
      quali -> "power_limited_quali" (decision 25a (c), handover v18: the cap is
      applied over the WHOLE flying lap; the literal "only within a
      power-limited period" reading is the r27_a7 bracket, ambiguity A7).

The rule is structural so that every overlay built on either base maps
correctly without a per-name table: the decision-26 ladder files (r26_l_fuel,
r26_l_soc keep the R26 C5.2.8 -> overtake_inactive; r26_l_deploy carries the
R27 C5.2.8 -> power_limited_quali) and the R27 variants (a1, a5, a7). A C5.2.8
entry carrying neither mode raises: a new structure (e.g. R28) is a new
decision, never a silent reuse.

Pure lookup on an already-loaded Rulebook; no regulation value is read or
changed here.
"""

from __future__ import annotations

from stresstest.rulebook.loader import RulebookError
from stresstest.rulebook.models import Rulebook

# Ordered: the first mode present in the C5.2.8 entry is the quali mode.
# power_limited_quali first: R27 also carries overtake_inactive (the RACE
# Overtake-not-active cap), which must NOT be picked for qualifying.
QUALI_DEPLOY_PREFERENCE: tuple[str, ...] = ("power_limited_quali", "overtake_inactive")


def quali_deploy_key(rb: Rulebook) -> str:
    """The C5.2.8 mode key that governs a qualifying flying lap under `rb`."""
    modes = rb.values["C5.2.8"].value
    if not isinstance(modes, dict):
        raise RulebookError(f"{rb.name}: C5.2.8 value is not a mode mapping")
    for key in QUALI_DEPLOY_PREFERENCE:
        if key in modes:
            return key
    raise RulebookError(
        f"{rb.name}: C5.2.8 has none of {QUALI_DEPLOY_PREFERENCE} "
        f"(modes: {sorted(modes)}); a new C5.2.8 structure needs its own "
        f"quali-mapping decision")


def quali_deploy_curve(rb: Rulebook) -> dict:
    """The raw C5.2.8 qualifying deploy curve (piecewise_linear mapping).

    Raw = before the C5.2.7 clip; the physics layer applies min(curve, C5.2.7).
    """
    return rb.values["C5.2.8"].value[quali_deploy_key(rb)]