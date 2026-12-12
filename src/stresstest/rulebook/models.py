"""Typed schema for rulebook-as-code.

Every regulation value is a TaggedValue carrying its provenance. The tag
vocabulary and the required fields are enforced here by pydantic, so a value
that is missing a field or carries an unknown tag fails to load rather than
entering the model silently 

Provenance tags
---------------
REG      Read from the supplied Technical/Sporting Regulations, cited by article.
DERIVED  Computed from first principles, with a written derivation + reference.
FITTED   Estimated from public data, with a stated method, target and CI.
ASSUMED  Used only when none of the above is possible: physically central value,
         an explicit range, and a sensitivity sweep. PRESS-UNVERIFIED values
         (R26-pre, A4) are ASSUMED with the press source named in `source`.
"""

from __future__ import annotations

import enum
from typing import Any

from pydantic import BaseModel, ConfigDict, Field, field_validator


class Tag(str, enum.Enum):
    """Provenance of a value. The only five permitted tags.

    SWEEP (decision 89): a D-C rule-knob point that is not TR text, a value placed
    on a knob axis by a registered sweep. It names its TR anchor in `note` and
    `source` (the audit requires both) and is never reported as a regulation value.
    """

    REG = "REG"
    DERIVED = "DERIVED"
    FITTED = "FITTED"
    ASSUMED = "ASSUMED"
    SWEEP = "SWEEP"


class TaggedValue(BaseModel):
    """One regulation quantity with full provenance.

    `value` is deliberately typed `Any`: a quantity may be a scalar (350.0),
    a string expression evaluated downstream ("1800 - 5*v"), or a structured
    object (a piecewise deploy curve as a list of segments). The loader does
    not interpret `value`; the physics layer that consumes a given article
    knows its shape. What is enforced here is that provenance is complete.
    """

    model_config = ConfigDict(extra="forbid", frozen=True)

    value: Any = Field(..., description="Scalar, expression string, or structured value.")
    unit: str = Field(..., description="SI-consistent unit string, or 'dimensionless'.")
    article: str = Field(..., description="Governing article, e.g. 'C5.2.7'.")
    issue: str = Field(
        ...,
        description="Rulebook issue the value was read from, e.g. '2027 C Iss04'.",
    )
    tag: Tag = Field(..., description="Provenance: REG / DERIVED / FITTED / ASSUMED.")

    # Optional provenance detail, required-in-spirit for non-REG tags. Not
    # enforced as mandatory here (some REG values need no note); the rulebook
    # audit at build time checks that every non-REG value carries one.
    note: str | None = Field(
        default=None,
        description="Derivation, fit method+target+CI, or assumption range+sensitivity.",
    )
    source: str | None = Field(
        default=None,
        description="Reference: textbook/paper for DERIVED, dataset for FITTED, "
        "press URL for a PRESS-UNVERIFIED ASSUMED value.",
    )

    @field_validator("unit", "article", "issue")
    @classmethod
    def _non_empty(cls, v: str) -> str:
        if not v or not v.strip():
            raise ValueError("must be a non-empty string")
        return v


class Rulebook(BaseModel):
    """A fully-composed rulebook version: article id -> TaggedValue.

    `name` is the version (R26, R27, ...). `values` is the flat article map
    after base + delta overlays have been composed. `provenance` records which
    source layer each article's value came from, so the composition is
    auditable (handover D6: delta overlays, no silent double-definition).
    """

    model_config = ConfigDict(frozen=True)

    name: str
    values: dict[str, TaggedValue]
    provenance: dict[str, str] = Field(
        default_factory=dict,
        description="article id -> layer file it was resolved from.",
    )

    def __getitem__(self, article: str) -> TaggedValue:
        return self.values[article]

    def get(self, article: str, default: TaggedValue | None = None) -> TaggedValue | None:
        return self.values.get(article, default)

    def articles(self) -> list[str]:
        return sorted(self.values)