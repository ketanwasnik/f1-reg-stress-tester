"""Non-REG provenance audit

The `note` and `source` fields on TaggedValue are optional at the model level,
because a REG value read straight from the TR needs no explanation beyond its
article + issue tags. But any value that is NOT read from the regulations — a
DERIVED, FITTED, or ASSUMED value — must carry its reasoning: a derivation,
a fit method + target + CI, or an assumption's range + sensitivity (`note`),
and a reference (`source`). This module enforces that split.

It is the enforcement the `note/source` decision deferred, triggered by the
first non-REG value entering the project (A5, the R27 deploy-curve variant).

The audit reads only tags and metadata off an already-composed Rulebook; it
does not touch, interpret, or re-read any regulation value. Each violation is
reported against the *layer that supplied the value* (via Rulebook.provenance),
not the loaded version name — so an ASSUMED value inherited from an earlier
overlay is flagged against the file you would actually edit to fix it.
"""

from __future__ import annotations

from dataclasses import dataclass

from stresstest.rulebook.models import Rulebook, Tag, TaggedValue

# Tags that require a note + source. REG is exempt (article + issue suffice).
# SWEEP (decision 89): a D-C knob point names its TR anchor like any non-REG value.
NON_REG_TAGS: frozenset[Tag] = frozenset({Tag.DERIVED, Tag.FITTED, Tag.ASSUMED,
                                          Tag.SWEEP})


@dataclass(frozen=True)
class AuditViolation:
    """One non-REG value missing required provenance detail.

    `version`  the layer stem that supplied the value (e.g. 'r27_a5'), from
               Rulebook.provenance — the file to edit to fix it. Falls back to
               the Rulebook name if provenance has no entry for the article.
    `article`  the governing article id (e.g. 'C5.2.8').
    `tag`      the non-REG tag that triggered the requirement.
    `missing`  which required fields are absent/blank: subset of {'note','source'}.
    """

    version: str
    article: str
    tag: Tag
    missing: tuple[str, ...]

    def __str__(self) -> str:
        fields = " and ".join(self.missing)
        return (
            f"{self.version}: {self.article} [{self.tag.value}] "
            f"missing {fields}"
        )


def _blank(s: str | None) -> bool:
    """True if a provenance field is absent or whitespace-only."""
    return s is None or not s.strip()


def _missing_fields(tv: TaggedValue) -> tuple[str, ...]:
    """Required provenance fields absent on a non-REG value, in a fixed order."""
    missing: list[str] = []
    if _blank(tv.note):
        missing.append("note")
    if _blank(tv.source):
        missing.append("source")
    return tuple(missing)


def audit_rulebook(rb: Rulebook) -> list[AuditViolation]:
    """Return every non-REG value in `rb` that lacks a non-empty note + source.

    REG values are exempt. The returned list is empty iff the rulebook is clean.
    Deterministic: sorted by (article, version) so output is stable across runs.
    """
    violations: list[AuditViolation] = []
    for article in rb.articles():  # sorted
        tv = rb.values[article]
        if tv.tag not in NON_REG_TAGS:
            continue
        missing = _missing_fields(tv)
        if missing:
            version = rb.provenance.get(article, rb.name)
            violations.append(
                AuditViolation(
                    version=version,
                    article=article,
                    tag=tv.tag,
                    missing=missing,
                )
            )
    violations.sort(key=lambda v: (v.article, v.version))
    return violations


def format_violations(violations: list[AuditViolation]) -> str:
    """Human-readable multi-line report, for a test failure message or CLI."""
    if not violations:
        return "non-REG audit: clean (no violations)."
    lines = [f"non-REG audit: {len(violations)} violation(s):"]
    lines.extend(f"  - {v}" for v in violations)
    return "\n".join(lines)