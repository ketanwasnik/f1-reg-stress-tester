"""Two concerns, kept separate:

1. Audit LOGIC, exercised on synthetic in-memory Rulebooks (no YAML): a clean
   REG-only book passes; an ASSUMED value with blank note/source is CAUGHT; a
   fully-documented ASSUMED value passes; a REG value with blank note/source is
   EXEMPT; DERIVED/FITTED are held to the same bar; provenance attributes each
   violation to the layer that supplied it; partial documentation (note but no
   source) names only the missing field.

2. Real versions on disk are CLEAN. The explicit list is the consciously-audited
   set (tripwire discipline: a version enters the audit on purpose). A meta-test
   asserts that explicit list covers every *.yaml actually present in versions/,
   so a newly-added variant cannot silently escape the audit.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from stresstest.rulebook.audit import (
    NON_REG_TAGS,
    AuditViolation,
    audit_rulebook,
    format_violations,
)
from stresstest.rulebook.loader import _VERSIONS_DIR, load_rulebook
from stresstest.rulebook.models import Rulebook, Tag, TaggedValue

# ---------------------------------------------------------------------------
# The set of versions consciously admitted to the real-versions audit.
# Grow this as variants land (r27_a5, r27_a1, ...). The meta-test below fails
# if a *.yaml appears in versions/ that is not listed here.
# ---------------------------------------------------------------------------
AUDITED_VERSIONS: tuple[str, ...] = ("r26", "r27", "r27_a5", "r27_a1", "r27_a7",
                                    "r26_l_fuel", "r26_l_deploy", "r26_l_soc", "r26_l_ers",
                                    "r26_dc_ers325", "r26_dc_ers300", "r26_dc_v0345",
                                    "r26_dc_v0335", "r26_dc_soc35", "r26_dc_soc30")


# ---- helpers: build synthetic Rulebooks directly, bypassing YAML -----------


def _tv(tag: Tag, *, note: str | None = None, source: str | None = None,
        article: str = "C5.2.8") -> TaggedValue:
    return TaggedValue(
        value=1.0,
        unit="kW",
        article=article,
        issue="test",
        tag=tag,
        note=note,
        source=source,
    )


def _book(values: dict[str, TaggedValue],
          provenance: dict[str, str] | None = None,
          name: str = "TEST") -> Rulebook:
    return Rulebook(name=name, values=values, provenance=provenance or {})


# ---- 1. audit logic --------------------------------------------------------


def test_reg_only_book_is_clean():
    rb = _book({
        "C5.2.7": _tv(Tag.REG, article="C5.2.7"),
        "C5.2.8": _tv(Tag.REG, article="C5.2.8"),
    })
    assert audit_rulebook(rb) == []


def test_assumed_blank_note_and_source_is_caught():
    rb = _book({"C5.2.8": _tv(Tag.ASSUMED)})
    violations = audit_rulebook(rb)
    assert len(violations) == 1
    v = violations[0]
    assert v.article == "C5.2.8"
    assert v.tag is Tag.ASSUMED
    assert v.missing == ("note", "source")


def test_documented_assumed_passes():
    rb = _book({
        "C5.2.8": _tv(
            Tag.ASSUMED,
            note="R26 shape scaled to R27 350/300/250 plateaus; sensitivity = Suzuka H1/H2.",
            source="method: R26 C5.2.8 curve shape; DOC-111 gap.",
        )
    })
    assert audit_rulebook(rb) == []


def test_reg_blank_note_and_source_is_exempt():
    # REG needs no note/source — this must NOT be flagged.
    rb = _book({"C5.2.8": _tv(Tag.REG)})
    assert audit_rulebook(rb) == []


def test_derived_and_fitted_held_to_same_bar():
    rb = _book({
        "C1.1.1": _tv(Tag.DERIVED, article="C1.1.1"),
        "C2.2.2": _tv(Tag.FITTED, article="C2.2.2"),
    })
    violations = audit_rulebook(rb)
    tags = {v.tag for v in violations}
    assert tags == {Tag.DERIVED, Tag.FITTED}
    assert all(v.missing == ("note", "source") for v in violations)


def test_partial_documentation_names_only_missing_field():
    # note present, source blank -> only 'source' reported.
    rb = _book({"C5.2.8": _tv(Tag.ASSUMED, note="has a note", source="   ")})
    violations = audit_rulebook(rb)
    assert len(violations) == 1
    assert violations[0].missing == ("source",)

    # source present, note None -> only 'note' reported.
    rb2 = _book({"C5.2.8": _tv(Tag.ASSUMED, note=None, source="has a source")})
    v2 = audit_rulebook(rb2)
    assert len(v2) == 1
    assert v2[0].missing == ("note",)


def test_whitespace_only_counts_as_blank():
    rb = _book({"C5.2.8": _tv(Tag.ASSUMED, note="  \n ", source="\t")})
    violations = audit_rulebook(rb)
    assert violations[0].missing == ("note", "source")


def test_violation_attributed_to_supplying_layer_not_loaded_name():
    # An ASSUMED value whose provenance points at an earlier layer must be
    # flagged against that layer (the file to edit), not the loaded book name.
    rb = _book(
        {"C5.2.8": _tv(Tag.ASSUMED)},
        provenance={"C5.2.8": "r27_a5"},
        name="R27_A5_LOADED",
    )
    violations = audit_rulebook(rb)
    assert violations[0].version == "r27_a5"


def test_version_falls_back_to_name_without_provenance():
    rb = _book({"C5.2.8": _tv(Tag.ASSUMED)}, provenance={}, name="FALLBACK")
    assert audit_rulebook(rb)[0].version == "FALLBACK"


def test_output_is_deterministically_sorted():
    rb = _book(
        {
            "C9.9.9": _tv(Tag.ASSUMED, article="C9.9.9"),
            "C1.1.1": _tv(Tag.FITTED, article="C1.1.1"),
            "C5.2.8": _tv(Tag.DERIVED, article="C5.2.8"),
        }
    )
    arts = [v.article for v in audit_rulebook(rb)]
    assert arts == sorted(arts)


def test_non_reg_tag_set_is_exactly_the_three():
    assert NON_REG_TAGS == frozenset({Tag.DERIVED, Tag.FITTED, Tag.ASSUMED, Tag.SWEEP})
    assert Tag.REG not in NON_REG_TAGS


def test_format_violations_messages():
    assert "clean" in format_violations([])
    v = AuditViolation("r27_a5", "C5.2.8", Tag.ASSUMED, ("note", "source"))
    report = format_violations([v])
    assert "C5.2.8" in report and "ASSUMED" in report and "note and source" in report


# ---- 2. real versions on disk --------------------------------------------


@pytest.mark.parametrize("version", AUDITED_VERSIONS)
def test_real_version_is_clean(version: str):
    rb = load_rulebook(version)
    violations = audit_rulebook(rb)
    assert violations == [], format_violations(violations)


def test_audited_list_covers_every_versions_file():
    """Tripwire: no *.yaml in versions/ may escape the explicit audited list."""
    on_disk = {p.stem for p in _VERSIONS_DIR.glob("*.yaml")}
    listed = set(AUDITED_VERSIONS)
    unaudited = on_disk - listed
    assert not unaudited, (
        f"versions/ contains unaudited file(s): {sorted(unaudited)}. "
        f"Add them to AUDITED_VERSIONS in this test once intentional."
    )