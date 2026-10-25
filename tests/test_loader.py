"""Loader-merge unit tests (handover D6, Rule 12: boolean diagnostics).

These test the composition MECHANISM against fixtures only — no regulation
values are asserted here. Real article values get their own per-article tests
when the R26/R27 YAML is written.

Covered:
  - base + delta compose: all articles present, delta overrides win
  - provenance: delta touched only the articles it declared, base kept the rest
  - typed rejection: a value missing its tag fails to load
  - typed rejection: an unknown tag fails to load
  - typed rejection: an extra/unknown key fails to load
  - article-key / article-field mismatch is caught
  - a cyclic base chain is caught
"""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml

from stresstest.rulebook.loader import RulebookError, load_rulebook
from stresstest.rulebook.models import Tag

FIXTURES = Path(__file__).parent / "fixtures"


def _write(tmp_path: Path, stem: str, doc: dict) -> None:
    (tmp_path / f"{stem}.yaml").write_text(yaml.safe_dump(doc), encoding="utf-8")


# --------------------------------------------------------------------------
# Composition
# --------------------------------------------------------------------------

def test_base_alone_loads():
    rb = load_rulebook("base_demo", versions_dir=FIXTURES)
    assert rb.articles() == ["X1", "X2"]
    assert rb["X1"].value == 100.0
    assert rb["X2"].value == 4.0
    assert all(src == "base_demo" for src in rb.provenance.values())


def test_delta_overlay_composes():
    rb = load_rulebook("delta_demo", versions_dir=FIXTURES)
    # all three articles present
    assert rb.articles() == ["X1", "X2", "X3"]
    # delta overrode X2
    assert rb["X2"].value == 4.5
    # delta added X3
    assert rb["X3"].value == 375.0
    # base value for untouched X1 survived
    assert rb["X1"].value == 100.0


def test_provenance_records_resolving_layer():
    rb = load_rulebook("delta_demo", versions_dir=FIXTURES)
    # X1 came from base; X2 and X3 from the delta — the delta touched ONLY
    # the articles it declared (D6: no silent spillover).
    assert rb.provenance["X1"] == "base_demo"
    assert rb.provenance["X2"] == "delta_demo"
    assert rb.provenance["X3"] == "delta_demo"


def test_version_name_is_the_requested_layer():
    rb = load_rulebook("delta_demo", versions_dir=FIXTURES)
    assert rb.name == "DELTA_DEMO"


# --------------------------------------------------------------------------
# Typed rejection — the schema makes an untagged value a load error (Rule 23)
# --------------------------------------------------------------------------

def test_missing_tag_is_rejected(tmp_path):
    _write(tmp_path, "bad", {
        "version": "BAD",
        "values": {"Y1": {"value": 1.0, "unit": "kW", "article": "Y1",
                           "issue": "x"}},  # no tag
    })
    with pytest.raises(RulebookError, match="failed validation"):
        load_rulebook("bad", versions_dir=tmp_path)


def test_unknown_tag_is_rejected(tmp_path):
    _write(tmp_path, "bad", {
        "version": "BAD",
        "values": {"Y1": {"value": 1.0, "unit": "kW", "article": "Y1",
                           "issue": "x", "tag": "GUESSED"}},
    })
    with pytest.raises(RulebookError, match="failed validation"):
        load_rulebook("bad", versions_dir=tmp_path)


def test_extra_key_is_rejected(tmp_path):
    _write(tmp_path, "bad", {
        "version": "BAD",
        "values": {"Y1": {"value": 1.0, "unit": "kW", "article": "Y1",
                           "issue": "x", "tag": "REG", "typo_field": 9}},
    })
    with pytest.raises(RulebookError, match="failed validation"):
        load_rulebook("bad", versions_dir=tmp_path)


def test_article_key_field_mismatch_is_rejected(tmp_path):
    _write(tmp_path, "bad", {
        "version": "BAD",
        "values": {"Y1": {"value": 1.0, "unit": "kW", "article": "Y2",
                           "issue": "x", "tag": "REG"}},
    })
    with pytest.raises(RulebookError, match="does not match"):
        load_rulebook("bad", versions_dir=tmp_path)


# --------------------------------------------------------------------------
# Structural errors
# --------------------------------------------------------------------------

def test_missing_base_is_rejected(tmp_path):
    _write(tmp_path, "orphan", {
        "version": "ORPHAN", "base": "nonexistent",
        "values": {"Y1": {"value": 1.0, "unit": "kW", "article": "Y1",
                           "issue": "x", "tag": "REG"}},
    })
    with pytest.raises(RulebookError, match="not found"):
        load_rulebook("orphan", versions_dir=tmp_path)


def test_cyclic_base_chain_is_rejected(tmp_path):
    _write(tmp_path, "a", {"version": "A", "base": "b", "values": {}})
    _write(tmp_path, "b", {"version": "B", "base": "a", "values": {}})
    with pytest.raises(RulebookError, match="cyclic"):
        load_rulebook("a", versions_dir=tmp_path)


def test_all_four_tags_accepted(tmp_path):
    vals = {}
    for i, t in enumerate(Tag):
        vals[f"Z{i}"] = {"value": float(i), "unit": "kW", "article": f"Z{i}",
                         "issue": "x", "tag": t.value}
    _write(tmp_path, "ok", {"version": "OK", "values": vals})
    rb = load_rulebook("ok", versions_dir=tmp_path)
    assert {rb[a].tag for a in rb.articles()} == set(Tag)
