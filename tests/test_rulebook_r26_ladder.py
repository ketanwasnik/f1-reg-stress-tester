"""Decision-26 single-change ladder (r26_l_*) and the A7 bracket (r27_a7).

Pins:
1. Each ladder rung differs from r26 in EXACTLY its own articles, and those
   entries are identical to r27's (verbatim copy, Rule 2).
2. Tripwire: the R27 overlay's articles = the ladder articles + the documented
   T2-inert set. If an R27 change is added to r27.yaml, this fails until the
   ladder (or the inert list, with its reason) is updated.
3. Fuel pair continuity: C5.2.4 ramp meets C5.2.3 cap at 10500 rpm in the fuel
   rung (why C5.2.3 and C5.2.4 move together).
4. r27_a7 differs from r27 only in C5.2.8 power_limited_quali (300 -> 375 =
   the C5.2.7 value); tag DERIVED with note + source (the audit list covers it).
"""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml

from stresstest.rulebook.loader import load_rulebook
from stresstest.rulebook.models import Tag

_VERSIONS = Path(__file__).resolve().parents[1] / "src" / "stresstest" / "rulebook" / "versions"

LADDER = {
    "r26_l_fuel": {"C5.2.3", "C5.2.4"},
    "r26_l_deploy": {"C5.2.8"},
    "r26_l_soc": {"C5.2.9"},
    "r26_l_ers": {"C5.2.7"},        # added decision 28c (Debug #48: not inert)
}
# R27 changes with no effect on a T2 qualifying lap (reason in the ladder headers):
# C5.2.10 b unused with E(0) pinned full; aero transition time not in the solver;
# C5.12.x not modelled. (C5.2.7 was listed here until decision 28c: the solver bounds
# |P_k| on both signs, and the R26 quali deploy plateau IS C5.2.7 -- Debug #48.)
T2_INERT = {"C5.2.10", "C5.12.6", "C5.12.9", "C3.10.10", "C3.11.6"}


@pytest.fixture(scope="module")
def rb26():
    return load_rulebook("r26")


@pytest.fixture(scope="module")
def rb27():
    return load_rulebook("r27")


def _same(x, y) -> bool:
    """Equal TaggedValues, note modulo trailing whitespace (see the rung test)."""
    return (x.model_copy(update={"note": None}) == y.model_copy(update={"note": None})
            and (x.note or "").rstrip() == (y.note or "").rstrip())


def _diff(a, b) -> set[str]:
    keys = set(a.values) | set(b.values)
    return {k for k in keys
            if k not in a.values or k not in b.values or not _same(a.values[k], b.values[k])}


@pytest.mark.parametrize("stem", sorted(LADDER))
def test_rung_changes_only_its_articles(stem, rb26, rb27):
    rb = load_rulebook(stem)
    assert _diff(rb, rb26) == LADDER[stem]
    for art in LADDER[stem]:
        a, b = rb.values[art], rb27.values[art]
        # note compared modulo trailing whitespace: r27.yaml has no newline at
        # EOF, so YAML clip-chomping drops the final "\n" of its LAST entry's
        # folded note (C5.2.8); a verbatim copy mid-file keeps it.
        assert a.model_copy(update={"note": None}) == b.model_copy(update={"note": None})
        assert (a.note or "").rstrip() == (b.note or "").rstrip()
        assert rb.provenance[art] == stem


@pytest.mark.parametrize("stem", sorted(LADDER))
def test_rung_name_and_base(stem):
    raw = yaml.safe_load((_VERSIONS / f"{stem}.yaml").read_text(encoding="utf-8"))
    assert raw["base"] == "r26"
    assert load_rulebook(stem).name == stem.upper()


def test_tripwire_r27_changes_are_ladder_or_inert():
    raw = yaml.safe_load((_VERSIONS / "r27.yaml").read_text(encoding="utf-8"))
    r27_articles = set(raw["values"])
    ladder_articles = set().union(*LADDER.values())
    assert ladder_articles.isdisjoint(T2_INERT)
    assert r27_articles == ladder_articles | T2_INERT


def test_rungs_are_all_reg():
    for stem, arts in LADDER.items():
        rb = load_rulebook(stem)
        for art in arts:
            assert rb.values[art].tag == Tag.REG, (stem, art)


def test_fuel_rung_continuity_at_10500():
    rb = load_rulebook("r26_l_fuel")
    seg = rb.values["C5.2.4"].value["segments"][0]
    ramp_end = seg["slope"] * seg["in_max"] + seg["intercept"]
    assert seg["in_max"] == 10500.0
    assert ramp_end == pytest.approx(rb.values["C5.2.3"].value["fuel_energy_flow_max"])


def test_a7_changes_only_quali_mode(rb27):
    a7 = load_rulebook("r27_a7")
    assert a7.name == "R27_A7"
    assert _diff(a7, rb27) == {"C5.2.8"}
    m7, m27 = a7.values["C5.2.8"].value, rb27.values["C5.2.8"].value
    assert set(m7) == set(m27)
    assert {k for k in m7 if m7[k] != m27[k]} == {"power_limited_quali"}
    seg = m7["power_limited_quali"]["segments"]
    assert len(seg) == 1 and seg[0]["slope"] == 0.0
    assert seg[0]["intercept"] == rb27.values["C5.2.7"].value   # the C5.2.7 value, copied


def test_a7_is_derived_with_provenance():
    tv = load_rulebook("r27_a7").values["C5.2.8"]
    assert tv.tag == Tag.DERIVED
    assert tv.note and tv.note.strip() and tv.source and tv.source.strip()