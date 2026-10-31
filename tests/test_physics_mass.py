"""Unit tests for the minimum-mass module (C4.1 + C4.6 + C4.7).

Expected values pre-registered (Rule 25): base masses from the TR (REG), NTM =
44 kg (DERIVED, 768 - 724), heat-hazard increases from C4.6 (REG).
"""

import pytest

from stresstest.physics import mass


def test_gate1_qualifying_mass():
    # Gate 1: 2026 Japan Qualifying, no heat hazard -> 726 + 44 = 770
    assert mass.min_mass("qualifying") == pytest.approx(770.0)


def test_race_mass_matches_published_total():
    # 724 + 44 = 768, the published headline minimum (the cross-check)
    assert mass.min_mass("race") == pytest.approx(768.0)


def test_sprint_qualifying_same_base_as_qualifying():
    assert mass.min_mass("sprint_qualifying") == mass.min_mass("qualifying")


def test_practice_uses_other_base():
    assert mass.min_mass("practice") == pytest.approx(724.0 + 44.0)


def test_heat_hazard_quali_adds_2kg():
    # C4.6: other-session increase is 2 kg
    assert mass.min_mass("qualifying", heat_hazard=True) == pytest.approx(772.0)


def test_heat_hazard_race_adds_5kg():
    # C4.6: TTCS increase is 5 kg
    assert mass.min_mass("race", heat_hazard=True) == pytest.approx(773.0)


def test_heat_hazard_default_off():
    assert mass.min_mass("race", heat_hazard=False) == mass.min_mass("race")


def test_ntm_is_swappable():
    # the +/-2 kg band is an exposed knob
    assert mass.min_mass("qualifying", ntm=42.0) == pytest.approx(768.0)
    assert mass.min_mass("qualifying", ntm=46.0) == pytest.approx(772.0)


def test_unknown_session_raises():
    with pytest.raises(ValueError):
        mass.min_mass("warmup")


def test_sessions_tuple_matches_table():
    for s in mass.SESSIONS:
        assert isinstance(mass.min_mass(s), float)