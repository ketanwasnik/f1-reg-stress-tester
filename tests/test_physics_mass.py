"""Unit tests for the minimum-mass module (C4.1 + C4.6 + C4.7).

Expected values pre-registered, each re-derived from the TR:
  C4.1  base 726 kg (Qualifying / Sprint Qualifying), 724 kg (all other sessions);
  C4.7  NTM = 46 kg (PUBLIC, not in the TR);
  C4.6  Heat Hazard +5 kg for a TTCS (Race / Sprint), +2 kg for every other session.

  session              base + NTM        + Heat Hazard
  qualifying / SQ      726 + 46 = 772    +2 -> 774
  race / sprint        724 + 46 = 770    +5 -> 775
  practice             724 + 46 = 770    +2 -> 772   (not a TTCS)
"""

import pytest

from stresstest.physics import mass


def test_ntm_value_and_band():
    assert mass.NOMINAL_TYRE_MASS == pytest.approx(46.0)


def test_qualifying_mass():
    assert mass.min_mass("qualifying") == pytest.approx(772.0)


def test_race_mass():
    assert mass.min_mass("race") == pytest.approx(770.0)


def test_sprint_same_as_race():
    assert mass.min_mass("sprint") == mass.min_mass("race")
    assert mass.min_mass("sprint", heat_hazard=True) == mass.min_mass("race", heat_hazard=True)


def test_sprint_qualifying_same_base_as_qualifying():
    assert mass.min_mass("sprint_qualifying") == mass.min_mass("qualifying")


def test_practice_uses_other_base():
    assert mass.min_mass("practice") == pytest.approx(770.0)


def test_heat_hazard_quali_adds_2kg():
    # C4.6: other-session increase is 2 kg
    assert mass.min_mass("qualifying", heat_hazard=True) == pytest.approx(774.0)


def test_heat_hazard_race_adds_5kg():
    # C4.6: TTCS increase is 5 kg
    assert mass.min_mass("race", heat_hazard=True) == pytest.approx(775.0)


def test_heat_hazard_practice_adds_2kg():
    # practice is not a TTCS: +2, so it differs from the race under a Heat Hazard
    assert mass.min_mass("practice", heat_hazard=True) == pytest.approx(772.0)
    assert mass.min_mass("practice", heat_hazard=True) != mass.min_mass("race", heat_hazard=True)


def test_heat_hazard_default_off():
    assert mass.min_mass("race", heat_hazard=False) == mass.min_mass("race")


def test_ntm_is_swappable():
    # the 44-46 kg band is an exposed knob
    assert mass.min_mass("qualifying", ntm=42.0) == pytest.approx(768.0)
    assert mass.min_mass("qualifying", ntm=44.0) == pytest.approx(770.0)
    assert mass.min_mass("qualifying", ntm=46.0) == pytest.approx(772.0)


def test_unknown_session_raises():
    with pytest.raises(ValueError):
        mass.min_mass("warmup")


def test_sessions_tuple_matches_table():
    for s in mass.SESSIONS:
        assert isinstance(mass.min_mass(s), float)