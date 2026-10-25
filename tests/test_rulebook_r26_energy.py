"""R26 rulebook value tests — ES window + recharge (C5.2.9, C5.2.10).

The recharge reductions (7, 4) and the Overtake bonus (+0.5) are the ALLOWED
SET, not a single active value (which is per-event, A6/D8). Tests assert each
REG number, their ordering, and the energy-ledger a-priori bracket (Rule 13):
full-deploy seconds per lap at the C5.2.7 cap — the H2 seed, tested not asserted.
"""

from __future__ import annotations

import pytest

from stresstest.rulebook.loader import load_rulebook
from stresstest.rulebook.models import Tag


@pytest.fixture(scope="module")
def r26():
    return load_rulebook("r26")


# --- C5.2.9 ES state-of-charge window ------------------------------------

def test_c5_2_9_value(r26):
    assert r26["C5.2.9"].value == 4.0
    assert r26["C5.2.9"].unit == "MJ"
    assert r26["C5.2.9"].tag is Tag.REG


# --- C5.2.10 recharge set ------------------------------------------------

def test_c5_2_10_values(r26):
    v = r26["C5.2.10"].value
    assert v["base"] == 8.5
    assert v["reduced_i"] == 7.0
    assert v["quali_floor_ii"] == 4.0      # Iss21 floor (changed from 5.0)
    assert v["overtake_bonus_iii"] == 0.5


def test_c5_2_10_ordering(r26):
    v = r26["C5.2.10"].value
    # floor <= reduced <= base; bonus is additive and positive.
    assert v["quali_floor_ii"] <= v["reduced_i"] <= v["base"]
    assert v["overtake_bonus_iii"] > 0.0


def test_c5_2_10_tag_unit(r26):
    assert r26["C5.2.10"].tag is Tag.REG
    assert r26["C5.2.10"].unit == "MJ"


# --- Energy-ledger a-priori bracket (Rule 13) ----------------------------

def test_energy_ledger_deploy_seconds(r26):
    cap_kw = r26["C5.2.7"].value                 # 350 kW
    recharge = r26["C5.2.10"].value["base"]      # 8.5 MJ
    window = r26["C5.2.9"].value                 # 4.0 MJ
    cap_mw = cap_kw / 1000.0                      # 0.35 MW

    recharge_only_s = recharge / cap_mw
    with_window_s = (recharge + window) / cap_mw
    assert recharge_only_s == pytest.approx(24.3, abs=0.1)
    assert with_window_s == pytest.approx(35.7, abs=0.1)