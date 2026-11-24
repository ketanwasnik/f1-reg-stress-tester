"""Session -> C5.2.8 quali deploy-curve mapping (stresstest.rulebook.session).

Pins:
1. R26 maps to overtake_inactive and returns the SAME curve the scripts used
   before the kernel existed (A2 behaviour unchanged -> every committed R26
   result is untouched).
2. Every R27-structure version (r27, a1, a5, a7, r26_l_deploy) maps to
   power_limited_quali (decision 25a), even though R27 also carries the race
   overtake_inactive mode — the preference order is load-bearing.
3. R26-structure ladder rungs (r26_l_fuel, r26_l_soc) stay on overtake_inactive.
4. An unknown C5.2.8 structure raises; nothing is silently reused.
5. Effective (C5.2.7-clipped) quali deploy at spot speeds, through the physics
   function the solvers call, for every version the T2 runs use.
"""

from __future__ import annotations

import pytest

from stresstest.physics.powertrain import mguk_deploy_dc
from stresstest.rulebook.loader import RulebookError, load_rulebook
from stresstest.rulebook.models import Rulebook, Tag, TaggedValue
from stresstest.rulebook.session import (QUALI_DEPLOY_PREFERENCE, quali_deploy_curve,
                                         quali_deploy_key)

R27_STRUCTURE = ("r27", "r27_a1", "r27_a5", "r27_a7", "r26_l_deploy")
R26_STRUCTURE = ("r26", "r26_l_fuel", "r26_l_soc", "r26_l_ers")


def _fake(modes) -> Rulebook:
    tv = TaggedValue(value=modes, unit="kW", article="C5.2.8", issue="test",
                     tag=Tag.REG)
    return Rulebook(name="FAKE", values={"C5.2.8": tv}, provenance={"C5.2.8": "fake"})


@pytest.mark.parametrize("version", R26_STRUCTURE)
def test_r26_structure_maps_to_overtake_inactive(version):
    rb = load_rulebook(version)
    assert quali_deploy_key(rb) == "overtake_inactive"


def test_r26_curve_identical_to_pre_kernel_lookup():
    rb = load_rulebook("r26")
    assert quali_deploy_curve(rb) == rb.values["C5.2.8"].value["overtake_inactive"]


@pytest.mark.parametrize("version", R27_STRUCTURE)
def test_r27_structure_maps_to_power_limited_quali(version):
    rb = load_rulebook(version)
    modes = rb.values["C5.2.8"].value
    assert "overtake_inactive" in modes          # the race mode is present ...
    assert quali_deploy_key(rb) == "power_limited_quali"   # ... and NOT picked


def test_preference_order():
    assert QUALI_DEPLOY_PREFERENCE[0] == "power_limited_quali"
    rb = _fake({"overtake_inactive": {"x": 1}, "power_limited_quali": {"x": 2}})
    assert quali_deploy_curve(rb) == {"x": 2}


def test_unknown_structure_raises():
    with pytest.raises(RulebookError, match="quali-mapping decision"):
        quali_deploy_key(_fake({"some_new_mode": {}}))


def test_non_mapping_raises():
    with pytest.raises(RulebookError, match="not a mode mapping"):
        quali_deploy_key(_fake(300.0))


# Effective quali deploy [kW] = min(raw curve, C5.2.7), at v [kph].
# R26: 1800-5v clipped at 350 (knee 290); R27 flat 300; A5 taper from 300 kph;
# A7 375 flat == the R27 C5.2.7 cap; r26_l_deploy: R27 flat 300 under R26's 350
# cap (inert clip). A1 differs from r27 only in the race sector mode.
EXPECTED = {
    "r26":          {200.0: 350.0, 290.0: 350.0, 320.0: 200.0, 344.0: 20.0, 350.0: 0.0},
    "r26_l_fuel":   {200.0: 350.0, 290.0: 350.0, 320.0: 200.0, 344.0: 20.0, 350.0: 0.0},
    "r26_l_soc":    {200.0: 350.0, 290.0: 350.0, 320.0: 200.0, 344.0: 20.0, 350.0: 0.0},
    # R26 curve under the R27 C5.2.7 375 kW clip: 375 below 285 kph (1800 - 5v = 375)
    "r26_l_ers":    {200.0: 375.0, 285.0: 375.0, 290.0: 350.0, 320.0: 200.0, 350.0: 0.0},
    "r26_l_deploy": {200.0: 300.0, 290.0: 300.0, 320.0: 300.0, 344.0: 300.0, 350.0: 300.0},
    "r27":          {200.0: 300.0, 290.0: 300.0, 320.0: 300.0, 344.0: 300.0, 350.0: 300.0},
    "r27_a1":       {200.0: 300.0, 290.0: 300.0, 320.0: 300.0, 344.0: 300.0, 350.0: 300.0},
    "r27_a5":       {200.0: 300.0, 290.0: 300.0, 320.0: 200.0, 344.0: 20.0, 350.0: 0.0},
    "r27_a7":       {200.0: 375.0, 290.0: 375.0, 320.0: 375.0, 344.0: 375.0, 350.0: 375.0},
}


@pytest.mark.parametrize("version", sorted(EXPECTED))
def test_effective_quali_deploy(version):
    rb = load_rulebook(version)
    curve = quali_deploy_curve(rb)
    cap = rb.values["C5.2.7"].value
    for v, want in EXPECTED[version].items():
        got = float(mguk_deploy_dc(v, curve, cap))
        assert got == pytest.approx(want, abs=1e-9), (version, v, got)