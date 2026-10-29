"""Zone/line registry builder tests (synthetic segments, no network)."""
import pytest

from stresstest.world.segment import Segment
from stresstest.world.zones import build_suzuka_zones


def _suzuka_like():
    return [
        Segment("corner", 600, 650, 50, 625, 0.02, False),
        Segment("straight", 4014, 4890, 876, 4450, 0.0, False),   # back straight
        Segment("corner", 5300, 5600, 300, 5450, 0.03, False),    # chicane
        Segment("straight", 5609, 637, 787, 6100, 0.0, True),     # main, wraps s=0
    ]


def test_control_line_is_reg_at_zero():
    cz = build_suzuka_zones(_suzuka_like(), 5759.0)
    assert cz.control_line.s == 0.0 and cz.control_line.tag == "REG"


def test_two_straight_mode_zones():
    cz = build_suzuka_zones(_suzuka_like(), 5759.0)
    assert len(cz.straight_mode_zones) == 2


def test_main_straight_is_the_wrapped_one():
    cz = build_suzuka_zones(_suzuka_like(), 5759.0)
    main = cz.straight_mode_zones[0]
    assert main.name == "main_straight" and main.wraps and main.tag == "DERIVED"


def test_back_straight_is_longest_nonwrapped():
    cz = build_suzuka_zones(_suzuka_like(), 5759.0)
    back = cz.straight_mode_zones[1]
    assert back.name == "back_straight" and back.length == 876 and not back.wraps


def test_activation_at_main_straight_start():
    cz = build_suzuka_zones(_suzuka_like(), 5759.0)
    assert cz.overtake_activation.s == 5609 and cz.overtake_activation.tag == "DERIVED"


def test_detection_is_swept_in_chicane():
    cz = build_suzuka_zones(_suzuka_like(), 5759.0)
    assert cz.overtake_detection.tag == "SWEPT"
    assert 4890 <= cz.overtake_detection.s <= 5609


def test_power_limited_sectors_swept():
    cz = build_suzuka_zones(_suzuka_like(), 5759.0)
    assert cz.power_limited_sectors_swept is True


def test_raises_without_straights():
    with pytest.raises(ValueError):
        build_suzuka_zones([Segment("corner", 0, 100, 100, 50, 0.02, False)], 5759.0)