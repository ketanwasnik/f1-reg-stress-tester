"""Per-circuit zone and line registry on the arc-length axis.

Option A (published-anchored): the FIA event map defines the Straight Mode
Zones and the Overtake Detection/Activation geometry; we anchor them onto s
using the structural segmentation. Every position carries a provenance tag
(Rule 7 applied to geometry):
  REG     - fixed by definition (Control line = start/finish = s=0)
  DERIVED - located from our own segmentation (the Straight Mode Zones; the
            Activation line at the main-straight start)
  SWEPT   - a per-event value not publicly stated as a lap-distance, handled by
            a parameter sweep (the Detection line; the C5.2.8-iii power-limited
            sectors, which the map does not show at all)
"""
from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class Line:
    name: str
    s: float
    tag: str
    note: str = ""


@dataclass(frozen=True)
class Zone:
    name: str
    s0: float
    s1: float
    length: float
    wraps: bool
    tag: str
    note: str = ""


@dataclass(frozen=True)
class CircuitZones:
    circuit: str
    lap_length: float
    control_line: Line
    straight_mode_zones: list
    overtake_activation: Line
    overtake_detection: Line
    power_limited_sectors_swept: bool


def build_suzuka_zones(segments, lap_length) -> CircuitZones:
    """Assemble Suzuka's published zones/lines, anchored to the segmentation.

    Suzuka (2026 map): two Straight Mode Zones = the main straight (wraps s=0)
    and the Spoon->130R back straight; Overtake Activation at the main-straight
    start (map: T18); Overtake Detection near the chicane entry (map: ~T16) with
    no public lap-distance, so SWEPT over the chicane approach; power-limited
    sectors not shown -> SWEPT.
    """
    straights = [sg for sg in segments if sg.kind == "straight"]
    if not straights:
        raise ValueError("no straights in segmentation")
    ranked = sorted(straights, key=lambda sg: sg.length, reverse=True)
    wrapped = [sg for sg in straights if sg.wraps]
    main = wrapped[0] if wrapped else ranked[0]
    back = next(sg for sg in ranked if sg is not main)

    smz = [
        Zone("main_straight", main.s0, main.s1, main.length, main.wraps,
             "DERIVED", "Straight Mode Zone 1 (map: T18->T1)"),
        Zone("back_straight", back.s0, back.s1, back.length, back.wraps,
             "DERIVED", "Straight Mode Zone 2 (map: Spoon->130R)"),
    ]
    control = Line("control_line", 0.0, "REG", "start/finish = s=0")
    activation = Line("overtake_activation", main.s0, "DERIVED",
                      "main-straight start (map: T18)")
    det_s = (back.s1 + main.s0) / 2.0
    detection = Line("overtake_detection", det_s, "SWEPT",
                     f"chicane region (map ~T16); swept over [{back.s1:.0f}, {main.s0:.0f}]")
    return CircuitZones(
        circuit="Suzuka", lap_length=float(lap_length),
        control_line=control, straight_mode_zones=smz,
        overtake_activation=activation, overtake_detection=detection,
        power_limited_sectors_swept=True,
    )