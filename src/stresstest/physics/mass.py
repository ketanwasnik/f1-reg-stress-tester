"""Vehicle minimum mass (Article C4), including the Nominal Tyre Mass.

Pure functions / constants only (Rule 3). Provides the car mass m that the EOM
(grade, inertia) and the grip kernel (weight term) consume. The C4.1 minimum
mass is the whole car INCLUDING driver (C4.5.2's 82 kg driver+ballast floor sits
inside it), so no separate driver term is added.

Provenance 
  Base minimum mass   726 kg (Qualifying / Sprint Qualifying), 724 kg (all
                      other sessions).                          REG  (C4.1)
  Nominal Tyre Mass   46 kg for the fitted set.                 PUBLIC
                      C4.7 defines NTM as the mean mass of 50 new dry tyres per
                      axle, published by the tyre provider; the per-axle values
                      live in FIA-F1-DOC-057 (not available), so the value is not
                      in the TR. Public sources (cross-project decision with FDIP,
                      1 Dec 2026):
                        - the FIA's 2024 estimate: its 768 kg headline minimum was
                          722 kg + 46 kg tyres;
                        - per-set 10.4 kg front / 12.8 kg rear = 46.4 kg
                          (ScuderiaFans), 46 kg to the nearest kg;
                        - The Race: "around 46 kg".
                      Pirelli's published C4.7 value has not been found; the tag
                      becomes REG only if it is. Sweep 44-46 kg via the ntm
                      argument (0.26 % of car mass).
                      v19 and earlier used 44 kg (DERIVED, 768 - 724). That
                      derivation is withdrawn: it is not independent, because the
                      768 kg already contained 46 kg of tyres on a 722 kg base
                      (decision 32, v20 re-baseline).
  Heat Hazard inc.    5 kg at TTCS (Race/Sprint), 2 kg at other sessions, only
                      when a Heat Hazard is declared.           REG  (C4.6)

Only total mass is used (point-mass model, v1); the front/rear NTM split would
be needed only for Stage-4 per-axle load transfer, so DOC-057's absence does
not block the current model.

C4.1 / C4.6 / C4.7 are R27-identical (per the TR), so these values serve both
rule versions.
"""

from __future__ import annotations

# --- REG constants (C4.1) --------------------------------------------------
BASE_MASS_QUALI = 726.0   # kg, Qualifying / Sprint Qualifying           REG C4.1
BASE_MASS_OTHER = 724.0   # kg, all other sessions                       REG C4.1

# --- PUBLIC constant (C4.7 value not in the TR) ----------------------------
# FIA 2024 estimate / per-set 46.4 kg / The Race; sweep 44-46 kg (docstring).
NOMINAL_TYRE_MASS = 46.0  # kg, fitted set (2 front + 2 rear)            PUBLIC

# --- REG constants (C4.6) --------------------------------------------------
HEAT_HAZARD_TTCS = 5.0    # kg, Race / Sprint when declared              REG C4.6
HEAT_HAZARD_OTHER = 2.0   # kg, other sessions when declared             REG C4.6

# Session -> (base minimum mass, heat-hazard increase). The two groupings differ
# (C4.1 splits quali vs rest by base; C4.6 splits TTCS vs rest by increase), so
# each session carries both explicitly rather than deriving one from the other.
_SESSION_TABLE = {
    "qualifying":        (BASE_MASS_QUALI, HEAT_HAZARD_OTHER),
    "sprint_qualifying": (BASE_MASS_QUALI, HEAT_HAZARD_OTHER),
    "practice":          (BASE_MASS_OTHER, HEAT_HAZARD_OTHER),
    "race":              (BASE_MASS_OTHER, HEAT_HAZARD_TTCS),
    "sprint":            (BASE_MASS_OTHER, HEAT_HAZARD_TTCS),
}

SESSIONS = tuple(_SESSION_TABLE)


def min_mass(session, heat_hazard=False, ntm=NOMINAL_TYRE_MASS):
    """Regulation minimum car mass [kg] for a session (C4.1 + C4.6 + C4.7).

    m = base(session) + ntm  [+ heat-hazard increase if declared]

    session      : one of SESSIONS.
    heat_hazard  : True if a Heat Hazard is declared at the Competition (C4.6).
    ntm          : Nominal Tyre Mass [kg]; defaults to the public 46 kg, left
                   as an argument so the 44-46 kg band can be swept.
    Raises ValueError on an unknown session.
    """
    if session not in _SESSION_TABLE:
        raise ValueError(
            f"unknown session {session!r}; expected one of {SESSIONS}"
        )
    base, hh = _SESSION_TABLE[session]
    m = base + ntm
    if heat_hazard:
        m += hh
    return m