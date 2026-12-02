"""Setup stamp on every saved lap, and the guard every lap loader applies.

A saved lap is only comparable with laps solved under the same regulation reading
and the same car. Two setup choices have changed under existing result folders
(decision 32, v20 re-baseline):

  - the qualifying C5.2.8 mode (A2 withdrawn: R26 quali overtake_inactive ->
    overtake_active, rulebook.session);
  - the car mass (Nominal Tyre Mass 44 -> 46 kg, physics.mass).

The folder names do not change with either, so a planner would see a v19 lap as
"done" and a report would mix the two readings (the same trap as the 100 m/s cap
grid, where the old laps had to be moved aside). Every save therefore records the
stamp below, and every loader refuses a lap whose stamp is missing or differs from
what the current code gives for the same rule version.

Stamp fields:
  stamp_rules        rulebook name the lap was solved under (e.g. "R26")  checked via:
  quali_deploy_key   C5.2.8 mode used for qualifying          == session.quali_deploy_key
                                                                  (current code, that rule)
  mass_kg            car mass m used in the solve             == mass.min_mass("qualifying")
  stamp_q_d, stamp_mu, stamp_q_l   the fitted world (recorded only: the loaders do not
                     know the circuit / world, and the world registry is re-fitted in
                     v20 step 3)
  stamp_v_grid_hi    top of the cap-table speed grid the lap was solved on [m/s]
                     (recorded only, decision 37 (b)). Not checked: no saved lap can
                     have used extrapolated caps (mesh_convergence.check_grid refuses
                     it before the save), so a grid change can only reach an old lap
                     through the interpolant shape below the old top, which the grid
                     change's own registered table check measures (grid_preflight.py
                     T1). Laps saved before decision 37 carry no such field.

Pure (no I/O). The rulebook load per rule name is cached.
"""

from __future__ import annotations

from functools import lru_cache

from stresstest.physics.mass import min_mass
from stresstest.rulebook.loader import RulebookError, load_rulebook
from stresstest.rulebook.session import quali_deploy_key

CHECKED_KEYS = ("stamp_rules", "quali_deploy_key", "mass_kg")
MASS_TOL_KG = 1e-9


class StaleLapError(ValueError):
    """A saved lap was solved under a different setup from the current code."""


def make_stamp(rb, m, q_d=float("nan"), mu=float("nan"), q_l=float("nan"),
               v_grid_hi=float("nan")) -> dict:
    """The stamp for a lap solved under rulebook rb with car mass m [kg] on a cap
    grid topping out at v_grid_hi [m/s] (recorded only)."""
    return dict(stamp_rules=str(rb.name), quali_deploy_key=quali_deploy_key(rb),
                mass_kg=float(m), stamp_q_d=float(q_d), stamp_mu=float(mu),
                stamp_q_l=float(q_l), stamp_v_grid_hi=float(v_grid_hi))


@lru_cache(maxsize=None)
def expected_deploy_key(rules_name: str) -> str:
    """The quali C5.2.8 mode the CURRENT code gives for a rulebook name."""
    return quali_deploy_key(load_rulebook(rules_name.lower()))


def expected_mass_kg() -> float:
    """The car mass the CURRENT code solves qualifying with."""
    return float(min_mass("qualifying"))


def stamp_problem(d) -> str | None:
    """Why the lap dict d may not be used under the current setup, or None if it may.
    d: a loaded .npz as a dict (0-d arrays or scalars)."""
    missing = [k for k in CHECKED_KEYS if k not in d]
    if missing:
        return f"no setup stamp ({', '.join(missing)} missing): solved before v20"
    rules = str(d["stamp_rules"])
    key = str(d["quali_deploy_key"])
    try:
        want = expected_deploy_key(rules)
    except RulebookError:
        return f"rulebook {rules!r} in the stamp is not in this code"
    if key != want:
        return f"quali deploy {key!r}, current code gives {want!r} for {rules}"
    m, m_want = float(d["mass_kg"]), expected_mass_kg()
    if abs(m - m_want) > MASS_TOL_KG:
        return f"mass {m:g} kg, current code solves at {m_want:g} kg"
    return None


def check_stamp(d, where) -> None:
    """Raise StaleLapError if d may not be used under the current setup."""
    problem = stamp_problem(d)
    if problem is not None:
        raise StaleLapError(
            f"{where}: {problem}. Move the old result folders aside to *_v19 "
            f"(v20 step 2) or re-solve; a stale lap is never used or overwritten.")