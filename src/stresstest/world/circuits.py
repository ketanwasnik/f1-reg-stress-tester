"""Circuit registry: which OpenF1 session a world is built from, and the circuit's
fitted drag group. One source for every driver that builds a world.

Why. Up to v18 the circuit was hard-wired: plot_gate1_qss held YEAR / COUNTRY /
SESSION = 2026 / Japan / Qualifying and Q_D_PROVISIONAL = 0.73, and every solve
driver imported them. Decision 29 (a) adds a second circuit (Monza), so those values
move here, keyed by circuit, and plot_gate1_qss reads Suzuka's entry (its constants
keep their names and values: every R26 / R27 Suzuka result stands).

What lives here (rule-free inputs only; rule values stay in the rulebook):
  year, country, session   the OpenF1 session lookup (country_name, session_name)
  openf1_short             OpenF1 circuit_short_name filter, or None. Needed only
                           where one country holds two meetings in a year; None keeps
                           the v18 lookup (first session returned). openf1._session
                           refuses a lookup that matches two DIFFERENT circuits, so a
                           None here can never silently pick the wrong track.
  q_d                      Straight-Mode drag group q_d^S = 0.5 rho C_D A [kg/m],
                           FITTED per circuit (fit_gate1_drag.py trap equilibrium).
                           Per circuit because teams run a circuit-specific drag
                           level (Monza: low-drag package), so a value fitted on one
                           track is not a car constant. None = not fitted yet: any
                           solve refuses to start (require_q_d), the data probe runs.
  grip_fixed / mu_scale_bracket / q_d_bracket   Monza's world inputs (decisions
                           29c-29f, 29e): q_d carried as the trap bracket [0.3518,
                           0.4163] kg/m (fit_drag_circuit.py run 3, recomputed at
                           the Monza q_l^C by grip_circuit.py); mu 1.657 (Suzuka's
                           fit, ASSUMED transfer) carried as x0.9 / x1.1; q_l^C 3.895
                           (one-parameter fit at mu 1.657; a LUMPED parameter, not a
                           downforce measurement -- grip_circuit.py Q1 missed).
  v_grid_hi                top of the cap-table speed grid; Suzuka the committed
                           100 m/s; Monza 120 m/s (decision 29h): the R27 three-pass
                           reaches 406.7 km/h there (flat 300 kW quali cap, no
                           taper), beyond 100 m/s, and every R27 reference failed
                           (Maximum_Iterations_Exceeded) on the 100 m/s grid.
  legacy_paths             True only for Suzuka: its results keep the pre-circuit
                           folders (data/mesh_conv/<VERSION>-<FORM>/), so nothing on
                           disk moves. Every other circuit writes one level down
                           (data/mesh_conv/<key>/<VERSION>-<FORM>/), so two circuits
                           never share or overwrite a folder.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

DEFAULT_CIRCUIT = "suzuka"


@dataclass(frozen=True)
class Circuit:
    key: str
    name: str
    year: int
    country: str
    session: str
    openf1_short: str | None
    q_d: float | None
    q_d_note: str
    legacy_paths: bool
    grip_fixed: tuple | None = None        # (mu, q_l^C) held fixed; None = the live
                                           # two-parameter corner fit (Suzuka)
    mu_scale_bracket: tuple | None = None  # mu multipliers carried as a bracket
    q_d_bracket: tuple | None = None       # (q_lo, q_hi) kg/m carried as a bracket
    v_grid_hi: float = 100.0               # m/s; top of the solver's cap-table speed
                                           # grid (collocate_gate1.cap_grid)

    def require_q_d(self) -> float:
        """The fitted q_d^S; raises before any solve if this circuit has none yet."""
        if self.q_d is None:
            raise ValueError(
                f"{self.name}: q_d^S not fitted yet -- run the drag fit for this "
                f"circuit and record it in world/circuits.py before solving")
        return float(self.q_d)


CIRCUITS = {
    "suzuka": Circuit(
        key="suzuka", name="Suzuka", year=2026, country="Japan", session="Qualifying",
        openf1_short=None,
        q_d=0.73,
        q_d_note="FITTED: Gate-1 step 4 (fit_gate1_drag.py, v10), q_d^S closed on "
                 "the clean 2026 Suzuka Q straight (inactive deploy, top-speed "
                 "equilibrium); = plot_gate1_qss.Q_D_PROVISIONAL",
        legacy_paths=True),
    "monza": Circuit(
        key="monza", name="Monza", year=2026, country="Italy", session="Qualifying",
        openf1_short=None,
        q_d=None,
        q_d_note="no point value: carried as q_d_bracket (decision 29f stop rule; "
                 "fit_drag_circuit.py run 3); Suzuka's 0.73 does not transfer",
        legacy_paths=False,
        grip_fixed=(1.657, 3.895),
        mu_scale_bracket=(0.9, 1.1),
        q_d_bracket=(0.3518, 0.4163),
        v_grid_hi=120.0),
}


def get_circuit(key: str | None = None) -> Circuit:
    """Registry entry by key (case-insensitive); None -> DEFAULT_CIRCUIT (Suzuka)."""
    k = (key or DEFAULT_CIRCUIT).lower()
    if k not in CIRCUITS:
        raise KeyError(f"unknown circuit {key!r}; known: {sorted(CIRCUITS)}")
    return CIRCUITS[k]


WORLDS = ("fast", "slow")


def bracket_world(circuit: Circuit, world: str | None = None) -> dict:
    """The car of one bracket world (decision 29g): dict(name, q_d, mu_scale).
    A circuit without brackets (Suzuka) has one world, 'nominal' (world None), with
    its fitted q_d. A bracketed circuit (Monza) needs world 'fast' (q_lo, mu x high)
    or 'slow' (q_hi, mu x low): the two extremes that bound the car's speed."""
    bracketed = circuit.q_d_bracket is not None or circuit.mu_scale_bracket is not None
    if not bracketed:
        if world not in (None, "nominal"):
            raise ValueError(f"{circuit.name} has no bracket worlds (got {world!r})")
        return dict(name="nominal", q_d=circuit.require_q_d(), mu_scale=1.0)
    if world not in WORLDS:
        raise ValueError(f"{circuit.name} is bracketed: world must be one of {WORLDS}, "
                         f"got {world!r}")
    qd = circuit.q_d_bracket or (circuit.require_q_d(),) * 2
    ms = circuit.mu_scale_bracket or (1.0, 1.0)
    if world == "fast":
        return dict(name="fast", q_d=float(min(qd)), mu_scale=float(max(ms)))
    return dict(name="slow", q_d=float(max(qd)), mu_scale=float(min(ms)))


def results_root(root, circuit: Circuit, world: str | None = None) -> Path:
    """Folder under which one circuit's (and world's) per-version result folders live:
    root itself for the legacy circuit (Suzuka), root/<key> for every other, and
    root/<key>/<world> for a bracket world."""
    root = Path(root)
    if circuit.legacy_paths:
        if world not in (None, "nominal"):
            raise ValueError(f"{circuit.name}: legacy paths have no world folders")
        return root
    base = root / circuit.key
    return base if world in (None, "nominal") else base / world


def check_results_dir(out, root, circuit: Circuit, world: str | None = None) -> None:
    """Refuse to write a non-legacy circuit's files outside its own subtree (a caller
    that forgot to point the output folder at the circuit -- or the world -- would
    otherwise overwrite another set of laps). Legacy circuit: no constraint (v18)."""
    if circuit.legacy_paths:
        return
    out_r = Path(out).resolve()
    own = results_root(root, circuit, world).resolve()
    if own != out_r and own not in out_r.parents:
        raise ValueError(f"{circuit.name}: output folder {out} is outside {own}")