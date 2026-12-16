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
                           a FITTED point value per circuit, or None when the circuit
                           carries a bracket (v20: both circuits, decision 33).
                           Per circuit because teams run a circuit-specific drag
                           level (Monza: low-drag package), so a value fitted on one
                           track is not a car constant. None = not fitted yet: any
                           solve refuses to start (require_q_d), the data probe runs.
  grip_fixed / mu_scale_bracket / q_d_bracket   the world inputs.
                           v20 (decision 32 (b) re-baseline, decision 33 (b)
                           outcome; fit_drag_window.py and grip_circuit.py run
                           records). The drag fit on the full-deploy window failed
                           its registered checks at both circuits, so q_d^S is the
                           TRAP BRACKET [q(P_K = 0), q(curve-ii legal deploy)] at the
                           measured on-power top speed, m 772 kg:
                             Suzuka [0.4798, 0.9347] (q_l^C 3.32; v* 321 km/h);
                               grip: the live two-parameter corner fit (no mu
                               bracket), so its two worlds differ in q_d only;
                             Monza [0.3516, 0.6311] at q_l^C 3.905 (v* 342 km/h);
                               grip fixed: mu 1.657 (Suzuka's fit, ASSUMED transfer)
                               carried as x0.9 / x1.1; q_l^C 3.905 (one-parameter fit
                               at mu 1.657; a LUMPED parameter, not a downforce
                               measurement -- grip_circuit.py Q1 missed).
                           Both brackets assume the ICE model's full power at the trap
                           (eta_th 0.45, ASSUMED): a lower ICE power lowers both ends.
                           v19 values (A2, NTM 44): Suzuka q_d 0.73 (point value),
                           Monza [0.3518, 0.4163] at q_l^C 3.895.
  v_grid_hi                top of the cap-table speed grid, always on the committed
                           step (collocate_gate1.cap_grid). Monza 120 m/s (decision
                           29h): the R27 three-pass reaches 406.7 km/h there (flat
                           300 kW quali cap, no taper), beyond 100 m/s, and every R27
                           reference failed (Maximum_Iterations_Exceeded) on the 100
                           m/s grid. Suzuka 100 m/s up to v20; 112.1429 m/s (403.7
                           km/h, 451 points) since decision 36: the G0 pre-flight
                           (grid_preflight.py) found the flat-cap sets in the fast
                           world above the 356.4 km/h pass line (QSS peaks r27 368.4,
                           r26_l_deploy 365.2, r27_a7 380.5 km/h); the registered rule
                           gives the first grid point >= 1.06 x 380.5 km/h. Every grid
                           point below 100 m/s is unchanged, and the T1 table check
                           found the R26 Suzuka references unaffected (|dP_ice| <=
                           6e-12 kW, linear caps identical), so they stand.
  recharge_caps_mj         per-circuit C5.2.10 per-lap Recharge caps [MJ], or None.
                           None (Suzuka, Monza) = the rulebook key sweep
                           (collocate_gate1.RECHARGE_SWEEP_KEYS: base, quali_floor_ii),
                           so those circuits run exactly what they ran before decision
                           79. A tuple replaces the sweep for that circuit only
                           (decision 79 (a')); collocate_gate1.energy_rules refuses any
                           value outside [quali_floor_ii, base] of the loaded rulebook,
                           i.e. outside what C5.2.10 i or ii could set for Qualifying.
  rule_versions            rule versions a circuit may be solved under, or None (any).
                           energy_rules refuses any other version before a solve.
  melbourne                Gate 2b (decision 75 (a)): 2026 Australian GP qualifying,
                           R26 only, one cap (7 MJ, press, PUBLIC). The Suzuka car,
                           ASSUMED transfer: q_d bracket [0.4798, 0.9347] (decision 76
                           (a): no Melbourne trap at a known deploy level) and grip
                           (mu, q_l^C) = Suzuka's live fit at full precision (decision
                           77 (b)). grip_check_melbourne.py: T2 FAILED (rms residual
                           10.13 kN vs the Suzuka control 2.63 kN, 4 grip-limited
                           corners, residuals of both signs); decision 78 (a): the
                           transfer is kept with mu carried as x0.9 / x1.1, as Monza,
                           and every Melbourne result is labelled "grip not validated
                           at Melbourne". v_grid_hi: default until grid_preflight runs.
                           Recharge cap (decision 79 (a')): one cap, 7.0 MJ, from the
                           FIA event document (2026 Australian GP, Document 6, 05 Mar
                           2026, "Power Unit Information", B7.2.1 b): C5.2.10 Maximum
                           Recharge per lap, Qualifying 7.0 MJ (Race normal 8.0,
                           Overtake 8.5; Free Practice 8.5; out laps 8.5). Reading A9
                           (decision 83): a C5.2.10 ii value -- clause i stood at 8 MJ
                           in the TR issue in force at the event (press), matching the
                           8.0 MJ race value; 7.0 is legal under Issue 21 either way,
                           and the bound check is what the code enforces.
                           The same document's C5.2.8 chart shows "Base - Standard"
                           and "Base - Overtake", identical to TR C5.2.8 i / ii: no
                           B7.2.1 b i / ii adjustment at Melbourne (D-b ii closed
                           here).
                           Rules in force (decision 83 (a)): the model runs R26 Issue
                           21. Disclosed: the event ran under an earlier TR issue;
                           press (The Race, PUBLIC, unverified) reports super clipping
                           was limited to 250 kW before the mid-season package (Issue
                           21 has no such cap: harvest is bounded by C5.2.7 350 kW and
                           C5.2.11 500 Nm only); C5.12.x rate limits (Melbourne power
                           limited distance 3518 m, 50 kW/s) are not modelled. Gate
                           2b therefore judges where the model super clips, not how
                           much speed it loses.
                           rule_versions ("R26",): decision 75 (a), R26 only.
  legacy_paths             False for every circuit since v20 (Suzuka's v19 folders
                           at data/mesh_conv/<VERSION>-<FORM>/ were archived as *_v19).
                           Every circuit writes one level down, and each bracket world
                           one more (data/mesh_conv/<key>/<world>/<VERSION>-<FORM>/), so
                           two circuits or worlds never share or overwrite a folder.
                           The field and its branch are kept for the record.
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
    recharge_caps_mj: tuple | None = None  # C5.2.10 caps [MJ]; None = rulebook sweep
    rule_versions: tuple | None = None     # allowed rule versions; None = any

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
        q_d=None,
        q_d_note="no point value: carried as q_d_bracket (decision 33 (b): "
                 "fit_drag_window.py failed C1-C3 on 6 samples); trap bracket under "
                 "C5.2.8 ii at 321 km/h, m 772 kg, q_l^C 3.32. v19: 0.73 (A2)",
        legacy_paths=False,
        q_d_bracket=(0.4798, 0.9347),
        v_grid_hi=5.0 + 450 * 95.0 / 399.0),   # 112.1429 m/s, decision 36 (G0)
    "monza": Circuit(
        key="monza", name="Monza", year=2026, country="Italy", session="Qualifying",
        openf1_short=None,
        q_d=None,
        q_d_note="no point value: carried as q_d_bracket (decision 33 (b): "
                 "fit_drag_window.py failed C2-C4); trap bracket under C5.2.8 ii at "
                 "342 km/h, m 772 kg, q_l^C 3.905 (grip_circuit.py v20 run)",
        legacy_paths=False,
        grip_fixed=(1.657, 3.905),
        mu_scale_bracket=(0.9, 1.1),
        q_d_bracket=(0.3516, 0.6311),
        v_grid_hi=120.0),
    "melbourne": Circuit(
        key="melbourne", name="Melbourne", year=2026, country="Australia",
        session="Qualifying", openf1_short=None,
        q_d=None,
        q_d_note="no point value and no own trap: Suzuka's q_d bracket, ASSUMED "
                 "transfer (decision 76 (a): probe_circuit.py, the trap is the start "
                 "of a 52 km/h full-throttle decay and the one plateau holds 298 km/h, "
                 "so no measured trap sits at a known deploy level)",
        legacy_paths=False,
        grip_fixed=(1.6574898795376316, 3.332071119105189),
        mu_scale_bracket=(0.9, 1.1),
        q_d_bracket=(0.4798, 0.9347),
        recharge_caps_mj=(7.0,),            # FIA event document (Qualifying), decision 83
        rule_versions=("R26",)),            # decision 75 (a)
}


def get_circuit(key: str | None = None) -> Circuit:
    """Registry entry by key (case-insensitive); None -> DEFAULT_CIRCUIT (Suzuka)."""
    k = (key or DEFAULT_CIRCUIT).lower()
    if k not in CIRCUITS:
        raise KeyError(f"unknown circuit {key!r}; known: {sorted(CIRCUITS)}")
    return CIRCUITS[k]


WORLDS = ("fast", "slow")

# Interior points of the bracket line, slow end at 0, fast end at 1. The endpoints are
# the frozen fast / slow worlds and are not lambda worlds. Not part of WORLDS, so no
# loop over the bracket worlds picks them up.
LAMBDAS = {"lam25": 0.25, "lam50": 0.5, "lam75": 0.75}
LAMBDA_CIRCUITS = ("suzuka", "monza")


def bracket_line(ends: tuple, lam: float) -> float:
    """slow + lam (fast - slow); lam 0 gives the slow end, 1 the fast end."""
    slow, fast = ends
    return slow + lam * (fast - slow)


def lambda_world(circuit: Circuit, world: str) -> dict:
    """The car at one interior point of the bracket line: q_d and mu_scale move
    together from the slow world (lam 0) to the fast world (lam 1)."""
    if circuit.key not in LAMBDA_CIRCUITS:
        raise ValueError(f"{circuit.name} has no lambda worlds (got {world!r})")
    lam = LAMBDAS[world]
    slow, fast = bracket_world(circuit, "slow"), bracket_world(circuit, "fast")
    return dict(name=world,
                q_d=float(bracket_line((slow["q_d"], fast["q_d"]), lam)),
                mu_scale=float(bracket_line((slow["mu_scale"], fast["mu_scale"]), lam)))


def bracket_world(circuit: Circuit, world: str | None = None) -> dict:
    """The car of one bracket world (decision 29g): dict(name, q_d, mu_scale).
    A circuit without brackets has one world, 'nominal' (world None), with its fitted
    q_d (none since v20). A bracketed circuit (both, v20) needs world 'fast' (q_lo,
    mu x high) or 'slow' (q_hi, mu x low): the two extremes that bound the car's
    speed. Suzuka has no mu bracket, so its worlds differ in q_d only. A LAMBDAS name
    gives an interior point of the bracket line (lambda_world)."""
    bracketed = circuit.q_d_bracket is not None or circuit.mu_scale_bracket is not None
    if not bracketed:
        if world not in (None, "nominal"):
            raise ValueError(f"{circuit.name} has no bracket worlds (got {world!r})")
        return dict(name="nominal", q_d=circuit.require_q_d(), mu_scale=1.0)
    if world in LAMBDAS:
        return lambda_world(circuit, world)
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