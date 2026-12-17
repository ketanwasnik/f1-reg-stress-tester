"""Plain-language figures for the Phase 1 write-up (read-only; no solve).

Reads the frozen forecast (forecast/r27_v20_forecast.json), the rulebook files and the
saved laps; writes PNGs to data/post/ (gitignored: figures are never committed while
the repository is private). Every figure carries a footer tag: v20, T2 legal bound,
qualifying, model car.

Figures:
  post01_deploy_limits     qualifying deploy limit vs speed: R26, R27, a5 (rulebook,
                           physics.powertrain.mguk_deploy_dc, the solver's own function)
  post02_suzuka_map        Suzuka outline with only W8 highlighted (hazard_windows_suzuka
                           build_windows(), the call the ladder uses)
  post04_many_starts       Suzuka, high-drag car, 8.5 MJ: every reference start's lap above
                           the best, R26 and R27 (the 'wref' start marked)
  post03_suzuka_band       Suzuka W8, R26 8.5 MJ, world fast: best legal lap and the
                           fastest / slowest legal laps through the window
  post05_drag_worlds       Suzuka R26 8.5 MJ best lap, low-drag vs high-drag car
  post06_peak_change       R27 - R26 window peak, both circuits, worlds, caps (frozen)
  post07_monza_traces      Monza W6 speed, R26 / R27 / a5, 8.5 MJ, both worlds
  post08_energy_mgmt       dT_EM R27 - R26, both circuits, worlds, caps (frozen)
  post09_flat_out          flat-out time share R26 -> R27 per circuit, car, cap (frozen)
  post10_compute           solve wall-clock time of every saved lap behind the forecast
  post11_rule_steps        Suzuka 4 MJ lap time R26 -> R27 one rule at a time (context)
  post12_monza_map         Monza outline with only W6 (main straight) highlighted
                           (hazard_windows_suzuka build_windows('monza'), as the ladder)
  post13_suzuka_windows    Suzuka outline with every window numbered (nominal build)
  post14_monza_windows     Monza outline with every window numbered (nominal mu x1.0
                           build: the high-drag world splits W2 into W2a / W2b)

Reference and envelope laps are found as the ladder found them: an envelope file
names its reference start (ref_start) and lap (ref_lap); of the two envelope starts
('ref', 'xs') the successful one with the larger (max side) or smaller (min side)
window peak is used (ladder_w8.analyse).

Checks (PASS / FAIL; a FAIL means a figure would not match the frozen forecast):
  F1 every lap file needed was found
  F2 every R26 / R27 / a5 lap drawn is one of the frozen inputs
  F3 the lap times and top speeds drawn equal the frozen forecast's (0.05 ms /
     0.05 km/h)
  F4 the rule-step lap times reproduce the ladder records: Suzuka 4 MJ singles fast
     fuel -545, deploy +183, soc -260, ers -72 ms; slow -691, +127, -317, -33 ms
     (ladder report 3; 1 ms), and the total equals the forecast's L5 row
  F5 the deploy limits match the rule text: R26 350 kW to 337.5 km/h and 0 at 355;
     R27 300 kW flat; a5 300 kW to 300 km/h and 0 at 345
  F6 the highlighted window is W8 and its length is the logged 896 m (1 m)
  F7 the best start in post04 is the frozen reference lap (R26 and R27, 0.05 ms)
  F8 the Monza map highlights W6, it wraps the lap start, and its length is the logged
     1538 m (1 m; windows_circuit Monza record, unchanged in v20 by MP1)
  F9 the window maps hold 15 Suzuka windows (W0-W14, h1_map report) and 7 Monza
     windows (W0-W6, windows_circuit Monza record M0)

Run (repo root):
  .venv\\Scripts\\python scripts\\post_figures.py > data\\post_figures_v20.txt 2>&1
"""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))

FORECAST = ROOT / "forecast" / "r27_v20_forecast.json"
OUT = ROOT / "data" / "post"
MS_TO_KMH = 3.6
TAG = "v20 · T2 legal bound · qualifying · model car (not a 2027 car)"
SIDES = ("max", "min")
ENV_STARTS = ("ref", "xs")
RUNGS = ("r26_l_fuel", "r26_l_deploy", "r26_l_soc", "r26_l_ers")
RUNG_LABEL = {"r26_l_fuel": "fuel flow\n3000→3150 MJ/h", "r26_l_deploy": "deploy limit\n(flat 300 kW)",
              "r26_l_soc": "battery window\n4→4.5 MJ", "r26_l_ers": "MGU-K limit\n350→375 kW"}
# F4: ladder report 3, Suzuka W8, 4 MJ, single-rule lap changes [ms]
F4_RECORD = {"fast": {"r26_l_fuel": -545.4, "r26_l_deploy": 183.0, "r26_l_soc": -259.5,
                      "r26_l_ers": -72.1},
             "slow": {"r26_l_fuel": -690.5, "r26_l_deploy": 126.5, "r26_l_soc": -316.7,
                      "r26_l_ers": -33.0}}
F4_TOL_MS = 1.0
F3_TOL = 0.05
W8_LEN_M, W8_LEN_TOL_M = 896.0, 1.0          # hazard_windows_map legend, W8
W6_LEN_M, W6_LEN_TOL_M = 1538.0, 1.0         # windows_circuit Monza record, W6
N_WIN = {"suzuka": 15, "monza": 7}           # h1_map report; windows_circuit M0
SLOW_STARTS = ("base", "pert", "pert1") + tuple(f"pert{k}" for k in range(2, 7)) + ("wref",)
SET_STYLE = {"r26": ("2026 rules", "0.35", "-"), "r27": ("2027 rules", "C3", "-"),
             "r27_a5": ("2027 + speed taper (a5)", "C0", "--")}
WORLD_LABEL = {"fast": "low-drag car", "slow": "high-drag car"}


def ok(flag):
    return "PASS" if flag else "FAIL"


# ----------------------------------------------------------------- pure ----
def pick_env(cands, side):
    """The envelope start the ladder uses for one side: among successful starts, the
    largest (max) or smallest (min) window peak. cands {start: dict or None}."""
    good = {k: d for k, d in cands.items()
            if d is not None and not bool(d["failed"]) and bool(d["success"])}
    if not good:
        return None, None
    k = (max if side == "max" else min)(good, key=lambda k: float(good[k]["phi"]))
    return k, good[k]


def rule_steps(lap_ms, rungs=RUNGS):
    """Waterfall steps R26 -> each single rule -> interaction -> R27 (pure).
    lap_ms {set: lap [ms]}. Returns (steps [(label, delta)], total)."""
    base, full = lap_ms["r26"], lap_ms["r27"]
    singles = [(r, lap_ms[r] - base) for r in rungs]
    total = full - base
    return singles + [("interaction", total - sum(d for _, d in singles))], total


def kind_of(path):
    """reference / envelope / free lap, from a frozen input path (pure)."""
    p = str(path).replace("\\", "/")
    if "/envelope/" in p:
        return "envelope"
    if "/free/" in p:
        return "free (energy limits relaxed)"
    return "reference"


def wall_stats(walls_s):
    """(total hours, median minutes, longest hours) (pure)."""
    w = np.asarray(walls_s, float)
    return float(w.sum() / 3600.0), float(np.median(w) / 60.0), float(w.max() / 3600.0)


def window_axis(s, nodes, before, after):
    """Distance from the window start on a periodic lap mesh (pure). s: N+1 nodes, the
    last duplicating the first; nodes: window node indices, contiguous but possibly
    wrapping past the start/finish line. Returns (x [m], mask over s[:-1], window
    length [m]); x runs from -before to length + after, ordered along the lap."""
    s = np.asarray(s, float)
    L = s[-1] - s[0]
    s0, s1 = s[nodes[0]], s[nodes[-1]]
    length = (s1 - s0) % L
    x = (s[:-1] - s0 + before) % L - before
    m = (x >= -before) & (x <= length + after)
    return x, m, length


# Top-down single-seater outline in car units (length 1, nose at +x, left at +y):
# body, front wing, rear wing and four wheels. A generic shape, no team livery.
CAR_PARTS = (
    ("body", ((0.50, 0.0), (0.36, 0.05), (-0.18, 0.09), (-0.44, 0.07), (-0.44, -0.07),
              (-0.18, -0.09), (0.36, -0.05))),
    ("wing", ((0.40, 0.17), (0.47, 0.17), (0.47, -0.17), (0.40, -0.17))),
    ("wing", ((-0.50, 0.14), (-0.42, 0.14), (-0.42, -0.14), (-0.50, -0.14))),
    ("wheel", ((0.22, 0.10), (0.34, 0.10), (0.34, 0.19), (0.22, 0.19))),
    ("wheel", ((0.22, -0.10), (0.34, -0.10), (0.34, -0.19), (0.22, -0.19))),
    ("wheel", ((-0.36, 0.10), (-0.20, 0.10), (-0.20, 0.21), (-0.36, 0.21))),
    ("wheel", ((-0.36, -0.10), (-0.20, -0.10), (-0.20, -0.21), (-0.36, -0.21))),
)


def car_polygons(x0, y0, heading, length):
    """The car outline placed at (x0, y0), nose along `heading` [rad], scaled to
    `length` [m]: [(kind, (n, 2) array)] (pure)."""
    c, s_ = np.cos(heading), np.sin(heading)
    rot = np.array([[c, -s_], [s_, c]])
    return [(k, np.asarray(pts, float) @ rot.T * length + (x0, y0)) for k, pts in CAR_PARTS]


def flag_squares(x0, y0, size, nx=4, ny=3):
    """A chequered flag with its lower-left corner at (x0, y0): [((x, y), colour)],
    one size x size square each (pure)."""
    return [((x0 + i * size, y0 + j * size), "k" if (i + j) % 2 == 0 else "white")
            for i in range(nx) for j in range(ny)]


def heading_at(x, y, i):
    """Direction of travel [rad] at node i of a closed track, by central difference
    along increasing lap distance (pure)."""
    n = len(x)
    return float(np.arctan2(y[(i + 1) % n] - y[(i - 1) % n], x[(i + 1) % n] - x[(i - 1) % n]))


def start_spread(laps_s):
    """[(start, ms above the best)] sorted, from {start: lap [s]} (pure)."""
    if not laps_s:
        return []
    best = min(laps_s.values())
    return sorted(((k, 1e3 * (v - best)) for k, v in laps_s.items()), key=lambda x: x[1])


def row_values(rows, rid):
    """{(circuit, cap): (fast, slow, flags)} for one forecast row id (pure)."""
    return {(r["circuit"], r["cap"]): (r["values"]["fast"], r["values"]["slow"], r["flags"])
            for r in rows if r["id"] == rid}


# ------------------------------------------------------------------- I/O ----
def lw_ctx(circuit, world, window):
    import ladder_w8 as lw
    lw.CIRCUIT, lw.WORLD, lw.WINDOW = circuit, world, window
    return lw


def envelope(circuit, world, window, stem, cap, side):
    lw = lw_ctx(circuit, world, window)
    files = {k: lw.env_file(stem, cap, side, k) for k in ENV_STARTS}
    k, d = pick_env({k: lw._npz(f) for k, f in files.items()}, side)
    return (None, None) if d is None else (files[k], d)


def reference(circuit, world, window, stem, cap):
    """The protocol reference lap (the one the envelopes were solved around)."""
    f_env, d_env = envelope(circuit, world, window, stem, cap, "max")
    if d_env is None:
        return None, None, None
    lw = lw_ctx(circuit, world, window)
    f = lw.ref_file(stem, cap, str(d_env["ref_start"]))
    return f, lw._npz(f), d_env


def footer(fig):
    fig.text(0.99, 0.01, TAG, ha="right", va="bottom", fontsize=7, color="0.45")


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from stresstest.physics.powertrain import mguk_deploy_dc
    from stresstest.rulebook.loader import load_rulebook
    from stresstest.rulebook.session import quali_deploy_curve

    p = json.loads(FORECAST.read_text(encoding="utf-8"))
    frozen = set(p["inputs"]["files"])
    lad = p["data"]["ladder"]
    rows = p["rows"]
    OUT.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({"font.size": 11, "axes.spines.top": False,
                         "axes.spines.right": False})
    missing, used, f3 = [], [], []

    def rel(f):
        return Path(f).resolve().relative_to(ROOT.resolve()).as_posix()

    def need(f, d, frozen_set=True):
        if d is None:
            missing.append(rel(f) if f is not None else "?")
        elif frozen_set:
            used.append(rel(f))
        return d

    def f3_check(circuit, world, stem, cap, d):
        k = f"{stem}|{cap:g}"
        c = lad[f"{circuit}/{world}"]
        f3.append(abs(1e3 * float(d["lap"]) - c["lap_ms"][k]) <= F3_TOL
                  and abs(MS_TO_KMH * float(np.max(d["v"])) - c["v_max"][k]) <= F3_TOL)

    # -- post01: deploy limits ------------------------------------------------
    v = np.linspace(200.0, 370.0, 1701)
    caps = {}
    fig, ax = plt.subplots(figsize=(9, 5))
    for st in ("r26", "r27", "r27_a5"):
        rb = load_rulebook(st)
        caps[st] = np.array([float(mguk_deploy_dc(x, quali_deploy_curve(rb),
                                                  float(rb.values["C5.2.7"].value)))
                             for x in v])
        lab, col, ls = SET_STYLE[st]
        ax.plot(v, caps[st], color=col, ls=ls, lw=2.5, label=lab)
    ax.set_xlabel("car speed [km/h]")
    ax.set_ylabel("most electric power allowed [kW]")
    ax.set_title("Qualifying: how much electric power the rules allow at each speed")
    ax.set_ylim(-10, 380)
    ax.legend(frameon=False)
    footer(fig)
    fig.tight_layout()
    fig.savefig(OUT / "post01_deploy_limits.png", dpi=150)
    plt.close(fig)

    def cap_at(st, x):
        return float(np.interp(x, v, caps[st]))
    f5 = (np.isclose(cap_at("r26", 337.5), 350.0) and np.isclose(cap_at("r26", 355.0), 0.0)
          and np.allclose(caps["r27"], 300.0)
          and np.isclose(cap_at("r27_a5", 300.0), 300.0)
          and np.isclose(cap_at("r27_a5", 345.0), 0.0))

    # -- post02 / post12: circuit maps, one window each ---------------------------
    def track_map(b, w, names, offs, title, fname, legend_loc="lower left", dir_ha="center"):
        geo, sc = b["geo"], b["world"]["scale"]
        sx = geo.s * sc
        mw = ((sx >= w.apex_in) | (sx <= w.apex_out)) if w.wraps else \
            ((sx >= w.apex_in) & (sx <= w.apex_out))
        fig, ax = plt.subplots(figsize=(9, 6))
        ax.plot(geo.x, geo.y, color="0.8", lw=7, zorder=1)
        ax.plot(np.where(mw, geo.x, np.nan), np.where(mw, geo.y, np.nan), color="C3",
                lw=7, zorder=2,
                label=f"window W{w.index}: {w.window_len:.0f} m, {names[0]} to {names[1]}")
        i0 = int(np.argmin(np.abs(sx - w.apex_in)))
        i1 = int(np.argmin(np.abs(sx - w.apex_out)))
        ax.annotate(names[0], (geo.x[i0], geo.y[i0]), xytext=offs[0],
                    textcoords="offset points", fontsize=10,
                    arrowprops=dict(arrowstyle="-", color="0.4"))
        ax.annotate(names[1], (geo.x[i1], geo.y[i1]), xytext=offs[1],
                    textcoords="offset points", fontsize=10,
                    arrowprops=dict(arrowstyle="-", color="0.4"))
        from matplotlib.patches import Polygon, Rectangle
        gx, gy = np.asarray(geo.x, float), np.asarray(geo.y, float)
        span = max(np.ptp(gx), np.ptp(gy))
        # chequered flag on a pole, beside the line, on the right of the direction of travel
        h0 = heading_at(gx, gy, 0)
        nx_, ny_ = np.sin(h0), -np.cos(h0)            # unit normal to the right of travel
        base = (gx[0] + 0.02 * span * nx_, gy[0] + 0.02 * span * ny_)
        top = (base[0] + 0.05 * span * nx_, base[1] + 0.05 * span * ny_)
        ax.plot([gx[0], top[0]], [gy[0], top[1]], color="0.25", lw=1.5, zorder=4)
        sq = 0.012 * span
        for (fx, fy), col in flag_squares(top[0], top[1], sq):
            ax.add_patch(Rectangle((fx, fy), sq, sq, facecolor=col, edgecolor="k",
                                   lw=0.5, zorder=5))
        ax.text(top[0] + 4.6 * sq, top[1] + 1.5 * sq, "start / finish", va="center",
                fontsize=10, zorder=5)
        # mini car a short way after the line, nose in the direction of travel
        i_car = int(np.argmin(np.abs(geo.s * sc - 0.035 * float(geo.s[-1] * sc))))
        h_car = heading_at(gx, gy, i_car)
        for kind, xy in car_polygons(gx[i_car], gy[i_car], h_car, 0.07 * span):
            ax.add_patch(Polygon(xy, closed=True, zorder=6,
                                 facecolor={"body": "C0", "wing": "0.15",
                                            "wheel": "0.1"}[kind],
                                 edgecolor="k", lw=0.4))
        lx, ly = -np.sin(h_car), np.cos(h_car)          # unit normal to the left of travel
        ax.annotate("direction of travel", (gx[i_car], gy[i_car]),
                    xytext=(gx[i_car] + 0.10 * span * lx, gy[i_car] + 0.10 * span * ly),
                    ha=dir_ha, va="center", fontsize=9, color="0.3",
                    arrowprops=dict(arrowstyle="-", color="0.5", lw=0.8))
        ax.set_aspect("equal")
        ax.axis("off")
        ax.set_title(title)
        ax.legend(frameon=False, loc=legend_loc, fontsize=9)
        footer(fig)
        fig.tight_layout()
        fig.savefig(OUT / fname, dpi=150)
        plt.close(fig)

    def windows_map(b, title, fname):
        geo, sc, L = b["geo"], b["world"]["scale"], float(b["L"])
        sx = geo.s * sc
        gx, gy = np.asarray(geo.x, float), np.asarray(geo.y, float)
        span = max(np.ptp(gx), np.ptp(gy))
        wins = sorted(b["wins"], key=lambda w: w.index)
        cols = ["C0", "C1", "C2"]
        cx, cy, placed = float(np.mean(gx)), float(np.mean(gy)), []
        h0 = heading_at(gx, gy, 0)
        sn = np.array([np.sin(h0), -np.cos(h0)])
        if (gx[0] - cx) * sn[0] + (gy[0] - cy) * sn[1] < 0:   # start label away from the middle
            sn = -sn
        sfx, sfy = gx[0] + 0.10 * span * sn[0], gy[0] + 0.10 * span * sn[1]
        placed += [(sfx + k * 0.04 * span, sfy) for k in (-1.5, -0.5, 0.5, 1.5)]
        fig, ax = plt.subplots(figsize=(9, 6))
        ax.plot(gx, gy, color="0.85", lw=9, zorder=1)
        for k, w in enumerate(wins):
            col = cols[k % 3]
            if k == len(wins) - 1 and k > 0 and k % 3 == 0:   # last meets W0 across the line
                col = cols[1]
            m = ((sx >= w.apex_in) | (sx <= w.apex_out)) if w.wraps else \
                ((sx >= w.apex_in) & (sx <= w.apex_out))
            ax.plot(np.where(m, gx, np.nan), np.where(m, gy, np.nan), color=col, lw=5,
                    zorder=2)
            idx = np.flatnonzero(m)
            if idx.size == 0:
                continue
            arc = (sx[idx] - w.apex_in) % L
            i = int(idx[np.argmin(np.abs(arc - 0.5 * float(w.window_len)))])
            h = heading_at(gx, gy, i)
            nx_, ny_ = np.sin(h), -np.cos(h)              # unit normal to the right of travel
            if (gx[i] - cx) * nx_ + (gy[i] - cy) * ny_ < 0:   # point it away from the middle
                nx_, ny_ = -nx_, -ny_
            d = 0.05 * span
            while any(np.hypot(gx[i] + d * nx_ - px, gy[i] + d * ny_ - py) < 0.06 * span
                      for px, py in placed) and d < 0.2 * span:
                d += 0.03 * span
            px, py = gx[i] + d * nx_, gy[i] + d * ny_
            placed.append((px, py))
            ax.plot([gx[i], px], [gy[i], py], color=col, lw=0.8, zorder=3)
            ax.text(px, py, f"W{w.index}", ha="center", va="center", fontsize=9, zorder=4,
                    bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=col, lw=1))
        ax.plot(gx[0], gy[0], marker="s", color="k", ms=6, zorder=5)
        ax.annotate("start / finish", (gx[0], gy[0]), xytext=(sfx, sfy), ha="center",
                    va="center", fontsize=9, arrowprops=dict(arrowstyle="-", color="0.4"))
        ax.set_aspect("equal")
        ax.axis("off")
        ax.set_title(title)
        footer(fig)
        fig.tight_layout()
        fig.savefig(OUT / fname, dpi=150)
        plt.close(fig)

    f6 = False
    try:
        from hazard_windows_suzuka import build_windows
        b = build_windows()
        w8 = {w.index: w for w in b["wins"]}[8]
        f6 = abs(float(w8.window_len) - W8_LEN_M) <= W8_LEN_TOL_M
        track_map(b, w8, ("hairpin exit", "Spoon"), ((15, -25), (-10, 20)),
                  "Suzuka, rebuilt from public car-position data", "post02_suzuka_map.png")
    except Exception as exc:                      # window build needs the local cache
        missing.append(f"post02 map: {exc}")
    f8 = False
    try:
        from hazard_windows_suzuka import build_windows
        b = build_windows("monza")
        w6 = {w.index: w for w in b["wins"]}[6]
        f8 = bool(w6.wraps) and abs(float(w6.window_len) - W6_LEN_M) <= W6_LEN_TOL_M
        track_map(b, w6, ("Parabolica exit", "Rettifilo"), ((30, -4), (-10, 20)),
                  "Monza, rebuilt from public car-position data", "post12_monza_map.png",
                  legend_loc="upper left", dir_ha="right")
    except Exception as exc:
        missing.append(f"post12 map: {exc}")
    f9 = False
    try:
        from hazard_windows_suzuka import build_windows
        built = {"suzuka": build_windows(), "monza": build_windows("monza")}
        f9 = all(len(bb["wins"]) == N_WIN[k] for k, bb in built.items())
        for n, (k, bb) in zip((13, 14), built.items()):
            windows_map(bb, f"{k.title()}: every window",
                        f"post{n}_{k}_windows.png")
            for w in sorted(bb["wins"], key=lambda w: w.index):
                print(f"window {k} W{w.index}: {w.apex_in:.0f} -> {w.apex_out:.0f} m "
                      f"({w.window_len:.0f} m{', wraps' if w.wraps else ''})")
    except Exception as exc:
        missing.append(f"post13/14 window maps: {exc}")

    # -- post04: many starting points (Suzuka slow, 8.5 MJ) ----------------------
    f7 = []
    fig, ax = plt.subplots(figsize=(9, 5))
    lw = lw_ctx("suzuka", "slow", 8)
    for j, st in enumerate(("r26", "r27")):
        laps = {}
        for k in SLOW_STARTS:
            d = lw._npz(lw.ref_file(st, 8.5, k))
            if d is not None and not bool(d["failed"]) and bool(d["success"]):
                laps[k] = float(d["lap"])
        pts = start_spread(laps)
        if not pts:
            missing.append(f"suzuka/slow {st} 8.5 MJ starts")
            continue
        best = min(laps.values())
        f7.append(abs(1e3 * best - lad["suzuka/slow"]["lap_ms"][f"{st}|8.5"]) <= F3_TOL)
        lab, col, _ = SET_STYLE[st]
        for k, dms in pts:
            special = k == "wref"
            ax.plot(j + (0.08 if special else 0.0), dms, "*" if special else "o",
                    ms=16 if special else 9, color=col, mec="k" if special else col,
                    alpha=0.85)
        if "wref" in laps:
            ax.annotate("found by starting from\na related solution", (j + 0.08, 0.0),
                        xytext=(30, 40), textcoords="offset points", fontsize=9,
                        arrowprops=dict(arrowstyle="-", color="0.4"))
    ax.axhline(0.0, color="0.3", lw=0.8)
    ax.set_xticks([0, 1], ["2026 rules", "2027 rules"])
    ax.set_xlim(-0.6, 1.8)
    ax.set_ylabel("lap time above the best start [thousandths of a second]")
    ax.set_title("Same problem, different starting points, different answers")
    fig.text(0.01, 0.01, "Suzuka, high-drag car, 8.5 MJ recharge limit; each dot is one "
             "starting point", fontsize=7, color="0.45")
    footer(fig)
    fig.tight_layout()
    fig.savefig(OUT / "post04_many_starts.png", dpi=150)
    plt.close(fig)

    # -- post03: Suzuka W8 band ------------------------------------------------
    f_ref, ref, env_max = reference("suzuka", "fast", 8, "r26", 8.5)
    need(f_ref, ref)
    f_min, env_min = envelope("suzuka", "fast", 8, "r26", 8.5, "min")
    f_max, _ = envelope("suzuka", "fast", 8, "r26", 8.5, "max")
    need(f_max, env_max)
    need(f_min, env_min)
    if ref is not None and env_max is not None and env_min is not None:
        f3_check("suzuka", "fast", "r26", 8.5, ref)
        x, m, wl = window_axis(ref["s"], np.asarray(env_max["nodes"], int), 900.0, 150.0)
        o = np.argsort(x[m])
        fig, ax = plt.subplots(figsize=(10, 5))
        ax.axvspan(0.0, wl, color="0.92", zorder=0, label="window W8 (to Spoon)")
        for d, col, lw_, lab in ((env_max, "C3", 1.5, "legal lap, fastest through the window"),
                                 (env_min, "C0", 1.5, "legal lap, slowest through the window"),
                                 (ref, "k", 2.2, "best legal lap")):
            ax.plot(x[m][o], (MS_TO_KMH * np.asarray(d["v"])[:-1])[m][o], color=col,
                    lw=lw_, label=lab)
        S = MS_TO_KMH * (float(env_max["phi"]) - float(env_min["phi"]))
        ax.set_title(f"Suzuka: three legal laps within 0.025 s of each other, "
                     f"{S:.0f} km/h apart at their peak")
        ax.set_xlabel("distance from the start of the window [m]")
        ax.set_ylabel("speed [km/h]")
        ax.legend(frameon=False, fontsize=9, loc="lower left")
        footer(fig)
        fig.tight_layout()
        fig.savefig(OUT / "post03_suzuka_band.png", dpi=150)
        plt.close(fig)

    # -- post05: drag worlds ----------------------------------------------------
    fig, ax = plt.subplots(figsize=(10, 5))
    laps5 = {}
    for w, col in (("fast", "C2"), ("slow", "C1")):
        f, d, _ = reference("suzuka", w, 8, "r26", 8.5)
        if need(f, d) is None:
            continue
        f3_check("suzuka", w, "r26", 8.5, d)
        laps5[w] = float(d["lap"])
        ax.plot(np.asarray(d["s"]), MS_TO_KMH * np.asarray(d["v"]), color=col, lw=1.6,
                label=f"{WORLD_LABEL[w]}: lap {float(d['lap']):.2f} s, top "
                      f"{MS_TO_KMH * float(np.max(d['v'])):.0f} km/h")
    gap = (f"{laps5['slow'] - laps5['fast']:.1f} s" if len(laps5) == 2 else "seconds")
    ax.set_title(f"Same rules, same circuit: drag alone moves the lap by {gap}")
    ax.set_xlabel("distance around the lap [m]")
    ax.set_ylabel("speed [km/h]")
    ax.legend(frameon=False, fontsize=9, loc="lower right")
    footer(fig)
    fig.tight_layout()
    fig.savefig(OUT / "post05_drag_worlds.png", dpi=150)
    plt.close(fig)

    # -- post06 / post08: bars from the frozen rows ----------------------------
    def bars(rid, ylabel, title, res, fname, fmt):
        vals = row_values(rows, rid)
        keys = [("suzuka", 8.5), ("suzuka", 4.0), ("monza", 8.5), ("monza", 4.0)]
        fig, ax = plt.subplots(figsize=(10, 5))
        wbar = 0.36
        for j, w in enumerate(("fast", "slow")):
            for i, k in enumerate(keys):
                fv, sv, flags = vals[k]
                y = (fv, sv)[j]
                if y is None:
                    continue
                flagged = any(f.endswith(f"[{w}]") for f in flags)
                ax.bar(i + (j - 0.5) * wbar, y, wbar, color=("C2", "C1")[j],
                       hatch="//" if flagged else None, edgecolor="white")
                ax.text(i + (j - 0.5) * wbar, y, fmt.format(y), ha="center",
                        va="bottom" if y >= 0 else "top", fontsize=9)
        ax.axhspan(-res, res, color="0.9", zorder=0)
        ax.axhline(0.0, color="0.3", lw=0.8)
        from matplotlib.patches import Patch
        lo, hi = ax.get_ylim()
        ax.set_ylim(lo - 0.08 * (hi - lo), hi + 0.25 * (hi - lo))
        handles = [Patch(color="C2", label=WORLD_LABEL["fast"]),
                   Patch(color="C1", label=WORLD_LABEL["slow"]),
                   Patch(color="0.9", label="below resolution")]
        ax.set_xticks(range(len(keys)),
                      [f"{c.capitalize()}\n{cap:g} MJ recharge limit" for c, cap in keys])
        ax.set_ylabel(ylabel)
        ax.set_title(title)
        ax.legend(handles=handles, frameon=False, fontsize=9, loc="upper center", ncol=3)
        fig.text(0.01, 0.01, "hatched: a less certain result, flagged in the frozen forecast",
                 fontsize=7, color="0.45")
        footer(fig)
        fig.tight_layout()
        fig.savefig(OUT / fname, dpi=150)
        plt.close(fig)

    bars("L1", "change in peak speed, 2027 − 2026 [km/h]",
         "On the same car, the 2027 rules raise the peak speed everywhere",
         0.6, "post06_peak_change.png", "{:+.1f}")
    bars("D2", "change in time spent managing energy, 2027 − 2026 [s]",
         "At Monza, whether 2027 adds or removes energy management depends on drag",
         float(p["res_t_s"]), "post08_energy_mgmt.png", "{:+.2f}")

    # -- post09: flat-out share, R26 -> R27 (frozen) ---------------------------
    d3 = row_values(rows, "D3")
    res_f = {k: c["res_f"] for k, c in p["data"]["db"].items()}
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.8), sharex=True)
    for ax, circ in zip(axs, ("suzuka", "monza")):
        ylabels = []
        y = 0
        for w in ("fast", "slow"):
            for cap in (8.5, 4.0):
                c = p["data"]["db"][f"{circ}/{w}"]["flat"]
                a, b = c[f"r26|{cap:g}"], c[f"r27|{cap:g}"]
                small = abs(b - a) <= res_f[f"{circ}/{w}"]
                # V1F marks a classifier edge case below resolution, not an uncertain
                # lap: it does not hollow the dot (RS, LS, U2 do)
                flagged = any(f.endswith(f"[{w}]") and not f.startswith("V1F")
                              for f in d3[(circ, cap)][2])
                ax.plot([a, b], [y, y], color="0.75", lw=3, zorder=1)
                ax.plot(a, y, "o", ms=10, color="0.35", zorder=2)
                ax.plot(b, y, "o", ms=10, color="C3", zorder=3,
                        mfc="white" if flagged else "C3")
                ax.text(max(a, b) + 4.0, y, ("too small to call" if small
                                             else f"+{b - a:.1f} points"),
                        va="center", fontsize=9, color="0.3")
                ylabels.append(f"{WORLD_LABEL[w]}\n{cap:g} MJ recharge limit")
                y += 1
        ax.set_yticks(range(len(ylabels)), ylabels, fontsize=8)
        ax.invert_yaxis()
        ax.set_title(circ.capitalize())
        ax.set_xlabel("share of power-limited time spent flat out [%]")
    axs[1].set_xlim(0, 100)
    axs[0].plot([], [], "o", color="0.35", label="2026 rules")
    axs[0].plot([], [], "o", color="C3", label="2027 rules")
    axs[0].legend(frameon=False, fontsize=9, loc="lower right")
    fig.suptitle("The perfect 2027 lap spends more of its time flat out")
    fig.text(0.01, 0.01, "hollow red dot: a less certain result, flagged in the frozen "
             "forecast", fontsize=7, color="0.45")
    footer(fig)
    fig.tight_layout()
    fig.savefig(OUT / "post09_flat_out.png", dpi=150)
    plt.close(fig)

    # -- post07: Monza traces ---------------------------------------------------
    fig, axs = plt.subplots(1, 2, figsize=(13, 5), sharey=True)
    for ax, w in zip(axs, ("fast", "slow")):
        span = None
        for st in ("r26", "r27", "r27_a5"):
            f, d, e = reference("monza", w, 6, st, 8.5)
            if need(f, d) is None:
                continue
            f3_check("monza", w, st, 8.5, d)
            x, m, wl = window_axis(d["s"], np.asarray(e["nodes"], int), 1200.0, 150.0)
            o = np.argsort(x[m])
            span = (0.0, wl)
            lab, col, ls = SET_STYLE[st]
            vv = (MS_TO_KMH * np.asarray(d["v"])[:-1])[m][o]
            xw = x[m][o]
            pk = vv[(xw >= 0.0) & (xw <= wl)].max()      # window peak, as phi_ref
            ax.plot(xw, vv, color=col, ls=ls, lw=2,
                    label=f"{lab}: peak {pk:.0f} km/h")
        if span is not None:
            ax.axvspan(*span, color="0.92", zorder=0)
        ax.set_title(f"Monza main straight, {WORLD_LABEL[w]}")
        ax.set_xlabel("distance from the start of the window [m]")
        ax.legend(frameon=False, fontsize=9, loc="lower right")
    axs[0].set_ylabel("speed [km/h]")
    footer(fig)
    fig.tight_layout()
    fig.savefig(OUT / "post07_monza_traces.png", dpi=150)
    plt.close(fig)

    # -- post10: compute time ---------------------------------------------------
    walls, kinds, failed = [], [], 0
    for rp in p["inputs"]["files"]:
        f = ROOT / rp
        if not f.exists():
            missing.append(rp)
            continue
        d = np.load(f, allow_pickle=False)
        if "wall_s" not in d.files:
            continue
        walls.append(float(d["wall_s"]))
        kinds.append(kind_of(rp))
        failed += int(bool(d["failed"]))
    if walls:
        tot_h, med_min, max_h = wall_stats(walls)
        fig, ax = plt.subplots(figsize=(10, 5))
        bins = np.logspace(np.log10(max(min(walls), 1.0) / 60.0),
                           np.log10(max(walls) / 60.0), 30)
        groups = [(k, [w / 60.0 for w, kk in zip(walls, kinds) if kk == k])
                  for k in ("reference", "envelope", "free (energy limits relaxed)")]
        groups = [(k, x) for k, x in groups if x]
        ax.hist([x for _, x in groups], bins=bins, stacked=True,
                color=["C0", "C1", "C2"][:len(groups)],
                label=[f"{k}: {len(x)} solves" for k, x in groups])
        ax.set_xscale("log")
        ax.set_xlabel("time to solve one lap [minutes, log scale]")
        ax.set_ylabel("number of solves")
        ax.set_title(f"The {len(walls)} laps behind the forecast: {tot_h:.0f} hours of "
                     f"computing on one laptop")
        ax.text(0.98, 0.95, f"median {med_min:.0f} min per lap\nlongest {max_h:.1f} h\n"
                f"{failed} solves that never converged (counted)", transform=ax.transAxes,
                ha="right", va="top", fontsize=9)
        ax.legend(frameon=False, fontsize=9, loc="upper left")
        footer(fig)
        fig.tight_layout()
        fig.savefig(OUT / "post10_compute.png", dpi=150)
        plt.close(fig)
        print(f"compute: {len(walls)} saved laps, total {tot_h:.1f} h wall-clock, median "
              f"{med_min:.1f} min, longest {max_h:.2f} h, {failed} failed solves")

    # -- post11: rule steps (Suzuka 4 MJ, context) ------------------------------
    fig, axs = plt.subplots(1, 2, figsize=(13, 5), sharey=True)
    f4, lows = [], []
    for ax, w in zip(axs, ("fast", "slow")):
        lap = {}
        for st in ("r26", "r27") + RUNGS:
            _, e = envelope("suzuka", w, 8, st, 4.0, "max")
            if e is None:
                missing.append(f"suzuka/{w} {st} 4 MJ envelope")
                continue
            lap[st] = 1e3 * float(e["ref_lap"])
        if len(lap) < 2 + len(RUNGS):
            continue
        steps, total = rule_steps(lap)
        f4.append(all(abs(d - F4_RECORD[w][r]) <= F4_TOL_MS for r, d in steps
                      if r in F4_RECORD[w]))
        l5 = row_values(rows, "L5")[("suzuka", 4.0)][0 if w == "fast" else 1]
        f4.append(abs(total - l5) <= F3_TOL)
        level = 0.0
        labels = [RUNG_LABEL.get(r, r) for r, _ in steps] + ["all of 2027"]
        for i, (r, d) in enumerate(steps):
            ax.bar(i, d, 0.6, bottom=level, color="C2" if d < 0 else "C3")
            ax.text(i, level + d, f"{d:+.0f}", ha="center", va="top" if d < 0 else "bottom",
                    fontsize=9)
            level += d
        ax.bar(len(steps), total, 0.6, color="0.35")
        ax.text(len(steps), total, f"{total:+.0f}", ha="center", va="top", fontsize=9)
        ax.axhline(0.0, color="0.3", lw=0.8)
        ax.set_xticks(range(len(labels)), labels, fontsize=8)
        ax.set_title(f"Suzuka, {WORLD_LABEL[w]}")
        lows.append(min(0.0, total, *np.cumsum([d for _, d in steps])))
    if lows:                     # one scale for both panels, set after both are drawn
        lo = min(lows)
        axs[0].set_ylim(1.15 * lo, -0.12 * lo)
    axs[0].set_ylabel("lap-time change from the 2026 lap [ms]\n(negative = faster)")
    fig.suptitle("Which 2027 rule change buys what lap time (4 MJ; context, not the headline)")
    footer(fig)
    fig.tight_layout()
    fig.savefig(OUT / "post11_rule_steps.png", dpi=150)
    plt.close(fig)

    # -- checks -----------------------------------------------------------------
    not_frozen = [u for u in used if u not in frozen]
    print(f"F1: {ok(not missing)}" + (f"  missing {missing}" if missing else ""))
    print(f"F2: {ok(not not_frozen)}  {len(used)} R26/R27/a5 laps drawn"
          + (f"; not frozen {not_frozen}" if not_frozen else ""))
    print(f"F3: {ok(bool(f3) and all(f3))}  {sum(f3)}/{len(f3)} laps match the forecast")
    print(f"F4: {ok(bool(f4) and all(f4))}  rule steps vs ladder report 3 and the L5 row")
    print(f"F5: {ok(bool(f5))}  deploy limits vs the rule text")
    print(f"F6: {ok(f6)}  map highlights W8 ({W8_LEN_M:g} m)")
    print(f"F7: {ok(bool(f7) and all(f7))}  best start = frozen reference lap")
    print(f"F8: {ok(f8)}  Monza map highlights W6, wraps the start ({W6_LEN_M:g} m)")
    ns, nm = N_WIN["suzuka"], N_WIN["monza"]
    print(f"F9: {ok(f9)}  window maps hold {ns} Suzuka and {nm} Monza windows")
    print("figures:", ", ".join(sorted(x.name for x in OUT.glob("post*.png"))), "in data/post/")


if __name__ == "__main__":
    main()