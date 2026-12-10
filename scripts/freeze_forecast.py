"""Freeze the v20 R27 forecast (Step 6): one row per claim, built from the saved laps.

What is frozen. A fixed-car regulation diff: the same model car (v20 world registry,
m 772 kg, T2 legal bound) solved for its near-optimal legal qualifying laps under R26
and under R27, at Suzuka (W8) and Monza (W6), in both drag-bracket worlds (fast / slow)
and at both recharge caps (8.5 / 4 MJ). The a5 set brackets the unpublished
FIA-F1-DOC-111 speed taper. A 2027 car will differ from the model car, so a row tagged
"direction" says which way the rule change moves the quantity on the same car; a row
tagged "model-only" exists only inside the model. This file is not a lap-time forecast.

Decisions (lock text; registered before the run):
  59 (a)  freeze first: a script builds the forecast from the logs' sources and hashes
          them; then the figures, then FINDINGS.md; the user drafts the README.
  60 (b)  a headline set, one row per claim, with both drag brackets' values, whether
          the sign holds across the bracket, an observable-in-2027 tag, certification
          flags and the source; the full key lists stay in the hashed inputs.
  61 (a)  rows L1-L5 (ladder) and D1-D4 (D-B) below; a7 (375 kW) and the single-rule
          rungs stay out of the forecast (what-ifs and attribution: findings only);
          L5 (lap time) stays in, labelled context.
  62 (a)  recompute through the same code (ladder_w8 gather / analyse / _accessors,
          flatout_index geometry / analyse_context), hash every saved lap the run
          reads, and check anchors against the docstring records; an anchor FAIL
          stops the freeze.

Rows (values r27 - r26 unless stated; both worlds; caps as listed):
  L1  window peak phi_ref (W8 Suzuka / W6 Monza)   km/h  8.5, 4   direction: speed trace
  L2  whole-lap top speed v_max, r26 -> r27        km/h  8.5, 4   direction: speed trap
  L3  near-optimal spread S_4                      km/h  4        model-only
  L4a window peak phi_ref, a5 - r27                km/h  8.5, 4   only if DOC-111 tapers
  L4b whole-lap top speed v_max, r27 -> a5         km/h  8.5, 4   only if DOC-111 tapers
  L4c lap, a5 - r27                                ms    8.5, 4   only if DOC-111 tapers
  L5  lap, r27 - r26                               ms    8.5, 4   context only
  D1  DB1: worst LIFT time share over every reference (measured)  quali telemetry
  D2  DB2: dT_EM r27 - r26                         s     8.5, 4   model-only
  D3  DB3: f_flat r27 - r26 (measured)             pp    8.5, 4   model-only
  D4  DB4: dT_EM a5 - r27                          s     8.5, 4   model-only
Across the drag bracket: "same sign in both worlds", "SIGN FLIPS with drag", "below
resolution in the <w> world" or "in both worlds" (resolutions: phi / v_max 0.6 km/h,
S 1.2 km/h, lap 5 ms, dT_EM RES_T 35.2 ms, f_flat each world's RES_F_eff).
Flags (registered from the run records; text in FLAGS): RS, U2, LB, N1, P50, TAP, DBB,
W55, NJ, LS, V1F.

Anchors (A-priori: every anchor PASS; L1-L3 PASS in all four ladder contexts; no
D-B note reads INCOMPLETE; D1 worst LIFT 0.000 %). Recorded values, tolerance half the
printed last digit: Suzuka fast phi r27 - r26 8.5 MJ +5.8 km/h and lap 4 MJ -587 ms
(ladder run 1); Suzuka slow lap a5 - r27 8.5 MJ +6.8 ms (run 2); Monza fast phi 8.5 MJ
+46.4, S_4 +19.7 km/h, r27 v_max 8.5 MJ 399.5 km/h; Monza slow r26 8.5 MJ lap
82.294 s (Monza run 1); D-B report 3: Monza fast DB2 8.5 MJ +0.387 s, Suzuka slow
DB2 4 MJ -1.560 s, Monza slow dT_EM r26 8.5 MJ 3.391 s, Suzuka fast DB3 8.5 MJ
+10.8 pp, DB1 0.000 %.


Modes (repo root):
  dry [--ladder-only]   build everything and print the forecast; write nothing
  freeze --date D       write forecast/r27_v20_forecast.md and .json
  verify                re-hash every frozen input; PASS / FAIL (code hashes: info)
  .venv\\Scripts\\python scripts\\freeze_forecast.py dry --ladder-only
  .venv\\Scripts\\python scripts\\freeze_forecast.py dry > data\\forecast_dry_v20.txt 2>&1
  .venv\\Scripts\\python scripts\\freeze_forecast.py freeze --date YYYY-MM-DD > data\\forecast_freeze_v20.txt 2>&1
  .venv\\Scripts\\python scripts\\freeze_forecast.py verify

v20 FREEZE RECORD (decisions 59-62; commit 1f4db98, the script as committed).
  dry --ladder-only (before the commit; a code fix followed, see below): A1-A7 PASS
    (largest offset A4 0.043 km/h), L1-L3 PASS in all four ladder contexts, 244 saved
    laps.
  Code fix before the full dry run, found in review: the dirty check read tracked files
    only, so a freeze run before this script was committed would have recorded a
    commit without it. git_state() now also counts any CODE_FILES path that is
    untracked or modified (test: a temporary git repo; the mutation dropping the code
    check is killed).
  dry (data\\forecast_dry_v20.txt): A1-A12 PASS (largest offset A4 0.043 km/h; every
    D-B anchor within 0.4 ms); L1-L3 and D-B complete PASS in all four contexts; the
    five expected D-B notes (Monza fast r26 warm-started, Suzuka fast r27_a5 no free
    lap, protocol K = 3 for Monza slow r26 and Suzuka slow r27_a5); D1 no LIFT on any
    of 44 references; every DB2 / DB3 / DB4 value equals D-B report 3 to the printed
    digit. 407 saved laps, digest 99fd675c353192fd69da5fe174c8738825fab5c007910a64706acd69dc584a36.
  freeze (data\\forecast_freeze_v20.txt): identical to the dry run line for line, same
    407 laps and digest; FROZEN, forecast\\r27_v20_forecast.md and .json written.
  verify: inputs PASS (407 files, frozen digest as above); the four code files
    unchanged. This record was added after the freeze, so verify now reports
    scripts/freeze_forecast.py "changed since the freeze (info)": expected, the
    frozen inputs are the saved laps.
  Read from the rows (for the findings; not re-judged):
  - Monza DB2 flips sign with drag at both caps (fast +0.387 / +0.707 s, slow -1.331 /
    -1.582 s); every Suzuka DB2 row keeps its sign across the bracket.
  - Not in the earlier records: Suzuka L2 (whole-lap top speed, r26 -> r27) at 8.5 MJ
    flips with drag, fast +10.6 km/h (348.1 -> 358.7), slow -1.8 km/h (310.6 ->
    308.8); the slow cell carries RS (reference-sensitive). At 4 MJ the slow-world top
    speed is 290.4 km/h for r26, r27 and a5 alike (the open "290.4 for every set"
    item).
  - Every L1 row (window peak) keeps its sign: R27 raises the W8 / W6 peak in both
    worlds at both caps (+4.7 to +46.4 km/h).
"""
import argparse
import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))

# ---------------------------------------------------------------- protocol ----
LADDER_CTX = (("suzuka", 8), ("monza", 6))
WORLDS = ("fast", "slow")
CAPS = (8.5, 4.0)
LADDER_SETS = ("r26", "r27", "r27_a5")
RES_PHI_KMH = 0.6                 # = ladder_w8.RES_PHI_KMH
RES_S_KMH = 1.2                   # = ladder_w8.RES_S_KMH
RES_LAP_MS = 5.0                  # = ladder_w8.NEST_GAP_S
RES_T_S = None                    # flatout.RES_T_S, read at run time (35.2 ms)
OUT_DIR = ROOT / "forecast"
MD_NAME = "r27_v20_forecast.md"
JSON_NAME = "r27_v20_forecast.json"
CODE_FILES = ("scripts/freeze_forecast.py", "scripts/ladder_w8.py",
              "scripts/flatout_index.py", "src/stresstest/hazard/flatout.py")
DATE_RE = re.compile(r"^\d{4}-\d{2}-\d{2}$")
LIFT_ZERO_PP = 0.0005             # D1: "0.000 %" as printed

TEST = {"speed": "direction: quali speed trace through the window",
        "trap": "direction: quali top speed (speed trap)",
        "taper": "only if DOC-111 enacts a taper (top speed held near 345 km/h)",
        "model": "model-only",
        "context": "context only, never the headline",
        "lift": "quali telemetry: lift-and-coast on push laps"}

# (id, part, quantity, a, b, unit, resolution, caps, test, label, detail)
# value = q(a) - q(b); detail: print "q(b) -> q(a)" beside the difference
ROW_SPEC = (
    ("L1", "ladder", "phi", "r27", "r26", "km/h", RES_PHI_KMH, CAPS, "speed",
     "window peak phi_ref, r27 - r26", False),
    ("L2", "ladder", "v_max", "r27", "r26", "km/h", RES_PHI_KMH, CAPS, "trap",
     "whole-lap top speed v_max, r26 -> r27", True),
    ("L3", "ladder", "S", "r27", "r26", "km/h", RES_S_KMH, (4.0,), "model",
     "near-optimal spread S_4, r27 - r26", False),
    ("L4a", "ladder", "phi", "r27_a5", "r27", "km/h", RES_PHI_KMH, CAPS, "taper",
     "window peak phi_ref, a5 - r27", False),
    ("L4b", "ladder", "v_max", "r27_a5", "r27", "km/h", RES_PHI_KMH, CAPS, "taper",
     "whole-lap top speed v_max, r27 -> a5", True),
    ("L4c", "ladder", "lap_ms", "r27_a5", "r27", "ms", RES_LAP_MS, CAPS, "taper",
     "lap, a5 - r27", False),
    ("L5", "ladder", "lap_ms", "r27", "r26", "ms", RES_LAP_MS, CAPS, "context",
     "lap, r27 - r26", False),
    ("D2", "db", "dtem", "r27", "r26", "s", "RES_T", CAPS, "model",
     "DB2: energy-management time dT_EM, r27 - r26", False),
    ("D3", "db", "flat", "r27", "r26", "pp", "RES_F", CAPS, "model",
     "DB3: flat-out time share f_flat, r27 - r26 (measured)", True),
    ("D4", "db", "dtem", "r27_a5", "r27", "s", "RES_T", CAPS, "model",
     "DB4: energy-management time dT_EM, a5 - r27", False),
)
FMT = {"km/h": "{:+.1f}", "ms": "{:+.1f}", "s": "{:+.3f}", "pp": "{:+.1f}"}
LVL = {"km/h": "{:.1f}", "pp": "{:.1f}"}

FLAGS = {
    "RS": "Suzuka slow 8.5 MJ: reference-sensitive (decision 35); references certified "
          "only where a nested pair exists (ladder run 2 record)",
    "U2": "Monza slow r26 4 MJ: uncertified; its best basin came from one start of "
          "eight and no nested pair bounds r26 at Monza (Monza disclosure 2)",
    "LB": "Monza slow S_4: lower bounds; min-side envelopes not converged at "
          "resolution (Monza disclosure 3)",
    "N1": "Monza slow r27 4 MJ: at least 4.1 ms above its own optimum, inside the 5 ms "
          "tolerance (Monza disclosure 1)",
    "P50": "Monza slow 8.5 MJ window peak: printed only, never judged in the ladder "
           "(decision 50 amendment: two R26 basins 85 ms apart)",
    "TAP": "a5 brackets the unpublished FIA-F1-DOC-111 taper; it is not the R27 text",
    "DBB": "DB2 / DB4 were registered on data-only bases that matched within 12 ms: "
           "they test the three-pass cancellation as much as the physics (D-B1)",
    "W55": "Monza fast R26 free lap from warm starts, the decision 55 fallback (D-B7)",
    "NJ": "Suzuka fast DB4 not judged: the r27_a5 free lap never solved, 11 starts (D-B2)",
    "LS": "Suzuka slow 8.5 MJ: LS FAIL 6.85 pp, the reference sensitivity (D-B5)",
    "V1F": "V1 FAIL in this world: non-excused nodes <= 0.74 pp of power-limited time, "
           "below RES_F_eff (D-B3)",
}
# (row ids, circuit, world, cap or None for every cap, flag)
ROW_FLAGS = (
    (("L1", "L2", "L4a", "L4b", "L4c", "L5", "D2", "D3", "D4"), "suzuka", "slow", 8.5, "RS"),
    (("L1", "L2", "L5", "D2", "D3"), "monza", "slow", 4.0, "U2"),
    (("L3",), "monza", "slow", 4.0, "LB"),
    (("L4c", "L5"), "monza", "slow", 4.0, "N1"),
    (("L1", "L4a"), "monza", "slow", 8.5, "P50"),
    (("L4a", "L4b", "L4c", "D4"), None, None, None, "TAP"),
    (("D2", "D4"), None, None, None, "DBB"),
    (("D2",), "monza", "fast", None, "W55"),
    (("D4",), "suzuka", "fast", None, "NJ"),
    (("D3",), "suzuka", "slow", 8.5, "LS"),
    (("D3",), "suzuka", "fast", None, "V1F"),
    (("D3",), "monza", "fast", None, "V1F"),
)


def key(st, cap):
    return f"{st}|{cap:g}"


def ctx(circuit, world):
    return f"{circuit}/{world}"


# ------------------------------------------------------------ pure: cells ----
def ladder_cell(res, inp, sets=LADDER_SETS):
    """One ladder context (pure): reference phi / lap / v_max and spread S per (set,
    cap), through ladder_w8._accessors; the L1-L3 gate verdicts."""
    import ladder_w8 as lw
    _, lap_ms, phi, spread, v_max, _, _ = lw._accessors(res, inp)
    caps = tuple(inp["caps_ref"])
    out = {q: {} for q in ("phi", "lap_ms", "v_max", "S")}
    for st in sets:
        for c in caps:
            for q, f in (("phi", phi), ("lap_ms", lap_ms), ("v_max", v_max),
                         ("S", spread)):
                x = f(st, c)
                out[q][key(st, c)] = None if x is None else float(x)
    out["gates"] = {k: bool(res["checks"][k][0]) for k in ("L1", "L2", "L3")}
    return out


def db_cell(res):
    """One D-B context (pure): dT_EM [s] and f_flat [pp] per (set, cap), the worst
    LIFT time share [pp] over every reference, RES_F_eff [pp], the notes."""
    ref = res["ref"]
    lift = [100.0 * float(r["sh"]["time"]["lift"]) for r in ref.values()]
    return dict(dtem={key(st, c): float(v) for (st, c), v in res["dtem"].items()},
                flat={key(st, c): 100.0 * float(r["sh"]["time"]["flat"])
                      for (st, c), r in ref.items()},
                lift_worst=max(lift) if lift else None, n_ref=len(ref),
                res_f=100.0 * float(res["res_f"]), notes=list(res["notes"]))


# ------------------------------------------------------------- pure: rows ----
def _get(data, part, circuit, world, q, st, cap):
    c = data.get(part, {}).get(ctx(circuit, world))
    if c is None:
        return None
    return c.get(q, {}).get(key(st, cap))


def diff(data, part, circuit, world, q, a, b, cap):
    xa, xb = (_get(data, part, circuit, world, q, s, cap) for s in (a, b))
    return None if xa is None or xb is None else xa - xb


def across(vf, vs, rf, rs):
    """The sign of a difference across the drag bracket (pure)."""
    if vf is None or vs is None:
        miss = [w for w, v in (("fast", vf), ("slow", vs)) if v is None]
        return f"n/a: not judged in the {' and '.join(miss)} world"
    big_f, big_s = abs(vf) > rf, abs(vs) > rs
    if big_f and big_s:
        return "same sign in both worlds" if np.sign(vf) == np.sign(vs) \
            else "SIGN FLIPS with drag"
    if big_f or big_s:
        return f"below resolution in the {'slow' if big_f else 'fast'} world"
    return "below resolution in both worlds"


def row_flags(rid, circuit, cap):
    out = []
    for ids, c, w, cp, fl in ROW_FLAGS:
        tag_ = fl if w is None else f"{fl}[{w}]"
        if rid in ids and c in (None, circuit) and cp in (None, cap) and tag_ not in out:
            out.append(tag_)
    return out


def _res(data, spec_res, circuit, world, res_t):
    if spec_res == "RES_T":
        return res_t
    if spec_res == "RES_F":
        c = data.get("db", {}).get(ctx(circuit, world))
        return None if c is None else c["res_f"]
    return spec_res


def build_rows(data, res_t):
    """Every forecast row (pure). res_t: flatout.RES_T_S [s]."""
    rows = []
    for (rid, part, q, a, b, unit, sres, caps, test, label, detail) in ROW_SPEC:
        for circuit, _ in LADDER_CTX:
            for cap in caps:
                vals, det, res = {}, {}, {}
                for w in WORLDS:
                    v = diff(data, part, circuit, w, q, a, b, cap)
                    vals[w] = v
                    res[w] = _res(data, sres, circuit, w, res_t)
                    if v is None:
                        det[w] = "n/a"
                    elif detail:
                        fa, fb = (_get(data, part, circuit, w, q, s, cap) for s in (a, b))
                        lv = LVL.get(unit, "{:.3f}")
                        det[w] = (f"{lv.format(fb)} -> {lv.format(fa)} "
                                  f"({FMT[unit].format(v)})")
                    else:
                        det[w] = FMT[unit].format(v)
                rf, rs = (res[w] if res[w] is not None else np.inf for w in WORLDS)
                rows.append(dict(id=rid, label=label, unit=unit, circuit=circuit,
                                 cap=cap, values=vals, detail=det,
                                 across=across(vals["fast"], vals["slow"], rf, rs),
                                 test=TEST[test], flags=row_flags(rid, circuit, cap)))
    return rows


def d1_row(data):
    """D1 (pure): DB1, the worst LIFT time share over every reference, per context."""
    per = {k: (c["lift_worst"], c["n_ref"]) for k, c in data.get("db", {}).items()}
    n = sum(x[1] for x in per.values())
    worst = [x[0] for x in per.values() if x[0] is not None]
    w = max(worst) if worst else None
    verdict = ("n/a" if w is None else
               f"no LIFT on any of {n} references (worst {w:.3f} %)" if w < LIFT_ZERO_PP
               else f"LIFT present: worst {w:.3f} % over {n} references")
    return dict(id="D1", label="DB1: worst LIFT time share over every reference "
                "(measured)", per={k: v[0] for k, v in per.items()}, n_ref=n,
                worst=w, verdict=verdict, test=TEST["lift"], flags=[])


# ---------------------------------------------------------- pure: anchors ----
def _val(part, c, w, q, st, cap):
    return lambda d: _get(d, part, c, w, q, st, cap)


def _dif(part, c, w, q, a, b, cap):
    return lambda d: diff(d, part, c, w, q, a, b, cap)


def _lift(d):
    x = [c["lift_worst"] for c in d.get("db", {}).values() if c["lift_worst"] is not None]
    return max(x) if x else None


# (id, text, getter, recorded, tolerance, part) -- part: the anchor needs that part
ANCHORS = (
    ("A1", "Suzuka fast phi r27 - r26, 8.5 MJ [km/h]",
     _dif("ladder", "suzuka", "fast", "phi", "r27", "r26", 8.5), 5.8, 0.05, "ladder"),
    ("A2", "Suzuka fast lap r27 - r26, 4 MJ [ms]",
     _dif("ladder", "suzuka", "fast", "lap_ms", "r27", "r26", 4.0), -587.0, 0.5, "ladder"),
    ("A3", "Suzuka slow lap a5 - r27, 8.5 MJ [ms] (run 2)",
     _dif("ladder", "suzuka", "slow", "lap_ms", "r27_a5", "r27", 8.5), 6.8, 0.05, "ladder"),
    ("A4", "Monza fast phi r27 - r26, 8.5 MJ [km/h]",
     _dif("ladder", "monza", "fast", "phi", "r27", "r26", 8.5), 46.4, 0.05, "ladder"),
    ("A5", "Monza fast S_4 r27 - r26 [km/h]",
     _dif("ladder", "monza", "fast", "S", "r27", "r26", 4.0), 19.7, 0.05, "ladder"),
    ("A6", "Monza fast r27 v_max, 8.5 MJ [km/h]",
     _val("ladder", "monza", "fast", "v_max", "r27", 8.5), 399.5, 0.05, "ladder"),
    ("A7", "Monza slow r26 lap, 8.5 MJ [ms]",
     _val("ladder", "monza", "slow", "lap_ms", "r26", 8.5), 82294.0, 0.5, "ladder"),
    ("A8", "Monza fast DB2 dT_EM r27 - r26, 8.5 MJ [s]",
     _dif("db", "monza", "fast", "dtem", "r27", "r26", 8.5), 0.387, 0.0005, "db"),
    ("A9", "Suzuka slow DB2 dT_EM r27 - r26, 4 MJ [s]",
     _dif("db", "suzuka", "slow", "dtem", "r27", "r26", 4.0), -1.560, 0.0005, "db"),
    ("A10", "Monza slow dT_EM r26, 8.5 MJ [s]",
     _val("db", "monza", "slow", "dtem", "r26", 8.5), 3.391, 0.0005, "db"),
    ("A11", "Suzuka fast DB3 f_flat r27 - r26, 8.5 MJ [pp]",
     _dif("db", "suzuka", "fast", "flat", "r27", "r26", 8.5), 10.8, 0.05, "db"),
    ("A12", "DB1 worst LIFT over every reference [%]", _lift, 0.0, LIFT_ZERO_PP, "db"),
)


def check_anchors(data, parts=("ladder", "db")):
    """[(id, text, value, recorded, tol, PASS?)] for the anchors whose part is in
    `parts` (pure). A missing value FAILs."""
    out = []
    for aid, text, get, rec, tol, part in ANCHORS:
        if part not in parts:
            continue
        v = get(data)
        out.append((aid, text, v, rec, tol, v is not None and abs(v - rec) <= tol))
    return out


def gate_lines(data):
    """[(name, PASS?)] for the ladder L1-L3 gates and the D-B completeness (pure)."""
    out = []
    for k, c in sorted(data.get("ladder", {}).items()):
        for g, v in c["gates"].items():
            out.append((f"{g}[{k}]", bool(v)))
    for k, c in sorted(data.get("db", {}).items()):
        inc = [n for n in c["notes"] if "INCOMPLETE" in n]
        out.append((f"D-B complete[{k}]", not inc))
    return out


# ----------------------------------------------------------- pure: hashing ----
def sha256_file(f):
    h = hashlib.sha256()
    with open(f, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def rel(f, root=ROOT):
    return Path(f).resolve().relative_to(Path(root).resolve()).as_posix()


def digest(files):
    """One digest over {relative path: sha256}, independent of order (pure)."""
    lines = "\n".join(f"{p}  {files[p]}" for p in sorted(files))
    return hashlib.sha256(lines.encode("utf-8")).hexdigest()


# ------------------------------------------------------------ pure: render ----
def render_md(rows, d1, anchors, gates, meta):
    """The frozen forecast as Markdown (pure)."""
    L = ["# R27 forecast, v20 re-baseline (frozen)", "",
         f"- **Frozen:** {meta['date']}",
         f"- **Commit:** `{meta['commit']}`",
         f"- **Inputs:** {meta['n_files']} saved laps, SHA-256 digest `{meta['digest']}`"
         " (per-file hashes in the JSON beside this file)", "",
         "## What this is", "",
         "A fixed-car regulation diff. One model car (v20 world registry, 772 kg) is "
         "solved for its near-optimal legal qualifying laps under the 2026 rules (R26) "
         "and the 2027 rules (R27), at Suzuka (window W8, to Spoon's first apex) and "
         "Monza (window W6). Two drag brackets span the unknown car drag: world *fast* "
         "(low drag) and *slow* (high drag). Two recharge caps: 8.5 and 4 MJ per lap. "
         "The set *a5* brackets the speed taper of FIA-F1-DOC-111, which is not "
         "published.", "",
         "A 2027 car will not be this car. A row whose 2027 test reads *direction* "
         "says which way the rule change moves that quantity on the same car; *model-"
         "only* rows exist only inside the model. This is not a lap-time forecast: lap "
         "time (L5) is context.", "",
         "## Rows", "",
         "| Row | Quantity | Circuit | Cap [MJ] | fast | slow | Across the drag bracket "
         "| 2027 test | Flags |", "|---|---|---|---|---|---|---|---|---|"]
    for r in rows:
        L.append(f"| {r['id']} | {r['label']} [{r['unit']}] | {r['circuit']} | "
                 f"{r['cap']:g} | {r['detail']['fast']} | {r['detail']['slow']} | "
                 f"{r['across']} | {r['test']} | {', '.join(r['flags']) or '-'} |")
    per = ", ".join(f"{k} {v:.3f} %" if v is not None else f"{k} n/a"
                    for k, v in sorted(d1["per"].items()))
    L += ["", f"**D1** {d1['label']}: {d1['verdict']}. Per context: {per}. "
          f"2027 test: {d1['test']}.", "", "## Flags", ""]
    used = sorted({f.split("[")[0] for r in rows for f in r["flags"]})
    L += [f"- **{f}**: {FLAGS[f]}" for f in used]
    L += ["", "## Checks at the freeze", ""]
    L += [f"- {a[0]} {a[1]}: {'n/a' if a[2] is None else f'{a[2]:.4f}'} "
          f"(recorded {a[3]:g} +- {a[4]:g}) {'PASS' if a[5] else 'FAIL'}"
          for a in anchors]
    L += [f"- {g}: {'PASS' if ok_ else 'FAIL'}" for g, ok_ in gates]
    L += ["", "## Verify", "",
          "`python scripts/freeze_forecast.py verify` re-hashes every input listed in "
          "the JSON and reports any changed or missing file.", ""]
    return "\n".join(L)


def freeze_refusals(anchors, gates, dirty, date, out_dir):
    """Reasons the freeze must not write (pure apart from the existence check)."""
    why = [f"anchor {a[0]} FAIL" for a in anchors if not a[5]]
    why += [f"gate {g} FAIL" for g, ok_ in gates if not ok_]
    if dirty:
        why.append("tracked files differ from the commit (commit first)")
    if not DATE_RE.match(str(date or "")):
        why.append(f"date '{date}' is not YYYY-MM-DD")
    for n in (MD_NAME, JSON_NAME):
        if (Path(out_dir) / n).exists():
            why.append(f"{n} already exists (a frozen file is never overwritten)")
    return why


def write_freeze(out_dir, md, payload):
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / MD_NAME).write_text(md, encoding="utf-8", newline="\n")
    (out_dir / JSON_NAME).write_text(json.dumps(payload, indent=1, sort_keys=True) + "\n",
                                     encoding="utf-8", newline="\n")


def verify_files(files, root=ROOT):
    """{path: 'ok' | 'changed' | 'missing'} against the frozen hashes."""
    out = {}
    for p, h in files.items():
        f = Path(root) / p
        out[p] = "missing" if not f.exists() else ("ok" if sha256_file(f) == h
                                                   else "changed")
    return out


# --------------------------------------------------------------------- I/O ----
READ = set()


def recording(fn, sink=None):
    """fn wrapped so that every path it loads (returns a dict for) lands in sink
    (default READ). Wrapping twice is a no-op."""
    if getattr(fn, "_recorded", False):
        return fn
    sink = READ if sink is None else sink

    def w(f):
        d = fn(f)
        if d is not None:
            sink.add(Path(f).resolve())
        return d
    w._recorded = True
    return w


def install_recorder():
    """Record every saved lap the two report paths open (ladder_w8._npz,
    flatout_index._load): the hashed inputs."""
    import flatout_index as fo
    import ladder_w8 as lw
    lw._npz = recording(lw._npz)
    fo._load = recording(fo._load)


def collect(ladder_only=False):
    import flatout_index as fo
    import ladder_w8 as lw
    install_recorder()
    data = {"ladder": {}, "db": {}}
    for circuit, window in LADDER_CTX:
        for w in WORLDS:
            lw.CIRCUIT, lw.WORLD, lw.WINDOW = circuit, w, window
            win, _ = lw.w8_window()
            inp = lw.gather(LADDER_SETS, np.asarray(win.nodes, int), lw.common_dt())
            data["ladder"][ctx(circuit, w)] = ladder_cell(lw.analyse(inp), inp)
            print(f"ladder {ctx(circuit, w)} W{window}: read", flush=True)
    if not ladder_only:
        for circuit, _ in LADDER_CTX:
            for w in WORLDS:
                fo.CIRCUIT, fo.WORLD = circuit, w
                geos = {st: fo.geometry(st) for st in fo.index_sets()}
                data["db"][ctx(circuit, w)] = db_cell(fo.analyse_context(geos))
                print(f"D-B {ctx(circuit, w)}: read", flush=True)
    return data


def git_state(root=ROOT):
    """(HEAD, dirty). Dirty: a tracked file differs from HEAD, or one of CODE_FILES is
    untracked (the frozen commit must contain the code that built the forecast)."""
    def run(*a):
        return subprocess.run(["git", *a], cwd=root, capture_output=True, text=True,
                              check=True).stdout.strip()
    tracked = run("status", "--porcelain", "--untracked-files=no")
    code = run("status", "--porcelain", "--untracked-files=all", "--", *CODE_FILES)
    return run("rev-parse", "HEAD"), bool(tracked or code)


def build(ladder_only):
    from stresstest.hazard.flatout import RES_T_S as res_t
    data = collect(ladder_only)
    files = {rel(f): sha256_file(f) for f in sorted(READ)}
    rows = build_rows(data, res_t)
    d1 = d1_row(data)
    parts = ("ladder",) if ladder_only else ("ladder", "db")
    anchors = check_anchors(data, parts)
    gates = gate_lines(data)
    commit, dirty = git_state()
    return dict(data=data, files=files, rows=rows, d1=d1, anchors=anchors, gates=gates,
                commit=commit, dirty=dirty, res_t=res_t)


def payload(b, date):
    code = {p: sha256_file(ROOT / p) for p in CODE_FILES if (ROOT / p).exists()}
    return dict(forecast="R27 v20 re-baseline", frozen=date, commit=b["commit"],
                decisions=["59 (a)", "60 (b)", "61 (a)", "62 (a)"],
                res_t_s=b["res_t"], rows=b["rows"], d1=b["d1"],
                anchors=[dict(id=a[0], text=a[1], value=a[2], recorded=a[3], tol=a[4],
                              ok=a[5]) for a in b["anchors"]],
                gates=[dict(name=g, ok=o) for g, o in b["gates"]],
                flags=FLAGS, data=b["data"],
                inputs=dict(n=len(b["files"]), digest=digest(b["files"]),
                            files=b["files"]), code=code)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("mode", choices=("dry", "freeze", "verify"))
    ap.add_argument("--date", default=None, help="freeze date, YYYY-MM-DD")
    ap.add_argument("--ladder-only", action="store_true", help="dry: ladder rows only")
    a = ap.parse_args()
    if a.mode == "verify":
        p = json.loads((OUT_DIR / JSON_NAME).read_text(encoding="utf-8"))
        st = verify_files(p["inputs"]["files"])
        bad = {k: v for k, v in st.items() if v != "ok"}
        print(f"inputs: {len(st)} files, frozen digest {p['inputs']['digest']}")
        print(f"verify inputs: {'PASS' if not bad else 'FAIL'}"
              + ("" if not bad else f"  {bad}"))
        for f, h in p["code"].items():
            now = sha256_file(ROOT / f) if (ROOT / f).exists() else None
            print(f"  code {f}: {'unchanged' if now == h else 'changed since the freeze'}"
                  " (info)")
        return
    if a.mode == "freeze" and a.ladder_only:
        raise SystemExit("freeze builds every row: drop --ladder-only")
    b = build(a.ladder_only)
    date = a.date if a.mode == "freeze" else "(dry run, not frozen)"
    meta = dict(date=date, commit=b["commit"] + (" (dirty)" if b["dirty"] else ""),
                n_files=len(b["files"]), digest=digest(b["files"]))
    md = render_md(b["rows"], b["d1"], b["anchors"], b["gates"], meta)
    for aid, text, v, rec, tol, ok_ in b["anchors"]:
        print(f"{aid} {text}: {'n/a' if v is None else f'{v:.4f}'} "
              f"(recorded {rec:g} +- {tol:g}) {'PASS' if ok_ else 'FAIL'}")
    for g, ok_ in b["gates"]:
        print(f"{g}: {'PASS' if ok_ else 'FAIL'}")
    for k, c in b["data"]["db"].items():
        for n in c["notes"]:
            print(f"  D-B note {k}: {n}")
    print(f"inputs: {len(b['files'])} saved laps, digest {meta['digest']}")
    if a.mode == "dry":
        print("\n" + md)
        return
    why = freeze_refusals(b["anchors"], b["gates"], b["dirty"], a.date, OUT_DIR)
    if why:
        print("FREEZE REFUSED: " + "; ".join(why))
        raise SystemExit(1)
    write_freeze(OUT_DIR, md, payload(b, a.date))
    print(f"FROZEN: {OUT_DIR / MD_NAME} and {JSON_NAME} ({a.date})")


if __name__ == "__main__":
    main()