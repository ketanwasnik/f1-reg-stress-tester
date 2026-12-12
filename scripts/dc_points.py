"""D-C rule-knob points: the registered table, the pre-solve skip rules, the plan.

Decisions 87-98 (D-C scope). Tier T2 (legal bound), qualifying, model car, R26 Issue 21
base (decision 88); every result tagged circuit + world. This module solves nothing:
it lists every knob point per circuit and world as SKIP (with its reason), REUSE or
SOLVE (with the starts still missing). The solve driver is a separate step.

KNOBS AND POINTS 
  C5.2.10  recharge cap R      7 MJ (REG, C5.2.10 i), 5 MJ (SWEEP, B7.2.1 c threshold)
                               on the r26 rulebook; anchor 8.5 MJ
  C5.2.7   ERS-K ceiling P7    325, 300 kW (SWEEP: r26_dc_ers325 / 300); 375 kW context
                               (REG, r26_l_ers, decision 98)
  C5.2.8   ii zero speed v0    345, 335 kph (SWEEP: r26_dc_v0345 / 335), slope -20 held
  C5.2.9   ES window W         3.5, 3.0 MJ (SWEEP: r26_dc_soc35 / 30); 4.5 MJ context
                               (REG, r26_l_soc, decision 98)
  = 10 points per circuit-world, 40 in all (Suzuka, Monza x fast, slow; decision 92).
  Run order (decision 94): C5.2.10, C5.2.7, C5.2.8, C5.2.9; within a knob nearest the
  anchor first; context points (upward) last and outside the downward stop rule.

HOW EACH KNOB ENTERS THE MODEL
  C5.2.7   |P_k| <= P7 on both signs (collocation C2'); deploy table min(C5.2.8, P7);
           torque tables clipped at P7; D-A S- harvest table clipped at P7.
  C5.2.8   branch ii (R26 quali mode, session.quali_deploy_key) P = 20 (v0 - v) below
           v0, 0 above; with the P7 clip the plateau ends at v0 - P7 / 20. D-A slow
           cars never deploy; the fast car is pinned to its own P_k.
  C5.2.9   box 0 <= E <= W AND the full start E(0) = W (both move: disclosed); D-A
           S- budget B = min(R, W).
  C5.2.10  recharge integral <= R; B = min(R, W).

SKIP RULES (pre-solve, on the anchor = R26 best-of at 8.5 MJ of the same circuit-world,
ranked by flatout_index.ranked_laps under the ladder protocol)
  idle_cap (decision 97 (c)): a C5.2.10 point with R >= anchor harvest + TAU_MJ.
  idle_v0  (decision 89, the skip check applied to the anchor lap itself, agreed before
           the build): a C5.2.8 point with anchor top speed < v0 - P7/20 - one cap-grid
           cell (collocate_gate1.V_GRID_STEP; the linear table rounds the kink within
           one cell).
  Basis for both: the anchor lap satisfies the point's tighter constraint, and a lap
  optimal over a larger feasible set that lies in a smaller one is optimal over the
  smaller one, so the point would only reproduce the anchor. Neither metric moves:
  S- slow cars never deploy and B = min(R, W) = W for R >= W; D-B reads the same lap.
  A skipped point carries the anchor's lap and is NOT RANKED (no lap-time change).

REUSE. A point whose required starts (ladder_w8.starts_used: K = 3 +
5 ms escalation, K = 8 forced in the FORCE_K8 worlds) are all on disk, at least one
solved, and whose best-of stamp holds the world (stamp_q_d, stamp_mu, stamp_q_l within
h1_map_v20.STAMP_RTOL; flatout_index._load already refuses a stale rule / mass stamp).
Otherwise SOLVE, listing the starts missing; all attempted and none solved = ALL FAILED
(the decision 94 stop rule then holds that knob below this point in this world).

PLAN RUN 1 RECORD (data\\dc_points_plan.txt). Predictions registered before the run:
  (1) Suzuka slow: both C5.2.8 points SKIP (idle v0; frozen L2 R26 top speed 310.6 kph
      below both plateau ends 327.5 / 317.5 kph)                         PASS
  (2) Monza fast: the 7 MJ point SKIPs (idle cap; anchor harvest 6.557 MJ)  PASS
  (3) Suzuka, both worlds: r26_l_ers and r26_l_soc REUSE                  PASS
  Anchors (r26 8.5 MJ best-of): Suzuka fast 'pert' harvest 8.499 MJ, top 348.1 kph;
  Suzuka slow 'pert6' 8.501 MJ, 310.6 kph; Monza fast 'pert' 6.557 MJ, 353.1 kph;
  Monza slow 'pert' 8.495 MJ, 341.1 kph. Reused bests: Suzuka fast r26_l_ers 'pert',
  r26_l_soc 'base'; Suzuka slow both 'pert2'.
  Points: 3 SKIP, 4 REUSE, 33 SOLVE. Solves listed: Suzuka fast 24, Suzuka slow 48,
  Monza fast 27, Monza slow 80; total 179 (+5 per escalated K = 3 point). No WORLD
  MISMATCH, no ALL FAILED. Every slow-world SOLVE point needs K = 8 (FORCE_K8).

Mode: plan (per circuit-world table and solve count).
"""
from __future__ import annotations

import argparse
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

ANCHOR_SET, ANCHOR_CAP = "r26", 8.5
CIRCUITS = ("suzuka", "monza")
WORLDS = ("fast", "slow")
TAU_MJ = 0.05                                   # = cap_check_circuit.HARV_TOL (test)
KNOB_ORDER = ("C5.2.10", "C5.2.7", "C5.2.8", "C5.2.9")


@dataclass(frozen=True)
class Point:
    knob: str            # article
    value: float         # on the knob's own axis (MJ, kW, kph, MJ)
    stem: str            # rulebook version stem
    cap: float           # C5.2.10 recharge cap of the solve [MJ]
    tag: str             # REG | SWEEP
    context: bool        # upward point: outside the downward stop rule


POINTS = (
    Point("C5.2.10", 7.0, "r26", 7.0, "REG", False),
    Point("C5.2.10", 5.0, "r26", 5.0, "SWEEP", False),
    Point("C5.2.7", 325.0, "r26_dc_ers325", 8.5, "SWEEP", False),
    Point("C5.2.7", 300.0, "r26_dc_ers300", 8.5, "SWEEP", False),
    Point("C5.2.7", 375.0, "r26_l_ers", 8.5, "REG", True),
    Point("C5.2.8", 345.0, "r26_dc_v0345", 8.5, "SWEEP", False),
    Point("C5.2.8", 335.0, "r26_dc_v0335", 8.5, "SWEEP", False),
    Point("C5.2.9", 3.5, "r26_dc_soc35", 8.5, "SWEEP", False),
    Point("C5.2.9", 3.0, "r26_dc_soc30", 8.5, "SWEEP", False),
    Point("C5.2.9", 4.5, "r26_l_soc", 8.5, "REG", True),
)


# ----------------------------------------------------------------- kernels ------
def plateau_end_kph(v0, p7):
    """Speed where the branch ii line 20 (v0 - v) meets the C5.2.7 ceiling p7."""
    return float(v0) - float(p7) / 20.0


def idle_cap(harvest_anchor, cap, tau=TAU_MJ):
    """Decision 97 (c): the cap cannot bind on the anchor lap."""
    return bool(float(cap) >= float(harvest_anchor) + tau)


def idle_v0(vmax_anchor_kph, v0, p7, cell_kph):
    """The anchor lap never reaches the point's plateau end (one grid cell margin)."""
    return bool(float(vmax_anchor_kph) < plateau_end_kph(v0, p7) - float(cell_kph))


def skip_reason(p, anchor, p7, cell_kph, tau=TAU_MJ):
    """Why point p is skipped given the anchor summary (harvest MJ, vmax kph), or None."""
    if anchor is None:
        return None
    if p.knob == "C5.2.10" and idle_cap(anchor["harvest"], p.cap, tau):
        return (f"idle cap: anchor harvest {anchor['harvest']:.3f} MJ + {tau:g} "
                f"<= {p.cap:g} MJ")
    if p.knob == "C5.2.8" and idle_v0(anchor["vmax"], p.value, p7, cell_kph):
        return (f"idle v0: anchor top speed {anchor['vmax']:.1f} kph < plateau end "
                f"{plateau_end_kph(p.value, p7):.1f} - {cell_kph:.3f} kph")
    return None


def world_problem(lap, q_d, mu, q_l, rtol):
    """None if the lap's stamp holds this world, else the reason (as h1_map_v20)."""
    for k, want in (("stamp_q_d", q_d), ("stamp_mu", mu), ("stamp_q_l", q_l)):
        if k not in lap:
            return f"no {k} in the setup stamp"
        if not np.isclose(float(lap[k]), want, rtol=rtol, atol=0.0):
            return f"{k} {float(lap[k]):.6g} != world {want:.6g}"
    return None


def status(missing, n_ok, world_prob, skip):
    """SKIP | REUSE | SOLVE | ALL FAILED | WORLD MISMATCH for one point."""
    if skip is not None:
        return "SKIP"
    if missing:
        return "SOLVE"
    if n_ok == 0:
        return "ALL FAILED"
    return "REUSE" if world_prob is None else "WORLD MISMATCH"


# ----------------------------------------------------------------- driver -------
def _set(circuit, world):
    import flatout_index as fi
    import ladder_w8 as lw
    fi.CIRCUIT, fi.WORLD = circuit, world
    lw.CIRCUIT, lw.WORLD = circuit, world
    return fi, lw


def cell_kph():
    from collocate_gate1 import V_GRID_STEP
    return float(V_GRID_STEP) * 3.6


def anchor_p7():
    from stresstest.rulebook.loader import load_rulebook
    return float(load_rulebook(ANCHOR_SET).values["C5.2.7"].value)


def point_state(stem, cap):
    """(ranked [(start, lap)], required starts, starts missing) under the ladder rule."""
    import flatout_index as fi
    import ladder_w8 as lw
    folder = fi.ref_dir(stem)
    rk, need, _ = fi.ranked_laps(folder, cap, pool=lw.ref_starts(stem, cap),
                                 force=lw.force_k8())
    missing = [k for k in need if not fi.lap_file(folder, cap, k).exists()]
    return rk, list(need), missing


def world_values(circuit, world):
    from h1_map_v20 import world_build
    wb = world_build(circuit, world)
    return wb["q_d"], wb["grip"].mu, wb["grip"].q_l


def plan():
    from h1_map_v20 import STAMP_RTOL
    p7, cell = anchor_p7(), cell_kph()
    total = 0
    for c in CIRCUITS:
        for w in WORLDS:
            _set(c, w)
            q_d, mu, q_l = world_values(c, w)
            rk, need, miss = point_state(ANCHOR_SET, ANCHOR_CAP)
            anchor = None
            if rk and not miss:
                d = rk[0][1]
                anchor = dict(start=rk[0][0], harvest=float(d["harvest"]),
                              vmax=float(np.max(d["v"])) * 3.6)
            print(f"=== D-C points: {c} {w} (R26 Issue 21, T2 model car) ===")
            print("  anchor r26 8.5 MJ: " + (
                "MISSING (no skip rule judged)" if anchor is None else
                f"best '{anchor['start']}', harvest {anchor['harvest']:.3f} MJ, "
                f"top speed {anchor['vmax']:.1f} kph"))
            n_cw = 0
            for p in sorted(POINTS, key=lambda q: KNOB_ORDER.index(q.knob)):
                sk = skip_reason(p, anchor, p7, cell)
                rk_p, need_p, miss_p = point_state(p.stem, p.cap)
                wp = None
                if rk_p and not miss_p:
                    wp = world_problem(rk_p[0][1], q_d, mu, q_l, STAMP_RTOL)
                st = status(miss_p, len(rk_p), wp, sk)
                extra = (sk if st == "SKIP" else
                         f"{len(miss_p)} of {len(need_p)} starts to solve" if st == "SOLVE"
                         else wp if st == "WORLD MISMATCH" else
                         f"best '{rk_p[0][0]}'" if st == "REUSE" else "")
                if st == "SOLVE":
                    n_cw += len(miss_p)
                print(f"  {p.knob:7s} {p.value:6g} {p.tag:5s}{' ctx' if p.context else '    '} "
                      f"{p.stem:14s} R {p.cap:g}: {st}  {extra}")
            print(f"  solves listed now: {n_cw} (escalation can add 5 per K = 3 point)")
            total += n_cw
    print(f"=== total solves listed now: {total} ===")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("mode", choices=("plan",))
    ap.parse_args()
    plan()


if __name__ == "__main__":
    main()