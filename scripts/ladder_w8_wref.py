"""Decision 46 (b): the one extra reference start for r27, Suzuka W8, slow world, 8.5 MJ.

Why. In the v20 Suzuka ladder (run 1) the nested-pair check B-a5[slow] FAILED at 8.5 MJ:
lap(r27_a5) - lap(r27) = -38.7 ms (a5 pert1 94.786 s, r27 best of 8 pert1 94.825 s).
The a5 quali cap is <= 300 kW at every speed and r27's is a flat 300 kW, everything
else identical, so every a5 lap is legal under r27: r27's 8 starts missed a basin at
least 38.7 ms better (more than dT = 24.9 ms). Detail: ladder_w8.py run 1 record.

What (registered before the run). One start 'wref' for r27 slow 8.5 MJ, warm-started
from the saved r27_a5 pert1 lap (mesh_convergence.solve_one, warm_src path: one stage
at the nominal eps). Saved in r27's reference folder as ds6_r8.5_wref.npz; ladder_w8
counts it (EXTRA_STARTS) only if it solved.
  Prediction W46: lap(r27 wref) <= lap(r27_a5 pert1) + 1 ms (TOL_W46_S, solver
  tolerance). PASS / PREDICTION MISSED.
  Stop rule: one start, accepted as it comes; no other start, no re-tune.
  If wref is r27's new best start, r27's four 8.5 MJ envelope files move to
  <env dir>/run1/ (kept, not deleted) so the ladder re-runs them on the new reference
  (budget = its j_reg + dT). Otherwise the reference and envelopes stand.

Run (from the repo root; after it, the ladder's 'run' re-solves any moved envelopes):
  .venv\\Scripts\\python -u scripts\\ladder_w8_wref.py > data\\ladder_suzuka_wref_run.txt 2>&1
  .venv\\Scripts\\python scripts\\ladder_w8.py plan --world slow
  .venv\\Scripts\\python -u scripts\\ladder_w8.py run --world slow > data\\ladder_suzuka_slow_run2.txt 2>&1
  .venv\\Scripts\\python scripts\\ladder_w8.py report > data\\ladder_suzuka_report2.txt 2>&1
"""

from __future__ import annotations

import shutil
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "src"))

import ladder_w8 as lw                                            # noqa: E402

CIRCUIT, WORLD, WINDOW = "suzuka", "slow", 8
SUP, SUB = "r27", "r27_a5"          # NEST_PAIRS["a5"]: SUP cannot be slower than SUB
CAP = 8.5
SRC_START = "pert1"                 # r27_a5's best slow 8.5 MJ start (run 1)
START = "wref"
TOL_W46_S = 1e-3                    # solver tolerance on the registered bound
RUN1_DIR = "run1"


def set_context():
    lw.CIRCUIT, lw.WORLD, lw.WINDOW = CIRCUIT, WORLD, WINDOW
    assert START in lw.EXTRA_STARTS[(CIRCUIT, WORLD, SUP, CAP)]


def judge(laps_k8, lap_wref, lap_src):
    """Pure. laps_k8: {start: lap_s} of r27's solved-and-OK K = 8 starts; lap_wref:
    the wref lap (None if it failed or did not count); lap_src: r27_a5 pert1's lap.
    Returns dict(w46 True / False / None, old_best (start, lap), new_best (start, lap),
    changed: the best start moved to wref)."""
    old = min(laps_k8.items(), key=lambda kv: kv[1]) if laps_k8 else (None, np.nan)
    if lap_wref is None:
        return dict(w46=None, old_best=old, new_best=old, changed=False)
    w46 = bool(lap_wref <= lap_src + TOL_W46_S)
    changed = old[0] is None or lap_wref < old[1]
    return dict(w46=w46, old_best=old, new_best=(START, lap_wref) if changed else old,
                changed=changed)


def env_files(stem, cap):
    return [lw.env_file(stem, cap, side, est) for side in lw.SIDES for est in lw.ENV_STARTS]


def archive_envelopes(files, ref_start, dest_name=RUN1_DIR):
    """Move the envelope files solved on another reference than ref_start to
    <their folder>/<dest_name>/ (never delete; refuse to overwrite an archived file).
    Files already on ref_start stay, so a second call moves nothing. Returns the
    moved destinations."""
    moved = []
    for f in files:
        f = Path(f)
        if not f.exists():
            continue
        with np.load(f, allow_pickle=False) as d:
            if str(d["ref_start"]) == ref_start:
                continue
        dest = f.parent / dest_name / f.name
        if dest.exists():
            raise FileExistsError(f"already archived: {dest}")
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.move(str(f), str(dest))
        moved.append(dest)
    return moved


def lite_lap(stem, start, nodes8):
    d = lw.load_ref_lite(stem, CAP, start, nodes8)
    return d["lap"] if lw.ref_ok(d) else None


def main():
    import mesh_convergence as mc
    set_context()
    win, _ = lw.w8_window()
    nodes8 = np.asarray(win.nodes, int)
    print(f"=== decision 46 (b): {SUP} {CAP:g} MJ extra start '{START}' warm from "
          f"{SUB} {SRC_START} -- {lw.ctx_label()} ===", flush=True)

    src_f = lw.ref_file(SUB, CAP, SRC_START)
    lap_src = lite_lap(SUB, SRC_START, nodes8)
    if lap_src is None:
        raise SystemExit(f"stop: the warm source {src_f} is missing or not a valid lap")
    laps_k8 = {k: lap for k in lw.STARTS_K8 if (lap := lite_lap(SUP, k, nodes8)) is not None}
    print(f"  warm source {SUB} {SRC_START}: {lap_src:.3f} s; {SUP} K = 8 best "
          f"{min(laps_k8.values()):.3f} s ({len(laps_k8)} solved)", flush=True)

    f = lw.ref_file(SUP, CAP, START)
    if f.exists():
        print(f"  {f.name} already on disk: not re-solved (stop rule: one start)", flush=True)
    else:
        src = dict(np.load(src_f, allow_pickle=False))
        mc.OUT = lw.ref_dir(SUP)
        ctx = mc.setup(SUP, CIRCUIT, WORLD)
        mc.solve_one(ctx, lw.DS, CAP, START, warm_src=src,
                     warm_meta=dict(warm_from=f"{SUB} {SRC_START}",
                                    warm_from_lap=float(lap_src),
                                    decision="46 (b)"))

    lap_w = lite_lap(SUP, START, nodes8)
    if lap_w is None:
        print(f"  {START}: failed or not a valid lap (recorded; stop rule: not retried)")
    r = judge(laps_k8, lap_w, lap_src)
    if r["w46"] is None:
        print("W46: n/a (wref did not solve)")
    else:
        print(f"W46: {'PASS' if r['w46'] else 'PREDICTION MISSED (recorded)'}   "
              f"lap(r27 wref) {lap_w:.3f} s vs {SUB} {SRC_START} {lap_src:.3f} s "
              f"(+{TOL_W46_S*1e3:.0f} ms)")
    print(f"  {SUP} {CAP:g} MJ reference: {r['old_best'][0]} {r['old_best'][1]:.3f} s -> "
          f"{r['new_best'][0]} {r['new_best'][1]:.3f} s")
    if r["changed"]:
        moved = archive_envelopes(env_files(SUP, CAP), r["new_best"][0])
        print(f"  new reference: {len(moved)} envelope file(s) moved to "
              f"{lw.env_dir(SUP) / RUN1_DIR} (kept); run the ladder for world slow next")
    else:
        print("  reference unchanged: the run-1 envelopes stand; no ladder re-run needed")


if __name__ == "__main__":
    main()