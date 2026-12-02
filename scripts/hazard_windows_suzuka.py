"""Hazard windows on Suzuka: build, check against the pre-registered W1-W5, plot.

Windows bounded by non-flat corners (hazard/windows.py: point-mass friction circle
with the fitted mu, q_l^C vs the measured speed on each corner's own approach) on
the ds-6 collocation mesh,
judged against the best-of-K laps already on disk (every saved start at ds 6)
(data/mesh_conv/R26-<MODEL_FORM>/ds6_*.npz, from mesh_convergence.py). No solve is run here.

Pre-registered (Rule 13; W1 re-registered for Option A, the first criterion missed):
  W1  number of windows                                   14..15
      (re-registered twice: the straight criterion and the lap-wide ceiling
      both missed; see the handover record)
  W2  windows wrapping s = 0                               exactly 1
  W3  best-of peak strictly interior to every window      all (each cap)
  W4  prominent best-of v-peaks outside every window       0 (each cap)
  W5  the 5e non-uniqueness site, s = 3300..3550 m          inside one window
  W6  prominent best-of v-peaks per window                  <= 1 (each cap): a
      merged window would hide the lower of two hazards

Two graphs (Rule 14):
  hazard_windows_map.png     validation  -- track map, windows and apexes
  hazard_windows_speed.png   engineering -- best-of v(s) per cap with the windows

The block above is the v18/v19 design (one Suzuka car, no world).

v20 (decision 38 (a), registered BEFORE the run). The car changed (C5.2.8 ii, m 772
kg, grip re-fitted: mu 1.657, q_l^C 3.334) and Suzuka is bracketed (world fast q_d
0.4798 / slow 0.9347). The windows use measured speed, m, mu and q_l^C, NOT q_d, and
Suzuka's grip is the live fit (no mu bracket), so ONE window set serves both worlds.
W1, W2, W5 are judged once; W3, W4, W6 per world against that world's R26 best-of
laps (the noise-floor run, decision 34; 8 starts per cap). Added:
  W7  W8 is the SAME stretch as in v19: its mesh nodes equal the nodes stored in every
      archived v19 W8 envelope file (data/envelope/**/ds6_W08_*.npz under a *_v19
      folder; nodes only are read, the v19 stamp is not checked). The ladder picks
      Suzuka's window by its index, so a changed window count would silently move
      "W8" to another stretch. FAIL -> stop: pinning W8 by its apex pair (as Monza
      already is) is a separate decision.
Predictions (PASS / PREDICTION MISSED). Basis: the flat test depends mainly on m/q_l^C,
231.1 (v19, 768 kg / 3.323) -> 231.6 (v20, 772 / 3.334), so the classification of
every corner should hold:
  WP1  W1 count in the band (14-15) and W2 PASS, as committed
  WP2  W7 PASS (W8 unchanged)
  WP3  W3, W4, W5 and W6 PASS in both worlds and at both caps
Folder fix (v20): the module no longer resolves a results folder at import (it raised
for a bracketed Suzuka, breaking every importer of build_windows, incl. ladder_w8 and
windows_circuit); res_dir(world) resolves it per world.
Figures: hazard_windows_map.png (validation, once) and hazard_windows_speed_<world>.png
(engineering, per world).

Run (repo root):
  .venv\\Scripts\\python scripts\\hazard_windows_suzuka.py > data\\windows_suzuka.txt 2>&1
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import find_peaks

from stresstest.hazard.windows import (GAP_FACTOR, approach_max, corner_speed,
                                       hazard_windows)
from stresstest.physics.grip import G_STD
from stresstest.physics.mass import min_mass
from stresstest.world.align import align_car_data
from stresstest.world.openf1 import load_car_data, load_fastest_lap_xy
from stresstest.world.segment import segment_track

from collocate_gate1 import collo_world
from mesh_convergence import load_best, results_dir
from plot_gate1_qss import (MIN_STRAIGHT, R_CORNER, build_world, fit_grip,
                            held_value_mask)

HERE = Path(__file__).resolve().parent
VERSION = "R26"                                   # rule version of the laps (Rule 21)
WORLDS = ("fast", "slow")                         # v20: Suzuka bracket worlds
V19_ENV_ROOT = HERE.parent / "data" / "envelope"  # W7: archived v19 W8 envelope files
W8_INDEX = 8
DS = 6.0                                          # sweep mesh (protocol: ds 6 x 2 starts)
CAPS = (8.5, 4.0)                                 # C5.2.10 sweep values on disk, MJ
N_WIN = (14, 15)                                  # W1 band (Option A, approach ceiling)
SITE_5E = (3300.0, 3550.0)                        # W5, m (handover v12, 5e finding 4)
PEAK_PROM_KMH = 10.0                              # W4 diagnostic knob only: what counts
                                                  # as a "prominent" peak; it does not
                                                  # enter any result (Rule 24)


def res_dir(world):
    """The R26 Suzuka laps of one bracket world, current force model (v20)."""
    return results_dir(VERSION, "suzuka", world)


def best_of(cap, world):
    """Best-of-K lap (min lap time over every saved start) at ds 6 for one cap and
    world: (lap, start, s, v). Shared loader: mesh_convergence.load_best."""
    d, start = load_best(res_dir(world), DS, cap)
    return float(d["lap"]), start, d["s"], d["v"]


def v19_w8_nodes(root=None):
    """Node arrays stored in the archived v19 W8 envelope files: {file: nodes}.
    Only files under a folder whose name ends in '_v19' are read; only 'nodes'.
    root None = V19_ENV_ROOT (read at call time)."""
    root = Path(V19_ENV_ROOT if root is None else root)
    out = {}
    for f in sorted(Path(root).rglob(f"ds{DS:g}_W{W8_INDEX:02d}_*.npz")):
        if not any(part.endswith("_v19") for part in f.relative_to(root).parts[:-1]):
            continue
        d = np.load(f, allow_pickle=False)
        if "nodes" in d.files:
            out[str(f.relative_to(root))] = np.asarray(d["nodes"], int)
    return out


def w7_identity(nodes_v20, v19):
    """W7: (ok, reason). ok iff at least one v19 file was found, the v19 files agree
    with each other, and the v20 W8 nodes equal them."""
    if not v19:
        return False, "no archived v19 W8 envelope file found"
    arrs = list(v19.values())
    if any(not np.array_equal(a, arrs[0]) for a in arrs[1:]):
        return False, f"the {len(arrs)} v19 files disagree with each other"
    if not np.array_equal(np.asarray(nodes_v20, int), arrs[0]):
        return False, (f"v20 W8 has {len(nodes_v20)} nodes "
                       f"({int(nodes_v20[0])}..{int(nodes_v20[-1])}), v19 {len(arrs[0])} "
                       f"({int(arrs[0][0])}..{int(arrs[0][-1])})")
    return True, f"{len(arrs[0])} nodes, identical in {len(arrs)} v19 file(s)"


def pred(flag):
    return "PASS" if flag else "PREDICTION MISSED (recorded)"


def ok(flag):
    return "PASS" if flag else "FAIL"


def build_windows(circuit=None, mu_scale=1.0):
    """The committed Group-3 windows on the ds-6 collocation mesh, with the inputs
    they were built from. Shared by this script and envelope_run.py, so the envelope
    solves use exactly the windows judged here (W1-W6).
    circuit: world/circuits.py key; None = Suzuka with the live grip fit (every
    existing caller: identical to v18). A circuit with grip_fixed (Monza, decision
    29e) uses that (mu, q_l^C), mu multiplied by mu_scale (its mu bracket)."""
    from types import SimpleNamespace
    from stresstest.world.circuits import get_circuit
    circ = get_circuit(circuit)
    if circ.grip_fixed is None and mu_scale != 1.0:
        raise ValueError(f"{circ.name}: mu_scale needs a fixed-grip circuit")
    trace = load_fastest_lap_xy(circ.year, circ.country, circ.session,
                                circuit=circ.openf1_short)
    car = load_car_data(circ.year, circ.country, circ.session, circuit=circ.openf1_short)
    m = min_mass("qualifying")
    world = build_world(trace)
    aligned = align_car_data(trace, car)
    bad = held_value_mask(aligned.speed)
    if circ.grip_fixed is None:
        grip = fit_grip(world, aligned, m)
    else:
        grip = SimpleNamespace(mu=circ.grip_fixed[0] * mu_scale, q_l=circ.grip_fixed[1])
    s_meas, v_meas = aligned.s[~bad], aligned.speed[~bad]  # MEASURED, m/s
    geo = world["geo"]
    segs = segment_track(geo.s, geo.kappa, r_corner=R_CORNER,
                         min_straight=MIN_STRAIGHT)
    s_c, _, _, L = collo_world(world, DS)
    wins, dropped, unmeasured = hazard_windows(segs, s_c, L, m=m, mu=grip.mu, q_l=grip.q_l,
                                   s_meas=s_meas, v_meas=v_meas, g=G_STD,
                                   r_detect=R_CORNER, scale=world["scale"])
    return dict(m=m, world=world, grip=grip, s_meas=s_meas, v_meas=v_meas, geo=geo,
                segs=segs, s_c=s_c, L=L, wins=wins, dropped=dropped,
                unmeasured=unmeasured, circ=circ, trace=trace, car=car, aligned=aligned)


def main(worlds=WORLDS):
    b = build_windows()
    m, world, grip, s_meas, v_meas, geo, segs = (b["m"], b["world"], b["grip"],
                                                 b["s_meas"], b["v_meas"], b["geo"],
                                                 b["segs"])
    s_c, L, wins, dropped, unmeasured = (b["s_c"], b["L"], b["wins"], b["dropped"],
                                         b["unmeasured"])
    n_uniq = len(s_c) - 1

    print(f"=== hazard windows: Suzuka, ds {DS:g} m ({n_uniq} unique nodes) ===")
    print(f"    m {m:.0f} kg, mu {grip.mu:.3f}, q_l {grip.q_l:.3f}: flat at any speed "
          f"above R = {m / (grip.mu * grip.q_l):.0f} m; measured top speed "
          f"{3.6 * v_meas.max():.1f} km/h; detection R_c {R_CORNER:g} m")
    print("    corners (apex s on mesh axis, R, v_c, measured approach max, class):")
    apx = sorted((float(np.mod(c.apex_s * world["scale"], L)), c.apex_kappa)
                 for c in segs if c.kind == "corner")
    sm = np.mod(s_meas, L)
    gap_tol = GAP_FACTOR * float(np.median(np.diff(np.sort(sm))))
    print(f"    approach counts as measured if no gap > {gap_tol:.0f} m "
          f"({GAP_FACTOR:g} x median sample spacing)")
    unm_s = {round(a, 3) for a, _ in unmeasured}
    nf_s = {round(w.apex_in, 3) for w in wins} | {round(w.apex_out, 3) for w in wins}
    nf_s |= {round(a, 3) for a, _, _ in dropped} | {round(b, 3) for _, b, _ in dropped}
    for k, (a_k, kap) in enumerate(apx):
        vc = float(corner_speed(kap, m, grip.mu, grip.q_l, G_STD))
        va, measured = approach_max(sm, v_meas, apx[k - 1][0], a_k, L, gap_tol)
        if round(a_k, 3) in unm_s:
            cls = "NON-FLAT (unmeasured approach)"
        else:
            cls = "NON-FLAT" if round(a_k, 3) in nf_s else "flat"
        vtxt = "inf" if np.isinf(vc) else f"{3.6 * vc:6.1f}"
        atxt = f"{3.6 * va:6.1f}" if measured else "   gap"
        print(f"      {a_k:6.0f} m  R {1 / abs(kap):7.1f} m  v_c {vtxt:>6} km/h  "
              f"approach {atxt} km/h  {cls}")
    print(" #  apex_in  apex_out  window[m]  vc_in  vc_out [km/h]  nodes  wraps")
    for w in wins:
        print(f"{w.index:2d} {w.apex_in:8.0f} {w.apex_out:9.0f} {w.window_len:10.0f}"
              f" {3.6 * w.vc_in:6.1f} {3.6 * w.vc_out:7.1f} {len(w.nodes):12d}  {w.wraps}")
    for a, b, n in dropped:
        print(f"    dropped (< 3 nodes): {a:.0f} -> {b:.0f} m, {n} nodes")

    w1 = N_WIN[0] <= len(wins) <= N_WIN[1]
    w2 = sum(w.wraps for w in wins) == 1
    print(f"W1 windows = {len(wins)} (band {N_WIN[0]}-{N_WIN[1]}): {ok(w1)}")
    print(f"W2 wrapping windows = {sum(w.wraps for w in wins)} (expect 1): {ok(w2)}")
    w8 = {w.index: w for w in wins}.get(W8_INDEX)
    if w8 is None:
        w7, why = False, f"no window W{W8_INDEX} in the v20 build"
    else:
        print(f"    v20 W8: {w8.apex_in:.0f} -> {w8.apex_out:.0f} m ({w8.window_len:.0f} m, "
              f"{len(w8.nodes)} nodes)")
        w7, why = w7_identity(w8.nodes, v19_w8_nodes())
    print(f"W7 W8 identical to v19: {ok(w7)}  ({why})")

    checks = {}
    for wname in worlds:
        checks[wname] = judge_laps(wname, wins, s_c, n_uniq, L)
    in_site = [w.index for w in wins
               if np.all(np.isin(np.flatnonzero((s_c[:n_uniq] >= SITE_5E[0])
                                                & (s_c[:n_uniq] <= SITE_5E[1])),
                                 w.nodes))]
    w5 = len(in_site) == 1
    print(f"W5 5e site {SITE_5E[0]:.0f}-{SITE_5E[1]:.0f} m inside window(s) "
          f"{in_site}: {ok(w5)}")
    print("=== v20 predictions (decision 38) ===")
    print(f"WP1 W1 and W2 as committed: {pred(w1 and w2)}")
    print(f"WP2 W7 (W8 unchanged): {pred(w7)}")
    wp3 = w5 and all(all(c.values()) for c in checks.values())
    print(f"WP3 W3, W4, W5, W6 in {', '.join(worlds)}: {pred(wp3)}")

    nonflat = [g for g in segs if g.kind == "corner"
               and round(float(np.mod(g.apex_s * world["scale"], L)), 3) in nf_s]
    make_map(geo, world["scale"], segs, nonflat, wins)


def judge_laps(world, wins, s_c, n_uniq, L):
    """W3, W4, W6 for one world's R26 best-of laps (both caps); draws its speed figure.
    Returns {check: bool} over both caps."""
    res = dict(W3=True, W4=True, W6=True)
    laps = {}
    for cap in CAPS:
        lap, start, s_l, v_l = best_of(cap, world)
        if not np.allclose(s_l, s_c):
            raise ValueError(f"{cap:g} MJ lap is not on the ds-{DS:g} mesh")
        laps[cap] = (lap, start, v_l)
        vu = v_l[:n_uniq]
        print(f"--- {VERSION} world {world} {cap:g} MJ best-of: {lap:.3f} s ({start}) ---")
        w3 = True
        for w in wins:
            k = int(np.argmax(vu[w.nodes]))
            interior = 0 < k < len(w.nodes) - 1
            w3 &= interior
            print(f"   window {w.index}: peak {3.6 * vu[w.nodes][k]:6.1f} km/h at "
                  f"s = {s_c[w.nodes[k]]:6.0f} m  interior={interior}")
        print(f"W3 [{world} {cap:g} MJ] all peaks interior: {ok(w3)}")
        res["W3"] &= bool(w3)
        # periodic peak search: tile three laps, keep the middle copy
        v3 = np.tile(vu, 3) * 3.6
        pk, _ = find_peaks(v3, prominence=PEAK_PROM_KMH)
        pk = pk[(pk >= n_uniq) & (pk < 2 * n_uniq)] - n_uniq
        covered = np.zeros(n_uniq, bool)
        for w in wins:
            covered[w.nodes] = True
        missed = [int(p) for p in pk if not covered[p]]
        per_win = [int(np.isin(pk, w.nodes).sum()) for w in wins]
        multi = [w.index for w, n in zip(wins, per_win) if n > 1]
        print(f"W6 [{world} {cap:g} MJ] prominent peaks per window {per_win}, windows "
              f"with > 1: {multi}: {ok(not multi)}")
        print(f"W4 [{world} {cap:g} MJ] prominent peaks {len(pk)}, outside every window "
              f"{len(missed)}"
              + (f" at s = {[round(float(s_c[p])) for p in missed]}" if missed else "")
              + f": {ok(not missed)}")
        res["W6"] &= not multi
        res["W4"] &= not missed
    make_speed_figure(world, wins, s_c, L, laps)
    return res


def make_map(geo, scale, segs, nonflat, wins):
    cols = plt.cm.tab10(np.arange(len(wins)) % 10)
    sx = geo.s * scale

    # validation: track map with the windows and the corner apexes
    fig, ax = plt.subplots(figsize=(8, 7))
    ax.plot(geo.x, geo.y, color="0.75", lw=6, zorder=1)
    for w, c in zip(wins, cols):
        if w.wraps:
            m = (sx >= w.apex_in) | (sx <= w.apex_out)
        else:
            m = (sx >= w.apex_in) & (sx <= w.apex_out)
        xm = np.where(m, geo.x, np.nan)
        ym = np.where(m, geo.y, np.nan)
        ax.plot(xm, ym, color=c, lw=3, zorder=2,
                label=f"W{w.index}: {w.window_len:.0f} m")
    nf_ids = {id(g) for g in nonflat}
    for g in segs:
        if g.kind == "corner":
            i = int(np.argmin(np.abs(geo.s - g.apex_s)))
            filled = id(g) in nf_ids
            ax.plot(geo.x[i], geo.y[i], "^", ms=6, zorder=3, mec="k",
                    mfc="k" if filled else "none")
    ax.plot(geo.x[0], geo.y[0], "ks", ms=8, zorder=4, label="s = 0")
    ax.set_aspect("equal")
    ax.set_xlabel("x [m]")
    ax.set_ylabel("y [m]")
    ax.set_title("Suzuka hazard windows (filled = non-flat apex, hollow = flat)")
    ax.legend(fontsize=7, loc="best", ncol=2)
    fig.tight_layout()
    fig.savefig(HERE / "hazard_windows_map.png", dpi=150)
    plt.close(fig)
    print("figure: scripts/hazard_windows_map.png")


def make_speed_figure(world, wins, s_c, L, laps):
    """Engineering: one world's best-of v(s) per cap with the windows shaded."""
    cols = plt.cm.tab10(np.arange(len(wins)) % 10)
    fig, ax = plt.subplots(figsize=(12, 5))
    for w, c in zip(wins, cols):
        spans = ([(w.apex_in, L), (0.0, w.apex_out)] if w.wraps
                 else [(w.apex_in, w.apex_out)])
        for a, b in spans:
            ax.axvspan(a / 1e3, b / 1e3, color=c, alpha=0.15, lw=0)
        ax.text(((w.apex_in + w.window_len / 2) % L) / 1e3, 3.0 + 12.0 * (w.index % 2),
                f"W{w.index}", ha="center", fontsize=8)
    for (cap, (lap, start, v)), ls in zip(laps.items(), ("-", "--")):
        ax.plot(s_c / 1e3, 3.6 * v, ls, color="k", lw=1.2,
                label=f"{VERSION} {cap:g} MJ best-of ({lap:.3f} s, {start})")
    ax.axvspan(SITE_5E[0] / 1e3, SITE_5E[1] / 1e3, ymin=0.0, ymax=0.04,
               color="r", alpha=0.6, label="5e non-uniqueness site")
    ax.set_xlim(0, L / 1e3)
    ax.set_ylim(0, None)
    ax.set_xlabel("s [km]")
    ax.set_ylabel("v [km/h]")
    ax.set_title(f"Legal-optimal (T2) speed and hazard windows, Suzuka Q, world {world}, "
                 f"ds {DS:g} m")
    ax.legend(fontsize=8, loc="lower right")
    fig.tight_layout()
    fig.savefig(HERE / f"hazard_windows_speed_{world}.png", dpi=150)
    plt.close(fig)
    print(f"figure: scripts/hazard_windows_speed_{world}.png")


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--world", nargs="+", choices=WORLDS, default=list(WORLDS))
    main(tuple(ap.parse_args().world))