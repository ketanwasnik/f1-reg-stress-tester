"""Hazard windows on a second circuit, robustness to the mu bracket, and credibility.

Decision 29, build step 6 (Monza). 
No T2 solve: the windows are world + car + MEASURED speed (hazard/windows.py), identical for
every rule version and recharge cap. Rule version of the QSS credibility test: R26.

Windows: hazard_windows_suzuka.build_windows(circuit, mu_scale) -- the committed
construction (a corner bounds a window iff its grip-limited speed v_c(kappa; mu, q_l)
is below the measured speed on its approach), with Monza's fixed grip from
world/circuits.py (mu 1.657 x mu_scale, q_l^C 3.895; decision 29e).

Why the mu check. Monza carries mu as a bracket (x0.9 / x1.1, decision 29e rule). The
flat test depends on mu, so a corner could bound a window at one end of the bracket and
not at the other; a hazard window must exist in every world it is compared in.

Credibility (v17 made it qualitative: Suzuka W10/W14 carry an "exit-speed caveat" from
the corner-speed bias; W8 is the credible window). Here it is MEASURED: a window is
CREDIBLE iff its three-pass QSS peak speed moves by <= RES_S_KMH (1.2 km/h, ladder_w8
resolution) across mu x0.9 / x1.1, at both q_d bracket ends (q_l^C held, as in
grip_circuit.py). A window whose peak is set by corner exit inherits the grip
uncertainty; one whose peak is set by the straight does not. QSS = full legal deploy,
no energy limit: a proxy (the energy-limited T2 lap reaches top speed less often, so
long-straight windows may be MORE grip-sensitive under T2 than here; disclosed).

PRE-REGISTERED (Rules 13, 25)
  M0  window count in N_WIN_BAND (5..9: chicanes may give two apexes each; Lesmo 1/2,
      Ascari, Parabolica)
  M1  each of the N_LONG longest straights (segment_track, Gate-1 knobs) lies inside
      ONE window (no boundary inside a long straight)
  M2  exactly one window wraps s = 0
  M3  the windows (apex_in, apex_out) are identical at mu x0.9, x1.0, x1.1
  P-C the windows holding the main straight, the Curva Grande straight (Rettifilo ->
      Roggia) and the Serraglio straight (Lesmo 2 -> Ascari) are CREDIBLE; >= 3
      credible windows

FIGURES (Rule 14; scripts/, never committed)
  windows_<key>_validation.png   track map: windows coloured, non-flat apexes, credible
                                 windows solid / others dashed
  windows_<key>_engineering.png  QSS v(s) at mu x0.9 / 1.0 / 1.1 (q_d both ends) with the
                                 windows shaded and each window's peak change annotated

RUN RECORD
 Monza, mu 1.657, q_l^C 3.895, ds 6. Seven windows (map names checked on the validation figure):
  W0 882->913 (31 m, inside the Rettifilo chicane)  peak change 6.40 km/h  not credible
  W1 913->2090 (1177 m, Rettifilo -> Roggia, Curva Grande)  0.01  CREDIBLE
  W2 2090->2496 (407 m, Roggia -> Lesmo 1)  5.32  not credible
  W3 2496->2813 (317 m, Lesmo 1 -> Lesmo 2)  6.63  not credible
  W4 2813->3890 (1077 m, Lesmo 2 -> Ascari, Serraglio)  0.02  CREDIBLE
  W5 3890->5090 (1200 m, Ascari -> Parabolica)  0.00  CREDIBLE
  W6 5090->882 (1538 m, Parabolica -> Rettifilo, main straight, wraps)  0.00  CREDIBLE
M0 PASS (7), M1 PASS, M2 PASS, P-C PASS (credible 1, 4, 5, 6; main / Curva Grande /
Serraglio among them). M3 FAIL: at mu x0.9 the second Roggia apex (2124 m, 34 m after
the first) turns non-flat and splits W2; the four CREDIBLE windows are identical at mu
x0.9 / x1.0 / x1.1. One unmeasured approach (most likely Parabolica's, which holds the
92.8 m position gap of this lap; Parabolica is non-flat either way).
Reading: windows between close slow corners (W0, W2, W3) inherit the grip uncertainty;
the long-straight windows do not (in the QSS proxy). Caveat stands: W6 starts at the
Parabolica exit, whose QSS speed moves ~45 km/h over the mu bracket; under the
energy-limited T2 lap W6's peak may not saturate.

The record above is the v19 baseline (A2, NTM 44, q_l^C 3.895, q_d [0.3518, 0.4163]).

v20 (decision 38 (a), registered BEFORE the run). Re-run unchanged on the v20 car:
m 772 kg, q_l^C 3.905, mu 1.657 x0.9 / x1.1, q_d bracket [0.3516, 0.6311], QSS
credibility under R26 C5.2.8 ii (A2 withdrawn). The windows use m, mu, q_l^C and the
measured speed, not q_d; the QSS credibility uses both q_d ends. Added:
  M4  the ladder window W6 (Parabolica -> Rettifilo, named by its index in the nominal
      mu x1.0 build) appears with the SAME apex pair and nodes in the mu x0.9 and x1.1
      builds -- exactly what ladder_w8.w8_window() requires before any Monza solve.
Predictions (PASS / PREDICTION MISSED). Basis: m / q_l^C 197.2 (v19, 768 / 3.895) ->
197.7 (v20, 772 / 3.905), so the corner classification should hold:
  MP1  M0 (7 windows), M1, M2 PASS; M3 FAILS exactly as in v19 (only the second Roggia
       apex splits W2 at mu x0.9)
  MP2  M4 PASS
  MP3  P-C PASS with the same four credible windows (1, 4, 5, 6); W6 peak change
       <= 1.2 km/h (the main straight sets W6's peak, not the Parabolica exit)

Run (repo root):
  .venv\\Scripts\\python scripts\\windows_circuit.py --circuit monza > data\\windows_monza.txt 2>&1
"""
import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from hazard_windows_suzuka import build_windows                     # noqa: E402
from ladder_w8 import RES_S_KMH                                     # noqa: E402
from plot_gate1_qss import (DS_MESH, R_CORNER, RULE_VERSION, build_gears,  # noqa: E402
                            held_value_mask, make_closures, resample)

from stresstest.physics import qss                                  # noqa: E402
from stresstest.rulebook.loader import load_rulebook                # noqa: E402

HERE = Path(__file__).resolve().parent
N_WIN_BAND = (5, 9)
N_LONG = 4
P_C_MIN = 3
LADDER_WINDOW = {"monza": 6}          # M4: the Step 5 ladder window per circuit
V19_CREDIBLE = {"monza": (1, 4, 5, 6)}  # MP3: the v19 credible set


# ----------------------------------------------------------------- kernel -------
def in_arc(s, a, b, L):
    """Mask of s inside the cyclic arc a -> b (in travel direction) on a lap of L."""
    s = np.mod(np.asarray(s, float), L)
    a, b = a % L, b % L
    return ((s >= a) & (s <= b)) if a <= b else ((s >= a) | (s <= b))


def arc_inside(a0, b0, a, b, L):
    """True iff the cyclic arc a0 -> b0 lies inside the cyclic arc a -> b."""
    len_w = (b - a) % L
    return ((a0 - a) % L) <= len_w and ((b0 - a) % L) <= len_w and \
        ((b0 - a0) % L) <= len_w


def window_key(wins):
    return tuple((round(w.apex_in, 1), round(w.apex_out, 1)) for w in wins)


def same_window_in(w_nom, wins):
    """M4 (mirrors ladder_w8.w8_window): True iff exactly one window of `wins` has the
    nominal window's apex pair, and its nodes are identical."""
    match = [w for w in wins if np.isclose(w.apex_in, w_nom.apex_in)
             and np.isclose(w.apex_out, w_nom.apex_out)]
    return len(match) == 1 and np.array_equal(match[0].nodes, w_nom.nodes)


# ----------------------------------------------------------------- driver -------
def run(key):
    from stresstest.world.circuits import get_circuit
    circ = get_circuit(key)
    scales = (1.0,) + tuple(circ.mu_scale_bracket or ())
    builds = {sc: build_windows(key, sc) for sc in scales}
    b = builds[1.0]
    L, scale = b["L"], b["world"]["scale"]
    straights = sorted([sg for sg in b["segs"] if sg.kind == "straight"],
                       key=lambda sg: sg.length, reverse=True)
    long_ = straights[:N_LONG]
    containing = []
    for sg in long_:
        a0, b0 = (sg.s0 * scale) % L, (sg.s1 * scale) % L
        hits = [w.index for w in b["wins"] if arc_inside(a0, b0, w.apex_in, w.apex_out, L)]
        containing.append((sg, a0, b0, hits))

    # QSS credibility
    rb = load_rulebook(RULE_VERSION)
    sched, _ = build_gears(b["car"], b["trace"])
    drive_force_at, deploy_dc_at = make_closures(rb, sched)
    bad = held_value_mask(b["aligned"].speed)
    s_u, kappa_u, theta_u, _, _ = resample(b["world"], b["aligned"], bad, DS_MESH)
    mu0, q_l = b["grip"].mu, b["grip"].q_l
    qds = circ.q_d_bracket or (circ.require_q_d(),)
    qssr = {}
    for qd in qds:
        for sc in scales:
            r = qss.solve_qss(s_u, kappa_u, theta_u, b["m"], mu0 * sc, q_l, qd,
                              drive_force_at, deploy_dc_at, lap_length=L)
            qssr[(qd, sc)] = r
    peaks = {}
    for w in b["wins"]:
        msk = in_arc(s_u, w.apex_in, w.apex_out, L)
        peaks[w.index] = {k: float(np.max(r.v[msk])) * 3.6 for k, r in qssr.items()}
    sens = {i: max(abs(p[(qd, sc)] - p[(qd, 1.0)]) for qd in qds for sc in scales)
            for i, p in peaks.items()}
    return dict(circ=circ, builds=builds, b=b, L=L, scale=scale, straights=straights,
                containing=containing, qds=qds, scales=scales, qss=qssr, s_u=s_u,
                peaks=peaks, sens=sens)


def tag(ok, pred=False):
    return "PASS" if ok else ("PREDICTION MISSED" if pred else "FAIL")


def report(r):
    b = r["b"]
    print(f"=== hazard windows: {r['circ'].name}, ds 6 (mu {b['grip'].mu:.3f}, q_l^C "
          f"{b['grip'].q_l:.3f}; QSS credibility [{RULE_VERSION}]) ===")
    print(f"    flat at any speed above R = {b['m'] / (b['grip'].mu * b['grip'].q_l):.0f} m; "
          f"detection R_c {R_CORNER:g} m; unmeasured approaches {len(b['unmeasured'])}")
    print(" #  apex_in  apex_out  len[m]  vc_in  vc_out [km/h]  wraps  QSS peak (q_d lo, "
          "mu x1.0)  max |change| over mu bracket  credible")
    for w in b["wins"]:
        p0 = r["peaks"][w.index][(r["qds"][0], 1.0)]
        cred = r["sens"][w.index] <= RES_S_KMH
        print(f"{w.index:2d} {w.apex_in:8.0f} {w.apex_out:9.0f} {w.window_len:7.0f} "
              f"{3.6 * w.vc_in:6.1f} {3.6 * w.vc_out:7.1f}   {str(w.wraps):5s}  "
              f"{p0:8.1f}                {r['sens'][w.index]:6.2f}                 "
              f"{'YES' if cred else 'no'}")
    for a, bb, n in b["dropped"]:
        print(f"    dropped (< 3 nodes): {a:.0f} -> {bb:.0f} m, {n} nodes")
    n = len(b["wins"])
    print(f"M0 windows {n} in {N_WIN_BAND}            : "
          f"{tag(N_WIN_BAND[0] <= n <= N_WIN_BAND[1], True)}")
    ok1 = True
    for sg, a0, b0, hits in r["containing"]:
        ok1 &= len(hits) == 1
        print(f"    long straight {a0:.0f} -> {b0:.0f} m ({sg.length * r['scale']:.0f} m): "
              f"inside window(s) {hits}")
    print(f"M1 each of the {N_LONG} longest straights inside one window : {tag(ok1, True)}")
    nw = sum(w.wraps for w in b["wins"])
    print(f"M2 wrapping windows {nw} (expect 1)          : {tag(nw == 1, True)}")
    keys = {sc: window_key(bb["wins"]) for sc, bb in r["builds"].items()}
    same = len(set(keys.values())) == 1
    print(f"M3 windows identical at mu x{', x'.join(f'{s:g}' for s in keys)} : {tag(same)}")
    if not same:
        for sc, k in keys.items():
            print(f"    mu x{sc:g}: {k}")
    cred = [w.index for w in b["wins"] if r["sens"][w.index] <= RES_S_KMH]
    named = {}
    for sg, a0, b0, hits in r["containing"][:3]:
        named[f"{a0:.0f}->{b0:.0f}"] = hits[0] if len(hits) == 1 else None
    ok_pc = len(cred) >= P_C_MIN and all(h is not None and h in cred for h in named.values())
    print(f"P-C credible windows {cred} (>= {P_C_MIN}); the 3 longest straights' windows "
          f"{list(named.values())} all credible : {tag(ok_pc, True)}")
    print("    (P-C registered the main / Curva Grande / Serraglio straights; judged here as "
          "the three longest straights -- the names are checked on the map figure)")
    key = r["circ"].key
    if key in LADDER_WINDOW:
        wl = LADDER_WINDOW[key]
        w_nom = {w.index: w for w in b["wins"]}.get(wl)
        m4 = w_nom is not None and all(same_window_in(w_nom, bb["wins"])
                                       for bb in r["builds"].values())
        print(f"M4 ladder window W{wl} identical at every mu scale : {tag(m4)}")
        print("=== v20 predictions (decision 38) ===")
        m3_v19 = (not same) and all(
            k == keys[1.0] for sc, k in keys.items() if sc != 0.9)
        print(f"MP1 M0 7 windows, M1, M2 PASS, M3 fails only at mu x0.9 : "
              f"{tag(n == 7 and ok1 and nw == 1 and m3_v19, True)}")
        print(f"MP2 M4 : {tag(m4, True)}")
        p6 = r["sens"].get(wl, np.inf)
        mp3 = ok_pc and tuple(cred) == V19_CREDIBLE[key] and p6 <= RES_S_KMH
        print(f"MP3 P-C, credible {cred} == {list(V19_CREDIBLE[key])}, W{wl} peak change "
              f"{p6:.2f} km/h : {tag(mp3, True)}")


def make_figures(r):
    import matplotlib.pyplot as plt
    b, L, scale, key = r["b"], r["L"], r["scale"], r["circ"].key
    geo = b["geo"]
    s_geo = geo.s * scale
    cols = plt.cm.tab10.colors
    fig, ax = plt.subplots(figsize=(8, 7.5))
    ax.plot(geo.x, geo.y, color="0.8", lw=6, zorder=0)
    for w in b["wins"]:
        msk = in_arc(s_geo, w.apex_in, w.apex_out, L)
        sens = r["sens"][w.index]
        cred = sens <= RES_S_KMH
        note = "credible" if cred else f"{sens:.1f} km/h"
        ax.plot(np.where(msk, geo.x, np.nan), np.where(msk, geo.y, np.nan),
                "-" if cred else "--", color=cols[w.index % 10], lw=2.5,
                label=f"W{w.index} {w.window_len:.0f} m ({note})")
        j = np.flatnonzero(msk)
        if len(j):
            jm = j[len(j) // 2]
            ax.annotate(f"W{w.index}", (geo.x[jm], geo.y[jm]), fontsize=10, weight="bold",
                        color=cols[w.index % 10], xytext=(6, 6), textcoords="offset points")
    for w in b["wins"]:
        i = int(np.argmin(np.abs(s_geo - w.apex_in)))
        ax.plot(geo.x[i], geo.y[i], "kv", ms=6)
    ax.set_aspect("equal")
    ax.set_xlabel("x [m]")
    ax.set_ylabel("y [m]")
    ax.set_title(f"{r['circ'].name} hazard windows (v = non-flat apex); solid = credible "
                 f"(peak moves <= {RES_S_KMH} km/h over the mu bracket)", fontsize=9)
    ax.legend(fontsize=7, loc="best")
    fig.tight_layout()
    fig.savefig(HERE / f"windows_{key}_validation.png", dpi=130)
    plt.close(fig)

    fig, axs = plt.subplots(len(r["qds"]), 1, figsize=(12, 3.6 * len(r["qds"])),
                            sharex=True, squeeze=False)
    for ax, qd in zip(axs[:, 0], r["qds"]):
        for w in b["wins"]:
            for a_, b_ in ([(w.apex_in, L), (0, w.apex_out)] if w.wraps
                           else [(w.apex_in, w.apex_out)]):
                ax.axvspan(a_, b_, color=cols[w.index % 10], alpha=0.10)
            mid = (w.apex_in + ((w.apex_out - w.apex_in) % L) / 2) % L
            ax.text(mid, 0.03, f"W{w.index}\n{r['sens'][w.index]:.1f}",
                    transform=ax.get_xaxis_transform(), ha="center", fontsize=7)
        for sc, ls in zip(r["scales"], ("-", ":", "--")):
            ax.plot(r["s_u"], r["qss"][(qd, sc)].v * 3.6, ls, lw=1.0, label=f"mu x{sc:g}")
        ax.set_ylabel("QSS speed [km/h]")
        ax.set_title(f"q_d {qd:.4f} kg/m: window peak change over the mu bracket [km/h] "
                     f"at the bottom", fontsize=9)
        ax.legend(fontsize=8)
        ax.grid(alpha=0.3)
    axs[-1, 0].set_xlabel("lap distance s [m]")
    fig.tight_layout()
    fig.savefig(HERE / f"windows_{key}_engineering.png", dpi=130)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--circuit", default="monza")
    a = ap.parse_args()
    r = run(a.circuit)
    report(r)
    make_figures(r)
    print(f"\nfigures: scripts/windows_{r['circ'].key}_{{validation,engineering}}.png")


if __name__ == "__main__":
    main()