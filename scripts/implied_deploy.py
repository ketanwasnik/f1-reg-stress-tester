"""Implied MGU-K deploy along the fastest pass: does the car deploy the legal maximum?

Decision 29f (a): a diagnostic, NO fit. Runs on the user's device (cached OpenF1).
Rule version of the legal limit: R26 (quali deploy via rulebook.session ->
overtake_inactive, A2). Pass built by fit_drag_circuit.build_pass (decision 29d: one
continuous pass in time, starting before the control line).

Why. Drag-fit run 2 (fit_drag_circuit.py, 24 Nov 2026): on Monza's pass the measured
acceleration is far below a full-deploy car's BEFORE the line and roughly parallel to
it after; the residual V has its vertex near the line. Inferred: the car holds its
deploy back on the preparation lap and releases it at the line (recharge is counted
line to line). This script measures that instead of assuming it (Rule 4).

DERIVATION
Arc-length EOM (physics/eom.py), gamma = 0:
    m v dv/ds = (m/2) d(v^2)/ds = F_ICE(v) + F_K(v) - F_res(v; q_d, q_l, theta)
so the deploy force the measured motion requires is
    F_K,implied = (m/2) d(v^2)/ds + F_res - F_ICE,   F_ICE = F_full - F_K,max
(F_full, F_K,max: make_closures under R26; drive_force is linear in P_K). Both F_K
terms carry eta_dt * 0.97 / v, so
    r = F_K,implied / F_K,max(v) = P_K,implied / P_legal(v)      (eta cancels)
Binned, never differentiated pointwise: BIN_N consecutive pass samples, OLS slope b of
v^2 on s, F_net = (m/2) b at v_bar = sqrt(mean v^2); se(r) = (m/2) se(b) / F_K,max.
BIN_N = 5 (~120 m at 300 km/h): integer-km/h quantisation gives sigma(v^2) ~ 2 v *
0.08 m/s ~ 13 m^2/s^2 -> se(F) ~ 70 N ~ 2 % of F_K,max (real scatter is larger; the
reported se uses the data's own residuals). Bins with P_legal < P_MIN_KW (the R26
taper near 345 km/h) are not judged (r ill-conditioned).
q_d is not known (that is the question): r is computed at both ends of the trap
bracket (q_lo: P_K = 0 at the peak; q_hi: legal deploy at the peak; fit_drag_circuit
fit_run), q_l^C = QL_DRAG (3.32 kg/m, decision 29d basis).

Bins are ANCHORED AT THE LINE: BEFORE bins built backward from the last sample before
the lap start t0, AFTER bins forward from the first sample at/after t0 up to the
on-power peak. No bin straddles the line.

HYPOTHESES (registered before the real run, Rule 25)
  H1 step at the line: dr = r(first AFTER bin) - r(last BEFORE bin) exceeds
     2 se(dr) + |dr(q_hi) - dr(q_lo)| at BOTH bracket ends. At the line the speed is
     continuous, so F_res and F_ICE are (nearly) equal either side and a step in
     F_net IS a step in deploy, nearly independent of q_d; the threshold is the
     measured noise plus the residual q_d sensitivity (adjacent bins differ in speed).
  H2 help: median r(AFTER) > 1.2 at q_lo (the end giving the LEAST implied deploy):
     the car accelerates harder than full legal deploy allows (tow, or ICE power above
     the model's).
OUTCOME RULE for Monza (decision 29f stop rule, registered): H2 PASS -> (c) carry the
trap bracket. Else H1 PASS -> (b) ONE refit, line -> peak only; if it fails any of
C0-C3 -> (c). Else -> (c).
IDENTIFIABILITY LIMIT: a tow that starts exactly at the line steps F_net like a deploy
release; H1 cannot tell them apart (recorded, not resolvable from OpenF1).

DESIGN RECORD (sandbox, 24 Nov 2026, BEFORE the real run). The first design judged the
ABSOLUTE r per bin (H1: median BEFORE < 0.5 and AFTER in [0.8, 1.2] at each q end; S1
Suzuka AFTER in [0.8, 1.2]). On synthetic passes it failed: r depends on q_d through
q v^2 / F_K,max and the trap bracket is wide (synthetic Monza 0.46-0.67), so r at the
two ends differed by ~0.85 (AFTER 0.36 / 1.21 with true 1.0): H1 MISSED on data built
to satisfy it, and a tow case passed H1 at q_hi. Straddling bins left the synthetic
Suzuka with no AFTER bin. Replaced by the line-anchored, q-differenced H1 above; S1
dropped (same bracket-width problem).
Redesigned H1 on synthetic passes (car still accelerating through the line, as the
real Monza pass): no hold -> dr -0.14 / +0.03 vs threshold 0.33, H1 not triggered;
deploy held at 30 % until the line (true step 0.70) -> dr +0.57 / +0.69 vs 0.25, H1
PASS; a tow starting at the line -> dr +0.99 / +1.07, H1 PASS (the identifiability
limit above). H2 stayed below 1.2 in all three.

FIGURES (Rule 14; scripts/, never committed)
  implied_deploy_validation.png   r per line-anchored bin along the pass (+-1 se), both
                                  q ends; the line and the peak marked
  implied_deploy_engineering.png  implied P_K [kW] vs speed over the R26 legal limit,
                                  before / after the line

Run (repo root):
  .venv\\Scripts\\python scripts\\implied_deploy.py > data\\implied_deploy.txt 2>&1
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fit_drag_circuit import CIRCUITS, QL_DRAG, build_pass, fit_run  # noqa: E402
from plot_gate1_qss import RULE_VERSION                              # noqa: E402

from stresstest.physics.eom import resistive_force                   # noqa: E402

HERE = Path(__file__).resolve().parent
BIN_N = 5
P_MIN_KW = 50.0
H2_AFTER_MIN = 1.2
MIN_BINS = 2


# ----------------------------------------------------------------- kernel -------
def bin_slopes(s, v, n):
    """Consecutive bins of n samples: (s_mid, v_bar, b, se_b, index range) with b the
    OLS slope of v^2 on s. The last partial bin is dropped."""
    out = []
    for a in range(0, len(s) - n + 1, n):
        ss, vv = np.asarray(s[a:a + n], float), np.asarray(v[a:a + n], float) ** 2
        X = np.c_[np.ones(n), ss - ss.mean()]
        c, *_ = np.linalg.lstsq(X, vv, rcond=None)
        r = vv - X @ c
        sxx = float(np.sum((ss - ss.mean()) ** 2))
        se = float(np.sqrt(r @ r / (n - 2) / sxx)) if n > 2 and sxx > 0 else np.nan
        out.append((float(ss.mean()), float(np.sqrt(np.mean(vv))), float(c[1]), se,
                    (a, a + n)))
    return out


def implied_ratio(b, se_b, v_bar, theta, m, q_d, q_l, f_full, f_k):
    """(r, se_r, F_K,max) of the derivation at one bin."""
    fkmax = f_k(v_bar)
    f_net = 0.5 * m * b
    f_res = float(resistive_force(m, v_bar, theta, q_d, q_l))
    f_ice = f_full(v_bar) - fkmax
    if fkmax <= 0.0:
        return np.nan, np.nan, fkmax
    return (f_net + f_res - f_ice) / fkmax, 0.5 * m * se_b / fkmax, fkmax


def line_bins(t, t0, k_pk, n):
    """Bins of n samples anchored at the control line (indices into the run, time
    order): BEFORE bins built backward from the last sample before t0, AFTER bins
    forward from the first sample at/after t0 up to the peak k_pk. No bin straddles
    the line. Returns (before list oldest-first, after list), each item (a, b)."""
    t = np.asarray(t, float)
    i_line = int(np.searchsorted(t, t0))            # first sample at/after t0
    before, after = [], []
    b_end = i_line
    while b_end - n >= 0:
        before.append((b_end - n, b_end))
        b_end -= n
    a0 = i_line
    while a0 + n - 1 <= k_pk:
        after.append((a0, a0 + n))
        a0 += n
    return before[::-1], after


# ----------------------------------------------------------------- driver -------
def diagnose(key):
    p = build_pass(key, "pass")               # the whole pass: bins before the line
    run, k_pk, m = p["run"], p["k_pk"], p["m"]
    s, v, t = p["s_x"][run], p["v"][run], p["t"][run]
    fr = fit_run(s, v, k_pk, p["f_full"], p["f_k"], p["th_of"], m, QL_DRAG)
    qs = {"q_lo": fr["q_lo"], "q_hi": fr["q_hi"]}
    before, after = line_bins(t, p["t0"], k_pk, BIN_N)
    rows = []
    for kind, bins in (("before", before), ("after", after)):
        for a, bb in bins:
            (s_mid, v_bar, b, se_b, _), = bin_slopes(s[a:bb], v[a:bb], bb - a)
            th = float(p["th_of"](s_mid))
            p_leg = float(p["deploy_dc_at"](v_bar, 0))
            row = dict(s_mid=s_mid - s[0], s_lap=float(p["s_lap"](s_mid)), v=v_bar,
                       kind=kind, p_leg=p_leg, t_rel=float(np.mean(t[a:bb]) - p["t0"]))
            for name, q in qs.items():
                r, se, _ = implied_ratio(b, se_b, v_bar, th, m, q, QL_DRAG,
                                         p["f_full"], p["f_k"])
                row[name] = (r, se)
            rows.append(row)
    s_line = float(np.interp(p["t0"], t, s)) - s[0] if t[0] < p["t0"] else 0.0
    return dict(circ=p["circ"], qs=qs, rows=rows, s_line=s_line,
                s_peak=float(s[k_pk] - s[0]), v_peak=float(v[k_pk]))


def med(rows, kind, qname):
    r = [x[qname][0] for x in rows if x["kind"] == kind and x["p_leg"] >= P_MIN_KW
         and np.isfinite(x[qname][0])]
    return (float(np.median(r)) if len(r) >= MIN_BINS else np.nan), len(r)


def verdict(ok, pred=True):
    if ok is None:
        return "n/a (< 2 judged bins)"
    return "PASS" if ok else ("PREDICTION MISSED" if pred else "FAIL")


def report(res):
    print(f"=== implied MGU-K deploy along the fastest pass (decision 29f) [{RULE_VERSION} "
          f"legal limit; q_l^C {QL_DRAG:g}] ===")
    outcome = None
    for key, d in res.items():
        c = d["circ"]
        print(f"\n--- {c.name} --- trap bracket q_lo {d['qs']['q_lo']:.4f}, q_hi "
              f"{d['qs']['q_hi']:.4f}; line at {d['s_line']:.0f} m, peak at "
              f"{d['s_peak']:.0f} m ({d['v_peak']*3.6:.0f} km/h) along the pass")
        print("  bin  s[m]  lap s  t-t0[s]  v[km/h]  P_legal[kW]  kind      "
              "r(q_lo) +- se     r(q_hi) +- se")
        for i, x in enumerate(d["rows"]):
            rl, sl = x["q_lo"]
            rh, sh = x["q_hi"]
            print(f"  {i:3d} {x['s_mid']:5.0f} {x['s_lap']:6.0f} {x['t_rel']:+7.2f} "
                  f"{x['v']*3.6:8.1f} {x['p_leg']:11.0f}  {x['kind']:8s} "
                  f"{rl:6.2f} +- {sl:4.2f}    {rh:6.2f} +- {sh:4.2f}")
        res_h = {}
        for qn in ("q_lo", "q_hi"):
            mb, nb = med(d["rows"], "before", qn)
            ma, na = med(d["rows"], "after", qn)
            res_h[qn] = (mb, nb, ma, na)
            print(f"  at {qn}: median r BEFORE {mb:.2f} ({nb} bins), AFTER {ma:.2f} "
                  f"({na} bins)")
        bef = [x for x in d["rows"] if x["kind"] == "before"]
        aft = [x for x in d["rows"] if x["kind"] == "after"]
        h1 = None
        if bef and aft and bef[-1]["p_leg"] >= P_MIN_KW and aft[0]["p_leg"] >= P_MIN_KW:
            dr = {qn: aft[0][qn][0] - bef[-1][qn][0] for qn in ("q_lo", "q_hi")}
            se = {qn: float(np.hypot(aft[0][qn][1], bef[-1][qn][1])) for qn in dr}
            qshift = abs(dr["q_hi"] - dr["q_lo"])
            ok = {qn: dr[qn] > 2 * se[qn] + qshift for qn in dr}
            h1 = all(ok.values())
            for qn in dr:
                print(f"  step at the line, {qn}: dr {dr[qn]:+.2f} (last BEFORE bin "
                      f"{bef[-1]['v']*3.6:.0f} km/h -> first AFTER bin {aft[0]['v']*3.6:.0f} "
                      f"km/h); threshold 2se {2*se[qn]:.2f} + q-shift {qshift:.2f}")
        print(f"H1 step at the line (deploy released at the line), both q ends : "
              f"{verdict(h1)}")
        ma_lo = res_h["q_lo"][2]
        h2 = None if np.isnan(ma_lo) else bool(ma_lo > H2_AFTER_MIN)
        print(f"H2 help: median AFTER at q_lo {ma_lo:.2f} > {H2_AFTER_MIN} : {verdict(h2)}")
        if key == "monza":
            if h2:
                outcome = "(c) carry the trap bracket (H2: help beyond full legal deploy)"
            elif h1:
                outcome = "(b) ONE refit, line -> peak only (H1: step at the line)"
            else:
                outcome = "(c) carry the trap bracket (neither H1 nor H2)"
    if outcome:
        print(f"\nMonza outcome by the registered rule: {outcome}")


def make_figures(res):
    import matplotlib.pyplot as plt
    keys = list(res)
    fig, axs = plt.subplots(1, len(keys), figsize=(6.0 * len(keys), 4.6), squeeze=False)
    for ax, key in zip(axs[0], keys):
        d = res[key]
        ax.axhline(1.0, color="0.4", lw=1)
        for qn, mk, col in (("q_lo", "o", "tab:blue"), ("q_hi", "s", "tab:orange")):
            xs = [x["s_mid"] for x in d["rows"] if x["p_leg"] >= P_MIN_KW]
            rs = [x[qn][0] for x in d["rows"] if x["p_leg"] >= P_MIN_KW]
            es = [x[qn][1] for x in d["rows"] if x["p_leg"] >= P_MIN_KW]
            ax.errorbar(xs, rs, yerr=es, fmt=mk, color=col, ms=5, capsize=2,
                        label=f"r at {qn} {d['qs'][qn]:.3f}")
        if d["s_line"] > 0:
            ax.axvline(d["s_line"], color="k", lw=1.2, label="control line")
        ax.axvline(d["s_peak"], color="0.6", ls="--", lw=1, label="on-power peak")
        ax.set_xlabel("distance along the pass [m]")
        ax.set_ylabel("implied deploy / legal limit  r  [-]")
        ax.set_title(f"{d['circ'].name}: implied deploy ratio per {BIN_N}-sample bin")
        ax.legend(fontsize=7)
        ax.grid(alpha=0.3)
    fig.suptitle(f"Does the car deploy the legal maximum? [{RULE_VERSION}]")
    fig.tight_layout()
    fig.savefig(HERE / "implied_deploy_validation.png", dpi=130)
    plt.close(fig)

    fig, axs = plt.subplots(1, len(keys), figsize=(6.0 * len(keys), 4.6), squeeze=False)
    for ax, key in zip(axs[0], keys):
        d = res[key]
        rows = sorted(d["rows"], key=lambda x: x["v"])
        ax.plot([x["v"] * 3.6 for x in rows], [x["p_leg"] for x in rows], "k-", lw=1.5,
                label=f"legal limit ({RULE_VERSION} quali)")
        for kind, col in (("before", "tab:red"), ("after", "tab:green")):
            sel = [x for x in d["rows"] if x["kind"] == kind]
            if not sel:
                continue
            for qn, mk in (("q_lo", "o"), ("q_hi", "s")):
                ax.plot([x["v"] * 3.6 for x in sel], [x[qn][0] * x["p_leg"] for x in sel],
                        mk, color=col, ms=5, mfc="none" if qn == "q_lo" else col,
                        label=f"{kind}, {qn}")
        ax.axhline(0, color="0.5", lw=0.8)
        ax.set_xlabel("speed [km/h]")
        ax.set_ylabel("implied MGU-K DC power [kW]")
        ax.set_title(f"{d['circ'].name}: implied deploy vs legal limit")
        ax.legend(fontsize=7, ncol=2)
        ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(HERE / "implied_deploy_engineering.png", dpi=130)
    plt.close(fig)


def main():
    res = {k: diagnose(k) for k in CIRCUITS}
    report(res)
    make_figures(res)
    print("\nfigures: scripts/implied_deploy_{validation,engineering}.png")


if __name__ == "__main__":
    main()