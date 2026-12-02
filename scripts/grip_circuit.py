"""Per-circuit grip: q_l^C fitted at fixed mu, and whether mu needs a bracket.

Decision 29e (a).Rule version for the QSS sensitivity: R26 (quali deploy via rulebook.session;
v19 runs used A2 / overtake_inactive, v20 runs use overtake_active, C5.2.8 ii).

Why. The live two-parameter corner fit (aero.fit_corner_grip) is not identified at
Monza: 4 usable corners, mu 0.552 [-4.1, 13.8], q_l^C 16.68 [-16.8, 23.0]
(fit_drag_circuit run 1). Physically impossible together (Suzuka's committed fit:
mu 1.657, q_l^C 3.323; published lateral g ~6-6.5, v17). Few points, and the
fitted groups absorb the OpenF1 curvature error (v17: corner speeds -52 km/h median;
Debug #43).

DERIVATION (aero.py friction circle at a grip-limited apex; Milliken & Milliken,
Race Car Vehicle Dynamics, Ch. 2):
    m v^2 |kappa| = mu (m g cos th + q_l v^2)
With mu FIXED, one parameter:
    z_i = m v_i^2 |kappa_i| - mu m g cos th_i = q_l x_i,   x_i = mu v_i^2
    q_l = sum(z x) / sum(x^2)   (least squares through the origin; Draper & Smith,
    Applied Regression Analysis, Sec. 3.13), se = sqrt(sum(r^2)/(n-1)) / sqrt(sum(x^2))
mu = MU_TRANSFER = 1.657 (Suzuka's committed fit) -- an ASSUMED TRANSFER, biased:
Monza Q ran Pirelli C5 softs, Suzuka C3 (2026 nominations; F1.com), so Monza's mu is
probably higher. Corners: plot_gate1_qss.corner_samples (the samples fit_grip uses).
Signature of a wrong mu: true mu 10 % ABOVE the transfer
-> q_l^C reads ~14 % high and the per-corner residuals grow (~1 kN rms), largest at
the SLOW corners (they carry mu alone). The report prints each corner's residual.

CHECKS / PREDICTIONS (registered before the run)
  G1  every used corner's MEASURED lateral acceleration v^2 |kappa| / g <= G_LAT_MAX
      (6.5 g, published bound cited v17); a violation = geometry over-read there
  G2  fitted capability at the fastest used corner mu (cos th + q_l v^2 / (m g))
      <= G_LAT_MAX
  Q1  0 < q_l^C(Monza) <= Q_L_SUZUKA (3.323: low-drag package carries less downforce)
  C   Suzuka control: the same one-parameter fit at Suzuka's own mu returns q_l^C
      within C_TOL (10 %) of 3.323
SENSITIVITY (the decision rule, registered): three-pass QSS (physics/qss.py, full
legal deploy, energy-unconstrained: a proxy for the T2 collocation) at mu x MU_SCALE
{0.9, 1.0, 1.1}, at both Monza drag-bracket ends; per straight (segment_track, Gate-1
knobs) the QSS peak speed. If max |peak(mu x 1.1 or 0.9) - peak(mu)| > RES_S_KMH (1.2
km/h, ladder_w8 resolution) -> mu is CARRIED AS A BRACKET into the T2 runs; else mu is
held at the transfer and the sensitivity is disclosed.
The Monza drag trap bracket is recomputed at the Monza q_l^C (fit_drag_circuit
fit_run, same formula, no new fit): it was computed at 3.32 "pending 29e".

FIGURES
  grip_circuit_validation.png   z vs x per used corner with the one-parameter line,
                                both circuits; measured lateral g annotated
  grip_circuit_engineering.png  Monza QSS v(s) at mu x 0.9 / 1.0 / 1.1 (q_d both
                                ends), straights shaded, peak change annotated

RUN RECORD (data/grip_circuit.txt). First attempt crashed.
Suzuka (control): 18 corners sampled, 6 grip-limited. q_l^C 3.325 +- 0.311 (committed
3.323: 0.1 %). G1 4.14 g PASS, G2 4.16 g PASS, C PASS.
Monza: 9 sampled, 4 grip-limited (71, 205, 184, 211 km/h). q_l^C 3.895 +- 0.602 kg/m
(C_lA ~ 6.5 m^2). G1 5.06 g PASS, G2 4.59 g PASS, Q1 PREDICTION MISSED (above
Suzuka's 3.323 -- not plausible for a low-drag package). Residuals -6.6 / +4.8 /
-4.5 / -0.4 kN. The Rettifilo minimum (71 km/h, R 36 m) reads 1.11 g, BELOW the
friction term mu g = 1.66 g (z < 0): no positive q_l fits it.
Reading (inferred, not separated): q_l^C here is a LUMPED fitting parameter of the
Monza world, not a downforce measurement. Two effects push it up: the mu transfer
(C5 at Monza vs C3 at Suzuka) and the OpenF1
curvature at chicanes (4 Hz positions; a 92 m gap on this lap).
Drag trap bracket at q_l^C 3.895: [0.3518, 0.4163] kg/m (at 3.32: [0.3587, 0.4232]).
Sensitivity (QSS, full legal deploy, R26): mu x0.9 / x1.1 moves the straight peaks
by up to 6.63 km/h (short straights after Roggia and Lesmo: ~300 / ~294 km/h); the long
straights saturate at ~343-345 km/h in the QSS for any mu (energy-unconstrained; the
energy-limited T2 laps will not saturate there, so the QSS likely UNDERSTATES the
long-straight sensitivity). QSS laps 75.6-78.4 s (measured pole 81.786 s; not
comparable: no energy limit). 6.63 > RES_S_KMH 1.2 -> REGISTERED OUTCOME: mu IS
CARRIED AS A BRACKET (x0.9 / x1.1 around 1.657, q_l^C 3.895) into the Monza T2 runs.
Limitation found AFTER the run (recorded, does not change the outcome): the sweep held
q_l^C at 3.895 while varying mu; the corner data couple them (a data-consistent pair
would refit q_l at each mu), so the sweep is not data-consistent.

The record above is the v19 baseline (A2, NTM 44 kg, m 770 kg); kept as written.

v20 RE-RUN REGISTERED BEFORE the run.
What changes: m 770 -> 772 kg (NTM 46); the QSS and the trap use curve ii
(overtake_active: 350 kW to 337.5 km/h, 0 at 355). Corner data, mu transfer and
checks are unchanged; the known limitation (q_l^C held while mu varies) is not fixed
(that would need its own decision).
Derived expectations (arithmetic, judged at the stated tolerance):
  E1  q_l^C scales with m at fixed mu (z = m v^2 kappa - mu m g cos th = q_l mu v^2):
      Suzuka 3.325 x 772/770 = 3.334, Monza 3.895 x 772/770 = 3.905, each +-0.002.
  E2  the Monza trap bracket moves with q_l by exactly -c_rr (solve_qd): from the v20
      fit_drag_window value at 3.32, [0.3586, 0.6380], to [0.3516, 0.6310] +-0.0005
      at q_l^C 3.905.
Checks / predictions (the v19 set, re-judged):
  G1, G2 PASS (lateral g unchanged to 0.01 g: data unchanged, capability scales
      with q_l / m, which is fixed).
  C  PASS (Suzuka 3.334 vs 3.323, 0.3 %).
  Q1 PREDICTION MISSED again (Monza 3.905 > 3.323: same data, same lumped reading).
  S  mu stays CARRIED AS A BRACKET: max |peak change| in [4, 10] km/h (> RES_S_KMH).
     Basis: v19 6.63 km/h came from the short straights after Roggia and Lesmo, set by
     corner-exit grip; curve ii adds deploy above 290 km/h on those straights but does
     not change the grip-limited exits.
Outcome for world/circuits.py (applied in a separate commit, after this record):
  Monza grip_fixed (1.657, q_l^C from this run), mu_scale_bracket (0.9, 1.1) if S
  holds, q_d_bracket = the E2 bracket as measured.

v20 RUN RECORD. Every item as registered.
  Suzuka: 18 corners, 6 grip-limited. q_l^C 3.334 +- 0.312 (E1 3.334: PASS).
    G1 4.14 g PASS, G2 4.16 g PASS, C PASS (0.3 %).
  Monza: 9 corners, 4 grip-limited (same as v19; Rettifilo still z < 0). q_l^C 3.905 +-
    0.604 (E1 3.905: PASS). G1 5.06 g PASS, G2 4.59 g PASS, Q1 PREDICTION MISSED
    (as predicted). Trap bracket at 3.905: [0.3516, 0.6311] (E2 [0.3516, 0.6310]
    +-0.0005: PASS).
  S: max |peak change| 7.03 km/h (q_lo, mu x1.1; short straights after Roggia /
    Lesmo), in the predicted [4, 10] -> mu CARRIED AS A BRACKET (x0.9 / x1.1).
  Observed (figures, not a check): with curve ii the QSS long straights settle at
    353.2-353.5 km/h at q_lo and 342.1-342.3 km/h at q_hi (the measured trap was
    342.0: q_hi is full curve-ii deploy at that speed by construction). At q_lo the
    QSS car sits on the steep C5.2.8 ii segment (337.5 -> 355 km/h, 7100 - 20 v) along
    the long straights -- the region where the v19 R26 energy-free Monza laps failed
    to converge (decision 31b); expect the same in the v20 fast-world solves.
  OUTCOME for world/circuits.py: Monza grip_fixed (1.657, 3.905), mu_scale_bracket
    (0.9, 1.1), q_d_bracket (0.3516, 0.6311).

Run (repo root):
  .venv\\Scripts\\python scripts\\grip_circuit.py > data\\grip_circuit.txt 2>&1
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fit_drag_circuit import build_pass, fit_run                    # noqa: E402
from ladder_w8 import RES_S_KMH                                     # noqa: E402
from plot_gate1_qss import (DS_MESH, MIN_STRAIGHT, R_CORNER, RULE_VERSION,  # noqa: E402
                            build_gears, build_world, corner_samples,
                            held_value_mask, make_closures, resample)

from stresstest.physics import qss                                  # noqa: E402
from stresstest.physics.grip import G_STD                           # noqa: E402
from stresstest.physics.mass import min_mass                        # noqa: E402
from stresstest.rulebook.loader import load_rulebook                # noqa: E402
from stresstest.world.align import align_car_data                   # noqa: E402
from stresstest.world.circuits import get_circuit                   # noqa: E402
from stresstest.world.openf1 import load_car_data, load_fastest_lap_xy  # noqa: E402
from stresstest.world.segment import segment_track                  # noqa: E402

HERE = Path(__file__).resolve().parent
MU_TRANSFER = 1.657            # FITTED at Suzuka (committed); ASSUMED transfer to Monza
Q_L_SUZUKA = 3.323             # FITTED at Suzuka (committed)
G_LAT_MAX = 6.5                # published bound (cited v17: Wikipedia "Formula One car")
C_TOL = 0.10
MU_SCALE = (0.9, 1.0, 1.1)


# ----------------------------------------------------------------- kernel -------
def fit_ql_fixed_mu(samples, m, mu, g=G_STD):
    """One-parameter q_l^C at fixed mu over the non-flat samples (derivation)."""
    use = [c for c in samples if not c.flat]
    if len(use) < 2:
        raise ValueError(f"need >= 2 grip-limited corners, got {len(use)}")
    v = np.array([c.v for c in use])
    kap = np.abs(np.array([c.kappa for c in use]))
    th = np.array([c.theta for c in use])
    z = m * v ** 2 * kap - mu * m * g * np.cos(th)
    x = mu * v ** 2
    q = float(np.sum(z * x) / np.sum(x * x))
    r = z - q * x
    se = float(np.sqrt(np.sum(r * r) / (len(use) - 1)) / np.sqrt(np.sum(x * x)))
    return dict(q_l=q, se=se, use=use, v=v, kap=kap, th=th, z=z, x=x, r=r,
                a_lat_g=v ** 2 * kap / g)


def capability_g(mu, q_l, v, th, m, g=G_STD):
    """Lateral capability [g] of the fitted model at speed v."""
    return mu * (np.cos(th) + q_l * v ** 2 / (m * g))


def straight_peaks(s_u, v_u, straights, scale, L):
    """QSS peak speed [km/h] on each straight (segment spans scaled to raw s)."""
    out = []
    for sg in straights:
        s0, s1 = sg.s0 * scale, sg.s1 * scale
        msk = ((s_u >= s0) | (s_u <= s1)) if sg.wraps else ((s_u >= s0) & (s_u <= s1))
        out.append(float(np.max(v_u[msk])) * 3.6 if msk.any() else np.nan)
    return np.array(out)


# ----------------------------------------------------------------- driver -------
def load(key):
    c = get_circuit(key)
    trace = load_fastest_lap_xy(c.year, c.country, c.session, circuit=c.openf1_short)
    car = load_car_data(c.year, c.country, c.session, circuit=c.openf1_short)
    world = build_world(trace)
    aligned = align_car_data(trace, car)
    return c, trace, car, world, aligned


def run():
    m = min_mass("qualifying")
    out = {}
    for key in ("suzuka", "monza"):
        c, trace, car, world, aligned = load(key)
        samples = corner_samples(world, aligned)
        fit = fit_ql_fixed_mu(samples, m, MU_TRANSFER)
        out[key] = dict(circ=c, samples=samples, fit=fit, trace=trace, car=car,
                        world=world, aligned=aligned)

    # Monza: drag trap bracket at the Monza q_l (same formula as fit_drag_circuit)
    d = out["monza"]
    q_l_m = d["fit"]["q_l"]
    p = build_pass("monza", "line")
    run_, k = p["run"], p["k_pk"]
    fr = fit_run(p["s_x"][run_], p["v"][run_], k, p["f_full"], p["f_k"], p["th_of"],
                 p["m"], q_l_m)
    d["bracket"] = (fr["q_lo"], fr["q_hi"])

    # Monza: QSS sensitivity of straight peaks to mu
    world, aligned = d["world"], d["aligned"]
    rb = load_rulebook(RULE_VERSION)
    sched, _ = build_gears(d["car"], d["trace"])
    drive_force_at, deploy_dc_at = make_closures(rb, sched)
    bad = held_value_mask(aligned.speed)
    s_u, kappa_u, theta_u, _, _ = resample(world, aligned, bad, DS_MESH)
    L = world["lap_length"]
    geo = world["geo"]
    straights = [sg for sg in segment_track(geo.s, geo.kappa, r_corner=R_CORNER,
                                            min_straight=MIN_STRAIGHT)
                 if sg.kind == "straight"]
    qss_runs = {}
    for qd in d["bracket"]:
        for sc in MU_SCALE:
            res = qss.solve_qss(s_u, kappa_u, theta_u, m, MU_TRANSFER * sc, q_l_m, qd,
                                drive_force_at, deploy_dc_at, lap_length=L)
            qss_runs[(qd, sc)] = dict(v=res.v, lap=res.lap_time_s, conv=res.converged,
                                      peaks=straight_peaks(s_u, res.v, straights,
                                                           world["scale"], L))
    d.update(s_u=s_u, straights=straights, qss=qss_runs, m=m)
    return out


def tag(ok, pred=True):
    return "PASS" if ok else ("PREDICTION MISSED" if pred else "FAIL")


def report(out):
    print(f"=== per-circuit grip, mu fixed at {MU_TRANSFER} (decision 29e) "
          f"[QSS: {RULE_VERSION}] ===")
    for key, d in out.items():
        f, c = d["fit"], d["circ"]
        m = d.get("m", min_mass("qualifying"))
        print(f"\n--- {c.name} --- corners: {len(d['samples'])} sampled, "
              f"{len(f['use'])} grip-limited")
        print("   s[m]   v[km/h]  R[m]   lat[g]  residual[N]  status")
        res_of = {id(cc): rr for cc, rr in zip(f["use"], f["r"])}
        for smp in d["samples"]:
            rr = res_of.get(id(smp))
            print(f"  {smp.s:6.0f}  {smp.v*3.6:7.1f}  {1/max(abs(smp.kappa),1e-9):6.0f}  "
                  f"{smp.v**2*abs(smp.kappa)/G_STD:5.2f}   "
                  f"{rr:+10.0f}   " if rr is not None else
                  f"  {smp.s:6.0f}  {smp.v*3.6:7.1f}  {1/max(abs(smp.kappa),1e-9):6.0f}  "
                  f"{smp.v**2*abs(smp.kappa)/G_STD:5.2f}   {'':>10s}   ", end="")
            print("used" if not smp.flat else "excluded: " + smp.reason)
        print(f">>> q_l^C (mu {MU_TRANSFER}) = {f['q_l']:.3f} +- {f['se']:.3f} kg/m "
              f"(C_lA ~ {2*f['q_l']/1.2:.2f} m^2 at rho 1.2)")
        g_meas = float(np.max(f["a_lat_g"]))
        i_f = int(np.argmax(f["v"]))
        g_cap = float(capability_g(MU_TRANSFER, f["q_l"], f["v"][i_f], f["th"][i_f], m))
        print(f"G1 max measured lateral {g_meas:.2f} g <= {G_LAT_MAX}            : "
              f"{tag(g_meas <= G_LAT_MAX, False)}")
        print(f"G2 capability at fastest corner ({f['v'][i_f]*3.6:.0f} km/h) {g_cap:.2f} g "
              f"<= {G_LAT_MAX} : {tag(g_cap <= G_LAT_MAX, False)}")
        if key == "suzuka":
            dev = abs(f["q_l"] / Q_L_SUZUKA - 1.0)
            print(f"C  Suzuka control q_l^C {f['q_l']:.3f} vs {Q_L_SUZUKA} ({dev:.1%}) "
                  f"<= {C_TOL:.0%} : {tag(dev <= C_TOL)}")
        else:
            ok = 0.0 < f["q_l"] <= Q_L_SUZUKA
            print(f"Q1 0 < q_l^C {f['q_l']:.3f} <= {Q_L_SUZUKA}                 : {tag(ok)}")
            lo, hi = d["bracket"]
            print(f"drag trap bracket at q_l^C {f['q_l']:.3f}: q_lo {lo:.4f}, q_hi {hi:.4f} "
                  f"kg/m (v20 fit_drag_window at 3.32: 0.3586 / 0.6380; E2 expects "
                  f"0.3516 / 0.6310 at 3.905)")
            print(f"QSS sensitivity (full legal deploy, {RULE_VERSION}): peak speed per "
                  f"straight [km/h]")
            worst = 0.0
            for qd in d["bracket"]:
                base = d["qss"][(qd, 1.0)]
                print(f"  q_d {qd:.4f}: lap {base['lap']:.3f} s at mu x1.0 "
                      f"(converged {base['conv']})")
                for sc in MU_SCALE:
                    r = d["qss"][(qd, sc)]
                    dp = r["peaks"] - base["peaks"]
                    worst = max(worst, float(np.nanmax(np.abs(dp))))
                    print(f"    mu x{sc:.1f}: lap {r['lap']:.3f} s; peaks "
                          + " ".join(f"{p_:.1f}" for p_ in r["peaks"])
                          + f"; max |change| {np.nanmax(np.abs(dp)):.2f}")
            carry = worst > RES_S_KMH
            print(f"S  max |peak change| over straights, q_d ends, mu +-10 %: {worst:.2f} "
                  f"km/h vs RES_S_KMH {RES_S_KMH} -> "
                  f"{'CARRY mu AS A BRACKET' if carry else 'hold mu at the transfer'}")


def make_figures(out):
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.6))
    for ax, key in zip(axs, ("suzuka", "monza")):
        f = out[key]["fit"]
        ax.plot(f["x"] / 1e3, f["z"] / 1e3, "o", ms=6, label="used corners")
        xx = np.linspace(0, f["x"].max() * 1.1, 50)
        ax.plot(xx / 1e3, f["q_l"] * xx / 1e3, "-",
                label=f"q_l^C = {f['q_l']:.2f} kg/m (mu {MU_TRANSFER})")
        for xi, zi, gi in zip(f["x"], f["z"], f["a_lat_g"]):
            ax.annotate(f"{gi:.1f} g", (xi / 1e3, zi / 1e3), xytext=(4, 4),
                        textcoords="offset points", fontsize=8)
        ax.set_xlabel("x = mu v^2  [kN per (kg/m)]")
        ax.set_ylabel("z = m v^2 |kappa| - mu m g cos th  [kN]")
        ax.set_title(f"{out[key]['circ'].name}: one-parameter downforce fit")
        ax.legend(fontsize=8)
        ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(HERE / "grip_circuit_validation.png", dpi=130)
    plt.close(fig)

    d = out["monza"]
    fig, axs = plt.subplots(2, 1, figsize=(12, 7), sharex=True)
    for ax, qd in zip(axs, d["bracket"]):
        for sg in d["straights"]:
            s0, s1 = sg.s0 * d["world"]["scale"], sg.s1 * d["world"]["scale"]
            spans = [(s0, d["s_u"][-1]), (0, s1)] if sg.wraps else [(s0, s1)]
            for a, b in spans:
                ax.axvspan(a, b, color="0.9")
        for sc, ls in zip(MU_SCALE, (":", "-", "--")):
            r = d["qss"][(qd, sc)]
            ax.plot(d["s_u"], r["v"] * 3.6, ls, lw=1.1,
                    label=f"mu x{sc:.1f} (lap {r['lap']:.2f} s)")
        ax.set_ylabel("QSS speed [km/h]")
        ax.set_title(f"Monza QSS, q_d {qd:.3f} kg/m, q_l^C {d['fit']['q_l']:.2f}: "
                     f"straights shaded", fontsize=9)
        ax.legend(fontsize=8)
        ax.grid(alpha=0.3)
    axs[-1].set_xlabel("lap distance s [m]")
    fig.suptitle(f"Does Monza's straight speed depend on mu? [{RULE_VERSION}, full deploy]")
    fig.tight_layout()
    fig.savefig(HERE / "grip_circuit_engineering.png", dpi=130)
    plt.close(fig)


def main():
    out = run()
    report(out)
    make_figures(out)
    print("\nfigures: scripts/grip_circuit_{validation,engineering}.png")


if __name__ == "__main__":
    main()