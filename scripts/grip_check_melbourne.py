"""Melbourne grip: check-only run of the transferred Suzuka car on Melbourne's corners.

Decision 77 (b). Melbourne carries the Suzuka car whole: the drag bracket [0.4798,
0.9347] (decision 76 (a)) and the grip pair (mu, q_l^C) it was computed at, both an
ASSUMED TRANSFER. Grip is NOT fitted here. This run tests the transfer against the
measured Melbourne corners; a failure is a new decision, never a silent refit.

DERIVATION (aero.py friction circle at a grip-limited apex; Milliken & Milliken,
Race Car Vehicle Dynamics, Ch. 2; as grip_circuit.py):
    m v^2 |kappa| = mu (m g cos th + q_l v^2)
Residual of the Suzuka car (mu_S, q_l,S) at a measured Melbourne apex i [N]:
    r_i = m v_i^2 |kappa_i| - mu_S (m g cos th_i + q_l,S v_i^2)
Apex speed the Suzuka car could hold there (r = 0), where m |kappa| > mu_S q_l,S:
    v_pred,i = sqrt(mu_S m g cos th_i / (m |kappa_i| - mu_S q_l,S))
The one-parameter q_l^C at fixed mu_S (grip_circuit.fit_ql_fixed_mu, least squares
through the origin; Draper & Smith, Applied Regression Analysis, Sec. 3.13) is used
only as a TEST STATISTIC for the transfer, never as a world input.
mu_S and q_l,S are read from Suzuka's live two-parameter fit in this run
(plot_gate1_qss.fit_grip, the fit every Suzuka world uses), printed at full precision
for the registry: the transferred values are exactly the Suzuka car's.

CHECKS / PREDICTIONS (registered before the run)
  K1  Melbourne has >= 3 grip-limited corners (else the check says little)
  G1  every used Melbourne corner's measured lateral acceleration v^2|kappa|/g <=
      G_LAT_MAX (6.5 g, grip_circuit.py's published bound): a violation = geometry
      over-read there
  G2  the Suzuka car's capability at the fastest used corner <= G_LAT_MAX
  T1  the one-parameter q_l^C at mu_S on Melbourne's corners lies within T1_K
      standard errors of q_l,S
  T2  rms residual of the Suzuka car on Melbourne's corners <= T2_RATIO x its rms
      residual on Suzuka's own corners (same model, same sample rules: the control)
OUTCOME RULE: T1 and T2 PASS -> the transfer stands (registry: grip_fixed = (mu_S,
q_l,S), no mu bracket, worlds differ in q_d only, as at Suzuka). Either FAILS -> a new
decision. G1 / G2 FAIL flags the geometry, not the car.
No a-priori is registered for T1 / T2 themselves: Monza's one-parameter q_l^C read
17 % above Suzuka's (a lumped value absorbing the OpenF1 curvature error at chicanes),
so either outcome is plausible.

RUN RECORD, run 1 
  Suzuka car: mu_S 1.6574898795376316, q_l,S 3.332071119105189 (m 772 kg).
  Melbourne: 13 corners sampled, 4 grip-limited:
    s 1087 m  103 km/h measured, Suzuka car 66.0, 4.63 g, residual +18.01 kN
    s 1211 m  162 km/h measured, Suzuka car 131.4, 4.00 g, +6.53 kN
    s 4112 m  119 km/h measured, Suzuka car 143.0, 1.95 g, -3.85 kN
    s 4623 m   94 km/h measured, Suzuka car 124.3, 1.44 g, -5.38 kN
  K1 4 >= 3 PASS; G1 4.63 g PASS; G2 3.13 g PASS; T1 5.218 +- 2.562 vs 3.332 PASS (a
  50 % standard error: uninformative); T2 10.13 kN vs 2.63 kN control (> 2x): FAIL.
  OUTCOME as registered: the transfer fails -> new decision.
  Reading (not separated): residuals of both signs at 4 corners. At 1087 m the
  measured 103 km/h at 4.63 g implies an apex radius near 18 m, too tight for that
  speed: an OpenF1 curvature over-read, as at Monza's Rettifilo. At 4112 / 4623 m the
  car was 24-30 km/h slower than the Suzuka car's grip limit (apexes not purely
  grip-limited, or curvature under-read). Four points cannot separate the car from
  the geometry. No corner was dropped after the run (without 1087 m the rms is still
  ~5.3 kN, at the 2x line: choosing would be tuning).
  DECISION 78 (a): keep the Suzuka-car transfer, T2 recorded as FAILED, mu carried as
  x0.9 / x1.1 (as Monza); every Melbourne result labelled "grip not validated at
  Melbourne". The x0.9 / x1.1 bracket covers about +-10 % in mu, not the ~+-25 % in
  v^2 that the apex misses would imply (disclosed).

FIGURES (data/, gitignored)
  data/grip_check/grip_check_validation.png   z vs x per corner, Melbourne and Suzuka,
                                              with the Suzuka-car line (slope q_l,S)
  data/grip_check/grip_check_engineering.png  measured vs Suzuka-car apex speed per
                                              Melbourne corner

Run (repo root; uses the local OpenF1 cache):
  .venv\\Scripts\\python scripts\\grip_check_melbourne.py > data\\grip_check_melbourne.txt 2>&1
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))

OUT = ROOT / "data" / "grip_check"
G_LAT_MAX = 6.5
T1_K = 2.0
T2_RATIO = 2.0
K1_MIN = 3
MS_TO_KMH = 3.6


def ok(flag):
    return "PASS" if flag else "FAIL"


# ------------------------------------------------------------------ pure ----
def residuals(v, kap, th, m, mu, q_l, g):
    """r_i = m v^2 |kappa| - mu (m g cos th + q_l v^2) [N] (pure)."""
    v, kap, th = (np.asarray(a, float) for a in (v, kap, th))
    return m * v ** 2 * np.abs(kap) - mu * (m * g * np.cos(th) + q_l * v ** 2)


def apex_speed(kap, th, m, mu, q_l, g):
    """Grip-limited apex speed of (mu, q_l) [m/s]; nan where the car never limits
    (m |kappa| <= mu q_l: downforce outgrows the turn) (pure)."""
    kap, th = np.abs(np.asarray(kap, float)), np.asarray(th, float)
    den = m * kap - mu * q_l
    out = np.full(kap.shape, np.nan)
    pos = den > 0
    out[pos] = np.sqrt(mu * m * g * np.cos(th[pos]) / den[pos])
    return out


def rms(x):
    x = np.asarray(x, float)
    return float(np.sqrt(np.mean(x * x)))


def verdict(n_used, a_lat_max, cap_fast, q_fit, se_fit, q_s, rms_mel, rms_suz):
    """Dict of K1, G1, G2, T1, T2 booleans and the outcome (pure)."""
    k = dict(K1=n_used >= K1_MIN, G1=a_lat_max <= G_LAT_MAX, G2=cap_fast <= G_LAT_MAX,
             T1=abs(q_fit - q_s) <= T1_K * se_fit, T2=rms_mel <= T2_RATIO * rms_suz)
    k["transfer_stands"] = k["T1"] and k["T2"]
    return k


# ------------------------------------------------------------------- I/O ----
def corner_set(key, m):
    from grip_circuit import fit_ql_fixed_mu, load
    from plot_gate1_qss import corner_samples, fit_grip
    c, trace, car, world, aligned = load(key)
    samples = corner_samples(world, aligned)
    use = [s for s in samples if not s.flat]
    return dict(circ=c, samples=samples, use=use, world=world, aligned=aligned,
                fit_grip=fit_grip, fit1=fit_ql_fixed_mu)


def main():
    from stresstest.physics.grip import G_STD
    from stresstest.physics.mass import min_mass
    m = min_mass("qualifying")
    suz = corner_set("suzuka", m)
    gs = suz["fit_grip"](suz["world"], suz["aligned"], m)
    mu_s, q_s = float(gs.mu), float(gs.q_l)
    print(f"Suzuka car (live two-parameter fit, m {m:g} kg): mu_S {mu_s!r}, q_l,S {q_s!r}")
    mel = corner_set("melbourne", m)
    out = {}
    for key, d in (("suzuka", suz), ("melbourne", mel)):
        u = d["use"]
        v = np.array([c.v for c in u])
        kap = np.array([c.kappa for c in u])
        th = np.array([c.theta for c in u])
        r = residuals(v, kap, th, m, mu_s, q_s, G_STD)
        out[key] = dict(v=v, kap=kap, th=th, r=r, s=np.array([getattr(c, "s", np.nan) for c in u]),
                        vp=apex_speed(kap, th, m, mu_s, q_s, G_STD),
                        a_lat=v ** 2 * np.abs(kap) / G_STD, n_all=len(d["samples"]))
    f1 = mel["fit1"](mel["samples"], m, mu_s) if len(mel["use"]) >= 2 else None
    o = out["melbourne"]
    print(f"Melbourne: {o['n_all']} corners sampled, {len(o['v'])} grip-limited")
    print("  corner  s [m]  v meas  v Suzuka car  lat g  residual [kN]")
    for i in range(len(o["v"])):
        print(f"  {i + 1:5d}  {o['s'][i]:5.0f}  {MS_TO_KMH * o['v'][i]:6.1f}  "
              f"{MS_TO_KMH * o['vp'][i]:12.1f}  "
              f"{o['a_lat'][i]:5.2f}  {o['r'][i] / 1e3:+8.2f}")
    if len(o["v"]) == 0:
        print("K1: FAIL (no grip-limited corner)")
        return
    i_fast = int(np.argmax(o["v"]))
    cap_fast = float(mu_s * (np.cos(o["th"][i_fast]) + q_s * o["v"][i_fast] ** 2 / (m * G_STD)))
    rs, rm = rms(out["suzuka"]["r"]), rms(o["r"])
    q_fit, se_fit = (f1["q_l"], f1["se"]) if f1 else (float("nan"), float("nan"))
    k = verdict(len(o["v"]), float(o["a_lat"].max()), cap_fast, q_fit, se_fit, q_s, rm, rs)
    print(f"K1 grip-limited corners {len(o['v'])} >= {K1_MIN}: {ok(k['K1'])}")
    print(f"G1 largest measured lateral {o['a_lat'].max():.2f} g <= {G_LAT_MAX:g}: {ok(k['G1'])}")
    print(f"G2 Suzuka-car capability at the fastest corner {cap_fast:.2f} g <= {G_LAT_MAX:g}: "
          f"{ok(k['G2'])}")
    print(f"T1 one-parameter q_l^C at mu_S on Melbourne {q_fit:.3f} +- {se_fit:.3f} vs q_l,S "
          f"{q_s:.3f} (within {T1_K:g} se): {ok(k['T1'])}")
    print(f"T2 rms residual Melbourne {rm / 1e3:.2f} kN vs Suzuka control {rs / 1e3:.2f} kN "
          f"(<= {T2_RATIO:g}x): {ok(k['T2'])}")
    print("OUTCOME: " + (f"transfer stands -> registry grip_fixed = ({mu_s!r}, {q_s!r})"
                         if k["transfer_stands"] else "transfer fails -> new decision"))
    figures(out, mu_s, q_s, m, f1)


def figures(out, mu_s, q_s, m, f1):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from stresstest.physics.grip import G_STD
    OUT.mkdir(parents=True, exist_ok=True)
    tag = "v20 · grip check (decision 77 b) · 2026 qualifying (OpenF1) · m 772 kg"
    fig, ax = plt.subplots(figsize=(8, 6))
    for key, mk in (("suzuka", "s"), ("melbourne", "o")):
        o = out[key]
        x = mu_s * o["v"] ** 2
        z = m * o["v"] ** 2 * np.abs(o["kap"]) - mu_s * m * G_STD * np.cos(o["th"])
        ax.plot(x, z / 1e3, mk, label=f"{key} corners")
    xs = np.linspace(0, ax.get_xlim()[1], 50)
    ax.plot(xs, q_s * xs / 1e3, "k-", label=f"Suzuka car, slope q_l,S {q_s:.3f}")
    if f1:
        ax.plot(xs, f1["q_l"] * xs / 1e3, "C1--", label=f"Melbourne test fit {f1['q_l']:.3f}")
    ax.set_xlabel("x = mu_S v^2 [m^2/s^2]")
    ax.set_ylabel("z = m v^2 |kappa| - mu_S m g cos th [kN]")
    ax.set_title("Grip-limited apexes against the transferred Suzuka car")
    ax.legend(fontsize=8)
    fig.text(0.99, 0.01, tag, ha="right", va="bottom", fontsize=7, color="0.45")
    fig.tight_layout()
    fig.savefig(OUT / "grip_check_validation.png", dpi=150)
    plt.close(fig)
    o = out["melbourne"]
    fig, ax = plt.subplots(figsize=(8, 5))
    i = np.arange(1, len(o["v"]) + 1)
    ax.plot(i, MS_TO_KMH * o["v"], "o", label="measured apex (pole lap)")
    ax.plot(i, MS_TO_KMH * o["vp"], "x", ms=8, label="Suzuka car, grip-limited")
    ax.set_xticks(i)
    ax.set_xlabel("Melbourne grip-limited corner (lap order)")
    ax.set_ylabel("apex speed [km/h]")
    ax.set_title("Melbourne apex speeds: measured vs the transferred Suzuka car")
    ax.legend(fontsize=8)
    fig.text(0.99, 0.01, tag, ha="right", va="bottom", fontsize=7, color="0.45")
    fig.tight_layout()
    fig.savefig(OUT / "grip_check_engineering.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main()