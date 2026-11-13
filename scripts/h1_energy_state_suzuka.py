"""H1 closing speed, energy-state slow cars (D-A output B), T2, Suzuka Q.

On every hazard window (hazard/windows.py, the committed Group-3 criterion) the
fast car is the step-5e best-of legal-optimal lap at ds 6 for each recharge cap
(data/mesh_conv/<VERSION>-<MODEL_FORM>/ds6_*.npz); the slow car is the same car with its MGU-K
pinned to S0 (depleted, P_dc = 0) or S- (max harvest at the C5.2.11 table within
B = min(C5.2.10 cap, C5.2.9 window)), hazard/energy_state.py. No IPOPT.

Pre-registered (Rule 13):
  E1  validation: pass pinned to the fast lap's own P_k (C5.2.21 inverse for
      harvest, as in the collocation) reproduces its v(s) from entry apex to peak,
      max |dv| <= 3 km/h in every window
  E2  ordering in every window: v_S- <= v_S0 <= v_pinned and H1(S-) >= H1(S0) >= 0
      (MISSED in the first run: the legal-optimal lap harvests in short windows,
      so S0 can beat it there; kept as registered, plus:)
  E2a physics ordering in every window: v_S- <= v_S0 everywhere

H1 = max (v_fast - v_slow) with v_fast the PASS pinned to the fast lap's P_k, so
both cars go through the same Heun integrator; E1 is the check that this pass
reproduces the collocation lap. Both cars leave the entry apex and meet the exit
apex at the collocation lap's speeds there.
  E3  largest H1(S-) on W8, W10 or W14; every Esses window (W0-W4, W6, W9, W12,
      W13) below half of that maximum
  E4  scale bands: max H1(S0) 20..60 km/h; max H1(S-) 80..180 km/h
  E5  budget B binds on >= 2 of {W8, W10, W14} and on no window shorter than 600 m
  E6  physics ordering in every window: v_S- <= v_S-+ <= v_S0, point-wise to
      within the sliding-mode chatter bound h eta dP_jump / (m v^2) (the first
      check used 1e-9 m/s, an arbitrary threshold below the scheme's resolution at
      a gear-shift discontinuity: withdrawn)
  E7  max over windows of H1(S-) - H1(S-+) <= 20 km/h (R26 ICE ~375 kW vs 361 kW
      crank harvest: the S-+ limit binds only at low rpm)
  E8  H1(S-+) >= 150 km/h on W10 and W14 (drag, not negative crank power, makes
      the slow car crawl)

E1-E8 are evaluated on the GREEDY S- / S-+ passes (harvest from the window start),
as registered. E6 was registered as a point-wise ordering under the binding budget,
which is not a law (the profiles cross once a budget runs out); it is now checked
on separate UNBUDGETED passes, where it is.

Start-delay scan (scan_harvest_start): the harvest interval's start is scanned for
the worst H1. The reported S- hazard is the legal lower bound
    H1(S-) bound = max(H1 scan S-, H1 scan S-+)
(every S-+ profile is also a legal S- policy). Still a lower bound: one contiguous
harvest interval per family.
  E9  correctness: scan >= greedy in every window, both modes
  E10 prediction: W8 scanned H1(S-) >= greedy + 30 km/h (156 -> >= 186)
  E11 correctness: where the greedy pass does not bind, a* = 0 and H1 = greedy
  E12 prediction: S- bound >= 200 km/h on >= 3 windows
  E13 correctness: every profile behind a reported scan H1 stays >= v_grid[0]
      (the lower edge of the cap/gear tables; below it the model is extrapolated
      and the integrator floor takes over -- such candidates are rejected, and a
      greedy profile below it is marked * in the table and is outside the model)

E1, E2a, E6, E9 and E11 are correctness checks (PASS / FAIL). E2-E5, E7, E8, E10
and E12 test a-priori predictions: a miss prints PREDICTION MISSED and is recorded
in docs/HANDOVER.md, never re-tuned (Rule 17).

Two graphs (Rule 14):
  h1_validation.png    validation  -- fast lap vs the pinned pass, every window
  h1_energy_state.png  engineering -- H1 per window (S0, S-, both caps) and the
                                      speed profiles on the largest-hazard window

Run:  .venv\\Scripts\\python scripts\\h1_energy_state_suzuka.py
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from stresstest.hazard.energy_state import (closing_speed, scan_harvest_start,
                                             sliding_chatter_bound,
                                             table_power_jump_w, window_pass)
from stresstest.hazard.windows import hazard_windows
from stresstest.physics import powertrain as pt
from stresstest.physics.collocation import MODEL_FORM
from stresstest.physics.eom import C_RR_DEFAULT
from stresstest.physics.grip import G_STD
from stresstest.physics.mass import min_mass
from stresstest.rulebook.loader import load_rulebook
from stresstest.world.align import align_car_data
from stresstest.world.openf1 import load_car_data, load_fastest_lap_xy
from stresstest.world.segment import segment_track

from collocate_gate1 import build_cap_tables, collo_world, energy_rules
from mesh_convergence import results_dir
from plot_gate1_qss import (COUNTRY, MIN_STRAIGHT, Q_D_PROVISIONAL, R_CORNER,
                            RULE_VERSION, SESSION, YEAR, build_gears, build_world,
                            fit_grip, held_value_mask)

HERE = Path(__file__).resolve().parent
DS = 6.0
ESSES = (0, 1, 2, 3, 4, 6, 9, 12, 13)            # E3 (window indices, Group 3 run)
LONG = (8, 10, 14)                               # E3 / E5
E1_TOL_KMH = 3.0
E4_S0 = (20.0, 60.0)
E4_SM = (80.0, 180.0)
E5_SHORT_M = 600.0
E7_MAX_KMH = 20.0
E8_MIN_KMH = 150.0
E8_WINDOWS = (10, 14)
E10_W, E10_GAIN_KMH = 8, 30.0
E12_MIN_KMH, E12_N = 200.0, 3


def ok(flag):
    return "PASS" if flag else "FAIL"


def pred(flag):
    return "PASS" if flag else "PREDICTION MISSED (recorded)"


def load_fast(res_dir, cap):
    """Best-of-two-starts lap at ds 6 for one cap: (lap, start, s, v, p_k)."""
    runs = []
    for start in ("base", "pert"):
        f = res_dir / f"ds{DS:g}_r{cap:g}_{start}.npz"
        if f.exists():
            d = np.load(f)
            if not bool(d["failed"]):
                form = str(d["model_form"]) if "model_form" in d.files else None
                if form != MODEL_FORM:      # never pair laps of another force model
                    raise ValueError(f"{f.name}: model_form {form!r}, kernel "
                                     f"{MODEL_FORM!r} -- re-run mesh_convergence")
                runs.append((float(d["lap"]), start, d["s"], d["v"], d["p_k"]))
    if not runs:
        raise FileNotFoundError(f"no ds{DS:g} results for {cap:g} MJ in {res_dir}")
    return min(runs, key=lambda r: r[0])


def main():
    trace = load_fastest_lap_xy(YEAR, COUNTRY, SESSION)
    car = load_car_data(YEAR, COUNTRY, SESSION)
    rb = load_rulebook(RULE_VERSION)
    rules = energy_rules(rb)
    version = rules["version"]
    m = min_mass("qualifying")
    world = build_world(trace)
    aligned = align_car_data(trace, car)
    bad = held_value_mask(aligned.speed)
    grip = fit_grip(world, aligned, m)
    sched, _ = build_gears(car, trace)
    v_grid, pice, _, _, tq_har = build_cap_tables(rb, sched)
    v_valid = float(v_grid[0])          # lower edge of the cap/gear tables, m/s
    dp_jump = table_power_jump_w(v_grid, pice, tq_har, pt.EFF_CORR_C5_2_21)
    geo = world["geo"]
    segs = segment_track(geo.s, geo.kappa, r_corner=R_CORNER,
                         min_straight=MIN_STRAIGHT)
    s_c, kappa_c, theta_c, L = collo_world(world, DS)
    h = float(s_c[1] - s_c[0])
    wins, _, _ = hazard_windows(segs, s_c, L, m=m, mu=grip.mu, q_l=grip.q_l,
                                s_meas=aligned.s[~bad], v_meas=aligned.speed[~bad],
                                g=G_STD, r_detect=R_CORNER, scale=world["scale"])
    res_dir = results_dir(version)
    out_dir = HERE.parent / "data" / "h1" / f"{version}-{MODEL_FORM}"
    out_dir.mkdir(parents=True, exist_ok=True)
    phys = dict(m=m, mu=grip.mu, q_l=grip.q_l, q_d=Q_D_PROVISIONAL, c_rr=C_RR_DEFAULT,
                g=G_STD, eta_dt=pt.ETA_DT_DEFAULT, eff_corr=pt.EFF_CORR_C5_2_21,
                v_grid=v_grid, pice_grid=pice, tq_har_grid=tq_har)

    print(f"=== H1 energy-state, {version} Suzuka Q, T2, ds {DS:g} m, "
          f"{len(wins)} windows; C5.2.9 window {rules['soc_window']:g} MJ ===")
    R = {}
    for cap in rules["recharge_caps"]:
        lap, start, s_l, v_l, pk_l = load_fast(res_dir, cap)
        if not np.allclose(s_l, s_c):
            raise ValueError(f"{cap:g} MJ lap is not on the ds-{DS:g} mesh")
        budget = min(cap, rules["soc_window"])
        print(f"--- {version} {cap:g} MJ: fast = best-of {lap:.3f} s ({start}); "
              f"S- budget B = {budget:g} MJ ---")
        print(" W  len[m]  fast pk  H1(S0)  S-+ greedy->scan (start s) rej  "
              "S- greedy->scan (start s) rej  S- bound  binds  E1 dv[km/h]"
              "   (* greedy below the table edge: outside the model)")
        rows = []
        for w in wins:
            nd = w.nodes
            kap, th, vf, pkf = kappa_c[nd], theta_c[nd], v_l[nd], pk_l[nd]
            pin = window_pass(vf[0], kap, th, h, mode="pinned", p_dc_pinned=pkf,
                              harvest_inverse=True, v_exit=vf[-1], **phys)
            s0 = window_pass(vf[0], kap, th, h, mode="S0", v_exit=vf[-1], **phys)
            sm = window_pass(vf[0], kap, th, h, mode="S-", budget_mj=budget,
                             v_exit=vf[-1], **phys)
            sp = window_pass(vf[0], kap, th, h, mode="S-+", budget_mj=budget,
                             v_exit=vf[-1], **phys)
            smi = window_pass(vf[0], kap, th, h, mode="S-", v_exit=vf[-1], **phys)
            spi = window_pass(vf[0], kap, th, h, mode="S-+", v_exit=vf[-1], **phys)
            scm, am, hsm, ksm, rjm = scan_harvest_start(
                pin.v, vf[0], kap, th, h, mode="S-", budget_mj=budget,
                v_exit=vf[-1], v_valid=v_valid, **phys)
            scp, ap, hsp, ksp, rjp = scan_harvest_start(
                pin.v, vf[0], kap, th, h, mode="S-+", budget_mj=budget,
                v_exit=vf[-1], v_valid=v_valid, **phys)
            kpk = int(np.argmax(vf))
            e1 = float(np.max(np.abs(pin.v[:kpk + 1] - vf[:kpk + 1]))) * 3.6
            h0, k0 = closing_speed(pin.v, s0.v)
            hm, km = closing_speed(pin.v, sm.v)
            hp, kp = closing_speed(pin.v, sp.v)
            e2 = (np.all(sm.v <= s0.v + 1e-9) and np.all(s0.v <= pin.v + 1e-9)
                  and hm >= h0 - 1e-9 and h0 >= -1e-9)
            e2a = bool(np.all(sm.v <= s0.v + 1e-9))
            d_ord = np.maximum(smi.v - spi.v, spi.v - s0.v)
            tol = sliding_chatter_bound(np.minimum(smi.v, spi.v), h, m,
                                        pt.ETA_DT_DEFAULT, dp_jump)
            e6 = bool(np.all(d_ord <= tol))
            if d_ord.max() > 1e-9:
                j = int(np.argmax(d_ord - tol))
                print(f"   E6 W{w.index}: order swaps at {int(np.sum(d_ord > 1e-9))} "
                      f"nodes, max {3.6*d_ord.max():.3f} km/h; at s = "
                      f"{s_c[nd[j]]:.0f} m excess {3.6*d_ord[j]:.3f} vs chatter "
                      f"bound {3.6*tol[j]:.3f} km/h (v {3.6*smi.v[j]:.1f} km/h)")
            gv_m = bool(sm.v.min() >= v_valid)
            gv_p = bool(sp.v.min() >= v_valid)
            e9 = all((not gv) or (hs >= hg - 1e-9)
                     for gv, hs, hg in ((gv_m, hsm, hm), (gv_p, hsp, hp)))
            e11 = all((g.budget_binds or not gv or (a == 0 and abs(hs - hg) < 1e-12))
                      for g, gv, a, hs, hg in ((sm, gv_m, am, hsm, hm),
                                               (sp, gv_p, ap, hsp, hp)))
            cands = [(hs, nm, r_, k_) for hs, nm, r_, k_ in
                     ((hsm, "S-", scm, ksm), (hsp, "S-+", scp, ksp)) if r_ is not None]
            if cands:
                bound, src, rb_, kb_ = max(cands, key=lambda c: c[0])
                vb_ = rb_.v
            else:
                bound, src, vb_, kb_ = float("nan"), "none", s0.v * np.nan, 0
            e13 = all(r_ is None or r_.v.min() >= v_valid for r_ in (scm, scp))
            if scm is None:
                scm = sm
            if scp is None:
                scp = sp
            rows.append(dict(hsm=3.6 * hsm, hsp=3.6 * hsp, bound=3.6 * bound,
                             src=src, e9=e9, e11=bool(e11), e13=bool(e13),
                             gv_m=gv_m, gv_p=gv_p, rjm=rjm, rjp=rjp,
                             s_am=float(s_c[nd[am]]), s_ap=float(s_c[nd[ap]]),
                             s_bound=float(s_c[nd[kb_]]), vb=vb_, vscm=scm.v,
                             vscp=scp.v, binds_p=sp.budget_binds,
                             w=w.index, len=w.window_len, h0=3.6 * h0, hm=3.6 * hm,
                             hp=3.6 * hp, s_hp=float(s_c[nd[kp]]), vsp=sp.v, e6=e6,
                             e1=e1, e2=bool(e2), e2a=e2a, binds=sm.budget_binds,
                             fast_harvests=bool(s0.v.max() > pin.v.max() + 1e-9),
                             harvest=sm.harvest_mj, s_h0=float(s_c[nd[k0]]),
                             s_hm=float(s_c[nd[km]]), vf=vf, v0=s0.v, vm=sm.v,
                             vp=pin.v, s=s_c[nd]))
            gm = "*" if not gv_m else " "
            gp = "*" if not gv_p else " "
            print(f"{w.index:2d} {w.window_len:7.0f} {3.6*pin.v.max():8.1f} "
                  f"{3.6*h0:7.1f}   {3.6*hp:6.1f}{gp}-> {3.6*hsp:6.1f} "
                  f"({s_c[nd[ap]]:5.0f}) {rjp:3d}     {3.6*hm:6.1f}{gm}-> {3.6*hsm:6.1f} "
                  f"({s_c[nd[am]]:5.0f}) {rjm:3d}   {3.6*bound:6.1f} {src:>4}  "
                  f"{str(sm.budget_binds):5}  {e1:6.2f}")
        R[cap] = dict(rows=rows, lap=lap, start=start, budget=budget)
        e1 = all(r["e1"] <= E1_TOL_KMH for r in rows)
        e2 = all(r["e2"] for r in rows)
        hm = np.array([r["hm"] for r in rows])
        h0 = np.array([r["h0"] for r in rows])
        top = int(np.argmax(hm))
        e3 = (top in LONG) and all(hm[i] < 0.5 * hm.max() for i in ESSES)
        e4 = E4_S0[0] <= h0.max() <= E4_S0[1] and E4_SM[0] <= hm.max() <= E4_SM[1]
        binds = [r["w"] for r in rows if r["binds"]]
        e5 = (sum(b in LONG for b in binds) >= 2
              and not any(r["binds"] and r["len"] < E5_SHORT_M for r in rows))
        print(f"E1 [{cap:g}] max |dv| entry->peak {max(r['e1'] for r in rows):.2f} "
              f"km/h (<= {E1_TOL_KMH:g}): {ok(e1)}")
        print(f"E2 [{cap:g}] power ordering incl. fast (as registered): {pred(e2)}")
        print(f"E2a [{cap:g}] v_S- <= v_S0 in every window: "
              f"{ok(all(r['e2a'] for r in rows))}")
        print(f"    finding: fast lap peaks below S0 (it harvests there) in "
              f"windows {[r['w'] for r in rows if r['fast_harvests']]}")
        print(f"E3 [{cap:g}] largest H1(S-) on W{top}; Esses max "
              f"{max(hm[i] for i in ESSES):.1f} vs half-max {0.5*hm.max():.1f} "
              f"km/h: {pred(e3)}")
        print(f"E4 [{cap:g}] max H1(S0) {h0.max():.1f} km/h (band {E4_S0}), "
              f"max H1(S-) {hm.max():.1f} km/h (band {E4_SM}): {pred(e4)}")
        print(f"E5 [{cap:g}] budget binds on {binds}: {pred(e5)}")
        hp = np.array([r["hp"] for r in rows])
        print(f"E6 [{cap:g}] v_S- <= v_S-+ <= v_S0 in every window (unbudgeted "
              f"passes, to within the sliding-mode chatter bound; table power "
              f"jump {dp_jump/1e3:.0f} kW): {ok(all(r['e6'] for r in rows))}")
        print(f"E7 [{cap:g}] max H1(S-) - H1(S-+) {np.max(hm - hp):.1f} km/h "
              f"(<= {E7_MAX_KMH:g}): {pred(np.max(hm - hp) <= E7_MAX_KMH)}")
        e8v = {wi: hp[wi] for wi in E8_WINDOWS}
        print(f"E8 [{cap:g}] H1(S-+) on W10, W14 = "
              f"{', '.join(f'{v:.1f}' for v in e8v.values())} km/h "
              f"(>= {E8_MIN_KMH:g}): {pred(all(v >= E8_MIN_KMH for v in e8v.values()))}")
        print(f"E9 [{cap:g}] scan >= greedy, every window, both modes: "
              f"{ok(all(r['e9'] for r in rows))}")
        r8 = rows[E10_W]
        print(f"E10 [{cap:g}] W{E10_W} H1(S-) greedy {r8['hm']:.1f} -> scan "
              f"{r8['hsm']:.1f} km/h (gain >= {E10_GAIN_KMH:g}): "
              f"{pred(r8['hsm'] - r8['hm'] >= E10_GAIN_KMH)}")
        print(f"E11 [{cap:g}] non-binding windows: a* = 0 and H1 = greedy: "
              f"{ok(all(r['e11'] for r in rows))}")
        n200 = [r["w"] for r in rows if r["bound"] >= E12_MIN_KMH]
        print(f"E13 [{cap:g}] every scan profile >= table edge "
              f"{3.6*v_valid:.0f} km/h: {ok(all(r['e13'] for r in rows))}; "
              f"greedy outside the model in S- windows "
              f"{[r['w'] for r in rows if not r['gv_m']]}, S-+ windows "
              f"{[r['w'] for r in rows if not r['gv_p']]}")
        print(f"E12 [{cap:g}] S- bound >= {E12_MIN_KMH:g} km/h on windows {n200} "
              f"(need >= {E12_N}): {pred(len(n200) >= E12_N)}")
        np.savez(out_dir / f"h1_energy_state_t2_ds{DS:g}_r{cap:g}.npz",
                 windows=np.array([r["w"] for r in rows]),
                 h1_s0_kmh=h0, h1_sm_greedy_kmh=hm, h1_sp_greedy_kmh=hp,
                 h1_sm_scan_kmh=np.array([r["hsm"] for r in rows]),
                 h1_sp_scan_kmh=np.array([r["hsp"] for r in rows]),
                 h1_sm_bound_kmh=np.array([r["bound"] for r in rows]),
                 s_harvest_start_sm=np.array([r["s_am"] for r in rows]),
                 s_harvest_start_sp=np.array([r["s_ap"] for r in rows]),
                 s_h1_bound=np.array([r["s_bound"] for r in rows]),
                 s_h1_sp=np.array([r["s_hp"] for r in rows]),
                 s_h1_s0=np.array([r["s_h0"] for r in rows]),
                 s_h1_sm=np.array([r["s_hm"] for r in rows]),
                 harvest_mj=np.array([r["harvest"] for r in rows]),
                 budget_binds=np.array([r["binds"] for r in rows]),
                 budget_mj=budget, fast_lap_s=lap, version=version, tier="T2")
    print(f"results: data/h1/{version}/h1_energy_state_t2_ds{DS:g}_r*.npz")
    make_figures(R, L, version)


def make_figures(R, L, version):
    caps = list(R)
    # validation: fast lap vs the pass pinned to its own P_k, every window
    fig, ax = plt.subplots(figsize=(12, 4.5))
    for i, r in enumerate(R[caps[0]]["rows"]):
        sk = r["s"] / 1e3
        cut = np.flatnonzero(np.diff(sk) < 0) + 1          # wrap: break the line
        sk = np.insert(sk, cut, np.nan)
        ax.plot(sk, 3.6 * np.insert(r["vf"], cut, np.nan), color="k", lw=1.2,
                label="fast lap (collocation)" if i == 0 else None)
        ax.plot(sk, 3.6 * np.insert(r["vp"], cut, np.nan), "--", color="tab:orange",
                lw=1.0, label="Heun pass pinned to its P_k" if i == 0 else None)
    ax.set_xlim(0, L / 1e3)
    ax.set_xlabel("s [km]")
    ax.set_ylabel("v [km/h]")
    ax.set_title(f"{version} {caps[0]:g} MJ, T2: pass reproduces the fast lap "
                 f"(max |dv| entry->peak "
                 f"{max(r['e1'] for r in R[caps[0]]['rows']):.2f} km/h)")
    ax.legend(fontsize=8, loc="lower right")
    fig.tight_layout()
    fig.savefig(HERE / "h1_validation.png", dpi=150)
    plt.close(fig)

    # engineering: H1 per window + profiles on the largest-hazard window
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(14, 5),
                                 gridspec_kw=dict(width_ratios=[1.4, 1]))
    rows0 = R[caps[0]]["rows"]
    x = np.arange(len(rows0))
    wbar = 0.13
    series = (("h0", "S0", ("tab:blue", "tab:cyan")),
              ("hsp", "S-+ (scan)", ("tab:orange", "gold")),
              ("bound", "S- bound", ("tab:red", "tab:pink")))
    for j, cap in enumerate(caps):
        rr = R[cap]["rows"]
        for q, (key, name, colr) in enumerate(series):
            off = (3 * j + q - 2.5) * wbar
            a1.bar(x + off, [r[key] for r in rr], wbar,
                   label=f"{name} vs fast, {cap:g} MJ", color=colr[j])
            if key == "bound":
                for i, r in enumerate(rr):
                    if r["binds"]:
                        a1.text(i + off, r["bound"] + 2, "B", ha="center", fontsize=6)
    a1.set_xticks(x, [f"W{r['w']}" for r in rows0])
    a1.set_ylabel("H1 = max (v_fast - v_slow) [km/h]")
    a1.set_title(f"{version} T2 closing speed per window (S- bound = max of the S- "
                 f"and S-+ start-delay scans; B = budget binds)", fontsize=10)
    a1.legend(fontsize=7, ncol=2)
    top = rows0[int(np.nanargmax([r["bound"] for r in rows0]))]
    a2.plot(top["s"] / 1e3, 3.6 * top["vp"], "k", label="fast (legal optimal, pass)")
    a2.plot(top["s"] / 1e3, 3.6 * top["v0"], color="tab:blue", label="S0 depleted")
    a2.plot(top["s"] / 1e3, 3.6 * top["vscp"], color="tab:orange",
            label=f"S-+ scan (harvest from {top['s_ap']:.0f} m)")
    a2.plot(top["s"] / 1e3, 3.6 * top["vscm"], color="tab:red",
            label=f"S- scan (harvest from {top['s_am']:.0f} m)")
    a2.plot(top["s"] / 1e3, 3.6 * top["vm"], color="tab:red", ls=":", lw=1,
            label="S- greedy (harvest from entry)")
    a2.axvline(top["s_bound"] / 1e3, color="k", ls=":", lw=1)
    a2.set_xlabel("s [km]")
    a2.set_ylabel("v [km/h]")
    a2.set_title(f"W{top['w']} ({caps[0]:g} MJ): S- bound {top['bound']:.0f} km/h "
                 f"({top['src']}) at s = {top['s_bound']:.0f} m")
    a2.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(HERE / "h1_energy_state.png", dpi=150)
    plt.close(fig)
    print("figures: scripts/h1_validation.png, scripts/h1_energy_state.png")


if __name__ == "__main__":
    main()