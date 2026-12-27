"""
Step 3B: Freeze Calibrated DEM Parameters, Generate Blind v2 Continuum Predictions
(step3_blind_v2_predictions.csv), and Plot Calibration Figure (fig6_dem_calibration_wyl_iyl.png)
===============================================================================================
STRICTLY BLIND PROTOCOL: Executed BEFORE any chute DEM simulations are launched.
Imports `integrate_chute_v2` directly from Path 1's `step2_v2_refined_model.py` and plugs in
the exact DEM-calibrated macroscopic parameters (rho_DEM, mu_w, tau_ad, sigma_o, phi_i, c,
sigma_t,int) on the R = 0.50 m periodic-slice (1/B = 0) and B = 0.150 m walled geometries.
"""

import sys
import json
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT_ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(OUT_ROOT.parent / "01_continuum_v1_v2"))
from step2_v2_refined_model import integrate_chute_v2, convex_liftoff_quadratic_v2, G
CAL_DIR = OUT_ROOT / "step3_calibration"

# Desktop-safe convex chute geometry (matches v2 entry Fr_R0 = 0.2936, h0/d90 >= 11.25, h0/R = 0.09)
R_CHUTE = 0.50        # m
H0_CHUTE = 0.045      # m (45 mm; h0/d90 = 45/3.9 = 11.54 >= 10)
V0_CHUTE = 1.20       # m/s (Fr_R0 = 1.20^2 / (0.50 * 9.81) = 0.2936)
D90_DEM = 0.0039      # m (90th percentile of uniform [3.0, 4.0] mm)
B_PERIODIC = 1.0e6    # m -> exact 2D plane-strain limit (1/B = 0, zero side-wall drag)
B_WALLED = 0.150      # m -> compact walled chute Run 3C (Lambda_0 = h0/B = 0.30 <= 0.40)
KV_WALL = 0.50


def run_blind_predictions(cal_json_path: Path):
    cal = json.loads(cal_json_path.read_text())

    # Identify keys for Set0, Set3A, Set3B
    k0 = [k for k in cal if "Set0" in k][0]
    k3a = [k for k in cal if "Set3A" in k][0]
    k3b = [k for k in cal if "Set3B" in k][0]
    s0, s3a, s3b = cal[k0], cal[k3a], cal[k3b]

    print("=" * 84)
    print("STEP 3B: BLIND v2 CONTINUUM PREDICTIONS FOR R = 0.50 m DESKTOP DEM CHUTE")
    print("=" * 84)

    def run_case(label, s, B, cap_scott=True, constant_h=False, use_sigma_t_int=True,
                 force_zero_ad=False, tensile_n=2.0):
        rho = s["rho_DEM_kgm3"]
        mu = s["mu_w"]
        tad = 0.0 if force_zero_ad else s["tau_ad_Pa"]
        sigo = 0.0 if force_zero_ad else s["sigma_o_Pa"]
        # True Instantaneous Yield Locus (IYL = incipient peak locus per Shi et al. 2018 Fig. 8 & ASTM D6128)
        phi_i = s["phi_i_peak_deg"]
        c_b = 0.0 if force_zero_ad else s["c_peak_Pa"]
        sig_ti = (0.0 if force_zero_ad else s["sigma_t_int_Pa"]) if use_sigma_t_int else None
        Qm = rho * B * H0_CHUTE * V0_CHUTE
        res = integrate_chute_v2(
            geometry="convex",
            span=(60.0, 5.0),
            R=R_CHUTE,
            alpha_deg=0.0,
            v0=V0_CHUTE,
            rho=rho,
            B=B,
            Qm=Qm,
            mu=mu,
            Kv=KV_WALL,
            tau_ad=tad,
            sigma_o=sigo,
            phi_i_deg=phi_i,
            c_bulk=c_b,
            sigma_t_int=sig_ti,
            cap_scott=cap_scott,
            tensile_n=tensile_n,
            sidewall_tensile_mode="scott_cap",
            constant_h=constant_h,
            h0_fixed=H0_CHUTE,
            d90=D90_DEM,
            H_chute=0.30,
            n_eval=250,
        )
        return res, rho, Qm

    specs = [
        # (case_id, cal_dict, B, cap_scott, constant_h, use_sigma_t_int, force_zero_ad, tensile_n)
        ("Run0_Baseline_v2",         s0,  B_PERIODIC, True,  False, True,  True,  2.0),
        ("Run0_Baseline_ConstH",     s0,  B_PERIODIC, True,  True,  True,  True,  2.0),
        ("Run3A_General_v2",         s3a, B_PERIODIC, True,  False, True,  False, 2.0),
        ("Run3A_General_ConstH",     s3a, B_PERIODIC, True,  True,  True,  False, 2.0),
        ("Run3A_ZeroAd_Ref",         s3a, B_PERIODIC, True,  False, True,  True,  2.0),
        ("Run3B_Delam_v2",           s3b, B_PERIODIC, True,  False, True,  False, 2.0),
        ("Run3B_NoDelam_SigmaO_Ref", s3b, B_PERIODIC, False, False, False, False, 2.0),
        ("Run3B_ConstH_Delam",       s3b, B_PERIODIC, True,  True,  True,  False, 2.0),
        ("Run3C_Walled_B150mm_v2",   s3b, B_WALLED,   True,  False, True,  False, 2.0),
        ("Run3C_Walled_DetachedSW",  s3b, B_WALLED,   True,  False, True,  False, 2.0),
    ]

    traj_rows = []
    summary = {}
    for case_id, s, B, cap_s, cst_h, use_sti, fz, tn in specs:
        res, rho, Qm = run_case(case_id, s, B, cap_s, cst_h, use_sti, fz, tn)
        if case_id == "Run3C_Walled_DetachedSW":
            # Re-run with detached tensile side walls
            res = integrate_chute_v2(
                "convex", (60.0, 5.0), R_CHUTE, 0.0, V0_CHUTE, s["rho_DEM_kgm3"], B_WALLED,
                s["rho_DEM_kgm3"] * B_WALLED * H0_CHUTE * V0_CHUTE, s["mu_w"], KV_WALL,
                s["tau_ad_Pa"], sigma_o=s["sigma_o_Pa"], phi_i_deg=s["phi_i_peak_deg"],
                c_bulk=s["c_peak_Pa"], sigma_t_int=s["sigma_t_int_Pa"], cap_scott=True,
                tensile_n=2.0, sidewall_tensile_mode="zero", d90=D90_DEM, H_chute=0.30, n_eval=250
            )
        fl = res["flags"]
        th_lo = res["theta_lo_deg"]
        v_lo = res["v_lo"]
        h_lo_mm = float(res["h"][-1] * 1e3)
        th_0sig = res["theta_zero_deg"]
        summary[case_id] = {
            "rho_DEM_kgm3": s["rho_DEM_kgm3"],
            "B_m": None if B > 1e3 else B,
            "mu_w": s["mu_w"],
            "tau_ad_Pa": 0.0 if fz else s["tau_ad_Pa"],
            "sigma_o_Pa": 0.0 if fz else s["sigma_o_Pa"],
            "sigma_t_int_Pa": (0.0 if fz else s["sigma_t_int_Pa"]) if use_sti else None,
            "sigma_lo_eff_Pa": round(res["sigma_lo_eff_Pa"], 2),
            "theta_zero_sigma_deg": round(th_0sig, 3) if not np.isnan(th_0sig) else None,
            "theta_lo_deg": round(th_lo, 3) if res["lifted_off"] else None,
            "v_lo_ms": round(v_lo, 4) if res["lifted_off"] else None,
            "h_lo_mm": round(h_lo_mm, 2),
            "h_min_over_d90": fl["h_over_d90_min"],
            "h_max_over_B": 0.0 if B > 1e3 else fl["h_over_B_max"],
            "z_crit_over_h_entry": round(float(res["z_crit_over_h"][0]), 3),
            "z_crit_over_h_max": fl["scott_sidewall_max_zcrit_frac"],
            "scott_bottom_ever": fl["scott_bottom_ever"],
            "validity_status": fl["validity_status"],
        }
        print(
            f"  {case_id:25s}: sig_lo={res['sigma_lo_eff_Pa']:6.1f} Pa | "
            f"th_0sig={th_0sig:5.2f} deg | th_lo={th_lo:5.2f} deg | v_lo={v_lo:.3f} m/s | "
            f"h_lo={h_lo_mm:5.2f} mm (h/d90={fl['h_over_d90_min']:5.2f}) | "
            f"z_c/h={res['z_crit_over_h'][0]:.2f}->{fl['scott_sidewall_max_zcrit_frac']:.2f} | {fl['validity_status']}"
        )

        # Export angular grid every 2.5 deg + exact lift-off point (handle clings < 5 deg cleanly)
        th_arr = res["coord"]
        th_end = float(th_lo) if res["lifted_off"] else float(th_arr[-1])
        targets = list(np.arange(60.0, th_end, -2.5)) + [th_end]
        used = set()
        for tg in targets:
            idx = int(np.argmin(np.abs(th_arr - tg)))
            if idx in used:
                continue
            used.add(idx)
            traj_rows.append({
                "case_id": case_id,
                "theta_deg": round(float(th_arr[idx]), 3),
                "v_ms": round(float(res["v"][idx]), 4),
                "h_mm": round(float(res["h"][idx] * 1e3), 3),
                "h_over_d90": round(float(res["h"][idx] / D90_DEM), 3),
                "Fr_R": round(float(res["Fr_R"][idx]), 4),
                "sigma_wb_Pa": round(float(res["sigma_wb"][idx]), 2),
                "tau_b_eff_Pa": round(float(res["tau_b"][idx]), 2),
                "z_crit_over_h": round(float(res["z_crit_over_h"][idx]), 4),
                "scott_bottom_active": bool(res["scott_bottom_active_arr"][idx]),
                "tensile_clinging": bool(res["sigma_wb"][idx] < 0.0),
                "is_liftoff_point": bool(idx == len(th_arr) - 1 and res["lifted_off"]),
                "theta_lo_deg": round(th_lo, 3) if res["lifted_off"] else np.nan,
                "sigma_lo_eff_Pa": round(res["sigma_lo_eff_Pa"], 2),
            })

    df_pred = pd.DataFrame(traj_rows)
    df_pred.to_csv(OUT_ROOT / "step3_blind_v2_predictions.csv", index=False)
    (OUT_ROOT / "step3_blind_v2_summary.json").write_text(json.dumps(summary, indent=2))
    print(f"\nSaved frozen blind predictions to {OUT_ROOT / 'step3_blind_v2_predictions.csv'}")

    # Plot fig6_dem_calibration_wyl_iyl.png
    plot_calibration_figure(s0, s3a, s3b)
    return summary


def plot_calibration_figure(s0, s3a, s3b):
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.0,
        "axes.titlesize": 10.0,
        "axes.titleweight": "bold",
        "axes.grid": True,
        "grid.alpha": 0.28,
    })
    fig, axes = plt.subplots(1, 3, figsize=(16.2, 5.2), dpi=180)
    fig.suptitle(
        "Step 3 Blind Virtual Calibration (LAMMPS GRANULAR JKR): Wall Yield Loci, Internal Yield Loci & Tensile Pull-Off",
        fontsize=11.8, fontweight="bold", y=0.99
    )

    palette = [
        ("Set 0 (Zero Adhesion)", s0, "#2ca02c", "o"),
        ("Set 3A (General, Clean LO)", s3a, "#1f77b4", "s"),
        ("Set 3B (Scott Delamination)", s3b, "#d62728", "^"),
    ]

    # Panel (a): Wall Yield Loci (WYL) + Tensile Pull-Off & Warren-Spring n=2 curve
    ax = axes[0]
    for lbl, s, col, mk in palette:
        sw = np.array([r["sigma_meas_Pa"] for r in s["wyl_points"]])
        tw = np.array([r["tau_meas_Pa"] for r in s["wyl_points"]])
        te = np.array([r["tau_std_Pa"] for r in s["wyl_points"]])
        ax.errorbar(sw, tw, yerr=te, fmt=mk, color=col, capsize=3, ms=5.5,
                    label=f"{lbl}: $\\mu_w={s['mu_w']:.2f}, \\tau_{{\\mathrm{{ad}}}}={s['tau_ad_Pa']:.0f}$ Pa")
        xg = np.linspace(0, 2100, 100)
        ax.plot(xg, s["tau_ad_Pa"] + s["mu_w"] * xg, color=col, lw=1.7)
        # Tensile branch (Warren-Spring n=2 using measured sigma_o!)
        sigo = s["sigma_o_Pa"]
        if sigo > 1.0:
            xt = np.linspace(-sigo, 0.0, 60)
            ax.plot(xt, s["tau_ad_Pa"] * np.sqrt(np.maximum(0.0, 1.0 + xt / sigo)),
                    color=col, ls="--", lw=1.8)
            ax.scatter([-sigo], [0.0], color=col, marker="D", s=55, edgecolor="k", zorder=6)
    ax.axvline(0.0, color="k", lw=1.0, ls=":")
    ax.set_xlabel(r"Wall Normal Stress $\sigma_w$ [Pa] (Negative = Measured Pull-Off $-\sigma_o$)")
    ax.set_ylabel(r"Wall Shear Stress $\tau_w$ [Pa]")
    ax.set_title("(a) DEM Wall Yield Loci (WYL) & Direct Pull-Off ($\\diamond$)")
    ax.set_xlim(-280, 2150)
    ax.set_ylim(-20, 1300)
    ax.legend(fontsize=7.2, loc="upper left", framealpha=0.93)

    # Panel (b): Internal Yield Loci (IYL - Peak Incipient & Steady State) + Bulk Tension (-sigma_t,int)
    ax = axes[1]
    for lbl, s, col, mk in palette:
        si = np.array([r["sigma_meas_Pa"] for r in s["iyl_points"]])
        ti_pk = np.array([r["tau_peak_Pa"] for r in s["iyl_points"]])
        ti_ss = np.array([r["tau_ss_Pa"] for r in s["iyl_points"]])
        ax.plot(si, ti_pk, mk, color=col, ms=5.5,
                label=f"{lbl} IYL: $\\varphi_i={s['phi_i_peak_deg']:.1f}^\\circ, c={s['c_peak_Pa']:.0f}$ Pa")
        ax.plot(si, ti_ss, mk, color=col, ms=4.2, mfc="none", alpha=0.65)
        xg = np.linspace(0, 2100, 100)
        ax.plot(xg, s["c_peak_Pa"] + s["mu_i_peak"] * xg, color=col, lw=1.7)
        sigti = s["sigma_t_int_Pa"]
        if sigti > 1.0:
            xt = np.linspace(-sigti, 0.0, 60)
            ax.plot(xt, s["c_peak_Pa"] * np.sqrt(np.maximum(0.0, 1.0 + xt / sigti)),
                    color=col, ls="--", lw=1.8)
            ax.scatter([-sigti], [0.0], color=col, marker="D", s=55, edgecolor="k", zorder=6)
    ax.axvline(0.0, color="k", lw=1.0, ls=":")
    ax.set_xlabel(r"Bulk Normal Stress $\sigma$ [Pa] (Negative = Measured $-\sigma_{t,\mathrm{int}}$)")
    ax.set_ylabel(r"Internal Shear Stress $\tau_{\mathrm{int}}$ [Pa]")
    ax.set_title("(b) DEM Internal Yield Loci (IYL) & Bulk Tension ($\\diamond$)")
    ax.set_xlim(-410, 2150)
    ax.set_ylim(-20, 2350)
    ax.legend(fontsize=7.2, loc="upper left", framealpha=0.93)

    # Panel (c): Direct Pull-Off Bar Comparison (sigma_o vs tau_ad/(2*mu_w) vs sigma_t,int) & Free-Lift Residue
    ax = axes[2]
    cats = ["Set 0\n(Baseline)", "Set 3A\n(General)", "Set 3B\n(Scott Delam.)"]
    x = np.arange(3)
    w = 0.24
    sigo_v = [s0["sigma_o_Pa"], s3a["sigma_o_Pa"], s3b["sigma_o_Pa"]]
    ws_v   = [s0["tau_ad_over_2muw_Pa"], s3a["tau_ad_over_2muw_Pa"], s3b["tau_ad_over_2muw_Pa"]]
    sigti_v = [s0["sigma_t_int_Pa"], s3a["sigma_t_int_Pa"], s3b["sigma_t_int_Pa"]]
    ax.bar(x - w, sigo_v, width=w, color="#1f77b4", edgecolor="k", label=r"Measured Wall $\sigma_o$")
    ax.bar(x,     ws_v,   width=w, color="#ff7f0e", edgecolor="k", label=r"Parabolic $\tau_{\mathrm{ad}}/(2\mu_w)$")
    ax.bar(x + w, sigti_v, width=w, color="#d62728", edgecolor="k", label=r"Measured Bulk $\sigma_{t,\mathrm{int}}$")
    for i, s in enumerate([s0, s3a, s3b]):
        top_y = max(sigo_v[i], ws_v[i], sigti_v[i]) + 10
        ax.text(i, top_y, f"Free-lift residue:\n{s['free_lift_residue_frac']*100:.0f}%",
                ha="center", va="bottom", fontsize=7.4, fontweight="bold",
                color="#78281f" if s["free_lift_residue_frac"] > 0.3 else "#145a32")
    ax.set_xticks(x)
    ax.set_xticklabels(cats, fontsize=8.5)
    ax.set_ylabel("Tensile / Adhesive Stress [Pa]")
    ax.set_title("(c) Wall vs. Bulk Tension & Warren-Spring Check")
    ax.set_ylim(0, max(max(sigo_v), max(ws_v), max(sigti_v)) * 1.32 + 25)
    ax.legend(fontsize=7.3, loc="upper left", framealpha=0.93)

    plt.tight_layout(rect=[0, 0, 1, 0.94])
    out_fig = OUT_ROOT / "fig6_dem_calibration_wyl_iyl.png"
    fig.savefig(out_fig, dpi=180)
    plt.close(fig)
    print(f"Saved {out_fig}")


if __name__ == "__main__":
    p = Path(sys.argv[1]) if len(sys.argv) > 1 else (CAL_DIR / "frozen_calibration_results.json")
    run_blind_predictions(p)
