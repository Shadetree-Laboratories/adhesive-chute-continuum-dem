"""
Step 4B: Generate Publication-Grade Closure Figures (fig10, fig11, fig12)
=========================================================================
Generates and saves to `./03_dem_curvature_and_v3_R150/`:
  1. `fig10_ballistic_backprojection_and_v3_dilation.png`
     (a) R = 0.50 m exact 2D ballistic back-projection validation (eliminating 14.9 deg lag)
     (b) R = 0.50 m unified apples-to-apples lift-off scorecard
     (c) Frozen Step 3 RVE uniaxial tensile stress-strain curves & flexural strain guardrail
     (d) Run-0-only v3 dilatant closure blind validation on Run 3A & Run 3B (rho & h)
  2. `fig11_R050_vs_R150_curvature_control.png`
     (a) Dimensionless velocity collapse v(theta)/sqrt(Rg): R = 0.50 m vs R = 1.50 m vs v2/v3
     (b) R = 1.50 m continuity thickness h(theta) & dilation Delta_rho/rho_0: DEM vs v2 vs v3
     (c) R = 1.50 m wall normal stress sigma_wb(theta) & chordal-peel vs ductile branches
     (d) Head-to-head R = 0.50 m vs R = 1.50 m lift-off scorecard
  3. `fig12_R150_snapshots_cracking_vs_clinging.png`
     Top row: True-aspect physical (x, z) steady-state snapshots at R = 1.50 m
     Bottom row: Unwrapped curvilinear (theta, n) particle-resolved close-ups exposing
                 flexural cracking vs intact plastic wrapping & delamination residue carpet
"""

import json
import math
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT_ROOT = Path(__file__).resolve().parent
P3_ROOT = OUT_ROOT.parent / "02_dem_validation_R050"
CHUTE_R150 = OUT_ROOT / "step3_chutes_R150"

sys.path.insert(0, str(P3_ROOT))
sys.path.insert(0, str(OUT_ROOT))
from step5_postprocess import iter_lammps_dump
from step2_v3_dilatant_model import integrate_chute_v3, G, D90

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.6,
    "axes.titlesize": 9.8,
    "axes.titleweight": "bold",
    "axes.grid": True,
    "grid.alpha": 0.28,
})


def load_last_frame(dump_path: Path):
    last = None
    last_step = None
    for step, hdr, arr in iter_lammps_dump(dump_path):
        last = arr
        last_step = step
    return last_step, last


def make_fig10():
    s1 = json.loads((OUT_ROOT / "step1_r050_unified_liftoff_scores.json").read_text())
    s2 = json.loads((OUT_ROOT / "step2_v3_closure_and_r050_blind_eval.json").read_text())
    v2_sum = json.loads((P3_ROOT / "step3_blind_v2_summary.json").read_text())
    df_eul = pd.read_csv(OUT_ROOT / "step1_r050_eulerian_profiles.csv")
    df_v2 = pd.read_csv(P3_ROOT / "step3_blind_v2_predictions.csv")
    cal = json.loads((P3_ROOT / "step3_calibration" / "frozen_calibration_results.json").read_text())
    closure = s2["dilatant_closure"]
    rve = s2["rve_tensile_properties"]

    fig, axes = plt.subplots(2, 2, figsize=(15.4, 10.4), dpi=180)
    fig.suptitle(
        "Steps 1 & 2 Closure on Existing R = 0.50 m Data: Exact 2D Ballistic Back-Projection, RVE Flexural Guardrail & Run-0-Only v3 Dilation",
        fontsize=11.3, fontweight="bold", y=0.985
    )

    # --- Panel (a): Ballistic Back-Projection Validation on R = 0.50 m ---
    ax = axes[0, 0]
    for rname, col, mk, lbl in [
        ("Run0_Baseline", "#2ca02c", "o", "Run 0 (Lower-Env)"),
        ("Run3A_General", "#1f77b4", "s", "Run 3A (Lower-Env)"),
        ("Run3B_Delam",   "#d62728", "^", "Run 3B (Bulk COM - n0)"),
    ]:
        sub = df_eul[df_eul["run_name"] == rname].sort_values("theta_deg", ascending=False)
        sc = s1[rname]
        if rname == "Run3B_Delam":
            n0 = sc["ballistic_details"]["com"]["n0_mm"]
            n_obs = sub["n_com_m"].values * 1e3 - n0
            pth = np.array(sc["parabola_com"]["th_deg"])
            pn = np.array(sc["parabola_com"]["n_mm"]) - n0
            th_bp = sc["ballistic_com_deg"]
            rmse = sc["ballistic_details"]["com"]["rmse_z_mm"]
        else:
            n0 = sc["ballistic_details"]["lower_env"]["n0_mm"]
            n_obs = sub["n_bot8_m"].values * 1e3 - n0
            pth = np.array(sc["parabola_lower_env"]["th_deg"])
            pn = np.array(sc["parabola_lower_env"]["n_mm"]) - n0
            th_bp = sc["ballistic_lower_env_deg"]
            rmse = sc["ballistic_details"]["lower_env"]["rmse_z_mm"]
        m = (sub["theta_deg"] >= 7.0) & (sub["theta_deg"] <= 46.0)
        ax.plot(sub["theta_deg"][m], n_obs[m], mk, color=col, ms=4.2, alpha=0.88,
                label=f"{lbl}: Back-Proj={th_bp:.2f}° (RMSE={rmse:.2f} mm)")
        okp = (pth >= 6.5) & (pth <= th_bp + 0.3)
        ax.plot(pth[okp], pn[okp], "-", color=col, lw=2.0, alpha=0.9)
        ax.scatter([th_bp], [0.0], color=col, edgecolor="k", s=70, zorder=7, marker="D")

    ax.axhline(3.9, color="#7f8c8d", ls="--", lw=1.2, label=r"Legacy Gap threshold ($1.0\,d_{90} = 3.9$ mm)")
    ax.axhline(0.0, color="k", lw=0.9, ls=":")
    # Annotate Run 0 validation & ballistic lag elimination
    ax.annotate("Run 0 Back-Proj: 37.72°\nvs Force LO: 37.70° (+0.02°!)\nEliminates 14.9° ballistic lag",
                xy=(37.72, 0.3), xytext=(44.8, 12.5), fontsize=7.2, fontweight="bold", color="#145a32",
                arrowprops=dict(arrowstyle="->", color="#145a32", lw=1.2),
                bbox=dict(boxstyle="round,pad=0.28", fc="#eafaf1", ec="#27ae60", alpha=0.95))
    ax.annotate("Legacy Gap LO\n(22.8° = airborne!)",
                xy=(22.83, 3.9), xytext=(22.0, 14.5), fontsize=6.9, color="#7e2f00",
                arrowprops=dict(arrowstyle="->", color="#d35400", lw=1.0),
                bbox=dict(boxstyle="round,pad=0.22", fc="#fef5e7", ec="#d35400", alpha=0.92))
    ax.invert_xaxis()
    ax.set_xlim(46, 6)
    ax.set_ylim(-2.5, 36)
    ax.set_xlabel(r"Convex Angle $\theta$ [deg] (flow $\rightarrow$)")
    ax.set_ylabel(r"Detached Radial Departure $n(\theta) - n_0$ [mm]")
    ax.set_title("(a) Exact 2D Free-Flight Parabola Back-Projection on R = 0.50 m")
    ax.legend(fontsize=7.0, loc="upper left", framealpha=0.94)

    # --- Panel (b): Unified Apples-to-Apples Scorecard on R = 0.50 m ---
    ax = axes[0, 1]
    cats = ["Run 0\n(Zero Adh.)", "Run 3A\n(General)", "Run 3B\n(Delam.)", "Run 3C\n(Walled 150mm)"]
    x = np.arange(4)
    w = 0.17
    v2_lo = [s1[r]["v2_blind_theta_lo_deg"] for r in ["Run0_Baseline", "Run3A_General", "Run3B_Delam", "Run3C_Walled"]]
    f_lo  = [s1[r]["force_lo_ens_deg"] for r in ["Run0_Baseline", "Run3A_General", "Run3B_Delam", "Run3C_Walled"]]
    bp_lo = [
        s1["Run0_Baseline"]["ballistic_lower_env_deg"],
        s1["Run3A_General"]["ballistic_lower_env_deg"],
        s1["Run3B_Delam"]["ballistic_com_deg"],
        np.nan,  # Run 3C flagged ff_ok=False (leading-head transient)
    ]
    dl_lo = [
        np.nan,
        np.nan,
        s1["Run3B_Delam"]["delamination_split"]["theta_delam_shear_split_deg"],
        s1["Run3C_Walled"]["delamination_split"]["theta_delam_shear_split_deg"],
    ]
    lg_lo = [s1[r]["legacy_geom_gap_lo_deg"] for r in ["Run0_Baseline", "Run3A_General", "Run3B_Delam", "Run3C_Walled"]]

    ax.bar(x - 2*w, v2_lo, width=w, color="#1f77b4", edgecolor="k", label="Blind v2/v3 Ductile LO")
    ax.bar(x - 1*w, f_lo,  width=w, color="#2ca02c", edgecolor="k", label="DEM Force LO (<10 Pa)")
    ax.bar(x + 0*w, np.nan_to_num(bp_lo, nan=0.0), width=w, color="#9467bd", edgecolor="k", label="Ballistic Back-Proj Bulk LO")
    ax.bar(x + 1*w, np.nan_to_num(dl_lo, nan=0.0), width=w, color="#d62728", edgecolor="k", label=r"Delam. Shear Split ($K_{\mathrm{delam}}<0.85$)")
    ax.bar(x + 2*w, lg_lo, width=w, color="#ffbb78", edgecolor="#a04000", hatch="//", label="Legacy Gap LO (ballistic-lagged)")

    # Overlay v3 chordal-peel marker on Run 3A and No-Delam sigma_o marker on Run 3B
    ax.plot([1 - 2.4*w, 1 + 2.4*w], [30.21, 30.21], color="#1f77b4", ls="--", lw=1.8, label="v3 Chordal-Peel (3A: 30.2°)")
    ax.plot([2 - 2.4*w, 2 + 2.4*w], [20.19, 20.19], color="#7f8c8d", ls=":", lw=1.8, label=r"No-Delam $\sigma_o$ Ref (3B: 20.2°)")

    for i in range(4):
        ax.text(i - 2*w, v2_lo[i] + 0.7, f"{v2_lo[i]:.1f}°", ha="center", fontsize=6.2, fontweight="bold", color="#1b4f72",
                bbox=dict(boxstyle="round,pad=0.06", fc="white", ec="none", alpha=0.75))
        ax.text(i - 1*w, f_lo[i] + 0.7, f"{f_lo[i]:.1f}°", ha="center", fontsize=6.2, fontweight="bold", color="#145a32",
                bbox=dict(boxstyle="round,pad=0.06", fc="white", ec="none", alpha=0.75))
        if not np.isnan(bp_lo[i]):
            ax.text(i, bp_lo[i] + 0.7, f"{bp_lo[i]:.1f}°", ha="center", fontsize=6.2, fontweight="bold", color="#4a235a",
                    bbox=dict(boxstyle="round,pad=0.06", fc="white", ec="none", alpha=0.75))
        else:
            ax.text(i, 2.2, "N/A\n(trans.)", ha="center", fontsize=5.2, color="#4a235a",
                    bbox=dict(boxstyle="round,pad=0.08", fc="white", ec="none", alpha=0.82))
        if not np.isnan(dl_lo[i]):
            ax.text(i + 1*w, dl_lo[i] + 0.7, f"{dl_lo[i]:.1f}°", ha="center", fontsize=6.2, fontweight="bold", color="#78281f",
                    bbox=dict(boxstyle="round,pad=0.06", fc="white", ec="none", alpha=0.75))
        ax.text(i + 2*w, lg_lo[i] + 0.7, f"{lg_lo[i]:.1f}°", ha="center", fontsize=6.0, color="#873600",
                bbox=dict(boxstyle="round,pad=0.06", fc="white", ec="none", alpha=0.75))

    ax.set_xticks(x)
    ax.set_xticklabels(cats, fontsize=8.4)
    ax.set_ylabel(r"Lift-Off / Split Angle $\theta$ [deg]")
    ax.set_title("(b) Unified Apples-to-Apples Re-Scoring on R = 0.50 m")
    ax.set_ylim(0, 52)
    ax.legend(fontsize=6.3, ncol=2, loc="upper right", framealpha=0.94)

    # --- Panel (c): Frozen Step 3 RVE Uniaxial Tensile Stress-Strain Curves & Flexural Guardrail ---
    ax = axes[1, 0]
    for tag, col, lbl in [
        ("Set3A_General", "#1f77b4", r"Set 3A RVE ($\sigma_{t,\mathrm{int}}=365$ Pa, brittle)"),
        ("Set3B_Delam",   "#d62728", r"Set 3B RVE ($\sigma_{t,\mathrm{int}}=54$ Pa, ductile plateau)"),
    ]:
        e_arr = np.array(rve[tag]["curve_eps_tens_pct"])
        s_arr = np.array(rve[tag]["curve_sig_z_Pa"])
        m = (e_arr >= -0.2) & (e_arr <= 5.5)
        ax.plot(e_arr[m], s_arr[m], "-", color=col, lw=2.3, label=lbl)
        epk = rve[tag]["eps_frac_peak"] * 100.0
        e50 = rve[tag]["eps_frac_50"] * 100.0
        spk = rve[tag]["sigma_t_peak_Pa"]
        ax.scatter([epk], [spk], color=col, edgecolor="k", s=55, zorder=6)
        ax.scatter([e50], [0.5 * spk], color=col, edgecolor="k", marker="s", s=45, zorder=6)
        ax.annotate(f"$\\varepsilon_{{\\mathrm{{pk}}}}={epk:.2f}\\%$\n$\\varepsilon_{{50}}={e50:.2f}\\%$",
                    xy=(epk, spk), xytext=(epk + (0.45 if "3A" in tag else 0.75), spk + (-35 if "3A" in tag else 45)),
                    fontsize=7.2, fontweight="bold", color=col,
                    arrowprops=dict(arrowstyle="->", color=col, lw=1.0),
                    bbox=dict(boxstyle="round,pad=0.22", fc="white", ec=col, alpha=0.92))

    ax.axvline(4.50, color="#c0392b", ls="--", lw=2.0, label=r"$R=0.50$ m: $\varepsilon_{\mathrm{bend}} = h_0/(2R) = 4.50\%$")
    ax.axvline(1.50, color="#27ae60", ls="-.", lw=2.0, label=r"$R=1.50$ m: $\varepsilon_{\mathrm{bend}} = h_0/(2R) = 1.50\%$")
    ax.axvspan(1.206, 5.5, color="#f5b7b1", alpha=0.14, label=r"Set 3A post-50% brittle fracture zone ($\varepsilon > 1.21\%$)")
    ax.axhline(0.0, color="k", lw=0.8, ls=":")
    ax.set_xlim(0.0, 5.2)
    ax.set_ylim(-25, 420)
    ax.set_xlabel(r"Pure Uniaxial Tensile Strain $\varepsilon - \varepsilon_0$ [%] (Frozen Step 3 RVE)")
    ax.set_ylabel(r"Bulk Tensile Stress $\sigma_{zz}$ [Pa]")
    ax.set_title(r"(c) Flexural-Ductility Guardrail: RVE Fracture Strain vs. $\varepsilon_{\mathrm{bend}} = h_0/(2R)$")
    ax.legend(fontsize=6.8, loc="upper right", framealpha=0.94)

    # --- Panel (d): Run-0-Only v3 Dilatant Closure Blind Check on R = 0.50 m ---
    ax = axes[1, 1]
    ax2 = ax.twinx()
    B_PER = 1.0e6
    for rname, ckey, col, mk, fz, th_cut in [
        ("Run0_Baseline", "Set0_Baseline", "#2ca02c", "o", True,  39.5),
        ("Run3A_General", "Set3A_General", "#1f77b4", "s", False, 34.5),
        ("Run3B_Delam",   "Set3B_Delam",   "#d62728", "^", False, 26.5),
    ]:
        s = cal[ckey]
        rho0 = s["rho_DEM_kgm3"]
        Qm = rho0 * B_PER * 0.045 * 1.20
        res_v3 = integrate_chute_v3(
            "convex", (60.0, 5.0), 0.50, 0.0, 1.20, rho0, B_PER, Qm, s["mu_w"], 0.50,
            0.0 if fz else s["tau_ad_Pa"], closure, closure_mode="powerlaw",
            sigma_o=0.0 if fz else s["sigma_o_Pa"], phi_i_deg=s["phi_i_peak_deg"],
            c_bulk=0.0 if fz else s["c_peak_Pa"], sigma_t_int=0.0 if fz else s["sigma_t_int_Pa"],
            cap_scott=True, tensile_n=2.0, d90=D90, n_eval=250
        )
        res_v2 = integrate_chute_v3(
            "convex", (60.0, 5.0), 0.50, 0.0, 1.20, rho0, B_PER, Qm, s["mu_w"], 0.50,
            0.0 if fz else s["tau_ad_Pa"], closure, closure_mode="incompressible",
            sigma_o=0.0 if fz else s["sigma_o_Pa"], phi_i_deg=s["phi_i_peak_deg"],
            c_bulk=0.0 if fz else s["c_peak_Pa"], sigma_t_int=0.0 if fz else s["sigma_t_int_Pa"],
            cap_scott=True, tensile_n=2.0, d90=D90, n_eval=250
        )
        sub = df_eul[(df_eul["run_name"] == rname) & (df_eul["theta_deg"] >= th_cut) & (df_eul["theta_deg"] <= 58.0)]
        tag = rname.split("_")[0]
        ax.plot(sub["theta_deg"], sub["rho_mean"], mk, color=col, ms=4.2, alpha=0.88,
                label=f"DEM $\\rho$ {tag} ({'Fit' if tag=='Run0' else 'BLIND'})")
        ax.plot(res_v3["coord"], res_v3["rho"], "-", color=col, lw=2.1, label=f"v3 $\\rho$ {tag}")
        ax2.plot(sub["theta_deg"], sub["h_mm"], mk, mfc="none", color=col, ms=4.4, alpha=0.75)
        ax2.plot(res_v3["coord"], res_v3["h"] * 1e3, "--", color=col, lw=1.4, alpha=0.8)
        if tag in ("Run0", "Run3B"):
            ax2.plot(res_v2["coord"], res_v2["h"] * 1e3, ":", color=col, lw=1.3, alpha=0.65)

    ax.axhline(2045.0, color="#7f8c8d", ls=":", lw=1.0, label="v2 constant $\\rho_0$")
    ax.invert_xaxis()
    ax.set_xlim(59, 24)
    ax.set_ylim(1380, 2220)
    ax2.set_ylim(25, 55)
    ax2.grid(False)
    ax.set_xlabel(r"Convex Angle $\theta$ [deg] (flow $\rightarrow$)")
    ax.set_ylabel(r"Mean Bulk Density $\bar{\rho}(\theta)$ [kg/m$^3$] (solid / filled)")
    ax2.set_ylabel(r"Stream Thickness $h(\theta)$ [mm] (dashed v3 / dotted v2 / open)", color="#566573")
    ax.set_title("(d) Run-0-Only v3 Dilatant Closure: Blind Density & Thickness Check")
    ev = s2["r050_blind_evaluation"]
    box_txt = (
        f"Power-law (Run 0 only, $R^2=0.9987$):\n"
        f"  $\\rho = \\rho_0 / (1 + 0.310\\,u^{{1.368}})$\n"
        f"$\\rho$ RMSE (v2 $\\rightarrow$ v3 BLIND):\n"
        f"  Run 0 : {ev['Run0_Baseline']['rho_rmse_v2_kgm3']:.0f} $\\rightarrow$ {ev['Run0_Baseline']['rho_rmse_v3_kgm3']:.1f} kg/m$^3$\n"
        f"  Run 3A: {ev['Run3A_General']['rho_rmse_v2_kgm3']:.0f} $\\rightarrow$ {ev['Run3A_General']['rho_rmse_v3_kgm3']:.1f} kg/m$^3$\n"
        f"  Run 3B: {ev['Run3B_Delam']['rho_rmse_v2_kgm3']:.0f} $\\rightarrow$ {ev['Run3B_Delam']['rho_rmse_v3_kgm3']:.1f} kg/m$^3$"
    )
    ax.text(0.02, 0.03, box_txt, transform=ax.transAxes, fontsize=6.7, va="bottom", ha="left",
            bbox=dict(boxstyle="round,pad=0.28", fc="white", ec="#7f8c8d", alpha=0.94))
    ax.legend(fontsize=6.4, ncol=2, loc="upper right", framealpha=0.94)

    plt.tight_layout(rect=[0, 0, 1, 0.956])
    out_p = OUT_ROOT / "fig10_ballistic_backprojection_and_v3_dilation.png"
    fig.savefig(out_p, dpi=180)
    plt.close(fig)
    print(f"Saved {out_p}")


def make_fig11():
    s1 = json.loads((OUT_ROOT / "step1_r050_unified_liftoff_scores.json").read_text())
    m150 = json.loads((OUT_ROOT / "step4_r150_unified_metrics.json").read_text())
    v3_sum = json.loads((OUT_ROOT / "step3b_blind_v3_summary.json").read_text())
    df_r050 = pd.read_csv(OUT_ROOT / "step1_r050_eulerian_profiles.csv")
    df_r150 = pd.read_csv(OUT_ROOT / "step4_r150_profiles.csv")
    df_pred = pd.read_csv(OUT_ROOT / "step3b_blind_v3_predictions.csv")

    fig, axes = plt.subplots(2, 2, figsize=(15.6, 10.5), dpi=180)
    fig.suptitle(
        "Controlled Curvature Experiment: R = 0.50 m (h0/R = 0.09) vs. R = 1.50 m (h0/R = 0.03, Exact Fr_R0 = 0.2936, Zero Re-Calibration)",
        fontsize=11.3, fontweight="bold", y=0.985
    )

    # --- Panel (a): Dimensionless Velocity v(theta)/sqrt(Rg) Collapse ---
    ax = axes[0, 0]
    for r050_n, r150_n, pkey, col, mk, lbl in [
        ("Run0_Baseline", "Run0_R150",  "Run0_R150_v3_powerlaw",  "#2ca02c", "o", "Run 0"),
        ("Run3A_General", "Run3A_R150", "Run3A_R150_v3_ductile",  "#1f77b4", "s", "Run 3A"),
        ("Run3B_Delam",   "Run3B_R150", "Run3B_R150_v3_delam",    "#d62728", "^", "Run 3B"),
    ]:
        sub_p = df_pred[df_pred["case_id"] == pkey]
        ax.plot(sub_p["theta_deg"], sub_p["v_over_sqrtRg"], "-", color=col, lw=2.3, alpha=0.88,
                label=f"Blind v2/v3 {lbl}")
        lo_p = sub_p[sub_p["is_liftoff_point"]]
        if len(lo_p):
            ax.scatter(lo_p["theta_deg"], lo_p["v_over_sqrtRg"], color=col, edgecolor="k", s=55, zorder=7)

        d50 = df_r050[(df_r050["run_name"] == r050_n) & (df_r050["theta_deg"] >= 22.0) & (df_r050["theta_deg"] <= 59.0)]
        d15 = df_r150[(df_r150["run_name"] == r150_n) & (df_r150["theta_deg"] >= 20.0) & (df_r150["theta_deg"] <= 59.0)]
        ax.plot(d50["theta_deg"], d50["v_mean"] / math.sqrt(0.50 * G), mk, mfc="none", color=col, ms=4.5, alpha=0.65,
                label=f"DEM R=0.50m {lbl}")
        ax.plot(d15["theta_deg"], d15["v_mean"] / math.sqrt(1.50 * G), mk, color=col, ms=4.6, alpha=0.92,
                label=f"DEM R=1.50m {lbl}")

    ax.annotate("Cutting h0/R 3x rescues\nRun 3A upper-arc drag!\n(v RMSE = 0.027 m/s = 0.7%)",
                xy=(44.75, 2.14 / math.sqrt(1.50 * G)), xytext=(56.5, 0.85), fontsize=7.2, fontweight="bold", color="#1b4f72",
                arrowprops=dict(arrowstyle="->", color="#1f77b4", lw=1.2),
                bbox=dict(boxstyle="round,pad=0.26", fc="#ebf5fb", ec="#1f77b4", alpha=0.95))
    ax.invert_xaxis()
    ax.set_xlim(60, 18)
    ax.set_ylim(0.50, 1.12)
    ax.set_xlabel(r"Convex Angle $\theta$ [deg] (flow $\rightarrow$)")
    ax.set_ylabel(r"Dimensionless Velocity $v(\theta)/\sqrt{R g}$ [-]")
    ax.set_title(r"(a) Exact Froude Collapse $v(\theta)/\sqrt{Rg}$: $R=0.50$ m (open) vs. $R=1.50$ m (filled)")
    ax.legend(fontsize=6.3, ncol=3, loc="upper left", framealpha=0.94)

    # --- Panel (b): R = 1.50 m Thickness h(theta) & Dilation vs Blind v2 / v3 ---
    ax = axes[0, 1]
    ax2 = ax.twinx()
    for r150_n, p_v2, p_v3, p_v3i, col, mk, lbl, th_cut in [
        ("Run0_R150",  "Run0_R150_v2",          "Run0_R150_v3_powerlaw", "Run0_R150_v3_inertial",  "#2ca02c", "o", "Run 0",  37.5),
        ("Run3A_R150", "Run3A_R150_v2_ductile", "Run3A_R150_v3_ductile", "Run3A_R150_v3_inertial", "#1f77b4", "s", "Run 3A", 28.0),
        ("Run3B_R150", "Run3B_R150_v2_delam",   "Run3B_R150_v3_delam",   "Run3B_R150_v3_inertial", "#d62728", "^", "Run 3B", 23.0),
    ]:
        d15 = df_r150[(df_r150["run_name"] == r150_n) & (df_r150["theta_deg"] >= th_cut) & (df_r150["theta_deg"] <= 59.0)]
        sp2 = df_pred[df_pred["case_id"] == p_v2]
        sp3 = df_pred[df_pred["case_id"] == p_v3]
        ax.errorbar(d15["theta_deg"], d15["h_mm"], yerr=d15["h_mm_sd"], fmt=mk, color=col, ms=4.2, capsize=2, lw=1.0,
                    label=f"DEM $h$ {lbl}")
        ax.plot(sp3["theta_deg"], sp3["h_mm"], "-", color=col, lw=2.1, label=f"v3 Blind $h$ {lbl}")
        ax.plot(sp2["theta_deg"], sp2["h_mm"], ":", color=col, lw=1.5, alpha=0.7)
        rho0_e = m150[r150_n]["rho_mean_entry_kgm3"]
        dil = 100.0 * (d15["rho_mean"] - rho0_e) / rho0_e
        ax2.plot(d15["theta_deg"], dil, "-.", color=col, lw=1.5, alpha=0.75)

    ax.axhline(10.0 * D90 * 1e3, color="#566573", ls="--", lw=1.0, label=r"$10\,d_{90}=39$ mm")
    ax2.axhline(-21.9, color="#2ca02c", ls=":", lw=1.0, alpha=0.7)
    ax2.text(58.5, -24.0, "R=0.50m Run0 dil (-21.9%)", fontsize=6.4, color="#145a32")
    ax.invert_xaxis()
    ax.set_xlim(60, 20)
    ax.set_ylim(26, 54)
    ax2.set_ylim(-38, 12)
    ax2.grid(False)
    ax.set_xlabel(r"Convex Angle $\theta$ [deg] (flow $\rightarrow$)")
    ax.set_ylabel(r"Stream Thickness $h(\theta)$ [mm] (solid v3, dotted v2)")
    ax2.set_ylabel(r"Dilation $\Delta\bar{\rho}/\bar{\rho}_0$ [%] (dash-dot)", color="#566573")
    ax.set_title("(b) R = 1.50 m Thickness $h(\\theta)$ & Scale-Invariant Dilation vs. Blind v2/v3")
    h_box = (
        f"R = 1.50 m Blind $h$ RMSE (v2 $\\rightarrow$ v3):\n"
        f"  Run 0 : {m150['Run0_R150']['blind_eval_attached']['h_rmse_v2_mm']:.2f} $\\rightarrow$ {m150['Run0_R150']['blind_eval_attached']['h_rmse_v3_powerlaw_mm']:.2f} mm (dil -21.3%)\n"
        f"  Run 3A: {m150['Run3A_R150']['blind_eval_attached']['h_rmse_v2_mm']:.2f} $\\rightarrow$ {m150['Run3A_R150']['blind_eval_attached']['h_rmse_v3_powerlaw_mm']:.2f} mm (dil -19.4%)\n"
        f"  Run 3B: {m150['Run3B_R150']['blind_eval_attached']['h_rmse_v2_mm']:.2f} $\\rightarrow$ {m150['Run3B_R150']['blind_eval_attached']['h_rmse_v3_powerlaw_mm']:.2f} mm (dil -27.8%)"
    )
    ax.text(0.02, 0.03, h_box, transform=ax.transAxes, fontsize=6.7, va="bottom", ha="left",
            bbox=dict(boxstyle="round,pad=0.26", fc="white", ec="#7f8c8d", alpha=0.94))
    ax.legend(fontsize=6.4, ncol=2, loc="upper right", framealpha=0.94)

    # --- Panel (c): R = 1.50 m Direct Wall Normal Stress sigma_wb(theta) ---
    ax = axes[1, 0]
    ax.axhline(0.0, color="k", lw=1.2, ls=":")
    for r150_n, p_v3, col, mk, lbl in [
        ("Run0_R150",  "Run0_R150_v3_powerlaw", "#2ca02c", "o", "Run 0 (R=1.50m)"),
        ("Run3A_R150", "Run3A_R150_v3_ductile", "#1f77b4", "s", "Run 3A (R=1.50m)"),
        ("Run3B_R150", "Run3B_R150_v3_delam",   "#d62728", "^", "Run 3B (R=1.50m)"),
    ]:
        d15 = df_r150[(df_r150["run_name"] == r150_n) & (df_r150["theta_deg"] >= 14.0) & (df_r150["theta_deg"] <= 59.0)]
        sp3 = df_pred[df_pred["case_id"] == p_v3]
        ax.errorbar(d15["theta_deg"], d15["sigma_wb"], yerr=d15["sigma_wb_sd"], fmt=mk, color=col,
                    ms=4.0, capsize=2, lw=1.0, alpha=0.88, label=f"DEM $\\sigma_{{w,b}}$ {lbl}")
        ax.plot(sp3["theta_deg"], sp3["sigma_wb_Pa"], "-", color=col, lw=2.1, alpha=0.85,
                label=f"v3 Blind {lbl.split()[0]} {lbl.split()[1]}")

    # Highlight Run 3A chordal-peel cutoff at sigma_wb = 0 (30.21 deg)
    ax.axvline(30.21, color="#1f77b4", ls="--", lw=1.4, label="v3 3A Chordal-Peel (30.2°)")
    ax.annotate("Run 3A_R150: min $\\bar{\\sigma}_{w,b} = -0.6$ Pa\n(NO $-143$ Pa tensile clinging;\npeels right at 28.9°–30.2°!)",
                xy=(28.91, 10.0), xytext=(29.5, -138.0), fontsize=7.0, fontweight="bold", color="#1b4f72",
                arrowprops=dict(arrowstyle="->", color="#1f77b4", lw=1.1),
                bbox=dict(boxstyle="round,pad=0.25", fc="#ebf5fb", ec="#1f77b4", alpha=0.94))
    ax.invert_xaxis()
    ax.set_xlim(60, 14)
    ax.set_ylim(-165, 530)
    ax.set_xlabel(r"Convex Angle $\theta$ [deg] (flow $\rightarrow$)")
    ax.set_ylabel(r"Bottom-Wall Normal Stress $\sigma_{w,b}(\theta)$ [Pa] (<0 = Tension)")
    ax.set_title(r"(c) R = 1.50 m Direct Wall Normal Stress $\sigma_{w,b}(\theta)$: Compressive Recovery vs. Tensile Peel")
    ax.legend(fontsize=6.5, ncol=2, loc="upper right", framealpha=0.94)

    # --- Panel (d): Master R = 0.50 m vs R = 1.50 m Lift-Off Scorecard ---
    ax = axes[1, 1]
    cats = ["Run 0\n(Zero Adh.)", "Run 3A\n(General)", "Run 3B\n(Delam.)"]
    x = np.arange(3)
    w = 0.145
    v3_duct = [39.51, 24.07, 26.32]
    f_050   = [s1["Run0_Baseline"]["force_lo_ens_deg"], s1["Run3A_General"]["force_lo_ens_deg"], s1["Run3B_Delam"]["force_lo_ens_deg"]]
    bp_050  = [s1["Run0_Baseline"]["ballistic_lower_env_deg"], s1["Run3A_General"]["ballistic_lower_env_deg"], s1["Run3B_Delam"]["ballistic_com_deg"]]
    f_150   = [m150["Run0_R150"]["force_lo_comp10_deg"], m150["Run3A_R150"]["force_lo_comp10_deg"], m150["Run3B_R150"]["force_lo_comp10_deg"]]
    bp_150  = [m150["Run0_R150"]["ballistic_lower_env_deg"], m150["Run3A_R150"]["ballistic_lower_env_deg"], m150["Run3B_R150"]["ballistic_com_deg"]]

    ax.bar(x - 2.0*w, v3_duct, width=w, color="#1f77b4", edgecolor="k", label="Blind v2/v3 Ductile")
    ax.bar(x - 1.0*w, f_050,   width=w, color="#98df8a", edgecolor="#145a32", hatch="//", label="R=0.50m Force LO")
    ax.bar(x + 0.0*w, bp_050,  width=w, color="#c5b0d5", edgecolor="#4a235a", hatch="//", label="R=0.50m Ballistic Bulk LO")
    ax.bar(x + 1.0*w, f_150,   width=w, color="#2ca02c", edgecolor="k", label="R=1.50m Force LO")
    ax.bar(x + 2.0*w, bp_150,  width=w, color="#9467bd", edgecolor="k", label="R=1.50m Ballistic Bulk LO")

    # Overlay v3 chordal-peel line on Run 3A and No-Delam sigma_o line on Run 3B
    ax.plot([1 - 2.5*w, 1 + 2.5*w], [30.21, 30.21], color="#e67e22", ls="--", lw=2.2, zorder=4, label="v3 3A Chordal-Peel (30.2°)")
    ax.plot([2 - 2.5*w, 2 + 2.5*w], [20.19, 20.19], color="#7f8c8d", ls=":", lw=2.0, zorder=4, label=r"3B No-Delam $\sigma_o$ (20.2°)")

    for i in range(3):
        for off, val, col_t in [
            (-2.0*w, v3_duct[i], "#1b4f72"),
            (-1.0*w, f_050[i],   "#145a32"),
            ( 0.0*w, bp_050[i],  "#4a235a"),
            (+1.0*w, f_150[i],   "#0b3d0b"),
            (+2.0*w, bp_150[i],  "#3b1254"),
        ]:
            # Place 28.9 deg inside bar top if orange 30.2 line sits immediately above it
            if i == 1 and abs(off - 1.0*w) < 1e-6:
                ax.text(i + off, val - 2.2, f"{val:.1f}°", ha="center", fontsize=6.1, fontweight="bold", color="white", zorder=6)
            else:
                ax.text(i + off, val + 0.7, f"{val:.1f}°", ha="center", fontsize=6.1, fontweight="bold", color=col_t, zorder=6,
                        bbox=dict(boxstyle="round,pad=0.06", fc="white", ec="none", alpha=0.80))

    ax.set_xticks(x)
    ax.set_xticklabels(cats, fontsize=8.8)
    ax.set_ylabel(r"Lift-Off Angle $\theta_{\mathrm{lo}}$ [deg] (Lower = Longer Clinging)")
    ax.set_title("(d) Master Curvature-Control Scorecard: R = 0.50 m vs. R = 1.50 m")
    ax.set_ylim(0, 52)
    ax.legend(fontsize=6.3, ncol=2, loc="upper right", framealpha=0.94)

    plt.tight_layout(rect=[0, 0, 1, 0.956])
    out_p = OUT_ROOT / "fig11_R050_vs_R150_curvature_control.png"
    fig.savefig(out_p, dpi=180)
    plt.close(fig)
    print(f"Saved {out_p}")


def make_fig12():
    m150 = json.loads((OUT_ROOT / "step4_r150_unified_metrics.json").read_text())
    R = 1.50
    panels = [
        ("Run0_R150",  "(a) Run 0_R150: Zero-Adhesion Control",       39.51, None,  m150["Run0_R150"]["force_lo_comp10_deg"],  m150["Run0_R150"]["ballistic_lower_env_deg"]),
        ("Run3A_R150", "(b) Run 3A_R150: General (h0/R = 0.03 Test)", 24.07, 30.21, m150["Run3A_R150"]["force_lo_comp10_deg"], m150["Run3A_R150"]["ballistic_lower_env_deg"]),
        ("Run3B_R150", "(c) Run 3B_R150: Scott Delamination Control", 26.32, None,  m150["Run3B_R150"]["force_lo_comp10_deg"], m150["Run3B_R150"]["ballistic_com_deg"]),
    ]

    fig, axes = plt.subplots(2, 3, figsize=(16.5, 9.2), dpi=180,
                             gridspec_kw={"height_ratios": [1.15, 0.95]})
    fig.suptitle(
        "Step 3 Industrial-Curvature 3D DEM Steady-State Snapshots (R = 1.50 m, h0/R = 0.030, v0 = 2.08 m/s): Physical (x, z) & Unwrapped (theta, n) Views",
        fontsize=11.3, fontweight="bold", y=0.985
    )

    th_arc = np.linspace(np.deg2rad(8), np.deg2rad(64), 250)
    xc_arc, zc_arc = R * np.cos(th_arc), R * np.sin(th_arc)

    sc_ref = None
    for col_i, (rname, title, v3_lo, peel_lo, f_lo, bp_lo) in enumerate(panels):
        step, arr = load_last_frame(CHUTE_R150 / rname / f"dump_{rname}.lammpstrj")
        x, z = arr[:, 2], arr[:, 4]
        vx, vz = arr[:, 5], arr[:, 7]
        fc1, fcx, fcz = arr[:, 8], arr[:, 9], arr[:, 11]
        vmag = np.sqrt(vx**2 + vz**2)
        r = np.sqrt(x**2 + z**2)
        n_mm = (r - R) * 1e3
        th_deg = np.rad2deg(np.arctan2(z, x))
        th_r = np.deg2rad(th_deg)
        fn_w = np.where(fc1 > 0.5, fcx * np.cos(th_r) + fcz * np.sin(th_r), 0.0)
        tens = (fc1 > 0.5) & (fn_w < -1e-4)

        # --- Top row: true-aspect physical (x, z) ---
        ax = axes[0, col_i]
        m_xz = (x >= 0.60) & (x <= 1.72) & (z >= 0.24) & (z <= 1.44)
        ax.fill(np.append(xc_arc, 0.60), np.append(zc_arc, 0.24), color="#e5e8e8", zorder=1)
        ax.plot(xc_arc, zc_arc, "k-", lw=2.2, zorder=3)
        sc_ref = ax.scatter(x[m_xz], z[m_xz], c=vmag[m_xz], cmap="viridis", vmin=1.6, vmax=4.6,
                            s=1.4, alpha=0.88, edgecolors="none", zorder=2)
        if np.any(m_xz & tens):
            ax.scatter(x[m_xz & tens], z[m_xz & tens], color="#e74c3c", s=4.0, alpha=0.95, zorder=4,
                       label="Tensile wall contact ($f_n<0$)")

        # Draw radial angle markers
        markers = [
            (v3_lo, "#1f77b4", "--", f"v3 Ductile ({v3_lo:.1f}°)"),
            (f_lo,  "#27ae60", ":",  f"DEM Force ({f_lo:.1f}°)"),
            (bp_lo, "#9467bd", "-",  f"DEM Ballistic ({bp_lo:.1f}°)"),
        ]
        if peel_lo is not None:
            markers.insert(1, (peel_lo, "#e67e22", "-.", f"v3 Peel ({peel_lo:.1f}°)"))
        for th_v, col_m, ls, lbl in markers:
            if th_v is not None:
                tr = math.radians(th_v)
                ax.plot([1.40 * math.cos(tr), 1.66 * math.cos(tr)],
                        [1.40 * math.sin(tr), 1.66 * math.sin(tr)],
                        color=col_m, ls=ls, lw=1.8, zorder=5, label=lbl)

        mm = m150[rname]
        ax.text(0.03, 0.04,
                f"Step {step} | $c_{{\\mathrm{{ncon}}}}={mm['c_ncon_mean']:.0f}$ ($c_{{\\mathrm{{ntens}}}}={mm['c_ntens_mean']:.0f}$)\n"
                f"Min $\\bar{{\\sigma}}_{{w,b}} = {mm['min_sigma_wb_Pa']:.1f}$ Pa | Residue: {mm['residue_mass_frac_downstream']*100:.2f}% ({mm['residue_equiv_thickness_mm']:.2f} mm)",
                transform=ax.transAxes, fontsize=6.9, va="bottom", ha="left",
                bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#7f8c8d", alpha=0.93), zorder=6)
        ax.set_aspect("equal")
        ax.set_xlim(0.66, 1.68)
        ax.set_ylim(0.26, 1.40)
        ax.set_xlabel("x [m]")
        ax.set_ylabel("z [m]")
        ax.set_title(title)
        ax.legend(fontsize=6.3, loc="upper right", framealpha=0.93)

        # --- Bottom row: unwrapped curvilinear (theta, n) particle-resolved close-up! ---
        axb = axes[1, col_i]
        m_un = (th_deg >= 12.0) & (th_deg <= 60.0) & (n_mm >= -2.0) & (n_mm <= 90.0)
        axb.scatter(th_deg[m_un], n_mm[m_un], c=vmag[m_un], cmap="viridis", vmin=1.6, vmax=4.6,
                    s=1.8, alpha=0.88, edgecolors="none", zorder=2)
        if np.any(m_un & tens):
            axb.scatter(th_deg[m_un & tens], n_mm[m_un & tens], color="#e74c3c", s=4.5, alpha=0.95, zorder=4)
        axb.axhline(0.0, color="k", lw=2.0, zorder=3)
        axb.axhline(45.0, color="#7f8c8d", ls=":", lw=0.9, zorder=1)
        for th_v, col_m, ls, _ in markers:
            if th_v is not None:
                axb.axvline(th_v, color=col_m, ls=ls, lw=1.6, zorder=5)
        axb.invert_xaxis()
        axb.set_xlim(60, 12)
        axb.set_ylim(-2, 88)
        axb.set_xlabel(r"Convex Angle $\theta$ [deg] (flow $\rightarrow$, unwrapped arc $1.26$ m)")
        axb.set_ylabel(r"Radial Elevation $n = r - R$ [mm]")
        sub_ttl = [
            "(d) Run 0_R150 Unwrapped: Smooth Tangent Lift-Off",
            "(e) Run 3A_R150 Unwrapped: Flexural Slab Cracks & Peel",
            "(f) Run 3B_R150 Unwrapped: Plastic Wrap & Residue",
        ][col_i]
        axb.set_title(sub_ttl)

    fig.subplots_adjust(left=0.045, right=0.915, top=0.915, bottom=0.07, wspace=0.19, hspace=0.26)
    cax = fig.add_axes([0.93, 0.12, 0.015, 0.76])
    cbar = fig.colorbar(sc_ref, cax=cax)
    cbar.set_label("Particle Speed |v| [m/s]")
    out_p = OUT_ROOT / "fig12_R150_snapshots_cracking_vs_clinging.png"
    fig.savefig(out_p, dpi=180)
    plt.close(fig)
    print(f"Saved {out_p}")


if __name__ == "__main__":
    make_fig10()
    make_fig11()
    make_fig12()
