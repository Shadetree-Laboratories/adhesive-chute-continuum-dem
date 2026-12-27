"""
Step 4A: Objective Unified Post-Processing of R = 1.50 m Industrial-Curvature DEM Suite
=======================================================================================
Uses the EXACT same Step 1 Eulerian + Ballistic Back-Projection + Internal-Delamination
Kinematic Split detectors on `Run0_R150`, `Run3A_R150`, and `Run3B_R150`, and compares
directly against the frozen blind predictions in `step3b_blind_v3_summary.json` and
`step3b_blind_v3_predictions.csv`, plus head-to-head comparison against `R = 0.50 m`!
"""

import json
import math
import sys
from pathlib import Path
import numpy as np
import pandas as pd

OUT_ROOT = Path(__file__).resolve().parent
CHUTE_R150 = OUT_ROOT / "step3_chutes_R150"
P3_ROOT = OUT_ROOT.parent / "02_dem_validation_R050"

sys.path.insert(0, str(OUT_ROOT))
from step1_ballistic_and_delam_detectors import (
    extract_eulerian_and_delam_profiles,
    solve_ballistic_backprojection,
    detect_internal_delamination_split,
    compute_ensemble_force_and_gap,
    D90, W_REF, G,
)

R_150 = 1.50
W_PER = 0.032
V0_150 = 1.20 * math.sqrt(3.0)


def parse_log_thermo(log_path: Path):
    rows = []
    for line in log_path.read_text(errors="ignore").splitlines():
        toks = line.split()
        if len(toks) == 6 and toks[0].isdigit():
            try:
                rows.append([float(x) for x in toks])
            except ValueError:
                pass
    if not rows:
        return pd.DataFrame(columns=["step", "time", "atoms", "ke", "ncon", "ntens"])
    df = pd.DataFrame(rows, columns=["step", "time", "atoms", "ke", "ncon", "ntens"])
    return df.drop_duplicates(subset=["step"]).sort_values("step").reset_index(drop=True)


def run_r150_analysis():
    v3_sum = json.loads((OUT_ROOT / "step3b_blind_v3_summary.json").read_text())
    r050_scores = json.loads((OUT_ROOT / "step1_r050_unified_liftoff_scores.json").read_text())
    p3_metrics = json.loads((P3_ROOT / "step5_validation_metrics.json").read_text())

    print("=" * 98)
    print("STEP 4A: LAMMPS THERMO STEADY-STATE CHECK & R = 1.50 m UNIFIED POST-PROCESSING")
    print("=" * 98)

    run_specs = [
        ("Run0_R150",  "Run0_R150_v3_powerlaw",  "Run0_R150_v2",          "Run0_Baseline"),
        ("Run3A_R150", "Run3A_R150_v3_ductile",  "Run3A_R150_v2_ductile", "Run3A_General"),
        ("Run3B_R150", "Run3B_R150_v3_delam",    "Run3B_R150_v2_delam",   "Run3B_Delam"),
    ]

    all_metrics = {}
    all_dfs = []

    for rname, v3_key, v2_key, r050_key in run_specs:
        rdir = CHUTE_R150 / rname
        df_th = parse_log_thermo(rdir / f"log.{rname}")
        steady_th = df_th[df_th["step"] >= 31800]
        print(f"\n--- {rname} Thermo (steady steps >= 31,800, n={len(steady_th)}) ---")
        print(f"  atoms: {steady_th['atoms'].iloc[0]:.0f} -> {steady_th['atoms'].iloc[-1]:.0f} | "
              f"c_ke: {steady_th['ke'].mean():.2f} +/- {steady_th['ke'].std():.2f} | "
              f"c_ncon: {steady_th['ncon'].mean():.1f} +/- {steady_th['ncon'].std():.1f} (range {steady_th['ncon'].min():.0f}-{steady_th['ncon'].max():.0f}) | "
              f"c_ntens: {steady_th['ntens'].mean():.1f} +/- {steady_th['ntens'].std():.1f}")
        # Check steady-state transit arrival (when atoms start exiting zlo=0.18 m!)
        exit_rows = df_th[df_th["atoms"] < df_th["atoms"].iloc[0] - 50]
        t_first_exit = float(exit_rows["time"].iloc[0]) if len(exit_rows) > 0 else None
        step_first_exit = int(exit_rows["step"].iloc[0]) if len(exit_rows) > 0 else None
        print(f"  First front exit below z=0.18m (~7 deg): step={step_first_exit}, t={t_first_exit} s")

        # Extract steady-state profiles over theta in [11.0, 60.5] deg (1.5 deg bins -> 11.75 .. 59.75 deg)
        # Skip first 3 dump frames (steps 30000, 30600, 31200) -> 28 pure steady snapshots (steps 31800..48000)!
        dump_p = rdir / f"dump_{rname}.lammpstrj"
        df, meta, _ = extract_eulerian_and_delam_profiles(
            dump_p, W_PER, R_cyl=R_150, step_window=(31800, 48000),
            th_min=11.0, th_max=60.5, dth=1.5, n_skip_transient=0
        )

        bp = solve_ballistic_backprojection(df, R_cyl=R_150, th_min_fit=11.5, n_gap_thresh_mm=3.9)
        delam = detect_internal_delamination_split(df, W_PER)
        th_f, th_c, th_g = compute_ensemble_force_and_gap(df, W_PER)

        # Also check min sigma_wb & tensile zone!
        min_sig_wb = float(np.nanmin(df["sigma_wb"].values))
        idx_min_sig = int(np.nanargmin(df["sigma_wb"].values))
        th_min_sig = float(df["theta_deg"].values[idx_min_sig])
        # Check zero-stress crossing theta(sigma_wb = 0)
        th_arr = df["theta_deg"].values
        sig_arr = df["sigma_wb"].values
        th_zero_sig = None
        for k in range(len(th_arr) - 1):
            if th_arr[k] > 55.0 or np.isnan(sig_arr[k]) or np.isnan(sig_arr[k + 1]):
                continue
            if sig_arr[k] > 0.0 and sig_arr[k + 1] <= 0.0:
                frac = sig_arr[k] / (sig_arr[k] - sig_arr[k + 1])
                th_zero_sig = round(float(th_arr[k] + frac * (th_arr[k + 1] - th_arr[k])), 2)
                break
        # Check tensile-aware Force LO (if sigma_wb drops significantly negative < -15 Pa, Force LO is where it snaps back > -10 Pa!)
        th_f_tens = th_f
        if min_sig_wb < -15.0:
            for k in range(idx_min_sig, len(th_arr) - 1):
                if not np.isnan(sig_arr[k]) and not np.isnan(sig_arr[k + 1]):
                    if sig_arr[k] <= -10.0 and sig_arr[k + 1] > -10.0:
                        frac = (-10.0 - sig_arr[k]) / (sig_arr[k + 1] - sig_arr[k])
                        th_f_tens = round(float(th_arr[k] + frac * (th_arr[k + 1] - th_arr[k])), 2)
                        break

        # Attached-arc diagnostics (strictly upstream of physical detachment)
        cand = [x for x in [th_f_tens, th_g, bp["lower_env"]["theta_detach_ballistic_deg"] if bp["lower_env"] else None] if x is not None]
        th_att_lo = max(cand) if cand else 26.0
        entry_m = (th_arr >= 54.0) & (th_arr <= 58.5)
        att_m = (th_arr >= th_att_lo + 1.5) & (th_arr <= 57.5)

        rho_core_entry = float(np.nanmean(df["rho_core"].values[entry_m]))
        rho_mean_entry = float(np.nanmean(df["rho_mean"].values[entry_m]))
        rho_core_min_att = float(np.nanmin(df["rho_core"].values[att_m])) if np.any(att_m) else np.nan
        rho_mean_min_att = float(np.nanmin(df["rho_mean"].values[att_m])) if np.any(att_m) else np.nan
        max_dil_core_pct = 100.0 * (rho_core_min_att - rho_core_entry) / rho_core_entry
        max_dil_mean_pct = 100.0 * (rho_mean_min_att - rho_mean_entry) / rho_mean_entry

        qm_arr = df["rho_mean"].values * (df["h_mm"].values * 1e-3) * df["v_mean"].values
        df["qm_kgms"] = qm_arr
        qm_att = qm_arr[att_m]
        qm_att = qm_att[~np.isnan(qm_att)]
        qm_mean = float(np.mean(qm_att)) if len(qm_att) else np.nan
        qm_cv = 100.0 * float(np.std(qm_att)) / max(qm_mean, 1e-9) if len(qm_att) else np.nan
        kc_att = float(np.nanmean(df["Kc"].values[att_m])) if np.any(att_m) else np.nan

        # Downstream residue (strictly below bulk gap LO - 4 deg, down to 12 deg)
        th_res_hi = (th_g - 4.0) if th_g is not None else (th_att_lo - 4.0)
        res_m = (th_arr >= 12.0) & (th_arr <= th_res_hi)
        if np.any(res_m):
            m_res = float(np.nansum(df["mass_adhered"].values[res_m]))
            m_tot = float(np.nansum(df["mass_total"].values[res_m]))
            res_frac = m_res / max(m_tot, 1e-12)
            res_area = R_150 * np.deg2rad(float(np.sum(res_m)) * 1.5) * W_PER
            res_areal = m_res / max(res_area, 1e-12)
            res_equiv_mm = (res_areal / max(rho_core_entry, 1000.0)) * 1e3
            res_nc_bin = float(np.nanmean(df["nc_wall"].values[res_m]))
        else:
            res_frac = res_areal = res_equiv_mm = res_nc_bin = 0.0

        # Compare blind v2 and v3 curves against DEM on attached arc!
        df_pred = pd.read_csv(OUT_ROOT / "step3b_blind_v3_predictions.csv")
        sub_v3 = df_pred[df_pred["case_id"] == v3_key].sort_values("theta_deg")
        sub_v2 = df_pred[df_pred["case_id"] == v2_key].sort_values("theta_deg")
        # Evaluate over attached arc where ODE exists
        th_ode_min = float(sub_v3["theta_deg"].min())
        ev_m = att_m & (th_arr >= th_ode_min)
        th_ev = th_arr[ev_m]
        v_dem_ev = df["v_mean"].values[ev_m]
        h_dem_ev = df["h_mm"].values[ev_m]
        rho_dem_ev = df["rho_mean"].values[ev_m]

        v_v3_ev = np.interp(th_ev, sub_v3["theta_deg"].values, sub_v3["v_ms"].values)
        h_v3_ev = np.interp(th_ev, sub_v3["theta_deg"].values, sub_v3["h_mm"].values)
        rho_v3_ev = np.interp(th_ev, sub_v3["theta_deg"].values, sub_v3["rho_kgm3"].values)
        h_v2_ev = np.interp(th_ev, sub_v2["theta_deg"].values, sub_v2["h_mm"].values)
        rho_v2_ev = np.interp(th_ev, sub_v2["theta_deg"].values, sub_v2["rho_kgm3"].values)

        # Also check v3_inertial on Run0_R150!
        v3i_key = v3_key.replace("powerlaw", "inertial").replace("ductile", "inertial").replace("delam", "inertial")
        sub_v3i = df_pred[df_pred["case_id"] == v3i_key].sort_values("theta_deg")
        rho_v3i_ev = np.interp(th_ev, sub_v3i["theta_deg"].values, sub_v3i["rho_kgm3"].values) if len(sub_v3i) else np.full_like(th_ev, np.nan)
        h_v3i_ev = np.interp(th_ev, sub_v3i["theta_deg"].values, sub_v3i["h_mm"].values) if len(sub_v3i) else np.full_like(th_ev, np.nan)

        bp_clean = {}
        for k, v in bp.items():
            bp_clean[k] = {kk: vv for kk, vv in v.items() if not kk.startswith("parabola_")} if v is not None else None

        m_entry = {
            "run_name": rname,
            "n_steady_snapshots": meta["n_steady_snapshots"],
            "steady_step_range": meta["steady_step_range"],
            "t_first_exit_s": t_first_exit,
            "c_ncon_mean": round(float(steady_th["ncon"].mean()), 1),
            "c_ncon_sd": round(float(steady_th["ncon"].std()), 1),
            "c_ntens_mean": round(float(steady_th["ntens"].mean()), 1),
            "c_ntens_sd": round(float(steady_th["ntens"].std()), 1),
            "v2_v3_blind_theta_lo_deg": v3_sum[v3_key]["theta_lo_deg"],
            "v3_chordal_peel_theta_lo_deg": v3_sum["Run3A_R150_v3_chordal_peel"]["theta_lo_deg"] if "3A" in rname else None,
            "force_lo_comp10_deg": th_f,
            "force_lo_tens_aware_deg": th_f_tens,
            "theta_zero_sig_deg": th_zero_sig,
            "contact_lo_ens_deg": th_c,
            "legacy_geom_gap_lo_deg": th_g,
            "min_sigma_wb_Pa": round(min_sig_wb, 2),
            "theta_at_min_sigma_wb_deg": round(th_min_sig, 2),
            "ballistic_lower_env_deg": bp["lower_env"]["theta_detach_ballistic_deg"] if bp["lower_env"] else None,
            "ballistic_com_deg": bp["com"]["theta_detach_ballistic_deg"] if bp["com"] else None,
            "ballistic_core_above_mono_com_deg": bp["core_above_monolayer_com"]["theta_detach_ballistic_deg"] if bp["core_above_monolayer_com"] else None,
            "delamination_split": delam,
            "ballistic_details": bp_clean,
            "parabola_lower_env": {"th_deg": bp["lower_env"]["parabola_th_deg"], "n_mm": bp["lower_env"]["parabola_n_mm"]} if bp["lower_env"] else None,
            "parabola_com": {"th_deg": bp["com"]["parabola_th_deg"], "n_mm": bp["com"]["parabola_n_mm"]} if bp["com"] else None,
            "qm_attached_mean_kgms": round(qm_mean, 2),
            "qm_attached_cv_pct": round(qm_cv, 2),
            "Kc_mean_attached": round(kc_att, 3),
            "rho_core_entry_kgm3": round(rho_core_entry, 1),
            "rho_mean_entry_kgm3": round(rho_mean_entry, 1),
            "max_dilation_core_att_pct": round(max_dil_core_pct, 2),
            "max_dilation_mean_att_pct": round(max_dil_mean_pct, 2),
            "residue_mass_frac_downstream": round(res_frac, 4),
            "residue_areal_mass_kgm2": round(res_areal, 3),
            "residue_equiv_thickness_mm": round(res_equiv_mm, 2),
            "residue_wall_contacts_per_bin": round(res_nc_bin, 1),
            "blind_eval_attached": {
                "n_bins": int(len(th_ev)),
                "v_rmse_ms": round(float(np.sqrt(np.mean((v_v3_ev - v_dem_ev)**2))), 4),
                "v_over_sqrtRg_rmse": round(float(np.sqrt(np.mean((v_v3_ev - v_dem_ev)**2)) / math.sqrt(R_150 * G)), 4),
                "rho_rmse_v2_kgm3": round(float(np.sqrt(np.mean((rho_v2_ev - rho_dem_ev)**2))), 1),
                "rho_rmse_v3_powerlaw_kgm3": round(float(np.sqrt(np.mean((rho_v3_ev - rho_dem_ev)**2))), 1),
                "rho_rmse_v3_inertial_kgm3": round(float(np.sqrt(np.mean((rho_v3i_ev - rho_dem_ev)**2))), 1),
                "h_rmse_v2_mm": round(float(np.sqrt(np.mean((h_v2_ev - h_dem_ev)**2))), 2),
                "h_rmse_v3_powerlaw_mm": round(float(np.sqrt(np.mean((h_v3_ev - h_dem_ev)**2))), 2),
                "h_rmse_v3_inertial_mm": round(float(np.sqrt(np.mean((h_v3i_ev - h_dem_ev)**2))), 2),
            },
        }
        all_metrics[rname] = m_entry

        df_out = df.copy()
        df_out.insert(0, "run_name", rname)
        all_dfs.append(df_out)

        print(f"  Blind v2/v3 LO = {m_entry['v2_v3_blind_theta_lo_deg']} deg (peel={m_entry['v3_chordal_peel_theta_lo_deg']})")
        print(f"  Force LO (comp<10 / tens-aware): {th_f} / {th_f_tens} deg | Zero-sig: {th_zero_sig} deg | Contact LO: {th_c} deg | Legacy Gap LO: {th_g} deg")
        print(f"  Min sigma_wb = {min_sig_wb:.2f} Pa at theta = {th_min_sig:.2f} deg")
        print(f"  Ballistic Back-Proj: Lower-Env = {m_entry['ballistic_lower_env_deg']} deg ({bp_clean['lower_env']['regime'] if bp_clean['lower_env'] else None}, rmse_z={bp_clean['lower_env']['rmse_z_mm'] if bp_clean['lower_env'] else None} mm) | "
              f"COM = {m_entry['ballistic_com_deg']} deg | Core>Mono = {m_entry['ballistic_core_above_mono_com_deg']} deg")
        print(f"  Delamination Split : detected={delam['delamination_detected']} | Shear(K<0.85)={delam['theta_delam_shear_split_deg']} deg | "
              f"Gap={delam['theta_delam_radial_gap_deg']} deg | min_K={delam['min_v_ratio_mono_over_core']} | mono-> {delam['theta_monolayer_persists_to_deg']} deg")
        print(f"  Attached Flow      : qm={qm_mean:.1f} kg/ms (CV {qm_cv:.2f}%) | Kc={kc_att:.3f} | Dilation core/mean={max_dil_core_pct:+.1f}%/{max_dil_mean_pct:+.1f}%")
        print(f"  Downstream Residue : {res_frac*100:.2f}% ({res_equiv_mm:.2f} mm, {res_nc_bin:.1f} contacts/bin)")
        be = m_entry["blind_eval_attached"]
        print(f"  Blind v2->v3 Acc   : v RMSE={be['v_rmse_ms']:.3f} m/s ({be['v_over_sqrtRg_rmse']:.4f} sqrt(Rg)) | "
              f"rho RMSE: v2={be['rho_rmse_v2_kgm3']} -> v3_pow={be['rho_rmse_v3_powerlaw_kgm3']} / v3_inert={be['rho_rmse_v3_inertial_kgm3']} kg/m3 | "
              f"h RMSE: v2={be['h_rmse_v2_mm']} -> v3_pow={be['h_rmse_v3_powerlaw_mm']} / v3_inert={be['h_rmse_v3_inertial_mm']} mm")

        # Print compact angular profile table (58 -> 12 deg, every other bin)
        cols = ["theta_deg", "v_mean", "h_mm", "n_bot_snap_mm", "rho_mean", "sigma_wb", "nc_wall", "nt_wall", "v_ratio_eul"]
        print("\n  Profile summary (every 3 deg):")
        print(df[cols].iloc[::2].to_string(index=False, float_format=lambda x: f"{x:7.2f}"))

    (OUT_ROOT / "step4_r150_unified_metrics.json").write_text(json.dumps(all_metrics, indent=2))
    pd.concat(all_dfs, ignore_index=True).to_csv(OUT_ROOT / "step4_r150_profiles.csv", index=False)
    print(f"\nSaved R = 1.50 m unified metrics & profiles to {OUT_ROOT}")


if __name__ == "__main__":
    run_r150_analysis()
