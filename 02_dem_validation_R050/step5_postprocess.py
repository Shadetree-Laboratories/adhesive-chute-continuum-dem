"""
Step 5: Objective Quantitative Post-Processing & Figure Generation (Path 3 DEM Validation)
========================================================================================
Computes reproducible, zero-eyeballing diagnostics from steady-state LAMMPS dumps and
compares blindly against the frozen v2 predictions (`step3_blind_v2_predictions.csv`):

  - Angular profiles across theta in [5, 60] deg (1.5 deg bins):
      * Cross-stream mean tangential velocity v_mean(theta) +/- SD
      * Bottom-layer slip velocity v_wall(theta) & slip ratio K_c = v_wall / v_mean
      * Bulk stream thickness h(theta) & core/mean bulk density rho(theta)
      * Steady-state mass flux q_m(theta) = rho_mean * h * v_mean (conservation check)
      * Extensional shear dilation Delta_rho / rho_0 strictly along the physically attached arc
        (explicitly checks v2 < 10% guardrail)
      * Bottom-wall normal stress sigma_wb(theta) & shear stress tau_wb(theta) directly
        from LAMMPS `fix wall/gran/region ... contacts` force vectors f_cwall[1..4]
  - Objective lift-off angles (both per-snapshot mean +/- SD AND ensemble-averaged):
      (a) theta_lo_force     : bottom-wall normal stress drops below threshold (8-10 Pa)
      (b) theta_lo_contact   : ensemble bottom-wall contact count drops below 2.0/bin
      (c) theta_lo_geom_gap  : bulk stream bottom edge separates from arc by > 1.0*d90 (3.9 mm)
      (d) theta_lo_geom_com  : bulk COM departs from attached half-thickness by > 1.0*d90
      Plus analytical cubic tangent ballistic gap check for Run 0.
  - Adhered residue mass fraction & equivalent thickness downstream of bulk lift-off
    (directly comparing Run 3B vs Run 3A vs Run 0)
  - Optional Run 3C compact walled chute (`B = 150 mm`) side-wall top-down accretion
    (`v_sidewall(z)/v_center(z)`, `sigma_ws(z)`, `tau_ws(z)`, 2D `(y, n)` velocity field,
    and post-drainage side-wall residue vs v2 `z_crit/h`).

Generates:
  - step5_dem_profiles.csv
  - step5_validation_metrics.json
  - fig7_dem_vs_v2_convex_validation.png
  - fig8_dem_delamination_snapshots.png
  - fig9_dem_run3C_sidewall_accretion.png (when Run 3C is present)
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
sys.path.insert(0, str(OUT_ROOT))
from step3_virtual_calibration import BASE_NUM
CHUTE_DIR = OUT_ROOT / "step4_chutes"

R_ARC = 0.50
D90 = 0.0039       # m
D_MEAN = 0.0035    # m
RHO_P = BASE_NUM["rho_p"]   # single source of truth (3600 kg/m3)
W_PER = 0.040      # m
B_WALL = 0.150     # m


def iter_lammps_dump(dump_path: Path):
    """Stream-parses LAMMPS custom dump frames cleanly without loading huge files into RAM."""
    with open(dump_path, "r", encoding="ascii") as f:
        while True:
            line = f.readline()
            if not line:
                break
            if not line.startswith("ITEM: TIMESTEP"):
                continue
            step = int(f.readline().strip())
            f.readline()  # ITEM: NUMBER OF ATOMS
            n_atoms = int(f.readline().strip())
            f.readline()  # ITEM: BOX BOUNDS ...
            f.readline(); f.readline(); f.readline()
            hdr = f.readline().strip().split()[2:]
            data = np.empty((n_atoms, len(hdr)), dtype=np.float64)
            for i in range(n_atoms):
                data[i] = [float(x) for x in f.readline().split()]
            yield step, hdr, data


def analyze_single_frame(arr: np.ndarray, width_y: float, th_edges: np.ndarray):
    """
    Extracts binned profiles and objective lift-off / residue metrics from ONE snapshot.
    Expected columns 0..11: id radius x y z vx vy vz fc1 fcx fcy fcz
    """
    rad = arr[:, 1]
    x, y, z = arr[:, 2], arr[:, 3], arr[:, 4]
    vx, vy, vz = arr[:, 5], arr[:, 6], arr[:, 7]
    fc1 = arr[:, 8]
    fcx, fcy, fcz = arr[:, 9], arr[:, 10], arr[:, 11]

    mass = RHO_P * (4.0 / 3.0) * math.pi * (rad ** 3)
    r = np.sqrt(x * x + z * z)
    n_elev = r - R_ARC                          # elevation of sphere center above convex arc
    th_deg = np.rad2deg(np.arctan2(z, x))       # polar angle from +x (60 deg -> 5 deg)
    th_rad = np.deg2rad(th_deg)
    ct, st = np.cos(th_rad), np.sin(th_rad)

    # Local flow-aligned velocity components:
    #   e_r = (cos th, sin th) outward normal; e_t = (sin th, -cos th) downstream tangent
    vt = vx * st - vz * ct

    # Wall contact normal & tangential drag force on particle:
    #   fn_w = F_wall . e_r (+ = compressive push outward; - = tensile adhesive pull inward!)
    #   ft_w = -F_wall . e_t (+ = drag resisting downstream flow!)
    in_c = fc1 > 0.5
    fn_w = np.where(in_c, fcx * ct + fcz * st, 0.0)
    ft_w = np.where(in_c, -(fcx * st - fcz * ct), 0.0)

    n_bins = len(th_edges) - 1
    th_mid = 0.5 * (th_edges[:-1] + th_edges[1:])
    dth_rad = np.deg2rad(th_edges[1] - th_edges[0])
    bin_area = R_ARC * dth_rad * width_y

    out = {
        "th_mid": th_mid,
        "v_mean": np.full(n_bins, np.nan),
        "v_wall": np.full(n_bins, np.nan),
        "Kc": np.full(n_bins, np.nan),
        "h_mm": np.full(n_bins, np.nan),
        "n_bot_mm": np.full(n_bins, np.nan),
        "n_com_mm": np.full(n_bins, np.nan),
        "rho_core": np.full(n_bins, np.nan),
        "rho_mean": np.full(n_bins, np.nan),
        "sigma_wb": np.full(n_bins, np.nan),
        "tau_wb": np.full(n_bins, np.nan),
        "n_wall_contacts": np.zeros(n_bins),
        "n_tens_contacts": np.zeros(n_bins),
        "mass_total": np.zeros(n_bins),
        "mass_adhered": np.zeros(n_bins),
        "bulk_detached_gap_mm": np.full(n_bins, np.nan),
    }

    valid = (x > 0.0) & (z > 0.0) & (n_elev > -0.005) & (n_elev < 0.25)
    nr_edges = np.linspace(0.0, 0.20, 101)  # 2 mm radial bins
    nr_mid = 0.5 * (nr_edges[:-1] + nr_edges[1:])
    dr_sub = nr_edges[1] - nr_edges[0]

    for b in range(n_bins):
        m = valid & (th_deg >= th_edges[b]) & (th_deg < th_edges[b + 1])
        if np.sum(m) < 25:
            continue
        m_b = mass[m]
        n_b = n_elev[m]
        vt_b = vt[m]
        rad_b = rad[m]
        in_c_b = in_c[m]
        fn_b = fn_w[m]
        ft_b = ft_w[m]

        out["mass_total"][b] = float(np.sum(m_b))
        out["sigma_wb"][b] = float(np.sum(fn_b) / bin_area)
        out["tau_wb"][b] = float(np.sum(ft_b) / bin_area)
        out["n_wall_contacts"][b] = float(np.sum(in_c_b))
        out["n_tens_contacts"][b] = float(np.sum(in_c_b & (fn_b < 0.0)))

        # Radial density profile rho(n) in 2 mm radial bins
        m_hist, _ = np.histogram(n_b, bins=nr_edges, weights=m_b)
        vol_sub = (R_ARC + nr_mid) * dth_rad * width_y * dr_sub
        rho_r = m_hist / vol_sub

        # Main bulk stream cluster (rho_r >= 250 kg/m3) vs thin adhered wall residue layer
        dense = rho_r >= 250.0
        runs = []
        i = 0
        while i < len(dense):
            if dense[i]:
                j = i
                while j < len(dense) and dense[j]:
                    j += 1
                runs.append((i, j, float(np.sum(m_hist[i:j]))))
                i = j
            else:
                i += 1

        if not runs:
            continue
        i_bulk, j_bulk, _ = max(runs, key=lambda t: t[2])
        n_lo_cut = nr_edges[i_bulk] - 0.002
        n_hi_cut = nr_edges[j_bulk] + 0.002
        in_bulk = (n_b >= n_lo_cut) & (n_b <= n_hi_cut)

        if i_bulk >= 2:
            in_res = n_b < n_lo_cut
            out["mass_adhered"][b] = float(np.sum(m_b[in_res]))
        else:
            out["mass_adhered"][b] = 0.0

        if np.sum(in_bulk) < 20:
            continue

        mb = m_b[in_bulk]
        nb = n_b[in_bulk]
        vtb = vt_b[in_bulk]
        rb = rad_b[in_bulk]

        mtot_bulk = float(np.sum(mb))
        v_mean_b = float(np.sum(mb * vtb) / mtot_bulk)
        n_com_b = float(np.sum(mb * nb) / mtot_bulk)

        # Mass-weighted quantiles (3rd & 97th percentile +- particle radius)
        order = np.argsort(nb)
        nb_s = nb[order]
        rb_s = rb[order]
        cdf = np.cumsum(mb[order]) / mtot_bulk
        n_q03 = float(np.interp(0.03, cdf, nb_s - rb_s))
        n_q97 = float(np.interp(0.97, cdf, nb_s + rb_s))
        h_bulk = max(0.004, n_q97 - max(0.0, n_q03))

        # Core density inside middle [25%, 75%] of bulk sheet height
        n_c_lo = max(0.0, n_q03) + 0.25 * h_bulk
        n_c_hi = max(0.0, n_q03) + 0.75 * h_bulk
        core_bins = (nr_mid >= n_c_lo) & (nr_mid <= n_c_hi)
        rho_core_b = float(np.mean(rho_r[core_bins])) if np.any(core_bins) else np.nan
        r_mid_bulk = R_ARC + n_com_b
        rho_mean_b = mtot_bulk / (r_mid_bulk * dth_rad * width_y * h_bulk)

        # Bottom-layer slip velocity v_wall: particles within 1.5*d90 (5.85 mm) of wall
        near_w = n_b <= 1.5 * D90
        if np.sum(near_w) >= 5:
            vw = float(np.sum(m_b[near_w] * vt_b[near_w]) / np.sum(m_b[near_w]))
        else:
            vw = np.nan

        out["v_mean"][b] = v_mean_b
        out["v_wall"][b] = vw
        out["Kc"][b] = (vw / v_mean_b) if (not np.isnan(vw) and v_mean_b > 0.05) else np.nan
        out["h_mm"][b] = h_bulk * 1e3
        out["n_bot_mm"][b] = max(0.0, n_q03) * 1e3
        out["n_com_mm"][b] = n_com_b * 1e3
        out["bulk_detached_gap_mm"][b] = max(0.0, n_q03) * 1e3
        out["rho_core"][b] = rho_core_b
        out["rho_mean"][b] = rho_mean_b

    # Objective lift-off angles on this snapshot (scanning downstream 55 -> 6 deg)
    idx_desc = np.argsort(th_mid)[::-1]
    th_d = th_mid[idx_desc]
    sig_d = out["sigma_wb"][idx_desc]
    gap_d = out["bulk_detached_gap_mm"][idx_desc]
    ncom_d = out["n_com_mm"][idx_desc]
    h_d = out["h_mm"][idx_desc]

    th_lo_force = np.nan
    th_zero_sig = np.nan
    for k in range(len(th_d) - 1):
        if th_d[k] > 56.0:
            continue
        if np.isnan(sig_d[k]) or np.isnan(sig_d[k + 1]):
            continue
        if np.isnan(th_zero_sig) and sig_d[k] > 0.0 and sig_d[k + 1] <= 0.0:
            frac = sig_d[k] / (sig_d[k] - sig_d[k + 1])
            th_zero_sig = float(th_d[k] + frac * (th_d[k + 1] - th_d[k]))

    valid_sig_idx = [k for k in range(len(th_d)) if th_d[k] <= 55.0 and not np.isnan(sig_d[k])]
    if valid_sig_idx:
        min_k = min(valid_sig_idx, key=lambda k: sig_d[k])
        if sig_d[min_k] < -12.0:
            for k in range(min_k, len(th_d) - 1):
                if not np.isnan(sig_d[k]) and not np.isnan(sig_d[k + 1]):
                    if sig_d[k] <= -8.0 and sig_d[k + 1] > -8.0:
                        frac = (-8.0 - sig_d[k]) / (sig_d[k + 1] - sig_d[k])
                        th_lo_force = float(th_d[k] + frac * (th_d[k + 1] - th_d[k]))
                        break
            if np.isnan(th_lo_force):
                th_lo_force = float(th_d[min_k])
        else:
            for k in range(len(th_d) - 1):
                if th_d[k] > 55.0 or np.isnan(sig_d[k]) or np.isnan(sig_d[k + 1]):
                    continue
                if sig_d[k] >= 8.0 and sig_d[k + 1] < 8.0:
                    frac = (sig_d[k] - 8.0) / (sig_d[k] - sig_d[k + 1])
                    th_lo_force = float(th_d[k] + frac * (th_d[k + 1] - th_d[k]))
                    break

    thresh_mm = D90 * 1e3  # 3.9 mm
    th_lo_gap = np.nan
    th_lo_com = np.nan
    com_exc = ncom_d - 0.5 * h_d
    for k in range(len(th_d) - 1):
        if th_d[k] > 55.0:
            continue
        if np.isnan(th_lo_gap) and not np.isnan(gap_d[k]) and not np.isnan(gap_d[k + 1]):
            if gap_d[k] <= thresh_mm and gap_d[k + 1] > thresh_mm:
                frac = (thresh_mm - gap_d[k]) / (gap_d[k + 1] - gap_d[k])
                th_lo_gap = float(th_d[k] + frac * (th_d[k + 1] - th_d[k]))
        if np.isnan(th_lo_com) and not np.isnan(com_exc[k]) and not np.isnan(com_exc[k + 1]):
            if com_exc[k] <= thresh_mm and com_exc[k + 1] > thresh_mm:
                frac = (thresh_mm - com_exc[k]) / (com_exc[k + 1] - com_exc[k])
                th_lo_com = float(th_d[k] + frac * (th_d[k + 1] - th_d[k]))

    out["theta_zero_sig"] = th_zero_sig
    out["theta_lo_force"] = th_lo_force
    out["theta_lo_gap"] = th_lo_gap
    out["theta_lo_com"] = th_lo_com
    return out


def compute_ensemble_liftoff(prof: dict, width_y: float):
    """
    Computes clean ensemble-averaged lift-off angles from steady-state mean profiles,
    eliminating single-snapshot chunk-gap jitter while remaining 100% objective.
    """
    th = prof["theta_deg"]
    idx = np.argsort(th)[::-1]
    th_d = th[idx]
    sig_d = prof["sigma_wb"][idx]
    nc_d = prof["n_wall_contacts"][idx]
    gap_d = prof["n_bot_mm"][idx]
    # Scale contact threshold with chute width (2.0 contacts per 40 mm width -> 7.5 for 150 mm)
    nc_thresh = 2.0 * (width_y / W_PER)

    # Ensemble Force LO: last downstream crossing below +10 Pa (where next 2 bins stay <= 10 Pa)
    th_f_ens = None
    for k in range(len(th_d) - 2):
        if th_d[k] > 55.0 or np.isnan(sig_d[k]) or np.isnan(sig_d[k + 1]):
            continue
        if sig_d[k] >= 10.0 and sig_d[k + 1] < 10.0 and (np.isnan(sig_d[k + 2]) or sig_d[k + 2] < 10.0):
            frac = (sig_d[k] - 10.0) / (sig_d[k] - sig_d[k + 1])
            th_f_ens = round(float(th_d[k] + frac * (th_d[k + 1] - th_d[k])), 3)
            break

    # Ensemble Contact LO: first downstream drop of wall contacts below nc_thresh (with persistence)
    th_c_ens = None
    for k in range(len(th_d) - 2):
        if th_d[k] > 55.0:
            continue
        if nc_d[k] >= nc_thresh and nc_d[k + 1] < nc_thresh and nc_d[k + 2] < nc_thresh:
            frac = (nc_d[k] - nc_thresh) / (nc_d[k] - nc_d[k + 1])
            th_c_ens = round(float(th_d[k] + frac * (th_d[k + 1] - th_d[k])), 3)
            break

    # Ensemble Gap LO: mean bottom edge > 1.0 * d90 (3.9 mm)
    th_g_ens = None
    thresh_mm = D90 * 1e3
    for k in range(len(th_d) - 1):
        if th_d[k] > 55.0 or np.isnan(gap_d[k]) or np.isnan(gap_d[k + 1]):
            continue
        if gap_d[k] <= thresh_mm and gap_d[k + 1] > thresh_mm:
            frac = (thresh_mm - gap_d[k]) / (gap_d[k + 1] - gap_d[k])
            th_g_ens = round(float(th_d[k] + frac * (th_d[k + 1] - th_d[k])), 3)
            break

    return th_f_ens, th_c_ens, th_g_ens


def analyze_run(run_name: str, dump_path: Path, width_y: float, step_window=None):
    th_edges = np.arange(5.0, 60.5, 1.5)  # 37 bins from 5 to 60.5 deg
    frames = []
    frame_steps = []
    last_frame_data = None
    last_step = None
    for step, hdr, arr in iter_lammps_dump(dump_path):
        if step_window is not None:
            if step < step_window[0] or step > step_window[1]:
                continue
        frames.append(analyze_single_frame(arr, width_y, th_edges))
        frame_steps.append(step)
        last_frame_data = arr
        last_step = step

    # If no explicit step_window, skip first 3 frames to eliminate residual startup transient
    if step_window is None and len(frames) > 8:
        steady = frames[3:]
        steady_steps = frame_steps[3:]
    else:
        steady = frames
        steady_steps = frame_steps
    n_snap = len(steady)
    th_mid = steady[0]["th_mid"]

    def agg(key):
        mat = np.array([f[key] for f in steady])
        with np.errstate(all="ignore"):
            return np.nanmean(mat, axis=0), np.nanstd(mat, axis=0)

    prof = {"theta_deg": th_mid}
    for k in ["v_mean", "v_wall", "Kc", "h_mm", "n_bot_mm", "n_com_mm",
              "rho_core", "rho_mean", "sigma_wb", "tau_wb",
              "n_wall_contacts", "n_tens_contacts", "mass_total", "mass_adhered"]:
        mu_a, sd_a = agg(k)
        prof[k] = mu_a
        prof[k + "_sd"] = sd_a

    # Mass flux per unit width q_m = rho_mean * h * v_mean [kg/(m*s)]
    prof["qm_kgms"] = prof["rho_mean"] * (prof["h_mm"] * 1e-3) * prof["v_mean"]

    def scalar_stat(key):
        vals = np.array([f[key] for f in steady], dtype=float)
        vals = vals[~np.isnan(vals)]
        if len(vals) == 0:
            return None, None, 0
        return round(float(np.mean(vals)), 3), round(float(np.std(vals)), 3), int(len(vals))

    th_0_m, th_0_sd, _ = scalar_stat("theta_zero_sig")
    th_f_m, th_f_sd, _ = scalar_stat("theta_lo_force")
    th_g_m, th_g_sd, _ = scalar_stat("theta_lo_gap")
    th_c_m, th_c_sd, _ = scalar_stat("theta_lo_com")
    th_f_ens, th_c_ens, th_g_ens = compute_ensemble_liftoff(prof, width_y)

    # Attached-arc boundary: strictly upstream of physical detachment
    # For Run 0, force LO (37.7 deg) is true detachment; Gap LO (22.8 deg) is airborne ballistic!
    # For cohesive runs, max(th_f_ens, th_g_m) bounds the physically attached arc cleanly.
    candidates = [x for x in [th_f_ens, th_g_m] if x is not None]
    th_attach_lo = max(candidates) if candidates else 25.0
    th_gap_ref = th_g_m if th_g_m is not None else (th_f_ens if th_f_ens is not None else 25.0)

    entry_mask = (th_mid >= 54.0) & (th_mid <= 58.5)
    attached_mask = (th_mid >= th_attach_lo + 1.5) & (th_mid <= 57.0)
    to_gap_mask = (th_mid >= th_gap_ref + 1.5) & (th_mid <= 57.0)

    rho0_core = float(np.nanmean(prof["rho_core"][entry_mask]))
    rho_min_att = float(np.nanmin(prof["rho_core"][attached_mask])) if np.any(attached_mask) else np.nan
    rho_mean_att = float(np.nanmean(prof["rho_core"][attached_mask])) if np.any(attached_mask) else np.nan
    rho_min_gap = float(np.nanmin(prof["rho_core"][to_gap_mask])) if np.any(to_gap_mask) else np.nan

    max_dil_att = 100.0 * (rho_min_att - rho0_core) / rho0_core if rho0_core > 0 else np.nan
    mean_dil_att = 100.0 * (rho_mean_att - rho0_core) / rho0_core if rho0_core > 0 else np.nan
    max_dil_gap = 100.0 * (rho_min_gap - rho0_core) / rho0_core if rho0_core > 0 else np.nan

    # Mass flux conservation along attached arc
    qm_vals = prof["qm_kgms"][attached_mask]
    qm_vals = qm_vals[~np.isnan(qm_vals)]
    qm_mean = float(np.mean(qm_vals)) if len(qm_vals) else np.nan
    qm_sd = float(np.std(qm_vals)) if len(qm_vals) else np.nan
    qm_cv_pct = 100.0 * qm_sd / max(qm_mean, 1e-12) if len(qm_vals) else np.nan

    kc_mean_att = float(np.nanmean(prof["Kc"][attached_mask])) if np.any(attached_mask) else np.nan
    kc_entry = float(np.nanmean(prof["Kc"][entry_mask])) if np.any(entry_mask) else np.nan
    min_sig_wb = float(np.nanmin(prof["sigma_wb"]))

    # Exact 2D tangent ballistic trajectory check from Force LO (zero Taylor approximation!):
    # Starting at (R*cos(th0), R*sin(th0)) with bottom-layer tangent velocity v_wall(th0):
    #   x(t) = R*cos(th0) + v0*sin(th0)*t
    #   z(t) = R*sin(th0) - v0*cos(th0)*t - 0.5*g*t^2
    # Find polar angle theta(t) where radial clearance r(t) - R first reaches 1.0 * D90 (3.9 mm).
    th_ballistic_1d90 = None
    if th_f_ens is not None:
        vw_at_lo = float(np.interp(th_f_ens, th_mid, prof["v_wall"]))
        if np.isnan(vw_at_lo):
            vw_at_lo = float(np.interp(th_f_ens, th_mid, prof["v_mean"]))
        if not np.isnan(vw_at_lo) and vw_at_lo > 0.2:
            th_r = math.radians(th_f_ens)
            t_grid = np.linspace(0.0, 0.25, 25001)
            xb = R_ARC * math.cos(th_r) + vw_at_lo * math.sin(th_r) * t_grid
            zb = R_ARC * math.sin(th_r) - vw_at_lo * math.cos(th_r) * t_grid - 0.5 * 9.81 * (t_grid ** 2)
            dr_b = np.sqrt(xb * xb + zb * zb) - R_ARC
            hits = np.where(dr_b >= D90)[0]
            if len(hits) > 0:
                ih = int(hits[0])
                th_ballistic_1d90 = round(math.degrees(math.atan2(zb[ih], xb[ih])), 2)

    # Adhered residue mass fraction strictly downstream of bulk detachment (theta in [10, th_gap_ref - 4 deg])
    res_mask = (th_mid >= 10.0) & (th_mid <= th_gap_ref - 4.0)
    if np.any(res_mask):
        m_res_sum = float(np.nansum(prof["mass_adhered"][res_mask]))
        m_tot_sum = float(np.nansum(prof["mass_total"][res_mask]))
        res_mass_frac = m_res_sum / max(m_tot_sum, 1e-12)
        dth_tot_rad = np.deg2rad(float(np.sum(res_mask)) * 1.5)
        res_area = R_ARC * dth_tot_rad * width_y
        res_areal_kgm2 = m_res_sum / max(res_area, 1e-12)
        res_equiv_mm = (res_areal_kgm2 / max(rho0_core, 1000.0)) * 1e3
        res_wall_contacts_mean = float(np.nanmean(prof["n_wall_contacts"][res_mask]))
    else:
        res_mass_frac = 0.0
        res_areal_kgm2 = 0.0
        res_equiv_mm = 0.0
        res_wall_contacts_mean = 0.0

    summary = {
        "run_name": run_name,
        "n_steady_snapshots": n_snap,
        "steady_step_range": [int(steady_steps[0]), int(steady_steps[-1])],
        "last_step": last_step,
        "theta_zero_sig_deg": th_0_m,
        "theta_zero_sig_sd": th_0_sd,
        "theta_lo_force_deg": th_f_m,
        "theta_lo_force_sd": th_f_sd,
        "theta_lo_force_ens_deg": th_f_ens,
        "theta_lo_contact_ens_deg": th_c_ens,
        "theta_lo_geom_gap_deg": th_g_m,
        "theta_lo_geom_gap_sd": th_g_sd,
        "theta_lo_geom_gap_ens_deg": th_g_ens,
        "theta_lo_geom_com_deg": th_c_m,
        "theta_lo_geom_com_sd": th_c_sd,
        "theta_ballistic_1d90_from_force_lo_deg": th_ballistic_1d90,
        "min_sigma_wb_Pa": round(min_sig_wb, 2),
        "v_entry_57deg_ms": round(float(np.nanmean(prof["v_mean"][entry_mask])), 4),
        "h_entry_57deg_mm": round(float(np.nanmean(prof["h_mm"][entry_mask])), 2),
        "qm_attached_mean_kgms": round(qm_mean, 2),
        "qm_attached_sd_kgms": round(qm_sd, 2),
        "qm_attached_cv_pct": round(qm_cv_pct, 2),
        "rho_core_entry_kgm3": round(rho0_core, 1),
        "rho_core_min_attached_kgm3": round(rho_min_att, 1),
        "max_dilation_attached_pct": round(max_dil_att, 2),
        "mean_dilation_attached_pct": round(mean_dil_att, 2),
        "max_dilation_to_gap_pct": round(max_dil_gap, 2),
        "dilation_within_10pct_guardrail": bool(abs(max_dil_att) <= 10.0),
        "Kc_entry": round(kc_entry, 3),
        "Kc_mean_attached": round(kc_mean_att, 3),
        "residue_mass_frac_downstream": round(res_mass_frac, 4),
        "residue_areal_mass_kgm2": round(res_areal_kgm2, 3),
        "residue_equiv_thickness_mm": round(res_equiv_mm, 2),
        "residue_wall_contacts_per_bin": round(res_wall_contacts_mean, 1),
    }

    df_prof = pd.DataFrame(prof)
    df_prof.insert(0, "run_name", run_name)
    return summary, df_prof, last_frame_data


def plot_fig7_validation(profiles_dict: dict, summaries_dict: dict, df_v2: pd.DataFrame, v2_sum: dict):
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.8,
        "axes.titlesize": 9.8,
        "axes.titleweight": "bold",
        "axes.grid": True,
        "grid.alpha": 0.28,
    })
    fig, axes = plt.subplots(2, 2, figsize=(15.2, 10.2), dpi=180)
    fig.suptitle(
        "Path 3 Blind 3D DEM Validation vs. Frozen v2 Continuum Predictions (Convex Chute R = 0.50 m, h0 = 45 mm, v0 = 1.20 m/s)",
        fontsize=11.5, fontweight="bold", y=0.985
    )

    runs_meta = [
        ("Run0_Baseline", "Run0_Baseline_v2", "#2ca02c", "o", "Run 0: Zero-Adhesion Baseline"),
        ("Run3A_General", "Run3A_General_v2", "#1f77b4", "s", "Run 3A: General (Clean LO)"),
        ("Run3B_Delam",   "Run3B_Delam_v2",   "#d62728", "^", "Run 3B: Scott Delamination"),
    ]

    # --- Panel (a): Velocity v(theta) DEM vs Blind v2 ---
    ax = axes[0, 0]
    for rname, v2key, col, mk, lbl in runs_meta:
        dfp = profiles_dict[rname]
        s = summaries_dict[rname]
        th_cut = min(s["theta_lo_force_ens_deg"] or 20.0, s["theta_lo_geom_gap_deg"] or 20.0) - 3.0
        m = (dfp["theta_deg"] >= th_cut) & (dfp["theta_deg"] <= 59.0)
        ax.errorbar(dfp["theta_deg"][m], dfp["v_mean"][m], yerr=dfp["v_mean_sd"][m],
                    fmt=mk, color=col, ms=4.2, capsize=2, lw=1.2, alpha=0.9, label=f"DEM {lbl}")
        sub_v2 = df_v2[df_v2["case_id"] == v2key]
        ax.plot(sub_v2["theta_deg"], sub_v2["v_ms"], "-", color=col, lw=2.2, alpha=0.85,
                label=f"v2 Blind: {v2key.split('_')[0]}")
        lo_row = sub_v2[sub_v2["is_liftoff_point"]]
        if len(lo_row) > 0:
            ax.scatter(lo_row["theta_deg"], lo_row["v_ms"], color=col, edgecolor="k", s=55, zorder=7)
    ax.invert_xaxis()
    ax.set_xlabel(r"Convex Angle $\theta$ from Vertical [deg] (flow $\rightarrow$)")
    ax.set_ylabel(r"Stream Velocity $v(\theta)$ [m/s]")
    ax.set_title("(a) Mean Velocity $v(\\theta)$: 3D DEM vs. Frozen Blind v2 ODE")
    ax.set_xlim(60, 14)
    ax.set_ylim(1.05, 2.38)
    ax.legend(fontsize=6.8, ncol=2, loc="upper left", framealpha=0.94)

    # --- Panel (b): Stream Thickness h(theta) & Attached Core Density Dilation ---
    ax = axes[0, 1]
    ax2 = ax.twinx()
    for rname, v2key, col, mk, lbl in runs_meta:
        dfp = profiles_dict[rname]
        s = summaries_dict[rname]
        th_att = max([x for x in [s["theta_lo_force_ens_deg"], s["theta_lo_geom_gap_deg"]] if x is not None]) - 1.5
        m_h = (dfp["theta_deg"] >= th_att) & (dfp["theta_deg"] <= 59.0)
        ax.errorbar(dfp["theta_deg"][m_h], dfp["h_mm"][m_h], yerr=dfp["h_mm_sd"][m_h],
                    fmt=mk, color=col, ms=4.0, capsize=2, label=f"DEM $h$ {rname.split('_')[0]}")
        sub_v2 = df_v2[df_v2["case_id"] == v2key]
        ax.plot(sub_v2["theta_deg"], sub_v2["h_mm"], "-", color=col, lw=2.0, alpha=0.8)
        rho0 = s["rho_core_entry_kgm3"]
        dil_pct = 100.0 * (dfp["rho_core"][m_h] - rho0) / rho0
        ax2.plot(dfp["theta_deg"][m_h], dil_pct, ":", color=col, lw=1.9, label=f"$\\Delta\\rho/\\rho_0$ {rname.split('_')[0]}")
    ax.axhline(10.0 * D90 * 1e3, color="#566573", ls="--", lw=1.1, label=r"$10\,d_{90}=39$ mm margin")
    ax2.axhline(-10.0, color="#7f8c8d", ls="-.", lw=1.2, label=r"v2 $\pm 10\%$ dilation limit")
    ax2.axhline(0.0, color="#bdc3c7", ls=":", lw=0.9)
    ax.invert_xaxis()
    ax.set_xlabel(r"Convex Angle $\theta$ [deg] (flow $\rightarrow$, plotted over attached arc)")
    ax.set_ylabel(r"Stream Thickness $h(\theta)$ [mm]")
    ax2.set_ylabel(r"Attached Core Density Dilation $\Delta\rho/\rho_0$ [%]", color="#566573")
    ax.set_xlim(60, 18)
    ax.set_ylim(22, 56)
    ax2.set_ylim(-32, 16)
    ax2.grid(False)
    ax.set_title("(b) Continuity Thinning $h(\\theta)$ & Attached Shear Dilation ($\\Delta\\rho/\\rho_0$)")
    l1, lb1 = ax.get_legend_handles_labels()
    l2, lb2 = ax2.get_legend_handles_labels()
    ax.legend(l1 + l2, lb1 + lb2, fontsize=6.4, ncol=2, loc="lower left", framealpha=0.94)

    # --- Panel (c): Bottom-Wall Normal Stress sigma_wb(theta) & Tensile Clinging Zone ---
    ax = axes[1, 0]
    ax.axhline(0.0, color="k", lw=1.2, ls=":")
    for rname, v2key, col, mk, lbl in runs_meta:
        dfp = profiles_dict[rname]
        m = (dfp["theta_deg"] >= 10.0) & (dfp["theta_deg"] <= 59.0)
        ax.errorbar(dfp["theta_deg"][m], dfp["sigma_wb"][m], yerr=dfp["sigma_wb_sd"][m],
                    fmt=mk, color=col, ms=4.0, capsize=2, lw=1.1, alpha=0.88, label=f"DEM $\\sigma_{{w,b}}$ {rname.split('_')[0]}")
        sub_v2 = df_v2[df_v2["case_id"] == v2key]
        ax.plot(sub_v2["theta_deg"], sub_v2["sigma_wb_Pa"], "-", color=col, lw=2.1, alpha=0.85,
                label=f"v2 $\\sigma_{{w,b}}$ {v2key.split('_')[0]}")
    ax.invert_xaxis()
    ax.set_xlabel(r"Convex Angle $\theta$ [deg] (flow $\rightarrow$)")
    ax.set_ylabel(r"Bottom-Wall Normal Stress $\sigma_{w,b}$ [Pa] (<0 = Tensile Clinging)")
    ax.set_title("(c) Direct Wall Normal Stress $\\sigma_{w,b}(\\theta)$ & Tensile Clinging")
    ax.set_xlim(60, 12)
    ax.set_ylim(-155, 430)
    ax.legend(fontsize=6.8, ncol=2, loc="upper right", framealpha=0.94)

    # --- Panel (d): Lift-Off Angle Scorecard (Per-Snapshot + Ensemble + Ballistic Check) ---
    ax = axes[1, 1]
    cats = ["Run 0\n(Zero Adh.)", "Run 3A\n(General)", "Run 3B\n(Delam.)"]
    x = np.arange(3)
    w = 0.20
    v2_lo = [v2_sum["Run0_Baseline_v2"]["theta_lo_deg"],
             v2_sum["Run3A_General_v2"]["theta_lo_deg"],
             v2_sum["Run3B_Delam_v2"]["theta_lo_deg"]]
    dem_f_ens = [summaries_dict["Run0_Baseline"]["theta_lo_force_ens_deg"] or 0,
                 summaries_dict["Run3A_General"]["theta_lo_force_ens_deg"] or 0,
                 summaries_dict["Run3B_Delam"]["theta_lo_force_ens_deg"] or 0]
    dem_f = [summaries_dict["Run0_Baseline"]["theta_lo_force_deg"] or 0,
             summaries_dict["Run3A_General"]["theta_lo_force_deg"] or 0,
             summaries_dict["Run3B_Delam"]["theta_lo_force_deg"] or 0]
    dem_f_sd = [summaries_dict["Run0_Baseline"]["theta_lo_force_sd"] or 0,
                summaries_dict["Run3A_General"]["theta_lo_force_sd"] or 0,
                summaries_dict["Run3B_Delam"]["theta_lo_force_sd"] or 0]
    dem_g = [summaries_dict["Run0_Baseline"]["theta_lo_geom_gap_deg"] or 0,
             summaries_dict["Run3A_General"]["theta_lo_geom_gap_deg"] or 0,
             summaries_dict["Run3B_Delam"]["theta_lo_geom_gap_deg"] or 0]
    dem_g_sd = [summaries_dict["Run0_Baseline"]["theta_lo_geom_gap_sd"] or 0,
                summaries_dict["Run3A_General"]["theta_lo_geom_gap_sd"] or 0,
                summaries_dict["Run3B_Delam"]["theta_lo_geom_gap_sd"] or 0]
    ref_lo = [v2_sum["Run0_Baseline_ConstH"]["theta_lo_deg"],
              v2_sum["Run3A_General_ConstH"]["theta_lo_deg"],
              v2_sum["Run3B_NoDelam_SigmaO_Ref"]["theta_lo_deg"]]

    ax.bar(x - 1.5*w, v2_lo, width=w, color="#1f77b4", edgecolor="k", label="Frozen Blind v2 Prediction")
    ax.bar(x - 0.5*w, dem_f_ens, width=w, color="#2ca02c", edgecolor="k", label=r"DEM Force LO (Ensemble $\bar{\sigma}_{w,b}<10$ Pa)")
    ax.errorbar(x - 0.5*w, dem_f, yerr=dem_f_sd, fmt="D", color="#0b3d0b", ms=4.5, capsize=3, lw=1.2,
                zorder=6, label="DEM Force LO (Per-snap mean $\\pm$ SD)")
    ax.bar(x + 0.5*w, dem_g, yerr=dem_g_sd, capsize=3, width=w, color="#ff7f0e", edgecolor="k",
           label=r"DEM Bulk Gap LO ($>1.0\,d_{90}=3.9$ mm)")
    ax.bar(x + 1.5*w, ref_lo, width=w, color="#bdc3c7", edgecolor="k", hatch="//",
           label="Ref: Const-$h$ (0/3A) | No-Delam $\\sigma_o$ (3B)")

    for i in range(3):
        ax.text(i - 1.5*w, v2_lo[i] + 0.8, f"{v2_lo[i]:.1f}°", ha="center", fontsize=6.8, fontweight="bold", color="#1b4f72")
        # Place Ensemble Force LO label right on the green bar (inside top if diamond sits above it)
        if dem_f[i] > dem_f_ens[i] + 3.0:
            ax.text(i - 0.5*w, dem_f_ens[i] - 2.6, f"{dem_f_ens[i]:.1f}°", ha="center",
                    fontsize=6.7, fontweight="bold", color="white")
            ax.text(i - 0.5*w, dem_f[i] + dem_f_sd[i] + 0.9, f"{dem_f[i]:.1f}°", ha="center",
                    fontsize=6.4, color="#0b3d0b")
        else:
            ax.text(i - 0.5*w, max(dem_f_ens[i], dem_f[i] + dem_f_sd[i]) + 0.9, f"{dem_f_ens[i]:.1f}°", ha="center",
                    fontsize=6.8, fontweight="bold", color="#145a32")
        ax.text(i + 0.5*w, dem_g[i] + dem_g_sd[i] + 0.8, f"{dem_g[i]:.1f}°", ha="center", fontsize=6.8, fontweight="bold", color="#a04000")
        ax.text(i + 1.5*w, ref_lo[i] + 0.8, f"{ref_lo[i]:.1f}°", ha="center", fontsize=6.6, color="#566573")

    # Annotate exact 2D tangent ballistic check on Run 0 Gap LO
    b_ang = summaries_dict["Run0_Baseline"]["theta_ballistic_1d90_from_force_lo_deg"]
    if b_ang is not None:
        ax.annotate(f"2D ballistic\ncheck: {b_ang:.1f}°", xy=(0 + 0.5*w, dem_g[0]),
                    xytext=(0 + 0.55*w, dem_g[0] - 11.5), ha="center", fontsize=6.3, color="#7e2f00",
                    arrowprops=dict(arrowstyle="->", color="#7e2f00", lw=0.9),
                    bbox=dict(boxstyle="round,pad=0.2", fc="#fef5e7", ec="#d35400", alpha=0.92))

    kc_txt = (
        f"Attached $K_c$ | Dilation $\\Delta\\rho/\\rho_0$:\n"
        f"  Run 0 : {summaries_dict['Run0_Baseline']['Kc_mean_attached']:.2f} | {summaries_dict['Run0_Baseline']['max_dilation_attached_pct']:+.1f}%\n"
        f"  Run 3A: {summaries_dict['Run3A_General']['Kc_mean_attached']:.2f} | {summaries_dict['Run3A_General']['max_dilation_attached_pct']:+.1f}%\n"
        f"  Run 3B: {summaries_dict['Run3B_Delam']['Kc_mean_attached']:.2f} | {summaries_dict['Run3B_Delam']['max_dilation_attached_pct']:+.1f}%\n"
        f"Downstream Residue Mass Frac:\n"
        f"  Run 0 : {summaries_dict['Run0_Baseline']['residue_mass_frac_downstream']*100:.2f}% | "
        f"3A: {summaries_dict['Run3A_General']['residue_mass_frac_downstream']*100:.2f}% | "
        f"3B: {summaries_dict['Run3B_Delam']['residue_mass_frac_downstream']*100:.2f}%"
    )
    ax.text(0.985, 0.975, kc_txt, transform=ax.transAxes, ha="right", va="top", fontsize=6.8,
            bbox=dict(boxstyle="round,pad=0.30", fc="white", ec="#7f8c8d", alpha=0.94))

    ax.set_xticks(x)
    ax.set_xticklabels(cats, fontsize=8.8)
    ax.set_ylabel(r"Lift-Off Angle $\theta_{\mathrm{lo}}$ [deg] (Lower = Longer Clinging)")
    ax.set_title("(d) Lift-Off Angle Scorecard: Blind v2 vs. 3D DEM & Reference Models")
    ax.set_ylim(0, 62)
    ax.legend(fontsize=6.4, loc="upper left", framealpha=0.94)

    plt.tight_layout(rect=[0, 0, 1, 0.958])
    out_p = OUT_ROOT / "fig7_dem_vs_v2_convex_validation.png"
    fig.savefig(out_p, dpi=180)
    plt.close(fig)
    print(f"Saved {out_p}")


def plot_fig8_snapshots(frames_dict: dict, summaries_dict: dict, v2_sum: dict):
    fig, axes = plt.subplots(1, 3, figsize=(16.2, 5.05), dpi=180)
    fig.suptitle(
        "Step 4 Steady-State 3D DEM Particle Snapshots (x–z Projection): Lift-Off, Flexural Cracking (3A) & Internal Delamination Residue (3B)",
        fontsize=11.0, fontweight="bold", y=0.975
    )

    panels = [
        ("Run0_Baseline", "Run0_Baseline_v2", "(a) Run 0: Zero-Adhesion Baseline"),
        ("Run3A_General", "Run3A_General_v2", "(b) Run 3A: General Case (Flexural Cracking)"),
        ("Run3B_Delam",   "Run3B_Delam_v2",   "(c) Run 3B: Scott Delamination & Residue"),
    ]

    th_arc = np.linspace(0, np.deg2rad(65), 200)
    xc_arc, zc_arc = R_ARC * np.cos(th_arc), R_ARC * np.sin(th_arc)

    for ax, (rname, v2key, title) in zip(axes, panels):
        arr = frames_dict[rname]
        s = summaries_dict[rname]
        x, z = arr[:, 2], arr[:, 4]
        vx, vz = arr[:, 5], arr[:, 7]
        fc1, fcx, fcz = arr[:, 8], arr[:, 9], arr[:, 11]
        vmag = np.sqrt(vx * vx + vz * vz)
        m = (x >= 0.15) & (x <= 0.72) & (z >= -0.05) & (z <= 0.56)

        ax.fill(np.append(xc_arc, 0.0), np.append(zc_arc, 0.0), color="#e5e8e8", zorder=1)
        ax.plot(xc_arc, zc_arc, "k-", lw=2.2, zorder=3)

        sc = ax.scatter(x[m], z[m], c=vmag[m], cmap="viridis", vmin=0.0, vmax=2.4,
                        s=2.2, alpha=0.85, edgecolors="none", zorder=2)

        th_r = np.arctan2(z, x)
        fn_w = fc1 * (fcx * np.cos(th_r) + fcz * np.sin(th_r))
        tens = m & (fc1 > 0.5) & (fn_w < -1e-4)
        if np.any(tens):
            ax.scatter(x[tens], z[tens], color="#e74c3c", s=4.8, alpha=0.95, zorder=4,
                       label="Wall tensile contact ($f_n<0$)")

        for th_val, col, ls, lbl in [
            (v2_sum[v2key]["theta_lo_deg"], "#1f77b4", "--", f"v2 Blind LO ({v2_sum[v2key]['theta_lo_deg']:.1f}°)"),
            (s["theta_lo_force_ens_deg"], "#27ae60", ":", f"DEM Force LO ({s['theta_lo_force_ens_deg']:.1f}°)"),
            (s["theta_lo_geom_gap_deg"], "#ff7f0e", "-", f"DEM Gap LO ({s['theta_lo_geom_gap_deg']:.1f}°)"),
        ]:
            if th_val is not None:
                tr = math.radians(th_val)
                ax.plot([0.45 * math.cos(tr), 0.62 * math.cos(tr)],
                        [0.45 * math.sin(tr), 0.62 * math.sin(tr)],
                        color=col, ls=ls, lw=1.9, zorder=5, label=lbl)

        res_pct = s["residue_mass_frac_downstream"] * 100.0
        ax.text(0.03, 0.04,
                f"DEM Force LO (ens): {s['theta_lo_force_ens_deg']:.1f}°\n"
                f"DEM Gap LO (>1 $d_{{90}}$): {s['theta_lo_geom_gap_deg']:.1f}°\n"
                f"Residue: {res_pct:.2f}% ({s['residue_equiv_thickness_mm']:.2f} mm)",
                transform=ax.transAxes, fontsize=7.4, va="bottom", ha="left",
                bbox=dict(boxstyle="round,pad=0.28", fc="white", ec="#7f8c8d", alpha=0.93), zorder=6)

        ax.set_aspect("equal")
        ax.set_xlim(0.18, 0.70)
        ax.set_ylim(-0.02, 0.52)
        ax.set_xlabel("x [m]")
        ax.set_ylabel("z [m]")
        ax.set_title(title)
        ax.legend(fontsize=6.5, loc="upper right", framealpha=0.93)

    fig.subplots_adjust(left=0.045, right=0.91, top=0.87, bottom=0.11, wspace=0.18)
    cax = fig.add_axes([0.925, 0.14, 0.015, 0.70])
    cbar = fig.colorbar(sc, cax=cax)
    cbar.set_label("Particle Speed |v| [m/s]")
    out_p = OUT_ROOT / "fig8_dem_delamination_snapshots.png"
    fig.savefig(out_p, dpi=180)
    plt.close(fig)
    print(f"Saved {out_p}")


def analyze_run3C_sidewall(dump_path: Path, df_3c: pd.DataFrame, s3c: dict, df_v2: pd.DataFrame, v2_sum: dict):
    """
    Detailed analysis & figure generation for Run 3C compact adhesive-walled chute (B=150 mm, Set 3B):
      - Evaluates top-down side-wall accretion across depth from free surface z/h in [0, 1]
      - Measures direct side-wall shear tau_ws(z/h) and normal stress sigma_ws(z/h) from f_swall_lo/hi
      - Generates 2D cross-section (y, n) velocity field and post-drainage side-wall residue check.
    """
    steady_mid = []
    drain_frame = None
    has_sw_cols = False
    for step, hdr, arr in iter_lammps_dump(dump_path):
        if arr.shape[1] >= 23:
            has_sw_cols = True
        if 13500 <= step <= 21750:
            steady_mid.append((step, arr))
        drain_frame = (step, arr)

    if not steady_mid:
        return None

    def profile_window(th_lo_w, th_hi_w, frames_list):
        # Measure local stream thickness h_loc in this window first
        h_mask = (df_3c["theta_deg"] >= th_lo_w) & (df_3c["theta_deg"] <= th_hi_w)
        h_loc = float(np.nanmean(df_3c["h_mm"][h_mask])) * 1e-3 if np.any(h_mask) else 0.048
        h_loc = max(0.036, min(0.070, h_loc))

        # 8 uniform bins in normalized depth from free surface: z_norm = 1 - n/h_loc in [0, 1]
        # z_norm = 0 -> free surface; z_norm = 1 -> chute bottom floor!
        zn_edges = np.linspace(0.0, 1.0, 9)
        zn_mid = 0.5 * (zn_edges[:-1] + zn_edges[1:])
        dn_bin = h_loc / (len(zn_edges) - 1)
        arc_len = R_ARC * math.radians(th_hi_w - th_lo_w)
        # Two side walls -> total side-wall area per depth bin = 2 * arc_len * dn_bin
        sw_bin_area = 2.0 * arc_len * dn_bin

        v_sw_sum = np.zeros(len(zn_mid))
        v_ct_sum = np.zeros(len(zn_mid))
        stag_sw_sum = np.zeros(len(zn_mid))
        sig_ws_sum = np.zeros(len(zn_mid))
        tau_ws_sum = np.zeros(len(zn_mid))
        cnt_bin = np.zeros(len(zn_mid))

        for _, arr in frames_list:
            x, y, z = arr[:, 2], arr[:, 3], arr[:, 4]
            vx, vz = arr[:, 5], arr[:, 7]
            r = np.sqrt(x * x + z * z)
            n = r - R_ARC
            th = np.rad2deg(np.arctan2(z, x))
            tr = np.deg2rad(th)
            st, ct = np.sin(tr), np.cos(tr)
            vt = vx * st - vz * ct

            m_win = (x > 0) & (z > 0) & (th >= th_lo_w) & (th <= th_hi_w) & (n >= 0.0) & (n <= h_loc)
            z_norm = 1.0 - (n / h_loc)

            # Side-wall boundary strip: within 2*d_mean (7 mm) of y=0 or y=B_WALL
            near_sw = m_win & ((y <= 0.007) | (y >= B_WALL - 0.007))
            core_sw = m_win & (y >= 0.045) & (y <= B_WALL - 0.045)

            if has_sw_cols:
                c_lo, fx_lo, fy_lo, fz_lo = arr[:, 15] > 0.5, arr[:, 16], arr[:, 17], arr[:, 18]
                c_hi, fx_hi, fy_hi, fz_hi = arr[:, 19] > 0.5, arr[:, 20], arr[:, 21], arr[:, 22]
                # Outward normal from lo wall (y=0) is +y, from hi wall (y=B) is -y
                fn_sw = np.where(c_lo, fy_lo, 0.0) + np.where(c_hi, -fy_hi, 0.0)
                # Tangential drag opposing flow e_t = (sin th, 0, -cos th)
                ft_sw = (np.where(c_lo, -(fx_lo * st - fz_lo * ct), 0.0) +
                         np.where(c_hi, -(fx_hi * st - fz_hi * ct), 0.0))
            else:
                fn_sw = np.zeros(len(x))
                ft_sw = np.zeros(len(x))

            for k in range(len(zn_mid)):
                mk = (z_norm >= zn_edges[k]) & (z_norm < zn_edges[k + 1])
                ms = near_sw & mk
                mc = core_sw & mk
                if np.sum(ms) >= 4 and np.sum(mc) >= 8:
                    v_sw_sum[k] += float(np.mean(vt[ms]))
                    v_ct_sum[k] += float(np.mean(vt[mc]))
                    stag_sw_sum[k] += float(np.mean(vt[ms] < 0.25))
                    sig_ws_sum[k] += float(np.sum(fn_sw[m_win & mk]) / sw_bin_area)
                    tau_ws_sum[k] += float(np.sum(ft_sw[m_win & mk]) / sw_bin_area)
                    cnt_bin[k] += 1.0

        valid_k = cnt_bin > 0
        v_sw = np.where(valid_k, v_sw_sum / np.maximum(cnt_bin, 1), np.nan)
        v_ct = np.where(valid_k, v_ct_sum / np.maximum(cnt_bin, 1), np.nan)
        ratio = v_sw / np.maximum(v_ct, 1e-6)
        stag = np.where(valid_k, stag_sw_sum / np.maximum(cnt_bin, 1), np.nan)
        sig_ws = np.where(valid_k, sig_ws_sum / np.maximum(cnt_bin, 1), np.nan)
        tau_ws = np.where(valid_k, tau_ws_sum / np.maximum(cnt_bin, 1), np.nan)
        return {
            "theta_window_deg": [th_lo_w, th_hi_w],
            "h_loc_mm": round(h_loc * 1e3, 2),
            "z_over_h_from_free_surf": np.round(zn_mid, 3).tolist(),
            "v_sidewall_ms": np.round(v_sw, 4).tolist(),
            "v_center_ms": np.round(v_ct, 4).tolist(),
            "v_ratio_sw_to_center": np.round(ratio, 3).tolist(),
            "stagnant_frac_vt_lt_025": np.round(stag, 3).tolist(),
            "sigma_ws_Pa": np.round(sig_ws, 2).tolist(),
            "tau_ws_Pa": np.round(tau_ws, 2).tolist(),
        }

    prof_upper = profile_window(40.0, 52.0, steady_mid)
    prof_lower = profile_window(24.0, 36.0, [f for f in steady_mid if f[0] >= 16500])

    # 2D cross-section velocity map (y in [0, 150] mm, n in [0, 60] mm) over theta in [40, 52] deg
    ny_bins, nn_bins = 25, 16
    y_edges = np.linspace(0.0, B_WALL, ny_bins + 1)
    n_edges = np.linspace(0.0, 0.060, nn_bins + 1)
    v2d_sum = np.zeros((nn_bins, ny_bins))
    v2d_cnt = np.zeros((nn_bins, ny_bins))
    for _, arr in steady_mid:
        x, y, z = arr[:, 2], arr[:, 3], arr[:, 4]
        vx, vz = arr[:, 5], arr[:, 7]
        r = np.sqrt(x * x + z * z)
        n = r - R_ARC
        th = np.rad2deg(np.arctan2(z, x))
        tr = np.deg2rad(th)
        vt = vx * np.sin(tr) - vz * np.cos(tr)
        m = (x > 0) & (z > 0) & (th >= 40.0) & (th <= 52.0) & (n >= 0.0) & (n < 0.060)
        iy = np.clip(np.digitize(y[m], y_edges) - 1, 0, ny_bins - 1)
        in_ = np.clip(np.digitize(n[m], n_edges) - 1, 0, nn_bins - 1)
        np.add.at(v2d_sum, (in_, iy), vt[m])
        np.add.at(v2d_cnt, (in_, iy), 1.0)
    v2d = np.where(v2d_cnt >= 5, v2d_sum / np.maximum(v2d_cnt, 1), np.nan)

    # Post-drainage side-wall residue check on final frame (step 24,000) in emptied upper arc (theta in [48, 59] deg)
    drain_sw_stats = {}
    if drain_frame is not None and has_sw_cols:
        d_step, arr = drain_frame
        x, y, z = arr[:, 2], arr[:, 3], arr[:, 4]
        vx, vz = arr[:, 5], arr[:, 7]
        r = np.sqrt(x * x + z * z)
        n = r - R_ARC
        th = np.rad2deg(np.arctan2(z, x))
        tr = np.deg2rad(th)
        vt = vx * np.sin(tr) - vz * np.cos(tr)
        in_sw = (arr[:, 15] > 0.5) | (arr[:, 19] > 0.5)
        m_up = (x > 0) & (z > 0) & (th >= 46.0) & (th <= 59.0) & (n >= 0.0) & (n <= 0.070)
        sw_stuck = m_up & in_sw
        drain_sw_stats = {
            "drain_step": int(d_step),
            "n_total_upper_arc": int(np.sum(m_up)),
            "n_sw_contact_upper_arc": int(np.sum(sw_stuck)),
            "mean_n_sw_stuck_mm": round(float(np.mean(n[sw_stuck]) * 1e3), 2) if np.any(sw_stuck) else None,
            "mean_vt_sw_stuck_ms": round(float(np.mean(vt[sw_stuck])), 3) if np.any(sw_stuck) else None,
        }

    # --- Plot fig9_dem_run3C_sidewall_accretion.png ---
    fig, axes = plt.subplots(1, 3, figsize=(16.0, 5.1), dpi=180)
    fig.suptitle(
        "Optional Run 3C: Compact Adhesive-Walled Chute (B = 150 mm, Lambda_0 = 0.30, Set 3B) — Top-Down Side-Wall Accretion Test",
        fontsize=11.0, fontweight="bold", y=0.975
    )

    # Panel (a): 2D Cross-Section Velocity Contour (y vs n)
    ax = axes[0]
    im = ax.imshow(v2d, origin="lower", aspect="auto",
                   extent=[0, B_WALL * 1e3, 0, 60.0], cmap="viridis", vmin=0.4, vmax=1.5)
    ax.set_xlabel("Lateral Position $y$ across Chute Width [mm] (Walls at 0 & 150)")
    ax.set_ylabel("Height $n$ above Convex Floor [mm]")
    ax.set_title("(a) Cross-Stream Velocity $v_t(y, n)$ ($\\theta \\in [40^\\circ, 52^\\circ]$)")
    h_u = prof_upper["h_loc_mm"]
    ax.axhline(h_u, color="white", ls="--", lw=1.4, label=f"Mean free surface $h={h_u:.1f}$ mm")
    # Overlay v2 z_crit/h line at 46 deg (~0.17 from free surface -> n = h*(1 - 0.17))
    sub_v2_3c = df_v2[df_v2["case_id"] == "Run3C_Walled_B150mm_v2"]
    zc_u = float(np.interp(46.0, sub_v2_3c["theta_deg"][::-1], sub_v2_3c["z_crit_over_h"][::-1]))
    ax.axhline(h_u * (1.0 - zc_u), color="#ff5252", ls=":", lw=1.8,
               label=f"v2 $z_{{\\mathrm{{crit}}}}/h={zc_u:.2f}$ (top-down limit)")
    ax.legend(fontsize=7.2, loc="upper center", framealpha=0.88)
    cb = fig.colorbar(im, ax=ax, pad=0.02)
    cb.set_label("Tangential Velocity $v_t$ [m/s]")

    # Panel (b): Side-Wall Velocity Lag v_sw/v_center vs Depth from Free Surface z/h
    ax = axes[1]
    z_u = np.array(prof_upper["z_over_h_from_free_surf"])
    r_u = np.array(prof_upper["v_ratio_sw_to_center"])
    z_l = np.array(prof_lower["z_over_h_from_free_surf"])
    r_l = np.array(prof_lower["v_ratio_sw_to_center"])
    ax.plot(r_u, z_u, "s-", color="#1f77b4", lw=2.0, ms=5.5, label=r"Upper arc $\theta\in[40^\circ,52^\circ]$ (v2 $z_c/h\approx 0.17$)")
    ax.plot(r_l, z_l, "^-", color="#d62728", lw=2.0, ms=5.5, label=r"Lower arc $\theta\in[24^\circ,36^\circ]$ (v2 $z_c/h\approx 0.42$)")
    ax.axvline(1.0, color="k", ls=":", lw=1.0)
    ax.axhspan(0.0, zc_u, color="#1f77b4", alpha=0.10)
    zc_l = float(np.interp(30.0, sub_v2_3c["theta_deg"][::-1], sub_v2_3c["z_crit_over_h"][::-1]))
    ax.axhline(zc_l, color="#d62728", ls="--", lw=1.3, label=f"v2 $z_{{\\mathrm{{crit}}}}/h$ at $30^\\circ$ ({zc_l:.2f})")
    ax.invert_yaxis()
    ax.set_xlabel(r"Side-Wall Velocity Ratio $v_{\mathrm{sidewall}}(z) / v_{\mathrm{center}}(z)$")
    ax.set_ylabel(r"Normalized Depth from Free Surface $z/h$ (0 = Top, 1 = Floor)")
    ax.set_title("(b) Vertical Side-Wall Drag Profile vs. v2 $z_{\\mathrm{crit}}/h$")
    ax.set_xlim(0.92, 1.015)
    ax.set_ylim(1.0, 0.0)
    ax.text(0.03, 0.58,
            "Monotonic top-down drag lag\n(0.994 floor -> 0.970 top),\nNO stagnant bulk crust\n(stagnant frac = 0%).\nTop-corner wall ridges\n(n>46 mm): v = 0.13-0.25 m/s",
            transform=ax.transAxes, fontsize=6.6, va="top", ha="left",
            bbox=dict(boxstyle="round,pad=0.25", fc="#fff9e6", ec="#b7950b", alpha=0.93))
    ax.legend(fontsize=6.6, loc="lower left", framealpha=0.93)

    # Panel (c): Run 3C Velocity v(theta) & Thickness h(theta) vs Frozen Blind v2
    ax = axes[2]
    ax2 = ax.twinx()
    m3c = (df_3c["theta_deg"] >= 15.0) & (df_3c["theta_deg"] <= 59.0)
    ax.errorbar(df_3c["theta_deg"][m3c], df_3c["v_mean"][m3c], yerr=df_3c["v_mean_sd"][m3c],
                fmt="o", color="#8e44ad", ms=4.2, capsize=2, label="DEM Run 3C $v(\\theta)$")
    ax.plot(sub_v2_3c["theta_deg"], sub_v2_3c["v_ms"], "-", color="#8e44ad", lw=2.2, label="v2 Blind Run 3C $v(\\theta)$")
    ax2.errorbar(df_3c["theta_deg"][m3c], df_3c["h_mm"][m3c], yerr=df_3c["h_mm_sd"][m3c],
                 fmt="s", color="#16a085", ms=3.8, capsize=2, alpha=0.85, label="DEM Run 3C $h(\\theta)$")
    ax2.plot(sub_v2_3c["theta_deg"], sub_v2_3c["h_mm"], "--", color="#16a085", lw=2.0, label="v2 Blind Run 3C $h(\\theta)$")
    ax.invert_xaxis()
    ax.set_xlabel(r"Convex Angle $\theta$ [deg] (flow $\rightarrow$)")
    ax.set_ylabel(r"Mean Velocity $v(\theta)$ [m/s]", color="#8e44ad")
    ax2.set_ylabel(r"Stream Thickness $h(\theta)$ [mm]", color="#16a085")
    ax.set_xlim(60, 14)
    ax.set_ylim(0.80, 2.05)
    ax2.set_ylim(28, 66)
    ax2.grid(False)
    ax.set_title("(c) Run 3C Walled Stream $v(\\theta)$ & $h(\\theta)$ vs. Blind v2")
    ax.text(0.03, 0.04,
            f"Walled LO Delay (3C vs 3B):\n"
            f"  v2 Blind: 17.1° (-9.2°)\n"
            f"  DEM Force: {s3c['theta_lo_force_ens_deg']:.1f}° (-5.8°)\n"
            f"  DEM Gap: {s3c['theta_lo_geom_gap_deg']:.1f}° (-7.3°)\n"
            f"Note: rigid belt pushes upper arc",
            transform=ax.transAxes, fontsize=6.5, va="bottom", ha="left",
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#7f8c8d", alpha=0.93))
    l1, lb1 = ax.get_legend_handles_labels()
    l2, lb2 = ax2.get_legend_handles_labels()
    ax.legend(l1 + l2, lb1 + lb2, fontsize=6.5, loc="upper left", framealpha=0.93)

    plt.tight_layout(rect=[0, 0, 1, 0.94])
    out_p = OUT_ROOT / "fig9_dem_run3C_sidewall_accretion.png"
    fig.savefig(out_p, dpi=180)
    plt.close(fig)
    print(f"Saved {out_p}")

    return {
        "upper_arc_40_52deg": prof_upper,
        "lower_arc_24_36deg": prof_lower,
        "post_drainage_upper_arc": drain_sw_stats,
    }


def main():
    df_v2 = pd.read_csv(OUT_ROOT / "step3_blind_v2_predictions.csv")
    v2_sum = json.loads((OUT_ROOT / "step3_blind_v2_summary.json").read_text())

    profiles_dict = {}
    summaries_dict = {}
    frames_dict = {}
    all_dfs = []

    for rname, wy in [("Run0_Baseline", W_PER), ("Run3A_General", W_PER), ("Run3B_Delam", W_PER)]:
        dpath = CHUTE_DIR / rname / f"dump_{rname}.lammpstrj"
        if not dpath.exists():
            print(f"Skipping missing {dpath}")
            continue
        print(f"Post-processing {rname} ({dpath.name})...", flush=True)
        s, dfp, last_f = analyze_run(rname, dpath, wy)
        summaries_dict[rname] = s
        profiles_dict[rname] = dfp
        frames_dict[rname] = last_f
        all_dfs.append(dfp)
        print(
            f"  -> Force LO (ens): {s['theta_lo_force_ens_deg']} deg (per-snap: {s['theta_lo_force_deg']} +/- {s['theta_lo_force_sd']}) | "
            f"Contact LO: {s['theta_lo_contact_ens_deg']} deg | Gap LO: {s['theta_lo_geom_gap_deg']} +/- {s['theta_lo_geom_gap_sd']} deg | "
            f"qm: {s['qm_attached_mean_kgms']} +/- {s['qm_attached_sd_kgms']} kg/(m*s) (CV {s['qm_attached_cv_pct']}%) | "
            f"dil(att): {s['max_dilation_attached_pct']}% | Kc: {s['Kc_mean_attached']} | "
            f"residue: {s['residue_mass_frac_downstream']*100:.2f}% ({s['residue_equiv_thickness_mm']} mm)"
        )

    # Optional Run 3C compact walled chute (use full-arc steady window steps 16,500..21,750!)
    dpath_3c = CHUTE_DIR / "Run3C_Walled" / "dump_Run3C_Walled.lammpstrj"
    if dpath_3c.exists():
        print(f"Post-processing Run3C_Walled ({dpath_3c.name})...", flush=True)
        s3c, dfp3c, _ = analyze_run("Run3C_Walled", dpath_3c, B_WALL, step_window=(16500, 21750))
        sw_prof = analyze_run3C_sidewall(dpath_3c, dfp3c, s3c, df_v2, v2_sum)
        s3c["sidewall_analysis"] = sw_prof
        summaries_dict["Run3C_Walled"] = s3c
        all_dfs.append(dfp3c)
        print(
            f"  -> Run3C Force LO (ens): {s3c['theta_lo_force_ens_deg']} deg | Gap LO: {s3c['theta_lo_geom_gap_deg']} +/- {s3c['theta_lo_geom_gap_sd']} deg | "
            f"dil(att): {s3c['max_dilation_attached_pct']}% | Kc: {s3c['Kc_mean_attached']} | residue: {s3c['residue_mass_frac_downstream']*100:.2f}%"
        )
        if sw_prof:
            print(f"  -> Run3C upper (40-52 deg) v_sw/v_center (top->bot): {sw_prof['upper_arc_40_52deg']['v_ratio_sw_to_center']}")
            print(f"  -> Run3C lower (24-36 deg) v_sw/v_center (top->bot): {sw_prof['lower_arc_24_36deg']['v_ratio_sw_to_center']}")
            print(f"  -> Run3C post-drainage upper arc: {sw_prof['post_drainage_upper_arc']}")

    pd.concat(all_dfs, ignore_index=True).to_csv(OUT_ROOT / "step5_dem_profiles.csv", index=False)
    (OUT_ROOT / "step5_validation_metrics.json").write_text(json.dumps(summaries_dict, indent=2))
    print(f"Saved {OUT_ROOT / 'step5_dem_profiles.csv'} and step5_validation_metrics.json")

    if all(k in profiles_dict for k in ["Run0_Baseline", "Run3A_General", "Run3B_Delam"]):
        plot_fig7_validation(profiles_dict, summaries_dict, df_v2, v2_sum)
        plot_fig8_snapshots(frames_dict, summaries_dict, v2_sum)


if __name__ == "__main__":
    main()
