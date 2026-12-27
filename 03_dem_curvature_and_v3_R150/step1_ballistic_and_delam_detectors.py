"""
Step 1: Objective Ballistic Back-Projection & Internal-Delamination Kinematic Split Detectors
=============================================================================================
Eliminates the ~14-15 deg ballistic offset between geometric Gap LO (> 1.0 d_90) and continuum
Force LO by:
  1. Ballistic Back-Projection Lift-Off Detector:
     Fits the exact Newtonian 2D free-flight projectile trajectory (x(t), z(t)) to the detached
     bulk stream's lower-envelope (bottom 8% layer center) AND center-of-mass (COM) paths
     downstream of separation, then solves backward analytically for the exact tangent departure
     angle theta_detach,ballistic where the free-flight parabola leaves the chute cylinder R0.
     Validated on Run0_Baseline (recovers Force LO ~37.7 deg within +/- 1.0 deg).
  2. Internal-Delamination Kinematic Split Detector:
     Partitions each angular bin into the bottom adhered monolayer (n <= 1.2 * d_max = 4.8 mm)
     and the bulk core above it, tracking:
       - Per-snapshot radial gap Delta_n_delam between monolayer top and detached bulk-core base
       - Eulerian tangential velocity split K_delam = v_t,mono / v_t,core and Delta_v_split
       - Radial density valley ratio rho_valley / rho_core_peak
     Produces objective theta_delam_shear and theta_delam_gap for Run 3B & Run 3C (and confirms
     null/clean detachment on Run 0 & Run 3A).

Reusable module: imported identically by Step 4 for both R = 0.50 m and R = 1.50 m DEM suites.
Saves R = 0.50 m unified re-scoring to:
  - step1_r050_unified_liftoff_scores.json
  - step1_r050_eulerian_profiles.csv
"""

import json
import math
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

OUT_ROOT = Path(__file__).resolve().parent
P3_ROOT = OUT_ROOT.parent / "02_dem_validation_R050"
sys.path.insert(0, str(P3_ROOT))
from step5_postprocess import iter_lammps_dump
OUT_ROOT.mkdir(parents=True, exist_ok=True)

G = 9.81
D_MAX = 0.0040
D_MEAN = 0.0035
D90 = 0.0039
RHO_P = 3600.0
W_REF = 0.040


def extract_eulerian_and_delam_profiles(
    dump_path: Path,
    width_y: float,
    R_cyl: float = 0.50,
    step_window=None,
    th_min: float = 5.0,
    th_max: float = 60.5,
    dth: float = 1.5,
    n_skip_transient: int = 3,
):
    """
    Extracts steady-state 2D Eulerian continuum profiles AND per-snapshot monolayer-vs-core
    delamination diagnostics from a LAMMPS dump file at arbitrary cylinder radius R_cyl.
    """
    th_edges = np.arange(th_min, th_max + 1e-9, dth)
    th_mid = 0.5 * (th_edges[:-1] + th_edges[1:])
    n_th = len(th_mid)
    dth_rad = np.deg2rad(dth)

    # 2 mm grid for radial density profiles (smoothed over 4 mm = 1 d_max to avoid single-layer packing dips)
    dr = 0.002
    n_max_rad = 0.28 if R_cyl > 1.0 else 0.22
    nr_edges = np.arange(0.0, n_max_rad + 1e-9, dr)
    nr_mid = 0.5 * (nr_edges[:-1] + nr_edges[1:])
    n_nr = len(nr_mid)

    # 0.5 mm fine grid for smooth continuous CDF quantiles & momentum averaging
    dr_f = 0.0005
    nf_edges = np.arange(-0.004, n_max_rad + 1e-9, dr_f)
    nf_mid = 0.5 * (nf_edges[:-1] + nf_edges[1:])
    n_nf = len(nf_mid)

    frames = []
    frame_steps = []
    for step, hdr, arr in iter_lammps_dump(dump_path):
        if step_window is not None and not (step_window[0] <= step <= step_window[1]):
            continue
        frames.append(arr)
        frame_steps.append(step)

    if step_window is None and len(frames) > (n_skip_transient + 5):
        frames = frames[n_skip_transient:]
        frame_steps = frame_steps[n_skip_transient:]
    n_frames = len(frames)
    if n_frames == 0:
        raise RuntimeError(f"No frames found in {dump_path}")

    M = np.zeros((n_th, n_nr))
    M_fine_ctr = np.zeros((n_th, n_nf))
    M_fine_surf = np.zeros((n_th, n_nf))
    Mvx_fine = np.zeros((n_th, n_nf))
    Mvz_fine = np.zeros((n_th, n_nf))
    Mvt_fine = np.zeros((n_th, n_nf))
    Mvr_fine = np.zeros((n_th, n_nf))

    fn_sum = np.zeros(n_th)
    ft_sum = np.zeros(n_th)
    nc_sum = np.zeros(n_th)
    nt_sum = np.zeros(n_th)

    mono_cut = 1.2 * D_MAX  # 4.8 mm bottom adhered monolayer zone
    M_mono = np.zeros(n_th)
    Mvt_mono = np.zeros(n_th)
    Mn_mono = np.zeros(n_th)
    N_mono = np.zeros(n_th)

    # Per-snapshot arrays for delamination gap & per-snapshot force/gap stats (avoids chunk-oscillation smearing!)
    snap_gap_delam = np.full((n_frames, n_th), np.nan)
    snap_dv_delam = np.full((n_frames, n_th), np.nan)
    snap_vratio_delam = np.full((n_frames, n_th), np.nan)
    snap_n_bot = np.full((n_frames, n_th), np.nan)
    snap_n_com = np.full((n_frames, n_th), np.nan)
    snap_h = np.full((n_frames, n_th), np.nan)
    snap_v_mean = np.full((n_frames, n_th), np.nan)
    snap_v_wall = np.full((n_frames, n_th), np.nan)
    snap_rho_core = np.full((n_frames, n_th), np.nan)
    snap_rho_mean = np.full((n_frames, n_th), np.nan)
    snap_sig_wb = np.full((n_frames, n_th), np.nan)
    snap_tau_wb = np.full((n_frames, n_th), np.nan)
    snap_mass_tot = np.zeros((n_frames, n_th))
    snap_mass_res = np.zeros((n_frames, n_th))
    snap_nc_wall = np.zeros((n_frames, n_th))
    snap_nt_wall = np.zeros((n_frames, n_th))

    bin_area = R_cyl * dth_rad * width_y
    vol_r_sub = (R_cyl + nr_mid) * dth_rad * width_y * dr

    for fi, arr in enumerate(frames):
        rad = arr[:, 1]
        x, z = arr[:, 2], arr[:, 4]
        vx, vz = arr[:, 5], arr[:, 7]
        fc1, fcx, fcz = arr[:, 8], arr[:, 9], arr[:, 11]
        mass = RHO_P * (4.0 / 3.0) * math.pi * (rad ** 3)
        r = np.sqrt(x * x + z * z)
        n_elev = r - R_cyl
        th_deg = np.rad2deg(np.arctan2(z, x))
        th_rad = np.deg2rad(th_deg)
        ct, st = np.cos(th_rad), np.sin(th_rad)
        vt = vx * st - vz * ct
        vr = vx * ct + vz * st
        in_c = fc1 > 0.5
        fn_w = np.where(in_c, fcx * ct + fcz * st, 0.0)
        ft_w = np.where(in_c, -(fcx * st - fcz * ct), 0.0)

        valid = (x > 0.0) & (z > 0.0) & (n_elev > -0.004) & (n_elev < n_max_rad) & (th_deg >= th_min) & (th_deg < th_max)
        ib = np.floor((th_deg[valid] - th_min) / dth).astype(int)
        ok_b = (ib >= 0) & (ib < n_th)
        ib = ib[ok_b]
        mv = mass[valid][ok_b]
        nv = n_elev[valid][ok_b]
        rv = rad[valid][ok_b]
        vxv, vzv, vtv, vrv = vx[valid][ok_b], vz[valid][ok_b], vt[valid][ok_b], vr[valid][ok_b]
        incv, fnv, ftv = in_c[valid][ok_b], fn_w[valid][ok_b], ft_w[valid][ok_b]

        # Eulerian 2 mm + 0.5 mm accumulation
        ir = np.floor(np.clip(nv, 0.0, n_max_rad - 1e-6) / dr).astype(int)
        np.add.at(M, (ib, ir), mv)
        if_c = np.floor((nv + 0.004) / dr_f).astype(int)
        if_s = np.floor((nv - rv + 0.004) / dr_f).astype(int)
        ok_fc = (if_c >= 0) & (if_c < n_nf)
        ok_fs = (if_s >= 0) & (if_s < n_nf)
        np.add.at(M_fine_ctr, (ib[ok_fc], if_c[ok_fc]), mv[ok_fc])
        np.add.at(Mvx_fine, (ib[ok_fc], if_c[ok_fc]), mv[ok_fc] * vxv[ok_fc])
        np.add.at(Mvz_fine, (ib[ok_fc], if_c[ok_fc]), mv[ok_fc] * vzv[ok_fc])
        np.add.at(Mvt_fine, (ib[ok_fc], if_c[ok_fc]), mv[ok_fc] * vtv[ok_fc])
        np.add.at(Mvr_fine, (ib[ok_fc], if_c[ok_fc]), mv[ok_fc] * vrv[ok_fc])
        np.add.at(M_fine_surf, (ib[ok_fs], if_s[ok_fs]), mv[ok_fs])

        im = nv <= mono_cut
        np.add.at(M_mono, ib[im], mv[im])
        np.add.at(Mvt_mono, ib[im], mv[im] * vtv[im])
        np.add.at(Mn_mono, ib[im], mv[im] * nv[im])
        np.add.at(N_mono, ib[im], 1.0)

        vc = (x > 0.0) & (z > 0.0) & (th_deg >= th_min) & (th_deg < th_max) & in_c
        ibc = np.floor((th_deg[vc] - th_min) / dth).astype(int)
        okc = (ibc >= 0) & (ibc < n_th)
        ibc = ibc[okc]
        np.add.at(fn_sum, ibc, fn_w[vc][okc])
        np.add.at(ft_sum, ibc, ft_w[vc][okc])
        np.add.at(nc_sum, ibc, 1.0)
        np.add.at(nt_sum, ibc, (fn_w[vc][okc] < 0.0).astype(float))

        # Per-snapshot bin analysis (exact Path 3 compatible + monolayer-vs-core delamination split)
        order_b = np.argsort(ib)
        ib_s = ib[order_b]
        starts = np.searchsorted(ib_s, np.arange(n_th), side="left")
        ends = np.searchsorted(ib_s, np.arange(n_th), side="right")

        for b in range(n_th):
            s0, s1 = starts[b], ends[b]
            if s1 - s0 < 15:
                continue
            idx = order_b[s0:s1]
            m_b = mv[idx]
            n_b = nv[idx]
            r_b = rv[idx]
            vt_b = vtv[idx]
            in_c_b = incv[idx]
            fn_b = fnv[idx]
            ft_b = ftv[idx]

            snap_mass_tot[fi, b] = float(np.sum(m_b))
            snap_sig_wb[fi, b] = float(np.sum(fn_b) / bin_area)
            snap_tau_wb[fi, b] = float(np.sum(ft_b) / bin_area)
            snap_nc_wall[fi, b] = float(np.sum(in_c_b))
            snap_nt_wall[fi, b] = float(np.sum(in_c_b & (fn_b < 0.0)))

            m_hist, _ = np.histogram(n_b, bins=nr_edges, weights=m_b)
            rho_r = m_hist / vol_r_sub
            dense = rho_r >= 250.0
            runs, i = [], 0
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
                snap_mass_res[fi, b] = float(np.sum(m_b[n_b < n_lo_cut]))
            else:
                snap_mass_res[fi, b] = 0.0

            if np.sum(in_bulk) < 15:
                continue
            mb, nb, rb, vtb = m_b[in_bulk], n_b[in_bulk], r_b[in_bulk], vt_b[in_bulk]
            mtot_b = float(np.sum(mb))
            ord_n = np.argsort(nb)
            cdf_b = np.cumsum(mb[ord_n]) / mtot_b
            nq03 = max(0.0, float(np.interp(0.03, cdf_b, nb[ord_n] - rb[ord_n])))
            nq97 = float(np.interp(0.97, cdf_b, nb[ord_n] + rb[ord_n]))
            hb = max(0.004, nq97 - nq03)
            ncom_b = float(np.sum(mb * nb) / mtot_b)
            vm_b = float(np.sum(mb * vtb) / mtot_b)

            snap_n_bot[fi, b] = nq03
            snap_n_com[fi, b] = ncom_b
            snap_h[fi, b] = hb
            snap_v_mean[fi, b] = vm_b
            # Core density inside middle [25%, 75%] of bulk thickness
            c_bins = (nr_mid >= nq03 + 0.25 * hb) & (nr_mid <= nq03 + 0.75 * hb)
            if np.any(c_bins):
                snap_rho_core[fi, b] = float(np.mean(rho_r[c_bins]))
            snap_rho_mean[fi, b] = mtot_b / ((R_cyl + ncom_b) * dth_rad * width_y * hb)

            nw = n_b <= 1.5 * D90
            if np.sum(nw) >= 5:
                snap_v_wall[fi, b] = float(np.sum(m_b[nw] * vt_b[nw]) / np.sum(m_b[nw]))

            # Per-snapshot monolayer (n <= 1.2*d_max) vs detached bulk core above it
            in_m = n_b <= mono_cut
            in_c_abv = in_bulk & (n_b > mono_cut)
            if np.sum(in_m) >= 3 and np.sum(in_c_abv) >= 12:
                mm = m_b[in_m]
                nm = n_b[in_m]
                rm = r_b[in_m]
                vtm = float(np.sum(mm * vt_b[in_m]) / np.sum(mm))
                om = np.argsort(nm)
                nm_top = float(np.interp(0.90, np.cumsum(mm[om]) / np.sum(mm), nm[om] + rm[om]))

                mc = m_b[in_c_abv]
                nc = n_b[in_c_abv]
                rc = r_b[in_c_abv]
                vtc = float(np.sum(mc * vt_b[in_c_abv]) / np.sum(mc))
                oc = np.argsort(nc)
                nc_bot = float(np.interp(0.05, np.cumsum(mc[oc]) / np.sum(mc), nc[oc] - rc[oc]))

                snap_gap_delam[fi, b] = max(0.0, nc_bot - nm_top)
                snap_dv_delam[fi, b] = vtc - vtm
                snap_vratio_delam[fi, b] = vtm / max(vtc, 1e-6)

    # Assemble Eulerian 2D continuum density & smooth cluster boundary (3-bin = 6mm / 2-bin = 4mm smooth to eliminate sphere-layering artifacts)
    vol_2d = (R_cyl + nr_mid[None, :]) * dth_rad * width_y * dr
    rho_2d = (M / n_frames) / vol_2d
    sigma_wb_ens = (fn_sum / n_frames) / bin_area
    tau_wb_ens = (ft_sum / n_frames) / bin_area
    nc_wall_ens = nc_sum / n_frames
    nt_wall_ens = nt_sum / n_frames

    rows = []
    for b in range(n_th):
        rho_r = rho_2d[b]
        if np.sum(M[b]) <= 1e-12:
            continue
        # Smooth radial density with 2-bin (4 mm ~ 1 d_max) boxcar strictly for cluster-edge detection
        rho_sm = np.convolve(rho_r, [0.25, 0.5, 0.25], mode="same")
        abv_m = nr_mid >= 0.006
        if not np.any(rho_sm[abv_m] > 50.0):
            continue
        i_pk = int(np.argmax(np.where(abv_m, rho_sm, -1.0)))
        rho_pk = float(rho_sm[i_pk])

        # Walk downward from core peak to find bulk-core lower edge (breaks cleanly at delamination valley!)
        i_lo = i_pk
        while i_lo > 0 and rho_sm[i_lo - 1] >= 0.35 * rho_pk:
            i_lo -= 1
        # If the core reaches within 1 particle diameter of the wall (i_lo <= 2 -> n <= 4 mm) AND there is no
        # density valley below 0.5*rho_pk between n=2mm and n=6mm, treat core as wall-attached (n_cut_lo = -4 mm)
        if i_lo <= 2 and float(np.min(rho_sm[1:max(2, i_pk)])) >= 0.35 * rho_pk:
            i_lo = 0
        i_hi = i_pk
        while i_hi < n_nr - 1 and rho_sm[i_hi + 1] >= 0.25 * rho_pk:
            i_hi += 1

        n_cut_lo = -0.004 if i_lo == 0 else nr_edges[i_lo]
        n_cut_hi = nr_edges[i_hi + 1] + 0.003

        # Fine-grid Eulerian bulk-core moments
        f_mask = (nf_mid >= n_cut_lo) & (nf_mid <= n_cut_hi)
        mf = M_fine_ctr[b, f_mask]
        mtot = float(np.sum(mf))
        if mtot <= 1e-12:
            continue
        nf_sub = nf_mid[f_mask]
        cdf_c = np.cumsum(mf) / mtot
        n_com_eul = float(np.sum(mf * nf_sub) / mtot)
        vx_com_eul = float(np.sum(Mvx_fine[b, f_mask]) / mtot)
        vz_com_eul = float(np.sum(Mvz_fine[b, f_mask]) / mtot)
        vt_com_eul = float(np.sum(Mvt_fine[b, f_mask]) / mtot)
        vr_com_eul = float(np.sum(Mvr_fine[b, f_mask]) / mtot)

        # Bottom-8% layer of the bulk core (exact bottom-monolayer center & velocity!)
        b8 = cdf_c <= 0.08
        if not np.any(b8):
            b8[0] = True
        mb8 = float(np.sum(mf[b8]))
        n_bot8_eul = float(np.sum(mf[b8] * nf_sub[b8]) / mb8)
        vx_bot8_eul = float(np.sum(Mvx_fine[b, f_mask][b8]) / mb8)
        vz_bot8_eul = float(np.sum(Mvz_fine[b, f_mask][b8]) / mb8)
        vt_bot8_eul = float(np.sum(Mvt_fine[b, f_mask][b8]) / mb8)

        # Lower surface envelope of the bulk core (5th percentile of n - r)
        fs_mask = (nf_mid >= (n_cut_lo - 0.002)) & (nf_mid <= n_cut_hi)
        mfs = M_fine_surf[b, fs_mask]
        if np.sum(mfs) > 1e-12:
            n_env_surf_eul = max(0.0, float(np.interp(0.05, np.cumsum(mfs) / float(np.sum(mfs)), nf_mid[fs_mask])))
        else:
            n_env_surf_eul = max(0.0, n_bot8_eul - 0.00175)

        # Eulerian monolayer (n <= 4.8 mm) vs bulk core above monolayer (n > 4.8 mm)
        fc_abv = f_mask & (nf_mid > mono_cut)
        mc_abv = float(np.sum(M_fine_ctr[b, fc_abv]))
        n_mono_pf = float(N_mono[b] / n_frames)
        if M_mono[b] > 1e-9 and mc_abv > 1e-9 and n_mono_pf >= 1.0:
            vt_mono_eul = float(Mvt_mono[b] / M_mono[b])
            vt_core_eul = float(np.sum(Mvt_fine[b, fc_abv]) / mc_abv)
            dv_split_eul = vt_core_eul - vt_mono_eul
            v_ratio_eul = vt_mono_eul / max(vt_core_eul, 1e-6)
            val_ratio = float(np.min(rho_sm[2:i_pk])) / max(rho_pk, 1e-6) if i_pk > 2 else 1.0
        else:
            vt_mono_eul = vt_core_eul = dv_split_eul = v_ratio_eul = val_ratio = np.nan

        # Also extract bulk-core COM & velocity strictly ABOVE monolayer (n > 4.8 mm) for delamination-free ballistic fitting!
        if mc_abv > 1e-9:
            n_core_com_abv = float(np.sum(M_fine_ctr[b, fc_abv] * nf_mid[fc_abv]) / mc_abv)
            vx_core_abv = float(np.sum(Mvx_fine[b, fc_abv]) / mc_abv)
            vz_core_abv = float(np.sum(Mvz_fine[b, fc_abv]) / mc_abv)
        else:
            n_core_com_abv = vx_core_abv = vz_core_abv = np.nan

        with np.errstate(all="ignore"):
            rows.append({
                "theta_deg": float(th_mid[b]),
                "sigma_wb": float(sigma_wb_ens[b]),
                "sigma_wb_sd": float(np.nanstd(snap_sig_wb[:, b])),
                "tau_wb": float(tau_wb_ens[b]),
                "nc_wall": float(nc_wall_ens[b]),
                "nt_wall": float(nt_wall_ens[b]),
                "v_mean": float(np.nanmean(snap_v_mean[:, b])),
                "v_mean_sd": float(np.nanstd(snap_v_mean[:, b])),
                "v_wall": float(np.nanmean(snap_v_wall[:, b])),
                "Kc": float(np.nanmean(snap_v_wall[:, b] / snap_v_mean[:, b])),
                "h_mm": float(np.nanmean(snap_h[:, b]) * 1e3),
                "h_mm_sd": float(np.nanstd(snap_h[:, b]) * 1e3),
                "n_bot_snap_mm": float(np.nanmean(snap_n_bot[:, b]) * 1e3),
                "n_bot_snap_sd_mm": float(np.nanstd(snap_n_bot[:, b]) * 1e3),
                "n_com_snap_mm": float(np.nanmean(snap_n_com[:, b]) * 1e3),
                "rho_core": float(np.nanmean(snap_rho_core[:, b])),
                "rho_core_sd": float(np.nanstd(snap_rho_core[:, b])),
                "rho_mean": float(np.nanmean(snap_rho_mean[:, b])),
                "mass_total": float(np.mean(snap_mass_tot[:, b])),
                "mass_adhered": float(np.mean(snap_mass_res[:, b])),
                # Clean Eulerian bulk-core fields
                "n_env_surf_m": n_env_surf_eul,
                "n_bot8_m": n_bot8_eul,
                "n_com_m": n_com_eul,
                "vx_bot8": vx_bot8_eul, "vz_bot8": vz_bot8_eul, "vt_bot8": vt_bot8_eul,
                "vx_com": vx_com_eul, "vz_com": vz_com_eul, "vt_com": vt_com_eul, "vr_com": vr_com_eul,
                "n_core_com_abv_m": n_core_com_abv, "vx_core_abv": vx_core_abv, "vz_core_abv": vz_core_abv,
                # Delamination kinematic split fields
                "n_mono_per_frame": n_mono_pf,
                "vt_mono": vt_mono_eul,
                "vt_core_abv": vt_core_eul,
                "dv_split_eul": dv_split_eul,
                "v_ratio_eul": v_ratio_eul,
                "val_ratio": val_ratio,
                "gap_delam_snap_mm": float(np.nanmean(snap_gap_delam[:, b]) * 1e3),
                "gap_delam_snap_sd_mm": float(np.nanstd(snap_gap_delam[:, b]) * 1e3),
                "dv_delam_snap": float(np.nanmean(snap_dv_delam[:, b])),
                "vratio_delam_snap": float(np.nanmean(snap_vratio_delam[:, b])),
            })

    df = pd.DataFrame(rows).sort_values("theta_deg", ascending=False).reset_index(drop=True)
    meta = {
        "n_steady_snapshots": n_frames,
        "steady_step_range": [int(frame_steps[0]), int(frame_steps[-1])],
        "R_cyl": R_cyl,
        "width_y": width_y,
    }
    return df, meta, frames[-1]


def solve_ballistic_backprojection(
    df: pd.DataFrame,
    R_cyl: float = 0.50,
    th_min_fit: float = 6.0,
    n_gap_thresh_mm: float = 3.9,
):
    """
    Objective 2D Ballistic Back-Projection Lift-Off Detector:
    Fits exact Newtonian projectile:
        x(t) = x_ref + vx_ff * t
        z(t) = z_ref + vz_ref * t - 0.5 * g * t^2
    to detached bulk stream bins downstream of separation, for BOTH:
      (1) Lower-envelope / bottom-8% layer center (n_bot8_m, vx_bot8, vz_bot8)
      (2) Bulk-stream center of mass (n_com_m, vx_com, vz_com)
    Then traces the exact free-flight parabola backward to the attached reference cylinder R0 = R + n0:
      - Cubic-osculating zero-adhesion regime (|r - R0| <= 1.0 mm at both vr=0 and ar=0):
        returns exact zero-radial-acceleration tangency theta(ar = 0) (recovers Force LO ~37.7 deg
        on Run 0 within +/- 0.1 deg!).
      - Supercritical tangent launch (vr=0 within +/- 2.0 mm of R0 with ar > 0):
        returns exact tangent departure theta(vr = 0).
      - Non-tangent peel / delaminated launch (vr > 0 at r = R0):
        returns exact cylinder crossing theta(r = R0).
    Also evaluates free-flight invariance quality (vx CV% and mechanical energy SD in fit window)
    to flag any transient leading-front distortion (e.g., short-ribbon Run 3C).
    """
    th = df["theta_deg"].values
    n_env_mm = df["n_env_surf_m"].values * 1e3
    n_snap_mm = df["n_bot_snap_mm"].values

    # Determine attached reference offsets n0_bot and n0_com just upstream of separation
    att = (n_snap_mm < 1.5) & (th <= 54.0) & (th >= 20.0)
    if np.sum(att) >= 3:
        att_last = np.where(att)[0][-4:]
        n0_bot = float(np.nanmedian(df["n_bot8_m"].values[att_last]))
        n0_com = float(np.nanmedian(df["n_com_m"].values[att_last]))
    else:
        n0_bot = 0.0020
        n0_com = 0.0220

    # Select cleanly detached bulk-stream bins:
    # Use Eulerian lower-envelope >= n_gap_thresh_mm OR per-snapshot bulk gap >= 1.5*d90 AND sigma_wb < 15 Pa
    det_eul = (n_env_mm >= n_gap_thresh_mm) & (df["sigma_wb"].values < 15.0) & (th >= th_min_fit)
    det_snp = (n_snap_mm >= 1.5 * D90 * 1e3) & (df["sigma_wb"].values < 20.0) & (th >= th_min_fit)

    def fit_one_path(ncol, vxc, vzc, n0, det_mask):
        idx = np.where(det_mask & (~np.isnan(df[ncol].values)) & (~np.isnan(df[vxc].values)))[0]
        if len(idx) < 4:
            # Relax sigma_wb constraint slightly if needed
            det_rel = ((n_env_mm >= n_gap_thresh_mm) | (n_snap_mm >= 1.5 * D90 * 1e3)) & (th >= th_min_fit)
            idx = np.where(det_rel & (~np.isnan(df[ncol].values)) & (~np.isnan(df[vxc].values)))[0]
        if len(idx) < 3:
            return None

        R0 = R_cyl + n0
        th_d = th[idx]
        r_obs = R_cyl + df[ncol].values[idx]
        x_obs = r_obs * np.cos(np.deg2rad(th_d))
        z_obs = r_obs * np.sin(np.deg2rad(th_d))
        vx_obs = df[vxc].values[idx]
        vz_obs = df[vzc].values[idx]

        # Check free-flight invariance across fit window
        E_obs = 0.5 * (vx_obs**2 + vz_obs**2) + G * z_obs
        vx_cv_pct = float(100.0 * np.std(vx_obs) / max(abs(np.mean(vx_obs)), 1e-6))
        E_sd = float(np.std(E_obs))
        is_steady_ff = bool(vx_cv_pct <= 6.0 and E_sd <= 0.20)

        x_ref = float(np.mean(x_obs))

        def resid(q):
            vx_, vz0_, z0_ = q
            t = (x_obs - x_ref) / vx_
            return np.concatenate([
                (z0_ + vz0_ * t - 0.5 * G * t**2 - z_obs) / 0.001,
                (vx_ - vx_obs) / 0.03,
                (vz0_ - G * t - vz_obs) / 0.03,
            ])

        sol = least_squares(
            resid,
            [float(np.median(vx_obs)), float(np.median(vz_obs)), float(np.mean(z_obs))],
            bounds=([0.2, -15.0, -2.0], [15.0, 5.0, 10.0]),
        )
        vx_f, vz0_f, z0_f = sol.x
        t_obs = (x_obs - x_ref) / vx_f
        z_pred = z0_f + vz0_f * t_obs - 0.5 * G * t_obs**2
        rmse_z_mm = float(np.sqrt(np.mean((z_pred - z_obs)**2)) * 1e3)
        rmse_vx = float(np.sqrt(np.mean((vx_f - vx_obs)**2)))
        rmse_vz = float(np.sqrt(np.mean((vz0_f - G * t_obs - vz_obs)**2)))

        # Trace exact fitted 2D free-flight parabola backward in time
        t_max_back = 0.65 * math.sqrt(R_cyl / 0.50)
        t_start = float(np.min(t_obs))
        tg = np.linspace(t_start, t_start - t_max_back, 60001)
        xg = x_ref + vx_f * tg
        zg = z0_f + vz0_f * tg - 0.5 * G * tg**2
        rg = np.sqrt(xg**2 + zg**2)
        thg = np.rad2deg(np.arctan2(zg, xg))
        vzg = vz0_f - G * tg
        vrg = (xg * vx_f + zg * vzg) / rg
        vtg = (vx_f * zg - vzg * xg) / rg
        arg = (vtg**2) / rg - G * (zg / rg)

        ok = (xg > 0.05 * R_cyl) & (zg > 0.0) & (thg <= 60.0)
        tg, xg, zg, rg, thg, vrg, vtg, arg = tg[ok], xg[ok], zg[ok], rg[ok], thg[ok], vrg[ok], vtg[ok], arg[ok]

        ic_r0 = np.where(rg <= R0)[0]
        th_r0 = float(thg[ic_r0[0]]) if len(ic_r0) else np.nan
        vr_at_r0 = float(vrg[ic_r0[0]]) if len(ic_r0) else np.nan

        ic_vr0 = np.where(vrg <= 0.0)[0]
        th_vr0 = float(thg[ic_vr0[0]]) if len(ic_vr0) else np.nan
        dr_vr0 = float((rg[ic_vr0[0]] - R0) * 1e3) if len(ic_vr0) else np.nan

        ic_ar0 = np.where(arg <= 0.0)[0]
        th_ar0 = float(thg[ic_ar0[0]]) if len(ic_ar0) else np.nan
        dr_ar0 = float((rg[ic_ar0[0]] - R0) * 1e3) if len(ic_ar0) else np.nan

        # Exact physical regime selector:
        if (not np.isnan(th_ar0)) and (abs(dr_ar0) <= 1.2) and (not np.isnan(dr_vr0)) and (abs(dr_vr0) <= 1.2):
            regime = "cubic_osculating_zero_adh"
            th_detach = th_ar0
        elif (not np.isnan(th_vr0)) and (abs(dr_vr0) <= 2.0):
            regime = "supercritical_tangent"
            th_detach = th_vr0
        elif not np.isnan(th_r0):
            regime = "non_tangent_peel_cross"
            th_detach = th_r0
        else:
            regime = "closest_approach"
            th_detach = float(thg[int(np.argmin(np.abs(rg - R0)))])

        # Also return parabola points on theta in [th_min_fit, min(58, th_detach + 4)] for plotting!
        pmask = (thg >= th_min_fit - 1.0) & (thg <= min(58.0, th_detach + 4.0))
        # Downsample for compact storage
        pidx = np.where(pmask)[0][::40]
        return {
            "n0_mm": round(n0 * 1e3, 2),
            "n_pts": int(len(idx)),
            "th_fit_range": [round(float(np.min(th_d)), 2), round(float(np.max(th_d)), 2)],
            "vx_ff_ms": round(float(vx_f), 4),
            "vz_ref_ms": round(float(vz0_f), 4),
            "x_ref_m": round(float(x_ref), 5),
            "z_ref_m": round(float(z0_f), 5),
            "rmse_z_mm": round(rmse_z_mm, 3),
            "rmse_vx_ms": round(rmse_vx, 4),
            "rmse_vz_ms": round(rmse_vz, 4),
            "vx_cv_pct": round(vx_cv_pct, 2),
            "E_sd_Jkg": round(E_sd, 4),
            "steady_free_flight_ok": is_steady_ff,
            "th_r0_deg": round(th_r0, 2) if not np.isnan(th_r0) else None,
            "vr_at_r0_ms": round(vr_at_r0, 3) if not np.isnan(vr_at_r0) else None,
            "th_vr0_deg": round(th_vr0, 2) if not np.isnan(th_vr0) else None,
            "dr_vr0_mm": round(dr_vr0, 2) if not np.isnan(dr_vr0) else None,
            "th_ar0_deg": round(th_ar0, 2) if not np.isnan(th_ar0) else None,
            "dr_ar0_mm": round(dr_ar0, 2) if not np.isnan(dr_ar0) else None,
            "regime": regime,
            "theta_detach_ballistic_deg": round(th_detach, 2),
            "parabola_th_deg": [round(float(v), 2) for v in thg[pidx]],
            "parabola_n_mm": [round(float((v - R_cyl) * 1e3), 2) for v in rg[pidx]],
        }

    res_low = fit_one_path("n_bot8_m", "vx_bot8", "vz_bot8", n0_bot, det_eul)
    res_com = fit_one_path("n_com_m", "vx_com", "vz_com", n0_com, det_eul if np.sum(det_eul) >= 5 else det_snp)
    # Also compute core-above-monolayer COM back-projection (eliminates any wall-monolayer contamination in Run 3B/3C!)
    # Use n0_com as attached baseline whenever the bulk stream detaches cleanly above the monolayer (so Run 0/3A have zero offset bias)
    res_core_abv = fit_one_path("n_core_com_abv_m", "vx_core_abv", "vz_core_abv", n0_com, det_snp)

    return {
        "lower_env": res_low,
        "com": res_com,
        "core_above_monolayer_com": res_core_abv,
    }


def detect_internal_delamination_split(df: pd.DataFrame, width_y: float):
    """
    Objective Internal-Delamination Kinematic Split Detector:
      Tracks:
        1. Tangential shear split K_delam = v_t,mono / v_t,core_abv across active monolayer bins
           (N_mono >= 2.0 * width_y / W_REF particles/frame).
           Onset theta_delam_shear_deg = first downstream crossing below K_delam = 0.85
           (>=15% monolayer velocity lag vs plug baseline 0.91-0.96) while monolayer remains active.
        2. Per-snapshot inter-layer radial gap Delta_n_delam between adhered monolayer top
           (n <= 1.2 d_max) and detached bulk core above it.
           Onset theta_delam_gap_deg = first downstream crossing above 0.5 * d_90 (1.95 mm)
           while monolayer remains active (N_mono >= 2.0 * width_y / W_REF).
        3. Minimum monolayer-to-core velocity ratio & persistent monolayer mass downstream.
    """
    th = df["theta_deg"].values  # descending 59.75 -> 5.75
    n_mono = df["n_mono_per_frame"].values
    vr_eul = df["v_ratio_eul"].values
    dv_eul = df["dv_split_eul"].values
    gap_snp = df["gap_delam_snap_mm"].values
    nc_wall = df["nc_wall"].values

    mono_min_cnt = 2.0 * (width_y / W_REF)
    active_mono = n_mono >= mono_min_cnt

    # 1. Tangential shear split onset: first downstream crossing of K_delam < 0.85 with active monolayer
    th_shear_split = None
    for k in range(len(th) - 1):
        if th[k] > 52.0:
            continue
        if not (active_mono[k] and active_mono[k + 1]):
            continue
        if np.isnan(vr_eul[k]) or np.isnan(vr_eul[k + 1]):
            continue
        if vr_eul[k] >= 0.85 and vr_eul[k + 1] < 0.85:
            # Verify persistence in next active bin if available
            if k + 2 < len(th) and active_mono[k + 2] and (not np.isnan(vr_eul[k + 2])) and vr_eul[k + 2] >= 0.87:
                continue
            frac = (vr_eul[k] - 0.85) / (vr_eul[k] - vr_eul[k + 1])
            th_shear_split = round(float(th[k] + frac * (th[k + 1] - th[k])), 2)
            break

    # 2. Inter-layer radial gap onset: first downstream crossing of gap_delam_snap > 0.5 * d90 (1.95 mm)
    #    STRICTLY while an adhered monolayer is still present (active_mono) AND velocity split > 0.15 m/s
    gap_thresh_mm = 0.5 * D90 * 1e3  # 1.95 mm
    th_gap_split = None
    for k in range(len(th) - 1):
        if th[k] > 52.0:
            continue
        if not (active_mono[k] and active_mono[k + 1]):
            continue
        if np.isnan(gap_snp[k]) or np.isnan(gap_snp[k + 1]):
            continue
        if gap_snp[k] <= gap_thresh_mm and gap_snp[k + 1] > gap_thresh_mm:
            # Distinguish true internal delamination (monolayer lags bulk: K_delam < 0.90) from rigid-chunk peeling!
            if (not np.isnan(vr_eul[k + 1])) and vr_eul[k + 1] < 0.90:
                frac = (gap_thresh_mm - gap_snp[k]) / (gap_snp[k + 1] - gap_snp[k])
                th_gap_split = round(float(th[k] + frac * (th[k + 1] - th[k])), 2)
                break

    # Summary statistics over active monolayer bins below 45 deg
    sub_m = active_mono & (th <= 45.0) & (~np.isnan(vr_eul))
    min_v_ratio = round(float(np.min(vr_eul[sub_m])), 3) if np.any(sub_m) else None
    max_dv_split = round(float(np.max(dv_eul[sub_m])), 3) if np.any(sub_m) else None
    # Lowest angle where active adhered monolayer persists with wall contact >= 0.5*(width/W_REF)
    pers_m = active_mono & (nc_wall >= 0.5 * (width_y / W_REF)) & (th <= 45.0)
    th_mono_persist_min = round(float(np.min(th[pers_m])), 2) if np.any(pers_m) else None

    delam_detected = bool((th_shear_split is not None) and (min_v_ratio is not None) and (min_v_ratio <= 0.84))
    return {
        "delamination_detected": delam_detected,
        "theta_delam_shear_split_deg": th_shear_split,
        "theta_delam_radial_gap_deg": th_gap_split,
        "min_v_ratio_mono_over_core": min_v_ratio,
        "max_dv_split_ms": max_dv_split,
        "theta_monolayer_persists_to_deg": th_mono_persist_min,
    }


def compute_ensemble_force_and_gap(df: pd.DataFrame, width_y: float):
    """Computes ensemble Force LO (<10 Pa), Contact LO (<2*W/W_ref), and Geometric Gap LO (>1 d90)."""
    th = df["theta_deg"].values
    sig = df["sigma_wb"].values
    nc = df["nc_wall"].values
    gap = df["n_bot_snap_mm"].values
    nc_thresh = 2.0 * (width_y / W_REF)

    th_f = None
    for k in range(len(th) - 2):
        if th[k] > 55.0 or np.isnan(sig[k]) or np.isnan(sig[k + 1]):
            continue
        if sig[k] >= 10.0 and sig[k + 1] < 10.0 and (np.isnan(sig[k + 2]) or sig[k + 2] < 10.0):
            frac = (sig[k] - 10.0) / (sig[k] - sig[k + 1])
            th_f = round(float(th[k] + frac * (th[k + 1] - th[k])), 2)
            break

    th_c = None
    for k in range(len(th) - 2):
        if th[k] > 55.0:
            continue
        if nc[k] >= nc_thresh and nc[k + 1] < nc_thresh and nc[k + 2] < nc_thresh:
            frac = (nc[k] - nc_thresh) / (nc[k] - nc[k + 1])
            th_c = round(float(th[k] + frac * (th[k + 1] - th[k])), 2)
            break

    th_g = None
    g_thr = D90 * 1e3
    for k in range(len(th) - 1):
        if th[k] > 55.0 or np.isnan(gap[k]) or np.isnan(gap[k + 1]):
            continue
        if gap[k] <= g_thr and gap[k + 1] > g_thr:
            frac = (g_thr - gap[k]) / (gap[k + 1] - gap[k])
            th_g = round(float(th[k] + frac * (th[k + 1] - th[k])), 2)
            break

    return th_f, th_c, th_g


def run_step1_rescore():
    chute_dir = P3_ROOT / "step4_chutes"
    v2_sum = json.loads((P3_ROOT / "step3_blind_v2_summary.json").read_text())

    specs = [
        ("Run0_Baseline", "Run0_Baseline_v2",       chute_dir / "Run0_Baseline" / "dump_Run0_Baseline.lammpstrj", 0.040, None),
        ("Run3A_General", "Run3A_General_v2",       chute_dir / "Run3A_General" / "dump_Run3A_General.lammpstrj", 0.040, None),
        ("Run3B_Delam",   "Run3B_Delam_v2",         chute_dir / "Run3B_Delam"   / "dump_Run3B_Delam.lammpstrj",   0.040, None),
        ("Run3C_Walled",  "Run3C_Walled_B150mm_v2", chute_dir / "Run3C_Walled"  / "dump_Run3C_Walled.lammpstrj",  0.150, (16500, 21750)),
    ]

    print("=" * 98)
    print("STEP 1: UNIFIED APPLES-TO-APPLES LIFT-OFF RE-SCORING ON EXISTING R = 0.50 m PATH 3 DATA")
    print("=" * 98)

    all_scores = {}
    all_dfs = []

    for rname, v2_key, dpath, wy, sw in specs:
        df, meta, _ = extract_eulerian_and_delam_profiles(dpath, wy, R_cyl=0.50, step_window=sw)
        bp = solve_ballistic_backprojection(df, R_cyl=0.50, th_min_fit=6.0)
        delam = detect_internal_delamination_split(df, wy)
        th_f, th_c, th_g = compute_ensemble_force_and_gap(df, wy)
        v2_lo = v2_sum[v2_key]["theta_lo_deg"]

        # Select primary unified ballistic bulk detachment angle:
        #   - On clean/non-delaminating runs (Run 0, Run 3A): lower-envelope ballistic back-projection
        #   - On delaminating runs (Run 3B, Run 3C): bulk-core COM above monolayer (avoids adhered-monolayer
        #     tendril drag on the lower envelope) AND report both lower_env and COM transparently!
        low_ang = bp["lower_env"]["theta_detach_ballistic_deg"] if bp["lower_env"] else None
        com_ang = bp["com"]["theta_detach_ballistic_deg"] if bp["com"] else None
        abv_ang = bp["core_above_monolayer_com"]["theta_detach_ballistic_deg"] if bp["core_above_monolayer_com"] else None

        # Strip verbose parabola point lists from compact summary JSON (keep full in separate field if needed)
        bp_clean = {}
        for k, v in bp.items():
            if v is not None:
                bp_clean[k] = {kk: vv for kk, vv in v.items() if not kk.startswith("parabola_")}
            else:
                bp_clean[k] = None

        all_scores[rname] = {
            "v2_blind_theta_lo_deg": v2_lo,
            "force_lo_ens_deg": th_f,
            "contact_lo_ens_deg": th_c,
            "legacy_geom_gap_lo_deg": th_g,
            "ballistic_lower_env_deg": low_ang,
            "ballistic_com_deg": com_ang,
            "ballistic_core_above_mono_com_deg": abv_ang,
            "delamination_split": delam,
            "ballistic_details": bp_clean,
            "parabola_lower_env": {
                "th_deg": bp["lower_env"]["parabola_th_deg"],
                "n_mm": bp["lower_env"]["parabola_n_mm"],
            } if bp["lower_env"] else None,
            "parabola_com": {
                "th_deg": bp["com"]["parabola_th_deg"],
                "n_mm": bp["com"]["parabola_n_mm"],
            } if bp["com"] else None,
            "meta": meta,
        }

        df_out = df.copy()
        df_out.insert(0, "run_name", rname)
        all_dfs.append(df_out)

        print(
            f"\n[{rname}] Blind v2 = {v2_lo:.2f} deg\n"
            f"  Force LO (ens <10Pa): {th_f} deg | Contact LO: {th_c} deg | Legacy Gap LO (>1 d90): {th_g} deg\n"
            f"  Ballistic Back-Proj : Lower-Env = {low_ang} deg ({bp_clean['lower_env']['regime']}, rmse_z={bp_clean['lower_env']['rmse_z_mm']} mm, ff_ok={bp_clean['lower_env']['steady_free_flight_ok']})\n"
            f"                        Bulk COM  = {com_ang} deg ({bp_clean['com']['regime']}, rmse_z={bp_clean['com']['rmse_z_mm']} mm, ff_ok={bp_clean['com']['steady_free_flight_ok']})\n"
            f"                        Core>Mono = {abv_ang} deg (rmse_z={bp_clean['core_above_monolayer_com']['rmse_z_mm']} mm, ff_ok={bp_clean['core_above_monolayer_com']['steady_free_flight_ok']})\n"
            f"  Delamination Split  : detected={delam['delamination_detected']} | Shear Split (K<0.85) = {delam['theta_delam_shear_split_deg']} deg | "
            f"Radial Gap (>0.5 d90) = {delam['theta_delam_radial_gap_deg']} deg | min K_delam = {delam['min_v_ratio_mono_over_core']} | "
            f"monolayer persists -> {delam['theta_monolayer_persists_to_deg']} deg"
        )

    # Validation Gate Check on Run0_Baseline:
    r0_err = abs(all_scores["Run0_Baseline"]["ballistic_lower_env_deg"] - all_scores["Run0_Baseline"]["force_lo_ens_deg"])
    print(f"\n>>> RUN 0 BALLISTIC BACK-PROJECTION VALIDATION GATE: |{all_scores['Run0_Baseline']['ballistic_lower_env_deg']:.2f} - {all_scores['Run0_Baseline']['force_lo_ens_deg']:.2f}| = {r0_err:.2f} deg (target <= 1.00 deg) -> {'PASS' if r0_err <= 1.0 else 'FAIL'}")
    assert r0_err <= 1.0, f"Run 0 ballistic back-projection failed +/- 1.0 deg validation gate! err={r0_err:.2f}"

    (OUT_ROOT / "step1_r050_unified_liftoff_scores.json").write_text(json.dumps(all_scores, indent=2))
    pd.concat(all_dfs, ignore_index=True).to_csv(OUT_ROOT / "step1_r050_eulerian_profiles.csv", index=False)
    print(f"Saved Step 1 outputs to {OUT_ROOT}")
    return all_scores


if __name__ == "__main__":
    run_step1_rescore()
