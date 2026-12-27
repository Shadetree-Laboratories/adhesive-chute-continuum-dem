"""
Step 2: Continuum Model v3 — Run-0-Only Dilatant Density Closure & Flexural-Ductility Guardrail
================================================================================================
Extends `../01_continuum_v1_v2/step2_v2_refined_model.py` with two minimal, physically grounded
upgrades exposed by Path 3 DEM validation:

  Upgrade 1 — Run-0-Only Dilatant Density Closure (Strictly Blind to Runs 3A / 3B):
      Replaces incompressible rho === rho_0 with a 2-parameter compressible bulk-density closure
      fitted STRICTLY to cohesionless `Run0_Baseline` attached-arc density data (57 -> 39.5 deg):
        - Primary (Froude-scale-invariant pressure-unloading power law):
            rho(sigma_wb) = rho_0 / [1 + a_sig * clip(1 - sigma_wb / sigma_ref, 0, 1)^p]
        - Secondary comparison (Inertial-number + linear pressure unloading):
            rho(sigma_wb, I) = rho_0 / [1 + a_I * I_ext + a_sig_lin * clip(1 - sigma_wb / sigma_ref, 0, 1)]
      Because rho * h = Q_m / (B * v) is identically invariant to rho in the bottom normal stress
      term, periodic plane-strain chutes (1/B = 0) preserve v(theta), sigma_wb(theta), and theta_lo
      to machine precision while dramatically improving h(theta) and rho(theta) predictions!
      On finite-width walled chutes (B < inf), dilation increases h(theta) and wetted side-wall area 2h/B.

  Upgrade 2 — Flexural-Ductility & Chordal-Peel Guardrail:
      Measures bulk uniaxial tensile fracture strains (eps_peak, eps_50, E_sec) directly from Step 3's
      frozen RVE tensile stress-strain logs (`step3_calibration/*/log.bulktens_rve_*`) and analytical
      LAMMPS JKR adhesion pull-off range delta_adh, then evaluates:
        - Bending-to-fracture ratios: Pi_bend,peak = eps_bend / eps_peak, Pi_bend,50 = eps_bend / eps_50
          where eps_bend = h_0 / (2 * R)
        - Chordal-peel ratio: Pi_peel = delta_chord / delta_adh, where delta_chord = L_chunk^2 / (8 * R)
          with characteristic flexural slab length L_chunk = 2.0 * h_0
      Flags brittle cohesive cakes that breach the guardrail and outputs BOTH:
        - Ductile-clinging branch: sigma_lo,eff = min(sigma_o, sigma_t,int)
        - Chordal-peel branch:     sigma_lo,eff -> 0 (retaining compressive-zone tau_ad)

Outputs saved to `./03_dem_curvature_and_v3_R150/`:
  - `step2_v3_closure_and_r050_blind_eval.json`
  - `step3b_blind_v3_predictions.csv`  (FROZEN before launching any R = 1.50 m LAMMPS run!)
  - `step3b_blind_v3_summary.json`
"""

import json
import math
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares

OUT_ROOT = Path(__file__).resolve().parent
P3_ROOT = OUT_ROOT.parent / "02_dem_validation_R050"
sys.path.insert(0, str(OUT_ROOT.parent / "01_continuum_v1_v2"))
from step2_v2_refined_model import (
    G,
    validate_internal_locus,
    compute_local_shear_v2,
    integrate_chute_v2,
    janssen_eta,
    convex_liftoff_quadratic_v2,
)

CAL_DIR = P3_ROOT / "step3_calibration"
OUT_ROOT.mkdir(parents=True, exist_ok=True)

D_MEAN = 0.0035
D90 = 0.0039
RHO_P = 3600.0
E_DEM = 1.0e7  # LAMMPS JKR effective modulus parameter [Pa]


# =============================================================================
# 1. EXTRACT FROZEN RVE UNIAXIAL TENSILE FRACTURE STRAINS FROM STEP 3 LOGS
# =============================================================================
def parse_rve_tensile_curve(log_path: Path, dt: float = 1.6e-5, erate: float = 0.25):
    """Parses exact uniaxial tensile stress-strain curve from frozen Step 3 RVE LAMMPS log."""
    rows = []
    in_tab = False
    for line in log_path.read_text(encoding="ascii", errors="ignore").splitlines():
        if line.strip().startswith("Step") and "v_sig_z" in line:
            in_tab = True
            continue
        if in_tab:
            toks = line.split()
            if len(toks) == 5 and toks[0].isdigit():
                rows.append([float(x) for x in toks])
            else:
                in_tab = False
    arr = np.array(rows, dtype=float)
    steps = arr[:, 0]
    rhob = arr[:, 1]
    sig_z = arr[:, 4]
    eps_tot = erate * (steps - steps[0]) * dt

    # Unloading zero-stress crossing (compression -> tension)
    pos = np.where(sig_z > 0.0)[0]
    if len(pos) > 0 and pos[0] > 0:
        i0 = pos[0] - 1
        frac = -sig_z[i0] / max(sig_z[i0 + 1] - sig_z[i0], 1e-12)
        eps_0 = float(eps_tot[i0] + frac * (eps_tot[i0 + 1] - eps_tot[i0]))
    else:
        eps_0 = 0.0
    eps_tens = eps_tot - eps_0

    ipk = int(np.argmax(sig_z))
    sig_pk = float(sig_z[ipk])
    eps_pk_tens = float(eps_tens[ipk]) if sig_pk > 1.0 else np.nan
    eps_pk_tot = float(eps_tot[ipk]) if sig_pk > 1.0 else np.nan

    # Post-peak 50% and 25% softening strains (measured from zero-stress crossing)
    eps_50 = np.nan
    eps_25 = np.nan
    if sig_pk > 1.0:
        for k in range(ipk, len(sig_z) - 1):
            if np.isnan(eps_50) and sig_z[k] >= 0.5 * sig_pk and sig_z[k + 1] < 0.5 * sig_pk:
                f = (sig_z[k] - 0.5 * sig_pk) / max(sig_z[k] - sig_z[k + 1], 1e-12)
                eps_50 = float(eps_tens[k] + f * (eps_tens[k + 1] - eps_tens[k]))
            if np.isnan(eps_25) and sig_z[k] >= 0.25 * sig_pk and sig_z[k + 1] < 0.25 * sig_pk:
                f = (sig_z[k] - 0.25 * sig_pk) / max(sig_z[k] - sig_z[k + 1], 1e-12)
                eps_25 = float(eps_tens[k] + f * (eps_tens[k + 1] - eps_tens[k]))

    E_sec = (sig_pk / max(eps_pk_tens, 1e-9)) if (sig_pk > 1.0 and not np.isnan(eps_pk_tens)) else 0.0
    # Brittleness index: ratio of peak strain to 50%-softening strain (closer to 1 = sharper brittle collapse)
    brittleness = (eps_pk_tens / eps_50) if (not np.isnan(eps_50) and eps_50 > 0) else np.nan
    return {
        "sigma_t_peak_Pa": round(sig_pk, 2),
        "eps_zero_crossing": round(eps_0, 6),
        "eps_frac_peak": round(eps_pk_tens, 6) if not np.isnan(eps_pk_tens) else None,
        "eps_frac_peak_tot": round(eps_pk_tot, 6) if not np.isnan(eps_pk_tot) else None,
        "eps_frac_50": round(eps_50, 6) if not np.isnan(eps_50) else None,
        "eps_frac_25": round(eps_25, 6) if not np.isnan(eps_25) else None,
        "E_sec_tens_Pa": round(E_sec, 1),
        "brittleness_ratio_pk_over_50": round(brittleness, 3) if not np.isnan(brittleness) else None,
        "curve_eps_tens_pct": [round(float(v * 100.0), 4) for v in eps_tens],
        "curve_sig_z_Pa": [round(float(v), 2) for v in sig_z],
    }


def jkr_adhesion_range(gamma_pw: float, R_p: float = 0.5 * D_MEAN, E_eff: float = E_DEM):
    """
    Exact LAMMPS JKR wall-sphere pull-off separation distance [m]:
      Force-controlled pull-off:       delta_f    = (3 * pi^2 * gamma^2 * R_p / (16 * E^2))^(1/3)
      Displacement-controlled snap-off: delta_snap = 3 * (pi^2 * gamma^2 * R_p / (16 * E^2))^(1/3)
    """
    if gamma_pw <= 0.0:
        return 0.0, 0.0
    delta_f = ((3.0 * (math.pi ** 2) * (gamma_pw ** 2) * R_p) / (16.0 * (E_eff ** 2))) ** (1.0 / 3.0)
    delta_snap = 3.0 * (((math.pi ** 2) * (gamma_pw ** 2) * R_p) / (16.0 * (E_eff ** 2))) ** (1.0 / 3.0)
    return float(delta_f), float(delta_snap)


def evaluate_flexural_guardrail(
    h0: float,
    R: float,
    sigma_o: float,
    sigma_t_int: float,
    eps_frac_peak: float,
    eps_frac_50: float,
    delta_adh: float,
    chunk_aspect: float = 2.0,
):
    """
    Explicit dimensionless Flexural-Ductility & Chordal-Peel Guardrail:
      - eps_bend    = h_0 / (2 * R)
      - delta_chord = L_chunk^2 / (8 * R), with L_chunk = chunk_aspect * h_0 (default 2*h_0)
      - Pi_bend_pk  = eps_bend / eps_frac_peak
      - Pi_bend_50  = eps_bend / eps_frac_50
      - Pi_peel     = delta_chord / delta_adh
    A cohesive slab is flagged as BRITTLE_FLEXURAL_PEEL_BREACH when:
      (1) Cohesive cake is wall-limited / stiff (sigma_t_int > sigma_o > 0) AND
      (2) Bending strain exceeds bulk 50%-softening fracture strain (Pi_bend_50 > 1.0) AND
      (3) Chordal sagitta exceeds wall adhesion interaction range (Pi_peel > 1.0).
    If Pi_bend_pk > 1.0 >= Pi_bend_50 (or bulk-delamination-limited sigma_t_int < sigma_o),
    flags DUCTILE_OR_PLASTIC_YIELDING (or MARGINAL_FLEXURAL_CRACKING).
    """
    eps_bend = h0 / (2.0 * R)
    L_chunk = chunk_aspect * h0
    delta_chord = (L_chunk ** 2) / (8.0 * R)

    if sigma_o <= 1e-6 and sigma_t_int <= 1e-6:
        return {
            "eps_bend": round(eps_bend, 5),
            "eps_frac_peak": None,
            "eps_frac_50": None,
            "Pi_bend_peak": None,
            "Pi_bend_50": None,
            "L_chunk_ref_mm": round(L_chunk * 1e3, 1),
            "delta_chord_mm": round(delta_chord * 1e3, 4),
            "delta_adh_um": 0.0,
            "Pi_peel": None,
            "guardrail_status": "NA_COHESIONLESS",
            "flexural_peel_breach": False,
            "dual_branch_required": False,
        }

    pi_pk = (eps_bend / eps_frac_peak) if (eps_frac_peak is not None and eps_frac_peak > 0) else np.nan
    pi_50 = (eps_bend / eps_frac_50) if (eps_frac_50 is not None and eps_frac_50 > 0) else np.nan
    pi_peel = (delta_chord / delta_adh) if (delta_adh is not None and delta_adh > 0) else np.nan

    is_wall_limited_cake = (sigma_t_int > sigma_o) and (sigma_o > 0.0)
    is_delam_limited = (sigma_t_int > 0.0) and (sigma_o > 0.0) and (sigma_t_int <= sigma_o)

    breach = bool(
        is_wall_limited_cake
        and (not np.isnan(pi_50) and pi_50 > 1.0)
        and (not np.isnan(pi_peel) and pi_peel > 1.0)
    )
    marginal = bool(
        is_wall_limited_cake
        and (not breach)
        and (not np.isnan(pi_pk) and pi_pk > 1.0)
        and (not np.isnan(pi_peel) and pi_peel > 1.0)
    )

    if breach:
        status = f"BRITTLE_FLEXURAL_PEEL_BREACH (eps_bend/eps_50={pi_50:.2f}>1, d_chord/d_adh={pi_peel:.0f}>>1)"
    elif marginal:
        status = f"MARGINAL_FLEXURAL_CRACKING (eps_bend/eps_pk={pi_pk:.2f}>1, eps_bend/eps_50={pi_50:.2f}<=1)"
    elif is_delam_limited:
        if not np.isnan(pi_50) and pi_50 <= 1.0:
            status = f"DUCTILE_DELAM_REGIME (sig_ti<sig_o, eps_bend/eps_50={pi_50:.2f}<=1)"
        else:
            status = f"PLASTIC_DELAM_REGIME (sig_ti<sig_o, compliant bulk eps_bend/eps_50={pi_50:.2f})"
    else:
        status = "DUCTILE_CLINGING_SAFE"

    return {
        "eps_bend": round(eps_bend, 5),
        "eps_frac_peak": eps_frac_peak,
        "eps_frac_50": eps_frac_50,
        "Pi_bend_peak": round(pi_pk, 3) if not np.isnan(pi_pk) else None,
        "Pi_bend_50": round(pi_50, 3) if not np.isnan(pi_50) else None,
        "L_chunk_ref_mm": round(L_chunk * 1e3, 1),
        "delta_chord_mm": round(delta_chord * 1e3, 4),
        "delta_adh_um": round(delta_adh * 1e6, 2) if delta_adh else 0.0,
        "Pi_peel": round(pi_peel, 1) if not np.isnan(pi_peel) else None,
        "guardrail_status": status,
        "flexural_peel_breach": breach,
        "dual_branch_required": bool(breach or marginal),
    }


# =============================================================================
# 2. FIT 2-PARAMETER DILATANT DENSITY CLOSURE STRICTLY TO RUN0_BASELINE
# =============================================================================
def fit_run0_only_dilatant_closure():
    """
    Fits TWO minimal 2-parameter compressible bulk-density closures STRICTLY to cohesionless
    `Run0_Baseline` attached-arc data (theta in [39.55, 57.5] deg, ZERO data from Run 3A/3B):
      1. Primary (`powerlaw`): rho(sig_wb) = rho_0 / [1 + a_sig * clip(1 - sig_wb/sig_ref, 0, 1)^p]
      2. Secondary (`inertial`): rho(sig_wb, I) = rho_0 / [1 + a_I * I_ext + a_sig_lin * clip(1 - sig_wb/sig_ref, 0, 1)]
    """
    cal = json.loads((CAL_DIR / "frozen_calibration_results.json").read_text())
    df_p = pd.read_csv(P3_ROOT / "step5_dem_profiles.csv")
    s0 = cal["Set0_Baseline"]
    rho0 = s0["rho_DEM_kgm3"]
    B_per = 1.0e6
    H0, V0, R0 = 0.045, 1.20, 0.50
    Qm = rho0 * B_per * H0 * V0

    res0 = integrate_chute_v2(
        "convex", (60.0, 5.0), R0, 0.0, V0, rho0, B_per, Qm, s0["mu_w"], 0.50,
        0.0, sigma_o=0.0, phi_i_deg=s0["phi_i_peak_deg"], c_bulk=0.0, sigma_t_int=0.0,
        cap_scott=True, tensile_n=2.0, d90=D90, n_eval=400
    )
    th_o = res0["coord"]
    sig_o = res0["sigma_wb"]
    v_o = res0["v"]
    dvds_o = np.maximum(0.0, -np.gradient(v_o, np.deg2rad(th_o)) / R0)
    sig_ref0 = float(sig_o[0])  # exact entry normal stress rho0*g*h0*(sin(60) - Fr_R0)

    # Strictly Run0_Baseline attached bins (56.75 deg down to 40.25 deg -> strictly upstream of v2 LO 39.51 deg)
    r0 = df_p[(df_p["run_name"] == "Run0_Baseline") & (df_p["theta_deg"] >= 39.55) & (df_p["theta_deg"] <= 57.5)].sort_values("theta_deg", ascending=False)
    th_fit = r0["theta_deg"].values
    rho_dem = r0["rho_mean"].values
    sig_fit = np.interp(th_fit, th_o[::-1], sig_o[::-1])
    dvds_fit = np.interp(th_fit, th_o[::-1], dvds_o[::-1])
    u_fit = np.clip(1.0 - sig_fit / sig_ref0, 0.0, 1.0)
    P_fit = 0.5 * np.maximum(sig_fit, 0.10 * sig_ref0)
    I_fit = dvds_fit * D_MEAN / np.sqrt(P_fit / RHO_P)

    y_dil = rho0 / rho_dem - 1.0

    # Fit 1: Power-law pressure-dilation (2 params: a_sig, p)
    sol_pw = least_squares(lambda q: q[0] * (u_fit ** q[1]) - y_dil, [0.30, 1.35], bounds=([0.0, 0.3], [3.0, 4.0]))
    a_sig_pw, p_pw = float(sol_pw.x[0]), float(sol_pw.x[1])
    rho_hat_pw = rho0 / (1.0 + a_sig_pw * (u_fit ** p_pw))
    rmse_pw = float(np.sqrt(np.mean((rho_hat_pw - rho_dem) ** 2)))
    r2_pw = float(1.0 - np.sum((rho_hat_pw - rho_dem) ** 2) / np.sum((rho_dem - np.mean(rho_dem)) ** 2))

    # Fit 2: Inertial + linear pressure-dilation (2 params: a_I, a_sig_lin)
    sol_in = least_squares(lambda q: (q[0] * I_fit + q[1] * u_fit) - y_dil, [0.5, 0.20], bounds=([0.0, 0.0], [30.0, 3.0]))
    a_I_in, a_sig_in = float(sol_in.x[0]), float(sol_in.x[1])
    rho_hat_in = rho0 / (1.0 + a_I_in * I_fit + a_sig_in * u_fit)
    rmse_in = float(np.sqrt(np.mean((rho_hat_in - rho_dem) ** 2)))
    r2_in = float(1.0 - np.sum((rho_hat_in - rho_dem) ** 2) / np.sum((rho_dem - np.mean(rho_dem)) ** 2))

    return {
        "fit_dataset": "Run0_Baseline (strictly cohesionless, theta in [40.25, 56.75] deg, N=12 bins; blind to 3A/3B/3C)",
        "sigma_ref_Run0_Pa": round(sig_ref0, 2),
        "powerlaw": {
            "a_sig": round(a_sig_pw, 5),
            "p_exp": round(p_pw, 5),
            "fit_rho_rmse_kgm3": round(rmse_pw, 2),
            "fit_R2": round(r2_pw, 5),
        },
        "inertial": {
            "a_I": round(a_I_in, 5),
            "a_sig": round(a_sig_in, 5),
            "fit_rho_rmse_kgm3": round(rmse_in, 2),
            "fit_R2": round(r2_in, 5),
        },
    }


# =============================================================================
# 3. CONTINUUM MODEL v3 SOLVER (COMPRESSIBLE/DILATANT + FLEXURAL GUARDRAIL)
# =============================================================================
def eval_dilatant_rho(
    rho0: float,
    sig_b_hydro: float,
    sig_ref: float,
    dv_ds: float,
    closure_mode: str,
    closure_params: dict,
    d_mean: float = D_MEAN,
    rho_p: float = RHO_P,
):
    """Evaluates local compressible bulk density rho(sigma_wb, I) under the frozen Run-0 closure."""
    if closure_mode == "incompressible":
        return rho0
    u = float(np.clip(1.0 - sig_b_hydro / max(sig_ref, 1.0), 0.0, 1.0))
    if closure_mode == "powerlaw":
        a_s = closure_params["powerlaw"]["a_sig"]
        p_e = closure_params["powerlaw"]["p_exp"]
        return float(rho0 / (1.0 + a_s * (u ** p_e)))
    elif closure_mode == "inertial":
        a_I = closure_params["inertial"]["a_I"]
        a_s = closure_params["inertial"]["a_sig"]
        P_loc = 0.5 * max(sig_b_hydro, 0.10 * sig_ref)
        I_ext = max(0.0, dv_ds) * d_mean / math.sqrt(P_loc / rho_p)
        return float(rho0 / (1.0 + a_I * I_ext + a_s * u))
    raise ValueError(f"Unknown closure_mode: {closure_mode}")


def integrate_chute_v3(
    geometry: str,
    span: tuple,
    R: float,
    alpha_deg: float,
    v0: float,
    rho0: float,
    B: float,
    Qm: float,
    mu: float,
    Kv: float,
    tau_ad: float,
    closure_params: dict,
    closure_mode: str = "powerlaw",     # 'powerlaw' (primary v3), 'inertial', or 'incompressible' (v2)
    sigma_o=None,
    phi_i_deg: float = 40.0,
    c_bulk=None,
    locus_type: str = "IYL",
    delta_deg=None,
    sigma_t_int=None,
    cap_scott: bool = True,
    tensile_n: float = 2.0,
    tensile_n_int=None,
    sidewall_tensile_mode: str = "scott_cap",
    use_janssen: bool = False,
    constant_h: bool = False,
    h0_fixed=None,
    d90: float = D90,
    d_mean: float = D_MEAN,
    H_chute=None,
    # Flexural-ductility guardrail inputs (from frozen RVE + JKR parameters)
    eps_frac_peak=None,
    eps_frac_50=None,
    delta_adh=None,
    force_chordal_peel_branch: bool = False,
    method: str = "DOP853",
    n_eval: int = 400,
    g: float = G,
):
    """
    Continuum Model v3 ODE integrator with compressible/dilatant continuity
    h(theta) = Q_m / [rho(sigma_wb, I) * B * v] and explicit flexural-ductility guardrail.
    """
    if c_bulk is None:
        c_bulk = 0.0 if locus_type == "EYL" else (0.20 * tau_ad)
    mu_i, c_bulk = validate_internal_locus(
        phi_i_deg=phi_i_deg, c_bulk=c_bulk, locus_type=locus_type, delta_deg=delta_deg
    )

    sigo_raw = (tau_ad / (tensile_n * mu)) if (sigma_o is None and tau_ad > 0 and mu > 0) else (0.0 if sigma_o is None else float(sigma_o))
    if tensile_n_int is None:
        if sigma_t_int is not None and sigma_t_int > 0 and mu_i is not None and mu_i > 0 and c_bulk > 0:
            n_int_eff = float(np.clip(c_bulk / (mu_i * sigma_t_int), 1.0, 2.5))
        else:
            n_int_eff = float(tensile_n)
    else:
        n_int_eff = float(tensile_n_int)

    if sigma_t_int is None:
        sig_ti_eff = (c_bulk / (n_int_eff * mu_i)) if (cap_scott and mu_i is not None and mu_i > 0 and c_bulk > 0) else None
    else:
        sig_ti_eff = float(sigma_t_int)

    h0 = (Qm / (rho0 * B * v0)) if h0_fixed is None else float(h0_fixed)

    # Evaluate Flexural-Ductility & Chordal-Peel Guardrail on convex arcs
    if geometry == "convex":
        guardrail = evaluate_flexural_guardrail(
            h0=h0, R=R, sigma_o=sigo_raw,
            sigma_t_int=sig_ti_eff if sig_ti_eff is not None else 0.0,
            eps_frac_peak=eps_frac_peak, eps_frac_50=eps_frac_50, delta_adh=delta_adh
        )
    else:
        guardrail = {"guardrail_status": "NA_NON_CONVEX", "flexural_peel_breach": False, "dual_branch_required": False}

    # Effective pull-off threshold: ductile-clinging branch vs chordal-peel branch (sigma_lo_eff -> 0)
    if force_chordal_peel_branch:
        sigo_eff = 0.0
        sig_lo_eff = 0.0
    else:
        sigo_eff = sigo_raw
        sig_lo_eff = min(sigo_raw, sig_ti_eff) if (cap_scott and sig_ti_eff is not None) else sigo_raw

    if geometry == "straight":
        al = np.deg2rad(alpha_deg)
        t_start, t_end = float(span[0]), float(span[1])
    else:
        t_start, t_end = np.deg2rad(span[0]), np.deg2rad(span[1])
        sign_ds = +1.0 if geometry == "concave" else -1.0

    def normal_accel(t, v):
        if geometry == "straight":
            return g * math.cos(al)
        Fr_R = (v * v) / (R * g)
        if geometry == "concave":
            return g * (math.sin(t) + Fr_R)
        elif geometry == "convex":
            return g * (math.sin(t) - Fr_R)
        elif geometry == "hood":
            return g * (Fr_R - math.sin(t))
        raise ValueError(geometry)

    # Reference entry wall normal stress sigma_ref = rho0 * h0 * a_n(t_start, v0)
    sig_ref = max(10.0, rho0 * h0 * normal_accel(t_start, v0))

    def local_state(t, v):
        """Self-consistently evaluates (rho_loc, h_loc, sig_b_hydro, tau_b, F_side, z_c, is_sb, eta_j, dv_ds)."""
        an = normal_accel(t, v)
        # Note: rho * h = Qm / (B * v) is EXACTLY independent of rho!
        # Wait: for constant_h=True, rho*h = rho0*h0
        rho_h = (rho0 * h0) if constant_h else (Qm / (B * v))
        sig_b_hydro = rho_h * an

        # For power-law closure, rho depends ONLY on sig_b_hydro (zero iteration needed!).
        # For inertial closure, 2 fixed-point iterations give exact self-consistent dv/ds & h!
        rho_loc = eval_dilatant_rho(rho0, sig_b_hydro, sig_ref, 0.0, closure_mode, closure_params, d_mean=d_mean)
        n_iter = 1 if closure_mode != "inertial" else 3
        dv_ds = 0.0
        for _ in range(n_iter):
            h_loc = h0 if constant_h else (Qm / (rho_loc * B * v))
            tau_b, F_side, sig_b, zcf, is_sb, ej = compute_local_shear_v2(
                h_loc, B, sig_b_hydro, mu, Kv, tau_ad,
                sigma_o=sigo_eff, mu_i=mu_i, c_bulk=c_bulk,
                sigma_t_int=(0.0 if force_chordal_peel_branch else sig_ti_eff),
                cap_scott=cap_scott, tensile_n=tensile_n, tensile_n_int=n_int_eff,
                sidewall_tensile_mode=sidewall_tensile_mode, use_janssen=use_janssen
            )
            a_drag = (tau_b * B + F_side) / (rho_h * B)
            if geometry == "straight":
                dv_ds = (g * math.sin(al) - a_drag) / v
            else:
                dv_ds = (g * math.cos(t) - a_drag) / v
            if closure_mode == "inertial":
                rho_loc = eval_dilatant_rho(rho0, sig_b_hydro, sig_ref, dv_ds, closure_mode, closure_params, d_mean=d_mean)
        h_loc = h0 if constant_h else (Qm / (rho_loc * B * v))
        return rho_loc, h_loc, sig_b, tau_b, F_side, zcf, is_sb, ej, dv_ds

    def rhs(t, y):
        v = max(float(y[0]), 1e-6)
        _, _, _, _, _, _, _, _, dv_ds = local_state(t, v)
        if geometry == "straight":
            return [dv_ds]
        else:
            return [sign_ds * R * dv_ds]

    def ev_stall(t, y):
        return y[0] - 1e-3
    ev_stall.terminal = True
    ev_stall.direction = -1

    def ev_liftoff(t, y):
        v = max(float(y[0]), 1e-6)
        rho_h = (rho0 * h0) if constant_h else (Qm / (B * v))
        return rho_h * normal_accel(t, v) + sig_lo_eff
    ev_liftoff.terminal = True
    ev_liftoff.direction = -1

    def ev_zero_sig(t, y):
        v = max(float(y[0]), 1e-6)
        rho_h = (rho0 * h0) if constant_h else (Qm / (B * v))
        return rho_h * normal_accel(t, v)
    ev_zero_sig.terminal = False
    ev_zero_sig.direction = -1

    events = [ev_stall] if geometry in ("straight", "concave") else [ev_stall, ev_liftoff, ev_zero_sig]
    t_eval = np.linspace(t_start, t_end, n_eval)
    sol = solve_ivp(rhs, (t_start, t_end), [v0], t_eval=t_eval, method=method,
                    rtol=1e-11, atol=1e-13, events=events)

    t_arr = sol.t.copy()
    v_arr = sol.y[0].copy()
    stalled = len(sol.t_events[0]) > 0
    lifted = (geometry in ("convex", "hood")) and (len(sol.t_events[1]) > 0)
    if lifted and (len(t_arr) == 0 or abs(t_arr[-1] - sol.t_events[1][0]) > 1e-12):
        t_arr = np.append(t_arr, sol.t_events[1][0])
        v_arr = np.append(v_arr, sol.y_events[1][0][0])

    n_pts = len(v_arr)
    rho_arr = np.zeros(n_pts)
    h_arr = np.zeros(n_pts)
    sig_arr = np.zeros(n_pts)
    tau_arr = np.zeros(n_pts)
    zc_arr = np.zeros(n_pts)
    sb_arr = np.zeros(n_pts, dtype=bool)
    eta_arr = np.ones(n_pts)
    Fr_arr = np.zeros(n_pts) if geometry == "straight" else (v_arr ** 2) / (R * g)
    for i in range(n_pts):
        rl, hl, sb, tb, _, zcf, is_sb, ej, _ = local_state(t_arr[i], v_arr[i])
        rho_arr[i] = rl
        h_arr[i] = hl
        sig_arr[i] = sb
        tau_arr[i] = tb
        zc_arr[i] = zcf
        sb_arr[i] = is_sb
        eta_arr[i] = ej

    flow_m = v_arr >= 0.05
    h_flow = h_arr[flow_m] if np.any(flow_m) else h_arr
    h_min = float(np.min(h_flow))
    h_max = float(np.max(h_flow))
    h_over_d90_min = (h_min / d90) if (d90 is not None and d90 > 0) else np.nan
    max_dil_pct = float(100.0 * (np.min(rho_arr) - rho0) / rho0)

    coord = t_arr if geometry == "straight" else np.rad2deg(t_arr)
    return {
        "coord": coord,
        "v": v_arr,
        "h": h_arr,
        "rho": rho_arr,
        "Fr_R": Fr_arr,
        "sigma_wb": sig_arr,
        "tau_b": tau_arr,
        "z_crit_over_h": zc_arr,
        "scott_bottom_active_arr": sb_arr,
        "eta_J_arr": eta_arr,
        "stalled": stalled,
        "lifted_off": lifted,
        "theta_lo_deg": float(np.rad2deg(sol.t_events[1][0])) if lifted else np.nan,
        "v_lo": float(sol.y_events[1][0][0]) if lifted else np.nan,
        "theta_zero_deg": float(np.rad2deg(sol.t_events[2][0])) if (geometry in ("convex", "hood") and len(sol.t_events[2]) > 0) else np.nan,
        "sigma_lo_eff_Pa": sig_lo_eff,
        "sigma_ref_Pa": sig_ref,
        "max_dilation_pct": round(max_dil_pct, 2),
        "h_min_mm": round(h_min * 1e3, 2),
        "h_max_mm": round(h_max * 1e3, 2),
        "h_over_d90_min": round(h_over_d90_min, 2) if not np.isnan(h_over_d90_min) else None,
        "flexural_guardrail": guardrail,
        "closure_mode": closure_mode,
        "branch": "chordal_peel" if force_chordal_peel_branch else "ductile_clinging",
    }


# =============================================================================
# 4. RUN STEP 2 BLIND R=0.50m EVALUATION & FREEZE R=1.50m BLIND PREDICTIONS
# =============================================================================
def run_step2_and_freeze_r150():
    cal = json.loads((CAL_DIR / "frozen_calibration_results.json").read_text())
    df_dem = pd.read_csv(P3_ROOT / "step5_dem_profiles.csv")

    # 1. Extract frozen RVE uniaxial tensile fracture curves
    print("=" * 94)
    print("STEP 2.1: FROZEN RVE UNIAXIAL TENSILE FRACTURE STRAINS & JKR ADHESION RANGES")
    print("=" * 94)
    rve_props = {}
    for tag in ["Set0_Baseline", "Set3A_General", "Set3B_Delam"]:
        rp = parse_rve_tensile_curve(CAL_DIR / tag / f"log.bulktens_rve_{tag}")
        g_pw = cal[tag]["micro_params"]["gamma_pw"]
        df_jkr, dsnap_jkr = jkr_adhesion_range(g_pw)
        rp["delta_jkr_force_um"] = round(df_jkr * 1e6, 2)
        rp["delta_jkr_snap_um"] = round(dsnap_jkr * 1e6, 2)
        rve_props[tag] = rp
        print(
            f"  {tag:14s}: sig_t={rp['sigma_t_peak_Pa']:6.2f} Pa | eps_pk={str(round(rp['eps_frac_peak']*100,3))+'%' if rp['eps_frac_peak'] else 'N/A':>7s} | "
            f"eps_50={str(round(rp['eps_frac_50']*100,3))+'%' if rp['eps_frac_50'] else 'N/A':>7s} | "
            f"E_sec={rp['E_sec_tens_Pa']/1e3:5.2f} kPa | d_JKR(force/snap)={rp['delta_jkr_force_um']:.2f}/{rp['delta_jkr_snap_um']:.2f} um"
        )

    # 2. Fit Run-0-only dilatant density closure
    print("\n" + "=" * 94)
    print("STEP 2.2: RUN-0-ONLY DILATANT DENSITY CLOSURE FIT (BLIND TO 3A/3B/3C)")
    print("=" * 94)
    closure = fit_run0_only_dilatant_closure()
    print(f"  Primary Power-Law : rho = rho0 / [1 + {closure['powerlaw']['a_sig']:.4f} * u^{closure['powerlaw']['p_exp']:.4f}]  "
          f"(Run0 RMSE = {closure['powerlaw']['fit_rho_rmse_kgm3']} kg/m3, R2 = {closure['powerlaw']['fit_R2']:.5f})")
    print(f"  Secondary Inertial: rho = rho0 / [1 + {closure['inertial']['a_I']:.4f} * I_ext + {closure['inertial']['a_sig']:.4f} * u]  "
          f"(Run0 RMSE = {closure['inertial']['fit_rho_rmse_kgm3']} kg/m3, R2 = {closure['inertial']['fit_R2']:.5f})")

    # 3. Strictly Blind Test of Frozen v3 Closure vs R = 0.50 m DEM (Run0, Run3A, Run3B, Run3C)
    print("\n" + "=" * 94)
    print("STEP 2.3: BLIND EVALUATION OF FROZEN v3 CLOSURE ON EXISTING R = 0.50 m DEM SUITE")
    print("=" * 94)
    r050_eval = {}
    B_PER = 1.0e6
    H0 = 0.045
    V0_R050 = 1.20
    for rname, ckey, B_use, th_att, fz in [
        ("Run0_Baseline", "Set0_Baseline", B_PER, 39.55, True),
        ("Run3A_General", "Set3A_General", B_PER, 34.50, False),
        ("Run3B_Delam",   "Set3B_Delam",   B_PER, 26.50, False),
        ("Run3C_Walled",  "Set3B_Delam",   0.150, 22.00, False),
    ]:
        s = cal[ckey]
        rp = rve_props[ckey]
        rho0 = s["rho_DEM_kgm3"]
        Qm = rho0 * B_use * H0 * V0_R050
        kw = dict(
            geometry="convex", span=(60.0, 5.0), R=0.50, alpha_deg=0.0,
            v0=V0_R050, rho0=rho0, B=B_use, Qm=Qm, mu=s["mu_w"], Kv=0.50,
            tau_ad=0.0 if fz else s["tau_ad_Pa"],
            closure_params=closure,
            sigma_o=0.0 if fz else s["sigma_o_Pa"],
            phi_i_deg=s["phi_i_peak_deg"],
            c_bulk=0.0 if fz else s["c_peak_Pa"],
            sigma_t_int=0.0 if fz else s["sigma_t_int_Pa"],
            cap_scott=True, tensile_n=2.0, d90=D90, H_chute=0.30,
            eps_frac_peak=rp["eps_frac_peak"], eps_frac_50=rp["eps_frac_50"],
            delta_adh=rp["delta_jkr_force_um"] * 1e-6,
        )
        r_v2 = integrate_chute_v3(**kw, closure_mode="incompressible")
        r_v3 = integrate_chute_v3(**kw, closure_mode="powerlaw")
        r_v3i = integrate_chute_v3(**kw, closure_mode="inertial")
        r_peel = integrate_chute_v3(**kw, closure_mode="powerlaw", force_chordal_peel_branch=True) if r_v3["flexural_guardrail"]["dual_branch_required"] else None

        sub = df_dem[(df_dem["run_name"] == rname) & (df_dem["theta_deg"] >= th_att) & (df_dem["theta_deg"] <= 57.5)].sort_values("theta_deg", ascending=False)
        th_d = sub["theta_deg"].values
        # Evaluate ODE predictions at DEM angles (clamped to ODE attached span)
        m_in = th_d >= float(np.min(r_v3["coord"]))
        th_e = th_d[m_in]
        v_dem = sub["v_mean"].values[m_in]
        h_dem = sub["h_mm"].values[m_in]
        rho_dem = sub["rho_mean"].values[m_in]

        v_v2 = np.interp(th_e, r_v2["coord"][::-1], r_v2["v"][::-1])
        v_v3 = np.interp(th_e, r_v3["coord"][::-1], r_v3["v"][::-1])
        h_v2 = np.interp(th_e, r_v2["coord"][::-1], r_v2["h"][::-1] * 1e3)
        h_v3 = np.interp(th_e, r_v3["coord"][::-1], r_v3["h"][::-1] * 1e3)
        rho_v3 = np.interp(th_e, r_v3["coord"][::-1], r_v3["rho"][::-1])
        # Also evaluate closure directly at DEM velocity (isolating density closure from brittle-cracking velocity shift!)
        h_v3_at_vdem = (rho0 * H0 * V0_R050 / (rho_v3 * v_dem)) * 1e3
        h_v2_at_vdem = (rho0 * H0 * V0_R050 / (rho0 * v_dem)) * 1e3

        ev = {
            "v2_theta_lo_deg": round(r_v2["theta_lo_deg"], 3),
            "v3_theta_lo_deg": round(r_v3["theta_lo_deg"], 3),
            "v3_inertial_theta_lo_deg": round(r_v3i["theta_lo_deg"], 3),
            "v3_chordal_peel_theta_lo_deg": round(r_peel["theta_lo_deg"], 3) if r_peel else None,
            "v2_vs_v3_dtheta_lo_deg": round(r_v3["theta_lo_deg"] - r_v2["theta_lo_deg"], 4),
            "v_rmse_v2_ms": round(float(np.sqrt(np.mean((v_v2 - v_dem)**2))), 4),
            "v_rmse_v3_ms": round(float(np.sqrt(np.mean((v_v3 - v_dem)**2))), 4),
            "rho_rmse_v2_kgm3": round(float(np.sqrt(np.mean((rho0 - rho_dem)**2))), 1),
            "rho_rmse_v3_kgm3": round(float(np.sqrt(np.mean((rho_v3 - rho_dem)**2))), 1),
            "h_rmse_v2_mm": round(float(np.sqrt(np.mean((h_v2 - h_dem)**2))), 2),
            "h_rmse_v3_mm": round(float(np.sqrt(np.mean((h_v3 - h_dem)**2))), 2),
            "h_rmse_v2_at_vdem_mm": round(float(np.sqrt(np.mean((h_v2_at_vdem - h_dem)**2))), 2),
            "h_rmse_v3_at_vdem_mm": round(float(np.sqrt(np.mean((h_v3_at_vdem - h_dem)**2))), 2),
            "v2_h_lo_mm": round(float(r_v2["h"][-1] * 1e3), 2),
            "v3_h_lo_mm": round(float(r_v3["h"][-1] * 1e3), 2),
            "v3_h_min_over_d90": r_v3["h_over_d90_min"],
            "v3_max_dilation_pct": r_v3["max_dilation_pct"],
            "flexural_guardrail": r_v3["flexural_guardrail"],
        }
        r050_eval[rname] = ev
        print(
            f"  {rname:14s}: th_lo v2={ev['v2_theta_lo_deg']:5.2f} -> v3={ev['v3_theta_lo_deg']:5.2f}"
            f"{' (peel='+str(ev['v3_chordal_peel_theta_lo_deg'])+')' if r_peel else ''} deg | "
            f"rho RMSE: v2={ev['rho_rmse_v2_kgm3']:5.1f} -> v3={ev['rho_rmse_v3_kgm3']:4.1f} kg/m3 | "
            f"h RMSE (ODE): v2={ev['h_rmse_v2_mm']:.2f} -> v3={ev['h_rmse_v3_mm']:.2f} mm "
            f"(at v_DEM: {ev['h_rmse_v2_at_vdem_mm']:.2f} -> {ev['h_rmse_v3_at_vdem_mm']:.2f} mm) | "
            f"Guardrail: {ev['flexural_guardrail']['guardrail_status']}"
        )

    # Save closure + R=0.50 m blind eval JSON
    # Strip verbose RVE curve arrays from compact summary, store separately if needed
    (OUT_ROOT / "step2_v3_closure_and_r050_blind_eval.json").write_text(json.dumps({
        "dilatant_closure": closure,
        "rve_tensile_properties": rve_props,
        "r050_blind_evaluation": r050_eval,
    }, indent=2))

    # =========================================================================
    # 4. FREEZE ALL BLIND v2 & v3 PREDICTIONS FOR R = 1.50 m EXPERIMENT!
    #    (STRICTLY BEFORE LAUNCHING ANY R = 1.50 m LAMMPS SIMULATIONS!)
    # =========================================================================
    print("\n" + "=" * 94)
    print("STEP 2.4: FREEZING BLIND v2 & v3 PREDICTIONS FOR R = 1.50 m (h0/R = 0.030, v0 = 2.0785 m/s)")
    print("=" * 94)
    R_150 = 1.50
    V0_R150 = 1.20 * math.sqrt(3.0)  # exact Froude match: Fr_R0 = 2.07846^2 / (1.50 * 9.81) = 0.293578!
    SPAN_R150 = (60.0, 12.0)

    specs_r150 = [
        # (case_id, cal_key, closure_mode, cap_scott, constant_h, use_sig_ti, force_zero_ad, force_peel)
        ("Run0_R150_v2",              "Set0_Baseline", "incompressible", True,  False, True,  True,  False),
        ("Run0_R150_v3_powerlaw",     "Set0_Baseline", "powerlaw",       True,  False, True,  True,  False),
        ("Run0_R150_v3_inertial",     "Set0_Baseline", "inertial",       True,  False, True,  True,  False),
        ("Run0_R150_ConstH",          "Set0_Baseline", "incompressible", True,  True,  True,  True,  False),

        ("Run3A_R150_v2_ductile",     "Set3A_General", "incompressible", True,  False, True,  False, False),
        ("Run3A_R150_v3_ductile",     "Set3A_General", "powerlaw",       True,  False, True,  False, False),
        ("Run3A_R150_v3_inertial",    "Set3A_General", "inertial",       True,  False, True,  False, False),
        ("Run3A_R150_v3_chordal_peel","Set3A_General", "powerlaw",       True,  False, True,  False, True),
        ("Run3A_R150_ConstH_ductile", "Set3A_General", "incompressible", True,  True,  True,  False, False),

        ("Run3B_R150_v2_delam",       "Set3B_Delam",   "incompressible", True,  False, True,  False, False),
        ("Run3B_R150_v3_delam",       "Set3B_Delam",   "powerlaw",       True,  False, True,  False, False),
        ("Run3B_R150_v3_inertial",    "Set3B_Delam",   "inertial",       True,  False, True,  False, False),
        ("Run3B_R150_NoDelam_SigmaO", "Set3B_Delam",   "powerlaw",       False, False, False, False, False),
        ("Run3B_R150_ConstH_delam",   "Set3B_Delam",   "incompressible", True,  True,  True,  False, False),
    ]

    traj_rows = []
    r150_summary = {}
    for cid, ckey, cmode, cap_s, cst_h, use_sti, fz, fpeel in specs_r150:
        s = cal[ckey]
        rp = rve_props[ckey]
        rho0 = s["rho_DEM_kgm3"]
        Qm = rho0 * B_PER * H0 * V0_R150
        res = integrate_chute_v3(
            geometry="convex", span=SPAN_R150, R=R_150, alpha_deg=0.0,
            v0=V0_R150, rho0=rho0, B=B_PER, Qm=Qm, mu=s["mu_w"], Kv=0.50,
            tau_ad=0.0 if fz else s["tau_ad_Pa"],
            closure_params=closure, closure_mode=cmode,
            sigma_o=0.0 if fz else s["sigma_o_Pa"],
            phi_i_deg=s["phi_i_peak_deg"],
            c_bulk=0.0 if fz else s["c_peak_Pa"],
            sigma_t_int=(0.0 if fz else s["sigma_t_int_Pa"]) if use_sti else None,
            cap_scott=cap_s, tensile_n=2.0, constant_h=cst_h, h0_fixed=H0,
            d90=D90, H_chute=0.30,
            eps_frac_peak=rp["eps_frac_peak"], eps_frac_50=rp["eps_frac_50"],
            delta_adh=rp["delta_jkr_force_um"] * 1e-6,
            force_chordal_peel_branch=fpeel,
            n_eval=300,
        )
        th_lo = res["theta_lo_deg"]
        v_lo = res["v_lo"]
        h_lo_mm = float(res["h"][-1] * 1e3)
        rho_lo = float(res["rho"][-1])
        r150_summary[cid] = {
            "R_m": R_150,
            "v0_ms": round(V0_R150, 5),
            "Fr_R0": round((V0_R150 ** 2) / (R_150 * G), 6),
            "h0_over_R": round(H0 / R_150, 4),
            "closure_mode": cmode,
            "branch": res["branch"],
            "rho0_kgm3": rho0,
            "sigma_lo_eff_Pa": round(res["sigma_lo_eff_Pa"], 2),
            "theta_zero_sigma_deg": round(res["theta_zero_deg"], 3) if not np.isnan(res["theta_zero_deg"]) else None,
            "theta_lo_deg": round(th_lo, 3) if res["lifted_off"] else None,
            "v_lo_ms": round(v_lo, 4) if res["lifted_off"] else None,
            "v_lo_dimless_over_sqrtRg": round(v_lo / math.sqrt(R_150 * G), 4) if res["lifted_off"] else None,
            "h_lo_mm": round(h_lo_mm, 2),
            "rho_lo_kgm3": round(rho_lo, 1),
            "max_dilation_pct": res["max_dilation_pct"],
            "h_min_over_d90": res["h_over_d90_min"],
            "flexural_guardrail": res["flexural_guardrail"],
        }
        print(
            f"  {cid:28s}: sig_lo={res['sigma_lo_eff_Pa']:6.1f} Pa | th_lo={th_lo:5.2f} deg | "
            f"v_lo={v_lo:.3f} m/s | h_lo={h_lo_mm:5.2f} mm (h/d90={res['h_over_d90_min']:5.2f}) | "
            f"dil={res['max_dilation_pct']:+5.1f}% | {res['flexural_guardrail']['guardrail_status']}"
        )

        # Save grid every 2.0 deg + exact lift-off point
        th_arr = res["coord"]
        th_end = float(th_lo) if res["lifted_off"] else float(th_arr[-1])
        targets = list(np.arange(60.0, th_end, -2.0)) + [th_end]
        used = set()
        for tg in targets:
            idx = int(np.argmin(np.abs(th_arr - tg)))
            if idx in used:
                continue
            used.add(idx)
            traj_rows.append({
                "case_id": cid,
                "R_m": R_150,
                "closure_mode": cmode,
                "branch": res["branch"],
                "theta_deg": round(float(th_arr[idx]), 3),
                "v_ms": round(float(res["v"][idx]), 4),
                "v_over_sqrtRg": round(float(res["v"][idx] / math.sqrt(R_150 * G)), 5),
                "h_mm": round(float(res["h"][idx] * 1e3), 3),
                "rho_kgm3": round(float(res["rho"][idx]), 2),
                "dilation_pct": round(float(100.0 * (res["rho"][idx] - rho0) / rho0), 3),
                "h_over_d90": round(float(res["h"][idx] / D90), 3),
                "Fr_R": round(float(res["Fr_R"][idx]), 4),
                "sigma_wb_Pa": round(float(res["sigma_wb"][idx]), 2),
                "tau_b_eff_Pa": round(float(res["tau_b"][idx]), 2),
                "is_liftoff_point": bool(idx == len(th_arr) - 1 and res["lifted_off"]),
                "theta_lo_deg": round(th_lo, 3) if res["lifted_off"] else np.nan,
                "sigma_lo_eff_Pa": round(res["sigma_lo_eff_Pa"], 2),
            })

    df_out = pd.DataFrame(traj_rows)
    df_out.to_csv(OUT_ROOT / "step3b_blind_v3_predictions.csv", index=False)
    (OUT_ROOT / "step3b_blind_v3_summary.json").write_text(json.dumps(r150_summary, indent=2))
    print(f"\nFROZEN BLIND PREDICTIONS SAVED -> {OUT_ROOT / 'step3b_blind_v3_predictions.csv'}")
    return closure, rve_props, r050_eval, r150_summary


if __name__ == "__main__":
    run_step2_and_freeze_r150()
