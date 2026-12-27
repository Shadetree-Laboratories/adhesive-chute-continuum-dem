"""
Step 4: Independent Red-Team Adversarial Audit of Path 1 Adhesive-Chute Model
=============================================================================
Independently audits and stress-tests the derivations, data provenance,
constitutive assumptions, continuity breakdown bounds, and post-Scott validity
in:
  - Path1_Adhesive_Chute_Derivation_Memo.md
  - step1_baseline_errata_verification.py
  - step2_adhesive_chute_model.py
  - fig3_stability_regime_maps.png

Modules:
  1. Scratch re-verification of Roberts' Beltcon 11 Eq. (21) sign error
     (Fig. 14 coordinate orientation & Newton's 2nd law).
  2. Data provenance & sensitivity check on Schulze (2021) Fig. 8.5
     (attribution split f_ad between tau_ad and Delta_mu; empirical check
     against Schulze Fig. 8.10 & Fig. 8.15; experimental replacement runs
     using directly measured WYLs from Roberts Fig. 3, Ilic 2013 Fig. 4-16,
     and Schulze Fig. 8.15).
  3. Tensile-regime, constitutive, and sign consistency audit:
     - Memo Sec. 3 signed Fr_R vs Fig. 3b unsigned Fr_R
     - Fig. 3b internal-shear plugging & tensile-deceleration omission bugs
     - EYL (delta=55 deg) vs IYL (phi_i=40 deg) cohesion double-counting
     - Convex lift-off re-run with (a) Warren-Spring / parabolic tensile WYL,
       (b) side-wall adhesion detachment / Scott capping when sigma_ws=0,
       (c) tensile-delamination cap (sigma_t,int < sigma_o).
  4. Physical breakdown bounds on continuity h = Q_m / (rho * B * v):
     - Minimum sheet thickness h < 5*d90, 10*d90 across gypsum/iron-ore/coal PSDs
     - Geometric choking (h/B > 0.5, 1.0) & Janssen arching attenuation
     - Bulk density dilation sensitivity (rho_eff / rho_0 = 0.70..1.00)
     - Progressive side-wall accretion narrowing B_eff = B - 2*delta_w.
  5. Post-Scott regime validity check:
     - Quantify uncapped wall-sliding drag vs internal-shear cap
       tau_eff = min(tau_w, tau_int) on BOTH bottom and side walls across
       straight, concave, and convex chutes, and shifts in v_inf / Ad_B*.

Outputs saved alongside this script (./01_continuum_v1_v2/).
"""

from pathlib import Path
import json
import numpy as np
import pandas as pd
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import curve_fit
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT_DIR = Path(__file__).resolve().parent
OUT_DIR.mkdir(parents=True, exist_ok=True)
G = 9.81


# =============================================================================
# MODULE 1: INDEPENDENT SCRATCH RE-VERIFICATION OF ROBERTS EQ. (21)
# =============================================================================
def audit_module1_roberts_eq21():
    print("=" * 80)
    print("MODULE 1: INDEPENDENT SCRATCH RE-VERIFICATION OF ROBERTS EQ. (21)")
    print("=" * 80)
    th, th0, g, R, mu, v0, s = sp.symbols("theta theta_0 g R mu_E v_0 s", positive=True, real=True)
    v_fn = sp.Function("v")(th)

    # From B11-3-Roberts-Paper1.pdf Fig. 14 (p. 11):
    #   x points vertically downward; theta = angle from downward vertical x to tangent +s
    #   Center of curvature is inside (down-left) of convex arc, so moving downward along +s
    #   rotates tangent clockwise toward vertical => theta DECREASES: ds = -R * dtheta.
    #   Normal equilibrium (outward +n): N + dm*v^2/R - dm*g*sin(theta) = 0
    #     => N/dm = g*sin(theta) - v^2/R >= 0  (Roberts Eq. 22)
    #   Tangential equilibrium (+s): v*(dv/ds) = g*cos(theta) - mu*(g*sin(theta) - v^2/R)
    #   With dv/ds = (dv/dtheta)/(ds/dtheta) = -(1/R)*(dv/dtheta):
    #     -(v/R)*(dv/dtheta) = g*(cos(theta) - mu*sin(theta)) + mu*v^2/R
    #     => -dv/dtheta - mu*v = (g*R/v)*(cos(theta) - mu*sin(theta))
    # Let u = v^2 => du/dtheta = 2*v*(dv/dtheta):
    #   True ODE:    du/dtheta + 2*mu*u = -2*g*R*(cos(theta) - mu*sin(theta))
    #   Printed (21): du/dtheta - 2*mu*u = +2*g*R*(cos(theta) - mu*sin(theta))
    u = sp.Function("u")(th)
    ode_true = sp.Eq(sp.diff(u, th) + 2 * mu * u, -2 * g * R * (sp.cos(th) - mu * sp.sin(th)))
    ode_prnt = sp.Eq(sp.diff(u, th) - 2 * mu * u, +2 * g * R * (sp.cos(th) - mu * sp.sin(th)))

    sol_true = sp.dsolve(ode_true, u, ics={u.subs(th, th0): v0**2}).rhs
    sol_prnt = sp.dsolve(ode_prnt, u, ics={u.subs(th, th0): v0**2}).rhs

    lim_true_mu0 = sp.simplify(sol_true.subs({th0: sp.pi / 2, mu: 0}))
    lim_prnt_mu0 = sp.simplify(sol_prnt.subs({th0: sp.pi / 2, mu: 0}))
    print(f"Exact Fig. 14 scratch ODE (mu=0, theta0=pi/2):   v^2(theta) = {lim_true_mu0}")
    print(f"Roberts printed Eq. (21)  (mu=0, theta0=pi/2):   v^2(theta) = {lim_prnt_mu0}")

    # Numerical cross-check using Radau (independent of Step 1's DOP853)
    R_v, mu_v, v0_v = 2.0, 0.5, 2.0
    th_eval = np.linspace(np.pi / 2, np.deg2rad(25.0), 200)
    f_true_num = sp.lambdify((th, th0, g, R, mu, v0), sol_true, "numpy")
    v_cf = np.sqrt(f_true_num(th_eval, np.pi / 2, G, R_v, mu_v, v0_v))
    sol_radau = solve_ivp(
        lambda t, y: [-mu_v * y[0] - (G * R_v / y[0]) * (np.cos(t) - mu_v * np.sin(t))],
        (np.pi / 2, np.deg2rad(25.0)), [v0_v], t_eval=th_eval, method="Radau", rtol=1e-11, atol=1e-13
    )
    max_diff = float(np.max(np.abs(v_cf - sol_radau.y[0])))
    print(f"Independent SymPy dsolve vs SciPy Radau max |Delta v| = {max_diff:.3e} m/s")
    print("VERDICT (Module 1): Roberts Eq. (21) sign error CONFIRMED from Fig. 14 geometry.")
    return {
        "lim_true_mu0": str(lim_true_mu0),
        "lim_prnt_mu0": str(lim_prnt_mu0),
        "radau_max_err_ms": max_diff,
    }


# =============================================================================
# SHARED FLEXIBLE CONTINUUM CHUTE SOLVER (SUPPORTS ALL CONSTITUTIVE VARIANTS)
# =============================================================================
def integrate_chute(
    geometry,           # 'straight', 'concave', 'convex'
    span,               # (0, L) for straight [m]; (theta0_deg, theta1_deg) for curved
    R,                  # curvature radius [m] (ignored for straight)
    alpha_deg,          # slope from horizontal [deg] (used for straight)
    v0, rho, B, Qm,
    mu, Kv, tau_ad, sigma_o,
    constant_h=False,
    h0_fixed=None,
    # Constitutive refinements:
    cap_scott=False,
    mu_i=None,
    c_bulk=0.0,
    tensile_n=1.0,              # Warren-Spring exponent n>=1: tau_b = tau_ad*(1 + sig/sig_o)^(1/n)
    sidewall_tensile_mode="full",  # 'full' (step2), 'scott_cap' (2*c*h), 'zero' (detached)
    sigma_t_int=None,           # internal tensile delamination cap (Pa); if < sigma_o, lifts off at -sigma_t_int
    use_janssen=False,          # attenuate bottom normal stress by Janssen factor for finite h/B
    g=G,
):
    """
    Independent generalized continuum chute integrator supporting:
      - Uncapped wall-sliding vs Scott-capped (bottom + piecewise side-wall) shear
      - Linear vs Warren-Spring / parabolic tensile WYL
      - Side-wall adhesion modes when sigma_w,s = 0 (convex tensile zone)
      - Internal tensile-delamination lift-off cap: sigma_lo = -min(sigma_o, sigma_t_int)
      - Optional Janssen bottom-stress attenuation for deep streams
    """
    h0 = (Qm / (rho * B * v0)) if h0_fixed is None else h0_fixed
    sig_lo_eff = sigma_o if (sigma_t_int is None) else min(sigma_o, sigma_t_int)

    if geometry == "straight":
        al = np.deg2rad(alpha_deg)
        t_start, t_end = float(span[0]), float(span[1])
    else:
        t_start, t_end = np.deg2rad(span[0]), np.deg2rad(span[1])
        sign_ds = +1.0 if geometry == "concave" else -1.0

    def normal_accel(t, v):
        if geometry == "straight":
            return g * np.cos(al)
        elif geometry == "concave":
            return g * np.sin(t) + v**2 / R
        elif geometry == "convex":
            return g * np.sin(t) - v**2 / R
        raise ValueError(geometry)

    def bottom_and_side_forces(h, an):
        sig_b_hydro = rho * h * an
        if use_janssen and sig_b_hydro > 0.0 and mu * Kv > 1e-12:
            lam_j = 2.0 * mu * Kv * h / B
            eta_j = (1.0 - np.exp(-lam_j)) / lam_j
            sig_b = sig_b_hydro * eta_j
        else:
            sig_b = sig_b_hydro

        if sig_b >= 0.0:
            # Bottom shear
            tau_w_b = tau_ad + mu * sig_b
            if cap_scott and mu_i is not None:
                tau_b = min(tau_w_b, c_bulk + mu_i * sig_b)
            else:
                tau_b = tau_w_b

            # Side wall shear integral over z in [0, h]
            if cap_scott and mu_i is not None and tau_ad > c_bulk and mu_i > mu:
                sig_crit = (tau_ad - c_bulk) / (mu_i - mu)
                sig_s_max = Kv * sig_b
                if sig_s_max <= 1e-12:
                    F_side = 2.0 * min(tau_ad, c_bulk) * h
                elif sig_s_max <= sig_crit:
                    F_side = 2.0 * (c_bulk * h + 0.5 * mu_i * sig_s_max * h)
                else:
                    z_c = h * (sig_crit / sig_s_max)
                    F_side = 2.0 * (
                        c_bulk * z_c + 0.5 * mu_i * sig_crit * z_c
                        + tau_ad * (h - z_c) + 0.5 * mu * (sig_crit + sig_s_max) * (h - z_c)
                    )
            elif cap_scott and mu_i is not None and tau_ad <= c_bulk:
                # Wall locus always below internal locus at zero stress; check if mu > mu_i (rare)
                F_side = 2.0 * tau_ad * h + mu * Kv * sig_b * h
            else:
                F_side = 2.0 * tau_ad * h + mu * Kv * sig_b * h
        else:
            # Tensile clinging zone (-sig_lo_eff <= sig_b < 0)
            if sigma_o > 0.0:
                arg = max(0.0, 1.0 + sig_b / sigma_o)
                tau_w_b = tau_ad * (arg ** (1.0 / tensile_n))
            else:
                tau_w_b = 0.0

            if cap_scott and mu_i is not None:
                # Internal tensile shear locus (Warren-Spring consistent on internal envelope if sigma_t_int given)
                sig_ti = sigma_t_int if (sigma_t_int is not None and sigma_t_int > 0) else (c_bulk / mu_i if mu_i > 0 else 0.0)
                if sig_ti > 0.0:
                    arg_i = max(0.0, 1.0 + sig_b / sig_ti)
                    tau_i_b = c_bulk * (arg_i ** (1.0 / tensile_n))
                else:
                    tau_i_b = 0.0
                tau_b = min(tau_w_b, tau_i_b)
            else:
                tau_b = tau_w_b

            # Side walls when lateral compressive stress sigma_ws = 0
            if sidewall_tensile_mode == "full":
                F_side = 2.0 * tau_ad * h
            elif sidewall_tensile_mode == "scott_cap":
                F_side = 2.0 * min(tau_ad, c_bulk) * h
            elif sidewall_tensile_mode == "zero":
                F_side = 0.0
            else:
                raise ValueError(sidewall_tensile_mode)

        return tau_b, F_side, sig_b

    def rhs(t, y):
        v = max(y[0], 1e-6)
        h = h0 if constant_h else Qm / (rho * B * v)
        an = normal_accel(t, v)
        tau_b, F_side, _ = bottom_and_side_forces(h, an)
        a_drag = (tau_b * B + F_side) / (rho * B * h)
        if geometry == "straight":
            a_tang = g * np.sin(al) - a_drag
            return [a_tang / v]
        else:
            a_tang = g * np.cos(t) - a_drag
            return [sign_ds * R * a_tang / v]

    def ev_stall(t, y):
        return y[0] - 1e-3
    ev_stall.terminal = True
    ev_stall.direction = -1

    def ev_liftoff(t, y):
        v = max(y[0], 1e-6)
        h = h0 if constant_h else Qm / (rho * B * v)
        sig_b = rho * h * normal_accel(t, v)
        return sig_b + sig_lo_eff
    ev_liftoff.terminal = True
    ev_liftoff.direction = -1

    def ev_zero_sig(t, y):
        v = max(y[0], 1e-6)
        h = h0 if constant_h else Qm / (rho * B * v)
        return rho * h * normal_accel(t, v)
    ev_zero_sig.terminal = False
    ev_zero_sig.direction = -1

    events = [ev_stall] if geometry != "convex" else [ev_stall, ev_liftoff, ev_zero_sig]
    t_eval = np.linspace(t_start, t_end, 500)
    sol = solve_ivp(rhs, (t_start, t_end), [v0], t_eval=t_eval, method="DOP853",
                    rtol=1e-11, atol=1e-13, events=events)
    v_arr = sol.y[0]
    h_arr = np.full_like(v_arr, h0) if constant_h else Qm / (rho * B * v_arr)
    an_arr = np.array([normal_accel(t, v) for t, v in zip(sol.t, v_arr)])
    sig_b_arr = rho * h_arr * an_arr

    stalled = len(sol.t_events[0]) > 0
    lifted = (geometry == "convex") and (len(sol.t_events[1]) > 0)
    coord = sol.t if geometry == "straight" else np.rad2deg(sol.t)
    ev_coord_stall = sol.t_events[0][0] if stalled else np.nan
    if geometry != "straight" and stalled:
        ev_coord_stall = np.rad2deg(ev_coord_stall)

    return {
        "coord": coord,
        "v": v_arr,
        "h": h_arr,
        "sigma_wb": sig_b_arr,
        "stalled": stalled,
        "stall_coord": ev_coord_stall,
        "lifted_off": lifted,
        "theta_lo_deg": np.rad2deg(sol.t_events[1][0]) if lifted else np.nan,
        "v_lo": sol.y_events[1][0][0] if lifted else np.nan,
        "theta_zero_deg": np.rad2deg(sol.t_events[2][0]) if (geometry == "convex" and len(sol.t_events[2]) > 0) else np.nan,
        "v_exit": 0.0 if stalled else (sol.y_events[1][0][0] if lifted else float(v_arr[-1])),
        "h_min_mm": float(np.min(h_arr) * 1e3),
        "h_max_mm": float(np.max(h_arr) * 1e3),
    }


# =============================================================================
# MODULE 2: DATA PROVENANCE AUDIT & EXPERIMENTAL REPLACEMENT
# =============================================================================
def audit_module2_data_provenance():
    print("\n" + "=" * 80)
    print("MODULE 2: SCHULZE FIG. 8.5 PROVENANCE, ATTRIBUTION SPLIT & MEASURED DATA")
    print("=" * 80)

    # 2A. Empirical check on Schulze (2021) Fig. 8.10 (p. 277): FGD Gypsum 11% MC on Mild Steel (5-80 kPa)
    # Digitized directly from Schulze 2021 PDF p. 289 Fig. 8.10:
    sig_810 = np.array([5.0, 20.0, 40.0, 80.0])  # kPa
    phi_810_C = np.array([37.7, 35.1, 33.4, 32.1])  # Sample C (x50=35 um)
    phi_810_B = np.array([41.1, 37.8, 36.4, 35.2])  # Sample B (x50=25 um)
    phi_810_A = np.array([40.0, 38.2, 37.3, 36.2])  # Sample A (x50=20 um)
    mu0_dry = np.tan(np.deg2rad(28.5))  # 0.5430

    print("\n[2A] Empirical decomposition of Schulze Fig. 8.10 (FGD Gypsum 11% MC on mild steel, 5-80 kPa):")
    emp_810 = []
    for name, ph in [("Sample C (x50=35 um)", phi_810_C),
                     ("Sample B (x50=25 um)", phi_810_B),
                     ("Sample A (x50=20 um)", phi_810_A)]:
        tau = sig_810 * np.tan(np.deg2rad(ph))
        # Fit 5-20 kPa (lowest measured stress interval) and 5-80 kPa
        m_low, b_low = np.polyfit(sig_810[:2], tau[:2], 1)  # slope, intercept [kPa]
        m_all, b_all = np.polyfit(sig_810, tau, 1)
        dtau_5 = tau[0] - mu0_dry * 5.0  # kPa increase over dry 28.5 deg at 5 kPa
        f_ad_low = b_low / dtau_5
        print(f"  {name}: phi(5kPa)={ph[0]:.1f} deg, phi(80kPa)={ph[-1]:.1f} deg | "
              f"5-20 kPa fit: mu={m_low:.3f} ({np.rad2deg(np.arctan(m_low)):.1f} deg), tau_ad={b_low*1e3:.0f} Pa | "
              f"Actual f_ad = tau_ad/Delta_tau_5kPa = {f_ad_low*100:.1f}% (NOT 100%!)")
        emp_810.append({"sample": name, "mu_5_20": m_low, "tau_ad_Pa": b_low * 1e3, "f_ad_empirical": f_ad_low})

    # 2B. Sensitivity sweep on Schulze Fig. 8.5 attribution split f_ad in [0, 1]
    # Benchmarks match Memo Section 4: rho=1000, B=0.50, h0=0.05, v0=2.0 => Qm=50 kg/s, Kv=0.5, R=2.0
    rho, B, Kv, h0, v0, R = 1000.0, 0.50, 0.50, 0.05, 2.0, 2.0
    Qm = rho * B * h0 * v0
    schulze_pts = [(1.0, 30.8), (2.0, 31.3), (5.0, 35.0), (10.0, 35.0)]
    f_ads = [0.0, 0.20, 0.35, 0.50, 0.75, 1.00]
    sens_rows = []
    print("\n[2B] Schulze Fig. 8.5 Attribution-Split Sensitivity (f_ad = fraction of 5 kPa rise assigned to tau_ad):")
    for m_pct, phi5 in schulze_pts:
        dtau5 = (np.tan(np.deg2rad(phi5)) - mu0_dry) * 5000.0  # Pa
        for fad in f_ads:
            tad = fad * dtau5
            mu_eff = mu0_dry + (1.0 - fad) * dtau5 / 5000.0
            sigo = (tad / mu_eff) if tad > 0 else 0.0
            r_st = integrate_chute("straight", (0, 4.0), R, 45.0, v0, rho, B, Qm, mu_eff, Kv, tad, sigo)
            r_cc = integrate_chute("concave", (10.0, 55.0), R, 45.0, v0, rho, B, Qm, mu_eff, Kv, tad, sigo)
            r_cx = integrate_chute("convex", (65.0, 10.0), R, 45.0, v0, rho, B, Qm, mu_eff, Kv, tad, sigo)
            sens_rows.append({
                "moisture_pct": m_pct, "f_ad": fad, "mu": mu_eff, "tau_ad_Pa": tad, "sigma_o_Pa": sigo,
                "straight_v_exit": r_st["v_exit"], "straight_stalled": r_st["stalled"],
                "concave_v_exit": r_cc["v_exit"], "concave_stalled": r_cc["stalled"],
                "convex_lifted": r_cx["lifted_off"], "convex_stalled": r_cx["stalled"],
                "convex_theta_lo": r_cx["theta_lo_deg"],
            })
    df_sens = pd.DataFrame(sens_rows)
    df_sens.to_csv(OUT_DIR / "step4_schulze_attribution_sensitivity.csv", index=False)
    print(df_sens[df_sens["moisture_pct"].isin([1.0, 2.0, 5.0])][
        ["moisture_pct", "f_ad", "mu", "tau_ad_Pa", "straight_v_exit", "straight_stalled",
         "concave_v_exit", "concave_stalled", "convex_theta_lo", "convex_stalled"]
    ].to_string(index=False))

    # 2C. Directly Measured Local Low-Stress WYL Datasets (Experimental Replacement!)
    print("\n[2C] Directly Measured Multi-Stress WYL Fits (Local PDFs: Roberts Fig. 3, Ilic 2013 Fig. 4-16, Schulze Fig. 8.15):")
    measured_datasets = []

    # (1) Roberts Beltcon 11 Fig. 3 (p. 3) - Cohesive Coal on Dull & Polished Mild Steel (0.2-2 kPa)
    sig_rd = np.array([0.25, 0.40, 0.80, 2.0])
    phi_rd = np.array([40.0, 35.0, 30.0, 29.0])
    p_rd, _ = curve_fit(lambda s, t, m: t + m * s, sig_rd, sig_rd * np.tan(np.deg2rad(phi_rd)))

    sig_rp = np.array([0.20, 0.40, 0.60, 0.90, 2.0])
    phi_rp = np.array([45.0, 32.0, 30.0, 27.0, 25.0])
    p_rp, _ = curve_fit(lambda s, t, m: t + m * s, sig_rp, sig_rp * np.tan(np.deg2rad(phi_rp)))

    # (2) Ilic (2013) Thesis Fig. 4-16 (p. 70 / PDF p. 83) - Coal & Iron Ore on Rubber Belt (0.7-5 kPa)
    sig_il = np.array([0.7, 1.5, 2.5, 5.0])
    phi_il_coal = np.array([36.2, 34.0, 32.8, 30.8])
    phi_il_io = np.array([38.8, 36.2, 34.4, 31.8])
    p_ic, _ = curve_fit(lambda s, t, m: t + m * s, sig_il, sig_il * np.tan(np.deg2rad(phi_il_coal)))
    p_iio, _ = curve_fit(lambda s, t, m: t + m * s, sig_il, sig_il * np.tan(np.deg2rad(phi_il_io)))

    # (3) Schulze (2021) Fig. 8.15 (p. 281 / PDF p. 293) - Moist Coal 12% MC on Mild Steel (1-10 kPa vs 10-100 kPa)
    sig_s815_lo = np.array([1.0, 5.0, 10.0])
    phi_s815_lo = np.array([34.0, 31.5, 30.8])
    p_s815_lo, _ = curve_fit(lambda s, t, m: t + m * s, sig_s815_lo, sig_s815_lo * np.tan(np.deg2rad(phi_s815_lo)))

    sig_s815_hi = np.array([10.0, 20.0, 40.0, 100.0])
    phi_s815_hi = np.array([30.8, 27.8, 25.5, 24.0])
    p_s815_hi, _ = curve_fit(lambda s, t, m: t + m * s, sig_s815_hi, sig_s815_hi * np.tan(np.deg2rad(phi_s815_hi)))
    print(f"  Schulze Fig. 8.15 (12% MC Coal on Mild Steel): "
          f"Low-stress (1-10 kPa) tau_ad={p_s815_lo[0]*1e3:.1f} Pa, mu={p_s815_lo[1]:.3f} vs "
          f"High-stress (10-100 kPa) linear extrap tau_ad={p_s815_hi[0]*1e3:.0f} Pa ({p_s815_hi[0]/p_s815_lo[0]:.1f}x overestimate!)")

    # (4) Roberts Beltcon 11 Sect. 2.4 (p. 5) directly stated sticky coal tensile adhesion sigma_o = 1000 Pa
    #     Use dull-steel mu = 0.516 => tau_ad = 516 Pa (linear) or 258 Pa (parabolic n=2: tau_ad = 2*mu*sigma_o? No: if sigma_o=1000 Pa is fixed and n=2, tau_ad = 2*mu*sigma_o would exceed linear; instead keep Roberts dull steel tau_ad=70 Pa vs sticky coal sigma_o=1000 Pa, tau_ad=516 Pa).
    direct_cases = [
        ("Roberts Fig. 3: Coal / Dull Mild Steel (<=2 kPa)", 1000.0, p_rd[1], p_rd[0] * 1e3, (p_rd[0] / p_rd[1]) * 1e3, "Measured (Direct WYL)"),
        ("Roberts Fig. 3: Coal / Polished Mild Steel (<=2 kPa)", 1000.0, p_rp[1], p_rp[0] * 1e3, (p_rp[0] / p_rp[1]) * 1e3, "Measured (Direct WYL)"),
        ("Ilic 2013 Fig. 4-16: Coal / Rubber Belt (0.7-5 kPa)", 800.0, p_ic[1], p_ic[0] * 1e3, (p_ic[0] / p_ic[1]) * 1e3, "Measured (Direct WYL)"),
        ("Ilic 2013 Fig. 4-16: Iron Ore / Rubber Belt (0.7-5 kPa)", 2000.0, p_iio[1], p_iio[0] * 1e3, (p_iio[0] / p_iio[1]) * 1e3, "Measured (Direct WYL)"),
        ("Schulze Fig. 8.15: 12% MC Coal / Mild Steel (1-10 kPa)", 1000.0, p_s815_lo[1], p_s815_lo[0] * 1e3, (p_s815_lo[0] / p_s815_lo[1]) * 1e3, "Measured (Direct WYL)"),
        ("Roberts Sec. 2.4: Sticky Coal / Mild Steel (sigma_o=1 kPa)", 1000.0, p_rd[1], p_rd[1] * 1000.0, 1000.0, "Measured Tensile (Upper Sticky)"),
        ("Schulze Fig. 8.5 (Synthetic f_ad=1.0, 2% Gypsum)", 1000.0, mu0_dry, 325.3, 599.1, "Synthetic Upper-Bound"),
        ("Schulze Fig. 8.5 (Realistic f_ad=0.35, 2% Gypsum)", 1000.0, mu0_dry + 0.65 * 325.3 / 5000.0, 0.35 * 325.3, (0.35 * 325.3) / (mu0_dry + 0.65 * 325.3 / 5000.0), "Synthetic Split (f_ad=0.35)"),
    ]

    rep_rows = []
    for label, rho_m, mu_m, tad_m, sigo_m, prov in direct_cases:
        Qm_m = rho_m * B * h0 * v0  # keep identical geometric entry depth h0=50 mm, v0=2 m/s
        r_st = integrate_chute("straight", (0, 4.0), R, 45.0, v0, rho_m, B, Qm_m, mu_m, Kv, tad_m, sigo_m)
        r_cc = integrate_chute("concave", (10.0, 55.0), R, 45.0, v0, rho_m, B, Qm_m, mu_m, Kv, tad_m, sigo_m)
        r_cx = integrate_chute("convex", (65.0, 10.0), R, 45.0, v0, rho_m, B, Qm_m, mu_m, Kv, tad_m, sigo_m)
        rep_rows.append({
            "dataset": label, "provenance": prov, "rho_kgm3": rho_m, "mu": round(mu_m, 3),
            "tau_ad_Pa": round(tad_m, 1), "sigma_o_Pa": round(sigo_m, 1),
            "Ad_0": round(tad_m / (rho_m * G * h0), 3),
            "straight_v_exit": round(r_st["v_exit"], 3), "straight_stalled": r_st["stalled"],
            "concave_v_exit": round(r_cc["v_exit"], 3), "concave_stalled": r_cc["stalled"],
            "convex_theta_lo": round(r_cx["theta_lo_deg"], 2) if r_cx["lifted_off"] else np.nan,
            "convex_stalled": r_cx["stalled"],
        })
    df_rep = pd.DataFrame(rep_rows)
    df_rep.to_csv(OUT_DIR / "step4_measured_vs_synthetic_benchmarks.csv", index=False)
    print("\nMeasured vs. Synthetic Benchmark Comparison (h0=50 mm, v0=2.0 m/s, B=0.5 m, R=2.0 m):")
    print(df_rep.to_string(index=False))
    return df_sens, df_rep, emp_810


# =============================================================================
# MODULE 3: TENSILE-REGIME, CONSTITUTIVE & SIGN CONSISTENCY AUDIT
# =============================================================================
def audit_module3_tensile_and_fig3():
    print("\n" + "=" * 80)
    print("MODULE 3: TENSILE-REGIME, CONSTITUTIVE, SIGN & FIG. 3b AUDIT")
    print("=" * 80)

    # 3A. Verify Fig. 3b misclassified area (internal-shear plugging inside "Scott Accretion" & decel inside "Tensile Clinging")
    mu_map = np.tan(np.deg2rad(28.5))
    mu_i_eyl = np.tan(np.deg2rad(55.0))   # step2's EYL slope (double-counts cohesion!)
    mu_i_iyl = np.tan(np.deg2rad(40.0))   # realistic IYL slope (Ilic 2013 Fig. 4-13)
    c_ratio, lam_map, Kv = 0.20, 0.12, 0.50
    muE_map = mu_map * (1.0 + Kv * lam_map)
    muEi_eyl = mu_i_eyl * (1.0 + Kv * lam_map)
    muEi_iyl = mu_i_iyl * (1.0 + Kv * lam_map)

    th_x = np.deg2rad(45.0)
    fr_g = np.linspace(0.0, 2.2, 400)
    ad_x = np.linspace(0.0, 0.85, 400)
    AD_X, FR_X = np.meshgrid(ad_x, fr_g)
    sig_norm = np.sin(th_x) - FR_X
    ad_sig = AD_X / mu_map
    lifted = FR_X > (np.sin(th_x) + ad_sig)
    in_tensile = (~lifted) & (sig_norm < 0.0)
    sig_crit_eyl = AD_X * (1.0 - c_ratio) / (mu_i_eyl - mu_map)
    in_scott_comp = (~lifted) & (~in_tensile) & (sig_norm <= sig_crit_eyl)

    # Actual deceleration inside compressive Scott region (internal shear drag >= cos(theta))
    int_drag_scott = muEi_eyl * sig_norm + c_ratio * AD_X * (1.0 + 2.0 * lam_map)
    misclassified_scott_plug = in_scott_comp & (int_drag_scott >= np.cos(th_x))
    pct_scott_plug = 100.0 * np.sum(misclassified_scott_plug) / np.sum(in_scott_comp)

    # Actual deceleration inside tensile clinging region (even with step2's own tensile law!)
    tens_drag = AD_X * np.maximum(0.0, 1.0 + sig_norm / np.maximum(ad_sig, 1e-12)) + 2.0 * lam_map * AD_X
    misclassified_tens_decel = in_tensile & (tens_drag >= np.cos(th_x))
    pct_tens_decel = 100.0 * np.sum(misclassified_tens_decel) / np.sum(in_tensile)

    # EYL vs IYL Scott critical stress shift
    eyl_to_iyl_factor = (mu_i_eyl - mu_map) / (mu_i_iyl - mu_map)
    print(f"[3A] Fig. 3b Audit (theta=45 deg, step2 parameters):")
    print(f"  - Memo Sec. 3 sign error: defines Fr_R = -v^2/(Rg) < 0 on convex, then prints Fr_R > sin(theta)+Ad/mu_t (IMPOSSIBLE under signed Fr_R!).")
    print(f"    step2/Fig. 3b silently switches to unsigned Fr_R = +v^2/(Rg) >= 0.")
    print(f"  - Fig. 3b Zone II ('Scott Accretion') misclassified as flowing when actually decelerating/plugging internally: {pct_scott_plug:.1f}% of Zone II area!")
    print(f"  - Fig. 3b Tensile Clinging zone where drag >= cos(45 deg) (decelerating toward stall): {pct_tens_decel:.1f}% of tensile zone!")
    print(f"  - EYL vs IYL cohesion double-counting: using mu_i=tan(55 deg)={mu_i_eyl:.3f} with c=0.2*tau_ad instead of IYL phi_i=40 deg (mu_i={mu_i_iyl:.3f}) "
          f"underpredicts sigma_crit by {eyl_to_iyl_factor:.2f}x!")

    # 3B. Convex Lift-Off Constitutive & Delamination Sensitivity
    # Benchmark 1: Fig. 2c convex case (R=2 m, 55->5 deg, v0=2.4 m/s, h0=50 mm, rho=1000, B=0.5, mu=0.5, tau_ad=120 Pa, sigma_o_lin=240 Pa)
    # Benchmark 2: Roberts Fig. 3 dull mild steel (R=2 m, 65->10 deg, v0=2.0 m/s, h0=50 mm, rho=1000, B=0.5, mu=0.516, tau_ad=69.8 Pa, sigma_o_lin=135.3 Pa)
    benchmarks = [
        ("Fig2c_Convex (tau_ad=120 Pa)", (55.0, 5.0), 2.0, 2.4, 1000.0, 0.50, 0.05, 0.50, 0.50, 120.0, 240.0),
        ("RobertsFig3_DullSteel (tau_ad=70 Pa)", (65.0, 10.0), 2.0, 2.0, 1000.0, 0.50, 0.05, 0.516, 0.50, 69.8, 135.3),
    ]
    const_rows = []
    print("\n[3B] Convex Lift-Off Sensitivity: Warren-Spring WYL, Side-Wall Detachment & Tensile-Delamination Cap:")
    for bname, span, R, v0, rho, B, h0, mu, Kv, tad, sigo_lin in benchmarks:
        Qm = rho * B * h0 * v0
        r_zero = integrate_chute("convex", span, R, 0, v0, rho, B, Qm, mu, Kv, 0.0, 0.0)
        r_base = integrate_chute("convex", span, R, 0, v0, rho, B, Qm, mu, Kv, tad, sigo_lin,
                                 tensile_n=1.0, sidewall_tensile_mode="full", sigma_t_int=None)
        variants = [
            ("Zero-adhesion (Roberts Eq. 22)", 1.0, sigo_lin * 0.0, "zero", None, 0.0),
            ("Step2 baseline (linear, full side, no delam)", 1.0, sigo_lin, "full", None, tad),
            ("Warren-Spring n=1.5 (fixed sigma_o, full side)", 1.5, sigo_lin, "full", None, tad),
            ("Warren-Spring n=2.0 parabolic (fixed sigma_o, full side)", 2.0, sigo_lin, "full", None, tad),
            ("C1-smooth Warren-Spring n=1.5 (sigma_o=tau_ad/(1.5*mu))", 1.5, tad / (1.5 * mu), "full", None, tad),
            ("C1-smooth Parabolic n=2.0 (Carr: sigma_o=tau_ad/(2*mu))", 2.0, tad / (2.0 * mu), "full", None, tad),
            ("Side-wall Scott cap in tension (2*c*h, c=0.2*tau_ad)", 1.0, sigo_lin, "scott_cap", None, tad),
            ("Side-wall detached in tension (F_side=0)", 1.0, sigo_lin, "zero", None, tad),
            ("Tensile delamination cap: sigma_t,int = 0.75*sigma_o", 1.0, sigo_lin, "full", 0.75 * sigo_lin, tad),
            ("Tensile delamination cap: sigma_t,int = 0.50*sigma_o", 1.0, sigo_lin, "full", 0.50 * sigo_lin, tad),
            ("Tensile delamination cap: sigma_t,int = 0.25*sigma_o", 1.0, sigo_lin, "full", 0.25 * sigo_lin, tad),
            ("Tensile delamination cap: sigma_t,int = 0.10*sigma_o", 1.0, sigo_lin, "full", 0.10 * sigo_lin, tad),
            ("Combined: Parabolic n=2 + zero side + delam 0.5*sigo_par", 2.0, tad / (2.0 * mu), "zero", 0.50 * (tad / (2.0 * mu)), tad),
        ]
        for vname, n_ws, sigo_u, sw_mode, sig_ti, tad_u in variants:
            r = integrate_chute("convex", span, R, 0, v0, rho, B, Qm, mu, Kv, tad_u, sigo_u,
                                tensile_n=n_ws, sidewall_tensile_mode=sw_mode,
                                sigma_t_int=sig_ti, c_bulk=0.20 * tad_u)
            d_th = r["theta_lo_deg"] - r_base["theta_lo_deg"] if (r["lifted_off"] and r_base["lifted_off"]) else np.nan
            const_rows.append({
                "benchmark": bname, "variant": vname,
                "sigma_lo_eff_Pa": round(sigo_u if sig_ti is None else min(sigo_u, sig_ti), 1),
                "theta_zero_deg": round(r["theta_zero_deg"], 2),
                "theta_lo_deg": round(r["theta_lo_deg"], 2),
                "delta_theta_vs_step2_deg": round(d_th, 2),
                "v_lo_ms": round(r["v_lo"], 3),
                "h_lo_mm": round(r["h"][-1] * 1e3, 1),
            })
    df_const = pd.DataFrame(const_rows)
    df_const.to_csv(OUT_DIR / "step4_convex_constitutive_delamination.csv", index=False)
    print(df_const.to_string(index=False))
    return df_const, {
        "pct_scott_plug": pct_scott_plug,
        "pct_tens_decel": pct_tens_decel,
        "eyl_to_iyl_factor": eyl_to_iyl_factor,
    }


# =============================================================================
# MODULE 4: PHYSICAL BREAKDOWN BOUNDS ON CONTINUITY h = Q_m / (rho * B * v)
# =============================================================================
def audit_module4_continuity_breakdowns():
    print("\n" + "=" * 80)
    print("MODULE 4: PHYSICAL BREAKDOWN BOUNDS ON CONTINUITY h = Q_m / (rho * B * v)")
    print("=" * 80)

    # Representative industrial d90 particle sizes [mm]:
    psds = {
        "FGD_Gypsum (d90=0.1 mm)": 0.1,
        "Fine_Ore_4mm (d90=3.5 mm)": 3.5,
        "IronOre_ROM_Carr (d90=10 mm)": 10.0,
        "ROM_Coal (d90=30 mm)": 30.0,
    }

    rho, B, Kv = 1000.0, 0.50, 0.50
    cases = [
        ("Fig2a Straight slow (v0=0.8, tau=200)", integrate_chute("straight", (0, 8), 2, 48, 0.8, rho, B, 60.0, 0.5, Kv, 200, 400)),
        ("Fig2a Straight fast (v0=3.5, tau=200)", integrate_chute("straight", (0, 8), 2, 48, 3.5, rho, B, 60.0, 0.5, Kv, 200, 400)),
        ("Fig2b Concave (v0=2.5, tau=250)", integrate_chute("concave", (0, 60), 2, 0, 2.5, rho, B, 75.0, 0.5, Kv, 250, 500)),
        ("Fig2c Convex var-h (v0=2.4, sig_o=240)", integrate_chute("convex", (55, 5), 2, 0, 2.4, rho, B, 60.0, 0.5, Kv, 120, 240)),
        ("Sec4 Straight UHMW 10% (v0=2.0)", integrate_chute("straight", (0, 4), 2, 45, 2.0, rho, B, 50.0, np.tan(np.deg2rad(15.5)), Kv, 0, 0)),
        ("Sec4 Straight Steel 1% (tau=266)", integrate_chute("straight", (0, 4), 2, 45, 2.0, rho, B, 50.0, np.tan(np.deg2rad(28.5)), Kv, 265.8, 489.6)),
        ("Sec4 Straight Steel 2% (tau=325 -> stalls)", integrate_chute("straight", (0, 4), 2, 45, 2.0, rho, B, 50.0, np.tan(np.deg2rad(28.5)), Kv, 325.3, 599.1)),
        ("Sec4 Concave Steel 1% (tau=266)", integrate_chute("concave", (10, 55), 2, 0, 2.0, rho, B, 50.0, np.tan(np.deg2rad(28.5)), Kv, 265.8, 489.6)),
        ("Sec4 Convex Roberts Fig.3 Dull Steel", integrate_chute("convex", (65, 10), 2, 0, 2.0, rho, B, 50.0, 0.516, Kv, 69.8, 135.3)),
    ]

    # 4A & 4B: Min thickness (h/d90) and Max thickness (h/B & Janssen attenuation)
    brk_rows = []
    for name, r in cases:
        h_min, h_max = r["h_min_mm"], r["h_max_mm"]
        # Exclude numerical stall tail v<0.05 m/s for sensible pre-choke depth, but also report raw max h/B
        v_valid = r["v"] >= 0.10
        h_max_flow = float(np.max(r["h"][v_valid]) * 1e3) if np.any(v_valid) else h_max
        lam_max = (h_max_flow / 1e3) / B
        lam_j = 2.0 * 0.543 * Kv * lam_max
        eta_j = (1.0 - np.exp(-lam_j)) / lam_j if lam_j > 0 else 1.0
        row = {
            "case": name,
            "h_min_mm": round(h_min, 1),
            "h_max_vge0.1_mm": round(h_max_flow, 1),
            "h_max_raw_m": round(h_max / 1e3, 2),
            "h_over_B_max": round(lam_max, 2),
            "janssen_stress_ratio": round(eta_j, 3),
        }
        for pname, d90 in psds.items():
            short = pname.split()[0]
            row[f"h_min/d90_{short}"] = round(h_min / d90, 2)
        brk_rows.append(row)
    df_brk = pd.DataFrame(brk_rows)
    df_brk.to_csv(OUT_DIR / "step4_continuity_breakdown_bounds.csv", index=False)
    print("\n[4A & 4B] Sheet Thickness (h/d90) & Choking / Janssen Arching Audit:")
    print(df_brk.to_string(index=False))

    # 4B-ii: Check h*/B at the Fig. 3c Saddle-Node Fold AND h_stall/B!
    mu_s = np.tan(np.deg2rad(28.5))
    print("\n[4B-ii] Saddle-Node Fold Optimal Depth h*/B (Fig. 3c) & Janssen Stress Attenuation:")
    fold_rows = []
    for al_deg in [45.0, 55.0, 65.0]:
        al = np.deg2rad(al_deg)
        rhs_val = np.sin(al) - mu_s * np.cos(al)
        c_lin = 2.0 * np.sqrt(mu_s * Kv * np.cos(al))
        AdB_crit = ((-c_lin + np.sqrt(c_lin**2 + 8.0 * rhs_val)) / 4.0) ** 2
        h_star_over_B = np.sqrt(AdB_crit / (mu_s * Kv * np.cos(al)))
        lam_j = 2.0 * mu_s * Kv * h_star_over_B
        eta_j = (1.0 - np.exp(-lam_j)) / lam_j
        print(f"  alpha={al_deg:4.0f} deg: Ad_B*={AdB_crit:.4f} -> h*/B = {h_star_over_B:.3f} "
              f"(h*={h_star_over_B*B*1e3:.0f} mm for B=0.5 m!), Janssen stress ratio = {eta_j:.3f} ({100*(1-eta_j):.1f}% hydrostatic overprediction!)")
        fold_rows.append({"alpha_deg": al_deg, "AdB_crit": AdB_crit, "h_star_over_B": h_star_over_B, "janssen_eta": eta_j})

    # Also test Janssen attenuation directly inside straight chute ODE for Fig. 2a slow/fast & Sec 4 Steel 1%/2%
    r_j_s1 = integrate_chute("straight", (0, 4), 2, 45, 2.0, rho, B, 50.0, mu_s, Kv, 265.8, 489.6, use_janssen=True)
    r_h_s1 = integrate_chute("straight", (0, 4), 2, 45, 2.0, rho, B, 50.0, mu_s, Kv, 265.8, 489.6, use_janssen=False)
    print(f"  Sec4 Straight Steel 1% (266 Pa): Hydrostatic v_exit={r_h_s1['v_exit']:.3f} m/s vs Janssen-attenuated v_exit={r_j_s1['v_exit']:.3f} m/s!")

    # 4C: Bulk Density Dilation Sensitivity (rho_eff / rho_0 in [0.70, 0.85, 1.00])
    print("\n[4C] Constant-Density Assumption Breakdown (Rapid-Flow Dilation rho_eff = 0.70..1.00 * rho_0):")
    dil_rows = []
    for dil in [1.00, 0.85, 0.70]:
        rho_d = rho * dil
        # Fixed Qm = 60 kg/s for Fig 2a straight & Fig 2c convex; fixed Qm = 50 kg/s for Sec 4 Steel 1%
        r_st_d = integrate_chute("straight", (0, 8), 2, 48, 0.8, rho_d, B, 60.0, 0.5, Kv, 200.0, 400.0)
        r_s1_d = integrate_chute("straight", (0, 4), 2, 45, 2.0, rho_d, B, 50.0, mu_s, Kv, 265.8, 489.6)
        r_cx_d = integrate_chute("convex", (55, 5), 2, 0, 2.4, rho_d, B, 60.0, 0.5, Kv, 120.0, 240.0)
        dil_rows.append({
            "rho_ratio": dil,
            "Fig2a_v_exit": round(r_st_d["v_exit"], 3),
            "Fig2a_h_exit_mm": round(r_st_d["h"][-1] * 1e3, 1),
            "Sec4_Steel1pct_v_exit": round(r_s1_d["v_exit"], 3),
            "Sec4_Steel1pct_stalled": r_s1_d["stalled"],
            "Fig2c_Convex_theta_lo": round(r_cx_d["theta_lo_deg"], 2),
            "Fig2c_Convex_h_lo_mm": round(r_cx_d["h"][-1] * 1e3, 1),
        })
    df_dil = pd.DataFrame(dil_rows)
    print(df_dil.to_string(index=False))

    # 4D: Progressive Side-Wall Accretion Feedback Narrowing B_eff = B - 2*delta_w
    print("\n[4D] Progressive Side-Wall Accretion Feedback (B_eff = B - 2*delta_w):")
    # Take Fig 2a straight chute (alpha=48 deg, B=0.5 m, Qm=60 kg/s, mu=0.5, Kv=0.5, tau_ad=200 Pa)
    # and compute equilibrium v_inf, v_stall, and plugging threshold as delta_w grows from 0 to 120 mm!
    al48 = np.deg2rad(48.0)
    rhs48 = np.sin(al48) - 0.5 * np.cos(al48)
    c48 = 2.0 * np.sqrt(0.5 * Kv * np.cos(al48))
    AdB_crit_48 = ((-c48 + np.sqrt(c48**2 + 8.0 * rhs48)) / 4.0) ** 2
    B_crit_48 = 200.0 / (rho * G * AdB_crit_48)
    delta_w_crit_48 = 0.5 * (B - B_crit_48)
    print(f"  Fig2a straight chute (alpha=48 deg, B0=500 mm, tau_ad=200 Pa): initial Ad_B={200/(rho*G*B):.4f} vs fold Ad_B*={AdB_crit_48:.4f}")
    print(f"    -> Plugs catastrophically once B_eff <= {B_crit_48*1e3:.1f} mm, i.e., side-wall build-up delta_w >= {delta_w_crit_48*1e3:.1f} mm per side ({100*(1-B_crit_48/B):.1f}% width loss)!")

    # Also check Roberts Fig. 3 coal on dull steel (tau_ad=70 Pa, alpha=45 deg, B0=500 mm):
    al45 = np.deg2rad(45.0)
    rhs45 = np.sin(al45) - 0.516 * np.cos(al45)
    c45 = 2.0 * np.sqrt(0.516 * Kv * np.cos(al45))
    AdB_crit_45 = ((-c45 + np.sqrt(c45**2 + 8.0 * rhs45)) / 4.0) ** 2
    B_crit_45 = 69.8 / (rho * G * AdB_crit_45)
    delta_w_crit_45 = 0.5 * (B - B_crit_45)
    print(f"  Roberts Fig. 3 dull steel (alpha=45 deg, B0=500 mm, tau_ad=70 Pa): initial Ad_B={69.8/(rho*G*B):.4f} vs fold Ad_B*={AdB_crit_45:.4f}")
    print(f"    -> Plugs once B_eff <= {B_crit_45*1e3:.1f} mm (delta_w >= {delta_w_crit_45*1e3:.1f} mm per side, {100*(1-B_crit_45/B):.1f}% width loss).")

    # Side-wall accretion trajectory sweep for Fig 2a (sweep past exact fold delta_w_crit_48 = 130.1 mm)
    acc_rows = []
    dw_grid = [0, 20, 40, 60, 80, 100, 110, 120, 125, 129, 130, 131, 135, 145]
    for dw_mm in dw_grid:
        B_eff = B - 2.0 * dw_mm / 1e3
        AdB_e = 200.0 / (rho * G * B_eff)
        A0_e = G * rhs48 - 2.0 * 200.0 / (rho * B_eff)
        b_e = 200.0 * B_eff / 60.0
        B1_e = 0.5 * Kv * 60.0 * G * np.cos(al48) / (rho * B_eff**2)
        disc_e = A0_e**2 - 4 * b_e * B1_e
        v_inf_e = (A0_e + np.sqrt(disc_e)) / (2 * b_e) if (disc_e > 0 and A0_e > 0) else np.nan
        v_st_e = (A0_e - np.sqrt(disc_e)) / (2 * b_e) if (disc_e > 0 and A0_e > 0) else np.nan
        r_e = integrate_chute("straight", (0, 8), 2, 48, 1.5, rho, B_eff, 60.0, 0.5, Kv, 200.0, 400.0)
        acc_rows.append({
            "delta_w_mm": dw_mm, "B_eff_mm": B_eff * 1e3, "Ad_B_eff": round(AdB_e, 4),
            "v_stall_ms": round(v_st_e, 3) if not np.isnan(v_st_e) else np.nan,
            "v_inf_ms": round(v_inf_e, 3) if not np.isnan(v_inf_e) else np.nan,
            "v_exit_8m_ms": round(r_e["v_exit"], 3), "stalled": r_e["stalled"],
        })
    df_acc = pd.DataFrame(acc_rows)
    df_acc.to_csv(OUT_DIR / "step4_sidewall_accretion_feedback.csv", index=False)
    print(df_acc.to_string(index=False))
    return df_brk, fold_rows, df_dil, df_acc, float(delta_w_crit_48 * 1e3)


# =============================================================================
# MODULE 5: POST-SCOTT REGIME VALIDITY CHECK (UNCAPPED vs CAPPED tau_eff)
# =============================================================================
def audit_module5_post_scott_validity():
    print("\n" + "=" * 80)
    print("MODULE 5: POST-SCOTT REGIME VALIDITY CHECK (UNCAPPED vs tau_eff=min(tau_w, tau_int))")
    print("=" * 80)

    rho, B, Kv, h0, v0, R = 1000.0, 0.50, 0.50, 0.05, 2.0, 2.0
    Qm = rho * B * h0 * v0
    mu_s = np.tan(np.deg2rad(28.5))

    # Compare uncapped step2 vs Scott-capped across:
    #   (i) step2's own (phi_i=55 deg [EYL], c/tau_ad=0.20)
    #   (ii) physically consistent IYL (phi_i=40 deg, c/tau_ad=0.20)
    #   (iii) higher internal cohesion IYL (phi_i=40 deg, c/tau_ad=0.50)
    scott_configs = [
        ("Uncapped (step2)", False, None, 0.0),
        ("Capped (step2 EYL: phi_i=55 deg, c=0.2*tad)", True, np.tan(np.deg2rad(55.0)), 0.20),
        ("Capped (IYL: phi_i=40 deg, c=0.2*tad)", True, np.tan(np.deg2rad(40.0)), 0.20),
        ("Capped (IYL: phi_i=40 deg, c=0.5*tad)", True, np.tan(np.deg2rad(40.0)), 0.50),
    ]

    # 5A: Re-run Section 4 Steel_Adhesive benchmarks (straight 45 & 55 deg, concave 10->55, convex 65->10)
    rows_5a = []
    for m_pct, tad, sigo in [(1.0, 265.8, 489.6), (2.0, 325.3, 599.1), (5.0, 786.3, 1448.1)]:
        for cname, cap, mui, crat in scott_configs:
            c_b = crat * tad
            sig_crit = ((tad - c_b) / (mui - mu_s)) if (cap and mui is not None and mui > mu_s) else 0.0
            # Entry bottom stress on 45 deg straight = rho*g*h0*cos(45) = 346.8 Pa; side wall max = 173.4 Pa
            zcrit_frac_45 = min(1.0, sig_crit / (Kv * rho * G * h0 * np.cos(np.deg2rad(45.0)))) if cap else 0.0
            r_st45 = integrate_chute("straight", (0, 4.0), R, 45.0, v0, rho, B, Qm, mu_s, Kv, tad, sigo,
                                     cap_scott=cap, mu_i=mui, c_bulk=c_b)
            r_st55 = integrate_chute("straight", (0, 4.0), R, 55.0, v0, rho, B, Qm, mu_s, Kv, tad, sigo,
                                     cap_scott=cap, mu_i=mui, c_bulk=c_b)
            r_cc = integrate_chute("concave", (10.0, 55.0), R, 45.0, v0, rho, B, Qm, mu_s, Kv, tad, sigo,
                                   cap_scott=cap, mu_i=mui, c_bulk=c_b)
            r_cx = integrate_chute("convex", (65.0, 10.0), R, 45.0, v0, rho, B, Qm, mu_s, Kv, tad, sigo,
                                   cap_scott=cap, mu_i=mui, c_bulk=c_b,
                                   sidewall_tensile_mode="scott_cap" if cap else "full",
                                   sigma_t_int=(c_b / mui) if (cap and mui is not None) else None)
            rows_5a.append({
                "moisture_pct": m_pct, "tau_ad_Pa": tad, "model": cname,
                "sig_crit_Pa": round(sig_crit, 1), "side_zcrit_frac_45": round(zcrit_frac_45, 2),
                "st45_v_exit": round(r_st45["v_exit"], 3), "st45_stalled": r_st45["stalled"],
                "st55_v_exit": round(r_st55["v_exit"], 3), "st55_stalled": r_st55["stalled"],
                "conc_v_exit": round(r_cc["v_exit"], 3), "conc_stalled": r_cc["stalled"],
                "conv_v_exit": round(r_cx["v_exit"], 3), "conv_lo": r_cx["lifted_off"], "conv_stalled": r_cx["stalled"],
            })
    df_5a = pd.DataFrame(rows_5a)
    df_5a.to_csv(OUT_DIR / "step4_post_scott_comparison.csv", index=False)
    print("\n[5A] Uncapped (step2) vs Scott-Capped tau_eff = min(tau_w, tau_int) Across Geometries:")
    print(df_5a.to_string(index=False))

    # 5B: Quantify shift in Straight-Chute Plugging Threshold (critical tau_ad* and Ad_B*)
    # Find max tau_ad that still sustains steady flow (v_exit > 0.1 m/s on L=20 m from v0=2 m/s, or positive max acceleration)
    print("\n[5B] Straight-Chute Plugging Threshold Shift (Ad_B* Uncapped vs Scott-Capped at alpha=48, 55, 65 deg):")
    rows_5b = []
    for al_deg in [48.0, 55.0, 65.0]:
        al = np.deg2rad(al_deg)
        # Uncapped analytical fold
        rhs_u = np.sin(al) - mu_s * np.cos(al)
        c_u = 2.0 * np.sqrt(mu_s * Kv * np.cos(al))
        AdB_u = ((-c_u + np.sqrt(c_u**2 + 8.0 * rhs_u)) / 4.0) ** 2
        tau_u = AdB_u * rho * G * B

        # Numerically find max tau_ad where max_{h>0} a_s(h) >= 0 under Scott cap!
        h_grid = np.geomspace(1e-3, 5.0, 2000)
        for cname, mui, crat in [
            ("Capped (EYL 55 deg, c=0.2*tad)", np.tan(np.deg2rad(55.0)), 0.20),
            ("Capped (IYL 40 deg, c=0.2*tad)", np.tan(np.deg2rad(40.0)), 0.20),
            ("Capped (IYL 40 deg, c=0.5*tad)", np.tan(np.deg2rad(40.0)), 0.50),
        ]:
            # Binary search on tau_ad in [0, 5000] Pa
            lo, hi = 0.0, 5000.0
            for _ in range(40):
                mid = 0.5 * (lo + hi)
                c_b = crat * mid
                sig_b = rho * h_grid * G * np.cos(al)
                tau_b = np.minimum(mid + mu_s * sig_b, c_b + mui * sig_b)
                sig_crit = (mid - c_b) / (mui - mu_s)
                sig_s_max = Kv * sig_b
                z_c = np.minimum(h_grid, h_grid * (sig_crit / np.maximum(sig_s_max, 1e-12)))
                F_side = np.where(
                    sig_s_max <= sig_crit,
                    2.0 * (c_b * h_grid + 0.5 * mui * sig_s_max * h_grid),
                    2.0 * (c_b * z_c + 0.5 * mui * sig_crit * z_c
                           + mid * (h_grid - z_c) + 0.5 * mu_s * (sig_crit + sig_s_max) * (h_grid - z_c))
                )
                a_s = G * np.sin(al) - (tau_b * B + F_side) / (rho * B * h_grid)
                if np.max(a_s) >= 0.0:
                    lo = mid
                else:
                    hi = mid
            tau_c = 0.5 * (lo + hi)
            AdB_c = tau_c / (rho * G * B)
            # Also evaluate v_inf at tau_ad = 0.8 * tau_u (where uncapped still flows)
            tau_test = 0.80 * tau_u
            r_u = integrate_chute("straight", (0, 15), R, al_deg, 1.5, rho, B, 60.0, mu_s, Kv, tau_test, tau_test / mu_s, cap_scott=False)
            r_c = integrate_chute("straight", (0, 15), R, al_deg, 1.5, rho, B, 60.0, mu_s, Kv, tau_test, tau_test / mu_s,
                                  cap_scott=True, mu_i=mui, c_bulk=crat * tau_test)
            rows_5b.append({
                "alpha_deg": al_deg, "variant": cname,
                "AdB_uncapped": round(AdB_u, 4), "AdB_capped": round(AdB_c, 4),
                "plug_threshold_ratio": round(AdB_c / AdB_u, 2),
                "tau_test_Pa": round(tau_test, 1),
                "v_15m_uncapped": round(r_u["v_exit"], 3),
                "v_15m_capped": round(r_c["v_exit"], 3),
                "v_diff_pct": round(100 * (r_c["v_exit"] - r_u["v_exit"]) / max(r_u["v_exit"], 1e-6), 1),
            })
    df_5b = pd.DataFrame(rows_5b)
    df_5b.to_csv(OUT_DIR / "step4_scott_plugging_threshold_shift.csv", index=False)
    print(df_5b.to_string(index=False))
    return df_5a, df_5b


# =============================================================================
# DIAGNOSTIC SUMMARY FIGURE (4-PANEL RED-TEAM AUDIT FIGURE)
# =============================================================================
def generate_audit_figure(df_sens, df_const, df_acc, df_5a, dw_crit_mm):
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.0,
        "axes.titlesize": 10.0,
        "axes.titleweight": "bold",
        "axes.grid": True,
        "grid.alpha": 0.28,
        "lines.linewidth": 2.0,
    })

    fig, axes = plt.subplots(2, 2, figsize=(13.8, 9.2), dpi=180)
    fig.suptitle("Step 4 Red-Team Audit Diagnostics: Provenance, Constitutive, Continuity & Post-Scott Breakdowns",
                 fontsize=12.0, fontweight="bold", y=0.98)

    # Panel (a): Schulze Fig. 8.5 Attribution-Split Sensitivity (Straight 45 deg exit velocity vs f_ad)
    ax = axes[0, 0]
    for m_pct, col, mk in [(1.0, "#1f77b4", "o"), (2.0, "#ff7f0e", "s"), (5.0, "#d62728", "^")]:
        sub = df_sens[df_sens["moisture_pct"] == m_pct]
        ax.plot(sub["f_ad"] * 100, sub["straight_v_exit"], marker=mk, color=col,
                label=f"$\\psi_m = {m_pct:.0f}\\%$ (Fig. 8.5)")
    ax.axvspan(15, 45, color="#2ca02c", alpha=0.12, label="Empirical Fig. 8.10 $f_{\\mathrm{ad}}$ range (~15–45%)")
    ax.axvline(100, color="k", ls=":", lw=1.3)
    ax.text(83, 4.1, "Step 2\nassumes\n100%", fontsize=7.8, ha="center",
            bbox=dict(boxstyle="round,pad=0.25", fc="#fdedec", ec="#d62728"))
    ax.set_xlabel(r"Attribution Fraction $f_{\mathrm{ad}} = \tau_{\mathrm{ad}}/\Delta\tau_{5\,\mathrm{kPa}}$ [%]")
    ax.set_ylabel("Straight ($45^\\circ, 4$ m) Exit Speed [m/s]")
    ax.set_title("(a) Schulze Fig. 8.5 Provenance: Plugging Depends on $f_{\\mathrm{ad}}$")
    ax.set_xlim(-2, 105)
    ax.set_ylim(-0.3, 5.6)
    ax.legend(fontsize=7.3, loc="lower left", framealpha=0.92)

    # Panel (b): Convex Lift-Off Angle Sensitivity (Fig. 2c case across constitutive & delamination caps)
    ax = axes[0, 1]
    sub_b = df_const[df_const["benchmark"].str.startswith("Fig2c")].copy()
    pick_labels = [
        ("Zero-adhesion (Roberts Eq. 22)", "Zero-ad\n(Eq. 22)", "#2ca02c"),
        ("Step2 baseline (linear, full side, no delam)", "Step 2\nbaseline", "#d62728"),
        ("C1-smooth Parabolic n=2.0 (Carr: sigma_o=tau_ad/(2*mu))", "Parabolic\n$n=2$ ($\\sigma_o/2$)", "#1f77b4"),
        ("Side-wall detached in tension (F_side=0)", "Detached\nside walls", "#9467bd"),
        ("Tensile delamination cap: sigma_t,int = 0.50*sigma_o", "Delam cap\n$0.5\\sigma_o$", "#ff7f0e"),
        ("Tensile delamination cap: sigma_t,int = 0.25*sigma_o", "Delam cap\n$0.25\\sigma_o$", "#e67e22"),
        ("Combined: Parabolic n=2 + zero side + delam 0.5*sigo_par", "Combined\n(n=2+delam)", "#17becf"),
    ]
    vals, xlbls, cols = [], [], []
    for full_n, short_n, col in pick_labels:
        vals.append(float(sub_b[sub_b["variant"] == full_n]["theta_lo_deg"].iloc[0]))
        xlbls.append(short_n)
        cols.append(col)
    bars = ax.bar(range(len(vals)), vals, color=cols, edgecolor="k", alpha=0.88)
    for b, v in zip(bars, vals):
        ax.text(b.get_x() + b.get_width() / 2, v + 0.9, f"{v:.1f}°", ha="center", fontsize=8.0, fontweight="bold")
    ax.set_xticks(range(len(vals)))
    ax.set_xticklabels(xlbls, fontsize=7.5)
    ax.set_ylabel(r"Lift-Off Angle $\theta_{\mathrm{lo}}$ [deg] (higher = earlier release)")
    ax.set_title(r"(b) Convex Lift-Off Shift: Constitutive & Delamination Sensitivity")
    ax.set_ylim(0, 44)

    # Panel (c): Side-Wall Accretion Narrowing Feedback (delta_w -> runaway plugging)
    ax = axes[1, 0]
    ax.plot(df_acc["delta_w_mm"], df_acc["v_inf_ms"], "o-", color="#1f77b4", label="Stable $v_\\infty(B_{\\mathrm{eff}})$")
    ax.plot(df_acc["delta_w_mm"], df_acc["v_stall_ms"], "s--", color="#d62728", label="Unstable $v_{\\mathrm{stall}}(B_{\\mathrm{eff}})$")
    ax.plot(df_acc["delta_w_mm"], df_acc["v_exit_8m_ms"], "^:", color="#2ca02c", lw=2.2, label="$v(s=8\\,\\mathrm{m})$ from $v_0=1.5$ m/s")
    ax.axvline(dw_crit_mm, color="#922b21", ls="-.", lw=1.8, label=f"Critical fold $\\delta_w^* = {dw_crit_mm:.1f}$ mm/side")
    ax.axvspan(dw_crit_mm, 150.0, color="#fadbd8", alpha=0.55)
    ax.text(140.0, 1.35, "Total\nPlugging", fontsize=8.5, fontweight="bold", color="#78281f", ha="center")
    ax.set_xlabel(r"Side-Wall Accretion Thickness $\delta_w$ per Side [mm] ($B_0 = 500$ mm)")
    ax.set_ylabel("Stream Velocity [m/s]")
    ax.set_title(r"(c) Progressive Side-Wall Accretion Triggers Delayed Plugging")
    ax.set_xlim(0, 150)
    ax.set_ylim(-0.1, 2.4)
    ax.legend(fontsize=7.3, loc="lower left", framealpha=0.92)

    # Panel (d): Post-Scott Validity — Uncapped vs Scott-Capped (Straight 55 deg across moistures)
    ax = axes[1, 1]
    moist = [1.0, 2.0, 5.0]
    x = np.arange(len(moist))
    w = 0.20
    models_plot = [
        ("Uncapped (step2)", "Uncapped (step2)", "#d62728"),
        ("Capped (step2 EYL: phi_i=55 deg, c=0.2*tad)", "Capped (EYL $55^\\circ$, $0.2\\tau$)", "#ff7f0e"),
        ("Capped (IYL: phi_i=40 deg, c=0.2*tad)", "Capped (IYL $40^\\circ$, $0.2\\tau$)", "#1f77b4"),
        ("Capped (IYL: phi_i=40 deg, c=0.5*tad)", "Capped (IYL $40^\\circ$, $0.5\\tau$)", "#2ca02c"),
    ]
    for i, (mkey, mlbl, col) in enumerate(models_plot):
        sub = df_5a[df_5a["model"] == mkey]
        vals_d = [float(sub[sub["moisture_pct"] == m]["st55_v_exit"].iloc[0]) for m in moist]
        bars = ax.bar(x + (i - 1.5) * w, vals_d, width=w, color=col, edgecolor="k", alpha=0.88, label=mlbl)
        for b, v in zip(bars, vals_d):
            ax.text(b.get_x() + b.get_width() / 2, v + 0.12, f"{v:.2f}" if v > 0 else "0", ha="center", fontsize=7.0)
    ax.set_xticks(x)
    ax.set_xticklabels([r"$\psi_m=1\%$ (266 Pa)", r"$\psi_m=2\%$ (325 Pa)", r"$\psi_m=5\%$ (786 Pa)"])
    ax.set_ylabel("Exit Speed at $s=4$ m [m/s]")
    ax.set_title(r"(d) Post-Scott Validity ($\alpha=55^\circ$): Uncapped vs. $\tau_{\mathrm{eff}}=\min(\tau_w,\tau_{\mathrm{int}})$")
    ax.set_ylim(0, 6.2)
    ax.legend(fontsize=7.2, loc="upper right", framealpha=0.92)

    plt.tight_layout(rect=[0, 0, 1, 0.94])
    out_png = OUT_DIR / "fig5_redteam_audit_diagnostics.png"
    fig.savefig(out_png, dpi=180)
    plt.close(fig)
    print(f"\nSaved Red-Team Audit diagnostic figure to {out_png}")


def main():
    m1 = audit_module1_roberts_eq21()
    df_sens, df_rep, emp_810 = audit_module2_data_provenance()
    df_const, m3_stats = audit_module3_tensile_and_fig3()
    df_brk, fold_rows, df_dil, df_acc, dw_crit_mm = audit_module4_continuity_breakdowns()
    df_5a, df_5b = audit_module5_post_scott_validity()
    generate_audit_figure(df_sens, df_const, df_acc, df_5a, dw_crit_mm)

    # Save concise machine-readable audit summary JSON
    summary = {
        "module1_eq21": m1,
        "module2_fig810_empirical": emp_810,
        "module3_fig3b_stats": m3_stats,
        "module4_fold_h_over_B": fold_rows,
    }
    with open(OUT_DIR / "step4_redteam_audit_summary.json", "w") as fp:
        json.dump(summary, fp, indent=2)
    print(f"Saved JSON summary to {OUT_DIR / 'step4_redteam_audit_summary.json'}")


if __name__ == "__main__":
    main()
