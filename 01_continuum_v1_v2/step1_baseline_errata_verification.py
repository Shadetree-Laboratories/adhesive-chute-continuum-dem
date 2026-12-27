"""
Step 1: Roberts (Beltcon 11) Zero-Adhesion Baseline & Audited Errata Verification
=================================================================================
Symbolically (SymPy) and numerically (SciPy DOP853) verifies Roberts' Beltcon 11
concave (Eqs. 10-14), inverted-hood (Eqs. 15-20), and convex (Eqs. 21-26) curved
chute ODEs and closed-form solutions, and quantifies every audited erratum:
  - Eq. (19): sign typo (2*mu_E^2 + 1) vs (2*mu_E^2 - 1) in inverted hood
  - Eq. (26): omitted (1 + 2*mu_E^2) factor in convex chute
  - Eq. (21) [NEWLY DISCOVERED]: governing ODE sign error (+dv/dtheta vs -dv/dtheta)
    in downward convex chute flow (violates frictionless energy conservation!)
  - Eq. (36): belt acceleration length v_ey vs v_ex and m_b vs mu_b
  - Eq. (37): gravimetric wear thickness loss 1000x unit error (mm vs um)
  - Eq. (47)-(48): trajectory curvature radius missing tan(theta) term
  - Fig. 16: caption vs legend/plot factor-of-0.5 audit

Outputs saved alongside this script (./01_continuum_v1_v2/).
"""

from pathlib import Path
import numpy as np
import pandas as pd
import sympy as sp
from scipy.integrate import solve_ivp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT_DIR = Path(__file__).resolve().parent
OUT_DIR.mkdir(parents=True, exist_ok=True)
G = 9.81


# =============================================================================
# 1. SYMBOLIC VERIFICATION OF ROBERTS' EQUATIONS (SYMPY)
# =============================================================================
def symbolic_audit():
    print("=" * 78)
    print("1. SYMBOLIC VERIFICATION (SYMPY)")
    print("=" * 78)
    th, th0, g, R, mu, v0 = sp.symbols("theta theta_0 g R mu_E v_0", positive=True, real=True)
    denom = 4 * mu**2 + 1

    # --- Concave chute Eq. (10) -> Eq. (11)-(12) ---
    # u = v^2: du/dth + 2*mu*u = 2*g*R*(cos(th) - mu*sin(th))
    u_p_conc = (2 * g * R / denom) * ((1 - 2 * mu**2) * sp.sin(th) + 3 * mu * sp.cos(th))
    K_conc = (v0**2 - u_p_conc.subs(th, th0)) * sp.exp(2 * mu * th0)
    u_conc = u_p_conc + K_conc * sp.exp(-2 * mu * th)
    res_conc = sp.simplify(sp.diff(u_conc, th) + 2 * mu * u_conc - 2 * g * R * (sp.cos(th) - mu * sp.sin(th)))
    ic_conc = sp.simplify(u_conc.subs(th, th0) - v0**2)
    print(f"[Concave Eq. 10 -> 11-12] ODE residual = {res_conc}, IC residual = {ic_conc}")

    # --- Inverted hood Eq. (15) -> Eq. (16)-(18) vs printed Eq. (19) ---
    # -dv/dth + mu*v = (g*R/v)*(cos(th) + mu*sin(th))
    # => du/dth - 2*mu*u = -2*g*R*(cos(th) + mu*sin(th))
    u_p_hood = (2 * g * R / denom) * ((2 * mu**2 - 1) * sp.sin(th) + 3 * mu * sp.cos(th))
    K_hood = (v0**2 - u_p_hood.subs(th, th0)) * sp.exp(-2 * mu * th0)
    u_hood = u_p_hood + K_hood * sp.exp(2 * mu * th)
    res_hood = sp.simplify(sp.diff(u_hood, th) - 2 * mu * u_hood + 2 * g * R * (sp.cos(th) + mu * sp.sin(th)))
    ic_hood = sp.simplify(u_hood.subs(th, th0) - v0**2)
    print(f"[Inverted Hood Eq. 15 -> 16-18] ODE residual = {res_hood}, IC residual = {ic_hood}")

    u_hood_pi2_exact = sp.simplify(u_hood.subs(th0, sp.pi / 2))
    u_hood_eq19_printed = u_p_hood + sp.exp(-mu * (sp.pi - 2 * th)) * (v0**2 - 2 * R * g * (2 * mu**2 + 1) / denom)
    diff_eq19 = sp.simplify(u_hood_eq19_printed - u_hood_pi2_exact)
    ic_eq19 = sp.simplify(u_hood_eq19_printed.subs(th, sp.pi / 2) - v0**2)
    print(f"[Eq. 19 Erratum] u_printed - u_exact = {diff_eq19}")
    print(f"[Eq. 19 Erratum] IC error at theta=pi/2: {ic_eq19}")

    # --- Convex chute: Roberts printed Eq. (21) -> Eq. (23)-(25) vs printed Eq. (26) ---
    # Printed Eq. (21): +dv/dth - mu*v = (g*R/v)*(cos(th) - mu*sin(th))
    # => du/dth - 2*mu*u = 2*g*R*(cos(th) - mu*sin(th))
    u_p_conv_rob = (2 * g * R / denom) * ((1 + 2 * mu**2) * sp.sin(th) - mu * sp.cos(th))
    K_conv_rob = (v0**2 - u_p_conv_rob.subs(th, th0)) * sp.exp(-2 * mu * th0)
    u_conv_rob = u_p_conv_rob + K_conv_rob * sp.exp(2 * mu * th)
    res_conv_rob = sp.simplify(sp.diff(u_conv_rob, th) - 2 * mu * u_conv_rob - 2 * g * R * (sp.cos(th) - mu * sp.sin(th)))
    print(f"[Convex Printed Eq. 21 -> 23-25] ODE residual = {res_conv_rob}")

    u_conv_pi2_rob = sp.simplify(u_conv_rob.subs(th0, sp.pi / 2))
    u_conv_eq26_printed = u_p_conv_rob + sp.exp(mu * (2 * th - sp.pi)) * (v0**2 - 2 * R * g / denom)
    diff_eq26 = sp.simplify(u_conv_eq26_printed - u_conv_pi2_rob)
    ic_eq26 = sp.simplify(u_conv_eq26_printed.subs(th, sp.pi / 2) - v0**2)
    print(f"[Eq. 26 Erratum vs Eq. 25] u_printed - u_Eq25 = {diff_eq26}")
    print(f"[Eq. 26 Erratum vs Eq. 25] IC error at theta=pi/2: {ic_eq26}")

    # Frictionless energy check on Roberts' printed Eq. (21)/(23)/(25):
    u_conv_rob_mu0 = sp.simplify(u_conv_pi2_rob.subs(mu, 0))
    print(f"[CRITICAL NEW FINDING - Eq. 21 Sign Error] Frictionless (mu=0) limit of Roberts Eq. (23)+(25): v^2 = {u_conv_rob_mu0}")
    print("  --> UNPHYSICAL! Dropping from theta=pi/2 (z=0) to theta (z=R*(1-sin(theta))) MUST INCREASE v^2 by +2*g*R*(1-sin(theta))!")

    # Physically exact downward convex ODE (ds = -R*dtheta):
    # -dv/dth - mu*v = (g*R/v)*(cos(th) - mu*sin(th))
    # => du/dth + 2*mu*u = -2*g*R*(cos(th) - mu*sin(th))
    u_p_conv_true = -(2 * g * R / denom) * ((1 - 2 * mu**2) * sp.sin(th) + 3 * mu * sp.cos(th))
    K_conv_true = (v0**2 - u_p_conv_true.subs(th, th0)) * sp.exp(2 * mu * th0)
    u_conv_true = u_p_conv_true + K_conv_true * sp.exp(-2 * mu * th)
    res_conv_true = sp.simplify(sp.diff(u_conv_true, th) + 2 * mu * u_conv_true + 2 * g * R * (sp.cos(th) - mu * sp.sin(th)))
    u_conv_true_mu0 = sp.simplify(u_conv_true.subs({th0: sp.pi / 2, mu: 0}))
    print(f"[Physically Exact Downward Convex ODE] Residual = {res_conv_true}")
    print(f"[Physically Exact Downward Convex ODE] Frictionless (mu=0, theta0=pi/2) limit: v^2 = {u_conv_true_mu0}  [EXACT ENERGY CONSERVATION!]")

    # --- Trajectory radius of curvature Eq. (46) -> Eq. (47) ---
    x, vb, theta_d = sp.symbols("x v_b theta", real=True)
    y = x * sp.tan(theta_d) + sp.Rational(1, 2) * g * x**2 / (vb**2 * sp.cos(theta_d)**2)
    yp = sp.diff(y, x)
    ypp = sp.diff(y, x, 2)
    Rc_exact = sp.simplify((1 + yp**2)**sp.Rational(3, 2) / ypp)
    print(f"[Eq. 47 Exact Curvature] y'(x) = {yp}, y''(x) = {ypp}")
    print(f"[Eq. 47 Exact Curvature] R_c = {Rc_exact}")
    return True


# =============================================================================
# 2. CLOSED-FORM & NUMERICAL BASELINE IMPLEMENTATIONS
# =============================================================================
def concave_closed_form(theta, v0, theta0, R, mu_E, g=G):
    d = 4 * mu_E**2 + 1
    up = lambda t: (2 * g * R / d) * ((1 - 2 * mu_E**2) * np.sin(t) + 3 * mu_E * np.cos(t))
    K = (v0**2 - up(theta0)) * np.exp(2 * mu_E * theta0)
    u = up(theta) + K * np.exp(-2 * mu_E * theta)
    return np.sqrt(np.maximum(u, 0.0)), u


def concave_ode_solve(theta_eval, v0, theta0, R, mu_E, g=G, C1=0.0, mu_wall=None):
    """Integrates Eq. (10). If C1 > 0, uses variable mu_E(v) = mu_wall*(1 + C1/v)."""
    def rhs(t, y):
        v = max(y[0], 1e-9)
        m = mu_E if C1 == 0.0 else mu_wall * (1.0 + C1 / v)
        return [(g * R / v) * (np.cos(t) - m * np.sin(t)) - m * v]

    def stall_ev(t, y):
        return y[0] - 1e-4
    stall_ev.terminal = True
    stall_ev.direction = -1

    sol = solve_ivp(rhs, (theta0, theta_eval[-1]), [v0], t_eval=theta_eval,
                    method="DOP853", rtol=1e-12, atol=1e-14, events=stall_ev)
    return sol


def hood_closed_form(theta, v0, theta0, R, mu_E, g=G, printed_eq19=False):
    d = 4 * mu_E**2 + 1
    up = lambda t: (2 * g * R / d) * ((2 * mu_E**2 - 1) * np.sin(t) + 3 * mu_E * np.cos(t))
    if printed_eq19:
        # Printed Eq. (19) for theta0 = pi/2 with sign typo (2*mu_E^2 + 1)
        u = up(theta) + np.exp(-mu_E * (np.pi - 2 * theta)) * (v0**2 - 2 * R * g * (2 * mu_E**2 + 1) / d)
    else:
        K = (v0**2 - up(theta0)) * np.exp(-2 * mu_E * theta0)
        u = up(theta) + K * np.exp(2 * mu_E * theta)
    v = np.where(u >= 0.0, np.sqrt(np.maximum(u, 0.0)), np.nan)
    return v, u


def hood_ode_solve(theta_eval, v0, theta0, R, mu_E, g=G):
    """Integrates Eq. (15) downward (theta decreasing from theta0)."""
    def rhs(t, y):
        v = max(y[0], 1e-9)
        return [mu_E * v - (g * R / v) * (np.cos(t) + mu_E * np.sin(t))]
    sol = solve_ivp(rhs, (theta0, theta_eval[-1]), [v0], t_eval=theta_eval,
                    method="DOP853", rtol=1e-12, atol=1e-14)
    return sol


def convex_closed_form_roberts(theta, v0, theta0, R, mu_E, g=G, printed_eq26=False):
    """Roberts' printed Eq. (21) -> Eq. (23)-(25), or printed Eq. (26) with omitted (1+2*mu_E^2)."""
    d = 4 * mu_E**2 + 1
    up = lambda t: (2 * g * R / d) * ((1 + 2 * mu_E**2) * np.sin(t) - mu_E * np.cos(t))
    if printed_eq26:
        u = up(theta) + np.exp(mu_E * (2 * theta - np.pi)) * (v0**2 - 2 * R * g / d)
    else:
        K = (v0**2 - up(theta0)) * np.exp(-2 * mu_E * theta0)
        u = up(theta) + K * np.exp(2 * mu_E * theta)
    v = np.where(u >= 0.0, np.sqrt(np.maximum(u, 0.0)), np.nan)
    return v, u


def convex_closed_form_true(theta, v0, theta0, R, mu_E, g=G):
    """Physically exact downward convex chute (ds = -R*dtheta): -dv/dth - mu_E*v = (gR/v)*(cos - mu_E*sin)."""
    d = 4 * mu_E**2 + 1
    up = lambda t: -(2 * g * R / d) * ((1 - 2 * mu_E**2) * np.sin(t) + 3 * mu_E * np.cos(t))
    K = (v0**2 - up(theta0)) * np.exp(2 * mu_E * theta0)
    u = up(theta) + K * np.exp(-2 * mu_E * theta)
    v = np.where(u >= 0.0, np.sqrt(np.maximum(u, 0.0)), np.nan)
    return v, u


def convex_ode_solve_true(theta_eval, v0, theta0, R, mu_E, g=G):
    def rhs(t, y):
        v = max(y[0], 1e-9)
        return [-mu_E * v - (g * R / v) * (np.cos(t) - mu_E * np.sin(t))]
    sol = solve_ivp(rhs, (theta0, theta_eval[-1]), [v0], t_eval=theta_eval,
                    method="DOP853", rtol=1e-12, atol=1e-14)
    return sol


def convex_ode_solve_roberts_printed(theta_eval, v0, theta0, R, mu_E, g=G):
    def rhs(t, y):
        v = max(y[0], 1e-9)
        return [mu_E * v + (g * R / v) * (np.cos(t) - mu_E * np.sin(t))]
    def zero_ev(t, y):
        return y[0] - 1e-4
    zero_ev.terminal = True
    zero_ev.direction = -1
    sol = solve_ivp(rhs, (theta0, theta_eval[-1]), [v0], t_eval=theta_eval,
                    method="DOP853", rtol=1e-12, atol=1e-14, events=zero_ev)
    return sol


# =============================================================================
# 3. RUN NUMERICAL BASELINE VERIFICATION & QUANTIFY ALL ERRATA
# =============================================================================
def run_verification():
    symbolic_audit()
    records = []

    print("\n" + "=" * 78)
    print("2. BASELINE ODE vs CLOSED-FORM NUMERICAL VERIFICATION (ZERO ADHESION)")
    print("=" * 78)

    # (A) Concave chute: Roberts Fig. 16 benchmark (v_i = 4 m/s, R = 2 m, mu_E = 0.5, theta in [0, 70 deg])
    th_conc = np.linspace(0.0, np.deg2rad(70.0), 400)
    v_conc_cf, _ = concave_closed_form(th_conc, v0=4.0, theta0=0.0, R=2.0, mu_E=0.5)
    sol_conc = concave_ode_solve(th_conc, v0=4.0, theta0=0.0, R=2.0, mu_E=0.5)
    err_conc = np.max(np.abs(v_conc_cf - sol_conc.y[0]))
    print(f"Concave Eq. (10) vs Eq. (14) max |v_ODE - v_CF| = {err_conc:.3e} m/s  (v(55 deg) = {v_conc_cf[np.argmin(np.abs(th_conc-np.deg2rad(55)))]:.4f} m/s)")

    # Variable mu_E(v) check on concave chute (mu = 0.45, Kv = 0.5, H0/B = 0.222 => initial mu_E = 0.50)
    mu_w = 0.45
    Kv, H0_B = 0.5, (0.5 / 0.45 - 1.0) / 0.5
    C1 = Kv * 4.0 * H0_B
    sol_conc_var = concave_ode_solve(th_conc, v0=4.0, theta0=0.0, R=2.0, mu_E=0.5, C1=C1, mu_wall=mu_w)
    diff_var_muE = np.max(np.abs(sol_conc_var.y[0] - v_conc_cf))
    print(f"Concave constant-mu_E vs continuity mu_E(v) max |Delta v| = {diff_var_muE:.4f} m/s ({100*diff_var_muE/v_conc_cf[-1]:.2f}% at exit)")

    # Fig. 16 audit: check N_WR vs 0.5 * N_WR at R=1,2,3,4 m, v_i=4 m/s, mu_E=0.5, theta=30 deg
    th30 = np.deg2rad(30.0)
    v_R1, _ = concave_closed_form(th30, 4.0, 0.0, 1.0, 0.5)
    NWR_R1 = v_R1**2 / (1.0 * G) + np.sin(th30)
    print(f"Fig. 16 audit (R=1m, V_I=4m/s, mu_E=0.5, theta=30 deg): v={v_R1:.3f} m/s, raw N_WR={NWR_R1:.3f}, 0.5*N_WR={0.5*NWR_R1:.3f} (Fig. 16b plots ~{0.5*NWR_R1:.2f})")

    # (B) Inverted hood: R = 2.0 m, mu_E = 0.5, theta0 = pi/2 -> 20 deg, v0 = 5.5 m/s (and 6.5 m/s)
    th_hood = np.linspace(np.pi / 2, np.deg2rad(20.0), 400)
    v_hood_exact_65, u_hood_exact_65 = hood_closed_form(th_hood, 6.5, np.pi / 2, 2.0, 0.5, printed_eq19=False)
    v_hood_prnt_65, u_hood_prnt_65 = hood_closed_form(th_hood, 6.5, np.pi / 2, 2.0, 0.5, printed_eq19=True)
    sol_hood_65 = hood_ode_solve(th_hood, 6.5, np.pi / 2, 2.0, 0.5)
    err_hood_ode = np.max(np.abs(v_hood_exact_65 - sol_hood_65.y[0]))
    print(f"Inverted Hood Eq. (15) vs Eq. (18) max |v_ODE - v_CF| = {err_hood_ode:.3e} m/s")

    # Quantify Eq. (19) erratum for v0 = 5.5 m/s (above Eq. 20 min contact speed sqrt(Rg)=4.43 m/s!) and v0 = 6.5 m/s
    v_hood_exact_55, u_hood_exact_55 = hood_closed_form(th_hood, 5.5, np.pi / 2, 2.0, 0.5, printed_eq19=False)
    v_hood_prnt_55, u_hood_prnt_55 = hood_closed_form(th_hood, 5.5, np.pi / 2, 2.0, 0.5, printed_eq19=True)
    v_min_contact = np.sqrt(2.0 * G * np.sin(th_hood))

    v_eq19_ic_err_65 = v_hood_prnt_65[0] - 6.5
    rel_eq19_65_start = 100.0 * v_eq19_ic_err_65 / 6.5
    rel_eq19_65_end = 100.0 * (v_hood_prnt_65[-1] - v_hood_exact_65[-1]) / v_hood_exact_65[-1]
    v_crit_imag_eq19 = np.sqrt(4.0 * 2.0 * G / (4 * 0.5**2 + 1))  # sqrt(4Rg/(4mu^2+1))
    print(f"\n[ERRATUM Eq. 19] R=2m, mu_E=0.5:")
    print(f"  Min physical contact speed at theta=90 deg (Eq. 20): sqrt(Rg) = {np.sqrt(2*G):.3f} m/s")
    print(f"  Eq. (19) imaginary-velocity threshold at theta=90 deg: v_0 < sqrt(4Rg/(4mu_E^2+1)) = {v_crit_imag_eq19:.3f} m/s!")
    print(f"  At v0=5.5 m/s (valid contact!): Eq. (19) radicand at 90 deg = {u_hood_prnt_55[0]:.2f} m^2/s^2 -> IMAGINARY (NaN) for theta > {np.rad2deg(th_hood[np.nanargmax(~np.isnan(v_hood_prnt_55))]):.1f} deg!")
    print(f"  At v0=6.5 m/s: v_printed(90 deg) = {v_hood_prnt_65[0]:.3f} vs exact 6.500 m/s ({rel_eq19_65_start:+.1f}% IC error!); at 20 deg: {v_hood_prnt_65[-1]:.3f} vs {v_hood_exact_65[-1]:.3f} m/s ({rel_eq19_65_end:+.1f}%)")

    records.append({
        "equation": "Eq. (19) [p. 10]",
        "subsystem": "Inverted Curved Hood (theta0=pi/2)",
        "printed_error": "Sign typo (2*mu_E^2 + 1) instead of (2*mu_E^2 - 1) inside K bracket",
        "benchmark_case": "R=2 m, mu_E=0.5, v0=6.5 m/s (and v0=5.5 m/s)",
        "exact_value": f"v(90 deg)=6.500 m/s; v(20 deg)={v_hood_exact_65[-1]:.3f} m/s",
        "printed_value": f"v(90 deg)={v_hood_prnt_65[0]:.3f} m/s; v(20 deg)={v_hood_prnt_65[-1]:.3f} m/s; NaN (imag) at v0=5.5 m/s",
        "relative_error": f"{rel_eq19_65_start:+.1f}% at entry ({rel_eq19_65_end:+.1f}% at 20 deg); catastrophic NaN for 4.43<=v0<6.26 m/s"
    })

    # (C) Convex chute: R = 2.0 m, mu_E = 0.5, theta0 = pi/2 -> 15 deg, v0 = 2.0 m/s (and 3.0 m/s)
    th_conv = np.linspace(np.pi / 2, np.deg2rad(15.0), 400)
    v_conv_true, _ = convex_closed_form_true(th_conv, 2.0, np.pi / 2, 2.0, 0.5)
    sol_conv_true = convex_ode_solve_true(th_conv, 2.0, np.pi / 2, 2.0, 0.5)
    err_conv_ode = np.max(np.abs(v_conv_true - sol_conv_true.y[0]))

    v_conv_rob25, u_conv_rob25 = convex_closed_form_roberts(th_conv, 2.0, np.pi / 2, 2.0, 0.5, printed_eq26=False)
    v_conv_rob26, u_conv_rob26 = convex_closed_form_roberts(th_conv, 2.0, np.pi / 2, 2.0, 0.5, printed_eq26=True)
    sol_conv_rob = convex_ode_solve_roberts_printed(th_conv, 2.0, np.pi / 2, 2.0, 0.5)
    err_conv_rob_ode = np.nanmax(np.abs(v_conv_rob25[:len(sol_conv_rob.t)] - sol_conv_rob.y[0]))

    # Find exact lift-off angle (Eq. 22: v^2/(Rg) = sin(theta)) for physically exact convex flow
    v_liftoff_lim = np.sqrt(2.0 * G * np.sin(th_conv))
    idx_lo = np.where(v_conv_true >= v_liftoff_lim)[0]
    th_lo_true = np.rad2deg(th_conv[idx_lo[0]]) if len(idx_lo) > 0 else np.nan
    v_lo_true = v_conv_true[idx_lo[0]] if len(idx_lo) > 0 else np.nan

    # Evaluate at theta = 45 deg (before lift-off)
    i45 = np.argmin(np.abs(th_conv - np.deg2rad(45.0)))
    err_eq26_ic = 100.0 * (v_conv_rob26[0] - 2.0) / 2.0
    err_eq26_vs_25_45 = 100.0 * (v_conv_rob26[i45] - v_conv_rob25[i45]) / v_conv_rob25[i45]
    err_eq21_vs_true_45 = 100.0 * (v_conv_rob25[i45] - v_conv_true[i45]) / v_conv_true[i45]

    print(f"\nConvex True Downward ODE vs Closed-Form max |v_ODE - v_CF| = {err_conv_ode:.3e} m/s")
    print(f"Convex Roberts Printed Eq. (21) vs Eq. (25) max |v_ODE - v_CF| = {err_conv_rob_ode:.3e} m/s")
    print(f"[ERRATUM Eq. 26 vs Eq. 25] R=2m, mu_E=0.5, v0=2.0 m/s:")
    print(f"  At theta=90 deg (IC!): Eq. (26) gives v={v_conv_rob26[0]:.3f} vs 2.000 m/s ({err_eq26_ic:+.1f}% IC violation!)")
    print(f"  At theta=45 deg: Eq. (26)={v_conv_rob26[i45]:.3f} vs Eq. (25)={v_conv_rob25[i45]:.3f} m/s ({err_eq26_vs_25_45:+.1f}%)")
    print(f"[NEWLY DISCOVERED ERRATUM Eq. 21 SIGN ERROR] R=2m, mu_E=0.5, v0=2.0 m/s:")
    print(f"  True downward convex flow: starts decelerating at 90 deg, accelerates downhill, lifts off at theta={th_lo_true:.1f} deg (v={v_lo_true:.3f} m/s)")
    print(f"  At theta=45 deg: True={v_conv_true[i45]:.3f} m/s vs Roberts Eq. (21)/(25)={v_conv_rob25[i45]:.3f} m/s ({err_eq21_vs_true_45:+.1f}% — WRONG DIRECTION!)")
    print(f"  In fact, Roberts Eq. (25) hits v=0 (stalls going downhill!) near theta={np.rad2deg(th_conv[np.nanargmin(np.where(u_conv_rob25>0, u_conv_rob25, np.inf))]):.1f} deg and NEVER predicts downhill acceleration!")

    records.append({
        "equation": "Eq. (26) [p. 12]",
        "subsystem": "Convex Curved Chute (algebraic typo vs Eq. 25)",
        "printed_error": "Drops factor (1 + 2*mu_E^2) inside K bracket relative to Eq. (25)",
        "benchmark_case": "R=2 m, mu_E=0.5, v0=2.0 m/s, theta0=90 deg -> 45 deg",
        "exact_value": f"Eq. (25): v(90 deg)=2.000 m/s; v(45 deg)={v_conv_rob25[i45]:.3f} m/s",
        "printed_value": f"Eq. (26): v(90 deg)={v_conv_rob26[0]:.3f} m/s; v(45 deg)={v_conv_rob26[i45]:.3f} m/s",
        "relative_error": f"{err_eq26_ic:+.1f}% at IC (90 deg); {err_eq26_vs_25_45:+.1f}% at 45 deg"
    })
    records.append({
        "equation": "Eq. (21)/(23)-(25) [pp. 11-12, NEW]",
        "subsystem": "Convex Curved Chute (governing ODE sign error)",
        "printed_error": "Prints +dv/dtheta instead of -dv/dtheta despite ds=-R*dtheta (inverts gravity & friction!)",
        "benchmark_case": "R=2 m, mu_E=0.5, v0=2.0 m/s (plus mu_E=0 energy test)",
        "exact_value": f"True: v(45 deg)={v_conv_true[i45]:.3f} m/s; lift-off at {th_lo_true:.1f} deg ({v_lo_true:.3f} m/s); mu=0: v^2=v0^2+2gR(1-sin(th))",
        "printed_value": f"Eq. (21)/(25): v(45 deg)={v_conv_rob25[i45]:.3f} m/s; stalls downhill; mu=0: v^2=v0^2-2gR(1-sin(th))",
        "relative_error": f"{err_eq21_vs_true_45:+.1f}% at 45 deg; qualitatively inverted physics (fails energy conservation)"
    })

    # (D) Belt Acceleration (Slip) Length Eq. (36) [p. 16]
    # Benchmark 1: Roberts Section 10 Bauxite Example (p. 21-22): v_b=5.0, v_e=5.57, theta_e=55 deg, mu_b=0.415
    vb_baux, ve_baux, th_baux, mub_baux = 5.0, 5.57, np.deg2rad(55.0), 0.415
    vex_baux = ve_baux * np.sin(th_baux)
    vey_baux = ve_baux * np.cos(th_baux)
    La_exact_baux = (vb_baux**2 - vex_baux**2) / (2 * G * mub_baux)
    La_prnt_baux = (vb_baux**2 - vey_baux**2) / (2 * G * mub_baux)
    rel_La_baux = 100.0 * (La_prnt_baux - La_exact_baux) / La_exact_baux

    # Sweep exit angle theta_e in [15, 65] deg for ve/vb = 0.85, vb = 5 m/s, mu_b = 0.5
    th_sweep = np.deg2rad(np.linspace(15.0, 65.0, 200))
    vb_s, ve_s, mub_s = 5.0, 4.25, 0.5
    La_exact_s = (vb_s**2 - (ve_s * np.sin(th_sweep))**2) / (2 * G * mub_s)
    La_prnt_s = (vb_s**2 - (ve_s * np.cos(th_sweep))**2) / (2 * G * mub_s)
    print(f"\n[ERRATUM Eq. 36] Bauxite Sec. 10 case (vb=5, ve=5.57, theta_e=55 deg, mu_b=0.415):")
    print(f"  v_ex = {vex_baux:.3f} m/s, v_ey = {vey_baux:.3f} m/s")
    print(f"  L_a (exact, v_ex) = {La_exact_baux:.3f} m vs L_a (printed, v_ey) = {La_prnt_baux:.3f} m ({rel_La_baux:+.1f}% error!)")
    print(f"  (Plus m_b typo for mu_b; exact only at theta_e = 45 deg where v_ex = v_ey)")

    records.append({
        "equation": "Eq. (36) [p. 16]",
        "subsystem": "Belt Feed Acceleration Length L_a",
        "printed_error": "Prints v_ey (vertical) instead of v_ex (in-line horizontal) and m_b instead of mu_b",
        "benchmark_case": "Roberts Sec. 10 Bauxite (vb=5, ve=5.57 m/s, theta_e=55 deg, mu_b=0.415)",
        "exact_value": f"L_a = {La_exact_baux:.3f} m",
        "printed_value": f"L_a = {La_prnt_baux:.3f} m (using v_ey)",
        "relative_error": f"{rel_La_baux:+.1f}% ({La_prnt_baux/La_exact_baux:.2f}x overprediction); exact only at theta_e=45 deg"
    })

    # (E) Gravimetric Wear Thickness Loss Eq. (37) [p. 16]
    # Benchmark: Roberts Fig. 20 PVC belt wear: 1.3 um/hr -> over 80 h = 104 um = 0.104 mm
    # For PVC rho = 1350 kg/m^3, sample area A = 0.01 m^2 (100 cm^2), 104 um thickness loss corresponds to M = 1.404 g
    rho_pvc, A_sample, M_g = 1350.0, 0.01, 1.404
    t_exact_mm = M_g / (A_sample * rho_pvc)  # mm
    t_exact_um = (M_g * 1e3) / (A_sample * rho_pvc)  # um
    t_printed_literal_mm = (M_g * 1e3) / (A_sample * rho_pvc)  # printed as mm!
    print(f"\n[ERRATUM Eq. 37] Gravimetric Thickness Loss (M={M_g} g, A={A_sample} m^2, rho={rho_pvc} kg/m^3):")
    print(f"  Exact thickness loss = {t_exact_mm:.4f} mm = {t_exact_um:.1f} um (matches Fig. 20 y-axis in um)")
    print(f"  Printed Eq. (37) literal result = {t_printed_literal_mm:.1f} mm -> 1000x (+99,900%) error!")

    records.append({
        "equation": "Eq. (37) [p. 16]",
        "subsystem": "Wear Rig Gravimetric Thickness Loss",
        "printed_error": "Prints (M*10^3)/(A*rho) in mm with M in g, A in m^2, rho in kg/m^3 (actually yields um!)",
        "benchmark_case": "Fig. 20 PVC sample (M=1.404 g, A=0.01 m^2, rho=1350 kg/m^3, 80 h)",
        "exact_value": f"{t_exact_mm:.4f} mm ({t_exact_um:.1f} um)",
        "printed_value": f"{t_printed_literal_mm:.1f} mm (if read literally)",
        "relative_error": "+99,900% (1000x thickness overprediction / 1000x liner life underprediction)"
    })

    # (F) Trajectory Radius of Curvature Eq. (47) [p. 20]
    # Exact: R_c = [1 + (tan(theta) + g*x/(vb^2*cos^2(theta)))^2]^1.5 / (g/(vb^2*cos^2(theta)))
    # Printed: omits tan(theta)
    def Rc_funcs(x, vb, theta_deg):
        th = np.deg2rad(theta_deg)
        c2 = np.cos(th)**2
        ypp = G / (vb**2 * c2)
        yp_exact = np.tan(th) + ypp * x
        yp_prnt = ypp * x
        return (1.0 + yp_exact**2)**1.5 / ypp, (1.0 + yp_prnt**2)**1.5 / ypp

    x_eval = np.linspace(0.0, 2.5, 250)
    vb_traj = 4.0
    Rc_ex_up15, Rc_pr_up15 = Rc_funcs(x_eval, vb_traj, -15.0)  # 15 deg upward belt (theta = -15 deg)
    Rc_ex_dn15, Rc_pr_dn15 = Rc_funcs(x_eval, vb_traj, +15.0)  # 15 deg downward discharge
    Rc_ex_0, Rc_pr_0 = Rc_funcs(x_eval, vb_traj, 0.0)          # horizontal (Fig. 25)
    # Check at x = 0.5 m (typical impact plate proximity) and x = 1.0 m
    i_x05 = np.argmin(np.abs(x_eval - 0.5))
    i_x10 = np.argmin(np.abs(x_eval - 1.0))
    err_rc_up15_x05 = 100.0 * (Rc_pr_up15[i_x05] - Rc_ex_up15[i_x05]) / Rc_ex_up15[i_x05]
    err_rc_dn15_x05 = 100.0 * (Rc_pr_dn15[i_x05] - Rc_ex_dn15[i_x05]) / Rc_ex_dn15[i_x05]
    err_rc_up15_x10 = 100.0 * (Rc_pr_up15[i_x10] - Rc_ex_up15[i_x10]) / Rc_ex_up15[i_x10]
    err_rc_dn15_x10 = 100.0 * (Rc_pr_dn15[i_x10] - Rc_ex_dn15[i_x10]) / Rc_ex_dn15[i_x10]

    print(f"\n[ERRATUM Eq. 47] Trajectory Radius of Curvature (vb=4 m/s):")
    print(f"  Horizontal (theta=0 deg, Fig. 25): max error = {np.max(np.abs(Rc_pr_0 - Rc_ex_0)):.2e} m (exact at theta=0)")
    print(f"  Upward belt alpha=15 deg (theta=-15 deg): at x=0.5 m: exact={Rc_ex_up15[i_x05]:.3f} m vs printed={Rc_pr_up15[i_x05]:.3f} m ({err_rc_up15_x05:+.1f}%); at x=1.0 m: {Rc_ex_up15[i_x10]:.3f} vs {Rc_pr_up15[i_x10]:.3f} m ({err_rc_up15_x10:+.1f}%)")
    print(f"  Downward discharge theta=+15 deg:         at x=0.5 m: exact={Rc_ex_dn15[i_x05]:.3f} m vs printed={Rc_pr_dn15[i_x05]:.3f} m ({err_rc_dn15_x05:+.1f}%); at x=1.0 m: {Rc_ex_dn15[i_x10]:.3f} vs {Rc_pr_dn15[i_x10]:.3f} m ({err_rc_dn15_x10:+.1f}%)")

    records.append({
        "equation": "Eq. (47)-(48) [p. 20]",
        "subsystem": "Discharge Trajectory Curvature R_c",
        "printed_error": "Omits tan(theta) inside y'(x); Eq. (48) prose swaps R_c and chute radius R",
        "benchmark_case": "vb=4 m/s, x=1.0 m, upward belt alpha=15 deg (theta=-15 deg) & downward theta=+15 deg",
        "exact_value": f"theta=-15 deg: {Rc_ex_up15[i_x10]:.3f} m; theta=+15 deg: {Rc_ex_dn15[i_x10]:.3f} m",
        "printed_value": f"Both give {Rc_pr_up15[i_x10]:.3f} m (exact only at theta=0)",
        "relative_error": f"{err_rc_up15_x10:+.1f}% (upward 15 deg, overpredicts R_c -> unsafe Eq. 48!); {err_rc_dn15_x10:+.1f}% (downward 15 deg)"
    })

    # Save summary table
    df_err = pd.DataFrame(records)
    df_err.to_csv(OUT_DIR / "step1_errata_summary.csv", index=False)
    print(f"\nSaved errata summary table to {OUT_DIR / 'step1_errata_summary.csv'}")

    # =========================================================================
    # 4. GENERATE MULTI-PANEL VERIFICATION FIGURE
    # =========================================================================
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.grid": True,
        "grid.alpha": 0.3,
        "lines.linewidth": 2.0,
    })

    fig, axes = plt.subplots(2, 2, figsize=(13.5, 9.5), dpi=180)
    fig.suptitle("Step 1: Roberts (Beltcon 11) Baseline Verification & Quantitative Errata Audit",
                 fontsize=13, fontweight="bold", y=0.98)

    # Panel (a): Concave Baseline + Inverted Hood Eq. (19) Erratum
    ax = axes[0, 0]
    th_deg_h = np.rad2deg(th_hood)
    ax.plot(th_deg_h, v_hood_exact_65, color="#1f77b4", label="Exact Eq. (15)/(18), $v_0=6.5$ m/s")
    ax.plot(th_deg_h[::25], sol_hood_65.y[0][::25], "o", color="#1f77b4", ms=4, label="SciPy DOP853 ODE ($<10^{-11}$ err)")
    ax.plot(th_deg_h, v_hood_prnt_65, "--", color="#d62728", label="Printed Eq. (19) typo, $v_0=6.5$ m/s")
    ax.plot(th_deg_h, v_hood_exact_55, color="#2ca02c", label="Exact Eq. (15)/(18), $v_0=5.5$ m/s")
    th_nan_deg = np.rad2deg(th_hood[np.nanargmax(~np.isnan(v_hood_prnt_55))])
    ax.plot(th_deg_h, v_hood_prnt_55, ":", color="#ff7f0e", lw=2.5,
            label=f"Printed Eq. (19), $v_0=5.5$ m/s (NaN $>{th_nan_deg:.1f}^\\circ$!)")
    ax.plot(th_deg_h, v_min_contact, "-.", color="k", lw=1.4, label=r"Contact limit $\sqrt{Rg\sin\theta}$ (Eq. 20)")
    ax.fill_between(th_deg_h, 0, v_min_contact, color="gray", alpha=0.12)
    ax.invert_xaxis()
    ax.set_xlabel(r"Hood Angle $\theta$ from Vertical [deg] (flow $\rightarrow$)")
    ax.set_ylabel("Stream Velocity $v$ [m/s]")
    ax.set_title("(a) Inverted Hood: Eq. (19) Sign Typo & False NaN")
    ax.set_ylim(0, 9.5)
    ax.legend(fontsize=7.6, loc="upper left")

    # Panel (b): Convex Chute — Eq. (26) typo AND newly discovered Eq. (21) sign error
    ax = axes[0, 1]
    th_deg_c = np.rad2deg(th_conv)
    ax.plot(th_deg_c, v_conv_true, color="#1f77b4", label="Physically Exact Convex ($-dv/d\\theta$)")
    ax.plot(th_deg_c[::25], sol_conv_true.y[0][::25], "o", color="#1f77b4", ms=4, label="Exact Convex DOP853 ODE")
    ax.plot(th_deg_c, v_conv_rob25, "--", color="#d62728", label="Roberts Eq. (21)/(25) ($+dv/d\\theta$ sign err!)")
    ax.plot(th_deg_c, v_conv_rob26, ":", color="#9467bd", lw=2.4, label="Roberts Printed Eq. (26) (also drops $1+2\\mu_E^2$)")
    ax.plot(th_deg_c, v_liftoff_lim, "-.", color="k", lw=1.4, label=r"Lift-off limit $\sqrt{Rg\sin\theta}$ (Eq. 22)")
    ax.scatter([th_lo_true], [v_lo_true], color="#1f77b4", edgecolor="k", s=65, zorder=6)
    ax.annotate(f"True lift-off\n({th_lo_true:.1f}°, {v_lo_true:.2f} m/s)",
                xy=(th_lo_true, v_lo_true), xytext=(th_lo_true + 14, v_lo_true + 0.8),
                arrowprops=dict(arrowstyle="->", color="#1f77b4"), fontsize=8, fontweight="bold")
    ax.invert_xaxis()
    ax.set_xlabel(r"Convex Angle $\theta$ from Vertical [deg] (flow $\rightarrow$)")
    ax.set_ylabel("Stream Velocity $v$ [m/s]")
    ax.set_title(r"(b) Convex Chute ($R=2$ m, $\mu_E=0.5$, $v_0=2$ m/s): Eq. (21) & (26) Errors")
    ax.set_ylim(0, 6.4)
    ax.legend(fontsize=7.5, loc="upper left", framealpha=0.92)

    # Panel (c): Belt Acceleration Length Eq. (36) Error vs Exit Angle
    ax = axes[1, 0]
    th_s_deg = np.rad2deg(th_sweep)
    ax.plot(th_s_deg, La_exact_s, color="#1f77b4", label=r"Exact $L_a = (v_b^2 - v_{ex}^2)/(2g\mu_b)$")
    ax.plot(th_s_deg, La_prnt_s, "--", color="#d62728", label=r"Printed Eq. (36) using $v_{ey}$")
    ax.axvline(45.0, color="gray", ls=":", lw=1.2)
    ax.scatter([55.0], [La_exact_baux], color="#2ca02c", edgecolor="k", s=60, zorder=5, label="Sec. 10 Bauxite (exact $v_{ex}$)")
    ax.scatter([55.0], [La_prnt_baux], color="#ff7f0e", edgecolor="k", s=60, zorder=5, label="Sec. 10 Bauxite (printed $v_{ey}$)")
    ax.annotate("", xy=(55.0, La_prnt_baux - 0.06), xytext=(55.0, La_exact_baux + 0.06),
                arrowprops=dict(arrowstyle="<->", color="#444", lw=1.3))
    ax.annotate(f"Sec. 10 Bauxite:\nExact {La_exact_baux:.2f} m vs Printed {La_prnt_baux:.2f} m\n({rel_La_baux:+.0f}%)",
                xy=(55.0, La_prnt_baux), xytext=(17.0, 1.98),
                arrowprops=dict(arrowstyle="->", color="#ff7f0e"), fontsize=7.8,
                bbox=dict(boxstyle="round,pad=0.3", fc="#fff8e7", ec="#ff7f0e", alpha=0.92))
    ax.set_xlabel(r"Chute Exit Angle $\theta_e$ from Vertical [deg]")
    ax.set_ylabel("Belt Acceleration Slip Length $L_a$ [m]")
    ax.set_title(r"(c) Eq. (36) Error ($v_b=5, v_e=4.25$ m/s, $\mu_b=0.5$) & Bauxite Case")
    ax.legend(fontsize=7.5, loc="lower left", framealpha=0.92)

    # Panel (d): Trajectory Curvature Radius Eq. (47) Relative Error
    ax = axes[1, 1]
    for td, col, lbl in [(-20, "#1f77b4", r"Upward belt $\alpha=20^\circ$ ($\theta=-20^\circ$)"),
                         (-15, "#2ca02c", r"Upward belt $\alpha=15^\circ$ ($\theta=-15^\circ$)"),
                         (0, "k", r"Horizontal ($\theta=0^\circ$, Fig. 25)"),
                         (15, "#ff7f0e", r"Downward $\theta=+15^\circ$"),
                         (25, "#d62728", r"Downward $\theta=+25^\circ$")]:
        re, rp = Rc_funcs(x_eval, vb_traj, td)
        rel_err = 100.0 * (rp - re) / re
        ax.plot(x_eval, rel_err, color=col, ls="--" if td == 0 else "-", label=lbl)
    ax.axhline(0, color="k", lw=0.8)
    ax.set_xlabel("Horizontal Trajectory Distance $x$ [m]")
    ax.set_ylabel(r"Printed Eq. (47) Relative Error $(R_{c,\mathrm{prnt}} - R_{c,\mathrm{ex}})/R_{c,\mathrm{ex}}$ [%]")
    ax.set_title(r"(d) Eq. (47) Missing $\tan\theta$ Curvature Error ($v_b=4$ m/s)")
    ax.set_ylim(-65, 110)
    ax.legend(fontsize=7.6, loc="upper right")

    plt.tight_layout(rect=[0, 0, 1, 0.95])
    fig_path = OUT_DIR / "fig1_baseline_and_errata.png"
    fig.savefig(fig_path, dpi=180)
    plt.close(fig)
    print(f"Saved figure to {fig_path}")


if __name__ == "__main__":
    run_verification()
