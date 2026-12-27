"""
Step 2: Adhesive-Chute Momentum ODEs, Continuity Check, Dimensionless Stability
        Maps, and Low-Stress Hydrophilic Steel vs. Hydrophobic UHMW-PE Analysis
================================================================================
Re-derives Roberts' straight, concave, convex, and inverted-hood chute momentum
ODEs with nonzero wall shear adhesion (tau_ad) and tensile adhesion (sigma_o)
consistently across bottom AND side walls:
    tau_w(sigma_w) = tau_ad + mu * sigma_w   (sigma_w >= -sigma_o)
with explicit mass continuity enforced:
    rho * B * h(s) * v(s) = Q_m = constant  =>  h(s) = Q_m / (rho * B * v(s)).

Compares exact variable-h (continuity-enforced) dynamics against the constant-h
closed-form approximation, derives the dimensionless Adhesion-to-Gravity Chute
Number (Ad = tau_ad / (rho * g * h)) and width-based continuity invariant
(Ad_B = tau_ad / (rho * g * B)), maps the exact 4-regime stability boundaries
(Clean Sliding, Scott's Special Case / Internal-Shear Accretion, Adhesive
Plugging, and Tensile Clinging / Ballistic Lift-Off), and runs low-stress
(sigma_w < 1 kPa) simulations comparing hydrophilic mild steel vs. hydrophobic
UHMW-PE parameterized from Schulze (2021, Fig. 8.5 & Fig. 8.15) and Roberts
(Beltcon 11, Fig. 3 & Sect. 2.4).
"""

from pathlib import Path
import numpy as np
import pandas as pd
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import curve_fit
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

OUT_DIR = Path(__file__).resolve().parent
OUT_DIR.mkdir(parents=True, exist_ok=True)
G = 9.81


# =============================================================================
# 1. SYMBOLIC VERIFICATION OF ADHESIVE-CHUTE DERIVATIONS (SYMPY)
# =============================================================================
def symbolic_verification():
    print("=" * 78)
    print("STEP 2.1: SYMBOLIC VERIFICATION OF ADHESIVE-CHUTE ODEs & INVARIANTS")
    print("=" * 78)
    th, th0, g, R, muE, Ad_eff, v0 = sp.symbols(
        "theta theta_0 g R mu_E Ad_eff v_0", positive=True, real=True
    )
    denom = 4 * muE**2 + 1

    # (a) Concave constant-h closed-form adhesive solution:
    # du/dth + 2*muE*u = 2*g*R*(cos(th) - muE*sin(th) - Ad_eff)
    up_c = (2 * g * R / denom) * ((1 - 2 * muE**2) * sp.sin(th) + 3 * muE * sp.cos(th)) - (g * R / muE) * Ad_eff
    K_c = (v0**2 - up_c.subs(th, th0)) * sp.exp(2 * muE * th0)
    u_c = up_c + K_c * sp.exp(-2 * muE * th)
    res_c = sp.simplify(sp.diff(u_c, th) + 2 * muE * u_c - 2 * g * R * (sp.cos(th) - muE * sp.sin(th) - Ad_eff))
    lim_c = sp.simplify(sp.limit(u_c, muE, 0))
    print(f"[Concave const-h adhesive] ODE residual = {res_c}")
    print(f"[Concave const-h adhesive] mu_E -> 0 limit: v^2 = {lim_c}")

    # (b) Convex constant-h closed-form adhesive solution (physically exact -dv/dth):
    # du/dth + 2*muE*u = -2*g*R*(cos(th) - muE*sin(th) - Ad_eff)
    up_x = -(2 * g * R / denom) * ((1 - 2 * muE**2) * sp.sin(th) + 3 * muE * sp.cos(th)) + (g * R / muE) * Ad_eff
    K_x = (v0**2 - up_x.subs(th, th0)) * sp.exp(2 * muE * th0)
    u_x = up_x + K_x * sp.exp(-2 * muE * th)
    res_x = sp.simplify(sp.diff(u_x, th) + 2 * muE * u_x + 2 * g * R * (sp.cos(th) - muE * sp.sin(th) - Ad_eff))
    lim_x = sp.simplify(sp.limit(u_x, muE, 0))
    print(f"[Convex  const-h adhesive] ODE residual = {res_x}")
    print(f"[Convex  const-h adhesive] mu_E -> 0 limit: v^2 = {lim_x}")

    # (c) Inverted hood constant-h closed-form adhesive solution:
    # -dv/dth + muE*v = (g*R/v)*(cos(th) + muE*sin(th) - Ad_eff)
    # => du/dth - 2*muE*u = -2*g*R*(cos(th) + muE*sin(th) - Ad_eff)
    up_h = (2 * g * R / denom) * ((2 * muE**2 - 1) * sp.sin(th) + 3 * muE * sp.cos(th)) - (g * R / muE) * Ad_eff
    K_h = (v0**2 - up_h.subs(th, th0)) * sp.exp(-2 * muE * th0)
    u_h = up_h + K_h * sp.exp(2 * muE * th)
    res_h = sp.simplify(sp.diff(u_h, th) - 2 * muE * u_h + 2 * g * R * (sp.cos(th) + muE * sp.sin(th) - Ad_eff))
    lim_h = sp.simplify(sp.limit(u_h, muE, 0))
    print(f"[Hood    const-h adhesive] ODE residual = {res_h}")
    print(f"[Hood    const-h adhesive] mu_E -> 0 limit: v^2 = {lim_h}")

    # (d) Straight-chute continuity-enforced saddle-node discriminant (Q_m invariance!)
    rho, B, Qm, Kv, mu, tau_ad, alpha = sp.symbols(
        "rho B Q_m K_v mu tau_ad alpha", positive=True, real=True
    )
    A0 = g * (sp.sin(alpha) - mu * sp.cos(alpha)) - 2 * tau_ad / (rho * B)
    beta_ad = tau_ad * B / Qm
    B1 = mu * Kv * Qm * g * sp.cos(alpha) / (rho * B**2)
    prod = sp.simplify(4 * beta_ad * B1)
    print(f"[Straight variable-h saddle-node] 4*beta_ad*B1 = {prod}  (Q_m cancels identically!)")

    # Verify positive optimal thickness h* minimizing dimensionless drag f(h)
    h = sp.Symbol("h", positive=True)
    f_drag = mu * (1 + Kv * h / B) * sp.cos(alpha) + tau_ad / (rho * g * h) + 2 * tau_ad / (rho * g * B)
    h_sols = sp.solve(sp.diff(f_drag, h), h)
    h_opt = [s for s in h_sols if not str(s).startswith("-")][0]
    f_min = sp.simplify(f_drag.subs(h, h_opt))
    print(f"[Optimal stream thickness] h* = {h_opt}")
    print(f"[Minimum total drag / g]   f(h*) = {f_min}")

    # Verify exact implicit analytical solution s(v) for straight variable-h chute (v1 < v < v2)
    v, v1, v2, bs = sp.symbols("v v_1 v_2 beta_ad", positive=True)
    pf = sp.apart(v**2 / (-bs * (v - v1) * (v - v2)), v)
    expr_s_exact = -v / bs + (v1**2 / (bs * (v2 - v1))) * sp.log(v - v1) - (v2**2 / (bs * (v2 - v1))) * sp.log(v2 - v)
    res_exact = sp.simplify(sp.diff(expr_s_exact, v) - v**2 / (-bs * (v - v1) * (v - v2)))
    print(f"[Straight variable-h implicit s(v)] Partial fractions = {pf}")
    print(f"[Straight variable-h implicit s(v)] Derivative check residual = {res_exact}")


# =============================================================================
# 2. ADHESIVE-CHUTE SOLVERS (VARIABLE-h CONTINUITY vs. CONSTANT-h)
# =============================================================================
def straight_exact_s_of_v(v, v0, alpha_rad, rho, B, Qm, mu, Kv, tau_ad, g=G):
    """Exact implicit analytical s(v) for straight continuity-enforced adhesive chute (real roots)."""
    A0 = g * (np.sin(alpha_rad) - mu * np.cos(alpha_rad)) - 2.0 * tau_ad / (rho * B)
    b = tau_ad * B / Qm
    B1 = mu * Kv * Qm * g * np.cos(alpha_rad) / (rho * B**2)
    disc = A0**2 - 4.0 * b * B1
    if disc <= 0 or b <= 0:
        return None
    sq = np.sqrt(disc)
    v1 = (A0 - sq) / (2.0 * b)  # unstable stall root
    v2 = (A0 + sq) / (2.0 * b)  # stable terminal velocity
    # Partial fractions of v^2 / (-b*(v-v1)*(v-v2)):
    # = -1/b + [v1^2/(b*(v2-v1))]/(v-v1) - [v2^2/(b*(v2-v1))]/(v-v2)
    def antideriv(x):
        return (-x / b
                + (v1**2 / (b * (v2 - v1))) * np.log(np.abs(x - v1))
                - (v2**2 / (b * (v2 - v1))) * np.log(np.abs(x - v2)))
    return antideriv(v) - antideriv(v0)


def solve_straight_chute(s_max, v0, alpha_deg, rho, B, Qm, mu, Kv, tau_ad,
                         constant_h=False, h0_fixed=None, mu_i=None, c_bulk=0.0,
                         cap_scott=False, g=G):
    """
    Integrates straight inclined chute along s in [0, s_max].
    If constant_h=True, holds h = h0_fixed (or Qm/(rho*B*v0)) constant.
    If cap_scott=True, caps local wall shear by internal bulk yield locus tau_int = c + mu_i*sigma_w.
    """
    alpha = np.deg2rad(alpha_deg)
    h0 = (Qm / (rho * B * v0)) if h0_fixed is None else h0_fixed
    an = g * np.cos(alpha)

    def wall_drag_per_mass(v):
        h = h0 if constant_h else Qm / (rho * B * v)
        sig_b = rho * h * an
        # Bottom shear stress
        tau_b = tau_ad + mu * sig_b
        if cap_scott and mu_i is not None:
            tau_b = min(tau_b, c_bulk + mu_i * sig_b)
        # Side wall integral over z in [0, h]
        if cap_scott and mu_i is not None and tau_ad > c_bulk and mu_i > mu:
            sig_crit = (tau_ad - c_bulk) / (mu_i - mu)
            sig_s_max = Kv * sig_b
            if sig_s_max <= sig_crit:
                # Entire side wall in Scott internal shear
                F_side = 2.0 * (c_bulk * h + 0.5 * mu_i * sig_s_max * h)
            else:
                z_c = h * (sig_crit / sig_s_max)
                F_side = 2.0 * (
                    c_bulk * z_c + 0.5 * mu_i * sig_crit * z_c
                    + tau_ad * (h - z_c) + 0.5 * mu * (sig_crit + sig_s_max) * (h - z_c)
                )
        else:
            F_side = 2.0 * tau_ad * h + mu * Kv * sig_b * h
        F_tot_per_len = tau_b * B + F_side
        return F_tot_per_len / (rho * B * h)

    def rhs(s, y):
        v = max(y[0], 1e-6)
        a_s = g * np.sin(alpha) - wall_drag_per_mass(v)
        return [a_s / v]

    def stall_ev(s, y):
        return y[0] - 1e-3
    stall_ev.terminal = True
    stall_ev.direction = -1

    s_eval = np.linspace(0.0, s_max, 400)
    sol = solve_ivp(rhs, (0.0, s_max), [v0], t_eval=s_eval, method="DOP853",
                    rtol=1e-11, atol=1e-13, events=stall_ev)
    h_arr = np.full_like(sol.t, h0) if constant_h else Qm / (rho * B * sol.y[0])
    sig_b_arr = rho * h_arr * an
    return {
        "s": sol.t, "v": sol.y[0], "h": h_arr, "sigma_wb": sig_b_arr,
        "stalled": len(sol.t_events[0]) > 0,
        "s_stall": sol.t_events[0][0] if len(sol.t_events[0]) > 0 else np.nan,
    }


def concave_adhesive_const_h_cf(theta, v0, theta0, R, mu_E, Ad_eff, g=G):
    """Exact closed-form constant-h adhesive concave chute solution."""
    if mu_E < 1e-10:
        u = v0**2 + 2 * g * R * (np.sin(theta) - np.sin(theta0) - Ad_eff * (theta - theta0))
    else:
        d = 4 * mu_E**2 + 1
        up = lambda t: (2 * g * R / d) * ((1 - 2 * mu_E**2) * np.sin(t) + 3 * mu_E * np.cos(t)) - (g * R / mu_E) * Ad_eff
        K = (v0**2 - up(theta0)) * np.exp(2 * mu_E * theta0)
        u = up(theta) + K * np.exp(-2 * mu_E * theta)
    return np.where(u >= 0, np.sqrt(np.maximum(u, 0.0)), np.nan)


def convex_adhesive_const_h_cf(theta, v0, theta0, R, mu_E, Ad_eff, g=G):
    """Exact closed-form constant-h adhesive convex chute solution (compressive zone, -dv/dth)."""
    if mu_E < 1e-10:
        u = v0**2 + 2 * g * R * (np.sin(theta0) - np.sin(theta) - Ad_eff * (theta0 - theta))
    else:
        d = 4 * mu_E**2 + 1
        up = lambda t: -(2 * g * R / d) * ((1 - 2 * mu_E**2) * np.sin(t) + 3 * mu_E * np.cos(t)) + (g * R / mu_E) * Ad_eff
        K = (v0**2 - up(theta0)) * np.exp(2 * mu_E * theta0)
        u = up(theta) + K * np.exp(-2 * mu_E * theta)
    return np.where(u >= 0, np.sqrt(np.maximum(u, 0.0)), np.nan)


def solve_curved_chute(geometry, theta0_deg, theta1_deg, R, v0, rho, B, Qm,
                       mu, Kv, tau_ad, sigma_o, constant_h=False, h0_fixed=None,
                       g=G):
    """
    Unified exact variable-h vs constant-h solver for:
      - geometry='concave': theta increases (theta0 -> theta1), ds = +R*dtheta, a_n = g*sin(th) + v^2/R
      - geometry='convex':  theta decreases (theta0 -> theta1), ds = -R*dtheta, a_n = g*sin(th) - v^2/R
      - geometry='hood':    theta decreases (theta0 -> theta1), ds = -R*dtheta, a_n = v^2/R - g*sin(th)
    Handles tensile-clinging contact (-sigma_o <= sigma_wb < 0) consistently and detects
    exact stall (v -> 0), zero-pressure transition (sigma_wb = 0), and tensile lift-off (sigma_wb = -sigma_o).
    """
    th0, th1 = np.deg2rad(theta0_deg), np.deg2rad(theta1_deg)
    h0 = (Qm / (rho * B * v0)) if h0_fixed is None else h0_fixed
    sign_ds = +1.0 if geometry == "concave" else -1.0

    def normal_accel(th, v):
        if geometry == "concave":
            return g * np.sin(th) + v**2 / R
        elif geometry == "convex":
            return g * np.sin(th) - v**2 / R
        elif geometry == "hood":
            return v**2 / R - g * np.sin(th)
        raise ValueError(geometry)

    def rhs(th, y):
        v = max(y[0], 1e-6)
        h = h0 if constant_h else Qm / (rho * B * v)
        an = normal_accel(th, v)
        sig_b = rho * h * an
        # Bottom shear stress across compressive & tensile-clinging zone
        if sig_b >= 0.0:
            tau_b = tau_ad + mu * sig_b
            F_side = 2.0 * tau_ad * h + mu * Kv * sig_b * h
        else:
            # Tensile contact (-sigma_o <= sig_b < 0): smooth linear ramp to 0 at pull-off
            if sigma_o > 0.0:
                tau_b = max(0.0, tau_ad * (1.0 + sig_b / sigma_o))
            else:
                tau_b = 0.0
            # Side walls: zero compressive lateral pressure; retain side-wall adhesion while in channel
            F_side = 2.0 * tau_ad * h
        a_drag = (tau_b * B + F_side) / (rho * B * h)
        a_tang = g * np.cos(th) - a_drag
        # dv/ds = a_tang / v; ds = sign_ds * R * dth => dv/dth = sign_ds * R * a_tang / v
        return [sign_ds * R * a_tang / v]

    def ev_stall(th, y):
        return y[0] - 1e-3
    ev_stall.terminal = True
    ev_stall.direction = -1

    def ev_liftoff(th, y):
        v = max(y[0], 1e-6)
        h = h0 if constant_h else Qm / (rho * B * v)
        sig_b = rho * h * normal_accel(th, v)
        return sig_b + sigma_o
    ev_liftoff.terminal = True
    ev_liftoff.direction = -1

    def ev_zero_sig(th, y):
        v = max(y[0], 1e-6)
        h = h0 if constant_h else Qm / (rho * B * v)
        return rho * h * normal_accel(th, v)
    ev_zero_sig.terminal = False
    ev_zero_sig.direction = -1

    events = [ev_stall] if geometry == "concave" else [ev_stall, ev_liftoff, ev_zero_sig]
    th_eval = np.linspace(th0, th1, 500)
    sol = solve_ivp(rhs, (th0, th1), [v0], t_eval=th_eval, method="DOP853",
                    rtol=1e-11, atol=1e-13, events=events)
    v_arr = sol.y[0]
    h_arr = np.full_like(v_arr, h0) if constant_h else Qm / (rho * B * v_arr)
    an_arr = np.array([normal_accel(t, v) for t, v in zip(sol.t, v_arr)])
    sig_b_arr = rho * h_arr * an_arr
    res = {
        "theta_deg": np.rad2deg(sol.t),
        "v": v_arr,
        "h": h_arr,
        "sigma_wb": sig_b_arr,
        "stalled": len(sol.t_events[0]) > 0,
        "theta_stall_deg": np.rad2deg(sol.t_events[0][0]) if len(sol.t_events[0]) > 0 else np.nan,
        "lifted_off": (len(sol.t_events) > 1 and len(sol.t_events[1]) > 0),
        "theta_liftoff_deg": np.rad2deg(sol.t_events[1][0]) if (len(sol.t_events) > 1 and len(sol.t_events[1]) > 0) else np.nan,
        "v_liftoff": sol.y_events[1][0][0] if (len(sol.t_events) > 1 and len(sol.t_events[1]) > 0) else np.nan,
        "theta_zero_sig_deg": np.rad2deg(sol.t_events[2][0]) if (len(sol.t_events) > 2 and len(sol.t_events[2]) > 0) else np.nan,
    }
    return res


# =============================================================================
# 3. CALIBRATE SCHULZE (2021) & ROBERTS (2001) LOW-STRESS PARAMETERS
# =============================================================================
def calibrate_material_parameters():
    print("\n" + "=" * 78)
    print("STEP 2.2: CALIBRATION FROM ROBERTS (FIG. 3) & SCHULZE (2021, FIG. 8.5)")
    print("=" * 78)

    # (a) Fit Roberts Fig. 3 (dull & polished mild steel, cohesive coal, delta = 55 deg)
    # Digitized points directly from Roberts Beltcon 11 Fig. 3 (CSV roberts_beltcon11_005/006)
    sig_dull = np.array([0.25, 0.40, 0.80, 2.0, 4.0, 6.0, 10.0])  # kPa
    phi_dull = np.array([40.0, 35.0, 30.0, 29.0, 28.5, 28.0, 28.0])  # deg
    tau_dull = sig_dull * np.tan(np.deg2rad(phi_dull))

    sig_pol = np.array([0.20, 0.40, 0.60, 0.90, 2.0, 4.0, 6.0, 10.0])  # kPa
    phi_pol = np.array([45.0, 32.0, 30.0, 27.0, 25.0, 23.5, 22.0, 20.5])  # deg
    tau_pol = sig_pol * np.tan(np.deg2rad(phi_pol))

    # Linear fit tau_w = tau_ad + mu*sigma_w in low-stress regime (sigma_w <= 2 kPa)
    w_dull = sig_dull <= 2.0
    p_dull, _ = curve_fit(lambda s, tad, m: tad + m * s, sig_dull[w_dull], tau_dull[w_dull])
    w_pol = sig_pol <= 2.0
    p_pol, _ = curve_fit(lambda s, tad, m: tad + m * s, sig_pol[w_pol], tau_pol[w_pol])
    sig_crit_dull = p_dull[0] / (np.tan(np.deg2rad(55.0)) - p_dull[1])
    sig_crit_pol = p_pol[0] / (np.tan(np.deg2rad(55.0)) - p_pol[1])
    print(f"Roberts Fig. 3 (sigma<=2 kPa linear WYL fit):")
    print(f"  Dull mild steel:     tau_ad = {p_dull[0]*1e3:.1f} Pa, mu = {p_dull[1]:.3f} (phi_0={np.rad2deg(np.arctan(p_dull[1])):.1f} deg), Scott sigma_crit(EYL) = {sig_crit_dull*1e3:.0f} Pa")
    print(f"  Polished mild steel: tau_ad = {p_pol[0]*1e3:.1f} Pa, mu = {p_pol[1]:.3f} (phi_0={np.rad2deg(np.arctan(p_pol[1])):.1f} deg), Scott sigma_crit(EYL) = {sig_crit_pol*1e3:.0f} Pa")

    # (b) Schulze (2021) Fig. 8.5 (FGD gypsum at sigma_w = 5 kPa, moisture 0.2% -> 10%)
    # Hydrophilic mild steel (mill scale): dry baseline mu_0 = tan(28.5 deg) = 0.5430
    # Capillary liquid-bridge shift (Schulze Fig. 7.18d): tau_w(5 kPa) = tau_ad + mu_0 * 5 kPa
    # => tau_ad(psi_m) = (tan(phi_x(psi_m)) - mu_0) * 5.0 kPa; sigma_o = tau_ad / mu_0
    # Hydrophobic UHMW-PE: no wetting liquid bridges (tau_ad = 0, sigma_o = 0); mu(psi_m) = tan(phi_x)
    mu_steel_dry = np.tan(np.deg2rad(28.5))
    schulze_table = [
        # moisture_pct, phi_steel_deg, phi_uhmw_deg
        (0.2, 28.5, 28.0),
        (1.0, 30.8, 22.0),  # UHMW-PE interpolated cleanly between 0.2% (28 deg) & 2% (18.2 deg)
        (2.0, 31.3, 18.2),
        (5.0, 35.0, 16.5),
        (10.0, 35.0, 15.5),
    ]
    rows = []
    print("\nSchulze (2021) Fig. 8.5 + Fig. 7.18 Capillary-Bridge Parameterization (sigma_w,ref = 5 kPa):")
    for m_pct, ph_s, ph_u in schulze_table:
        tau_ad_s = max(0.0, (np.tan(np.deg2rad(ph_s)) - mu_steel_dry) * 5000.0)  # Pa
        sig_o_s = tau_ad_s / mu_steel_dry  # Pa
        mu_u = np.tan(np.deg2rad(ph_u))
        rows.append({
            "moisture_pct": m_pct,
            "steel_phi_5kPa_deg": ph_s,
            "steel_mu_true": mu_steel_dry,
            "steel_tau_ad_Pa": tau_ad_s,
            "steel_sigma_o_Pa": sig_o_s,
            "uhmw_phi_5kPa_deg": ph_u,
            "uhmw_mu_true": mu_u,
            "uhmw_tau_ad_Pa": 0.0,
            "uhmw_sigma_o_Pa": 0.0,
        })
        print(f"  psi_m={m_pct:4.1f}% | Steel: mu={mu_steel_dry:.3f}, tau_ad={tau_ad_s:5.1f} Pa, sigma_o={sig_o_s:6.1f} Pa | UHMW-PE: mu={mu_u:.3f} ({ph_u:4.1f} deg), tau_ad=0 Pa")
    return pd.DataFrame(rows), (p_dull, p_pol)


# =============================================================================
# 4. RUN ALL STEP 2 ANALYSES AND GENERATE FIGURES & TABLES
# =============================================================================
def run_step2():
    symbolic_verification()
    df_cal, (p_dull, p_pol) = calibrate_material_parameters()

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.3,
        "axes.titlesize": 10.3,
        "axes.titleweight": "bold",
        "axes.grid": True,
        "grid.alpha": 0.28,
        "lines.linewidth": 2.0,
    })

    # =========================================================================
    # FIGURE 2: CRITICAL PHYSICAL CHECK — EXACT VARIABLE-h vs CONSTANT-h
    # =========================================================================
    print("\n" + "=" * 78)
    print("STEP 2.3: VARIABLE-h (CONTINUITY) vs CONSTANT-h COMPARISON")
    print("=" * 78)
    rho, B, Kv, mu = 1000.0, 0.50, 0.50, 0.50
    cont_rows = []

    # Case A: Straight chute (alpha=48 deg, L=8 m, Qm=60 kg/s, tau_ad=200 Pa)
    # Gives clearly separated v_stall (~0.18 m/s) and v_inf (~1.90 m/s)
    alpha_st = 48.0
    Qm_st, tau_st = 60.0, 200.0
    al_r = np.deg2rad(alpha_st)
    A0 = G * (np.sin(al_r) - mu * np.cos(al_r)) - 2.0 * tau_st / (rho * B)
    b_ad = tau_st * B / Qm_st
    B1 = mu * Kv * Qm_st * G * np.cos(al_r) / (rho * B**2)
    v_stall_st = (A0 - np.sqrt(A0**2 - 4 * b_ad * B1)) / (2 * b_ad)
    v_term_st = (A0 + np.sqrt(A0**2 - 4 * b_ad * B1)) / (2 * b_ad)
    print(f"Straight chute (alpha={alpha_st:.0f} deg, Qm=60 kg/s, tau_ad=200 Pa):")
    print(f"  Exact unstable stall speed v_stall = {v_stall_st:.4f} m/s")
    print(f"  Exact stable terminal speed v_inf  = {v_term_st:.4f} m/s (h_inf = {Qm_st/(rho*B*v_term_st)*1e3:.1f} mm)")

    st_slow_var = solve_straight_chute(8.0, 0.80, alpha_st, rho, B, Qm_st, mu, Kv, tau_st, constant_h=False)
    st_slow_cst = solve_straight_chute(8.0, 0.80, alpha_st, rho, B, Qm_st, mu, Kv, tau_st, constant_h=True)
    st_fast_var = solve_straight_chute(8.0, 3.50, alpha_st, rho, B, Qm_st, mu, Kv, tau_st, constant_h=False)
    st_fast_cst = solve_straight_chute(8.0, 3.50, alpha_st, rho, B, Qm_st, mu, Kv, tau_st, constant_h=True)
    v0_sub = 0.85 * v_stall_st
    st_sub_var = solve_straight_chute(8.0, v0_sub, alpha_st, rho, B, Qm_st, mu, Kv, tau_st, constant_h=False)

    # Verify analytical implicit s(v) against SciPy DOP853 on slow entry
    s_an_check = straight_exact_s_of_v(st_slow_var["v"], 0.80, al_r, rho, B, Qm_st, mu, Kv, tau_st)
    err_s_an = np.max(np.abs(s_an_check - st_slow_var["s"]))
    print(f"  Implicit analytical s(v) vs DOP853 max |Delta s| = {err_s_an:.3e} m")
    print(f"  Slow entry (v0=0.80 m/s) at s=8m: exact var-h v={st_slow_var['v'][-1]:.3f} m/s (h={st_slow_var['h'][-1]*1e3:.1f} mm) vs const-h v={st_slow_cst['v'][-1]:.3f} m/s ({100*(st_slow_cst['v'][-1]-st_slow_var['v'][-1])/st_slow_var['v'][-1]:+.1f}% runaway error!)")
    print(f"  Fast entry (v0=3.50 m/s):         exact var-h settles to v={st_fast_var['v'][-1]:.3f} m/s vs const-h FALSE STALL at s={st_fast_cst['s_stall']:.2f} m!")
    print(f"  Sub-threshold (v0={v0_sub:.2f} < v_stall): exact var-h PLUGS at s={st_sub_var['s_stall']:.3f} m!")

    cont_rows.append({
        "case": f"Straight (alpha={alpha_st:.0f} deg, v0=0.80 m/s, slow entry)",
        "tau_ad_Pa": tau_st, "sigma_o_Pa": tau_st / mu,
        "var_h_exit_v_ms": st_slow_var["v"][-1], "const_h_exit_v_ms": st_slow_cst["v"][-1],
        "rel_error_const_h_pct": 100 * (st_slow_cst["v"][-1] - st_slow_var["v"][-1]) / st_slow_var["v"][-1],
        "physical_discrepancy": f"Const-h misses finite terminal velocity v_inf={v_term_st:.2f} m/s and predicts unbounded runaway"
    })
    cont_rows.append({
        "case": f"Straight (alpha={alpha_st:.0f} deg, v0=3.50 m/s, fast entry)",
        "tau_ad_Pa": tau_st, "sigma_o_Pa": tau_st / mu,
        "var_h_exit_v_ms": st_fast_var["v"][-1], "const_h_exit_v_ms": 0.0,
        "rel_error_const_h_pct": -100.0,
        "physical_discrepancy": f"Const-h predicts FALSE PLUGGING at s={st_fast_cst['s_stall']:.2f} m; exact var-h thickens and settles to v_inf"
    })

    # Case B: Concave curved chute (R=2 m, theta 0 -> 60 deg, v0=2.5 m/s, h0=0.06 m => Qm=75 kg/s, tau_ad=250 Pa)
    R_c, v0_c, h0_c = 2.0, 2.5, 0.06
    Qm_c = rho * B * h0_c * v0_c
    tau_c = 250.0
    conc_zero = solve_curved_chute("concave", 0.0, 60.0, R_c, v0_c, rho, B, Qm_c, mu, Kv, 0.0, 0.0, constant_h=False)
    conc_var = solve_curved_chute("concave", 0.0, 60.0, R_c, v0_c, rho, B, Qm_c, mu, Kv, tau_c, tau_c / mu, constant_h=False)
    conc_cst = solve_curved_chute("concave", 0.0, 60.0, R_c, v0_c, rho, B, Qm_c, mu, Kv, tau_c, tau_c / mu, constant_h=True)
    # Cross-check constant-h ODE against closed-form formula!
    muE_c0 = mu * (1 + Kv * h0_c / B)
    Ad_eff_c0 = (tau_c / (rho * G * h0_c)) * (1 + 2 * h0_c / B)
    v_conc_cf_check = concave_adhesive_const_h_cf(np.deg2rad(conc_cst["theta_deg"]), v0_c, 0.0, R_c, muE_c0, Ad_eff_c0)
    print(f"\nConcave chute (R=2m, v0=2.5 m/s, h0=60 mm, tau_ad=250 Pa):")
    print(f"  Const-h ODE vs closed-form max |Delta v| = {np.max(np.abs(v_conc_cf_check - conc_cst['v'])):.3e} m/s")
    print(f"  At theta=60 deg: zero-ad v={conc_zero['v'][-1]:.3f}, var-h v={conc_var['v'][-1]:.3f} (h={conc_var['h'][-1]*1e3:.1f} mm), const-h v={conc_cst['v'][-1]:.3f} m/s ({100*(conc_cst['v'][-1]-conc_var['v'][-1])/conc_var['v'][-1]:+.1f}%)")
    cont_rows.append({
        "case": "Concave (R=2m, 0->60 deg, v0=2.5 m/s, tau_ad=250 Pa)",
        "tau_ad_Pa": tau_c, "sigma_o_Pa": tau_c / mu,
        "var_h_exit_v_ms": conc_var["v"][-1], "const_h_exit_v_ms": conc_cst["v"][-1],
        "rel_error_const_h_pct": 100 * (conc_cst["v"][-1] - conc_var["v"][-1]) / conc_var["v"][-1],
        "physical_discrepancy": "Thinning during early acceleration increases adhesive drag, while late deceleration thickens stream"
    })

    # Case C: Convex chute lift-off (R=2 m, theta 55 -> 5 deg, v0=2.4 m/s, h0=0.05 m => Qm=60 kg/s, tau_ad=120 Pa, sigma_o=240 Pa)
    R_x, v0_x, h0_x = 2.0, 2.4, 0.05
    Qm_x = rho * B * h0_x * v0_x
    tau_x, sig_o_x = 120.0, 240.0
    conv_zero = solve_curved_chute("convex", 55.0, 5.0, R_x, v0_x, rho, B, Qm_x, mu, Kv, 0.0, 0.0, constant_h=False)
    conv_var = solve_curved_chute("convex", 55.0, 5.0, R_x, v0_x, rho, B, Qm_x, mu, Kv, tau_x, sig_o_x, constant_h=False)
    conv_cst = solve_curved_chute("convex", 55.0, 5.0, R_x, v0_x, rho, B, Qm_x, mu, Kv, tau_x, sig_o_x, constant_h=True)
    print(f"\nConvex chute (R=2m, 55->5 deg, v0=2.4 m/s, h0=50 mm, tau_ad=120 Pa, sigma_o=240 Pa):")
    print(f"  Zero-adhesion lift-off: theta={conv_zero['theta_liftoff_deg']:.2f} deg, v={conv_zero['v_liftoff']:.3f} m/s")
    print(f"  Const-h adhesive:       zero-sigma at {conv_cst['theta_zero_sig_deg']:.2f} deg; lift-off at theta={conv_cst['theta_liftoff_deg']:.2f} deg, v={conv_cst['v_liftoff']:.3f} m/s")
    print(f"  Exact var-h adhesive:   zero-sigma at {conv_var['theta_zero_sig_deg']:.2f} deg; lift-off at theta={conv_var['theta_liftoff_deg']:.2f} deg, v={conv_var['v_liftoff']:.3f} m/s (h={conv_var['h'][-1]*1e3:.1f} mm)")
    # Verify exact continuity-coupled lift-off quadratic formula at theta_liftoff_deg!
    th_lo_r = np.deg2rad(conv_var["theta_liftoff_deg"])
    c_quad = sig_o_x * B * R_x / (2.0 * Qm_x)
    v_lo_quad_exact = c_quad + np.sqrt(c_quad**2 + R_x * G * np.sin(th_lo_r))
    print(f"  Exact continuity lift-off quadratic check: {v_lo_quad_exact:.6f} vs ODE {conv_var['v_liftoff']:.6f} m/s (err={abs(v_lo_quad_exact-conv_var['v_liftoff']):.2e})")

    cont_rows.append({
        "case": "Convex (R=2m, 55->5 deg, v0=2.4 m/s, sigma_o=240 Pa)",
        "tau_ad_Pa": tau_x, "sigma_o_Pa": sig_o_x,
        "var_h_exit_v_ms": conv_var["v_liftoff"], "const_h_exit_v_ms": conv_cst["v_liftoff"],
        "rel_error_const_h_pct": 100 * (conv_cst["v_liftoff"] - conv_var["v_liftoff"]) / conv_var["v_liftoff"],
        "physical_discrepancy": f"Stream thinning (50->{conv_var['h'][-1]*1e3:.1f} mm) delays lift-off from {conv_cst['theta_liftoff_deg']:.1f} deg (const-h) to {conv_var['theta_liftoff_deg']:.1f} deg (exact var-h) vs {conv_zero['theta_liftoff_deg']:.1f} deg (zero-ad)"
    })
    pd.DataFrame(cont_rows).to_csv(OUT_DIR / "step2_continuity_vs_const_h.csv", index=False)

    # Plot Figure 2 (3-panel Variable-h vs Constant-h across Straight, Concave, Convex)
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.9), dpi=180)
    fig.suptitle("Step 2: Critical Continuity Check — Exact Variable-$h$ ($\\rho B h v = Q_m$) vs. Constant-$h$ Approximation",
                 fontsize=12.2, fontweight="bold", y=0.99)

    ax = axes[0]
    ax.plot(st_slow_var["s"], st_slow_var["v"], color="#1f77b4", label="Exact var-$h$ ($v_0=0.80$ m/s)")
    ax.plot(st_slow_cst["s"], st_slow_cst["v"], "--", color="#1f77b4", alpha=0.75, label="Const-$h$ ($v_0=0.80$, runaway!)")
    ax.plot(st_fast_var["s"], st_fast_var["v"], color="#d62728", label="Exact var-$h$ ($v_0=3.50$ m/s)")
    ax.plot(st_fast_cst["s"], st_fast_cst["v"], "--", color="#d62728", alpha=0.75, label="Const-$h$ ($v_0=3.50$, false stall!)")
    ax.plot(st_sub_var["s"], st_sub_var["v"], color="#9467bd", lw=2.2, label=f"Exact var-$h$ ($v_0={v0_sub:.2f}<v_{{\\mathrm{{stall}}}}$, plugs at {st_sub_var['s_stall']:.2f} m)")
    ax.scatter([st_sub_var["s_stall"]], [0.02], color="#9467bd", marker="x", s=65, zorder=6)
    ax.axhline(v_term_st, color="#2ca02c", ls=":", lw=1.6, label=f"Terminal $v_\\infty={v_term_st:.2f}$ m/s")
    ax.axhline(v_stall_st, color="k", ls="-.", lw=1.3, label=f"Unstable $v_{{\\mathrm{{stall}}}}={v_stall_st:.2f}$ m/s")
    ax.set_xlabel("Chute Distance $s$ [m]")
    ax.set_ylabel("Stream Velocity $v$ [m/s]")
    ax.set_title(rf"(a) Straight Chute ($\alpha={alpha_st:.0f}^\circ, \tau_{{\mathrm{{ad}}}}=200$ Pa)")
    ax.set_ylim(0, 5.2)
    ax.legend(fontsize=7.0, loc="upper left", framealpha=0.92)

    ax = axes[1]
    ax.plot(conc_zero["theta_deg"], conc_zero["v"], "k:", lw=1.7, label="Roberts zero-adhesion ($\\tau_{\\mathrm{ad}}=0$)")
    ax.plot(conc_var["theta_deg"], conc_var["v"], color="#1f77b4", label="Exact var-$h$ ($\\tau_{\\mathrm{ad}}=250$ Pa)")
    ax.plot(conc_cst["theta_deg"], conc_cst["v"], "--", color="#ff7f0e", label="Const-$h$ closed-form ($h=60$ mm)")
    ax2 = ax.twinx()
    ax2.plot(conc_var["theta_deg"], conc_var["h"] * 1e3, color="#2ca02c", ls="-.", lw=1.5, alpha=0.8, label="Stream depth $h(\\theta)$ [mm]")
    ax2.set_ylabel("Stream Thickness $h$ [mm]", color="#2ca02c")
    ax2.tick_params(axis="y", labelcolor="#2ca02c")
    ax2.set_ylim(30, 130)
    ax2.grid(False)
    ax.set_xlabel(r"Concave Angle $\theta$ from Vertical [deg]")
    ax.set_ylabel("Stream Velocity $v$ [m/s]")
    ax.set_title(r"(b) Concave Chute ($R=2$ m, $\tau_{\mathrm{ad}}=250$ Pa)")
    ax.set_ylim(0.8, 4.6)
    lines1, labels1 = ax.get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    ax.legend(lines1 + lines2, labels1 + labels2, fontsize=7.2, loc="lower left", framealpha=0.92)

    ax = axes[2]
    th_grid = np.linspace(55.0, 5.0, 300)
    th_gr = np.deg2rad(th_grid)
    v_lo_0_line = np.sqrt(R_x * G * np.sin(th_gr))
    v_lo_cst_line = np.sqrt(R_x * G * (np.sin(th_gr) + sig_o_x / (rho * G * h0_x)))
    c_q = sig_o_x * B * R_x / (2.0 * Qm_x)
    v_lo_var_line = c_q + np.sqrt(c_q**2 + R_x * G * np.sin(th_gr))

    ax.plot(th_grid, v_lo_0_line, "k:", lw=1.4, label=r"Zero-ad lift-off $\sqrt{Rg\sin\theta}$")
    ax.plot(th_grid, v_lo_cst_line, "--", color="gray", lw=1.3, label="Const-$h$ lift-off limit")
    ax.plot(th_grid, v_lo_var_line, "-.", color="#d62728", lw=1.5, label="Exact continuity lift-off limit")
    ax.plot(conv_zero["theta_deg"], conv_zero["v"], color="#2ca02c", lw=1.9, label=f"Zero-ad (LO {conv_zero['theta_liftoff_deg']:.1f}°)")
    ax.plot(conv_cst["theta_deg"], conv_cst["v"], "--", color="#ff7f0e", lw=2.0, label=f"Const-$h$ ad (LO {conv_cst['theta_liftoff_deg']:.1f}°)")
    ax.plot(conv_var["theta_deg"], conv_var["v"], color="#1f77b4", lw=2.3, label=f"Exact var-$h$ ad (LO {conv_var['theta_liftoff_deg']:.1f}°)")
    for res_d, col in [(conv_zero, "#2ca02c"), (conv_cst, "#ff7f0e"), (conv_var, "#1f77b4")]:
        if res_d["lifted_off"]:
            ax.scatter([res_d["theta_liftoff_deg"]], [res_d["v_liftoff"]], color=col, edgecolor="k", s=55, zorder=6)
    ax.invert_xaxis()
    ax.set_xlabel(r"Convex Angle $\theta$ from Vertical [deg] (flow $\rightarrow$)")
    ax.set_ylabel("Stream Velocity $v$ [m/s]")
    ax.set_title(r"(c) Convex Chute: Thinning Delays Lift-Off ($\sigma_o=240$ Pa)")
    ax.set_ylim(2.0, 6.2)
    ax.legend(fontsize=6.9, loc="upper right", framealpha=0.92)

    plt.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(OUT_DIR / "fig2_continuity_vs_const_h.png", dpi=180)
    plt.close(fig)

    # =========================================================================
    # FIGURE 3: DIMENSIONLESS ADHESION-TO-GRAVITY CHUTE NUMBER & 4-REGIME MAPS
    # =========================================================================
    print("\n" + "=" * 78)
    print("STEP 2.4: DIMENSIONLESS STABILITY BOUNDARY MAPS")
    print("=" * 78)
    mu_map = np.tan(np.deg2rad(28.5))       # 0.5430 (hydrophilic mild steel)
    mu_i_map = np.tan(np.deg2rad(55.0))     # 1.4281 (Roberts Fig. 3 coal delta = 55 deg)
    c_ratio = 0.20                          # c / tau_ad = 0.20 (wet steel > low-stress internal cohesion)
    lam_map = 0.12                          # h / B = 0.12
    muE_map = mu_map * (1.0 + Kv * lam_map)
    muEi_map = mu_i_map * (1.0 + Kv * lam_map)

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 5.0), dpi=180)
    fig.suptitle("Step 2: Dimensionless Adhesion-to-Gravity Chute Number ($\\mathrm{Ad}=\\tau_{\\mathrm{ad}}/\\rho g h$) Stability Regime Maps",
                 fontsize=12.2, fontweight="bold", y=0.99)

    # --- Panel (a): Straight Chute (alpha, Ad) Regime Map ---
    ax = axes[0]
    al_deg_g = np.linspace(20.0, 90.0, 350)
    ad_g = np.linspace(0.0, 1.35, 350)
    AL, AD = np.meshgrid(np.deg2rad(al_deg_g), ad_g)
    # Effective wetted-perimeter adhesion & internal shear drag
    AD_eff = AD * (1.0 + 2.0 * lam_map)
    # Wall boundary slip condition: sin(al) - muE*cos(al) > AD_eff
    can_slip_wall = (np.sin(AL) - muE_map * np.cos(AL)) > AD_eff
    # Scott's Special Case condition (bottom wall): Ad >= Ad_Scott = (mu_i - mu)*cos(al)/(1 - c/tau_ad)
    ad_scott_grid = (mu_i_map - mu_map) * np.cos(AL) / (1.0 - c_ratio)
    in_scott = AD >= ad_scott_grid
    # Internal shear flow condition when in Scott's Special Case:
    # Driving gravity exceeds internal shear resistance c_eff + muEi*cos(al)
    can_shear_int = (np.sin(AL) - muEi_map * np.cos(AL)) > (c_ratio * AD_eff)

    # Regime classification:
    # 0 = Clean Boundary Sliding (wall slips cleanly AND below Scott threshold)
    # 1 = Scott's Special Case: Internal-Shear Accretion (flows internally over stuck wall layer)
    # 2 = Adhesive Plugging / Static Stall (cannot overcome lower of wall or internal envelope)
    regime_a = np.full(AL.shape, 2, dtype=int)
    regime_a[(~in_scott) & can_slip_wall] = 0
    regime_a[in_scott & can_shear_int] = 1

    cmap_a = matplotlib.colors.ListedColormap(["#d4efdf", "#fcf3cf", "#fadbd8"])
    ax.contourf(np.rad2deg(AL), AD, regime_a, levels=[-0.5, 0.5, 1.5, 2.5], cmap=cmap_a)

    # Plot exact analytical boundary curves
    al_r_line = np.deg2rad(al_deg_g)
    ad_wall_lim = np.maximum(0.0, (np.sin(al_r_line) - muE_map * np.cos(al_r_line)) / (1.0 + 2.0 * lam_map))
    ad_scott_line = (mu_i_map - mu_map) * np.cos(al_r_line) / (1.0 - c_ratio)
    ad_int_lim = np.maximum(0.0, (np.sin(al_r_line) - muEi_map * np.cos(al_r_line)) / (c_ratio * (1.0 + 2.0 * lam_map)))

    ax.plot(al_deg_g, ad_wall_lim, color="#196f3d", lw=2.2, label=r"Boundary slip: $\sin\alpha-\mu_E\cos\alpha=\mathrm{Ad}(1+2\Lambda)$")
    ax.plot(al_deg_g, ad_scott_line, color="#b7950b", ls="--", lw=2.2, label=r"Scott boundary: $\mathrm{Ad}_{\mathrm{Scott}}=\frac{\mu_i-\mu}{1-c/\tau_{\mathrm{ad}}}\cos\alpha$")
    ax.plot(al_deg_g, np.where(ad_int_lim >= ad_scott_line, ad_int_lim, np.nan), color="#922b21", ls="-.", lw=2.0, label="Internal-shear plugging limit")
    # Roberts Eq. (35) zero-adhesion self-cleaning angle
    al_rob35 = np.rad2deg(np.arctan(muE_map)) + 5.0
    ax.axvline(al_rob35, color="#1f77b4", ls=":", lw=2.0, label=f"Roberts Eq. (35): $\\alpha={al_rob35:.1f}^\\circ$ ($\\mathrm{{Ad}}=0$)")

    ax.text(68, 0.16, "I. Clean\nBoundary\nSliding", fontsize=8.8, fontweight="bold", color="#145a32", ha="center")
    ax.text(77, 0.72, "II. Scott's\nSpecial Case\n(Internal Shear\nAccretion)", fontsize=8.3, fontweight="bold", color="#7d6608", ha="center")
    ax.text(39, 0.56, "III. Adhesive\nPlugging /\nNo-Flow Stall", fontsize=8.8, fontweight="bold", color="#78281f", ha="center")
    ax.set_xlabel(r"Chute Slope from Horizontal $\alpha = 90^\circ - \theta$ [deg]")
    ax.set_ylabel(r"Adhesion-to-Gravity Number $\mathrm{Ad} = \tau_{\mathrm{ad}}/(\rho g h)$")
    ax.set_title(r"(a) Straight Chute ($\mu=0.543, \delta=55^\circ, \Lambda=0.12$)")
    ax.set_xlim(20, 90)
    ax.set_ylim(0, 1.35)
    ax.legend(fontsize=6.5, loc="upper left", framealpha=0.92)

    # --- Panel (b): Convex Chute 4-Regime Map (Fr_R vs Ad at theta = 45 deg) ---
    ax = axes[1]
    th_x = np.deg2rad(45.0)
    fr_g = np.linspace(0.0, 2.2, 350)
    ad_x = np.linspace(0.0, 0.85, 350)
    AD_X, FR_X = np.meshgrid(ad_x, fr_g)  # x-axis: Ad, y-axis: Fr_R

    # Dimensionless bottom normal stress: sig_wb / (rho*g*h) = sin(th) - Fr_R
    sig_norm = np.sin(th_x) - FR_X
    # Tensile adhesion number: Ad_sigma = sigma_o/(rho*g*h) = Ad / mu_map
    ad_sig = AD_X / mu_map

    # 4 Regimes:
    # 3 = Clean Ballistic Lift-Off: Fr_R > sin(th) + Ad_sigma
    # 2 = Adhesive Plugging / Deceleration (cos(th) <= muE*max(0, sig_norm) + AD_eff) when in compressive zone & not Scott
    # 1 = Scott's Special Case & Tensile-Clinging Zone (sig_norm <= Ad*(1-c_ratio)/(mu_i - mu) AND sig_norm >= -ad_sig)
    # 0 = Clean Boundary Sliding (accelerating/sustained)
    AD_eff_x = AD_X * (1.0 + 2.0 * lam_map)
    lifted = FR_X > (np.sin(th_x) + ad_sig)
    sig_crit_norm = AD_X * (1.0 - c_ratio) / (mu_i_map - mu_map)
    in_scott_x = (~lifted) & (sig_norm <= sig_crit_norm)
    in_tensile = (~lifted) & (sig_norm < 0.0)
    # Check acceleration sign in compressive non-Scott zone
    acc_pos = np.cos(th_x) > (muE_map * np.maximum(0.0, sig_norm) + AD_eff_x)

    # Map codes: 0=Clean Sliding, 1=Scott Accretion (compressive), 2=Tensile Clinging (sub-regime of Scott/adhesion), 3=Plugging/Decel, 4=Ballistic Lift-Off
    reg_b = np.zeros(AD_X.shape, dtype=int)
    reg_b[(~lifted) & (~in_scott_x) & (~acc_pos)] = 3
    reg_b[in_scott_x & (~in_tensile)] = 1
    reg_b[in_tensile] = 2
    reg_b[lifted] = 4

    cmap_b = matplotlib.colors.ListedColormap(["#d4efdf", "#fcf3cf", "#fdebd0", "#fadbd8", "#d6eaf8"])
    ax.contourf(AD_X, FR_X, reg_b, levels=[-0.5, 0.5, 1.5, 2.5, 3.5, 4.5], cmap=cmap_b)

    # Exact analytical boundary lines
    fr_lo_ad = np.sin(th_x) + ad_x / mu_map
    fr_lo_0 = np.full_like(ad_x, np.sin(th_x))
    fr_scott_b = np.sin(th_x) - ad_x * (1.0 - c_ratio) / (mu_i_map - mu_map)
    fr_decel_b = np.sin(th_x) - (np.cos(th_x) - ad_x * (1.0 + 2.0 * lam_map)) / muE_map

    ax.plot(ad_x, fr_lo_ad, color="#1b4f72", lw=2.3, label=r"Adhesive lift-off: $\mathrm{Fr}_R=\sin\theta+\mathrm{Ad}/\mu$")
    ax.plot(ad_x, fr_lo_0, "k:", lw=1.7, label=r"Roberts Eq. (22) ($\sigma_o=0$): $\mathrm{Fr}_R=\sin 45^\circ$")
    ax.plot(ad_x, np.maximum(0.0, fr_scott_b), color="#b7950b", ls="--", lw=2.1, label=r"Scott boundary: $\sigma_{w,b}=\sigma_{\mathrm{crit}}$")
    ax.plot(ad_x, np.clip(fr_decel_b, 0.0, np.sin(th_x)), color="#922b21", ls="-.", lw=2.0, label=r"Deceleration / stall ($\dot{v}=0$)")

    ax.text(0.14, 1.72, "IV. Clean Ballistic\nLift-Off", fontsize=8.8, fontweight="bold", color="#1b4f72", ha="center")
    ax.text(0.55, 1.15, "Tensile Clinging\n($-\\sigma_o < \\sigma_{w,b} < 0$)", fontsize=8.0, fontweight="bold", color="#a04000", ha="center")
    ax.text(0.67, 0.45, "II. Scott Accretion\n($0 \\leq \\sigma_{w,b} \\leq \\sigma_{\\mathrm{crit}}$)", fontsize=7.6, fontweight="bold", color="#7d6608", ha="center")
    ax.text(0.15, 0.25, "I. Clean\nSliding", fontsize=8.5, fontweight="bold", color="#145a32", ha="center")
    ax.text(0.54, 0.08, "III. Plugging", fontsize=8.0, fontweight="bold", color="#78281f", ha="center")

    ax.set_xlabel(r"Adhesion-to-Gravity Number $\mathrm{Ad} = \tau_{\mathrm{ad}}/(\rho g h)$")
    ax.set_ylabel(r"Curvature Froude Number $\mathrm{Fr}_R = v^2/(R g)$")
    ax.set_title(r"(b) Convex Chute 4-Regime Map ($\theta=45^\circ, \sigma_o=\tau_{\mathrm{ad}}/\mu$)")
    ax.set_xlim(0.0, 0.85)
    ax.set_ylim(0.0, 2.2)
    ax.legend(fontsize=6.6, loc="upper right", framealpha=0.92)

    # --- Panel (c): Continuity Saddle-Node Plugging Bifurcation (Ad_B vs Equilibrium Speed) ---
    ax = axes[2]
    Qm_bif = 60.0
    for al_b, col in [(65.0, "#1f77b4"), (55.0, "#2ca02c"), (45.0, "#ff7f0e")]:
        al_br = np.deg2rad(al_b)
        # Critical Ad_B where sin(al) - mu*cos(al) = 2*Ad_B + 2*sqrt(mu*Kv*Ad_B*cos(al))
        # Let x = sqrt(Ad_B): 2*x^2 + 2*sqrt(mu*Kv*cos)*x - (sin - mu*cos) = 0
        rhs_val = np.sin(al_br) - mu_map * np.cos(al_br)
        c_lin = 2.0 * np.sqrt(mu_map * Kv * np.cos(al_br))
        x_crit = (-c_lin + np.sqrt(c_lin**2 + 8.0 * rhs_val)) / 4.0
        AdB_crit = x_crit**2
        AdB_arr = np.linspace(1e-4, AdB_crit * 0.9999, 300)
        tau_arr = AdB_arr * rho * G * B
        A0_a = G * rhs_val - 2.0 * tau_arr / (rho * B)
        b_a = tau_arr * B / Qm_bif
        B1_a = mu_map * Kv * Qm_bif * G * np.cos(al_br) / (rho * B**2)
        disc_a = np.maximum(0.0, A0_a**2 - 4.0 * b_a * B1_a)
        v_inf_a = (A0_a + np.sqrt(disc_a)) / (2.0 * b_a)
        v_st_a = (A0_a - np.sqrt(disc_a)) / (2.0 * b_a)
        v_fold = A0_a[-1] / (2.0 * b_a[-1])
        ax.plot(AdB_arr, v_inf_a, color=col, lw=2.1, label=f"$\\alpha={al_b:.0f}^\\circ$: stable $v_\\infty$ (fold $\\mathrm{{Ad}}_B^*={AdB_crit:.3f}$)")
        ax.plot(AdB_arr, v_st_a, color=col, ls="--", lw=1.5, alpha=0.8)
        ax.scatter([AdB_crit], [v_fold], color=col, edgecolor="k", s=50, zorder=6)
        print(f"Saddle-node fold (mu={mu_map:.3f}, Kv={Kv}, alpha={al_b:.0f} deg): Ad_B* = {AdB_crit:.4f} (tau_ad* = {AdB_crit*rho*G*B:.0f} Pa at B=0.5m), v_fold = {v_fold:.2f} m/s")

    ax.annotate("Solid: stable $v_\\infty$\nDashed: unstable $v_{\\mathrm{stall}}$\nRight of fold: total plugging\n(for ALL $Q_m$!)",
                xy=(0.12, 1.0), xytext=(0.095, 3.6), fontsize=7.5,
                bbox=dict(boxstyle="round,pad=0.35", fc="#f8f9fa", ec="#666"))
    ax.set_xlabel(r"Width Adhesion Number $\mathrm{Ad}_B = \tau_{\mathrm{ad}}/(\rho g B)$")
    ax.set_ylabel("Equilibrium Velocity $v$ [m/s]")
    ax.set_title(r"(c) Continuity Saddle-Node Plugging Fold ($Q_m=60$ kg/s)")
    ax.set_xlim(0.0, 0.215)
    ax.set_ylim(0.0, 6.5)
    ax.legend(fontsize=6.8, loc="upper right", framealpha=0.92)

    plt.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(OUT_DIR / "fig3_stability_regime_maps.png", dpi=180)
    plt.close(fig)

    # =========================================================================
    # FIGURE 4: LOW-STRESS (sigma_w < 1 kPa) HYDROPHILIC STEEL vs UHMW-PE
    # =========================================================================
    print("\n" + "=" * 78)
    print("STEP 2.5: LOW-STRESS (sigma_w < 1 kPa) MILD STEEL vs UHMW-PE SIMULATIONS")
    print("=" * 78)
    # Low-stress chute operating point:
    # rho = 1000 kg/m^3, B = 0.50 m, h0 = 0.05 m (rho*g*h0 = 490.5 Pa < 1 kPa!), v0 = 2.0 m/s (Qm = 50 kg/s)
    h0_ls, v0_ls = 0.05, 2.0
    Qm_ls = rho * B * h0_ls * v0_ls
    R_ls = 2.0
    mu_i_ls = np.tan(np.deg2rad(55.0))
    c_ratio_ls = 0.20

    sim_rows = []
    # Run across all 5 Schulze Fig. 8.5 moisture levels for Straight (alpha=45 deg, L=4 m),
    # Concave (R=2m, 10->55 deg), and Convex (R=2m, 65->10 deg)
    traces = {"straight": {}, "concave": {}, "convex": {}}
    for _, r in df_cal.iterrows():
        m_pct = r["moisture_pct"]
        for liner, mu_l, tad_l, sigo_l in [
            ("Steel_Adhesive", r["steel_mu_true"], r["steel_tau_ad_Pa"], r["steel_sigma_o_Pa"]),
            ("Steel_NaiveZeroAd", np.tan(np.deg2rad(r["steel_phi_5kPa_deg"])), 0.0, 0.0),
            ("UHMW_PE", r["uhmw_mu_true"], 0.0, 0.0),
        ]:
            # 1. Straight chute (alpha=45 deg, L=4.0 m)
            res_st = solve_straight_chute(4.0, v0_ls, 45.0, rho, B, Qm_ls, mu_l, Kv, tad_l, constant_h=False)
            # 2. Concave chute (R=2 m, theta 10->55 deg)
            res_cc = solve_curved_chute("concave", 10.0, 55.0, R_ls, v0_ls, rho, B, Qm_ls, mu_l, Kv, tad_l, sigo_l, constant_h=False)
            # 3. Convex chute (R=2 m, theta 65->10 deg)
            res_cx = solve_curved_chute("convex", 65.0, 10.0, R_ls, v0_ls, rho, B, Qm_ls, mu_l, Kv, tad_l, sigo_l, constant_h=False)

            # Check Scott's Special Case onset stress (when tad_l > 0)
            sig_crit = (tad_l * (1.0 - c_ratio_ls) / (mu_i_ls - mu_l)) if (tad_l > 0 and mu_i_ls > mu_l) else 0.0
            scott_st = bool(np.any(res_st["sigma_wb"] <= sig_crit)) if tad_l > 0 else False
            scott_cc = bool(np.any(res_cc["sigma_wb"] <= sig_crit)) if tad_l > 0 else False
            scott_cx = bool(np.any(res_cx["sigma_wb"] <= sig_crit)) if tad_l > 0 else False

            if m_pct in (0.2, 2.0, 10.0):
                traces["straight"][(liner, m_pct)] = res_st
                traces["concave"][(liner, m_pct)] = res_cc
                traces["convex"][(liner, m_pct)] = res_cx

            sim_rows.append({
                "moisture_pct": m_pct,
                "liner": liner,
                "mu_used": mu_l,
                "tau_ad_Pa": tad_l,
                "sigma_o_Pa": sigo_l,
                "Ad_initial": tad_l / (rho * G * h0_ls),
                "scott_sigma_crit_Pa": sig_crit,
                "straight_v_exit_ms": 0.0 if res_st["stalled"] else res_st["v"][-1],
                "straight_stalled": res_st["stalled"],
                "straight_s_stall_m": res_st["s_stall"],
                "straight_max_sig_wb_Pa": np.max(res_st["sigma_wb"]),
                "straight_scott_triggered": scott_st,
                "concave_v_exit_ms": 0.0 if res_cc["stalled"] else res_cc["v"][-1],
                "concave_stalled": res_cc["stalled"],
                "concave_max_sig_wb_Pa": np.max(res_cc["sigma_wb"]),
                "concave_scott_triggered": scott_cc,
                "convex_lifted_off": res_cx["lifted_off"],
                "convex_stalled": res_cx["stalled"],
                "convex_theta_lo_deg": res_cx["theta_liftoff_deg"],
                "convex_v_exit_or_lo_ms": res_cx["v_liftoff"] if res_cx["lifted_off"] else (0.0 if res_cx["stalled"] else res_cx["v"][-1]),
                "convex_min_sig_wb_Pa": np.min(res_cx["sigma_wb"]),
                "convex_scott_triggered": scott_cx,
            })

    df_sim = pd.DataFrame(sim_rows)
    df_sim.to_csv(OUT_DIR / "step2_wettability_simulation_results.csv", index=False)
    print(df_sim[["moisture_pct", "liner", "Ad_initial", "straight_v_exit_ms", "straight_stalled",
                  "concave_v_exit_ms", "concave_stalled", "convex_theta_lo_deg", "convex_stalled",
                  "straight_max_sig_wb_Pa"]].to_string(index=False))

    # Plot Figure 4: 2x2 Low-Stress Wettability Comparison (Steel vs UHMW-PE)
    fig, axes = plt.subplots(2, 2, figsize=(13.8, 9.2), dpi=180)
    fig.suptitle(r"Step 2: Low-Stress Chute Performance ($\sigma_{w,b} < 1$ kPa) — Hydrophilic Mild Steel vs. Hydrophobic UHMW-PE (Schulze 2021)",
                 fontsize=12.0, fontweight="bold", y=0.98)

    # Panel (a): Straight chute (alpha=45 deg) velocity vs moisture (exit speed + stall onset)
    ax = axes[0, 0]
    for liner, col, mk, lbl in [
        ("UHMW_PE", "#1f77b4", "o", "Hydrophobic UHMW-PE ($\\tau_{\\mathrm{ad}}=0$)"),
        ("Steel_NaiveZeroAd", "#2ca02c", "s", "Mild Steel (naive $\\phi_x(5\\,\\mathrm{kPa})$, $\\tau_{\\mathrm{ad}}=0$)"),
        ("Steel_Adhesive", "#d62728", "^", "Hydrophilic Mild Steel (capillary $\\tau_{\\mathrm{ad}}>0$)"),
    ]:
        sub = df_sim[df_sim["liner"] == liner]
        ax.plot(sub["moisture_pct"], sub["straight_v_exit_ms"], marker=mk, color=col, lw=2.2, label=lbl)
    ax.axhline(v0_ls, color="gray", ls=":", lw=1.2, label=f"Entry speed $v_0={v0_ls:.1f}$ m/s")
    ax.annotate("Capillary adhesion plugs\nmild steel by $\\psi_m=2\\%$!\n(Naive 5 kPa model misses it)",
                xy=(2.0, 0.08), xytext=(3.6, 1.3),
                arrowprops=dict(arrowstyle="->", color="#d62728", lw=1.4), fontsize=8.0,
                bbox=dict(boxstyle="round,pad=0.3", fc="#fdedec", ec="#d62728"))
    ax.set_xlabel(r"Moisture Content $\psi_m$ [wt%] (Schulze Fig. 8.5)")
    ax.set_ylabel("Exit Velocity at $s=4$ m [m/s]")
    ax.set_title(r"(a) Straight Chute ($\alpha=45^\circ, h_0=50$ mm, $\rho g h_0=491$ Pa)")
    ax.set_ylim(-0.3, 7.6)
    ax.legend(fontsize=7.4, loc="center right", bbox_to_anchor=(0.99, 0.48), framealpha=0.93)

    # Panel (b): Straight chute trajectory profiles at 0.2%, 2%, 10% moisture
    ax = axes[0, 1]
    styles = {
        ("UHMW_PE", 0.2): ("#1f77b4", ":", "UHMW-PE 0.2% (dry)"),
        ("UHMW_PE", 2.0): ("#1f77b4", "--", "UHMW-PE 2%"),
        ("UHMW_PE", 10.0): ("#1f77b4", "-", "UHMW-PE 10% (lubricated)"),
        ("Steel_Adhesive", 0.2): ("#d62728", ":", "Mild Steel 0.2% (dry)"),
        ("Steel_Adhesive", 2.0): ("#d62728", "--", "Mild Steel 2% ($\\tau_{\\mathrm{ad}}=325$ Pa -> plugs)"),
        ("Steel_Adhesive", 10.0): ("#d62728", "-", "Mild Steel 10% ($\\tau_{\\mathrm{ad}}=786$ Pa -> plugs)"),
    }
    for key, (col, ls, lbl) in styles.items():
        tr = traces["straight"][key]
        ax.plot(tr["s"], tr["v"], color=col, ls=ls, lw=2.0, label=lbl)
        if tr["stalled"]:
            ax.scatter([tr["s_stall"]], [0.02], color=col, marker="x", s=70, zorder=6)
    ax.set_xlabel("Chute Distance $s$ [m]")
    ax.set_ylabel("Stream Velocity $v(s)$ [m/s]")
    ax.set_title(r"(b) Straight Chute Profiles: Wettability Divergence")
    ax.set_ylim(0, 7.2)
    ax.legend(fontsize=7.3, loc="upper left", framealpha=0.92)

    # Panel (c): Concave chute (R=2m, 10->55 deg) exit speed & bottom stress sigma_wb
    ax = axes[1, 0]
    for liner, col, mk, lbl in [
        ("UHMW_PE", "#1f77b4", "o", "UHMW-PE ($v_{\\mathrm{exit}}$)"),
        ("Steel_NaiveZeroAd", "#2ca02c", "s", "Steel naive $\\tau_{\\mathrm{ad}}=0$ ($v_{\\mathrm{exit}}$)"),
        ("Steel_Adhesive", "#d62728", "^", "Steel adhesive ($v_{\\mathrm{exit}}$)"),
    ]:
        sub = df_sim[df_sim["liner"] == liner]
        ax.plot(sub["moisture_pct"], sub["concave_v_exit_ms"], marker=mk, color=col, lw=2.2, label=lbl)
    ax2 = ax.twinx()
    sub_u = df_sim[df_sim["liner"] == "UHMW_PE"]
    sub_s = df_sim[df_sim["liner"] == "Steel_Adhesive"]
    ax2.plot(sub_u["moisture_pct"], sub_u["concave_max_sig_wb_Pa"] / 1e3, "o--", color="#5dade2", lw=1.5, label="Peak $\\sigma_{w,b}$ UHMW-PE [kPa]")
    sig_s_flow = np.where(sub_s["concave_stalled"], np.nan, sub_s["concave_max_sig_wb_Pa"] / 1e3)
    ax2.plot(sub_s["moisture_pct"], sig_s_flow, "^--", color="#f1948a", lw=1.5, label="Peak $\\sigma_{w,b}$ Steel (flowing) [kPa]")
    ax2.axhline(1.0, color="gray", ls=":", lw=1.2)
    ax2.text(7.2, 1.03, "$\\sigma_{w,b}=1$ kPa", fontsize=7.5, color="#555")
    ax2.set_ylabel(r"Peak Flowing Bottom Stress $\sigma_{w,b}$ [kPa]", color="#555")
    ax2.set_ylim(0.0, 1.35)
    ax2.grid(False)
    ax.set_xlabel(r"Moisture Content $\psi_m$ [wt%]")
    ax.set_ylabel(r"Concave Exit Velocity at $\theta=55^\circ$ [m/s]")
    ax.set_title(r"(c) Concave Chute ($R=2$ m, $10^\circ\to 55^\circ$): Speed & $\sigma_{w,b}$")
    ax.set_ylim(-0.2, 5.2)
    l1, lb1 = ax.get_legend_handles_labels()
    l2, lb2 = ax2.get_legend_handles_labels()
    ax.legend(l1 + l2, lb1 + lb2, fontsize=6.9, loc="center right", framealpha=0.92)

    # Panel (d): Convex chute (R=2m, 65->10 deg) velocity & lift-off behavior (add Roberts Fig. 3 coal-on-steel case!)
    ax = axes[1, 1]
    th_cx_g = np.linspace(65.0, 10.0, 200)
    ax.plot(th_cx_g, np.sqrt(R_ls * G * np.sin(np.deg2rad(th_cx_g))), "k:", lw=1.5, label=r"Zero-ad lift-off $\sqrt{Rg\sin\theta}$")
    tr_rob_dull = solve_curved_chute("convex", 65.0, 10.0, R_ls, v0_ls, rho, B, Qm_ls,
                                     p_dull[1], Kv, p_dull[0] * 1e3, (p_dull[0] / p_dull[1]) * 1e3, constant_h=False)
    print(f"\nConvex Roberts Fig. 3 dull mild steel (tau_ad={p_dull[0]*1e3:.1f} Pa, sigma_o={(p_dull[0]/p_dull[1])*1e3:.1f} Pa):")
    print(f"  Zero-sigma at {tr_rob_dull['theta_zero_sig_deg']:.1f} deg; delayed tensile lift-off at {tr_rob_dull['theta_liftoff_deg']:.1f} deg (v={tr_rob_dull['v_liftoff']:.2f} m/s)")
    for key, (col, ls, lbl) in [
        (("UHMW_PE", 0.2), ("#1f77b4", ":", "UHMW-PE 0.2% (clean LO 36.3°)")),
        (("UHMW_PE", 10.0), ("#1f77b4", "-", "UHMW-PE 10% (early LO 39.6°)")),
        (("Steel_Adhesive", 0.2), ("#d62728", ":", "Steel 0.2% (clean LO 36.1°)")),
        (("Steel_Adhesive", 2.0), ("#ff7f0e", "--", "Steel 2% ($\\sigma_o=599$ Pa -> stalls)")),
        (("Steel_Adhesive", 10.0), ("#d62728", "-", "Steel 10% ($\\sigma_o=1448$ Pa -> stalls)")),
    ]:
        tr = traces["convex"][key]
        ax.plot(tr["theta_deg"], tr["v"], color=col, ls=ls, lw=2.0, label=lbl)
        if tr["lifted_off"]:
            ax.scatter([tr["theta_liftoff_deg"]], [tr["v_liftoff"]], color=col, edgecolor="k", s=50, zorder=6)
        elif tr["stalled"]:
            ax.scatter([tr["theta_stall_deg"]], [0.05], color=col, marker="x", s=65, zorder=6)
    ax.plot(tr_rob_dull["theta_deg"], tr_rob_dull["v"], color="#8e44ad", ls="-.", lw=2.1,
            label=f"Roberts Fig. 3 Steel ($\\tau_{{\\mathrm{{ad}}}}=70$ Pa, tensile LO {tr_rob_dull['theta_liftoff_deg']:.1f}°)")
    if tr_rob_dull["lifted_off"]:
        ax.scatter([tr_rob_dull["theta_liftoff_deg"]], [tr_rob_dull["v_liftoff"]], color="#8e44ad", edgecolor="k", s=55, zorder=6)
    ax.invert_xaxis()
    ax.set_xlabel(r"Convex Angle $\theta$ from Vertical [deg] (flow $\rightarrow$)")
    ax.set_ylabel("Stream Velocity $v(\\theta)$ [m/s]")
    ax.set_title(r"(d) Convex Chute ($R=2$ m, $65^\circ\to 10^\circ$): Clean LO, Tensile Cling & Stall")
    ax.set_ylim(0, 5.2)
    ax.legend(fontsize=6.9, loc="upper right", framealpha=0.92)

    plt.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(OUT_DIR / "fig4_steel_vs_uhmwpe_low_stress.png", dpi=180)
    plt.close(fig)

    print(f"\nSaved all Step 2 CSVs and figures (fig2, fig3, fig4) to {OUT_DIR}")


if __name__ == "__main__":
    run_step2()
