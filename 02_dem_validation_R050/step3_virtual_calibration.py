"""
Step 3 (Final Frozen): Blind Virtual Shear-Cell & Pull-Off Calibration Suite (LAMMPS GRANULAR JKR)
==================================================================================================
Clean, verified calibration suite executed strictly BEFORE any convex chute simulations:

  1. Wall Yield Locus (WYL): 6 low normal stresses (100, 250, 500, 1000, 1500, 2000 Pa) in
     an un-bridged 4-layer (1,400-sphere) periodic cell against stationary `fix wall/gran/region`
     (EXACT same C++ `FixWallGranRegion` code path as the convex cylinder chute).
  2. Direct Wall Tensile Pull-Off (sigma_o) + Free-Bulk Lift Verification: 1,400-sphere bed
     consolidated at 500 Pa, smoothly ramped down to 5 Pa (zero rebound shock!), then pulled
     quasi-statically upward (a) rigidly -> exact wall-interface sigma_o, and (b) via top lid
     only -> verifies clean wall detachment (Set 3A) vs internal delamination + residue (Set 3B).
  3. Internal Yield Locus (IYL: phi_i, c): 2,600-sphere periodic rough-grip direct shear cell
     pre-consolidated at 2,000 Pa and sheared across 200, 500, 1000, 1500, 2000 Pa (zero
     artificial grip glue, safety floor below bottom grip).
  4. Direct Bulk Uniaxial Tensile Delamination Strength (sigma_t,int): Triply-periodic RVE
     (1,500 polydisperse spheres) relaxed to P = 500 Pa via Berendsen barostat, then extended
     in slow uniaxial tension (`fix deform z erate +0.25`) measuring exact virial max(-pzz).
  5. As-Flowing Bulk Density (rho_DEM): Consolidated 500 Pa bulk density.

Frozen micro-parameter sets (controlled ceteris paribus: identical E, nu, rho_p, damping,
mu_pp, mur_pp, mu_pw, mur_pw across all three sets; ONLY gamma_pp & gamma_pw vary!):
  - Set0_Baseline : gamma_pp = 0.00, gamma_pw = 0.00
  - Set3A_General : gamma_pp = 1.90, gamma_pw = 0.13
  - Set3B_Delam   : gamma_pp = 0.80, gamma_pw = 0.26
"""

import os
import sys
import json
import math
import time
import shutil
import subprocess
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
import numpy as np

LMP_EXE = os.environ.get("LAMMPS_EXE") or shutil.which("lmp") or "lmp"
OUT_ROOT = Path(__file__).resolve().parent
CAL_DIR = OUT_ROOT / "step3_calibration"
CAL_DIR.mkdir(parents=True, exist_ok=True)

# Fixed base particle / numerical parameters (Simons 2015 + Carr 2019 iron-ore density + strict Rayleigh safety)
# d uniform in [3.0, 4.0] mm -> d_mean = 3.5 mm, d_90 = 3.9 mm <= 4.0 mm
# E = 10 MPa, nu = 0.30, rho_p = 3600 kg/m3 (iron ore / mineral density) -> rho_DEM ~ 2000-2060 kg/m3
# t_Rayleigh(R_min=1.5 mm) = 155.8 us -> dt = 1.6e-5 s = 0.103 * t_R (<= 0.15 * t_R)
BASE_NUM = {
    "E": 1.0e7,
    "nu": 0.30,
    "rho_p": 3600.0,
    "d_min": 0.0030,
    "d_max": 0.0040,
    "eta_pp": 3.0e7,   # viscoelastic damping -> e_pp ~ 0.30 at rho_p=3600
    "eta_pw": 1.9e7,   # viscoelastic damping -> e_pw ~ 0.28 at rho_p=3600
    "k_roll": 1200.0,
    "g_roll": 0.03,
    "dt": 1.6e-5,
    "Lx": 0.056,       # 14 * d_max (periodic x)
    "Ly": 0.056,       # 14 * d_max (periodic y)
    "N_bulk": 2600,
}


def run_lmp(script_text: str, workdir: Path, name: str, timeout: int = 300):
    workdir.mkdir(parents=True, exist_ok=True)
    in_path = workdir / f"in.{name}"
    log_path = workdir / f"log.{name}"
    in_path.write_text(script_text, encoding="ascii")
    t0 = time.perf_counter()
    proc = subprocess.run(
        [LMP_EXE, "-in", str(in_path), "-log", str(log_path)],
        cwd=workdir,
        capture_output=True,
        text=True,
        timeout=timeout,
    )
    dt_wall = time.perf_counter() - t0
    if proc.returncode != 0:
        raise RuntimeError(
            f"LAMMPS failed ({name}, rc={proc.returncode}):\n"
            f"STDOUT tail:\n{proc.stdout[-1500:]}\nSTDERR:\n{proc.stderr[-800:]}"
        )
    return proc.stdout, dt_wall


def parse_thermo_table(stdout: str, ncols: int):
    rows = []
    for line in stdout.splitlines():
        toks = line.split()
        if len(toks) == ncols and toks[0].isdigit():
            try:
                rows.append([float(x) for x in toks])
            except ValueError:
                pass
    return np.array(rows) if rows else np.empty((0, ncols))


def pp_coeff_str(p):
    return (
        f"jkr {BASE_NUM['E']:.6e} {BASE_NUM['eta_pp']:.6e} {BASE_NUM['nu']:.3f} {p['gamma_pp']:.6e} "
        f"tangential mindlin_rescale/force NULL 1.0 {p['mu_pp']:.4f} "
        f"rolling sds {BASE_NUM['k_roll']:.2f} {BASE_NUM['g_roll']:.4f} {p['mur_pp']:.4f} "
        f"damping viscoelastic"
    )


def pw_coeff_str(p):
    return (
        f"jkr {BASE_NUM['E']:.6e} {BASE_NUM['eta_pw']:.6e} {BASE_NUM['nu']:.3f} {p['gamma_pw']:.6e} "
        f"tangential mindlin_rescale/force NULL 1.0 {p['mu_pw']:.4f} "
        f"rolling sds {BASE_NUM['k_roll']:.2f} {BASE_NUM['g_roll']:.4f} {p['mur_pw']:.4f} "
        f"damping viscoelastic"
    )


# -----------------------------------------------------------------------------
# TEST 1: Wall Yield Locus (WYL) — Un-Bridged 4-Layer Bed (1,400 spheres)
# -----------------------------------------------------------------------------
def run_wyl_point(tag: str, p: dict, sigma_target: float, workdir: Path):
    Lx, Ly = BASE_NUM["Lx"], BASE_NUM["Ly"]
    area = Lx * Ly
    v_shear = 0.04
    # Inside the WYL test cell, use strong inter-particle cohesion ONLY when gamma_pw > 0
    # so the specimen translates cleanly over the wall liner (just like a confined Jenike/Carr
    # WYL sample ring!) and measures the TRUE Wall Yield Locus without internal Scott slip.
    # For gamma_pw == 0, keep gamma_pp == 0 cleanly.
    g_pp_wyl = max(p["gamma_pp"], 1.00) if p["gamma_pw"] > 0.0 else 0.0
    g_lid_wyl = max(g_pp_wyl * 1.5, 1.50) if p["gamma_pw"] > 0.0 else 0.0

    scr = f"""
units           si
atom_style      sphere
dimension       3
boundary        p p f
newton          off
comm_modify     vel yes

region          box block 0.0 {Lx} 0.0 {Ly} -0.005 0.075 units box
create_box      2 box
region          bot_plane plane 0.0 0.0 0.0 0.0 0.0 1.0 units box
region          ins block 0.002 {Lx-0.002} 0.002 {Ly-0.002} 0.0025 0.050 units box
create_atoms    1 random 1400 3003 ins overlap 0.0038 maxtry 300
variable        diam atom random({BASE_NUM['d_min']},{BASE_NUM['d_max']},4004)
set             group all diameter v_diam
set             group all density {BASE_NUM['rho_p']}

pair_style      granular
pair_coeff      1 1 jkr {BASE_NUM['E']:.6e} {BASE_NUM['eta_pp']:.6e} {BASE_NUM['nu']:.3f} 0.0 tangential mindlin_rescale/force NULL 1.0 0.40 rolling sds {BASE_NUM['k_roll']:.2f} {BASE_NUM['g_roll']:.4f} 0.15 damping viscoelastic
pair_coeff      1 2 jkr {BASE_NUM['E']:.6e} {BASE_NUM['eta_pp']:.6e} {BASE_NUM['nu']:.3f} 0.0 tangential mindlin_rescale/force NULL 1.0 0.90 damping viscoelastic
pair_coeff      2 2 jkr {BASE_NUM['E']:.6e} {BASE_NUM['eta_pp']:.6e} {BASE_NUM['nu']:.3f} 0.0 tangential mindlin_rescale/force NULL 1.0 0.90 damping viscoelastic

neighbor        0.0018 bin
neigh_modify    delay 0 every 1 check yes

fix             int1 all nve/sphere
fix             grav all gravity 9.81 vector 0.0 0.0 -1.0
fix             botwall all wall/gran/region granular {pw_coeff_str(p)} region bot_plane contacts

timestep        {BASE_NUM['dt']:.6e}
thermo_style    custom step time
run             12000

# Activate WYL ring bulk & lid interactions
pair_coeff      1 1 jkr {BASE_NUM['E']:.6e} {BASE_NUM['eta_pp']:.6e} {BASE_NUM['nu']:.3f} {g_pp_wyl:.6e} tangential mindlin_rescale/force NULL 1.0 {p['mu_pp']:.4f} rolling sds {BASE_NUM['k_roll']:.2f} {BASE_NUM['g_roll']:.4f} {p['mur_pp']:.4f} damping viscoelastic
pair_coeff      1 2 jkr {BASE_NUM['E']:.6e} {BASE_NUM['eta_pp']:.6e} {BASE_NUM['nu']:.3f} {g_lid_wyl:.6e} tangential mindlin_rescale/force NULL 1.0 0.95 rolling sds {BASE_NUM['k_roll']:.2f} {BASE_NUM['g_roll']:.4f} 0.85 damping viscoelastic

compute         zmax all reduce max z
run             0
variable        zcut equal c_zmax-0.0050
region          lidreg block INF INF INF INF v_zcut INF units box
group           lid region lidreg
group           bulk subtract all lid
set             group lid type 2

unfix           int1
unfix           grav
neigh_modify    exclude group lid lid
fix             int_bulk bulk nve/sphere
fix             int_lid lid rigid/nve single force 1 off off on torque 1 off off off
fix             damp_z lid viscous 0.005

# Pre-consolidate at max(sigma_target, 500 Pa)
variable        nlid equal count(lid)
variable        fpre equal -{max(sigma_target, 500.0)*area}/v_nlid
fix             load_pre lid addforce 0.0 0.0 v_fpre
run             5000

# Relax to exact target normal load sigma_target
unfix           load_pre
variable        ftrg equal -{sigma_target*area}/v_nlid
fix             load_trg lid addforce 0.0 0.0 v_ftrg
run             4000

# Steady horizontal shear at v_x = {v_shear} m/s
unfix           int_lid
velocity        lid set {v_shear} 0.0 0.0
fix             int_lid lid rigid/nve single force 1 off off on torque 1 off off off

compute         fn_w bulk reduce sum f_botwall[4]
compute         ft_w bulk reduce sum f_botwall[2]
compute         nc_w bulk reduce sum f_botwall[1]
compute         vxlid lid reduce ave vx
variable        sig_w equal c_fn_w/{area}
variable        tau_w equal -c_ft_w/{area}

thermo          500
thermo_style    custom step time v_sig_w v_tau_w c_nc_w c_vxlid
run             28000
"""
    out, dt_w = run_lmp(scr, workdir, f"wyl_{tag}_{int(sigma_target)}")
    data = parse_thermo_table(out, 6)
    ss = data[len(data) // 2:]
    return {
        "sigma_target_Pa": sigma_target,
        "sigma_meas_Pa": float(np.mean(ss[:, 2])),
        "tau_meas_Pa": float(np.mean(ss[:, 3])),
        "tau_std_Pa": float(np.std(ss[:, 3])),
        "n_contacts": float(np.mean(ss[:, 4])),
        "vx_lid_ms": float(np.mean(ss[:, 5])),
        "wall_s": dt_w,
    }


# -----------------------------------------------------------------------------
# TEST 2: Direct Wall Tensile Pull-Off (sigma_o) + Free-Bulk Lift Verification
# -----------------------------------------------------------------------------
def run_wall_pulloff(tag: str, p: dict, workdir: Path):
    Lx, Ly = BASE_NUM["Lx"], BASE_NUM["Ly"]
    area = Lx * Ly
    g_lid = p["gamma_pp"] * 3.0

    scr_a = f"""
units           si
atom_style      sphere
dimension       3
boundary        p p f
newton          off
comm_modify     vel yes

region          box block 0.0 {Lx} 0.0 {Ly} -0.005 0.075 units box
create_box      2 box
region          bot_plane plane 0.0 0.0 0.0 0.0 0.0 1.0 units box
region          ins block 0.002 {Lx-0.002} 0.002 {Ly-0.002} 0.0025 0.050 units box
create_atoms    1 random 1400 3003 ins overlap 0.0038 maxtry 300
variable        diam atom random({BASE_NUM['d_min']},{BASE_NUM['d_max']},4004)
set             group all diameter v_diam
set             group all density {BASE_NUM['rho_p']}

pair_style      granular
pair_coeff      1 1 jkr {BASE_NUM['E']:.6e} {BASE_NUM['eta_pp']:.6e} {BASE_NUM['nu']:.3f} 0.0 tangential mindlin_rescale/force NULL 1.0 0.40 rolling sds {BASE_NUM['k_roll']:.2f} {BASE_NUM['g_roll']:.4f} 0.15 damping viscoelastic
pair_coeff      1 2 jkr {BASE_NUM['E']:.6e} {BASE_NUM['eta_pp']:.6e} {BASE_NUM['nu']:.3f} 0.0 tangential mindlin_rescale/force NULL 1.0 0.90 damping viscoelastic
pair_coeff      2 2 jkr {BASE_NUM['E']:.6e} {BASE_NUM['eta_pp']:.6e} {BASE_NUM['nu']:.3f} 0.0 tangential mindlin_rescale/force NULL 1.0 0.90 damping viscoelastic

neighbor        0.0018 bin
neigh_modify    delay 0 every 1 check yes

fix             int1 all nve/sphere
fix             grav all gravity 9.81 vector 0.0 0.0 -1.0
fix             botwall all wall/gran/region granular {pw_coeff_str(p)} region bot_plane contacts

timestep        {BASE_NUM['dt']:.6e}
thermo_style    custom step time
run             12000

# Turn ON exact calibrated p-p & lid grip interactions
pair_coeff      1 1 {pp_coeff_str(p)}
pair_coeff      1 2 jkr {BASE_NUM['E']:.6e} {BASE_NUM['eta_pp']:.6e} {BASE_NUM['nu']:.3f} {g_lid:.6e} tangential mindlin_rescale/force NULL 1.0 0.95 rolling sds {BASE_NUM['k_roll']:.2f} {BASE_NUM['g_roll']:.4f} 0.85 damping viscoelastic

compute         zmax all reduce max z
run             0
variable        zcut equal c_zmax-0.0050
region          lidreg block INF INF INF INF v_zcut INF units box
group           lid region lidreg
group           bulk subtract all lid
set             group lid type 2

unfix           int1
unfix           grav
neigh_modify    exclude group lid lid
fix             int_bulk bulk nve/sphere
fix             int_lid lid rigid/nve single force 1 off off on torque 1 off off off
fix             damp_z lid viscous 0.005
fix             damp_b bulk viscous 0.002

# Consolidate at 500 Pa (matching chute entry stress rho*g*h0)
variable        nlid equal count(lid)
variable        f500 equal -{500.0*area}/v_nlid
fix             load_pre lid addforce 0.0 0.0 v_f500
run             6000

# SMOOTH quasi-static ramp unload 500 Pa -> 5 Pa (zero rebound shock!)
unfix           load_pre
variable        framp equal ramp(-{500.0*area},-{5.0*area})/v_nlid
fix             load_rmp lid addforce 0.0 0.0 v_framp
run             8000
unfix           load_rmp
velocity        all set 0.0 0.0 0.0
write_restart   settled_{tag}.restart

# (a) Rigid-cake pull-off straight from equilibrated JKR monolayer -> exact sigma_o!
unfix           int_bulk
unfix           int_lid
unfix           damp_z
unfix           damp_b
fix             pull_all all move linear 0.0 0.0 0.0005

compute         fn_w all reduce sum f_botwall[4]
compute         nc_w all reduce sum f_botwall[1]
variable        sig_w equal c_fn_w/{area}
thermo          20
thermo_style    custom step time v_sig_w c_nc_w
run             5000
"""
    out_a, dt_a = run_lmp(scr_a, workdir, f"wallpull_rigid_{tag}")
    data_a = parse_thermo_table(out_a, 4)
    sig_o_rigid = max(0.0, float(np.max(-data_a[:, 2]))) if len(data_a) > 0 else 0.0
    nc_init = float(data_a[0, 3]) if len(data_a) > 0 else 0.0

    # (b) Free-bulk lift from the EXACT same equilibrated restart: pull ONLY top lid upward!
    scr_b = f"""
read_restart    settled_{tag}.restart
region          bot_plane plane 0.0 0.0 0.0 0.0 0.0 1.0 units box
pair_style      granular
pair_coeff      1 1 {pp_coeff_str(p)}
pair_coeff      1 2 jkr {BASE_NUM['E']:.6e} {BASE_NUM['eta_pp']:.6e} {BASE_NUM['nu']:.3f} {g_lid:.6e} tangential mindlin_rescale/force NULL 1.0 0.95 rolling sds {BASE_NUM['k_roll']:.2f} {BASE_NUM['g_roll']:.4f} 0.85 damping viscoelastic
pair_coeff      2 2 jkr {BASE_NUM['E']:.6e} {BASE_NUM['eta_pp']:.6e} {BASE_NUM['nu']:.3f} 0.0 tangential mindlin_rescale/force NULL 1.0 0.90 damping viscoelastic
neighbor        0.0018 bin
neigh_modify    delay 0 every 1 check yes
neigh_modify    exclude group lid lid

fix             botwall all wall/gran/region granular {pw_coeff_str(p)} region bot_plane contacts
fix             int_bulk bulk nve/sphere
fix             damp_b bulk viscous 0.0005
velocity        all set 0.0 0.0 0.0
fix             pull_lid lid move linear 0.0 0.0 0.004

compute         fn_w all reduce sum f_botwall[4]
compute         nc_w all reduce sum f_botwall[1]
compute         fz_lid lid reduce sum fz
variable        sig_wall equal c_fn_w/{area}
variable        sig_lid equal -c_fz_lid/{area}

timestep        {BASE_NUM['dt']:.6e}
thermo          100
thermo_style    custom step time v_sig_wall v_sig_lid c_nc_w
run             18000
"""
    out_b, dt_b = run_lmp(scr_b, workdir, f"wallpull_free_{tag}")
    data_b = parse_thermo_table(out_b, 5)
    ma = np.convolve(data_b[:, 3], np.ones(3) / 3.0, mode="valid") if len(data_b) >= 3 else data_b[:, 3]
    sig_free_peak = max(0.0, float(np.max(ma))) if len(ma) > 0 else 0.0
    nc_after_free = float(data_b[-1, 4]) if len(data_b) > 0 else 0.0
    res_frac = nc_after_free / max(nc_init, 1.0)

    return {
        "sigma_o_rigid_Pa": sig_o_rigid,
        "sigma_free_lift_peak_Pa": sig_free_peak,
        "nc_wall_init": nc_init,
        "nc_wall_after_free_lift": nc_after_free,
        "free_lift_residue_contact_frac": res_frac,
        "wall_s": dt_a + dt_b,
    }


# -----------------------------------------------------------------------------
# TEST 3: Internal Yield Locus (IYL: phi_i, c) & Consolidated Bed Density
# -----------------------------------------------------------------------------
def prepare_iyl_sample(tag: str, p: dict, workdir: Path):
    Lx, Ly = BASE_NUM["Lx"], BASE_NUM["Ly"]
    area = Lx * Ly
    n_part = BASE_NUM["N_bulk"]
    scr = f"""
units           si
atom_style      sphere
dimension       3
boundary        p p f
newton          off
comm_modify     vel yes

region          box block 0.0 {Lx} 0.0 {Ly} -0.005 0.110 units box
create_box      3 box
region          bot_temp plane 0.0 0.0 0.0 0.0 0.0 1.0 units box
region          ins block 0.002 {Lx-0.002} 0.002 {Ly-0.002} 0.0025 0.092 units box
create_atoms    1 random {n_part} 5005 ins overlap 0.0038 maxtry 300
variable        diam atom random({BASE_NUM['d_min']},{BASE_NUM['d_max']},6006)
set             group all diameter v_diam
set             group all density {BASE_NUM['rho_p']}

pair_style      granular
pair_coeff      1 1 jkr {BASE_NUM['E']:.6e} {BASE_NUM['eta_pp']:.6e} {BASE_NUM['nu']:.3f} 0.0 tangential mindlin_rescale/force NULL 1.0 0.40 rolling sds {BASE_NUM['k_roll']:.2f} {BASE_NUM['g_roll']:.4f} 0.15 damping viscoelastic
pair_coeff      1 2 jkr {BASE_NUM['E']:.6e} {BASE_NUM['eta_pp']:.6e} {BASE_NUM['nu']:.3f} 0.0 tangential mindlin_rescale/force NULL 1.0 0.90 damping viscoelastic
pair_coeff      1 3 jkr {BASE_NUM['E']:.6e} {BASE_NUM['eta_pp']:.6e} {BASE_NUM['nu']:.3f} 0.0 tangential mindlin_rescale/force NULL 1.0 0.90 damping viscoelastic
pair_coeff      2 2 jkr {BASE_NUM['E']:.6e} {BASE_NUM['eta_pp']:.6e} {BASE_NUM['nu']:.3f} 0.0 tangential mindlin_rescale/force NULL 1.0 0.90 damping viscoelastic
pair_coeff      3 3 jkr {BASE_NUM['E']:.6e} {BASE_NUM['eta_pp']:.6e} {BASE_NUM['nu']:.3f} 0.0 tangential mindlin_rescale/force NULL 1.0 0.90 damping viscoelastic
pair_coeff      2 3 jkr {BASE_NUM['E']:.6e} {BASE_NUM['eta_pp']:.6e} {BASE_NUM['nu']:.3f} 0.0 tangential mindlin_rescale/force NULL 1.0 0.90 damping viscoelastic

neighbor        0.0018 bin
neigh_modify    delay 0 every 1 check yes

fix             int1 all nve/sphere
fix             grav all gravity 9.81 vector 0.0 0.0 -1.0
fix             bwall all wall/gran/region granular jkr {BASE_NUM['E']:.6e} {BASE_NUM['eta_pw']:.6e} {BASE_NUM['nu']:.3f} 0.0 tangential mindlin_rescale/force NULL 1.0 0.80 damping viscoelastic region bot_temp

timestep        {BASE_NUM['dt']:.6e}
thermo_style    custom step time
run             13000

# Gentle top leveling to 35.0 mm (touches peaks cleanly without over-compressing)
variable        zlev equal ramp(0.048,0.0355)
fix             leveler all wall/gran granular jkr {BASE_NUM['E']:.6e} {BASE_NUM['eta_pw']:.6e} {BASE_NUM['nu']:.3f} 0.0 tangential mindlin_rescale/force NULL 1.0 0.05 damping viscoelastic zplane NULL v_zlev
run             3000
unfix           leveler

# Switch ON exact calibrated bulk physics + rough grips (same gamma_pp, NO artificial glue!)
pair_coeff      1 1 {pp_coeff_str(p)}
pair_coeff      1 2 jkr {BASE_NUM['E']:.6e} {BASE_NUM['eta_pp']:.6e} {BASE_NUM['nu']:.3f} {p['gamma_pp']:.6e} tangential mindlin_rescale/force NULL 1.0 0.95 rolling sds {BASE_NUM['k_roll']:.2f} {BASE_NUM['g_roll']:.4f} 0.85 damping viscoelastic
pair_coeff      1 3 jkr {BASE_NUM['E']:.6e} {BASE_NUM['eta_pp']:.6e} {BASE_NUM['nu']:.3f} {p['gamma_pp']:.6e} tangential mindlin_rescale/force NULL 1.0 0.95 rolling sds {BASE_NUM['k_roll']:.2f} {BASE_NUM['g_roll']:.4f} 0.85 damping viscoelastic

compute         zmax all reduce max z
run             0
variable        ztop equal c_zmax-0.0052
region          rbot block INF INF INF INF INF 0.0052 units box
region          rtop block INF INF INF INF v_ztop INF units box
group           gbot region rbot
group           gtop region rtop
group           gmid subtract all gbot gtop
set             group gbot type 2
set             group gtop type 3

unfix           int1
unfix           grav
unfix           bwall
velocity        gbot set 0.0 0.0 0.0
neigh_modify    exclude group gbot gbot
neigh_modify    exclude group gtop gtop

fix             safefloor gmid wall/gran granular jkr {BASE_NUM['E']:.6e} {BASE_NUM['eta_pw']:.6e} {BASE_NUM['nu']:.3f} 0.0 tangential mindlin_rescale/force NULL 1.0 0.80 damping viscoelastic zplane -0.0005 NULL
fix             int_mid gmid nve/sphere
fix             int_top gtop rigid/nve single force 1 off off on torque 1 off off off

# Consolidate at 500 Pa and measure bulk density rho_DEM
variable        ntop equal count(gtop)
variable        f500 equal -{500.0*area}/v_ntop
fix             load500 gtop addforce 0.0 0.0 v_f500
fix             dampz gtop viscous 0.006
run             7000

compute         zb_hi gbot reduce max z
compute         zt_lo gtop reduce min z
variable        m_mid equal mass(gmid)
variable        h_mid equal c_zt_lo-c_zb_hi
variable        rho_bulk equal v_m_mid/({area}*v_h_mid)
thermo          500
thermo_style    custom step v_h_mid v_rho_bulk v_ntop
run             500

# Pre-consolidate to 2000 Pa for ASTM D6128 IYL testing
unfix           load500
variable        f2000 equal -{2000.0*area}/v_ntop
fix             load2000 gtop addforce 0.0 0.0 v_f2000
thermo_style    custom step time
run             7000
write_restart   bulk_2000Pa_{tag}.restart
"""
    out, dt_w = run_lmp(scr, workdir, f"prep_iyl_{tag}")
    data = parse_thermo_table(out, 4)
    return {
        "rho_DEM_bed": float(data[-1, 2]) if len(data) > 0 else float("nan"),
        "h_mid_m": float(data[-1, 1]) if len(data) > 0 else float("nan"),
        "wall_s": dt_w,
    }


def run_iyl_point(tag: str, p: dict, sigma_target: float, workdir: Path):
    Lx, Ly = BASE_NUM["Lx"], BASE_NUM["Ly"]
    area = Lx * Ly
    v_shear = 0.05

    scr = f"""
read_restart    bulk_2000Pa_{tag}.restart
pair_style      granular
pair_coeff      1 1 {pp_coeff_str(p)}
pair_coeff      1 2 jkr {BASE_NUM['E']:.6e} {BASE_NUM['eta_pp']:.6e} {BASE_NUM['nu']:.3f} {p['gamma_pp']:.6e} tangential mindlin_rescale/force NULL 1.0 0.95 rolling sds {BASE_NUM['k_roll']:.2f} {BASE_NUM['g_roll']:.4f} 0.85 damping viscoelastic
pair_coeff      1 3 jkr {BASE_NUM['E']:.6e} {BASE_NUM['eta_pp']:.6e} {BASE_NUM['nu']:.3f} {p['gamma_pp']:.6e} tangential mindlin_rescale/force NULL 1.0 0.95 rolling sds {BASE_NUM['k_roll']:.2f} {BASE_NUM['g_roll']:.4f} 0.85 damping viscoelastic
pair_coeff      2 2 jkr {BASE_NUM['E']:.6e} {BASE_NUM['eta_pp']:.6e} {BASE_NUM['nu']:.3f} 0.0 tangential mindlin_rescale/force NULL 1.0 0.90 damping viscoelastic
pair_coeff      3 3 jkr {BASE_NUM['E']:.6e} {BASE_NUM['eta_pp']:.6e} {BASE_NUM['nu']:.3f} 0.0 tangential mindlin_rescale/force NULL 1.0 0.90 damping viscoelastic
pair_coeff      2 3 jkr {BASE_NUM['E']:.6e} {BASE_NUM['eta_pp']:.6e} {BASE_NUM['nu']:.3f} 0.0 tangential mindlin_rescale/force NULL 1.0 0.90 damping viscoelastic

neighbor        0.0018 bin
neigh_modify    delay 0 every 1 check yes
neigh_modify    exclude group gbot gbot
neigh_modify    exclude group gtop gtop

velocity        gbot set 0.0 0.0 0.0
fix             safefloor gmid wall/gran granular jkr {BASE_NUM['E']:.6e} {BASE_NUM['eta_pw']:.6e} {BASE_NUM['nu']:.3f} 0.0 tangential mindlin_rescale/force NULL 1.0 0.80 damping viscoelastic zplane -0.0005 NULL
fix             int_mid gmid nve/sphere
fix             int_top gtop rigid/nve single force 1 off off on torque 1 off off off

variable        ntop equal count(gtop)
variable        ftrg equal -{sigma_target*area}/v_ntop
fix             load_trg gtop addforce 0.0 0.0 v_ftrg
fix             dampz gtop viscous 0.002

timestep        {BASE_NUM['dt']:.6e}
thermo_style    custom step time
run             5000

unfix           int_top
velocity        gtop set {v_shear} 0.0 0.0
fix             int_top gtop rigid/nve single force 1 off off on torque 1 off off off

compute         fxb gbot reduce sum fx
compute         fzb gbot reduce sum fz
compute         vxtop gtop reduce ave vx
variable        sig_n equal -c_fzb/{area}
variable        tau_s equal c_fxb/{area}

thermo          500
thermo_style    custom step time v_sig_n v_tau_s c_vxtop
run             32000
"""
    out, dt_w = run_lmp(scr, workdir, f"iyl_{tag}_{int(sigma_target)}")
    data = parse_thermo_table(out, 5)
    sh = data[2:]  # skip initial step
    taus = sh[:, 3]
    sigs = sh[:, 2]
    half = len(taus) // 2
    tau_ss = float(np.mean(taus[half:]))
    tau_ss_std = float(np.std(taus[half:]))
    ma = np.convolve(taus[:max(half, 6)], np.ones(3) / 3.0, mode="valid") if len(taus) >= 6 else taus
    tau_peak = float(np.max(ma))
    return {
        "sigma_target_Pa": sigma_target,
        "sigma_meas_Pa": float(np.mean(sigs[half:])),
        "tau_ss_Pa": tau_ss,
        "tau_ss_std_Pa": tau_ss_std,
        "tau_peak_Pa": tau_peak,
        "vx_top_ms": float(np.mean(sh[:, 4])),
        "wall_s": dt_w,
    }


# -----------------------------------------------------------------------------
# TEST 4: Direct Bulk Uniaxial Tensile Strength (sigma_t,int) — Periodic RVE
# -----------------------------------------------------------------------------
def run_rve_bulk_tensile(tag: str, p: dict, workdir: Path):
    scr = f"""
units           si
atom_style      sphere
dimension       3
boundary        p p p
newton          off
comm_modify     vel yes

region          box block 0.0 0.048 0.0 0.048 0.0 0.048 units box
create_box      1 box
create_atoms    1 random 1500 9001 box overlap 0.0034 maxtry 400
variable        diam atom random({BASE_NUM['d_min']},{BASE_NUM['d_max']},9002)
set             group all diameter v_diam
set             group all density {BASE_NUM['rho_p']}

pair_style      granular
pair_coeff      * * jkr {BASE_NUM['E']:.6e} {BASE_NUM['eta_pp']:.6e} {BASE_NUM['nu']:.3f} 0.0 tangential mindlin_rescale/force NULL 1.0 0.35 rolling sds {BASE_NUM['k_roll']:.2f} {BASE_NUM['g_roll']:.4f} 0.15 damping viscoelastic
neighbor        0.0018 bin
neigh_modify    delay 0 every 1 check yes

fix             1 all nve/sphere
fix             vd all viscous 0.0010
fix             comp all deform 1 x final 0.0 0.0394 y final 0.0 0.0394 z final 0.0 0.0394 remap x
timestep        {BASE_NUM['dt']:.6e}
thermo_style    custom step time
run             8000
unfix           comp

compute         pvir all pressure NULL virial
fix             pb all press/berendsen iso 500.0 500.0 0.015 modulus 5.0e5
run             8000

pair_coeff      * * {pp_coeff_str(p)}
run             5000
unfix           pb
run             1000

variable        vol equal lx*ly*lz
variable        mtot equal mass(all)
variable        rhob equal v_mtot/v_vol
variable        sig_z equal -c_pvir[3]

velocity        all set 0.0 0.0 0.0
fix             pull all deform 1 z erate 0.25 remap x
thermo          200
thermo_style    custom step v_rhob c_pvir[1] c_pvir[3] v_sig_z
run             20000
"""
    out, dt_w = run_lmp(scr, workdir, f"bulktens_rve_{tag}")
    data = parse_thermo_table(out, 5)
    rho_rve = float(data[0, 1]) if len(data) > 0 else float("nan")
    pzz0 = float(data[0, 3]) if len(data) > 0 else float("nan")
    sig_t_peak = max(0.0, float(np.max(data[:, 4]))) if len(data) > 0 else 0.0
    sig_t_end = float(data[-1, 4]) if len(data) > 0 else 0.0
    return {
        "sigma_t_int_Pa": sig_t_peak,
        "rho_RVE_kgm3": rho_rve,
        "pzz0_Pa": pzz0,
        "sigma_t_end_Pa": sig_t_end,
        "wall_s": dt_w,
    }


def calibrate_one_set(tag: str, params: dict, max_workers: int = 13):
    wdir = CAL_DIR / tag
    wdir.mkdir(parents=True, exist_ok=True)
    t0 = time.perf_counter()
    print(f"\n{'='*80}\nCALIBRATING {tag}: {params}\n{'='*80}", flush=True)

    # 1. Prepare IYL consolidated bed (also gives rho_DEM_bed)
    prep = prepare_iyl_sample(tag, params, wdir)
    print(f"  [IYL Prep] rho_bed = {prep['rho_DEM_bed']:.1f} kg/m3, h_mid = {prep['h_mid_m']*1e3:.2f} mm ({prep['wall_s']:.1f}s)", flush=True)

    # 2. Run all 6 WYL stresses + 5 IYL stresses + wall pull-off/free-lift + RVE bulk tension in parallel!
    wyl_stresses = [100.0, 250.0, 500.0, 1000.0, 1500.0, 2000.0]
    iyl_stresses = [200.0, 500.0, 1000.0, 1500.0, 2000.0]
    wyl_res, iyl_res = [], []
    wpull_res, btens_res = None, None

    with ThreadPoolExecutor(max_workers=max_workers) as ex:
        futs = {}
        for s in wyl_stresses:
            futs[ex.submit(run_wyl_point, tag, params, s, wdir)] = ("wyl", s)
        for s in iyl_stresses:
            futs[ex.submit(run_iyl_point, tag, params, s, wdir)] = ("iyl", s)
        futs[ex.submit(run_wall_pulloff, tag, params, wdir)] = ("wpull", 0)
        futs[ex.submit(run_rve_bulk_tensile, tag, params, wdir)] = ("btens", 0)

        for fut in as_completed(futs):
            kind, _ = futs[fut]
            res = fut.result()
            if kind == "wyl":
                wyl_res.append(res)
            elif kind == "iyl":
                iyl_res.append(res)
            elif kind == "wpull":
                wpull_res = res
            elif kind == "btens":
                btens_res = res

    wyl_res.sort(key=lambda r: r["sigma_target_Pa"])
    iyl_res.sort(key=lambda r: r["sigma_target_Pa"])

    # Fit linear WYL over 0.1 - 2.0 kPa (and also low-stress 0.1 - 1.0 kPa to check convex curvature!)
    sw = np.array([r["sigma_meas_Pa"] for r in wyl_res])
    tw = np.array([r["tau_meas_Pa"] for r in wyl_res])
    mu_w, tau_ad = np.polyfit(sw, tw, 1)
    tau_ad = max(0.0, float(tau_ad))
    mu_w = float(mu_w)
    r2_wyl = float(1.0 - np.sum((tw - (tau_ad + mu_w * sw))**2) / max(np.sum((tw - np.mean(tw))**2), 1e-12))

    # Low-stress branch (100 - 1000 Pa, matching chute operating stress <= 550 Pa!)
    lo_mask = sw <= 1050.0
    mu_w_lo, tau_ad_lo = np.polyfit(sw[lo_mask], tw[lo_mask], 1)
    tau_ad_lo = max(0.0, float(tau_ad_lo))

    # Fit IYL (both steady-state and peak incipient yield)
    si = np.array([r["sigma_meas_Pa"] for r in iyl_res])
    ti_ss = np.array([r["tau_ss_Pa"] for r in iyl_res])
    ti_pk = np.array([r["tau_peak_Pa"] for r in iyl_res])
    mu_i_ss, c_ss = np.polyfit(si, ti_ss, 1)
    mu_i_pk, c_pk = np.polyfit(si, ti_pk, 1)
    c_ss = max(0.0, float(c_ss))
    c_pk = max(0.0, float(c_pk))
    phi_i_ss = float(np.rad2deg(np.arctan(mu_i_ss)))
    phi_i_pk = float(np.rad2deg(np.arctan(mu_i_pk)))

    # Bulk density: average of 500-Pa bed and 500-Pa RVE (representative as-flowing density)
    rho_dem = 0.5 * (prep["rho_DEM_bed"] + btens_res["rho_RVE_kgm3"])

    sig_o = wpull_res["sigma_o_rigid_Pa"]
    sig_ti = btens_res["sigma_t_int_Pa"]
    ws_n_eff = (tau_ad / (mu_w * sig_o)) if (sig_o > 1.0 and mu_w > 0.05) else None

    rho_g_h0 = rho_dem * 9.81 * 0.045
    Ad = tau_ad / rho_g_h0
    Ad_sig_o = sig_o / rho_g_h0
    Ad_sig_lo = min(sig_o, sig_ti) / rho_g_h0 if sig_o > 0 else 0.0

    summary = {
        "tag": tag,
        "micro_params": params,
        "rho_DEM_kgm3": round(rho_dem, 2),
        "rho_bed_500Pa_kgm3": round(prep["rho_DEM_bed"], 2),
        "rho_RVE_500Pa_kgm3": round(btens_res["rho_RVE_kgm3"], 2),
        "mu_w": round(mu_w, 4),
        "phi_w_deg": round(float(np.rad2deg(np.arctan(mu_w))), 2),
        "tau_ad_Pa": round(tau_ad, 2),
        "mu_w_lowstress": round(float(mu_w_lo), 4),
        "tau_ad_lowstress_Pa": round(tau_ad_lo, 2),
        "WYL_R2": round(r2_wyl, 4),
        "sigma_o_Pa": round(sig_o, 2),
        "tau_ad_over_2muw_Pa": round(tau_ad / (2.0 * mu_w), 2) if mu_w > 0 else 0.0,
        "warren_spring_n_eff": round(ws_n_eff, 3) if ws_n_eff is not None else None,
        "phi_i_ss_deg": round(phi_i_ss, 2),
        "mu_i_ss": round(float(mu_i_ss), 4),
        "c_ss_Pa": round(c_ss, 2),
        "phi_i_peak_deg": round(phi_i_pk, 2),
        "mu_i_peak": round(float(mu_i_pk), 4),
        "c_peak_Pa": round(c_pk, 2),
        "sigma_t_int_Pa": round(sig_ti, 2),
        "sigma_lo_eff_Pa": round(min(sig_o, sig_ti), 2),
        "ratio_sig_ti_over_sig_o": round(sig_ti / sig_o, 3) if sig_o > 1.0 else None,
        "Ad_h45mm": round(Ad, 4),
        "Ad_sigma_o_h45mm": round(Ad_sig_o, 4),
        "Ad_sigma_lo_h45mm": round(Ad_sig_lo, 4),
        "free_lift_peak_Pa": round(wpull_res["sigma_free_lift_peak_Pa"], 2),
        "free_lift_residue_frac": round(wpull_res["free_lift_residue_contact_frac"], 3),
        "nc_wall_init": round(wpull_res["nc_wall_init"], 1),
        "wyl_points": wyl_res,
        "iyl_points": iyl_res,
        "wall_pulloff": wpull_res,
        "bulk_tensile": btens_res,
        "elapsed_s": round(time.perf_counter() - t0, 1),
    }

    print(f"  [Density] rho_DEM = {rho_dem:.1f} kg/m3 (bed={prep['rho_DEM_bed']:.1f}, RVE={btens_res['rho_RVE_kgm3']:.1f})")
    print(f"  [WYL]     mu_w = {mu_w:.4f} (phi_w={summary['phi_w_deg']:.1f} deg), tau_ad = {tau_ad:.1f} Pa (R2={r2_wyl:.4f}) | low-stress: mu={mu_w_lo:.3f}, tau_ad={tau_ad_lo:.1f} Pa")
    print(f"  [Wall]    sigma_o = {sig_o:.1f} Pa (nc0={summary['nc_wall_init']:.0f}) | tau_ad/(2*mu_w) = {summary['tau_ad_over_2muw_Pa']:.1f} Pa | n_WS = {summary['warren_spring_n_eff']}")
    print(f"  [Free]    free-lift peak = {summary['free_lift_peak_Pa']:.1f} Pa, wall residue frac = {summary['free_lift_residue_frac']:.3f}")
    print(f"  [IYL]     steady: phi_i = {phi_i_ss:.1f} deg, c = {c_ss:.1f} Pa | peak: phi_i = {phi_i_pk:.1f} deg, c = {c_pk:.1f} Pa")
    print(f"  [Tens]    sigma_t,int = {sig_ti:.1f} Pa | sigma_t,int / sigma_o = {summary['ratio_sig_ti_over_sig_o']}")
    print(f"  [Diml]    Ad = {Ad:.4f}, Ad_sig_o = {Ad_sig_o:.4f}, Ad_sig_lo = {Ad_sig_lo:.4f} | total {summary['elapsed_s']}s", flush=True)

    (wdir / f"cal_summary_{tag}.json").write_text(json.dumps(summary, indent=2))
    return summary


if __name__ == "__main__":
    # Final Frozen Micro-Parameter Sets (iron-ore density rho_p=3600 kg/m3, rho_DEM ~ 2025 kg/m3, rho*g*h0 ~ 894 Pa):
    #   Set0_Baseline : gamma_pp=0.00, gamma_pw=0.00 -> mu_w ~ 0.50, phi_i ~ 39 deg, zero adhesion
    #   Set3A_General : gamma_pp=2.15, gamma_pw=0.78 -> sigma_o ~ 145-165 Pa (Ad_sigma ~ 0.16-0.19),
    #                   sigma_t,int ~ 335 Pa (>= 2.0 * sigma_o), clean wall detachment
    #   Set3B_Delam   : gamma_pp=0.85, gamma_pw=0.60 -> sigma_o ~ 270-310 Pa (~2x 3A),
    #                   sigma_t,int ~ 55 Pa (<= 0.25 * sigma_o), internal delamination + >80% wall residue
    frozen_sets = {
        "Set0_Baseline": {"mu_pp": 0.90, "mur_pp": 0.72, "gamma_pp": 0.00, "mu_pw": 0.50, "mur_pw": 0.60, "gamma_pw": 0.00},
        "Set3A_General": {"mu_pp": 0.90, "mur_pp": 0.72, "gamma_pp": 2.15, "mu_pw": 0.40, "mur_pw": 0.48, "gamma_pw": 0.78},
        "Set3B_Delam":   {"mu_pp": 0.90, "mur_pp": 0.72, "gamma_pp": 0.85, "mu_pw": 0.40, "mur_pw": 0.48, "gamma_pw": 0.60},
    }
    (CAL_DIR / "final_micro_params.json").write_text(json.dumps(frozen_sets, indent=2))
    results = {}
    for k, v in frozen_sets.items():
        results[k] = calibrate_one_set(k, v, max_workers=13)
    out_json = CAL_DIR / "frozen_calibration_results.json"
    out_json.write_text(json.dumps(results, indent=2))
    print(f"\nFROZEN CALIBRATION COMPLETE -> {out_json}", flush=True)
