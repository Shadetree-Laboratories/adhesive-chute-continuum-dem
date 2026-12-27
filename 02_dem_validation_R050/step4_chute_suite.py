"""
Step 4: Desktop-Safe 3D Convex Chute DEM Suite (LAMMPS GRANULAR JKR)
====================================================================
Constructs and runs the dimensionless-matched desktop convex chute (`R = 0.50 m`,
`theta: 60 deg -> 5 deg`, `h_0 = 45 mm`, `v_0 = 1.20 m/s`, `Fr_R0 = 0.2936`,
`d uniform in [3.0, 4.0] mm`, `h_0/d_90 = 11.54 >= 10`, `h_0/R = 0.09 <= 0.10`):

  - Primary Geometry (Runs 0, 3A, 3B): Periodic lateral slice `W_per = 10 * d_90 = 40 mm`
    (`boundary f p f`, exact 2D plane-strain limit `1/B = 0`).
  - Optional Secondary Geometry (Run 3C): Compact walled chute `B = 150 mm`
    (`Lambda_0 = h_0/B = 0.30 <= 0.40`, `boundary f f f` with adhesive `fix wall/gran/region`
    side walls matching the bottom liner).

Feeder Architecture (Artifact-Free Pre-Settled Periodic Granular Ribbon):
  1. Generates ONE equilibrium-settled periodic unit tile (`L_tile = 0.080 m`, `h_0 = 45 mm`,
     settled under exact normal entry gravity `g_n = 9.81 * sin(60 deg) = 8.496 m/s^2`).
  2. Tiles `N_tiles` seamless periodic copies along the entry tangent line at `theta = 60 deg`
     (`s in [-L_ribbon, 0]`, rotated by `-30 deg` into global `(x, z)` coordinates) with initial
     velocity `v_0 = 1.20 m/s` tangent to the cylinder.
  3. Upstream of the radial entry plane `theta = 60 deg` (`s < 0`), particles ride in dynamic
     group `in_belt` (`setforce 0 0 0`) as an undisturbed constant-velocity feeding belt; the
     instant a particle crosses `s = 0` (`theta <= 60 deg`), it enters full 3D Newtonian DEM
     with gravity, inter-particle JKR+Mindlin+SDS, and `fix wall/gran/region` on the exterior
     of the `R = 0.50 m` convex cylinder (`side out`, `contacts` enabled).

Runtime Gate Mode (`benchmark`):
  Runs a short 2,500-step timing benchmark on the full ~40k-particle periodic geometry to
  measure exact atom-steps/sec and project full wall-clock duration BEFORE launching production.
"""

import os
import sys
import json
import math
import time
import shutil
import subprocess
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np

LMP_EXE = os.environ.get("LAMMPS_EXE") or shutil.which("lmp") or "lmp"
OUT_ROOT = Path(__file__).resolve().parent
CHUTE_DIR = OUT_ROOT / "step4_chutes"
CHUTE_DIR.mkdir(parents=True, exist_ok=True)

# Import shared numerical base constants from Step 3 calibration
sys.path.insert(0, str(OUT_ROOT))
from step3_virtual_calibration import BASE_NUM, pp_coeff_str, pw_coeff_str

# Convex chute geometry
R_ARC = 0.50
THETA0_DEG = 60.0
THETA0_RAD = math.radians(THETA0_DEG)
H0 = 0.045
V0 = 1.20
W_PER = 0.040    # 10 * d_max (40 mm)
B_WALL = 0.150   # 150 mm compact walled chute (Run 3C)

# Tangent & outward normal at theta = 60 deg:
#   r_60 = (R cos 60, 0, R sin 60) = (0.25, 0, 0.4330127)
#   e_r  = (cos 60, 0, sin 60)     = (0.50, 0, 0.8660254)
#   e_t  = (sin 60, 0, -cos 60)    = (0.8660254, 0, -0.50)
X60 = R_ARC * math.cos(THETA0_RAD)
Z60 = R_ARC * math.sin(THETA0_RAD)
ER_X, ER_Z = math.cos(THETA0_RAD), math.sin(THETA0_RAD)
ET_X, ET_Z = math.sin(THETA0_RAD), -math.cos(THETA0_RAD)
V0_X, V0_Z = V0 * ET_X, V0 * ET_Z


def build_unit_tile(width_y: float, L_tile: float, periodic_y: bool, tile_dir: Path, tag: str):
    """
    Generates a clean, flat-leveled, equilibrium-settled granular slab of length L_tile,
    width width_y, height H0 = 45 mm under normal entry gravity g*sin(60 deg) = 8.496 m/s^2.
    Periodic along x (flow direction s) so tiling N copies produces ZERO seam overlaps or voids!
    Returns numpy array of shape (N, 4): [s_local, y, n_local, diameter].
    """
    tile_dir.mkdir(parents=True, exist_ok=True)
    cache_npz = tile_dir / f"unit_tile_{tag}.npz"
    if cache_npz.exists():
        arr = np.load(cache_npz)["particles"]
        print(f"  [Tile cache] Loaded {len(arr)} particles from {cache_npz.name}", flush=True)
        return arr

    # Insert ~15% extra height (52 mm poured bed at phi_s ~ 0.58) with moderate friction, settle cleanly
    # under g_n = g*sin(60 deg) WITHOUT over-compressing, then scrape off excess particles above H0 = 45 mm
    # (exact ASTM D6128 scraper preparation -> zero springback explosion & exact rho_tile ~ 2045 kg/m^3!).
    mean_v = (math.pi / 6.0) * 0.25 * (BASE_NUM["d_max"]**4 - BASE_NUM["d_min"]**4) / (BASE_NUM["d_max"] - BASE_NUM["d_min"])
    n_est = int(round((0.59 * L_tile * width_y * (H0 * 1.25)) / mean_v))
    b_str = "p p f" if periodic_y else "p f f"
    y_lo_ins = 0.002 if periodic_y else 0.0022
    y_hi_ins = width_y - (0.002 if periodic_y else 0.0022)
    y_wall_cmd = "" if periodic_y else (
        f"fix ywalls all wall/gran granular jkr {BASE_NUM['E']:.6e} {BASE_NUM['eta_pw']:.6e} {BASE_NUM['nu']:.3f} 0.0 "
        f"tangential mindlin_rescale/force NULL 1.0 0.10 damping viscoelastic yplane 0.0 {width_y}"
    )

    gn = 9.81 * math.sin(THETA0_RAD)
    scr = f"""
units           si
atom_style      sphere
dimension       3
boundary        {b_str}
newton          off
comm_modify     vel yes

region          box block 0.0 {L_tile} 0.0 {width_y} 0.0 0.145 units box
create_box      1 box

region          ins block 0.001 {L_tile-0.001} {y_lo_ins} {y_hi_ins} 0.0025 0.135 units box
create_atoms    1 random {n_est} 7701 ins overlap 0.0035 maxtry 400
variable        diam atom random({BASE_NUM['d_min']},{BASE_NUM['d_max']},8802)
set             group all diameter v_diam
set             group all density {BASE_NUM['rho_p']}

pair_style      granular
# Low friction during initial gravity settling achieves realistic dense random packing (phi_s ~ 0.585 -> rho ~ 2050 kg/m3)
pair_coeff      * * jkr {BASE_NUM['E']:.6e} {BASE_NUM['eta_pp']:.6e} {BASE_NUM['nu']:.3f} 0.0 tangential mindlin_rescale/force NULL 1.0 0.25 rolling sds {BASE_NUM['k_roll']:.2f} {BASE_NUM['g_roll']:.4f} 0.05 damping viscoelastic

neighbor        0.0018 bin
neigh_modify    delay 0 every 1 check yes

fix             1 all nve/sphere
fix             grav all gravity {gn:.6f} vector 0.0 0.0 -1.0
fix             bot all wall/gran granular jkr {BASE_NUM['E']:.6e} {BASE_NUM['eta_pw']:.6e} {BASE_NUM['nu']:.3f} 0.0 tangential mindlin_rescale/force NULL 1.0 0.20 damping viscoelastic zplane 0.0 NULL
{y_wall_cmd}

timestep        {BASE_NUM['dt']:.6e}
thermo          3000
run             16000

# Gentle viscous damping to complete static equilibrium (zero over-compression!)
fix             vdamp all viscous 0.0020
run             4000

write_dump      all custom tile_{tag}.dump id x y z diameter
"""
    in_p = tile_dir / f"in.tile_{tag}"
    in_p.write_text(scr, encoding="ascii")
    t0 = time.perf_counter()
    proc = subprocess.run([LMP_EXE, "-in", str(in_p), "-log", str(tile_dir / f"log.tile_{tag}")],
                          cwd=tile_dir, capture_output=True, text=True, timeout=180)
    if proc.returncode != 0:
        raise RuntimeError(f"Tile generation failed:\n{proc.stdout[-1200:]}\n{proc.stderr[-600:]}")

    # Parse dump file & cleanly scrape top at z + r <= H0 (exact flat 45.0 mm sheet, zero springback!)
    lines = (tile_dir / f"tile_{tag}.dump").read_text().splitlines()
    idx = next(i for i, l in enumerate(lines) if l.startswith("ITEM: ATOMS")) + 1
    rows = []
    for l in lines[idx:]:
        toks = l.split()
        if len(toks) >= 5:
            rows.append([float(toks[1]), float(toks[2]), float(toks[3]), float(toks[4])])
    arr = np.array(rows, dtype=np.float64)
    arr = arr[(arr[:, 2] >= 0.0014) & (arr[:, 2] + 0.5 * arr[:, 3] <= H0 + 0.0005)]
    arr[:, 0] = np.mod(arr[:, 0], L_tile)
    mass_tile = np.sum(BASE_NUM["rho_p"] * (math.pi / 6.0) * arr[:, 3]**3)
    rho_tile = mass_tile / (L_tile * width_y * H0)
    print(f"  [Tile {tag}] Generated {len(arr)} spheres, rho_tile = {rho_tile:.1f} kg/m3 ({time.perf_counter()-t0:.1f}s)", flush=True)
    if not (1850.0 <= rho_tile <= 2250.0):
        raise RuntimeError(f"Tile density {rho_tile:.1f} kg/m3 out of valid range [1850, 2250]!")
    np.savez_compressed(cache_npz, particles=arr, rho_tile=rho_tile)
    return arr


def write_ribbon_data_file(tile_arr: np.ndarray, L_tile: float, n_tiles: int, width_y: float,
                           out_data_path: Path, shift_s0: float = -0.004):
    """
    Tiles `n_tiles` seamless copies of `tile_arr` along s in [-n_tiles*L_tile + shift_s0, shift_s0],
    rotates into global (x, y, z) coordinates tangent to the R=0.50m convex cylinder at theta=60 deg,
    sets initial tangent velocity v0 = 1.20 m/s, and writes a native LAMMPS `atom_style sphere` data file.
    """
    all_parts = []
    for k in range(n_tiles):
        s_off = shift_s0 - (k + 1) * L_tile
        s_loc = tile_arr[:, 0] + s_off
        y_loc = tile_arr[:, 1]
        n_loc = tile_arr[:, 2]
        d_loc = tile_arr[:, 3]
        gx = X60 + s_loc * ET_X + n_loc * ER_X
        gz = Z60 + s_loc * ET_Z + n_loc * ER_Z
        all_parts.append(np.column_stack([gx, y_loc, gz, d_loc]))
    pts = np.vstack(all_parts)
    n_atoms = len(pts)

    xlo = min(-0.85, float(np.min(pts[:, 0])) - 0.05)
    xhi = 0.85
    zlo = -0.25
    zhi = max(1.05, float(np.max(pts[:, 2])) + 0.06)

    with open(out_data_path, "w", encoding="ascii") as f:
        f.write(f"LAMMPS data file: pre-settled granular ribbon ({n_tiles} tiles, N={n_atoms})\n\n")
        f.write(f"{n_atoms} atoms\n")
        f.write("1 atom types\n\n")
        f.write(f"{xlo:.6f} {xhi:.6f} xlo xhi\n")
        f.write(f"0.000000 {width_y:.6f} ylo yhi\n")
        f.write(f"{zlo:.6f} {zhi:.6f} zlo zhi\n\n")
        f.write("Atoms # sphere\n\n")
        rho_p = BASE_NUM["rho_p"]
        for i in range(n_atoms):
            # atom-ID atom-type diameter density x y z
            f.write(f"{i+1} 1 {pts[i,3]:.6f} {rho_p:.1f} {pts[i,0]:.6f} {pts[i,1]:.6f} {pts[i,2]:.6f}\n")
        f.write("\nVelocities\n\n")
        for i in range(n_atoms):
            # atom-ID vx vy vz wx wy wz
            f.write(f"{i+1} {V0_X:.6f} 0.000000 {V0_Z:.6f} 0.0 0.0 0.0\n")
    return n_atoms, pts


def build_chute_lammps_script(run_name: str, data_file: Path, micro_params: dict,
                              width_y: float, periodic_y: bool, n_steps: int,
                              dump_every: int, dump_start_step: int,
                              thermo_every: int = 1000):
    """
    Constructs the exact LAMMPS input deck for the convex chute (`R = 0.50 m`,
    `theta: 60 -> 5 deg`) using frozen micro-parameters from Step 3 calibration.
    """
    b_str = "f p f" if periodic_y else "f f f"
    if periodic_y:
        sidewall_block = "# Periodic lateral boundaries (exact 2D plane-strain limit 1/B = 0)"
    else:
        # Adhesive side walls at y = 0 and y = width_y using EXACT same FixWallGranRegion law
        sidewall_block = f"""# Adhesive side walls at y = 0 and y = {width_y} (Run 3C compact walled chute)
region          sw_lo plane 0.0 0.0 0.0 0.0 1.0 0.0 units box
region          sw_hi plane 0.0 {width_y} 0.0 0.0 -1.0 0.0 units box
fix             swall_lo all wall/gran/region granular {pw_coeff_str(micro_params)} region sw_lo contacts
fix             swall_hi all wall/gran/region granular {pw_coeff_str(micro_params)} region sw_hi contacts"""

    # Note on entry plane s = 0 (radial plane through origin at theta = 60 deg):
    #   s = ET_X * x + ET_Z * z = 0.8660254*x - 0.5*z
    #   Upstream belt half-space (s < 0): plane through (0,0,0) with inward normal (-ET_X, 0, -ET_Z) = (-0.8660254, 0, 0.5)
    #   Chute half-space (s >= 0): plane through (0,0,0) with inward normal (+ET_X, 0, +ET_Z) = (0.8660254, 0, -0.5)
    #   Wait: keep convex cylinder active on `in_chute` (s >= -0.002) OR on `all` (since ribbon lies on tangent r > R for s < 0)!
    #   Putting `cwall` on `all` is cleanest & avoids any dynamic-group wall history discontinuity!
    #   And inside `in_belt` (s < -0.002), `fix drive_belt in_belt setforce 0.0 0.0 0.0` keeps ribbon gliding rigidly at exact v0!
    #   Wait: also zero angular velocity inside `in_belt`? No, setforce keeps v=v0, and particles in `in_belt` don't touch cwall (r > R + Rp for s < -0.004)!
    p_belt_x = -0.002 * ET_X
    p_belt_z = -0.002 * ET_Z

    extra_dump = "" if periodic_y else " f_swall_lo[1] f_swall_lo[2] f_swall_lo[3] f_swall_lo[4] f_swall_hi[1] f_swall_hi[2] f_swall_hi[3] f_swall_hi[4]"
    scr = f"""# Path 3 DEM Validation: {run_name}
# Convex circular arc R = {R_ARC} m, theta: 60 deg -> 5 deg, h0 = {H0*1e3:.1f} mm, v0 = {V0:.2f} m/s
# Frozen micro-params: {json.dumps(micro_params)}

units           si
atom_style      sphere
dimension       3
boundary        {b_str}
newton          off
comm_modify     vel yes

read_data       {data_file.name}

# Convex cylinder exterior wall: center (0,0), axis along y, radius R = 0.50 m
region          cyl_wall cylinder y 0.0 0.0 {R_ARC:.6f} -1.0 1.0 side out units box

# Upstream tangent conveyor belt half-space (s < -2 mm) and chute half-space (s >= -2 mm)
region          belt_reg plane {p_belt_x:.6f} 0.0 {p_belt_z:.6f} {-ET_X:.8f} 0.0 {-ET_Z:.8f} side in units box
region          chute_reg plane {p_belt_x:.6f} 0.0 {p_belt_z:.6f} {ET_X:.8f} 0.0 {ET_Z:.8f} side in units box
group           in_belt dynamic all region belt_reg every 1
group           in_chute dynamic all region chute_reg every 1

pair_style      granular
pair_coeff      * * {pp_coeff_str(micro_params)}

neighbor        0.0020 bin
neigh_modify    delay 0 every 1 check yes

fix             int_all all nve/sphere
fix             grav in_chute gravity 9.81 vector 0.0 0.0 -1.0
fix             cwall all wall/gran/region granular {pw_coeff_str(micro_params)} region cyl_wall contacts
{sidewall_block}
# Keep upstream feeding ribbon moving smoothly at exact belt velocity v0 = 1.20 m/s until crossing s = -2 mm
fix             drive_belt in_belt setforce 0.0 0.0 0.0

# Diagnostics
variable        rmag atom sqrt(x*x+z*z)+1e-12
variable        fn_w atom f_cwall[1]*(f_cwall[2]*x+f_cwall[4]*z)/v_rmag
variable        is_tens atom (f_cwall[1]>0.5)*(v_fn_w<0.0)
compute         ncon all reduce sum f_cwall[1]
compute         ntens all reduce sum v_is_tens
compute         ke in_chute ke

timestep        {BASE_NUM['dt']:.6e}
thermo          {thermo_every}
thermo_style    custom step time atoms c_ke c_ncon c_ntens
thermo_modify   lost ignore flush yes

# Run transient phase to steady state (steps 0 -> {dump_start_step})
run             {dump_start_step}

# Dump steady-state snapshots (with exact per-particle wall contact forces f_cwall[1..7]!)
dump            dss all custom {dump_every} dump_{run_name}.lammpstrj id radius x y z vx vy vz f_cwall[1] f_cwall[2] f_cwall[3] f_cwall[4] f_cwall[5] f_cwall[6] f_cwall[7]{extra_dump}
dump_modify     dss format float %.6g

run             {max(0, n_steps - dump_start_step)}
"""
    return scr


def run_single_chute(args):
    run_name, micro_params, width_y, periodic_y, n_tiles, n_steps, dump_every, dump_start_step = args
    rdir = CHUTE_DIR / run_name
    rdir.mkdir(parents=True, exist_ok=True)
    tile_tag = "per40" if periodic_y else "wall150"
    tile_arr = build_unit_tile(width_y, 0.080, periodic_y, CHUTE_DIR / "_tiles", tile_tag)
    data_file = rdir / f"ribbon_{run_name}.data"
    n_atoms, _ = write_ribbon_data_file(tile_arr, 0.080, n_tiles, width_y, data_file)
    scr = build_chute_lammps_script(
        run_name, data_file, micro_params, width_y, periodic_y,
        n_steps=n_steps, dump_every=dump_every, dump_start_step=dump_start_step,
        thermo_every=1000
    )
    in_path = rdir / f"in.{run_name}"
    log_path = rdir / f"log.{run_name}"
    in_path.write_text(scr, encoding="ascii")

    print(f"  [LAUNCH] {run_name}: N0={n_atoms}, n_steps={n_steps} (t_end={n_steps*BASE_NUM['dt']:.3f}s)...", flush=True)
    t0 = time.perf_counter()
    proc = subprocess.run([LMP_EXE, "-in", str(in_path), "-log", str(log_path)],
                          cwd=rdir, capture_output=True, text=True)
    elapsed = time.perf_counter() - t0
    if proc.returncode != 0:
        raise RuntimeError(f"{run_name} FAILED (rc={proc.returncode}):\n{proc.stdout[-1500:]}\n{proc.stderr[-800:]}")
    print(f"  [DONE]   {run_name}: elapsed = {elapsed:.1f} s ({elapsed/60.0:.2f} min)", flush=True)
    return {"run_name": run_name, "n_atoms_init": n_atoms, "n_steps": n_steps, "elapsed_s": round(elapsed, 2)}


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "benchmark"
    cal_path = OUT_ROOT / "step3_calibration" / "frozen_calibration_results.json"
    cal = json.loads(cal_path.read_text())
    k0 = [k for k in cal if "Set0" in k][0]
    k3a = [k for k in cal if "Set3A" in k][0]
    k3b = [k for k in cal if "Set3B" in k][0]

    if mode == "benchmark":
        # Benchmark full periodic chute (~36k particles, 10 tiles = 0.80 m ribbon => 0.67 s flow) for 4,000 steps!
        # Wait: let's test 10 tiles (0.80 m -> 0.667 s feed = 2.1 transit times, ~36,000 spheres)
        res = run_single_chute((
            "Bench_3A", cal[k3a]["micro_params"], W_PER, True, 10, 4000, 4000, 4000
        ))
        rate_steps_per_s = res["n_steps"] / res["elapsed_s"]
        full_steps = 45000  # 0.720 s physical time at dt=1.6e-5 s (~2.25 full chute transit times!)
        est_min = (full_steps / rate_steps_per_s) / 60.0
        print(f"\n=== RUNTIME GATE BENCHMARK ===")
        print(f"  Initial particles:  {res['n_atoms_init']}")
        print(f"  4,000 steps took:   {res['elapsed_s']:.2f} s ({rate_steps_per_s:.1f} steps/s)")
        print(f"  Projected 58,000-step full production run: {est_min:.2f} min per run (gate = 20.0 min)")
        (CHUTE_DIR / "benchmark_summary.json").write_text(json.dumps({
            "n_atoms_init": res["n_atoms_init"],
            "bench_steps": res["n_steps"],
            "bench_elapsed_s": res["elapsed_s"],
            "steps_per_s": round(rate_steps_per_s, 2),
            "full_steps": full_steps,
            "projected_minutes_per_run": round(est_min, 2),
            "passes_20min_gate": bool(est_min <= 20.0),
        }, indent=2))

    elif mode == "production_primary":
        # Runs 0, 3A, 3B in parallel on 3 dedicated CPU cores!
        # 11 tiles = 0.88 m ribbon => 0.733 s continuous feed at v0 = 1.20 m/s (~38,500 particles)
        # At dt = 1.6e-5 s: steady sampling from t = 0.384 s (step 24,000) to t = 0.720 s (step 45,000) every 750 steps -> 29 snapshots!
        jobs = [
            ("Run0_Baseline", cal[k0]["micro_params"],  W_PER, True, 11, 45000, 750, 24000),
            ("Run3A_General", cal[k3a]["micro_params"], W_PER, True, 11, 45000, 750, 24000),
            ("Run3B_Delam",   cal[k3b]["micro_params"], W_PER, True, 11, 45000, 750, 24000),
        ]
        # Pre-generate shared periodic tile once before parallel fanout
        build_unit_tile(W_PER, 0.080, True, CHUTE_DIR / "_tiles", "per40")
        out_meta = []
        with ProcessPoolExecutor(max_workers=3) as ex:
            futs = [ex.submit(run_single_chute, j) for j in jobs]
            for fut in as_completed(futs):
                out_meta.append(fut.result())
        (CHUTE_DIR / "production_primary_meta.json").write_text(json.dumps(out_meta, indent=2))

    elif mode == "production_3C":
        # Compact walled chute Run 3C (B = 150 mm, Lambda_0 = 0.30, Set 3B with adhesive side walls)
        # 7 tiles x 0.060 m = 0.42 m ribbon (~71,169 spheres -> 0.350 s continuous feed at 1.20 m/s),
        # run 24,000 steps (0.384 s, projected ~15.8 min <= 20 min gate),
        # dump steady-state walled flow from step 12,000 (0.192 s) to 24,000 (0.384 s) every 750 steps (17 snapshots)
        tile = build_unit_tile(B_WALL, 0.060, False, CHUTE_DIR / "_tiles", "wall150_60")
        rdir = CHUTE_DIR / "Run3C_Walled"
        rdir.mkdir(parents=True, exist_ok=True)
        dfile = rdir / "ribbon_Run3C_Walled.data"
        n_atoms, _ = write_ribbon_data_file(tile, 0.060, 7, B_WALL, dfile)
        scr = build_chute_lammps_script(
            "Run3C_Walled", dfile, cal[k3b]["micro_params"], B_WALL, False,
            n_steps=24000, dump_every=750, dump_start_step=12000, thermo_every=1000
        )
        in_p = rdir / "in.Run3C_Walled"
        log_p = rdir / "log.Run3C_Walled"
        in_p.write_text(scr, encoding="ascii")
        print(f"  [LAUNCH] Run3C_Walled: N0={n_atoms}, n_steps=24000 (t_end=0.384s)...", flush=True)
        t0 = time.perf_counter()
        proc = subprocess.run([LMP_EXE, "-in", str(in_p), "-log", str(log_p)],
                              cwd=rdir, capture_output=True, text=True)
        elapsed = time.perf_counter() - t0
        if proc.returncode != 0:
            raise RuntimeError(f"Run3C_Walled FAILED:\n{proc.stdout[-1200:]}\n{proc.stderr[-600:]}")
        print(f"  [DONE]   Run3C_Walled: elapsed = {elapsed:.1f} s ({elapsed/60.0:.2f} min)", flush=True)
        (CHUTE_DIR / "production_3C_meta.json").write_text(json.dumps({
            "run_name": "Run3C_Walled", "n_atoms_init": n_atoms, "n_steps": 24000, "elapsed_s": round(elapsed, 2)
        }, indent=2))
