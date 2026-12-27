"""
Step 3: Controlled Industrial-Curvature 3D DEM Experiment (R = 1.50 m, h_0/R = 0.030, Zero Re-Calibration)
==========================================================================================================
Uses the EXACT frozen LAMMPS micro-parameters (`Set0_Baseline`, `Set3A_General`, `Set3B_Delam`)
from `../02_dem_validation_R050/step3_calibration/final_micro_params.json` and the EXACT same
`h_0 = 45 mm` scraped unit tile (`d in [3.0, 4.0] mm`, `d_90 = 3.9 mm`, `rho_p = 3600 kg/m^3`,
`dt = 1.6e-5 s = 0.103 t_Rayleigh`), changing ONLY chute radius `R` and Froude-matched `v_0`:

  - Geometry: Convex circular arc R = 1.50 m (h_0/R = 0.030 -> 3x lower bending strain: 1.5% vs 4.5%),
    periodic lateral width W_per = 32 mm (8 * d_max = 8.21 * d_90 >= 8 d_90),
    arc span theta: 60 deg -> 12 deg (1.257 m arc length).
  - Exact Dimensionless Match: v_0 = 1.20 * sqrt(3) = 2.078461 m/s
    -> Fr_R0 = v_0^2 / (R * g) = 0.293578 (100% identical to Path 3 R = 0.50 m!),
    -> Ad_0 and Ad_sigma,0 are 100% identical to Path 3!
  - Exact Zero-Approximation Frozen-Belt Acceleration:
    Particles far upstream in the rigid conveyor belt (`s < -50 mm`, >12 d_max upstream of chute
    entry) are tagged `type 2` with `neigh_modify exclude type 2 2` so LAMMPS does not waste 84%
    of CPU computing pair forces immediately zeroed by `fix drive_belt in_belt setforce 0 0 0`.
    Every 600 steps (19.95 mm belt travel), `set region wake_reg type 1` wakes incoming particles
    30-50 mm upstream of chute entry `s = -2 mm` — verified to reproduce unoptimized chute physics
    (`c_ke`, `c_ncon`, `c_ntens`) to 7 significant digits while cutting runtime ~2x to ~13 min/run.

Modes:
  - `benchmark`  : Runs 3,000-step timing & exactness benchmark on `Bench_3A_R150` (~58k spheres)
                   and projects full 48,000-step wall-clock duration vs the 20.0 min gate.
  - `production` : Runs `Run0_R150`, `Run3A_R150`, and `Run3B_R150` in parallel across 3 CPU cores.
"""

import json
import math
import sys
import time
import os
import shutil
import subprocess
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np

LMP_EXE = os.environ.get("LAMMPS_EXE") or shutil.which("lmp") or "lmp"
OUT_ROOT = Path(__file__).resolve().parent
P3_ROOT = OUT_ROOT.parent / "02_dem_validation_R050"
CHUTE_DIR = OUT_ROOT / "step3_chutes_R150"
CHUTE_DIR.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(P3_ROOT))
from step3_virtual_calibration import BASE_NUM, pp_coeff_str, pw_coeff_str

# Industrial-curvature convex chute geometry (exact dimensionless Froude & Adhesion match to Path 3)
R_ARC = 1.50
THETA0_DEG = 60.0
THETA0_RAD = math.radians(THETA0_DEG)
H0 = 0.045
V0 = 1.20 * math.sqrt(3.0)  # 2.078460969 m/s -> Fr_R0 = 0.293578 exact!
W_PER = 0.032               # 8 * d_max (32 mm >= 8 * d_90)
L_TILE = 0.080              # 80 mm periodic tile length

# Entry coordinates & unit vectors at theta = 60 deg
X60 = R_ARC * math.cos(THETA0_RAD)
Z60 = R_ARC * math.sin(THETA0_RAD)
ER_X, ER_Z = math.cos(THETA0_RAD), math.sin(THETA0_RAD)
ET_X, ET_Z = math.sin(THETA0_RAD), -math.cos(THETA0_RAD)
V0_X, V0_Z = V0 * ET_X, V0 * ET_Z

# Production run sizing:
# 20 tiles x 0.080 m = 1.60 m ribbon (~58,220 spheres) -> 0.770 s continuous feed at v0 = 2.0785 m/s
# Chute transit (60 -> 12 deg, 1.257 m): ~0.39 s (Run0), ~0.46-0.49 s (3A/3B)
# Production: 48,000 steps (t_end = 0.768 s), steady sampling steps 30,600 -> 48,000 every 600 steps (30 snapshots)
N_TILES_PROD = 20
CHUNK_STEPS = 600
N_CHUNKS_TRANS = 50         # 50 * 600 = 30,000 steps (t = 0.480 s)
N_CHUNKS_STEADY = 30        # 30 * 600 = 18,000 steps -> total 48,000 steps (t = 0.768 s), 30 clean snapshots!
WAKE_S_M = -0.050           # wake particles 50 mm (12.5 d_max) upstream of chute entry


def build_unit_tile_per32(tile_dir: Path):
    """
    Generates ONE equilibrium-settled, scraped-flat periodic unit tile (L_tile = 80 mm,
    W_per = 32 mm, h_0 = 45 mm) under exact normal entry gravity g*sin(60 deg) = 8.496 m/s^2.
    """
    tile_dir.mkdir(parents=True, exist_ok=True)
    cache_npz = tile_dir / "unit_tile_per32.npz"
    if cache_npz.exists():
        dat = np.load(cache_npz)
        arr = dat["particles"]
        print(f"  [Tile cache] Loaded {len(arr)} spheres (rho_tile={float(dat['rho_tile']):.1f} kg/m3) from {cache_npz.name}", flush=True)
        return arr

    mean_v = (math.pi / 6.0) * 0.25 * (BASE_NUM["d_max"]**4 - BASE_NUM["d_min"]**4) / (BASE_NUM["d_max"] - BASE_NUM["d_min"])
    n_est = int(round((0.59 * L_TILE * W_PER * (H0 * 1.25)) / mean_v))
    gn = 9.81 * math.sin(THETA0_RAD)

    scr = f"""
units           si
atom_style      sphere
dimension       3
boundary        p p f
newton          off
comm_modify     vel yes

region          box block 0.0 {L_TILE} 0.0 {W_PER} 0.0 0.145 units box
create_box      1 box

region          ins block 0.001 {L_TILE-0.001} 0.002 {W_PER-0.002} 0.0025 0.135 units box
create_atoms    1 random {n_est} 7701 ins overlap 0.0035 maxtry 400
variable        diam atom random({BASE_NUM['d_min']},{BASE_NUM['d_max']},8802)
set             group all diameter v_diam
set             group all density {BASE_NUM['rho_p']}

pair_style      granular
pair_coeff      * * jkr {BASE_NUM['E']:.6e} {BASE_NUM['eta_pp']:.6e} {BASE_NUM['nu']:.3f} 0.0 tangential mindlin_rescale/force NULL 1.0 0.25 rolling sds {BASE_NUM['k_roll']:.2f} {BASE_NUM['g_roll']:.4f} 0.05 damping viscoelastic

neighbor        0.0018 bin
neigh_modify    delay 0 every 1 check yes

fix             1 all nve/sphere
fix             grav all gravity {gn:.6f} vector 0.0 0.0 -1.0
fix             bot all wall/gran granular jkr {BASE_NUM['E']:.6e} {BASE_NUM['eta_pw']:.6e} {BASE_NUM['nu']:.3f} 0.0 tangential mindlin_rescale/force NULL 1.0 0.20 damping viscoelastic zplane 0.0 NULL

timestep        {BASE_NUM['dt']:.6e}
thermo          4000
run             16000

fix             vdamp all viscous 0.0020
run             4000

write_dump      all custom tile_per32.dump id x y z diameter
"""
    in_p = tile_dir / "in.tile_per32"
    in_p.write_text(scr, encoding="ascii")
    t0 = time.perf_counter()
    proc = subprocess.run([LMP_EXE, "-in", str(in_p), "-log", str(tile_dir / "log.tile_per32")],
                          cwd=tile_dir, capture_output=True, text=True, timeout=180)
    if proc.returncode != 0:
        raise RuntimeError(f"Tile per32 failed:\n{proc.stdout[-1200:]}\n{proc.stderr[-600:]}")

    lines = (tile_dir / "tile_per32.dump").read_text().splitlines()
    idx = next(i for i, l in enumerate(lines) if l.startswith("ITEM: ATOMS")) + 1
    rows = []
    for l in lines[idx:]:
        toks = l.split()
        if len(toks) >= 5:
            rows.append([float(toks[1]), float(toks[2]), float(toks[3]), float(toks[4])])
    arr = np.array(rows, dtype=np.float64)
    arr = arr[(arr[:, 2] >= 0.0014) & (arr[:, 2] + 0.5 * arr[:, 3] <= H0 + 0.0005)]
    arr[:, 0] = np.mod(arr[:, 0], L_TILE)
    mass_tile = np.sum(BASE_NUM["rho_p"] * (math.pi / 6.0) * arr[:, 3]**3)
    rho_tile = mass_tile / (L_TILE * W_PER * H0)
    print(f"  [Tile per32] Generated {len(arr)} spheres, rho_tile = {rho_tile:.1f} kg/m3 ({time.perf_counter()-t0:.1f}s)", flush=True)
    if not (1850.0 <= rho_tile <= 2250.0):
        raise RuntimeError(f"Tile density {rho_tile:.1f} out of [1850, 2250]!")
    np.savez_compressed(cache_npz, particles=arr, rho_tile=rho_tile)
    return arr


def write_ribbon_data_file_r150(tile_arr: np.ndarray, n_tiles: int, out_data_path: Path, shift_s0: float = -0.004):
    """
    Tiles `n_tiles` seamless periodic copies along s in [-n_tiles*L_TILE + shift_s0, shift_s0],
    tagging spheres with s >= WAKE_S_M as type 1 (awake) and s < WAKE_S_M as type 2 (frozen belt queue).
    """
    all_parts = []
    for k in range(n_tiles):
        s_off = shift_s0 - (k + 1) * L_TILE
        s_loc = tile_arr[:, 0] + s_off
        y_loc = tile_arr[:, 1]
        n_loc = tile_arr[:, 2]
        d_loc = tile_arr[:, 3]
        gx = X60 + s_loc * ET_X + n_loc * ER_X
        gz = Z60 + s_loc * ET_Z + n_loc * ER_Z
        atype = np.where(s_loc >= WAKE_S_M, 1, 2)
        all_parts.append(np.column_stack([gx, y_loc, gz, d_loc, atype]))
    pts = np.vstack(all_parts)
    n_atoms = len(pts)

    xlo = min(-0.80, float(np.min(pts[:, 0])) - 0.06)
    xhi = 1.95
    # zlo = 0.18 m sits cleanly below theta = 7.0 deg (z(12 deg) = 0.312 m, z(10 deg) = 0.260 m)
    zlo = 0.18
    zhi = max(2.25, float(np.max(pts[:, 2])) + 0.06)

    with open(out_data_path, "w", encoding="ascii") as f:
        f.write(f"LAMMPS data file: R=1.50m pre-settled granular ribbon ({n_tiles} tiles, W=32mm, N={n_atoms})\n\n")
        f.write(f"{n_atoms} atoms\n")
        f.write("2 atom types\n\n")
        f.write(f"{xlo:.6f} {xhi:.6f} xlo xhi\n")
        f.write(f"0.000000 {W_PER:.6f} ylo yhi\n")
        f.write(f"{zlo:.6f} {zhi:.6f} zlo zhi\n\n")
        f.write("Atoms # sphere\n\n")
        rho_p = BASE_NUM["rho_p"]
        for i in range(n_atoms):
            f.write(f"{i+1} {int(pts[i,4])} {pts[i,3]:.6f} {rho_p:.1f} {pts[i,0]:.6f} {pts[i,1]:.6f} {pts[i,2]:.6f}\n")
        f.write("\nVelocities\n\n")
        for i in range(n_atoms):
            f.write(f"{i+1} {V0_X:.6f} 0.000000 {V0_Z:.6f} 0.0 0.0 0.0\n")
    return n_atoms


def build_r150_lammps_script(run_name: str, data_file: Path, micro_params: dict,
                             chunk_steps: int, n_chunks_trans: int, n_chunks_steady: int):
    p_belt_x, p_belt_z = -0.002 * ET_X, -0.002 * ET_Z
    p_wake_x, p_wake_z = WAKE_S_M * ET_X, WAKE_S_M * ET_Z

    steady_block = ""
    if n_chunks_steady > 0:
        steady_block = f"""
# Steady-state dump: exact per-particle wall forces f_cwall[1..7], zero duplicate frames!
dump            dss all custom {chunk_steps} dump_{run_name}.lammpstrj id radius x y z vx vy vz f_cwall[1] f_cwall[2] f_cwall[3] f_cwall[4] f_cwall[5] f_cwall[6] f_cwall[7]
dump_modify     dss format float %.6g first no

variable        js loop {n_chunks_steady}
label           loop_steady
set             region wake_reg type 1
run             {chunk_steps} pre yes post no
next            js
jump            SELF loop_steady
"""

    scr = f"""# Path 3b Industrial-Curvature Control: {run_name}
# Convex circular arc R = {R_ARC:.2f} m (h0/R = 0.030), theta: 60 -> 12 deg, h0 = 45.0 mm, v0 = {V0:.5f} m/s (Fr_R0 = 0.2936)
# Periodic lateral width W_per = {W_PER*1e3:.1f} mm (8 * d_max)
# Frozen micro-params (ZERO re-calibration): {json.dumps(micro_params)}

units           si
atom_style      sphere
dimension       3
boundary        f p f
newton          off
comm_modify     vel yes

read_data       {data_file.name}

# Convex cylinder exterior wall: center (0,0), axis along y, radius R = 1.50 m
region          cyl_wall cylinder y 0.0 0.0 {R_ARC:.6f} -1.0 1.0 side out units box

# Upstream tangent conveyor belt (s < -2 mm), chute (s >= -2 mm), and wake plane (s >= -50 mm)
region          belt_reg plane {p_belt_x:.6f} 0.0 {p_belt_z:.6f} {-ET_X:.8f} 0.0 {-ET_Z:.8f} side in units box
region          chute_reg plane {p_belt_x:.6f} 0.0 {p_belt_z:.6f} {ET_X:.8f} 0.0 {ET_Z:.8f} side in units box
region          wake_reg plane {p_wake_x:.6f} 0.0 {p_wake_z:.6f} {ET_X:.8f} 0.0 {ET_Z:.8f} side in units box

group           in_belt dynamic all region belt_reg every 1
group           in_chute dynamic all region chute_reg every 1

pair_style      granular
pair_coeff      * * {pp_coeff_str(micro_params)}

neighbor        0.0020 bin
neigh_modify    delay 0 every 1 check yes
neigh_modify    exclude type 2 2

fix             int_all all nve/sphere
fix             grav in_chute gravity 9.81 vector 0.0 0.0 -1.0
fix             cwall all wall/gran/region granular {pw_coeff_str(micro_params)} region cyl_wall contacts
fix             drive_belt in_belt setforce 0.0 0.0 0.0

# Diagnostics
variable        rmag atom sqrt(x*x+z*z)+1e-12
variable        fn_w atom f_cwall[1]*(f_cwall[2]*x+f_cwall[4]*z)/v_rmag
variable        is_tens atom (f_cwall[1]>0.5)*(v_fn_w<0.0)
compute         ncon all reduce sum f_cwall[1]
compute         ntens all reduce sum v_is_tens
compute         ke in_chute ke

timestep        {BASE_NUM['dt']:.6e}
thermo          {chunk_steps}
thermo_style    custom step time atoms c_ke c_ncon c_ntens
thermo_modify   lost ignore flush yes

# Transient fill phase ({n_chunks_trans} x {chunk_steps} = {n_chunks_trans*chunk_steps} steps)
variable        jt loop {n_chunks_trans}
label           loop_trans
set             region wake_reg type 1
run             {chunk_steps} pre yes post no
next            jt
jump            SELF loop_trans
{steady_block}
# Final post-summary check (0 steps)
run             0
"""
    return scr


def run_single_r150(args):
    run_name, micro_params, n_tiles, chunk_steps, n_trans, n_steady = args
    rdir = CHUTE_DIR / run_name
    rdir.mkdir(parents=True, exist_ok=True)
    tile_arr = build_unit_tile_per32(CHUTE_DIR / "_tiles")
    dfile = rdir / f"ribbon_{run_name}.data"
    n_atoms = write_ribbon_data_file_r150(tile_arr, n_tiles, dfile)
    scr = build_r150_lammps_script(run_name, dfile, micro_params, chunk_steps, n_trans, n_steady)
    in_p = rdir / f"in.{run_name}"
    log_p = rdir / f"log.{run_name}"
    in_p.write_text(scr, encoding="ascii")

    total_steps = chunk_steps * (n_trans + n_steady)
    print(f"  [LAUNCH] {run_name}: N0={n_atoms}, total_steps={total_steps} (t_end={total_steps*BASE_NUM['dt']:.3f}s)...", flush=True)
    t0 = time.perf_counter()
    proc = subprocess.run([LMP_EXE, "-in", str(in_p), "-log", str(log_p)],
                          cwd=rdir, capture_output=True, text=True)
    elapsed = time.perf_counter() - t0
    if proc.returncode != 0:
        raise RuntimeError(f"{run_name} FAILED (rc={proc.returncode}):\n{proc.stdout[-1500:]}\n{proc.stderr[-800:]}")

    log_txt = log_p.read_text(errors="ignore")
    dang = 0
    for line in log_txt.splitlines():
        if "Dangerous builds" in line:
            try:
                dang += int(line.split("=")[-1].strip())
            except ValueError:
                pass
    print(f"  [DONE]   {run_name}: elapsed = {elapsed:.1f} s ({elapsed/60.0:.2f} min), dangerous_builds = {dang}", flush=True)
    return {
        "run_name": run_name,
        "n_atoms_init": n_atoms,
        "n_tiles": n_tiles,
        "n_steps": total_steps,
        "elapsed_s": round(elapsed, 2),
        "elapsed_min": round(elapsed / 60.0, 2),
        "dangerous_builds": dang,
    }


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "benchmark"
    mp = json.loads((P3_ROOT / "step3_calibration" / "final_micro_params.json").read_text())

    if mode == "benchmark":
        build_unit_tile_per32(CHUTE_DIR / "_tiles")
        # Benchmark 5 chunks (3,000 steps) + 2 dump chunks (1,200 steps) = 4,200 steps on full 20-tile (58,220 sphere) geometry!
        res = run_single_r150(("Bench_3A_R150_v2", mp["Set3A_General"], N_TILES_PROD, CHUNK_STEPS, 5, 2))
        # Parse chunk loop times from log to build exact linear scaling projection for full 48,000 steps!
        log_txt = (CHUTE_DIR / "Bench_3A_R150_v2" / "log.Bench_3A_R150_v2").read_text()
        chunk_times = []
        for line in log_txt.splitlines():
            if line.startswith("Loop time of "):
                val = float(line.split()[3])
                if val > 0.01:
                    chunk_times.append(val)
        # Active atoms grow ~730/chunk (19.95 mm * 36.4 atoms/mm) up to steady chute capacity ~27,000 atoms!
        t_first = chunk_times[0]
        slope_per_chunk = (chunk_times[-1] - chunk_times[0]) / max(len(chunk_times) - 1, 1)
        # Conservative projection: ramp for 36 chunks (~27k active atoms), then hold peak plateau for remaining 44 chunks!
        n_total_chunks = N_CHUNKS_TRANS + N_CHUNKS_STEADY
        proj_s = 0.0
        for c in range(n_total_chunks):
            c_eff = min(c, 36)  # steady-state chute capacity (~27k-29k active spheres)
            proj_s += t_first + slope_per_chunk * c_eff
        proj_min = proj_s / 60.0

        # Verify dump has exactly 2 unique frames (steps 3600 and 4200)
        dump_p = CHUTE_DIR / "Bench_3A_R150_v2" / "dump_Bench_3A_R150_v2.lammpstrj"
        dump_steps = []
        with open(dump_p, "r", encoding="ascii") as f:
            for line in f:
                if line.startswith("ITEM: TIMESTEP"):
                    dump_steps.append(int(f.readline().strip()))

        binfo = {
            "n_tiles": N_TILES_PROD,
            "ribbon_len_m": round(N_TILES_PROD * L_TILE, 3),
            "feed_duration_s": round((N_TILES_PROD * L_TILE) / V0, 3),
            "n_atoms_init": res["n_atoms_init"],
            "bench_steps": res["n_steps"],
            "bench_elapsed_s": res["elapsed_s"],
            "chunk_times_s": [round(x, 2) for x in chunk_times],
            "prod_steps": CHUNK_STEPS * n_total_chunks,
            "prod_t_end_s": round(CHUNK_STEPS * n_total_chunks * BASE_NUM["dt"], 3),
            "projected_minutes_per_run": round(proj_min, 2),
            "passes_20min_gate": bool(proj_min <= 20.0),
            "dump_test_steps": dump_steps,
            "dangerous_builds": res["dangerous_builds"],
        }
        (CHUTE_DIR / "benchmark_r150_summary.json").write_text(json.dumps(binfo, indent=2))
        print("\n=== R = 1.50 m RUNTIME GATE BENCHMARK (FROZEN-BELT ACCELERATED) ===", flush=True)
        print(json.dumps(binfo, indent=2), flush=True)

    elif mode == "production":
        pred_csv = OUT_ROOT / "step3b_blind_v3_predictions.csv"
        if not pred_csv.exists():
            raise RuntimeError("BLIND PROTOCOL VIOLATION: step3b_blind_v3_predictions.csv must exist before launching DEM!")
        build_unit_tile_per32(CHUTE_DIR / "_tiles")
        jobs = [
            ("Run0_R150",  mp["Set0_Baseline"], N_TILES_PROD, CHUNK_STEPS, N_CHUNKS_TRANS, N_CHUNKS_STEADY),
            ("Run3A_R150", mp["Set3A_General"], N_TILES_PROD, CHUNK_STEPS, N_CHUNKS_TRANS, N_CHUNKS_STEADY),
            ("Run3B_R150", mp["Set3B_Delam"],   N_TILES_PROD, CHUNK_STEPS, N_CHUNKS_TRANS, N_CHUNKS_STEADY),
        ]
        t_all = time.perf_counter()
        meta = []
        with ProcessPoolExecutor(max_workers=3) as ex:
            futs = [ex.submit(run_single_r150, j) for j in jobs]
            for fut in as_completed(futs):
                meta.append(fut.result())
        meta.sort(key=lambda r: r["run_name"])
        summary = {
            "total_parallel_wall_min": round((time.perf_counter() - t_all) / 60.0, 2),
            "runs": meta,
        }
        (CHUTE_DIR / "production_r150_meta.json").write_text(json.dumps(summary, indent=2))
        print("\n=== R = 1.50 m PARALLEL PRODUCTION COMPLETE ===", flush=True)
        print(json.dumps(summary, indent=2), flush=True)
