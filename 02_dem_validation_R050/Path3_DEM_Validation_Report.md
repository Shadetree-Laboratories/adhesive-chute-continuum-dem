# Path 3: 3D Discrete Element Method (DEM) Validation Report — Refined v2 Adhesive-Chute Continuum Model

**Date:** 2026-12-26  
**Workspace / Output Directory:** `./02_dem_validation_R050/`  
**Validated Continuum Model (Frozen Inputs):** `../01_continuum_v1_v2/step2_v2_refined_model.py`, `Path1_v2_Refined_Memo.md`, `step2_v2_dem_handoff_predictions.csv`  
**DEM Engine:** Native 64-bit Windows **LAMMPS (30 Sep 2026 – Update 2)** (`GRANULAR` package: JKR cohesive normal + Mindlin-Deresiewicz tangential + SDS rolling resistance + viscoelastic damping + analytical curved `fix wall/gran/region` boundaries)  
**Validation Protocol:** **Strictly Blind.** All micro-contact parameters (`gamma_pp`, `gamma_pw`, `mu`, `mu_r`) were calibrated and frozen in virtual shear/tensile cells (`step3_calibration/frozen_calibration_results.json`), and all v2 continuum trajectories were locked into `step3_blind_v2_predictions.csv` **before** launching a single convex chute simulation. Zero post-hoc parameter tuning was performed.

---

## Executive Summary

An independent 3D particle-physics engine (LAMMPS `GRANULAR` JKR) was given a fair, blind vote on the four core claims of the refined v2 adhesive-chute continuum model across four desktop-scaled convex chute simulations (`R = 0.50 m`, $`\theta: 60^\circ \to 5^\circ`$, $`h_0 = 45\text{ mm}`$, $`v_0 = 1.20\text{ m/s}`$, $`\mathrm{Fr}_{R0} = 0.2936`$, $`39{,}919`$ to $`71{,}169`$ polydisperse spheres, zero dangerous neighbor builds, every run within the 20-minute runtime gate).

Reality **validated** key pieces of v2 while **exposing two major unmodeled granular-physics regimes** that every continuum chute designer should know:

1. **Corrected Roberts Eq. (21)/(22) Zero-Adhesion Baseline (`Run 0`) — `PASS`:** DEM force lift-off occurs at **`37.65 ± 0.69°`** (`37.70°` ensemble; `36.03°` contact drop), matching blind v2's **`39.51°`** within **`1.8°`**. Velocity $`v(\theta)`$ and bottom normal stress $`\sigma_{w,b}(\theta)`$ track the ODE closely, steady mass flux is conserved to `0.23%` CV, and the geometric `> 1.0 d_90` gap crossing (`22.82 ± 0.27°`) matches the exact 2D free-flight projectile curve launched tangentially from `37.70°` (`23.36°`, `0.54°` difference).
2. **Continuity-Thinning Adhesive Lift-Off Delay (`Run 3A`) — `PARTIAL`:** Adhesive wall drag clearly delays ensemble force detachment (`24.53°` vs. `37.70°` in Run 0) with clean wall detachment (`1.17%` residue, `0.31 mm`). **However, bulk tensile clinging (`-143 Pa`) and continuity-thinning delay past constant-$`h`$ (`26.87°`) did NOT materialize:** wrapping a strongly cohesive `45 mm` cake (`sigma_t,int = 365 Pa`, `c_peak = 527.5 Pa`) onto `R = 0.50 m` (`h_0/R = 0.09`, nominal outer-fiber bending strain `4.5%`) triggered **brittle flexural slab cracking** into `70–100 mm` rigid chunks whose chordal curvature mismatch (`1.2–2.5 mm`) vastly exceeded the short-range JKR bond range (`~6 um`), cutting wall contacts by >50% and peeling the bulk sheet off prematurely at **`34.69 ± 4.82°`** (Gap LO).
3. **Internal Tensile Delamination Snap-Back & Sticky Residue (`Run 3B`) — `PARTIAL`:** With weaker bulk tension (`sigma_t,int = 54.0 Pa = 0.293 sigma_o`), the stream deformed plastically around `R = 0.50 m` without brittle chunking, matching blind v2 velocity $`v(\theta)`$ to **`0.02–0.05 m/s`** across `60° -> 26°`. Bulk detachment (`28.15 ± 4.44°` Gap LO; `25.64 ± 12.37°` per-snapshot Force LO) agrees with blind v2 (**`26.32°`**) within **`1.8°`**, snaps **`+8.0°` earlier** than the undelaminated $`\sigma_o = 184\text{ Pa}`$ reference (**`20.19°`**), and leaves a clear **adhered residue layer of `4.23%` stream mass** (`2.51 kg/m^2`, `1.21 mm` equiv. thickness, `3.1` wall contacts/bin persisting to `15.3°` — **`3.6x` Run 3A** and **`30x` Run 0**). Caveats preventing an unqualified PASS: spatial-averaged $`\bar{\sigma}_{w,b}`$ peaked at only `-4.87 Pa` (compressive chunk impacts masked concurrent local tensile bonds), and Run 3B detached at a *lower* angle than Run 3A (`28.1°` vs. `34.7°`) because Run 3A fractured prematurely.
4. **Continuum Assumptions & Walled Accretion (`Run 3C`) — `PARTIAL` (`< 10%` Dilation Guardrail `FALSIFIED`):**
   - **Plug flow (`K_c`):** **PASS** (`K_c = 0.916–0.954` across all four chutes).
   - **Warren-Spring low-stress WYL curvature:** **PASS** (JKR DEM gives $`n_{\mathrm{WS}} = 2.79`$ and $`3.66`$, even stronger curvature than parabolic $`n = 2`$, decisively refuting v1 linear extrapolation $`n = 1`$).
   - **Constant-density `< 10%` dilation guardrail:** **FALSIFIED** across all runs (`-21.9%` Run 0, `-18.2%` Run 3A, `-18.5%` Run 3B strictly along the physically attached arc). Accelerating gravity chutes satisfy continuity $`\rho h v = \text{const}`$ via *both* extensional density dilation and thickness thinning simultaneously, so $`h(\theta)`$ thins roughly half as much as v2's incompressible equation predicts.
   - **Side-wall top-down `z_crit/h` accretion (`Run 3C`, `B = 150 mm`):** **PARTIAL** — Adding adhesive side walls clearly delayed lift-off relative to Run 3B (`-5.8°` Force LO to `14.15°`; `-7.3°` Gap LO to `20.86°`, qualitatively matching v2's `-9.2°` shift to `17.09°`), produced a monotonic top-down side-wall velocity lag on the lower arc (`v_sw/v_center: 0.994` floor $`\to`$ `0.970` free surface), and sheared off slow-moving (`0.13–0.25 m/s`) adhered ridges along the top side-wall corners (`n > 46 mm`). However, no stagnant accretion crust formed inside the main bulk (`stagnant_frac = 0.0%`), and the rigid upstream belt compressed the upper arc until tail release (after which the stream immediately decelerated at `-2.94 m/s^2`).

---

## 1. Step 1: Hardware Audit, DEM Engine Selection & Smoke Verification

### 1.1 Workstation & Compiled Engine Selection
- **Local Windows Hardware:** Intel Core i7-14700F (`20` physical cores / `28` logical threads), `31.76 GB` RAM, NVIDIA GeForce RTX 5070 (`12 GB` VRAM, driver `621.47`, no local CUDA toolkit/`nvcc`), Python `3.12` via `uv`, no WSL2 installed.
- **Engine Choice:** Precompiled native 64-bit Windows **LAMMPS (30 Sep 2026 – Update 2)** (`lmp` / `lmp.exe`, configured via `LAMMPS_EXE` or `PATH`), which ships with the compiled C++ `GRANULAR` package supporting Hertz-Mindlin-JKR (`jkr`), rescaled Mindlin tangential friction (`tangential mindlin_rescale/force`), spring-dashpot-slider rolling resistance (`rolling sds`), viscoelastic damping (`damping viscoelastic`), and exact analytical curved wall boundaries (`fix wall/gran/region ... contacts`). Because Windows binary MPI is built with `MPI STUBS` (1 rank per process), independent calibration cells and chute runs were parallelized cleanly across dedicated CPU cores via Python `ProcessPoolExecutor`/`ThreadPoolExecutor` (~98% single-core efficiency per process, zero pure-Python particle loops).

### 1.2 Contact Mechanics, Timestep & Smoke-Test Verification
All shared micro-mechanical constants were fixed once before Step 3 (`step3_virtual_calibration.py`, `BASE_NUM`):
- **Particle Size & Material (Iron-Ore / Mineral Scale, Carr 2019 / Simons 2015):** Polydisperse spheres uniform in $`d \in [3.0, 4.0]\text{ mm}`$ ($`d_{\text{mean}} = 3.5\text{ mm}`$, $`d_{90} = 3.9\text{ mm} \le 4.0\text{ mm}`$), particle density $`\rho_p = 3600\text{ kg/m}^3`$ (yielding realistic as-flowing bulk density $`\rho_{\text{DEM}} \approx 2045\text{ kg/m}^3`$), reduced soft-sphere Young's modulus $`E = 10\text{ MPa}`$ (standard DEM time-step scaling verified against Carr 2019 / Simons 2015), Poisson's ratio $`\nu = 0.30`$.
- **Strict Rayleigh Timestep Safety:** For the smallest sphere ($`R_{\min} = 1.5\text{ mm}`$, shear modulus $`G = E/[2(1+\nu)] = 3.846\text{ MPa}`$):

$$
t_{\text{Rayleigh}} = \frac{\pi R_{\min}}{0.1631\nu + 0.8766}\sqrt{\frac{\rho_p}{G}} = 155.8\ \mu\text{s}.
$$

Every simulation uses $`\Delta t = 1.6 \times 10^{-5}\text{ s} = \mathbf{0.103\,t_{\text{Rayleigh}}} \le 0.15\,t_{\text{Rayleigh}}`$.

- **Damping & Micro-Physics Verification (`step1_smoke_test/`):**
  - LAMMPS's `damping tsuji` / `coeff_restitution` is incompatible with `jkr`; therefore `damping viscoelastic` was calibrated directly via single-sphere drop/collision tests (`in.bounce`, `in.pp_bounce`) to $`\eta_{pp} = 3.0 \times 10^7`$ ($`e_{pp} \approx 0.30`$) and $`\eta_{pw} = 1.9 \times 10^7`$ ($`e_{pw} \approx 0.28`$), with rolling stiffness $`k_{\text{roll}} = 1200\text{ N/m}`$ and damping $`\gamma_{\text{roll}} = 0.03`$.
  - **500-Sphere Convex JKR Smoke Test (`in.smoke_500_damped`, `log.smoke_500_damped`):** Ran `30,000` steps (`0.36 s`) in `3.4 s` with **`0` dangerous builds**, confirming stable tensile wall clinging (`c_ntens = 15–29` out of `352` contacts, `fn_min = -0.022 N`) and clean `f_cwall[1..7]` force vector export.
  - **Exact JKR Pull-Off Audit (`in.pull_pp`, `in.pull_flat`, `in.pull_rplane`, `in.pull_cyl`):** Verified that LAMMPS particle–particle JKR pull-off equals $`1.00006 \times (3\pi\gamma R_{\text{eff}})`$, while `fix wall/gran/region` terminates contact at $`\delta = 0`$ with an exact analytical pull-off of $`\frac{8}{9} \cdot 3\pi\gamma R_{\text{eff}}`$ (`0.8880` on a flat `plane` region vs. `0.8896` on the curved `cylinder` region). Using `fix wall/gran/region` on the flat calibration wall in Step 3 guarantees a **100% identical C++ kernel (`FixWallGranRegion`)** between calibration and convex chute runs.

---

## 2. Step 2: Dimensionless-Matched Desktop Geometry & Runtime Gate

| Geometric / Dimensionless Group | Path 1 v2 Industrial Spec | Path 3 Desktop DEM (Primary: Runs 0, 3A, 3B) | Path 3 Desktop DEM (Walled: Run 3C) | v2 Continuum Guardrail |
| :--- | :---: | :---: | :---: | :---: |
| Convex arc radius $`R`$ [m] | `2.00` | **`0.50`** | **`0.50`** | — |
| Arc angle span $`\theta`$ [deg from vertical] | `60° -> 5°` | **`60° -> 5°`** | **`60° -> 5°`** | — |
| Lateral width $`B`$ or $`W_{\text{per}}`$ [mm] | `500` (walled) | **`40` (`10 d_max`, periodic $`1/B = 0`$)** | **`150` (adhesive walls)** | — |
| Entry sheet thickness $`h_0`$ [mm] | `60.0` | **`45.0`** | **`45.0`** | — |
| Particle size $`d`$ / $`d_{90}`$ [mm] | `d_90 = 4.0` | **`[3.0, 4.0]` / `d_90 = 3.90`** | **`[3.0, 4.0]` / `d_90 = 3.90`** | — |
| Entry continuum ratio $`h_0 / d_{90}`$ | `15.0` | **`11.54`** | **`11.54`** | `>= 10.0` (**PASS**) |
| Entry aspect ratio $`\Lambda_0 = h_0 / B`$ | `0.12` | **`0.00`** (exact 2D plane strain) | **`0.30`** | `<= 0.40` (**PASS**) |
| Curvature ratio $`h_0 / R`$ | `0.03` | **`0.090`** | **`0.090`** | `<= 0.10` (**PASS**) |
| Entry velocity $`v_0`$ [m/s] | `2.40` | **`1.20`** | **`1.20`** | — |
| Entry curvature Froude $`\mathrm{Fr}_{R0} = v_0^2/(Rg)`$ | **`0.2936`** | **`0.2936`** (exact match) | **`0.2936`** (exact match) | Matched |
| Target adhesion $`\mathrm{Ad} = \tau_{\text{ad}}/(\rho g h_0)`$ | `0.142` | **`0.263` (3A) / `0.352` (3B)** | **`0.352`** | — |
| Target tensile $`\mathrm{Ad}_\sigma = \sigma_{\text{lo,eff}}/(\rho g h_0)`$ | `0.142` (3A) / `0.085` (3B) | **`0.158` (3A) / `0.060` (3B)** | **`0.060`** | Matched regime |
| Sphere count $`N_0`$ & ribbon length | `>1,000,000` | **`39,919`** (`11 x 80 mm = 0.88 m`) | **`71,169`** (`7 x 60 mm = 0.42 m`) | `15k–75k` desktop-safe |

### Artifact-Free Feeder & Runtime Gate Verification
- **Zero-Compression Scraped Ribbon Feeder (`step4_chute_suite.py`):** A single periodic unit tile (`unit_tile_per40.npz`: `3,629` spheres, $`\rho_{\text{tile}} = 2087.7\text{ kg/m}^3`$; `unit_tile_wall150_60.npz`: `10,167` spheres, $`\rho_{\text{tile}} = 2072.0\text{ kg/m}^3`$) is settled under exact normal entry gravity $`g\sin 60^\circ = 8.496\text{ m/s}^2`$, scraped flat at $`z + r \le h_0 = 45\text{ mm}`$ (eliminating over-compression springback), tiled seamlessly upstream along the $`60^\circ`$ entry tangent, and conveyed into the chute at $`v_0 = 1.20\text{ m/s}`$ (`fix drive_belt in_belt setforce 0 0 0` for $`s \lt -2\text{ mm}`$).
- **Runtime Gate (`<= 20.0 min` per single run):**
  - Primary Benchmark (`Bench_3A`, `33,070` spheres, `4,000` steps): `44.1 s` (`90.7 steps/s`) $`\implies`$ projected `8.3–15 min` for `45,000` steps (`0.720 s`, `2.25` chute transit times). **Actual runtimes (parallel):** `Run0_Baseline` = **`10.64 min`**, `Run3A_General` = **`14.55 min`**, `Run3B_Delam` = **`14.50 min`** (`0` dangerous builds in all three).
  - Walled Benchmark (`Bench_3C`, `61,002` spheres, `1,500` steps): `50.9 s` (`29.5 steps/s`) $`\implies`$ projected `15.8 min` for `71,169` spheres / `24,000` steps (`0.384 s`). **Actual runtime:** `Run3C_Walled` = **`16.57 min`** (`0` dangerous builds). Every production run stayed strictly under the 20-minute gate.

---

## 3. Step 3: Blind Virtual Shear-Cell Calibration & Frozen v2 Predictions

Four independent virtual test rigs were executed in LAMMPS using the identical particle size distribution, stiffness, damping, and wall kernel (`step3_virtual_calibration.py`):
1. **Wall Yield Locus (WYL):** Un-bridged 4-layer bed (`1,400` spheres, $`56 \times 56\text{ mm}`$ periodic cell) sheared at `0.04 m/s` against stationary `fix wall/gran/region` across six low normal stresses (`100, 250, 500, 1000, 1500, 2000 Pa`, following Han 2011 / Carr 2019). Rolling friction was set to $`\mu_{r,pw} = 1.2\,\mu_{pw}`$ to prevent artificial ball-bearing sphere rolling on smooth walls (verified by Set 0 recovering exact $`\mu_w = 0.5000`$, $`R^2 = 1.0000`$).
2. **Direct Wall Tensile Pull-Off ($`\sigma_o`$) & Free-Lift Verification:** Consolidated at `500 Pa`, smoothly ramped down to `5 Pa` (zero rebound shock), then pulled quasi-statically upward (a) rigidly (measuring exact wall-interface pull-off $`\sigma_o`$) and (b) via top lid only (independently verifying clean wall separation vs. internal delamination residue before any chute run).
3. **Internal Yield Locus (IYL: $`\varphi_i, c`$):** `2,600`-sphere rough-grip periodic direct shear cell pre-consolidated at `2,000 Pa` and sheared across `200, 500, 1000, 1500, 2000 Pa` (recording both ASTM D6128 incipient peak IYL and steady-state shear locus).
4. **Direct Bulk Uniaxial Tensile Strength ($`\sigma_{t,\text{int}}`$):** Triply-periodic `1,500`-sphere RVE relaxed to `500 Pa` via Berendsen barostat and extended quasi-statically (`fix deform z erate +0.25`), measuring exact virial tension $`\sigma_{t,\text{int}} = \max(-p_{zz})`$.

### 3.1 Frozen Micro-Parameters & Measured Macroscopic Bulk Properties (`step3_calibration/frozen_calibration_results.json`)

| Calibration Property | **Set 0 (Zero-Adhesion Baseline)** | **Set 3A (General — Clean Wall LO)** | **Set 3B (Scott Internal Delamination)** |
| :--- | :---: | :---: | :---: |
| **Frozen Micro-Params** ($`\mu_{pp}, \mu_{r,pp}, \gamma_{pp}`$ \| $`\mu_{pw}, \mu_{r,pw}, \gamma_{pw}`$) | `0.90, 0.72, 0.00` \| `0.50, 0.60, 0.00` | `0.90, 0.72, 2.15` \| `0.40, 0.48, 0.78` | `0.90, 0.72, 0.85` \| `0.40, 0.48, 0.60` |
| As-flowing bulk density $`\rho_{\text{DEM}}`$ [$`\text{kg/m}^3`$] | `2045.2` | `2050.7` | `2045.1` |
| WYL slope $`\mu_w`$ ($`\varphi_w`$) & fit $`R^2`$ | **`0.5000`** (`26.56°`), $`R^2 = 1.0000`$ | **`0.5961`** (`30.80°`), $`R^2 = 0.9944`$ | **`0.4709`** (`25.21°`), $`R^2 = 0.9815`$ |
| WYL shear adhesion intercept $`\tau_{\text{ad}}`$ [Pa] ($`\mathrm{Ad}`$) | **`0.0`** (`0.000`) | **`238.45`** (`0.2634`) | **`317.30`** (`0.3515`) |
| Direct wall pull-off $`\sigma_o`$ [Pa] ($`\mathrm{Ad}_{\sigma_o}`$) | **`0.0`** (`0.000`) | **`143.17`** (`0.1582`) | **`184.00`** (`0.2038`) |
| Parabolic estimate $`\tau_{\text{ad}}/(2\mu_w)`$ [Pa] (Warren-Spring $`n_{\text{eff}}`$) | `0.0` (—) | `200.01` ($`\mathbf{n_{\text{eff}} = 2.794}`$) | `336.94` ($`\mathbf{n_{\text{eff}} = 3.662}`$) |
| Peak IYL friction $`\varphi_{i,\text{peak}}`$ [deg] & cohesion $`c_{\text{peak}}`$ [Pa] | `41.66°`, `0.0` | `48.34°`, **`527.46`** ($`\gt \tau_{\text{ad}}`$) | `46.11°`, **`288.00`** ($`\lt \tau_{\text{ad}}`$) |
| Steady-state shear friction $`\varphi_{i,\text{ss}}`$ [deg] & $`c_{\text{ss}}`$ [Pa] | `29.61°`, `4.4` | `35.25°`, `0.0` | `31.65°`, `43.4` |
| Direct bulk uniaxial tension $`\sigma_{t,\text{int}}`$ [Pa] | **`0.0`** | **`364.59`** (`2.55 x sigma_o`) | **`53.95`** (**`0.293 x sigma_o`** $`\le 0.45`$) |
| Effective lift-off cap $`\sigma_{\text{lo,eff}} = \min(\sigma_o, \sigma_{t,\text{int}})`$ [Pa] | `0.0` | **`143.17`** (wall-limited) | **`53.95`** (bulk-delam-limited) |
| Free-bulk lift check: peak stress [Pa] & wall residue contact frac | `0.02 Pa`, `0.0%` | `80.7 Pa`, `13.0%` | **`53.5 Pa`** (= $`\sigma_{t,\text{int}}`$!), **`32.7%`** |

**Calibration Finding #1 — Warren-Spring Low-Stress WYL Curvature Confirmed (`fig6_dem_calibration_wyl_iyl.png`):** Both cohesive JKR sets exhibit strongly curved low-stress WYLs where the directly measured pull-off $`\sigma_o`$ is *smaller* than even the parabolic $`n=2`$ value $`\tau_{\text{ad}}/(2\mu_w)`$ ($`n_{\text{eff}} = 2.79`$ for Set 3A, $`3.66`$ for Set 3B) — decisively refuting v1's linear extrapolation $`\tau_{\text{ad}}/\mu_w`$ ($`n=1`$, which overpredicts $`\sigma_o`$ by `2.8x–3.7x` in JKR DEM!).  
**Calibration Finding #2 — Exact Virtual Free-Lift Delamination Check:** In Set 3B's unrestrained top-lid lift test, bulk delamination snapped at **`53.45 Pa`** (matching the independent triply-periodic RVE tensile strength **`53.95 Pa`** to `0.9%`!) and left **`32.7%`** of bottom wall contacts adhered as a sticky residue layer.

![Step 3 Blind Virtual Calibration: WYL, IYL & Pull-Off](fig6_dem_calibration_wyl_iyl.png)

### 3.2 Frozen Blind v2 Continuum Predictions (`step3_blind_v2_predictions.csv`)

Plugging the exact DEM-calibrated macroscopic table directly into `step2_v2_refined_model.py` on the `R = 0.50 m` geometry **before** executing Step 4 produced the following frozen predictions:

| Blind v2 Case (`R = 0.50 m, h_0 = 45 mm, v_0 = 1.20 m/s`) | $`\sigma_{\text{lo,eff}}`$ [Pa] | $`\theta(\sigma_{w,b}=0)`$ | Blind $`\theta_{\text{lo}}`$ | $`v_{\text{lo}}`$ [m/s] | $`h_{\text{lo}}`$ [mm] | $`h_{\min}/d_{90}`$ | Side-Wall $`z_{\text{crit}}/h`$ | Key Blind Delta |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **`Run0_Baseline_v2`** (Periodic, $`1/B=0`$) | `0.0` | — | **`39.51°`** | `1.766` | `30.57` | `7.84` | `0.00 -> 0.00` | Roberts Eq. (22) target |
| **`Run3A_General_v2`** (Periodic, $`1/B=0`$) | `143.17` | `30.21°` | **`24.07°`** | `1.774` | `30.44` | `7.80` | `0.00 -> 0.00` | `-15.4°` vs Run 0; **`-2.80°` vs Const-$`h`$** |
| *`Run3A_General_ConstH`* (Ref, $`h \equiv 45\text{ mm}`$) | `143.17` | `30.87°` | `26.87°` | `1.730` | `45.00` | `11.54` | `0.00 -> 0.00` | Constant-$`h`$ benchmark |
| **`Run3B_Delam_v2`** (Periodic, $`1/B=0`$) | `53.95` | `28.54°` | **`26.32°`** | `1.602` | `33.71` | `8.64` | `0.20 -> 1.00` | **`+6.13°` snap-back** vs No-Delam $`\sigma_o`$ |
| *`Run3B_NoDelam_SigmaO_Ref`* (Ref, $`\sigma_o=184`$) | `184.00` | `28.48°` | `20.19°` | `1.783` | `30.29` | `7.77` | `0.00 -> 0.00` | Undelaminated $`\sigma_o`$ benchmark |
| **`Run3C_Walled_B150mm_v2`** ($`B=150\text{ mm}`$) | `53.95` | `19.01°` | **`17.09°`** | `1.329` | `40.64` | `10.42` | `0.20 -> 1.00` | **`-9.23°` walled delay** vs Run 3B; `VALID_STRICT` |

---

## 4. Step 4 & Step 5: Paired Convex Chute DEM Suite vs. Frozen Blind v2

All four production runs executed cleanly (`0` dangerous builds across `159,000` combined timesteps) and were post-processed with reproducible, objective radial/angular binning (`1.5°` angular bins, `2 mm` radial sub-bins, `26` steady snapshots for Runs 0/3A/3B over steps `26,250–45,000`, and `8` full-chute steady snapshots over steps `16,500–21,750` plus `12` mid-arc snapshots over `13,500–21,750` for Run 3C).

### 4.1 Master Quantitative Comparison Table (`step5_validation_metrics.json`)

| Metric | **Run 0 (Baseline)** | **Run 3A (General)** | **Run 3B (Delam.)** | **Run 3C (Walled 150 mm)** |
| :--- | :---: | :---: | :---: | :---: |
| **Wall-Clock Time / Dangerous Builds** | `10.64 min` / `0` | `14.55 min` / `0` | `14.50 min` / `0` | `16.57 min` / `0` |
| **Steady Mass Flux $`q_m`$ [kg/(m·s)]** (Theory `110.4`) | `112.81 ± 0.26` (`CV 0.23%`) | `111.27 ± 3.06` (`CV 2.75%`) | `110.97 ± 3.63` (`CV 3.27%`) | `107.32 ± 11.47` (`CV 10.7%`) |
| **Active Wall Contacts $`c_{\text{ncon}}`$ / Tensile $`c_{\text{ntens}}`$** | `445–465` / `~5` | `162–259` / `45–86` | **`607–643` / `179–226`** | **`2,283–2,541` / `793–855`** |
| **Frozen Blind v2 $`\theta_{\text{lo}}`$ [deg]** | **`39.51°`** | **`24.07°`** (Const-$`h`$: `26.87°`) | **`26.32°`** (No-Delam: `20.19°`) | **`17.09°`** |
| **DEM Force LO (Ensemble $`\bar{\sigma}_{w,b}\lt10\text{ Pa}`$)** | **`37.70°`** (`-1.8°` vs v2) | **`24.53°`** (`+0.5°` vs v2) | **`19.99°`** (residue tail) | **`14.15°`** (`-2.9°` vs v2) |
| **DEM Force LO (Per-Snapshot Mean ± SD)** | **`37.65 ± 0.69°`** | `38.77 ± 8.82°` (chunk gaps) | **`25.64 ± 12.37°`** | **`20.45 ± 5.54°`** |
| **DEM Contact LO (Ensemble $`n_c \lt 2`$/40 mm)** | **`36.03°`** | `29.75°` | `15.32°` (residue carpet) | `13.94°` |
| **DEM Bulk Gap LO (`> 1.0 d_90 = 3.9 mm`)** | `22.82 ± 0.27°` (2D ballistic: `23.36°`) | **`34.69 ± 4.82°`** (brittle peel) | **`28.15 ± 4.44°`** (`+1.8°` vs v2) | **`20.86 ± 4.48°`** (`+3.8°` vs v2) |
| **DEM Bulk COM Departure (`> 1.0 d_90`)** | `22.73 ± 0.57°` | `38.94 ± 6.65°` | `28.49 ± 3.75°` | `20.82 ± 4.40°` |
| **Min Ensemble Wall Normal Stress $`\bar{\sigma}_{w,b}`$ [Pa]** | `0.00` | `-1.93` (vs `-143.2` v2) | `-4.87` (vs `-54.0` v2) | `0.00` (vs `-54.0` v2) |
| **Attached Slip Ratio $`K_c = v_{\text{wall}}/v_{\text{mean}}`$** | **`0.916`** (plug) | **`0.944`** (plug) | **`0.931`** (plug) | **`0.954`** (plug) |
| **Attached Core Dilation $`\Delta\rho/\rho_0`$ (Max / Mean)** | **`-21.9%`** / `-10.9%` (**FAIL**) | **`-18.2%`** / `-8.7%` (**FAIL**) | **`-18.5%`** / `-8.0%` (**FAIL**) | **`-42.6%`** / `-5.9%` (**FAIL**) |
| **Downstream Liner Residue Mass Fraction** | **`0.14%`** (`0.03 mm`, `0.0` con) | **`1.17%`** (`0.31 mm`, `0.4` con) | **`4.23%`** (`1.21 mm`, `3.1` con) | **`8.94%`** (`0.62 mm`, `6.7` con) |

![Path 3 Blind 3D DEM Validation vs. Frozen v2 Predictions](fig7_dem_vs_v2_convex_validation.png)

![Step 4 Steady-State 3D DEM Particle Snapshots](fig8_dem_delamination_snapshots.png)

### 4.2 Detailed Findings by Run

#### Run 0 — Zero-Adhesion Baseline (`PASS`)
- Validates both the corrected Roberts Eq. (21)/(22) continuum model and our 3D DEM convex-chute rig itself.
- Bottom-wall normal stress $`\sigma_{w,b}(\theta)`$ falls linearly along v2's curve from `~400 Pa` at `55°` to zero at **`37.70°`** (`37.65 ± 0.69°` per snapshot; `36.03°` contact drop), matching blind v2 (**`39.51°`**) within **`1.8°`** (`fig7` Panels c–d).
- The `14.8°` angular lag between Force LO (`37.7°`) and Bulk Gap LO (`22.82 ± 0.27°`) is **not** a discrepancy — it is exact Newtonian tangent separation. Integrating the exact 2D free-flight projectile equations $`(x(t), z(t))`$ launched tangentially at $`\theta_0 = 37.70^\circ`$ with bottom-layer velocity $`v_{\text{wall}} = 1.75\text{ m/s}`$ yields a `3.9 mm` (`1.0 d_90`) radial clearance at **`23.36°`**, agreeing with DEM Gap LO (`22.82°`) to **`0.54°`** (`fig7` Panel d).
- **Crucial continuum surprise even at zero adhesion (`fig7` Panel b):** Core density dilates from `2057` to `1607 kg/m^3` (**`-21.9%`**) strictly before Force LO (`57° -> 39°`), violating v2's `< 10%` density guardrail. Consequently, the accelerating sheet only thins from `43.5 mm` to `39.1 mm` instead of v2's incompressible `45.0 -> 30.6 mm` — while conserving mass flux $`q_m = \bar{\rho} h v`$ to `0.23%` CV!

#### Run 3A — General Case (`PARTIAL` — Discovery of Cohesive Flexural Slab Cracking)
- Blind v2 assumed a ductile continuum sheet smoothly conforming to `R = 0.50 m`, thinning to `30.4 mm`, and developing `-143.2 Pa` of wall tensile clinging to hold attachment down to **`24.07°`** (`-2.80°` past constant-$`h`$ `26.87°`).
- **What 3D DEM actually revealed (`fig8` Panel b):** Set 3A's high bulk cohesion ($`\sigma_{t,\text{int}} = 364.6\text{ Pa}, c_{\text{peak}} = 527.5\text{ Pa}`$) turned the `45 mm` thick stream into a stiff brittle cake. Bending this slab onto $`R = 0.50\text{ m}`$ ($`h_0/R = 0.09`$) imposes an outer-fiber extensional bending strain of:

$$
\varepsilon_{\text{bend}} \approx \frac{h_0}{2 R} = 4.5\% \gg \varepsilon_{\text{frac,JKR}} \sim 0.5\text{–}1.5\%.
$$

Consequently, tension cracks nucleated from the top free surface right after entry (`56°–48°`), cleaving the sheet into discrete rigid chunks of length $`L_{\text{chunk}} \approx 70\text{–}100\text{ mm}`$ (`fig8` Panel b).

- **Chordal Peeling Killed Short-Range JKR Tension:** A rigid chunk of length $`L_{\text{chunk}} = 85\text{ mm}`$ sitting on a cylinder of radius $`R = 0.50\text{ m}`$ has a chord-to-arc sagitta mismatch of:

$$
\delta_{\text{chord}} = \frac{L_{\text{chunk}}^2}{8 R} \approx 1.8\text{ mm} \gg \delta_{\text{JKR,pull}} \approx 6\ \mu\text{m}.
$$

Because JKR solid-surface bonds snap over microns, rigid chunks cannot simultaneously keep their entire footprint bonded to the convex liner — they rock on narrow contact bands (`c_ncon = 162–259`, **less than half** of Run 0's `445–465`!). Thus:

- Ensemble Force LO (`24.53°`) and Contact LO (`29.75°`) were still delayed past Run 0 (`37.70°`), mainly because adhesive shear drag $`\tau_{\text{ad}}`$ braked velocity (`1.53` vs. `1.86 m/s` at `38.75°`), and the detached chunks left a clean liner (`1.17%` residue, `0.31 mm`).
- **However**, bulk Gap LO (`34.69 ± 4.82°`) peeled off `10.6°` *earlier* than blind v2 (`24.07°`) and `7.8°` earlier than constant-$`h`$ (`26.87°`), wall normal tension averaged only `-1.93 Pa` (never approaching `-143 Pa`), and `-18.2%` dilation prevented confirming v2's `-2.8°` thinning bonus.

#### Run 3B — Scott's Special Case / Internal Delamination (`PARTIAL`)
- Because Set 3B has much lower bulk tensile strength ($`\sigma_{t,\text{int}} = 53.95\text{ Pa} \lt \sigma_o = 184.0\text{ Pa}`$), the sheet yielded plastically around `R = 0.50 m` instead of snapping into rigid slabs — maintaining **`607–643` wall contacts** (`3x` Run 3A) and **`179–226` active tensile wall contacts** (the continuous bright-red carpet in `fig8` Panel c).
- **Velocity Prediction:** Mean velocity $`v(\theta)`$ tracks frozen blind v2 to within **`0.02–0.05 m/s`** across the entire attached arc (`60° -> 26°`, `fig7` Panel a).
- **Delamination Snap-Back vs. Undelaminated $`\sigma_o`$:** Bulk separation occurs at **`28.15 ± 4.44°`** (Gap LO; `28.49 ± 3.75°` COM LO; `25.64 ± 12.37°` per-snapshot Force LO), agreeing with blind v2 (**`26.32°`**) within **`1.8°`** and snapping **`+7.96°` earlier** than the undelaminated $`\sigma_o = 184\text{ Pa}`$ prediction (**`20.19°`**).
- **Sticky Residue Layer Confirmed (`fig8` Panel c):** Downstream of bulk detachment (`10°–24°`), **`4.23%`** of total stream mass (`2.51 kg/m^2`, **`1.21 mm`** equivalent thickness, `3.1` wall contacts/bin persisting past `15.3°`) remains bonded to the convex liner — **`3.6x` higher than Run 3A (`1.17%`)** and **`30x` higher than Run 0 (`0.14%`)**. Torn internal tendrils and a clinging red-dotted bottom carpet are unmistakable in `fig8` Panel c.
- **Unfiltered Caveats:** (1) Ensemble-averaged $`\bar{\sigma}_{w,b}`$ reached only `-4.87 Pa` (never `-54 Pa`) because local compressive impacts from detaching slabs overlapped concurrent tensile bonds in the spatial bin average, while the clinging residue monolayer kept ensemble Force LO (`19.99°`) and Contact LO (`15.32°`) active well below bulk detachment; and (2) Run 3B bulk Gap LO (`28.15°`) was later than Run 3A (`34.69°`) due to Run 3A's unmodeled brittle flexural peeling.

#### Run 3C — Optional Compact Adhesive-Walled Chute (`B = 150 mm, Lambda_0 = 0.30, Set 3B`)
![Optional Run 3C Compact Adhesive-Walled Chute](fig9_dem_run3C_sidewall_accretion.png)

- **Walled Lift-Off Delay Confirmed:** Adding adhesive side walls (`y = 0` and `y = 150 mm`, exact same `FixWallGranRegion` kernel) shifted lift-off downward relative to periodic Run 3B by **`-5.84°`** (Ensemble Force LO: `19.99° -> 14.15°`, vs. blind v2 `17.09°`) and **`-7.29°`** (Bulk Gap LO: `28.15° -> 20.86 ± 4.48°`), qualitatively reproducing v2's **`-9.23°`** walled delay while increasing downstream floor residue to **`8.94%`** (`6.7` contacts/bin).
- **Top-Down Side-Wall Drag Signal vs. Stagnant Accretion Crust (`fig9` Panels a–b):**
  - On the lower arc (`24°–36°`, where v2 predicts $`z_{\text{crit}}/h \approx 0.25\text{–}0.75`$), the side-wall-to-center velocity ratio $`v_{\text{sw}}(z)/v_{\text{center}}(z)`$ drops **monotonically from bottom floor (`0.994`) to top free surface (`0.970`)** — matching the exact top-down direction of v2's Scott side-wall mechanism!
  - Furthermore, right along the unconfined top corners of both side walls (`n > 46 mm`, dark purple horns in `fig9` Panel a), cohesive particles sheared off the free surface and stuck to the side walls at **`v_t = 0.245 m/s`** (step `21,750`), slowing further to **`0.132 m/s`** at step `24,000` (incipient top-edge wall accretion ridges).
  - **Honest Null / Rig Caveat (`fig9` Panel c):** Inside the main stream (`n <= 44.5 mm`), **no stagnant accretion crust formed** (`stagnant_frac(vt < 0.25) = 0.000`, plug ratio `K_c = 0.954`). Direct diagnostics revealed a clear boundary-condition effect: because v2 predicts the walled chute decelerates on the upper arc (`1.20 -> 0.92 m/s`, thickening `45 -> 58.6 mm`), our rigid kinematic feeding belt (`v_0 = 1.20 m/s` for $`s \lt -2\text{ mm}`$) pushed the laterally confined cohesive slab like a piston, holding `mid_vt = 1.224 m/s` flat and driving passive lateral wall stress $`\sigma_{w,s}`$ to `300–1060 Pa` (`> 2x` hydrostatic $`K_v\sigma_{w,b}`$). The instant the ribbon tail cleared the belt (`step 21,750 -> 24,000`), `mid_vt` immediately decelerated from `1.224` to `1.118 m/s` (`-2.94 m/s^2`) and side-wall contact velocity fell to `0.946 m/s` (`0.822 v_center`). Testing full stagnant side-wall crust growth therefore requires a pressure-free gravity hopper feed over multi-second timescales.

---

## 5. Engineering Root-Cause Analysis & Concrete Upgrades for Continuum Model v3

Path 3 DEM falsified/constrained two silent assumptions inside v2, yielding **two concrete, quantitative upgrades** for a future v3 continuum model:

1. **Compressible / Dilatant Continuity Closure (Replacing Incompressible $`\rho \equiv \text{const}`$):**
   - **Finding:** Even in cohesionless Run 0, extensional acceleration plus falling normal stress caused **`-21.9%`** core density dilation prior to Force LO (`-18.2%` to `-18.5%` in Runs 3A/3B), systematically violating v2's `< 10%` guardrail. Mass continuity $`\rho(\theta)\,h(\theta)\,v(\theta) = q_m`$ held rigorously (`CV = 0.23%–3.27%`), but thinning was shared roughly 50/50 between $`\rho`$ dropping and $`h`$ dropping.
   - **v3 Fix:** Introduce a simple pressure- and inertial-number-dependent bulk density closure $`\rho(\sigma_{w,b}, I) = \rho_0 / [1 + a_I I + a_\sigma \max(0, 1 - \sigma_{w,b}/\sigma_{\text{ref}})]`$ inside continuity $`h = Q_m/(\rho B v)`$. Because $`\rho h = Q_m/(B v)`$ is **invariant** to $`\rho`$ in the bottom normal stress term $`\rho h (g\sin\theta - v^2/R)`$, this explains *why* v2's velocity $`v(\theta)`$ and lift-off angle $`\theta_{\text{lo}}`$ remained remarkably accurate (`1.8°` on Runs 0 & 3B) even while $`h(\theta)`$ was underpredicted by `~8 mm`! However, for wetted-perimeter side-wall drag (`2 h / B`) and continuum margin `h / d_90`, accounting for dilation is essential.
2. **Cohesive Flexural-Cracking & Chordal-Peel Guardrail (Tightening `h/R <= 0.10` for Brittle Cakes):**
   - **Finding:** `h_0/R <= 0.10` works for cohesionless/plastic streams (Runs 0 & 3B), but **fails** for strongly cohesive brittle cakes (Run 3A) when outer-fiber bending strain $`\varepsilon_{\text{bend}} = h_0/(2R)`$ exceeds bulk tensile fracture strain $`\varepsilon_{\text{frac}}`$ and chunk sagitta $`\delta_{\text{chord}} = L_{\text{chunk}}^2/(8R)`$ exceeds the adhesion interaction range $`\delta_{\text{adh}}`$.
   - **v3 Fix:** Add a dimensionless **flexural-ductility guardrail** alongside $`h/R \le 0.10`$: continuum tensile clinging $`-\sigma_o`$ is only realizable on convex arcs when either (a) $`h_0/(2R) \le \varepsilon_{\text{frac}}`$ (smooth curvature, e.g. industrial $`h_0/R = 0.03 \implies 1.5\%`$ strain vs. desktop $`0.09 \implies 4.5\%`$), or (b) adhesion is mediated by compliant/longer-range capillary liquid bridges ($`\delta_{\text{bridge}} \sim 0.1\text{–}0.5\text{ mm}`$, Carr 2019 wet iron ore) rather than micron-range dry JKR solid contacts ($`\delta_{\text{JKR}} \sim 6\ \mu\text{m}`$). For brittle dry cakes violating this bound, v3 should cap effective wall tensile clinging to zero ($`\sigma_{\text{lo,eff}} \to 0`$) while retaining shear adhesion $`\tau_{\text{ad}}`$ in the compressive zone.

---

## 6. Unfiltered Final Scorecard (PASS / PARTIAL / FALSIFIED)

| # | Path 1 v2 Headline Claim | Unfiltered Verdict | Quantitative Evidence from Blind 3D DEM |
| :-: | :--- | :---: | :--- |
| **1** | **Corrected Roberts Eq. (21)/(22) Zero-Adhesion Baseline (`Run 0`)** | **`PASS`** | Blind v2 $`\theta_{\text{lo}} = 39.51^\circ`$ vs. DEM Force LO **`37.65 ± 0.69°`** (`37.70°` ensemble; `1.8°` error; Contact LO `36.03°`). $`v(\theta)`$ and $`\sigma_{w,b}(\theta)`$ track v2 closely; $`q_m`$ CV = `0.23%`; Gap LO `22.82 ± 0.27°` matches exact 2D tangent projectile (`23.36°`) to `0.54°`; liner residue `0.14%`. |
| **2** | **Continuity-Thinning Adhesive Lift-Off Delay (`Run 3A` vs. `Run 0` & Const-$`h`$)** | **`PARTIAL`** | **Confirmed:** Ensemble Force LO (`24.53°`, Contact LO `29.75°`) delays past Run 0 (`37.70°`) with clean interface detachment (`1.17%` residue, `0.31 mm`). **Falsified at `h_0/R=0.09`:** Strong bulk cohesion (`365 Pa`) caused brittle flexural slab cracking (`70–100 mm` chunks) & JKR chordal peeling (`c_ncon` halved, $`\min\bar{\sigma}_{w,b} = -1.93\text{ Pa}`$ vs `-143 Pa`), making bulk Gap LO peel prematurely at **`34.69 ± 4.82°`** (earlier than both blind v2 `24.07°` and Const-$`h`$ `26.87°`); `-18.2%` dilation prevented confirming the `-2.8°` thinning bonus. |
| **3** | **Internal Tensile Delamination Snap-Back & Sticky Residue Layer (`Run 3B` vs. Undelaminated $`\sigma_o`$ & `Run 3A`)** | **`PARTIAL`** | **Strongly Confirmed:** Blind $`v(\theta)`$ matches within `0.02–0.05 m/s`; bulk Gap LO **`28.15 ± 4.44°`** (per-snap Force LO `25.64 ± 12.37°`) matches blind v2 (**`26.32°`**) within `1.8°` and snaps **`+8.0°` earlier** than undelaminated $`\sigma_o`$ (`20.19°`); sticky liner residue confirmed at **`4.23%`** (`1.21 mm`, `3.1` contacts/bin — **`3.6x` Run 3A**, **`30x` Run 0**, rising to `8.94%` in Run 3C). **Caveats:** Bin-averaged $`\bar{\sigma}_{w,b}`$ peaked at `-4.87 Pa` (impact masking), clinging residue pulled ensemble Force LO to `19.99°`, and Run 3B detached later than fractured Run 3A (`28.1°` vs. `34.7°`). |
| **4** | **Continuum Assumptions (Dilation `< 10%`, Plug vs. Shear `K_c`, WYL Curvature, & Side-Wall `z_crit/h` Accretion)** | **`PARTIAL`** *(Constant-$`\rho`$ `< 10%`: **`FALSIFIED`**)* | **FALSIFIED:** Attached-arc density dilation is **`-21.9%`** (Run 0), **`-18.2%`** (Run 3A), **`-18.5%`** (Run 3B) — systematically breaching `< 10%`. **PASS:** Plug-dominated flow (`K_c = 0.916–0.954`) and curved Warren-Spring WYL ($`n_{\text{eff}} = 2.79, 3.66`$, refuting v1 $`n=1`$). **PARTIAL (Run 3C `B=150 mm`):** Walled LO delayed `-5.8°` (Force `14.15°`) / `-7.3°` (Gap `20.86°`) vs. Run 3B, lower-arc $`v_{\text{sw}}/v_{\text{center}}`$ tapered monotonically top-down (`0.994 -> 0.970`), and slow (`0.13–0.25 m/s`) adhered ridges formed at top corners; however, `0%` stagnant bulk crust formed inside `n <= 44.5 mm` and rigid-belt axial compression masked upper-arc deceleration until tail release. |

---

## 7. Artifact Inventory & Reproducibility

All scripts, LAMMPS input decks, logs, CSVs, JSONs, and verified figures are saved in `./02_dem_validation_R050/`:

- **Scripts:**
  - `step3_virtual_calibration.py` — Parallel LAMMPS WYL, rigid/free-lift wall pull-off, peak/steady IYL, and RVE bulk uniaxial tensile calibration suite.
  - `step3_freeze_predictions.py` — Generates frozen blind v2 continuum trajectories (`step3_blind_v2_predictions.csv`) and `fig6_dem_calibration_wyl_iyl.png`.
  - `step4_chute_suite.py` — Zero-compression scraped unit-tile builder, seamless tangent ribbon generator, runtime benchmark gate, and parallel convex chute runner (`benchmark`, `production_primary`, `production_3C`).
  - `step5_postprocess.py` — Objective snapshot/ensemble binning, exact 2D ballistic check, Run 3C side-wall stress/velocity profiler, and figure generator (`fig7`, `fig8`, `fig9`).
- **Frozen Data & Metrics:**
  - `step3_calibration/final_micro_params.json` & `step3_calibration/frozen_calibration_results.json`
  - `step3_blind_v2_predictions.csv` & `step3_blind_v2_summary.json`
  - `step4_chutes/{Run0_Baseline, Run3A_General, Run3B_Delam, Run3C_Walled}/in.*`, `ribbon_*.data`, `log.*`, `dump_*.lammpstrj`
  - `step5_dem_profiles.csv` & `step5_validation_metrics.json`
- **Verified Publication Figures:**
  - `fig6_dem_calibration_wyl_iyl.png`
  - `fig7_dem_vs_v2_convex_validation.png`
  - `fig8_dem_delamination_snapshots.png`
  - `fig9_dem_run3C_sidewall_accretion.png`
- **Report:** `Path3_DEM_Validation_Report.md`

Re-run Step 5 post-processing and regenerate all chute validation CSVs/figures via:
```powershell
uv run --with numpy --with pandas --with matplotlib python step5_postprocess.py
```
