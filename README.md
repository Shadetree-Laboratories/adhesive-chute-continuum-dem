# Adhesive-Chute Continuum Dynamics & Blind 3D DEM Validation

**An outsider, AI-assisted bulk-solids research study — from symbolic errata discovery and adversarial self-auditing to blind 3D LAMMPS validation across two chute curvatures (`R = 0.50 m` and `R = 1.50 m`).**

---

## Project Origin (The Unfiltered Story)

This repository is the complete, unvarnished record of an experiment by an outsider with **zero formal background in bulk-solids engineering**, testing how far AI-assisted scientific research can go when held to strict verification gates:

1. **Symbolic & numerical verification** (`SymPy` exact residuals + dual `SciPy DOP853`/`Radau` cross-checks) instead of trusting algebra on paper.
2. **Adversarial clean-session red-teaming** — spinning up an independent skeptical audit (`RedTeam_Audit_Report.md`) to tear apart our own v1 model, then preserving the failed v1 claims alongside the patched v2 model rather than hiding the mistakes.
3. **Full-text prior-art verification** — auditing 282 OpenAlex works and reading the full texts of the key Newcastle/TUNRA theses and papers rather than guessing from abstracts.
4. **Strictly blind 3D particle simulation** (`LAMMPS GRANULAR` Hertz–Mindlin–JKR + Mindlin tangential + SDS rolling resistance) — calibrating micro-contact parameters in virtual shear/tensile cells, freezing all continuum predictions to CSV/JSON *before* running a single chute simulation, and accepting every `PASS`, `PARTIAL`, and `FALSIFIED` verdict reality returned.

---

## Headline Verified Results

### 1. Roberts (Beltcon 11) Eq. (21) Convex-Chute Sign Error & Errata Audit
- First-principles verification of Roberts (2001) uncovered a previously unaudited sign error in the governing convex-chute ODE **Eq. (21)** (`+dv/dθ` instead of `-dv/dθ` despite `ds = -R dθ`), which inverts frictionless gravity (`v² = v₀² - 2gR(1 - sin θ)` instead of `+2gR(1 - sin θ)`) and predicts downhill stalling on convex arcs.
- Quantified six additional errata in Roberts (2001): **Eq. (19)** (imaginary velocities in the inverted hood), **Eq. (26)** (`+85.8%` IC error), **Eq. (36)** (`+253.7%` belt acceleration length error), **Eq. (37)** (`1000×` wear unit error, `mm` vs. `µm`), **Eqs. (47)–(48)** (`+38.8%` / `-32.2%` curvature radius error on inclined belts), and **Fig. 16** (`0.5×` wear-number scaling mismatch).
- Full-text audits confirm Eq. (21)'s convex ODE is absent/uncorrected in Ilic (2013), Ilic, Roberts & Wheeler (2019), and Carr (2019).

### 2. Continuity-Coupled Wetted-Perimeter Adhesive ODEs & Scott-Capped Stability Maps (v1 → Red-Team → v2)
- Restoring the two-parameter adhesive wall yield locus `τ_w(σ_w) = τ_ad + μ σ_w` consistently across the chute bottom (`B`) and both side walls (`2h`) produces a **hydraulic-radius adhesion term** `τ_ad / (ρ R_H) = τ_ad/(ρ h) + 2 τ_ad/(ρ B)` (with **no** `1/2` hydrostatic factor on side-wall adhesion).
- Coupling with exact mass continuity `h = Q_m / (ρ B v)` yields:
  - an exact implicit straight-chute trajectory `s(v)` with a finite terminal speed `v_∞`, unstable stall root `v_stall`, and a `Q_m`-invariant saddle-node plugging fold;
  - a continuity-thinning convex lift-off quadratic `v_lo(θ) = (σ_lo,eff B R)/(2 Q_m) + √[((σ_lo,eff B R)/(2 Q_m))² + R g sin θ]`; and
  - unified dimensionless `(α, Ad)` and `(Fr_R, Ad)` 4-regime stability maps separating Clean Sliding, Scott's Special Case (internal-shear accretion), Plugging/Deceleration, and Tensile Clinging / Ballistic Lift-Off.
- **Honest `v1 → Red-Team → v2` audit trail:** An adversarial clean-session audit (`01_continuum_v1_v2/RedTeam_Audit_Report.md`) halted v1 before DEM by exposing **six severe flaws (F1–F6)**:
  - **F1:** Over-attributing 100% of Schulze Fig. 8.5's single-stress `5 kPa` friction rise to `τ_ad` (Schulze Fig. 8.10 shows empirical `f_ad = 23.5%–40.6%`) plus an undisclosed UHMW-PE `1%` interpolation.
  - **F2:** Integrating uncapped wall drag (`τ_w > τ_int`) inside Scott's Special Case and double-counting EYL slope `tan(55°)` with IYL cohesion `c > 0` (`2.99×` error in `σ_crit`; enforcing Scott capping shifts the plugging fold `Ad_B*` up by `1.28×–3.31×`).
  - **F3:** Signed `Fr_R` contradiction in the v1 memo and `27.4%` misclassified plugging cells inside Zone II of `fig3`.
  - **F4:** Linear tensile extrapolation `σ_o = τ_ad/μ` overpredicting pull-off by `~2×` (`10°–18°` lift-off bias) and omitting internal tensile delamination `σ_t,int < σ_o`.
  - **F5:** Unflagged continuum breakdown (`h/d_90 < 5`, Janssen arching `h/B > 0.40`).
  - **F6:** A front-matter-only Carr (2019) PDF on disk (subsequently replaced with the complete 305-page thesis).
- **Continuum v2** (`01_continuum_v1_v2/Path1_v2_Refined_Memo.md`) closed F1–F6 with exact piecewise bottom + side-wall Scott capping, true IYL/EYL separation, `C¹`-smooth parabolic Warren–Spring tensile shear (`σ_o = τ_ad/(2μ)`, validated within **`0.0%–1.8%`** of Carr 2019's directly measured Wall Adhesion Tester `σ_WA` on three of four iron-ore series), automated continuum guardrails, and zero misclassified cells in `fig3_v2`:

![Continuum v2 Scott-Capped 4-Regime Stability Maps](01_continuum_v1_v2/fig3_v2_stability_regime_maps.png)
*Figure 3 (v2): Rebuilt Scott-capped 4-regime stability maps (`01_continuum_v1_v2/fig3_v2_stability_regime_maps.png`) with true IYL (`φ_i = 40°`), exact `τ_eff = min(τ_w, τ_int)`, unsigned `Fr_R ≥ 0`, zero misclassified cells, and shaded valid continuum window (`h/B ≤ 0.40`).*

### 3. Prior-Art Audit (Full-Text Verification)
- OpenAlex citation-graph audit (`282` unique works; `113` bulk-solids/chute works) plus direct full-text inspection of **Ilic (2013, 304 pp.)**, **Ilic, Roberts & Wheeler (2019)**, and **Carr (2019, 305 pp.)** confirms a sharp post-2001 split: continuum curved-chute ODEs remained pure-Coulomb (`τ_ad = σ_o = 0`), while adhesive research moved straight to experimental shear testing and DEM.
- **Proper attribution:** Carr (2019, Ch. 3 Eqs. 3.8 & 3.22; Ch. 4 Sect. 4.3.1.1 Case C) is explicitly credited as constitutive precedent for parabolic WYL tension and `σ_WA > σ_IPA` internal delamination on constant-speed rotating head pulleys, while our stationary continuity-thinning convex-chute ODEs, wetted-perimeter hydraulic-radius formulation, Scott-capped side-wall relief identity, and `(α, Ad)` / `(Fr_R, Ad)` stability maps are distinct.

### 4. Blind 3D LAMMPS Validation (`R = 0.50 m` & `R = 1.50 m`) and Continuum v3 Closure
- Using frozen micro-parameters (`ρ_p = 3600 kg/m³`, polydisperse spheres `d ∈ [3.0, 4.0] mm`, `Δt = 0.103 t_Rayleigh`, zero post-hoc re-calibration) calibrated in virtual LAMMPS WYL, pull-off, IYL, and triply-periodic RVE tensile rigs, we ran strictly blind 3D convex-chute suites at **`R = 0.50 m`** (`h_0/R = 0.090`) and **`R = 1.50 m`** (`h_0/R = 0.030`, exact Froude match `Fr_R0 = 0.2936`):
  - **What DEM validated:** Zero-adhesion Roberts baseline (`+0.34°–0.61°` Ballistic COM error, `1.0%` velocity RMSE at `R = 1.50 m`); plug-dominated flow (`K_c = 0.916–0.954`); strong Warren–Spring WYL curvature (`n_eff = 2.79, 3.66`, refuting v1 linear `n = 1`); and Scott internal delamination snap-back on `Run 3B` (`-0.3°` to `-1.5°` error vs. blind `26.32°`, detaching `+5.4°` to `+9.0°` earlier than undelaminated `σ_o` at `20.19°` while leaving a persistent wall-glued residue carpet of `1.7%–4.2%` stream mass).
  - **What DEM falsified (driving Continuum v3):**
    1. *Incompressible `< 10%` density guardrail (`FALSIFIED`):* Rapid convex unloading produced **`-18%` to `-22%` Froude-scale-invariant core dilation** (`-21.9%` at `R = 0.50 m`, `-21.3%` at `R = 1.50 m` in `Run 0`). Fitting a 2-parameter power-law pressure-dilation closure **strictly to cohesionless `Run 0` at `R = 0.50 m`** (`ρ = ρ_0 / [1 + 0.310 u^1.367]`, `R² = 0.9987`) blindly cut `R = 1.50 m` thickness RMSE **`13.8×`** on `Run 0` (`5.64 → 0.41 mm`), **`2.25×`** on `Run 3B` (`4.72 → 2.10 mm`), and eliminated v2's spurious `h_min/d_90 < 10` thinning artifact.
    2. *Dry short-range JKR ductile tensile clinging (`FALSIFIED` for stiff cakes):* Even at industrial curvature `h_0/R = 0.030` (`R = 1.50 m`), `Run 3A` recovered full upper-arc compressive drag (`v` RMSE = **`0.71%`**) yet breached v3's pre-registered **RVE flexural-ductility & chordal-peel guardrail** (`ε_bend = 1.50% > ε_50 = 1.21%`, `Π_peel = 250–473 ≫ 1`), cleaving into `124 mm` slabs and peeling cleanly right at **blind v3's chordal-peel cutoff (`30.21°` vs. DEM `28.91°` Force LO / `29.19°` Contact LO)** with zero `-143 Pa` tensile zone (`min σ_wb = -0.60 Pa`). By contrast, compliant `Run 3B_R150` (`Π_bend,50 = 0.45 ≤ 1`) wrapped plastically and clung past `σ_wb = 0` (`Δr = -1.93 mm` inward pull) until Scott delamination at `24.8°–25.6°`.
- **Closure:** Continuum v3 achieves **`≤ 1.5%` velocity error**, **`≤ 2.1 mm` thickness error**, and **`≤ 2.5°` lift-off error** across active physical regimes, bounded by **six explicit, DEM-verified validity boundaries** (`03_dem_curvature_and_v3_R150/Path3b_Final_Closure_Report.md`).

![Controlled Curvature Comparison: R = 0.50 m vs. R = 1.50 m](03_dem_curvature_and_v3_R150/fig11_R050_vs_R150_curvature_control.png)
*Figure 11: Controlled curvature comparison (`R = 0.50 m` vs. `R = 1.50 m` at identical `Fr_R0 = 0.2936`), showing exact Froude velocity collapse (`Run 3A_R150` recovering `0.71%` RMSE), blind v3 dilatant thickness prediction, and the master cross-curvature lift-off scorecard (`03_dem_curvature_and_v3_R150/fig11_R050_vs_R150_curvature_control.png`).*

![Steady-State 3D DEM Snapshots at R = 1.50 m](03_dem_curvature_and_v3_R150/fig12_R150_snapshots_cracking_vs_clinging.png)
*Figure 12: Steady-state 3D DEM snapshots at `R = 1.50 m` (`h_0/R = 0.030`, `58,220` spheres; red dots = active tensile wall contacts): smooth tangent separation in `Run 0`, diagonal flexural V-cracking (`L_chunk = 124 mm`) + clean chordal peel at `~30°` in brittle `Run 3A`, and ductile wrapping + sticky floor delamination carpet in `Run 3B` (`03_dem_curvature_and_v3_R150/fig12_R150_snapshots_cracking_vs_clinging.png`).*

---

## Repository Layout

```text
adhesive-chute-continuum-dem/
├── 01_continuum_v1_v2/            # Roberts errata audit, v1 continuum ODEs, OpenAlex audit, Red-Team audit, and patched v2 solver
│   ├── Path1_Adhesive_Chute_Derivation_Memo.md
│   ├── RedTeam_Audit_Report.md
│   ├── Path1_v2_Refined_Memo.md
│   ├── step1_baseline_errata_verification.py
│   ├── step2_adhesive_chute_model.py
│   ├── step3_prior_art_audit.py
│   ├── step4_redteam_audit.py
│   ├── step2_v2_refined_model.py
│   ├── fig1–fig5 & fig2_v2–fig4_v2 (*.png)
│   └── *.csv, *.json
├── 02_dem_validation_R050/        # Virtual LAMMPS calibration, blind v2 handoff, R = 0.50 m 3D DEM decks/logs, and validation report
│   ├── Path3_DEM_Validation_Report.md
│   ├── step3_virtual_calibration.py
│   ├── step3_freeze_predictions.py
│   ├── step4_chute_suite.py
│   ├── step5_postprocess.py
│   ├── step1_smoke_test/          # Smoke-test LAMMPS decks & logs
│   ├── step3_calibration/         # Frozen micro-params, macro-calibration JSON, Set0/Set3A/Set3B decks & logs
│   ├── step4_chutes/              # R = 0.50 m production LAMMPS decks, logs, metadata, and unit tiles
│   ├── fig6–fig9 (*.png)
│   └── *.csv, *.json
├── 03_dem_curvature_and_v3_R150/  # Ballistic back-projection, Continuum v3 dilatant + guardrail model, R = 1.50 m DEM suite & closure report
│   ├── Path3b_Final_Closure_Report.md
│   ├── step1_ballistic_and_delam_detectors.py
│   ├── step2_v3_dilatant_model.py
│   ├── step3_r150_dem_suite.py
│   ├── step4_analyze_r150.py
│   ├── step4_generate_figures.py
│   ├── step3_chutes_R150/         # R = 1.50 m production LAMMPS decks, logs, metadata, and unit tile
│   ├── fig10–fig12 (*.png)
│   └── *.csv, *.json
├── data/
│   └── bulk_solid_flow_curated_dataset.csv   # 272 structured records extracted from 8 canonical bulk-solids references
├── LICENSE                        # MIT License
├── .gitignore
└── README.md
```

---

## Reproduction Instructions

### Prerequisites
- **Python 3.12+** with [`uv`](https://docs.astral.sh/uv/) (or standard `pip` with `numpy`, `scipy`, `pandas`, `matplotlib`, `sympy`).
- **LAMMPS** built with the `GRANULAR` package (tested on native 64-bit LAMMPS 30 Sep 2026 – Update 2) **only** if re-running the 3D DEM simulations. Ensure `lmp` is on `PATH` or set the `LAMMPS_EXE` environment variable to your LAMMPS executable path.

### 1. Reproduce Continuum v1, Red-Team Audit, v2 & v3 (CPU-Only, Seconds)
All analytical verification, figures (`fig1`–`fig5`, `fig2_v2`–`fig4_v2`, `fig6`), and Continuum v3 blind predictions run directly from the committed CSV/JSON/log artifacts without needing LAMMPS:

```bash
# Stage 1: Roberts errata audit, v1 continuum model, Red-Team audit, and refined v2 model
cd 01_continuum_v1_v2
uv run --with numpy --with scipy --with matplotlib --with sympy --with pandas python step1_baseline_errata_verification.py
uv run --with numpy --with scipy --with matplotlib --with sympy --with pandas python step2_adhesive_chute_model.py
uv run --with numpy --with scipy --with matplotlib --with sympy --with pandas python step4_redteam_audit.py
uv run --with numpy --with scipy --with matplotlib --with sympy --with pandas python step2_v2_refined_model.py

# Stage 2: Regenerate frozen blind v2 predictions for R = 0.50 m & calibration plot (fig6)
cd ../02_dem_validation_R050
uv run --with numpy --with scipy --with matplotlib --with sympy --with pandas python step3_freeze_predictions.py

# Stage 3: Regenerate Continuum v3 closure, RVE fracture guardrails, and blind R = 1.50 m predictions
cd ../03_dem_curvature_and_v3_R150
uv run --with numpy --with scipy --with matplotlib --with sympy --with pandas python step2_v3_dilatant_model.py
```

### 2. Regenerate 3D DEM Trajectories & Post-Processing (Requires LAMMPS `GRANULAR`)
> **Excluded Large Simulation Files:** To keep this repository lightweight, raw LAMMPS trajectory dumps (`*.lammpstrj`, `*.dump`, ~70–135 MB each), binary restarts (`*.restart`), and auto-generated initial particle ribbons (`ribbon_*.data`, ~4–7 MB each) are excluded via `.gitignore`. Running the suite scripts below automatically regenerates the unit tiles, `ribbon_*.data` coordinate files, and `dump_*.lammpstrj` trajectories from the committed frozen calibration parameters (`02_dem_validation_R050/step3_calibration/final_micro_params.json`).

```bash
# Optional: Re-run virtual shear-cell / pull-off / RVE calibration (regenerates frozen_calibration_results.json & *.restart)
cd 02_dem_validation_R050
uv run --with numpy python step3_virtual_calibration.py

# Regenerate R = 0.50 m ribbon_*.data and run 3D DEM chutes (Runs 0, 3A, 3B, and walled 3C)
uv run --with numpy python step4_chute_suite.py production_primary
uv run --with numpy python step4_chute_suite.py production_3C
uv run --with numpy --with pandas --with matplotlib python step5_postprocess.py

# Re-run R = 0.50 m ballistic back-projection & delamination detectors
cd ../03_dem_curvature_and_v3_R150
uv run --with numpy --with scipy --with pandas python step1_ballistic_and_delam_detectors.py

# Regenerate R = 1.50 m ribbon_*.data and run controlled industrial-curvature 3D DEM chutes (Runs 0, 3A, 3B)
uv run --with numpy python step3_r150_dem_suite.py production
uv run --with numpy --with scipy --with pandas python step4_analyze_r150.py
uv run --with numpy --with scipy --with pandas --with matplotlib python step4_generate_figures.py
```

---

## Bibliographic References

*Copyrighted textbooks, journal articles, and theses are **not** redistributed in this repository. All parameter values and equations are cited by page, table, or figure number to the original works below.*

1. **Roberts, A. W.** (2001). *Chute Design Considerations for Feeding and Transfer*. BELTCON 11 (International Materials Handling Conference), Johannesburg, South Africa, 24 pp.
2. **Roberts, A. W.** (2003). Chute performance and design for rapid flow conditions. *Chemical Engineering & Technology*, 26(2), 163–170. https://doi.org/10.1002/ceat.200390024
3. **Schulze, D.** (2021). *Powders and Bulk Solids: Behavior, Characterization, Storage and Flow* (2nd ed.; 1st ed. 2008). Springer Nature Switzerland AG. https://doi.org/10.1007/978-3-030-76720-4
4. **Ilic, D.** (2013). *Bulk Solid Interactions in Belt Conveying Systems*. PhD Thesis, The University of Newcastle, Australia. Handle: http://hdl.handle.net/1959.13/1036832
5. **Ilic, D., Roberts, A., & Wheeler, C.** (2019). Modelling bulk solid interactions in transfer chutes: Accelerated flow. *Chemical Engineering Science*, 209, 115197. https://doi.org/10.1016/j.ces.2019.115197
6. **Ilic, D., Roberts, A., Wheeler, C., & Katterfeld, A.** (2019). Modelling bulk solid interactions in transfer chutes: Shearing flow. *Powder Technology*, 354, 30–44. https://doi.org/10.1016/j.powtec.2019.05.058
7. **Carr, M. J.** (2019). *Identification, Characterisation and Modelling of Dynamic Adhesion for Optimised Transfer System Design*. PhD Thesis, The University of Newcastle, Australia.
8. **Carr, M. J., Roberts, A. W., & Wheeler, C. A.** (2019). Experimental evaluation of dynamic adhesion for wet and sticky bulk materials. *Advanced Powder Technology*, 30(10), 2110–2116. https://doi.org/10.1016/j.apt.2019.06.025
9. **Fang, Y., Chen, W., Plinke, P., Wheeler, C., & Roberts, A.** (2019). Experimental investigation of the wall adhesive tensile pull-off contact of moist iron ore. *Particuology*, 50, 67–75. https://doi.org/10.1016/j.partic.2019.06.001
10. **Jenike, A. W.** (1964; rev. 1970). *Storage and Flow of Solids*. Bulletin No. 123, Utah Engineering Experiment Station, University of Utah.
11. **Woodcock, C. R., & Mason, J. S.** (Eds.) (1987). *Bulk Solids Handling: An Introduction to the Practice and Technology*. Blackie & Son / Springer. https://doi.org/10.1007/978-1-4757-1358-9
12. **Nedderman, R. M.** (1992). *Statics and Kinematics of Granular Materials*. Cambridge University Press. https://doi.org/10.1017/CBO9780511600043
13. **Han, T.** (2011). Comparison of wall friction measurements by Jenike shear tester and ring shear tester. *KONA Powder and Particle Journal*, 29, 118–124. https://doi.org/10.14356/kona.2011014
14. **Simons, T. A. H., Weiler, R., Strege, S., Bensmann, S., Schilling, M., & Kwade, A.** (2015). A ring shear tester as calibration experiment for DEM simulations in agitated mixers — a sensitivity study. *Procedia Engineering*, 102, 741–748. https://doi.org/10.1016/j.proeng.2015.01.178
15. **Shi, H., Mohanty, R., Chakravarty, S., Cabiscol, R., Morgeneyer, M., Zetzener, H., Ooi, J. Y., Kwade, A., Luding, S., & Magnanimo, V.** (2018). Effect of particle size and cohesion on powder yielding and flow. *KONA Powder and Particle Journal*, 35, 226–250. https://doi.org/10.14356/kona.2018014

---

## License

This repository's original code, analysis scripts, figures, and technical reports are released under the [MIT License](LICENSE) (`Copyright (c) 2026 cbeam1998`).
