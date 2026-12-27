# Adhesive Transfer Chute Continuum Theory & Blind 3D DEM Validation

**Shadetree Laboratories** — *Independent, AI-assisted engineering studies with strict verification gates and zero lab budget.*

An outsider-directed, AI-enabled bulk-solids research study — built with **zero prior background in bulk-solids engineering** — testing how far these workflows can go when held to strict verification gates: exact symbolic verification (`SymPy`), dual numerical ODE cross-checks (`SciPy DOP853`/`Radau`), adversarial clean-session red-teaming, full-text prior-art auditing (`282` OpenAlex works + complete theses/papers), and strictly blind 3D particle simulation (`LAMMPS GRANULAR` JKR) across two chute curvatures ($`R = 0.50\text{ m}`$ and $`R = 1.50\text{ m}`$).

---

## Headline Verified Findings

| Stage | Core Discovery / Outcome | Key Quantitative Proof | Report |
| :--- | :--- | :--- | :--- |
| **1. Baseline & Errata** | Uncovered previously unaudited sign error in Roberts (Beltcon 11) convex-chute **Eq. (21)** (`+dv/dθ` vs. `-dv/dθ`) plus 6 additional errata | Inverts frictionless gravity; verified absent/uncorrected in Ilic (2013), Ilic et al. (2019), and Carr (2019) | [Path 1 Derivation Memo](01_continuum_v1_v2/Path1_Adhesive_Chute_Derivation_Memo.md) |
| **2. Red-Team Audit** | Clean-session adversarial review halted v1 before DEM by exposing **6 severe flaws (F1–F6)** | Caught over-extrapolated Schulze Fig. 8.5 (`100%` vs. empirical `23.5–40.6%` $`\tau_{\mathrm{ad}}`$), uncapped post-Scott drag (`1.28–3.31×` fold shift), and `27.4%` misclassified cells in `fig3` | [Red-Team Audit Report](01_continuum_v1_v2/RedTeam_Audit_Report.md) |
| **3. Continuum v2** | Patched F1–F6 with exact piecewise Scott capping, true IYL/EYL separation, $`C^1`$ parabolic Warren–Spring tensile shear, and full-text Carr (2019) closure | Parabolic $`\sigma_o = \tau_{\mathrm{ad}}/(2\mu)`$ matches Carr (2019) measured $`\sigma_{WA}`$ to **`0.0%–1.8%`** on 3/4 iron-ore series; `0` misclassified cells in `fig3_v2` | [Path 1 v2 Refined Memo](01_continuum_v1_v2/Path1_v2_Refined_Memo.md) |
| **4. Blind 3D DEM ($`R = 0.50\text{ m}`$)** | Strictly blind LAMMPS JKR validation ($`\rho_p = 3600\text{ kg/m}^3`$, frozen micro-parameters before chute runs) | Validated Roberts baseline (`1.8°`), plug flow ($`K_c = 0.92\text{–}0.95`$), curved WYL ($`n_{\mathrm{eff}} = 2.79, 3.66`$), and `Run 3B` delamination + `4.23%` sticky floor residue; **falsified** `< 10%` density dilation (`-18%` to `-22%`) and exposed brittle flexural cracking on `Run 3A` | [Path 3 DEM Report](02_dem_validation_R050/Path3_DEM_Validation_Report.md) |
| **5. Continuum v3 & $`R = 1.50\text{ m}`$ Closure** | Run-0-only pressure-dilation closure + RVE flexural-ductility / chordal-peel guardrail, tested blindly at $`3\times`$ gentler curvature ($`h_0/R = 0.030`$) | Cut $`R = 1.50\text{ m}`$ thickness RMSE **`13.8×`** on `Run 0` (`5.64 → 0.41 mm`) and **`2.25×`** on `Run 3B` (`4.72 → 2.10 mm`); blindly predicted `Run 3A_R150` chordal peel (`30.21°` vs. `28.9°–29.2°`, $`v`$ RMSE **`0.71%`**) and ductile `Run 3B_R150` delamination (`26.32°` vs. `24.8°–25.6°`), closing **six explicit, DEM-verified validity boundaries** | [Path 3b Final Closure Report](03_dem_curvature_and_v3_R150/Path3b_Final_Closure_Report.md) |

---

## Visual Summary

### Continuity-Coupled, Scott-Capped 4-Regime Stability Maps (Continuum v2)
Restoring the two-parameter adhesive wall yield locus $`\tau_w(\sigma_w) = \tau_{\mathrm{ad}} + \mu\sigma_w`$ consistently across the chute bottom ($`B`$) and both side walls ($`2h`$) produces a hydraulic-radius adhesion term $`\tau_{\mathrm{ad}}/(\rho R_H) = \tau_{\mathrm{ad}}/(\rho h) + 2\tau_{\mathrm{ad}}/(\rho B)`$ (with **no** $`1/2`$ hydrostatic factor on side-wall adhesion). Enforcing plasticity-consistent Scott capping $`\tau_{\mathrm{eff}} = \min(\tau_w, \tau_{\mathrm{int}})`$ with true IYL ($`\varphi_i = 40^\circ`$) and unsigned curvature Froude number $`\mathrm{Fr}_R = v^2/(Rg) \ge 0`$ eliminates all v1 misclassifications and maps the valid continuum window ($`h/B \le 0.40`$):

![Continuum v2 Scott-Capped 4-Regime Stability Maps](01_continuum_v1_v2/fig3_v2_stability_regime_maps.png)

### Controlled Curvature Validation ($`R = 0.50\text{ m}`$ vs. $`R = 1.50\text{ m}`$) & Continuum v3
At identical entry curvature Froude number ($`\mathrm{Fr}_{R0} = 0.2936`$) and frozen micro-parameters, cutting $`h_0/R`$ $`3\times`$ ($`0.090 \to 0.030`$) confirms Froude-scale-invariant unloading dilation (`-21.3%` vs. `-21.9%`), validates the Run-0-only v3 pressure-dilation closure $`\rho(\sigma_{w,b}) = \rho_0 / [1 + 0.310\,u^{1.367}]`$ blindly across radii and cohesive sets, and collapses `Run 3A_R150` upper-arc drag onto the blind continuum curve (`0.71%` velocity RMSE):

![Controlled Curvature Comparison: R = 0.50 m vs. R = 1.50 m](03_dem_curvature_and_v3_R150/fig11_R050_vs_R150_curvature_control.png)

### Brittle Flexural Cracking vs. Ductile Tensile Clinging at Industrial Curvature ($`R = 1.50\text{ m}`$)
Steady-state 3D DEM snapshots (`58,220` polydisperse spheres; red dots = active tensile wall contacts): `Run 0_R150` separates tangentially at `38.4°–39.8°`; stiff, dry short-range JKR `Run 3A_R150` breaches v3's RVE flexural-ductility guardrail ($`\varepsilon_{\mathrm{bend}} = 1.50\% \gt \varepsilon_{50} = 1.21\%`$), cleaves into `124 mm` slabs, and peels cleanly right at v3's zero-tension cutoff (`30.21°`); compliant `Run 3B_R150` ($`\Pi_{\mathrm{bend},50} = 0.45 \le 1`$) wraps plastically past $`\sigma_{w,b} = 0`$ ($`\Delta r = -1.93\text{ mm}`$) until Scott internal delamination leaves a persistent wall-glued floor carpet:

![Steady-State 3D DEM Snapshots at R = 1.50 m](03_dem_curvature_and_v3_R150/fig12_R150_snapshots_cracking_vs_clinging.png)

---

## Key Research Trail (Unfiltered v1 → Red-Team → v2 → Blind DEM → v3)

- **Roberts (Beltcon 11) Errata Audit:** Verified symbolic & numerical baselines for Eqs. (10)–(48) and quantified 7 errata: **Eq. (21)** convex-chute sign error, **Eq. (19)** imaginary hood velocities, **Eq. (26)** `+85.8%` IC error, **Eq. (36)** `+253.7%` belt acceleration length error, **Eq. (37)** `1000×` wear unit typo (`mm` vs. `µm`), **Eqs. (47)–(48)** `+38.8%` / `-32.2%` curvature radius error on inclined belts, and **Fig. 16** `0.5×` wear-number mismatch.
- **Honest Self-Audit Preserved Intact:** All v1 scripts/figures remain in [`01_continuum_v1_v2/`](01_continuum_v1_v2/) alongside [`RedTeam_Audit_Report.md`](01_continuum_v1_v2/RedTeam_Audit_Report.md) and patched [`Path1_v2_Refined_Memo.md`](01_continuum_v1_v2/Path1_v2_Refined_Memo.md) so readers can verify every mistake caught and fixed.
- **Full-Text Prior-Art Attribution:** OpenAlex citation-graph audit (`282` unique works; `113` bulk-solids/chute works) plus direct full-text inspection of Ilic (2013, 304 pp.), Ilic, Roberts & Wheeler (2019), and Carr (2019, 305 pp.). Carr (2019, Ch. 3 Eqs. 3.8 & 3.22; Ch. 4 Sect. 4.3.1.1 Case C) is explicitly cited as constitutive precedent for parabolic WYL tension and $`\sigma_{WA} \gt \sigma_{IPA}`$ internal delamination on constant-speed head pulleys, while the stationary continuity-thinning convex-chute ODEs, wetted-perimeter hydraulic-radius formulation, Scott-capped side-wall relief identity, and dimensionless $`(\alpha, \mathrm{Ad})`$ / $`(\mathrm{Fr}_R, \mathrm{Ad})`$ stability maps are distinct.
- **Definitive Continuum v3 Scope:** Summarized in [`03_dem_curvature_and_v3_R150/Path3b_Final_Closure_Report.md`](03_dem_curvature_and_v3_R150/Path3b_Final_Closure_Report.md) as **six explicit, DEM-verified validity boundaries** covering continuum depth ($`h_{\min}/d_{90} \ge 10`$), extensional unloading dilation, Scott internal tensile delamination, dry-cake flexural cracking & chordal peeling, ductile/capillary macro-tensile clinging, and narrow-chute lateral confinement.

---

## Repository Structure

```text
adhesive-chute-continuum-dem/
├── 01_continuum_v1_v2/            # Roberts errata, v1 ODEs, OpenAlex audit, Red-Team audit, patched v2 solver & memos
├── 02_dem_validation_R050/        # Frozen LAMMPS calibration, blind v2 handoff, R = 0.50 m decks/logs, fig6–fig9 & Path3 report
├── 03_dem_curvature_and_v3_R150/  # Ballistic back-projection, Continuum v3 solver, R = 1.50 m decks/logs, fig10–fig12 & Path3b report
├── data/
│   └── bulk_solid_flow_curated_dataset.csv   # 272 structured records extracted from 8 canonical bulk-solids references
├── LICENSE                        # MIT License (code & LAMMPS decks)
├── LICENSE-DOCS.md                # CC-BY 4.0 License (reports, figures & curated data)
├── CITATION.cff                   # CFF v1.2.0 metadata (enables GitHub "Cite this repository" button)
└── README.md
```

---

## Quickstart & Reproduction

### Prerequisites
- **Python 3.12+** with [`uv`](https://docs.astral.sh/uv/) (or `pip` with `numpy`, `scipy`, `pandas`, `matplotlib`, `sympy`).
- **LAMMPS** built with the `GRANULAR` package (tested on native 64-bit LAMMPS 30 Sep 2026 – Update 2) **only** if re-running the 3D DEM simulations. Ensure `lmp` is on `PATH` or set `LAMMPS_EXE` to your LAMMPS executable.

### 1. Reproduce Analytical Verification, Red-Team Audit, v2 & v3 (CPU-Only, Seconds)
All symbolic/numerical verification, continuum figures (`fig1`–`fig6`), and blind v3 predictions run directly from committed CSV/JSON/log artifacts with no LAMMPS install required:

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

### 2. Regenerate 3D DEM Particle Ribbons & Trajectories (Requires LAMMPS `GRANULAR`)
> **Excluded Large Files:** Raw LAMMPS trajectory dumps (`*.lammpstrj`, `*.dump`, ~70–135 MB each), binary restarts (`*.restart`), and auto-generated initial particle ribbons (`ribbon_*.data`, ~4–7 MB each) are excluded via [`.gitignore`](.gitignore). The Python suite scripts below automatically regenerate `ribbon_*.data` and `dump_*.lammpstrj` from the committed frozen calibration parameters (`02_dem_validation_R050/step3_calibration/final_micro_params.json`) and unit tiles.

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

## License & Attribution

This repository uses a **dual license** separating executable code from written reports, figures, and datasets:

- **Code** (`.py` scripts, LAMMPS `in.*` / `.lmp` input decks): **[MIT License](LICENSE)** — Copyright (c) 2026 Cason Beam.
- **Reports, Figures & Curated Data** (`.md` memos/reports, `.png` figures, `.csv` and `.json` outputs): **[CC-BY 4.0](LICENSE-DOCS.md)** — Copyright (c) 2026 Cason Beam (attribution required for derivative or spin-off works).

### How to Cite
Use GitHub's **"Cite this repository"** button in the right sidebar (powered by [`CITATION.cff`](CITATION.cff)) to copy formatted APA or BibTeX citations, or cite as:

> Beam, C. (2026). *Adhesive Transfer Chute Continuum Theory and Blind 3D DEM Validation*. Shadetree Laboratories. GitHub: https://github.com/Shadetree-Laboratories/adhesive-chute-continuum-dem

```bibtex
@misc{beam2026adhesivechute,
  author       = {Beam, Cason},
  title        = {Adhesive Transfer Chute Continuum Theory and Blind 3D DEM Validation},
  year         = {2026},
  publisher    = {Shadetree Laboratories},
  howpublished = {\url{https://github.com/Shadetree-Laboratories/adhesive-chute-continuum-dem}},
  url          = {https://github.com/Shadetree-Laboratories/adhesive-chute-continuum-dem}
}
```
