# Path 1 Discovery & Verification Memo: Adhesive-Chute Continuum Dynamics

**Date:** 2026-12-26  
**Workspace / Deliverables:** `./01_continuum_v1_v2/`  
**Primary Sources Audited:**
- Roberts, A. W. (2001), *Chute Design Considerations for Feeding and Transfer*, BELTCON 11 (`B11-3-Roberts-Paper1.pdf`, 24 pp.)
- *Bulk Solid Flow Report* (`Bulk Solid Flow Report.pdf`, Sections 2.5 & 5)
- Schulze, D. (2021), *Powders and Bulk Solids: Behavior, Characterization, Storage and Flow* (2nd ed., Springer; Sect. 3.3.2, Sect. 7.2.3 Fig. 7.18, Sect. 8.2 Fig. 8.5, Sect. 8.8 Fig. 8.15)
- Curated bulk-solid dataset (`bulk_solid_flow_curated_dataset.csv`, 272 records)

---

## Executive Summary

1. **Error-Free Baseline & Newly Discovered Convex ODE Sign Error (Step 1):**  
   Symbolic (`SymPy`) and numerical (`SciPy DOP853`) verification confirms Roberts' concave (Eqs. 10–14) and inverted-hood (Eqs. 15–18) baselines to $`\lt 5 \times 10^{-11}\text{ m/s}`$, and quantifies every previously audited erratum (Eqs. 19, 26, 36, 37, 47–48, Fig. 16). **Critically, first-principles verification uncovered a previously unaudited sign error in Roberts' governing convex-chute ODE Eq. (21) itself** (`+dv/dtheta` instead of `-dv/dtheta` despite $`ds = -R\,d\theta`$), which violates frictionless energy conservation ($`v^2 = v_0^2 - 2gR(1-\sin\theta)`$ instead of $`+2gR(1-\sin\theta)`$) and predicts uphill-inverted deceleration on downward convex arcs.
2. **Exact Continuity-Enforced Adhesive-Chute Theory (Step 2):**  
   Restoring the adhesive wall yield locus $`\tau_w(\sigma_w) = \tau_{\mathrm{ad}} + \mu\sigma_w`$ ($`\sigma_w \ge -\sigma_o`$) consistently across bottom ($`B`$) and side walls ($`2h`$) produces a **hydraulic-radius adhesion term** $`\tau_{\mathrm{ad}}/(\rho R_H) = \tau_{\mathrm{ad}}/(\rho h) + 2\tau_{\mathrm{ad}}/(\rho B)`$—where side-wall adhesion carries **no** $`1/2`$ hydrostatic factor (unlike Coulomb side-wall friction $`K_v h / B`$). Enforcing exact mass continuity ($`h = Q_m/(\rho B v)`$) fundamentally transforms chute physics compared to a constant-$`h`$ approximation:
   - **Straight chutes** acquire a **finite stable terminal speed $`v_\infty`$**, an **unstable stall threshold $`v_{\mathrm{stall}}`$**, an **exact implicit analytical solution $`s(v)`$**, and a **$`Q_m`$-invariant saddle-node plugging fold** $`\sin\alpha - \mu\cos\alpha \ge 2\,\mathrm{Ad}_B + 2\sqrt{\mu K_v\,\mathrm{Ad}_B\cos\alpha}`$ (constant-$`h`$ fails qualitatively at both extremes: unbounded runaway for $`v_0 \lt v_\infty`$ and false stall for $`v_0 \gt v_\infty`$).
   - **Convex chutes** suffer a **continuity-thinning lift-off delay** governed by the exact quadratic $`v_{\text{lo}} = \frac{\sigma_o B R}{2Q_m} + \sqrt{(\frac{\sigma_o B R}{2Q_m})^2 + Rg\sin\theta}`$ (stream thinning amplifies $`\sigma_o/(\rho g h)`$, delaying lift-off by an extra $`11.4^\circ`$ beyond constant-$`h`$ and $`30.0^\circ`$ beyond Eq. 22 at $`\sigma_o = 240\text{ Pa}`$), AND expose a **Convex-Chute Adhesion Paradox**: reducing normal stress $`\sigma_{w,b}`$ drives wettable liners straight into **Scott's Special Case** (internal-shear accretion, $`\sigma_{w,b} \le \sigma_{\mathrm{crit}}`$) and tensile clinging rather than clean slip.
   - **Low-stress wettability divergence ($`\sigma_{w,b} \lt 1\text{ kPa}`$, Schulze Fig. 8.5):** Hydrophilic mild steel plugs completely by $`\psi_m = 2\%`$ moisture ($`\tau_{\mathrm{ad}} \approx 325\text{ Pa}`$) across straight, concave, and convex chutes—while a naive zero-adhesion model using the $`5\text{ kPa}`$ secant angle falsely predicts clean flow at $`5.0\text{ m/s}`$, and hydrophobic UHMW-PE ($`\tau_{\mathrm{ad}} \approx 0`$) accelerates smoothly to $`6.4\text{–}6.6\text{ m/s}`$ with clean convex lift-off.
3. **Prior-Art & Novelty Verdict (Step 3):**  
   An OpenAlex audit of **282 unique works** across 14 queries (113 bulk-solids/chute works, including the full citation graphs of Roberts 2003 and Ilic, Roberts & Wheeler 2019) reveals a sharp post-2001 bifurcation: continuum chute ODE papers remained pure-Coulomb ($`\tau_{\mathrm{ad}}=\sigma_o=0`$), while wet-and-sticky adhesion papers jumped directly to experimental testing and DEM. No indexed work reports our exact continuity-coupled adhesive ODE system, $`Q_m`$-invariant saddle-node fold, continuity lift-off quadratic, or 4-regime Scott/lift-off maps (with the honest caveat that full-text inspection of paywalled TUNRA papers is recommended prior to formal publication).

---

## 1. Step 1 — Roberts (Beltcon 11) Zero-Adhesion Baseline & Quantitative Errata Audit

### 1.1 Verified Zero-Adhesion Governing ODEs & Closed-Form Baselines
With $`\theta`$ measured from the downward vertical and constant equivalent friction $`\mu_E = \mu(1 + K_v h/B)`$:

**Concave Curved Chute** ($`ds = +R\,d\theta`$, $`a_n = g\sin\theta + v^2/R`$, Eqs. 10–14):

$$
\frac{dv}{d\theta} + \mu_E v = \frac{gR}{v}(\cos\theta - \mu_E\sin\theta), \qquad v^2(\theta) = \frac{2gR}{4\mu_E^2+1}\left[(1-2\mu_E^2)\sin\theta + 3\mu_E\cos\theta\right] + K e^{-2\mu_E\theta}
$$

*Verification:* SymPy ODE & IC residuals $`= 0`$; `DOP853` vs. closed-form max error $`= 3.12 \times 10^{-12}\text{ m/s}`$.

**Inverted Curved Hood** ($`ds = -R\,d\theta`$, $`a_n = v^2/R - g\sin\theta \ge 0`$, Eqs. 15–18, 20):

$$
-\frac{dv}{d\theta} + \mu_E v = \frac{gR}{v}(\cos\theta + \mu_E\sin\theta), \qquad v^2(\theta) = \frac{2gR}{4\mu_E^2+1}\left[(2\mu_E^2-1)\sin\theta + 3\mu_E\cos\theta\right] + K e^{2\mu_E\theta}
$$

*Verification:* SymPy ODE & IC residuals $`= 0`$; `DOP853` vs. Eq. (18) max error $`= 4.71 \times 10^{-11}\text{ m/s}`$.

**Convex Curved Chute** ($`ds = -R\,d\theta`$, $`a_n = g\sin\theta - v^2/R \ge 0`$, **corrected Eq. 21**):

$$
-\frac{dv}{d\theta} - \mu_E v = \frac{gR}{v}(\cos\theta - \mu_E\sin\theta), \qquad v^2(\theta) = -\frac{2gR}{4\mu_E^2+1}\left[(1-2\mu_E^2)\sin\theta + 3\mu_E\cos\theta\right] + K e^{-2\mu_E\theta}
$$

*Verification:* SymPy ODE & IC residuals $`= 0`$; frictionless ($`\mu_E \to 0, \theta_0 = \pi/2`$) limit yields exact energy conservation $`v^2(\theta) = v_0^2 + 2gR(1 - \sin\theta)`$; `DOP853` vs. corrected closed-form max error $`= 6.22 \times 10^{-13}\text{ m/s}`$.

### 1.2 Quantitative Errata Audit Summary (`step1_errata_summary.csv`, `fig1_baseline_and_errata.png`)

| Equation (Page) | Nature of Error | Exact Symbolic Deviation | Quantified Benchmark Impact |
| :--- | :--- | :--- | :--- |
| **Eq. (19)** (p. 10) | Sign typo $`(2\mu_E^2 + 1)`$ instead of $`(2\mu_E^2 - 1)`$ in $`K`$ for $`\theta_0=\pi/2`$ | $`\Delta(v^2) = -\frac{4Rg}{4\mu_E^2+1}e^{-\mu_E(\pi-2\theta)}`$ | At $`R=2\text{ m}, \mu_E=0.5`$: violates IC $`v(\pi/2)=v_0`$! Returns **imaginary velocity (NaN)** for all valid contact speeds $`4.43 \le v_0 \lt 6.26\text{ m/s}`$ (e.g. $`v_0=5.5\text{ m/s}`$ is NaN for $`\theta \gt 72.6^\circ`$). At $`v_0=6.5\text{ m/s}`$: $`-73.3\%`$ error at entry ($`1.74`$ vs $`6.50\text{ m/s}`$), $`-15.8\%`$ at $`\theta=20^\circ`$. |
| **Eq. (21), (23)–(25)** (pp. 11–12, **NEW**) | Governing convex ODE prints $`+\frac{dv}{d\theta}`$ instead of $`-\frac{dv}{d\theta}`$ despite $`ds=-R\,d\theta`$ | $`\mu_E=0`$ gives $`v^2 = v_0^2 - 2gR(1-\sin\theta)`$ (inverted gravity!) | At $`R=2\text{ m}, \mu_E=0.5, v_0=2.0\text{ m/s}`$: true flow decelerates briefly then accelerates downhill to lift-off at $`\theta=28.9^\circ`$ ($`v=3.10\text{ m/s}`$); Roberts Eq. (21)/(25) accelerates horizontally then **stalls going downhill** near $`\theta=37.7^\circ`$. |
| **Eq. (26)** (p. 12) | Algebraic omission of factor $`(1+2\mu_E^2)`$ inside $`K`$ relative to Eq. (25) | $`\Delta(v^2)_{\text{26 vs 25}} = +\frac{4\mu_E^2 Rg}{4\mu_E^2+1}e^{\mu_E(2\theta-\pi)}`$ | At $`R=2\text{ m}, \mu_E=0.5, v_0=2.0\text{ m/s}`$: $`+85.8\%`$ IC error at $`\theta=90^\circ`$ ($`3.72`$ vs $`2.00\text{ m/s}`$) and $`+71.7\%`$ vs Eq. (25) at $`\theta=45^\circ`$. |
| **Eq. (36)** (p. 16) | Prints vertical $`v_{ey}`$ instead of in-line $`v_{ex}`$, and $`m_b`$ instead of $`\mu_b`$ | $`\frac{L_{a,\text{prnt}}}{L_{a,\text{ex}}} = \frac{v_b^2 - v_e^2\cos^2\theta_e}{v_b^2 - v_e^2\sin^2\theta_e}`$ | In Roberts' Sec. 10 Bauxite case ($`v_b=5, v_e=5.57\text{ m/s}, \theta_e=55^\circ, \mu_b=0.415`$): printed $`L_a = 1.817\text{ m}`$ vs exact $`0.514\text{ m}`$ (**$`+253.7\%`$ / $`3.54\times`$ overprediction**). Exact only at $`\theta_e=45^\circ`$. |
| **Eq. (37)** (p. 16) | Unit conversion typo: $`(M\cdot 10^3)/(A\rho)`$ labeled `mm` instead of `µm` | Exact factor $`= 10^3`$ | With $`M`$ in g, $`A`$ in $`\text{m}^2`$, $`\rho`$ in $`\text{kg/m}^3`$, $`M/(A\rho)`$ is already **mm**; $`(M\cdot 10^3)/(A\rho)`$ yields **µm** (matching Fig. 20). Literal reading causes **$`1000\times`$ ($`+99{,}900\%`$)** wear overprediction. |
| **Eq. (47)–(48)** (p. 20) | Omits $`\tan\theta`$ inside $`y'(x) = \tan\theta + \frac{gx}{v_b^2\cos^2\theta}`$; Eq. (48) prose swaps $`R_c`$ and $`R`$ | Exact only at $`\theta = 0`$ (horizontal) | At $`v_b=4\text{ m/s}, x=1.0\text{ m}`$: upward belt $`\alpha=15^\circ`$ ($`\theta=-15^\circ`$) overpredicts $`R_c`$ by $`\mathbf{+38.8\%}`$ ($`2.62`$ vs $`1.89\text{ m}`$, unconservative for Eq. 48 $`R_c \ge R`$); downward $`\theta=+15^\circ`$ underpredicts $`R_c`$ by $`\mathbf{-32.2\%}`$ ($`2.62`$ vs $`3.86\text{ m}`$). |
| **Fig. 16** (p. 13) | Caption parameters ($`v_0=0.2, \mu_E=0.6`$) mismatch plot labels ($`V_I=4, \mu_E=0.5`$); Fig. 16b plots $`0.5\,N_{WR}`$ | $`N_{WR,\text{Fig16b}} = \mu_E N_{WR}`$ | At $`R=1\text{ m}, V_I=4\text{ m/s}, \mu_E=0.5, \theta=30^\circ`$: $`v=3.995\text{ m/s}`$, raw $`N_{WR}=2.127`$, while Fig. 16b curve reads $`\approx 1.06 = 0.5\,N_{WR}`$. |

---

## 2. Step 2 — Exact Adhesive-Chute ODE Derivation & Continuity Analysis

### 2.1 Consistent Bottom + Side-Wall Constitutive Law and Hydraulic-Radius Scaling
Consider a steady incompressible bulk-solid stream (density $`\rho`$, chute width $`B`$, local stream thickness $`h(s)`$, mean velocity $`v(s)`$) satisfying **exact mass continuity**:

$$
Q_m = \rho B h(s) v(s) = \text{const} \implies h(s) = \frac{Q_m}{\rho B v(s)}, \qquad dm = \rho B h\,ds = \frac{Q_m}{v}\,ds.
$$

Adopt the two-parameter adhesive wall yield locus (Schulze 2021, Sect. 3.3.2 & Fig. 7.18d; Roberts Beltcon 11, Sect. 2 & Sect. 8.5):

$$
\tau_w(\sigma_w) = \tau_{\mathrm{ad}} + \mu\sigma_w \quad (\sigma_w \ge 0), \qquad \sigma_w \ge -\sigma_o \text{ (tensile contact limit)}
$$

with $`\tau_{\mathrm{ad}} = \mu\sigma_o`$ in the ideal capillary liquid-bridge limit (Schulze Fig. 7.18), and linear ramp $`\tau_w = \max(0, \tau_{\mathrm{ad}}(1 + \sigma_w/\sigma_o))`$ across the tensile clinging zone $`-\sigma_o \le \sigma_w \lt 0`$.

For effective bottom normal acceleration $`a_n`$ (so $`\sigma_{w,b} = \rho h a_n`$), the side-wall normal stress varies linearly from $`0`$ at the free surface to $`K_v \sigma_{w,b}`$ at the chute floor, whereas **wall shear adhesion $`\tau_{\mathrm{ad}}`$ acts uniformly over the entire wetted perimeter $`P_w = B + 2h`$** (no $`1/2`$ hydrostatic factor on the two side walls!):

$$
dF_{D,b} = (\tau_{\mathrm{ad}} + \mu \rho h a_n) B\,ds, \qquad dF_{D,s} = 2\!\int_0^h (\tau_{\mathrm{ad}} + \mu K_v \rho a_n z)\,dz\,ds = (2\tau_{\mathrm{ad}} h + \mu K_v \rho h^2 a_n)\,ds.
$$

Dividing total drag $`dF_D = dF_{D,b} + dF_{D,s}`$ by slice mass $`dm = \rho B h\,ds`$ yields the exact drag deceleration (compressive regime $`a_n \ge 0`$):

$$
\frac{dF_D}{dm} = \underbrace{\mu\left(1 + K_v\frac{h}{B}\right) a_n}_{\text{Roberts Coulomb drag}} + \underbrace{\frac{\tau_{\mathrm{ad}}}{\rho h} + \frac{2\tau_{\mathrm{ad}}}{\rho B}}_{\text{Wetted-perimeter adhesion } = \tau_{\mathrm{ad}}/(\rho R_H)}, \qquad R_H \equiv \frac{B h}{B + 2h}.
$$

Enforcing exact mass continuity $`h = Q_m/(\rho B v)`$ gives $`C_1 \equiv K_v Q_m / (\rho B^2)`$ and reveals opposite velocity scalings:
- Side-wall Coulomb drag scales as $`\propto h/B \propto 1/v`$ (diverges as $`v \to 0`$, causing slow-entry choking);
- Bottom-wall adhesion drag scales as $`\propto 1/h \propto v`$ (**linear velocity drag** $`-\frac{\tau_{\mathrm{ad}} B}{Q_m}v`$, capping fast-stream acceleration!);
- Side-wall adhesion drag $`\frac{2\tau_{\mathrm{ad}}}{\rho B}`$ is **independent of $`h`$ and $`v`$** (governed purely by chute width $`B`$).

### 2.2 Governing Variable-$`h`$ Adhesive ODEs vs. Constant-$`h`$ Closed-Form Solutions

#### 1. Straight Inclined Chute (slope $`\alpha = \pi/2 - \theta`$ from horizontal, $`a_n = g\cos\alpha`$)

$$
v\frac{dv}{ds} = \underbrace{g(\sin\alpha - \mu\cos\alpha) - \frac{2\tau_{\mathrm{ad}}}{\rho B}}_{A_0} - \underbrace{\frac{\tau_{\mathrm{ad}} B}{Q_m}}_{\beta_{\mathrm{ad}}} v - \underbrace{\frac{\mu K_v Q_m g\cos\alpha}{\rho B^2}}_{B_1}\frac{1}{v}.
$$

**Exact Implicit Analytical Solution** (for $`A_0 \gt 0`$, $`A_0^2 \gt 4\beta_{\mathrm{ad}} B_1`$, with unstable stall root $`v_{\mathrm{stall}}`$ and stable terminal velocity $`v_\infty`$ given by $`v_{1,2} = \frac{A_0 \mp \sqrt{A_0^2 - 4\beta_{\mathrm{ad}} B_1}}{2\beta_{\mathrm{ad}}}`$):

$$
s(v) = -\frac{v - v_0}{\beta_{\mathrm{ad}}} + \frac{v_{\mathrm{stall}}^2}{\beta_{\mathrm{ad}}(v_\infty - v_{\mathrm{stall}})}\ln\!\left\lvert\frac{v - v_{\mathrm{stall}}}{v_0 - v_{\mathrm{stall}}}\right\rvert - \frac{v_\infty^2}{\beta_{\mathrm{ad}}(v_\infty - v_{\mathrm{stall}})}\ln\!\left\lvert\frac{v_\infty - v}{v_\infty - v_0}\right\rvert.
$$

*(Verified to $`0`$ SymPy residual and $`1.41\times 10^{-8}\text{ m}`$ against `DOP853`.)*

**Mass-Flow-Invariant ($`Q_m`$-Independent) Saddle-Node Plugging Fold & Optimal Stream Thickness:**  
Because $`4\beta_{\mathrm{ad}} B_1 = 4\mu K_v \tau_{\mathrm{ad}} g\cos\alpha/(\rho B)`$ is **strictly independent of mass flow rate $`Q_m`$**, steady flow exists at *any* throughput if and only if:

$$
\sin\alpha - \mu\cos\alpha \ge 2\,\mathrm{Ad}_B + 2\sqrt{\mu K_v\,\mathrm{Ad}_B\cos\alpha}, \qquad \mathrm{Ad}_B \equiv \frac{\tau_{\mathrm{ad}}}{\rho g B},
$$

attained at the drag-minimizing stream depth $`h^* = \sqrt{\frac{\tau_{\mathrm{ad}} B}{\mu K_v \rho g\cos\alpha}}`$. Beyond the fold ($`\mathrm{Ad}_B \gt \mathrm{Ad}_B^*`$), no steady flow exists for *any* $`Q_m`$ or $`v_0`$.

#### 2. Concave Curved Chute ($`ds = +R\,d\theta`$, $`a_n = g\sin\theta + v^2/R \gt 0`$)

$$
\frac{dv}{d\theta} + \mu v + \left(\mu C_1 + \frac{\tau_{\mathrm{ad}} B R}{Q_m}\right) = \frac{gR}{v}\left(\cos\theta - \mu\sin\theta - \frac{2\tau_{\mathrm{ad}}}{\rho g B}\right) - \frac{\mu C_1 g R\sin\theta}{v^2}.
$$

*Constant-$`h`$ closed-form ($`\mathrm{Ad}_{\mathrm{eff}} = \frac{\tau_{\mathrm{ad}}}{\rho g h_0}(1 + 2h_0/B)`$):* $`v^2(\theta) = \frac{2gR}{4\mu_E^2+1}[(1-2\mu_E^2)\sin\theta + 3\mu_E\cos\theta] - \frac{gR}{\mu_E}\mathrm{Ad}_{\mathrm{eff}} + K e^{-2\mu_E\theta}`$ (SymPy residual $`= 0`$).

#### 3. Convex Curved Chute ($`ds = -R\,d\theta`$, $`a_n = g\sin\theta - v^2/R`$)

*Compressive zone ($`a_n \ge 0`$):*

$$
-\frac{dv}{d\theta} - \mu v + \left(\frac{\tau_{\mathrm{ad}} B R}{Q_m} - \mu C_1\right) = \frac{gR}{v}\left(\cos\theta - \mu\sin\theta - \frac{2\tau_{\mathrm{ad}}}{\rho g B}\right) - \frac{\mu C_1 g R\sin\theta}{v^2}.
$$

*Constant-$`h`$ closed-form:* $`v^2(\theta) = -\frac{2gR}{4\mu_E^2+1}[(1-2\mu_E^2)\sin\theta + 3\mu_E\cos\theta] + \frac{gR}{\mu_E}\mathrm{Ad}_{\mathrm{eff}} + K e^{-2\mu_E\theta}`$ (SymPy residual $`= 0`$).

*Tensile-clinging zone ($`-\sigma_o \le \rho h a_n \lt 0`$):* bottom shear decreases linearly $`\tau_{w,b} = \tau_{\mathrm{ad}}(1 + \sigma_{w,b}/\sigma_o)`$, lateral compressive stress vanishes ($`\sigma_{w,s}=0`$), and **exact continuity-coupled lift-off** occurs at $`\sigma_{w,b} = -\sigma_o`$:

$$
\frac{v^2}{Rg} - \frac{\sigma_o B}{Q_m g} v = \sin\theta \implies v_{\text{lift-off,cont}}(\theta) = \frac{\sigma_o B R}{2 Q_m} + \sqrt{\left(\frac{\sigma_o B R}{2 Q_m}\right)^2 + R g\sin\theta}.
$$

#### 4. Inverted Curved Hood ($`ds = -R\,d\theta`$, $`a_n = v^2/R - g\sin\theta`$)

$$
-\frac{dv}{d\theta} + \mu v + \left(\mu C_1 + \frac{\tau_{\mathrm{ad}} B R}{Q_m}\right) = \frac{gR}{v}\left(\cos\theta + \mu\sin\theta - \frac{2\tau_{\mathrm{ad}}}{\rho g B}\right) + \frac{\mu C_1 g R\sin\theta}{v^2},
$$

with constant-$`h`$ closed form $`v^2(\theta) = \frac{2gR}{4\mu_E^2+1}[(2\mu_E^2-1)\sin\theta + 3\mu_E\cos\theta] - \frac{gR}{\mu_E}\mathrm{Ad}_{\mathrm{eff}} + K e^{2\mu_E\theta}`$ (SymPy residual $`= 0`$) and overhead attachment down to $`v=0`$ whenever $`\sigma_o/(\rho g h) \ge \sin\theta`$ (recovering Roberts' Eq. 2 at $`\theta = \pi/2`$).

### 2.3 Critical Physical Check: Variable-$`h`$ vs. Constant-$`h`$ Discrepancies (`step2_continuity_vs_const_h.csv`, `fig2_continuity_vs_const_h.png`)
- **Straight chute ($`\alpha=48^\circ, Q_m=60\text{ kg/s}, \tau_{\mathrm{ad}}=200\text{ Pa}`$):** $`v_{\mathrm{stall}} = 0.132\text{ m/s}`$, $`v_\infty = 1.793\text{ m/s}`$ ($`h_\infty = 66.9\text{ mm}`$).
  - *Slow entry ($`v_0=0.80\text{ m/s}`$):* Constant-$`h`$ predicts **unbounded runaway** ($`4.77\text{ m/s}`$ at $`s=8\text{ m}`$, **$`+166.2\%`$ error** vs. exact $`1.793\text{ m/s}`$).
  - *Fast entry ($`v_0=3.50\text{ m/s}`$):* Constant-$`h`$ predicts **false complete stall** at $`s = 2.24\text{ m}`$, whereas exact continuity thickens the stream as it slows, relieving bottom adhesion and converging cleanly to $`v_\infty = 1.797\text{ m/s}`$.
  - *Sub-threshold entry ($`v_0=0.11 \lt v_{\mathrm{stall}}`$):* Exact continuity plugs immediately ($`s_{\mathrm{stall}} = 0.004\text{ m}`$).
- **Concave chute ($`R=2\text{ m}, 0\to 60^\circ, v_0=2.5\text{ m/s}, \tau_{\mathrm{ad}}=250\text{ Pa}`$):** Constant-$`h`$ underpredicts exit speed at $`60^\circ`$ by $`\mathbf{-21.4\%}`$ ($`1.004`$ vs. $`1.277\text{ m/s}`$) because late-arc thickening ($`60 \to 117.4\text{ mm}`$) relieves bottom adhesion.
- **Convex chute ($`R=2\text{ m}, 55^\circ\to 5^\circ, v_0=2.4\text{ m/s}, h_0=50\text{ mm}, \sigma_o=240\text{ Pa}`$):** Zero-adhesion lifts off at $`37.84^\circ`$ ($`3.47\text{ m/s}`$); constant-$`h`$ lifts off at $`19.23^\circ`$ ($`4.01\text{ m/s}`$); **exact variable-$`h`$ thins from $`50 \to 26.2\text{ mm}`$, delaying lift-off all the way to $`7.81^\circ`$ ($`4.582\text{ m/s}`$)**—matching the continuity quadratic to `0.00e+00`.

---

## 3. Dimensionless Chute Numbers & 4-Regime Stability Boundaries (`fig3_stability_regime_maps.png`)

Define the **Adhesion-to-Gravity Chute Number** $`\mathrm{Ad}`$, aspect ratio $`\Lambda`$, wetted-perimeter adhesion number $`\mathrm{Ad}_{\mathrm{eff}}`$, tensile adhesion number $`\mathrm{Ad}_\sigma`$, and signed curvature Froude number $`\mathrm{Fr}_R`$:

$$
\mathrm{Ad} \equiv \frac{\tau_{\mathrm{ad}}}{\rho g h}, \quad \Lambda \equiv \frac{h}{B}, \quad \mathrm{Ad}_{\mathrm{eff}} = \mathrm{Ad}(1 + 2\Lambda) = \frac{\tau_{\mathrm{ad}}}{\rho g R_H}, \quad \mathrm{Ad}_\sigma \equiv \frac{\sigma_o}{\rho g h} = \frac{\mathrm{Ad}}{\mu_t}, \quad \mathrm{Fr}_R = \kappa\frac{v^2}{g}.
$$

**1. Exact Adhesive Self-Cleaning Slope (Generalizing Roberts Eq. 35):**

$$
\alpha_{\min}(\mathrm{Ad}_{\mathrm{eff}}, \mu_E) = \arctan(\mu_E) + \arcsin\!\left(\frac{\mathrm{Ad}_{\mathrm{eff}}}{\sqrt{1 + \mu_E^2}}\right).
$$

Unconditional vertical-wall plugging occurs whenever $`\mathrm{Ad}_{\mathrm{eff}} \ge 1`$ (or for all $`h \gt 0`$ when $`\mathrm{Ad}_B \ge 0.5`$, recovering 2D slot bridging $`B \le 2\tau_{\mathrm{ad}}/(\rho g)`$).

**2. Scott's Special Case — Internal-Shear Accretion Boundary (Roberts Figs. 3, 5, 6):**  
Comparing the WYL ($`\tau_w = \tau_{\mathrm{ad}} + \mu\sigma_w`$) against the internal bulk yield locus ($`\tau_{\mathrm{int}} = c + \mu_i\sigma_w`$, with $`\mu_i \gt \mu`$ and $`\tau_{\mathrm{ad}} \gt c`$), internal shear replaces clean wall slip whenever $`\sigma_{w,b} \le \sigma_{\mathrm{crit}} = (\tau_{\mathrm{ad}} - c)/(\mu_i - \mu)`$, i.e.:

$$
\mathrm{Ad} \ge \mathrm{Ad}_{\mathrm{Scott}}(\theta, \mathrm{Fr}_R) = \frac{(\mu_i - \mu)(\sin\theta + \mathrm{Fr}_R)}{1 - c/\tau_{\mathrm{ad}}}.
$$

- **Side-Wall Accretion Trigger:** Because $`\sigma_{w,s}(z)`$ vanishes linearly at the free surface $`z = 0`$, the top fraction $`z_{\mathrm{crit}}/h = \min\!\left(1, \frac{\mathrm{Ad}(1-c/\tau_{\mathrm{ad}})}{K_v(\mu_i-\mu)(\sin\theta+\mathrm{Fr}_R)}\right)`$ of **both side walls is always in Scott's Special Case whenever $`\tau_{\mathrm{ad}} \gt c`$**, explaining progressive top-down side-wall accretion in wet transfer chutes.
- **Convex-Chute Adhesion Paradox:** On convex chutes ($`\mathrm{Fr}_R = -v^2/(Rg) \lt 0`$), reducing normal pressure $`\sigma_{w,b}`$ drops $`\mathrm{Ad}_{\mathrm{Scott}} \to 0`$, pushing wettable liners directly into **Scott's Special Case and tensile clinging** ($`-\sigma_o \lt \sigma_{w,b} \le \sigma_{\mathrm{crit}}`$) instead of clean release!

**3. Ballistic Lift-Off Boundary (Convex):** $`\mathrm{Fr}_R \gt \sin\theta + \mathrm{Ad}/\mu_t`$ (cleanly separates Zone IV from Tensile Clinging, Scott Accretion, Clean Sliding, and Plugging in Fig. 3b).

---

## 4. Low-Stress ($`\sigma_{w,b} \lt 1\text{ kPa}`$) Steel vs. UHMW-PE Wettability Comparison (`fig4_steel_vs_uhmwpe_low_stress.png`)

From Schulze (2021, Fig. 8.5 & Fig. 7.18d, FGD gypsum at $`\sigma_{w,\mathrm{ref}} = 5\text{ kPa}`$), hydrophilic mild steel has dry baseline $`\mu_0 = \tan 28.5^\circ = 0.543`$, and moisture-induced capillary liquid bridges yield $`\tau_{\mathrm{ad}}(\psi_m) = (\tan\varphi_x(\psi_m) - \mu_0)\cdot 5\text{ kPa}`$ ($`0, 266, 325, 786, 786\text{ Pa}`$ at $`\psi_m = 0.2, 1, 2, 5, 10\%`$, $`\sigma_o = \tau_{\mathrm{ad}}/\mu_0`$ up to $`1.45\text{ kPa}`$). Hydrophobic UHMW-PE suppresses capillary bridges ($`\tau_{\mathrm{ad}} \approx 0`$) while water lubrication reduces $`\mu`$ from $`0.532`$ ($`28.0^\circ`$) to $`0.277`$ ($`15.5^\circ`$). Roberts' Fig. 3 cohesive coal on dull mild steel ($`\sigma_w \le 2\text{ kPa}`$) calibrates to $`\tau_{\mathrm{ad}} = 69.8\text{ Pa}, \mu = 0.516, \sigma_{\mathrm{crit,EYL}} = 77\text{ Pa}`$.

Simulated at low-stress chute conditions ($`\rho = 1000\text{ kg/m}^3, B = 0.50\text{ m}, h_0 = 50\text{ mm} \implies \rho g h_0 = 491\text{ Pa} \lt 1\text{ kPa}, v_0 = 2.0\text{ m/s}, Q_m = 50\text{ kg/s}, R = 2.0\text{ m}`$):

| Moisture $`\psi_m`$ | Liner Model | $`\mathrm{Ad}_0`$ | Straight ($`45^\circ, 4\text{ m}`$) $`v_{\mathrm{exit}}`$ | Concave ($`10^\circ\!\to\!55^\circ`$) $`v_{\mathrm{exit}}`$ | Convex ($`65^\circ\!\to\!10^\circ`$) Outcome |
| :--- | :--- | :---: | :---: | :---: | :--- |
| **0.2% (dry)** | Mild Steel / UHMW-PE | 0.00 | $`5.34`$ / $`5.40\text{ m/s}`$ | $`3.37`$ / $`3.41\text{ m/s}`$ | Clean LO at $`36.1^\circ`$ / $`36.3^\circ`$ |
| **1.0%** | **Steel (adhesive, 266 Pa)** | 0.54 | $`\mathbf{0.52\text{ m/s}}`$ (severe drag) | $`\mathbf{0.45\text{ m/s}}`$ | **No lift-off** (chokes to $`0.2\text{ m/s}`$) |
| **1.0%** | Steel (naive 5 kPa, $`\tau_{\mathrm{ad}}=0`$) | 0.00 | $`5.05\text{ m/s}`$ (*false safe*) | $`3.18\text{ m/s}`$ | False clean LO at $`35.3^\circ`$ |
| **1.0%** | **UHMW-PE** | 0.00 | $`\mathbf{6.04\text{ m/s}}`$ | $`\mathbf{3.86\text{ m/s}}`$ | Clean LO at $`38.1^\circ`$ |
| **2.0%** | **Steel (adhesive, 325 Pa)** | 0.66 | **PLUGS ($`0\text{ m/s}`$, $`s=1.12\text{ m}`$)** | **PLUGS ($`0\text{ m/s}`$)** | **PLUGS ($`0\text{ m/s}`$ at $`52.5^\circ`$)** |
| **2.0%** | **UHMW-PE** | 0.00 | $`\mathbf{6.39\text{ m/s}}`$ | $`\mathbf{4.14\text{ m/s}}`$ | Clean LO at $`39.0^\circ`$ |
| **10.0%** | **Steel (adhesive, 786 Pa)** | 1.60 | **PLUGS ($`s=0.25\text{ m}`$)** | **PLUGS** | **PLUGS (at $`60.3^\circ`$)** |
| **10.0%** | **UHMW-PE** | 0.00 | $`\mathbf{6.61\text{ m/s}}`$ | $`\mathbf{4.33\text{ m/s}}`$ | Clean early LO at $`39.6^\circ`$ |
| *Roberts Fig. 3* | *Dull Steel ($`\tau_{\mathrm{ad}}=70\text{ Pa}`$)* | *0.14* | *Flows cleanly* | *Flows cleanly* | **Delayed tensile LO at $`16.5^\circ`$** ($`13^\circ`$ cling zone) |

---

## 5. Step 3 — Novelty & Prior-Art Check (OpenAlex Audit)

Using the `literature-search-openalex` CLI (`openalex_cli.py`, 14 queries including author/institution resolution for University of Newcastle `I78757542`, Roberts `A5102709926`/`A5061751716`, Wheeler `A5037994540`, Ilic `A5049136818`, Carr, plus complete forward citation graphs of Roberts 2003 and Ilic et al. 2019), we scanned **282 unique works** (**113 relevant bulk-solids/transfer-chute works**, archived in `step3_prior_art_audit.csv`).

### 5.1 Observed Post-2001 Literature Bifurcation
1. **Track A — Post-2001 Continuum Chute ODE Models (Pure Coulomb $`\tau_{\mathrm{ad}} = \sigma_o = 0`$):**
   - **Roberts (2003)**, *Chem. Eng. Technol.* 26(2):163–170 (`https://doi.org/10.1002/ceat.200390024`, 66 cit.): Lumped-parameter rapid-flow ODEs ($`F_D=\mu_E N`$) for cycloid/parabolic/curved chutes under free-flowing thin-stream conditions.
   - **Hastie, Grima & Wypych (2008)** (`https://openalex.org/W1488488890`, `https://openalex.org/W1515489679`) & **Hastie & Wypych (2009)**, *Mechanics of Materials* (`https://doi.org/10.1016/j.mechmat.2009.11.007`, 50 cit.): Continuum hood-and-spoon validation explicitly restricted to **cohesionless** pellets.
   - **Ilic (2013)** PhD Thesis (`https://openalex.org/W177241527`, 21 cit.), **Ilic, Roberts & Wheeler (2019)**, *Chem. Eng. Sci.* 209:115197 (`https://doi.org/10.1016/j.ces.2019.115197`, 30 cit., "Accelerated flow"), **Ilic, Roberts, Wheeler & Katterfeld (2019)**, *Powder Technol.* 354:30–44 (`https://doi.org/10.1016/j.powtec.2019.05.058`, 38 cit., "Shearing flow"), and **Ilic & Katterfeld (2023)** (`https://doi.org/10.1002/9783527835935.ch2`): Comprehensive TUNRA/Newcastle continuum + DEM chute models refined for accelerated/shearing/bifurcated flows, without restoring an explicit two-parameter ($`\tau_{\mathrm{ad}}, \sigma_o`$) adhesive wall yield locus into curved/convex chute ODEs or lift-off equations.
   - **McBride & Ilic (2007)** (`https://doi.org/10.1002/ppsc.200601124`), **Donohue, Roberts, Wheeler et al. (2009, 2012)** (`https://doi.org/10.1002/ppsc.200900096`, `https://openalex.org/W114623008`), **Molnár et al. (2016)** (`https://doi.org/10.5194/ms-7-167-2016`), **Wang et al. (2024)** (`https://doi.org/10.3390/app14156620`): Continuum/CFD/DEM chute momentum/dust models without wall-adhesion ODEs.
2. **Track B — Post-2001 Wet-and-Sticky / Wall-Adhesion Chute Research (Experimental + DEM Only):**
   - **Berry, Sohel, Bradley & Reed (2009)** (`https://openalex.org/W2218305075`): Annular shear testing of wall cohesion/adhesion for inclined chutes.
   - **Chen & Roberts (2017)**, *Powder Technol.* (`https://doi.org/10.1016/j.powtec.2017.11.054`, 20 cit.): Flowability classification for moist cohesive solids.
   - **Fang, Chen, Plinke, Wheeler & Roberts (2019)**, *Particuology* (`https://doi.org/10.1016/j.partic.2019.06.001`, 6 cit.): Experimental wall adhesive tensile pull-off contact of moist iron ore.
   - **Carr, Roberts & Wheeler (2019)**, *Adv. Powder Technol.* (`https://doi.org/10.1016/j.apt.2019.06.025`, 15 cit.), **Carr (2019)** UoN PhD Thesis, **Carr et al. (2023)** *Powder Technol.* (`https://doi.org/10.1016/j.powtec.2023.118919`, 46 cit.; `https://doi.org/10.1016/j.powtec.2023.118952`): Experimental adhesion/IYL measurement and cohesive DEM calibration (SJKR/liquid-bridge) for wet and sticky transfer chutes—bypassing continuum curved-chute ODEs.
   - **Grima, Fraser, Hastie & Wypych (2011)** (`https://openalex.org/W2111019918`), **Zhao et al. (2019)** (`https://doi.org/10.3390/w11112399`), **Yan, Helmons, Wheeler & Schott (2021)** (`https://doi.org/10.1016/j.powtec.2021.09.041`), **Scheffler & Coetzee (2023)** (`https://doi.org/10.3390/min13121501`), **Li et al. (2025)** (`https://doi.org/10.3390/pr13092819`): Cohesive/adhesive transfer chute and convex-surface simulations using DEM exclusively.

### 5.2 Honest Novelty Assessment & Verification Caveat
- **Assessment:** Across all 282 scanned OpenAlex works and web-indexed summaries, **no prior post-2001 publication reports**:
  1. the newly identified governing ODE sign error in Roberts' Beltcon 11 Eq. (21) (`+dv/dtheta` vs `-dv/dtheta`),
  2. the exact continuity-coupled adhesive straight/concave/convex/hood ODEs restoring $`\tau_w = \tau_{\mathrm{ad}} + \mu\sigma_w`$ consistently over the wetted perimeter ($`P_w = B + 2h \implies \tau_{\mathrm{ad}}/(\rho R_H)`$) with exact implicit straight-chute solution $`s(v)`$ and $`Q_m`$-invariant saddle-node plugging fold $`\sin\alpha - \mu\cos\alpha \ge 2\mathrm{Ad}_B + 2\sqrt{\mu K_v\mathrm{Ad}_B\cos\alpha}`$,
  3. the continuity-coupled convex tensile lift-off quadratic $`v_{\text{lo}} = \frac{\sigma_o BR}{2Q_m} + \sqrt{(\frac{\sigma_o BR}{2Q_m})^2 + Rg\sin\theta}`$, or
  4. the unified dimensionless $`(\alpha, \mathrm{Ad})`$ and $`(\mathrm{Fr}_R, \mathrm{Ad})`$ 4-regime stability maps linking Roberts' self-cleaning angle, Scott's Special Case (bottom + free-surface side-wall accretion), tensile clinging, and ballistic lift-off.
- **Verification Caveat:** OpenAlex metadata/abstracts do not expose full equation lists inside paywalled or repository PDFs. Before submitting a formal archival novelty claim, full-text inspection of **Roberts (2003)** (`ceat.200390024`), **Ilic, Roberts & Wheeler (2019)** (`j.ces.2019.115197`, Figshare OA link available), **Ilic (2013)** thesis (`hdl.handle.net/1959.13/1036832`), **Fang et al. (2019)** (`j.partic.2019.06.001`), and **Carr (2019)** thesis is strongly recommended.

---

## 6. Deliverables & Reproducibility Inventory

All artifacts are saved in `./01_continuum_v1_v2/`:
- `step1_baseline_errata_verification.py` — Symbolic & numerical verification of Roberts' Eqs. (10)–(48) and errata quantification (`step1_errata_summary.csv`, `fig1_baseline_and_errata.png`).
- `step2_adhesive_chute_model.py` — Continuity-enforced vs. constant-$`h`$ adhesive ODE solver, dimensionless stability maps, and low-stress steel vs. UHMW-PE simulations (`step2_continuity_vs_const_h.csv`, `step2_wettability_simulation_results.csv`, `fig2_continuity_vs_const_h.png`, `fig3_stability_regime_maps.png`, `fig4_steel_vs_uhmwpe_low_stress.png`).
- `step3_prior_art_audit.py` — OpenAlex CLI prior-art & citation-graph audit (`step3_prior_art_audit.csv`, raw JSON cache in `openalex_cache/`).
- `Path1_Adhesive_Chute_Derivation_Memo.md` — This concise derivation and verification memo.

Re-run any step via `uv`:
```powershell
uv run --with numpy --with scipy --with matplotlib --with sympy --with pandas python step1_baseline_errata_verification.py
uv run --with numpy --with scipy --with matplotlib --with sympy --with pandas python step2_adhesive_chute_model.py
uv run --with pandas python step3_prior_art_audit.py
```
