# Task Specification: Publication-Grade Polishing, Step 2/3 Rigor, Figures & Reproducibility Package

> **Purpose**: Comprehensive, referee-proof execution specification for all **non-pure-math** work required to elevate `D:\cst_bdg_fluctuations_lambda` (Task 1 + Step 2 + Step 3) to **top-tier journal standards** (*Phys. Rev. D* / *Class. Quantum Grav.* / *JHEP* for Physics/Cosmology, and *Commun. Math. Phys.* / *Ann. Henri Poincaré* for Mathematical Physics).

---

## 1. Immediate Engineering & Documentation Sync

1. **Integrate Round 14 into `docs/task1_final_report.md`**:
   - Document the verified Round 14 certificate (`scripts/task1_round14_kappa1_past_25.py`, exit code `0`, `1796.3s`): 8 narrow slabs covering `[15.5, 25.0]` with 45-digit `mpmath.iv` interval arithmetic, proving $\kappa_1(L) < 0$ on ALL of $(0, 25.0] \cup [1.140\times 10^{26}, \infty)$ (strictly past $L_0(1) \approx 23$).
   - Enforce strict English + LaTeX (`cn_chars = 0`) across all `docs/` files.
2. **Full Regression & Spot-Check Audit**:
   - Run the complete `pytest` suite (`47+` tests) and add a unit test auditing `results/round14_exact_moments_cache.pkl` and the 2nd-order Taylor centered-form evaluator against 45-digit `mpmath.iv`.

---

## 2. Step 2 Rigor & Referee-Proofing (BDG Fluctuations, MYZ Decomposition & Multi-Geometry Numerics)

Every item below must be addressed quantitatively with explicit error bars, residual bounds, and reproducible scripts:

### 2.1 Bulk vs. Curvature vs. Null-Boundary Isolation
- Explicitly decompose the variance and mean action into **bulk curvature** vs. **null-boundary / corner** contributions (referencing Gibbons–Hawking–York / Jubb–Sorkin / Buck–Dowker–Jubb–Surya boundary terms).
- Using the 5-geometry Mecke quadrature dataset (2D/4D Minkowski diamonds, 4D past lightcone, 4D FLRW radiation- and matter-dominated past lightcones up to $\bar{N} = 10^8$), quantify the fractional curvature shift $\big(\mathrm{Var}_{\mathrm{FLRW}} - \mathrm{Var}_{\mathrm{Mink}}\big)/\mathrm{Var}_{\mathrm{Mink}}$ as a function of $H_0 \tau$ and $\bar{N}$, proving that the scaling $p_{\mathrm{eff}} \to 3/4$ ($\Delta S \propto \bar{N}^{3/4}$) is robust across curved cosmological backgrounds and not a flat-space boundary artifact.

### 2.2 MYZ 6-Term Cancellation & Statistical Diagnostics
- Quantify the **cancellation ratio** $\frac{S_1 + S_2 + S_3}{|2 S_4 + S_6|}$ across $\epsilon \in \{1, 0.5, 0.2, 0.1, 0.05\}$ and $\bar{N}$, explicitly documenting floating-point / Monte Carlo precision loss as $\epsilon \to 0$.
- For all 3,600-realization confirmatory ensembles, report:
  - Bootstrap / jackknife 95% confidence intervals on each of the 6 MYZ terms ($J^1, J^2, J^3, J^4, J^6_{\mathrm{c}}$) and their sum;
  - Higher-moment / distribution diagnostics (skewness, excess kurtosis, heavy-tail check) to confirm whether the action fluctuation distribution is Gaussian or non-Gaussian at finite $\bar{N}$ and small $\epsilon$.

### 2.3 Exact Mecke Quadrature & Sparse-Sprinkling Error Certification
- **Mecke quadrature ($\bar{N} \le 10^8$)**: Report explicit outer-tail truncation bounds, quadrature order convergence (GL-$n$ vs. GL-$2n$), and maximum relative discrepancy against 35-digit `mpmath` reference evaluations for all 5 geometries.
- **Sparse sprinkling (Milestone M3: $\bar{N} = 10^6$ in 2D, $\bar{N} = 10^5$ in 4D)**:
  - Verify estimator unbiasedness and report exact $\chi^2 / \mathrm{dof}$ comparing pure power-law fits $\Delta S = A \bar{N}^p$ against log-corrected fits $\Delta S = A \bar{N}^{3/4}(\ln \bar{N})^\gamma$ and two-term subleading fits $A \bar{N}^{3/4} + B \bar{N}^{1/2}$.
  - Clearly rule out alternative exponents ($p = 1/2, 2/3, 5/6$) at $> 5\sigma$ significance.

### 2.4 Dimensional ($d=2$ vs $d=4$) & Smearing-Kernel Sensitivity
- Present a clean side-by-side comparison of $d=2$ vs. $d=4$ scaling exponents and $\epsilon$-dependence.
- Discuss sensitivity to the choice of BDG smearing function $f(\epsilon)$ (standard Belenchia–Benincasa–Dowker exponential smearing vs. compactly supported or higher-order moment-cancelling kernels).

---

## 3. Step 3 Rigor & Referee-Proofing (Exact Lock-Step Identity & Dual-Crisis No-Go Theorem)

### 3.1 Formal Axiomatic Statement of Theorem 3.1
- State **Theorem 3.1 (Dual-Crisis No-Go Theorem)** with crystal-clear, numbered hypotheses:
  - (H1) Kinematic Poisson sprinkling of density $\rho = \ell_p^{-4}$ on a 4D Lorentzian manifold of horizon volume $V = \bar{N}\ell_p^4$;
  - (H2) Standard non-local BDG action $S_{\ell_k}$ with smearing scale $\ell_k = \epsilon^{-1/4}\ell_p \ge \ell_p$;
  - (H3) Action-sourced cosmological constant fluctuation $\delta\Lambda$ linked to $\Delta S$;
  - (H4) Simultaneous demand of classical GR continuum limit ($\Delta S / \langle S \rangle \ll 1$) and natural Everpresent $\Lambda$ ($\delta\Lambda \sim \Lambda_{\mathrm{obs}} \sim V^{-1/2}$).
- Derive the exact incompatibility bound in the $(\bar{N}, \ell_k)$ phase plane with explicit dimensionless prefactors, showing the exact separation in orders of magnitude between the two regimes.

### 3.2 Exhaustive Loophole & Escape-Route Analysis
Dedicate a full subsection (*Scope, Loopholes, and Escape Routes*) rigorously analyzing every possible way to evade Theorem 3.1:
1. **Sorkin's Volume-Fluctuation Everpresent $\Lambda$**: Distinguish action-sourced $\delta\Lambda$ from unimodular volume-fluctuation $\delta\Lambda \sim \pm V^{-1/2}$ (conjugate to $N \pm \sqrt{N}$); explain why Theorem 3.1 rules out the action-sourced mechanism while leaving pure volume-fluctuation models constrained by separate observational bounds (e.g., Zwane–Afshordi–Sorkin / Das–Nasiri–Yazdi).
2. **Dynamical / Non-Poisson Measure**: Analyze whether replacing kinematic Poisson sprinkling with the full quantum path-integral weight $e^{i S/\hbar}$ or Euclidean $e^{-\beta S}$ could dynamically suppress $\Delta S$ without fine-tuning.
3. **Higher-Order Moment-Cancelling Smearing Kernels**: Analyze whether generalized non-local kernels with additional vanishing moments can alter the $\epsilon$-scaling of $\Delta S$ and at what cost to locality/stability.
4. **Epoch-Dependent / Running $\ell_k(t)$**: Test whether allowing $\ell_k(t) \propto H(t)^{-\alpha}$ can track the crossover scale $\ell_k^* \propto \ell_p \bar{N}^{1/20}$, and check consistency with BBN, CMB, and late-time expansion history.
5. **Bare $\Lambda_0$ Cancellation**: Explain why introducing a fine-tuned bare $\Lambda_0$ violates the naturalness premise of Everpresent $\Lambda$.

### 3.3 Exact Lock-Step Identity ($c_R$) Epoch Evolution & Cosmological Uncertainty Propagation
- Compute the redshift / epoch evolution $c_R(z) = \frac{\delta\Lambda(z)/\Lambda_{\mathrm{EP}}(z)}{\Delta S(z)/\langle S(z)\rangle}$ across radiation-dominated ($z \gg z_{\mathrm{eq}}$), matter-dominated, and $\Lambda$-dominated ($z \lesssim 0.5$) epochs, confirming whether $c_R(z) \sim O(1)$ holds universally across cosmic history.
- Propagate observational uncertainties in Planck 2018 $\Lambda$CDM parameters — including the **Hubble tension** ($H_0 = 67.4$ vs. $73.0\;\mathrm{km\,s^{-1}\,Mpc^{-1}}$), $\Omega_m$, $\Omega_\Lambda$, and UV cutoff epoch ($z_{\max} \to \infty$ vs. reheating / Planck era) — into $\bar{N}_0 \approx 1.01\times 10^{240}$ and $\ell_k^*$, proving that the No-Go conclusion is completely insensitive (by $> 100$ orders of magnitude) to cosmological parameter uncertainties.

---

## 4. Literature & Convention Alignment Table

Provide a dedicated 1-page cross-reference table aligning every symbol, normalization factor ($2/\sqrt{6}$, $\ell_k$, $\epsilon$, $H_0'$, $S_1\dots S_6$ vs. $J^1\dots J^6_{\mathrm{c}}$), and physical claim against:
- Benincasa & Dowker (2010), *Phys. Rev. Lett.* **104**, 181301;
- Belenchia, Benincasa & Dowker (2016), *Class. Quantum Grav.* **33**, 245018;
- Moradi, Yazdi & Zilhão (2025), *Class. Quantum Grav.* **42**, 045017 (`arXiv:2407.03395`) — explicitly crediting MYZ for the 6-term correlation formalism while delineating our original numerical, scaling, and No-Go contributions.

---

## 5. Two-Paper Publication Architecture & Manuscript Structure

Split into two cleanly scoped manuscripts for maximum impact and fastest path to publication:
- **Paper A (Physics & Cosmology — Target: *PRD* or *CQG*)**: Step 2 + Step 3 + summary of Task 1 analytical theorems. Ready to submit without waiting for the $(25, 1.14\times 10^{26})$ gap to close.
- **Paper B (Mathematical Physics — Target: *CMP* / *AHP* / *J. Math. Phys.*)**: Full rigorous proof architecture of Task 1 (Theorems 4.1–4.11 + Round 14 + closure of `docs/task_pure_math_derivations.md`).

Restructure chronological round-by-round reports into standard REVTeX 4.2 (`prd`) / `iopart` (`cqg`) LaTeX format:
*Abstract $\to$ Introduction $\to$ Setup & Conventions $\to$ Main Theorems $\to$ Analytical Proof Architecture $\to$ Multi-Geometry Quadrature & Ensemble Verification $\to$ Exact Lock-Step Identity & Dual-Crisis No-Go Theorem $\to$ Scope, Loopholes & Cosmological Sensitivity $\to$ Discussion & Outlook*.

---

## 6. Publication-Grade Vector Figures (PDF/EPS, Colorblind-Safe)

1. **Fig. 1**: $(\bar{N}, \ell_k)$ Dual-Crisis Phase Diagram (classical GR region, natural Everpresent $\Lambda$ band, empty intersection, Planck 2018 $\Lambda$CDM benchmark $\bar{N}_0 \approx 1.01\times 10^{240}$).
2. **Fig. 2**: MYZ 6-term decomposition ($J^1, J^2, J^3, J^4, J^6_{\mathrm{c}}$) and cancellation ratio across $\epsilon \in \{1, 0.5, 0.2, 0.1, 0.05\}$ with 95% bootstrap CIs.
3. **Fig. 3**: Effective scaling exponent $p_{\mathrm{eff}}(\bar{N}) \to 3/4$ up to $\bar{N} = 10^6$ (2D) and $\bar{N} = 10^5$ (4D) with $\chi^2/\mathrm{dof}$ fit comparison.
4. **Fig. 4**: 5-geometry Mecke quadrature comparison (Minkowski vs. FLRW radiation/matter past lightcones) up to $\bar{N} = 10^8$ + fractional curvature shift inset.
5. **Fig. 5**: $L^3\kappa_1(L)$ on $(0, \infty)$ showing certified $(0, 25.0]$, $L_0(1) \approx 23$, and certified asymptotic tail.
6. **Fig. 6**: Exact Lock-Step ratio $c_R(z)$ evolution across radiation, matter, and $\Lambda$-dominated epochs.
7. **Fig. 7**: Ensemble distribution diagnostics (histogram + Gaussian overlay + skewness/kurtosis vs. $\bar{N}$).

---

## 7. Clean Reproducibility Artifact (Zenodo / GitHub Release)

1. Strip all scratch/backup files (`*.bak*`, ad-hoc scripts) from the release branch.
2. Provide a single `reproduce_paper.py` entry point with fixed RNG seeds, pinned `requirements.txt`, and a `README.md` mapping every theorem certificate, table, and figure to its exact command and runtime.
3. Archive on Zenodo with a persistent DOI cited in the manuscript.
