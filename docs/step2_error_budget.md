# Step 2 Numerical Error Budget

This ledger separates **integral tail truncation**, **quadrature discretization error**, **Monte Carlo sampling error**, and **algorithmic provenance / cutoff error**. None of these components can be substituted by another being small. Code implementation: `src/mecke_tail_bounds.py`; full 435-point tail-bound grid: `data/step2_mecke_tail_bounds.csv`; independent 35-digit `mpmath` and FLRW refinement audit: `scripts/step2_mecke_mpmath_audit.py` (`data/step2_mecke_mpmath_audit.json`, `data/step2_flrw_quadrature_convergence.csv`).

## 1. Analytic Outer-Tail Bounds for 1D Mecke Quadrature (`t_max = 3.1`) `[bound]`

In the 1D Mecke path (`src/mecke_integrator.py`), set $x = \epsilon \mu = t^4$, so that
$$
u = \frac{t^4}{\epsilon \bar{N}}, \qquad d\mu = \frac{4 t^3}{\epsilon}\,dt.
$$
The code omits the tail $t > T$ (with $T = 3.1$) only when $(\epsilon \bar{N} u_{\max})^{1/4} > T$. For the exact interval-volume probability densities $P(u)$, the following global envelopes hold:

| Geometry | Proven Envelope | Constant $C$ |
|---|---|---:|
| 2D Minkowski Diamond | $P(u) \le 2\ln(1/u) \le (4/e)\,u^{-1/2}$ | $4/e$ |
| 4D Minkowski Diamond | Termwise upper bound on $\sqrt{u}\,P_4(u)$ | $29 + 17/e$ |
| 4D Minkowski Truncated Past Cone | Mellin convolution $p_4(v) \le 3 v^{-1/2}$, $g(s) \le 3\sqrt{1-s}$ integrated over $z$ | $18/\sqrt{8}$ |

Hence $P(u) \le C u^{-1/2}$ for all three geometries. Writing $a_k = a_k^{(1)}$, $m_2 = 2$, $m_4 = 3$, and $\Gamma(s, x)$ for the upper incomplete Gamma function, the absolute outer-tail error satisfies
$$
|\Delta F_{\mathrm{mean}}| \le C \bar{N}^{3/2}\epsilon^{1/2+2/d}
\sum_{k=0}^{m_d}\frac{|a_k|}{k!}\,\Gamma(k + 1/2,\, T^4).
$$
For $J^1$, letting $\beta = 2 - \epsilon$, $p = k + j - r$, and
$$
c_{kjr} = \frac{|a_k a_j|\,\epsilon^{k+j}(1-\epsilon)^{k+j-2r}}{r!\,(k-r)!\,(j-r)!},
$$
the exact Poisson expansion of $W_2$ yields
$$
|\Delta J^1| \le C \bar{N}^{3/2}\epsilon^{3/2+4/d}
\sum_{k,j=0}^{m_d}\sum_{r=0}^{\min(k,j)} c_{kjr}\,\beta^{-(p+1/2)}\,\Gamma(p + 1/2,\, \beta T^4).
$$
This is an analytic tail bound (evaluated in IEEE-754 floating point; formal machine-checked interval arithmetic is not yet applied to these numbers).

### Worst-Case Tail Bounds on the Main Grid

Across $\bar{N} \in [10^1, 10^8]$, $\epsilon \in \{1, 0.5, 0.2, 0.1, 0.05\}$, and $T = 3.1$, the maximum absolute tail bounds occur at $\bar{N} = 10^8, \epsilon = 1$:

| Geometry | $\max |\Delta F_{\mathrm{mean}}|$ | $\max |\Delta J^1|$ |
|---|---:|---:|
| 2D Minkowski Diamond | $1.080 \times 10^{-25}$ | $2.248 \times 10^{-25}$ |
| 4D Minkowski Diamond | $5.369 \times 10^{-22}$ | $7.438 \times 10^{-21}$ |
| 4D Minkowski Truncated Past Cone | $9.692 \times 10^{-23}$ | $1.343 \times 10^{-21}$ |

Points with $(\epsilon \bar{N} u_{\max})^{1/4} \le T$ suffer zero truncation and are recorded as exactly `0.0` in `data/step2_mecke_tail_bounds.csv`. Note also that in `data/step2_exact_j1_scaling.csv`, 4 cells of the derived diagnostic ratio `J1_ratio_to_asymp` (2D diamond at small $\bar{N}\in\{10, 17.78\}$) are intentionally guarded with `NaN` where the large-$\bar{N}$ asymptotic formula $J^1_{\mathrm{asymp}} \le 0$ lies outside its validity range; all primary quadrature columns are finite in every row.

For $\mathrm{Cov}(N, F)$ evaluated by central finite difference with step $h = 10^{-4}$, the outer-tail error propagates as
$$
|\Delta \mathrm{Cov}_{\mathrm{FD}}| \le \frac{B_F(\bar{N} e^h) + B_F(\bar{N} e^{-h})}{2h},
$$
where $B_F$ is the bound above. Analogous propagation applies to $p_{\mathrm{eff}} = \frac{1}{2}\frac{d\ln J^1}{d\ln \bar{N}}$, subject to the additional $O(h^2)$ finite-difference discretization error.

## 2. Quadrature Discretization, Cutoff, and Sampling Error Status

| Source / Approximation | Affected Quantities | Verification Evidence | Epistemic Status |
|---|---|---|---|
| Outer Gauss–Legendre discretization (2D/4D Minkowski diamond, $n = 128/96$) | $F_{\mathrm{mean}}, S_{\mathrm{mean}}, J^1, \mathrm{Cov}, p_{\mathrm{eff}}$ | Independent 35-digit `mpmath.quad` audit (`scripts/step2_mecke_mpmath_audit.py`, 24 points across $\bar{N}\in[10, 10^8]$, $\epsilon\in\{1, 0.2, 0.05\}$): $\max|\Delta J^1/J^1| = 1.50 \times 10^{-14}$, $\max|\Delta F_{\mathrm{mean}}/F_{\mathrm{mean}}| = 1.46 \times 10^{-10}$, $\max|\Delta S_{\mathrm{mean}}/S_{\mathrm{mean}}| = 1.87 \times 10^{-5}$ (at 2D $\bar{N}=10^8$, where $S_{\mathrm{mean}}=1$ cancels $10^8$) | `[diagnostic]` high-precision numerical verification (not formal interval proof) |
| 4D Minkowski past cone inner `n_quad=64` Mellin density vs. independent 3D kink-free FLRW ($\alpha=0$) quadrature | All 4D cone Mecke quantities | Cross-check across 12 points ($\bar{N}\in[10^2, 10^8]$, $\epsilon\in\{1, 0.2, 0.05\}$): $\max|\Delta J^1/J^1| = 1.19 \times 10^{-7}$, $\max|\Delta F_{\mathrm{mean}}/F_{\mathrm{mean}}| = 2.46 \times 10^{-4}$ | `[diagnostic]` two-algorithm cross-check passed |
| FLRW 3D past-cone quadrature ($\alpha = 1$ radiation, $\alpha = 2$ matter) with exact kink-free domain splitting at $T_*(Z)$, $U_{\mathrm{cut}} = 10$ | $F_{\mathrm{mean}}, S_{\mathrm{mean}}, J^1, \mathrm{Cov}, p_{\mathrm{eff}}$ | Grid refinement ($n=32$ vs. $n=40$ across 18 points up to $\bar{N}=10^8$, `data/step2_flrw_quadrature_convergence.csv`): $\max|\Delta J^1/J^1| = 8.29 \times 10^{-9}$ ($8.8\times 10^{-15}$ / $8.7\times 10^{-16}$ at $\bar{N}=10^8, \epsilon=1$), $\max|\Delta S_{\mathrm{mean}}/S_{\mathrm{mean}}| = 2.99 \times 10^{-6}$ | `[diagnostic]` converged (`CONVERGED_DIAGNOSTIC`); resolves prior kink-induced divergence |
| 4D sparse proper-time cutoff `mu_cut = 28.0` (`src/sparse_bdg.py`) | 4D MYZ classes, $\mathrm{Var}(F)$, $1+r$ | Matched-realization checks: (i) $N=2,000$ dense vs. sparse (`mu_cut=28`): $\max|\Delta| = 7.45 \times 10^{-9}$; (ii) $N=20,000$ `mu_cut=28` vs. `mu_cut=36`: exact count diff $= 0$, $|F_{36}-F_{28}| = 0.0$; (iii) 36-point confirmatory archive check: $\max\mathrm{rel\_diff} = 7.37 \times 10^{-14}$ | `[diagnostic]` exact agreement on tested ensembles; formal analytic tail bound on 4-point covariances remains `[open]` |
| `run_myz_decomposition.py` cutoff `max_n = 1104` | All MYZ classes at $\epsilon < 1$ | Historical single-point $F$-tail estimate | `[diagnostic]` uncertified for $\epsilon \ll 1$ tail covariances |
| Confirmatory MC archive (`step2_confirmatory_*`, 3 batches $\times$ 100 realizations, 3,600 total) | $\hat{J}^1, 1+\hat{r}$ on preregistered grid | Independently audited (`docs/step2_confirmatory_independent_audit.md`): SHA-256 & arithmetic PASS; 34/36 precision gate, 36/36 one-sided 99% positivity gate, 33/36 $J^1$ 95% coverage | `[diagnostic]` finite-sample empirical evidence |
| Ultra-large-$N$ sparse MC (`step2_ultra_large_n_*`, 2D up to $10^6$, 4D up to $10^5$) | $\hat{J}^1, \Delta S, 1+\hat{r}$ | Exploratory small-$M$ ensembles ($M \in [6, 16]$) with exact MYZ decomposition and SHA-256 manifest | `[diagnostic]` exploratory scaling confirmation; wide variance-ratio CIs due to small $M$ |

**Summary assessment**: All Step 2 numerical quadrature paths (2D/4D Minkowski diamonds, 4D Minkowski past cone, and 4D FLRW radiation/matter past cones) now pass high-precision convergence and two-algorithm cross-checks (`[diagnostic]`), and 1D outer-tail truncation is analytically bounded to $\le 7.4 \times 10^{-21}$ (`[bound]`). Formal interval-arithmetic certification of Gauss–Legendre remainder terms and analytic covariance tail bounds for `mu_cut = 28` remain `[open]`.
