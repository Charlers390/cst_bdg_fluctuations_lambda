# Parallel Pure-Mathematics Task Brief (Track B — Independent of Round 23): Unconditional Curved-Spacetime Variance Lower Bound & Quantitative 4D BDG Central Limit Theorem (Task P4)

**Repository**: `D:\cst_bdg_fluctuations_lambda`  
**Parallel Isolation Contract**: This task is **100% independent of Round 23** (`docs/task_remaining_pure_math_r23.md`). Do **NOT** modify `docs/round22_pure_math_proofs.md`, `docs/round23_pure_math_proofs.md`, `scripts/task1_round22_cert.py`, or `scripts/task1_round23_cert.py`. Write your deliverables **exclusively** to:
- `docs/parallel_p4_curved_and_clt_proofs.md` (strictly English + LaTeX, `cn_chars = 0`), and
- `scripts/parallel_p4_curved_and_clt_cert.py` (in `scripts/`, NEVER in `docs/`).

**Epistemic & Arithmetic Invariants**:
- Every theorem, lemma, corollary, and numerical check MUST carry an explicit epistemic tag: `[exact]`, `[bound]`, `[conditional]`, `[diagnostic]`, or `[open]`.
- All certified constants and inequalities MUST use strictly outward-rounded 45-digit `mpmath.iv` arithmetic (zero hardcoded fudge tolerances) plus adversarial Monte Carlo / quadrature verification.

---

## 1. Strategic Motivation & Background Context

In the current manuscript architecture (`docs/step3_lambda_nogo_theorem.md` and `docs/task1_final_report.md`):
1. **Flat-diamond unconditional lower bound (`[bound]`, already proved)**: On a flat 4D Minkowski causal diamond, Last–Penrose Wiener–Itô chaos orthogonality gives $\mathrm{Var}(\tilde{S}_\epsilon^{(4)}) \ge 3.9\times 10^{-5}\,\epsilon^{5/2}\bar{N}^{3/2}$ ($\mathrm{Var}(\tilde{S})/J^1 > 1.047\times 10^{-7}$), which yields **Theorem 3.2** (`scripts/step3_deep_nogo_theorems.py`): an unconditional Dual-Crisis No-Go bound *restricted to flat 4D causal diamonds*.
2. **Two major `[conditional]` / `[diagnostic]` gaps remaining in Steps 2 & 3**:
   - **Gap A (Curved Cosmological Spacetimes — Step 3 Theorems 3.1 & 3.5)**: On curved 4D spacetimes — specifically the actual **flat FLRW / $\Lambda$CDM past lightcone** of Theorem 3.1, $dS_4$, and general globally hyperbolic 4D manifolds $(\mathcal{M}, g)$ in Theorem 3.5 (`docs/step3_lambda_nogo_theorem.md` §4.7 & §5 Item 1) — the $\bar{N}^{3/2}$ total-variance lower bound is still tagged **`[conditional]`**!
   - **Gap B (Asymptotic Gaussianity / CLT — Step 2 & Step 3 Theorem 3.3)**: Both Step 2's Gaussian fluctuation claims and Step 3 Theorem 3.3 (Dynamical Weighting / Loophole 2 No-Go) rely on $P_0(\tilde{S}_\epsilon^{(4)})$ being asymptotically Gaussian, which is currently supported *only* by finite-$\bar{N}$ Jarque–Bera Monte Carlo (`[diagnostic]`), with **zero rigorous Central Limit Theorem (`[bound]`)**!

Closing Gaps A and B upgrades the entire Step 2–Step 3 theoretical spine from `[conditional]`/`[diagnostic]` to **`[bound]`** without touching any Task 1 isolated-diagram files.

---

## 2. Normalization & Exact Definitions (Read-Only Reference)

From `src/analytic_kernels.py`, `docs/task1_final_report.md` §2, and `docs/step3_lambda_nogo_theorem.md` §1:
- On a 4D causal domain $(\mathcal{M}, g)$ of volume $V = \mathrm{vol}_g(\mathcal{M})$, let $\Phi$ be a Poisson point process with intensity measure $\mathrm{d}\mu_g = \rho\,\mathrm{d}V_g$ ($\bar{N} = \rho V$, smearing parameter $\epsilon \in (0, 1]$, $\Lambda = \epsilon\bar{N}$).
- Dimensionless 4D smeared BDG action:
  $$\tilde{S}_\epsilon^{(4)}(\Phi) = a_N(\epsilon)\,|\Phi| + \sum_{x \prec y \text{ in }\Phi} f_\epsilon^{(4)}\big(n(x, y)\big),$$
  where $a_N(\epsilon) = \frac{4}{\sqrt{6}}\epsilon$, $n(x, y) = |\Phi \cap I(x, y)|$, and
  $$f_\epsilon^{(4)}(n) = \frac{4}{\sqrt{6}}\,\epsilon^{3/2}(1 - \epsilon)^n\left[-1 + 9\,\frac{\epsilon}{1-\epsilon}n - 8\,\frac{\epsilon^2}{(1-\epsilon)^2}\binom{n}{2} + \frac{8}{3}\,\frac{\epsilon^3}{(1-\epsilon)^3}\binom{n}{3}\right]$$
  (at $\epsilon = 1$, $f_1^{(4)}(0)=-4/\sqrt{6},\; f_1^{(4)}(1)=36/\sqrt{6},\; f_1^{(4)}(2)=-64/\sqrt{6},\; f_1^{(4)}(3)=32/\sqrt{6},\; f_1^{(4)}(n)=0$ for $n \ge 4$; verify exact convention alignment against `src/analytic_kernels.py` before starting!).

---

## 3. Part 1: Unconditional Variance Lower Bound on Curved 4D Spacetimes (`[exact]` + `[bound]`)

### 3.1 Lemma P4-0: Exact First & Second Difference Operators and Last–Penrose Chaos Projection (`[exact]`)
1. Derive and verify symbolically (and numerically against finite-Poisson MC on small causal sets) the **exact** Mecke difference formulas on any causal domain $(\mathcal{M}, \mu_g)$:
   - First difference $D_x \tilde{S}_\epsilon^{(4)}(\Phi) := \tilde{S}_\epsilon^{(4)}(\Phi \cup \{x\}) - \tilde{S}_\epsilon^{(4)}(\Phi)$ for $x \in \mathcal{M}$.
   - Second difference $D_{x,y}^2 \tilde{S}_\epsilon^{(4)}(\Phi) := D_x D_y \tilde{S}_\epsilon^{(4)}(\Phi)$ for $x, y \in \mathcal{M}$:
     - Prove that $D_{x,y}^2 \tilde{S}_\epsilon^{(4)}(\Phi) \equiv 0$ unless $(x \prec y)$, $(y \prec x)$, or $\exists\, u, v \in \Phi$ with $u \in I^-(x)\cap I^-(y)$ and $v \in I^+(x)\cap I^+(y)$.
     - For $x \prec y$, write the **exact 4-term formula** for $\psi_2(x, y) := \mathbb{E}[D_{x,y}^2 \tilde{S}_\epsilon^{(4)}(\Phi)]$:
       $$\psi_2(x, y) = g_0\big(\epsilon\mu_g(I(x,y))\big) + \rho\int_{I^+(y)\cap\mathcal{M}} g_1\big(\epsilon\mu_g(I(x,v))\big)\,\mathrm{d}V_g(v) + \rho\int_{I^-(x)\cap\mathcal{M}} g_1\big(\epsilon\mu_g(I(u,y))\big)\,\mathrm{d}V_g(u) + \rho^2\iint_{(I^-(x)\cap\mathcal{M})\times(I^+(y)\cap\mathcal{M})} g_2\big(\epsilon\mu_g(I(u,v))\big)\,\mathrm{d}V_g(u)\,\mathrm{d}V_g(v),$$
       where $g_k(\lambda) := \mathbb{E}_{N\sim\mathrm{Poi}(\lambda/\epsilon)}[\Delta^k f_\epsilon^{(4)}(N)]$ are **exact closed-form elementary polynomials times $\epsilon^{3/2 + k} e^{-\lambda}$**! (Compute $g_0, g_1, g_2$ explicitly in SymPy and verify against direct Poisson sums to `< 1e-15`.)
2. By Last–Penrose Wiener–Itô chaos orthogonality (Last & Penrose 2011, *Probab. Theory Relat. Fields* 150, 663–690), for **every** measurable subset $\Omega \subseteq \{(x, y) \in \mathcal{M}^2 : x \prec y\}$:
   $$\mathrm{Var}\big(\tilde{S}_\epsilon^{(4)}\big) \ge V_1(\mathcal{M}) + V_2(\mathcal{M}) \ge \rho^2 \iint_{\Omega} \big(\psi_2(x, y)\big)^2\,\mathrm{d}V_g(x)\,\mathrm{d}V_g(y).$$

### 3.2 Theorem P4-1a: Unconditional Variance Lower Bound & Dual-Crisis No-Go on Conformally Flat Cosmological Past Lightcones (FLRW / $\Lambda$CDM / $dS_4$) (`[bound]`)
Consider any conformally flat 4D cosmological spacetime $\mathrm{d}s^2 = a(\eta)^2(-\mathrm{d}\eta^2 + \mathrm{d}\mathbf{x}^2)$ on a past lightcone $\mathcal{M} = J^-(p_0) \cap \{\eta \ge \eta_{\mathrm{in}}\}$ (with conformal apex $p_0 = (\eta_0, \mathbf{0})$, $H_c := \eta_0 - \eta_{\mathrm{in}} > 0$), where $a(\eta) > 0$ is smooth/continuous.
1. **Exploit Exact Conformal Invariance + Future-Boundary Collar Geometry**:
   - Because $x \prec_g y \iff x \prec_\eta y$ identically, choose a near-future null-boundary collar $\Omega \subset J^-(p_0)$ inside a top conformal slice $\eta \in [\eta_1, \eta_0]$ on which $a_{\min} \le a(\eta) \le a_{\max}$ (e.g., for Planck 2018 $\Lambda$CDM on $z \in [0, 0.5]$, $a(\eta) \in [2/3, 1]$ with exact ratio $a_{\min}/a_{\max} = 2/3$!).
   - **Key geometric trick to tame all 3 parasitic terms in $\psi_2(x, y)$**:
     Choose $(x, y) \in \Omega$ near the **future null boundary $\partial^+ J^-(p_0)$** (or near the future apex $p_0$ / boosted null strip along $\partial^+ J^-(p_0)$!) so that:
     - Every $v \in I^+(y) \cap J^-(p_0)$ is trapped inside the thin future boundary layer between $y$ and $\partial^+ J^-(p_0)$, making $\rho\,\mathrm{vol}_g(I^+(y) \cap J^-(p_0)) \le \delta_+ \ll 1$ (`g_1(y->v)` and `g_2(u,v)` terms become tiny!), while
     - Simultaneously, either choose $(x, y)$ in a boosted collar where $\epsilon\mu_g(I(x, y)) \in [\lambda_a, \lambda_b]$ makes $|g_0(\lambda)|$ bounded away from zero AND control the past integral $\rho\int_{I^-(x)\cap\mathcal{M}} g_1(\epsilon\mu_g(I(u,y)))\,\mathrm{d}V_g(u)$ (using exact exponential decay $|g_1(\lambda)| \le C_1\epsilon^{5/2}(1+\lambda^3)e^{-\lambda}$ together with $a(\eta)^4 \ge a_{\min}^4$ on the top slice and exact causal monotonicity $\mu_g(I(u,y)) \ge \mu_g(I(u', y))$ for $u \prec u' \prec x$ inside the top slice!), **OR** use $V_1(\mathcal{M})$ near $\partial^+ J^-(p_0)$ / $\partial^- \mathcal{M}$ if cleaner!
     *(Be 100% rigorous: do NOT drop the deep-past region $\eta_u < \eta_1$ without proving its exact exponential tail bound via $\mu_g(I(u, y)) \ge \mu_g(I(u, y) \cap \{\eta \ge \eta_1\})$!)*
2. **Certify in 45-digit `mpmath.iv`**:
   - Prove an explicit, non-asymptotic inequality valid for all $\epsilon \in (0, 1]$ and $\Lambda = \epsilon\bar{N} \ge \Lambda_0$:
     $$\mathrm{Var}_{\mathcal{M}}(\tilde{S}_\epsilon^{(4)}) \ge c_{\mathrm{cone}}(a_{\min}/a_{\max}, f_{\mathrm{slice}})\,\epsilon^{5/2}\,\bar{N}^{3/2},$$
     with a strictly positive constant certified in 45-digit `mpmath.iv`.
   - Evaluate this bound explicitly for the **Planck 2018 flat $\Lambda$CDM past lightcone** ($\bar{N}_0 = 1.0125\times 10^{240}$, `src/lambda_phase_diagram.py`), producing the **first 100% unconditional `[bound]` values** of $\delta\Lambda_{\mathrm{local}}/\Lambda_{\mathrm{obs}}$ and $\ell_k^*/\ell_p$ directly on the curved $\Lambda$CDM past lightcone (upgrading Step 3 Theorem 3.1's core conclusion from `[conditional]` to `[bound]`)!

### 3.3 Theorem P4-1b: General Globally Hyperbolic 4D Spacetimes via Causal-Cone Metric Envelope (`[bound]`)
Upgrade Step 3 **Theorem 3.5** from `[conditional]` to **`[bound]`**:
- Let $(\mathcal{M}, g)$ be any smooth 4D globally hyperbolic Lorentzian manifold, and suppose $\mathcal{U} = I_g(q_0, p_0) \subseteq \mathcal{M}$ (or a causal past cone $J_g^-(p_0) \cap J_g^+(\Sigma)$) admits coordinates in which the metric is sandwiched between two flat Lorentzian cones $g_{\eta_-} \preceq g \preceq g_{\eta_+}$ (opening angles $1 - \theta \le c_{\mathrm{cone}} \le 1 + \theta$) and volume element $(1 - \delta_V)\,\mathrm{d}^4 x \le \mathrm{d}V_g \le (1 + \delta_V)\,\mathrm{d}^4 x$ for explicit small $\theta, \delta_V > 0$ (which holds on every small RNC Alexandrov diamond of proper height $\tau_0$ with $|\mathrm{Riem}|\tau_0^2 \le \eta_0^2$ by standard Lorentzian comparison geometry!).
- Prove an explicit non-perturbative constant $\theta_{\max}, \delta_{V,\max} > 0$ and $c_{\mathrm{GH}} > 0$ (certified in `mpmath.iv`) such that for any causal set functional evaluated on $\mathcal{U}$ (and, when $\mathcal{U}$ sits at the future apex of $\mathcal{M} = J_g^-(p_0)$ with lower volume-growth control on deep-past intervals, on all of $\mathcal{M}$),
  $$\mathrm{Var}(\tilde{S}_\epsilon^{(4)}) \ge c_{\mathrm{GH}}\,\epsilon^{5/2}\,(\rho\,\mathrm{vol}_g(\mathcal{U}))^{3/2}.$$

---

## 4. Part 2: Quantitative 4D BDG Central Limit Theorem via Second-Order Poincaré Inequality (`[bound]`)

### 4.1 Mathematical Framework
Recall **Theorem 1.1 of Last, Peccati & Schulte (2016, *Probab. Theory Relat. Fields* 165, 667–723)** for any square-integrable Poisson functional $F \in \mathrm{dom}(D)$ with $\sigma^2 := \mathrm{Var}(F) > 0$ and $\widehat{F} := (F - \mathbb{E}F)/\sigma$:
$$d_W\big(\widehat{F},\; \mathcal{N}(0, 1)\big) \le \gamma_1 + \gamma_2 + \gamma_3,$$
where:
$$\gamma_1 := \frac{2}{\sigma^2}\left[\iiint_{\mathcal{M}^3} \big(\mathbb{E}[(D_x F)^2 (D_y F)^2]\big)^{1/2} \big(\mathbb{E}[(D_{x,z}^2 F)^2 (D_{y,z}^2 F)^2]\big)^{1/2}\,\mathrm{d}\mu(x)\,\mathrm{d}\mu(y)\,\mathrm{d}\mu(z)\right]^{1/2},$$
$$\gamma_2 := \frac{\sqrt{\pi/2}}{\sigma^2}\left[\iiint_{\mathcal{M}^3} \mathbb{E}[(D_{x,z}^2 F)^2 (D_{y,z}^2 F)^2]\,\mathrm{d}\mu(x)\,\mathrm{d}\mu(y)\,\mathrm{d}\mu(z)\right]^{1/2}, \qquad \gamma_3 := \frac{1}{\sigma^3}\int_{\mathcal{M}} \mathbb{E}\big[|D_x F|^3\big]\,\mathrm{d}\mu(x)$$
(and the analogous Kolmogorov distance bound $d_K(\widehat{F}, \mathcal{N}(0,1))$).

### 4.2 Theorem P4-2: Rigorous Scaling & Quantitative CLT for $\tilde{S}_\epsilon^{(4)}$ on 4D Causal Diamonds (`[bound]`)
1. **Careful Lorentz-Boost Scaling Analysis of $D_x \tilde{S}_\epsilon^{(4)}$ and $D_{x,y}^2 \tilde{S}_\epsilon^{(4)}$**:
   - **CRITICAL CAUTION (Do NOT make a naive geometric-graph locality assumption!)**: Unlike Euclidean geometric graphs where stabilization radius is compact in $\mathbb{R}^d$, in Lorentzian geometry the hyperboloid shell $\{y \succ x : \rho\,\mathrm{vol}(I(x, y)) \lesssim \epsilon^{-1}\}$ is **non-compact along Lorentz boosts**, giving $\mu(\{y \succ x : \epsilon\mu(I(x,y)) \lesssim 1\}) \sim \epsilon^{-1}\ln\Lambda$ (or boundary-weighted boost logs)!
   - Bound the $p$-th moments ($p = 2, 3, 4$) of $|D_x \tilde{S}_\epsilon^{(4)}|$ and $|D_{x,y}^2 \tilde{S}_\epsilon^{(4)}|$ **rigorously** on the 4D Minkowski causal diamond (and conformally flat cone), explicitly tracking all $\ln\Lambda$ boost factors and $(u, v)$ boundary weights!
2. **Prove Explicit Quantitative Convergence Rate (`[bound]`)**:
   - Combine your upper bounds on $\gamma_1, \gamma_2, \gamma_3$ (substituting the already-proved unconditional denominator $\sigma^2 \ge 3.9\times 10^{-5}\,\epsilon^{5/2}\Lambda^{3/2}$ on the 4D diamond, and Theorem P4-1a on the curved cone!) to establish whether $\gamma_1 + \gamma_2 + \gamma_3 \to 0$ as $\Lambda = \epsilon\bar{N} \to \infty$, and prove the **exact power-law + logarithmic rate**:
     $$d_W\!\left(\frac{\tilde{S}_\epsilon^{(4)} - \mathbb{E}\tilde{S}_\epsilon^{(4)}}{\sqrt{\mathrm{Var}(\tilde{S}_\epsilon^{(4)})}},\; \mathcal{N}(0, 1)\right) \le C_{\mathrm{CLT}}(\epsilon)\,\Lambda^{-\alpha_{\mathrm{CLT}}}(\ln\Lambda)^{\beta_{\mathrm{CLT}}}$$
     with explicit $\alpha_{\mathrm{CLT}} > 0$, $\beta_{\mathrm{CLT}} \ge 0$, and explicit (or order-explicit) $C_{\mathrm{CLT}}(\epsilon)$!
   - *(Epistemic honesty rule: If a naive Cauchy–Schwarz application inside $\gamma_1$ loses a power of $\Lambda$ because of boost shells, check whether conditioning / tighter 4th-moment causal-chain counting recovers $\alpha_{\mathrm{CLT}} > 0$ — e.g. $\alpha_{\mathrm{CLT}} = 1/4$ up to logs — and verify the empirical scaling of $\mathbb{E}|D_x \tilde{S}|^4$ and $\mathbb{E}|D_{x,y}^2 \tilde{S}|^4$ via direct Monte Carlo in your script so there is ZERO guesswork!)*
3. **Corollary P4-2a (Rigorous Upgrade of Step 3 Theorem 3.3 Dynamical Weighting No-Go, `[bound]`)**:
   - Show how the quantitative Wasserstein / Kolmogorov CLT bound (or a direct Poisson concentration / characteristic-function bound) rigorously implies non-vanishing reweighted fluctuations / Lorentzian phase decoherence without assuming exact Gaussianity of $P_0(\tilde{S}_\epsilon^{(4)})$.

---

## 5. Mandatory Verification & Deliverables Checklist

1. **`docs/parallel_p4_curved_and_clt_proofs.md` (`cn_chars = 0`)**:
   - Complete step-by-step proofs of Lemma P4-0 (`[exact]`), Theorem P4-1a (`[bound]`, curved FLRW/$\Lambda$CDM/$dS_4$ unconditional No-Go), Theorem P4-1b (`[bound]`, general globally hyperbolic metric-envelope lower bound), Theorem P4-2 (`[bound]`, quantitative 4D BDG CLT), and Corollary P4-2a.
   - Explicit table comparing the new unconditional curved $\Lambda$CDM No-Go numbers ($\delta\Lambda_{\mathrm{local}}/\Lambda_{\mathrm{obs}}$, $\ell_k^*/\ell_p$) against Step 3 Theorem 3.1 (`[conditional]`) and Theorem 3.2 (flat diamond `[bound]`).
2. **`scripts/parallel_p4_curved_and_clt_cert.py` (in `scripts/`, NOT `docs/`)**:
   - SymPy verification of $g_0(\lambda), g_1(\lambda), g_2(\lambda)$ in Lemma P4-0 + direct finite-Poisson MC cross-check of $\psi_2(x, y) = \mathbb{E}[D_{x,y}^2 \tilde{S}_\epsilon^{(4)}]$.
   - Pure 45-digit `mpmath.iv` certification of Theorem P4-1a (including explicit Planck 2018 $\Lambda$CDM past-lightcone unconditional bounds) and Theorem P4-1b.
   - Direct Monte Carlo verification of the scaling of $\mathbb{E}[|D_x \tilde{S}_\epsilon^{(4)}|^4]$, $\mathbb{E}[|D_{x,y}^2 \tilde{S}_\epsilon^{(4)}|^4]$, and $\gamma_1, \gamma_2, \gamma_3$ across multiple $\bar{N}$ values + verification of all intermediate inequalities in Theorem P4-2.
