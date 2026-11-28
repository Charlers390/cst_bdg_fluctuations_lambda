# Parallel Pure-Mathematics Task Brief (Track B, Round 2 — Task P4-R2): Rigorous Closure of 4D BDG CLT Moment Bounds, Globally Hyperbolic Envelope Fix, and Explicit $C_{\mathrm{CLT}}$ & Multi-Slab $\Lambda$CDM Optimization

**Repository**: `D:\cst_bdg_fluctuations_lambda`  
**Environment**: Windows PowerShell 5 (chain commands with `;`, NOT `&&`); Python interpreter: `& 'D:\Program Files (x86)\python-3.9.7\python.exe'` (`numpy`, `scipy`, `sympy`, `mpmath`, `pytest`, 16 CPU cores).  
**Parallel Isolation Contract**: Remain **100% decoupled from Round 23** (`docs/task_remaining_pure_math_r23.md`). Do **NOT** touch any `round22_*`, `round23_*`, `task1_round22_*`, or `task1_round23_*` files. Write deliverables **only** to:
- `docs/parallel_p4_curved_and_clt_proofs.md` (update in place; strictly English + LaTeX, `cn_chars = 0`), and
- `scripts/parallel_p4_curved_and_clt_cert.py` (move out of `docs/` into `scripts/` and delete `docs/parallel_p4_curved_and_clt_cert.py`!).

---

## 1. Summary of Independent Audit of Track B Round 1

| Component | Audit Verdict | Details |
|---|---|---|
| **Lemma P4-0, Lemma P4-1, Lemma P4-2** | **PASSED (`[exact]`)** | Exact $P_0, P_1, P_2$, 4-term $\psi_2(x,y)$ Mecke formula (`7.55e-15` vs Poisson sums, `0.79 sigma` vs MC), universal interval additivity/disjointness, and exact spacelike bound $\tau_\eta(u,v)^2 > s^2(x,z)$ are 100% verified. |
| **Theorem P4-1a (Curved FLRW / $\Lambda$CDM / $dS_4$ Past Lightcones)** | **CORE PROOF PASSED (`[bound]`)** | Every step of the 3-zone proof (including Big Bang $a(0)=0$ affine chord $u'$ and exact disjointness $I(u',y) \cap (I(x,v)\setminus I(x,y)) = \emptyset$) is 100% airtight (`c_cone >= 1.6154e-16`). Needs minor Step 3 convention alignment (`Omega_r0` + factor of 2 in $S_\Lambda$). |
| **Theorem P4-1b (General Globally Hyperbolic Envelope)** | **2 BUGS CAUGHT (Needs Fix)** | **Bug B1**: Core $|t_y|\le\tau_0/8$, $|\mathbf{x}_y|\le(1-\theta)\tau_0/8$ with $t_y - t_x \le \tau_0/4$ lets $|t_x| + |\mathbf{x}_x|/(1-\theta)$ reach $\frac{3}{4}\tau_0 > \frac{1}{2}\tau_0$ (exiting $I_{\eta_-}(q_0, p_0)$!). **Bug B2**: Subtracting two-sided $(1\pm\delta_I)$ interval-volume bounds loses $-2\delta_I\frac{\pi}{24}\tau_g(x,y)^4$ when lower-bounding $\mathrm{vol}_g(I_g(x,v)\setminus I_g(x,y))$, and requires an explicit coordinate metric-tensor envelope $\|g_{\mu\nu}-\eta_{\mu\nu}\|_{\mathrm{op}} \le \varepsilon_g$. |
| **Theorem P4-2 (Quantitative 4D BDG CLT)** | **CRITICAL PROOF GAP CAUGHT (Must Fix)** | **Bug C1**: Pointwise Inequality Eq. (456), $\mathbb{E}[(D_{x,z}^2 F)^2] \le K_2 e^{-c_2\lambda_{\mathrm{eff}}}(1+\ln_+\lambda_{\mathrm{eff}}^{-1})^2$ and $\mathbb{E}[(D_{x,z}^2 F)^4] \le K_4 e^{-c_4\lambda_{\mathrm{eff}}}(1+\ln_+\lambda_{\mathrm{eff}}^{-1})^4$, is **FALSE** as $x \to z$! Adversarial MC at $x=(-10^{-4},\mathbf{0}), z=(+10^{-4},\mathbf{0})$ ($\epsilon=1$) across $\bar{N}\in\{100,400,1600\}$ gives $\mathbb{E}[(D_{x,z}^2 F)^2] = 1.08\times 10^5 \to 3.96\times 10^5 \to 1.53\times 10^6$ ($\Theta(\Lambda^1)$!) and $\mathbb{E}[(D_{x,z}^2 F)^4] = 5.80\times 10^{10} \to 4.22\times 10^{11} \to 8.10\times 10^{12}$ ($\Theta(\Lambda^2)$!). **Bug C2**: Both Eq. (440) and Eq. (456) were asserted in prose without line-by-line Mecke moment proofs. |

---

## 2. Priority 1 (Mandatory Rigor Closure): Fix Bugs C1, C2, B1, B2, A1, D1

### 2.1 Task P4-R2.1: Complete, Line-by-Line Rigorous Proof of Theorem P4-2 (Closing Bugs C1 & C2) (`[bound]`)
Why did Eq. (456) fail at unboosted near-coincident points $x \to z$, and why does the 4D BDG CLT **still hold**?
- At small Euclidean/lab separation $\Delta t = |t_z - t_x| \to 0$, $\Sigma_+(x,z) = \sum_{v \succ z}\Delta f_\epsilon(n(x,v))$ and $\Sigma_{+-}(x,z)$ behave like the future/enclosing link sums at a single vertex, where a single point sprinkled at distance $\sim \Lambda^{-1/4}$ shadows a cone of $\Theta(\Lambda^{1/2})$ future links — hence $\mathbb{E}[(D_{x,z}^2 F)^2] = \Theta(\Lambda)$ and $\mathbb{E}[(D_{x,z}^2 F)^4] = \Theta(\Lambda^2)$!
- **Crucially**, that $\Theta(\Lambda)$ / $\Theta(\Lambda^2)$ spike depends on **lab separation $\Delta t = |t_z - t_x|$** (whose 4D volume is $O((\Delta t)^4)$, with **zero** Lorentz-boost enhancement!), NOT solely on the Lorentz-invariant $\lambda_{\mathrm{eff}}(x, z)$! When $\Delta t \sim O(1)$ and $\tau(x, z) \to 0$ (boosted near-null separation), $(v - x)^2$ grows rapidly in almost all directions!

**Requirements for the corrected proof of Theorem P4-2**:
1. **Delete the false pointwise inequality Eq. (456)** and replace Step 3 with a **complete, step-by-step Mecke / diagram expansion proof** (zero unproved prose assertions!) of upper bounds on:
   - $|\mathbb{E}[D_x F]|$ for all $x \in \mathcal{M}$ (note: on the flat 4D diamond, $\mathbb{E}[S_2(x)] = \frac{4}{\sqrt{6}}\epsilon^{1/2}\varphi_\Lambda(x)$ where $\varphi_\Lambda$ is uniformly bounded, or bound $|\mathbb{E}[D_x F]|$ directly on both the diamond and truncated cone!),
   - $\int_{\mathcal{M}} \mathbb{E}[(D_{x,z}^2 F)^2]\,\mathrm{d}\mu(x)$ and $\int_{\mathcal{M}} \mathbb{E}[(D_{x,z}^2 F)^4]\,\mathrm{d}\mu(x)$ (or directly the integrals appearing in $\gamma_1, \gamma_2$, plus $\int_{\mathcal{M}} \mathbb{E}[(D_x F)^4]\,\mathrm{d}\mu(x)$ via the Poisson $L^4$ Poincaré inequality!).
   *(Tip: Use the exact bound $|f_\epsilon^{(4)}(n)|, |\Delta^k f_\epsilon^{(4)}(n)| \le C_k \epsilon^{3/2+k} e^{-c_0 \epsilon n}$ for some explicit $c_0 \in (0, \frac{1}{2}]$, expand the 2nd and 4th moments of $\Sigma_+, \Sigma_-, \Sigma_{+-}$ via the exact Slivnyak–Mecke multi-point formula, and bound each resulting multi-point causal integral explicitly using void-probability / union-volume lower bounds $\mathrm{vol}(I(x, v_1) \cup \dots \cup I(x, v_m)) \ge \frac{1}{m}\sum_{j=1}^m \mathrm{vol}(I(x, v_j))$! Check that this immediately bounds $\mathbb{E}[(\Sigma_+(x,z))^p]$ in terms of $(\mu(\{v \succ z : \lambda_{xv} \sim 1\}))^p$, which depends on **both** $\tau(x,z)$ and lab separation $\Delta t$, and integrate over $x$ explicitly!)*
2. **Determine the TRUE rigorous exponents $(\alpha_{\mathrm{CLT}}, \beta_{\mathrm{CLT}})$**:
   - Check carefully whether integrating $(\mathbb{E}[(D_{x,z}^2 F)^4])^{1/2}$ (in $\gamma_2$) and $(\mathbb{E}[(D_{x,z}^2 F)^4])^{1/4}$ (in $\gamma_1$) over $x \in \mathcal{M}$ preserves $\alpha_{\mathrm{CLT}} = 1/4$ (or gives another explicit $\alpha_{\mathrm{CLT}} > 0$), and prove every exponent step by step!
3. **Mandatory Adversarial MC Test in `scripts/parallel_p4_curved_and_clt_cert.py`**:
   - Add an explicit adversarial test evaluating $\mathbb{E}[(D_{x,z}^2 F)^2]$ and $\mathbb{E}[(D_{x,z}^2 F)^4]$ at BOTH (a) unboosted near-coincident points $x = (-10^{-4},\mathbf{0}), z = (+10^{-4},\mathbf{0})$ across $\bar{N} \in \{100, 400, 1600\}$ and (b) boosted near-null points, verifying that your **new** upper bound dominates the empirical MC values everywhere!

### 2.2 Task P4-R2.2: Fix Theorem P4-1b Globally Hyperbolic Metric Envelope (Closing Bugs B1 & B2) (`[bound]`)
1. **Fix Bug B1**: Tighten the $x$-domain condition from $t_y - t_x \le \tau_0/4$ to $t_y - t_x \le \tau_0/8$ so that for $|t_y| \le \tau_0/8$ and $|\mathbf{x}_y| \le (1-\theta)\tau_0/8$, every $x \in I_{\eta_-}^-(y)$ satisfies $|t_x| + \frac{|\mathbf{x}_x|}{1-\theta} \le \frac{1}{8}\tau_0 + \frac{1}{8}\tau_0 + \frac{2}{8}\tau_0 = \frac{1}{2}\tau_0$, staying strictly inside $I_{\eta_-}(q_0, p_0) \subseteq \mathcal{U}$!
2. **Fix Bug B2**: Formulate the local RNC / convex-normal chart hypothesis cleanly via an explicit coordinate metric-tensor envelope $(1-\varepsilon_g)\eta_{\mu\nu}^{\mathrm{flat}}$ / $\|g_{\mu\nu} - \eta_{\mu\nu}\|_{\mathrm{op}} \le \varepsilon_g$ (which implies explicit $\theta(\varepsilon_g), \delta_V(\varepsilon_g), \delta_I(\varepsilon_g)$ without hand-waving!), and include the exact subtraction offset
   $$\mathrm{vol}_g\big(I_g(x, v) \setminus I_g(x, y)\big) \ge \max\!\Big(0,\; (1 - \delta_I)\mathrm{vol}_{\eta_-}(I_{\eta_-}(x, v)) - (1 + \delta_I)\mathrm{vol}_{\eta_+}(I_{\eta_+}(x, y))\Big)$$
   (which simply contributes a finite exponential factor $e^{+\Delta\lambda_{\mathrm{shift}}}$ into $B_{\pm 1}, B_{\pm 2}$ for sufficiently small $\varepsilon_g, \delta_I > 0$!). Re-certify $c_{\mathrm{GH}} > 0$ in 45-digit `mpmath.iv`.

### 2.3 Task P4-R2.3: Step 3 Convention Alignment & Repo Hygiene (Closing Items A1 & D1)
1. In Theorem P4-1a's Planck 2018 $\Lambda$CDM evaluation, include radiation $\Omega_{r,0} = 9.15\times 10^{-5}$ ($\Omega_{m,0} = 0.315$, $\Omega_{\Lambda,0} = 1 - \Omega_{m,0} - \Omega_{r,0} = 0.6849085$, matching `src/lambda_phase_diagram.py` identically; note $\frac{\mathrm{d}\eta}{\mathrm{d}a} = \frac{1}{\sqrt{\Omega_{r,0} + \Omega_{m,0} a + \Omega_{\Lambda,0} a^4}}$ is **strictly decreasing** in $a \in [0, 1]$, making `iv_monotone_quad` even simpler!).
2. Report **both** Step 3's convention ($\delta S_{\mathrm{EH}} = \frac{\delta\Lambda V}{2\ell_p^2}$, so flat-diamond Theorem 3.2 reproduces `1.739e+58` and `4.165e+11` in `docs/step3_lambda_nogo_theorem.md` §4.4 identically!) and the $-\frac{2\Lambda V}{16\pi G} = -\frac{\Lambda V}{\ell_p^2}$ convention side by side.
3. Move `parallel_p4_curved_and_clt_cert.py` to `scripts/parallel_p4_curved_and_clt_cert.py` and delete any copy in `docs/`.

---

## 3. Priority 2 (High-Value Strengthening): Multi-Slab Optimization of $c_{\mathrm{cone}}^{\Lambda\mathrm{CDM}}$ & Explicit Numerical Constant $C_{\mathrm{CLT}}(1)$ (`[bound]`)

Once Priority 1 is 100% airtight, push Track B to publication-flagship strength along two axes:

1. **Boost $c_{\mathrm{cone}}^{\Lambda\mathrm{CDM}}$ by $10^4\times$–$10^8\times$ & Slash $\Lambda_0$**:
   - In Round 1, a single thin slab $z \in [0.35, 0.40]$ with conservative $c_0 = 0.0045$ gave $c_{\mathrm{cone}}^{\Lambda\mathrm{CDM}} \ge 1.615\times 10^{-16}$ and $\Lambda_0 = 3.23\times 10^{22}$.
   - Optimize $(z_1, z_2, z_3, \lambda_a, \lambda_b, c_0)$ **and/or sum over $K$ disjoint pair domains $\Omega_1 \sqcup \dots \sqcup \Omega_K \subset \{x \prec y\}$ across multiple redshift shells** (using exact additivity $\iint_{\bigsqcup_k \Omega_k} \psi_2^2 \ge \sum_{k=1}^K \iint_{\Omega_k} \psi_2^2$!) to maximize $c_{\mathrm{cone}}^{\Lambda\mathrm{CDM}}$ (target: **$c_{\mathrm{cone}}^{\Lambda\mathrm{CDM}} \ge 10^{-10}$–$10^{-8}$**, pushing $\ell_k^*/\ell_p$ above $10^{11}$ and reducing $\Lambda_0$ below $10^{14}$!).
2. **Explicit Numerical Constant $C_{\mathrm{CLT}}(\epsilon)$ at $\epsilon = 1$ (and/or General $\epsilon \in (0, 1]$) (`[bound]`)**:
   - Track every explicit constant in your rigorous proof of Theorem P4-2 (using `mpmath.iv`) so that on the flat 4D causal diamond (and curved $\Lambda$CDM past lightcone at $\bar{N}_0 = 1.0125\times 10^{240}$), Theorem P4-2 certifies an **explicit numerical upper bound**
     $$d_W\!\left(\widehat{S}_1^{(4)},\; \mathcal{N}(0, 1)\right) \le \text{[explicit certified number]} \ll 10^{-25},$$
     eliminating any unspecified asymptotic $O(\cdot)$ prefactor in Corollary P4-2a at cosmological $\bar{N}_0$!

---

## 4. Deliverables Checklist

- Updated `docs/parallel_p4_curved_and_clt_proofs.md` (`cn_chars = 0`) with complete proofs of Priority 1 & Priority 2 and strict epistemic tags.
- Self-contained `scripts/parallel_p4_curved_and_clt_cert.py` (in `scripts/`, zero `.py` files in `docs/`) passing all 45-digit `mpmath.iv` certificates and adversarial near-coincident + boosted MC checks.
