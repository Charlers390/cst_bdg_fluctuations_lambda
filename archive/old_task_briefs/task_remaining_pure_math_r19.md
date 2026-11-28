# Remaining Pure-Mathematics Work (Post-Round 18, Target: Round 19+)

> **Purpose**: Self-contained, up-to-date mathematical brief specifying all remaining purely theoretical / analytical proofs in `D:\cst_bdg_fluctuations_lambda` after Round 18. Supersedes the Round 14 brief (`docs/task_pure_math_derivations.md`).
> **Epistemic discipline**: Every claim must carry one of `[exact]`, `[bound]`, `[conditional]`, `[diagnostic]`, `[open]`. All computer-assisted bounds must use 45-digit `mpmath.iv` outward rounding with analytic infinite tails. All `docs/` files must remain strictly English + LaTeX (`cn_chars = 0`).

---

## 1. Established Rigorous Baseline (Do Not Re-Prove)

Let $\mathcal{M} = I(q_-, q_+)$ be the 4D unit Minkowski causal diamond ($\mathrm{vol}\,\mathcal{M} = 1$, $q_\pm = (\pm\frac{1}{2}, \mathbf{0})$), parameterized by lightcone coordinates $0 \le v \le u \le 1$ with $\mathrm{d}c = 12(u-v)^2\,\mathrm{d}u\,\mathrm{d}v$, $V_-(c) = u^2 v^2$, $V_+(c) = (1-u)^2(1-v)^2$, and $\delta(c) = \min(v, 1-u)$ on the fundamental symmetry triangle $\mathcal{T} = \{0 < v \le u \le 1 - v\}$. Let $H_0'(t) = (10 - 25t + 12t^2 - \frac{4}{3}t^3)e^{-t}$, $\varphi_L(c) := L^2 V_-(c) V_+(c)\,\mathbb{E}[H_0'(L u_{ab}) \mid c]$, and $w(c) := 2 - e^{-L V_-(c)} - e^{-L V_+(c)}$.

The following results are **already proved and certified** (Rounds 1–18):

1. **First-chaos representation & Corollary A (`[exact]` + `[bound]`, Round 15)**:
   $$L^3\kappa_1(L) = \int_{\mathcal{M}} \varphi_L(c)\,\big(\varphi_L(c) - 2 w(c)\big)\,\mathrm{d}c = \int_{\mathcal{M}} (\varphi_L(c) - 1)^2\,\mathrm{d}c - 1 - 2 m(L) + 2\int_{\mathcal{M}}(e^{-L V_-} + e^{-L V_+})\varphi_L\,\mathrm{d}c,$$
   with exact mean $m(L) = \int_{\mathcal{M}} \varphi_L\,\mathrm{d}c = 1 - \int_0^1 p_4(\xi)(1+L\xi)e^{-L\xi}\,\mathrm{d}\xi = 1 - \frac{9\sqrt\pi}{2}L^{-1/2} + O(L^{-1}\ln L)$. Any pointwise sandwich $0 \le \varphi_L(c) \le \theta\,w(c)$ ($\theta < 2$) yields $L^3\kappa_1(L) \le -\frac{2-\theta}{\theta} m(L)^2 < 0$ (**Corollary A**).
2. **Low-$L$ strict negativity (`[bound]`, Round 14)**:
   $$\kappa_1(L) < 0 \qquad \forall\,L \in (0,\; 25.0]$$
   (strictly past the $\varepsilon = 1$ MC crossing $L_0(1) \approx 23$; 8 slabs in 45-digit `mpmath.iv`).
3. **Null-boundary layer exact closed forms, sum rules SR1–SR3, and global (S-i) (`[exact]` + `[bound]`, Rounds 16–17, Theorems L1–L7)**:
   - Exact finite-$L$ $Q$-kernel reduction (Prop. L4) and exact 1D / universal elementary closed form of $\Phi_{\mathrm{bl}}(\pi_0, \rho) = \int_0^{1+\rho} K_\rho(z) T_2(\pi_0 z)\,\mathrm{d}z$ (zero integrals, error $2.63\times 10^{-45}$ vs 1D quadrature, $1.44\times 10^{-15}$ vs 3D quadrature), plus exact closed forms of $\Psi_{\mathrm{c}}(\kappa)$ and $\Phi_{\mathrm{tip}}(\pi_0)$ with $O(\rho)$ and $O(e^{-\pi_0^2\rho^2})$ convergence.
   - Analytic proofs of all three sum rules: (SR1) $J(\rho) = -\frac{\sqrt\pi}{8}$ for all $\rho>0$; (SR2) $\int_0^\infty(\Psi_{\mathrm{c}}-1) = 0$; (SR3) $\int_0^\infty(\Psi_{\mathrm{c}}-1)\ln\kappa = \frac{\sqrt\pi}{4}$.
   - **Sub-problem (S-i) completely closed on $(0,\infty)^2$**: $0 < \Phi_{\mathrm{bl}}(\pi_0,\rho) \le 0.813313\,(2-e^{-\pi_0^2}) < 0.8135\,(2-e^{-\pi_0^2})$ (45-digit `mpmath.iv`), and purely analytically $0 < \Phi_{\mathrm{bl}} \le 1.34571$.
4. **Finite-$L$ boundary-layer error control (S-ii) & compressed semi-infinite negative tail (`[exact]` + `[bound]`, Round 18, Theorems L8a–L8b & Theorem 4.12)**:
   - Exact 4-term $T$-kernel decomposition $\varphi_L(c) - \Phi_{\mathrm{bl}}(\pi_0, \rho) = \mathcal{R}_{00} + \mathcal{R}_{10} - \mathcal{R}_{01} + \mathcal{R}_{11}$ on $\mathcal{T}$, with exact 1D chord-length collapse of $I_{00}$ and exact concave minimum $\min_{|\eta|\le R} x_{01}(\eta) = (r_1 - \theta r_2)^2$.
   - Explicit closed-form bound $|\varphi_L(c) - \Phi_{\mathrm{bl}}(\pi_0,\rho)| \le \mathcal{B}_{\mathrm{Sii}}(v, L; \pi_{+0}) = O(L^{-1/8})$ uniformly on $\{v \le \alpha_0 L^{-1/4}\}$ (45-digit `mpmath.iv`, 50,000-sample stress test max ratio $\le 1.000000$).
   - **Certified semi-infinite negative tail (Theorem 4.12)**:
     $$\kappa_1(L) < 0 \qquad \forall\,L \in [7.500 \times 10^{19},\; \infty)$$
     ($1.520\times 10^6\times$ tighter than Round 13's $1.140\times 10^{26}$; $3.427\times 10^{19}\times$ tighter than Round 12's $2.570\times 10^{39}$).
5. **Higher-order chaos & spacelike/timelike $k=2$ structure (`[exact]` + `[bound]`, Rounds 9–15)**:
   - All $k\ge 3$ strictly log-free and uniformly summable (Theorem 4.8); timelike $k=2$ strictly log-free (Theorem 4.10); Reg 0 exact large-$w$ limit $C_\infty(\rho) = \frac{\rho}{96(1+\rho)}$ (Theorem 4.9); spacelike $k=2$ has genuine $\alpha=1$ logarithm (Theorem M3), with $c_2 \in [2.934\times 10^{-3},\; 2.084\times 10^3]$.

---

## 2. Remaining Pure-Mathematics Tasks (Ordered by Priority)

### Task P1 (Critical — Sole Open Gap for Unconditional Global $\kappa_1(L) < 0$ on $(0, \infty)$)

**Goal**: Prove $\kappa_1(L) < 0$ on the explicit compact gap $[25.0,\; 7.500 \times 10^{19}]$, thereby making $\lim_{\varepsilon\to 0}\Lambda_0(\varepsilon) = \infty$ and the lower half of the crossing law $\Lambda_0(\varepsilon) \gtrsim \varepsilon^{-2}/\ln^2(1/\varepsilon)$ unconditionally `[bound]`.

#### Sub-task P1a: Compress $L_1 = 7.500 \times 10^{19}$ down to $L_1 \le 10^4$ (ideally $\le 10^3$ or $\le 25$)
At $L_1 = 7.500 \times 10^{19}$ ($\alpha_0 = 30$, $v_{\mathrm{sp}} = 30 L^{-1/4}$), the certified $L^2(\mathcal{M})$ budget $2.928 < 3.000$ splits cleanly into:
- $\mathrm{int}_{\mathrm{I}} = 0.0183$ ($0.6\%$, strip $[0, L^{-3/8}]$),
- $\mathrm{int}_{\mathrm{II}} = 0.9409$ ($32.1\%$, boundary layer $[L^{-3/8}, v_{\mathrm{sp}}]$ via Theorem L8b),
- $\mathrm{int}_{\mathrm{III}} = 1.9689$ ($67.2\%$, interior $[v_{\mathrm{sp}}, \frac{1}{2}]$ via Theorem 4.11).

Two concrete analytical levers directly attack the two dominant pieces:
1. **Interior lever ($\mathrm{int}_{\mathrm{III}}$, $67.2\%$ of budget)**:
   - In Theorem 4.11 (`scripts/task1_round13_sharp_t411.py`), $K_{\mathrm{pt}} = 4.307\times 10^4$ comes from $C_E = 1876.98$, of which **Piece D alone is $1303.52$ ($69.4\%$)** and **Piece C is $469.33$ ($25.0\%$)** (while direct MC evaluation of Pieces A–D at $\delta = 0.005$ gives $\approx 2$–$15$, i.e. $100\times$ smaller).
   - **Option 1 (Immediate)**: Tighten Pieces C & D of Theorem 4.11 (using exact rational Taylor remainders instead of worst-case triangle inequalities) to reduce $K_{\mathrm{pt}}$ by $10\times$–$50\times$.
   - **Option 2 (Structural)**: Upgrade the interior pointwise rate from $O(L^{-1/2}/\delta^2)$ to the true $O(L^{-1}/\delta^4)$ rate by exploiting the exact vanishing sum rule $\int_0^\infty t^{3/2} H_0'(t)\,\mathrm{d}t = -\frac{3}{2}\int_0^\infty t^{1/2} H_0(t)\,\mathrm{d}t = 0$ on the $\tau^2$ term of $E(\tau; c)$.
2. **Boundary-layer lever ($\mathrm{int}_{\mathrm{II}}$, $32.1\%$ of budget)**:
   - In Theorem L8b (`scripts/task1_round18_lemma_s_sii_and_l1.py`), the two dominant terms are $\mathcal{R}_{01}$'s $110.48\,v^3\sqrt{L}/(1-v)^2$ (from bounding $|T(x_{01})|$ without sign cancellation) and $\mathcal{R}_{00}$'s $78.90\sqrt{v/(1-v)}$ (outside-band bound).
   - Apply signed integration by parts / chord-length reduction to $\mathcal{R}_{01}$ (eliminating the $v^3\sqrt{L}$ growth) and tighten the $\mathcal{R}_{00}$ outside-band cutoff from $O(\sqrt{v})$ to $O(v\ln L)$.
   - Alternatively, prove **pointwise Lemma S** ($0 \le \varphi_L(c) \le 1.9\,w(c)$) directly on $\{v \le v_{\mathrm{sp}}\}$ for $L \ge L_S$ (bypassing the $L^2$ budget altogether via Corollary A).

#### Sub-task P1b: Compact-Range Certification on $[25.0, L_S]$ (Sub-problem (S-iii))
Once P1a brings $L_1$ (or $L_S$) into an accessible compact range (e.g. $L_S \le 10^4$), certify $\kappa_1(L) < 0$ (or Lemma S via Prop. L4 / certified quadrature) on $[25.0, L_S]$ in 45-digit `mpmath.iv`.

---

### Task P2 (High — Explicit Finite-$L$ Positive Bracket for $K(L, 1) > 0$)

**Goal**: Certify $K(L, 1) > 0$ at a single explicit finite $L \in (2.441, 100]$, upgrading the existence of a zero crossing from an asymptotic statement ($\log_{10} L \ge 7.066\times 10^{14}$) to an explicit finite-$L$ bracket.

- **Already `[bound]`**: $K_{\mathrm{bulk}}$ lower bound and nested-shift enclosure (`scripts/task1_r7_positive_cert.py`).
- **Remaining blockers**:
  1. Rigorous lower bound for the staggered $(1,1)$ diagram class;
  2. Dimension reduction for the non-nested $(1,0)+(0,1)$ shift that preserves its $\sim 4$–$10\times$ internal cancellation;
  3. Sharper finite-$L$ bulk lower bound (current 1D Cauchy–Schwarz bound $1.87$ at $L=30$ is $\sim 9\times$ below MC $16.6$).
- *(Optional companion)*: Extend the low-$L$ negative certificate $K(L, 1) < 0$ beyond $L_* = 2.440936371$ (requires an exact $K_4$ or sign-capable 4th-order remainder).

---

### Task P3 (Medium — Exact Spacelike $k=2$ Prefactor $c_2$ & All-Order Constant $\beta(\varepsilon)$)

**Goal**: Prove existence of the limit $c_2 = \lim_{\Lambda\to\infty} J_2^{\mathrm{SL}}(\Lambda, 1)/(\Lambda^{3/2}\ln\Lambda)$ and evaluate $c_2$ rigorously (currently bracketed in $[2.934\times 10^{-3},\; 2.084\times 10^3]$ `[bound]`, diagnostic $\approx 0.530$; Theorem M3 already fixes the exponent $\alpha = 1$).

- Match the full-diamond spacelike $\limsup$ to the 1D reduction $I(s) = \int_1^\infty (w-1)^4 \widetilde{M}(w)\,g''(s w^2)\,\mathrm{d}w$, including rigorous control of the $s \to 0^+$ lobe driven by $(w-1)^4 \widetilde{M}(w) \sim C_\infty w^3$ (Theorem 4.9).
- *(Lower priority)*: Characterize the all-order $\Lambda^{3/2}$ constant $\beta(\varepsilon) = \sum_{k\ge 2}\beta_k\varepsilon^{k-1} + \beta_{\mathrm{Endpt}}(\varepsilon)$ and sharpen the $k\ge 3$ constants in Theorem 4.8.

---

### Task P4 (Paper B / Curved-Spacetime Extension — Non-Perturbative 4D Curved $V_2$ Lower Bound & CLT)

**Goal**: Strengthen Step 2 and Step 3 from perturbative Riemann-normal-coordinate (RNC) stability (Theorem 3.4) and numerical 4D curved-spacetime Mecke/MC checks ($dS_4$ past cone & closed $S^3$ global $dS_4$ slab) to general curved-manifold theorems:

1. **Non-perturbative curved $V_2$ lower bound**: Upgrade Theorem 3.5 (`docs/step3_lambda_nogo.md`) to a rigorous lower bound on $\mathrm{Var}(S_{\mathrm{BDG}}^{(\varepsilon)})$ for any globally hyperbolic 4D Lorentzian manifold $(M, g)$ with $|R|\ell_k^2 \ll 1$ via local Alexandrov-interval comparison geometry.
2. **4D BDG Central Limit Theorem (`[bound]`)**: Prove a quantitative Berry–Esseen / Stein–Malliavin Gaussianity bound for the normalized 4D BDG action $(S_{\mathrm{BDG}}^{(\varepsilon)} - \mathbb{E}S_{\mathrm{BDG}}^{(\varepsilon)}) / \sqrt{\mathrm{Var}(S_{\mathrm{BDG}}^{(\varepsilon)})}$ as $\Lambda = \varepsilon \bar{N} \to \infty$ (backing the numerical kurtosis/KS diagnostics in Step 2).

---

## 3. Summary Priority Matrix

| Priority | Task | Current Status | Target Milestone |
|---|---|---|---|
| **P1a (Critical)** | Compress $L_1$ via Theorem 4.11 Piece C/D + Theorem L8b $\mathcal{R}_{01}/\mathcal{R}_{00}$ | $L_1 = 7.500\times 10^{19}$ (`[bound]`) | $L_1 \le 10^4$ (gold: $\le 25$) |
| **P1b (Critical)** | Compact certification on $[25.0, L_S]$ (Sub-problem (S-iii)) | `[open]` | Unconditional $\kappa_1(L)<0$ on $(0,\infty)$ |
| **P2 (High)** | Explicit finite-$L$ positive bracket $K(L, 1) > 0$ at $L \le 100$ | Asymptotic only (`[bound]`) | Explicit $L_+ \in (2.441, 100]$ |
| **P3 (Medium)** | Existence & rigorous value of spacelike $k=2$ prefactor $c_2$ | $[2.934\times 10^{-3}, 2.084\times 10^3]$ (`[bound]`) | Existence + tight bracket around $0.530$ |
| **P4 (Paper B)** | Non-perturbative curved 4D $V_2$ lower bound & 4D BDG CLT | RNC Theorem 3.4 + $dS_4$ checks | General globally hyperbolic 4D theorem |
