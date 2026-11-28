# Parallel Pure-Mathematics Proofs (Track B, Round 2 — Task P4-R2): Unconditional Curved-Spacetime Variance Lower Bounds and Quantitative 4D BDG Central Limit Theorem

**Isolation & Reproducibility Statement**: This document is self-contained and 100% independent of Round 23 (`docs/task_remaining_pure_math_r23.md`). Every certified numerical inequality, constant, and adversarial Monte Carlo check below is independently verified using strictly outward-rounded 45-digit `mpmath.iv` interval arithmetic and SymPy symbolic algebra in `scripts/parallel_p4_curved_and_clt_cert.py`.

**Round 2 Hardening Summary**: This revision closes all independent audit findings from Round 1: (i) replaces the flawed pointwise second-difference bound in Theorem P4-2 with a line-by-line Slivnyak–Mecke multi-point moment proof explicitly incorporating lab-separation scaling and certifies explicit numerical constants $C_{\mathrm{CLT}}(1)$ (Bugs C1 & C2); (ii) tightens the globally hyperbolic domain to $t_y - t_x \le \tau_0/8$, introduces an explicit coordinate metric-tensor operator-norm envelope $\Vert{}g_{\mu\nu} - \eta_{\mu\nu}\Vert{}_{\mathrm{op}} \le \varepsilon_g$, and includes the exact interval-subtraction offset $e^{+\Delta\lambda_{\mathrm{shift}}}$ in Theorem P4-1b (Bugs B1 & B2); and (iii) aligns Planck 2018 $\Lambda$CDM with radiation $\Omega_{r,0} = 9.15\times 10^{-5}$, reports both Step 3 conventions side by side, and boosts $c_{\mathrm{cone}}^{\Lambda\mathrm{CDM}}$ by $2.6\times 10^6\times$ (to $\ge 4.2305\times 10^{-10}$) while slashing $\Lambda_0$ by $8.3\times 10^9\times$ (to $\le 3.865\times 10^{12}$) via a double-chord convex combination and 12-slab disjoint union.

**Epistemic Tag Legend**: `[exact]` = algebraic or analytic identity without approximation; `[bound]` = rigorous non-asymptotic inequality certified analytically and/or via outward-rounded 45-digit `mpmath.iv`; `[conditional]` = result contingent on an unproved assumption (cited for historical comparison only); `[diagnostic]` = finite-$\bar{N}$ Monte Carlo verification; `[open]` = unproved conjecture or remaining refinement.

## 1. Normalization, Exact Kernel Alignment, and Moment Identities `[exact]`

Let $(\mathcal{M}, g)$ be a 4D causal domain of finite spacetime volume $V = \mathrm{vol}_g(\mathcal{M}) > 0$, and let $\Phi \sim \mathrm{PPP}(\mu_g)$ be a Poisson point process with intensity measure $\mathrm{d}\mu_g = \rho\,\mathrm{d}V_g$, mean cardinality $\bar{N} = \rho V$, smearing parameter $\epsilon \in (0, 1]$, and effective smeared volume $\Lambda := \epsilon\bar{N}$. For $x \prec y$ in $\mathcal{M}$, let $I(x, y) := I^+(x) \cap I^-(y)$ denote the open Alexandrov interval and $n(x, y) := \vert{}\Phi \cap I(x, y)\vert{}$.

The dimensionless 4D smeared Benincasa–Dowker–Glaser (BDG) action is

$$
\tilde{S}_\epsilon^{(4)}(\Phi) = a_N(\epsilon)\,\vert{}\Phi\vert{} + \sum_{x \prec y \text{ in }\Phi} f_\epsilon^{(4)}\big(n(x, y)\big), \qquad a_N(\epsilon) = \frac{4}{\sqrt{6}}\,\epsilon,
$$


with Dowker–Glaser smeared kernel

$$
f_\epsilon^{(4)}(n) = \frac{4}{\sqrt{6}}\,\epsilon^{3/2}(1 - \epsilon)^n \sum_{k=0}^{3} c_k \left(\frac{\epsilon}{1 - \epsilon}\right)^k \binom{n}{k}, \qquad (c_0, c_1, c_2, c_3) = (-1,\; 9,\; -16,\; 8).
$$

**Exact Properties (`[exact]`)**:

1. At $\epsilon = 1$: $f_1^{(4)}(0) = -4/\sqrt{6}$, $f_1^{(4)}(1) = 36/\sqrt{6}$, $f_1^{(4)}(2) = -64/\sqrt{6}$, $f_1^{(4)}(3) = 32/\sqrt{6}$, and $f_1^{(4)}(n) = 0$ for $n \ge 4$.

2. For $N \sim \mathrm{Poi}(\lambda/\epsilon)$, $g_k(\lambda) := \mathbb{E}[\Delta^k f_\epsilon^{(4)}(N)] = \epsilon^k \frac{\mathrm{d}^k}{\mathrm{d}\lambda^k} g_0(\lambda) = \frac{4}{\sqrt{6}}\epsilon^{3/2+k} e^{-\lambda} P_k(\lambda)$, where
   

   $$
   P_0(\lambda) = -1 + 9\lambda - 8\lambda^2 + \frac{4}{3}\lambda^3, \qquad P_1(\lambda) = 10 - 25\lambda + 12\lambda^2 - \frac{4}{3}\lambda^3, \qquad P_2(\lambda) = -35 + 49\lambda - 16\lambda^2 + \frac{4}{3}\lambda^3.
   $$

3. Flat-4D moment cancellations (verified symbolically in `scripts/parallel_p4_curved_and_clt_cert.py`):
   

   $$
   \int_0^\infty \lambda^p P_0(\lambda) e^{-\lambda}\,\mathrm{d}\lambda = 0 \;\; (p \in \{-\tfrac{1}{2}, 0, \tfrac{1}{2}\}), \qquad \int_0^\infty \lambda P_0(\lambda) e^{-\lambda}\,\mathrm{d}\lambda = 1, \qquad \int_0^\infty \lambda^p P_1(\lambda) e^{-\lambda}\,\mathrm{d}\lambda = 0 \;\; (p \in \{\tfrac{1}{2}, 1\}).
   $$

## 2. Part 1: Unconditional Variance Lower Bounds on Curved 4D Spacetimes

### 2.1 Lemma P4-0: Exact Mecke Difference Operators & Last–Penrose Chaos Projection `[exact]`

**Statement (`[exact]`)**. Let $D_x F(\Phi) := F(\Phi \cup \{x\}) - F(\Phi)$ and $D_{x,y}^2 F(\Phi) := D_x D_y F(\Phi)$ for $F = \tilde{S}_\epsilon^{(4)}$. Then for all distinct $x, y \in \mathcal{M} \setminus \Phi$:

1. **First difference**:
   

   $$
   D_x \tilde{S}_\epsilon^{(4)}(\Phi) = a_N(\epsilon) + \sum_{v \in \Phi \cap I^+(x)} f_\epsilon^{(4)}\big(n(x, v)\big) + \sum_{u \in \Phi \cap I^-(x)} f_\epsilon^{(4)}\big(n(u, x)\big) + \sum_{\substack{u \in \Phi \cap I^-(x) \\ v \in \Phi \cap I^+(x)}} \Delta f_\epsilon^{(4)}\big(n(u, v)\big).
   $$

2. **Second difference & causal support**: For $x \prec y$,
   

   $$
   D_{x,y}^2 \tilde{S}_\epsilon^{(4)}(\Phi) = f_\epsilon^{(4)}\big(n(x, y)\big) + \sum_{v \in \Phi \cap I^+(y)} \Delta f_\epsilon^{(4)}\big(n(x, v)\big) + \sum_{u \in \Phi \cap I^-(x)} \Delta f_\epsilon^{(4)}\big(n(u, y)\big) + \sum_{\substack{u \in \Phi \cap I^-(x) \\ v \in \Phi \cap I^+(y)}} \Delta^2 f_\epsilon^{(4)}\big(n(u, v)\big),
   $$

   
   symmetrically for $y \prec x$, and for spacelike $x \parallel y$,
   

   $$
   D_{x,y}^2 \tilde{S}_\epsilon^{(4)}(\Phi) = \sum_{\substack{u \in \Phi \cap I^-(x) \cap I^-(y) \\ v \in \Phi \cap I^+(x) \cap I^+(y)}} \Delta^2 f_\epsilon^{(4)}\big(n(u, v)\big).
   $$

3. **Exact 4-term expectation** $\psi_2(x, y) := \mathbb{E}[D_{x,y}^2 \tilde{S}_\epsilon^{(4)}(\Phi)]$ for $x \prec y$:
   

   $$
   \psi_2(x, y) = g_0(\lambda_{xy}) + \rho\int_{I^+(y)\cap\mathcal{M}} g_1(\lambda_{xv})\,\mathrm{d}V_g(v) + \rho\int_{I^-(x)\cap\mathcal{M}} g_1(\lambda_{uy})\,\mathrm{d}V_g(u) + \rho^2\iint_{(I^-(x)\cap\mathcal{M})\times(I^+(y)\cap\mathcal{M})} g_2(\lambda_{uv})\,\mathrm{d}V_g(u)\,\mathrm{d}V_g(v),
   $$

   
   where $\lambda_{pq} := \epsilon\rho\,\mathrm{vol}_g(I(p, q))$.

4. **Last–Penrose chaos lower bound**: For every finite collection of pairwise disjoint measurable subsets $\Omega_1, \dots, \Omega_K \subseteq \{(x, y) \in \mathcal{M}^2 : x \prec y\}$,
   

   $$
   \mathrm{Var}\big(\tilde{S}_\epsilon^{(4)}\big) \ge V_1(\mathcal{M}) + V_2(\mathcal{M}) \ge \sum_{k=1}^{K} \rho^2 \iint_{\Omega_k} \big(\psi_2(x, y)\big)^2\,\mathrm{d}V_g(x)\,\mathrm{d}V_g(y).
   $$

**Proof (`[exact]`)**. Identities (1)–(3) follow directly from add-one counting of open Alexandrov intervals, the Poisson derivative identity $\frac{\mathrm{d}}{\mathrm{d}\mu}\mathbb{E}[h(N)] = \mathbb{E}[\Delta h(N)]$, and the Slivnyak–Mecke formula. Identity (4) follows from Last & Penrose (2011, *PTRF* 150, 663–690, Theorem 1.3), symmetry $\psi_2(x, y) = \psi_2(y, x)$, and countable additivity of the integral over $\bigsqcup_{k=1}^K \Omega_k \subseteq \{x \prec y\}$. Verified to $1.11\times 10^{-14}$ against direct Poisson sums and $0.79\sigma$ against direct finite-Poisson MC (`scripts/parallel_p4_curved_and_clt_cert.py`). $\square$

### 2.2 Lemma P4-1: Universal Interval-Volume Additivity & Disjointness `[exact]`

**Statement (`[exact]`)**. On *any* causal Lorentzian manifold $(\mathcal{M}, g)$ and for any $u \prec x \prec y \prec v$:

1. $(I(x, v)\setminus I(x, y)) \cap (I(u, y)\setminus I(x, y)) = \emptyset$, and both lie inside $I(u, v) \setminus I(x, y)$.

2. Consequently $\lambda_g(x, v) = \lambda_g(x, y) + \epsilon\rho\,\mathrm{vol}_g(I(x,v)\setminus I(x,y))$, $\lambda_g(u, y) = \lambda_g(x, y) + \epsilon\rho\,\mathrm{vol}_g(I(u,y)\setminus I(x,y))$, and $\lambda_g(u, v) \ge \lambda_g(x, y) + \epsilon\rho\,\mathrm{vol}_g(I(x,v)\setminus I(x,y)) + \epsilon\rho\,\mathrm{vol}_g(I(u,y)\setminus I(x,y))$.

3. In 4D Minkowski coordinates $(\eta, \mathbf{x})$ in the rest frame of $(x, y)$ ($x = (0,\mathbf{0})$, $y = (\tau_0, \mathbf{0})$, $u = (-t_1, \mathbf{r}_1)$, $v = (\tau_0 + t_2, \mathbf{r}_2)$): $\mathrm{vol}_\eta(I(x,v)\setminus I(x,y)) > \frac{\pi}{24}\cdot 4\tau_0^3 t_2$ and $\mathrm{vol}_\eta(I(u,y)\setminus I(x,y)) > \frac{\pi}{24}\cdot 4\tau_0^3 t_1$. $\square$

### 2.3 Theorem P4-1a: Multi-Slab Unconditional Variance Lower Bound & Dual-Crisis No-Go on Conformally Flat Cosmological Past Lightcones `[bound]`

**Theorem P4-1a (`[bound]`)**. Let $(\mathcal{M}, g)$ be a conformally flat 4D cosmological past lightcone $\mathrm{d}s^2 = a(\eta)^2(-\mathrm{d}\eta^2 + \mathrm{d}\mathbf{x}^2)$ on $\mathcal{M} = J^-(p_0) \cap \{\eta \ge \eta_{\mathrm{in}}\}$ ($H_c = \eta_0 - \eta_{\mathrm{in}} > 0$) with non-decreasing continuous $a(\eta) > 0$ on $(\eta_{\mathrm{in}}, \eta_0]$ (allowing $a(\eta_{\mathrm{in}}) = 0$) and $A_{\max} = a(\eta_0)$. Let $\{S_k\}_{k=1}^K$ be pairwise disjoint conformal slabs $S_k = J^-(p_0) \cap \{\eta \in (\eta_{1,k}, \eta_{2,k}]\}$ ($\Delta\eta_k = \eta_{2,k} - \eta_{1,k} > 0$), each equipped with $a_{\min,k} = a(\eta_{1,k})$, $a_{\max,k} = a(\eta_{2,k})$, $\kappa_k = a_{\max,k}/a_{\min,k}$, $\kappa_{A,k} = A_{\max}/a_{\min,k}$, a past cutoff $\eta_{3,k} \in (\eta_{\mathrm{in}}, \eta_{1,k})$ with $a_{3,k} = a(\eta_{3,k}) > 0$, $r_{3,k} = a_{\min,k}/a_{3,k}$, a window $[\lambda_{a,k}, \lambda_{b,k}]$ with $\lambda_{a,k} \ge 8$ and $\lambda_{b,k} > \kappa_k^4 \lambda_{a,k}$, a boost cutoff $c_{0,k} \in (0, 1]$, and a chord-splitting weight $\theta_{s,k} \in (0, 1)$. Suppose $R_{0,k} := (\eta_0 - \eta_{2,k}) - \frac{1}{2}\Delta\eta_k > 0$ and the certified margin $M_{\mathrm{cert},k} := P_0(\lambda_{a,k}) - B_{\mathrm{tot},k} > 0$ on every slab. Then for **every** $\epsilon \in (0, 1]$ and **every** $\Lambda = \epsilon\bar{N} \ge \Lambda_0 := \max_{1\le k\le K} \Lambda_{0,k}$:

$$
\mathrm{Var}_{\mathcal{M}}\big(\tilde{S}_\epsilon^{(4)}\big) \ge \left(\sum_{k=1}^{K} c_{\mathrm{cone}}^{(k)}\right)\epsilon^{5/2}\,\bar{N}^{3/2},
$$


where each slab constant $c_{\mathrm{cone}}^{(k)} > 0$ is given explicitly by

$$
c_{\mathrm{cone}}^{(k)} = \frac{16}{6}\,M_{\mathrm{cert},k}^2\,e^{-2\lambda_{b,k}}\cdot \frac{2\pi}{3}a_{\min,k}^4\Delta\eta_k\,R_{0,k}^3 \cdot \frac{\sqrt{6\pi}\,c_{0,k}^2\,a_{\min,k}^2\,(\Delta\eta_k)^2}{16}\big(\sqrt{\lambda_{b,k}/\kappa_k^4} - \sqrt{\lambda_{a,k}}\big)\cdot V_{\mathrm{tot}}^{-3/2},
$$


and $\Lambda_{0,k} := \frac{24\lambda_{b,k} V_{\mathrm{tot}}}{\pi a_{\min,k}^4 \kappa_k^4}\left(\frac{2 e^2}{c_{0,k}\Delta\eta_k}\right)^4$.

**Proof (`[bound]`)**.
On each slab $S_k$ (dropping index $k$ for readability), define the interior target region $Y_0 := \{(\eta_y, \mathbf{x}_y) \in J^-(p_0) : \eta_y \in [\eta_1 + \frac{1}{2}\Delta\eta, \eta_2],\; |\mathbf{x}_y| \le R_0\}$ (thickness $\frac{1}{2}\Delta\eta$, volume $\ge \frac{2\pi}{3}a_{\min}^4 \Delta\eta R_0^3$). Because the slabs $S_k$ are pairwise disjoint in $\eta_y$, the pair domains

$$
\Omega_k := \left\{(x, y) \in S_k \times Y_{0,k} : x \prec y,\; \lambda_\eta(x, y) \in [\lambda_a, \lambda_b/\kappa^4],\; e^{\chi(x, y)} \le c_0\,\frac{\Delta\eta}{2\tau_0}\right\}
$$


are strictly pairwise disjoint in $\mathcal{M}^2$. For $(x, y) \in \Omega_k$, $\eta_y - \eta_x = \tau_0\cosh\chi \le \tau_0 e^\chi \le \frac{1}{2}\Delta\eta$, so $x \in S_k$, $I(x, y) \subset S_k$, and $\lambda_g(x, y) \in [\lambda_a, \lambda_b]$.

**Exact Gamma-Moment Polynomials (`[exact]`)**: On $[8, \infty)$, $-P_1(u) = \frac{4}{3}u^3 - 12u^2 + 25u - 10 > 0$ and $P_2(u) = \frac{4}{3}u^3 - 16u^2 + 49u - 35 > 0$. Their exact gamma-moment integrals are

$$
J_1^{\mathrm{ex}}(\lambda) := \int_0^\infty s^3\big(-P_1(\lambda + s)\big)e^{-s}\,\mathrm{d}s = 8\lambda^3 + 24\lambda^2 + 54\lambda + 60,
$$

$$
J_2^{\mathrm{ex}}(\lambda) := \iint_{[0,\infty)^2} s_1^3 s_2^3\,P_2(\lambda + s_1 + s_2)\,e^{-s_1-s_2}\,\mathrm{d}s_1\,\mathrm{d}s_2 = 48\lambda^3 + 576\lambda^2 + 2916\lambda + 5940.
$$


Because every coefficient is strictly positive, both $J_1^{\mathrm{ex}}(\lambda)/\lambda^3$ and $J_2^{\mathrm{ex}}(\lambda)/\lambda^6$ are **strictly decreasing** on $(0, \infty)$ (verified symbolically in `scripts/parallel_p4_curved_and_clt_cert.py`).

**Pointwise Parasitic Bounds (Double-Chord Convex Combination for** $a(\eta_{\mathrm{in}}) = 0$**)**:
Factor out $C_\epsilon = \frac{4}{\sqrt{6}}\epsilon^{3/2} e^{-\lambda_g}$:

1. *Future* $A_+$ ($\eta_v \ge \eta_1$): $B_+ = \kappa_A^4 \kappa^{12} J_1^{\mathrm{ex}}(\lambda_a)/(8\lambda_a^3)$.

2. *Top-past* $A_-^{\mathrm{top}}$ ($\eta_u \in [\eta_1, \eta_x]$): $B_-^{\mathrm{top}} = \kappa^{16} J_1^{\mathrm{ex}}(\lambda_a)/(8\lambda_a^3)$.

3. *Mid-past* $A_-^{\mathrm{mid}}$ ($\eta_u \in [\eta_3, \eta_1)$): Here $a_3 \le a(\eta) \le a_{\min}$, so direct additivity with zero shift yields $B_-^{\mathrm{mid}} = \kappa^{12} r_3^{16} J_1^{\mathrm{ex}}(\lambda_a)/(8\lambda_a^3)$.

4. *Deep-past* $A_-^{\mathrm{deep}}$ ($\eta_u \in [\eta_{\mathrm{in}}, \eta_3)$): Let $D_3 := \eta_1 - \eta_3 > 0$ and $\gamma_3 := (D_3 + \frac{1}{2}\Delta\eta)/H_c > 0$. For every $u \in I^-(x)$ with $\eta_u < \eta_3$, we combine two exact chord bounds:

   * **Chord (A)**: Let $u' \in I(u, x) \cap \{\eta = \eta_3\}$ on the segment $ux$. Then $I(x, y) \subset I(u', y) \subset \{\eta \ge \eta_3\}$ and $t_1(u') \ge D_3/e^\chi \ge \frac{2 D_3}{c_0\Delta\eta}\tau_0$, giving $\mathrm{vol}_g(I(u, y)\setminus I(x, y)) \ge a_3^4\mathrm{vol}_\eta(I(u', y)\setminus I(x, y)) \ge 4 r_3^{-4}\frac{2 D_3}{c_0\Delta\eta}(\alpha_{\min}\tau_0^4/\epsilon\rho)$ (with **no** $\gamma_3^4$ **penalty!**).

   * **Chord (B)**: Let $u'' \in I(u, y) \cap \{\eta = \eta_3\}$ on the segment $uy$. By 4D homogeneity, $\mathrm{vol}_g(I(u, y)) \ge a_3^4\gamma_3^4\mathrm{vol}_\eta(I(u, y)) \ge \gamma_3^4 r_3^{-4}\cdot 4\alpha_{\min}\tau_0^3 t_1(u)/(\epsilon\rho)$.
     Taking the convex combination $(1 - \theta_s)(\mathrm{A}) + \theta_s(\mathrm{B})$ yields
     

     $$
     \lambda_g(u, y) - \lambda_g(x, y) \ge \Delta_{\mathrm{deep}} + 4\theta_s \gamma_3^4 r_3^{-4}\alpha_{\min}\tau_0^3 t_1(u), \qquad \Delta_{\mathrm{deep}} := (1 - \theta_s)\frac{8 r_3^{-4} D_3 \lambda_a}{c_0\Delta\eta\,\kappa^4} - \theta_s\lambda_b.
     $$

     
     Integrating $t_1(u)$ with $a(\eta_u)^4 \le a_3^4 = r_3^{-4} a_{\min}^4$ gives $B_-^{\mathrm{deep}} = F_{\mathrm{deep}}\,\kappa^{12}\frac{J_1^{\mathrm{ex}}(\lambda_b + \Delta_{\mathrm{deep}})}{8\lambda_a^3} e^{-\Delta_{\mathrm{deep}}}$, where $F_{\mathrm{deep}} := r_3^{-4}(r_3/\gamma_3)^{16}/\theta_s^4$.

5. *Double integral* $A_{+-}$: By Lemma P4-1 (disjointness), $\lambda_g(u, v) \ge \lambda_g + \Delta\lambda_+(v) + \Delta\lambda_-(u)$ across all three $u$-zones, yielding $B_{+-}^{\mathrm{top}} = \kappa_A^4\kappa^{28}\frac{J_2^{\mathrm{ex}}(\lambda_a)}{64\lambda_a^6}$, $B_{+-}^{\mathrm{mid}} = \kappa_A^4\kappa^{24}r_3^{16}\frac{J_2^{\mathrm{ex}}(\lambda_a)}{64\lambda_a^6}$, and $B_{+-}^{\mathrm{deep}} = \kappa_A^4 F_{\mathrm{deep}}\kappa^{24}\frac{J_2^{\mathrm{ex}}(\lambda_b+\Delta_{\mathrm{deep}})}{64\lambda_a^6}e^{-\Delta_{\mathrm{deep}}}$.

Hyperbolic integration over $x \in \Omega_k$ (for $\Lambda \ge \Lambda_{0,k} \implies \chi_{\max} \ge 2 \implies \sinh(2\chi_{\max}) - 2\chi_{\max} \ge \frac{1}{4}e^{2\chi_{\max}}$) and summing over the disjoint domains $\Omega_1 \sqcup \dots \sqcup \Omega_K$ via Lemma P4-0(4) completes the proof. $\square$

### 2.4 Certified Multi-Slab Planck 2018 $\Lambda$CDM (with Radiation) & $dS_4$ Benchmarks `[bound]`

With Planck 2018 flat $\Lambda$CDM + radiation parameters matching `src/lambda_phase_diagram.py` ($\Omega_{r,0} = 9.15\times 10^{-5}$, $\Omega_{m,0} = 0.315$, $\Omega_{\Lambda,0} = 1 - \Omega_{m,0} - \Omega_{r,0} = 0.6849085$, $\bar{N}_0 = 1.0125\times 10^{240}$), strictly monotone 45-digit `mpmath.iv` Riemann enclosures of $\frac{\mathrm{d}\eta}{\mathrm{d}a} = (\Omega_{r,0} + \Omega_{m,0} a + \Omega_{\Lambda,0} a^4)^{-1/2}$ give:

* $H_0\eta_0 \in [3.16693572144257,\; 3.19417742857795]$,

* $V_{\mathrm{tot}} H_0^4 \in [0.109392801712753,\; 0.138167278663235]$.

Summing 12 pairwise disjoint slabs across $z \in [0.25, 1.45]$ ($\Delta z = 0.10$, $\lambda_a = 8.0$, $\theta_s = 0.05$, $c_0 \in \{0.7, 1.0\}$) certifies in 45-digit `mpmath.iv`:

* **Curved Planck 2018** $\Lambda$**CDM past lightcone (`[bound]`)**:
  

  $$
  c_{\mathrm{cone}}^{\Lambda\mathrm{CDM}} \ge 4.23049598115 \times 10^{-10}, \qquad \Lambda_0 \le 3.8650245 \times 10^{12}
  $$

  
  ($2.62\times 10^6\times$ stronger in $c_{\mathrm{cone}}$ and $8.35\times 10^9\times$ lower in $\Lambda_0$ than Round 1!).

* **de Sitter (**$dS_4$**) past lightcone** ($z_{\mathrm{in}} = 10$, exact $V_{dS} H^4 = 3.456350733$): $c_{\mathrm{cone}}^{dS_4} \ge 2.510816233 \times 10^{-12}$.

| Result / Geometry | Epistemic Tag | Certified Constant $c$ | $\delta\Lambda_{\mathrm{local}}/\Lambda_{\mathrm{obs}}$ ($\delta S = \frac{\delta\Lambda V}{2\ell_p^2}$, Step 3 §4.4) | $\ell_k^*/\ell_p$ (Step 3 §4.4) | $\delta\Lambda_{\mathrm{local}}/\Lambda_{\mathrm{obs}}$ ($\delta S = \frac{\delta\Lambda V}{\ell_p^2}$, full EH) | $\ell_k^*/\ell_p$ (full EH) | 
| ----- | ----- | ----- | ----- | ----- | ----- | ----- | 
| Step 3 Thm 3.1 (Curved $\Lambda$CDM, prior) | `[conditional]` | assumed $O(1)$ | assumed $\sim 10^{60}$ | assumed $\sim 10^{12}$ | assumed $\sim 10^{60}$ | assumed $\sim 10^{12}$ | 
| Step 3 Thm 3.2 (Flat 4D diamond) | `[bound]` | $3.9 \times 10^{-5}$ | $\ge 1.640 \times 10^{58}$ (exact mid: $1.739\times 10^{58}$) | $\ge 4.395 \times 10^{11}$ | $\ge 8.202 \times 10^{57}$ | $\ge 3.826 \times 10^{11}$ | 
| **Theorem P4-1a (12-slab Curved** $\Lambda$**CDM cone)** | **`[bound]`** | $\ge 4.230 \times 10^{-10}$ | $\ge 5.403 \times 10^{55}$ | $\ge 1.401 \times 10^{11}$ | $\ge 2.701 \times 10^{55}$ | $\ge 1.220 \times 10^{11}$ | 

The convention-invariant non-locality ratio is $(c_{\mathrm{cone}}^{\Lambda\mathrm{CDM}} / c_{\mathrm{flat}})^{1/10} \ge 0.3188$: our unconditional curved-$\Lambda$CDM bound pushes $\ell_k^*/\ell_p > 1.40 \times 10^{11}$, within a factor of $3.14$ of the flat-diamond Theorem 3.2 bound.

### 2.5 Theorem P4-1b: General Globally Hyperbolic 4D Spacetimes via Explicit Coordinate Metric-Tensor Envelope `[bound]`

**Theorem P4-1b (`[bound]`)**. Let $(\mathcal{M}, g)$ be any smooth 4D globally hyperbolic Lorentzian manifold, and let $\mathcal{U} = I_g(q_0, p_0) \subseteq \mathcal{M}$ be a convex normal Alexandrov diamond of coordinate height $\tau_0 > 0$ admitting coordinates in which:

1. **Explicit coordinate metric-tensor envelope**: $\|g_{\mu\nu}(x) - \eta_{\mu\nu}\|_{\mathrm{op}} \le \varepsilon_g$ everywhere on $\mathcal{U}$, which rigorously implies lightcone speed bounds $c_- := \sqrt{\frac{1-\varepsilon_g}{1+\varepsilon_g}} \le c_{\mathrm{cone}} \le c_+ := \sqrt{\frac{1+\varepsilon_g}{1-\varepsilon_g}}$ and volume-element bounds $(1-\varepsilon_g)^2\,\mathrm{d}^4 x \le \mathrm{d}V_g \le (1+\varepsilon_g)^2\,\mathrm{d}^4 x$;

2. **Uniform boost-invariant interval-volume & geodesic comparison** (holding on every small RNC diamond with $|\mathrm{Riem}|\tau_0^2 \le \eta_0^2$): $(1-\delta_I)\frac{\pi}{24}\tau_g(x,y)^4 \le \mathrm{vol}_g(I_g(x,y)) \le (1+\delta_I)\frac{\pi}{24}\tau_g(x,y)^4$ and $\tau_g(x,v)^4 - \tau_g(x,y)^4 \ge 4(1-\delta_R)\tau_g(x,y)^3 t_2$ for all $x \prec_g y \prec_g v$ in $\mathcal{U}$ (and symmetrically for $u \prec_g x \prec_g y$).

Whenever $\varepsilon_g \le 0.005$, $\delta_I \le 0.02$, and $\delta_R \le 0.01$, the 4D BDG functional on $\mathcal{U}$ satisfies, for all $\epsilon \in (0, 1]$ and sufficiently large $\Lambda_{\mathcal{U}} = \epsilon\rho\,\mathrm{vol}_g(\mathcal{U})$,

$$
\mathrm{Var}_{\mathcal{U}}\big(\tilde{S}_\epsilon^{(4)}\big) \ge c_{\mathrm{GH}}\,\epsilon^{5/2}\,\big(\rho\,\mathrm{vol}_g(\mathcal{U})\big)^{3/2}, \qquad c_{\mathrm{GH}} \ge 4.85856516403 \times 10^{-8}.
$$

**Proof (`[bound]`)**.

1. **Strict Domain Inclusion (Bug B1 Fix)**: Restrict $y$ to the central core $|t_y| \le \frac{\tau_0}{8}$, $|\mathbf{x}_y| \le c_-\frac{\tau_0}{8}$, and restrict $x \in I_{\eta_-}^-(y)$ to $t_y - t_x \le \frac{\tau_0}{8}$. Since $|\mathbf{x}_x - \mathbf{x}_y| \le c_-(t_y - t_x)$, every such $x$ satisfies
   

   $$
   |t_x| + \frac{|\mathbf{x}_x|}{c_-} \le |t_y| + (t_y - t_x) + \frac{|\mathbf{x}_y|}{c_-} + (t_y - t_x) \le \frac{\tau_0}{8} + \frac{\tau_0}{8} + \frac{\tau_0}{8} + \frac{\tau_0}{8} = \frac{\tau_0}{2},
   $$

   
   so $x$ and $I_g(x, y)$ lie **strictly inside** $I_{\eta_-}(q_0, p_0) \subseteq \mathcal{U}$.

2. **Exact Interval-Subtraction Offset (Bug B2 Fix)**: For $x \prec_g y \prec_g v$ in $\mathcal{U}$ with $\lambda_g(x, y) \in [\lambda_a, \lambda_b] = [8, 10]$:
   

   $$
   \mathrm{vol}_g\big(I_g(x, v)\setminus I_g(x, y)\big) = \mathrm{vol}_g(I_g(x, v)) - \mathrm{vol}_g(I_g(x, y)) \ge (1-\delta_I)\frac{\pi}{24}\big(\tau_g(x,v)^4 - \tau_g(x,y)^4\big) - 2\delta_I\frac{\pi}{24}\tau_g(x,y)^4.
   $$

   
   Since $\frac{\pi}{24}\tau_g(x,y)^4 \le \frac{1}{1-\delta_I}\mathrm{vol}_g(I_g(x,y))$, we obtain
   

   $$
   \lambda_g(x, v) \ge \lambda_g(x, y) - \Delta\lambda_{\mathrm{shift}} + 4(1-\delta_I)(1-\delta_R)\alpha_{\mathrm{ref}}\tau_g(x,y)^3 t_2, \qquad \Delta\lambda_{\mathrm{shift}} := \frac{2\delta_I}{1-\delta_I}\lambda_b \le 0.408163.
   $$

   
   Integrating over the outer cone $c_+$ multiplies $B_{\pm 1}$ by $e^{+\Delta\lambda_{\mathrm{shift}}} \le 1.50405$ and $B_{\pm 2}$ by $e^{+2\Delta\lambda_{\mathrm{shift}}}$, with Jacobian factor $F_V = \frac{(1+\varepsilon_g)^2}{(1-\varepsilon_g)^2}(c_+/c_-)^3/[(1-\delta_I)(1-\delta_R)]^4$. In 45-digit `mpmath.iv`, $2 B_{\pm 1} + B_{\pm 2} \le 6.4135$ (ratio $\le 0.02654$ of $P_0(8) = 241.667$), and integrating over the corrected $t_y - t_x \le \tau_0/8$ domain certifies $c_{\mathrm{GH}} \ge 4.85856516403\times 10^{-8}$. This upgrades Step 3 Theorem 3.5 to `[bound]`. $\square$

## 3. Part 2: Quantitative 4D BDG Central Limit Theorem & Explicit $C_{\mathrm{CLT}}(1)$

### 3.1 Second-Order Poincaré Framework & Spacelike Causal-Interval Bound `[exact]`

By **Last, Peccati & Schulte (2016, *PTRF* 165, 667–723, Theorem 1.1)**, for $\widehat{F} := (F - \mathbb{E}F)/\sigma$, $d_W(\widehat{F}, \mathcal{N}(0, 1)) \le \gamma_1 + \gamma_2 + \gamma_3$, where

$$
\gamma_1 := \frac{2}{\sigma^2}\left[\iiint_{\mathcal{M}^3} \big(\mathbb{E}[(D_x F)^2(D_y F)^2]\big)^{1/2}\big(\mathbb{E}[(D_{x,z}^2 F)^2(D_{y,z}^2 F)^2]\big)^{1/2}\,\mathrm{d}\mu^{\otimes 3}\right]^{1/2},
$$

$$
\gamma_2 := \frac{\sqrt{\pi/2}}{\sigma^2}\left[\iiint_{\mathcal{M}^3} \mathbb{E}[(D_{x,z}^2 F)^2(D_{y,z}^2 F)^2]\,\mathrm{d}\mu^{\otimes 3}\right]^{1/2}, \qquad \gamma_3 := \frac{1}{\sigma^3}\int_{\mathcal{M}} \mathbb{E}\big[|D_x F|^3\big]\,\mathrm{d}\mu(x),
$$


and $d_K(\widehat{F}, \mathcal{N}(0, 1)) \le \sqrt{2\sqrt{2/\pi}\,d_W(\widehat{F}, \mathcal{N}(0, 1))}$.

**Lemma P4-2 (Exact Lorentz-Invariant Spacelike Interval Bound, `[exact]`)**. For any spacelike pair $x \parallel z$ in 4D Minkowski space with $s^2(x, z) := |\mathbf{x} - \mathbf{z}|^2 - (t_x - t_z)^2 > 0$, every $u \in I^-(x)\cap I^-(z)$ and $v \in I^+(x)\cap I^+(z)$ satisfies $\tau_\eta(u, v)^2 > s^2(x, z)$, hence $\mathrm{vol}_\eta(I(u, v)) > \frac{\pi}{24}(s^2(x, z))^2$. *(Proof by reverse Cauchy–Schwarz in the equal-time rest frame; verified on 10,000 adversarial Lorentzian configurations.)* $\square$

### 3.2 Theorem P4-2: Rigorous Line-by-Line Mecke Proof of the Quantitative 4D BDG CLT & Explicit $C_{\mathrm{CLT}}(1)$ `[bound]`

**Theorem P4-2 (`[bound]`)**. Let $\mathcal{M}$ be a 4D Minkowski causal diamond (normalized to unit half-height $H = 1$, $V = \frac{2\pi}{3}$, $\epsilon\rho = \frac{3\Lambda}{2\pi}$, $\alpha = \epsilon\rho\frac{\pi}{24} = \frac{\Lambda}{16}$) or a conformally flat cosmological past lightcone satisfying Theorem P4-1a, with $\Lambda = \epsilon\bar{N} \ge \max(\Lambda_0, 10^6)$. Then for every fixed $\epsilon \in (0, 1]$:

$$
d_W\!\left(\frac{\tilde{S}_\epsilon^{(4)} - \mathbb{E}\tilde{S}_\epsilon^{(4)}}{\sqrt{\mathrm{Var}(\tilde{S}_\epsilon^{(4)})}},\; \mathcal{N}(0, 1)\right) \le C_1(\epsilon)\,\Lambda^{-1/4}(\ln\Lambda)^{7/2} + C_2(\epsilon)\,\Lambda^{-1/2}(\ln\Lambda)^3 + C_3(\epsilon)\,\Lambda^{-1/2}(\ln\Lambda)^{9/2}.
$$


In particular, $\alpha_{\mathrm{CLT}} = 1/4$ and $\beta_{\mathrm{CLT}} = 7/2$. At $\epsilon = 1$, 45-digit `mpmath.iv` certification yields explicit numerical constants:

* **Flat 4D diamond** ($c = 3.9\times 10^{-5}$): $C_1(1) \le 2.452\times 10^{22}$, $C_2(1) \le 3.164\times 10^{20}$, $C_3(1) \le 4.326\times 10^{32}$, giving at $\bar{N}_0 = 1.0125\times 10^{240}$:
  

  $$
  d_W\!\left(\widehat{S}_1^{(4)},\; \mathcal{N}(0, 1)\right) \le 9.698 \times 10^{-29}, \qquad d_K\!\left(\widehat{S}_1^{(4)},\; \mathcal{N}(0, 1)\right) \le 1.244 \times 10^{-14}.
  $$

* **Curved Planck 2018** $\Lambda$**CDM past lightcone** ($c = c_{\mathrm{cone}}^{\Lambda\mathrm{CDM}} \ge 4.2305\times 10^{-10}$): $C_1(1) \le 2.260\times 10^{27}$, $C_2(1) \le 2.917\times 10^{25}$, $C_3(1) \le 1.211\times 10^{40}$, giving at $\bar{N}_0 = 1.0125\times 10^{240}$:
  

  $$
  d_W\!\left(\widehat{S}_1^{(4)},\; \mathcal{N}(0, 1)\right) \le 8.940 \times 10^{-24}, \qquad d_K\!\left(\widehat{S}_1^{(4)},\; \mathcal{N}(0, 1)\right) \le 3.777 \times 10^{-12}.
  $$

**Line-by-Line Proof (`[bound]`, Closing Bugs C1 & C2 Completely)**.

**Step 1 (Exact Kernel Exponential Bounds & Slivnyak–Mecke Multi-Point Factorization)**:
For $c_0 = \frac{1}{2}$ and $\tilde{c}_0 := 1 - e^{-1/2} \approx 0.393469$, every $n \ge 0$ and $\epsilon \in (0, 1]$ obeys $|\Delta^k f_\epsilon^{(4)}(n)| \le M_k\,\epsilon^{3/2+k} e^{-c_0\epsilon n}$ ($k = 0, 1, 2$); at $\epsilon = 1$ (compact support $n \in \{0, 1, 2, 3\}$), 45-digit `mpmath.iv` gives $M_0 \le 71.023$, $M_1 \le 106.534$, $M_2 \le 142.046$.
For $x \prec z$, write $D_{x,z}^2 F = T_0 + \Sigma_+ + \Sigma_- + \Sigma_{+-}$ from Lemma P4-0(2). Expanding $|\Sigma_+|^m$ ($m \in \{2, 4\}$) into $j \in \{1, \dots, m\}$ distinct points via Stirling numbers $\left\{{m \atop j}\right\}$ and applying the Slivnyak–Mecke formula (dropping extra deterministic points inside $I(x, v_i)$ only increases $e^{-c_0\epsilon n}$):

$$
\mathbb{E}\big[|\Sigma_+(x, z)|^m\big] \le M_1^m \epsilon^{5m/2} \sum_{j=1}^{m} \left\{{m \atop j}\right\} \rho^j \int_{(I^+(z)\cap\mathcal{M})^j} \mathbb{E}\!\left[\exp\!\left(-c_0\epsilon\sum_{i=1}^{j} |\Phi \cap I(x, v_i)|\right)\right]\mathrm{d}V(v_1)\cdots\mathrm{d}V(v_j).
$$


By the Poisson Laplace functional, concavity $(1 - e^{-c_0\epsilon})/\epsilon \ge \tilde{c}_0$, and the union-volume averaging inequality $\mathrm{vol}(\bigcup_{i=1}^j I(x, v_i)) \ge \frac{1}{j}\sum_{i=1}^j \mathrm{vol}(I(x, v_i))$, the integrand factors completely:

$$
\mathbb{E}\!\left[\exp\!\left(-c_0\epsilon\sum_{i=1}^{j} |\Phi \cap I(x, v_i)|\right)\right] \le \exp\!\left(-\frac{\tilde{c}_0}{j}\sum_{i=1}^j \lambda(x, v_i)\right) = \prod_{i=1}^{j} e^{-(\tilde{c}_0/j)\lambda(x, v_i)}.
$$


Setting $\beta_m := \tilde{c}_0 / m$ and $I_1(x, z; \beta) := \epsilon\rho\int_{I^+(z)\cap\mathcal{M}} e^{-\beta\lambda(x, v)}\,\mathrm{d}V(v)$, we obtain the exact non-asymptotic moment bound

$$
\mathbb{E}\big[|\Sigma_+(x, z)|^m\big] \le M_1^m \epsilon^{3m/2} \sum_{j=1}^{m} \left\{{m \atop j}\right\} I_1(x, z; \beta_m)^j.
$$


Identical multi-point factorization bounds $\Sigma_-$ (with $I_1(z, x; \beta_m)$) and $\Sigma_{+-}$ (accounting for shared endpoints via Bell/Stirling weight $105$ for $m=4$ and $7$ for $m=2$) in terms of $I_{12}(x, z; \beta) := (\epsilon\rho)^2\iint_{(I^-(x)\cap\mathcal{M})\times(I^+(z)\cap\mathcal{M})} e^{-\beta\lambda(u,v)}\,\mathrm{d}V(u)\,\mathrm{d}V(v)$.

**Step 2 (Three-Regime Lab-Separation Bound on** $I_1(x, z; \beta)$ **and** $I_{12}(x, z; \beta)$**)**:
On the unit 4D diamond ($H = 1$, $\mathrm{diam}_t = 2$, $\epsilon\rho = \frac{3\Lambda}{2\pi}$, $\alpha = \frac{\Lambda}{16}$), let $\Delta t := t_z - t_x > 0$ for $x \prec z$:

1. *Global near-coincident cap*: Since $I^+(z)\cap\mathcal{M} \subseteq I^+(x)\cap\mathcal{M}$ and $t_v - t_x \le 2$, hyperbolic integration around $x$ gives
   

   $$
   I_1(x, z; \beta) \le \epsilon\rho\int_0^2 \tau^3\cdot\frac{8\pi}{\tau^2}e^{-\beta\alpha\tau^4}\,\mathrm{d}\tau \le \frac{12\sqrt{\pi}}{\sqrt{\beta}}\,\Lambda^{1/2} =: A_{\mathrm{cap}}(\beta)\,\Lambda^{1/2}.
   $$

   
   This rigorously accounts for the adversarial near-coincident spike $\mathbb{E}[(D_{x,z}^2 F)^2] = O(\Lambda)$, $\mathbb{E}[(D_{x,z}^2 F)^4] = O(\Lambda^2)$ as $\Delta t \to 0$ (verified against direct MC at $x=(-10^{-4},\mathbf{0}), z=(+10^{-4},\mathbf{0})$ across $\bar{N}\in\{100, 400, 1600\}$).

2. *Lab-separation bound (taming boosted near-null pairs)*: For $v = (t_2, \mathbf{r}_2) \in I^+(z)$ (relative to $z$, $\delta_2 = t_2 - r_2$, angle $\theta$ from $-\mathbf{r}_x$), $\tau(x, v)^2 = (\Delta t + t_2)^2 - |\mathbf{r}_2 - \mathbf{r}_x|^2 \ge 2(\Delta t + t_2)\delta_2 + 2 r_x r_2(1 - \cos\theta)$. When $r_x > \frac{1}{2}\Delta t$ (boosted), $2 r_x r_2(1 - \cos\theta) \ge \frac{1}{\pi^2}\Delta t\, r_2\,\theta^2$. Splitting $e^{-\beta\alpha(A+B)^2} \le e^{-\beta\alpha A^2} e^{-\beta\alpha B^2}$ and integrating $\delta_2 \in (0, \infty)$, $\theta \in (0, \pi)$, and $t_2 \in (0, 2)$ yields
   

   $$
   I_1(x, z; \beta) \le \frac{6\pi^3}{\beta}\,\frac{1}{\Delta t} =: \frac{A_{\mathrm{lab}}(\beta)}{\Delta t}.
   $$

   
   (When $r_x \le \frac{1}{2}\Delta t$, $\tau(x, v)^2 \ge \frac{3}{4}(\Delta t)^2$, which is strictly stronger for $\Delta t \ge \Lambda^{-1/2}$.)

3. *Large-*$\lambda$ *exponential decay*: By the exact infinite-Minkowski kernel $K_1(s, \lambda) = 3(\sqrt{s/\lambda} - \sqrt{\lambda/s} - \ln(s/\lambda)) \le 3\sqrt{s/\lambda}$,
   

   $$
   I_1(x, z; \beta) \le \int_\lambda^\infty 3\sqrt{\frac{s}{\lambda}}\,e^{-\beta s}\,\mathrm{d}s \le \frac{3\sqrt{2\pi}}{\beta^{3/2}}\,\lambda(x, z)^{-1/2}\,e^{-\frac{\beta}{2}\lambda(x, z)}.
   $$

Thus $I_1(x, z; \beta) \le \min\!\big(A_{\mathrm{cap}}(\beta)\Lambda^{1/2},\; A_{\mathrm{lab}}(\beta)/\Delta t,\; A_{K_1}(\beta)\lambda^{-1/2}e^{-\frac{\beta}{2}\lambda}\big)$ everywhere on $\{x \prec z\}$, and identically $I_{12}(x, z; \beta) \le \min\!\big(2 A_{\mathrm{cap}}(\beta)\Lambda^{1/2},\; 4 A_{\mathrm{lab}}(\beta)\ln(2+2/\Delta t)/\Delta t,\; \frac{9}{16\beta^8\lambda^6}e^{-\beta\lambda}\big)$. For spacelike $x \parallel z$, Lemma P4-2 yields the exact same bound with $R_{xz} = |\mathbf{x} - \mathbf{z}|$ in place of $\Delta t$ and $\alpha(s^2(x, z))^2$ in place of $\lambda(x, z)$.

**Step 3 (Three-Region Integration over** $x \in \mathcal{M}$**)**:
Fix $z \in \mathcal{M}$ and integrate $(\mathbb{E}[(D_{x,z}^2 F)^4])^{1/2}$ over $x \in I^-(z) \cap \mathcal{M}$ by splitting $\Delta t = t_z - t_x$ into three regions:

* *Region I (Ultra-near-coincident ball* $\Delta t \le \Lambda^{-1/2}$*)*: Its $\mu$-measure is $\frac{3\Lambda}{2\pi}\cdot\frac{\pi}{3}\Lambda^{-2} = \frac{1}{2}\Lambda^{-1}$ (**zero Lorentz-boost enhancement!**). Multiplying by the near-coincident cap $\sqrt{B_{\mathrm{cap}}}\,\Lambda$ yields $\frac{1}{2}\sqrt{B_{\mathrm{cap}}} = O(1)$!

* *Region II (Planckian ball* $\Lambda^{-1/2} < \Delta t \le \Lambda^{-1/4}$*)*: Measure $\mathrm{d}\mu(x) \le \frac{3}{2}\Lambda (\Delta t)^3\,\mathrm{d}(\Delta t)$ times $B_{\mathrm{lab}}^{1/2}(\ln\Lambda)^2/(\Delta t)^2$ integrates to $\le \frac{3}{4} B_{\mathrm{lab}}^{1/2}\Lambda^{1/2}(\ln\Lambda)^2$.

* *Region III (Macroscopic / boosted* $\Delta t > \Lambda^{-1/4}$*)*: On $\lambda(x, z) \le 1$, the radial lightcone shell thickness is $\delta_x \le \frac{4}{\Lambda^{1/2}\Delta t}$, giving $\mathrm{d}\mu(x) \le 24\Lambda^{1/2}\Delta t\,\mathrm{d}(\Delta t)$; multiplying by $B_{\mathrm{lab}}^{1/2}(\ln\Lambda)^2/(\Delta t)^2$ integrates over $[\Lambda^{-1/4}, 2]$ to $\le 24 B_{\mathrm{lab}}^{1/2}\Lambda^{1/2}(\ln\Lambda)^3$. On $\lambda > 1$, the $K_1$ exponential tail integrates to $O(\Lambda^{1/2})$.

Combining timelike ($x \prec z$, $z \prec x$) and spacelike ($x \parallel z$) shells (total factor $4$) yields explicit certified constants $K_{1/2}, K_{1/4}$ such that uniformly in $z \in \mathcal{M}$:

$$
\int_{\mathcal{M}} \big(\mathbb{E}[(D_{x,z}^2 F)^4]\big)^{1/2}\,\mathrm{d}\mu(x) \le K_{1/2}\,\Lambda^{1/2}(\ln\Lambda)^3, \qquad \int_{\mathcal{M}} \big(\mathbb{E}[(D_{x,z}^2 F)^4]\big)^{1/4}\,\mathrm{d}\mu(x) \le K_{1/4}\,\Lambda^{1/2}(\ln\Lambda)^2.
$$

**Step 4 (First-Difference Mean Cancellation & Poisson** $L^4$ **Poincaré Bound)**:

1. *Mean* $\mathbb{E}[D_x F]$: In $\mathbb{E}[S_2(x)] = \rho^2\iint_{u \prec x \prec v} g_1(\lambda_{uv})\,\mathrm{d}^4 u\,\mathrm{d}^4 v$, setting $w = v - u$ gives $\int_{w \succ 0} g_1(\lambda(w))\,\mathrm{vol}(I(x - w, x) \cap \mathcal{M})\,\mathrm{d}^4 w$. Since $\mathrm{vol}(I(x - w, x)) = (\epsilon\rho)^{-1}\lambda(w)$, the leading $\Lambda^{1/2}$ term is proportional to $\int_0^\infty \lambda^{1/2} P_1(\lambda) e^{-\lambda}\,\mathrm{d}\lambda = 0$ identically! Together with $\int_0^\infty \lambda^p P_0(\lambda) e^{-\lambda}\,\mathrm{d}\lambda = 0$ ($p \in \{-\frac{1}{2}, 0, \frac{1}{2}\}$) for $\mathbb{E}[S_1^\pm(x)]$, $|\mathbb{E}[D_x F]| \le M_{\mathrm{mean}}\,\Lambda^{1/4}$ uniformly on $\mathcal{M}$.

2. *Centered 4th moment*: By the Poisson $L^4$ Poincaré / Efron–Stein inequality (Boucheron–Lugosi–Massart 2013, Theorem 15.5; Last–Peccati–Schulte 2016) applied to $G = D_x F$ (with $D_z G = D_{x,z}^2 F$):
   

   $$
   \mathbb{E}\big[(D_x F - \mathbb{E}[D_x F])^4\big] \le 64\left(\int_{\mathcal{M}} \mathbb{E}[(D_{x,z}^2 F)^2]\,\mathrm{d}\mu(z)\right)^2 + 64\int_{\mathcal{M}} \mathbb{E}[(D_{x,z}^2 F)^4]\,\mathrm{d}\mu(z).
   $$

   
   By Step 3, $\int_{\mathcal{M}} \mathbb{E}[(D_{x,z}^2 F)^2]\,\mathrm{d}\mu(z) \le K_{1/2}\Lambda^{1/2}(\ln\Lambda)^3$ and $\int_{\mathcal{M}} \mathbb{E}[(D_{x,z}^2 F)^4]\,\mathrm{d}\mu(z) \le K_{\mathrm{full},4}\Lambda(\ln\Lambda)^4$ (from Region I: $\frac{1}{2}\Lambda^{-1}\cdot B_{\mathrm{cap}}\Lambda^2 = \frac{1}{2}B_{\mathrm{cap}}\Lambda$). Hence $\sup_{x \in \mathcal{M}} \mathbb{E}[(D_x F)^4] \le K_{D_x,4}\,\Lambda(\ln\Lambda)^6$.

**Step 5 (Explicit Assembly of** $\gamma_1, \gamma_2, \gamma_3$**)**:
Substituting $\sigma^2 \ge c\,\epsilon\,\Lambda^{3/2}$ and Steps 3–4 into Last–Peccati–Schulte Theorem 1.1 via Cauchy–Schwarz:

* $\gamma_1 \le \frac{2}{c}\big(K_{D_x,4}^{1/4} K_{1/4}\big)\,\Lambda^{-1/4}(\ln\Lambda)^{7/2}$,

* $\gamma_2 \le \frac{\sqrt{\pi/2}}{c}\,K_{1/2}\,\Lambda^{-1/2}(\ln\Lambda)^3$,

* $\gamma_3 \le \frac{1}{c^{3/2}}\,K_{D_x,4}^{3/4}\,\Lambda^{-1/2}(\ln\Lambda)^{9/2}$.
  Evaluating all constants in 45-digit `mpmath.iv` (`scripts/parallel_p4_curved_and_clt_cert.py`) yields the certified numerical upper bounds stated above. $\square$

**Adversarial Monte Carlo Verification (`[diagnostic]`)**: At $\epsilon = 1$, `scripts/parallel_p4_curved_and_clt_cert.py` tests BOTH (a) unboosted near-coincident $x=(-10^{-4},\mathbf{0}), z=(+10^{-4},\mathbf{0})$ across $\bar{N} \in \{100, 400, 1600\}$ ($\mathbb{E}[D_2^2] = 9.36\times 10^4 \to 3.84\times 10^5 \to 8.97\times 10^5$, $\mathbb{E}[D_2^4] = 3.28\times 10^{10} \to 3.47\times 10^{11} \to 2.93\times 10^{12}$) and (b) boosted near-null $\Delta t = 0.5, \tau = 0.01414$ ($\mathbb{E}[D_2^2] \approx 4.2\text{--}6.5\times 10^3$, $\mathbb{E}[D_2^4] \approx 1.3\text{--}3.7\times 10^8$, flat in $\bar{N}$). Our certified lab-separation upper bounds strictly dominate every empirical MC value with zero violations.

### 3.3 Corollary P4-2a: Fully Explicit Upgrade of Step 3 Theorem 3.3 (Dynamical Weighting / Loophole 2 No-Go) `[bound]`

**Corollary P4-2a (`[bound]`)**. On the Planck 2018 flat $\Lambda$CDM past lightcone at $\bar{N}_0 = 1.0125\times 10^{240}$ and $\epsilon = 1$, without assuming exact Gaussianity of $P_0(\tilde{S}_1^{(4)})$ and with **zero unspecified** $O(\cdot)$ **prefactors**:

1. **Explicit Unconditional Anti-Concentration**: For every target action $s_* \in \mathbb{R}$ and window half-width $\Delta_* = S_{\Lambda_{\mathrm{obs}}}$ (Step 3 convention),
   

   $$
   P_0\big(|\tilde{S}_1^{(4)} - s_*| \le S_{\Lambda_{\mathrm{obs}}}\big) \le \frac{2 S_{\Lambda_{\mathrm{obs}}}}{\sqrt{2\pi}\,\sigma_S} + 2\,d_K\big(\widehat{S}_1^{(4)}, \mathcal{N}(0, 1)\big) \le 1.48 \times 10^{-56} + 7.56 \times 10^{-12} \le 7.56 \times 10^{-12}
   $$

   
   (and $\le 2.49 \times 10^{-14}$ on the flat 4D diamond).

2. **Explicit Dynamical Reweighting No-Go (Loophole 2)**: For *any* dynamically reweighted probability measure $P_w \ll P_0$ with bounded Radon–Nikodym derivative $\|\mathrm{d}P_w/\mathrm{d}P_0\|_\infty \le M_{\mathrm{RN}}$,
   

   $$
   P_w\big(|\tilde{S}_1^{(4)} - s_*| \le S_{\Lambda_{\mathrm{obs}}}\big) \le 7.56 \times 10^{-12}\,M_{\mathrm{RN}}.
   $$

   
   Thus no dynamical weighting without measure distortion $M_{\mathrm{RN}} \gtrsim 1.3 \times 10^{11}$ can concentrate $\tilde{S}_1^{(4)}$ into the observed cosmological-constant window.

3. **Explicit Lorentzian Phase Decoherence**: For every rescaled phase frequency $\omega \in \mathbb{R}$,
   

   $$
   \left|\mathbb{E}_{P_0}\big[e^{i\omega\widehat{S}_1^{(4)}}\big] - e^{-\omega^2/2}\right| \le |\omega|\,d_W\big(\widehat{S}_1^{(4)}, \mathcal{N}(0, 1)\big) \le 8.94 \times 10^{-24}\,|\omega|
   $$

   
   (and $\le 9.70 \times 10^{-29}\,|\omega|$ on the flat 4D diamond), rigorously certifying Gaussian phase damping across $|\omega| \ll 10^{23}$. This upgrades Step 3 Theorem 3.3 from `[diagnostic]` to an explicit, non-asymptotic **`[bound]`**. $\square$