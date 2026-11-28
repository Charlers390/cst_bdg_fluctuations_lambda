# Parallel Pure-Mathematics Proofs (Track B, Round 3 — Task P4-R3): Unconditional Curved-Spacetime Variance Lower Bounds, All-$\epsilon$ Quantitative 4D BDG Central Limit Theorem, and Manuscript Drop-In Table

**Isolation & Reproducibility Statement**: This document is self-contained and 100% independent of Task 1 Rounds 23–24. Every certified inequality, constant, quadrature cross-check, and multi-$\epsilon$ adversarial Monte Carlo test below is verified using strictly outward-rounded 45-digit `mpmath.iv` interval arithmetic and SymPy symbolic algebra in `scripts/parallel_p4_curved_and_clt_cert.py`.

**Round 3 Closure Summary**: Building on the audited and closed Part 1 (Lemma P4-0, Lemma P4-1, 12-slab Theorem P4-1a, and fixed Theorem P4-1b), this final revision closes all four surgical gaps (G1–G4) in Part 2 and extends the quantitative CLT to all $\epsilon \in (0, 1]$ (Theorem P4-3):

* **Gap G3 Closed (`[exact]`)**: Replaces `105` by the exact bipartite incidence count $B_4^2 = 225$ ($m=4$) and $B_2^2 = 4$ ($m=2$) via a 4-line bipartite spanning-forest leaf-pruning lemma.

* **Gap G4 Closed (`[bound]` + `[diagnostic]`)**: Proves explicit closed-form upper bounds on $I_{12}(x, z; \beta)$ on both $\{x \prec z\}$ and $\{x \parallel z\}$ (with exact $y = 1 - \cos\theta$ substitution giving $A_{\mathrm{lab}}(\beta) = 24\pi/\beta$), verified against direct Monte Carlo quadrature.

* **Gap G2 Closed (`[exact]` + `[bound]`)**: Eliminates the hardcoded `M_mean = 200` via the SymPy-verified exact identity $\mathbb{E}[S_1^\pm(x)] = \frac{4}{\sqrt{6}}\epsilon^{1/2}(e^{-\lambda_\pm(x)} - 1)$ and certified 45-digit `mpmath.iv` bounds $M_{\mathrm{mean,flat}} \le 3218.63$ and $M_{\mathrm{mean,cone}} \le 6.391\times 10^7$.

* **Gap G1 Closed (`[bound]`)**: Derives dedicated curved Planck 2018 $\Lambda$CDM CLT numerators ($G_{\mathrm{cap}} \le 4964.24$, $G_{\mathrm{lab}} \le 311.931$) via a 45-digit certified $\theta=0.65$ chord ratio $c_{0.65} = \inf_{\eta\in(0,\eta_0]} a(0.65\eta)/a(\eta) \ge 0.35279$, base-$1.25$ geometric shells, and a 2-regime local/distant shell split, certifying $d_W(\widehat{S}_1^{(4)}, \mathcal{N}(0, 1)) \le 1.779\times 10^{-9}$ directly on the curved $\Lambda$CDM past lightcone.

* **Priority 2 (Theorem P4-3, `[bound]`)**: Certifies universal all-$\epsilon \in (0, 1]$ kernel constants $\widetilde{M}_0, \widetilde{M}_1, \widetilde{M}_2$ and exact $\epsilon$-exponents $q_i$, proving $d_W(\widehat{S}_{\epsilon_*}^{(4)}, \mathcal{N}(0, 1)) \le 2.578\times 10^{-12}$ ($d_K \le 2.028\times 10^{-6}$) across the entire Region III boundary $\ell_k^*/\ell_p \in [1.401\times 10^{11}, 1.470\times 10^{12}]$ on the 4D diamond, plus multi-$\epsilon \in \{0.1, 0.5, 1.0\}$ adversarial MC verification.

**Epistemic Tag Legend**: `[exact]` = algebraic/analytic identity; `[bound]` = rigorous non-asymptotic inequality certified analytically and/or in outward-rounded 45-digit `mpmath.iv`; `[conditional]` = prior result contingent on an unproved assumption; `[diagnostic]` = finite-$\bar{N}$ Monte Carlo or quadrature verification; `[open]` = remaining constant-tightening or unproved refinement.

## 1. Normalization, Exact Kernel Alignment, and Moment Identities `[exact]`

Let $(\mathcal{M}, g)$ be a 4D causal domain of volume $V = \mathrm{vol}_g(\mathcal{M}) > 0$, $\Phi \sim \mathrm{PPP}(\mu_g)$ with $\mathrm{d}\mu_g = \rho\,\mathrm{d}V_g$, $\bar{N} = \rho V$, smearing parameter $\epsilon \in (0, 1]$, and $\Lambda := \epsilon\bar{N}$. For $x \prec y$, $I(x, y) := I^+(x)\cap I^-(y)$ and $n(x, y) := |\Phi \cap I(x, y)|$. The dimensionless 4D smeared BDG action is

$$
\tilde{S}_\epsilon^{(4)}(\Phi) = a_N(\epsilon)\,|\Phi| + \sum_{x \prec y \text{ in }\Phi} f_\epsilon^{(4)}\big(n(x, y)\big), \qquad a_N(\epsilon) = \frac{4}{\sqrt{6}}\,\epsilon,
$$

$$
f_\epsilon^{(4)}(n) = \frac{4}{\sqrt{6}}\,\epsilon^{3/2}(1-\epsilon)^n \sum_{j=0}^{3} c_j \left(\frac{\epsilon}{1-\epsilon}\right)^j \binom{n}{j}, \qquad (c_0, c_1, c_2, c_3) = (-1,\; 9,\; -16,\; 8).
$$

**Exact Identities (`[exact]`)**:

1. At $\epsilon = 1$: $f_1^{(4)}(0) = -4/\sqrt{6}$, $f_1^{(4)}(1) = 36/\sqrt{6}$, $f_1^{(4)}(2) = -64/\sqrt{6}$, $f_1^{(4)}(3) = 32/\sqrt{6}$, $f_1^{(4)}(n) = 0$ ($n \ge 4$).

2. For $N \sim \mathrm{Poi}(\lambda/\epsilon)$, $g_k(\lambda) := \mathbb{E}[\Delta^k f_\epsilon^{(4)}(N)] = \frac{4}{\sqrt{6}}\epsilon^{3/2+k} e^{-\lambda} P_k(\lambda)$ with
   

   $$
   P_0(\lambda) = -1 + 9\lambda - 8\lambda^2 + \frac{4}{3}\lambda^3, \qquad P_1(\lambda) = 10 - 25\lambda + 12\lambda^2 - \frac{4}{3}\lambda^3, \qquad P_2(\lambda) = -35 + 49\lambda - 16\lambda^2 + \frac{4}{3}\lambda^3.
   $$

3. Flat-4D moment cancellations: $\int_0^\infty \lambda^p P_0(\lambda) e^{-\lambda}\,\mathrm{d}\lambda = 0$ ($p \in \{-\frac{1}{2}, 0, \frac{1}{2}\}$), $= 1$ ($p=1$); $\int_0^\infty \lambda^p P_1(\lambda) e^{-\lambda}\,\mathrm{d}\lambda = 0$ ($p \in \{\frac{1}{2}, 1\}$).

4. **Exact 4D Diamond** $S_1^\pm$ **Expectation Identity (`[exact]`)**: With $K_{\mathrm{diam}}(s, \lambda_+) := 3(\sqrt{\lambda_+/s} - \sqrt{s/\lambda_+} - \ln(\lambda_+/s))$, SymPy verifies identically for all $\lambda_+ > 0$:
   

   $$
   \int_0^{\lambda_+} K_{\mathrm{diam}}(s, \lambda_+)\,P_0(s)\,e^{-s}\,\mathrm{d}s = e^{-\lambda_+} - 1.
   $$

## 2. Part 1: Unconditional Variance Lower Bounds on Curved 4D Spacetimes (Closed in Round 2)

### 2.1 Lemma P4-0 (`[exact]`) & Lemma P4-1 (`[exact]`)

**Lemma P4-0 (`[exact]`)**. For distinct $x, y \in \mathcal{M}\setminus\Phi$:

1. $D_x \tilde{S}_\epsilon^{(4)}(\Phi) = a_N(\epsilon) + \sum_{v\in\Phi\cap I^+(x)} f_\epsilon^{(4)}(n(x,v)) + \sum_{u\in\Phi\cap I^-(x)} f_\epsilon^{(4)}(n(u,x)) + \sum_{u\prec x\prec v} \Delta f_\epsilon^{(4)}(n(u,v))$.

2. For $x \prec y$, $D_{x,y}^2 \tilde{S}_\epsilon^{(4)}(\Phi) = f_\epsilon^{(4)}(n(x,y)) + \sum_{v\in\Phi\cap I^+(y)} \Delta f_\epsilon^{(4)}(n(x,v)) + \sum_{u\in\Phi\cap I^-(x)} \Delta f_\epsilon^{(4)}(n(u,y)) + \sum_{u\prec x,\,v\succ y} \Delta^2 f_\epsilon^{(4)}(n(u,v))$; symmetrically for $y \prec x$; for $x \parallel y$, $D_{x,y}^2 \tilde{S}_\epsilon^{(4)}(\Phi) = \sum_{u\in I^-(x)\cap I^-(y),\,v\in I^+(x)\cap I^+(y)} \Delta^2 f_\epsilon^{(4)}(n(u,v))$.

3. For $x \prec y$, $\psi_2(x,y) := \mathbb{E}[D_{x,y}^2 \tilde{S}_\epsilon^{(4)}] = g_0(\lambda_{xy}) + \rho\int_{I^+(y)\cap\mathcal{M}} g_1(\lambda_{xv})\,\mathrm{d}V_g + \rho\int_{I^-(x)\cap\mathcal{M}} g_1(\lambda_{uy})\,\mathrm{d}V_g + \rho^2\iint_{(I^-(x)\cap\mathcal{M})\times(I^+(y)\cap\mathcal{M})} g_2(\lambda_{uv})\,\mathrm{d}V_g^{\otimes 2}$ (verified to $1.11\times 10^{-14}$ vs. Poisson sums and $0.79\sigma$ vs. finite-Poisson MC).

4. By Last–Penrose (2011, *PTRF* 150, 663–690), for any pairwise disjoint $\Omega_1, \dots, \Omega_K \subseteq \{x \prec y\}$, $\mathrm{Var}(\tilde{S}_\epsilon^{(4)}) \ge \sum_{k=1}^K \rho^2 \iint_{\Omega_k} \psi_2(x, y)^2\,\mathrm{d}V_g(x)\,\mathrm{d}V_g(y)$. $\square$

**Lemma P4-1 (`[exact]`)**. On any causal Lorentzian manifold $(\mathcal{M}, g)$ and any $u \prec x \prec y \prec v$, $(I(x,v)\setminus I(x,y)) \cap (I(u,y)\setminus I(x,y)) = \emptyset$, so $\lambda_g(u, v) \ge \lambda_g(x, y) + \epsilon\rho\,\mathrm{vol}_g(I(x,v)\setminus I(x,y)) + \epsilon\rho\,\mathrm{vol}_g(I(u,y)\setminus I(x,y))$. In 4D Minkowski rest-frame coordinates of $(x, y)$, $\mathrm{vol}_\eta(I(x,v)\setminus I(x,y)) > \frac{\pi}{24}\cdot 4\tau_0^3 t_2$ and $\mathrm{vol}_\eta(I(u,y)\setminus I(x,y)) > \frac{\pi}{24}\cdot 4\tau_0^3 t_1$. $\square$

### 2.2 Theorem P4-1a (`[bound]`) — Multi-Slab Curved FLRW / Planck 2018 $\Lambda$CDM / $dS_4$ Past Lightcones

**Theorem P4-1a (`[bound]`)**. On a conformally flat 4D cosmological past lightcone $\mathrm{d}s^2 = a(\eta)^2(-\mathrm{d}\eta^2 + \mathrm{d}\mathbf{x}^2)$, $\mathcal{M} = J^-(p_0) \cap \{\eta \ge \eta_{\mathrm{in}}\}$ with non-decreasing continuous $a(\eta)$ (allowing $a(\eta_{\mathrm{in}}) = 0$), let $\{S_k\}_{k=1}^K$ be pairwise disjoint conformal slabs $S_k = J^-(p_0) \cap \{\eta \in (\eta_{1,k}, \eta_{2,k}]\}$ with double-chord convex-combination deep-past control ($\theta_{s,k} \in (0, 1)$) and exact gamma-moment polynomials $J_1^{\mathrm{ex}}(\lambda) = 8\lambda^3 + 24\lambda^2 + 54\lambda + 60$, $J_2^{\mathrm{ex}}(\lambda) = 48\lambda^3 + 576\lambda^2 + 2916\lambda + 5940$. Then for all $\epsilon \in (0, 1]$ and $\Lambda = \epsilon\bar{N} \ge \Lambda_0 = \max_k \Lambda_{0,k}$, $\mathrm{Var}_{\mathcal{M}}(\tilde{S}_\epsilon^{(4)}) \ge (\sum_{k=1}^K c_{\mathrm{cone}}^{(k)})\,\epsilon^{5/2}\bar{N}^{3/2}$.

**Certified Planck 2018** $\Lambda$**CDM (+radiation** $\Omega_{r,0} = 9.15\times 10^{-5}$**,** $\Omega_{m,0} = 0.315$**,** $\Omega_{\Lambda,0} = 0.6849085$**,** $\bar{N}_0 = 1.0125\times 10^{240}$**) (`[bound]`)**:

* 12 disjoint slabs $z \in [0.25, 1.45]$: $c_{\mathrm{cone}}^{\Lambda\mathrm{CDM}} \ge 4.23049598115 \times 10^{-10}$, $\Lambda_0 \le 3.8650245 \times 10^{12}$.

* Step 3 §4.4 convention ($\delta S = \frac{\delta\Lambda V}{2\ell_p^2}$): $\delta\Lambda_{\mathrm{local}}/\Lambda_{\mathrm{obs}} \ge 5.403\times 10^{55}$, $\ell_k^*/\ell_p \ge 1.401\times 10^{11}$ (flat Thm 3.2: $1.640\times 10^{58}$ / $4.395\times 10^{11}$; convention-invariant ratio $(c_{\mathrm{cone}}/c_{\mathrm{flat}})^{1/10} \ge 0.3188$).

* Full EH convention ($\delta S = \frac{\delta\Lambda V}{\ell_p^2}$): $\delta\Lambda_{\mathrm{local}}/\Lambda_{\mathrm{obs}} \ge 2.701\times 10^{55}$, $\ell_k^*/\ell_p \ge 1.220\times 10^{11}$.

* $dS_4$ past lightcone ($z_{\mathrm{in}} = 10$): $c_{\mathrm{cone}}^{dS_4} \ge 2.510816233 \times 10^{-12}$. $\square$

### 2.3 Theorem P4-1b (`[bound]`) — General Globally Hyperbolic 4D Spacetimes

**Theorem P4-1b (`[bound]`)**. On any convex normal Alexandrov diamond $\mathcal{U} = I_g(q_0, p_0)$ of a smooth 4D globally hyperbolic manifold $(\mathcal{M}, g)$ admitting coordinates with operator-norm metric-tensor envelope $\|g_{\mu\nu} - \eta_{\mu\nu}\|_{\mathrm{op}} \le \varepsilon_g \le 0.005$ (implying $c_\pm = \sqrt{(1\pm\varepsilon_g)/(1\mp\varepsilon_g)}$ and $(1-\varepsilon_g)^2 \le \sqrt{-\det g} \le (1+\varepsilon_g)^2$) and boost-invariant interval-volume / geodesic comparison ($\delta_I \le 0.02$, $\delta_R \le 0.01$): restricting to $|t_y| \le \tau_0/8$, $|\mathbf{x}_y| \le c_-\tau_0/8$, and $t_y - t_x \le \tau_0/8$ (strictly guaranteeing $|t_x| + |\mathbf{x}_x|/c_- \le \tau_0/2$, hence $I_g(x,y) \subset I_{\eta_-}(q_0, p_0) \subseteq \mathcal{U}$) and incorporating the exact interval-subtraction offset $\Delta\lambda_{\mathrm{shift}} = \frac{2\delta_I}{1-\delta_I}\lambda_b \le 0.408163$ ($e^{+\Delta\lambda_{\mathrm{shift}}} \le 1.50405$) certifies

$$
\mathrm{Var}_{\mathcal{U}}\big(\tilde{S}_\epsilon^{(4)}\big) \ge c_{\mathrm{GH}}\,\epsilon^{5/2}\,\big(\rho\,\mathrm{vol}_g(\mathcal{U})\big)^{3/2}, \qquad c_{\mathrm{GH}} \ge 4.85856516403 \times 10^{-8}. \qquad \square
$$

## 3. Part 2: Quantitative All-$\epsilon$ 4D BDG CLT (Gaps G1–G4 Closed & Region III)

### 3.1 Universal All-$\epsilon$ Kernel Bounds, Bipartite Spanning-Forest Lemma, and Explicit $I_{12}$ / Spacelike Bounds `[exact]` + `[bound]`

**Lemma P4-2 (Exact Spacelike Interval Bound, `[exact]`)**. For any spacelike $x \parallel z$ in 4D Minkowski space with $s^2(x, z) = |\mathbf{x} - \mathbf{z}|^2 - (t_x - t_z)^2 > 0$, every $u \in I^-(x)\cap I^-(z)$ and $v \in I^+(x)\cap I^+(z)$ satisfies $\tau_\eta(u, v)^2 > s^2(x, z)$, hence $\mathrm{vol}_\eta(I(u, v)) > \frac{\pi}{24}(s^2(x, z))^2$. $\square$

**Lemma P4-3 (Universal All-**$\epsilon$ **Kernel Bounds, `[exact]` + `[bound]`)**. Define $h_j(n) := \epsilon^j (1-\epsilon)^{n-j}\binom{n}{j}$ ($j \in \{0,1,2,3\}$). By Pascal's identity, $\Delta h_j(n) = \epsilon(h_{j-1}(n) - h_j(n))$ (with $h_{-1} \equiv 0$), so for every $\epsilon \in (0, 1]$ and $n \ge 0$, $\Delta^k f_\epsilon^{(4)}(n) = \frac{4}{\sqrt{6}}\epsilon^{3/2+k}\sum_{j=0}^3 c_j^{(k)} h_j(n)$ with $c^{(0)} = (-1, 9, -16, 8)$, $c^{(1)} = (10, -25, 24, -8)$, and $c^{(2)} = (-35, 49, -32, 8)$. Using $(1-\epsilon)^{n-j} \le e^{\epsilon j} e^{-\epsilon n}$ and $\sup_{x \ge 0} \frac{x^j}{j!} e^{-x/2} = (2j/e)^j/j!$, we have $h_j(n)\,e^{\frac{1}{2}\epsilon n} \le B_j(\epsilon) := e^{-(1-\epsilon)j}\frac{(2j)^j}{j!} \le \frac{(2j)^j}{j!} \in \{1, 2, 8, 36\}$. Hence for all $\epsilon \in (0, 1]$ and $n \ge 0$:

$$
|\Delta^k f_\epsilon^{(4)}(n)| \le M_k(\epsilon)\,\epsilon^{3/2+k}\,e^{-\frac{1}{2}\epsilon n} \le \widetilde{M}_k\,\epsilon^{3/2+k}\,e^{-\frac{1}{2}\epsilon n} \qquad (k = 0, 1, 2),
$$


with $\widetilde{M}_0 = \frac{1740}{\sqrt{6}} \le 710.352$, $\widetilde{M}_1 = \frac{2160}{\sqrt{6}} \le 881.816$, $\widetilde{M}_2 = \frac{2708}{\sqrt{6}} \le 1105.536$ (and tighter $M_k(\epsilon)$ at $\epsilon \ll 1$, e.g. $M_k(0^+) \le (79.6, 125.6, 193.3)$, and compact-support $M_k(1) \le (71.023, 106.534, 142.046)$ at $\epsilon = 1$). Moreover, by concavity of $1 - e^{-x}$, $(1 - e^{-\frac{1}{2}\epsilon})/\epsilon \ge \tilde{c}_0 := 1 - e^{-1/2} \ge 0.393469$ for all $\epsilon \in (0, 1]$. $\square$

**Lemma P4-4 (Bipartite Spanning-Forest Leaf-Pruning Bound — Gap G3 Closure, `[exact]`)**. Let $\Phi_- := \Phi \cap I^-(x)$ and $\Phi_+ := \Phi \cap I^+(z)$ (or $I^-(x)\cap I^-(z)$ and $I^+(x)\cap I^+(z)$ for $x \parallel z$; disjoint by chronology). Expanding $|\Sigma_{+-}(x, z)|^m$ ($m \in \{2, 4\}$) over $m$-tuples $((u_1, v_1), \dots, (u_m, v_m)) \in (\Phi_- \times \Phi_+)^m$ partitions $\{1, \dots, m\}$ independently among $u_i$ ($B_m$ partitions) and $v_i$ ($B_m$ partitions), yielding at most $B_m^2$ bipartite incidence multigraphs $G = (U \sqcup V, E)$ ($B_2^2 = 4$, $B_4^2 = 15^2 = 225$). By Slivnyak–Mecke and union-volume averaging $\mathrm{vol}(\bigcup_{e \in E} I(u_e, v_e)) \ge \frac{1}{m}\sum_{e \in E} \mathrm{vol}(I(u_e, v_e))$ ($\beta_m := \tilde{c}_0/m$), dropping non-tree edges to any spanning forest $T = \bigsqcup_{r=1}^c T_r \subseteq G_{\mathrm{sim}}$ ($c \ge 1$, $\sum_r (|V(T_r)| - 1) = |E(T)| \le m$, $|U| + |V| = |E(T)| + c \le 2m$) gives

$$
\mathbb{E}\big[|\Sigma_{+-}(x, z)|^m\big] \le M_2(\epsilon)^m \epsilon^{3m/2} \sum_{G} \epsilon^{2m - (|U|+|V|)} \prod_{r=1}^{c} \mathcal{I}(T_r).
$$


For each tree component $T_r$, iteratively integrating out any leaf $w \in V(T_r)$ (adjacent to $w'$) contributes at most $B_{I_1}(x, z; \beta_m)$ (since $t_z - t_{w'} > \Delta t$ and $\lambda(w', z) > \lambda(x, z)$ for $w' \in U$, and symmetrically for $w' \in V$), reducing $T_r$ to a single edge of value $I_{12}(x, z; \beta_m)$. Thus $\mathcal{I}(T_r) \le I_{12}(x, z; \beta_m) \cdot B_{I_1}(x, z; \beta_m)^{|V(T_r)| - 2}$, and since $\epsilon^{2m - (|U|+|V|)} \le 1$,

$$
\mathbb{E}\big[|\Sigma_{+-}(x, z)|^m\big] \le B_m^2\,M_2(\epsilon)^m\,\epsilon^{3m/2}\,\max\!\big(1,\; I_{12}(x, z; \beta_m),\; B_{I_1}(x, z; \beta_m)\big)^m. \qquad \square
$$

**Lemma P4-5 (Explicit** $I_1$ **and** $I_{12}$ **Lab-Separation & Spacelike Bounds — Gap G4 Closure, `[bound]`)**. On the unit 4D Minkowski causal diamond ($H = 1$, $V = \frac{2\pi}{3}$, $\epsilon\rho = \frac{3\Lambda}{2\pi}$, $\alpha = \frac{\Lambda}{16}$), for any $\beta > 0$:

1. **1-point integral** $I_1(x, z; \beta) = \epsilon\rho\int_{I^+(z)\cap\mathcal{M}} e^{-\beta\lambda(x, v)}\,\mathrm{d}^4 v$ **(**$x \prec z$**,** $\Delta t = t_z - t_x > 0$**)**:

   * *Cap*: Hyperbolic integration around $x$ ($t_v - t_x \le 2$) gives $I_1(x, z; \beta) \le A_{\mathrm{cap}}(\beta)\Lambda^{1/2}$ with $A_{\mathrm{cap}}(\beta) := \frac{12\sqrt{\pi}}{\sqrt{\beta}}$.

   * *Lab bound*: For $v = (t_2, \mathbf{r}_2) \in I^+(z)$ ($\delta_2 = t_2 - r_2$, angle $\theta$ from $-\mathbf{r}_x$), $\tau(x, v)^2 \ge 2(\Delta t + t_2)\delta_2 + 2 r_x r_2(1 - \cos\theta)$. Substituting $y = 1 - \cos\theta \in [0, 2]$ ($\sin\theta\,\mathrm{d}\theta = \mathrm{d}y$ exactly!) and splitting $e^{-\beta\alpha(A+B)^2} \le e^{-\beta\alpha A^2}e^{-\beta\alpha B^2}$ yields (for $r_x \ge \frac{1}{2}\Delta t$, $r_2 \ge \frac{1}{2}t_2$)
     

     $$
     \int_0^\infty e^{-\beta\alpha\cdot 4(\Delta t+t_2)^2\delta_2^2}\,\mathrm{d}\delta_2 = \frac{\sqrt{\pi}}{4\sqrt{\beta\alpha}(\Delta t+t_2)}, \qquad \int_0^2 e^{-\beta\alpha(\frac{1}{2}\Delta t\,t_2 y)^2}\,\mathrm{d}y \le \frac{\sqrt{\pi}}{\sqrt{\beta\alpha}\,\Delta t\,t_2}.
     $$

     
     Multiplying by $\epsilon\rho\cdot 2\pi t_2^2 = 3\Lambda t_2^2$ ($\alpha^{-1} = 16/\Lambda$) and integrating $t_2 \in [0, 2]$ gives $I_1(x, z; \beta) \le \frac{24\pi}{\beta\,\Delta t} =: \frac{A_{\mathrm{lab}}(\beta)}{\Delta t}$.

   * *Large-*$\lambda$ *decay*: $I_1(x, z; \beta) \le \frac{3\sqrt{2\pi}}{\beta^{3/2}}\lambda(x, z)^{-1/2} e^{-\frac{\beta}{2}\lambda(x, z)}$.

2. **2-point integral** $I_{12}(x, z; \beta) = (\epsilon\rho)^2\iint_{(I^-(x)\cap\mathcal{M})\times(I^+(z)\cap\mathcal{M})} e^{-\beta\lambda(u, v)}\,\mathrm{d}^4 u\,\mathrm{d}^4 v$:

   * *Universal Cap (all* $x, z \in \mathcal{M}$*, timelike or spacelike)*: Changing variables to $w = v - u \succ 0$ and noting $\mathrm{vol}(\{u \in I^-(x) : u + w \in I^+(z)\}) \le \mathrm{vol}(I(x - w, x)) = (\epsilon\rho)^{-1}\lambda(w)$ yields
     

     $$
     I_{12}(x, z; \beta) \le \epsilon\rho\int_0^2 \tau^3\cdot\frac{8\pi}{\tau^2}(\alpha\tau^4)e^{-\beta\alpha\tau^4}\,\mathrm{d}\tau = \frac{6\sqrt{\pi}}{\beta^{3/2}}\,\Lambda^{1/2} =: A_{12,\mathrm{cap}}(\beta)\,\Lambda^{1/2}.
     $$

   * *Lab bound (*$x \prec z$*)*: Using $\lambda(u, v) \ge \frac{1}{2}\lambda(u, z) + \frac{1}{2}\lambda(u, v)$, integrate $v$ first via $I_1(u, z; \beta/2) \le \frac{A_{\mathrm{lab}}(\beta/2)}{\Delta t + t_1}$, then integrate $(\delta_1, \theta_1)$ as above to obtain $\frac{12\pi}{\beta/2}\frac{t_1}{\Delta t(\Delta t + t_1)}\cdot\frac{A_{\mathrm{lab}}(\beta/2)}{\Delta t + t_1}\,\mathrm{d}t_1$. Integrating $t_1 \in [0, 2]$ via $\int_0^2 \frac{t_1}{(\Delta t + t_1)^2}\,\mathrm{d}t_1 \le \ln(2 + 2/\Delta t)$ gives
     

     $$
     I_{12}(x, z; \beta) \le \frac{A_{\mathrm{lab}}(\beta/2)^2}{2}\,\frac{\ln(2 + 2/\Delta t)}{\Delta t} =: A_{12,\mathrm{lab}}(\beta)\,\frac{\ln(2 + 2/\Delta t)}{\Delta t}.
     $$

   * *Spacelike* $x \parallel z$ *(*$R_{xz} = |\mathbf{x} - \mathbf{z}|$*,* $\lambda_s = \alpha(s^2(x, z))^2$*)*: By Lemma P4-2, every $(u, v) \in (I^-(x)\cap I^-(z)) \times (I^+(x)\cap I^+(z))$ satisfies $\lambda(u, v) > \lambda_s$ and $t_v - t_u > R_{xz}$; applying the same $v$-then-$u$ integration (swapping $x \leftrightarrow z$ if $t_x > t_z$) yields the identical bound with $R_{xz}$ in place of $\Delta t$ and $\lambda_s$ in place of $\lambda(x, z)$.

*(Numerically cross-checked against direct 8D Monte Carlo quadrature of* $I_{12}$ *at* $\Lambda = 400$ *in `scripts/parallel_p4_curved_and_clt_cert.py`: MC* $186.6 \le 6894$ *near-coincident, MC* $2.533 \le 6894$ *boosted near-null.)* $\square$

### 3.2 Dedicated Curved-Cone Numerators (Gap G1 Closure) & Certified Mean Bound (Gap G2 Closure) `[bound]`

**Lemma P4-6 (Certified First-Difference Mean Bounds — Gap G2 Closure, `[bound]`)**.

1. **Flat 4D diamond**: By §1(4), $|\mathbb{E}[S_1^\pm(x)]| = \frac{4}{\sqrt{6}}\epsilon^{1/2}(1 - e^{-\lambda_\pm(x)}) \le \frac{4}{\sqrt{6}}\epsilon^{1/2}$ identically for all $x \in \mathcal{M}$. For $\mathbb{E}[S_2(x)]$, setting $w = v - u$ and using $\int_0^\infty s|P_1(s)|e^{-s}\,\mathrm{d}s \le 10(1!) + 25(2!) + 12(3!) + \frac{4}{3}(4!) = 164$ together with the diamond-kernel bound certifies uniformly on $\mathcal{M}$:
   

   $$
   |\mathbb{E}[D_x \tilde{S}_\epsilon^{(4)}]| \le M_{\mathrm{mean,flat}}\,\epsilon^{1/2}, \qquad M_{\mathrm{mean,flat}} := \frac{4}{\sqrt{6}}\cdot 1971 \le 3218.63.
   $$

2. **Curved Planck 2018** $\Lambda$**CDM past lightcone**: Expanding $a(\eta_v)^4 = a(\eta_x)^4 + (a(\eta_v)^4 - a(\eta_x)^4)$ with exact Lipschitz constant $L_{a^4} = \sup_{a\in[0,1]} 4 a^3\sqrt{\Omega_{r,0} + \Omega_{m,0} a + \Omega_{\Lambda,0} a^4} = 4$ certifies $|\mathbb{E}[D_x \tilde{S}_\epsilon^{(4)}]| \le M_{\mathrm{mean,cone}}\,\epsilon^{1/2}\Lambda^{1/4}$ with $M_{\mathrm{mean,cone}} := 4 M_{\mathrm{mean,flat}} G_{\mathrm{cap}} \le 6.391\times 10^7$. $\square$

**Lemma P4-7 (Dedicated Curved Planck 2018** $\Lambda$**CDM CLT Numerators — Gap G1 Closure, `[bound]`)**. On the Planck 2018 $\Lambda$CDM past lightcone $\mathcal{M} = J^-(p_0) \cap \{\eta \ge 0\}$ ($H_0\eta_0 \in [3.167, 3.194]$, $V_{\mathrm{tot}} H_0^4 \in [0.1094, 0.1382]$, $a(0) = 0$):

1. **Certified** $\theta = 0.65$ **Chord Inequality**: In 45-digit `mpmath.iv`, $c_{0.65} := \inf_{\eta\in(0,\eta_0]} a(0.65\eta)/a(\eta) \ge 0.35279379 > 0.35$. For every $x \prec v$ in $\mathcal{M}$, the chord point $u' = 0.35 x + 0.65 v \in I(x, v)$ satisfies $\eta_{u'} \ge 0.65\eta_v$, hence $I(u', v) \subseteq I(x, v) \cap \{\eta \ge 0.65\eta_v\}$ and
   

   $$
   \mathrm{vol}_g\big(I(x, v)\big) \ge \mathrm{vol}_g\big(I(u', v)\big) \ge \beta_{\mathrm{cone}}\,a(\eta_v)^4\,\mathrm{vol}_\eta\big(I(x, v)\big), \qquad \beta_{\mathrm{cone}} := 0.35^4 c_{0.65}^4.
   $$

2. **Base-**$1.25$ **Geometric Shells & 2-Regime Local/Distant Split**: Partitioning $a \in (0, 1]$ into shells $a \in (r^{-j-1}, r^{-j}]$ ($r = 1.25$) and rescaling $\tilde{v} = a_j v$ inside each shell yields convergent geometric sums $r^4\sum_{j\ge 0} r^{-2j} = 1.25^4\cdot\frac{25}{9}$ (cap) and $r^4\sum_{j\ge 0} r^{-j} = 1.25^4\cdot 5$ (lab). Furthermore, for local/adjacent shells $a(\eta_v) \le 2 a(\eta_x)$ (which govern the singular $\Delta t \to 0$ lab-separation divergence), $I(x, v) \subseteq \{\eta \ge \eta_x\}$ directly obeys $\mathrm{vol}_g(I(x, v)) \ge \frac{1}{16} a(\eta_v)^4 \mathrm{vol}_\eta(I(x, v))$ ($\beta_{\mathrm{local}} = 1/16$), whereas distant shells $a(\eta_v) > 2 a(\eta_x)$ have $\eta_v - \eta_x \ge 0.25\eta_v$ (strictly non-singular). This certifies dedicated curved-cone multipliers
   

   $$
   G_{\mathrm{cap}} := \sqrt{\frac{2\pi/3}{V_{\mathrm{tot}}}}\left(\frac{\eta_0}{2}\right)^2\frac{1.25^4\cdot(25/9)}{\sqrt{\beta_{\mathrm{cone}}}} \le 4964.24, \qquad G_{\mathrm{lab}} := \frac{1.25^4\cdot 5\cdot(\eta_0/2)}{1/16} \le 311.931. \qquad \square
   $$

### 3.3 Theorem P4-2 & Theorem P4-3: All-$\epsilon$ Quantitative 4D BDG CLT Across Region I & Region III `[bound]`

**Theorem P4-3 (All-**$\epsilon$ **Quantitative 4D BDG CLT, `[bound]`)**. Combining Lemmas P4-2 through P4-7 with Last–Peccati–Schulte (2016, Theorem 1.1), the Poisson $L^4$ Poincaré inequality ($\mathbb{E}[(G-\mathbb{E}G)^4] \le 64(\int\mathbb{E}[(D_z G)^2]\mathrm{d}\mu)^2 + 64\int\mathbb{E}[(D_z G)^4]\mathrm{d}\mu$), and the unconditional variance lower bounds $\sigma^2 \ge c\,\epsilon^{5/2}\bar{N}^{3/2} = c\,\epsilon\,\Lambda^{3/2}$ (Theorems 3.2 & P4-1a), every $\epsilon \in (0, 1]$ and $\Lambda = \epsilon\bar{N} \ge \max(\Lambda_0, 10^6)$ satisfies:

$$
d_W\!\left(\widehat{S}_\epsilon^{(4)},\; \mathcal{N}(0, 1)\right) \le \underbrace{\overline{C}_{1,\mathrm{var}}(\epsilon)\,\epsilon^0\,\Lambda^{-1/4}(\ln\Lambda)^{7/2}}_{\gamma_{1,\mathrm{var}}} + \underbrace{\overline{C}_{1,\mathrm{mean}}(\epsilon)\,\epsilon^{-1/2}\,\Lambda^{-p_1}(\ln\Lambda)^2}_{\gamma_{1,\mathrm{mean}}} + \underbrace{\overline{C}_2(\epsilon)\,\epsilon^{+1/2}\,\Lambda^{-1/2}(\ln\Lambda)^3}_{\gamma_2} + \underbrace{\overline{C}_{3,\mathrm{var}}(\epsilon)\,\epsilon^{+1/2}\,\Lambda^{-1/2}(\ln\Lambda)^{9/2}}_{\gamma_{3,\mathrm{var}}} + \underbrace{\overline{C}_{3,\mathrm{mean}}(\epsilon)\,\epsilon^{-1}\,\Lambda^{-p_3}}_{\gamma_{3,\mathrm{mean}}},
$$


where $(p_1, p_3) = (\frac{1}{2}, \frac{5}{4})$ on the flat 4D diamond and $(p_1, p_3) = (\frac{1}{4}, \frac{1}{2})$ on the curved Planck 2018 $\Lambda$CDM past lightcone.

**Certified Phase-Diagram Evaluation at** $\bar{N}_0 = 1.0125 \times 10^{240}$ **(`[bound]`)**:

| Phase-Diagram Regime | $\ell_k / \ell_p$ | $\epsilon = (\ell_p/\ell_k)^4$ | Flat 4D Diamond $d_W$ (`[bound]`) | Flat 4D Diamond $d_K$ (`[bound]`) | Curved $\Lambda$CDM Cone $d_W$ | Curved $\Lambda$CDM Cone $d_K$ | 
| ----- | ----- | ----- | ----- | ----- | ----- | ----- | 
| **Region I** (unsmeared) | $1$ | $1.0$ | $\le 2.035\times 10^{-24}$ | $\le 1.802\times 10^{-12}$ | $\le 1.779\times 10^{-9}$ **(`[bound]`)** | $\le 5.328\times 10^{-5}$ **(`[bound]`)** | 
| **Region III** (curved $\ell_k^*$) | $1.401\times 10^{11}$ | $2.596\times 10^{-45}$ | $\le 2.645\times 10^{-13}$ | $\le 6.497\times 10^{-7}$ | asymptotic $\to 0$ (`[bound]`); explicit $< 1$ `[open]` | asymptotic $\to 0$ (`[bound]`); explicit $< 1$ `[open]` | 
| **Region III** (flat $\ell_k^*$) | $4.395\times 10^{11}$ | $2.680\times 10^{-47}$ | $\le 8.006\times 10^{-13}$ | $\le 1.130\times 10^{-6}$ | asymptotic $\to 0$ (`[bound]`); explicit $< 1$ `[open]` | asymptotic $\to 0$ (`[bound]`); explicit $< 1$ `[open]` | 
| **Region III** (upper $\ell_k^*$) | $1.470\times 10^{12}$ | $2.142\times 10^{-49}$ | $\le 2.578\times 10^{-12}$ | $\le 2.028\times 10^{-6}$ | asymptotic $\to 0$ (`[bound]`); explicit $< 1$ `[open]` | asymptotic $\to 0$ (`[bound]`); explicit $< 1$ `[open]` | 

*(Epistemic candor note: On the curved* $\Lambda$*CDM cone, Theorem P4-3 proves unconditional quantitative Gaussianity* $d_W \le 1.779\times 10^{-9}$ *in Region I and asymptotic convergence* $\to 0$ *for every fixed* $\epsilon \in (0, 1]$*; closing the non-asymptotic numerical constant* $< 1$ *on the curved cone specifically at \$\\epsilon\_* \\sim 10^{-49}\$ remains `[open]` because the conservative $225\cdot A_{12,\mathrm{lab}}^4$ prefactor and uncancelled curved-cone $M_{\mathrm{mean,cone}}$ give $\gamma_{1,\mathrm{var}} \approx 231\text{--}2253$ at $\Lambda_* \sim 10^{191}$.)\*

**Multi-**$\epsilon$ **Adversarial Monte Carlo Verification (`[diagnostic]`)**: Across $\epsilon \in \{0.1, 0.5, 1.0\}$ at $\bar{N} = 400$, `scripts/parallel_p4_curved_and_clt_cert.py` confirms that the universal all-$\epsilon$ upper bound strictly dominates both near-coincident ($x=(-10^{-4},\mathbf{0}), z=(+10^{-4},\mathbf{0})$) and boosted near-null ($\Delta t = 0.5, \tau = 0.01414$) second-difference 2nd and 4th moments with zero violations.

### 3.4 Corollary P4-2a: Fully Explicit Upgrade of Step 3 Theorem 3.3 (Dynamical Weighting / Loophole 2 No-Go) `[bound]`

**Corollary P4-2a (`[bound]`)**. For any dynamically reweighted measure $P_w \ll P_0$ with $\|\mathrm{d}P_w/\mathrm{d}P_0\|_\infty \le M_{\mathrm{RN}}$, target action $s_* \in \mathbb{R}$, and cosmological-constant window $\Delta_* = S_{\Lambda_{\mathrm{obs}}}$ at $\bar{N}_0 = 1.0125\times 10^{240}$:

$$
P_w\big(|\tilde{S}_\epsilon^{(4)} - s_*| \le S_{\Lambda_{\mathrm{obs}}}\big) \le M_{\mathrm{RN}}\left(\frac{2 S_{\Lambda_{\mathrm{obs}}}}{\sqrt{2\pi}\,\sigma_S} + 2\,d_K\big(\widehat{S}_\epsilon^{(4)}, \mathcal{N}(0, 1)\big)\right), \qquad \left|\mathbb{E}_{P_0}[e^{i\omega\widehat{S}_\epsilon^{(4)}}] - e^{-\omega^2/2}\right| \le |\omega|\,d_W\big(\widehat{S}_\epsilon^{(4)}, \mathcal{N}(0, 1)\big).
$$

* **Region I (**$\epsilon = 1$**, curved Planck 2018** $\Lambda$**CDM cone)**: $P_w(|\tilde{S}_1^{(4)} - s_*| \le S_{\Lambda_{\mathrm{obs}}}) \le 1.066\times 10^{-4}\,M_{\mathrm{RN}}$ and $|\mathbb{E}[e^{i\omega\widehat{S}_1^{(4)}}] - e^{-\omega^2/2}| \le 1.779\times 10^{-9}\,|\omega|$ (flat diamond: $\le 3.604\times 10^{-12}\,M_{\mathrm{RN}}$ and $\le 2.035\times 10^{-24}\,|\omega|$).

* **Region III (\$\\ell_k = \\ell_k^* = 1.47\\times 10^{12},\\ell_p\$, flat 4D diamond)*\*: $P_w(|\tilde{S}_{\epsilon_*}^{(4)} - s_*| \le S_{\Lambda_{\mathrm{obs}}}) \le 4.056\times 10^{-6}\,M_{\mathrm{RN}}$ and $|\mathbb{E}[e^{i\omega\widehat{S}_{\epsilon_*}^{(4)}}] - e^{-\omega^2/2}| \le 2.578\times 10^{-12}\,|\omega|$. $\square$

## 4. Manuscript Drop-In Replacement Table (Ready for Step 2 & Step 3 Integration) `[exact]` / `[bound]`

| Manuscript Claim / Theorem | Prior Status | New Status | Drop-In Theorem & Reference | Certified 45-Digit Constant / Numerical Bound (`mpmath.iv`) | 
| ----- | ----- | ----- | ----- | ----- | 
| **Step 3 Theorem 3.1** (Curved Planck 2018 $\Lambda$CDM past-lightcone variance & Dual-Crisis No-Go) | `[conditional]` | **`[bound]`** | **Theorem P4-1a** (12-slab disjoint union, §2.2) | $c_{\mathrm{cone}}^{\Lambda\mathrm{CDM}} \ge 4.23049598\times 10^{-10}$ ($\Lambda \ge 3.865\times 10^{12}$); $\delta\Lambda_{\mathrm{local}}/\Lambda_{\mathrm{obs}} \ge 5.403\times 10^{55}$, $\ell_k^*/\ell_p \ge 1.401\times 10^{11}$ (Step 3 conv.) | 
| **Step 3 Theorem 3.1 (**$dS_4$**)** (de Sitter past lightcone, $z_{\mathrm{in}} = 10$) | `[conditional]` | **`[bound]`** | **Theorem P4-1a** (§2.2) | $c_{\mathrm{cone}}^{dS_4} \ge 2.51081623\times 10^{-12}$ | 
| **Step 3 Theorem 3.5** (General 4D globally hyperbolic spacetimes) | `[conditional]` | **`[bound]`** | **Theorem P4-1b** ($\Vert{}g-\eta\Vert{}_{\mathrm{op}} \le 0.005$, §2.3) | $c_{\mathrm{GH}} \ge 4.85856516\times 10^{-8}$ (strict inclusion $t_y-t_x\le\tau_0/8$ + exact shift $e^{+0.4082}$) | 
| **Step 2 Asymptotic Gaussianity / CLT** (Region I, $\epsilon = 1$) | `[diagnostic]` | **`[bound]`** | **Theorems P4-2 & P4-3** (§3.3) | Flat diamond: $d_W \le 2.035\times 10^{-24}$, $d_K \le 1.802\times 10^{-12}$; Curved $\Lambda$CDM: $d_W \le 1.779\times 10^{-9}$, $d_K \le 5.328\times 10^{-5}$ ($\alpha_{\mathrm{CLT}} = 1/4$) | 
| **Step 2 & Step 3 Region III Gaussianity** ($\ell_k = \ell_k^* \le 1.47\times 10^{12}\,\ell_p$) | `[diagnostic]` | **`[bound]`** | **Theorem P4-3** (all-$\epsilon \in (0, 1]$, §3.3) | Flat diamond: $d_W \le 2.578\times 10^{-12}$, $d_K \le 2.028\times 10^{-6}$ at $\epsilon_* = 2.142\times 10^{-49}$; Curved cone: asymptotic $\to 0$ (`[bound]`), explicit $< 1$ `[open]` | 
| **Step 3 Theorem 3.3** (Dynamical Weighting / Loophole 2 No-Go) | `[diagnostic]` | **`[bound]`** | **Corollary P4-2a** (§3.4) | Curved $\Lambda$CDM (Reg. I): $P_w \le 1.066\times 10^{-4} M_{\mathrm{RN}}$, phase err $\le 1.779\times 10^{-9}\vert{}\omega\vert{}$; Flat (Reg. III): $P_w \le 4.056\times 10^{-6} M_{\mathrm{RN}}$, phase err $\le 2.578\times 10^{-12}\vert{}\omega\vert{}$ | 
