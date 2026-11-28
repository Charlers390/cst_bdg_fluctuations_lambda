# Round 21 Pure-Mathematics Proofs: Exact Zero-Remainder Interior Density on the Full Causal Diamond (Theorem I5), Exponential Interior Error (Corollary I5a), Sharpened $w$-Substitution Boundary Layer (Theorem L8b-R21), and $6.8\times 10^9\times$ Tail Compression to $L_1^{\mathrm{R21}} = 1.000\times 10^8$ (Theorem 4.12-R21)

> **Epistemic Discipline**: Every theorem, corollary, lemma, and numerical certificate carries an explicit tag: `[exact]`, `[bound]`, `[conditional]`, `[diagnostic]`, or `[open]`. All computer-assisted bounds are certified using strictly outward-rounded 45-digit `mpmath.iv` arithmetic with pure interval primitives (Taylor + Mills' ratio brackets for $\mathrm{erfc}$, interval-verified sign-change roots, zero hardcoded fudge tolerances) in `scripts/task1_round21_cert.py` and `scripts/task1_round19_20_cert.py`.

## 1. Executive Summary of Round 21 Results

| Item | Tag | Summary & Verification | 
| ----- | ----- | ----- | 
| **Priority 0 Hygiene** | `[bound]` | Hardened `scripts/task1_round19_20_cert.py` with all three explicit `mpmath.iv` exponential tails ($8 e^{-K_{\mathrm{pt}}^2} + 2 e^{-\alpha^4} + 2 e^{-(\alpha/6)^4} \le 7.801\times 10^{-3067}$), re-certifying $L^3\kappa_1(L) \le -0.0431780746985426 < 0$ for all $L \ge 6.800\times 10^{17}$. | 
| **Theorem I5** | `[exact]` | **Exact Zero-Remainder Interior Density on All of** $\mathcal{T}$: Proves via the 4D Huygens distributional identity $\Box^2\mathbf{1}_{I(0, w)} = 8\pi\delta_0 + 8\pi\delta_w + \mathcal{D}_S$ and exact waist-operator annihilation $(4 + 2T_+^2\partial_{U_2}\partial_{V_2})\frac{1}{U_2 - V_2}\vert{}_{(T_+, 0)} = 0$ that $\Box_{\mathrm{rad}}^4(s^2 E(\sqrt{s}; c)) \equiv 0$ on $(0, s_{\mathrm{crit}})$, where $s_{\mathrm{crit}} := v\min(u, 1-u)$. Consequently, $E(\tau; c) = c_{-2}(u,v)\tau^{-2} + 48\ln\tau + c_0(u,v) + c_2(u,v)\tau^2$ has **identically zero** $\tau^4, \tau^6, \dots$ remainder on $(0, \sqrt{s_{\mathrm{crit}}})$ for **every** $c = (u, v) \in \mathcal{T}$, eliminating all power-law interior error in $\varphi_L(c) - 1$ to all orders in $1/L$. | 
| **Corollary I5a** | `[bound]` | **Explicit Exponential Interior Error**: Proves $0 \le E(\tau; c) \le C_E^{\mathrm{lo}}(v)\tau^{-2}$ on $(0, \sqrt{uv}]$ with $C_E^{\mathrm{lo}}(v) = \min(12, 24(5+2\sqrt{3})v)$ and $\le C_E^{\mathrm{hi}}(v)\tau^{-2}$ on $(0, 1]$ with $C_E^{\mathrm{hi}}(v) = \min(12, 432v)$, Lagrange bound $\vert{}p(r s_c)\vert{} \le 4 B r^2$, and $\vert{}\varphi_L(c) - 1\vert{} \le \varepsilon_{\mathrm{I5}}(L, t_c, C_E^{\mathrm{lo}}(v), C_E^{\mathrm{hi}}(v))$ for all $t_c := L v^2\min(u, 1-u)^2 \ge 7$. Verified symbolically and via 400k-sample 4D MC at 4 off-center points. | 
| **Theorem L8b-R21** | `[bound]` | **Sharpened** $w$**-Substitution Boundary-Layer Bound**: Retains the exact $(1 - u)$ factor, replaces factor-of-2 splits on $\mathcal{G}_\theta$ by exact partial fractions, and applies the $w$-substitution $q_+ = \frac{\varepsilon p_+}{1-s}(1+w)^2$ on $\mathcal{G}_\theta^c$ with exact piecewise `mpmath.iv` tail norms $J_1(z_0)$ and $K_2(z_0)$, eliminating the $\mathcal{E}_{10}$ strip and $\ln\gamma$ entirely. Stress-tested on 50,000 samples ($\max\text{ ratio} \le 0.999997$) and verified against direct 2D integrals. | 
| **Theorem 4.12-R21** | `[bound]` | **Compressed Semi-Infinite Negative Tail (**$L \ge 1.000\times 10^8$**)**: Certified in pure 45-digit `mpmath.iv` using a strictly $L$-monotone fixed-$r$ parameterization $v = r\sqrt{\eta(L)}$ and per-box intersection of Theorems L8b-R21 and I5: $L^3\kappa_1(L) \le -0.221141226860956 < 0$ for all $L \in [1.000\times 10^8, \infty)$, compressing $L_1$ by $6.800\times 10^9\times$ over Round 20 ($6.800\times 10^{17}$), $7.500\times 10^{11}\times$ over Round 18 ($7.500\times 10^{19}$), and $2.570\times 10^{31}\times$ over Round 12 ($2.570\times 10^{39}$). | 

## 2. Priority 0 Hygiene Cleanup (`[bound]`)

In `scripts/task1_round19_20_cert.py` (moved to `scripts/`), the explicit exponential tail bound in `certify_semi_infinite_tail_R20` now sums all three tail contributions in pure 45-digit `mpmath.iv`: 

$$
\varepsilon_{\mathrm{tail}}^{\mathrm{R20}} = 8 e^{-K_{\mathrm{pt}}^2} + 2 e^{-\alpha^4} + 2 e^{-(\alpha/6)^4} \le 7.80051 \times 10^{-3067} \qquad (\alpha = 55,\; K_{\mathrm{pt}} = 43071.83),
$$

 leaving the certified upper bound $L^3\kappa_1(L) \le -0.0431780746985426 < 0$ for all $L \ge 6.800\times 10^{17}$ unchanged to 3,000+ digits.

## 3. Proof of Theorem I5: Exact Zero-Remainder Interior Density on All of $\mathcal{T}$ (`[exact]`)

Let $c = (u, v) \in \mathcal{T} = \{0 < v \le u \le 1 - v\}$, $w_- = c - q_- = (u, v, \mathbf{0})$ with proper time $T_- = \sqrt{uv}$, $w_+ = q_+ - c = (1 - u, 1 - v, \mathbf{0})$ with proper time $T_+ = \sqrt{(1-u)(1-v)}$, and relative rapidity $\chi = \frac{1}{2}\ln\frac{u(1-v)}{v(1-u)} \ge 0$ (so $T_- T_+ e^{-\chi} = v(1-u)$). Define the convolution 

$$
\mu(z) := \big(\mathbf{1}_{I(0, w_-)} * \mathbf{1}_{I(0, w_+)}\big)(z) = V_{\mathrm{int}}(z; c), \qquad \mathrm{supp}(\mu) \subseteq \overline{I(0, \hat{e}_t)},
$$

 and its hyperboloid average $M(s) := \frac{24}{\pi}\int_{\mathbb{H}^3} \mu(\sqrt{s}\,\hat{u})\,\mathrm{d}\mu_{\mathbb{H}^3}(\hat{u}) = s^2 E(\sqrt{s}; c)$ for $s = \tau^2 \in (0, 1)$.

### Step 1: Self-Adjoint Radial Wave Reduction

For any smooth radial test function $f \in C_c^\infty(0, 1)$, $\mathrm{d}^4 z = \frac{1}{2} s\,\mathrm{d}s\,\mathrm{d}\mu_{\mathbb{H}^3}$ gives $\int_0^1 \frac{s}{2} M(s) f(s)\,\mathrm{d}s = \frac{24}{\pi}\int_{I^+(0)} \mu(z) f(z^2)\,\mathrm{d}^4 z$. On radial functions $f(z^2)$, the 4D d'Alembertian $\Box_z = \partial_t^2 - \Delta_{\mathbf{x}}$ acts as $\Box_{\mathrm{rad}} f(s) = 4s f''(s) + 8 f'(s) = \frac{4}{s}\frac{\mathrm{d}}{\mathrm{d}s}(s^2 f'(s))$, which is formally self-adjoint with respect to $\frac{s}{2}\mathrm{d}s$: 

$$
\int_0^1 \frac{s}{2}\big(\Box_{\mathrm{rad}}^4 M(s)\big) f(s)\,\mathrm{d}s = \frac{24}{\pi}\big\langle \Box_z^4 \mu,\; f(z^2)\big\rangle \qquad \forall\, f \in C_c^\infty(0, 1).
$$

### Step 2: Exact Distributional Identity for $\Box^2\mathbf{1}_{I(0, w)}$

Work in the rest frame of any future-directed timelike vector $w = (T, \mathbf{0})$ ($T > 0$). Because $\mathbf{1}_{I(0, w)}$ is $SO(3)$-invariant, for every $\phi \in C^\infty(\mathbb{R}^{1,3})$ with $S^2$-average $\bar{\phi}(t, r) := \frac{1}{4\pi}\int_{S^2}\phi(t, r, \Omega)\,\mathrm{d}\Omega$, we have $\overline{\Box^k \phi} = \Box_{\mathrm{rad}}^k \bar{\phi}$. In spherical null coordinates $U = t + r$, $V = t - r$, the diamond is $\{0 < V < U < T\}$ and $r\Box_{\mathrm{rad}}\bar{\phi} = 4\partial_U\partial_V(r\bar{\phi})$. Setting $\psi(U, V) := r\bar{\phi} = \frac{U - V}{2}\bar{\phi}$ (so $\psi(U, U) = 0$) and integrating by parts twice yields 

$$
\big\langle \Box\mathbf{1}_{I(0, w)},\; \phi\big\rangle = 4\pi\left[\int_0^T \psi(U, 0)\,\mathrm{d}U + \int_0^T \psi(T, V)\,\mathrm{d}V - T\,\psi(T, 0)\right].
$$

 Replacing $\phi$ by $\Box\phi$ replaces $\psi$ by $4\psi_{UV}$, and integrating the two 1D integrals immediately gives 

$$
\big\langle \Box^2\mathbf{1}_{I(0, w)},\; \phi\big\rangle = 16\pi\Big[-\psi_V(0, 0) + \psi_U(T, T) + \psi_V(T, 0) - \psi_U(T, 0) - T\,\psi_{UV}(T, 0)\Big].
$$

 Since $\psi_V(0, 0) = -\frac{1}{2}\phi(0)$, $\psi_U(T, T) = \frac{1}{2}\phi(w)$, and the first derivatives $\bar{\phi}_U(T, 0), \bar{\phi}_V(T, 0)$ cancel identically in $\psi_V - \psi_U - T\psi_{UV} = -\bar{\phi} - \frac{T^2}{2}\bar{\phi}_{UV}$ at $(U, V) = (T, 0)$, we obtain the exact distributional identity (verified symbolically in `scripts/task1_round21_cert.py` Part 1): 

$$
\Box^2\mathbf{1}_{I(0, w)} = 8\pi\,\delta_0 + 8\pi\,\delta_w + \mathcal{D}_S, \qquad \big\langle \mathcal{D}_S,\; \phi\big\rangle := -4\int_{S^2}\Big(4\phi + 2 T^2\partial_U\partial_V\phi\Big)\Big\vert{}_{(U, V) = (T, 0)}\mathrm{d}\Omega,
$$

 where $S = C^+(0) \cap C^-(w)$ is the 2-sphere waist of $I(0, w)$.

### Step 3: Exact Vanishing of $\Box_z^4\mu$ on $s \in (0, s_{\mathrm{crit}})$

Expand $\Box_z^4\mu = (\Box^2\mathbf{1}_{I(0, w_-)}) * (\Box^2\mathbf{1}_{I(0, w_+)})$ into nine terms and test against $f(z^2)$ with $f \in C_c^\infty(0, s_{\mathrm{crit}})$, where $s_{\mathrm{crit}} := v\min(u, 1 - u) = \min(uv, v(1-u))$:

1. **Eight vertex-involved terms vanish identically**:

   * $\delta_0 * \delta_0$, $\delta_0 * \mathcal{D}_{S_+}$, and $\mathcal{D}_{S_-} * \delta_0$ are supported on $\{z^2 = 0\}$ (outside $\mathrm{supp}(f)$).

   * $\delta_{w_-} * \delta_0$ ($z^2 = uv \ge s_{\mathrm{crit}}$), $\delta_0 * \delta_{w_+}$ ($z^2 = (1-u)(1-v) \ge s_{\mathrm{crit}}$), and $\delta_{w_-} * \delta_{w_+}$ ($z^2 = 1 > s_{\mathrm{crit}}$) lie outside $(0, s_{\mathrm{crit}})$.

   * For $\delta_{w_-} * \mathcal{D}_{S_+}$, every $y \in S_+$ is future-directed null so $(w_- + y)^2 = T_-^2 + 2 w_-\cdot y > uv \ge s_{\mathrm{crit}}$ on a neighborhood of the compact sphere $S_+$; identically $(x + w_+)^2 > (1-u)(1-v) \ge s_{\mathrm{crit}}$ near $S_-$.

2. **Exact waist-operator annihilation of** $\mathcal{D}_{S_-} * \mathcal{D}_{S_+}$: Work in $w_-$'s rest frame (with $w_+$ boosted by $-\chi$ along the $z$-axis) and define 

   $$
   J(U_1, V_1, U_2, V_2; s) := \iint_{S^2 \times S^2} \delta\Big(\big(x(U_1, V_1, \Omega_1) + y(U_2, V_2, \Omega_2)\big)^2 - s\Big)\,\mathrm{d}\Omega_1\,\mathrm{d}\Omega_2.
   $$

    Integrating over the relative azimuthal angle $\phi \in [0, 2\pi]$ yields 

   $$
   J = 4\pi \int_{-1}^1 \mathrm{d}\mu_1 \int_{-1}^1 \frac{\mathbf{1}_{Q(\mu_1, \mu_2) > 0}}{\sqrt{Q(\mu_1, \mu_2)}}\,\mathrm{d}\mu_2, \qquad Q(\mu_1, \mu_2) := B^2 - (A - s)^2,
   $$

    where $A = U_1 V_1 + U_2 V_2 + 2(t_1 t_2\cosh\chi + r_1 t_2\sinh\chi\,\mu_1 - t_1 r_2\sinh\chi\,\mu_2 - r_1 r_2\cosh\chi\,\mu_1\mu_2)$ and $B^2 = 4 r_1^2 r_2^2(1-\mu_1^2)(1-\mu_2^2)$. As a quadratic in $\mu_2$ (verified symbolically in `scripts/task1_round21_cert.py` Part 1):

   * Its leading coefficient $a_2(U_1, V_1, U_2, V_2, \mu_1) = -(U_2 - V_2)^2 P(U_1, V_1, \mu_1) < 0$ is **independent of** $s$ and factors out $(U_2 - V_2)^2$ cleanly.

   * At $(U_1, V_1, U_2, V_2) = (T_-, 0, T_+, 0)$, its discriminant is 

     $$
     \Delta_{\mu_2} = T_-^2 T_+^2\,s\,(1 - \mu_1^2)\Big(T_- T_+(\cosh\chi + \mu_1\sinh\chi) - s\Big) > 0 \qquad \forall\,\mu_1 \in (-1, 1)
     $$

      whenever $0 < s < T_- T_+ e^{-\chi} = v(1 - u)$. Since $Q(\mu_1, \pm 1) = -(A(\mu_1, \pm 1) - s)^2 \le 0$, both roots of $Q(\mu_1, \cdot) = 0$ lie strictly in $(-1, 1)$ on an open neighborhood of $(T_-, 0, T_+, 0)$, giving 

     $$
     J(U_1, V_1, U_2, V_2; s) = \frac{4\pi^2}{U_2 - V_2}\int_{-1}^1 \frac{\mathrm{d}\mu_1}{\sqrt{P(U_1, V_1, \mu_1)}}.
     $$

   * Applying the waist operator $\mathcal{D}_{S_+}$ annihilates $\frac{1}{U_2 - V_2}$ identically at $(U_2, V_2) = (T_+, 0)$: 

     $$
     \left(4 + 2 T_+^2\partial_{U_2}\partial_{V_2}\right)\!\left(\frac{1}{U_2 - V_2}\right)\Big\vert{}_{(T_+, 0)} = \frac{4}{T_+} + 2 T_+^2\left(-\frac{2}{T_+^3}\right) = 0.
     $$

### Step 4: Exact Laurent Polynomial on $(0, \sqrt{s_{\mathrm{crit}}})$

Thus $\Box_{\mathrm{rad}}^4 M(s) = 0$ in $\mathcal{D}'(0, s_{\mathrm{crit}})$. By ODE regularity on $(0, s_{\mathrm{crit}})$, $M(s)$ lies in the 8-dimensional kernel $\mathrm{span}\{s^{-1}, 1, s, s^2, s^3, \ln s, s\ln s, s^2\ln s\}$. Since $0 \le M(s) \le 12 s$ as $s \to 0^+$, the four singular terms vanish, and the $\varphi_L(c) \to 1$ normalization fixes the $s^2\ln s$ coefficient to $24$: 

$$
E(\tau; c) = \frac{c_{-2}(u, v)}{\tau^2} + 48\ln\tau + c_0(u, v) + c_2(u, v)\tau^2 \qquad \forall\,\tau \in \big(0,\; \sqrt{v\min(u, 1 - u)}\big). \qquad \square
$$

## 4. Proof of Corollary I5a: Explicit Exponential Interior Error (`[bound]`)

### Step 1: Elementary $v$-Dependent Bounds on $E(\tau; c)$

In lab-frame lightcone coordinates $(z_+, z_-)$ with $x := z_+/u$, $y := z_-/v$, we have $\frac{24}{\pi}\mathrm{d}\mu_{\mathbb{H}^3} = \frac{24}{\tau^2}\mathrm{d}z_+\,\mathrm{d}z_-$ and $V_{\mathrm{int}}(z; c)/\tau^4 \le V_{\text{3-cone}}(a_1, b_1) \le \min(1, 3 a_1^2)$, where $a_1 b_1 = \frac{uv}{\tau^2}$ and $x + y = \frac{\tau^2}{uv}(a_1 + b_1) = \frac{\tau^2}{uv}a_1 + \frac{1}{a_1}$:

* For **all** $\tau \in (0, 1]$: since $a_1 = \frac{\sqrt{uv}}{\tau}e^{-\eta_1} \le \frac{\sqrt{uv}}{\tau}$, $\frac{\tau^2}{uv} a_1^2 \le 1 \implies a_1 \le \frac{2}{x + y}$ (New Ineq. A1), so $V_{\text{3-cone}} \le \min(1, \frac{12}{(x+y)^2})$. Integrating over $x \in [0, 2/u], y \ge 0$ yields $E(\tau; c) \le \frac{24 u v}{\tau^2}(18 + 12\ln\max(1, \frac{1}{\sqrt{3} u})) \le \frac{432 v}{\tau^2}$. Combining with $E(\tau; c) \le \frac{24}{\pi}\mathrm{vol}_{\mathbb{H}^3}(B_{R_0}) \le \frac{12}{\tau^2}$ gives 

  $$
  0 \le E(\tau; c) \le \frac{C_E^{\mathrm{hi}}(v)}{\tau^2}, \qquad C_E^{\mathrm{hi}}(v) := \min(12,\; 432 v) \qquad \forall\,\tau \in (0, 1].
  $$

* For $\tau \in (0, \sqrt{uv}]$: outside $B_{R_-}$ we have $a_1 \le 1$, so $\frac{\tau^2}{uv}a_1 \le 1 \implies a_1 \le \frac{1}{x + y - 1}$ for $x + y > 2$ (New Ineq. A2). Integrating $\min(1, \frac{3}{(x+y-1)^2})$ over $x \in [0, 2/u], y \ge 0$ and maximizing over $u \in (0, 1]$ at $u = 1$ gives 

  $$
  0 \le E(\tau; c) \le \frac{C_E^{\mathrm{lo}}(v)}{\tau^2}, \qquad C_E^{\mathrm{lo}}(v) := \min\!\Big(12,\; 24(5 + 2\sqrt{3})\,v\Big) \qquad \forall\,\tau \in (0, \sqrt{uv}].
  $$

### Step 2: Signed Lagrange Interpolation & Exponential Tail

On $[0, s_c]$ ($s_c := s_{\mathrm{crit}} = v\min(u, 1-u) \le uv$), write $p(s) := \frac{M(s)}{s} - 24 s\ln s = c_{-2} + c_0 s + c_2 s^2$. Since $0 \le M(s) \le C_E^{\mathrm{lo}}(v)\,s$, we have $0 \le p(s) \le B(s_c) := C_E^{\mathrm{lo}}(v) + 24\min(s_c\ln(1/s_c), e^{-1})$ for all $s \in [0, s_c]$. By Lagrange interpolation at $0, \frac{1}{2}s_c, s_c$ with $r := s/s_c \ge 1$ and $y_0, y_1, y_2 \in [0, B]$: 

$$
p(r s_c) = y_0(r-1)(2r-1) - y_1\cdot 4r(r-1) + y_2\cdot r(2r-1) \implies \vert{}p(r s_c)\vert{} \le B\max\big((2r-1)^2,\; 4r(r-1)\big) \le 4 B r^2
$$

 (New Ineq. B). Substituting $t = L\tau^4$ ($L^2\tau^7\mathrm{d}\tau = \frac{L}{4} M(\sqrt{t/L})\,\mathrm{d}t$, $t_c := L s_c^2 \ge 7$) and using $\vert{}H_0'(t)\vert{} = (\frac{4}{3}t^3 - 12t^2 + 25t - 10)e^{-t} > 0$ on $[7, \infty)$, $t^{1/2} \le t/\sqrt{t_c}$, $t^{3/2} \le t^2/\sqrt{t_c}$, and $\vert{}\ln(t/L)\vert{} \le \ln L + t/t_c$ (New Ineq. E) yields 

$$
\vert{}\varphi_L(c) - 1\vert{} \le \varepsilon_{\mathrm{I5}}\big(L, t_c, C_E^{\mathrm{lo}}(v), C_E^{\mathrm{hi}}(v)\big) := \sqrt{L}\frac{C_E^{\mathrm{hi}}(v)}{4\sqrt{t_c}} I_1(t_c) + \sqrt{L}\frac{B(s_c)}{t_c^{3/2}} I_2(t_c) + 3\left(\ln(L)\,I_1(t_c) + \frac{1}{t_c} I_2(t_c)\right),
$$

 where $I_k(x) := \int_x^\infty t^k \vert{}H_0'(t)\vert{}\,\mathrm{d}t$ is evaluated in exact elementary closed form. $\square$

## 5. Proof of Theorem L8b-R21: Sharpened $w$-Substitution Boundary-Layer Bound (`[bound]`)

Starting from the exact 2D upper bounds in Round 20 Section 4 on $(0, u) \times (0, 1-u)$ with $\varepsilon = \frac{v}{1-v}$, $\Lambda_+ = \sqrt{L}(1-v)$, $\Lambda_- = \sqrt{L}\,v$, $s = \frac{p_+}{1-u}$, $c = \varepsilon/\theta^2$, and $w_0 = \frac{1}{\theta} - 1$:

1. **Exact partial fractions on** $\mathcal{G}_\theta$ **(**$q_+ \le \frac{c p_+}{1-s}$**), retaining** $(1-u)$:

   * For $|\mathcal{E}_{10}|$, integrating $\min\!\big(\frac{144 J_1(0) c}{s(1-s+c)},\; \frac{144\Lambda_-(1-u)J_0(0)c}{1-s+c}\big)$ over $s \in [0, 1]$ with split $s_{0,E} := \min(1, \frac{J_1(0)}{\Lambda_-(1-u)J_0(0)})$ yields 

     $$
     \mathcal{E}_{10}^{\mathcal{G}} = 144\Lambda_-(1-u)J_0(0)c\ln\!\left(\frac{1+c}{1-s_{0,E}+c}\right) + \frac{144 J_1(0)c}{1+c}\ln\!\left(\frac{1}{s_{0,E}}\frac{1-s_{0,E}+c}{c}\right).
     $$

   * For $|I_{01} - I_{11}|$, using $\frac{1-s}{(1-s+c)^2} \le \frac{1}{1-s+c}$ and $s_{0,I} := \min(1, \frac{2 J_1(0)}{\Lambda_-(1-u)K_1(0)})$ yields 

     $$
     I_{01}^{\mathcal{G}} = 72\Lambda_-(1-u)K_1(0)c^2\ln\!\left(\frac{1+c}{1-s_{0,I}+c}\right) + \frac{144 J_1(0)c^2}{1+c}\ln\!\left(\frac{1}{s_{0,I}}\frac{1-s_{0,I}+c}{c}\right).
     $$

2. $w$**-substitution on** $\mathcal{G}_\theta^c$ **(**$q_+ > \frac{c p_+}{1-s}$**), eliminating** $\mathcal{E}_{10}$ **strip and** $\ln\gamma$: Setting $q_+ = \frac{\varepsilon p_+}{1-s}(1 + w)^2$ ($w \ge w_0$) gives $A \ge \Lambda_- p_+ w^2 = \Lambda_-(1-u)s w^2$ (New Ineq. D) and $\mathrm{d}q_+ = \frac{2\varepsilon p_+}{1-s}(1+w)\,\mathrm{d}w$. For any split $s_m \in (0, 1)$ ($a_s := 1 - s_m$, $z_0 := s_m\Lambda_-(1-u)w_0^2$):

   * On $s \in [0, s_m]$, integrating $s$ first gives $\le K_2(0)/w^2$ (for $I_{01}$) and $\le J_1(0)/w^2$ (for $\mathcal{E}_{10}$), leaving rational $w$-integrals bounded in closed form over sub-intervals $[w_a, w_b]$ via $(1+w)/w \le (1+w_a)/w_a$ and $u = \varepsilon(1+w)^2$.

   * On $s \in [s_m, 1]$, integrating $s$ exactly first and then $z = s_m\Lambda_-(1-u)w^2 \ge z_0$ yields 

     $$
     I_{01}^{\mathcal{G}^c,\mathrm{hi}} = \frac{144 a_s}{s_m} K_2(z_0)\frac{\varepsilon}{(1-\theta)(a_s + c)}, \qquad \mathcal{E}_{10}^{\mathcal{G}^c,\mathrm{hi}} = \frac{144}{s_m} J_1(z_0)\frac{\varepsilon}{1-\theta}\left(\ln\!\left(1 + \frac{a_s}{c}\right) - \frac{a_s}{a_s + c}\right),
     $$

      where $J_1(z_0)$ and $K_2(z_0)$ are evaluated via exact piecewise `mpmath.iv` antiderivatives at the certified sign-change roots.

3. $|\mathcal{E}_{00}|$: Retains $(1-u)$ inside `arg_log_I` and optimizes $(c_0, \delta_s)$. $\square$

## 6. Proof of Theorem 4.12-R21: Certified Tail $L \ge 1.000\times 10^8$ (`[bound]`)

For all $L \ge L_1^{\mathrm{R21}} := 1.000\times 10^8$, set $t_{0,z}(L) := 22.6 + \ln(L/L_1)$, $t_{0,n}(L) := 29.0 + \ln(L/L_1)$, $\eta(L) := \sqrt{t_{0,z}(L)/L}$, $v_c(L) := \sqrt{\eta(L)}$, $\eta_n(L) := \sqrt{t_{0,n}(L)/L}$, $v_{c,n}(L) := \sqrt{\eta_n(L)}$, and fixed constant $r_{\min} := 2 v_c(L_1)$:

1. **Zone 1 (**$L s_c^2 \ge t_{0,n}(L)$**)**: Both $t_{0,n}(L)$ and $\mathrm{vol}(\text{Zone 1})$ strictly increase in $L$, while $\varepsilon_{\mathrm{I5}}(L, t_{0,n}(L), 12, 12) \le 0.005787$ strictly decreases in $L$ (as $\frac{\mathrm{d}}{\mathrm{d}t}\ln(t^{7/2}e^{-t/2}) \le 0$ for all $t \ge 7$), yielding a strictly decreasing negative contribution $\le -2.876660$.

2. **Zone 2 (**$t_{0,z}(L) \le L s_c^2 < t_{0,n}(L)$**)**: Every point has $v < v_{c,n}(L)$, so $|\varphi_L(c) - 1| \le \varepsilon_{\mathrm{I5}}(L, t_{0,z}(L), C_E^{\mathrm{lo}}(v_{c,n}), C_E^{\mathrm{hi}}(v_{c,n})) \le 0.668678 < 1$, ensuring $\varphi_L(c) \in [0, 2w(c)]$ and $\varphi_L(c)(\varphi_L(c) - 2w(c)) \le 0$ for all $L \ge L_1$.

3. **Boundary Layer (**$L s_c^2 < t_{0,z}(L)$**)**:

   * **Part A** ($v \in [0, r_{\min} v_c(L)]$, $25 \times 12$ grid) with safe $L$-monotone clamping on $j = n_u - 1$ contributes $\le +0.064723$.

   * **Part B1 & B2** ($v \in [r_{\min} v_c(L), v_c(L)]$, $70$ log-spaced fixed-$r$ shells $v_i(L) = r_i v_c(L)$ and $40$ sub-boxes $o_k(L) = ((1-\mu_k)r_a + \mu_k/r_a)v_c(L)$ on B2): every box volume $24(c_b - c_a)(r_b - r_a)\eta(L)$ and upper bound $D$ strictly decreases in $L$, while $\lambda_{\mathrm{lo}} = r_a c_a\sqrt{t_{0,z}(L)}$ and $t_{c,\min} = (r_a c_a)^2 t_{0,z}(L)$ strictly increase in $L$. Intersecting Theorem L8b-R21 with Corollary I5a on every box where $t_{c,\min} \ge 7$ yields $\text{B1} \le +0.013167$ and $\text{B2} \le +2.577629$.

4. **Official 45-digit `mpmath.iv` Certificate (`scripts/task1_round21_cert.py`)**:
   

   $$
   L^3\kappa_1(L) \le 0.064723 + 0.013167 + 2.577629 - 2.876660 = -0.221141226860956 < 0 \qquad \forall\,L \in [1.000\times 10^8,\;\infty). \qquad \square
   $$

## 7. Updated Global Status (Post-Round 21)

| Task | Status Post-R21 | Remaining Frontier | 
| ----- | ----- | ----- | 
| **P1a (Interior** $\varphi_L(c) - 1$**)** | `[exact]` / `[bound]` (closed) | Theorem I5 + Corollary I5a: zero power-law error to all orders in $1/L$ on $(0, \sqrt{v\min(u,1-u)})$ | 
| **P1a (Semi-infinite tail)** | `[bound]` (Theorem 4.12-R21) | Certified $L^3\kappa_1(L) \le -0.221141 < 0$ for all $L \in [1.000\times 10^8, \infty)$ ($6.800\times 10^9\times$ tighter than Round 20) | 
| **P1b (Compact bridge)** | `[open]` | Reduced from $(25.0, 6.800\times 10^{17})$ to $(25.0,\; 1.000\times 10^8)$ | 
| **P2, P3, P4** | `[open]` | Unchanged | 
