# Task Specification: Remaining Pure-Mathematics Derivations (Task 1)

> **Purpose**: Self-contained mathematical brief for an AI or mathematical physicist to complete all remaining purely theoretical / purely analytical proofs in `D:\cst_bdg_fluctuations_lambda` (no Monte Carlo, no black-box numerical fits, no brute-force octrees).

---

## 1. Mathematical Setup & Established Rigorous Baseline

Let $\mathcal{M} = [q_-, q_+]$ be the 4D unit Minkowski causal diamond of spacetime volume $V = 1$, with $q_\pm = (\pm \tfrac{1}{2}, \mathbf{0})$.
Parameterize $c \in \mathcal{M}$ by lightcone coordinates $0 \le v \le u \le 1$:
- Past/future proper-time squared and inner product:
  $$P^2 = uv, \qquad F^2 = (1-u)(1-v), \qquad P\cdot F = \frac{1}{2}\big(u(1-v) + v(1-u)\big).$$
- Past/future Alexandrov sub-diamond volumes:
  $$V_- = (P^2)^2 = u^2 v^2, \qquad V_+ = (F^2)^2 = (1-u)^2(1-v)^2.$$
- Normalized volume measure on $\mathcal{M}$:
  $$\mathrm{d}c = 12 (u-v)^2 \,\mathrm{d}u\,\mathrm{d}v, \qquad \int_{0 \le v \le u \le 1} \mathrm{d}c = 1.$$
- Conditional on $c$, sample $a \sim \mathrm{Unif}(I^-(c))$ and $b \sim \mathrm{Unif}(I^+(c))$ independently, and define the causal interval volume
  $$u_{ab} := \big((b-a)^2\big)^2 \in [0, 1].$$
- Define the 4D Benincasa–Dowker–Glaser (BDG) kernel derivative:
  $$H_0'(t) := \left(10 - 25 t + 12 t^2 - \frac{4}{3} t^3\right) e^{-t}.$$
- Define the local integral functional $\varphi(c) := L^2 V_-(c) V_+(c)\,\mathbb{E}[H_0'(L u_{ab}) \mid c]$ and the leading non-local variance functional $\kappa_1(L)$ for $L > 0$:
  $$L^3 \kappa_1(L) := \int_{\mathcal{M}} \varphi(c)^2\,\mathrm{d}c - 4\int_{\mathcal{M}} \varphi(c)\,\big(1 - e^{-L V_+(c)}\big)\,\mathrm{d}c = \int_{\mathcal{M}} \varphi(c)\,\big(\varphi(c) - 2 w(c)\big)\,\mathrm{d}c, \qquad w(c) := 2 - e^{-L V_-(c)} - e^{-L V_+(c)}.$$

### Already Rigorously Proved (Do Not Re-Prove)
1. **Low-$L$ strict negativity (Rounds 9, 11, 14)**:
   $$\kappa_1(L) < 0 \quad \forall L \in (0, 25.0]$$
   certified via exact rational lightcone moments $C_{m,k}, D_{j,k}$ and 45-digit `mpmath.iv` interval arithmetic across 8 overlapping narrow slabs (strictly past the $\varepsilon=1$ Monte Carlo zero crossing $L_0(1) \approx 23$).
2. **High-$L$ asymptotic negativity (Sharpened Theorem 4.11, Round 13)**:
   Let $\delta(c) := \min(u, v, 1-u, 1-v)$ be the null-boundary distance and $\tau := L^{-1/2}$. Using an exact Fubini lightcone $y$-integral decomposition with direction-dependent $(\theta_P, \theta_F)$ null-cone cancellation, the pointwise remainder satisfies:
   $$|E(\tau; c)| \le 1876.98\,\frac{\tau^2}{\delta(c)^2}.$$
   Truncating at $\delta(c) \ge \delta_0(L) \sim L^{-1/4}$ gives a global $L^2(\mathcal{M})$ convergence rate $O\big((\ln L)^{1/4} L^{-1/4}\big)$ and certifies:
   $$\kappa_1(L) < 0 \quad \forall L \in [1.140 \times 10^{26}, \infty).$$
3. **Log-free timelike $k=2$ sector (Theorem 4.10, Round 11)**:
   $$B_2^{\mathrm{TL}} \le 3.631723 \times 10^3\,\varepsilon^2 L^{-5/2}, \qquad J_2^{\mathrm{TL}} \le 9.684595 \times 10^3\,\varepsilon \Lambda^{3/2} \quad (C_{\mathrm{TL}} = \tfrac{2}{3}).$$
4. **Hyperbolic $k \ge 3$ and $k \ge 121$ tail bounds (Round 9)** and **Poisson $Q$-deficit identity** $\int (\min(c,1) - c\,W_1(c,1,Q))\,\mathrm{d}c = Q/2$ (Round 10).

---

## 2. Remaining Pure-Mathematics Tasks (Ordered by Priority)

### Task M1 (Critical — Sole Open Gap): Close $\kappa_1(L) < 0$ on $(25.0, 1.140 \times 10^{26})$
The threshold $L_1 = 1.140 \times 10^{26}$ is an artifact of:
- the $\delta(c)^{-2}$ boundary singularity forcing a cutoff $\delta_0 \sim L^{-1/4}$, which degrades the global $L^2$ convergence rate of $L^3\kappa_1(L)$ from $O(L^{-1})$ to $O((\ln L)^{1/4} L^{-1/4})$;
- the conservative explicit constant $1876.98$ in the 5-piece Fubini remainder.

**Required Deliverable**:
1. **Eliminate the $\delta(c)^{-2}$ boundary-cutoff degradation**:
   - Exploit the measure damping $\mathrm{d}c = 12(u-v)^2 \mathrm{d}u\,\mathrm{d}v$ and exact boundary behavior of $\mathbb{E}[H_0'(Lu_{ab})\mid c]$ near $\delta(c) \to 0$.
   - Replace the pointwise $\delta(c)^{-2}$ + cutoff argument with a **direct weighted $L^1$/$L^2$ bound**, **integration by parts in the $y$-integral**, or **Mellin/Laplace transform analysis in $L$**, upgrading the global rate of $L^3 \kappa_1(L)$ from $O((\ln L)^{1/4} L^{-1/4})$ to **$O(L^{-1/2})$ or $O(L^{-1}\ln L)$**.
2. **Compute fully explicit, rigorous constants** (no unspecified $O(\cdot)$ terms) to compress $L_1$ from $1.140\times 10^{26}$ down to:
   - **Minimum milestone**: $L_1 \le 10^4$ (ideally $\le 10^3$),
   - **Gold standard**: $L_1 \le 25.0$, unconditionally proving $\kappa_1(L) < 0$ for ALL $L \in (0, \infty)$.

---

### Task M2 (Alternative / Structural): Direct Analytic Proof of $\kappa_1(L) < 0$ on $[25, \infty)$
Independently of asymptotic tail compression, investigate whether $\kappa_1(L)$ admits a **structural sign-preserving representation**:
- Mellin transform $\widehat{\kappa}_1(s) = \int_0^\infty L^{s-1} \kappa_1(L)\,\mathrm{d}L$ (using exact lightcone Beta integrals) or Laplace/Bernstein complete-monotonicity decomposition;
- Or a direct Cauchy–Schwarz / negative-definite quadratic form inequality showing $L^2 \int (\mathbb{E}[H_0'])^2 < 4 \int \mathbb{E}[H_0'](1 - e^{-L V_+})$ uniformly on $[25, \infty)$.

---

### Task M3 (Completeness): Log-Free Bound for the Spacelike $k=2$ Sector
Theorem 4.10 established a strictly log-free $O(\varepsilon^2 L^{-5/2})$ bound for the **timelike** $k=2$ sector.
- **Required**: Prove an explicit, strictly log-free upper bound $B_2^{\mathrm{SL}} \le C_{\mathrm{SL}}\,\varepsilon^2 L^{-5/2}$ for the **spacelike** $k=2$ sector, OR prove a matching lower bound showing that a specific power $(\ln L)^\alpha$ is genuinely unavoidable in the spacelike sector.

---

### Task M4 (Optional Polish): Sharpening $k \ge 3$ Constants & Pure-Analytic Low-$L$ Proof
- Tighten the explicit prefactors in the $k \ge 3$ hyperbolic remainder bounds (Round 9) so that the full non-local variance decomposition has clean, publication-ready constants.
- *(Optional, not required for CMP/AHP)* Replace the computer-assisted 45-digit interval-arithmetic proof on $(0, 25.0]$ with a purely analytical proof.

---

## 3. Strict Verification & Output Standards
1. **No hand-waving**: Every inequality must carry explicit constants and exact domains of validity.
2. **Strict labeling**: Tag every result as `[Exact Identity]`, `[Rigorous Inequality]`, or `[Conjecture / Open]`.
3. **Output format**: Pure English + LaTeX (`cn_chars = 0`), providing (a) complete step-by-step proofs, (b) the exact closed-form formula for the new threshold $L_1$ or $C_{\mathrm{SL}}$, and (c) a list of any single-variable inequalities suitable for 45-digit `mpmath` spot-checking.
