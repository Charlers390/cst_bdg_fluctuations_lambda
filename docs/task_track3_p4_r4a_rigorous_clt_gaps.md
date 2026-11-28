# Track 3 (Task B1) — Rigorous Closure of Gaps B-1, B-2, B-3 in the 4D BDG CLT (Task P4-R4A)

## 0. Verified Baseline & Audit Findings

From Track B Round 3 (`docs/parallel_p4_curved_and_clt_proofs (2).md` and `docs/parallel_p4_curved_and_clt_cert (2).py`):
- **100% Closed**: Part 1 (Lemma P4-0, Theorem P4-1a curved Planck 2018 $\Lambda$CDM $c_{\mathrm{cone}} \ge 4.230\times 10^{-10}$, Theorem P4-1b globally hyperbolic $c_{\mathrm{GH}} \ge 4.859\times 10^{-8}$), Gap G3 (`B_4^2 = 225` bipartite leaf-pruning Lemma P4-4), and all-$\epsilon$ universal kernel constants $\tilde{M}_0, \tilde{M}_1, \tilde{M}_2$.
- **3 Referee-Grade Gaps Caught in Independent Audit (Must Be Closed Here)**:
  1. **Gap B-3 (Lemma P4-5 interior regime)**: The $y = 1 - \cos\theta$ substitution assumed $r_x \ge \frac{1}{2}\Delta t$ and $r_2 \ge \frac{1}{2}t_2$, omitting the complementary interior region $\{r_x < \frac{1}{2}\Delta t \text{ or } r_2 < \frac{1}{2}t_2\}$.
  2. **Gap B-2 (`G_lab` shell decay & distant-shell floor)**: `sh_lab = r^4 / (1 - r^-1)` assumed $r^{-j}$ decay, whereas in matter-dominated $\Lambda$CDM $\Delta\eta_j \propto a_j^{1/2} = r^{-j/2}$; moreover, the non-singular $O(1)$ distant-shell ($a(\eta_v) > 2 a(\eta_x)$) contribution was omitted from `G_lab`.
  3. **Gap B-1 (`M_mean_flat` and `M_mean_cone` for $\mathbb{E}[S_2(x)]$)**: Taking $|P_1(s)|$ inside $\mathbb{E}[S_2(x)]$ yields $\Theta(\Lambda^{1/2}\epsilon)$, NOT $O(1)$! The true $O(\epsilon^{1/2})$ bound requires cancelling $\int_0^\infty s^{1/2} P_1(s) e^{-s}\,\mathrm{d}s = 0$ and $\int_0^\infty s P_1(s) e^{-s}\,\mathrm{d}s = 0$ **before** taking absolute values. Likewise, `M_mean_cone = 4 * M_mean_flat * G_cap` with $\Lambda^{1/4}$ was unproved (and caused `g1_mean = 4.75e15` on Curved Region III!).

**Track 3 Mission (Doubled Scope)**: Close ALL THREE referee-grade gaps (B-3, B-2, B-1) with 100% airtight 45-digit `mpmath.iv` proofs, SymPy symbolic verification, and adversarial numerical cross-checks — making **Theorems P4-2 and P4-3 100% manuscript-ready with zero remaining proof gaps**.

---

## 1. Detailed Work Packages (Strict Priority Order)

### Work Package 1 (Close Gap B-3): Complete All-$(x, z)$ Proof of Lemma P4-5

1. Prove explicitly that on the complementary interior region $\{r_x < \frac{1}{2}\Delta t \text{ or } r_2 < \frac{1}{2}t_2\}$, the squared proper time satisfies $s^2(x, v) \ge \frac{1}{4}(\Delta t + t_2)^2$ uniformly, giving an explicit elementary Gamma-integral constant $A_{\mathrm{lab}}^{\mathrm{int}}(\beta)$ such that
   $$
   I_1(x, z; \beta) \le \frac{A_{\mathrm{lab}}^{\mathrm{tot}}(\beta)}{\Delta t}, \qquad A_{\mathrm{lab}}^{\mathrm{tot}}(\beta) = A_{\mathrm{lab}}^{\mathrm{near}}(\beta) + A_{\mathrm{lab}}^{\mathrm{int}}(\beta)
   $$
   holds for **ALL** $x \prec z$ in the 4D diamond with zero unexamined cases.
2. Propagate $A_{\mathrm{lab}}^{\mathrm{tot}}(\beta)$ into $I_{12}(x, z; \beta)$ (Lemma P4-5(2)) and verify via Monte Carlo quadrature on **4 adversarial regimes**: (i) near-coincident $\Delta t = 2\times 10^{-4}$, (ii) boosted near-null $\Delta t = 0.5$, (iii) interior small-$r_x$ ($r_x = 0.1\Delta t$), (iv) interior small-$r_2$.

### Work Package 2 (Close Gap B-2): Watertight Curved $\Lambda$CDM Multipliers $G_{\mathrm{cap}}, G_{\mathrm{lab}}$

1. Replace the heuristic `sh_lab = r^4 / (1 - r^-1)` with a **45-digit `mpmath.iv` certified shell sum** using the actual FLRW conformal-time shell thicknesses $\Delta\eta_j = \eta(a_j) - \eta(a_{j+1})$ on $[a_{\min}, 1]$ PLUS an exact certified matter/radiation-era tail bound ($\propto r^{-j/2}$) for $a \in (0, a_{\min}]$.
2. Explicitly bound the **distant-shell** ($a(\eta_v) > 2 a(\eta_x)$) contribution to $I_1^{\mathrm{cone}}(x, z; \beta)$ using the certified $\theta = 0.65$ chord bound $c_{0.65} \ge 0.35279$ and $\eta_v - \eta_x \ge c_{\mathrm{dist}} \eta_v > 0$, and **add** it explicitly into $G_{\mathrm{lab}}$ (via $1 \le \eta_0 / \Delta\eta$).
3. Verify every geometric factor (`V_ratio`, `H_ratio`, local shells, distant shells, deep-past tail) in 45-digit `mpmath.iv` with zero dropped terms.

### Work Package 3 (Close Gap B-1 — Flat 4D Diamond): Exact Signed Cancellation for $\mathbb{E}[S_2(x)]$

1. Derive the **exact signed 2-point density** $K_2(s; x)$ for $\mathbb{E}[S_2(x)]$ on the flat 4D diamond (using $w = v - u$ / lightcone coordinates and SymPy symbolic verification, OR the exact Mecke/BDG boundary identity).
2. Explicitly cancel the $\int_0^\infty s^{1/2} P_1(s) e^{-s}\,\mathrm{d}s = 0$ and $\int_0^\infty s P_1(s) e^{-s}\,\mathrm{d}s = 0$ moments **before** taking absolute values, proving a rigorous uniform (or $L^4(\mathrm{d}x)$) bound:
   $$
   |\mathbb{E}[D_x F]| \le M_{\mathrm{mean,flat}}\,\epsilon^{1/2}\,(1 + \ln\Lambda)^{\alpha} \quad (\alpha \in \{0, 1\})
   $$
   with `M_mean_flat` certified in 45-digit `mpmath.iv`.
3. **Mandatory numerical cross-check (`[diagnostic]`)**: Compute $\mathbb{E}[S_2(x)]$ by direct numerical quadrature / MC at $x = (0,0,0,0)$ and near the boundary ($x_0 = 0.9$) for $\Lambda \in \{100, 1000, 10000\}$, confirming $O(\epsilon^{1/2})$ (zero $\Lambda^{1/2}$ growth) and strict enclosure by `M_mean_flat`.

### Work Package 4 (Close Gap B-1 — Curved $\Lambda$CDM Cone): Rigorous Mean Bound & Full Re-Certification

1. Prove a 100% rigorous bound on $|\mathbb{E}[D_x F]|$ (or its $L^4(\mathrm{d}V_g)$ norm, which suffices for Last–Peccati–Schulte's $\gamma_1, \gamma_3$!) on the curved Planck 2018 $\Lambda$CDM past lightcone by cancelling the leading local Minkowski $s^{1/2}$ moment in conformal coordinates ($g = a^2 \eta$) before taking absolute values — **eliminating the artificial $\Lambda^{1/4}$ growth** that caused `g1_mean = 4.75e15` in Round 3!
2. Re-certify Theorem P4-2 and Theorem P4-3 across Region I ($\epsilon = 1$) and Region III ($\ell_k^* \in [1.401\times 10^{11}, 1.47\times 10^{12}]\,\ell_p$) on both Flat 4D Diamond and Curved $\Lambda$CDM Cone, and fix the two escaped-dollar LaTeX typos (`\$...\$`) from Round 3.

---

## 2. Hard Invariants & File Isolation

- **Zero regressions**: Preserve Sections 1–3 and Lemma P4-4 intact; zero hardcoded fudge tolerances; 45-digit `mpmath.iv` everywhere.
- **Strict file isolation** (do NOT modify any `round25*`, `task1_*`, or `parallel_p4_r4b_*` files):
  - Proofs & report: `docs/parallel_p4_r4a_rigorous_gaps_proofs.md` (**strictly English + LaTeX, `cn_chars = 0`**).
  - Certification script: `scripts/parallel_p4_r4a_rigorous_gaps_cert.py` (deterministic, runtime $\le 3$ minutes).
- **Epistemic discipline**: Tag every result with `[exact]`, `[bound]`, `[diagnostic]`, or `[open]`.
