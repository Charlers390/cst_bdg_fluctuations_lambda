# Track B — Parallel Pure-Mathematics Task Brief (Task P4 — Round 4: Final Closure)

## 0. Current Verified Baseline (Post-Round 3 Audit)

Round 3 (`docs/parallel_p4_curved_and_clt_proofs (2).md` and `docs/parallel_p4_curved_and_clt_cert (2).py`) passed execution in `120.53s` (exit code 0) with major advances:
- **Part 1 (Sections 1–3: Lemma P4-0, Theorem P4-1a, Theorem P4-1b)**: **100% CLOSED & REFEREE-PROOF.**
  - Curved Planck 2018 $\Lambda$CDM (+radiation $\Omega_{r,0} = 9.15\times 10^{-5}$): $c_{\mathrm{cone}}^{\Lambda\mathrm{CDM}} \ge 4.23049598115\times 10^{-10}$, $\Lambda_0 \le 3.865\times 10^{12}$, $\ell_k^*/\ell_p \ge 1.40128\times 10^{11}$.
  - General 4D globally hyperbolic metric envelope ($\|g-\eta\|_{\mathrm{op}} \le 0.005$, $t_y - t_x \le \tau_0/8$, shift $e^{+0.4082}$): $c_{\mathrm{GH}} \ge 4.85856516403\times 10^{-8}$.
  - Exact SymPy identity $\int_0^{\lambda_+} K_{\mathrm{diam}}(s, \lambda_+) P_0(s) e^{-s}\,\mathrm{d}s = e^{-\lambda_+} - 1$ verified.
- **Part 2 (Section 4: Theorems P4-2 & P4-3)**:
  - Gap G3 (`B_4^2 = 225` bipartite incidence + spanning-forest leaf-pruning Lemma P4-4): **100% CLOSED.**
  - Universal all-$\epsilon \in (0, 1]$ kernel constants $\tilde{M}_0 \le 710.352$, $\tilde{M}_1 \le 881.8163$, $\tilde{M}_2 \le 1105.536$: **100% CLOSED.**
  - Flat 4D diamond CLT across Region I ($d_W \le 2.035\times 10^{-24}$) AND all of Region III ($d_W \le 2.578\times 10^{-12}$, $d_K \le 2.028\times 10^{-6}$): **verified**, pending the 3 referee-grade fixes below.

### Three Subtle Referee-Grade Gaps Caught in Round 3 Audit

Independent line-by-line audit of Round 3 identified **3 exact mathematical gaps** in Section 4 that MUST be closed before merging Task P4 into the manuscript, PLUS 1 high-value closure target (explicit $d_W < 1$ on the curved $\Lambda$CDM cone across ALL of Region III):

1. **Gap B-1 (Gap G2 — `M_mean_flat` and `M_mean_cone` for $\mathbb{E}[S_2(x)]$)**:
   - In Round 3 (`cert (2).py` lines 474–478), $|\mathbb{E}[S_2(x)]|$ on the flat 4D diamond was bounded by taking $|P_1(s)|$ **inside** the integral (`int_0^inf s |P_1(s)| e^-s ds = 164`) and asserting an $O(1)$ geometric factor `<= 12` independent of $\Lambda$.
   - **Why this is invalid**: For $x$ in the bulk of the diamond, the measure of pairs $(u, v)$ with $u \prec x \prec v$ and $\epsilon\rho V(I(u,v)) = s$ scales as $\Theta(\Lambda^{1/2}\epsilon \cdot s^{1/2}\,\mathrm{d}s)$! Thus $\rho^2 \int_{u\prec x\prec v} |P_1(s)| e^{-s}\,\mathrm{d}u\,\mathrm{d}v = \Theta(\Lambda^{1/2}\epsilon)$, NOT $O(1)$!
   - The **signed** integral $\mathbb{E}[S_2(x)]$ DOES cancel the $\Lambda^{1/2}$ term because $\int_0^\infty s^{1/2} P_1(s) e^{-s}\,\mathrm{d}s = 0$ and $\int_0^\infty s P_1(s) e^{-s}\,\mathrm{d}s = 0$ (Lemma P4-0) — this is the exact flat-space Benincasa–Dowker vanishing of bulk scalar curvature $R = 0$!
   - Similarly, on the curved $\Lambda$CDM cone, `M_mean_cone = 4 * M_mean_flat * G_cap` (line 562) asserted $|\mathbb{E}[D_x F]| \le M_{\mathrm{mean,cone}} \epsilon^{1/2} \Lambda^{1/4}$ without proving the 2-point curved-metric cancellation of the $O(\Lambda^{1/2})$ bulk term — and that artificial $\Lambda^{1/4}$ growth is the sole reason `g1_mean` blew up to `4.29e12 – 4.75e15` on Curved Region III!

2. **Gap B-2 (Gap G1 — `G_lab` geometric shell decay & omitted distant-shell floor)**:
   - In Round 3 (`cert (2).py` line 544), `sh_lab = r^4 / (1 - r^-1)` assumed that each scale-factor shell $a \in [r^{-j-1}, r^{-j}]$ contributes $\propto r^{-j}$ to the lab-separation integral $I_1(x, z)$.
   - **Why this is invalid**: In matter-dominated $\Lambda$CDM, $a(\eta) \propto \eta^2$, so the conformal-time thickness of shell $j$ scales as $\Delta\eta_j \propto a_j^{1/2} = r^{-j/2}$ (NOT $r^{-j}$!). The geometric series is $\sum r^{-j/2} = 1/(1 - r^{-1/2})$ (or better: directly certify the finite/infinite shell sum in 45-digit `mpmath.iv` using the actual certified $\eta(a)$ intervals!).
   - Furthermore, lines 540–541 noted that distant shells ($a(\eta_v) > 2 a(\eta_x)$) contribute a "non-singular $O(1)$ floor", but **never added** that explicit $O(1)$ floor (absorbed into $C_{\mathrm{dist}} / \Delta\eta$ via $\Delta\eta \le \eta_0$) into `G_lab`!

3. **Gap B-3 (Gap G4 — Lemma P4-5 interior regime $r_x < \frac{1}{2}\Delta t$ or $r_2 < \frac{1}{2}t_2$)**:
   - In `proofs (2).md` lines 123–145, the $y = 1 - \cos\theta$ substitution in Lemma P4-5(1) explicitly assumed $r_x \ge \frac{1}{2}\Delta t$ and $r_2 \ge \frac{1}{2}t_2$, giving $A_{\mathrm{lab}}(\beta) = 24\pi/\beta$.
   - The complementary interior regime $\{r_x < \frac{1}{2}\Delta t \text{ or } r_2 < \frac{1}{2}t_2\}$ was not explicitly bounded or added to $A_{\mathrm{lab}}(\beta)$. (In this interior regime, $s^2(x, v) \ge \frac{1}{4}(\Delta t + t_2)^2$ is uniformly bounded away from the lightcone, so a 3-line exact Gamma-integral bound closes it cleanly!)

---

## 1. Round 4 Objectives (Strict Priority Order)

### Priority 1: Close Gap B-3 (Lemma P4-5 Complete All-$(x, z)$ Coverage)

- Prove explicitly that on the complementary interior region $\{r_x < \frac{1}{2}\Delta t \text{ or } r_2 < \frac{1}{2}t_2\}$, $s^2(x, v) \ge \frac{1}{4}(\Delta t + t_2)^2$, yielding an explicit elementary constant $A_{\mathrm{lab}}^{\mathrm{int}}(\beta)$ such that
  $$
  I_1(x, z; \beta) \le \frac{A_{\mathrm{lab}}^{\mathrm{tot}}(\beta)}{\Delta t}, \qquad A_{\mathrm{lab}}^{\mathrm{tot}}(\beta) = A_{\mathrm{lab}}^{\mathrm{near}}(\beta) + A_{\mathrm{lab}}^{\mathrm{int}}(\beta)
  $$
  holds for **ALL** $x \prec z$ in the diamond with zero unexamined cases.
- Propagate $A_{\mathrm{lab}}^{\mathrm{tot}}(\beta)$ into $I_{12}(x, z; \beta)$ (Lemma P4-5(2)) and verify the quadrature cross-check.

### Priority 2: Close Gap B-2 (100% Watertight Curved $\Lambda$CDM Multipliers $G_{\mathrm{cap}}, G_{\mathrm{lab}}$)

- Replace the heuristic `sh_lab = r^4 / (1 - r^-1)` with a **45-digit certified shell sum** that uses the actual FLRW conformal-time thickness $\Delta\eta_j = \eta(a_j) - \eta(a_{j+1})$ (including exact matter-era $r^{-j/2}$ tail bound for the deep radiation/matter shells near $\eta = 0$).
- Explicitly bound the **distant-shell** ($a(\eta_v) > 2 a(\eta_x)$) contribution to $I_1^{\mathrm{cone}}(x, z; \beta)$ (where $\eta_v - \eta_x \ge c_{\mathrm{dist}} \eta_v > 0$, using the certified chord bound $c_{0.65}$) and **add** it into $G_{\mathrm{lab}}$ (via $1 \le \eta_0 / \Delta\eta$).
- Verify that every single term in $G_{\mathrm{cap}}$ and $G_{\mathrm{lab}}$ (including `V_ratio`, `H_ratio`, local shells, distant shells, and deep-past tail) is strictly accounted for in 45-digit `mpmath.iv`.

### Priority 3: Close Gap B-1 (Rigorous Signed-Cancellation Bound for $|\mathbb{E}[D_x F]|$)

- **Flat 4D diamond**: Derive the exact signed integral representation for $\mathbb{E}[S_2(x)]$ (via exact $w = v - u$ or lightcone coordinates + SymPy symbolic verification, OR via the exact identity $\mathbb{E}[S_1^+(x) + S_1^-(x) + S_2(x)] = \frac{\delta}{\delta \rho(x)}\mathbb{E}[S_{\mathrm{BDG}}]$) that explicitly cancels the $\int_0^\infty s^{1/2} P_1(s) e^{-s}\,\mathrm{d}s = 0$ and $\int_0^\infty s P_1(s) e^{-s}\,\mathrm{d}s = 0$ moments **before** taking absolute values! Certify the resulting explicit `M_mean_flat` in 45-digit `mpmath.iv` AND cross-check against direct Monte Carlo / numerical quadrature of $\mathbb{E}[S_2(x)]$ at $x = (0,0,0,0)$ and near the boundary for $\Lambda \in \{100, 1000, 10000\}$ to confirm $O(\epsilon^{1/2})$ (no $\Lambda^{1/2}$ growth!).
- **Curved Planck 2018 $\Lambda$CDM past lightcone**: Prove a rigorous upper bound on $|\mathbb{E}[D_x F]|$ on the curved cone. Note TWO valid strategies:
  - **Strategy 3A (Preferred — Sharp Mean Bound)**: Cancel the leading local Minkowski $s^{1/2}$ moment in $\mathbb{E}[S_2(x)]$ using conformal flatness ($g = a^2\eta$, expanding $a(\eta_u)^4 a(\eta_v)^4 = a(\eta_x)^8 + O(a'(\eta)/a(\eta) \cdot \Delta\eta)$) — which gives $|\mathbb{E}[D_x F]| \le M_{\mathrm{mean,cone}} \epsilon^{1/2} (1 + \ln\Lambda)$ (eliminating the $\Lambda^{1/4}$ blowup completely!).
  - **Strategy 3B (If 3A is too long — Variance-Only Mean Avoidance via $L^2$ Poincare / Centered Decomposition)**: Remember that in Last–Peccati–Schulte's Theorem 1.1, $\gamma_1$ and $\gamma_3$ only require $\mathbb{E}[(D_x F)^4]$! You do NOT need a pointwise $L^\infty_x$ bound on $|\mathbb{E}[D_x F]|$ — an **$L^4(\mathrm{d}x)$** bound $\left(\frac{1}{V_{\mathrm{tot}}} \int_{\mathcal{C}} |\mathbb{E}[D_x F]|^4\,\mathrm{d}V_g(x)\right)^{1/4}$ suffices! Even better, on any interior point $x$ at distance $\delta$ from $\partial\mathcal{C}$, $|\mathbb{E}[D_x F]|$ decays like $O(\epsilon^{1/2} (\Lambda^{-1/2} + e^{-\beta\Lambda\delta^4}))$!
  - Whichever strategy you prove, it MUST be 100% rigorous (zero unproved heuristics) and certified in 45-digit `mpmath.iv`.

### Priority 4 (Stretch Goal — Close Explicit $d_W < 1$ on Curved $\Lambda$CDM Across ALL of Region III!)

In Round 3, Curved $\Lambda$CDM Region III missed $d_W < 1$ ONLY because:
- `g1_mean` was `4.29e12 – 4.75e15` (eliminated by Priority 3!), and
- `g1_var` was `231.2 – 2253.0` (only a factor of `~2300x` above `1`!).

Check whether tightening the **already-proven** ingredients in Section 2 & Section 4 closes `g1_var < 1e-2` on Curved $\Lambda$CDM Region III as well:
- Tightening `c_cone` (e.g., 24–32 slabs + optimal $(\lambda_a, \lambda_b)$ window — worth $5\times$–$20\times$);
- Tightening `A_12_lab4` / `B_lab_4` (e.g., direct coupled $(u, v)$ bound or exact $m=4$ cluster count without the crude `64 * 225` factor, or tighter `beta_4` / `c_0` optimization — remember `g1_var` scales as `(B_lab)^{1/2} / c_cone`, so a $10\times$ reduction in `A_12_lab` alone gives a **$100\times$** reduction in `g1_var`!).
- If explicit $d_W < 1$ is achieved on Curved $\Lambda$CDM across ALL of Region III, upgrade that cell from `[open]` to `[bound]`! If `g1_var` remains $> 1$ after rigorous fixes to Gaps B-1, B-2, B-3, report the honest certified number and keep it candidly tagged `[open]`.

---

## 2. Hard Invariants & Deliverables

1. **Zero regressions**: Preserve all of Section 1 (Lemma P4-0), Section 2 (Theorem P4-1a), Section 3 (Theorem P4-1b), and Lemma P4-4 (`B_4^2 = 225`), and fix the two escaped-dollar LaTeX typos (`\$...\$`) from Round 3 lines 204 & 218.
2. **File naming & strict isolation** (do NOT touch any `round25_*` or `task1_*` files):
   - Proofs & manuscript-ready report: `docs/parallel_p4_r4_final_proofs.md` (**strictly English + LaTeX, `cn_chars = 0`**).
   - Certification script: `scripts/parallel_p4_r4_final_cert.py` (self-contained, 45-digit `mpmath.iv`, deterministic, total runtime $\le 3$ minutes).
3. **Epistemic discipline**: Tag every theorem, lemma, bound, and diagnostic clearly with `[exact]`, `[bound]`, `[diagnostic]`, or `[open]`. Zero unproved steps, zero hardcoded fudge tolerances.
