# Remaining Pure Mathematics Tasks (Post-Round 22 Audit)

**Repository**: `D:\cst_bdg_fluctuations_lambda`  
**Status Date**: Round 22 Audit Complete  
**Formatting Invariant**: All files in `docs/` and `paper/` MUST be strictly English + LaTeX (`cn_chars = 0`). All Python certification/verification scripts MUST be placed in `scripts/` (never `docs/`). Every theorem/claim MUST carry an explicit epistemic tag: `[exact]`, `[bound]`, `[conditional]`, `[diagnostic]`, or `[open]`.

---

## 1. Verified Baseline After Round 22

| Component | Status | Reference |
|---|---|---|
| Compact interval $(0, 25.0]$: $\kappa_1(L) < 0$ | `[bound]` (certified) | `scripts/task1_round14_kappa1_past_25.py` |
| **Theorem I5** (Exact Zero-Remainder Interior Density on All of $\mathcal{T}$ + $\mu_2^*(s) \in (-1,1)$ vertex identity) | `[exact]` (fully closed) | `docs/round21_pure_math_proofs.md`, `docs/round22_pure_math_proofs.md` |
| **Corollary I5a-R22** ($C_E^{\mathrm{lo}} = \min(12, 96\sqrt{3}\,v)$, $C_E^{\mathrm{hi}} = \min(12, (192\sqrt{3}-48)\,v)$, $|p(r s_c)| \le B(4t/t_c - 3)$, two-sided $\Phi_{\mathrm{bl}}$ bracket) | `[bound]` (verified) | `docs/round22_pure_math_proofs.md` |
| **Theorem L8b-R22** (Complete-the-square $T_3/T_4$ IBP + dimensionless $(s, x)$ box reduction) | `[bound]` (50k stress test + 2D integral checks; 1-line `b_df1/b_df2/i01_df` $L$-monotonicity fix in Priority 0) | `docs/round22_pure_math_proofs.md` |
| **Theorem 4.12-R22** (Semi-infinite tail $L \ge 6.500\times 10^6$: $L^3\kappa_1(L) \le -0.119691 < 0$) | `[bound]` (45-digit `mpmath.iv`; $15.38\times$ tighter than R21) | `docs/round22_pure_math_proofs.md` |
| **Remaining global gap for Task 1 ($\kappa_1(L) < 0$ on $(0, \infty)$)** | `[open]` | **$(25.0,\; 6.500\times 10^6)$** ($5.41$ decades left!) |

---

## 2. Priority 0: Surgical $L$-Monotonicity Fix & Repo Hygiene (5 minutes)

Before launching Round 23 main targets, close two minor audit items from Round 22:

1. **Fix $L$-monotonicity of `b_df1`, `b_df2`, `i01_df`, and `strip_lo` in `B_Sii_2D_box_iv`**:
   In `task1_round22_cert.py` (lines 506, 509, 520, 538, 548), the factor $\lambda_{\mathrm{hi}}^2 \frac{\varepsilon}{a_a + \varepsilon x_a}$ is **not** strictly decreasing in $L$ when $a_a \ll \varepsilon x_a$ (e.g., at $a_a = 0.001, x_a = 1$, it rises from `20.83` at $L=6.5\times 10^6$ to `25.00` at $L=10^{11}$ because $\lambda_{\mathrm{hi}}^2 \propto t_{0,z}(L) \sim \ln L$ while $\frac{\varepsilon}{a_a + \varepsilon x_a} \approx 1/x_a$ stays nearly constant).
   - **Exact 1-line fix**: Replace `eps / (aa + eps * xa)` by `eps / aa` in `b_df1`, `b_df2`, `i01_df` (and `uh_pt**2 / ((1+uh_pt)*(1+sa*uh_pt))` by `uh_pt**2` or factor out `lam_hi2 * eps`), and in `strip_lo` replace `log(1 + eps * x_cut / a_sm)` by `eps * x_cut / a_sm` (or verify explicitly that $\frac{\mathrm{d}}{\mathrm{d}(\ln L)}[\lambda_{\mathrm{hi}}^2\ln(1 + K\varepsilon)] < 0$ for all $L \ge L_1$). Because `b_df1`/`b_df2` are only binding at small $s$ (where $a_a \approx 1 \gg \varepsilon x_a$), this changes the certified value by $< 1\%$ while making **every single term** of `B_Sii_2D_box_iv` analytically strictly decreasing in $L$ for all $L \ge L_1$.
   - Re-certify Theorem 4.12-R22 with this fix (verify $L^3\kappa_1(L) < 0$ at $L_1 = 6.500\times 10^6$ or $7.000\times 10^6$).
2. **Repo hygiene**: Ensure all certification scripts reside in `scripts/` (zero `.py` files in `docs/`).

---

## 3. Priority 1 (Round 23 Main Target): Close the Remaining 5.41-Decade Gap $(25.0,\; 6.500\times 10^6)$ to Complete Global $\kappa_1(L) < 0$ (`[bound]`)

With only $5.41$ decades remaining between Round 14's $25.0$ and Round 22's $6.500\times 10^6$, attack the gap via a **two-sided pincer** (either closing the entire compact bridge $[25.0, L_1]$ in Round 23, or shrinking the remaining gap to $< 1$ decade for immediate closure):

### 3.1 Pincer A (High-$L$ Side — Optional Further Compression of $L_1$ to $\le 10^5$):
Per Round 22 Section 6.1's diagnostic, pointwise $(q_+, p_+)$ triangle-inequality bounds plateau near $L \sim 10^6$ because the asymmetric negative branch $\varphi_L(\varphi_L - 4)$ is $2.7\times$–$4.2\times$ larger than the positive branch when $\varphi_L$ is allowed to be negative.
- **If pursuing Pincer A**: Derive a direct **one-sided lower bound** $\varphi_L(c) \ge -c_0$ ($c_0 \lesssim 1$) on `Part B2` (or a signed $q_+$ IBP capturing the $5\times$ sign cancellation across $a/b \in [0.5, 2.0]$), which immediately slashes the `Part B2` budget and drives $L_1$ from $6.500\times 10^6$ down to **$\le 10^5$** (or $\le 10^4$).

### 3.2 Pincer B (Direct Compact Bridge $[25.0,\; L_1]$ — **RECOMMENDED PRIMARY PATH**):
Build a **100% rigorous, pure `mpmath.iv` validated slab-covering** for $\kappa_1(L) < 0$ on $[25.0,\; L_1]$ (where $L_1 = 6.500\times 10^6$ or the improved Pincer A value):
1. **Geometric Slab Partition**: Partition $[25.0, L_1]$ into geometric slabs $[L_k, L_{k+1}]$ (e.g., $L_{k+1}/L_k \in [1.05, 1.25]$). On any finite slab $[L_k, L_{k+1}]$, **no global $L \to \infty$ monotonicity proof is required** — every quantity is evaluated directly on the compact interval $L \in [L_k, L_{k+1}]$ in outward-rounded `mpmath.iv`!
2. **Exact Interior + Boundary Split on Each Slab $[L_k, L_{k+1}]$**:
   - **Interior ($L_k s_c^2 \ge t_0$)**: Use **Theorem I5 + Corollary I5a-R22** directly on $[L_k, L_{k+1}]$ to certify $\varphi_L(c) \in [1 - \varepsilon_{\mathrm{I5}}, 1 + \varepsilon_{\mathrm{I5}}]$ with zero quadrature cost!
   - **Boundary Strip ($L_k s_c^2 < t_0$)**: Evaluate $\varphi_L(c)$ (or its 2D/4D signed integral) on each $(u, v)$ box using **validated interval quadrature / Lipschitz-bounded grid** (no triangle-inequality blowup!) — OR, on the low-$L$ segment $[25.0, L_{\mathrm{low}}]$ ($L_{\mathrm{low}} \sim 100$–$500$), extend Round 14's exact moment/envelope slab method!
3. **Performance & Parallelism**:
   - Use `mpmath.iv` (e.g., 30–45 digits, or fast verified `float64` + explicit rounding-error margin / `mpmath.iv` verification) with `multiprocessing` across 16 CPU cores if needed, keeping total runtime reasonable ($\le 5$–$10$ minutes).
4. **Target**:
   - **Primary goal**: Certify $\kappa_1(L) < 0$ on a substantial verified bridge covering at least $[25.0, 10^3]$ AND/OR $[10^5, 6.500\times 10^6]$, shrinking the remaining gap to $< 2$ decades.
   - **Grand Slam goal**: Certify **ALL of $[25.0,\; 6.500\times 10^6]$** in Round 23, thereby completing the **FIRST 100% RIGOROUS GLOBAL PROOF OF $\kappa_1(L) < 0$ FOR ALL $L \in (0, \infty)$**!

---

## 4. Required Deliverables for Round 23

- `docs/round23_pure_math_proofs.md` (`cn_chars = 0`): Complete proofs of Priority 0 $L$-monotonicity fix + Round 23 compact-bridge / pincer theorems, with strict epistemic tags.
- `scripts/task1_round23_cert.py` (in `scripts/`, NOT `docs/`): Self-contained, reproducible interval-arithmetic certification script covering Priority 0 re-certification and the Round 23 bridge/pincer certificates.

---

## 5. Downstream Open Tasks (Post-Global $\kappa_1(L) < 0$)

- **Task P2 (Explicit $K(L, 1) > 0$ Bracket, `[open]`)**: Prove explicit $L$-dependent lower bound on $K(L, 1)$ across the full regime.
- **Task P3 (Spacelike $k=2$ Exact Prefactor $c_2$, `[open]`)**: Derive the exact analytic prefactor $c_2$ for the spacelike $k=2$ fluctuation term.
- **Task P4 (Curved 4D $V_2$ Lower Bound & CLT, `[open]`)**: Extend the flat-space variance lower bound and CLT framework to curved 4D Alexandrov intervals.
