# Remaining Pure Mathematics Tasks (Post-Round 21 Audit)

**Repository**: `D:\cst_bdg_fluctuations_lambda`  
**Status Date**: Round 21 Audit Complete  
**Formatting Invariant**: All files in `docs/` and `paper/` MUST be strictly English + LaTeX (`cn_chars = 0`). All Python certification/verification scripts MUST be placed in `scripts/` (never `docs/`). Every theorem/claim MUST carry an explicit epistemic tag: `[exact]`, `[bound]`, `[conditional]`, `[diagnostic]`, or `[open]`.

---

## 1. Verified Baseline After Round 21

| Component | Status | Reference |
|---|---|---|
| Compact interval $(0, 25.0]$: $\kappa_1(L) < 0$ | `[bound]` (certified) | `scripts/task1_round14_kappa1_past_25.py` |
| **Theorem I5** (Zero-Remainder Interior Density on All of $\mathcal{T}$ via $\Box^2\mathbf{1}_{I(0,w)}$ & waist-operator annihilation) | `[exact]` (verified; 1-line $\mu_2^* \in (-1,1)$ completion in Priority 0) | `docs/round21_pure_math_proofs.md` |
| **Corollary I5a** (Exponential Interior Error $|\varphi_L(c)-1| \le \varepsilon_{\mathrm{I5}}$ for $t_c \ge 7$) | `[bound]` (verified symbolically + 400k 4D MC at 4 off-center points) | `docs/round21_pure_math_proofs.md` |
| **Theorem L8b-R21** (Sharpened $w$-substitution boundary-layer bound) | `[bound]` (50k stress test + direct 2D integral checks passed) | `docs/round21_pure_math_proofs.md` |
| **Theorem 4.12-R21** (Semi-infinite tail $L \ge 1.000\times 10^8$: $L^3\kappa_1(L) \le -0.221141 < 0$) | `[bound]` (45-digit `mpmath.iv`; 1-line `tc_min >= 14` $L$-monotonicity guard in Priority 0) | `docs/round21_pure_math_proofs.md` |
| **Remaining global gap for Task 1 ($\kappa_1(L) < 0$ on $(0, \infty)$)** | `[open]` | **$(25.0,\; 1.000\times 10^8)$** (6.6 decades left!) |

---

## 2. Priority 0: Surgical Audit Hardening & Repo Hygiene (5 minutes)

Close three minor items identified in the Round 21 audit:

1. **Theorem I5 Step 3 (1-line vertex check for $\mu_2^\pm \in (-1, 1)$)**:
   Add the exact identity for the parabola vertex $\mu_2^* = -a_1/(2a_2)$ at $(U_1, V_1, U_2, V_2) = (T_-, 0, T_+, 0)$:
   $$\mu_2^*(s) = \frac{\mu_1\cosh\chi + \sinh\chi}{\cosh\chi + \mu_1\sinh\chi}\left(1 - \frac{2s}{T_- T_+(\cosh\chi + \mu_1\sinh\chi)}\right),$$
   which immediately gives $|\mu_2^*(s)| < 1$ for all $\mu_1 \in (-1, 1)$ and $0 < s < T_- T_+ e^{-\chi} = v(1-u)$, proving both roots $\mu_2^\pm$ lie strictly in $(-1, 1)$ (not both $> 1$ or both $< -1$).
2. **Theorem 4.12-R21 `Part B2` $L$-monotonicity guard**:
   In `certify_semi_infinite_tail_R21`, tighten the `eps_I5` activation guard in `Part B2` from `tc_min >= 7` to `tc_min >= 14 and fac_rc^2 >= 0.5` (because for $\lambda = (r_a c_a)^2 < 0.5$ and $7 \le t_{c,\min} \lesssim 10$, $\varepsilon_{\mathrm{I5}}(L, \lambda t_{0,z}(L), \dots)$ increases slightly with $L$; for $t_{c,\min} < 14$, $\varepsilon_{\mathrm{I5}} > 550 \gg D_2$ so the intersection was never binding anyway, and $\lambda \ge 0.5, t_{c,\min} \ge 14$ makes $\frac{\mathrm{d}}{\mathrm{d}(\ln L)}[\frac{1}{4}\ln L + \frac{7}{2}\ln(\lambda t_{0,z}) - \lambda t_{0,z}] \le 0$ analytically airtight). Also add a 2-line proof that `E10_G`, `I01_G`, `E00` in `B_Sii_R21_iv` are strictly decreasing in $L$ for $L \ge L_1$.
3. **Repo hygiene**: Move `docs/task1_round19_20_cert (1).py` $\to$ `scripts/task1_round19_20_cert.py` and `docs/task1_round21_cert.py` $\to$ `scripts/task1_round21_cert.py`, and remove all `.py` files from `docs/` (`docs/` must contain zero Python scripts).

---

## 3. Priority 1 (Round 22 Main Target): Crush the `Part B2` Bottleneck to Drive $L_1^{\mathrm{R22}} \le 10^4$ (`[bound]`)

### 3.1 Diagnostic Bottleneck from Round 21
At $L_1^{\mathrm{R21}} = 1.000\times 10^8$, the positive budget breakdown is:
- `Part A = +0.064723` (2.4%)
- `Part B1 = +0.013167` (0.5%)
- **`Part B2 = +2.577629` (97.1% — THE SOLE BOTTLENECK!)**
- `Zone 1 = -2.876660`

### 3.2 Sub-task R22-1a: Sharpen `B_Sii` (Especially $|\mathcal{E}_{00}|$) & `Part B2` Geometry (`[bound]`)
Attack the 97.1% `Part B2` bottleneck along three concrete axes:
1. **Sharpen $|\mathcal{E}_{00}|$ beyond $O(\varepsilon^{4/7})$**:
   In Theorem L8b-R21, $|\mathcal{E}_{00}|$ still retains the Round 19 $O(\varepsilon^{4/7})$ exponent from splitting `E00_optD` and `E00_TermII` at $p_0 = c_0 \varepsilon^{4/7}/\Lambda_-$. Apply the same $w$-substitution / tighter disk-intersection convolution bound (or direct $(q_+, p_+)$ split keeping $(1-u)$) to improve $|\mathcal{E}_{00}|$ from $O(\varepsilon^{4/7})$ toward **$O(\varepsilon \ln(1/\varepsilon))$** (or a $5\times$–$10\times$ tighter explicit constant on the `Part B2` parameter range $v \sim 0.01$–$0.05$, $o = 1-u \sim 0.01$–$0.2$).
2. **Tighter `Part B2` geometry & $\Phi_{\mathrm{bl}}$ upper bound**:
   - On `Part B2`, replace the crude $24(u-v)^2 \le 24$ with the exact box upper bound $24(1 - o_a - v_a)^2$.
   - Replace the global ceiling $\Phi_{\mathrm{bl}} \le 2\theta_{\mathrm{bl}} = 1.627$ on boxes where $\pi_0, \rho$ are large with the exact elementary formula $\Phi_{\mathrm{bl}}(\pi_0, \rho)$ from Theorem L5 (or a tight $L$-monotone upper bound $\Phi_{\mathrm{bl}} \le 1 + O(e^{-X_{\mathrm{lo}}^2})$), since $\varphi_L \to 1$ in the upper half of `Part B2`!
   - Also check whether `C_E_lo` ($24(5+2\sqrt{3})v \approx 203.1 v$) and `C_E_hi` ($432 v$) can be tightened (our Round 21 audit already showed the exact max of $u I_{\mathrm{lo}}$ is $4\sqrt{3} \approx 6.928 < 8.464$, and $u I_{\mathrm{hi}}$ maxes at $6\sqrt{3} \approx 10.392 < 18$, cutting `C_E_hi` from $432 v$ to $250 v$ immediately!).
3. **Target for Theorem 4.12-R22**:
   - **Primary goal**: Certify $L^3\kappa_1(L) < 0$ for all $L \ge L_1^{\mathrm{R22}}$ in pure 45-digit `mpmath.iv` with **$L_1^{\mathrm{R22}} \le 1.000\times 10^5$** (a $\ge 10^3\times$ compression over Round 21).
   - **Stretch goal**: **$L_1^{\mathrm{R22}} \le 1.000\times 10^4$** (only 2.6 decades above Round 14's $25.0$!).

---

## 4. Priority 2 (Round 22 Stretch / Round 23 Main Target): Compact Bridge $[25.0, L_1^{\mathrm{R22}}]$ to Close Global $\kappa_1(L) < 0$ (`[open]`)

Once $L_1^{\mathrm{R22}}$ reaches $10^4$–$10^5$:
- Design and benchmark (or certify directly if $L_1^{\mathrm{R22}} \le 10^4$) the validated interval-quadrature bridge for $\kappa_1(L) < 0$ on $[25.0, L_1^{\mathrm{R22}}]$, using the exact 1D/2D representation of $\kappa_1(L)$ (or piecewise $L$-Lipschitz / monotonicity covering) so that **Global $\kappa_1(L) < 0$ for ALL $L \in (0, \infty)$** is completely closed!

---

## 5. Required Deliverables for Round 22

- `docs/round22_pure_math_proofs.md` (`cn_chars = 0`): Complete step-by-step proofs of Priority 0 fixes, sharpened Theorem L8b-R22, and Theorem 4.12-R22 (plus compact bridge design/proof if reached), with strict epistemic tags.
- `scripts/task1_round22_cert.py` (in `scripts/`, NOT `docs/`): Self-contained 45-digit `mpmath.iv` certification script with:
  - Verification of the Priority 0 $\mu_2^*(s)$ identity and tightened `tc_min >= 14 and fac_rc^2 >= 0.5` guard,
  - 50,000-sample stress tests + direct 2D integral checks of all new Theorem L8b-R22 inequalities,
  - Official 45-digit `mpmath.iv` certificate for Theorem 4.12-R22 ($L_1^{\mathrm{R22}} \le 10^5$, stretch $\le 10^4$).

---

## 6. Downstream Open Tasks (Post-Global $\kappa_1(L) < 0$)

- **Task P2 (Explicit $K(L, 1) > 0$ Bracket, `[open]`)**: Prove explicit $L$-dependent lower bound on $K(L, 1)$ across the full regime.
- **Task P3 (Spacelike $k=2$ Exact Prefactor $c_2$, `[open]`)**: Derive the exact analytic prefactor $c_2$ for the spacelike $k=2$ fluctuation term.
- **Task P4 (Curved 4D $V_2$ Lower Bound & CLT, `[open]`)**: Extend the flat-space variance lower bound and CLT framework to curved 4D Alexandrov intervals.
