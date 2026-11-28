# Round 20 Pure-Mathematics Task Brief (Post-Round 19 Audit)

> **Purpose**: Self-contained mathematical specification for Round 20 in `D:\cst_bdg_fluctuations_lambda`, incorporating all findings from the adversarial audit of Round 19 (`docs/round19_pure_math_proofs.md`, `docs/r19_certify_all.py`).
> **Epistemic discipline**: Every result must carry `[exact]`, `[bound]`, `[conditional]`, `[diagnostic]`, or `[open]`. All computer-assisted bounds must use strictly certified 45-digit `mpmath.iv` outward rounding (no hardcoded fudge tolerances or unverified constants) plus 50,000-sample stress tests of every intermediate inequality. All `docs/` files must be strictly English + LaTeX (`cn_chars = 0`), and all Python scripts must live in `scripts/` (not `docs/`).

---

## 1. Round 19 Audit Verdict (Baseline Entering Round 20)

| Round 19 Item | Audit Verdict | Details |
|---|---|---|
| **Theorem I1** ($V_{\text{3-cone}}(a,b)$) | **VERIFIED `[exact]`** | Exact SymPy proof + 4D MC ($4\times 10^5$ samples, $|z| \le 0.59$ across 4 points). |
| **Theorem I2** (Zero $\tau^4$ remainder for Pieces A, B, C) | **VERIFIED `[exact]`** | Causal transitivity ($a \prec 0 \prec w_+ - z$) makes $a \prec q_+ - z$ redundant in Piece B; SymPy pole cancellation confirmed. Major breakthrough! |
| **Theorem I3** (Diamond-center $E(\tau; \frac{1}{2}, \frac{1}{2})$) | **REFUTED (BUG)** | Falsely claims $S_1 \cap S_2 = \emptyset$ on $a \in (\frac{1}{2}, 1)$. In fact $(a - \frac{1}{2})(b - \frac{1}{2}) < \frac{1}{4}$ whenever $a \in (\frac{1}{2},\; \frac{1-\sqrt{1-4\tau^2}}{4\tau^2})$ (width $\sim \frac{1}{2}\tau^2$ for every $\tau \in (0, \frac{1}{2})$). At $(a,b)=(0.55,2.0)$ ($\tau=0.477$), $P(S_1\cap S_2)=0.0589$ and $2V_{\text{3-cone}}-1=-0.0195 < 0$. Direct 4D MC of $\varphi_L(\frac{1}{2},\frac{1}{2})$ rejects Theorem I3 at $+24.4\sigma$ ($L=10$) and $-31.6\sigma$ ($L=25$). Must be fixed/retracted. |
| **Theorem L8b-R19** ($\mathcal{B}_{\mathrm{Sii}}^{\mathrm{R19}}$) | **CONDITIONAL (NEEDS AUDIT)** | Eliminates $v^3\sqrt{L}$ and $\sqrt{v}$ cleanly, but §4 omits step-by-step proofs of lines 156–183 of `r19_certify_all.py`, has zero stress tests, and uses uncertified `iv_erfc` (`mp.erfc +/- 1e-50`) / `mp` root checks. |
| **Theorem 4.12-R19** ($L_1 = 6.800\times 10^{17}$) | **CONDITIONAL (3 FIXES)** | `Phi_bl_lower_iv` and measure/interior algebra are exact, and `U_hi = -0.04319 < 0` still holds at $6.8\times 10^{17}$ with true `K_pt = 43071.83`. Must fix: (1) `K_pt = 43070` $\to$ `43071.83`, (2) hardcoded `1e-40` $\to$ explicit `eps_tail + 2 exp(-L v_sp^4)`, (3) prove $L$-monotonicity of `Phi_bl_lower_iv` at $s_b = 1$, and (4) move script to `scripts/`. |

---

## 2. Round 20 Pure-Mathematics Tasks (Ordered by Priority)

### Task R20-0 (Mandatory Cleanup — Close All Round 19 Audit Gaps)

1. **Fix Theorem I3 (Exact Center Density with $S_1 \cap S_2$ Overlap)**:
   - Compute the exact 4-cone overlap volume $V_{\text{overlap}}(a, b) := \mathrm{vol}(S_1 \cap S_2)/\tau^4$ on $a \in \big(\frac{1}{2},\; a_{\mathrm{crit}}(\tau)\big)$ where $a_{\mathrm{crit}}(\tau) := \frac{1 - \sqrt{1-4\tau^2}}{4\tau^2} = \frac{1}{2} + \frac{1}{2}\tau^2 + O(\tau^4)$ at $c_0 = (\frac{1}{2}, \frac{1}{2})$.
   - Determine the true leading power-law correction to $E(\tau; \frac{1}{2}, \frac{1}{2})$ (its exact $\tau^4$ coefficient, if nonzero, or exact asymptotic order) and verify against direct 4D MC of $\varphi_L(\frac{1}{2}, \frac{1}{2})$ at $L = 10, 25, 50, 100$ (must match within $< 3\sigma$!).
2. **Harden Theorem L8b-R19 & Theorem 4.12-R19 to Publication-Grade Rigor**:
   - Provide complete line-by-line proofs for every term in `B_Sii_R19_iv` (`I01_Gc_lo/hi`, `I01_G_lo/hi`, `E10_strip/G/Gc`, `E00_strip/optD/TermI/TermII`, `c_max34`, `C_Mhalf_32 <= 0.1 M0 + 0.3 M1`) and add a 50,000-sample numerical stress test confirming every intermediate inequality (`max_ratio <= 1.0 + 1e-11`) plus direct numerical checks of `|I01 - I11| <= I01_tot`, `|E10| <= E10_tot`, `|E00| <= E00_tot`.
   - Replace `iv_erfc` and `certify_zero` with strictly outward-rounded `mpmath.iv` primitives (Taylor + Mills' ratio brackets, `iv`-verified sign changes); fix `K_pt = 43071.83`; compute `eps_tail + 2 exp(-L v_sp^4)` explicitly in `mpmath.iv`; prove $L$-monotonicity of every box bound including $j = n_u - 1$; and place the clean script in `scripts/task1_round19_20_cert.py`.

---

### Task R20-1 (Critical Main Target — Interior Piece D & $O(L^{-1}/\delta^4)$ Pointwise Rate)

With **Theorem I2** closing Pieces A, B, and C completely (zero power-law error on $(0, \tau_*(c))$), **Piece D is now the sole remaining source of the $K_{\mathrm{pt}} = 4.307\times 10^4$ bottleneck** keeping $L_1$ at $6.800\times 10^{17}$.

**Mathematical Objective**:
1. Analyze Piece D ($\eta_1 \ge R_-$, $\eta_2 \ge R_+$) for general $c = (u, v) \in \mathcal{T}$ and $\tau \in (0, \tau_*(c))$, decomposing
   $$V_D(\tau\hat{u}; c)/\tau^4 = V_{\text{3-cone}}(a_1, b_1) + V_{\text{3-cone}}(a_2, b_2) - 1 + V_{\text{overlap}}(a_1, b_1; a_2, b_2).$$
2. Show that the $V_{\text{3-cone}}(a_1, b_1) + V_{\text{3-cone}}(a_2, b_2) - 1$ part cancels its $\tau$-poles (or evaluate its $\tau^4$ remainder explicitly), and bound the nonnegative 4-cone overlap $V_{\text{overlap}} = \mathrm{vol}(S_1 \cap S_2)/\tau^4$ explicitly on its exact support $\{S_1 \cap S_2 \neq \emptyset\}$.
3. Exploit the exact vanishing Mellin moments $M(\frac{1}{2}) = M(1) = M(\frac{3}{2}) = 0$ and $M(2) = -2$ of $H_0'(t)$ to upgrade the interior pointwise error bound from Round 13's $O(L^{-1/2}/\delta^2)$ to the **true $O(L^{-1}/\delta^4)$ rate**:
   $$\big|\varphi_L(c) - 1\big| \;\le\; \frac{K_4}{\delta(c)^4\,L} + \varepsilon_{\mathrm{tail}}(L) \qquad (\text{or } \frac{K_4'}{V_-(c)\,L} + \varepsilon_{\mathrm{tail}}(L))$$
   with an explicit 45-digit `mpmath.iv`-certified constant $K_4$ (verified against 50,000-sample stress tests and direct MC at $\delta = 0.5, 0.1, 0.02$).
4. **Target $L_1$ Compression**: Couple the new $O(L^{-1}/\delta^4)$ interior bound with hardened Theorem L8b-R19 (and, if helpful, sharpen $\mathcal{E}_{00}$ from $\varepsilon^{4/7}$ to $\varepsilon\ln L$) to compress the certified semi-infinite negative tail from $L_1 = 6.800\times 10^{17}$ down to:
   - **Minimum milestone**: $L_1 \le 10^{10}$ (another $10^7\times$ compression),
   - **Target milestone**: $L_1 \le 10^6$ (or $L_1 \le 10^4$, bringing $[25, L_1]$ into direct reach of Sub-problem (S-iii) compact certification!).

---

### Task R20-2 (Secondary / Downstream Open Tasks — Unchanged)

- **P1b (Sub-problem (S-iii))**: Once $L_1 \le 10^4$, certify $\kappa_1(L) < 0$ (or Lemma S via Prop. L4) on $[25.0, L_1]$ in 45-digit `mpmath.iv` to complete unconditional global $\kappa_1(L) < 0$ on $(0, \infty)$.
- **P2**: Explicit finite-$L$ positive bracket $K(L, 1) > 0$ at one $L \in (2.441, 100]$.
- **P3**: Existence and tight rigorous evaluation of spacelike $k=2$ prefactor $c_2 \approx 0.530$.
- **P4 (Paper B)**: Non-perturbative curved 4D $V_2$ lower bound and 4D BDG Stein–Malliavin CLT.
