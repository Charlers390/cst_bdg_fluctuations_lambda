# Remaining Pure Mathematics Tasks (Post-Round 20 Audit)

**Repository**: `D:\cst_bdg_fluctuations_lambda`  
**Status Date**: Round 20 Audit Complete  
**Formatting Invariant**: All files in `docs/` and `paper/` MUST be strictly English + LaTeX (`cn_chars = 0`). All Python certification/verification scripts MUST be placed in `scripts/` (never `docs/`). Every theorem/claim MUST carry an explicit epistemic tag: `[exact]`, `[bound]`, `[conditional]`, `[diagnostic]`, or `[open]`.

---

## 1. Verified Baseline After Round 20

| Component | Status | Reference |
|---|---|---|
| Compact interval $(0, 25.0]$: $\kappa_1(L) < 0$ | `[bound]` (certified) | `scripts/task1_round14_kappa1_past_25.py` |
| Lemma S Sub-problem (S-i): global $\Phi_{\mathrm{bl}}$ upper bound | `[exact]` / `[bound]` (closed) | Theorems L5–L7, `scripts/task1_round17_lemma_s_cert.py` |
| Lemma S Sub-problem (S-ii): explicit $O(\varepsilon^{4/7})$ transition bound | `[bound]` (hardened, 45-digit `mpmath.iv`) | Theorem L8b-R19, `docs/round20_pure_math_proofs.md` |
| Semi-infinite tail $L \ge 6.800\times 10^{17}$: $L^3\kappa_1(L) \le -0.043178 < 0$ | `[bound]` (45-digit `mpmath.iv`; minor 2-line tail hygiene pending) | Theorem 4.12-R20, `docs/round20_pure_math_proofs.md` |
| Exact 3-cone volume $V_{\text{3-cone}}(a,b)$ & Pieces A/B/C zero $\tau^4$ remainder | `[exact]` (verified) | Theorems I1–I2 |
| Exact center overlap $V_{\text{overlap}}(a,b)$ & full center density $E_{\text{low}}, E_{\text{mid}}, E_{\text{high}}$ on $(0, 1]$ | `[exact]` (verified symbolically + 500k 4D MC, $|z| \le 0.90\sigma$) | Fixed Theorem I3 |
| Exact off-center Piece D non-overlap collapse $E = I_- + I_+ + \mathrm{Vol}_{\mathrm{balls}} + E_{\text{overlap}}$ on $(0, \sqrt{uv})$ | `[exact]` (verified symbolically; zero $\tau^4$ remainder from $I_- + I_+ + \mathrm{Vol}_{\mathrm{balls}}$) | Theorem I4 |
| **Remaining global gap for Task 1 ($\kappa_1(L) < 0$ on $(0, \infty)$)** | `[open]` | **$(25.0,\; 6.800\times 10^{17})$** |

---

## 2. Priority 0: Quick Hygiene Cleanup (5 minutes)

Before starting Round 21 main proofs, close two minor hygiene items from the Round 20 audit:

1. **Move script to `scripts/`**: Move `docs/task1_round19_20_cert.py` to `scripts/task1_round19_20_cert.py` (and remove the `docs/` copy) so all references in `docs/round20_pure_math_proofs.md` match the actual path.
2. **Make every exponential tail explicit in `certify_semi_infinite_tail_R20`**:
   In `docs/task1_round19_20_cert.py` (line 464), `eps_tail_explicit = 8 * iv.exp(-(K_pt**2))` explicitly bounds the $w(c) - 2$ tail on $[v_{\mathrm{neg}}, \frac{1}{2}]$, but omits:
   - the Round 13 Theorem 4.11 high-$t$ cutoff tail $\varepsilon_{\mathrm{tail}}(L_1) \sim e^{-(\alpha/6)^4} \approx 3.90\times 10^{-3067}$ (at $\alpha = 55$), and
   - the $[v_{\mathrm{sp}}, v_{\mathrm{neg}}]$ $w(c) - 2$ tail $2 e^{-\alpha^4} \approx 2.28\times 10^{-3974066}$.
   Add both explicit `mpmath.iv` upper bounds to `eps_tail_explicit` (they do not change `-0.043178` to 3,000+ digits, and make Theorem 4.12-R20 100% self-contained).

---

## 3. Priority 1 (Round 21 Main Target): Bound Off-Center $E_{\text{overlap}}(\tau; c)$ & Compress $L_1$

### 3.1 Mathematical Setup (Directly from Theorem I4)
For any $c = (u, v) \in \mathcal{T} = \{0 < v \le u \le 1 - v\}$ and $\tau \in (0, \sqrt{uv})$, Theorem I4 proves:
$$E(\tau; c) = I_-(\tau; u, v) + I_+(\tau; u, v) + \mathrm{Vol}_{\mathrm{balls}}(\tau; u, v) + E_{\text{overlap}}(\tau; c),$$
where $I_- + I_+ + \mathrm{Vol}_{\mathrm{balls}}$ is an exact Laurent polynomial $c_{-2}(u,v)\tau^{-2} + 48\ln\tau + c_0(u,v) + c_2(u,v)\tau^2$ with **identically zero** $\tau^4, \tau^6, \dots$ remainder.

Because the Mellin transform of $k_{\mathrm{eff}}(t) = 1 - 12t^2 + 24t^3 - 10t^4$ satisfies
$$M\!\left(\tfrac{1}{2}\right) = M(1) = M\!\left(\tfrac{3}{2}\right) = 0, \qquad M'(1) = -\tfrac{1}{12} \text{ (giving } 1\text{)}, \qquad M(2) = -2,$$
the $\tau^{-2}, \ln\tau, \tau^0, \tau^2$ terms of $I_- + I_+ + \mathrm{Vol}_{\mathrm{balls}}$ integrate to $1 + O(e^{-L (uv)^2})$ on $(0, \sqrt{uv})$. Therefore, **the sole possible source of power-law error in $\varphi_L(c) - 1$** is:
$$\Delta_{\mathrm{ov}}(L; c) := \int_0^{\sqrt{uv}} E_{\text{overlap}}(\tau; c)\,L\tau^3 k_{\mathrm{eff}}(L\tau^4)\,\mathrm{d}\tau,$$
plus the exponentially small tail on $[\sqrt{uv}, 1]$ (where $|E(\tau; c)| \le E_{\max}(\tau)$ and $|k_{\mathrm{eff}}(L\tau^4)| \le C_k (L\tau^4)^4 e^{-L\tau^4}$).

### 3.2 Sub-task R21-1a: Explicit Bound on Off-Center $E_{\text{overlap}}(\tau; c)$ (`[bound]` or `[exact]`)
Deliver **Theorem I5**:
1. **Pointwise bound on $V_{\text{overlap}}(\tau\hat{u}; c)$ for general $c = (u, v) \in \mathcal{T}$**:
   - On $D(\tau) = B_{R_0}(\hat{e}_t) \setminus (B_{R_-}(\hat{w}_-) \cup B_{R_+}(\hat{w}_+))$, characterize the support of $V_{\text{overlap}}(\tau\hat{u}; c) > 0$ in terms of $(a_1, b_1, a_2, b_2)$ and the tilt angle $\psi$ between the two 3-cone axes $\hat{w}_-, \hat{w}_+$.
   - Derive an elementary, strictly proved upper bound (or exact formula) for $V_{\text{overlap}}(\tau\hat{u}; c)$ on $D(\tau)$.
2. **Integrated bound on $E_{\text{overlap}}(\tau; c)$ for $\tau \in (0, \sqrt{uv})$**:
   - **Target A (Minimum viable breakthrough)**: Prove an explicit bound
     $$0 \le E_{\text{overlap}}(\tau; c) \le C_{\mathrm{ov}}(u, v)\,\tau^2 \qquad \forall\,\tau \in (0, \sqrt{uv})$$
     with an explicit closed-form $C_{\mathrm{ov}}(u, v)$ (e.g., $C_{\mathrm{ov}}(u, v) = C_0 / (u v)$ or $C_0 / v^2$ with a small numerical constant $C_0 \sim O(10)$), yielding an immediate **$O(L^{-1/2})$** interior pointwise bound with constant orders of magnitude smaller than Round 13's $K_{\mathrm{pt}} = 43071.83$!
   - **Target B (Strong / $O(L^{-1})$ breakthrough)**: Decompose $E_{\text{overlap}}(\tau; c) = C_2(u, v)\tau^2 + R_{\mathrm{ov}}(\tau; c)$ with $|R_{\mathrm{ov}}(\tau; c)| \le C_4(u, v)\tau^4$ on $(0, \sqrt{uv})$. Since $M(\frac{3}{2}) = 0$, the $C_2(u, v)\tau^2$ term cancels identically (up to $O(e^{-L(uv)^2})$), upgrading the interior pointwise error to **$O(L^{-1})$**:
     $$|\varphi_L(c) - 1| \le \frac{K_{\mathrm{pt}}^{(2)}(u, v)}{L} + \varepsilon_{\mathrm{cut}}(L; u, v).$$
3. **Mandatory Adversarial Verification**:
   - Verify the pointwise $V_{\text{overlap}}(\tau\hat{u}; c)$ formula/bound AND the integrated $E_{\text{overlap}}(\tau; c)$ bound against **direct 4D Monte Carlo** at at least **4 off-center points** in $\mathcal{T}$ (e.g., $(u, v) \in \{(0.6, 0.25),\; (0.7, 0.15),\; (0.5, 0.10),\; (0.35, 0.20)\}$) and multiple $\tau \in (0, \sqrt{uv})$.
   - Verify the resulting $|\varphi_L(c) - 1|$ bound against direct 4D MC of $\varphi_L(c)$ at off-center points for $L \in \{100, 1000\}$.

### 3.3 Sub-task R21-1b: New Certified Threshold $L_1^{\mathrm{R21}}$ (`[bound]`)
1. Combine **Theorem I5** (interior pointwise error) with **Hardened Theorem L8b-R19** (transition zone) in a pure 45-digit `mpmath.iv` certification script `scripts/task1_round21_cert.py`.
2. **Optional bottleneck check**: Once $K_{\mathrm{pt}}$ drops by $10^3\times$–$10^4\times$ (or upgrades to $O(L^{-1})$), check whether the new bottleneck on $L_1$ is `int_trans_pos` (specifically the $O(\varepsilon^{4/7})$ term `E00_optD + E00_TermII` in Theorem L8b-R19).
   - If `E00` becomes the bottleneck, sharpen $\mathcal{E}_{00}$ (e.g., tighter exponent or direct split) to compress $L_1$ further.
3. **Target**:
   - **Primary goal**: Certify $L^3\kappa_1(L) < 0$ for all $L \ge L_1^{\mathrm{R21}}$ with **$L_1^{\mathrm{R21}} \le 10^8$** (a $\ge 10^9\times$ compression over Round 20's $6.800\times 10^{17}$).
   - **Stretch goal**: **$L_1^{\mathrm{R21}} \le 10^4$** (making the remaining compact bridge $[25.0, L_1^{\mathrm{R21}}]$ directly certifiable by interval arithmetic in a single subsequent round!).

### 3.4 Required Deliverables for Round 21
- `docs/round21_pure_math_proofs.md` (`cn_chars = 0`): Complete step-by-step proofs of Theorem I5 and Theorem 4.12-R21, with all epistemic tags and explicit tail bounds.
- `scripts/task1_round21_cert.py` (in `scripts/`, NOT `docs/`): Self-contained script containing:
  - Symbolic + 4D MC verification of Theorem I5 at $\ge 4$ off-center $(u, v)$ points,
  - Stress tests of all new intermediate inequalities,
  - Pure 45-digit `mpmath.iv` certificate for Theorem 4.12-R21 with **all** exponential tails explicitly bounded in `mpmath.iv`.

---

## 4. Downstream Open Tasks (Post-$L_1$ Compression)

- **Task P1b (Compact Bridge $[25.0, L_1^{\mathrm{R21}}]$, `[open]`)**: Once $L_1$ is compressed to a tractable range ($\le 10^4$–$10^6$), certify $\kappa_1(L) < 0$ on $[25.0, L_1^{\mathrm{R21}}]$ via validated quadrature / interval arithmetic to close **Global $\kappa_1(L) < 0$ on $(0, \infty)$**.
- **Task P2 (Explicit $K(L, 1) > 0$ Bracket, `[open]`)**: Prove explicit $L$-dependent lower bound on $K(L, 1)$ across the full regime.
- **Task P3 (Spacelike $k=2$ Exact Prefactor $c_2$, `[open]`)**: Derive the exact analytic prefactor $c_2$ for the spacelike $k=2$ fluctuation term.
- **Task P4 (Curved 4D $V_2$ Lower Bound & CLT, `[open]`)**: Extend the flat-space variance lower bound and CLT framework to curved 4D Alexandrov intervals.
