# Track A — Remaining Pure-Mathematics Task Brief (Round 25)

## 0. Current Verified Baseline (Post-Round 24 Audit)

Round 24 (`docs/round24_pure_math_proofs.md` and `docs/task1_round24_cert.py`) passed full independent audit with zero mathematical, sign, or rounding errors:
- **Priority 0 restored**: The exact `+1*ln(L/L_1)` slope in `eps_I5_R22` is restored across all proofs and code (`t_0z >= 20.4`: all four derivative guards strictly `< 0`).
- **Lemma S1-R24 (`[exact]`)**: Exact sign decomposition $\varphi_L = \Phi_{\mathrm{bl}} + \mathcal{E}_{00} + \mathcal{E}_{10} - (I_{01} - I_{11})$, verified to `1.73e-13` against direct 5D $T_2$ quadrature.
- **Theorem L8b-R24 & Theorem 4.12-R24 (`[bound]`)**: Exact antiderivative tail tables $(N_{0,\mathrm{ex}}^\pm, M_{0,\mathrm{ex}}, J_{1,\mathrm{ex}})$ + asymmetric $(D_{\mathrm{lo}}, D_{\mathrm{hi}})$ bounds + 5-shell Zone 1 harvest compress the semi-infinite tail by `1.60x` to:
  $$
  L^3 \kappa_1(L) \le -0.0832652278808292 < 0 \quad \text{for ALL } L \ge L_1^{\mathrm{R24}} = 1.500\times 10^6.
  $$
- **Current global status of Task 1 ($\kappa_1(L) < 0$ on $(0, \infty)$)**:
  - Compact low-$L$ interval $(0,\; 25.0]$: certified (`scripts/task1_round14_kappa1_past_25.py`).
  - Semi-infinite tail $[1.500\times 10^6,\; \infty)$: certified (`docs/task1_round24_cert.py`).
  - Remaining compact gap: $(25.0,\; 1.500\times 10^6)$ (`4.78` decades).

### Why Round 24 Hit a Structural Floor at $L \approx 1.48\times 10^6$

Round 24's diagnostic check revealed the exact bottleneck:
- At `(u=0.95, v=0.04, L=1e6)`, the exact signed remainder is `e00 + e10 = -0.0039`, whereas the pointwise asymmetric envelopes give `-D_lo = -4.727` and `+D_hi = +4.812` — an overestimation factor of **$> 1000\times$**!
- Because `B_Sii_2D_onesided_iv64` bounds $\mathcal{E}_{00}$ and $\mathcal{E}_{10}$ **separately** (taking $T_3^\pm$ inside each integral before adding them), it CANNOT capture the $> 1000\times$ cancellation.
- **Do NOT spend Round 25 refining separate $|\mathcal{E}_{00}|$ and $|\mathcal{E}_{10}|$ bounds or adding more Zone 1 shells** — that approach is already saturated at $L \approx 1.48\times 10^6$.

---

## 1. Round 25 Objectives (Strict Priority Order)

### Priority 1 (Mandatory 5-Second Diagnostic): Decompose the $1000\times$ Cancellation

Before deriving the new bound, run a targeted diagnostic on `(u, v, L) in {(0.95, 0.04, 1e6), (0.93, 0.05, 5e5), (0.90, 0.08, 2e5), (0.85, 0.10, 1e5)}` that prints:
1. `e00` alone vs `e10` alone vs `e00 + e10`, split by **Region 1 ($x \le 1$)** and **Region 2 ($x > 1$)**;
2. The unsigned integrals $\int |e_{00}(q_+, p_+)|$ and $\int |e_{10}(q_+, p_+)|$ vs $\int |e_{00}(q_+, p_+) + e_{10}(q_+, p_+)|$;
3. The contribution of `I_01 - I_11` vs `e00 + e10` in the same boxes.

This immediately identifies how much of the $1000\times$ cancellation comes from:
- **(A) Pointwise inter-term cancellation** between $e_{00}(q_+, p_+)$ and $e_{10}(q_+, p_+)$ at fixed $(q_+, p_+)$;
- **(B) Intra-integral sign oscillation** of $T_3(y)$ over $(t, \theta)$ at fixed $(q_+, p_+)$;
- **(C) Outer $(q_+, p_+)$ sign oscillation** of $e_{00} + e_{10}$.

### Priority 2 (Core Mathematical Breakthrough): Joint Cancellation Bound for $\mathcal{E}_{00} + \mathcal{E}_{10}$

Construct a **rigorously certified (`[exact]` + `[bound]`) joint bound** on $\mathcal{E}_{00} + \mathcal{E}_{10}$ (and, if needed, $I_{01} - I_{11}$) that exploits the dominant cancellation mechanism identified in Priority 1. Two concrete mathematical routes to pursue (use whichever gives the largest compression, or combine both):

- **Route 2A — Joint $(t, \theta)$ Difference Identity for $\mathcal{E}_{00} + \mathcal{E}_{10}$**:
  Recall from Lemma S1-R24 that:
  - $d_{00} + d_{10} = \frac{576 L}{\pi P^2} \int_0^{R_1} r_1\,\mathrm{d}r_1 \int_0^{R_2} r_2\,\mathrm{d}r_2 \int_0^\pi \mathrm{d}\phi \, \bigl[T_2(\sqrt{L}\,x_{00}) - T_2(\sqrt{L}\,(x_{00} + P v t))\bigr]$, with $t = 1 - r_1^2/R_1^2$.
  - Equivalently, in the $(t, \theta)$ representation after 1-step IBP, $\mathcal{E}_{00}$ is the $t=0$ boundary of the $T_3$ integral while $\mathcal{E}_{10}$ integrates $T_3(y(t,\theta) + \lambda_- P t)$ over $t \in [0, 1]$.
  - By applying a **second exact IBP in $t$** (using $T_4'(z) = -T_3(z)$) or pairing $T_3(y(t,\theta) + \lambda_- P t) - T_3(y(0,\theta))$ on the $t \in [0, t_*]$ boundary layer before taking absolute values, cancel the $O(1)$ leading term of $\mathcal{E}_{00} + \mathcal{E}_{10}$ algebraically!
  - Similarly, for $I_{01} - I_{11}$, exploit the exact difference $T_2(\sqrt{L} x_{01}) - T_2(\sqrt{L}(x_{01} + P v t))$ rather than bounding $|I_{01}| + |I_{11}|$ separately whenever `f_I01` becomes the next bottleneck.

- **Route 2B — Rigorous Outward-Rounded Signed Interval Quadrature of $(e_{00} + e_{10})(s, x)$**:
  - For the critical moderate-$\lambda$ boxes in Part B2 (and Part A) where `B_Sii_2D_onesided_iv64` is too loose, evaluate the **signed** $(q_+, p_+)$ integral (or $(s, x)$ integral) of $e_{00} + e_{10}$ directly using outward-rounded `Interval64` (cross-verified against 45-digit `mpmath.iv`), keeping the sign of $T_3(y)$ intact!
  - Note: Even a coarse 2D/3D interval subdivision in $(s, x, \theta)$ over the small set of active Part B2 boxes (only ~600–900 boxes survive the Theorem I5 filter!) can immediately recover a $20\times$–$100\times$ cancellation factor without losing monotonicity in $L$.
  - **CRITICAL MONOTONICITY REQUIREMENT**: Whatever bound is used for the semi-infinite tail $[L_1^{\mathrm{R25}}, \infty)$, every box upper bound MUST be proved **monotonically non-increasing in $L$ for all $L \ge L_1^{\mathrm{R25}}$** (just like `B_Sii_2D_onesided_iv64` and `eps_I5_R22`). Any term that is NOT monotone in $L$ can only be used on a **compact $L$-slab** $[L_a, L_b]$ (see Priority 3).

### Priority 3 (Target Milestone & Compact-Bridge Assessment)

1. **Semi-infinite tail target**: Certify
   $$
   L^3 \kappa_1(L) < 0 \quad \text{for ALL } L \ge L_1^{\mathrm{R25}}
   $$
   with **$L_1^{\mathrm{R25}} \le 2.50\times 10^5$** (stretch target: **$\le 1.00\times 10^5$**, cutting the remaining gap below `4.0` decades!).
2. **Compact-bridge feasibility diagnostic (`[diagnostic]`)**:
   - Report the exact `Part A / Part B1 / Part B2 / Zone 1` breakdown at $L_1^{\mathrm{R25}}$ and at $L = 10^5, 10^4, 10^3$.
   - Estimate how many compact $L$-slabs $[L_a, L_b]$ would be needed to bridge from $L_1^{\mathrm{R25}}$ down to $L = 25.0$ if Round 26 uses a vectorized compact-slab solver.

---

## 2. Hard Invariants & Verification Requirements

1. **Zero regressions on Round 24 invariants**:
   - Preserve the exact `+1*ln(L/L_1)` slope in `eps_I5_R22` and verify all four monotonicity derivative guards `< 0`.
   - Preserve the `tc_min >= 14` and `fac^2 >= 0.5` monotonicity guards for Theorem I5 in Part A, Part B1, and Part B2.
   - Cross-verify any `Interval64` vectorized routine against 45-digit `mpmath.iv` on at least 10 representative boxes with strict outward enclosure (`iv_upper <= iv64_upper`).
   - Verify any new exact identity (`[exact]`) against direct 5D $T_2$ quadrature to `< 1e-10`.
2. **File naming & strict isolation** (do NOT touch any `parallel_p4_*` files):
   - Proofs & report: `docs/round25_pure_math_proofs.md` (**strictly English + LaTeX, `cn_chars = 0`**).
   - Certification script: `scripts/task1_round25_cert.py` (self-contained, deterministic, total runtime $\le 3$ minutes).
3. **Epistemic discipline**: Tag every theorem, lemma, bound, and diagnostic clearly with `[exact]`, `[bound]`, `[diagnostic]`, or `[open]`. Zero unproved heuristics or hardcoded fudge tolerances.
