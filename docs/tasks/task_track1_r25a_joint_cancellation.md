# Track 1 (Task A1) — High-$L$ Joint Cancellation & Analytical Tail Compression (Round 25A)

## 0. Verified Baseline & Strategic Goal

From Round 24 (`docs/round24_pure_math_proofs.md` and `scripts/task1_round24_cert.py`, fully audited with zero errors):
- Semi-infinite tail certified: $L^3 \kappa_1(L) \le -0.0832652278808291 < 0$ for all $L \ge L_1^{\mathrm{R24}} = 1.500\times 10^6$.
- Remaining compact gap: $(25.0,\; 1.500\times 10^6)$ (`4.78` decades).
- **Root cause of the $L \approx 1.48\times 10^6$ floor**: At `(u=0.95, v=0.04, L=1e6)`, the exact signed remainder is `e00 + e10 = -0.0039`, whereas separate pointwise envelopes give `-D_lo = -4.727` and `+D_hi = +4.812` — a **$> 1000\times$ cancellation** that separate bounds on $\mathcal{E}_{00}$ and $\mathcal{E}_{10}$ can NEVER capture.

**Track 1 Mission (Doubled Scope)**: Break through the $1.48\times 10^6$ analytical floor by proving **exact joint cancellation identities** for $\mathcal{E}_{00} + \mathcal{E}_{10}$ and $I_{01} - I_{11}$, and push the certified semi-infinite tail threshold to **$L_1^{\mathrm{R25A}} \le 1.00\times 10^5$** (stretch target: **$\le 3.00\times 10^4$**, cutting the remaining gap below `3.5` decades!).

---

## 1. Detailed Work Packages (Strict Priority Order)

### Work Package 1 (Mandatory Diagnostic): Exact Anatomy of the $1000\times$ Cancellation

Write a high-precision diagnostic routine evaluated at `(u, v, L) in {(0.95, 0.04, 1e6), (0.93, 0.05, 5e5), (0.90, 0.08, 2e5), (0.85, 0.10, 1e5), (0.80, 0.12, 5e4)}` that reports:
1. `e00` alone, `e10` alone, and `e00 + e10`, split cleanly into **Region 1 ($x \le 1$)** and **Region 2 ($x > 1$)**;
2. The unsigned integrals $\int |e_{00}(q_+, p_+)|$, $\int |e_{10}(q_+, p_+)|$, and $\int |e_{00}(q_+, p_+) + e_{10}(q_+, p_+)|$ vs $|\int (e_{00} + e_{10})|$;
3. The exact signed value of $I_{01} - I_{11}$ vs Round 24's separate bound `f_I01` in the same boxes;
4. A clear quantitative breakdown of how much of the $1000\times$ cancellation comes from: (a) pointwise $(q_+, p_+)$ cancellation between $e_{00}$ and $e_{10}$; (b) intra-integral $(t, \theta)$ sign oscillation of $T_3(y)$; (c) outer $(q_+, p_+)$ sign oscillation.

### Work Package 2 (Core Theorem 1 — `[exact]` + `[bound]`): Joint Cancellation Bound for $\mathcal{E}_{00} + \mathcal{E}_{10}$

Using the findings of Work Package 1, derive and prove a **joint** bound on $\mathcal{E}_{00} + \mathcal{E}_{10}$ that captures the dominant cancellation algebraically before taking absolute values:
- **Route A (Exact 2nd-Step IBP / Boundary-Layer Pairing in $t$)**:
  - In the $(t, \theta)$ representation (Lemma S1-R24), $\mathcal{E}_{00}$ is the $t = 0$ boundary term $-\frac{144}{\pi P^2}\int w(\theta) T_3(y(0,\theta))\,\mathrm{d}\theta$, while $\mathcal{E}_{10}$ integrates $T_3(y(t,\theta) + \lambda_- P t)$ over $t \in [0, 1]$.
  - Perform an exact integration by parts in $t$ (using $T_4'(z) = -T_3(z)$) or split $t \in [0, t_*] \cup [t_*, 1]$ and pair $T_3(y(t,\theta) + \lambda_- P t) - T_3(y(0,\theta))$ via the Fundamental Theorem of Calculus, cancelling the leading $O(1)$ term of $\mathcal{E}_{00} + \mathcal{E}_{10}$ in Region 2 ($x > 1$) and Region 1 ($x \le 1$).
- **Route B (Direct Joint $T_2$ Difference in $(r_1, r_2, \phi)$)**:
  - Recall $d_{00} + d_{10} = \frac{576 L}{\pi P^2} \int_0^{R_1} r_1\,\mathrm{d}r_1 \int_0^{R_2} r_2\,\mathrm{d}r_2 \int_0^\pi \mathrm{d}\phi \, [T_2(\sqrt{L} x_{00}) - T_2(\sqrt{L}(x_{00} + P v t))]$.
  - Derive a sharper joint bound in regions where $P v t$ is small relative to $x_{00}$ (using $T_2(a) - T_2(a + \delta) = \int_a^{a+\delta} (-T_2'(\tau))\,\mathrm{d}\tau$ and exact envelope tables for $|T_2'|$).
- **Mandatory verification**: Verify every new `[exact]` identity against direct 5D $T_2$ quadrature to `< 1e-10`, and prove **strict $L$-monotonicity** (non-increasing in $L$ for all $L \ge L_1^{\mathrm{R25A}}$) for every `[bound]` term!

### Work Package 3 (Core Theorem 2 — `[exact]` + `[bound]`): Joint Difference Bound for $I_{01} - I_{11}$

Once $\mathcal{E}_{00} + \mathcal{E}_{10}$ is compressed by $5\times$–$50\times$, `f_I01` (currently bounding $|I_{01}| + |I_{11}|$ separately) will become the next dominant term in Part B2 and Part A.
- Derive a joint difference bound on $I_{01} - I_{11}$ exploiting $T_2(\sqrt{L} x_{01}) - T_2(\sqrt{L}(x_{01} + P v t))$ (or its exact 1-step IBP $T_3$ difference), with certified outward-rounded `Interval64` tables and strict $L$-monotonicity.
- Cross-verify the combined `(D_lo, D_hi)` engine against 45-digit `mpmath.iv` on at least **15 representative boxes** spanning $L \in [3\times 10^4,\; 10^7]$ (`iv_upper <= iv64_upper`).

### Work Package 4 (Official Semi-Infinite Tail Certification — Theorem 4.12-R25A)

- Optimize the Part A / Part B1 / Part B2 grid resolution and multi-shell Zone 1 harvest (preserving `t_0z` derivative guards `< 0` for the exact `+1*ln(L/L_1)` slope, plus `tc_min >= 14, fac^2 >= 0.5`).
- **Target**: Certify
  $$
  L^3 \kappa_1(L) < 0 \quad \text{for ALL } L \ge L_1^{\mathrm{R25A}}
  $$
  with **$L_1^{\mathrm{R25A}} \le 1.00\times 10^5$** (stretch target: **$\le 3.00\times 10^4$**).
- Report the exact breakdown (`Part A`, `Part B1`, `Part B2`, `Zone 1`) at $L_1^{\mathrm{R25A}}$ and diagnose what limits pushing $L_1$ further down.

---

## 2. Hard Invariants & File Isolation

- **Zero regressions**: Preserve `+1*ln(L/L_1)` slope guards, `tc_min >= 14, fac^2 >= 0.5`, and 45-digit `mpmath.iv` enclosure of `Interval64`.
- **Strict file isolation** (do NOT modify any `round25b_*`, `parallel_p4_*`, or `task1_round24_*` files):
  - Proofs & report: `docs/round25a_joint_cancellation_proofs.md` (**strictly English + LaTeX, `cn_chars = 0`**).
  - Certification script: `scripts/task1_round25a_joint_cert.py` (deterministic, runtime $\le 3$ minutes).
- **Epistemic discipline**: Tag every result with `[exact]`, `[bound]`, `[diagnostic]`, or `[open]`. Zero unproved steps or fudge tolerances.
