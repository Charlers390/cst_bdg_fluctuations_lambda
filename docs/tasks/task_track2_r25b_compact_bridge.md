# Track 2 (Task A2) — Upward Compact-Interval Bridge & Vectorized Slab Solver (Round 25B)

## 0. Verified Baseline & Strategic Goal

This track is **100% independent of Track 1 (Round 25A)** and attacks the remaining compact gap $(25.0,\; 1.500\times 10^6)$ of Task 1 ($\kappa_1(L) < 0$ on $(0, \infty)$) via **finite compact $L$-slabs $[L_a, L_b]$**:
- Low-$L$ compact interval $(0,\; 25.0]$: already certified (`scripts/task1_round14_kappa1_past_25.py`).
- Semi-infinite tail $[1.500\times 10^6,\; \infty)$: already certified (`scripts/task1_round24_cert.py`).
- **Key mathematical advantage of compact slabs $[L_a, L_b]$**: Unlike the semi-infinite tail $[L_1, \infty)$ (which requires every box bound to be globally monotonically non-increasing in $L$), on a finite compact slab $L \in [L_a, L_b]$ (with e.g. $L_b / L_a \in [1.05, 1.25]$), **NO global $L$-monotonicity is required**! Any outward-rounded interval enclosure of the **signed** integrand $\varphi_L(u, v) \in [\phi_{\mathrm{lo}}, \phi_{\mathrm{hi}}]$ over $L \in [L_a, L_b]$ is immediately valid and can capture the full $1000\times$ sign cancellation directly!

**Track 2 Mission (Doubled Scope)**: Build a high-speed, 45-digit cross-verified **compact-slab certification engine** and certify $\kappa_1(L) < 0$ on:
1. An **upward extension from $L = 25.0$**: certify $[25.0,\; L_{\mathrm{lo}}^{\mathrm{R25B}}]$ with **$L_{\mathrm{lo}}^{\mathrm{R25B}} \ge 250.0$** (stretch target: **$\ge 1000.0$**); AND
2. A **downward compact-slab bridge from $L_1^{\mathrm{R24}} = 1.500\times 10^6$**: certify $[L_{\mathrm{hi}}^{\mathrm{R25B}},\; 1.500\times 10^6]$ with **$L_{\mathrm{hi}}^{\mathrm{R25B}} \le 2.50\times 10^5$** (stretch target: **$\le 1.00\times 10^5$**) using signed compact-slab interval quadrature!

---

## 1. Detailed Work Packages (Strict Priority Order)

### Work Package 1 (Low-$L$ Upward Bridge): Certify $\kappa_1(L) < 0$ on $[25.0,\; 250.0+]$

1. Inspect `scripts/task1_round14_kappa1_past_25.py` (if present in the workspace; otherwise implement the exact $(u, v)$ integral representation of $L^3 \kappa_1(L)$ directly from Lemma S1-R24 / Theorem I5).
2. Design a vectorized outward-rounded `Interval64` enclosure for $L \in [L_a, L_b]$ on the $(u, v)$ domain $[0, 1]^2$, partitioning $[25.0,\; L_{\mathrm{lo}}^{\mathrm{R25B}}]$ into geometric slabs $[L_k, L_{k+1}]$.
3. Cross-verify the `Interval64` slab enclosure against 45-digit `mpmath.iv` on at least **10 $(u, v, [L_a, L_b])$ cells** (`iv_upper <= iv64_upper`).
4. **Target**: Strictly certify $\kappa_1(L) < 0$ for ALL $L \in [25.0,\; L_{\mathrm{lo}}^{\mathrm{R25B}}]$ with **$L_{\mathrm{lo}}^{\mathrm{R25B}} \ge 250.0$** (stretch: **$\ge 1000.0$**).

### Work Package 2 (Signed Compact-Slab Quadrature Engine for Mid/High $L$)

On a finite compact slab $L \in [L_a, L_b]$, `B_Sii_2D_onesided_iv64` is no longer restricted to taking $|T_3^\pm|$ inside the $(q_+, p_+)$ or $(s, x)$ integral!
1. Implement a **signed outward-rounded `Interval64` quadrature routine** `signed_rem_slab_iv64(u_iv, v_iv, L_iv)` that encloses the signed remainder $\mathcal{E}_{00} + \mathcal{E}_{10}$ directly on $[L_a, L_b]$ (keeping the sign of $T_3(y)$ intact via interval arithmetic on $T_3([y_{\mathrm{lo}}, y_{\mathrm{hi}}])$ using exact monotonicity intervals of $T_3$, whose unique critical points are known to 45 digits!).
2. Cross-verify `signed_rem_slab_iv64` against 45-digit `mpmath.iv` on at least **10 active Part B2 boxes** (`iv_lo >= iv64_lo` and `iv_hi <= iv64_hi`), and measure the exact tightening factor vs Round 24's `B_Sii_2D_onesided_iv64`.

### Work Package 3 (Downward Compact-Slab Bridge): Certify $[L_{\mathrm{hi}}^{\mathrm{R25B}},\; 1.500\times 10^6]$

1. Combine `signed_rem_slab_iv64` (on the small set of active Part B2 / Part A boxes) with Theorem I5 on Zone 1 to certify a contiguous chain of compact slabs $[L_{k}, L_{k+1}]$ stepping downward from $1.500\times 10^6$.
2. **Target**: Strictly certify $L^3 \kappa_1(L) < 0$ for ALL $L \in [L_{\mathrm{hi}}^{\mathrm{R25B}},\; 1.500\times 10^6]$ with **$L_{\mathrm{hi}}^{\mathrm{R25B}} \le 2.50\times 10^5$** (stretch: **$\le 1.00\times 10^5$**).

### Work Package 4 (Full-Gap Closure Roadmap `[diagnostic]`)

- Benchmark per-slab wall-clock time across $L \in \{100, 10^3, 10^4, 10^5, 5\times 10^5\}$ (on 16 CPU cores / `multiprocessing` or vectorized NumPy).
- Produce an exact **slab-count and runtime budget** for closing the entire remaining compact interval $[L_{\mathrm{lo}}^{\mathrm{R25B}},\; L_{\mathrm{hi}}^{\mathrm{R25B}}]$ in Round 26.

---

## 2. Hard Invariants & File Isolation

- **Zero unproved steps**: Every slab $[L_a, L_b]$ must be certified with strictly outward-rounded interval arithmetic (`Interval64` cross-verified against 45-digit `mpmath.iv`). No midpoint sampling, no uncertified quadrature error.
- **Strict file isolation** (do NOT modify any `round25a_*`, `parallel_p4_*`, or `task1_round24_*` files):
  - Proofs & report: `docs/round25b_compact_bridge_proofs.md` (**strictly English + LaTeX, `cn_chars = 0`**).
  - Certification script: `scripts/task1_round25b_compact_cert.py` (deterministic, runtime $\le 4$ minutes).
- **Epistemic discipline**: Tag every result with `[exact]`, `[bound]`, `[diagnostic]`, or `[open]`.
