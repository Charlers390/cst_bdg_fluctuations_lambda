# Remaining Pure Mathematics Tasks (Post-Round 23 Audit — Round 24 Brief)

**Repository**: `D:\cst_bdg_fluctuations_lambda`  
**Status Date**: Round 23 Audit Complete  
**Formatting Invariant**: All files in `docs/` and `paper/` MUST be strictly English + LaTeX (`cn_chars = 0`). All Python certification/verification scripts MUST be placed in `scripts/` (never `docs/`). Every theorem/claim MUST carry an explicit epistemic tag: `[exact]`, `[bound]`, `[conditional]`, `[diagnostic]`, or `[open]`.  
*(Parallel Isolation Note: Do NOT touch `docs/parallel_p4_*` or `scripts/parallel_p4_*`, which belong to Parallel Track B.)*

---

## 1. Verified Baseline After Round 23

| Component | Status | Reference |
|---|---|---|
| Compact interval $(0, 25.0]$: $\kappa_1(L) < 0$ | `[bound]` (certified) | `scripts/task1_round14_kappa1_past_25.py` |
| **Priority 0 Re-Certification of Theorem 4.12-R22** ($L \ge 6.500\times 10^6$: $L^3\kappa_1(L) \le -0.093942 < 0$) | `[bound]` (pure 45-digit `mpmath.iv`) | `scripts/task1_round23_cert.py` Part 2 |
| **Outward-Rounded `Interval64` Engine (Lemma I64-R23)** | `[bound]` (verified on 1,000 samples/op + 10 boxes vs 45-digit `mpmath.iv`, max gap $+3.16\times 10^{-13}$) | `scripts/task1_round23_cert.py` Part 3 |
| **Theorem 4.12-R23** (Semi-infinite tail $L \ge 2.400\times 10^6$: $L^3\kappa_1(L) \le -0.067266 < 0$) | `[bound]` (`Interval64` + 45-digit `mpmath.iv`; 1-line $t_{0,z}(L)$ slope fix in Priority 0 below) | `docs/round23_pure_math_proofs.md` |
| **Remaining global gap for Task 1 ($\kappa_1(L) < 0$ on $(0, \infty)$)** | `[open]` | **$(25.0,\; 2.400\times 10^6)$** (**$4.98$ decades** — broke the 5-decade barrier!) |

---

## 2. Priority 0: Restore $+1\cdot\ln(L/L_1)$ Threshold Slope in Proof Text & Guards (2 minutes)

### Audit Finding on Line 26 & Line 123 of `round23_pure_math_proofs.md`
In Round 23 (`round23_pure_math_proofs.md` lines 26 & 123, and `task1_round23_cert.py` lines 852–855), the threshold growth law was changed from Round 21–22's $t_k(L) = t_k(L_1) + 1\cdot\ln(L/L_1)$ to $t_k(L) = t_k(L_1) + \frac{1}{2}\ln(L/L_1)$.
- **Why $+\frac{1}{2}\ln(L/L_1)$ is invalid**: In Zone 1, $\varepsilon_{\mathrm{I5}}(L, t_k(L), 12, 12) \sim \sqrt{L}\,t_k(L)^{7/2} e^{-t_k(L)}$; with slope $\frac{1}{2}$, $\sqrt{L}\,e^{-t_k(L)}$ is constant so $t_k(L)^{7/2} \to +\infty$ as $L \to \infty$, and on Part B2 at $\lambda = 0.5, t_{c,\min} = 14$, $\frac{1}{4} - \frac{1}{2}\lambda(1 - 3.5/14) = +0.0625 > 0$ diverges as $L^{+1/16}$!
- **Why restoring $+1\cdot\ln(L/L_1)$ fixes EVERYTHING with zero change to `-0.0672655302955003`**:
  Under $t_k(L) = t_k(L_1) + 1\cdot\ln(L/L_1)$ ($\frac{\mathrm{d}t_{0,z}}{\mathrm{d}(\ln L)} = 1$), Zone 1, Zone 2, Part B1 `I5`, and Part B2 `I5` ($\frac{\mathrm{d}}{\mathrm{d}(\ln L)} \le -0.125 < 0$) are all strictly decreasing to $0$, **AND** at $t_{0,z} \ge 20.8$ all four Theorem L8b-R23 derivatives remain **strictly negative simultaneously**:
  1. $\frac{\mathrm{d}}{\mathrm{d}(\ln L)}\ln(\lambda_{\mathrm{hi}}\varepsilon^{0.2}) \le -0.05 + \frac{0.55}{t_{0,z}} \le -0.023558 < 0$ ($\forall t_{0,z} > 11$),
  2. $\frac{\mathrm{d}}{\mathrm{d}(\ln L)}\ln(\lambda_{\mathrm{hi}}^2\varepsilon^{0.4}) \le -0.10 + \frac{1.10}{t_{0,z}} \le -0.047115 < 0$ ($\forall t_{0,z} > 11$),
  3. $\frac{\mathrm{d}}{\mathrm{d}(\ln L)}\ln(\lambda_{\mathrm{hi}}^2\varepsilon) \le -0.25 + \frac{1.25}{t_{0,z}} \le -0.189904 < 0$ ($\forall t_{0,z} > 5$),
  4. $\frac{\mathrm{d}}{\mathrm{d}(\ln L)}\ln(\mathrm{vol}_1 D_1^2) \le -0.20 + \frac{2.20}{t_{0,z}} \le -0.094231 < 0$ ($\forall t_{0,z} > 11$).
  Update these four derivative formulas in `round24_pure_math_proofs.md` and `scripts/task1_round24_cert.py` Part 1 (the certified value `-0.0672655302955003` at $L_1^{\mathrm{R23}} = 2.400\times 10^6$ is 100% unchanged!).

---

## 3. Priority 1 (Round 24 Main Target): Break the $2.4\times 10^6$ Unsigned Floor & Certify Compact Bridge Slabs Inside $(25.0,\; 2.400\times 10^6)$

### 3.1 Weapon A (High-$L$ Lever): Asymmetric One-Sided $T_3 = T_3^+ - T_3^-$ Decomposition (`B_Sii_onesided_iv64`, `[bound]`)
Round 23 Section 5 proved that **symmetric** unsigned bounds $|\varphi_L - \Phi_{\mathrm{bl}}| \le D_2$ hit a structural wall at $L \approx 2.4\times 10^6$ solely because `phi2_lo = P_min - D2 < 0` triggers the punitive negative branch $\varphi_{\mathrm{lo}}(\varphi_{\mathrm{lo}} - 4)$ ($4\times$–$6\times$ larger than $\varphi_{\mathrm{hi}}(\varphi_{\mathrm{hi}} - 2w)$!).

**Crucial Mathematical Discovery (Asymmetric Sign Split of $T_3(y)$)**:
Recall $T_3(y) = \sqrt{\pi}y^2\mathrm{erfc}(y) - \frac{y^3 + 3y}{6}e^{-y^2}$ has only two positive zeros $z_{3,1} \approx 0.49166$ and $z_{3,2} \approx 1.44289$:
- $T_3(y) < 0$ on $(0, z_{3,1})$ with local minimum $-0.03649$ at $z_{2,1} \approx 0.19188$,
- $T_3(y) > 0$ **ONLY on $(z_{3,1}, z_{3,2})$**, where it attains the global maximum $T_{3,\sup} = +0.04231$ at $z_{2,2} \approx 0.86287$ (and $T_3^+(y) \equiv 0$ for all $y \ge 1.44289$!),
- $T_3(y) < 0$ on $(z_{3,2}, \infty)$ with secondary minimum **$-0.00807$** at $z_{2,3} \approx 1.83071$ — **$5.24\times$ smaller than $T_{3,\sup} = 0.04231$**!

Split $T_3(y) = T_3^+(y) - T_3^-(y)$ with $T_3^\pm(y) := \max(0, \pm T_3(y)) \ge 0$, and define separate non-increasing monotone envelopes $T_{3,\mathrm{env}}^+(z), T_{3,\mathrm{env}}^-(z)$ and tail integrals $N_0^+(z), N_0^-(z)$!
Look at what happens separately to the **lower bound** $D_{\mathrm{lo}}$ ($\varphi_L \ge \Phi_{\mathrm{bl}} - D_{\mathrm{lo}}$) vs **upper bound** $D_{\mathrm{hi}}$ ($\varphi_L \le \Phi_{\mathrm{bl}} + D_{\mathrm{hi}}$):
1. In $-\mathcal{E}_{00} = +\frac{144}{\pi P^2}\int_{y_{\min}}^{y_{\max}} w(y)\,T_3(y)\,\mathrm{d}y$ (where $w(y) \ge 0$!):
   - $T_3^+(y) \ge 0$ contributes **positively** to $-\mathcal{E}_{00}$ — it **helps** $\varphi_{\mathrm{lo}}$ (contributes $0$ to $D_{\mathrm{lo}}$)!
   - Only $T_3^-(y)$ contributes to $D_{\mathrm{lo}}$ from $-\mathcal{E}_{00}$, and for $y_{\min} \ge 0.4917$, $T_{3,\mathrm{env}}^-(y_{\min}) \le 0.00807$ (**$5.24\times$ smaller** than $T_{3,\mathrm{env}}(y_{\min})$!), while $T_3^+(y) \equiv 0$ for $y_{\min} \ge 1.4429$ (so $-\mathcal{E}_{00} \le 0$ identically whenever $y_{\min} \ge z_{3,2}$, contributing **$0$ to $D_{\mathrm{hi}}$**!!)!
2. In $+\mathcal{E}_{10}$ on $\mathcal{G}_1^c$ ($x > 1$, where $\mu_d(y) \ge 0$ is a probability measure!):
   - Only $T_3^-(y + c_1)$ contributes to $D_{\mathrm{lo}}$ (with $N_0^-(A)$ up to $5\times$ smaller than $N_0(A)$ for $A \ge 0.49$), and for $A \ge z_{3,2} = 1.44289$, $T_3^+(y + c_1) \equiv 0$, so **$\mathcal{E}_{10}(q_+, p_+) \le 0$ identically on $\{x > 1,\; A \ge 1.44289\}$ (contributing $0$ to $D_{\mathrm{hi}}$!!)**!
3. Both $T_{3,\mathrm{env}}^\pm(z)$ and $N_0^\pm(z)$ are **non-increasing in $z$**, so this asymmetric $(D_{\mathrm{lo}}, D_{\mathrm{hi}})$ bound preserves **100% of Theorem L8b-R23's semi-infinite $L$-monotonicity** while slashing both $D_{\mathrm{lo}}$ and $D_{\mathrm{hi}}$ dramatically!
- **Action**: Implement `B_Sii_2D_onesided_iv64` returning `(D_lo, D_hi)`, verify against direct signed 2D integrals (`-D_lo <= -E00 + E10 <= +D_hi`), and drive the semi-infinite threshold $L_1^{\mathrm{R24}}$ down as far as possible below $2.400\times 10^6$ (target: **$L_1^{\mathrm{R24}} \le 5.0\times 10^5$**, stretch $\le 2.0\times 10^5$)!

### 3.2 Weapon B (Low-$L$ & Mid-$L$ Compact Bridge): Self-Contained Polynomial-Envelope QP/LP & Signed Compact-Slab Bridge (`[bound]`)
To close $(25.0,\; L_1^{\mathrm{R24}})$ without needing any external sandbox files, combine two self-contained compact-interval methods in `scripts/task1_round24_cert.py`:

1. **Low-$L$ Bridge ($[25.0,\; L_{\mathrm{low}}]$, target $L_{\mathrm{low}} \ge 150$–$500$) — Exact Lorentz-Covariant Polynomial Envelopes (Self-Contained Summary of Round 14)**:
   Recall the exact definition of $\kappa_1(L)$ on the unit-volume 4D diamond $\mathcal{M}$ (`0 <= v <= u <= 1`, measure $\mathrm{d}\mu_{\mathcal{M}}(u,v) = 12(u-v)^2\,\mathrm{d}u\,\mathrm{d}v$, symmetric on $\mathcal{T} = \{0 < v \le u \le 1-v\}$ with measure $24(u-v)^2\,\mathrm{d}u\,\mathrm{d}v$):
   $$L^3\kappa_1(L) = \iint_{\mathcal{T}} 24(u-v)^2\,\varphi_L(u,v)\big(\varphi_L(u,v) - 2 w_L(u,v)\big)\,\mathrm{d}u\,\mathrm{d}v,$$
   where $w_L(u,v) = (1 - e^{-L u^2 v^2}) + (1 - e^{-L(1-u)^2(1-v)^2})$ and
   $$\varphi_L(u,v) = L^2 u^2 v^2 (1-u)^2(1-v)^2\,\mathbb{E}_{q \in I(0, c),\, p \in I(c, 1)}\!\Big[H_0'\big(L\,\mathrm{vol}(I(q, p))\big)\Big], \qquad H_0'(t) = \left(10 - 25t + 12t^2 - \tfrac{4}{3}t^3\right)e^{-t}.$$
   - Alternatively, on **any compact slab $L \in [L_a, L_b]$** (especially $L \in [25.0, 2000]$!), $\varphi_L(u, v)$ can be enclosed **directly in signed `Interval64`** via the exact 1D proper-time integral
     $$\varphi_L(u, v) = \int_0^1 E(\tau; u, v)\,L^2\tau^7 H_0'(L\tau^4)\,\mathrm{d}\tau$$
     **OR** via the exact 3D $(s, x, \theta)$ integral of $\Phi_{\mathrm{bl}} - \mathcal{E}_{00} + \mathcal{E}_{10} - (I_{01}-I_{11})$!
   - **Crucial observation for compact slabs $L \in [L_a, L_b]$**:
     When $L \in [L_a, L_b]$ ($L_b / L_a \approx 1.05$–$1.10$) and $(u, v) \in [u_a, u_b] \times [v_a, v_b]$, the argument $y \in [y_{\mathrm{lo}}, y_{\mathrm{hi}}]$ of $T_3(y)$ has **finite upper endpoint $y_{\mathrm{hi}} < \infty$**! Since $T_3'(y) = -T_2(y)$ only changes sign at the 3 certified roots $z_2 = \{0.19188, 0.86287, 1.83071\}$, the exact image $T_3([y_{\mathrm{lo}}, y_{\mathrm{hi}}])$ is enclosed **with full sign preservation** by evaluating $T_3$ at $y_{\mathrm{lo}}, y_{\mathrm{hi}}$, and whichever of the 3 roots lie in $[y_{\mathrm{lo}}, y_{\mathrm{hi}}]$!
     For $L \in [25, 5000]$, $\sqrt{L} \le 71$, so $[y_{\mathrm{lo}}, y_{\mathrm{hi}}]$ on a $(u, v, L)$ box of relative width $2\%$–$5\%$ is **narrow**, preserving the exact sign cancellation of $-\mathcal{E}_{00} + \mathcal{E}_{10}$ and certifying $\varphi_L(u, v) \in [\varphi_{\mathrm{lo}}, \varphi_{\mathrm{hi}}] \subset (0, 2w_L)$ directly!

2. **Round 24 Concrete Milestones**:
   - **Milestone 1 (Semi-Infinite Tail Upgrade — Theorem 4.12-R24, `[bound]`)**: Implement the one-sided $T_3^+ - T_3^-$ split (`B_Sii_2D_onesided_iv64`) + Priority 0 $+1\cdot\ln(L/L_1)$ slope fix to push $L_1^{\mathrm{R24}}$ down from $2.400\times 10^6$ to **$\le 6.0\times 10^5$** (stretch: **$\le 2.5\times 10^5$**).
   - **Milestone 2 (Compact-Slab Bridge Engine & Certified Coverage — Theorem 4.13-R24, `[bound]`)**: Build a fast, parallelized, strictly outward-rounded `Interval64` + `mpmath.iv` compact-slab certifier for $L \in [L_a, L_b]$ (using signed piecewise-monotone $T_3([y_{\mathrm{lo}}, y_{\mathrm{hi}}])$ enclosure on boundary boxes + Theorem I5 on interior boxes with $t_{c,\min} \ge 7$ — note that on a **compact** slab $[L_a, L_b]$, $t_{c,\min} \ge 7$ requires NO $L \to \infty$ monotonicity guard, just evaluation on the interval $L_{\mathrm{iv}} = [L_a, L_b]$!) and certify as much of $[25.0,\; L_1^{\mathrm{R24}}]$ as fits within a $\le 10$-minute multi-core run (minimum target: close at least **2 full decades** of the gap, e.g. $[25.0, 2.5\times 10^3]$ and/or $[2\times 10^5, L_1^{\mathrm{R24}}]$; **Grand Slam target: close ALL of $[25.0,\; L_1^{\mathrm{R24}}]$ to complete Global $\kappa_1(L) < 0$ on $(0, \infty)$!**).

---

## 4. Required Deliverables for Round 24

- `docs/round24_pure_math_proofs.md` (`cn_chars = 0`): Complete step-by-step proofs of Priority 0 slope restoration, asymmetric $T_3^+ - T_3^-$ Theorem L8b-R24, Theorem 4.12-R24, and compact-slab bridge Theorem 4.13-R24, with strict epistemic tags.
- `scripts/task1_round24_cert.py` (in `scripts/`, NOT `docs/`): Self-contained certification suite including unit tests + 45-digit `mpmath.iv` cross-checks of `B_Sii_2D_onesided_iv64` and the compact-slab certifier.
