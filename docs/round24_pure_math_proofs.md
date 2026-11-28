# Round 24 Pure-Mathematics Proofs: Priority 0 $+1\cdot\ln(L/L_1)$ Slope Restoration, Exact Signed Decomposition ($\varphi_L = \Phi_{\mathrm{bl}} + \mathcal{E}_{00} + \mathcal{E}_{10} - (I_{01}-I_{11})$), Asymmetric $T_3^+ - T_3^-$ & Exact Antiderivative Envelopes (Theorem L8b-R24), and Semi-Infinite Tail Compression to $L_1^{\mathrm{R24}} = 1.500\times 10^6$ (Theorem 4.12-R24)

> **Epistemic Discipline**: Every theorem, corollary, lemma, diagnostic, and numerical certificate carries an explicit tag: `[exact]`, `[bound]`, `[conditional]`, `[diagnostic]`, or `[open]`. All kernel constants, signed monotone envelopes, and exact antiderivative tail tables are constructed in pure 45-digit `mpmath.iv` arithmetic; the asymmetric vectorized `Interval64` evaluator (`B_Sii_2D_onesided_iv64`) is strictly outward-rounded and cross-verified against pure 45-digit `mpmath.iv` (`B_Sii_2D_onesided_iv`) on 10 representative boxes (max relative gap $+3.15\times 10^{-13}$). All scripts are referenced in `scripts/` (zero `.py` files in `docs/`).

---

## 1. Executive Summary of Round 24 Results

| Item | Tag | Summary & Verification |
|---|---|---|
| **Priority 0 Slope Restoration** | `[bound]` | Restored the exact $+1\cdot\ln(L/L_1)$ threshold growth law $t_k(L) = t_k(L_1) + 1\cdot\ln(L/L_1)$ ($\frac{\mathrm{d}t_{0,z}}{\mathrm{d}(\ln L)} = 1$) across all proofs and guards. Verified all four Theorem L8b-R23/R24 logarithmic $L$-derivatives strictly negative in pure 45-digit `mpmath.iv` for both Round 23 ($t_{0,z} \ge 20.8$: $d_1 \le -0.023558$, $d_2 \le -0.047115$, $d_3 \le -0.189904$, $d_4 \le -0.094231$) and Round 24 ($t_{0,z} \ge 20.4$: $d_1 \le -0.023039$, $d_2 \le -0.046078$, $d_3 \le -0.188725$, $d_4 \le -0.092157$). Round 23's certified bound $-0.0672655302955003 < 0$ at $L_1^{\mathrm{R23}} = 2.400\times 10^6$ remains 100% valid unchanged. |
| **Exact Signed Decomposition Identity (Lemma S1-R24)** | `[exact]` | Verified to $1.72\times 10^{-13}$ against direct 5D $T_2$ quadrature (`scripts/task1_round24_cert.py` Part 1) that $\varphi_L(u, v) = \Phi_{\mathrm{bl}}(u, v) + \mathcal{E}_{00}(u, v) + \mathcal{E}_{10}(u, v) - (I_{01} - I_{11})(u, v)$, where $\mathcal{E}_{00} = -\frac{144}{\pi P^2}\int w(y) T_3(y)\,\mathrm{d}y$ carries a **minus** sign on $T_3$ while $\mathcal{E}_{10}$ carries a **plus** sign on $T_3$ (and a minus sign on $T_4(\lambda_m P t_*)$). |
| **Asymmetric $T_3^+ - T_3^-$ & Exact Antiderivative Tables (Theorem L8b-R24)** | `[bound]` | Replaced envelope-summed $N_0, J_1$ tables by exact 45-digit `mpmath.iv` antiderivatives $N_{0,\mathrm{ex}}^\pm(z)$ (via $-T_4$), $M_{0,\mathrm{ex}}(z) = N_{0,\mathrm{ex}}^+(z) + N_{0,\mathrm{ex}}^-(z)$ ($M_{0,\mathrm{ex}}(0) = 0.043324$ vs R23's $0.056674$), and $J_{1,\mathrm{ex}}(z)$ ($J_{1,\mathrm{ex}}(0) = 0.128386$ vs R23's $0.153852$), combined with asymmetric signed envelopes $T_3^\pm, T_4^\pm$. Cross-verified `B_Sii_2D_onesided_iv64` vs pure 45-digit `mpmath.iv` on 10 boxes ($D_{\mathrm{iv}} \le D_{\mathrm{iv64}}$, max gap $+3.15\times 10^{-13}$) and direct signed 2D integrals on 5 points (`-D_lo <= e00 + e10 <= +D_hi`). |
| **Theorem 4.12-R24 (Semi-Infinite Tail $L \ge 1.500\times 10^6$)** | `[bound]` | Certified in outward-rounded `Interval64` + 45-digit `mpmath.iv` (`scripts/task1_round24_cert.py` Part 3, 78.9s) on refined $(48, 72, 48, 72, 120)$ grid with 5-shell Zone 1: $L^3\kappa_1(L) \le -0.0832652278808292 < 0$ for all $L \in [1.500\times 10^6, \infty)$. Compresses $L_1$ by **$1.60\times$** over Round 23 ($2.400\times 10^6$), **$4.33\times$** over Round 22 ($6.500\times 10^6$), **$66.67\times$** over Round 21 ($1.000\times 10^8$), **$4.533\times 10^{11}\times$** over Round 20 ($6.800\times 10^{17}$), and **$1.713\times 10^{33}\times$** over Round 12 ($2.570\times 10^{39}$). |
| **Compact-Slab Floor & Low-$L$ Singularity-Free $\Phi_{\mathrm{bl}}$** | `[diagnostic]` / `[open]` | Proved exact singularity-free 1D integral for $\Phi_{\mathrm{bl}}(u,v,L)$; diagnosed the new pointwise-$(q_+,p_+)$ structural floor near $L \approx 1.48\times 10^6$ (`Slab [1.47e6, 1.50e6]: TOT = +0.00297`) and the $O(25)$ cancellation barrier of coarse 5D $T_2$ interval quadrature at $L = 25$. Remaining global gap: **$(25.0,\; 1.500\times 10^6)$** (**$4.78$ decades**). |

---

## 2. Priority 0: Restoration of the $+1\cdot\ln(L/L_1)$ Threshold Growth Law (`[bound]`)

For every threshold $t_k(L)$ in the semi-infinite tail decomposition (both $t_{0,z}(L)$ and all Zone 1 shells $t_1(L) > \dots > t_K(L)$), we restore the Round 21–22 exact unit-slope law:
$$
t_k(L) := t_k(L_1) + 1\cdot\ln\!\left(\frac{L}{L_1}\right), \qquad \frac{\mathrm{d}t_k}{\mathrm{d}(\ln L)} = 1, \qquad \frac{\mathrm{d}}{\mathrm{d}(\ln L)}\ln t_k(L) = \frac{1}{t_k(L)}.
$$
1. **Interior & Zone 1/2 Theorem I5 Monotonicity**: In Zone 1, $\varepsilon_{\mathrm{I5}}(L, t_k(L), 12, 12) \sim \sqrt{L}\,t_k(L)^{7/2} e^{-t_k(L)} \propto L^{-1/2}(\ln L)^{7/2} \to 0$ strictly for all $t_k \ge 14$. On any Part B1/B2 sub-box where $t_{c,\min}(L) = \lambda\,t_{0,z}(L)$ with $\lambda \ge 0.5$ and $t_{c,\min}(L_1) \ge 14$, the Round 22 Priority 0 guard gives
   $$
   \frac{\mathrm{d}}{\mathrm{d}(\ln L)}\ln\big(\varepsilon_{\mathrm{I5}}\big) \le \frac{1}{4} - \lambda\!\left(1 - \frac{3.5}{t_{c,\min}}\right) \le 0.25 - 0.5\,(1 - 0.25) = -0.125 < 0.
   $$
2. **Simultaneous Strict $L$-Monotonicity of All Four Boundary-Layer Prefactors**: Under $\frac{\mathrm{d}t_{0,z}}{\mathrm{d}(\ln L)} = 1$, we have $\frac{\mathrm{d}}{\mathrm{d}(\ln L)}\ln v_c = -\frac{1}{4} + \frac{1}{4t_{0,z}}$, $\frac{\mathrm{d}}{\mathrm{d}(\ln L)}\ln\varepsilon \le -\frac{1}{4} + \frac{1}{4t_{0,z}}$, and $\frac{\mathrm{d}}{\mathrm{d}(\ln L)}\ln\lambda_{\mathrm{hi}} = \frac{1}{2t_{0,z}}$ (on Part B2) or $\frac{1}{4} + \frac{1}{4t_{0,z}}$ (on Part B1). Therefore, for all $t_{0,z} \ge 20.4$ (and hence also for Round 23's $t_{0,z} \ge 20.8$):
   $$
   \begin{aligned}
   \frac{\mathrm{d}}{\mathrm{d}(\ln L)}\ln\!\big(\lambda_{\mathrm{hi}}\,\varepsilon^{0.2}\big) &\le -0.05 + \frac{0.55}{t_{0,z}} \le -0.023039 < 0 \qquad (\forall\,t_{0,z} > 11), \\
   \frac{\mathrm{d}}{\mathrm{d}(\ln L)}\ln\!\big(\lambda_{\mathrm{hi}}^2\,\varepsilon^{0.4}\big) &\le -0.10 + \frac{1.10}{t_{0,z}} \le -0.046078 < 0 \qquad (\forall\,t_{0,z} > 11), \\
   \frac{\mathrm{d}}{\mathrm{d}(\ln L)}\ln\!\big(\lambda_{\mathrm{hi}}^2\,\varepsilon\big) &\le -0.25 + \frac{1.25}{t_{0,z}} \le -0.188725 < 0 \qquad (\forall\,t_{0,z} > 5), \\
   \frac{\mathrm{d}}{\mathrm{d}(\ln L)}\ln\!\big(\mathrm{vol}_{1,j}\,D_1^2\big) &\le \left(-1 + \frac{1}{t_{0,z}}\right) + 2\!\left(0.40 + \frac{0.60}{t_{0,z}}\right) = -0.20 + \frac{2.20}{t_{0,z}} \le -0.092157 < 0 \qquad (\forall\,t_{0,z} > 11).
   \end{aligned}
   $$
   All four inequalities are certified in pure 45-digit `mpmath.iv` in `scripts/task1_round24_cert.py` Part 1. $\square$

---

## 3. Exact Signed Decomposition & Theorem L8b-R24 (`[exact]` / `[bound]`)

### 3.1 Lemma S1-R24: Exact Signed Boundary-Layer Decomposition (`[exact]`)

Starting from the exact $q_-, p_-$-integrated representation
$$
\varphi_L(u, v) = \frac{144 L}{\pi^2}\int_0^u\mathrm{d}q_+ \int_0^{1-u}\mathrm{d}p_+\,\frac{1}{P^2}\iint_{B_{R_1}\times B_{R_2}}\Big[T_2(\sqrt{L}x_{00}) - T_2(\sqrt{L}x_{10}) - T_2(\sqrt{L}x_{01}) + T_2(\sqrt{L}x_{11})\Big]\mathrm{d}^2\mathbf{q}_\perp\,\mathrm{d}^2\mathbf{p}_\perp,
$$
splitting $\int_{B_{R_2}} = \int_{\mathbb{R}^2} - \int_{\mathbb{R}^2 \setminus B_{R_2}}$ on $T_2(\sqrt{L}x_{00}) - T_2(\sqrt{L}x_{10})$ and applying $T_2 = -T_3' = T_4''$ with $T_3(0) = T_4(0) = 0$ yields the exact identity (verified to $1.72\times 10^{-13}$ against direct 5D $T_2$ quadrature in `scripts/task1_round24_cert.py` Part 1):
$$
\varphi_L(u, v) = \Phi_{\mathrm{bl}}(u, v) + \mathcal{E}_{00}(u, v) + \mathcal{E}_{10}(u, v) - \big(I_{01}(u, v) - I_{11}(u, v)\big),
$$
where:
- $\Phi_{\mathrm{bl}}(u, v) = 144\int_0^u\mathrm{d}q_+\int_0^{1-u}\mathrm{d}p_+\,\frac{p_+(1 - q_+/u)}{P^3}\,T_4(\lambda_m P)$,
- $\mathcal{E}_{00}(q_+, p_+) = -\frac{144}{\pi P^2}\int_{y_{\min}}^{y_{\max}} w(y)\,T_3(y)\,\mathrm{d}y$ with $w(y) = \frac{\sqrt{(y_{\max}-y)(y-y_{\min})}}{2y} \ge 0$ (**minus sign on $T_3$**),
- $\mathcal{E}_{10}(q_+, p_+) = +144\lambda_m\frac{p_+(1 - q_+/u)}{P^2}\int_0^1\!\left[\mathbf{1}_{d > R_2} T_3(\lambda_m P t) + \frac{1}{\pi}\int_{y_{\min}}^{y_{\max}}\mu_d(y)\,T_3(y + \lambda_m P t)\,\mathrm{d}y\right]\mathrm{d}t$ (**plus sign on $T_3$**; for $d < R_2$, i.e. all of Region 2 $x > 1$, $\frac{1}{\pi}\mu_d(y)\,\mathrm{d}y$ is a non-negative probability measure on $[y_{\min}, y_{\max}] \subseteq [A, \infty)$). $\square$

### 3.2 Theorem L8b-R24: Exact Antiderivative Tail Tables & Asymmetric $(D_{\mathrm{lo}}, D_{\mathrm{hi}})$ Bounds (`[bound]`)

Let $z_{3,1} \approx 0.49166 < z_{3,2} \approx 1.44289$ be the two certified positive zeros of $T_3$, and $z_{2,1} \approx 0.19188 < z_{2,2} \approx 0.86287 < z_{2,3} \approx 1.83071$ the three certified positive zeros of $T_2 = -T_3'$. Because $T_3 < 0$ on $(0, z_{3,1})$, $T_3 > 0$ on $(z_{3,1}, z_{3,2})$, and $T_3 < 0$ on $(z_{3,2}, \infty)$, decomposing $T_3 = T_3^+ - T_3^-$ with $T_3^\pm := \max(0, \pm T_3) \ge 0$ gives:

1. **Exact Non-Increasing Signed Envelopes**:
   - $T_{3,\mathrm{env}}^+(z) := \sup_{y \ge z} T_3^+(y)$ satisfies $T_{3,\mathrm{env}}^+(0) = T_3(z_{2,2}) \le 0.037674$ and **$T_{3,\mathrm{env}}^+(z) \equiv 0$ for all $z \ge z_{3,2} \approx 1.44289$**.
   - $T_{3,\mathrm{env}}^-(z) := \sup_{y \ge z} T_3^-(y)$ satisfies $T_{3,\mathrm{env}}^-(0) = -T_3(z_{2,1}) \le 0.042306$ and **$T_{3,\mathrm{env}}^-(z) \le -T_3(z_{2,3}) \le 0.010713$ for all $z \ge z_{3,1} \approx 0.49166$**.
2. **Exact Non-Increasing Antiderivative Tail Integrals (Eliminating Envelope-Sum Overhead)**: Since $T_4' = -T_3$ with $T_4(0) = T_4(\infty) = 0$, $T_4(z_{3,1}) \le +0.013269$, and $T_4(z_{3,2}) \ge -0.008393$, the exact $L^1$ tails are closed-form in $T_4$:
   $$
   N_{0,\mathrm{ex}}^+(z) := \int_z^\infty T_3^+(y)\,\mathrm{d}y = \begin{cases} T_4(z_{3,1}) - T_4(z_{3,2}) \le 0.021662 & (z \le z_{3,1}), \\ T_4(z) - T_4(z_{3,2}) & (z \in [z_{3,1}, z_{3,2}]), \\ 0 & (z \ge z_{3,2}), \end{cases}
   $$
   $$
   N_{0,\mathrm{ex}}^-(z) := \int_z^\infty T_3^-(y)\,\mathrm{d}y = \begin{cases} T_4(z_{3,1}) - T_4(z) - T_4(z_{3,2}) & (z \le z_{3,1}), \\ -T_4(z_{3,2}) \le 0.008393 & (z \in [z_{3,1}, z_{3,2}]), \\ -T_4(z) & (z \ge z_{3,2}), \end{cases}
   $$
   and $M_{0,\mathrm{ex}}(z) := N_{0,\mathrm{ex}}^+(z) + N_{0,\mathrm{ex}}^-(z) = \int_z^\infty |T_3(y)|\,\mathrm{d}y$ ($M_{0,\mathrm{ex}}(0) \le 0.043324$, cutting Round 23's envelope-summed $N_0(0) = 0.056674$ by $23.6\%$). Similarly, $J_{1,\mathrm{ex}}(z) := \int_z^\infty y|T_2(y)|\,\mathrm{d}y$ is evaluated directly via the exact antiderivative $F_{J_1}(x) = -x T_3(x) - T_4(x)$ ($J_{1,\mathrm{ex}}(0) \le 0.128386$ vs Round 23's $0.153852$).
3. **Asymmetric One-Sided Box Bounds $(D_{\mathrm{lo}}, D_{\mathrm{hi}})$**: By Lemma S1-R24, $\Phi_{\mathrm{bl}} - D_{\mathrm{lo}} \le \varphi_L \le \Phi_{\mathrm{bl}} + D_{\mathrm{hi}}$, where:
   - In $\mathcal{E}_{00}$ (minus sign on $T_3$, $w \ge 0$ everywhere): $D_{\mathrm{lo}}$ uses $T_{3,\mathrm{env}}^+$ (vanishing identically when $y_{\min} \ge z_{3,2}$!) and $D_{\mathrm{hi}}$ uses $T_{3,\mathrm{env}}^-$.
   - In $\mathcal{E}_{10}$ on Region 2 ($x > 1$, plus sign on $T_3$, $\mu_d \ge 0$): $D_{\mathrm{lo}}$ uses $(N_{0,\mathrm{ex}}^-, T_{3,\mathrm{env}}^-)$ and $D_{\mathrm{hi}}$ uses $(N_{0,\mathrm{ex}}^+, T_{3,\mathrm{env}}^+)$ (vanishing identically when $A_2 \ge z_{3,2}$!).
   - In $\mathcal{E}_{10}$ on Region 1 ($x \le 1$): the boundary term $\int_0^{t_*} T_3(\lambda_m P t)\,\mathrm{d}t = -T_4(\lambda_m P t_*)/(\lambda_m P)$ satisfies $-T_{4,\sup}^+ \le -T_4(\cdot) \le +T_{4,\sup}^-$ ($T_{4,\sup}^+ = 0.013269$, $T_{4,\sup}^- = 0.008393$).
   - Every table ($T_{3,\mathrm{env}}^\pm, N_{0,\mathrm{ex}}^\pm, M_{0,\mathrm{ex}}, J_{1,\mathrm{ex}}$) is non-increasing in $z$, preserving 100% of Theorem L8b-R23's strict $L$-monotonicity under $+1\cdot\ln(L/L_1)$.
4. **Verification (`scripts/task1_round24_cert.py` Part 2)**: Cross-verification of `B_Sii_2D_onesided_iv64` against pure 45-digit `mpmath.iv` `B_Sii_2D_onesided_iv` on 10 representative boxes confirmed $D_{\mathrm{lo,iv}} \le D_{\mathrm{lo,iv64}}$ and $D_{\mathrm{hi,iv}} \le D_{\mathrm{hi,iv64}}$ strictly (max relative outward gaps $+3.10\times 10^{-13}$ and $+3.15\times 10^{-13}$), and all 5 direct signed 2D integral checks confirmed $-D_{\mathrm{lo}} \le \mathcal{E}_{00} + \mathcal{E}_{10} \le +D_{\mathrm{hi}}$. $\square$

---

## 4. Official Round 24 Certificate: Theorem 4.12-R24 (`[bound]`)

**Theorem 4.12-R24 (`[bound]`).** *For every $L \in [1.500\times 10^6,\; \infty)$,*
$$
L^3\kappa_1(L) \le -0.0832652278808292 < 0.
$$

*Proof & Verification.* Executed by `scripts/task1_round24_cert.py` Part 3 using the 45-digit `mpmath.iv` + outward-rounded `Interval64` asymmetric engine on the $(48, 72, 48, 72, 120)$ 2D $(s, x)$ grid with $(n_{v1}, n_{v2}, n_o, n_{u,B1}) = (28, 44, 32, 14)$, $t_{0,z} = 20.4$ ($\varepsilon_{\mathrm{zero}}(20.4) \le 0.442351 \le 1$), and 5-shell Zone 1 $(27.0, 24.8, 23.0, 21.5, 20.5)$ under the restored $+1\cdot\ln(L/L_1)$ growth law (runtime: 78.9s):

| Component | Certified Value at $L_1^{\mathrm{R24}} = 1.500\times 10^6$ | $L$-Monotonicity on $[1.500\times 10^6, \infty)$ |
|---|---|---|
| **Part A** ($v \in [0, 2v_c^2]$) | $+0.319062$ | Strictly decreasing (Priority 0 + Theorem L8b-R24) |
| **Part B1** ($v \in [2v_c^2, v_c],\; u \in [v, \eta/v]$) | $+0.332425$ (16 sub-boxes I5-skipped) | Strictly decreasing ($d_4 \le -0.092157 < 0$) |
| **Part B2** ($v \in [2v_c^2, v_c],\; 1-u \in [v, \eta/v]$) | $+1.754516$ (1,332 eval, 76 I5-skipped) | Strictly decreasing (Priority 0 + Theorem L8b-R24) |
| **Zone 1** (5-shell negative harvest) | $-2.489269$ | Strictly decreasing (Lemma Z1-R23, $+1\cdot\ln(L/L_1)$) |
| **Total $L^3\kappa_1(L)$ Upper Bound** | **$-0.0832652278808292 < 0$** | **Valid for ALL $L \ge 1.500\times 10^6$** |

### Cumulative Compression History

| Milestone | Certified Tail $L_1$ | Compression vs Round 12 | Remaining Gap $(25.0, L_1)$ |
|---|---|---|---|
| Round 12 | $2.570\times 10^{39}$ | $1\times$ | $38.01$ decades |
| Round 18 | $7.500\times 10^{19}$ | $3.43\times 10^{19}\times$ | $18.48$ decades |
| Round 20 | $6.800\times 10^{17}$ | $3.78\times 10^{21}\times$ | $16.43$ decades |
| Round 21 | $1.000\times 10^8$ | $2.57\times 10^{31}\times$ | $6.60$ decades |
| Round 22 (P0 re-cert) | $6.500\times 10^6$ | $3.95\times 10^{32}\times$ | $5.41$ decades |
| Round 23 (P0 slope restored) | $2.400\times 10^6$ | $1.071\times 10^{33}\times$ | $4.98$ decades |
| **Round 24 (Theorem 4.12-R24)** | **$1.500\times 10^6$** | **$1.713\times 10^{33}\times$** | **$4.78$ decades** |

---

## 5. Compact-Slab Diagnostics & Roadmap for $(25.0,\; 1.500\times 10^6)$ (`[diagnostic]` / `[open]`)

1. **Asymmetric Pointwise-$(q_+, p_+)$ Floor (`[diagnostic]`)**: Testing a narrow compact slab $[1.470\times 10^6,\; 1.500\times 10^6]$ with the relaxed compact-slab I5 guard ($t_{c,\min} \ge 7$) gives $A = 0.3398$, $B_1 = 0.3483$, $B_2 = 1.8003$, $\text{Zone 1} = -2.4855 \implies \mathrm{TOT} = +0.00297 > 0$. Thus, while the asymmetric $T_3^+ - T_3^-$ split + exact antiderivatives pushed the semi-infinite tail down by $1.60\times$ (from $2.400\times 10^6$ to $1.500\times 10^6$), pointwise-$(q_+, p_+)$ bounds still plateau near $L \approx 1.48\times 10^6$ because $\mathcal{E}_{00}$ (minus $T_3$) and $\mathcal{E}_{10}$ (plus $T_3$) have opposite signs on $T_3$ and cancel by $> 500\times$ in the true integral (e.g., $|\mathcal{E}_{00} + \mathcal{E}_{10}| = 0.0039$ vs $D_{\mathrm{lo}} = 4.727$ at $u=0.95, v=0.04, L=10^6$).
2. **Exact 1D Singularity-Free $\Phi_{\mathrm{bl}}$ & Low-$L$ Cancellation Barrier (`[exact]` / `[diagnostic]`)**: Changing variables to $P = q_+ + p_+ \in (0, 1)$ reduces $\Phi_{\mathrm{bl}}(u, v, L)$ to the exact singularity-free 1D integral
   $$
   \Phi_{\mathrm{bl}}(u, v, L) = 144\lambda_m^2 \int_0^1 \frac{g(P; u)}{P}\cdot \frac{T_4(\lambda_m P)}{(\lambda_m P)^2}\,\mathrm{d}P, \qquad g(P; u) := \left[P q - \frac{1 + P/u}{2}q^2 + \frac{q^3}{3u}\right]_{\max(0,\, P-(1-u))}^{\min(u,\, P)},
   $$
   where $g(P; u)/P \to 0$ and $T_4(z)/z^2 \to \frac{1}{4}$ smoothly at $P = 0$. However, direct 5D interval quadrature of $T_2(\sqrt{L}x_{00}) - T_2(\sqrt{L}x_{10}) - T_2(\sqrt{L}x_{01}) + T_2(\sqrt{L}x_{11})$ on $[25.0, 26.25]$ suffers $O(25)$ cancellation between the four $T_2$ terms on coarse grids (`phi_L in [-23.7, +33.0]`).
3. **Next Steps to Close $(25.0,\; 1.500\times 10^6)$ (`[open]`)**:
   - **High-$L$ Breakthrough**: Bound the **combined difference** $\mathcal{E}_{00} + \mathcal{E}_{10}$ (which cancels by $> 500\times$!) via a joint $t$- and $\theta$-difference identity rather than bounding $\mathcal{E}_{00}$ and $\mathcal{E}_{10}$ separately, or prove a direct one-sided lower bound $\varphi_L(c) \ge -c_0$ ($c_0 \lesssim 1$).
   - **Low-$L$ / Mid-$L$ Compact Bridge**: Deploy Round 14's exact polynomial-envelope solver (`scripts/task1_round14_kappa1_past_25.py`) or a compiled (C/C++/Rust/Numba) multi-core adaptive interval integrator for the combined $(\mathcal{E}_{00} + \mathcal{E}_{10})$ integral on $[25.0, 10^4]$.
