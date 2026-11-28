# Round 22 Pure-Mathematics Proofs: Priority 0 Audit Hardening, Sharpened Corollary I5a-R22, Complete-the-Square $T_3/T_4$ Integration by Parts & Dimensionless $(s, x)$ Box Reduction (Theorem L8b-R22), and Certified Tail Compression to $L_1^{\mathrm{R22}} = 6.500\times 10^6$ (Theorem 4.12-R22)

> **Epistemic Discipline**: Every theorem, corollary, lemma, diagnostic, and numerical certificate carries an explicit tag: `[exact]`, `[bound]`, `[conditional]`, `[diagnostic]`, or `[open]`. All computer-assisted bounds are certified in strictly outward-rounded 45-digit `mpmath.iv` arithmetic with pure interval primitives (`iv_erfc_strict`, interval-verified sign-change roots, outward-rounded monotone kernel tables, zero hardcoded fudge tolerances) in `scripts/task1_round22_cert.py`. All Python scripts reside exclusively in `scripts/` (zero `.py` files in `docs/`).

---

## 1. Executive Summary of Round 22 Results

| Item | Tag | Summary & Verification |
|---|---|---|
| **Priority 0 Audit Hardening** | `[exact]` / `[bound]` | Closed all three Round 21 audit items: (1) exact parabola vertex identity $\mu_2^*(s) \in (-1, 1)$ in Theorem I5 Step 3 (verified symbolically in SymPy `diff == 0` and on 10,000 samples), (2) tightened `Part B2` `eps_I5` activation guard to `tc_min >= 14 and fac_rc^2 >= 0.5` ($\frac{\mathrm{d}}{\mathrm{d}(\ln L)} \le -0.125 < 0$) plus explicit 2-line proof of strict $L$-monotonicity of `E10_G`, `I01_G`, `E00`, and (3) repo hygiene (`scripts/` only). |
| **Corollary I5a-R22** | `[bound]` | Exact $u$-maximization sharpens $C_E^{\mathrm{lo}}(v) = \min(12,\; 96\sqrt{3}\,v)$ ($\approx 166.277 v$, down from $203.14 v$) and $C_E^{\mathrm{hi}}(v) = \min(12,\; (192\sqrt{3} - 48)\,v)$ ($\approx 284.554 v$, down from $432 v$); signed Lagrange interpolation tightens $|p(r s_c)| \le B(2r-1)^2 \le B(4t/t_c - 3)$; boundary-layer ceiling tightened to $\Phi_{\mathrm{bl}}(\pi_0, \rho) \le \min(2\Theta_{\mathrm{BL}},\; 1 + e^{-X^2}(12 + 3/X))$. |
| **Theorem L8b-R22** | `[bound]` | Four-part upgrade of the boundary-layer error bound: (1) exact $T_3$ IBP for $\mathcal{E}_{10}$ with a 1-line $\frac{2}{\pi}\arcsin$ bound on $\mathcal{G}_1$, (2) exact complete-the-square $T_3$ IBP for $I_{01} - I_{11}$ (verified to $1.04\times 10^{-16}$), (3) exact $T_4$ IBP for $\mathcal{E}_{00}$, and (4) combined $\mathcal{E}_{10} - \mathcal{E}_{00}$ and $I_{01} - I_{11}$ difference bounds ($T_{2,\mathrm{env}}$) in dimensionless $(s, x)$ coordinates via strictly $L$-monotone $u = \varepsilon x / a$ box suprema + pure $O(\varepsilon\ln(1/\varepsilon))$ analytic bound `B_Sii_R22_analytic_iv`. All 6 new inequalities passed 50,000-sample stress tests ($\max\text{ ratio} \le 1.000000$) and direct 2D integral checks. |
| **Theorem 4.12-R22** | `[bound]` | **Compressed Semi-Infinite Negative Tail ($L \ge 6.500\times 10^6$)**: Certified in pure 45-digit `mpmath.iv` using strictly $L$-monotone effective box volume $\eta_{\mathrm{eff}}$ on `Part B2`: $L^3\kappa_1(L) \le -0.119690800178521 < 0$ for all $L \in [6.500\times 10^6, \infty)$, compressing $L_1$ by $15.38\times$ over Round 21 ($1.000\times 10^8$), $1.046\times 10^{11}\times$ over Round 20 ($6.800\times 10^{17}$), and $3.954\times 10^{32}\times$ over Round 12 ($2.570\times 10^{39}$). |
| **Barrier Diagnostic & Bridge Plan** | `[diagnostic]` / `[open]` | Quantifies the exact theoretical floor of pointwise $(q_+, p_+)$ bounds on `Part B2` ($\iint(|\mathcal{E}_{00}| + |\mathcal{E}_{10}| + |I_{01}-I_{11}|) \approx 1.87$ at $L = 10^5$ vs. signed sum $\approx 0.38$) and lays out the validated bridge roadmap on the remaining 5.41-decade gap $(25.0,\; 6.500\times 10^6)$. |

---

## 2. Priority 0: Audit Hardening & Strict $L$-Monotonicity Proofs

### 2.1 Completion of Theorem I5 Step 3: Exact Vertex Check $\mu_2^\pm \in (-1, 1)$ (`[exact]`)

In Theorem I5 Step 3 (`docs/round21_pure_math_proofs.md`), at $(U_1, V_1, U_2, V_2) = (T_-, 0, T_+, 0)$ we have $t_1 = r_1 = T_-/2$, $t_2 = r_2 = T_+/2$, and $Q(\mu_1, \mu_2) = B^2 - (A - s)^2 = a_2\mu_2^2 + a_1\mu_2 + a_0$ with $a_2 < 0$, $\Delta_{\mu_2} > 0$, and $Q(\mu_1, \pm 1) \le 0$ for all $\mu_1 \in (-1, 1)$ and $0 < s < T_- T_+ e^{-\chi} = v(1 - u)$. To verify that both roots $\mu_2^\pm$ lie strictly inside $(-1, 1)$ (rather than both $> 1$ or both $< -1$), we compute the exact parabola vertex $\mu_2^*(s) := -a_1 / (2 a_2)$ (verified symbolically in `scripts/task1_round22_cert.py` Part 1, `diff == 0`):

$$
\mu_2^*(s) = \frac{\mu_1\cosh\chi + \sinh\chi}{\cosh\chi + \mu_1\sinh\chi}\left(1 - \frac{2s}{T_- T_+(\cosh\chi + \mu_1\sinh\chi)}\right).
$$

For all $\mu_1 \in (-1, 1)$ and $\chi \ge 0$:
1. The relativistic velocity-addition factor satisfies $\left|\frac{\mu_1\cosh\chi + \sinh\chi}{\cosh\chi + \mu_1\sinh\chi}\right| < 1$, because $(\cosh\chi + \mu_1\sinh\chi)^2 - (\mu_1\cosh\chi + \sinh\chi)^2 = (1 - \mu_1^2) > 0$.
2. Since $\cosh\chi + \mu_1\sinh\chi > e^{-\chi}$ and $0 < s < T_- T_+ e^{-\chi}$, we have $0 < \frac{2s}{T_- T_+(\cosh\chi + \mu_1\sinh\chi)} < 2$, so $\left|1 - \frac{2s}{T_- T_+(\cosh\chi + \mu_1\sinh\chi)}\right| < 1$.

Hence $|\mu_2^*(s)| < 1$, and because $a_2 < 0$, $\Delta_{\mu_2} > 0$, and $Q(\mu_1, \pm 1) \le 0$, both roots $\mu_2^\pm$ lie strictly in $(-1, 1)$ on an open neighborhood of $(T_-, 0, T_+, 0)$. $\square$

### 2.2 Tightened `Part B2` `eps_I5` Activation Guard & $L$-Monotonicity (`[bound]`)

On a `Part B2` box with fixed-ratio parameters $\lambda := (r_a c_a)^2$ and $t_{c,\min}(L) = \lambda\, t_{0,z}(L)$ where $t_{0,z}(L) = t_{0,z}(L_1) + \ln(L/L_1)$, the dominant exponential-polynomial factor in $\varepsilon_{\mathrm{I5}}(L, t_{c,\min}, C_E^{\mathrm{lo}}(v_b), C_E^{\mathrm{hi}}(v_b))$ is $L^{1/4} t_{c,\min}^{7/2} e^{-t_{c,\min}}$ (using $v_b(L) \sim L^{-1/4}$). Differentiating its logarithm with respect to $\ln L$ gives:

$$
\frac{\mathrm{d}}{\mathrm{d}(\ln L)}\!\left[\frac{1}{4}\ln L + \frac{7}{2}\ln(\lambda t_{0,z}) - \lambda t_{0,z}\right] = \frac{1}{4} + \frac{7}{2}\frac{\lambda}{t_{c,\min}} - \lambda = \frac{1}{4} - \lambda\!\left(1 - \frac{3.5}{t_{c,\min}}\right).
$$

Under the tightened activation guard $t_{c,\min} \ge 14$ and $\lambda = (r_a c_a)^2 \ge 0.5$, this derivative is bounded above by $0.25 - 0.5(1 - 3.5/14) = -0.125 < 0$ for all $L \ge L_1$, making the `Part B2` intersection with Corollary I5a strictly decreasing in $L$.

Furthermore, in the analytic boundary-layer bound `B_Sii_R21_iv` / `B_Sii_R22_analytic_iv` on any fixed-$r$ shell with $v_b(L) = r_b v_c(L)$, $o_b(L) = c_b v_c(L)$, $\varepsilon(L) = \frac{v_b}{1 - v_b}$, and $\lambda_{\mathrm{hi}}(L) = \sqrt{L}\,v_b o_b = r_b c_b\sqrt{t_{0,z}(L)}$:
1. Both $\varepsilon(L)$ and $\varepsilon(L)\,\lambda_{\mathrm{hi}}(L) \propto L^{-1/4} t_{0,z}(L)^{3/4}$ are strictly decreasing in $L$ (as $\frac{\mathrm{d}}{\mathrm{d}(\ln L)}[-\frac{1}{4}\ln L + \frac{3}{4}\ln t_{0,z}] = -\frac{1}{4} + \frac{3}{4 t_{0,z}} < 0$ for all $t_{0,z} > 3$), and $\lambda_{\mathrm{lo}}(L) = r_a c_a\sqrt{t_{0,z}(L)}$ is strictly increasing in $L$.
2. Because `E10_G` and `I01_G` are exact integrals of pointwise minima $\min(A(s), B(s))$ whose branches scale as $\varepsilon \lambda_{\mathrm{hi}}$ (or $\varepsilon^2\lambda_{\mathrm{hi}}$) and $\varepsilon\ln(1/\varepsilon)$ (or $\varepsilon^2\ln(1/\varepsilon)$), and `E00` scales as $\varepsilon\ln(1/\varepsilon)$ and $\varepsilon\lambda_{\mathrm{hi}}$, every term in `E10_G`, `I01_G`, and `E00` is strictly decreasing in $L$ for all $L \ge L_1$. $\square$

---

## 3. Sharpened Corollary I5a-R22 (`[bound]`)

### 3.1 Exact $u$-Maxima for $C_E^{\mathrm{lo}}(v)$ and $C_E^{\mathrm{hi}}(v)$

From Round 21 Section 4 Step 1, $E(\tau; c) \le \frac{24 u v}{\tau^2} I_{\mathrm{lo}}(u)$ on $(0, \sqrt{uv}]$ and $E(\tau; c) \le \frac{24 u v}{\tau^2} I_{\mathrm{hi}}(u)$ on $(0, 1]$, where:

1. **Exact $C_E^{\mathrm{lo}}(v)$**: $I_{\mathrm{lo}}(u) = \int_0^{2/u}\mathrm{d}x\int_0^\infty \min\!\big(1, \frac{3}{(x+y-1)^2}\big)\,\mathrm{d}y$. For $2/u \le 1 + \sqrt{3}$, $u I_{\mathrm{lo}}(u) = 2(1 + 2\sqrt{3} - 1/u)$, which is strictly increasing in $u$ and attains its maximum $4\sqrt{3}$ at $u = 1$. For $u < \frac{2}{1+\sqrt{3}}$, $u I_{\mathrm{lo}}(u) = u\big(5 + 2\sqrt{3} + 3\ln\frac{2/u - 1}{\sqrt{3}}\big) < 4\sqrt{3}$ (verified on 50,000 samples in `scripts/task1_round22_cert.py`, Ineq. R22-1a). Multiplying by $24 v$ yields:

$$
C_E^{\mathrm{lo}}(v) := \min\!\big(12,\; 96\sqrt{3}\,v\big) \approx \min(12,\; 166.277\,v).
$$

2. **Exact $C_E^{\mathrm{hi}}(v)$**: $I_{\mathrm{hi}}(u) = \int_0^{2/u}\mathrm{d}x\int_0^\infty \min\!\big(1, \frac{12}{(x+y)^2}\big)\,\mathrm{d}y$. For $2/u \le 2\sqrt{3}$ ($u \ge 1/\sqrt{3}$), $u I_{\mathrm{hi}}(u) = 8\sqrt{3} - 2/u \le 8\sqrt{3} - 2$ (at $u = 1$); for $u < 1/\sqrt{3}$, $u I_{\mathrm{hi}}(u) = 12 u(1 + \ln\frac{1}{\sqrt{3}u}) \le 4\sqrt{3} < 8\sqrt{3} - 2$ (Ineq. R22-1b). Multiplying by $24 v$ yields:

$$
C_E^{\mathrm{hi}}(v) := \min\!\big(12,\; (192\sqrt{3} - 48)\,v\big) \approx \min(12,\; 284.554\,v).
$$

### 3.2 Sharpened Signed Lagrange Bound & $\Phi_{\mathrm{bl}}$ Upper Bound

For $p(r s_c) = y_0(r - 1)(2r - 1) - y_1\cdot 4r(r - 1) + y_2\cdot r(2r - 1)$ with $y_0, y_1, y_2 \in [0, B]$ and $r = \sqrt{t/t_c} \ge 1$, the positive and negative contributions satisfy $(r - 1)(2r - 1) + r(2r - 1) = (2r - 1)^2$ and $4r(r - 1) \le (2r - 1)^2$ for all $r \ge 1$. Since $4r \ge 4$, we have $(2r - 1)^2 = 4r^2 - 4r + 1 \le 4r^2 - 3 = 4 t/t_c - 3$ (Ineq. R22-2). Substituting into Corollary I5a yields:

$$
\varepsilon_{\mathrm{I5}}^{\mathrm{R22}}(L, t_c, C_E^{\mathrm{lo}}, C_E^{\mathrm{hi}}) := \sqrt{L}\frac{C_E^{\mathrm{hi}}}{4\sqrt{t_c}} I_1(t_c) + \frac{\sqrt{L}}{4} B(s_c)\!\left(\frac{4 I_2(t_c)}{t_c^{3/2}} - \frac{3 I_1(t_c)}{\sqrt{t_c}}\right) + 3\!\left(\ln(L)\,I_1(t_c) + \frac{I_2(t_c)}{t_c}\right).
$$

For the boundary-layer function $\Phi_{\mathrm{bl}}(\pi_0, \rho)$ with $X := \pi_0\min(1, \rho) \ge X_{\mathrm{lo}}$, the exact Round 20 bound $|\Phi_{\mathrm{bl}}(\pi_0, \rho) - 1| \le e^{-X_{\mathrm{lo}}^2}(12 + 3/X_{\mathrm{lo}})$ (for $X_{\mathrm{lo}} > 1$) combined with the global ceiling $2\Theta_{\mathrm{BL}} = 1.627$ yields the strictly $L$-monotone two-sided bracket:

$$
\max\!\big(0,\; 1 - e^{-X_{\mathrm{lo}}^2}(12 + 3/X_{\mathrm{lo}})\big) \le \Phi_{\mathrm{bl}}(\pi_0, \rho) \le \min\!\big(2\Theta_{\mathrm{BL}},\; 1 + e^{-X_{\mathrm{lo}}^2}(12 + 3/X_{\mathrm{lo}})\big). \qquad \square
$$

---

## 4. Proof of Theorem L8b-R22: Complete-the-Square $T_3/T_4$ IBP & Strictly $L$-Monotone $(s, x)$ Box Reduction (`[bound]`)

Define the non-increasing kernel envelopes $T_{k,\mathrm{env}}(z) := \sup_{y \ge z} |T_k(y)|$ for $k \in \{2, 3, 4\}$ (where $T_2 = -T_3' = T_4''$), and $N_0(z) := \int_z^\infty T_{3,\mathrm{env}}(y)\,\mathrm{d}y$, $L_0(z) := \int_z^\infty T_{2,\mathrm{env}}(y)\,\mathrm{d}y$, $J_1(z) := \int_z^\infty y|T_2(y)|\,\mathrm{d}y$. All envelopes and tail integrals are precomputed as strictly outward-rounded, non-increasing 1,601-point tables on $[0, 8]$ in pure 45-digit `mpmath.iv` (`scripts/task1_round22_cert.py` Part 2).

Change variables from $(q_+, p_+) \in (0, u) \times (0, o)$ (where $o := 1 - u$) to the dimensionless coordinates

$$
s := \frac{p_+}{o} \in (0, 1), \qquad x := \frac{1 - s}{\varepsilon}\frac{q_+}{p_+} \in (0, \infty), \qquad q_+ = \frac{\varepsilon o s}{1 - s} x, \qquad \frac{\mathrm{d}q_+\,\mathrm{d}p_+}{P^2} = \frac{\varepsilon(1 - s)}{s(1 - s + \varepsilon x)^2}\,\mathrm{d}x\,\mathrm{d}s,
$$

with $a := 1 - s$, $D := a + \varepsilon x$, $\lambda := \sqrt{L}\,v o \in [\lambda_{\mathrm{lo}}, \lambda_{\mathrm{hi}}]$. In these coordinates, $a_{\mathrm{disk}}^2/b_{\mathrm{disk}}^2 = (1 - q_+/u)/x$, so $x = 1$ separates $\mathcal{G}_1 := \{x \in (0, 1]\}$ from $\mathcal{G}_1^c := \{x \in (1, \infty)\}$, and on $\mathcal{G}_1^c$ ($x = (1 + w)^2$, $w > 0$) we have $A \ge \lambda_{\mathrm{lo}}\,s\,w^2$.

### 4.1 Exact $T_3$ IBP for $\mathcal{E}_{10}$ & 1-Line $\frac{2}{\pi}\arcsin$ Bound on $\mathcal{G}_1$

For fixed $(q_+, p_+)$ and $r_1 = R_1\sqrt{1 - t}$ ($t \in [0, 1]$, $d := \frac{p_+}{q_+} r_1$, $c_1 := \Lambda_- P t$, $k := \sqrt{L}\frac{q_+}{p_+}$, $y_{\min} = k(d - R_2)^2$, $y_{\max} = k(d + R_2)^2$), integrating $T_2(\sqrt{L}\,x_{10}) = -\frac{\mathrm{d}}{\mathrm{d}y}T_3(y + c_1)$ by parts over $|\mathbf{p}_\perp| > R_2$ gives the exact identity:

$$
\int_{|\mathbf{p}_\perp| > R_2} T_2(\sqrt{L}\,x_{10})\,\mathrm{d}^2\mathbf{p}_\perp = \frac{\pi p_+}{\sqrt{L}\,q_+}\left[\mathbf{1}_{d > R_2} T_3(c_1) + \frac{1}{\pi}\int_{y_{\min}}^{y_{\max}} \mu_d(y)\,T_3(y + c_1)\,\mathrm{d}y\right], \qquad \mu_d(y) := \frac{y + k(R_2^2 - d^2)}{2 y\sqrt{(y_{\max} - y)(y - y_{\min})}}.
$$

- **On $\mathcal{G}_1^c$ ($x > 1$, so $d < R_2$ for all $t \in [0, 1]$)**: $\frac{1}{\pi}\mu_d(y)\,\mathrm{d}y$ is a probability measure on $[y_{\min}, y_{\max}] \subseteq [A, \infty)$, so integrating over $t \in [0, 1]$ gives:

$$
|\mathcal{E}_{10}(q_+, p_+)| \le 144\,\frac{p_+(1 - q_+/u)}{P^3}\min\!\big(N_0(A),\; \Lambda_- P\,T_{3,\mathrm{env}}(A)\big).
$$

- **On $\mathcal{G}_1$ ($x \le 1$)**: Integrating $\mathbf{1}_{d > R_2} T_3(\Lambda_- P t)$ over $t \in [0, t_*]$ yields $|T_4(\Lambda_- P t_*)|/(\Lambda_- P) \le T_{4,\sup}/(\Lambda_- P)$. For the boundary integral, $\frac{1}{\pi}\int_{y_{\min}}^{y_{\max}} |\mu_d(y)|\,\mathrm{d}y = \frac{2}{\pi}\arcsin(R_2/d)$ when $d > R_2$ and $1$ when $d \le R_2$. Letting $r_{1,\mathrm{lo}} := \max(0, 1 - \frac{o_{\mathrm{hi}}}{1 - o_{\mathrm{hi}}}\frac{\varepsilon s x}{1 - s}) \le 1 - q_+/u$, for any $x < r_{1,\mathrm{lo}}$ set $c_0 := (x/r_{1,\mathrm{lo}})^{1/4} \in (0, 1)$ and $t_0 := \max(0, 1 - x/(r_{1,\mathrm{lo}} c_0^2))$. Then $w_{\mathrm{arc}}(t) \le \alpha_0 + (1 - \alpha_0)\mathbf{1}_{t \ge t_0}$ with $\alpha_0 := \frac{2}{\pi}\arcsin(c_0)$, giving the 1-line strictly $L$-monotone bound (Ineq. R22-5):

$$
\Lambda_- P \int_0^1 w_{\mathrm{arc}}(t)\,T_{3,\mathrm{env}}(\Lambda_- P t)\,\mathrm{d}t \le \alpha_0 N_0(0) + (1 - \alpha_0) N_0(\lambda_{\mathrm{lo}} s t_0),
$$

so $|\mathcal{E}_{10}| \le 144\frac{p_+}{P^3}\min\!\big(T_{4,\sup} + \alpha_0 N_0(0) + (1-\alpha_0)N_0(\lambda_{\mathrm{lo}} s t_0),\; 2\Lambda_- P\,T_{3,\sup}\big)$.

### 4.2 Exact Complete-the-Square $T_3$ IBP for $I_{01} - I_{11}$

For fixed $(q_+, p_+)$ and $\mathbf{q}_\perp \in B_{R_1}$ ($r_1 = |\mathbf{q}_\perp|$), completing the square in $\mathbf{p}_\perp$ gives the exact identity:

$$
x_{01} = C_0(r_1) - \beta\left|\mathbf{p}_\perp + \frac{1}{\beta}\mathbf{q}_\perp\right|^2, \qquad \beta := \frac{p_+ + s q_+}{p_+(1 - s)} > 0, \qquad C_0(r_1) := \left(\frac{p_+}{q_+} + \frac{1}{\beta}\right)r_1^2 + P(1 - v) \ge P(1 - v).
$$

Integrating $T_2(\sqrt{L}\,x_{01}) = \frac{\mathrm{d}}{\mathrm{d}u}T_3(\sqrt{L}C_0 - u)$ over $|\mathbf{p}_\perp| \le R_2$ by parts (with $d_2 := r_1/\beta$, $u_{\min} = \sqrt{L}\beta(R_2 - d_2)^2$, $u_{\max} = \sqrt{L}\beta(R_2 + d_2)^2$) yields the exact identity (verified to $1.04\times 10^{-16}$ in `scripts/task1_round22_cert.py` Part 3):

$$
\int_{|\mathbf{p}_\perp| \le R_2} T_2(\sqrt{L}\,x_{01})\,\mathrm{d}^2\mathbf{p}_\perp = \frac{\pi}{\sqrt{L}\,\beta}\left[-\mathbf{1}_{d_2 < R_2} T_3(\sqrt{L}C_0) + \frac{1}{\pi}\int_{u_{\min}}^{u_{\max}} \nu(u)\,T_3(\sqrt{L}C_0 - u)\,\mathrm{d}u\right],
$$

where $\frac{1}{\pi}\int_{u_{\min}}^{u_{\max}} |\nu(u)|\,\mathrm{d}u \le 1$ and $\sqrt{L}C_0 - u \ge A$ everywhere on $[u_{\min}, u_{\max}]$ (since $x_{01} = x_{00}$ on $|\mathbf{p}_\perp| = R_2$). Because $x_{11} = x_{01} + P v t_1$ shifts every argument by $c_1 = \Lambda_- P t_1$ independently of $\mathbf{p}_\perp$, integrating over $|\mathbf{q}_\perp| \le R_1$ yields both the $T_3/N_0$ branch and the $T_2$-difference branch (using $|T_3(z) - T_3(z + c_1)| \le c_1 T_{2,\mathrm{env}}(z)$ and $\int_0^1 t_1\,\mathrm{d}t_1 = \frac{1}{2}$):

$$
|I_{01} - I_{11}| \le 144\frac{q_+ p_+(1 - s)}{P^2(p_+ + s q_+)}\min\!\left[\Lambda_-(T_{3,\mathrm{env}}(A) + T_{3,\mathrm{env}}(\Lambda_+ P)) + \min\!\Big(\Lambda_-(T_{3,\mathrm{env}}(A) + T_{3,\mathrm{env}}(\Lambda_+ P)),\; \frac{N_0(A) + N_0(\Lambda_+ P)}{P}\Big),\;\; \frac{1}{2}\Lambda_-^2 P(T_{2,\mathrm{env}}(A) + T_{2,\mathrm{env}}(\Lambda_+ P))\right],
$$

intersected with the separate bound $144\frac{q_+(1 - s)}{P^3}\cdot 2 J_1(A)$.

### 4.3 Exact $T_4$ IBP for $\mathcal{E}_{00}$ & Combined $\mathcal{E}_{10} - \mathcal{E}_{00}$ Difference Bound

In $\mathcal{E}_{00}(q_+, p_+) = -\frac{144}{\pi P^2}\int_{y_{\min}}^{y_{\max}} w(y)\,T_3(y)\,\mathrm{d}y$ with $w(y) = \frac{\sqrt{(y_{\max} - y)(y - y_{\min})}}{2y}$, $w$ vanishes at both endpoints and is unimodal with unique maximum $w_{\max} = \frac{a_{\mathrm{disk}} b_{\mathrm{disk}}}{|a_{\mathrm{disk}}^2 - b_{\mathrm{disk}}^2|}$. Integrating by parts via $T_3 = -T_4'$ yields $\int_{y_{\min}}^{y_{\max}} w'(y)\,T_4(y)\,\mathrm{d}y$, giving:

$$
|\mathcal{E}_{00}(q_+, p_+)| \le \frac{144}{\pi P^2}\frac{2 a_{\mathrm{disk}} b_{\mathrm{disk}}}{|a_{\mathrm{disk}}^2 - b_{\mathrm{disk}}^2|}\,T_{4,\mathrm{env}}(y_{\min}),
$$

intersected with Bound D ($144\Lambda_-\frac{p_+}{P^2} T_{3,\mathrm{env}}(y_{\min})$). In $(s, x)$ coordinates, $\frac{2 a_{\mathrm{disk}} b_{\mathrm{disk}}}{|a_{\mathrm{disk}}^2 - b_{\mathrm{disk}}^2|} \le \frac{2\sqrt{x}}{x - 1}$ on $x > 1$ and $\le \frac{2\sqrt{r_{1,\mathrm{lo}} x}}{r_{1,\mathrm{lo}} - x}$ for $x < r_{1,\mathrm{lo}}$.

Simultaneously, because $\mathcal{E}_{10}$ and $\mathcal{E}_{00}$ share the exact same domain $\{|\mathbf{q}_\perp| \le R_1, |\mathbf{p}_\perp| > R_2\}$ with $x_{10} - x_{00} = P v t$, applying $|T_3(y + c_1) - T_3(y)| \le c_1 T_{2,\mathrm{env}}(y)$ gives the combined small-$s$ difference bound:

$$
|\mathcal{E}_{10}(q_+, p_+) - \mathcal{E}_{00}(q_+, p_+)| \le \begin{cases} 144\Lambda_-^2 \frac{p_+}{P}\cdot \frac{1}{2} T_{2,\mathrm{env}}(A) & (x > 1), \\ 144\Lambda_-^2 \frac{p_+}{P}\cdot T_{2,\sup} & (x \le 1). \end{cases}
$$

### 4.4 Strictly $L$-Monotone $(s, x)$ Box Suprema & Analytic Strips

On any box $[s_a, s_b] \times [x_a, x_b] \subset [s_{\min}, 1 - s_{\mathrm{top}}] \times [0, (1 + w_{\max})^2]$ ($a = 1 - s \in [a_a, a_b]$), we write every rational factor in terms of $u := \varepsilon x / a \in (0, \varepsilon_1 x_b / a_a]$:

$$
\frac{x^q a^m \varepsilon^p}{(a + \varepsilon x)^k} = a^{m + p - k} x^{q - p}\frac{u^p}{(1 + u)^k} \qquad (u_{\mathrm{opt}} = \min(u_{\mathrm{hi}}, p/(k - p))),
$$

factoring out $\lambda_{\mathrm{hi}}\varepsilon^{0.2}$ (strictly decreasing in $L$ for all $t_{0,z} > 11$) or $\lambda_{\mathrm{hi}}^2\varepsilon$ (strictly decreasing for $t_{0,z} > 5$) wherever $\lambda_{\mathrm{hi}}$ appears (Ineqs. R22-3 and R22-4a/4b). The three exterior strips ($s \in [0, 0.001]$, $s \in [0.999, 1]$, and $w \ge 20$) are bounded analytically in closed form (`strip_lo`, `strip_hi`, `tail_x` in `scripts/task1_round22_cert.py`). For `Part A` and `Part B1` (where $v \le 0.004$), we also intersect with the closed-form pure $O(\varepsilon\ln(1/\varepsilon))$ bound `B_Sii_R22_analytic_iv`. $\square$

---

## 5. Proof of Theorem 4.12-R22: Certified Tail $L \ge 6.500\times 10^6$ (`[bound]`)

For all $L \ge L_1^{\mathrm{R22}} := 6.500\times 10^6$, set $t_{0,z}(L) := 21.3 + \ln(L/L_1)$, $t_{0,n}(L) := 27.3 + \ln(L/L_1)$, $\eta(L) := \sqrt{t_{0,z}(L)/L}$, $v_c(L) := \sqrt{\eta(L)}$, $\eta_n(L) := \sqrt{t_{0,n}(L)/L}$, $v_{c,n}(L) := \sqrt{\eta_n(L)}$, and fixed constant $r_{\min} := 2 v_c(L_1)$:

1. **Zone 1 ($L s_c^2 \ge t_{0,n}(L)$)** & **Zone 2 ($t_{0,z}(L) \le L s_c^2 < t_{0,n}(L)$)**: Using Corollary I5a-R22, $\varepsilon_{\mathrm{I5}}^{\mathrm{R22}}(L, t_{0,z}, C_E^{\mathrm{lo}}(v_{c,n}), C_E^{\mathrm{hi}}(v_{c,n})) \le 0.361889 < 1$ (making Zone 2 $\le 0$) and $\varepsilon_{\mathrm{I5}}^{\mathrm{R22}}(L, t_{0,n}, 12, 12) \le 0.00277408$, yielding a strictly decreasing Zone 1 contribution $\le -2.670787$.
2. **Strictly $L$-Monotone Effective Volume on `Part B2`**: On each fixed-$(r, c)$ box $[r_a v_c, r_b v_c] \times [c_a v_c, c_b v_c]$ with $s_{ov} := r_a + c_a$, the exact measure satisfies $24(1 - o - v)^2\,\mathrm{d}o\,\mathrm{d}v \le 24(c_b - c_a)(r_b - r_a)\,v_c^2(1 - s_{ov} v_c)^2$. Because $x \mapsto x(1 - s_{ov} x)$ is strictly increasing on $[0, \frac{1}{2 s_{ov}}]$ with global maximum $\frac{1}{4 s_{ov}}$, setting (Ineq. R22-6):

$$
\eta_{\mathrm{eff}}(L) := \begin{cases} \big(v_c(L)(1 - s_{ov} v_c(L))\big)^2 & \text{if } s_{ov} v_c(L) \le \frac{1}{2}, \\ \frac{1}{16 s_{ov}^2} & \text{if } s_{ov} v_c(L) > \frac{1}{2}, \end{cases}
$$

provides a strictly $L$-monotone upper bound on the box volume that cuts `Part B2` volume by $1.3\times$–$1.6\times$ relative to the crude $24\eta$ bound.
3. **Official 45-Digit `mpmath.iv` Certificate (`scripts/task1_round22_cert.py` Part 4)**:

$$
L^3\kappa_1(L) \le \underbrace{0.237644}_{\text{Part A}} + \underbrace{0.217920}_{\text{Part B1}} + \underbrace{2.095532}_{\text{Part B2}} \underbrace{- 2.670787}_{\text{Zone 1}} = -0.119690800178521 < 0 \qquad \forall\,L \in [6.500\times 10^6,\;\infty). \qquad \square
$$

---

## 6. Epistemic Assessment of the $10^5$–$10^4$ Barrier (`[diagnostic]`) & Compact Bridge Roadmap (`[open]`)

### 6.1 Why Pointwise-$(q_+, p_+)$ Bounds Plateau Around $L \sim 10^6$ (`[diagnostic]`)

Direct numerical evaluation of the exact signed and unsigned $(q_+, p_+)$ integrands on `Part B2` ($v = o = 0.8 v_c$) reveals the exact structural floor of the current decomposition:

| $L$ | $v = o$ | Signed $-\mathcal{E}_{00} + \mathcal{E}_{10} - (I_{01}-I_{11})$ | Pointwise floor $\iint(|\mathcal{E}_{00}| + |\mathcal{E}_{10}| + |I_{01}-I_{11}|)$ | Required avg. $D_2$ for $L^3\kappa_1 < 0$ |
|---|---|---|---|---|
| $10^7$ | $0.0293$ | $-0.118$ | $1.085$ ($0.594 + 0.449 + 0.042$) | $< 5.38$ |
| $10^6$ | $0.0521$ | $-0.240$ | $1.416$ ($0.762 + 0.580 + 0.074$) | $< 3.90$ |
| $10^5$ | $0.0927$ | $-0.383$ | $1.873$ ($0.971 + 0.740 + 0.162$) | $< 2.30$ |

At $L = 10^5$, the true signed error is only $-0.383$, yet even the exact $L^1$ norm $\iint(|\mathcal{E}_{00}| + |\mathcal{E}_{10}| + |I_{01}-I_{11}|)$ is $1.873$, and any triangle-inequality envelope bound inside the $(r_1, r_2, \phi)$ integrals sits at $D_2 \sim 10$–$15$. Driving the semi-infinite tail below $10^5$ requires either:
1. A direct **one-sided lower bound** $\varphi_L(c) \ge -c_0$ (with $c_0 \lesssim 1$) on `Part B2`, which eliminates the asymmetric negative branch $\varphi_L(\varphi_L - 4)$ (which is $2.7\times$–$4.2\times$ larger than the positive branch at $D_2 \in [3, 5]$), or
2. A **signed integration-by-parts** in $q_+$ capturing the $5\times$ sign cancellation across $a/b \in [0.5, 2.0]$.

### 6.2 Compact Bridge Design for $[25.0,\; 6.500\times 10^6]$ (`[open]`)

The remaining global gap for Task 1 ($\kappa_1(L) < 0$ for all $L \in (0, \infty)$) is now **$(25.0,\; 6.500\times 10^6)$** ($5.41$ decades, down from $6.60$ decades in Round 21 and $16.43$ decades in Round 20). To close this compact interval in Round 23:
1. **Validated $L$-Lipschitz / Monotonicity Covering**: Partition $[25.0,\; 6.500\times 10^6]$ into geometric intervals $[L_k, L_{k+1}]$ ($L_{k+1}/L_k \approx 1.05$–$1.10$, requiring $\sim 140$–$260$ nodes).
2. **Exact 1D/2D Interval Quadrature for $L^3\kappa_1(L)$**: Express $\kappa_1(L)$ via the exact 4D/2D kernel or hyperboloid proper-time integral $E(\tau; c)$ (using Theorem I5's exact zero-remainder Laurent polynomial on $(0, \sqrt{s_{\mathrm{crit}}})$ so that $E(\tau; c)$ needs quadrature only on $[\sqrt{s_{\mathrm{crit}}}, 1]$), combined with explicit $L$-derivative bounds $|\frac{\mathrm{d}}{\mathrm{d}L}(L^3\kappa_1(L))|$ on each $[L_k, L_{k+1}]$.

---

## 7. Updated Global Status (Post-Round 22)

| Task | Status Post-R22 | Remaining Frontier |
|---|---|---|
| **Priority 0 (Audit & Hygiene)** | `[exact]` / `[bound]` (closed) | $\mu_2^*(s) \in (-1, 1)$ proved; `tc_min >= 14 and fac_rc^2 >= 0.5` guard enforced; `scripts/`-only hygiene |
| **P1a (Semi-infinite tail)** | `[bound]` (Theorem 4.12-R22) | Certified $L^3\kappa_1(L) \le -0.119691 < 0$ for all $L \in [6.500\times 10^6, \infty)$ ($15.38\times$ tighter than R21) |
| **P1b (Compact bridge)** | `[open]` | Reduced from $(25.0, 1.000\times 10^8)$ to **$(25.0,\; 6.500\times 10^6)$** ($5.41$ decades) |
| **P2, P3, P4** | `[open]` | Unchanged |
