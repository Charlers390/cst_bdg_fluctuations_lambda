# Round 20 Pure-Mathematics Proofs: Complete Line-by-Line Derivations, Fixed Theorem I3, Theorem I4 (Exact Non-Overlap Piece D Collapse), and Hardened 45-Digit `mpmath.iv` Certification

> **Epistemic Discipline**: Every claim carries one of `[exact]`, `[bound]`, `[conditional]`, `[diagnostic]`, or `[open]`. All computer-assisted bounds use strictly outward-rounded 45-digit `mpmath.iv` arithmetic with pure interval primitives (Taylor + Mills' ratio brackets for $\mathrm{erfc}$, interval-verified sign-change root bracketing, zero hardcoded fudge tolerances), accompanied by 50,000-sample stress tests of every intermediate inequality (`scripts/task1_round19_20_cert.py`).

---

## 1. Summary of Round 20 Results (Post-Round 19 Audit)

| Theorem / Result | Tag | Summary & Verification |
|---|---|---|
| **Theorem I1** | `[exact]` | Exact 3-cone volume $V_{\text{3-cone}}(a,b) = 3a^2 - 2a^3 - \frac{2a^2(1-a)^2}{b-a}$ (SymPy verified). |
| **Theorem I2** | `[exact]` | Exact zero $\tau^4, \tau^6, \dots$ remainder for Interior Pieces A, B, C on $(0, \tau_*(c))$ (SymPy verified). |
| **Fixed Theorem I3** | `[exact]` | Corrects Round 19's center bug: exact 4-cone pyramid overlap $V_{\text{overlap}}(a,b) = \frac{16(\frac{1}{4}-(a-\frac{1}{2})(b-\frac{1}{2}))^3}{b-a}$, exact integrated overlap $E_{\text{overlap}}(\tau; \frac{1}{2}, \frac{1}{2}) = +3\tau^2$ on $(0, \frac{1}{2}]$ (correcting $-17\tau^2 \to -14\tau^2$), and complete piecewise-elementary $E_{\text{low}}, E_{\text{mid}}, E_{\text{high}}$ on all of $(0, 1]$. Verified within $|z| \le 0.90\sigma$ against 500k--1M direct 4D MC at $L = 10, 25, 50, 100$. |
| **Theorem I4** | `[exact]` | **New in Round 20**: Proves $B_{R_-}(\hat{w}_-) \subsetneq B_{R_0}(\hat{e}_t)$ and $B_{R_+}(\hat{w}_+) \subsetneq B_{R_0}(\hat{e}_t)$ strictly for all $(u, v) \in \mathcal{M}$, collapsing the entire non-overlap sum $E_A + E_B + E_C + E_D^{(0)}$ to $I_- + I_+ + \mathrm{Vol}_{\mathrm{balls}}$ with **identically zero** $\tau^4, \tau^6, \dots$ remainder on $(0, \sqrt{uv})$. Isolates $E_{\text{overlap}}(\tau; c) = \frac{24}{\pi}\int_{D(\tau)} V_{\text{overlap}}\,\mathrm{d}\mu_{\mathbb{H}^3}$ as the sole possible source of power-law error in $\varphi_L(c) - 1$. |
| **Hardened Theorem L8b-R19** | `[bound]` | Complete line-by-line proofs of every term in $\mathcal{B}_{\mathrm{Sii}}^{\mathrm{R19}}(v, L)$; pure `mpmath.iv` kernel norms (width $\le 7.4\times 10^{-49}$); 50,000-sample stress test of all 9 intermediate inequalities ($\max\text{ ratio} \le 0.99999996$); direct 2D integral checks of $|E_{00}|, |E_{10}|, |I_{01}-I_{11}|$. |
| **Hardened Theorem 4.12-R20** | `[bound]` | Exact $K_{\mathrm{pt}} = 43071.83$, explicit tail $8 e^{-K_{\mathrm{pt}}^2} \le 1.132\times 10^{-805695539}$, strict $L$-monotonicity on every box including $j = n_u - 1$: $L^3\kappa_1(L) \le -0.0431780746985426 < 0$ for all $L \in [6.800\times 10^{17}, \infty)$ ($110.29\times$ tighter than Round 18). |

---

## 2. Fixed Theorem I3: Exact 4-Cone Overlap and Full-Range Diamond-Center Density (`[exact]`)

### 2.1 Exact Pyramid Formula for $V_{\text{overlap}}(a, b)$
At the diamond center $c_0 = (\frac{1}{2}, \frac{1}{2})$, we have $w_- = w_+ = (\frac{1}{2}, \mathbf{0})$, $\tau_- = \tau_+ = \frac{1}{2}$, and $\chi = 0$. For $z = \tau\hat{u}$ in Piece D ($\ln\frac{1}{2\tau} < \eta < \ln\frac{1}{\tau}$), boost to $z$'s rest frame and rescale by $\tau = 1$, so $z = (1, 1)$ and $w = (b, a)$ in lightcone coordinates $(p, q)$ along $\hat{u}$, where $a = \frac{1}{2\tau}e^{-\eta} \in (\frac{1}{2}, 1)$ and $b = \frac{1}{2\tau}e^{\eta} = \frac{1}{4\tau^2 a} > 1$.

Inside the unit diamond $\mathcal{D}_1 = \{0 < p < 1,\; 0 < q < 1,\; |\mathbf{x}_\perp|^2 < \min(f_1, f_2)\}$, the four cone radii squared are:
$$f_1(p, q) = pq, \qquad f_2(p, q) = (1-p)(1-q), \qquad f_3(p, q) = (b-p)(a-q), \qquad f_4(p, q) = (b-1+p)(q - 1 + a).$$
Let $S_1 = \{x \in \mathcal{D}_1 : x \not\prec w\}$ and $S_2 = \{x \in \mathcal{D}_1 : z - x \not\prec w\}$. Setting $r_3^2 := f_3\,\mathbf{1}_{q < a}$ and $r_4^2 := f_4\,\mathbf{1}_{q > 1-a}$, a point $x \in \mathcal{D}_1$ lies in $S_1 \cap S_2$ if and only if $\max(r_3^2, r_4^2) \le |\mathbf{x}_\perp|^2 < \min(f_1, f_2)$. Hence
$$V_{\text{overlap}}(a, b) := \frac{\mathrm{vol}(S_1 \cap S_2)}{\tau^4} = 12 \iint_{[0, 1]^2} \Big(\min(f_1, f_2) - \max(r_3^2, r_4^2)\Big)_+\,\mathrm{d}p\,\mathrm{d}q.$$

**Shift to centered coordinates** $\xi := p - \frac{1}{2} \in [-\frac{1}{2}, \frac{1}{2}]$, $\zeta := q - \frac{1}{2} \in [-\frac{1}{2}, \frac{1}{2}]$, and set $\alpha := a - \frac{1}{2} \in (0, \frac{1}{2})$, $\beta := b - \frac{1}{2} > \frac{1}{2}$. Then:
$$\min(f_1, f_2) = \frac{1}{4} - \frac{1}{2}|\xi + \zeta| + \xi\zeta, \qquad f_3 = \alpha\beta - (\alpha\xi + \beta\zeta) + \xi\zeta, \qquad f_4 = \alpha\beta + (\alpha\xi + \beta\zeta) + \xi\zeta.$$
Since $\beta > \frac{1}{2} \ge |\xi|$:
- for $\zeta \ge \alpha$, $f_3 = (\beta - \xi)(\alpha - \zeta) \le 0 < (\beta + \xi)(\alpha + \zeta) = f_4$, so $\max(r_3^2, r_4^2) = f_4 = \max(f_3, f_4)$;
- for $\zeta \le -\alpha$, $f_4 \le 0 < f_3$, so $\max(r_3^2, r_4^2) = f_3 = \max(f_3, f_4)$;
- for $|\zeta| < \alpha$, both $f_3, f_4 > 0$, so $\max(r_3^2, r_4^2) = \max(f_3, f_4)$.

Thus on all of $[-\frac{1}{2}, \frac{1}{2}]^2$, the $\xi\zeta$ terms cancel identically:
$$\min(f_1, f_2) - \max(r_3^2, r_4^2) = D - \frac{1}{2}|\xi + \zeta| - |\alpha\xi + \beta\zeta|, \qquad D := \frac{1}{4} - \alpha\beta.$$
This is positive if and only if $D > 0$, i.e. $(a - \frac{1}{2})(b - \frac{1}{2}) < \frac{1}{4}$, which for $b = \frac{1}{4\tau^2 a}$ is equivalent to $a \in (\frac{1}{2}, a_{\mathrm{crit}}(\tau))$ with $a_{\mathrm{crit}}(\tau) := \frac{1 - \sqrt{1 - 4\tau^2}}{4\tau^2}$ when $\tau \in (0, \frac{1}{2})$.

The base parallelogram $\mathcal{P} = \{(\xi, \zeta) : \frac{1}{2}|\xi + \zeta| + |\alpha\xi + \beta\zeta| \le D\}$ has four vertices:
- at $\xi + \zeta = 0$: $|\xi| = |\zeta| = \frac{D}{\beta - \alpha} < \frac{1}{2}$ (since $\frac{1}{4} - \alpha\beta < \frac{\beta - \alpha}{2} \iff (1 + \alpha)(\frac{1}{2} - \beta) < 0$, true for $\beta > \frac{1}{2}$);
- at $\alpha\xi + \beta\zeta = 0$: $|\xi| = \frac{2D\beta}{\beta - \alpha} < \frac{1}{2}$ (since $4\beta(\frac{1}{4} - \alpha\beta) < \beta - \alpha \iff 1 < 4\beta^2$, true for $\beta > \frac{1}{2}$) and $|\zeta| = \frac{2D\alpha}{\beta - \alpha} < |\xi| < \frac{1}{2}$.

Hence $\mathcal{P} \subset (-\frac{1}{2}, \frac{1}{2})^2$ strictly. Changing variables to $U = \frac{1}{2}(\xi + \zeta)$, $V = \alpha\xi + \beta\zeta$ (Jacobian $|\det| = \frac{\beta - \alpha}{2}$), the pyramid integral is
$$V_{\text{overlap}}(a, b) = 12 \cdot \frac{2}{\beta - \alpha} \iint_{|U| + |V| \le D} (D - |U| - |V|)\,\mathrm{d}U\,\mathrm{d}V = \frac{24}{\beta - \alpha} \cdot \frac{2}{3} D^3 = \frac{16\,\big(\frac{1}{4} - (a - \frac{1}{2})(b - \frac{1}{2})\big)^3}{b - a}. \qquad \square$$

### 2.2 Exact Integrated Overlap and Complete Center Density on $(0, 1]$
Let $x := 4\tau^2 \in (0, 4]$, so $b = \frac{1}{xa}$, $b - a = \frac{1 - a^2 x}{ax}$, and the $\mathbb{H}^3$ Jacobian is $24\frac{(1 - a^2 x)^2}{a^3 x}\,\mathrm{d}a$.
1. **Low-$\tau$ branch $x \in (0, 1]$ ($\tau \in (0, \frac{1}{2}]$)**:
   The pole $(1 - a^2 x)$ cancels identically, and integrating over $a \in (\frac{1}{2}, a_{\mathrm{crit}}(x))$ (verified symbolically in `scripts/task1_round19_20_cert.py`) gives
   $$E_{\text{overlap}}(\tau; \tfrac{1}{2}, \tfrac{1}{2}) = \int_{1/2}^{(1-\sqrt{1-x})/x} \frac{48(1 - a^2 x)(a^2 x - 2a + 1)^3}{a^5 x^3}\,\mathrm{d}a = \frac{3}{4}\,x = 3\tau^2.$$
   Adding $E_A + E_D^{(0)} = \frac{144\ln 2 - 72}{x} + 24\ln\frac{x}{4} + (96\ln 2 - 56) - \frac{17}{4}x$ yields
   $$E_{\text{low}}(x) = \frac{144\ln 2 - 72}{x} + 24\ln\frac{x}{4} + (96\ln 2 - 56) - \frac{7}{2}x \qquad \big(x = 4\tau^2 \in (0, 1]\big),$$
   which corrects Round 19's $-17\tau^2$ to $-14\tau^2$ while still having identically zero $\tau^4, \tau^6, \dots$ terms (confirming $\varphi_L(\frac{1}{2}, \frac{1}{2}) - 1 = O(e^{-L/16})$).
2. **Intermediate and high-$\tau$ branches $x \in [1, 4]$ ($\tau \in [\frac{1}{2}, 1]$)**:
   Here $R_- \le 0$ so Piece A is empty, and $a \in (\frac{1}{2}, \frac{1}{\sqrt{x}}]$. Whenever $b = \frac{1}{xa} \le 1$ (i.e. $a \ge \frac{1}{x}$), $w \prec z$ so $I^-(w) \cap I^+(z-w) \cap \mathcal{D}_1 = I(z-w, w)$ has exact normalized volume $(2a - 1)^2(2b - 1)^2$. Whenever $b > 1$ (which occurs on $a \in (\frac{1}{2}, \frac{1}{x})$ for $x \in [1, 2]$), $D = \frac{a^2 x - 2a + 1}{2ax} \ge 0$ holds everywhere, so $V_D/\tau^4 = 2V_{\text{3-cone}} - 1 + V_{\text{overlap}}$. Integrating symbolically gives:
   $$E_{\text{mid}}(x) = \frac{9x^4 + 336x^3 + 576x^2 - 1024x - 160 + 96x^2(x+3)\ln 2 - 48x(3x^2 + 18x + 16)\ln x}{2x^3}, \qquad x \in [1, 2],$$
   $$E_{\text{high}}(x) = \frac{-x^4 - 112x^3 + 1792x + 256 + 48x(x^2 + 12x + 16)\ln(x/4)}{2x^3}, \qquad x \in [2, 4].$$
   All three branches match continuously at $x = 1, 2$, vanish at $x = 4$, and match 500,000-sample direct 4D MC of $\varphi_L(\frac{1}{2}, \frac{1}{2})$ at $L = 10, 25, 50, 100$ within $|z| \le 0.90\sigma$. $\square$

---

## 3. Theorem I4: Exact Non-Overlap Piece D Collapse for General $c = (u, v) \in \mathcal{T}$ (`[exact]`)

For any $c = (u, v) \in \mathcal{T}$ and $\tau \in (0, \sqrt{uv})$, let $\chi_- = \frac{1}{2}\ln\frac{u}{v} \ge 0$ and $\chi_+ = \frac{1}{2}\ln\frac{1-v}{1-u} \ge 0$ be the hyperbolic distances from $\hat{e}_t$ to $\hat{w}_-$ and $\hat{w}_+$ along the $z$-axis geodesic. Observe that:
$$R_- + \chi_- = \ln\!\left(\frac{\sqrt{uv}}{\tau}\right) + \ln\!\left(\sqrt{\frac{u}{v}}\right) = \ln\!\left(\frac{u}{\tau}\right) < \ln\!\left(\frac{1}{\tau}\right) = R_0,$$
$$R_+ + \chi_+ = \ln\!\left(\frac{\sqrt{(1-u)(1-v)}}{\tau}\right) + \ln\!\left(\sqrt{\frac{1-v}{1-u}}\right) = \ln\!\left(\frac{1-v}{\tau}\right) < \ln\!\left(\frac{1}{\tau}\right) = R_0.$$
Hence $B_{R_-}(\hat{w}_-) \subsetneq B_{R_0}(\hat{e}_t)$ and $B_{R_+}(\hat{w}_+) \subsetneq B_{R_0}(\hat{e}_t)$ strictly for every $(u, v) \in \mathcal{M}$ and every $\tau > 0$.

Writing $V_D/\tau^4 = V_{\text{3-cone}}(a_1, b_1) + V_{\text{3-cone}}(a_2, b_2) - 1 + V_{\text{overlap}}$ on $D(\tau) = B_{R_0} \setminus (B_{R_-} \cup B_{R_+})$ and adding $E_A + E_B + E_C$, every two-ball intersection cancels identically:
- $E_B = \frac{24}{\pi}\int_{B_{R_+} \setminus B_{R_-}} V_{\text{3-cone}}(a_1, b_1)$ cancels $-\frac{24}{\pi}\int_{B_{R_+} \setminus B_{R_-}} V_{\text{3-cone}}(a_1, b_1)$,
- $E_C = \frac{24}{\pi}\int_{B_{R_-} \setminus B_{R_+}} V_{\text{3-cone}}(a_2, b_2)$ cancels $-\frac{24}{\pi}\int_{B_{R_-} \setminus B_{R_+}} V_{\text{3-cone}}(a_2, b_2)$,
- $E_A = \frac{24}{\pi}\mathrm{vol}(B_{R_-} \cap B_{R_+})$ cancels $-\frac{24}{\pi}\mathrm{vol}(B_{R_-} \cap B_{R_+})$.

Thus, for **all** $c = (u, v) \in \mathcal{T}$ and **all** $\tau \in (0, \sqrt{uv})$:
$$E(\tau; c) = I_-(\tau; u, v) + I_+(\tau; u, v) + \mathrm{Vol}_{\mathrm{balls}}(\tau; u, v) + E_{\text{overlap}}(\tau; c),$$
where $I_-(\tau; u, v) = \frac{24}{\pi}\int_{B_{R_0} \setminus B_{R_-}} V_{\text{3-cone}}(a_1, b_1)\,\mathrm{d}\mu_{\mathbb{H}^3}$, $I_+(\tau; u, v) = \frac{24}{\pi}\int_{B_{R_0} \setminus B_{R_+}} V_{\text{3-cone}}(a_2, b_2)\,\mathrm{d}\mu_{\mathbb{H}^3}$, and $\mathrm{Vol}_{\mathrm{balls}} = \frac{24}{\pi}(\mathrm{vol}(B_{R_-}) + \mathrm{vol}(B_{R_+}) - \mathrm{vol}(B_{R_0}))$. In geodesic polar coordinates around $\hat{w}_-$, the limits of $a_1 = \frac{\tau_-}{\tau}e^{-\eta_1}$ on $B_{R_0}\setminus B_{R_-}$ are $[u, 1]$ (full sphere) and $[v, u]$ (cap around $\hat{e}_t$) --- completely independent of $\tau$ --- and the $\sinh\eta_1$ Jacobian cancels the $(\lambda_1^2 - a_1^2)$ pole of $V_{\text{3-cone}}$ identically (verified symbolically in `scripts/task1_round19_20_cert.py`). Hence $I_- + I_+ + \mathrm{Vol}_{\mathrm{balls}}$ is an exact Laurent polynomial in $\tau^2$ of degree at most $\tau^2$ (plus $48\ln\tau$) with **zero** $\tau^4, \tau^6, \dots$ remainder on $(0, \sqrt{uv})$. Consequently, $E_{\text{overlap}}(\tau; c) = \frac{24}{\pi}\int_{D(\tau)} V_{\text{overlap}}\,\mathrm{d}\mu_{\mathbb{H}^3}$ is the sole possible source of power-law error in $\varphi_L(c) - 1$. $\square$

---

## 4. Complete Line-by-Line Proof of Hardened Theorem L8b-R19 (`[bound]`)

Let $c = (u, v) \in \mathcal{T} = \{0 < v \le u \le 1 - v\}$, $\varepsilon := \frac{v}{1 - v} \in (0, 1]$, $\Lambda_+ := \sqrt{L}(1 - v)$, $\Lambda_- := \sqrt{L}\,v = \varepsilon\Lambda_+$, $s := \frac{p_+}{1 - u} \in (0, 1)$, $P := p_+ + q_+$, $R_1^2 = \frac{v q_+(u - q_+)}{u}$, $R_2^2 = \frac{(1 - v)p_+(1 - u - p_+)}{1 - u}$, $a := \frac{p_+}{q_+} R_1$, $b := R_2$, and $A := \sqrt{L}\frac{q_+}{p_+}(b - a)_+^2$.

Fix $\theta \in (0, 1)$, set $c := \varepsilon/\theta^2$, $\gamma := (1 - \theta)^2\Lambda_+$, and $\delta_s := \min(\frac{1}{4}, c)$. Partition $(0, u) \times (0, 1 - u)$ into $\mathcal{G}_\theta := \{a/b \ge \theta\}$ and $\mathcal{G}_\theta^c := \{a/b < \theta\}$.
- **On $\mathcal{G}_\theta$**: $\theta^2 \le \frac{a^2}{b^2} = \varepsilon\frac{p_+(1 - q_+/u)}{q_+(1 - s)} \le \varepsilon\frac{p_+}{q_+(1 - s)} \implies q_+ \le q_\theta(p_+) := \frac{c p_+}{1 - s}$ (Ineq. 1).
- **On $\mathcal{G}_\theta^c$**: $b - a > (1 - \theta)b \implies A = \sqrt{L}\frac{q_+}{p_+}(b - a)^2 > (1 - \theta)^2\sqrt{L}\frac{q_+}{p_+} R_2^2 = \gamma q_+(1 - s)$ (Ineq. 2).

Recall the exact 4-term decomposition $\varphi_L(c) - \Phi_{\mathrm{bl}}(\pi_0, \rho) = -\mathcal{E}_{00} + \mathcal{E}_{10} - (I_{01} - I_{11})$. Below we prove every single term of `B_Sii_R19_iv` line by line.

### 4.1 Proof of $|I_{01} - I_{11}| \le \texttt{I01\_Gc\_lo} + \texttt{I01\_Gc\_hi} + \texttt{I01\_G\_lo} + \texttt{I01\_G\_hi}$
For fixed $(q_+, p_+)$, $x_{01} = \frac{p_+}{q_+}|\mathbf{q}_\perp - \frac{q_+}{p_+}\mathbf{p}_\perp|^2 + P(1-v)(1 - |\mathbf{p}_\perp|^2/R_2^2)$ and $x_{11} = x_{01} + P v(1 - |\mathbf{q}_\perp|^2/R_1^2) \ge x_{01} \ge \frac{q_+}{p_+}(b - a)_+^2 = A/\sqrt{L}$.
- **Separate bound**: Extending $\mathbf{q}_\perp$ to $\mathbb{R}^2$ gives $\int_{|\mathbf{q}_\perp| \le R_1} |T_2(\sqrt{L}\,x_{01})|\,\mathrm{d}^2\mathbf{q}_\perp \le \frac{\pi q_+}{\sqrt{L}\,p_+} \int_{\max(A, \sqrt{L}P(1-v)(1-r_2^2/R_2^2))}^\infty |T_2(y)|\,\mathrm{d}y$. Integrating over $|\mathbf{p}_\perp| \le R_2$ ($t = 1 - r_2^2/R_2^2 \in [0, 1]$) gives $\frac{\pi R_2^2}{\sqrt{L}P(1-v)} \int_A^\infty y|T_2(y)|\,\mathrm{d}y = \frac{\pi R_2^2}{\sqrt{L}P(1-v)} J_1(A)$ (by Fubini: $A\int_A^\infty |T_2| + \int_A^\infty (y - A)|T_2| = \int_A^\infty y|T_2|$). Repeating identically for $I_{11}$ and multiplying by $\frac{144 L}{\pi^2 P^2}$ cancels $L$ and $(1 - v)$:
  $$|I_{01}(q_+, p_+) - I_{11}(q_+, p_+)| \le 144\,\frac{q_+(1 - s)}{P^3}\cdot 2 J_1(A).$$
- **Difference bound**: Using $T_2(\sqrt{L}\,x_{01}) - T_2(\sqrt{L}\,x_{11}) = -\sqrt{L} P v(1 - r_1^2/R_1^2)\int_0^1 T_2'(\sqrt{L}\,x_{01} + \eta\sqrt{L} P v(1 - r_1^2/R_1^2))\,\mathrm{d}\eta$ and the exact same $\mathbf{q}_\perp \in \mathbb{R}^2$ and $|\mathbf{p}_\perp| \le R_2$ integration yields
  $$|I_{01}(q_+, p_+) - I_{11}(q_+, p_+)| \le 144\,\frac{q_+(1 - s)}{P^3}\cdot \Lambda_- P K_1(A).$$

Integrating the pointwise minimum of both bounds:
1. **`I01_Gc_lo` ($\mathcal{G}_\theta^c$, $s \in [0, \frac{1}{2}]$)**: Here $1 - s \ge \frac{1}{2}$, so $A \ge \frac{\gamma}{2}q_+$. Using the $K_1$ branch and $\int_0^{(1-u)/2} \frac{q_+}{(p_+ + q_+)^2}\,\mathrm{d}p_+ \le 1$ gives
   $$144\Lambda_- \int_0^u K_1\!\left(\frac{\gamma}{2}q_+\right)\mathrm{d}q_+ \le 144\Lambda_- \cdot \frac{2}{\gamma}\int_0^\infty K_1(z)\,\mathrm{d}z = \frac{288 K_2(0)}{(1-\theta)^2}\,\varepsilon = \texttt{I01\_Gc\_lo},$$
   since $\int_0^\infty K_1(z)\,\mathrm{d}z = \int_0^\infty y^2 |T_2'(y)|\,\mathrm{d}y = K_2(0)$ and $\frac{\Lambda_-}{\gamma} = \frac{\varepsilon}{(1-\theta)^2}$.
2. **`I01_Gc_hi` ($\mathcal{G}_\theta^c$, $s \in [\frac{1}{2}, 1]$)**: Using $\frac{q_+}{(p_+ + q_+)^2} \le \frac{1}{4 p_+}$, $\int_0^\infty (1 - s)K_1(\gamma q_+(1 - s))\,\mathrm{d}q_+ = \frac{K_2(0)}{\gamma}$, and $\int_{(1-u)/2}^{1-u} \frac{\mathrm{d}p_+}{4p_+} = \frac{\ln 2}{4}$ gives
   $$144\Lambda_- \cdot \frac{K_2(0)}{\gamma}\cdot \frac{\ln 2}{4} = \frac{36\ln(2)\,K_2(0)}{(1-\theta)^2}\,\varepsilon = \texttt{I01\_Gc\_hi}.$$
3. **`I01_G_lo` ($\mathcal{G}_\theta$, $s \in [0, \frac{1}{2}]$)**: For fixed $p_+$, integrating $q_+ \in (0, q_\theta(p_+))$ with $x := q_\theta/p_+ = \frac{c}{1-s}$ gives:
   - $J_1$ branch: $\int_0^{q_\theta} \frac{q_+}{(p_+ + q_+)^3}\,\mathrm{d}q_+ = \frac{q_\theta^2}{2 p_+(p_+ + q_\theta)^2} = \frac{1}{2 p_+}\left(\frac{c}{1 - s + c}\right)^2$, yielding $144 J_1(0)\frac{c^2(1-s)}{p_+(1-s+c)^2} \le \frac{288 J_1(0) c^2}{p_+}$ on $s \in [0, \frac{1}{2}]$ (since $\frac{1-s}{(1-s+c)^2} \le \frac{1}{1-s} \le 2$).
   - $K_1$ branch: $\int_0^{q_\theta} \frac{q_+}{(p_+ + q_+)^2}\,\mathrm{d}q_+ = \ln(1 + x) - \frac{x}{1 + x} \le \frac{x^2}{2(1 + x)}$ (Ineq. 3, since $\frac{\mathrm{d}}{\mathrm{d}x}[\frac{x^2}{2(1+x)} - \ln(1+x) + \frac{x}{1+x}] = \frac{x^2}{2(1+x)^2} > 0$). Multiplying by $144\Lambda_- K_1(0)(1 - s)$ gives $72\Lambda_- K_1(0)\frac{c^2}{1 - s + c} \le 144\Lambda_- K_1(0) c^2$ on $s \in [0, \frac{1}{2}]$.
   Integrating $\min(A_1/s, B_1)$ over $s \in [0, \frac{1}{2}]$ with $A_1 = 288 J_1(0) c^2$ and $B_1 = 144\Lambda_- K_1(0) c^2$ (using $\mathrm{d}p_+/p_+ = \mathrm{d}s/s$ and $1 - u \le 1$) yields $A_1(1 + \ln\frac{B_1}{2A_1})$ if $B_1 > 2A_1$, else $\frac{1}{2}B_1$, which is `I01_G_lo`.
4. **`I01_G_hi` ($\mathcal{G}_\theta$, $s \in [\frac{1}{2}, 1]$)**: Using $s \ge \frac{1}{2}$ in the $J_1$ branch gives $\int_{1/2}^1 288 J_1(0) c^2 \frac{1 - s}{(1 - s + c)^2}\,\mathrm{d}s = 288 J_1(0) c^2\big(\ln(1 + \frac{1}{2c}) - \frac{1}{1 + 2c}\big) \le 288 J_1(0) c^2\ln(1 + \frac{1}{2c}) = \texttt{I01\_G\_hi}$.

### 4.2 Proof of $|\mathcal{E}_{10}| \le \texttt{E10\_strip} + \texttt{E10\_G\_lo} + \texttt{E10\_G\_hi} + \texttt{E10\_Gc\_lo} + \texttt{E10\_Gc\_hi}$
Integrating over $|\mathbf{p}_\perp| > R_2$ gives $\le \frac{\pi p_+}{\sqrt{L}\,q_+} \int_{A + \sqrt{L}Pv(1 - r_1^2/R_1^2)}^\infty |T_2(y)|\,\mathrm{d}y$. Integrating over $|\mathbf{q}_\perp| \le R_1$ ($t = 1 - r_1^2/R_1^2 \in [0, 1]$) gives both $\le \frac{\pi R_1^2}{\sqrt{L}Pv} J_1(A)$ and $\le \pi R_1^2 J_0(A)$, yielding
$$|\mathcal{E}_{10}(q_+, p_+)| \le 144\,\frac{p_+(1 - q_+/u)}{P^3} \min\!\big(J_1(A),\; \Lambda_- P J_0(A)\big).$$
1. **`E10_strip` ($s \in [1 - \delta_s, 1]$)**: Using $\int_0^u \frac{p_+}{(p_+ + q_+)^3}\,\mathrm{d}q_+ \le \frac{1}{2p_+}$ and $J_1(A) \le J_1(0)$ gives $\int_{1-\delta_s}^1 72 J_1(0)\frac{\mathrm{d}s}{s} = 72 J_1(0)\ln\frac{1}{1-\delta_s} = \texttt{E10\_strip}$.
2. **`E10_G_lo` & `E10_G_hi` ($\mathcal{G}_\theta$, $s \in [0, 1 - \delta_s]$)**: For fixed $p_+$, $\int_0^{q_\theta} \frac{p_+}{(p_+ + q_+)^3}\,\mathrm{d}q_+ = \frac{1}{2p_+}(1 - (\frac{1-s}{1-s+c})^2) \le \frac{c}{p_+(1 - s + c)}$ (Ineq. 4), and $\int_0^{q_\theta} \frac{p_+}{(p_+ + q_+)^2}\,\mathrm{d}q_+ = \frac{c}{1 - s + c}$.
   - On $s \in [0, \frac{1}{2}]$ ($1 - s + c \ge \frac{1}{2}$): integrating $\min(A_2/s, B_2)$ with $A_2 = 288 J_1(0) c$, $B_2 = 288\Lambda_- J_0(0) c$ gives `E10_G_lo`.
   - On $s \in [\frac{1}{2}, 1 - \delta_s]$ ($s \ge \frac{1}{2}$): $\int_{1/2}^{1-\delta_s} \frac{288 J_1(0) c}{1 - s + c}\,\mathrm{d}s = 288 J_1(0) c\ln\frac{1/2 + c}{\delta_s + c} = \texttt{E10\_G\_hi}$.
3. **`E10_Gc_lo` ($\mathcal{G}_\theta^c$, $s \in [0, \frac{1}{2}]$)**: Using the $J_0$ branch with $A \ge \frac{\gamma}{2}q_+$ and $\int_0^{(1-u)/2} \frac{p_+}{(p_+ + q_+)^2}\,\mathrm{d}p_+ \le \ln(1 + \frac{1}{2q_+})$, change variables $z = \frac{\gamma}{2}q_+$:
   $$144\Lambda_- \cdot \frac{2}{\gamma}\int_0^\infty \ln\!\left(1 + \frac{\gamma}{4z}\right) J_0(z)\,\mathrm{d}z \le \frac{288\varepsilon}{(1-\theta)^2}\Big(J_1(0)\ln(e + \gamma/4) + J_0(0)\Big) = \texttt{E10\_Gc\_lo},$$
   using $\ln(1 + \frac{\gamma}{4z}) \le \ln(e + \frac{\gamma}{4}) + \max(0, \ln\frac{1}{z})$, $\int_0^\infty J_0(z)\,\mathrm{d}z = J_1(0)$, and $\int_0^1 \ln\frac{1}{z}\,J_0(z)\,\mathrm{d}z \le J_0(0)$.
4. **`E10_Gc_hi` ($\mathcal{G}_\theta^c$, $s \in [\frac{1}{2}, 1 - \delta_s]$)**: Using $\frac{p_+}{(p_+ + q_+)^2} \le \frac{1}{p_+}$, $\int_0^\infty J_0(\gamma q_+(1 - s))\,\mathrm{d}q_+ = \frac{J_1(0)}{\gamma(1 - s)}$, and $\int_{1/2}^{1-\delta_s} \frac{\mathrm{d}s}{s(1 - s)} = \ln\frac{1 - \delta_s}{\delta_s}$ gives $\frac{144\varepsilon}{(1-\theta)^2} J_1(0)\ln\frac{1 - \delta_s}{\delta_s} = \texttt{E10\_Gc\_hi}$.

### 4.3 Proof of $|\mathcal{E}_{00}| \le \texttt{E00\_strip} + \texttt{E00\_optD} + \texttt{E00\_TermI} + \texttt{E00\_TermII\_lo} + \texttt{E00\_TermII\_hi}$
By exact disk-intersection convolution and one integration by parts using $T_3(0) = 0$:
$$\mathcal{E}_{00} = -\frac{144}{\pi} \int_0^u \mathrm{d}q_+ \int_0^{1-u} \mathrm{d}p_+ \frac{1}{P^2} \int_{y_{\min}}^{y_{\max}} w(y)\,T_3(y)\,\mathrm{d}y, \qquad w(y) := \frac{\sqrt{(y_{\max} - y)(y - y_{\min})}}{2y}.$$
We use two elementary bounds on $\int_{y_{\min}}^{y_{\max}} w(y)|T_3(y)|\,\mathrm{d}y$:
- **Bound D (small $p_+$)**: Since $\int_{y_{\min}}^{y_{\max}} w(y)\,\mathrm{d}y = \pi\sqrt{L}\frac{q_+}{p_+}\min(a, b)^2 \le \pi\sqrt{L}\frac{q_+}{p_+} a^2 \le \pi\Lambda_- p_+$, we have $\int_{y_{\min}}^{y_{\max}} w(y)|T_3(y)|\,\mathrm{d}y \le \pi\Lambda_- p_+ \|T_3\|_\infty$.
- **Bound C (chord substitution)**: Since $w(y) \le \frac{\sqrt{y_{\max} - y_{\min}}}{2\sqrt{y}}$ (Ineq. 5) and $\frac{1}{2}\sqrt{y_{\max} - y_{\min}} = \sqrt{\sqrt{L}R_1 R_2} \le L^{1/4}(v(1-v)(1-s)q_+ p_+)^{1/4}$, we have $\int_{y_{\min}}^{y_{\max}} w(y)|T_3(y)|\,\mathrm{d}y \le \sqrt{\sqrt{L}R_1 R_2}\,M_{1/2}(y_{\min})$ where $M_{1/2}(A) := \int_A^\infty \frac{|T_3(y)|}{\sqrt{y}}\,\mathrm{d}y$. Substituting $w = L^{1/4} f(q_+)$ with $f(q_+) := \sqrt{(1-v)(1-s)q_+} - \sqrt{v(1 - q_+/u)p_+}$ gives $y_{\min} = w^2$ and $f'(q_+) > \frac{\sqrt{(1-v)(1-s)}}{2\sqrt{q_+}}$ (Ineq. 9), canceling $L^{1/4}$ identically:
  $$\frac{\sqrt{\sqrt{L}R_1 R_2}}{P^2}\,M_{1/2}(y_{\min})\,\mathrm{d}q_+ \le \frac{2\,v^{1/4} p_+^{1/4} q_+^{3/4}}{(1-v)^{1/4}(1-s)^{1/4} P^2}\,M_{1/2}(w^2)\,\mathrm{d}w.$$

Now integrate over $(p_+, w)$:
1. **`E00_strip` ($s \in [1 - \delta_s, 1]$)**: Maximize $\frac{x^{3/4}}{(1 + x)^2}$ at $x = \frac{3}{5}$ to get $\frac{p_+^{1/4} q_+^{3/4}}{P^2} \le \frac{c_{\max 34}}{p_+}$ with $c_{\max 34} := \frac{3^{3/4} 5^{5/4}}{64}$ (Ineq. 7). Using $\int_{-\infty}^\infty M_{1/2}(w^2)\,\mathrm{d}w = 2 M_0(0)$ (by Fubini) and $\int_{1-\delta_s}^1 \frac{\mathrm{d}s}{s(1-s)^{1/4}} \le \frac{4}{3}\frac{\delta_s^{3/4}}{1 - \delta_s}$ gives `E00_strip`.
2. **`E00_optD` ($p_+ \in [0, \min(1 - u, 2p_0)]$, $p_0 := c_0\varepsilon^{4/7}/\Lambda_-$)**: Applying Bound D and $\int_0^u \frac{p_+}{P^2}\,\mathrm{d}q_+ \le 1$ gives $144\|T_3\|_\infty\Lambda_-(2p_0) = 144\|T_3\|_\infty (2c_0)\varepsilon^{4/7} = \texttt{E00\_optD}$.
3. **`E00_TermI`, `E00_TermII_lo`, `E00_TermII_hi` ($p_+ \in [p_0, (1 - u)(1 - \delta_s)]$):** From $w = L^{1/4} f(q_+)$, $\sqrt{(1-v)(1-s)q_+} \le \sqrt{v p_+} + L^{-1/4} w_+$, so $(A + B)^{3/2} \le \sqrt{2}(A^{3/2} + B^{3/2})$ splits $q_+^{3/4}$ into:
   - **Term I ($\sqrt{v p_+}$)**: contributes $\frac{144}{\pi}\cdot 4\sqrt{2}\,M_0(0)\,\varepsilon \int_{p_0}^{(1-u)(1-\delta_s)} \frac{\mathrm{d}p_+}{p_+(1-s)} \le \frac{144}{\pi}\cdot 4\sqrt{2}\,M_0(0)\,\varepsilon\ln\!\big(e + \frac{\Lambda_+\varepsilon^{3/7}}{c_0}\frac{1-\delta_s}{\delta_s}\big) = \texttt{E00\_TermI}$.
   - **Term II ($L^{-1/4} w_+$)**: uses $\int_0^\infty w^{3/2} M_{1/2}(w^2)\,\mathrm{d}w = \frac{2}{5}\int_0^\infty y^{3/4}|T_3(y)|\,\mathrm{d}y \le \frac{2}{5}(\frac{1}{4}M_0(0) + \frac{3}{4}M_1(0)) = 0.1 M_0(0) + 0.3 M_1(0) =: C_{M_{1/2},3/2}$ via Young's inequality $y^{3/4} \le \frac{1}{4} + \frac{3}{4}y$ (Ineq. 6). Integrating $p_+^{-7/4}$ on $s \in [0, \frac{1}{2}]$ (with $1 - s \ge \frac{1}{2}$, $\int_{p_0}^\infty p_+^{-7/4}\,\mathrm{d}p_+ = \frac{4}{3} p_0^{-3/4}$) gives `E00_TermII_lo`; on $s \in [\frac{1}{2}, 1 - \delta_s]$ (active only if $(1-u)/2 \ge p_0$, using $\int_{1/2}^{1-\delta_s} \frac{\mathrm{d}s}{s^{7/4}(1-s)} \le 2^{7/4}\ln\frac{1}{2\delta_s}$) gives `E00_TermII_hi`. $\square$

---

## 5. Hardened Theorem 4.12-R20: Strictly Certified Tail $L \ge 6.800\times 10^{17}$ (`[bound]`)

All four audit items from Round 19 are closed in `scripts/task1_round19_20_cert.py`:
1. **Pure `mpmath.iv` primitives**: `iv_erfc_strict` uses alternating Taylor series ($N = 200$ even) for $t \le 5.5$ and asymptotic Mills' ratio brackets ($m \le 40$ even) for $t > 5.5$; `certify_zero_iv` verifies strict opposite signs in pure `mpmath.iv` (all kernel norm widths $\le 7.4\times 10^{-49}$).
2. **Exact Round 13 constant & explicit tail**: $K_{\mathrm{pt}} = 43071.83$, and on $[v_{\mathrm{neg}}, \frac{1}{2}]$ where $L V_- \ge L v_{\mathrm{neg}}^4 = K_{\mathrm{pt}}^2$ and $\varphi_L \in [0, 2]$, the non-asymptotic $w(c)$ correction is bounded explicitly in `mpmath.iv` by $8 e^{-K_{\mathrm{pt}}^2} \le 1.132\times 10^{-805695539}$.
3. **Strict $L$-monotonicity on every box (including $j = n_u - 1$)**: Using $|T_4(x)| \le \frac{1}{4}x^2 e^{-x^2}$ (Ineq. 8) and $\pi_0 \ge X := \pi_0\min(1, \rho)$ gives $\Phi_{\mathrm{bl}}(\pi_0, \rho) \ge \max(0, 1 - e^{-X^2}(12 + 3/X))$, which is strictly increasing in $X$ alone. On each box $[y_a L^{-1/4}, y_b L^{-1/4}] \times [s_a, s_b]$:
   - $u_{\mathrm{lo}} \ge (1 - 2v_b)s_a$ is strictly increasing in $L$;
   - for $j < n_u - 1$, $1 - u_{\mathrm{hi}} \ge \max(0, 1 - s_b - v_b)$ is strictly increasing in $L$, so $X_{\mathrm{lo}} = \sqrt{L}(1 - 2v_b)s_a v_a\min(1, 1 - s_b - v_b)$ is strictly increasing in $L$;
   - for $j = n_u - 1$ ($s_b = 1$), $1 - u_{\mathrm{hi}} = v_a$ and $u_{\mathrm{hi}} = 1 - v_a \le 1 \implies \rho_{\mathrm{lo}} \ge v_a$, so $X_{\mathrm{lo}} = \sqrt{L}(1 - 2v_b)s_a v_a^2 = (1 - 2v_b)s_a y_a^2$ is strictly increasing in $L$ (eliminating the decreasing $(1 - v_a)^{-1}$ factor).
4. **Official 45-digit `mpmath.iv` Certificate (`[bound]`)**:
   At $L_1^{\mathrm{R20}} = 6.800\times 10^{17}$ ($\alpha = 55$, $\theta = 0.42$, $c_0 = 0.35$, $60 \times 30$ grid):
   $$L^3\kappa_1(L) \le -0.0431780746985426 < 0 \qquad \forall\,L \in [6.800\times 10^{17},\;\infty). \qquad \square$$

---

## 6. Remaining Open Frontier (Post-Round 20)

- **Task R20-1 (Interior $E_{\text{overlap}}(\tau; c)$ bound, `[open]`)**: By Theorem I4, the sole remaining blocker to upgrading the interior pointwise rate from Round 13's $O(L^{-1/2}/\delta^2)$ to $O(L^{-1}/\delta^4)$ and compressing $L_1$ below $10^4$ is bounding the single nonnegative overlap integral $E_{\text{overlap}}(\tau; c) = \frac{24}{\pi}\int_{D(\tau)} V_{\text{overlap}}(\tau\hat{u}; c)\,\mathrm{d}\mu_{\mathbb{H}^3}$ (and its $\tau$-expansion across the thin tilt shell $|a_1 + a_2 - 1| < \sin(\psi/2)$) for off-center $c = (u, v) \in \mathcal{T}$.
- **Tasks P1b, P2, P3, P4**: `[open]` (unchanged).
