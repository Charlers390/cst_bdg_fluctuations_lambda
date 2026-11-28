# Literature Convention & Normalization Alignment Table

> **Purpose**: One-page cross-reference dictionary aligning all symbols, normalization factors, smearing conventions, and variance decompositions in this repository (`D:\cst_bdg_fluctuations_lambda`) against Benincasa & Dowker (2010, BD10), Belenchia, Benincasa & Dowker (2016, BBD16), and Moradi, Yazdi & Zilhão (2025, MYZ25, `arXiv:2407.03395`).

---

## 1. Symbol & Normalization Cross-Reference

| Quantity | This Repository (Task 1 / Steps 1–3) | BD10 (*PRL* 104, 181301) | BBD16 (*CQG* 33, 245018) | MYZ25 (*CQG* 42, 045017, `arXiv:2407.03395`) | Exact Conversion / Notes |
|---|---|---|---|---|---|
| Discreteness scale & density | $\rho = \ell^{-4}$, $\bar{N} = \rho V$ | $\rho = \ell^{-4}$ | $\rho = \ell^{-4}$ | $\rho = \ell^{-d}$ | Identical; unit diamond sets $V = 1$ in Task 1. |
| Planck length convention | Reduced $\ell_p = \sqrt{8\pi G\hbar/c^3} = 8.1027\times 10^{-35}\,\mathrm{m}$; unreduced $\ell_{\mathrm{Pl}} = \sqrt{G\hbar/c^3}$ | $\ell_p = \sqrt{8\pi G\hbar/c^3}$ | $\ell_p = \sqrt{8\pi G\hbar/c^3}$ | Natural units $\hbar = c = 1$ | $\ell_p / \ell_{\mathrm{Pl}} = \sqrt{8\pi}$; $\bar{N}_0 = 1.0125\times 10^{240}$ ($\ell_p$) vs. $6.3955\times 10^{242}$ ($\ell_{\mathrm{Pl}}$). |
| Continuum action target | $S_{\mathrm{EH}} = \frac{1}{2\ell_p^2}\int R\,\mathrm{d}^4x + S_{\mathrm{bdry}} = \frac{1}{16\pi G}\int R\,\mathrm{d}^4x + S_{\mathrm{bdry}}$ | Same | Same | Same | $S_{\mathrm{EH},\epsilon}^{(4)} = (\ell^2/\ell_p^2)\tilde{S}_\epsilon^{(4)}$. |
| 4D local BDG action ($d=4, \epsilon=1$) | $\tilde{S}_1^{(4)} = \frac{4}{\sqrt{6}}\big(N - N_1 + 9 N_2 - 16 N_3 + 8 N_4\big)$ (with $a = 4/\sqrt{6}$, $b = (-1, 9, -16, 8)$) | $S^{(4)} = \frac{4}{\sqrt{6}}\frac{\ell^2}{\ell_p^2}(N - N_1 + 9 N_2 - 16 N_3 + 8 N_4)$ | Same (at $\epsilon = 1$) | Same (with $n(y,x) = k - 1$ for $k$-element interval) | Notice $2/\sqrt{6}$ appears in $\frac{1}{2} S_{\mathrm{BDG}}$ or when dividing by $2\ell_p^2$; here $a = 4/\sqrt{6}$ matches BD10 Eq. (5) identically. |
| 2D local BDG action ($d=2, \epsilon=1$) | $\tilde{S}_1^{(2)} = 2\big(N - 2 N_1 + 4 N_2 - 2 N_3\big)$ | $S^{(2)} = 2(N - 2 N_1 + 4 N_2 - 2 N_3)$ | Same | Same | Exact match with BD10 Eq. (3). |
| Non-local smearing parameter | $\epsilon = (\ell / \ell_k)^d \in (0, 1]$ ($d=2, 4$); $L = \Lambda = \varepsilon \bar{N}$ | Local only ($\epsilon = 1$) | $\epsilon = (\ell/\ell_k)^d$ | $\epsilon = (\ell/\ell_k)^d$ | Prefactor of smeared pair weight $f_\epsilon^{(4)}$ carries $\varepsilon^{3/2}$ in 4D (`src/analytic_kernels.py`). |
| 4D BDG smeared kernel derivative | $H_0'(t) = (10 - 25 t + 12 t^2 - \frac{4}{3} t^3) e^{-t}$ | Discrete layer sum | Smearing polynomial $f_\epsilon^{(4)}(n)$ | Exponential generating kernel | Exact continuum thinning limit of $\Delta b$ at $\varepsilon \to 0$ with $t = \varepsilon \bar{N} u_{ab}$. |
| 4D same-pair variance function | $\Phi_4(\varepsilon) = \frac{70\sqrt{\pi}\,\varepsilon^{5/2}(\varepsilon^2 + 2\varepsilon + 3)}{(2-\varepsilon)^{13/2}}$; $\Phi_4(1) = 420\sqrt{\pi}$ | — | Leading $\epsilon^{5/2}$ scaling | Same-pair $J^1$ term | Strong-smearing limit: $\Phi_4(\varepsilon) = C_4 \varepsilon^{5/2} + O(\varepsilon^{7/2})$, $C_4 = \frac{105\sqrt{2\pi}}{64} = 4.112437$. |
| 6-term variance decomposition | $F^2 = S_1 + S_2 + S_3 + 2 S_4 + S_6$; $\mathrm{Var}(F) = J^1 + J^2 + J^3 + 2 J^4 + J^6_{\mathrm{c}}$ | — | — | Exact $\chi, \zeta$ indicator decomposition ($S_1\dots S_6$) | **Directly adopts MYZ25's 6-term correlation formalism**; verified to machine precision ($\le 10^{-14}$) on all 3,600 realizations. |
| Isolated 4-point connected diagram | $K(L, \varepsilon) = \tilde{J}^6_{\mathrm{c}} / (a^2 \varepsilon^3 \bar{N}^4) = B + E$, with $\kappa_1(L) = \partial_\varepsilon K(L, 0)$ | — | — | General 4-point connected correlation $J^6_{\mathrm{c}}$ | Normalization bridge audited to $7.7\times 10^{-15}$ (`scripts/task1_isolated_diagram_push.py`). |

---

## 2. Attribution & Scope Boundary vs. MYZ25 (`arXiv:2407.03395`)

| Component | Credit / Overlap with MYZ25 (`arXiv:2407.03395`) | Original Contributions of This Work |
|---|---|---|
| **6-term correlation decomposition** ($S_1\dots S_6$, $J^1\dots J^6_{\mathrm{c}}$) | **Shared foundation** (explicitly cited to MYZ25) | Machine-precision verification across 3,600 realizations, multi-$\epsilon$ cancellation audit, and 12/12 Jarque–Bera Gaussianity checks. |
| **Multi-geometry Mecke quadrature & ultra-large-$N$ sprinkling** | Not present in MYZ25 | Exact 5-geometry Mecke quadrature up to $\bar{N}=10^8$ (35-digit `mpmath` audit, analytic tail bounds $\le 10^{-21}$); Milestone M3 sparse sprinkling to $\bar{N}=10^6$ (2D) / $10^5$ (4D) rejecting $p=1/2$ at $20.4\sigma$. |
| **Rigorous 4D chaos & sign theorems (Task 1)** | Not present in MYZ25 | Theorems 4.1–4.11 + Round 14: strict positivity $\mathrm{Var}(\tilde{S}) \ge 3.9\times 10^{-5}\varepsilon L^{3/2}$, spacelike $k=2$ $\Lambda^{3/2}\ln\Lambda$ chaos ($J_2^{\mathrm{TL}}$ & $\sum_{k\ge 3} J_k$ strictly log-free), exact $\beta(c) = -3\ln(V_- V_+)-14$, and 45-digit certified $\kappa_1(L)<0$ on $(0, 25.0] \cup [1.140\times 10^{26}, \infty)$. |
| **Everpresent $\Lambda$ Dual-Crisis No-Go (Step 3)** | Shared physical motivation only | Exact Lock-Step Identity $\frac{\delta\Lambda/\Lambda_{\mathrm{EP}}}{\Delta S/\langle S\rangle} = c_R(z)$, Theorem 3.1 (Dual-Crisis No-Go in $(\bar{N}, \ell_k)$ plane), radiation-era strengthening ($c_R(z)\to 0$), exhaustive 5-loophole taxonomy, and Planck/SH0ES sensitivity ($<1.36\%$ shift in $\ell_k^*$). |
