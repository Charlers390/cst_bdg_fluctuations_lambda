# Task 1: Results for the Remaining Pure-Mathematics Derivations (M1 to M4)

Brief: `docs/task_pure_math_derivations.md`. Reproduction: `scripts/task_pure_math_round15_checks.py` (numpy and the standard-library `fractions` only; it uses sympy if available). Main report: `docs/task1_final_report.md` (§4.4, §4.6, §5).

Labels follow the brief: `[Exact Identity]`, `[Rigorous Inequality]`, `[Conjecture / Open]`. Numerical evidence that is not a proof is marked *(diagnostic)*.

---

## 0. Outcome

| Task | Result | Label |
|---|---|---|
| M1: close $\kappa_1<0$ on $(25,\,1.140\times10^{26})$ | **Not closed.** New in this round: an exact formula for $\int_{\mathcal M}\varphi$ (Prop. 2). It shows the brief's suggested $O(L^{-1}\ln L)$ rate for $L^3\kappa_1+3$ is impossible; the true rate is $\Theta(L^{-1/2})$. The open problem is reduced to one explicit pointwise lemma (Lemma S), which holds with margin $>2.2$ at every point sampled. | Prop. 2–4 `[Exact Identity]`; Cor. A, B `[Rigorous Inequality]`; Lemma S `[Conjecture / Open]` |
| M2: structural sign representation | $L^3\kappa_1=\|\bar g\|_2^2-\|w\|_2^2$, where $\bar g(c)=\mathbb E[D_cF]$ is the first-chaos kernel of the BDG action (Prop. 3, 4). There is a closed-form Mellin transform of $\int\varphi$. A pure $L^2$ (Cauchy–Schwarz) route reaches $L\gtrsim 80$ only *(diagnostic)*; below that, a pointwise criterion is needed. | `[Exact Identity]` + `[Rigorous Inequality]` |
| M3: spacelike $k=2$ sector | **Resolved, in the negative.** No log-free bound exists. $J_2^{\mathrm{SL}}\ge 1.28\times10^{-10}\,\varepsilon\Lambda^{3/2}\ln(\Lambda/L_g)$, so the exponent is exactly $\alpha=1$. | `[Rigorous Inequality]` |
| M4: polish $k\ge3$ constants; analytic low-$L$ proof | Not attempted in this round. | `[Conjecture / Open]` |

Items 1–4 of the brief's "Already Rigorously Proved" list were used as given and were **not** re-audited here. In particular, the Round 9/11/14 slab certificates and the Theorem 4.11 constants were not independently re-run. One independent consistency check was done: §3.4 gives an MC value $L^3\kappa_1(25)=-0.41\pm0.03$, which lies below the Round 14 upper bound $-0.0695$ on $[24,25]$, as it should.

---

## 1. Conventions and a correction to the brief's definition

Units: $\mathcal M=\{|t|+|\mathbf x|\le\frac12\}$, $\mathrm{vol}\,\mathcal M=1$, $q_\pm=(\pm\frac12,\mathbf 0)$. Lightcone coordinates are $0\le v\le u\le1$, with $V_-=u^2v^2$, $V_+=(1-u)^2(1-v)^2$, and $\mathrm dc=12(u-v)^2\,\mathrm du\,\mathrm dv$. The BDG layer weights are $b=(b_0,b_1,b_2,b_3,b_{\ge4})=(-1,9,-16,8,0)$. For $N\sim\mathrm{Poisson}(t)$,
$$H_0(t):=\mathbb E\,b(N)=-e^{-t}\Big(1-9t+8t^2-\tfrac43t^3\Big),\qquad H_0'(t)=\mathbb E\big[b(N+1)-b(N)\big]=e^{-t}\Big(10-25t+12t^2-\tfrac43t^3\Big).$$
$\sup_{t\ge0}|H_0'(t)|=H_0'(0)=10$ and $\min_{t\ge0}H_0'=-1.598043\ldots$ (at $t\approx1.0323$).

Let $p_4$ be the density of $V_+(c)$ (equivalently, of $V_-(c)$) for $c$ uniform in $\mathcal M$:
$$p_4(\xi)=3\big(\xi^{-1/2}-\xi^{1/2}\big)+3\ln\xi,\qquad 0<\xi\le1 .$$

**Objects.** For $c\in\mathcal M$, define
$$\varphi(c):=L^2\iint_{a\prec c\prec b}H_0'\big(L\,u_{ab}\big)\,\mathrm da\,\mathrm db=L^2V_-V_+\,\mathbb E\big[H_0'(Lu_{ab})\,\big|\,c\big],\qquad w(c):=2-e^{-LV_+(c)}-e^{-LV_-(c)},$$
and (report §4.4, eq. at line 162)
$$L^3\kappa_1(L)=\int_{\mathcal M}\varphi^2\,\mathrm dc-2\int_{\mathcal M}w\,\varphi\,\mathrm dc .$$

**Correction.** The brief's §1 formula $L^2\int(\mathbb E[H_0'|c])^2-4\int\mathbb E[H_0'|c](1-e^{-LV_+})$, read with the normalised conditional expectation, omits the weights $V_-V_+$ and is a **different functional**. With the weights restored ($\mathbb E[\cdot|c]\to V_-V_+\mathbb E[\cdot|c]$), and using the time-reflection symmetry $\int\varphi\,e^{-LV_+}=\int\varphi\,e^{-LV_-}$, it equals $L^{-2}\big(\int\varphi^2-2\int w\varphi\big)=L\,\kappa_1(L)$. The sign questions are therefore identical. The certificates in `task1_round11_tl_and_kappa1.py` and `task1_round14_kappa1_past_25.py` use the weighted moments $D_{j,k}=\int(V_-V_+)^2\mathbb E[u^j|c]\mathbb E[u^k|c]$, i.e. the correct functional.

---

## 2. New exact identities

### Proposition 1 `[Exact Identity]` (BDG one-point sum rule)
For every $X>0$,
$$X\int_0^1p_4(\xi)\,H_0(X\xi)\,\mathrm d\xi=-\big(1-e^{-X}\big).$$
Hence, for Poisson sprinkling of intensity $L$ and every $y\in\mathcal M$,
$$\mathbb E\,B^-(y)=L\int_{x\prec y}H_0\big(L\,\mathrm{vol}\,I(x,y)\big)\,\mathrm dx=-\big(1-e^{-LV_-(y)}\big),\qquad B^-(y):=\sum_{x\in\eta,\ x\prec y}b\big(|\eta\cap I(x,y)|\big),$$
and the analogous statement holds for $B^+$.

*Proof.* Both sides are bounded on $(0,\infty)$ and are $O(X)$ as $X\to0$, so their Mellin transforms $\int_0^\infty X^{s-1}(\cdot)\,\mathrm dX$ exist on $-1<\operatorname{Re}s<0$. The right side gives $-\int_0^\infty X^{s-1}(1-e^{-X})\,\mathrm dX=\Gamma(s)$. On the left, write $H_0(t)=-e^{-t}\sum_{j=0}^3\beta_jt^j$ with $\beta=(1,-9,8,-\tfrac43)$. For $-1<\operatorname{Re}s<-\tfrac12$, Fubini is legitimate (absolute convergence follows from $p_4(\xi)=O(\xi^{-1/2})$) and gives
$$-\sum_j\beta_j\,\Gamma(s+j+1)\int_0^1p_4(\xi)\,\xi^{-s-1}\,\mathrm d\xi=-\Gamma(s+1)\,\Pi(s)\,M(s+1),$$
where
$$\Pi(s)=1-9(s+1)+8(s+1)(s+2)-\tfrac43(s+1)(s+2)(s+3)=\tfrac{s}{3}\big(1-4s^2\big),$$
$$M(s):=\int_0^1p_4(\xi)\,\xi^{-s}\,\mathrm d\xi=\frac{3}{\frac12-s}-\frac{3}{\frac32-s}-\frac{3}{(1-s)^2}\quad(\operatorname{Re}s<\tfrac12).$$
The rational-function identity
$$-s\,M(s+1)\,\Pi(s)\equiv1$$
is verified with exact `Fraction` polynomial arithmetic: the numerator and denominator are both $s^4-\frac14s^2$. So the two Mellin transforms agree on a vertical strip, and Mellin inversion gives the identity for all $X>0$. The second statement follows from the Mecke formula, because for $x$ uniform in $I(q_-,y)$ the ratio $\mathrm{vol}\,I(x,y)/V_-(y)$ has density $p_4$. $\square$

### Proposition 2 `[Exact Identity]` (exact mean of $\varphi$)
Let $\hat G(L):=\int_{\mathcal M}e^{-LV_+}\,\mathrm dc=\int_0^1p_4(\xi)e^{-L\xi}\,\mathrm d\xi$. Then
$$\hat G(L)=\frac{3\sqrt\pi\,\operatorname{erf}\sqrt L}{\sqrt L}-\frac3L\Big(\frac{\sqrt\pi\,\operatorname{erf}\sqrt L}{2\sqrt L}-e^{-L}\Big)-\frac3L\big(\gamma+\ln L+E_1(L)\big),$$
and
$$m(L):=\int_{\mathcal M}\varphi\,\mathrm dc=1-\hat G(L)+L\,\hat G'(L)=1-\int_0^1p_4(\xi)\,(1+L\xi)\,e^{-L\xi}\,\mathrm d\xi\ \in(0,1).$$

*Proof.* Let $F:=\sum_{x\prec y,\ x,y\in\eta}b\big(|\eta\cap I(x,y)|\big)=\sum_{y\in\eta}B^-(y)$. By Mecke and Prop. 1, $\mathbb E F=L\int_{\mathcal M}\mathbb E B^-(y)\,\mathrm dy=-L\big(1-\hat G(L)\big)$. By the Margulis–Russo formula, $\frac{\mathrm d}{\mathrm dL}\mathbb E F=\int_{\mathcal M}\mathbb E[D_cF]\,\mathrm dc$, and by Prop. 3 below, $\int\mathbb E[D_cF]=m-\int w=m-2(1-\hat G)$. Equating the two expressions for the derivative, $-(1-\hat G)+L\hat G'=m-2(1-\hat G)$. The bounds $0<m<1$ hold because $(1+x)e^{-x}\in(0,1)$ for $x>0$ and $\int p_4=1$. The closed form for $\hat G$ is termwise Laplace integration of $p_4$. $\square$

*Checks.* For $L\in\{1,10,25,100,10^3,10^4\}$, the formula agrees with direct quadrature of $L^2I_{\mathrm{main}}(L)$ (report §3.4) to $\le10^{-10}$; for example $m(25)=0.2490271073$ and $m(100)=0.4899856201$. The large-$L$ expansion reproduces the known $L^2I_{\mathrm{main}}=1-\frac{9\sqrt\pi}{2}L^{-1/2}+\frac{6\ln L-3+6\gamma}{L}+\dots$.

**Mellin form.** For $0<\operatorname{Re}s<\frac12$,
$$\int_0^\infty L^{s-1}\big(m(L)-1\big)\,\mathrm dL=-\Gamma(s)\,(1+s)\,M(s).$$
The simple pole at $s=\frac12$ has residue $\frac92\sqrt\pi$; it gives the term $-\frac{9\sqrt\pi}{2}L^{-1/2}$. The double pole at $s=1$ gives the $L^{-1}\ln L$ term.

### Proposition 3 `[Exact Identity]` (first-chaos representation)
For every $c\in\mathcal M$,
$$\bar g(c):=\mathbb E\big[D_cF\big]=\varphi(c)-w(c).$$

*Proof.* Adding $c$ creates the new pairs $(x,c)$ and $(c,y)$, and raises by one the interior count of every straddling pair $x\prec c\prec y$:
$$D_cF=B^-(c)+B^+(c)+\sum_{x\prec c\prec y}\Big[b\big(n_{xy}+1\big)-b\big(n_{xy}\big)\Big].$$
By Prop. 1, $\mathbb E[B^-(c)+B^+(c)]=-w(c)$. By the bivariate Mecke formula, the straddling sum has mean $L^2\iint_{x\prec c\prec y}H_0'(L\,\mathrm{vol}\,I(x,y))=\varphi(c)$. $\square$

*Check (diagnostic).* Direct Poisson simulation at $c=(0.1,0.2,0,0)$ ($6\times10^4$ realisations each), compared with $\varphi-w$ from $6\times10^6$ pairs:

| $L$ | $5$ | $15$ | $30$ |
|---|---:|---:|---:|
| $\varphi-w$ | $-0.3108$ | $-0.4676$ | $-0.4860$ |
| $\mathbb E[D_cF]$ (Poisson MC) | $-0.305\pm0.013$ | $-0.41\pm0.04$ | $-0.55\pm0.09$ |

### Proposition 4 `[Exact Identity]` (equivalent forms of $\kappa_1$)
$$L^3\kappa_1(L)=\|\bar g\|_2^2-\|w\|_2^2=\int_{\mathcal M}\varphi\,(\varphi-2w)\,\mathrm dc,\qquad \|w\|_2^2=4-8\hat G(L)+2\hat G(2L)+2Q(L),\quad Q(L):=\int_{\mathcal M}e^{-L(V_-+V_+)}\,\mathrm dc .$$
So $\kappa_1(L)<0$ holds exactly when the first-chaos kernel of the BDG action is shorter in $L^2(\mathcal M)$ than its endpoint part $w$. By Last–Penrose, $L\|\bar g\|_2^2$ is the first-chaos variance of $F$.

*Proof.* Expand $(\varphi-w)^2-w^2$. For $\|w\|^2$, expand $(2-A-B)^2$ with $A=e^{-LV_+}$, $B=e^{-LV_-}$, using $\int A=\int B=\hat G(L)$, $\int A^2=\int B^2=\hat G(2L)$ and $\int AB=Q$. $\square$

### Corollary A `[Rigorous Inequality]` (pointwise criterion)
If for some $L$ there is a $\theta\in(0,2)$ with $0\le\varphi(c)\le\theta\,w(c)$ for a.e. $c$, then
$$L^3\kappa_1(L)\le-\frac{2-\theta}{\theta}\,m(L)^2<0 .$$
*Proof.* $\varphi(\varphi-2w)\le\varphi(\varphi-\frac2\theta\varphi)=-\frac{2-\theta}{\theta}\varphi^2$. Integrate and use $\int\varphi^2\ge(\int\varphi)^2=m^2$. $\square$

### Corollary B `[Rigorous Inequality]` (closed-form $L^2$ criterion)
For every $L>0$,
$$\|\varphi\|_2<X_*(L):=2\Big(\sqrt{\hat G(2L)+m(L)}-\sqrt{\hat G(2L)}\Big)\ \Longrightarrow\ \kappa_1(L)<0 .$$
*Proof.* By symmetry, $\int w\varphi=2m-2\int\varphi\,e^{-LV_+}\ge2m-2\|\varphi\|_2\hat G(2L)^{1/2}$. Hence $L^3\kappa_1\le\|\varphi\|^2+4\sqrt{\hat G(2L)}\,\|\varphi\|-4m$, and this is negative exactly when $\|\varphi\|<X_*$. $\square$

$X_*$ depends only on the closed forms of Prop. 2. Values:

| $L$ | $25$ | $50$ | $100$ | $300$ | $10^3$ | $10^4$ | $10^6$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| $m(L)$ | $0.249027$ | $0.369526$ | $0.489986$ | $0.656402$ | $0.789895$ | $0.925819$ | $0.992107$ |
| $\hat G(2L)$ | $0.475114$ | $0.373606$ | $0.286921$ | $0.182029$ | $0.106603$ | $0.036026$ | $0.003737$ |
| $\|w\|_2^2$ | $0.805925$ | $1.256265$ | $1.750730$ | $2.473236$ | $3.066484$ | $3.672039$ | $3.965300$ |
| $X_*(L)^2$ | $0.1046$ | $0.2516$ | $0.4782$ | $0.9565$ | $1.5393$ | $2.5023$ | $3.5103$ |
| $\|\varphi\|_2^2$ (MC, diagnostic) | $0.157\pm0.015$ | $0.281\pm0.021$ | $0.412\pm0.025$ | $0.610\pm0.028$ | — | — | — |

$Q(L)$ was obtained by $160^2$-node Gauss–Legendre quadrature and cross-checked by MC: $Q(25)=0.27486$ (MC) vs $0.27454$, $Q(100)=0.08305$ vs $0.08287$.

---

## 3. Task M1

### 3.1 A rigorous lower limit on the achievable rate
`[Rigorous Inequality]` For every $L>0$,
$$\|\varphi-1\|_{L^2(\mathcal M)}\ \ge\ \|\varphi-1\|_{L^1(\mathcal M)}\ \ge\ 1-m(L)=\int_0^1p_4(\xi)(1+L\xi)e^{-L\xi}\,\mathrm d\xi=\frac{9\sqrt\pi}{2}L^{-1/2}\big(1+O(L^{-1/2}\ln L)\big).$$
Consequences:
1. The global $L^1$ rate $O(L^{-1/2})$ is optimal.
2. $\|\varphi-1\|_2^2\ge(1-m)^2\sim\frac{81\pi}{4}L^{-1}$, so no argument can give $\|\varphi-1\|_2^2=o(L^{-1})$.
3. In the identity
$$L^3\kappa_1+3=\|\varphi-1\|_2^2+2(m-1)-2\int(w-2)\varphi,$$
the term $2(m-1)=-9\sqrt\pi\,L^{-1/2}(1+o(1))$ is exact. Unless the two boundary-layer terms cancel it exactly, the rate of $L^3\kappa_1\to-3$ is at least of order $L^{-1/2}$, so the brief's suggested $O(L^{-1}\ln L)$ rate for $L^3\kappa_1$ is not available. MC *(diagnostic)* gives $(L^3\kappa_1+3)\sqrt L\approx13$, $19$, $23$ at $L=25$, $100$, $300$. *Refinement (Round 16, `docs/task1_lemma_S_results.md` §5.2, `[Conjecture / Open]`):* the boundary-layer profile predicts $L^3\kappa_1+3=(c_{\log}\ln L+c_0)L^{-1/2}+o(L^{-1/2})$ with $c_{\log}\approx0.96$ and $c_0\approx24.6$, i.e. the rate is $\Theta(L^{-1/2}\ln L)$.

### 3.2 Where the $L_1=1.14\times10^{26}$ comes from
Theorem 4.11 uses the uniform bound $|\varphi|\le C_\Psi=253.53$ on the strip $\{\delta(c)<\delta_*(L)\}$, whose volume is $\approx8\delta_*$. The scan below gives *(diagnostic)* $0\le\varphi\le1.25$ at every point sampled, including points with $\delta\to0$. The real $\varphi$ is $O(1)$ and nonnegative in the strip. The loss therefore comes from $C_\Psi$ and from the treatment of the strip, not from the bulk rate. According to report §5 item 3, $L_1\propto C_\Psi^8$ (this scaling was not re-derived here). If so, the sharp value $C_\Psi\approx1.25$ alone would lower $L_1$ by a factor of about $(253.5/1.25)^8\approx3\times10^{18}$, to roughly $4\times10^7$. That is still far above the brief's milestone $10^4$.

### 3.3 The missing lemma
**Lemma S `[Conjecture / Open]`.** For every $L\ge25$ and a.e. $c\in\mathcal M$,
$$0\ \le\ \varphi(c)\ \le\ \theta\,w(c)\qquad\text{with }\theta=1.9 .$$
By Corollary A, Lemma S on an interval $[25,L_S]$ gives $\kappa_1<0$ on that interval with the explicit bound $L^3\kappa_1\le-\frac{0.1}{1.9}m(L)^2$. Combined with Round 14 and Theorem 4.11, Lemma S on $[25,1.14\times10^{26}]$ would give $\kappa_1<0$ on all of $(0,\infty)$ (the brief's gold standard).

*Evidence (diagnostic).* MC of $\varphi$ and $r=\varphi/w$ uses $6\times10^6$ pairs per point; standard errors grow like $L^{3/2}$ at interior points. Each entry is $\varphi\ (r)$. In the row labels only, $\delta$ means $\frac12-(|t|+|\mathbf x|)$; "tip" points lie on the time axis and "corner" points at $t=0$.

| point $(t,\,r)$ | $L=25$ | $50$ | $100$ | $300$ | $1000$ |
|---|---|---|---|---|---|
| centre $(0,0)$ | $1.246\ (0.788)$ | $1.109\ (0.580)$ | $1.02\ (0.51)$ | $1.07\ (0.54)$ | $1.1\pm0.4$ |
| $(0,\frac14)$ | $0.624\ (0.533)$ | $0.915\ (0.553)$ | $1.129\ (0.582)$ | $1.13\ (0.56)$ | $1.1\pm0.2$ |
| $(\frac14,0)$ | $0.816\ (0.747)$ | $1.031\ (0.875)$ | $1.001\ (0.757)$ | $1.03\ (0.61)$ | $1.1\pm0.2$ |
| null boundary, $\delta=0.03$ | $0.0437\ (0.044)$ | $0.0884\ (0.088)$ | $0.169\ (0.166)$ | $0.413\ (0.394)$ | $0.841\ (0.729)$ |
| null boundary, $\delta=0.003$ | $0.0005\ (0.000)$ | $0.0011\ (0.001)$ | $0.0022\ (0.002)$ | $0.0068\ (0.007)$ | $0.0224\ (0.022)$ |
| tip, $\delta=0.02$ | $0.0003\ (0.000)$ | $0.0008\ (0.001)$ | $0.0023\ (0.002)$ | $0.0106\ (0.011)$ | $0.0448\ (0.045)$ |
| corner, $\delta=0.02$ | $0.0001\ (0.006)$ | $0.0003\ (0.007)$ | $0.0006\ (0.008)$ | $0.0020\ (0.009)$ | $0.0069\ (0.011)$ |

Over 16 points $\times$ 5 values of $L$ (full list in Part 4 of the script): $\varphi\ge0$ within MC error everywhere, and $\max r=0.875$, so the largest ratio found is below $2$ by a factor of more than $2.2$. As $L\to\infty$ at interior points, $r\to\frac12$ (since $\varphi\to1$ and $w\to2$).

*Why Lemma S is plausible but not yet proved.* At interior points it follows from Theorem 4.6 once an explicit, uniform rate is available. Near $\partial\mathcal M$ both $\varphi$ and $w$ vanish. Using $|H_0'|\le10$ and $1-e^{-x}\ge x/(1+x)$, one gets rigorously $\varphi\le10L^2V_-V_+$ and $w\ge\frac{LV_-}{1+LV_-}+\frac{LV_+}{1+LV_+}$. This proves the upper half of Lemma S only where $\min(LV_-,LV_+)\lesssim0.16$. The lower half ($\varphi\ge0$) is the hard part: $u_{ab}$ is not small even when $V_\pm$ are, so $H_0'(Lu_{ab})$ takes negative values. A proof needs the boundary-layer profile of the pair-volume law in the scaling variables $(LV_-,LV_+)$, i.e. a uniform-in-$\delta$ version of Steps B–E of Theorem 4.6.

### 3.4 Monte Carlo of $\kappa_1$ (diagnostic)
Split-sample unbiased estimator: 400 random $c$, $2\times1.5\times10^5$ pairs each.

| $L$ | $25$ | $50$ | $100$ | $300$ |
|---|---:|---:|---:|---:|
| $\int\varphi$ (MC) / $m(L)$ (exact) | $0.2495\,/\,0.2490$ | $0.3663\,/\,0.3695$ | $0.4821\,/\,0.4900$ | $0.6472\,/\,0.6564$ |
| $L^3\kappa_1$ | $-0.412\pm0.026$ | $-0.734\pm0.041$ | $-1.101\pm0.053$ | $-1.659\pm0.061$ |

---

## 4. Task M2 (structural)

1. `[Exact Identity]` Prop. 4 is the requested sign-revealing form: $L^3\kappa_1=\|\mathbb E D_\cdot F\|_2^2-\|w\|_2^2$. The negative-definite part $-\|w\|^2$ is explicit (Prop. 4); the positive part is the first-chaos energy of $F$.
2. `[Exact Identity]` Of the three building blocks of $\kappa_1$, only the linear one has a closed-form Mellin transform (Prop. 2). $\kappa_1$ is quadratic in $\varphi$, so its Mellin transform is a Mellin convolution with no sign structure. No Bernstein/complete-monotonicity representation exists either: $L^3\kappa_1(L)$ is negative and decreasing *(diagnostic)*, but $\varphi$ itself is not monotone in $L$ (centre: $1.25\to1.11\to1.02\to1.07$).
3. `[Rigorous Inequality]` Corollary B (Cauchy–Schwarz) is the strongest pure $L^2$ statement available from the closed forms. By the table in §2 *(diagnostic)*, it applies for $L\gtrsim80$ (it holds at $L=100$ and $300$ and fails at $25$ and $50$). An $L^2$ upper bound on $\|\varphi\|_2$ can therefore close $[80,\infty)$ but not $[25,80]$. Corollary A (pointwise) is the structural route for the whole interval.

---

## 5. Task M3: the spacelike $k=2$ sector carries a genuine logarithm

**Theorem M3 `[Rigorous Inequality]`.** Let $L_g=12\cdot864^4=6\,687\,075\,336\,192$. For all $\varepsilon\in(0,1]$ and all $\Lambda\ge L_g$,
$$J_2^{\mathrm{SL}}(\Lambda,\varepsilon)\ \ge\ 1.28\times10^{-10}\,\varepsilon\,\Lambda^{3/2}\ln\frac{\Lambda}{L_g},\qquad\text{equivalently}\qquad B_2^{\mathrm{SL}}(L,\varepsilon)\ \ge\ 4.8\times10^{-11}\,\varepsilon^2L^{-5/2}\ln\frac{L}{L_g},$$
using $J_k=a^2L^4B_k/\varepsilon$ and $a^2=\frac83$ (report §4.5).

*Proof.* This is the finite-domain lower bound of `D:\cst_bdg_02\task1_finite_window.md`. The $k=2$ bulk equals $\frac\varepsilon2\iint\Phi(z_1,z_2)^2$, a sum of squares, so restricting the $(z_1,z_2)$ domain gives a lower bound. The domain used has $z_1,z_2$ **spacelike** separated, at proper distance $d$ with $s=c_4d^4\in[8,12]$. Any causal interval containing both points has $\tau\ge d$, so every endpoint pair in $\Phi$ has $c_4\tau^4\ge8$, where $g''(t)=\frac{2\sqrt6}{9}e^{-t}(4t^3-48t^2+147t-105)>0$. The inner endpoint domain can therefore also be restricted. The resulting box (axial rapidity $|\chi|\le\ln(T/(864d))$, transverse hyperbolic cutoff $X\ge16$) lies inside $\mathcal M$. The $\chi$-length $\frac14\ln(\Lambda/L_g)$ produces the logarithm. The coefficient $150\sum\Delta s\,s_l^{7/2}I^2$ is certified at 36 and 55 digits as $\ge1.286819\times10^{-10}$. Those scripts were re-run under Python 3.9.7 with exit code 0 (log `data\cst_bdg_02_script_runs.log`). $\square$

**Corollary `[Rigorous Inequality]`.** The exponent $\alpha$ in $J_2^{\mathrm{SL}}\asymp\varepsilon\Lambda^{3/2}(\ln\Lambda)^\alpha$ is exactly $1$:
$$1.28\times10^{-10}\ \le\ \liminf_{\Lambda\to\infty}\frac{J_2^{\mathrm{SL}}}{\varepsilon\Lambda^{3/2}\ln\Lambda}\ \le\ \limsup_{\Lambda\to\infty}\frac{J_2^{\mathrm{SL}}}{\varepsilon\Lambda^{3/2}\ln\Lambda}\ \le\ 2.084\times10^3 .$$
The upper bound is from Theorems 4.8–4.9 of the report, since $J_2^{\mathrm{SL}}\le J_2$. The report's sharper lower constant $2.934\times10^{-3}$ (Round 10) is not used here because it has not been independently audited. Therefore **no log-free bound $B_2^{\mathrm{SL}}\le C_{\mathrm{SL}}\varepsilon^2L^{-5/2}$ exists**, and the brief's first alternative is impossible. Together with Theorem 4.10 (timelike sector log-free), the whole $\Lambda^{3/2}\ln\Lambda$ term of $\tilde J^6_{\mathrm c}$ comes from the spacelike $k=2$ sector. What remains open is the existence and value of the limit $c_2$ (diagnostic $\approx0.530$).

---

## 6. Task M4
`[Conjecture / Open]` Not addressed in this round. Polishing the $k\ge3$ constants does not affect the sign question for $\kappa_1$.

---

## 7. Single-variable checks for 45-digit `mpmath`

| # | Statement | Expected |
|---|---|---|
| 1 | $-s\,M(s+1)\,\Pi(s)-1$ at $s\in\{-0.9,-0.7,-0.6\}$ | $0$ (exact rational identity) |
| 2 | $X\int_0^1p_4(\xi)H_0(X\xi)\,\mathrm d\xi+1-e^{-X}$ at $X\in\{10^{-2},1,10,10^2\}$ | $0$ |
| 3 | $\hat G(L)$ closed form minus $\int_0^1p_4e^{-L\xi}$ at $L\in\{1,25,10^4\}$ | $0$; $\hat G(25)=0.586671885560\ldots$ |
| 4 | $m(L)=1-\int_0^1p_4(1+L\xi)e^{-L\xi}$ at $L=25,100$ | $0.2490271073\ldots$, $0.4899856201\ldots$ |
| 5 | $\lim_{L\to\infty}\sqrt L\,(1-m(L))$ | $\frac92\sqrt\pi=7.976042329\ldots$ |
| 6 | $X_*(L)^2$ at $L=25,100,300$ | $0.1046$, $0.4782$, $0.9565$ |
| 7 | $\sup_{t\ge0}|H_0'(t)|$; $\min_{t\ge0}H_0'(t)$ | $10$; $-1.598043\ldots$ at $t\approx1.0323$ |
| 8 | $\int_0^1p_4(\xi)\xi^{-s}\,\mathrm d\xi$ vs $M(s)$ at $s=-0.3,0.1$ | $0.3081854043\ldots$, $1.6534391534\ldots$ |
| 9 | M3 constant: $\frac38\times1.28\times10^{-10}$; $L_g=12\cdot864^4$ | $4.8\times10^{-11}$; $6687075336192$ |

---

## 8. Remaining open items (replacing brief items M1, M3)
1. **Lemma S** ($0\le\varphi\le1.9\,w$ for $L\ge25$). This is now the only missing step for $\kappa_1<0$ on $(0,\infty)$. A partial version on $[25,L_S]$ moves the lower end; a uniform version for large $L$, proved from a boundary-layer analysis, would replace Theorem 4.11 entirely. The hard half is $\varphi\ge0$ near $\partial\mathcal M$.
2. An explicit bound $\sup_c|\varphi(c)|\le C$ with $C\approx1.3$ instead of $253.5$. Even this alone would cut $L_1$ by $\sim10^{18}$, if $L_1\propto C_\Psi^8$ holds.
3. The boundary-layer constant $\kappa_{1/2}$ in $L^3\kappa_1=-3+\kappa_{1/2}L^{-1/2}+o(L^{-1/2})$. It contains the exact piece $-9\sqrt\pi$ from Prop. 2; MC suggests the total is $\approx+20$.
4. Existence and value of $c_2=\lim J_2^{\mathrm{SL}}/(\varepsilon\Lambda^{3/2}\ln\Lambda)$ (M3 now fixes the exponent).
5. M4.
