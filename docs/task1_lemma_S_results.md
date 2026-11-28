# Task 1: Lemma S Programme — Exact Null-Frame Reduction and the Boundary-Layer Profile of $\varphi$

Context: `docs/task_pure_math_derivations_results.md` (§3.3) reduced the open sign problem for $\kappa_1$ to

**Lemma S `[Conjecture / Open]`.** For every $L\ge25$ and a.e. $c\in\mathcal M$: $0\le\varphi(c)\le\theta\,w(c)$ with $\theta=1.9$.

By Corollary A of that file, Lemma S gives $L^3\kappa_1(L)\le-\frac{2-\theta}{\theta}\,m(L)^2<0$. This round attacks Lemma S. Reproduction: `scripts/task1_lemma_S_boundary_layer.py` (numpy only, about 4 min).

Labels: `[Exact Identity]`, `[Rigorous Inequality]`, `[Conjecture / Open]`. Evidence that is not a proof is marked *(diagnostic)*.

---

## 0. Outcome

| Item | Result | Label |
|---|---|---|
| Lemma S itself | **Not proved.** It is now reduced to three explicit sub-problems (§6). | `[Conjecture / Open]` |
| Theorem L1 | Exact null-frame representation of $\varphi_L(c)$ for every $c$ and $L$, with only $L$-independent ingredients on the past side | `[Exact Identity]` |
| Prop. L4 | Exact finite-$L$ reduction of the inner $b$-integral to a 3D integral of one closed-form kernel $Q$ | `[Exact Identity]` |
| Theorem L2 | Exact large-$L$ limit of $\varphi$ in the null-boundary layer: a two-parameter profile $\Phi_{\mathrm{bl}}(\pi_0,\rho)$, given as a 3D integral of one closed-form kernel $T_1$ (erfc and Gaussians) | `[Exact Identity]` |
| Prop. L3 | $\Phi_{\mathrm{bl}}>0$ for small $\pi_0$, with the exact leading coefficient | `[Rigorous Inequality]` |
| Profile bounds | $0<\Phi_{\mathrm{bl}}\le0.8079\,(2-e^{-\pi_0^2})$ on the scanned domain. Finite-$L$ Monte Carlo gives $\max\varphi/w=0.879$. | *(diagnostic)* |
| Sum rules | The profile reproduces the exact coefficient $-\frac92\sqrt\pi$ of $\int\varphi$ to $0.06\%$. This is an independent check of Theorem L2 and of the layer picture. | `[Conjecture / Open]` (numerical identities) |
| $\kappa_1$ asymptotics | $L^3\kappa_1=-3+(c_{\log}\ln L+c_0)L^{-1/2}+o(L^{-1/2})$ with $c_{\log}\approx0.96$ and $c_0\approx24.6$. This corrects the "$\Theta(L^{-1/2})$" statement in the previous file. | `[Conjecture / Open]` |

---

## 1. Null frame and notation

Fix $c\in\mathcal M$ with lightcone coordinates $(u,v)$, and orient the spatial axis along $c$. Let $n=(1,0,0,1)$ and $m=(1,0,0,-1)$, so that $n^2=m^2=0$ and $n\cdot m=2$. Write
$$x=\alpha\,n+\beta\,m+\xi,\qquad \xi\perp n,m,\qquad x^2=4\alpha\beta-|\xi|^2,\qquad \mathrm d^4x=2\,\mathrm d\alpha\,\mathrm d\beta\,\mathrm d^2\xi .$$
Volumes are measured in diamond units, $\mathrm d\mu=\frac{24}{\pi}\mathrm d^4x$, so that $\mathrm{vol}\,I(x,y)=\big((y-x)^2\big)^2$. Then
$$P=c-q_-=\tfrac u2\,n+\tfrac v2\,m,\qquad F=q_+-c=\tfrac{1-u}2\,n+\tfrac{1-v}2\,m,\qquad V_-=u^2v^2,\ V_+=(1-u)^2(1-v)^2 .$$
Kernels, with $H_0'(t)=e^{-t}\big(10-25t+12t^2-\frac43t^3\big)$:
$$Q(x)=\int_x^\infty H_0'(t^2)\,\mathrm dt,\qquad T(x)=\int_x^\infty(t-x)\,H_0'(t^2)\,\mathrm dt,\qquad T_1(y)=\int_0^yT=-\frac12\int_y^\infty(t-y)^2H_0'(t^2)\,\mathrm dt .$$
**Closed forms `[Exact Identity]`.** Let $J_k(x)=\int_x^\infty t^ke^{-t^2}\mathrm dt$, so that $J_0=\frac{\sqrt\pi}2\operatorname{erfc}x$, $J_1=\frac12e^{-x^2}$ and $J_k=\frac{k-1}2J_{k-2}+\frac12x^{k-1}e^{-x^2}$. With $(c_0,c_2,c_4,c_6)=(10,-25,12,-\frac43)$:
$$Q=\sum_kc_kJ_k,\qquad T=\sum_kc_k\big(J_{k+1}-xJ_k\big),\qquad T_1=-\frac12\sum_kc_k\big(J_{k+2}-2yJ_{k+1}+y^2J_k\big).$$
Exact values: $Q(0)=2\sqrt\pi$; $T(0)=\frac12\int_0^\infty H_0'=\frac12$; $T_1(0)=0$; $T_1(\infty)=-\int_0^\infty T=-\frac14\int_0^\infty s^{1/2}H_0'(s)\,\mathrm ds=0$. The last value holds because $\Gamma(\frac32)\big[10-25\cdot\frac32+12\cdot\frac{15}4-\frac43\cdot\frac{105}8\big]=0$; this is the same sum rule as Step D of Theorem 4.6.

---

## 2. Theorem L1 `[Exact Identity]` (null-frame scaling representation)

For every $L>0$ and $c\in\mathcal M$,
$$\varphi_L(c)=\int_{I(-\hat P,0)}\mathrm d\mu(a)\int_{I(0,\hat F)}\mathrm d\mu(b)\;H_0'\Big(\big((b-a)^2\big)^2\Big),$$
$$\hat P=\tfrac u2\,n+\tfrac{\sqrt L\,v}{2}\,m,\qquad \hat F=\tfrac{1-u}2\,n+\tfrac{\sqrt L\,(1-v)}2\,m .$$
*Proof.* Let $\Lambda_L(\alpha n+\beta m+\xi)=\alpha n+\sqrt L\,\beta m+L^{1/4}\xi$. This is a dilation by $L^{1/4}$ composed with a boost along $n$. It maps causal intervals to causal intervals, satisfies $(\Lambda_Lx)^2=\sqrt L\,x^2$, and has determinant $L$. Substituting $a=c+\Lambda_L^{-1}\tilde a$ and $b=c+\Lambda_L^{-1}\tilde b$ in $\varphi=L^2\iint_{a\prec c\prec b}H_0'(L\,u_{ab})\,\mathrm da\,\mathrm db$ turns $L\,u_{ab}$ into $((\tilde b-\tilde a)^2)^2$ and $L^2\,\mathrm da\,\mathrm db$ into $\mathrm d\mu(\tilde a)\,\mathrm d\mu(\tilde b)$. $\square$

In particular $\varphi_L(c)$ depends only on the boost class of $(\hat P,\hat F)$, i.e. on the three invariants $LV_-$, $LV_+$ and $\sqrt L\,P\!\cdot\!F$.

## 3. Proposition L4 `[Exact Identity]` (finite-$L$ reduction of the inner integral)

Write $\hat P=A\,n+e\,m$, $\hat F=B\,n+B'\,m$ and $a=-(\alpha n+\beta m+\xi)$ with $a\in I(-\hat P,0)$. Set $p^2=4\alpha\beta-|\xi|^2$ and $f^2=(\hat F-a)^2=4(B+\alpha)(B'+\beta)-|\xi|^2$. Then
$$g(a):=\int_{I(0,\hat F)}H_0'\Big(\big((b-a)^2\big)^2\Big)\mathrm d\mu(b)=\frac{12}{\pi}\int_0^B\frac{\mathrm d\beta_1}{\beta_1+\alpha}\int_{|\eta|^2\le R^2(\beta_1)}\big[Q(x_0)-Q(x_1)\big]\,\mathrm d^2\eta,$$
where
$$R^2=\frac{4B'\beta_1(B-\beta_1)}{B},\qquad x_0=\frac{\alpha}{\beta_1}\Big|\eta-\frac{\beta_1}{\alpha}\xi\Big|^2+\Big(1+\frac{\beta_1}{\alpha}\Big)p^2,$$
$$x_1=\frac{\beta_1+\alpha}{B+\alpha}\,f^2-\frac{B+\alpha}{B-\beta_1}\Big|\eta+\frac{B-\beta_1}{B+\alpha}\,\xi\Big|^2 ,$$
and $\varphi_L(c)=\int_{I(-\hat P,0)}g\,\mathrm d\mu$.

*Proof.* Write $b=\beta_1n+\beta_2m+\eta$. Then $b\in I(0,\hat F)$ iff $0<\beta_1<B$ and $\frac{|\eta|^2}{4\beta_1}<\beta_2<B'-\frac{|\eta|^2}{4(B-\beta_1)}$. This $\beta_2$-interval is nonempty iff $|\eta|<R$. The quantity $(b-a)^2=4(\beta_1+\alpha)(\beta_2+\beta)-|\eta+\xi|^2$ is affine in $\beta_2$ with slope $4(\beta_1+\alpha)$, so $\int\mathrm d\beta_2\,H_0'(x^2)=[Q(x_0)-Q(x_1)]/(4(\beta_1+\alpha))$. Here $x_0$ and $x_1$ are the values at the two endpoints, and completing the square gives the stated forms. The prefactor is $\frac{24}\pi\cdot2\cdot\frac14$. $\square$

*Checks (diagnostic).* At 50 random points the completed-square forms of $x_0$ and $x_1$ agree with direct evaluation to $\le1.1\times10^{-14}$. MC evaluation of the reduced formula vs direct pair MC:

| $(u,v,L)$ | $(0.3,0.1,100)$ | $(0.5,0.25,40)$ | $(0.15,0.05,400)$ |
|---|---:|---:|---:|
| Prop. L4 | $0.819\pm0.022$ | $1.174\pm0.046$ | $0.554\pm0.014$ |
| direct MC | $0.7909\pm0.0035$ | $1.1390\pm0.0043$ | $0.5423\pm0.0040$ |

---

## 4. Theorem L2 `[Exact Identity]` (null-boundary layer profile)

Fix $u\in(0,1)$ and $\pi_0>0$, and put $\rho=\frac{1-u}u$ and $c_L=c\big(u,\ v=\frac{\pi_0}{u\sqrt L}\big)$, so that $LV_-(c_L)=\pi_0^2$. Then
$$\lim_{L\to\infty}w(c_L)=2-e^{-\pi_0^2},\qquad \lim_{L\to\infty}\varphi_L(c_L)=\Phi_{\mathrm{bl}}(\pi_0,\rho),$$
$$\boxed{\;\Phi_{\mathrm{bl}}(\pi_0,\rho)=144\,\pi_0\int_0^1\!\mathrm ds\int_0^1\!\mathrm dt\int_1^{1+\rho/s}\frac{\lambda-1}{\lambda^2}\Big[T_1\big(\lambda\pi_0\,st\big)-T_1\big(\lambda\pi_0\,(s+t-1)_+\big)\Big]\mathrm d\lambda\;}$$

*Proof.*
1. *Fixed past side.* By Theorem L1, with $v=\pi_0/(u\sqrt L)$: $\hat P=\frac u2n+\frac{\pi_0}{2u}m$ is independent of $L$. Also $\hat F_L=Bn+B'_Lm$ with $B=\frac{1-u}2$ fixed and $B'_L=\frac12(\sqrt L-\pi_0/u)$ increasing to $\infty$.
2. *Monotone domains.* Since $(B''-B')m$ is future-null, $I(0,\hat F_L)$ increases with $L$, and its union is the slab $S_B=I^+(0)\cap\{\beta_1<B\}$.
3. *Absolute integrability.* Let $h(t)=e^{-t}(10+25t+12t^2+\frac43t^3)\ge|H_0'(t)|$. Steps 5–6 below, applied with $h$ and justified by Tonelli, give a convergent majorant: $T_1^h$ is increasing, so $T_1^h(\cdot)-T_1^h(\cdot)\le T_1^h(\infty)=\frac14\int_0^\infty s^{1/2}h(s)\,\mathrm ds<\infty$. Moreover $\int_1^{1+\rho/s}\frac{\lambda-1}{\lambda^2}\,\mathrm d\lambda\le\ln(1+\rho/s)$ and $\int_0^1\ln(1+\rho/s)\,\mathrm ds=(1+\rho)\ln(1+\rho)-\rho\ln\rho<\infty$. By dominated convergence, $\varphi_L(c_L)\to\int_{I(-\hat P,0)}\int_{S_B}H_0'$.
4. *$w$.* $LV_-=\pi_0^2$, and $LV_+=L(1-u)^2(1-v)^2\to\infty$.
5. *Inner integral on $S_B$* (Frullani-type). In Prop. L4 with $B'=\infty$, the $\beta_2$-range is $(|\eta|^2/(4\beta_1),\infty)$ and $\eta$ ranges over $\mathbb R^2$. The $\eta$-integral of $Q(x_0)$ is $\pi\frac{\beta_1}{\alpha}\int_0^\infty Q(z+c_0)\,\mathrm dz=\pi\frac{\beta_1}{\alpha}T(c_0)$, with $c_0=(1+\beta_1/\alpha)p^2$. Substituting $\lambda=1+\beta_1/\alpha$ gives
$$g_\infty(a)=12\int_1^{1+B/\alpha}\Big(1-\frac1\lambda\Big)\,T\big(\lambda p^2\big)\,\mathrm d\lambda .$$
6. *Outer integral.* Parametrize $a$ by $\alpha=sA$, $\beta=te$, $\xi=2\sqrt{Ae}\,\zeta$. Then $\mathrm d^4a=\frac{\pi_0^2}2\,\mathrm ds\,\mathrm dt\,\mathrm d^2\zeta$, where $\pi_0=4Ae=\hat P^2$. The domain is $|\zeta|^2\le\min(st,(1-s)(1-t))$, and $p^2=\pi_0\sigma$ with $\sigma=st-|\zeta|^2\in[(s+t-1)_+,\,st]$. Since $\mathrm d^2\zeta=\pi\,\mathrm d\sigma$ and $\int T(\lambda\pi_0\sigma)\,\mathrm d\sigma=T_1(\lambda\pi_0\sigma)/(\lambda\pi_0)$, the boxed formula follows. $\square$

**Remarks.**
- *Null-needle limit `[Exact Identity]`.* As $p^2\to0$, $g_\infty\to6\big(B/\alpha-\ln(1+B/\alpha)\big)>0$. The kernel becomes manifestly positive because integrating $H_0'$ along the long null direction leaves only $\int_0^\infty H_0'=1$.
- *Time reflection.* $(u,v)\mapsto(1-v,1-u)$ gives the same profile at the future null boundary, with $\pi_+=\sqrt{LV_+}$ and $\rho'=v/(1-v)$.

### Proposition L3 `[Rigorous Inequality]` (small $\pi_0$)
For every $\rho\in(0,\infty)$,
$$\lim_{\pi_0\to0}\frac{\Phi_{\mathrm{bl}}(\pi_0,\rho)}{\pi_0^2}=6\,E(\rho),\qquad E(\rho)=\int_0^16s(1-s)\Big[\frac\rho s-\ln\Big(1+\frac\rho s\Big)\Big]\mathrm ds>0 .$$
Hence $\Phi_{\mathrm{bl}}(\pi_0,\rho)>0$ for all sufficiently small $\pi_0$.

*Proof.* The bracket divided by $\pi_0$ equals $\lambda\int_{(s+t-1)_+}^{st}T(\lambda\pi_0\sigma)\,\mathrm d\sigma$. Since $|T(x)|\le\int_0^\infty t\,|H_0'(t^2)|\,\mathrm dt=\frac12\int_0^\infty|H_0'|=:C_T<\infty$, it is dominated by $C_T\lambda\,(st-(s+t-1)_+)$. This bound is integrable against $\frac{\lambda-1}{\lambda^2}\mathrm d\lambda\,\mathrm ds\,\mathrm dt$, because $\int_1^{1+\rho/s}\frac{\lambda-1}\lambda\,\mathrm d\lambda\le\rho/s$ and $\int_0^1(st-(s+t-1)_+)\,\mathrm dt=\frac12s(1-s)$. By continuity of $T$ at $0$ and dominated convergence, the bracket divided by $\pi_0$ tends to $\frac12\lambda\,(st-(s+t-1)_+)$. Hence $\Phi_{\mathrm{bl}}/\pi_0^2\to72\int_0^1\frac{s(1-s)}2\big[\frac\rho s-\ln(1+\frac\rho s)\big]\mathrm ds=6E(\rho)$. Finally $E(\rho)>0$ because $x>\ln(1+x)$ for $x>0$. $\square$

Check: $E(7/3)=5.1283480$, and $\Phi_{\mathrm{bl}}(0.01,7/3)/(6\cdot10^{-4}E)=0.963$; the deviation is linear in $\pi_0$.

---

## 5. Numerical evaluation of the profile *(diagnostic, deterministic quadrature)*

**Quadrature.** Log-graded Gauss–Legendre in $s$ and $t$ (split at $t=1-s$) and in $\mu=\ln\lambda$. The tabulated $T_1$ has interpolation error $<10^{-9}$. Convergence: $\Phi_{\mathrm{bl}}(0.45,1)=0.795023411$ and $\Phi_{\mathrm{bl}}(1.05,1)=1.110693277$, stable to $10^{-8}$ under refinement.

**Validation against direct pair MC** ($3\times10^6$ pairs per point):

| $u$ | $L$ | $\pi_0=0.1$ | $0.3$ | $0.6$ | $1.0$ |
|---|---|---|---|---|---|
| $0.3$ | $10^3$ | $0.2019\pm0.0021$ | $0.785\pm0.015$ | $0.972\pm0.046$ | $0.78\pm0.10$ |
| $0.3$ | $10^4$ | $0.2071\pm0.0071$ | $0.784\pm0.053$ | $1.19\pm0.17$ | $0.92\pm0.38$ |
| $0.3$ | $\Phi_{\mathrm{bl}}$ | $0.2072$ | $0.7853$ | $0.9704$ | $0.9897$ |
| $0.6$ | $10^3$ | $0.0516\pm0.0006$ | $0.3386\pm0.0048$ | $0.801\pm0.017$ | $1.107\pm0.039$ |
| $0.6$ | $10^4$ | $0.0548\pm0.0020$ | $0.307\pm0.016$ | $0.877\pm0.057$ | $1.12\pm0.14$ |
| $0.6$ | $\Phi_{\mathrm{bl}}$ | $0.0530$ | $0.3431$ | $0.8150$ | $1.1242$ |

**Profile table** ($\rho=10^5$ represents the tip limit $\rho\to\infty$):

| $\rho\backslash\pi_0$ | $0.05$ | $0.1$ | $0.2$ | $0.45$ | $0.75$ | $1.05$ | $1.4$ | $2.0$ | $3.0$ |
|---|---|---|---|---|---|---|---|---|---|
| $0.05$ | $0.0003$ | $0.0011$ | $0.0043$ | $0.0198$ | $0.0486$ | $0.0850$ | $0.1336$ | $0.2261$ | $0.3894$ |
| $0.2$ | $0.0026$ | $0.0101$ | $0.0372$ | $0.1541$ | $0.3374$ | $0.5248$ | $0.7210$ | $0.9746$ | $1.1820$ |
| $0.5$ | $0.0097$ | $0.0365$ | $0.1278$ | $0.4571$ | $0.8265$ | $1.0575$ | $1.1685$ | $1.1541$ | $1.0446$ |
| $1$ | $0.0240$ | $0.0866$ | $0.2790$ | $0.7950$ | $1.0891$ | $1.1107$ | $1.0537$ | $1.0061$ | $1.0000$ |
| $2$ | $0.0538$ | $0.1801$ | $0.4953$ | $0.9518$ | $0.9974$ | $0.9945$ | $0.9985$ | $0.9999$ | $1.0000$ |
| $4$ | $0.1069$ | $0.3096$ | $0.6391$ | $0.8725$ | $0.9635$ | $0.9910$ | $0.9984$ | $0.9999$ | $1.0000$ |
| $10$ | $0.1996$ | $0.3997$ | $0.6014$ | $0.8631$ | $0.9635$ | $0.9910$ | $0.9984$ | $0.9999$ | $1.0000$ |
| $10^5$ | $0.2173$ | $0.3774$ | $0.5989$ | $0.8631$ | $0.9635$ | $0.9910$ | $0.9984$ | $1.0000$ | $1.0000$ |

Findings over $\rho\in[10^{-3},10^5]$ and $\pi_0\in[0.02,4]$ (221 grid points plus a $13\times17$ refinement):
- $\Phi_{\mathrm{bl}}>0$ everywhere. For $\rho\ge0.5$, $\Phi_{\mathrm{bl}}/\pi_0^2\ge0.0625$ on the grid.
- $\displaystyle\max\frac{\Phi_{\mathrm{bl}}}{2-e^{-\pi_0^2}}=0.80786$, attained at $(\rho,\pi_0)=(1.75,0.50)$.
- $\Phi_{\mathrm{bl}}-1$ decays faster than any power for $\rho\ge1$: $|\Phi_{\mathrm{bl}}-1|\le3\times10^{-8}$ for $\pi_0\ge5$.

**Corner profile.** The limit $\Psi_{\mathrm c}(\kappa):=\lim_{\rho\to0}\Phi_{\mathrm{bl}}(\kappa/\rho,\rho)$ exists numerically. The values for $\rho=0.1$, $0.03$ and $0.01$ coincide to $3\times10^{-3}$. The scaling variable is $\kappa=\pi_0\rho=v(1-u)\sqrt L$, which is symmetric between the two null boundaries; the corner is therefore one object described by both layers. $\max\Psi_{\mathrm c}=1.2414$ (near $\kappa\approx0.7$), where $w\to2$, so $\Psi_{\mathrm c}/w\le0.63$.

**Finite-$L$ scan** (direct MC, 44 lattice points in $(u,v)$ with $v$ down to $10^{-3}$, $L\in\{25,40,70,150,400,1000,3000\}$, plus 16 earlier points). Among the 283 entries whose relative MC error is $<10\%$: $\varphi>0$ in all of them, and $\max\varphi/w=0.879$ (at $(u,v,L)=(0.3,0.25,40)$). No entry with relative error $<50\%$ has $\varphi<0$.

### 5.1 Sum rules: an independent check of the layer picture
Three numerical identities `[Conjecture / Open]`:
$$\text{(SR1)}\quad J(\rho):=\int_0^\infty\big(\Phi_{\mathrm{bl}}(\pi_0,\rho)-1\big)\mathrm d\pi_0=-\frac{\sqrt\pi}8\quad\text{for every }\rho ,$$
$$\text{(SR2)}\quad\int_0^\infty\big(\Psi_{\mathrm c}(\kappa)-1\big)\mathrm d\kappa=0,\qquad\text{(SR3)}\quad\int_0^\infty\big(\Psi_{\mathrm c}(\kappa)-1\big)\ln\kappa\,\mathrm d\kappa=\frac{\sqrt\pi}4 .$$
Numerically:
- SR1: $J(1)=-0.2215568$ vs $-\sqrt\pi/8=-0.2215567$. $J(\rho)$ is constant to 5 digits for $\rho\in[0.03,35]$ (16 nodes).
- SR2: $-0.0022$ at $\rho=0.01$ and $-0.00044$ at $\rho=0.002$, consistent with $O(\rho)\to0$.
- SR3: $0.44350$ vs $0.44311$.

**Consistency with Prop. 2 of the previous file.** Under formal matched asymptotics, split $\mathcal M$ at $t=0$: the past layer covers $v\le1-u$ and the future layer the rest. Truncating the past-layer $\pi_0$-integral at $v=1-u$ removes the corner double count, and that correction equals $-6\int(\Psi_{\mathrm c}-1)\ln\kappa$ per cone. Hence
$$\int_{\mathcal M}(\varphi-1)\,\mathrm dc=L^{-1/2}\Big[2\cdot6J-12\int(\Psi_{\mathrm c}-1)\ln\kappa\Big]+o(L^{-1/2})=L^{-1/2}\Big[-\tfrac32\sqrt\pi-12\cdot0.44350\Big]=-7.9807\,L^{-1/2}.$$
The exact value from Prop. 2 is $-\frac92\sqrt\pi\,L^{-1/2}=-7.9760\,L^{-1/2}$, an agreement to $0.06\%$. With SR1–SR3 taken as exact, the bracket equals $-\frac32\sqrt\pi-3\sqrt\pi=-\frac92\sqrt\pi$ identically. SR2 is also forced by the exact Prop. 2: without it the corner would produce an $L^{-1/2}\ln L$ term in $\int\varphi$, which Prop. 2 excludes. This is strong evidence that Theorem L2 plus the corner profile captures all $O(L^{-1/2})$ structure of $\varphi$.

### 5.2 Consequence for $\kappa_1$ `[Conjecture / Open]`
The same bookkeeping applied to $L^3\kappa_1+3=\int(\varphi^2-2w\varphi+3)$ uses the per-cone integrand $(\Phi-1)^2-2(\Phi-1)+2e^{-\pi_0^2}\Phi$, and in the corner $(\Psi_{\mathrm c}-1)^2-2(\Psi_{\mathrm c}-1)$. The corner part has nonzero integral, which produces a logarithm:
$$L^3\kappa_1(L)=-3+\frac{c_{\log}\ln L+c_0}{\sqrt L}+o\big(L^{-1/2}\big),\qquad c_{\log}=6\int_0^\infty(\Psi_{\mathrm c}-1)^2\,\mathrm d\kappa\approx0.96,\quad c_0\approx24.6 .$$
- The correction is $\Theta(L^{-1/2}\ln L)$, not $\Theta(L^{-1/2})$. This refines §3.1 item 3 of `task_pure_math_derivations_results.md`. That item's rigorous content, the lower bound $\|\varphi-1\|_1\ge1-m(L)$, is unaffected.
- Comparison with MC: the two-term formula gives $-0.10$ at $L=100$ and $-1.26$ at $L=300$, against MC values $-1.10\pm0.05$ and $-1.66\pm0.06$. So the two-term asymptotics is not yet accurate at $L\le300$, and higher-order terms are large. It predicts $L^3\kappa_1=-2.01$ at $L=10^3$ and $-2.67$ at $L=10^4$.
- $c_0$ comes from a 16-node $u$-quadrature after subtracting the $A/\rho$ singularity, where $A=\int[(\Psi_{\mathrm c}-1)^2-2(\Psi_{\mathrm c}-1)]=0.1609$. Its uncertainty is estimated at $\pm0.5$.

---

## 6. Status of Lemma S and the remaining steps

**What is now established.**
1. `[Exact Identity]` $\varphi_L$ has an exact null-frame representation (Theorem L1), and its inner integral has an exact finite-$L$ reduction to a single closed-form kernel $Q$ (Prop. L4).
2. `[Exact Identity]` In the null-boundary layer, $\varphi_L\to\Phi_{\mathrm{bl}}(\pi_0,\rho)$ and $w\to2-e^{-\pi_0^2}$ (Theorem L2). Consequently Lemma S, restricted to the limit layer, is the explicit two-parameter inequality
$$0\le\Phi_{\mathrm{bl}}(\pi_0,\rho)\le\theta\,\big(2-e^{-\pi_0^2}\big)\qquad(\pi_0,\rho>0).$$
3. `[Rigorous Inequality]` The lower half holds for small $\pi_0$ (Prop. L3).
4. *(diagnostic)* The inequality holds on the scanned domain with $\theta_{\mathrm{bl}}=0.808$. Finite-$L$ MC gives $\theta=0.879$. Both are far below $1.9$; even $\theta=1$ would suffice and give $L^3\kappa_1\le-m(L)^2$.

**What remains.**
- **(S-i)** Certify the two-parameter inequality for $\Phi_{\mathrm{bl}}$ on $(0,\infty)^2$. The ingredients are a 3D integral with elementary kernels, which suits 45-digit `mpmath.iv`. The tails need analytic control: $\pi_0\to0$ (Prop. L3 with an explicit remainder), $\pi_0\to\infty$ (rate of $\Phi_{\mathrm{bl}}\to1$), $\rho\to0$ (corner profile $\Psi_{\mathrm c}$; proving that the limit exists is open), and $\rho\to\infty$ (tip limit). The tip limit is only conditionally convergent: with $|H_0'|$ in place of $H_0'$ the $\lambda$-integral diverges logarithmically, so it needs the cancellation $T_1(\infty)=0$. The proof of Theorem L2 does not cover $\rho=\infty$.
- **(S-ii)** A uniform error bound $\sup_c|\varphi_L(c)-\Phi_{\mathrm{comp}}(c)|\le C\,L^{-1/2}$. Here $\Phi_{\mathrm{comp}}(c)=\Phi_{\mathrm{bl}}(uv\sqrt L,\frac{1-u}u)$ for $t\le0$, and its time-reflection for $t>0$; the two agree in the corner through $\Psi_{\mathrm c}$. Prop. L4 gives the exact difference: the $Q(x_1)$ term plus the disc truncation $|\eta|\le R$. Both are exponentially small except where $\beta_1+\alpha\lesssim1/B'$. Together with (S-i), this would prove Lemma S for $L\ge L_S$, with an explicit $L_S$, and would replace Theorem 4.11.
- **(S-iii)** The compact range $L\in[25,L_S]$, by certified quadrature of Prop. L4.
- Analytic proofs of SR1–SR3 (SR1 is a one-parameter family of identities; it is presumably the local form of Prop. 2).

---

## 7. Values for 45-digit `mpmath` spot checks

| # | Quantity | Expected |
|---|---|---|
| 1 | $T(0)$; $Q(0)$; $T_1(0)$; $\int_0^\infty T$ | $\frac12$; $2\sqrt\pi$; $0$; $0$ |
| 2 | $T(0.5)$; $T_1(0.5)$; $T_1(1)$; $Q(1)$ | $-0.184666169206$; $-0.001547747438$; $-0.033552624500$; $-0.300774192172$ |
| 3 | $\min T_1$; $\max T_1$ on $[0,\infty)$ | $-0.037674$; $0.042306$ |
| 4 | $E(1)$; $E(7/3)$ | $1.7725887213$; $5.1283480029$ |
| 5 | $\Phi_{\mathrm{bl}}(0.45,1)$; $\Phi_{\mathrm{bl}}(1.05,1)$ | $0.795023411$; $1.110693277$ |
| 6 | $\max_{\rho,\pi_0}\Phi_{\mathrm{bl}}/(2-e^{-\pi_0^2})$ | $0.8079$ at $(1.75,0.50)$ (refined in Round 17 to $0.80811232467091$ at $(1.703396654, 0.499399519)$) |
| 7 | SR1 at $\rho=1$; SR3 | $-\sqrt\pi/8=-0.2215567$; $\sqrt\pi/4=0.4431135$ |

---

## 8. Round 17 Addendum (`[Exact Identity]` + `[Rigorous Inequality]`, 45-digit `mpmath.iv`)

Independent 45-digit `mpmath` audit (`scripts/audit_task1_r15_r16_mpmath45.py`) verified all 16 spot-checks of Rounds 15–16 (noting only a $\sim 2\times 10^{-8}$ linear-interpolation bias in item `#5` from the `h = 5e-5` `T1TAB` table). Round 17 (`scripts/task1_round17_lemma_s_cert.py`, summary in `results/task1_round17_lemma_s_summary.json`) then **closes Sub-problem (S-i), corner/tip limit existence, and all three sum rules SR1–SR3 completely**:

1. **Theorem L5 `[Exact Identity]` (Exact 1D & Elementary Closed-Form Collapse of $\Phi_{\mathrm{bl}}, \Psi_{\mathrm{c}}, \Phi_{\mathrm{tip}}$).** Integrating $t$ out of Theorem L2 gives $T_2(y) := \int_0^y T_1(u)\,\mathrm{d}u = \frac{1}{4}y^2 e^{-y^2} - \frac{\sqrt\pi}{3}y^3\operatorname{erfc}(y)$ and $T_3(y) := \int_0^y T_2(u)\,\mathrm{d}u = \frac{1}{12}y^3 e^{-y^2} - \frac{\sqrt\pi}{12}y^4\operatorname{erfc}(y)$, collapsing the 3D integral to a single 1D integral $\Phi_{\mathrm{bl}}(\pi_0, \rho) = \int_0^{1+\rho} K_\rho(z)\,T_2(\pi_0 z)\,\mathrm{d}z$ with continuous piecewise-cubic weight $K_\rho(z) = \frac{144}{z^3}\int_{\max(0,z-\rho)}^{\min(1,z)}(1-s)(z-s)\,\mathrm{d}s$. Writing $K_\rho$ via its four jumps at $z\in\{0,1,\rho,1+\rho\}$ yields a **universal elementary closed form** (zero integrals, no $\rho<1$/$\rho\ge 1$ split; agrees with 1D quadrature to $2.63\times 10^{-45}$) in terms of $G_m(x)=\int_x^\infty y^{-m}T_2(y)\,\mathrm{d}y$ ($m=0,1,2,3$) at $x\in\{\pi_0,\pi_0\rho,\pi_0(1+\rho)\}$. In particular:
   - **Corner profile (existence proved, $O(\rho)$ rate):** $\Psi_{\mathrm{c}}(\kappa) = 1 - (1+16\kappa^2)e^{-\kappa^2} + 16\sqrt\pi\,\kappa^3\operatorname{erfc}(\kappa) + 9\kappa^2 E_1(\kappa^2)$, with exact maximum $1.24197538997938341$ at $\kappa_* = 0.721098776832493008$ (unique positive zero of $G_3(\kappa)$).
   - **Tip profile (existence proved, super-exponential $O(e^{-\pi_0^2\rho^2})$ rate, eliminating the conditional-convergence issue in (S-i)):** $\Phi_{\mathrm{tip}}(\pi_0) = 1 - (1-2\pi_0^2)e^{-\pi_0^2} + \sqrt\pi\,\pi_0(3-2\pi_0^2)\operatorname{erfc}(\pi_0) - 3\pi_0^2 E_1(\pi_0^2)$.
   - **Exact matched-asymptotic constants:** $A = \int_0^\infty(\Psi_{\mathrm{c}}-1)^2\,\mathrm{d}\kappa = 0.159851820468472603$, $c_{\log} = 6A = 0.959110922810835617$, $B_{\log} = -1.2604040627557$, $c_0 = 24.7331775162$.
2. **Theorem L6 `[Exact Identity]` (Analytic Proofs of SR1, SR2, SR3).** Exact Mellin moments $M_{T_1}(p) = \frac{p(p-1)\Gamma(p/2+1)}{24(p+3)}$ and $M_{T_2}(p) = -\frac{p\,\Gamma((p+3)/2)}{24(p+4)}$ yield: (SR1) by dominated convergence on $\int_0^\Pi(\Phi_{\mathrm{bl}}-1)\,\mathrm{d}\pi_0 = \int_0^\infty y^{-1}(K_\rho(y/\Pi)\mathbf{1}_{y<\Pi(1+\rho)}-72\Pi/y)T_3(y)\,\mathrm{d}y$, $J(\rho) = -24\int_0^\infty y^{-1}T_3(y)\,\mathrm{d}y = 24 M_{T_2}'(0) = -\frac{\sqrt\pi}{8}$ identically for every $\rho>0$; (SR2) $\int_0^\infty(\Psi_{\mathrm{c}}-1)\,\mathrm{d}\kappa = 0$; (SR3) $\int_0^\infty(\Psi_{\mathrm{c}}-1)\ln\kappa\,\mathrm{d}\kappa = \frac{\sqrt\pi}{4}$.
3. **Theorem L7 `[Exact Identity]` + `[Rigorous Inequality]` (Complete Global Resolution of Sub-problem (S-i) on ALL of $(0,\infty)^2$).**
   - *Purely analytic positivity:* $T_2(y)$ has a unique positive zero $y_* = 0.971850282583413413\ldots$ ($T_2 > 0$ on $(0, y_*)$, $T_2 < 0$ on $(y_*, \infty)$), $\int_0^\infty T_2 = 0$, and $K_\rho'(z) < 0$ strictly on $(0, 1+\rho)$, so $\Phi_{\mathrm{bl}}(\pi_0, \rho) = \int_0^\infty (K_\rho(z) - K_\rho(y_*/\pi_0)) T_2(\pi_0 z)\,\mathrm{d}z > 0$ for every $(\pi_0, \rho)\in(0,\infty)^2$.
   - *Purely analytic universal cap (zero computer):* $\Phi_{\mathrm{bl}}(\pi_0, \rho) \le 72\int_0^{y_*} y^{-1}T_2(y)\,\mathrm{d}y = 1 - 72 G_1(y_*) = 1.3457059132956026\ldots < 1.34571\,(2 - e^{-\pi_0^2})$ for all $(\pi_0, \rho)\in(0,\infty)^2$.
   - *Sharp 45-digit `mpmath.iv` global bound:* Since $0 \le K_\rho(z) \le K_\infty(z)$, $\Phi_{\mathrm{bl}}(\pi_0, \rho) \le U_\infty(\pi_0) := \int_0^{y_*/\pi_0} K_\infty(z)T_2(\pi_0 z)\,\mathrm{d}z$, where both $U_\infty$ and $w_{\mathrm{bl}}(\pi_0) = 2 - e^{-\pi_0^2}$ are strictly increasing on $(0,\infty)$. Certifying $(0, 0.05]$, $[1.1, \infty)$, and $2100$ monotone panels on $[0.05, 1.1]$ in 45-digit `mpmath.iv` proves
     $$0 < \Phi_{\mathrm{bl}}(\pi_0, \rho) \le U_\infty(\pi_0) \le 0.813313\,(2 - e^{-\pi_0^2}) < 0.8135\,(2 - e^{-\pi_0^2}) \qquad \forall\,(\pi_0, \rho)\in(0,\infty)^2.$$
   Sub-problem **(S-i)** and the **SR1–SR3** item in §6 are now completely closed.

---

## 9. Round 18 Addendum (`[Exact Identity]` + `[Rigorous Inequality]`, 45-digit `mpmath.iv`)

Round 18 (`scripts/task1_round18_lemma_s_sii_and_l1.py`, summary in `results/task1_round18_lemma_s_sii_summary.json`) resolves Sub-problem **(S-ii)** in explicit closed form and compresses the certified semi-infinite negative tail threshold $L_1$ by $1.520\times 10^6\times$:

1. **Theorem L8a `[Exact Identity]` (Exact 4-Term $T$-Kernel & 1D Chord-Length Decomposition).** Integrating $\beta \in [\beta_{\min}, \beta_{\max}]$ analytically in Prop. L4 yields $\varphi_L(c) - \Phi_{\mathrm{bl}}(\pi_0, \rho) = \mathcal{R}_{00} + \mathcal{R}_{10} - \mathcal{R}_{01} + \mathcal{R}_{11}$ on $\mathcal{T} = \{0 < v \le u \le 1 - v\}$. By 2D disc-disc overlap area geometry and integration by parts, the 4D convolution $I_{00}(\alpha, \beta_1)$ reduces exactly to the 1D chord-length integral $\pi\int_{(r_1-r_2)^2}^{(r_1+r_2)^2} T_1(u)\frac{\sqrt{((r_1+r_2)^2-u)(u-(r_1-r_2)^2)}}{2u}\,\mathrm{d}u$ (verified to $2.13\times 10^{-16}$), eliminating the $\beta_1 \to B$ logarithmic singularity; concavity of $x_{01}$ on $\{|\eta| \le R\}$ gives $\min_{|\eta|\le R} x_{01}(\eta) = (r_1 - \theta r_2)^2$ exactly.
2. **Theorem L8b `[Rigorous Inequality]` (Explicit Closed-Form Sub-Problem (S-ii) Bound).** Certifying all 13 kernel constants via 45-digit `mpmath.iv` monotone Darboux enclosures + analytic Gaussian tails yields an explicit closed-form bound $\big|\varphi_L(c) - \Phi_{\mathrm{bl}}(\pi_0, \rho)\big| \le \mathcal{B}_{\mathrm{Sii}}(v, L; \pi_{+0})$ uniformly on $\mathcal{T}$ (all 9 intermediate inequalities pass 50,000-sample stress tests with $\max\text{ratio} \le 1.000000$), vanishing uniformly as $O(L^{-1/8})$ on $\{v \le \alpha_0 L^{-1/4}\}$ (for $\alpha_0=17$: $\le 11.504$ at $10^{20}$, $\le 1.459$ at $10^{24}$, $\le 0.225$ at $10^{28}$, $\le 0.046$ at $10^{32}$).
3. **Theorem 4.12 `[Rigorous Inequality]` ($L_1 = 7.500 \times 10^{19}$).** Coupling Theorem L7, Theorem L8b ($N_v = 300$ panels on $[L^{-3/8}, 30(1+\ln(L/L_1)/625)^{1/4} L^{-1/4}]$), Prop. 2, and Theorem 4.11 certifies $\kappa_1(L) < 0$ for EVERY $L \ge 7.500 \times 10^{19}$ ($\max L^3\kappa_1 \le -0.07198 < 0$; $1.520\times 10^6\times$ tighter than Round 13's $1.140\times 10^{26}$ and $3.427\times 10^{19}\times$ tighter than Round 12's $2.570\times 10^{39}$). Only sharpening the explicit prefactors of Theorem 4.11 / Theorem L8b to bring $L_1$ into an accessible range and **(S-iii)** compact certification on $[25, L_S]$ remain.
