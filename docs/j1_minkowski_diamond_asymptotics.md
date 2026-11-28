# Minkowski 因果菱形中 `J1` 的定量渐近展开

**范围：** Poisson Mecke `J1`，2D 与 4D Minkowski 因果菱形，固定 \(\epsilon\in(0,1]\)。这里不声称 4D 截断光锥或 FLRW 已得到同样展开，也不声称余项常数对 \(\epsilon\to0\) 一致。

## 有限和表示

记 \(\lambda=\bar N\)、\(\alpha=\epsilon(2-\epsilon)>0\)，局部 BDG 系数为 \(a_k\)，\(m_2=2,m_4=3\)。把已知的二阶 Poisson 核写为
\[
W_2^{(d)}(\mu;\epsilon)=e^{-\alpha\mu}\sum_{m=0}^{2m_d}c_m^{(d)}(\epsilon)\mu^m,
\]
其中完全显式系数是
\[
c_m^{(d)}=\epsilon^{2+4/d}\sum_{k,j=0}^{m_d}\sum_{r=0}^{\min(k,j)}
\mathbf1_{m=k+j-r}\,a_ka_j
\frac{\epsilon^{k+j}(1-\epsilon)^{k+j-2r}}
{r!(k-r)!(j-r)!}.
\]
这里 \(\epsilon^{k+j}\) 来自 `A=B=epsilon(1-epsilon) mu`、`C=epsilon^2 mu`；这是实现中易漏掉的幂次。

对任意 \(s>-1\)，令
\[
I_s(z)=\int_0^1u^se^{-zu}du=z^{-s-1}\gamma(s+1,z),\qquad
I_s^{\log}(z)=\partial_s I_s(z).
\]
两个精确区间体积分布可写成有限幂/对数和：
\[
P_2(u)=-2-\log u+2u-u\log u,
\]
\[
P_4(u)=\tfrac12u^{-1/2}+14+3\log u+9u^{1/2}\log u-14u+3u\log u-\tfrac12u^{3/2}.
\]
若以 \(P_d(u)=\sum_q(A_q^{(d)}+B_q^{(d)}\log u)u^q\) 表示，则
\[
J^1_d(\lambda,\epsilon)=\lambda^2\sum_m c_m^{(d)}\lambda^m
\sum_q\left[A_q^{(d)}I_{m+q}(\alpha\lambda)+B_q^{(d)}I_{m+q}^{\log}(\alpha\lambda)\right].
\]
这给出所有有限 \(\lambda>0\) 的精确有限和表达式，而非数值拟合。

## 渐近式、首修正与余项

定义
\[
S_d(\epsilon)=\sum_m c_m^{(d)}\frac{\Gamma(m+1)}{\alpha^{m+1}},\qquad
H_d(\epsilon)=\sum_m c_m^{(d)}\frac{\Gamma(m+1)\psi(m+1)}{\alpha^{m+1}}.
\]
则 2D：
\[
J^1_{2D}=A_2(\epsilon)\lambda\log\lambda+B_2(\epsilon)\lambda
+O_\epsilon(\log\lambda),
\]
\[
A_2=S_2=\frac{24\epsilon^3}{(2-\epsilon)^5},\qquad
B_2=S_2(\log\alpha-2)-H_2
=S_2\left[\log\alpha+\gamma-\frac{17+20\epsilon-2\epsilon^2}{12}\right].
\]
余项中的 \(O_\epsilon(\log\lambda)\) 是由 \(P_2\) 的 \(u\log u\) 与 \(u\) 项给出；完整余项可由下面的不完全 Gamma 有限和精确表示。

4D：
\[
J^1_{4D}=A_4(\epsilon)\lambda^{3/2}
-3S_4(\epsilon)\lambda\log\lambda
+C_4(\epsilon)\lambda+O_\epsilon(\lambda^{1/2}\log\lambda),
\]
\[
A_4=\frac12\sum_m c_m^{(4)}\frac{\Gamma(m+1/2)}{\alpha^{m+1/2}},\qquad
C_4=14S_4+3H_4-3S_4\log\alpha.
\]
因此首个次主阶不是一般的纯 \(O(\lambda)\)，而包含由 \(3\log u\) 项产生的 \(-3S_4\lambda\log\lambda\)。源码 `j1_diamond_asymptotic_coefficients` 计算这些有限和；回归测试验证 \(A_2=b_2\)、\(B_2\) 与既有闭式一致，并验证 \(A_4\) 与独立 boost-prefactor 闭式一致。

**精确余项：** 对 \(z=\alpha\lambda\)，有
\[
I_s(z)=\Gamma(s+1)z^{-s-1}+R_s^{(0)}(z),\quad
I_s^{\log}(z)=\Gamma(s+1)z^{-s-1}[\psi(s+1)-\log z]+R_s^{(1)}(z),
\]
\[
R_s^{(0)}(z)=-z^{-s-1}\Gamma(s+1,z),\qquad
R_s^{(1)}(z)=-\partial_s\left[z^{-s-1}\Gamma(s+1,z)\right].
\]
把这两项代入上一节有限和，便是 \(J^1\) 与所列全部代数项之差的精确表达式。固定 \(\epsilon>0\) 时，\(R_s^{(0)}=O(e^{-z}/z)\)、\(R_s^{(1)}=O(e^{-z}\log z/z)\)；有限个 \(m,q\) 项相加仍为指数小项。代数余项阶分别为 2D 的 \(O_\epsilon(\log\lambda)\) 与 4D 的 \(O_\epsilon(\sqrt\lambda\log\lambda)\)。这是对 Minkowski 因果菱形的渐近定量分类；不自动推广到其他几何。

## 软件与证明边界

有限系数公式在 `src/analytic_kernels.py::j1_diamond_asymptotic_coefficients` 实现。测试只核验闭式系数的一致性；数学余项来自上面的有限和与不完全 Gamma 分解，不来自测试。该结果并不认证 `src/mecke_integrator.py` 的 Gauss–Legendre 离散误差；也未解决 4D cone/FLRW 或 MYZ 非嵌套交叉项的完整渐近分类。
