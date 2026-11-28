# 有限参数严格正性：Poisson 撒点下的两事件下界

## 定理（正性与显式但非一致的下界）

令 \(\mathcal M\) 为有限正体积 \(V\) 的可测因果区域，\(\prec\) 为其时间定向严格因果序。设对独立均匀点 \(X,Y\in\mathcal M\)，
\[
\eta_{\mathcal M}=\mathbb P(X\prec Y\ \text{或}\ Y\prec X)>0.
\]
在 \(\mathcal M\) 上作强度 \(\rho>0\) 的 Poisson 撒点，记 \(\lambda=\rho V\in(0,\infty)\)。对 \(d\in\{2,4\}\)、\(\epsilon\in(0,1]\)，定义
\[
F_\epsilon=\sum_{\{x,y\}\subset\mathcal C:\,x,y\text{ comparable}} f_\epsilon(n(x,y)),\qquad
J^1_\epsilon=\mathbb E\!\sum_{\{x,y\}\subset\mathcal C:\,x,y\text{ comparable}}f_\epsilon(n(x,y))^2,
\]
其中 \(n(x,y)\) 是开因果区间内撒点数，且使用项目中的标准 smeared-BDG pair weight
\[
f_\epsilon^{(d)}(n)=\epsilon^{1+2/d}\sum_{k=0}^{m_d}a_k^{(1)}\binom nk\epsilon^k(1-\epsilon)^{n-k}.
\]
这里 \(m_2=2,m_4=3\)，并采用源码中的系数 \(a_0^{(2)}=-2\)、\(a_0^{(4)}=-4/\sqrt6\)。令
\[
M_{d,\epsilon}=\sup_{n\ge0}|f_\epsilon^{(d)}(n)|.
\]
其有限性不依赖数值实验：对 \(0<\epsilon<1\)，令 \(q=1-\epsilon\)、\(L=-\log q\)，并定义显式上界
\[
M^*_{d,\epsilon}=\epsilon^{1+2/d}\left(|a_0^{(1)}|+
\sum_{k=1}^{m_d}|a_k^{(1)}|\frac{\epsilon^kq^{-k}}{k!}
\left(\frac{k}{eL}\right)^k\right).
\]
由 \(\binom nk\le n^k/k!\) 及 \(\sup_{x\ge0}x^ke^{-Lx}=(k/(eL))^k\)，有 \(M_{d,\epsilon}\le M^*_{d,\epsilon}<\infty\)。在 \(\epsilon=1\) 时取 \(M^*_{d,1}=\max_{0\le k\le m_d}|a_k^{(1)}|\)。因此下界中的 \(M_{d,\epsilon}\) 可进一步以完全显式的 \(M^*_{d,\epsilon}\) 替代；该解析包络由 `src/analytic_kernels.py::f_smeared_uniform_abs_bound` 实现，并由有限范围回归扫描作软件检查。则 \(0<M_{d,\epsilon}<\infty\)，且
\[
J^1_\epsilon>0,\qquad \operatorname{Var}(F_\epsilon)>0,
\]
以及
\[
\boxed{\quad
\frac{\operatorname{Var}(F_\epsilon)}{J^1_\epsilon}
\ \ge\ \eta_{\mathcal M}e^{-2\lambda}
\left(\frac{|f_\epsilon^{(d)}(0)|}{M^*_{d,\epsilon}}\right)^2>0,
\quad}
\]
其中
\[
f_\epsilon^{(2)}(0)=-2\epsilon^2,\qquad
f_\epsilon^{(4)}(0)=-\frac4{\sqrt6}\epsilon^{3/2}.
\]
因此，对该 Poisson 模型及所有有限 \(\lambda>0\)、\(\epsilon\in(0,1]\)，\(1+r=\operatorname{Var}(F)/J^1\) 严格为正。此结论适用于具有正因果可比概率 \(\eta_{\mathcal M}>0\) 的几何区域；本项目 2D/4D 因果菱形、截断 Minkowski 光锥及所研究 FLRW 过去光锥均满足该几何条件。

## 证明

对零点过程事件 \(A=\{N=0\}\)，有 \(F_\epsilon=0\)，且 \(\mathbb P(A)=e^{-\lambda}\)。令 \(B\) 为“总点数恰为2且这两点因果可比”的事件。条件于 \(N=2\)，两个点独立均匀分布，所以
\[
\mathbb P(B)=e^{-\lambda}\frac{\lambda^2}{2}\eta_{\mathcal M}>0.
\]
在 \(B\) 上恰有一个因果对，区间内部无点，故 \(F_\epsilon=f_\epsilon^{(d)}(0)\ne0\)，且该 realization 对 \(J^1\) 的随机被积量贡献 \(f_\epsilon^{(d)}(0)^2\)。因此
\[
J^1_\epsilon\ge e^{-\lambda}\frac{\lambda^2}{2}\eta_{\mathcal M}f_\epsilon^{(d)}(0)^2>0.
\]
取 \(F'\) 为独立副本。由 \(\operatorname{Var}(F)=\tfrac12\mathbb E[(F-F')^2]\)，事件 \((F,F')=(0,f_0)\) 与其反向给出
\[
\operatorname{Var}(F_\epsilon)\ge \mathbb P(A)\mathbb P(B)f_0^2
=e^{-2\lambda}\frac{\lambda^2}{2}\eta_{\mathcal M}f_0^2>0.
\]
最后，每个有限 \(\epsilon>0\) 下，\(f_\epsilon(n)\) 是有限次多项式乘以几何衰减因子 \((1-\epsilon)^n\)（\(\epsilon=1\) 时为有限支撑序列），故 \(M_{d,\epsilon}<\infty\)。逐 realization 有
\[
\sum_{\{x,y\}\,\mathrm{causal}}f_\epsilon(n(x,y))^2
\le M_{d,\epsilon}^2\binom N2,
\]
从而 \(J^1_\epsilon\le M_{d,\epsilon}^2\lambda^2/2\)。将方差下界除以此上界即得盒中不等式。又 \(|F|\le M_{d,\epsilon}\binom N2\)，而 Poisson 变量有有限四阶矩，故 \(F\) 的方差确实有限。证毕。

## 适用范围与不能推出的结论

- 这是**有限参数严格正性定理**，不是只靠样本点估计得出的经验判断。
- 下界含 \(e^{-2\lambda}\) 及几何/\(\epsilon\) 依赖；它在 \(\lambda\to\infty\) 或 \(\epsilon\to0\) 时可能退化。因此它**不**证明审稿建议要求的 \(\liminf_{\lambda\to\infty}\inf_{\epsilon\in E}(1+r)\ge c_E>0\)，也不提供渐近分类或平台。
- 证明使用 Poisson 总点数。如果改成固定基数 ensemble，需另行证明；尤其固定 \(N=0,1\) 时 \(F\equiv0\)，上述正性命题不成立。
- 该命题不处理 4D 非嵌套 MYZ 交叉项，也不升级其候选 \(O(\epsilon^{5/2}\lambda^{3/2})\) 阶为定理。
