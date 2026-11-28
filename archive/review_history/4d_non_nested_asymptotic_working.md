# 4D 非嵌套渐近分类：工作笔记（首轮核与几何上界）

状态：研究中。本文记录精确核的一阶导数及共享端点几何上界；尚未得到渐近系数、下界或四点项 \(J_c^6\) 的分类。所有 \(\bar N\) 结论均须按对应 MYZ 项的 Mecke 归一化核对。

## 1. 共端点两区间核的一阶重叠导数

`src/analytic_kernels.py` 的 4D 局部系数为
\[
(a_0,a_1,a_2,a_3)=\frac4{\sqrt6}(-1,9,-16,8),
\]
联合核的前因子是 \(\epsilon^{2+4/4}=\epsilon^3\)。记 \(K_{m_1,m_2}(\mu_1,\mu_2,c;\epsilon)\) 为代码中的联合核，\(c=\mu_{\rm cap}\)。对其有限和关于 \(c\) 求导，在 \(c=0\) 得
\[
\left.\partial_c K_{m_1,m_2}\right|_{c=0}
=(-1)^{m_1+m_2}\frac8{27}\epsilon^5 e^{-\epsilon(\mu_1+\mu_2)}
Q_{m_1}(\epsilon\mu_1;\epsilon)Q_{m_2}(\epsilon\mu_2;\epsilon),
\]
其中
\[
\begin{aligned}
Q_0(t;\epsilon)&=4t^3-36t^2+75t-30,\\
Q_1(t;\epsilon)&=Q_0(t;\epsilon)+\epsilon(4t^3-48t^2+147t-105),\\
Q_2(t;\epsilon)&=Q_0(t;\epsilon)
+\epsilon(-8t^3+36t^2-294t+210)
+\epsilon^2(4t^3+243t-252).
\end{aligned}
\]
特别地，非嵌套共享端点的 \(m_1=m_2=0\) 情形在 \(c=0\) 有 \(K_{0,0}=W_1(\mu_1)W_1(\mu_2)\)，所以
\[
K^{\rm conn}_{0,0}=c\left.\partial_cK_{0,0}\right|_{c=0}+O(c^2)
\]
是固定参数下的局部展开。**对一般 \(m_i>0\)，不可直接这样写：**在 \(c=0\) 时固定端点的 Bernoulli/二项贡献仍在，通常 \(K_{m_1,m_2}(0)\ne W_1(\mu_1)W_1(\mu_2)\)；上式只给出导数，connected 核还带非零常数项。

对 \(m_1=m_2=0\)，该一阶导数还可由 Poisson 加点公式独立推出。令 \(N_i\) 为区间内部计数、\(f_\epsilon\) 为 4D 局部权重，则增大 cap 时共享 Poisson 率以 \(\epsilon^2 dc\) 增加、两侧独有率各以同量减少，故
\[
\partial_cK_{0,0}=\epsilon^2\,\mathbb E[\Delta f_\epsilon(N_1)\,\Delta f_\epsilon(N_2)],\qquad \Delta f(n)=f(n+1)-f(n).
\]
在 \(c=0\) 两计数独立；又 \(\mathbb E\Delta f(N)=\epsilon^{-1}\partial_\mu W_1^{(4)}(\mu;\epsilon)\)。写 \(W_1=\epsilon^{3/2}e^{-t}P(t)\)、\(t=\epsilon\mu\)、\(P(t)=(-4+36t-32t^2+16t^3/3)/\sqrt6\)，则 \(P'(t)-P(t)=-4Q_0(t)/ (3\sqrt6)\)，直接得到
\[
\left.\partial_cK_{0,0}\right|_{c=0}=\frac8{27}\epsilon^5e^{-\epsilon(\mu_1+\mu_2)}Q_0(\epsilon\mu_1)Q_0(\epsilon\mu_2),
\]
与有限和化简一致。这一推导同时解释了 \(\epsilon^5\) 的来源。
半阶矩仍可直接算得
\[
\int_0^\infty \mu^{-1/2}e^{-\epsilon\mu}Q_m(\epsilon\mu;\epsilon)\,d\mu
=\epsilon^{-1/2}I_m(\epsilon),
\]
\[
I_0=-12\sqrt\pi,\quad I_1=-12\sqrt\pi(1+5\epsilon),\quad
I_2=-3\sqrt\pi(41\epsilon^2-25\epsilon+4).
\]
它们不为零；不过真正积分里还带几何 cap 权重，不能据此判断整体系数是否抵消。

## 2. Lorentz 不变量给出的共享端点交集上界

令共享端点 \(x=0\)，另两端点为
\[
y_i=(-\tau_i\cosh\chi_i,\;\tau_i\sinh\chi_i\,n_i),\qquad i=1,2,
\]
其中 \(n_i\in S^2\)，两单位时间向量的相对快度为
\[
\cosh\eta=\cosh\chi_1\cosh\chi_2-\sinh\chi_1\sinh\chi_2\cos\theta,
\qquad \theta=\arccos(n_1\cdot n_2).
\]
Lorentz 变换到 \(y_1\) 的静止系后，\(I(y_1,x)\) 的 \(u=-t\) 截面是半径 \(R(u)=\min(u,\tau_1-u)\) 的球。若点 \((-u,X)\) 也在 \(I(y_2,x)\)，投影三角不等式给出
\[
n\cdot X>u-\delta,\qquad \delta=\tau_2e^{-\eta}.
\]
对半径 \(R(u)\le u\) 的球，和该半空间的截面体积至多 \(C\delta^2u\)：当 \(u\ge\delta\) 是高度至多 \(\delta\) 的球冠；当 \(u<\delta\) 用整球体积即可。因此
\[
V_{\cap}(y_1,y_2;x)\le C\tau_1^2\tau_2^2e^{-2\eta},
\qquad V_{\cap}\le C_4\min(\tau_1^4,\tau_2^4).
\]
这里 \(C\) 是绝对常数，不依赖 \(\theta\)；所以包含对跖方向，而非用固定角截断。

再对 \(n_2\) 的方向积分。令 \(H=\max(\chi_1,\chi_2)\)、\(L=\min(\chi_1,\chi_2)\)。当 \(L\le1\)，由 \(\eta\ge H-L\) 立即得 \(\int e^{-2\eta}d\Omega_2\le C e^{-2H}\)。当 \(L\ge1\)，令 \(B=\sinh\chi_1\sinh\chi_2\)，换元 \(z=\cosh\eta\) 得
\[
\int_{S^2}e^{-2\eta}d\Omega_2
=\frac{2\pi}{B}\int_{|\chi_1-\chi_2|}^{\chi_1+\chi_2}e^{-2s}\sinh s\,ds
\le C e^{-2H}.
\]
故全相对角积分满足
\[
\int_{S^2\times S^2}V_{\cap}\,d\Omega_1d\Omega_2
\le C\tau_1^2\tau_2^2 e^{-2\max(\chi_1,\chi_2)}.
\]
这是全角的上界；尚未证明其对每个角度/快度构形都是同阶，也不提供渐近系数。

## 3. 对 \(J^2,J^3\) 非嵌套共享端点项的上界路线

4D 端点测度为
\[
\rho\,d^4y=\frac1{4C_4}\,d\mu\,\sinh^2\chi\,d\chi\,d\Omega_2,
\qquad \mu=\rho C_4\tau^4.
\]
有限因果钻石的快度截止可取 \(\chi_i\le X_i=C+\tfrac14\log(\bar N/\mu_i)\)。由上面的角度界及 \(\sinh^2\chi\le e^{2\chi}/4\)，快度部分至多为
\[
C e^{2\min(X_1,X_2)}(1+|X_1-X_2|).
\]
将 \(\rho\tau_1^2\tau_2^2=C_4^{-1}\sqrt{\mu_1\mu_2}\) 代入，可把含 cap 的两端点几何测度控制为
\[
C\bar N^{1/2}\sqrt{\min(\mu_1,\mu_2)}
\bigl(1+|\log(\mu_1/\mu_2)|\bigr),
\]
其中常数还依赖固定几何的尺度/形状界。

对 \(m_1=m_2=0\)，把代码有限和改写为 \(z_i=\epsilon\mu_i\)、\(w=\epsilon c\)：其指数是 \(e^{-(z_1+z_2-\epsilon w)}\)，多项式变量为 \(z_1-\epsilon w,z_2-\epsilon w,\epsilon w\)。当 \(0\le c\le\min\mu_i\) 时，关于 \(c\) 求导每项均带 \(\epsilon^2\)，故有统一包络
\[
|\partial_cK_{0,0}|\le C\epsilon^5e^{-\max(z_1,z_2)}(1+z_1+z_2)^6,
\quad
|K^{\rm conn}_{0,0}|
\le C\epsilon^5c\,e^{-\max(z_1,z_2)}(1+z_1+z_2)^6.
\]
MYZ 的共享端点项由三点 Mecke 公式给出 \(\rho^3\) 三重积分；锚点积分至多为 \(\int_{\mathcal M}\rho\,dV=\bar N\)，两个相对端点各带 \(\rho dV\)。在非嵌套 spacelike strata，两个区间端点互不落入对方区间，故使用 \(K^{\rm conn}_{0,0}\)；时间反演给出 \(J^2\) 的同一估计。有限的 MYZ 层指标和对称因子只改常数。因此，固定 4D causal diamond（或固定有界形状常数的缩放族）下，
\[
|\widetilde J^{2,3}_{\rm sp}|
\le C\bar N^{3/2}\epsilon^5
\int_0^\infty\!\int_0^\infty
\sqrt{\min(\mu_1,\mu_2)}(1+|\log(\mu_1/\mu_2)|)
 e^{-\epsilon\max(\mu_1,\mu_2)}(1+\epsilon\mu_1+\epsilon\mu_2)^6 d\mu_1d\mu_2
\le C'\epsilon^{5/2}\bar N^{3/2}.
\]
最后一步令 \(z_i=\epsilon\mu_i\)。相应无量纲积分可显式控制：令 \(x=\max(z_1,z_2)\)，则
\[
\int_0^\infty\!\!\int_0^\infty \sqrt{\min(z_1,z_2)}(1+|\log(z_1/z_2)|)e^{-\max(z_1,z_2)}(1+z_1+z_2)^6 dz_1dz_2
\le \frac{20}{9}\int_0^\infty x^{3/2}e^{-x}(1+2x)^6dx=\frac{5023880\sqrt\pi}{3}<\infty.
\]
因此在上述 MYZ 三点表示与固定几何假设下，非嵌套共享端点项确有绝对值上界 \(C_{\mathcal M}\epsilon^{5/2}\bar N^{3/2}\)。这不是 \(\Theta\) 主项，不给出系数或下界；余项及最优性仍待研究。四端点互异的 \(J_c^6\) 仍完全未处理。

## 4. 仍未解决

1. 对 \(J^2,J^3\) 求主项系数、匹配下界与余项；判断是否严格低于该上界。
2. 对不同固定区域及 \(\epsilon\to0\) 给出几何常数的一致性条件。
3. 为 \(J_c^6\) 建立独立四点/八坐标几何估计；共享端点快度界不能直接代用。
4. 汇总所有方差项后，才判断总方差渐近分类。
## 5. 四端点项 \(J_c^6\)：精确分层与 Poisson-chaos 线索

MYZ 的四端点域不能等同于单一的“两个区间仅有内部重叠”核。其 \(\chi-\chi\) 分层含 zero-inside A/B 两类、one-inside A/B/C/D 四类及 two-inside A/B/C/D 四类；具体作用到 \(i,j\) 时只保留允许的层。zero-inside B 的概率因子是三个互不相交子域 \(V_a,V_b,V_c\) 的 Poisson 多项式和，且端点 Mecke 因子为 \(\rho^4\)。因此，共端点节的 \(\rho^3\) 几何界不能挪用于 \(J_c^6\)。

从 MYZ 明写的层计数可读出部分 shift 映射：zero-inside B 满足 \(i=\alpha+\beta,j=\beta+\gamma\)，故 \((m_1,m_2)=(0,0)\)；one-inside D 的约束为 \(i=\alpha+\beta+1,j=\beta+\gamma\)，故 \((1,0)\)；two-inside A 为 \(i=\alpha+\beta+1,j=\beta+\gamma+1\)，故 \((1,1)\)；two-inside C 的显式式子含 \(i-j-2\)，对应较大区间多两个固定端点，即 \((2,0)\)，其时间反演给 \((0,2)\)。其余标签须按原图逐一对照，不能只按名称假定对称。由此，刚才非零的 \(m=1,2\) Mellin 矩确实落在实际 MYZ strata 的核中；但每层的几何域仍不同，尚不能据此判断总和是否抵消。

先隔离“端点没有落入对方区间”的 zero-inside 核。令 \(f_\epsilon(n)\) 为一个端点对的 4D 局部权重，
\[
W_1(t;\epsilon)=\mathbb E f_\epsilon(\mathrm{Pois}(t))
=\epsilon^{3/2}e^{-t}P(t),\qquad
P(t)=\frac{-4+36t-32t^2+16t^3/3}{\sqrt6}.
\]
对两区间的固定边际均值 \(t_i=\epsilon\mu_i\) 及共享均值 \(q=\epsilon^2c\)，Poisson 联合生成函数给出精确级数
\[
K^{\rm conn}_{00}(\mu_1,\mu_2,c;\epsilon)
=\sum_{r=1}^{\infty}\frac{(\epsilon^2c)^r}{r!}
a_r(t_1)a_r(t_2),\qquad a_r(t)=\frac{d^r}{dt^r}W_1(t;\epsilon).
\]
特别地，
\[
a_1(t)=-\frac{4\epsilon^{3/2}}{3\sqrt6}e^{-t}Q_0(t),\qquad
Q_0(t)=4t^3-36t^2+75t-30.
\]
若第 \(i\) 个区间因另一个 pair 的端点而多出 \(m_i\) 个固定元素，则 smeared 计数对每个固定元素作独立 Bernoulli(\(\epsilon\)) 抽样。令
\[
\mathcal W_m(t;\epsilon)=(1+\epsilon\partial_t)^m W_1(t;\epsilon),\qquad a_{r,m}(t)=\partial_t^r\mathcal W_m(t;\epsilon).
\]
在共享 Poisson 率 \(q=\epsilon^2c\) 下，代码中减去无固定端点乘积 \(W_1(t_1;\epsilon)W_1(t_2;\epsilon)\) 的 connected 核因而分解为
\[
K^{\rm conn}_{m_1,m_2}
=\sum_{r=1}^{\infty}\frac{q^r}{r!}a_{r,m_1}(t_1)a_{r,m_2}(t_2)
+\mathcal W_{m_1}(t_1;\epsilon)\mathcal W_{m_2}(t_2;\epsilon)-W_1(t_1;\epsilon)W_1(t_2;\epsilon).
\]
只有 \(m_1=m_2=0\) 时末两项抵消；one-/two-inside strata 不能只用随 cap 消失的 Poisson covariance 项来界。对端点 shift 核，刚才的 Mellin 抵消也一般失效：直接计算得
\[
\int_0^\infty t^{-1/2}\mathcal W_0(t;\epsilon)dt=0,\quad
\int_0^\infty t^{-1/2}\mathcal W_1(t;\epsilon)dt=\frac{8\sqrt{6\pi}}3\epsilon^{5/2},\quad
\int_0^\infty t^{-1/2}\mathcal W_2(t;\epsilon)dt=-\frac{8\sqrt{6\pi}}3\epsilon^{5/2}(5\epsilon-2).
\]
所以若暂时忽略端点相互包含域的几何限制，含固定端点的某些 chaos 层保留 \(\bar N^{3/2-r}\) 型单边奇异候选项；它们是否被拓扑域体积或跨层符号抵消，须在真实 MYZ strata 上检验。

这是固定两区间的核恒等式；它本身不含四端点积分域限制。

对整个 4D 因果菱形，代码中的单区间端点体积分布在 \(u=V_I/V\) 处满足
\[
P_{\diamond,4}(u)=\frac1{2\sqrt u}+14+3\log u+9\sqrt u\log u-14u+3u\log u-\frac12u^{3/2}.
\]
对不施加端点相互包含限制的全端点对积分，先用 Fubini 将 \(r\) 个共享点变量在 \(\mathcal M^r\) 上均匀平均，会给单区间端点测度增加 \(u^r\) 权重。因此，首个 \(u^{-1/2}\) 奇异项在第 \(r\) 阶 chaos 的候选系数正比于
\[
\int_0^\infty t^{r-1/2}a_r(t)\,dt
=(-1)^r\prod_{j=0}^{r-1}\left(r-\frac12-j\right)
\int_0^\infty t^{-1/2}W_1(t;\epsilon)\,dt=0,
\]
其中最后一个等式可由 Gamma 函数逐项验证：
\[
\int_0^\infty t^{-1/2}e^{-t}P(t)\,dt
=\frac{\sqrt\pi}{\sqrt6}(-4+18-24+10)=0.
\]
另有 \(\int_0^\infty W_1(t;\epsilon)dt=0\)，故对 \(r\ge1\)，\(\int_0^\infty t^r a_r(t)dt=0\)。这表明对位置平均后的单区间边际，最粗的 \(\bar N^{3/2-r}\) 奇异密度贡献会消失；小-\(u\) 展开中后续 \(1,\log u\) 项还需逐一处理。

**目前只得到候选消去机制，不是 \(J_c^6\) 定理。**若暂时去掉相互包含端点的限制，零固定端点核的 chaos 展开可经 Fubini 写成 \(\int_{\mathcal M^r}A_r(\boldsymbol z)^2d\boldsymbol z\)；其实际 \(A_r(\boldsymbol z)\) 是位置依赖的条件区间测度，位置平均为零不推出平方积分小。更重要的是，MYZ 的 zero-/one-/two-inside strata 对另一端点位置施加耦合指示函数，且 one-/two-inside 会改变计数核，所以必须先按 strata 重新建立表示，不能直接套用这个因子化。下一步须：(i) 对固定 \(\boldsymbol z\) 推导含因果菱形边界的条件区间体积分布并给一致余项；(ii) 把 10 个 strata 与本项目 \(i,j\in\{0,1,2\}\) 权重逐项对应并合并；(iii) 在 \(\epsilon\in[\epsilon_0,1]\) 与 \(\epsilon\to0\) 分别控制 chaos 级数尾部。故不能据此宣称 \(O(\bar N^{3/2})\)、\(O(\bar N)\) 或任何完整主阶。

### 5.1 Nested two-inside C/D 子项：可约化的一维体积分布

对 MYZ 的 two-inside C，区间 \(I_2\subset I_1\)，小区间两个端点均为大区间计数中的固定点，故 \((m_1,m_2)=(2,0)\) 且交集体积 \(c=\mu_2\)。给定大区间后，内端点对仍位于一个缩放后的 4D causal diamond；因此其相对体积比 \(\xi=\mu_2/\mu_1\) 的端点对密度正是 \(P_{\diamond,4}(\xi)\)。结合大端点对密度，单个连通 stratum 的精确积分可写成
\[
\widetilde J^{6,\mathrm{conn}}_{C}(\bar N,\epsilon)
=\bar N\int_0^{\bar N}P_{\diamond,4}(\mu/\bar N)\,\mu^2
\left[\int_0^1P_{\diamond,4}(\xi)
K^{\rm conn}_{2,0}(\mu,\xi\mu,\xi\mu;\epsilon)\,d\xi\right]d\mu.
\]
这里 \(K^{\rm conn}_{2,0}=K_{2,0}-W_1(\mu)W_1(\xi\mu)\)，正是项目核采用的减法。对任意固定 \(\epsilon>0\)，有限和核具有指数尾，故用 \(P_{\diamond,4}(u)\sim(2\sqrt u)^{-1}\) 可得
\[
\widetilde J^{6,\mathrm{conn}}_{C}(\bar N,\epsilon)
=\bar N^{3/2}C_C(\epsilon)+o(\bar N^{3/2}),\qquad
C_C(\epsilon)=\frac12\int_0^\infty\mu^{3/2}\int_0^1P_{\diamond,4}(\xi)
K^{\rm conn}_{2,0}(\mu,\xi\mu,\xi\mu;\epsilon)\,d\xi\,d\mu.
\]
交换两个 pair 得到的 two-inside D 子项同理，但须在最终 MYZ 求和中保留其标签/系数。

对强非局域极限，令 \(t=\epsilon\mu\)、\(g(t)=e^{-t}P(t)\)。由固定端点 shift 公式与共享 Poisson chaos 展开，
\[
K^{\rm conn}_{2,0}(t/\epsilon,\xi t/\epsilon,\xi t/\epsilon;\epsilon)
=\epsilon^4 g'(t)\bigl[2g(\xi t)+\xi t g'(\xi t)\bigr]+O(\epsilon^5),
\]
从而
\[
C_C(\epsilon)=\frac12\epsilon^{3/2}I_C+O(\epsilon^{5/2}),\quad
I_C=\int_0^\infty t^{3/2}\int_0^1P_{\diamond,4}(\xi)g'(t)
\bigl[2g(\xi t)+\xi t g'(\xi t)\bigr]d\xi\,dt.
\]
把 \(t\) 积分按 Gamma 矩消去后可得精确闭式
\[
T(\xi):=\int_0^\infty t^{3/2}e^{-(1+\xi)t}R(t)
[2P(\xi t)+\xi tR(\xi t)]\,dt
=-\frac{5\sqrt\pi\,\xi Q_6(\xi)}{4(1+\xi)^{19/2}},
\]
其中 \(R=P'-P\)，\(Q_6(x)=32x^6-3896x^5+43712x^4-111955x^3+80140x^2-15040x+480\)，故 \(I_C=\int_0^1P_{\diamond,4}(\xi)T(\xi)d\xi\)。令 \(s=\sqrt\xi\)，被积函数化为 \(q(s)T(s^2)\)，其中 \(q(s)=2sP_{\diamond,4}(s^2)=1+28s+12s\log s+36s^2\log s-28s^3+12s^3\log s-s^4\)。对 \([10^{-5},1]\) 作 100,000 个等长子区间的向外舍入区间 Riemann 求和，并对首区间用 \(|q|<2, |Q_6(s^2)|<481, 5\sqrt\pi/4<2.3\) 给出绝对误差小于 \(5\times10^{-12}\)，得到可复核的包围
\[
-0.091515924586919<I_C<-0.067607586029472<0.
\]
独立高阶数值积分给出 \(I_C\approx-0.07956220048097\)。因此单个 C 子项的小-\(\epsilon\) 首项系数严格为负，且在 \([-0.0457579623,-0.0338037930]\epsilon^{3/2}\bar N^{3/2}\) 内（误差按先固定 \(\epsilon\)、再取 \(\bar N\to\infty\)，随后 \(\epsilon\to0\) 的次序理解）。故预期 \(O(\epsilon^{5/2}\bar N^{3/2})\) 的逐 strata 估计对该 C 项确实不成立。交换 pair 的 D 项与 C 完全等值，因此 C+D 两个嵌套 strata 合并后的 \(\epsilon^{3/2}\bar N^{3/2}\) 系数就是 \(I_C\)，被严格夹在 \((-0.091515924586919,-0.067607586029472)\) 内，仍为负。完整 \(J_c^6\) 是否出现来自其他 strata 的跨层抵消，仍须求其余 eight strata 的同阶系数并合并。

### 5.2 Two-inside A/B：交叉嵌套链与首项系数表示

MYZ 的 two-inside A/B 几何是四个端点严格成链 \(a\prec b\prec c\prec d\)，但配对交叉：可取 \(I_1=(b,d)\)、\(I_2=(a,c)\)。于是 \(m_1=m_2=1\)，交集为 \(I(b,c)\)。令 \(H=I(a,d)\) 并把其体积归一为 1；在 \(H\) 中独立均匀抽取 \(b,c\)，再条件于 \(b\prec c\) 记条件期望为 \(\mathbb E_\diamond\)（有向因果对的概率为 \(1/20\)）。定义
\[
r_1=V(b,d)/V(H),\quad r_2=V(a,c)/V(H),\quad r_c=V(b,c)/V(H),\quad \lambda=r_1+r_2.
\]
则单个 A stratum 的 Mecke 积分可精确改写为
\[
\widetilde J_A^{6,\mathrm{conn}}(\bar N,\epsilon)
=\frac{\bar N}{20}\int_0^{\bar N}P_{\diamond,4}(\mu/\bar N)\,\mu^2\,
\mathbb E_\diamond\!\left[K^{\rm conn}_{1,1}(r_1\mu,r_2\mu,r_c\mu;\epsilon)\right]d\mu.
\]
因此若对 \(\mu\) 尾部作下述控制，固定 \(\epsilon>0\) 的主阶系数为
\[
C_A(\epsilon)=\frac1{40}\int_0^\infty\mu^{3/2}\,
\mathbb E_\diamond[K^{\rm conn}_{1,1}(r_1\mu,r_2\mu,r_c\mu;\epsilon)]d\mu.
\]
令 \(t=\epsilon\mu\)、\(g=e^{-t}P\)。端点移位和共享 Poisson 一阶 chaos 给出
\[
K^{\rm conn}_{1,1}(r_1t/\epsilon,r_2t/\epsilon,r_ct/\epsilon;\epsilon)
=\epsilon^4\{r_ctg'(r_1t)g'(r_2t)+g'(r_1t)g(r_2t)+g(r_1t)g'(r_2t)\}+O(\epsilon^5).
\]
所以候选的小-\(\epsilon\) 系数可写为 \(C_A(\epsilon)=\epsilon^{3/2}I_A/40+O(\epsilon^{5/2})\)，其中
\[
I_A=\mathbb E_\diamond\int_0^\infty t^{3/2}\{r_ctg'(r_1t)g'(r_2t)+g'(r_1t)g(r_2t)+g(r_1t)g'(r_2t)\}dt.
\]
置 \(\alpha=r_1/\lambda\)、\(\eta=r_c/\lambda\)，Gamma 积分化成明确的有限几何期望
\[
I_A=\mathbb E_\diamond[\lambda^{-5/2}\,S(\alpha,\eta)],
\]
\[
S(\alpha,\eta)=-\frac{5\sqrt\pi}{4}\bigl(255255\alpha^6\eta-60060\alpha^6-765765\alpha^5\eta+180180\alpha^5+861861\alpha^4\eta-205128\alpha^4-447447\alpha^3\eta+109956\alpha^3+105336\alpha^2\eta-27748\alpha^2-9240\alpha\eta+2800\alpha+160\eta-64\bigr).
\]

这里的 \(\lambda\downarrow0\) 是 near-null 四链边界，不能直接忽略。可给出可积性控制：取 \(H\) 的端点为 \((-1,0),(1,0)\)，写 \(b=(t_b,\mathbf x_b),c=(t_c,\mathbf x_c)\)，并令 \(U_b=(1-t_b)^2-|\mathbf x_b|^2=4\sqrt{r_1}\)、\(U_c=(1+t_c)^2-|\mathbf x_c|^2=4\sqrt{r_2}\)。由 \(b,c\in H\)、\(b\prec c\) 及 \(\lambda<\delta\)，有 \(|t_b|,|t_c|=O(\sqrt\delta)\)，两径向变量各限制在宽度 \(O(\sqrt\delta)\) 的壳层，且相对方向满足 \(1-\cos\theta=O(\delta)\)。在四维的径向角测度下，这给出
\[
\mathbb P_\diamond(\lambda<\delta)\le C\delta^3\quad(\delta\downarrow0).
\]
因 \(S\) 在 \(0\le\alpha\le1,\ 0\le\eta\le\min(\alpha,1-\alpha)\) 上有界，这证明 \(I_A\) 绝对收敛；同一尾界配合 \(r_c\le\min(r_1,r_2)\)，也控制固定 \(\epsilon\) 的 \(\mu\) 尾，使上述 \(\bar N^{3/2}\) 系数表示成立。B 是交换两对端点，故其加权系数与 A 相同；A+B 对总 two-inside 系数的贡献为 \(I_A/20\)。因此四个 two-inside strata 的首项合并为 \(I_C+I_A/20\)，目前只知 \(I_C<0\)，总符号仍取决于尚未计算的 \(I_A\)。

为消除 \(\lambda\downarrow0\) 的数值尖峰，可作精确壳层变换
\[
U_b=4q\cos\phi,\quad U_c=4q\sin\phi,\quad t_b=qx,\quad
 t_c=q\zeta,\quad \zeta=x+(x_+-x)y,
\]
其中 \(q=\sqrt\lambda\in[0,\sqrt2]\)、\(\phi\in[0,\pi/2]\)、\(x_-=\max(-\cos\phi,-1/q)\le x\le x_+=\min(\sin\phi,1/q)\)、\(0\le y,w\le1\)。令 \(R_b^2=(1-qx)^2-4q\cos\phi\)、\(R_c^2=(1+q\zeta)^2-4q\sin\phi\)；负平方时该处贡献为零。再令
\[
D=(\zeta-x)^2-\left[\frac{-2(x+\zeta)-4(\cos\phi-\sin\phi)+q(x^2-\zeta^2)}{R_b+R_c}\right]^2,
\quad \Delta=q^2D.
\]
若 \(\Delta\le0\)，取 \(L=0\)；若 \(0<\Delta\le4R_bR_c\)，取 \(L=\Delta/(2R_bR_c)\)；若 \(\Delta>4R_bR_c\)，取 \(L=2\)。置 \(z=1-L+Lw\)、\(\sigma_{bc}=\Delta-2R_bR_c(1-z)\)、\(\eta=\sigma_{bc}^2/(16q^2)\)。这给出等价的正则化五维积分
\[
I_A=1440\int_0^{\sqrt2}\!dq\int_0^{\pi/2}\!d\phi\int_{x_-}^{x_+}\!dx\int_0^1\!dy\int_0^1\!dw\;
R_bR_c(x_+-x)\frac{L}{q^2}S(\cos^2\phi,\eta),
\]
其中 \(q=0\) 处按连续极限理解。由于 \(S(\alpha,\eta)=S_0(\alpha)+\eta S_1(\alpha)\) 对 \(\eta\) 仿射，角变量 \(w\) 可精确积分掉。记
\[
\begin{aligned}
S_0(\alpha)&=-\frac{5\sqrt\pi}{4}(-60060\alpha^6+180180\alpha^5-205128\alpha^4+109956\alpha^3-27748\alpha^2+2800\alpha-64),\\
S_1(\alpha)&=-\frac{5\sqrt\pi}{4}(255255\alpha^6-765765\alpha^5+861861\alpha^4-447447\alpha^3+105336\alpha^2-9240\alpha+160).
\end{aligned}
\]
窄角帽 \(\Delta\le4R_bR_c\) 时 \(\bar\eta=q^2D^2/48\)；全角域 \(\Delta>4R_bR_c\) 时令 \(A=\Delta-4R_bR_c\)、\(B=4R_bR_c\)，则 \(\bar\eta=(A^2+AB+B^2/3)/(16q^2)\)。故 4D 正则化积分只需把 \(\int_0^1S(\alpha,\eta(w))dw\) 替换为 \(S_0(\alpha)+\bar\eta S_1(\alpha)\)。六个独立随机化 Sobol、各 \(2^{24}\) 点给出 \(I_A=12.88023,12.79867,12.82351,12.81737,12.73179,12.82230\)，均值约 \(12.81231\)。故 A+B 系数暂估 \(0.64062\)，加上 C+D 后 two-inside 合计暂估 \(0.56105\)。**仍是高分辨率数值迹象，不是区间认证；本轮只把 C/D 的负号作为严格结论。** MYZ 的宏分层及对应链指标已按 \(y_2\prec y_1\prec x_2\prec x_1\)（A）和 \(y_1\prec y_2\prec x_1\prec x_2\)（B）核对；此积分覆盖链内全部允许空间方向。Zero-/One-inside 六层尚未加入，不能由此断言完整 \(J_c^6\) 首项为正。

### 5.3 固定端点的过去锥密度：一个精确的 boost-moment 消去

为判断 one-inside 外端点是否额外产生 \(\sqrt{\bar N}\) 增长，先在全局 4D 菱形中心 \(x=(0,0)\) 精确计算 \(y\in J^-(x)\cap\mathcal M\) 的端点体积密度。设全局菱形端点为 \((-T,0),(T,0)\)，总体积 \(V=2\pi T^4/3\)，间隔体积 \(v=\pi\tau^4/24\)。双曲极坐标 \(y=(-\tau\cosh\chi,\tau\sinh\chi\,n)\) 的范围为 \(0\le\chi\le\log(T/\tau)\)，故
\[
\frac{dV_y}{dv}=\frac34\sqrt{\frac Vv}-12\sqrt{\frac vV}-3\log\frac{V}{16v}.
\]
以 \(\mu=\rho v\)、\(\bar N=\rho V\) 表示，固定端点的 Poisson 端点测度为
\[
\rho\,dV_y=h_{\bar N}(\mu)d\mu,\quad
h_{\bar N}(\mu)=\frac34\sqrt{\frac{\bar N}{\mu}}-12\sqrt{\frac{\mu}{\bar N}}-3\log\frac{\bar N}{16\mu},\quad 0<\mu<\bar N/16.
\]
对项目单区间核 \(W_1(\mu;\epsilon)=\epsilon^{3/2}g(\epsilon\mu)\)，除已知 \(\int g=\int t^{-1/2}g=0\) 外还可直接算得 \(\int_0^\infty t^{1/2}g(t)dt=0\)，而 \(\int_0^\infty g(t)\log t\,dt=-2\sqrt6/9\)。因此对完整过去锥（无额外角度/分层掩码）有
\[
\int_0^{\bar N/16}h_{\bar N}(\mu)W_1(\mu;\epsilon)d\mu
=-\frac{2\sqrt6}{3}\,\epsilon^{1/2}+O(e^{-c\epsilon\bar N})
\]
（固定 \(\epsilon>0\)）。看似 \(\sqrt{\bar N}\) 的端点 boost 主项与 \(\log\bar N\) 项分别被 \(t^{-1/2}\) 和零阶 Mellin 矩精确消去；甚至 \(\bar N^{-1/2}\) 修正也因半阶矩为零而消失。

**适用边界：**这只是固定中心端点、完整过去锥、并且 integrand 仅依赖 \(\mu\) 的精确恒等式。One-inside A 的 spacelike 指示函数及交集体积 \(c\) 会依赖 boost 方向；不能把此消去直接推广为该 stratum 或完整 \(J_c^6\) 的界。它说明朴素“端点 boost 多出 \(\sqrt{\bar N}\)，故整体变成 \(\bar N^2\)”推断不成立；下一步要把方向依赖的 leading density 与 lens overlap 一并展开，再检查 Mellin 消去是否保留。

### 5.4 One-inside A：精确的端点域与 lens 交集

从 MYZ 的 OneInsideA 图及其 \(\zeta-\chi\) 规则可将该域写为
\[
y_2\prec x_1\prec x_2,\qquad y_1\prec x_1,\qquad y_1\parallel y_2,
\]
其中 \(y_1\parallel y_2\) 表示 spacelike。于是只有 \(x_1\) 作为固定端点落入 \(I_2=I(y_2,x_2)\)，计数移位为 \((m_1,m_2)=(0,1)\)；若改为 \(y_1\prec y_2\)，则 \(y_2\) 也落入 \(I_1\)，转入 two-inside；若 \(y_2\prec y_1\)，则 \(y_1\in I_2\)，也不再是 one-inside。该 stratum 的连通积分可直接写成
\[
\widetilde J^{6,\mathrm{conn}}_{1A}
=\rho^4\int_{\substack{y_2\prec x_2\in\mathcal M}}dV_{y_2}dV_{x_2}
\int_{x_1\in I(y_2,x_2)}dV_{x_1}
\int_{\substack{y_1\prec x_1\\y_1\parallel y_2}}dV_{y_1}
K^{\rm conn}_{0,1}\!\left(V(y_1,x_1),V(y_2,x_2),c;\epsilon\right),
\]
\[
c=\operatorname{Vol}\!\left(J^+(y_1)\cap J^+(y_2)\cap J^-(x_1)\right).
\]
因为 \(x_1\prec x_2\)，上式这个 common-future lens 就是两个区间的完整交集；没有把 lens 误当成标准因果菱形。A 的时间反演与 pair 交换给出其余 one-inside 图形的对应域/移位，但合并时需按完整对称 action 权重计数。

这一表示把困难集中到方向依赖的 lens 体积 \(c\)。上一节固定中心的端点密度只控制无角度掩码的 \(\int W_1(\mu)dV_y\)；此处 \(y_1\parallel y_2\) 的指标和 \(c(y_1,y_2,x_1)\) 都随 null boost 方向变化，所以半阶 Mellin 消去是否仍作用于 \(K^{\rm conn}_{0,1}\) 尚未确定。不能仅凭端点密度公式给 OneInsideA 一个 \(\bar N^{3/2}\) 结论；须先推导 lens 在高 boost 极限的方向分布及一致余项。

### 5.5 K_{0,1} 的 Mellin 消去：仅限因子化高 boost 模型

若高 boost 极限中角度掩码趋于与 \(\mu_1\) 无关的系数，且 lens 比例趋于常数 \(c/\mu_1=\theta\in[0,1]\)，则 \(K^{\rm conn}_{0,1}\) 的共享-Poisson 展开含项
\[
\sum_{r\ge1}\frac{(\epsilon\theta t_1)^r}{r!}
W_1^{(r)}(t_1)\,\mathcal W_1^{(r)}(t_2)
+W_1(t_1)[\mathcal W_1(t_2)-W_1(t_2)],\quad t_1=\epsilon\mu_1,\ t_2=\epsilon\mu_2.
\]
对任意 \(r\ge0\)，分部积分给出
\[
\int_0^\infty t^{r-1/2}g^{(r)}(t)dt=0,\quad
\int_0^\infty t^rg^{(r)}(t)dt=0,\quad
\int_0^\infty t^{r+1/2}g^{(r)}(t)dt=0,
\]
分别由 \(\int t^{-1/2}g=\int g=\int t^{1/2}g=0\) 导致。因此，若把 OneInsideA 的端点 boost 密度取为上一节的固定中心密度，\(\sqrt{\bar N}\)、\(\log\bar N\) 和 \(\bar N^{-1/2}\) 三类可分离增强项都在 \(\mu_1\) 积分后消失；\(3\log\mu_1\) 加权项仍可能留下 \(O(1)\) 的端点积分。

**此处是可检验的边界模型，不是 OneInsideA 定理：**实际 spacelike 掩码与 \(c/\mu_1\) 可能随 boost 速率而非仅随方向变化，且固定点未必处于全局菱形中心。只有证明这些量的高 boost 展开具有一致余项，并验证首项确实因子化，才能将上述三个 Mellin 消去推广到完整 stratum。它给出了下一步的精确判据：寻找方向依赖的 \(\sqrt{\bar N}\mu_1^{-1/2}\) 系数及 \(c/\mu_1\) 的首个非恒定修正。

### 5.6 OneInsideA 薄 null-diamond 极限：lens 比例与 leading boost 消去

可把上一节的方向依赖量进一步显式化。固定 \(x_1\)，沿其过去零方向 \(k=(1,\mathbf n)\)、\(|\mathbf n|=1\)，令全局菱形过去边界与 \(H=I(y_2,x_2)\) 的过去边界分别在
\[
y_1^{\rm bdry}=x_1-\frac12L_{\mathcal M}(x_1,\mathbf n)k,
\qquad x_1-\frac12A_H(x_1,\mathbf n)k
\]
处与该生成线相交。对双曲坐标 \(y_1=x_1-\tau(\cosh\chi,\sinh\chi\,\mathbf n)\)，高 boost 极限是 \(L=\tau e^\chi\) 固定、\(\delta=\tau e^{-\chi}\to0\)，且 \(L\delta=\tau^2\)。在 null 坐标中，薄区间于沿线距离 \(s\in[0,L]\) 的体积密度为
\[
\frac{dV_{I(y_1,x_1)}}{ds}=\frac{\pi\delta^2}{4L}s(L-s),\qquad
\frac1{V_{I(y_1,x_1)}}\frac{dV}{ds}=\frac{6s(L-s)}{L^3}.
\]
对高 boost 端点不能只取最大长度 \(L_{\mathcal M}\)：固定 \(\mu_1\) 后，纵向变量遍历 \(L\in(0,L_{\mathcal M})\)，而端点在薄极限趋于 \(x_1-\frac12Lk\)。记 \(A_H=L_{y_2}\) 为同一射线与 \(y_2\) 未来锥的交点长度。OneInsideA 的条件 \(y_1\parallel y_2\) 在极限中恰为 \(L>A_H\)；在此允许域内
\[
r(L,\mathbf n)=\frac{A_H(\mathbf n)}L\in(0,1),\qquad
\theta(L,\mathbf n):=\lim\frac c{\mu_1}=3r(L,\mathbf n)^2-2r(L,\mathbf n)^3.
\]
由 \(dV=(L-\delta)^2dL d\delta d\Omega/8\)、\(\delta=\tau^2/L\) 及 \(v=\pi\tau^4/24\)，端点测度的纵向微分密度为
\[
\rho\frac{dV_{y_1}}{d\mu_1dL d\Omega}
=\frac{3L}{2\pi\tau^2}\left(1-\frac{\tau^2}{L^2}\right)^2
\sim\frac{3L}{2\pi}\sqrt{\frac{\pi\rho}{24\mu_1}}.
\]
所以在固定严格内部构形下，满足 spacelike 条件的 leading endpoint 密度对 \(L\) 积分后正比于 \(L_{\mathcal M}^2-A_H^2\)，而不是单独的 \(L_{\mathcal M}^2\)；关键是每个 \(L\in(A_H,L_{\mathcal M})\) 的系数与 \(\mu_1\) 无关。

代入 \(K_{0,1}^{\rm conn}(\mu_1,\mu_2,c=\theta(L,\mathbf n)\mu_1)\)：对每个固定 \(L,\mathbf n\)，第 \(r\) 个共享-Poisson 项的 \(\mu_1\) 积分正比于
\[
\int_0^\infty t^{r-1/2}g^{(r)}(t)dt=0,
\]
而基线差项在将 $t_1$ 积分形式延拓到 $(0,\infty)$ 时对应 $\int_0^\infty t^{-1/2}g(t)dt=0$。但这只是全 Mellin 模型的消去：物理核必须满足 $c\le\mu_2$，而薄极限 $c=\theta\mu_1$ 对固定 $t_2$ 将合法域限制为 $t_1\le t_2/\theta$，实际出现的是截断矩，通常不为零。故须先控制耦合尾部；目前不能断言 OneInsideA 的真实 $\sqrt{\bar N}$ boost 项消失。

**尚未闭合：**需控制 lens 比例的次阶修正，并统一处理 $x_1,y_2$ 逼近全局因果边界时的非一致参数层；这些区域可能带来非整数次幂或对数修正。本节只建立薄几何极限及形式 Mellin 消去的候选机制，不证明 OneInsideA 的完整主阶，也未确定其 $\epsilon$ 首项及与其他 strata 的抵消。固定内部构形的方向几何见 §5.7。

### 5.7 固定内部构形的精确零射线公式：角向 grazing 并非独立奇层

可把上一段的方向几何写成精确公式，从而澄清 grazing 的来源。设全局菱形过去顶点为 \(p\)，并固定严格内部的 \(y_2\prec x_1\)；记 \(v\) 为 \(p\) 或 \(y_2\)，
\[
\Delta_v=x_1-v=(T_v,\mathbf X_v),\quad S_v=-\Delta_v^2>0,\quad D_v(\mathbf n)=T_v-\mathbf X_v\cdot\mathbf n>0,\quad E_v(\mathbf n)=T_v+\mathbf X_v\cdot\mathbf n.
\]
沿过去零射线取坐标 \(x_1-\frac L2(1,\mathbf n)\)。其与以 \(v\) 为顶点的过去边界相交于
\[
L_v(\mathbf n)=\frac{S_v}{D_v(\mathbf n)}.
\]
于是全局截断为 \(L_{\mathcal M}=L_p\)，host \(H=I(y_2,x_2)\) 的过去截断为 \(A_H=L_{y_2}\)；沿该射线 \(J^-(x_2)\) 条件自动满足，故此处确实只有 \(y_2\) 的未来锥截断。薄管中的比例为
\[
r(\mathbf n)=\frac{S_{y_2}D_p(\mathbf n)}{S_pD_{y_2}(\mathbf n)},\qquad 0<r(\mathbf n)<1.
\]
球面对任意未来 timelike \(\Delta=(T,\mathbf X)\)、\(S=T^2-|\mathbf X|^2\) 有精确恒等式
\[
\int_{S^2}\left(\frac{S}{T-\mathbf X\cdot\mathbf n}\right)^2d\Omega=4\pi S.
\]
因而不带 kernel 权重的 spacelike leading endpoint measure 满足
\[
\int_{S^2}(L_{\mathcal M}^2-A_H^2)d\Omega=4\pi(S_p-S_{y_2}),
\]
这对固定构形有限，并在 \(x_1\) 逼近全局过去边界时衰减；它给出了边界层估计可利用的精确角向归一化，但由于真实核依赖 \(\theta(L,\mathbf n)\)，不能单独替代带 kernel 的积分。
这里 \(r(\mathbf n)=A_H/L_{\mathcal M}\) 是在最大长度端点处的比值；对完整端点积分，长度变量实际满足 \(A_H<L<L_{\mathcal M}\)，并使用 \(r=A_H/L\)。固定严格内部的 \(x_1,y_2\) 下，\(A_H/L_{\mathcal M}\) 在球面上连续并与 0、1 均有正距离，因而没有单独的角向 lens-grazing 奇层。未解决的是再对 \(x_1,y_2\) 全域积分、逼近因果边界时的一致性。

端点密度也可在零坐标中直接核验。令 \(L=\tau e^\chi,\delta=\tau e^{-\chi}\)，则 \(L\delta=\tau^2\)、\(v=\pi(L\delta)^2/24\)，且
\[
dV=\frac{(L-\delta)^2}{8}dL\,d\delta\,d\Omega.
\]
对 \(\tau\to0\)，菱形边界 \(p\prec y_1\) 的大根截断满足
\[
L_+(\tau,\mathbf n)=
\frac{S_p+\tau^2+\sqrt{(S_p+\tau^2)^2-4D_pE_p\tau^2}}{2D_p}
=L_p(\mathbf n)+O(\tau^2),
\]
其中误差对 \(\mathbf n\) 一致（固定 \(x_1\) 严格内部）。由此
\[
\frac{dV_{y_1}}{dv\,d\Omega}
=\frac{3L_p(\mathbf n)^2}{4\pi\tau^2}
-\frac3\pi\log\frac{L_p(\mathbf n)}{\tau}+O(1),
\qquad \tau^2=\sqrt{24v/\pi}.
\]
对 OneInsideA，必须再施加 spacelike 条件。固定 \(x_1,y_2,\mathbf n\) 时其薄极限恰是长度截断 \(L>A_H(\mathbf n)\)，故 leading endpoint 测度为
\[
\int_{A_H}^{L_{\mathcal M}}\frac{3L}{2\pi\tau^2}dL
=\frac{3(L_{\mathcal M}^2-A_H^2)}{4\pi\tau^2}.
\]
有限 \(\tau\) 下，spacelike 阈值与全局上限分别是二次方程
\[
D_yL^2-(S_y+\tau^2)L+E_y\tau^2=0,\qquad
D_pL^2-(S_p+\tau^2)L+E_p\tau^2=0
\]
的大根，故在固定内部构形上为 \(A_H+O(\tau^2)\) 与 \(L_{\mathcal M}+O(\tau^2)\)。把完整纵向密度积分后，
\[
\rho\frac{dV_{y_1,\,y_1\parallel y_2}}{d\mu_1d\Omega}
=\frac{3(L_{\mathcal M}^2-A_H^2)}{4\pi\tau^2}+O(1),
\]
其中 \(O(1)\) 在固定内部构形的紧子集上一致；与无掩码过去锥不同，因下限 \(A_H>0\)，这里没有 \(\log\tau\) 项。该估计尚非全域一致界。
对每个保留下来的 $L,\mathbf n$，lens 比例 $3(A_H/L)^2-2(A_H/L)^3$ 在薄模型中不依赖 $\mu_1$。但 $c\le\mu_2$ 使固定 $t_2$ 下的 $t_1$ 域受限，不能无条件套用全 Mellin 矩；实际须估计几何耦合所给的截断矩。spacelike 掩码边界 $L=A_H(\mathbf n)$ 是 $dL\,d\Omega$ 测度零的图像，却不消除 $c\le\mu_2$ 的截断。

**仍需做的全域工作：**上面的渐近误差常数依赖 $S_p,D_p,S_{y_2},D_{y_2}$ 的正下界；这些下界在 $x_1$ 或 $y_2$ 逼近边界时消失。必须把这些边界层与 $K_{0,1}$ 的次阶展开和 $c\le\mu_2$ 的截断矩一起积分，才能断定其贡献是否为 $\bar N^{3/2}$、非整数幂或对数项。目前没有证明 $\bar N^2$ boost 首项在真实 OneInsideA 积分中消失。

### 5.8 实际 Mecke 尺度落在非一致边界层

固定内部构形的 \(O(1)\) 余项还不能直接用于四端点 Mecke 积分。若 \(t_2=\epsilon\mu_2\) 保持有界，则 \(v_2=\mu_2/\rho\)，而 host interval 的 proper-time 直径满足
\[
\tau_{y_2x_2}=\left(\frac{24\mu_2}{\pi\rho}\right)^{1/4}=O(\rho^{-1/4}).
\]
因为 \(x_1\in I(y_2,x_2)\)，有 \(0<S_{y_2}=-(x_1-y_2)^2\le\tau_{y_2x_2}^2=O(\rho^{-1/2})\)。故在常见的 bounded-\(t_2\) 核支撑上，固定内部证明所需的 \(S_{y_2}>0\) 下界会随密度消失；对应 \(A_H=S_{y_2}/D_{y_2}\) 的小阈值层必须与 \(\tau_1\sim\rho^{-1/4}\) 一起解析缩放。特别是不能把 §5.7 的固定 \(A_H>0\) 展开误当作对全域一致的 \(O(1)\) remainder。

目前严格成立的是：若形式上把固定 $L,\mathbf n,t_2$ 的合法 $t_1$ 域延拓为 $(0,\infty)$，$\mu_1^{-1/2}$ 首项由 Mellin 矩消去；未加核权重的纵向—角向几何质量另有精确有限值 $4\pi(S_p-S_{y_2})$。但真实积分还受 $c\le\mu_2$ 限制，尚未证明 $\bar N^2$ boost 首项消失。下一步需按 $\tau_1/\tau_{y_2x_2}$ 和 null-direction 角重标度估计 $A_H=O(\tau_1)$ 过渡层及截断矩，再对 $t_1,t_2$ 求积；只有取得可积统一界，才能确定 OneInsideA 的真实主阶及对数或非整数幂修正。

截断矩的非零性可直接核验。对本项目的 $g(t)=e^{-t}P(t)$，Gamma 递推给出
\[
M_0(B):=\int_0^B t^{-1/2}g(t)dt=\frac{8e^{-B}\sqrt B}{3\sqrt6}(-3+7B-2B^2).
\]
例如 $B=t_2/\theta=2$ 时，$M_0(2)=8e^{-2}/\sqrt3>0$，尽管 $M_0(\infty)=0$。这只证明“截断后不能套用全 Mellin 零矩”，不等于已经求出 OneInsideA 总系数；完整核中其他 chaos 阶和耦合变量仍须合并。
