# 共同随机相位原点下的逐编号分歧

固定原十九站壳、第 35 枚真实零点参考塔、十二份目标塔和原高能闭窗。记 $E_{\mathrm G}$ 为窗内
$-0.45\le w\le-0.40,\ 10^{15}\le\mu/\mathrm{GeV}\le10^{16}$
存在三支逆规范耦合共同交点的相位集。记 $E_{\mathrm{GY}}$ 为同窗内恰有一组交点、且原五链 $13^4$ 模型的最低模零动量单态强度 $J>0.49196$ 的相位集。两种取法以下均记为 $E$。事件内的物质、跑动和阈值沿用原模型。[规范窗和联合条件](ch39-global-gauge-yukawa-natural-density.md) · [规范窗的固定原点比较](ch39-actual-smooth-gauge-disagreement-rate.md)

给两个目标高度的双钟同时加一个 Haar 均匀的相位原点 $U$，参考塔仍取上述固定输入。对每个编号，若真实高度是 $\gamma_n$，预测高度是 $h_n$，则分歧概率精确等于 $d_E(\gamma_n-h_n)$，其中 $d_E(s)=\mu(E\triangle(E+s\omega))$。对小的高度偏移，

$$
d_E(s)=\kappa_E|s|+o(|s|),\qquad 0<\kappa_E<\infty.
$$

在平滑中点选出的块 $I_T=\{n:T\le g_n\le2T\}$ 上，令 $v_T=\sqrt{\log\log T}/\log T$。沿用上升支的原编号 $1+\vartheta(g_n)/\pi=n-\tfrac12$，取全部正零点纵坐标并计重，有

$$
\frac{1}{|I_T|}\sum_{n\in I_T}|\gamma_n-g_n|
=\left(\frac{2}{\sqrt{\pi}}+o(1)\right)v_T,
\qquad
\frac{1}{|I_T|}\sum_{n\in I_T} d_E(\gamma_n-g_n)
=\left(\frac{2\kappa_E}{\sqrt{\pi}}+o(1)\right)v_T .
$$

第二式是对共同原点取期望的块内分歧比例。所有编号可以共用同一个 $U$，因为求期望只用线性性。固定原点的逐编号分歧还取决于该编号的相位位置。块平均的首项也未断言每个原点各自有同一首项或随机比例会围绕首项集中。这里的计数与期望使用无条件的零点计数、Selberg 定理和固定模型的相位几何。[原固定原点的分歧率上界](ch39-actual-smooth-gauge-disagreement-rate.md)

## 坐标、约化边界和一阶平移

原角以弧度计，$\theta_d=\arccos(1-d/1734)$，$\omega=(\theta_{724}-\theta_{244},\,\theta_{804}-\theta_{244})$。弧度环面是 $\mathbb R^2/(2\pi\mathbb Z)^2$，Haar 概率为 $d\theta_1d\theta_2/(2\pi)^2$。若 $\mathcal H^1_{\mathrm{rad}}$ 是弧度坐标的欧氏弧长，则

$$
\kappa_E=\frac{1}{(2\pi)^2}\int_{\partial^* E}
              |\omega\cdot\nu|\,d\mathcal H^1_{\mathrm{rad}}.
$$

也可用单位环面坐标 $x=\theta/(2\pi)$，此时标准面积已为 Haar 概率，速度为 $u=\omega/(2\pi)$。令 $F$ 为 $E$ 在单位环面的像，则 $\kappa_E=\int_{\partial^*F}|u\cdot\nu|\,d\mathcal H^1$。缩放同时改变速度与弧长，给出弧度式中的两个 $2\pi$ 因子。

原公开证明用有限谱、在紧正域上的有限片解析规范流、闭窗参数量化和有限动量谱，把两个事件写成限制解析可定义集。物质模型按原约定排除 Wilson 核奇异处。其拓扑边界在紧环面中只有有限点与有限条可求长弧。对充分小的 $\epsilon$，边界的 $\epsilon$-邻域面积为 $O_E(\epsilon)$，可用 $O_E(1/\epsilon)$ 个边长 $O(\epsilon)$ 的方盒覆盖。以支撑半径为 $\epsilon$ 的光滑核卷积 $f=\mathbf1_F$，记所得为 $f_\epsilon$。梯度在边界邻域外为零，且 $\|\nabla f_\epsilon\|_\infty=O(1/\epsilon)$，故 $\int|\nabla f_\epsilon|$ 一致有界。由 $f_\epsilon\to f$ 于 $L^1$ 及变差的下半连续性，$F$ 有有限周长。拓扑边界控制这个面积估计和固定原点的穿越。平移的 $L^1$ 主项由约化边界 $\partial^*F$ 上的测度论法向 $\nu$ 决定。孤立点、零面积裂线或闭窗端点的零面积分类改动都不改变 $d_E$。[全局可定义性及正流](ch39-global-gauge-yukawa-natural-density.md) · [可求长边界与覆盖](ch39-joint-phase-disagreement-rate.md)

在单位环面记 $D_u f$ 为分布方向导数。有限周长的结构定理给
$D_u f=-(u\cdot\nu)(\mathcal H^1\big|_{\partial^*F})$，所以其总变差为 $\kappa_E$。沿 $u$ 对 $f_\epsilon$ 用微积分基本定理，并用 $\|\partial_u f_\epsilon\|_1\le |D_u f|(\mathbb T^2)$，再令 $\epsilon\downarrow0$，得对所有实数 $s$ 的界

$$
d_E(s)=\|f(\cdot+su)-f\|_1\le |s|\kappa_E.
$$

反向用 $(f(\cdot+su)-f)/s$ 在分布意义下趋于 $D_u f$。对任意绝对值至多为一的光滑测试函数取极限，再对此类函数取上确界，得
$\kappa_E\le\liminf_{s\to0}d_E(s)/|s|$。两边合起来给出所称一阶式。Haar 平移不变性还给 $d_E(-s)=d_E(s)$。因此将两标签同时在 $U+\omega h_n$ 和 $U+\omega h_n+s\omega$ 处读取，分歧概率就是 $d_E(s)$，无须假设高度偏移与原相位独立。[有限周长结构定理，Maggi 第 15 章](https://doi.org/10.1017/CBO9781139108133)

## 无整数共振与可复算的周长下界

设 $\alpha_d=e^{i\theta_d}=(1734-d+i\sqrt{d(3468-d)})/1734$。三个根号的平方自由部分分别是 $2\cdot13\cdot31\cdot61,\ 2\cdot7\cdot181,\ 2\cdot3\cdot37\cdot67$，对应负平方类各有独占奇素因子，因而独立。其复合域有能单独把任一 $\alpha_d$ 送到 $\alpha_d^{-1}$ 的符号自同构。三个 $\alpha_d+\alpha_d^{-1}=2(1734-d)/1734$ 均为非整数有理数。若 $\alpha_d$ 是单位根，该和为有理代数整数，矛盾。若 $e^{ih\cdot\omega}=1$，其中 $h=(h_1,h_2)\in\mathbb Z^2$，应用单独翻转 724 或 804 的自同构并与原式相除，可得 $\alpha_{724}^{2h_1}=\alpha_{804}^{2h_2}=1$，从而 $h=0$。特别地，对非零 $h$ 有 $h\cdot u\ne0$。[公开弧相位的代数论证](ch39-零点与标准模型规范群积分.md)

若 $\kappa_E=0$，则 $D_u f=0$。测试每个 Fourier 字符得 $2\pi i(h\cdot u)\widehat f(h)=0$，故 $f$ 几乎处处常数。公开的第 12207 枚附近整盒满足联合条件，第 10593 枚附近整盒在同一规范窗无根。于是两个事件及其补集都含正面积开集，排除常值。这两个开集已经足以证明周长严格为正。[联合事件的内盒](ch39-joint-gauge-yukawa-rh-density.md) · [两个实际零点附近的根数](相邻两枚实际零点周围的双钟角与全高能窗根数.md)

更直接的有限见证使用旧公开路径的第 8359 枚。程序重新认证 $\gamma_{35}$ 和 $\gamma_{8359}$ 的编号与高度，独立包围平滑方程的上升支根 $g_{8359}$。以实际端和预测端的精确相位为中心，在两角各取半宽 $r=10^{-4}$ 弧度。原两圈区间程序在实际端整盒认证严格落在原窗的唯一根，在平滑端整盒排除所有根。实际端再用原 $14281$ 个动量代表验证基态和费米最低左余域均在零动量，核实 $J>0.49196$ 的整个盒下界。这里允许两角独立扰动。[旧路径及其端点](ch39-smooth-actual-gauge-homotopy.md) · [联合强度的区间方法](ch39-joint-gauge-yukawa-rh-density.py)

| 第 8359 枚的端点 | 两个中心角（弧度，约） | 全盒规范根数 | 联合条件 |
| --- | --- | ---: | --- |
| 实际 | $(0.118787586164,\ 0.019225639124)$ | 1 | $J>0.49271246956$ |
| 平滑 | $(0.197065995410,\ 0.108079616611)$ | 0 | 全盒排除 |

复算使用高度区间给出中心。物质复算先把中心取为区间中点，再把半宽向外增加 $10^{-20}$ 弧度以包含中心的不确定性。

记 $s_*=\gamma_{8359}-g_{8359}\in(-0.189946350656,-0.189946350655)$。以平滑相位为中心的盒 $B$ 与 $B+s_*\omega$ 正好平移对应。对两个事件各有 $B\subseteq E^c$ 与 $B+s_*\omega\subseteq E$，故 $B+s_*\omega\subseteq E\setminus(E+s_*\omega)$。两个单侧差集的 Haar 面积相等，所以

$$
d_E(s_*)\ge2(r/\pi)^2>2.0264\cdot10^{-9},
\qquad
\kappa_E\ge\frac{2(r/\pi)^2}{|s_*|}>1.0668\cdot10^{-8}.
$$

这是一条区间下界。精确的 $\kappa_E$ 依赖全环面的约化边界，两个事件的 $\kappa_E$ 可以不同。

## 从计数 CLT 到同编号绝对高度误差

以下所有对数取自然底。记 $Q=\log T,\ L=\log\log T$。取计重、右连续的计数 $A(t)=\#\{n:\gamma_n\le t\}$、$B(t)=\#\{n:g_n\le t\}$。在充分高处且离开零点纵坐标，Riemann–von Mangoldt 给
$A(t)=M(t)+S(t)$，其中 $M=1+\vartheta/\pi$，$S(t)=\pi^{-1}\arg\zeta(1/2+it)$，辐角沿 $2\to 2+it\to 1/2+it$ 从零延续。又 $B=\lfloor M+\tfrac12\rfloor$。Stirling 公式给 $M'=Q/(2\pi)+O(1)$ 在 $[T-O(1),2T+O(1)]$ 上成立，因而
$|I_T|=TQ/(2\pi)+O(T)$。由 $S(t)=O(\log t)$、$\gamma_n,g_n\sim2\pi n/\log n$ 和均值定理，$|\delta_n|=|\gamma_n-g_n|$ 由一个固定常数 $K$ 界住。若一个实际高度有重数，以该跳跃的计数左右极限夹住其中的每个编号，仍得此界。[原有序计数约定](ch39-actual-smooth-gauge-disagreement-rate.md)

在任意固定高度 $t$，跨过它的配对编号是两计数之间那段连续整数。对 $I_T$ 只数属于该块的配对，并逐编号积分各配对端点之间的指示函数，即得

$$
\sum_{n\in I_T}|\delta_n|
=\int_{\mathbb R}\#\{n\in I_T:\min(\gamma_n,g_n)\le t<\max(\gamma_n,g_n)\}\,dt
=\int_T^{2T}|A(t)-B(t)|\,dt+O(Q).
$$

第二个等号只在距两端至多 $K$ 的带上作校正。涉及的 $g_n$ 在端点的 $2K$ 邻域，每端有 $O(Q)$ 个编号，每个跨越长度至多 $K$。这也处理闭块端点和实际高度落在块外的配对。由 $|M-B|\le1/2$，上式等于 $\int_T^{2T}|S(t)|\,dt+O(T)$。排序配对恒等式可用于同一段编号上的截断计数。直接把两列分别按高度截取会改变端部编号。

Selberg 的 CLT 给出 $S(t)/\sqrt{L/(2\pi^2)}$ 对均匀 $t\in[T,2T]$ 收敛到标准实正态。原定理在 $[0,X]$ 上可用，取 $X=T,2T$ 并相减即得二倍块。两端使用的归一化因子之比趋于一。复归一化的虚部方差是 $1/2$，因此 $S$ 的归一化含 $\pi\sqrt2$。无条件均方 $\int_T^{2T}S(t)^2\,dt=O(TL)$ 保证上述归一变量绝对值的一致可积性。具体地，绝对值超过门槛 $M_0$ 的一阶贡献至多是归一后二阶矩除以 $M_0$。先取固定门槛，再令 $M_0\to\infty$，从标准正态的绝对均值 $\sqrt{2/\pi}$ 得

$$
\frac1T\int_T^{2T}|S(t)|\,dt
=\bigl(1+o(1)\bigr)\frac{\sqrt L}{\pi\sqrt\pi}.
$$

乘以 $T/|I_T|\sim2\pi/Q$ 即得 $2/\sqrt\pi$ 的高度系数。所用二阶矩也可由公开的 $S(t)+P_{T^{3/88}}(t)/\pi$ 均方 $O(T)$ 与短素数和的平方积分 $O(TL)$ 得到。CLT 应用于连续高度的计数余项，未假设它在离散零点列上仍呈正态。[Bourgade 式 (1.1) 与 §1.4 的 Selberg CLT 归一化](https://arxiv.org/pdf/0902.1757) · [无条件二阶矩推导](ch39-gram-scale-height-variance.md)

## 一阶余项和短素数修正

平方高度误差同样由逐配对积分控制，将指示函数换成 $2|t-g_n|$ 即可。若配对跨过 $t$，则
$|M(t)-(n-\tfrac12)|\le 1+|S(t)|$，且每个 $t$ 的跨越编号不超过 $1+|S(t)|$ 个。在块和相邻常宽带内 $M'\gg Q$。所以平方积分内部的合计至多为 $C(1+|S(t)|)^2/Q$，边缘两带另计 $O(Q)$。归一后得到

$$
\frac1{|I_T|}\sum_{n\in I_T}\delta_n^2=O(L/Q^2)=O(v_T^2).
$$

设 $r_E(\eta)=\sup_{0<|s|\le\eta}(\kappa_E-d_E(s)/|s|)$。一阶式和全局平移界给 $r_E(\eta)\ge0$ 且 $r_E(\eta)\to0$。两侧按 $|\delta_n|\le\eta$ 和 $|\delta_n|>\eta$ 求和。前者的误差至多 $r_E(\eta)$ 乘平均绝对高度误差。后者用 $|\delta_n|\mathbf1_{\{|\delta_n|>\eta\}}\le\delta_n^2/\eta$，误差至多 $O(\kappa_E v_T^2/\eta)$。例如取 $\eta=\sqrt{v_T}$，合计为 $o(v_T)$，证得共同原点分歧的块首项。一般预测若绝对误差均值为 $m_T>0$ 且均方为 $o(m_T)$，同样先固定 $\eta$ 再令 $\eta\downarrow0$，得 $(\kappa_E+o(1))m_T$。

任意同编号修正 $H_n$ 都满足普适界

$$
\frac1{|I_T|}\sum_{n\in I_T}d_E(\gamma_n-H_n)
\le\kappa_E\left(\frac1{|I_T|}\sum_{n\in I_T}(\gamma_n-H_n)^2\right)^{1/2}.
$$

对已复核的短素数修正
$H_n=g_n+P_Y(g_n)/(\pi M'(g_n))$，其中 $P_Y(t)=\sum_{p\le Y}\sin(t\log p)/\sqrt p$，旧均方公式可直接代入。取 $Y=T^{1/L^2}$ 给上界 $O_E(\sqrt{\log L}/Q)=o(v_T)$。取 $Y=\exp(Q^a)$ 且固定 $0<a<1$，则上界为 $\kappa_E(\sqrt{2(1-a)}+o(1))v_T$。这些是从均方推出的上界，修正后的精确首项仍需相应的绝对误差首项。对固定素数集，$|H_n-g_n|=O(1/Q)$，而三角不等式与平移不变性给 $|d_E(s)-d_E(t)|\le d_E(s-t)\le\kappa_E|s-t|$，所以固定素数集不改变本渐近首项。[短素数和的同块均方公式](ch39-prime-sum-height-variance.md) · [旧目录三素数的有限比较](ch39-prime-sum-published-height-block.md)

## 查重与复算

固定旧实验版本 `ffc1813e4f03c96334a98af513dce0f9bedb02c9`。该版本的固定原点计数界、RH 下的联合密度、两条规范入窗路径及高度均方分别见上列文件。本记录新增共同 Haar 原点的逐编号公式、约化边界系数、相反标签的配对相位小盒和未修正绝对高度误差首项。纸面论证使用原事件的有限模型和明确的随机原点实验。有限重放只访问旧的第 35、8359 枚及原区间程序。本记录的结论保持原四问的开放状态。

在旧实验仓的本目录运行以下命令。程序需要原区间复算使用的 Python、python-flint 和 NumPy。

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B ch39-phase-origin-averaged-disagreement.py
~~~
