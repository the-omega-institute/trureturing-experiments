# 类空 Dirac 真空极化下的短线和乐全环面排除

在 \(Q_0=10^3\,\mathrm{GeV}\) 固定同一组归一化逆耦合，用在 \(Q_0\) 减去的零温一圈类空真空极化计算单份原生七权 Dirac 塔，标准模型基线取无质量一圈跑动。对整张标记双钟相位环面、\(10^{13}\le M_{\rm KK}/\mathrm{GeV}\le10^{17}\) 及 \(10^3\le Q/\mathrm{GeV}\le10^{17}\)，消去标准模型尺度方向的修正满足
\[
\Delta J <37.392425,\qquad J(Q)<-2.667583.
\]
三支逆耦合的极差大于 \(0.2403228\)。相位取到额外无质量 Dirac 态时同样成立。推导实际上覆盖所有有限 \(Q\ge Q_0\)。这是给定谱和边界下的一圈相对耦合结论，原章四问仍开放。本文接续提交 7c0fa61ec15298be190188b96c382aaa67b0dceb 的共同固有时窗证书。[固有时窗证书](ch39-global-finite-energy-dirac-threshold-window.md) · [独立区间复算](ch39-spacelike-vacuum-polarization-dirac-thresholds.py)

## 单层的号、归一化与共同窗口

令 \(Q^2>0\) 为欧氏外动量平方，\(A_i=4\pi/g_i^2\)，\(g_1=\sqrt{5/3}\,g_Y\)。把规范场的耦合常数放在 \(F_i^2/(4g_i^2)\) 的前面。一个四维矢量型 Dirac 场有 \(\operatorname{tr}_R(T^aT^b)=T_i\delta^{ab}\)，其中 \(T_i\) 含旁观群维数。横向张量取 \(Q^2\delta_{\mu\nu}-Q_\mu Q_\nu\)。在费米子有效作用 \(-\operatorname{Tr}\log(\gamma\cdot(\partial+iA)+m)\) 的二次项中合并两个传播子，令 \(x\) 为 Feynman 参数、\(u=x(1-x)\)，平移动量为 \(\ell=k+xQ\)。带费米子圈符号的 Dirac 迹中，\(Q_\mu Q_\nu\) 项为 \(-8uQ_\mu Q_\nu\)。用保横向的维数正规化，故对 \(1/g_i^2\) 的横向修正为 \(8T_i\int_0^1u\,I_d(m^2+uQ^2)\,dx\)，其中
\[
I_d(D)=\mu_{\rm R}^{2\epsilon}\int\frac{d^{4-2\epsilon}\ell}{(2\pi)^{4-2\epsilon}}
 \frac1{(\ell^2+D)^2}
=\frac1{16\pi^2}\left(\frac1{\bar\epsilon}-\log\frac{D}{\mu_{\rm R}^2}\right)+O(\epsilon).
\]
在 \(Q_0\) 相减并乘 \(4\pi\)，令 \(X\) 在 \((0,1)\) 上的概率密度为 \(6x(1-x)\)。得到
\[
S_m(Q)=\mathbb E_X\log\frac{m^2+uQ^2}{m^2+uQ_0^2},
\qquad \delta A_i(m;Q)=-\frac{T_i}{3\pi}S_m(Q),\qquad u=X(1-X).
\]
例如 \(S_0(Q)=2\log(Q/Q_0)\)，恰给 \(b_i^{\rm D}=4T_i/3\) 对逆耦合的负斜率。对 \(Q\ge Q_0\)，有 \(0\le S_m\le S_0\)，而且
\[
0\le S_0-S_m\le m^2\,\mathbb E(1/u)(Q_0^{-2}-Q^{-2})
=6m^2(Q_0^{-2}-Q^{-2}).
\]
这是把对数差写成 \(\log(1+m^2/(uQ_0^2))-\log(1+m^2/(uQ^2))\) 后用 \(\log(1+v)\) 的斜率上界所得。无质量核在 \(0<x<1\) 上是常数，端点值可取其连续延伸。

对固定 \(0<x<1\)，Frullani 恒等式及一个独立于 \(X\) 的单位指数变量 \(U\) 给出
\[
\begin{aligned}
\log\frac{m^2+uQ^2}{m^2+uQ_0^2}
&=\int_0^\infty e^{-sm^2}(e^{-suQ_0^2}-e^{-suQ^2})\,\frac{ds}{s},\\
e^{-suQ_0^2}-e^{-suQ^2}
&=\mathbb P\{suQ_0^2\le U\le suQ^2\mid X=x\}.
\end{aligned}
\]
两个端点用同一个 \(U\)。按 \(t=M_{\rm KK}^2s\) 改成无量纲时间，定义 \(B=(M_{\rm KK}/Q_0)^2\) 和 \(R=U/u\)。于是每一层恰用同一个随机窗口
\[
[a,b]=[(M_{\rm KK}/Q)^2 R,\,BR],\qquad
S_m(Q)=\mathbb E\int_a^b e^{-t m^2/M_{\rm KK}^2}\,\frac{dt}{t}.
\]
单层交换可直接用 Tonelli。有限质量时核与固定两端点的固有时窗给出不同读数。例如 \(m=Q_0,\ Q=2Q_0\) 的类空核落在 \((0.39731,0.39966)\)，共同尖窗的同层积分至少为 \(e^{-1}\log4>0.50998\)。

## 同一参考谱与相对极化的收敛

原七权用五种标准模型表示 \((Q,U,D,L,E)\) 分组，其中 \(U,D,E\) 是 \(u^c,d^c,e^c\)。外部规范场取四维零模。短线角色在各表示内为标量，所以生成元与内部质量算子可同时按质量分层，外部零模的顶角在正交的内部谱基底中对角。关闭短线超荷角色的参考保留同一味相位 \(\xi=(x_1,x_2)\in(\mathbb R/\mathbb Z)^2\)。在短线的秩二磁谱上，关与开角色分别取 \(z_0=\xi\) 与 \(z_r=B_r\xi\)，其中
\[
H=\frac15\begin{pmatrix}4&-1\\-1&4\end{pmatrix},\quad
G=H^{-1}=\frac13\begin{pmatrix}4&1\\1&4\end{pmatrix},\quad
B_r=\begin{pmatrix}1+r&-r\\-r&1+r\end{pmatrix},\quad
r=(1,4,-2,-3,-6).
\]
质量平方以 \(M_{\rm KK}^2\) 为单位，读数为 \(G[n+z]+jh\)，\(h=\sqrt3/\pi\)，\(n\in\mathbb Z^2\)，\(j\in\mathbb Z_{\ge0}\)，\(G[v]=v^{\mathsf T}Gv\)。每个 \(n\) 的磁基态重数一，\(j\ge1\) 的磁激发重数二。故
\[
\Theta_z(t)=\sum_{n\in\mathbb Z^2}e^{-tG[n+z]},\qquad
K_z(t)=\Theta_z(t)\coth(ht/2).
\]
短线角色在另一条秩二线的两个零方向上为零，在满秩磁线上可经平移吸收，所以这两条线在相对谱中逐态抵消。参考谱在各表示间等谱，反转味符号保谱。三个净手征族已计入标准模型。短线相位为整点时出现的额外手征配对计作一个无质量 Dirac 层。以上谱数据与原质量换算 \(M_{\rm KK}=2\pi M\) 一并沿用。[原谱及重数](ch39-two-actual-native-dirac-determinant-thresholds.md#热迹与行列式) · [整张相位环面的谱与相对固有时](ch39-source-clock-gauge-mismatch-light-mode.md#相对固有时行列式)

在相同的无量纲固有时下限 \(\epsilon>0\) 下，先算 \(K_z-K_{z_0}\)，再令 \(\epsilon\downarrow0\)。设 \(C=\pi\sqrt{3/5}\)，\(p_k=\pi^2H[k]\)，\(p_* = 3\pi^2/5\)。Poisson 公式为
\[
\Theta_z(t)=\frac Ct\sum_{k\in\mathbb Z^2}e^{-p_k/t}e^{2\pi i k\cdot z}.
\]
零频的 \(C/t\) 与相位无关。乘磁因子后，差的绝对值在 \(0<t\le1\) 一致为 \(O(t^{-2}e^{-p_*/t})\)。这是由 \(\coth(ht/2)\le 1+2/(ht)\)、最大坐标范数 \(m\) 的壳有 \(8m\) 点，以及 \(p_k\ge p_*m^2\) 得到。故差乘任何 \(0\le W(t)\le1\) 后再乘 \(1/t\) 仍在紫外端可积。一个塔的热迹本身以 \(2C/(ht^2)\) 起始。对 \(Q>Q_0\)，有限动量权在小 \(t\) 的首项是 \(t(Q^2-Q_0^2)\mathbb E u/M_{\rm KK}^2\)，\(\mathbb E u=1/5\)。单塔未去共同紫外项的积分仍发散。

对 \(t\ge1\)，中心坐标中的原格高斯和及磁因子给 \(K_z(t)\le K_{\max}<\infty\)，\(K_{\max}\) 与相位无关。定义
\[
\overline W_Q(t)=\mathbb E_X\bigl(e^{-tu/B}-e^{-tuQ^2/M_{\rm KK}^2}\bigr)
\le 6\int_0^1 x(1-x)e^{-tx(1-x)/B}\,dx.
\]
在 \(0\le x\le1/2\) 上用 \(x/2\le x(1-x)\le x\)，再用对称性和积分扩大到正半轴，得到右侧不超过 \(48 B^2/t^2\)。因此相对热迹乘 \(\overline W_Q(t)/t\) 在无穷端由 \(O(t^{-3})\) 支配，常数可对 \(B\le10^{28}\) 一致选定。由 Tonelli，联合变量 \((t,X,U)\) 上的绝对值积分等于 \(\int_0^\infty |K_z-K_{z_0}|\overline W_Q(t)\,dt/t\)，这一积分有限。Fubini 允许对相对热迹先积分再取随机窗口平均。相位连续性、趋至穿孔、有限 \(Q\) 的变化以及取掉共同下限都可用这两个可积包络和支配收敛。此证明同时处理 Feynman 参数两端和恰好零质量。每个固定 \(t>0\) 的谱和绝对收敛，使用的是先取相对热迹所得的积分，分别移除单塔调节器再相减没有这个收敛结论。

## 标准模型消尺度投影

取固定的 1 TeV 边界输入
\[
(g_1,g_2,g_3)=(0.467453\pm0.000027,\;0.63811\pm0.00003,\;1.0583\pm0.0030).
\]
这是 Antusch、Hinze、Saad 的 arXiv:2510.01312v2 表 2 第一列给出的标准模型 \(\overline{\mathrm{MS}}\) 数值，本模型采用其独立边际矩形作为共同边界。在无质量标准模型一圈系数 \(b_{\rm SM}=(41/10,-19/6,-7)\) 下，令 \(D_{ij}=A_i-A_j,\ b_{12}=109/15,\ b_{23}=23/6\)，定义 \(J=b_{23}D_{12}-b_{12}D_{23}\)。它消去无质量一圈项 \(-b_{\rm SM}\log(Q/Q_0)/(2\pi)\)，也消去沿三支共同方向的贡献。写 \(w=(b_{23},-(b_{12}+b_{23}),b_{12})\)。对正 \(g_i\)，\(-J(Q_0)=-4\pi\sum_i w_i/g_i^2\) 的每个坐标单调性由 \(w_i\) 定号。下角取第一、三支的下端及第二支的上端，上角反取。中心与闭盒极值分别约为 \(40.58190070119\)、\(40.0600083826195\) 和 \(41.0998620916020\)。三线交汇要求 \(J=0\)。[文献输入沿用记录](ch39-source-clock-gauge-mismatch-light-mode.md) · [表 2 的固定版本](https://arxiv.org/abs/2510.01312v2)

五种表示的超荷为 \(1/6,-2/3,1/3,-1/2,1\)。用 \(T_1=(3/5)Y^2d_3d_2\)、色与弱基本表示指标 \(1/2\)，得到
\[
\sum_r(T_1,T_2,T_3)(r)=(2,2,2),\qquad
c_r=w\cdot(T_1,T_2,T_3)(r)=(-9,67/10,22/5,-22/5,23/10).
\]
所以等谱完整参考家族沿共同方向，正规化下其贡献对 \(D_{ij}\) 和 \(J\) 均严格为零。对比开启和关闭短线角色即可求相对耦合差。由 \(\sum_r c_r=0\) 和单层极化的符号，
\[
3\pi\Delta J
=-\int_0^\infty \overline W_Q(t)\sum_r c_r\bigl(K_{z_r}(t)-K_{z_0}(t)\bigr)\,\frac{dt}{t}
=-\mathbb E\int_a^b\sum_r c_rK_{z_r}(t)\,\frac{dt}{t}.
\]
此处 \(J(Q)=J(Q_0)+\Delta J\)。公式只需要有限的相对差，交汇判据也只涉及这些差。

设 \(P\) 为坐标交换。\(B_{-2}=PB_1,\ P^{\mathsf T}GP=G\)，故 \(D\) 与 \(Q\) 等谱。合并后按 \((Q,U,L,E)\) 排列的权为 \(\bar c=(-23/5,67/10,-22/5,23/10)\)，负权绝对值和与正权和均为 \(9\)。又有 \(B_4=B_1^2\)，\(B_1\) 在 \(G\) 度量下的算子范数为 \(3\)。若 \(n+z_Q\) 是实现最近距离 \(d_Q\) 的向量，\(B_1(n+z_Q)\) 是相位 \(z_U\) 的一个格平移，故 \(d_U\le3d_Q\)，包括 \(d_Q=0\)。

## 任意共同窗口的单侧界

令 \(\Delta J_{[a,b]}\) 为对一个固定窗口所得的投影。把磁基态积分在 \(t=1\) 切开，与窗口取交。小时间用 Poisson 非零壳和 \(\sum|\bar c|=18\)，令 \(q_*=e^{-p_*}\)，其对 \(3\pi\Delta J_{[a,b]}\) 的绝对贡献上界为
\[
18\cdot8C\int_0^1\frac{e^{-p_*/t}}{t^2(1-q_*)^2}\,dt
=18\cdot8C\,\frac{q_*}{p_*(1-q_*)^2}<0.16.
\]
在 \(I=[a,b]\cap[1,\infty)\) 上从每相位提出一个最轻层，令 \(\lambda_r=d_r^2\) 和 \(L_I(\lambda)=-\int_I e^{-t\lambda}\,dt/t\)。记 \(\log^+b=\max(0,\log b)\)。有 \(-\log^+ b\le L_I\le0\)，且当 \(\lambda>0\) 时 \(0\le \partial L_I/\partial\log\lambda=\int_I \lambda e^{-t\lambda}dt\le1\)。所以 \(L_I(\lambda_U)-L_I(\lambda_Q)\le\log9\)，二者在 \(d_Q=0\) 时相等。利用权的符号，
\[
\sum_r\bar c_rL_I(\lambda_r)
=\frac{23}{5}(L_I(\lambda_U)-L_I(\lambda_Q))
 +\frac{21}{10}L_I(\lambda_U)+\frac{23}{10}L_I(\lambda_E)-\frac{22}{5}L_I(\lambda_L)
\le\frac{23}{5}\log9+\frac{22}{5}\log^+b.
\]
余下基态的积分带负号。对中心相位代表 \(z\in[-1/2,1/2]^2\)，由 \(G\succeq I\) 且 \(d(z)^2\le G[z]\)，
\[
0\le\Theta_z(t)-e^{-td(z)^2}\le 2S(t)+S(t)^2,\qquad
S(t)=\sum_{j\ge1}\bigl(e^{-t(j-1/2)^2}+e^{-tj^2}\bigr).
\]
一维的两整数 \(\pm j\) 分别与相位至少相隔 \(j-1/2,j\)。从 \(j=2\) 起，相邻平方之差分别至少为 \(4,5\)。由此 \(S(t)\le A e^{-t/4}\) 对 \(t\ge1\) 成立，其中
\[
A=1+e^{-3/4}+\frac{e^{-2}}{1-e^{-4}}+\frac{e^{-15/4}}{1-e^{-5}}.
\]
记 \(E_1(v)=\int_v^\infty e^{-y}dy/y\)。在 \([v,1]\) 上用 \(e^{-y}\le1-y+y^2/2\)，在 \([1,2]\) 及 \([2,\infty)\) 上分别用 \(1/y\le1,1/2\)，得到
\[
E_1(v)\le V(v)=-\log v-(1-v)+(1-v^2)/4+e^{-1}-e^{-2}/2\quad(0<v\le1).
\]
每相位的余项绝对值由 \(2A V(1/4)+A^2 V(1/2)<5.644\) 从上面包住。求阈值上界只需乘负权绝对值和 \(9\)。该推导也适用于出现并列最轻层的相位。

正磁激发的 Poisson 零频逐层抵消。对单个非零 Fourier 模 \(k\) 与磁层 \(j\ge1\)，绝对贡献以全正积分 \(2C\,I(p_k,jh)\) 为界，其中 \(I(p,s)=\int_0^\infty t^{-2} e^{-p/t-st}dt\)。设 \(\zeta=2\sqrt{ps}\)。令 \(t=\sqrt{p/s}\,e^v\)，对称化后令 \(u'=\cosh v\)，再分部积分，得
\[
I(p,s)=\frac{\zeta}{p}K_1(\zeta),\qquad K_1(\zeta)=\zeta\int_1^\infty e^{-\zeta u'}\sqrt{(u')^2-1}\,du'.
\]
令 \(w'=\zeta(u'-1)\)，使用 \(\sqrt{1+w'/(2\zeta)}\le1+w'/(4\zeta)\)，两个 Gamma 矩给
\[
2C I(p,s)\le\frac{2C}{p}e^{-\zeta}\sqrt{\frac{\pi\zeta}{2}}
 \left(1+\frac{3}{8\zeta}\right).
\]
对 \(0<\|k\|_\infty\le4,\ 1\le j\le36\) 求和，区间上界约为 \(0.159588058269\)。包尾时，\(p/(2t)+st\ge\sqrt{2ps}\) 给 \(I(p,s)\le (2/p)e^{-\sqrt{2ps}}\)。取 \(\beta=12/5,q=e^{-\beta}\)，用 \(h>1/2,\ \sqrt{p_*}>\beta,\ 4C/p_*<2\)，得到第 \(m\) 个 Fourier 壳在第 \(j\) 层的上界 \(16e^{-\beta m\sqrt j}/m\)。对 \(j\ge1\) 用首项加积分，对 \(j>36\) 用从 \(36\) 起的积分，分别给 \(q^m(1+2/(\beta m)+2/(\beta^2m^2))\) 与 \(q^{6m}(12/(\beta m)+2/(\beta^2m^2))\) 作为指数和的上界。再对 \(m>4\) 或 \(m\ge1\) 求和，漏项总界为
\[
16\left(1+\frac2\beta+\frac2{\beta^2}\right)\frac{q^5}{5(1-q)}
+16\left(\frac{12}\beta+\frac2{\beta^2}\right)\frac{q^6}{1-q^6}<0.000095.
\]
绝对可和性也允许逐 Fourier 模和磁层积分。每相位的总磁激发包络小于 \(0.16\)，按 \(\sum|\bar c|=18\) 加入。因此对于任意有限窗口 \(0<a\le b\)，
\[
\begin{aligned}
\Delta J_{[a,b]}&\le C_0+\kappa\log^+ b,\\
C_0&=\frac{(23/5)\log9+0.16+9\cdot5.644+18\cdot0.16}{3\pi},\qquad
\kappa=\frac{22}{15\pi}.
\end{aligned}
\]
各余项都是对窗口取绝对值后扩为正包络，只有最轻层的上端对数项随窗口移动。取 \(\log^+b\) 也涵盖整个窗口落在 \(t<1\) 的情形。

## 概率平均、余量及共同正混合

对类空核，\(b=BR,\ 10^{20}\le B\le10^{28}\)。因 \(B\ge1\) 而有 \(\log^+(BR)\le\log B+\log(1+R)\)。又 \(\mathbb E R=\mathbb E U\cdot\mathbb E(1/u)=6\)，Jensen 给
\[
\mathbb E\log^+(BR)\le \log B+\log7,\qquad
\Delta J<37.792267.
\]
此界已小于整个边际盒所需的 \(40.06000838\)。还可直接计算对数矩。由 \(\Gamma'(1)=-\gamma\) 得 \(\mathbb E\log U=-\gamma\)，而 \(12\int_0^1 x(1-x)\log x\,dx=-5/3\)，即 \(\mathbb E\log u=-5/3\)。截去负对数部分的修正满足
\[
\begin{aligned}
\mathbb E(-\log(BR))_+
&=\int_0^\infty\mathbb P(BR<e^{-s})\,ds\\
&\le\int_0^\infty \frac{e^{-s}\mathbb E u}{B}\,ds=\frac1{5B}.
\end{aligned}
\]
这里用到 \(1-e^{-v}\le v\)。因而
\[
\Delta J\le C_0+\kappa\left(28\log10+\frac53-\gamma+2\cdot10^{-21}\right)
<37.392425 .
\]
用未舍入的界相减，边际盒各点有 \(-J>2.667583\)，中心有 \(-J>3.189475\)。由于 \(w\) 的正权和是 \(111/10\)，\(|J|\le (111/10)(\max_i A_i-\min_i A_i)\)，右侧的极差由两组独立耦合差定义。由此得极差大于 \(0.2403228\)。

同一论证适用于概率测度下任意共同正窗口混合。设随机窗 \([a,b]\) 的法则在表示与相位间共用，\(0<a\le b<\infty\) 几乎必然，且期望 \(\mathbb E\log^+ b\) 有限。大时间端到绝对值积分的界由 \(\int_1^\infty\mathbb P(b\ge t)\,dt/t=\mathbb E\log^+b\) 给出，小时间端继续用相对 Poisson 包络。标准模型仍沿原一圈方向时，单份塔的严格无交汇充分条件为
\[
C_0+\kappa\,\sup\mathbb E\log^+ b<\min_{\text{边际盒}}[-J(Q_0)].
\]
余量下界是右侧减左侧。特别地，若 \(b\le B_{\rm ref} R\) 且 \(1\le B_{\rm ref}\le10^{28}\)，充分条件为 \(\sup\mathbb E\log^+ R\le6.8034\)。临界右端按给定输入重算约为 \(6.8034017273\)，这是该估计所容许的额外对数矩。不同表示若各用各的混合，逐时间的共同抵消和最轻层配对将失去这里所用的依据。

## 1 TeV 减法与方案匹配

动量减法（MOM）按给定的横向二点函数在 \(Q_0\) 处设定归一化。对一个 Dirac 层，在同一规范场归一化下，由保留 \(\overline{\mathrm{MS}}\) 有限部可得其对方案转换的贡献
\[
\left[A_i^{\rm MOM}(Q_0)-A_i^{\overline{\rm MS}}(\mu_{\rm R})\right]_{\rm Dirac}
=-\frac{T_i}{3\pi}\,\mathbb E_X\log\frac{m^2+uQ_0^2}{\mu_{\rm R}^2}.
\]
例如 \(m=0,\ \mu_{\rm R}=Q_0\) 时贡献为 \(5T_i/(9\pi)\)。在固定 \(\mu_{\rm R}\) 下，\(Q_0\) 相减消去与外动量无关的项。方案转换则保留各支有限项。完整的 \(\overline{\mathrm{MS}}\) 到 MOM 边界还取决于所选有效荷定义、规范场与标量贡献，以及低能谱和数据提取。对无限塔，比较两个相位的 Dirac 转换量时，先在共同截止下取热迹差，再以权 \(\mathbb E_X e^{-tu/B}\) 积分。前述紫外包络与 \(48B^2/t^2\) 红外包络也适用于这个权。

本结论把文献的归一化数值直接规定为共同 \(Q_0\) 边界，并计算 \(Q_0\) 以上的相对跑动；所有新增层在 \(Q_0\) 的跑动修正为零。若用低能实验重新匹配含额外轻带电态的理论，必须代入重提取并转换后的边界。对单份塔，上述同一估计在新边界仍有 \(-J(Q_0)>37.392425\) 时给出严格排除。本计算中的数值只来自指定的 1 TeV 标准模型输入，未另取独立的匹配常数。

## 区间复算

在本目录运行以下命令，依赖 Python 3 与 python-flint。

~~~sh
python3 -B ch39-spacelike-vacuum-polarization-dirac-thresholds.py
~~~

程序校验固定谱、边界及先前证书的 SHA-256，用 192 位单线程 Arb 独立复算有理表示权、边际盒两端、热迹包络、截断对数矩和严格余量。有限质量示例用有理分片概率质量和被积对数的端点单调性夹住。整环面与连续能区的覆盖来自以上解析界。[复算程序](ch39-spacelike-vacuum-polarization-dirac-thresholds.py)
