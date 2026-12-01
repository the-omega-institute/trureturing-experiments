# 同源双钟的全 KK 行列式要靠多轻的弱双重态

一个原生七权塔在给定同源双钟上，若用全正谱的相对固有时行列式修补一圈规范交汇，$L$ 的额外矢量型双重态必须满足
$$
10^{-20}<m_L/M_{\rm KK}<1.84\times10^{-19}.
$$
这覆盖 1 TeV 文献三支规范耦合的整个位于边际区间内的矩形，也覆盖同源时钟去掉 23 个谱零点后的整个环面。对 $10^{13}\le M_{\rm KK}/\mathrm{GeV}\le10^{17}$，上界给出 $m_L<18.4\,\mathrm{MeV}$。由两个有限相位区间可证这个行列式代理本身有精确交汇，交汇尺度分别落在 $(5.49,5.50)\times10^{13}$ 和 $(4.55,4.56)\times10^{13}\,\mathrm{GeV}$。取 $M_{\rm KK}$ 等于各自的交汇尺度时，双重态质量约为 $5.7$ 和 $0.96\,\mathrm{keV}$。[区间复算](ch39-source-clock-gauge-mismatch-light-mode.py)

## 1 TeV 输入、方向与归一

以 Antusch、Hinze、Saad 的 *Updated Running Quark and Lepton Parameters at Various Scales* 为源，取 arXiv:2510.01312v2（2026 年 3 月 23 日）表 2 的第一列。该列是 PDG 2024 数据在标准模型 $\overline{\mathrm{MS}}$ 方案跑到 1 TeV 的数值，$g_1=\sqrt{5/3}\,g_Y$。按 $(1,2,3)$ 排列，文献给出
$$
(g_1,g_2,g_3)=(0.467453\pm0.000027,\;0.63811\pm0.00003,\;1.0583\pm0.0030).
$$
取列中心，$A_i=\alpha_i^{-1}=4\pi/g_i^2$ 得 $(57.50875442608,30.86162307642,11.21998488263)$，$D_{12}=26.64713134966$，$D_{23}=19.64163819379$。下文的盒子用这三个已报道的边际半宽，允许各支在对应区间内独立变化。[原论文表 2](https://arxiv.org/html/2510.01312v2#Sx1.T2)

令 $b_{12}=109/15$、$b_{23}=23/6$，来自 $b_{\rm SM}=(41/10,-19/6,-7)$。$D_{ij}=A_i-A_j$ 沿一圈基准以 $-b_{ij}/(2\pi)$ 的斜率随 $\log\mu$ 变化，故 $J=b_{23}D_{12}-b_{12}D_{23}$ 不随该基准的能标变化。中心值 $J=-40.58190070119$，等价于在 $A_1=A_3$ 处有 $A_2-A_3=-J/(b_{12}+b_{23})\simeq3.65603$。加到低能向高能外推的阈值须提供 $\Delta J=-J>0$。由各项 $1/g_i^2$ 的单调性，表列盒上的所需 $\Delta J$ 全在 $(40.06000838,41.09986210)$。

一个质量为 $m$ 的四维 Dirac 层贡献 $b_i^{\rm D}=4T_i/3$，其中 $T_i$ 是一个 Weyl 表示的 Dynkin 指标，已计旁观群维数。在质量之上向上跑的一圈贡献是 $-(2T_i/(3\pi))\log(\mu/m)$。按题设取共同调节后的相对全谱质量对数，留下 $+T_i\log m^2/(3\pi)$。每个正本征值只计内正手征的维数，一对内手征对应一个 Dirac 层。以 $Q,U,D,L,E$ 为序，写 $p_r=(T_1-T_2,T_2-T_3)$，则
$$
p=\bigl((-7/5,1/2),(4/5,-1/2),(1/5,-1/2),(-1/5,1/2),(3/5,0)\bigr),\qquad
c=b_{23}p_1-b_{12}p_2=(-9,67/10,22/5,-22/5,23/10).
$$
两列 $p$ 的和和 $c$ 的和均为零。$L$ 的负对数改变两种差的方向为 $(+,-)$，因此可把 $J$ 上抬。能否达到要求的幅度由下面的全谱界判定。[原生指标、手征计数与共同匹配](ch39-native-dirac-tower-gauge-threshold-projection.md)

## 相对固有时行列式

用周期一的坐标，设内质量为 $M\sqrt{D_{\rm int}^2}$，并定义 $M_{\rm KK}=2\pi M$。原 $u$ 线零平面的**周期格** Gram 为 $H=\frac15\bigl(\begin{smallmatrix}4&-1\\-1&4\end{smallmatrix}\bigr)$，自由动量使用倒格 $G=H^{-1}=\frac13\bigl(\begin{smallmatrix}4&1\\1&4\end{smallmatrix}\bigr)$。在 $m^2/M_{\rm KK}^2=D_{\rm int}^2/(4\pi^2)$ 中，$b=\sqrt3$ 给磁步长 $h=b/\pi$。每个自由动量 $n+a$ 的磁基态有一个正手征层，每个步长 $jh$ 的正磁激发有两个。原简单磁通横向次数为一，升降算子锁定磁激发能隙。共同的 $v$ 与满秩线在两种差中逐谱抵消。已纳入 SM 的三代手征零模来自共同的满秩线。[原生零方向格与核](ch39-native-three-flavor-flux-orbits-kinetic-gap.md#零方向和乐与实际-dirac-核) · [原生磁步长与零模配对](ch39-native-dirac-tower-gauge-threshold-projection.md#哪种平坦-sm-和乐会劈开阈值)

令 $B_r=\bigl(\begin{smallmatrix}1+r&-r\\-r&1+r\end{smallmatrix}\bigr)$，五个 $a_r=B_r(x,y)$ 都由同一个原钟对产生，$r=(1,4,-2,-3,-6)$。定义
$$
d(a)^2=\min_{n\in\mathbb Z^2}G[n+a],\quad
\Theta_a(t)=\sum_{n\in\mathbb Z^2}e^{-tG[n+a]},\quad
K_a(t)=\Theta_a(t)\left(1+\frac{2}{e^{ht}-1}\right).
$$
去掉任一 $a_r=0\bmod\mathbb Z^2$ 的原钟点。那里新增无质量对，低能场内容随之变化。对任一五项权 $\gamma$ 满足 $\sum_r\gamma_r=0$，本文使用
$$
\sum_r\gamma_r F(a_r)=-\int_0^\infty\sum_r\gamma_r K_{a_r}(t)\,\frac{dt}{t},
\qquad
\Delta D=\frac1{3\pi}\sum_r p_rF(a_r),\qquad
\Delta J=\frac1{3\pi}\sum_r c_r F(a_r).
$$
Poisson 展开是
$$
\Theta_a(t)=\frac{\pi\sqrt{\det H}}t
 \sum_{k\in\mathbb Z^2}e^{-\pi^2H[k]/t}e^{2\pi i k\cdot a}.
$$
小 $t$ 的 $k=0$ 项全抵消，余项至多为 $O(t^{-2}e^{-C/t})$，大 $t$ 则由每个正 $d(a_r)$ 保证收敛。这给出零 UV 截断极限及零 IR 截断极限，并固定相对常数。共同的物理质量标尺可由积分变量换元消去。对每个表示分别写 $F$ 只表示同一个代表依赖函数，允许加同一个常数。

### 磁基态

写 $a=(u,v)$，取 $|v|\le 1/2$，$\omega=u+v/4\bmod 1$ 取绝对值不超过 $1/2$ 的代表，记 $\eta=\sqrt{15}/4$、$g=4/3$。平面平方形式是
$$
G[n+a]=g\left((n_1+u+(n_2+v)/4)^2+\eta^2(n_2+v)^2\right).
$$
磁基态的相对行列式函数为
$$
\begin{aligned}
F_0(u,v)&=-2\pi\eta(v^2+1/6)
 +\log\!\left[4\big(\sin^2(\pi\omega)+\sinh^2(\pi\eta v)\big)\right]+\tau(\omega,v),\\
\tau(\omega,v)&=\sum_{k\ne0}\log\left|1-
 e^{-2\pi\eta|k+v|+2\pi i(\omega+k/4)}\right|^2.
\end{aligned}
$$
可对 $n_1$ 作 Poisson 并对 Mellin 变换在 $s=0$ 处求负导数。零 Fourier 项含 $\zeta(2s-1,|v|)+\zeta(2s-1,1-|v|)$，用 $\zeta(-1,w)=-B_2(w)/2$ 得 $-2\pi\eta B_2(|v|)$。非零 Fourier 项积分后，对每个 $n_2=k$ 给出 $\log|1-e^{-2\pi\eta|k+v|+2\pi i(\omega+k/4)}|^2$。将 $k=0$ 项中的 $-2\pi\eta|v|$ 吸收到 Bernoulli 项便得上式。在 $v=0$ 的非穿孔点用连续性。相对 Mellin 变换的两端已收敛，因而其负导数与上面的固有时积分一致。

记 $q=\exp(-2\pi\eta)<1/400$。由 $|\log|1-z|^2|\le 2|z|/(1-|z|)$，
$$
|\tau|\le \frac{4\sqrt q}{(1-q)(1-\sqrt q)}<\frac14,
\qquad
\left|\sum_{|k|>8}\log\left|1-e^{-2\pi\eta|k+v|+2\pi i(\omega+k/4)}\right|^2\right|<3.3\times10^{-22}.
$$

### 磁激发

对 $p_k=\pi^2H[k]$ 和 $s=jh$，记
$$
I(p,s)=\int_0^\infty t^{-2}e^{-p/t-st}\,dt=\frac{z}{p}K_1(z),
\qquad z=2\sqrt{ps}.
$$
激发修正为
$$
F_{\rm mag}(a)=-2\pi\sqrt{\det H}
\sum_{k\ne0}\cos(2\pi k\cdot a)\sum_{j\ge1} I(p_k,jh).
$$
积分的正性允许先取绝对值再估算。令 $m=\|k\|_\infty$，由 $p_k\ge(3\pi^2/5)m^2$、$h>1/2$ 和
$I(p,s)\le (2/p)e^{-\sqrt{2ps}}$，一个格点连同外系数的上界是 $2m^{-2}e^{-(12/5)m\sqrt j}$。此积分界来自把 $p/(2t)+st$ 以算术几何平均下界代换，并保留另一个 $p/(2t)$ 积分。每壳有 $8m$ 个格点。设 $\beta=12/5$、$q_0=e^{-\beta}$，舍去 $m>8$ 或 $j>64$ 的总误差在全环面上不超过
$$
16(1+2/\beta+2/\beta^2)\frac{q_0^9}{9(1-q_0)}
+16(16/\beta+2/\beta^2)\frac{q_0^8}{1-q_0^8}
<5.17\times10^{-7}.
$$
第一项对 $j$ 用首项加积分，第二项从 $64$ 起积分。有限部分用 $K_1(z)=e^{-z}\sqrt{\pi/(2z)}\,\mathbb E\sqrt{1+W/(2z)}$，$W$ 的分布为形状 $3/2$、标尺 $1$ 的 Gamma。对正自变量作四阶和三阶 Taylor 多项式夹逼平方根，逐项取 Gamma 矩，分别给出
$$
1+\frac{3}{8z}-\frac{15}{128z^2}+\frac{105}{1024z^3}-\frac{4725}{32768z^4}
\quad\text{和}\quad
1+\frac{3}{8z}-\frac{15}{128z^2}+\frac{105}{1024z^3}.
$$
余项的符号由导数定号保证。Arb 区间累加连同尾界给 $|F_{\rm mag}(a)|<0.16$，所用系数绝对和上端小于 $0.158932$。以下用 $F=F_0+F_{\rm mag}$。

## 全环面质量界

令 $\lambda_0=g(\omega^2+\eta^2 v^2)$。这是一个可用的格点平方范数，$d(a)^2\le\lambda_0\le31/48$。若另一 $n_2$ 给更小范数，其 $|n_2+v|\ge1/2$，故 $d(a)^2\ge g\eta^2/4=5/16$。固定 $n_2$ 后 $\omega$ 已选至最近 $n_1$。由此 $1\le\lambda_0/d(a)^2\le31/15$。

以 $C_*=\log(4\pi^2/g)-\pi\eta/3$ 写 $F=\log d(a)^2+C_*+R(a)$。基态的余量先用 $\lambda_0$ 代替 $d(a)^2$，则为
$$
-2\pi\eta v^2+
\log\frac{\sinh^2(\pi\eta v)+\sin^2(\pi\omega)}
{\pi^2(\eta^2v^2+\omega^2)}+\tau.
$$
用 $\sin(\pi|\omega|)\ge2|\omega|$、$\sinh z\ge z$ 给出下界 $-\pi\eta/2+\log(4/\pi^2)-1/4>-2.68$。上界用 $\sin z\le z$ 和 $\sinh z/z\le e^{z^2/6}$，后一式逐项来自 $(2n+1)!\ge6^n n!$。于是对数项至多是 $\pi^2\eta^2 v^2/3$，被 $-2\pi\eta v^2$ 压过，余量小于 $1/4$。加回 $\log(\lambda_0/d(a)^2)$ 和磁激发，得到
$$
-2.84<R(a)<1.14,\qquad \sup R-\inf R<4.
$$

同源关系给出 $B_{-2}(x,y)=\operatorname{swap}(B_1(x,y))$ 和 $B_4=B_1^2$。因此 $F_D=F_Q$ 与 $d_D=d_Q$。$B_1$ 是整矩阵，在 $G$ 范数内的算子范数为 $3$，故 $d_U\le3d_Q$。$3\pi\Delta J$ 的对数部分化为
$$
\frac{23}{5}\log\frac{d_U^2}{d_Q^2}+\frac{21}{10}\log d_U^2
 +\frac{23}{10}\log d_E^2-\frac{22}{5}\log d_L^2.
$$
余量的正权和与负权绝对值之和各为 $9$，故其上界是 $36$。于是全域满足
$$
3\pi\Delta J<
\frac{23}{5}\log 9+\frac{22}{5}\log(31/48)+36-\frac{44}{5}\log d_L.
$$
当 $d_L\ge4\times10^{-17}$ 时，$\Delta J<39.943$。当 $M_{\rm KK}\le10^{17}\,\mathrm{GeV}$ 且 $m_L\ge1\,\mathrm{TeV}$ 时，$d_L\ge10^{-14}$，同式给 $\Delta J<34.79$。这两个界允许其他各正质量任意接近零。

### 定位共振并收紧质量

设原钟差为 $\delta=x-y$。$L$ 共振要求 $x=3\delta$、$y=2\delta$ 模整数，且 $5\delta=0\bmod 1$。若 $d_L<4\times10^{-17}$，取 $a_L$ 的最短格点平移代表 $z$，则原钟距某个 $L$ 共振点的提升为 $B_{-3}^{-1}z$。相应的各表示提升为 $B_rB_{-3}^{-1}z$。这些矩阵在两条对角方向上的特征值是 $1$ 与 $(1+2r)/(-5)$。在共同共振原点附近，各表示提升都足够短，分别实现其格距离。用
$$
\frac35d_L\le d_Q=d_D\le d_L,\qquad
d_U\le\frac95d_L,\qquad d_E\le\frac{11}5d_L
$$
消去共同的 $\log d_L^2$，再加同一余量界，得 $\Delta J<6$。因此任何可能解必须贴近 $\delta=1/5,2/5,3/5,4/5$ 的四个孤立 $L$ 共振。其余带荷分支的两个钟坐标各自离整数至少 $1/5$ 减去 $10^{-16}$，所以 $d_Q,d_U,d_D,d_E>0.28$。在给定原生共谱上，$v$ 的正平方质量下界为 $M_{\rm KK}^2/32$，满秩线的正谱也有共同磁隙。

在这四个共振邻域，任一 $a_r$ 的坐标偏移小于 $(11/5)\cdot4\times10^{-17}<10^{-16}$。由反号对称，区间计算只须处理 $\delta=1/5,2/5$ 两组。对 $L$ 直接提出 $\log d_L^2$，其余项为 $C_*+\tau(\omega_L,v_L)+F_{\rm mag}(a_L)$ 加绝对值小于 $10^{-28}$ 的误差。这个误差来自 $-2\pi\eta v_L^2$ 和上面的对数比，用 $\sin t/t\ge1-t^2/6$ 与 $\sinh t/t\le e^{t^2/6}$ 夹逼。对另外三种不同的谱 $Q,U,E$，用完整公式和宽度 $2\times10^{-16}$ 的坐标盒估计。随后用
$$
\log d_L^2=
\frac{-(23/5)F_Q+(67/10)F_U+(23/10)F_E-3\pi(-J)}{22/5}
 -(F_L-\log d_L^2)
$$
在文献边际盒内夹逼，得到开头的质量比界。整个穿孔环面由质量隙界、共同共振排除及这四个邻域的区间所覆盖。

## 两个有限相位见证

沿同一个原钟对 $(x,y)=(3\delta+\varepsilon,2\delta+\varepsilon)$，取固定差 $\delta=1/5$ 或 $2/5$。线上 $D=Q$ 等谱，$E=U$ 的相位相同模整数，$a_L=(\varepsilon,\varepsilon)$ 模整数。最轻层恰有 $d_L=\sqrt{10/3}\,\varepsilon$。取论文的固定中心低能输入，复算完整积分所得的 $\Delta J+J$ 在每个左端严格大于 $0.001$，右端严格小于 $-0.001$。连续性给每个开区间至少一个精确根。在精确根上用 $b_{12}\log(\mu_*/(1\,\mathrm{TeV}))/(2\pi)=D_{12}+\Delta D_{12}$ 定义交汇尺度。投影等式随即保证第二个差也在同一能标消失。

| $\delta$ | $\varepsilon$ 端点 | $\Delta D_{12}$ | $\Delta D_{23}$ | $\mu_*$（GeV） | $m_L/M_{\rm KK}$ |
|---|---|---|---|---|---|
| $1/5$ | $(5.70,5.75)\times10^{-20}$ | $(1.953,1.955)$ | $(-4.556,-4.553)$ | $(5.49,5.50)\times10^{13}$ | $(1.040,1.050)\times10^{-19}$ |
| $2/5$ | $(1.15,1.16)\times10^{-20}$ | $(1.735,1.737)$ | $(-4.670,-4.668)$ | $(4.55,4.56)\times10^{13}$ | $(2.099,2.118)\times10^{-20}$ |

这是对同源环面上的存在性检验。计算固定低能输入，并用阈值等式限定测试相位。物理上的原时钟如何落入这样的极窄邻域，仍需从同一主联络或指定的零点读出律推出。共同的 $\mu_*$ 是逆耦合差的零点，绝对逆耦合值需要共同匹配常数。

## 物理适用范围

上述 $10^{13}$–$10^{17}\,\mathrm{GeV}$ 的比较窗取自书中讨论的一圈高能统一窗，并在本报告用作 $M_{\rm KK}$ 的显式尺度假设。即使允许 $M_{\rm KK}$ 达到 $1.22\times10^{19}\,\mathrm{GeV}$，上界仍给 $m_L<2.25\,\mathrm{GeV}$。在这个谱里若要求 $m_L\ge1\,\mathrm{TeV}$，交汇所需的 $M_{\rm KK}$ 必须高于 $5.43\times10^{21}\,\mathrm{GeV}$。$L$ 的 $(1,2)_{-1/2}$ 含带电分量，分析中采用未破缺标准模型的共同 Dirac 质量。[书中高能统一窗](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch04-gauge-crossings-and-monotone-barriers.md#sec-ou-ch04-s01)

全谱固有时代理的积分一直到 $t=\infty$，对额外轻态保留了 $\log m_L^2$。在由 $\mu_0=1\,\mathrm{TeV}$ 向上跑的四维阶跃有效理论里，单态贡献是 $-(2T_i/(3\pi))\{[\log(\mu/m)]_+-[\log(\mu_0/m)]_+\}$。当 $m<\mu_0$ 时，该项成为 $-(2T_i/(3\pi))\log(\mu/\mu_0)$，轻质量对数相消。文献三支输入是在 SM 场内容下提取、匹配并跑到 1 TeV 的。若有额外的亚 TeV 双重态，需重做含新场的低能匹配和跑动，并指定电弱破缺下的谱与顶角。完整的高能匹配也需指定有限动量或分段阈值、紫外边界与允许的有限反项。上界判定的是文中固定的全谱代理与尺度条件，有限相位见证也只验证这个代理。原章四问仍开放。

## 复算

在同一 replay 目录运行以下命令。程序用 Python 的 flint.arb 区间算术，核对原生证书摘要和表示迹，验证两类谱尾的界、全域排除及两个有限见证的两端符号。原生证书本身给出的固定联络、原始谱界与正手征层计数见其独立复算。[本报告脚本](ch39-source-clock-gauge-mismatch-light-mode.py) · [原生证书脚本](ch39-native-dirac-tower-gauge-threshold-projection.py)

~~~sh
python3 -B ch39-native-dirac-tower-gauge-threshold-projection.py
python3 -B ch39-source-clock-gauge-mismatch-light-mode.py
~~~
