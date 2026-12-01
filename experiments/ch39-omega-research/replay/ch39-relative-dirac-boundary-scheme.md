# 同源单塔的 1 TeV 边界与 Dirac 有限动量减除

对固定的七权单塔，在一圈、质量忽略的 SM 基线和下述类空校准下，任意双钟相位以及 $10^{13}\le M_{\rm KK}/\mathrm{GeV}\le10^{17}$ 都有 $\Delta J<37.39243$。论文所报 $g_i(1\,\mathrm{TeV})$ 的边际盒至少需要 $\Delta J>40.06000838$。将该盒用作共同校准的中心范围后，再允许 $\|\delta A\|_\infty\le0.12016$，或在论文的 $g_i$ 坐标直接允许 $\|\delta g\|_\infty\le0.00122748$，仍排除三支交汇。两项是独立的扰动预算。校准约定、全塔积分及边界误差的换算如下。沿用有标记的周期格、磁层重数和短线超荷相位。相邻谱证书与公开固定版本的文件内容已核对 SHA-256。[固有时窗证书 7c0fa61ec](https://github.com/the-omega-institute/trureturing-experiments/blob/7c0fa61ec15298be190188b96c382aaa67b0dceb/experiments/ch39-omega-research/replay/ch39-global-finite-energy-dirac-threshold-window.md) · [全行列式证书 e3f257eb0](https://github.com/the-omega-institute/trureturing-experiments/blob/e3f257eb029f22d2f619348c28ad2ccc5185bd30/experiments/ch39-omega-research/replay/ch39-source-clock-gauge-mismatch-light-mode.md)

## 消尺度方向与边界误差

以 $A_i=4\pi/g_i^2$、$g_1=\sqrt{5/3}\,g_Y$ 排列三支。$b_{\mathrm{SM}}=(41/10,-19/6,-7)$ 给出
$$
J=w\cdot A,\qquad w=(23/6,-111/10,109/15),\qquad
w\cdot (1,1,1)=w\cdot b_{\mathrm{SM}}=0,\qquad
\|w\|_1=111/5.
$$
Antusch、Hinze、Saad 表 2 的 1 TeV 列为 $g_c=(0.467453,0.63811,1.0583)$，对应边际半宽 $h=(0.000027,0.00003,0.0030)$。盒中最有利于交汇的角为 $g_f=(0.467426,0.63814,1.0553)$，对应 $-J=40.060008382619\ldots$。中心 $-J=40.581900701193\ldots$。这是按 SM 场内容从低能输入提取、再跑到 1 TeV 的 $\overline{\mathrm{MS}}$ 参数及各自的 $1\sigma$ 边际。独立区间是此处的扰动域，联合置信水平需要原输入的联合分布和新理论拟合。原文 §2 还列出 $G_F$、$Z$ 的 Breit–Wigner 质量、Thomson 极限的 $\alpha_0$、五味 $\alpha_s^{(5)}(M_Z)$ 和 $\Delta\alpha_{\mathrm{had}}^{(5)}(M_Z)$ 等不同类型的拟合输入。$G_F$ 来自衰变率，$\alpha_s^{(5)}$ 已按五味理论提取，$\Delta\alpha_{\mathrm{had}}^{(5)}$ 含强子色散输入。[论文 §2 与表 2](https://arxiv.org/html/2510.01312v2#Sx1.T2)

对一个固定的塔、尺度和基准边界，记加入阈值后的 $A$ 为 $a$。跨过投影平面 $J=0$ 的最小逆耦合扰动为 $|w\cdot a|/\|w\|_1$，因为 $|w\cdot\delta A|\le\|w\|_1\|\delta A\|_\infty$，取 $\delta A$ 与 $-\operatorname{sgn}(w\cdot a)\operatorname{sgn}w$ 共线达到等号。加入共同常数后，非普适扰动的范数 $\inf_\lambda\|\delta A-\lambda(1,1,1)\|_\infty$ 给同一门槛。要求在这个固定点使三支完全相等，则精确门槛为 $(\max_i a_i-\min_i a_i)/2$，由把三支移到两极值的中点达到。

用全环面上界 $B$ 替代实际 $\Delta J$，跨过投影平面的扰动必须至少抵消余量 $d=-J_{\rm boundary}-B$。在原论文的 $g$ 坐标，$J=4\pi\sum_i w_i/g_i^2$，半径 $\varepsilon$ 的盒子对 $J$ 最有利的移动为 $(-\varepsilon,+\varepsilon,-\varepsilon)$。所以门槛是该角上 $-J=B$ 的唯一正根。若按论文半宽等比例放大盒子，则从中心沿 $(-h_1,+h_2,-h_3)$ 求同一个根。若只允许变动一支，从有利角计算的根满足 $(g_{f,i}+\delta g_i)^{-2}=g_{f,i}^{-2}+d/(4\pi w_i)$。

| 用于投影的运行上界 | 固有时窗 | 类空动量减除 |
| --- | ---: | ---: |
| $B$ | 36.883809673 | 37.392424775 |
| 边际盒上最小投影余量 $d$ | 3.176198710 | 2.667583607 |
| $\|\delta A\|_\infty$，从中心 | 0.166580677 | 0.143670087 |
| $\|\delta A\|_\infty$，边际盒外再加 | 0.143072014 | 0.120161424 |
| $\|\delta g\|_\infty$，从中心 | 0.001702440 | 0.001468417 |
| $\|\delta g\|_\infty$，边际盒外再加 | 0.001461409 | 0.001227490 |
| 边际半宽从中心等比例扩张倍数 | 6.92658 | 5.99552 |

类空列若只动一支，三种备选位移依次约为 $-0.00280234,\ +0.00249948,\ -0.01675826$，其余两支固定在有利角。表内门槛精确对应所用的投影上界及各自的扰动盒。上界的松弛量与第二个独立的交汇条件都可能提高实际需要的误差。这个计算给出了 $A_i$ 与报告所用 $g_i$ 坐标的最小必要扰动下界。将它换成截面、衰变率或极化不对称度的误差，需要指定可观测量集合及其拟合映射。

## 类空读数与单个 Dirac 层的有限转换

取动量转移 $q^2=-Q^2$。在忽略电弱破缺质量的规范基底中，把守恒规范电流交换振幅的横向传播子系数按树级电荷归一，定义 $A_i^{\mathrm{MOM}}(Q)$。对非阿贝尔基线采用 pinch technique 的横向两点函数，也可用背景场法的量子 Feynman 规范 $\xi_Q=1$ 实现相应的一圈约定。对电磁的直接例子，可取不同味带电轻子的弹性散射 $e^-\mu^-\to e^-\mu^-$，在给定 $t=-Q^2$ 取相同辐射包含约定下的微分截面。纯 QED 中，无混合的额外 Dirac 旁观场在一圈只改变光子真空极化，因而其系数可由这个截面的相对修正读出。完整 SM 中同一过程也含 $Z$ 交换、$\gamma Z$ 混合、顶角与盒图。电弱有效电荷可在指定的中性流和带电流振幅分解中拟合，完整可观测的是振幅导出的截面与衰变率。背景规范 Ward 恒等式与离壳两点函数的唯一性是不同条件，且一般 $\xi_Q$ 的背景场两点函数含量子规范参数。色支的定义在此是微扰的交换系数，实际提取需要有红外安全定义的强相互作用可观测量及其匹配。[Binger 与 Brodsky，§2.1、§4](https://arxiv.org/abs/hep-ph/0310322) · [Denner、Dittmaier 与 Weiglein](https://arxiv.org/abs/hep-ph/9406204) · [Papavassiliou](https://arxiv.org/abs/hep-ph/9410385) · [Hagiwara、Haidt、Kim 与 Matsumoto](https://arxiv.org/abs/hep-ph/9409380)

设 Dirac 质量 $m$ 来自规范不变质量项，两分量共质量且无 SM 费米子混合。惯例 $T_i$ 计入旁观表示的维数，一圈 $\delta b_i=4T_i/3$。写 $u=x(1-x)$，$\langle f\rangle=\int_0^1 6u f(x)\,dx$。将闭合费米子环的两个传播子用 Feynman 参数合并并移圈动量，横向系数中的带量纲分母为 $m^2-q^2u$。去掉 $1/\epsilon-\gamma_E+\log4\pi$，保留其有限对数，得到该场对逆耦合的贡献
$$
C_i(Q;\mu,m)=
\big[A_i^{\mathrm{MOM}}(Q)-A_i^{\overline{\mathrm{MS}},\,\mathrm{full}}(\mu)\big]_{\rm Dirac}
=\frac{T_i}{3\pi}\left\langle\log\frac{\mu^2}{m^2+uQ^2}\right\rangle .
$$
归一与符号也可由 $Q\gg m$ 时 $dA_i/d\log Q=-2T_i/(3\pi)$ 核对。零外动量匹配给 $A_i^{\overline{\mathrm{MS}},\,\mathrm{EFT}}-A_i^{\overline{\mathrm{MS}},\,\mathrm{full}}=C_i(0;\mu,m)=(T_i/(3\pi))\log(\mu^2/m^2)$。一圈在 $\mu=m$ 处这条匹配无有限常数。因而保留该 EFT 的零动量系数时，重场对类空读数的有限差是
$$
C_i(Q;\mu,m)-C_i(0;\mu,m)
=-\frac{T_i}{3\pi}F(Q^2/m^2),\qquad
F(y)=\langle\log(1+uy)\rangle.
$$
$0\le F(y)\le y/5$，因为 $\langle u\rangle=1/5$。因此重场的零动量匹配留下受 $Q^2/m^2$ 控制的误差。对 $Q\gtrsim m$ 用完整核。$C_i(Q;\mu,m)-C_i(Q_0;\mu,m)$ 给同一场对两个类空读数之差，也等于分别把两个读数转到全理论 $\overline{\mathrm{MS}}$ 并作一圈跑动所得的贡献。若在 $\mu=m$ 处分段解耦，设 $L(S)=\log\max(S^2,m^2)$、$D(S)=\langle\log[(m^2+uS^2)/\max(S^2,m^2)]\rangle$，则
$$
\Delta A_i^{\rm step}=-\frac{T_i}{3\pi}[L(Q)-L(Q_0)],\qquad
\Delta A_i^{\mathrm{MOM}}-\Delta A_i^{\rm step}
=-\frac{T_i}{3\pi}[D(Q)-D(Q_0)] .
$$
$D(S)$ 在 $S\ll m$ 趋于零，在 $S\gg m$ 趋于 $-5/3$。若两端深处阈值的两侧，动量减除相对于阶跃运行留下 $+5T_i/(9\pi)$ 的有限项。[Binger 与 Brodsky，式 (3)、(8)](https://arxiv.org/abs/hep-ph/0310322) · [Chetyrkin、Kniehl 与 Steinhauser，§2、式 (20) 及附录 A](https://arxiv.org/abs/hep-ph/9708255)

在 $Q=\mu=Q_0$ 固定同一个类空读数时，加入该 Dirac 场使全理论 $\overline{\mathrm{MS}}$ 的边界相对于同样读数下的 SM 单独提取移动
$$
\delta A_i^{\overline{\mathrm{MS}},\,\mathrm{full}}
=\frac{T_i}{3\pi}\langle\log(u+m^2/Q_0^2)\rangle .
$$
这里只列新场差，SM 自己的有限转换在同一约定下相消。$\langle\log u\rangle=12\int_0^1(x-x^2)\log x\,dx=-5/3$，且
$$
0\le\langle\log(u+m^2/Q_0^2)\rangle+5/3
\le6m^2/Q_0^2 .
$$
$L$ 的 $T=(3/10,1/2,0)$ 给 $w\cdot T=-22/5$。质量趋零时，固定该读数的全理论 $\overline{\mathrm{MS}}$ 边界的 $\delta J$ 趋于 $22/(9\pi)=0.778090833\ldots$。在 $0\le m\le18.4\,\mathrm{MeV}$ 内，1 TeV 处的有限核距离无质量值至多 $2.032\times10^{-9}$，这是括号内的界。$5/3$ 在同一场的两个深类空读数之差中相消，在单端转换中保留。若改用零动量匹配且继续把已轻的场留在无该场的 EFT，$\log(Q_0^2/m^2)$ 发散，表示将低于阈值的匹配外推到了阈值以上。在同一个非零减除点的全理论中，该场已是活跃自由度，质量趋零的有限转换存在。反过来，若电磁读数真的固定在 Thomson 极限，额外电荷为一的 Dirac 分量从零动量到 1 TeV 会改变 $A_{\rm em}$ 达 $-2.13688356\ldots$（$m=18.4\,\mathrm{MeV}$），更小质量的固定阶对数继续增长。这是两种实际能标读数间的变化，足够大的对数需要跑动重求和。[Binger 与 Brodsky，式 (1)–(3)](https://arxiv.org/abs/hep-ph/0310322)

## 共同参考、绝对校准与全塔求和

共同参考关闭短线超荷和乐，保留同一味相位、$M_{\rm KK}$、三代净手征模和正手征层计数。用固定证书的
$$
G=\tfrac13\begin{pmatrix}4&1\\1&4\end{pmatrix},\quad h_{\rm mag}=\sqrt3/\pi,\quad
K_z(t)=\sum_{n\in\mathbb Z^2}e^{-tG[n+z]}
        \left(1+\frac{2}{e^{h_{\rm mag}t}-1}\right),\quad
z_r=\begin{pmatrix}1+r&-r\\-r&1+r\end{pmatrix}(x,y)^T,
$$
其中 $(Q,U,D,L,E)$ 的 $r=(1,4,-2,-3,-6)$。参考相位 $z_0=(x,y)$，其各层组成完整家族，$\sum_r T_i(r)=2$ 对三支相同。另两条线在同背景间直接抵消。谱零点的额外成对手征模按一层无质量 Dirac 场计入。令 $t=sM_{\rm KK}^2$，并记
$$
\Delta K_i(t)=\sum_r T_i(r)(K_{z_r}(t)-K_{z_0}(t)),\qquad
W(v)=\langle e^{-uv}\rangle .
$$
同一维数正规化与同一类空约定下，对逐层 Dirac 转换使用 Frullani 恒等式后，完整相对塔的转换为
$$
C_i^\chi(Q)-C_i^{\rm ref}(Q)=
\frac1{3\pi}\int_0^\infty \Delta K_i(t)W(tQ^2/M_{\rm KK}^2)\frac{dt}{t}.
$$
共同的减除尺度及逐场加上的相同常数在对应表示的相对热迹中消掉。Poisson 零频逐项抵消，$\Delta K_i(t)=O(t^{-2}e^{-c/t})$ 于 $t\downarrow0$。于 $t\to\infty$，$\Delta K_i$ 有界，并且由 $u\ge x/2$ 于 $0\le x\le1/2$ 及对称性得 $W(v)\le48/v^2$。因而对每个 $Q>0$，求和包括全格、所有磁层和恰为零的谱层。这个相对求和使用共同谱调节，固定了有限差。共同 UV 匹配和绝对逆耦合仍须另定。取两个尺度的差便得到运行，形式上也等于在 $Q_0$ 从类空边界减去该转换以取得相对 $\overline{\mathrm{MS}}$ 边界，再在 $Q$ 把对应端点的转换加回。在所有相关质量严格正时，$Q=0$ 时的相对转换与旧全行列式修正差一个负号。额外轻层在旧全行列式中给 $\log m_L^2$，而在两端均非零的类空运行中，其对数为 $\langle\log[(m_L^2+uQ_0^2)/(m_L^2+uQ^2)]\rangle$，因此质量趋零时得到 $\log(Q_0^2/Q^2)$。若把该塔无限延伸的绝对参数换算定义为单独两项，需先指定共同 UV 条件。[同源全谱与 Poisson 公式](ch39-source-clock-gauge-mismatch-light-mode.md#相对固有时行列式)

原有限固有时窗的一个自然端点约定是将上式的 $W(tQ^2/M_{\rm KK}^2)$ 换成 $\mathbf1_{t<(M_{\rm KK}/Q)^2}$。两尺度之差恰为原证书的共同固有时窗。两端点约定的差可用 $W-\mathbf1$ 直接积分，连单个无质量层也收敛。令 $x$ 服从密度 $6x(1-x)$，条件于 $x$ 取速率为 $u$ 的指数变量 $V$。于是 $W(v)=\mathbb P(V>v)$，且
$$
\mathbb E\log V=5/3-\gamma_E,\qquad
\int_0^\infty [W(v)-\mathbf1_{v<1}]\,\frac{dv}{v}=\mathbb E\log V.
$$
所以在固定同一个全理论参数时，无质量 $L$ 的端点转换给 $J_{\rm heat}-J_{\rm MOM}=(22/5)(5/3-\gamma_E)/(3\pi)=0.508615102\ldots$。这也说明两种有限方案为何会在单个端点留下不同常数。端点转换在运行时要同时作用于校准点和高能读数。

本报告用两种指定校准来量化边界。上表直接以表列数值作为类空读数的基准，因此边界预算须同时容纳方案转换和数据重拟合。也可在本报告的未破缺、质量忽略 SM 基线内先做显式有限转换，再假定加入塔后仍取同一类空读数。维数正规化下，$\mu=Q_0$ 的 pinch 两点函数给纯规范项 $-(67/9)C_A/(4\pi)$，由规范跑动系数和相应的 $67/33$ 常数相乘得到。三代 Weyl 费米子的共同质量零极限给 $(5/3)(4,4,4)/(4\pi)$。希格斯复双重态给 $(8/3)(1/10,1/6,0)/(4\pi)$，其中 $\int_0^1 3(1-2x)^2\log[x(1-x)]dx=-8/3$。故在这个约定下，SM 单独从表列 $\overline{\mathrm{MS}}$ 参数转入类空校准时
$$
\delta J_{\mathrm{SM}}=
\frac{-(67/9)w\cdot(0,2,3)+(8/3)w\cdot(1/10,1/6,0)}{4\pi}
=-\frac7{30\pi}.
$$
这将类空边际盒的投影余量增至约 $2.74186$。这种转换只计算该质量忽略基线的参数字典，完整低能数据需要破缺相下的有限转换和新场拟合。若校准直接用物理振幅及其误差，则以实际得到的 $J(Q_0)$ 代入。给定同一振幅与拉格朗日量，质量谱和减除约定已经固定一圈相对环差。固定能标上三支有效电荷相等是指定方案的判据。要检验某个 UV 理论的统一条件，还须在同一方案中换算该理论的高能匹配条件。[Papavassiliou，式 (4)](https://arxiv.org/abs/hep-ph/9410385) · [Binger 与 Brodsky，表 I、附录 A](https://arxiv.org/abs/hep-ph/0310322)

## 动量减除的统一上界与可校准尺度

设 $a=(M_{\rm KK}/Q)^2$，$b=(M_{\rm KK}/Q_0)^2$。对 $Q\ge Q_0$，
$$
W(t/b)-W(t/a)=\mathbb P(aV<t<bV).
$$
因此在 $J$ 投影后，类空运行是原固有时窗结果在随机共同子窗 $[aV,bV]$ 上的期望。共同参考逐点退出投影，因为 $c_r=w\cdot T(r)=(-9,67/10,22/5,-22/5,23/10)$ 的和为零。交换积分与期望由小 $t$ 的 Poisson 衰减和大 $t$ 的 $W(t/b)=O(t^{-2})$ 保证，绝对值包络同样可积。原证书的磁基态最轻层推导对任意窗给
$$
3\pi\Delta J([aV,bV])
\le C_*+\frac{22}{5}\log_+(bV),\qquad
C_*=\frac{23}{5}\log9+0.16+9(5.644)+18(0.16).
$$
具体地，最轻层只在 $t\ge1$ 积分，空窗的贡献是零，故原 $\log b$ 在这里变成 $\log_+(bV)$。其余三项均为证书已给出的任意子窗包络。$Q$ 与 $Q_0$ 必须共用同一个 $V$，以保留原共同窗关系。由于 $f_V(v)=\langle u e^{-uv}\rangle\le1/5$，
$$
\mathbb E\log_+(bV)
=\log b+5/3-\gamma_E+\int_0^{1/b}[-\log(bv)]f_V(v)\,dv
\le\log b+5/3-\gamma_E+\frac1{5b}.
$$
期望本身随 $b$ 单调，代入 $b_{\max}=10^{28}$ 即得 $B_{\rm MOM}=37.392424775131\ldots$。这把固定证书的局部输入推广到整座塔的类空一圈核，包含 $m_L=0$ 和所有有限 $Q\ge Q_0$。它也给出一个直接的验收条件。若实际匹配得 $J(Q_0)<-37.39243$，在本一圈塔与规范读数约定下即有全域排除。[原任意子窗包络](ch39-global-finite-energy-dirac-threshold-window.md#磁激发在任意有限子窗的包络)

若改在较低的共同类空动量 $Q_*\le1\,\mathrm{TeV}$ 固定同一个 $J$，沿质量忽略 SM 基线 $J$ 无跑动。照样取 $b_{\max}=(10^{17}\,\mathrm{GeV}/Q_*)^2$，并沿用较大的 1 TeV 尾界 $1/(5\cdot10^{28})$。新的统一上界为
$$
B_{\rm MOM}(Q_*)=B_{\rm MOM}(1\,\mathrm{TeV})
+\frac{2(22/5)}{3\pi}\log\frac{1\,\mathrm{TeV}}{Q_*}.
$$
在 $Q_*=91.1880\,\mathrm{GeV}$ 的假设类空校准，得到 $B_{\rm MOM}(Q_*)<39.62851$。使用表列边际盒，$Q_*>57.44224\,\mathrm{GeV}$ 足以保留严格投影余量。这里的 $Q_*$ 是类空动量的模，实际 $Z$ 极点是类时读数，而且忽略 SM 质量的基线在电弱尺度附近仍是本计算的模型假设。

## 轻带电态对低能输入的直接影响

上述条件式排除以共同类空校准为输入。对物理低能拟合，电弱破缺后的质量与顶角已能改变原始读数。取刚才的无混合、共质量矢量型 $(1,2)_{-1/2}$ 例子，两个手征的中性分量都以 $g/(2c_W)$ 耦合 $Z$。在树级，加入的中性通道部分宽度为
$$
\Gamma(Z\to N\bar N)=\frac{G_F M_Z^3}{6\sqrt2\pi}
(1+2z)\sqrt{1-4z},\qquad z=m_N^2/M_Z^2.
$$
当原行列式见证要求 $m_L<18.4\,\mathrm{MeV}$ 且该树级谱适用时，此宽度约 $0.33177\,\mathrm{GeV}$，树级质量因子距一小于 $10^{-13}$。这一个通道相当于 LEP 原组合总宽度 $2.4952\pm0.0023\,\mathrm{GeV}$ 的约 $13.3\%$。若中性粒子不可见，可与同一组合给出的不可见宽度 $0.4990\pm0.0015\,\mathrm{GeV}$ 直接比较新增部分的量级。这个检验明确依赖树级、无混合和电弱顶角的假设。真实约束须纳入带电伴侣、辐射修正和所有相关观测的联合拟合。共同校准的排除仍是这座单塔的一圈条件结果，原章四问仍开放。[LEP/SLD 原组合，摘要与表 7.1](https://arxiv.org/abs/hep-ex/0509008)

## 复算

在本目录运行

~~~sh
python3 -B ch39-relative-dirac-boundary-scheme.py
~~~

脚本以 Python 标准库和 192 位单线程 Arb 核对固定输入摘要、精确投影与 Feynman 参数矩，使用有向区间复核上界、单调根和 Dirac 端点常数。全环面覆盖由全塔积分与共同窗期望的推导给出。 [复算程序](ch39-relative-dirac-boundary-scheme.py)
