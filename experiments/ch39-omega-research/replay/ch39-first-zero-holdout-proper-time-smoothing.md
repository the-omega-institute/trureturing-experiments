# 首零点重标定后，有限固有时仍排除 256 枚留出零点交汇

按公开尖阈值计分的原路由，用第一枚零点重新标定共同塔单位 $M_{\rm KK}$，再固定它计算第 2 至第 257 枚正零点。对首零点认证盒内**每个**全谱交点所给出的塔单位，以及闭窗内**每个**能量 $\mu\in[4.9,5.1]\times10^{13}\,\mathrm{GeV}$，三支逆耦合极差均严格大于 **4.29195**。计数为排除 256、交汇 0、未决 0。每个允许的标尺都给出同一个唯一最优编号 **160**，其极小值在能窗上端取得，并统一包围于 $[4.291952867702384846225154982528,\;4.291952867702384846225154982530]$。公开尖阈值计分的极小值约为 $4.2953072573$，也在第 160 枚与上端点取得。本次是该公开计分之后的独立处方比较。[固定尖阈值计分 279102972](https://github.com/the-omega-institute/trureturing-experiments/blob/27910297215c74dc243528c5c6d6a79da0f8caeb/experiments/ch39-omega-research/replay/ch39-first-zero-winding-holdout-score.md)

## 固定谱与边界

取周期自旋、曲率 $(u,v,w,u,-u)$ 和 $1\,\mathrm{TeV}$ 中心值 $g=(0.467453,0.63811,1.0583)$。设 $\mu_0=10^3\,\mathrm{GeV}$、$A_i^0=4\pi/g_i^2$，标准模型斜率 $b=(41/10,-19/6,-7)$。三代净手征零模已在基线内计一次。复算按原计分程序对 257 个互斥的二进有理高度盒检查 Hardy $Z$ 的端点异号，再检查截至 $3855/8$ 的全临界带计重恰为 257。故每盒恰有一枚单重零点，编号按高度排列。第一盒另在原首零点认证护栏内缩至分母 $2^{240}$，检查精细护栏的异号。这个有限编号论证直接使用全带计数。[固定计分源码](https://github.com/the-omega-institute/trureturing-experiments/blob/27910297215c74dc243528c5c6d6a79da0f8caeb/experiments/ch39-omega-research/replay/ch39-first-zero-winding-holdout-score.py) · [首零点原护栏](https://github.com/the-omega-institute/trureturing-experiments/blob/27910297215c74dc243528c5c6d6a79da0f8caeb/experiments/ch39-omega-research/replay/ch39-first-zero-traceless-flat-completion.md#零点编号和有限整数搜索) · [1 TeV 边界 c93ba236](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-spacelike-vacuum-polarization-dirac-thresholds.md) · [实验输入表 2](https://arxiv.org/html/2510.01312v2#Sx1.T2)

令 $\theta_d=\arccos(1-d/1734)$，用 $\gamma(\theta_{724}-\theta_{244},\theta_{804}-\theta_{244})/(2\pi)$ 的 $[0,1)^2$ 代表元作 $(x,y)$。直接采用 279102972 计分的有符号绕数 $(905759,-726773)$。取 $\eta$ 为 $905759x-726773y$ 的 $(-1/2,1/2)$ 代表元，令 $d=x-y$。对 $Q,U,D,L,E,N$，$(q,\epsilon)=(6Y,\text{味符号})$ 依次为 $(1,1),(-4,-1),(2,-1),(-3,1),(6,-1),(0,-1)$，$N$ 为可选中性场。原短线角是 $(\epsilon x+qd,\epsilon y-qd)$。两条新增线曲率相反，各自读出同一个角

$$
\bigl(c+\epsilon\eta,-c+\epsilon\eta\bigr),\qquad c=(3\epsilon+q)d .
$$

首零点的无迹联络构造用整体反号的整数对。格等距 $(a,b)\mapsto(-b,-a)$ 把新增线角送到上述角的 $\eta\mapsto-\eta$ 版本。满秩线的平坦补偿由磁平移吸收。因此源构造的首零点标定盒也适用于计分所用符号。长线角在各表示上等谱于 $(x,y+1/2)$，半周来自磁接边。长线和满秩线每层的五带荷表示给出相同的三支总增量 $\sum_r b_i^{\rm D}(r)=8/3$，故它们的全部固有时积分在耦合差中逐层抵消。[秩五源模型 b4268aef](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [源模型复算](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py) · [原计分的路由和谱](https://github.com/the-omega-institute/trureturing-experiments/blob/27910297215c74dc243528c5c6d6a79da0f8caeb/experiments/ch39-omega-research/replay/ch39-first-zero-winding-holdout-score.md#正谱覆盖)

## 完整热积分的上下界

对一个四维 Dirac 层，记 $T_i$ 为包含旁观群维数的 Dynkin 指标，$b_i^{\rm D}=4T_i/3$。有限窗的单层权重和一圈方程为

$$
\begin{aligned}
W(m,\mu)&=\tfrac12\bigl[E_1(m^2/\mu^2)-E_1(m^2/\mu_0^2)\bigr],&
E_1(z)&=\int_z^\infty e^{-r}\,\frac{dr}{r},\\
A_i(\mu)&=A_i^0-\frac{b_i\log(\mu/\mu_0)+\sum_j b_i^{\rm D}(j)W(m_j,\mu)}{2\pi}.
\end{aligned}
$$

磁基态的每个正质量动量在每条线计一个 Dirac 对。两条新增线同质量，合计两对。一个弱双重态的双重性已经计入表示迹。每条秩二线的正 Landau 层每级有两份单内手征重数，四维 Dirac 正谱由这一个内手征块配对计数。原短线的归一化平方质量为 $G_u[a,b]=5(a+b)^2/6+(a-b)^2/2$，长线的是 $G_v[a,b]=2(a-b/2)^2+b^2/6$，其中 $(a,b)$ 为实角加整数动量。磁步长均至少为 $\sqrt3/\pi>1/2$。[Dirac 热谱与有限匹配](ch39-global-finite-energy-dirac-threshold-window.md#精确热谱和投影) · [磁边界和重数](https://github.com/the-omega-institute/trureturing-experiments/blob/27910297215c74dc243528c5c6d6a79da0f8caeb/experiments/ch39-omega-research/replay/ch39-first-zero-traceless-flat-completion.md#磁边界手征和全谱隙)

对每个场和线先把两坐标独立化到 $(-1/2,1/2)$，然后分别枚举平移 $[-1,1]^2$（短线）及 $[-3,3]^2$（长线）。中心动量的平方质量分别至多 $5/6$ 和 $7/6$。由 $G_u\succeq I$、$G_v\succeq I/8$，搜索外至少为 $9/4$ 和 $49/32$。保留每个平方质量下界不超过最小上界的格点，所以所有真实最近格点都被保留。对搜索内未保留者逐项验证谱隙，搜索外用上述解析界。留出集在所有未保留动量上共用 $\lambda=m^2/M_{\rm KK}^2>1/32$，也覆盖正磁激发和满秩线全部正谱。首零点去掉两条新增轻 $L$ 后，对带荷场改用 $\lambda>3/100$，包含长线及满秩线。

取 $\tau=sM_{\rm KK}^2$，$a=(M_{\rm KK}/\mu)^2$。首零点盒和整个留出闭窗都满足 $a>80000$。把所有平移取中心代表元后，每个一维高斯和在 $\tau=1$ 小于 $1+\sqrt{32\pi}<12$。四条秩二线的横向磁因子各小于 $1+2/(e^{1/2}-1)<5$。满秩线至多有三个轨道基态与四份自旋，两个磁振子给总界 $12/(1-e^{-1/2})^2<80$。故每表示的热迹在 $\tau=1$ 小于 $4\cdot144\cdot5+80<3000$。对任何省略谱隙 $\lambda>g$，设 $a_0=80000$，则

$$
K_{\rm tail}(a)<3000e^{-g(a_0-1)},\qquad
S_{\rm tail}=\int_a^{(M_{\rm KK}/\mu_0)^2}K_{\rm tail}(\tau)\frac{d\tau}{\tau}
<\frac{3000e^{-g(a_0-1)}}{g a_0}.
$$

指数包络由每个省略本征值在 $\tau\ge1$ 的衰减直接求和得到。积分界把上端扩至无穷，并用 $1/\tau\le1/a_0$。留出集后两界分别小于 $10^{-1081}$ 和 $10^{-1085}$。逐场完整积分下界为所有保留层的 $\sum 2W$，上界再加 $S_{\rm tail}$，含长线保留层和满秩正谱余项。计算保留层时，$W$ 随 $\mu$ 增、随 $m$ 减，两个方向均取区间端点，并保留 $E_1(m^2/\mu_0^2)$。当 $z>100$ 时使用 $0<E_1(z)<e^{-z}/z$。同一热迹包络也控制 $\partial_{\log\mu}W=e^{-m^2/\mu^2}$ 的余谱，并在闭盒上保证连续性和逐项求导所需的收敛。[原全谱包络](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md#完整塔的有理相位盒)

## 首零点的共同标尺

写 $t=\log(\mu/\mu_0)$、$D_{ij}=A_i-A_j$、$b_{ij}=b_i-b_j$，取

$$
J=b_{23}D_{12}-b_{12}D_{23},\qquad F=D_{23}+\tfrac5{44}J,\qquad
W_*=-\tfrac{15\pi}{44}J(\mu_0),\qquad
t_*=\frac{2\pi D_{23}(\mu_0)-2W_*/3}{b_{23}}.
$$

变换 $(D_{12},D_{23})\mapsto(F,J)$ 可逆。第一枚的两条新增 $L$ 都有 $m=\rho_1M_{\rm KK}$，$\rho_1=\sqrt{10/3}|\eta_1|$，单条 $b^{\rm D}=(2/5,2/3,0)$。它们对 $J$ 的总贡献是 $(44/(15\pi))\,2W(m,\mu)$，在 $F$ 中恰好消去。余谱对单支逆耦合的绝对贡献至多 $h_A=2S_{\rm tail}/(3\pi)$，因五带荷表示的 $\sum_r T_i(r)=2$。所以 $J$ 和 $F$ 的余量分别至多 $h_J=2(b_{12}+b_{23})h_A$ 及 $h_F=2h_A+5h_J/44$。

在源认证盒 $|t-t_*|\le10^{-8}$、$M_{\rm KK}\in[1.450,1.451]\times10^{16}\,\mathrm{GeV}$，$F$ 的主项是 $-b_{23}(t-t_*)/(2\pi)$，两张 $t$ 面严格异号。完整 $J$ 在低 $M_{\rm KK}$ 面大于 $0.00094867$，在高面小于 $-0.00033871$。Poincaré–Miranda 定理给出至少一个内部共同零。任一共同零满足 $|t-t_*|\le 2\pi h_F/b_{23}<10^{-1040}$。用 $\mu_*=\mu_0e^{t_*}$ 和 $|\partial_t(2W)|\le2$，任一共同零的轻质量都满足

$$
\left|2W(m,\mu_*)-W_*\right|
\le \frac{15\pi}{44}h_J+2\frac{2\pi h_F}{b_{23}}.
$$

在 $[13000,14000]\,\mathrm{GeV}$ 上对随 $m$ 严格递减的左侧有符号残差二分。每个切点用区间比较，按右式允许的误差带保留所有可能质量。除以同一个首零点 $\rho_1$，得到源盒内**所有**共同零共享的区间

$$
M_{\rm KK}/\mathrm{GeV}\in
[14507368254298072.801307537840873416429387519340,\,
 14507368254298072.801307537840873416429387519341].
$$

轻 $L$ 质量约 $13673.7946638925553\,\mathrm{GeV}$，交汇能量约 $5.001786321893156\times10^{13}\,\mathrm{GeV}$，共同逆耦合约 $38.6661787906110$ 为正。留出集对整段标尺区间做认证，选取任一个源盒内共同零即可冻结其中的实际标尺。[首零点源认证盒与方程](https://github.com/the-omega-institute/trureturing-experiments/blob/27910297215c74dc243528c5c6d6a79da0f8caeb/experiments/ch39-omega-research/replay/ch39-first-zero-traceless-flat-completion.md#一圈两方程与有限固有时余量)

## 闭窗极差与尖阈值窗外层

对每个编号和整个能量、标尺乘积盒，区间运算给出 $D_{12}<-1.69774$、$D_{13}>2.54793$、$D_{23}>0$，且 $\partial_tD_{23}<-0.61009$。因此 $A_2>A_1>A_3$，极差就是 $D_{23}$，在每个标尺上于 $\mu=5.1\times10^{13}\,\mathrm{GeV}$ 唯一取到窗口极小值。逐序号比较上端点的区间，三个最小下界如下。第 160 枚的上界低于第二小的下界，且相差超过 $0.2888$。

| 编号 | 闭窗极小值下界 | 闭窗极小值上界 |
| --- | ---: | ---: |
| 160 | 4.291952867702384846225154982528 | 4.291952867702384846225154982530 |
| 227 | 4.580786603952686628709057982005 | 4.580786603952686628709057982006 |
| 121 | 4.598526275719542007003151349013 | 4.598526275719542007003151349014 |

下表列出原尖阈值窗外且上端点单层 $W\ge10^{-6}$ 的全部带荷候选。原窗外判定使用原尖阈值标尺。第 227 枚即使按重标定的标尺仍在窗外，两条 $L$ 的合计使该枚的 $D_{23}$ 降约 $0.01893$。第 121 枚的两条新增 $L$ 也给出可见权重。第 200 枚长线层的权重计入完整热积分，且对每支逆耦合给出同一位移。表中权重阈值只用于展示，积分保留全部最近格点及其统一余谱界。

| 编号 | 层 | 平滑标尺下质量（GeV，约） | 上端点单层 $W$（约） |
| --- | --- | ---: | ---: |
| 227 | 新增 $L$，2 对 | $5.4110051\times10^{13}$ | $0.0892031$ |
| 121 | 新增 $L$，2 对 | $9.0077710\times10^{13}$ | $0.00560686$ |
| 200 | 长线家族，各表示 1 对 | $1.5817786\times10^{14}$ | $0.00000315148$ |

上述量词限于命名的 256 枚零点、指定的闭能窗和首零点认证盒、固定 1 TeV 中心值及周期自旋的一圈连续模型。原书 §33.9 的主联络阈值与电弱标定、格点外尔三代、汤川和重子选择定则、洛伦兹引力与暗能量四问均开放。[原书四问](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)

## 复算

在本目录用 Python、python-flint 0.9.0 和 FLINT 3.6.0 运行。程序检查依赖文件的 SHA-256，使用 320 位 Arb 和一个线程。输出依次为元数据、标定、256 条逐编号记录和汇总。字段名以 `_ticks` 结尾的数值以 $10^{30}$ 为分母，零点高度端点按单独列明的二进分母解释。每条留出记录含每个候选的质量、动量、重数、尖阈值位置、单层积分权重、逐场完整积分界和极小值界。按编号拼接 `type=holdout` 的原始输出行，每行保留 LF，实跑所得 SHA-256 为 `db236a4170c65888aa85d3ddbff0e5f48f0a1b128a90b66e9d8468879c50c08c`。[复算程序](ch39-first-zero-holdout-proper-time-smoothing.py)

~~~sh
python3 -B ch39-first-zero-holdout-proper-time-smoothing.py
~~~
