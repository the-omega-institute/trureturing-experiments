# 首零点标定后的 256 枚留出零点有有限有理排除证书

固定首零点绕数 $(905759,-726773)$、由首零点及 1 TeV 中心值标定的共同 $M_{\rm KK}$、周期自旋及预注册的一圈尖阈值处方。设 $R=\max_i A_i-\min_i A_i$，$A_i=4\pi/g_i^2$。对按重数编号的每个 $n=2,\ldots,257$，遍历整个闭能窗 $\mu\in[4.9,5.1]\times10^{13}\,\mathrm{GeV}$，有 $R>4.2953$。在同一冻结质量标尺上，将 1 TeV 边界独立扰动至论文给出的整个边际盒后，仍有 **$R>4.2285$**。两种输入下，极小值都在第 160 枚和窗上端取得。所有计算都包括阈下完整的非普适正谱。[固定预注册](https://github.com/the-omega-institute/trureturing-experiments/blob/329c56380159f188c324930c5fd6e1e2b2c92264/experiments/ch39-omega-research/replay/ch39-first-zero-winding-holdout-design.md) · [公开计分 279102972](https://github.com/the-omega-institute/trureturing-experiments/blob/27910297215c74dc243528c5c6d6a79da0f8caeb/experiments/ch39-omega-research/replay/ch39-first-zero-winding-holdout-score.md)

| 1 TeV 边界 | 对整个编号集和闭能窗的实际最小值包围 |
| --- | --- |
| 中心值 | $[4.295307257287762161232590,\ 4.295307257287762161232610]$ |
| 整个边际盒，$M_{\rm KK}$ 按中心值冻结 | $[4.228522740606321892719013,\ 4.228522740606321892719033]$ |

## 零点身份和有理输入

第 $n$ 个输入是 $[a_n,a_n+3]/2^{128}$。整数 $a_n$ 在配套脚本中按编号逐项给出。脚本核对 257 个盒互不相交且位于 $(0,3855/8)$，并对每行恰为 ASCII 文本 $a_n$、一个空格、$a_n+3$ 和一个 LF 的表核对 SHA-256。[标准库验证器](ch39-first-zero-holdout-finite-arithmetic.py)

公开计分程序以 192 位 Arb 认证每个盒两端的 Hardy $Z$ 异号，并认证截至 $3855/8$ 的全临界带累计零点数为 257，计入重数。连续性给每个开盒至少一枚临界线零点。总计数与互斥盒数相等，故每盒正好一枚单重零点，且序号正好为 $1,\ldots,257$。有理验证器以 257 个封闭高度盒为假设。零点存在、临界线及编号由公开 FLINT replay 提供外部证据。本次实际重放该证据，得到同样的计分摘要及构造高度盒所需的整数端点。[固定 FLINT 程序](https://github.com/the-omega-institute/trureturing-experiments/blob/27910297215c74dc243528c5c6d6a79da0f8caeb/experiments/ch39-omega-research/replay/ch39-first-zero-winding-holdout-score.py) · [FLINT 3.6.0 计重接口](https://github.com/flintlib/flint/blob/v3.6.0/doc/source/acb_dirichlet.rst#L730)

## 壳钟及初等函数的有限包围

壳钟用 $\theta_d=\arccos(1-d/1734)$ 和 $\nu=(\theta_{724}-\theta_{244},\theta_{804}-\theta_{244})/(2\pi)$。正高度 $\gamma$ 的两钟是 $(x,y)=\gamma\nu\bmod\mathbb Z^2$ 的 $[0,1)$ 代表元。整数绕数允许先在未化模的高度上计算 $\gamma(905759\nu_1-726773\nu_2)$，再化到 $(-1/2,1/2)$ 得 $\eta$。它与先取 $x,y$ 的算法相差的只是整数圈。程序核对每次化模的整盒都落在一个分支的内部。先合成绕数频率可保留同一纵坐标在两项之间的抵消。[原壳双钟](https://github.com/the-omega-institute/trureturing-experiments/blob/27910297215c74dc243528c5c6d6a79da0f8caeb/experiments/ch39-omega-research/replay/ch39-real-zero-clock-flat-twists-three-chiral-modes.md#原始频率与全局扭转)

每个基本区间运算都向外取整到 $2^{-240}$。对乘法取四个端点积的极值。对不含零的区间先反转倒数端点再乘。平方跨零时以下界零封住。平方根分别用整数平方根求两个端点在放大 $2^{480}$ 后的向下整数根，上端再加一格。这些整数比较与以下有限和给出全部动力学运算所需的误差界。

- **角与 $\pi$。** 半角恒等式给 $\theta_d=2\arctan\sqrt{d/(3468-d)}$，三个开方后的参数都小于 $3/5$。对 $0\le u\le3/5$ 取 $\sum_{k=0}^{159}(-1)^k u^{2k+1}/(2k+1)$，交错余项落在 $[0,u^{321}/321]$。用同一有限和包围 Machin 恒等式 $\pi=16\arctan(1/5)-4\arctan(1/239)$。两次正切倍角给 $\tan(4\arctan(1/5))=120/119$，减去 $\arctan(1/239)$ 后正切为一，且差角在 $(0,\pi/2)$ 内。
- **对数。** 对每个端点把正数写成 $2^j v$，其中 $1\le v\le2$。令 $z=(v-1)/(v+1)$，补上 $j\log 2$。对 $\log v$ 取 $2\sum_{k=0}^{95} z^{2k+1}/(2k+1)$，余项在 $[0,2z^{193}/(193(1-z^2))]$。界由 $0\le z\le1/3$ 和几何尾得到。以 $v=2$ 包围 $\log 2$，再用对数单调性合并两端。
- **指数。** 核对待求指数 $s$ 在 $[0,32]$，对 $u=s/32$ 取 $\sum_{k=0}^{79}u^k/k!$。从第 80 项开始，其相邻项之比至多 $1/81$，故余项在 $[0,2u^{80}/80!]$。连续平方五次包围 $\exp s$。

## 首枚标定与逐盒正谱覆盖

标定使用 $g_c=(0.467453,0.63811,1.0583)$、$\mu_0=10^3\,\mathrm{GeV}$ 和 $b=(41/10,-19/6,-7)$。记 $D_{ij}^0=4\pi(g_i^{-2}-g_j^{-2})$，$b_{ij}=b_i-b_j$。一个 Dirac 轻子双重态贡献 $(2/5,2/3,0)$。令 $W$ 为两对的尖阈值对数之和，消去跑动参数得到 $b_{23}D_{12}-b_{12}D_{23}=b_{23}D_{12}^0-b_{12}D_{23}^0+44W/(15\pi)$。因此两对等质量的标定式为
$$
W_*=-\frac{15\pi}{44}(b_{23}D_{12}^0-b_{12}D_{23}^0),\qquad
t_*=\frac{2\pi D_{23}^0-2W_*/3}{b_{23}},\qquad
m_*^2=\mu_0^2\exp(2t_*-W_*),\qquad
M_{\rm KK}^2=\frac{m_*^2}{(10/3)\eta_1^2}.
$$
程序验证 $W_*>0$、$m_*>\mu_0$、$t_*$ 在闭能窗对应对数区间的内部，以及标定共同逆耦合为正。计算得到 $m_*\in[18248.61223636,18248.61223637]\,\mathrm{GeV}$，$M_{\rm KK}\in[19361073085431475.375719,19361073085431475.375722]\,\mathrm{GeV}$。留出设计修改了原秩五模型的平坦角。两条新增线带相反曲率、相同平坦部分，并由原满秩线补偿行列式。[秩五标定推导 b4268aef](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md#四维阈值需要多少双重态) · [原秩五程序 b4268aef](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py) · [首零点无迹联络](https://github.com/the-omega-institute/trureturing-experiments/blob/27910297215c74dc243528c5c6d6a79da0f8caeb/experiments/ch39-omega-research/replay/ch39-first-zero-traceless-flat-completion.md)

设 $d=x-y$。对每个表示沿用整数荷 $q=6Y$ 与味符号 $\epsilon$。原短线的合成角是 $\epsilon(x,y)+qd(1,-1)$。两条新增短线的合成角同为 $\epsilon(3d+\eta,-3d+\eta)+qd(1,-1)$。反转磁曲率交换横向手征，保留正质量的一次 Dirac 计数，故新增短线每个相同层算两对。对 $L$ 有 $(q,\epsilon)=(-3,1)$，其新增角准确化为 $(\eta,\eta)$。将每个坐标独立化到 $(-1/2,1/2)$，得到居中的 $p,r$。原短线和新增短线的 $m^2/M_{\rm KK}^2$ 都是 $5(p+r)^2/6+(p-r)^2/2$。长线有效角等谱于 $(x,y+1/2)$，其居中层的归一化平方质量为 $2(p-r/2)^2+r^2/6$，全家族逐层给共同 $\Delta b=(8/3,8/3,8/3)$。满秩线的正谱吸收平坦补偿后也逐层给共同增量，共同项在逆耦合差和极差中抵消。已计入基准的三个手征零模按原设计计一次。[表示迹与格谱](https://github.com/the-omega-institute/trureturing-experiments/blob/27910297215c74dc243528c5c6d6a79da0f8caeb/experiments/ch39-omega-research/replay/ch39-hypercharge-from-native-short-flavor-line.md#两枚实际零点的首-landau-层以下谱) · [预注册后计分的正谱覆盖](https://github.com/the-omega-institute/trureturing-experiments/blob/27910297215c74dc243528c5c6d6a79da0f8caeb/experiments/ch39-omega-research/replay/ch39-first-zero-winding-holdout-score.md#正谱覆盖)

非居中动量至少有一坐标的绝对值超过 $1/2$。短线逆 Gram 的最小本征值为 1，长线 Gram 的迹为 8，故两类未枚举动量的归一化平方质量分别大于 $1/4$ 和 $1/32$。正磁激发的共同下界为 $\sqrt3/\pi$。程序证实
$$
\frac{(5.1\times10^{13}\,\mathrm{GeV})^2}{M_{\rm KK}^2}<6.94\times10^{-6}<1/32<\sqrt3/\pi.
$$
因此只须逐盒比较原短线与新增短线各六组居中表示及一组长线家族，共 13 个平方质量区间。验证确认所有候选都高于 1 TeV。首枚与第 160 枚各有恰好两条等质量新增 $L$ 落在 1 TeV 与窗下端之间。其余候选均高于窗上端。留出集中最轻的窗上方候选是第 227 枚新增 $L$，质量在 $[72213556017527.08,72213556017527.09]\,\mathrm{GeV}$ 内。

## 闭窗极差及整个 1 TeV 盒

写 $t=\log(\mu/\mu_0)$。所有留出样本在窗内都没有阈值切点，每对 $D_{ij}(t)=A_i(t)-A_j(t)$ 皆为仿射函数。两端直接用
$$
D_{ij}(t)=D_{ij}^0-\frac{b_{ij}t+(\beta_i-\beta_j)w(t)}{2\pi}
$$
作区间比较。在第 160 枚，$\beta=2(2/5,2/3,0)$ 且 $w(t)=t-\tfrac12\log(m_{160}^2/\mu_0^2)$。其他 255 枚的 $\beta,w$ 都为零。对整个独立盒 $g_i\in[g_{c,i}-h_i,g_{c,i}+h_i]$，$h=(0.000027,0.00003,0.0030)$，程序在两个端点都认证 $D_{12}<0<D_{13}$ 且 $D_{23}>0$。仿射性把严格符号传至整个闭窗，故 $A_2>A_1>A_3$ 且 $R=D_{23}$。其斜率在第 160 枚为 $-(31/6)/(2\pi)$，其余为 $-(23/6)/(2\pi)$。于是所有闭窗极小值都在 $\mu_h=5.1\times10^{13}\,\mathrm{GeV}$ 取得。[固定 1 TeV 边界 c93ba236](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-relative-dirac-boundary-scheme.md#消尺度方向与边界误差) · [同提交输入数值](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-spacelike-vacuum-polarization-dirac-thresholds.md#标准模型消尺度投影) · [Antusch、Hinze、Saad 表 2](https://arxiv.org/html/2510.01312v2#Sx1.T2)

固定质量标尺时，$D_{23}$ 对盒输入唯一的依赖是 $4\pi(g_2^{-2}-g_3^{-2})$，随 $g_2$ 严格下降，随 $g_3$ 严格上升，且与 $g_1$ 无关。因此整个盒的最小极差在 $g_2=0.63814$、$g_3=1.0553$ 及任意盒内 $g_1$ 取得。对第 160 枚，直接代入
$$
4\pi(g_2^{-2}-g_3^{-2})
-\frac{(23/6)\log(\mu_h/\mu_0)+(4/3)\log(\mu_h/m_{160})}{2\pi}.
$$
另外 255 枚在中心值的最小值共同落入 $[4.599716087966555061881982,4.599716087966555061881983]$。盒边界对所有样本的移动量相同。程序也直接比较第 160 枚的极小值上界和其余各枚的下界，两种输入下均得到唯一的极小编号。

结论只量化指定的 256 枚留出零点、闭能窗和尖阈值一圈模型。误差盒是 1 TeV 边际数值给出的独立扰动域，首零点标尺保持按中心值标定。原书 §33.9 中同一主联络的规范阈值与电弱尺度、相互作用格点手征三代、汤川与重子选择定则、洛伦兹引力与暗能量四问皆开放。[原书 §33.9](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)

## 复算

在本目录运行。第一条只使用 Python 标准库和内置的高度端点。加上 `--rows` 可输出逐枚极小值。第二种入口从公开计分 JSONL 导入相同的高度盒，忽略原计分的钟、质量和极差数据。用 Python-FLINT 0.9.0 和 FLINT 3.6.0 运行上游计分程序。

```sh
python3 -I -S -B ch39-first-zero-holdout-finite-arithmetic.py
```

```sh
set -o pipefail
python3 -B ch39-first-zero-winding-holdout-score.py |
  python3 -I -S -B ch39-first-zero-holdout-finite-arithmetic.py --scored-jsonl -
```

内置高度表和导入表的 SHA-256 均为 `2e1a2d4c123f7c0684fbe0a47931fa02d4d7e6ca2fc6b58f0852b0ec4783c58e`。公开计分程序实际重放的留出行 SHA-256 为 `2bc3de1d97511318605c16095e53c0de3631455ffb9e887bb66b4fc9ff693318`，计分为排除 256、交汇 0、未决 0。标准库重放输出 `excluded: 256`、`height_boxes_checked: 257`，极小编号为 160。中心界比原计分的包围更窄，归因于先合成绕数频率后传播同一个高度区间。[固定计分结果和行摘要](https://github.com/the-omega-institute/trureturing-experiments/blob/27910297215c74dc243528c5c6d6a79da0f8caeb/experiments/ch39-omega-research/replay/ch39-first-zero-winding-holdout-score.md#逐样本复算)
