# 固定首零点绕数与质量标尺的 256 枚留出结果

**支持预注册预测。** 按重数编号的第 2 至第 257 枚正零点中，排除 **256** 枚，认证交汇 **0** 枚，未决 **0** 枚。对每枚样本的整个闭能窗 $[4.9,5.1]\times10^{13}\,\mathrm{GeV}$，三支逆耦合的极差都有严格正下界。全体的实际极小值由第 **160** 枚在 $\mu=5.1\times10^{13}\,\mathrm{GeV}$ 唯一取得。其严谨包围为

$$
[4.295307257287762161232394,\;4.295307257287762161232806].
$$

左端是 256 个逐样本下界中的最小值，编号 160 无并列。右端低于其余 255 枚的任一下界，因此实际极小值的样本编号也无并列。[固定的预注册设计](https://github.com/the-omega-institute/trureturing-experiments/blob/329c56380159f188c324930c5fd6e1e2b2c92264/experiments/ch39-omega-research/replay/ch39-first-zero-winding-holdout-design.md)

## 固定输入与零点编号

预注册原文取自提交 `329c56380159f188c324930c5fd6e1e2b2c92264`。从固定提交下载的文件与本地副本逐字节相同。原文 SHA-256 为 `4e9123eb78e92c6357fb1cca9ec3090521b3e665b1a01dda09deaa119cc4b564`，Git blob SHA-1 为 `cb6bd756f120cda2e4b580381796fbd4b8a7be0c`。原秩五模型给出磁曲率、两条轻双重态的阈值公式与低能输入。预注册修改了平坦联络。新增两线曲率相反、平坦部分相同，并在原满秩线上补偿行列式。低能输入采用其 $1\,\mathrm{TeV}$ 中心值，也可在 `c93ba23686a3890d7ccfe5c81ff18b636f90c038` 的边界计算中核对。本次采用预注册的尖阈值处方。[扩展模型与复算](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [低能边界](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-spacelike-vacuum-polarization-dirac-thresholds.md) · [Antusch、Hinze、Saad，表 2](https://arxiv.org/html/2510.01312v2#Sx1.T2)

以批量 FLINT 零点近似选取分母为 $2^{128}$ 的高度盒。257 个盒严格分离，每盒两端的 Hardy $Z$ 严格异号，因而各含至少一枚临界线零点。FLINT 对 $0<\operatorname{Im}s\le3855/8$ 的全临界带累计计数恰为 257，计入重数。所有盒均落在该范围内，两条证据共同给出每盒唯一单重零点和按高度排序的序号。用整个高度盒传播
$$
\theta_d=\arccos(1-d/1734),\qquad
(x,y)=\frac{\gamma}{2\pi}(\theta_{724}-\theta_{244},\theta_{804}-\theta_{244})\pmod 1.
$$
两个钟取 $[0,1)$ 代表元，$\eta$ 取 $905759x-726773y$ 在 $(-1/2,1/2)$ 的代表元。复算逐盒检验三个模一操作的分支唯一性。[原双钟](ch39-real-zero-clock-flat-twists-three-chiral-modes.md#原始频率与全局扭转) · [FLINT 3.6.0 的计重接口](https://github.com/flintlib/flint/blob/v3.6.0/doc/source/acb_dirichlet.rst#L730)

设 $A_i^0=4\pi/g_i^2$，$g=(0.467453,0.63811,1.0583)$，$D^0_{ij}=A_i^0-A_j^0$，$b=(41/10,-19/6,-7)$，$b_{ij}=b_i-b_j$。两条等质量 Dirac 轻子双重态所需的总尖阈值对数为 $W_*=-15\pi(b_{23}D^0_{12}-b_{12}D^0_{23})/44$。令
$$
t_*=(2\pi D^0_{23}-2W_*/3)/b_{23},\qquad
m_*=10^3e^{t_*-W_*/2}\,\mathrm{GeV},\qquad
M_{\rm KK}=\frac{m_*}{\sqrt{10/3}\,\lVert\eta_1\rVert}.
$$
第一枚的 $\lVert\eta_1\rVert\simeq 5.16251166498709\times10^{-13}$，$m_*\simeq18248.612236362912\,\mathrm{GeV}$，$M_{\rm KK}\simeq1.9361073085431475\times10^{16}\,\mathrm{GeV}$。程序传播精确公式的 Arb 区间。这三项十进制数只供阅读。第一枚在窗中只有新增两条 $L$ 模开启，按标定公式在约 $5.001786321893156\times10^{13}\,\mathrm{GeV}$ 有共同逆耦合约 $38.66618$。留出运算共用该标尺、绕数、双钟处方、味符号与中心输入。[标定方程](ch39-three-chiral-vectorlike-resonance-extension.md#四维阈值需要多少双重态)

首零点的联络构造采用了整体反号的整数绕数。写新增线的有效角为 $(c+e,-c+e)$，其中 $c=(3\epsilon+q)(x-y)$、$e=\epsilon\eta$。整数格变换 $(s,t)\mapsto(-t,-s)$ 保持短线逆 Gram 矩阵，将这个角送到 $(c-e,-c-e)$。因此整体反号在每一表示上保持新增线的质量谱。原短线与长线的角固定，满秩线的行列式补偿可由磁平移吸收。下列计分直接采用预注册原符号。[首零点的无迹联络与正谱](ch39-first-zero-traceless-flat-completion.md)

## 正谱覆盖

每个表示用 $q=6Y$ 和原味符号 $\epsilon$。令 $d=x-y$。原短线的合成角是 $\epsilon(x,y)+qd(1,-1)$，两条新增短线都是 $\epsilon(3d+\eta,-3d+\eta)+qd(1,-1)$。按零平面接边，反转磁曲率交换横向手征，保留同一正质量和简并度。横向磁丛次数为 $\pm1$，每个非零磁基态动量在四维计一个 Dirac 对，故两条新增短线的同质量层计两对。对 $L$，$q=-3$ 且 $\epsilon=+1$，新增两线的合成角准确化为 $(\eta,\eta)$。短线格距 $a,b$ 的归一化平方质量为 $5(a+b)^2/6+(a-b)^2/2$。[表示、谱与 Dirac 对计数](ch39-hypercharge-from-native-short-flavor-line.md#商群表示与实际三重核)

长线的零周期格消去超荷和乐。其合成角等谱于 $(x,1/2+y)$，对应平方质量 $2(a-b/2)^2+b^2/6$。长线上每个层的五组带荷表示给公共 $\Delta b=(8/3,8/3,8/3)$。满秩线 $w$ 可用磁平移吸收平坦位移，包括保持总行列式平凡的补偿项。故 $w$ 的正谱也逐层给公共增量。共同平移在任意一对逆耦合差中准确消去。$w$ 的三个手征零模已计入标准模型基准。[共同层抵消](ch39-actual-zero-native-gauge-threshold-resonance-density.md#相对一圈读数) · [满秩线与三重核](ch39-real-zero-clock-flat-twists-three-chiral-modes.md#磁零平面与手征计数)

将每个合成角逐坐标化到 $(-1/2,1/2)$，枚举居中的格点。其余任一动量至少一坐标偏离半周。短线逆 Gram 矩阵 $\succeq I$，长线周期 Gram 的迹为 8，故长线逆 Gram $\succeq I/8$。因此漏枚举的自由动量平方质量除以 $M_{\rm KK}^2$ 至少为 $1/4$ 或 $1/32$。全部正磁激发的同单位下界为 $\sqrt3/\pi$，也覆盖 $w$ 的整个正谱。复算得到 $(5.1\times10^{13}\,\mathrm{GeV}/M_{\rm KK})^2<6.94\times10^{-6}<1/32$。每个已枚举候选均已认证为正且高于 $1\,\mathrm{TeV}$，并与闭窗两端比较。留出集中只有第 160 枚出现活跃新增层，恰为两条同质量 $L$，各约 $1.2150044\times10^{13}\,\mathrm{GeV}$，在下端点之前开启。留出集被排在上端点之外的候选质量中，最小者来自第 227 枚的新增 $L$，严格大于 $7.22\times10^{13}\,\mathrm{GeV}$。[倒格与磁激发下界](ch39-hypercharge-from-native-short-flavor-line.md#两枚实际零点的首-landau-层以下谱)

## 闭窗的全部根检查与极小值

在 $t=\log(\mu/10^3\,\mathrm{GeV})$ 上，尖阈值公式为
$$
A_i(t)=A_i^0-\frac{b_i t+\sum_a \Delta b_{i,a}[t-\log(m_a/10^3\,\mathrm{GeV})]_+}{2\pi}.
$$
每相邻阈值之间三支皆为仿射函数。极差 $R=\max_i A_i-\min_i A_i$ 的最小值必能在窗端点、窗内阈值或其中一对的交叉点取得。复算在每段的两端认证每对的符号，符号相反时求根并验证其严格落在该段内部。全部 256 枚均只有一个段，两端都满足 $D_{12}<0$、$D_{13}>0$、$D_{23}>0$。三个差在全窗没有根，且 $R=D_{23}$。除第 160 枚外，斜率为 $-(23/6)/(2\pi)$，这 255 枚在上端点达到同一个极小值，认证包围为 $[4.599716087966555061881982,4.599716087966555061881983]$。第 160 枚斜率为 $-(31/6)/(2\pi)$。记该枚每对的质量为 $m_{160}$，$\mu_h=5.1\times10^{13}\,\mathrm{GeV}$，则全局实际极小值的精确表达式为
$$
D_{23}^0-\frac{(23/6)\log(\mu_h/10^3\,\mathrm{GeV})+(4/3)\log(\mu_h/m_{160})}{2\pi},
\qquad
m_{160}=M_{\rm KK}\sqrt{10/3}\,\lVert\eta_{160}\rVert .
$$

结论以固定的第一枚零点几何和标尺为条件，适用范围为指定的 256 枚零点、闭窗以及尖阈值一圈模型。检验使用公开可知的零点高度。原书 §33.9 的主联络阈值闭合、晶格外尔谱与三代、汤川及重子选择定则、洛伦兹引力及绝对尺度四问仍开放。[原书四问](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)

## 逐样本复算

在本目录用 python-flint 0.9.0、FLINT 3.6.0 运行。程序采用单线程 192 位 Arb，检查输入文件的 SHA-256，并输出分母指数和向外取整的整数端点。标准输出为 JSON Lines，依次为元数据、标定、256 条留出记录和汇总。每条留出记录含高度盒与 Hardy 符号、双钟和绕数盒、候选质量与重数、阈值位置、每段根检查、闭窗极小值包围及判定。[固定输入及复算程序](ch39-first-zero-winding-holdout-score.py)

```sh
python3 -B ch39-first-zero-winding-holdout-score.py
```

按编号拼接 `type=holdout` 的原始 UTF-8 行，每行保留一个 LF，得 SHA-256 `2bc3de1d97511318605c16095e53c0de3631455ffb9e887bb66b4fc9ff693318`。汇总的 `global_minimum_ticks` 两端分母均为 $10^{24}$。
