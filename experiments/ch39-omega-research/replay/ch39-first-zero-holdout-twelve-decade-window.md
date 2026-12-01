# 固定首零点标定后的十二个数量级能窗

在周期自旋、未破缺标准模型的一圈尖阈值模型下，固定首枚零点标定所得的绕数、质量标尺和 $1\,\mathrm{TeV}$ 中心输入。对按重数编号的第 2 至第 257 枚正黎曼零点，在闭窗 $10^3\le\mu/\mathrm{GeV}\le10^{15}$ 内，三支逆耦合极差的全局极小值满足

$$
\min_{2\le n\le257}\ \min_{10^3\le\mu/\mathrm{GeV}\le10^{15}}
(\max_i A_i-\min_i A_i)
\in[3.188186195888748567682510,\ 3.188186195888748567682923].
$$

唯一极小值出现在第 **160** 枚的两条新增 $L$ 层开启之后，且 $A_2>A_1=A_3$。能量向外包围为

$$
\mu/\mathrm{GeV}\in
[196015939215169.279372053391,\ 196015939215169.279372078938].
$$

原预注册闭窗是 $[4.9,5.1]\times10^{13}\,\mathrm{GeV}$。原评分同样排除 256 枚，在第 160 枚的原窗上端点取得极小值，包围为 $[4.295307257287762161232394,4.295307257287762161232806]$。十二个数量级的窗是在评分后扩展的，使用原来的全部 256 个样本，因而属于事后分析。预注册预测和评分以各自的固定提交为准。[设计 329c5638](https://github.com/the-omega-institute/trureturing-experiments/blob/329c56380159f188c324930c5fd6e1e2b2c92264/experiments/ch39-omega-research/replay/ch39-first-zero-winding-holdout-design.md) · [评分 27910297](https://github.com/the-omega-institute/trureturing-experiments/blob/27910297215c74dc243528c5c6d6a79da0f8caeb/experiments/ch39-omega-research/replay/ch39-first-zero-winding-holdout-score.md)

## 标定和序号

令 $\mu_0=10^3\,\mathrm{GeV}$，$A_i^0=4\pi/g_i^2$，$g=(0.467453,0.63811,1.0583)$。记 $D^0_{ij}=A_i^0-A_j^0$，$b=(41/10,-19/6,-7)$，$b_{ij}=b_i-b_j$。原秩五扩展给出两对等质量 Dirac 双重态的标定方程。用预注册的同平坦部分、反磁曲率两线，以及补偿行列式的满秩线，得到

$$
\begin{aligned}
W_* &= -\frac{15\pi}{44}(b_{23}D_{12}^0-b_{12}D_{23}^0), &
t_* &= \frac{2\pi D_{23}^0-2W_*/3}{b_{23}},\\
m_* &= \mu_0 e^{t_*-W_*/2}, &
M_{\rm KK} &= \frac{m_*}{\sqrt{10/3}\,|\eta_1|}.
\end{aligned}
$$

此处 $\theta_d=\arccos(1-d/1734)$，$x,y$ 分别取 $\gamma(\theta_{724}-\theta_{244})/(2\pi),\gamma(\theta_{804}-\theta_{244})/(2\pi)$ 模一到 $[0,1)$ 的值，$\eta$ 是 $905759x-726773y$ 模一到 $(-1/2,1/2)$ 的值。复算重新验证首枚在原标定窗里仅上述两对开启，且共同逆耦合为正。使用全区间传播，得 $m_*/\mathrm{GeV}\in[18248.61223636,18248.61223637]$，$M_{\rm KK}/\mathrm{GeV}\in[19361073085431475.375701,19361073085431475.375740]$。[秩五扩展 b4268aef](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [扩展复算 b4268aef](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py) · [中心输入 c93ba236](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-spacelike-vacuum-polarization-dirac-thresholds.md) · [首枚的无迹联络](ch39-first-zero-traceless-flat-completion.md)

沿用原序号证明。257 个分母为 $2^{128}$ 的高度盒严格分离，且完全位于 $0<\gamma<3855/8$。逐盒计算两端 Hardy $Z$ 严格异号。全临界带在截高的累计计重为 257，故每盒恰含一个简单的临界线零点，按高度排序即得序号。宽窗重放逐个重验这两项证据，并核对按序拼接的整数端点摘要 `2e1a2d4c123f7c0684fbe0a47931fa02d4d7e6ca2fc6b58f0852b0ec4783c58e`。各相位传播覆盖整个高度盒，区间运算同时认证各模一分支。[原评分复算 27910297](https://github.com/the-omega-institute/trureturing-experiments/blob/27910297215c74dc243528c5c6d6a79da0f8caeb/experiments/ch39-omega-research/replay/ch39-first-zero-winding-holdout-score.py)

## 完整阈值账本

令 $d=x-y$。对 $(Q,U,D,L,E,N)=(Q,u^c,d^c,L,e^c,N^c)$，使用 $q=6Y=(1,-4,2,-3,6,0)$ 及味符号 $\epsilon=(+,-,-,+,-,-)$。中性 $N$ 对三项规范迹均为零，谱账本将其列出。原短线 $u$ 的角为 $(\epsilon x+qd,\epsilon y-qd)$。两条新增短线的角相同，为 $(c+e,-c+e)$，其中 $c=(3\epsilon+q)d, e=\epsilon\eta$。长线 $v$ 的超荷角色平凡，各表示的角等谱于 $(x,1/2+y)$。将每个角减去整数动量后记结果为 $(a,b)$，短、长线磁基态的归一化平方质量分别为

$$
E_u=\frac56(a+b)^2+\frac12(a-b)^2,\qquad
E_v=2(a-b/2)^2+\frac16 b^2,\qquad
E=m^2/M_{\rm KK}^2.
$$

短线的逆 Gram 矩阵 $\succeq I$。长线的周期 Gram 矩阵迹为 8，故其逆 Gram $\succeq I/8$。中心化到 $(-1/2,1/2)^2$ 后，任一非中心整数动量至少有一坐标的绝对值大于 $1/2$，遗漏的短、长线格点分别满足 $E\ge1/4$ 和 $E\ge1/32$，质量均高于窗上端。全部正磁激发，包括满秩线 $w$ 的全部正谱，满足 $E\ge\sqrt3/\pi$。宽窗上端满足

$$
(10^{15}\,\mathrm{GeV}/M_{\rm KK})^2
\le 0.002667725568616955509889 < 1/32 < \sqrt3/\pi.
$$

短、长线仅需检查各表示的中心动量。所有中心候选质量都严格高于 $\mu_0$，并以互不交叠的包围与窗上端比较，精确同质量的组在比较前合并。满秩线的平坦补偿可由磁平移吸收。它的三重手征零模已在低能标准模型基准中计入。[短长线及磁隙](ch39-hypercharge-from-native-short-flavor-line.md#两枚实际零点的首-landau-层以下谱) · [满秩线和行列式补偿](ch39-first-zero-traceless-flat-completion.md#联络行列式与作用)

每条秩二线的横向磁丛次数绝对值为一。在每个磁基态扇区，合成角与整数动量之差非零时，每个表示给一个四维 Dirac 对，弱、色分量的数目计入表示迹。磁曲率反号交换横向极化，两条新增线的同一表示每层计两对。短线 $(a,b)\mapsto(-b,-a)$ 将 $u/Q$ 的角送到 $u/D$，保持整数格与 $E_u$。新增线 $E,N$ 的 $e$ 均为 $-\eta$，$c$ 分别为 $3d,-3d$，故交换坐标便给出等谱。在任一精确同质量组内先相加 $\Delta b=(4/3)T$，再加一次以该质量为起点的跑动项。原扩展在其共振点讨论了另一种普适配对 $D+L$。这里的已标定平坦角下，复算认证列出的同质量组之间的所有质量严格分离。[原扩展的配对及其条件](ch39-three-chiral-vectorlike-resonance-extension.md#线共轭和原三代)

| 窗内阈值 | 按样本计数 | 每个阈值的 Dirac 对 | 精确 $\Delta b$ |
| --- | ---: | --- | --- |
| 两条新增线的 $L$ | 20 | $2L$ | $(4/5,4/3,0)$ |
| 两条新增线的 $E+N$ | 3 | $2E+2N$ | $(8/5,0,0)$ |
| 两条新增线的 $D$ | 1 | $2D$ | $(8/15,0,4/3)$ |
| 两条新增线的 $Q$ | 1 | $2Q$ | $(4/15,4,8/3)$ |
| 两条新增线的 $U$ | 2 | $2U$ | $(32/15,0,4/3)$ |
| $u/Q+D$ | 1 | $Q+D$ | $(2/5,2,2)$ |
| $u/E$ | 1 | $E$ | $(4/5,0,0)$ |
| $u/L$ | 1 | $L$ | $(2/5,2/3,0)$ |
| $u/N$ | 1 | $N$ | $(0,0,0)$ |
| $u/U$ | 1 | $U$ | $(16/15,0,2/3)$ |
| $v$ 的完整家族 | 4 | 各表示一对 | $(8/3,8/3,8/3)$ |

224 枚没有窗内阈值，28 枚有一个，4 枚有两个，共 36 个阈值位置。按表中的完整场表计 90 个 Dirac 对，其中带规范荷的有 79 对。$u/Q+D$ 在第 138 枚同时开启，新增 $E+N$ 在第 54、223、250 枚同时开启。第 14、62、199、200 枚的 $v$ 阈值使三个 $A_i$ 各移相同的量，对所有 $A_i-A_j$ 恰好抵消。第 33 枚的 $u/N$ 阈值的各项增量皆为零。这五个谱阈值都保留在证书中。逐级取 $\Delta b_i-\Delta b_j$ 后再评价对数项即可得到精确的抵消。

## 闭窗极小值与唯一分支

以 $t=\log(\mu/\mu_0)$，令 $\tau_a=\log(m_a/\mu_0)$。每个连续区间由相邻质量阈值或窗端点界定，三项 $A_i$ 都是仿射函数，且在阈值处连续。对已按阈值归并的场，公式为

$$
2\pi(A_i-A_j)=2\pi D_{ij}^0-(b_i-b_j)t
-\sum_a(\Delta b_{i,a}-\Delta b_{j,a})[t-\tau_a]_+.
$$

在每个区间两端验证三对差的严格符号。异号的一对有且只有一个内根，由仿射方程直接求出并认证严格位于段内。同号的一对全段无根。加入全部内根以后，相邻顶点之间的三个 $A_i$ 次序固定，$R=\max_i A_i-\min_i A_i$ 为仿射函数。因此逐样本比较窗端点、阈值和成对根处的 $R$ 给出闭窗极小值。跨样本或样本内的第二个顶点若要并列，必有其 $R$ 的下界不高于最优上界。若有最优平段，则它的两个端点也必须并列。这给出一套同时检验最优值、序号和能量唯一性的有限判据。

实际证书覆盖 292 个阈值分段和 1,060 个顶点。其中有 256 个 $A_1=A_2$ 内根、256 个 $A_1=A_3$ 内根，全部 $A_2-A_3$ 在全窗严格为正。由其余 255 枚取得的最小下界来自第 227 枚，为 $3.467874406707087831240280$。第 160 枚的 $A_1=A_3$ 顶点是该枚唯一与全局最优上界相容的顶点。

第 160 枚在宽窗中只有两条新增 $L$ 开启。设 $\tau=\log(m_{160}/\mu_0)$，其中 $m_{160}=M_{\rm KK}\sqrt{10/3}\,|\eta_{160}|$。交点在 $(\tau,\log(10^{12}))$ 内，可精确写为

$$
t_c=\frac{2\pi D_{13}^0+(4/5)\tau}{119/10},\qquad
\mu_c=\mu_0e^{t_c},\qquad
R_c=D_{23}^0-\frac{(23/6)t_c+(4/3)(t_c-\tau)}{2\pi}.
$$

在这一个阈值分段内，左侧的顺序是 $A_2>A_1>A_3$，极差为 $A_2-A_3$，对 $t$ 的斜率为 $-31/(12\pi)$。右侧的顺序是 $A_2>A_3>A_1$，极差为 $A_2-A_1$，斜率为 $101/(30\pi)$。这是同一对最小支交换次序形成的严格极小值。用原高度盒和独立的有理外舍算术也得到上述序号、分支和相容区间，极差包围为 $[3.188186195888748567682650,3.188186195888748567682682]$，能量包围为 $[196015939215169.279372065568,196015939215169.279372066761]\,\mathrm{GeV}$。下节的复算输出 Arb 包围。

结论量化范围是已指定的 256 枚正零点、整个闭能窗、中心输入和固定标定的一圈尖阈值模型。原书四问继续保持开放，包括从同一主联络推出规范阈值闭合、晶格外尔谱与三代、汤川与重子选择定则，以及洛伦兹引力与绝对尺度。[《量子计算的几何直觉》§33.9 四问](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [《Omega 统一》四问总账](https://github.com/the-omega-institute/trureturing-books/blob/main/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#sec-ch15)

## 复算

在 `replay` 目录运行。脚本直接复用已评分的编号与谱程序，校验输入文件的 SHA-256。使用 python-flint 0.9.0、FLINT 3.6.0、单线程 192 位 Arb。默认只输出汇总。加 `--rows` 后，先输出 256 条 JSON Lines 证书，再输出同一汇总。逐条记录包括零点高度盒和 Hardy 符号、全部 11 组中心质量及重数、阈值位置和精确 $\Delta b$、分段各对符号和根、顶点及极小值的外舍包围。[复算程序](ch39-first-zero-holdout-twelve-decade-window.py)

```sh
python3 -B ch39-first-zero-holdout-twelve-decade-window.py --rows
```

按序拼接 256 条 `type=holdout` 的原始 UTF-8 行，每行保留一个 LF，SHA-256 为 `7b5cfe66301c57398ece279848c4f1af871b8f691e313ad2bbce062c1f4641c9`。本次重跑还逐行对照原评分，核实了相同的留出序号、高度盒和 Hardy 符号，以及原评分摘要 `2bc3de1d97511318605c16095e53c0de3631455ffb9e887bb66b4fc9ff693318`。
