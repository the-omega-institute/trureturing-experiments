# 五步四环面的十条短曲率与共同半周和乐

在固定体积的平坦五步四环面上，十条指定的带号单位磁线可由六个紧致 $U(1)$ 产生。经典等权平方和在五步参考形状有唯一全局极小值 $30$。十条中性自由 Dirac 塔的一圈势，在该参考形状把二十个核角同时选到半周。共同最低集是连通的九维环面陪集。单独对这组场的共同平移作用取商，得到五维环面。以下给出整格、作用归一化和两套复算。 [单线势差与全角界][one-line] · [径向消元][radial] · [算术背景][omega]

## 整曲率和形状能量

取标记周期格 $L=\mathbb Z^5/\mathbb Z(1,1,1,1,1)$，$d_t$ 是第 $t$ 个标准向量的像。令 $b_i=e_i-e_5$（$1\le i\le4$），其中 $e_i$ 读出第 $i$ 个坐标，于是 $b_i(d_j)=\delta_{ij}$、$b_i(d_5)=-1$。参考周期 Gram 是 $G_0=I-J/5$，其对偶 Gram 是 $G_0^{-1}=I+J$，$J$ 为全一矩阵。这里把参考**体积比**归一为一。在单位周期坐标，$G_0$ 的体积是 $1/\sqrt5$。对其整体乘常数以改用绝对体积一时，应在能量中同时保留体积元。四维内部的积分平方范数在整体伸缩下不变。

用六个 $B_{ij}=b_i\wedge b_j$（$i<j\le4$）作为独立的第一 Chern 类。每个有相应的常曲率线丛。对 $T=(i,j,k)$ 按 $i<j<k$ 取
$$
F_T=(e_i-e_k)\wedge(e_j-e_k)=b_i\wedge b_j-b_i\wedge b_k+b_j\wedge b_k,
\qquad b_5=0 .
$$
在六个 $B_{ij}$ 上展开所得整矩阵为 $Q$。$T=(i,j,5)$ 的六行恰为单位阵，每行系数和为一。连接的实曲率取 $2\pi B_{ij}$，带荷线的整数电荷取该行 $Q_{T,*}$，实曲率即 $2\pi F_T$。六个 $U(1)$ 足以生成全部十条线。在独立阿贝尔线丛和整数电荷实现中，六条独立曲率给出秩下界六。

$Q^\mathsf T Q$ 的对角元为三。两列对应的边若共用一个顶点，非对角元为相应三角形的带号乘积。两边不相交时为零。这些值逐项等于 $5\Lambda^2G_0$ 的二阶子式，故
$$
Q^\mathsf T Q=5\bigl(\Lambda^2(I+J)\bigr)^{-1}.
$$
记 $G$ 为变形后的周期 Gram，$g_{\rm rel}=G_0^{-1/2}GG_0^{-1/2}$，固定体积比一意味着 $\det g_{\rm rel}=1$。若二形式范数取 $\lVert F\rVert^2=F_{mn}F^{mn}/2$，则
$$
\sum_T\lVert F_T\rVert_G^2
=\operatorname{tr}\bigl(Q^\mathsf T Q\,\Lambda^2(G^{-1})\bigr)
=5 e_2(g_{\rm rel}^{-1}).
$$
设 $\lambda_a$ 为 $g_{\rm rel}^{-1}$ 的四个正特征值。六个 $\lambda_a\lambda_b$ 的乘积是 $\det(g_{\rm rel}^{-1})^3=1$，算术几何均值给出最小和六。等号强制全部特征值为一，因此在有标记的常度量形状中唯一极小为 $G=G_0$。令 $g_{\rm rel}=\exp(tH)$，其中 $H$ 实对称且无迹。若 $h_a$ 为 $H$ 的特征值，能量沿此路径为 $5\sum_{a<b}e^{-t(h_a+h_b)}$。首导数为零，二阶导数为 $5\sum_{a<b}(h_a+h_b)^2=10\operatorname{tr}H^2$。

## Maxwell 耦合和径向代价

取正能量密度 $\tfrac14\sum_{a,b}K_{ab}\mathcal F^a_{mn}\mathcal F^{b\,mn}$，$\mathcal F^a=2\pi B_a$。若所写的 $K$ 是八维作用中的逆耦合矩阵，电荷为无量纲整数，则 $K$ 的质量维数为四。准确实现上节平方和的选择为 $K=\kappa Q^\mathsf T Q$，$\kappa>0$。该矩阵正定。置 $M=1/R$，参考内度量为 $R^2G_0$。在固定形状和标记的径向路径上，二次曲率的 Jordan 内积分为
$$
E_J(G)=\frac{(2\pi)^2\kappa}{2\sqrt5}\,5e_2(g_{\rm rel}^{-1}).
$$
$R^4$ 的体积因子与 $R^{-4}$ 的平方范数因子相消。在五步参考形状处，固定正八维 Einstein–Hilbert 系数及四维 Einstein 单位，以 $M_0$ 为标尺，Weyl 因子给
$$
E_8= C M^8,\qquad C=\frac{60\pi^2}{\sqrt5}\frac{\kappa}{M_0^8}.
$$
常度量形状方向的这一项给 $E_8\operatorname{tr}H^2/3$ 的 Hessian。径向算子 $P=(D-4)(D-12)$、$D=\partial_{\log M}$ 则给 $PE_8=-16E_8$。总势在参考点若满足 $DV=0$，即有 $D^2V+48V=PV$，这部分按 $-16E_8$ 计入。绝对能量和对径向稳定性的贡献都依赖实际的 $\kappa$。该项的正形状刚度伴随严格负的径向消元项。 [同一 Einstein 截断和力方程][radial]

在十个线平方和这个对角权重族内，等权的唯一性还可由驻点推出。把三角形平面看成五坐标中的零和子空间，记其正交投影为 $\Pi_T$。每条线的参考平方范数为三，首变分为 $-3\operatorname{tr}(H\Pi_T)$。因此参考形状驻定要求 $\sum_T w_T\Pi_T$ 在四维零和空间是标量。$\Pi_T$ 的五坐标非对角元在边 $\{i,j\}\subset T$ 上为 $-1/3$，其余为零。于是每条边所含三角的权重和必须相等。用三角的补边作列时，方程的矩阵是 Petersen 图邻接矩阵 $N$。$N^2=2I-N+J$，且每行和为三。它可逆，行列式为 $48$，故所有 $w_T$ 相等。这里有九个独立相对权重条件。若作用具有保留这十条带号线的五步置换对称性，置换的传递性可在这个权重族内提供等权。否则取等权要直接指定 $K$ 或九个相对系数，且仍支付 $E_J(G_0)=60\pi^2\kappa/\sqrt5$。这里的唯一性适用于十条线的标量权重族。对任意对称六乘六动能矩阵，此论证只给上述一个明确实现。

## 核格、二十个整读数和连通性

对每个 $T=(i,j,k)$，两个补指标记为 $p<q$。在 $\mathbb Z^5/\mathbb Z(1,1,1,1,1)$ 中，与 $F_T$ 收缩为零等价于三个 $T$ 坐标相等。把这三个坐标同时减为零，就得到自由整格 $\mathbb Z d_p\oplus\mathbb Z d_q$。这是饱和核格。$F_T(d_i,d_j)=1$，所以磁商的绝对度数为一。其参考核 Gram 是 $\frac15\begin{psmallmatrix}4&-1\\-1&4\end{psmallmatrix}$，磁强度的无量纲平方为三。五步置换把这些核格与磁谱相互对应。方向反转交换可能的手征标记，完整复 Dirac 迹保留两手征。

六个基线丛各有四个平坦和乐角，按周计，合为 $h\in(\mathbb R/\mathbb Z)^{24}$。读线 $T$ 在 $d_p,d_q$ 上的变化由 $Q_{T,*}\otimes d_p,Q_{T,*}\otimes d_q$ 给出。可明确取一个核角色全零的共同基点。对基线 $B_{ij}$，在覆盖空间用实归一化势 $\tfrac12(x_i\,dx_j-x_j\,dx_i)$，格平移的相位常数取 $\chi_{ij}(n)=(-1)^{n_i n_j+n_j}$。其乘法律带因子 $(-1)^{B_{ij}(n,m)}$，恰补偿平移相位的乘积。由原点出发的直线路径的势积分为零，故环路的基点和乐为 $\chi_{ij}^\pm$（符号取逆值相同）。$d_5=(-1,-1,-1,-1)$ 时相位为 $+1$。每个读数用到的其他补周期均没有出现在相应 $B_{ij}$ 的指标中，也给 $+1$。因此同一个参考联络可把全部十个核角色的原点同时固定。

二十行按三角字典序、再按补指标升序排列，二十四列按边字典序、再按周期 $d_1,\ldots,d_4$ 排列。对于每个固定 $t$，余下四个点组成四面体，四条面行的交替和为零。五个关系的行支撑互不相交，给出秩至多十五。以下按给定次序取零始下标子式，其行列式为 $+1$。

~~~text
rows    1 2 0 3 6 5 8 4 7 12 9 14 11 16 10
columns 0 2 3 4 5 7 9 10 12 13 15 16 18 20 21
~~~

因此秩恰为十五，十五个非零 Smith 因子全为一。其余五个输出方向受整关系约束。特别地，$\ker A$ 是连通的九维环面。

零自旋的半周见证为 $h_{ij}(d_t)=1/2$ 当 $t\ne j$，其余为零。若补周期 $t\le4$，该读数恰由行系数和一给出半周。若补周期为 $d_5$，则每条基线取 $-3/2=1/2$（模整周），因此仍给半周。共同自旋是 $s\in\operatorname{Hom}(L,\{0,1/2\})$。每条基线减去同一个 $s$，因 $Q$ 各行之和为一，带荷线加回自旋后读到同一目标。复算测试枚举全部十六种自旋。

## 固定参考形状的一圈最低集

单线全角下界对任意非零磁度数成立。这里每个塔取一个对原标准模型荷中性的无体质量复 Dirac 分量。十条线各自的唯一核角色极小是 $(1/2,1/2)$，按周计的 Hessian 最小本征值严格大于 $0.0006595$，以各塔 $M^4$ 的乘积标架势为单位。参考形状的十塔和为各自最低值之和时，当且仅当所有二十个核角同时半周。设 $h_*$ 为上节的一个解，则
$$
\underset{h}{\arg\min}\ V_{\rm ten}(h)=h_*+\ker A,\qquad
\nabla_h^2 V_{\rm ten}(h_*)=A^\mathsf T\,\operatorname{diag}(H_T)\,A .
$$
此处 $H_T$ 是各塔的正角 Hessian，带相应的正整体势单位。共有十五个正曲率方向和九个精确平坦方向。每条塔的最低质量平方是 $M^2/2$，每内手征恰有两份最低态。物理 Wilson 模的质量还需 Wilson 动能矩阵。 [全角势、谱底和尾证书][one-line]

平移 $x\in L_\mathbb R/L$ 对六条线增加和乐 $(\iota_x B_a)_a$，整体符号随拉回约定。补周期在曲率核内，故读出矩阵消去这些增量。选 $B_{12}(x,d_2),B_{12}(x,d_1),B_{13}(x,d_1),B_{14}(x,d_1)$ 即直接读回 $(x_1,-x_2,-x_3,-x_4)$。平移是嵌入的四维子环面，取商后的相对角空间是连通五维环面。商适用于整个所考察作用一起平移的对称情形。把原模型的联络或物质剖面物理固定时，相对平移可改变其耦合，平移方向可能被抬升。

## 适用范围

- 此构造给出固定磁通、常平坦度量下的经典形状最小值，以及隔离十塔在参考形状的自由费米一圈角真空。全势形状首变分、形状与角的混合块和高阶量子修正需由实际完整作用计算。每条塔的局部四次曲率对数斜率为 $1/(320\sqrt5\pi^4)$，十条直接相加。有限四次耦合与其他反项需要匹配。在 Einstein 标架对数项有独立的径向贡献。 [单线局部系数][one-line]
- 原五塔规范交点仍受其自身常味通量、边界条件和物理窗口约束。新塔对标准模型中性时没有直接的一圈标准模型规范阈值。原五塔、两档标量与新扇区的耦合和合势仍需给定。完整真空比较、径向与引力场方程、绝对尺度及观测量仍是另外的方程。 [原五塔交点能差][original] · [低角带全能窗排除][window] · [Einstein 截断][radial]
- 整数子式、半周赋值和有理重放属于有限代数。它们适用于任意给定共同自旋，也无需零点编号。OMEGA 数学所引冻结 RH 给出临界线结论。有限双钟命中还需要具体零点区间证书或另有前提的分布定理。给原场挑出同一个实际编号、并从共同作用推出稳定真空和规范匹配，仍待证明。 [OMEGA 数学][omega] · [冻结 RH 记录][rh]

## 重放

在本目录或公开 ZIP 解包根目录执行下列命令。证书仅用 Python 标准库和精确整数、有理数。独立测试从五坐标直接取楔积，遍历全部自旋，扰动半周赋值并倍增整数角映射，还核对非参考形状的能量与不等权的一阶应力。全局形状不等式和固定形状的一圈角极小依据上面的解析证明。

~~~sh
python3 -B ch39-ten-short-curvatures.py
python3 -B -O ch39-ten-short-curvatures.py
python3 -B ch39-ten-short-curvatures-test.py
~~~

[one-line]: https://github.com/the-omega-institute/trureturing-experiments/blob/4be79c4a7b57e6589dad923893f87e4696713c17/experiments/ch39-omega-research/replay/ch39-neutral-short-line-half-character.md
[radial]: ch39-periodic-scalars-eh-three-powers.md
[window]: https://github.com/the-omega-institute/trureturing-experiments/commit/9ccb78954024199c7b4e956121781e8f6d2e4617
[original]: https://github.com/the-omega-institute/trureturing-experiments/commit/e80690f984a26b2be14feb30e8d17df1eae92b85
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
