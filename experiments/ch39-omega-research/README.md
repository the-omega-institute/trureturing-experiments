# 《量子计算的几何直觉》第 39 章统一问题研究记录

三自旋交换模型在指定的相干控制和相位标定下实现第 39 章的四元数点。五点 Gram 行列式为 $1/8$。反转两门顺序时，相对同一参考臂的正端口概率由 $1$ 变为 $1/2$。对径点在共同旋转对易子代数中保留两扇区读数，整块迹将它们平均为零。[模型、证明与精确复算](replay/ch39-three-spin-exchange/README.md)

双重守卫与六相位校准下，48 个射影类的最优分数为 $m_*=0.205942949254405\ldots$。秩三构造达到该值，整数证书和同一代数对偶覆盖全部分支。 [全局最优值复算](replay/native-quotient-exact-optimum-replay.py)。

严格最优参考态分为 120 对，首地址集合配合一次带符号局部读数可辨识全态。二值准入检验的最坏深度为十，共同第四门支持已配准记录的坐标消除。电荷一定向可用单态和三重态傅里叶读出相干回返。相对相位、标记保留和独立定向操作仍是实际 S 弧端口的条件。 [参考态辨识](replay/native-quotient-optimal-address-tomography.py) · [电荷一定向回返](replay/native-hopf-charge-one-orientation-return.py) · [稳定性证明](replay/native-quotient-optimal-stability-proof.txt) · [有向 Landau 读数](replay/native-quotient-oriented-landau-proof.txt)。

若右旋转轴可以在门平面内连续调节，四段在近恒等处实现标记右旋。追加闭合四段并调节绕行双角，可以在固定圆速下同时配平两只 Berger 钟。实际 S 弧仍需提供倾斜转轴和标记相干控制。 [四段右旋与全圆上界](replay/native-continuous-right-guard-chart-replay.py) · [双钟雅可比](replay/native-right-dual-clock-trim-replay.py) · [有向 Landau 读数的时钟容差](replay/s-arc-oriented-landau-clock-tolerance.txt)。

实际 S 弧与外半圆在共同平面速率下逐点匹配双钟，会产生至少 $\pi/15$ 的带符号终点角差。允许独立调速后，两只钟、带符号终点和端点纤维静止可以同时匹配。共同回返到初始标架后可拼接实际原生纯化相位控制。 [共同速率障碍](replay/s-arc-outer-dual-clock-obstruction-proof.txt) · [独立计时构造](replay/s-arc-independent-speed-dual-clock-proof.txt) · [原生拼接与站点回放](replay/s-arc-literal-purifier-splice-replay.py)。

标准 S 弧速率下的双钟轮廓有严格有理包围，且有限纤维峰值迫使两路速率比离开一。高度通过有界线性相互作用进入时，精确回返把相位限制为仿射延迟。仅给正 Cayley 副本时，固定容差的相干个体相位需四次方副本阶。 [有界双钟回放](replay/s-arc-bounded-independent-clock-replay.py) · [速率比下界](replay/s-arc-clock-speed-ratio-lower-bound.txt) · [谱作用量证明](replay/s-arc-spectral-exposure-rigidity-proof.txt) · [Cayley 副本证明](replay/s-arc-cayley-coherent-copy-budget-proof.txt)。

大纤维速率上限下，匹配双钟与带符号终点的最小平面速率比偏差具有尖锐常数。精确回返的谱作用量亏差为 $c/T$ 时，最坏相位误差趋于 $2\sin(\min(c,2\pi)/4)$。相干回返的 Cayley 程序给出与联合精度匹配的副本界。 [速率比常数](replay/s-arc-sharp-speed-ratio-cap-replay.py) · [谱作用量过渡](replay/s-arc-spectral-action-critical-window-proof.txt) · [相干程序精度](replay/s-arc-cayley-copy-precision-proof.txt)。

带标记驱动的两次脉冲和原生坐标半转精确实现平衡纯化相位。标量线反射交换左右乘子，使左乘相干选通可以复用。四维实端口的秩三相位误差和可读高度有限排程的阈下误差有尖锐公式。 [半转编译](replay/s-arc-native-balanced-mask-proof.txt) · [整数与有理数复算](replay/s-arc-native-balanced-mask-replay.py) · [实端口误差](replay/s-arc-native-real-port-sharp-error-proof.txt) · [有限排程](replay/s-arc-spectral-menu-exact-return-proof.txt)。

一个相干地址可生成全部四元数相位掩码。按实际守卫顺序重排空模相位，两路各用四次标记驱动，S 路的满四模作用量达到下界。共同增益漂移在 $1/T$ 尺度同时产生尖锐个体误差和 Landau 系数过渡。 [单地址编译](replay/s-arc-single-address-coherent-masks-proof.txt) · [实际守卫更新](replay/s-arc-centered-mask-clock-optimum-proof.txt) · [增益过渡](replay/s-arc-marked-gain-critical-window-proof.txt)。

用库中已核验的深度一空间 QRAM 查询，把占据纯化位异或进同一驱动位，精确实现三个四元数掩码。指定的 S 路中间更新在占据空间上已需 $2|h|$ 标记作用量。只有局域固定校准时，单地址实现半转恰需两次相干调用。 [空间查询编译](replay/s-arc-spatial-routing-purifier-mask-proof.txt) · [精确复算](replay/s-arc-spatial-routing-purifier-mask-replay.py) · [占据子空间下界](replay/s-arc-centered-active-action-lower-bound.txt)。

Hurwitz 壳自同构的本征相位精确分布在八次和十二次单位根。一个控制位的两块交换后，净回返相位共有 32 种。若要求整秩三支撑和固定乘积控制态回返，放宽模型的尖锐相位误差为 $2\sin(\pi/8)$。 [相位分类](replay/hurwitz-shell-exact-phase-menu-proof.txt) · [1152 个矩阵的整系数分解](replay/hurwitz-shell-exact-phase-menu-replay.py)。

对有限分支的 Hurwitz 壳，长为 ℓ 的置换环把相位扩展到八倍与十二倍 ℓ 次单位根。固定乘积参考与完整秩三支撑都回返时，尖锐最坏误差为 `2 sin(π/(4M))`。二次幂分支可用可逆有符号加法实现同一参考态的精确相位回返。门时长、相干索引和固定校准计入双钟静止余量。 [多分支证明](replay/hurwitz-shell-multibranch-phase-menu-proof.txt) · [网格复算](replay/hurwitz-shell-multibranch-phase-menu-replay.py) · [移位与时钟证明](replay/hurwitz-shell-signed-shift-clock-proof.txt) · [整数电路复算](replay/hurwitz-shell-signed-shift-clock-replay.py)。

相干 Cayley 端点消去可为有限相位目录制备保持标记的二进制指标。当相位网格比平均零点间隔细时，Montgomery 的受限频带估计给出 Cayley 查询数或谱直径积分的 Ω(T² log T) 下界。这个下界允许 o(1/log T) 的完整回返误差。 [指标制备与逆算](replay/hurwitz-shell-cayley-index-return-proof.txt) · [相干制备复算](replay/cayley-endpoint-elimination-replay.py) · [查询与暴露下界](replay/hurwitz-shell-cayley-grid-query-lower-bound.txt) · [网格与重数复算](replay/hurwitz-shell-cayley-grid-replay.py)。

在原生双侧 Hurwitz 门的双重守卫模型中，两路每步的完整重叠都等于 $1/2$。六相位最优分数位于 $[118901\sqrt3/10^6,103/500)$。有理密度覆盖全部 48 个射影类，给出左端可达值。整数证书排除右端，辅助重叠两分量各容许 $1/200000$ 守卫误差。 [有理密度与地址复算](replay/native-quotient-tensor-coherence-replay.py) · [整数证书复算](replay/native-quotient-guard-gap-replay.py) · [三参数子族区间复算](replay/native-quotient-three-parameter-replay.py)

本仓库保存贝伦德球壳、黎曼零点谱、算术舒尔枢轴、规范耦合阈值与质子选择定则的阶段性推导、反例和复算输入。各节列出模型假设、证明和对应的验证命令。研究中的物理模型与开放问题沿用原记录的证据分级。

对胜出的三维稳定子码，用四个子空间的正负谱可排除任何最优输入的非对角相干项，从而确定全部最优约化信号态。[三维码完整信号态的唯一性证明](replay/route-readout-certificates/query-notes/stabilizer-signal-uniqueness.md)

第 39 章统一问题的后续推导、反例和复算均在本公开实验目录维护。当前四问位于书的 §33.9。以下实验可单独阅读和重放。

在三层读数的连续 $SU(2)$ 模型中，$([0]\oplus[1])^{\otimes3}$ 的特征标允许四种实矩阵代数分解。一个含四元数块的例子用忠实实迹精确重现母点核，逐块对径读数为 $(1,-1,1,1)$。要求同一对径点逐块读数为零时，仅余 $M_8(\mathbb C)$。层子代数两两对易且生成全代数是另一组前提。 [特征标、反例与精确复算](replay/ch39-aggregate-trace.md)

三个相同二能级因子采用同一个有限四元数群时，对易子为 $\mathbb C\oplus M_2(\mathbb C)$ 恰对应二元八面体和二元二十面体两种情况。复算从旋转极点计数得到精确特征标平均。[有限对角门群](replay/ch39-finite-diagonal-gates.md)

三个复二能级因子的联合相位像只要有一个二十面体投影，目标对易子就要求三个投影组成一个图子群，并保持五阶旋转角。混用两种五阶角对应使对易子的复维数由 5 降为 2。 [二十面体投影分类与精确复算](replay/ch39-icosahedral-projective-gates.md)

三个复二能级因子的有限联合相位像给出目标对易子，当且仅当它在逐因子共轭下是八面体或二十面体的对角像。两种情形的中心投影秩均为 4。唯一额外的五维情形来自三个二面体投影，翻转同步，旋转满足指定的带符号关系。此时对易子有五个标量块。 [三个二能级因子的有限门群分类](replay/ch39-finite-three-doublet-gates.md)

在有限 $2\times4$ 模型中，若二能级投影为二十面体群且四能级投影不可约，联合对易子只能是 $\mathbb C$ 或 $\mathbb C\oplus\mathbb C$。二能级投影的核平凡时必取维数二。核非平凡时，由核在四能级空间上的对易子及其诱导的五阶转角决定维数。平衡母代数因此要求四能级投影可约。[证明与精确复算](replay/ch39-icosahedral-irreducible-four.md)

在有限 $2\times4$ 模型中，八面体二能级投影与不可约四能级投影的联合对易代数只有 $\mathbb C$、$\mathbb C\oplus\mathbb C$ 或 $\mathbb C^3$，对应中心秩分别为 $(8)$、$(2,6)$、$(2,3,3)$。四维自旋表示的图子群达到尖锐上界三维。平衡母代数因此要求四能级投影可约。[核分解、证明与精确复算](replay/ch39-octahedral-irreducible-four.md)

在有限 $2\times4$ 模型中，若二能级投影为四面体群且四能级投影不可约，联合对易子只有三个逐因子酉共轭类。单标量块的中心支撑秩为 8，两个标量块的中心支撑秩为 $(2,6)$ 或 $(4,4)$。平衡母代数 $\mathbb C\oplus M_2(\mathbb C)$ 因此要求四能级投影可约。[证明与精确复算](replay/ch39-tetrahedral-irreducible-four.md) · [独立特征标复算](replay/ch39-tetrahedral-irreducible-four-audit.py)

在有限 $2\times4$ 模型中，门按同一标签词成对复合。二能级投影为四面体、八面体或二十面体群时，四能级空间的四种可约分拆可由共同提升上的等价性、原标签下的旋转匹配和相对特征标分类。中心秩均为 $4$ 的平衡代数 $\mathbb C\oplus M_2(\mathbb C)$ 恰有两种情形。$2+1+1$ 中两条线的特征标相同且二维块的射影作用不匹配。$3+1$ 中二能级投影为八面体或二十面体群，且按不变线归一化后的三维块等价于原标签下的 Bloch 旋转表示。全局 Pell 交叉仍待判定。[可约分拆分类与精确复算](replay/ch39-platonic-reducible-four.md) · [三维块与不变线的证明及矩阵复算](replay/ch39-polyhedral-three-plus-one.md)

在有限 $2\times4$ 模型中，若二能级投影为非循环二面体群且四能级投影不可约，联合对易子排除平衡代数 $\mathbb C\oplus M_2(\mathbb C)$。对易子维数的尖锐上界在 $n=2,4$ 为 4，在其余 $n\geq2$ 为 3，其中 $D_n$ 的阶为 $2n$。四能级投影可约时，两个生成门已能在 $D_2$ 实现平衡代数，两个中心秩均为 4。[分类、反例与精确复算](replay/ch39-dihedral-irreducible-four.md)

在 $2\times4$ 分解的指定阶 24 非对角分支中，投影像在逐因子酉共轭下唯一，群为 $C_3\rtimes D_8$。标量子群为 $\{I,-I\}$ 的通常提升有四个共轭类，复算以旋转普通迹的平方和反射提升的平方加以区分。[非对角共同门](replay/ch39-nondiagonal-order24.md)

该阶 24 分支的四种提升都给出秩五完备母模型。五个点方向张成完整复对易子，外部候选检验只留下原点集。门的共同作用允许二维私有因子，旋转迹给出对三个二能级因子同时分解的障碍。[混合母模型及复算](replay/ch39-mixed-order24-mother/README.md)

在标定的 $A,B,S=(0,32,16)$ 切口，等权三标签的 trine Kraus 构造实现两个阶段各自的重置和配对载荷的指定 Choi 核（秩为 15）以及 $153/328$ 的单态回返。配对载荷的 Choi 矩阵与标定目标相差 39 项。 [精确构造及差额复算](replay/ch39-coherent-spectator-recoding/uniform-trine-kraus-lift.md)

在同一标定切口，R457 对两个编码列对作跨标签旋转并重解解码器 Gram 矩阵。该构造在保留两段重置和指定核的同时，使 Bell-3 输入块的平方误差较固定块下界降低超过 $3/500000$，使完整载荷平方误差较特定 R456 点降低超过 $19971/10^9$。完整三标签可行性仍待确定。 [精确构造与复算](replay/ch39-coherent-spectator-recoding/trine-cross-label-rotation.md)

R459 的第二对 Bell 输入修正使完整载荷平方残差较 R458 下降超过 $4648/10^7$，其中 Bell 输入 1、2 的两个有序块下降超过 $9255/10^9$。两端各有相同的 63 个差异项，并保持两段重置、配对 Choi 秩 15 和 $153/328$ 的单态回返。完整三标签目标仍待确定。 [端点构造与精确复算](replay/ch39-coherent-spectator-recoding/trine-second-bell-pair.md)

§39.12 的有理平面 CHSH 测量族若规定斜边上限 $C$，最佳平方读数在 Pell 递推斜边处逐级上升。上限 13 时，取等斜边仍为 5，距平方值 8 的差为 $4/25$。 [上限公式与整数枚举](replay/ch39-rational-chsh-cutoff.md)

在佩尔读出所用的四维复编码上，每组设置的两侧自旋读出与任意实效应测量之间，最坏总变差至少为 $1/2$。原生奇偶读出加一个公平符号达到该界，并在实密度矩阵上复现完整联合表。 [成对复态、尖锐界与精确复算](replay/ch39-pell-real-readout-obstruction.md)

同一四维复编码上，若只观测一个秩二锐效应的条件概率，共同预告的成功算子和该效应的拉回可由八个固定满秩探针精确标定。两个块混合和六个块内泡利扰动达到最少探针数。该设计在小概率误差下的算子范数稳定性为尖锐的平方根阶。 [最少探针证明与有理复算](replay/ch39-pell-eight-probe-qualification.md)

同一四维复编码上，若一个非恒定目标效应在所有满秩输入的条件读数都精确，则共同预告的成功概率必须与输入态无关。两输入及其中点上的条件偏差给出成功率差的上界，系数 4 由有理满秩构造取到。 [共同预告的中点检验与复算](replay/ch39-pell-common-herald-midpoint.md)

两侧读出若都来自一个实际四符号母测量，共同预告下的复编码积态探针给出尖锐的合并成功率上界 $(3+2\sqrt{2})/8$。允许预告随设置变换时，四组设置即使有相同的成功算符，也可得到完美条件读数。 [区域相容性、取等构造与复算](replay/ch39-pell-two-region-compatibility.md)

在同一四维复编码上，共同预告分支的四个固定尖锐边缘读出可用四个满秩制备认证。十六个精确条件概率迫使成功算符为标量，并确定整个编码上的理想边缘效应。任意两个满秩探针均不足，该四探针设计的算子范数稳定性为尖锐的平方根阶。 [四探针证明与精确复算](replay/ch39-pell-four-probe-certificate.md)

对三探针张成空间，若异侧两轴共享秩一支撑形式，且其中一轴的约化交叉块映射具有实秩二，则存在成功率为一的替代边缘效应。有理构造复现全部十二个条件概率，可由选定设置前的共同预告分支实现，且不存在联合母测量。不受此秩条件限制的三探针认证问题仍然开放。 [秩障碍证明与有理复算](replay/ch39-pell-three-probe-rival.md)

在同一复编码上，若设置抽取后只保留上游测量产生的经典记录，匹配探针的保留率与命中率满足尖锐的分段界。四分之一保留率可精确复现减半后的接受联合律，二分之一保留率的经典命中率至多 $(2+\sqrt{2})/4$。同一半保留率下，预先承诺的理想相干输运模型给出完美命中。 [保留率曲线、模型对照与精确复算](replay/ch39-pell-upstream-retention.md)

若同一可信输入面板和设置独立性在每次尝试都成立，条件化保留率界可直接给出允许提前停测的顺序检验。一个假设计数组说明如何计入成功、命中和制备误差。 [顺序检验与有理复算](replay/ch39-pell-retention-sequential-test.md)

在同一 Pell 面板中，以设置异或选择制备行并评分联合奇偶。半保留率下，双旗取交的局部响应得分至多 $(2+1/\sqrt{2})/3$。中央门若可用两侧设置，则可在符号仍由各侧独立报告时实现满分。 [尖锐边界、联合门对照与复算](replay/ch39-pell-parity-frontier.md)

若上游经典记录可先收到未来设置的经典泄漏，条件误拒界需要按预测整组设置的最优概率修正。两侧设置分别均匀时，其异或仍可泄漏。 [尖锐修正与精确复算](replay/ch39-pell-setting-leakage.md)

在同一 Pell 面板中，原配对得分的命中权重缺口控制等合并保留率下到双旗取交局部律的总变差。线性系数可在保留率 $3/4$ 取到。奇偶命中权重的比较系数可取 $2/3$，半保留率且奇偶满分时原配对得分的上界为 $(3+\sqrt{5})/8$，并可取到。 [缺口界、达界构造与精确复算](replay/ch39-pell-near-optimal-law.md)

固定种子 \((2,1)/\sqrt5\) 和共同保留率 \(1/2\)，附录 J.3 的两拍递归制备可有相同的单次成功与失败操作，却给出 \(611/640000\) 和 \(611/2560000\) 两种整批交付率。另一装置保留原整批交付率，改变失败后重试的种子消耗均值与方差。[装置构造与有理复算](replay/klein64-repeated-heralding/README.md)

附录 J.3 的记录链（列标每拍读出）里，落点概率与玻恩权重的次序关系已经证明：任意多个槽、任意保留率 $0<c<1$，只要 $w_i\ge w_k>0$，就有 $\pi_i/\pi_k\ge w_i/w_k$，等号只在 $w_i=w_k$ 时成立。于是 $\pi_i/w_i$ 随权重不减，前 $k$ 个最重的槽的落点概率之和不小于它们的玻恩权重之和，最重的槽多拿、最轻的槽少拿。证明把比较化成“最后一次打平之后谁先领先”，分两段用耦合与一条协方差不等式。更强的说法 $\pi_i/\pi_k\ge p_i/p_k$（$p$ 是第一次读出的概率）一般不成立：$73$ 个槽以上有书面证明，$62$ 到 $77$ 个槽另有第二位读者用精确区间算出的反例，所以 $62$ 个槽以上每个槽数都有反例；$3$ 到 $61$ 个槽不知道；$c^2\ge\tfrac12$ 时有一条替代的结论，前 $k$ 大之和不小于第一次读出的相应之和。三个以上的槽没有找到落点概率的封闭式。证明是书面推导；第二位读者把每一步从头重推，没有发现影响定理的错误，那条不成立的加强与替代结论是第二位读者给出的。归档的人重推了反例的机制，另写程序算了 $102$ 个槽的例子，相对差额 $-3.496952340\times10^{-5}$ 与第二位读者的两个程序相同。归档时按归档的布局重跑了十三次运行，末行都是 `RESULT: as stated`，最长的一个约七分钟；需要 `sympy` 与 `numpy`。[说明](replay/klein64-record-chain-landing.md) · [复核](replay/klein64-record-chain-landing-review.md) · [程序](replay/klein64-record-chain-landing/)

固定 Pell 种子 \((2,1)\) 和四个末端奇偶读数，在 J.5 保留门标签的模型中取 \(\eta=1/10\)，至多两拍的最大 CHSH 绝对值为 \(604588860/215166211\)，超过相干门词上限 \(14/5\)。[精确复算与适用范围](replay/ch39-folded-pell-positive-pinching.md)

同一模型在任意有限拍数下的绝对分数至多为 $14121/5000$。同一地址重复五拍给出超过 $28211/10000$ 的分数。
[全深度证明与精确复算](replay/ch39-folded-pell-all-depth.md)

同一固定读出下，给定强度 $\eta\ge467799/2500000$ 时的全深度尖锐上界为 $14/5$，由空门词取到，每个非空门词的绝对分数均严格低于该值，预先选定的共同混合也满足此上界。在 $46767/250000\le\eta\le3743/20000$ 内，绝对分数达到或超过 $14/5$ 的非空原生门词，其末三拍的保留行按时间顺序必为 `132` 或 `231`。一个十七拍原生门词在 $\eta=46767/250000$ 时满足 $674946/10^{12}<S-14/5<674947/10^{12}$。由连续性，有限门词可超越强度的上确界满足 $46767/250000<\eta_{\sup}\le467799/2500000$，且 $467799/2500000-\eta_{\sup}<129/2500000$。同一地址重复三拍的唯一内部交点满足 $183913/10^6<\eta_3<183914/10^6$，固定交错六拍门词的唯一内部交点满足 $185294383139/10^{12}<\eta_6<185294383140/10^{12}$。$\eta_{\sup}$ 的精确值仍待确定。[阈值夹逼证明与精确复算](replay/ch39-folded-pell-threshold.md)

同一模型的原生门词中，能保留带号 Bell 读出的行序列由一个最小的 16 状态自动机精确刻画。被拒绝的行序列给出 $|S|\le2$，全深度上确界化为紧可达集上的臂和最大值。[自动机、证明与精确复算](replay/ch39-folded-pell-native-language.md)

同一模型在近阈值区间内的正坐标回返点至少需要 26 拍。到 26 拍时只剩 17 个侧行和 9 个第三行的计数组合。一个通过该计数检验的固定前置行词在有限见证的一处交点降低分数。临界强度处的非空活动达到仍待确定。[回返结构、极限与精确复算](replay/ch39-folded-pell-periodic-attainment.md)

在闭保留率区间 $c\in[16257/20000,203233/250000]$ 上，正双坐标载荷的联合闭包纤维与固定强度闭包逐标签相等，深度尾也逐标签相等。适用标签为 $0,2,4,10$，逼近可保留给定的有限行后缀。对任意可容许的无限后缀，固定末端比值决定其极限分数。用末 $m$ 行的匹配引导轨道计算平方分数包络，误差至多为 $5(7/10)^m$。[逐标签闭包证明、分数包络与精确复算](replay/ch39-folded-pell-all-tags-closure.md)

在同一闭保留率区间内，固定保留率后，每个可容许的向后行序列剖面都有唯一的最优末端比值。若其最大平方分数至少为 \(196/25\)，则最优比值严格位于 \((1.00125,1.00193)\) 内。该窄区间对末三行为 \(132\) 或 \(231\) 的所有可容许剖面均成立。[曲率证明、最优比值与精确复算](replay/ch39-folded-pell-profile-curvature.md)

同一临界比较区间中，任何达界的非空原生门词在末三拍之前须满足 $979/1000<v/u<10009/10000$。若上一拍与末三拍的首行相同，或上一拍是第 3 行，则入口比值上界进一步收紧。另一个 46 拍原生门词在强度 $[0.1870864,0.187087]$ 上严格超越 $14/5$，使 $0.187087<\eta_{\sup}\le0.1871196$。 [入口比值证明、46 拍地址与有理复算](replay/ch39-folded-pell-threshold-inlet.md)

在同一固定 Pell 模型中，强度 $0.187101096662163531$ 下的四个有限地址词分别到达接受状态 0、2、4、10。逐拍检验原生地址与保留行后，四个有符号 Bell 分数均严格超过 $14/5$，从而 $\eta_{\sup}>0.187101096662163531$。[固定输入与精确区间复算](replay/ch39-folded-pell-four-tag.md)

固定 Pell 协议中，一个带原生根的 49 拍门词在同一终端比值下严格胜过保留这 49 拍的每个可接受向后延拓。该词的平方分数仍严格低于 Bell 阈值。这个例子给出逐词延拓支配的精确反例。 [有符号比较与精确复算](replay/ch39-folded-pell-signed-obstruction/README.md)

固定 Pell 模型中，在同一精确强度有六条编辑后的向后尾序列严格越过阈值，而原候选的全比值最优分数低于阈值。[六个反例和定向舍入复算](replay/ch39-folded-pell-edited-profiles.md)

固定 Pell 协议的全接受深度尾临界强度位于宽度为 5.540979382 × 10⁻⁴² 的严格开区间。原证书给出长 38 的 62 对镜像末段，局部细分后余下 38 对，下端点的严格转移界再排除 5 对。每个最优尾序列都落在余下的 33 对中。有限门词严格超越强度的上确界至少为深度尾临界强度，两者是否相等仍待确定。[完整覆盖与定向舍入复算](replay/ch39-folded-pell-global-tail/README.md)

在同一固定 Pell 协议中，从细化后的深度尾区间上端点 `0.187101096662163536144233935499481236628346385448` 起（含端点），任意非空有限原生门词的 Bell 平方分数均严格低于 \(196/25\)，空词取等。深度至少 39 的词由末段界排除，较短的词由原生语言与闭区间算术核对。有限严格超越强度的上确界与深度尾临界值之差小于 \(5.540979382\times10^{-42}\)，两者是否相等仍待证明。[有限词覆盖与精确复算](replay/ch39-folded-pell-global-tail/README.md#rooted-finite-words-at-the-refined-upper-endpoint)

在更窄的全接受深度尾临界区间内，每条最优历史在指定末段前连续出现三至六个 `113223` 块或其镜像块。有限词严格超阈强度的上确界是否等于深度尾临界强度仍开放。[证明与精确复算](replay/ch39-folded-pell-global-tail/README.md#three-to-six-consecutive-blocks-at-the-crossing)

R525 的自适应复算将固定 Pell 协议的全接受深度尾临界强度包在宽度小于 `1.803e-47` 的严格开区间内。每个最优尾序列都落在长 44 的 89 对镜像末段中。该临界强度是否等于有限原生门词严格超越强度的上确界仍待证明。[自适应覆盖与精确复算](replay/ch39-folded-pell-global-tail/README.md#r525-adaptive-cover-through-depth-44)

在同一闭比较区间，周期 26 的首个 \((r,b)=(2,3)\) 类共有 14,560 个相位索引行词。其中 14,556 个在 \(L\ge14/5\) 时被排除，余下四个各有固定强度的原生可达极限，最小载荷周期恰为 26，且 \(L>14/5\)。复算给出原生入口、26 拍地址回路和严格的入口比值及分数界。[周期见证、全类排除证明与精确复算](replay/ch39-folded-pell-period26.md)

固定 Pell 模型的临界强度处，周期 26 的 \( (r,b)=(2,3) \) 类无法在正坐标相位上回返并达到 \(14/5\)。较弱的强度有共同闭包深度尾中的反例，其向后行序列周期为 26，载荷本身不回返。[临界类排除、反例与精确复算](replay/ch39-folded-pell-critical-return.md)

在同一较弱强度，固定保留率的前缀可为任意给定后缀稠密地调节终点对数比值。由此，周期 26 的不回返点也属于标签 10 的固定强度深度尾，并保持严格分数余量。若任意长的逼近后缀可从四状态分量 \(\{4,9,10,14\}\) 进入，同一引理也将正坐标的联合纤维点送入同标签的固定强度纤维。[固定强度证明、四状态推论与精确复算](replay/ch39-folded-pell-fixed-retention.md)

在包含全局临界保留率的闭区间内，周期 26 的 \( (r,b)=(4,2) \) 类的 1,774,080 个标记相位均无法在正坐标回返点达到 \(14/5\)。[完整有向舍入复算](replay/ch39-folded-pell-critical-class-4-2.md)

在包含全局临界保留率的闭区间内，周期 26 的 \( (r,b)=(3,2) \) 类的 305,760 个合格标记相位均无法在正坐标回返点达到 \(14/5\)。 [计数、闭区间覆盖与复算](replay/ch39-folded-pell-period26-class-3-2/README.md)

在闭保留率区间 \([0.812880400,0.812899099]\) 内，周期 26 的 \((r,b)=(6,1)\) 类在两个接受闭包中都没有正坐标非种子回返点达到 \(L\ge14/5\)。对 \(132\) 与 \(231\) 两种标记方向，侧行连续段检验后共余 1,317,120 个相位，均由严格乘子上界排除。[证明与精确复算](replay/ch39-folded-pell-critical-class-6-1.md)

周期 26 的 \((r,b)=(5,1)\) 类在继承闭区间的 12,230,400 个标记相位中，有 56 个分别在各自固定的较弱强度实现正坐标原生可达回返并严格超过 \(14/5\)。两种方向分别为末三拍 `132` 的标签 10 与 `231` 的标签 4，最小载荷与标签回返周期均为 26。全局临界保留率的闭包围内无合格回返点。完整深度尾阈值与有限词严格超越强度上确界是否相等仍待确定。[相位计数、原生见证与闭区间复算](replay/ch39-folded-pell-period26-class-5-1/README.md)

同一固定 Pell 原生模型中，末三拍为 `132` 与 `231` 的两族门词，深度分别为 $n+m+5$ 与 $n+m+6$，其中 $n=106436036341250k$、$m=200000000000000k$、$k\ge3$。每个门词均在 $(0.18710108,0.18710108001)$ 内有严格超越分支的右端交点，使 $0.18710108<\eta_{\sup}\le0.1871196$。全剩余比较区间的严格符号覆盖因此无法成立，临界强度处的非空活动达到仍待确定。[证明、固定输入与精确复算](replay/ch39-folded-pell-unbounded-crossings.md)

在同一 Pell 比较区间内，若可接受的深度尾在某强度严格超过 \(14/5\)，则其任意邻域和任意深度下限都可选取一个更长的可接受门词，在该邻域内既向上又向下简单穿过阈值。固定末端比值下的重标斜率有正极限，有限例子的两对根由有理区间认证。[简单交点密度、重标斜率与精确复算](replay/ch39-folded-pell-simple-root-density.md)

固定 Pell 协议的两个更长有限词给出更强的可达性下界。逐拍精确复算覆盖 3,449 拍见证，解析压缩复算以同一固定强度认证 2,358,603 拍见证，并给出 $\eta_{\sup}>0.1871010966621$。 [两个见证与有理复算](replay/ch39-folded-pell-finite-excess.md)

固定 Pell 模型的有符号末段排除将临界处的有限词检验约束到一对带标签镜像末段。深度 44 至 49 的 29,484 个候选逐词复算均严格低于阈值。由此两种临界强度之差小于 6e-48，相等性仍开放。 [证明与逐词复算](replay/ch39-folded-pell-signed-endpoint/README.md)

在上述固定 Pell 模型及临界点输运前提下，改用获准周期尾作有符号比较，将有限词严格超阈强度与全接受尾临界强度之差压到 `6.208e-57` 以下。此证书排除深度 50 至 53，余下检验约束到三对长 49 的带标签镜像末段及原生末端比值窗。 [前提、证明与精确复算](replay/ch39-folded-pell-signed-endpoint/three-pair-gap.md)

固定强度的有符号归约把有限词上确界与全深尾临界值之差压到 $1.42\times10^{-81}$ 以下。三个候选镜像对中有两对的任意深度有根延拓被排除。余下一对的覆盖和两个可接受比较序列由同一个精确复算给出。[更窄的端点差界](replay/ch39-folded-pell-signed-endpoint/tight-gap.md)

Pell 捏合的有序侧行 1、2 在正有理系数域有锐相对减坐标上界。在固定强度阈值区间，锐上界比逐步复合上界低至少五分之一。给出区间导数验算与有理逼近元组。[有序两侧行的证明和复算](replay/ch39-folded-pell-ordered-side-pair/README.md)

沿用 Pell 原生初态和全词共同保留率，任意有限前缀返回标签 0 后续接 122。在指定保留率窗口内，首次超过实验室 Bell 界 2.799 的临界值被夹在 0.819203862 与 0.819203874918221340 之间。上端由 396 拍原生前缀给出。[精确证明与复算](replay/ch39-folded-pell-suffix122/first-failure/README.md)

同一模型的临界保留率进一步夹在 0.819203874918221250 与 0.8192038749182213398 之间。扩展的两段闭区间采用 19 步前驱约束，并排除左端的阈值等号。[紧夹逼与复算](replay/ch39-folded-pell-suffix122/refinement/README.md)

在同一有理保留率 $[0.810,0.815]$ 下，从原生标签 0 续接行词 122，实验室 Bell 绝对值严格小于 2.799。证明把有序两侧行的相对减坐标区间接到正半定载荷和实际共动框架。[后缀 122 的证明与复算](replay/ch39-folded-pell-suffix122/README.md)

在固定强度的 Pell 全深尾临界值处，精确的有符号比较与原生根比值筛选排除深度 1 至 100、以及深度 119 的严格超阈值门词。有限复算直接读取更窄端点差界产生的末段证书。[有限深度复算](replay/ch39-folded-pell-signed-endpoint/finite-100/README.md)

沿用固定 Pell 协议在全接受尾临界值处的前提，深度 104 原生根 0、末标签 4 的零基分支 16 与 17 新增排除 4,014,984,870 个严格超阈余词，与既有排除互斥。分支 18 由独立审查处理。[分支复算与精确计数](replay/ch39-folded-pell-signed-endpoint/depth-104-branches-16-17/README.md)

深度 104 的零基分支 18 已精确排除严格超阈。新增复算覆盖此前未决的 5,444,319,698 个行词，其中两个粗网格重叠由 448 位区间复算排除。[分支 18 的证明与复算](replay/ch39-folded-pell-signed-endpoint/depth-104-branch-18/README.md)

沿用深度 104 的固定强度、原生根 0 和物理末标签 4。第 20 分支中以 33333 开头的一组已排除严格超阈，新增排除 218,012,163 个余词。第 20 分支的其余组继续沿用各自的证书。[本组证明与复算](replay/ch39-folded-pell-signed-endpoint/depth-104-branch-20-33333/README.md)

同一分支中以 `33332` 开头的第 241 组也已排除严格超阈，新增排除 202,313,381 个余词。它与以 `33333` 开头的第 242 组互不相交。两组排除后，第 20 分支余 19,469,380,399 个词，R534 待定账本余 705,411,125,578,625 个词。[第 241 组证明与复算](replay/ch39-folded-pell-signed-endpoint/depth-104-branch-20-33332/README.md)

深度 104 的零基分支 19 在指定 Pell 尾临界值处已排除严格超阈。
原生根为 0，物理末标签为 4。复算新增排除 9,001,066,547 个余词，所有粗网格终端区间均已分离。[分支 19 的证明与复算](replay/ch39-folded-pell-signed-endpoint/depth-104-branch-19/README.md)

固定强度临界点的深度 101 使用原生根 0 与物理接受标签 10。复算覆盖 29 个剩余末段和 221,142,327,064,623 个候选拼接，最后 1,047 个比值闭区间与严格超阈值的必要窗口均分离。[深度 101 证书](replay/ch39-folded-pell-signed-endpoint/depth-101/README.md)

深度 110 的带符号细分在同一临界点排除了 87 个末段类中的 81 个，把原生根 0、物理末标签 4 的候选拼接上界降至 563,892,168,120,106。仍有六类需要进一步判定。[证明与精确复算](replay/ch39-folded-pell-signed-endpoint/depth-110-signed-refinement/README.md)

在同一全接受尾临界值和原生根 0 下，深度 110 的必要比值窗与五行上下文约束把候选拼接上界降至 20,480,887,556,244,938，余量全部属于物理标签 4。深度 110 是否存在严格超阈词仍开放。[深度 110 的证明与复算](replay/ch39-folded-pell-signed-endpoint/depth-110-capacity/README.md)

在固定 Pell 协议的全接受尾临界点，接受的原生根 0 门词在深度 119 至 123 及 125 至 129 的平方 Bell 分数严格小于阈值 $196/25$。证明把弱超阈条件转移到早期强度，再用带符号的末段筛选与闭比值窗排除等号。[深度 119 至 123 及 125 至 129 的证明与复算](replay/ch39-folded-pell-signed-endpoint/depth-119/README.md)

深度 130 的 1,566 个闭窗交叠类均由有符号比较排除，剩余接合数为 0。结论沿用同一固定强度的匹配与接受尾实现假设。[深度 130 的证明与精确复算](replay/ch39-folded-pell-signed-endpoint/depth-130/README.md)

在同一固定 Pell 初态、每词同一保留率、原生根 0 和全接受深度尾临界点下，符号前缀归纳与匹配比较排除了剩余分支在深度 91 至 153 的弱命中，包括平方 Bell 阈值 $196/25$ 的取等。深度至少 154 的弱命中须落入八个末段类之一。[符号比较与独立复算](replay/ch39-folded-pell-native-phase/residual-optimizer/README.md)

沿用固定 Pell 初态、原生根 0、同一 Bell 读出与每词共同保留率，两段按深度奇偶校正的 257 行末词在深度 265 至 272 共覆盖 43,040,160 个词。整段闭强度区间内，每个词的终端比值都与两个闭窗严格分离，平方 Bell 分数也严格小于 $196/25$。在原全接受深度尾临界点及匹配覆盖、尾部定位前提下，非空弱命中的必要深度提高到 273，有限可达性仍开放。[有根排除与增量复算](replay/ch39-folded-pell-native-phase/residual-optimizer/README.md#rooted-boundary-through-depth-272)

在同一模型和闭强度区间内，两段校正后的末词在深度 273 至 276 共覆盖 3,443,737,680 个词。所有终端比值严格避开两个闭窗，所有原生实现的平方 Bell 分数都严格小于 $196/25$。沿用全接受深度尾临界点、匹配覆盖与尾部定位前提，非空有限弱命中的必要深度提高到 277。有限可达性与全局临界点仍开放。[深度 273 至 276 的排除与复算](replay/ch39-folded-pell-native-phase/residual-optimizer/README.md#rooted-boundary-through-depth-276)

同一模型下，深度 277 和 278 的两个末词类共覆盖 27,894,275,208 个词。在原闭强度区间内，每个终端比值都严格避开两个闭窗，每种原生实现的平方 Bell 分数也都严格小于 $196/25$。若全接受深度尾临界点在该区间内且尾上确界为 $196/25$，沿用匹配覆盖与尾部定位前提，非空有限弱命中的必要深度提高到 279。有限可达性与全局临界点仍开放。[深度 277 与 278 的排除与复算](replay/ch39-folded-pell-native-phase/residual-optimizer/README.md#rooted-boundary-through-depth-278)

同一模型下，深度 279 和 280 的两段末词共覆盖 251,048,476,872 个词。在原闭强度区间内，所有终端比值都严格避开两个闭窗，所有原生实现的平方 Bell 分数严格小于 $196/25$。若全接受深度尾临界点在该区间内且尾上确界为 $196/25$，沿用匹配覆盖与尾部定位前提，非空有限弱命中必须达到深度 281。有限可达性与全局临界点仍开放。[深度 279 与 280 的排除与复算](replay/ch39-folded-pell-native-phase/residual-optimizer/README.md#rooted-boundary-through-depth-280)

同一模型下，深度 281 和 282 的两段末词共覆盖 2,259,436,291,848 个词。原闭强度区间内，所有终端比值都严格避开两个闭窗，所有原生实现的平方 Bell 分数严格小于 $196/25$。深度 281 的前缀恰有八个第 3 行时，按终端比值划分四个闭子区间即可完成分数估计。沿用同一全接受深度尾临界点、匹配覆盖与尾部定位前提，非空有限弱命中必须达到深度 283。有限可达性与全局临界点仍开放。[深度 281 与 282 的排除与复算](replay/ch39-folded-pell-native-phase/residual-optimizer/README.md#rooted-boundary-through-depth-282)

同一模型下，深度 283 和 284 的两段末词共覆盖 20,334,926,626,632 个词。原闭强度区间内，所有终端比值都严格避开两个闭窗，所有原生实现的平方 Bell 分数严格小于 $196/25$。深度 283 的前缀恰有九个第 3 行时，以最后十二行作两轮反向比值与正向形状估计，覆盖十六个闭区间。沿用同一全接受深度尾临界点、匹配覆盖与尾部定位前提，非空有限弱命中必须达到深度 285。有限可达性与全局临界点仍开放。[深度 283 与 284 的排除与复算](replay/ch39-folded-pell-native-phase/residual-optimizer/README.md#rooted-boundary-through-depth-284)

固定初态与每词同一强度下，含等号的深度 124 筛选也已闭合。在同一全接受尾临界点，逐步排除剩余物理前缀类，最终候选上界为 0。[深度 124 完整复算](replay/ch39-folded-pell-native-phase/closure-124/README.md)

固定 Pell 初态、实验室 Bell 读出和 64 个原生门，每个词共用一个保留率。既约分母为奇数的有理保留率在模 8 余 5、模 8 余 7 或模 16 余 3 时，任何正深度都不会恰好达到平方阈值 $196/25$。若 $t=(1-c)/2$ 的本原最小多项式具有指定的模根，同一排除适用于任意代数次数。复算检查 14 个闭合剩余类图的 11,670 条带标号边。[证明与精确复算](replay/ch39-folded-pell-native-phase/projective-threshold/dyadic.md)

固定 Pell 初态、实验室 Bell 读出、64 个原生门和词内共用保留率。若 `(1-c)/2` 的本原整系数多项式在有理数上不可约，且在模 25 的 `2, 7, 9, 12, 14, 17, 19, 24` 中有根，则任何非空有限词的平方读数都不等于 `196/25`。余类 4 的实数等号和全局交叉仍待判定。[证明与精确复算](replay/ch39-folded-pell-native-phase/projective-threshold/joint-affine-mod25/README.md)

同一固定模型中，三拍地址序列 $(0,9,26)$ 和 $(1,0,9)$ 在两个实保留率恰好达到平方阈值 $196/25$。以 $X=(1-c)/2$ 为变量，两条本原整系数关系均为有理不可约的 13 次多项式，在 $47$ 模 $125$ 为零。该点的完整原生检查只允许终端行词 $112$ 和 $222$。两处强度均低于已发布的临界区间。 [原始证书与复算](replay/ch39-folded-pell-native-phase/projective-threshold/residue22-primitive-witnesses/README.md)

沿用固定 Pell 协议在全接受尾临界值处的前提，深度 113 与 116 的严格超阈候选分别落在物理末标签 10 与 4。有符号末段比较后，两段剩余末词的必要入口比值均与原生前缀比值分离，排除这两个深度的严格超阈。阈值等号仍开放。[深度 113 与 116 的证书](replay/ch39-folded-pell-signed-endpoint/depth-113-116/README.md)

在固定 Pell 模型及继承的闭末段覆盖、深度尾交叉等前提下，通过强制的 768 行末段比较相同终端比值的词与尾轮廓，得到$0\le\eta_{\sup}-\eta_T<1.10\times10^{-888}$。任一正差都推出有限词在上确界处恰好取等。两个阈值是否相同仍开放。[区间复算与证明](replay/ch39-folded-pell-signed-endpoint/forced768-gap/README.md)

对固定有限个去相干输入斜率，确定性的测量再制备通道需要$\Theta(x^{-2}\log(1/x))$个副本来精确实现归一化平方。相干通道用$O(x^{-2})$个副本实现同一承诺任务。两斜率情形有测量再制备的首项系数，相干通道的最优副本阶仍开放。[推导及精确复算](replay/ch39-deterministic-copy-cost/README.md)

固定保真度与三个有理斜率时，37 个副本上的同一个相干通道精确实现三个归一化平方。独立有理审计重算了 640 个环境 Gram 矩阵和三个输出态。另一个精确证书构造了 15 副本通道，并用对偶不等式排除了 14 个及更少副本。 [三标签复算](replay/ch39-deterministic-copy-cost/three-label/README.md)

在固定三标签的承诺中加入斜率 $1/2$ 后，归一化平方的精确副本数为 76。75 个副本的有理对偶给出严格排除，76 个副本的 Choi 证书达到下界。阈值在该承诺的一个邻域内保持。 [四标签证明与复算](replay/ch39-deterministic-copy-cost/four-label/README.md)

有限联合射影像的有序二能级与四能级模型已有平衡全复交换子的充要判据。循环二能级投影排除该代数。非循环二面体投影允许带相对特征标的两个胞直线。三种柏拉图旋转群允许两条平凡直线，八面体和二十面体还允许与伴随表示匹配的三维块。[有限判据与精确复算](replay/ch39-finite-balanced-2x4.md)

四对实正交门在真实的二能级与四能级因子上给出平衡对易代数 $\mathbb R\oplus\mathbb H$。归一化整体迹保留母模型的五维点核。局域对称算符乘积只覆盖全局 36 个对称方向中的 30 个。实际正交提升在三个实二能级因子上排除同一平衡代数。 [实因子证明与复算](replay/ch39-finite-balanced-real-orthogonal/README.md)

三个二能级胞在共同门 $u\otimes u\otimes u$ 下，三个成对比较是关系胞上两两成 120° 的三条轴，$X_{12}+X_{23}+X_{31}=0$，$X_{ij}^2=Q$，$\chi^2=12Q$。成对记录保留本轴，把另两条轴变为本轴的 $-1/2$ 并消去手性，三对轮一圈乘 $-1/8$。两个有理共同门下成对记录协变，计算基捏合在全部 64 个矩阵单位上都不协变。门保持 $s$ 与 $8\sum d_{ij}^2+\chi^2$，状态律为 $8\sum d_{ij}^2+\chi^2\le12(1-s)^2$。观察者胞的收缩系数为 $\mu=(\operatorname{Tr}(S_{12}US_{12}U^*)-2)/6$，六个置换平均为 $1/3$，单态经无偏记录后部分转置恰为 $(I-\Phi^+)/3$。共同门只取 24 个赫维茨单位时，对易代数维数为 6，三组参数下各有八条被门置换的正交线，分成两条四线轨道；第三个胞诱导的记录把 $B_{12}$ 乘以 $\mu=(4\lvert z\rvert^2-1)/3$、把五个四极关联乘以 $\nu=(1+2\operatorname{Re}z)/3$。三个胞里与 $S_{12}$ 对易的协变读数只有 $I,P,S_{12}$ 张成的三维；四个胞时，若存放对 $(3,4)$ 先处在单态，一个无背景门以 $P(S_{34}=+\mid S_{12}=+)=\sin^2\theta$ 把成对记录复制到 $(3,4)$。无背景的门只取 24 个赫维茨门时，Φ⁺ 种子的记录强度 $\lambda$ 只取 $1,2/3,4/9,1/3,2/9,1/9,0$ 七个值。四个胞的抄写门由两份三胞手性之和 $K_{234}+K_{134}$ 生成；实有理矩阵元的门抄写概率是 $c^2/2$（$c$ 有理），取不到 1，高斯有理矩阵元时可完整抄写。与 $S_{12}$ 对易的复门在 $(1,2)$ 上诱导的信道，等于实抄写门的信道再接这一对自身的部分交换，写入统计相同。四个三胞组上 24 个赫维茨门的任何有限乘积都不能完整抄写，$L$ 个门时 $1-w\ge1/(4\cdot9^L)$，一般的 $L$ 是手工论证，复算核对至多两个门的全部乘积与至多四个门且与 $S_{12}$ 对易的乘积。这个结论对母模型在一切有理射线上的门都成立，依据是 2 处的整性，这是手工论证；程序精确核对了八面体群的 48 个门。记录改存到任意多对单态胞时，只用与 $S_{12}$ 对易的有理射线门，两条分支留给寄存器的重叠振幅模 2 上方每个素理想同余于 1，所以仍抄不满；连接三步的一步是手工论证，程序对 $m=1$ 至 $4$ 的随机乘积精确核对；每对各用一个门时重叠振幅的平方 $\lvert A\rvert^2$ 是 $\prod_k(5+4\cos\varphi_k)/9$，$m$ 个 $g(-1)$ 恰给 $\lvert A\rvert^2=9^{-m}$。只用 $N$ 为完全平方的 D 门时 $\lvert A\rvert^2\ge1/(9^L\prod_jN_j)$，这是手工论证，程序对 $m=1$ 至 $3$ 的随机乘积核对；下界必须带上射线的高度：两个门作用在一对上，佩尔方程 $X^2-126Y^2=1$ 给出 $A=1/(9n)$ 任意小而不为零；一般有理射线的共轭一对给 $\lvert A\rvert\ge2/(81N)$，沿一族 $9N\lvert A\rvert$ 趋于 1。以上是标准量子力学的推论，赫维茨情形的完整分类是书面论证。[精确复算](replay/ch39-background-free-records/README.md)

同一载体上的后续结果同样是手工论证，由程序在有限范围内核对。寄存器对不是完美单态时，两个 $g(-1)$ 给出 $A=(1-8M)/9$，单态含量 $M=1/8$ 时 $A=0$；三次不读出的比较使 $M$ 依次为 $1,1/2,1/4,1/8$。赫维茨门的门数律 $\lvert A\rvert\ge3^{-L_D}9^{-L_H}$ 由穷举核对：$m=3$ 至 $L=5$、$m=2$ 至 $L=7$，$m=3$ 时最小值恰为 $9^{-(L-1)}$；$L=6$、$7$、$8$ 由仓库外搜索得到的显式见证取到，程序只核对见证，对一切 $L$ 是否取到仍未证明。任意两条有理射线上的两个 D 门满足 $\lvert A\rvert\ge1/(6561NN')$，其中的多项式恒等式由程序展开证明，$\Gamma\ne0$ 在 $\lvert q_i\rvert\le40$ 内穷举核对。2 处整性对 121280 个本原四元数穷举核对，对稳定子初态的随机词用固定种子抽样核对。CHSH 在各种有理读法下的上限阶梯（$14/5$、$82/29$、$478/169$ 等；任意三维几何下高度窗口 $H_k\le M<H_{k+1}$ 的上限 $2H_{2k-1}/P_{2k-1}$ 对 $k=2$ 至 $18$ 核对）与链式贝尔量在射线高度上限下的下界由精确搜索给出；公分母有界的有理单位向量上的链式最小值由整数最短路精确穷举给出；有限射影圆上的链式数值只在浮点意义下最优，所报数值本身精确取到。CHSH 与链式量的可实现判据按陈述使用，程序没有检查；链式最优链的可实现性引用球面三角形的距离区间事实，程序只检查不等式。高度窗口上限的约化（$S=\sum_i\cos(\pi/4+u_i)$、$\sum_iu_i\ge0$、$G\ge0$）是手工论证；$k=2$ 至 $5$ 的 $S^*$ 由共面有理见证取到，$k\ge6$ 的取到依靠手工论证加上已核对的恒等式。关联可取任意分母不超过 $M$ 的有理数时，$M=11$ 至 $15$ 的最大值已是 $311/110$。以边和四分剖分的方向为测量方向时（步数不限），三层的 258 个顶点方向上链式量的最小值是 $0.1770$，512 个细面方向上是 $0.1361$，第四层分别是 $0.0979$ 与 $0.0693$；最优值由浮点最短路求得，另有程序给出的有保证下界与 40 位复算。把 Christensen 等（Phys. Rev. X 5, 041052, 2015）表 III 的 $I_n$（$n=2$ 至 $45$，人工转录的文献数据）与这些读法对照：白噪声恒等式 $I_n(V)=n(1-V)+VI_n(1)$ 精确核对，各向异性下界是手工论证加浮点抽样；量子力学加白噪声的加权拟合给 $e=1-V=0.00339$、$\chi^2=37.3$。在白噪声假设下，射线高度 $M=12$ 已与数据不相容，$M=13$ 至 $18$ 所需可见度为 $0.99985$ 至 $0.99827$，比论文报告的 $0.997\pm0.0005$ 高 $5.7$ 至 $2.5$ 个标准差，$M=26$ 降到 $0.78$；第四层顶点方向为 $3.28$，有限射影圆不受约束。在共同参考系的有限射影圆上（$M=13$ 至 $16$），成对链式量不限步数的最小值为 $0.035269$、$0.031894$、$0.028478$、$0.025955$，依次通过、首尾正交的偏振片扇为 $0.035310$、$0.031926$、$0.028501$、$0.025974$；程序用向下取整到 $2^{-60}$ 的整数权重最短路给出有保证的下界，链式最优路径另有精确有理代价，浮点值只作对照。实验数值只作为转录的文献数据输入，程序不复现它们。[精确复算](replay/ch39-background-free-records/README.md)

固定 Pell 初态、读出、64 个原生门和逐词共同保留率下，在 $\eta=2^{-30}$ 时，对 C38、C39 多项式中心以及带符号与绝对亏损，闭预算 $[3443\cdot2^{-200},56367047507451\,\eta^4/10^{16}]$ 内的原生最短长度都是 6,940,592,359 拍。一个达到相位带及短字长度的同长词仍超出物理亏损预算。[最短长度、预算端点与复算](replay/ch39-folded-pell-native-phase/shortest-duration/README.md)

对固定原生门、入口与共同保留系数，两套有理计算匹配折叠 Pell 亏损的 55 阶展开。深度 54 后缀给出所有有限词的下界，带正读数的词族达到同阶误差。 [54 阶证明与复算](replay/ch39-folded-pell-native-phase/degree54/README.md) · [55 阶证明与复算](replay/ch39-folded-pell-native-phase/degree55/README.md)

同一模型的第 56 阶展开由深度 55 的全词比较和 59 地址末段的正亏损见证共同确定。新相位选择把终端误差控制到 $O(\eta^{29})$。 [56 阶证明与复算](replay/ch39-folded-pell-native-phase/degree56/README.md)

同一固定原生模型的第 57 阶亏损展开覆盖所有有限词。带正读数的构造与全词下界逐项匹配 58 个有理系数。 [57 阶证明与复算](replay/ch39-folded-pell-native-phase/degree57/README.md)

同一模型的第 58 阶展开由正读数构造和独立全词下界逐项复算，三份证书的 59 个有理系数一致。 [58 阶证明与复算](replay/ch39-folded-pell-native-phase/degree58/README.md)

固定强度 Pell 行词的相位校正由相邻侧行的同异和中间行 3 的间隔决定。深度 124 的两组互不相交的行词排除把严格超阈候选数压至 38,377,936。精确递推和任意深度的比例命中论证使用相同的原生图表。[原生相位证书](replay/ch39-folded-pell-native-phase/README.md)

沿用固定 Pell 初态、实验室读出、64 个原生门和每词共同保留率，
当 $\eta=1-c$ 趋于零时，有符号亏损与绝对值亏损的下确界均为
$P_8(\eta)+(19062249/33554432)\eta^9+O(\eta^{10})$。
对充分小的正 $\eta$，所有有限词的亏损都严格大于八阶精确预算。
正读出见证的词长为 $O(1/\eta)$，余项对分数相位一致。
九阶精确预算与全局交叉仍开放。
[九阶推导、复算与独立审查](replay/ch39-folded-pell-native-phase/ninth-order/README.md)

固定 Pell 初态、实验室读出、64 个原生门及词内共同保留率。令 $\eta=1-c$，有符号亏损与绝对亏损在所有有限词上的下确界均为 $P_9(\eta)+(131665715/134217728)\eta^{10}+O(\eta^{11})$。充分小的正 $\eta$ 排除精确九阶预算。长度 $O(1/\eta)$ 的正读出见证在分数相位及计数切换处一致给出上界。[十阶证明、独立复核与复算](replay/ch39-folded-pell-native-phase/tenth-order/README.md)

沿用固定 Pell 初态、实验室读出、64 个原生门及词内共同保留率，有符号亏损与绝对亏损在所有有限词上的下确界均为 $P_{10}(\eta)+(908470699/536870912)\eta^{11}+O(\eta^{12})$。充分小的正 $\eta$ 排除精确十阶预算。长度 $O(1/\eta)$ 的正读出见证在相位与计数切换处一致给出上界。[十一阶证明、独立复核与复算](replay/ch39-folded-pell-native-phase/eleventh-order/README.md)

在同一固定 Pell 模型中，有符号与绝对亏损的有限词下确界均为
$P_{11}(\eta)+(50102424777/17179869184)\eta^{12}+O(\eta^{13})$。
下界对所有有限词一致成立。两组细调给出每个充分小的正 $\eta$ 处
长度 $O(1/\eta)$ 的正读出见证，末端相位误差为 $O(\eta^{20/3})$。
[上下界、独立审查与复算](replay/ch39-folded-pell-native-phase/twelfth-order/README.md)

在同一固定 Pell 模型中，有符号与绝对亏损的有限词下确界均为
$P_{12}(\eta)+(173804898101/34359738368)\eta^{13}+O(\eta^{40/3})$。
独立审查确认下界对所有有限词一致成立，并确认每个充分小的正 $\eta$ 处
都有长度 $O(1/\eta)$ 的正读出见证。固定强度的全局交叉与有限可达性仍开放。
[十三阶证明、两份 R597 审查与复算](replay/ch39-folded-pell-native-phase/thirteenth-order/README.md)

在同一固定 Pell 模型中，有符号与绝对亏损的有限词下确界均为
$P_{13}(\eta)+(4882184322501/549755813888)\eta^{14}+O(\eta^{57/4})$。
R598 下界审查确认 $O(\eta^{15})$ 的下界误差对所有有限词一致成立，
包括空词。R598 上界审查沿用紧盒估计与初始夹逼，确认每个充分小的
正实数 $\eta$ 处都有长度 $O(1/\eta)$ 的正读出见证。固定强度的全局
交叉与有限可达性仍开放。
[十四阶证明、两份 R598 审查与复算](replay/ch39-folded-pell-native-phase/fourteenth-order/README.md)

在同一固定 Pell 模型中，有符号与绝对亏损的有限词下确界均为
$P_{14}(\eta)+(1085256269027/68719476736)\eta^{15}+O(\eta^{241/16})$。
R600 下界审查确认 $O(\eta^{16})$ 的下界误差对所有有限词一致成立。
R600 上界审查确认每个充分小的正实数 $\eta$ 处都有长度
$O(1/\eta)$ 的正读出词，末端相位误差为 $O(\eta^{241/32})$。
固定强度的全局交叉与有限可达性仍开放。
[十五阶上下界、原生拼接与复算](replay/ch39-folded-pell-native-phase/fifteenth-order/README.md)

在同一固定 Pell 模型中，有符号与绝对亏损的有限词下确界均为
$P_{15}(\eta)+(3989643753390221/140737488355328)\eta^{16}+O(\eta^{17})$。
R602 的两份独立审查确认对所有有限词一致的下界，以及每个充分小的正实数
$\eta$ 处长度 $O(1/\eta)$ 的正读出词。固定强度的全局交叉仍开放。
[十六阶上下界、原生拼接与复算](replay/ch39-folded-pell-native-phase/sixteenth-order/README.md)

在同一固定 Pell 模型中，两种归一化亏损的有限词下确界均为
$P_{16}(\eta)+(28779052168727927/562949953421312)\eta^{17}+O(\eta^{18})$。
R603 核验任意有限词的一致下界，R604 核验长度 $O(1/\eta)$ 的原生词上界，
包括计数与备用区同时切换的点。固定保留率的全局交叉仍开放。
[十七阶上下界、原生拼接与复算](replay/ch39-folded-pell-native-phase/seventeenth-order/README.md)

在同一固定 Pell 模型中，两种归一化亏损的有限词下确界均为
$P_{17}(\eta)+(415450938806449365/4503599627370496)\eta^{18}+O(\eta^{19})$。
R605 核验任意有限词的一致下界，并把长度 $O(1/\eta)$ 的原生上界词
的单侧相位误差减至 $O(\eta^{19/2})$。固定保留率的全局交叉仍开放。
[十八阶上下界、改进相位网格与复算](replay/ch39-folded-pell-native-phase/eighteenth-order/README.md)

在同一固定 Pell 模型中，两种归一化亏损的有限词下确界均为
$P_{18}(\eta)+(748194148681583201/4503599627370496)\eta^{19}+O(\eta^{20})$。
R607 独立复核一致下界和原生拼接，并以互不重叠的相位调节块将长度
$O(\eta^{-1})$ 的正读出词相位误差降至 $O(\eta^{10})$。固定保留率的全局交叉仍开放。
[十九阶上下界、相位调节块与复算](replay/ch39-folded-pell-native-phase/nineteenth-order/README.md)

在同一固定模型中，有符号与绝对值亏损的有限词下确界均为
$P_{19}(\eta)+(42991309999525928349/144115188075855872)\eta^{20}+O(\eta^{21})$。
下界对有限词长度一致，同阶上界由长度 $O(\eta^{-1})$ 的正读出原生词给出，末端相位误差为 $O(\eta^{11})$。
[二十阶上下界与原生词复算](replay/ch39-folded-pell-native-phase/twentieth-order/README.md)

同一固定模型中的两种亏损，其有限词下确界均为
$P_{20}(\eta)+(616176452095844629867/1152921504606846976)\eta^{21}+O(\eta^{22})$。
统一下界和匹配原生词分别有独立复算。正读出词长度为 $O(\eta^{-1})$，末端相位误差为 $O(\eta^{11})$。
[二十一阶上下界与原生词复算](replay/ch39-folded-pell-native-phase/twenty-first-order/README.md)

同一固定模型的两种归一化亏损在有限词上的下确界均为
$P_{21}(\eta)+(4414406098033311665169/4611686018427387904)\eta^{22}+O(\eta^{23})$。
独立核对的有限原生词以 $O(\eta^{12})$ 的末端相位误差给出匹配上界。
[二十二阶上下界与原生词复算](replay/ch39-folded-pell-native-phase/twenty-second-order/README.md)

固定 Pell 模型的共同保留率趋近 1 时，两类归一化亏损下确界的
二十三阶系数同为 15846115126991367625575/9223372036854775808。
[二十三阶证明与独立复算](replay/ch39-folded-pell-native-phase/twenty-third-order/README.md)

在同一固定 Pell 模型中，两类归一化亏损下确界的二十四阶系数同为
3653751445089615902873721/1180591620717411303424。
[二十四阶证明与独立复算](replay/ch39-folded-pell-native-phase/twenty-fourth-order/README.md)

固定 Pell 模型的两类归一化亏损下确界在二十五阶的系数均为
6602135370126709463648755/1180591620717411303424。统一下界与正读出原生词均有独立复算。
[二十五阶证明与独立复算](replay/ch39-folded-pell-native-phase/twenty-fifth-order/README.md)

固定 Pell 模型两类亏损的二十六阶系数均为 381729128261329194155258345/2^75。第八组交换子将原生见证的相位误差降到十四阶。
[二十六阶证明与独立复算](replay/ch39-folded-pell-native-phase/twenty-sixth-order/README.md)

固定 Pell 模型两类归一化亏损的二十七阶系数均为 1373174357077153206768748539/2^76。下界覆盖任意有限词长，正读出原生词给出匹配上界。
[二十七阶证明与独立复算](replay/ch39-folded-pell-native-phase/twenty-seventh-order/README.md)

固定 Pell 模型的两类亏损在二十八阶有同一系数 78465481079418551915457511657/2^81。第九组交换子将正读出原生见证的相位误差降至十五阶。
[二十八阶证明与独立复算](replay/ch39-folded-pell-native-phase/twenty-eighth-order/README.md)

固定 Pell 模型两类归一化亏损的二十九阶系数均为 558404099176442216236121586477/2^83。两套精确复算核对了全部 30 个系数。
[二十九阶证明与复算](replay/ch39-folded-pell-native-phase/twenty-ninth-order/README.md)

两套独立精确复算补正了相位目标的十五阶项，并核对了两种亏损共有的三十阶系数 8016236108369590087780261379981/2^86。两套复算的前 30 个系数与已合入的二十九阶结果逐项一致。 [三十阶证明与复算](replay/ch39-folded-pell-native-phase/thirtieth-order/README.md)

两套精确复算逐项一致到三十一阶，新系数为 7364681577585769245479045188563/2^85。 [三十一阶证明与复算](replay/ch39-folded-pell-native-phase/thirty-first-order/README.md)

固定种子与共同保留率的 Pell 原生协议中，强度 $0.187101096662162$ 处有两个有限门词严格超越 $14/5$。两词分别有 17,160,245 拍和 86,867 拍，平方分数余量分别严格大于 $2.90\times10^{-15}$ 和 $1.31\times10^{-15}$。较长词在 $0.1871010966621634849$ 的平方分数余量仍严格大于 $6.88\times10^{-20}$。连续性给出严格超越强度上确界的相应下界。 [证明与精确复算](replay/ch39-folded-pell-competing-finite.md)

固定三胞的种子与探测器，改变给定的去相干率会改变同一投影的 Born 概率。两槽算例还检验了单份输入的后选障碍与双实纯化协议的成功率，并在同一有理测角族中对照两档截止。 [模型输入的精确复算](replay/ch39-selection-law-witnesses.md)

允许两端局部泡利校准律含轴外权重时，一个双 Kraus 信道把每次单态输入的 Bell XOR 固定为所选轴。两条局部律给出的联合表上界为 $7/10$，实际差额为 $3/10$。使用固定边缘的尖锐单项上界，差额为 $2/5$。 [三条轴的精确复算](replay/ch39-hopf-holonomy-channel.md#局部律含轴外权重时的-bell-校准差额)

固定单态输入，双比特 CPTP 信道的 Bell XOR 概率相对固定边缘尖锐上界的最大差额为 $3(1+\sqrt{129})/64$。四项 Kraus 构造取等，三条轴上的同一有理参数给出差额 $95/164$。 [取等构造和精确复算](replay/ch39-hopf-holonomy-channel.md#单态输入的最大-bell-校准差额)

把均匀 Bell 输入与单态混合后，达到最大校准差额的割随单态权重改变。在三条轴上，权重 $1/2$ 的两标签割给出 $1/4$，权重 $18/23$ 的单标签割给出 $549/1288$。 [信道构造与复算命令](replay/ch39-hopf-holonomy-channel.md#混合-bell-输入的最大校准差额)

当四个 Bell 标签的输入概率为 $(11,24,27,34)/96$ 时，单标签割及其补割的最大差额为 $1/16$，两标签割的最大差额为 $13/96$。两项都在三条目标轴上由实际信道取到。 [矩阵与对偶复算](replay/ch39-hopf-holonomy-channel.md#非对称-bell-输入的校准差额)

第 39 章的两胞模型固定两侧相同的泡利噪声边缘 $p$，并预备一个共享单态。联合误差律可达到的最小输出纠缠负度为 $\max(0,2\max_i p_i-3/2)$。[两胞联合表与精确复算](replay/ch39-hopf-holonomy-channel.md#最小纠缠负度与可分输出) 允许两侧边缘不同时，可分输出存在的边界是 $\max p+\max r\le3/2$。[异边缘复算](replay/ch39-hopf-holonomy-channel.md#两侧泡利边缘不同时) · [指定 Bell 分布并重建联合表](replay/ch39-hopf-holonomy-channel.md#指定-bell-分布的可达性与联合表重建) · [固定边缘的最小 CHSH 值](replay/ch39-hopf-holonomy-channel.md#固定两侧边缘的最小-chsh-值) · [固定边缘的最大 CHSH 值](replay/ch39-hopf-holonomy-channel.md#固定两侧边缘的最大-chsh-值)

在同一预制单态模型中，两组不等泡利边缘的实际最大 CHSH 值严格小于 $2$，逐轴独立取端点却会误判。两组误差容限都用总变差界精确复算。 [校准反例与误差界](replay/ch39-hopf-holonomy-channel.md#两侧边缘校准误差下的-chsh-判别)

固定同一组全支撑边缘，只在一组测量设置更换联合律，可得到 CHSH 值 $12/5$。两组设置的相关已经能检验是否共用一张联合表。 [相关不等式与精确复算](replay/ch39-hopf-holonomy-channel.md#固定边缘时检验联合律的设置依赖)

两侧在三个标签上均匀时，有一族 Bell 输出各自唯一确定联合表。沿这族，联合表总变差恰为异或输出总变差的 $3/2$ 倍。 [唯一表与距离复算](replay/ch39-hopf-holonomy-channel.md#异或输出低估联合表的总变差)

固定两边边际与 XOR 输出后，单项跨轴读数的差至多为 $\delta$，且第四标签的两边权重之和至多为 $\eta$ 时，联合表总变差的尖锐上界为 $\min(1,3\delta/4+6\eta)$。第四标签完全缺失时，一项读数就能恢复环流。 [单项读数、误差界与取等复算](replay/ch39-hopf-holonomy-channel.md#单项跨轴读数与第四标签权重)

三项精确的跨轴读数即可把共同第四标签权重的总变差系数从 6 压到 2，两个有向循环恰是达到此保证的三项选法。 [读数组合的尖锐界与复算](replay/ch39-hopf-holonomy-channel.md#多项精确读数的选择)

若三项循环读数容许逐项误差，最坏总变差为 $\min(1,3\delta/4+2\eta)$。 [误差界与取等复算](replay/ch39-hopf-holonomy-channel.md#有向循环读数的误差界)

若给定两侧完整边际与 XOR 分布，且三项循环读数精确一致，则总变差的最大值是四倍的最小概率。这个最小值同时比较三个分布的单标签概率和三条 Klein 切割的二元联合概率。任一概率为零即可唯一恢复联合表。 [固定三组分布的直径与有理复算](replay/ch39-hopf-holonomy-channel.md#固定三组分布下的精确循环直径)

若还给定了三项循环读数的实际数值，所有可行联合表构成一个平移后的三维单纯形，或在直径为零时只剩一张表。把未测的三个特征标系数置零后做逆变换，四个块最小值的和决定记录是否相容，也给出相容记录的直径和重建公式。 [固定循环读数的单纯形与复算](replay/ch39-hopf-holonomy-channel.md#固定三项循环读数的可行表)

固定可行的行、列和 XOR 标定后，最小逐项共同容差可由单条约束与等权相加后法向量恰有一个非零坐标的约束对算出。满支撑对照的最强单条下界是 $3/8$，实际容差为 $9/16$。 [组合约束与取等复算](replay/ch39-hopf-holonomy-channel.md#固定非均匀标定的最小循环读数容差)

给定可行的行、列与 XOR 分布后，一个循环符号三元组的最大概率是四个格容量之和。每格容量同时受单标签与二元切割约束。有一组分布的单标签上界为 $1/3$，实际最大概率为零。 [符号概率上界与取等复算](replay/ch39-hopf-holonomy-channel.md#固定非均匀分布下的循环符号概率)

单一固定双比特替换信道可给出均匀的局部泡利标定与原始 Bell 概率，同时使正本征态循环读数达到 $(1,1,-1)$。混入均匀态后，读数排除共同经典联合表的可见度阈值为 $1/3$。 [固定信道与输入符号对照](replay/ch39-hopf-holonomy-channel.md#固定替换信道的循环读数对照)

在同一个相关相位信道中，单态原始 Bell 标定与正负本征态均衡的零循环读数，要求共同经典泡利表容差至少为 $\max(0,1-2\varepsilon)$，且可取等。等概率输入四个 Bell 标签并记录输入与输出的 XOR 时，零记录在所有噪声权重下相容。 [两种 Bell 标定的推导与复算](replay/ch39-hopf-holonomy-channel.md#同一相位信道的两种-bell-标定)

对符号校正的泡利读数，均匀输入四种 Bell 态并记录标签 XOR，可为任意固定双比特完全正保迹信道生成一张共同泡利表。每个非均匀输入律都有一个相关相位信道，在两个循环方向上检验出不相容。 [采样条件、推导与复算](replay/ch39-hopf-holonomy-channel.md#均匀-bell-输入与共同泡利表)

非均匀 Bell 输入下，某个双比特相位旋转可让两组局部泡利律和 Bell XOR 律本身排除共同表。设活跃 Bell 标签对的输入质量为 $M>1/2$，该旋转族的最大校准差为 $(2M-1)^2/(4M)$。 [标定不等式与精确复算](replay/ch39-hopf-holonomy-channel.md#非均匀-bell-输入的标定不相容)

《Omega 统一论》所引独立复算程序、数据与输入说明亦在 [replay/](replay/) 维护，可在实验仓中独立复算。[六段路径的有限数值证书](replay/route-readout-certificates/README.md)列出原始零点表、摘要和运行依赖。[三次原生调用的有理证书](replay/native-three-query/README.md)给出自适应正确率严格超过并行策略的整数见证和四项离线复算。

在素数钟双侧门的深度判别中，对胜出三维稳定子码作群平均，最优输入概率严格为正且唯一。[稳定子基概率唯一性的证明](replay/route-readout-certificates/query-notes/stabilizer-probability-uniqueness.md)

闭盒计数程序 [ch07-closed-box-replay.py](replay/ch07-closed-box-replay.py) 使用 Python 3 和 python-flint 0.8.0。[三荷极小极大区间复算](replay/three-charge-minimax-interval.py) 使用 python-flint 0.9.0，分别以 256 位和 320 位精度核对同一区间。运行 [Regge 反射条带界](replay/regge-reflection-strip-bounds.py) 时，从 `replay/` 目录执行，环境还需 NumPy 和 SymPy。

2026 年 11 月 21 日，Lean FRO 与 Mathlib Initiative 联合确认了 Levent Alpöge 的黎曼猜想形式化命题与证明。trureturing 移植了该证明，并以 `D5/S3/Zeros/GRH.riemannHypothesis` 冻结经典黎曼猜想。这里直接使用黎曼 ζ 函数的每个非平凡零点都在临界线 $\Re s=1/2$ 上的结论。有限算术证书仍使用各自指定的零点编号与高度包围。全谱推导另用所列显式公式、频率条件与一致估计，物理模型的输入与匹配条件见各节。[Lean 与 Mathlib 联合声明](https://leanprover-community.github.io/blog/posts/riemann-hypothesis/) · [trureturing 冻结声明](https://github.com/the-omega-institute/trureturing/blob/51b3225a38a341ff6436cd5f8851868f0d52d311/D5/S3/Zeros/GRH.lean#L17)

| 可判定的问题 | 模型内结论 | 证明与复算 |
| --- | --- | --- |
| 从高斯零点谱尾的带噪实值读数可用多窄的载波范围联合恢复截距和增益？ | 当 $z\ge10^8$ 且 $0<d\le10^{-8}$ 时，在 $h=b+gc$ 的先验下，$0.007900z$ 有不可辨识见证。在 $0.007968z$ 处，截距与增益误差分别小于 $0.027/z$ 和 $0.0453/z$。取 $0.008z$ 时另需至多 14 次实读数。 | [联合计时与系数误差复算](replay/native-prime-tail-readout/native-prime-tail-joint-timing.py) · [十四次读数复算](replay/native-prime-tail-readout/native-prime-tail-14-readings.py) · [四阶混叠复算](replay/native-prime-tail-readout/native-prime-tail-degree-four-alias.py)。在该目录运行 `python3 -B native-prime-tail-joint-timing.py`。 |
| 登记起点、终点及总时长后，两次 Hopf 高度读数能在多大的速度区间区分一转和二转？ | 最低速度归一为一、每次高度误差至多 $1/20000$ 时，速比 $6.3601$ 已复算覆盖 128 组匹配。在速比 $6.36$、注册时长 $21/25$ 时，成功策略的首读剩余时长必须落在 $(0.33375,0.3343)$，已验证的首读取 $0.33412$。 | [6.3601 时刻表](replay/native-seam-two-height/native-seam-turn-height-variable-first-6.3601-plan.json) · [临近终点的首读障碍](replay/native-seam-two-height/native-seam-turn-near-finish-obstruction.py) · [另一首读障碍](replay/native-seam-two-height/native-seam-turn-early-reading-obstruction.py)。 |
| 共用同一个 Hopf 终点时，能否按重叠触发一次高度读数来区分一转与二转？ | 沿共同终点测量连续射影重叠，在归一化弦量首次到达 $0.16$ 时读取高度。弦量误差至多 $0.01$、高度误差至多 $0.02378$ 时，正向规则覆盖全部 128 组匹配。若在末段启动，同一射影阈值可容许高度误差 $0.0475$。 | [首次越过复算](replay/native-seam-two-height/native-seam-first-hopf-overlap.py) · [全部交叉点和二分判别复算](replay/native-seam-two-height/native-seam-hopf-all-crossings.py) · [末段触发与物理时间复算](replay/native-seam-two-height/native-seam-terminal-overlap-trigger.py)。 |
| 两类原生 Hopf 路径在空间中相距多远？ | 128 组配对中，保序固定端点时的最小欧氏 Hausdorff 距离为 $0.8117678744056049\ldots$，恰有 32 个恒等对齐取到。任意仿射变换下，从二转像到变换后的一转像的有向距离仍大于 $0.05573$。弦量窗口 $[0.145,0.175]$ 内的任意交叉点允许高度误差 $0.012$。 | [精确最小值复演](replay/native-seam-two-height/native-seam-hopf-exact-minimum.py) · [任意仿射变换下界复演](replay/native-seam-two-height/native-seam-hopf-two-plane-bound.py) · [弦量窗口复演](replay/native-seam-two-height/native-seam-hopf-all-crossings.py)。 |
| 原生一转和二转在二维投影或保序重计时下能否重合？ | 即便两条路径分别选择以球心为原点的正投影视角，投影有向距离仍大于 $0.0000102247$。一维高度的值域在 128 对中的 64 对完全相同。保留时间次序后，两类配对的最小一致误差约为 $0.13665059$ 和 $0.23691492$。 | [原界与重计时复演](replay/native-seam-two-height/native-seam-hopf-orthographic-bound.py) · [改进的纬度区间复演](replay/native-seam-two-height/native-seam-hopf-orthographic-sharp-latitude.py)。 |
| 连续高度商能否保留末端对数重叠？ | 每对二转的末端及最后接点高度相同，逐点重建末端对数重叠的最大绝对误差大于 $0.04673800$。仅比较保序重计时后的对数重叠，128 对仍各相距至少 $0.0175$。 | [三次相位域与 Arb 复演](replay/native-seam-two-height/native-seam-height-quotient-overlap.py)。 |
| 有界有理相位的范数平方类能否用谱时钟稳健恢复？ | 一个原生双侧门和两条固定参考轴给出两个有限的归一化对数重叠。与已有 Gaussian 谱登记相接时，坐标上限为 $B$ 的配对读数所需载频为 $B^2$ 量级，单个未倾斜参考为 $B^3$ 量级。 | [原生门及精确间隔复演](replay/native-seam-two-height/projective-norm-parity-two-clock-replay.py)。 |
| 有理 Hopf 纤维保留哪些范数素数位？ | 它保留模四余三素数的赋值奇偶位。一个及两个固定坐标轴时钟所需 Gaussian 载频为四次量级，三轴在同时校准的先验下为二次量级。 | [标量、Pell 与向量见证](replay/native-seam-two-height/rational-hopf-inert-norm-replay.py)。 |
| 一转与二转的局部范数奇偶次序何时不同？ | 两组登记三次相位上，素数 23 区分两种弧段在任意小开区间内的切点奇偶性，覆盖 128 组匹配。 | [精确弧段余弦与模 23 复演](replay/native-seam-two-height/native-seam-prime-23-leg-order.py)。 |
| 两个登记旋量端点之间，最小分母的共同切点是什么？ | 重心参数 $1/6$ 在两相位上都区分弧段的素数 23 奇偶，任意分母至多五的开区间参数都无法做到。相对于起始端点的归一化对数重叠间隔大于 $0.0037$。 | [模 529 与有理读数间隔复演](replay/native-seam-two-height/native-seam-prime-23-marked-cut.py)。 |
| 能从终点回读而无需接点信号时，如何区分一转与二转？ | 两相位分别监测固定旋量投影并从终点反向首次触发。理想切点在素数 23 上的赋值奇偶不同。触发误差至多 $0.03$、末端 Hopf 对数重叠误差至多 $0.045$ 时，一次对数读数覆盖全部 128 对。 | [模 529 与区间复演](replay/native-seam-two-height/native-seam-prime-23-terminal-trigger.py)。 |
| 只能正向遍历时，能否读取同一个素数 23 切点？ | 起点一次读数即可选定相位。绝对旋量重叠在一转穿越一次，在二转穿越两次。以至多 $0.004/k$ 的时间间隔采样，单次误差 $0.01$ 仍可准确计数。若读末端对数重叠，最后一次穿越的报告恢复理想切点的奇偶性。 | [相位和穿越次序复演](replay/native-seam-two-height/native-seam-prime-23-forward-trigger.py)。 |
| 仅用单条 Hopf 轴，能否定位同一个素数 23 切点？ | 登记起终方向后反向回读。在弦量首次达到 $0.001$ 时取一次高度，六个互不相交的报告带选出原旋量超平面的精确切点。弦量误差 $10^{-5}$、高度误差 $0.0005$，覆盖全部 128 对及未知相位。 | [三次域、局部赋值与读数区间复演](replay/native-seam-two-height/native-seam-prime-23-hopf-pilot.py)。 |
| 同一条 Hopf 轴能否正向选择素数 23 切点？ | 弦量首次降到 $0.16$ 时读一次高度，再按六个报告带选择末段切点。弦量误差 $0.001$、高度误差 $0.01$ 时覆盖全部 128 对与两组未知相位。正反两表的奇赋值支持只涉及 $11$ 与 $23$ 上方的各一个位置，仅 $23$ 上方的指定位置区分每一对。 | [正向选点与赋值支持复演](replay/native-seam-two-height/native-seam-prime-23-hopf-forward.py)。 |
| 需要多少档正的精确弦量阈值？ | 两相位的全部 128 对恰需三档，覆盖第 $(1,2)$、$(3,5)$ 和 $(4,6)$ 行。二进估值排除单一偶档，素数 23 的奇偶要求另设奇档。三档仍只在 11 与 23 上方的指定位置有奇惰性赋值。 | [三档构造与二进下界复演](replay/native-seam-two-height/native-seam-prime-23-hopf-three-levels.py)。 |
| 单次先导高度可以容许多大误差？ | 先导弦量 $0.318$、弦量误差至多 $0.001$ 时，三档切点覆盖全部 128 对。统一高度界为 $0.0895$，利用已登记的终点方向时为 $0.1075$。 | [首次穿越、高度余量与终点分类复演](replay/native-seam-two-height/native-seam-prime-23-hopf-three-level-pilot.py)。 |
| 单轴 Hopf 读数预测合法下一门时，还需保留多少相位信息？ | 严格锐角可达轨道上，登记相位已知时最坏恰需 2 比特，两相位均可能时需 3 比特。同一公共合法门区分最大纤维内所有射线。另有八输入共用一个手性整数词的实例。 | [轨道复演](replay/native-seam-two-height/native-seam-hopf-phase-tag.py) · [整数词复演](replay/native-seam-two-height/native-seam-hopf-phase-tag-integer.py)。 |
| 怎样用最少的合法续接门恢复定向旋量？ | 已知相位需要 2 个备选公共锐角地址，未知相位需要 4 个。给定初始方向，下一方向的欧氏误差半径分别为 $\sqrt{1-4u^2}$ 与 $\sqrt{4u-3/2}$。 | [地址表和锐界复演](replay/native-seam-two-height/native-seam-hopf-phase-probe.py)。 |
| 有限校准窗口内如何登记初始 Hopf 方向？ | 对数重叠在 $[0,1]$ 内有效且窗外任意误报时，30 个方向恰需 2 次自适应读取或 3 次固定读取。复演验证参考方向与误差余量。 | [方向登记复演](replay/native-seam-two-height/native-seam-hopf-spectral-bootstrap.py)。 |
| 有可靠超窗标记时，恢复两相位的射线要读几次？ | 使用两个固定参考，门前和门后各读一次，覆盖全部 144 条射线。严格锐角公共门表恰需四个地址。 | [28 种首读情形及下界复演](replay/native-seam-two-height/native-seam-hopf-flagged-recovery.py)。 |
| 种子斜率未知时，固定参考还能识别射线吗？ | 在 $[0.3742,0.3779]$ 上，两次读数仍区分所有登记标签。若还要恢复实际斜率，理想读数最坏恰需三次。精确射影状态的锐角漂移半径是 $\pi/8-\arctan u$。 | [轨道、区间与漂移半径复演](replay/native-seam-two-height/native-seam-hopf-flagged-stability.py)。 |
| 在射线合流前的完整角区间内，最少读几次？ | 理想数值与可靠超窗标记下，只用一次公共锐角门，联合恢复射线标签与种子斜率最坏恰需 3 次。平面内 $\pi/8$ 投影区分坐标方向与短对角弧。 | [几何前提与 192 种轴向分支复演](replay/native-seam-two-height/native-seam-hopf-intrinsic-recovery.py)。 |
| 三读协议能抵抗多少带符号重叠误差？ | 离射线合流角保留 $\epsilon$，若校准读数误差 $\eta\le\epsilon/200$ 且超窗标记可靠，三次读取仍恢复轨道标签。角度误差至多 $3\eta$。 | [全分支误差余量复演](replay/native-seam-two-height/native-seam-hopf-three-read-noise.py)。 |
| 平面输入的四个候选输出能增大三读误差余量吗？ | 全部 384 个平面输入与公共门组合给出两对正交的反足方向。从登记方向选固定末读参考，带符号重叠误差预算增至 $0.55\epsilon$。 | [输出几何及全区间误差界复演](replay/native-seam-two-height/native-seam-hopf-refined-three-read-noise.py)。 |
| 可靠超窗标记能增加多少余量？ | 三读和一次公共锐角门容许 $1.02\epsilon$ 的带符号误差。已知轴向输入且只剩一次末读时，误差上确界有闭式，锐渐近系数为 $1.116936$。 | [全协议及轴向末读界复演](replay/native-seam-two-height/native-seam-hopf-flag-minimax.py)。 |
| 接近合流时数值误差必须趋零吗？ | 若已知角度距离合流点在 $(0,0.0005]$，三次读取和一次公共锐角门可容忍恒定数值误差 $0.0005$。可靠窗边标记区分对角线两侧；留有余量时允许窗边不确定带半宽 $1.36\epsilon$。 | [窄角窗复演](replay/native-seam-two-height/native-seam-hopf-near-collision-flags.py)。 |
| 不依赖超窗标记时，合流前的最优三读误差是多少？ | 近合流角窗内，首读可任意误报，仍可用两次前读、一次公共锐角门和一次末读恢复 144 个标签。误差上确界有闭式，锐渐近系数为 $1.412799$。 | [数值读数及三读锐界复演](replay/native-seam-two-height/native-seam-hopf-numeric-only.py)。 |
| 无超窗标记的完整角度缓冲区能否统一恢复？ | 两次前读和一次公共锐角门后的末读，在全缓冲角区间内容许 $0.4\epsilon$ 的带符号误差。三读上界的锐渐近系数约为 $1.022811$，与构造界之间仍有间隙。 | [完整缓冲角区间复演](replay/native-seam-two-height/native-seam-hopf-numeric-full-range.py)。 |
| 全角窗的数值误差界还能提高多少？ | 缓冲余量自适应第二参考，把统一构造界提高至 $0.675\epsilon$。全部余量下轴向末读精确上界为 $E(\epsilon)$，归一化上界严格递增、下确界约为 $1.022811$。 | [自适应构造](replay/native-seam-two-height/native-seam-hopf-numeric-adaptive-full.py)、[轴向最优公式](replay/native-seam-two-height/native-seam-hopf-numeric-axial-full.py)。 |
| 完整角窗无标记数值采集的精确极限是多少？ | 三读逐余量的锐误差上确界恰为轴向平衡值 $E(\epsilon)$，最大统一系数 $1.0228114867\ldots$ 可达。四读达到任意次数读取和公共门的锐误差上确界 $\sin(2\epsilon)$。两份逐格 Arb 证书分别覆盖 7260 个矩形。 | [三读精确复演](replay/native-seam-two-height/native-seam-hopf-numeric-pointwise-final.py)、[四读精确复演](replay/native-seam-two-height/native-seam-hopf-numeric-four-read.py)。 |
| 直接以 Gaussian 对数截距误差计量能否提高三读锐界？ | 完整角窗内，轴向单读的两对对数间距平衡给出三读逐余量精确上确界，合流归一化系数 $0.3066222921\ldots$。新 7260 矩形门前证书在 $0.33\epsilon$ 截距误差下成立。 | [轴向最优公式](replay/native-seam-two-height/native-seam-hopf-log-axial-optimum.py)、[全区间证书](replay/native-seam-two-height/native-seam-hopf-log-pointwise.py)。 |
| 四读对数误差界和不限次数的上确界是什么？ | 四读可达 $1.3\epsilon$，7261 矩形证书严格通过。不限有限读取次数的精确上确界为 $G(\epsilon)$，合流归一化系数 $2.5276582243\ldots$。 | [四读证书](replay/native-seam-two-height/native-seam-hopf-log-four-read.py)、[普遍上界及两条带常数](replay/native-seam-two-height/native-seam-hopf-log-unrestricted.py)。 |
| 四读在合流极限可达到不限次数的误差系数吗？ | 四读归一化锐极限为 $T=2.5276582243\ldots$，同不限次数上界；任一固定非最大正余量均有严格间隙。复用首余量单元的 220 个报告格与 231 对同中心候选。 | [锐极限及有限间隙复演](replay/native-seam-two-height/native-seam-hopf-log-four-collision-limit.py)。 |
| 有限余量下两次轴向末读的精确误差上界如何计算？ | 闭式二次方程上包络 $U(m)$ 在 $\epsilon\ge\epsilon_c\approx0.01058652$ 时与两条带单读精确值 $K(m,M)$ 相等。小余量给出规则中心分离参考族的优化及认证上下界。 | [两次轴向末读复演](replay/native-seam-two-height/native-seam-hopf-log-axial-two-read.py)。 |
| 轴向两末读的对称中心上包络在合流二阶仍锐吗？ | 利用首读超窗候选与反射候选，排除 $a\ge0.974,\gamma\ge0.752$ 的合流锐策略，二阶亏损下界提高至 $45.79536428\ldots$。 | [二阶严格改进复演](replay/native-seam-two-height/native-seam-hopf-log-axial-asymptotic-upper.py)。 |
| 最大角余量附近可否提前应用公共门提高四读对数保证？ | 416 报告分支及严格门重叠证书在 $[r_*-0.0003,r_*]$ 内允许绝对误差 $1.95r_*$，门可早于输入方向唯一登记。 | [决策树及复演](replay/native-seam-two-height/native-seam-hopf-log-endpoint-four-tree.py)。 |
| 直接对数三读和四读 Gaussian 频谱成本如何比较？ | 认证方案中三截距使用较少实数读取，四截距在截止下限以外使用较小总截止高度，合流极限下总截止高度及累计零点计数的三/四比为 $6.18266746\ldots$。 | [直接对数频谱成本复演](replay/native-seam-two-height/native-seam-hopf-direct-log-spectral-cost.py)。 |
| 非负素数幂平滑窗口的最优谱误差首项常数是多少？ | 361 系数傅里叶对偶与 4096 零点分段积分严格给出 $0.9104359<\inf_g A_g<0.92445$。连续傅里叶可积类达到最小值，傅里叶非负光滑子类下确界恰为 1。 | [双侧范数证书](replay/prime-smoothing-sharp-norm-bracket.py)。 |
| 素数平滑范数的变分极值与实际零点尺度优化能否统一？ | 傅里叶符号给出可达对偶；允许窗口随宽度变化时，实际零点谱范数优化具有精确两项渐近式 $\inf_g wK_g(w)=A_*\log(1/w)+B_*+o(1)$。四次核混入 $1/30$ 后严格改善抛物线，认证上界 $0.924344$。 | [变分核数值证书](replay/prime-smoothing-parabola-variational.py)。 |
| 素数平滑的独立零点误差与相干重数均方如何优化？ | 对计重独立圆对称误差，最优能量为 $wJ=\tfrac12\log(1/w)+(1-\gamma_E-\log(4\pi))/2+o(1)$，松弛首项极小窗为箱形。保留重数平方时，RH 与 Montgomery 带限定理给出相干最优首项系数的上下界 $1/2,2/3$。 | [均方系数复算](replay/prime-smoothing-rms-optimization.py)。 |
| 多中心共享素数谱误差的相对时钟读数如何最优？ | 精确差分窗来自有限 Dirichlet 链。$k$ 阶差分极小值为 $[(\tau-\rho)S_{q,k}+\rho S_{q+1,k}]^{-1}$，联合相合极限的归一化最优系数为 $(2k)!(2k+1)!/[2^{2k+1}(k!)^2]$。相干重数最优带限上界 $1.327499296320588\ldots$。 | [精确差分链与 Arb 系数复算](replay/prime-smoothing-differential-clock.py)。 |
| 全程钟与两只独立半程钟的有限素数谱相位误差怎样控制分布与方差？ | 计重谱 CDF 能量一致控制 Wasserstein 距离。全谱方差缺陷的锐常数为 $2/\pi$，有 Bessel 密度等号见证；有限相位选择的对数阶 probes 与插值给出二阶采样间距余项。 | [相位探针与锐常数复算](replay/prime-spectral-clock-subdivision-stability.py)。 |
| 冻结零点的完整投影律如何恢复 Hopf 端点分布？ | 球谐带宽 $L$ 的精确最少轴数为 $2L+1$。累计分布的全轴平方奇异值为 $[(2\ell-1)(2\ell+1)(2\ell+3)]^{-1}$。随机 $O(L\log L)$ 轴及每轴 $O(L)$ 个选定纵标给出 $O(L\delta)$ 直接相位稳定界。 | [精确 Legendre 与最小轴方案复算](replay/hopf-spectral-projection-tomography.py)。 |
| 原生双侧 Hurwitz 轨道的旋子投影律可恢复多少角向信息？ | 四元数球完整带宽 $L$ 的最少任意轴数为 $(L+1)^2$；原生十二射影轴的全阶 Gram 谱可解析。完整双侧轨道所需最少标定种子为 $(\lfloor L/12\rfloor+1)^2$，四枚种子的十二阶累积秩为 144、167、168、169。 | [旋子径向能量、原生谱与双侧秩复算](replay/spinor-spectral-projection-tomography.py)。 |
| 等终点的原生一次门与两次门混合何时能由中途相位区分？ | 任意 65 情形混合的有符号、射影原生观测秩分别为 58、40，但空闲概率由一个精确迹差唯一确定。终门已知时，全部 64 个终门均可用通用三条有符号轴或四条射影轴恢复十一种混合，Gram 下界 $3/10$。 | [精确混合秩与相位读数证书](replay/native-midpoint-mixture-phase.py)。 |
| 三步及长原生路径的时序联合信息如何从共同零点相位恢复？ | 任一登记三步终门有 1224 种路径，完整中间边际后仍有 1097 维核。严格锐角见证拥有相同逐步及总钟律。共同 549 对相位达到已知边际的最少数量；1024 对相位在终门0的归一化最小奇异值认证超过 0.169。 | [路径图、锐角钟律、精确模秩与量化 Gram](replay/native-three-step-path-mixture.py)。 |
| 完整有序几何钟与状态边际是否确定严格锐角路径混合？ | 全部 64 个终门中 44 个仍有不可辨核，最大维数 19。十对共同联合相位达到必要最少数，已知基础律时归一化奇异下界 0.01，基础律含误差时合并矩阵奇异下界 0.001。 | [完整钟向量核与稳定证书](replay/acute-ordered-clock-equivalence.py)。 |
| 可否直接由有限零点相位恢复严格锐角路径的三项基础钟律与状态边际？ | 单个状态边际最少22个复相位，单个有序钟律理想频率最少239个。384个固定联合钟频率给出全64终门归一化增益大于1/5。将基础律乘64后，原十对相位合并增益大于0.037。 | [状态边际](replay/acute-state-marginal-phase-recovery.py) · [有序钟律](replay/acute-ordered-clock-phase-frame.py) · [带权联合证书](replay/acute-weighted-joint-phase-recovery.py)。 |
| 完整无源等价与固定 Hopf 联络分别能恢复哪些路径信息？ | 圆球无源轨道和两边缘在 28 个终点仍有歧义。两根正交轴的 19 个交叉矩达到最少实读数。固定 Hopf 联络后端点稳定子平凡，中腿带符号联络的十个复相位提供信息最少的恢复，并核验全部 64 终点和三个轴。 | [无源轨道](replay/acute-heap-orbit-recovery.py) · [Hopf 交叉矩](replay/acute-hopf-cross-moment-recovery.py) · [联络频谱](replay/acute-hopf-contact-phase-recovery.py)。 |
| 无向中腿联络矩在圆球轨道读数带噪时能否恢复路径？ | 完整轨道律和两项状态边缘留下至多二维歧义，二阶和四阶无向联络矩达到所需测量数下界。同权带噪测量的最小增益大于 1/230。几何商可仅凭轨道律与边缘稳定恢复。 | [无向矩](replay/acute-heap-orbit-contact-moments.py) · [商空间](replay/acute-heap-orbit-quotient-stability.py)。 |
| 同一圆球轨道中的两条路径通过什么转角相联？ | 固定两端点后，全部 96 对的稳定子主角等于端点夹角的补角。共同轴 (7,-8,0)/√113 将每对的无向接触平方分离超过 1/41，同时给出两矩增益大于 1/63。 | [端点旋转与观测轴](replay/acute-heap-orbit-pair-angle.py)。 |
| 能否用实际临界线纵坐标的两个实读数恢复无向联络残差？ | 角频率 248/5 和 356/5 的两个余弦在全部终点的余核上增益大于 3/4。取宽度 1/50000 并移至最近零点，增益仍大于 37/50，且可处理带噪分类读数。 | [两个零点余弦读数](replay/acute-heap-orbit-two-zero-readouts.py)。 |
| 圆球轨道概率本身可否由临界线联合相位恢复？ | 该有限模型的五个有符号内积确定所有轨道类，最大支撑为 537。448 组联合傅里叶频率的归一化增益大于 11/50，移至实际零点后仍大于 1/10。 | [轨道概率频谱](replay/acute-heap-orbit-spectral-law.py)。 |
| 改变探针后，五个有序内积仍能确定原生三门路径的取向吗？ | 每终点三对路径在所有探针上重合，源于互补平面上的旋转。登记探针弦距小于 1/1240 时内积仍确定取向，同时存在严格锐角的反例族。 | [探针取向刚性](replay/acute-heap-orbit-probe-rigidity.py)。 |
| 登记探针距离最近的取向失效有多远？ | 精确球面梯度证书保证弦距 0.005245 内取向可定，且锐角路径目录保持不变。弦距小于 0.005268 处有严格锐角的相反取向反例。 | [探针半径证书](replay/acute-heap-orbit-probe-radius.py)。 |
| 最近的取向失效探针能精确给出吗？ | 全部 32 个近碰撞候选都落在同一个二次锥上。该锥在单位球上的唯一最近点距登记探针约 0.00526781123979，终点 3、19、44、60 各有四对严格锐角路径的有向体积反号。 | [精确首次失效证书](replay/acute-heap-orbit-first-failure.py)。 |
| 首次丢失的取向能用临界线零点恢复吗？ | 已知无向 Gram 分布时，两个复读数达到四维取向余核的下界，在整个已验证的失效曲面片段上增益大于 16/125。另给任一中间状态边缘分布后，最近失效点只需一个复读数。 | [精确分类与临界线证书](replay/acute-heap-orbit-first-failure-spectral.py)。 |
| 首个二次曲面之外最近的取向失效在哪里？ | 在弦距 0.021 的球内，首个曲面之外只有一个严格锐角的失效点，距登记探针约 0.02057459136442。终点 23、40 各有一个异号分裂类。 | [精确消元与球算术复算](replay/acute-heap-orbit-next-failure.py)。 |
| 同一对临界线零点能否恢复第二个失效曲面上的取向？ | 第二个二次曲面距登记探针约 0.02371307284487，四个受影响终点各有四个异号分裂类。两曲面的相位标签分别恒定，同一对复读数在第二片段的增益大于 23/100。 | [二次曲面分类与一致增益](replay/acute-heap-orbit-second-quadric.py)。 |
| 能否直接由平滑素数幂复读数恢复路径取向？ | Guinand–Weil 显式公式把同一组频率读数写成可复算的素数幂和。已知无向 Gram 分布时，两个曲面片段上的未归一化增益分别超过 0.45 和 0.82，孤立失效点仅用一个频率便超过 0.86。 | [显式公式、算术尾界与取向增益](replay/acute-heap-orbit-prime-window.py)。 |
| 四个异号分裂类的双频恢复能获得多大增益？ | 两个复频率的最优平方增益介于 1.08849 和 1.08850，且在宽度 1/50000 用两段实测 Hardy Z 异号区间认证实际频率。 | [双频增益与临界线零点](replay/acute-heap-orbit-orientation-frequency.py)。 |
| 每次 Gaussian 截距采集需要多少真实读数？ | 在 $z\ge10^8$ 的有效截距窗内，两点载频搭配基三点，11 个实数读取（截止下限处）即可达 $0.0204/z$；纯两点 10 次读取达 $0.027822/z$。 | [载频相位提升及读数成本](replay/native-prime-tail-readout/native-seam-gaussian-carrier-schedule.py)。 |
| 有理 $X>1$ 处的完整积分余项与临界线标量迹，能否不使用零点目录作有理区间求值？ | 书面算法对每个精确有理正精度有限停机；有上限的标准库实现保留最后区间与停止状态。直接算术 $U$ 不用 RH，临界线迹识别使用 RH，不产生相位态或制备操作。 | [完整有理界、停止证明与复放说明](replay/catalogue-free-scalar/README.md) · [历史四例](replay/catalogue-free-scalar/witnesses.json) |
| 在闭条带 $1/8\le\Re s\le7/8$ 内，能否不用零点目录以纯有理 Euler–Maclaurin 公式包围任意有理点的 ζ 值？ | 书面余项调度与正对数、Taylor 界对每个有理正精度有限停机；有显式阶数、项数和位数上限的参考实现返回完整证书或资源状态。点值不使用 RH 或单根性，不提供整边计数、原生证书或物理制备；实际执行证据须单独观察。 | [公式、完整证明、严格证书合同与复放说明](replay/rational-em-zeta/README.md) |
| 内条带中的整个有理矩形，能否由一个中点证书得到可复放的 ζ 像包围？ | 中点误差加独立导数界控制整盒；点值与37步几何预算分开。最终25项测试已实际通过；四次CLI与四次公开API复放确认三个成功整盒和一个cap18无证书诊断，保留原21项及新增4项缺陷回归的RED/GREEN记录。排零仅是像包围的严格坐标判据，不数零，也不提供原生或物理制备。 | [整盒证明、严格合同、预算与有限复放结果](replay/rational-contour-box/README.md) |
| 是否有平方范数、实匹配成立但有理匹配全被排除的输运？ | 在一个显式平方范数上，64 个结式均无有理线性因子，129 个见证素数认证联合群 $S_{48}^{64}$。 | [平方范数见证](replay/waist-four-four-runge/waist-four-four-square-conic-specialization.py) · [模素数群证书与原有输运见证](replay/waist-four-four-runge/waist-four-four-specialized-product.py) · [同余进程模数](replay/waist-four-four-runge/waist-four-four-square-conic-progression.py) |
| 短弧先行正安置的三对五有理目标还能在哪些局部处缩小？ | 模 121 排除 528 个带符号目标球中的 18 个。431 处的三个空纤维与既有筛耦合，排除正半径 $(+,+,-)$ 分支中的 1240 个共享周期类。 | [11 进提升回放](replay/waist-four-four-runge/waist-three-five-eleven-lifts.py) · [431 耦合回放](replay/waist-four-four-runge/waist-three-five-mordell-431.py) · [11 进有理像](replay/waist-four-four-runge/waist-three-five-eleven-projection.py) |
| 平方输运范数的共享素数受哪些二次特征限制？ | 在一个分裂素数的两个高斯嵌入处排除 32 个代表分量各一个标记。129 个分裂素数另外给出满秩的 256 列二次特征矩阵。 | [共同素数](replay/waist-four-four-runge/waist-four-four-square-norm-frobenius.py) · [Kummer 秩](replay/waist-four-four-runge/waist-four-four-kummer-rank.py) |
| 四对四腰面配对的共享素数有哪些精确估值？ | 双向高斯对角回放核对首控制的估值关系。在 128 条有效分支上，对侧控制的二次关系给出精确三阶估值。 | [高斯对角](replay/waist-four-four-runge/waist-four-four-complex-diagonals.py) · [双向对角](replay/waist-four-four-runge/waist-four-four-double-diagonal.py) · [对侧控制](replay/waist-four-four-runge/waist-four-four-opposite-affine-valuation.py) |
| 四对四的两项首控制能否恢复有符号输运？ | 32 个标记成分在控制平面上双有理，输运可由 Sylvester 余子式恢复。控制像的双次数为 (52,52) 或 (50,50)。固定低次数关系给出有效有限切片，对侧平方因子给出联合高度盒计数。 | [输运恢复证明](replay/waist-four-four-runge/waist-four-four-fixed-rational-control-relation.txt) · [101 进秩复算](replay/waist-four-four-runge/waist-four-four-control-fibre-rank.py) · [对侧控制计数](replay/waist-four-four-runge/waist-four-four-opposite-square-part-count.txt) |
| 有理四对四能否采用低高度首角偏移？ | 704 个精确结式排除约分高度至多四的非零有理偏移。长弧先行负安置还排除模 31 的两类偏移。模 59 对 32 个标记分量排除 529 对分量与剩余类。 | [首角偏移证明](replay/waist-four-four-runge/waist-four-four-fixed-first-offset.txt) · [有理消元](replay/waist-four-four-runge/waist-four-four-fixed-first-offset.py) · [射影同余](replay/waist-four-four-runge/waist-four-four-offset-residues.py) |
| 四种四对四安置能否共同排除一个首角偏移剩余类？ | 七个惰性素数各排除若干代表分量，合计覆盖 32 个分量。所有安置均排除偏移 345133139233 模 5876101180163 的剩余类。 | [同余证明](replay/waist-four-four-runge/waist-four-four-offset-crt.txt) · [射影回放](replay/waist-four-four-runge/waist-four-four-offset-crt.py) · [32 项证书](replay/waist-four-four-runge/waist-four-four-offset-crt-witness.log) |
| 四对四首角偏移投影的次数与群是什么？ | 32 个分量的特征零次数为 68、72、84、88，每个投影的算术与几何群均为相应满对称群。 | [次数证明](replay/waist-four-four-runge/waist-four-four-offset-degree-bound.txt) · [特征零复算](replay/waist-four-four-runge/waist-four-four-offset-degree-bound.py) · [群证明](replay/waist-four-four-runge/waist-four-four-offset-monodromy.txt) · [群回放](replay/waist-four-four-runge/waist-four-four-offset-monodromy.py) |
| 四对四能否有约分高度至多 32 的非零首角偏移？ | 32 个代表分量上的 1272 个新坐标偏移经模筛后留下 1334 个特征零切片。首控制的结式无有理根。 | [高度 32 证明](replay/waist-four-four-runge/waist-four-four-offset-height-sieve32.txt) · [精确回放](replay/waist-four-four-runge/waist-four-four-offset-height-sieve.py) · [复算结果](replay/waist-four-four-runge/waist-four-four-offset-height-sieve32.log) |
| 四对四相反控制的两项二次读数能共享哪些平方自由核？ | 三组分别恰有 4、4、8 类有理核。中间组另有四个处处局部可解的覆盖，对应同一个非零 Tate–Shafarevich 类。 | [证明](replay/waist-four-four-equal-square-kernel.txt) · [回放](replay/waist-four-four-equal-square-kernel.py) · [局部与有理读数](replay/waist-four-four-equal-square-kernel.log) |
| 四对四的偏移范数剔除共享输运素数后能限制什么？ | Gaussian 特殊纤维给出剩余偏移范数对输运高度的有效幂界，覆盖 32 个标记成分。四个次数代表还给出剩余范数至多两个奇素因子时的有效枚举。 | [除子与高度证明](replay/waist-four-four-runge/waist-four-four-offset-exceptional-fibres.txt) · [算术回放](replay/waist-four-four-runge/waist-four-four-offset-residual.py) · [特殊纤维四例](replay/waist-four-four-runge/waist-four-four-offset-exceptional-fibres-samples.log) |
| 偏移剩余范数的两奇素数枚举覆盖多少分量？ | 32 个特征零高斯纤维全部通过。扣除固定除子后的基点和无穷远接触均为零，交叉接触为 $48-2m$，两素数条件覆盖全部代表。 | [完整复算](replay/waist-four-four-runge/waist-four-four-offset-exceptional-fibres-full.log) · [证书](replay/waist-four-four-runge/waist-four-four-offset-exceptional-fibres.txt) |
| 任一首控制的剩余范数能限制四对四输运吗？ | 32 个分量均可用任一臂中至多七个不同奇素因子有效枚举，其中八个分量可放宽至八个。两首控制范数的公因子至多含一个奇素数时也可有效枚举。 | [证明](replay/waist-four-four-runge/waist-four-four-offset-arm-residual.txt) · [精确回放](replay/waist-four-four-runge/waist-four-four-offset-arm-residual.py) · [核验结果](replay/waist-four-four-runge/waist-four-four-offset-arm-residual.log) |
| 首控制范数的公共公因子可含多少不同奇素数？ | 公共 Gaussian 控制点的切锥使全部 32 个分量容许七个奇素因子。首个代表的异号切锥再分裂一次，可放宽至八个。 | [证明](replay/waist-four-four-runge/waist-four-four-offset-common-tangents.txt) · [精确复算](replay/waist-four-four-runge/waist-four-four-offset-common-tangents.py) · [支撑计数](replay/waist-four-four-runge/waist-four-four-offset-common-tangents.log) |
| 第三切锥能否提高四对四公共公因子的枚举门槛？ | 32 个分量均可容许八个不同奇素因子。四个公共 Gaussian 点的 delta 贡献总和为 312。复位与相位首项给出公共素数幂的输运条件。 | [证明](replay/waist-four-four-runge/waist-four-four-offset-common-contact.txt) · [第三切锥复算](replay/waist-four-four-runge/waist-four-four-offset-common-tangents.py) · [输运首项复算](replay/waist-four-four-runge/waist-four-four-offset-common-transport-jets.py) |
| 64 个原生门的四项定向 Hopf 读数最多能分开多少？ | 四个符号轨道给出全局最优间距 $1/\sqrt 5$。同一有理轴的两次标量均值也可识别全部地址，给出精确间距 $3068/26011$。 | [分离证明](replay/native-hopf-four-channel-separation.txt) · [整数区间回放](replay/native-hopf-four-channel-separation.py) |
| 四对四匹配的复输运边界可提供多少闭支撑？ | 32 个投影纤维各有至少 10 个闭支撑。由此得到对 Cayley 范数至多九个不同素因子的有效搜索。 | [复边界精确回放](replay/waist-four-four-runge/waist-four-four-complex-boundary.py) |
| 四对四腰面配对的 Runge 边界如何分裂？ | 双向精确计算首角和输运边界，分裂分支给出至少 38 个高斯域闭支撑及总计 88 个闭支撑。 | [边界因子](replay/waist-four-four-runge/waist-four-four-runge-fibres.py) · [正规化首个边界](replay/waist-four-four-runge/waist-four-four-first-boundary-runge.py) · [分裂方向](replay/waist-four-four-runge/waist-four-four-split-runge-boundary.py) |
| 八个短原生方向的切线守卫需要多少地址位？ | 在指定的有理标定上实现 37 个掩码。六个位可编码全部掩码，单一首启用 FRACTRAN 程序在 296 种输入上执行对应查询。 | [整数回放](replay/native-short-guard-register-replay.py)，运行 `python3 experiments/ch39-omega-research/replay/native-short-guard-register-replay.py`。 |
| 少量原生端点能否与双直角的诱导路径保持同长、同钟和带符号 Spin？ | 乾门邻域与正则腰部的退化构型可用精确系数排除。对首末段采用 1155、55 的连续中段构造，两段比较中的两个原生候选都留下严格非零的二阶长度差。 | [乾门右角](replay/native-qian-two-joins-replay.py)、[腰部塌缩](replay/native-waist-double-collapse-replay.py)、[两段候选](replay/native-bridge-comparison-leg-replay.py)。从仓库根目录用 Python 3 和 SymPy 运行所链接脚本。 |
| 当首末原生门可变，比较侧能否多保留一条原生腿？ | 对乾门附近正且不等长的强段和二次尺度的正中段，64 个有序门对的全部首末槽候选均受阻。非角向公共弦已在首阶排除。角向分支的二阶长度差经精确复算排除。 | [角向弦枚举](replay/native-angular-bridge-address-scan.py)、[自动角向线性束](replay/native-automatic-angular-bridge-replay.py)、[角向偏移](replay/native-angular-offset-bridge-replay.py)。使用 Python 3 与 SymPy。 |
| 一位有噪素数标签中，哪种最能区分一次与两次正交？ | 在标记射线的无限截高秩模型中，2 至 9 个样本、任意独立翻转率小于 1/2 时，仅六符号奇偶及其补码最优。 | [全噪声区间的整数证书](replay/native-axis-order/noisy-binary-tag-all-noise.md) |
| 三峰扫描共用随机网格时，截高 20,000 会给出多少负残差？ | 用 22,491 个实际正零点，对三个相邻格点切换位置二分，认证负号概率介于 51.0816276% 和 51.0816396% 之间。 | [相位区间与 FLINT 复算](replay/ch39-prime-peak-shared-grid.md) |
| 一根有向轴何时保留素数门路径的奇偶性？ | 在三元域中，范数为负一的四元数将三坐标乘积变号。任意有限步的同一规律通过严格 Omega 的两个根重放。 | [Lean 证明与重放](replay/native-axis-order/prime-gate-parity-replay.md) |
| 一个轴线读数的各层计数能恢复哪些素数壳副本数？ | 每个终点在同壳取相同副本数时，从最高层向下可恢复任意有限非负整数序列；一条严格 Omega 定理可重放。 | [严格恢复定理与重放](replay/native-axis-order/prime-shell-recovery.md) |
| 任意两个素数高度分布，单次首败记录至少保留多少总变差？ | 在 $k$ 个可选素数的最短 Hurwitz 壳模型，保留比例的锐下界为 $2/\max_{1\le r\le k}2^r\binom{k}{r}$。六个可选素数时不交分布可达 $1/120$。 | [首败记录与层区间的有限复算](replay/native-axis-order/stopped-height-chain.py) |
| 在二十五态提升上同时保护邻接和拉普拉斯谱隙，六个隐藏模对内部热迹增加多少？ | 在 $1/4\le d\le g$，上下界在所有正热时间分别由同一组微观权取得。达到最大共同谱隙时，隐藏热迹唯一。 | [精确热迹区间与实谱复算](replay/ch39-hidden-heat-gap.md) |
| 规范三线交点能测出中心偶质量的共同倍率吗？ | 锐阈值下，对十四枚定版谱和整个电弱盒，首个中心偶阈值都在交点之上的最小整数倍率为 $23$。临界实数最大值介于 $22.5106$ 与 $22.5143$，由第 58214 枚给出。 | [临界倍率与端点复算](replay/ch39-gauge-even-multiplier.md) · [有限动量下的电弱差响应](replay/ch39-gauge-smooth-multiplier.md) · [任意正倍率的三线排除带](replay/ch39-gauge-smooth-crossing-box.md) · [任意能标与共同正倍率的全域排除](replay/ch39-gauge-finite-global-obstruction.md) · [矢量和费米子使用独立倍率时的全域排除](replay/ch39-gauge-split-center-obstruction.md) · [单独调荷二质量时的两组正耦合交点](replay/ch39-gauge-charge-selective-crossings.md) · [原生荷二质量的整数倍率窗口](replay/ch39-gauge-native-charge-two.md) · [重费米子质量的伴随场实现](replay/ch39-gauge-adjoint-charge-mass.md) · [破缺矢量陪集的临界裸质量](replay/ch39-gauge-coset-threshold.md) · [以统一耦合自洽确定伴随场真空坐标](replay/ch39-gauge-adjoint-vev.md) · [三代数相同而交汇结果相反的两片正密度时钟区](replay/ch39-gauge-coset-clock-cells.md) · [五荷同步三代的全环面面积界](replay/ch39-gauge-coset-torus-area.md) · [三代计数及规范拟合的联合面积界](replay/ch39-gauge-joint-area.md) · [有限径向刚度下联合拟合的自然密度](replay/ch39-gauge-natural-density.md) · [固定电弱输入可使用单位电导密度积分的条件](replay/ch39-gauge-input-discriminant.md) |
| 在首个中心偶阈值以前，电弱两条线相交几次？ | 十四枚固定谱上，每个允许的初始强耦合恰给两个简根。早根的弱、强逆耦合差大于 4.80，晚根上每枚谱恰有一个初值实现三线交汇。 | [两根的尺度、斜率与复算](replay/ch39-gauge-pairwise-crossings.md) · [晚根的强弱逆耦合差与初值误差界](replay/ch39-gauge-crossing-response.md) · [弱混合角与三线标定](replay/ch39-gauge-weak-mixing.md) · [联合电弱盒对标称强耦合的排除](replay/ch39-gauge-ew-box.md) |
| 逐单形脂肪度至少为 $1/16$ 时，四维周期格容许何种实际总曲率？ | 全维形状律绝对连续，支撑含 $[-153.825,2.23]$。负尾 $T<-153.825$ 有正概率，全域上界 $T<97.98$ 证明反射不对称。首个非零奇矩的阶数至多为 $15277$。 | [曲率支撑](replay/ch39-regge-shape-support.md) · [全域上界](replay/ch39-regge-global-upper.md) · [奇矩判据](replay/ch39-regge-first-odd-moment.md) · [低阶矩条件积分](replay/ch39-regge-local-moment-integral.md) · [脂肪度边界附近的真实形状积分](replay/ch39-regge-boundary-shift.md) · [相比边界的体积增幅](replay/ch39-regge-boundary-volume-excess.md) · [512 条边的条件积分](replay/ch39-regge-parity-fibers.md) · [609 条边的树积分](replay/ch39-regge-forest-integral.md) · [512 维条件区域上的负曲率界](replay/ch39-regge-equilateral-fiber.md) · [异号条件曲率与外边的扰动](replay/ch39-regge-signed-fibers.md) · [完整周期格的四链采样](replay/ch39-regge-lattice-sampler.md) |
| 全程保持牛顿标定时，能否仅移动两个截止使真空翻负？ | 三个四点布局和一个六点布局均可。全部节点可动时，最小对数平方截止位移的上下界之比小于 1.001。 | [保持牛顿读数的截止路径](replay/ch39-newton-preserving-cutoff.md) |
| 任意有限个带号截止在独立移动时多敏感？ | 按三枚可见谱得出与节点数无关的真空、曲率一阶下界及有条件的有限翻号界。单靠匹配时，两节点族的翻号半径无统一上界。 | [独立截止灵敏度](replay/ch39-independent-cutoff-sensitivity.md) |
| 从十八个普通站任意丢两站后，还能读出五荷的全部轻态吗？ | 在固定参考相位、已知双钟角和软化下，所有十六站布局的最小奇异值都大于 $5\times10^{-11}$。 | [异轨道复算](replay/ch39-distinct-orbit-erasure.md) · [同轨道复算](replay/ch39-five-charge-orbit-erasure.md) |
| 再让一条定向弦单独选门，能否达到五壳的全部原引力目标？ | 五种分边选择各自实现十式。固定末轮 (6,13) 的五壳校准门后，第十二壳两项均偏离目标。 | [五壳十式与第十二壳留出](replay/ch39-five-shell-split-bond.md) |
| 非等距截止如何改变带噪谱稳定性？ | 在共同质量帽下保留等距最优幂。无帽时，正质量参考还受最后一个采样指数约束，含无质量层时则受倒数第二个指数约束。 | [非等距输运锐界](replay/ch05-irregular-heat-transport.md) |
| 有限带噪热迹能将两座正质量塔约束到多近？ | d 个参考层在紧化坐标的输运误差有锐幂 1/(2d)，含无质量端点时为 1/(2d−1)。无界原质量仍可相距任意远。 | [热迹与谱输运](replay/ch05-heat-trace-transport.md) |
| 三个同量子数标量的厄米门户，能从背景读数恢复到什么程度？ | 三条质量曲线与一个低动量泡系数决定质量基重相位和复共轭下的等价类。固定反项后，一个背景势也能确定谱曲线，涵盖奇异门户与重根。 | [三层厄米门户的识别](replay/ch39-three-mass-hermitian-portal.md) |
| 单层两体 Gibbs 平衡能否产生两两独立的三自旋子差？加入共同旋子和零点序号后可做到哪一步？ | 固定可见层乘积参考律，两端的相对熵障碍至少为 1/81、2/81。引入共同旋子和逆平方零点旗标，从六个二体因子精确得到三体倾斜；规定重叠核下，保持可见对独立的可行参数恰为 $[-4/9,2/3]$。 | [两体作用量与相对熵](replay/ch39-three-spinor-gibbs.md) · [隐旋子、谱旗标及锐区间](replay/ch39-hidden-rotor-flags.md) |
| 一枚逆平方零点序号能否同时供给共同方向与旗标，使可见各对独立而三体仍有信号？ | 精确复位到固定种子后，两个原生双侧门给出 72 射线的六阶精确方向求积。在 RH 下，重原子用零增益，谱尾在方向及四个旗型上分配，以一枚序号达到两种三体制备，正奇偶概率相差超过 0.00032820。 | [两步 72 射线](replay/ch39-two-step-rotor-design.md) · [单一零点共因与区间证书](replay/ch39-single-ordinal-direction.md) |
| 两路零点钟在同一增益下的亏量，能限制其幅值不同的概率吗？ | 半宽为 1/2 的完整中心泊松边缘、增益为 1/540 时，若校准总体亏量至多为 10⁻¹¹，则任意联合制备的幅值不一致概率小于 9.83%。 | [512 个零点与全谱尾质量区间复算](replay/native-axis-order/equal-gain-magnitude-mismatch.py) |
| 三只 Haar 自旋子的全部二体边缘相同时，双侧 64 门能否消除三体差别？ | 同一组三只自旋子上，三个独立比较位取正奇偶的概率可以分别是 151/288 和 157/288。两种制备都保持每一对独立 Haar，且共同双侧门保持全分布。 | [原生三边比较与精确概率](replay/ch39-spinor-triangle-law.md) |
| 单弧与正交双段同钟时，固定原生参考能否看出顺序？ | 斜率 $1/2$ 的两支给出 $81/100$ 与 $1/4$，其射线属于不同原生轨道。将两段总弧长同时缩到 $L$，全谱单弧减公平双段的命中概率差为 $0.0824147222546582\ldots L^2+o(L^2)$。 | [定参考读数、原生门轨道与小球复算](replay/ch39-native-axis-order-frame.md) |
| 原完整持久谱律下，注册弧体与十九点背景上的受限 spin-1 场具有怎样的固定读数记忆？ | 全 $V=\operatorname{Im}\mathbb H$ 注册读数 $\Phi=4\operatorname{Re}(q)^2-1$ 在每个完整轨道上均值零、方差一；原 $\eta,p,\nu$、$w=1$ 下，历元 $0,2n$ 的 $C_\Phi,C_{\Phi J}$ 均为 $\Theta(\log\log n/\log n)$，有正 Pell 下系数和有限全局上界。288 带号态给 24 个最大重叠分量，3,456 联合态给 48 个 72 态 Cartesian 分量；原 $\epsilon=1/540$ 使用实际加权 $K_X$，仅零 epsilon 控制为 $59248/177147$。固定零投影反例方差 $13/162$、慢投影导数范数平方 $1/36$，排除普适指数结论。原 96 态选择器、指定地址源钟响应及单注册 Regge 切口保留；无全局精确首系数、物理选态或新 Lean 结论。 | [模型、证明、有限结果与界限](replay/ch39-active-native-matter.md) · [源码](replay/ch39-active-native-matter.py) · [紧凑数据](replay/ch39-active-native-matter.json) |
| 给定同一正零点，沿三条各向同性方向走与 ξ 钟匹配的精确弧长，哪项三体预测可由素数检验？ | 同组三边比较的两制备均值差在 6、9、12 三个尺度的差分比介于 1.227、1.229。按定长球壳的明示弧长标定，50,000 内素数幂与尾界消去共同制备强度及全谱归一。 | [球帽与等长壳层](replay/ch39-shrinking-spinor-caps.md) · [素数幂与 ξ 导数](replay/ch39-shell-prime-readout.md) |
| 限制到同一条极小大圆弧后，哪种三点读数区分相同的成对边缘？ | 制备前指定端点可产生四阶谐波差；对三个可交换端点，固定光滑的旋转、反射对称读数最早能在六阶分开。三边保真度全失败率的相对差趋于 $c/8$。 | [指定端点的解析构造](replay/ch39-labelled-circle-arcs.md) · [可交换三边与六阶锐界](replay/ch39-exchangeable-circle-arcs.md) |
| $N$ 层厄米门户需要多少阶分点连通源才能测齐相位？ | 对 $N\ge4$，最坏阶数恰为 $2N-4$。两个三角形之间的桥实现下界，互不连通的块各自保留复共轭自由。 | [有限欧氏采样与相位恢复](replay/ch39-portal-cycle-order.md) |
| 从均匀味相位制备同一律通过四个 CKM 窗，至少需要多少选择信息，又能保留多少样本？ | 相对熵下确界约 4.8663856 比特；任意随机接受门的最优通过率约 2.86605%，有确定性双弧见证。 | [变分对偶、双弧门和区间复算](replay/ch39-four-flavor-entropy.md) |
| 全部十九站边中，为四个 CKM 窗口选取单峰中心最少需几边？ | 三角形全部排除，四边可行。采用全部同长度类得到反射偶的二阶作用见证。窗内一切相位律都必须具有负的第十一余弦均值。 | [四边闭路、对称作用和 Fourier 界](replay/ch39-four-edge-flavor.md) |
| 三个相同的条件独立读头需观测哪些数才能区分复制与独立制备？ | 三格以上，两次全不同、三次全不同的概率达到等号即强迫每枚共因用均匀或确定核。完整逆平方谱在两种固定复制率下分别可实现至 25、31 格。 | [三头刚性、噪声界及精确谱分界](replay/ch39-three-common-readers.md) |
| 若两头在 64 格近似复制表，第三次读数能以多大余量排除共享零点序号？ | 固定均匀边缘，两种制备的精确两头表给出超过 0.05132、0.03001 的三头概率差。允许联合表有 $10^{-4}$ 的算子范数误差时，仍超过 0.04302、0.02365。 | [条件纯度与扰动证书](replay/ch39-three-reader-noise.md) |
| 两个相同读头在 64 格能否靠同一零点序号复现两种复制率的全部 4096 项？ | 完整逆平方谱两种均可达。指定五点律即使允许两头用不同核，在至少两格时，两种权重分别只在 2 格、2 至 3 格可达。 | [64 格构造与五点律整表分类](replay/ch39-sixty-four-copy-table.md) |
| 若观测两个格标签的完整联合表，只共用一个 ξ 序号能产生多强的复制相关？ | 两个相同的条件读头可达锐渐近 $4M w_M$。四寄存器两种权重的整表从 83 格、99 格起分别被排除；64 格下已有不同读头实现相干制备权重。 | [秩上界、同核构造及有限尺度](replay/ch39-xi-common-table.md) |
| 八个带误差的最优标记碰撞读数能确定哪些原子？ | 各读数距指定中心至多 $10^{-10}$ 时，任何相容的可数概率律在 $[18/512,25/512]$ 内恰有两枚权重（计重数）。对每个相容律，它们按权重降序排第四和第五。 | [八阈值证明与复算](replay/ch39-eight-marked-weights.md) |
| 如何从同一零点序号读出八个标记碰撞得分？ | 对给定序号独立重复制备相干态并作全局投影；当探测赔率等于该序号的源权重，一份八维无偏有符号样本平均需要四次径向试验。 | [读数公式与二阶矩证书](replay/ch39-eight-coherent-radial-readouts.md) |
| 一个半分时读数能约束三段频率触及前五个正纵标时的不一致概率吗？ | 三段共用正零点纵标边缘、对数钟均匀取自 $[0,1/100]$ 时，至少一段触及前五且三段不全相等的概率至多为平均拒绝率的 123440 倍。固定逆平方边缘也可达到超过 104977.4095 的比值。 | [全谱界与区间证书](replay/ch39-half-time-five-frequency-bound.md) |
| 分时限于 $[a,1-a]$ 时，怎样最大化对前五纵标频差的最坏探测率？ | 对 $0\le a\le1/3$ 等概率选两端是极小极大最优设计。第四、第五个纵标构成的耦合达到锐界，也可嵌入固定的逆平方边缘。 | [锐界及连续区间证书](replay/ch39-sharp-two-split-design.md) |
| 同一回合有四个可任意路由的频率寄存器时，前五纵标不一致怎样检测？ | 均匀抽取三个不同角色并固定分时端点达到锐界。分时下限取 $1/4,1/3,1/2$ 时，最优概率乘数分别约为 46879.97、48972.78、50786.54。 | [四寄存器路由与穷举](replay/ch39-four-frequency-roles.md) |
| 固定 105 绕数 Wilson 冷却族能将单位尺度的算术钟读数匹配到多近？ | 前七读数的锐最大误差为 0.000590311846409…，紧点在 4、7。全体逐坐标极限的锐一致误差为 0.236735963071083…，紧点为 25 和渐近无穷。 | [混合系数与锐误差](replay/ch39-wilson-arithmetic-cooling.md) |
| 独立标定 Wilson 仪器尺度后，同一冷却与尺度能把误差降至多少？ | 单位参考钟固定时，前七项的锐误差约为 0.0000137212，全体固定坐标极限的锐误差约为 0.09146125。 | [两参数极小极大误差](replay/ch39-wilson-calibrated-clock.md) |
| 若须对未知序号律通用，非负得分读出需要多大的最坏调用上限？ | 在阈值 $1/32$，要求输出落在 $[0,1]$ 且期望偏差至多 $10^{-10}$ 时，十六重十六轻对照给出至少 40,970,321,850,517 次的确定性上限下界。 | [两种调用及整数下界](replay/ch39-positive-marked-call-bounds.md) |
| 两个均匀读头只共用逆平方 ξ 零点标签，能够复现共享 Haar 自旋子的相等率到多少格？ | 对四寄存器两种制备，首次排除的偶数格为 186 和 246。充分细时，真正的最大相等率与逐行上界相等，其相对简单界的极限为 $-2\zeta(1/2)/3$。 | [可数标签装箱、有限区分阈值及最优渐近](replay/ch39-xi-common-ordinal.md) |
| 四只寄存器中首两只需多常共用同一自旋子，才能同时匹配前三个 ξ 时刻和四窗？ | 逐分块测量时，共用概率须在 (4.4%, 44.2%) 内，闭区间 [4.51%, 44.16%] 每一点均可由实际零点上的共同权实现。 | [概率范围与区间证书](replay/ch39-four-register-probability.md) |
| 在原六面标定下，几只 Hopf 首达寄存器能让同一组零点权同时给出 ξ 的时钟与四个味窗？ | 匹配前七刻最少需 16 只独立寄存器。前三刻在独立制备下需 8 只，允许同一随机分块内共用 Haar 自旋子时需 4 只。 | [独立数目、同步制备与全谱证明](replay/ch39-seven-clock-register-minimum.md) |
| 三代十九站行列式权能否进入上夸克窗口？ | 在半周不变的偶数荷权和非负奇数荷幂下，均方根严格大于 0.00439666。五荷共同零质量三代制备给出均方根 0.031414111831，带符号 CP 均值 0.000122981823767。 | [三代正幂条带证书](replay/ch39-three-family-determinant-strip.py) · [五荷味均值复算](replay/ch39-five-determinant-flavor-means.py) |
| 十九站六面的静态相位能给出兼容四个味窗口的非零中心吗？ | 三张面有一条九边闭路精确产生一次载波与三倍静态相位。限定中心为面相位之和时，最少三张；两项弧宽与混合比取自标定。 | [有向闭路、整数证书与四项读数](replay/ch39-native-three-face-flavor.md) |
| 铁磁角网络的两端相位能否给出六面模型的三个夸克混合窗口？ | 零中心的任意有限网络均被排除；允许不同偏置网络混合时，所需中心位移的下确界在 0.14526 与 0.14527 弧度之间。一个带偏置的一次余弦作用命中全部三窗。 | [反射证明、积分界与见证](replay/ch39-six-face-angular-action.md) |
| 六面参考支上，两个跃迁模的均方根与带符号 CP 均值同时落入第八章窗口，非负相位权至少需要多少阶？ | 只取两模时为 19 阶，加入正 CP 窗时为 114 阶。同一见证还满足第三跃迁模的窗口，故四窗也恰需 114 阶。 | [模型、误差界与复算](replay/ch39-six-face-flavor-degree.md) |
| 任意弱基下，秩一接触方向容许什么相位谐波？ | 夸克循环空间与两个轻子实线性方程组判定基本、仅偶或全无，覆盖奇异与简并 Weinberg 矩阵。 | [弱基稳定子与反射判据](replay/ch39-weak-basis-phase.md) |
| 任意稀疏三代味纹理允许哪些接触相位谐波？ | 基本谐波、仅偶谐波、全无三类穷尽全部 2³³ 种带代别的支撑。290,946,222 种只允许偶谐波，实际瞬子响应仍开放。 | [整数荷格与全支撑计数](replay/ch39-sparse-flavor-phase.md) |
| 有限个非零跳跃读数能否全局确定辅助电流取向？ | 任意 25 个不同正强度各测三个比值足以确定 $(u,v,\rho)$。只测一个自比值时，任意 28 个不同正强度足以确定 $\rho$。无界参数域上的取向反演缺少统一噪声稳定性。 | [有限跳跃识别](replay/ch39-proton-hopping-recovery.md) |
| 让第四轮短弦门独立选取，五壳的引力目标能实现几项？ | 五个真空目标与前四个牛顿目标精确可达，第十一壳牛顿读数可选 0.70 或 0.72。 | [独立末轮的五壳校准](replay/ch39-five-shell-independent-fourth.md) |
| 实际正零点上，固定十五站能多常读出五荷？ | 全部 3876 种布局同时满秩的自然密度为一。每一固定布局仍有可定量计数的近盲零点。 | [全布局锚点与密度推导](replay/ch39-five-charge-zero-density.md) |
| 在第 2,306,888,100,085 枚正零点上，两种质量标尺同时取正整数时还有哪些解？ | 原曲率窗与两圈强耦合窗共同选出唯一整数对 $(k,d)=(32,724)$。 | [质量标尺](replay/共同整数质量标尺.md) |
| 只测不同正零点之间的作用差，需要多少个连续编号才能辨识 105 个绕数权？ | 固定真空的五条等式后，恰需前 101 枚。用第 6 枚作参考时，每个权的绝对误差至多为单项能差误差的 17.24207 倍。 | [能差辨识](replay/实际零点之间的作用差怎样辨识绕数权.md) |
| 由三类三角面的原生振幅相干选权，能得到合窗的参考味真空吗？ | 任取非负类系数与 $0<ρ<1$，均有同一个相位的归一作用比目标低逾 $1/256$。 | [相干振幅](replay/原壳三类相干振幅.md) |
| 同一整数对也适用于其他实际零点吗？ | 在整个已认证联合角窗内仍只有 $(32,724)$。满足这项唯一性与原能差、味精度的编号集合相对下密度大于 $1.82378\times10^{-13}$。 | [联合角窗的尺度](replay/联合角窗的整数标尺.md) |
| 三类振幅允许任意复相对相位后，能得到合窗参考味的全局真空吗？ | 全部衰减参数与非零复系数共用一个新的竞争点，其作用至少低 $1/4096$。 | [复振幅的竞争点](replay/三类复振幅的竞争点.md) |
| 未知共同能量零位，且有一枚作用读数可以任意出错，需要多少个编号？ | 其余读数精确时，前 103 枚足以定位并纠错，前 102 枚仍有歧义。 | [单点纠错](replay/一枚读数出错时的绕数权辨识.md) |
| 前 101 枚形成 5050 对能差，全部都需要测量吗？ | 固定 123 对就达到全体的最优误差放大因子 8.88918495067 以下。第 79 圈决定这个界。 | [编号名单](replay/123对固定能差.txt) · [误差证明](replay/123项能差达到全对的最优误差.md) |
| 保持同一全局真空，能否让树级质子因子在实际零点精确为零？ | 第 2,306,888,100,085 枚上，一组共用绕数权给十二面正反等分因子 0.03143984，另一组使它精确相消。两组均通过原能差与味窗。 | [相消的构造](replay/同一真空的质子因子相消.md) |
| 第 8359 枚也唯一确定两个整数标尺吗？ | 两个标尺共同取正整数时只余 $(32,724)$，而这枚的 $U=\lvert V_{ub}\rvert^2$ 和 $J$ 各低 40.75% 与 29.32%。 | [第 8359 枚的标尺](replay/第8359枚零点的整数标尺.md) |
| 只用十二张钟差三角选权，按相位虚部正负独立给复系数如何？ | 对全部衰减比，同一个竞争点仍比合窗参考味候选低逾 $1/4096$。 | [两种定向的竞争](replay/定向钟差振幅的竞争点.md) |
| 在自由真空与实际零点上同时压低十二面质子因子，能做到什么精度？ | 两点最大模的最优值介于 $2.41357448\times10^{-8}$ 与 $2.44547983\times10^{-8}$。全角均方根大于 0.01093748149。 | [两点残差](replay/真空与实际零点的质子因子共同残差.md) · [任意绕数与全角均方](replay/十二面因子的全阶非零系数.md) |
| 保持十九个站点的对应关系，能否逐站调相使某个荷一轻态也成为荷二轻态？ | 任意归一荷一轻态对荷二重空间的投影概率均超过 16.87830%，对荷负四则均超过 15.54432%。 | [逐态检验](replay/同一站点下每个轻态的重投影.md) |
| 整个联合角窗都要求压低十二面质子因子时，最差相位至少还剩多少？ | 最佳可达的最大模介于 $7.08889\times10^{-8}$ 与 $7.17955\times10^{-8}$。对每组权，至少 29.3% 的窗面积超过 $5\times10^{-8}$。 | [整窗构造与实际零点密度](replay/整个联合角窗的质子因子.md) |
| 以正零点的逆高度平方作概率，十二面因子在全谱上的均方根可否任意小？ | 前 512 枚已占总权 95.1052%，其贡献给全部合格权的均方根下界 0.005567917381。 | [全谱算术平均](replay/全部实际零点的质子因子均方.md) |
| 逐站滤波允许抛弃部分输出，能否把整个三维轻空间准确送到另一荷？ | 对荷一等权输入，即便只看成功输出，荷二、荷负四的最小重概率仍分别超过 4.609632%、5.181978%。 | [保迹通道与后选择](replay/逐站滤波能否传递三代轻空间.md) |
| 如果把两种单钟三角也加入十二面质子顶点，同一组权能否让自由真空和实际零点同时相消？ | 两处取同一编号的实际高度，固定同一组 15 项绕数权和三个正的类份额，两处的树级因子均可精确为零。在角窗内沿横向微动会恢复非零因子。 | [三类双点相消](replay/三类正反等分的双点相消.md) |
| 三类份额能否直接由原壳面数决定并消去顶点因子？ | 96 个带钟面各自等权时，实际编号处因子实部大于 0.03223178。要相消，十二面钟差类份额必须从 12.5% 提高到 74.5% 以上。 | [原生面数](replay/按壳面计数的质子因子下界.md) · [份额下界](replay/质子相消需要改变多少原生面份额.md) |
| 准许沿原壳的边传递后，荷一整代轻空间可以无损进入荷二或负四吗？ | 对该枚实际零点，两荷的最小图距离均为一跳，三维空间中每个输入的传递成功率恰为 1。 | [一跳通道](replay/原壳一跳的三代等距传递.md) |
| 一跳局部性能确定三代的夸克混合矩阵吗？ | 同一壳谱上，荷一到荷二可一跳无损实现任意三阶酉矩阵。若两扇区的传输算子都与壳的三阶轮换对易，特征标基中只剩对角相位。 | [任意混合的统一证明](replay/一跳局部性与夸克混合的自由度.md) · [轮换特征标](replay/轮换协变的一跳三代传递.md) |
| 要实现参考 CKM 混合，至少需要多大的三阶轮换偏差？ | 取两支轻空间等距，至少一支的轮换交换偏差 Frobenius 范数在整个原参考盒内大于 0.280。 | [允许重新配对时的下界](replay/参考混合要求多大的轮换偏差.md) |
| 上、下两支一跳无损传输分担参考 CKM 混合时，能把较大的轮换偏差降到多低？ | 参考中心的最佳值介于 0.28117247 与 0.28208788。上界在第 2,306,888,100,085 枚零点由两个一跳收缩同时实现。 | [双扇区构造](replay/两个一跳扇区分担参考混合.md) |
| 用单条轻线的酉相位门产生参考 CKM 混合，至少需几个？ | 允许协变重定相和独立改名，整个参考盒均恰需两个。一个门的条目模长对称，距盒内任一目标的 Frobenius 误差大于 0.0024。 | [两个单线相位门](replay/参考混合最少需要两个单线酉相位门.md) |
| 原壳的 32 个有向面相位能否通过正谱质量选出指定参考味真空？ | 任意非负面质量的相位矩模平方在第 105 圈分得不到 6.7563%，相邻圈差分分得不到 6.4915%。指定真空需要超过 6.8674%。 | [谱支撑与高圈份额](replay/原壳相位卷积与高圈份额.md) |
| 只固定六项算术时间，每枚支撑零点仍过三窗时，十二面质子因子均方能降到多少？ | 七枚实际编号的正概率见证给出均方约 $3.34526218\times10^{-6}$。 | [七枚编号与概率](replay/固定六项算术时间的质子因子均方.md) |
| 同弦距共用系数，用一个多项式能把三个荷一轻态都传到另一荷吗？ | 自环和三种辐边系数自由，其他边共用平方弦距的复多项式时，整代传往荷二或负四实现零重泄漏的最低次数都是 12。 | [构造与十一次下界](replay/弦距相同的边如何传递三代.md) |
| 同弦距系数全为实数时，两目标荷还能实现整代零泄漏吗？ | 允许全部 24 个实系数各自自由，等权三代传往荷二、负四的最小条件重泄漏分别超过 0.00589009% 与 0.01713%。 | [自伴传输的最优范围](replay/自伴弦距传输的最小重泄漏.md) |
| 允许换一个通过三窗的参考味真空，原壳相位矩选权还有机会吗？ | 在全部合格相位上，第 105 圈必须占超过 7.2%。原壳 32 个相位的任意非负质量均达不到。 | [全角域的 12 组有理证书](replay/全合格角域的原生谱选权排除.md) |
| 固定六项算术时间和原三窗，同一套作用权可让均方恰为零吗？ | 可以。七个不同实际钟差各自精确相消，七个正概率重建六项时间，同一套十五项作用权在各高度保持指定真空。 | [七枚编号及证明](replay/七枚实际零点的质子均方精确相消.md) |
| 荷二与负四各用本荷联络并共用相同弦距系数，能否同时实现零重泄漏？ | 共用 24 个复系数时，联合重输出矩阵满秩。两目标等概率使用，合并成功输出后的最小条件重泄漏约为 0.01501528%。 | [双目标共用系数](replay/两种目标荷共用弦距系数.md) |
| 允许把两个同钟类的面相位相除并反复相乘，能否表示任意 105 圈权？ | 固定 213 个由原壳产生的相位，给每点严格正质量，可以精确表示任何目标权。质量随目标改变。等分单位根字典的直接模方与相邻差分锐门槛分别为 210 和 211 点。 | [有限字典构造](replay/等分字典锐门槛与原壳相位字.md) |
| 弦距传输要保留整代且完全零重泄漏，允许整体调相后至少需多少非自伴分量？ | 以全算子 Frobenius 范数为单位，荷二最少约需 0.0657%，荷负四最少约需 0.1178%，分别有秩三见证逼近两端。 | [零泄漏传输的自伴距离](replay/整代零泄漏需要多少非自伴分量.md) |
| 在使用物理窗口前，原壳的度量三角形上能读到 $(32,724)$ 吗？ | 最低度顶点之间恰有三条边。以任一条为底边，逐项最大的三角形边长平方组均为 $(32,724,804)$。选择前两项与质量窗整数对吻合。 | [全部三角形和无权图的交换对称](replay/最低度边的三角形与两个整数标尺.md) |
| 六个时间保持精确，若每枚三窗候选都须有正概率，还能达到零均方吗？ | 下确界为零，每个全支撑解的均方都严格为正。两枚指定编号就提供按其实际概率计算的正下界。 | [两个实际编号与七权修正](replay/全支撑的六项时间与质子均方.md) |
| 从 213 个两面字按字长几何衰减选权，第 105 圈最多占多少？ | 直接矩与相邻差分的最大份额分别约为 1.417645% 与 1.428699%，均低于合格真空的 7.2% 必需份额。 | [整个衰减区间的证明](replay/两面字按字长衰减的高圈上界.md) |
| 只给十九点的位置，可以不指定坐标单位、边表或两钟而读出整数标尺吗？ | 可从点距重建 135 条边。96 个活动三角面的保向轨道数是 32，乘以一个边长平方比 $181/8$ 得 724。 | [完整几何规则](replay/从无标记点集恢复两个质量标尺的候选规则.md) |
| 保持球面、邻接及完整等距群，第二个几何标尺还会改变吗？ | 在一族变形中，轨道数恒为 32，长度比连续改变。在指定近邻段内要求第二标尺为整数，唯一解为原形。 | [球面形变的精确公式](replay/整数标尺对球面形变的响应.md) |
| 若倍率可取任意等距子群的轨道数，分母又可乘原壳任意一对平方弦距之比，还能通过曲率窗吗？ | 四个不同轨道数及全部 30×30 个有序弦距比中，只有保向子群的 32 与比值 724/32 通过必要窗。这一对也通过原联合窗。 | [3600 个候选的精确筛选](replay/曲率窗从全部弦距比中选出哪一对.md) |
| 保持 $(32,724)$ 的球面点集能有多少自由度，是否确定带荷谱？ | 固定 13 站仍有两参数非相似球面片。另一个同标尺构型在联合实际零点上的荷一最低本征值提高约 $1.36966\times10^{-5}$。 | [两参数构造](replay/两个整数标尺容许二维球面变形.md) · [实际高度的谱变化](replay/同整数标尺壳的荷一谱变化.md) |
| 七枚相消点外再加两枚不能同时相消的零点，最多可给这两枚各多少概率？ | 在九枚的六时间多边形中，两枚同时各可占 22.6173768492%，此时仅一枚原有零点退出支撑。 | [九点概率及重放](replay/九枚零点的六时间概率多边形.md) |
| 固定同一有理球面、同一 $(32,724)$ 与同一联合零点，能否改变曲率或三代分界？ | 在正向变形中五荷三轻模与强耦合仍过窗，曲率比升至 1.002513617356。反向时荷三第四层低于荷六第三层，任何共用分界都失效。 | [两个不同方向的实际高度反例](replay/同标尺球壳的强耦合曲率与三代反例.md) |
| 完整非负八分体内恰含十九个整数点的球壳有哪些？ | 半径平方恰为 $867\cdot4^a$ 或 $1083\cdot4^a$。只有第一族含平方弦长比 $181/8$。在有对角点的完整壳中，实现此比最少需要十九点。 | [完整分类与最小性](replay/十九点完整整数球壳的分类.md) |
| 只给点间距离、一个零点高度及原模型处方，还需如何标记磁联络的边？ | 距离恢复两钟边、参考弦层与六条负边；一次手性选择指定三条软辐边。实际零点处逐项重建全部五种荷及其相反荷、零荷的十九阶矩阵。 | [从距离到原生矩阵](replay/从无标记距离重建原生磁联络.md) |
| 固定空间取向与实际两钟，只交换软边手性，哪一阶谱迹首先区分两者？ | 在联合编号处，荷一的三阶迹差约为 $6.69879\times10^{-31}$。第一、二阶相等。 | [三阶迹与三角面求和](replay/固定双钟时三阶迹读出软辐边手性.md) |
| 五种荷的手性迹差按真实零点取样，32 种符号何时首次齐全？ | 恰在前 126 枚齐全。每种组合的自然计数密度至少为 1.1856079%。 | [全部 32 个首枚编号](replay/五荷手性谱迹的全部零点符号模式.md) |
| 第二族十九点整数壳若以手性选三个近锚，能否恢复同一对标尺？ | 两种近锚由反射互换。极值三角给平方边长比 97/25，任何整数轨道数乘以此比都不等于 724。 | [第二族的逐边计算](replay/第二类十九点整数壳的手性近锚.md) |
| 等质量的 213 个两面字要重新分配多少质量，才能让末圈占 7.2%？ | 直接矩模平方的最小总变差介于 0.0018004786 与 0.0018004792；跨过这道必要门槛只需移动约 0.180048% 的质量。 | [质量分布与下界证书](replay/跨过末圈门槛所需的字质量总变差.md) |
| 三个轻锥的完整矩阵能以几步配平？ | 三步构造匹配至五阶并在全自由环面有隙。在中心移位不变动能子类，四至六阶的最短步数依次为三、三、四。一般两步动能能否配平四阶仍开放。 | [选择子与轨道矩](replay/ch39-three-step-fifth-jet.md) · [十条五中心圆周上的四阶检验](replay/ch39-two-step-directional-curves.md) · [四维横向延拓](replay/ch39-two-step-transverse-extension.md) · [重中心速度与轻标量曲率](replay/ch39-two-step-heavy-velocities.md) |
| 十九点以外，完整对角整壳何时再次出现平方弦长比 181/8？ | 首次是两种 37 点壳。两类弦没有共同端点。完整壳含原十九点的相似副本当且仅当 17 整除半径参数。 | [两个 37 点壳](replay/平方弦长比在三十七点整壳重现.md) |
| 排除原十九点副本后，长短弦何时首次共端点，又何时首次给出整个相似三角？ | 在奇半径因子不被 17 整除的完整对角壳中，最少点数分别为 49 和 217。 | [精确的最小性与三点坐标](replay/共端点角和完整三角的首次重现.md) |
| 仅在相邻两个实际零点上读取一只原弧差钟，能识别包含原十九点的完整对角整数壳吗？ | 在联合编号及下一枚，精确增量唯一恢复两条弧的有理余弦。724 或 804 钟各自都迫使半径参数被 17 整除。 | [两枚零点与二次最小多项式](replay/一只弧差钟如何识别原壳子集.md) |
| 保持同一标尺时，能否定位五荷共同三轻模分界消失的参数？ | 在联合编号的球面变形中，荷六第三层与荷三第四层在宽度 $1.3\times10^{-13}$ 的参数区间内至少一次相等，层值在 $(9.78116,9.78117)$。 | [分界闭合与曲率读数](replay/五荷共同三轻模分界的闭合点.md) |
| 实际零点处的弧差增量只知道到有限精度，可分辨多大的整数壳？ | 若 $u\le B$，不同的单钟增量角距大于 $2.0337\times10^{-16}/B^8$。无此上限时，两只原钟可被同一不含原壳副本的整壳同时任意逼近。 | [有限分离界及有理逼近](replay/相邻零点单钟的有限精度与非十七倍整壳逼近.md) |
| 只读荷一谱，不直接读取面相位，能从真实零点识别两只弧差钟吗？ | 联合编号起连续八个三阶迹差除以已知亏额，在给定频带的双频模型中唯一确定频率与四个振幅。 | [八项实际读数与 Rolle 证明](replay/八项谱读数识别双钟与整数壳.md) |
| 至多 217 点的完整对角整壳中，排除原壳副本后，双钟误差能降到多少？ | 两钟共参考弦长时，最佳最大角频误差约为 $3.08425\times10^{-7}$。再要求三条弦共站时，误差约为 $3.04390\times10^{-6}$。 | [87 个壳代表的枚举和见证](replay/小整壳字典的双钟分辨率.md) |
| 八枚相邻零点的谱读数有噪声时，能把两频率分开到什么精度？ | 有两组参数的第一角频率相差逾百万分之 1.885，而八项归一化谱差逐项相差均小于 $3.305\times10^{-12}$。 | [实际扰动、局部逆与误差界](replay/八个相邻零点的双钟反演误差.md) |
| 213 个原生两面字要移动多少概率，才能精确得到同一组全高度参考真空权？ | 在共轭字等质量、直接矩模平方和 105 圈截断下，唯一最优分布移动约 0.334347% 的总概率。 | [逐字概率、最优性与全高度复算](replay/实现固定真空权的最小逐字质量改动.md) |
| 原壳的谱与模型中任意双频信号，各需多少个预选高度才能保证唯一识别？ | 联合编号起的八枚中，原壳任取六枚即够，任取五枚均有连续多解。若要求覆盖整个自由振幅模型，最少需八枚。 | [原壳六点](replay/原壳谱恰需六项精确读数.md) · [全模型的七点反例](replay/七个预选高度的双频歧义.md) |
| 保留相邻八项，再增加多少个谱读数能够稳健地区分原双钟？ | 对同一套六参数，最少增加四项才能使原点的最小奇异值达到 0.85。一组实际编号达到 0.85734，在原参数盒内逐点噪声的放大上界为 2.645。 | [四个编号及全盒误差界](replay/四枚分散零点提高双钟反演精度.md) |
| 只要求长字的概率不高于短字，能否选出合格的全高度真空？ | 在 213 字共轭对称、直接矩模型内，单调字概率的末圈最大份额约为 6.37104%，低于必要的 7.2%。 | [唯一最大分布及锐界](replay/逐字概率随字长不增时的末圈锐上界.md) |
| 沿对角时间的交叉偏振负比率支，是雷吉交叉扇区反射正性的障碍吗？ | 负比率符号只是 $(-1)^n$ 规范的产物，原 $-5/3$ 检验所用的固定 $m$ 反射不是格点映射。扇区内可实现的反转对合只有站点型与 PT 型：裸雷吉对站点型反射正，半片 PT 型对一切有时间传播的理论失败。有隙第二支可由一个合法、局域的扇区二次型修正消去。全理论的反射正性仍开放。 | [反射分类与合法消除](replay/交叉扇区负比率支的规范本性与对角切片反射分类.md) |
| 同一真空下，哪些读数能区分正交与平行两支辅助电流？ | 取向只经重叠 $c=g_L^\dagger g_D$ 进入。只保有重子三重对称、且超荷混合反常背景平凡时，$1/M^2$ 阶的三重中性读数与取向无关，到 $1/M^4$ 阶只经 $\lvert c\rvert^2$ 依赖。在人为定义的 $Q$–$L$ 静态接触不变量中，一个与质量参数和归一无关的读数比从正交支的 1 严格增至平行支的 5/4。 | [选择律与静态读数比](replay/辅助电流取向的三重荷选择律与归一无关的静态接触读数.md) |
| 两个质量标尺 $(k,d)$ 能否由原场表上超迹谱泛函的驻定条件选出？ | 在 $k\ge1$、锚标度不经奇荷质量的前提下，位力函数不变号的单谱型超迹泛函处处没有驻点。偶数维一圈 Coleman–Weinberg 超迹在全部场共用一个减法常数时恰有一个驻点，倍率不超过 4.21603，四维时为 2.41346，而两窗要求倍率在 $(29.984,35.002)$ 内。形式延拓到非整数维 $D\in(11.10,11.16)$ 才能取到 32。沿 $k/d^2$ 固定的滑行线，强耦合在 $d=716$ 与 $743$ 之间的割线约为 $-7.0\times10^{-5}$ 每单位分母。 | [两类泛函的否定结果与滑行响应](replay/位力定号与单谱CW型超迹泛函在两质量标尺窗内没有驻点.md) |
| 十九点壳升维的四维重叠核与外尔测度的输运项，有显式的局域性常数吗？ | 方格误差不超过 $1/200$ 时，任一正零点常数壳的符号核不超过 $1155\,e^{-0.001523793\,d}$，Kato 输运项的二阶链变分在十五个分量上合计不超过 $1.002\times10^{20}e^{-0.003047586\,d}$，常数与体积无关。两枚零点逐格切换时率为 $0.000850412$。这些界在约 2900 至 25000 个格距外才小于一，参考测度一项的常数未控制。 | [符号核与输运项的显式界](replay/十九点壳重叠核与测度输运项的显式指数局域性.md) |
| 由原壳三阶轮换生成的门户，能否在四枚规范候选上共同抵消纯电弱两圈希格斯阈值？ | 群代数 $\mathrm{span}\{I,S,S^2\}$ 的门户只有三个特征标值。有符号时可拟合任意三枚，但其一必为负且门户不是实矩阵；四枚共用时至少一枚残留超过 $3.191\times10^{21}\,\mathrm{GeV}^2$。半正定时含第 11934 枚的配对都不可行，三枚以上全部排除。对照的二次谱门户在四枚上也被排除，三次门户唯一但只在活跃谱上为正。 | [特征标分解与排除证书](replay/由原壳三阶轮换生成的群代数门户不能在四枚规范候选上抵消两圈希格斯阈值.md) |
| 不借外部分界，哪些稳定性泛函能在共同秩 $\{1,3,7,15\}$ 中选出三代？ | 单步谱读数下，谱隙宽度与谱隙比逐点选 1，在谱上取正值的可加泛函只选 1 或 15。费米能级狄拉克海在每个荷、每一点一致选出 3，当且仅当能级落在一个包含 $(8.22501,10.6)$、含于 $(8.22064,10.63563)$ 的窗内。原生能级中最小割、最小度与 9 在窗内，谱中心与平均度选 7，最大度选 15。 | [完全判别与窗口证书](replay/费米能级狄拉克海选出三代当且仅当能级落在宽约二点四的窗内.md) |
| 平均 $\lvert V_{ub}\rvert^2$ 精确时，三窗零点上留出的 CP 亏额与平均 $\lvert V_{cb}\rvert^2$ 偏移是两项独立的张力吗？ | 不是。任意这样的味概率都满足 $1.91919011\times10^{10}\,\Delta C<D<6.38699834\times10^{10}\,\Delta C$，二者同时为零当且仅当味概率全在参考相位。上端锐，下端夹到相对 $2.6\times10^{-5}$；可达性用到双钟沿正零点的联合等分布。 | [比值律及其锐性](replay/三窗味概率下CP亏额与Vcb偏移之比的双侧界.md) |
| 给定六项算术时间，第八至第十二项的读数被强迫到哪些二进制码？ | 在共同尺度 $2903600000$ 上，锐位数依次为 32、29、31、29、24，强迫码分别比参考码高 2483、1074、11963、7115、469 格。强迫对具有这七个矩的全部正测度成立，锐性只对六项类证明。 | [五项强迫码](replay/六项算术时间强迫的第八至第十二项二进制码.md) |
| 多体真空能与奇偶能隙并入同一配分函数后，零点选择的零温相图是什么？哪些编号是单调判据选不出的？ | 在第 10815 至 12092 枚的全窗上，双参数族 $E+\mu_sg$ 恰有 33 个唯一优胜者。真空能胜者 11618 只占 $-0.0673<\mu<0.1054$，能隙胜者 11431 需 $\mu<-7.422$。关于真空能不减、关于能隙单调的扇区判据可达的编号恰为 92 枚，不含 10875 与 11737；11488 在全窗上也不可达，但限于其原有的六枚候选时可被选出。这只排除单调规则。 | [相图与不可达性](replay/窗口上奇偶加权真空族的三十三个零温唯一优胜者.md) |
| 105 圈真空的可行权族上，最大熵、最小二范数与解析中心能选出严格共同真空吗？ | 不能。三者在只要求归一、非负与驻定的切片上的最优权，末圈份额都低于共同真空必需的 7.2%，所以它们在可行族上的唯一最优权必为边缘真空。在旗舰相位，真空条件使最大熵至少下降 1.6183 奈特，使最小二范数平方至少放大 5.364 倍。以某个严格真空为中心的二次泛函会选中它自身，结论不能推广到一切严格凸选权。 | [三种选权与边缘真空](replay/最大熵最小二范数与解析中心只能选出边缘真空.md) |
| 把三腿作用律扩充为每腿至多两次邻边输运后，三零点共用系数的障碍还在吗？ | 原八项障碍不变。在原八项外任加一个含二次输运的单项，第 11661、11934、22027 枚共用九个复系数即让六个质量比全部超过参考下限的 98.7%；二十七项字典可在三枚上同时重现九个质量与完整 CKM。但每枚零点的四次迹 $h^2$ 系数仍大于 $1.130\times10^{31}\,\mathrm{GeV}^2$，现有跨零点见证的重块谱范数大于 $6.59\times10^4$，联合下界未知。 | [扩充字典的可迁移性与重块界](replay/每腿至多两次邻边输运时第九项即解除三零点共同系数的质量比障碍.md) |
| 把单一固有时截止换成形状固定、整体标度可调的归一有符号截止测度，牛顿读数、$\Lambda G=10^{-122}$ 与对共同截止标度的驻定能否同时成立？ | 对任何谱，两种读数都不能在一个截止区间上恒等于非零常数。在第 11661、11934、12207 枚的可见谱上，两点测度匹配 $K=1$ 时不能使真空项驻定；四点测度可同时给出 $K=1$、$\Lambda G=10^{-122}$ 与一阶驻定，沿共同标度的翻号推迟到约 $10^{-58}$，六点二阶驻定把下调翻号推到 $7.1\times10^{-38}$。一阶驻定要求测度总变差大于 $8194$。只移动单个截止时敏感度没有改善：移动最敏感的一个，三枚依次在 $1.8\times10^{-120}$、$8.6\times10^{-120}$、$2.0\times10^{-120}$ 以内即翻负，截止比值须精确到约 120 位；三点不可行，总变差的下确界也已夹定，见“三个截止上的有符号测度能否同时给出”一行。 | [共同标度驻定及其代价](replay/两点截止在匹配牛顿项时不能驻定真空读数而四点测度对共同截止标度一阶驻定.md) |
| 只允许修正平方弦距不超过 56 的旧传播条目时，精确复现三时钟响应的辅助态数能否少于 33？ | 能。存在一个 $19\times13$ 的 Gram 因子精确满足全部 153 个远距内积，所得补全正半定、秩至多十三，最大绝对行和小于 $1.403\times10^{-6}$，原收缩判据成立，故 32 个辅助态足够。已证范围由 29 至 33 收紧为 $29\le n_{\rm aux}\le32$；下界未动。置换对称的秩十二补全把上界再降到 31（见本表相应一行），精确值是 29、30、31 中的哪一个仍未判定。 | [十三列 Gram 补全](replay/截止56的十三列Gram补全把三时钟辅助态上界降到32.md) |
| 把单谱超迹泛函换成几个谱函数的混合后，驻定条件能否不经调参选出 $(k,d)=(32,724)$？ | 锚取常数时，任一可分离混合的驻点倍率与锚无关，分母由锚唯一确定，所以取到 $d_*=724$ 只是选锚。四维截止族 $\mathrm{STr}\,M^4(\log M^2/\Lambda^2-c)+\kappa\Lambda^2\mathrm{STr}\,M^2$ 的驻点只经 $\sigma=\kappa e^{1/2-c}$ 依赖系数；倍率落入两窗的必要区间，当且仅当 $\sigma$ 位于 $(0.0345056616,0.0441123197)$ 内的一个区间并取 $(W_{-1},W_0)$ 分支。恰在 $(32,724)$ 须 $\sigma\approx0.0398046$，锚须落在端点比 $1.0010005$ 的区间内，此时偶荷质量已超过截止。所列无自由系数的成员倍率都不超过 $3.33$ 或没有驻点；奇偶分离的减法常数等价于手工指定倍率。系数须调准这一条只对所检验的各族证明。 | [混合泛函的约化与四维截止族的分类](replay/常数锚混合超迹泛函的驻点分母由锚决定而四维截止族须调准一个无量纲系数才能进入两质量标尺窗.md) |
| 参考测度的连接补进来之后，十九点壳外尔测度流的局域性常数能否齐全？ | 只对一半成立。测度流对两条不同链的二阶变分里，反对称的曲率部分只由手征投影决定（这是文献中的可积性条件）；Kato 输运项的曲率恒等于壳投影与终点投影两个 Berry 曲率之差。方格误差不超过 $1/200$ 时，参考连接的曲率在一代十五个分量上合计不超过 $2.606\times10^6\,e^{-0.15069244\,d}$，任一正零点常数壳的完整测度曲率不超过 $1.184\times10^{16}\,e^{-0.003047586\,d}$，常数与体积无关。对称部分不由投影与容许性条件决定：在不限定局域范围的容许参考测度类中，乘一个局域规范不变相位就能把它放大到任意倍、使衰减慢于任一给定的率，须对所选参考构造另行估计。 | [曲率部分的显式界与对称部分的任意性](replay/外尔测度流的曲率部分显式指数局域而对称部分可随参考选择任意放大且衰减任意变慢.md) |
| 把读数从单步谱换成两步质量后，三代还能由一个固定能级在五荷与整张环面上一致选出吗？ | 不能照搬。两步读数 $h=\lvert\lambda(\lambda-c)\rvert$ 下，全环面五荷逐点共同的分界只剩秩 15（$h_{(15)}<60.39217<61.91994<h_{(16)}$），单步的 $\{1,3,7,15\}$ 塌缩为 $\{15\}$。荷二、四、六的第三与第四两步质量在环面上值域相交，所以只要容许秩含 2、3、4，任何被加函数不随相位变的可加泛函都不能一致选出三代，能级窗为空；荷一、荷三各有窗。沿用单步容许秩 $\{1,3,7,15\}$ 时窗包含 $[13,17]$、含于 $(11.68872,17.97989)$，最小割与固定数 9 落到窗下方，度 14 至 16 与谱中心落在窗内。其他容许秩集未检验。 | [两步读数下的共同秩与能级窗](replay/两步质量读数下容许秩含二三四时五荷一致的三代费米能级窗为空而全环面共同两步分界只剩秩15.md) |
| 同一投影动量族上，交叉偏振以外的扇区在对角时间切片的格点反射下是否反射正？ | 两个螺旋度 $\pm1$ 的向量扇区不反射正。站点型反射互换这两个扇区，所以对任何协方差在点式置换 $(12)$、$(34)$ 下不变的理论，反射正当且仅当跨面的规范不变关联全为零。裸雷吉的向量扇区可归一（$c=(2T^2+7-2\sin t\sin s)/25\ge1/5$），但每个横向动量上有两个截断尺度的有隙格点模，$\ln2\le E\le\operatorname{arcosh}(3/2)$；$8\times4$ 反周期盒上的局域见证给出反射期望 $-17/282$。在 $4\mid M$ 的反周期盒上，PT 型反射对任何平移不变的扇区理论都给出平衡符号差。正偏振所在的扇区每个动量有一个负方向，不可归一；它在两种围道旋转下的判定见“含共形模的正偏振扇区作围道旋转是否良定”一行。对角时间不在 10 种原始切片之内，结论不涉及原始切片上的反射正性与长波螺旋度 $\pm2$。 | [向量扇区的反射分类](replay/螺旋度正负一向量扇区的格点有隙模破坏对角切片站点反射正性而正偏振所在扇区因含共形模不定.md) |
| 无跳跃时，两点读数能区分共享与逐点独立的辅助电流取向吗？ | 在复二维均匀单位球面上，两模型均有零线性均值，共享取向给出 $Z_2/Z_1^2=1984/1089$，独立取向给出 $1$。 | [取向平均、选择定则与大体积极限](replay/ch39-proton-averaged-orientations.md) · [有限副本的盲区与全阶独立性判据](replay/ch39-proton-replica-identification.md) |
| 在 $Q$–$L$ 接触探针上加入最近邻跳跃后，一个读数比还能读出辅助电流的取向吗？ | 不能。两点格上配分函数是 225 项的精确多项式，读数比 $X$ 成为 $U=1/(Mt)^2$、$V=\lvert F\rvert^2U$ 与 $\rho$ 的有理函数。$t\to0$ 时它连续回到静态值，首阶修正为 $O(t^4)$；在不含三角形的图上正交支只差 $O(t^8)$，含三角形时另有 $t^6$ 项。在有限 $Mt$ 上 $X$ 对 $\rho$ 可以不单调（$X(1,1/10,\cdot)$ 先降后升）；$M$、$\lvert F\rvert$ 未知时两支的取值区间相交，$[1.000001,1.0069]$ 中的每个值两支都能取到。三个归一无关比值的雅可比行列式不恒为零，在一般点附近能局部确定 $\rho$，全局单射性未证。$c$ 的相位在任何图、任何阶都不进入这一探针。探针仍是人为定义的读数。 | [跳跃项下的读数比与三比值的局部可识别性](replay/最近邻跳跃下接触读数比随Mt漂移与三比值局部确定重叠模长.md) |
| 把第十四章五项零点选择判据的读数放到同一批零点上比较，哪些编号可由单调综合规则或非负线性加权选出？ | 以四项窗裸谱权 $W$、匹配体积分 $V$、最小端口增益 $\eta$、多体真空能 $E$ 为坐标，在必要窗 `#10815`–`#12092`（1278 枚）上认证的帕累托最优编号有 102 枚，另 8 枚因 $V$ 的区间宽度未判定（其中 3 枚已由加细的包围判定，见“五项选点判据联合比较留下的未判定项”一行）；`#10875`、`#11737`、`#11431`、`#11618` 都在其中。`#11488` 被 `#11575`、`#11618`、`#11704` 在含准粒子隙的五项读数上同时严格超过，`#11618` 与它同属负奇偶扇区，所以关于各项读数都不减（可依扇区而异）的规则都不能唯一选出它；惩罚大隙的规则不在此列。非负线性加权可唯一选出的编号经认证有 29 枚，另 23 枚未判定；`#10875` 只在包含不可匹配的 `#10854` 的全窗上不可线性选出，在 $[10855,12092]$ 上它是 $W$ 的唯一冠军。以这四项为判据组，“最坏名次最小”在两个比较域上都唯一选出 `#11618`（最坏名次 175 与 163），去掉任意一项判据后优胜者都会改变。表中第一、三行共用同一个 $W$，差别只在比较集合。结论限于所述读数、两个比较域与所列体积口径。 | [五项选点判据的联合帕累托集与线性可选集](replay/五项选点判据在全窗上的联合比较中11488被11618严格支配而四项读数下最坏名次唯一选出11618.md) |
| 四枚规范候选唯一确定的三次谱门户，在别的规范候选上还抵消两圈希格斯阈值吗？ | 在由种子包围的两圈交点分支约定下（唯一性未证），第 12208 至 13700 枚中逐编号认证的规范窗口候选共五枚；连同档案中出现过、按同一判据重新认证的另五枚，十枚留出候选里有八枚的残差被区间证书认定非零，最小的也超过 $6.6\times10^{19}\,\mathrm{GeV}^2$，是电弱容差的 $8\times10^{15}$ 倍以上；`#12610`、`#22027` 受阈值包围的分辨率所限未判定。十枚上残差都小于阈值的 $9\times10^{-5}$，只比单枚常数门户的平凡外推（约 $5\times10^{-3}$）小五十五至六十二倍。三枚定出的二次谱门户与群代数门户在四十四个“三枚拟合、一枚留出”的组合中各有四十三个残差非零，一个未判定。族层面只有五枚极小极大下界 $1.36\times10^{19}\,\mathrm{GeV}^2$。结论限于所列候选、这三个门户族与“一圈对角门户读数加纯电弱两圈阈值”，不是对全部规范候选的全称排除。 | [三次谱门户的留出检验](replay/四枚规范候选唯一确定的三次谱门户在十枚留出候选中八枚上的残差被证书认定非零.md) |
| 截止 56 时，保持三坐标置换对称的补全最小秩是多少，辅助态上界能否低于 32？ | 最小秩恰为 12。存在一个置换对称、分块秩 $(3,1,4)$ 的秩十二正半定补全，参数只经有理运算与两次开方得到，最大绝对行和在 $(8.88,8.90)\times10^{-7}$ 内，收缩判据成立，故 31 个辅助态足够，$29\le n_{\rm aux}\le31$。任何置换对称的正半定补全（实对称或复厄米）的秩都不小于 12：标准块与平凡、符号块之差是惯性为 $(4,2,0)$ 的固定矩阵，迫使标准块的秩至少为四，唯一可能给出秩十一的分块类型 $(2,1,4)$ 被结式与 Sturm 计数精确排除。保持对称的实现因而恰需 31 个辅助态；一般实现的精确值是 29、30、31 中的哪一个未判定，若取 29 或 30，最优修正必须破坏置换对称。 | [置换对称补全的最小秩与 31 态上界](replay/截止56的置换对称补全最小秩恰为12并把三时钟辅助态上界降到31.md) |
| 共同尺度 2903600000 上，不指定平均 $\lvert V_{cb}\rvert^2$ 与第六项时间时，留出的 CP 亏额能压到多低？ | 只要求前五项算术时间、参考味驻点与平均 $\lvert V_{ub}\rvert^2$ 精确时，对全部三窗零点上的任意可行谱权，相对亏额都大于 $3.81708\times10^{-11}$，且对一切不超过该尺度的共同尺度成立；同一尺度上八枚实际三窗零点给出严格正权解，亏额在 $(6.9126,6.9127)\times10^{-7}$ 内，$\lvert V_{cb}\rvert^2$ 的偏移在 $(2.5021,2.5022)\times10^{-17}$ 内。亏额的下确界因此夹在这两个数之间；原八点构造的 $6.0833\%$ 是这份见证的 88000 倍以上，属于那份名单，不是这一尺度强加的代价。被强迫的部分来自首枚零点 8359 的算术份额：亏额要低于 $10^{-11}$，共同尺度须大于 3777881000；要低于 $10^{-13}$，须大于 4056112000。另行指定 $\lvert V_{cb}\rvert^2$ 偏高 $2\times10^{-12}$ 是另一个问题，那里亏额确实被强迫超过 $4.901178\%$。这一区间随后被收窄，见“共同尺度 2903600000 上，留出 CP 亏额下确界的两端能各收紧多少”一行；下确界是否等于首枚项，未判定。 | [固定尺度上的 CP 亏额下界与实际零点见证](replay/共同尺度2903600000上不指定Vcb与第六项时留出CP亏额的下确界低于百万分之零点七.md) |
| 每腿至多两次邻边输运的二十七项字典在单枚零点上，是否存在重—重上型块谱范数进入 $4\pi$ 的精确完整命中？ | 存在。在 `#11661`、`#11934`、`#22027` 上各有一组复系数（三组互不相同），使九个带电费米子质量与完整 CKM 精确等于目标值，重—重上型块谱范数依次落在 $(4.4318,4.4319)$、$(4.4287,4.4289)$、$(4.1573,4.1574)$ 内，小于 $4\pi$ 而大于 $\sqrt{4\pi}$。只有重—重块进入 $4\pi$：同一组系数下，完整未投影上型顶角的谱范数仍大于 $53.8$、$59.0$、$56.0$，重双重态乘轻单态的混合块仍大于 $53.7$、$58.9$、$55.8$。单零点精确命中的重—重块下确界因此夹在 $(0.4473,4.4319)$、$(0.2976,4.4289)$、$(0.3852,4.1574)$ 内，只用“在该零点上精确命中”这一条件的论证给不出高于它的下界。三零点共用系数的精确命中见“二十七项字典下，三枚零点共用同一组系数的精确完整命中是否存在”一行；已有近似共用见证的重—重块谱范数小于 $6.6634\times10^4$。$\sqrt{4\pi}$ 阈值的单零点问题、共用命中的重块是否必然超过单零点下确界，均未判定。 | [单零点上重—重块进入 $4\pi$ 的精确完整命中](replay/单枚零点上二十七项字典存在重重上型块谱范数低于四点四四的精确完整命中且同一零点的逐零点论证不能给出更高下界.md) |
| 四问的模型内见证判据对零点高度的依赖有多紧：零点要算到多少个二进位，结论才被证书覆盖？ | 在第 8359 枚上，五荷三模恰需零点高度精度 $\pm2^{-3}$，曲率窗恰需 $\pm2^{-9}$；在旗舰零点上，味窗恰需 $\pm2^{-20}$。把两道钟相位当作圆上各自独立的点时，三者分别为 $\pm2^{-5}$、$\pm2^{-10}$、$\pm2^{-25}$。“恰需”指该半径的盒被 Arb 区间证书覆盖，而粗一个二进位的盒里有经认证的有理失败点。这三条在各自两侧相邻零点上都被认证为不成立，门槛小于到相邻零点的相位差：三模大于 $4.5$ 倍，曲率大于 $150$ 倍，味窗大于 $5.7\times10^4$ 倍。强耦合窗在 $\pm2^{-5}$ 上成立，门槛在 $-1$ 与 $5$ 之间未定，两枚相邻零点同样落在窗内，结论只针对被包围的那一支交点。四条见证在两钟环面上都有有理失败点，都不是整张环面上成立的命题。原证书的零点包围半径小于 $2^{-209}$，比判定所需至少多 190 个二进位。第一、四问取的是第 8359 枚，第三问只取了味窗。 | [四问见证判据的零点分辨率门槛](replay/四问见证判据在第8359枚与旗舰零点上的分辨率门槛三模恰需三个二进位曲率恰需九个二进位味窗恰需二十个二进位强耦合至多五个二进位.md) |
| 档案里的结论有多少可以写成纯有理数命题；写不成的，是差在分辨率，还是差在结构？ | 分三层回答，三层互不替代。机械普查（主分支提交 `fe26883c21fc` 下的 1706 个复算脚本，静态规则）：依赖闭包只用精确有理运算的有 231 个，其中 79 个经数据文件读入零点的二进包围；闭包里调用零点高度的有 1283 个。书面归类（总表 25 行与第十五章四问，共 91 条断言）：R1 精确有理 23 条，R2 有理环面一致 14 条，R3 有限分辨率可判 33 条，R4 非分辨率问题 21 条。四问每一问的无拟合缺口都至少含一条 R4 成分（缺结构原理 16 次、选择问题 5 次、全体零点量词 2 次），第二、三、四问另含 R3 或 R1 子问题。R4 的归类是在给定无拟合原理之前作出的书面判断，不是定理；任一候选原理给出后，对它的检验即为 R3 或 R1 命题。密度、可达性、稠密性与全谱权和类论证用到已证的临界线结论。有限见证证书使用指定零点的高度包围。 | [有理化总图：算术层级普查与 R1–R4 归类](replay/1706个复算脚本中按静态规则231个依赖闭包只用精确有理运算而四问的无拟合缺口各含R4成分.md) |
| 三次谱门户留出检验留下的四个未判定项，是受分辨率所限还是另有障碍？ | 都只差分辨率。把规范流的区间积分逐级加细到 $2^{20}$ 步、并收紧交点反推的逆耦合包围后，四项全部判定：三次门户在 `#22027` 上的残差落在 $(-1.066\times10^{20},-4.42\times10^{19})$ 内，在 `#12610` 上落在 $(4.36\times10^{19},6.90\times10^{19})$ 内；三枚定出的二次谱门户与群代数门户在 `#12610` 上的残差分别为正与负。于是三次门户在十枚留出候选上的残差全部非零，最小的也比电弱容差大 $5\times10^{15}$ 倍；二次谱门户与群代数门户在四十四个“三枚拟合、一枚留出”的组合中全部失败。可行性一侧只有外推：按所用一阶区间 Euler 格式的实测半径律，证明某枚候选达到容差所需的步数是 $2^{20}$ 的 $5.3\times10^{14}$ 倍以上，更高阶的验证积分器会改变这一步数律。是否存在达到容差的未检验候选未判定；留出检验中未判定的子集（26、52、279 个）在“十四枚规范候选上谱多项式门户的最低次数”一行里降为 14、10、127 个。 | [门户留出残差的分辨率阶梯](replay/门户留出残差的四个未判定项在1048576步内全部判定而按一阶区间Euler的实测半径律证明可行还需多十四个以上数量级的步数.md) |
| 三个截止上的有符号测度能否同时给出 $K=1$、$W=c$ 与对共同截止标度的一阶驻定？驻定的代价是多少？ | 不能。对第 11661、11934、12207 枚的可见谱与一切 $\lvert c\rvert\le10^{-15}$，任取三个互异截止 $x_j\in(0,1]$，四个齐次条件只有零解，不要求权归一，也不限权的符号。连同两点的排除与四点的构造，$c=10^{-122}$ 时一阶驻定所需的最少截止数恰为 4。同一 $c$ 下，满足这些条件的有限有符号截止测度（原子个数不限）的总变差下确界，三枚依次落在 $[316308.3,316387.1]$、$[328829.2,328912.9]$、$[315895.3,315974.0]$ 内，相对宽度小于 $2.6\times10^{-4}$，四个截止即可达到上端；已有四点解的总变差是它的 1.48 倍以上。$\lvert c\rvert>10^{-15}$ 未判定；独立移动单个截止的敏感度不变，截止比值仍须精确到约 120 位。 | [三点不可能与驻定代价的两侧界](replay/三点截止不能对共同截止标度一阶驻定故最少截止数恰为四且驻定匹配测度的总变差下确界夹在万分之二点六以内.md) |
| 把钟相位当作单位圆上的自由点、不计算任何三角函数时，“全环面共同两步分界只剩秩 15”与单步三代窗的端点能否只用整数与有理数运算精确核验？ | 能。球壳的固定边相位是代数数（117 条非辐边中 114 条的模方不是平方数，分成 20 个平方类），把它们换成分母 $2^{30}$ 的高斯有理数，并以整数平方根把误差精确控制在 $10^{-8}$ 以内；再经三循环分块、Haynsworth 惯性与伯恩斯坦系数定号得到：五种荷在圆上每一点都有 $\lambda_{15}<18.29812001$、$\lambda_{16}>18.37161997$，于是 $\max_qh_{(15)}<60.3494<61.94212<\min_qh_{(16)}$（原区间证书为 $60.39217<61.91994$），两个端点被夹在宽度小于 $3\times10^{-4}$ 与 $5\times10^{-4}$ 的区间内；单步三代窗包含 $[8.221,10.6]$、含于 $(8.220648,10.635617)$。其余每个非平凡秩在一个有理联合点上失效。证书覆盖整张实环面，外侧端点的见证点取为有理联合相位，所以对单荷有理环面与有理联合相位两种量化都成立。能级落在 $(8.220648,8.221)$ 或 $(10.6,10.635617)$ 时是否一致选 3 未判定。结论不依赖任何黎曼零点，仍是模型内定理。 | [环面一致结论的精确有理证书](replay/钟相位取圆上自由点时两步分界只剩秩15且单步三代窗包含八点二二一至十点六并含于八点二二零六四八至十点六三五六一七均有精确有理证书.md) |
| 105 圈切片上，有没有一条不预设真空权的选权原理能选出严格共同真空？ | 有，但它依赖参考相位与人为选定的度量。以“参考相位处的能量至少按商环面弦距离平方增长”的最大常数作选权（三方向弦度量），在旗舰相位 $t_0=0.01046$ 上最优值落在 $[3.08449,3.084492)$；凡裕度不低于 $3.08449$ 的权（因而所有最优权）都在全部高度上使参考相位成为严格共同真空，$w_{105}\in(0.111256,0.111277)$、$w_{104}\in(0.023309,0.023328)$，十一项支撑之外的总质量小于 $6.7\times10^{-6}$。换成两条钟轴的弦度量，最优权仍是严格共同真空，但 $w_{105}$ 落在不相交的区间 $(0.110870,0.110874)$，所以这不是对 100 个自由系数的无选择确定。只取参考相位处曲率的选权相反：最优值在 $(632.2,632.2016)$ 内，一切最优权在另一相位处的能量比参考相位低 $9.131$ 以上，都不是真空。同一裕度划出可行族的边界：$t\in[0.00815,0.0091875]\cup[0.01225,0.0128]$ 上没有任何 105 圈权使参考味相位成为共同真空；$t=0.00925$、$0.0095$、$0.011$、$0.012$、$0.012125$ 五处各有严格共同真空见证。最优权是否唯一未证明。 | [最大二次增长裕度选权](replay/最大二次增长裕度在旗舰相位选出严格共同真空.md) |
| 五项选点判据联合比较留下的未判定项（帕累托 8 枚、线性可选性 23 枚），加细体积分的包围后能判定多少？ | 能判定一部分，余下各项未见提高分辨率也判不了的证据。把顶夸克箱数与时间分片逐级加倍到第 3 级，只多判定两枚：`#11722` 被支配，`#11273` 不可线性选出；其余重叠的逐级减少量约为前一级的一半，按几何级数外推（仅数值）极限为正，这是一阶区间黎曼和的收敛速度，下限由对其余八项 Yukawa 输入的整盒包围决定。把这八项 Yukawa 坐标各二分一次（256 个子盒）后，子盒区间之并按原来的整盒判据判定 `#10903` 被 `#10908` 支配、`#10972` 为帕累托最优，并集余量分别在 $(0.013855,0.013856)$ 与 $(0.000783,0.000784)$ 内；帕累托 8 枚因此判定 3 枚，分类为 1170 枚被支配、103 枚最优、5 枚未判定。余下的 `#11391`、`#11596`、`#11733`、`#11744`、`#10871` 与线性 22 枚仍未判定：按线性尺寸律外推（仅数值，且以二分的实测检验偏乐观约 7% 至 26%），前三枚各需每轴至少 3、4、16 份的剖分，`#11744` 单靠剖分不够、需高阶流包围，`#10871` 取决于匹配集是否有正测度。线性未判定的 22 枚没有作子盒计算。这 5 枚随后全部判定，线性未判定项减到 8 枚，见“全窗上只因体积分区间宽度而未判定的帕累托 5 枚与线性可选性 22 枚”一行。 | [联合比较未判定项的体积分阶梯](replay/顶夸克箱与时间分片加细使帕累托与线性未判定项各只判定1枚而二分其余八项Yukawa盒后帕累托8枚判定3枚余下各项未见R4证据.md) |
| 十四枚规范候选上，要同时抵消一组候选的两圈阈值，谱多项式门户最少要几次？门户有没有超出插值的约束力？ | 凡能判定之处都只是插值。十四枚候选（四枚拟合加十枚留出）的全部 16383 个非空子集上，矩矩阵都被区间证书认定非奇异，所以次数为候选数减一的门户唯一存在并精确抵消；全体十四枚的矩矩阵 Hadamard 比落在 $(4.2,4.3)\times10^{-115}$ 内，非奇异但极近退化。其中 6109 个子集被认定恰好需要这个次数：全部一至三元子集，四至八元子集里分别有 991、1875、1581、1162、31 个；被认定者的极小极大残差下界都超过电弱容差的 $5\times10^{12}$ 倍。九元及以上的子集无一判定，全体十四枚只证得所需次数在 7 与 13 之间。没有任何子集被认定存在低于插值次数的门户；只依赖现有阈值包围的证书也认定不了这样的反例，因为每枚阈值的包围半径都远大于容差。次数指连续支撑 $\{1,z,\dots,z^d\}$，稀疏支撑未检查；结论依赖已有的交点分支约定。留出检验里群代数、二次与三次三类子集的未判定数由 26、52、279 降为 14、10、127。余下的未判定子集与稀疏支撑随后全部判定，见“十四枚规范候选的全部子集上，谱多项式门户的最低次数是多少”一行。 | [十四枚候选上谱多项式门户的最低次数](replay/十四枚规范候选上谱多项式门户的最低次数在6109个子集上被证书认定恰为候选数减一而全体十四枚只证得次数在7与13之间.md) |
| 系数由正则方案给出、不另设可调无量纲数的超迹泛函（Pauli–Villars 型减除、动量与固有时截止、四维加六维 CW 混合），驻点能否进入两质量标尺窗？ | 所检验的各类都不能不经调参进窗。全部场共用一个固有时权 $R\ge0$ 的一圈势，精确势在 $k,d>0$ 上没有驻点；它截到对数阶后是四维截止族的成员，不变量满足 $\sigma\ge2e^{\gamma-1-E}$，$E$ 是 $R$ 超出 1 的带权对数测度。取值不超过 1 的成员（满足 $0\le\rho\le1=\rho(0^+)$ 等条件的动量截止、$0\le R\le1$ 的固有时轮廓、质量平方两两不同的最少 Pauli–Villars 减除）有 $\sigma\ge2e^{\gamma-1}=1.3104398516\ldots$，等号只在锐固有时截止取到，而进窗要求 $\sigma<0.0441123197$，所以它们的截断都没有驻点。截断要进窗须 $E>3.391379$；即使进窗，截断驻点处各行的 $x_r/M_0$ 只依赖 $\sigma$，在恰取 $(32,724)$ 的 $\sigma_{32}$ 处最重偶荷行落在 $(94.8,95.0)$ 内，截断在那里不逼近精确势，进窗只是截断的性质。四维加六维 CW 混合的驻点只经 $\tau=\lambda e^{c_4-1/2}$ 与 $\delta=c_6-c_4$ 依赖系数；只对 $\delta=0$ 与 $\delta=1/3$ 两种取法作了判定：进窗的 $\tau$ 都包含于两个端点比约 1.37 的负区间（外包围），$\tau\ge0$ 与 $\lambda=\pm1$、$c_4=3/2$ 的成员都不进窗，后者的最大倍率不超过 7.4。结论只对共用正则子、常数锚与 $k\ge1$ 成立；$R$ 取负值的非最少 Pauli–Villars 组合中三个调节质量的一类见“固有时权可取负值的 Pauli–Villars 正则”一行；其余变号组合、其他 $\delta$ 与以谱矩为锚的泛函未判定。 | [正则方案给定系数的截断与四维加六维混合](replay/取值不超过1的正Schwinger权正则的对数阶截断给出不变量不低于一点三一零四而四维加六维CW混合在两种常数取法下须把系数调进两个窄区间才能进入两质量标尺窗.md) |
| 二十七项字典下，三枚零点共用同一组系数的精确完整命中是否存在？这类命中上重—重上型块谱范数最大值的下确界落在哪里？ | 存在。在已有近似共用见证的相对距离 $10^{-9}$ 以内，Krawczyk 区间证书给出一组系数，使九个带电费米子质量与完整 CKM 在 `#11661`、`#11934`、`#22027` 上同时精确等于目标值；它的重—重上型块谱范数依次落在 $(66633.4,66633.5)$、$(66488.6,66488.7)$、$(65983.2,65983.3)$ 内，共用完整命中的集合在这一点附近是 30 维光滑流形。另一侧，只要三枚零点上各部门质量矩阵的 Frobenius 范数取目标值（完整命中满足这一条件），三枚零点重—重块谱范数的最大值就大于 $0.6233$，质量相对误差不超过 $10^{-3}$ 时大于 $0.6215$，高于此前最好的已认证下界 $0.4473$；证书乘子几乎全落在 `#11661` 上，另两枚各自的块没有得到更高的下界。于是下确界 $\tau_0\in(0.6233,66633.5)$，它是否超过 $\sqrt{4\pi}$、$4.44$ 或 $4\pi$ 都未判定，也不能断言共用一定抬高下确界。 | [三零点共用系数的精确完整命中与联合下界](replay/三零点共用二十七项系数的精确完整命中存在且共用条件把三零点重重上型块谱范数最大值的下界抬到零点六二三三.md) |
| 同一投影动量族上，含共形模的正偏振扇区作围道旋转是否良定？旋转后的协方差在对角时间切片的站点反射下是否反射正？ | 旋转良定，所试的两种旋转都不反射正。在去掉零动量的整个约化环面上，$(+,+)$ 扇区的惯性恒为五正、一负、二零，核恰为规范方向；规范不变行列式 $c=-3Q/1280000$，$Q>0$，长波处 $c\simeq-\tfrac{9}{640}(t^2+s^2/5)$；零动量处惯性为三正、零负、五零。所以“把唯一的负方向作围道旋转”在每个非零动量处都良定。顶点外尔模给出负方向的一个在零动量处连续的选择；在平方边长平直度量中，谱负本征线在零动量处没有连续延拓。任一单方向旋转的协方差与形式逆逐动量只差一个秩一半正定项。对沿外尔模的迹旋转（Gibbons–Hawking–Perry 共形因子旋转的格点类比）与平直度量下取 $\lvert K\rvert$ 的谱旋转这两种模型选择：在 $n$ 方向周期 8 的盒上，横向动量 $s=\pi/6,\pi/4,\pi/3,\pi/2$ 的四个块在两个站点型反射下全部失败，迹旋转的惯性为 $(16,8,0)$、$(14,10,0)$、$(14,10,0)$、$(7,5,0)$；$8\times4$ 反周期盒上的局域见证给出反射期望 $-270721840955/3088612034704$（迹旋转）与小于 $-0.137$（谱旋转）。迹旋转的失败不依赖旋转项，也不是贴面效应。其他旋转、其他横向动量与无限体积在这份结果里未判定（无限体积仅有数值读数）；对角时间方向的无限体积见“把对角时间方向取成无限体积后”一行。结论只涉及投影动量族上的降维理论与对角时间。 | [正偏振扇区的共形围道旋转与站点反射](replay/正偏振扇区的共形围道旋转在投影动量族上良定而两种格点旋转下的协方差在所检有限盒上对对角切片两类站点反射均不反射正.md) |
| 测度流二阶变分的对称部分里，哪一部分与参考测度的相位无关？有没有一条定相规则能把相位定下来并给出与体积无关的显式界？ | 相位无关的只有旋度；所提的定相规则给得出常数，但很可能不规范不变。对称部分随相位的变动是相位泛函的 Hessian，不随相位改变的是它的旋度，旋度恒等于曲率的一阶导数；在凸集或单连通区域上，对称部分模相位 Hessian 的等价类由旋度完全决定，全局情形未判定。曲率导数有与体积无关的三链界：参考端点上十五分量合计不超过 $7.929\times10^7\,e^{-0.07534622\,P}$，$P$ 为三个基点的周长，对一切相位成立。在纯超荷切片上平凡场的凸邻域 $\max_g\lvert A_g\rvert\le1/4800$ 内，取“沿每条射线平行输运”的定相（新的模型选择），相位在该切片上确定到一个常数，超荷方向的参考对称部分不超过 $2.434\times10^{12}\,e^{-0.11301933\,d}$，连同 Kato 输运项的完整测度对称部分不超过 $2.004\times10^{20}\,e^{-0.003047586\,d}$；弱方向与混合方向不受约束。这条规则规范不变当且仅当十五分量加权的手征密度在该邻域上恒为零；数值上（仅 $3^4$ 格，所用场不在该邻域内）该密度在场幅四阶非零，指向它不在容许参考类内，未证明。这些界不是任何容许参考测度（包括 Kadoh–Kikukawa 与 Lüscher 的构造）的对称部分常数，对所选构造的显式常数仍未给出。 | [对称部分的相位无关部分与射线定相](replay/凸片上外尔测度流对称部分模相位Hessian由曲率导数决定且纯超荷凸片上的射线定相参考部分以率零点一一三指数局域.md) |
| 截止 56 的一般补全（不要求置换对称）换到三对外点的正负组合基后是否与原问题等价？换基后三个减向量的固定内积处在什么尺度？ | 等价：三条孤立边各是近距图的一个完整连通分量，其 $2\times2$ 块全部可改，所以换基是 37 维可改空间到自身的线性双射，秩与正半定性都保持，实对称与复厄米情形相同。换基后三个减向量两两的固定内积为 $(\sigma,-\sigma,\sigma)$，$\sigma\in(1.320,1.321)\times10^{-14}$；减向量与另两对加向量的六个固定内积绝对值同为 $\tau\in(1.322,1.323)\times10^{-14}$；减向量与其余十三点的固定内积最大绝对值在 $(6,7)\times10^{-11}$ 内，而 $\Delta$ 的非对角元最大绝对值在 $(3,4)\times10^{-7}$ 内。已证范围 $29\le n_{\rm aux}\le31$ 不变。实对称补全的数值读数（仅数值，每个秩两个固定种子）：秩 12 的目标值降到 $10^{-24}$ 以下，秩 11 停在约 $1.1\times10^{-6}$，秩 10 停在 0.3 以上；复厄米补全未搜索，这些读数对 $n_{\rm aux}$ 的精确值不给出倾向。 | [截止 56 一般补全的减向量扇区尺度](replay/截止56一般补全的减向量扇区精确尺度与秩十至十二的数值扫描而29至31仍未判定.md) |
| 对相位取平均时，线性重叠为零能保证带重子数一的接触读数消失吗？ | 在带荷三替身顶点的单点模型中，四次、六次单位根分布的全部中性配分读数相同，一组带荷读数分别为 $3/46$ 和 $0$。三个源相位恰好检验该插入涉及的全部谐波。 | [带荷响应与复算](replay/ch39-proton-averaged-spurion.md) · [两个源角检验完整三重对称性](replay/ch39-proton-two-angle-test.md) · [多站联合相位与带荷插入数](replay/ch39-proton-joint-phase-triality.md) · [可见局部作用与联合对称性](replay/ch39-proton-local-phase-laws.md) · [有限隐状态的站数上界与双态锐界](replay/ch39-proton-finite-hidden-support.md) · [三隐状态的三站锐界和带荷矩](replay/ch39-proton-three-hidden-states.md) · [四隐状态的四站锐界](replay/ch39-proton-four-hidden-states.md) · [有限精度的联合三重对称误差](replay/ch39-proton-hidden-stability.md) · [双隐态误差放大的锐指数](replay/ch39-proton-two-state-stability.md) · [实际壳闭路的三站检验](replay/ch39-proton-clock-word-triality.md) · [五荷谱筛选后的单站读数](replay/ch39-gauge-selected-triality.md) · [舒尔有效边界回路的相位界](replay/ch39-gauge-selected-schur-triality.md) · [有限谱参数下的纯虚回路](replay/ch39-schur-energy-triality.md) · [弱耦合隐环与联合观测成本](replay/ch39-proton-hidden-cycle.md) |
| 辅助电流重叠 $c=g_L^\dagger g_D$ 的相位是冗余参数还是物理参数？ | 分三层。接触探针中它可以吸收：只要其余作用在 $Q$ 的重相下不变（这排除了瞬子顶点）、各格点的 $Fc$ 相同，$Q\to e^{-i\arg(Fc)/3}Q$ 是 Berezin 雅可比为 1 的场重定义，由荷确定的算符构成、对每个算符的复数重标度不变的读数都只依赖 $\lvert Fc\rvert$。在汤川矩阵有代间混合并含弱瞬子耦合 $\eta_I$ 的完整模型的重相格里，$n\arg(Fc)+m\arg\eta_I+(\text{味相位})$ 是重相不变量当且仅当 $n+3m=0$，即 $\arg(Fc)$ 只以 3 的倍数与 $\arg\eta_I$ 捆绑出现；这是荷的计数，完整模型中该组合是否进入任何读数未判定。在单点接触项外加替身顶点 $\eta W^3+\bar\eta\bar W^3$（人为选择，不是完整模型的瞬子）时，$\Phi=3\arg(Fc)-\arg\eta$ 是唯一的相位不变量，归一无关读数比 $X_{AB}$ 经 $\cos\Phi$ 依赖它：$\rho=1$、$\sigma=1/3600$ 处 $X_{AB}(\Phi=0)=2747/2058$，$X_{AB}(\Phi=\pi)=380123/321602$。 | [辅助电流重叠的相位](replay/辅助电流重叠的相位在接触探针中可吸收而在重子数改变3的单点替身顶点下进入归一无关读数.md) |
| 两点格以外的图上，三个归一无关读数比还能局部确定辅助电流重叠的模长吗？ | 在三角形图与三点链上，静态极限附近读数到 $O(t^6)$ 只经一个有效重叠依赖 $(U,V)$；雅可比行列式的 $t^8$ 系数对一般 $\rho$ 为零，在 $\rho=1/3,1/2$ 处 $t^8$ 到 $t^{14}$ 的系数都为零，首个非零系数在 $t^{16}$，等于配位数平方乘两点格的系数。所以三角形上的雅可比行列式不恒为零；在 $\rho=1/3,1/2$ 处它在静态端按 $(Mt)^{20}$ 衰减，其他 $\rho$ 的衰减阶未判定。十九点壳只保留 3 条最短弦（$d^2=12$）的人为子图按连通分支退回两点格；模型壳图 $G_{19}$（135 条边、529 个三角形，含四边形）上的 $t^{16}$ 系数与可识别性在这份结果里未判定，见“三比值雅可比行列式在一般图上的首个非零阶”一行。 | [三角形图与三点链上的三比值](replay/三比值在三角形图与三点链上于参数取三分之一与二分之一处到t16阶才局部确定重叠模长.md) |
| 在整张联合钟相位环面与全部辐边亏额上，五种荷的两步三维轻空间之间按固定站点基计的两两泄漏 $\Lambda(q,r)=1-\operatorname{tr}(P_qP_r)/3$ 落在什么范围？ | 轻空间按两步读数 $h$ 升序取前三（它在旗舰零点上与 $h<9$ 的定义一致；在环面上五荷都不是处处恰有三个 $h<9$ 的模）。对每个荷、每个点，三个轻模恰在轮换特征标 $1,\omega,\omega^2$ 中各占一维：奇荷的扇区标签处处固定，偶荷只有特征标 $1$ 的那条线在两个候选之间换手。于是 $\Lambda=1-\tfrac13\sum_k\cos^2\varphi_k$。奇荷与偶荷之间的六对处处 $\Lambda>0.4$、上确界小于 $0.65$；任意两荷之间处处 $\Lambda\ge0.001$，没有一个钟相位能让两种荷的轻空间重合，最接近重合的是荷二与荷六，下确界在 $[0.0010002,0.003338585)$ 内。旗舰零点上的 $0.5170$ 与 $0.5248$ 不是极值（$(1,2)$ 在 $X=Y=\pi$ 处小于 $0.5166743$）。另按原 $h<9$ 定义，旗舰零点上 $31.060\%$、$31.097\%$ 所用的置换—调相下界泛函在有理点 $(57/64,35/64)$ 处对 $(1,2)$ 不超过 $0.30145$，在 $(33/64,13/64)$ 处对 $(1,-4)$ 不超过 $0.30553$，所以它不是环面上的一致下界；泛函只是调相与重排后泄漏的下界，后者在环面上的下确界未判定。 | [全环面上的跨荷轻空间泄漏](replay/五荷两步三维轻空间在全钟相位环面上每个轮换特征标各占一维奇偶荷间泄漏处处大于零点四而任意两荷都不重合.md) |
| 共同尺度 2903600000 上，留出 CP 亏额下确界的两端能各收紧多少？ | 约束集不变（前五项算术时间、参考味驻点与平均 $\lvert V_{ub}\rvert^2$ 精确，不指定平均 $\lvert V_{cb}\rvert^2$ 与第六项）。对全部三窗零点上的任意可行谱权，相对亏额都大于 $3.91869\times10^{-11}$：接触多项式把首枚之外的谱权压在节点附近，使味侧效率的均值小于 $1.0021699$（原界在 $(1.0288475,1.0288476)$ 内），证明对每枚零点自身的真实响应成立。另一组八枚实际三窗零点给出严格正权解，亏额在 $(9.3711639,9.3711640)\times10^{-10}$ 内。于是 $3.91869\times10^{-11}\le D_{\inf}<9.3712\times10^{-10}$，两端之比在 $23.91$ 与 $23.92$ 之间。下界只计首枚零点 8359 的份额；新见证中首枚的实际贡献在 $(3.9322,3.9323)\times10^{-11}$ 内，是该下界的 $1.0034$ 至 $1.0035$ 倍，其余七枚的贡献在 $(8.97,8.98)\times10^{-10}$ 内。其余支撑的贡献能降到多低、下确界是否在有限枚零点上取到，未判定。 | [固定尺度上亏额下确界的两端收紧](replay/共同尺度2903600000上不指定Vcb与第六项时留出CP亏额的下确界不低于百亿分之零点三九一八六九且低于百亿分之九点三七一二.md) |
| 全窗上只因体积分区间宽度而未判定的帕累托 5 枚与线性可选性 22 枚，换更紧的包围后各能判定多少？ | 帕累托 5 枚全部判定：`#10871`、`#11391`、`#11596` 为帕累托最优，`#11733` 被 `#11726` 支配，`#11744` 被 `#11748` 支配；全窗分类成为 1172 枚被支配、106 枚最优、0 枚未判定。$V(10871)$ 的下端在 $(1.350,1.351)\times10^{-14}$ 内为正，它的匹配集有正测度。线性可选性的 22 枚判定了 14 枚：`#11290`、`#11301`、`#11387`、`#11672` 可唯一选出，10 枚不可选出，余 8 枚（`#10968`、`#11069`、`#11193`、`#11391`、`#11499`、`#11521`、`#11527`、`#11596`）仍只因 $V$ 的区间宽度未判定；四项坐标下的可选者由 29 枚增至 33 枚。原已判定的结论与 `#11618` 的最坏名次（$\Omega$ 上 175、$\Omega_A$ 上 163）不变。包围的是同一个 $V$，只改计算方式：变分方程作一次 Picard 细化、盒中心参考轨迹的步数增至 1048576、行列式取两种包围之交、顶夸克 Yukawa 盒八等分；其余八项 Yukawa 盒不剖分，判据仍是整盒判据。默认运行只重算一个包围与 29 枚编号的 $V$，其余取自数据文件；完整认证约需 12 分钟单核时间。 | [帕累托未判定项全部判定与线性未判定项的收窄](replay/顶夸克盒八分与变分方程Picard细化使帕累托未判定的5枚全部判定10871的匹配集有正测度而线性未判定项由22枚减到8枚.md) |
| 把对角时间方向取成无限体积后，正偏振扇区的两种格点围道旋转是否仍不反射正？ | 仍不反射正（Arb 区间证书）。这里的无限体积只指对角时间 $n$ 方向，横向 $m$ 方向仍是有限盒，或等价地固定横向动量 $s$。迹旋转：在 $m$ 方向长度不超过 12 的全部盒所含的 12 个非零横向动量类上，局域见证的反射期望在 $n$ 方向无限体积中为负，并且对一切偶盒长 $N\ge8$ 有与 $N$ 无关的负上界；例如 $s=\pi/4$ 时无限体积值为 $-0.05674521474\pm3\times10^{-12}$，$\sup_NE_N<-0.0566$。谱旋转：在 $s=\pi/6,\pi/4,\pi/3,\pi/2$ 四个块上无限体积值为负，$8\le N\le64$ 与 $N\ge N_1$ 时 $E_N<0$，$64<N<N_1$ 未判定。有限盒上的单个见证未必随盒增大保持：谱旋转下 $s=\pi/3$ 块的见证 $f_1$ 在 $8\le N\le12$ 为负，在 $14\le N\le64$ 与 $N\ge1742$ 为正，无限体积值在 $(0.0022,0.0024)$ 内，该块的失败由另一个局域见证承担。横向方向也取无限体积、横向动量的连续区间与其他旋转未判定。 | [对角时间方向无限体积下的站点反射](replay/正偏振扇区两种格点共形围道旋转在对角时间方向取无限体积后对所检横向动量仍不反射正且迹旋转下的负期望有与对角时间方向盒长无关的上界.md) |
| 固有时权可取负值的 Pauli–Villars 正则能否不经调参进入两质量标尺窗？ | 在调节质量两两不同的指数和型 PV 中，调节质量最少的变号类是三个调节质量、只消去四次与二次发散的一族 $R_\nu=F+\nu p$，$\nu$ 正比于留下的对数发散系数（导数型 PV 不在此列）。对一切质量比，精确势只在 $\nu\in(-Q_0,0)$ 时才可能有驻点。质量平方比为 $(1,2,3)$ 与 $(1,4,9)$ 时，每个这样的 $\nu$ 都有驻点，而全部驻点倍率都在 $(1.039835,4.429476)$ 内，进不了必要区间 $(29.98,35.00)$；$\nu\to-Q_0^+$ 与 $\nu\to0^-$ 时倍率分别趋于与质量比无关的 $2.1021534$ 与 $4.2267178$。对数阶截断对一切质量比都恰在两个开区间上进窗，$(1,2,3)$ 时负的那个区间宽度在 $Q_0$ 的 $(0.35790\%,0.35791\%)$ 内，这仍是调参；在该区间上（这两种质量比下）精确势的驻点倍率小于 $4.43$，在正的那个区间上精确势没有驻点。$\nu<0$ 的成员处处 $R<1$ 而不变量 $\sigma$ 可任意接近零，所以 $\sigma\ge2e^{\gamma-1}$ 的下界离不开权非负的前提。一般质量比下驻点倍率的统一上界、四个以上调节质量与导数型 PV 未判定。 | [三调节质量的变号 PV 正则](replay/三个不同调节质量的指数和型PV正则仅在对数发散系数为负时有驻点且两种整数质量比下驻点倍率夹在一点零三九与四点四三之间而截断须把该系数调进两个窄区间才进窗.md) |
| 三比值雅可比行列式在一般图上的首个非零阶由哪些图不变量决定？模型壳图 $G_{19}$ 上三比值能否局部识别重叠模长？ | 在任意有限图上（人为探针：各点同参、各边同一标量跳跃 $t$），配位数为 $z\ge1$ 的格点上，对一切 $u,v>0$、$\rho\in[0,1]$ 有 $J=z^2J^{(2)}_{16}(u,v,\rho)\,t^{16}+O(t^{18})$，$t^8$ 到 $t^{14}$ 的系数恒为零；$t^{16}$ 系数只依赖配位数，三角形数、四边形数与邻点的度都不进入。两点格系数有闭式 $J^{(2)}_{16}=u^{-10}\rho^2P(w,\rho)/[12582912\,w^8q(\rho)^8p(\rho)^2]$，$w=\lvert F\rvert^2$，$P$ 是 $\mathbb Q$ 上不可约的整系数多项式（181 项）。对每个 $\rho\in(0,1]$，除至多六个 $w>0$ 外首个非零阶恰为 $t^{16}$，静态端按 $(Mt)^{20}$ 衰减；对角线 $\lvert F\rvert=1$ 上唯一的例外是 $\rho^*\in(0.92958312,0.92958313)$；$\rho=0$ 时该系数为零。在 $G_{19}$ 的全部 135 条边上放同一个 $t$（人为选择）时，四类格点（度 10、14、16、18）的 $t^{16}$ 系数依次为两点格的 100、196、256、324 倍，所以每个格点上三比值都在一般点附近局部确定 $\rho$。例外集与正交支上的首个非零阶、全局单射性未判定。 | [三比值雅可比的配位数律](replay/三比值雅可比行列式在任意有限图上的t16系数为配位数平方乘两点格系数且一般参数处首个非零阶为t16由此判定G19四类格点.md) |
| 十九点壳同一格点的三个接触比值能唯一确定重叠模长吗？ | 每一种正度数都有一个读数开集，允许两个不同的 $\rho$ 和两个正则原像。小跳跃时这两支来自 $w\approx0.400016$ 处的折叠。 | [十九点壳的重叠歧义](replay/ch39-proton-shell-overlap-fold.md) |
| 在另一个不同度数的格点补测混合接触比值后，能区分两支吗？ | 原格点的三比值和新增的一项比值，在每个预先固定的物理紧盒上，对充分小的非零跳跃都唯一确定两个耦合及重叠参数。 | [两站反演与误差界](replay/ch39-proton-two-degree-inverse.md) |
| 两站接触比值恢复三个参数时，最坏误差怎样随跳跃缩放？ | 两站精确为八阶放大，第三个混合比值在三角形数和参数的两个判据均通过时改善为六阶。十九点壳四种异度三元组中有三种达到六阶。 | [误差阶与三角响应](replay/ch39-proton-contact-noise-orders.md) |
| 十四枚规范候选的全部子集上，谱多项式门户的最低次数是多少？稀疏支撑能否少用几项？ | 把规范流改用 18 阶区间 Taylor 积分、阈值谱改为直接包围同一模型算子的本征值之后，十四枚阈值的包围半径都小于 $3\times10^{-4}\,\mathrm{GeV}^2$（此前最紧者也大于 $5.9\times10^{18}$）。全部 16383 个非空子集 $S$ 上，最低次数都被证书认定恰为 $\lvert S\rvert-1$：次数再低一次的门户达不到容差，余量最紧的是九元子集，残差落在 $(4.39,4.40)\times10^{13}\,\mathrm{GeV}^2$ 内。全体十四枚恰需 13 次，次数 12 的极小极大残差在 $(2.1395,2.1396)\times10^{15}\,\mathrm{GeV}^2$ 内。对全体十四枚，指数取自 $\{0,\dots,17\}$ 的任何不超过十二项的单项式支撑都不可行。群代数门户在全部 1001 个四元子集上也被排除。所以在这十四枚候选、这一读数与容差下，谱多项式门户在每个子集上都恰好是插值。结论沿用同一交点分支约定；十四枚以外的候选、真子集上的稀疏支撑与指数超过十七的支撑未判定。 | [全部子集上的最低次数与稀疏支撑](replay/十四枚规范候选的全部16383个子集上谱多项式门户的最低次数都被证书认定恰为候选数减一而全体十四枚在次数不超过十七的单项式支撑中至少要十三项.md) |
| 最大二次增长裕度选权对弦度量的依赖有多大？有没有与度量无关的选权？ | 在旗舰切片上把弦度量当作参数。凡在两条钟轴度量下裕度不低于 $1/1000$ 的权，镜像漂移都小于 $-1.46$，因而在全部高度上是严格共同真空；由此对三个钟面方向上系数之比不超过 3000 的一切弦度量，裕度最优权都是严格共同真空（比值更大的度量未判定）。最优权本身随度量移动：在两种已用度量张成的锥 $c_s=(1,1,s)$，$s\in[0,1]$ 上，最优权的 $w_{105}$ 取遍一个包含 $[0.110772,0.112738]$、含于 $(0.10474,0.12008)$ 的闭区间，且至少三次改变单调方向。相对效率 $e(w)=\min_sg_s(w)/G(s)$ 的极大极小权存在且都是严格共同真空，最优值 $e^*\in[0.916,0.940879]$：没有任何权能在锥内每个度量上都取到最大裕度的 94.1%。度量族与相对效率都是人为定义的探针；$e^*$ 的确切值与极大极小权是否唯一未判定。 | [弦度量族上的最优权](replay/比值不超过3000的弦度量上最大裕度最优权都是严格共同真空而w105随度量游动.md) |

从公开仓库根目录运行下列命令可复算表中的结果。使用 Python 3.12、python-flint 0.9.0 和 NumPy。完整记录还包括各节列明的其他依赖。第三方 SMDR 源码的授权随源码提供。[复算包快照](ch39-omega-math-replay.zip) · [SMDR 许可](replay/ch39-smdr/LICENSE.txt)

```sh
cd experiments/ch39-omega-research/replay
python3 ch39-two-step-rotor-design.py
python3 ch39-single-ordinal-direction.py
python3 ch39-joint-integer-scale-pairs.py
python3 ch39-winding-difference-prefix.py
python3 ch39-coherent-intrinsic-weights.py
python3 ch39-joint-scale-neighborhood.py
python3 ch39-signed-coherent-weights.py
python3 ch39-one-corrupt-zero-reading.py
python3 ch39-optimal-sparse-winding-differences.py
python3 ch39-proton-factor-zero.py
python3 ch39-mixed-proton-double-zero.py
python3 ch39-intrinsic-proton-class-shares.py
python3 ch39-proton-class-share-cost.py
python3 ch39-joint-zero-shell-local-transfer.py
python3 ch39-joint-zero-cyclic-light-transfer.py
python3 ch39-one-hop-flavor-freedom.py
python3 ch39-ckm-cyclic-covariance-cost.py
python3 ch39-two-sector-ckm-transfer.py
python3 ch39-ckm-rank-one-rotations.py
python3 ch39-first-three-window-integer-scales.py
python3 ch39-oriented-difference-coherence.py
python3 ch39-balanced-proton-residual.py
python3 ch39-proton-joint-window-floor.py
python3 ch39-proton-factor-all-orders.py
python3 ch39-joint-zero-individual-light-leakage.py
python3 ch39-joint-zero-diagonal-light-filters.py
python3 ch39-proton-weighted-zero-mean.py
python3 ch39-intrinsic-convolution-weights.py
python3 ch39-six-time-proton-small-mean.py
python3 ch39-joint-zero-distance-class-transfer.py
python3 ch39-hermitian-distance-transfer.py
python3 ch39-all-native-spectral-masses.py
python3 ch39-six-time-proton-exact-zero.py
python3 ch39-joint-zero-shared-target-charge-transfer.py
python3 ch39-cyclic-dictionary-sharing.py
python3 ch39-zero-leakage-hermitian-distance.py
python3 ch39-native-scale-triangle-profile.py
python3 ch39-six-time-positive-support.py
python3 ch39-shell-word-length-law.py
python3 ch39-scale-free-geometric-pair.py
python3 ch39-metric-scale-spherical-deformation.py
python3 ch39-curvature-selects-chord-ratio.py
python3 ch39-metric-pair-flexibility.py
python3 ch39-flex-holonomy-readout.py
python3 ch39-nine-point-proton-probability.py
python3 ch39-flex-two-loop-curvature.py
python3 ch39-nineteen-lattice-shells.py
python3 ch39-unlabeled-native-connection.py
python3 ch39-soft-handed-trace.py
python3 ch39-five-charge-handed-signs.py
python3 ch39-second-shell-chiral-anchors.py
python3 ch39-word-mass-variation.py
python3 ch39-next-lattice-shell-ratio.py
python3 ch39-corner-and-complete-motif.py
python3 ch39-one-clock-shell-identification.py
python3 ch39-three-light-gap-closure.py
python3 ch39-finite-arc-identification.py
python3 ch39-eight-spectral-readings.py
python3 ch39-six-native-spectral-readings.py
python3 ch39-seven-spectral-ambiguity.py
python3 ch39-finite-shell-clock-resolution.py
python3 ch39-trace-inversion-stability.py
python3 ch39-wide-zero-sampling.py
python3 ch39-realized-vacuum-word-masses.py
python3 ch39-word-shape-no-go.py
python3 ch39-cross-branch-reflection-classification.py
python3 ch39-proton-current-overlap-static.py
python3 ch39-mass-scale-spectral-stationarity.py
python3 ch39-shell-overlap-kato-locality.py
python3 ch39-rotation-character-portal.py
python3 ch39-native-rank-selector-classes.py
python3 ch39-three-window-cp-charm-ratio.py
python3 ch39-six-time-late-forced-codes.py
python3 ch39-parity-weighted-vacuum-fan.py
python3 ch39-convex-selection-marginal-vacuum.py
python3 ch39-per-leg-double-hop-transfer.py
python3 ch39-cutoff-scale-stationarity.py
python3 ch39-local-gram-13-certificate.py
python3 ch39-mass-scale-mixed-supertrace-stationarity.py
python3 ch39-shell-measure-curvature-locality.py
python3 ch39-two-step-three-generation-window.py
python3 ch39-regge-vector-sector-reflection.py
python3 ch39-proton-current-overlap-hopping.py
python3 ch39-five-criterion-pareto-selection.py
python3 ch39-gauge-window-candidate-scan.py
python3 ch39-cubic-portal-holdout.py
python3 ch39-symmetric-gram-lower-bound.py
python3 ch39-symmetric-gram-twelve-completion.py
python3 ch39-fixed-scale-cp-deficit-window.py
python3 ch39-single-zero-heavy-block-double-hop-hit.py
python3 ch39-witness-resolution-thresholds.py
python3 ch39-arithmetic-tier-census.py
python3 ch39-portal-residual-resolution-ladder.py
python3 ch39-three-cutoff-stationarity-obstruction.py
python3 ch39-stationary-cutoff-total-variation.py
python3 ch39-rational-torus-shell-gap-certificates.py
python3 ch39-quadratic-growth-margin-vacuum.py
python3 ch39-joint-selection-volume-ladder.py
python3 ch39-spectral-portal-degree-count.py
python3 ch39-mass-scale-fixed-regulator-truncations.py
python3 ch39-shared-zero-exact-hit-and-joint-heavy-bound.py
python3 ch39-regge-plus-sector-conformal-rotation.py
python3 ch39-measure-symmetric-part-ray-gauge.py
python3 ch39-cutoff56-general-rank-scan.py
python3 ch39-proton-current-phase-spurion.py
python3 ch39-proton-overlap-identifiability-graphs.py
python3 ch39-torus-cross-charge-light-leakage.py
python3 ch39-torus-cross-charge-light-leakage-numeric.py
python3 ch39-fixed-scale-cp-deficit-squeeze.py
python3 ch39-joint-selection-volume-top-split.py
python3 ch39-regge-plus-sector-infinite-volume-reflection.py
python3 ch39-mass-scale-sign-changing-pauli-villars.py
python3 ch39-proton-overlap-jacobian-coordination-law.py
python3 ch39-spectral-portal-degree-taylor-closure.py
python3 ch39-margin-metric-family-vacuum.py
python3 ch39-margin-metric-maximin.py
```

## 统一问题研究图谱

四维 Regge 平坦背景上的局域曲率可由实际铰链亏损构造。十个截面组合满足顶点位移恒等式，可检验修正交叉偏振核及有限盒上的反射负方向。加入其余十五个三角平面后，长波读数张成二十维代数曲率张量空间。逐格距的傅里叶秩另由角色分类和铰链矩阵子式检验。该二次作用的系数仍需共同的物质–引力动力学确定。[铰链作用与有限盒](replay/regge_ambient_hinge_action.py) · [截面秩和曲率谱](replay/regge_sectional_curvature_frame.py) · [傅里叶秩与子式](replay/regge_hinge_character_ranks.py)

在本目录使用安装了 SymPy 和 python-flint 的 Python，依次运行上述三个脚本即可重算。有限盒沿用同目录的 Regge 向量扇区及其钉版单纯形算子。

截至 2026 年 11 月 26 日，书中这组四问的现行节号为 §33.9，源码和问题编号沿用 ch39。下图按每个问题的交付物计数。[书中四问](https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)

**4/4 问有模型内结果。依原书标准，从同一主联络无事后拟合地完整推出的有 0/4。**

```text
完整非负整数球壳恰 19 点 -> 半径平方为 867 或 1083 乘四的幂
    含平方弦长比 181/8 -> 唯一选出 867 族（整体缩放视为同形）
    放宽十九点 -> 37 点也有该比；一只钟在相邻实际零点的精确增量仍识别整壳副本
                         |
                         v
19 点贝伦德球壳 + 黎曼正零点的实际高度
                         |
                         v
          无标记距离 + 手性 + 原输运及软化处方
          仅交换软边手性 -> 首个差异在三阶迹，前 126 枚零点遍历五荷的 32 种符号
          联合编号起八个荷一谱迹差 -> 全双频模型最少需八项，原壳任取六项即够，五项有连续多解
          至多 217 点且无原壳副本 -> 三弦共站时双钟最小的最大角频误差约 0.000003044
          八枚相邻谱读数 -> 归一化迹差带万亿分之几的噪声时，可混淆百万分之一级频移
          补四枚分散实际编号 -> 同一参数盒内逐点误差放大上界从 8.67×10^7 降到 2.645
          两组弧相位进入同一个带荷质量算子
                         |
   +---------------------+----------------------+
   |                                            |
   v                                            v
 重模                                         轻模
   +-- [1] 强耦合约 0.1184                      +-- [2] 五种荷各出现三个轻模
   |       待从作用量导出重阈值及电弱尺度       |       待导出分界与四维手征三代
   |                                            |
   `-- [4] 四层曲率可落入千分之二的窗口       `-- [3] 局部味参数可拟合质量和混合
           待导出牛顿常数与真空能                       待导出共同味作用及质子选择定则

同一枚实际正零点 2,306,888,100,085
    |
    +-- [1]+[4] 质量标尺同时取正整数 -> 原两圈强耦合与曲率窗仅余 (32,724)
    |           同一结论覆盖整个已认证的联合相位窗
    |           无标记点距 -> 135 边、96 个活动面 -> 保向轨道数 32，乘弦距比 181/8 得 724
    |           等距子群 + 任意平方弦距比 -> 3600 个候选仅上述读法过曲率必要窗
    |           同标尺球面变形：一例使曲率越窗，一例使五荷失去共同三轻模分界
    |           两个数在质量公式中的角色待由动力学导出
    |           位力定号与单谱 CW 型超迹泛函的驻定条件给不出这两个数：偶数维一圈势的驻点倍率 <= 4.22
    |           常数锚的混合泛函：驻点分母由锚决定；四维截止族进窗须调准 sigma 约 0.0398 与锚（端点比 1.0010005）
    |
    +-- [2]+[3] 保持站点 -> 无法无损传递整个三维轻空间
    |           沿原壳走一条边 -> 可以无损传递；允许任意三阶相对酉混合
    |           边按弦距共享系数 -> 非辐边用十二次复多项式即可零漏传递三代
    |           24 个系数全实 -> 两目标荷都出现不可消除的条件重泄漏
    |           各用目标荷联络，24 个复系数跨荷共用 -> 合并成功输出的重泄漏至少 0.01501528%
    |           再要求顶点保持三阶轮换 -> 各特征标只剩独立相位
    |           恢复参考 CKM -> 两支一跳映射的最小最大偏差介于 0.28117247 和 0.28208788
    |
    +-- [3] 与真空共用绕数权的树级质子顶点
    |       十二面钟差类 -> 可在单点相消；两指定点的最佳最大模约 2.4 × 10^-8
    |       三类共同参与 -> 同一混合可在两处精确相消，钟差类必须占 74.5% 以上
    |       按壳面数取权 -> 钟差类只占 12.5%，实际点因子实部大于 0.03223178
    |
    `-- 算术检验 -> 按全谱逆高度平方取样，十二面因子的均方根大于 0.005567917381
                 六项时间固定，零点概率和绕数权可选 -> 七枚实际编号的十二面均方精确为零
                 每个三窗编号必须有正概率 -> 均方处处为正，下确界仍为零

[1]+[2]+[4] 由原壳 529 个三角面建立双钟作用，允许各绕行数取非负权
    +-- 19 圈首次出现驻点      -> 第 295872666901 枚，示例为鞍点
    +-- 21 圈首次严格局部取小  -> 第 226358 枚，系数由这个零点拟合
    +-- 27 圈首次允许合窗的全局最低能量 -> 自由双钟，示例权比 100:13
          实际零点能任意逼近；单枚精确取等、权比来源及选权仍待解
          权比改为 8:1 也通过三窗。仅调这两项的比例，J 仍低于参考的 31.362%。
    |
    `-- 再要求参考 |Vub|² 或带符号的 J（两项中任选一项）
          +-- 30 圈以内：每个候选驻点至少有一个方向向下弯曲
          +-- 31 圈：三项正权首次给出严格局部最低点，两项仍不够
          +-- 36 圈：首次可为全局最低点；三项系数随给定高度解得
          +-- 固定同一权与相位跨所有高度：任意合窗且重现参考味的全局最低点，恰需 105 圈
          |       任何合格共同相位均需末圈份额 >7.2%，32 个原生相位的正谱矩选权均被排除
          |       两个同钟面相位之比 -> 213 个原壳相位字可表示任意权，决定质量的动力学仍开放
          |       直接矩精确实现指定 105 圈真空权 -> 唯一最优字概率比均匀分布移动约 0.334347%
          |       若单字概率随字长不增 -> 末圈最多 6.37104%，达不到 7.2% 必要门槛
          |       选定同一真空后，仍有 100 个连续系数可独立改变
          |       最大熵、最小二范数与解析中心在这一族上的最优权都只是边缘真空
          +-- 若权重随圈数只降不升：精确参考味有 >1/4 的能差；十位码就排除全局真空，九位有反例
          `-- 原 100:13 作用：保三窗并恢复参考味，相对同高度真空至少增加 1.3266175

[2] 对全壳每种非平凡二分计算跨界边权平方之和，最小值恰为站点方差分界
    +-- 原三窗的每枚零点 -> 五荷共同间隙包含 [9,10.19]
    +-- 从第一枚逐一筛 -> 新分界首枚 8236，原分界首枚 8359
    +-- 在每站容许正负荷双态投影 -> 全复投影最小值为零；要求电荷共轭后，8359 的荷二只留两模
    `-- 第 148341 枚 -> 分界 9 时荷六只有两模；站点方差分界时五荷各三模，另两窗也通过

在一组可复算的相位窗内，把第二只钟转半周：
  [2] 仍是五荷各三模，[4] 曲率比仍约 1.00072；[1] 强耦合从 0.11844 升到 0.12121。
  [3] 的单背景 |Vub|² 同时从参考值的 0.3472 倍变为 131 倍。
  把 [1] 的奇数荷分开替换，可追踪强耦合为何上升
    +-- 仅把荷 1 换到半周窗 -> 0.12299
    `-- 仅把荷 3 换到半周窗 -> 0.11678
  两行各自拼接两个窗的质量谱，用于辨认两种荷的作用方向。
  取荷 1、2、3 各自的质量平方和，检验这两行能否来自共同背景
    +-- 任取两种荷 -> 三枚实际零点及一组正权可以精确配平
    `-- 三种荷同时 -> 两行均被排除，即使在全部正零点上任选共同概率

对整个双钟角域，[2]+[4] 共同强迫六面味坐标 |c|>0.9404240。
再加 [1] 的两圈强耦合窗与原偶重模脱耦条件，所有候选都落在 c>0.97561882。
两只钟都须距 0 至多 1/32 圈，钟间角距小于 0.215915 弧度。三窗相对上密度小于 0.0229124%。
允许自由选择全部三窗零点的味概率并精确保持平均 |Vub|² 时，
平均 J 的最大相对亏额（上确界）在 16.56788% 与 16.56886% 之间。
再固定平均 |Vcb|² 比参考高 2×10⁻¹²，亏额的下端约为 4.901%，上端约为 9.915%。

把 [1]+[2]+[4] 当作三个筛选窗口，用 [3] 检验通过的零点
  |
  +-- 单枚：第 8359 枚首次过三窗，沿用先前味校准，|Vub| 低 23.026%。
  |
  +-- 八枚：共用算术权，味侧再乘一次中性壳响应。
  |         同时精确给出前五个算术时间、参考味驻点和平均 |Vub|²。
  |         留出检验：平均 J（夸克的 CP 破坏强度）比参考低 6.0833%。
  |         增至十一枚，保持上述条件，平均 J 的亏额可从 5.8282% 到 7.6012%。
  |         再指定第六项时间和平均 |Vcb|²，十一枚上从 6.1691% 到 6.4132%。
  |         十九枚上的区间为 5.5700% 至 7.0152%。再加四枚高零点，二十三枚上达 5.5700% 至 9.3435%。
  |         同六项给出第七时间的外界，宽度仅 2.140×10⁻¹²。更远的第 1343 项，径向松弛宽度首次过 0.01。
  |         第 100 万项：固定谱权的晚期读数趋零，逐项重选七枚实际零点则仍能超过 0.39155545776。
  |         六项时间把平均中性响应夹在 1.0020816770805 与 1.0020816771057 之间。
  |         单枚零点的算术概率小于 39.1568%，中性响应重标后的味概率小于 39.0755%。
  |         超过 99.915% 的算术权集中在三个高度段，依次约占 23.44%、37.4% 和 39.1%。
  |
  +-- 三条高度带占精确六项时间的算术权与中性味权各超过 99.931%。
  |   尺度误差至多 4%、各时间绝对误差至多 2⁻⁵⁰ 时，两种权仍各有超过 99.916% 在三带。
  |   每条边的对数刚度变化率绝对值至多 1 时，固定权的最大绝对响应导数约 0.00208104。
  |   每边刚度至少乘 1+10⁻⁷ 后，在原支撑上重选仍满足六时间的权，平均中性响应下降超过 1.82×10⁻¹⁰。
  |
  `-- 权重从哪里来？
      +-- 两步开路或三步闭路：相位干涉强度的最大倍率不足，已排除。
      +-- 较长闭路：在 22 个编号上可用至多 63 条边的路径插值。
      |             在全部三窗候选上也有有限闭路解，系数由目标校准。
      +-- 若额外选择最接近逆平方先验的谱权，十一枚给出的平均 J 低 6.83812%。
      +-- 改以单次通过率最大化，十一枚上唯一选回原八枚解，平均 J 低 6.08330%。
      +-- 全谱熵权：连续双钟相位不足，原壳的一条中性辐边加六面味坐标已足以表示。
      `-- 待推导：由同一作用量决定选权原则，再用它预测留出的读数。
```

十九点壳的 529 个三角面给出可复算的味检验。两只钟可自由变分，三窗依次检查五荷各三轻模、两圈强耦合和四层曲率。对任意高度 γ≥10¹²，第一与第二十七圈的相对权 r 在 [0.125,0.140] 时，全局真空必过三窗。所有能够过三窗的 r 都在 (0.124,0.141) 内。在整个必要区间，真空的 |Vub|² 只达参考的 26.909% 至 26.922%，有符号的 J 只达 31.337% 至 31.362%。[权比范围与味读数](replay/Ω复算说明.md#第一圈与第二十七圈的相对权可以改变多少)

要求恢复参考味后，局部最低点的最大绕数门槛从 21 提高到 31。第 20000 枚零点提供一个固定径向刚度，三项权按指定相位解出，零相位的能量仍低 1.97854 以上。对原来的归一 100∶13 作用，精确恢复参考味在全环面上的最小能量代价约为 1.25008749932365，另保留三窗时则落在 (1.3266175,1.32661933) 内。[31 圈与单味读数](replay/Ω复算说明.md#同时精确重现参考-ckm-时局部真空至少需要多少圈) · [作用能隙](replay/Ω复算说明.md#恢复参考夸克混合的最小作用代价)

以同一相位同时固定三窗、参考味和全局最低点，逐高度选权的锐阶为 36。若跨所有正零点的径向刚度固定权和相位，十三个绕行项已能在每个有限高度唯一选出同一目标。加入单位辐边极限的全局能量比较后，四条候选相位段已全部排除至 104 圈；十四个绕行项给出达到 105 圈的见证。105 圈时只有负角差且 −0.01280≤x≤−0.00815 的分支可能成立。在指定见证相位达到这个门槛时，第 104 圈权必须超过 0.6589%，第 105 圈必须超过 6.8674%。全局真空和它的这些读数仍允许 100 个连续系数独立变化。固定高度、只扫第一只钟，100 个作用差恰能辨识全部 105 项权，每项的绝对误差放大至多 11.584 倍。直接用前 100 枚实际零点的完整作用也够，误差放大至多 9.849 倍；另选前 250 枚中的 100 枚可降到 2.49 倍。[百维权集合](replay/ch39-fixed-vacuum-weight-dimension.py)系数仍按参考味标定。对局部真空，只记录六面坐标的九位整数码 505，已经足以保住 31 圈下界，八位码 252 有 30 圈反例。[36 圈全局门槛](replay/ch39-reference-flavor-global-winding.py) · [跨高度固定权](replay/ch39-height-independent-flavor-vacuum.py) · [全相位下界](replay/ch39-common-all-phase-global-order.py) · [有限码](replay/ch39-finite-flavor-local-order.py)

**一个真实零点同时命中能量和味的误差窗。** 第 2,306,888,100,085 枚正零点用自身两钟通过三窗。其 105 圈作用高出同高度自由真空 4.857224×10⁻⁸，|Vub|² 的相对偏差为 +1.328335 ppm，有符号的 J 为 +0.811085 ppm。能量、两项味读数和三窗在同一背景上计算。若同时指定六项算术时间，该枚占总算术权必须低于 0.02536541%，实际零点正权可逼近 0.02534550%。[按编号重建](replay/ch39-fixed-vacuum-numbered-zero.py) · [联合开窗及自然下密度](replay/ch39-joint-zero-vacuum-flavor-density.py)

在同一联合见证上，荷 1 的三轻模与荷 2、−4 的三轻模分别比较。即使给十九个站点各任选一个相位来对齐，均匀输入的轻态落入另一荷重空间的概率仍分别超过 38.321% 与 37.290%。即使进一步允许任意重排十九个站点，两者仍分别超过 31.060% 与 31.097%。[轻空间的十种配对](replay/ch39-joint-zero-light-subspaces.py)

同一联合见证允许两种具有不同质子选择规则的相互作用扩张。给六维轻场顶点也使用原来的 105 圈权，在所考察的定向三角平均族内，Wilson 因子在该枚零点的模至少为 0.0314398418770995。取两支辅助电流正交可以保持重子数模三，取平行方向则产生非零的 QQQL 项。两种扩张有相同的壳真空和树级谱，电流方向仍需从物理相互作用导出。两支的区别只经重叠 $c=g_L^\dagger g_D$ 进入：在重子三重对称下，$1/M^2$ 阶的三重中性读数对它盲视，一个人为定义的静态接触读数比则从正交支的 1 严格增至平行支的 5/4。[选择律与静态读数比](replay/辅助电流取向的三重荷选择律与归一无关的静态接触读数.md) 另取一组仍选中同一真空的权，十二面正反等分因子可在该枚自身相位精确为零。[共用新权的树级相消](replay/同一真空的质子因子相消.md) [共同联络与质子算符](replay/ch39-fixed-vacuum-proton-currents.py)

对这枚联合见证可分别检验两项质量标定。固定钟弦分母 d=724，中心偶倍率 k 的允许整数只有 32；固定 k=32，d 的允许整数只有 724。两者同时变化时，d=724.19、k≈32.016797784 仍过三窗。原物理窗对组合 k/d² 很敏感，尚需另一条独立尺度关系。[连续尺度窗口与补偿](replay/ch39-joint-vacuum-scale-window.py)

第 37,179,176,867 枚正零点使用自身高度生成的两只钟，均距此固定真空不到 0.00001 弧度，105 圈归一作用高出同高度最低值约 5.790335×10⁻⁸。第 40,166,104,723 枚的六面味坐标更接近参考，|Vub|² 低约 1.314 ppm，有符号的 J 低约 0.802 ppm。两枚均过三窗，精确取等仍开放。沿用实际零点双钟等分布，另有下密度超过 1.82378×10⁻¹³ 的零点同时达到能差小于 10⁻⁷、|Vub|² 误差小于 2 ppm、J 误差小于 1.2 ppm。同时等角推动两钟时味读数精确保持，作用仍有约 1026.3463t² 的二次能量代价。[有编号零点的两种逼近](replay/ch39-fixed-vacuum-numbered-zero.py)

只记录六面坐标的八位码 252，全局真空仍恰需 36 圈；七位已有 34 圈反例。六个整数就能让每枚正零点高度的自由真空通过三窗并给出八位参考码。令第 1、2、30、32、33、36 圈共分 26 份，依次取 1、1、2、1、15、6 份，|Vub|² 与 J 的残差分别约为 +0.4210% 与 +0.2567%。同样六个绕数改分 6899 份，在全部有限高度可将两项误差分别压到 0.47 ppm 与 0.29 ppm 以下。[八位门槛](replay/ch39-finite-flavor-global-order.py) · [跨高度的整数作用](replay/ch39-small-integer-flavor-action.py)

把选权原则限制为“每多绕一圈，权重只降不升”，则一个由原壳两组整数相位确定的竞争点，能量比任何合窗且恢复参考味的相位都低超过 1/4。这条排除适用于任意有限圈数及可求和的全部阶。它允许局部真空，已有一组跨高度固定的单调权在目标相位上给出严格局部极小。四种直接用有钟面的裸相位相干叠加而生成的自相关权虽能随绕数上升，同样有一个竞争点在全衰减参数域低逾 1/256。将这条排除换算成需要重配的总概率，任一成功权列都离全体单调权超过 13/19200；已构造的 36、105 圈权的最近距离分别为 82.9243% 与 82.7174%。[前缀平均、几何级数尾界和局部见证](replay/ch39-monotone-winding-action.py)

在所有非增归一绕数权中，最少十位二进小数就能排除参考味的全局真空。参考整数码为 1011，同一竞争点对整码仍低逾 1/8。只留九位时，已经有通过三窗且共享参考码 505 的全局真空。有限支撑见证有严格的截断上界 10²⁴ 圈，其最小圈数待定。[单调权的十位门槛与九位反例](replay/ch39-monotone-finite-flavor-code.py)

只保留联合近真空开窗内的作用数据时，精确算术下仍存在 100 枚足以辨识权的实际零点。有两组共同真空权相差 2×10⁻⁹，却在整个开窗、全部有限高度只有不足 1.690×10⁻⁷⁵ 的作用读数差。这给只凭近真空数据反推出作用的精度代价一个明确尺度。[有限阶消去与整窗界](replay/ch39-near-vacuum-weight-resolution.py)

两组半周相差的开相位窗分别包含任意高的实际零点，并给出上述跨四问检验。三窗合取后，负味分支的概率为零，对谱权无附加假设。[两圈交点与相位符号的全域排除](replay/Ω复算说明.md#两圈强耦合筛选如何决定六面味坐标的符号) · [半周试验的假设与区间](replay/Ω复算说明.md#同一只壳钟转半周时四个物理分支的读数) · [曲率对全壳味坐标和负支份额的界](replay/Ω复算说明.md#三代与四层曲率如何限制全壳味相位)

若为三个荷分别选择零点概率以配平上述三个平方和，至少一种奇数荷与荷 2 的总变差距离，在仅转荷 1、仅转荷 3 的拼接中分别超过 6.459%、7.254%。[区间证明与各对的零点编号](replay/Ω复算说明.md#三种荷的质量平方和能否来自同一组零点)

同时固定两个混合概率时，两端各有三枚实际零点的正权见证。第二个概率的偏移沿用十一点约束试验的输入。[全谱上下界与六个开窗](replay/Ω复算说明.md#固定两个平均夸克跃迁概率时的全谱-cp-区间)

允许只在任意指定高度以上重配时，可以让每个高度带的算术质量、味质量和两项夸克跃迁均值全部一致，仍使整体 CP 相对亏额相差超过 0.842824 个百分点。[两组有限支撑谱权的构造](replay/Ω复算说明.md#只重配任意远处的零点时两项逐带跃迁读数能否决定-cp)

最小割模型中，两钟角距的上确界在 0.25625369 至 0.256255 弧度之间。按正零点个数的候选上密度小于 0.012050834%，此界也适用于被其包含的原候选集。[角域、密度与合格开窗](replay/Ω复算说明.md#最小割三窗的角距味坐标与零点密度)

对同一份十零点正权表，仅用算术时间辨识，归一已知时恰需 19 项：任取十八项都有另一张实际零点表与之相容。[十九项的最少性与有限精度](replay/Ω复算说明.md#多少个算术时间能辨识一张实际谱权表)

原分界 9 的三窗上，以逆高度平方为先验并用单位荷三角作用作 Gibbs 重标，满足六项算术时间的实逆温度至多有有限个，且全部位于闭区间 [−12158.64,98714.51] 之外。解集是否为空仍开放。[两侧尾端与有限性](replay/Ω复算说明.md#六项算术时间只容许有限多个三角吉布斯逆温度) 在二十三枚名单上，全部实数 β 一并排除。进一步，即使允许两个高度段独立归一，字典里的两份七点端点谱也各有一对内部赔率至少相差 14.0553 倍或 18.8422 倍。[七点谱的两段赔率](replay/ch39-gibbs-two-band-odds.py) [全谱必要温度与有限名单](replay/Ω复算说明.md#单位荷三角作用的吉布斯选权能否给出六个算术时间)

以逆高度平方为先验，六项时间迫使远尾相对低段的赔率放大超过 4.87×10¹⁴。[逐枚非单调及先验依赖](replay/Ω复算说明.md#六项时间怎样改变高低零点的赔率)

六项算术读数各保留 44 位二进制小数，整数运算就能确定第七项的 35 位整数码为 32071996606。43 位时，同七枚真实零点上已有两种输出码，故 44 位最少。[43 位反例](replay/Ω复算说明.md#第七码输入精度的最小值) · [六个输入码与分式证书](replay/Ω复算说明.md#六个有限输入码对第七码的有理数检验)

两种分界在真实零点前缀上可区分。取球壳最小割时，前 8359 枚中只有 8236、8359 通过三窗。再将站点内部可测量的投影扩为一对正负电荷，分界与轻模数会改变。[前缀排除与第 8236 枚](replay/Ω复算说明.md#最小割分界下的首枚三窗零点) · [双态反例](replay/Ω复算说明.md#正负荷双态的站点投影能量)

第 4,224,080,297,279 枚实际零点通过三窗，按 100∶13 计算的作用只高出同高度自由双钟全局最低值约 2.26473×10⁻⁷。[有编号零点的有限复算](replay/Ω复算说明.md#一枚逼近二十七圈自由真空的实际零点)

同一作用量选出的真空通过三窗后，把同一真空用于原夸克味读出，CP 不变量只有参考的 0.31352152718 倍。三条实际软辐边还严格解除了两个镜像真空的能量简并。[正角支的唯一性与三项味读数](replay/Ω复算说明.md#有限高度的软辐边选定真空的符号及夸克留出读数)

在自由双钟环面上把全局最低能量放进三窗，最大绕行数恰需 27。取第 1、27 圈权比 100∶13，有实际合格零点序列逼近同高度的全局最低能量。该权比仍是选择量。[全环面覆盖与 26 圈的排除](replay/Ω复算说明.md#让双钟全局真空通过三窗至少需要多少圈)

局部稳定要求至少允许 21 圈。第 226358 枚实际零点有正定 Hessian 见证，所用三项系数由该点拟合；同一作用在零相位还有更低能量。[到 20 圈的二阶排除与第 21 圈构造](replay/Ω复算说明.md#最小割三窗内首次严格局部极小所需的三角绕行数)

取所有不超过 18 圈的三角 Wilson 作用，允许任意归一非负权，三窗内的双钟梯度范数仍大于 3.00565。放宽到 19 圈首次能得到驻点，所给真实零点上的这组系数产生鞍点。[绕行次数的界与实际见证](replay/Ω复算说明.md#正系数三角作用最早在哪个绕行数允许三窗驻点)

把全部 529 个三角面的单位荷 Wilson 作用相加，每个合窗背景的双角梯度范数都大于 3.00565。在该模型中，驻点无法产生所需背景。[作用量的排除及扰动力下界](replay/Ω复算说明.md#全部三角形的单位荷作用能否选出最小割三窗背景)

原壳用三个三角形的实读数即可在三窗已知角域上还原双钟。只区分新分界的头两枚 8236、8359，单个面 (1,6,8) 的读数误差不超过 2⁻⁶ 就够。[三面反演与全部 529 面的分辨界](replay/Ω复算说明.md#几个原壳实三角能重建两只钟)

以同三个实三角各 26 位的读数作输入，直接从整个双钟环面反解，首两枚的五荷轻模数、两圈强耦合与曲率窗口也逐项通过。[两枚零点的三项有限输入与物理窗口](replay/Ω复算说明.md#三项有限精度实读数能否独立认证两枚零点的物理窗口)

对新分界前两枚 8236、8359，完整二分代价表需要 47 位二进小数首次区分；仅测最小割需要 48 位。在边权固定的独立联络变分中，所有切割代价对回路相位恒定。[可辨识的边权与相位](replay/Ω复算说明.md#完整二分读数能看见多少联络信息)

新分界仅需原球壳的边权。把最小站点方差选作物理分界是模型假设；由主联络选择该量及导出四维手征仍开放。[第 148341 枚实际零点、全域谱计数与重阈值](replay/Ω复算说明.md#中性站点方差给出的三代分界)

第七项在全体原三窗实际零点上的两个端点，各自的数值不确定度小于 2.389×10⁻¹⁸ 与 6.579×10⁻¹⁸；只取原二十三枚时得到更窄的精确可行区间。[两端的七枚支撑与全谱夹逼](replay/Ω复算说明.md#全部合格零点上的第七项能夹到多少位)

固定六项时间后，每一个后续整数序号都有可复算的上下界。允许任取径向坐标时，同两组四节点概率在每个序号同时达到对应一端。[预报范围与宽度公式](replay/Ω复算说明.md#六项时间能预报多远的下一项读数)

允许为每个给定序号重选满足六时间的谱权时，全部实际候选上的上确界在第 100 万项仍约为 0.39155545812。对每个有限序号，两条显式曲线将此上确界夹到 4.715×10⁻¹² 以内。[六枚固定零点与第七枚可移动零点](replay/Ω复算说明.md#已知六项时间任意晚的一项还能有多大)

中性壳的逐边响应、允许尺度与时间误差的三段浓缩，以及检验所用固定源和原候选支撑的条件见专题。[共同算术钟的三项检验](replay/ch39-共同算术钟的三项检验.md)

三个高度段分别为 3.8×10¹⁰ 至 4.5×10¹⁰、7×10¹⁰ 至 10¹¹、以及 10¹² 以上。这是对所有合格选权的必要条件，按高度计的零点枚数另有上密度界。[全谱三段及味读出占比](replay/Ω复算说明.md#六项算术时间将谱权集中在哪些高度)

仅固定两项味概率，单一味坐标所占概率小于 68.6803%。加入六项算术时间，一枚零点的味概率上界降到 39.0755%。[两项味读数的集中度](replay/Ω复算说明.md#两项味读数允许多大的单点权重) · [算术时间对中性响应的约束](replay/Ω复算说明.md#六项算术时间怎样固定平均中性响应)

上述全谱 CP 上界允许自由选权。下界用两个均含任意高实际零点的开窗构造，加上算术时间或选权作用后须另行求极值。[两钟角距与 CP 亏额的上下界](replay/Ω复算说明.md#自由选择三窗零点时平均-cp-亏额能到多少)

对于半周配对等权输入，单次双钟干涉通过后若平均 |Vub|² 精确，平均 J 至少低约 25.7736%。连续通过两次时，下界降至约 0.24849%。[配对模型与区间证明](replay/Ω复算说明.md#半周配对经双钟干涉读出时的-cp-亏额) · [按零点个数计的三窗上密度](replay/Ω复算说明.md#全体黎曼正零点中三窗候选的比例上界)

十一点例中额外指定的两项分别比参考高 1.360900010×10⁻⁸ 和 2×10⁻¹²。较窄区间的每个内部值也可用全谱有限闭路实现。在近最小尺度的任意合格谱权下，平均 |Vub|² 精确时，平均 J 的相对亏额都超过 3.81702×10⁻¹¹。[十一点的完整可行区间](replay/Ω复算说明.md#十一枚三窗零点能把平均-cp-破坏改变多少) · [全壳概率与 CP 不等式](replay/Ω复算说明.md#平均夸克跃迁概率与-cp-亏额的全壳不等式)

把相对逆平方先验的熵极小作为选权原则，十一枚与全部三窗候选各有唯一解。十一点解的两个留出值和全谱相对熵的上下界均有区间复算。[唯一性和数值](replay/Ω复算说明.md#以逆高度平方为先验的唯一熵极小谱权)

全谱熵解逐枚精确赋权时，任意固定二进小数位的辐边亏额配上连续双钟相位都不足。一条原壳精确辐边能恢复所需高度坐标，且径向差最迟在高度逆十二次幂出现。[辐边反演、有限读数与六阶证书](replay/Ω复算说明.md#一条极点辐边对全谱熵选权的作用)

给定全谱熵乘子，辐边与六面坐标分别取 b+154、b+54 位足以把对数权误差压到 2⁻ᵇ。重新选权的有限高度截断也有理论界；全谱 J 的数值尚待求。[坐标精度与截断误差](replay/Ω复算说明.md#全谱熵权的有限坐标精度与截断高度)

把十一枚做成整数票、再按七个读数接受有限序列，可以从多项计数导出接近 6.83812% 的条件 CP 亏额。每个样本分摊约 50.08072 位的接受信息代价。[有限次数例与概率界](replay/Ω复算说明.md#有限公平位抽样对十一点-cp-亏额的条件选择)

对一次通过或拒绝的物理选择器，全谱最优通过率小于 4.42870×10⁻⁵。有一个最优方案至多在七个高度上部分放行。在允许受控双钟闭路和辅助寄存器时，任何严格低于最优值的正通过率都有有限测量实现，全谱最优端点则超出所有有界步数双钟电路。十一枚名单的端点可以达到，预先固定路径叠加时，最优放行恰需 363 次双钟查询。更一般的查询电路需 243 至 363 次，完整标签辨认已有 2150 次的构造。[全谱对偶、有限闭路和通过率界](replay/Ω复算说明.md#受控闭路与单次谱选择的最优通过率) · [最少查询数的证书](replay/Ω复算说明.md#最优放行在固定路径叠加中恰需三百六十三次查询)

全谱闭路解保证上述五项时间、味驻点和平均跃迁概率。63 条边的上界仅对 22 个编号成立；全谱长度上界的具体数值仍待复算。两种闭路结论都属于所指定模型的书面证明。[闭路构造与适用范围](replay/Ω复算说明.md#同一极点的有限闭路可以实现哪些谱权读数) · [短路径的区间证书](replay/ch39-short-arc-born-weights.py)

<details>
<summary>三窗、尺度、谱权倍率与留出读数的逐项数值</summary>

```text
前三项物理窗口取 [1]+[2]+[4]。第 8359 枚首次同时通过。
沿用另一枚的味校准，这枚零点的 |Vub| 比参考值低 23.026%。

再用这批候选检验算术时间和参考夸克混合能否共用谱权
   +-- 完全共用权重 ........... 前四项可精确，第五项被排除
   `-- 味侧乘一次中性壳响应 ... 七枚实际零点精确给出前五项，第六项有正向偏差
       共同尺度必须超过 2899267716.58，整数 2903616618 已有七枚实际零点解
       加入平均 |Vub|²：八枚在 A=2903600000 精确成立，留出的平均 J 低 6.0833%。
       该尺度及以下必须使用编号至少 106969920543671 的零点；逾 23.893% 的权重在高度 1.5×10¹³ 以上。
       在全部三窗候选上，基础概率必先降后升；对数高度上的任一对数凹处方须作超过 259 倍的相对校正。
       高斯行列式选权：中性核 B≥1/128 时排除任意同号幂乘积；B≥10⁶ 时此排除覆盖任意磁边相位。
       若在相同质量与 B≥A 处正负幂配平，逆平方先验要求总正幂超过 3.20571×10²⁷。
       把第 [4] 问的四层净偏振直接代入高斯权，任意核尺度的三点校正小于 3.857，所需倍率大于 259。
       原边两步开路或三步闭路组成的任意同荷相干叠加，Born 效率倍率小于 3.705×10⁸，所需超过 2.28327×10¹⁴。
       再要求平均 |Vcb|² 也精确，共同尺度必须超过 1.37047×10¹²。
```

</details>

图中的耦合值使用选定的两圈阈值处方，曲率比使用已标定的牛顿项。算术时间是零点谱的一组加权读数。保持参考味行列式驻点且读出效率倍率至多 19 时，前五项精确迫使第六项高出参考值至少 1.32318×10⁻⁸。在允许任意倍率至多 19 的味效率时，偏差下确界约为 1.32318575047×10⁻⁸。把函数固定为原球壳的一次中性响应，锐下确界升至 1.33015563912×10⁻⁸；已有七枚实际零点的偏差比它高 0.0430%。即使六项都允许在各自的二进制小数格内移动，36 位同格仍被排除。[模型内证明与复算](replay/Ω复算说明.md#一次中性壳响应后第六项算术时间的偏差) · [七枚零点的编号与独立复算](replay/Ω复算说明.md#七枚有编号的三窗零点与五项时间) · [固定响应的锐界](replay/Ω复算说明.md#固定真实中性球壳读出时第六项的锐下确界) · [最小尺度上下界与强制使用的编号](replay/Ω复算说明.md#一次中性壳响应与五个算术时间所需的共同尺度)

```text
黎曼零点实际高度  +  十九点贝伦德球壳的两组弧角差
                    |
                    v
          两个相位 -> 同一带荷质量算子
                    |
                    +-- 重模质量谱
                    |   |
                    |   +-- [1] 三力交汇与电弱尺度
                    |   |   给定场表和阈值，两圈反推强耦合约 0.1184
                    |   |   待导出重阈值、Higgs 质量和电弱尺度
                    |   |
                    |   +-- [4] 引力与暗能量
                    |       标定牛顿项后，四层一圈项可接近目标至千分之二内
                    |       待导出协变连续极限、牛顿常数及全部真空能
                    |
                    +-- 各种荷的轻模与投影
                        |
                        +-- [2] 三代与手征
                        |   固定分界 9，前 8192 枚中有 67 枚在五种荷上各留三模
                        |   待导出分界、手征边界和四维相互作用格点理论
                        |
                        +-- [3] 质量、混合与质子
                            两枚零点可分别拟合九个带电费米子质量及夸克混合
                            指定镜像三角加可调实旋转，生成参考夸克混合恰需 28 圈
                            单枚零点也可用两个边界站点，经五次校准脉冲重建夸克混合
                            逐边实动能配固定站点势，同时保两枚轻谱时无法混合三代
                            待导出共同味作用律、轻子混合与质子选择定则

同一批零点 -> 算术枢轴：七枚恰能匹配前三项，加入 8359、95478 后恰能匹配前六项。
全部三模零点 -> 可按项数重选尺度、零点和正权，精确复现任意指定的有限前缀。
    |
    +-- 原尺度 a=1：要精确复现前 40 项，超过 87.818% 的权重必须在三模支撑外。
    +-- 只用三模零点：前 41 项逐项绝对误差至多 2^-176 时，必须有 a>588.4188。
    `-- 预设任意有限尺度上限：终有某个有限前缀无法精确复现。
全部实际零点 -> 给前 41 项各留 2^-176 的绝对误差，两种尺度有不同的谱权要求。
    +-- a <= 588.4188：a 距 1 不到 1.01e-16，超过 87.8256% 的权重须在三模集合外。
    `-- a > 588.4188：前 8192 枚的权重加起来小于 9.07e-25。
五荷的轻、重模一起读 -> 在逐荷固定非负效率模型中，完整算术序列恰要求
                        a=1 且每种荷内轻、重效率相等。不同荷之间的效率仍自由。
[2] 的五荷轻模个数 -> 对标准算术权作非负线性调制时，计数项份额必须小于 7.8e-9。
[2] 三模 + [1] 强耦合 + [4] 四层曲率 -> 三项条件首次同现于第 8359 枚。
    +-- [3] 沿用先前味校准，|Vub| 约 0.002873，比目标低 23.026%。
    |       固定这枚的辐边，连续壳上兼顾参考味和三项物理窗至少需转约 0.0276892 弧度。
    `-- 算术前 41 项：a <= 588.4188 时，三项共同候选最多占 3.8541% 的权重。
全部正零点 -> 费米子行列式选中参考 CKM 的唯一尺度 A≈100339.669316594。
    +-- 同一 A 用于算术枢轴：自由正权在所有实际高度上恰能复现前 18 项。
    +-- [2] 再限为五荷各三轻模：恰能复现前 13 项。
    `-- [2]+[1]+[4] 同时通过三模、强耦合与曲率窗：八枚正权恰能复现前 7 项。
算术时间与 [3] 的味行列式进一步共用每枚零点的概率
    +-- 在参考尺度，六枚正零点可精确满足前四项，并让参考夸克混合成为唯一最大点。
    `-- 在任意尺度，只要保持该驻点，前五项的最大绝对误差必超过 2.53705e-10。
    三窗同时限制每一枚零点：四项共用解要求 A>41312660.31094，五枚实现在 A≈41312675.40982。
    五枚解逐枚平均时，等效 |Vub| 低于参考约 8.0003%。
    A=41312680 时改取七枚，同一组正权也可精确满足参考 |Vub|²；留出的 |Vcb|² 高约 5.69e-13。
    七点解中全部九个夸克概率最大绝对误差 < 9.214e-9，逐背景平均的 CP 奇不变量 J 低 1.4093%。
    同一尺度加入两枚候选，可行权重给出的平均 J 亏损覆盖 1.4093% 至 2.1316%。
    第五个算术时间向下读 22 位，任意尺度、零点和非负权重都是 4040282，参考为 4040283。
    四项时间各允 2^-33、味驻点导数允 2^-38 的误差，仍然分开。
    五项同精度时可同时命中 30 位，31 位全域排除。最大绝对误差下确界约 2.5597450743e-10。
    味侧允许不同效率时，五项精确要求最大/最小的下确界为 18.49684338…。
    十九点中性壳的预解式迹可同时实现五项和味最大点；六项至少三个同类因子，四十一项恰需三十三个。
    两个概率同时精确保持，当且仅当所有概率都在参考六面相位；任意正权若也保四个时间和参考驻点，
    在 A≤19528394760 时均被排除。
    给定任意有限味精度，每个充分大的 A 上都存在七枚三窗零点，保住四项时间和平均 |Vub|²，
    并让每个背景的其余指定味读数都进入容差。所需尺度上界和独立选权律待求。
    +-- 任意尺度：首枚 8359 的权重 < 2.635e-9。逆高度平方权乘随高度不增的效率，全部被排除。
    |   将谱权放宽到逆高度的 s 次幂再乘不增效率，s≥1.00001485 仍被全尺度排除。
    |   十倍高度带内有候选相对首枚的逆平方谱效率须超过 1.95557e8；至多 24 个壳热迹因子做不到。
    `-- 若还要逐枚平均保住两个下型质量矩：任意正权都需 A > 19528394760。
[2] 的轻模给 [3] 提供混合空间。[3] 的重模耦合会改变 [1] 的阈值和 [4] 的真空项。
```

以同一组概率同时计算算术时间与参考味行列式，得到四项的正例和五项的排除。两个读数系统共用的权重仍由校准确定。[共用谱权的推导和复算](replay/Ω复算说明.md#算术时间与参考味行列式共用谱权时的四项分界)

三代、强耦合和四层曲率同时筛选时，四项算术时间与参考味行列式可共用五枚实际零点的权重。可行尺度下确界已夹在相距不到 15.10 的两界之间。[尺度证明、五枚编号与留出的混合检验](replay/Ω复算说明.md#三个物理窗口内共用四项算术时间与味行列式的尺度界)

排查到第 22027 枚，恰有四枚通过三窗。若给首枚非零权重，要同时守住四个算术时间和集体味驻点，其他某枚相对逆平方谱的效率必须超过首枚 72282 倍。[谱权的全尺度限制](replay/Ω复算说明.md#四项共同读数强制首枚三窗零点的谱权) · [同时保持质量矩的尺度下界](replay/Ω复算说明.md#同时精确保留两项下型质量矩所需的尺度)

四个算术读数要求超过 29.045% 的概率落在相差十倍的高度带内。计入该带内全部实际零点，可进一步排除幂指数 s≥1.00001485 且选取效率不随高度增加的全部赋权。[幂律排除及有限窗不等式](replay/Ω复算说明.md#四个算术时间对幂律赋权的全尺度排除)

把逆平方谱的可用权重限制到这个十倍高度带，所需效率倍率升至 1.95557 亿以上。五种荷的球壳热迹有全温度上界，允许质量一次与平方时，至多 24 个因子的正乘积仍不足。[球壳证书与谱权倍率](replay/Ω复算说明.md#指定高度带的谱权增益与十九点壳热迹)

七枚三窗候选在整数尺度 41312680 同时满足四项时间、集体参考混合与单项平均夸克跃迁概率。还可对全部三窗候选使用七峰正有理响应，各峰依目标选定。[谱权、质量矩留出检验与有理响应](replay/Ω复算说明.md#七枚三窗零点同时复现算术时间和夸克跃迁概率)

两个底夸克跃迁概率的特定正线性组合在参考六面相位处有严格全局最小值。该曲率给出任意背景混合的精确限制。[两个 CKM 概率的充要条件](replay/Ω复算说明.md#两个夸克跃迁概率同时保持参考值的条件)

对任何给定有限味精度，在每个充分大的共同尺度上，七枚真实零点足以精确保住四项时间、参考集体味相位和平均 |Vub|²，同时任意逼近其余连续味读数。[有限精度构造与所用等分布](replay/Ω复算说明.md#七枚实际零点对任意给定有限味精度的实现)

在同一七点解上，Jarlskog 不变量的平均保留了 1.4093% 的相对亏损。精确保住平均 |Vub|² 与平均 J 也要求所有有权背景都在参考六面相位。[CP 奇读数与全谱投影交叉核验](replay/Ω复算说明.md#七点解的全部夸克概率与-cp-奇不变量)

在同一有限九点名单上，四项算术时间、三窗与平均 |Vub|² 相同的模型可给出不同的平均 J。提高共同尺度后，任意指定的 0 至 12.276863% 之间的相对亏额均可用至多八枚实际零点精确实现。[九点区间与高尺度构造](replay/Ω复算说明.md#同一批算术与规范条件容许的-cp-范围)

精确满足四项算术时间与参考味驻点时，第五项的全域上下界约为 0.963278306636895970 和 0.963278478925447241。两端都可用实际三窗零点任意逼近。[全域锐界与有限精度证书](replay/Ω复算说明.md#任意共同尺度与正谱权下第五个时间的锐界)

允许五项同时在各自二进格内移动，30 位仍有三窗实际零点解。统一提高到 31 位时，第五项至少差 45.57 个格宽。[最小最大误差与同位数证书](replay/Ω复算说明.md#五项算术时间同时读取的最小最大误差与三十一位分界)

算术与味源共用零点，允许读出效率随背景改变时，五项精确所需的最小倍率约 18.49684。十九点中性壳的一条零模与十八条正模给出足够响应；三零模扇区的同类迹不足。[倍率锐界](replay/Ω复算说明.md#味读出相对算术读出所需的最小效率倍率) · [中性壳构造](replay/Ω复算说明.md#十九点中性壳的预解式迹可补足第五项)

五至四十一项的效率界和中性响应最少幂次均已按项判定。前四十一项精确时至少需要约 1.01349×10⁴² 的效率倍率，同一中性响应的 33 次幂足够。[项数、倍率与幂次](replay/Ω复算说明.md#前四十一项算术时间所需的味读出倍率与中性响应因子数)

书库 M.2.5 已引用冻结的 `harmonic_zeta_collision_limit`，给出调和加权的零点碰撞极限。该 Lean 声明接收 RH 和一致的 Gonek 零点和估计。RH 参数可由已证的经典 RH 提供，一致估计仍须单独建立。trureturing 随后冻结了有限 Landau 围道的右竖边估计，这是形式化所需一致估计的一步。把这些估计用于两只壳钟，还需控制同一高度窗口内的双相位命中；各项算术权仍需从作用量导出。[书库更新](https://github.com/the-omega-institute/trureturing-books/pull/1347) · [碰撞极限的冻结证明](https://github.com/the-omega-institute/trureturing/pull/34387) · [Landau 围道右竖边](https://github.com/the-omega-institute/trureturing/pull/34412)

按零点编号穷举到 8359，前 8192 枚恰有 67 枚五荷三模，其中 22 枚通过两圈强耦合窗、2 枚通过千分之二曲率窗、0 枚同时通过。沿用同一场表和牛顿标定，第 8359 枚在已认证的交点分支上最先同时通过三项。将第 11661 枚的味校准移到这里，|Vub| 约 0.00287268，比参考值低约 23.026%。[按编号的完整排查与留出的味读数](replay/Ω复算说明.md#按编号首个同时通过三代两圈强耦合与四层曲率窗口的零点)

对同时通过三个物理窗口的全部实际零点，即使自由重赋权，只要共同逆高度因子至多为 588.4188 并在 2⁻¹⁷⁶ 的逐项误差内复现前 41 项，它们合计就不到总权重的 3.8541%。全部权重若只放在共同候选上，则尺度必须超过 598.6724。依标准逆平方赋权时，将所有更高零点计入上界，该集合的总概率仍小于 0.6682%。[共同物理窗口与算术权证书](replay/Ω复算说明.md#三项物理窗口共同候选在算术谱中的权重)

在第 11661 枚校准的中性味模型内，完整 CKM 模方与下型三个汤川奇异值的平方和，都能单独辨认同一个六面相位。第 8359 枚的质量平方和相对参考低约 7.58×10⁻⁷。若在连续壳上恢复全部参考混合，两钟中转角较大的一个至少要转 0.02504690838 弧度。[质量、混合与单模行列式的辨认条件](replay/Ω复算说明.md#由下型质量平方和或完整夸克混合辨认双钟相位)

固定第 8359 枚的辐边减量，在连续相位环面同时恢复完整参考混合、三代、两圈规范窗和千分之二曲率窗，所需最大单钟转角的下确界在 (0.02768915,0.02768920) 弧度。仅以最近相位恢复味时，曲率比为 1.00440638。[连续角距的上下界与逐点见证](replay/Ω复算说明.md#从第-8359-枚同时达到参考味与原物理窗口的连续壳转角)

用实际正零点组成的归一费米子行列式，恰在一个共同尺度 A≈100339.669316594 上以参考六面相位为唯一最大值。每个有限前缀也有合适尺度，其最小值随前缀严格增大。尺度由校准味张量反推。[全谱唯一性、有限乘积和截断收敛率](replay/Ω复算说明.md#正零点费米子行列式的唯一尺度与有限前缀)

将算术时间核与参考味行列式固定在同一尺度 A≈100339.669316594，允许所有实际正零点和自由正权。十九个实际节点可精确复现前 18 项；要求前 19 项时，至少一个绝对误差超过 6.62×10⁻³⁰。[正权构造与下一项的排除](replay/Ω复算说明.md#由参考味行列式确定尺度时算术时间前缀恰为十八项)

在参考味尺度上，若承载算术时间读数的每枚零点还须有五荷三模，可复现的连续前缀恰为 13 项。十四枚的正权给出下界，两个相邻三模候选之间的空隙把 14 项最大绝对误差推到 6.10×10⁻²⁵ 以上。[三模支撑与算术分离](replay/Ω复算说明.md#参考味尺度与五荷三代共用的算术前缀恰为十三项)

沿用相同参考味尺度，每枚算术支撑还须同时通过三代、强耦合和曲率窗口时，恰能精确复现前 7 项。八枚候选各自承担超过 2.13% 的权重；前 8 项的最大绝对误差必超过 2.43×10⁻¹⁸。[完整物理支撑的正例与分离证明](replay/Ω复算说明.md#参考味尺度与三个物理窗口共用的算术前缀恰为七项)

参考味尺度上的任意实际零点混合要在 10⁻⁷ 的误差内复现两个算术读数，超过 20.006% 的概率必须落在六面相位与参考相差超过十亿分之一的背景。两个独立下型质量矩因此无法同时精确保持。[共同高度带与质量矩分离](replay/Ω复算说明.md#两个算术读数与未分辨背景的下型质量矩)

第 28325 枚的同一壳谱给出五荷各三模，在指定重阈值下反推强耦合约 0.11838。沿用第 11661 枚的味校准，得 |Vub| 约 0.0036693。标定牛顿项后，四层一圈曲率约为目标的 0.99941058 倍。[同谱各项读数](replay/Ω复算说明.md#电弱破缺后的热核配平与希格斯真空能)

允许任意实正交味旋转时，原五枚基点的三角回路最少 42 圈。换用第 28325、48067、58214 枚组成的指定三角，最少 28 圈。后两枚各保留五荷三轻模，按原重谱处方，两圈反推强耦合分别约 0.11844 和 0.11833。两组基点都按参考 CKM 选择实旋转，物理回路的选择律仍开放。[镜像候选的范围、上下界与同谱读数](replay/Ω复算说明.md#镜像候选三角的二十八圈与同谱读数)

用荷一轻谱投影选通味平面时，一个固定站点的所有实强度脉冲都给 J=0。用两条边界射线的端点，第 28325 枚的五次脉冲可重建参考 CKM，同一组强度在第 48067、58214 枚分别给 |Vub| 约 0.003799 和 0.003746。在七枚已核对零点上，即使让首尾各任选十九站且扩大两个目标角的窗口，所需首尾强度的大者仍超过小者的 1.0548 倍。这个下界容许中间有任意 13 平面幺正作用。[构造、取向、跨零点读数与强度下界](replay/Ω复算说明.md#从两个边界站点产生夸克混合与首尾强度下界)

若生成元只沿十九站原有边作用且保持轻重分离，任意非零轻生成元都需要一个重空间作用。在 28325、48067、58214 三枚上，最小重块的 Frobenius 范数是轻块的 0.00673 至 0.02161 倍。混合轻代际还必然耦合不同重质量。第 28325 枚的五次脉冲可以逐一局域实现，重空间总酉矩阵距恒等小于 0.006338。[局域实现与重质量对易子](replay/Ω复算说明.md#原壳边上实现三代旋转所需的重谱作用)

若再要求两个实际零点共用同一个十九维酉矩阵，且都严格保持各自三维轻空间，第 28325 枚分别与第 22027、48067、58214 枚的主角都排除了代际混合。固定第一枚的参考 CKM 并允许任意十六维重作用，在第 48067 枚三个轻态等权输入时，最少约有 6.94×10⁻⁹ 的概率进入该背景重空间。谱依赖的统一作用律仍可在不同背景给出不同矩阵。[跨背景固定作用的下界和上界](replay/Ω复算说明.md#同一站点矩阵跨零点时三代混合必有的轻重跃迁)

对固定的十九维矩阵还有精确计数。在 28325、48067、58214、22027、11661 五枚上同时保持轻重分解，沿原壳边作用的共同生成元只能是单位矩阵的标量倍。任何四枚都留有一个局域的非标量候选。放开距离后，再加入 11934 和 12207，所有共同矩阵恰为坐标轮换的二次多项式，七枚同样是最少可能数。[五枚与七枚的最小性证明](replay/Ω复算说明.md#五枚零点固定原边局域生成元七枚固定全站点交换代数)

让边相位随零点改变，而全部站点势及逐边磁动能系数跨背景共用。在 28325、48067 上均严格保持轻空间时，唯一作用族是 aI+bLₙ，Lₙ 为该背景的原磁拉普拉斯。即使每边再加独立有向电流，五枚背景也强制同一结论。两枚和五枚分别是两类系数唯一性的最小可能数。[协变边动力学的刚性与稳定界](replay/Ω复算说明.md#同一组系数乘实际零点边联络的两枚和五枚判据)

在逐边线性类之外，取 T=(3/4)Lₙ(Lₙ−cI) 与有限有理响应 (I+T¹⁶)⁻¹，只从原边和三个边界站点组合出五次酉作用。固定第 28325 枚校准的有理强度，在七枚上都能把理想混合门的轻块逼近到 10⁻¹¹ 内，三个轻态等权入重的概率均小于 1.70×10⁻³⁰。[同一有限公式与适用的七枚零点](replay/Ω复算说明.md#用有限有理壳响应跨七枚零点实现夸克混合)

在算术枢轴的正谱模型里，原七枚壳候选最多复现前三项连续时间读数。单加第 8359 枚增至四项，单加第 95478 枚增至五项，两枚都加时恰为六项。各集合的上界覆盖所有正权和共同尺度。新增的两枚均满足五荷三轻模，按原重谱、牛顿标定分别反推强耦合约 0.11842、0.11844，四层曲率约为目标的 0.999351、0.997846 倍。[九枚正谱支撑、严格上限与共同物理输入](replay/Ω复算说明.md#九枚实际壳候选与算术枢轴前六项读数)

即使只要求前两项，九枚基点上的谱权也须在至少一对相邻高度上上升超过 14.827%。最大相邻倍率的可行下确界在 (1.14827,1.14828)。将标准逆高度平方权限制到九枚，校准首项后第二项低 0.0000363533。[权重增长的全尺度界](replay/Ω复算说明.md#九枚零点命中前两个算术读数所需的权重上升)

在五种荷、所有温度上，三零模加十六重模的单扇区热迹，随相邻背景上升最多小于 1.148%（质量平方热迹）。任意正混合的十二因子乘积也达不到算术首两项要求的 14.827% 上升。用同一壳给算术枢轴赋权，因而还需能区分这些背景的其他结构。[全温度核验与适用的谱权类](replay/Ω复算说明.md#九枚候选的带荷壳热迹能否给出算术谱权)

允许在十九个站点、五种荷上任意非负混合三轻模的对角读数，也无法同时给出前两项时间目标。改在荷六的极点与最近邻之间读出相干项，等强双站点探针以约 0.99901810 的可见度可同时给出前两项。未参与标定的第三项低于目标 4×10⁻⁷ 至 5×10⁻⁷。[相干辐边的最小支持及留出检验](replay/Ω复算说明.md#同一壳轻谱的相干辐边给出两个算术读数)

若先从荷一的轮换不变纯态无误判别这九枚，再按已知概率给算术读数赋权，两份态已可覆盖全部九个标签，但每个标签的最优共同成功率约 2.37133×10⁻²²。对同一制备和读出要求，成功率至少一半的最小副本数为 19458133657。[最小副本数与共同效率](replay/Ω复算说明.md#从壳轻态无误识别九枚候选的有限副本代价)

沿用原高度单位时，完整正零点谱中的五荷三轻模支撑无法单独复现第一个算术时间读数。前 8192 枚有 67 枚通过分界 9，最早为第 200 枚。通过者在完整逆高度平方谱权中的比例介于 0.093642% 和 0.771815% 之间。即使完全自由重赋权，要复现第一项也须给其他实际零点超过 32.092% 的概率。[全谱尾界、首项排除和尺度下界](replay/Ω复算说明.md#五荷三轻模在完整黎曼算术谱中的权重)

关于任意有限算术前缀有一个模型内结论。给定项数 k、曲率容差和充分大的共同逆高度尺度，能选 k+1 枚同时满足五荷三模、两圈规范窗口与四层曲率容差的实际零点，以正权精确匹配前 k 项。预先给尺度任何有限上限，则存在某个有限前缀无法用三模零点复现。前 41 项即使容许每项绝对误差 2⁻¹⁷⁶，也要求尺度超过 588.4188；若保持原单位，要复现前 40 项，至少 87.818% 的概率须落在三模支撑外。存在性允许重选零点与权重，尺度和权重的动力学仍开放。[两个量词命题、有限矩与缺失零点窗口](replay/Ω复算说明.md#任意有限算术前缀与三模壳的共同尺度)

放开到所有实际零点，上限 588.4188 以内，前 41 项要求的两个高度窗口只有第 1、2 枚能同时命中。它们的权重分别约为 21.66304%、9.79365%，前十二枚的权重均严格为正。高于这道尺度，前 8192 枚的总权重必须小于 9.07×10⁻²⁵。保持上述尺度上限并逐渐提高精度和项数，整个权重分布趋于标准逆高度平方分布。三模集合以外的极限总重介于 99.2281% 和 99.9064%。[尺度、逐点权重与有限前缀恢复证明](replay/Ω复算说明.md#四十一项读数对实际零点尺度与逐点谱权的约束)

若把每枚标准逆高度平方权乘以常数背景加五荷轻模数的任意非负线性组合，再归一，则 41 项算术读数要求计数项在总权重中的份额小于 7.8×10⁻⁹。单靠轻模数赋权的模型因此被排除。对任意权重的大尺度分支，还必有某枚的权重超过较低一枚的 4.7×10¹⁴ 倍。[谱权上升与五荷计数排除的推导、文献和复算](replay/Ω复算说明.md#大尺度要求的权重上升与五荷轻模计数的排除)

把极点与最近边界站点的读出推广到任意二阶半正定探针，在所有零点的标准逆高度平方权上作调制。五种荷分别检验，单独使用固定一荷的该辐边读出都无法承担全部算术权。含常数背景时，荷六的读出份额小于 4.16×10⁻¹³，五种荷中最宽的上界为 4.87×10⁻⁸。[双站点模型、逐荷上界与复算](replay/Ω复算说明.md#同一条壳辐边上完整正探针对全谱算术权的限制)

同时按轻模数和重模数计入各荷时，完整算术序列在这个模型内给出充要条件：尺度为一，每一荷的逐轻模与逐重模效率相等。有限精度下，前 41 项把五个效率差的绝对值之和乘 19、再除以平均总响应，限制在 2.212×10⁻⁷ 以下。各荷之间的总效率由其他读数决定。[效率辨认与全谱归一](replay/Ω复算说明.md#同时读出轻重壳模时算术时间序列对效率的辨认)

保留高于 H 的全部零点，以标准逆平方赋权，再按任意固定正平均壳相位窗取样，H/γ 的极限分布为 [0,1] 上均匀分布。即使使用三代、规范与曲率共同达标的固定窗，优化共同尺度后，前两个算术读数的极限最大误差仍约为 3.71810906×10⁻⁶。目前未给出失配出现的显式高度起点。[尾权分布、最小误差与适用窗口](replay/Ω复算说明.md#标准逆平方尾权与固定壳相位窗口的算术时间极限)

两类质量比检验均取三个轻 Higgs 模和三个部门共同的顶角。在第 22027、28325 枚上，七个轨道取任意非负权重，得到的上型夸克／带电轻子比都小于 3.34，1 TeV 参考窗下端为 84.98147。另一构造以均匀站点项和三种单腿单步输运作任意共同复叠加，上／下型和上型／带电轻子两个比值至少一个低于相应参考下限的 2.363%。[七轨道检验](replay/Ω复算说明.md#七个轮换轨道各取非负权重的局域汤川顶角) · [单边输运检验](replay/Ω复算说明.md#同站点项与一条腿沿球壳边平行输运)

把三条腿的邻边输运组合成八项后，能在单枚零点上拟合完整夸克混合与九个带电费米子质量。对任意成功的系数和轻 Higgs 真空，两个重费米子之间的上型汤川块在两枚上的谱范数分别须超过 16.63、16.68。沿该真空线性加入 Higgs 场，既有重阈值的每色费米子质量四次迹，其二次背景系数必超过 3.45×10³⁴ GeV²。这个条件把第三问的味拟合接回第一、四问的重场和真空配平。[八项输运的见证与全域下界](replay/Ω复算说明.md#三条腿各走一步时的质量混合与重费米子耦合)

每条腿独立混合原场和单步输运后，三个场的一个乘积项给联合质量判据小于 0.267，命中参考输入需要至少 1。两枚各有一个由两个乘积项组成的见证，可同时拟合九个汤川值与四项夸克混合。两枚分别校准，交换系数时两次检验均失败。[最少项数、两个见证及交叉检验](replay/Ω复算说明.md#分别拟合两枚零点所需的最少乘积输运项)

进一步让 11661、11934、22027 共用任意八个复系数，同时允许每枚独立改变 Higgs 真空。三个候选的六个总质量比不能同时达到各自参考下限的 98.7%。[三枚候选的共同系数障碍](replay/Ω复算说明.md#三枚候选共用任意八系数的质量比障碍)

用同一个矩形手征质量映射 B 构造有限有理响应，以 Higgs 背景 h² 决定重模衰减。每条费米子腿使用两次该响应，已校准的轻质量与混合得到保留。在第 22027、28325 枚上，h=v 时新费米子顶角带来的一圈真空增量在整个 M_Z 至 M_P 减法尺度内均小于暗能量参考密度的 2.49×10⁻⁹。该响应是新增作用律，三枚共用轻味系数的障碍仍在。[质量映射构造](replay/Ω复算说明.md#用手征质量映射和-higgs-背景压低重模顶角) · [真空增量与适用范围](replay/Ω复算说明.md#重费米子一圈真空增量与两次有理响应)

同一顶角内若允许一个轻 Higgs 双重态的四个实分量独立作自由高斯涨落，Q=1 TeV 时新增费米子势绝对值达到参考密度的单分量标准差，在两枚上分别约为 1.122 和 1.127 TeV。[涨落模型及数值区间](replay/Ω复算说明.md#轻-higgs-单顶角高斯收缩与暗能量参考值)

另一种精确实现把重子三重性在每个原始重模上平移一单位，可同时保留轻味矩阵、禁止含重费米子的普通汤川顶角与低能单质子衰变。三重性可提升到无局域反常的连续规范模型。十九站点的轻投影所有非对角元均非零，该分级作用于谱空间。[荷、手征边界与几何限制](replay/Ω复算说明.md#用同一重子三重性保护质子并排除含重夸克的汤川顶角)

固定轻重模三分级，并给十九个站点各自独立的超荷生成元，T 共轭与对易要求的最小矩阵李代数为 su(19)⁵⊕u(1)，维数 1801。只允许一个站点独立于公共超荷，维数已为 17。两种不破缺实现都不能保留所拟三维质量核。[站点超荷与分级的有限闭包](replay/Ω复算说明.md#固定轻重三重性与站点规范联络的最小闭包)

允许轻重分级随壳谱搬运，22027 与 28325 的对称平均链在每种荷下恰有六个奇异方向需要补足。五枚零点的投影三角闭路本身只给三个相位。给定任意实味旋转后，仅用这些夸克三角提供复相位，重建参考 CKM 恰需 42 圈。41 圈的四元乘积相角至多 1.115814 弧度，参考值为 1.139034 弧度。[有限输运与 CP 相位](replay/Ω复算说明.md#随壳谱搬运三重性的有限链与夸克-cp-相位)

### 各模型的数值与实验约束

```text
真实黎曼零点高度 + 19 点贝伦德球壳的两组弧角差
                    |
                    v
             两个相位 -> 同一质量算子的带荷谱
                    |
                    +-- [1] 三力、电弱尺度   有条件规范交点；Higgs 质量与真空期望值仍是输入
                    +-- [2] 三代与手征       固定分界和手征边界，五种荷各留三个轻模
                    +-- [3] 质量、混合、质子 校准后跨零点计算夸克混合；禁衰变需要紫外对称
                    |       不标定系数，逐站点单 Higgs 耦合：三个轻模任意混合的粲/顶比 >0.0272，参考约 0.00361
                    |       两枚上要给出上下夸克整体质量比，Higgs 真空在十六个重模中的平方份额须超过 99.858%
                    |       若该真空也是 125.25 GeV Higgs 方向，原壳质量平方的厄米改动须超过 2.015 x 10^28 GeV²
                    |       保留轻 Higgs，在右手夸克上作任意共同单调平滑，整体质量比仍小于 1.557
                    |       折叠若覆盖零 Higgs 场，每侧至少 45 维；顶质量若饱和折叠上限，光滑径向顶角为零
                    |       有理 Cayley 质量律配最少顶色六维，同末态的胶子融合/顶伴随产生率比至少是标准值的 2.91467 倍
                    |       四次有理 Newton 更新可在奇异值至多 4/5 时严格酉，质量误差至多 4^-16，
                    |       导数误差小于 2.03 x 10^-8；两枚实零点的夸克混合均保留
                    `-- [4] 引力、暗能量     四层物质一圈项接近目标；全真空及牛顿归一化待导出

[4] 电弱破缺后的真空配平 -> 增加标量伙伴 -> 色荷改变 [1] 的强耦合跑动
    |
    +-- 在五个轻夸克层分配色荷 -> 3125 种中 20 种恢复目标一圈交点
    |                            -> 全部增加直接 Z 宽度 17.59 至 17.75 MeV
    `-- 五个轻层改用电中性的实色伴随，超荷移到 W 质量层
                                 -> 保留一圈交点，关闭该直接 Z 通道
                                 -> 两方案在相同 Z 点边界下均给 alpha_s(10 GeV) 一圈约 0.152
    两方案的纯色两圈跑动也相同，在 10 GeV 均约 0.146
    CLEO 七个连续截面点，相同接收效率下的 chi²：电中性约 6.05；二十种带电分配最低约 13.54
    允许四层真空谱也带色，零新增树级 Z 分宽的分配恰有六种，CLEO 能区的纯色跑动相同
    移动超荷对高能两圈插入的相对贡献，两枚零点均让反推的 alpha_s(M_Z) 上移约 0.00157
    六种都需 80.38 GeV 带电单态；仅规范产生且寿命超过 1 微秒的分支被 OPAL 排除
    以中微子质量矩阵和同一重壳质量构造衰变顶角：正常排序、首枚无质量时
    -> 电子与 μ 子合占 50% 至 50.025%，寿命小于 4.21 x 10^-19 秒
    -> 按两枚有质量 Majorana 中微子重新配平，需 1006 个实标量、174 个 Dirac
    共同顶层 -> 热迹的一阶、二阶条件固定色六维的 Higgs 顶角
             -> 26 种分配的最低阶胶子融合率为标准值的 5.60 至 5.68 倍
             -> 只调轻门户把胶子振幅压到标准值的 1.10 倍内，新增 Higgs 分宽必超 38.25 MeV
             -> 若轻层新增分宽限为 4.1 MeV，原重壳需至少一个质量对 Higgs 的斜率超过 1.07 x 10^10
             -> 把顶色六维质量固定，另加 12 个中性实标量和 3 个 Dirac 可在整个背景邻域配平顶层
             -> 若同时要求精确抵消 Higgs 四次跑动的费米子项，复制关系的对数斜率仍大于 0.23619
```

两分支都需要用低能强相互作用观测量重新提取耦合。书库与 trureturing 最新合入的短窗计数定理给出了足够高、足够宽的高度区间内实际零点数的下界。从零点个数到指定的双钟相位仍需控制相位分布，从相位到物理场内容仍需选择作用律。[低能检验与近似范围](replay/Ω复算说明.md#轻色标量的-z-宽度与低能强耦合) · [书库 #1340](https://github.com/the-omega-institute/trureturing-books/pull/1340) · [Lean 声明与假设](https://github.com/the-omega-institute/trureturing/pull/34310)

trureturing 随后将短窗计数用于两个相反相位弧，给充分大 T、16π/T≤|t|≤b/log T 的实际零点调和加权相位和以定量抵消界。它约束整个截止谱的平均量。要用在十九点壳上，还需连接这项平均量与单枚零点的两只钟。OmegaMath 的构造性 Init 移植则提供了自然数除法、余数和 gcd 等可复用基础，有限有理证书向内核移植时可直接调用。本研究两项新证书目前由 Arb 区间算术重放。[相位和定理](https://github.com/the-omega-institute/trureturing/pull/34340) · [OmegaMath 基础移植](https://github.com/the-omega-institute/trureturing/pull/34264)

书库 #1343 与形式化库 #34357 将调和加权零点谱的相位抵消推进到相邻时间区间。后者的声明接收 RH 和显式一致 Landau 型估计，覆盖从 b/log T 到 log T 的绝对时间。应用时可直接提供已证的经典 RH，显式一致估计仍是独立条件。该定理控制整段谱的加权和。本图中的离散选路还须决定哪几枚零点组成三角，以及如何设置实味旋转。[书库 #1343](https://github.com/the-omega-institute/trureturing-books/pull/1343) · [trureturing #34357](https://github.com/the-omega-institute/trureturing/pull/34357)

对七点截面采用含质量的一阶末态 QCD 修正并计入共同系统误差。基准尺度下，只要新带电事件的共同相对效率至少为 0.34，两枚零点的二十种带电分配均比电中性方案偏离数据更多。各分配的真实探测效率与强子化仍待确定。[CLEO 比较与适用条件](replay/Ω复算说明.md#cleo-七点连续强子截面对两种轻色谱的检验)

六种分类固定逐质量最少补场数与弱单态等假设。两圈插入比较固定两方案共同重阈值，给出一圈交点的相对导数。高能绝对两圈交点仍依赖重矢量动力学。[分类假设、两圈矩阵差与积分](replay/Ω复算说明.md#不产生直接-z-分宽的补场分类与高能交点位移)

在 LEP2 的 206.6 GeV，六种分配共用的带电单态给规范产生 Born 截面 0.15946 pb。OPAL 对相同量子数的长寿命标量给 98.0 GeV 质量下限。若通过反对称双轻子顶角缩短寿命，纯轻子衰变给 B_e+B_μ≥1/2。[寿命条件与短寿命信号](replay/Ω复算说明.md#六种电中性轻色方案共用的-lep2-带电粒子检验)

候选反对称顶角将味问题与四层真空在同一个重质量上关联。中微子矩阵及该顶角的构造是新增输入，完整的短寿命数据检验仍开放。[中微子、带电标量和真空重算](replay/Ω复算说明.md#用中微子质量关联带电标量衰变与四层真空)

共同顶层的胶子检验假定其他重壳质量在 Higgs 方向固定、没有额外局域 hGG 项。分宽界覆盖任意轻标量顶角，使用的是在壳一圈胶子振幅和树级成对产生宽度。[胶子振幅、分宽下界与 ATLAS](replay/Ω复算说明.md#顶层热迹配平与希格斯胶子振幅)

### 各分支的推导与缺口

按同站点、同强度的局域汤川耦合，任意三个站点都无法给出上下型质量乘积比。加入第四个站点可拟合乘积，但在完整十九站点空间中，命中整体范数比也要求真空几乎全在重模上。[任意支持、轻模质量比与重模所需份额](replay/Ω复算说明.md#用局域单-higgs-桥直接检验三代质量层级)

对三代空间中的严格酉折叠，D 次有理式在 2D+1 个有理背景同时保持酉并给出同一非零线性汤川块会导致多项式次数矛盾。一个矩形 Cayley 构造给出可复算的非线性质量与 Higgs 顶角关系。[折叠维数、有限点障碍及构造](replay/Ω复算说明.md#跨-higgs-背景的严格折叠与有限有理检验)

```text
共同目标  从同一极小圆弧主联络，无事后拟合地推出四组物理量
|
+-- 算术与几何输入  已证的经典 RH 给出临界线，计算取实际正零点的高度
|   +-- 一枚零点的高度乘上十九点贝伦德球壳的两组弧角差，给出两道钟相位
|   |   两步质量算子的带荷谱供下面的三代、规范、味与引力计算共用
|   `-- 多枚零点的调和加权相位和另有 Lean 冻结界
|       从这种平均量推出单个球壳的质量或耦合，仍缺比较定理
|
+-- 1  三力交汇、希格斯质量和电弱尺度
|   +-- 在给定重场、二进质量单位和尖阈值后，11431 给出两圈交点
|   `-- 待解  从原配分函数定阈值，并同时算出希格斯质量和电弱尺度
|
+-- 2  恰好三代、正确手征
|   +-- 用两步质量算子检查 1238 枚零点，11 枚各自存在一个分界，能让五种荷各留下三个低模
|   |   将分界统一固定为 9 后还剩 10 枚。选定单侧伴侣边界可得到手征零模
|   `-- 待解  由主联络选出该边界，并完成相互作用的四维格点构造
|
+-- 1 + 2  同一算子能同时给出三代和交点吗？
|   +-- 任意双钟相位、各荷十六对重费米子，共用任意单调质量函数都无法一圈交汇
|   |   尖阈值与有限动量减法均成立，含十九或十六重 Higgs 两种计数
|   +-- 11661 保留三个手征零模，中心偶重场质量乘 8 后两种处方各有交点；
|       十九重 Higgs 的交点约为 5.75 和 5.52 x 10^13 GeV，质量单位分别拟合
|       偶重场即使各自任意加重，能交汇仍要求共同单位低于 2 x 10^13 GeV
|       至少一项偶重质量要提高超过 sqrt(8) 倍，单次极点菱形的长度比不足
|   +-- 两圈  11661 在偶模倍率 23 时，两种重标量计数各有尖阈值交点
|   |         十九重标量给约 2.86 x 10^14 GeV，十六重标量给约 3.66 x 10^14 GeV
|   `-- 固定质量单位 M̄_P/d²，分别试两种钟弦平方长 d 与两种标量计数
|             d=724、十六重标量的两圈分支在十枚中命中 11661、11934
|             11661 给 0.11838；双钟等分布保证有正下密度的更高零点也能命中
|             两个交点的十四个重双重态由规范场再生 Higgs 门户，单独双对数项
|             对轻 Higgs 二次系数的贡献约 +3.63 x 10^24 GeV²；交点以下已开启
|             物质的纯电弱规范两圈有限项合计约 +1.05 x 10^26 GeV²
|             同尺度同常数门户不能兼顾两枚；用质量平方多项式作门户，非负系数
|             的最低次数为四，可拟合两枚的有限质量阈值。窗外首枚 12207 仍给
|             强耦合 0.11837；与 11661 同时抵消时，任意次数的非负系数都被排除
|             允许负的一次系数则有处处为正的二次门户，恰能拟合三枚
|
+-- 3  粒子质量、代际混合和质子选择定则
|   +-- 十一枚候选的五种荷各有三个不同轮换特征标；仅一个特征标的 Higgs 取真空值时，
|   |   保持该对称的有效作用只能给置换型夸克混合。两个特征标已有 CP 破坏例子
|   +-- 新增一个 125.25 GeV 弱双重态、只计其规范耦合后，三枚候选两圈强耦合均超过 0.1251
|   +-- 选电弱单态携带轮换荷，用同时含两只钟的六个短三角形定其相位；
|   |   在 11661 标定的实味系数用于 11934、12207，给出的 |Vub| 分别为 0.00194、0.00401
|   +-- 指定的局部味模型有可检验的质量比上界，紫外保留重子数模三可禁 QQQL
|   `-- 待解  同一折叠算子推出质量、混合和紫外选择定则
|
`-- 4  引力与暗能量
    +-- 给定 Regge 作用后，长波二次理论给出两种自旋 2 螺旋度
    +-- 用三代规范交点的完整重谱作最小一圈诱导引力，十六重标量、中心偶倍率 32 时，
    |   任意双钟相位与固有时截止都有 ΛG > 0.0118（G>0），正牛顿倒数不足观测的 6.69 ppm
    +-- 三枚候选仅增添最小耦合实单态并标定牛顿常数，得到 10^-122 所需最少 311 份；
    |   等质量可拟合，平方质量与截止平方的比从零曲率到目标须移动约 1.20 x 10^-122
    +-- 截止固定在普朗克或约化普朗克质量时，任意个最小耦合实单态都无法兼顾两项；
    |   截止取 M_P/2 或 M_P/sqrt(2) 时，最少数分别是 436、77666
    +-- 三枚共用截止时，至少两个隐单态须沿相反方向改变质量。取 Q=3M_P/7，
    |   311 个中有 309 个可以共用质量 Q/32，余下两个逐枚匹配即足够
    |   匹配后固定各质量再改变截止，牛顿与曲率两个无量纲读数无法同时驻定
    |   对任意这样匹配的隐谱，截止相对上调 7.2 x 10^-117 以前曲率已转负；
    |   上述 311 单态实例首次过零只需相对上调约 4.22 x 10^-120
    +-- 不加隐场，把单截止换成形状固定、标度可调的归一有符号截止测度：两点匹配牛顿项时不能驻定真空项，
    |   四点可对共同标度一阶驻定，共同标度翻号推迟到约 10^-58；单独移动最敏感的一个截止仍在约 10^-120 内翻负
    +-- 另允许规范单态 Dirac 场，逐质量配平使各截止的真空项都为零，牛顿项仍可标定
    |   四层差分给正真空能。在三个规范候选的重谱中取轻质量 v²/M，四偏振时
    |   最接近 10^-122 的结果来自 11934，约为目标的 0.991359 倍
    +-- 固定四偏振与荷二第十六个质量后，极限双钟相位段跨过曲率目标；
    |   每个正容差均有正下密度的实际零点同时保留三代、两圈强耦合窗口与所需曲率
    +-- 固定两钟的比值，六个三角形保持在 11661 标定的味矩阵，沿同转方向曲率跨过目标
    |   实际第 28325 枚同时给 α_s 约 0.11838、曲率目标的 0.99941058 倍、|Vub| 约 0.0036693
    +-- 上述曲率只计四层一圈项。电弱破缺后逐层重配需 1002 个实标量和 173 个 Dirac；
    |   若对称点势能取零，Higgs 树势再给 −1.345 x 10^-67，仅复制四层作补偿要求引力截止低于 4.18 eV
    +-- 令两个树级真空等深，最小的纯双重态势预言 Higgs 三次接触耦合为标准值的三倍；
    |   一个实单态的可重整化势也可实现等深，在给定微扰范围内额外标量不超过 8.602 TeV
    +-- 若各截止的势值、Higgs 斜率与曲率均抵消，轻费米子层的标量伙伴产生宽度有下界；
    |   按两组底质量输入，纯双重态算例分别给至少 19.53 和 3.71 keV
    +-- 用可重整化中性门户复制带电费米子的质量时，在 1 TeV 匹配点，门户平方迹相对费米子
    |   四次矩的对数斜率大于 0.236，任何有界的纯隐四次势都不能保持这条一圈匹配关系
    +-- 限弱单态、最小绝对超荷与最少分量时，顶层须用复六维色表示才可能消去局部跑动失配；
    |   一组正四次势能做到一点相切，单独加入该色六维后两枚的两圈交点反推 α_s 约 0.0819
    +-- 枚举其余五个夸克层的 3125 种色分配，仅一种组成、二十种带标签分配在
    |   10^13 至 10^17 GeV 内恢复一圈目标；两枚都在约 8.02 x 10^15 GeV 交汇，以下已有十二个中性重层
    `-- 待解  从主联络推出引力作用、牛顿常数和宇宙学常数
```

本轮交叉检验使用正零点 10855 至 12092，强耦合区间 [0.117,0.119]，能窗为 10¹³ 至 10¹⁷ GeV，要求所有新质量高于 Z 玻色子质量。最宽分界来自 11661，约为 (7.495715,10.599350)。[区间证书与轻重场计数](replay/Ω复算说明.md#同一两步质量谱的三代分界与规范交点)

允许任意共同单调重质量后，全相位的三支逆耦合极差在十九重 Higgs 下仍大于 0.7048（尖阈值）和 0.2426（有限减法）。11661 的中心奇偶分档给出一个兼容实例。两种处方所需质量单位相差超过一倍，分档倍率与手征边界仍为额外选择。[全相位排除与中心分档实例](replay/Ω复算说明.md#全相位下的共同单调质量障碍与弱中心分档)

上游的两项进展给算术侧增加了约束。真实零点的调和权重配对矩满足最终界 P₄/P₂² ≤ 4096 log T；在指定倒高度环带，归一相位和的模有显式偏离 1 的下界。两者沿用上游局部 RH 接口，经典 RH 的冻结定理可提供相应输入。应用到球壳还需证明该加权相位和控制具体的质量或耦合可观测量。[书库 #1338](https://github.com/the-omega-institute/trureturing-books/pull/1338) · [trureturing #34283](https://github.com/the-omega-institute/trureturing/pull/34283)

**原书列出四项开放问题。四项都有可定位的子结果，按原书要求从同一主联络、无事后拟合地完整推出的有 0 项。** 当前算得最深入的是第一项中的三支规范耦合阈值。图中“已算”指能在所列假设下重算的结论，“待解”指该结论与原题之间的缺口。[原书四问及其前提](https://github.com/the-omega-institute/trureturing-books/blob/e33dd73f5629185880dcaddedbee0b9573fafc5f/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)

```text
第 39 章  同一个极小圆弧主联络能推出哪些可测量的量？
|
+-- 1. 三种规范力在哪里交汇？希格斯质量和电弱尺度是多少？
|   +-- 已算  零点高度 + 十九点贝伦德壳 -> 质量谱 -> 阈值 -> 条件交点
|   |         校准一个公共刚度，一圈交点约为 6.36 x 10^15 GeV
|   +-- 已算  部分两圈交点；带荷矢量对加重超荷矢量有 60 种非零通道/复根
|   +-- 障碍  发射重弱或重色矢量时有 8 条在壳级联，零宽度积分发散
|   +-- 排除  原生十二生成元配共用的十九点高模阈值，三支一圈极差 > 2.936
|   +-- 反例  原生群的正面权可匹配任意预定有限阶的微小圆弧展开，两面合并后刚度比仍有分歧
|   |         四维格上三十三阶相同的三个例子，荷六 Wilson 矩形期望落在不相交区间
|   |         在该十八频族中，固定局部展开后，一个非盲零点相位上的独立面权值即可反解
|   +-- 排除  用十九点壳的一代有限行列式生成面权时，11431 的弱刚度低于色刚度，
|   |         超荷刚度高于弱刚度的六十倍。任意共同正谱移都保留这两个严格方向
|   +-- 已算  十九模共用正步数混合面权时，11431 精确满足两条裸迹比当且仅当步数至多二
|   +-- 已算  三模秩面权在四维格上积分一条共享边，单位强度时超荷/弱约 60.3223，
|   |         色/弱约 0.993112；按此边界配最小一圈跑动，强耦合落在 (0.07194, 0.07195)
|   +-- 已算  完整十九模两步输运的同一共享边积分，11431 给强耦合约 0.0707895；
|   |         相位全平坦给 0.0708250，差值已超出积分误差
|   +-- 排除  完整壳的纯一步和纯两步面权在任意物质边相位下，单边匹配的一圈强耦合
|   |         分别低于 0.07105 和 0.07464，适用于当前时钟处方的全部正零点
|   +-- 排除  零、一、两步的所有非负混合也有 α_s(M_Z)<0.076；同时覆盖任意内部
|   |         边相位和一组电弱输入区间。达到 0.1180 尚差超过 4.6833 个强逆耦合单位
|   +-- 排除  配回十六层同标尺重 Dirac 对后，11431 的尖阈值一圈强耦合 <0.07627；
|   |         任意物质边相位及规定的共同平滑暴露下也有 <0.09284
|   +-- 已算  11431 的两步面权允许任意正重层提升时，首次三支交汇需 μ/M_*≈9.660，
|   |         原角弦比约 8.535；选 μ/M_*=10，拟合共同弱单态提升后可在约 5.98 x 10^14 GeV 交汇
|   |         临界提升可由相连四站点正项实现；其精确保留三低模的系数需要外部输运信息
|   |         11431 和 11435 在 925 组四点上内部输运相同而轻态方向不同；
|   |         储存两份低模系数后，另十六组的三角和乐足以切换到相应的重层提升
|   +-- 已算  高模按弱中心奇偶取两种互逆刚度，固定任意物质边相位后可拟合唯一交点
|   |         第 11431 枚给 5.991 x 10^13 GeV；平坦连接重拟合给 6.049 x 10^13 GeV
|   +-- 已算  本原极点的最小分母正方向给刚度比 8；外给轻层时强耦合读数为 0.117935
|   +-- 排除  同图三射线手征边界配单位一阶质量块，任意物质相位均要求强耦合 < 0.08201
|   +-- 比较  加入重子数模三的反常抵消场和两个等质量弱三重态，一圈交点为 1.237 x 10^13 GeV
|   +-- 已算  十九点单位壳的 171 对端口分成 15 种热矩；加倍一条内部边可使前八阶读数相同，
|   |         直流电阻却已改变，第九阶才区分
|   +-- 已算  十九点磁壳的一步边强度与两个端口的两步干涉，可恢复全部正边权与两只零点钟
|   +-- 已算  11431 上，所有物种共用两档质量可在 6.14424 x 10^14 GeV 交汇；
|   |         取 7.70 硬分界，1238 枚中恰有 17 枚给出同一组重层和同一交点
|   +-- 可区分  荷二、荷一十八层平方质量和比在两档交点约 1.125，在奇偶刚度交点约 8.058；
|   |           原生壳任意共用非负非减质量函数都给比值至多 3，且能达到
|   +-- 已算  给重费米子配共轭场后逐档抵消反常；相同尖阈值下，一圈交点为 2.4085 x 10^15 GeV，
|   |         两圈规范与一圈第三代 Yukawa 交点在 (1.38,1.54) x 10^15 GeV
|   +-- 已算  在同一矢量状交点轨迹上，取给定低能 Higgs 与 Yukawa 的最小匹配，
|   |         λ(μ) 落在 (−0.061,−0.056)，二次质量参数与匹配尺度平方之比约 4 x 10^-27
|   +-- 已证  11431 的十八重层若共用单调质量，尖阈值交汇最小对数斜率为 106.75467
|   +-- 已算  用中性高模均值定心的两步输运产生完整带荷重塔，六个阈值下逐段两圈交点
|   |         为 (7.64,7.71) x 10^14 GeV；绝对质量单位仍取自匹配
|   +-- 排除  两步质量的单位或最重粒子固定在约化普朗克质量，任意两钟相位下一圈都不能交汇；
|   |         最重粒子标定时，尖阈值与有限动量减法的三线极差分别大于 2.037 与 3.334
|   +-- 已算  要求单步传递为正收缩，任意相位的最小整数分母为 31，原生双钟族为 23；
|   |         两种范围最小二进分母均为 32。每步除以 32 后取普朗克单位，11431 的尖阈值两圈
|   |         强耦合为 (0.1188844,0.1189006)，直接按有限动量一圈定义匹配给 0.1532183
|   `-- 待解  由原配分函数定刚度与阈值，并同时推出希格斯自耦合和 v/M_P
|
+-- 2. 为什么轻费米子恰有三代，而且只保留所需的手征？
|   +-- 已算  五步格点算子的自由轻锥与谱隙；调节器质量可以改变锥数
|   +-- 限制  正权磁拉普拉斯若提供荷一零模，所有整数荷的平行输运均可化为平坦
|   +-- 已算  每类表示在三条最小分母射线的首站缺一侧伴侣，精确留下三个同手征内部零模
|   +-- 已算  五种荷在共同截断 9 下各有三个正低模，循环特征标各一份；
|   |         截断后只按秩给出普适迹比，加入任何正步数的非零权重都会偏离
|   +-- 已算  整张双钟环面（含全部正零点）上第三值 <8.685、第四值 >9.6，
|   |         三个循环特征标各占一模。六次固定有理复合可将两带平方质量提升误差压至 1.26 x 10^-47
|   +-- 已算  唯一三站点覆盖相位边；双钟低模三条线的第一陈数分别为零
|   +-- 已算  另取壳矩阵作四维 Wilson 质量、外部规范输运共用时，小曲率下
|   |         十九点壳的重叠指数恰为单份指数的三倍，重层指数均为零
|   +-- 已构造  零超荷磁通的小曲率电弱背景有三代 Weyl 测度，纯超荷可含非零磁通；
|   |           四维各格独立选择 11431 或 133931 也保有测度与三倍指数
|   +-- 已算  空间两钟可沿不同空间轴各绕一周；限制相邻变化后，四维核全程隙 >0.008
|   +-- 已分类  五荷与全部零点共用一个截断，非平凡模数恰为 1、3、7、15；
|   |           最宽隙给 1，要求三个轮换字符等重仍可给 3 或 15
|   +-- 已算  每组三个时钟边外端可独立读出三轻态，逆放大 <4；三射线内站会漏态
|   `-- 待解  由圆弧几何唯一选出三代，并完成相互作用四维格点上的构造
|
+-- 3. 各代粒子的质量与混合从何而来？质子会不会衰变？
|   +-- 已算  指定壳端口和味参数可重现一组夸克读数
|   +-- 已算  壳的三重轮换能使指定电流的树级交换为零
|   +-- 限制  三射线边界与保持三重轮换的 Yukawa 相互作用只给置换型夸克混合
|   +-- 已算  三低模夸克共用局部 Higgs 时，前九个 Higgs 模式给顶底比 <4.104，
|   |         第十个起可消去下型；完整十九模匹配绝对顶底值仍须共同局部系数 >26.869
|   |         站点共用凸密度势时，完整十九模的真空顶底比也小于 1.796
|   +-- 排除  只在一个时钟边外端轨道放共同模长的汤川项，所有零点的顶底比 <4
|   +-- 已分类  11431 上共同 Higgs 剖面要达到 1 TeV 顶底比至少用八站，恰有六组；
|   |           六组都强制粲顶比 >0.559；九站仍有 >0.208，十站仍有 >0.01，另有十二站精确匹配顶、底、粲三项，最小支撑为十一或十二
|   +-- 已构造  11431 任取十四站可拟定顶、底质量与粲顶、奇底比；任取十八站可拟定两张完整矩阵
|   +-- 排除  11431 上任意只依赖各站密度的势，其任一局部真空均有顶底比 <2.690；
|   |         达到实测层级的剖面均有负曲率相位方向；动能改为正扩散步数混合仍有顶底比 <3.923
|   +-- 排除  10855 至 12092 的全部 1238 枚零点，荷三动能加任意密度势的非零局部真空均有顶底比 <30
|   |         1231 枚各用一份局部证书，另外七枚覆盖了剖面两个复读数的全部相对振幅和相位
|   +-- 对照  11431 的十八条树边保留原强度，其余 117 条乘千分之一；只改 Higgs 可调到顶底比 60.80
|   |         各荷共用此边权并以 1/5 截断时仍有三个轻模，任意密度势的非零局部真空顶底比 <3
|   +-- 已算  两档共同边权在全部正零点仍有三低模；若所有回路的相位都为 ±1，上下型质量逐项相等
|   |         11431 两档边权下任意剖面拟合绝对顶、底值，都需裸耦合乘最大站点振幅 >209.92
|   +-- 排除  同一质量层级要满足可微密度势的驻态方程，至少十六站非零，否则空站有严格残差
|   +-- 已算  任意复站点系数可生成两张夸克矩阵；共用系数拟合 1 TeV 顶底层级须跨 172.61 度
|   +-- 已算  九十度酉折叠压缩出三代带电质量时，两侧各至少 42 维；配齐左弱双重态为 48 维
|   +-- 已算  三边界的 QQQL 接触项若对全部轻子消失，两种夸克态重叠至多 0.706762
|   +-- 已算  同一矢量状两档谱的重整化作用保留重子数模三，三轻家族和各重 Dirac 对通过
|   |         指标检验；普朗克尺度 QQQL 的禁戒仍取决于紫外是否保留该对称
|   `-- 待解  同一折叠算子推出夸克和轻子谱、混合及中微子质量，
|             并判定普朗克尺度的重子数破坏系数 c6 是否全阶为零
|
`-- 4. 离散圆弧怎样产生引力？暗能量为何这么小？
    +-- 已算  指定欧氏 Regge 作用后，算出平直胞上的长波二次型与规范零方向
    +-- 已算  一个横向交叉偏振的双步时间传递为正，长波有正留数无质量极点；
    |         在指定时间动量切片，八片周期格的单步半片反射二次型可为 −5/3
    |         该负号是 (−1)^n 规范的产物，所用固定 m 反射不是格点映射；站点型反射下该扇区反射正
    |         有隙第二支可被合法局域的扇区二次型修正消去；全理论的反射正性仍开放
    +-- 已算  指定 Regge 作用的全方向长波守恒源核；洛伦兹连续主项有两个正留数螺旋度 ±2
    |         在给定作用与单位源归一下，静态核为 10/|p|²
    +-- 排除  将原式延至四维三角铰链，非零非负有理负载无法使当前平直胞成为驻点；
    |         负载在平直处按面积响应的 r 倍变化时，二次引力系数乘 2r−1
    +-- 已构造  四次实代数振幅的二值铰链能精确达到平直驻点，全实数域的有限 Born 振幅无法达到；
    |           令占据概率随面积变化，独立负载涨落在度量块从四阶起出现
    +-- 已算  四份相同二态的有理投影可精确选出上述占据概率，三份以下无法做到；
    |         在连通面图上用面积平方作有理比较，可逐面选出随几何变化的面积权
    +-- 已算  有限全实振幅电路接入零点双钟，精确平衡该形状力的编号密度为零；
    |         724 钟的一次干涉读数在 1238 枚中最接近平衡的是 11366
    +-- 限制  面积概率配固定标记数时，二次传播子匹配，但带整体放缩腿的三阶顶点差一倍；
    |         匹配该顶点要求平均标记数随面积增长，归一角亏和在平直体积变化上恒为一
    +-- 已构造  有限随机标记可匹配任意指定数量的整体膨胀腿；每胞 2、4、6 名候选
    |           分别匹配 1、3、5 个软腿，下一阶的尺度导数仍可区分
    +-- 已构造  指定面积单位后，三份相同输入的计数变分在整个有限面积窗精确给出面积占据；
    |           要求最低代价与几何无关时，四份足够且最少，裸牛顿系数由该面积单位决定
    +-- 对照  三体计数哈密顿量在有限槽位的基态占据呈台阶，先取几何导数则二阶项趋于 −R″；
    |         相邻整数档的有理混合在千槽位给出同一形变的 0.99920 倍 Regge 响应
    +-- 已构造  整面计入整数负载时，略调两类边长可得对每条边都驻定的弯曲胞；
    |           在这族形状上，平均标量曲率严格为负，最接近平直的一支按 125/N⁴ 衰减
    +-- 排除  若同时计入三体制备能量，存在保体积的形变使这些近平直驻点失效；
    |         任意只依赖四体积的作用在这条形变上均无法抵消制备力
    +-- 已证  三体制备配线性体积项，两个正整数面负载的任一开台阶驻点都是鞍点
    +-- 已算  724 弦钟配四读计数与单位强度，1238 枚零点中可同时满足整数基态和几何驻点的最大
    |         槽位数恰为 5432，由 11366 实现；11431 在所有槽位数均无法按此配比产生非退化几何
    +-- 已算  11366 的 5432 槽驻点在单位强度有严格几何下降方向；强度 927 稳定全部边长，
    |         任何严格选出这两个整数的四读强度都使长波边长响应有界
    +-- 已算  沿零点可实现的 Pell 支，固定占据的交叉偏振在 N|动量|² 远大于一时恢复长波响应
    +-- 已构造  逐面增减一个整数的有限概率链给出完整角亏相位和；极限实作用首项为 Regge，
    |           度量虚部修正从四阶动量起出现，5432 槽的一项实几何 Hessian 为 Regge 的 1.00013 倍
    +-- 已构造  下降时要求两个子槽标签不同，5432 槽有惟一正尺度使平直几何精确驻定；
    |           一个交叉偏振在有限槽位已经无质量，实部形状与尺度仍有一个下降方向
    +-- 排除  上一单面偶数计数在极长波的第二种偏振没有同一零锥
    +-- 已构造  两相邻面的有理标记概率在互补平直尺度精确恢复 Regge 实 Hessian 与两种长波螺旋度；
    |           由 724 弦钟选择伙伴，11366 与 11431 的一项三阶边长响应相差 −0.00550955
    +-- 排除  一次面积更新的两个三阶规范检验分别要求伙伴概率 0.44029、0.76234，互不相容
    +-- 已构造  两次面积更新使三阶二导数顶点回到 Regge；三标记可将实际零点差放入角亏三次项，
    |           任一纯规范腿使该差为零，11366 与 11431 在同一形状变分上仍差 +0.00490155
    +-- 已算  25 个局部角亏可同时恢复 20 个曲率与 5 个非度量分量；两个共线引力波检验排除
    |         非零的逐面角亏立方系数。跨面三标记能实现曲率算子立方迹的洛伦兹标量主项
    +-- 已构造  任意两个完整胞的概率相同时，三胞标记仍可改变曲率立方耦合；
    |           三位全一概率在 1238 枚零点中全部可区分，最小间隔约 4.48 x 10^-13
    +-- 排除  用三代规范交汇谱作最小一圈诱导引力，任意截止的正牛顿倒数不足观测的 1.591 x 10^-11
    +-- 比较  添加中性谱并校准牛顿常数后，从零曲率调到 10^-122 须把平方质量比移动约 1.5 x 10^-99
    `-- 待解  由原配分函数推出该引力作用与源归一，建立相互作用洛伦兹理论并算出牛顿常数，
              并独立给出宇宙学常数的符号和 10^-122 量级
```

在指定的四读计数作用下，第 11366 枚零点给出 2911 与 2521 两个整数基态，对应每条边都驻定的几何。窗口内单位强度最多容许 5432 个槽位。允许在全谱另选编号时，四读在任意大的某些槽位数仍可实现，八读所需的强度至少按槽位数的平方增长。[实零点、最大槽位数与全谱锐界](replay/Ω复算说明.md#从零点弦钟到有限整数面积与占据基态) · [三体作用的鞍点定理](replay/Ω复算说明.md#三体制备与线性体积项的整数驻点均为鞍点)

**零点与算术枢轴在图中的位置。** 实际的黎曼零点高度提供算术数据。一路从这些高度和有限壳产生边相位与模式，进入第 1、2、3 支的模型计算；在指定味作用与反馈归一化下可以选出第 11431 枚。另一路从多个零点的正权读数得到相关矩阵，经舒尔消元产生可复算的数。对后一路已有单独留出的读数检验。还须说明同一条物理作用如何选定权重、刚度和质量单位，才能从算术预测实验量。[选点与全壳真空](replay/ch39-ten-common-triangle-vacuum.py) · [算术枢轴及留出检验](replay/Ω复算说明.md#由同一组正权得到的算术枢轴及留出检验)

把 11431 的两个质量因子各按正单步传递的最小二进分母 32 归一，再取约化普朗克单位，可用电弱输入反算强耦合。尖阈值两圈规范解给 (0.1188844,0.1189006)，两种匹配定义的有限边界转换仍影响解释。[正性界、整数对照与阈值敏感性](replay/Ω复算说明.md#正的单步传递与五位二进分母给出的强耦合读数)

固定约化普朗克质量后，局部两步质量的两种标定都在完整钟相位环面上留下正的一圈逆耦合极差。若直接以它作质量单位，尖阈值电弱交点给强耦合 0.07106579731。[全相位谱带、两种标定与真实零点窗口](replay/Ω复算说明.md#用普朗克尺度独立标定两步质量后的全相位检验)

给重粒子采用两步质量算子 κL(L−cI)，其中 c 取中性正谱的平均值。11431 上有六个重模低于交点，逐档两圈计算给 (7.64,7.71)×10¹⁴ GeV。在此前的十八层模型里，单调质量若还具有对数凸性，则一圈有限减法交汇要求总对数质量跨度超过 82.58。[两步局部质量及交点](replay/Ω复算说明.md#中性谱均值定心的两步质量算子) · [斜率锐界](replay/Ω复算说明.md#共同单调重质量达到交点所需的最小对数斜率)

在同一矢量状规范交点上，若另要求 λ(μ)=0，给定 Yukawa 时所需的低能树级 Higgs 质量在 141.44 至 143.58 GeV。用 125.25 GeV 起跑时，交点 λ 小于 −0.056。[四次边界、电弱尺度与输入约定](replay/Ω复算说明.md#在同一两圈交点轨迹上检验-higgs-四次边界与电弱尺度)

两档阈值若只计单手征重场，低档色三次反常为 9。补齐共轭场后各档可取规范不变的 Dirac 质量，并在尖阈值的两圈规范跑动中得到交点。该最小场谱还给出重子数模三的剩余对称。[反常、两圈区间与单质子选择定则](replay/Ω复算说明.md#两档重费米谱的反常两圈交点与重子数选择定则)

在同一组实测输入和第 11431 枚零点下，按弱中心奇偶分配刚度与所有物种共用两档质量都能产生三线交点。它们要求的两塔平方质量和比分别约为 **8.058** 和 **1.125**。在指定原生壳上，任何共同非减谱读数的这个比值至多为 **3**。真实零点的双钟也可从两个外点的两步跃迁强度恢复。[质量比锐界](replay/Ω复算说明.md#两种重塔的质量和比与共同单调谱函数的锐界) · [两档交点与零点窗口](replay/Ω复算说明.md#同一条两档质量规则产生另一处三线交点) · [有限弦钟读数](replay/Ω复算说明.md#十九点磁壳的边权与双钟可由两步跃迁强度恢复)

书库已合入有限观察窗的相对误差界。把同一组十九枚零点换为局部调和权，有限四阶积分首次越过占据对角的整数半径为 **111532**。trureturing 的两热矩端口定理也已用于十九点单位壳。[上游进展、加权积分与电阻](replay/Ω复算说明.md#有限观察窗调和零点权与十九点壳的端口热矩) · [三胞耦合的可辨范围](replay/Ω复算说明.md#两个完整胞的概率不能确定曲率三次耦合)

用等权的第 11422 至 11440 枚零点，在分辨率 1/1000 下直接积分，整数观察半径首次让四阶矩超过整线占据对角的是 **111521**。带内唯一的额外配对涉及 11427、11431 与 11436。引力分支另得到一个有限整数占据、平均曲率为负的精确驻点族。[有限观察窗与上游冻结定理](replay/Ω复算说明.md#有限观察窗首次辨出第-11431-枚附近的额外配对) · [弯曲驻点、纯相位与面积单位](replay/Ω复算说明.md#整数铰链负载的弯曲驻点与平均曲率)

在这 1238 枚实际零点中，达到顶底比 30 的非零剖面，只改变各站相位就能检出一阶下降或负曲率。即使所选动能再加范数至多 2.5×10⁻¹⁰ 的任意厄米扰动，局部极小仍有顶底比小于 30。[相位下降方向与分区复算](replay/Ω复算说明.md#连续零点窗口全部局部真空的顶底比与下降方向)

trureturing 新冻结的 RH 有理倍频壳能量具有显式整数逆变换。其带核若按坐标从大到小消元，枢轴全为一。任意次序也有精确单坐标界，截止 12093 时最小为 1/25，在 8192 取得。[壳和、逆变换与锐界](replay/Ω复算说明.md#有理倍频壳能量的全部逆序枢轴与单坐标锐界)

书中从两个相邻三角矩恢复闭带计数的公式，在 11422 至 11440 的零点高度上给出 775 个有序四元组，两对高度之和相差至多 0.01。其中 72 个涉及不同无序数对。十九点壳的候选面权另有正谱移全范围排除证书。[闭带复算](replay/ch39-zero-window-closed-band.py) · [面权复算](replay/ch39-shell-induced-face.py)

第 11431 枚零点几乎在第 11427 与 11436 枚高度的中点。两侧各看九枚时，它在第 10000 至 12999 枚中按中点偏差唯一排第一，次小偏差是它的 35.60 倍左右。按绝对高度衡量，更高处有自然密度一的中心能取得更小偏差。十九枚零点在宽度 0.01 的四阶 Fejér 矩中，94.62% 来自同一对高度与自身配对。[区间证书与全谱限制](replay/Ω复算说明.md#第-11431-枚零点的中点偏差与占据对角)

在只容纳 11431 这组额外配对的分辨率下，任意调整十九个零点的非负权重，这组配对最多占整个四阶 Fejér 矩的 23.657017% 左右。闭带等权计数的相应最优占比约为 23.670068%。[取等权重与推导](replay/Ω复算说明.md#第-11431-枚零点在孤立碰撞带中的最大权重贡献)

将规范面权直接写为球壳一步或两步输运的有限行列式，可同时得到原书两条裸迹比和依赖内部相位的有限角读数。完整十九模和截断三模的步数条件均可复算。[步数、迹刚度与三模截断](replay/Ω复算说明.md#球壳走几步仍能精确保持普适迹刚度)

**怎样理解最近的六十个通道。** 它们位于第 1 支的一个比较模型中。原书第 39 章给出的规范代数为标准模型的十二个生成元，明确设定没有额外的轻子夸克规范玻色子。近期计算另外引入十九站点的 SU(5) 规范场、重矢量与物质输运，在这些假设下检验哪些阈值能使三线相交。要用这项计算回答原题，还需从书的自由度推出相应的有效阈值，或直接用书中允许的场得到它。早期希格斯门户计算和第 4 支的 Regge 计算也各有自己的作用量。[全通道积分](replay/ch39-shell-all-charged-cut-integral.py) · [八条共振](replay/ch39-shell-nonabelian-resonances.py) · [希格斯门户研究](https://github.com/the-omega-institute/trureturing-books/issues/922)

| 原书分支 | 可核查的代表推导 |
|---|---|
| 1. 规范与希格斯 | [部分两圈交点](replay/ch39-ten-two-loop-crossing.py) · [相同质量和一圈阈值的两种标量势](replay/ch39-shell-renormalizable-radial-pair.py) · [两枚谱在共同电弱输入上的间距](replay/ch39-gauge-common-spectrum.md) · [十四谱共同标定的重数上界](replay/ch39-gauge-spectrum-multiplicity.md) · [联合能标与强耦合的谱对辨识](replay/ch39-gauge-joint-readout.md) · [全部十四谱的同步差分证书](replay/ch39-gauge-difference-flow.md) · [能标独立时十四种强耦合的严格次序](replay/ch39-gauge-floating-scales.md) |
| 2. 手征三代 | [单锥五步核、三份账本和指数](replay/Ω复算说明.md#单锥五步核与三代重子轻子指数) |
| 3. 味谱与质子 | [三拍制备的夸克读数](replay/ch39-separated-three-tick-pulse.py) · [三代轮换与质子选择定则](replay/ch39-三代轮换与质子选择定则.md) |
| 4. 引力与宇宙学常数 | [欧氏长波动能与牛顿标定](replay/Ω复算说明.md#共同度量上的-regge-长波动能与牛顿标定) · [微观体积系数与视界曲率](replay/Ω复算说明.md#微观体积系数能否直接给出书中的视界曲率) |

## 研究资料

三点支撑按循环差分为五类。在四阶等差数组中，纯态给出均匀 Fourier 读数恰需两端等重。在三阶子群陪集中，初始两站等重时，第三站占总质量的九分之一便可达到均匀读数。[五类精确距离与不等权泄漏窗](replay/ch08-three-site-pure-radius.md)

循环 Fourier 双基在支撑内的非零有向差互异时，可以从两组概率计算纯度。给定第一组的概率，就可精确求出秩至多 $r$ 的第二组读数到均匀分布的最近距离。固定支撑内的总变差误差也有锐界。[推导与模 7、模 13 的见证](replay/ch08-fourier-rank-radius.md)

在一次构造中检验圆弧刚度、轻场手征与夸克混合。极点的最小分母正方向给出精确刚度比 8。把 Dirac 重伴侣与局部质量作用写入十九点图，产生三枚手征零模，也把相同刚度下的规范跑动推离观测区间。对保持三重轮换的局部 Yukawa 相互作用还能解析判定混合矩阵。[几何刚度与留出强耦合](replay/Ω复算说明.md#最小分母正方向与强耦合留出检验) · [手征、重谱与混合](replay/Ω复算说明.md#三射线手征边界的完整重层与夸克混合)

2026-11-26 上游核对与本次复算。书库的正 Fejér 核在第 11431 枚附近九个实际零点上给出可逐项核算的碰撞权重。trureturing 新迁移至严格 Ω 的整矩阵恒等式可检验候选传递矩阵。对原生规范代数，现可把拟合交点、平坦相位对照和独立圆弧读数放在同一组低能输入上比较。[上下游逐项记录](replay/Ω复算说明.md#书库的正核与严格-ω-整矩阵判别式) · [任意相位下的条件交点](replay/Ω复算说明.md#弱中心奇偶刚度与任意物质相位下的交点) · [平坦对照与整数圆弧](replay/Ω复算说明.md#平坦相位对照与整数圆弧的必要放大量)

- [第 39 章公开议题与研究成果](replay/ch39-公开议题与研究成果.md)
- [中文研究总记录](replay/Ω复算说明.md)
- [早期复算说明](replay/复算说明.md)
- [规范动能谱迹与阈值](replay/ch39-规范动能谱迹与阈值.md)
- [球壳三代轮换与质子选择定则](replay/ch39-三代轮换与质子选择定则.md)
- [当前提交的专题、脚本与输入数据](replay/)
- [复算包快照](ch39-omega-math-replay.zip)

仅用原书十二生成元、三代 Weyl 族和一个 Higgs 的群指数，在共用边强度、质量标尺及十八高模的一圈阈值处方中，任意物质边相位下三支逆耦合的极差仍大于 2.936。[中文推导](replay/Ω复算说明.md#原生十二生成元与十九点壳的阈值分裂上界)

用书库最新的有理 Gram 判据计算，十九点壳的整数单位边拉普拉斯秩为 18，实现全部内积所需的最小有理坐标数恰为 21。[中文推导](replay/Ω复算说明.md#上游有理-gram-判据在十九点壳上的应用)

在加入弱、色重矢量辐射后，匹配能量以下有八条非零在壳级联，最早在 0.77717182 倍匹配尺度开启。零宽度正切割积分在内区发散。[中文推导](replay/Ω复算说明.md#弱色重矢量辐射的群分解与八条在壳级联)

沿用等耦合站点规范作用，全部带荷对在匹配尺度以下的谱给出可控的欧氏自能。两次减法后，对十八个中性重模，相对范数在整个欧氏窗小于 0.190 倍对角耦合平方与相应群指数之积。[中文推导](replay/Ω复算说明.md#用实际带荷对谱控制中性矢量的欧氏自能)

若双基本边场的取向完全平坦，物理角向零模有 2931 个。可用针对目标壳选取的 216 项可重整路径约束提升全部带荷角向模，留下 18 个规范单态。[中文推导](replay/Ω复算说明.md#可重整边标量的平坦谱与短回路定向势)

等耦合站点模型中，每个复规范根在匹配尺度以下有 172 个运动学开放的带荷矢量对加重超荷矢量通道。三重轮换允许且实际非零的有 60 个。计入全部这些通道的实谱贡献后，$g_D^2\le2$ 时仍有部分两圈正交点。[全通道合计与适用范围](replay/Ω复算说明.md#全部带荷矢量对与重超荷模的通道和交汇容差)

两个可重整破缺势可以具有相同树级质量和一圈规范阈值，同时在同一带荷矢量对加标量通道上分别给出 0 和 12/5 的归一化偏振振幅。[破缺标量势的可辨性](replay/Ω复算说明.md#可重整破缺势中的相同一圈读数与不同两圈产生通道)

在等耦合站点模型中，最轻带荷矢量对与十八个超荷方向中性重模在匹配尺度以下的三粒子谱积分合计满足 $|d|\le0.00793\,g_D^2$，三支修正为 $d(5/2,3/2,1)$。对角规范耦合平方至多为一时，此项保留部分两圈的正交点。[有限能段积分](replay/Ω复算说明.md#最低带荷矢量对与十八个中性模的有限能段积分)

给十九个站点指定等耦合 Yang–Mills 动能后，算出一个中性重矢量向最低带荷矢量对的树级部分宽度。六条通道合计为对角规范耦合平方乘以母粒子质量的 0.00024563 倍。相应的两圈三粒子产生阈值为匹配尺度的 0.71406185 倍，超荷、弱、色三支谱重之比为 5∶3∶2。[站点规范顶点与带荷三粒子阈值](replay/Ω复算说明.md#等耦合站点规范作用中的带荷重矢量产生阈值)

在允许破缺后规范群不变的有效相互作用时，十九点壳相同的树级矢量谱和一圈三支阈值可以对应不同的两圈超荷极化。三个轮换不变的中性重矢量在 $1.26253556\,\mu$ 处有一条可区分这些作用量的三粒子产生阈值。原部分两圈交汇可容许绝对值至多 0.0628 的连续纯超荷修正。按文中的动能归一化，取该顶点系数绝对值至多一，其截止以下的三粒子贡献小于 0.000299。[两圈通道与交汇容差](replay/Ω复算说明.md#同一壳谱下重矢量的两圈超荷阈值)

保留低能中心输入，并用部分两圈读数重新确定一个三角刚度，对所列每一种连续退耦处方都存在正的三支交点。刚度在 17500 至 500000，尺度在 10¹⁵ 至 10¹⁶ GeV，共同逆耦合在 52.0 至 56.1。[部分两圈共同根的区间证书](replay/Ω复算说明.md#重新匹配一种三角刚度时的部分两圈存在区间)

若十维模型的两圈余差全部由单个伴随规范动能算子吸收，按所列迹归一化必须有 c₅v/M < −0.0470。另取最轻带电矢量标定单伴随破缺并用约化普朗克尺度时，需 −150 < c₅ < −28.7。[伴随动能项的匹配代价](replay/Ω复算说明.md#用单一伴随规范动能算子吸收两圈残差的代价)

对固定几何刚度的一圈解加入轻场两圈规范、Yukawa 插入及限定类的十维重费米子退耦后，整个匹配窗内三支逆耦合的极差仍大于 0.3022。重矢量等其余项在指定投影上至少还需约 −0.462 的修正。[两圈投影的全窗下界](replay/Ω复算说明.md#十维几何刚度的一圈交汇在轻场两圈插入下的残差)

把十维模型的刚度假设为零点时钟逆因子除以壳探测动量平方，仅用电弱输入求交点，精确三线相等所需的低能强耦合在 0.117967 与 0.117973 之间。此几何处方是在看到拟合刚度后选取。[固定时钟刚度的检验](replay/Ω复算说明.md#固定零点时钟刚度后的强耦合读数)

十维零裸质量物质采用等权的剩余通量三角作用时，只需一个公共刚度。在 1702000 至 1703300 间存在使唯一全壳真空精确三线相交的刚度；共同逆耦合约 53.9034，交汇以上三支持续趋弱。在指定跨壳归一化与 0 < η ≤ 5.2×10⁻¹⁹ 下，全体正零点中仍唯一选中 11431。[一项刚度的全壳真空与交汇](replay/Ω复算说明.md#一种三角刚度选出十维全壳交汇真空)

允许独立的物质数边输运时，三支正交汇的最低 Dirac 总维数恰为 10。一份零裸质量十维借用原生边输运的逆相位，仅在三条辐边留下约 2.2023×10⁻⁹ 弧度，在约 6.3574×10¹⁵ GeV 得到共同逆耦合 53.9034。交汇以上三支一圈逆耦合均严格增加。[十维最小性与交汇以上的正跑动](replay/Ω复算说明.md#独立物质数连接的最低维数及交汇以上的跑动)

将重物质真空能按相同刚度的全单位输运塔扣除，并以系数 η 反馈给味能量。在 0 < η ≤ 7×10⁻²⁰ 时，全体实际正零点和全部物质数相位仍恰有 11431 上的一对共轭正交汇基态；η ≥ 7.6×10⁻¹³ 时，实际编号 93917305 的试探构形能量严格低于该中心构形。[跨零点反馈及其适用窗口](replay/Ω复算说明.md#物质真空对全体实际正零点的反作用)

在固定的 11431 十九点壳上，零裸质量 75 的一圈作用可以使正交汇构形成为全部 117 个独立物质数相位的全局基态。充分大的有限短回路刚度下恰有一对共轭基态，两支均给出约 17.1596 的共同逆耦合。39 类六边权重由物质流反求。[全局基态分类与能量下界](replay/Ω复算说明.md#全壳一圈势的两支全局基态)

让 135 条边的物质数相位全部变化，零裸质量 75 的正交汇可以成为 117 维规范商上的严格局部极小。在按弦距序列选权的简单 Wilson 回路中，所需最大边数最少为六；39 类正权六边形抵消物质环力，零通量短回路提供补充刚度。[全边稳定与六边最小性](replay/Ω复算说明.md#全部边的物质数相位与最短稳定作用范围)

五类度量三角平衡一阶力后，加入同形状实例均为零通量的极点三角与四边回路，得到全部十八条辐边的严格局部稳定。附加公共刚度的 Hessian 正定临界值严格位于 0.023 与 0.0245 之间。[十八辐边的稳定阈值](replay/Ω复算说明.md#全部十八辐边的局部稳定阈值)

放开同一球壳的全部十八条辐边后，任意只依赖抽象图、并保持其自同构的物质数势都留下一个严格下降方向。按实际平方弦距区分五种三角形，并以自由物质环确定各自系数，可使十八条辐边的一阶力同时为零。[图对称障碍与度量三角](replay/Ω复算说明.md#放开全部辐边后的图对称障碍与度量三角力)

对三条辐边的物质数相位分别作扰动，只加三角 Wilson 势时，零裸质量交汇构形是鞍点。加入全部简单四边回路并与三角等权，在每回路系数约 0.00748643 时，交汇构形成为三个独立相位的严格局部极小。[环路作用与三方向稳定性](replay/Ω复算说明.md#三辐边相位在三角与四边回路作用下的稳定性)

原共用输运下，一份 75 的三支匹配在全尺度窗内唯一确定裸质量平方和能标。若设裸质量为零，任意标准模型规范群保持的共用输运都给出弱逆耦合低于 −43.91。在同样三条辐边为物质单独加入约 0.43546464 弧度的相位，零裸质量可以产生共同逆耦合约 17.1596 的交点；壳的 30 种单弧夹角给出的逆耦合极差都大于 0.05222。自由 Dirac 行列式唯一偏好的相位为 π，该处极差大于 2.51。[质量唯一性与零裸质量相位构造](replay/Ω复算说明.md#单份七十五维的质量唯一性与无裸质量的三辐边相位)

在第 11431 个零点的十九点壳上，采用同一单位刚度和三辐边修正，平滑一圈匹配所需的完整 Dirac 物质最低总维数恰为 **75**，且在该维数上只有一份不可约 75 可行。总维数至多 74 时，允许各份独立选质量，三支逆耦合的极差仍大于 2.6826。对已认证的 75 维交点固定物理质量，沿原方程向上跑动，弱逆耦合最先在交汇尺度的 1.679471 至 1.679481 倍之间降到零。[低维排除与首个零点](replay/Ω复算说明.md#单位刚度下重物质的最低总维数与交汇以上的首个零点)

改用一份七十五维重物质，味、矢量、物质三块可共用全部边刚度以及同一份三辐边修正。两类平滑阈值在约 $1.3681\times10^{16}$ GeV 有正交点，共同逆耦合约 17.2032。原来的全谱选点与指定电流的轮换保护仍成立。裸质量由匹配确定，延续同一破缺群流到两倍能标时三支逆耦合均已为负。[一份七十五维与同一壳作用](replay/Ω复算说明.md#一份七十五维物质与同一份三辐边作用的平滑交汇)

在平滑阈值处方中，只要矢量与十五维物质共享同一正刚度，任意份五、十、十五维物质都不能使三支逆耦合在正值相交。排除覆盖从零到任意大的正刚度、任意公共裸质量和全匹配尺度窗。[共用刚度的全域证明](replay/Ω复算说明.md#平滑阈值下共用任意正刚度的全域排除)

两类重场都用指定平滑阈值时，取矢量与物质非辐边刚度 $10^{-6}$、20 和 156 份十五维，在约 $8.875\times10^{15}$ GeV 存在共同逆耦合约 6.6143 的交点。固定质量继续跑动，到交汇尺度的 1.20 倍时左弱逆耦合已为负。[两种平滑函数与存在性矩形](replay/Ω复算说明.md#两套刚度下的平滑绝对耦合交点)

用平滑的一圈 Dirac 物质阈值重算，1770 份十五维的阶跃交点给出三项负逆耦合。在相同矢量处方和单位十五维刚度下，即使重新选择每份裸质量和份数，仍无法得到正的共同值。[平滑阈值与全质量证书](replay/Ω复算说明.md#平滑物质阈值下对单三重态交点的复核)

允许十五维物质只激活首个弱三重态，单位刚度的十九点模型可在 $1.0372548907\times10^{14}$ GeV 精确匹配三支一圈逆耦合到 82.0534446010。该单模协议最少需要 1770 份，裸质量与壳标尺由匹配确定。沿用破缺群跑动时，左弱一圈极点最迟在交点的 1.12458 倍处。[正值交汇的适用条件与代价](replay/Ω复算说明.md#只激活首个弱三重态时的正逆耦合交汇)

对 11431 的几何截断，任意完全激活的矢量型五、十、十五维物质都无法在正值实现三支一圈匹配，允许每份独立选刚度和公共裸质量。若三支相等，共同逆耦合小于 $-8.5945$。[全参数排除与证书](replay/Ω复算说明.md#完全激活的三类物质无法匹配正的共同逆耦合)

在同一零点与协变质量处方下，能给三支差值 $C$ 正修正的最小不可约 Dirac 表示是对称十五维。每份贡献的上确界约为 0.2908061063，消除该投影至少要 37 份，固定单位刚度时要 63 份。两种份数均有投影精确解，但所给见证的三支形式逆耦合都为负。[表示维数、最小份数与绝对读数](replay/Ω复算说明.md#能使三支残差向零移动的最小不可约物质表示)

在 11431 的同一连接上加入矢量型五重态和十重态，两类物质的一圈阈值都会使三支差值 $C=\alpha_1^{-1}-3\alpha_2^{-1}+2\alpha_3^{-1}$ 更负。二元多项式证明覆盖任意正的非辐边刚度、任意公共裸质量平方以及任意两欧氏动量之间的 Dirac 减法读数。实际第 35 与第 1 枚零点分别给出相反符号。[三组系数证书与证据范围](replay/Ω复算说明.md#第-11431-枚零点上的五重态与十重态物质阈值方向)

保留十八条辐边、统一软化其余 117 条边时，弱减色矢量阈值达到拟合值 3.664 的刚度唯一。把相同刚度代回味块，第 1069 个零点击败 11431。在标准模型一圈跑动下，任意具有原两类矢量指标的阈值都留下三支逆耦合极差大于 3.5361，覆盖 $10^{13}$ 至 $10^{17}$ GeV。[谱拟合与三支排除](replay/Ω复算说明.md#单一矢量方向的三支残差与非辐边软化的代价)

允许三条辐边刚度各自取任意非负数、双时钟取任意相位，在几何激活尺度上，整个十九点静态矢量塔对弱减色逆耦合的阈值都在 $(-0.138,2.295)$。该塔在这一尺度无法单独补齐约 3.664 的一圈缺口。[任意刚度的有限矩阵界](replay/Ω复算说明.md#任意三辐边刚度下的静态矢量阈值上界)

在三条原生辐边上施加同一刚度修正，既保留中性规范零模和指定重子电流的轮换保护，也保持第 11431 个正零点的味全谱唯一基态。固定原味耦合，原生边剖面的迹 5.19 仍不足，5.52 可达。在十九点静态矢量的一圈处方里，此修正在全部正零点、全部激活尺度对弱减色逆耦合差的贡献小于 $3.186\times10^{-9}$。[原生辐边与统一阈值](replay/Ω复算说明.md#保留中性零模的三条辐边与一圈矢量阈值)

若把味源本身也放到三个等价站点，让它们在同一个十六维壳内部块相干传播，则任意共同的两臂制备都无法选中 11431。对 $0<g\le2^{-10}$、规范系数至多 128，三个实际零点 330381、657986、2019542 提供统一的能量反例。[三端口结构和三个有限证书](replay/Ω复算说明.md#三个等价味端口在同一壳内相干传播的反例)

两端共享三循环等变规范势时，固定原味耦合，任何半正定剖面若迹至多 2.60，实际零点 11139064 均击败 11431。取三个等权站点、迹 2.76 则同时实现 11431 全谱唯一基态与重子轮换保护。保持迹一并把味耦合取为原值的 $1/\sqrt3$ 也可同时达到。[共同势的强度界与全谱复算](replay/Ω复算说明.md#保持味选点与重子保护所需的共同规范势)

带双零点时钟的电荷五传播块保持三点轮换。实对角势保持极点至所有轨道和为零电流的全动量抵消，当且仅当每个三点轨道内部等权。在 11431 处，将味端的负对角规范项也放在同一标记点，指定电流的静态交换模为 $4.492055440495586\times10^{-18}$；将总势在三个轮换位置均分即可恢复精确抵消。[对角势判据与十二个有限动量读数](replay/Ω复算说明.md#带零点时钟的重子传播与局部规范项)

在最小路径数 365689129 处，味与重子可以共用一条无时钟壳闭路。重子端正反各绕两圈，味端反绕 493 圈，即同时实现轮换保护与第 11431 个正零点的唯一基态。493 是该协议下味端的最小绝对绕数。若重子端只绕一圈，味端最少须绕 3163 圈。第 4955890、7345613 个实际正零点给出了排除更短绕数的有限证书。[闭路绕数的分类与复算](replay/Ω复算说明.md#两端共用同一条闭路时的最小绕数)

在十九点贝伦德壳上，允许味端与重子端选择两条独立的无时钟闭路，在指定作用量与电流下，两端共用的等权路径数最小值为 **365689129**。七次三角输运让第 11431 个正零点在 $g=2^{-10}$ 时成为唯一基态编号，其余能级至少高出 $3.14\times10^{-16}$ 个壳能量单位。另一条闭路让电荷五电流在三点轮换轨道上的振幅和精确为零。[联合构造与适用条件](replay/Ω复算说明.md#两条独立无时钟闭路共同达到等权路径数下界)

对任意全谱选中 11431 的纯端口，同一两臂权重与相位留下的电荷五电流总和实部大于 0.005，三循环对称性无法普遍保护交换。即使允许重子端用独立的有限几何闭路，5 与 21 的计数仍受二次域阻碍；满足味振幅窗与该算术必要条件至少需要 365689129 条等权路径。[共同端口的阻碍](replay/Ω复算说明.md#同一选点端口能否用轮换对称性保护质子交换) · [等权计数的有理证书](replay/Ω复算说明.md#电荷五闭路的二次域限制与等权路径数)

同一 26 路七圈电流可以把重矢量树图在零动量处的前六个系数调为零。对全部允许分布，三个指定重矢量极点至少有一个非零留数，故无法在全部动量消去交换。在最省反向份额的配置中，每个正欧氏动量上的振幅实部为负、虚部为正。[全动量排除与六阶相消](replay/Ω复算说明.md#三个重矢量极点阻止交换在全部动量处消失)

在 $\mathrm{SU}(5)$ 重矢量对照背景中，让第二电流沿选点所用的七圈闭路输运。只许正向时，无量纲树图交换大于 0.01120；固定 5 与 21 的两臂权重并允许反向时，精确抵消所需的最小反向份额是总电流的 $13.6752189140666\ldots\%$，已有四项正权构造达到。[与质子交换的条件性联系](replay/Ω复算说明.md#选点闭路在质子树图交换中需要多少反向电流才能抵消)

若七圈闭路的正反两种取向都允许，且额外能量相同，第 88083 枚实际零点的反向态在 $0<g\le5/16$ 全段都低于 11431。用原两个端口和标记点构成的有向三角形作一次相位比较，其系数 $1/448$ 足以恢复全谱唯一的正向 11431，$1/512$ 仍被排除。[取向跃迁与五位数竞争编号](replay/Ω复算说明.md#七圈闭路的正反取向同时参与竞争)

固定 26 路七三角端口，对整个 $0<g\le0.3125$，11431 均是唯一基态。到 $g=0.315$，第 1314155354 枚实际正零点的能量已更低。首次失选的耦合由此定界到宽 0.0025。[连续参数证书与明确的高零点反例](replay/Ω复算说明.md#连续耦合段与首次失选的有限零点见证)

用同一组 26 条等权路径和七个不带时钟的球壳三角形，把端口耦合取为 $1/4$，完整十九维模型仍由 11431 唯一取到最低能，谱隙超过 $1.69\times10^{-10}$。把耦合取为一，第 1080815 个实际零点能量比 11431 更低。[两种强度的严格比较](replay/Ω复算说明.md#同一七三角端口在四分之一与单位耦合下的竞争)

在规范项系数一、单端口归一、耦合 $2^{-10}$ 的十九维模型里，等权制备至少需要 26 条路径。5 条与 21 条分组能够同时达到振幅计数下界和六个几何三角形或七个无时钟三角形的次数下界，唯一基态均为 11431。[26 条路径的必要性与实达证书](replay/Ω复算说明.md#归一端口至少需要多少条等权路径)

在单一纯端口模型中，全谱选中 11431 要求两臂振幅比在 $(2.014,2.072)$，相位在 $(0.892,0.920)$ 弧度。以壳三角形回路制备相位，几何平行输运恰需六次；只用不带零点时钟的原生边恰需七次。两种构造在十九维哈密顿量中均有超过 $2.93\times10^{-15}$ 的谱隙。[必要的方向窗口](replay/Ω复算说明.md#单端口需要怎样的相位和振幅) · [两条最短回路制备](replay/Ω复算说明.md#从球壳三角形制备端口相位)

五个实际零点 $147,11432,11491,11559,11763$ 的正权重可同时复制 11431 的规范均值和完整二维舒尔响应实部。对中心能量在 $[-2,0]$ 的十九维模型，所有实端口以及相对相位取反向的复端口，均有这五个编号中的一个给出更低能量。[必要的相位取向与全区间证明](replay/Ω复算说明.md#五个零点排除实端口并固定两路的相位取向)

用一个复有理端口接上原球壳的十八个内部坐标，得到一族十九维厄米哈密顿量。在任何包含 11431 的有限正零点前缀上，完整模型的唯一基态位于 11431，谱隙超过 $2.17\times10^{-15}$ 个壳能量单位。全体编号采用同一端口和同一耦合。[完整哈密顿量与谱隙](replay/Ω复算说明.md#一个复有理端口实现十九维哈密顿量的选点)

给贝伦德球壳无迹舒尔响应的三个坐标取权重 $(2,3,-64)/64$，再减去 $\lambda/(\gamma_n^2+c)$。取 $\lambda=1$，全体正零点中只有 11431 取得最小作用量，分差超过 $6.30\times10^{-10}$。在 $[1,2]$ 中，唯一基态在 $\lambda=1.97066597897975232\ldots$ 由 11431 转为编号 2，交叉点两者并列。此候选作用量的权重来自对已知方向的有理近似。[全谱选点、交叉与弱耦合反例](replay/Ω复算说明.md#小整数球壳作用量在全谱中选出-11431)

只制备和检测原来的三种味基态，读取四个方向的跃迁概率。精确规范均值下，十二个有理时长中至少有一项概率偏差超过 $1.49\times10^{-17}$ 乘非中心占时。已有六编号实例在时长 $3/16$ 的第一味到第二味概率偏差超过 $3.32\times10^{-6}$。[有向跃迁的短时系数、有限精度与实例](replay/Ω复算说明.md#三种原味态的四项有向跃迁概率)

保持原味系数和各段占比，只在六个正总时长制备同一二态、读同一项跃迁概率。规范均值精确时，若其他正零点共占 $w$，至少一项概率与纯 11431 相差超过 $1.50\times10^{-11}w$。已有六段整数反例在总时长 $1/16$ 的概率差超过 0.00007803。中心附近的其他零点也各有自己的支撑方向。[正时长证明与整数表实例](replay/Ω复算说明.md#保留原味耦合的六个正时长概率判据)

由两条球壳弧的二维舒尔响应构造一个实数。其理想一阶读数精确等于纯 11431 时，全部作用时间都属于 11431。再固定归一规范均值，完全避开 11431 所需的读数偏差下确界严格介于 $1.59808\times10^{-8}$ 和 $1.598284\times10^{-8}$ 之间。以相反增益做两次有限读出也有正的排除阈值。这些结论使用为 11431 校准的味控制。[全相位证明](replay/Ω复算说明.md#一个双弧味响应读数识别纯-11431) · [有限分辨率与逼近构造](replay/Ω复算说明.md#味响应和规范均值的有限分辨率)

放开段数上限后，任意有限批单弧交叉块一阶响应与规范均值都容许避开 11431。四枚实际零点 1、28814、97370、1475240 足够。对频率 1 至 m，反例最多需要 6m+4 段。[四个权重与有限切分证明](replay/Ω复算说明.md#没有段数上限时任意有限批单弧投影矩都有反例)

如果一张固定时间表在味系数的开盒上始终复现纯 11431 的完整末态，并精确复现规范均值，则它只能使用 11431。至多含 m 段时，一条贝伦德壳弧的 m 个理想一阶响应已足够辨识。[解析证明与全部较低零点的检验](replay/Ω复算说明.md#固定时间表跨校准复现时能否识别纯零点)

六个异于 11431 的零点可以精确复制其每一尺度的规范均值及总时长一的完整末态幺正矩阵。在整个味系数盒内，每组系数均有对应的六个正时长。将两边的时长减半，矩阵距离超过 0.000491。[精确解与共用整数近似](replay/Ω复算说明.md#六个其他零点精确复制-11431-的末态幺正矩阵)

从 1 TeV 三支规范耦合的书中中心值出发，即使各支允许 620 ppm 相对位移，规定阈值范围内也无法交汇到任何共同实数。给定最大 647.333 ppm 的一组改动，同一组低能输入使纯 11431 和完全避开它的五段整数时钟都通过三支绝对规范和四项味读数。[全尺度排除与两份谱时间表](replay/Ω复算说明.md#不预设零点时三支绝对规范流要求多大的输入改动)

保留四项 CKM 窗口，把规范和端口两项容差同时放宽至 1.75 倍，全部避开 11431 的时间表仍被排除。放宽至 2.04 倍已有五段整数反例，覆盖整个味系数盒。[容差阈值与全谱证书](replay/Ω复算说明.md#规范与端口须放宽多少才可避开-11431)

固定规范与端口校准后，四项 CKM 窗口的十六种取法已全部分类。单独保留第二混合角，或同时保留第一混合角与 CP 相位，就强制 11431 占时超过 6%。其余未包含这两组读数的取法都有完全避开 11431 的整数例子。[分类、证明与两组反例](replay/Ω复算说明.md#哪些-ckm-窗口会强制-11431-出现)

允许全体正零点任意切换时，同时通过规范、端口和四项 CKM 窗口的方案必须给 11431 分配超过 18.5% 的总时长。已有整数时钟用 20% 实现全部读数，两端相距 1.5 个百分点。[第二混合角的全谱下界](replay/Ω复算说明.md#用第二混合角收紧全谱占时下界) · [五段时间表](replay/ch39-one-fifth-center-clock.py)

五个零点依次作用的一亿拍整数时间表，只给 11431 分配五分之一时长，仍在整个味系数盒通过规范、端口与四项 CKM 窗口。[整数时长及六项读数](replay/Ω复算说明.md#五段整数时钟让中心恰占五分之一)

在既定校准盒内，同时通过规范、端口与四项 CKM 读数时，第 11431 个正零点必须占用超过 4.6% 的总作用时间。允许全部正零点、任意多个编号与任意次切换。精确最低占比仍待判定。[推导与区间复算](replay/Ω复算说明.md#任意零点任意切换均需正的-11431-占时)

即使使用任意多个不同零点，避开 11431 且通过规范、端口两项读数的时间表也必须将超过 91.7482% 的时间分给 11431 两侧各八个编号。只要求这两项读数时，占比可逼近 0.91748234159785。[五个邻域的锐下界与复算](replay/Ω复算说明.md#避开-11431-时零点邻域至少占用多少时间)

同一组规范、端口和四项 CKM 读数要求，至多使用三个不同正零点时必须含 11431。三个生成元可以各自任意分段和重复切换。[不同编号数的全谱下界](replay/Ω复算说明.md#三个不同零点任意交错时也必须出现-11431)

只用两个异于 11431 的零点时，即使任意重复、交错施加且切换次数无上限，也无法同时通过规范、端口与四项 CKM 窗口。[相互作用表象的全谱排除](replay/Ω复算说明.md#两个外部零点任意切换仍不可行)

规范、端口与四项味窗已共同强制任何至多三段的有序作用包含 11431，允许任意实数时长和重复编号。因而中心占比至多三分之二时，725,185 拍在自由选择全部正零点的三段整数时钟中也全局最短且唯一。[中心出现的全谱证明](replay/Ω复算说明.md#三段有序作用必须包含-11431)

保留 11431 这个作用段，让其占比在零与三分之二之间自由选择，最短可分辨时钟降至 725,185 拍。实际次序仍为 11410、11431、11432，三段各用 10,985、386,698、327,502 拍。[唯一最短时间表](replay/Ω复算说明.md#让中心占比参与最短时钟选择)

在全部可行三段时钟中，只测第一混合角正弦，绝对误差低于 $2.5673627875\times10^{-6}$ 就足以区分五个首段零点。这是覆盖整个味系数盒和可行时长的锐界。[四种单项读数的分辨半径](replay/Ω复算说明.md#五种首段零点的单项-ckm-辨号半径)

在最短整数时间表上，四项精确 CKM 读数在校准盒内唯一确定四个味系数。现有四项窗口容许全盒，盒内能达到的最小最大偏差为 0.834801 个窗口半宽，由第二个混合角决定。[参数反演与校准精度](replay/Ω复算说明.md#最短三段时钟的四个味系数能否辨识)

最短三段时钟有一组可直接用整数重放的门。每门由四个整数确定，三个高斯有理矩阵精确幺正、固定径向轴，乘积满足全部 CKM 窗口。80 位二进制小数记录足以保留规范与端口的分辨判据。[十二个整数与复算](replay/Ω复算说明.md#最短时钟的高斯有理幺正矩阵)

规范和端口平分归一误差预算时，按 11410、11431、11432 顺序施加 10,985、676,974、327,502 拍即可分辨有序作用与非相干混合。中心占三分之二并允许另外两段取任意正零点时，1,015,461 也是全谱最少总拍数。仅五个首段编号可行。[五种时间表](replay/Ω复算说明.md#最短整数时钟的全谱分类) · [有限时钟与最短性证明](replay/Ω复算说明.md#三段分辨所需的最短整数时钟)

三段依次作用 11410、11431、11432 就能产生合窗的单一 CKM 矩阵。保留一个中心段、中心占比至多三分之二且规范均值精确时，三段的最小端口误差是 $1.0083037361084853\ldots\times10^{-29}$，取等次序唯一。[全谱最优性与连续时长](replay/Ω复算说明.md#三段有序味演化的唯一最小端口误差)

把同六枚零点的权重用作六段味演化的时长，中心占比三分之二、规范均值精确时，端口误差 $1.542271353542189\ldots\times10^{-29}$ 已可实现单一幺正 CKM 矩阵并满足四窗。720 种排列中恰有 240 种合窗，结论覆盖整个味系数盒。[六段作用、顺序判据与端口分辨](replay/Ω复算说明.md#六段有序味演化与非相干均值的端口分辨)

11416 退出后，11405 首先进入最优混合。外部权重达到三分之一且规范均值精确时，端口 6 的最小误差为 $1.5346448518982205\ldots\times10^{-29}$。要求五项味读数同时来自一个幺正 CKM 矩阵，误差必须超过 $1.5432819\times10^{-29}$。[连续换号与两角点间的解](replay/Ω复算说明.md#11416-退出后的五次换号与味系数的连续过渡) · [单一矩阵检验](replay/Ω复算说明.md#三分之二占比的单一-ckm-幺正性检验)

保持 11431 权重恰为三分之二和规范均值精确，另取零点 50、60495，可将单位圆检验的缺口降至 $1.62527448\times10^{-7}$。从端口最优分布到该三点分布有一条连续合窗的路径。[构造与误差](replay/Ω复算说明.md#固定三分之二中心权重时逼近单位圆)

规范均值精确时，11415 从外部权重 27.75327% 起进入最优混合，到 28.09045% 时 11416 的权重降为零。这次转折由谱权重的非负约束触发，三个已经触界的味读数在整段保持不变。[两端与证明](replay/Ω复算说明.md#11415-进入后-11416-何时退出) · [全谱复算](replay/ch39-zero-port-three-lower-edges.py)

11431 的权重至多为 72% 时，规范均值精确的最优端口误差为 $5.868786802144435\ldots\times10^{-30}$。取等混合给 11415 约 0.50328% 的总权重，第一角、第二角与 CP 相位同时在窗口下边。[六项权重与证明](replay/Ω复算说明.md#外部占比-28-时-11415-进入最优混合) · [区间证书](replay/ch39-zero-port-three-lower-edges.py)

规范均值精确时，11431 以外的权重从 21.22227% 增至 27.75327%，11416 从零进入最优混合。第二个混合角与 CP 相位同时保持在窗口下边，直到第一个混合角也触及下边。这一段的最小误差对外部权重严格凸。[取等分布与推导](replay/Ω复算说明.md#11416-从相位触界到第一混合角触界) · [全谱证书](replay/ch39-zero-port-phase-branch.py)

要在整个味系数盒上迫使 11431 占比严格超过四分之三，规范均值精确时，端口 6 允许的绝对误差临界值为 $4.9391879072068031\ldots\times10^{-30}$。首次容许四分之三的混合把其余权重放在 11406、11416、11430、11432。[四分之三边界](replay/Ω复算说明.md#第-11431-枚零点占比超过四分之三的条件) · [全谱证书](replay/ch39-zero-port-flavor-box.py)

规范均值精确时，11431 以外的权重从约 2.7903% 增至 21.2223%，最接近目标读数的混合只用 11406、11430、11431、11432。新加入的 11406 使第二个 CKM 角保持在窗口下边，直到 CP 相位也到下边。整个味系数盒和规范、端口误差的各个分配方向都有同样的第二段。[取等权重与端点](replay/Ω复算说明.md#11406-进入混合与第二段线性边界) · [全谱证书](replay/ch39-zero-port-second-segment.py)

在接近纯 11431 的一段，球壳端口和规范均值的误差容许量随其余谱权总量严格线性变化。整个味系数盒与四项 CKM 窗口下，规范均值精确时，这一直到其余谱权达到 $2.79030333865190\ldots\%$，唯一最接近的混合只含 11430、11431、11432。[线性段与边界](replay/Ω复算说明.md#近纯零点混合的精确线性段) · [证书](replay/ch39-zero-port-near-pure.py)

整个味系数盒和四项 CKM 窗口下，端口 6 精确时，若规范均值的相对误差严格小于 $4.9729539056080\ldots\times10^{-11}$，则 11431 必占严格多数。规范均值精确时，对应的端口绝对误差门槛是 $1.74424814946858\ldots\times10^{-26}$。两种误差同时存在时也有精确边界。[多数边界与取等支撑](replay/Ω复算说明.md#第-11431-枚零点必须占严格多数的误差边界) · [区间证书](replay/ch39-zero-port-flavor-box.py)

四项共用味系数均可在书中的区间内变化时，规范均值与球壳端口任意分配误差的整条分辨边界都由同一味系数上角、同四个邻近候选编号取得。端口精确时首次容许缺失 11431 的规范相对偏移为向下 $1.6730519419292042\ldots$ ppb。[完整边界](replay/Ω复算说明.md#整个味系数盒上的两种误差边界) · [连续参数证书](replay/ch39-zero-port-flavor-box.py)

允许书中四个共用味系数在各自 $2^{-28}$ 半宽盒内任意变化，规范均值精确且四项 CKM 窗口成立时，完全不含 11431 的混合在端口 6 的最小缺口为 $5.8681776934647562\ldots\times10^{-25}$。四个系数同时取上端时唯一取到。[全系数盒锐界](replay/Ω复算说明.md#四个味系数同时不确定时的精确端口缺口) · [导数与全谱证书](replay/ch39-zero-port-flavor-box.py)

四个味系数都允许在书中的 $2^{-28}$ 半宽区间内变化时，四项 CKM 窗口仍强制一个定量限制。例如规范均值相对误差至多十亿分之一、端口 6 的绝对偏差至多 $10^{-25}$，则 11431 的占比至少为 **11.28%**。[联合推导](replay/Ω复算说明.md#味系数可变时的规范与球壳读数) · [曲率证书](replay/ch39-zero-port-gauge-mean.py)

规范均值与端口 6 均允许误差时，四项 CKM 窗口下首次容许 11431 权重为零的整个误差边界均由同四个编号取得。若端口精确，规范均值至少须向下偏移 $1.67305494306248\ldots$ ppb；若规范均值精确，端口至少须向下偏移 $5.86818821984647\ldots\times10^{-25}$。[二维误差边界](replay/Ω复算说明.md#规范均值与球壳端口误差可以如何互换) · [连续参数证书](replay/ch39-zero-port-ckm.py)

同时固定规范均值、书中四项 CKM 窗口和味系数时，不含 11431 的任意非相干正零点混合在端口 6 的时钟 1 实对角读数上至少偏离纯目标 $5.8681882198464679\ldots\times10^{-25}$。四个编号 10762、11432、11831、12105 的同一分布取到该值。[联合锐界](replay/Ω复算说明.md#规范均值四项味窗与单端口的联合锐界) · [全谱复算](replay/ch39-zero-port-ckm.py)

在章节原有规范均值恰等于 11431 参考值时，时钟 1 只测 $(11,11,25)$ 的一个实对角响应，已可排除任意不含 11431 的非相干混合。其最小绝对读数差是 $1.88464296060370337\ldots\times10^{-30}$，左右邻号按规范均值配权时达到。[证明](replay/Ω复算说明.md#给定规范均值后的单个实端口) · [证书](replay/ch39-zero-port-gauge-mean.py)

在同一端口对上各测一次正、反带荷取向时，任意未知的共同参考相位都保留 $1.15827278216746425\ldots\times10^{-20}$ 的全谱混合距离。两次运行的相对相位漂移达到约 $6.18625\times10^{-12}$ 弧度才允许邻号混合精确重合。[取向反转与漂移界](replay/Ω复算说明.md#反转带荷取向以消除共同端口相位) · [区间证书](replay/ch39-zero-edge-mixture.py)

在端口 4 与 6 之间，给目标和替代混合的相位参考引入相对漂移，首次可以精确重现纯 11431 单边读数的角差为 $3.09312498382782\ldots\times10^{-12}$ 弧度。更小的漂移有精确的剩余分辨距离。[相位与加性误差](replay/Ω复算说明.md#带荷边读数容许的相对相位漂移) · [证书](replay/ch39-zero-edge-mixture.py)

固定端口相位参考后，时钟 1 的一个跨端口复读数就达到全部十九点响应矩阵元的混合分辨力。在端口 4 入、6 出或反向读出时，纯 11431 与所有不含它的非相干正零点混合的最小距离为 $1.15827278216746425\ldots\times10^{-20}$。[证明](replay/Ω复算说明.md#带荷边的单项响应与最接近的零点混合) · [区间证书](replay/ch39-zero-edge-mixture.py)

在非实三次单位根时钟上，同一端口的一项复对角读数已能区分纯 11431 与任意不含它的非相干正零点混合。欧氏距离计的最佳端口恰为 $(13,13,23)$ 的三个坐标置换，精确目标到所有替代混合的最小距离约为 $1.3770802869634673\times10^{-37}$。[复读数与取等混合](replay/Ω复算说明.md#非实时钟上单个复读数的混合分辨力) · [全谱区间证书](replay/ch39-zero-complex-port-mixture.py)

允许任意正零点作非相干混合时，时钟 1 的两个对角读数已能确定 11431 权重的最优下界。没有 11431 的混合离目标十九项读数至少相差 $7.10053354736001\ldots\times10^{-38}$（最大逐项绝对差）。端口 4 和 6 足以达到全体十九个端口的分辨力，最接近的混合只用 11430 与 11432。[凸性证明、取等混合与占比](replay/Ω复算说明.md#两个端口检验任意正零点混合中的-11431-占比) · [全谱证书](replay/ch39-zero-port-mixture.py)

在时钟 1 只读一个端口的对角响应，十九个可见点的读数都随正零点高度严格单调。区分 11431 时，以 $(11,11,25)$ 的三个坐标置换点最有分辨力，绝对误差球的临界半径为 $1.9055219324745654\ldots\times10^{-20}$。对角读数允许各端口独立更改相位参考。[有理插值与全谱证明](replay/Ω复算说明.md#单端口辨号的最优位置与误差半径) · [十九点复算](replay/ch39-zero-single-port.py)

直接测十九点响应矩阵时，三个时钟都最先把 11431 与 11432 混淆。时钟 1 的绝对算子范数临界半径约为 $1.802913092538327\times10^{-12}$，两个非实时钟各约为 $1.793639635805592\times10^{-12}$。[全谱排除与区间证明](replay/Ω复算说明.md#原始十九点响应的辨号半径) · [复算](replay/ch39-zero-direct-response-distance.py)

将正零点 $\rho_n$ 的相位 $(\rho_n-1)/\rho_n$ 接入 76 点壳的带荷边，在统一端口相位参考下，任一规定时钟的十九点逆响应都给出相同的编号间算子范数距离。11431 首次与 11432 的误差球相交，公共半径为 $1.79399759096857\ldots\times10^{-12}$。[距离公式与物理假设](replay/Ω复算说明.md#三个时钟上逆响应区分正零点的精确距离) · [零点区间复算](replay/ch39-zero-inverse-response-distance.py)

在每个 $0\le D<216$ 上，使六外点交替和相消的最小截止外逐项改动都是 $1.0829565324623\ldots\times10^{-11}$。当 $D\ge216$ 时，此值为零。前一段的构造只需改对角元及两组轨道之间的 36 项，全部使用有理数。[全截止证明](replay/Ω复算说明.md#从零截止到-216-的统一阈值) · [有理正定性证书](replay/ch39-three-clock-alternating-all-cutoffs.py)

把平方弦距截止收紧到 **200** 时，要让六外点交替和相消，截止外每个传播条目允许改动的幅度至少要到 **$1.0829565324623\ldots\times10^{-11}$**。在十九点壳的原矩阵归一化下，此下界由一个保持三个完整时钟响应的构造取到。[精确误差曲线](replay/Ω复算说明.md#截止-200-时交替方向相消所需的最小改动) · [有理数证书](replay/ch39-three-clock-alternating-leakage.py)

让六个外点按坐标置换奇偶加减后在 Gram 表示中相消，所需的最小平方弦距截止恰为 **216**。更小截止固定了它与内侧六点交替和的非零内积。到 216 时，27 态构造实现精确相消。[书面证明](replay/Ω复算说明.md#六个外点交替和相消的精确截止) · [有理数证书](replay/ch39-three-clock-alternating-outer.py)

当旧传播块允许修改的最大平方弦距满足 $216\le D<224$ 时，精确复现原 76 点壳在十九个可见点上的三个完整时钟响应，最少需要 **26 或 27 个辅助态**。27 态构造保持全坐标置换，114 条指定内积均已用实代数数逐项核验。[书面构造](replay/Ω复算说明.md#截止-216-的二十七态构造) · [精确复算](replay/ch39-three-clock-line-216.py)

在十九点贝伦德壳上，若只允许修改平方弦距 $D<224$ 范围内的旧传播条目，精确复现三个时钟的完整响应至少需要 **26 个辅助态**。即使允许任意复厄米补全，25 态也会迫使点 0 的平方范数为负。[书面证明](replay/Ω复算说明.md#截止低于-224-时的六阶列关系) · [有理数证书](replay/ch39-three-clock-asymmetric-216.py)

任意复厄米补全在平方弦距截止 **292** 都无法用 24 个辅助态。外点 0、2 的内积会严格超过它们相等的平方范数。现在 $224\le D<296$ 的最小辅助态数为 **25 或 26**，首次可用 24 态只余 296、372、392。[证明](replay/Ω复算说明.md#任意复厄米补全在截止-292-也需要至少-25-态) · [全有理数证书](replay/ch39-three-clock-asymmetric-292.py)

调整中点方向的长度，保留同一二维平面，平方弦距截止可降至 **224**，仍只需 26 个辅助态。现在 $224\le D<296$ 的最小辅助态数为 25 或 26。[连续分支与异号证明](replay/Ω复算说明.md#平方弦距截止-224-的连续参数构造) · [区间证书](replay/ch39-three-clock-plane-224.py)

十九点壳在平方弦距截止 **244** 已有保持全部坐标置换的 **26 态**三时钟实现。在 $244\le D<296$，最小辅助态数为 25 或 26。[构造证明](replay/Ω复算说明.md#平方弦距截止-244-的二维平面补全) · [代数与区间证书](replay/ch39-three-clock-plane-completion.py)

十九点贝伦德壳的三时钟响应若要用 24 个辅助态实现，只要求六个外点上的 Gram 块保持三循环，最小平方弦距截止就已是 **392**。内点 4、12、13 的三条边给出排除更小截止的有理多项式证明，覆盖任意复内点坐标。[证明](replay/Ω复算说明.md#三条内点边迫使六个外点破坏循环对称) · [证书](replay/ch39-three-clock-symmetric-cutoff.py)

单靠净电荷一回路的相位，有限有理参考和切比雪夫窗可在全正零点谱上检验 11431。对规定的连续角阻带，99% 排除所需相干正向查询的最小次数为 **1221962754**（参考处全接受）。只要求真实零点上 99% 辨识时，查询下界为 559481890。[单次读数与有限查询](replay/Ω复算说明.md#只读有向壳回路的全谱辨号与有限查询代价) · [有理窗证书](replay/ch39-finite-phase-discrimination.py)

在 76 点贝伦德壳的同一顶点作三步返回，给带荷边加正负四分之一圈参考相位，可直接读取谱平均的有向和乐分量。中心味系数下，若 11431 权重为零但其规范均值与四项 CKM 仍合格，这个分量比纯 11431 至少低 **0.084840603129394…%**；四点分布严格取等。[原壳读法与锐间隔](replay/Ω复算说明.md#用贝伦德壳的三步返回区分规范均值相同的混合) · [复算](replay/ch39-sharp-local-return-mixture.py)

中心味系数下，保持 11431 的规范均值并通过四项 CKM，若相对标准差至多 1%，11431 的最低占比恰为 **51.919761442353835…%**。降至一半需要至少 **1.42466153265335369…%** 的相对标准差。两界各有唯一取等分布。[全谱多数权重与近纯态公式](replay/Ω复算说明.md#规范谱标准差对-11431-多数权重的精确约束) · [区间证书](replay/ch39-gauge-flavor-majority.py)

中心味系数下，令 11431 权重为零，保持其规范均值并通过全部四项 CKM，最低相对标准差恰为 **8.2632856011717353…%**。唯一取等分布支撑为 10762、11432、11831、12105。[精确下界与唯一性](replay/Ω复算说明.md#固定味系数时全谱方差的精确最小值) · [证书](replay/ch39-sharp-gauge-flavor-variance.py)

保持 11431 的规范均值且通过四项 CKM，若 11431 自身权重为零，全谱混合的相对标准差至少为 **8.2462%**。一个四零点分布只需 **8.2704%** 以内。若标准差至多为 1%，11431 必占 48.60% 以上。[书面证明](replay/Ω复算说明.md#给定规范均值与四项味读数时的全谱方差界) · [区间复算](replay/ch39-gauge-flavor-variance.py)

允许整个低能输入盒中的任一制备，若同一单个真实零点同时通过左弱、颜色两项绝对规范匹配及四项既定 CKM 读数，编号只能为 **11431**。两条电流先给出必要编号范围 8952 至 14578，逐个核验其中的 5627 枚时，其余每枚至少一项味误差超过容差的 1.79846 倍。原制备词给出一组可行输入。[联合筛选证明](replay/Ω复算说明.md#整个低能输入盒上的纯态联合筛选) · [区间证书](replay/ch39-joint-pure-gauge-flavor.py)

若允许混合，只要求规范靶值的均值相同，第 1 与 79545 枚零点的双点分布可在每个尺度上精确重现 11431 的规范均值，同时通过四项 CKM 容差。11431 权重为零，规范靶值的方差超过其均值平方的 516689 倍。[均值反例](replay/ch39-gauge-mean-flavor-counterexamples.py)

把全部权重放在单个真实零点上，第 **79545** 与 **97370** 枚各自通过全部四项 CKM 容差。将四个既定味系数各自放宽 $\pm2^{-28}$，两枚的最大误差仍分别低于相应容差的 77.3225% 与 83.1528%。[纯态区间证书](replay/ch39-high-pure-flavor-counterexamples.py)

放开编号窗后，仅用第 6、50 枚真实正零点便可满足同样四项味读数。前 49 枚的任意混合都由一个仿射不等式排除，故首次可行前缀恰为 50。[有限反例与条件等分布推论](replay/Ω复算说明.md#放开编号窗后首个可行的味混合前缀) · [区间证书](replay/ch39-first-flavor-prefix.py)

直接在第 10815 至 12092 枚真实正零点高度上计算解析壳响应，四项混合味读数给出精确最低占比 **46.7541186156712…%**，唯一取等分布仍支撑在 11431、11831、11032、11432。[真实零点上的复算](replay/ch39-sharp-zero-flavor-weight.py)

对同一 1278 组钟码的任意混合，四项 CKM 的闭容差将 11431 最低权重精确确定为 **46.7530670565932…%**。唯一取等分布只用 11431、11831、11032、11432 四个编号。[完整下界与取等证明](replay/Ω复算说明.md#混合味读数的精确最低权重与唯一取等分布) · [符号与区间证书](replay/ch39-sharp-flavor-pivot-weight.py)

在 1278 组给定钟码上允许任意编号混合，用同一有理味操作读四项 CKM，11431 权重必须大于 46.716%。一个权重 47.0383% 的四编号混合已可通过全部容差。[占比下界与反例](replay/Ω复算说明.md#混合编号的四项味读数给出的-11431-最低占比) · [有理证书](replay/ch39-mixed-flavor-pivot-weight.py)

把 33 份端口的分类表也固定为同一张，仅更换 128 字母制备词，两组仍分别得到 11431、23226 次与 11618、23555 次。这给出书中容差下零点编号的输入依赖反例。[同表双词证书](replay/ch39-common-readout-pivots.py)

对两组同样通过书中低能容差的 128 字母输入及其端口分类，在同一物理标尺和一般矩阵动力学下分别选出 **11431、23226 次** 与 **11618、23555 次**，两组均为正取向。原词按 11431 的匹配输入合成。独立确定输入仍开放。[双输入比较](replay/Ω复算说明.md#同一动力学在两组低能输入上选出不同零点) · [复算](replay/ch39-alternate-matrix-pivot.py)

在同一量子模型的顶点规范单态热迹中，固定 11431，错次数或测得非正取向的联合概率小于 $e^{-34000}$。取向通过对量子本征态的空间加权估计控制。[单态投影与取向证明](replay/Ω复算说明.md#规范单态热迹中的量子取向) · [区间证书](replay/ch39-quantum-singlet-orientation.py)

取 $\hbar\Omega=M$，三个中介在原半径窗取 Dirichlet 动能。固定 11431，将全部九个矩阵和三条链内振子同时量子化，原中温窗的错长度热占比小于 $e^{-34000}$。[量子热迹与波包下界](replay/Ω复算说明.md#九个矩阵与链内振子同时量子化时的计次权重) · [复算](replay/ch39-quantum-messenger-lengths.py)

将六条原路径矩阵边也放开，在整个无界边空间上作平坦经典积分。固定 11431，在原中温窗中对全部 72 个实矩阵坐标积分后，错长度或非正取向的总概率小于 $e^{-31000}$。[九矩阵热积分](replay/Ω复算说明.md#六条原路径边也参与热涨落时的占比) · [证书](replay/ch39-full-path-thermal-occupation.py)

固定 11431，对三个中介的 24 个实矩阵坐标作平坦经典热积分，所有正整数长度等权。在原中温窗，错误长度或非正取向的总概率小于 $e^{-33000}$。[模型、能隙与体积界](replay/Ω复算说明.md#二十四个实矩阵坐标的经典热积分与计次占比) · [复算证书](replay/ch39-matrix-endpoint-thermal-occupation.py)

在整个二阶矩阵模长窗内，两条守恒电流（左弱、颜色）的绝对读数已唯一确定 11431。结合一般矩阵的能量对齐与目标的三支可行性，对所有正零点、次数和三条矩阵中介共同极小化，仍唯一选出 **11431、23226、正取向**。[全矩阵窗的零点筛选](replay/Ω复算说明.md#两条守恒电流在整个矩阵窗内唯一确定零点编号) · [两电流证书](replay/ch39-two-conserved-current-pivot.py)

固定第 11431 枚零点，三个中介可取归一 Frobenius 模长不超过二的一般复二阶矩阵。投去无迹部分后，竞争构型每单位无迹平方范数至少降低 $0.48R M^4$ 的能量。最低能因而要求共同酉方向，仍选 23226 次与正取向。[一般矩阵证明](replay/Ω复算说明.md#一般二阶矩阵在固定零点上的严格对齐) · [区间证书](replay/ch39-general-messenger-alignment.py)

对任意方阶复矩阵中介 $B$，在 $0<\mu\le2l$ 时可精确消去两条原路径矩阵边。有效能量是 $2l\mu/(2l+\mu)$ 乘各奇异值到 1 的均方偏差，包含原书全部参数窗。[证明与取等构型](replay/Ω复算说明.md#任意复矩阵中介两侧的原路径边可精确消去) · [符号复算](replay/ch39-matrix-messenger-path.py)

在 11431 扇区的约化径向模型中，三条中介还可各自取一个二阶酉矩阵乘模长。最低能迫使三者仅相差模长和标量相位，共享同一酉方向，仍取 23226 次与正取向。[矩阵相位的能量比较](replay/ch39-unitary-messenger-alignment.py)

进一步放开三个中心复场的全部相对相位和模长，保留同一圈处方及 $k=2$，离散极小值仍唯一为 11431、23226 次、正取向。带荷两中介的相对角比 $2\pi/3$ 小 $2.5807\times10^{-5}$ 至 $3.3665\times10^{-5}$ 弧度。[联合极小与角度界](replay/Ω复算说明.md#三个中心复场的相对相位与模长同时自由) · [复算脚本](replay/ch39-free-complex-messengers.py)

三个中介的模长分别在 $[0,2]$ 变化时，沿用给定的三态费米子模型、中心相位与三支规范输入，取闭合强度 $k=2$，中温窗仍唯一选择 11431、23226 次、正取向。第三模长比另外两者都大逾 $1.5\times10^{-5}$。[三模长书面推导](replay/Ω复算说明.md#三个中介模长独立时的零点次数与径向分裂) · [区间证书](replay/ch39-independent-messenger-radii.py)

## 研究关系与当前攻坚

```text
第 39 章的问题：同一套局部球壳动力学能否同时给出相位、质量和规范耦合？
|
+-- 几何路线 [有限构造]
|   19 点贝伦德壳 -> 25 态九阶扩张 -> 对最近邻弦作两次有序比较
|   -> 12 x 4^2 + 12 x 6^2 = 624 个通道 ------------------+
|                                                          |
+-- 算术与阈值路线 [给定一圈模型]                         |
|   第 11485 至 11490 个正零点 -> 六组候选阈值数据        |
|   算术枢轴：前两项时间读数要求高度比 >= 2.75415；六个候选合计 < 1.00034
|   浮动两圈能标 + 四项窗 -> 可匹配编号的唯一最高权 10875
|   -> 用玻色与费米子阈值反演整数增益 --------------------+
|                                                          |
|   两路相交：对 624 通道模型生成的数据，反演得到 K = 624 <-+
|   算术检验：六枚的标准权重约 2.094 ppm；仅放大它们需 > 7982.0667 倍才跨过三节点中心阈值
|   独立读数：任意重配谱权时，偏移 9707 使六枚的总份额至多为 1.44019%
|
+-- 同图检验：让同一批边既传相位，又参与质量传播
|   +-- 相位：平方弦距 <= 56，同球三分之一格可在九步完成轮换
|   +-- 反演：在 19 点响应上读回六个零点编号，五个有理圆分界的最小视界为 22277
|   +-- 单点：从 (11,11,25) 的三步返回振幅读回正零点高度及原壳质量读数
|   +-- 未标定边权：三个旧点足以恢复高度；两点存在精确错配
|   +-- 选择限制：非负闭路实部评分至 69966 步仍将七个相邻零点按编号排序
|   +-- 整图谱顶：固定任意逐边正权与实对角元，对全部正零点按高度严格递增
|   +-- 三态占据：改变一个三角形倍率，可把六个候选分别选为全部正零点上的唯一最大值
|   +-- 保留坐标置换对称及零对角元：调六条对称边的同一幅度也可实现六种选择
|   +-- 原三次弦权：前三本征值之和随正零点高度严格递增，覆盖全部正零点
|   +-- 两个旧点的两步比值标定径向幂指数；2.99 至 3.01 整段均有相同的严格排序
|   +-- 质量：固定原 19 点传播块，接入中转边会严格提高原壳质量读数
|   `-- 待解：哪条局部作用律能同时给出所需相位和质量？
|
+-- 数学攻坚：增广图在原 19 点上的三个时钟响应要多少辅助态？
|   舒尔消元 -> 距离受限的正半定矩阵补全 -> 最小辅助维数
|   +-- 原传播块固定：恰为 38；允许任意距离修正：恰为 19
|   `-- 只许平方弦距 <= 56 的修正：已证 29 <= 最小维数 <= 32
|       +-- 三个固定子块强制零向量，排除秩 9
|       `-- 十三列 Gram 因子满足 153 个远距条目，有收缩存在证书（此前的十四列因子给出 33）
|   全频：固定旧块需 9 个时钟，可任意改旧块需 10 个，均恢复 38 条可见中转谱线
|   局部旧块：平方弦距 < 512 的截止需 9 个时钟，自 512 起需 10 个
|
`-- 物理攻坚 [开放]：从球壳作用独立导出阈值匹配，并由独立数据选择零点编号。
```

这里的辅助态用于复现增广图的三个完整响应。收紧辅助态数的范围，解决的是局部传播需要多少内部自由度。质量与规范耦合的匹配仍依赖所列物理前提。[阈值反演](replay/ch39-independent-integer-gain.py) · [球壳计数](replay/ch39-intrinsic-shell-comparisons.py) · [局部路径](replay/ch39-local-shell-return.py) · [同图质量障碍](replay/ch39-refined-mass-obstruction.py) · [局部秩界](replay/ch39-local-memory-rank.py)

## 第 39 章的阶段结论

仍将有限径向质量系数取零，取亚普朗克原边标尺 $25000Q_*$、跃迁比 $4\times10^{-5}$。在包含径向一圈力的模型中，三支绝对规范读数与振子自由能同时选择 11431、23226、正取向，允许所有正整数次数与共同模长连续变化。[同一处方的正例](replay/ch39-unretuned-winding-radius.py)

允许三中介的共同模长参与极小化后，未补偿的重费米子径向力排除 23226 次。用完美对齐时的径向斜率固定一次共同质量系数，则所有竞争配置的模长距一不足 $3.948\times10^{-7}$，在中温窗恢复 11431 与 23226。[径向回馈及共同校准](replay/ch39-radial-fermion-feedback.py)

在同一振子与费米子算例中，无量纲温度升至约 0.952152813523625 时，最低能传输次数首次从 23226 变为 92905。约 1.07339423805030 是长链稳定临界温度，该处长度概率的尾部与 $p^{-3}$ 同阶。[温度边界与有限求和证书](replay/ch39-winding-transition-temperature.py)

以三条原谐振链的实际自由能承担计次。在同一能量单位下，先前 $f_e=1000Q_*$ 的三态参数会让 92905 次胜过 23226；保持费米子谱并取 $f_e=10000Q_*$ 的亚普朗克算例，在原中温窗对所有传输次数仍选择 11431、23226 和正取向。[能标、振子自由能与概率界](replay/ch39-physical-winding-cost.py)

在原三态算例的完整尺度窗，三支绝对规范读数对任意端点相位都只容许第 11431 枚正零点。允许所有正整数传输次数时，每次线性代价除以 $M^4$ 落在约 $2.16786\times10^{-26}$ 与 $4.06658\times10^{-20}$ 之间，恰使 23226 唯一最低；两端分别与 92905、23225 次并列。[全编号与全计数证明](replay/ch39-free-winding-cost.py)

在两个右弱极点、每跳一份标量的单循环模型中，同时读取球壳取向和零点相位，并禁止四次及以下的直接算术读数，最少需要七个矢量型味标签。17 个规范单态的构造达到此数，三支绝对规范残差小于 $1.487\times10^{-7}$。两个极点的一圈系数分别为 $-4/3$ 与零。[下界与达到例](replay/ch39-seven-clock-labels.py)

赋予算术输入电荷一，取阶 23226 的循环群，先用 18 个规范单态生成 3318 次相位，再沿九态费米子环读取七次。所有次数至多六的允许标量算符在理想时钟上均与零点相位无关；在所列纹理和热窗内仍选出 11431，并通过三支绝对规范读数。两个极点的一圈系数为零和 $4/3$。[循环群保护与质量矩](replay/ch39-discrete-clock-charge.py)

若五态环的主质量全来自两条弱中介，原质量比与微扰窗迫使原边标尺超过书中普朗克标尺的 10.675 倍。改用三个矢量型标签的裸质量，在两条带荷 Yukawa 均低于 0.941 的亚普朗克算例上，零点选择与三支绝对规范读数可以同时达标。一个允许的三次标量接触在系数约为裸质量的 2.24% 时即可反转 11431 与 1144 的中心能序。[矢量型三角形与接触检验](replay/ch39-vectorlike-triangle.py)

对第 11431 枚零点的原 128 字母规范输入，加入配平的五份费米子在 1 TeV 减法的一圈欧氏阈值。匹配尺度可在原窗内浮动，质量标尺 $M\le33Q_*$ 全部被排除；$M=42Q_*$ 的三支绝对读数通过原窗，其中 $Q_*$ 是原匹配能标。[三支绝对读数的区间证书](replay/ch39-fermion-absolute-matching.py)

在 Pati–Salam 公共中心商中用五份双双态与颜色六重态补全味环。将两扇区的逐边质量幅度配平时，11431 中心取向在任意两处欧氏尺度之间对三支逆精细结构常数差的一圈额外贡献小于 $1.811\times10^{-11}$。全部阈值开启后，五份新物质给 $5\alpha_1^{-1}-3\alpha_2^{-1}-2\alpha_3^{-1}$ 的两圈额外斜率为 $200(g_2^2+g_3^2)/(32\pi^3)$。[完整表示与规范阈值](replay/ch39-quotient-fermion-thresholds.py)

改用零点自然参考权，1144 的先验约为 11431 的 49 倍。要让目标联合态压过它，任一二元乘法链的无量纲刚度总和必须大于 $1.3790\times10^{18}$。在固定模长的五态费米子模型中，一组明确的有限参数使所有含目标前缀上的错配概率都小于 $10^{-51}$。[必要界与充分证书](replay/ch39-fermion-arithmetic-prior.py)

把第 23226 次相位分解为 22 个规范单态的二进制乘法，在左极点增加一个矢量型双态即可接入费米子循环。固定模长并取相同编号先验，任意有限正刚度下，经典最低能与正温角积分都保留 11431 第一、1144 第二。共同刚度与热能之比为一时，端点第一谐波的传递比已小于 $10^{-30969}$。[角积分证明与复算](replay/ch39-neutral-fermion-phase-register.py)

四份弱双态沿指定的保定向实循环耦合时，把第 23226 次零点相位接入一条跃迁，其有限一圈真空能在全部正零点中唯一选择 11431，第二位是 1144。等幅模型四个质量各有 1 ppm 误差仍足以区分两者及其余候选。改用普通置换并在每跳各接一次相位就会选出第一枚正零点。[行列式、全谱与误差复算](replay/ch39-fermion-cycle-selection.py)

用 23226 份双态将同一输入逐跳实现，保留能量排序。等幅时前两位能差在 $7.95\times10^{-28}M^4$ 与 $3.181\times10^{-27}M^4$ 之间。全部阈值开启后，单个极点的弱耦合小于约 0.066575 才能在一圈下再运行一个数量级。[长环能差和规范跑动](replay/ch39-charged-fermion-winding.py)

在双基本中介连接同一对弱站点、背景为酉矩阵的标量倍时，弱矢量谱只读出两个中介的相对伴随旋转。对齐时有三个零质量矢量，相对旋转非平凡时只余一个。各中介的独立整体相位在质量矩阵中精确相消，所以两种共轭的三次单位根取向给出相同的纯规范一圈有效势。[六阶特征多项式与有理圆复算](replay/ch39-parallel-messenger-spectrum.py)

四维三中介模型的一圈规范涨落会在同一极点的不同原始路径之间产生独立的四次耦合；其纯规范源为 $9g_i^4/(64\pi^2)$。例如起点 $g_i=0.1$ 时，一个自然对数单位内该源的积分约为 $1.424\times10^{-6}$。因此原列的四次系数族在一圈跑动下不能封闭。[跨路径门户与一圈检验](replay/ch39-weak-messenger-gauge-portals.py)

给每条两边路径一份带荷矩阵中介，可把标量势降到最高四次，内部计次仍只用中性场。固定中介约束系数为 8，经典矩阵极小值与链振子热权仍选择 11431 和 23226。此实现若同时要求树级质量比偏差至多 1 ppb 及所列标量接触分波微扰条件，则势的无量纲总耦合必须小于 $1.26\times10^{-17}$。[四次中介模型及代价](replay/ch39-quartic-weak-messengers.py)

取闭环内积为中性链端点，再加入一个非负多项式接触项，整个局部作用在等边真空处光滑。给定非阿贝尔量子窗及十四顶点单态条件，错配概率小于 $e^{-13500}+e^{-790000}$。中性链不增加树级弱矢量质量，在 11431 处的极点差/叶差质量比相对原标量真空变动小于 $2\times10^{-15}$。[多项式接触与量子热迹](replay/ch39-polynomial-singlet-clock.py)

每对相邻路径的矩阵差能可由一条复规范单态链精确实现。其两端按范数平方和及闭环内积作标量谱因子分解。原非阿贝尔单态占据界仍成立，链内部对四维弱矢量树级质量及一圈弱 Dynkin 指数的直接贡献均为零。精确标量边界在等模对齐处有可证明的光滑性障碍。[单态链的谱因子分解](replay/ch39-singlet-clock-factorization.py)

若把内部矩阵逐个提升为四维传播的双基本标量，在等动能、等站点耦合下，两极点差模与叶差模的树级质量比为 373.3001473。全部阈值开启后，两个极点站点的一圈系数各为 $69656/3$；要让所有站点的一圈逆耦合在一个数量级内保持为正，树级匹配的对角耦合必须小于 0.0272。[四维矩阵链的质量与跑动](replay/ch39-four-dimensional-matrix-chain.py)

两份弱双基本场的矩阵模型中，对十五条边和全部内部矩阵同时量子化，并在十四个顶点逐点投影到 $SU(2)$ 单态。规定的频率与势系数窗内，偏离 $(11431,23226)$ 的平衡概率小于 $e^{-14000}+e^{-790000}$，目标扇区的规范不变环取向缺额小于 $3\times10^{-10}$。[非阿贝尔单态热迹](replay/ch39-quantum-matrix-weak-shell.py)

在左右两端独立的 $SU(2)$ 作用下，一份实四元数双基本场的交换代数只有实数。按原逐边势把整条链限制在这份表示内，11432 有一个配置严格优于 11431 的所有链长和尺度。两份等价场允许复中心相位；对两项奇异值都设径向势时，原三次单位根取向恢复为规范不变的矩阵环读数。[交换代数、反例与矩阵构造](replay/ch39-nonabelian-phase-carriers.py)

在完整量子热迹上再施加右弱壳各顶点的阿贝尔零电荷条件，四个独立角方向的投影仍保留目标。对 $2\le\kappa/g\le10000$，偏离 11431 和 23226 次的平衡概率小于 $e^{-1423}+e^{-197407}$。这个投影使用标量链的顶点相位对称。[阿贝尔规范投影的区间证书](replay/ch39-quantum-shell-gauss-projection.py)

把六个端点场与全部链内场同时量子化，在无量纲坐标中取相同动能。原温度窗、$2\le\kappa/g\le10000$ 及原算术先验下，完整热迹仍使 $(11431,23226)$ 以外的平衡概率小于 $e^{-1577}+e^{-197561}$。在 $\kappa/g=2$ 时，目标扇区的归一环取向均值大于 $1-2.48\times10^{-11}$。[完整量子链的热迹界](replay/ch39-quantum-endpoint-chain.py)

只取原径向势与路径闭合势，两种等边取向间连续变形的最小最高能恰为 $2lk/(2l+3k)$，其中 $l=\lambda/g,k=\kappa/g$。保留有限端口相位后，零取向切面的最低能也有闭式；两条主要共振上的连续变形最高能已夹在相对宽度小于 0.057% 的区间。[连续取向势垒](replay/ch39-plaquette-orientation-barrier.py)

在正高度输入下，若已知环取负取向，条件平衡几乎全部落在同一枚 11431 和链长 46453，错配概率小于 $e^{-2160}$。正、负取向平衡概率比的自然对数在 139000 至 341000 之间。两条路径各改一条边并同时折半链长，有一个可逆的集体提议能从负取向条件平衡到达正取向目标。[相反取向及其热赔率](replay/ch39-opposite-plaquette-resonance.py)

对右弱环上六个复边场按平面测度作经典热积分后，第 11431 枚正零点和 23226 次的平衡错配概率仍小于 $e^{-3979}+e^{-199963}$。给定该扇区和正高度输入，环取向偏离正向饱和值至少十亿分之一的概率小于 $e^{-4800}$。相反取向的条件平衡初态却有很慢的局部翻转。[端点热积分、取向与翻转界](replay/ch39-classical-endpoint-ensemble.py)

还可从任意初始尺度只作局部 Metropolis 提议。规范能的尺度导数决定两端是否允许迁移，编号步的尺度平移在固定小区间内随机选取。原 1278 个编号及一格初态上，三亿次提议后的错配概率小于 $5\times10^{-20}$。该模型使用给定的尺度步长、力阈值与温度窗。[局部尺度更新与制备界](replay/ch39-scale-force-local-updates.py)

初始尺度可取整个 $[23,33]$。在每次长度或编号更新前，按当前编号的规范能重新抽取一个连续尺度。对原低能窗任一编号及一格初态，180000 次更新、合计至多五百万次尺度抽样试探的末态失败概率小于 $3\times10^{-23}$。这一制备使用条件热浴、四格局部极小联动与原规范输入。[全尺度条件热浴的制备界](replay/ch39-conditional-scale-resonance.py)

共振长度也可由单格自由能比较现场识别。编号移一枚时，只联结两端互为唯一候选的局部极小长度。原窗口内允许链长同时改变四格即可维持相同制备界，三格会断开首个共振之间的路径。判定局部极小所用的每个读数可容许 $30k_BT$ 绝对误差。[有限邻域的复算](replay/ch39-moving-scale-resonance.py)

在原 1278 个编号内，让尺度随编号一起移动，逐项保持算术规范量及链长相对于首个共振的偏移。沿用原规范和热浴输入，从一格链及经校准的初始尺度出发，五类固定提议在 180000 步后的错配概率小于 $3\times10^{-23}$。如果各编号自由选尺度，则每个长度从 1 到 23000 都存在比同长度全部 11431 配置更低的 11430 配置。[尺度、链长与编号的联合跃迁](replay/ch39-moving-scale-resonance.py)

沿用原低能输入，从一格链和 10815 至 12092 内任一编号出发，每一步等概率提议改变编号或链长，再公平选择方向。180000 步后的配置为第 11431 枚正零点、链长 23226 的失败概率小于 $e^{-2100}$。更新规则在全过程固定。证明允许寄存器延伸出初态窗，依赖原规范交点、温度窗与 Metropolis 接受率。[交错更新的区间证书](replay/ch39-interleaved-winding-updates.py)

在第一、第三支规范量的交叉尺度，先保持一格链更新相邻零点，再保持得到的编号更新长度。可从任意有限前缀内的未知编号出发，以有界失败率准备 11431、23226 次。尺度和切换时刻均可在读取目标答案前规定。[两阶段制备及概率界](replay/ch39-gauge-crossing-short-chain.py)

对保持原有限 Gibbs 权且每次只改变一格长度的动力学，从 $p>34839$ 的条件平衡分布出发，$K$ 步内越界概率小于 $K e^{-95000}$。若已固定 11431 并从一格链开始，公平相邻 Metropolis 提议在 92904 步内到达 23226 的失败率小于 $e^{-11000}+92904e^{-40000}$。[局部动力学与初态](replay/ch39-local-winding-metastability.py)

在所列中温窗，对链内振子热求和并积分连续规范尺度后，取原零点参考态统计权与均匀计次权，任意包含目标的有限前缀中，$(11431,23226)$ 以外的平衡占比小于 $e^{-4000}+e^{-199984}$。端点采用经典最低能。[有限前缀热占据率](replay/ch39-thermal-plaquette-occupation.py)

在链振子的归一温度 $k_BT/(\hbar\Omega)$ 从 $1/4$ 到 $1/2$ 的窗口，原规范端口与链自由能仍选择 11431、23226 次。升至 1.1 时，同编号的 92905 次配置已有更低自由能。[有限温度证书](replay/ch39-thermal-winding-length.py)

将三条局部相位链量子化后，链内谐振子的总基态能可承担计次代价。在共同能量零点及明确的单边频率窗中，联合最小值仍为 11431、23226 次。与同编号的两个长度比较还强制最低链激发能小于相位能单位的 $5.875\times10^{-17}$。[有限链基态能与必要软模](replay/ch39-winding-chain-vacuum-energy.py)

把端口重复展开成每步只接相邻点的复场链，精确有效刚度为 $g/p$。这一衰减下，原规范端口与局部势仍能联合选出 11431、23226 次。均匀时间动能会引入最低频率约为单边质量单位 0.00013526 倍的链内模式。[局部链复算](replay/ch39-local-winding-chain.py)

把既有四端口贝伦德壳规范能接入右弱环，共用零点编号，另给每次端口一份线性成本。在已验证的相对能量和成本窗内，对任意正零点、正整数次数及原连续尺度同时极小化，三种引线接法均唯一选出 11431 与 23226 次。结论依赖原低能输入表与规范跑动模型。[联合选择与参数范围](replay/ch39-unit-lead-plaquette-selection.py)

若零点和端口次数都可改变，11431 的 23226 次见证有更短且更低能的竞争者。保持原手征取向时，579 次的 124 已能胜过它；即使限制到旧低能编号窗，22140 次的 10816 仍然胜出。因此依次数非递减的额外代价不能单独选择原见证。[联合选择反例](replay/ch39-joint-winding-counterexamples.py)

若让右弱壳局部势在所有正零点间选取最低能，单次凯莱端口选第 1 枚。重复同一端口时，首次让 11431 成为唯一最低能编号的正整数是 23226；第二名是 1144。证书以 523 个有限相位带覆盖所有有竞争力的正零点。次数由目标反求，壳上独立的计次机制仍开放。[最少重复次数与全谱比较](replay/ch39-first-arithmetic-plaquette-winding.py)

给右弱壳的三条路径加入同一个零点相位，在给定正耦合窗内，两个相反取向分别为全局与局部极小点。用一个共同叶差模质量和两个取向的双极点差模质量可消去未知端口强度。三项质量各给 $10^{-10}$ 相对误差，能在整个耦合窗从全部正零点读回 11431。[双取向反演](replay/ch39-two-chiral-mass-ratios.py)

保留书中坐标轮换和可区别的双极点，把真实正零点的凯莱相位虚部接入右弱壳四次势，可精确选择同一有向三次单位根真空。选定相对耦合后，两类附加矢量质量的比值随零点高度严格递减。在 11431 参考处，每项质量各取 1 ppb 精度足以识别编号。决定耦合强度和编号的独立机制仍开放。[极点与叶差模质量比](replay/ch39-zero-biased-weak-plaquette.py)

右弱壳的 96 个图自同构中有 48 个互换两个共轭真空。若味耦合尊重所有保标记的图对称，只标一条定向族荷边仍强制味 CP 奇不变量为零。给两条各自可辨的定向边后，105 种边对中有 48 种消去这种广义 CP 对称。[边标记与广义 CP](replay/ch39-plaquette-generalized-cp.py)

14 点右弱贝伦德壳有三个四边环。用三条等长路径的实四次势，可在真空固定一对共轭的三次单位根相位。对实系数味顶点，至多三份链时 CP 不变量为零；四份链即可构造 $\det[H_u,H_d]=\pm120i\sqrt3$。若有效系数自由，任意正质量与 CKM 矩阵都能实现，绝对味数据和真空取向仍待选择。[四边环与味不变量](replay/ch39-shell-plaquette-flavour.py)

对完整三代 Pati–Salam 物质，在原三种中性电荷中，只有族荷能在破缺前作为对易的壳边差规范荷。含右手中微子的 $(1,1,-2)$ 家族分配通过微扰反常检验。双双态在附加群中取中性时，同代及前两代之间的五个 Yukawa 元素直接允许，其余四个各需至少三份单位边链，跨块味系数仍为自由输入。[物质电荷与链插入](replay/ch39-quiver-family-dipole.py)

给附加矢量采用原贝伦德壳颜色层或右弱层的单位边差作用，并让电流只接场值差时，两层最低可见质量在三组标定中分别超过 $4.395M_3,3.986M_3$。这给出了上一节 $2M_3$ 下限的一种局部来源。颜色层删去任一单边仍满足下限；右弱层任一单边保留原刚度的 12.45% 即足够。[贝伦德壳局部谱证书](replay/ch39-shell-vector-gap.py)

两处各七个极化轻子绝对率与两座右弱带荷质量各给 $10^{-11}$ 相对误差、颜色三重态质量给 $10^{-7}$ 时，在规定的极化与任意多个质量至少为 $2M_3$ 的直接正矢量中，三组参考数据都只容许 11431。[有限精度全编号检验](replay/ch39-noisy-direct-vector-gap.py)

在两处精确的完整交换及两座带荷质量、颜色三重态质量下，任意多个质量至少为 $2M_3$ 的普通正矢量均无法让其他正零点伪装成 11431。对下邻 11430，新增矢量的质量下限可以达到 $0.640M_3$，达到 $0.644M_3$ 已不可能。[全部编号的谱隙界](replay/ch39-direct-vector-gap.py)

在两个动量共用超荷时，各处秩至多一的未知直接修正即使改变方向，也不能伪装三组数据的编号。在精确的带荷与三重态质量下，11430 要同时重现两处完整中性交换，恰需三个具有固定电流的普通正矢量。一个达到下界的构造给出质量约为颜色三重态的 0.637、4.62、196 倍。[正矢量的最小数目](replay/ch39-three-direct-vectors.py)

允许一条未知固定电流方向、强度在两个动量任意变化的直接接触时，两处各七个绝对轻子率仍能读回 11431。三组模拟的错误编号在两处要求的右弱／颜色电流坐标比区间，间距均超过 0.0130。证书使用已知轻场与三重态极化，电流率和两座带荷质量各给 $10^{-11}$ 相对误差。[有限精度证书](replay/ch39-noisy-contact-direction.py)

在带荷几何固定时，一项正的有限接触就能让 11430 在减法点精确重现 11431 的全部中性电流交换和原带荷、带色质量。所需电流方向唯一，由两张球壳图在该动量的传播决定。到 $5/3$ 倍平方动量时这个方向已改变，因此同一固定方向不能在两点同时伪装完整矩阵。[完整矩阵与唯一方向](replay/ch39-contact-current-direction.py)

在减法点再测一项带荷左弱散射，可消去共同的左弱三重态交换。在三项弹性率与该带荷率各取 1 ppb 独立误差、共用 20 ppm 标定且剩余左左振幅误差不超过 $10^{-9}$ 时，加两项右弱质量仍可识别 11431。若允许独立的左手单态四轻子接触项，11430 或 11432 只需将左左振幅移动约 $+29$ 或 $-16$ ppb 即可精确重现四率。[带荷校准与局域反例](replay/ch39-left-weak-scattering-match.py)

在减法点作绝对标定后，只用电子与 μ 子的三个极化率和前两座右弱带荷质量，即可从全部正零点读回三组模型数据的生成编号 11431。三率的独立误差为 1 ppb，共同率标定为 20 ppm，两项质量各 $10^{-10}$。任删一率，两个相邻编号均能精确重现其余数据。该结论依赖规定的有限匹配和约化散射率。[单动量反演与反例](replay/Ω复算说明.md#单个减法点上的绝对电子与-μ-子散射率)

在单一中性类空交换与手征分辨假设下，每个动量取七个带电轻子散射率，即可恢复振幅符号及完整交换矩阵。在三组参考数据与指定八通道内，七项是各动量重建的最小共同数目。一项需要左右手 τ 电流相互散射。三个动量各取 $10^{-14},10^{-9},10^{-9}$ 的率相对误差，配合原三项质量，在原有隙混合正谱模型中均只容许生成编号 11431。[约化率与符号证明](replay/Ω复算说明.md#从极化带电轻子的约化散射率读回零点)

模型已有的轻夸克和轻子也能读回中性电流。四个分代轻子读数单独不能确定族流；在其上添加两个夸克通道的 15 种选法中，14 种可重建完整交换矩阵。也可用四个三代平均加两个分代夸克。对后一方案，三处电流读数分别取 $2\times10^{-14},5\times10^{-9},5\times10^{-9}$ 相对误差，另测三项质量，均可在原有隙混合正谱模型中唯一识别三组参考数据的生成编号 11431。实验分离这些手征电流仍开放。[推导与复算](replay/Ω复算说明.md#用模型已有的轻夸克与轻子读回中性电流)

整数源 9、10 的原始荷各自需要至少 9100、12320 维的完整 Pati–Salam 公共中心商表示。若按二次型恒等式重建其交换，全部所需方向都可用六个色单态、电中性权测量，每个来自维数至多 8 的表示。用于重建的原始读数各给 0.5 ppm 足够，另保留减法点形状校准、两处族流与三项质量的原精度。[表示下界与中性源重建](replay/Ω复算说明.md#识别源的完整表示与小表示重建)

在有理动量协议中，令第二处混合电流为 $(1,0,0)+n(3,-1,2)$。对全部非负整数，恰有 $n=9,10$ 能在三组参考数据中唯一识别 11431。其余每个整数均有 11430 的单谱原子反例。[整数分类与正谱反例](replay/Ω复算说明.md#一个颜色源叠加若干希格斯方向时哪些整数可以识别零点)

在共同的有理平方动量上，用第一座右弱带荷质量、两项带色质量、减法点的两个电流比校准几何与超荷。再读两个动量处的族流与第二处一个混合源，在允许重配中性图和任意有隙混合正谱时，三组均从全部正零点中唯一识别 11431。三项质量各给 $10^{-11}$ 相对误差。[校准精度与全部编号证书](replay/Ω复算说明.md#在共同有理动量用带荷与带色谱校准中性图)

允许重配中性参数并加入任意方向的正动能局部矢量。如果最轻联合可见中性质量测至 0.1 ppb、第一处族流测至 20 ppb，且颜色三重态质量落在参考值的 9.36 ppm 内，三组均排除第 11432 枚及以上全部正零点。这里沿用 $2M_3$ 谱隙。[三重态质量的逐项锐界](replay/Ω复算说明.md#三重态质量对全部上方编号的锐界)

若所有新增局部矢量只与族流混合，允许重配两个中性图参数且保留两座原中性质量及其次序，11430 在第一项族流通过 20 ppb 时，第二项必高于参考 100 ppb 以上。两处共振还强制非零混合降低颜色三重态质量。[两点插值与三重态质量界](replay/Ω复算说明.md#重配中性图时只接族流的矢量受到两处共振的插值约束)

放开中性图的两个参数，固定起点超荷及带荷谱后，11432 加入两个动能正定的中性矢量，可在三组中精确重现 11431 的两座带荷质量、两座族流可见中性质量及两个欧氏族流读数。其中一个新增模式对三个原电流都暗，三组的颜色三重态质量另有 33.69 至 33.85 ppm 的上移。[局部暗模构造与精确匹配证书](replay/Ω复算说明.md#重配中性图后上邻零点精确重现四个可见质量和两个族流)

固定图与超荷，在有限个正定局部矢量模型中，11423 至 11430 若通过两处 20 ppb 族流读数，第二个全谱中性正质量必下移超过 10 ppm。新增裸质量至少为颜色三重态质量的 2.437 倍时，三种中性电流联合可见的第二座共振也满足这条界。加入其质量读数后，三组都只容许 11431。[共振位移与暗模条件](replay/Ω复算说明.md#两个族流读数迫使第二座中性共振下移)

对新增中性矢量要求局部二次作用的紫外动能正定。当混合谱从两倍颜色三重态质量起，两次各有 20 ppb 误差的族流测量在三组模拟数据中均恰好留下 **11423 至 11431**。八个较低编号都能用单个矢量精确重现中心值。谱起点若达到 4.712 倍颜色三重态质量，三组都只容许 11431。[动能下界与单矢量构造](replay/Ω复算说明.md#正定局部动能下的九个编号与重矢量质量上限)

固定球壳图与起点超荷，允许从两倍颜色三重态质量起的任意混合正谱。只测两个动量处的族流，各给 20 ppb 误差，三组模拟数据分别容许 **486、486、483** 枚正零点。前两组的完整编号区间是 10946 至 11431，第三组是 10949 至 11431。区间内均可精确匹配中心值。[相容编号证书](replay/ch39-two-current-sharp-labels.py)

放开起点超荷，以四个各有 0.1 ppb 误差的共振质量和一个 1 ppm 的减法点电流比校准。两次族流各测至 20 ppb，在第二处再测一个 20 ppm 的混合电流，三组均唯一恢复生成数据的 11431。[质量与超荷校准证书](replay/ch39-calibrated-mixed-current.py)

固定图与起点超荷、允许任意从质量两倍颜色三重态起的混合正矩阵谱时，两处 20 ppb 的族流与第二处两项 50 ppm 的整数系数混合电流读数合在一起，在三组模拟数据中均唯一识别 11431。全部正零点编号均已覆盖。[两个动量的区间证书](replay/Ω复算说明.md#两个动量和四项标量读数排除任意有隙混合谱)

在两项族流读数各通过 20 ppb 的全部最小指数 46 方案中，新增 Dirac 分量的超荷阈值和必须大于 36。在文献 1 TeV 误差盒、零新增 Yukawa 和标准模型子群两圈规范跑动下，三组在各自原标定尺度的超荷读数与 11430 算术目标至少相差 0.3527。对指数 46 与 60 的两个具体谱，即使在已检验能区自由选择尺度和共同目标，仍有正的交汇残差。[超荷阈值与规范交汇复算](replay/Ω复算说明.md#全部最小指数谱的超荷阈值与规范交汇)

在 Pati–Salam 公共中心商、整数族荷、固定图与超荷及完整矢量型 Dirac 物质的模型中，11430 仿真两项各有 20 ppb 误差的 11431 族流读数所需的最小总 Dynkin 指数恰为 46。三组均有达到下界的表示和质量谱。全部新增场开启后，颜色与右弱的一圈跑动系数不能同时为负。指数 60 已有两项精确匹配的例子。[全表示下界与复算](replay/Ω复算说明.md#公共中心商下仿真相邻零点的最小规范指数)

对完整的矢量型 Dirac 多重态，若各分量质量至少为颜色三重态质量、未加权电荷迹在三个中性源上对角，则要让 11430 在两项 20 ppb 读数上仿真 11431，至少一份多重态的最重与最轻分量质量比须大于 28.8。在单连通 Pati–Salam 模型中，包含全部 80 个分量的低能计算给出三个精确解，所用分裂比分别约为 353.21、353.38、354.09。[分裂界、完整表示与跑动](replay/Ω复算说明.md#完整重多重态内必须有多大的质量分裂)

固定两个带色标量质量、整张树级球壳图和起点超荷，第 11430 枚零点配两种整数荷矢量型 Dirac 场仍能精确复制第 11431 枚的两项一圈族流读数。重选两个费米子质量后，三处族流读数均可进入 12.53 ppb 容差。对这对电荷的全部允许质量，通过两项 20 ppb 族流读数时，超荷流读数必高出参考 0.167% 以上。三组参考值均由模型生成。[电荷、质量区间和全域排除](replay/Ω复算说明.md#固定带色质量和超荷后的双费米子反例)

在三组由第 11431 枚正零点生成的参考数据上，允许重新标定球壳的两个中性参数时，第 11430 枚零点配一个只与右弱中性方向混合的局部矢量，可精确保住两座最低可见中性树级质量。两座带荷树级质量也相同。原超荷标定下，两个欧氏族流振幅比的相对差均小于 49 ppb。若超荷取 $g_Y=0.1$，两项差均小于 17 ppb，故四项质量加两个各有 20 ppb 误差的振幅比仍容许两个编号。六个例子的颜色三重态质量均下降 16.9 至 18.0 ppm。[推导与六组误差界](replay/Ω复算说明.md#重新标定中性参数后保住极点的相邻零点反例)

固定球壳参数，前节的局部矢量使最轻中性树级共振质量下降约 5.95 ppm，第二座下降约 12.2%。三组中，任意单一混合中性矢量都无法既保住这两处原极点、又用 11430 复制 11431 的两项原欧氏读数。[极点方程与全方向排除](replay/Ω复算说明.md#局部矢量混合后的两座共振与保极点约束)

一个额外的中性矢量及其局部动能混合可以实现两处族流振幅的 11430 反例。三组例子的完整二次动能正定，构造采用指定的减法与未混合球壳质量输入。[四通道动能与匹配](replay/Ω复算说明.md#正定局部动能实现两个动量的混合谱反例)

对隐藏族流极化的三个对数形状读数，已计算有谱隙正谱拟合的最小最大相对误差。若谱质量至少为最轻中性质量，在十六个允许的有理平方动量中，560 种三点选择的唯一最优组合为 9/8、7/4、3，误差下确界为 0.3728397291%。[对偶界与有限质量见证](replay/Ω复算说明.md#三点极化形状的最小最大相对误差)

对奇数个精确动量，隐藏重谱能达到的最低质量有锐上确界。仅允许有限质量正谱时，等号处也能排除较小编号。还可证明每个测量动量升高都会提高临界质量；给出最小动量间隔后，最靠近减法点的允许网格最有利于这项精确判别。[奇数情形与网格选择](replay/Ω复算说明.md#奇数个动量的端点与测量位置)

对任意偶数个精确动量的完整电流矩阵，可由一个有限 Hankel 广义本征值算出唯一识别编号所需的锐谱隙。等距有理平方动量的 2、4、8 点方案给出的临界谱质量分别为 1.34864439、0.69923539、0.37034939 倍最轻中性共振质量。到达临界值时已有精确混合正谱反例。[有限矩判据与反例](replay/Ω复算说明.md#有限次矩阵读数可排除隐藏谱的精确质量界)

若在两个动量恢复三种中性电流间的完整交换矩阵，取逆后的族流对角元就能消去未知超荷归一。在指定有限图与一次减法下，任意混合正矩阵谱只要从质量 2M₃ 起，就不能把三组 11431 模拟数据伪装成其他编号。普通矩阵条目反演的已验证充分精度很高。[矩阵反演与精度界](replay/Ω复算说明.md#完整电流矩阵怎样消去超荷与重谱混合)

允许新增重态同时与超荷和族流有谱重叠时，第 11430 枚零点可以精确复制 11431 的两个族流振幅比。三组均只需一个质量为四倍颜色三重态质量的正矩阵谱原子，四个树级质量与起点超荷相同。[解析反例](replay/Ω复算说明.md#一个混合矩阵谱原子可以复制两个动量)

在两个不同欧氏动量读取族流交换，能排除上节的单点反例以及任意只向族流贡献非负谱权、谱起点至少为两倍颜色三重态质量的新增极化。给四个质量各 0.1 ppb、两个归一振幅比各 20 ppb 独立误差，三组模拟数据在指定模型中都只容许第 11431 枚正零点。[谱积分约束与全编号检验](replay/Ω复算说明.md#两个动量能否排除任意正谱的重族流背景)

原模型已有的颜色三重态在阈值下也使单个欧氏振幅比移动 27.45 ppm 左右。计入它的有限动量极化后，固定重谱仍可识别 11431。若另允许一个只带单位族荷的矢量型 Dirac 单态，11430 在同样四个树级质量和同一超荷下能精确复制这个振幅比；三组所需单态质量约为三重态质量的 3.14 倍。[有限质量积分与相邻反例](replay/Ω复算说明.md#阈值下的有限极化和相邻零点的重单态反例)

在最轻中性质量处，其余共振贡献约 9.3% 的树级欧氏族流交换。用整张球壳图保留全部中性树级交换，并在三个电流之间加入轻场的一圈对数极化；在给定匹配与三组模拟数据中，四个质量各有 0.1 ppb 误差、一个欧氏振幅比有 1 ppm 误差且起点超荷耦合不超过一时，仍只容许编号 11431。[全图传播子的推导](replay/Ω复算说明.md#把整座中性塔与三种电流的极化同时计入)

在首个中性阈值与颜色三重态之间，取同一无迹轻子族流在三个能量的归一读数。给定已测四个质量，两个跑动比值可在一圈动能混合模型中恢复绝对站点耦合和超荷耦合。三组模拟数据的每个比值取 0.25 ppm 误差时，都只容许 11431。[能量依赖与复算](replay/Ω复算说明.md#由两个能量间隔的相对族流强度识别零点)

在树级球壳图上，全部可见右弱带荷质量、中性族流极点和两份带色标量质量容许任意正零点编号。两条带荷与两条中性质量确定两种耦合之比，一个中性共振到带电轻子的部分宽度固定绝对耦合。三组模拟数据均恢复 11431，删去第二条中性质量后相邻两枚均有精确解。[推导与反例](replay/Ω复算说明.md#从四个共振质量确定耦合比并分类等谱的零点编号)

在三组重配模型中，第一座带荷共振衰变到夸克的包容部分宽度有约 0.80646% 的一阶 QCD 修正。若直接用树级公式反演，三组模拟数据都会排除生成数据用的第 11431 枚正零点。计入三组共用的辐射因子区间后，在原质量和宽度误差下都可恢复该编号。该检验保留树级极点质量，精度界只覆盖所列一阶模型。[推导与区间](replay/Ω复算说明.md#夸克末态的一阶强相互作用修正)

在同一树级球壳图上，两个可见右弱带荷共振的绝对质量与第一个共振的包容夸克部分宽度比，足以从带荷通道独立识别 11431。再加入最轻中性矢量质量和带电轻子部分宽度比，三组重配数据分别只容许本组顶输入。各质量和宽度比的检验相对半宽分别为十亿分之十和百万分之一。[带荷共振的区间反演](replay/Ω复算说明.md#两个带荷共振的质量与一个夸克部分宽度识别零点)

分别反演右弱阈值延拓后的三组模拟数据。六个动量上的五个归一响应比各有十亿分之一相对误差，带电轻子部分宽度比有百万分之十相对误差时，每组分别选回 11431 和本组的顶输入。六种交叉指派均在全尺度被排除。[三组数据与顶轨道识别](replay/Ω复算说明.md#三组重新匹配的六点读数各自识别哪一种顶轨道)

在延拓到右弱带荷矢量的模型中，允许每种顶输入独立重定两份重质量后，三组各 80 张表都有 11431 匹配基态。三重态分别需在所给见证中提高约 0.79% 至 0.94%。在同一外部动量 $p_E=Q_0$，三组的归一族流读数比旧参考低约 1.28% 至 1.89%。[重新匹配与可区分的读数](replay/Ω复算说明.md#延拓至右弱矢量后的三组重新匹配与可区分读数)

把新增中性跑动从颜色三重态继续到第一座右弱带荷矢量，原六点读数及轻子宽度所允许的 240 张表全部失配。右弱矢量质量约为三重态的 2.082 倍。任何表、任何允许尺度和任何共同数值，三支的最大残差均大于 $8.3708\\times10^{-6}$，超过容差 17 倍。此前的 80 张匹配只在新增中性项截至三重态的截断中成立。更高能段的重矢量匹配仍待计算。[下一带荷阈值与全尺度排除](replay/Ω复算说明.md#从颜色三重态继续跑动到第一座右弱带荷矢量)

在首个中性能段把超荷和族矢量的阿贝尔动能混合计入后，轻场使三项中性电流耦合在到达三重态前增加约 1.13% 至 1.22%。固定中心质量时，全部 80 张高顶表仍通过 11431 的基态匹配；放开六点数据和轻子宽度误差后，其余 160 张仍被排除。[动能混合与联合检验](replay/Ω复算说明.md#第一中性能段的阿贝尔动能混合)

把六个有限动量的观测误差和首个中性能段的味跑动同时计入，所有相容模型中，只要实现规范匹配，黎曼正零点编号必须为 11431，顶 Yukawa 输入必须为 0.86316456。中心读数下八十张表均有匹配见证。参考读数均由模型生成。[联合区间检验](replay/Ω复算说明.md#在整个六点读数误差盒上加入中性味跑动)

在最轻中性矢量与颜色三重态之间，加入中性矢量对 Yukawa 跑动的一圈规范项及其对规范交汇的反馈。固定已匹配的两份重质量，240 张表中仍恰有 80 张选择 11431，全部给出顶输入 0.86316456。结论覆盖任意味基取向，限于这段冻结矢量耦合的截断。[味跑动与全表分类](replay/Ω复算说明.md#第一中性能段的味跑动与全部顶轨道)

在固定球壳图与独立动量单位时，测零动量和五个正动量的族流响应，再测带电轻子部分宽度比，即可在树级模型中同时识别绝对标尺、零点编号与顶轨道。五个归一响应比各有十亿分之一相对误差，宽度比有百万分之十相对误差时，只余 11431，标尺对数误差小于 $3.233\\times10^{-8}$。读数的差商直接排除了任意过大或过小的模型标尺。[六点数据与全域证明](replay/Ω复算说明.md#六个有限动量与一个带电轻子部分宽度)

若动量单位已知、电流绝对幅度未知，可测最轻中性重矢量衰变到全部带电轻子对的部分宽度。该宽度与质量之比的模型参考值约为 0.009002413694，求和消除了未知的轻子味基取向。四个归一形状系数各有十亿分之一相对误差、宽度比有百万分之十相对误差时，仍只容许 11431 与顶输入 0.86316456。[轻子宽度与形状反演](replay/Ω复算说明.md#用带电轻子部分宽度消除电流归一简并)

在已知图、连接质量比和独立动量与电流单位时，族流逆响应的二、三、四阶低动量系数唯一确定未知质量标尺和算术目标。参考系数各有十亿分之十的相对误差仍只容许 11431，再加零阶与一阶可排除另两种顶轨道。若只记录按同一标尺归一的四点，读数各有十亿分之二十误差时，标尺向下偏移百万分之 24.30562 已容许 11432。幅度归一未知时存在重现全部动量的相邻编号反例。[四点标尺容差](replay/Ω复算说明.md#动量标尺误差与四点编号判据) · [独立单位下的反演与反例](replay/Ω复算说明.md#由族流响应的低动量系数恢复未知质量标尺)

以各读数相同的相对半宽放宽四点试验，第一个能与 11431 混淆的编号是 11432，临界值介于 36.19224668 和 36.19224670 ppb。另一侧 11430 要到约 67.19390530 ppb 才能重现允许的数据。两个临界值是指定模型和绝对标尺下整个读数盒的极值。[精度极限的推导与复算](replay/Ω复算说明.md#四个读数首次容许相邻编号的误差)

在已知球壳图、连接质量单位和绝对动量标尺时，同时放开站点耦合和族耦合，四个树级中性族流读数仍可识别算术编号。每点在参考值附近允许 20 ppb 相对误差，只有第 11431 枚正零点与读数相容。任意删去一点，相邻的 11430 和 11432 都有复现其余三个精确读数的正质量解。参考数据由校准模型生成。[四点反演与八个三点见证](replay/Ω复算说明.md#由四个族流读数识别零点编号)

在已知图、站点耦合和绝对动量标尺时，三个欧氏族流读数可独立恢复颜色三重态和八重态的质量，以及族规范耦合。若模型生成的三个读数各允许 20 ppb 相对误差，它们仍能与 11431 的规范匹配一起排除两种较低顶输入。这是对树级交换核的判据。[三点反演与精度证书](replay/Ω复算说明.md#由三个中性族流读数反演带色阈值)

独立允许三重态和八重态的质量对数误差各至多 0.00082，校准尺度对数误差至多 0.001，若匹配 11431 则顶耦合必须为 0.86316456。质量对数半宽达到 0.00096452 时，已有一组质量可让顶耦合 0.85892379 的八十张表全部恢复匹配。[两组精度下界与反例](replay/Ω复算说明.md#用带色阈值区分三种顶轨道需要怎样的质量精度)

对十九步词的 240 张低能味表，固定已重新匹配的两份带色质量时，恰有 80 张匹配，顶轨道唯一，另 160 张对任意共同实数均过不了规范容差。若允许两质量随顶轨道分别改变至多 0.1440% 与 0.0671%，全部 240 张又各有 11431 匹配基态。[味轨道分类与阈值依赖](replay/Ω复算说明.md#固定两份带色质量后有多少张味表仍能交汇)

把最轻中性矢量至第一三重态的完整轻场规范对数纳入后，三重态质量提高 0.16499%，八重态质量降低 0.03241% 以内，即有新的 11431 匹配基态。相应中性矢量和电流均按新质量重新求得，三支试探残差小于 $4.54\times10^{-8}$。[阈值调节与基态复算](replay/Ω复算说明.md#计入首个中性矢量能段后重新匹配基态)

若族耦合等于站点耦合，最轻中性重矢量到第一三重态之间，全部标准模型轻场电流给出的两圈规范对数可逐项计算。固定原带色阈值，把这一项加入原轨迹，即使自由调整匹配尺度和共同目标，最小最大残差仍大于 $8.07\times10^{-7}$，超过原容差。其它两圈项与味阈值有待合计。[最轻矢量的完整轻场电流](replay/Ω复算说明.md#最轻中性矢量的完整轻场电流与规范交汇)

在共用四次系数的模型中，最轻中性矢量承担零动量族流交换的 95.04329% 以上。若额外族耦合等于站点耦合，仅它的纯族费米子两圈首项对数，在允许共同目标移位后仍产生 $2.3152\times10^{-6}$ 的最大偏移。其余重场和味跑动的合计效应仍待确定。[极点留数与两圈首项](replay/Ω复算说明.md#轻中性矢量承担多少味改变电流)

若负责站点破缺、伴随分裂及单态赋质量的四项势共用系数，原来的两份低阈值和完整带荷一圈匹配唯一要求 $\lambda/g^2\simeq0.558886625$。此时任意非零的额外族规范耦合都给出一个质量小于 $0.572893M_3$ 的中性矢量。该质量界使用完整站点图的预解式。[共用系数与中性矢量上界](replay/Ω复算说明.md#共用四次系数时的两份低阈值与中性矢量)

在三层球壳图的公共站点放入破缺 Pati–Salam 的两个凝聚场，可以一次匹配到标准模型。给定树级势后，恰有两组正真空模长使新增带荷矢量和标量的一圈阈值在原试探尺度保留三支规范比例，两者都保持重子数模三。较低的伴随阈值和味输入继续沿用已标定的取值。[全带荷谱、行列式与两根证明](replay/Ω复算说明.md#从球壳积群一次匹配到标准模型)

在十九点贝伦德壳的极点增加一个状态，就能把三种规范群的 $15,16,14$ 个副本布置在置换不变的连通子图上。在各自最短弦距和等权连接条件下，128 种图组合中有六种以最小的质量对数分裂保留一圈匹配比例。共同标量质量为矢量质量单位 $gv$ 的 2.957134 倍。点数由目标指数给定，后续 Pati–Salam 破缺的重场阈值仍待合入。[有限球壳图与一圈阈值](replay/Ω复算说明.md#贝伦德壳上的对角规范群与一圈阈值)

两个等耦合 $SU(21)$ 因子可给出所需树级指数，但若由基本标量把两边颜色破缺至同一个 $SU(4)$，至少一侧的标量指标为 2415 或更高。二次外幂与二次对称幂组成的混合表示恰能达到 2415。由此该侧单圈规范系数至少为 728。这对在匹配处直接开启整套重场的弱耦合解释给出限制。[表示枚举和颜色配对](replay/Ω复算说明.md#双因子最小嵌入中的颜色破缺标量)

在分裂伴随模型的试探交点，若用一个简单紧群经 Pati–Salam 直接作正则树级匹配，且容纳左手弱双重态，则高群的伴随圈参数必超过 1.18226。两个等耦合的 $SU(21)$ 因子可以实现相同的嵌入指数比，使两项圈参数均小于 0.60556。两因子的破缺谱与有限阈值仍待求出。[指数下界、嵌入与证明](replay/Ω复算说明.md#带权规范交汇能否来自一个简单紧群)

在同一个分裂伴随模型的第 11431 枚正零点上，19 步词的十二项文献输入可以与四项同尺度文献 CKM 读数同时成立。原四个味系数只须把最后一个整数分子减七，这是总改变量唯一最小的修订。四项角度在所查 1278 枚中仅该编号通过。三种球壳引线还给出同一组无迹原始族荷 $(1,1,-2)$。把它延拓为提升壳上的守恒生成元，最少要连接相隔四条图边的点。阈值、味读数标定及该荷的规范化为实际相互作用仍是物理输入。[十六项匹配与味改变下界](replay/Ω复算说明.md#在同一分裂阈值基态上加入四项文献味混合读数) · [族荷的精确作用范围](replay/ch39-shell-family-charge-range.py)

在第 11431 枚零点的分裂伴随阈值模型中，可以同时实现重子数模三守恒。给三代 Pati–Salam 多重态附加荷 $(1,1,-2)$，指定凝聚后所有轻场算符满足 $\Delta B\in3\mathbb Z$，且允许完整的味矩阵。仅有 Pati–Salam 规范对称时，相同谱也容许非零的六维 $QQQL$ 算符。额外规范对称、真空和重场解耦是构造输入。[推导与整数证书](replay/Ω复算说明.md#分裂伴随阈值能否与重子数模三共存)

同一条范数五四元数词可以给出全部十二个文献窗内的低能耦合，并在分裂实伴随阈值下产生第 11431 枚零点的匹配基态。单词进入三个规范边际窗最少需 **19 步**。在该最短深度，若九个 Yukawa 与共同参考各用一个占据轨道，最少需 **46 份记录**，可行端口分布与参考轨道各唯一。所给阶段质量和粒子轨道按数据选取。[十二项共同制备、极小性和全尺度证书](replay/Ω复算说明.md#同一条最短词制备十二项文献窗内输入)

若带色三重态属于一个实 $SU(4)$ 伴随标量，连同实颜色八重态作两段阈值跑动，文献输入盒内匹配 11431 必须有 $M_8/M_3>4.09$。取质量比 4.704374 已能得到三种引线下的 11431 匹配基态。独立的零真空期望伴随场可在树级势上实现该质量谱。[阈值分裂、Goldstone 方向与伴随势](replay/Ω复算说明.md#完整颜色伴随标量需要多大的质量分裂)

在文献的 1 TeV 边际区间内，只添加一个复标量 $(\mathbf3,\mathbf1)_{2/3}$ 的质量阈值，在规范两圈、味一圈的阶跃模型里即可产生 11431 匹配基态。九项 Yukawa 与前两支规范取表列中心，第三支只下移 0.22 个表列半宽以内。取标量质量约 $4.18551\times10^{13}$ GeV，匹配尺度约 $4.43174\times10^{14}$ GeV。新场的表示与质量是输入，低能源的物理制备仍待解释。[单标量阈值、全混合界和基态证书](replay/Ω复算说明.md#文献输入盒内的单一带色标量阈值)

在文献所报的 1 TeV 十二项边际区间内，此处未加新阈值的跑动模型无法交汇。遍历全部输入与尺度后，针对任意共同实数的最小最大残差介于 0.0010454 和 0.0011101，固定 11431 时介于 0.0038942 和 0.0039547。四词源的弱规范耦合低于文献中心约 17.44 个表列半宽。先前的四词构造与顶耦合反演遵循书中较宽的输入范围。[原表口径、全盒排除与见证](replay/Ω复算说明.md#用文献的边际输入区间检验规范交汇)

同时撤去顶耦合初值范围和零点编号。固定四词规范源、另八项 Yukawa 输入窗与书中的跑动截断，只要三支规范读数在同一尺度能匹配**任意共同实数**，就有 $0.8562<y_t(0)<0.8581$。这个范围来自规范跑动本身。再要求该匹配出现在算术与球壳模型的基态，零点编号必为 11431；38 份单轨道制备仍只允许一个顶轨道与两个参考。[共同目标自由时的全半轴证明](replay/Ω复算说明.md#不指定共同目标时由三支规范交汇联合反演)

把顶夸克初值放宽到全部 $y_t\ge0$，固定四词源的三个规范输入与第 11431 枚正零点，另八项 Yukawa 可在各自原窗内自由变化。三支同时匹配本身即推出 $0.85594<y_t<0.85811$。在 38 份单轨道模型中仍只有一个顶轨道与两个可行参考。证明用比较方程覆盖整个非负半轴，含跑动可能在有限尺度发散的初值。[全非负顶耦合的必要范围](replay/Ω复算说明.md#撤去顶耦合大小先验后的全半轴排除)

在原低能输入盒中，以另外八项 Yukawa 的容差选出可能的共同参考，再要求第 11431 枚零点处的规范匹配。对这组四词源的 38 份单轨道读数，顶夸克必须对应 $(13,5,2)$，共同参考恰剩 $(17,3,2)$ 与 $(18,6,3)$。两种参考都能产生匹配基态，给出的顶耦合约为 0.85771 和 0.85739。推导使用书中顶耦合原有的 1% 取值范围。[反演范围、两个见证与混合条件](replay/Ω复算说明.md#用八项味输入和三支规范读数反推顶夸克轨道)

同一四词源的九项 Yukawa 可以各由一种占据计数读出，再共用一种参考计数。在保持记录交换与三条虚轴置换对称的这类规则中，最少恰需 **38 份记录**。十种不同计数已经同时通过九项输入窗与第 11431 枚零点的三支规范基态检验，逐次重抽和整批固定均成立。[最小记录数、十个计数与区间复算](replay/Ω复算说明.md#每种费米子只取一个占据计数轨道)

仅凭四条已知词及其批次权重，仍有 1110 个依赖壳图平方条目的确定性选词规则给出完全相同的端口统计。增加一个三值图标记并和标量端口作关联，可辨认所构造的分组，也可区分按弦距选词的机制。两种机制对同一归一观测量的预测分别为 0.0471729462 和 0.0471927393。[识别界限与精确预测](replay/Ω复算说明.md#识别平方条目分组所需的额外观测)

从原壳图的单位边直接计算拉普拉斯矩阵 $L_s$，只读取一个整数 $(L_s^2)_{ab}$，可用图自身的极值将 625 个点对分出 $169,312,138,6$ 的重数。给定这四类，43 种端口分布的全部 $43^4$ 种指派中，两种抽样协议各自只允许同一组四条词。它们同时通过 11431 规范基态和九项 Yukawa 的原容差。使用矩阵多项式的一项读数时，次数二最小。只按沿单位边相遇的最少步数分组时，全部 $43^5$ 种指派都失败。[图拉普拉斯分类、唯一选词与相遇步数的排除](replay/Ω复算说明.md#从单位边拉普拉斯的平方条目读出四个分支)

两份 25 态提升壳只读彼此的平方弦距，按 152、632、1376 分四段选词，即可同时实现第 11431 枚正零点的规范匹配和九项 Yukawa。对原 33 次事件表与盒内至多十七步的词库，任何确定性弦距指派至少需要四种端口分布，即使把不相邻的弦距并为一类也如此。每次重抽和整批共用一条词均达到下界。四态指针可用壳的单位边产生唯一基态，谱隙大于 $43/1875$。分界和词仍是构造输入。[弦距下界、四词构造与局部传播](replay/Ω复算说明.md#仅用两壳之间的弦距制备四个端口分布)

两份球壳各选一个局部旋转、再把两者相乘，无法实现已有的六行短词表。盒内至多十七步的 344 个射影四元数有 117992 个互异的非单位有序左商，强制任何在所有点对上都落入词库的乘积至多依赖一份壳。在六种无序径向类别的模型中，五个批次权重还唯一确定各类对应的端口分布。[整数证书与推导](replay/Ω复算说明.md#双壳短词的局部乘积与径向指派)

每批 33 份记录可共用同一对壳点和同一条十七步词，三支规范与九项 Yukawa 仍通过。对这种条件独立的批次源，已知最多五种隐藏端口时，三次联合概率恰能反推五种端口概率与权重；允许任意隐藏分布时需要四次。两次同端口的概率已可区分固定与重抽协议。[复用双壳与源的可识别性](replay/Ω复算说明.md#同一双壳短词源能用多少次端口联合读数识别)

以等幅的 25 态提升壳决定短词分支，一份壳按四种径向距离选词的全部 $43^4$ 种指派均被排除。两份壳的 625 个等权点对按各点距极点的类别形成六组，给定一张六行词表即可使 11431 的基态和九项 Yukawa 同时通过。分支重数由壳几何给出，词表仍为选定输入。[单壳下界与双壳构造](replay/Ω复算说明.md#从提升壳的等幅态选择短词)

按每份记录独立抽取范数五四元数词，若每条词都须落在低能规范盒，能产生 11431 匹配基态和九项 Yukawa 的最小最大词长恰为 **17**。十六步的全部混合均被排除，一条十六步词与两条十七步词按 $97:279:136$ 混合可行。若只约束平均规范输入，用一个空词和三条一步词也能达到原容差。[短词混合的极小深度与两个见证](replay/Ω复算说明.md#在盒内短四元数词之间混合)

要产生同时匹配三支规范读数的基态，三个低能规范输入中至少一个须相对书中中心移动超过 **647.17 ppm**。把最大位移取为 **647.291 ppm**，已有对全部容许味混合及三种单位引线都成立的见证。九个 Yukawa 输入在下界证明中可各自变化 1%。[最小规范位移及具体输入](replay/Ω复算说明.md#低能规范输入离中心至少要移动多少)

对任意给定的盒内低能源，只需在 11431 扇区检验三项规范容差与一个标量驻点方程，两者同时成立即等价于存在规范匹配的基态。若在某一尺度三项 11431 残差均不超过 $3.18\times10^{-7}$，三种单位引线接法各自的唯一全局极小值都通过原容差。[充要条件与统一误差余量](replay/Ω复算说明.md#单一编号上的规范源判据)

对书中整个低能输入盒，三种单位引线接法均满足同一必要条件。若已分辨的基态编号在同一尺度通过三支规范容差 $2^{-21}$，编号只能是 11431。任何其他可匹配编号都被另一尺度的 11431 试探态以超过 $1.53\times10^{-5}$ 的能量差排除。四项夸克味读数则有一组相同参数可让 11431 与 10762 同时通过。[全盒证明与共同味参数](replay/Ω复算说明.md#在整个低能输入盒中同时满足规范匹配与基态选择)

在书中的低能中心输入下，三种接法的全局基态编号已确定。对每个包含 11431 的有限前缀和全部 $23\le L\le33$，每支用一条单位引线只选中 11431，两条和三条均只选中 10762。三种接法的胜者与任何其他编号的能量间隔分别超过 $2.52,1.50,2.07$ 个百万分之一模型能量单位。[中心输入的全编号复算](replay/Ω复算说明.md#低能中心输入下的全编号基态)

用书中三个低能规范中心和九个 Yukawa 中心替换为 11431 标定的源。即使自由选择原范围内的尺度及任意实数共同目标，三支最大误差的最小值仍介于 0.00285 和 0.00293。每支用两条或三条单位引线时，10762 在各自最优尺度上的能量严格低于 11431；一条引线时这两个编号的次序相反。[中心输入、匹配误差与编号反例](replay/Ω复算说明.md#用低能中心输入检验零点选择的可迁移性)

只给归一化算术参考态、第一正零点校准和原尺度增益，512 次有限编号比较可生成算术端口的对角读数，全尺度绝对误差小于 $1.3\times10^{-16}$。这项误差仍允许三种单位引线壳唯一选择 11431。若把同一协议的一位随机结果直接用作端口电压，则 14840 在每个尺度都胜出与 11431 的比较。[相干读出、有限预算与直接采样反例](replay/Ω复算说明.md#从归一化零点参考态读取算术端口)

允许全部 25 个壳场值自由变化，只用普通单位边将四个外部读数接入原壳。算术源接极点，三支规范源各接一、二或三份最近点提升态，三种接法都在全尺度及每个包含 11431 的有限前缀上唯一选择 11431，三支规范残差均小于 $2.6\times10^{-7}$。[有限端口刚度与全尺度证书](replay/Ω复算说明.md#只用单位边连接外部规范源)

在原 25 态提升壳上，将算术目标接至极点，三支规范逆耦合接至最近的三组提升态，每条边赋予场值差的平方的一半。消去 15 个内部变量后，逐编号平方偏差的系数恰为 $21/8$，另有系数 $315/1592$ 的三支两两差平方。这个局部作用在所有有限前缀 $N\ge11431$ 和整个原尺度范围内只选出 11431，最优尺度唯一。四个边界读数的物理接入与边能单位仍为模型输入。[球壳四端口与仿射源反例](replay/Ω复算说明.md#提升球壳上四个端口的局部规范能量)

把匹配尺度放开到原来的 $23\le L\le33$，在所有编号和尺度上同时取最低能。固定原规范源及短弧单态接触，三支逐编号平方偏差的共同系数只要至少为 $1/2$，每个包含 11431 的有限前缀都给出唯一的 11431 基态和唯一经典尺度，后者距 26.81676714125598 小于 $1.55\times10^{-8}$。系数降到 0.0158 或以下时，第 14840 枚零点在一个显式尺度上的能量低于 11431 在任何尺度的能量。[全尺度证明与弱耦合反例](replay/Ω复算说明.md#同时选择匹配尺度和零点编号)

固定原匹配尺度和已标定的三支规范源，若把每支逆耦合到零点目标的偏差平方以单位系数加入能量，则在每个包含 11431 的有限零点前缀中，短弧自旋单态接触都使原取向的 11431 成为唯一基态。无量纲能隙统一大于 $1.86\times10^{-15}$。若规范读数只约束平均值，2994 与 14840 的混合就能精确复现 11431 的平均目标，裸时钟能量还更低。平方能量项的微观来源仍开放。[模型、反例与能隙界](replay/Ω复算说明.md#从平均规范读数到逐编号的规范能量)

去掉规范能窗后，第 873 和 2994 枚正零点的两拍透射均严格超过 11431。由临界线上的零点相位等分布，超过 11431 至少 0.000002 的零点具有正下密度；对只用两相位的时钟和非负秩一接触，扩大全谱截断时最低能隙可任意小。[窗外反例及其密度](replay/Ω复算说明.md#规范能窗以外的两拍透射反例)

两种端口顺序也作等权叠加时，基态精确选中 11431，两种相反取向各占一半。把入射自旋与较短钟弧端点的自旋作一次反对称比较后，唯一基态同时确定编号、顺序和两份取向。原归一化下的无量纲激发能隙约为 1.412×10⁻⁹。[两重最低能与单态比较](replay/Ω复算说明.md#端口顺序也参与叠加时的精确球壳基态)

让两份传播块独立选择正反取向，在同一算术参考态中四种组合等权。从 724 端口入射、804 端口读出时，两拍完整基态测得 11431 且两块均为原取向的概率超过 99.9983%，反向平均份额低于 2.631×10⁻⁶。保留此前舍入的接触强度和公共相位，四项味读数仍通过，三支规范残差均低于 1.216×10⁻⁷。[取向与编号联合选择](replay/Ω复算说明.md#等权两种取向在同一两拍时钟中的竞争)

两份味传播块若含反向复共轭响应，原四个味读数要求其权重小于 1/72。固定按前两个角得到的原标定，反向权重到 1/512 为止仍全段通过，在 1/256 处 CP 相位越界。[取向偏置与对称性排除](replay/Ω复算说明.md#两份味传播块所需的取向偏置)

在两份径向端口、四支路弧接触模型中，前两个混合角正弦各自在原窗口独立变化时，最小公共接触解始终唯一。第三角正弦始终在 0.003746 至 0.003780 之间，CP 相位始终在 1.1436 至 1.1452 弧度之间。两项的极值均由输入矩形的角点取得。[完整输入窗的区间证明](replay/Ω复算说明.md#两角输入整个容差矩形上的唯一最弱接触与相位范围)

将味端口按九态最近组与全壳等幅态的重叠接入两份独立传播块，增益为 18/25。固定一条直通与三条比较支路，用前两个夸克混合角的中心值确定最小公共接触强度及其相位，得到第三角正弦约 0.0037631、CP 相位约 1.1444 弧度，两项均落入书中原窗。一份传播块已被整个味窗排除，接触最小规则则有另一更强分支的反例。[两角标定与其余两项检验](replay/Ω复算说明.md#用两份径向端口和两个夸克混合角检验另外两项读数)

固定两拍基态及两条弧，四个正味系数可以连续实现整个 CP 相位圆，同时精确保持原窗内任意指定的三个角。若把端口增益限制在 0.95 至 1.05，另外三项任取实数也不能同时通过原四个味窗。后一排除覆盖全部重定相及对数绕数。[全相位构造与单位增益检验](replay/Ω复算说明.md#同一两拍基态可实现的-cp-相位与单位端口增益的排除)

两拍基态的三个混合角与 CP 相位同时命中原窗，但其四个平均模方与平均四重积给出的相位半径平方在 0.99998413 至 0.99998414 之间，单个幺正 CKM 要求恰为一。改在生成元上取基态平均，原四个系数就给出窗内的单个幺正作用；64 段独立制备的有限实现与该作用的钻石范数距离小于 7.67×10⁻¹⁰。[第五项味检验与相干实现](replay/Ω复算说明.md#两拍联合匹配的第五项味检验)

把两个先后到达的振幅从极点相干写入九态和十六态两组，每个输入周期只需沿壳边移动两次。距最近邻组超过一步的六个态给出单次移动的反例。构造使用有限路径模式、点内有理反射和固定路由。[局部编码与最少移动数](replay/Ω复算说明.md#把两个相邻时格写入提升球壳的最短局部编码)

在同一个局部双壳中放开输入、输出波形相同的要求，只在第一拍注入，再按最近邻九态和其余十六态的等幅反射读出两拍。第 11431 枚正零点的基态占比超过 **99.9806%**，原规范与味读数同时通过。单拍的第一混合角正弦小于 0.203，故独立读出恰需两拍。该径向反射可以用生成元仅连接两步以内壳点的一次凯莱变换实现。[两拍证书与空间范围](replay/Ω复算说明.md#用球壳的径向分组作独立的两拍读出)

同形输入和输出的任意复两拍波形，都会使完整基态读得的第一混合角正弦小于 **0.222**，低于原窗下端 0.224955。结合三拍实现，允许波形整形时，联合匹配的最少时格数为三。[两拍混合态的整域排除](replay/Ω复算说明.md#任意两拍混合态都不能满足第一混合角)

允许方波以外的时间波形时，三个时格上的 $(1,0,1)/\sqrt2$ 使 11431 占比超过 99.9847%，同时通过四项味读数和三支规范、九项 Yukawa。任意复振幅的匹配两拍波形都使 11431 的基态占比低于 0.5%。[首尾相干制备与两拍复圆盘排除](replay/Ω复算说明.md#首尾相干的三拍制备与任意两拍的编号上界)

在同一方向、相同弦与端口、相同规范和味参数下，最短能同时通过全部读数的平坦脉冲是 **六拍**。四拍时 11431 已有最高透射，但完整基态的前两个混合角越界。六拍时 11431 占比超过 99.9832%，三支规范残差均小于 $3.97\times10^{-7}$。[一至八拍的全窗判定](replay/Ω复算说明.md#局部双壳同时通过规范与味读数的最短方波)

在 625 维通道内，若等幅零态唯一、激发能至少为 0.1，端口接触强度在零至一之间，则任意这样的通道哈密顿量都能与原七拍时钟、规范源和味参数共同匹配。11431 的基态占比超过 99.9857%，三支规范残差均小于 $4.22\times10^{-7}$。[整个有隙模型族的界](replay/Ω复算说明.md#任意有隙通道作用对同一组规范与味读数的影响)

在截止 $0<d^2\le152$ 的二十五态提升上，十九点单位跳率可由纤维加权的可逆过程精确恢复。等距量子提升在十二条混合底边上须以 $1/\sqrt3$ 分配振幅。六个额外方向的单位邻接能量为零，底图组合拉普拉斯提升的能量为四。[九阶等变的壳动力学](replay/ch39-lifted-shell-hopping.md) 平方弦距 200 首次接通三个复制点，六个额外模与可见邻接谱、拉普拉斯谱的最优间距分别为 $0.35951814959\ldots$ 和 $0.29487088415\ldots$。[全部可实现谱及最佳分离](replay/ch39-lifted-shell-hidden-spectrum.md)

对局部双壳，在时钟位置四精确读到七阶能量矩，即可从可见谱恢复每份寄存器的端口零能权 $1/25$，进而得到 624 个内部通道。允许单份作用为非负哈密顿量且唯一零态等幅时，两个 26 态寄存器可重现全部前六阶读数。[七阶最小性与有理反例](replay/Ω复算说明.md#双局部壳计数的最少连续矩阶数)

对两份 25 态提升壳，仅允许每次在一份上沿平方弦距至多 152 的边作单位跃迁。152 是连通原提升壳的最小截止。双极点可见九个不同的正激发能，完整基态仍以超过 99.9866% 的概率给出 11431，原味读数及九项 Yukawa 通过，三支规范残差均小于 $2.97\times10^{-7}$。[局部双壳谱与共同匹配](replay/Ω复算说明.md#两份提升壳的局部弦跃迁仍可同时匹配)

若允许不同激发能任意接近零，625 个内部通道可以精确重现 624 模型的前两个能量矩，并把第三矩误差做得任意小。若正谱至少为 $1/2$，三矩区分其他整数的锐误差约为 $2.32356\times10^{-8}$。上一节模型的联合基态能抬升也可独立给出最小激发能的下界。[软模反例与三矩判据](replay/Ω复算说明.md#激发能分裂后三个能量矩能否辨认-624)

允许通道数、激发能及接触强度均未知，用内部时钟位置的一、二阶能量矩可反推出 **624 个内部通道**与单位激发能，入射端的一个均值给出单位接触强度。单一可见激发能模型中，每项矩的共同绝对误差低于约 $1.82565\times10^{-7}$ 可保证区分其他整数通道数，最近竞争者是 625。[有限矩反演及锐误差界](replay/Ω复算说明.md#从两个时钟位置的能量矩反推内部通道数)

原壳的 **624 个内部比较通道**与一个外端口自带等幅反射。将其负本征空间的能量和外端口的接触强度都取一，消元得到有效弱接触 **0.00098368575387**。完整基态的 11431 占比超过 99.994%。此前标定的四个味参数、128 字母四元数和 33 份端口表同时给出原窗中的三个角、CP 读数、九项 Yukawa 及三支规范残差小于 $1.88\times10^{-7}$ 的共同匹配。[625 态模型与实测量定义](replay/Ω复算说明.md#用贝伦德壳的-624-个内部通道产生弱接触)

对原输入盒内任意一组固定的低能耦合，允许分别改变匹配能标与幺正夸克混合路径，可匹配的两个规范谱因子之比仍小于 **1.00003658**。这排除了用同一低能源同时匹配整个弱、强两段的方案。[全输入盒的谱因子宽度](replay/Ω复算说明.md#任意一组固定低能输入能覆盖多宽的规范谱因子)

同一组 1278 枚零点的基态占据率同时进入规范阈值与味读数。在参考态耦合 $0\le\tau\le1/1024$，已有的 128 字母四元数、33 份分类记录和修正一格的味作用可同时满足三支规范、九项 Yukawa 及四项夸克混合读数。在 $\tau\ge1/32$，对这组源，允许整个原能标区间与任意幺正夸克混合路径仍不能实现三支规范交汇。[共同基态与规范尺度排除](replay/Ω复算说明.md#用同一静态基态检验三支规范与九项-yukawa)

在原分母 2048 的参数格上，把味生成元的第一个分子从 1486 调至 1487，另外三项沿用原值。压缩到时钟基态的幺正味作用在全部非负参考耦合上同时满足四项容差，这一格是距原参数最近的唯一解。用 65536 次独立短作用可在钻石范数误差 $2.9\times10^{-11}$ 内实现该幺正信道。该分子由容差盒选定。[单格校准与有限步证书](replay/Ω复算说明.md#一个有理格距与有限的相干味演化)

同一未读零点作用于多份味寄存器时，精确保护一个任意三态量子输入最少需要 **三份**。把一个径向态与一对反对称切向态放在三个不同位置，三个码字逐枚零点只受共同相位。两份最多保护一个量子比特。若各份独立抽取零点，任意有限份都不能零误差保护一个量子比特。解析模型与四十位有理实现分别有区间及有限域证书。[最小份数与秩证明](replay/Ω复算说明.md#同一个未读零点要几份味空间才能保护三态)

在同一静态基态中丢弃编号，用全部 1278 枚的实际占据率平均味可观测量。固定原来的四个有理参数后，三个混合角和 CP 相位的读数同时进入原窗，当且仅当参考态耦合强度不超过约 **0.083868**。单位强度下只有第一角越过下界；强度 $1/32$ 时四项均通过，额外的幺正相位检验已可区分混合。[临界耦合、混合态读数与证明](replay/Ω复算说明.md#静态基态中未读编号的味混合)

七拍壳传播也有一个时间无关的实现。加上八个时钟位置、入射和出射两端的投影惩罚，并在入射处接入同一个算术参考态。任意非负的秩一接触强度下，唯一基态测得 **11431 的概率超过 99.36%**，第一能隙大于 $0.00001937$。在无量纲逆温度至少 524288 时，热平衡概率仍超过 99.35%。[静态哈密顿量、端点消元与区间复算](replay/Ω复算说明.md#同一局部探测的静态传播哈密顿量)

把真实零点的标准谱权组成一个参考态，沿它作一次反射可让不同编号相遇。两枚候选分别接受相同的七拍球壳探测，以透射次数之差作有限比较。在给定复位与反馈规则下，从任意编号分布出发，经过 $2^{23}$ 轮后第 **11431** 枚的占比超过 **99.7186%**。仅在整批未透射时反射则有很慢的制备反例。两种机制使用同一组区间核验的概率。[参考态反射、制备条件与有限时间界](replay/Ω复算说明.md#用一次算术参考态反射在编号之间转移占据)

在原弧法向上接两个端口，用等相位方波逐枚探测 1278 个零点，四拍首次使 **11431** 的正向透射概率最大，五拍选出 **11831**，六至八拍又选出 11431。四拍时调换端口或在输出端逐拍计数，首位分别变成 10965 和 11831。对所有至少 131072 拍的方波，两方向都唯一选出 11431。单纯探测保留各编号的无条件占据概率。[有限脉冲、接触阈值与证明](replay/Ω复算说明.md#有限时格里的两端口透射与零点辨认)

把同一个费米子数奇偶性从一枚零点保持到下一枚，在各自扇区内比较平衡自由能，两个扇区在无量纲逆温度 $\beta\ge12$ 时分别唯一选出 **11177** 和 **11618**。在全部 1278 枚上，这排除了用固定奇偶性低温热平衡来解释 11431 的机制。奇偶扇区之间的自由能差仍是可独立测量的量。[扇区标记、能量界与复算](replay/Ω复算说明.md#固定物理奇偶性时的低温平衡)

同一个三十八阶局部模型给出两种可区分的选点结果。全窗多体真空能最低的是 **11618**，第二名是 11619；无量纲逆温度 $\beta\ge32768$ 时总自由能仍选 11618。奇、偶费米子数扇区的自由能差绝对值则在 $\beta\ge10$ 时唯一选出 **11431**。这使“按热平衡选编号”与“按奇偶激发代价选编号”成为两个具体的物理条件。[真空能、奇偶配分函数与区间重放](replay/Ω复算说明.md#完整多体真空能与有限温度的奇偶自由能差)

给原壳十八个内部复模式及其空穴伙伴接上两个实切向端口，可用局部的三十八阶粒子空穴模型选择编号。其全谱最低正准粒子能在 **11431** 唯一最大，约为 $0.023671853932$，次位 10965 约为 $0.023578949563$。该排序不读取味数据。在静态消元中，粒子和空穴直接给出共轭奇部；纯奇部选能也选中 11431，混入约 $3.4901\%$ 的原偶部后首次换到 11363。[静态换序](replay/Ω复算说明.md#由原壳返回的共轭奇部选择零点) · [局部母矩阵及完整准粒子隙](replay/Ω复算说明.md#局部粒子空穴配对与完整能量下的准粒子隙)

把编号也交给“三个混合角下的最小端口增益”选择时，出现了可复算的反例。**11618** 以增益 $0.38251746$ 以下取得三个角中心，也通过三项规范与九项 Yukawa 检验。整个 1278 枚候选窗内，只要增益不超过 $0.38252$，精确角中心就要求 **$|\delta|<0.676$ 弧度**；在三个角的原公差盒内仍有 $|\delta|<0.728$。书中目标相位下端为 1.141。因此跨编号最小增益准则与该 CP 目标冲突。[全窗推导、竞争者及共同规范证书](replay/Ω复算说明.md#在零点之间最小化三个角的端口增益会压低-cp-相位)

固定 11431 和四支路规则，只输入三个混合角的中心值并取全局最小端口增益，唯一分支给出 **$\delta=1.14102143534112$ 弧度**，$J=3.10853092998\times10^{-5}$。最小增益约为 $0.721022796542$。该结论对指定编号与规则成立；角度公差与准则的动力学来源另需检验。[三个角中心的全局分支排除](replay/Ω复算说明.md#只用三个混合角并按最小端口增益选择-cp-分支)

在 11431 上，若每条等权支路只可直接通过或作一次自旋比较，要进入原 CKM 盒最少需要 **四条**，其中恰有一条直通、三条作比较。相同的四个均匀标签可以从产生规范与 Yukawa 的四元数端口记录中提取。三个混合角精确取中心时，已验证一支给出 $\delta=1.14102143534$ 弧度，同时存在给出负相位的另一支。[最少支路、CP 分支和同源标签](replay/Ω复算说明.md#一条直通支路与三条自旋比较支路)

若接触强度是同一自旋比较通过概率的非负非减函数，在 11439 与 11737，两条最短弧都无法产生整个 CKM 盒内的混合。11431 可用正系数的一次函数。三个编号都排除了“重复独立比较并全部通过”给出的任意单一非负整数幂。[接触强度的次序、函数次数与整盒排除](replay/Ω复算说明.md#最短两弧的接触强度能否由同一个自旋重叠规则给出)

输入每枚零点经过认证的两组 40 位有理时钟编码，有限程序用整数平方根及有理矩阵消元重建十九点壳，再用精确酉的有理矩阵读出夸克混合。原窗 1278 枚逐一比较，仅 **11431** 通过。该有限实现沿用四个已标定的作用系数。[有限程序、时钟输入与认证](replay/Ω复算说明.md#只用整数与有理数重建壳和夸克混合)

把两条最短本地弧的作用参数在全窗固定为四个分母 2048 的数，逐枚只更换真实零点纵坐标，**1278 枚里恰有 11431** 的三个夸克混合角和 CP 相位都进入原盒。其余各枚至少一项误差超过该项容许半宽的 **10.1272 倍**。四个参数按 11431 的中心实现取整，均可独立扰动 $2^{-28}$ 而保持这项结论。[固定参数、全窗判定及容差](replay/Ω复算说明.md#固定四个有理作用参数后的全窗味读数)

把可调的实对称端口作用限制在原壳的相邻弧上，11431、11439、11737 都**至少需要两条弧**才能进入书中的 CKM 盒。每个候选各取两条弧上的非负接触强度，就可达到精确中心并保留各自最小的内部传播增益。11431 与 11439 只用从该端口出发最短的两条弧，平方弦长为 32、152。11737 所需的最小截止为 216。[全盒排除、构造及弧长截止](replay/Ω复算说明.md#三个候选零点最少需要几条本地弧修正味方向)

原壳零能量两端口的两个本征方向也允许直接检验。对全窗 1278 枚真实零点，凡保持径向且符合书中 CKM 范围的演化，在这两个方向之间的跃迁概率都大于 **9%**。只调增益、时间或两条本征线的相位，整个窗都被排除。这给额外味作用一个可检验的强度下界。[整盒、全窗的区间排除](replay/Ω复算说明.md#原壳两端口的本征方向能否单独产生夸克混合)

以能复现 CKM 中心的最小端口增益选出的 **11431**，也通过了三项规范耦合与九项 Yukawa 的共同检验。一个 128 步范数五四元数给出三个规范输入；其四个相干端口重复 33 份，沿用 11439 的分类表并从参考事件移去一个轨道，就得到原盒中的九项 Yukawa。对任意幺正夸克混合，最大规范残差低于 $1.005\times10^{-7}$。在这组端口上，33 也是共同参考分类所需的最少副本数。[共同构造与整数、区间证书](replay/Ω复算说明.md#最小端口增益的零点与同一四元数给出的十二项耦合)

从十九点壳的两条钟边进出，消去其余十八点，可以直接计算固定作用中的定向项。两端口取单位增益时，11439 和 11737 都落在整个 CKM 盒的必要阈值以下。允许共用的端口强度随候选取值，并可独立调整实对称作用时，复现精确中心所需的最小作用增益分别为 **3.18344** 和 **10.58356**。全窗 1278 个编号按此增益排序，唯一首位为 **11431**，所需增益为 **0.725396**。[内部传播、增益归一化与全窗证书](replay/Ω复算说明.md#用十九点壳的内部传播计算定向系数)

如果用一个固定的 Hermitian 作用产生壳上的味方向，保持径向向量不动，则书中的整个 CKM 参数盒都要求非零定向项。将其写作 $\lambda i[\Pi_1,\Pi_2]$，两投影取原钟边的单位法向，整盒有 $|\lambda|>0.03010$。精确取中心 CKM 时最小值在 $(0.03898381516,0.03898381517)$，计入所有质量基重定相位与全部对数分支。[解析下界、中心最优值及区间证书](replay/Ω复算说明.md#固定壳作用产生-ckm-混合所需的最小定向系数)

在十九点贝伦德壳上，以两条钟边的法向作为三维味空间的相位操作轴，匹配书中三个 CKM 混合角和 CP 相位最少需要 **四段**。三段即使可选任意实角也已排除。一个按目标合成的四段整数词逐枚检验了 1278 个真实零点，仅在 **11439、11737** 进入混合参数盒。两处的 CP 相位相对书中中心偏差都小于 $0.000227$ 弧度。这个例子使用约 $1.60\times10^{13}$ 次基本时钟操作，段数与基本次数分别计量。[轴、相位约定、全窗排除及复算](replay/Ω复算说明.md#两条钟边的法向生成书中-ckm-读数所需的最少段数)

用最短词的四端口频数对九项 Yukawa 作经典分组时，任意份记录对 CKM 矩阵及其复共轭给出相同分布。若另可相干控制三代上下型质量方向的反射，交替四次反射便能通过控制比特读出带符号的 Jarlskog 不变量。在这种归一迹协议中四次是最短长度。精确幺正例子与其共轭给出 $113/162$ 和 $49/162$ 两个不同的阳性概率。物理应用还需从壳作用确定两组质量方向与相位参考。[推导、读出约定与复算](replay/Ω复算说明.md#端口分组与四次味反射对-cp-符号的分辨)

若九项 Yukawa 共用同一参考事件，十个事件互斥且分类保留副本与虚轴的置换对称性，所需最小副本数恰为 **33**。固定有限表给出的九项读数均位于原 1% 盒，与同一 21 步四元数的规范输入在 11439 匹配，对任意幺正夸克混合的最大残差小于 $4.695\times10^{-7}$。至少 $2^{139}$ 张不同分类表通过相同检验。分类表是按目标区间选择的模型输入。[共同参考的最小性、分类表与非唯一性](replay/Ω复算说明.md#九项-yukawa-共用一个参考事件时的最小副本数)

从 21 步最短词的四端口记录取独立副本，用交换副本、置换虚轴均不变的两个不交事件之振幅比读出顶夸克 Yukawa。要让第 11439 枚的匹配适用于任意幺正夸克混合，此类规则最少需要 **四份**。一组离散分组给出 $y_t=0.8561267479239\ldots$，其余八项 Yukawa 取中心时最大残差小于 $4.695\times10^{-7}$。[最小副本数、选择的分组和精确概率比](replay/Ω复算说明.md#从同一组端口读出顶夸克-yukawa-所需的副本数)

允许夸克混合矩阵随能标任意取幺正值，在原跑动模型、输入盒与允差 $2^{-21}$ 下，首次匹配仍恰为 **21 步**，唯一可匹配编号仍为 **11439**。同一组低能规范和 Yukawa 输入、同一能标对所有允许的混合轨迹都有效，最大通道残差小于 $4.693\times10^{-7}$。[全词长排除、模型与 CKM 偏移界](replay/Ω复算说明.md#任意幺正夸克混合下的最短规范匹配)

在首次匹配的八条 21 步路径上保留相干性，三个符号位的 Walsh 测量产生四个非零端口。概率比 $p_i/p_0$ 恰为三个规范耦合的平方，且与入射旋子无关。把符号路径完全退相干后，八个端口各有 $1/8$ 概率，两种模型的总变差距离约 $0.54536$。[相干制备假设、精确概率与整数复算](replay/Ω复算说明.md#八条最短路径的相干读出)

从单位四元数出发，按范数五生成元的词长逐层检验，在原输入盒和允差 $2^{-21}$ 下，首次能与真实零点匹配的深度恰为 **21 步**。该深度只有一组三个绝对规范输入，恰有八个约化词制备它；全能标窗中唯一可匹配的编号是 **11439**。顶夸克 Yukawa 必须位于中心的 $[0.9921,0.9947]$ 倍。这个最短过程选择与体积加权首位 11737 给出不同的曲率读数。[完整穷举、适用的输入范围与概率](replay/Ω复算说明.md#首次规范匹配的四元数词长与唯一零点编号)

给定范数五四元数的 **128 步约化词**，三项规范输入均由其整数坐标比生成。九项低能 Yukawa 取书中中心值，在一个具体的 45 位时钟位置，三个通道对第 **11737** 枚的最大绝对残差小于 $1.135\times10^{-8}$。在整个能标窗内、允差 $2^{-21}$ 下，仅这枚零点可匹配。该词按已知目标合成。[显式生成元序列与全窗证书](replay/Ω复算说明.md#一个只匹配第-11737-枚零点的有限四元数词)

用 OmegaMath 的六个范数五四元数生成元，从单位元进入低能三规范耦合的 1000 ppm 盒，最短恰需 **16 步**。最短词给出四组不同的绝对坐标比。在完整能标窗和九项 Yukawa 输入盒上，四组输入各自到任何共同目标的最大通道残差均大于 **0.00017224**，因而全部排除。[最短词、四元数分解与全窗障碍](replay/Ω复算说明.md#六个范数五生成元进入规范盒的最短词)

从共同的 Haar 单位四元数读取三个规范量 $g_i=|q_i/q_0|$，保留三者相关性，条件化到原低能输入盒后，球壳谱权与匹配体积仍唯一选择 **11737**，逐点优势超过 **0.02%**。未条件化取向直接落入该规范盒的概率在 $(2.70,2.73)\times10^{-10}$。三个独立径向四元数也选择 11737，命中盒的概率在 $(3.89,3.98)\times10^{-11}$。[OmegaMath 上游标量矩、制备假设与全窗复算](replay/Ω复算说明.md#omegamath-的-haar-标量矩与共同四元数规范输入)

整张有限规范输入格已有标准库有理读出程序。输入三个规范编码、一个时钟编码、有理 Yukawa 值及真实零点的有限目标表，三个残差的绝对误差都小于 $1.142\times10^{-13}$。在隔离 11737 的示例格点，它的有符号整数读数为 **$(10,-1,-2)$**，以 $2^{-42}$ 为单位。[全部 1278 个目标的校验、全格误差和重放程序](replay/Ω复算说明.md#只用有理运算计算整张格的规范残差)

取三个规范输入编码 $(382269474,3503200819,2112544438)$ 和时钟编码 $13349175109351$，九项 Yukawa 取书中中心值。第 11737 枚的三个归一残差模均小于 $2.18\times10^{-12}$；同一配对下，两枚相邻零点的三个残差模均超过 $2^{-14}$。区间 Taylor 复算把每个残差半宽压到 $5.1\times10^{-25}$ 以下。[具体编码与逐通道读数](replay/Ω复算说明.md#一组可逐通道核对的有限格点输入)

在有限格上直接按成功次数给规范输入计分也选出 **11737**。三个低能逆耦合平方坐标各取 $2^{32}$ 个等距中点，对数能标取 $2^{45}$ 个中点。在残差读数误差至多 $2^{-40}$、接受半宽 $2^{-22}$ 的条件下，按能找到匹配时钟的输入个数计分，球壳谱权加权后的优势超过 **0.01176%**；按输入与时钟配对的成功个数计分，优势超过 **0.007643%**。[有限格、证书和读数要求](replay/Ω复算说明.md#用有限规范输入与时钟格点计数)

规范输入的制备分布能改变唯一首位。在原盒上取处处为正的光滑密度，将大部分概率集中在已知 10875 匹配输入附近；九项 Yukawa 均为各自中心的 0.993 倍，有限允差为 $2^{-21}$。此时 **10875** 的得分超过任一竞争者的 **6.3893 倍**，两种能标方案都成立。与下文三个选择 **11737** 的体积元合看，物理编号的预测需要独立确定规范输入的制备规律。[光滑密度构造与逐编号排除](replay/Ω复算说明.md#光滑的规范输入制备可以改变首位)

低能规范输入改按 $dg_1\,dg_2\,dg_3$ 均匀计量，或按三个独立两态测量的 Fisher 信息体积计量，有限精度球壳读出都选中第 **11737** 枚。对九项 Yukawa 的每组允许值，它都领先任一竞争者超过 **0.02%**。Fisher 体积由把 $g_i$ 编码为两态振幅比的模型假设导出。[测量模型、密度公式与证书](replay/Ω复算说明.md#规范耦合坐标与两态测量诱导的输入体积)

原贝伦德球壳的有限读出也选中第 **11737** 枚。用 64 次滤波、绝对误差至多 $2^{-45}$ 的端口模读数和 48 位 Cayley 切坐标生成四项谱权，再乘以规范匹配体积，11737 对全部竞争者的逐点优势超过 **0.02%**。结论覆盖九项 Yukawa 的整个盒与两个能标方案，适用于共同残差半宽 $0<\varepsilon\le2^{-21}$。[球壳读出、误差预算与模型范围](replay/Ω复算说明.md#用有限精度的贝伦德球壳读出体积加权首位)

九个低能 Yukawa 耦合固定在各自 1% 范围内的任意位置时，有限允差体积加权的唯一首位都是 **11737**。可调能标与预先均匀抽取对数能标这两种情形下，它对所有竞争者的逐点优势都超过 **0.03%**。故原盒内任意共同的 Yukawa 联合分布，包括相关输入与离散输入，均选出同一编号。三个规范输入仍按低能 $d^3X$ 计量，三个残差的共同半宽至多为 $2^{-21}$。[逐点证明及规范输入密度的容许起伏](replay/Ω复算说明.md#任意固定的九项低能-yukawa-输入都选出同一首位)

允许三个归一逆耦合的绝对误差各自在同一有限半宽内时，对每个 $0<\varepsilon\le 2^{-21}$，按实际匹配体积乘以四项谱权计分，第 **11737** 枚仍是全部正零点中的唯一首位。可逐组选择能标时至少领先 **0.05196%**，事先均匀抽取对数能标时至少领先 **0.15648%**。两项下界同时覆盖顶夸克线性均匀与对数均匀两种输入分布。[有限宽度的体积公式与区间重放](replay/Ω复算说明.md#有限允差立方体内的精确匹配体积)

在整个能标窗按四项谱权乘以小允差匹配体积首项计分，第 **11737** 枚真实正零点取得唯一最高分。原低能输入盒和对角混合下，能标逐组可调时，它领先任一竞争者超过 **0.10946%**；预先均匀抽取对数能标时超过 **0.21401%**。两种界取顶夸克对数均匀分布，改为线性均匀时首位相同。原 624 通道阈值模型给出可区分两种选择规则的曲率读数，裸谱权首位为 35.05644，体积加权首位为 37.37946。[1278 个编号、输入测度与复算](replay/Ω复算说明.md#全窗体积加权的唯一首位及其曲率读数)

在原模型的整个九维低能 Yukawa 输入盒上，取对角夸克混合、1000 ppm 规范半宽，以及低能坐标 $X_i=g_i^{-2},\ Y_a=\log y_a^2$ 中的均匀体积。第 11488 枚正零点的匹配体积首项超过第 10875 枚的 5.44765 倍。乘以各自四项谱权后，11488 的得分仍超过 10875 的 4.67295 倍。这给出原裸谱权首位在此计分规则下失去首位的反例。[输入范围、体积元和区间证书](replay/Ω复算说明.md#整个低能-yukawa-输入盒上的体积加权排序)

在共同的高能 Yukawa 子盒中，11488 的裸四项谱权较低，能匹配它的低能输入体积首项系数却超过 10875 的 6.2709 倍。两者各自按该体积加权后，11488 的得分超过 10875 的 5.3791 倍。[体积、输入坐标及模型范围](replay/Ω复算说明.md#计入可匹配的输入体积后两枚零点的排序)

在对角夸克混合模型中，固定零点的精确匹配输入具有零测度。三个归一化逆耦合各容许绝对误差 $\varepsilon$ 时，内部正则见证附近的低能输入体积按 $\varepsilon^2$ 缩放；高度可连续调节时按 $\varepsilon$ 缩放。[坐标、系数与复算](replay/Ω复算说明.md#精确交汇的参数余维与有限误差的体积)

从书中低能规范中心开始，若三个初值分别最多偏移 618 ppm，两圈模型在整个能标窗都没有精确交汇。半宽 631 ppm 时，第 11462 枚真实零点已有一组精确匹配输入。[首次可能交汇的范围](replay/Ω复算说明.md#第一次精确交汇至少需要多大的规范初值偏移)

只分辨最接近的真实零点编号时，原窗口的归一化迹在无量纲逆温度 $\beta\ge32$ 时选回 10875，等幅逆响应只需 $\beta\ge1$，二进制温度档中均为锐界。扩大输入后的 10854 单元也在 $\beta\ge1$ 时被等幅读出选中。[最近零点的温度界](replay/Ω复算说明.md#热读数识别最近零点所需的温度)

两个费米轨道上加第二个粒子的能量代价恰为算术振幅的模。有限温度下，扣去零振幅基线后的自由能代价为 $\log\cosh(\beta|A|)/\beta$。在 64 位小数高度上，$\beta=2^b$ 时，同相读出恢复 10875、10854 所需的最小整数 $b$ 分别为 56、58；原窗口的归一化迹需要 60。[扇区模型及温度证书](replay/Ω复算说明.md#费米子加粒子自由能与有限温度的高度分辨率)

在 1011 至 1030 个百万分点的规范输入半宽上，真实正零点中的唯一首位已确定为 10854。同相等幅的逆响应也在连续高度中选中它；归一化迹的连续评分在该高度右侧仍然上升。这给出区分两种球壳作用的可计算检验。[证明与复算](replay/Ω复算说明.md#扩大输入盒后的新首位与两种端口读出的分歧)

低能规范初值的共同相对半宽由 1000 扩大到 1007 个百万分点，10875 仍居首。在 1011 个百万分点已有 10854 的匹配见证，其四项谱权高出约 0.160876%；有限算术格点也出现严格更高的可行读数。[规范输入敏感度与见证](replay/Ω复算说明.md#规范输入盒扩大几个百万分点后的选择变化)

从规范外包络 $[10603,11644]$ 出发，在全部高度为 $m/2^{64}$ 的格点上运行纯整数搜索，357 个二分中点足以重新找出唯一分子 195923358475422178854846。搜索不需要预先载入零点编号或候选名单。[完整有限搜索与排除证书](replay/Ω复算说明.md#从整个高度外包络重新找出整数分子)

连续排除后留下的 22 个高度格点已用纯整数区间独立复算。256 位定点读数给出的每个得分区间宽小于 $10^{-40}$，首位至少领先 $1.75\times10^{-29}$。[标准库复算及误差界](replay/Ω复算说明.md#用整数区间直接比较最后的高度格点)

直接计算有限算术和并写入振幅时，在整个匹配带可用且使等幅逆响应一次就选回原结果的整数归一化恰为 18、19、20。此调用包含完整求和。全高度带的模上界与竞争高度的下界分别给出这一区间的两个端点。[证明与证书](replay/Ω复算说明.md#直接计算算术振幅时的一次调用与整数归一化)

有限和除以 128 后可编码为一个量子振幅。在相同三个端口上，标准振幅放大使归一化迹选回第 10875 枚所需的最小奇数调用次数为 99；使用同相等幅的逆响应只需 7 次，且 7 为最小。两种实现仍给出同一 64 位小数高度。[全带证书与调用模型](replay/Ω复算说明.md#归一化算术振幅后选回同一零点所需的放大次数)

把三个三步返回最强的端口各自的等幅比较向量接到一份单位算术双态时，624 通道上半能隙的归一化迹给出 $3/624=1/208$。在共享单位刚度的模型中，秩三恰为选回第 10875 枚正零点的最小秩。直接用等幅输入读取逆响应也选回同一编号，其在三个纤维上的重叠为 $1/13$。两种有限和读出给出同一 64 位小数高度。[模型、证明及有限复算](replay/Ω复算说明.md#从三个返回端口和-624-通道得到算术双态的权重)

固定算术耦合 $1/256$，以有限 Dirichlet 和取代 Hardy 读数，所有规范可行的连续最高点距第 10875 枚正零点小于 $6.30\times10^{-22}$。在高度有 64 位二进制小数的格点中，唯一最优分子为 195923358475422178854846。[有限算术构造与证书](replay/Ω复算说明.md#有限狄利克雷和给出的二进制最优高度)

让高度连续变化后，第 10875 枚正零点附近有规范可行且四项谱权更高的高度。在模型中加入 Hardy 读数，改用 $W(g)/(1+c|Z(g)|)$，使该零点成为全体可行高度唯一最高点的条件恰为 $c>0.0036424989601398\ldots$。等号处的另一最高点也有独立规范匹配见证。$c=1/256$ 已充分；这个算术项的球壳动力学来源仍开放。[全局证明与尖点机制](replay/Ω复算说明.md#连续规范匹配中选回真实零点的临界系数)

在原弦权哈密顿量下顺序使用带荷边，单粒子要以 $10^{-6}$ 误差合成二倍尺度相位，整个匹配高度带需超过 $1.28303\times10^{11}$ 个无量纲时间单位。若允许理想中性控制，三点链的精确端到端传播配合有限时钟可使带荷传播时间小于 $1.476\times10^{14}$。中性控制与时钟的成本另计。[时间界与构造](replay/Ω复算说明.md#原带荷边顺序使用的时间代价)

从一个 48 位球壳相位坐标经同一有理滤波器合成二倍尺度读数，在 1238 个可能编号上保留唯一首位 10875。覆盖整个匹配高度带的相位精度 $10^{-6}$ 至少需要 119 阶，显式构造至多 136 阶。单份原壳的正、负带荷边各秩六，任意相位无关线性反馈的标量读数至多 12 阶，连保证可行编号上的相位符号或四项窗全部相邻升降也需要至少 107 阶。[单输入构造](replay/ch39-full-window-dyadic-response.py) · [原壳反馈界](replay/ch39-native-feedback-order.py) · [证明与适用条件](replay/Ω复算说明.md#原壳线性反馈的阶数障碍)

三步带荷返回幅度的最大值恰好选出三个对称端口，四次有理多项式精确投影到这三个位置。沿用已给的三步与四步势能系数，以带荷返回幅度的非负整数幂对全图加权，唯一选择 10875 的最小幂次为 215。[端口及幂次证明](replay/Ω复算说明.md#从三步带荷返回识别端口)

固定三步、四步返回势的同一系数，在 19 个原壳端口中，3 个选择第 10875 枚正零点，6 个选择第 1 枚，3 个随高度严格降能，7 个读数恒定。取全图 76 个端口的等权平均时，第 1 枚唯一最低。在指定端口混入约 $2.02103\times10^{-15}$ 的全图均值就首次出现相邻编号并列。[证明与适用范围](replay/Ω复算说明.md#同一返回势在十九个原端口的选择与全图平均) · [复算](replay/ch39-rotor-port-dependence.py)

把带荷边接到有限转子的电通量后，原端口闭路移动净电荷 $k$ 恰需 $2|k|+(|k|\bmod2)$ 步。32 位转子上，原非正跃迁基态在 10875 的正、负相位双窗内占据低于 0.500000004。三步、四步返回的有符号组合能在双窗形成势阱，唯一选出 10875 的系数区间宽约 $7.60\times10^{-18}$。[转子与准备深度](replay/Ω复算说明.md#让球壳带荷边移动有限转子的电通量) · [势阱与调参精度](replay/Ω复算说明.md#四步返回产生的非中心势阱与选点精度)

无正交编号时，若同一量子信道固定目标，输出只可混合自身及跨度 58 内的更高权候选，则十二维可见子空间上的信道只能是恒等。若所有可行输入都保持纯输出且经确定性的纯候选转移汇入目标，则信道只能直接制备目标。[固定态与纯态转移证明](replay/Ω复算说明.md#五探针候选上的信道刚性)

五份原始探针对独立双相位处处精确读出谱权平方时，任意联合测量的最优概率增益在 5.115876 至 5.115878 之间。在已认证高度带内加入受控三角绕行，10875 的联合读出概率可达 30.0488%，且仍有严格首位。若系统只携带非正交探针态，固定目标的上升信道要能离开 11391，编号跨度至少为 516。[联合测量界](replay/ch39-five-probe-gain.py) · [相干绕行](replay/ch39-winding-score-amplification.py) · [非正交态上的转移障碍](replay/ch39-fixed-target-overlap.py)

依照新六卷《OMEGA MATH》的齐次射影圆与保真度表述，两份球壳和乐探针和三份二倍尺度探针对一个固定参考态的保真度恰为四项窗谱权平方的 $169/419040$。参考态与零点编号无关。1238 行经算术认证的有限整数表可重放唯一首位 10875、213 个局部峰和最小上升跨度 58。[五探针恒等式与证据分级](replay/Ω复算说明.md#将四项谱权实现为一个固定参考态的保真度) · [有理寄存器复算](replay/ch39-omega-rational-register.py)

若候选编号的平稳概率正比于四项窗谱权的整数次幂，理想窗将 10875 的占据提高到 99% 所需的最小整数幂是 5968。只走相邻编号时，从 11499 首次抵达目标的中位时间超过 $10^{6423}$ 步；允许跨度 58 时存在保持同一分布的树上动力学，对任意幂指数，最坏初态的平均抵达时间至多 88821548 步。[集中度与首次抵达证书](replay/Ω复算说明.md#平稳谱权的集中度与越谷时间)

在可行编号之间只允许向更大谱权移动，若邻居由球壳和乐的弦距决定，使任意初态都能到达 10875 的最小半径恰为 $|w_{11499}-w_{11441}|=3.92891105968\ldots\times10^{-7}$。按编号差量距离，相应锐界为 58。只走相邻编号时，充分带内部已有 213 个理想窗局部峰。[严格上升路径的半径证书](replay/Ω复算说明.md#沿谱权严格上升所需的最小相位弦距)

若局部操作只读各编号的球壳和乐，合并所有测量记录后，每个零点编号的占据都严格守恒。在可行编号等权的假设下，后选择 10875 并达到 99% 条件占据的成功率至多 0.087683%。使目标占据确定性地达到 99% 需要跨编号耦合，其无量纲积分至少为 1.44116。[守恒证明与可检验的作用量下界](replay/Ω复算说明.md#球壳只读和乐时的占据守恒与转移下界)

固定一条在见证能标精确匹配 10875 的规范轨道，允许重选能标时，最接近的替代 10876 仍需超过 1.134 个百万分之一的通道对数容差。在原球壳同一个点的三步返回上做两次参考标定，可以同时读出裸牛顿匹配与四项窗所需的高度因子。标定比值绝对误差 $2^{-48}$ 保证全窗首位，$2^{-47}$ 允许两个可行编号换位。[单轨道判别](replay/Ω复算说明.md#固定一条规范轨道时相邻零点的分辨率) · [球壳标定、精度与反例](replay/Ω复算说明.md#一处三步返回同时校准规范匹配与四项谱权)

在整个允许能标与初始输入范围内，满足两圈规范与裸牛顿匹配的正零点中，球壳四项窗唯一选择第 **10875** 枚。有限精度读出保留该结论。一个可行尺度为 $4.6230\times10^{14}$ GeV，沿用重 Dirac 阈值模型的条件曲率为 35.05643642525。排名所需的十二个二进制区间端点可用纯有理运算复核。[证明与适用范围](replay/Ω复算说明.md#浮动能标上的唯一最高权编号) · [规范匹配](replay/ch39-floating-scale-winner.py) · [有限有理排名](replay/ch39-dyadic-shortlist.py)

原壳与增广壳的坐标轮换分别留下 12 维、50 维非平凡模式。在该空间翻转实取向，交换子算子范数平方至少为 3，单个三轨道上的反射达到等号。[冻结定理在球壳的应用](replay/Ω复算说明.md#三阶坐标轮换对球壳取向翻转的检验)

在整个浮动能标窗口上收紧规范流包围后，理想四项窗的首位只可能是 10843、10854、10871、10875、10908。六十四次滤波的误差界只再容许 10918。[全窗规范匹配与候选收缩](replay/Ω复算说明.md#浮动匹配能标的谱权候选收缩) · [复算](replay/ch39-floating-window-refinement.py)

固定尺度附近，谱权首位 11488 对对数尺度的 $\pm0.00003$ 偏移稳定。偏移 $+0.00009$ 或 $-0.0005$ 时，首位分别变为 11484、11495。在整个浮动能标窗一起择优时，已认证可行的 11107 胜过 11488。[规范流、能标敏感度与全窗界](replay/Ω复算说明.md#匹配能标改变时的谱权首位) · [复算](replay/ch39-prime-window-matching-scale.py)

在前期质量匹配留下的六枚候选内，球壳四项窗给第 11488 枚最高谱权，已证有限滤波误差保留首位。按同一最大权规则扫描全正零点谱，首位是第 1 枚。带内选择对应另一项阈值曲率读数 36.710340832254。[全系数排序、选区与曲率](replay/Ω复算说明.md#四项窗在六个质量候选中的排序) · [复算](replay/ch39-prime-window-six-candidates.py)

用球壳坐标轮换的对称端口，固定六十四次滤波已经足够。归一矩阵元的绝对读数误差至多 $2^{-45}$ 时，三节点枢轴仍在 277.22 至 278.06 之间，第一时间读数偏差小于 $2^{-16}$。[有限精度读出与谱隙](replay/Ω复算说明.md#坐标轮换对称扇区的六十四次滤波与有限精度读出) · [复算](replay/ch39-long-born-return.py)

在原三次弦权的 76 点传播图上，延长相干传播并按各端口的局部返回归一，可在全部正零点上逼近四项窗。固定四千次切比雪夫多项式给出的三节点枢轴在 277.12 至 278.16 之间，第一时间读数与标准 RH 值相差小于 $2^{-16}$。[传播谱隙、端口归一与完整时间检验](replay/Ω复算说明.md#在原三次弦权上传播并按端口返回归一) · [复算](replay/ch39-long-born-return.py)

在原三次弦权矩阵上相干求和全部五步路径并取 Born 转移，即使 624 条通道各自调节任意非负端点增益，短类向长类的总流量仍小于 56.36，目标需要 132.923。这个全正零点界使四项系数误差大于 0.3835。[端点增益与流量证明](replay/Ω复算说明.md#原三次弦权的五步-born-转移不能重现四项窗) · [复算](replay/ch39-five-step-born-transfer.py)

624 条通道可组成具有五步路径支持的十三点傅里叶酉时钟。对该时钟，精确产生四项窗最少需要 13 个通道对角记录结果。只记录长、短时，任何自伴酉若已满足相邻独立，长短长词仍至少多出 180/2197。[量子记录与三字词概率](replay/Ω复算说明.md#十三点傅里叶到达时钟的最少量子记录) · [复算](replay/ch39-arrival-luders-records.py)

细致平衡的端点演化要精确产生四项窗，须从每个当前状态以相同的 4/13 概率进入长时刻。有限时间热演化或预解式的误差有显式下界，五步路径支撑上另有满足判据的对称概率核。[协方差判据与局部构造](replay/Ω复算说明.md#细致平衡下四项窗的逐状态重抽判据) · [复算](replay/ch39-arrival-detailed-balance.py)

同端点的三种电荷可以在五步内使用完全相同的弦长多重集。若进一步要求所有端点共用一个单路径幅度，原三次弦权的 2、17 进赋值奇偶性在任意同步步数上都排除了所需的三次到达律。[推导与逐边验证](replay/Ω复算说明.md#五步路线的径向幅度与全通道等幅障碍) · [复算](replay/ch39-radial-arrival-obstruction.py)

回到 76 点三分之一格的原传播边，单次到达最少五步即可在相同端点选择三个电荷，同时保留三次到达的独立类型及最小均匀记忆。四步时 108 条输入只能进入容量 100 的目标集合。[五步路径与容量下界](replay/Ω复算说明.md#三分之一格上的五步带荷到达时钟) · [复算](replay/ch39-charged-arrival-clock.py)

单条平稳球壳轨迹要产生四项素数窗，既定的两次带符号比较强制三次纤维类型读数独立。原 624 通道上，以等权内部状态作局部置换，每通道最少需要 169 个内部状态，单步最大平方弦距最小为 152；两界可同时达到。[推导与具体置换](replay/Ω复算说明.md#单条平稳球壳轨迹实现四项窗的最小均匀记忆与弦距) · [复算](replay/ch39-arrival-local-reversible.py)

复制图预解式的两个半高时刻为 1/4 和 1/8。两次时刻乘积消去常数与线性背景，第三次按 624 条通道计数，得到四项整数窗 $(18,-19,-3,4)$。它在 RH 零点上重现素数三角窗与幅比 4/9 的乘积。[到达时刻、整数系数与独立读数](replay/Ω复算说明.md#球壳到达时刻给出的四个整数系数) · [复算](replay/ch39-copy-arrival-prime-window.py)

在球壳通道的两个槽之间复制比较读数，四值、六值纤维的零和扇区给出非零平方谱 4 与 8。其正谱梅林矩之比为 $2^s$，临界线单位相位即为素数双窗的相位。同一复制图的一个整数端口也实现了三阶反馈所需的谱质量。[复制图、端口与阈值比较](replay/Ω复算说明.md#复制一次比较读数产生的二倍平方谱和三阶反馈) · [精确复算](replay/ch39-comparison-copy-feedback.py)

六枚候选上，从 Cayley 相位恢复二倍素数相位到弦距 1/8192 的最小有理反馈阶数恰为三。三阶无损实现至少有一个反馈系数的模离 1 小于 $7.02\times10^{-8}$。已构造有理系数响应覆盖首末零点之间的整个高度区间。[阶数下界与三阶构造](replay/Ω复算说明.md#六枚零点上的最小有理反馈阶数) · [区间复算](replay/ch39-dyadic-phase-feedback-order.py)

原壳 Cayley 相位趋于 1，二倍素数窗的相对相位在正零点上等分布。固定有界有理传递无法逐点恢复这项相位。在六枚候选上，以受控 Cayley 门为输入，将二倍相位读到弦距 1/8192，所需调用数介于 85,562,026 与 85,970,718。[全谱障碍与有限门构造](replay/Ω复算说明.md#从球壳-cayley-相位生成二倍尺度的相位) · [零点复算](replay/ch39-cayley-dyadic-query.py)

624 个球壳通道等幅同相接入相邻素数窗时，将 163 至 365 条接入二倍窗恰能跨过中心阈值。四值纤维自带的 192 条落在这段内。逐一检验所有整数分配，333 条最接近标准 RH 第一读数，仍有大于 0.000000579 的偏差。若要求精确标定，双窗连续幅比恰有两个解。[整数分配与完整证明](replay/Ω复算说明.md#球壳双窗通道的整数分配与素数侧复算) · [有限素数侧复算](replay/ch39-shell-channel-prime-readings.py)

素数三角窗与其二倍尺度副本改变全部 RH 零点的谱权。在第一时间读数精确标定后，可跨过三节点中心阈值，且六枚质量候选合计不足百万分之三。对任意真实零点谱权，跨阈值要求第二时间读数比标准表低超过约 0.000000216096。[推导与冻结依据](replay/Ω复算说明.md#用相邻素数三角窗检验三节点中心阈值) · [区间复算](replay/ch39-dyadic-prime-window-pivot.py)

允许重配全部正零点的非负权重，只保留单位尺度和一个 RH 时间读数。在整数偏移 9707，六枚质量候选的合计份额至多为 $1.440186854\ldots\%$。这排除了仅放大六枚以跨过既有三节点中心阈值所需的 $1.64373211\ldots\%$。若追求最大绝对误差余量，则偏移 8709 最优。[单读数的尖锐界与误差](replay/Ω复算说明.md#用单个独立时间偏移排除候选带的临界份额)

六个候选在 RH 时间表的标准谱权合计约 2.094 ppm。仅放大这些谱权，$(0,1,2)$ 的末端逆平方根枢轴在增益 $7982.06671442115\ldots$ 时经过中心阈值 $266.6444299$。球壳 624 个等幅通道在各自轮换内完全相干给 2736。越过阈值时，第一时间读数已偏离真实目标超过 $2^{-16}$。[权重、阈值和相干分组条件](replay/Ω复算说明.md#六枚高零点对算术枢轴的权重与通道相干条件)

六个质量候选无法单独兼作算术时间表的正谱支撑。即使允许任意共同正尺度，前两个 RH 时间读数要求最高与最低高度之比至少为 $2.754152603799\ldots$，前四十一项则要求至少为 $86.32188997684\ldots$ 且至少有 21 个不同高度。六个候选的高度比小于 $1.00034$。[高度跨度与真实零点边界](replay/Ω复算说明.md#六个质量候选与算术枢轴所需的高度跨度) · [复算](replay/ch39-arithmetic-height-bandwidth.py)

若弦权只取一个径向幂，$(1,5,29)$ 与 $(13,13,23)$ 两点的两步读数比就能标定幂指数。三次模型给出 $43.4968883838129720\ldots$。按每个读数 $0.25\%$ 的相对公差比较两套拟合，相容幂指数必在 $(2.99,3.01)$。整个区间内，前三本征值之和在所有正零点高度上严格递增。[读数与连续指数排序](replay/Ω复算说明.md#由两个旧点标定幂指数并检验三态选点)

在 76 点图上保持全部坐标置换的边幅对称，所有对角元取零，只调整一组对称边的共同幅度，仍可让六枚候选分别成为三态评分在全部正零点上的唯一最大值。此例允许同一弦长的不同置换轨道使用不同边幅。[十五点分块、严格凹性与六个边幅](replay/Ω复算说明.md#保留全部坐标置换对称与零对角元的三态选点)

若旧块只允许局部修正，恢复任意频率响应的最少单位根时钟数在平方弦距截止 512 处由九变十。恰在此处，$(7,17,23)$ 的六个排列点可支撑一个隐去新内部态的旧块修正。在原截止 56 下，七个时钟已需要全部 57 个辅助态，九个确定完整响应。[局部唯一性与七时钟下界](replay/Ω复算说明.md#九时钟恢复全频的精确弦距门槛) · [有理证书](replay/ch39-nine-clock-local-uniqueness.py)

原壳的十九个端口能看到 57 个中转态的全部谱，38 个不同谱点中十九个单重、十九个二重。要从单位根网格确定任意频率处的完整响应，固定旧传播块时恰需九个时钟，放开旧传播块时恰需十个。[最小维数表与反例](replay/Ω复算说明.md#时钟数全部可见中转谱与恢复完整响应的门槛) · [有理矩阵证书](replay/ch39-clock-grid-spectrum.py)

采用原三次弦权，76 点传播谱的前三本征值之和 $F$ 在全部正零点高度上严格递增。写 $s=1/(4\gamma^2)$，整个 $0\le s\le1/784$ 都有 $-7.5\times10^{-7}<F'(s)<-7.2\times10^{-7}$。五个有理输入的全谱与统一插值余项覆盖整个区间。[证明与边权范围](replay/Ω复算说明.md#原三次弦权的三个占据态在全部正零点高度上严格排序) · [复算](replay/ch39-cubic-shell-three-level-order.py)

若取最大的三个本征值之和，用同一张图上的两条带荷三角回路可实现六种选点结果。只调整其中一个三角形的共同正整数倍率，六个候选分别成为全部正零点上的唯一最大值。此构造区分了两个坐标轮换相关的三角形。[三态评分、全部零点证明与分差](replay/Ω复算说明.md#三个占据态的极值可以逐个选中六枚候选零点)

76 点球壳的六条带荷边取零点相位时，对每条边独立指定固定正权、每个顶点独立指定固定实对角元，最大传播本征值均随正零点高度严格递增。因此极大化这一整图谱量会偏好更高零点。证明来自简单环的行列式展开和简单路径的余子式展开，覆盖全部正零点高度。[证明与数值精度](replay/Ω复算说明.md#全部正零点高度上的最大本征值排序) · [复算脚本](replay/ch39-magnetic-top-zero-order.py)

三类边各有未知正倍率、旧点与新点各有未知对角偏移时，至多三步的对角返回振幅需要且只需三个合适的旧点才能确定零点高度。与两个已标识的费米子阈值配对，在给定标定例和误差下，六组模拟数据的 30 种跨编号错配都无法给出整数通道数。若用非负闭路实部评分来选零点，长度至多 69966 时，第 11485 至 11491 个零点始终按编号排序，非零绕数有正权时严格递增。[三点反演与阈值检验](replay/ch39-uncalibrated-return-thresholds.py) · [闭路长度的尖锐界](replay/ch39-positive-loop-zero-order.py) · [推导](replay/Ω复算说明.md#边权未标定时三个旧点的返回振幅与费米子阈值)

只在原壳点 $(11,11,25)$ 读取同一张 76 点图的返回振幅，三步即可区分六个候选。一、二步的返回振幅对所有顶点均与相位无关。三步时经过该点的四个带相位三角形共同给出正系数，使读数与 $\operatorname{Re}w$ 成仿射关系。将读数代入原壳的有理质量函数，六个结果与直接质量迹逐一吻合。[最短长度与读数误差](replay/Ω复算说明.md#一个旧球壳点的最短返回振幅同时确定正零点高度与原壳质量读数) · [复算](replay/ch39-three-step-zero-readout.py)

在已知传播矩阵构造的 76 点贝伦德球壳上，取时钟 1，从十九点完整响应的逆矩阵读出一条边的模平方。这个量对各端口分别改变相位保持不变，可用五个精确有理阈值区分第 11485 至 11490 枚正零点。取书中有限射影圆作有序分界，所需的最小整对视界恰为 22277。六个候选的独立物理选择条件仍开放。[推导、精度与上游依据](replay/Ω复算说明.md#有理圆分界与球壳响应中的零点编号) · [复算](replay/ch39-cayley-port-readout.py)

十九点贝伦德球壳的两个外层共有十五个点，一次坐标对换只固定其中一个。将壳反射与弱中心作奇投影给出系数 $t=1/15$。在指定的统一群面作用中，它固定三个裸逆耦合的比值为 $24/25:16/15:1$。给定能标和共同标定后，允许三个低端规范输入各浮动 $0.07\%$ 即能达到一组两圈高端目标。固定输入中心时，每个回路至少一支逆耦合仍相差 $0.0287$ 以上。[壳投影与输入范围](replay/ch39-gauge-input-cover.py)

对未放大的正面权，从第一个实际零点起，完整四维格点测度中的有界局部场强相关已经指数衰减。这给出了高精度局部匹配与长程 Maxwell 动力学之间的定量障碍。把乘数放入微观作用会改变测度，在完整统一群上加三面圆盘便能测出大于 $0.09222$ 的刚度增量。[连通相关](replay/ch39-haar-correlation-length.py) · [微观放大后的圆盘检验](replay/ch39-amplified-haar-disk.py)

在共轭不变的外部权下，两种有限阶转角的读数可区分前 3200 个实际零点。若只有独立的未放大边界样本，两种相邻候选都要求至少 95% 判对率时，样本数须超过 $10^{22}$。所有结论均附模型假设、书面论证与复算代码。统一能标与绝对标定的来源、长程规范动力学以及引力的定量闭合仍是开放问题。[有限读数](replay/ch39-finite-center-pair-readout.py) · [样本下界](replay/ch39-haar-sample-readout.py)

四维格点的各次常数通量共用有理欧氏度量 $g=I-J/5$。在这一度量上加入 Regge 作用，其长波二次项给出 Fierz–Pauli 动能。取逆格距等于选定的匹配能标、规范与引力共用微观系数，并输入书中的普朗克标尺时，相容的实际正零点恰为第 11485 至 11490 个。这是关于裸作用与给定输入的条件分类。[几何与引力归一](replay/ch39-regge-gauge-scale.py) · [高零点复算](replay/ch39-high-zero-planck-window.py)

在同一度量上，五步 Wilson 核在 $(25-5\sqrt5)/4<m<7/2$ 内恰有三个同定向自由 Weyl 物种。重叠核的统一谱隙等于 $m$ 到最近窗口端点的距离，在边长为三十的倍数时取到。三个物种的平移特征只容许交换共轭的一对，十九点壳上的三阶轮换需要额外的味结构。核与质量窗口的选择、相互作用下的手征测度和质量谱仍待解释。[自由物种复算](replay/ch39-simplex-overlap.py)

在三个轻物种上，允许独立的复五周期系数时，单步 Yukawa 顶点能实现任意投影味矩阵；若要求严格有限程的裸顶点同时解耦另外两个中心动量，两步恰好足够。上下部门只用同一点的同一复背景及其共轭，则质量比被锁定为逐代相同。两支独立复背景已有显式非零 CP 不变量。[味矩阵复算](replay/ch39-period-five-flavor.py)

对 $m=139/40$ 的五步核，显式带两面整数磁通的 $SU(5)$ 周期背景有大于 $1/100$ 的核谱隙。采用未放大的 RH 零点三角面权并独立积分负对角链时，任何正阈值在足够大的有限盒里都以任意给定高置信度被最小奇异值突破。显式概率界保留了面权引起的全部边关联。[磁通与小奇异值的复算](replay/ch39-plaquette-overlap-gap.py)

把费米子的负对角步强制设为四条坐标链的逆积，仍可用两个二维反射实现零模。在未放大的零点面权中，任意固定近零窗口的期望本征值数有正的、正比于可容纳小盒数的下界。对独立负对角链还得到整个厄米核可能能区的逐点覆盖。[闭合链与低谱计数](replay/ch39-closed-link-spectrum.py)

在 $5^4$ 周期盒的一组显式闭合 $SU(5)$ 链上，共轭基本与外平方的重叠指数分别为 $2,7$，中心在左手行列式线上的荷为 $-2+2\cdot7=2\pmod5$。该反例在零点面权的一个正概率开集上稳定，阻碍这个指定模型在全部粗糙背景上选取规范等变的 Weyl 测度。[手征指数反例](replay/ch39-rough-overlap-index.py)

即使对 $\bar{\mathbf5}$ 和 $\mathbf{10}$ 独立选择 Wilson 质量，三个显式背景也覆盖了整个三物种窗口的质量对。每一对质量都遇到一个具有正概率、中心在 Weyl 行列式线上作用非平凡的开集。[全窗口证书](replay/ch39-uniform-center-obstruction.py)

在带行列式圆相位的扩展中，标准轻场超荷给通常和翻转两种赋值。翻转赋值使对角中心逐场平凡，但固定规范链、让单位二向量扫过一个显式圆盘，仍能从边界绕数检出连续手征测度障碍。翻转嵌入在原两圈输入盒所需 $38.20<G_X/G_3<39.00$。[二向量、超荷与动能检验](replay/ch39-plucker-weyl-measure.py)

在 $5^4$ 盒上沿通常电磁方向施加两面有限磁通，虽然五阶中心荷恰好消去，弱同位旋生成元仍在 Weyl 行列式线上留下 $-100$ 的荷。两种 Wilson 质量可在三物种窗口内独立选择。对角磁通的 625 种有序赋值中，460 种具有非平凡 Cartan 荷。[电磁磁通复算](replay/ch39-magnetic-weyl-index.py)

对任意有限阿贝尔链场，若两种物质表示的某个一维荷分量有非零指数，而且允许所有成对对角赋值，则至少一种赋值在同一个弱生成元上留下非零手征行列式荷。在尚未发生模合并的有限整数荷范围内，这项检验恰好要求共同的二次指数律 $I(k)=ck^2$。[有限求和证明与复算](replay/ch39-finite-abelian-weyl.py)

对严格闭合的五步核，若有限周期盒上的单位荷方格主转数全都至多 $2^{-29}$，则 $m=139/40$ 时手征指数精确等于 $-3\operatorname{Pf}(C)$，其中 $C$ 为六个整数磁通组成的交替矩阵。两面单位磁通例给 $I_{\bar5}=-6,\ I_{10}=-18$。在满足同一光滑界的对角场中，各 Cartan 行列式荷全部消去。[光滑磁通指数](replay/ch39-smooth-flux-index.py)

在六个规范与牛顿标定相容的零点上，将共同系数放入完整 $SU(5)$ 微观面权，一个坐标方格距单位不超过 $0.15$ 的条件概率仍小于 $0.184$，满足 $2^{-26}$ 小球检验的概率小于 $2^{-560}$。同格大量方格的计数由单边条件界控制。[零点标定与光滑域的概率](replay/ch39-amplified-smoothness.py)

若要求归一面权既是群上的正定型又严格支撑于 $2^{-26}$ 小球，色裸刚度必须大于 $2^{51}-1/4$，六个牛顿匹配高度的实际值小于一。分段代数面权可以保持裸刚度、保留非零磁通并得到全支撑的核谱隙；四个有理群元素可检出其正定型失败。[紧支撑面权检验](replay/ch39-positive-type-admissibility.py)

在色圆上，第 11485 至 11490 个零点的两个 Fourier 读数要求独立、反向对称微步中某一步的支撑弦半径大于 $0.258$。加入一个共同二值变量后，可在所有步都小于 $2^{-26}$ 时同时匹配这两个读数。[色圆双谐波检验](replay/ch39-coarse-color-harmonics.py)

给定共享状态后独立的 $2^{-26}$ 光滑小转角若同时复现前四个色圆谐波，七个已标定零点的最小状态数都是三。三个不相交的取值区给出下界，三态构造以区间算术认证。[四个谐波的状态数](replay/ch39-color-moment-rank.py)

对均匀十九点贝伦德球壳，六个牛顿匹配高度的四个色圆谐波均排除条件第一谐波在全部三点轨道上相同。只区分一个三点轨道就足够，重数可取 $1,2,15,1$。第 $3200$ 高度的同一检验用四个完整壳层 $1,6,9,3$ 即可通过。[实际球壳权重复算](replay/ch39-shell-moment-weights.py)

同时匹配第五个色圆谐波时，六个牛顿匹配零点均要求一个正概率小于 $1/54$ 的条件值区间。十九点均匀壳上任意赋值都不够，每点附加同样多的等概率标签时，最小数恰为三。三标签构造给出五十七个联合状态。[第五谐波与贝伦德壳扩充](replay/ch39-fifth-shell-harmonic.py)

六个牛顿匹配高度的前五个色圆谐波，任意均匀共享标签空间的精确最小数为 56。将十九点壳等重扩成三张时，57 状态构造可在每张壳内保持所有坐标置换及原十五点外层。[等权极值与三壳分配](replay/ch39-equal-fifth-cardinality.py)

固定牛顿标定的实幂色圆面权在第 $30484478$ 个 Fourier 谐波首次变负，任何给定共享背景后独立、反向对称且弦半径至多 $2^{-26}$ 的有限微步过程都给正值。选相邻整数微观幂并微调能标，可恢复单面正定型、保留相同六个零点及精确牛顿匹配。[完整色圆与整数微观标定](replay/ch39-full-color-obstruction.py)

四维单纯形格上恰有十种无向原始时间切片使每胞只跨相邻两层。对保持其反射的非负玻色局部权，两层法向转移精确分解为 $AA^\dagger$，包括相应的紧支撑或非整数零点面权。[切片与传递正性](replay/ch39-simplex-reflection-slices.py)

未放大的零点规范测度在反射时间上的完整非真空转移谱满足 $\lambda_j/\lambda_0\le q^2$，其中 $q$ 为单边条件影响界。取六个规范与牛顿匹配高度但只用单份面权时，所有有限切片均有 $a\Delta E>20.39$。[有限截面的完整传递谱隙](replay/ch39-transfer-gap.py)

在 $4^4$ 周期格上采用平方边长 Lebesgue 测度时，固定任意正四体积与任一非零实 Regge 系数，显式有限截断积分可超过任意给定界。六个零点的固定规范面权和任意窄的正宽度局部体积带均保留这个障碍。平直背景上，四步周期的全部 255 个非零动量各有一正、十负、四零方向。[固定体积的证书](replay/ch39-regge-fixed-volume.py) · [逐动量的证书](replay/ch39-regge-conformal-mode.py)

用局部无量纲形状界和正的宇宙学系数，可构造能归一且时间反射为正的有限格 Regge 测度，并唯一调到任意给定平均四体积。若精确锁定总体积，两个半区的体积涨落给负反射期望。四构型计数例的精确值是 $-1$，指定软体积权给 $-1/3$。[体积与反射复算](replay/ch39-regge-volume-reflection.py)

对上述带局部形状界的连续长度模型，只以总体积改变权时，时间反射正性精确要求正宇宙学系数的非负指数混合。同一平均体积下，单一系数给出最小方差；曲率系数为零时相对方差至少 $1/1920$。在 256 条二值边上另有只需有限有理计数的尖锐涨落界。[体积权与涨落复算](replay/ch39-volume-fluctuations.py)

在六个零点共用的规范与牛顿标定下，给 256 条短边各取三个代数长度，精确锁定原总体积。一对体积改变量相抵的边，其曲率权变化超过 $14400$ 比特。在等重计数模型中，正号作用下出现任何变边的概率小于 $2^{-14383}$，负号作用下有边保持原值的概率小于 $2^{-14386}$。[有限边长与共同系数](replay/ch39-calibrated-length-switches.py)

让全部平方边长都连续变化，施加局部形状界并固定平直总体积，六个匹配零点共用的系数使每胞有符号 Regge 作用低于或等于 $1/400$（整转面积单位）的概率小于 $2^{-410000n}$，$n$ 为胞数。证明给出几何开集和一致于格尺寸的测度界，也覆盖按体积加权的平均体积模型。[全体边长的曲率界](replay/ch39-calibrated-curvature.py)

在形状受控的连续长度模型中，要求平均四体积等于平直参考体积时，宇宙学体积系数与六零点共同曲率系数之比严格介于 $1/50$ 与 $600$。恢复正号曲率支的单位得 $\Lambda_{\rm bare}\ell_{\rm P}^2>2.6\times10^{-11}$，从而排除把这个裸系数直接等同于书中 $10^{-122}$ 视界曲率的方案。[微观体积系数复算](replay/ch39-cosmological-volume-scale.py)

把带符号的 Regge 曲率逐块求和，再按物理体积平均，其迹曲率在共同标定下仍满足 $\xi\ell_{\rm P}^2\langle R/4\rangle_{\rm vol}>2.6\times10^{-11}$。固定平直总体积时还得到同时适用于全部分块的高曲率体积分数下界。[分块曲率复算](replay/ch39-block-curvature.py)

在用于曲率下界的正、负两个周期几何上，任意偶边长块的仿射标量边界条件都精确给出平直粗度量。其体积密度与实际体积密度之比分别约为 $1.005585$ 与 $1.019587$。[标量边界响应与粗度量](replay/ch39-scalar-block-metric.py)

在单坐标边长变形中，原等面零点规范刚度与标量度量恰在平直参数 $u=0$ 相容。按实际几何构造 Whitney 规范动能后，还有唯一非零相容点 $u=9-\sqrt{73}$，全部六个通量方向的二次型成比例。[标量与规范动能复算](replay/ch39-maxwell-block-metric.py)

五个短步的完整置换对称使标量与规范的平均二次响应共享标准共形度量。要求各方向等重、分别复现六个匹配高度中所选高度的前五个色圆谐波时，最小等权联合标签数是 280。十九点贝伦德壳每点等重扩充时恰需 15 个标签，共 285 态。[几何方向与贝伦德壳](replay/ch39-shell-metric-orientations.py)

只要求五方向总平均匹配五个色圆谐波时，最小等权标签数为 60，十九点壳每点只需五个标签、共 95 态。任何达到上述数目的构造，至少四个方向各有一个谐波偏离目标超过 $1.33\times10^{-7}$。[总平均与方向分辨检验](replay/ch39-pooled-shell-orientations.py)

在五种等重的 $u=1/3$ 几何方向上，标量边界能量与色圆谐波的协方差精确恢复各方向的偏差。95 态壳的稀有方向留下绝对值超过 $1.30\times10^{-8}$ 的混合读数。即使逐方向容许 $10^{-12}$ 误差，均匀十九点壳仍至少需要 285 个联合态。[标量与色圆的联合读数](replay/ch39-mixed-direction-readout.py)

六个零点的前五个色圆谐波已有纯整数微步复算。每个非停留概率保留 42 个二进小数位即可在逐方向的 285 态壳上达到 $10^{-12}$ 误差，95 态壳的总平均构造用 41 位。数值目标的 30 个输入区间也可独立重算。[有限二进色圆证书](replay/ch39-dyadic-color.py)

每步弦半径至多 $2^{-26}$ 时，六个零点各自所需的最少微步数落在约 $5.77\times10^{15}$ 的 325000 步宽整数区间内。限二次幂步数时精确最小值为 $2^{53}$，并与逐方向 285 态或总平均 95 态贝伦德壳同时可达。[极小圆弧步数证书](replay/ch39-arc-step-count.py)

四面体的三种两两配对组成一个递移经典轨道，轨道不变的标量条件律无法供给所需的稀有谐波权重。改用无定向和两种定向的两个轨道即可实现 285 态最小构造；在原配对基上取秩一、二的有理不变投影也精确实现相同读数。[四面体几何标签复算](replay/ch39-geometric-shell-labels.py)

若用四面体三个配对作为味基，几何对称性在每方向 57 个壳与定向状态中强制九个三味 CP 行列式为零，其余 48 个可用同一组高斯有理协变质量矩阵同时取非零值。实际 CKM 参数仍开放。[味稳定子与 CP 复算](replay/ch39-matching-flavor-stabilizers.py)

不增加格点场分量，沿选定方向的五点组可以在三个 Wilson 轻中心上精确实现全部配对置换。但裸动能在四面体固定的余动量射线上以二、三阶项区分三个中心，阻碍将这些操作提升为全动量的局域动力学对称。[五点胞与三味色散](replay/ch39-taste-pentamers.py)

对整个三物种质量窗，用单步虚部的严格递增五次多项式可配平三个轻锥的全部二、三阶色散并保留自由谱隙。五次在该类中最小；固定原 Wilson 项时，四阶的两个独立动量不变量给出不可消去的差。[三味色散改进](replay/ch39-weyl-dispersion-improvement.py)

对任意 $K\ge1$，同时改进动能与 Wilson 标量可以在三个轻中心配平完整重叠算子至 $K$ 阶，奇数阶至多 $3K$ 步，偶数阶至多 $3K+1$ 步，原自由谱隙下界保留。允许混合平移时，中心不变的两步动能与标量补偿将充分范围降至 $\min(\max(2,K-1),2\lceil K/3\rceil)$，全环面仍有隙，前三阶恰需两步。另两个重中心色散为四时，完整矩阵匹配要求 $12r\ge2K+7$，仅匹配色散要求 $24r\ge2K+10$。[有限程构造与必要界](replay/ch39-finite-taste-jets.py)

任意上述有限阶轻锥改进都继承足够光滑单位磁通上的指数 $-3$。沿一个素数阶对角族同时避开两种核的全部奇点，有限求和迫使规范中心在某个正概率开集上具有非平凡手征行列式荷。[素数阶中心障碍](replay/ch39-prime-center-obstruction.py)

在 $SU(3)\times SU(2)$ 链上，一参数对角族就强制出现核可逆而弱中心给负号的粗糙开集。加入协变平行的单位基本希格斯且采用共同调节器时，$SU(4)$ 的共轭配对与实型外平方给出全约化可逆域的手征测度线截面。[弱中心与希格斯约化](replay/ch39-electroweak-stabilizers.py)

在共同调节器下，$\sqrt3 C\eta<g(U)$ 且 $\eta<1$ 给出可构造手征测度的近似平行希格斯开域。非平凡中心背景上的单位希格斯球有全域截面障碍，由此得到任意两支逐点正交希格斯场的输运偏差下界。[书面推导](replay/Ω复算说明.md#有隙手征测度允许多大的希格斯输运偏差) · [代数复算](replay/ch39-higgs-measure-domain.py)

在指数为 $(2,7)$ 的 $5^4$ 背景上，逐点单位希格斯场的每格点最小动能介于 $1.82679944$ 与 $1.82679945$，最低动量唯一。中心荷还给任意有限盒上的第二基本协变拉普拉斯本征值一个依赖费米子谱隙与标量电阻的下界。[推导与能量定义](replay/Ω复算说明.md#中心带荷背景上的希格斯最低动能) · [有限谱证书](replay/ch39-higgs-laplacian.py)

在同一个 $5^4$ 背景上把目标改为每条边平方偏差都小于 $0.50898379$。逐点共同归一的基本表示最少恰需三份，三份场的最优最大代价落在宽度 $2\times10^{-11}$ 的严格区间内。[秩下界与构造](replay/Ω复算说明.md#每条边都满足同一希格斯偏差上限需要几份基本表示) · [复算程序](replay/ch39-higgs-maximum-edge.py)

逐边平方偏差的全副本最优值由六个有限代数方程唯一隔离在指定盒内。三份即可精确达到，全部最优场由正交三标架参数化。在该带荷链的整个规范轨道上，三份场的列行列式给出手征相位；增至四份及以上，仅在最优场上就出现拓扑障碍。[取等分类与等变相位](replay/Ω复算说明.md#三份基本场的精确最优值与手征相位) · [精确最优值证书](replay/ch39-higgs-exact-optimum.py)

在距粗糙参考规范轨道小于 $2\cdot10^{-12}$ 的整块开集上，三份场的近最优域可用四条和乐构造非零等变手征测度。四份及以上在每条扰动链上仍遇到相位障碍。六种匹配的零点规范权都给该开集正概率。[开域构造](replay/Ω复算说明.md#把三份场的手征相位推广到正概率粗糙开集) · [和乐间隙证书](replay/ch39-higgs-rough-open-set.py)

将三副本取为四面体三配对空间后，行列式单位相位的四次幂同时满足配对置换与规范中心荷。每方向 57 个贝伦德壳状态全部允许此相位，56 个能协变选取最优密度，48 个能协变选取有序最优场。[球壳与手征相位](replay/Ω复算说明.md#贝伦德球壳上的配对置换手征相位与三份场的选取) · [有限枚举](replay/ch39-shell-higgs-phase.py)

固定三模最优输运概率，前五项零点色圆谐波要求的稀有质量迫使独立均匀标签最少为四。四标签和直接采用十九点贝伦德壳的两项构造，对第 11485–11490 个零点全部通过 $2^{53}$ 个有界微步的精确匹配认证。[算术—输运联合构造](replay/Ω复算说明.md#用同一组三模权重匹配六个零点的极小圆弧谐波) · [区间复算](replay/ch39-higgs-arc-weights.py)

第六个零点色圆谐波排除原四标签方案及其全部重新调参。固定最优三模权重时，三个有理多项式共同给出至少五个均匀标签，五标签和十九点贝伦德壳的六节点构造分别达到六项精确匹配。[第六项与最小数证明](replay/Ω复算说明.md#第六项零点谐波要求第五个均匀标签) · [复算程序](replay/ch39-higgs-sixth-harmonic.py)

对六个匹配零点，前六项谐波恰需 76 个等权状态，允许 $10^{-12}$ 的逐项误差仍排除 75 态。十九点贝伦德壳乘四维内部空间可精确达到。五方向分别匹配需 380 态；仅匹配总平均时，一般标签需 80 态、均匀壳需 95 态。[六谐波最小壳计数](replay/Ω复算说明.md#六项极小圆弧谐波恰需七十六个等权状态) · [有限证书](replay/ch39-sixth-shell-cardinality.py)

从零点色圆面权直接取最近邻接受率，可在 $2^{29}$ 点有限环上同时逼近前 $30484478$ 项谐波，保留首次负号。另一个按剩余圆周质量停住的有理过程在最短 $2^{28}$ 步得到同一有限分布。[有限圆环构造](replay/Ω复算说明.md#用当前位置决定极小圆弧的跳转概率) · [弦长与误差证书](replay/ch39-local-color-dynamics.py)

在固定有限 $SU(5)$ 子群内，所有距单位小于 $1/2$ 的生成元产生阿贝尔子群。放宽为有限代数路径后，25 个最少等权 Weyl 端点可精确实现 Haar 一次共轭及两端点的交换子均值 $24/25$；每个非恒等端点恰需 168662972 步。[非交换极小圆弧](replay/Ω复算说明.md#非交换色方向的有限矩阵群障碍与二十五个端点) · [有限相位证书](replay/ch39-finite-nonabelian-arcs.py)

十个二维转动和正的代数节点给出任意指定次数的 $SU(5)$ Haar 求积。在六个匹配零点的放大面权下，至多百万面的有限格上，单边次数至多四且模至多一的多项式期望可统一逼近到 $10^{-20}$。[有限格求积与尺度](replay/Ω复算说明.md#完整非交换面权的有限代数求积) · [四阶 Haar 核与误差证书](replay/ch39-su5-weighted-cubature.py)

利用完整外代数行列式与精确特征标卷积，实际算出六个零点在放大 $SU(5)$ 单面上的实迹均值，从 $1.540434462$ 递减至 $1.538878040$，相邻差均大于 $0.00019506$。单样本方差在 $9.55$ 与 $9.57$ 之间。[六行结果与公式](replay/Ω复算说明.md#六个零点在完整放大单面上的平均实迹) · [整数卷积证书](replay/ch39-amplified-su5-trace.py)

六个匹配高度的放大 $SU(5)$ 面两两粘合并平均边界标架，得到 $0.08561<H<0.08580$ 的方向刚度。将此两面因子乘入裸色边界读数后，对同一目标 $I_3\ge35$ 的公共标定至少有一项误差大于 $1.4608$。[两面边界曲率](replay/Ω复算说明.md#两张放大面粘合后的边界刚度) · [Casimir 卷积](replay/ch39-glued-face-stiffness.py)

六个匹配高度的真实三角三面圆盘都增加正的各向同性边界刚度，裸面与装饰面的共同标定误差至少为 $0.0445$。单面卷积最慢的非平凡模式均在弱双重态，其他非基本块范数小于 $0.0448$；任意面数的基本 Wilson 迹有显式双指数式。[三面圆盘与卷积](replay/Ω复算说明.md#三面圆盘的统一阈值与面卷积的最慢模式) · [全表示谱界证书](replay/ch39-triangular-disk-threshold.py)

把每个粗面剖成三个独立内辐条三角后，完整四维共享粗边格的总条件影响小于 $0.245$。四次和五次卷积面权下，简单中心带荷 Wilson 回路分别有底数 $0.74$ 和 $0.043$ 的最小模五填充面积上界。[四维边界影响与面积律](replay/Ω复算说明.md#三角细分后完整四维粗格上的边界影响与-wilson-面积界) · [有理常数](replay/ch39-refined-four-dimensional-mixing.py)

实际三面剖分的完整四维粗格上，非零中心荷的坐标矩形 Wilson 迹满足 $|\mathbb E W(R,T)|\le0.147^{RT}$。加入原有 $\kappa\le1/8$ 的粗边弱平面伴随输运后，底数可取 $0.171$。[薄层中心变换与面积律](replay/Ω复算说明.md#三面细分四维格的矩形-wilson-面积律) · [有限条带复算](replay/ch39-three-face-rectangle-area.py)

协变平行的基本希格斯落在弱平面时，放大面权约化为 $SU(4)$ 类函数。算出六个高度的基本与外平方输运率；在四次、五次卷积四维格上，完整基本 Wilson 迹距单态值 $1/5$ 分别按 $0.572^{RT}$、$0.033^{RT}$ 控制。[约化与单态余量](replay/Ω复算说明.md#平行希格斯约化下的-wilson-读数与单态余量) · [四行特征标复算](replay/ch39-higgs-reduced-wilson.py)

对完整 $SU(5)$ Haar 边增加有限希格斯动能后，球冠概率与 $SU(4)$ 条件纤维给出 Wilson 期望距平行约化的显式误差。在所列百万量级有限格计数和 $\kappa=2^{115}$ 下误差小于 $10^{-7}$。[有限动能比较](replay/Ω复算说明.md#有限希格斯动能系数如何逼近平行约化) · [常数证书](replay/ch39-finite-higgs-pinning.py)

在 $5^4$ 周期格上，有限希格斯动能使手征测度截面有了显式概率界。取 $\kappa=2^{115}$ 时，核谱隙超过 $1/100$ 的截面域概率大于 $2^{-1564585}$；取所列更大有限系数后，有隙截面域的概率超过 $99.9\%$。[谱隙与概率证明](replay/Ω复算说明.md#有限动能下手征测度截面的概率) · [整数证书](replay/ch39-higgs-gap-probability.py)

对任意有限 $\kappa\ge0$，用四列希格斯标架和一条独立对角边的复读数，可以在满玻色概率开域上构造光滑等变手征测度截面。有隙区域内额外剔除集的实余维至少二。[构造与例外集](replay/Ω复算说明.md#一条对角边确定满概率域上的手征测度相位) · [Wronskian 复算](replay/ch39-spectator-measure-phase.py)

在每个顶点读取同一方向对角边的两个复坐标，可将满概率手征相位选取得与全部格点平移相容，额外缺陷仍有至少二的实余维。[平移等变相位](replay/Ω复算说明.md#与格点平移相容的手征测度相位) · [插值与概率复算](replay/ch39-translation-measure-phase.py)

在共同谱隙至少为 $\delta$ 的近似平行希格斯邻域，原五步核的极分解测度截面具有体积无关的局域性界。距边变分支撑 $D$ 的背景改动对测度流的影响至多 $2^{45}\delta^{-4}(1+\delta^2/2^{18})^{-2D}$。[测度流的距离估计](replay/Ω复算说明.md#有隙希格斯邻域中测度流的距离衰减) · [有限矩阵复算](replay/ch39-local-measure-current.py)

给定任意正谱窗口和置信度，存在显式有限盒，使 $\bar5,10$ 两核同时出现近零模。概率界对所有基本希格斯动能系数一致，严格平行 $SU(4)$ 约化也适用。[大盒近零谱](replay/Ω复算说明.md#任意希格斯动能强度下的大盒近零谱) · [常数复算](replay/ch39-higgs-uniform-low-spectrum.py)

在有序正交基本希格斯模型中，三份场留下的 $SU(2)$ 已足以让两个核在大盒同时出现近零模。四份场要以固定置信度维持 $1/100$ 的共同谱隙，有限动能系数随盒边长的增长阶恰为对数。[正交场数与固定谱隙](replay/Ω复算说明.md#维持固定核谱隙需要几份正交希格斯) · [双重态代数证书](replay/ch39-higgs-rank-gap.py)

四份正交基本场强约束规范边时，简单 $P$ 步 Wilson 回路的归一实迹亏量首项为 $9P/(5\kappa)$。在 $\kappa=2^{115}$，三角读数乘以 $\kappa$ 后的亏量距 $27/5$ 小于 $1/2500$，对六种算术面权和任意该型盒一致。[四标架 Wilson 涨落](replay/Ω复算说明.md#四份基本场保护谱隙时的局部-wilson-涨落) · [矩与误差证书](replay/ch39-rank-four-wilson.py)

在 $\kappa=2^{115}$ 的四标架模型中，只更换一张三角面的零点编号，其基本 Wilson 实迹的期望即可区分全部六个高度。五个相邻差乘 $\kappa^2$ 后均大于 $0.00268976$。[六个高度的三角响应](replay/Ω复算说明.md#强希格斯动能下六个零点的三角读数差) · [协方差与零点区间](replay/ch39-pinned-height-contrast.py)

在完整周期格上同时更换所有三角面的零点高度，任一基本三角 Wilson 实迹的平均仍严格区分六个高度。对两种 Kuhn 三角类型，五次相邻更换的读数差乘 $\kappa^2$ 后均分别大于 $0.01075$、$0.01254$（$\kappa=2^{115}$）。[全格同高度响应](replay/Ω复算说明.md#全格同时更换零点高度时的三角响应) · [面型与影响界证书](replay/ch39-homogeneous-height-response.py)

若六个同高度格模型中的每一个都要求至少 $95\%$ 判对率，则顶点数乘独立构型数必须大于 $6700\kappa^2$。达到 $180000\kappa^2$ 后，全格平均面读数足够分类（$\kappa=2^{115}$）。[高度识别的数据量](replay/Ω复算说明.md#用有限次抽样识别全格的零点编号) · [信息界与分类常数](replay/ch39-height-information.py)

十九点贝伦德壳的重子三重相位在任一规范边上的破缺由两端弱平面的两个主角精确决定。四标架模型中两表示的平均破缺乘 $\kappa$ 后分别近于 27、81；最近弱平面输运可在指定有隙域恢复选择定则。[壳相位与规范输运](replay/Ω复算说明.md#贝伦德壳的重子三重相位在规范边上破缺多少) · [主角证书](replay/ch39-shell-triality-leakage.py)

贝伦德壳的三重相位可保持每条弱平面输运而在费米子测度上带荷。$5^4$ 电磁磁通给 $J=100$；已有一份平行弱基本向量时，第二个独立平行方向使所有有隙背景的三重 Jacobian 恒为一。[三重 Jacobian 检验](replay/Ω复算说明.md#贝伦德壳三重选择定则的费米子测度检验) · [625 个磁通赋值](replay/ch39-shell-triality-jacobian.py)

若把贝伦德壳三重作用提升为逐点离散规范作用，连续 $U(2)$ 行列式边与三次根边会共同进入测度荷。$5^4$ 盒的 25 个磁块给出 $I(S)=16,\ J=32$，产生非平凡三重相位。[混合磁通反例](replay/Ω复算说明.md#将壳的三重作用提升为逐点规范作用会出现什么) · [区间惯性证书](replay/ch39-local-triality-mixed-flux.py)

在 $U(2)\times\mathbb Z_3$ 有隙模型中保留原物种，允许任意整数行列式荷的 $SU(2)$ 单态补场。四种有限磁通证明至少要加四个，共轭配对恰好达到。[最少补场](replay/Ω复算说明.md#局域三重模型的最少行列式特征标补场) · [四背景荷表](replay/ch39-triality-mirror-minimum.py)

若保持残余规范对称的质量仍保留全部原轻物种，则轻补场的行列式荷平方和至少为四，等号时带荷补场谱唯一。每个连续统轻副本给标准归一残余阿贝尔一圈系数至少增加 $8/9$。[质量配对与跑动](replay/Ω复算说明.md#保留轻手征账本时补场留下的跑动阈值) · [阈值复算](replay/ch39-light-spectator-threshold.py)

按贝伦德壳的同一超荷函数为新增物种赋三重荷，纯超荷单态无法修复局域测度。两套共轭磁通证明，在完整 $SU(5)$ 多重态中唯一最小补全是 $\mathbf5\oplus\overline{\mathbf{10}}$，新增复维数十五。[统一多重态与阈值](replay/Ω复算说明.md#将补场提升到弱色群及完整统一多重态) · [两探针权表](replay/ch39-triality-unified-multiplets.py)

局域三重边场若平坦但绕周期一周有非平凡相位，$5^4$ 粗糙背景仍给 $I(DS)=19,\ I(DS^{-1})=18$。给出只涉及行列式方格平滑性或谱隙与盒长的充分条件，在全部平坦扇区恢复截面。[平坦和乐反例与充分条件](replay/Ω复算说明.md#平坦的三重边场是否足以避开混合障碍) · [五十个厄米块](replay/ch39-flat-triality-holonomy.py)

沿用 $1$ TeV 起点的一圈规范跑动，一份完整镜像代任意分裂仍留中心输入最小偏差 $0.08719933\ldots$。两份、三份实现三支精确相交的最小质量比约为 $1.578\times10^6$、$13552.33$。[镜像阈值的下界与达到式](replay/Ω复算说明.md#镜像阈值能否使三支一圈耦合精确相交) · [一圈区间证书](replay/ch39-mirror-threshold-hierarchy.py)

沿用一份镜像代，改用两圈规范及一圈 Yukawa 跑动后，$Q,L$ 共同阈值取 $7.39$ 至 $9.49$ TeV 范围内的适当值可使三支恰相交。交点位于 $(4.676,4.827)\times10^{14}$ GeV。[两圈交汇与假设](replay/Ω复算说明.md#一份镜像代在两圈方程中的交汇) · [区间积分](replay/ch39-two-loop-mirror-crossing.py)

用一对矢量型完整多重态及一个对角伴随期望值，可用全实参数产生 $Q,L$ 轻、$u,d,e$ 重的质量关系。沿该受限阈值族认证两圈三支交点在 $(5.27,5.81)\times10^{14}$ GeV。[规范不变质量与交汇](replay/Ω复算说明.md#由伴随标量产生的矢量型阈值与两圈交汇) · [区间证书](replay/ch39-vectorlike-adjoint-threshold.py)

要求完整 $SU(5)$ 顶点与贝伦德壳的逐物种三重相位同时闭合时，十五维物质空间上最小紧实代数为 $\mathfrak{su}(5)\oplus\mathfrak{su}(10)$。十维块中一条重根可被相位投影拆出单独矩阵单位。[重生成元与代数闭合](replay/Ω复算说明.md#完整规范顶点在壳三重相位下生成的李代数) · [有限矩阵单位证书](replay/ch39-triality-gauge-closure.py)

两份带不同离散荷的矩阵标量可留下标准模型规范群与贝伦德壳三重相位。对指定互补投影真空，六次势可选出色三平面，所有四次势都使一个不等价的星形构型同能。[真空与势的次数](replay/Ω复算说明.md#保留壳三重相位的色弱真空与六次势) · [整数收缩证书](replay/ch39-triality-locking-vacuum.py)

在规范化标量动能下，三重相位真空给出全部 111 个有质量的规范方向。在 $\mu_V=\sqrt{2}\,v g_{\rm low}$ 处，三支的重矢量一圈对数匹配相等。[重矢量谱与匹配尺度](replay/Ω复算说明.md#保留三重相位的真空中的重规范玻色子) · [生成元与权迹证书](replay/ch39-locking-vector-spectrum.py)

保持壳对称性的弱瞬子要求轻家族数是三的倍数。三代时可显式抵消两个高能规范因子的立方反常，使额外物质全部有质量，同时留下 45 个轻手征分量。[三代与重质量构造](replay/Ω复算说明.md#三代手征物质与不破坏壳相位的重费米子质量) · [配对与反常证书](replay/ch39-three-family-locking-masses.py)

选定六次势的五个系数后，四百个实标量分量给出 111 个规范轨道零方向、一个单态相位和 288 个有质量方向。最小正质量平方为 $(5-\sqrt{13})v^2$。[全谱与三支阈值指数](replay/Ω复算说明.md#六次势的物理标量全谱) · [整数质量矩阵](replay/ch39-locking-scalar-spectrum.py)

同一个三代模型计入全部带荷标量、重矢量与重费米子后，在一圈匹配下可重现三支输入。含有限项的一例给 $v\in(7.5628,7.5630)\times10^{14}$ GeV，六个重 Yukawa 的几何平均比约为 $4.61\times10^{-5}$。[耦合匹配与层级条件](replay/Ω复算说明.md#用同一组色弱真空质量匹配三支低能耦合) · [区间证书](replay/ch39-locking-coupling-match.py)

把重质量比取作单零点强度时，指定低能中心值和两支高能 $\alpha\le1/4$ 只准许第 52 个零点。一个独立的有限候选是十九点壳最短弧的四次交替抽样，概率精确为 $6/19^4$，同样允许三支耦合匹配。[零点编号、敏感性和最短弧](replay/Ω复算说明.md#由一圈质量层级检验零点强度与十九点壳的最短弧) · [区间与整数证书](replay/ch39-shell-zero-mass-hierarchy.py)

在十九点壳的三态有限传播中，重质量比窗口唯一选出三条最短弧，精确返回为 $361/7840980$。加入任意下一层等权边，即使每条边独立选择相位，返回也超过窗口。[最短弧与连接相位](replay/Ω复算说明.md#三态有限传播对最短弧的选择与相位障碍) · [有限矩阵证书](replay/ch39-shortest-arc-transfer.py)

在十九点壳首个含环截断上，边权取 $(12/d)^p$ 并将 RH 相位写入三角环时，三次是满足重质量匹配的最小非负整数幂。六个高零点留下严格递增、约 $10^{-23}$ 的相邻分裂。[含环壳与长度衰减](replay/Ω复算说明.md#首个含环球壳截断中的零点相位与衰减次数) · [有理函数和区间证书](replay/ch39-weighted-arc-zero-phase.py)

用同一零点提供球壳环相位与规范面权，并取格距 $1/v$、树级色刚度 $1/g_{\rm low}^2$ 时，固定中心输入只有第 7003 个零点给出书中五位数字的裸普朗克标度。改变弱耦合约万分之 0.71 即可使原六个高零点分别精确对中。[联合标度与输入灵敏度](replay/Ω复算说明.md#同一零点下重新联立球壳质量与裸牛顿标度) · [相邻零点区间证书](replay/ch39-common-shell-planck-scale.py)

联合规范与裸牛顿标度的匹配对输入分辨率敏感。允许三支低能耦合相对中心各改变百万分之一时，共有 182 个正零点能精确对中同一标度，完整范围是第 6913–7094 个。[输入窗的完整计数](replay/Ω复算说明.md#百万分之一输入窗能容纳多少个正零点) · [端点证书](replay/ch39-zero-input-resolution.py)

即使独立离散边场取单位，三代手征物质在一个完全有隙的粗糙连续环面背景上仍带测度荷 144。任何在该真空具有普通对称质量的重场都无法修复这个反例。其一般条件是线场指数满足平行四边形恒等式。[二次指数律与有限格反例](replay/Ω复算说明.md#无离散边场时连续稳定子强制的指数平行四边形律) · [环面权证书](replay/ch39-diagonal-index-quadraticity.py)

三代在所构造磁通上的整数超荷测度荷是 $-288$，障碍延伸到非对角 $H$ 链的正 Haar 测度开集。允许五维和十维分别改用有限路径核时，非零平滑指数仍足以推出某处的开集反例。[超荷与开集](replay/Ω复算说明.md#超荷中心在非对角开集上的测度障碍) · [有限检验](replay/ch39-hypercharge-open-obstruction.py)

对任意满足方格小转数界的对角连续链及平坦三重边场，在其整个规范轨道的某个开放邻域内存在光滑等变测度。例子具有非零指数，并在保持壳对称性的作用量下排除 $\Delta B=1$ 局域项。[非零磁通轨道与测度](replay/Ω复算说明.md#非零平滑磁通轨道附近的手征测度与重子选择定则) · [Pfaffian 权证书](replay/ch39-smooth-flux-measure-orbits.py)

固定生成树后，可在一整族任意有隙色链、足够小的弱和乐及 81 种平坦三重周期扇区上，用同一有限矩阵公式选择规范等变测度。该域包含非交换色链和非零磁通。[全域配对与误差界](replay/Ω复算说明.md#在整个有隙色链族上选择手征测度) · [权与扰动预算](replay/ch39-global-color-measure.py)

电弱希格斯的壳荷为一时，保持其方向的群为 $U(3)\times\mathbb Z_3$。每代七个带荷分量与其共轭精确配对，因而即使离散边有粗糙磁通，也能在有隙的约化背景上构造测度并禁止 $\Delta B=1$ 局域项。[电弱希格斯与重子三重性](replay/Ω复算说明.md#电弱希格斯留下的重子三重性与粗糙边上的测度) · [精确权配对](replay/ch39-higgs-baryon-triality-measure.py)

加入每代一个中性右手分量后，可写出即使希格斯为零也有定义的局域 Wilson–Yukawa 多项式。自由破缺背景只有一个轻动量锥，希格斯恒零时十六个角点全部恢复。[有限作用量与镜像谱](replay/Ω复算说明.md#希格斯为零时仍有定义的-wilsonyukawa-有限调节器) · [协变性与角点证书](replay/ch39-polynomial-wilson-yukawa.py)

壳三重性允许的轻场重子数破坏算符最低为维数 15，同时保持 $B-L$ 时最低为 18。只含守恒双线性的四步 Wilson–Yukawa 模型有过强的连续重子数对称性，无法直接产生三代弱瞬子顶点。[最低维数与瞬子检验](replay/Ω复算说明.md#重子三重性允许的最小重子数破坏算符) · [Grassmann 证书](replay/ch39-baryon-triality-operator-floor.py)

五步调节器取质量 $1/16$ 时每个显式家族只有一个自由锥。对平滑对角背景，三份账本的重子及轻子指数均为弱丛第二陈数的三倍，并有有限盒上恰等于三的例子。[单锥与三代指数](replay/Ω复算说明.md#单锥五步核与三代重子轻子指数) · [磁通权证书](replay/ch39-one-cone-baryon-index.py)

在 $2^4$ 格的显式混合磁通上，三代十二费米子局域插入确实饱和全部零模。固定背景未归一化的积分模至少为 $8(0.99)^{720}/16^5$。[十六格零模与非零插入](replay/Ω复算说明.md#十六个格点上的十二费米子零模饱和) · [有理框架与球算术证书](replay/ch39-saturated-twelve-weyl.py)

在 $2^4$ 格上构造纯 $SU(2)$ 的奇指数弱链。十二份双重态的实配对使三代 $QQQL$ 乘积的费米子积分处处同号，故对任意严格正的可积弱规范权，完成规范链积分后仍有非零的 $\Delta B=\Delta L=3$ 顶点。[纯弱积分与定号证明](replay/Ω复算说明.md#纯弱规范场积分后的非零三代顶点) · [128 阶谱证书](replay/ch39-pure-weak-integrated-vertex.py)

在十六格纯弱模型中，逐面代入先前六个 RH 高度，三代重子数顶点的归一化期望均大于 $2^{-9472}$。任意更换全部面上的这六个编号，相对变化小于 $2.576\times10^{-7}$。[零点面权下的有限下界](replay/Ω复算说明.md#rh-面权下三代重子数顶点的有限下界) · [区间与体积证书](replay/ch39-rh-weighted-weak-vertex.py)

在全部纯弱链的有隙部分之上，为色场及超荷打开显式的正体积邻域。选用给定的条件 Haar 权后，RH 面权下全 $H$ 链积分的三代顶点模仍大于 $2^{-9474}$。[色、弱、超荷波动与相位误差](replay/Ω复算说明.md#加入色场与超荷波动后的有限顶点) · [行列式连续界](replay/ch39-full-gauge-vertex-neighborhood.py)

所有 $L\ge2^{22}$ 的周期盒都有显式的纯弱奇指数链。其每个方格距单位至多 $360464/L^2$，Wilson 作用的上界与体积无关。[平滑纯弱构造](replay/Ω复算说明.md#任意足够大盒上的平滑纯弱奇指数与一致作用界) · [截面与压缩误差证书](replay/ch39-smooth-pure-weak-index.py)

平坦规范匹配允许两个独立的标量曲率耦合。第 7003 个零点精确对中裸普朗克中心值所需的最小最大耦合为 $40.31438\ldots$，并强制标量交换产生至少 $944$ 的 $R^2$ 系数。[曲率耦合与可辨识性](replay/Ω复算说明.md#平坦规范数据对标量曲率耦合的辨识界限) · [曲率响应证书](replay/ch39-curvature-higgs-identifiability.py)

在含全部桥接费米子及矩阵标量的积群模型中，两圈规范跑动使 $SU(5)$ 在一圈匹配点的初始导数变正，$SU(10)$ 仍为负。符号界容许高能耦合比和六个重 Yukawa 在指定条件下变化。[积群两圈系数与符号界](replay/Ω复算说明.md#含全部重场的积群两圈规范跑动方向) · [有理群系数证书](replay/ch39-two-loop-product-beta.py)

取两支初始规范耦合相等和家族简并的桥接 Yukawa，两圈规范、一圈 Yukawa 的整个有限跑动显示，普朗克标度处 $\alpha_5$ 在 $(0.243,0.244)$，到约 $1.43\times10^{19}$ GeV 才穿过 $1/4$。[到普朗克能标的耦合流](replay/Ω复算说明.md#从含环零点匹配点到普朗克能标的耦合流) · [Taylor 区间积分](replay/ch39-bridge-flow-planck.py)

在保持同一色弱真空及壳三重性的前提下，只用四次势选出色三平面所需的最少新增标量实维数恰为 24。一份实伴随场达到下界，并改变重矢量对数的共同匹配尺度。[四次势与最小新增表示](replay/Ω复算说明.md#只用四次势选择色三平面的最少新增标量) · [Weyl 维数证书](replay/ch39-quartic-adjoint-lock.py)

等真空尺度的四次势有 312 个有质量实方向。在指定一圈中心输入下，四次均匀抽取的可行事件基数为七，单零点强度与宽耦合上界则选出第 47、48 个零点。

四次势的三支带荷阈值对尺度比只依赖四个多项式。取伴随尺度比 11/25 或 2，原六个最短弧事件及六个含环零点读数均通过严格耦合窗。

联立书中的裸普朗克标度后，第 11485–11490 个零点各有两个正尺度比根，其中小根通过重 Yukawa 界。一个共同的尺度比在五位舍入窗内至多兼容两个编号。

四次势的小尺度分支上，家族等幅的两圈规范与一圈 Yukawa 流不能全程保持两支均小于等于 1/4。取高能耦合比 33/20，全程两支都小于 0.31。

保持三支一圈匹配的质量乘积，允许两个重家族取较大 Yukawa 后，六个高零点的小分支各有一条全程规范耦合都低于 1/4 的显式两圈轨迹。

含基本五维场门户的标量两体接触散射给共同四次系数上界约 0.09728548。取 1/12 可通过全部接触通道的树级检验，并对中六个候选零点的裸普朗克标度。

只调整伴随自势一项后，家族等幅即可同时通过匹配点的标量接触界、裸普朗克标度匹配及全程规范与 Yukawa 界。第 11485 个舍入解可取有理尺度比 76/471。

任意生成的标量四次张量下，最小手征谱的实伴随平均满足严格的一圈增长不等式。原势产生独立双迹项，从正势出发的完全渐近自由受阻。

对六个中心解和一个有理舍入解，一圈标量跑动使 X 的二体单态至迟在 1.826 倍匹配能标超过树级接触界。规范与 Yukawa 的单独上界可以延伸到更高能标。

允许任意高能规范耦合比、任意 X 家族分配及非负 Y 径向平均，只要匹配点三份 Y Yukawa 都不超过千分之一，微扰界就无法在指定模型中维持至 79.131 倍匹配能标。

在新增 SU(5) 基本 Dirac 费米子的指定一圈类中，至少四份才可在新规范与 Yukawa 趋零时反转伴随平均的初始斜率。实际色三平面方向的初始斜率仍为正。

若要求每个纯伴随方向的初始四次导数均负，且新增矢量 SU(5) 费米子的一圈规范与 Yukawa 子系统趋零，带荷表示唯一为一个基本加一个外平方。可选质量使三支新增阈值相消。

混合新增表示的三支实阈值相消强制外平方裸质量带相对复相位。若将外平方的质量乘积相位认同为 RH 相位，其可行编号恰为第 2–23 个；另要求色弱行列式相位相同则集合为空。

在原贝伦德壳含环图中，同一高零点能以多次绕行产生所需质量相位。第 11485、11486 个至少需 263 边，其余四个至少需 264 边；三态读出分别为 265 和 268 边。

用六个代数根合计一切长度后，原三次弦权传播中能实现质量相位的闭路绝对权重约为 2.79×10⁻⁸⁴⁵ 或 1.01×10⁻⁸⁵¹，取决于主零点所在组。

保持同一高零点相位和三态质量读数时，首个含环图上的任意非负边权都将相容绕行的总绝对权重限制在 9.79×10⁻²⁸⁷ 以下。等权重新标定也给出了显式例子。

为单位三角输运接一个内部状态的酉端口，六个高零点可同时适用的最小整数相位增益为 132。用 1/19 作正交矩阵参数，得到有理端口及增益 361。

十九点壳的两个完整寄存器给等权反射增益 361；不同置换轨道的点对去掉极点最近邻恰余 132 对，达到共同整数增益下界。

在六个指定候选和小尺度分支中，固定模型输入、要求色弱相位相同并容许书中五位舍入时，唯一组合为第 11490 个零点和增益 624。共同调整新增 Yukawa 比值不到 0.067% 即可让六个编号各自在精确中心满足同一端口。

对第 11490 个零点、624 通道的舍入解计入完整的新增费米子后，标量接触界在不到两倍匹配尺度时已越界；规范两圈单独外推也在普朗克标度前超过四分之一。

行列式角的衰变常数为 v/√5，其靶数对两个简单规范因子均无连续混合反常。624 通道解中，新增色、弱重费米子的公共行列式相位在实 Yukawa 基底约为 −0.196124 弧度。

对于第 39 章的经典锁定真空，已求出有限环带及均匀边环在指定行列式绕数下的准确最小能量。三家族重质量行列式在任意标量背景上都分为三个十阶因子。边界单位绕行使三个因子各须在圆盘内退化一次或多次，可以在半径恰为一半的三个不同点各实现一个简单零点。

允许的裸质量可以把原本分离的三个重质量零点全部移除。在第 11490 个零点、624 通道的算例上，调整两支桥接 Yukawa 使两块的一圈质量对数各自精确恢复，整个填充圆盘的三十个重质量处处大于 $3.2688\times10^9$ GeV。等混合轻态在均匀有限环上读到靶中心相位的一半。

若还固定每代的贝伦德壳质量比，在单一轻重裸质量项下恢复两块一圈阈值，就迫使两代的桥接 Yukawa 相差约 2.17 万倍。在 $|x_a|\le\sqrt{4\pi}$ 下混合质量的准确最小值约为 $6.63895\times10^{13}$ GeV。混合轻家族所读的单位绕行相位小于 $1.336\times10^{-6}$ 弧度。

将非零混合、逐家族壳比与两块一圈阈值同时匹配后，三支比例的一圈导数必有正有负。初始斜率的标准差至少是平均斜率绝对值的 2.0412 倍。一组严格内点在 $(8.35,8.37)\times10^{14}$ GeV 首次出现桥接 Yukawa 平方达到 $4\pi$。

在二维球面乘三阶透镜空间的具体自旋背景上，靶数磁通 $m$ 与外部三重平坦线 $k$ 的手征费米子相位为 $\exp(-2\pi i m k^2/3)$（按文中取向与相对相位约定）。忠实单位通量与覆盖圆的单位通量都检出阶三混合反常。

只要两份矩阵标量保持单位靶数，重新分配三个原家族的连续荷也无法消去已发现的阶三混合相位。在只增添带行列式荷与外部三重荷的 Weyl 规范单态时，四场恰好足够，三场以内均不够。四个混合自旋配边生成元逐项相消。

四单态补偿谱可完全分类。用原锁定标量给这四个场满秩质量，最低可达维十三，取两条外部带荷线的忠实行列式荷为 $1,-2$ 即可。若另选单位系数和普朗克抑制标尺，该例给出的质量约为 $8.83\times10^{-25}$ GeV。

行列式绕行 $k$ 圈在弦上留下 $k\bmod3$ 的离散反常流入。九元循环群是可平凡化这类三上链的最小有限扩张。若要求以带标签的壳点作忠实置换并投回原坐标轮换，十九点贝伦德壳最少要扩为 25 个状态。

两份各有 25 态的最小扩张壳寄存器，以全极点对为外端口，恰给 624 个内部通道。它们分为 85 个三循环与 41 个九循环；沿原有向三角形输运可复现第 11490 个零点的条件匹配，一个独立的三步差分测量能辨认九阶标签。

在完整内部回程满足镜像互易条件时，固定的等权单端口只能返回单位相位。采用两个镜像端口，偶态转为奇态的概率则保留零点高度信息。在增益 624 下，第 11490 个零点给 $0.00313342288284$，与其余五个候选的最小间距超过 $2.5995\times10^{-7}$。

在包含新增 $5+10$ Dirac 场的统一模型里，所有满足逐家族壳比的 624 通道质量匹配都受同一个能标上界约束。允许三代自由分裂，在既定规范与标量边界值下，规范、Yukawa 和标量接触微扰判据至迟在 $1.219\times10^{16}$ GeV 以前无法同时维持。

允许全部八个 Yukawa 任意选择，甚至放开球壳质量比与标量势初值，扩展模型的规范与 Yukawa 子系统仍有普遍能标上界。在 624 通道规范边界值处，$\alpha_i\le1/4$ 及全部 Yukawa 平方 $\le4\pi$ 无法同时维持到 $1.072\times10^{18}$ GeV。

已校订两矩阵标量的 $SU(10)$ 物质指数及所有相关跑动。624 通道等幅点的标量分波上界为 $1.127\times10^{15}$ GeV，单独外推的 $\alpha_5=1/4$ 交点约为 $6.13\times10^{16}$ GeV。

修正系数后的规范两圈与 Yukawa 一圈方程在十个非负平方坐标中有一个高斯点和 256 个带家族标签的非高斯点。每个固定点的 $SU(10)$ 耦合都为零。显式二次函数沿任何非定常轨迹严格增加。

从 624 通道的规范边界出发，允许全部八个 Yukawa 任意取有限初值，修正后的多项式跑动方程也必在有限对数尺度内越过任意给定的有限耦合界。显式有理不等式给出最大正规对数区间长度小于 42。

若新增 $5+10$ 的三支阈值只须相等，允许共同非零，则第 11485–11490 个零点全部可在增益 624 下精确匹配裸普朗克中心值。两支新增 Yukawa 比与每代壳比保持先前给定值，三代原桥接 Yukawa 的共同幅度只需改变不到 $0.015\%$。

相等的零动量阈值仍允许新增 $5+10$ 的类空真空极化区分候选。两个带荷质量矩给出无量纲组合 $1+\sqrt{1+4(\gamma/K)^2}$。在 $K=624$ 的六个高零点上，预测读数的最小间距大于 $0.0014825$。

取三支规范流的 $(5,3,-8)$ 组合，所有桥接重质量在一圈真空极化中逐块消去。由剩余重费米子的前三个负质量矩，只需知道两支新增 Yukawa 的大小顺序就能恢复 $\gamma/K$ 及其平方比。

在同一背景场一圈匹配处方中加入全部重标量和矢量，六个中心解的 $M_2/M_1^2$ 从 $5.366470948$ 单调降到 $5.366469163$。弱三重态带来最大的背景，新增重费米子在前两个矩中的相对大小约为 $2.75\times10^{-5}$ 和 $1.47\times10^{-9}$。

只让伴随自势系数相对改变至多 25 个百万分点，并逐编号重新对中裸标度，六个候选都能给出相同的完整重场矩比 $M_2/M_1^2=5.36647005$。这六组解的 $M_3/M_1^3$ 仍有超过 $4\times10^{-8}$ 的相邻间距。

固定共同势系数时，同时读取二阶与三阶极化矩，可在伴随自势的整个 ±25 ppm 窗口区分六个候选。再允许共同势系数相对改变不足 118 ppm，六个编号各有唯一一组参数能命中同一对指定读数。此时四阶归一矩依次增加，相邻差超过 $4.31\times10^{-12}$。[有限区间证书](replay/ch39-joint-moment-separation.py)

若局域反项的动量平方次数有已知上界，在其上方精确读取 52 个连续的完整重场极化矩，即可消去标量势参数，从四支重费米子质量比恢复有效零点高度。矢量即使与费米子等质量，其斜率权仍可按模 12 分开。该上界对应固定场内容与电流归一。[有限矩反演](replay/ch39-finite-moment-height.py)

在全部重场产生阈值之上，任意 52 个相异能点的精确吸收部就能唯一确定有效零点高度，任意实系数局域多项式均不影响此读数。若已识别最轻和最重的费米子阈值，两处阈值位置各精确到 3.42 ppm 足以分辨编号 11485–11490。[吸收部与阈值分辨率](replay/ch39-absorptive-zero-height.py)

在给定的一圈中心分支上，允许吸收部每点有 $5\times10^{-5}$ 的绝对误差、阈值共同比例有 100 ppm 偏差。两个能段各扫描四轮，最多 88 次读数便能分辨六个候选。边界上的 48 组带噪模拟全部复现了编号。[带噪吸收谱扫描](replay/ch39-noisy-threshold-grid.py)

壳镜像概率与一对已标识费米子阈值的比值满足纯有理关系。放开基本 Dirac 场的 Yukawa 系数时，六个零点各能在保留原匹配的同时，使原电流组合中的费米子信号在所有动量上相消，球壳的奇态读数仍为正。[壳镜像与阈值恒等式](replay/ch39-shell-threshold-identity.py)

第二组电流 $(5,-3,-2)/3$ 在与球壳对应的三支外平方费米子上保留模三可识别的阈值。三代桥接等幅时，即使新增基本 Yukawa 任取正值，固定能区中的 132 个精确吸收部读数也唯一决定六个候选中的编号。[第二组电流与有限采样](replay/ch39-complementary-current.py)

三代桥接质量各自分裂时，第二组电流仍可从 72 个连续精确矩给出阈值乘积 $\epsilon_n^{-6}$。其中各阈值允许重合，只须保留桥接质量乘积的壳匹配条件。六个候选的最小相对间距约 $9.655\times10^{-19}$。[完整电流中的球壳乘积](replay/ch39-split-shell-product.py)

固定裸普朗克中心，三个标量阈值和一个重矢量阈值给出与两项势系数无关的有理读数。四个位置各有 1 ppm 相对误差仍能分辨六个候选。只给五位舍入标尺时，恰有三对能产生第二组电流中完全相同的玻色谱。[四阈值判别与舍入反例](replay/ch39-boson-shell-invariant.py)

联合玻色阈值、三代费米子阈值乘积和一对已标识外平方阈值，可以独立反推绝对零点高度与整数端口增益。对六个 624 通道预测，书中五位普朗克标尺和每个阈值 1 ppm 的误差给出的连续增益估计均在 $(623.91,624.09)$ 内。[高度与增益反演](replay/ch39-independent-integer-gain.py)

有效增益 624 的实有理无损单端口最少需要四个内部通道。要求内部有忠实九阶置换且端口固定时最少十二个；要求投影到十九点壳时，一份 25 态扩张壳赋两类权 6、4 已能实现原响应。[最小有理通道与单壳反射](replay/ch39-rational-port-dimension.py)

用壳极点的三条最近邻弦作正反向比较，十二个提升态各有四种不同整数读数，另十二态各有六种。每态取两次有序读数得到 624 个通道。在这一构造与两份寄存器构造中，三步返回同一内部态的概率分别为 $10/13$ 与 $85/208$。[贝伦德壳的有向弦比较](replay/ch39-intrinsic-shell-comparisons.py)

要求 624 个比较通道每步沿弦长平方至多 56 的边回程时，原整数壳上有 216 个通道被困在独立单边。允许球面上的三分之一格中转后，九步可统一完成提升轮换和一次指定三角相位，公分母与公共步数均取到下界。[局部球壳回程](replay/ch39-local-shell-return.py)

三分之一格上的反射可用四跳汇合及四跳逆送实现，连同九步内部回程得到十七拍反馈周期。4489 个有限入射时格在第 76304 拍给六个不同的镜像概率。[局部反射与有限时格](replay/ch39-local-port-latency.py)

将同一批中转边接入质量传播时，只要固定旧传播块，任何收缩厄米扩张的旧点读数都严格增加。保留九步输运的 $12\le d^2\le56$ 三分之一格使六个读数均增加超过 $3.163\times10^{-5}$；六个候选所需的全边重标定互不相同。[同图质量传播的凸性障碍](replay/ch39-refined-mass-obstruction.py)

在非实三态时钟上，极点舒尔枢轴的虚部增量直接检出中转耦合。要准确复现 76 点图在原十九点上的三个完整时钟响应，固定原传播块时最少需要 38 个辅助态；允许作一个秩十九的正定修正时最少需要 19 个。两种极小构造共用有限有理矩阵。[三态时钟的最小辅助维数](replay/ch39-three-clock-minimal-memory.py)

在十九个可见点上精确重现三时钟响应，若旧传播块允许在平方弦距不超过 $D$ 时修正，最小辅助维数在 $392\le D<544$ 为 **24**，在 $544\le D<1152$ 为 **23**。中心到六个外点的固定内积恰好在 544 处解除。[书面证明](replay/Ω复算说明.md#六个外点与三时钟的两个精确辅助维数) · [外点证书](replay/ch39-three-clock-outer-pairs.py) · [九环证书](replay/ch39-three-clock-nine-cycle.py)

单个交叉块的排除给出较早的下界。联合列关系把两个下界推进到 $D<296$ 至少 25 态、$D<224$ 至少 26 态。[指定交叉块的有理排除](replay/ch39-three-clock-forced-entries.py)

若要求补全保持壳的三坐标循环置换，首次可用 24 态的平方弦距截止恰为 **392**。因此在 296、372 寻找更早的 24 态构造，必须容许补全破坏三循环。[全参数多项式排除](replay/ch39-three-clock-symmetric-cutoff.py) · [392 处的对称实现](replay/ch39-three-clock-nine-cycle.py)

限制原十九点传播修正的平方弦距时，在截止 1152、1376、1568 处准确复现三时钟响应最少分别需要 21、20、19 个辅助态。截止 56 时已证范围是 29 至 31。[弦距与辅助态数](replay/ch39-local-memory-rank.py) · [秩九障碍](replay/ch39-local-memory-null-vectors.py) · [十四列 Gram 因子](replay/ch39-local-gram-certificate.py) · [十三列 Gram 因子](replay/截止56的十三列Gram补全把三时钟辅助态上界降到32.md) · [置换对称的秩十二补全](replay/截止56的置换对称补全最小秩恰为12并把三时钟辅助态上界降到31.md)

在 `replay/` 或复算包解压目录中运行各节给出的命令。部分整数证书只依赖 Python 标准库。使用 Arb 的证书需要 `python-flint`。例如，以下命令分别核验超荷相位构造与第九个时间节点的舒尔枢轴比较。

```sh
cd replay
python3 ch39-native-hypercharge-filter.py
python3 ch39-heldout-schur-threshold.py
```

## 四步连续守卫相位

在相同的四个原生地址步上，地址 7 的两次回程可连续实现任意相对相位。两路均使用编程纯化，载体时序一致。现有 S 弧比较可在共同实际回程后接入该控制，也可使用独立载体的乘积时钟。原实验室时长下的乘积时钟构造保留两路固有时相等。谱相干版本需要标记谱酉及其到三个纯化子空间的受控操作。

- [四步构造与谱守卫证明](replay/native-purifier-continuous-phase-proof.txt)
- [奇异值和六个方程的区间复算](replay/native-purifier-continuous-phase-replay.py)
- [单载体障碍的复算](replay/s-arc-native-first-guard-replay.py)及[乘积时钟证明](replay/s-arc-native-product-clock-proof.txt)
- [地址 2 的八步构造](replay/native-purifier-four-loop-cover-proof.txt)及[六椭圆复算](replay/native-purifier-four-loop-cover-replay.py)

在复算目录运行 `python3 native-purifier-continuous-phase-replay.py`，需 SymPy 和 mpmath。

## 单载体四步等时与有限字母表限制

使用一只 Berger 时钟时，共用同一原生载体的两路经同步重参数化和水平回程，可在原实验室总时长内完成地址 7 的两次有守卫回程。结论沿用受控纯化和相干谱输入。有限字母表若要求精确复现每个 RH 标记相位，则所需词长至少随零点截断高度的二重对数增长。

- [单载体等时证明](replay/s-arc-four-step-same-register-timing-proof.txt)
- [严格时长余量复算](replay/s-arc-four-step-same-register-timing-replay.py)
- [有限字母表深度下界](replay/native-marked-unitary-finite-alphabet-bound.txt)

用 Python 3 运行时长复算。复算只依赖标准库。

## 共用载体的双钟单回程

把纯化因子分到两路后，每路仅执行一次地址 7 往返。在给定相干谱控制的条件下，两路实现连续相对谱相位。按两个带标签 Berger 时钟的最大速度共同重新计时，完整载体路径在原实验室总时长内严格类时，两只钟各自保持两路逐时相等。

- [双钟单回程证明](replay/s-arc-two-step-dual-clock-phase-proof.txt)及[七个方程的复算](replay/native-purifier-single-return-replay.py)
- [异步前向双钟证明](replay/s-arc-asynchronous-dual-clock-proof.txt)及[积分约束复算](replay/s-arc-asynchronous-dual-clock-replay.py)
- [串行四步的双钟下界](replay/native-dual-clock-leg-lower-bound-proof.txt)及[长度下界复算](replay/native-dual-clock-leg-lower-bound-replay.py)
- [行列式为一的平衡谱耦合](replay/native-balanced-spectral-lift-proof.txt)

三个复算均使用 Python 3 和 mpmath。单回程复算还使用 SymPy。

## 双钟谱耦合与相干相位副本

带空模的平衡谱耦合可由保留纵坐标模型中的两个交换 Pauli 半脉冲实现。载体双钟行程为静止控制留下严格多于 2a 的时间。单个素数相位副本配合固定三循环，可精确读取带已知衰减的 Landau 重叠。若接口仅提供同一零点的纯 Cayley 相位副本，在完整回返目标下，一致误差趋零的门槛为 n/T⁴→∞。

- [平衡谱耦合与时长证明](replay/s-arc-balanced-spectral-timing-proof.txt)及[区间复算](replay/s-arc-balanced-spectral-timing-replay.py)
- [相干程序的精确最坏误差与副本门槛](replay/native-coherent-phase-program-proof.txt)

运行时长复算需 Python 3 与 mpmath。

## 原生相位程序槽与 Cayley 查询门槛

将地址 30030 的固定循环放在独立辅助寄存器的载体静止槽，可用给定的一个素数相位副本得到精确的校准 Landau 重叠。载体的两个原生守卫和交叉伴随保持。若可相干查询 Cayley 相位以先制备程序，再用固定相对酉比较，完整回返误差一致趋零的查询门槛为 n/T²→∞。

- [分段原生程序循环](replay/native-staged-prime-phase-copy-proof.txt)
- [Cayley 相干查询制备门槛](replay/native-coherent-cayley-query-preparation-proof.txt)

## 一次与两次正交短弧的相干读出

在两条等时的逆 Gauss 短路径上，实际伴随可抵消每次回波共有的右因子。保持有向弦的框架漂移允许把二阶带符号信号放大到常数量级。Bell 对的迹读出与地址 30030 的素数相位副本相乘，给出复 Landau 重叠。两路须能受相干控制，并共享定时的有向弦参考。若参考试验可复现相位试验的条件振幅，随机截断允许在振幅逐标记漂移时作无偏校准。

- [相干回波与两个下界](replay/orthogonal-short-arc-coherent-landau-echo-proof.txt)
- [条件校准与截断误差](replay/orthogonal-echo-conditional-landau-calibration-proof.txt)
- [四元数与条件校准复算](replay/orthogonal-short-arc-landau-replay.py)

在复算目录运行 `python3 orthogonal-short-arc-landau-replay.py`，需要 SymPy。

## 原生切向迹与带标记素数相位

等时短弧取对称纬度后，交换二腿顺序的正向路径实现反向签名输运，并保留实际直角。普通右卦迹给出带符号的弦向读数。保留原始一阶谐波偏移时，奇次素数幂需要一次地址读取，偶次需要同一零点下两次独立重采样。配合条件几何标定，固定整数的相位均值给出尖锐高度截断的 Landau 读数。

- [等时正向逆输运](replay/orthogonal-forward-only-echo-proof.txt)
- [原生迹、素数幂读出和偏移误差界](replay/orthogonal-native-trace-landau-proof.txt)
- [切向迹和偏移系数复算](replay/orthogonal-native-trace-landau-replay.py)，使用 Python 3 和 SymPy。

## 隐藏地址与三元复合门的素数相位

普通四维门调用能无偏读出一个隐藏地址位，最小绝对输出界为 2。共享同一零点的三槽中，只要保留偏移，给定三元复合门的一次末端测量即可无偏恢复六个已分配素数所支持的固定整数相位乘以已知系数。

- [隐藏位下界、槽数和末端读数](replay/native-hidden-address-bit-proof.txt)
- [矩阵和偏移滤波复算](replay/native-hidden-address-bit-replay.py)，使用 Python 3 和 SymPy。

## 原生坐标端点与法向闭路读出

用两步纯左门词和普通四元数坐标基实现三元相位的双侧实探针。余因子恒等式还给出法向闭路的有向迹读出。固定门字母表与趋近恒等的几何输运之间有明确的算子距离界。闭路抵消了一阶顶点扰动，精度要求为相对短尺度趋零。偏移滤波的最小二阶矩和有限记录方案一并给出。

- [坐标探针、算子距离与闭路精度](replay/native-composite-coordinate-port-proof.txt)
- [最小二阶矩及有限偏移记录](replay/native-offset-filter-minimum-moment-proof.txt)
- [端点矩阵与滤波常数复算](replay/native-composite-coordinate-port-replay.py)，使用 Python 3 和 SymPy。

## 等时短弧的有理法向输运复算

先以高精度计算实际等时形状，再取保留相反端点纬度的有理法向。复算逐边精确核验双侧四元数公式，并检查交换腿序后的闭路是原闭路的逆。两个尺度都保留了放大后的有向弦信号。

[短弧与有理双侧输运复算](replay/orthogonal-mounted-echo-replay.py)，使用 Python 3、mpmath 和 SymPy。

## 有符号 AXIOM-Ω 几何和三元比较

一次有符号 Ω 比较给出几何迹的原生比例。保持同一三元复合输出，做两次独立有符号比较，可无偏恢复平方读数，最小绝对输出界为 4。三槽中的单次有符号二值比较无法提取同一卦上两个非零偶次谐波。

- [同输出比较、最优上界和谐波下界](replay/axiom-omega-ternary-readout-proof.txt)
- [有符号二值矩和原生矩阵复算](replay/axiom-omega-ternary-readout-replay.py)，使用 Python 3 和 SymPy。

## 同一零点上的三槽新抽样与实素数幂

在每个三槽门词只用一次有符号比较时，按每侧素数指数的奇偶计数即可确定精确读出的最少门词数。需要两词时，两词可在同一零点独立重采样偏移。偏移不记录时，均匀正的迹参考和切比雪夫递推仍给出素数幂相位的实部。

- [门词数上下界和二阶矩](replay/axiom-omega-fresh-packet-phase-proof.txt)
- [不记录偏移的实素数幂](replay/axiom-omega-unrecorded-offset-prime-proof.txt)
- [双侧门与指数模式复算](replay/axiom-omega-fresh-packet-phase-replay.py) · [参考迹与六个余弦复算](replay/axiom-omega-unrecorded-offset-prime-replay.py)，使用 Python 3 和 SymPy。

## 等时等回转角的短路径

对任意充分小的尺度，一次与两次正交路径可同时匹配端点、余弦乘积钟、实际弧长和闭路主旋角。定向弦保留二阶轴向差异。两读头独立倾斜时，首次可重合的极限倾角约为 7.32873 度。

- [解析形状、精确匹配和定向读数](replay/orthogonal-equal-trace-short-mounting-proof.txt)
- [区间核验与实际路径复算](replay/orthogonal-equal-trace-short-mounting-replay.py)，使用 Python 3、mpmath 和 SymPy。

## 同一短路径族的角差与形状反演

在同一等实际时长及等余弦乘积钟的解析路径族中，回转角匹配与总法向角匹配各有一个零点。定向弦的放大读数在共同钟标定下可稳定反演形状。

- [连续族、形状反演与钟误差](replay/orthogonal-short-mounting-clock-curve-proof.txt)
- [外向区间核验及实际路径复算](replay/orthogonal-short-mounting-clock-curve-replay.py)，使用 Python 3、mpmath 和 SymPy。

## 有时限的短路径校准与零点漂移

若每次几何回声的弧长有固定上限，在独立单比特模型中达到固定采样精度需要期望移动弧长 Θ(T² log² T)。同一零点可跨多轮保留时，重复读出几何增益只需一份 Ω 相位包。若先读出原零点相位，再在匹配的两臂中校准几何，则持续受限的高度漂移给出可量化的偏差界。

- [回声时限、最优取样与载体复位条件](replay/orthogonal-marked-motion-budget-proof.txt)
- [增益漂移、零点串扰与 Cayley 查询下界](replay/orthogonal-retained-gain-drift-proof.txt)
- [相关读数的精确有理数复算](replay/orthogonal-retained-gain-drift-replay.py)，使用 Python 3 的标准库。

## 四元数寄存器的态无关回声

左四元数回声的有符号读出具有标量效应。重复读出只需复位路径比特。实双侧动作可用四种普适平均选择消除自旋态依赖，四是最少选择数。从登记标量态出发，每步要求重叠 1/2 时，两门词达到最少门数。实切向旋转的平均增益保留短支定向弦符号。

- [标量效应、最少选择数和重叠约束](replay/orthogonal-state-independent-echo-proof.txt)
- [门词、四种选择的全部单门组合及定向读数复算](replay/orthogonal-state-independent-echo-replay.py)，使用 Python 3 标准库。

## 守卫法向环路的切向自旋平均

每步法向重叠为 1/2 的正规反高斯环路给出 49 个有理权重的准备选择。它们把实对称切向效应平均为标量。符号参考用相同三角环路的正向、逆向组合匹配两臂的弧长。包含参考时，每臂至多十八段辅助弧，体弧长上界为 3√2π。

- [规范输运、混合权重和共同钟条件](replay/orthogonal-canonical-guarded-tangent-echo-proof.txt)
- [实际三角环路及六个对称方向的精确复算](replay/orthogonal-canonical-guarded-tangent-echo-replay.py)，使用 Python 3 标准库，复用 #2176 的四元数运算。

## 五弧切向准备与三弧匹配参考

四弧无法对所有对称切向效应作标量化。正规图的五弧准备达到下界。两臂反向遍历同一三弧参考时，弧体反射匹配参考钟的前缀。赤道上，每臂辅助体弧长小于 2.884，最长五弧准备类的最小平均值约为 2.506。

- [最少准备弧数与正规图证书](replay/orthogonal-shortest-guarded-tangent-preparation-proof.txt) · [有理数复算](replay/orthogonal-shortest-guarded-tangent-preparation-replay.py)
- [三弧参考的前缀钟匹配](replay/orthogonal-three-arc-matched-tangent-reference-proof.txt)
- [赤道体弧长与区间对偶](replay/orthogonal-equatorial-guarded-arc-clock-proof.txt) · [区间复算](replay/orthogonal-equatorial-guarded-arc-clock-replay.py)，使用 Python 3 和 mpmath。

## 单边校准与镜像匹配参考

增加一个有理法向边校准及其逆后，原生双侧门可以编译切向准备和镜像参考。两种参考的恒定生成元轨迹逐点反射配对，度量钟前缀相同。连同制备每臂最多 40 脉冲。复算同时核验正规弧体的高度界和三个方向的有符号增益。

- [单边校准、参考钟与切向增益](replay/orthogonal-single-calibrated-edge-proof.txt)
- [守卫、运动轨迹与增益的精确复算](replay/orthogonal-single-calibrated-edge-replay.py)，使用 Python 3 标准库。
- [参考互换与短回声扰动界](replay/orthogonal-balanced-reference-error-proof.txt)

## 原生门的半程与精确三进分母

在实际停点检查守卫时，规范半重叠边等于原生双侧门的半程作用。五弧准备与三弧参考每臂至多八个半脉冲。左右速率的差可表现为切向扭转。若两侧恒定速率可交换，中点互换可精确消去该扭转。

- [半程门、停点守卫和速率交换](replay/orthogonal-half-literal-arc-proof.txt)
- [有向边、镜像参考和速率交换复算](replay/orthogonal-half-literal-arc-replay.py)
- [精确三进分母与原生输入标架等价](replay/orthogonal-half-literal-denominator-proof.txt)
- [门词约简、标架分类与整数首条可整除执行](replay/orthogonal-half-literal-denominator-replay.py)

两个复算脚本使用 Python 3 标准库。

## 有符号终点与等钟自旋提升

在正规图中，有符号终点与随动标架的联合目标由一个循环商相容条件刻画。最小切向分母为三的 m 次幂时，至多需 m+10 个半脉冲。两条八弧路径可以同时匹配钟前缀、有符号终点及全部向量作用，保留相反的连续 Spin(4) 提升。

- [有符号终点、随动标架及等钟路径](replay/orthogonal-half-literal-terminal-frame-proof.txt)
- [正规图及联合目标复算](replay/orthogonal-half-literal-terminal-frame-replay.py)
- [同有符号终点的相反自旋提升](replay/orthogonal-half-literal-spin-return-proof.txt)
- [八弧与六弧自旋提升及整除守卫复算](replay/orthogonal-half-literal-spin-return-replay.py)

两个复算脚本使用 Python 3 标准库。

## 共同复增益的校准

在同一个标记态上，原生地址 30030 和 3003 给出重叠 z/2 与 1/2。共用载体重叠时，等钟中心符号抵消共同偏置，反变量估计无偏恢复该零点的相位。已知增益下界时，期望读出次数具有最优的平方倒数阶。

- [原生校准、无偏估计与 Landau 读出](replay/orthogonal-central-gain-calibration-proof.txt)
- [原生门和反变量恒等式的精确复算](replay/orthogonal-central-gain-calibration-replay.py)，使用 Python 3 标准库。

## 程序坐标与路径的联合原生读出

一个相位程序 30030 与共用分析门 2310，使同一次路径读出给出信号和校准。三次全程原生门还可在共同钟下给出 1、−1、i、−i 四种自旋相位，使固定的 X 检测器读出复信号。

- [联合校准与等钟三门回路](replay/orthogonal-central-joint-program-readout-proof.txt)
- [分析基、原生门词和联合概率的精确复算](replay/orthogonal-central-joint-program-readout-replay.py)，使用 Python 3 标准库。

## 部分极化自旋参考下的相位读出

自旋取向已知且极化度与载体重叠有正下界时，一段三脉冲相位模块就能对标记相位作无偏估计。程序坐标给出虚部大小，带符号路径行列式给出方向。稀有程序事件触发随机次数的校准，期望读出成本达到最优平方倒数阶。

- [部分极化、单槽无偏估计和成本界](replay/orthogonal-partial-polarization-readout-proof.txt)
- [联合读出、几何计数和停止估计器的精确复算](replay/orthogonal-partial-polarization-readout-replay.py)，使用 Python 3 标准库。

## 载体相位漂移与带符号行列式

极化度与载体相位相关漂移时，行列式保号有精确的相位锥门槛。已知中心时，完整联合读出有更精确的可辨识判据与最优线性符号读出。门槛外可以构造共轭相位的完全同分布载体。

- [相关漂移与精确门槛](replay/orthogonal-polarization-drift-phase-cone-proof.txt) · [复算](replay/orthogonal-polarization-drift-phase-cone-replay.py)
- [已知相位中心时的完整读出](replay/orthogonal-known-cone-full-readout-proof.txt) · [复算](replay/orthogonal-known-cone-full-readout-replay.py)

两个复算脚本使用 Python 3 标准库。

## 多自旋模块的相位可辨识性

在共同载体状态与等时钟条件下，证明多自旋模块的完整联合律何时可以识别标记相位。精确复算检验两模块的不可辨识见证、三模块极值的有理夹逼与二项观测设置。

- [证明](replay/orthogonal-polarization-moment-hierarchy-proof.txt)
- [精确复算（Python 3）](replay/orthogonal-polarization-moment-hierarchy-replay.py)

## 原生闭合词与相关自旋副本

说明原生闭合词、横向标架和联合 Pauli 矩的关系，给出部分相关自旋副本的精确相位阈值及共轭相位见证。

- [证明](replay/orthogonal-native-spin-copy-threshold-proof.txt)
- [精确复算（Python 3）](replay/orthogonal-native-spin-copy-threshold-replay.py)

## 保持共同标架返回的带符号相位

给出每臂十个脉冲的等时钟构造。两臂均以恒等 Spin(4) 因子返回共同标架，三个独立自旋因子仍给出带符号虚部。

- [证明](replay/orthogonal-three-axis-common-frame-proof.txt)
- [精确复算（Python 3）](replay/orthogonal-three-axis-common-frame-replay.py)

## 带符号轴向历程与完整法向记录

给出带符号轴向历程完全一致的十脉冲排程，以及完整法向单次读数的辨识界。在可相干访问原生地址记录时，12 位奇偶性恢复带符号干涉项。

- [证明](replay/orthogonal-native-history-record-proof.txt)
- [精确复算（Python 3）](replay/orthogonal-native-history-record-replay.py)

## 等拍 FRACTRAN 地址记录复位

为 12 个不同记录位给出等拍 FRACTRAN 复位，以及同一指令序列作用于两臂的 24 脉冲原生门实现。

- [FRACTRAN 复位证明](replay/orthogonal-fractran-record-reset-proof.txt)
- [FRACTRAN 复算（Python 3）](replay/orthogonal-fractran-record-reset-replay.py)
- [固定原生门相干复位证明](replay/orthogonal-native-coherent-record-reset-proof.txt)
- [原生门复算（Python 3）](replay/orthogonal-native-coherent-record-reset-replay.py)

## 两条已知地址记录的最短原生复位

对两条已知的十脉冲历史，用 12 个原生太极脉冲对齐地址并恢复末端路径位，达到汉明距离下界。

- [证明](replay/orthogonal-native-promised-address-reset-proof.txt)
- [精确复算（Python 3）](replay/orthogonal-native-promised-address-reset-replay.py)

## 固定观察者与带符号轴向历程

证明同投影脉冲的局部正交匹配，并刻画整段历程使用同一观察者对带符号自旋读出的限制。

- [证明](replay/orthogonal-native-fixed-observer-proof.txt)
- [精确复算（Python 3）](replay/orthogonal-native-fixed-observer-replay.py)

## 带符号轴向读数在守卫接续下的稳定性

复算三十对同投影输入，并检验守卫门菜单的大小和内点读数的误差下界。

- [证明](replay/orthogonal-axial-guarded-continuation-proof.txt)
- [精确复算（Python 3）](replay/orthogonal-axial-guarded-continuation-replay.py)

## 素数相位地址的一次与两次守卫应用

在同一地址保留两步时比较正向与互补端点律，复算有限高度素数相位差及其最大化起点。

- [证明](replay/orthogonal-native-rh-inverse-bias-proof.txt)
- [精确复算（Python 3）](replay/orthogonal-native-rh-inverse-bias-replay.py)

## 从正则带的轴向读数恢复六个素数系数

对 Hurwitz 格点上的带符号轴向观测给出反射核，并构造秩为六的正则带起点。

- [证明](replay/orthogonal-native-axial-prime-recovery-proof.txt)
- [精确复算（Python 3）](replay/orthogonal-native-axial-prime-recovery-replay.py)

## 守卫原生地址律的完整恢复

用八组装配恢复全部 64 个地址概率，刻画一次与两次应用同律所需的互补对称性。

- [证明](replay/orthogonal-native-guarded-law-recovery-proof.txt)
- [精确复算（Python 3）](replay/orthogonal-native-guarded-law-recovery-replay.py)

## 互补原生弧的实际时钟与切向输运

精确复算圆弧体的时钟校准、四脉冲等时、带符号相对输运及有序 Ω-FRACTRAN 执行。

- [证明](replay/orthogonal-native-guarded-time-proof.txt)
- [精确复算（Python 3）](replay/orthogonal-native-guarded-time-replay.py)
- [有理区间复算（Python 3）](replay/orthogonal-native-guarded-time-quadrature.py)

## 保留零点标记的 Hopf 门采样与调度

复算同标记的六位地址采样、互补守卫、四脉冲调度标签和二次域装配。

- [证明](replay/orthogonal-native-hopf-mark-dispatch-proof.txt)
- [精确复算（Python 3）](replay/orthogonal-native-hopf-mark-dispatch-replay.py)

## 完整地址律与一次、两次差分的最小曝光

复算 729 个频率、偶数阶项抵消以及奇数子集带符号读出。

- [证明](replay/orthogonal-native-address-exposure-proof.txt)
- [精确复算（Python 3）](replay/orthogonal-native-address-exposure-replay.py)

## 八组原生装配的完整标量时钟

复算 96 条接受圆的共同速度曲线、完整时钟匹配及 32 组恒纬腰部装配。

- [证明](replay/orthogonal-native-full-clock-proof.txt)
- [精确复算（Python 3）](replay/orthogonal-native-full-clock-replay.py)

## 完整等钟后的共同子午探针

复算 96 条接受圆上的同一子午方向、带符号 AXIOM-Ω 读数差和共同偏角阈值。

- [证明](replay/orthogonal-native-meridian-probe-proof.txt)
- [精确复算（Python 3）](replay/orthogonal-native-meridian-probe-replay.py)

## 六脉冲等钟返回的相干切向判别

复算八组装配上的转轴锥面、唯一输入密度与误点击界。

- [证明](replay/orthogonal-native-coherent-tangent-return-proof.txt)
- [精确复算（Python 3）](replay/orthogonal-native-coherent-tangent-return-replay.py)

## 完整等钟返回的固定探针 Pell 界

复算 Pell 递推、最小 94 块以及原生重复路径的四次方误点击界。

- [证明](replay/orthogonal-native-pell-return-proof.txt)
- [精确复算（Python 3）](replay/orthogonal-native-pell-return-replay.py)

## 等钟返回中的转动漂移

复算逐块偏转的可达乘积、共同安装转动与半转附近的返回梯度。

- [证明](replay/orthogonal-native-rotation-drift-proof.txt)
- [精确复算（Python 3）](replay/orthogonal-native-rotation-drift-replay.py)

## 等钟返回中的独立零均值漂移

复算返回振幅二阶矩、扩散与漂移系数以及长时不变值。

- [证明](replay/orthogonal-native-centered-drift-proof.txt)
- [精确复算（Python 3）](replay/orthogonal-native-centered-drift-replay.py)

## 等钟返回中的相关纬度漂移

复算切向转角频率的谱权、零谱时的首尾项和二次滤波的轴向漂移。

- [证明](replay/orthogonal-native-correlated-drift-proof.txt)
- [精确复算（Python 3）](replay/orthogonal-native-correlated-drift-replay.py)

## 等钟回返中的零点地址循环

用两枚控制素数复算两臂在全部 96 个接受实例中的六拍整数闭合与地址保持。

- [证明](replay/orthogonal-native-retained-address-cycle-proof.txt)
- [精确复算（Python 3）](replay/orthogonal-native-retained-address-cycle-replay.py)

## 携带零点地址的精确腰部圆

精确核验 64 条互不相交的等钟法向圆、无公共腰轴的平均算子障碍和地址读数。

- [证明](replay/orthogonal-native-waist-address-circles-proof.txt)
- [精确复算（Python 3）](replay/orthogonal-native-waist-address-circles-replay.py)

## 用共同参考装配生成全部腰部地址

复算一个固定有理转动和一个固定二次域左乘对全部 64 个不交腰部圆的生成，以及偶地址的有理准备障碍。

- [证明](replay/orthogonal-native-waist-preparation-proof.txt)
- [精确复算（Python 3）](replay/orthogonal-native-waist-preparation-replay.py)

## 原生地址共用完整时钟所需的四根轴

复算四轴覆盖全部 64 个地址、单轴 24 个地址上限及均匀地址的最小标量时钟信息量。

- [证明](replay/orthogonal-native-common-clock-axis-proof.txt)
- [精确复算（Python 3）](replay/orthogonal-native-common-clock-axis-replay.py)

## 同一静态弧体上的完整准备与回返时钟

复算 64 个登记地址在同一固定参考下的准备与回返时钟，以及无向切线读数的分离。

- [证明](replay/orthogonal-native-static-waist-clock-proof.txt)
- [精确复算（Python 3）](replay/orthogonal-native-static-waist-clock-replay.py)

## 静态弧体登记转动的等钟编译

核验实际登记段的完整时钟、切向输运抵消和 192 个带地址的法向检查点。

- [证明](replay/orthogonal-native-compiled-waist-actuator-proof.txt)
- [精确复算（Python 3）](replay/orthogonal-native-compiled-waist-actuator-replay.py)

## 静态腰部转动的标量 FRACTRAN 控制

逐步复算 167 条标量分数在全部 128 个地址和分支输入下的准备与周期执行。

- [证明](replay/orthogonal-native-waist-register-fractran-proof.txt)
- [精确复算（Python 3）](replay/orthogonal-native-waist-register-fractran-replay.py)

## 从登记角谐波分别读出六个素数系数

在分圆域精确核验六个斜率的对角响应、素数的位序和全部 64 个地址的带符号读数。

- [证明](replay/orthogonal-native-registry-prime-harmonics-proof.txt)
- [精确复算（Python 3）](replay/orthogonal-native-registry-prime-harmonics-replay.py)

## 腰部登记角的校准阈值与漂移

精确核验逐位谐波消失、地址碰撞、联合响应失秩的校准阈值和配对漂移系数。

- [证明](replay/orthogonal-native-registry-drift-calibration-proof.txt)
- [精确复算（Python 3）](replay/orthogonal-native-registry-drift-calibration-replay.py)

## 静态读出器的矩恢复与样本界限

复算有序支撑上的矩反演、奇矩恢复及地址区间接触时的消失方向。

- [证明](replay/orthogonal-native-static-detector-moments-proof.txt)
- [精确复算（Python 3）](replay/orthogonal-native-static-detector-moments-replay.py)

## 有理霍普夫纤维的精确同余分类

证明分裂素数分母的有理单位旋子恰有 84 个坐标圆陪集。复算 1,008 个精确四元数转移，以及只用分母 5 和 17 的因子恒等式。

- [证明](replay/native-hopf-exact-eighty-four-classes.txt)
- [精确复算](replay/native-hopf-mixed-prime-factorization.py)
- [陪集覆盖证书](replay/native-hopf-five-thirteen-cover.json.gz)

## 两原胞原生重置的 Bell 界

对所有代表元共用线性终点、并给定联合公平的第二相位，输入条件单态的对角关联至多为 \(10368/15625\)。固定设置给出 CHSH 绝对值上界 \(145152/78125<2\)。另一个相关 Pauli 模型在同样设置下给出 \(21/10\)。折叠几何的区域实现仍开放。[证明](replay/ch39-native-folded-bell-bound.md) · [精确复算](replay/ch39-native-folded-bell-bound.py)

对固定的一对本地 POVM，事后匹配得到的扇区不变效果写作 \(a\Pi_t+b\Pi_s\)。在可分边界 \(b=3a\) 上，正四面体反向配对恰取最大 \(b=1/2\)。匹配在两地记录进入共同未来后完成。读出的效果保持扇区，其局部 Lüders 分支可转移扇区概率。[固定仪器证明](replay/ch39-folded-fixed-product-readout.md) · [精确复算](replay/ch39-folded-fixed-product-readout.py)

## 两原胞全横向终点的分类

全横向且具有普通制备仿射性的关联写作 \([r]_\times K[s]_\times^\mathsf T\)。两个奇异值不等式刻画原生可行性。完全正性等价于 \(\|K\|_F\le1/4\)，而全态正性还取决于行列式符号。一个有理秩三构造同时满足严格原生可行性与严格正性，且其 Choi 最小特征值为 \((1-\sqrt3)/16\)。[证明](replay/ch39-native-double-cross.md) · [精确复算](replay/ch39-native-double-cross.py)

## 两原胞终点的参考量子位检验

取 \(K=(41/187)P\)，其中 \(P\) 是循环置换矩阵。在严格满足原生可行性时，两原胞无参考系统的最小输出特征值为 \(16/187\)。加入一个参考量子位后，有理输入和测试给出期望值 \(-10075977/777748859096\)。秩一系数的二正性与完全正性等价。每个更高秩方向在完全正性边界外都有一段严格二正的原生终点。[证明](replay/ch39-native-reference-qubit.md) · [精确复算](replay/ch39-native-reference-qubit.py)

在同一正循环方向 \(K=\alpha P\) 上，三正性恰要求 \(0\le\alpha\le(7-\sqrt{33})/8\)。归一化 Choi 形式在 Schmidt 秩至多三的向量上的最小值由复数右核求得。两个有理例子分别区分二正性与三正性，以及三正性与完全正性。[锐阈值证明](replay/ch39-native-reference-qutrit.md) · [精确复算](replay/ch39-native-reference-qutrit.py)

对正循环方向，二正性锐阈值为 \((5-\sqrt{17})/4\)，取等见证是非 Hermitian 的秩二矩阵。对 \(K=-tO\)、\(O\in SO(3)\) 的负向等奇异值系数，三正性锐阈值为 \((2-\sqrt2)/4\)。[正向二正性](replay/ch39-native-cyclic-two-positive.md) · [负向三正性](replay/ch39-native-negative-three-positive.md)

负向等奇异值系数的二正性锐阈值为 \((\sqrt{13}-3)/4\)。取等的秩二矩阵由单态和一条圆极化三重态直线支撑。有理参考输入在 \(t=5/32\) 测得 \(-5/1024\)。[证明](replay/ch39-native-negative-two-positive.md) · [精确复算](replay/ch39-native-negative-two-positive.py)

在 \(K=t\operatorname{diag}(1,1,h)P\) 上，三正性的锐阈值 \(t_3=1/(2+h+\sqrt{9h^2-12h+12})\) 适用于含两端点的最大区间 \(h\in[-3^{-1/3},h_+]\)。其中 \(h_+\) 是 \(3h^3-10h^2+6h+3\) 在 \((-1/3,-3/10)\) 内的根。在 \(h\in[-3/5,-2/5]\) 上还得到二正性的锐阈值 \(t_2=(\sqrt{(2-h)^2+4}-(2-h))/4\)。[三正性证明](replay/ch39-native-anisotropic-three-positive.md) · [二正性证明](replay/ch39-native-anisotropic-two-positive.md)

二正性的锐阈值也已覆盖 \(h\in[-1,1]\) 全域。左支的取等矩阵使用圆偏振，右支由带单态成分的秩二见证实现。在 \(h=2/3\) 的精确算例，复测试与指定标架下的实测试给出不同锐阈值。[二正性全区间证明与复算](replay/ch39-native-anisotropic-two-positive-profile.md)

上述三正性区间外的锐阈值由两个三次方程的唯一大于 1 的实根给出。两个外侧区间和中央区间拼接覆盖全部 \(h\in[-1,1]\)。相应复算逐项核对复矩阵右核所用的分块逆、根计数和各向同性端点的取等矩阵。[全区间证明与复算](replay/ch39-native-anisotropic-three-positive-exterior.md)

## 多原胞的奇偶相位关联

两次单独标定都是全重置，匹配终点的每个真子系统也都是最大混合。联合仿射延拓的正性充要条件是 \((2\eta)^n\le2\)，完全正性的条件是 \(\eta\le1/2\)。在两原胞、\(\eta=9/16\) 的精确模型中，一只旁观量子位给出期望值 \(-17/512\)。[证明](replay/ch39-native-parity-resets.md) · [精确复算](replay/ch39-native-parity-resets.py)

## 两次独立退极化标定的五标签模拟

在有理系数 \(K_*=\operatorname{diag}(6/41,6/41,23/164)\) 上，五个共享标签与四维传递寄存器就能同时实现两次单独退极化和匹配终点。任意 CPTP 分支的标签数至少为三。如果每个编码器把四个指定 Bell 基输入各自送到纯态，至少需要六个。[证明、证书与复算](replay/ch39-five-label-serial/README.md)

同一四维端点还可用四个等概率标签实现。精确证书核对隐式编码器的存在、解码器的正性余量和匹配 Choi 恒等式。任意 CPTP 的最小标签数为三或四。[四标签证明与复算](replay/ch39-four-label-serial/README.md)

在 \((A,B,S)=(0,32,16)\) 的精确解码模型中，两段各自平均为退极化与旁观位恒等信道，传递限于切面与公共标签。任意复 CPTP 三标签实现的每个权重均满足 \(14061/100000<p_j<12019/25000\)。最大权重至少为 \(12/25\) 时，最小与中间权重分别位于 \((39/250,113/500)\) 与 \((7331/25000,91/250)\)。完整三标签可行性仍待确定。[证明与精确复算](replay/ch39-coherent-spectator-recoding/arbitrary-weight-tight-interval.md)

## 对称自旋扇区与未受扰动的旁观量子位

在标记为 \((0,32,16)\) 的共同校准切面上，保持对称自旋 \(3/2\) 扇区且在旁观量子位上施加恒等信道的 CPTP 操作固定该扇区上的所有算符。四标签匹配终点的扇区外概率锐范围为 \([37/82,167/369]\)，两站点单态概率锐范围为 \([29/164,22/123]\)。每次单独退极化的扇区外概率恒为 \(1/2\)。这些观测依赖相应的制备和读出，四标签构造在任意 CPTP 模型下仍可行。[证明与精确复算](replay/ch39-symmetric-sector-spectator/README.md)

## 两步原生重置的仿射终点

在固定的原生相位与两次单独退极化标定下，块概率若只依赖纯射线，仿射终点的幅度至多为 \(288/625\)。允许块概率依赖完整提升态时，尖锐上限为 \(72/125\)，边界的归一化 Choi 最小特征值为 \(-19/500\)。[证明](replay/ch39-native-affine-endpoints.md) · [精确复算](replay/ch39-native-affine-endpoints.py)

## 各向同性平面信道的有理标签数

在固定概率的单量子位中点模拟器内，当 \(\eta\) 依次位于 \(0\)、\((0,1/4]\)、\((1/4,1/2)\)、\(1/2\) 时，有理分支分别最少需要一、二、三、四个标签。边界的任意三标签实现都强制采用等权正三方向。[证明](replay/ch39-rational-planar-labels.md) · [精确复算](replay/ch39-rational-planar-labels.py)

## 平面 Choi 边界的有理标签判据

固定 Pauli 坐标下，开放边界上的三个有理标签存在当且仅当对应的整数四次方程有本原方向解。\(x=33/41\) 有三个有理标签。\(x=4/13\) 和 \(x=6/13\) 各处局部可解，仍需要四个标签。[证明](replay/ch39-rational-planar-edge.md) · [精确复算](replay/ch39-rational-planar-edge.py)

### 循环 Pauli 模型的三阶放大

校准的 \(XY,YZ,ZX\) 循环线上，三阶放大保持正性的区间为 \([(\sqrt2-2)/4,(7-\sqrt{33})/8]\)。两侧的书面证明与精确复算一并归档。复算直接核验 \(t=1/5\) 和 \(t=-3/20\) 的纯输入与测试向量。 [证明与复算](replay/ch39-cyclic-qutrit-amplification/README.md)

在正射线上，秩至多三的复单位测试到取等轨道的平方距离由归一化超额控制，系数可取 \(1792\)。每个固定正尺度的平方根速率都是最优的，包括三阶正性端点。[锐速率证明与复算](replay/ch39-cyclic-qutrit-amplification/positive-stability-sharp.md)

### 循环 Pauli 的秩二近取等估计

负尺度上，归一化 Choi 配对的超额控制右支撑的单重态重叠和到圆偏振取等族的距离。复算直接构造物理 Choi 配对，并验证秩一、秩三及零尺度对照。 [证明与复算](replay/ch39-cyclic-rank-two-stability/README.md)

在同一模型的负射线上，固定任意复右核射线后，归一化 Choi 配对的最小值由压缩矩阵的特征多项式给出。即使固定不变量 \(\tau\) 和 \(\sigma\)，相对相位仍可改变最小配对的符号。 [固定右核的精确公式与复算](replay/ch39-cyclic-qutrit-amplification/negative-phase.md)

### §39.2 所引证书的固定版本

书稿 §39.2 有 72 处结论的推导原先只登在书库的研究讨论里，已全部迁入本目录。其中 40 篇原文附的 46 个区间证书与整数证书程序在一台机器上全部复算通过；其余 32 篇各补了一个独立复算程序，也全部通过。 [清单、复算环境及与原载输出的差别](replay/ch39-s02-comment-certificates/README.md)

三格纯态的逐格退相干强度满足三角律。与共同旋转可交换且对三格对称的一拍只能是交换相互作用，剩一个角；要求它是实矩阵时只剩 $U_\pi=(2H-3)/3$。 [推导与精确复算](replay/ch39-cell-dephasing/README.md)

## 《OMEGA 统一》附录的有理句子、首两枚纵标与原生读数证书

下列程序由《OMEGA 统一》的附录页逐个引用，每个程序的文件头写明它检查的命题、记号与运行方式。区间证书用 python-flint 0.9.0 的球算术，精确证书只用整数与有理数。

**附录 C.11.1：编号零点相位在 $[0.35,0.37]$ 上的排除。** 要让编号零点相位 $t_z$ 在全部物理高度上成为共同全局极小，$69$ 阶因子的振幅必须落在一个必要窗口里；正文原有的窗口是 $(0.35,0.84499999999)$。书库 Issue 4069 已发表的闭区间排除程序原样新跑相邻的闭区间 $[0.35,0.37]$：整棵树 $52{,}727$ 个节点、$26{,}364$ 个叶节点全部关闭，其中 $5$ 个是空盒，其余 $26{,}359$ 个由精确的整数对偶不等式关闭，没有未决分支，也没有求解器回退。所以 $t_z$ 的必要窗口收窄为 $(0.37,0.84499999999)$，与参照相位 $t_*$ 相同。两次独立运行的 $527$ 行进度与终行逐项相同；两个程序文件与已发表的代码块逐字节相同。说明另写出可行性问题的精确表述、把高度量词化成有限条件的三条引理、程序每一类不等式为何是有效松弛（这一段只有一位读者），以及剩余窗口为什么还没有证书。窗口内是否存在可行的 $69$ 阶因子没有判定，最低阶仍在 $\{69,70\}$ 中；说明里的浮点搜索只是候选，不是证明。检查程序约一秒（python-flint），完整重跑要两个多小时（NumPy、SciPy 自带的 HiGHS、python-flint），日志与生成的数据文件不入库。[说明](replay/winding-vacuum-numbered-zero-slab.md) · [检查程序](replay/winding-vacuum-numbered-zero-slab-check/check.py) · [重跑脚本](replay/winding-vacuum-numbered-zero-slab-check/replay.sh)

**附录 C.13：有理句子。** 规范句子的欧拉乘积形式在 $x\ge5000$ 时由一组常数不等式推出，$2\le x<5000$ 逐个检查。[欧拉乘积形式](replay/euler-product-sentence-certificate.py)。狄利克雷 GRH 句子在 $1\le m\le65280$ 上无条件检查，显式界的常数与 $s=0$ 处的常数用区间算术给出。[狄利克雷 GRH 句子](replay/dirichlet-grh-sentence-certificate.py)。大素数的两层移除界及其下侧、乘性权的双侧界与二进估计的比值形式用精确算术检查。[大素数移除](replay/large-prime-removal-certificate.py)。窄带 $M/q-261/250\le\Upsilon_M\le(1+1/q)M/q-283/500$ 归结为对一切整数 $N\ge2^7$ 的不等式，由两条 $36$ 项阶梯函数证明，程序检查阶梯、常数与有限范围。[窄带与细深度比值](replay/narrow-band-certificate.py)。有界秩的有理 Robin 句子用整数判定：先列出压缩形的全部违例，再列出同秩的全部违例；默认参数是 $g=177/100$、$K=1024$、秩 $23$。[有界秩 Robin 句子](replay/bounded-rank-robin-certificate.py)。一对阶梯表的最小极限带宽 $W_{\min}(\mathcal L)$ 是两个线性规划的值之差：上界由一对具体的表逐条核对阶梯条件得到，下界由非负乘子与弱对偶得到；长度 $360$、$720$、$1024$、$1440$、$2003$、$3000$ 各夹在宽约 $3\times10^{-7}$ 的区间里，长度 $36$ 时书中那对表与最优值相差不到 $10^{-5}$。[证明](replay/optimal-table-width.md) · [区间证书](replay/optimal-table-width-certificate.py)，数据在同目录的 `optimal-table-width-certificate.json.gz`。对每个 $\mathcal L\ge2$ 还有与表无关的下界 $W_{\min}(\mathcal L)>\frac{10}{41\sqrt{\mathcal L}}$：对 $\zeta$ 在临界带内的每个零点 $\rho$，每张归一的表都满足 $\int_1^\infty\mathcal G_\sigma(y)\,y^{-\rho-1}dy=\frac1{\rho-1}$，把积分折叠到一个周期后与 Hurwitz $\zeta$ 的一个比值比较；程序用球算术认证第一个零点的位置与这个比值的下确界。[零点矩下界](replay/optimal-table-width-zero-moment.md) · [复算程序](replay/optimal-table-width-zero-moment-certificate.py)。

**附录 C.13.1：规范句子的有限检查。** 规范句子在 $m\ge5000$ 时由冻结的显式估计推出，余下的范围是整数检查：$1\le m\le6000$ 时 $\operatorname{lcm}(1,\dots,m)\le2^{E(m)-1}$，$0\le m\le200$ 时原式逐项成立。程序只用标准库的整数与分数运算，同时用有理数上下界判定 $m\ge5000$ 一步里的两个常数不等式。[有限检查](replay/canonical-sentence-finite-check.py)。

**附录 C.13.7：条件元定理。** 设 $\mathcal T$ 是两座类型塔上的经典一阶理论，带非直谓概括与对任意公式的自然数归纳，不含选择公理。若规范句子在 $\mathcal T$ 中可证，则不加公理的 Lean 4 中有类型为 `∀ m, Rψ m = true` 的闭项。证明用哥德尔—根岑否定翻译，对象解释成带层号指标的对，全程只用 `Nat`、`Bool` 与指标上可判定的排中律。[证明](replay/rh-sentence-zero-axiom-interpretation.md) · [独立复核](replay/rh-sentence-zero-axiom-interpretation-review.md)。复核把解释、各条引理、各条公理的译式与末步写成证明项，交给一个专为此写的小类型检查器：定义等式只有 β、δ、ι 三种归约，没有公理入口，只用 Python 标准库。在目录 [`replay/rh-sentence-zero-axiom-interpretation-check/`](replay/rh-sentence-zero-axiom-interpretation-check/) 里运行 `sh run_all.sh` 重跑全部七段，包括应被拒绝的陈述、改坏定义的变异测试、随机公式的实例与有限算术核对。检查器不是 Lean 内核，所附 Lean 草图没有编译，对一切推导的归纳没有机械化；前提中的推导没有人给出。

**附录 C.13.7：两种写法等价，以及从皮亚诺算术出发的短路线。** 规范句子在 $\mathcal T$ 中有两种写法：$\Phi$ 用“含初值、对递推一步封闭的最小集合”写五个函数的图像，$\Phi_{\mathrm{ar}}$ 用哥德尔 $\beta$ 函数编码的有限序列写。[接口证明](replay/rh-sentence-arithmetic-interface.md)给出两条结论，都是手工推导。其一，$\mathcal T\vdash\Phi\leftrightarrow\Phi_{\mathrm{ar}}$，只用自然数公理、带集合参数的归纳与五次不含集合量词的概括，所以条件元定理的两个前提是同一个前提；由最小集合到编码的方向要先在皮亚诺算术里证明 $\beta$ 函数的延长引理。其二，把 $\Phi_{\mathrm{ar}}$ 读成皮亚诺算术的句子，若它在皮亚诺算术中可证，零公理 Lean 中就有同一个闭项；这条路不经过集合层，是否定翻译加 `Nat.rec`，再加“编码给出的值等于递归函数的值”这一个方向，没有新的保守性内容。在目录 [`replay/rh-sentence-arithmetic-interface-check/`](replay/rh-sentence-arithmetic-interface-check/) 里运行 `sh run_all.sh` 重跑十四个程序：71 条皮亚诺算术引理与整条等价的推导由两个一阶检查器逐步通过，短路线的 106 条声明由一个只含 β、δ、ι 归约的类型检查器通过，92 个改错的陈述全部被拒绝，另有有限的整数核对与第二读者另写的核对。三个检查器都不是 Lean 内核，与证明出自同一位作者；对一切推导的归纳是书面的；所附 Lean 草图没有编译；前提中的推导没有人给出。

**附录 C.13.7：选择消去。** 条件元定理的前提可以放宽到含选择。给语言添一个二元谓词 $\prec$，要求它只比较同层的对象，在两座塔的每一层上是线序，高一层的每个非空集合有最小元，并允许它出现在概括与归纳的公式里。[证明](replay/rh-sentence-choice-elimination.md)给出：若这个加强的理论证明一个算术句或规范句子，$\mathcal T$ 也证明它。证明分两步。先用紧致性把第二座塔的变元层号折叠到有界范围，再在 $\mathcal T$ 内部沿一个固定的良序造带类型的可构造层级作内模型，凝聚由显式封闭的包直接证明；算术句内外相同，规范句子内外相同是因为五个图在两边都是全函数的图。全文手工推导。[独立复核](replay/rh-sentence-choice-elimination-review.md)以找错为目的重推了每条引理，没有发现实质错误，指出八处缺步与写法问题，都已补进证明；复核还给出一条使用边界：若把第二座塔各层之间统一的升层当作新符号加进理论，定理就不再成立。在目录 [`replay/rh-sentence-choice-elimination-check/`](replay/rh-sentence-choice-elimination-check/) 里运行 `sh run_all.sh` 重跑复核的程序（只用 Python 标准库，多数按秒数随机取样，默认每个 60 秒）；它们只检验折叠、翻译、凝聚与内模型概括的有限组合部分，带若干故意去掉条件的对照，不能代替证明。没有机器检查；紧致性、非标准数与无穷层级只有手工核对；定理不给出层号上界；前提中的推导没有人给出。

**附录 C.13.7：更长的类型塔。** 条件元定理的前提可以放宽到更长的塔。把层号换成用自然数编码的层记号；只要零公理系统证明每个记号对次序可达，而沿这套记号的经典理论 $T_{\mathfrak N}$ 证明规范句子的任一种写法，零公理 Lean 中就有同一个闭项。$T_{\mathfrak N}$ 对任意公式有概括与归纳，有外延和沿记号的超限归纳，不含选择公理。[证明](replay/rh-sentence-tower-generalization.md)写出序型为 $\varepsilon_0$、$\varepsilon_{\varepsilon_0}$、$\Gamma_{\varepsilon_0}$ 的三个记号系统，它们的类别与次序相容，所以可以按长度谈论塔。只知道次序确实是良序则不够：设零公理系统没有矛盾，序型 $\omega$ 就有反例。同一方法给出一个集合论版本：Zermelo 集合论加 $\in$-归纳、对显式项的替换与递归；替换公理与收集模式用它得不到。公式、推导与可靠性定理写成零公理 Lean 内部的归纳类型与证明项。在目录 [`replay/rh-sentence-tower-generalization-check/`](replay/rh-sentence-tower-generalization-check/) 里运行 `sh run_all.sh`（约 7 到 9 分钟，可以分五段；其中一段要用同级目录 `rh-sentence-arithmetic-interface-check/`），由两个不同作者写的小类型检查器各查一遍，另有公理写法的比较、记号系统的有限核对、两种写法等价的逐行推导和必须失败的对照。两个检查器都不是 Lean 内核，内核规则凭记忆写下；所附 Lean 草图没有编译；从带变元名的推导换成内部写法的一步只有手工证明；与有限阶算术、Zermelo 集合论的强度比较多数只有概要；前提里带选择的情形见下一段；前提中的推导没有人给出。

**附录 C.13.7：长类型塔上的选择消去。** 前面的选择消去只管两座塔，这里推广到沿任意层记号系统 $\mathfrak N$ 加长的塔；$\mathfrak N$ 的次序要在不加公理的 Lean 4 中可证可达。[证明](replay/rh-sentence-long-tower-choice-elimination.md)给出：给 $\mathfrak N$ 上的塔理论加一个全体对象的良序，并允许它出现在概括与归纳的公式里；若这个理论证明一个算术句子或规范句子，那么在塔顶再接一个极限层与四个后继层，不用选择也能证明它。若次序是线序，后继与极限名副其实，塔顶的形状又能写成算术句子，并且理论的算术公理推出这些（例如 $\omega\cdot k$ 与 $\omega^2$ 的标准记号），不接新层也行。证明在新接的层里从自然数开始，每次加进一个可定义而还没有的对象；加到再也加不进时，概括自动成立，添加的先后就是所要的良序。两座塔那份证明的第一步是把层号折叠到有界范围，这一步的结论在 $\omega^2$ 上是假的（设各截断理论相容），所以不能照搬。全文手工推导，没有 Lean，没有机器检查，没有查文献。独立复核以找错为目的重推了每条引理，没有推翻定理，指出四处写漏或写错的条件，都已改正；修订后的文字没有再复核。在目录 [`replay/rh-sentence-long-tower-choice-elimination-check/`](replay/rh-sentence-long-tower-choice-elimination-check/) 里运行 `sh run_all.sh` 重跑四个程序，约六到七分钟，末行应是 `RESULT: as stated`；每个程序另有一次故意改坏的运行，必须失败。程序只用 Python 标准库，只核对加长的记号表、有限的玩具与编码，涉及无穷的步骤没有程序核对。由此得到零公理 Lean 闭项的推论，以[长类型塔的条件元定理](replay/rh-sentence-tower-generalization.md)为前提；前提中的推导没有人给出。

**附录 C.13.7：哪些 Lean 证明能写进两座塔加选择。** 条件元定理与选择消去的前提都是塔理论里的推导，而现有的证明是用 Lean 写的。[证明](replay/rh-sentence-lean-fragment-criterion.md)给出一组可以逐条检查的条件，满足它，一份只用 `propext`、`Quot.sound`、`Classical.choice` 的 Lean 4 证明就能改写成 $\mathcal T(\prec)+\mathrm{AC}^+$ 里的推导。做法是给每一处 `Type` 指定两座塔里固定的一层，连同层数重新检查类型：函数类型至少比定义域高一层，`Type` 自己高一层，结构体、和、有限分支的归纳类型与商不加高，层数没有公共界的族取和、取积以后落进第二座塔。目标与三条公理的陈述用到的 `Nat`、`Eq`、`Rψ`、`Iff`、`Nonempty`、`Quot` 等，还必须逐字等于固定清单上的声明；核直接求值的 `Nat.div` 一类函数，先要有一条定出它的值的定理。若检查通过，$\mathcal T(\prec)+\mathrm{AC}^+$ 证明规范句子，由选择消去，$\mathcal T$ 也证明它。对一份写定的证明，层数上的障碍只有一种：同一处 `Type` 既要装下第二座塔里的类型，又要对取幂一类抬高层数的构造封闭。反过来，$\mathcal T(\prec)+\mathrm{AC}^+$ 若证明规范句子，就有某一份通过检查的 Lean 证明；这一半只到概要。文中另列常见库写法所在的层与改写办法，以及换成更长的塔时哪些限制可以去掉（概要，以[长类型塔的条件元定理](replay/rh-sentence-tower-generalization.md)与[长类型塔上的选择消去](replay/rh-sentence-long-tower-choice-elimination.md)为前提）。全文手工推导，没有机器检查；Lean 核语言与库的写法都凭记忆；没有任何一份真实的证明过了这套检查。同一位独立复核者以找错为目的读了三轮，重推了规则与引理，没有推翻可靠性定理，但查出归纳类型的编码有一处错、一条库说明写错，判据还漏写了几条条件，第三轮又查出两句漏写的条件（清单没有写明 `Nat`、`Bool` 在 `Type` 中；定值的定理要逐个带级副本证），都已改正。在目录 [`replay/rh-sentence-lean-fragment-criterion-check/`](replay/rh-sentence-lean-fragment-criterion-check/) 里运行 `sh run_all.sh` 重跑五个程序，三到五分钟，末行应是 `RESULT: as stated`：说明规则用的玩具检查器与它的 105 个例子，层数与基数的对照，编码在有限集上的核对，复核者写的 38 个变体与对照，以及三个不比对标准声明就挡不住的环境；另有 17 次故意改坏的运行，必须失败。目录里另有第三轮复核者的六个文件，不在 `run_all.sh` 里，各自用 `python3 -B` 运行，共约二十秒：两句漏写的条件各一个演示，十五条定值定理在小范围上的核对，清单写成的项，以及 `Quot` 的两处级必须相同的演示。程序只用 Python 标准库，不能用来检查真实的证明，也不是可靠性的证据。

**附录 C.13.7：冻结的黎曼猜想证明离这组条件有多远。** 这是一次只读的摸底，不是判据的运行：没有 Lean，也没有读 Mathlib 源码。[摸底](replay/rh-sentence-frozen-proof-level-survey.md)在上游固定提交上清点了证明目录的 813 个文件。700 个文件里没有任何范畴箭头，层数问题集中在上同调与 p 进比较的 113 个文件里。按手算，有三处照原样标不出层数：一条对上同调次数归纳、每步重造测试环的连续性引理；一条用佐恩引理取极大关系、在链上选一族代数取乘积的引理；测试环结构体里存放的一族胞腔。三处是同一个形状：引理每用一次，对象至少抬高两级，归纳假设又要求它回到原来那一级。所以加长塔没有用，要局部改写，改法都是写出一族对象的共同上界。[复核](replay/rh-sentence-frozen-proof-level-survey-review.md)由第二位读者重算，三条结论都成立，另找到第四处同类的地方和三项附带的改动。改法没有写成 Lean，Mathlib 的定义全凭记忆，概形、`Ext` 与足够内射对象判断不了；所以这份证明能不能通过判据仍然不知道。[程序](replay/rh-sentence-frozen-proof-level-survey-check/)重跑全部计数，并在约束求解与缩小的骨架上核对层数手算。

**附录 C.13.7：让层依赖变元。** 判据给每一处 `Type` 指定固定的一层，摸底找到四处照原样标不出层数的地方。[说明](replay/rh-sentence-level-functions.md)让层可以是语境中变元的函数，加进三样东西：层函数 `Type⟨ℓ⟩`，$\ell$ 是若干线性式的最大值，系数是自然数；项自己的层数 `rk t`，只许写在级里；限制类型 `A↾ℓ` 与 `A↾ω`，指 $A$ 中层数不超过 $\ell$、或层数有限的元素。原有的规则一条不动。可靠性定理对扩充后的演算逐字成立，所用的理论与选择的用量都不变。判据里必须拒绝的例子对一切标法仍被拒绝；把一条新规则或一个附加条件放宽一点，试过的十三种每一种都接受一个禁物。四处地方在照源码写的骨架上都有解：配对次数的归纳只标级就通过；测试环的结构体与覆盖点的实例要把族标成有公共有限界的族；连续性引理在证明文字不改时标不出来，缺的是对指标公共的界，补法有两种，添一个可擦去的层变元，或者用选择定义的层函数、陈述只加标注、证明里插恒等的一步。代价是站点取在极限级，陈述变成“对每个层数有限的环”，站点对无界的可数族不再封闭。这些都是对骨架说的，不是对真实源码的检查：没有运行 Lean，没有读 Mathlib，核语言与库的写法凭记忆，真实源码里至少有两条引理要重证或改陈述。[复核意见](replay/rh-sentence-level-functions-review.md)由第二位读者以找错为目的写成：规则与可靠性逐条重推，另写程序攻击规则与检查器，对着源码核对了四处骨架。三条主张都成立；找到玩具检查器的两处漏洞（已补上，说明的结果都没有用到它们）、两处写错的事实、一句照字面为假的话与几处措辞，都已在说明里改正；“必须拒绝”那一条另得到一个只数势的证明。归档时按归档的布局重跑：`python3 -B run_all.py` 全部 34 项，0 项与期望不符，约六分钟；第二位读者的六个程序都以 `RESULT: as stated` 结束；只用标准库。[程序](replay/rh-sentence-level-functions-check/)直接读前两项的两个程序目录，三个目录要放在一起。

**附录 C.13.7：连续性引理的下游。** 让层依赖变元以后，连续性引理在骨架上通过的条件是：凡把连续性用在一族相对仿射的函子上，这一族的见证要有公共的层数界。[说明](replay/rh-sentence-level-functions-downstream.md)读固定提交的源码，把用到连续性的地方找全：把它当假设的声明有 4 条，一共被调用 10 次，每一处都有公共的界，界是一个常数，或者语境里一个层数有限的环 $T$ 的层数加常数。产生相对仿射的声明各有确定的代价。照这个要求，2 条定义与 14 条引理的陈述要改，6 条引理陈述不变但证明里要给出界，1 条引理要跟着新定义改写，库里 7 组引理要有带界的版本，其中两组要用写明的张量积重证。这是读源码得到的，没有运行 Lean，也没有库的源码；库里各构造的代价与各引理的写法只凭记忆。[第二位读者](replay/rh-sentence-level-functions-downstream-review.md)换三种办法重找调用点，结果相同，没有找到无界的族；找到一条漏了指标类型层数的公式、清单里多算的两条与漏掉的一条、库的清单不全，都已在说明里改正。读者另把“界依赖语境里的环”这一种用法写成玩具检查器的骨架：68 项核对，0 条与期望不符，只说明骨架。[程序](replay/rh-sentence-level-functions-downstream-check/)里的骨架程序直接读上一项的程序目录，四个目录要放在一起；三个搜索程序读源码的一份副本，取法写在 `blocks.py` 开头。

**附录 C.14：首两枚正纵标。** 三个偶窗的认证依次把半带宽降到 $64/25<\log13$、$41/20<\log8$ 与 $15/8<\log7$，素数和依次只含八个、五个与四个素数幂。[八个素数幂](replay/first-two-ordinates-eight-prime-power-certificate.py) · [五个素数幂](replay/first-two-ordinates-five-prime-power-certificate.py) · [四个素数幂](replay/first-two-ordinates-four-prime-power-certificate.py)。放宽定位框后，三个、两个、一个与零个素数幂各有一份证书。[放宽定位框](replay/first-two-ordinates-box-width-ladder-certificate.py)。

反方向有三条结论。半带宽不超过 $1121/1000$ 时，第二个框没有第二定位窗；证明用到零点纵标的间隔。[证明](replay/first-two-ordinates-band-lower-bound.md) · [区间证书](replay/first-two-ordinates-band-lower-bound-certificate.py)。半带宽严格小于 $\log5$ 时，两个框都没有定位窗，证明只用显式公式的素数一侧，不用任何零点的位置；这条结论覆盖前一条。[证明](replay/first-two-ordinates-log5-obstruction.md) · [区间证书](replay/first-two-ordinates-log5-obstruction-certificate.py)。同一证法推过 $\log5$：半带宽不超过 $3727/2000$ 时第二个框没有定位窗，不超过 $3527/2000$ 时第一个框没有定位窗，端点 $\log5$ 也包括在内；这条结论覆盖前两条。[证明](replay/first-two-ordinates-band-obstruction.md) · [区间证书](replay/first-two-ordinates-band-obstruction-certificate.py)。这两个上限与 $15/8$ 之间没有严格结论，只有有限维空间里的浮点极值比，它不是证明。[极值比的数值](replay/first-two-ordinates-extremal-ratio.py)。

两侧随后都收紧了。在傅里叶一侧取被 $(1-x^2)^2$ 整除的有理系数偶多项式 $g$ 作窗，$H(u)=q(u)G(\tau u)^2$，显式公式的每一项化成有限个精确系数与一列积分矩，没有截断；$3000$ 位球算术给出 $S(H)>0$：第二个框的定位窗半带宽可取 $747/400$，第一个框的可取 $17683/10000$。[证明](replay/first-two-ordinates-fourier-locator.md) · [区间证书](replay/first-two-ordinates-fourier-locator-certificate.py) · [设计程序（浮点参考）](replay/first-two-ordinates-fourier-locator-design.py)。障碍证明换一组数值参数（尾部半径 $704$、每扇区 $490$ 个基函数、$1100$ 位）后，上限推到 $3731/2000$ 与 $8831/5000$；程序只多了两个命令行选项。[补充说明](replay/first-two-ordinates-band-obstruction-supplement.md) · [球半径的测量](replay/first-two-ordinates-band-obstruction-bessel-radius.py)。两个框的半带宽下确界因此落在 $[3731/2000,\,747/400]$ 与 $[8831/5000,\,17683/10000]$ 内，宽 $0.002$ 与 $0.0021$；浮点计算把分界放在约 $1.86750$ 与 $1.76829$。两个存在性证书各约十秒，两次障碍运行各约六至八分钟。

**附录 D.8.2：三条相同臂。** 十二射线标定下，$x\ge4$ 的臂在锥内没有拟合，$x\le4$ 时读数满足 $q>q_{\triangle}$，除非 $(x,z)=(1,1)$。程序复算证明引用的每一步，前三部分精确，第四部分用球算术。[三条相同臂](replay/native-symmetric-arm-certificate.py)，另需 SymPy 与 NumPy。

**附录 D.8.2：两条相同的臂。** 同一标定下，四点径向锥图有两条臂相同时，可行配置都满足 $q\ge q_{\triangle}$，等号当且仅当某条臂是常数臂；三条臂任意时，可行配置的第二大同射线权小于 $15/4$，而有一个取 $3.41$ 的有理可行点。证明把区域切成六十片，每片由球算术的盒证书覆盖，模型与坐标卡恒等式用精确有理运算。`sh run.sh quick` 约数分钟，重算模型、恒等式、三个可行点、四片证书与两次必须失败的改坏对照，并核对记录结果的覆盖；`sh run.sh full OUT` 从空缓存重算全部证书片，按记录约需七至八小时，这一模式没有整体重跑过。三条臂互不相同的一般情形没有判定。[两条相同的臂](replay/native-two-equal-arms/README.md)，另需 python-flint、SymPy、NumPy 与 SciPy。

**附录 D.8.2：两条臂的乘积界。** 同一标定下，设四点径向锥图的六条边都满足 $x\ge1\ge z\ge0$，记 $\lambda=(x-z)/(x+3z+8)$。对任意两个端点 $a\ne b$，同射线概率减去同陪集异射线概率的三分之一不小于 $\lambda_a\lambda_b$；目标表使左边等于 $1/25$，所以可行配置的任意两条臂满足 $\lambda_a\lambda_b\le1/25$，至多一条臂有 $\lambda>1/5$。附录 D.8.2 的两个星形每条臂都有 $\lambda=1/5$，界取到等号。它与上一段的 $15/4$ 界互不包含。证明分四步：把同射线的边以概率 $1-z/x$ 打开，左边就是两个端点连通的概率；只取经过隐藏点的两臂路径；三条臂都在锥内的星和在三片叶子重合时最大，所以两端点与隐藏点同射线的概率不小于只有这两条臂时的值 $x_ax_b/(d_ad_b)$，$d=x+3z+8$；最后用 $(1-z/x)\,x/d=\lambda$。程序用有理数运算核对模型、星和的这条最大性（伯恩斯坦系数非负）、目标值与恒等式，并在六个随机有理实例上穷举标号与开边集核对每一步，约数秒。三条臂互不相同时 $q$ 能否低于 $q_{\triangle}$ 仍未判定。[两条臂的乘积界](replay/native-arm-product-bound-certificate.py)，另需 SymPy。

**附录 D.8.2：三端符号展开与 $q$ 的上下界。** 同一标定下，让三个端点同时留在两个活动陪集里做两端证明的符号展开，每个符号分量都是六种只依赖三端标签相等关系的函数的非负组合。由此对任意有限图得 $2b\le c\le12a+2b$，其中 $c$ 是恰有两端同陪集且 $T$ 连通的概率；代入三张表即 $125a+25b\ge1$ 与 $a+b\le1/25$，再与附录的四条约束合起来得 $2/75+a/12\le q\le91/2000-17b/60$；附录已证 $a,b>0$，所以 $2/75<q<91/2000$。这些线性约束在 $(a,b,q)$ 中的最高点唯一，为 $(1/125,0,91/2000)$，它满足全部同类约束，所以单靠它们不能再压低上界。七点图与六点图在半宽 $10^{-9}$ 的有理盒上由 Krawczyk 判别证明恰有一组参数复现三张表，分别给出 $0.0388555174<q<0.0388555177$ 与 $0.0387704091<q<0.0387704093$，所以上确界落在 $[0.0388555174,\,91/2000]$ 中，大于 $457/12000$。说明写出引理与两侧界的全部证明。程序用有理数运算核对六种函数的枚举、引理在随机多重图上的逐项展开、两条三端不等式与 $T$ 展开的恒等式、对称化与顶点枚举，以及两个图的证书；只需 Python 3 标准库，在仓库根目录运行 `python3 experiments/ch39-omega-research/replay/radial-cone-three-terminal-bounds-certificate.py`，单线程不到半分钟。上下确界的精确值仍未判定。[证明](replay/radial-cone-three-terminal-bounds.md) · [证书](replay/radial-cone-three-terminal-bounds-certificate.py)。

**附录 D.8.2：四点图不低于三角值。** 同一标定下，一个隐藏点经三条锥内臂连三个端点、端点之间另有三条正权端边的四点图里，只要每两条臂满足乘积界 $\lambda_a\lambda_b\le1/25$，读数就不低于三角值：三条臂都有 $\lambda\le1/5$ 时 $q-q_\triangle\ge\lambda_A\lambda_B\lambda_C/100$，有一条强臂时 $q-q_\triangle\ge(1-\lambda_A)\lambda_B\lambda_C/400$，等号恰在某条臂为常数时成立。证明把读数写成五个对数交比的精确恒等式，再在臂参数的六维盒上用外向舍入的区间运算做分支定界。隐藏点更多的图见下一条。[证明](replay/radial-cone-four-point-bound.md) · [证书](replay/radial-cone-four-point-certificate.py) · [独立核对](replay/radial-cone-four-point-second-reader-check.py)。

**附录 D.8.2：五点图低于三角值。** 同一标定下，两个隐藏点已经能把读数降到三角值以下。见证图有两条硬臂 $Ch_1=Ch_2=(10,1,0)$、两条等射线臂 $Bh_1=Ah_2=(3/2,1,1)$ 与隐藏边 $h_1h_2=(9/5,1,1)$；三张表唯一确定三条端边，它们都在锥内，$q_\triangle-q>4.77\times10^{-7}$。硬臂改成 $(10,1,1/100)$ 后全部权为正，仍有 $q_\triangle-q>4.26\times10^{-7}$。隐藏点更多时更低：用等射线边的路径连接 $A$、$B$，每个路径点再连 $C$，三个隐藏点的一张图有 $q_\triangle-q>1.99\times10^{-6}$，六个隐藏点的一张图有 $q_\triangle-q>3.50\times10^{-6}$。所以全图下确界严格小于 $q_\triangle$。四点图的恒等式照样成立，给出符号的谱分解不再成立；说明写出领头阶的原因：两个隐藏点落点的协方差可以为正，一个隐藏点做不到。下端另有一个精确的混合律 $\tfrac7{10}U+\tfrac3{40}M+\tfrac9{40}H$，它满足三张表且 $q=7/240$，所以对律线性的不等式在下端最多推到 $7/240$。不等式 $p_1-3p_2+p_3+7q-p_5+p_6\ge0$ 若对所有有限图成立就恰好给出这个值；它在四个有限族（四到七个顶点）的全部 $(2,1,0)$ 多重图上穷举成立，没有证明。[证明](replay/radial-cone-five-point-witness.md) · [证书](replay/radial-cone-five-point-certificate.py)（有理数 Krawczyk 判别，只用标准库，约五秒；`--mutate h12` 与 `--mutate cone` 是应当失败的变异测试）· [独立复算](replay/radial-cone-five-point-second-reader-check.py)（从定义重写，70 位十进制）· [不等式的穷举](replay/radial-cone-lower-end-inequality-check.c)（128 位整数，编译与运行方式写在文件头）。五点图的最小值与扇形族的极限只有浮点搜索，搜索程序没有归档。

**附录 D.8.2：相变开关与混合值。** 同一标定下，$n$ 个团顶点上的十二态平均场 Potts 模型在 $\beta_c=\tfrac{11}5\ln11$ 处的一级相变可以当作开关：三个隐藏点各连到团，端点各经一条闭式臂连到自己的隐藏点，三张表精确成立，读数在 $n\to\infty$ 再令隐藏边变强时趋于 $129/3200$。所以这个值是有限图读数的极限，上确界落在 $[129/3200,91/2000]$ 中。四个有理参数的成员（$18$ 到 $102$ 个顶点）精确复现三张表，读数从 $0.0393$ 升到 $0.0402$。三个有限图律的混合 $\tfrac{12}{25}U+\tfrac7{16}S+\tfrac{33}{400}T$ 精确给出 $q=41/1000$；它能否由单个有限图逼近未定。说明还提出一条猜想不等式，它若成立就把上端压到 $41/1000$；它在三个混合成分上取等号，在穷举过的小图上成立，但不是已知线性约束的推论。[证明](replay/radial-cone-switch-family.md) · [证书](replay/radial-cone-switch-certificate.py) · [伪律的精确检查](replay/radial-cone-switch-pseudo-law-check.py) · [独立核对](replay/radial-cone-switch-second-reader-check.py)。

**附录 D.8.2：四个开关与两类图的上界。** 单个有限图的读数可以高于 $129/3200$。再接一个与三个弱端点都相连的团，四个团各在自己的一级相变点上，三张表精确成立，读数趋于 $q_*=0.0403288278\ldots=129/3200+1.6327\ldots\times10^{-5}$，它是一条整系数三次方程的根；顶点数为 $20009$、$40009$、$80009$ 的三个成员已经高于 $129/3200$，读数用球算术包围。反过来有三条上界。每个端点只有一条连到隐藏点的锥边、其余的边都是同射线型 $(x,y,y)$ 时，三张表精确成立就有 $q<129/3200$，这一类的上确界恰是 $129/3200$，有限图都达不到；单开关族在其中。取三个点作近端点，它们的边任取锥边，其余的边都是同射线型，每个端点是一个近端点或经一条锥叶臂挂在一个近端点上，则 $q\le407/10000$。再收窄到每个端点至多接一条 $y>z$ 的边，则 $q<0.040329$，四开关族在这一类里几乎最优，区间长不到 $1.73\times10^{-7}$。后两条上界已由下一段加强为 $q<813/20000$ 与“上确界恰为 $q_*$”。所有有限图的上确界现在落在 $[q_*,91/2000]$；没有逼近 $407/10000$ 或 $41/1000$。证明是手工推导，引用标准的 FKG 不等式；一次以找错为目的的独立复核没有发现数学错误，并补上了第一条上界对有限图的证明。[证明](replay/radial-cone-four-switch-family.md) · [证书](replay/radial-cone-four-switch-certificate.py) · [独立浮点核对](replay/radial-cone-four-switch-second-check.py) · [同射线型上界的核对](replay/radial-cone-same-ray-core-bound-check.py) · [六标记证书](replay/radial-cone-six-mark-certificate.py) · [证书数据](replay/radial-cone-six-mark-certificate.json)。第二套核对与上面的程序没有共用代码：[叶端点上界](replay/radial-cone-leaf-terminal-bound-check.py) · [各相的恒等式](replay/radial-cone-same-ray-core-bound-phase-check.py) · [小图上的格条件与不等式](replay/radial-cone-same-ray-core-bound-graph-check.py) · [六标记证书的重建](replay/radial-cone-six-mark-certificate-second-check.py)。

**附录 D.8.2：四开关值是不是上确界。** 接着上一段的三条上界。每个端点至多接一条 $y>z$ 的边、其余的边都是同射线型时，三张表精确成立就有 $q<q_*$，所以这一类的上确界恰为 $q_*=0.0403288278\ldots$，有限图都达不到；证明把上一段的二次证书换成三次证书（六个标记点的 $203$ 种连通方式，$28$ 条相关不等式）。三张表只近似成立时，$q\le q_*+500\sum\lvert\Lambda-\tfrac1{25}\rvert+350\sum\lvert M-\tfrac1{100}\rvert$。近端点的边任取锥边、带锥叶臂的那一类，上界由 $407/10000$ 降到 $q<813/20000$：把三个近端点钉在同一条射线上，随机簇权满足 FKG 格条件，由它得到两条概率不等式；八个线性不等式先排除偏离 $(1,0,0)$ 较多的叶臂，再用这两条轮流夹紧两个概率。没有叶臂、只有一个端点接任意多条 $y>z$ 的边时，$q<809/20000$（$622$ 个样式，$47$ 条不等式的二次证书）。有一个端点只接同射线型的边时，$q\le\tfrac1{24}-\tfrac18\Lambda_{ab}+\tfrac1{12}M_{ab}$，三张表下是 $3/80$，不用相关不等式。串联与并联的两端网络可以化成单边，不产生新的读数。原来的问题没有解决：所有有限图的上确界仍只知道落在 $[q_*,91/2000]$ 中，也没有找到读数高于 $q_*$ 的图；说明写出这两套相关不等式各自能证到哪里（约 $0.040646$ 与 $0.0403905$，浮点），要证到 $q_*$ 需要新的不等式。证明是手工推导加精确的有限核对，没有 Lean 检查。第二位读者以找错为目的逐步重推，另写程序精确重算三份证书、八步与 $27$ 个积，并在四至六个顶点的小图上找两条概率不等式的反例（精确整数，约三百四十六万与一百一十三万张图），没有找到；六条结论都成立，“能任意接近 $q_*$”一半另有一个不引用上一段说明的证明，所用的 FKG 不等式也给了短证明。复核指出的三处写法已在说明里改正。七个程序各以 `RESULT: as stated` 结束，共 $27$ 个应当失败的对照（`--break=…`）；前两个精确程序要 python-flint 或 numpy，其余只用标准库或 numpy，各约几秒到一分钟。[证明](replay/radial-cone-four-switch-supremum.md) · [复核](replay/radial-cone-four-switch-supremum-review.md) · [复核程序](replay/radial-cone-four-switch-supremum-review/) · [三次证书](replay/radial-cone-class-h-exact-certificate.py) · [证书数据](replay/radial-cone-class-h-exact-certificate.json) · [另写的核对](replay/radial-cone-class-h-exact-second-check.py) · [八步上界](replay/radial-cone-same-ray-core-stepwise-bound.py) · [另写的核对](replay/radial-cone-same-ray-core-stepwise-second-check.py) · [单端多宿点证书](replay/radial-cone-one-multi-host-certificate.py) · [证书数据](replay/radial-cone-one-multi-host-certificate.json) · [另写的核对](replay/radial-cone-one-multi-host-second-check.py) · [同射线端点上界](replay/radial-cone-same-ray-terminal-bound-check.py)。

**附录 D.8.2：上端不等式的部分结果。** 同一标定下，猜想不等式 $24p_1+32p_2+2p_3+6p_5\ge84q+9p_6$ 对所有有限图仍未证明，也没有反例。说明证明四类任意大小的 $(2,1,0)$ 多重图满足它：两个端点之间有边；某个端点只连一条单边；某个端点与另两个端点不连通；有一个顶点把三个端点两两隔开。由此，顶点最少、其次边数最少的反例必是一个结构受限的简单图，且至少有十个顶点：至多七个顶点的全部简单图与八、九个顶点的受限类（$45660$ 与 $2386147$ 个图）用整数运算逐一检查，没有负值。所以至多九个顶点的有限径向锥图在三张表下都有 $q\le41/1000$。说明还把不等式拆成两条更强的不等式之和加一个非负项，并把其中一条化为一个三阶累积量系数的符号；这两条更强的不等式本身没有证明。核对程序只用标准库，默认约几分钟；加 `--c` 时编译并运行两个枚举程序，需要 `gcc`，在四核机器上约半小时到一小时。[证明](replay/radial-cone-upper-end-inequality-partial.md) · [核对程序](replay/radial-cone-upper-end-inequality-check.py) · [七点以内的枚举](replay/radial-cone-upper-end-enumerate-simple.c) · [八、九点的枚举](replay/radial-cone-upper-end-enumerate-class.c) · [独立核对](replay/radial-cone-upper-end-second-reader-check.py) · [独立枚举](replay/radial-cone-upper-end-second-reader-enumerate.c) · [累积量符号的试验](replay/radial-cone-cumulant-sign-exploration.py)。

**附录 D.8.2：两条线性不等式，有限锥与逐步消去。** 同一标定下，附录的下端不等式 $p_1-3p_2+p_3+7q-p_5+p_6\ge0$ 与上端不等式 $24p_1+32p_2+2p_3+6p_5\ge84q+9p_6$ 对下面四类图成立，边权与边重数不限：连端点至多 10 个顶点；删去端点后每个连通分支至多 7 个顶点，或至多与两个端点相邻；三个端点两两加边后树宽至多为 3；合并平行边后 $y>z$ 的边至多 13 条。三张表下这些图有 $7/240+a/12\le q\le41/1000-17b/60$。做法是取 19 个向量生成的锥，证明它对逐点乘积封闭、对消去一个有三个邻点的顶点封闭（20 个恒等式，可以手算），再用整数运算穷举至多 7 个隐藏顶点的全部连通小块（7 个时 $203636710$ 个）。第三类是手工证明，不用穷举；其余三类依赖穷举。对所有有限图，下端只差 $8q+3p_6\ge2p_5$，它与上端拆出的 $L_1\ge0$ 等价，仍未证明。另一位读者以找错为目的重推了手工证明，并另写程序重算了乘积、恒等式、不等式与全部小块，没有发现影响结论的错误；他的程序没有归档。四个 Python 程序只用标准库，另有三个 C 程序由它们编译到临时目录，需要一个 C 编译器；默认运行各约十秒到两分钟，7 个隐藏顶点的穷举分成 8 段，第一套每段约一分钟，第二套每段约三分钟。[证明](replay/radial-cone-lower-end-gluing.md) · [证书](replay/radial-cone-lower-end-gluing-certificate.py) · [独立核对](replay/radial-cone-lower-end-gluing-second-reader-check.py) · [第二次穷举](replay/radial-cone-lower-end-gluing-second-reader-seven.py) · [这套做法的边界](replay/radial-cone-lower-end-gluing-obstacles.py)。

**附录 D.9：余弦读数方差的首项常数。** 两条矩上界下用有噪余弦读数估计方差时，定中心二阶矩估计的常数至少是 $2\cdot3^{-5/4}$；四个节点 $(\theta_0,\pi-\theta_0,\pi+\theta_0,2\pi-\theta_0)$（$\theta_0=\arccos(1/\sqrt3)$）恰好取到，整数节点 $(7,16,30,39)$ 的常数介于 $0.5065573$ 与 $0.50655746$ 之间。说明写出全部证明，另含律可放在任意实数高度时的精确首项常数、实际纵标上由整数关系决定的两种情形，以及读数时刻与测点数的下界。程序用球算术与精确有理运算复算两组节点的界，约一秒。[证明](replay/cosine-variance-leading-constant.md) · [区间证书](replay/cosine-variance-leading-constant-certificate.py)。

**附录 D.9：余弦读数方差的显式估计与读数时刻。** 接着首项常数一条，编号为定理 9–12。纵标之间没有系数绝对值不超过 $K+1$ 的整数关系时，乘积 Fejér 核给出显式估计，最坏误差为 $\frac12(1+\frac1K)\sqrt{L\eta}+O(\eta^{3/4})$；纵标线性无关时它取到 $\frac12\sqrt L$。读数时刻的界依赖纵标被小系数整数关系同时逼近的程度，并证明这类依赖去不掉：误差低于 $2\cdot3^{-5/4}\sqrt{L\eta}$ 迫使读数时刻至少与临界高度附近 $1/\lvert a-3b\rvert$ 同阶。任一奇数比的无穷多对纵标都抬高上极限；只排除系数不超过 $13$ 的关系，就把上极限压到 $2\cdot3^{-5/4}\sqrt L$ 以下。关系秩为正而有限时的显式估计见下一条。程序用 sympy、球算术、按编号严格隔离的纵标与浮点整体检验复算，约半分钟。[证明](replay/cosine-variance-explicit-estimator.md) · [复算程序](replay/cosine-variance-explicit-estimator-check.py)。

**附录 D.9：余弦读数方差在正有限秩与奇数项关系下的结果。** 接着上一条，编号为定理 13–17。纵标关系秩为正而有限时写出了显式估计：全部关系只涉及有限集 $F_0$、$F_0$ 中纵标都是同一个数的整数倍时，按读数序号模 $Q$ 的余数分组并取显式组权，估计在 $F_0$ 上恰好复现 $\gamma^2$，最坏误差仍是 $\frac12(1+\frac1K)\sqrt{L\eta}+O(\eta^{3/4})$；一般的有限秩把分组换成基频上的 Fejér 核。所以秩有限时显式估计取到 $\frac12\sqrt L$，上一条没有做成的那一问有了肯定的回答。对奇数 $p\ge3$，无穷多组满足 $a=b_1+\cdots+b_p$、$\frac1p\sum_i(b_i/a)^2\le\bar\rho$ 的纵标使上极限至少 $\frac12(1-\bar\rho)\sqrt{2/S_p}\,\sqrt L$；只含一个偶数项关系的一块纵标用同类比较抬不高常数。读数时刻的下界推广到 $p$ 项近似关系，并在实际纵标上算出数值。没有做成的有三件：读数时刻增长率固定的估计能否恰好取到锐常数，左边系数大于 $1$ 的关系会不会抬高上极限，实际纵标是否迫使小步长。程序用 sympy、mpmath、球算术与浮点整体检验复算，约两到四分钟，需要 `python-flint`、`numpy` 与 `scipy`；另有一份只从陈述出发的独立核对，第二读者补上的一条假设记在说明末尾。[证明](replay/cosine-variance-finite-rank-and-odd-relations.md) · [复算程序](replay/cosine-variance-finite-rank-and-odd-relations-check/run_check.py) · [独立核对](replay/cosine-variance-finite-rank-and-odd-relations-check/second_reader.py)。

**附录 A：原观测窗实现字的重量。** 只观测到滞后 $363$ 的原窗口里，实现字的长度是 $729r$。窗口计数的 Cauchy–Schwarz 不等式、自相关的总和恒等式与半计数的次可加性，加上五张傅里叶对偶证书，给出：长 $2\cdot729$ 的实现字取补后重量只能是 $58$ 或 $59$，长 $3\cdot729$ 的在 $87$ 与 $92$ 之间。说明同时证明这些线性条件排除不了任何长度：表 $r\,A_1(d\bmod729)$ 对每个 $r$ 都满足它们。最短周期的上下界 $2\cdot729$ 与 $21\cdot729$ 不变。程序用精确整数与球算术核对 $45$ 项，约两分钟，需要 `python-flint`。[说明](replay/waist-original-window-word-weights.md) · [证书](replay/waist-original-window-word-weights-certificate.py)。

**附录 A：长 $2\cdot729$、重量 $58$ 的实现字不存在。** 上一条留下的两个重量里，$58$（以及它的取补 $1400$）可以排除，$59$ 没有判定。把一按不超过 $6$ 的间隔分成块；同一个三点形状在相距 $7$ 至 $363$ 的两处出现会使该滞后的自相关至少为 $3$，所以含同一形状的块绕圆一周各占 $364$ 加跨度。由此得到一个按块型计数的整数规划。一份目标为 $277/2$ 的对偶证书把可用的块型从 $485658$ 种减到 $10899$ 种，再按含七个连续点的块分成 $101$ 种情形，每种情形的整数上界都小于所需值。最短周期的上下界 $2\cdot729$ 与 $21\cdot729$ 不变。程序只用整数算术下结论，线性规划求解器只提出候选乘子；约一分钟，需要 `numpy` 与 `scipy`。[说明](replay/waist-original-window-length-1458.md) · [证书](replay/waist-original-window-length-1458.py)。

**附录 A：长 $2\cdot729$、重量 $59$ 的部分结果。** 重量 $59$ 仍未判定。新排除一个子情形：不存在每 $7$ 个相邻位置至多含 $4$ 个一的实现字，所以实现字若存在，必有 $7$ 个相邻位置含至少 $5$ 个一。做法沿用上一条的块分解：同一个四点形状在不同块里的两处出现相距至少 $364$，由此至多 $3$ 个块含四个连续的一；一份分母为 $117$ 的整数对偶证书说明各块的余量之和不超过 $38/117$，枚举全部 $104709304$ 个块之后只剩 $214$ 种块型，它们的多重集穷举没有解。$7$ 个相邻位置可以含 $5$ 个一时，块内条件能够同时满足（有一个 $12$ 块、$59$ 点的整数见证），所以只看块内点对的论证到此为止，往下需要块与块之间的点对。程序只用整数算术下结论，需要 `gcc`，约五分钟。[说明](replay/waist-original-window-length-1458-weight-59.md) · [检查程序](replay/waist-original-window-length-1458-weight-59.py) · [证书程序](replay/waist-original-window-length-1458-weight-59-cert.c)。

**附录 A：原生 Haar 矩。** 添上两枚无理标签 $(1+i)/\sqrt2$ 与 $(1+j)/\sqrt2$ 后，$100$ 个地址落在 $24$ 条射线上，对称律满足六阶矩的全部 $84$ 个方程。公分母不超过给定上界的两枚有理标签都不满足，程序用精确有理秩逐对排除。[两枚标签与六阶矩](replay/two-label-sixth-moment-certificate.py)。

**附录 A：由对合联系的两枚新增标签。** 保留八枚标签，两侧再加入同样的两枚标签 $g,h$，其中 $h=vg\bar v$ 或 $h=vg\bar vw$，$v\ne w$ 取自 $\mathbf i,\mathbf j,\mathbf k$，共九个映射。六次矩方程里有 $27$ 个齐次线性方程，只含十三个关于新标签的未知数。对非零实四元数 $g=(a,b,c,d)$，它们有非零解，当且仅当某个 $a\pm b\pm c\pm d=0$，或至少两个坐标为零，或恰有一个坐标为零而另外三个绝对值相等。证明是书面推导，有两位读者；其中的恒等式、行列式与秩由程序用整数精确核对。另一个程序从定义出发枚举小素域上 $|g|^2\ne0$ 的全部射线，只作一致性检验。在复数域上这条等价不成立，说明里给出一个显式反例，它的秩由[另外两个程序](replay/haar-six-moment-involution-strata-check/)在 $\mathbb Q$ 上的 $32$ 维代数里精确算出，不在总核对之内。总核对约两分钟，需要 `python-flint` 与 `numpy`。说明的第 10 节另证一条更强的结论：$h=v_1gv_2$，$v_1,v_2$ 取自 $1,\mathbf i,\mathbf j,\mathbf k$ 且不都是 $1$（共十五个映射，含上面九个）时，对任何非零实四元数 $g$，十枚标签上都没有实权律实现 Haar 六次矩；权可以带符号，律可以不对称。证明有两条。一条是手算，把问题化为四次矩问题后分情形导出矛盾，只有一位读者，等式由程序精确核对。另一条是三张整系数证书：一个依赖 $g$ 的六次型在全部 $100$ 个地址上为零，Haar 平均却是正数；证书由两份独立编写的程序核对。另外十二个对合映射 $h=eg\bar e\,u$（$e$ 取 $\mathbf i\pm\mathbf j$、$\mathbf i\pm\mathbf k$、$\mathbf j\pm\mathbf k$，$u=1$ 或与 $e$ 正交的那个虚单位）也已判定：对非零实四元数 $g$，十枚标签上有实权律，当且仅当 $g$ 在八条射线 $ec$ 上，$c$ 取八枚标签。这些射线没有有理单位代表。同一份说明还列出这十二个映射上 $27$ 个线性方程有非零解的全部位置。证明是书面推导；第二位读者逐步重推，另写程序核对，并给出一条只用一张整系数证书的证明。那条证明只有一位读者；它的证书另由独立编写的程序在随机整数点上核对，其余三步也另有独立程序核对。保持八枚标签的映射 $g\mapsto og\bar o\,v$（$o$ 取正八面体群的 $24$ 条射线，$v$ 取 $1,\mathbf i,\mathbf j,\mathbf k$）共 $96$ 个，其中的对合就是上面这 $27$ 个；其余 $69$ 个里，恒等映射就是只加一枚标签，补零后归结为十五个映射的结论，所以也没有律；另外 $68$ 个见下一段。一般位置的标签对（$h$ 不是 $g$ 在这 $96$ 个映射下的像）仍没有处理，只有有限范围内的精确普查：坐标不超过 $3$ 的整数射线的全部 $613278$ 个无序对里，恰有 $48$ 对有律，都在十二条模方为 $2$ 的射线之间，正好是这十二个映射给出的那些对。[说明](replay/haar-six-moment-involution-strata.md) · [总核对](replay/haar-six-moment-strata-recheck.py) · [第 10 节的程序与证书](replay/haar-six-moment-fifteen-maps/) · [十二个映射的说明](replay/haar-six-moment-twelve-maps.md) · [复核](replay/haar-six-moment-twelve-maps-review.md) · [程序与证书](replay/haar-six-moment-twelve-maps/)。

**附录 A：其余 $69$ 个映射。** 上一段的 $96$ 个映射里不是对合的 $69$ 个也已判定：恒等映射、$32$ 个三阶映射与 $36$ 个四阶映射。对任何非零实四元数 $g$ 与 $h=\gamma(g)$，十枚标签上有实权律，当且仅当 $g$ 与 $h$ 落在十二条模方为 $2$ 的八面体射线的两个不同陪集里；这十二条射线分成 $(1+\mathbf i)V$、$(1+\mathbf j)V$、$(1+\mathbf k)V$ 三个陪集，$V=\lbrace1,\mathbf i,\mathbf j,\mathbf k\rbrace$，每个四条。权可以带符号，律可以不对称。这些射线没有有理单位代表，所以这 $69$ 个映射都给不出两枚有理单位标签；有律的无序对共 $48$ 对，正是上一段普查找到的那些。证明把三阶与四阶的 $68$ 个映射用共轭搬到四个代表上，每个代表有一张整系数证书：一个系数依赖 $g$ 的六次型在全部地址上为零，Haar 平均是正数乘 $|g|^{2k}(S_1+3S_2)$，$S_1,S_2$ 是平方和，公共零点恰是 $24$ 条八面体射线；这 $24$ 条射线上再逐条判定。恒等映射由十五个映射的结论补零得到，另有一张直接的证书。另外五张证书对 $27$ 个对合给出同一个平均，于是同一句话对全部 $96$ 个映射成立，不必引用前两份说明。证明是书面推导，第二位读者逐步重推，没有发现数学错误；复核指出的十处表述问题已在说明里改正。十张证书由作者的程序完整乘开核对，又由第二位读者另写的两套程序核对，一套完整乘开，一套用整点加次数界。第二位读者还用自己写的精确秩程序找反例，没有找到。归档时按归档的布局重跑：`recheck.py` 的 $104$ 项检查全部通过，约一分半钟；复核的程序 `p1`、`p3`、`p4` 与 `p5`（各十张证书）、`p6`、`p7`（三种范围）、`p8`、`p10`、`p13`、`p14` 都以 `RESULT: as stated` 结束，`p9`、`p11`、`p12` 没有重跑。需要 `python-flint` 与 `numpy`。[说明](replay/haar-six-moment-remaining-maps.md) · [复核](replay/haar-six-moment-remaining-maps-review.md) · [程序与证书](replay/haar-six-moment-remaining-maps/)。

**附录 A：两枚新增标签，已经排除的几类位置。** 保留八枚标签，两侧再加入同样的两枚标签 $g,h$，不假设两者之间有任何关系，$g,h$ 是任意非零实四元数，权可以带符号，律可以不对称。下列位置上都没有律：只加一枚标签；$g$ 或 $h$ 落在十二条 Hurwitz 射线上，另一枚任意；$g,h$ 同射线；$g,h$ 各在十六条线 $(\mathbb R+\mathbb Rs)w$ 中的任一条上，$s=\pm\mathbf i\pm\mathbf j\pm\mathbf k$，$w\in\lbrace1,\mathbf i,\mathbf j,\mathbf k\rbrace$，两条线可以不同。这些线上有无穷多个有理单位点，例如 $(1+4\mathbf i+4\mathbf j+4\mathbf k)/7$，所以这是又一批不靠分母上界的排除。另外，$g,h$ 同在一个包含四面体群的有限旋转群里时，有律的恰是已知的 $48$ 对。证明都用同一条恒等式：取两个在各自一侧的地址上为零的三次型，它们的乘积上，律只剩七个旧地址轨道与 $g\bar h$ 一项；“一枚在 $1,\mathbf i,\mathbf j,\mathbf k$ 上”归结为三次型 $x_1x_2x_3$ 必须在九个点上为零，“两枚在线上”归结为一个 $2\times2$ 的配对秩为 $2$ 而右边秩至多为 $1$。除了那 $48$ 对是否总没有律，仍然没有回答。证明是书面推导；第二位读者把每一步从头重推，并另写程序核对，没有发现影响结论的错误，指出的十处表述问题已在说明里改正。第二位读者另有一条更强的结论（一枚在线上、另一枚任意就没有律），证明靠程序给出的余因子，只有这位读者一个人推过，没有采用。归档时按归档的布局重跑：十个程序（作者的一个、归档时添的两个、复核的七个）末行都是 `RESULT: as stated`，最长的一个约三分钟。 需要 `numpy`、`sympy` 与 `python-flint`。[说明](replay/haar-six-moment-two-label-slices.md) · [复核](replay/haar-six-moment-two-label-slices-review.md) · [程序](replay/haar-six-moment-two-label-slices/)。

**附录 A：三枚新增的有理标签。** 保留八枚标签，两侧再加入同样的三枚有理单位标签。取三个绕 $\mathbf i$ 轴的有理转动 $g_x=a_x+b_x\mathbf i$（$a_xb_x\ne0$），记 $h=(1+\mathbf i+\mathbf j+\mathbf k)/2$，标签取 $g_xh^{e_x}$，$e_x\in\lbrace0,1,2\rbrace$。十一枚标签上有满足六次矩方程的实权律，当且仅当三个指数两两不同、三个转角模 $\pi$ 两两不同；这时有对称的律，权由闭式给出。分母最小的例子是 $(12+5\mathbf i)/13$、$(1+7\mathbf i+\mathbf j+7\mathbf k)/10$、$(1-7\mathbf i-7\mathbf j-\mathbf k)/10$。这些律都带负权，而且换不掉：这一族里每一个律在六组射线上的总权都是由转角定出的数，其中总有负的，上例里有一组是 $-28561/207360$。所以这一族里没有概率律。各枚标签右乘 $1,\mathbf i,\mathbf j,\mathbf k$，整组再作 $96$ 个保持旧标签的映射之一，结论不变。这一族之外：公分母不超过 $7$ 的任意三枚有理标签上没有律，带符号的也没有，含 $1,\mathbf i,\mathbf j,\mathbf k$ 的也算在内；三枚分别绕 $\mathbf i,\mathbf j,\mathbf k$ 轴的有理转动（不乘 $h$ 的幂）在算过的五个勾股角上，转角两两不同时也有带符号的律，那里有没有概率律没有判定。三枚有理标签上有没有概率律，仍然没有回答。证明是书面推导。第二位读者逐步重推了前两条定理，指出十处表述问题，已在说明里改正；“这一族里没有概率律”是第二位读者证明的，证明在复核里。第三位读者以找错为目的把这条证明从头重推，并从定义出发在二十万多组标签上用精确秩直接检验，结论相同；这位读者指出的八处表述缺口已在复核里补上。六个总权有一行的写法 $b_{x,m}=\cos\varphi_w/\bigl(12\sin\varphi_x\sin(\varphi_x-\varphi_w)\bigr)$（标签按指数编号，$\lbrace x,m,w\rbrace=\lbrace0,1,2\rbrace$），由第三位读者给出，归档时从方程组重推过。归档时按归档的布局重跑：作者的程序末行与说明所述相同，五个改错一处的对照按预期报错；复核的十三个程序与第三位读者的程序都以 `RESULT: as stated` 结束。归档时添的四个程序（`coset_overlaps.py`、`hurwitz_triples.py`、`hurwitz_family.py`、`axis_family.py`）只有一位作者。需要 `python-flint`，个别程序另需 `numpy`、`scipy` 或 `sympy`。[说明](replay/haar-six-moment-three-labels.md) · [复核](replay/haar-six-moment-three-labels-review.md) · [第三位读者的意见](replay/haar-six-moment-three-labels-review-2.md) · [程序与证书](replay/haar-six-moment-three-labels/)。

**附录 A：七站网格的首项系数。** 七站等距网格的固定直达读数里，首项系数恰是 $\Lambda_7=t$，$t\approx0.3159635192$ 是 $20t^6+60t^5-167t^4-576t^3-375t^2+54t+40$ 在 $(0.3159635192,0.3159635193)$ 内的唯一根；附录原来只有 $7/25<\Lambda_7\le t$。等式是欧氏几何的陈述，证明不用 RH：$\mathbb R^3$ 中七个点 $x_0=0,x_1,\ldots,x_6$ 满足 $\lVert x_6\rVert^2=6$，$\Lambda_7$ 是 $\max_{i<j}\bigl\lvert\lVert x_j-x_i\rVert^2-(j-i)\bigr\rvert$ 的最小值。[证明与重放办法](replay/rh-seven-station-sharp-coefficient.md)是计算机辅助的。误差表 $\varepsilon$ 对应的 Gram 矩阵须半正定且秩不超过 $3$。取有理数 $t_1=493693/1562500$，比 $t$ 大不到 $10^{-9}$；一张超平面把立方体 $[-t_1,t_1]^{20}$ 分成两侧。一侧再加十个由半正定性推出的切面，所得多面体的每个顶点上“三个最小特征值之和为正”的凸条件都成立，所以这一侧没有可实现的误差表：立方体的 $2^{20}$ 个顶点里有 $1390$ 个不满足，逐个加入半空间并精确追踪 $6319$ 个交点以后没有剩下。另一侧由两条引理推出误差表只能是附录的构型，用到的两个常数满足 $0.0861049<0.0906367$。由此最优的平方距离表只有一张，构型在保持原点的正交变换下唯一。判定都用精确有理数或严格区间运算。第二位读者以找错为目的重推了证明，另写不用 FLINT 的程序重算证书与常数，并给出一份不枚举顶点的分支定界证书（$216$ 个小盒，双精度加写明的误差界）；复核指出的十一处表述问题已经改正。归档时按归档的布局从干净状态重跑：二十八条命令的结果都与说明相同，其中两条演示退化的命令按预期以退出码 $1$ 停止。没有 Lean 形式化；附录由 RH 得到重叠展开式的那一步不在这份证明的范围内。需要 `python-flint` 与 `numpy`，分支定界的核验另需 `g++`。[程序与证书](replay/rh-seven-station-sharp-coefficient/)。

**第 10 章：零耦合形状均值的两套采样器。** 周期 $4^4$ 格在零耦合下的形状均值 $\mathbb ET$ 有两个数值读数：已发布的分层乘性 Metropolis 四链给出 $-29.4374$，逐类精确条件抽样的吉布斯采样器给出 $-29.344\pm0.016$。[门槛判定与吉布斯采样](replay/ch39-regge-zero-coupling-threshold.md)（[程序](replay/ch39-regge-zero-coupling-threshold.py)）写出格、边的 $15$ 个类与逐类条件律，并核对门槛判定所用的精确事实。[两套采样器的对照](replay/ch39-regge-sampler-crosscheck.md)（[程序](replay/ch39-regge-sampler-crosscheck.py)）固定其余边，把两个转移核与可以逐边精确积分的一类边条件律比较，没有发现偏差；改坏任一转移核的对照运行都被检出。三种更新共 $18$ 条链合并为 $\mathbb ET=-29.365\pm0.005$、$\mathbb ET^3=-25363\pm14$，原来的差是两次统计涨落的叠加。各链每次全扫的 $T$ 在[链的记录](replay/ch39-regge-sampler-crosscheck-chains.csv)中，[合并表的复算程序](replay/ch39-regge-sampler-crosscheck-pool.py)用另一种自相关估计重算合并值。这些都是马尔可夫链的统计读数，链没有严格的混合误差界，$\mathbb ET$ 的符号仍没有证明。

**第 10 章：零耦合形状均值的符号证书。** 零耦合下 $\mathbb ET$ 与 $\mathbb ET^3$ 的符号有了一份抽样证书：$\mathbb ET\le-1.26$、$\mathbb ET^3\le-2.0$、$\Pr(T\ge0)\le e^{-82.9}$，出错的概率不超过 $2\times10^{-10}$，前提是把伪随机数当真随机数，并忽略双精度舍入。它不用马尔可夫链的混合假设。[推导与读数](replay/ch39-regge-zero-coupling-sign-certificate.md)先证明：配分函数 $Z(\lambda)=\int e^{-V+\lambda S_R}dq$ 若满足 $\log Z(\lambda)\le\log Z(0)-g$，就有 $\mathbb ET\le-g/(\lambda\,\mathbb E\sqrt V)$，$g\ge0.84$ 时三阶矩也为负；再用 Hölder 与 Finner 不等式把 $Z(3/2)$ 化到含四个单形的三十维积分，在严格包络下用拒绝抽样取得独立样本，得到 $128\log I\le1635.3$；另一侧由十六遍退火重要性抽样得到 $\log Z(0)\ge1718.28$。[程序与证书记录](replay/ch39-regge-zero-coupling-sign-certificate/)有抽样、配对、退火和二十三项核对。[第二位读者的复核](replay/ch39-regge-zero-coupling-sign-certificate-review.md)（[程序](replay/ch39-regge-zero-coupling-sign-certificate-review/)）逐步重推，另写三十个程序检验，没有发现影响结论的错误：不用剖分另估 $\log B_0$，绕开整条抽样链直接估三十维积分，都与证书相容；九处故意改错全部被检出；八处表述已按复核改正。这是带错误概率的数值结论，不是证明：没有区间算术，包络与剖分没有写成机器可查的证明。接受的 $153006$ 个点等数据文件没有入库，生成办法与 sha256 在说明第 9 节；归档后重跑了前四个切片，得到的点与记录逐字节相同。$\Pr(T\le-27)$ 的概率门槛这条路线到不了。
