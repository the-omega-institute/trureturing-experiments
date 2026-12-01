# 原生七权接入独立 SU(5) 规范塔的条件

若统一规范群与味群作用可交换，原秩五分裂联络不能承载一份完整的 $\mathbf{10}\oplus\overline{\mathbf5}$ 同时保留七权的原生味赋号。首枚实际黎曼零点构造的不可约 $SU(2)_F$ Serre 丛以平行交错式识别基本与对偶，消除了这一联络障碍。加上指定的八维场后，已发表的同手征旋量配对允许三个满秩带电质量矩阵，也允许破缺规范矢量介导 $\Delta B=\Delta L=\pm1$。最小八维场表仍有局部规范反常。以下分别给出背景、谱和顶角的量词。 [固定秩五源文](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [同提交复算](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py) · [指定公开实验树](https://github.com/the-omega-institute/trureturing-experiments/tree/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research)

## 1. 同一多重态需要同一味联络

设候选规范群为 $SU(5)_G$，味群为另一因子 $G_F$。取单位周期的标记四环面 $X$、原物理取向与 $G_0=I_4-J_4/5$。只讨论普通复线性最小耦合的积群表示和积联络。规范五维基本表示分为色三维 $V$ 和弱二维 $W$。下表以 $q=6Y$ 记超荷，以 $+, -$ 分别记原味基本和味对偶。七权计数把弱双重态拆为两权，色重数另计。 [原七权表和实际短线角色](ch39-hypercharge-from-native-short-flavor-line.md#商群表示与实际三重核)

| 场 | 统一表示内的分量 | $q$ | 味赋号 |
| --- | --- | ---: | --- |
| $Q$ | $V\otimes W\subset\wedge^2\mathbf5$ | 1 | $+$ |
| $u^c$ | $\wedge^2 V\subset\wedge^2\mathbf5$ | −4 | $-$ |
| $e^c$ | $\wedge^2 W\subset\wedge^2\mathbf5$ | 6 | $-$ |
| $L$ | $W^\vee\subset\overline{\mathbf5}$ | −3 | $+$ |
| $d^c$ | $V^\vee\subset\overline{\mathbf5}$ | 2 | $-$ |

**表示判据。** 若统一表示 $R$ 是不可约的，整块是 $R\otimes M$，其中 $M=\operatorname{Hom}_{SU(5)_G}(R,\mathcal H_R)$，味群只在 $M$ 上作用。这由完全可约性和 Schur 引理得出。限制到标准模型子群后，每个分量沿用同一个 $M$。每个统一块同时要求 $M\simeq E$ 和 $M\simeq E^\vee$，故需要复线性味等变同构 $E\simeq E^\vee$。反过来，若有此同构，逐分量换框就实现原赋号。

**联络判据。** 固定统一联络在基本表示中的分块，去掉各分量的规范因子后，上述两个同构还须平行。等价地，基点上存在可逆复线性 $S$ 交织所有基点回路的味和乐与其对偶。充分性来自沿路径延拓 $S$，回路交织保证路径无关。必要性也可沿把两种味赋号相连的破缺根来看。先剥掉该根自身的规范线，根的味部分必须是平行的可逆交织。共轭等谱或同指标只约束谱，不能充当这个复线性顶角。该判据针对一份完整 $\mathbf{10}$ 与一份完整 $\overline{\mathbf5}$ 的共同味块。增加统一多重态、让轻分量来自不同多重态，或选用其他群作用，需要另给场表和质量机制。

**原秩五反例。** 原曲率除去公共 $-2\pi i$ 后，按 $12,13,14,23,24,34$ 排列为
$$
u=(1,0,0,0,0,0),\qquad v=(0,1,-1,1,-1,3),\qquad w=-u-v.
$$
五条平行线的曲率为 $(u,v,w,u,-u)$，新增两条带互反平坦扭转。任取基点，在 $(E_1+E_3,E_2+E_4)$ 上的归一曲率本征值是 $(1,1,-2,1,-1)$。对偶取反，三次迹从 $-6$ 变为 $+6$。平行同构必须共轭曲率矩阵，故已经在一个切平面上矛盾，且与双钟和加上的平坦扭转无关。两份新增线彼此对偶，原三线的曲率结构仍给出此反证。两方线指标却同为 $(0,0,3,0,0)$，因为线指标是曲率 Pfaffian，对全体变号不变。即使把味作用降为原背景的和乐作用，联络判据仍失败。

**Serre 丛。** 复用首枚实际零点的五点见证，五个点为 $t v_i$，其中 $t\in(0.92708282782569018223119,0.92708282782569018223120)$。任四点的二倍 theta 取值同构给出局部自由扩张。源文在实际度量下证明稳定，反向取向得 $c_2=5-2=3$，回到物理取向得不可约自对偶 $SU(2)_F$ 联络，$\int_X\operatorname{ch}_2(E)=3$。平行的行列式平凡化给出复交错式 $\varepsilon_E$，映射 $s\mapsto\varepsilon_E(s,\cdot)$ 就是所需的平行复线性同构。与其相应的四元数结构是反酉映射，两者在后文各有用途。

对任一共同自旋结构和任一平坦酉线 $\mathcal F_a$，记 $K_a=\ker D^+_{E\otimes\mathcal F_a}$。自对偶曲率在负手征旋量上的 Clifford 项为零，负手征零模必须平行。自旋和扭转都只乘标量角色，任何非零平行旋量都会给出味和乐的不变线，与不可约性矛盾。指标为 3，所以每个扭转都有 $(3,0)$ 手征核。连续性、紧预解式和紧致角色环面给物理 Dirac 正质量的统一下界 $G_*>0$，源证书没有给出其数值。普通迹 Yang–Mills 作用下，该自对偶味背景与任一平坦 $A_G$ 都是经典驻点，内四维的规范应力为零。 [首零点 Serre 构造及指标](ch39-cyclic-serre-explicit-first-zero-theta.md) · [一般 Serre 丛的 Dirac 与应力证明](ch39-metric-serre-three-charge-self-dual-bundle.md#4-原定向下的联络手征与作用)

## 2. 一条超荷线决定全部规范与 Higgs 位移

令 $d=x-y$，原短味线给出 $\chi=d(e^3-e^4)$ 周。对每条格周期 $k$，设 $t_k=e^{2\pi i\chi(k)}$。统一规范和乐可取
$$
U_G(k)=\operatorname{diag}(t_k^{-2}I_3,t_k^{3}I_2).
$$
行列式为一且所有周期和乐可交换，所以这是一条平坦的 $SU(5)_G$ 联络。丛为 $\mathcal F_{-2\chi}^{\oplus3}\oplus\mathcal F_{3\chi}^{\oplus2}$。外平方和对偶给出表中的五种角色。作用在伴随上的共轭给色块及弱块位移零，给 $E_{i\alpha}$ 与 $E_{\alpha i}$ 位移 $-5\chi,+5\chi$。它们是 $(\mathbf3,\mathbf2)_{-5/6}$ 与共轭。设 $5\chi$ 模整余格非零，整个和乐的共同中心化子就是 $S(U(3)\times U(2))$。若 $5\chi$ 为整余格，和乐取值在统一群中心，完整伴随仍有零模。

设物理度量为 $R^2G_0$，$M_{\rm KK}=2\pi/R$。统一矢量的四维分量与味单态基本标量的几何质量满足
$$
m_{q,n}^2=M_{\rm KK}^2|n-q\chi|_{G_0^{-1}}^2,\qquad
|p|_{G_0^{-1}}^2=\sum_{j=1}^4p_j^2+\Big(\sum_{j=1}^4p_j\Big)^2,\qquad n\in\mathbb Z^4 .
$$
对 $A_\mu$ 这是平坦背景下的伴随协变 Laplacian。对基本标量，色三重态 $H_C$ 和弱双重态 $H_W$ 的 $q$ 分别是 $-2,3$。最近整数 $r$ 给 $n=(0,0,r,-r)$，逐坐标最小且使总和项为零，故三种归一最低平方质量是 $2\operatorname{dist}(qd,\mathbb Z)^2$。以下两点是外供角色的精确算例。

| $d$ | $m_{X,Y}^2/M_{\rm KK}^2$ | $m_{H_C}^2/M_{\rm KK}^2$ | $m_{H_W}^2/M_{\rm KK}^2$ |
| ---: | ---: | ---: | ---: |
| $1/3$ | $2/9$ | $2/9$ | $0$ |
| $1/30$ | $1/18$ | $2/225$ | $1/50$ |

对 Serre 丛，原短线公式只提供可以外供的数值。不可约联络没有可供该拉回使用的平行磁线。如果还要求原五步循环保持该特定方向的 $\chi$，由于 $R E_2=E_3$，不变性已要求 $d=0$ 模整数。把同一首零点的旧双钟读数作为外供角色，严格有 $0.87474927243966275<d<0.87474927243966276$。下表为 Arb 外包的最低质量区间。三者都由原钟导出的数值给定，绝对标尺仍是输入。

| 分量 | $m/M_{\rm KK}$ |
| --- | --- |
| $X,Y$ | $(0.52855717430846,0.52855717430847)$ |
| $H_C$ | $(0.35426255522585,0.35426255522586)$ |
| $H_W$ | $(0.53139383283877,0.53139383283879)$ |

特别地，以这枚零点的旧角色和单一最轻波作轻体希格斯，几何模型若要求 $h\le130\,\mathrm{GeV}$，就要求 $M_{\rm KK}<245\,\mathrm{GeV}$。高 KK 标尺下要得到轻双重态须另给机制。 [原短线拉回](ch39-hypercharge-from-native-short-flavor-line.md#由同一味联络取闭路) · [首零点双钟区间源](ch39-first-zero-traceless-flat-completion.md#零点编号和有限整数搜索) · [循环平坦角色条件](ch39-cyclic-serre-family-characters-and-ckm.md)

## 3. 八维场表、全部三次顶角与反常

用 $\mathbb R^{1,3}\times X$ 上的积自旋结构，取同一八维手征的两份独立复 Weyl 场 $T^{AB}=-T^{BA}$ 和 $F_A$，分别在 $(\mathbf{10},\mathbf2)$、$(\overline{\mathbf5},\mathbf2)$。选手征约定使外四维左手与内正手征配对。另加一个复标量 $H^A\in(\mathbf5,\mathbf1)$，采用局域、无导数的三次耦合。味双重态费米子、味单态标量和这里的八维洛伦兹手征都是额外输入。若要右手中微子的左手电荷共轭记号，可另加同手征复 Weyl $N\in(\mathbf1,\mathbf2)$。用 $B_8$ 表示源文的复双线性自旋标量。三次张量可写作
$$
\begin{aligned}
\mathcal Y_u &= y_u\,\varepsilon_{ABCDE}\,\varepsilon_{fg}\,B_8(T^{AB,f},T^{CD,g})H^E,\\
\mathcal Y_d &= y_d\,\varepsilon_{fg}\,B_8(T^{AB,f},F_A^g)(H^\dagger)_B,\\
\mathcal Y_\nu &= y_\nu\,\varepsilon_{fg}\,B_8(N^f,F_A^g)H^A\qquad(N\text{ 存在时}).
\end{aligned}
$$
另加 Hermitian 共轭。统一中心的五阶性给 $T,F,N,H,H^\dagger$ 分别记 $2,-1,0,1,-1$ 模五。两未共轭费米子与一个标量的全部配对中，只留下上列三项。每项的规范收缩唯一到标量倍数，分别由两份二形式外积、单次上下降指标评价、$\overline{\mathbf5}\otimes\mathbf5$ 评价给出。味单态唯一来自 $\mathbf2\otimes\mathbf2$ 的交错因子。含一个 Dirac 共轭的同手征洛伦兹标量恒零，异手征两未共轭半自旋之间也没有此复双线性标量。

具体地，复化 $\mathrm{Spin}(1,7)$ 的半自旋用 $\Lambda^{\mathrm{even/odd}}\mathbb C^4$，令 $B_8(s,t)=[\tau(s)\wedge t]_4$，其中 $\tau$ 反转外积次序。外乘与内缩对这个配对自伴，其 Clifford 交换子反自伴。互补次数同奇偶，换槽符号为 $ +1$，故两同手征配对各自对称。标准四加四分支中，限制到 $S_{4,L}\otimes S^+$ 的非退化配对是 $\varepsilon_{4,L}\otimes\varepsilon_{S^+}$，可乘一个公因子吸收进 $y$。同时 $\varepsilon_{ABCDE}$ 交换两个二指标块给 $(-1)^{2\cdot2}=+1$。所以 $TT H$ 的自旋、规范、味三个张量换槽符号为 $(+,+,-)$，总号为负，恰由 Grassmann 统计留下。若只有一份四维 $\mathbf{10}$ Weyl 场，直接乘味 $\varepsilon_{fg}$ 时符号变为 $(-,+,-)$，总号为正，收缩恒零。实际降维多了内自旋 $\varepsilon_{S^+}$，有效代张量来自对称的 $\varepsilon_{S^+}\otimes\varepsilon_E$。 [已发表的八维配对与 Clifford 约定](ch39-stable-kernel-light-higgs-yukawa-gap.md#2-允许的标量双线性与电荷共轭)

展开统一指标，$TT H$ 含 $Q u^c H_W, QQ H_C, u^c e^c H_C$，$TF H^\dagger$ 含 $Qd^c H_W^\dagger,e^c L H_W^\dagger, Q L H_C^\dagger,u^c d^c H_C^\dagger$，可选 $NFH$ 含 $NLH_W,Nd^cH_C$。权荷逐项相加为零。$T$ 的两个交换槽仍由同一个张量确定。破缺后相应分量使用不同内核，交换两个轻场块给转置关系，同一个跨物种 $3\times3$ 块可在各自代基下表示。

**八维局部反常。** 最小复 Weyl 场表只作为经典耦合及谱模型成立。八维局部反常多项式是 $[\widehat A(T)\operatorname{ch}_{\mathcal R}(F)]_{10}$ 的手征求和，纯规范项含五次迹。令 $Q_0=\operatorname{diag}(-2,-2,-2,3,3)$。$\operatorname{Tr}_{10}Q_0^5=4710$，$\operatorname{Tr}_{\bar5} Q_0^5=-390$，计入味倍数后二者合计为 $8640\ne0$。可选 $N$ 对此无贡献。一般地，对 $M\in\mathfrak{su}(5)_\mathbb C$，记 $p_j=\operatorname{tr}_{5}M^j$，由两两相加的特征值可求得两表示合计五次迹 $-12p_5+10p_2p_3$，三次迹的合计却是零。四维每代 $\mathbf{10}\oplus\overline{\mathbf5}$ 的通常统一局部规范反常相消，与八维结论并存。

可用另一组场消去局部反常。加入两份反八维手征、味单态的 $\mathbf{10}\oplus\overline{\mathbf5}$，恰抵消原纯 $SU(5)_G$ 多项式。混合项中味奇次迹为零，味二次迹只能乘已相消的统一三次迹或零一次迹，味四次迹只能乘统一一次迹。引力项同理仅用三次或一次迹，纯引力在形式度十无项。选四环面沿 $E_1$ 的共同反周期自旋，则新增味单态的第一角恒为半整数，故它们没有四维零模。全局反常、量子有效作用及其他允许相互作用仍要在指定的完成模型中核对。 [手征自旋反常的指标公式，Alvarez-Gaumé–Witten §3](https://doi.org/10.1016/0550-3213(84)90066-X)

## 4. 三代满秩的精确充分条件

令 $C=j_{S^+}\otimes j_E\otimes\mathrm{conj}_{\mathcal F}$。两份四元数结构都平行，平方各为 $-1$，故 $C^2=+1$。平行 Clifford 交织使它反酉地把 $K_a$ 送到 $K_{-a}$。整体相位一致选取时，内张量为 $\mathcal B(s,t)=\langle Cs,t\rangle$，Hermitian 内积第一槽反线性。在平坦线的共同周期框令 $U_n(z)=e^{2\pi i n\cdot z}$，有 $D^+_{a+n}U_n=U_n D^+_a$。给 $H_W$ 取一个最近的规范归一化最低波 $U_n/\sqrt{V_X}$，中性凝聚幅及所涉耦合取非零。用 $\delta=3\chi-n$，$h=M_{\rm KK}|\delta|_{G_0^{-1}}$。首项取真实外四维左手场的荷 $a$，把第二场经 $C$ 及 Higgs 波相位送到 $K_b$，得到下列压缩。 [已发表的平面波换框和谱隙证明](ch39-stable-kernel-light-higgs-yukawa-gap.md#3-平面波换框给出两支重叠)

| 支 | $a$ | $b$ |
| --- | --- | --- |
| $Q u^c H_W$ | $\chi$ | $4\chi-n=a+\delta$ |
| $Qd^c H_W^\dagger$ | $\chi$ | $-2\chi+n=a-\delta$ |
| $L e^c H_W^\dagger$ | $-3\chi$ | $-6\chi+n=a-\delta$ |
| $L N H_W$（若加入） | $-3\chi$ | $-n=a+\delta$ |

去掉公因子，每支的奇异值就是 $P_a:K_b\to K_a$ 的奇异值。令 $G_a,G_b$ 为两端首个正 Dirac 质量。对 $u\in K_b$，谱定理给
$$
G_a\|(1-P_a)u\|\le\|D_a^+u\|
 =\|(D_a^+-D_b^+)u\|\le h\|u\|.
$$
交换两端使用伴随有相同奇异值，故
$$
\sigma_{\min}^2\ge \max\bigl(0,1-h^2/\max(G_a,G_b)^2\bigr).
$$
因此 $h<G_*$ 同时保证各支满秩。单波下的充要条件是在耦合和凝聚非零时对应投影可逆。$3d\in\mathbb Z$ 时 $h=0$，成对内核相同，归一化矩阵酉，三个奇异值均为一。在 $d=1/3$ 既有这项精确满秩，又有重 $X,Y,H_C$ 和协变常数 $H_W$。这个见证给三重简并，统一的下型与带电轻子还共用同一八维系数。满秩证据限于树级零模投影，凝聚、绝对质量和质量层级另有条件。

还可给出单波情况下的相位量词。固定任一满足本节恒定三维核条件的味联络和谐波整数 $n=(0,0,r,-r)$。零模维数恒定，Dirac 算子对实 $d$ 解析依赖，零附近的有限秩 Riesz 投影局部实解析。用两投影的压缩 Gram 行列式作可逆性判据，可在局部解析基下计算，取正规化行列式则不依赖基。它在 $d=r/3$ 为 1，故沿实轴零点孤立。在此谐波为最近波的闭相位格上，每支只有有限个秩降相位。并列最低波的任意叠加需另算。首零点的外供 $d$ 确定了 $h/M_{\rm KK}$，给定证书未比较其有限数值和实际正隙，也未取出该点的核重叠。因此该特定相位的 Yukawa 秩尚未判定。

## 5. 破缺根的 $\Delta B=1$ 交换

规范矢量的来源是 $SU(5)_G$ 的独立 Yang–Mills 场。对根 $E_{i\alpha}$（色 $i$，弱 $\alpha$），向量作用在外平方的两个指标上逐个替换，在反基本上取负转置。这给三类非零箭头 $Q\to u^c$、$e^c\to Q$、$d^c\to L$，每个目标超荷比源小 5。略去代矩阵及色弱指标，写
$$
J_X^\mu=J_A^\mu+J_B^\mu+J_C^\mu,\quad
J_A^\mu\sim u^{c\dagger}\bar\sigma^\mu Q,\quad
J_B^\mu\sim Q^\dagger\bar\sigma^\mu e^c,\quad
J_C^\mu\sim L^\dagger\bar\sigma^\mu d^c .
$$
三电流的 $(B,L)$ 为 $(2/3,0),(-1/3,-1),(-1/3,-1)$。若 $J_A$ 和另两类之一同耦合一个矢量模，就无法为该矢量选一个使两顶角均守恒的重子荷。交换给 $J_AJ_B^\dagger,J_AJ_C^\dagger$ 和共轭，分别有 $(\Delta B,\Delta L)=(1,1)$ 和 $(-1,-1)$。在约化流基下的系数由矢量质量逆平方加权，常用归一 $A_\mu=(X_\mu E_{i\alpha}+X_\mu^*E_{\alpha i})/\sqrt2+\cdots$ 给单模公因子绝对值 $g_4^2/(2m_X^2)$。有限复算遍历六个根，用 $\bar\sigma^\mu_{\dot a a}\bar\sigma_{\mu,\dot b b}=2\varepsilon_{\dot a\dot b}\varepsilon_{ab}$ 的符号约定作 Grassmann 排序，两类算符各有一个非零单项，整数系数绝对值为 4 与 2。树级矢量交换保持 $B-L$。

对 $q_t=q_s-5$ 的箭头，矢量内波 $U_n$ 的代矩阵是 $\langle K_{q_t\chi},U_n K_{q_s\chi}\rangle$ 的重叠。经换框，两端扭转相差 $5\chi+n$。单模的三种箭头全部满秩的充分条件为 $M_{\rm KK}|5\chi+n|_{G_0^{-1}}<G_*$，由上一节同一谱隙证明。此条件还未排除不同模贡献之间的抵消，以下给出一个含全塔的非抵消区间。

固定首零点选出的 Serre 联络，令外供 $d$ 从正侧趋于 0。在足够小的开区间内，有 $0<5d<1/2$，三支带电 Yukawa 满秩，且最近根模 $n=0$ 的三个代矩阵连续趋于同一正交基的单位矩阵。对固定外代和指标，其交换贡献有 $1/d^2$ 主项。同一组破缺根的其余矢量模质量平方有统一正下界，且代矩阵条目是紧环面上光滑零模乘积的 Fourier 系数。取零附近连续的零模基，椭圆正则性给局部有界的高阶范数，Parseval 与 Cauchy–Schwarz 使余下质量逆平方加权和有一致有限上界。故两个非零单项的 $1/d^2$ 主项无法被其余矢量层抵消。这里取四维外动量低于相应最轻重矢量的树级局部算符极限。这个开区间给同时满秩和非零维六矢量交换的存在证明，端点由实际谱及重叠控制。源证书没有给出端点数值，因而不能用这条证明认定表中的 $1/30$ 或首零点外供相位落在区间内。

单靠该规范和乐与 $SU(2)_F$ 中心余对称，无法给出保护质子的选择定则。四费米子顶角的味中心荷是偶数。由实际首零点外供相位预测算符系数，仍需 Dirac 核剖面与完整重谱。物理质子寿命还需统一标尺、色三重态交换及其他紫外算符的匹配与低能矩阵元。 [Serre 味余群的独立收缩证据](ch39-cyclic-three-characters-proton-operators.md) · [书中质子六维算符的开放要求](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q3-unified-flavor-and-proton)

## 6. 树级统一归一化与原书标准

设规范项只有一份以 $\operatorname{Tr}_{5}(t_at_b)=\delta_{ab}/2$ 归一的八维 Yang–Mills 动能。对存留的常量规范模，$g_3=g_2=g_4=g_8/\sqrt{V_X}$。在基本表示，$\operatorname{Tr}_5Y^2=5/6$，$\operatorname{Tr}_5T_3^2=1/2$，故统一归一生成元为 $\sqrt{3/5}Y$。树级关系由此固定
$$
k_Y=5/3,\qquad g_Y=\sqrt{3/5}g_4,\qquad
g_1=\sqrt{5/3}g_Y=g_2=g_3,\qquad
\sin^2\theta_W=3/8.
$$
量子匹配需要这座新规范塔、物质塔、标量塔和反常完成的完整阈值。普通八维规范场还含内分量 $A_m$，其零模随实际 Wilson 线稳定机制处理。原秩五交点的对偶短线谱和 Wilson 味动能属于另一背景，那套交点不能作为此处的阈值证据。

《量子计算的几何直觉》§33.9 采用标准模型局域规范代数和一份共同外尔迹归一边界。这里由单群规范动能导出同一树级数值，代价是另外指定积群、Serre 拓扑扇区、八维手征场与标量、超荷平坦角色和尺度。复制旧双钟读数仍需要外供角色。局部反常完成、物理阈值和电弱真空、四维相互作用手征测度、真实味谱与质子寿命、引力连续统标定都还有待推导。按《Omega 统一》第十五章的同一主联络与零事后拟合判据，原四问仍是 **0/4** 闭合。 [《量子计算的几何直觉》§33.9](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [《Omega 统一》第十五章](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md)

## 7. 复算

在本目录运行以下入口，需要 Python 与 python-flint。脚本核对源文件的 SHA-256，复用首零点 Serre 区间证书和内自旋配对整数证书。新增部分计算分裂曲率三次迹、统一权荷和局部反常、三次不变量的交换号与有限秩三 Gram 行列式、六个根的 Grassmann 单项及三个 Wilson 质量区间。连续核、满秩的谱隙判据和全矢量塔非抵消区间由上文证明。 [复算程序](ch39-native-su5-gut-extension-test.py)

~~~sh
python3 -B ch39-native-su5-gut-extension-test.py
~~~
