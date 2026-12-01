# 秩五味联络的伴随涨落缺少希格斯双重态

在原六阶短线延拓中，标准模型弱中心在整个联络伴随丛上作用为恒等，在 \(H=(1,2)_{Y=1/2}\) 上作用为负一。因此任意钟相位和任意内部模式的线性联络变分都没有这类双重态。若保留原标准模型 \(G_6=S(U(3)\times U(2))\) 并把它忠实嵌入 \(U(n)\)，使新伴随含 \(H\) 的最小 \(n\) 是 6。若还忠实保留原平行味环面 \(T_F\) 或完整味群 \(SU(5)_F\)，并要求 \(H\) 味中性，最小 \(n\) 分别为 9 和 11。原三代之间的每个汤川矩阵元都通过标准模型与平行味荷检验。若进一步保持原磁平移且每个通道只有一个希格斯字符，上、下型左质量平方必可同时对角化。

以下是书面推导和有限复算。源模型、扭转及手征谱采用指定的 b4268aef0。c93ba236 的类空极化和减除边界用于区分阈值模型与表示结论。复算脚本按 SHA-256 固定输入。秩五扩展与类空极化的正文、脚本已分别与这两个提交的文件逐字节核对。原书第一问要求同时推出希格斯标定，第三问要求计算汤川谱、混合与重子选择定则。附卷中的希格斯门户与汤川边界给出了不同的条件模型。本文沿用其证据层级。 [秩五固定源与复算](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [c93ba236 的类空极化](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-spacelike-vacuum-polarization-dirac-thresholds.md) · [c93ba236 的减除边界](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-relative-dirac-boundary-scheme.md) · [原书 §33.9 四问](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [附卷希格斯门户](https://github.com/the-omega-institute/trureturing-books/blob/main/books/omega-unification/zh/ch06-higgs-portals-and-electroweak-scale.md) · [附卷汤川与 CKM](https://github.com/the-omega-institute/trureturing-books/blob/main/books/omega-unification/zh/ch08-flavor-hierarchy-and-ckm.md)

## 1. 实际结构群与弱中心

记整数超荷 \(q=6Y\)，下文表示的下标均为 \(q\)。标准模型的矩阵群由
\[
(g_C,g_W,z)\longmapsto (z^{-2}g_C,z^3g_W)
\]
从 \(SU(3)_C\times SU(2)_L\times U(1)_q\) 满射得到。核由 \((\omega_3 I_3,-I_2,e^{i\pi/3})\) 生成。因此色三重度 \(t\)、弱中心奇偶 \(p\) 与超荷 \(q\) 必须满足 \(2t+3p+q=0\bmod6\)。标准基本块为 \(V=(3,1)_{-2}\)、\(W=(1,2)_3\)，而 \(H=W\) 作为 \(G_6\) 表示确实下降。超荷平坦角色由原短线读出，记为 \(\mathcal H\)，在标记环面上其周数一形式是 \((x-y)(e^3-e^4)\)。这个拉回给物质线张量上 \(\mathcal H^q\)，同时保留标准模型与味群在纤维上的交换作用。 [短线超荷拉回及 \(G_6\) 表示表](ch39-hypercharge-from-native-short-flavor-line.md#商群表示与实际三重核)

源味联络在 \(E'=L_u\oplus L_v\oplus L_w\oplus M\oplus M^*\) 上有平坦行列式，完整味联络空间为 \(SU(5)_F\)。除统一的 \(-2\pi i\)，其曲率依次为 \(u,v,w,u,-u\)。同曲率的 \(L_u,M\) 相差 \(\kappa=(1/6)e^3+(1/3)e^4\)，沿 \(E_3\) 的相对和乐为六阶，故平行酉自同构恰为 \(T_F=S(U(1)^5)\)。把轻谱当成四维动力系统时，完整连续 \(T_F\) 还有已知的混合反常 \(SU(2)^2T_F=12f_w\)，这里 \(f_w\) 是 \(L_w\) 的味角色。平行群和经典表示判据在检验四维规范化之前已经确定。 [源模型的经典作用](ch39-three-chiral-vectorlike-resonance-extension.md#经典作用与适用范围) · [平行稳定子、混合反常和有限余群](ch39-rank-five-baryon-flavor-anomaly.md)

可直接核对全物质表排除了额外的标准模型与味中心对角商。设覆盖群中的纯色、弱中心相位为 \(\omega_3^a,(-1)^b\)，超荷相位为 \(z\)，味线上相位为 \(f\)。要求在全部场上平凡，比较味符号及色弱表示均相同的 \(u^c,d^c\) 得 \(z^6=1\)。再由 \(e^c\) 得 \(f=1\)，对全五线逐一成立。若只用轻谱，同一比较给 \(f_w=1\)。剩下的标准模型核恰是上面的 \(\mu_6\)，由 \(d^c,L\) 依次固定 \(a,b\)。对完整物质表，任意核元素的色、弱和味因子均须为标量，因为作用在不可约外张量积上为恒等迫使各因子为标量。特别地 \(k_W=(I_3,-I_2)\in G_6\) 是非恒等中心元，在 \(H\) 上作用为 \(-1\)。 [源手征场的味符号与中心核](ch39-rank-five-baryon-flavor-anomaly.md#2-平行群由曲率和完整和乐共同决定)

## 2. 原联络的全空间障碍

任意主丛联络的差是伴随值一形式。对原几何的内部一形式，四维 \(G_6\) 作用在规范纤维上，内部余切指标是 \(G_6\) 单态。背景在所有相位上保持外部 \(G_6\)，因为标准模型背景和乐在其中心。于是复化纤维表示为
\[
\mathfrak g_{\mathbb C}=(8,1)_0\oplus(1,3)_0\oplus(1,1)_0
 \oplus (1,1)_0^{\oplus24}.
\]
最后 24 维来自味伴随。在 \(T_F\) 下又分为四维对角方向与 20 条有序 \(\operatorname{Hom}(L_j,L_i)=L_iL_j^*\)，后者角色为 \(f_i-f_j\)。所以即使允许味丛的全部非分裂变分，这 20 条也全部弱偶、超荷零。假如只允许随味变分导出的短线超荷联络，则切空间进一步受限，仍满足同一个中心约束。

\(k_W\) 在完整伴随纤维上作用为恒等。因此它在截面空间、任一协变的谱投影和规范约化的线性商上也作用为恒等。没有带 \(k_W=-1\) 的 \(H\) 或 \(H^*\) 子表示。把乘积群除以有限中心子群会保持这一伴随作用，因为仍可在覆盖群上检验。凡 \(H\) 可下降的这种商，其拉回仍有弱中心奇性。只允许原联络及其协变张量时，同一论证也适用于其张量积和仅从这些张量形成的算符。本结论同时适用于全部环面相位、全部自旋结构和每个内部模式，因而无需逐枚采样零点。另加带弱中心奇性的物质、复合算符或新连接方向时，应使用其实际表示重新判断。

## 3. 最小酉嵌入及新增方向

设 \(K\hookrightarrow U(n)\) 忠实，定义表示为 \(\mathcal V\)。复化伴随是 \(\operatorname{End}\mathcal V\)，其候选双重态来自不可约块之间的 \(\operatorname{Hom}\)。色单态要求两块的色表示同构。由 \(SU(2)\) Clebsch–Gordan 规则，维数为 \(a,b\) 的两个弱不可约之间恰在 \(|a-b|=1\) 时含一个双重态。整数超荷是两块超荷之差。若 \(K\) 还含交换的味群而双重态味中性，两块须取相同味表示。

**保留 \(G_6\)。** \(n\le5\) 时，共同带色与弱的不可约块维数至少为 \(3\cdot2=6\)。分别承载色与弱时，\(n=5\) 及以下只可能有 \(3+2\)，色块也可以取反三重。色单态块均来自对角的 \(\operatorname{End}\)，唯一有弱作用的 \(\operatorname{End}(\mathbf2)=\mathbf1\oplus\mathbf3\)。因此 \(n\ge6\)。取
\[
\mathcal V=V\oplus W\oplus\mathbf1,\qquad
(C,B)\longmapsto \operatorname{diag}(C,B,1)\in SU(6).
\]
它在 \(\operatorname{Hom}(\mathbf1,W)\) 和反向块给一对 \(H,H^*\)。紧实反厄米条件把两块联系成一个复双重态，即四个实方向。仅嵌入标准 \(3+2\) 的 \(SU(5)\) 时，新增的非对角方向是 \((3,2)_{-5}\oplus(\bar3,2)_5\)，色单态双重态仍为零。全 \(SU(6)\) 在标准 \(SU(5)\) 之外的非对角块还含 \((3,1)_{-2}\) 及其共轭，并增加一个实对角方向。在这个固定块嵌入内，也可只用 \(S(U(3)_C\times U(3)_{W,\mathbf1})\subset SU(6)\)。原 \(G_6\) 与 \(W\)-单态块生成这个 17 维连通群的李代数。矩阵单位满足 \([E_{i6},E_{6j}]=E_{ij}-\delta_{ij}E_{66}\)，其中 \(i,j\) 是两个弱位置，因而闭包须有一个相对对角方向，且这一闭包无需有色非对角块。

**保留 \(G_6\times T_F\)。** \(Y\) 与四个味圆提供五维中心环面。设 \(\mathcal V\) 在色、弱半单群下各不可约的维数及重数为 \(d_j,m_j\)。中心化子的秩是 \(\sum_j m_j=n-\sum_j(d_j-1)m_j\)。忠实色与弱至少占去三个秩单位。若 \(n\le8\)，两边须取等，唯一半单分块为 \(3+2+1+1+1\)，色块可取反三重。味中性 \(H\) 要求三个单态之一与弱块有同一 \(T_F\) 字符。在三个单态字符的共同核内，至少有一个正维环面，且它在弱块也平凡。该环面上总有非恒等 \(t\) 使色块的味相位是一个三次单位根，因字符到 \(U(1)\) 要么平凡，要么满射。可用 \(SU(3)_C\) 的中心抵消它，违背忠实性。达到 \(n=9\) 时取
\[
V\oplus(W\otimes f_1)\oplus f_1\oplus f_2\oplus f_3\oplus f_4 ,
\]
其中四个 \(f_i\) 是 \(T_F\) 的独立坐标，单态无超荷。四条单态测定全部味元素，\(V,W\) 再测定 \(G_6\)。弱块与 \(f_1\) 单态之间给味中性 \(H\)。这个表示只要求保留平行味环面。

**保留 \(G_6\times SU(5)_F\)。** 非平凡 \(SU(5)\) 不可约表示维数至少为 5，由 Weyl 维数公式的基本最高权及单调性得到。若 \(n\le10\)，任何同时带味与色的不可约块至少 15 维。任何同时带味与弱的块至少 10 维，因而耗尽空间并无色。于是非平凡味块对色弱平凡，且占去至少 5 维。最多剩 5 维能承载色弱及味中性双重态，和第一项的下界矛盾。以 \(V\oplus W\oplus\mathbf1\oplus\mathbf5_F\) 即达 \(11\)，并落在 \(SU(11)\)。原味丛可放在最后五维，原标准模型连接放在前五维，再添一条带平凡联络的线。这给出 \(H\) 的纤维表示，以及显式的候选关联丛。以上最小维数以指定紧群的忠实酉表示为前提，双重态取自该酉群的伴随。

### 扩群后的平坦和乐仍约束希格斯模式

在 \(V,W,\mathbf1\) 三块分别保留原标准模型联络和上述平凡线时，\(H\) 块是 \(W=\mathcal H^3\otimes\mathbb C^2\)，其相对和乐周数为 \((0,0,3(x-y),-3(x-y))\)。故平行 \(H\) 存在的充要条件是 \(3(x-y)\in\mathbb Z\)。若该块取标准最小 Yang–Mills 二次算子，在平坦四环面上曲率交换项为零，横向内部模式的最小质量平方是
\[
\frac{m_{\min}^2}{M_{\rm KK}^2}
=\min_{n\in\mathbb Z^4}\left[\|n+a\|^2+\left(\sum_{\mu=1}^4(n_\mu+a_\mu)\right)^2\right]
=2\,\operatorname{dist}(3(x-y),\mathbb Z)^2,
\qquad a=(0,0,3(x-y),-3(x-y)).
\]
第一式用原 \(G_0^{-1}=I+J\) 与同一 KK 单位。欧氏平方给下界，令 \(n_1=n_2=0\)、\(n_3=-n_4\) 且选最邻近整数取等。原闭盒中 \(3(x-y)\in[1/2-6\cdot10^{-15},1/2+6\cdot10^{-15}]\)，因此该最小耦合块的树级质量约为 \(M_{\rm KK}/\sqrt2\)。消掉这个相对和乐需要指定单态线的额外平坦数据，例如在 \(U(11)\) 版令其连接与 \(\mathcal H^3\) 相同。若坚持行列式平凡，还须补偿这条线的行列式连接。换用别的二次作用或另一种真空时，质量谱须重算。一个带正确弱荷的伴随块仅给出了场内容。轻模、势、动能归一化、阈值重算和电弱真空都还需方程。 [原紧致化度量及短线角色](ch39-hypercharge-from-native-short-flavor-line.md) · [原共振盒及共同标尺](ch39-three-chiral-vectorlike-resonance-extension.md#完整塔的有理相位盒)

## 4. 三个手征波函数与汤川交织

用全左手记号，\(Q,L\) 走味基本，\(u^c,d^c,e^c,N^c\) 走味对偶，\(N^c\) 可选。\(w=-u-v\) 的 Pfaffian 为 3，\(-w\) 相同。源磁 Dirac 估计给每个表示在第三线的核 \((3,0)\)。每个真实正高度及全部 16 种自旋结构上，其余四线的核为零。短线整周条件的有理矩阵特征值为 \(\pm\epsilon,\ \pm\epsilon+2q\)，均非零，整周将迫使两钟角同为有理。长线的零格保留无理钟坐标。原相位盒中心本身是有理相位，新增的两个 \(L\) 模在此可变成成对零模，净指标不变。在实际高度上它们是正质量的矢量型 Dirac 模，和 \(L_w\) 的三手征波函数具有不同的味角色。 [原超荷与奇偶核计算](ch39-hypercharge-from-native-short-flavor-line.md) · [两条新增线的手征配对](ch39-three-chiral-vectorlike-resonance-extension.md#线共轭和原三代) · [轻谱味角色](ch39-rank-five-baryon-flavor-anomaly.md#3-零模电荷与全部四维局域反常)

三代标签来自每个 SM 表示的三维零模重数空间，\(T_F\) 在整个重数空间上按同一标量 \(f_w\) 或 \(f_w^{-1}\) 作用。对于四个普通通道，\(QHu^c,\ QH^*d^c,\ LH^*e^c,\ LHN^c\)，色及弱的单态收缩各唯一，\(q\) 合计为零，两个费米子味角色相消。这里 \(H^*\) 用 \(SU(2)\) 不变张量识别为共轭双重态。于是若额外给定一个味中性 \(H\)，只施加 \(G_6\times T_F\) 时，每个允许通道的耦合张量空间恰为 \(M_3(\mathbb C)\)，复维 9。若 \(H\) 在保存的味群上有非平凡字符，四个轻—轻通道的直接三线性耦合均为零，直至有额外带补偿角色的数据或味对称破缺。尤其 \(f_w\) 角色本身没有选择代际矩阵的能力。四维有效层可独立指定各矩阵以给出质量与 CKM。Dirac 中微子也可这样指定其奇异值和 PMNS，若改用 Majorana 机制还须给出相应不变质量算符与选择定则。

若把 \(H\) 放入酉扩展的伴随，还须把它放入实际费米子表示的耦合通道。原费米子是 \(G_6\) 表示与 \(\mathbf5_F,\bar{\mathbf5}_F\) 的外张量积。举例，若把 \(Q,u^c\) 同放进标准块的 \(\bigwedge^2\mathbf5\subset\bigwedge^2\mathbf6\)，\(W\)-单态生成元每次都改写一个单态槽，占据数改变一，所以它在 \(\bigwedge^2\mathbf5\) 内的压缩为零。这个赋值还把 \(Q,u^c\) 原先相反的味符号并入同一个张量因子，须另行处理。反过来，在粒子记号下，可把 \(Q,L,u_R,d_R,e_R,\nu_R\) 组成直和并统一张量 \(\mathbf5_F\)。在这一直和的酉代数中，取从右手到左手的四个块分别为 \(\widetilde H,H,H,\widetilde H\) 乘相应色恒等和弱收缩，通道次序为 \(u,d,e,\nu\)，反向取负伴随。它们共享一个实 \(H\) 表示，\(\widetilde H=i\sigma_2 H^*\) 的星号此处指逐分量复共轭。这是纤维级存在例，在完整酉群中闭合，给出了加入同一双重态作用到四个费米子块所需的数据。四个块在实际内部算子上的投影须另算。具体地，如果所选两个内部模式都在同一 \(P_+\) 手征块，又只插入一次内部 Clifford 一形式，则 \(P_+\gamma^aP_+=0\)。是否为这种投影由扩大后的旋量表示和顶角决定。

### 原磁平移下的混合障碍

对固定连续联络的平移 \(t\)，磁线提升的条件是 \(\iota_t u,\iota_t v,\iota_t w\) 皆整。三个线性条件的堆叠行格由 \(e^1,e^2,e^3-e^4,3e^4\) 生成。加入 \(u,-u\) 不增加约束，短线的相对平坦角色与 SM 的平坦角色也不改变内缩条件。因此共用提升的底平移仍为 \(K_{\rm all}=\langle t_0\rangle\simeq\mathbb Z_3\)，\(t_0=(0,0,1,1)/3\)。沿 \(L_w\) 还可单独提升 \(t_1=(1,-1,1,0)/3\)，且 \(w(t_0,t_1)=1/3\)。这两个提升的有限 Heisenberg 关系给 \(t_0\) 的三个互异本征值，至一个公共相位为 \(1,\omega_3,\omega_3^2\)。这个关系也适用于对偶，非平凡字符次序逆转。 [原三线的行格、提升及三单重字符](ch39-native-three-mode-magnetic-translation-yukawa.md)

令 \(A_Q\) 为左手夸克上的共同提升，\(A_f\) 为右手提升。对每个只带一个平移字符 \(\rho_f\) 的希格斯通道，协变性要求 \(A_QY_fA_f^\dagger=\rho_fY_f\)。因此 \(A_Q\) 与 \(Y_fY_f^\dagger\) 交换，且 \(Y_uY_u^\dagger,Y_dY_d^\dagger\) 在同一个三单重本征基中都对角。保持通常的同一左手弱流，非简并时 CKM 只能为带相位的置换，所有 Jarlskog 不变量为零。在提升与希格斯的立方相位相容时，一个字符恰允许三个矩阵元，仍可给出互异奇异值。在可独立指定各允许系数的代数模型中，三个相容字符的支撑恰好分割九个槽，可恢复任意三代矩阵。两个不同字符进入同一质量矩阵即可打破对齐，既有有限见证给出 \(\operatorname{tr}([Y_uY_u^\dagger,Y_dY_d^\dagger]^3)=5760i\)。若采用有限格点、其他背景、其他弱流或多字符凝聚，须按其实际平移与轻空间复查这项条件结论。 [单字符证明](ch39-native-three-mode-magnetic-translation-yukawa.md#4-单个希格斯字符的汤川质量平方) · [两字符非零 CP 见证](ch39-native-three-mode-magnetic-translation-yukawa.md#5-作用真空与一个可复算的破缺例)

## 5. 新结果、复算和原问题的范围

公开工作已给出短线超荷拉回、全正谱一圈交汇、平行稳定子、轻谱反常及原三线的磁平移选择定则。这里新增对整个秩五伴随空间的弱中心障碍、三类忠实酉嵌入的最小维数、固定最小电弱扩块的精确和乐质量公式，以及把原磁平移选择定则应用到这五条线。原交点使用未破缺 SM 的一圈跑动系数和外部低能输入，且逐处方选择共同标尺。c93ba236 的单塔类空排除采用不同的阈值核。把该类空核用于扩展塔的另一个证书也仍固定边界与紫外归一化。上述表示结论没有决定新动力学的质量、四次耦合、实际汤川重叠或质子寿命。非微扰格点三代唯一性及引力连续极限也未由此获得。按原书同一主联络、无事后拟合的标准，四问均开放。 [原秩五交点](ch39-three-chiral-vectorlike-resonance-extension.md) · [单塔类空排除](ch39-spacelike-vacuum-polarization-dirac-thresholds.md) · [扩展塔类空交点与共同边界](ch39-spacelike-rank-five-relative-crossing.md)

在本目录运行下列命令。新脚本只用 Python 标准库，核对七个源文件的字节摘要，读取原脚本的场表，并用整数和有理数检查商群核、通量与扭转、邻接弱维数枚举、磁平移及和乐质量见证。源交点脚本和源磁平移脚本也已实际重放。源交点脚本以 192 位 Arb 得到 \(5.001786321893156\ldots\times10^{13}\,\mathrm{GeV}\) 的中心能量，源磁平移脚本给出两字符见证的交换子立方迹虚部 \(5760\)。 [本项复算](ch39-rank-five-higgs-adjoint-representation.py) · [原交点复算](ch39-three-chiral-vectorlike-resonance-extension.py) · [磁平移复算](ch39-native-three-mode-magnetic-translation-yukawa.py)

~~~sh
python3 -B ch39-rank-five-higgs-adjoint-representation.py
~~~
