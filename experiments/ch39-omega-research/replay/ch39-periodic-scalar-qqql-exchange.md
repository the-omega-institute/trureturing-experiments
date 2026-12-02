# 同一零角规范交点上的两种标量交换作用

在公开 \(15f70e\) 的普通周期标量模型中，固定同一个光滑自对偶荷三味联络 \(A\)、自旋 \(0011\)、Wilson 角 \(b=0\)、1 TeV 输入与全部体质量。九份周期复标量 \(10\oplus\overline5\) 各重 \(M=10^9\,\mathrm{GeV}\)，另有八份周期弱双重态，其共同质量是 \((13673.79465,13673.79467)\,\mathrm{GeV}\) 内的同一个调谐根。下文两作用共享完整二次谱及未破缺高斯一圈读数。它们在 \(\mu=5.001786321893156\ldots\times10^{13}\,\mathrm{GeV}\) 有同一个规范交点，公共逆耦合在 \((28.60931,28.60932)\)。同一 \(A\) 上，整四维 Wilson 环面的高斯相对势满足 \((V_A(b)-V_A(0))/M_{\rm KK}^4>0.0040929|b|^2\)（\(b\ne0\)，\(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)）。这对作用的树级 \(QQQL\) 系数可分别为零和非零。 [原交点证书][fixed] · [书稿 #5520][book] · [原费米子相对势][fermion]

## 同一个二次型与显式单代见证

三代左外尔 \(Q_r\sim(\mathbf3,\mathbf2,1/6)\)、\(L_t\sim(\mathbf1,\mathbf2,-1/2)\)。每个重完整家族都有一个 \(S_{I,a}=D_{I,a}\sim(\overline{\mathbf3},\mathbf1,1/3)\)，\(I=1,\ldots,9\)。取 \(\epsilon_{012}=\epsilon_{01}=1\)，色、弱与左 Lorentz 自旋指标分别写成 \(a,b,c\)、\(i,j,k,l\)、\(\alpha,\beta,\gamma,\delta\)。定义 Grassmann 偶的双线性电流
\[
 A_{rs,a}=\epsilon_{abc}\epsilon_{ij}\epsilon_{\alpha\beta}
 Q_r^{bi\alpha}Q_s^{cj\beta},\qquad
 B^a_{rt}=\epsilon_{kl}\epsilon_{\gamma\delta} Q_r^{ak\gamma}L_t^{l\delta}.
\]
颜色与弱张量各反对称，交换两只 \(Q\) 时，Lorentz 张量与 Grassmann 交换的两个负号也相消，故 \(A_{rs}=A_{sr}\)。\(A\) 带 \(Y=+1/3\)，\(B\) 带 \(Y=-1/3\)。两种三线性项均允许，且可下降到 \(G_6\)。在 \(q=6Y\) 归一化下，中心生成元在颜色中心荷 \(t_c\)、弱奇偶性 \(w\) 的表示上的相位指数为 \((2t_c+3w+q)/6\)，对 \(Q,L,S\) 都是整数。

取一代，\(A_a B^a\) 是
\[
 \mathcal O=\epsilon_{abc}\epsilon_{ij}\epsilon_{kl}
 \epsilon_{\alpha\beta}\epsilon_{\gamma\delta}
 Q^{ai\alpha}Q^{bj\beta}Q^{ck\gamma}L^{l\delta}.
\]
固定颜色顺序，\(Q^{0,0,0}Q^{1,1,1}Q^{2,0,0}L^{1,1}\) 的系数为 \(+4\)。第一对必须包含颜色 1 及颜色 0 或 2，且两种次序都可取。四项中弱与旋量的符号相同，颜色符号与 Grassmann 重排符号相消。复算逐项展开，得到旧证书的 36 个非零单项，并核对这个 \(uud\,e\) 分量。此算符的荷为 \((B,L)=(1,1)\)。 [旧同代复算][grassmann] · [标准模型有效算符与味对称性][smeft]

以平行选取的味张量 \(F_{rs}=F_{sr}\)、\(G_{rt}\) 构成 \(A=\sum F_{rs}A_{rs}\)、\(B=\sum G_{rt}B_{rt}\)，即各份 \(D\) 共用同一个 \(QQ\) 张量和同一个 \(QL\) 张量。四维匹配可取 \(F_{11}=G_{11}=1\)，其余为零。这里的四维味指标来自三维轻模空间，张量作为两作用所共有的匹配输入。采用欧氏作用的源项约定
\[
 \mathcal L_S=S^\dagger K S-(S^\dagger J+J^\dagger S),\qquad
 J_I=\lambda_I A+\overline{\kappa_I}B^\dagger,\qquad K=p^2 I+M^2_{\!D}.
\]
这对应 \(\lambda_I S_I^\dagger A+\kappa_I S_I B+\mathrm{h.c.}\) 的两个顶角，整体源项负号是约定。配方给出 \(-J^\dagger K^{-1}J\)，故以 \(\mathcal L_{\rm eff}\supset -C(p^2)AB+\mathrm{h.c.}\) 定义 \(C\) 时，令 \(U_I=\overline{\kappa_I}\)、\(V_I=\lambda_I\)，就有
\[
 C(0)=U^\dagger(M^2_{\!D})^{-1}V,\qquad
 C(p^2)=U^\dagger(p^2 I+M^2_{\!D})^{-1}V .
\]
\(M^2_{\!D}\) 是正 Hermitian 平方质量矩阵，\(p^2\ge0\) 为该交换道的欧氏动量平方。对角单份给出 \(\lambda_I\kappa_I/M^2\)，而 \(U^\dagger\) 中的共轭把 \(\overline{\kappa_I}\) 恢复成 \(\kappa_I\)。

在作用 A 中取 \(\lambda=e_1,\kappa=0\)，在作用 B 中取 \(\lambda=\kappa=e_1\)，耦合按已归一的四维零模定义。最低标量层的 \(C(0)\) 分别为 \(0\) 和 \(10^{-18}\,\mathrm{GeV}^{-2}\)。当轻费米背景与标量凝聚都为零时，两个三线性项的全部二阶变分都消失，包括混合变分。这在计算阈值所用的外部规范零模背景和计算相对势所用的整个 Wilson 环面上逐点成立。含两枚三线性顶角且无外部物质腿的首批真空图有三条内物质线，属于两圈。相互作用修正后的极点、阈值、势能与实际寿命需要另外计算。共同热核插值的纯规范两圈计算已在原质量下排除交点，本文保留原高斯一圈处方。 [固定质量的两圈检验][two-loop]

## 各平方质量上的正交与全塔

把不同平方质量记为 \(\eta>0\)，其正交投影记为 \(\Pi_\eta\)。若 \(z=p^2\)，则 \(C(z)=\sum_\eta a_\eta/(z+\eta)\)，其中 \(a_\eta=U^\dagger\Pi_\eta V\)。所有 \(a_\eta=0\) 当然给 \(C(z)\equiv0\)。反向，对有限矩阵，用 \(\prod_\eta(z+\eta)\) 清分母。若 \(C\) 在 \(z\ge0\) 恒零，所得多项式恒零。在 \(z=-\eta\) 取值后只剩 \(a_\eta\prod_{\nu\ne\eta}(\nu-\eta)\)，故 \(a_\eta=0\)。若有 \(r\) 个不同平方质量，则 \(r\) 个互异非负动量的精确零值已足够，因为清分母后的次数至多 \(r-1\)。

最小反例取两份平方质量 \(M^2,4M^2\)，\(U=(1,1)^{\mathsf T}\)、\(V=(1,-4)^{\mathsf T}\)。设 \(x=p^2/M^2\)，则
\[
 M^2 C(p^2)=\frac{1}{x+1}-\frac{4}{x+4}=\frac{-3x}{(x+1)(x+4)}.
\]
零动量相消，\(p^2=M^2\) 时为 \(-3/10\)。在任意指定 \(x=x_0\ge0\)，取两个留数 \(x_0+1,-(x_0+4)\) 就能将唯一零点移到 \(x_0\)。它用来检验相消判据。固定的 \(15f70e\) 九份最低层均同质量，因而只有一个投影 \(I_9\)。对每个固定非零 \(U\)，全动量零系数恰要求 \(V\in U^\perp\simeq\mathbb C^8\)，例如 \(U=(1,i,0,\ldots)\)、\(V=(1,-i,0,\ldots)\)。允许多个味张量时，两个电流的所有耦合列分别张成子空间，零交换要求这两个子空间在每一平方质量投影后相互正交。对九重简并层，如果 \(QL\) 列空间的秩为 \(r_U\)，每个 \(QQ\) 列有 \(9-r_U\) 个复线性自由度，两个秩之和至多 9。

保留 \(D\) 的完整周期塔时，平方质量是 \(M^2+M_{\rm KK}^2[|n|^2+(\sum_i n_i)^2]\)，对每个 \(n\in\mathbb Z^4\) 各有九份。对平滑内部顶角剖面，模式耦合列 \(U_n,V_n\) 平方可和。按不同平方质量分组，\(\sum_\eta|a_\eta|\le\lVert U\rVert_2\lVert V\rVert_2\)。级数在避开离散负极点的复域上局部一致收敛，故恒等定理与逐极点取留数仍给同一充要条件。一个平方质量内的简并动量应先合计。若内部剖面在九份间共用，\(U_n=u_nU\)、\(V_n=v_nV\)，同一九维正交消去整个塔。只在 \(p^2=0\) 令不同质量层的贡献相加为零一般只给一个条件。

普通周期边界允许一个明确的局域内部配对。\(b=0\) 时 \(Q,L\) 的共同符号线 \(F_\sigma\) 满足 \(F_\sigma^{\otimes2}\simeq 1\)，故两枚费米内部模式的双线性是周期的。用 \(SU(2)\) 平行交替式识别味对偶。内部同手征旋量与基本味表示各有平行四元数结构，二者与符号线的实结构相乘给平方为 \(+1\) 的反酉 \(J_{\rm int}\)。选择两手征上的相位使 Clifford 乘法交织这些结构，则 Dirac 核保有实结构。用积联络下的平行对称双线性 \(\langle J_{\rm int}\cdot,\cdot\rangle\)（内积第一槽反线性）构造局域味顶角。在两电流取同一 \(J_{\rm int}\)-实归一零模 \(\psi\) 的分量，内部剖面为 \(f=|\psi|^2\)，故其周期常模重叠非零。两作用可取同一剖面；将两套零模耦合按常模重叠归一后，作用 B 在所示分量中的全塔 \(C(0)\) 至少是 \(10^{-18}\,\mathrm{GeV}^{-2}\)，因为每层贡献比例为 \(|f_n|^2\) 除以正质量平方。这里指定了积几何上的允许顶角。由原主作用导出顶角及其强度仍需额外输入。 [原五塔的光滑三模与味对偶][towers]

## 五循环、重子选择律与算术边界

- 原 \(C_5\) 等变性属于底环面及味联络。\(b=0\) 时完整费米 Dirac 塔仍取 \(0011\)。五步上的自旋符号指数是 \((0,0,1,1,0)\bmod2\)，循环轨道长五，且荷三不可约味丛没有非平凡平坦自扭曲。因此原旋转没有提升为该固定背景完整 Dirac 作用的对称。若另有精确 \(C_5\) 作用于四维味空间，\(S\) 权为 \(s\)，则两顶角分别要求 \(q_r+q_{r'}=s\)、\(q_j+\ell_t=-s\bmod5\)。若同一代 \(Q,L\) 各有权 \(q_1,\ell_1\)，则同时非零要求 \(s=2q_1\)、\(3q_1+\ell_1=0\bmod5\)。纯几何旋转下周期标量的常模权 \(s=0\)，此时同代两顶角要求 \(q_1=\ell_1=0\)。这些只是字符筛选，实际重叠还须核对。另指定复制空间作用时用其各个权，分解后仍逐质量检验投影。 [固定自旋的提升障碍][lift] · [旧轻味字符模型][characters]
- \(G_6\) 的李代数维数为 \(8+3+1=12\)。\(10\oplus\overline5\) 在这里记载物质表示，九份新增场的自旋都为零。通常 \(SU(5)\) 破缺中来自伴随补空间的 \(X,Y\) 规范矢量没有对应的规范自由度。上述树图只用 \((\bar{\mathbf3},\mathbf1,1/3)\) 标量。 [书稿原规范代数][roadmap]
- 若完整量子作用及真空有独立、无反常的重子三重性，在轻规范单态上其荷可写成 \(-B\bmod3\)（例如来自 \(2Y-B\)）。它禁止所有 \(|\Delta B|=1,2\)，含 \(QQQL\)。在 \(Q,L\) 权 \(0,-1\bmod3\) 的写法中，\(\lambda\) 要求 \(S\) 权为 0，\(\kappa\) 要求权为 1，因此保持对称的质量矩阵不连接两扇区。旧 \(X=3B+L\) 的 \(\mathbb Z_3\) 残余在轻色单态上读 \(L\bmod3\)，也禁止 \(QQQL\)，却容许 \((\Delta B,\Delta L)=(1,3)\) 方向。旧实现的反常消去、额外轻态与单态凝聚是另外的输入。单一树级核消失以及任一对称性选择律都只约束各自覆盖的过程，这里没有寿命计算。 [独立重子三重性][triality] · [旧离散剩余][remnant] · [旧同代三轻子见证][family]
- 《Omega 数学》所引的冻结经典 RH 为实际零点在临界线上的算术输入。原盒计数给固定物理尺度的近零角采样及 \(O((\log T)^{-2})\) 规范极差和相对角能误差。真实零点精确命中 \(b=0\) 仍需独立算术输入。临界线与盒计数都没有给出 \(\lambda,\kappa\) 或投影正交。本文交换结论为书面推导和精确复算。 [Omega 数学第十五章][omega] · [RH 冻结记录][rh] · [固定尺度盒计数][boxes]

## 与旧实验的关系及复算

旧闭合色三重态实验随质量多项式改变不可见色标量质量。旧三个留数实验已在附加重矢量模型中区分静态相消和全动量零点。旧同代选择律已给出 Grassmann 分量与三轻子通道。本次把两个作用放在 **同一个 \(15f70e\) 零角、全标量谱与高斯一圈规范交点** 上比较，连质量都固定，改变的是顶角及简并质量空间中的正交。长期统一问题仍缺少从同一主作用导出这组谱、匹配参数及独立重子选择律或受控的全阶交换系数。 [旧色标量谱歧义][closed] · [旧重矢量留数][vectors] · [旧同代选择律][family]

在复算目录用 Python 3 和 python-flint 执行。复用固定 SHA-256 的原交点程序，并以有理数检验两质量反例、九重简并相消、中心荷及五循环字符。

~~~sh
python3 -B ch39-periodic-scalar-qqql-exchange.py
python3 -B -O ch39-periodic-scalar-qqql-exchange.py
~~~

[fixed]: https://github.com/the-omega-institute/trureturing-experiments/blob/15f70e86ae103e96d56d6bdad12117ef0ee4d50b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-zero-wilson-crossing.md
[book]: https://github.com/the-omega-institute/trureturing-books/pull/5520
[fermion]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[grassmann]: ch39-baryon-triality-operator-floor.py
[smeft]: https://arxiv.org/abs/1405.0486
[towers]: ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md#3-有限物理窗的热迹
[lift]: ch39-cyclic-lift-of-full-twisted-fermion-bundles.md
[characters]: ch39-cyclic-three-characters-proton-operators.md
[roadmap]: https://github.com/the-omega-institute/trureturing-books/blob/268bda810e83a7ebea8c4aecd516c4a473396364/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md
[triality]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-unification/zh/ch09-proton-stability-and-baryon-triality.md
[remnant]: ch39-flavor-remnant-proton-selection.md
[family]: ch39-first-family-proton-selection.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[boxes]: ch39-rh-reciprocal-log-dyadic-phase-boxes-fixed-scale.md
[closed]: ch39-closed-triplet-exchange-ambiguity.py
[vectors]: ch39-proton-three-residues.py
[two-loop]: ch39-periodic-scalars-two-loop-flow.md
