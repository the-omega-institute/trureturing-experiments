# 五步循环对称下约化 Serre 对的最小正荷

在带原五步循环 \(R\) 的标记环面上，给定五芒星主极化 \(f\) 和相容于 \(G_0\) 的反向复结构。令 \(L\) 为 \(c_1(L)=f\) 的唯一 \(R\)-不变对称 theta 线丛。考虑秩二的局部自由 Serre 对 \((E,[s])\)，满足 \(\det E\simeq\mathcal O_A\)，且 \(s\in H^0(A,E\otimes L)\) 的零概形 \(Z\) 是有限约化的。要求 \(E\) 有覆盖 \(R\) 的 \(C_5\) 线性化，且 \([s]\) 在相应的射影作用下不变。令 \(k=\int_A c_2(E)\)，按复取向积分。**这类对的最小正荷是 \(k=3\)**。下界包括所有容许的约化 \(Z\)，上界在实际 \(G_0\) 对应的 Kähler 类上由稳定对实现。

固定源文提供 \(G_0\)、原标记和物理取向。其秩五共振与类空阈值分别依赖所选谱和匹配条件。下面的秩二命题另取五芒星主极化，Yang–Mills 比较采用普通基本表示迹动能。[秩五共振源文 \(b4268aef\)](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [同版源复算](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py) · [类空阈值源文 \(c93ba236\)](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-spacelike-vacuum-polarization-dirac-thresholds.md)

## 原格、主极化与固定点

在 \(\mathbb R^5\) 的和零超平面内取 \(v_i\) 为五个坐标单位向量的正交投影，标记格基取 \(v_1,\dots,v_4\)，有 \(v_5=-\sum_{i=1}^4v_i\)。\(R\) 将 \(v_i\) 循环移到 \(v_{i+1}\)。格基的 Gram 为 \(G_0=I-\mathbf 1\mathbf 1^{\mathsf T}/5\)，物理取向为 \(e^{1234}\)。令 \(f(v_i,v_{i+2})=1\)（下标模五）、相邻项为零，并由反对称延拓。其六个独立系数按 \(12,13,14,23,24,34\) 为 \((0,1,-1,0,1,0)\)。Pfaffian 为 \(-1\)，所以在反向取向上 \(f^2=2\)，交错整格幺模。

设 \(f(v,w)=g(Tv,w)\)。在上述和零超平面上 \(T=R^2-R^{-2}\)，令 \(I=T(-T^2)^{-1/2}\)、\(\omega(v,w)=g(Iv,w)\)。\(I\) 恒定且与 \(R\) 交换，\(f(v,Iv)>0\) 对一切非零 \(v\) 成立。因此 \(A=(\mathbb R^4/\mathbb Z^4,I)\) 是阿贝尔曲面，\(f\) 是主 Riemann 形式，复取向与物理取向相反。记 \(\zeta=e^{2\pi i/5}\)。在 \(R\) 的第 \(j\) 个复特征线上，\(T\) 的特征值是 \(2i\sin(4\pi j/5)\)。取 \(I=+i\) 的两条线给出 \(T^{1,0}A\) 的权 \(1,3\)。本文采用作用于截面的约定 \((R\cdot s)(x)=R_{\mathrm{fib}}s(R^{-1}x)\)，所以典范线 \(K_A\) 的常截面权为 \(-1-3=1\bmod 5\)。

\(R\) 的格特征多项式为 \(\Phi_5\)，\(\det(R-1)=5\)。固定点群因此是 \(\mathbb Z/5\)，可取 \(u=(4,3,2,1)/5\bmod\mathbb Z^4\) 为生成元。对于每个 \(R^j\ne 1\)，在 \(A[2]\) 及对偶二阶挠群上仅零点固定。主极化的对称提升形成对偶二阶挠群的仿射挠子，\(R-1\) 的线性部分可逆，故恰有一个不变同构类 \(L\)。任一 \(R\) 提升的五次方为标量，取五次根即可归一为五阶线性化。\(h^0(L)=1\)，其唯一有效除子 \(\Theta\) 兼具 \(R\) 与反演对称。

曲面 \(A\) 是单阿贝尔曲面。若非单，Poincaré 完全可约性将其同源分解成两个椭圆曲线。两因子不同源时，自同态有理代数是两个 \(\mathbb Q\) 或虚二次域的直积，其中各因子均无非平凡五次单位根。两因子同源时，代数是 \(M_2(F)\)，\(F\) 为 \(\mathbb Q\) 或虚二次域。\(\Phi_5\) 在 \(F\) 上仍不可约，因为 \(\mathbb Q(\zeta)\) 唯一的二次子域是实域。二阶矩阵无法带有该四阶最小多项式。于是 \(A\) 上任何不可约曲线的正规化属至少为二。属零曲线至阿贝尔簇的态射恒定，属一曲线的非常值像则是椭圆子簇的平移。由伴随公式，任一不可约曲线 \(C\) 有 \(C^2=2p_a(C)-2\ge2\)。因此任一有效非零除子 \(D\) 有 \(D^2\ge2\)。当等号成立时，\(D\) 是一条光滑的属二曲线，也是某个主极化的 theta 除子。这里用到不同曲线的非负交数及 Nakai–Moishezon 判据。

## 二阶 theta 的四个字符

写 \(V=H^0(A,2L)\)，其中 \(2L=L^{\otimes2}\)。Riemann–Roch 与 Kodaira 消没给 \(\dim V=4\)。\(2L\) 的 theta 群是 \(A[2]\) 的 Heisenberg 中心扩张，其交换子是非退化配对。取每个 \(a\in A[2]\) 的一个提升，在 \(V\) 上得到算符 \(U_a\)。对 \(a\ne0\)，存在另一提升共轭 \(U_a\) 为 \(-U_a\)，故其迹为零。由 \(U_a^{-1}U_b\) 为 \(U_{b-a}\) 的非零标量倍数，迹配对证明这十六个算符是一组 \(\operatorname{End}(V)\) 的基。\(U_0\) 取恒等。该论证也给出 Heisenberg 作用的不可约性。theta 群的交换子构造和下文的平方定理可见 Birkenhake–Lange《Complex Abelian Varieties》的线丛及 theta 群章节。

任取 \(L\) 的 \(C_5\) 线性化，\(R\) 在 \(\operatorname{End}(V)\) 的共轭作用将 \(\mathbb C U_a\) 送到 \(\mathbb C U_{Ra}\)。因此对 \(j=1,2,3,4\)，\(\operatorname{tr}_{\operatorname{End}V}(R^j)=1\)。由 \(C_5\) 的字符内积，若 \(V\) 中各字符重数为 \(m_j\)，则
\[
\sum_jm_j^2=\dim\operatorname{End}(V)^{C_5}=(16+4)/5=4=\sum_jm_j .
\]
所以有四个相异字符，各一次。线性化只将整组权平移，后文对遗漏的那个字符无需选定绝对权。

为核对取值射线，对任意 \(a\in A\)，平方定理给 \((\Theta+a)+(\Theta-a)\in|2L|\)。对每个 \(x\) 可避开所有使该除子包含 \(x\) 的 \(a\)，从而 \(|2L|\) 无基点。反演在 \(L\) 上可选平方为一的提升，故在 \(2L\) 的原点纤维上作用为一。选 \(a\) 使上述除子及其所有二阶挠平移均避开原点。这些平移仍是同一形状的反演不变除子，其截面在原点非零，故都是反演的 \(+1\) 截面。它们是一条 Heisenberg 轨道，张成 \(V\)，所以整个 \(V\) 上反演为恒等。于是 \(x\) 和 \(-x\) 的射线相同。反过来，若 \(x,y\) 的射线相同，则所有上述除子在 \(x,y\) 的消失条件相同，给出 \((\Theta+x)\cup(\Theta-x)=(\Theta+y)\cup(\Theta-y)\)。\(\Theta\) 不可约，且平移稳定子包含于主极化同态的零核，故 \(x=\pm y\)。这给出所需的 Kummer 纤维结论。

五个固定点在 \(\mathbb P(V^\vee)\) 中因此恰给三个不同的 \(R\)-固定射线，分别来自 \(0,\{u,-u\},\{2u,-2u\}\)。因 \(V^\vee\) 的字符重数至多一，三个射线的字符两两相异。

## 约化 Serre 扩张的下界

对有限约化 \(Z\) 考虑
\[
0\longrightarrow L^{-1}\longrightarrow E
 \longrightarrow L\otimes I_Z\longrightarrow 0 .
\]
它给 \(\det E\simeq\mathcal O_A\) 及 \(k=|Z|-f^2=|Z|-2\)。设 \(M=K_A\otimes2L\)。理想序列的 Ext 正合列及 \(H^1(L^{-2})=0\) 给出
\[
\operatorname{Ext}^1(I_Z,L^{-2})=
\ker\!\left[\bigoplus_{x\in Z}M_x^\vee
 \xrightarrow{\ \mathrm{ev}_Z^\vee\ } H^0(A,M)^\vee\right] .
\]
这里使用 Serre 对偶及有限点的局部对偶。\(K_A\) 从作用角度提供公共权 \(1\)，故 \(M\) 的取值射线与上节的三个字符关系相同。点处极大理想 \(\mathfrak m=(z_1,z_2)\) 的 Koszul 解给 \(\operatorname{Ext}^1(\mathfrak m,\mathcal O_{A,x})=\mathbb C\)，非零类由自由中间项的 Koszul 扩张表示。零类在该点给 \(\mathcal O_{A,x}\oplus\mathfrak m\)。故局部自由当且仅当关系在每个点坐标都非零。

对固定的 \(L\) 线性化及 \(R\)-不变 \(Z\)，带不变 \([s]\) 的扩张存在当且仅当该核有满支撑特征向量。必要性是两端的线性化各可差一个字符，等变扩张类在调整后的 \(\operatorname{Ext}^1\) 中不变。反向上，若原扩张类的权为 \(\lambda\)，将左、右端分别扭以 \(a,b\)，新权为 \(\lambda+a-b\)。取 \(a+b=0\) 及 \(2a=-\lambda\bmod5\)，同时得到不变扩张类与平凡的等变行列式。由于有限群在复数域上的不变量函子由平均保持正合，等变 \(\operatorname{Ext}^1\) 等于普通 \(\operatorname{Ext}^1\) 的不变部分。这就实现了保序列、五次方为一的提升。

\(C_5\) 轨道长度为一或五。若 \(k=1,2\)，约化 \(Z\) 的长分别为三、四，所以它只含固定点。每个孤立的 Kummer 射线在核中没有贡献。一对完整反点提供同一权的一维关系，两坐标都非零。原点坐标总为零。长三的十个子集均无普通满支撑关系。长四的五个子集中，仅 \(\{u,-u,2u,-2u\}\) 可由两对各取非零关系相加得到普通满支撑关系。两对权不同，所有特征向量各只支撑一对。任意公共权的平移，包括典范线和两端的字符选择，保持此差异。这排除 \(k=1,2\) 的等变 Serre 对。

## 自由五点轨道与实际度量的稳定性

取 \(Z=\{x,Rx,\dots,R^4x\}\)。选 \(x\) 离开固定点与 \(H^0(M)\) 四个特征截面的零除子。在 \(M_{R^ix}\) 用 \(R\)-输运的纤维基时，权 \(a\) 的截面取值向量是一个非零常数乘 \((\zeta^{-ai})_{i=0}^4\)。四个向量独立。令 \(m\) 为缺失权，\((\zeta^{mi})_{i=0}^4\) 张成对偶取值核，是权 \(-m\) 的满支撑特征向量。上节给出局部自由、等变行列式平凡的扩张，\(k=3\)。

还可避开有限条曲线，使此扩张对实际 \([\omega]\) 斜率稳定。所有交数以下均取复取向。设 \(a,b\) 为 \(f\) 在 \(g\)-正交的两个 \(I\) 平面上的正系数，则 \(a^2+b^2=5\)、\(ab=\sqrt5\)、\(\int_A\omega^2=2/\sqrt5\)。由此
\[
 r=\frac{(f\cdot\omega)^2}{\omega^2}
 =\frac{(a+b)^2}{2\sqrt5}
 =1+\frac{\sqrt5}{2}<\frac94 .
\]
若有效非零 \(D\) 有 \(D\cdot\omega\le f\cdot\omega\)，Hodge 指数定理给 \(D^2\le r\)，故 \(D^2=2\)，\(D\) 是光滑属二的主极化除子。将 \(D\) 和 \(RD\) 分为沿 \([\omega]\) 的分量与负定正交分量。因 \(R\) 等距且保持 \(\omega\)，负定部分的 Cauchy–Schwarz 不等式给
\[
 D\cdot RD\le 2(D\cdot\omega)^2/\omega^2-D^2\le 2r-2=\sqrt5<3 .
\]
若 \(D\) 含整条一般五点轨道，\(RD\) 也含这五点，两条不可约曲线必须相同。此类 \(R\)-不变 \(D\) 仅有限条。数值类的有界正分量和有界负定分量将它们限制在 \(\operatorname{NS}(A)\) 的一个有界集合。每个不变数值类上，\(R-1\) 在 \(\operatorname{Pic}^0(A)\) 是同源，故只有有限个固定线丛，每个主极化线丛只有一个有效除子。把这些曲线也从 \(x\) 的取值域剔除，剩下非空 Zariski 开集。

若秩一饱和子层的斜率非负，取它的双对偶线丛 \(N\)。至 \(E\) 的映射跨有限点延拓，因此可检验 \(N\cdot\omega\ge0\) 的线丛映射。映射不可能落在 \(L^{-1}\)，因为后者度数为负。它因而给 \(H^0(L\otimes N^{-1}\otimes I_Z)\) 的非零截面。该截面的有效非零除子含 \(Z\)，且度数不超过 \(f\cdot\omega\)，与选点矛盾。故 \(E\) 对 \([\omega]\) 斜率稳定。此处只用 \(G_0\) 的实际 \(\omega\)，包括所有可能的 \(\operatorname{Pic}^0\) 扭转。

## 只给底丛作用时能推出什么

若 \(E\) 已线性化，\(H^0(E\otimes L)\) 才获得可供检验的 \(R\) 作用。仅找到一个特征截面还须证明它的零概形满足所需零维、约化条件。若 \(H^0(E\otimes L)\) 一维，则给定非零截面自动给不变射线。上述一般五点轨道恰有这一性质，因为取值秩四使 \(H^0(2L\otimes I_Z)=0\)，张量 \(L\) 后的扩张列给 \(H^0(E\otimes L)=\mathbb C s\)。

还有一个可独立证明的低荷结论。设已给普通 Serre 对，其约化的长四零概形 \(Z\) 本身不变，同时 \(E\) 有某个 \(C_5\) 线性化。它的 \(Z\) 必为四个非零固定点。此时 \(H^0(2L\otimes I_Z^2)=0\)。证明是考察 \(|2L|\) 中在这四点都至少二重的除子 \(B\)。若 \(B\) 约化且不可约，则 \(p_a(B)=5\)，四个奇点迫使正规化属至多一。若 \(B\) 有多个不可约成分（按重数计），其总度数 \(2f\cdot\omega<3\sqrt{\omega^2}\)。每个成分的度数至少 \(\sqrt{2\omega^2}\)，故至多两个。若某个成分平方至少四，则两个成分的度数之和至少 \((2+\sqrt2)\sqrt{\omega^2}\)，也矛盾。因此两个成分均为光滑属二曲线。若互异，它们的交数为 \((8-2-2)/2=2\)，至多给两个二重点。剩下 \(B=2C\)，其中 \(C^2=2\) 且数值类是 \(f\)。\(C\) 若包含四个固定点，则 \(C=RC\)，否则 \(C\cdot RC=2\) 却有至少四个交点。\(R\) 在 \(C\) 上作用忠实，因为 \(A^R\) 有限。Riemann–Hurwitz 的 \(2=5(2g'-2)+4r_{\mathrm{fix}}\) 给 \(g'=0,\ r_{\mathrm{fix}}=3\)，排除四个固定点。

因此 \(s\) 和 \(R\cdot s\) 的楔积在 \(H^0(2L\otimes I_Z^2)\) 中为零。扩张列中 \(R\cdot s\) 在 \(2L\otimes I_Z\) 的像随之为零，故 \(R\cdot s\in\mathbb C s\)。这证明当长度为四且给定截面的约化 \(Z\) 已不变时，底丛的作用会保留该截面射线，所以上节的排除也适用。长度三的普通扩张已被取值关系排除。对任意等变底丛，给定截面的 \(Z\) 可以缺少这些前提。一般等变底丛、非约化零概形以及未给 Serre 结构的瞬子，其最低荷由各自的额外问题决定。

## 五阶 \(SU(2)\) 与自旋提升

对所得稳定 \(E\) 取 Hermitian–Einstein 度量。用等变行列式的平凡化把其长度归一。行列式为零 Einstein 常数，平凡行列式截面的对数长度调和，故该平凡化是平行的。\(R\) 是全纯等距，拉回的 Hermitian–Einstein 度量在同一固定行列式归一化下由稳定性给出的唯一性与原度量一致。因此上面的五阶提升作用在行列式一酉标架上，并保持 Chern 联络。非平凡覆盖变换使其作为 \(SU(2)\) 主丛自同构的阶恰为五。等价地，任一保联络的行列式一提升，其五次方在不可约情形落入中心 \(\{\pm1\}\)。若为 \(-1\)，乘中心的 \(-1\) 后五次方变为 \(+1\)。[Uhlenbeck–Yau，稳定丛与 Hermitian–Yang–Mills 联络](https://doi.org/10.1002/cpa.3160390714)

平坦环面的十六个自旋结构由格的符号字符标记。\(R-1\) 在模二对偶格可逆，只有周期结构在 \(R\) 下不变，余下十五个分成三个五元轨道。在周期结构中，两个正交旋转面的角可取 \((2\pi/5,-4\pi/5)\)。其半角 Spin 提升的五次方为 \((-1)^{1-2}=-1\)，乘 Spin 中心的 \(-1\) 得到五阶提升，并可与规范提升一起作用于扭曲 Dirac 算子。其他自旋结构之间有 \(R\) 输运，但单个非周期结构不是 \(C_5\)-不变对象。

Hermitian–Einstein 曲率在复取向为本原 \((1,1)\)，故反自对偶。在物理取向则为自对偶，\(\int_{\rm phys}\operatorname{ch}_2(E)=k=3\)。稳定性给不可约性。在同一平坦度量和原物理手征约定下，自对偶曲率在负手征上 Clifford 作用为零。Weitzenböck 公式将负手征核约化为平行截面，任意自旋符号或平坦酉线只将和乐乘标量，留下平行截面仍会迫使味和乐有不变线。因此这些扭转下 \(\ker D^-=0\) 且指标 \(k\) 给 \(\dim\ker D^+=3\)。全十六种结构的维数计算与单个结构能否承载群作用是两个条件。

## 物理适用域与复算

若动力学取普通基本表示迹 Yang–Mills \(S=g^{-2}\int -\operatorname{tr}(F\wedge *F)\)，则正荷扇区有 \(S\ge 8\pi^2 k/g^2\)，自对偶构造饱和此界。在所定义的 \(C_5\)-等变约化 Serre 候选对中限于 \(k>0\)，最小作用为 \(24\pi^2/g^2\)，实现于 \(k=3\)。全动力学是否要求该候选类以及是否采用该普通迹作用属于物理输入。原第 39 章 §33.9 的规范与电弱标度、相互作用手征三代、味结构与质子选择、引力连续统与暗能量四问均开放。[原书 §33.9](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)

在 replay 目录运行。脚本使用标准库和固定外代数证书，校验源文摘要及格、固定子集、字符、缺失 Fourier 模、提升字符和交数不等式的离散部分。五点存在性、稳定性与 Yang–Mills 联络由上面的证明给出。[复算脚本](ch39-cyclic-serre-minimal-reduced-equivariant-charge.py) · [固定外代数证书](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-three-family-cartan-native-metric-discriminant.py)

~~~sh
python3 -B ch39-cyclic-serre-minimal-reduced-equivariant-charge.py
~~~
