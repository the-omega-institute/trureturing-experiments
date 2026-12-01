# 原五步度量上的三荷 \(SU(2)\) 瞬子

在标记环面 \(X=\mathbb R^4/\mathbb Z^4\) 上，固定物理取向 \(e^{1234}\) 与协变度量 \(G_0=I_4-J_4/5\)，其中 \(e^i=dx_i\)，\(J_4\) 为全一矩阵。用五个点的 Hartshorne–Serre 扩张可以构造光滑不可约的 \(SU(2)\) 联络 \(A\)，满足 \(F_A=*_{\rm phys}F_A\) 及 \(\int_{\rm phys}\operatorname{ch}_2(E)=3\)。普通迹 Yang–Mills 作用在该扇区达到绝对最小。固定这样一个 \(A\)，对味基本表示和对偶表示，所有自旋结构和所有平坦酉线扭转均有手征核 \((3,0)\)，且正质量谱有共同的正下界。

秩五共振模型提供这里的标记、度量及物理手征约定。实验树中的早先荷三 \(SU(2)\) 见证使用 Yoshioka 的模空间存在性定理。这里用不同的相容复结构，把丛直接写成五点扩张，并在实际的实 Kähler 类上证明稳定性。[固定秩五源文](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [同提交源复算](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py) · [固定实验树中的早先见证，第 5 节](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-native-nonabelian-instanton-three-modes.md#5-独立的可约-su2-块见证)

## 1. 复结构与主极化

在反向定向 \(X_-\) 上工作，交数一律用此取向。用 \(*_-\) 表示其 Hodge 星。度量和格保持原值。取常系数的整二形式 \(f=e^{12}-e^{34}\) 与 \(h=e^{13}-e^{24}\)。二形式点态内积的矩阵为 \(K=\bigwedge^2 G_0^{-1}\)，整楔积矩阵 \(B\) 按物理取向定义。直接计算给出

$$
G_0^{-1}=I_4+J_4,\qquad v=\operatorname{Vol}_{G_0}(X)=1/\sqrt5,\qquad
S=\sqrt5\,*_{\rm phys}=BK,\qquad S^2=5I_6,
$$
$$
Sf=-3f+2h,\qquad |f|_{G_0}^2=6,\qquad
f^2=2,\qquad f\cdot h=0,\qquad h^2=-2.
$$

物理定向的 Pfaffian 为 \(-1\)，故反向交数 \(f^2=-2\operatorname{Pf}_{\rm phys}(f)=2\)。令 \(f_+=(f+*_-\! f)/2=(f-Sf/\sqrt5)/2\)。由 \(f^2=v(|f_+|^2-|f_-|^2)\) 可得 \(|f_+|^2=3+\sqrt5\)。定义

$$
\omega=\frac{\sqrt2\, f_+}{|f_+|},\qquad
G_0(Iu,w)=\omega(u,w).
$$

在反向的正交余标架中，范数平方为 2 的自对偶二形式可写作两张相互正交的单位面积形式之和。故 \(I^2=-1\)，\(I\) 正交，复定向恰为反向定向。\(I\) 恒定，可积并下降到平移商，所得 Kähler 度量为 \(G_0\)。这个复结构的实 \((1,1)\) 形式是 \(\mathbb R\omega\oplus\Lambda^-_-\)，故 \(f\) 为 \((1,1)\) 形式。它的两个厄米特特征值之积由 \(f^2>0\) 得正，和由 \(f\cdot\omega=v\sqrt2\,|f_+|>0\) 得正。于是 \(f\) 正定。由整的 Riemann 形式得到阿贝尔曲面 \(X_-\) 和丰沛线丛 \(L\) 满足 \(c_1(L)=f\)。\(\chi(L)=f^2/2=1\)，极化同态次数为 \(\chi(L)^2=1\)，故 \(L\) 为主极化。实际 Kähler 类取上式 \(\omega\)。[Milne，《Abelian Varieties》，第一章 §2 的 Riemann 形式与定理 2.8，以及定理 11.1(a)–(b)](https://www.jmilne.org/math/CourseNotes/AV.pdf)

记 \(a_L=L\cdot\omega\)。面积与平方交数为

$$
a_L=\frac{\sqrt{6+2\sqrt5}}{\sqrt5},\qquad
\omega^2=\frac{2}{\sqrt5},\qquad
\frac{a_L^2}{\omega^2}=1+\frac{3}{\sqrt5}<4.
$$

## 2. 五点需要避开的除子

设 \(D\) 是非零有效除子且 \(D\cdot\omega\le a_L\)。对任意不可约曲线 \(C\)，可以平移 \(D\) 使其与 \(C\) 无公共分量，交数在平移下不变，所以 \(D\cdot C\ge0\)。于是 \(D\) 数值有效，且 \(D^2\ge0\)。平坦环面的调和代表有常系数，并保持 Kähler 的 Hodge 型。将 \(D\) 的 \((1,1)\) 代表正交移去 \(\omega\) 分量后，余项反自对偶，平方交数非正。因此 \(D^2\le (D\cdot\omega)^2/\omega^2<4\)。整二形式的平方为偶数，故 \(D^2\) 只能为 0 或 2。\(D\cdot\omega>0\) 来自曲线的 Kähler 面积。

**平方为 2。** \(d=c_1(\mathcal O(D))\) 的常系数代表正定，理由与 \(f\) 相同。同一整类内的每个线丛均丰沛，主极化和 Riemann–Roch 给 \(\chi=1\)，而 \(K_{X_-}\simeq\mathcal O\) 与 Kodaira 消没给 \(h^0=1\)。极化同态 \(x\mapsto t_x^*\mathcal O(D)\otimes\mathcal O(-D)\) 给 \(X_-\simeq\operatorname{Pic}^0(X_-)\)。整个整类的有效除子因此由一张固定除子的所有平移组成，参数维数 2。这个描述包括除子可能有的多个分量或重数。[Milne，第一章 §11](https://www.jmilne.org/math/CourseNotes/AV.pdf)

**平方为 0。** \(d\) 的常系数 \((1,1)\) 代表有一个正、一个零厄米特特征值。其实核是一个复直线，也是整交替形式的有理核。对该直线及其格取商，得到满射 \(p:X_-\to T\) 到椭圆曲线，纤维连通。\(d\) 是从商曲线拉回的正二形式。对 \(D\) 的每个不可约分量 \(C\) 有 \(D\cdot C=0\)，因为这些数均非负且按重数加权之和是 \(D^2=0\)。如 \(p|_C\) 非常值，从 \(C\) 的正规化拉回的商曲线正二形式积分严格为正，矛盾。故每个分量是一条完整纤维，重数作为除子重数保留。

记纤维原始整类为 \(d_0\)，则 \(d=n d_0\) 且 \(n\) 是所有重数之和。原始性来自商格满射，商格的整基可提升到原格，因而商格的归一面积类拉回后在一对整向量上读作 1。半正定秩一形式满足 \(\langle d_0,\omega\rangle=|d_0|_{G_0}\)。\(G_0^{-1}\) 的特征值是 \(5,1,1,1\)，故二形式 Gram 矩阵 \(K\) 的最小特征值为 1。非零整类满足 \(|d_0|_{G_0}\ge1\)，于是 \(a_L\ge n d_0\cdot\omega\ge n/\sqrt5\)，给出 \(n\le3\)。整个除子族由 \(\operatorname{Sym}^n T\) 参数化，包括重复的纤维。

**此度量下的准确候选类。** 对任何有理 \((1,1)\) 形式 \(d\) 的常系数代表，\(d-Sd/\sqrt5=\lambda(f-Sf/\sqrt5)\)。选右边非零的一个坐标求比，得 \(\lambda\in\mathbb Q(\sqrt5)\)。写 \(\lambda=u+v_1\sqrt5\)，比较有理部得 \(d=u f-v_1 S f\)。反过来，\(f,Sf\) 都是 \((1,1)\) 形式，因为它们的反向自对偶分量都平行于 \(\omega\)。由 \(Sf=-3f+2h\) 与 \(12,13\) 两个坐标的单位子式，整 \((1,1)\) 格恰为 \(\mathbb Z f\oplus\mathbb Z h\)。

写 \(d=b f+c h\)，则 \(D^2=2(b^2-c^2)\)。平方 2 迫使 \(b=\pm1,c=0\)，正面积选出 \(f\)。平方 0 迫使 \(c=\pm b\)。由 \(S\omega=-\sqrt5\,\omega\) 和 \(S\) 对 \(G_0\) 内积自伴，\(h\cdot\omega/a_L=(3-\sqrt5)/2\in(0,1)\)，所以两个正射线为正整数倍的 \(f\pm h\)。它们的范数平方分别为 \(|f-h|^2=4\)、\(|f+h|^2=20\)。用秩一面积公式比较 \(a_L^2/v^2=6+2\sqrt5\)，\(f+h\) 及 \(2(f-h)\) 都超出面积上界。只余 \(f-h\)。这一类由 \((e^1-e^4)\wedge(e^2-e^3)\) 给出，确为相应连通椭圆纤维的原始整类。

因此只需避开极化 \(f\) 的平移族和 \(f-h\) 的单纤维族。对每一族，把除子参数与落在其支集中的五个有序点组成关联簇。纤维维数至多 5，所以关联簇维数分别至多 \(2+5=7\) 与 \(1+5=6\)，都小于 \(X_-^5\) 的维数 10。参数空间分别是射影曲面和椭圆曲线，关联簇在 \(X_-^5\) 上的像闭且真。点落在可约除子的任意分量上也计入同一关联簇，非约化纤维的重数不会增加支集维数。

## 3. 构造扩张并检查实斜率

取 \(Z=\{z_1,\dots,z_5\}\) 为五个互异点，避开上述两个闭关联像，并要求任取四个点，对 \(H^0(X_-,L^{\otimes2})\) 的取值映射均为同构。因为 \(K_{X_-}\simeq\mathcal O\)，Riemann–Roch 与 Kodaira 消没给

$$
h^0(L^{\otimes2})=\chi(L^{\otimes2})=(2f)^2/2=4.
$$

四点条件是非空 Zariski 开条件。逐点选取时，只要尚有未被前几个点消掉的非零截面，就可在其非零处再选一个不同的点，使剩余核维数降一。对五个四点子集分别取开条件，再与互异点条件及除子关联像的补相交。\(X_-^5\) 不可约，故此交非空。选定任意这样的五点即满足 \(K_{X_-}\otimes L^{\otimes2}\) 的 Cayley–Bacharach 条件，因为在四点消失的截面只能为零。[Huybrechts–Lehn，《The Geometry of Moduli Spaces of Sheaves》，第 2 版，Thm. 5.1.1](https://doi.org/10.1017/CBO9780511711985) · [Beauville 在阿贝尔曲面调用该定理的实例，预印本第 1 页](https://arxiv.org/pdf/1512.00992v2#page=1)

取五点取值映射的对偶核中的任一非零向量。这个核是一维，删去任一个坐标所剩四个取值线性无关，因此核向量的五个分量均非零。对 \(\mathcal O_Z\) 的理想列应用 \(\operatorname{Ext}^\bullet(-,L^{-2})\)。\(H^1(L^{-2})=0\) 由 Serre 对偶与 Kodaira 消没给出，并有

$$
0\longrightarrow\operatorname{Ext}^1(I_Z,L^{-2})
\longrightarrow\operatorname{Ext}^2(\mathcal O_Z,L^{-2})
\longrightarrow H^2(L^{-2}).
$$

Serre 对偶把末箭头认作五点取值映射的对偶，已取定 \(K_{X_-}\) 的全局平凡化。故核向量确定一个扩张类。每一点处，极大理想 \(\mathfrak m=(x,y)\) 的 Koszul 自由解给 \(\operatorname{Ext}^1_R(\mathfrak m,R)\simeq R/\mathfrak m\)，该解自身代表生成元。非零局部分量由单位元缩放该自由扩张，故中间层在该点自由。点外是线丛的扩张，也局部自由。张量 \(L\) 得到所需的秩二丛及列

$$
0\longrightarrow L^{-1}\longrightarrow E\longrightarrow L I_Z\longrightarrow0.
$$

列在点外给出行列式的全纯平凡化，该平凡化及其逆跨余维二延拓，故 \(\det E\simeq\mathcal O\)。由 \(\operatorname{ch}(I_Z)=1-[Z]\) 得 \(\operatorname{ch}_2(E)=f^2-[Z]\)，即 \(\int_{X_-}c_2(E)=5-2=3\)。

对实际的 \(\omega\) 检查斜率。若有秩一非负斜率子层，取饱和后斜率不会下降。饱和秩一子层 \(M\) 是线丛。其双对偶嵌入局部自由层 \(E\)，而 \(M^{**}/M\) 支持在余维二，若非零将给无挠层 \(E/M\) 的挠子层。若合成映射 \(M\to L I_Z\) 为零，则 \(M\) 非零映入 \(L^{-1}\)，从而 \(M\cdot\omega\le -a_L<0\)，矛盾。否则取对应的非零截面 \(s\in H^0(X_-,L\otimes M^{-1}\otimes I_Z)\)。它的零除子 \(D\) 含全部五点，且

$$
0<D\cdot\omega=a_L-M\cdot\omega\le a_L.
$$

第 2 节的选点排除这样的除子，并已涵盖 \(M\) 可能带的所有 \(\operatorname{Pic}^0\) 参数。因此 \(E\) 对实际的 \([\omega]\) 斜率稳定，斜率为零。

## 4. 原定向下的联络、手征与作用

在紧 Kähler 曲面 \((X_-,\omega)\) 上应用 Uhlenbeck–Yau 主定理。稳定全纯向量丛 \(E\) 有光滑 Hermitian–Einstein Chern 联络，并满足 \(F_A^{0,2}=0\)、\(i\Lambda_\omega F_A=0\)。行列式全纯平凡。其全局无零截面的对数模长平方由行列式方程知为调和函数，故为常数。将该截面归一后得到平行的行列式平凡化，给出 \(SU(2)\) 联络。任何平行真子丛继承零 Einstein 常数并具有零斜率，稳定性排除它。于是 \(A\) 不可约。曲率为本原 \((1,1)\) 形式，故 \(*_-F_A=-F_A\)。反向取向换回物理取向后，\(*_{\rm phys}F_A=F_A\)，并有 \(\int_{\rm phys}c_2(E)=-3\)、\(\int_{\rm phys}\operatorname{ch}_2(E)=+3\)。[Uhlenbeck–Yau，*On the existence of Hermitian-Yang-Mills connections in stable vector bundles*，主定理，CPAM 39 (1986)，S257–S293](https://doi.org/10.1002/cpa.3160390714)

沿用物理约定 \(D^+:S^+\otimes V\to S^-\otimes V\)，其中 \(V\) 为 \(E\) 或 \(E^\vee\) 再张量任意平坦酉线。自对偶曲率在 \(S^-\) 上的 Clifford 作用消失，平坦度量的标量曲率也为零，所以 \(D^+D^-=\nabla^*\nabla\) 于 \(S^-\otimes V\)。\(D^-\) 的核由平行截面组成。各自旋结构的负手征旋量丛携带两份相同的平坦符号字符。平坦线与自旋符号都只对和乐乘以标量。若有非零平行截面，则某个旋量分量张成味和乐不变的线，违背 \(E\) 或 \(E^\vee\) 的不可约性。于是 \(\ker D^-=0\)。平坦环面 \(\widehat A(TX)=1\)，平坦酉线的有理陈特征为 1，且对偶保持 \(\operatorname{ch}_2\)。指标定理给 \(\operatorname{ind}_{\mathbb C}D^+=3\)，故核维数固定为 \((3,0)\)。每个只附加平坦标量和乐的标准模型权均可代入。若平坦酉扭转的秩为 \(r\)，其和乐可按 \(\mathbb Z^4\) 的酉字符对角化，直接和给 \((3r,0)\)。[手征约定及先验证书](ch39-native-nonabelian-instanton-three-modes.md#4-两手征核应力和味稳定子) · [Atiyah–Singer，*The Index of Elliptic Operators III*](https://annals.math.princeton.edu/1968/87-3/p07)

固定所构造的 \(A\)。平坦线的参数空间为紧环面 \(\operatorname{Hom}(\mathbb Z^4,U(1))\)。局部提升到 \(\mathbb R^4\) 后，各 \(D^-_\theta\) 在固定 Sobolev 定义域上只相差由恒定一形式的 Clifford 乘法给出的有界零阶项。因而

$$
g(\theta)=\inf_{\|\psi\|_2=1}\|D^-_\theta\psi\|_2
$$

在每张参数图中连续，差值的绝对值由算子扰动范数控制。每处 \(g(\theta)>0\)，因为 \(D^-_\theta\) 单射，且其平方算子 \(D^+_\theta D^-_\theta\) 在闭环面上有紧预解式。正的全 Dirac 质量是 \(D^-_\theta\) 的正奇异值。对字符环面、16 个自旋结构和两种味表示取最小值得共同正下界。此下界依赖所选联络，证明给出定性谱隙。

以 \(-\operatorname{tr}_{\mathbb C^2}\) 定义内积，令 \(\mathcal{YM}(A)=\|F_A\|_2^2\)。物理定向下

$$
\mathcal{YM}(A)
=8\pi^2\int_{\rm phys}\operatorname{ch}_2(E)+2\|F_A^-\|_2^2 .
$$

自对偶使第二项为零。Bianchi 恒等式给 Yang–Mills 方程。同一拓扑扇区内对任意光滑连接变分 \(a\)，极小处的 Hessian 为 \(4\|P^-d_A a\|_2^2\ge0\)。每个实规范曲率分量 \(u\) 满足 \(u_{\mu\rho}u_\nu{}^\rho=\tfrac14 G_{0,\mu\nu}u_{\rho\sigma}u^{\rho\sigma}\)，所以经典欧氏应力逐点为零。

原共振模型使用秩五的分裂背景和依赖和乐的 \(B[A]=17I+C[A]^2\)。曲率的正负对偶能量分解在这里用于标准迹作用。Wilson 加权作用的变分还包含 \(B[A]\) 的变分，原秩五背景已有完整 Wilson Hessian 负方向见证。新的秩二存在性和谱隙也只约束这里的连续 Dirac 算子。原模型的轻矢量型阈值与角度作用需按各自的背景和动力学计算。[固定共振模型的经典作用](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md#经典作用与适用范围) · [Wilson Hessian 负方向](ch39-rank-five-dynamical-wilson-boson.md#物理负模及全角度界)

荷三来自所选五点与主极化的交数，是本构造的拓扑输入。第 39 章 §33.9 的原四问仍开放。第二问尚要求从同一主联络选择代数并构造相互作用格点手征测度。规范与希格斯阈值、汤川与质子选择定则、洛伦兹引力连续统与暗能量仍需各自的第一性原理论证。[第 39 章 §33.9](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [《Omega 统一》第十五章 §15.3](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q1-action-and-ew)

## 5. 精确复算

在本目录运行。脚本只依赖 Python 标准库，用整数和有理不等式核对度量逆、行列式、Hodge 星、Pfaffian、两条各向同性射线的面积界、关联簇维数上界及陈数。五点扩张、斜率稳定性和联络存在性由上面的证明及所引定理给出。[复算程序](ch39-metric-serre-three-charge-self-dual-bundle.py)

~~~sh
python3 -B ch39-metric-serre-three-charge-self-dual-bundle.py
~~~

Python 3.12.13 两次复算均退出 0，标准错误为空，481 字节的标准输出逐字节相同。含末尾换行的标准输出 SHA-256 为 5cd7ea1d0e3ed99e0ff874ba4fc05d3ce6a9090901a4d3cdf936d997674f0a36。
