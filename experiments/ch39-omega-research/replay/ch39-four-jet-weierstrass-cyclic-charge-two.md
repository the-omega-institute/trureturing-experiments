# 原生五步四环面上的 \(C_5\) 等变荷二瞬子

在原生标记度量 \(G_0=I_4-\mathbf1\mathbf1^{\mathsf T}/5\) 上，取五步轮换 \(R\) 和整形式 \(f=(0,1,-1,0,1,0)\)。由唯一 \(R\) 不变的对称 theta 除子，在原点取其切线的**直 Lie 线**四阶喷射。该喷射给出实际 Kähler 类上的斜率稳定秩二 Serre 扩张，行列式平凡，且有保行列式的五阶提升。物理定向下所得自对偶 \(SU(2)\) 联络的荷为 2。对任意平坦酉线扭转和全部 16 种自旋结构，连续 Dirac 核为 \((2,0)\)。因此，五步 \(C_5\) 等变性、不可约性、自对偶性和零经典应力允许两代同手征模。这里沿用固定共振实验的度量、标记与物理约定。 [秩五共振源文 b4268aef](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [同提交复算](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py) · [c93ba236 的连续手征约定](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-native-nonabelian-instanton-three-modes.md#4-两手征核应力和味稳定子)

## 实际度量与面积界

在 \(X=\mathbb R^4/\mathbb Z^4\) 上令 \(v_0,\ldots,v_3\) 为标记基，\(v_4=-\sum_{j=0}^3v_j\)，且 \(Rv_j=v_{j+1\bmod 5}\)。用原标记取向定义 \(*_{\rm phys}\)。二形式按 \(12,13,14,23,24,34\) 排列，令 \(S=\sqrt5\,*_{\rm phys}\)、\(h=(1,0,0,1,0,1)\)。整数及有理矩阵计算给出

\[
R^5=1,\qquad R^{\mathsf T}G_0R=G_0,\qquad R^*f=f,\qquad
S^2=5,\qquad Sf=-2f-h .
\]

单胞体积为 \(v=1/\sqrt5\)。取**反向**自对偶成分 \(f_+=(f-Sf/\sqrt5)/2\)，并令 \(\omega=\sqrt2 f_+/|f_+|_{G_0}\)。范数 \(\sqrt2\) 的反向自对偶二形式给出正交复结构 \(G_0(Ju,w)=\omega(u,w)\)。它是常系数的，故下降为 Kähler 结构。\(R\) 保持 \(\omega\) 与 \(J\)。下文交数先用复取向。其间 \(f^2=2\)，而 \(f\cdot\omega=\sqrt2 v|f_+|_{G_0}>0\)。\(f\) 的自对偶成分平行于 \(\omega\)，故 \(f\) 为 \((1,1)\) 型。它的两个厄米特特征值有正乘积与正和，因此 \(f\) 正定。整 \(f\) 给出主极化，\(X\) 因而是阿贝尔曲面。 [Milne，*Abelian Varieties*，第一章 §2、§11](https://www.jmilne.org/math/CourseNotes/AV.pdf)

每个整 \((1,1)\) 类 \(d\) 的常系数代表满足 \(d-Sd/\sqrt5=\beta(f-Sf/\sqrt5)\)，从一个非零坐标取比得到 \(\beta\in\mathbb Q(\sqrt5)\)。比较有理部分得 \(d\in\mathbb Q f+\mathbb Q Sf\)。反向自对偶投影也表明该平面全为 \((1,1)\) 型。\(f,h\) 在 \(12,13\) 坐标的子式为 \(-1\)，故 \(\operatorname{NS}(X)=\mathbb Zf\oplus\mathbb Zh\)。交矩阵与度量范数分别为

\[
\begin{pmatrix}2&1\\1&-2\end{pmatrix},\qquad
|mf+nh|_{G_0}^2=5(m^2+n^2).
\]

平方零方程 \(m^2+mn-n^2=0\) 没有非零整解。椭圆子环面在一般平移下与自身不交，所以其类会有平方零。由此 \(X\) 简单。

设 \(D\) 为非零有效除子且 \(D\cdot\omega\le f\cdot\omega\)。一般平移与 \(D\) 适当相交，故 \(D^2\ge0\)。结合上面的格与 Hodge 指标定理，

\[
0<D^2\le\frac{(f\cdot\omega)^2}{\omega^2}
=1+\frac{\sqrt5}{2}<4 ,
\]

故 \(D^2=2\)。对实 \((1,1)\) 类 \(d=[D]\)，由 Hodge 星与自对偶投影得到

\[
\frac{(d\cdot\omega)^2}{v^2}=2|d_+|_{G_0}^2=|d|_{G_0}^2+\sqrt5\,d^2 .
\]

对 \(d\) 与 \(f\) 作比较得 \(5(m^2+n^2)\le5\)。同时 \(d^2=2\) 和面积为正，唯一可能是 \(d=f\)。同一主极化类的有效除子恰为一张 theta 除子的各平移，这是主极化同态为同构且主极化线丛只有一维截面空间的结果。 [Milne，第一章 §8–11](https://www.jmilne.org/math/CourseNotes/AV.pdf)

## 唯一的对称 theta 与直线接触

取 \(f\) 的整辛基 \((v_0,v_1,v_2,v_2+v_3)\)。对称主线丛对应模二二次精化

\[
q(p,q')=p^{\mathsf T}q'+a^{\mathsf T}p+b^{\mathsf T}q',
\qquad a,b\in(\mathbb Z/2)^2 .
\]

在辛基的四个向量上比较 \(q\circ R=q\) 即可，因为两边的极化相同。十六个特征中唯一解为 \((a;b)=(1,1;1,0)\)，且 \(a^{\mathsf T}b=1\)。所以唯一 \(R\) 不变的对称主线丛 \(L\) 的 theta 特征为奇，唯一有效除子 \(\Theta\) 经过 0。 [Birkenhake–Lange，*Complex Abelian Varieties*，第 2 版，第 2–3 章](https://doi.org/10.1007/978-3-662-06307-1) · [DLMF §21.3](https://dlmf.nist.gov/21.3)

每个不可约曲线 \(C\) 满足 \(C^2\ge0\)，由格的平方零排除与 Hodge 指标可知 \(C^2\ge2\) 且 \(f\cdot C\ge2\)。因 \(f\cdot\Theta=2\)，\(\Theta\) 不可约且约化。伴随公式给 \(p_a(\Theta)=2\)。若它奇异，正规化的亏格至多为 1。阿贝尔簇上无有理曲线，且椭圆曲线到阿贝尔簇的非恒定映射的像为椭圆子簇的平移，和简单性矛盾。因此 \(\Theta\) 光滑且亏格为 2。其带基点 \(W=0\) 的嵌入诱导满射 \(j:\operatorname{Jac}(\Theta)\to X\)。设 \(j\) 的度为 \(d\)。它是 有限 étale 同源，拉回 \(\Theta\) 是 \(d\) 个核平移给出的 Abel 曲线。每张 Abel 曲线的平方为 2，由 Jac 上的伴随公式可得。将拉回与原 Abel 曲线相交，再用投影公式，得 \(2d=\Theta^2=2\)。因此 \(j\) 是带极化的同构。 [Milne，*Jacobian Varieties*，§2、§6](https://www.jmilne.org/math/xnotes/JVs.pdf)

限制到 \(\Theta\) 的不变一形式给出完整的典范线性系。把每一点的切线平移到 \(T_0X\)，所得 Gauss 映射就是亏格二的典范二重覆盖。反演在不变一形式上作用为负，故它在典范映射的底上作用平凡，在 \(\Theta\) 上是超椭圆对合。因 \(W\) 被反演固定，它是 Weierstrass 点。\(R\) 在 \(\Theta\) 上有阶 5，因为 \(\Theta\) 生成其 Jacobian。它在典范底 \(\mathbb P^1\) 上仍有阶 5，因为模掉的甲板群只有阶 2。六个分支点于是由一个固定分支点和一个五点轨道组成。取固定分支点 \(W\) 在无穷远，另一个底空间固定点在 0，并缩放五点轨道，就得到

\[
y^2=1+x^5,\qquad R^*x=\zeta^k x,\qquad R^*y=y,\qquad
\zeta=e^{2\pi i/5},\quad k\not\equiv0\pmod5 .
\]

这里 \(y\) 的负号提升有阶 10，阶 5 的作用选正号。 [Hartshorne，*Algebraic Geometry*，第四章 §5](https://doi.org/10.1007/978-1-4757-3849-0)

在无穷远取形式参数 \(u\)，使 \(x=u^{-2}\)，\(y=u^{-5}(1+u^{10})^{1/2}\)。用全纯一形式 \(x\,dx/y\)、\(dx/y\) 的积分作原点中心的 Lie 坐标 \(t,s\)。它们沿 Abel 曲线的展开为

\[
t=-2u+\frac{u^{11}}{11}+O(u^{21}),\qquad
s=-\frac{2}{3}u^3+\frac{u^{13}}{13}+O(u^{23}),\qquad
s=\frac{t^3}{12}+O(t^{13}).
\]

因此 \(V=T_W\Theta\) 对应 \(s=0\)，直 Lie 线与 \(\Theta\) 的局部交数**恰为 3**。在标记中也可指定这个方向。设 \(w_a=\sum_{j=0}^4\zeta^{-aj}v_j\)。由 \(f(v_0,v_j)=(0,0,1,-1,0)_j\) 得 \(f(w_a,\bar w_a)=10i\sin(4\pi a/5)\)。正定 \(f\) 选出 \(T^{1,0}_0X\) 上的权 \(a=1,3\)。从 \(s(t)\) 的非零立方项和 \(R\) 不变性得法向权是切向权的三倍模 5。故切向权为 1，法向权为 3，且 \(V=\mathbb C w_1\)（在复化切空间的 \(T^{1,0}\) 表示中）。上面的曲线方程因而有 \(k=3\)。

令 \(Z\) 为沿 \(\exp(V)\) 的四阶喷射，完成局部理想是 \((s,t^4)\)。平移除子 \(\Theta+b\) 若包含 \(Z\)，必须经过 0，且在该处的切线必须是 \(V\)。这等价于 \(-b\in\Theta\) 的 Gauss 像是 \(V\)。\(V\) 是 Weierstrass 分支值，纤维在几何点上只有 \(W\)。因此 \(b=0\) 是唯一候选。接触阶为 3，故该除子也无法包含 \(Z\)。这排除了实际面积界内**所有**非零有效除子。

## 非约化 Serre 扩张与五阶提升

指数图表中的 \((s,t^4)\) 包含极大理想的四次幂。在复光滑代数曲面上，解析局部环与代数局部环在每个有限阶极大理想商相同。于是可直接取代数局部环到 \(\mathbb C[t]/(t^4)\) 的满射的核，得到支撑在 0 的代数闭子概形 \(Z\)。完成后两生成元是正则序列，忠实平坦完成反映局部完全交性质。由 \(R^*(t,s)=(\zeta t,\zeta^3s)\) 和反演 \((t,s)\mapsto(-t,-s)\)，两个自同构均保 \(Z\)。下文的扩张在代数范畴中构造。解析化与后续全纯丛解释由 GAGA 比较。 [Serre，*Géométrie algébrique et géométrie analytique*](https://www.numdam.org/item/AIF_1956__6__1_0/)

\(L=\mathcal O_X(\Theta)\) 从不变除子得到 \(C_5\) 与反演可交换的线性化。先调字符，使两者在 0 的纤维作用都平凡。对原点的任一局部非零框取有限群平均，得到不变单位框。以下给 \(L\) 再乘一个 \(C_5\) 字符，仍可用这个框读出权。由 Riemann–Roch 和 Kodaira 消没，\(\dim H^0(L^2)=4\)。二阶 theta 函数 \(\theta[\sigma/2,0](2z\mid2\Omega)\)（\(\sigma\in\{0,1\}^2\)）是 \(L^2\) 的四个截面。它们按实周期 Fourier 指标的模二类独立，且在原点的归一化对称框中都是偶函数。该性质在任何归一化对称框中成立，因为换框因子是偶单位。因此在 \(Z\) 上的取值落在 \(\langle1,t^2\rangle\)。 [DLMF §21.2–21.3](https://dlmf.nist.gov/21.2) · [Birkenhake–Lange，第 2–3 章](https://doi.org/10.1007/978-3-662-06307-1)

取值像恰是该二维空间。平方定理将 \(\Theta+b\) 和 \(\Theta-b\) 的截面乘积放入 \(H^0(L^2)\)。取 \(b\notin\Theta\) 得到原点值非零的乘积。另取 \(b\in\Theta\) 且其 Gauss 像异于 \(V\)，两个因子都在原点简单横截直线，乘积沿直线恰为二阶消失。由于 \(K_X\) 有全局处处非零的常系数框，以上结论也用于 \(K_X L^2\)。\(Z\) 的唯一长度三子概形为截去 \(t^3\) 的商。若截面在它上为零，则其 \(1,t^2\) 两项都为零，故在 \(Z\) 上也为零。这就是此非约化 \(Z\) 的 Cayley–Bacharach 条件。 [Milne，第一章 §5 的平方定理](https://www.jmilne.org/math/CourseNotes/AV.pdf)

由 \(0\to I_Z\to\mathcal O_X\to\mathcal O_Z\to0\) 和 \(H^1(L^{-2})=0\)，得到

\[
0\longrightarrow \operatorname{Ext}^1(I_Z,L^{-2})
\longrightarrow \operatorname{Ext}^2(\mathcal O_Z,L^{-2})
\longrightarrow H^2(L^{-2}).
\]

Serre 对偶将第二个箭头识别为 \(H^0(K_XL^2)\to H^0(Z,K_XL^2|_Z)\) 的对偶。取 \(\eta=dt\wedge ds\) 和 \(L^2\) 的单位框，将 \(K_X L^2|_Z\) 写成 \(\mathbb C[t]/(t^4)\)。令 \(\lambda_3\) 取 \(t^3\) 系数。它消去偶取值像，给出一个全局 Ext 类。局部 Koszul 对偶把 \(\operatorname{Ext}^2(\mathcal O_Z,L^{-2})\) 写成该局部代数上的秩一自由模。其留数配对在所选坐标中为 \((a,b)\mapsto[t^3](ab)\)，差一个可由 Koszul 取向固定的符号。\(\lambda_3\) 对应单位，且与 socle \(t^3\) 的配对为 1。用 \((s,t^4)\) 的一条 Koszul 关系表示局部扩张，单位系数可消去一个生成元，得到秩二局部自由模。因此相应扩张在 0 处自由，别处是两条线丛的局部分裂扩张。 [Huybrechts–Lehn，*The Geometry of Moduli Spaces of Sheaves*，第 2 版，Thm. 5.1.1](https://doi.org/10.1017/CBO9780511711985)

用拉回约定记权。\(K_X\) 的框 \(\eta\) 权为 4。给 \(L\) 乘字符 \(\zeta^a\) 后，\(t^j\eta\) 乘 \(L^2\) 的框的权为 \(j+4+2a\)。\(\lambda_3\) 在对偶空间不变当且仅当 \(3+4+2a=0\bmod5\)，唯一解 \(a=4\)。于是所选类在端点 \(L^{-1}\) 与 \(LI_Z\) 取相反线性化时不变。有限群在 \(\mathbb C\) 上的取不变量函子由平均而正合，因而不变 Ext 类给出等变短正合列

\[
0\longrightarrow L^{-1}\longrightarrow E\longrightarrow LI_Z\longrightarrow0 .
\]

张量 \(L\) 后，左箭头给出 \(E\otimes L\) 的等变截面，其零概形为 \(Z\)。两端的字符相消，行列式的标准平凡化在全域为等变的，因为它在 \(X\setminus Z\) 上等变并跨有限集延拓。0 处的纤维独立核对如下。商的两个极小生成元 \(s,t^4\) 乘 \(L\) 的框的权是 \(4+3,4+4\)，即 \(2,3\bmod5\)。局部关系的权 \(4+3+4\equiv 1\) 恰是 \(L^{-1}\) 的权，单位关系给 \(E_0\) 的权 \(2,3\)。故行列式权为 0，且全局提升的五次幂为恒等。五阶基底作用使提升恰有阶 5。

## 稳定性、手征与作用

若 \(E\) 有非负 \(\omega\) 斜率的秩一饱和子层 \(M\)，则 \(M\) 是线丛。确实，\(M^{\vee\vee}\to E\) 由跨余维二延拓给出，饱和性使 \(M^{\vee\vee}/M=0\)。\(M\) 无法映到负斜率的 \(L^{-1}\)，所以合成 \(M\to LI_Z\) 非零。它给出 \(L M^{-1}\) 的截面，其有效除子包含 \(Z\)，且面积至多为 \(f\cdot\omega\)。前面的面积与 Gauss 映射论证排除了这样的除子。这证明 \(E\) 对**实际** \(G_0\) 的 Kähler 类斜率稳定。由扩张的 Chern 特征

\[
c_1(E)=0,\qquad \int_{\rm complex}c_2(E)=\operatorname{length} Z-f^2=4-2=2 .
\]

Uhlenbeck–Yau 定理给出光滑 Hermitian–Einstein 联络。固定平凡行列式的单位度量，稳定性使该 Hermitian 度量唯一。等变提升保持行列式平凡化和底层 Kähler 度量，所以保持这个度量和所得联络。稳定性排除真平行子丛。行列式联络平凡，曲率是本原 \((1,1)\) 型，在复取向下反自对偶。换回物理取向后，\(*_{\rm phys}F_A=F_A\)，且 \(\int_{\rm phys}\operatorname{ch}_2(E)=2\)。 [Uhlenbeck–Yau 主定理](https://doi.org/10.1002/cpa.3160390714)

固定该联络，令 \(D^+\) 为原物理约定的正到负手征 Dirac 算子。对 \(E\) 或 \(E^\vee\) 张量任意平坦酉线及任一自旋结构，负手征 Weitzenböck 曲率项为零。\(D^-\) 的核由平行截面组成。平坦自旋及平坦线只给和乐乘标量，一个非零平行截面便会产生味和乐不变线，与不可约性矛盾。平坦四环面有 \(\widehat A=1\)，平坦线的有理 Chern 特征为 1，且对偶保持二阶 Chern 特征。故 \(\operatorname{ind}D^+=2\)，核为 \((2,0)\)。这逐个适用于只感受平坦标量和乐的七个标准模型权。这里计的是连续算子的完整核，\(C_5\) 固定子空间的计数另需指定自旋与平坦线的提升。任意平坦线均可用于核计数，只有 \(R\) 不变的平坦字符能在同一扭转扇区实现这个旋转作用。 [Atiyah–Singer，*The Index of Elliptic Operators III*](https://annals.math.princeton.edu/1968/87-3/p07) · [固定实验的手征约定](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-native-nonabelian-instanton-three-modes.md#4-两手征核应力和味稳定子)

沿用 \(-\operatorname{tr}_{\mathbb C^2}\) 且令 \(\mathcal{YM}=\|F\|^2\)。正荷 \(q\) 扇区有 \(\mathcal{YM}=8\pi^2q+2\|F^-\|^2\)。此自对偶解在荷二扇区达绝对最小 \(16\pi^2\)，且欧氏应力逐点为零。同一归一化下任何荷三自对偶解的作用为 \(24\pi^2\)，故作用比为 \(2/3\)。该比较要求允许两个拓扑扇区。固定三荷的光滑联络变分保持 Chern 数，荷二解位于另一个丛上。依赖和乐的 Wilson 权重 \(B[A]\) 与完整主作用需要各自的比较论证。 [固定秩五 Wilson 动能](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md#经典作用与适用范围)

## 约化五步轨道与原四问

若 Serre 输入限定为一个约化的自由五步轨道，例如 \(\{\tau v_j\bmod\mathbb Z^4:0\le j<5\}\) 且 \(0<\tau<1\)，轨道含五个互异点。因为每个 \(v_i-v_j\) 都是本原整向量，任意相等都会迫使 \(\tau\in\mathbb Z\)。在同一 \(f\) 与扩张形式下，凡是该输入成功给出的向量丛，其荷必为 \(5-f^2=3\)。含五点的轨道的平坦极限也保长为 5。本见证使用固定原点上长度为 4 的非约化概形，落在允许任意等变 Serre 数据的范围。三荷在约化自由轨道构造中来自对长度的约束。固定约化轨道的取值、局部自由和稳定性仍需针对该轨道验证。

这个反例排除以本连续味模型的 \(C_5\) 等变性和普通迹 Yang–Mills 极小条件普遍选出三代。第二问还要求同一主联络给出物理扇区或数据的选择，以及严格局域、无加倍的相互作用手征格点实现。规范与希格斯阈值、味谱与质子选择定则、四维洛伦兹引力与暗能量仍各需从该主联络无事后拟合地导出。原四问维持 \(0/4\)。 [《量子计算的几何直觉》§33.9 四问](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [《Omega 统一》第十五章](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md)

## 精确复算

在本目录运行以下命令。脚本核对四个本地源文件的 SHA-256，复用现有有限矩阵函数，并用整数、有理数和模五运算检查原生几何、主特征、斜率候选、Abel 展开、socle 配对、端点字符及荷。光滑性、代数扩张、稳定性与 Hermitian–Einstein 联络由上述书面论证给出。Python 3.12.13 实跑退出 0，标准错误为空。含末尾换行的 429 字节标准输出 SHA-256 为 `52212786c5fc9885143523b706ec64251f49b7318aee10cd1b38486aa89c8a5b`。 [复算程序](ch39-four-jet-weierstrass-cyclic-charge-two.py)

~~~sh
python3 -B ch39-four-jet-weierstrass-cyclic-charge-two.py
~~~
