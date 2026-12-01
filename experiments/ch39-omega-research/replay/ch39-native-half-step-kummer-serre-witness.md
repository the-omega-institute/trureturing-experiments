# 原生五步半周期轨道的 Kummer–Serre 证书

在标记四环面 \(A=\mathbb R^4/\mathbb Z^4\) 上，取原度量 \(G_0=I_4-J_4/5\)，并用反向取向构造相容复结构。按 \(12,13,14,23,24,34\) 排列二形式坐标，取主极化类 \(f=(0,1,-1,0,1,0)\)。设 \(v_1,\ldots,v_4\) 为原标记基，\(v_5=-\sum_{i=1}^4v_i\)。五点 \(Z=\{v_i/2:1\le i\le5\}\subset A[2]\) 满足两条条件。每个 \(\omega\)-面积不超过 \(f\cdot\omega\) 的非零有效除子都漏掉 \(Z\) 中至少一点，且 \(Z\) 的每个四点子集对 \(H^0(A,L^{\otimes2})\) 的取值均为同构，其中 \(c_1(L)=f\)。因此可以用这五个确定的点构造稳定的秩二 Serre 扩张 \(E\)，复取向下 \(\int_A c_2(E)=5-2=3\)。

标记和度量取自固定的秩五共振模型。固定实验树 \(c93ba23686a3890d7ccfe5c81ff18b636f90c038\) 的第 5 节给出同度量上以模空间存在性得到的前序秩二见证。下文从原标记矩阵重新推导 Hodge 格与面积界，再用指定的有理五点构造扩张。复算复用现有证书的行列式、外平方和 Pfaffian 算术。[固定共振源文](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md#线共轭和原三代) · [同提交源复算](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py) · [固定前序实验 §5](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-native-nonabelian-instanton-three-modes.md#5-独立的可约-su2-块见证) · [算术工具](ch39-metric-serre-three-charge-self-dual-bundle.py)

## 1. 原生 \(C_5\) 与 Néron–Severi 格

写 \(e^i=dx_i\)。物理取向为 \(e^{1234}\)。下文的曲面交数用反向取向，星号 \(*_-\) 也用反向取向。令 \(p=(1,0,0,1,0,1)\)，令 \(R\) 的四列为 \(v_2,v_3,v_4,v_5\)。于是 \(Rv_5=v_1\)，\(R^5=1\)，\(\det R=1\)，\(R^{\mathsf T}G_0R=G_0\)。\(v_1\) 是循环向量，\(R\) 的特征多项式为 \(t^4+t^3+t^2+t+1\)，故 \(\det(R-I)=5\)。\(R^*\) 在二形式上的作用可以直接由两两配对求出。

$$
(u,v,w,x,y,z)\longmapsto(x,y,u-x-y,z,v+x-z,w+y+z).
$$

固定条件恰为 \(u=x=z,\ v=y,\ w=-v\)，故固定整格为 \(\mathbb Zp\oplus\mathbb Zf\)。取 \(B\) 为物理取向下六基的楔积矩阵，取 \(K=\bigwedge^2(G_0^{-1})=\bigwedge^2(I_4+J_4)\) 为二形式内积矩阵。环面体积为 \(V=1/\sqrt5\)，所以 \(S=\sqrt5\,*_{\rm phys}=BK\) 且 \(*_-=-S/\sqrt5\)。乘法给出

$$
S^2=5I,\qquad Sp=2p-f,\qquad Sf=-p-2f,\qquad
(K|_{p,f},B|_{p,f})
=\left(5I_2,\begin{pmatrix}2&-1\\-1&-2\end{pmatrix}\right).
$$

对 \(d=ap+bf\)，结论是

$$
|d|^2=5(a^2+b^2),\qquad
\operatorname{Pf}_{\rm phys}(d)=a^2-ab-b^2,\qquad
d^2=-2\,\operatorname{Pf}_{\rm phys}(d).
$$

令 \(f_+=(f-Sf/\sqrt5)/2\)，则 \(|f_+|^2=5/2+\sqrt5\)。取 \(\omega=\sqrt2 f_+/|f_+|\) 并以 \(G_0(Iu,v)=\omega(u,v)\) 定义 \(I\)。在反向的正交余标架中，范数平方为 2 的自对偶二形式给出正交复结构，所以 \(I^2=-1\) 且复取向为反向。\(I\) 的系数恒定，故可积并下降到环面。\(R\) 保持度量、取向和 \(f\)，因而保持 \(\omega\) 并且全纯。实 \((1,1)\) 形式的反向自对偶分量正是 \(\mathbb R\omega\)。于是 \(f\) 的型为 \((1,1)\)。其两个厄米特特征值之积由 \(f^2=2\) 得正，和由 \(f\cdot\omega=\sqrt2 V|f_+|>0\) 得正。整正定 Riemann 形式给出丰沛线丛 \(L\)，\(\chi(L)=f^2/2=1\)，对应主极化 \(A\simeq\operatorname{Pic}^0(A)\)。[Birkenhake–Lange，《Complex Abelian Varieties》，Appell–Humbert 定理与极化](https://doi.org/10.1007/978-3-662-06307-1) · [Milne，《Abelian Varieties》，第一章 §2、§11](https://www.jmilne.org/math/CourseNotes/AV.pdf)

平坦度量的调和代表都是常系数，Kähler 分解保持调和性。任取有理 \((1,1)\) 类 \(d\)，其反向自对偶分量满足

$$
d-\frac{Sd}{\sqrt5}=\lambda\left(f-\frac{Sf}{\sqrt5}\right).
$$

右边至少一个坐标非零，取该坐标的比值得 \(\lambda\in\mathbb Q(\sqrt5)\)。写 \(\lambda=u+v\sqrt5\)，比较有理部得 \(d=uf-vSf\)。反过来 \(f,Sf\) 的自对偶分量都平行于 \(\omega\)。由 \(Sf=-p-2f\)，有理 \((1,1)\) 空间正是 \(\mathbb Qp+\mathbb Qf\)。\(p,f\) 的头两个坐标组成单位矩阵，所以整格是 \(\mathbb Zp\oplus\mathbb Zf\)。由 Lefschetz \((1,1)\) 定理，此整格正是 \(\mathrm{NS}(A)\) 在 \(H^2(A,\mathbb Z)\) 中的像。

若 \(b\ne0\)，\(a^2-ab-b^2=0\) 要求 \(a/b=(1\pm\sqrt5)/2\)。若 \(b=0\)，则 \(a=0\)。因此格中无非零平方零类。椭圆子曲线有正丰沛度，且由伴随公式平方为零，故 \(A\) 简单。实际也排除任何正规化属为零或一的曲线。阿贝尔簇上无有理曲线，从椭圆曲线到阿贝尔簇的非恒定态射是同态的平移，会给出一个椭圆子簇。

记 \(a_L=f\cdot\omega\)。每个非零有效除子 \(D\) 均数值有效，因为对任意曲线可以平移 \(D\) 使它们无公共分量，交数保持不变。故 \(D^2\ge0\)，其面积严格为正。Hodge 指标不等式在实际的 \(\omega\) 上给出

$$
0<D\cdot\omega\le a_L
\quad\Longrightarrow\quad
0\le D^2\le \frac{a_L^2}{\omega^2}=1+\frac{\sqrt5}{2}<4 .
$$

平方为偶数且非零，故 \(D^2=2\)。写 \(d=c_1(\mathcal O(D))\) 的常系数代表为 \(d_++d_-\)。由 \(D^2=V(|d_+|^2-|d_-|^2)\) 以及 \((D\cdot\omega)^2=2V^2|d_+|^2\)，得

$$
|d|^2=\frac{(D\cdot\omega)^2}{V^2}-\frac{D^2}{V}
\le \frac{a_L^2}{V^2}-\frac2V=5.
$$

故 \(a^2+b^2\le1\)，平方为 2 只给 \(d=\pm f\)，正面积选定 \(d=f\)。每个这类有效除子都是同一 theta 除子 \(\Theta\) 的平移。主极化同态把 \(\operatorname{Pic}^0\) 扭转变成平移，且 \(h^0(L)=1\) 由 Riemann–Roch 与 Kodaira 消没得出。[Milne，第一章 §11](https://www.jmilne.org/math/CourseNotes/AV.pdf)

## 2. 唯一不变 theta 及五点的避让

同一主极化类的对称线丛构成 \(\operatorname{Pic}^0(A)[2]\) 的挠子。对任一代表 \(L_0\)，在 \(\operatorname{Pic}^0(A)\) 中给 \([-1]^*L_0\otimes L_0^{-1}\) 取平方根即可得到对称代表。\(R^*-I\) 在二阶对偶格上可逆，因为 \(\det(R-I)=5\)。因此 \(R^*\) 在该挠子上恰有一个固定元。以下令 \(L\) 为该元，令 \(\Theta\) 为它的唯一有效除子。于是 \(R\Theta=\Theta=-\Theta\)。

任意不可约曲线 \(C\) 满足 \(C^2\ge2\)。这是有效性、交数偶性和格的无零平方性质共同给出的。对丰沛类 \(f\) 用 Hodge 指标，得到 \((f\cdot C)^2\ge f^2 C^2\ge4\)，所以 \(f\cdot C\ge2\)。将 \(\Theta\) 的各分量按重数计入 \(f\cdot\Theta=2\)，可见 \(\Theta\) 不可约而且约化。伴随公式给算术属 2。若有奇点，正规化属至多 1，与第 1 节矛盾。故 \(\Theta\) 是光滑属二曲线。

把 \(A[2]\) 用 \(\bar v\mapsto v/2\) 识别为 \(\mathbb F_2^4\)。令对称反演在线丛原点纤维上的作用归一为 \(+1\)。在 \(v/2\) 的纤维上，作用符号为 \((-1)^{q(v)}\)，且 \(q(v+w)+q(v)+q(w)=f(v,w)\bmod 2\)。这一符号可直接从 Appell–Humbert 半特征读出。写格平移因子为 \(\alpha(\lambda)\exp(\pi H(z,\lambda)+\pi H(\lambda,\lambda)/2)\)，其中 \(H\) 是相应的 Hermitian 形式。对称性给 \(\alpha(\lambda)\in\{\pm1\}\)，将 \(-v/2\) 平移回 \(v/2\) 时指数恰为零，纤维读数就是 \(\alpha(v)\)。半特征的乘法关系给上述二次细化。归一化也使该读数在 \(R\) 下不变。[Birkenhake–Lange，《Complex Abelian Varieties》，Appell–Humbert 定理](https://doi.org/10.1007/978-3-662-06307-1)

\(R-I\) 模 2 可逆，所以两个 \(R\) 不变的细化之差若为线性函数，只能为零。以下多项式的极化是 \(f\bmod 2\)，且代入 \(R(x_1,x_2,x_3,x_4)=(x_4,x_1+x_4,x_2+x_4,x_3+x_4)\) 后不变。因而纤维读数由它唯一确定。

$$
q(x)=x_1+x_2+x_3+x_4+x_1x_3+x_1x_4+x_2x_4.
$$

原点确实在 \(\Theta\) 上。\(R\) 在 \(A\) 上的固定群由 \((R-I)^{-1}\mathbb Z^4/\mathbb Z^4\) 给出，阶为 5。\(R\) 在曲线 \(\Theta\) 上的作用有阶 5，因为曲线无法逐点落在有限固定群中。对曲线商用 Riemann–Hurwitz，得 \(2=5(2g'-2)+4r\)，其中 \(g'\) 为商曲线属，\(r\) 为 \(R\) 固定点数。唯一可能是 \(g'=0,\ r=3\)。这三个点在取负下成不变集，故至少一个被取负固定。五阶固定群中唯一这样的点为原点。

在任一二阶点 \(x\) 取中心坐标，反演在底空间是 \(w\mapsto-w\)。设 \(\varepsilon\) 为反演在一维 \(H^0(A,L)\) 上的特征值，令 \(m_x=\operatorname{mult}_x\Theta\)，点在除子外时记为 0。比较截面的首个非零齐次项，得 \(\varepsilon=(-1)^{q(x)+m_x}\)。原点处 \(q(0)=0\) 且 \(m_0=1\)，故 \(\varepsilon=-1\)。由光滑性，所有 \(m_x\) 皆为 0 或 1，因此

$$
\Theta\cap A[2]=\{x:q(x)=0\}.
$$

六个零的位串为 \(0000,0011,0110,0111,1100,1110\)，所以 \(q\) 的 Arf 不变量为 1。原生五循环 \(1000\to0100\to0010\to0001\to1111\) 上 \(q=1\)。

进一步，设某个平移 \(D=\Theta+t\) 含 \(Z\)。由于 \(Z=-Z=RZ\)，\(-D\) 与 \(RD\) 都含 \(Z\)。这些除子各不可约、约化且同类。若其中之一不同于 \(D\)，它与 \(D\) 的交数为 \(f^2=2\)，五个不同的公共点却各贡献至少 1，矛盾。故 \(D=-D=RD\)，由唯一性须为 \(\Theta\)。这与原生循环上 \(q=1\) 矛盾。此论证量化于任意 \(t\in A\)。结合第 1 节，它排除了所有面积至多 \(a_L\) 的有效除子。

## 3. 任意四个 Kummer 节点不共面

简单主极化阿贝尔曲面不可分解。经典 Kummer 定理给出无基点的 \(|2L|\)，其态射 \(\pi\) 是商 \(A\to A/\{\pm1\}\) 后接到 \(\mathbb P^3\) 的嵌入。像 \(K\) 为四次曲面，\(\pi^*\mathcal O_K(1)=L^{\otimes2}\)。在 \(A[2]\) 的每一点，商的局部不变量由 \(u^2,uv,v^2\) 生成，满足 \((u^2)(v^2)=(uv)^2\)，所以这 16 个像是不同的普通二重点。其余点附近商映射为 étale 双覆盖。[Dolgachev，《Classical Algebraic Geometry》，§10.2 的 Kummer 曲面与主极化构造](https://doi.org/10.1017/CBO9781139084437)

\(K\) 中没有直线。若 \(\ell\subset K\) 是直线，取其逆像的一条不可约曲线分量 \(C\)。有限映射使 \(C\to\ell\) 满射，泛次数 \(d\) 只能为 1 或 2，因为避开有限节点后覆盖次数为 2。投影公式给 \(2f\cdot C=d\)。整数性迫使 \(d=2\) 且 \(f\cdot C=1\)，与第 2 节中每条不可约曲线 \(f\cdot C\ge2\) 的结论矛盾。

由 Kodaira 消没与 Riemann–Roch，\(h^0(A,L^{\otimes2})=4\)。对任意四点子集，取值非同构恰等价于某个非零截面在这四点消失，即其 Kummer 像共面。由 \(R^*L\simeq L\) 得到 \(|2L|\) 的射影自同构。它循环置换五点以及五个四点子集。若一个四点子集的取值降秩，则五个都降秩。此时全部五点共面，因为它们的任意四个齐次列均线性相关，故五列张成空间至多三维。

设 \(H\) 是这样的平面。\(K\) 是不可约四次曲面，故 \(H\cap K\) 是平面四次曲线。在五个节点处，局部曲面方程常数项和一次项均为零，限制到平面后依然如此，因此平面截面的五个点各有局部重数至少 2。若截面约化且不可约，其算术属为 3，每个不同奇点的 \(\delta\) 至少为 1，故至多有 3 个奇点。若截面约化且可约，无直线迫使它是两条不同的不可约二次曲线，二者各自光滑。Bézout 交数 4 给至多 4 个奇点。于是截面非约化，且无直线使其唯一可能是 \(2Q\)，其中 \(Q\) 是光滑不可约二次曲线。

令 \(D\) 是 \(\pi^{-1}(Q)\) 的约化除子。\(Q\) 的泛点避开节点，覆盖在那里 étale，所以拉回 \(2Q\) 后各分量的系数均恰为 2。节点像的有限个原像不会增加除子分量。因此 \(\pi^*(H|_K)=2D\in|2L|\)。支集是 \(\pi^{-1}(Q)\)，故 \(Z\subset D\)。由 \(\mathrm{NS}(A)=\mathbb Zp\oplus\mathbb Zf\) 无挠，\(2[D]=2f\) 给 \([D]=f\)。事实上 \(\mathcal O(D)\otimes L^{-1}\) 是二阶平坦类。\(D\) 是含 \(Z\) 的 theta 平移，与第 2 节矛盾。于是各四点取值均为同构。

## 4. 三个五循环与有限取值证书

模 2 只有原点被 \(R\) 固定，留下三个五循环。第 2、3 节的几何证明对任何 \(q=1\) 的五循环都适用。\(q=0\) 的五循环全部落在 \(\Theta\)，因而不满足避让条件。其 Kummer 像落在截面 \(2\Theta\) 对应的平面内，且 \(\pi(\Theta)\) 是该平面的一条光滑二次曲线。确实，\(\Theta\to\pi(\Theta)\) 泛次数为 2，\((2f)\cdot\Theta=4\)，所以像的次数为 2。它的任意三个不同点不共线，故每个四点子集的取值秩恰为 3。

| 循环 | \(q\) | 是否避开各个 theta 平移 | 每个四点子集的取值秩 |
| --- | --- | --- | --- |
| \(1000\to0100\to0010\to0001\to1111\) | 1 | 是 | 4 |
| \(0101\to1101\to1001\to1011\to1010\) | 1 | 是 | 4 |
| \(0011\to1110\to0111\to1100\to0110\) | 0 | 否 | 3 |

对两个 \(q=1\) 循环还有一份有限的截面证书。每个 \(\tau\in A[2]\) 给出截面 \(s_\tau\in H^0(A,L^{\otimes2})\)，零除子为 \(2(\Theta+\tau)\)。这是因为平移线丛与 \(L\) 的差在 \(\operatorname{Pic}^0(A)[2]\)。在二阶点 \(x\)，该截面的取值非零恰当 \(q(x+\tau)=1\)。对任意一组待验四点，按程序打印的 \(\tau/x\) 次序取四个截面和四个点。每一步的截面只在尚未处理的点中命中当前 \(x\)，从而取值表在任取的纤维基下为下三角，且对角元都非零。例如省去原生的 \(1000\) 时，依次用 \(0010/1111,\ 0100/0001,\ 1000/0010,\ 0001/0100\)。脚本对两个循环分别遍历五种删点，并验证全部 16 个二阶平移的避让。连续平移的避让已经由第 2 节证明。

## 5. Serre 扩张与三重连续手征核

对固定原生 \(Z\)，五点取值映射秩为 4，其对偶核是一维，且非零关系的五个分量都非零。对 \(0\to I_Z\to\mathcal O_A\to\mathcal O_Z\to0\) 应用 \(\operatorname{Ext}(-,L^{-2})\)，有

$$
0\longrightarrow\operatorname{Ext}^1(I_Z,L^{-2})
\longrightarrow\operatorname{Ext}^2(\mathcal O_Z,L^{-2})
\longrightarrow H^2(A,L^{-2}).
$$

此处 \(H^1(A,L^{-2})=0\) 由 Serre 对偶和 Kodaira 消没得出。由 \(K_A\simeq\mathcal O_A\) 与 Serre 对偶，末箭头就是五点取值的对偶。对偶核中的任一非零元给出扩张。每个点的局部环为二维正则环，极大理想有 Koszul 解 \(0\to\mathcal O\to\mathcal O^2\to\mathfrak m\to0\)。该自由扩张的类生成 \(\operatorname{Ext}^1(\mathfrak m,\mathcal O)\simeq\mathcal O/\mathfrak m\)。非零局部分量由这个类乘以局部单位得到，故扩张中间项自由。张量 \(L\) 后得到局部自由列

$$
0\longrightarrow L^{-1}\longrightarrow E\longrightarrow L I_Z\longrightarrow0 .
$$

行列式在点外全纯平凡，该平凡化及其逆跨余维二延拓。由 \(\operatorname{ch}(I_Z)=1-[Z]\)，有 \(\operatorname{ch}_2(E)=f^2-[Z]\)。在复取向下 \(\int c_2(E)=|Z|-f^2=5-2=3\)。[Huybrechts–Lehn，《The Geometry of Moduli Spaces of Sheaves》，第 2 版，Thm. 5.1.1](https://doi.org/10.1017/CBO9780511711985) · [Beauville，阿贝尔曲面的有限点 Serre 构造，第 1 页](https://arxiv.org/pdf/1512.00992v2#page=1)

若有非负斜率秩一子层，饱和后仍为非负斜率，且成为线丛 \(M\)。因为 \(M^{**}\) 嵌入 \(E\)，饱和性使支持于余维二的 \(M^{**}/M\) 为零。如果 \(M\to LI_Z\) 为零，则 \(M\to L^{-1}\) 非零，迫使 \(M\cdot\omega\le-a_L<0\)。否则得到一个 \(L\otimes M^{-1}\) 的非零截面，在全部五点消失。其有效零除子含 \(Z\)，面积为 \(a_L-M\cdot\omega\le a_L\)，与第 2 节矛盾。因此 \(E\) 在实际的实 Kähler 类 \([\omega]\) 上斜率稳定。

由 Hermitian–Yang–Mills 定理，\(E\) 的平凡行列式归一后给出不可约 \(SU(2)\) 联络，曲率为本原 \((1,1)\) 形式。它在复取向下反自对偶，在物理取向下自对偶，且 \(\int_{\rm phys}\operatorname{ch}_2(E)=+3\)。在固定的这一连续背景中，对每个自旋结构，及对 \(E\) 或 \(E^\vee\) 的每个平坦酉线扭转，Weitzenböck 恒等式把负手征核化为平行截面。平坦旋量和线扭转只给标量和乐，不可约性排除非零平行截面。指标为 \(+3\)，于是两手征核为 \((3,0)\)。[Uhlenbeck–Yau 主定理](https://doi.org/10.1002/cpa.3160390714) · [Atiyah–Singer 指标定理](https://annals.math.princeton.edu/1968/87-3/p07) · [固定实验的物理取向与手征约定 §4](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-native-nonabelian-instanton-three-modes.md#4-两手征核应力和味稳定子)

半周期 \(1/2\) 是在标记环面上选取二阶点的离散模型输入。本见证处理选点、连续稳定联络和三重指数。黎曼零点高度与双钟相位没有用于此证书，连续核的物理选择与四维相互作用手征外尔测度仍待推导。原第 39 章 §33.9 的规范与电弱、手征格点、味与质子、洛伦兹引力与暗能量四问均开放。[第 39 章 §33.9](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [《Omega 统一》§15.3](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#153-四座精炼的开放问题路标)

## 6. 复算

在本目录运行下列命令。程序只使用 Python 标准库和同目录的固定算术证书，核对源输入摘要、整数矩阵、半周期关联和 \(5-2\) 的陈数。四次曲面、局部重数、稳定性和联络结论由上文证明。这里的数学与复算均无需 theta 级数或数值取值矩阵。[复算程序](ch39-native-half-step-kummer-serre-witness.py)

~~~sh
python3 -B ch39-native-half-step-kummer-serre-witness.py
~~~

实测 Python 3.12.13，退出状态 0，标准错误为空。含末尾换行的标准输出共 916 字节，SHA-256 为 `1067841d0aeaef2288a9e1afcf6d8e0ef566e395caaea960be4db48f6a910045`。

~~~text
det(G0)=1/5; det(R-I)=5; fixed lattice=Zp+Zf; Sf=-p-2f
physical Pf=a^2-ab-b^2; norm^2=5(a^2+b^2); small square-two classes=+-f
q=0: 0000 0011 0110 0111 1100 1110
native q=1: 1000 -> 0100 -> 0010 -> 0001 -> 1111
other q=1: 0101 -> 1101 -> 1001 -> 1011 -> 1010
theta q=0: 0011 -> 1110 -> 0111 -> 1100 -> 0110
native omit 1000: 0010/1111 0100/0001 1000/0010 0001/0100
native omit 0100: 0001/1000 0010/1111 0100/0001 1000/0010
native omit 0010: 1000/0001 0100/1111 0010/1000 0001/0100
native omit 0001: 1000/0010 0100/1111 0010/1000 0001/0100
native omit 1111: 0100/0001 1000/0010 0010/1000 0001/0100
other omit 0101: 1101/1001 1011/1010 0101/1101 1001/1011
other omit 1101: 0101/1010 1001/1011 1011/1001 1101/0101
other omit 1001: 1101/0101 1011/1010 0101/1101 1001/1011
other omit 1011: 1001/1101 0101/1010 1011/1001 1101/0101
other omit 1010: 0101/1101 1001/1011 1011/1001 1101/0101
complex c2=5-2=3; physical ch2=+3
~~~
