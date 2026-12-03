# 有限黎曼零点采样的固有时 Gram 距离

设 \(t>0\) 是给定单位下的固有时，\(\nu\) 是其概率律，\(F(s)=\int e^{-st}\,d\nu(t)\)。在额外给定有限组 **精确** \(F(s_i)\) 的假设下，存在两份正概率律同样通过全部采样，并在留出的 \(F(q)\) 上有可计算的差。下文给出连续构造和有限原子实现。零点的弧相位本身只依赖于零点和弧差。在第 39 章的主联络模型里，把这些相位当成 \(F(\gamma_i)\) 或 \(F(\gamma_i^2)\) 的观测，仍需由同一微观作用证明单独的读出等式。[书中原四问](https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)

## 精确距离

令 \(x=e^{-t}\)，以 \(a_0=0\) 表示归一化，其余 \(a_i=s_i>0\) 去重。取 \(q>0\) 且 \(q\notin\{a_0,\ldots,a_N\}\)。以 \(dx\) 为积分权，设 \(V=\operatorname{span}\{x^{a_j}\}_{j=0}^N\)。记 \(D=\operatorname{dist}_{L^2([0,1],dx)}(x^q,V)\)，则

\[
D^2=\frac{1}{1+2q}\prod_{j=0}^N\left(\frac{q-a_j}{1+q+a_j}\right)^2.
\]

对任一指数表 \(A\)，其 Gram 矩阵 \(G_A\) 的第 \(i,j\) 项是 \(\int_0^1 x^{a_i+a_j}\,dx=(1+a_i+a_j)^{-1}\)。取 \(u_i=a_i,\ v_j=1+a_j\)。Cauchy 行列式给出

\[
\det G_A=
\frac{\prod_{i<j}(a_j-a_i)^2}{\prod_{i,j}(1+a_i+a_j)}>0.
\]

为核对 Cauchy 公式，可用首个枢轴消元。对 \(i,j>0\)，消元后的第 \(i,j\) 项是
\[
\frac{1}{u_i+v_j}-\frac{u_0+v_0}{(u_i+v_0)(u_0+v_j)}
=
\frac{u_i-u_0}{u_i+v_0}\frac{1}{u_i+v_j}\frac{v_j-v_0}{u_0+v_j}.
\]
提取行因子与列因子，递推到单项即可。若 \(b_j=(1+q+a_j)^{-1}\)，投影系数是 \(G_A^{-1}b\)，残差平方是 \((1+2q)^{-1}-b^\top G_A^{-1}b\)。这等于 \(\det G_{A\cup(q)}/\det G_A\)。两式相除后只留下含 \(q\) 的因子。若 \(q\) 与已知指数重合，距离为零。作为独立的有理算术检查，取 \(A=(0,1/2,3/2,4)\)、\(q=1\)，精确行消元和乘积式均给出 \(D^2=1/58800\)。[一般 Cauchy 行列式的 Mathlib 版本](https://github.com/the-omega-institute/trureturing/blob/9d2636e59eab5299077dea39f94d04b45c3b470f/D5/S3/Arith/Lattices/HilbertSmith/CauchyDeterminant.lean)

## 正概率律与留出差

令 \(r=x^q-P_Vx^q\)，令 \(r_+=\max(r,0)\)、\(r_-=\max(-r,0)\)。因 \(1\in V\)，两部分的积分相等，设为 \(m=\|r\|_1/2>0\)。这里 \(r\) 是连续函数且 \(D>0\)。在 \(0<x<1\) 上，取概率密度 \(r_\pm/m\)。取 \(a=(\log 2)/q\) 并经 \(t=a-\log x\) 推前到固有时域，得到 \(\nu_\pm\)。开区间排除了两个端点。每份律都支撑在 \(t\ge a>0\) 上，两个逆幂矩都有限。对于其 Laplace 变换之差，

\[
F_+(s)-F_-(s)=\frac{e^{-as}}m\int_0^1 x^s r(x)\,dx .
\]

所有 \(s_i\) 处的差为零。由于 \(\int x^q r\,dx=\|r\|_2^2=D^2\)，留出差满足
\[
F_+(q)-F_-(q)=\frac{2e^{-aq}D^2}{\|r\|_1}
=\frac{D^2}{\|r\|_1}\ \ge\ D>0,
\]
其中 \(\|r\|_1\le \|r\|_2\) 使用了 \(dx([0,1])=1\)。留出下界是存在性结论，数据为见证对在 \(s_i\) 处的共同值。每一行数值可选择自己的见证对。

若容许的固有时律必须是有限原子律，这些见证的 \(N\) 个采样值与留出值可逐份精确保留，各用至多 \(N+2\) 个实际有限 \(t\) 的正原子。对每份密度，取它严格为正的开集 \(U\subset(0,1)\)，以及 \(U\) 上的连续特征向量 \(v(x)=(e^{-a a_i}x^{a_i})_{i=1}^N\oplus(e^{-aq}x^q)\in\mathbb R^{N+1}\)。其中 \(a\) 是固定固有时下限，\(a_i\) 是采样指数。均值位于这些特征向量的闭凸包内。若均值在相对边界，支撑超平面在 \(U\) 上给出一个同号差，且其期望为零。密度在 \(U\) 上严格为正，连续性迫使该差在整个 \(U\) 上为零，与该平面在仿射包内为真超平面矛盾。故均值在闭凸包的相对内部，也在凸包内。在仿射维数正时，可在闭凸包内取环绕均值的满维单纯形，再以凸包点逼近各顶点，均值仍在小幅扰动后的单纯形内。维数为零时一个点即足够。Carathéodory 定理于是给出所述原子数，零权可略去。这里的有限原子律是存在性见证，域为真正的正固有时。它的 Laplace 变换是有限指数和，甚至整函数。一般连续律的变换在 \(\Re s>0\) 解析。上面的有限数据歧义在有限指数和这个较窄的类中已成立。若微观模型另有固定节点、权重或原子数上限，须按其实际约束核对识别性。

## 真实零点区间证书

采用前 19 个正虚部作采样，各作一次 \(s_i=\gamma_i\) 和 \(s_i=\gamma_i^2\)。每组测试 \(q=1\) 和同一变换下的第 20 枚留出零点。样本数 19 规定零点前缀，整个计算只依赖选定的指数。表中区间包围 \(D\)，左端严格小于相应见证的 \(F_+(q)-F_-(q)\)。

| 采样指数 | 留出 \(q\) | \(D\) 的外包区间 |
| --- | --- | --- |
| \(\gamma_i\) | \(1\) | \([0.0702804425634799,\ 0.0702804425634800]\) |
| \(\gamma_i\) | \(\gamma_{20}\) | \([1.54823117955980,\ 1.54823117955981]\times 10^{-16}\) |
| \(\gamma_i^2\) | \(1\) | \([0.275325804594697,\ 0.275325804594698]\) |
| \(\gamma_i^2\) | \(\gamma_{20}^2\) | \([1.98202126965800,\ 1.98202126965801]\times10^{-12}\) |

用 python-flint 0.9.0、FLINT 3.6.0 的 160 位球算术。先用候选零点选择 20 对十进有理端点。每个区间两端的 Hardy \(Z\) 符号严格相反。第 19、第 20 个区间分处高度 76 两侧，全部低于 78。Arb 给出的全带计重分别是 \(N(76)=19\)、\(N(78)=20\)，所以每个区间恰有一枚单重零点。这一有限编号证明无需假设黎曼猜想。将端点区间按需平方，此后用 Python 的精确有理数。每个绝对值因子 \(|q-a_i|/(1+q+a_i)\) 的符号顺序由不相交区间确定。在 \(q>a_i\) 一侧该因子随 \(q\) 增、随 \(a_i\) 减。在 \(q<a_i\) 一侧单调性相反。逐因子传播端点，最后用整数平方根向外取整。机器证书另含 \(D^2\) 区间、全部零点盒和端点符号。[python-flint 零点计数实现](https://github.com/flintlib/python-flint/blob/572c8a213a88c0f92feb1bdb938ce4622f4517fa/src/flint/types/arb.pyx) · [复算程序](ch39-proper-time-zero-gram.py) · [机器证书](ch39-proper-time-zero-gram.json)

在复算目录中安装固定版本并比对输出。

~~~sh
python3 -m pip install python-flint==0.9.0
python3 -B ch39-proper-time-zero-gram.py | cmp - ch39-proper-time-zero-gram.json
~~~

## OmegaMath 的有限运算

纯 OmegaMath 的 \(\mathtt{Omega.LagrangeSchur.scalar\_schur\_min}\) 是 \(\mathtt{FiniteRatio}\) 上的正枢轴配方和极小值恒等式。在有理指数算例中，\(G_A\) 的各元和正枢轴都是有理数，每个单枢轴消元的二元二次型满足该声明的前提。另一条当前声明 \(\mathtt{Omega.LagrangeSchur.RationalFiniteGramEnergy.rank\_one}\) 对有限的有理权 \(w\) 和高斯有理特征成立。限于实有理特征 \(v\) 时，它给出 \(w^\top(vv^\top)w=(\sum_i w_i v_i)^2\)。例如在有理算例中令 \(x=u^2\)、\(u\in\mathbb Q\cap(0,1)\)，各幂值为 \(1,u,u^3,u^8,u^2\)，逐节点 Gram 项恰处在该有限接口内。证书的 \(1/58800\) 由 Python 有理行消元复核。\(L^2\) 积分、概率律构造与零点编号的依据分别是书面推导及 Arb 区间证书。[纯 OmegaMath 的有理配方](https://github.com/the-omega-institute/omegamath/blob/c64650600c048fead65474535c97ea3586d63c28/src/OmegaMath/Matrix/LagrangeSchur/Schur.lean) · [当前纯 OmegaMath 的有限 Gram 恒等式](https://github.com/the-omega-institute/omegamath/blob/e3b902bf8b40b70d0f42abb74b1b717a74f09d14/src/OmegaMath/Matrix/LagrangeSchur/RationalFiniteGramEnergy.lean)

## 第 39 章 Q1 与 Q4 的范围

若同一作用确实导出正 Laplace 混合谱作用，四维热迹的前两项 \(a_0(t/\Lambda^2)^{-2}\) 和 \(a_2(t/\Lambda^2)^{-1}\) 分别带入 \(M_{-2}=\int t^{-2}d\nu\) 与 \(M_{-1}=\int t^{-1}d\nu\)，分别作为体积项与曲率项裸系数的权重。Tonelli 给出 \(M_{-2}=\int_0^\infty sF(s)\,ds\) 与 \(M_{-1}=\int_0^\infty F(s)\,ds\)。本证书的严格正差只针对点探针 \(F(q)\)，两个逆幂矩或其物理比值的差未由这个数值下界量化。共有标尺的推导仍需从微观作用确定固有时律或直接确定这两项积分，并论证热展开、物质阈值和重整化下如何共用该标尺。Q1 的规范交汇与 Higgs 质量、Q4 的洛伦兹自旋二传播与重整化引力读数仍需各自的推导。[谱作用与热迹的背景](https://doi.org/10.1007/s002200050126)
