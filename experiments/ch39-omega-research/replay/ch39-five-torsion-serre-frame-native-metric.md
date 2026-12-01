# 原五步度量的五点 Serre 构造可以在二阶扭点上完成

在标记环面 \(A=\mathbb R^4/\mathbb Z^4\) 上沿用 \(G_0=I_4-J_4/5\)，以及五点 Serre 构造的反向复定向和主极化 \(f=e^{12}-e^{34}\)。五个一般复点可以换成五个明确的扭点。对任一对称的 \(c_1(L)=f\) 线丛，下列两行各自给出五个点，其中四位串 \(v\) 表示标记坐标 \(v/N\bmod\mathbb Z^4\)。任取四点，对 \(H^0(A,L^{\otimes2})\) 的取值均满秩。五点也避开所有可能破坏斜率稳定性的共同除子。

| 网格 | 按使用顺序列出的点 | 验证 |
| --- | --- | --- |
| \(A[2]\) | \(0000,\ 0001,\ 0010,\ 0100,\ 1001\) | theta 特征奇偶性和模二计算 |
| \(A[5]\) | \(0000,\ 1004,\ 0140,\ 0001,\ 0010\) | 交数和五个有尾项界的区间行列式 |

\(N=2\) 是整个 \(A[N]\) 中容纳这种五个互异点的最小正整数阶。五阶网格还有一个与具体坐标无关的逐点选择证明。这里的有限选点接在已发表构造的实斜率分类之后。原先的秩五共振模型提供标记、度量与物理约定，较早的荷三见证提供同一实验线索。[五点构造 0f1564476](https://github.com/the-omega-institute/trureturing-experiments/blob/0f1564476fa933b56098ee0c4de10c62b9758e5e/experiments/ch39-omega-research/replay/ch39-metric-serre-three-charge-self-dual-bundle.md) · [b4268aef 固定源文](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [同提交复算](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py) · [c93ba236 固定见证，第 5 节](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-native-nonabelian-instanton-three-modes.md#5-独立的可约-su2-块见证)

## 主极化与扭点交数界

交数用复定向。写 \(h=e^{13}-e^{24}\)。固定证书给出 \(\operatorname{NS}(A)=\mathbb Zf\oplus\mathbb Zh\)，交矩阵为 \(\operatorname{diag}(2,-2)\)。在原度量的 Kähler 类 \(\omega\) 上，非零有效除子满足 \(D\cdot\omega\le f\cdot\omega\) 时，其类只能为 \(f\) 或 \(f-h\)。类 \(f\) 的有效除子恰为唯一 theta 除子 \(\Theta\in |L|\) 的各平移。类 \(f-h\) 的有效除子恰为椭圆商 \(p\) 的单纤维。标记坐标下，\(p\) 的底层实环面映射为

$$
p(x)=(x_1-x_4,\ x_2-x_3)\pmod{\mathbb Z^2}.
$$

该整格映射满射，核连通。其两个坐标的一形式楔积为 \(f-h\)，因而与固定证书的椭圆商相符。在 \(A[N]\) 上用模 \(N\) 的两个坐标判定共纤维，每条含有扭点的纤维恰有 \(N^2\) 个 \(N\) 阶网格点。[原构造 §2 的斜率分类](ch39-metric-serre-three-charge-self-dual-bundle.md#2-五点需要避开的除子) · [固定整格复算](ch39-metric-serre-three-charge-self-dual-bundle.py)

丰沛性给每个不可约曲线 \(C\) 的 \(f\cdot C>0\)。格的交矩阵给 \(f\cdot C\in 2\mathbb Z\)，特别排除 \(f\cdot C=1\) 的椭圆曲线。若 \(\Theta\) 有两个分量或有重分量，总交数 \(f\cdot\Theta=2\) 将迫使出现交数为 1 的分量。这样的分量在阿贝尔曲面上有 \(C^2\ge0\)，由平移适当相交可见。Hodge 指数给 \(C^2\le(f\cdot C)^2/f^2=1/2\)，故 \(C^2=0\)。伴随公式给算术亏格 1，复环面没有有理曲线，于是 \(C\) 是光滑椭圆曲线，与格的奇偶性矛盾。这证明 \(\Theta\) 既不可约又约化。若 \(\Theta+a=\Theta\)，主极化同态 \(a\mapsto t_a^*L\otimes L^{-1}\) 送 \(a\) 到零。该同态是同构，所以 \(a=0\)。[Milne，《Abelian Varieties》，第一章 §10–11](https://www.jmilne.org/math/CourseNotes/AV.pdf)

对任意 \(N\ge1\) 和任意非零有效除子 \(D\)，含原点的 \(\Theta\) 平移由曲线 \(-\Theta\) 参数化。各平移不可约且互异，而有限推前 \([N]_*D\) 只有有限多个分量。故可选其中一个平移 \(T\) 和 \([N]_*D\) 无公共分量。于是 \(D\) 与 \([N]^*T\) 无公共分量，每个 \(D\cap A[N]\) 中的点在这对除子的适当交中至少贡献 1。该局部交数是光滑曲面局部环除以两条除子方程的长度。有限平坦映射 \([N]\) 的投影公式及其在 \(H^2(A,\mathbb Z)\) 上的 \(N^2\) 倍作用给出

$$
\#(\operatorname{Supp}D\cap A[N])
\ \le\ \deg\bigl([N]_*(D\cdot[N]^*T)\bigr)
\ =\ \deg\bigl(([N]_*D)\cdot T\bigr)
\ =\ N^2 f\cdot D .
$$

此界保留推前的循环重数，也适用于可约或非约化的 \(D\)。[Stacks Project，Lemma 43.22.1 投影公式](https://stacks.math.columbia.edu/tag/0B10) · [Stacks Project，§43.16 局部交重数](https://stacks.math.columbia.edu/tag/0B01)

## 五阶网格的逐点选择

Riemann–Roch 与 Kodaira 消没给 \(h^0(L^{\otimes2})=4\)。平方定理给 \(t_a^*L\otimes t_{-a}^*L\simeq L^{\otimes2}\)。固定一点，取 \(a\) 避开使该点落在 \(\Theta+a\) 或 \(\Theta-a\) 的两条曲线，所得乘积截面在该点非零。因此 \(|2L|\) 无基点，其取值给射影映射 \(\kappa:A\to\mathbb P^3\)。每个超平面的拉回是类 \(2f\) 的有效除子，与 \(f\) 的交数为 4。theta 平移和待避纤维与 \(f\) 的交数均为 2。[Milne，第一章的平方定理及 §11 的次数与 Riemann–Roch](https://www.jmilne.org/math/CourseNotes/AV.pdf)

1. 固定 \(z_1=0\)。取一张过 \(\kappa(z_1)\) 的超平面，从拉回之外取 \(z_2\)。
2. 对 \(u=z_2-z_1\ne0\)，同时经过前两点的 theta 平移参数可由 \(\Theta\cap(\Theta-u)\) 读出。两条互异曲线无公共分量且交数为 2，故至多两个参数。选 \(z_3\) 时避开这至多两个平移、任何包含前两点的共同 \(p\) 纤维，以及一张包含 \(\kappa(z_1),\kappa(z_2)\) 的超平面的拉回。得到三个非共线取值，前三点已排除两类共同除子。
3. 取 \(z_4\) 在前三个取值张成的超平面之外。此时四个取值射线的代表向量构成一组基。
4. 取 \(z_5\) 在这四个取值的四个三元组所张成的四张超平面之外。每张超平面至多排除 \(4N^2\) 个点，四个已用点各被计数三次，故并集至多为 \(16N^2-8\)。五点的任意四个取值线性无关。

依次使用的排除上界为 \(4N^2,\ 10N^2,\ 4N^2,\ 16N^2-8\)。下面每个数都是在该步已满足此前条件时的剩余点数下界，第三步的纤维仍用交数给出的较宽上界。

| 网格 | 总点数 | 选第二点 | 选第三点 | 选第四点 | 选五点中的最后一点 |
| --- | ---: | ---: | ---: | ---: | ---: |
| \(A[5]\) | 625 | 525 | 375 | 525 | 233 |
| \(A[4]\) | 256 | 192 | 96 | 192 | 8 |

逐点法给出有限搜索范围。若按此顺序扫描五阶余数，须判定的几何输入是取值秩、通过前两点的至多两个 theta 平移的点归属，以及由整格坐标决定的共纤维条件。下文分别给出可直接复用的五阶坐标和完全以整数验证的二阶坐标。

## 二阶格点的奇偶性证书

\(\Theta\) 的算术亏格为 2。若它奇异，其正规化亏格至多为 1。射影直线到复环面的映射恒定，因为它可提升到复向量空间。椭圆曲线到复环面的非常值映射是同态的平移，这可由提升的微分为常数看出。其像是光滑椭圆曲线且自交为 0，与 \(\Theta^2=2\) 矛盾。因此 \(\Theta\) 光滑。

选标记格的辛基 \((a_1,a_2;b_1,b_2)=(\mathbf e_1,\mathbf e_3;\mathbf e_2,-\mathbf e_4)\)，使 \(f(a_i,b_j)=\delta_{ij}\)。归一 \(a\) 周期后，记标准 Riemann theta 的零除子为 \(\Theta_0\)，其线丛 \(L_0\) 对称且 \(c_1(L_0)=f\)。对任一对称的 \(L\) 有 \(L=L_0\otimes P\)，其中 \(P\in\operatorname{Pic}^0(A)[2]\)，因为 \([-1]^*P=P^{-1}\)。因此 \(L^{\otimes2}\simeq L_0^{\otimes2}\)，同时 \(|L|\) 和 \(|L_0|\) 的除子拥有同一个平移族。

二阶点 \(v/2\) 的半特征向量是 \(\alpha=(v_2,-v_4)\)、\(\beta=(v_1,v_3)\)，对应归一坐标 \((\tau\alpha+\beta)/2\)。平移标准 theta 得到带半特征的 theta，差一个处处非零的指数因子。在定义级数中将 \(n\) 换成 \(-n-\alpha\)，得到奇偶因子 \((-1)^{\alpha^\mathsf T\beta}\)。奇特征必在零处消失。偶特征若在零处消失，其一阶导数同时为零，违反 \(\Theta_0\) 的光滑性。因此 \(\Theta_0\) 在 \(A[2]\) 上恰为

$$
B=\{v\in\mathbb F_2^4:q(v)=1\},\qquad q(v)=v_1v_2+v_3v_4.
$$

平移 \(\Theta_0+a/2\) 的二阶归属就是 \(q(v+a)=1\)。[NIST DLMF 21.2.5–6，带特征 theta 的级数与平移公式](https://dlmf.nist.gov/21.2#ii) · [NIST DLMF §21.3，对称性与拟周期性](https://dlmf.nist.gov/21.3)

脚本枚举 16 个平移块 \(B+a\)。每块有 6 点，任意两块交于 2 点。因此对任意不同二阶点 \(x,y\)，由 \(B\cap(B+y-x)\) 给出两个二阶平移含 \(x,y\)。前节的交数上界保证这两个已用尽所有复平移。表中给出的五个二阶点不全落在任何一个块内，且点 \(0000\) 与 \(0001\) 的 \(p\) 像不同，所以两个稳定性排除条件均成立。

对二阶平移参数 \(a/2\)，平方定理给零除子 \(2(\Theta_0+a/2)\) 的 \(2L_0\) 截面。表中每个条目写为 \((i,a)\)。在该行当前剩余的点里，这个截面只在第 \(i\) 点非零。使用后将该点从剩余集合剔除。逐项得到三角取值矩阵，四个对角元均非零。五行对应五个四点子集。

| 略去点号 | 按消元顺序列出的 \((i,a)\) |
| --- | --- |
| 5 | \((4,1100), (3,1101), (1,0010), (2,0000)\) |
| 4 | \((5,1100), (3,1101), (1,0010), (2,0000)\) |
| 3 | \((2,0111), (5,0011), (1,1000), (4,0000)\) |
| 2 | \((3,0111), (5,0011), (1,1000), (4,0000)\) |
| 1 | \((3,1010), (4,0010), (2,0100), (5,0000)\) |

二阶点可直接由四位余数选定，复 theta 值的非零性只用了光滑性和奇偶性。\(A[1]\) 仅有一点，因而二阶的最小性是精确的。

## 明确的五阶坐标与有界复算

开头第二行的前两点的 \(p\) 像不同。前三点在另一个椭圆商 \(p_+(x)=(x_1+x_4,\ x_2+x_3)\bmod\mathbb Z^2\) 的同一纤维上。类 \(f+h\) 的常系数实 \((1,1)\) 代表是这两个坐标的一形式楔积，秩为一，其核为有理复直线。整格上的商映射满射，纤维连通且纤维类为 \(f+h\)。不可约 theta 平移与该椭圆纤维至多有 \(f\cdot(f+h)=2\) 个交点，故前三点排除了所有 theta 平移。这样在选第四点以前就完成了两类共同除子的排除。[固定证书中的两条射线](ch39-metric-serre-three-charge-self-dual-bundle.md#2-五点需要避开的除子)

程序由固定复结构计算归一周期。用原标记坐标写 \(G_0(Iu,w)=\omega(u,w)=u^\mathsf T Ww\)，则 \(I=-G_0^{-1}W\)。设 \(I_{aa},I_{ba}\) 是辛基下 \(I\) 作用在 \(a\) 列的两个块，复线性要求 \(I_{aa}+\tau I_{ba}=i\,1_2\)。故用 \(\tau=(i\,1_2-I_{aa})I_{ba}^{-1}\)。对 \(z=a+\tau b\) 用四个二阶 theta 截面 \(s_\varepsilon(z)=\theta[\varepsilon/2,0](2z\mid2\tau)\)，\(\varepsilon\in\{0,1\}^2\)。它们有相同的 \(2L_0\) 拟周期因子，且 Fourier 频率分属四个不同的模二类，给出 \(H^0(L_0^{\otimes2})\) 的基。[NIST DLMF 21.2.5 及 §21.3](https://dlmf.nist.gov/21.2#ii)

计算中每行乘以共同非零因子 \(\exp(2\pi i b^\mathsf T\tau b)\)。令 \(m=n+\varepsilon/2\)，这一行的级数项变成

$$
\exp\!\left(2\pi i\left[(m+b)^\mathsf T\tau(m+b)+2m^\mathsf Ta\right]\right).
$$

将五阶余数改写为 \([-2,2]\) 中的代表，故每个 \(\lvert b_j\rvert\le 2/5\)。Arb 核对 \(\operatorname{Im}\tau\succ 1_2/5\) 及 \(2\pi/5>1\)，给每项模长上界 \(\prod_{j=1}^2\exp[-(\max(0,|n_j|-1))^2]\)。一维全和小于 \(3+2/(e-1)<5\)。在 \(|n_j|>R\ge1\) 的一维尾项小于 \(4e^{-R^2}\)，因为 \((k-1)^2\ge R^2+(k-R-1)\) 对 \(k\ge R+1\) 成立。二维方框以外的尾项因而小于 \(40e^{-R^2}\)。用 \(R=7\)，向每个截面的实部和虚部各加半径 \(10^{-19}\) 的误差。在 128 位区间运算下，按四点子集的字典序，五个行列式的模中心约为 \(0.01593451097,\ 0.01593451097,\ 0.01303687350,\ 0.01303687350,\ 0.005888458438\)，全部严格大于 \(1/200\)。这也逐项核对了第四点的张成空间和第五点的四张超平面条件。

## Serre 扩张的输入与结论

固定任一行的五点集 \(Z\) 后，任取四点的取值同构给 Cayley–Bacharach 条件。五点取值映射的对偶核是一维，其生成元的五个局部分量全非零。选任一非零生成元即得到局部自由扩张 \(0\to L^{-1}\to E\to LI_Z\to0\)。生成元的缩放可吸收入一端线丛的自同构。选定对称 \(L\) 时可用上述 \(L_0\) 作为确定的约定。拓扑数由 \(5-f^2=3\) 给出。任意威胁稳定性的秩一饱和子层都会给包含五点、且 \(0<D\cdot\omega\le f\cdot\omega\) 的有效除子，两行各自排除了它。[原构造 §3 的扩张与斜率证明](ch39-metric-serre-three-charge-self-dual-bundle.md#3-构造扩张并检查实斜率) · [Huybrechts–Lehn，第 2 版，Thm. 5.1.1](https://doi.org/10.1017/CBO9780511711985)

稳定丛在该度量上的 Hermitian–Einstein 联络，换回物理取向后给荷三的光滑不可约自对偶 \(SU(2)\) 联络。固定该联络，对全部 16 种自旋结构、任意平坦酉线扭转、味基本及对偶表示，连续 Dirac 的手征核为 \((3,0)\)，并有共同的定性正谱隙。计算联络的显式系数和实际谱隙数值还须求 Hermitian–Einstein 方程并对 Dirac 谱给定量证书。从十九站主联络的动力学选出该扇区及其标记量也仍待推导。有限选点处理的是第二问中的一个连续背景构造。规范与希格斯阈值、相互作用格点手征测度及三代的动力学选择、汤川与质子算符、洛伦兹引力及暗能量的原四问均保持开放。[原构造 §4 的解析结论](ch39-metric-serre-three-charge-self-dual-bundle.md#4-原定向下的联络手征与作用) · [《量子计算的几何直觉》§33.9](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [《Omega 统一》§15.3](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q1-action-and-ew)

## 复算

在 replay 目录运行第一条命令，核对固定源文件的摘要、交数预算及二阶点的三角证书。第二条命令还使用 python-flint 0.9.0 验证明确五阶坐标的全部行列式。默认入口只用 Python 标准库。解析步骤及其量词见对应证明。[复算程序](ch39-five-torsion-serre-frame-native-metric.py)

~~~sh
python3 -B ch39-five-torsion-serre-frame-native-metric.py
python3 -B ch39-five-torsion-serre-frame-native-metric.py --a5
~~~

Python 3.12.13 下每条命令各运行两次，均退出 0，标准错误为空。每条命令的两份标准输出逐字节相同。下表的 SHA-256 包含末尾换行。

| 命令 | 标准输出字节数 | SHA-256 |
| --- | ---: | --- |
| 第一条 | 657 | a94f03bf45521195a8d172ef96993dc0b8fb209e476194c5fb2a116837610fa8 |
| 第二条 | 943 | 89580cb051bd5d60aaf8c3c7fb67e25a4fe7fe9e60673d4b436db5fa0522e1d2 |
