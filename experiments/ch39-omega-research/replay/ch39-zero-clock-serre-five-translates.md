# 原双钟在五步环面上选取荷三 Serre 支撑

在固定的标记环面 \(X_-=\mathbb R^4/\mathbb Z^4\) 上，取第一钟角色 \(x\) 同时作五步的共同缩放和沿第一标记步的平移。所得五点
\[
 z_i=x(E_1+d_i)\pmod{\mathbb Z^4},\qquad
 (d_1,\ldots,d_5)=(E_1,E_2,E_3,E_4,-E_1-E_2-E_3-E_4)
 \tag{1}
\]
在前五枚实际正非平凡黎曼零点上均满足三个条件。任取四点评价 \(H^0(2L)\) 得到同构，任一主极化平移至多含三个支点，五个支点在短椭圆商上的像全异。把共同位移改为第二钟 \(yE_1\) 也得到同样的五个编号见证。两种选择在计重零点编号中的成功自然密度均为一。整数步直接取模时五点重合。共同缩放后若把中心固定在原点，第一组四点评价仍因标记反转而退化，且前五枚零点的另外四组评价均可逆。

标记、度量、物理取向和带荷表示取自固定秩五实验。主极化、反向复结构、稳定性判据和荷三 Hartshorne–Serre 扩张沿用题定的 $0f1564476$ 构造。本文为该扩张选取五点，并继续使用其普通迹 Yang–Mills 作用。复算按 SHA-256 核对本地实验输入。[秩五源文 b4268aef](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [同提交源复算](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py) · [c93ba236 的先验荷三见证](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-native-nonabelian-instanton-three-modes.md#5-独立的可约-su2-块见证) · [五点 Serre 扩张](ch39-metric-serre-three-charge-self-dual-bundle.md)

## 1. 壳角、标记与短纤维

设 $E_j$ 是标记的周期基，$e^j$ 为其对偶。角按周计，取半径平方 $867$ 的完整非负整点壳及其弦长平方 $d=244,724,804$。
\[
 \theta_d=\arccos(1-d/1734),\qquad
 (x,y)(\gamma)=\frac{\gamma}{2\pi}(\theta_{724}-\theta_{244},\ \theta_{804}-\theta_{244})
                  \pmod{\mathbb Z^2}.
\]
三弦可取共同端点 $(1,5,29)$，另外三端点依次是 $(13,13,23),(13,23,13),(23,13,13)$。程序枚举整个十九点壳并核对距离。式 (1) 用原第一钟的整字符 $(1,0)$，变体的位移用 $(0,1)$。尺度没有额外常数或拟合因子。因为 $E_1+d_i$ 均为整向量，给 $x$ 加一周不改变 (1)。同理适用于 $yE_1+xd_i$。两种公式始终共用一枚零点。沿 $E_1$ 平移是相对于已有标记作出的模型选择。[原双钟、周期约定和标记五步](ch39-zero-clock-native-twist-crossing.md#整格拉回与等变性) · [原壳和三弦](用二十七和十六的通带记录识别十九点整数壳与三条弦.md)

对任意共同位移 $t$，五点 $t+s d_i$ 在 $s\in\mathbb Z$ 时重合，任一四点评价的秩至多一。在 $s\notin\mathbb Z$ 时，它们两两不同，因为每对 $d_i-d_j$ 都有一个坐标等于 $\pm1$。记 $f=e^{12}-e^{34}$、$h=e^{13}-e^{24}$。原构造的斜率界内只有一个可能的椭圆纤维类
\[
 f-h=(e^1-e^4)\wedge(e^2-e^3).
\]
对应的商投影可用实周坐标 $p(r)=(r_1-r_4,r_2-r_3)\bmod\mathbb Z^2$ 表示。五步在商中的整提升是 $(1,0),(0,1),(0,-1),(-1,0),(0,0)$。所以第 1 点和第 5 点的商差是 $(s,0)$，只要 $s\notin\mathbb Z$，就没有一条纤维含全部五点。当 $2s\notin\mathbb Z$ 时五个商点全异。当 $s=1/2\bmod 1$ 时，商格取模给出三个商点，每条纤维至多含两个支点。前五枚零点的 $x$ 区间均严格避开 $0,1/2,1$，程序逐对核对商差的非整性。[短纤维分类和实际 Kähler 面积](ch39-metric-serre-three-charge-self-dual-bundle.md#2-五点需要避开的除子)

## 2. 固定极化代表与反转障碍

取整辛基 $(E_1,E_3,E_2,-E_4)$，在此基写坐标 $(a,b)$，其中 $a=(r_1,r_3)$、$b=(r_2,-r_4)$。令 $c=(3-\sqrt5)/2$。用原构造的 $G_0$、反向复结构和 $f$ 得到
\[
 X_-\simeq\mathbb C^2/(\mathbb Z^2+\tau\mathbb Z^2),\qquad
 u=a+\tau b,\qquad
 \tau=\begin{pmatrix}-c+i&ic\\ic&c+i\end{pmatrix}.
 \tag{2}
\]
原构造的归一 Kähler 形式在标记基中为
\[
 \omega=\tfrac12(1+1/\sqrt5)f+\tfrac12(1/\sqrt5-1)h .
\]
复结构矩阵为 $I=-G_0^{-1}\omega$，这里二形式按反对称矩阵表示。程序将原结构换到上述整辛基，在 $\mathbb Q[c]/(c^2-3c+1)$ 检查 $[1,\tau] I=i[1,\tau]$。$\operatorname{Im}\tau$ 的特征值是 $1\pm c>0$。[原复结构及 Riemann 形式](ch39-metric-serre-three-charge-self-dual-bundle.md#1-复结构与主极化)

取标准零特征 theta 线丛为 $L$，所以 $c_1(L)=f$。这固定了原 Serre 构造中同一主极化整类的线丛代表。$2L=L^{\otimes2}$ 的四个二阶 theta 截面可写作
\[
 Q_\epsilon(u)=\sum_{\substack{k\in\mathbb Z^2\\k\equiv\epsilon\ (2)}}
 e^{\,\pi i k^{\mathsf T}\tau k/2+2\pi i k^{\mathsf T}u},
 \qquad \epsilon\in(\mathbb Z/2)^2 .
 \tag{3}
\]
这些函数在 $u+a+\tau b$ 处相对 $u$ 共享因子
$\exp(-2\pi i b^{\mathsf T}\tau b-4\pi i b^{\mathsf T}u)$，其中 $a,b$ 为整向量。四组 Fourier 频率互不相交，故线性无关。由 $h^0(2L)=4$ 得到一组基。[标准 Riemann theta 变换公式，DLMF §21.3](https://dlmf.nist.gov/21.3) · [原扩张的截面维数](ch39-metric-serre-three-charge-self-dual-bundle.md#3-构造扩张并检查实斜率)

标记反转 $R(r_1,r_2,r_3,r_4)=(r_4,r_3,r_2,r_1)$ 保持 $G_0,f,h$，因此在 (2) 中是全纯变换。记 $K=\begin{psmallmatrix}0&-1\\1&0\end{psmallmatrix}$。反转在辛坐标写为 $(a,b)\mapsto(Kb,-Ka)$，在复坐标写为 $u\mapsto-\tau K u$，其中 $\tau K\tau=-K$。对 (3) 作泊松求和可得
\[
 Q_\epsilon(-\tau K u)=
 e^{-2\pi i(Ku)^{\mathsf T}\tau(Ku)}
 \sum_{\delta\in(\mathbb Z/2)^2}
 S_{\epsilon\delta}Q_\delta(u),\qquad
 S_{\epsilon\delta}=\tfrac12(-1)^{\epsilon_1\delta_2+\epsilon_2\delta_1}.
 \tag{4}
\]
具体地，对 $g(v)=e^{\pi i v^{\mathsf T}\tau v/2+2\pi i v^{\mathsf T}(-\tau Ku)}$ 按模二留一个余类，得到 $\frac14\sum_\ell(-1)^{\ell^{\mathsf T}\epsilon}\widehat g(\ell/2)$。高斯 Fourier 变换的常数为 $\det(-i\tau/2)^{-1/2}=2$，其解析分支可沿 $c$ 从 $0$ 连续延拓。令 $k=K\ell$ 后，关于 $k$ 的指数正是 (3) 的指数，公共因子和奇偶字符给出 (4)。于是 $S^2=1$ 且 $\operatorname{tr}S=2$，负特征维数为一。

纯缩放的前四点按 $R$ 分成两对 $(1,4)$ 和 $(2,3)$。从每对的两行可分离出正负特征投影，故四行的张成维数至多 $2+1=3$。同一障碍适用于任意在环面上被 $R$ 固定的共同位移。前五枚实际零点的纯缩放在其余四组评价上均有非零行列式，因此其五点评价秩为四，唯一的线性依赖支撑在前四点，不能用于原构造所需的五处均非零的扩张类。

## 3. 逐枚认证四点评价

复用第一枚零点的已发表高度护栏，另外四枚使用下表的相邻二进有理端点。每行的闭区间为 $[j/2^b,(j+1)/2^b]$。FLINT 的完整临界带计数在两端为 $(n-1,n)$，且 Hardy $Z$ 严格异号，因此每个区间恰有第 $n$ 枚简单零点且它在临界线上。随后将整个高度区间送入壳角公式和评价算术。[首枚护栏及证明](ch39-first-zero-traceless-flat-completion.md#零点编号和有限整数搜索) · [复用的 Hardy \(Z\) 实现](ch39-four-high-magnetic-targets.py) · [FLINT 零点计数接口](https://flintlib.org/doc/acb_dirichlet.html#c.acb_dirichlet_zeta_nzeros)

| $n$ | $b$ | $j$ |
| ---: | ---: | ---: |
| 1 | 144 | 315214903837090054196991144341761833617343424 |
| 2 | 100 | 26648601166110392474335290578216 |
| 3 | 100 | 31705028623694443504537153248418 |
| 4 | 100 | 38568112482815338705576053896806 |
| 5 | 100 | 41750150590251285849308741281942 |

用 $\lvert b_j\rvert<1/2$ 的代表计算 (3)，且每行乘以正因子 $\exp(-2\pi b^{\mathsf T}(\operatorname{Im}\tau)b)$。它把每项的模长写成
\[
 \exp\!\left(-\tfrac{\pi}{2}(k+2b)^{\mathsf T}
                 (\operatorname{Im}\tau)(k+2b)\right).
\]
令 $q(j)=\max(|j|-1,0)$。因为 $1-c>1/2$ 且 $\pi/4>\log2$，上式至多 $2^{-q(k_1)^2-q(k_2)^2}$。取每轴 $-8,\ldots,8$ 的项。完整一维和 $\sum_j2^{-q(j)^2}<5$，而 $|j|>8$ 的和小于 $2^{-62}$，因为 $\sum_{r\ge8}2^{-r^2}<2\cdot 2^{-64}$。对两轴并用此界，每个二阶 theta 余尾小于 $10\cdot 2^{-62}<2^{-58}$。程序给每项和的实部、虚部都加半径 $2^{-58}$，再在 192 位 Arb 复球算术中求行列式。只需严格正的模下界，结果与行归一化和提升选择无关。

下表每格是对应五点中四阶子式模的共同严格下界。纯缩放列仅统计排除 $\{1,2,3,4\}$ 后的四个子式。两个平移列均统计全部五个子式。

| 实际零点 | $x d_i$ 的其余四个 | $xE_1+x d_i$ 的全部五个 | $yE_1+x d_i$ 的全部五个 |
| ---: | ---: | ---: | ---: |
| 1 | 0.00021 | 0.00018 | 0.00026 |
| 2 | 0.78 | 0.15 | 0.09 |
| 3 | 0.68 | 0.18 | 0.21 |
| 4 | $1.1\times10^{-11}$ | $7\times10^{-12}$ | $2\times10^{-8}$ |
| 5 | 0.018 | 0.023 | 0.007 |

任一 $f$ 类有效除子 $D$ 满足 $\mathcal O(D)\simeq L\otimes P$，其中 $P\in\operatorname{Pic}^0(X_-)$。由于 $L$ 是主极化，$L\otimes P^{-1}$ 是 $L$ 的一个平移，也有非零截面。二者的截面相乘得到 $2L$ 的非零截面，且在 $D$ 上消失。若 $D$ 含四个支点，便与这四点的满秩评价矛盾。故在正结果中，任一主极化平移至多含三个点，再加上第 1 节的短纤维判别，满足原斜率界要求的全部除子回避条件。[原低面积除子分类](ch39-metric-serre-three-charge-self-dual-bundle.md#2-五点需要避开的除子)

## 4. 受限钟像中的存在范围

式 (1) 通过圆周参数 $x$ 实解析地映入 $X_-^5$。每个四点评价行列式在局部平凡化中是实解析函数，换平凡化只乘以处处非零的因子。第 3 节在第一枚实际零点上证明每个行列式均有非零值。连通性与实解析恒等定理于是保证各子式的零点都是孤立的，圆周紧致又使各零点集有限。变体 $yE_1+xd_i$ 通过连通的双钟环面实解析地映入 $X_-^5$。同一个认证给出各子式的非零值。对任一连通坐标图，局部代表的实部或虚部至少一个非恒零，其零集面积为零，故每个子式的整个零集是闭零面积集。两种公式还须排除 $x=0$，以保证互异和短纤维条件。

公开的 Weyl 判据在实际正非平凡零点的计重编号上给出双钟的无条件 Haar 等分布。其有限输入是三个壳角相位的虚二次域互异，以及每个相位有无限阶。程序按公分母 $867$ 核对三个实部分子、三个虚部根号内整数及其两两乘积的非平方性。由二次特征正交，任意非零整数混合字符在共同高度上的角频率非零。实际纵坐标的均值再由 Landau 公式和 Ford–Zaharescu 的偏线零点计数界给出。上述坏集在双钟环面上是闭零面积集，单钟情形把有限集乘以完整的另一钟圆。坏集的边界也是零面积，故两种公式的成功编号自然密度均为一。有限验证点落在各自的受限钟像内。[公开的逐字符论证](ch39-actual-zero-native-gauge-threshold-resonance-density.md#haar-面积就是实际编号密度) · [Landau 公式和偏线计数界，Ford–Zaharescu](https://arxiv.org/pdf/math/0405459v2)

## 5. 连续三代与复算

对任意上述成功的五点集 $Z$，原扩张
\[
 0\longrightarrow L^{-1}\longrightarrow E\longrightarrow L I_Z\longrightarrow0
\]
有局部自由的秩二中间项及平凡行列式。每个非负斜率的秩一饱和子层都将给出一个面积至多 $L\cdot\omega$ 且含 $Z$ 的除子，已由上文排除。故 $E$ 对原度量的 Kähler 类稳定。按原构造的联络和取向约定，得到荷三、不可约、自对偶的 $SU(2)$ 连续联络。每个带荷权可附加其平坦超荷字符，基本和对偶、全部 16 种自旋结构均有手征核 $(3,0)$。对固定的成功支撑及其联络，原定性谱隙结论覆盖全部平坦酉扭转。第 39 章四项第一性原理问题均仍开放，本实验的验收范围是连续联络的五点输入及其三重手征核。[原稳定性、手征与谱隙证明](ch39-metric-serre-three-charge-self-dual-bundle.md#4-原定向下的联络手征与作用) · [第 39 章 §33.9](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [《Omega 统一》§15.3](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#153-四座精炼的开放问题路标)

在本复算目录用 Python 3.12 与 python-flint 0.9.0 运行。[复算程序](ch39-zero-clock-serre-five-translates.py)

~~~sh
python3 -B ch39-zero-clock-serre-five-translates.py
~~~
