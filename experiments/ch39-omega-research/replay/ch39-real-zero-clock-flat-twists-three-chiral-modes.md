# 原壳双钟扭转与五步环面的三个手征零模

在 $G=I_4-J_4/5$ 的有向欧氏四环面上，把固定 $003$ 联络的四分之一周平坦修饰换成半径平方 $867$ 壳层的原始双钟。每个正实高度都给出三个正手征零模和零个负手征零模，覆盖 16 种自旋、两种味符号及每个具有有限阶平坦字符的标准模型权。对平凡或二扭以内的权，第 $99{,}596$ 和第 $4{,}194{,}321$ 枚实际零点的最坏自旋谱隙分别至少为 $1.250991080693$ 和 $1.274328570856$，单位取标记环面坐标周期为一。固定的曲率动能和可缩面回路沿整个扭转族给同一经典读数，故无法单独选定一枚零点。[固定通量与连续 Dirac 证书 230bdac43](https://github.com/the-omega-institute/trureturing-experiments/blob/230bdac434e472ee53883b3248662a42b920140e/experiments/ch39-omega-research/replay/ch39-native-three-flavor-flux-orbits-kinetic-gap.md)

## 原始频率与全局扭转

写 $e^i=dx_i$，周期格的基为 $E_i$，取向为 $e^{1234}$。原五步为 $E_1,\ldots,E_4,-\sum_i E_i$。保留三条整磁线的曲率 $-2\pi i(u,v,-u-v)$，其中

$$
u=e^{12},\qquad v=\sqrt5\,\star_G u=e^{13}-e^{14}+e^{23}-e^{24}+3e^{34}.
$$

取原始角 $\theta_d=\arccos(1-d/1734)$，以周为单位写 $\nu=(\theta_{724}-\theta_{244},\,\theta_{804}-\theta_{244})/(2\pi)$ 及 $(x,y)=\gamma\nu\bmod\mathbb Z^2$。对三条线加上平坦一形式 $-2\pi i\eta_j$，其中

$$
\eta_u=x e^3+y e^4,\qquad
\eta_v=x(e^1-3e^3)+y e^3,\qquad
\eta_3=-\eta_u-\eta_v.
$$

选任意实数提升 $x,y$ 时，三项之和准确为零。更换提升时，各线只增加整字符，且对应三个规范变换的乘积为一。因此这给出整个归一相位环面上的行列式一字符族。这里输入是两条壳角差本身，在给定标记上读作平坦 Wilson 参数。固定曲率、度量、自旋及权字符后，连续 Dirac 算子的联络只通过这些平坦参数变化。选局部提升时，算子之差是连续变化的有界零阶 Clifford 乘子。[原壳双钟的定义](ch39-raw-mirror-gauge-density-at-99596.md#原角盒与编号)

令 $z_d=e^{i\theta_d}=(a_d+i\sqrt{b_d})/867$。三个 $a_d$ 依次为 $745,505,465$，三个 $b_d$ 为 $196664,496664,535464$。有限复算检验这些 $b_d$ 及其两两乘积均非平方，且所有 $2a_d/867$ 都是非整有理数。每个 $z_d$ 因而属于不同的虚二次域，且为无限阶。设 $H$ 为三域复合的 Galois 群，$\chi_d$ 是对应的二次特征，则 $\sigma z_d=z_d^{\chi_d(\sigma)}$。如果 $\prod_d z_d^{k_d}=1$，取全部共轭式，再对第 $d$ 个特征以 $\chi_d(\sigma)$ 为指数相乘。特征正交给出 $z_d^{|H|k_d}=1$，故所有 $k_d=0$。取 $(k_{244},k_{724},k_{804})=(-m_1-m_2,m_1,m_2)$ 得每个 $m\in\mathbb Z^2\setminus\{0\}$ 都有 $m\cdot\nu\ne0$。若某个 $\gamma>0$ 同时给出有理的 $x,y$，去掉模一便得到两个正有理数 $\gamma\nu_1,\gamma\nu_2$，其比值使 $m\cdot\nu=0$。所以每个正高度至少有一个无理坐标。[二次特征与壳频率证书](ch39-six-magnetic-box-frequency.md)

## 磁零平面与手征计数

令 $N_z=\{n\in\mathbb Z^4:\iota_n z=0\}$。在严格上三角磁势规范下，沿 $n\in N_z$ 的周期和乐为 $\frac12\sum_{i<j}z_{ij}n_i n_j+\eta(n)$ 周，按模一理解。用下列整基读出两条磁零平面的限制。

| 磁线 | 饱和周期格的基 | 磁性项 | 扭转后的无自旋和乐 |
| --- | --- | --- | --- |
| $u$ | $(E_3,E_4)$ | $(0,0)$ | $(x,y)$ |
| $v$ | $(E_1-E_2,\,3E_1+E_3+E_4)$ | $(0,3/2)$ | $(x,1/2+y)$ |

在 $v$ 的第二周期，$x(e^1-3e^3)$ 的两个贡献相消，$ye^3$ 给出 $y$。取味基本或对偶即把整条线和乐乘 $\epsilon=\pm1$。每个标准模型权再加其平坦字符 $\beta$，自旋再加半整字符 $s\in(\frac12\mathbb Z/\mathbb Z)^4$。如果 $\beta$ 有限阶，$\beta$ 和 $s$ 在零格上都只加有理数。两组和乐各有无理坐标，所以各自的合成字符都非平凡。沿零平面协变 Fourier 展开时，非平凡字符排除了零动量，磁平面的 Dirac 平方非负。两条秩二线的两个手征核因此均空。[原证书的零方向周期与磁性项](https://github.com/the-omega-institute/trureturing-experiments/blob/230bdac434e472ee53883b3248662a42b920140e/experiments/ch39-omega-research/replay/ch39-native-three-flavor-flux-orbits-kinetic-gap.md#零方向和乐与实际-dirac-核)

第三线的指标为 $\int(-u-v)\wedge(-u-v)/2=3$。在有向正交余标架中，两磁场系数同号，绝对值分别为 $\sqrt3,\sqrt{15}$，来自 $\lVert u\rVert_G^2=3$ 与 $v=\sqrt5\,\star_Gu$。两平面的磁动能配方平方给负手征 $D^2\ge4\pi\sqrt3$。指标给正手征核维数三。非零谱由 $D$ 在两种手征间配对，故该界也覆盖第三线核正交补上的非零谱。对偶同时反转两个磁场，保留指标和界。每个标准模型权单独计数的连续核于是为 $(3,0)$。有任意有限阶字符的逐权结论成立，也适用于一组平坦输运可同时对角化而得到的各权。[第三线的磁场配方平方与逐权条件](https://github.com/the-omega-institute/trureturing-experiments/blob/230bdac434e472ee53883b3248662a42b920140e/experiments/ch39-omega-research/replay/ch39-native-three-flavor-flux-orbits-kinetic-gap.md#七权可转用的背景与复算)

## 自旋一致的定量下界

写 $\|a\|_{\mathbb Z}=\operatorname{dist}(a,\mathbb Z)$，$d_x=\|2x\|_{\mathbb Z}$、$d_y=\|2y\|_{\mathbb Z}$、$\Delta=\max(d_x,d_y)$。当 $\beta$ 至多二阶时，任一合成周期和乐到整数的距离至少为对应的 $d_x/2$ 或 $d_y/2$。沿长度 $\ell$ 的周期分量，协变动能至少为 $(2\pi\operatorname{dist}(\text{和乐周数},\mathbb Z)/\ell)^2$。周期基的 Gram 矩阵为

$$
H_u=\begin{pmatrix}4/5&-1/5\\-1/5&4/5\end{pmatrix},
\qquad H_v=\begin{pmatrix}2&3\\3&6\end{pmatrix}.
$$

两条零线各从两个周期界中取较大的一个，得到

$$
\begin{aligned}
 D_u^2 &\ge \pi^2\tfrac54\Delta^2,\\
 D_v^2 &\ge \pi^2\max(d_x^2/2,\,d_y^2/6).
\end{aligned}
$$

两式和第三线下界一起给整个算子 $\operatorname{gap}(|D|)\ge\pi\Delta/\sqrt6$，其中 $\operatorname{gap}$ 指离开零特征值的最小绝对谱值。若第 $j$ 个权的字符阶为 $q_j$，可取公倍数 $Q=\operatorname{lcm}(2,q_1,\ldots,q_r)$，把距离替换为 $\frac1Q\|Qx\|_{\mathbb Z}$ 与 $\frac1Q\|Qy\|_{\mathbb Z}$，把上述 $\pi$ 前因子换成相应的 $2\pi$。具体地，整个算子的共同下界为

$$
\frac{2\pi}{Q\sqrt6}\max(\|Qx\|_{\mathbb Z},\|Qy\|_{\mathbb Z}).
$$

有限阶保证逐权严格正，任意高阶权的整体下确界为零。理由是有理平坦字符限制到饱和零格后可任意逼近与味和乐相反的字符，故必须给定权字符或其阶数约束才有正的一致界。

### 用零平面完整 Gram 矩阵求精确最坏谱隙

取 $t=(2x,2y)\bmod\mathbb Z^2$。对平凡或二阶权，饱和零格上的限制自旋遍历全部半整字符，因而每条线在所有自旋下的最小零平面动量平方为

$$
 \pi^2\,q_z(t),\qquad
 q_z(t)=\min_{m\in\mathbb Z^2}(t-m)^{\mathsf T}H_z^{-1}(t-m),\qquad z=u,v .
$$

磁性半周和二阶权只重排这个最小值，味反号把 $t$ 变为 $-t$ 并保持 $q_z$。固定自旋与零平面动量后，沿与零平面正交的两个方向得到商二环面上的磁 Dirac 算子。整格的任一补格平移在 Fourier 分量上额外乘常相位，因而只给商环面附加一个平坦字符。商磁线次数为 $\pm1$，由二维指标与磁动能配方平方，在每个这样的分量都有磁零模。取该态实现纯零平面动量能量。这也说明上文所述逼近抵消的高阶权确实能把谱隙压到任意小。

对两线均有 $\operatorname{tr}(H_z^{-1})=8/3$ 和 $\operatorname{tr}(H_z)\le8$。逐坐标取最近整数时二次型至多 $4/3$，用到 $\lambda_{\max}(H_z^{-1})\le\operatorname{tr}(H_z^{-1})$。把 $t$ 置于 $[0,1)^2$，若 $m\notin[-3,4]^2$，则二次型至少 $16/\operatorname{tr}(H_z)\ge2$。因此只需逐线枚举 64 个整数点。第三线的非零谱平方下界 $4\pi\sqrt3$ 大于 $4\pi^2/3$，故全三线、全部自旋与两种味符号的最坏谱隙精确为 $\pi\sqrt{\min(q_u(t),q_v(t))}$。两条零线无需在同一个自旋结构实现各自极小值，因为所求量是整个直和谱在所有自旋下的最小值。

### 两个实际高度的有理包围

下表的有理端点分母为 $2^{24}$。在两端分别复算全临界带零点累计计数和 Hardy $Z$ 的符号。每个闭区间计数差一且 Hardy $Z$ 异号，确定区间内有唯一单重零点在临界线上。[第 99596 枚高度护栏](ch39-raw-mirror-gauge-density-at-99596.md#原角盒与编号) · [第 4194321 枚高度护栏](ch39-4194321-actual-joint-continuation.md#编号与两座塔的双钟闭盒)

| $n$ | 高度护栏分子 | 两端零点计数 | 两端 Hardy $Z$ 符号 |
| ---: | --- | --- | --- |
| 99,596 | $[1252427438599,1252427438600]$ | $(99595,99596)$ | $(+,-)$ |
| 4,194,321 | $[37524902927578,37524902927579]$ | $(4194320,4194321)$ | $(-,+)$ |

对**整个高度护栏**传播 Arb 区间，并逐项向外取整。下表的整数端点都乘 $10^{-12}$。最后两列直接以 $|D|$ 为单位。周期界一列给出由两基周期推得的保证值所在区间，Gram 一列包围实际最坏自旋谱隙。

| $n$ | $d_x=\Delta$ | $d_y$ | 周期界所给保证值 | 完整 Gram 谱隙 |
| ---: | --- | --- | --- | --- |
| 99,596 | $[494087074146,494087081966]$ | $[492870953350,492870962226]$ | $[1097585515845,1097585533215]$ | $[1250991080693,1250991231204]$ |
| 4,194,321 | $[497685548093,497685555913]$ | $[486456235807,486456244683]$ | $[1105579315096,1105579332466]$ | $[1274328570856,1274328720855]$ |

## 有一致谱隙的实际零点密度

按临界带所有正纵坐标并计重数记 $\gamma_n$。对每个固定的非零整数频率 $m$，$\lambda=2\pi|m\cdot\nu|>0$。固定 $X=e^\lambda>1$ 的 Landau 公式给 $\sum_{0<\gamma\le T} X^{\rho-1/2}=O_X(T)$，包括 $X$ 为素数幂时的主项。同高的 $\beta,1-\beta$ 配对后，乘 $e^{i\lambda\gamma}$ 的幅度因子为 $\cosh(\lambda(\beta-1/2))$。记 $N_{>u}(T)$ 为 $|\beta-1/2|>u$ 的计重数目。Ford–Zaharescu 引理 2 给 $N_{>u}(T)\ll T\log T\,e^{-u\log T/4}$（$0\le u\le1/2$）。把 $\cosh(\lambda u)-1$ 按 $u$ 积分并用此尾界，对充分大的 $T$，替换该幅度因子的总误差为 $O_\lambda(T/\log T)$。除以 $N(T)\sim T\log T/(2\pi)$，每个非平凡 Weyl 字符平均趋零。按编号截取时，同高末段至多补删 $O(\log T)$ 个重数项，故 $(x_n,y_n)$ 按编号无条件 Haar 等分布。[原双钟等分布推导](ch39-raw-mirror-gauge-density-at-99596.md#haar-体积与按实际零点编号的自然下密度) · [零点偏移尾界](https://arxiv.org/pdf/math/0405459v2)

取 $0<\delta<1/2$，条件 $\max(\|Qx_n\|_{\mathbb Z},\|Qy_n\|_{\mathbb Z})\ge\delta$ 的补集在倍频环面上是边长 $2\delta$ 的开方盒。倍频映射保归一 Haar，边界零测。这个保证集的自然密度恰为 $1-4\delta^2$，其上全部所列权、味符号与自旋具有至少 $2\pi\delta/(Q\sqrt6)$ 的非零谱隙。取 $Q=2,\delta=1/4$，得统一下界 $\pi/(4\sqrt6)$，保证集密度 $3/4$，两枚实际编号均在其中。有限阶权集合也可取同一 $\delta$，用公倍数 $Q$ 得相同密度和相应的较小谱隙。相位会无限多次任意接近 $(0,0)$，所以全部编号上的最坏自旋谱隙的下确界为零。

## 五步标记和 $A_5$

保向五步置换有 60 个元素，固定 $003$ 通量的无序轨道有 20 个元素。对完整联络作整等距拉回，零方向周期用逆切向矩阵搬运，自旋、味线和权的字符也一并拉回。固定证书的磁势换框含半整修正。写 $P$ 为余切变换，$U$ 为磁势的严格上三角系数矩阵，则新坐标的平坦项为 $P\eta+\tfrac12\operatorname{diag}(PUP^{\mathsf T})$。有限复算检查所有 60 个保向搬运的曲率、行列式一条件、两个钟的线性系数、磁性修正、自旋与味符号。所搬运的 20 组背景因此都实现相同谱隙与手征计数。[固定提交的轨道与换框](https://github.com/the-omega-institute/trureturing-experiments/blob/230bdac434e472ee53883b3248662a42b920140e/experiments/ch39-omega-research/replay/ch39-native-three-flavor-flux-orbits-kinetic-gap.md#20-组通量与取向)

若只给通量而不给五步标记，代表元的稳定子还包含切向三循环 $(1\,2\,5)$。它在 $N_u$ 上恒等，在 $N_v$ 的指定基上为

$$
M=\begin{pmatrix}-2&-3\\1&1\end{pmatrix}.
$$

无自旋周期字符是行向量 $c$，不变性要求 $cM=c\bmod\mathbb Z^2$。由两列直接得到 $3c_1=0$、$c_2=0\bmod1$，所以固定字符恰为 $(k/3,0)$，$k=0,1,2$。原钟给 $c=(x,1/2+y)$，对每个正高度都避开这三个固定点。若把双钟当成 $A_5$ 作用平凡的外部参数，因而不能把上述处方作为只从无标记通量及双钟输入得到的等变选取。一般的连续等变选取在 $N_v$ 上只能落在三个离散固定点中的一个。两个非零固定字符本身足以避开二扭，故这个限制允许其他固定字符，并保留有标记构造及其等距搬运的存在性。

## 经典作用读数和实际编号的选择

固定度量 $G$ 与约化 Cartan 动能 $K=\bigl(\begin{smallmatrix}5&b\\b&1\end{smallmatrix}\bigr)$，其中 $|b|<\sqrt5$。常曲率使 $d_A(K\star F)=0$。由于 $v^\pm=\pm\sqrt5\,u^\pm$，应力里的自对偶与反自对偶混合项只剩 $(K_{11}-5K_{22})u^+\otimes u^-$，交叉系数 $b$ 抵消。故平坦度量在 $\Lambda=0$ 下满足欧氏 Einstein 方程。改变 $\eta$ 给同样的点态曲率与应力，因而整个原钟族满足这一组相同的 EYM 方程。[常动能充要条件](https://github.com/the-omega-institute/trureturing-experiments/blob/230bdac434e472ee53883b3248662a42b920140e/experiments/ch39-omega-research/replay/ch39-native-three-flavor-flux-orbits-kinetic-gap.md#完整的正定动能族)

在这条平行分裂的联络上，每条线沿可缩面回路的和乐只取决于跨面的曲率积分。平坦项积分为 $\eta(\text{总绕数})=0$。例如五步仿射三角形的三段总位移为零，三条曲率线的读数为 $(-1)^{z_j(d_i,d_j)}$，十个面的奇偶型沿扭转族固定。若动能对同一联络的依赖只通过这些可缩面回路及曲率进入，它在这族背景上的值对 $\eta$ 恒定。对已证驻点的面回路模型，原首变分论证也适用。对角扰动的面回路线性响应和曲率响应对 $\eta$ 无感。对于规范不变的可微作用，任一非对角方向的一阶变分都因平行对角规范群的共轭而消失，所以在两类方向上可沿用原驻点结论。[十个三角回路的动能](ch39-symmetric-five-step-wilson-induced-kinetic.md) · [方格 Wilson 读数与首变分](ch39-native-plaquette-finite-wilson-flavor-kinetic.md)

两枚不同的正高度给出不同的标记平坦参数，因为它们的高度差若使双钟同余，就会同时把两频率乘成整数。全部正高度却都满足上述三重核条件，在两枚已定位零点上还满足同一个明确的正谱隙判据。去掉味平坦修饰并取周期自旋时，经典读数相同而核变为 $(4,1)$。因此，固定模型中的算术输入显式产生一族手征阳性背景，可缩回路动能本身无法识别其中哪一个和乐应被选中。这里计算的是固定有向欧氏环面的普通连续 Dirac 谱。原第 39 章四问所需的主联络阈值闭合、四维格点外尔谱与三代识别、汤川和重子算符、洛伦兹引力与绝对尺度均仍开放。[原书四问](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [五步格点重叠核的独立条件](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch07-s02-lattice-weyl-and-taste-matching.md#L45)

## 复算

在本目录用 Python 和 python-flint 0.9.0 运行下列命令。脚本校验输入字节的 SHA-256。用整数及有理数处理磁通、整格、标记搬运、回路和有限频率判据。以单线程 192 位 Arb 复核零点定位并把整个高度窗传播到谱隙。密度的解析部分用上文的等分布推导，脚本计算保证集的有理面积。[复算脚本](ch39-real-zero-clock-flat-twists-three-chiral-modes.py)

~~~sh
python3 -B ch39-real-zero-clock-flat-twists-three-chiral-modes.py
~~~

| 固定输入 | SHA-256 |
| --- | --- |
| [003 轨道证书](https://github.com/the-omega-institute/trureturing-experiments/blob/230bdac434e472ee53883b3248662a42b920140e/experiments/ch39-omega-research/replay/ch39-native-three-flavor-flux-orbits-kinetic-gap.py) | e715275c039fce5e409d29b1e8f8881e8e6370921cf1f2bd20a9d2ab47c6507f |
| [外代数与应力](ch39-three-family-cartan-native-metric-discriminant.py) | 83fceac1a38e8923f7fd7c97cde721563de9e9f84ea9343e7fd54f6e4be77247 |
| [Hardy $Z$ 计算](ch39-four-high-magnetic-targets.py) | 68184ea614fd173af112efbad3708a9ef9f1fb313cce4840e697d59b2b044045 |
| [第 99596 枚护栏出处](ch39-raw-mirror-gauge-density-at-99596.md) | 46c9f4f83babe82dc215daf5a5dc104f6f266a9b0f4dd5bbc5cc4e9cd57b4171 |
| [第 4194321 枚护栏出处](ch39-4194321-actual-joint-continuation.md) | 11fc661d2b1728589f7b96215c68bdb9c49ab0f09cd938027cccd040679346fb |
