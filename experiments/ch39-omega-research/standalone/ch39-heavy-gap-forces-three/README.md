# 单轨道重质量迫使三份轻物质

在十九点接地壳的指定 \(SU(5)\times SU(10)\) 锁定模型中，若 \(S=(\wedge^2 5,1)\) 和 \(T=(1,\overline{10})\) 各只有一个壳值的左手场，且非零重物质全部由两个同站顶角获得质量，则每种重表示恰有三份，三个旋转字符各一份。这个结论对任意非负整数重数成立，来自满秩与单轨道点乘。独立高能规范因子的立方反常随即要求两种轻表示各有净三份。保留源 Higgs 并要求残余对称性禁止所有轻味 \(QQQL\)、允许非零上型及满秩下型质量，又把两种轻表示的字符统一定为 \(1\)。固定直接顶角在该载体上的实际秩均为一。[源反常账本][anomaly] · [源重子选择与轻顶角][baryon] · [源锁定真空][locking]

证据等级为有限模型内的书面证明、精确代数复算，以及首枚实际黎曼零点上的外向区间证书。结论使用指定场表、乘积群、锁定真空和顶角。原书母联络到这些输入的推导属于开放问题。[证书](certificate.json) · [原四问][questions]

## 任意重数下的满秩条件

写 \(V=C\oplus W\)，\(\dim C=3,\ \dim W=2\)。外平方按 \(CC,CW,WW\) 分成维数 \(3,6,1\) 的三块。记 \(P_C\) 为 \(CC\) 投影。沿用逐站真空 \(X(p)=v x(p)P_C,\ Y(p)=v y(p)(I-P_C)\)，其中 \(v\ne0\) 且两个顶角系数均非零。令 \(R(x_1,x_2,x_3)=(x_2,x_3,x_1)\)，\(\omega=e^{2\pi i/3}\)。在标记轨道 \(O=\{R^j c:j=0,1,2\}\) 上取 \(c=(13,13,23)\)，\(x(R^j c)=\omega^{-j}\) 且 \(x\) 在轨道外为零。\(y=-5\) 于 \(O\)，在其余十五个接地站为 \(1\)。因此 \(x,y\) 的字符分别为 \(1,0\)。顶角是 \(\sum_p T(p)X(p)S(p)\) 和 \(\sum_p T(p)Y(p)S(p)\) 加厄米共轭。所有计数按独立左手场。[锁定场表和轮廓][locking]

令 \(S_a,T_b\) 为两个场在 \(R=\omega^a,\omega^b\) 的保留内部子空间，重数分别为 \(s_a,t_b\)。旋转不变的站点和在 \(X\) 块只允许 \(b=-a-1\)，在 \(Y\) 块只允许 \(b=-a\)，所有下标模三。每个允许块是 \(T_b\times S_a\) 上的复双线性型，质量矩阵每个规范分量都复制该内部块。若一个允许块有左右任一核，对应规范分量就有未配对的 Weyl 模。由于两顶角的规范支撑互补，另一顶角无法补该核。要求全重扇区有质量，给出
\[
s_a=t_{-a-1}=t_{-a}\qquad(a=0,1,2).
\]
故 \(s_0=s_1=s_2=t_0=t_1=t_2=k\)。

一个壳值物理场的任一字符在一个站点只有一个内部求值。对 \(u\in S_a,w\in T_b\)，轨道上的值分别为 \(\omega^{-ja}u(c),\omega^{-jb}w(c)\)。在允许的 \(X\) 块，
\[
 \sum_{p}w(p)x(p)u(p)
 = \left(\sum_{j=0}^{2}\omega^{-j(a+b+1)}\right)w(c)u(c)
 =3w(c)u(c).
\]
这是一对线性泛函的乘积，故秩至多为一。于是 \(k\le1\)，而重物质非零给 \(k=1\)。证明适用于这些重数下的任意旋转不变载体，无需指定中性 \(E_{19}\)、Wilson 投影或正谱条数。它迫使重场留下的内部维数，并给出其逐字符计数。算子怎样选择这些载体仍需额外推导。

许多几何模可以属于同一个壳值场，轨道求值仍然只有一维。若有 \(d_S,d_T\) 个独立微观副本，轨道求值分别取值于 \(\mathbb C^{d_S},\mathbb C^{d_T}\)，容许站点的副本配对矩阵时秩上界变为 \(\min(d_S,d_T)\)。若直接允许在谱味指标间放置任意张量，仅凭字符规则可为每个允许块取任意满秩 \(k\times k\) 矩阵。单轨道乘法的因子分解是排除该自由度的前提。

## 两个可实现的重载体与全正谱反例

第一个见证取未归一轮廓 \(f_0=y,f_1=x,f_2=\bar x\)，同时用作 \(S,T\) 的内部基。逐站用无符号接地 Laplacian 验证三个轮廓的本征值都是 \(19\)。精确乘法给出下表，条目按源字符 \(a=0,1,2\) 排列，行按靶字符 \(b=0,1,2\) 排列时取所列行列式。

| 顶角 | 靶字符 | 允许条目 | 行列式 |
|---|---|---|---:|
| \(X\) | \(-a-1\) | \((-15,3,-15)\) | \(-675\) |
| \(Y\) | \(-a\) | \((-360,-15,-15)\) | \(81000\) |

两块均可逆，质量秩为 \(3\cdot3+(6+1)\cdot3=30\)。该见证把 \(E_{19}\) 用于实现一种载体选择。满秩迫使三份的证明独立于这项选择。[源逐站构造][locking] · [整数复算](certificate.json)

第二个见证使用首枚实际黎曼零点 \(\gamma_1\) 的磁性三次差。按目的站作行的约定，单位电荷 \(q=1\) 的连接生成厄米接地算子 \(H\)。记 \(J\) 为交换前两个坐标，\(K\) 为复共轭，\(\mathcal A=JK\)，则 \(D=H^3-\mathcal A H^3\mathcal A^{-1}\)。这里 \(D\) 作为两种完整重表示共同的内部壳算子，指定在规范指标上乘单位矩阵。对每个字符 \(a\)，用六条单位轨道 Fourier 向量作基。复算在实际零点分别隔离六个简单实本征值，每块三个正值、三个负值。写 \(P_a^+\) 为该块正谱投影，\(e_c\) 为标记轨道的单位坐标。反幺正 \(\mathcal A\) 保持每个字符和标记轨道线，并互换正负谱，因而 \(\|P_a^+e_c\|^2=1/2\)。[零点与全壳谱][baryon] · [取向约定与按物理荷分块的另一模型][cubic]

在每个字符中给 \(S,T\) 都选未归一的单线向量 \(P_a^+e_c\)。轨道坐标上的 \(X\) 条目是 \(1/(4\sqrt3)\)。\(Y\) 的站点权在轨道基上为 \(D_y=I-6e_ce_c^{\mathsf T}\)，连接字符 \(a,-a\)。两个投影向量的标记坐标均为 \(1/2\)，其互补部分各有范数 \(1/2\)。所以 \(Y\) 条目在以 \(-5/4\) 为中心、半径 \(1/4\) 的闭圆盘中，因而非零。这个载体也给 \(30\) 个有质量的 Dirac 分量。它由指定谱和标记站显式构造，选择该子空间的 Wilson 质量依然是模型输入。

若把全部正方向都给 \(S,T\)，各有九条内部线。\(X\) 在每个允许字符配对上恰为秩一，因为两边的标记求值均非零。为判定 \(Y\)，用六维轨道基计算
\[
 M_a=(P_{-a}^+)^{\mathsf T}D_yP_a^+ .
\]
转置来自两个左手腿的双线性收缩。\(M_a\) 和限制到两个三维正空间的质量型有同一秩。复算从有限零点的 Hardy 符号与全临界带计数起步，细化零点区间，用间隔分离的厄米谱和 Lagrange 式包住投影，再认证每个 \(M_a\) 的一个 \(3\times3\) 子式。按证书的零起点轨道次序，三项所选子式模平方的严格正下界分别为 \(2582069583069244014241/10^{24}\)、\(214768450030677/10^{24}\)、\(214768450030677/10^{24}\)。因此 \(Y\) 在三个配对上均恰为秩三。[区间证书与轨道次序](certificate.json)

| 规范块 | 每字符内部秩 | 有质量的 Dirac 分量 | 可配对分量 |
|---|---:|---:|---:|
| \(CC\) | 1 | \(3\cdot3=9\) | 27 |
| \(CW\) | 3 | \(6\cdot9=54\) | 54 |
| \(WW\) | 3 | \(1\cdot9=9\) | 9 |
| 合计 | | 72 | 90 |

缺失的 18 个配对都在 \(CC\)，即 \(S,T\) 各余 18 个未配对的左手 Weyl 分量。这里用的是首枚零点、单位壳荷、同一个 \(D\)、两边都取正谱、给定真空和非零耦合。按五种超荷分别构造的三次算子及指定矢量状 Dirac 塔是另外明确给定的试验。[有向三次模型][cubic]

## 轻场反常、字符与实际质量

在 \(SU(5)\times SU(10)\) 两因子独立规范化、无额外带反常场或补偿扇区且取通常四维立方反常时，把基本表示左手系数归一为 \(1\)。\(SU(5)\) 外平方的系数也是 \(1\)，因为对五个无迹 Cartan 本征值，
\[
\sum_{i<j}(z_i+z_j)^3=4\sum_i z_i^3+3\sum_{i\ne j}z_i^2z_j=\sum_i z_i^3 .
\]
共轭表示和反手征分别改变符号。沿用 \(\psi=(\bar5,1),\ \chi=(1,10)\)，定义 \(\nu=N_L-N_R\) 分别对两种轻表示计数。两项系数为 \((3-\nu_\psi,\nu_\chi-3)\)，故立方反常相消当且仅当 \(\nu_\psi=\nu_\chi=3\)。给定两种轻场的全左手投影时，实际重数也都是三。只有自由 Dirac 锥时，左右相消且各锥净计数为零。九重、九轻全部取左手可以抵消这两项局部反常，却产生上述重质量缺口。若保留可完全锁定的三份重场，同时保留九份全左手轻场，乘积群系数为 \((-6,+6)\)。锁定后的对角立方迹只能约束两种轻场的净重数相等。[反常多项式与 Wilson 计数的适用范围][anomaly]

源真空的残余生成元 \(F=(A,B,R^{-1})\) 在 \(Q,u^c,e^c,d^c,L,h_{\rm weak}\) 上的指数分别为 \(1-r_\chi,-r_\chi,-r_\chi,2-r_\psi,-r_\psi,1\)。若 \(Q\) 有两个不同字符，可重复取味的三夸克字符和已遍历模三，因而至少一个 \(QQQL\) 免于 \(F\) 禁戒。若所有 \(Q\) 共享 \(r\)，要求 \(F\) 禁止每个 \(QQQL\) 等价于每个 \(L\) 的字符 \(s\ne0\)。重复味的局域 Grassmann 算符有独立非零见证。非零上型条目要求 \(2-2r=0\bmod3\)，每个 \(\bar5\) 可在下型质量矩阵中配对要求 \(2-r-s=0\bmod3\)。因此两种完整轻表示的字符均为 \(1\)，\(QQQL\) 的 \(F\) 指数为 \(2\)。以上是对保持 \(F\) 的背景及指定 Higgs 的算符选择结论。[算符见证与弱真空][baryon]

对该正谱三维轻载体，\(h=\bar x\) 和 \(x\) 都只支撑标记轨道。直接上、下型顶角的内部部分分别是 \(\sum_p u(p)w(p)\bar x(p)y(p)h(p)\) 与 \(\sum_p u(p)w(p)y(p)\bar h(p)\)，均等于 \(-15u(c)w(c)\)。标记轨道线的半投影范数保证求值非零。给非零顶角系数时两个矩阵各恰为秩一，且共享左 \(Q\) 方向。因此若把下型满秩继续当作实际质量要求，严格只用这两个轻顶角的联合条件无解。另一固定模型的非局域三次导数允许满秩，但其规范化弱流下的味数据未通过实测基准。由同一微观作用推出一个能匹配数据的核仍是开放问题。[点乘证明][baryon] · [三次 Higgs 幅与质量、混合实测比较][higgs]

## 对原四问的范围

- **Q1。** 本模型的重计数约束阈值。仍需从共同作用导出桥质量、规范匹配与物理尺度，以及 Higgs 极点质量和电弱尺度。
- **Q2。** 有限模型中，全重质量和乘积群立方相消将指定全左手轻场的重数固定为三。仍需导出场表和锁定真空、动力学载体选择、相互作用手征算子与指标、镜像排除、Weyl 测度及全局和离散反常检验。
- **Q3。** 指定真空的算符禁戒与质量许可相容于统一字符 \(1\)，实际直接 Yukawa 的秩一构成障碍。仍需共同作用给出有观测质量与混合的有效核，包括轻子和中微子，以及量子保护或相关的重子违背振幅。
- **Q4。** 这里的场数可用于已指定的谱响应计算。仍需从共同作用定出牛顿常数、洛伦兹无质量自旋二传播及真空项的符号和大小。四问整体闭合仍为 \(0/4\)。[原四问][questions] · [有向三次试验的真空与曲率差别][cubic]

## 复算

从含固定提交的实验仓库根目录运行。验证使用 Python 3.12.13、python-flint 0.9.0、FLINT 3.6.0 和 SymPy 1.14.0。256 和 320 位区间计算给出同一证书。区间按闭端点 \([l,u,d]\) 编码，两端分别是 \(l/10^d,u/10^d\)。[程序](replay.py) · [证书](certificate.json)

~~~sh
python3 -m pip install python-flint==0.9.0 sympy==1.14.0
lab=experiments/ch39-omega-research/standalone/ch39-heavy-gap-forces-three
set -o pipefail
python3 -B "$lab/replay.py" --repo . | diff -u "$lab/certificate.json" -
python3 -B "$lab/replay.py" --repo . --precision 320 | diff -u "$lab/certificate.json" -
~~~

[anomaly]: https://github.com/the-omega-institute/trureturing-experiments/blob/18afa155fb8aef53b445b94477bfd0c53e9a4007/experiments/ch39-omega-research/standalone/ch39-product-cubic-anomaly/README.md
[baryon]: https://github.com/the-omega-institute/trureturing-experiments/blob/98a499eb0be7564f441624e8eb1f9238c3939a89/experiments/ch39-omega-research/replay/ch39-baryon-selects-character.md
[locking]: https://github.com/the-omega-institute/trureturing-experiments/blob/7badc8183762647835a77b384e02cd71df8c2822/experiments/ch39-omega-research/replay/ch39-geometric-baryon-triality.md
[cubic]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad295515918240fc9a79257c8d428bd4bb870049/experiments/ch39-omega-research/standalone/ch39-first-zero-common-cubic/README.md
[higgs]: https://github.com/the-omega-institute/trureturing-experiments/blob/44565c709255232978daa86b7b553019b312918c/experiments/ch39-omega-research/standalone/ch39-cubic-shell-higgs-yukawa/README.md
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/e33dd73f5629185880dcaddedbee0b9573fafc5f/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
