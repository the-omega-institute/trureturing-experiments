# 固定八维 Einstein 项下的周期标量半径排除

取原五座 Dirac 塔与自旋 \(0011\)，紧空间为带维数标记的四环面。固定形状、无量纲荷三自对偶味联络、短线 Wilson 角及物理体质量。假设四维 Einstein 归一化来自固定正的八维 Einstein–Hilbert 系数，势只含八维裸真空项、Jordan 体积重标度下为常数的内部 Yang–Mills 项，以及原一圈物质的非零绕行。对两项局部系数取任意实数，原 KK 匹配标尺 \(M_0=2\times10^{16}\,\mathrm{GeV}\) 及整段 \(|d|\le10^{-3}\) 周内，各谱的径向驻点满足下表。任一非负真空能驻点都有严格负的径向二阶变分。这个书面推导与 Arb 复算将原固定外部度量的绕行力界推广到指定的四维 Einstein 总势。[原绕行力界 92a00e91][baseline] · [费米子热核 dd3e074][fermion] · [#5520][book]

| 固定物理体质量 | \(K=(D^2V+32V)/M_0^4\) 在径向驻点的严格上界 | 驻点为局部极小时 \(V/M_0^4\) 的必要上界 |
| --- | ---: | ---: |
| 九个周期家族加八份周期弱双态，共 151 个有质量复分量 | \(-0.65658649\) | \(-0.02051832\) |
| 两档场表，15 个无质量、153 个有质量复分量 | \(-1.01693894\) | \(-0.03177934\) |

八双态谱覆盖 \(m_S=10^9\,\mathrm{GeV}\) 及 \(m_H/\mathrm{GeV}\in(13673.79465,13673.79467)\cup[430290,430335]\)。前区间给原一圈的体质量，后区间给纯规范两圈零角重调的体质量。保留原体质量而移动 Wilson 角的两圈匹配也在此质量盒内。其角动量位移已经包含在绕行的平坦角色中。两档谱用 \(2Q+U\) 作无质量附加档，\(Q+6L\) 加九个完整家族作 \(10^9\,\mathrm{GeV}\) 档。三种质量盒在原标尺处的最大体质量比均为 \(5\times10^{-8}\)。匹配运行尺度 \(\mu\) 与紧化标尺 \(M\) 分属两项输入。[八双态一圈][one] · [重调质量][two] · [固定质量两圈角带][hits] · [两档谱 655776a7][tiers]

## 四维度量归一化与局部项

取周期为一的 \(x\in\mathbb R^4/\mathbb Z^4\) 及内部物理度量
\[
 g_{\rm int}=(2\pi/M)^2G_0,\qquad G_0=I_4-\mathbf1\mathbf1^{\mathsf T}/5,\qquad
 {\cal V}_4(M)=c M^{-4},\quad c=(2\pi)^4/\sqrt5 .
\]
这里 \(M\) 是 Jordan 单位下使自由平方谱写成 \(m^2+M^2Q[n+\theta]\) 的几何质量尺。写八维作用的引力项为 \(\tfrac12 M_8^6\int\sqrt{-g_8}\,{\cal R}_8\)，约定势以 \(-V\) 进入洛伦兹作用。常半径下，四维 Jordan 曲率系数是 \(M_8^6{\cal V}_4(M)/2\)。令
\[
 g_E=\Omega^2 g_J,\qquad
 \Omega^2=\frac{{\cal V}_4(M)}{{\cal V}_4(M_0)}=(M_0/M)^4,\qquad
 M_{\rm P}^2=M_8^6{\cal V}_4(M_0)>0 .
\]
因 \(\sqrt{-g_J}=\Omega^{-4}\sqrt{-g_E}\) 且 \({\cal R}_J=\Omega^2{\cal R}_E\) 加上导数项，曲率系数变为 \(M_{\rm P}^2/2\)，势密度统一乘 \(\Omega^{-4}=(M/M_0)^8\)。常半径下，质量在 Einstein 单位中乘同一个 \(\Omega^{-1}\)，所以 \(m_E/M_{{\rm KK},E}=m/M\)。沿半径求导固定八维作用中的 Jordan 体质量。\(M=M_0\) 时两个框架的度量及 GeV 单位相同。对无翘曲的纯四维内尺度伸缩，Einstein 标架的引力动能为 \(-6M_{\rm P}^2(\partial\log M)^2\)，标准径向场是 \(\varphi=\sqrt{12}M_{\rm P}\log(M/M_0)\)。径向驻点的二阶变分符号与 \(D^2V\) 相同，其中 \(D=\partial_{\log M}\)。

若八维真空能密度为 \(\rho_8\)，则 \([\rho_8]=\mathrm{mass}^8\)。用 \({\cal R}_8-2\Lambda_8\) 的约定时 \(\rho_8=M_8^6\Lambda_8\)。Jordan 势为 \(c\rho_8 M^{-4}\)。固定标记曲率 \(F_{ij}\) 时，内部 Yang–Mills 的两个逆度量使 \(\operatorname{tr}F_{ij}F^{ij}\) 随 \(M^4\) 缩放，恰抵消体积的 \(M^{-4}\)。设其积分势为 \({\cal Y}\)，量纲为 \(\mathrm{mass}^4\)。例如 \(1/(4g_8^2)\int \sqrt{g_{\rm int}}\,\operatorname{tr}F_{ij}F^{ij}\) 中，积分无量纲且 \([g_8^2]=\mathrm{mass}^{-4}\)。四维中二形式的 Hodge 星在共形缩放下不变，自对偶性沿这条伸缩路径保持。四维 Einstein 势为
\[
 V=aM^4+bM^8+U,\qquad
 a=\frac{c\rho_8}{M_0^8},\qquad b=\frac{{\cal Y}}{M_0^8},\qquad
 U=W F,\qquad W=M^4(M/M_0)^8 .
\]
\(a\) 无量纲，\(b\) 的量纲为 \(\mathrm{mass}^{-4}\)。也可用 \(V/M_0^4\) 表示，两个无量纲系数是 \(a\) 和 \(bM_0^4\)。广义取任意实系数覆盖标准正 Yang–Mills 作用的非负取值。

## 消去两个固定幂次

\((D-4)(D-8)=D^2-12D+32\) 消去 \(M^4\) 与 \(M^8\)，故
\[
 D^2V-12DV+32V=(D-4)(D-8)U .
\]
驻点上 \(DV=0\)，定义 \(K=W^{-1}(D-4)(D-8)U\)，便有 \(D^2V/W=K-32V/W\)。因此 \(K<0\) 同时排除 \(V\ge0\) 的径向局部极小，并给出任何径向局部极小的必要条件 \(V/W\le K/32\)。在 \(M_0\) 用 \(W=M_0^4\)。沿固定其他坐标的这条允许变化路径，严格负的二阶变分已排除多模联合局部极小。

写 \(s=(m/M)^2\)、\(x=s\tau\)，其中 \(\tau\) 是已经把 \(M^2\) 提入的无量纲固有时。因 \(DW=12W\) 且 \(Dx=-2x\)，除去 \(W\) 后算子在标量核上是 \((8-2x\partial_x)(4-2x\partial_x)\)，给出
\[
 g(x)=(32+20x+4x^2)e^{-x}.
\]
它满足 \(0\le g\le32\)，且 \(-g'(x)=(12+12x+4x^2)e^{-x}\in[0,12]\)，因为右边的导数是 \(-4x(1+x)e^{-x}\)。故 \(0\le32-g(x)\le12x\)。无质量核取 \(g(0)=32\)。有质量项的前两次 \(D\) 导数仍由多项式乘 \(e^{-x}\) 的一致上界支配。无质量档沿这条路径恒在 \(s=0\)，直接对 \(W\) 求导，所需积分均绝对收敛。

## 格和、两种场表与有效盒

写 \(q_*(w)=w^{\mathsf T}G_0w\)，\(k_w(\tau)=\pi^2 e^{-\pi^2q_*(w)/\tau}/(\sqrt5\tau^2)\)。定义一份无质量复标量的正绕行积分 \(J(0)\) 及其一阶质量矩 \(L\) 如下。
\[
 J(0)=\frac6{16\sqrt5\pi^8}\sum_{w\ne0}q_*(w)^{-4},
 \qquad L=\frac2{16\sqrt5\pi^6}\sum_{w\ne0}q_*(w)^{-3}.
\]
这对应 \(\int (16\pi^2\tau^3)^{-1} k_w(\tau)\,d\tau\) 及多一个 \(\tau\) 的积分。复标量的势贡献是负号。费米子的归一化贡献为 \(C_F(A,d)\)，固定联络时无额外 \(M\) 导数。其负手征平方热核的绕行系数满足 \(|a_w|\le4k_w\)，四维 Dirac 的系数权是 2，原五表示的色弱维数之和是 15，所以 \(|C_F(A,0)|\le120J(0)\)。[热迹与手征计数][baseline] · [原费米子相对势][fermion]

沿 \(b_{\rm W}=de\)，\(e=(0,0,1,-1)\)（这里 \(b_{\rm W}\) 表示 Wilson 向量），标量从平凡角色出发，费米子从二阶角色出发。对荷 \(q=6Y\)，余弦的变动绝对值不超过 \(2\pi^2q^2(w\cdot e)^2d^2\)。五位置换对称性给出
\[
 \sum_{w\ne0}(w\cdot e)^2q_*(w)^{-4}=\tfrac12\sum_{w\ne0}q_*(w)^{-3}.
\]
五表示的荷平方乘色弱重数之和为 \(120\)。把 Dirac 热核支配权也计入，总荷平方权 \(P_2\) 在八双态谱上为 \((8+9)120+16\cdot 3^2=2184\)，在两档谱上为 \((8+9)120+2\cdot6+3\cdot16+6+6\cdot 2\cdot9=2214\)。从而 \(K\) 的角变动至多 \(32B d^2\)，其中 \(B=3P_2L\)，这里使用 \(g\le32\) 控制每条绕行。零角标量的质量损失至多 \(12L\sum_i n_i s_i\)，\(n_i\) 为复分量数。若总复标量数为 \(N\)，合并得到
\[
 K\le-32(N-120)J(0)+12L\sum_i n_i (m_i/M)^2+32B d^2 .
\]

复算沿用直径至多 8 的精确格点枚举和直径壳尾，给出 \(J(0)>0.00066242624\)、\(L<0.002577143\)。两个 \(B\) 分别小于 \(16.885441\) 和 \(17.117384\)。八双态的质量矩是 \(135(m_S/M)^2+16(m_H/M)^2\)，两档是 \(153(m_S/M)^2\)。这些界证明了首表，也覆盖下列更大的闭盒。每个盒内仍取 \(|d|\le10^{-3}\) 周。盒界只需对应的质量比条件，在 \(M\ne M_0\) 时势的单位用 \(W\)。这些质量比盒的认证对象是径向不等式。[格和尾界][baseline] · [Arb 复算][replay]

| 场表 | 质量比闭盒 | \(K\) 严格上界 |
| --- | --- | ---: |
| 八双态 | \(0\le m_S/M,m_H/M\le0.374\) | \(-0.0033959\) |
| 两档 | \(m_{\rm light}=0,\ 0\le m_S/M\le0.463\) | \(-0.0026231\) |

## 四枚实际零点与第四问的范围

前 754 枚正非平凡零点中，先前的有限计数在该角带找到第 237、315、483、754 枚。这里逐枚以 Arb 重算 \(\gamma_n\) 及隔离端点计数 \(n-1,n\)，核对首钟稳定和差钟提升。两档物理质量下，在各自味联络上得到以下严格上界。对每一枚，若径向驻点是局部极小，均须 \(V/M_0^4<-0.03178\)。其两档谱在该场表固定规范尺度的逆耦合极差至少为 2.07108，超出 \(0.001\) 的匹配阈值。另有基于冻结 RH 的显式窗口，为八双态谱的固定能标两圈容差提供实际零点，其角带属于同一径向排除。四枚有限零点的核对使用有限高度计数。Omega Math 引用的冻结声明为高窗计数提供临界线输入，本页的 Weyl 推导、热核不等式及径向结论采用书面证明和区间证书。[编号隔离][ordinals] · [两档谱的四枚极差][tiers] · [固定能标 RH 零点条带][hits] · [Omega Math][omega] · [RH 冻结声明][rh]

| 实际编号 | \(d\)（周，近似） | 两档谱 \(K\) 严格上界 |
| ---: | ---: | ---: |
| 237 | \(+0.0000217733990166\) | \(-1.01748644\) |
| 315 | \(+0.000853581434875\) | \(-1.01708760\) |
| 483 | \(-0.000877282154302\) | \(-1.01706513\) |
| 754 | \(+0.000746019698038\) | \(-1.01718185\) |

标准四维 Einstein 方程在常场、最大对称外时空给出 \(\Lambda_4=V/M_{\rm P}^2\)。两项局部系数自由调节时，可以在给定半径同时设定 \(DV=0\) 和任意 \(V\)，因为 \(M^4,M^8\) 与它们的一阶导数的二乘二矩阵行列式是 \(4M^{12}\)。上面的排除约束这类驻点的**局部极小性**。负真空能留下必要能量范围，AdS 的线性稳定性还需相应的质量谱和 Breitenlohner–Freedman 判据。

若再加一个纯尺度项 \(c_{12}M^{12}\)，它在曲率等式右端增加 \(32c_{12}M^{12}\)。在 \(M_0\) 使 \(V\ge0\) 的径向驻点可能成为局部极小，至少需要 \(c_{12}M_0^8>0.02051832\)（八双态）或 \(c_{12}M_0^8>0.03177934\)（两档谱）。三幂次的另一项公开排除采用正 Yang–Mills 系数，在整个短线圆上消去 \(M^4,M^{12}\) 后控制剩余曲率。[三幂次全短线结果][three-powers]

完整零绕行的重整化有限局部项可以包含另外的幂次和尺度对数。举例说，固定八维系数的内部四次规范曲率积分一般随 \(M^4\) 缩放于 Jordan 标架，乘 Weyl 因子后随 \(M^{12}\)，经消去算子留下 32 倍该项。量子引力、体积依赖的有效 Planck 质量、翘曲，以及外曲率依赖的物质行列式都需要重算作用和变分。本页的四维作用使用标准两导 Einstein 动力学与平坦外部动量下定义的势系数。给定物质场表、固定体质量和零标量 VEV 时先求局部径向必要条件。联合真空仍需要原主作用给出场表、标量 VEV、味与形状动力学以及额外局部和曲率项。若半径本身受额外约束而不能独立变化，也须先给出该约束。[早先两档零角分类][class] · [原书第四问][fourth]

## 复算

在公开复算包的解包根目录，用 Python 3.12 和 python-flint 0.9.0 运行下列命令。程序检查固定源码摘要，并以 256 位 Arb 核对格和、质量盒、不等式及四枚零点。[公开复算包][zip]

~~~sh
python3 -B ch39-periodic-scalars-einstein-radial-exclusion.py
python3 -B -O ch39-periodic-scalars-einstein-radial-exclusion.py
~~~

[baseline]: https://github.com/the-omega-institute/trureturing-experiments/blob/92a00e9166783878e502aa26335901f41e766c8a/experiments/ch39-omega-research/replay/ch39-periodic-scalars-nonzero-winding-radial.md
[fermion]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[book]: https://github.com/the-omega-institute/trureturing-books/pull/5520
[one]: ch39-periodic-scalars-zero-wilson-crossing.md
[two]: ch39-periodic-scalars-two-loop-flow.md
[tiers]: https://github.com/the-omega-institute/trureturing-experiments/blob/655776a7c37061b31e8888fd7f608d39fb069e07/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-periodic-scalars.md
[hits]: ch39-fixed-scale-wilson-zero-hits.md
[ordinals]: ch39-zero-angle-ordinals-and-universal-gauge-spread.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/268bda810e83a7ebea8c4aecd516c4a473396364/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[class]: ch39-two-fixed-mass-radial-classification.md
[fourth]: https://github.com/the-omega-institute/trureturing-books/blob/268bda810e83a7ebea8c4aecd516c4a473396364/books/omega-unification/zh/ch11-04-gravity-balance-sheet.md#prob-ou-ch11-noncircular-gravity
[replay]: ch39-periodic-scalars-einstein-radial-exclusion.py
[zip]: ../ch39-omega-math-replay.zip
[three-powers]: https://github.com/the-omega-institute/trureturing-experiments/blob/5ed348692fc2ccdc24c483a5b2517d0258cdc26b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-eh-three-powers.md
