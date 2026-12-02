# 固定周期复标量的两圈规范流与顶夸克汤川输入

在 Wilson 零角、自旋 \(0011\) 和 \(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\) 下，保留五座 Dirac 塔、九份质量 \(10^9\,\mathrm{GeV}\) 的周期复标量家族和八份同质量 \(m_H\) 的周期复弱双重态。把同表的顶夸克汤川误差带 \(y_t(1\,\mathrm{TeV})\in[0.8573,0.8659]\) 送入共同热核的两圈规范流和一圈顶汤川流。对每个允许的光滑、保联络 \(C_5\) 等变、自对偶荷三 \(SU(2)\) 味联络，原一圈质量 \(m_H\simeq13673.79466\,\mathrm{GeV}\) 在整个闭能窗 \([1\,\mathrm{TeV},M_{\rm KK}]\) 无三支交点。允许重调 \(m_H\) 时，每个固定味联络和每个顶输入都至少有一个交点落在下表对应闭盒内。 [原场表与 Wilson 极小][one] · [纯规范两圈证书][prior] · [本次区间复算][replay]

| 流 | \(\log(\mu/\mathrm{TeV})\) | \(m_H/\mathrm{GeV}\) | 公共逆耦合 |
| --- | --- | --- | --- |
| 纯规范两圈 | \([24.772333,24.772337]\) | \([430290,430335]\) | \((28.181545,28.181547)\) |
| 加顶，\(y_t=0.8616\) | \([24.772204,24.772218]\) | \([439325,439470]\) | \((28.20155,28.20163)\) |
| 加顶，整个 \(1\sigma\) 顶输入带 | \([24.77217,24.77225]\) | \([438900,439900]\) | \((28.2011,28.2021)\) |

整个误差带的交点能标介于 \(5.73345\times10^{13}\) 与 \(5.73392\times10^{13}\,\mathrm{GeV}\)。与纯规范盒内的见证逐对比较，重调质量增加 \(8565\) 至 \(9610\,\mathrm{GeV}\)，对数能标下降 \(0.000083\) 至 \(0.000167\)。交点证书给出盒内存在性，盒内唯一性与盒外根数仍待确定。既有秩五顶汤川排除使用两个 Dirac 双重态和尖阈值，原相邻步对使用另一 Wilson 角和场表。这两个结果提供系数与输入的交叉核对。 [秩五的尖阈值排除][rankfive] · [相邻步对的共同热核][adjacent]

## 同表输入与允许的顶点

Antusch、Hinze、Saad §2 的表 2 取 2024 PDG 输入，给出 \(\overline{\mathrm{MS}}\) 的 \(1\,\mathrm{TeV}\) 列。固定同行列的 \(g_1=0.467453,\ g_2=0.63811,\ g_3=1.0583\)，其中 \(g_1^2=(5/3)g_Y^2\)、\(Q_{\rm em}=T_3+Y\)。\(y_t=0.8616\pm0.0043\) 是边际 \(1\sigma\) 最高后验密度区间。本实验把它当作确定性的闭输入带，三支规范边界固定为中心值，不做联合置信区间或顶输入拟合。 [原表 2][input] · [超荷归一化，§2 脚注 2][scheme]

可令一个未破缺的 \(\mathbb Z_2\) 仅对全部新增周期标量取负。规范协变动能、正质量项、周期边界与 SM 顶 Yukawa 都保留，任一新增标量与两个费米子的 Yukawa 顶点都带奇性。取正质量与在零标量处有极小值的偶势即可实现此真空。若同时考虑 SM Higgs 与重 Dirac 塔的顶点，可给每种重 Dirac 表示独立的守恒矢量数。它允许该塔的质量项，排除跨塔和重轻 Yukawa。同一塔的矢量数守恒双线性超荷为零，与超荷为 \(\pm1/2\) 的 SM Higgs 也无法构成不变量。其余 SM Yukawa 取零，在所用阶数由未耦合右手味空间的独立味旋转保持。

## 符号与投影

记 \(t=\log(\mu/1\,\mathrm{TeV})\)、\(A_i=4\pi/g_i^2\)、\(z=y_t^2\)。令 \(b_i(t),B_{ij}(t)\) 继续取纯规范证书的 SM 与新场群系数之和，每个新场层的系数同乘 \(\exp(-m^2/\mu^2)\)。在 \(\beta_{g_i}\) 中，两圈项为 \(g_i^3(\sum_j B_{ij}g_j^2-c_i z)/(16\pi^2)^2\)。用 \(A_i'=-8\pi\beta_{g_i}/g_i^3\) 得
\[
 A_i'=-\frac{b_i(t)}{2\pi}-\frac1{8\pi^2}\sum_j\frac{B_{ij}(t)}{A_j}
              +\frac{c_i z}{32\pi^3},
 \qquad
 (\log z)'=\frac{(9/2)z-4\pi\sum_j d_j/A_j}{8\pi^2}.
\]
顶项的分母为 \(32\pi^3\)，因为只有 \(g_j^2\) 被换成 \(4\pi/A_j\)。顶的 \(Q_3,u_3^c\) Weyl 表示分别有 \(T=(1/10,3/2,1),(4/5,0,1/2)\)。用实标量分量写复 Higgs，\(\sum_a Y^aY^{a\dagger}\) 在 \(Q_3\) 上每分量给 \(z\)，在 \(u_3^c\) 上每分量给 \(2z\)，后者可耦合两个弱分量。Luo–Wang–Xiao 式 (30)–(31) 的 \(2\kappa=1\) 因而给 \(c=T(Q_3)+2T(u_3^c)=(17/10,3/2,2)\)。一圈顶式的自耦合项是 \(3+3/2=9/2\)，其中 3 来自颜色迹。两条 Weyl 线的 Casimir 给 \(d_j=3[C_j(Q_3)+C_j(u_3^c)]=(17/20,9/4,8)\)。复算也从群指标核查 SM、复标量和 Dirac 的 \(b,B\)。 [一般群公式][lwx] · [SM 规范与顶方程，附录 B.1、B.4][buttazzo]

设 \(p=(5,-3,-2)\cdot A=5D_{12}+2D_{23}\)，其中 \(D_{ij}=A_i-A_j\)。SM 的一圈投影为 44，三个新增谱组的一圈投影为零。SM、九家族、八双态、五座 Dirac 塔的两圈投影行依次为 \((15,-13,60),(90,-234,-216),(0,-16,0),(10,-98,-96)\)。\((5,-3,-2)\cdot c=0\)，所以顶只通过联立解中的 \(1/A_j\) 改变 \(p'\)。\(D_{23}'\) 的直接顶项为 \(-z/(64\pi^3)\)。

## 区间证书

原一圈能标 \(t_0=24.635646042949466\ldots\) 处，对闭顶输入带有 \(D_{12}\in(0.4583,0.4586)\)、\(D_{23}\in(-0.65480,-0.65457)\)。在 \(0\le t\le28\) 的时间管内，三支为正且 \(p'<0\)，唯一投影零点在 \(24.7780<t<24.7795\)。左端已有 \(D_{23}<-0.774\)，该夹区上 \(D_{23}'<0\)。在 \(28\le t\le\log(M_{\rm KK}/\mathrm{TeV})\)，沿用五塔曝光界和周期格和。直接顶项在三支方程中非负，在 \(p'\) 中消去，所以原高能段的首次退出估计仍给 \(A_i>13\) 和 \(p'<-1.6\)。同时 \((\log z)'\le(9/2)/(8\pi^2)\) 守住 \(z<1\) 的首次退出界。 [全谱曝光与原高能段估计][prior] · [区间复算][replay]

程序在低段对五条规范或投影方程及 \(\log z\) 联立推进。主步长 \(1/512\)，二阶 Taylor 加时间管上的三阶余项。非零标量周期动量与五塔的省略项各行合计小于 \(10^{-8}\)。在 \(A_i>10,z<1\) 内验证截尾向量场的行和 Lipschitz 常数小于 \(1/4\)，逐步加入 \(10^{-8}h e^{h/4}\) 的误差。八双态质量全盒下，重调盒的两个时间面有严格相反的 \(p\) 符号，每个固定 \(m_H\) 有唯一连续的投影根。两个质量面上 \(D_{23}\) 在整个时间区间严格变号。沿投影根用介值定理即得交点。所有符号检查覆盖所报告的闭输入带与原允许味联络。 [谱隙输入与逐步复算][replay]

## Wilson 角与实际零点

既有一圈 Wilson 相对势证书对正的重调 \(m_H\) 继续给严格零角极小。固定任一稳定首钟 \(u_0\)、顶输入和盒内交点，沿原谱作同一热核 ODE 的连续延拓，在 \(u_0,0\) 附近保持正性并使残差趋零。经典 RH 的冻结声明提供已有双钟盒计数的临界线输入。该书面计数给每个充分高的 \((U,2U]\) 至少 \(cU/\log U\) 枚计重实际零点，落入以 \(u_0,0\) 为中心、半宽 \(C/\log U\) 的盒。在固定的重调质量和两个能标下，所得零点的三支逆耦合极差趋零。有限起算高度、给定容差的编号及精确命中仍需额外证书。 [书库 #5520][book] · [原费米子相对势][energy] · [一圈 Wilson 相对势][one] · [Omega Math 第十五章][omega] · [经典 RH 冻结声明][rh] · [倍高窗计数][count]

数值证书检验带质量热权插值的跑动方程。完整物理结论还需同一减除方案下的有质量两圈图、有限匹配与 1 TeV 边界转换，并需计算相互作用修正后的 Wilson 有效势。顶输入来自 SM 的低能提取，标量表、对称性和公共热权均为此条件模型的输入。从同一主联络推出这些输入及整个统一机制仍是原问题。 [两圈插值定义][prior] · [物理匹配背景][adjacent]

## 复算

在 `replay` 源码目录或 ZIP 解包根目录使用 Python 3.12 与 python-flint 0.9.0。

~~~sh
python3 -B ch39-periodic-scalars-top-yukawa-flow.py
python3 -B -O ch39-periodic-scalars-top-yukawa-flow.py
~~~

[replay]: ch39-periodic-scalars-top-yukawa-flow.py
[prior]: ch39-periodic-scalars-two-loop-flow.md
[one]: ch39-periodic-scalars-zero-wilson-crossing.md
[rankfive]: ch39-rank-five-top-yukawa-threshold-obstruction.md
[adjacent]: ch39-adjacent-fixed-kk-coupled-two-loop-threshold-flow.md
[input]: https://arxiv.org/html/2510.01312v2#Sx1.T2
[scheme]: https://arxiv.org/html/2510.01312v2#footnote2
[lwx]: https://arxiv.org/pdf/hep-ph/0211440v3
[buttazzo]: https://arxiv.org/pdf/1307.3536#page=36
[book]: https://github.com/the-omega-institute/trureturing-books/pull/5520
[energy]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[count]: ch39-rh-reciprocal-log-dyadic-phase-boxes-fixed-scale.md
