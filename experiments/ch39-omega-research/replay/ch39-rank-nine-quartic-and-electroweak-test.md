# 秩九交点的希格斯四次项与电弱破缺检验

秩九 \(N=26\) 谱在尖阈值一圈 EFT 中给出规范交点 \(\mu_*\simeq1.266575326829\times10^{10}\) GeV。用发表的 SM 边界样本输入该 EFT，中心结果为
\[
-0.005968 < \lambda_{\overline{\rm MS}}(\mu_*) < -0.005875 .
\]
这组中心值排除在交点直接施加零四次项。独立放宽低能输入的检验盒允许两种符号。经典势中的正 KK 二次项和正四次项给出 \(v=0\)，而指定的一圈流保持二次项的符号。观测到的电弱真空需要另行确定一个负的二次匹配贡献。这里检验的是指定的四维截断。 [秩九证书 \(532584080c\)](https://github.com/the-omega-institute/trureturing-experiments/blob/532584080c047319c10725c6b333f7ebc35a46ad/experiments/ch39-omega-research/replay/ch39-six-short-pairs-bulk-higgs-gauge-witness.md)

## 场表、边界与约定

令 \(V(H)=m^2 H^\dagger H+\lambda(H^\dagger H)^2\)，以及 \(g_Y^2=(3/5)g_1^2\)。取周期自旋，并以三个 SM 家族、一个复标量双重态和 SM 规范场为基线。用 \(\mu_0=1000\) GeV 的 \(\overline{\rm MS}\) 共同边界。六个无新 Yukawa 的 Dirac \(L=(1,2)_{-1/2}\) 和六个 Dirac \(E^c=(1,1)_{+1}\) 只改变一圈规范系数。\(E^c\) 与其共轭给出相同的规范系数。复用原有理证书的 \(h_{\rm KK}\in(124.5586378842,124.5586378844)\) GeV 和 \(\mu_*\in(12665753268.28,12665753268.30)\) GeV。每个阈值开启三份，顺序如下。 [原秩五谱与复算 \(b4268aef0\)](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [秩九谱与交点复算](ch39-six-short-pairs-bulk-higgs-gauge-witness.py)

| 阈值 | 质量公式 | 近似质量（GeV） | 三份的 \(\Delta b\) |
| --- | --- | ---: | --- |
| \(E^c_-\) | \(24h_{\rm KK}\) | 2989.407309 | \((12/5,0,0)\) |
| \(L_-\) | \(25h_{\rm KK}\) | 3113.965947 | \((6/5,2,0)\) |
| \(L_+\) | \(27h_{\rm KK}\) | 3363.083223 | \((6/5,2,0)\) |
| \(E^c_+\) | \(28h_{\rm KK}\) | 3487.641861 | \((12/5,0,0)\) |

基线取 \(b_{\rm SM}=(41/10,-19/6,-7)\)，依次加表中增量。取 \(t=\log(\mu/\mu_0)\)，则 \(D_i=1/g_i^2\) 按 \(dD_i/dt=-b_i/(8\pi^2)\) 连续分段仿射演化。三个规范平方耦合在交点均约 \(0.42684416\)。在每个 \(m_f\) 处连续匹配，有限匹配项取零。在局域四维理论中，质量不随 \(H\) 变化的旁观 Dirac 场的一圈费米行列式给出规范真空极化，直接的 \(H^\dagger H\) 和 \((H^\dagger H)^2\) 匹配系数在本截断均为零。固定版本 \(c93ba2368\) 给出类空动量减除的单塔证书，其有限核用于说明边界方案依赖。本文沿用秩九尖阈值证书的边界。 [\(c93ba2368\) 类空单塔证书](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-spacelike-vacuum-polarization-dirac-thresholds.md) · [相对 Dirac 有限转换](ch39-relative-dirac-boundary-scheme.md)

规范输入和 \(y_t\) 取 Antusch、Hinze、Saad 表 2 的 1 TeV 列。同表的其余带电 Yukawa 边际上界用于完整 SM Yukawa 的区间比较。表中没有 \(\lambda\)。四次项取 Martin 与 Robertson 的式 (1.11)，将 \(173.1\) GeV 的 SM \(\overline{\rm MS}\) 样本 \(\lambda=0.12603842\) 连同该式中所有无量纲初值用已钉的 SMDR beta 跑到 1 TeV。该样本用式 (1.10) 的 \(125.1\) GeV 实验输入完成弱尺度匹配。从 1 TeV 向上使用本节的指定一圈方程。只改低能转换为 SM 一圈时得到 \(\lambda(\mu_0)\simeq0.0955381454\)，也进入比较。两组发表的输入各自来自不同 SM 提取，以下组合是对固定规范见证的检验，联合实验拟合需要共同的低能似然和矢量型场匹配。 [Antusch、Hinze、Saad 表 2](https://arxiv.org/html/2510.01312v2#Sx1.T2) · [Martin 与 Robertson，式 (1.10)–(1.11)](https://arxiv.org/abs/1907.02500) · [已有的 SMDR 区间复算](ch39-shell-gw-smdr-quartic.py)

| \(1\) TeV 参数 | 中心值 | 本文用于敏感性检验的区间 |
| --- | ---: | --- |
| \(g_1\) | \(0.467453\) | \([0.467426,0.467480]\) |
| \(g_2\) | \(0.63811\) | \([0.63808,0.63814]\) |
| \(g_3\) | \(1.0583\) | \([1.0553,1.0613]\) |
| \(y_t\) | \(0.8616\) | \([0.8573,0.8659]\) |
| \(\lambda\) | \(0.096274702\)（约） | \([0.09570,0.09866]\) |

前三项及 \(y_t\) 的区间是表 2 的边际半宽。四次项的检验区间包住本实验目录此前采用的三个 SMDR 样本在 1 TeV 的结果 \(0.0957099,0.0971913,0.0986557\)（近似值）。实验质量扰动引起四次项变化的尺度可由 Buttazzo 等式 (55) 的弱尺度斜率 \(d\lambda(M_t)/dM_h\simeq0.00206/{\rm GeV}\) 核对。表中笛卡尔积是确定性检验域。所有行都固定原 \(N=26\) 质量和报告的中心交点能量。移动规范输入后，该能量处的三支规范耦合一般有剩余差。 [SMDR 的三个低能样本](ch39-shell-gw-smdr-quartic.py) · [Buttazzo 等，式 (55)](https://doi.org/10.1007/JHEP12(2013)089)

## 一圈方程与区间证明

改用 \(\tau=t/(16\pi^2)\)，下文撇号表示对 \(\tau\) 求导。令 \(P_f=Y_f^\dagger Y_f\)，并定义
\[
T=3\,\operatorname{tr}(P_u+P_d)+\operatorname{tr}P_e,\qquad
Q=3\,\operatorname{tr}(P_u^2+P_d^2)+\operatorname{tr}P_e^2 .
\]
无右手中微子 Yukawa。取 \(W=g_2^2,\ U=g_Y^2\)，则
\[
\lambda'=24\lambda^2+(4T-9W-3U)\lambda-2Q
+\frac38\left[2W^2+(W+U)^2\right].
\]
设 \(x=y_t^2\) 是 \(P_u\) 的最大本征值，\(e_t\) 是相应单位本征向量，\(T_\ell=T-3x\)，\(Q_\ell=Q-3x^2\)。上型矩阵 beta 取共同左手弱味空间的约定 \(Y_u'=Y_u[\frac32(P_u-P_d)+T-C_t]\)，其中 \(C_t=\frac{17}{20}g_1^2+\frac94 W+8g_3^2\)。因此
\[
x'=2x\left[\frac92 x-C_t+T_\ell-\frac32 e_t^\dagger P_d e_t\right].
\]
在本征值简并处用单侧导数取得相同不等式。只保留顶夸克时取 \(T_\ell=Q_\ell=0\)，中心解给 \(y_t(\mu_*)\simeq0.5448399543\) 与 \(-0.005912269<\lambda(\mu_*)<-0.005912267\)。 [Luo 与 Xiao，式 (2)–(5)、(9)](https://arxiv.org/abs/hep-ph/0207271) · [Buttazzo 等，附录 B，式 (96)–(103)](https://arxiv.org/pdf/1307.3536)

完整 Yukawa 的包围只用本征值和正半定性，因此容许任意 CKM。记 \(S_u=\operatorname{tr}P_u-x\)、\(S_d=\operatorname{tr}P_d\)、\(S_e=\operatorname{tr}P_e\)。复算核验 \(x(0)<0.76\)、\(S_u(0)<1.1\times10^{-5}\)、\(S_d(0)<2.0\times10^{-4}\)、\(S_e(0)<1.03\times10^{-4}\)。在整个能窗 \(\tau<0.104\)，分段规范场满足 \(g_1^2>0.21,\ W>0.38,\ g_3^2>0.42\)。只要 \(x\le0.76,\ S_d\le2.0\times10^{-4},\ S_e\le1.7\times10^{-4}\) 且 \(S_u\le1.1\times10^{-5}\)，有 \(T_\ell<0.00081\)。色支及弱支的负项 \(\frac94 W+8g_3^2\) 压过每个上、下型本征值方程的正项。上型逐本征值的最大正项小于 \((9/2)0.76+0.00081\)，下型小于 \(3(0.76)+0.00081+(3/2)(2.0\times10^{-4})\)。下型和上型较轻本征值之和因而各自保持其上界。轻子即使舍去规范抑制，亦满足 \(S_e'\le 2[3(0.76)+0.00081+(3/2)(1.7\times10^{-4})]S_e\)，在 \(\tau<0.104\) 保持其界。首次出界论证闭合上述四个不等式。由 \(\operatorname{tr} P^2\le(\operatorname{tr}P)^2\) 得 \(Q_\ell<1.5\times10^{-7}\)。

在顶项方程中，\(0\le T_\ell-\tfrac32 e_t^\dagger P_d e_t\le T_\ell\)。以此区间的两个端点和规范输入角点分别求上下界。四次项右端在所验证的 \(-0.04<\lambda<0.104<x\) 内随 \(x\) 下降，随 \(W,U\) 上升。对 \(W,U\) 的偏导分别为 \(-9\lambda+\tfrac34(3W+U)\) 和 \(-3\lambda+\tfrac34(W+U)\)，均为正。完整四次项的剩余项 \(4\lambda T_\ell-2Q_\ell\) 的绝对值小于 \(4(0.104)(0.00081)+2(1.5\times10^{-7})\)。对两个光滑比较方程施加这项的常数上下界。取相应的初值、规范轨迹与顶项轨迹，标量解的比较原理包围完整四次项。两条包围解始终位于所用的 \(\lambda\) 区间内，因此实际轨迹也满足比较所需的范围。

每次跨步在一个阈值分段内完成。对当前状态盒 \(X\) 找到严格包含 \(X+[0,\Delta]F(B)\) 的盒 \(B\)。这给出从 \(X\) 出发的轨迹管，进而以起点区间的四阶 Taylor 多项式和轨迹管上的五阶系数包围终点。五段分别取 \(32,32,32,32,256\) 步。域、分段时长、对数、末步余项和端点比较均经 Arb 外包。复算首先执行原有理谱证书，同时校验所调用的源文件摘要。 [区间复算脚本](ch39-rank-nine-quartic-and-electroweak-test.py)

| 固定在报告的 \(\mu_*\) 读数 | 完整 SM Yukawa 的 \(\lambda(\mu_*)\) 外包 |
| --- | --- |
| 中心边界 | \((-0.005968,-0.005875)\) |
| 仅将 SM 四次项边界换为一圈转换结果 | \((-0.006934,-0.006841)\) |
| 仅改变三个规范输入 | \((-0.006642,-0.005206)\) |
| 仅改变 \(y_t(\mu_0)\) | \((-0.009468,-0.002455)\) |
| 规范、顶和四次项的联合检验盒 | \((-0.010914,\phantom{-}0.001363)\) |
| 三个规范上端点、顶下端点及四次项上端点 | \((0.001270,0.001363)\) |

## 零四次边界的匹配条件

Haba、Matsumoto、Okada、Yamashita 的五维 Wilson 线 Higgs 在紧致化匹配尺度 \(1/(2\pi R)\) 用 \(\lambda_{\rm GHU}=0\)，其式 (13)–(16) 用中性实场的四阶导数定义有效耦合。若只比较树级系数，他们的 \(h^4/4!\) 归一给出 \(\lambda_{\rm GHU}=6\lambda\)。Carson 与 Okada 的低能 RG 实现用两倍于本文的四次归一，式 (18) 明写这个倍数，式 (22) 在 \(M_{\rm KK}\) 施加零四次项，且模型的新增 Yukawa 另有规范边界。因而零值对乘法归一不变。把它作为本 EFT 在 \(\mu_*\) 的零 \(\overline{\rm MS}\) 四次边界，要求同尺度、同方案及指定有限匹配。 [Haba 等，§III，式 (13)–(16)](https://doi.org/10.1088/1126-6708/2006/02/073) · [Carson 与 Okada，式 (18)、(22)](https://arxiv.org/pdf/1510.03092)

在固定中心规范和顶输入时，使 \(\lambda_{\rm EFT}(\mu_*)=0\) 所需的 \(\lambda_{\rm EFT}(\mu_0)\) 位于 \((0.1006,0.1010)\)。复算在两端给出相反的严格符号。规范和 Yukawa 的一圈方程独立于 \(\lambda\)，所以固定其余输入时，四次方程的解按初值严格排序。连续性和唯一性给出每条固定允许 Yukawa 轨迹的唯一零边界初值。若保持已取的中心低能输入并要求 \(\lambda_{\rm UV}(\mu_*)=0\)，令 \(\lambda_{\rm UV}=\lambda_{\rm EFT}+\Delta\lambda\)，所需有限项 \(\Delta\lambda\in(0.005875,0.005968)\)。联合检验盒的正、负见证表明，若允许这些独立输入同时变化，不能沿用中心排除。

秩九的几何 KK 标尺为 \((1.22,1.84)\times10^{16}\) GeV。若要在该标尺应用文献的紧致化匹配条件，还需指定全塔、标量作用量及有限转换。把零边界放在较低的 \(\mu_*\) 只是对一个指定匹配假设的检验。文献中的 Wilson 线标量和新 Yukawa 顶角也需要额外构造，秩九证书提供的是带正内协变动量质量的味中性体双重态。 [秩九标尺与场表](ch39-six-short-pairs-bulk-higgs-gauge-witness.md) · [Wilson 线对称性与匹配尺度](https://arxiv.org/abs/hep-ph/0511046)

## 正几何质量、真空与二次项

在同一树级匹配尺度定义 \(m^2=h_{\rm KK}^2+\Delta m^2\)，则 \(h_{\rm KK}^2\simeq15514.854272\ {\rm GeV}^2\)。令 \(z=H^\dagger H\ge0\)。若 \(\lambda>0\) 且 \(\Delta m^2=0\)，\(dV/dz=h_{\rm KK}^2+2\lambda z>0\)，唯一极小点是 \(H=0\)，故 \(v=0\)。要在正四次项时产生 \(v>0\)，总系数必须为负，条件是 \(\Delta m^2<-h_{\rm KK}^2\)。在中性方向取 \(H=(0,(v+\varphi)/\sqrt2)\)，则
\[
v^2=-m^2/\lambda,\qquad
m_{\varphi,\mathrm{tree}}^2=2\lambda v^2=-2m^2 .
\]
用 \(v_{\rm tree}=(\sqrt2G_F)^{-1/2}=246.21965\) GeV 和独立实验输入 \(M_h=125.1\) GeV 作树级演示，令 \(m_{\varphi,\mathrm{tree}}=M_h\)。得到 \(m^2\simeq-7825.005\ {\rm GeV}^2\)、\(\lambda_{\rm weak}\simeq0.129074\) 和 \(\Delta m^2\simeq-2.333986\times10^4\ {\rm GeV}^2\)。该差值使用同尺度的树级系数。实际极点和真空匹配需标量自能、真空位移与共同的重整化方案。几何谱的 \(124.5586378843\) GeV 在这里仅作正二次项的平方根。 [实验输入及 \(\overline{\mathrm{MS}}\) 匹配，Martin 与 Robertson §I、§V](https://arxiv.org/abs/1907.02500)

同一 \(\overline{\rm MS}\) 约定下，式 (100) 给出
\[
16\pi^2\frac{dm^2}{dt}
=m^2\left[12\lambda+2T-\frac92g_2^2-\frac32g_Y^2\right].
\]
每段的解为 \(m^2(t_b)=m^2(t_a)\exp[\int_{t_a}^{t_b}(12\lambda+2T-\tfrac92g_2^2-\tfrac32g_Y^2)\,dt/(16\pi^2)]\)。乘子严格为正，连续的尖阈值匹配也保持符号，故整个一圈能窗不能从正的 \(m^2\) 跑到负值。四次项可以变号，因为它有独立于 \(\lambda\) 的规范和 Yukawa 项。即便在某一高尺度 \(\lambda<0\)，取 \(m^2>0\) 的固定四次多项式也只有原点局部极小及一个非零径向极大，随大场无界，不能提供稳定的非零电弱极小。在更大场域判定真空寿命需要更完整的有效势。 [Buttazzo 等，式 (100)](https://arxiv.org/pdf/1307.3536)

## 复算与四问范围

在本目录以 Python 和 python-flint 0.9.0 运行。输出包括上游质量证书、四组阈值、两种低能转换、四次项区间、反求的零边界及树级二次项。 [复算脚本](ch39-rank-nine-quartic-and-electroweak-test.py)

~~~sh
python3 -B ch39-rank-nine-quartic-and-electroweak-test.py
~~~

原四问仍开放。第一问需要从同一主联络导出物理规范阈值、希格斯极点与电弱标度所需的匹配。第二问仍缺非微扰相互作用格点外尔三代与动力学选择。第三问仍缺跨零点的味折叠律和紫外重子算符裁决。第四问仍缺洛伦兹自旋二引力、绝对尺度和辐射稳定的暗能量。 [《量子计算的几何直觉》§33.9](https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [《Omega 统一论》§15.3](https://github.com/the-omega-institute/trureturing-books/blob/main/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md)
