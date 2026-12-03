# 原 Wilson 动能在参考曲率帧附近的冒泡荷代价

在原标记五步四环面与原秩五味规范作用上，任一泡外光滑收敛到参考曲率帧的指标 0 或 6 场序列，归一化加权作用的下极限至少为 \(1290+102\sqrt5>1394\)。因此先前任意精度逼近 55 个可缩 Wilson 迹的普通 Yang–Mills 荷三冒泡族，在蒸发其三个单位荷的极限附近全部离开原作用预算。一般结论控制每个泡点的净有符号荷之绝对值的总和。依据为下列书面分析证明，有限算术可由附脚本复算。[固定公开输入树](https://github.com/the-omega-institute/trureturing-experiments/tree/48c626c1936aeedaf0fb8e5e67ac56f4d18789ed/experiments/ch39-omega-research/replay) · [原普通 YM 反例][alias] · [原预算][budget]

## 1. 作用、量纲及拓扑

固定 \(X=\mathbb R^4/\mathbb Z^4\)，物理取向 \(dx^1\wedge\cdots\wedge dx^4\)，度量 \(g=I_4-J_4/5\)，\(\det g=1/5\)，\(dV_g=dx/\sqrt5\)，\(dx\) 为单位 Haar 正测度。每个对象是一条光滑 \(SU(5)\) 联络，允许底丛不同，要求行列式带平行平凡化。记 \(K_A\) 为反厄米曲率，\(F_A=iK_A/(2\pi)\) 为厄米周曲率。所有迹为基本表示的普通矩阵迹。在 \(g\)-正交余标架中记 \(e(A)=\sum_{a<b}\operatorname{tr}(F_{ab}^\dagger F_{ab})\)。无权作用 \(E(A)=\int_X e(A)\,dx\)。此处二形式范数按 \(a<b\) 求和。

取十个 \(d_i/13,d_j/13,-d_i/13,-d_j/13\) 的原生平移方格，以 \(W_{ij}[A](x)\) 记其和乐。定义
\[
D(W)=\frac{1}{169}\sum_{k=0}^{168} W^k,\qquad C[A](x)=\sum_{i<j}D(W_{ij})^\dagger D(W_{ij}),\qquad B[A]=17I+C[A]^2 .
\]
任意酉 \(W\) 有 \(\|D(W)\|\le1\)，故 \(0\le C\le10I\)，\(17I\le B\le117I\)。正迹配对不要求曲率与和乐交换。令
\[
r(A)=\sum_{a<b}\|F_{ab}C[A]\|_{\rm HS}^2,\qquad R(A)=\int_X r(A)\,dx .
\]
则 \(E_B(A)=17E(A)+R(A)\)，\(0\le R(A)\le100E(A)\)。这是完整场依赖的泛函。原未除 \(2\pi\) 的欧氏味作用为 \((2\pi)^2 E_B/\sqrt5\)。[秩五原作用][frame] · [方格定义][paths]

有符号的 Chern–Weil 四形式为
\[
\nu(A)=\tfrac12\operatorname{tr}(F_A\wedge F_A)
       =-\frac{1}{8\pi^2}\operatorname{tr}(K_A\wedge K_A).
\]
在这里 \(\int_X\nu=\operatorname{ind}_{\mathbb C}D_A^+=-\int_Xc_2\)，因 \(c_1=0\) 及 \(\widehat A(TX)=1\)。任意固定自旋结构均同指标。反转取向使积分和指标翻号。任意可测区域上，定向后用 Hodge 分解得到
\[
 2\nu(A)=\left(|F_A^+|^2-|F_A^-|^2\right)dV_g,
 \qquad
 e(A)\,dx=\sqrt5\left(|F_A^+|^2+|F_A^-|^2\right)dV_g.
\]
因此作为测度有 \(2\sqrt5\,|\nu(A)|\le e(A)\,dx\)，其中 \(|\nu|\) 是有符号测度的全变差。特别地，对任一地区 \(U\)，
\[
 E(A;U)\ge2\sqrt5\int_U|\nu(A)|\ge2\sqrt5\left|\int_U\nu(A)\right|.
\]
这是四维 BPS 不等式的原单位版本。等号的局部符号由自对偶或反自对偶决定。此式没有 Fourier 模截断或五线分裂假设。\(\int_U\nu\) 一般是实数，即使全空间指标是整数。[普通 YM 反例能量口径][alias] · [Atiyah–Singer 指标定理](https://annals.math.princeton.edu/1968/87-3/p07)

## 2. 缺陷不等式

设 \(A_n\) 为上述光滑联络，存在有限点集 \(P\)，在 \(X\setminus P\) 的所有紧集上，经保持酉结构的丛识别与规范变换 \(C^\infty\) 收敛到联络 \(A_\infty\)。先假设 \(A_\infty\) 延拓为整个 \(X\) 上光滑的 \(SU(5)\) 联络。若 \(\liminf E_B(A_n)=+\infty\)，任何有限下界自然成立。否则取达到该下极限的子序列。因为 \(17E\le E_B\)，曲率能量一致有界。再取子序列，有限正测度 \(e(A_n)dx\) 与有限有符号测度 \(\nu(A_n)\) 弱收敛。泡外光滑收敛确定非原子背景，故有
\[
 e(A_n)dx\rightharpoonup e(A_\infty)dx+\sum_{p\in P}\epsilon_p\delta_p,\qquad
 \nu(A_n)\rightharpoonup\nu(A_\infty)+\sum_{p\in P}q_p\delta_p.
\]
其中 \(\epsilon_p\ge0\)。逐点测度支配可写为两条正测度不等式 \(e(A_n)dx\pm2\sqrt5\,\nu(A_n)\ge0\)。取弱极限再取单点质量，得 \(\epsilon_p\ge2\sqrt5|q_p|\)。在紧空间测试常函数一，得到
\[
 \lim E(A_n)=E(A_\infty)+\sum_p\epsilon_p,
 \qquad \lim \operatorname{ind}D_{A_n}^+=\operatorname{ind}D_{A_\infty}^++\sum_p q_p.
\]

还需控制含全场和乐的原余项。对固定一条方格路径 \(\gamma:[0,1]\to X\)，使平移方格 \(x+\gamma\) 遇到泡点 \(p\) 的基点恰为 \(p-\gamma([0,1])\)。这是一条紧的分段线性有限长度路径像，四维 Haar 测度为零。十种方格与有限泡点的并仍为零集，再排除 \(P\)。其余每个基点 \(x\) 的有限路径并为泡外紧集，与 \(P\) 有正距离。用同一规范识别其邻域，平行输运由常微分方程的连续依赖性得到和乐收敛，十个矩阵在基点同时对齐。即使某条可缩方格的填充面穿过泡点也只需这条边界路径。矩阵多项式连续且曲率在基点收敛，故 \(r(A_n)(x)\to r(A_\infty)(x)\) 几乎处处。所有迹配对都规范不变。Fatou 不等式给出 \(\liminf R(A_n)\ge R(A_\infty)\)。与无权能量的缺陷相加，得到
\[
 \boxed{\liminf_n E_B(A_n)\ge E_B(A_\infty)+34\sqrt5\sum_{p\in P}|q_p|.}\tag{1}
\]
这里各 \(q_p\) 对应取下极限的能量有界子序列的测度极限。若各点荷在原序列已确定，式 (1) 对原序列的下极限直接成立。若只有固定总指标 \(k\)，弱收敛后的总荷为 \(k-\operatorname{ind}D_{A_\infty}^+\)，所以原序列亦满足 \(E_B(A_\infty)+34\sqrt5|k-\operatorname{ind}D_{A_\infty}^+|\) 的下界。若指标随 \(n\) 变化，可用指标差绝对值的下极限，因为有界能量支配指标。不同泡点的异号荷可在总指标中相消，但不在 (1) 的绝对值总和中相消。

局部整数性的条件也能在这里核验。对每个 \(p\) 取小闭球 \(U\) 避开其他泡点，球及边界分别选 \(A_n,A_\infty\) 所在丛的光滑 \(SU(5)\) 平凡化。泡外规范识别在 \(\partial U\) 给出 \(g_n:\partial U\to SU(5)\)。Chern–Simons 传递式 \(d\operatorname{CS}(K)=\nu\) 使用上述归一；积分在换规范时改变一个整数，为 \(g_n\) 的 \(\pi_3(SU(5))\cong\mathbb Z\) 绕数（符号随换框方向）。因此 \(\nu(A_n)(U)-\nu(A_\infty)(U)\) 与整数的差趋于零，由球面光滑收敛及无边界的 \(S^3\) 积分得到。极限能量测度在该边界质量为零，且逐项荷测度全变差受能量测度支配，故球内积分差的极限为 \(q_p\)，整数集合闭，\(q_p\in\mathbb Z\)。这只量化点上的净荷，未辨识同一点可能相消的多个泡的荷，也未要求一般场的能量缺陷等于 BPS 下界。若底联络仅在删点空间光滑、无已知光滑延拓，测度论的 (1) 仍适用于有限能量的底且余项按删点定义。整数性和全空间光滑 Dirac 指标关系需要另有延拓或适当的边界拓扑证据。原 Serre 自对偶族拥有可去奇点的光滑极限。[Donaldson–Kronheimer 四维规范理论](https://global.oup.com/academic/product/the-geometry-of-four-manifolds-9780198502692) · [Uhlenbeck 可去奇点](https://doi.org/10.1007/BF01947059) · [泡外极限][bubble]

## 3. 参考常曲率帧与两个普通 YM 反例

原平行五线的周曲率为 \((u,v,-u-v,u,-u)\)，\(u=e^{12}\)，\(v=e^{13}-e^{14}+e^{23}-e^{24}+3e^{34}\)。参考指标为 3。十个原生方格在全体基点上可缩，和乐本征根由各线标记通量决定。平行五线的平坦因子可以不同，只要保持行列式连接平凡，原方格读数、曲率能量及指标保持相同。若参考常曲率张量的同角色重数由平坦酉秩二块承担，也可对其通勤的环面平坦和乐同时对角化。原各线的权和能量为
\[
 (66,26,17,66,66),\qquad
 (3,15,18,3,3).
\]
故 \(E=42\)，\(E_B=1290\)，\(R=576\)。在 (1) 中底联络有这个常曲率帧就有同一能量和作用。这里有实际的平行分裂或平行中心曲率块，单纯规定逐点曲率本征值不足以确定非局部和乐。

公开的普通 YM 反例选相同中心短线 \(B_1\otimes\mathcal F_{\kappa/2}\)，把第 1、4 条换成它与荷 \(\pm3\) 的 \(SU(2)\) Serre 联络的张量积，其余三条保留。中心平方线保持原两线的行列式连接，Serre 行列式平凡，中心曲率与迹零曲率正交。平移把浓缩点置于 \((1,2,3,4)/11\)，定向反转的等距坐标交换给负荷支。每个非整数相位均满足普通无源 YM 方程，能量为 \(42+6\sqrt5\)，指标为 0 或 6。公开的 Serre 冒泡分析给出每个趋整周非整数相位序列的子序列泡外光滑极限、单点三单位荷及平坦 \(SU(2)\) 直和底。两个五阶平坦角色与原参考短线的相对平坦扭转未必相同，故可缩圈与原作用的底值相同，非可缩圈可能区分它们。两支的底总指标均为 3。[Serre 泡极限 §§4–6][bubble] · [普通 YM 反例的秩二替换、五阶角色及 55 迹][alias]

对每个趋整周非整数相位序列，应用 (1) 到达到下极限的子序列再按公开紧致性取子序列，得到
\[
 \liminf E_B(A_{t,\pm})\ge 1290+102\sqrt5\approx1518.079>1394 .
\]
因此存在一个相位邻域，使两支的每个非整数相位均满足 \(E_B>1394\)。该结论是对既有反例族本身的严格排除，未给出邻域的有效数值半径。任意固定正精度的 55 迹逼近仍可实现，但沿整周趋近的这一路径不能同时满足作用预算。已知的全部 55 项迹误差任意小，并未给出任意联络的泡外收敛到参考帧。对任意场仅有该有限读数条件时，式 (1) 不能给出同样的排除。原实际零点首钟的 Haar 等分布确保存在无穷多个非整数相位趋于整周的实际正零点编号。对每条这样的趋整周序列，两支都适用上述下界。中心或保留线的钟平坦项若随编号变化，可在紧的平坦角色环面取子序列，仍有相同底值。无需指定首个编号或二钟同时等分布。等分布没有排除整数相位命中，也没有提供具体编号的误差或作用证书。[实际零点量词][alias] · [Ford–Zaharescu](https://doi.org/10.1515/crll.2005.2005.579.145)

## 4. 能量阈值及余下的动力学缺口

| 净荷绝对值的逐点总和 | 原参考帧上的作用下界 |
| --- | --- |
| 1 | \(1290+34\sqrt5\approx1366.026\) |
| 2 | \(1290+68\sqrt5\approx1442.053\) |
| 3 | \(1290+102\sqrt5\approx1518.079\) |

若同一参考泡外极限的一族有统一作用上界 \(L<1290+34\sqrt5\)，则所有有符号点荷均为零，光滑底指标为 3 时原序列的指标最终为 3。对整个序列的这些结论要求每条能量有界子序列满足已述泡外收敛条件，或已经知道原序列泡外收敛。若只有某条子序列收敛，则结论限于该子序列。有严格正裕量的统一上界足够，单逐项严格小于临界值而下极限等于临界值不足以排除。原 \(1394\) 上界允许至多一个单位的绝对净点荷，从而只能把不同指标限于 2 或 4（或原指标 3），仍需独立排除单单位失荷，并未构造这种解。荷零的能量浓缩也未由式 (1) 排除。

原 \(1394\) 判据的五线 Maxwell 残量条件有自己的适用范围。普通 \(d_A^*K_A=0\) 是无权二次作用的驻点方程。过滤作用的首变分含 \(\int\operatorname{tr}(\delta B\sum_{a<b}F_{ab}^2)\,dx\) 及 \(\int\sum_{a<b}\operatorname{tr}((BF_{ab}+F_{ab}B)\delta F_{ab})\,dx\)。前者由平移和乐的非局部变分产生，后者经分部积分涉及反交换子的协变余微分。原参考平行场有零首变分。普通 YM 的 Serre 替换族的过滤作用驻定性未知，(1) 无需驻定性。先前的同图、等 1290 光滑零指标场是严格离壳构造，具有不同极限行为及大 Maxwell 残量。此前还已构造完整过滤作用及固定路径度量共同驻定、所有有限指定格边相同、等作用反指标的一对高能场（原生十三格共同值 1320479594970）。这不与低预算排除矛盾。低作用界本身尚不能从原过滤 Euler–Lagrange 方程推出参考泡外极限、有限迹的完整识别或解的选择。这里给出同一原作用中的条件性第二问约束，第一问规范与电弱、第二问相互作用格点手征、第三问味与质子、第四问洛伦兹引力与暗能量均未统一导出，计 0/4。[等 1290 离壳见证][budget] · [高作用完整驻点反例][high]

## 5. 有限复算

在 replay 目录运行（Python 3 标准库，保持断言启用）。脚本核对固定来源的 SHA-256、度量与逆、原五线的 Pfaffian 和二次子式、十面相位指数与权重、作用余项、三档 \(\sqrt5\) 的严格有理包络及其与预算的比较。证明中的分析收敛、量子化和动力学范围由上述书面论证及所引文献提供。

~~~sh
python3 -B ch39-filtered-action-bubble-defect.py | diff -u ch39-filtered-action-bubble-defect.json -
~~~

[复算程序](ch39-filtered-action-bubble-defect.py) · [有限数据证书](ch39-filtered-action-bubble-defect.json)

[alias]: https://github.com/the-omega-institute/trureturing-experiments/blob/48c626c1936aeedaf0fb8e5e67ac56f4d18789ed/experiments/ch39-omega-research/replay/ch39-source-free-holonomy-indices.md
[budget]: https://github.com/the-omega-institute/trureturing-experiments/blob/48c626c1936aeedaf0fb8e5e67ac56f4d18789ed/experiments/ch39-omega-research/replay/ch39-filtered-action-chiral-budget.md
[frame]: https://github.com/the-omega-institute/trureturing-experiments/blob/48c626c1936aeedaf0fb8e5e67ac56f4d18789ed/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md
[paths]: https://github.com/the-omega-institute/trureturing-experiments/blob/48c626c1936aeedaf0fb8e5e67ac56f4d18789ed/experiments/ch39-omega-research/replay/ch39-native-plaquette-finite-wilson-flavor-kinetic.md
[bubble]: https://github.com/the-omega-institute/trureturing-experiments/blob/48c626c1936aeedaf0fb8e5e67ac56f4d18789ed/experiments/ch39-omega-research/replay/ch39-cyclic-serre-integer-phase-bubbling.md
[high]: https://github.com/the-omega-institute/trureturing-experiments/blob/48c626c1936aeedaf0fb8e5e67ac56f4d18789ed/experiments/ch39-omega-research/replay/ch39-equal-action-opposite-indices.md
