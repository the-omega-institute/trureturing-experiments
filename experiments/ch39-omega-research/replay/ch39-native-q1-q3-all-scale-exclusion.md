# 原生 Q1+Q3 共用差钟的全尺度排除

取固定公开味模型中的 \(U=|V_{ub}|^2\)，以 \(U_{\rm ref}=0.003732^2=1.3927824\times10^{-5}\) 为参考。若原生 Q1+Q3 共用的差钟满足 \(|U/U_{\rm ref}-1|\le10^{-3}\)，则其最近整周代表 \(d\) 满足
\[
 0.0238021<|d|<0.0238348.
\]
在较宽的闭带 \(0.02379\le |d|\le0.02385\) 内，对下述两套周期标量谱和每个允许的味联络，在整个 \(1\,\mathrm{TeV}\le\mu\le2\times10^{16}\,\mathrm{GeV}\) 上有
\[
 A_i>7,\qquad \Delta=\max_{i,j}|A_i-A_j|>3.2427 .
\]
下界同时覆盖纯规范两圈和含顶两圈反馈，其中 \(y_t(1\,\mathrm{TeV})\in[0.8573,0.8659]\)。因此 \(U\) 与 \(J\) 各满足相对千分之一的任何原生共钟候选，都无法在这两套流中达到规范逆耦合的**绝对**容差 \(\Delta\le0.001\)。证明只用 \(U\) 的必要条件。 [独立复算][replay]

## 原生角的必要条件

令 \(\theta_s=\arccos(1-s/1734)\)，取 \(d=k-(\theta_{804}-\theta_{724})\gamma/(2\pi)\)，其中 \(k\) 为最近整周。固定 ba0ac9539 的 19 站壳、极点相位、Yukawa 参数和参考编号 11661。六个含长度 \(32,724,804\) 的有向三角形在两钟同转下不变。逐面把 \(\theta_{724}\) 相对于 \(\theta_{804}\) 的方向统一为正向，取极点相位乘积的平均 \(K\)。于是一切共钟输入的中性味坐标为
\[
  c=\Re(K e^{2\pi i d})=A\cos(2\pi d)+B\sin(2\pi d),\qquad
  A=\Re K,\quad B=-\Im K .
\]
参考坐标 \(c_{\rm ref}\) 由实际第 11661 枚正零点的 Arb 高度计算。该点的 Yukawa 插值重建标准 CKM 输入，故 \(U(c_{\rm ref})=U_{\rm ref}\)。[固定六面与味矩阵][flavor] · [球壳极点相位][shell] · [CKM 参数][ckm]

写 \(s=e^{i\arccos(c)/3}\)，将下型质量矩阵 \(Y\) 以参考底夸克质量归一化。对角元为实数。每个非对角元由两项实系数 Laurent 单项式组成，指数在 \([-2,2]\)。\(s\mapsto\omega s\)（\(\omega^3=1\)）给 \(Y\) 的对角酉共轭，\(s\mapsto\bar s\) 给复共轭。于是 \(H=YY^\dagger\) 的基本对称系数 \(e_j\) 是 \(s^3+s^{-3}=2c\) 的多项式。由 \(j\) 阶子式的模方，\(e_j\) 的次数至多 \(\lfloor 4j/3\rfloor\)。同理 \(H_{00},(H^2)_{00}\) 的次数至多为 1、2。取五个精确节点外向插值，复算端点与整段导数。

设 \(\lambda\) 为 \(H\) 的最大本征值，\(p(x)=x^3-e_1x^2+e_2x-e_3\)。其投影的 \(00\) 分量为
\[
 U(c)=\frac{(H^2)_{00}+(\lambda-e_1)H_{00}+e_3/\lambda}{p'(\lambda)} .
\]
在 \([-1,1]\) 的每个闭格中，程序验证 \(p(.85)<0<p(1.15)\)、\(p'>0\) 于该本征值窗且 \(p''(.85)>0\)。由 \(p''\) 随 \(x\) 增长，窗内根为最大根。区间 Newton 和对 \(p(\lambda)=0\) 隐式求导在 512 格上得到
\[
 -0.000912769<\frac{dU}{dc}<-0.000912273 .
\]
中值定理给 \(|c-c_{\rm ref}|\le U_{\rm ref}/(1000\cdot0.000912273)\)。在这个完整区间上求 \(\cos(2\pi d+\arg K)=c/|K|\) 的两支，并取最近整周的绝对值。外包端点约为 \(0.02380213025026\) 和 \(0.02383476952673\)。程序严格检查引言中的较窄十进制外包，整条流使用较宽的闭带。[味不变量][invariants] · [重谱投影与隐式导数][projector] · [复算][replay]

## 场表、热迹和微分方程

固定 \(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)、\(\mu_0=1\,\mathrm{TeV}\)、\(g(\mu_0)=(0.467453,0.63811,1.0583)\)、自旋 \(0011\) 和短 Wilson 线 \(b=de\)（\(e=(0,0,1,-1)\)）。允许的背景为原光滑、保联络 \(C_5\) 等变、自对偶荷三 \(SU(2)\) 味联络。原五座 Dirac 塔各一份，其表示依次为 \(Q,U,D,L,E\)。表中 \(q=6Y\)，\(w,c_3\) 是弱、色表示维数。行 \(H\) 仅是附加周期弱双重态。两套场表都保留同一标准模型基线与原五座塔。

| 表示 | \((q,w,c_3)\) | 两档谱周期复标量 | 八双重态谱周期复标量 |
| --- | --- | --- | --- |
| \(Q\) | \((1,2,3)\) | 10 份 \(10^9\) GeV，2 份无体质量 | 9 份 \(10^9\) GeV |
| \(U\) | \((-4,1,3)\) | 9 份 \(10^9\) GeV，1 份无体质量 | 9 份 \(10^9\) GeV |
| \(D\) | \((2,1,3)\) | 9 份 \(10^9\) GeV | 9 份 \(10^9\) GeV |
| \(L\) | \((-3,2,1)\) | 15 份 \(10^9\) GeV | 9 份 \(10^9\) GeV |
| \(E\) | \((6,1,1)\) | 9 份 \(10^9\) GeV | 9 份 \(10^9\) GeV |
| \(H\) | \((3,2,1)\) | 0 份 | 8 份 \([13673.79465,13673.79467]\) GeV |

八双重态的闭区间包含公开的一圈精确体质量。未破缺规范流使用 \(A_i=4\pi/g_i^2\)、\(t=\log(\mu/\mu_0)\)、\(a=e^{2(\log(M_{\rm KK}/\mu_0)-t)}\)、\(v=\log(y_t^2)\)。每个表示的同一个热权 \(w_r\) 同时乘一圈与两圈群系数，标准模型的权为 1。对 \(C_i(G)=(0,2,3)\)，标量 \((b_{r,i},B_{r,ij})\) 为
\[
 \left(N_r T_i/3,\ N_r T_i[4C_j+(2/3)C_i(G)\delta_{ij}]\right).
\]
Dirac 塔将 \(1/3,2/3\) 分别换为 \(4/3,20/3\)。这里 \(C_1=q^2/60\)，弱双态的 \(C_2=3/4\)，色三态的 \(C_3=4/3\)，\(T_i\) 含旁观群维数。程序从三份外尔家族、一份复 Higgs 双重态及规范项重算标准模型系数。用 \(\sigma\in[0,1]\) 将两套规范流同时包住
\[
 \begin{aligned}
 A_i'&=-\sum_r w_r\left(\frac{b_{r,i}}{2\pi}
       +\sum_j\frac{B_{r,ij}}{8\pi^2 A_j}\right)
       +\frac{\sigma c_i^t e^v}{32\pi^3},\\
 v'&=\frac{(9/2)e^v-4\pi\sum_j d_j^t/A_j}{8\pi^2},
 \qquad c^t=(17/10,3/2,2),\quad d^t=(17/20,9/4,8).
 \end{aligned}
\]
\(\sigma=0\) 时辅助变量 \(v\) 与规范流解耦，\(\sigma=1\) 是含顶处方。 [两档场表][tier] · [八双重态体质量][eight] · [两圈群系数][coefficients] · [含顶方程][flow]

### 自由格和及移角标量尾

记 \(Q[n]=|n|^2+(\sum_i n_i)^2\)、\(\Theta_0(a)=\sum_{n\in\mathbb Z^4}e^{-aQ[n]}\)。移角自由迹由 Poisson 公式的非负绕行系数逐项取模，故至多为 \(\Theta_0(a)\)。对标量加入体质量只会降低这一上界。取 \(x=e^{-a}\)。因 \(Q[n]\ge\sum_i |n_i|\)，非零格点的和至多为
\[
 F(x)=\left(\frac{1+x}{1-x}\right)^4-1
     =\frac{8x(1+x^2)}{(1-x)^4}.
\]
当 \(a>20\) 时，\(8(1+x^2)/(1-x)^4<16\)，故可用 \(\Theta_0(a)\le1+16x\)。其余时间对 \([-3,3]^4\) 精确计数。对盒外格点，取一个 \(|n_i|\ge4\)，用 \(Q[n]\ge n_i^2+\sum_{j\ne i}|n_j|\)。首项为 \(x^{16}\)，相邻平方幂项之比至多为 \(x^9\)。对四个坐标和两个符号取并集上界，得盒外尾
\[
 \frac{8x^{16}}{1-x^9}\left(\frac{1+x}{1-x}\right)^3.
\]

标量在 \(n=0\) 的权恰为 \(\exp[-a((m/M_{\rm KK})^2+2q^2 d^2)]\)，可作为全热权的下界。\(Q[n]\) 对非零整数格点为正偶整数，因此 \(\sqrt{Q[n]}\ge\sqrt2\)。由范数三角不等式，对于 \(r\ge|qd|\) 且 \(r<1/2\)，
\[
 \sqrt{Q[n+ qde]}\ge\sqrt{Q[n]}-\sqrt2\,r
 \ge(1-r)\sqrt{Q[n]} .
\]
于是全热权的上界可取 \(\Theta_0(a)\) 与零动量上界加 \(F(e^{-a(1-r)^2})\) 两者较小的一个。[自由移角的 Poisson 公式][energy]

### 原五塔的完整热迹

半角色 \(h=e/2\bmod\mathbb Z^4\) 对应自旋 \(0011\)。负手征平方由两份秩二协变标量 Laplace 算子给出。核中的平行截面与原非平凡荷三联络不相容，正谱每项给一个配对 Dirac 层。公开的 Gram 比较使用最低归一化本征截面和其两步旋转像。内积与外积两条标量线各有归一化谱隙 1。若 \(B\) 是两截面的共同点态范数上界，Gram 恒等式给总范数平方至少 \(B^2(2-B^2)\)，总导数能量至多 \(4B^2s(h)\)。因此 \(2\le B^2+4s(h)\)。Kato 热核支配给 \(B^2\le e^{3s(h)}\Theta_0(3)\)。上面的格和复算给 \(e^{0.36}\Theta_0(3)+0.48<1.985\)，故 \(s(h)>0.12\)。平坦角色的变化使每个平方根谱值最多移动 \(\sqrt2\,|qd|\)。对宽闭角带逐荷检查
\[
 g_q=\big(\sqrt{0.12}-\sqrt2\,|q|\cdot 0.02385\big)^2>0
\]
且括号严格为正。秩四热迹支配给 \(K_\theta(a)\le4\Theta_0(a)\)。在 \(a=5\) 有 \(4\Theta_0(5)<4.1\)，故 \(a\ge5\) 时还可用 \(K_\theta(a)<4.1e^{-(a-5)g_q}\)。程序保留五座塔各自的非负全谱热权区间。色与弱重数在群系数中已经计入。[半角色 Gram 界、Kato 迹支配和逐谱移动][gap]

## 连续时间证书与重放

按 \(h_{\rm step}=1/64\) 划出 1960 个完整闭步，最后截到精确端点 \(\log(M_{\rm KK}/\mu_0)\)。每步先用两端的 \(a\) 包住全时的热权。以起点区间为中心，将三个 \(A_i\) 各扩大 1，\(v\) 扩大 \(0.15\)。在扩大的盒中求包含全谱和反馈带的导数区间 \(F\)。区间计算逐步检查 \(A_i>7\)、\(h_{\rm step}\sup|F_i|<1\) 和 \(h_{\rm step}\sup|F_v|<0.15\)（末步用实际步长）。首次退出前的位移严格小于相应扩大半径，因此解留在盒内。正 \(A_i\)、有界状态与正热时间也给到步末的常微分方程延拓。

在同一盒中直接将右端投影到 \(D_{12},D_{23},D_{13}\)，其初值取同一 \(A\) 的精确线性组合。时间积分给每个坐标全步包络 \(X_{\rm start}+[0,h_{\rm step}]F\)，端点则用 \(X_{\rm start}+h_{\rm step}F\)。每步取三个投影绝对值下界中的最大者。两档谱与八双重态谱的逐步下界的最小值，分别约为 \(3.242726835528\) 和 \(3.242726837753\)，均在从零编号的第 1657 格。程序对每一格强制验证严格下界 \(3.2427\)。取样位置、任何终点拟合或高阶步进均无需作为此界的前提。

在 `replay/` 目录或公开 ZIP 的解包根目录，使用 Python 3.12.13 和 python-flint 0.9.0。程序独立重建所用输入，使用显式异常检查，在普通与优化模式中均执行全部判据。

~~~sh
python3 -B ch39-native-q1-q3-all-scale-exclusion.py
python3 -B -O ch39-native-q1-q3-all-scale-exclusion.py
~~~

普通与优化模式的标准输出逐字节一致。含末行换行共 614 字节，SHA-256 为 `475aa6dceb41f5fd326ee523facaaf46ae1dd2655c065fa17c4969b53d696cf8`。

## 有限算术证据与物理范围

冻结的经典 RH 声明是《OMEGA MATH》的临界线输入。这里的全角带排除对连续 \(d\) 逐点成立，因此也覆盖落在角带内且满足模型假设的实际零点。参考编号的区间计算和固定模型的连续时间界分别来自可复算算术与微分方程，整条排除无需对符合味容差的实际编号作枚举。早先的固定时刻窄结果适用其各自的小角带。两档谱的纯规范编号 \(991831665,1939980794\) 与含顶编号 \(1665780304,2852211511\) 的 \(|d|\) 皆在 \(10^{-7}\) 周附近。后两枚在 \(t=26.90320645\) 上的全顶带极差严格小于 \(0.0001421\) 与 \(0.0001090\)。八双重态的已证含顶连续交点在 \(5.17\times10^{-12}\) 周附近。 [OMEGA MATH][omega] · [冻结 RH][rh] · [四枚算术隔离][four-zeros] · [两档谱固定时刻结果][fixed-zeros] · [八双重态小角交点][flow]

物理前提包括同一差钟、固定场表、中心规范输入和共同热权两圈处方。要推进第 39 章的统一问题，仍须从同一作用决定跨联络的真空选择、物质内容，或者给出同一减除方案下的相互作用和有质量两圈阈值。原四问保持开放。

[replay]: ch39-native-q1-q3-all-scale-exclusion.py
[flavor]: https://github.com/the-omega-institute/trureturing-experiments/blob/ba0ac9539cdb641744054bf3a0398494f4cba1c8/experiments/ch39-omega-research/replay/ch39-chiral-neutral-flavor-phase.py
[shell]: https://github.com/the-omega-institute/trureturing-experiments/blob/ba0ac9539cdb641744054bf3a0398494f4cba1c8/experiments/ch39-omega-research/replay/ch39-arc-relative-determinant.py
[ckm]: https://github.com/the-omega-institute/trureturing-experiments/blob/ba0ac9539cdb641744054bf3a0398494f4cba1c8/experiments/ch39-omega-research/replay/ch39-shell-clock-ckm-blocks.py
[invariants]: https://github.com/the-omega-institute/trureturing-experiments/blob/ba0ac9539cdb641744054bf3a0398494f4cba1c8/experiments/ch39-omega-research/replay/ch39-flavor-invariants.py
[projector]: https://github.com/the-omega-institute/trureturing-experiments/blob/ba0ac9539cdb641744054bf3a0398494f4cba1c8/experiments/ch39-omega-research/replay/ch39-two-ckm-probabilities.py
[tier]: https://github.com/the-omega-institute/trureturing-experiments/blob/655776a7c37061b31e8888fd7f608d39fb069e07/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-periodic-scalars.md
[eight]: ch39-periodic-scalars-zero-wilson-crossing.md
[coefficients]: ch39-adjacent-fixed-kk-coupled-two-loop-threshold-flow.md
[flow]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad7a1ba2c84f038e746d6d05bc6c3cb5b3c42b79/experiments/ch39-omega-research/replay/ch39-fixed-body-wilson-top-crossing.md
[gap]: https://github.com/the-omega-institute/trureturing-experiments/blob/9ccb78954024199c7b4e956121781e8f6d2e4617/experiments/ch39-omega-research/replay/ch39-small-wilson-angle-excludes-all-common-matching-windows.md
[energy]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[four-zeros]: ch39-difference-clock-event-fft.md
[fixed-zeros]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
