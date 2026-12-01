# 固定能标的两个双重态投影把近交点限制在半周窄带

在相邻步模型的原五个费米子塔中，固定自旋 0011、1 TeV 中心边界、\(M_{\rm KK}=2\times10^{16}\) GeV 和该边界确定的一圈能量 \(\mu_*=6.6994323374\ldots\times10^{14}\) GeV。令 \(\Delta=\max_i A_i-\min_i A_i\)，\(A_i=4\pi/g_i^2\)。对五步度量上每个保持原五循环的光滑自对偶荷三 \(SU(2)\) 味联络，均有
\[
 \Delta\le0.02\quad\Longrightarrow\quad
 \|d-1/2\|_{\mathbb T}<1/4000.
\]
单个零点只需读出差钟 \(d\) 即可应用此必要条件。实际前 4096 枚只有第 12 和第 1090 枚在带内。其余 4094 枚若给出光滑联络，必有 \(\Delta>0.02\)。这个排除集合包含原角覆盖所选的全部 23 枚。带内两枚的实际残差仍待确定。[中心输入、场表与能标](ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md) · [23 个覆盖编号](ch39-actual-ordinal-cover-of-unknown-fixed-scale-phase.md)

## 两条投影分别要求夸克与轻子双重态有足够的曝光量

令 \(W_r\) 为场 \(r\) 所有正 Dirac 层的有限固有时曝光量，\(r\) 按 \(Q,U,D,L,E\) 排列。在固定能标，沿用一圈方程 \(A=A^{\rm SM}-(2\pi)^{-1}\sum_r B_r W_r\)。在半周的精确交点，\(W_Q=W_L=W_o\)，其余三项都等于 \(W_e\)，记 \(W_*=W_o-W_e=14.27147027368\ldots\)。选取
\[
 k_Q=(-5,3,2)/8,\qquad k_L=(5,9,-14)/8.
\]
两者的系数和均为零。在场表上，\(2k_Q\cdot B_r=(2,-1,0,0,-1)\)，\(2k_L\cdot B_r=(0,-1,-2,2,1)\)。因此在半周精确见证处求得 \(2\pi k_Q\cdot A^{\rm SM}=2\pi k_L\cdot A^{\rm SM}=W_*\)。这两个左边只由外给的边界和能量决定。任意差钟 \(d\) 的跑动于是满足
\[
 W_Q=W_*+\tfrac12(W_U+W_E)-2\pi k_Q\cdot A,\qquad
 W_L=W_*+\tfrac12 W_U+W_D-\tfrac12 W_E-2\pi k_L\cdot A .
\]
将 \(A\) 各分量同时减去其最小值后，两个投影的绝对值分别至多为 \(5\Delta/8,7\Delta/4\)。各 \(W_r\) 非负。[固定尺度曝光量与格和约定](ch39-fixed-scale-crossing-predicts-four-light-dirac-masses.md)

## 差钟到半周的距离决定哪一条投影排除近交点

记 \(h=\|d-1/2\|_{\mathbb T}\)，对荷 \(q\) 记 \(r=\|1/2+qd\|_{\mathbb T}\)。若该塔最低归一化平方本征值为 \(s\)，两个五循环旋转角色的 Gram 估计给 \(s\ge r^2(2-B^2)\)，其中 \(B^2\le e^{Ts}\Theta(T)\)，\(\Theta(T)=\sum_{n\in\mathbb Z^4}e^{-T(|n|^2+(\sum_i n_i)^2)}\)。取 \(r_0=3/4000\)，\(g=0.999 r_0^2\)。若 \(r\ge r_0\) 且 \(s\le g\)，则 \(B^2\le e^{6g}\Theta(6)<1.001\)，从而 \(s>g\)，矛盾。[两个旋转角色的谱界，§§2–3](ch39-equivariant-low-spectrum-spin-gauge-obstruction.md)

对平方谱隙 \(g'>0\)，热迹在归一化时间 6 至多为 \(4\Theta(6)<4.001\)。上端能量给 \(a=(M_{\rm KK}/\mu_*)^2>891\)。由半群估计和曝光量的积分定义，整座塔满足
\[
 W_r\le \frac{4.001}{2}e^{6g'} E_1(891g'),\qquad
 E_1(x)=\int_x^\infty e^{-v}\,\frac{dv}{v}.
\]
把正积分延伸到无穷只用于上界，原阈值的两个能标均有限。在 \(g'=g\) 时右端小于 14.04920。[全塔热支配与曝光积分](ch39-fixed-scale-crossing-predicts-four-light-dirac-masses.md)

- 若 \(h\ge3/4000\)，夸克双重态 \(q=1\) 有 \(r=h\ge r_0\)。由 \(W_Q\) 的投影得 \(\Delta>0.0565\)。
- 若 \(1/4000\le h<3/4000\)，轻子双重态 \(q=-3\) 有 \(r=3h\ge r_0\)。带电轻子单态 \(q=6\) 有 \(r\ge1/2-6h>0.4955\)。在 \(T=3\)，\((2-e^{0.3}\Theta(3))(0.4955)^2>0.1\)，同一反证给该塔平方隙大于 0.1，故 \(W_E<10^{-38}\)。由 \(W_L\) 的投影得 \(\Delta>0.02021\)。

## 实际编号与密度

对实际零点纵坐标 \(\gamma_n\) 按重数编号，取 \(d_n=(\theta_{724}-\theta_{804})\gamma_n/(2\pi)\bmod1\)，其中 \(\theta_D=\arccos(1-D/1734)\)。程序以 Arb 包围前 4096 枚的差钟距离，逐项严格判定在开带的哪一侧。角覆盖的 23 枚中第 3366 枚最靠近半周，距离仍在 \((0.00028651,0.00028652)\) 周。首钟决定的光滑联络即使未知，这些带外编号都已超过容差。对所有后续编号，差钟等分布给带外集合自然密度 \(1999/2000=99.95\%\)。因此在指定固定能标和光滑背景条件下至多有上密度 \(1/2000\) 的编号能通过此容差。这个密度论证沿用已有零点等分布结果。原四个统一问题仍开放。[差钟等分布](ch39-actual-zero-native-gauge-threshold-resonance-density.md) · [复算程序](ch39-fixed-energy-two-doublet-projections.py)

在本目录执行 `python3 -B ch39-fixed-energy-two-doublet-projections.py`。程序使用 python-flint 的 Arb 有向区间，按有理数核对两个群迹投影，核对热迹和排除常数，再对前 4096 枚逐号分类。
