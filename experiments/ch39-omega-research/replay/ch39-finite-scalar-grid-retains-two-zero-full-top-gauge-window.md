# 有限周期 \(A_4\) 标量格保留两枚实际零点的全顶规范窗

将原全顶窗中七组普通周期标量的连续动量塔换成相同边长的有限最近邻格。对每个整数 \(L\ge2\)、任一稳定首钟 \(u\in(\mathbb R/\mathbb Z)\setminus\{0,1/2\}\)、\(10^9|d|\in[93.34,93.49]\) 及 \(y_t(1\,\mathrm{TeV})\in[0.8573,0.8659]\)，在原定的 \(T=26.90320645=\log(\mu_*/(1\,\mathrm{TeV}))\) 上有
\[
 \Delta_A=\max_i A_i-\min_i A_i<0.000465,\qquad A_i=4\pi/g_i^2 .
\]
原五座 Dirac 味塔保留连续谱、自旋 \(0011\)、原味联络和原热迹界。规范流与顶汤川流采用原热权处方，标量背景取零。共同尺度为 \(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)，在 1 TeV 处取 \(g=(0.467453,0.63811,1.0583)\)。[原全顶窗][window] · [原场表、规范流与实际编号][fixed]

## 有限格与统一归一化

在超平面 \(\sum_j x_j=0\) 内，位置格由 \(\ell_j=e_j-\tfrac15\mathbf1\) 生成，即 \(A_4^\vee\)。取 \(A_4^\vee/L A_4^\vee\)，用五条最近邻轴 \(\pm\ell_j\)。任一格向量是整数五元组的正交投影，投影范数平方等于五分之一的两两差平方和。非常数整数五元组至少有四对不同，\(\ell_j\) 取到最小值 \(4/5\)。\(L=2\) 时同轴正反步可能连到同一格点，仍按两条带扭转的移步计入拉普拉斯算子。

扭转为 \(\delta=(0,0,qd,-qd,0)\)，其中 \(q=6Y\)。每个标量分量的 \(L^4\) 个动量由 \(n\in(\mathbb Z/L\mathbb Z)^5\)、\(\sum_j n_j=0\bmod L\) 枚举，计重各一。令
\[
 \varepsilon_L(n,\delta)=\Big(\frac L\pi\Big)^2
        \sum_{j=1}^5\sin^2\Big(\frac{\pi(n_j+\delta_j)}{L}\Big),\qquad
 M^2=m^2+M_{\rm KK}^2\varepsilon_L(n,\delta).
\]
每条正步的相移为 \(2\pi\delta_j/L\)，五个相移和为零。\(L/\pi\) 的选择使所有标量的低动量二次项一致。对固定整数提升 \(\sum_j n_j=0\)，其极限是 \(Q[n+\delta]=\sum_j(n_j+\delta_j)^2\)，首个色散修正为 \(-\pi^2\sum_j(n_j+\delta_j)^4/(3L^2)\)。两档体质量及其重数直接取原表。用 \((q,\dim r_2,\dim r_3,N_r,m_r/\mathrm{GeV})\) 记为
\[
 (1,2,3,10,10^9),\ (-4,1,3,9,10^9),\ (2,1,3,9,10^9),\
 (-3,2,1,15,10^9),\ (6,1,1,9,10^9),\ (1,2,3,2,0),\ (-4,1,3,1,0).
\]
热权求和使用上述总重数，每层乘 \(e^{-M^2/\mu^2}\)。

## 对所有 \(L\) 一致的热权差

令 \(\eta=6(93.49\times10^{-9})\) 及 \(a=(M_{\rm KK}/\mu)^2\)。在 \(0\le t\le T\) 上，\(a\ge a_*>1714\)，末端 \(a_*\simeq1714.87227047\)。用前四个坐标的居中代表元，每个偶数格的半格点只选一侧。前四坐标确定第五。若最大绝对余数为 \(j\ge1\)，层数至多
\[
 (2j+1)^4-(2j-1)^4=64j^3+16j .
\]
取达到 \(j\) 的坐标，加扭转后距 \(L\mathbb Z\) 至少 \(j-\eta\ge(1-\eta)j\)。在距 \(L\mathbb Z\) 至多 \(L/2\) 的代表元上用 \(\sin v\ge 2v/\pi\)（\(0\le v\le\pi/2\)），得 \(\varepsilon_L\ge4(1-\eta)^2j^2/\pi^2\)。令 \(K=1700\cdot4(1-\eta)^2/\pi^2\)，延伸壳和至所有正整数。壳多项式的相邻比至多 8，而 \((j+1)^2-j^2\ge3\)，故有限格非主层热权小于
\[
 \frac{80e^{-K}}{1-8e^{-3K}}<10^{-295}.
\]
连续标量非主层的原界为 \(4\times10^{-737}\)。它由 \(Q[n+\delta]\ge0.99Q[n]\)、\(Q[n]\ge\sum_{j=1}^4 |n_j|\) 和四个一维几何级数得出。体质量因子在两个尾界中均至多为一。[连续塔和 Dirac 尾界][fixed]

主层取 \(n=0\)，连续 \(\varepsilon=Q[\delta]=2(qd)^2\)。用 \(1-v^2/6\le\sin v/v\le1\) 在 \(|v|\le\pi\eta/2\) 上得
\[
  (1-\rho)Q[\delta]\le\varepsilon_L(0,\delta)\le Q[\delta],\qquad
  \rho=(\pi\eta/2)^2/3<2.588\times10^{-13}.
\]
置 \(x=a Q[\delta]\)。主层热权差至多 \(\rho x e^{-(1-\rho)x}\le \rho/(e(1-\rho))\)，其中共同体质量因子已用一上界。加上两个非主层尾，每组标量的全热权差严格小于 \(9.521\times10^{-14}\)。这些界对正负 \(d\) 和任意稳定 \(u\) 一致。

## 向量场比较与首次退出

用六坐标 \((A_1,A_2,A_3,D_{12},D_{23},z)\)，其中 \(D_{ij}=A_i-A_j\)、\(z=\log y_t^2\)。在 \(A_i>10,\ z<0\) 内，第 \(i\) 个规范投影对一组标量热权的系数绝对值以
\[
 \frac{|b_{ri}|}{2\pi}+\sum_{j=1}^3\frac{|m_{rij}|}{80\pi^2}
\]
上界。按原场表计算，五行对标量组求和的最大值落在 \(D_{12}\)，严格小于 \(2.1863043\)。

取 \(F_0\) 为含 SM、连续标量主层和原顶反馈的向量场。主层权只随时间和给定角变化，且介于零与一。故五个规范投影的 Jacobian 绝对行和至多为 \(\sum_{r,j}|m_{rij}|/(800\pi^2)+|c_i|/(32\pi^3)\)，此处 \(r\) 包括 SM。顶行的同类界为 \((9/2)/(8\pi^2)+\sum_j|d_j^{\rm top}|/(200\pi)\)，其中 \(d^{\rm top}=(17/20,9/4,8)\)。这里用到 \(|(1/A_j)'|\le1/100\)、\((e^z)'\le1\)，以及两差坐标不出现在右端。六行都严格小于 \(1/4\)。凸域上的无穷范数 Lipschitz 常数可取 \(1/4\)。

在原轨道 \(X\) 上把连续非主层从 \(F_0(X)\) 分出，在有限格轨道 \(Y\) 上把有限非主层及主层色散差从 \(F_0(Y)\) 分出。三个标量余项的行贡献绝对值之和由 \(2.187(9.521\times10^{-14})\) 上界。两条轨道上各自的 Dirac 项分别用 \(10^{-80}\) 上界，比较仅对 \(F_0\) 使用 Lipschitz 常数。于是速度差满足
\[
 \|Y'-X'\|_\infty
 \le \tfrac14\|Y-X\|_\infty+2.083\times10^{-13}.
\]
同起点的积分不等式给出 \(\|Y(t)-X(t)\|_\infty\le4(e^{t/4}-1)(2.083\times10^{-13})\)。在 \(T\) 上积分因子约为 \(3330.55985997\)，全程每坐标误差严格小于 \(6.94\times10^{-10}\)。

复算沿用原二阶 Taylor 步长 \(1/512\) 和最后短步，在同一个顶输入区间遍历三个角段的 \(2+16+2\) 个闭格。逐时间管核对原全塔轨道满足 \(A_i>11,\ z<-0.17\)，记录的全程包围下端约为 \(11.1199848823\)，顶坐标上端约为 \(-0.187971698819\)。有限格在首次退出 \(A_i>10,\ z<0\) 前服从上述差界，而差界小于这两个边界的正裕量，故不能在 \(T\) 前触及域边。有限格流在域内连续且局部 Lipschitz，差界还将其约束在有界的原时间管邻域内，因而可推进到 \(T\)。

三支 \(A_i\) 的极差由两次无穷范数误差控制，严格偏移小于 \(1.388\times10^{-9}\)。逐段得到

| \(10^9|d|\) 闭段 | 连续极差严格上界 | 有限格极差严格上界 |
| --- | ---: | ---: |
| \([93.34,93.38]\) | \(0.000462851490\) | \(0.000462852878\) |
| \([93.38,93.45]\) | \(0.000193\) | \(0.000193001388\) |
| \([93.45,93.49]\) | \(0.000464422686\) | \(0.000464424074\) |

## 有限编号、RH 与第 1 问的范围

原有限算术证书用全临界带计数和 Hardy \(Z\) 变号分别隔离第 **1665780304** 和 **2852211511** 枚简单临界线零点。复算使用其固定有理钟盒，检验两枚的 \(10^9|d|\) 分别落在 \((93.3795355397,93.3795355399)\) 与 \((93.4152325953,93.4152325955)\)，首钟都处于稳定域。因此两枚实际编号在每种上述有限格上都通过同一全顶窗。[编号与隔离复算][fixed]

十三味沿用原六边闭路和平均规则。九个 CKM 模方、三个下型 Yukawa 奇异值与有号 \(J\) 的组误差界分别为 \(0.000885,\ 0.000000157,\ 0.000541\)。原证书的认证域 \(|d|\le10^{-7}\) 包含本闭段和负反射。两个反射角段的总 Haar 测度精确为 \(3\times10^{-10}\)。按《OMEGA MATH》引用的冻结 RH 声明和原文的双钟频率分离及兰道公式，按解析重数计的联合命中编号自然下密度至少为 \(3\times10^{-10}\)。同一命中集适用于所有 \(L\)，目前起算高度无数值界。两枚有限编号的隔离和这里的热权比较分别由有限算术和书面模型推导给出。[联合密度][joint] · [十三味][flavor] · [OMEGA MATH][omega] · [冻结 RH][rh]

在第 1 问中，这给出指定场表、指定热权方程和给定 Wilson 角下的有限标量格匹配。仍需共同作用决定场表、Wilson 角、味联络与真空。严格的三规范耦合相等仍开放。原连续模型的零角势比较与全圆半径排除使用连续绕行行列式，有限格作用的相互作用势、径向稳定性及费米格点化需要各自的输入与验证。[原角势][fixed] · [连续全圆径向证书][radial]

## 重放

在本目录用 Python 3 和 python-flint 0.9.0 运行。入口核对全顶窗证书的 SHA-256 `a1c30f7b0ff6285967a2e835fa1bc6ad61246213bf87e6198f555a339bea984b`，经其固定依赖核对原场表、群系数、谱界与全顶窗切分，逐管重算裕量。两枚编号的全计数与变号可由原编号脚本单独重放。

~~~sh
python3 -B -O ch39-finite-scalar-grid-retains-two-zero-full-top-gauge-window.py
~~~

本版复算脚本的 SHA-256 为 `b744760f2f79ba35183e09c084742d2d4f84da925be222f54f204ff799b2cdeb`。[复算入口][replay]

[replay]: ch39-finite-scalar-grid-retains-two-zero-full-top-gauge-window.py
[window]: https://github.com/the-omega-institute/trureturing-experiments/blob/7f4c9b98acecfca2941363d08aa7847fdd52ad91/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-full-top-extended-joint-box.md
[fixed]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[joint]: https://github.com/the-omega-institute/trureturing-experiments/blob/8d7e764a5c6d53ac3ecbe85289f2e34a033ee967/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-joint-six-edge-density.md
[flavor]: https://github.com/the-omega-institute/trureturing-experiments/blob/3e6d143ca1a6c16c541401e01e04f9b89e07d5f2/experiments/ch39-omega-research/replay/ch39-six-edge-algebraic-quark-observables.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
