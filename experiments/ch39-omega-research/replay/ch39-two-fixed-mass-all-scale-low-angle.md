# 两档固定质量的低角标量真空排除全尺度匹配

沿用原五座 Dirac 味塔、自旋 \(0011\)、两档体质量的 168 个周期复标量分量、零标量 VEV、\(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)，以及 1 TeV 规范中心 \(g=(0.467453,0.63811,1.0583)\)。在这套共同热权的两圈规范方程和一圈标准模型顶流中，对任意原稳定首钟 \(u\notin\tfrac12\mathbb Z\)、任意有号差钟 \(|d|\le1.874\times10^{-9}\) 周、任意 \(y_t(1\,\mathrm{TeV})\in[0.8573,0.8659]\) 和任意 \(\mu\in[10^{13},10^{15}]\,\mathrm{GeV}\)，三支逆耦合 \(A_i=4\pi/g_i^2\) 均大于 \(10\)，而且
\[
\Delta=\max_i A_i-\min_i A_i>0.00118.
\]
原来的固定尺度排除由此扩展到整个允许物理尺度。两枚已认证的含顶匹配零点有 \(|d|>9.33\times10^{-8}\) 周，处在另一段角窗。[原场表和两枚实际匹配编号][fixed] · [匹配窗延伸][joint] · [Arb 复算][replay]

## 用耦合差覆盖全时间窗口

令 \(t=\log(\mu/(1\,\mathrm{TeV}))\)、\(D_{ij}=A_i-A_j\)。对每个闭角盒及整个顶初值带，复算在所有 \(23\le t\le\log(10^{12})\) 上验证 \(D_{12}'<0\) 与 \(D_{23}'<0\)。时间 \(23\) 严格早于允许尺度下端 \(\log(10^{10})\)。程序在每个盒里认证同一个有理时刻 \(t_c\)，使 \(D_{12}(t_c)>0.00118\) 与 \(-D_{23}(t_c)>0.00118\)。在 \(t\le t_c\) 时，\(D_{12}(t)\ge D_{12}(t_c)\)。在 \(t\ge t_c\) 时，\(-D_{23}(t)\ge-D_{23}(t_c)\)。两项各自下界极差，故涵盖整个闭尺度及每个参数的最优能标。

对给定参数，\(D_{13}=D_{12}+D_{23}\) 也严格下降。若 \(D_{13}\) 在允许区间有零点，零点上 \(D_{12}=-D_{23}>0\)，极差等于这两个有号差的共同值。此前衰减的 \(D_{12}\) 给出下界，此后增大的 \(-D_{23}\) 给出下界。因此零点是极差的最小位置。若 \(D_{13}\) 在窗口始终为正，\(D_{12}>0\) 且 \(\Delta=\max(D_{12},D_{13})\)，最小位置是右端。若始终为负，\(D_{23}<0\) 且 \(\Delta=\max(-D_{23},-D_{13})\)，最小位置是左端。分界时刻证书同时适用这三种情形，避免逐参数定位根。

## 逐塔热权和时间积分

全时段的热参数 \(a=(M_{\rm KK}/\mu)^2\ge400\)，上能标处取等号。公开半角色 Gram 与热核估计在 \(d=0\) 给 Dirac 塔的平方隙 \(>0.12\)，以及统一热迹 \(K_\theta(5)<4.1\)。短线 \(e=(0,0,1,-1)\) 上，角色的长度移位至多 \(6\sqrt2\,|d|\)。奇异值界给整窗每个稳定联络的移角平方隙 \(>0.11999\)。故每座遗漏 Dirac 塔的热权 \(<4.1e^{-(400-5)0.11999}<1.1\times10^{-20}\)。周期标量非零动量的移角后平方型至少为原平方型的 \(0.99\) 倍。以 \(x=e^{-396}\) 和 \(Q[n]\ge\sum_i|n_i|\) 求和，每个高层热权 \(<8x(1+x^2)/(1-x)^4<8.4\times10^{-172}\)。程序以四维动量格有限立方和及一维几何尾独立重算 Gram 和热迹的数值条件，并用各表示的规范系数认证完整流在 \(A_i>10,\ \log(y_t^2)<0\) 内的逐行强迫误差 \(<10^{-18}\)。[统一谱隙推导][gap] · [原全塔规范流][fixed] · [纯规范两圈对照][gauge]

标量零层的质量平方是 \((m_r/\mu_0)^2+2(q_rM_{\rm KK}d/\mu_0)^2\)，其中 \(\mu_0=1\,\mathrm{TeV}\)、\(q_r=6Y_r\)。每格从有理角端点的平方构造质量上下界，第一格包含 \(d=0\) 的退化零质量层。对角的两个符号，零层相同，逐塔余项界同时有效。积分复用已公开的独立热权导数表达式。每步用首次退出法验证完整流和截断流的共同时间管，在管内检查 \(D_{12}'\)、\(D_{23}'\) 的符号并围住截断流三阶余项。截断流逐行 Lipschitz 常数 \(<1/4\)，故步长 \(h\) 的完整流区间另加半径 \(10^{-18}he^{h/4}\)。固定步长为 \(1/128\)，末步到 \(\log(10^{12})\)。角盒由原固定尺度的几何分段开始，只细分暂未认证的段。程序核对所有成功盒首尾相接，覆盖整个 \([0,1.874\times10^{-9}]\)。[原固定尺度与独立导数][prefix] · [全尺度复算][replay]

## 有限前缀和模型边界

第 \(138053051\) 枚正 ζ 零点由精确二进有理高度护栏的全临界带计数和 Hardy \(Z\) 异号隔离，复算直接重做这两项。它有 \(d\simeq-1.87334035640566\times10^{-9}\) 周，且首钟到半整数格的距离严格大于 \(0.0259\)。原完整绕行势在 \([0,1/12]\) 上随 \(|d|\) 严格上升，外弧能量高于该见证点。因而任何包含该编号的有限前缀中，每个纯标量最小点都在本证书的低角窗内。这也适用于先限制在原稳定紧集再最小化。凡首钟稳定的这类最小点，即使逐点调节允许的 \(\mu\) 和 \(y_t\)，仍无法达到 \(\Delta\le0.001\)。[势的角序与前缀论证][prefix] · [全圆径向证书][radial]

《OMEGA MATH》引用的冻结 RH 声明确立经典 ζ 非平凡零点的全局临界线位置。该编号的隔离与双钟区间来自有限算术复算，前缀排序用原标量一圈势，排除用上述固定热权物理模型。要从同一作用量选择味联络、Wilson 角和半径，还需跨味联络的共同减除势、相互作用与径向项。由物理两圈匹配验证该处方还需同一重整化方案下的有质量阈值。[OMEGA MATH][omega] · [冻结 RH 声明][rh] · [原含顶流和势的输入][fixed]

## 复算

在公开实验分支的本目录使用 Python 3.12 与 python-flint 0.9.0。程序核对三个公开依赖的 SHA-256，重新验证有限见证、势界、全塔尾、闭角覆盖和全时间差界。22 个闭角盒全部通过，逐盒所得下界的最小值约为 0.00135848747042。实测退出 0，标准错误为空，标准输出 SHA-256 为 `56b182556ff651a23fe188c959ef7f5bfe25d435bd54b6af4307b1b8454eecc1`。

~~~sh
python3 -B -O ch39-two-fixed-mass-all-scale-low-angle.py
~~~

[replay]: ch39-two-fixed-mass-all-scale-low-angle.py
[fixed]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[joint]: https://github.com/the-omega-institute/trureturing-experiments/blob/17f1d31acc8adbf52fac280f093ffbbd1561e7e5/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-full-top-extended-joint-box.md
[gauge]: https://github.com/the-omega-institute/trureturing-experiments/blob/68d558e8cad3d8e97b1a40569f488456ced1a68c/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-pure-gauge-actual-zeros.md
[prefix]: https://github.com/the-omega-institute/trureturing-experiments/blob/c8faee754410b1c356df80e1a01d21ce784814b6/experiments/ch39-omega-research/replay/ch39-periodic-scalars-arbitrary-prefix-minimum.md
[gap]: ch39-small-wilson-angle-excludes-all-common-matching-windows.md
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
