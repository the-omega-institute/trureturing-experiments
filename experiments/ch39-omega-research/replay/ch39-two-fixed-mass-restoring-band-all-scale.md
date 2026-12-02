# 原两档质量规范流排除完整恢复角闭带

沿用原五座 Dirac 味塔、自旋 0011、两档体质量共 168 个周期复标量分量、零标量真空期望值、$M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}$ 与 1 TeV 的规范中心 $g=(0.467453,0.63811,1.0583)$。对任意适用的光滑稳定味联络、任意有号差钟 $d$ 满足

\[
9.27\le10^9|d|\le73.82,
\]

任意 $y_t(1\,\mathrm{TeV})\in[0.8573,0.8659]$ 与任意 $\mu\in[10^{13},10^{15}]\,\mathrm{GeV}$，在原共同热权的两圈规范方程与一圈 SM 顶流中，

\[
 A_i=4\pi/g_i^2>11.09,\qquad
 \Delta=\max_i A_i-\min_i A_i>0.0035.
\]

因此整个闭带内每个角、每个顶初值即使各自选择尺度，也排除原 $\Delta\le0.001$ 的匹配条件。证书复用 c8376465 的逐塔上界及独立热权导数，扩展其角域，并用闭时间管内的斜率构造切时。[原低角全尺度证书][low] · [原场表及含顶模型][fixed] · [复算][replay]

## 全塔余项

以 $t=\log(\mu/(1\,\mathrm{TeV}))$，标量表按 $(6Y,\dim r_2,\dim r_3,N_r,m_r/\mathrm{GeV})$ 排为

\[
(1,2,3,10,10^9),\ (-4,1,3,9,10^9),\ (2,1,3,9,10^9),\
(-3,2,1,15,10^9),\ (6,1,1,9,10^9),\ (1,2,3,2,0),\ (-4,1,3,1,0).
\]

沿 $b=de$、$e=(0,0,1,-1)$ 的零层热权取 $\exp[-e^{-2t}((m_r/\mu_0)^2+2(q_rM_{\rm KK}d/\mu_0)^2)]$，$\mu_0=1\,\mathrm{TeV}$。每个角盒从精确有理端点的平方构造质量平方区间，两个符号的零层完全相同。对整个闭带，最大平方根谱位移 $6\sqrt2\,(73.82\times10^{-9})$ 仍满足

\[
(\sqrt{0.12}-6\sqrt2\,(73.82\times10^{-9}))^2>0.11999,
\qquad (1-6\sqrt2\,(73.82\times10^{-9}))^2>0.99.
\]

其中第一个不等式使用已有半角色 Gram 谱隙，第二个控制标量非零动量层。由于全时段 $a=(M_{\rm KK}/\mu)^2\ge400$，完整逐塔余项仍分别小于 $1.1\times10^{-20}$（Dirac）和 $8.4\times10^{-172}$（标量）。复算重新检查原有限格和、几何尾及扩大角域的移位不等式，并验证各规范及差值行遗漏强迫量小于 $\epsilon=10^{-18}$，零层向量场各行 Lipschitz 界小于 $1/4$。[谱隙推导][gap] · [原全塔时间管][low]

## 闭角盒与闭尺度

积分变量为 $A_1,A_2,A_3,D_{12},D_{23},\log(y_t^2)$，其中 $D_{ij}=A_i-A_j$。采用步长 $1/32$，末步精确覆盖 $\log(10^{12})$。每步以半径 $1/8$ 的时间管和首次退出速度界同时控制零层流与完整流，使用零层三阶 Taylor 余项与完整流比较误差 $\epsilon h e^{h/4}$。程序在所有步检查逆耦合大于 10、$\log(y_t^2)<0$，并在 $23\le t\le\log(10^{12})$ 的每个时间管内认证两条严格下降的差 $D_{12}'<0,D_{23}'<0$。

令 $s\in[0,h]$ 是步内的精确二进有理偏移。用步首差值盒和管内完整流导数盒 $V_{12},V_{23}$ 得

\[
 D_{12}(t+s)\in D_{12}(t)+sV_{12},\qquad
 -D_{23}(t+s)\in-D_{23}(t)-sV_{23}.
\]

程序用 $D_{13}=D_{12}+D_{23}$ 的中值和导数中值选择偏移，随后只用上述整个区间的外向界判定。每项偏移皆检查落在当前步内。逐角盒取已认证的切时 $t_c=t+s$，在该时刻保有 $D_{12}(t_c)>0.001$、$-D_{23}(t_c)>0.001$，并记录两者共同严格下界。切时以前由 $D_{12}$ 下界极差，切时以后由 $-D_{23}$ 下界极差。因此切时证据覆盖全部实数尺度，包括逐参数移动的最优尺度及闭窗口两端。

从整个闭带递归二分，仅细分未取得证据的盒。最终验证 27 个闭盒首尾相接，覆盖两个端点。各盒切时及下界由程序逐行输出，其最小下界约为 0.00355019614469317，时间管的逆耦合下界约为 11.0949848821615。程序另以严格不等式确认上述 0.0035 和 11.09 的放宽值。[复算][replay]

## 算术和物理条件

按原双钟定义取 $\theta_s=\arccos(1-s/1734)$，$u_n=\{(\theta_{724}-\theta_{244})\gamma_n/(2\pi)\}$，$d_n=k_n-(\theta_{804}-\theta_{724})\gamma_n/(2\pi)$，$k_n$ 为最近整数。对每个稳定首钟 $u_n\notin\tfrac12\mathbb Z\$ 的实际正零点编号，只要差钟落在本闭带，便立即适用证书，无需枚举有限前缀或近似角点。带的有号 Haar 测度精确为 $2(73.82-9.27)10^{-9}=1.291\times10^{-7}$。沿用已公开双钟二维 Haar 等分布与首钟稳定性判据，该稳定闭带的实际计重编号自然密度等于此测度。特定有限高度的编号列表仍需指定高度范围和严格零点隔离。首钟恰在半整数的退化味背景另需其自身的规范流输入。[原等分布及算术筛选][gap] · [精确首钟稳定域][stable]

《OMEGA MATH》所引冻结 RH 负责经典非平凡零点的全局临界线位置。本报告的连续角证书、逐编号的算术筛选以及物理匹配均有各自的输入。题设额外等幅二路素数势取固定 (\lambda=5\times10^{-8})，若其恢复平衡给出本闭带，而且其 Wilson 势耦合独立于规范动能、原场表与跑动方程，则每个落入带内的稳定平衡候选均被上述规范容差排除。恢复势平衡、共同减除作用量中的真空选择、包含相互作用的有质量阈值是进一步的模型输入。[OMEGA MATH][omega] · [冻结 RH][rh]

## 复算

在本目录使用 Python 3.12.13 和 python-flint 0.9.0。

~~~sh
python3 -B -O ch39-two-fixed-mass-restoring-band-all-scale.py
~~~

程序核对固定依赖 SHA-256。实测退出 0，标准错误为空，标准输出 SHA-256 为 `bdf3ef8c4bea54af173f6da280d0ed78236e6f0b98a15dd61c4f100cde2d4ab6`。

[replay]: ch39-two-fixed-mass-restoring-band-all-scale.py
[low]: https://github.com/the-omega-institute/trureturing-experiments/blob/c8376465/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-all-scale-low-angle.md
[fixed]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[gap]: https://github.com/the-omega-institute/trureturing-experiments/blob/c8376465/experiments/ch39-omega-research/replay/ch39-small-wilson-angle-excludes-all-common-matching-windows.md
[stable]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-adjacent-serre-real-phase-separation.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
