# 任意有限零点前缀的标量角真空排除固定尺度匹配

取第 39 章原两档场表的 168 个周期复标量分量（153 个体质量为 \(10^9\,\mathrm{GeV}\)，15 个无体质量），在 \(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\) 固定形状、外部度量及零标量背景。令 \((u_n,d_n)\) 为第 \(n\) 枚正 ζ 零点的原双钟，按高度及重数编号，差钟 \(d_n\) 取最近整周的有号代表。对**每个**有限前缀 \(1\le n\le N\)、\(N\ge138053051\)，逐实际角最小化完整四维标量一圈能量时，**每个**最小点都满足
\[
 |d_n|\le |d_{138053051}|<1.874\times10^{-9}\ {\rm 周}.
\]
在任一原允许稳定味联络上，闭角段 \(0\le |d|\le1.874\times10^{-9}\) 和整个 \(y_t(1\,\mathrm{TeV})\in[0.8573,0.8659]\) 上，固定 \(t_*=\log(\mu/(1\,\mathrm{TeV}))=26.90320645\)，三支全塔逆耦合都大于 \(20\)，且其绝对极差 \(\Delta>0.248>0.001\)。因此每个首钟稳定的前缀标量极小点都严格不达标。先将候选限制到稳定紧集 \(K=\{u:\operatorname{dist}(u,\tfrac12\mathbb Z)\ge0.0259\}\)，再取**每个**此类前缀的标量极小点，也有同一角界及同一全顶排除。第 138053051 枚本身在 \(K\) 内。[两档场表和固定尺度][flow] · [首钟稳定域][stable] · [独立 Arb 复算][replay]

## 有限见证

取 \(\theta_j=\arccos(1-j/1734)\)、\(u=\{(\theta_{724}-\theta_{244})\gamma/(2\pi)\}\)、\(d=k-(\theta_{804}-\theta_{724})\gamma/(2\pi)\)。从 7fe79f9f 取高度两护栏 \(j/2^{72},(j+3)/2^{72}\)，其中 \(j=272484994476216823188820224579\)。复算在这两个精确二进有理点验证全临界带计数分别为 \(138053050\) 和 \(138053051\)，并验证临界线 Hardy \(Z\) 严格异号。该盒隔离一枚单重临界线零点。对整个高度盒取 \(k=511300\)，得到 \(d\approx-1.87334035640566\times10^{-9}\)，以严格球比较核对 \(-1.874\times10^{-9}<d<0\)。首钟满足 \(0.47409<u<0.47410\)，到半整数格的距离严格大于 \(0.0259\)。这些检查只涉及这一枚零点。[7fe79f9f 的高度护栏][ordinal] · [复算][replay]

## 完整绕行势的角序

置 \(e=(0,0,1,-1)\)、\(q_*(w)=|w|^2-(\sum_i w_i)^2/5\)、\(\ell=w_3-w_4\)，令 \(N_i\) 计入各行的色弱重数，\(q_i=6Y_i\)、\(s_i=(m_i/M_{\rm KK})^2\)。零绕行与角无关，在同一减除下相消。用完整一圈绕行积分取归一化角能差 \(E=(V_{\rm sc}(de)-V_{\rm sc}(0))/M_{\rm KK}^4\)，有
\[
 E(d)=\frac1{16\sqrt5}\sum_i N_i\sum_{w\ne0}
 (1-\cos(2\pi\ell q_i d))
 \int_0^\infty \tau^{-5}e^{-s_i\tau-\pi^2 q_*(w)/\tau}\,d\tau .
\]
每项非负，\(E\) 为偶函数且以一周为周期。496cc589 的根方向排序给出对每个正固有时，\(\Theta(\tau,x)\) 在 \(0\le x\le1/2\) 严格下降。各行乘正体质量热权后同序，故取远角减近角、在整个正固有时积分，\(E\) 在 \(0\le|d|\le1/12\) 严格上升。这里 \(1/12\) 来自最大电荷 \(6\)。[496cc589 的逐热时排序][order] · [590c3795 的四维势归一化][winding]

在整个外弧 \(1/12\le|d|\le1/2\)，只取一个无质量荷一复分量及绕行 \(w=\pm e_3,\pm e_4\)，每项的 \(q_*=4/5\)、\(|\ell|=1\)。严格下界为
\[
 E(d)\ \ge\
 \frac{24(1-\cos(\pi/6))}{16\sqrt5\,\pi^8(4/5)^4}
 > 2.3124\times10^{-5}.
\]
上界对所有绕行用 \(1-\cos x\le x^2/2\) 及无质量核。五坐标置换对称性给 \(\sum_{w\ne0}\ell^2 q_*^{-4}=\tfrac12\sum_{w\ne0}q_*^{-3}\)，因为对同一绕行的十个无序坐标对，差平方之和等于 \(5q_*\)。以直径 \(j\) 分壳共有 \(20j^3+10j\) 项且 \(q_*\ge j^2/2\)，故后一格和至多 \(8(20\zeta(3)+10\zeta(5))\)。场表荷平方矩为 \(\sum_i N_i q_i^2=1254\)，由此 \(E(d)\le60.218\,d^2\)，见证的 \(E(d)<2.12\times10^{-16}\)。外弧的任何编号都比见证能量高。内弧由严格单调比较，极小点恰是候选中具有最小 \(|d|\) 的全部编号，允许绝对角并列。见证属于每个所述前缀和稳定子集，因而无需限制上截高度。[绕行格与壳计数][winding] · [复算][replay]

## 闭角段与整个顶输入带

沿用原五座 Dirac 塔、自旋 \(0011\)、1 TeV 规范中心 \(g=(0.467453,0.63811,1.0583)\) 以及共同热权处方的两圈规范流与一圈 SM 顶流。每个标量零动量的热权为 \(w_i=\exp[-e^{-2t}((m_i/\mu_0)^2+2(q_i M_{\rm KK}d/\mu_0)^2)]\)。在 \(0\le t\le t_*\)，终端热参数 \((M_{\rm KK}/\mu)^2>1714\)。统一半角色谱隙与位移范数给移角后 Dirac 塔的平方谱隙 \(>0.11999\)，可用 \(a=5\) 的统一热迹上界 \(4.1\)。对非零标量动量，位移后平方型至少为原平方型的 \(0.99\) 倍。逐表示应用这两条界，省略的每个标量高层热权 \(<4\times10^{-737}\)，每座 Dirac 塔的完整热权 \(<3.3\times10^{-89}\)。在 \(A_i>10\)、\(z=y_t^2<1\) 的时间管内，完整和截断向量场的逐行差 \(<10^{-80}\)，截断向量场的行和 Lipschitz 常数 \(<1/4\)。[原流与谱隙输入][flow] · [半角色谱隙][gap] · [逐行复算][replay]

新的积分器使用区间中点积分。以 \(X=(A_1,A_2,A_3,D_{12},D_{23},\log z)\) 同时推进三支及两条差。每步用首次退出界验证截断和完整流共用的时间管。在截断流上用 \(X+\tfrac h2 X'\) 加半径 \(\tfrac{h^2}{8}\sup|X''|\) 得中点状态，再用中点速度及半径 \(\tfrac{h^3}{24}\sup|X'''|\) 包围一步积分。导数上界取在整步时间管内。每步另加半径 \(10^{-80}h e^{h/4}\) 覆盖全塔强迫差。主步长 \(1/32\)，尾步截到精确十进制 \(t_*\)。[独立中点积分器][replay]

把闭绝对角段分为 19 段。分点为 \(0\)、从 \(10^{-14}\) 起逐次倍增至 \(2^{17}10^{-14}\) 的各点，以及 \(1.874\times10^{-9}\)。每段以**整个角区间**的质量平方包络及**整个顶初值区间**跑一次验证积分。逐段取 \(D_{12},D_{23},D_{12}+D_{23}\) 三个绝对值下界中的最大值。这是该段上的极差下界。19 段中最小的这一下界约为 \(0.248073220309\)，发生在 \([3.2768,6.5536]\times10^{-10}\) 周的区间证书；所有段严格超过 \(0.248\)。固定角的正负号共用相同零层质量及统一高层误差。原证书中第 1665780304 和 2852211511 枚在同一能标的达标见证各有 \(|d|>9.33\times10^{-8}\) 周，所以在任何含这些编号的前缀中，它们的标量角能量严格高于第 138053051 枚。[两枚达标编号][flow] · [19 段逐段输出][replay]

## 前缀极限与物理范围

双钟对计重零点纵坐标为乘积 Haar 等分布。原双钟到 \((u,d)\) 是整数可逆的环面坐标变换。对任意 \(0<\epsilon<1/2\)，闭条带 \(|d|\le\epsilon\) 的自然密度为 \(2\epsilon\)，再与 \(K\) 相交的自然密度为 \(2\epsilon(1-4\cdot0.0259)>0\)。所以两种前缀最小绝对角都趋于零，标量相对基态能量也由二次上界趋于零。这个极限不改变稳定极小点在 \(t_*\) 上的失配下界。公开的纵坐标等分布为书面数论结果。OMEGA MATH 所引冻结 RH 给出全部经典 ζ 零点的临界线位置；单枚见证的计数与变号独立验证。在这里，冻结声明、有限算术证书、标量势和含顶流各有自己的证据及模型输入。[公开双钟等分布][density] · [OMEGA MATH][omega] · [冻结 RH 声明][rh]

标量能量排序在所有首钟上都有定义。若某个极小点的首钟落在 \(0,1/2\bmod1\)，原稳定 Serre 联络的费米流读数在该点没有上述定义，闭段流证书用于稳定首钟。跨编号的总势需要各自味联络的共同减除基线、五塔费米行列式差和相互作用势。真实有限匹配还需要同一减除方案下的有质量两圈阈值，若半径也参与选择，则需要完整径向作用。当前标量排序与固定能标流排除并未解出这些量。[径向变分条件][winding] · [含顶流的模型范围][flow]

## 复算

在公开实验分支的本目录使用 Python 3.12.13 和 python-flint 0.9.0。复算从固定的群系数源码开始，用 Arb 验证单枚实际零点、势界、全塔误差及 19 个闭盒。普通和优化模式实测均退出 0，标准错误为空，标准输出相同，SHA-256 为 <code>a1c7542af61ba240afca6cebb7ecf078a5bba20ca22600484dd65e34b3304528</code>。[复算源码][replay]

~~~sh
python3 -B ch39-periodic-scalars-arbitrary-prefix-minimum.py
python3 -B -O ch39-periodic-scalars-arbitrary-prefix-minimum.py
~~~

[replay]: ch39-periodic-scalars-arbitrary-prefix-minimum.py
[flow]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[ordinal]: https://github.com/the-omega-institute/trureturing-experiments/blob/7fe79f9f661c9a912b0e4032456c2ff514ee2810/experiments/ch39-omega-research/replay/ch39-periodic-scalars-hundred-million-nearest.md
[order]: https://github.com/the-omega-institute/trureturing-experiments/blob/496cc58972994d7c9662b939b579941be5cdeb30/experiments/ch39-omega-research/replay/ch39-full-half-root-theta-order-for-disjoint-wilson-angles.md
[winding]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[stable]: ch39-adjacent-serre-real-phase-separation.md
[gap]: ch39-small-wilson-angle-excludes-all-common-matching-windows.md
[density]: ch39-dilated-zero-phase-independence.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
