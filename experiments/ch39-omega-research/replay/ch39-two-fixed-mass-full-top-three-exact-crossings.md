# 两档体质量的全顶带三对连续两圈交点

固定原五座 Dirac 味塔、自旋 \(0011\)、两档周期复标量表、\(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\) 及 1 TeV 规范中心 \(g=(0.467453,0.63811,1.0583)\)。保留零标量真空期望值及未破缺共同热权方程。记 \(t=\log(\mu/(1\,\mathrm{TeV}))\)、\(A_i=4\pi/g_i^2\)、\(D_{ij}=A_i-A_j\)，沿 \(b=de\)、\(e=(0,0,1,-1)\) 取 \(s=10^9|d|\)。[场表及两枚实际编号][fixed] · [中心顶三对交点][center]

先固定任意一个稳定首钟 \(u\) 的原 HYM 味联络和任意一个顶初值 \(y=y_t(1\,\mathrm{TeV})\in[0.8573,0.8659]\)。在下面每个闭矩形，对每个固定 \(d\)，由两条时间边的异号和 \(\partial_tD_{13}<0\) 得到唯一的内部根 \(t_*(u,y,d)\)。固定 \(u,y\) 后，\(D_{13}\) 对 \(d,t\) 连续。若角趋于某个角，任何根时间的聚点由连续性仍是该角的根，再用唯一性，得 \(t_*\) 连续。因此 \(d\mapsto D_{12}(t_*(u,y,d),d)\) 连续，两端严格异号推出内部存在 \(d_*\) 使 \(D_{12}=D_{13}=0\)。三个正角盒两两不交。分别在负角盒应用同样论证。结论的量词为
\[
\forall u\in U\quad\forall y\in[0.8573,0.8659]\quad
\forall B\in\{B_1^+,B_2^+,B_3^+,B_1^-,B_2^-,B_3^-\}\quad
\exists (d_*,t_*)\in\operatorname{int}B\quad A_1=A_2=A_3 .
\]
全顶输入带共用各盒边界，交点可随首钟、顶初值和所取盒而变。RK4 插值仅用于选盒和边上取样时间。等式来自完整热权流的区间符号与介值定理。

| 正角盒 \(s=10^9d\) | 共同 \(t\) 闭区间 | \(D_{13}\) 时间边 | 较小、较大 \(s\) 边的 \(D_{12}(t_*)\) | 交点共同 \(A_i\) |
| --- | --- | --- | --- | --- |
| \([2.230,2.241]\) | \([26.6240,26.6252]\) | 左 \(>3\times10^{-4}\)，右 \(<-3\times10^{-4}\) | \(>5\times10^{-5}\)，\(<-5\times10^{-5}\) | \((25.36,25.57)\) |
| \([6.817,6.833]\) | \([26.6500,26.6516]\) | 左 \(>5\times10^{-4}\)，右 \(<-5\times10^{-4}\) | \(<-10^{-5}\)，\(>10^{-5}\) | \((25.60,25.81)\) |
| \([93.38,93.45]\) | \([26.9023,26.9041]\) | 左 \(>6\times10^{-4}\)，右 \(<-6\times10^{-4}\) | \(>10^{-5}\)，\(<-10^{-5}\) | \((27.55,27.76)\) |

负角盒以 \(d\mapsto-d\) 反射，符号表仍按 \(|d|\) 从小到大读取。零层标量权只含 \(d^2\)，其余层直接用对两种符号统一的谱隙和热尾覆盖。既有公开复算已在中心 \(y=0.8616\) 证明三对精确连续交点，并给出三个预设能标的有限容差子带。已有全顶外带则在预设能标证有限容差，含两枚已认证编号。这里新增三个全顶带共用的窄闭盒及严格异号。区间证书允许每盒有多个角根，也允许盒外还有根。[中心顶精确交点][center] · [全顶外带及其实际编号][outer] · [复算][replay]

## 完整热权和角边判定

重档 \(10^9\,\mathrm{GeV}\) 的表示 \((6Y,\dim r_2,\dim r_3)=(1,2,3),(-4,1,3),(2,1,3),(-3,2,1),(6,1,1)\) 取 \(10,9,9,15,9\) 份。零体质量档取前两个表示各 \(2,1\) 份。共同热权乘各表示的一圈和两圈规范系数，保留原 SM 顶汤川一圈方程及两圈规范反馈。时标由 \(\mu=10^3 e^t\,\mathrm{GeV}\) 换算。证书的完整流余项覆盖 \(0\le t\le27\) 和 \(|d|\le105\times10^{-9}\)，包含从 1 TeV 到全部闭盒所需的区间。[原方程、群系数及尾界][center]

令 \(a=(M_{\rm KK}/\mu)^2\)。对每个标量的非零动量 \(n\)，由反三角不等式有 \(Q[n+qde]\ge0.99Q[n]\)。原半角色谱移角后的平方谱隙严格大于 \(0.11999\)。在所取时窗，以终点算出的逐标量非零层与逐 Dirac 塔热权上界分别为 \(2.29\times10^{-607}\) 与 \(1.73\times10^{-73}\)。逐行乘群系数并利用 \(A_i>10\)，把热尾给完整方程的各分量误差严格包在 \(10^{-68}\) 内。顶方程的热尾直接误差为零。所有步在 \(A_i>10,\log(y_t^2)<0\) 的首次退出时间管内验证，用管上三阶导数包二阶 Taylor 余项。截断向量场的最大行和 Lipschitz 常数小于 \(1/4\)，同起点两流在每步末的坐标差不超过 \(10^{-68}h e^{h/4}\)。每步用完整流速度包围检查 \(D_{13}'<0\)。[时间管、系数和热谱源][center] · [复算][replay]

推进两个直接积分的投影 \(P=A_1-A_3\)、\(R=A_2-(A_1+A_3)/2\)。在每个角边固定取样时间 \(c\)，验证 \([c-0.0004,c+0.0004]\) 已夹住整个顶初值带的 \(P\) 根。在覆盖该小段的时间管中同时包围两条投影导数。对于任何固定的联络和顶初值，沿 \(c\) 至 \(t_*\) 的时间段取各自平均导数，积分给出
\[
D_{12}(t_*)=-R(t_*)=-R(c)+P(c)\frac{\overline{R'}}{\overline{P'}}.
\]
当 \(t_*=c\) 时可直接取该点的速度。平均导数分母所在的区间严格为负。代入 Arb 包围即得表中角边符号。整个顶带作为同一初值球推进。标量参数的平方质量和 Dirac 热迹对固定联络的平坦扭转连续。正谱统一间隙与覆盖热核支配保证热权对局部参数连续，流的首次退出界给有限时间的连续依赖。[原热核支配][fermion] · [复算][replay]

## 低角交点的相对一圈物质势

在固定紧化尺度和味联络 \(A\) 上记
\[
F_A(d)=\frac{V_{\rm mat}(A,de)-V_{\rm mat}(A,0)}{M_{\rm KK}^4},\qquad
F_A=F_S+F_{F,A}.
\]
\(F_S\) 是 168 个周期复标量分量的相对角势，\(F_{F,A}\) 是五座原 Dirac 塔的相对角势。原 8c908aef 在 \(|d|\le93.49\times10^{-9}\) 给出 \(4.2566196<F_A''(d)<33.888472\)。由 \(F_A(0)=F_A'(0)=0\) 得 \(4.2566196d^2/2<F_A(d)<33.888472d^2/2\)（\(d\ne0\)）。同一绕行壳的正标量系数给
\[
18.95\,d^2/2<F_S(d)<19.20\,d^2/2,qquad
|F_{F,A}(d)|<14.70\,d^2/2
\]
在相同非零角域成立。标量下界截取直径 \(J\le12\) 的正项，使用有质量积分比 \(\ge1-(10^9/M_{\rm KK})^2\pi^2 q_*(w)/3\)，并用 \(1-\cos x\ge(x^2/2)(1-x^2/12)\) 估计该有限壳。上界用原无限二阶矩，荷平方权分别为标量 \(1254\) 与费米覆盖绝对权 \(960\)。[8c908aef 曲率证书][curvature] · [原费米覆盖核][fermion] · [有理复算][replay]

以下比较对任意低角盒中的角，与既有达标带 \(93.325\le10^9|d_h|\le93.49\) 中的任意角成立。两边可取各自的固定联络。比值均以对应的 93 纳周角激发为分母。能差以 93 纳周激发减低角激发计，单位为 \(\mathrm{GeV}^4\)。

| 低角盒 | \(F_A\) 上界 | \(F_S\) 上界 | 全物质激发比上界 | 标量激发比上界 | 全物质能差下界 | 标量能差下界 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| \([2.230,2.241]\) | \(8.52\times10^{-17}\) | \(4.83\times10^{-17}\) | 0.00461 | 0.000585 | \(2.95\times10^{51}\) | \(1.31\times10^{52}\) |
| \([6.817,6.833]\) | \(7.92\times10^{-16}\) | \(4.49\times10^{-16}\) | 0.0428 | 0.00544 | \(2.83\times10^{51}\) | \(1.30\times10^{52}\) |

原达标带的归一化全物质角激发严格大于 \(1.853\times10^{-14}\)，标量角激发严格大于 \(8.25\times10^{-14}\)。因此两个低角带的全物质激发分别降低超过 99.539% 和 95.72%，各自仍付出严格正的同联络零角代价。跨联络比较中，标量的零角基线共用。若高角点要有更低的绝对一圈物质势，在同一减除方案中，费米零角基线必须满足
\[
V_F(A_l,0)-V_F(A_h,0)>M_{\rm KK}^4\bigl[F_{A_h}(d_h)-F_{A_l}(d_l)\bigr].
\]
右端严格大于表中的对应全物质能差下界。费米零角基线差的实际读数需要同一减除方案的味背景势。沿固定形状、联络与角的径向变分，原非零绕行一圈物质势的全圆证书仍适用。[达标带与基线比较][curvature] · [全圆径向证书][radial]

## 实际编号的任意容差与物理输入

固定任意 \(y\) 和容差 \(\eta>0\)。在稳定首钟 \(u_0=1/4\) 对每个盒取内部精确交点 \((d_*,t_*)\)。稳定支内 HYM 连接局部连续，谱热权与流也局部连续，因此在 \((u_0,d_*)\) 的某个开矩形内，保持该见证尺度 \(t_*\) 就有 \(\Delta<\eta\)。可取闭包仍在开矩形内的正测度双钟小盒。原双钟频率分离、冻结 RH 与固定频率兰道公式给实际 ζ 纵坐标计重抽样的 Haar 极限，小盒的边界为零测。因此每条角带在该 \(y\) 下都有计重正下自然密度的实际编号，在盒内某个尺度达到该容差。小盒和尺度可随顶初值及容差而变。此处未算小盒的显式测度或数值起算高度。固定编号的精确相等仍需算术命中证据，两枚已隔离编号的有限容差仍由原证书给出。[稳定支连续性][serre] · [双钟 Haar 计数][haar] · [OMEGA MATH][omega] · [冻结 RH][rh] · [实际编号][fixed]

场表、零 VEV、共同热权、有质量两圈匹配处方及 \(M_{\rm KK}\) 是模型输入。连续匹配、角激发和密度各有自己的书面论证及复算或算术来源。完整统一仍需同一作用量推导场表、匹配处方、味背景、非零角的选择、相互作用效应和径向稳定性。

## 重放

在复算目录或同版 ZIP 解包根目录使用 Python 3.12 和 python-flint 0.9.0。程序核对先前流与曲率证书的 SHA-256，并检查共同时间边、角边、覆盖尾及表中有理能量不等式。

~~~sh
python3 -B ch39-two-fixed-mass-full-top-three-exact-crossings.py
python3 -B -O ch39-two-fixed-mass-full-top-three-exact-crossings.py
~~~

[outer]: ch39-two-fixed-mass-full-top-extended-joint-box.md
[replay]: ch39-two-fixed-mass-full-top-three-exact-crossings.py
[curvature]: https://github.com/the-omega-institute/trureturing-experiments/blob/8c908aef/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-cross-background-angle-cost.md
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[fermion]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[serre]: ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md
[haar]: ch39-two-fixed-mass-joint-six-edge-density.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[fixed]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[center]: ch39-fixed-mass-split-wilson-crossings.md
