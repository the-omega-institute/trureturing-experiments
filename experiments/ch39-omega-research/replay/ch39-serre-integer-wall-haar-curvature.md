# Serre 整周壁附近的 Haar 角极小与全能标规范失配

固定五步四环面、原五座 Dirac 味塔、自旋 \(0011\)、两档周期味单态复标量和零标量 VEV。取 \(M=2\times10^{16}\,\mathrm{GeV}\)，预先固定 \(\lambda=10^9\,\mathrm{GeV}/M=5\times10^{-8}\) 和统计参数 \(\tau=\lambda^2\)。对每个稳定首钟 \(u\)，固定其 Serre 味联络 \(A(u)\)，只变动短线 Wilson 角 \(d\)（以周计）。当 \(u\) 充分接近整周时，零角失稳，整个短线圆恰有一对全局极小 \(\pm d_*(u)\)，且
\[
6.6081<10^9 d_*(u)<6.6082.
\]
原全塔两圈规范流和一圈顶流在同一闭绝对角盒、\(10^{13}\le\mu/\mathrm{GeV}\le10^{15}\) 及整个 1 TeV 顶输入带上有 \(\Delta>0.0017\)。因此固定统计模型选出的角即使自选能标和顶初值，仍排除 \(\Delta\le0.001\)。[统计模型][haar] · [Serre 平坦双对偶][flat] · [区间复算][replay]

## 负手征谱的壁极限

记 \(G_0=I-\mathbf1\mathbf1^{\mathsf T}/5\)、\(Q(n)=|n|^2+(\sum_i n_i)^2\)、\(q_*(w)=w^{\mathsf T}G_0w\)、\(e=(0,0,1,-1)\)、\(\ell=w\cdot e\)。固定任意平坦扭转 \(\theta\in\mathbb T^4\)。负手征平方以 \(M^2\) 为单位是两份 \(L_{u,\theta}=\nabla^*\nabla/(4\pi^2)\)，其中协变标量截面属于秩二味丛张量该扭转。自对偶性消去负手征的曲率项。光滑荷三的 \(SU(2)\) 联络有非零曲率分量，该分量在基本表示可逆，故不存在平行截面。每个负手征本征态计一份正 Dirac 层。上手征三枚指标零模与角无关，在相对势中消去。[手征计数与 Kato 支配][fermion]

整周的 Uhlenbeck 极限为 \(P_T\oplus P_{-T}\)，\(T=(4,3,2,1)/5\)，总泡荷三集中在原点。任取趋壁序列，抽出泡点外按规范光滑收敛的子序列。固定角色的张量保持这一收敛。以概率体积归一，Kato 半群支配给每个本征值不超过 \(B\) 的单位本征截面 \(\psi\) 一致界 \(\|\psi\|_\infty\le e^{B/2}\Theta_0(1)^{1/2}\)，其中 \(\Theta_0(t)=\sum_n e^{-tQ(n)}\)。这来自自由核在时间 \(1/2\) 的逐行 \(L^2\) 范数。负手征计数热迹满足 \(K_{u,\theta}(t)\le4\Theta_0(t)\)。[具体泡点与总荷][bubble] · [覆盖与紧环面热核界][fermion]

按升序和重数枚举平方谱。对平坦端前 \(k\) 个本征截面，在原点半径 \(r\) 内截为零，半径 \(2r\) 外保持，\(\int|d\chi_r|^2=O(r^2)\)。截面光滑有界，截断后的质量与能量矩阵趋于原值。对固定 \(r\)，用泡点外的酉识别把这组截面搬到 \(A(u)\)，再用光滑收敛控制矩阵。令 \(r\downarrow0\)，min–max 给第 \(k\) 个本征值的上极限不超过平坦值。

反向取达到下极限的子序列及前 \(k\) 个单位正交本征截面。上极限估计控制本征值。椭圆内估计给泡点外的光滑子序列极限。Kato 的一致 \(L^\infty\) 界给小球质量 \(O(r^4)\)，故极限仍正交归一。泡点外极限梯度能量有限。将极限截面乘 \(\chi_r\) 在平坦丛上延零，球内梯度能量趋零，而有界截面乘 \(d\chi_r\) 的代价为 \(O(r)\)（\(L^2\) 范数），故截断截面在 \(H^1\) 中收敛。用同一截断测试本征弱方程，额外交叉项由有限梯度能量与 \(\|d\chi_r\|_2=O(r)\) 控制。弱方程跨泡点成立，椭圆正则性给光滑本征截面。这 \(k\) 个极限截面的张成空间给反向 min–max。各子序列的平坦谱相同，遂有逐项收敛，包括个别角色下正层趋零的情形。固定 \(t>0\) 后，超过 \(B\) 的热迹尾至多 \(4e^{-tB/2}\Theta_0(t/2)\)。取 \(B\) 避开极限谱，即得 \(K_{u,\theta}(t)\to K_{\mathrm{flat},\theta}(t)\)。

## 绕行系数与全短线 \(C^2\)

覆盖核给 \(K_{u,\theta}(t)=\sum_w a_{u,w}(t)e^{2\pi i w\cdot\theta}\)。系数实且偶，并满足
\[
|a_{u,w}(t)|\le4k_w(t),\qquad
k_w(t)=\frac{\pi^2}{\sqrt5\,t^2}e^{-\pi^2q_*(w)/t}.
\]
在角色环面积分，统一热迹界允许支配收敛，故每个 \(a_{u,w}(t)\to a_{\mathrm{flat},w}(t)\)。极化 \(f\) 在标记基的 \(12,13,14,23,24,34\) 分量为 \((0,1,-1,0,1,0)\)，直接算得 \(f(T,e_i)=(-1,-1,4,-1)_i/5\equiv-1/5\)。两条平坦线取齐分量 \(\pm1/5\)，每条有两份自旋副本，故 \(a_{\mathrm{flat},w}=4k_w\cos(2\pi\sum_iw_i/5)\)。共同自旋 \(0011\) 再乘 \((-1)^{w_3+w_4}=(-1)^\ell\)。[极化与标记和乐][flat] · [覆盖 Fourier 与超荷][fermion]

相对势 \(F_u(d)=[V_{A(u)}(de)-V_{A(u)}(0)]/M^4\) 的每项含 \(\cos(2\pi q_r\ell d)-1\)，\(q_r=6Y_r\)。复标量与 Dirac 层的固有时系数分别为 \(-1/(16\pi^2)\) 与 \(2/(16\pi^2)\)，外动量积分后乘 \(t^{-3}\)。零绕行消去。设 \(C=6/(16\sqrt5\pi^8)\)，则 \((16\pi^2)^{-1}\int_0^\infty t^{-3}k_w(t)\,dt=Cq_*^{-4}\) 对 \(w\ne0\) 成立。固定五元组 \((w,0)\) 的直径 \(j\) 时，有 \(|\ell|\le j\)、\(q_*\ge j^2/2\) 和 \(20j^3+10j\) 项。于是二阶绝对尾 \(\sum_{j>J}\ell^2q_*^{-4}<40/J^2+10/J^4\)，低阶也可求和。每条非零绕行的热时积分先用支配收敛，再用全角一致的二阶尾，得到 \(F_u\to F_{\mathrm{flat}}\) 于短线圆 \(C^2\)。[固有时归一与绝对尾][force]

## 签名曲率的有限证书

取 \(k=3/(2\sqrt5\pi^6)\)、\(\beta=10^9\,\mathrm{GeV}/M=\lambda\)。写 \(S=\sum_{w\ne0}\ell^2q_*^{-4}\)。在同一和中乘 \((-1)^\ell\cos(2\pi\sum_iw_i/5)\) 得 \(S_{\mathrm{spin},5}\)，改乘 \(B_\beta(q_*)\) 得 \(S_\beta\)，其中
\[
B_\beta(q)=\frac16\int_0^\infty v^3e^{-v-\beta^2\pi^2q/v}\,dv.
\]
零体质量标量、重标量和 Dirac 的带重数荷平方矩分别为 \(60,1194,960\)。因此
\[
F_{\mathrm{flat}}''(0)=k[60S+1194S_\beta-960S_{\mathrm{spin},5}].
\]
将五坐标的最小值移到零，按第一个零的位置枚举。以 \((5q_*,\sum_i w_i\bmod5,\ell\bmod2)\) 为键累计整数 \(\ell^2\)。共同平移保持这些键。直径 \(J=13\) 的 \(166530\) 项在取无质量权时给曲率约 \(18.13129172836\)。质量损失 \(0\le1-B_\beta(q)\le\min(1,\beta^2\pi^2q/3)\)。每个直径壳在五坐标置换下封闭，十个坐标对的差平方和为 \(5q_*\)，所以壳上 \(\sum\ell^2q_*^{-3}=\tfrac12\sum q_*^{-2}\)。直径至 \(10^6\) 用 \(q_*\ge j^2/2\) 及调和和上界 \(1+\log(10^6)\)，盒外用二阶绝对尾，得 \(S-S_\beta<4.51\times10^{-11}\)。[场表][field] · [有限签名壳及质量界][replay]

在 \(v=1\) 分割 \(q_*^{-4}=\tfrac16\int_0^\infty v^3e^{-vq_*}\,dv\)。\(v\ge1\) 的保留比为 \(e^{-q_*}(q_*^3+3q_*^2+6q_*+6)/6\)，由指数分半所得上界 \(16e^{-q_*/2}\) 控制直径 \(13\) 外。\(v\le1\) 对格 theta 沿 \(e\) 求二阶角色导数并用 Poisson。对 \(\theta=0\) 或 \((2,2,-3,-3)/10\)，倒格项为
\[
\frac{\pi^2\sqrt5}{6}[E_2(V)-C_eE_1(V)],\quad V=\pi^2Q(n-\theta),\quad
C_e=\pi^2((n-\theta)\cdot e)^2.
\]
这里 \(E_s(V)=\int_1^\infty x^{-s}e^{-Vx}\,dx\)，零倒格项的方括号取 1。公式使用 \(Q(e)=2\) 与 \(Q(n-\theta,e)=(n-\theta)\cdot e\)。由 \(C_e\le2V\)，\(V>0\) 时方括号绝对值至多 \(3e^{-V}\)。倒格截到 \(\|n\|_\infty\le4\)，外圈 \(j\ge5\) 有 \(V>6j^2\) 和至多 \(80j^3\) 项，后续圈用几何级数控制。合计 Ewald 截断误差小于 \(10^{-20}\)。160 位 Arb 包围给
\[
18.2125926048<F_{\mathrm{flat}}''(0)<18.2125926051.
\]
无质量的 \(S\) 和 \(S_{\mathrm{spin},5}\) 分别约为 \(21.76656591669447\) 与 \(1.243558914292630\)。[Ewald 复算][replay]

## 固定统计参数的极小角

令 \(x(d)=2\lambda\sin(\pi d)\)、\(H_u=F_u-\tau\log I_0(x/\tau)\)、\(R(s)=I_1(s)/I_0(s)\)。在 \(0<d<1/2\) 上有 \(H'_u=F'_u-x'R(x/\tau)\)。由 \(R(s)=s/2+O(s^3)\)，\(H''_u(0)=F_u''(0)-2\pi^2<0\) 对充分靠壁的联络成立。以下取 \(C^2\) 极限给出的去心首钟邻域，使 \(\|F_u''-F_{\mathrm{flat}}''\|_\infty<10^{-6}\)。此邻域的首钟宽度未数值化。[Haar 力][bessel]

取 \(r_0=93.49\times10^{-9}\)、\(r_1=4\times10^{-5}\)。全族近远壳界给 \(|F_u''(d)-F_u''(0)|<2.43\times10^{-8}\) 于 \([0,r_0]\)，同一界在 \(r_1\) 给邻域内 \(F_u''>18\) 于 \([0,r_1]\)。近壳取直径 \(10^6\)，用 \(1-\cos y\le y^2/2\) 与荷四次矩 \(40518\)。远壳用荷二次绝对矩 \(2214\) 与二阶尾。由于 \(F_u'(0)=0\)，\(F_u'/d\) 共用内段曲率包围。[近远壳推导][force] · [区间检查][replay]

\(R'>0\) 由 Haar 加权方差给出。由 \(R'=1-R/s-R^2\) 及零点级数，\(R''\) 在正侧近零为负。若有首个正零点，令 \(D=R-sR'\)，此前 \(D'=-sR''>0\) 给 \(D>0\)。在该零点 \(R'''=-2D/s^3-2(R')^2<0\)，与 \(R''\) 从负侧首次达零矛盾。因此 \(R''<0\)，\(R(s)/s\) 递减。函数 \(x'(d)R(x(d)/\tau)/d\) 在正半圆递减，因为它正比于三个正递减因子 \(x'\)、\(x/d\)、\(R(x/\tau)/(x/\tau)\)。Arb 在 \(a=5\times10^{-9}\) 验证其读数超过物质曲率上界，故 \(H'_u(d)<0\) 对 \(0<d\le a\) 成立。在 \([a,r_0]\) 上统计项的二阶导数 \(x''R+(x')^2R'/\tau\) 至多 \((x'(a))^2R'(x(a)/\tau)/\tau\)。该值严格低于物质曲率下界。因而 \(H'_u\) 严格递增，目标盒两端的 \(H'_u/d\) 分别小于 \(-2\times10^{-5}\) 与大于 \(1.8\times10^{-5}\)，盒内 \(H_u''>2.73\)。正内段的唯一驻点能量低于零角。[Bessel 比值原推导][bessel] · [严格符号复算][replay]

在 \([r_0,r_1]\) 由 \(18r_0>2\pi\lambda\) 与 \(R<1\) 得 \(H'_u>0\)。在 \(r_1\le|d|\le1/2\) 用已有全圆 \(F_u(d)\ge0.0081858d^2\) 及 \(\log I_0(x/\tau)\le |x|/\tau\) 得 \(H_u(d)>0\)。偶性遂给全圆恰有一对极小。平坦势由极限传递全圆下界，适用同一极小证明。一致导数收敛和根的唯一性给 \(d_*(u)\to d_*(0)\)。[全圆物质下界][field] · [统计外弧比较][haar]

## 完整能标的规范排除

新角盒低于已认证中支 \([6.817,6.833]\) 纳周。对新盒直接复用 39ca25cd 的全塔余项及 c8376465 的投影流，固定 1 TeV 规范中心 \((0.467453,0.63811,1.0583)\) 与全顶输入 \([0.8573,0.8659]\)。用角盒精确有理端点的平方给标量零层质量区间。两种符号共用，移角谱隙和高层尾对所有稳定味联络统一。闭时间管给 \(23\le t=\log(\mu/(1\,\mathrm{TeV}))\le\log(10^{12})\) 上 \(D_{12}',D_{23}'<0\)。于 \(t_c=26.648\) 有 \(D_{23}>0.0017\) 和 \(-D_{12}>0.0017\)。此前由 \(D_{23}\) 下界极差，此后由 \(-D_{12}\) 下界极差。三支逆耦合在全窗均大于 \(11.09\)。独立的留出验证给更宽角带的最优规范尺度及极差上下界。[三支交点盒][middle] · [全塔尾及时间管][highflow] · [投影导数][lowflow] · [新盒复算][replay] · [独立全尺度验证][independent]

## 双钟逼近和物理范围

《OMEGA MATH》引用的冻结 RH 给出实际非平凡零点的临界线位置。原双钟频率分离和固定频率兰道公式给计重双钟的 Haar 极限。对每个要求的正误差，取去心首钟邻弧使 \(d_*(u)\) 接近 \(d_*(0)\)，再取围绕有号极限角之一的窄开区间。每个固定正面积盒都有无穷多个实际零点。沿逐次缩小的盒可选一列实际编号，首钟趋壁，差钟到自身固定联络的极小角距离趋零。缩盒充分小后，差钟也在严格失配盒内。起算高度、有效的相位收敛速率、实际编号和精确命中仍需另证。两枚已有有限隔离的外支编号保有各自的匹配证书，绝对角均超过 93 纳周。[双钟 Haar][density] · [OMEGA MATH][omega] · [冻结 RH][rh] · [外支有限隔离][zeros]

物理变分固定单个联络、紧化尺度和标量背景。统计 Haar 权及预设 \(\tau\) 是模型输入。规范排除采用角势与规范动能及原场谱独立的模型。径向稳定性、共同减除下的跨联络基线、相互作用阈值及从同一作用导出各项输入仍开放。[一圈径向条件][radial] · [书中统一问题][book]

## 复算

在公开实验分支的复算目录用 Python 3.12 与 python-flint 0.9.0 运行：

~~~sh
python3 -B ch39-serre-integer-wall-haar-curvature.py
python3 -B -O ch39-serre-integer-wall-haar-curvature.py
~~~

两种模式均退出 0，标准输出逐字节相同，标准错误为空。源码 SHA-256 为 `15ecb7003996d72302fd6a353028bca494f9431f1c8a07cf691697036bbeda01`。标准输出 SHA-256 为 `91a97f11ddd6d79b379822dad6507c35b9d7f52c584efac9479182544a8c903e`。[复算程序][replay]

[haar]: https://github.com/the-omega-institute/trureturing-experiments/blob/c5db263a2a3fbb3a096f9b37b17677b0a76bf236/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-statistical-prime-phase.md
[bessel]: https://github.com/the-omega-institute/trureturing-experiments/blob/c5db263a2a3fbb3a096f9b37b17677b0a76bf236/experiments/ch39-omega-research/replay/ch39-two-arm-finite-haar-wilson.md
[flat]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-cyclic-serre-flat-double-dual-at-collision.md
[bubble]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-cyclic-serre-integer-phase-bubbling.md
[fermion]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[force]: https://github.com/the-omega-institute/trureturing-experiments/blob/c64ab293b/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-short-line-restoring-force.md
[field]: https://github.com/the-omega-institute/trureturing-experiments/blob/655776a7c37061b31e8888fd7f608d39fb069e07/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-periodic-scalars.md
[middle]: https://github.com/the-omega-institute/trureturing-experiments/blob/c64ab293b/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-full-top-three-exact-crossings.md
[highflow]: https://github.com/the-omega-institute/trureturing-experiments/blob/39ca25cd6c502d4e156cbe7e31329e2cdab91486/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-restoring-band-all-scale.md
[lowflow]: https://github.com/the-omega-institute/trureturing-experiments/blob/c837646511f50ffa8ce4a56e71502d0f372b0c4a/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-all-scale-low-angle.md
[density]: https://github.com/the-omega-institute/trureturing-experiments/blob/c64ab293b/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-joint-six-edge-density.md
[zeros]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[book]: https://github.com/the-omega-institute/trureturing-books/blob/de8d3946cfab91e5d5daf183bd9fee05f9372d5e/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[replay]: ch39-serre-integer-wall-haar-curvature.py
[independent]: https://github.com/the-omega-institute/trureturing-experiments/blob/aa1a44a261a03d7a1f4bc69c641b98c858a51489/experiments/ch39-omega-research/replay/ch39-c5-wall-angle-all-scale.md
