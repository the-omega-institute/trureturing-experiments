# 原双钟两枚素数相位的有限高度间距

在十九点 \(C_3\) Gibbs 模型中取未旋转的 \(p=2,3\)、正等权、\(T=29/21\)、\(M_0=2\times10^{16}\,\mathrm{GeV}\) 和 \(m=10^9\,\mathrm{GeV}\)。沿原差钟，限制 \(0<\gamma\le10^{10}\) 以及 \(6.790266\le10^9|d|\le 6.790273\)。在允许任意实高度的这个闭角窗内，两个相位相对各自自由相位最优值的最大短圆弧距，其最小值 \(\epsilon_*\) 满足
\[
0.00063297180844681 < \epsilon_* < 0.00063297180844683
\quad\text{弧度}.
\]
唯一最小点在 \(d=-6.790273\times10^{-9}\) 周，高度在 \((3683456150.94532829225286,3683456150.94532829225287)\)。因此窗内每枚实际正 ζ 零点的最大相位误差也严格大于该区间的下端。与同一味联络、同一 \(d,M_0\) 及同一参考态的自由相位最优值相比，固定实际相位多付出严格超过 \(1.4532\times10^{42}\,\mathrm{GeV}^4\) 的能量。窗内实际零点的最小误差和取得该值的编号需要各自的零点证书。[模型与角盒][model] · [全高度精确非达][prior] · [复算][replay]

## 双频连分数下界

设 \(\theta_j=\arccos(1-j/1734)\)、\(\beta=\theta_{724}-\theta_{804}\)、\(D=-\beta\)，并写 \(A=2\log2+\beta,\ B=2\log3+\beta,\ x=A/B\)。令 \(k\in\mathbb Z\) 使 \(d=k-D\gamma/(2\pi)\)，并记 \(\sigma=\operatorname{sgn} d\)。原十九点迹的自由相位最优值为 \(z_*(d)=\exp[-i(\pi d+\sigma\pi/2)]\)。对实际相位 \(p^{i\gamma}\) 选整数 \(j_p\) 使有向误差
\[
\delta_p=\gamma\log p+\pi d+\sigma\pi/2-2\pi j_p
\]
位于 \([-\pi,\pi]\)。其绝对值就是短圆弧距。写 \(\epsilon=\max(|\delta_2|,|\delta_3|)\)。乘以二，代入差钟得到
\[
2\delta_2=A\gamma-\pi a,\quad
2\delta_3=B\gamma-\pi b,\quad
a=4j_2-2k-\sigma,\quad b=4j_3-2k-\sigma .
\]
\(a,b\) 都为奇数且模四同余。若 \(\epsilon\ge10^{-3}\)，本节下界直接成立。在较小误差时，由 \(B>0\)、\(\gamma>0\) 得 \(b>-1\)，再由 \((B\,10^{10}+0.002)/\pi<6816758909\) 得 \(1\le b\le6816758908\)。

Arb 用 240 位精度检查 \(x\) 的连分数 28 项。截断内最后一项为 \((a_0,b_0)=(3288873229,5293240501)\)，下一项为 \((a_1,b_1)=(7182685954,11560094157)\)。两整向量行列式的绝对值为一，残差 \(e_i=b_i x-a_i\) 异号。任意 \((a,b)\) 写成 \(u(a_0,b_0)+v(a_1,b_1)\)。由 \(0<b<b_1\)，若 \(v=0\) 则 \(u\ge1\)。若 \(v>0\) 则 \(u\le-1\)。若 \(v<0\) 则 \(u\ge1\)。后两情形中两项 \(u e_0,v e_1\) 同号，所以一律有 \(|bx-a|\ge|e_0|\)。消去 \(\gamma\) 得
\[
\epsilon\ \ge\ \frac{\pi|e_0|}{2(1+|x|)}
\ >\ 8.28586\times10^{-11},\qquad
|e_0|>8.55244694\times10^{-11}.
\]
[复算][replay]

## 差钟整数约束下的精确连续最小值

令 \(c_p=4\log p/D\)、\(n_p=4j_p-\sigma\)。直接代入 \(\gamma=2\pi(k-d)/D\) 得
\[
\delta_p=\frac{\pi}{2}\bigl(c_p k-n_p-(c_p-2)d\bigr),\qquad
n_2\equiv n_3\equiv-\sigma\pmod4.
\]
两个奇余数唯一确定 \(d\) 的符号。由于 \(\gamma>0\) 和 \(|d|<1\)，有 \(k\ge0\)。在高度上端取向外界得 \(k\le88612071\)。令 \(S=10^{23}, H=10^{12}\)，取 \(C_p\) 为 \(S c_p\) 的近整数并逐项验证误差小于 \(1/2\)。对 \(\epsilon\le10^{-3}\)，设 \(R=63715571576133668653\)，有
\[
|k C_p-n_p S|\le
 S\bigl[2(10^{-3})/\pi+c_3(6.790273\times10^{-9})\bigr]+88612071/2 < R .
\]

源程序给出整基矩阵 \(L\)，其行依次为 \((H,C_2,C_3),(0,-S,0),(0,0,-S)\)，并检查固定整矩阵 \(U\) 的行列式为 \(\pm1\)。向量 \((Hk,kC_2-n_2S,kC_3-n_3S)\) 在新行基 \(U L\) 中的坐标由右乘 \((U L)^{-1}\) 得到。对第一分量取区间 \([0,88612071H]\)，其余分量取 \([-R,R]\)。用精确有理数线性传播三个盒区间，各取整数交集，得到 \([-6,4]\times[-1,5]\times[-3,3]\)，共有 539 个坐标。将坐标乘回 \(U\)，按 \(k\) 上下界、共同奇余数和整数残差盒过滤，共留 20 组。对每组在对应有号闭角盒上用 Arb 传播真实 \(\delta_p\)，同时确认所用余数是主弧。这个过程覆盖可能的全部小误差高度。

其中 19 组的 \(\epsilon\) 都严格大于 \(0.0006349\)。唯一剩余组 \((k,n_2,n_3)=(32639868,1625403117,2576202989)\) 的余数均为一，故 \(d=-|d|\)。整盒上有 \(\delta_2<\delta_3<0\)，且 \(\partial_{|d|}\delta_2=\pi(c_2-2)/2>0\)。所以 \(\epsilon=-\delta_2\) 在 \(|d|\) 的右端唯一取最小。程序从该端点直接复算 \(\gamma\) 与两条原始卷绕误差，验证高度合法并得到开区间。其余 \(\epsilon>10^{-3}\) 的高度也无法降低该最小值。[复算][replay]

## 固定背景下的 Gibbs 代价

取 \(\lambda=m/M_0\)、\(s=h/(T\lambda)\)、\(h=2\sin(\pi|d|)\)。三种旋转角 \(\phi=0,2\pi/3,-2\pi/3\) 的权重为 \(7,6,6\)，按 19 归一。对任意正归一权 \(r_p\)，混合相位的指数为 \(s\sum_p r_p\cos(\delta_p+\phi)\)。逐态 Jensen 不等式给出 \(Z\le\sum_p r_p Z_{\rm single}(\delta_p)\)。其中六组三循环的迹各在 \(\delta=0\) 最大。因为 \(e^{s\cos\delta}\) 的 Fourier 展开的系数 \(I_n(s)\) 为正，三旋转之和只保留三的倍数项，且每项余弦在零取最大。剩余单态的损失由凹函数 \(1-e^{-s u}\) 在 \(u\in[0,2]\) 上的弦给出
\[
e^s-e^{s\cos\delta}\ge
 \tfrac12 e^s(1-e^{-2s})(1-\cos\delta).
\]
结合 \(Z_*=(7e^s+12e^{-s/2})/19\le e^s\) 与 \(\log(Z_*/Z)\ge(Z_*-Z)/Z_*\)，得到
\[
\log(Z_*/Z)\ge\frac{1-e^{-2s}}{38}\sum_p r_p(1-\cos\delta_p).
\]

对等权，用 \(s>0.61\) 和 \(1-\cos\epsilon\ge2(\epsilon/\pi)^2\)，仅用双频连分数即得 \(M_0^4T\lambda^2\log(Z_*/Z)>7.12\times10^{27}\,\mathrm{GeV}^4\)。加入差钟证书，20 个闭盒上各自有 \(\sum_p 2\sin^2(\delta_p/2)>2.81858\times10^{-7}\)。若 \(\epsilon>10^{-3}\)，仅最大误差那一项也严格超过同一个下界。由 \(s>0.61789964884404\) 和等权得首段的 \(1.4532\times10^{42}\,\mathrm{GeV}^4\)。自由相位与实际相位的比较固定 \(d\)、味联络 \(A_{\rm flav}\)、\(M_0\)、场表和参考态。原相位无关势在这个差值中抵消，跨背景绝对势仍需要共同归一及各自的基线。[原统计作用与归一][model] · [复算][replay]

## 证据与复算

[先前结果][prior] 已证明原双钟和两枚不同正权素数在任意正高度的精确非达。本页有限尺度证书覆盖所有窗内实高度，故直接包含实际零点。书中 [OMEGA MATH][omega] 引用的 [冻结经典 RH][rh] 给出临界线，在 [联合 Haar 证明][haar] 中用于固定正体积窗口的渐近逼近。零点是否在 \(10^{10}\) 以下进入此角窗，以及是否接近这里的松弛最小值，需要全临界带计重和 Hardy \(Z\) 区间或同等有效的有限证据。同一主联络导出温比、相位作用、阈值及严格规范相等仍属第 39 章的统一问题。[统一问题][book]

在复算目录或 ZIP 的根目录使用 Python 3.12.13 和 python-flint 0.9.0。程序用 240 位 Arb 检查严格区间，用精确整数和分数运算检查格枚举及端点边界，无需读入 ζ 零点数据。检查在普通和优化模式下均有效。

~~~sh
python3 -B ch39-two-prime-height-gap.py
python3 -B -O ch39-two-prime-height-gap.py
~~~

[replay]: ch39-two-prime-height-gap.py
[model]: ch39-c3-neutral-magnetic-radion.md
[prior]: https://github.com/the-omega-institute/trureturing-experiments/blob/76c281533f4ec7a846c6ea4cba7451985165ab1f/experiments/ch39-omega-research/replay/ch39-c3-actual-zero-prime-phase-exclusion.md
[haar]: ch39-two-clocks-prime-phases.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[book]: https://github.com/the-omega-institute/trureturing-books/blob/de8d3946cfab91e5d5daf183bd9fee05f9372d5e/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
