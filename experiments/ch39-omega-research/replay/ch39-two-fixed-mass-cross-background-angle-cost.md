# 双钟达标带的物质角激发能与零角基线门槛

固定五步四环面、原五座 Dirac 味塔、自旋 \(0011\)、七行两档普通周期味单态复标量、\(M=M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\) 和零标量 VEV。各实际首钟 \(u\) 指定自己的稳定联络 \(A(u)\)。作角变分时固定该联络，取 \(e=(0,0,1,-1)\)、\(F_A(d)=[V_A(de)-V_A(0)]/M^4\)，角度以周计。令 \(w\) 指第 \(138053051\) 枚正零点。对认证双带 \(93.325\le10^9|d|\le93.49\) 上的每个稳定联络，包括每枚落入带内的实际零点，有 \(F_A(d)>311.72 F_{A_w}(d_w)>0\)。[前缀见证 17f1d31a][witness] · [全带证书 54f3906d][band]

| 达标点 | \(F_A(d)/F_{A_w}(d_w)\) 严格下界 | \(M^4[F_A(d)-F_{A_w}(d_w)]\) 严格下界 \((\mathrm{GeV}^4)\) |
| --- | ---: | ---: |
| 整个认证双带 | \(311.72\) | \(2.95634\times10^{51}\) |
| 第 \(1665780304\) 枚 | \(312.09\) | \(2.95981\times10^{51}\) |
| 第 \(2852211511\) 枚 | \(312.33\) | \(2.96208\times10^{51}\) |

在同一减除处方下，达标点若要有较低的绝对一圈物质势，必须满足
\[
 V_{A_w}(0)-V_A(0)> M^4[F_A(d)-F_{A_w}(d_w)] .
\]
因此其零角基线至少须比见证的基线低表中相应数值，且不等式严格。此处标量味单态，标量零角基线共用。基线差的实际值仍需同一处方下的味背景势。改变完整作用时，额外的角势也进入绝对能量差。[原相对势与算子][fermion] · [两档场表][scalar]

## 从绕行壳到曲率

沿用 0b7f81b9 的覆盖热核支配、偶性和二阶一致收敛。设 \(q_*(w)=|w|^2-(\sum_i w_i)^2/5\)、\(\ell=w_3-w_4\)，记 \(S_J=\sum_{0<\operatorname{diam}(w,0)\le J}\ell^2 q_*^{-4}\)，\(S=\lim_{J\to\infty} S_J\)。五元组以共同整数平移取商，每个类有唯一末坐标为零的代表。直径截断与长度壳都在坐标置换下不变。十对坐标的差平方和等于 \(5q_*\)，故每个这样的壳上
\[
 \sum\ell^2 q_*^{-4}=\tfrac12\sum q_*^{-3}.
\]
直径 \(j\) 壳有 \(20j^3+10j\) 项。两个端点相对均值的平方偏差给 \(q_*\ge j^2/2\)。按递减函数的积分界，\(S-S_J<40/J^2+10/J^4\)。直接枚举 \([-J,J]^4\) 中的非零代表，\(J=6\) 时有 9030 项，\(21.36958882<S_6<21.36958883\)，\(S<22.48841599\)，\(q_*\le43.2\)。取 \(J=12\) 时有 122460 项，\(21.65824063<S_{12}<21.65824064\)，\(S<21.93650067\)，\(q_*\le172.8\)。[绕行归一化与直径壳][radial] · [有理复算][replay]

令 \(k=6(2\pi)^2/(16\sqrt5\pi^8)\)。每个标量绕行的零角曲率非负。质量 \(m=10^9\,\mathrm{GeV}\) 对应 \(\beta=m/M=5\times10^{-8}\)。设 \(L=\pi^2q_*\)，在固有时积分中换元 \(v=L/\tau\)，有质量对无质量的积分比为
\[
 \frac{\int_0^\infty v^3e^{-v}e^{-\beta^2 L/v}\,dv}{\Gamma(4)}
 \ \ge\ 1-\frac{\beta^2 L}{3}.
\]
这里用 \(e^{-x}\ge1-x\) 和 \(\Gamma(3)/\Gamma(4)=1/3\)。无质量的权为一，所有质量的权至多为一。荷平方乘色弱维数和重数后，两行无质量标量合计 \(60\)，五行有质量标量合计 \(1194\)。费米绝对上界使用五塔，Dirac 因子 \(2\) 乘覆盖核支配因子 \(4\)，得到 \(960\)。令 \(\varepsilon_J=\beta^2\pi^2\max_{\operatorname{diam}\le J}q_*/3\)，则
\[
 F_A''(0)\ge k\big[(60+1194(1-\varepsilon_J))S_J-960 S\big],
 \qquad |F_A''(d)|\le k\cdot2214\,S .
\]
壳外标量零角曲率只会提高下界。将 0b7f81b9 在 \(|d|\le93.49\times10^{-9}\) 上的曲率变差 \(<2.46\times10^{-8}\) 扣除，\(J=6\) 给 \(3.63<F_A''(d)<34.75\)。扩至 \(J=12\) 得 \(4.2566196<F_A''(d)<33.888472\)。[Kato 主控及曲率变差 0b7f81b9][curvature] · [有理复算][replay]

由 \(F_A(0)=F_A'(0)=0\) 积分两次。若统一曲率界为 \(0<L_0<F_A''<U_0\)，达标点的角绝对值下界为 \(a\)，见证的角绝对值上界为 \(b\)，则对各自固定的联络有
\[
 \frac{F_A(d)}{F_{A_w}(d_w)}>\frac{L_0a^2}{U_0 b^2},
 \qquad
 M^4[F_A(d)-F_{A_w}(d_w)]>\frac{M^4}{2}(L_0a^2-U_0 b^2).
\]
\(J=6\) 和 \(b=1.874\times10^{-9}\) 已给全带比值 \(>258\)。表中用 \(J=12\)、\(b=1.8733403566\times10^{-9}\)，以及全带下端 \(a=93.325\times10^{-9}\) 或对应编号的有理角盒下端。角盒由实际零点端点计数与 Hardy \(Z\) 变号认证。《OMEGA MATH》引用的冻结 RH 提供全局临界线结论，用于既有双钟密度推导。本页曲率和能量不等式是固定场表下独立的书面推导与有理复算。完整真空排序仍需基线差、相互作用与径向稳定性。固定尺度的有限规范容差也留下两个规范差严格同时为零的问题。[前缀见证][witness] · [全带与实际编号][band] · [OMEGA MATH][omega] · [冻结 RH][rh]

## 复算

在本目录以 Python 3 标准库运行。脚本用 Machin 级数和整数平方根夹住常数，以有理数检验所有阈值及三个角盒的归属。角盒的来源和 Kato 主控见上述固定修订。

~~~sh
python3 -B ch39-two-fixed-mass-cross-background-angle-cost.py
python3 -B -O ch39-two-fixed-mass-cross-background-angle-cost.py
~~~

[replay]: ch39-two-fixed-mass-cross-background-angle-cost.py
[witness]: https://github.com/the-omega-institute/trureturing-experiments/blob/17f1d31acc8adbf52fac280f093ffbbd1561e7e5/experiments/ch39-omega-research/replay/ch39-actual-prefix-scalar-vacuum-fails-gauge-match.md
[band]: https://github.com/the-omega-institute/trureturing-experiments/blob/54f3906dae3b5b91682c765e925c888fa573b88f/experiments/ch39-omega-research/replay/ch39-extended-stable-compact-density-with-two-physical-zeros.md
[curvature]: https://github.com/the-omega-institute/trureturing-experiments/blob/0b7f81b9708c2c4e371b74ecdcecd0be5b322d49/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-short-line-restoring-force.md
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[fermion]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[scalar]: https://github.com/the-omega-institute/trureturing-experiments/blob/655776a7c37061b31e8888fd7f608d39fb069e07/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-periodic-scalars.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
