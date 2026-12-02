# 十九点 \(C_3\) 壳的最小计数温比上限

固定十九点贝伦德壳的两臂 Gibbs 作用、\(C_3\) 重数 \((7,6,6)\) 和 \(\lambda=5\times10^{-8}\)。预先取 \(T=\tau/\lambda^2=p/q\)，其中 \(p,q\) 为正且互素。对指定整周平坦首钟壁和满足原 \(C^2\) 条件的邻近稳定首钟，首次有通过原规范容差的上限是 **\(\max(p,q)=29\)**。上限 28 的 483 个温比全失败。上限 29 的 539 个温比中恰有 \(29/21\) 和 \(29/15\) 通过；其余 537 个对所有顶初值及原能窗中的所有尺度均有 \(\Delta>0.00103413\)。 [原十九态计数证书][count] · [全温选角][temperature] · [复算][replay]

## 计数上限和两支的尺度

上限 \(N\) 指 \(1\le p,q\le N\)。任意未约分的计数对给出的温比已包含在其约分对中。确切计数为 \(1+2\sum_{k=2}^N\varphi(k)\)，其中 \((1,1)\) 贡献一项，\(\max(p,q)=k\) 的互素对在正方形的两边各贡献 \(\varphi(k)\) 项。这里比较的是两项计数的共同整数上限。原证书的分母 21 最小性适用于其认证的第一支闭窗，第二支在本枚举中出现的分母是 15。壳态重数在整个枚举中固定。 [原最小分母结论][count]

沿用原五座 Dirac 味塔、自旋 \(0011\)、七行两档合计 168 个周期复标量分量、零标量 VEV、\(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)。固定 \(1\,\mathrm{TeV}\) 的规范中心 \(g=(0.467453,0.63811,1.0583)\)。记顶初值 \(y=y_t(1\,\mathrm{TeV})\in[0.8573,0.8659]\)，\(x=\log(\mu/(1\,\mathrm{TeV}))\)，物理能窗 \(10^{13}\le\mu/\mathrm{GeV}\le10^{15}\)。写 \(A_i=4\pi/g_i^2\)、\(D_{ij}=A_i-A_j\) 及 \(\Delta=\max_i A_i-\min_i A_i\)。温比在顶初值之前预选。逐输入通过条件是 \(\forall y\,\exists\mu\) 使 \(\Delta<0.001\)，共用运行能标的条件是 \(\exists\mu\,\forall y\) 使同一不等式成立。以下的最优运行能标随输入取值，表中列的是共同覆盖它们的闭区间。 [原规范流与尾界][flow]

| 温比 | \(10^9\lvert d_*\rvert\) | 最优 \(x_*\) | 最优 \(\mu_*/\mathrm{GeV}\) | 最优 \(\Delta_*\) |
| --- | --- | --- | --- | --- |
| \(29/21\) | [6.790266, 6.790273] | [26.650319195, 26.650397260] | [375047738367984, 375077036032016] | [0.000255612, 0.000362604] |
| \(29/15\) | [2.281899, 2.281901] | [26.624041787, 26.624119554] | [365320820223984, 365349249536016] | [0.000886770, 0.000993189] |

另在较紧的 \(29/15\) 支上，固定 \(x=26.624107\)，即 \(\mu\in[365344653074784,365344653074785]\,\mathrm{GeV}\)。同一精确 \(x\) 给出全顶带统一上界 \(\Delta\le0.000995272\)。第一支的共同运行能标已由另一份公开证书给出，固定 \(x=26.65036\) 得 \(\Delta<0.000385307\)。两支的通过尺度集合不相交。对每一支，\(D_{12}'<0,D_{23}'<0\)，且零点窗内 \(P'=D_{12}'+D_{23}'<-1\)。取间隙中的 \(x=26.637\)，两支在该点均有 \(\lvert P\rvert>0.001\)。第一支在该点及更低尺度失败，第二支在该点及更高尺度失败。 [29/21 原固定尺度证书][fixed29] · [复算][replay]

## 闭区间判别

全温证明给出唯一极小绝对角 \(t_*=\lvert d_*\rvert\)，有号角为 \(\pm t_*\)，\(t_*\) 随 \(T\) 严格下降。复用平坦壁 Ewald 曲率，在 \(F'(t)/t\) 的包围中加入 \(10^{-6}\) 的靠壁曲率误差和小于 \(2.46\times10^{-8}\) 的近角漂移。每个中段温比的闭角盒用斜率严格异号认证。沿用原冷、热两端全窗排除，其中 \(T\le1.297582\) 给 \(\Delta>0.0035\)，\(T\ge2.243137\) 给 \(\Delta>0.00118\)。 [角与尾部排除证书][count] · [冷端][restoring] · [热端][low]

| 上限 | 冷端 | 中段 | 热端 | 中段排除 | 通过 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 28 | 297 | 78 | 108 | 78 | 0 |
| 29 | 331 | 88 | 120 | 86 | 2 |

对中段，原迹热权经已核对的谱隙控制逐塔余项。全流和零层流的逐坐标强迫差小于 \(10^{-18}\)，零层流最大行和 Lipschitz 界为 \(1/4\)。从相同初值出发，用首次退出界封闭时间管，三阶 Taylor 区间推进每步，再加入半径 \(10^{-18}h e^{h/4}\) 的全流误差。步长 \(1/64\)，最后截到能窗上端。两个差值在全部 \(23\le x\le\log(10^{12})\) 内严格下降，覆盖物理窗。对每个被排除的中段温比，在全顶带、全闭角盒上认证一个有理切时，两差一正一负且绝对值同大于证书下界。较早时刻沿用正差，较晚时刻沿用负差，由此覆盖全窗。最小认证下界出现在 \(27/14\)，切时 \(x=26.623988\)，正差为 \(D_{23}\)。程序输出每个中段排除项的角盒、切时、差值符号和向下舍入的下界。 [原流与逐塔证据][flow] · [复算][replay]

对两通过支，把闭顶带均分为八格并覆盖各自完整闭角盒。每格认证 \(P=D_{12}+D_{23}\) 在 \([26.61,26.67]\) 的两端严格异号。\(P=0\) 时 \(D_{12}=-D_{23}\)，从而 \(\Delta_*=\lvert(D_{23}-D_{12})/2\rvert\)。该点唯一最优。此前在根处为非负的差值严格更大，此后在根处为非正的差值严格更负。用区间导数和中值定理包围移动零点及其极差，再对八格取并集。中点浮点数只用于提出有理切时，所有结论由 Arb 的有向区间不等式给出。 [复算][replay]

上限 29 枚举中，两支的最近相邻候选分别为 \(11/8,18/13\) 和 \(27/14,2\)，全部排除。第一支所在的公开全顶通过温窗是 \([1.377061,1.383547]\)。本证书覆盖有限候选及列出的闭角盒，连续温比达到阈值的全局边界、高于 29 的计数对及分母的全局最小值仍待判定。 [已证连续子窗][temperature] · [复算][replay]

## 证据范围

《OMEGA MATH》所引冻结经典 RH 声明给出非平凡 \(\zeta\) 零点的临界线定位。互素计数枚举是有限整数算术，选角和规范流证书是给定物理模型的 Arb 区间计算。实际编号若要精确实现上述角和独立素数相位的联合极小，还需要相应算术证据。现有两个实际编号的临界带计数与 Hardy \(Z\) 证书属于原固定质量条件。 [《OMEGA MATH》][omega] · [冻结 RH][rh] · [实际编号证书][zeros]

这里输入了两臂作用、Gibbs 迹和独立连续素数相位的极小化，邻域宽度沿用原 \(C^2\) 接续的存在性。温比的物理选择、该壳作用的阈值反馈、跨联络真空比较、径向和混合稳定性及严格规范相等仍属统一问题。 [平坦壁接续][wall] · [书中统一问题][book]

## 复算

在本目录或公开复算包的解包根目录，使用 Python 3.12.13 和 python-flint 0.9.0。

~~~sh
python3 -B -O ch39-berend-c3-minimum-count-temperature.py
~~~

程序核对固定上游源码摘要，重算全部 88 个中段候选，并输出上述闭盒和严格不等式。冷端及热端的独立证书和运行说明见原资料。标准输出 SHA-256 为 `a74dc1b5351e31b20c5e8007fddf6511bb9114c587d0b20f7298bb2d55c0d03b`。 [中段复算][replay] · [冷端][restoring] · [热端][low]

[replay]: ch39-berend-c3-minimum-count-temperature.py
[fixed29]: https://github.com/the-omega-institute/trureturing-experiments/blob/a62b179eb5f4785ec5281399e74491355e9fdb67/experiments/ch39-omega-research/replay/ch39-c3-neutral-magnetic-radion.md
[count]: https://github.com/the-omega-institute/trureturing-experiments/blob/f3dc9bfece2639d1657c9ba91d1dab4f9116d62b/experiments/ch39-omega-research/replay/ch39-berend-c3-count-temperature.md
[temperature]: https://github.com/the-omega-institute/trureturing-experiments/blob/6d4814e869b7395011ccaca60be50df60b40b1fb/experiments/ch39-omega-research/replay/ch39-berend-c3-all-temperature.md
[flow]: https://github.com/the-omega-institute/trureturing-experiments/blob/aa1a44a261a03d7a1f4bc69c641b98c858a51489/experiments/ch39-omega-research/replay/ch39-c5-wall-angle-all-scale.md
[restoring]: https://github.com/the-omega-institute/trureturing-experiments/blob/39ca25cd6c502d4e156cbe7e31329e2cdab91486/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-restoring-band-all-scale.md
[low]: https://github.com/the-omega-institute/trureturing-experiments/blob/c837646511f50ffa8ce4a56e71502d0f372b0c4a/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-all-scale-low-angle.md
[wall]: https://github.com/the-omega-institute/trureturing-experiments/blob/12a777f1794f72a2080083b469bb4b1f63bfb5e5/experiments/ch39-omega-research/replay/ch39-serre-integer-wall-haar-curvature.md
[zeros]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[book]: https://github.com/the-omega-institute/trureturing-books/blob/de8d3946cfab91e5d5daf183bd9fee05f9372d5e/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
