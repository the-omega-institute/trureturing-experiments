# 十九态计数温比在原规范全能窗中的排除

在十九点贝伦德壳的两臂 Gibbs 模型中，固定 \(C_3\) 重数 \(7,6,6\)、振幅总和 \(\lambda=5\times10^{-8}\) 及 \(T=\tau/\lambda^2\)。若指定温比由两个单壳整数计数给出，即 \(T=p/q\) 且 \(1\le p,q\le19\)，约分后共有 **239** 个不同取值。对指定整周首钟平坦壁底及充分靠近该壁的稳定首钟，239 个取值各自选出的 Wilson 角全部满足 \(\Delta>0.001\)，同时覆盖 \(y_t(1\,\mathrm{TeV})\in[0.8573,0.8659]\) 与 \(\mu\in[10^{13},10^{15}]\,\mathrm{GeV}\)。允许任意正有理温比时，\(29/21\) 落在已证的全顶通过子窗，且在该子窗内的约分分母最小。 [全温角响应][temperature] · [原全顶规范流][flow] · [复算][replay]

## 温比划分与闭角盒

沿用原五座 Dirac 味塔、自旋 \(0011\)、两档体质量合计 168 个周期复标量分量、零标量真空期望值、\(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\) 以及 1 TeV 的规范中心 \(g=(0.467453,0.63811,1.0583)\)。模型假定壳作用按原两臂构造取迹，并在固定味联络上独立极小化素数相位。扣除零角值以后，写 \(F(t)=[V_A(de)-V_A(0)]/M_{\rm KK}^4\)，\(t=|d|\) 按周计。选角满足
\[
\frac{F'(t)}{t}
=\frac{2\pi\lambda\cos(\pi t)}{t}
 \frac{7-6e^{-3s/2}}{7+12e^{-3s/2}},\qquad
 s=\frac{2\sin(\pi t)}{\lambda T}.
\]
公开全温证明保证每个 \(T>0\) 的绝对角极小值唯一，且随 \(T\) 严格下降。复算用 Ewald 平坦壁曲率包围 \(F''_{\rm flat}(0)\)，加入 \(10^{-6}\) 的 \(C^2\) 邻域误差及小于 \(2.46\times10^{-8}\) 的近角曲率漂移，围住 \(F'(t)/t\)。在每个待查温比上，脚本用斜率异号核定闭角盒的两端，盒宽小于 \(10^{-5}\) 纳周。壁邻域的宽度仍由原 \(C^2\) 接续的存在性给出。 [全温唯一性及角响应][temperature] · [平坦壁与稳定邻域][wall]

| 温比范围 | 约分后个数 | 全顶全能窗的排除依据 |
| --- | ---: | --- |
| \(T\le1.297582\) | 146 | 绝对角大于 \(9.27\) 纳周且小于 \(17.24958\) 纳周，落在原宽恢复带，\(\Delta>0.0035\) |
| \(1.297582<T<2.243137\) | 39 | 各用一个闭角盒和一个共用切时覆盖整段顶初值 |
| \(T\ge2.243137\) | 54 | 绝对角小于 \(1.874\) 纳周，落在原低角带，\(\Delta>0.00118\) |

Arb 验得 \(T(9.27\,\mathrm{纳周})>1.297582\) 与 \(T(1.874\,\mathrm{纳周})<2.243137\)。精确有理枚举在 \([1.297582,1.297583]\) 与 \([2.243136,2.243137]\) 内均无候选，切点的外向放宽保留了同一组 39 个中段温比。指定平坦壁的五次角色平方谱隙是 \(0.30\)。谱移位至多 \(6\sqrt{2}|d|\)，因此稳定背景通用的移角后平方谱隙 \(>0.11999\) 同样适用于该壁。 [原宽恢复带][restoring] · [原低角带][low] · [平坦壁谱隙][flow]

## 全顶带分界时刻

记 \(x=\log(\mu/(1\,\mathrm{TeV}))\)，\(A_i=4\pi/g_i^2\)，\(D_{ij}=A_i-A_j\)，\(\Delta=\max_i A_i-\min_i A_i\)。原共同热权两圈规范流和一圈 SM 顶流的逐塔尾界把零层与完整流的逐坐标强迫差限制在 \(\epsilon=10^{-18}\)，零层的最大行和 Lipschitz 界取 \(1/4\)。在每个时间步从同一初值比较两条流。首次退出界封闭二者的共同时间管，在管内用零层三阶 Taylor 余项推进，并逐坐标附加半径 \(\epsilon h e^{h/4}\)。步长取 \(1/64\)，最后一步截到 \(\log(10^{12})\)。程序对每个完整闭角盒、**整个**闭顶初值带和整个 \(23\le x\le\log(10^{12})\) 验证 \(D_{12}'<0\)、\(D_{23}'<0\)。 [原逐塔尾和差值流][low] · [原全顶时间管][flow] · [复算][replay]

对每个中段温比，脚本以 \(D_{13}\) 的近似穿零时刻选一个有理 \(x_c\)，然后用 Arb 检查该确切时刻。若 \(D_{12}(x_c)>\delta\) 且 \(-D_{23}(x_c)>\delta\)，则在 \(x\le x_c\) 以 \(D_{12}\) 下界 \(\Delta\)，在 \(x\ge x_c\) 以 \(-D_{23}\) 下界 \(\Delta\)。另一种符号次序交换 \(D_{12}\)、\(D_{23}\) 的角色。每个严格下界 \(\delta\) 均大于 \(0.001\)，同时覆盖两边和所有参数。程序逐项输出角盒、切时、正差和经向下舍入的 \(\delta\)。 [复算][replay]

| \(T\) | 绝对角闭盒（纳周） | \(x_c\) | 切时正差 | 整个顶带与能窗的 \(\Delta\) 严格下界 |
| --- | --- | ---: | --- | ---: |
| \(11/8\) | \([6.958717,6.958723]\) | 26.652560 | \(D_{12}\) | 0.001112633 |
| \(18/13\) | \([6.688515,6.688521]\) | 26.649041 | \(D_{23}\) | 0.001118734 |
| \(2\) | \([2.166889,2.166891]\) | 26.625361 | \(D_{12}\) | 0.001380058 |

全体 239 个温比的共同严格下界为 \(\Delta>0.001112633\)。每个中段温比的角和顶初值在同一管内传播，各只用一个切时。 [复算][replay]

## 通过子窗内的最小分母

原已证闭窗 \([1.377061,1.383547]\) 完全落在 \((11/8,18/13)\) 内，且包含中介数 \(29/21=(11+18)/(8+13)\)。Arb 围住 \(29/21\) 选出的绝对角为 \([6.790266,6.790273]\) 纳周，整个闭角盒落在原已证全顶通过角带 \([6.718,6.90]\) 纳周内。此处每个顶初值可在原能窗内各自选择尺度，使 \(\Delta<0.001\)。 [全温通过窗][temperature] · [原逐顶通过结果][flow]

若约分有理数 \(a/b\) 严格介于 \(11/8\) 与 \(18/13\)，则整数 \(i=8a-11b\) 与 \(j=18b-13a\) 均至少为一。行列式 \(18\cdot8-11\cdot13=1\) 给出 \(b=13i+8j\ge21\)，等号唯一对应 \(a/b=29/21\)。因此最小分母结论的范围是该已证闭窗。窗外的通配温比及其最小分母仍待确定。239 个计数温比的全窗排除由逐塔流证书给出。 [复算][replay]

## 算术输入与统一问题

《OMEGA MATH》所引冻结 RH 声明给出经典 \(\zeta\) 非平凡零点的全局临界线位置。原双钟与有限素数相位可用等分布处理预定的正体积逼近盒。两枚已有有限编号证书分别使用全临界带计数与 Hardy \(Z\) 异号，属于原固定物理输入下的独立算术证据。这里的 \(p/q\) 枚举与分母界属于有限整数算术。把选出角及独立素数相位的精确极小同时落实到实际零点编号，仍需相应的算术证书。 [OMEGA MATH][omega] · [冻结 RH][rh] · [两枚有限编号][zeros] · [双钟与有限素数相位][prime]

单十九态计数是本次检验的温比模型类。温比和两臂作用仍需由同一物理作用推导。全塔比较沿用给定场表、热权和零 VEV，壳作用对阈值的反馈仍待控制。跨味联络的共同真空基线、径向和混合稳定性、与同一重整化方案一致的阈值及严格规范相等仍属第 39 章统一问题。 [原全圆径向界][radial] · [第 39 章统一问题][book]

## 复算

在本目录或公开复算包的解包根目录，用 Python 3.12.13 和 python-flint 0.9.0 运行下列命令。

~~~sh
python3 -B -O ch39-berend-c3-count-temperature.py
~~~

全温响应、原低角和宽恢复带证书、原全顶证书均以固定源码摘要核对。脚本重算温比划分、闭角盒、移角后谱隙、39 个全顶全能窗切时和 \(29/21\) 的闭窗归属。上游整带证书的独立入口见各自说明。完整运行耗时 34.610 秒，退出 0，标准错误为空。标准输出 SHA-256 为 `5becc5b6f96407b289e64012988e1c3c32a5a0f16573f801f58c1d63f8e8e43c`。 [复算][replay]

[replay]: ch39-berend-c3-count-temperature.py
[temperature]: https://github.com/the-omega-institute/trureturing-experiments/blob/6d4814e869b7395011ccaca60be50df60b40b1fb/experiments/ch39-omega-research/replay/ch39-berend-c3-all-temperature.md
[flow]: https://github.com/the-omega-institute/trureturing-experiments/blob/aa1a44a261a03d7a1f4bc69c641b98c858a51489/experiments/ch39-omega-research/replay/ch39-c5-wall-angle-all-scale.md
[wall]: https://github.com/the-omega-institute/trureturing-experiments/blob/12a777f1794f72a2080083b469bb4b1f63bfb5e5/experiments/ch39-omega-research/replay/ch39-serre-integer-wall-haar-curvature.md
[restoring]: https://github.com/the-omega-institute/trureturing-experiments/blob/39ca25cd6c502d4e156cbe7e31329e2cdab91486/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-restoring-band-all-scale.md
[low]: https://github.com/the-omega-institute/trureturing-experiments/blob/c837646511f50ffa8ce4a56e71502d0f372b0c4a/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-all-scale-low-angle.md
[zeros]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[prime]: ch39-two-clocks-prime-phases.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[book]: https://github.com/the-omega-institute/trureturing-books/blob/de8d3946cfab91e5d5daf183bd9fee05f9372d5e/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
