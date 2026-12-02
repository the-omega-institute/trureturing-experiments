# 短 Wilson 线上的全能窗规范容差排除

固定原五步度量、五座 Dirac 塔、自旋 $0011$、$M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}$、$\mu_0=1\,\mathrm{TeV}$、低能规范输入 $(0.467453,0.63811,1.0583)$ 及 $y_t(\mu_0)\in[0.8573,0.8659]$。使用共同热权的两圈规范流和一圈 SM 顶汤川流。在短 Wilson 线 $b=de$、$e=(0,0,1,-1)$ 上，以周数计 $|d|=\operatorname{dist}(d,\mathbb Z)\le1/2$。对下表中的每个角度、整个 $[\mu_0,M_{\rm KK}]$ 和每个允许的光滑自对偶、保联络 $C_5$ 等变荷三 $SU(2)$ 味联络，三支逆耦合维持 $A_i>7$，且 $\Delta=\max_i A_i-\min_i A_i>0.001$。这一联络量词包括原相邻步 Serre 族的所有稳定首钟。[两档场表][two-mass] · [八双重态场表][eight] · [含顶流方程][flow] · [复算][replay]

| 周期味单态复标量场表 | 已排除的 $\lvert d\rvert$ 闭段 | 短线整圆排除测度 |
| --- | --- | ---: |
| 两档体质量 | $[1/10000,4997/30000]$、$[5003/30000,2499/10000]$、$[2501/10000,9997/30000]$、$[10003/30000,497/1000]$ | $4963/5000=0.99260$ |
| 八双重态 | $[1/100000,4997/30000]$、$[5003/30000,2499/10000]$、$[2501/10000,9997/30000]$、$[10003/30000,497/1000]$ | $49639/50000=0.99278$ |

两档表在 $10^9\,\mathrm{GeV}$ 放入 $(10,9,9,15,9)$ 份 $(Q,U,D,L,E)$，在零体质量再放入 $2Q+U$。八双重态表在 $10^9\,\mathrm{GeV}$ 放入九套 $(Q,U,D,L,E)$，再放入八份荷 $3$、色单态的弱双重态。后者的质量证书覆盖整个 $[13673.79465,13673.79467]$ GeV，包括由公开零角一圈等式调谐的质量。两个表中原五种荷均为 $(1,-4,2,-3,6)$。周期边界、表内重数、质量及共同热权处方都是指定模型输入。[两档场表][two-mass] · [八双重态场表][eight]

## 折叠角色与全塔热权

令 $x=\|qd\|_{\mathbb T}$。在有理闭角盒 $[l,r]$ 上，将 $[ql,qr]$ 两端排序。若区间含整数则 $x_{\min}=0$，否则取两端距离中的较小值。若含半整数则 $x_{\max}=1/2$，否则取较大值。反射 $d\mapsto-d$ 时，标量用 $n\mapsto-n$，Dirac 用 $SU(2)$ 的平行反酉结构及原二阶自旋角色 $e/2$。因此闭段取反后保留全部热权。这里只将短线圆的测度作归一化。[全圆角色折叠与反酉对称][circle]

写 $a=(M_{\rm KK}/\mu)^2$ 和 $Q[n]=|n|^2+(\sum_i n_i)^2$。标量取一个最短角色代表 $ze$，其中 $|z|=x$。主格权为 $e^{-a((m/M_{\rm KK})^2+2x^2)}$。对 $n\ne0$，$Q[n]\ge2$，由范数反三角不等式有 $Q[n+ze]\ge(1-x)^2Q[n]$。再用 $Q[n]\ge|n|_1$，令 $X=e^{-a(1-x_{\max})^2}$，非主格权总和至多 $8X(1+X^2)/(1-X)^4$。在 $x=1/2$ 的另一同能层也计入尾和。每个标量的上界同时取主格上界加此尾和与 $\Theta_0(a)=\sum_n e^{-aQ[n]}$ 两者较小者。后一个上界来自平坦热核的正绕行系数和非负体质量。[平坦谱及热核支配][eight] · [全圆谱界][circle]

Dirac 的总角色是 $(1/2+qd)e$，到整数的距离为 $1/2-x$。取 $R=1/2-x_{\max}$。联合 Gram、Kato 和旋转给最低无量纲平方谱 $s_1\ge(1/2-x)^2(2-B^2)$ 以及 $B^2\le e^{6s_1}\Theta_0(6)$。若 $g>0$ 满足
$$
g<R^2\bigl(2-1.000124\exp(6g)\bigr),
$$
则反设 $s_1\le g$，右端括号为正，代入即得 $s_1>g$。程序用 28 次有理二分试探 $g\in[0,R^2]$，只保留通过严格 Arb 比较的下界。另由半角色 $s_1>0.12$ 和平方根谱的移位界，$\sqrt{0.12}-\sqrt2\,x_{\max}>0$ 时也可使用此差的平方。取两条下界的较大值。全塔热权位于 $[0,4\Theta_0(a)]$，在 $a>5$ 时还至多为 $4.1\exp[-(a-5)g]$，其中 $g$ 现在表示所取的下界，允许为零。[联合 Gram 与 Kato 推导][circle] · [半角色谱隙][half-gap]

复算用 $\|n\|_\infty\le3$ 的完整格和。在第 $j\ge4$ 壳，$Q[n]\ge j^2$ 且点数为 $64j^3+16j\le80j^3$，故余项至多
$$
\frac{80\cdot4^3 e^{-16a}}{1-(5/4)^3e^{-9a}}.
$$
对 $a>20$，用 $Q[n]\ge |n|_1$ 即给 $\Theta_0(a)\le1+16e^{-a}$。程序复核 $\Theta_0(6)<1.000124$、$4\Theta_0(5)<4.1$ 和半角色使用的 $e^{3(0.12)}\Theta_0(3)+4(0.12)<1.985$。[半角色热证书][half-gap]

## 有理角盒与时间网格

程序中 `BAND_CUTS` 逐列保存四组有理角端点，八双重态的第一组再向左添加 $1/100000$。同组相邻端点构成闭子盒。两档表有 37 盒，八双重态表有 38 盒。可证子盒先逐个重放整段时间，全部时片通过后才进入闭区间合并。任何子盒若无法证成，重放会以非零状态退出并指明子盒及出问题的时片。表中端点给出覆盖范围。覆盖之外的角与真正容差分界留待进一步判定。[角盒与合并检查][replay]

取 $t=\log(\mu/\mu_0)$。前 1960 个闭时间片的端点是 $i/64$ 与 $(i+1)/64$，$i=0,\ldots,1959$。末片从 $1960/64$ 到 $\log(2\times10^{13})$，用 Arb 夹住超越端点，同时取其对应的精确 $a=1$。每片使用两端的外向 $a$ 界来计算全部热权，包括格和尾和五座 Dirac 塔。演化变量是三支 $A_i$、直接投影的 $D_{12},D_{23},D_{13}$ 及 $\log y_t^2$。群系数先以有理数投影，再转为 Arb。每个周期复标量的 $b_i$、$B_{ij}$ 按各自重数和原表示计算，顶汤川系数按 SM 的 $Q,U$ 群指标核对。[热权流及群系数][flow] · [有理系数依赖][coefficients]

在每片起点包络的三支 $A_i$ 外各扩半径 $1$，在 $\log y_t^2$ 外扩半径 $3/20$。验证整个管内 $A_i>7$，并用管内流速的绝对上界乘片长，逐支严格小于相应半径。首次退出论证保证轨道在管内走完整片。各差值用其投影流速积分，避免从独立的 $A_i$ 盒相减。对从片初起算的任意 $0\le v\le h$，差值落在 $D_{ij}(t)+[0,h]D'_{ij}(\text{管})$，并用 $h$ 推到下一片端点。每片三个绝对下界的最大值严格超过 $0.001$。复算所得跨片跨盒下界分别大于 $0.1668$ 和 $0.3072$。

## 双钟下密度与统一问题

原实际正非平凡零点以高度计重编号 $(u_n,d_n)$。原双钟无条件二维 Haar 等分布，稳定首钟删去 $u=0,1/2\pmod1$ 两条竖线。带内稳定集的边界落在有限条零测度的坐标线上，故其实际编号自然密度恰为反射后闭段长度之和。全模型排除事件包含这些带内编号，其下自然密度至少分别为 $0.99260$ 和 $0.99278$。相应的稳定容差通过事件上自然密度至多为 $0.00740$ 和 $0.00722$。这些是固定角带的渐近结论。[双钟等分布][haar] · [稳定域][stable]

《OMEGA MATH》引用的冻结经典 RH 声明给实际零点的临界线结论。这里的面积到编号下密度单独使用上述无条件等分布，区间流使用给定物理谱。有限高度的具体示例另有独立计数与 Hardy 变号证书。两档表在编号 $1665780304$、$2852211511$ 的 $|d|<9.35\times10^{-8}$ 处，已公开整个顶输入带在预选尺度上的容差见证。它们落在本次闭段覆盖外，而且具有正的一圈角势代价。寻找首个达标编号需有效的有限相位计数或逐编号认证。由统一作用量选择场表、质量、味联络与离零角真空仍是原开放问题，尤其还需要含相互作用的 Wilson 势及同一方案下的有质量两圈阈值。[Omega Math][omega] · [冻结 RH][rh] · [实际编号证书][ordinals]

## 复算

用 CPython 3.12.13、python-flint 0.9.0 和 FLINT 3.6.0，在本目录运行 `python3 -B -O ch39-folded-gram-full-window-exclusion.py`。唯一导入的本仓程序是固定版本的有理群系数源，重放前核对文件内容的 SHA-256。格和、角盒、流方程和时间推进均由本入口计算。Arb 使用 96 位及单线程，检查在优化模式中生效。退出 0 后两表各输出已证子盒数、全窗极差下界包络、四个闭段及其整圆测度。[复算入口][replay] · [有理系数依赖][coefficients]

[replay]: ch39-folded-gram-full-window-exclusion.py
[coefficients]: https://github.com/the-omega-institute/trureturing-experiments/blob/ed1cb2f349d397c8aca6eeea8fb980384f640261/experiments/ch39-omega-research/replay/ch39-adjacent-fixed-kk-coupled-two-loop-threshold-flow.py
[circle]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-full-circle-exclusion.md
[half-gap]: https://github.com/the-omega-institute/trureturing-experiments/blob/ed1cb2f349d397c8aca6eeea8fb980384f640261/experiments/ch39-omega-research/replay/ch39-small-wilson-angle-excludes-all-common-matching-windows.py
[flow]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-fixed-body-wilson-top-crossing.md
[two-mass]: https://github.com/the-omega-institute/trureturing-experiments/blob/655776a7c37061b31e8888fd7f608d39fb069e07/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-periodic-scalars.md
[eight]: https://github.com/the-omega-institute/trureturing-experiments/blob/15f70e86ae103e96d56d6bdad12117ef0ee4d50b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-zero-wilson-crossing.md
[ordinals]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[haar]: https://github.com/the-omega-institute/trureturing-experiments/blob/ed1cb2f349d397c8aca6eeea8fb980384f640261/experiments/ch39-omega-research/replay/ch39-actual-zero-native-gauge-threshold-resonance-density.md#haar-面积就是实际编号密度
[stable]: https://github.com/the-omega-institute/trureturing-experiments/blob/ed1cb2f349d397c8aca6eeea8fb980384f640261/experiments/ch39-omega-research/replay/ch39-adjacent-serre-real-phase-separation.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
