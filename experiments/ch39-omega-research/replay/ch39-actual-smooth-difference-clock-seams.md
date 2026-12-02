# 72,152 枚实际零点与平滑中点的差钟误差及接缝

对前 72,152 个同编号样本，最大差钟圆距离由第 **34** 枚唯一取到，约 **0.00880664973688639721 周**。第 **64** 枚严格次大，约 0.00839853746532011776 周。移动线性坐标的接缝时，两端的坐标差相对于有号最短位移改变一整周的编号数，最少 **89** 枚，最多 **162** 枚。半周接缝为 **123**，零接缝为 **131**。取均匀接缝，计数的期望约为 **123.02212098639**，每枚的平均圆距离约为 **0.001705041038 周**。[复算源码][replay]

## 实际高度、平滑高度与差钟

输入取 `b2c9a0b5` 树中的公开高度表，SHA-256 为 `73b60f125cab28726957fdb45eafe704103079a85f743d65cabaab921b4951ef`。第 `n` 个大端 96 位码 `q_n` 对应实际高度的闭围证 `[(2q_n−1)/2^81,(2q_n+1)/2^81]`。重放核对整个文件、相邻围证的严格间隔、全临界带计数 `N(56000)=72152`，并独立复核首项、第 12、34、64 枚和末项的实际高度。实际侧的逐编号认证沿用原目录。平滑侧按同编号配对，故保留略高于 56000 的最后一个平滑中点。此前的 257 枚实验已给出同一个最大值编号，这里认证其在更长前缀中仍为最大，并求出次大与全圆接缝计数。[固定高度表][input] · [原高度认证][cert] · [同编号平滑目录][smooth] · [前 257 枚对照][earlier]

记 $\vartheta(t)=\Im\log\Gamma(1/4+it/2)-(t/2)\log\pi$，其中使用右半平面上在实轴取实值的连续支。$g_n$ 是 $\vartheta(g_n)=\pi(n-3/2)$ 在 $t>14$ 的解。由 digamma 的收敛级数，

$$
2\vartheta'(t)= -\log\pi-\gamma_{\rm E}
+\sum_{m\ge0}\left(\frac1{m+1}
-\frac{m+1/4}{(m+1/4)^2+(t/2)^2}\right).
$$

每项随 $t>0$ 严格递增。对 $t_2>t_1>0$ 逐项相减，首项给出严格正下界，其余差项非负。Arb 验证 $\vartheta'(14)>0$，并检验 $14$ 和 $56001$ 的相位严格夹住全部目标。因此整个区间严格递增，各目标在上升支恰有一根。沿用 Lambert $W$ 的初值和三次牛顿步提议最近整数码，再用每个码的两个精确二进有理端点验证严格夹根。重建后的平滑码摘要与原公开值逐字节相符。[原平滑中点算法][control] · [原平滑码摘要][smooth-digest]

令 $s=(\arccos(1-804/1734)-\arccos(1-724/1734))/(2\pi)>0$，$a_n=s\gamma_n$，$b_n=sg_n$。原差钟反向时圆距离相同，接缝坐标随方向反射。本实验采用题给的正斜率。全部有号差 $\delta_n=a_n-b_n$ 均认证为 $0<|\delta_n|<1/2$，所以真实圆距离 $e_n=|\delta_n|$。由每项的外向下上界认证最大和次大严格超过其余候选。[原差钟与有限模型][million]

## 接缝如何改变线性读数

把圆上的相位用 $R_c(x)=x-\lfloor x-c\rfloor$ 表示在 $[c,c+1)$。记 $A_n$ 为从两端实提升的较小者沿正方向到较大者所扫过的短圆弧，起点开、终点闭。于是

$$
R_c(a_n)-R_c(b_n)=\delta_n-
 {\rm sgn}(\delta_n)\,\mathbf1_{\{c\bmod1\in A_n\}}.
$$

地板差等于两端之间穿过的接缝格点数（含较大端、不含较小端），而两端间距小于半周。故改变一整周的计数 $K(c)$ 恰等于覆盖 $c$ 的短弧数。第 12 枚在零接缝下的两端约为 $0.5001818939678751$ 与 $0.4972783878727612$ 周。半周接缝落在其中，线性差的绝对值变成 **0.9970964939048861 周**，圆距离始终为 **0.00290350609511393 周**。各项的圆距离和在均匀接缝下由积分逐项给出

$$
\int_0^1 K(c)\,dc=\sum_{n=1}^{72152} |A_n|=\sum_{n=1}^{72152} e_n .
$$

程序将 144,304 个起止端点外包到 $2^{-96}$ 定点网格，排序后逐一核对前一端点上界严格小于后一端点下界。按圆周顺序，相邻端点的最小保证间隔大于 $2.51067\times10^{-11}$ 周，含跨零的一对。用地板差直接数出零缝和半周缝，再从零缝出发按有向事件加减一，扫完回到原计数。端点处取进入该点前的计数，因此相邻开区间已覆盖全圆可能的计数极值。最小值的有理见证接缝约为 $0.43535532998639345$，最大值约为 $0.28318488161590049$。按区间长度积分得到的外向包围与独立逐弧求和一致。有向事件按编号的 4 字节无符号大端值和增量的 1 字节有符号值散列，SHA-256 为 `79fea4a8f917a8f198d3c94ce9191090ca38dd56bf0baf8156c26d2e7399e885`。

## 原模型的低角窗

在原普通周期场谱的零角圆窗 $\operatorname{dist}_{\mathbb R/\mathbb Z}(x,0)\le 2/25$ 中，两端均在窗内的编号有 **11,440** 枚，仅实际侧在窗内 **114** 枚，仅平滑侧在窗内 **122** 枚，两端均在窗外 **60,476** 枚。所有角球严格避开窗边界。任取圆窗中心，替换高度造成的径向距离变化至多为 $e_n$，所以仅在距窗边界至多 $e_n$ 时需要核对另一侧。对固定周期标量参数，原低角排除仍须以实际差钟及稳定首钟为输入。这里的窗内计数只判角条件。原费米子势比较以各自固定味联络为基准，跨味联络的真空选择仍需同一作用给出相对基线。[原低角排除][band] · [原费米子相对势][energy]

经典 RH 的冻结声明给非平凡零点的临界线定位。这里的有限数值结论由已认证的高度围证和 Arb 重放给出，关于接缝的恒等式来自上述地板差与圆弧长度。统一作用的谱、质量及联络选择仍待导出。[《OMEGA MATH》相关章节][omega] · [冻结声明][rh]

## 复算

用 Python 3.12.13、python-flint 0.9.0 和 160 位单线程 Arb。在公开 ZIP 解压目录或仓库的 `replay` 目录运行同一入口。

```sh
python3 -B ch39-actual-smooth-difference-clock-seams.py
python3 -B -O ch39-actual-smooth-difference-clock-seams.py
```

标准输出的数值区间以 $10^{-23}$ 周为单位记录外向整端点。仓库源码普通模式、优化模式和独立解压归档的重放输出逐字节一致，SHA-256 为 `acfba73bc0ec87610c5afe40385716f58731b9d04584f9dec02c290438f63ae6`。

[replay]: ch39-actual-smooth-difference-clock-seams.py
[input]: https://github.com/the-omega-institute/trureturing-experiments/blob/b2c9a0b5e0f89ecfff24b3815d64a14f48f997de/experiments/ch39-omega-research/replay/ch39-prime-two-zero-heights.u96be
[cert]: ch39-prime-two-integer-input.py
[smooth]: ch39-catalog-smooth-gauge-comparison-results.md
[smooth-digest]: ch39-catalog-prime-secant-gauge-results.md
[earlier]: ch39-native-first-257-spin-gauge-arc-audit.md
[control]: ch39-smooth-count-gauge-control.py
[million]: ch39-periodic-scalars-million-height-prefix.md
[band]: ch39-periodic-scalars-local-angle-exclusion.md
[energy]: https://github.com/the-omega-institute/trureturing-experiments/commit/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md
[rh]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
