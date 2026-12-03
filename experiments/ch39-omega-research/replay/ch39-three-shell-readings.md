# 三个原壳返回量恢复传播尺度和双钟

在第 2,852,211,511 枚实际正 ζ 零点的参考双钟盒内，取原十九站正跳跃矩阵 $W$ 的三个未归一化读数
$$
 S=(W^2)_{00},\qquad C_0=(W^3)_{00},\qquad C_{11}=(W^3)_{11}.
$$
这三个实数可唯一确定传播尺度 $0\le t\le20$、首钟 $u$ 和有向差钟 $d$，并给出任意逐项有界误差下的联合恢复界。原五站方案的站点 6、9、14 三步读数都可去掉。这里只使用两个带标签站点，每次读取三个标量。三个是要求恢复全部三个连续参数时的最少连续标量读数。 [书中三步返回式和 Berry 相位](https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/omega-unification/zh/ch01-behrend-shell-and-frequencies.md#sec-ou-1-2) · [实验中的原传播幅与三步矩](https://github.com/the-omega-institute/trureturing-experiments/blob/6f369c4b7e68b31aaf869d79a7b2bd7db7a8f9f8/experiments/ch39-omega-research/replay/ch39-shell-clock-transfer-map.md#L1-L9)

双钟各可离参考值 $10^{-5}$ 周。在 160 位 Arb 中，参考首钟为 $0.660822441228651523171093\ldots$ 周，有向差钟为 $93.41523259547707497762\ldots$ 纳周。高度围证的两个有理端点是 $310068126055256540103252196749042973\,2^{-88}$ 和 $2480545008442052320826017573992343785\,2^{-91}$。高度约为 $1001884150.170142599467515919$。复算从这两个端点重建 $u=\gamma(\theta_{724}-\theta_{244})/(2\pi)\bmod1$ 和 $d=\gamma(\theta_{724}-\theta_{804})/(2\pi)\bmod1$，其中 $\theta_\ell=\arccos(1-\ell/1734)$。沿用公开证书的全带计数和 Hardy $Z$ 异号来取得编号及高度，局部区间检查没有重新做计数。连续盒内的恢复结论不需要调用 RH。 [原双钟角](https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-unification/zh/ch02-quaternion-clocks-and-haar-zeros.md#L34) · [有限零点证书 §证书与适用范围](https://github.com/the-omega-institute/trureturing-experiments/blob/6f369c4b7e68b31aaf869d79a7b2bd7db7a8f9f8/experiments/ch39-omega-research/replay/ch39-outer-actual-zero-exact-gauge.md#L16-L20)

## 误差界

设两个盒内输入与同一组观测相容。两个三步读数各有独立绝对误差上界 $\varepsilon$，二步读数的绝对误差上界为 $\sigma$。记 $q=t^2$。若两输入的尺度都落在表中同一闭段，则
$$
 |\Delta q|\le 2\sigma/m,\qquad
 |\Delta u|\le 2(\varepsilon+K\sigma)/L_u,\qquad
 |\Delta d|\le 2(\varepsilon+K\sigma)/L_d .
$$

| $t$ 闭段 | $L_u$ | $L_d$ | $m$ | $K$ |
|---|---:|---:|---:|---:|
| 0–5 | $4\times10^{-3}$ | $2\times10^{-3}$ | $3\times10^{-2}$ | 76 |
| 5–10 | $6\times10^{-7}$ | $2.4\times10^{-7}$ | $4.4\times10^{-4}$ | 8.8 |
| 10–15 | $2.6\times10^{-11}$ | $9\times10^{-12}$ | $8.5\times10^{-6}$ | 0.79 |
| 15–20 | $6.7\times10^{-16}$ | $1.8\times10^{-16}$ | $1.48\times10^{-7}$ | 0.087 |

尺度可能跨段时取三列下界的全表最小值及 $K$ 的最大值。$t$ 的误差可由 $q$ 的界得到 $|\Delta t|\le\sqrt{2\sigma/m}$，或直接对 $S$ 在 $[0,20]$ 上二分。钳住二步观测区间后，可用两个三步约束作区间细分，或取相容集合的各坐标区间中点，使每坐标的误差至多相应直径的一半。

参考差钟距规范正角带 $[93.405,93.423]$ 纳周的两端均超过 $7.76\times10^{-12}$ 周。若共同观测与参考钟相容，且 $2(\varepsilon+K\sigma)/L_d<7.76\times10^{-12}$ 周，则观测排除局部盒中所有带外解释。例如在 $t\in[0,5]$ 时取 $\varepsilon=10^{-15}$、$\sigma=5\times10^{-17}$，两种解释的差钟相差至多 $4.8\times10^{-12}$ 周。这里的充分界允许任意误差符号及相关性。 [原局部角带与五站误差定义](https://github.com/the-omega-institute/trureturing-experiments/blob/358e151648c59ab5e8c4900e01df4960eb5d713a/experiments/ch39-omega-research/replay/ch39-shell-local-clock-resolution.md#L1-L20)

## 有限证明

记 $r_\ell=\sqrt{\theta_\ell/\theta_{804}}$、$v_\ell=t r_\ell$、$w_\ell=v_\ell/\sinh v_\ell$，取 $w_\ell(0)=1$。站点 0 的十条出边平方弦长为 $32,152,216,244,296,504,544,632,724,804$，各一条。Hermitian 反边使 $S=\sum_{e:0\to j}w_e^2$，与钟相位无关。令 $F(v)=v\coth v-1$，满足 $-t w'_e=F(v_e)w_e$ 及
$$
 -\frac{dS}{dq}=\sum_{e:0\to j}w_e^2 \frac{F(v_e)}{t^2}.
$$
在首段由 $v\cosh v-\sinh v=\int_0^v s\sinh s\,ds$ 得 $r_e^2/(3\cosh v_e)\le F(v_e)/t^2\le r_e^2\cosh v_e/3$，覆盖 $t=0$ 的连续延拓。用 $w$ 的递减性、$F$ 的递增性及宽 $1/40$ 的 800 个闭小段，核验 $-dS/dq>m$ 及两站 $|\partial_t C_i/S'(t)|<K$。计算后者的分子使用所有三角形的 $w_e w_f w_g(F_e+F_f+F_g)$ 之和，包括钟指数为零的闭路。站点 0 和 11 的原有向三角闭路数为 90 和 166。 [已归档二步与三步公式](https://github.com/the-omega-institute/trureturing-experiments/blob/358e151648c59ab5e8c4900e01df4960eb5d713a/experiments/ch39-omega-research/replay/ch39-shell-uncertain-scale-readout.md#L16-L24)

固定 $t$。写 $U=e^{2\pi i u}$、$V=e^{2\pi i(u-d)}$、$D=e^{2\pi i d}$。三步矩展开为 $C_i=c_i(t)+2\Re(p_iU+q_iV+r_iD)$，系数由原图三角闭路的 Berry 因子乘三条边幅相加。每行关于 $(u,d)$ 的导数为
$$
 -4\pi\bigl(\Im(p_iU+q_iV),\ \Im(r_iD-q_iV)\bigr).
$$
沿两钟的直线段取平均行 $(a_i,b_i)$，则 $\Delta C_i=a_i\Delta u+b_i\Delta d$。程序用整个双钟方盒和每个宽 $1/1000$ 的闭尺度子段包住两行的四个分量。该矩形包围也包含沿线段的平均行。20,000 个尺度子段上均核验 $\det=a_0 b_{11}-a_{11}b_0<0$，并分别核验 $|\det|/(|b_0|+|b_{11}|)>L_u$、$|\det|/(|a_0|+|a_{11}|)>L_d$。这两式由消去差钟或首钟给出各自的割线界。程序在 $t=0,5,13,20$ 又用直接乘十九阶矩阵交叉核验二步读数及两个三步读数的相位增量。 [原相位依赖与平均行公式](https://github.com/the-omega-institute/trureturing-experiments/blob/358e151648c59ab5e8c4900e01df4960eb5d713a/experiments/ch39-omega-research/replay/ch39-shell-local-clock-resolution.md#L14-L18)

两种相容解释的二步真值相差至多 $2\sigma$。沿固定钟相位把一个解释的尺度移到另一个解释的尺度时，积分导数比给每个三步真值的移动量至多 $2K\sigma$。固定尺度下两个真值的差因此至多 $2(\varepsilon+K\sigma)$。这给出表中联合恢复界，取零误差即得单射。为了证明最少性，取三个连续参数域的任一非空内部开盒。若两个连续实读数在这盒上单射，将其与 $\mathbb R^2$ 在 $\mathbb R^3$ 中的平面嵌入复合，即得一个从三维开盒到三维空间的连续单射。域不变定理要求像是开集，平面却没有三维内部。故两个标量读数必有精确重合。最少性针对局部连续三参数模型。只允许有限目录上的实际零点时适用不同的最少性问题。

## 第一问

这为第一问提供了从原壳读数辨认规范角带的有限误差条件。原规范模型的精确交汇仍以指定的五座 Dirac 塔、两档 168 个周期复标量分量、零标量 VEV、自旋 0011、质量标尺和 1 TeV 低能规范输入为条件，顶值通过 $D_{23}(t_{12})=0$ 选定。若采用共享径向作用的变半径版本，物理有效角还需另有 $x_*=\log(M/M_0)$ 或决定它的动力学。这里的 $t$ 是壳传播衰减尺度。推导这些场、参数、测量耦合和真空选择的共同配分函数仍是开放问题。 [书中第一问](https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q1-action-and-ew) · [原规范场表与交汇](https://github.com/the-omega-institute/trureturing-experiments/blob/6f369c4b7e68b31aaf869d79a7b2bd7db7a8f9f8/experiments/ch39-omega-research/replay/ch39-outer-actual-zero-exact-gauge.md#L3-L14) · [有效角对平衡尺度的依赖](https://github.com/the-omega-institute/trureturing-experiments/blob/358e151648c59ab5e8c4900e01df4960eb5d713a/experiments/ch39-omega-research/replay/ch39-shell-readout-top-precision.md#L16-L21)

## 复算

在解压后的目录中运行 `python3 -B ch39-three-shell-readings.py`，使用 python-flint 0.9.0。输入为公开包内的壳图、三角系数和实际零点高度文件。程序检查全部 20,000 个尺度子段和 800 个导数比子段。[逐段误差界](ch39-three-shell-readings.json)
