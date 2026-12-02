# 用 RH 控制每个有限素数截止的调和权

固定十九态双臂壳、原双钟校准与近角曲率条件，取高度至多二十亿的 83 枚候选零点及其 332 个有号闭窗。若按递增素数排列的 $p w_p$ 非负且不增，权重总和为正，则在**任意有限素数截止**上，实际相位的归一化读数都落入十八素数凸包。在上述所有窗内，短线势沿 $|d|$ 严格增加。这包括 $w_p=1/p$ 和所有 $w_p=p^{-s}$、$s\ge1$。角导数在固定权重与固定味背景上计算。[原双钟与零点](ch39-common-clock-zero-certificate.md) · [十八素数凸包上的角向力](ch39-prime-hull-through-sixty-one.md)

## 把中段的每一枚素数都放在最不利方向

写 $K=10^6$、$Y=10^{27}$。在每个编号的十八边形上，用单位外法向 $v$ 与截距 $b$ 表示一条边，内侧为 $\Re(\bar v z)\le b$，且 $0.45<b\le1$。设 $z_p=p^{i\gamma_n}$。调和读数位于该半平面，等价于其未归一化的有向和非负：

$$
D(X)=\sum_{p\le X}\frac{b-\Re(\bar v z_p)}p.
$$

当 $X\le K$ 时，既有有限前缀凸包证书与 Abel 求和已经覆盖所有非增权重。对 $K<X\le Y$，新增项的总贡献至少为 $-(1-b)\sum_{K<p\le Y}1/p$。这一步允许中段所有素数的相位都取对该边最不利的方向。[百万内的完整前缀证书](ch39-monotone-prime-weights.md)

由 RH 的 Schoenfeld 误差界，$x\ge2657$ 时 $|\pi(x)-\operatorname{li}(x)|\le\sqrt{x}\log(x)/(8\pi)$。对 $1/x$ 作一次分部求和。主项为 $\log(\log Y/\log K)$，两端误差合计至多 $2\log K/(8\pi\sqrt K)$，因为 $\log x/\sqrt x$ 在这里递减。误差积分至多 $(2\log K+4)/(8\pi\sqrt K)$，直接由 $\log x/x^{3/2}$ 的原函数给出。因此该段的总调和质量小于 $1.50644$。[Schoenfeld 原文](https://doi.org/10.1090/S0025-5718-1976-0457374-X) · [常数复算](ch39-rh-harmonic-prime-weights.py)

## 在大素数段恢复严格正的方向

令 $S(x)=\sum_{p\le x}z_p$、$A(x)=b\pi(x)-\Re(\bar v S(x))$。已认证的 RH 相位估计给出 $|S(x)|<0.095284\pi(x)$，适用于 $x\ge Y$ 和这些实际高度。因此 $A(x)>0$，任意 $X\ge Y$ 满足

$$
D(X)-D(Y)=\frac{A(X)}{X}-\frac{A(Y)}{Y}+\int_Y^X\frac{A(t)}{t^2}\,dt
\ \ge\ -\frac{A(Y)}{Y}.
$$

这里 $A(Y)\le(1+0.095284)\pi(Y)$。用 $\pi(\sqrt Y)\le\sqrt Y$，再对 $[\sqrt Y,Y]$ 使用 Schoenfeld 与 $1/\log t\le2/\log Y$，得到锚点损失 $A(Y)/Y<0.03524$。[大截止相位估计与 RH 输入](ch39-rh-equal-prime-prefix-force.md)

对每个候选编号，程序用 Arb 计算截至 $K$ 的调和相位与总质量，并在十八条边上扣除上述两段的损失。83 个编号的每条边仍有严格大于 $0.9$ 的未归一化余量。所以每个有限调和前缀的归一化相位均在相应凸包内。最后对非增数列 $h_p=pw_p$ 作有限 Abel 求和，任意这样的归一化读数都是调和前缀的凸组合。所用素数序列始终有有限截止。[全分片证书](ch39-rh-harmonic-prime-weights.json) · [逐片复算](ch39-rh-harmonic-prime-weights.py)

复算包中使用 python-flint 0.9.0。运行下列命令并将分片号取遍 1 至 30，便可核对所有编号与边的余量。

~~~sh
python3 -B ch39-rh-harmonic-prime-weights.py 22
~~~
