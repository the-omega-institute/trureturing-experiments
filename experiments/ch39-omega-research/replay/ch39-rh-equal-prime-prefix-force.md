# 由 RH 的素数计数误差界排除大等权前缀的 Wilson 驻点

让每个不超过实数 \(X\) 的素数承担相同权重，总权仍为十九态壳中的 \(\lambda=5\times10^{-8}\)。在原四个有号角窗与原物质曲率界下，\(X\ge10^{27}\) 时，任意 \(14\le t\le2\times10^9\) 的固定素数读数都使短线角势沿 \(|d|\) 严格上升。因此该高度段内任何实际正零点都不能用这种等权处方给出窗内的角向驻点。这一结论覆盖整段实高度，且允许任意大的有限素数截止。[原四窗与角向导数](ch39-high-zero-simplex-slope.md) · [数值常数复算](ch39-rh-equal-prime-prefix-force.py)

## RH 在估计中的位置

写 \(S(X,t)=\sum_{p\le X}p^{it}\)。固定经典 RH 的结果给出 Schoenfeld 估计所需的前提。对 \(y>2657\)，
\[
 E(y)=\pi(y)-\operatorname{li}(y),\qquad
 |E(y)|\le\frac{\sqrt y\log y}{8\pi}.
\]
算术输入是素数计数偏离平滑函数的显式误差。该误差在分部求和后控制壳中合成相位 \(z=S(X,t)/\pi(X)\) 的模。[冻结的经典 RH](https://github.com/the-omega-institute/trureturing/blob/23358dcfdaaf2c194b0f816c26833ccb9ee542e5/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json) · [Schoenfeld 原文](https://doi.org/10.1090/S0025-5718-1976-0457374-X) · [Büthe，式 (7.2)](https://arxiv.org/pdf/1410.7015)

令 \(L=\log X,\ Y=\sqrt X,\ U=2\times10^9\)。将求和按 \(p\le Y\) 与 \(Y<p\le X\) 分开，前一段的模至多 \(Y\)。后一段对 \(E\) 作 Stieltjes 分部积分，得到主项 \(I=\int_Y^X y^{it}/\log y\,dy\) 及误差
\[
 X^{it}E(X)-Y^{it}E(Y)-it\int_Y^X y^{it-1}E(y)\,dy .
\]
其模至多 \((1+U)L\sqrt X/(4\pi)\)，因为 \(\int_Y^X y^{-1/2}\,dy\le2\sqrt X\)。对 \(I\) 用 \(y^{1+it}/(1+it)\) 再作一次分部积分，得到
\[
 |I|\le\frac{X/L+2Y/L+4X/L^2}{\sqrt{1+t^2}}.
\]
同时 \(\pi(X)\ge\pi(X)-\pi(Y)\ge(X-Y)/L-\sqrt X L/(4\pi)\)。于是
\[
 |z|\le
 \frac{(1+2/Y+4/L)/\sqrt{197}+L/Y+(1+U)L^2/(4\pi Y)}
      {1-1/Y-L^2/(4\pi Y)} .
\]
当 \(L\ge27\log 10>4\)，\(L^j e^{-L/2}\) 对 \(j=0,1,2\) 均递减，分子递减、正分母递增。只需在左端 \(X=10^{27}\) 向外求值，便得全范围 \(|z|<0.095284\)。[区间复算](ch39-rh-equal-prime-prefix-force.py)

## 从平滑误差到角向力

取 \(u=|d|\)，令 \(d=\sigma u\)，\(x=2\sin(\pi u)/(T\lambda)\)。原模型中每个壳指数的归一导数为
\[
 D_j=-\Re\!\left(\omega^j\frac{-\sigma i e^{2\pi i d}z}{\cos(\pi u)}\right).
\]
所以配分函数对数的归一导数，即三个 \(D_j\) 的 Gibbs 加权平均，至多为 \(|z|/\cos(\pi u)\)。原物质曲率下界给出 \(F'(u)\ge(18.2125926048-0.0000010246)u\)。把四窗的最小绝对角 \(2281899/10^{15}\) 及最大绝对角 \(6790273/10^{15}\) 分别代入物质下界和壳上界，得到
\[
 \frac{H'(u)}{2\pi\lambda\cos(\pi u)}>0.037 .
\]
此处固定素数高度而变短线角。模型输入还包括指定的曲率适用背景、原温比与角窗。偏重素数 67 的四素数构造在同一窗口产生严格极小；本估计说明权重分配本身会改变能否发生真空选择。介于小支持实验和这里的充分截止之间的等权前缀需要另行检验。[四素数构造](ch39-four-prime-wilson-vacuum.md) · [复算包](../ch39-omega-math-replay.zip)
