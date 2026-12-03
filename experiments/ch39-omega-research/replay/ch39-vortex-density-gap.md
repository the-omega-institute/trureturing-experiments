# 涡旋凝聚密度的方差如何控制七权手征谱

在单位平方四环面上固定味通量 $e_{12}+3e_{34}$，用三份荷三标量解临界耦合的涡旋方程。记 $\kappa=e^2\tau/(2\pi)$。在整个 $12<\kappa\le40/3$ 内，七种规范权的内部 Dirac 算子按每种颜色各有三个正手征零模，反手征奇异值严格大于 $1/60$。这个范围包括用于计算形状能量的 $\kappa=13$。结论同时覆盖所有平直扭曲、自旋结构，以及该构造中每组无公共零点的全纯截面。此前更窄的区间有更大的已证谱隙。[共同涡旋作用](https://github.com/the-omega-institute/trureturing-experiments/blob/90853d2451c5f793e86caa5e1c6a4fb9a60715cf/experiments/ch39-omega-research/replay/ch39-three-condensate-vortex-shape.md) · [七权参考谱与窄区间界](https://github.com/the-omega-institute/trureturing-experiments/blob/9714a9fd9f7e02b054158d6628d1c7b4eb93e60e/experiments/ch39-omega-research/replay/ch39-vortex-seven-chiral-kernels.md)

## 约束凝聚密度的方差

取 $\Delta=\sum_i\partial_i^2$，写 $s=(s_1,s_2,s_3)$，令 $f=e^2\sum|s_j|^2$，$M=e^2\tau$，$C=M-24\pi=2\pi\delta$，$\delta=\kappa-12$。全纯方程为 $\bar\partial_a s=0$，曲率迹为 $\Lambda F_a=M-f$，相对于常曲率联络的变化写为 $-d^c u$，其中 $\Delta u=f-C$，$\int f=C$。设 $K=e^2\sum|\nabla_a s_j|^2$。全纯截面的磁 Laplace 恒等式给出
$$
\Delta f=2K-2(M-f)f .
$$
在 $f$ 的正最大值处得到 $f\le M$。在每一对正交方向 $x,Jx$ 上，全纯性给出 $\nabla_{Jx}s=i\nabla_xs$，对应的密度导数平方和为 $4e^4|\langle s,\nabla_xs\rangle|^2$。用 Cauchy–Schwarz 并对两个复方向相加，得 $|df|^2\le 2fK$。将 Laplace 恒等式乘以 $f$ 并分部积分，可得
$$
\int |df|^2\le\int f^2(M-f).
$$
写 $B=\int f^2$。由 $B^2\le C\int f^3$ 和第一正 Laplace 特征值 $4\pi^2$ 可得
$$
4\pi^2(B-C^2)\le B(M-B/C).
$$
置 $v=(B-C^2)/(C(M-C))$，则 $0\le v\le1$ 且
$$
2\pi v\le(\delta+12v)(1-v).
$$
右端减去左端是开口向下的二次式，在零处为正。若 $\delta\le4/3$，它在 $v=4/7$ 处严格为负，故 $v<4/7$。密度越集中，标量动能必须越大，这一步定量限制了允许的涨落。

## 由热核控制七权联络的变化

取常单位向量 $w$，以 $T=p/(4\pi^2)$、$p=3/5$ 分开计算 $\partial_wu=-\int_0^\infty\partial_we^{t\Delta}(f-C)\,dt$。早段导数热核的积分为零，故可从 $f$ 减去 $M/2$。由欧氏高斯周期化，方向导数核的 $L^1$ 范数至多为 $1/\sqrt{\pi t}$。早段绝对值至多为 $(12+\delta)\sqrt{p/\pi}$。

晚段积分核在非零格点 $k$ 的 Fourier 系数为 $i(w\cdot k)e^{-p|k|^2}/(2\pi|k|^2)$。按坐标反射、置换，核的平方范数为 $S(p)/(16\pi^2)$，其中 $S(p)=\sum_{k\ne0}e^{-2p|k|^2}/|k|^2$。由 $\int(f-C)^2=48\pi^2\delta v$，晚段绝对值至多为 $\sqrt{3\delta vS(p)}$。取 $t=0.302>e^{-2p}$，一维 theta 和至多为 $L=1+2(t+t^4/(1-t^5))$。四维格点平方长 $1,2,3$ 的重数依次为 $8,24,32$，其余分母至少为四，故 $S(p)<(L^4-1)/4+6t+6t^2+8t^3/3<3.908$。两段分别严格小于 $5.829$ 和 $2.99$，对任何 $w$ 都成立，给出 $\|du\|_\infty<8.819$。

七条参考权线的曲率除以 $2\pi$ 为 $q(e_{12}+3e_{34})+m e_{13}$，$q=\pm1$，$|m|\le3$。正磁场块 $b_1\ge b_2>0$ 的和与差分别为 $2\pi\sqrt{16+m^2}$ 和 $2\pi\sqrt{4+m^2}$。参考反手征平方下界 $2b_2$ 在 $|m|=3$ 取到最小值 $2\pi(5-\sqrt{13})$。参考奇异值因此严格大于 $2.959$。各权看到的联络变化为 $-q d^cu/3$，Clifford 乘法的范数至多为 $\|du\|_\infty/3$。三角不等式给出实际反手征奇异值下界 $2.959-8.819/3>1/60$。各权的拓扑指标为 $3$，故正反手征重数为 $(3,0)$。

此处固定方形度规、通量、常曲率辅助联络和临界耦合，并把费米子作为探针。平直和乐可以取自实际黎曼零点，谱隙界对所有平直取值一致。由共同微观作用选择通量、内部度规和物理质量矩阵仍需动力学推导。[有理端点复算](ch39-vortex-density-gap.py) · [复算输出](ch39-vortex-density-gap.json)
