# 曲率与凝聚精确抵消时临界净体积服从 Gamma 极限

在八层有限 Regge 格的破缺希格斯模型中，令 $\epsilon=\Gamma-\Gamma_c>0$、$v_*^2=-w/\lambda$。当 $\beta=\xi v_*^2$ 时，常凝聚场的曲率项抵消。此时临界主项从另一侧已知的曲率驱动形式变成
$$
Z(\Gamma_c+\epsilon)\sim C_0\epsilon^{-d},\qquad
\epsilon\langle V\rangle\longrightarrow d,\qquad
\epsilon V\ \Longrightarrow\ {\rm Gamma}(d,1),\qquad d=\frac{12803}{4}.
$$
$C_0$ 为正且有限，Gamma 分布使用单位速率。指数来自 7680 个平方边长、512 个四实分量场和共同真空取向。这里保持恒等规范联络，积分整个 $O(4)$ 取向轨道；改变场内容或几何测度会改变指数。[联合测度与临界值](破缺希格斯势使有限Regge配分函数出现严格体积阈值.md) · [剩余曲率非零时的临界主项](临界体积系数把Regge曲率涨落放大为精确的平均体积主项.md) · [计数和局部展开复算](ch39-regge-critical-gamma-volume.py)

## 大尺度上的径向和方向积分

写 $q=au$，在归一形状 $u$ 的紧邻域内，设 $\Phi_a(u)$ 为扣除常真空势与常凝聚曲率后的场积分。设 $N=512$。大尺度有
$$
a^{b_H}\Phi_a(u)\longrightarrow L(u)>0,\qquad
b_H=N+\tfrac32(N-1)=2557/2,
$$
且左边对 $a\ge1$ 及整个形状域有共同上界。为证明这一点，按每个顶点写 $H_i=r_i n_i$、$n_i\in S^3$。配方后，势的主项为 $-ca^2\|F\|^2$，$F=|H|^2-v_*^2$；铰链项至多 $C a\|F\|$，只需部分势项即可吸收。节点求值给 $\|F\|^2\ge c'\sum_i(r_i^2-v_*^2)^2$。梯度能控制 $a\sum_{ij\ {\rm 相邻}}|H_i-H_j|^2$，比较常数对形状一致。这些估计使任一 $r_i$ 离开 $(v_*/2,2v_*)$ 的区域有指数小的积分：留一部分四次衰减积分所有场幅，其余部分给 $\exp(-c a^2)$。在该半径区间内，若任一 $n_i$ 离开锚点方向 $n_1$ 的固定小球，连通格的边差平方和有正下界，从而得到 $\exp(-c a)$ 衰减。

在剩余区域保留 $n_1$ 的整个角测度，取 $y_i=a(r_i-v_*)$、$n_i=\exp_{n_1}(z_i/\sqrt a)$，其中 $z_i\perp n_1$、$z_1=0$。场 Jacobian 给出 $a^{-N-3(N-1)/2}$；除去该因子，Jacobian 有界并收敛到正数。节点势估计给 $e^{-c\sum y_i^2}$，梯度能和锚定图的谱隙给 $e^{-c'\sum_{i\ne1}|z_i|^2}$。在小球内球面坐标与距离双 Lipschitz，故两者合成一致的可积控制。在单纯形内记 $\langle\cdot\rangle$ 为重心插值。切向展开给
$$
aF\ \longrightarrow\ 2v_*\langle y\rangle
 -v_*^2(\langle |z|^2\rangle-|\langle z\rangle|^2).
$$
梯度能、势及铰链剩余项均逐点趋于有限实值。控制收敛给出所需 $L(u)$，积分核严格为正，故 $L(u)>0$。

## 总体积的极限分布

尺度测度为 $a^{M-1}da$，$M=7680$。将大尺度部分代入 $e^{-\epsilon a^2 V(u)}$，令 $s=\sqrt\epsilon\,a$。由上界、$V(u)$ 一致正和控制收敛得到 $d=(M-b_H)/2$ 与
$$
C_0=\frac{\Gamma(d)}2\int_{\mathcal U}L(u)V(u)^{-d}\,d\mu(u).
$$
小尺度部分原有的可积界对 $\epsilon$ 一致。在同一积分中插入 $(\epsilon V)^k$ 给出全部固定正整数阶矩的 Gamma 极限；等价地，拉普拉斯变换是配分函数比 $Z(\Gamma_c+(1+t)\epsilon)/Z(\Gamma_c+\epsilon)\to(1+t)^{-d}$。特别地，此处平均体积发散的幂次为一，剩余曲率系数非零时的幂次为二。两种情况下临界距离 $\epsilon$ 仍是输入。
