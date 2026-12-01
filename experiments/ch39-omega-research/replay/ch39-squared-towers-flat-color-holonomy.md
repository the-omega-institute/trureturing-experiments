# 两枚钟平方规范交点的三挠平坦色链

固定第 78,596 与 91,038 枚实际正零点的原磁超荷、绕数 $h=1$、Wilson 质量 $139/40$ 和闭合第五链。对每枚零点，全部 **1161** 个空间周期平坦三挠 $SU(3)$ 类都给出 $u^c$ 净指数 **0**。任意独立弱链在两个夸克弱单态上作用为单位。每条 $u^c$ 颜色线的 Wilson 核严格可逆，完整三色核的负、正、零惯性为 $(171366,171366,0)$。因此在这两处，平坦三挠色链无法使两种夸克弱单态同时达到逐色 $+3$。甚至只要求完整 $u^c$ 表示的总指数为 $+9$，也已排除。[原规范交点与超荷](ch39-squared-tower-five-representations.md) · [第 34 枚的平坦色分类](ch39-real34-flat-three-torsion-su3.md)

## 模型和浮点筛查

在 $(\mathbf Z/13)^4$ 上取四个坐标周期角色 $a\in\mathbf F_3^4$，记 $\zeta=e^{2\pi i/3}$。每条颜色线的四个坐标单步相位为 $\zeta^{a_j}$，且 $13\equiv1\pmod 3$。第五步是 $-\sum_j e_j$，其相位为 $\zeta^{-\sum_j a_j}$。真平坦性要求坐标小方环和闭合五步环的色积均为单位。按固定坐标轴的周期规范等价，三色角色是行列式约束 $a+b+c=0$ 下的无序三元组。两角色相同即三角色全同，所以有 81 个中心类及 $(81^2-81)/6=1080$ 个非中心类。任何空间变化的平坦链都可经周期逐站规范变换归约到这个代表。第 34 枚的九个地址中心输入由改边地址取相位，八个非单位输入有中心曲率。[分类证明](ch39-real34-flat-three-torsion-su3.md) · [原地址色的曲率](ch39-squared-towers-color-singlet-obstruction.md)

本页用反三重态角色直接给单线编号。对基本表示的三元组 $(a,b,c)$，实际夸克线的角色是 $(-a,-b,-c)$，取负在 1161 个类上是双射。令 $F_a(k)=-\operatorname{Tr}\operatorname{sgn}(H_a(k))/2$，其中 $k$ 是磁线 $u$ 的带号幂。$d^c$ 读 $F_a(+1)$，$u^c$ 读 $F_a(-2)$。原规范质量钟取平方，Wilson 磁角沿用 $h=1$，即
$$
\theta_d=\gamma_n\big[\arccos(1-d/1734)-\arccos(1-244/1734)\big],
\qquad d\in\{724,804\}.
$$
输入高度沿用原证书。下表的切口分母为 $2^{24}$。临界带零点的累计数在切口间恰增一，且 Hardy $Z$ 异号。严格复算用整枚 Arb 高度球传入边相位。[高度与规范证书](ch39-squared-tower-five-representations.py)

| 零点编号 | 高度切口分子 | 浮点角色数 | 浮点 $(F_a(+1),F_a(-2))$ | 两幂各自最小浮点 Schur 绝对谱值 |
| --- | --- | ---: | --- | --- |
| 78,596 | $[1013899015734,1013899015735]$ | 81 | $(3,0)$ 共 81 条 | $0.00292905$，$0.19450511$ |
| 91,038 | $[1155867069536,1155867069537]$ | 81 | $(3,0)$ 共 81 条 | $0.00151604$，$0.19286304$ |

浮点程序独立从 Pauli 矩阵构造五方向系数，对移位动量逐点计算 Wilson 自由逆符号，再用四维 FFT 压到 259 个改边端点。它在端点的提升坐标上共轭消去局部色相位，分别加入两种带号磁幂的 425 条改边，比较自由和改边 Schur 块的负惯性。浮点正一倍荷读数用于筛查。下文严格证明只需负二倍荷。[复算程序](ch39-squared-towers-flat-color-holonomy.py)

## 同一个残差界覆盖每枚零点的全部角色

设 $H_a^0$ 为自由扭转核，$P$ 为支撑站的嵌入，$G_a=P^*(H_a^0)^{-1}P$，压缩维数 $d=1036$。对自由动量 $p_j=2\pi(n_j/13+a_j/3)$ 及 $p_5=-\sum_{j=1}^4 p_j$，原四维自旋符号迹为零。它的平方是标量
$$
\big(61/40-\sum_j\cos p_j\big)^2
+\sum_j\big(\sin p_j-\tfrac15\sum_i\sin p_i\big)^2.
$$
Arb 在每个动量上验证该值严格为正。因此每个自由动量有两个正、两个负本征值。每条自由线的正负惯性各为 $2\cdot13^4=57122$。在计算 $G_a$ 时，压缩端点上的相位共轭与浮点模型一致。425 条有磁改边的两个提升端点相差原步长，因此变换后只剩下磁改边矩阵 $V$，在同一高度上对全部角色共用。[移位 Fourier 区间实现](ch39-real34-center-color-holonomy.py)

令 $\Delta_a=G_a-G_0$，$T=(I+VG_0)^{-1}V$。零角色沿用原带隙合同法，验出自由 Schur 块和 $-2$ 磁幂 Schur 块的负惯性均为 518。由此得到 $F_0(-2)=0$。用球算术验算二进制有理矩阵 $\widehat T$ 的残差 $R=(I+VG_0)\widehat T-V$。若 $b>0$ 是真零角色磁 Schur 块的谱隙下界，恒等式
$$
(I+VG_0)^{-1}=I-V(G_0^{-1}+V)^{-1}
$$
给出 $\|T-\widehat T\|_\infty\le \|R\|_\infty(1+\|V\|_\infty\sqrt d/b)$。[区间合同](ch39-rh-driven-local-index-certificate.py)

对每一非零角色，将 Arb 得到的 $\Delta_a$ 的实部与虚部分别舍入到分母 $2^{42}$，逐个验证每一分量误差小于 $2^{-42}$。设 $\widehat\Delta_a$ 为舍入矩阵，$\epsilon=2d/2^{42}$，$\eta$ 为上述 $T$ 误差界。用精确整数积和整数平方根逐项向上包住 $\widehat\Delta_a\widehat T$ 的复模。正权对角矩阵 $W$ 由浮点提名，验算只用其整数权。带权无穷范数有上界
$$
\|W^{-1}\widehat\Delta_a\widehat T W\|_\infty
+\frac{\max_i W_{ii}}{\min_i W_{ii}}
\left[\epsilon\|\widehat T\|_\infty+
 (\|\widehat\Delta_a\|_\infty+\epsilon)\eta\right].
$$
脚本逐条验证总上界小于一。由
$$
I+(G_0+t\Delta_a)V=(I+t\Delta_a T)(I+G_0V),\qquad 0\le t\le1,
$$
得到整个插值无奇异点。插值只作用于有限 Hermitian 矩阵，允许避开逐角色对 $G_a$ 求逆。

具体地，考虑
$$
K(G)=\begin{pmatrix}-G&I\\ I&V\end{pmatrix}.
$$
$K(G)$ 可逆当且仅当 $I+GV$ 可逆。在真实扭转端点，完整分块矩阵
$$
\begin{pmatrix}H_a^0&P&0\\ P^*&0&I\\ 0&I&V\end{pmatrix}
$$
可先消去 $H_a^0$，得到 $K(G_a)$。也可先消去右下 $2d$ 维块，得到 $H_a^0+PVP^*$。右下块与 $\begin{pmatrix}0&I\\I&0\end{pmatrix}$ 合同，正负惯性各为 $d$。两种消元给 $F_a(-2)=n_-(K(G_a))-d$。沿 $G_0+t\Delta_a$，$K$ 始终可逆且 Hermitian，故该差与零角色相同。这同时认证逐色指数和完整核可逆性。

两枚零点的零角色压缩逆误差均至多 $5\times10^{-12}$，真磁 Schur 谱隙均至少 $0.099999999995$。下表的带权范数上界已经计入舍入和参考残差。两个等轴角色给出预选的非平凡中心周期代表，其余角色通过同一判据逐个验算。

| 零点 | $(1,1,1,1)$ 上界 | $(2,2,2,2)$ 上界 | 全体角色最大上界 | 舍入与残差修正最大上界 |
| --- | ---: | ---: | ---: | ---: |
| 78,596 | $0.870566182575$ | $0.869391776327$ | $0.910248606174$ | $9.12683\times10^{-7}$ |
| 91,038 | $0.848431619425$ | $0.858439894629$ | $0.904743560132$ | $9.12770\times10^{-7}$ |

## 覆盖范围与复算

本实验覆盖两处固定的实际高度、固定超荷提升及 1161 个真平坦三挠色类，允许任意独立的弱链。所得结论用原来未改色背景的规范塔交点作为基准。色链进入规范阈值与反馈后，交点须按新塔计算。原四问仍开放。[《量子计算的几何直觉》§33.9](https://github.com/the-omega-institute/trureturing-books/blob/main/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#sec-ch39-11-4) · [四问总账](https://github.com/the-omega-institute/trureturing-books/blob/main/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md)

在本目录执行以下命令。复算环境为 Python 3.12.13、NumPy 2.5.4、python-flint 0.9.0 和 FLINT 3.6.0。高度证书用 192 位，Green 球算术与参考残差用 128 位，矩阵乘积认证用整数。复算依赖的基准脚本按 SHA-256 核对。BLAS、FLINT 各用一线程。浮点复算约 65 秒，严格复算约 682 秒，均退出 0。

~~~sh
python3 -B ch39-squared-towers-flat-color-holonomy.py --scan
python3 -B ch39-squared-towers-flat-color-holonomy.py
~~~
