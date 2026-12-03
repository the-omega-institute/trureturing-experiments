# 十九点壳接地 Berry 行列式的全局极小值

固定十九点贝伦德球壳的 135 条无向边，采用单位边权、零裸质量和冻结的 Berry 输运。记两只钟的弧度角为 $x,y$。对升序边 $i<j$，记冻结源码给出的整数为 $(a_{ij},b_{ij},u_{ij},v_{ij})$，并令
$$
 U_{ij}=\frac{u_{ij}+i\sqrt3\,v_{ij}}{\sqrt{u_{ij}^2+3v_{ij}^2}}
         e^{i(a_{ij}x+b_{ij}y)}.
$$
$H_q$ 取对角度数、非对角元 $-U_{ij}^q$ 及其共轭。删去极点的行列时保留极点边在其他顶点上的对角贡献。令 $D_q=\det(H_q/19)$，$S_q=\log D_q$。证据为书面证明和外舍入 Arb/Acb 区间证书。全部行列式系数由冻结边数据给定，参考角只用于比较。[冻结几何](https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-shell-clock-holonomy.py) · [原接地规范](https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-arc-relative-determinant.py)

## 全局极小值

对每个 $|q|\in\{1,2,3,4,6\}$，在原生 $2\pi$ 环面上，
$$
 \min S_q=S_q(0,0),\qquad
 \operatorname*{argmin} S_q=(2\pi/|q|)\mathbb Z^2\bmod 2\pi.
$$
更一般地，对任意非空有限个上述荷及固定正系数 $w_q$，$\sum_q w_q S_q$ 的极小值为 $\sum_q w_q S_q(0,0)$，取到它的相位恰为 $(2\pi/g)\mathbb Z^2\bmod 2\pi$，其中 $g=\gcd\{|q|:w_q>0\}$。这覆盖这些接地块的正幂乘积，及取正整数重数的块直和。原生环面有 $g^2$ 个代表元，活跃带荷块所见的规范商上只有一类。例如 $H_2$ 单块在原生环面有四个极小点，荷 $1,-3$ 的乘积只有原点。

对接地向量 $f$ 延拓 $f_{\rm pole}=0$，则 $f^*H_q f=\sum_{i<j}|f_i-U_{ij}^q f_j|^2$。18 条极点辐边给出 $\|f\|^2$，所以 $H_q/19\succeq I/19$。逐点复共轭给出 $D_{-q}=D_q$。保持钟地址、共轭 Berry 分子的壳反射使 $D_q(-x,-y)=D_q(x,y)$。无钟内边连通，使保持这些边的顶点 $U(1)$ 相位规变只能是常数。两类有钟边均存在，所以角平移是带荷块的规范周期当且仅当两个荷乘角平移都属于 $2\pi\mathbb Z$。即使在极小点，无钟回路 $(0,2,6,0)$ 的单位 Berry 和乐 $z$ 仍有无限阶，因为 $(z+z^{-1})^2=40902^2/418527993$ 是非整数有理数，而根单位的迹平方是代数整数。

设 $X=qx,Y=qy$，$\mu_q$ 为 $D_q$ 的环面均值。所有正向有钟项共用三个列，反向项共用三个行。任一行列式项的正、反向时钟因子各至多三个。因此 Laurent 支撑满足 $|a|,|b|,|a+b|\le 3$。对称性把 36 个非零频率配成 18 个余弦模式，
$$
 D_q/\mu_q=1+\sum_{(a,b)} c^{(q)}_{a,b}\cos(aX+bY).
$$
每个坐标取至少七个等距相位即可精确分离支撑上的各个频率。证书逐荷用 7 与 11 阶离散傅里叶投影外包围全部系数，并核对两组区间相交。

对整数 $a,b$，由单位圆弦长的三角不等式和 Cauchy–Schwarz，
$$
 1-\cos(aX+bY)\le
 (|a|+|b|)\bigl[|a|(1-\cos X)+|b|(1-\cos Y)\bigr].
$$
在原点差值中，保留两个轴向负系数的增量，忽略其他非负增量，再用上述不等式控制所有正系数的损失。以 $c_+=\max(c,0)$ 记正部，则 $d_x=-c_{1,0}-\sum c_+(|a|+|b|)|a|$，$d_y=-c_{0,1}-\sum c_+(|a|+|b|)|b|$。全部五荷都有 $d_x>0.077,\ d_y>0.078$，所以
$$
 \frac{D_q(x,y)-D_q(0,0)}{\mu_q}\ge
 d_x(1-\cos X)+d_y(1-\cos Y).
$$
原点达到等号。任一个活跃钟角偏离 $2\pi$ 整格就给出严格增量。取对数保序，正加权和的极小点取各块极小点的交。证书中的 $S_q(0,0)$ 数值是精确最小值的外包围，两个轴向常数用于证明严格性。

## 参考味差的整条轨迹

冻结味读数取第 11661 枚正 ζ 零点纵坐标 $\gamma$。六个弦平方为 $(32,724,804)$ 的三角面均带差钟。将方向统一到地址 $(1,-1)$ 后，其 Berry 分子是各三个 $816\pm23i\sqrt3$，故平均实和乐为 $A\cos(x-y)$，其中 $A>0$。定义 $\theta_d=\arccos(1-d/1734)$ 及 $\delta=\arccos\cos[\gamma(\theta_{724}-\theta_{804})]$。与冻结味标量相等的点恰为 $x-y=\pm\delta\bmod 2\pi$。球算术给出 $0.14965576381076<\delta<0.14965576381078$。[冻结味处方](https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-height-independent-flavor-vacuum.py) · [已有目标点梯度](https://github.com/the-omega-institute/trureturing-experiments/blob/11f4328d82182b1f9b7ad090fb0e824c8edc41eb/experiments/ch39-omega-research/replay/ch39-native-grounded-logdet.md)

由 $1-\cos(X-Y)\le2[(1-\cos X)+(1-\cos Y)]$，每个 $S_q-S_q(0,0)$ 在这两条参考直线上都至少为
$$
 \log\!\left(1+\frac{\mu_q\min(d_x,d_y)}{2D_q(0,0)}
                        [1-\cos(q\delta)]\right)>0.
$$
下表将极小值近似列出，并将参考直线的严格下界向下取整。完整外包围可由证书复算。

| $|q|$ | $S_q(0,0)$ 近似 | 两条参考直线上的 log 行列式超额严格大于 |
| --- | ---: | ---: |
| 1 | −7.1651528310 | 0.000566 |
| 2 | −7.7920426826 | 0.006609 |
| 3 | −7.1433949542 | 0.004694 |
| 4 | −7.6958136138 | 0.021843 |
| 6 | −7.5632850427 | 0.036936 |

## 实际零点能逼近的下确界

两只钟共用同一高度 $t$，相位为 $(t\alpha,t\beta)$，其中 $\alpha=\theta_{724}-\theta_{244}>0$ 和 $\beta=\theta_{804}-\theta_{244}>0$。若整数 $m,n$ 满足 $m\alpha+n\beta=0$，则令
$$
 \zeta_d=e^{i\theta_d}=\frac{1734-d+\sqrt{-d(3468-d)}}{1734}
$$
得到 $\zeta_{724}^{m}\zeta_{804}^{n}\zeta_{244}^{-m-n}=1$，其中各虚平方根取正虚部。三个根号内的数在 $\mathbb Q^\times/\mathbb Q^{\times 2}$ 中独立，因为素数 13、7、37 各仅在其中一个数有奇赋值。其多二次域存在仅翻转 724 根号的自同构。将变换后的恒等式与原式相除得到 $\zeta_{724}^{2m}=1$。有理数 $\zeta_{724}+\zeta_{724}^{-1}=1010/867$ 非整数，故 $\zeta_{724}$ 不是根单位，$m=0$。由 $\beta>0$ 得 $n=0$。

倘若正实高度 $t$ 命中某个极小点，则存在正整数 $g$ 及整数 $k,l$ 使 $g t\alpha=2\pi k$ 且 $g t\beta=2\pi l$。由 $t,\alpha,\beta>0$ 知 $k,l>0$，而 $l\alpha-k\beta=0$ 矛盾。故每个实际正 ζ 零点纵坐标的值都严格高于环面最小值。

把全部非平凡 ζ 零点的正纵坐标按重数计入。对每个非零整数向量 $(m,n)$，标量频率 $(m\alpha+n\beta)/(2\pi)$ 非零。Hlawka 的无条件纵坐标等分布定理给出对应 Fourier 字符的计重平均趋零，多维 Weyl 判据随即给出 $(\gamma\alpha,\gamma\beta)\bmod 2\pi$ 在整个环面等分布。每个极小点的任意开邻域都出现于任意高的实际纵坐标，连续性使这些高度上的下确界等于环面最小值。这个下确界在正零点纵坐标集合上没有取到。[Ford–Zaharescu §1 所引 Hlawka 定理](https://arxiv.org/pdf/math/0405459v2)

## 第 39 章的适用范围

该证书排除了第三问中让这个固定、单位权、零裸质量接地行列式及其正混合选出参考味相位的途径。共同微观作用仍须给出第一问的规范阈值与希格斯尺度、第二问的四维手征算子与三代指标、第三问的物理味真空与汤川及重子选择定则，以及第四问的 Lorentz 型自旋二传播与引力及真空归一。按同一作用无拟合地导出原四问的验收仍为 0/4。

## 复算

用 Python 和 python-flint 0.9.0。在实验仓库根目录运行下列命令。解压复算包后可在同目录直接运行脚本。检查会重建接地矩阵和 90 个余弦系数，逐荷核对两个 DFT 网格、正轴界及整个参考差角集合的严格能隙，并验证高度代数证明所用的整数数据。

~~~sh
python3 -B experiments/ch39-omega-research/replay/ch39-global-native-vacuum.py --check
~~~

[复算源码](ch39-global-native-vacuum.py) · [外舍入区间](ch39-global-native-vacuum.json)
