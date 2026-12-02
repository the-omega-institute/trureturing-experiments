# 十九态壳的自由分流与有限路由制备

每个源可把全部预算自由分给 29 个汇。在参考半径 $M_0=2\times10^{16}\,\mathrm{GeV}$，每源绝对 Wilson 差角至多 6.8 纳周时，加入系数为一的路由相对熵，唯一驻点与唯一全局最小均为 $P_{ba}=1/29$。这对各源任意独立素数相位及固定在真实素数相位上的取值逐点成立。有限路由制备另有单侧误差界。[轨道字与十九态基线][word] · [独立源基线][independent] · [有理复算][replay]

## 无量纲作用与归一

设 $s=21,r=29$。$P$ 的每行是 $r$ 个权重的标准单纯形，允许所有边，列荷载自由。记 $C$ 为十九点壳上的坐标三循环。以下用 $H_b$ 表示 [轨道字基线][word] 的 $H$，相应的带权单源哈密顿量是 [独立源基线][independent] 的 $K_b=\lambda H_b$。设

$$
 B_b=(1-e^{2\pi i d_b})\sum_p q_{b,p}z_{b,p},
 \qquad H_b=\tfrac12(B_b C+\bar B_b C^\dagger),
 \qquad q_{b,p}>0,\quad \sum_p q_{b,p}=1,\quad |z_{b,p}|=1 .
$$

取 $\lambda=m/M$、$m=10^9\,\mathrm{GeV}$、$\tau_0=\lambda^2$。在 $C$ 的三个共同特征方向，$x_{bj}$ 是 $K_b/\tau_0=H_b/\lambda$ 的特征值。令

$$
 A_a(P)=\sum_b P_{ba}x_b,\qquad
 Z(A)=\frac{7e^{-A_0}+6e^{-A_1}+6e^{-A_2}}{19},
 \qquad L(P)=\sum_a\log Z(A_a(P)).
$$

$A_a$ 已经除过 $\tau_0$。一个汇的一份壳按 $19$ 归一，$r$ 个汇的壳配分为 $e^{L(P)}$。基准路由为每源均匀分布 $u_a=1/r$。若按每源记物质势 $F_b$，释放路由后的每源相对势是

$$
 \frac1s\sum_b F_b+\frac{\lambda^2}{s}\min_P J(P),\qquad
 J(P)=D(P)-L(P),\qquad
 D(P)=\sum_{b,a}P_{ba}\log(rP_{ba}).
$$

取 $0\log 0=0$。$\lambda^2 D(P)/s$ 是统计模型的路由代价。去掉该项，任何使汇谱偏离平均谱且偏离含非标量分量的输运，都会严格降低壳自由能。全边、等概独立标记及下文每汇的独立壳份数都属于制备输入。

## 有限谱宽判据

设 $W=\max_b(\max_j x_{bj}-\min_j x_{bj})$。对任意有限共同对角谱和严格正的归一迹权，若 $W=0$，唯一最小由行熵达到。若 $W>0$，下式是从谱宽保证精确均分的充分条件：

$$
 \frac{sW^2}{4r}\frac{e^W-1}{W}<1.
$$

闭单纯形积紧，$J$ 连续。若某行有零元，从该行正元转移 $\epsilon$ 至零元，熵增量为 $\epsilon\log\epsilon+O(\epsilon)$。$L$ 对矩阵元光滑，只有 $O(\epsilon)$ 的变化。故每个全局最小都在内点。以 $q_a(j)=m_j e^{-A_{aj}}/\sum_k m_k e^{-A_{ak}}$ 记各列 Gibbs 权，其中 $m=(7,6,6)$。在内点逐行减去驻定方程得

$$
 \log\frac{P_{ba}}{P_{bc}}=-\mathbb E_{q_a}x_b+\mathbb E_{q_c}x_b.
$$

令 $R=\max_b\{\max_a\log P_{ba}-\min_a\log P_{ba}\}$。两项期望都在同一行谱的凸包内，所以 $R\le W$。沿 $A(t)=(1-t)A_c+tA_a$ 插值，期望的导数为 $-\operatorname{Cov}_{q(t)}(x_b,A_a-A_c)$。有界变量方差至多为其跨度平方的四分之一，由 Cauchy–Schwarz 可对协方差取界

$$
 \tfrac14\operatorname{osc}(x_b)\operatorname{osc}(A_a-A_c)
 \le \frac{W^2}{4}\sum_d|P_{da}-P_{dc}|.
$$

每行最小值至多 $1/r$，而最大值至多是最小值的 $e^R$ 倍。因此 $R\le sW^2(e^R-1)/(4r)$。$e^t$ 的凸性使 $(e^t-1)/t$ 在 $t>0$ 递增。若 $R>0$，此式与严格谱宽判据矛盾。故每个内点驻点都是均分 $P_*$。在 $P_*$ 各列谱相同，逐行驻定方程成立，由紧性及内点论证也得到唯一全局最小。

对十九态谱，三个方向的 $x_{bj}$ 等于 $\Re(B_b\omega^j)/\lambda$，其中 $\omega=e^{2\pi i/3}$。任意两个不同三次单位根的距离是 $\sqrt3$，故

$$
 W\le \sqrt3\max_b|B_b|/\lambda
 \le \sqrt3\,2\pi\max_b|d_b|/\lambda .
$$

在 $10^9(M/M_0)\max_b|d_b|\le 6.8$ 时，$\max_b |d_b|/\lambda\le 17/125$。有理证书用 $\sqrt3<7/4$ 与 Machin 恒等式 $\pi=16\arctan(1/5)-4\arctan(1/239)$，后者分别取三项交错上界和两项交错下界，得 $\pi<670143059704/213311234375<22/7$。代回 $W<187/125<3/2$。对 $e^{3/2}$ 取到六次项，余项从七次项起按公比 $3/16$ 放大成几何和，得 $e^{3/2}\le2088119/465920<9/2$。于是

$$
 R\le \frac{21(3/2)^2}{4\cdot29}\frac{9/2-1}{3/2}R
   =\frac{441}{464}R .
$$

该带宽是充分条件。证书允许更小的实测谱跨度，也允许任意有限正迹权。这里保持原十九态的重数与归一，以便保留原势。

## 均分回代与适用范围

在 $P_*$，$D(P_*)=0$ 且 $A_*=\sum_bx_b/r$ 是各汇共用的谱。对固定均分的原多源势，回代逐点精确。令 $\bar x=s^{-1}\sum_bx_b$，则壳项为 $-T\lambda^2\log Z(\bar x/T)$，其中 $T=r/s=29/21$。同步源时 $\bar x=x_b$，这就是原单源壳势。异源时它取平均谱的单壳迹。对独立源按其各自的谱算单源壳势，再平均，给出另一个表达式。凸性给出

$$
 -T\lambda^2\log Z(\bar x/T)
 \ \ge\ -\frac{T\lambda^2}{s}\sum_b\log Z(x_b/T).
$$

正迹权使 $\log Z$ 沿每个非标量方向严格凸。等号要求各源谱相差常数向量。在三个方向能量和为零的十九态模型中，等号就是各源谱相同。原 84 边网络在异源时可给各汇不同谱，本结果的均分用 609 条自由边，复现的对象是固定全均分势。原两个最优符号的振幅相同，固定半径在所证闭带内且原单源连续相位极小位于该带时，带标记的 $2^{21}$ 个联合极小仍取到逐源下界。公开连续相位角盒 $6.790266$–$6.790273$ 纳周在参考半径处位于该带内。闭带以外的联合变分及径向全局比较需要另证。[原两符号极小与幅度][independent] · [固定模型角盒][fixed]

## 有限微观配分

令 $N\ge1$ 为整数。每个源有 $N$ 个有标号的独立路由，每个标号等概率选择 $r$ 个汇之一。矩阵 $P$ 是选择频率。给每个汇 $N$ 份互不相互作用的壳，每份以其同一列汇总谱 $A_a(P)$ 入指数。条件于路由的壳配分为 $e^{NL(P)}$。对路由取平均，归一的微观配分与每源、每份自由能为

$$
 \mathcal Z_N=\mathbb E_{\mathrm{route}}\,e^{NL(P)},\qquad
 F_N=-\frac{\lambda^2}{sN}\log\mathcal Z_N,\qquad
 F_*=-\frac{\lambda^2}{s}L(P_*).
$$

总计数的归一分母是 $r^{sN}19^{rN}$。$F_N$ 把所有标号和壳一起作配分求和。先给路由条件下的自由能取均值会得到另一个结果。原每源物质势在该制备定义下作为与路由无关的项加回。

对每种类型，均匀独立标号给它的概率至多为 $e^{-ND(P)}$。这是因为换用各行自己的类型分布抽样时，同型标号上的似然比恒为 $e^{-ND(P)}$，而更换后该类型的概率至多为一。每行 $r$ 个计数非负且和为 $N$，所以总类型数为 $K_N=\binom{N+r-1}{r-1}^{s}$。由 $J(P)\ge J(P_*)=-L(P_*)$ 得 $\mathcal Z_N\le K_Ne^{NL(P_*)}$。反向界可直接使用凸性。对任意 $P$，列谱平均恒为 $A_*$，故 $L(P)\ge L(P_*)$，逐个标号取平均可得 $\mathcal Z_N\ge e^{NL(P_*)}$。两边合并为

$$
 0\le F_*-F_N
 \le \frac{\lambda^2}{N}\log\binom{N+r-1}{r-1}
 \le \frac{\lambda^2(r-1)}{N}\log(N+1).
$$

这里覆盖所有 $N$，包括无法恰好均分的 $N$。当 $r\ge2$ 且某一源谱有非标量分量，改变该源一个标号的去向，会在两列间产生非标量差。该标号改变前后至少有一个路由不能取列 Jensen 等号。两种微观路由都有正概率，所以此时 $F_N<F_*$。有限能量误差为一致的值误差。有限 $N$ 的极小位置和 Hessian 要求额外的间隙或导数控制。

## 物理与算术输入

温标和路由制备只决定指定统计扇区。沿用原五座 Dirac 塔、两档 168 个周期复标量分量、零 VEV、自旋 $0011$ 及指定整周平坦壁或已证范围内的固定平滑联络时，物质背景按每源记账，参考半径和共同能标分别沿用原设定。若将汇、复本或多个物质背景解释为实际传播自由度，需要确认它们的表示、质量重数、规范阈值、动能及引力归一，并重新核对共享场的流。八维局域制备、主联络对系数一相对熵与统计温标的选择、径向全局比较仍需推导。[原模型与匹配条件][fixed] · [普通归一迹的维数与局域接线条件][sparse]

《OMEGA MATH》引用的冻结经典 RH 将非平凡零点定位在临界线上。此处的谱宽证明只用 $|z_{b,p}|=1$，代入 $z_{b,p}=p^{i\gamma}$ 可取原实际临界线零点的相位。两素数同时精确取等的排除与给定高度的有限闭窗证书来自原差钟计算。固定正宽邻域的密度另依赖混合频率分离、Landau 估计和 Weyl 判据。联合实际编号在共同背景下的选择与离散真空判据仍需独立结论。[OMEGA MATH][omega] · [冻结 RH][rh] · [两素数排除及密度][phase] · [有限闭窗证书][prefix]

## 复算

在同目录或 ZIP 的解包根目录运行 Python 3，以标准库分数重算 Machin 与指数余项界，并穷举两个异谱源的有标号分配。

~~~sh
python3 -B ch39-free-source-routing.py
~~~

小模型保留十九态迹重数。选 $x_{bj}=-24\log u_{bj}$，其中 $u_{bj}$ 是代码中两组正有理数。对 $r=2,3$ 和相应的 $N=2,3,4$，路由与均分的指数都变成有理数的整数幂。五组分别穷举 16、64、256、81、729 个标号路由。脚本逐类型对照多项式计数和逐路由归一配分，确认 $e^{-NJ(P)}$ 的严格比较、有限误差的符号和上界、可达及不可达均分两类取样，并计算去掉熵后集中输运的严格降能。全谱宽判据和有限 $N$ 的一致界来自书面证明。[有理复算程序][replay] · [下载包][zip]

[word]: https://github.com/the-omega-institute/trureturing-experiments/blob/717c4132b0409a9e05c809bc839a7bf48db07de0/experiments/ch39-omega-research/replay/ch39-berend-c3-orbit-word-gibbs.md
[independent]: https://github.com/the-omega-institute/trureturing-experiments/blob/ffda6149757cf1a501eb725e8e0cb18a1c7b874c/experiments/ch39-omega-research/replay/ch39-independent-source-word-gibbs.md
[sparse]: ch39-sparse-orbit-replica-trace.md
[fixed]: https://github.com/the-omega-institute/trureturing-experiments/blob/a62b179eb5f4785ec5281399e74491355e9fdb67/experiments/ch39-omega-research/replay/ch39-c3-neutral-magnetic-radion.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[phase]: https://github.com/the-omega-institute/trureturing-experiments/blob/76c281533f4ec7a846c6ea4cba7451985165ab1f/experiments/ch39-omega-research/replay/ch39-c3-actual-zero-prime-phase-exclusion.md
[prefix]: ch39-signed-wilson-zero-prefix.md
[replay]: ch39-free-source-routing.py
[zip]: ../ch39-omega-math-replay.zip
