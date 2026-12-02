# 中性短磁线的动态半角色与严格质量隙

固定原五步四环面的平坦形状、标记和自旋，另考虑一条通量为 $k e^{12}$（$k\in\mathbb Z\setminus\{0\}$）、对标准模型完全中性的复费米磁线。允许其零平面的总角色 $a\in\mathbb T^2$（平坦和乐加自旋角色）独立变化。在无额外体质量的一圈自由 Dirac 行列式中，**任意非零磁度数均有唯一核面真空 $a_*=(1/2,1/2)$ 模整数**，其两角 Hessian 严格正，最低费米质量平方恰为 $M_{\rm KK}^2/2$，每个内手征有 $2|k|$ 份最低态。这里的独立性要求不能把该角同时当作带 SM 超荷的原五塔的和乐。以下是模型内书面推导与纯整数有理复算。[谱和尺度源][radion] · [复算程序](ch39-neutral-short-line-half-character.py)

## 1. 有限相对势

沿源文约定取 $M=M_{\rm KK}=1/R$，归一化平方谱为 $P=D_{\rm int}^2/(4\pi^2)$。核格 Gram 矩阵和短磁步长为

$$
H=\frac15\begin{pmatrix}4&-1\\-1&4\end{pmatrix},
\quad H^{-1}=\frac13\begin{pmatrix}4&1\\1&4\end{pmatrix},
\quad \kappa_{\rm mag}=\frac{\sqrt3}{2\pi}.
$$

磁商的度数绝对值为 $|k|$，每内手征的完整热迹为 $|k|\Theta_{H,a}(t)\coth(|k|\kappa_{\rm mag}t)$，其中 $\Theta_{H,a}(t)=\sum_{n\in\mathbb Z^2}e^{-tH^{-1}[n+a]}$。在正谱上两个手征由内 Dirac 算子酉配对。相减时保留完整热迹，即使整数角处有零模。在相同固定曲率上局部反项与平坦角色无关，Poisson 零频相消。单个中性分量的乘积标架势差为 $M^4[W(a)-W(a_0)]$，其中

$$
\begin{aligned}
W(a)&=\sum_{m\in\mathbb Z^2\setminus\{0\}}C_m\cos(2\pi m\cdot a),\\
C_m&=\frac{|k|\sqrt{\det H}}{8\pi L_m^3}
\int_0^\infty v^2 e^{-v}\coth\!\left(\frac{|k|\kappa_{\rm mag}L_m}{v}\right)dv,
\qquad L_m=\pi^2 H[m].
\end{aligned}
$$

这里求和含正负绕行。系数来自 $1/(8\pi^2)\int_0^\infty t^{-3}K_+(t)dt$ 的非零绕行部分，代入 Poisson 之前的单内手征迹和换元 $v=L_m/t$ 即得。$C_m>0$。由 $1<\coth x\le1+1/x$，积分介于 $2$ 和 $2+6/(|k|\kappa_{\rm mag}L_m)$，故角势及其至二阶导数的 Fourier 级数绝对一致收敛。对 $L_m\ge L_{10}=4\pi^2/5$，$\coth$ 严格递减给出

$$
\frac{C_m}{C_{10}}\le
\left(\frac{4}{4m_1^2+4m_2^2-2m_1m_2}\right)^3.
$$

## 2. 全核面的严格下界

写 $a=a_*+\delta$，$u=1-\cos(2\pi\delta_1)$、$v=1-\cos(2\pi\delta_2)$。奇 $m_1+m_2$ 项给 $C_m[1-\cos(2\pi m\cdot\delta)]\ge0$，四个单位轴贡献 $2C_{10}(u+v)$。偶项的绝对损失满足

$$
1-\cos(2\pi m\cdot\delta)
\le(m_1^2+|m_1m_2|)u+(m_2^2+|m_1m_2|)v.
$$

这是由 $|\sin(m_1x+m_2y)|\le |m_1|\,|\sin x|+|m_2|\,|\sin y|$ 和 $2ab\le a^2+b^2$ 得出的，对整数 $m_i$ 及任意实角成立。交换两坐标保持 $H[m]$。定义

$$
\mathcal R=\sum_{\substack{m\ne0\\m_1+m_2\ {\rm even}}}
\frac{(m_1^2+|m_1m_2|)C_m}{2C_{10}}.
$$

则

$$
W(a)-W(a_*)\ge2C_{10}(1-\mathcal R)(u+v).
$$

给定偶非零绕行，$D=4m_1^2+4m_2^2-2m_1m_2\ge3(m_1^2+m_2^2)\ge6$。用上一节的系数比界，在 $\max(|m_1|,|m_2|)\le J=20$ 精确枚举。盒外每个壳 $r>J$ 恰有 $4r$ 个偶点（每边 $r+1$ 点，四个角各重复一次），且 $D\ge15r^2/4$，由对较小坐标配方得出。单点权上界为 $(16/15)^3r^{-4}$。故尾界为

$$
4(16/15)^3\sum_{r>J}r^{-3}<\frac{2(16/15)^3}{J^2}.
$$

有限和小于 $0.920055863397$，盒外小于 $0.006068148149$，合计 $\mathcal R<0.926125$。这是对所有 $k\ne0$ 的一致证书。由 $u+v=0$ 当且仅当 $a=a_*$，得唯一全局极小。二阶展开又给出按周为单位的角坐标下

$$
\nabla_a^2 W(a_*)\succeq 8\pi^2 C_{10}(1-\mathcal R)I_2.
$$

$C_{10}>|k|125\sqrt{3/5}/(256\pi^7)>0.000124|k|$（后二者由 $\sqrt{3/5}>774/1000$、$\pi<22/7$ 核对），因此可逐项复算以下严格数值。

- $W(1/2,0)-W(a_*)>0.00003664|k|$。交换坐标仍成立。
- $W(0,0)-W(a_*)=2\sum_{m_1+m_2\,\text{odd}}C_m>0.000992|k|$，只用四个单位轴。
- $\lambda_{\min}(\nabla_a^2W(a_*))>0.0006595|k|$，用 $\pi>3$。

数值是每个中性复 Dirac 塔除去 $M^4$ 的势差及角曲率。正定 Wilson 动能会把 Hessian 转为两个严格正的规范化质量平方。具体标量质量值还需动能归一化。

## 3. 最低谱及矢量型配对

在 $a_*$，每手征的谱为

$$
\lambda_{n,j}=H^{-1}[n+a_*]+2|k|\kappa_{\rm mag}j,
\quad n\in\mathbb Z^2,\quad j\in\mathbb Z_{\ge0}.
$$

$j=0$ 的磁简并为 $|k|$，$j>0$ 的为 $2|k|$。因为 $H^{-1}\succeq I$，只有四对坐标均为 $\pm1/2$ 的动量需要检查才能找出最低值，其余动量的欧氏平方至少 $5/2$。符号相反的两对给 $1/2$，同号给 $5/6$。磁激发严格抬升平方谱，所以最低物理质量平方为 $M^2/2$，每手征恰有 $2|k|$ 个最低本征态。由于没有零模，正谱对应矢量型四维复 Dirac 配对，最低质量处恰有 $2|k|$ 个这样的中性配对，总内自旋最低态数为 $4|k|$。

固定自旋时，真空的实际扭转为 $a_*-$ 自旋在核格上的限制。若扭转采用自旋 $0011$ 且核格标记为第三、四坐标圈，其核角色已是半/半，独立中性线的最优附加核扭转就是零。若该线还包含其他固定平坦角色，也要在求出附加扭转时扣除。该机制消除了独立中性辅助线的核角输入。

## 4. 径向方程、六阶扭转和其余两角

固定无量纲磁通、形状和共同八维引力动能时，非零绕行势在乘积标架为 $M^4W(a)$，在固定四维 Planck 系数的 Einstein 标架为 $M_0^{-8}M^{12}W(a)$。用 [原全圆径向证书][radial] 的记号 $V_p=\kappa M^p F$（$p=4$ 或 $12$），加入这一项使 $D_p=(\kappa M^p)^{-1}\partial_{\log M}V_p$ 增加常数 $pW(a)$。因此 $\partial_{\log M}D_p$ 的纯非零绕行符号检验不变，驻点方程的常数会移动。在 $a_*$，$\partial_{\log M}\partial_aV_p=p\kappa M^p\partial_aW=0$。即使先消去角变量，极小角色仍与尺度无关，径角混合块为零。整个径向驻点及真空能仍须满足其余项的实际方程。

Poisson 零频决定局部 $t^2$ 系数。中性短线该系数为 $-|k|^4/(40\sqrt5\pi^2)$ 每内手征，于是乘积标架的 $M^4\log(M^2/\mu_R^2)$ 系数为 $|k|^4/(320\sqrt5\pi^4)$。移动已存在这条线的平坦角色不会改变此系数。若实际新增中性塔，需把该系数和有限局部曲率耦合都计入原径向方程。全圆径向排除只针对原证书的非零绕行势。完整作用中的对数斜率、有限曲率匹配和引力方程仍各自输入。[局部热系数与框架][radion]

原扩展模型的六阶平坦扭转 $\kappa_6=(1/6)e^3+(1/3)e^4$ 是带荷短线共同的固定微观选择，用于使两个轻 $L$ 塔在特定原双钟处共振。若改令该角色变化，原共振计算只能作为条件比较，其动力学必须重新检验。本文中性线的半角选择不能直接代入带荷线，或在共享味联络、行列式约束、真实场相互作用下自动推出相同的极小。若候选条件要求中性线和带荷线耦合，需先确定允许变分的约束和完整势。[原六阶扭转][extension]

磁平面上的另外两个连续平坦角色不出现在此热迹。恒定磁场的平移可在覆盖空间配合线丛识别把磁平面和乐转移，保持 Landau 谱。固定空间标记及原味场时，改变这些相对角可以改写原 Wilson 读数，通常只有整数周期的普通线丛规范变换直接识别角。把整个背景一起平移若是完整作用的对称性，并对该对称性取商，则可以有额外的冗余。独立一圈中性行列式给出的 Hessian 在这两个磁方向为零。故这里严格稳定的是核面两角。全系统的对称商、磁角相对势、形状动能、规范耦合及引力方程仍需要各自证据。

## 5. 算术与原统一问题

原两枚实际零点 $1665780304$、$2852211511$ 的有限同尺度两圈比较在各自的固定输入下给出全顶带极差严格小于 $0.0001421$、$0.0001090$，并有正的一圈相对势代价。中性磁线若与 SM 和原双钟独立，不贡献其直接规范阈值。在同一独立中性线真空基线上，比较两点的相对角势时其贡献相消。选择这一辅助角色不等于选定其中任何编号。OMEGA 数学引用的冻结 RH 声明提供全体零点的临界线结论。有限编号、稳定时钟、规范流和本次角势证书各自有独立的书面推导与复算。精确共同交汇、原六阶扭转的力学起源、完整真空选择、观测尺度及原四个无拟合问题仍开放。[实际零点复算][zeros] · [OMEGA 数学][omega] · [冻结 RH][rh]

## 复算

在本目录或公开复算 ZIP 的解包根目录，用 Python 3 标准库运行。

~~~sh
python3 -B ch39-neutral-short-line-half-character.py
python3 -B -O ch39-neutral-short-line-half-character.py
~~~

[radion]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-rank-five-radion-scale-anomaly.md
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c3795/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[extension]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md
[zeros]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
