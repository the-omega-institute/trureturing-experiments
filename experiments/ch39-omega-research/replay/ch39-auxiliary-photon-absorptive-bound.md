# 辅助磁通径向预算与零模光子的一圈吸收下界

在五步平坦四环面上，取共同辅助 $U(1)$ 的定曲率 $F=2\pi k e^{12}$，$k\in\mathbb Z\setminus\{0\}$。取有限非空的完整八维复 Dirac 场表，场 $i$ 的电荷 $q_i$ 为非零整数，可有重复，且各场无独立体质量。允许任意核面总角色 $a_i$。在规范零模的 Maxwell 归一和最小耦合下，记 $B$ 为这批场的谱对数系数，$E_0$ 为经典 Maxwell 通量能，$R=BM_0^4/E_0$，$K=\max_i|kq_i|$。在参考点 $M=M_0$ 的类时平方动量 $s=4KM_0^2$ 上有

$$
|\operatorname{Im}\Pi_1(s)|\ \ge\
\frac{17g_4^2 k^2\sum_i q_i^4}{216\pi\sqrt6}
=\frac{85\pi}{18}\sqrt{\frac56}\,R > 13R.
$$

如果该谱对数单独提供超过 Maxwell 径向代价的曲率，即 $R>1$，覆盖能量 $2\sqrt K M_0$ 的这一模型中，辅助光子逆传播子的 Maxwell 项与逐项小一圈极化无法同时成立。这里采用 [固定背景参考模型 a62b179e][radion] 的单位和减除约定。[有向复算][replay]

## 磁度数、热系数和经典项

周期一坐标的物理内度量为 $\rho^2G_0$，其中 $\rho=2\pi/M$，$G_0=I-\mathbf 1\mathbf 1^{\mathsf T}/5$。核格由 $e_3,e_4$ 张成，其 Gram 矩阵和倒格度量为

$$
H=\frac15\begin{pmatrix}4&-1\\-1&4\end{pmatrix},
\qquad H^{-1}=\frac13\begin{pmatrix}4&1\\1&4\end{pmatrix}.
$$

记 $d_i=|kq_i|$，$\omega=\sqrt3/(2\pi)$，$h_i(n)=H^{-1}[n+a_i]$。在核平面 Fourier 分解后，每个 $n$ 给出磁二维环面上度数 $kq_i$ 的线丛。把参考度量中的核面与其正交补分开时，斜格黏合在该 Fourier 扇区中只改变磁线的平坦角色。磁平面 Pauli 算子的有利自旋在最低层有 $d_i$ 个独立轨道，另一自旋从第一激发层开始。这个轨道数是二维磁 Dirac 的度数指标绝对值。常曲率下平方和分解排除另一自旋的零态，升降算子给出各正激发的两种磁自旋。通量反号交换有利自旋。核平面自旋有两分量，因此全四维内自旋的 $h_i(n)+2d_i\omega j$ 在 $j=0$ 有 $2d_i$ 个态，在 $j\ge1$ 有 $4d_i$ 个态。物理质量平方是该值乘 $M^2$。[短磁谱和自旋配对][heat] · [任意磁度数][half]

完整八维复 Dirac 的外部旋量是四分量。其 Hilbert 空间为四维外部 Dirac 旋量张量全内自旋空间，故每个全内平方谱态计一个四维 Dirac。也可在 $h_i(n)>0$ 时将两种八维手征各自的内手征配对计一次。整数角色有 $h_i(n)=0$ 时，两个八维手征的零态仍给出相同数目的无质量四维 Dirac。正负内 Dirac 本征值可经外部手征旋转换为正质量，矢量电流在该旋转下不变。

每个内手征的热迹是 $d_i\Theta_{H,a_i}(t)\coth(d_i\omega t)$。Poisson 零频给出 $\pi\sqrt{3/5}/t$。由 $\coth v=v^{-1}+v/3-v^3/45+O(v^5)$，单内手征的 $t^2$ 系数为 $-d_i^4/(40\sqrt5\pi^2)$。全内自旋使它加倍。Mellin 变换给 $\zeta_P(-2)=2[t^2]\operatorname{Tr}e^{-tP}$，其中 $P=D_{\rm int}^2/(4\pi^2)$，去掉零态只改变热迹常数项。每个四维 Dirac 的对数项为 $-m^4\log(m^2/\mu_R^2)/(16\pi^2)$，故

$$
B=\frac{2\sum_i d_i^4}{320\sqrt5\pi^4}.
$$

$G_0^{-1}=I+\mathbf 1\mathbf 1^{\mathsf T}$ 使 $e^{12}$ 的楔平方范数为 $2\cdot2-1^2=3$。因此 $F_{ab}F^{ab}=6(2\pi k)^2/\rho^4$，内体积为 $\rho^4/\sqrt5$。积分 $F_{ab}F^{ab}/(4g_8^2)$ 得 $E_0$。四维外部 Maxwell 系数为内体积乘 $1/g_8^2$，在参考点有

$$
E_0=\frac{6\pi^2 k^2}{\sqrt5g_8^2},\qquad
g_4^2=\frac{\sqrt5\,g_8^2 M_0^4}{(2\pi)^4},\qquad
R=\frac{g_4^2 k^2\sum_i q_i^4}{60\sqrt5\,\pi^2}.
$$

在沿用源模型的 Einstein 路径时，令 $D=\partial_{\log M}$，$P_{\rm rad}=(D-4)(D-12)$。参考点的经典项为 $E_0$，并随 $M^8$ 缩放，谱对数项为 $(M/M_0)^8BM^4\log(M^2/\mu_R^2)$。所以二者的 $P_{\rm rad}$ 贡献是 $16E_0(R-1)$。把其余项记为 $V_{\rm other}$，端点两幂次有限项被 $P_{\rm rad}$ 消去。在 $DV=0$ 处，固定角的径向曲率为

$$
D^2 V=16E_0(R-1)+P_{\rm rad}V_{\rm other}-48V .
$$

若同时处理一组角度或形状变量，且其 Hessian 块 $C$ 正定，令 $w$ 为径向与这些变量的混合块。严格的径向 Schur 补条件是上述右侧大于 $w^{\mathsf T}C^{-1}w$。在平直驻点 $V=0$，其余净径向贡献和混合块都为零时，该条件化为 $R>1$。一般应代入实际的 $P_{\rm rad}V_{\rm other}$ 和混合块。额外正径向曲率可使 $R\le1$ 时仍满足条件，而同幂次额外正 Maxwell 能会缩小预算。[参考模型的平直匹配和 Schur 补][radion]

## 零模光子的类时切口

Abelian 光子的外部零模在内部是常函数，伴随表示对背景通量中性。在参考点取 Maxwell 正则归一，外部矢量电流的顶角为 $g_4q_i\gamma^\mu$ 乘内部恒等。内部基函数的正交性使顶角对 $n$、Landau 层和退化标签对角。两个切口粒子是同一四维 Dirac 模的粒子和反粒子，内部量子数共轭，总内部动量为零。外部零模表示内部 Kaluza–Klein 指标为零，其四维 $p^\mu$ 在真空极化中可任取类时值 $s=p^2>0$，计算的是离壳二点函数。源约定下 Einstein 和 Jordan 标架在 $M_0$ 重合。

对单个质量 $m$、顶角电荷 $e$ 的 Dirac 场，将横向二点函数的无量纲系数记作 $\Pi_1$，树级 Maxwell 横向系数取 1。矢量迹的 Feynman 参数权重为 $8u$，$u=t(1-t)$。乘四维圈积分系数 $1/(16\pi^2)$ 后，类时延拓的非局部项为

$$
-\frac{e^2}{2\pi^2}\int_0^1 u\log\!\bigl(m^2-u(s+i0)\bigr)\,dt
$$

（对数除以实的正质量平方、或在类空动量处作减除，均只增实项）。若 $x=m^2/s<1/4$，令 $v=\sqrt{1-4x}$。虚部来自 $t\in((1-v)/2,(1+v)/2)$，该区间内 $\int u\,dt=v(1+2x)/6$。于是吸收部的绝对值为 $e^2(1+2x)\sqrt{1-4x}/(12\pi)$。阈值处及下方取零。不同质量和场种的切口同号，这是矢量电流谱分解对独立末态求模平方。固定谱、顶角及树级归一时，任何实局部反项在类时轴上均无此不连续部。[同一矢量迹的类空归一][spacelike]

## 对任意角色和磁度数的有限下界

固定 $s=4KM_0^2$，只保留每个场的最低 Landau 层中满足 $|n_j+a_{ij}|\le\sqrt K/2$ 的格点。每个坐标的闭区间长 $\sqrt K$，必含至少 $r=\lfloor\sqrt K\rfloor$ 个整数。$K$ 为正整数，所以 $K\le(r+1)^2-1=r^2+2r\le3r^2$，二维格点数至少为 $K/3$。

$H^{-1}$ 的本征值为 $1,5/3$，故对入选的格点

$$
0\le x=\frac{h_i(n)}{4K}
\le\frac{(5/3)(K/2)}{4K}=\frac5{24}<\frac14.
$$

$f(x)=(1+2x)\sqrt{1-4x}$ 的导数为 $-12x/\sqrt{1-4x}$，故 $f(x)\ge f(5/24)=17/(12\sqrt6)$。每个格点有 $2d_i$ 份四维 Dirac，且 $K\ge d_i$。只加这些同号贡献便得到

$$
|\operatorname{Im}\Pi_1(s)|\ge
\frac{g_4^2}{12\pi}\frac{17}{12\sqrt6}
\sum_i q_i^2\,2d_i\,\frac K3
\ge\frac{17g_4^2}{216\pi\sqrt6}\sum_i q_i^2d_i^2.
$$

该式同时允许有共振零模的角色、带符号的不同整数电荷和任意大的有限磁度数。完成全塔求和只会增加同号吸收部。$K$ 决定取证的外动量，份数通过四次荷矩 $\sum_i q_i^4$ 进入预算及谱下界。

## 独立低能标例与适用范围

取 $N=10000$ 份 $q_i=1$、$k=16$、$g_4^2=8/N$，于是 $K=16$，$R\in(1.54665679,1.54665680)$。改在较低的 $s_*=\sqrt3 k M_0^2/(2\pi)$ 上复算。源扭转 $(1/6,1/3)$ 加 $0011$ 自旋给 $a=(1/3,1/6)$ 或其负元 $(2/3,5/6)$。对第一支，开阈值的 $n$ 依 $h$ 递增为 $(0,0),(-1,0),(0,-1)$，其精确 $h$ 为 $2/9,5/9,8/9$。第二支由 $n\mapsto-n-(1,1)$ 取得同谱。阈值 $s_*/(4M_0^2)\in(1.10265,1.10266)$，盒 $[-1,1]^2$ 外有 $h\ge(7/6)^2$。第一磁激发的质量平方增量是 $2s_*$，所以三格点穷尽这批 Dirac 场的开通道。每格点有 $32$ 份四维 Dirac 每个八维场。从三项同号求和得到

$$
16.86261697 < |\operatorname{Im}\Pi_1(s_*)| < 16.86261699 .
$$

模型内的吸收大于 Maxwell 系数，排除在该能标上把这一圈项当作小修正的逐项展开。一般结论要求模型覆盖所选类时动量及相应的带荷通道，并采用本文的 Maxwell 树级归一、最小矢量顶角和背景谱。较低截断需要另做其能窗内的检验。额外正径向项、实匹配改变树级规范动能的模型、强重整化、大 $N$ 重求和和其他非逐项展开仍是开放情形。例中的扭转是固定输入，动力学化的扭转与形状须各自满足驻点方程。

冻结 RH 给出非平凡零点的临界线位置。它与 Omega Math 所用的有限有理谱判据各有独立的输入。这里的有限证书只覆盖上述整数格点、阈值和一圈模型。要把它用于第 39 章的实际编号选择，仍需零点计数、Hardy $Z$ 变号和联合相位盒；同一主联络导出场表、动力学和统一边界也仍开放。[Omega Math 的证据范围][omega] · [冻结 RH][rh] · [联合相位][prime]

在本目录或完整复算包的解包根目录，使用 Python 3.12 和 python-flint 0.9.0 运行下式。格点用有理数精确运算，超越及开方部分以 192 位 Arb 有向包围。严格阈值检验会拒绝跨界的包围。

~~~sh
python3 -B ch39-auxiliary-photon-absorptive-bound.py
~~~

[radion]: https://github.com/the-omega-institute/trureturing-experiments/blob/a62b179eb5f4785ec5281399e74491355e9fdb67/experiments/ch39-omega-research/replay/ch39-c3-neutral-magnetic-radion.md
[heat]: ch39-rank-five-radion-scale-anomaly.md
[half]: ch39-neutral-short-line-half-character.md
[spacelike]: ch39-spacelike-vacuum-polarization-dirac-thresholds.md
[replay]: ch39-auxiliary-photon-absorptive-bound.py
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[prime]: ch39-two-clocks-prime-phases.md
