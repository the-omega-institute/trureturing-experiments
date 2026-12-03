# 十九点球壳的配对物质一圈作用

两个电荷为 $+q,-q$ 的复标量与一个矢量型 Dirac 场共用一个有限壳质量谱时，平直真空项在每个正固有时节点精确为零。最小曲率耦合保留正的 Einstein 系数和正的 $U(1)$ 动能。该结论是指定四维连续模型中的书面推导。第 1、35、36 枚实际 ζ 零点的热迹及系数有 Arb 区间复算。联络、引力背景和物质配对均为模型输入。[第 39 章原四问][book] · [先前的正 Dirac 谱作用下界](ch39-mass-resummed-positive-vacuum-bound.md)

## 共同作用和质量算子

在无边界四维欧氏自旋流形上，取球面 $R>0$，$F=dA$ 为实二形式，荷 $q$ 的联络为 $\nabla+iqA$。采用正的标量动能与标准 Dirac 动能。Dirac 的左右手有相同荷 $q$，用全左手记法即荷 $+q,-q$ 的两 Weyl 场，因此局部 $U(1)^3$ 和混合重力反常相消。两复标量可来自相反荷的两手征超场，质量双线性写成 $\Phi_-^{\mathsf T}m\Phi_+$。在平直处，两标量的正质量平方分别是 $m^\dagger m$ 与 $(mm^\dagger)^{\mathsf T}$，Dirac 的两 Weyl 场以同一 $m$ 配对。取 $m=\mu\sqrt{H}$ 为正 Hermitian 矩阵，$\mu>0$，故正荷块为 $Q=\mu^2H$，负荷块为 $\overline Q$，即同一质量算子在对偶空间的表示。两标量分别加 $\xi_\pm R|\phi_\pm|^2$。背景 $A$ 在整个壳空间上以同一标量荷作用，$Q$ 在每个外部时空背景上协变常数。用正质量的矢量型 Dirac 行列式，偶部由 $D_A^2+Q$ 得出。这里 $D_A=i\gamma^\mu\nabla_\mu$ 自伴，反 Hermitian 的 $-iD_A$ 与 $\gamma_5$ 反对易，非零谱按 $\pm i\lambda$ 配对，正质量也使零模的行列式因子为正。

$H$ 可取单位边接地壳 $B$ 或其原弧双钟的接地磁 Laplacian $H_q(\gamma)$。球壳为平方半径 867 的 19 个非负整数点，平方弦长 $d\le804$ 的两点连边。沿原固定顶点次序取 Berry 边相位 $g_{ij}$，其中 $d=200$ 带原符号。两个弧差是 $a=\theta_{724}-\theta_{244}$ 与 $b=\theta_{804}-\theta_{244}$，$\theta_d=\arccos(1-d/1734)$。开钟的原边相位为 $g_{ij}\exp(i\gamma(a\mathbf1_{d=724}+b\mathbf1_{d=804}))$，反向取共轭，磁荷 $q$ 取整数次幂。对角保留全图度数，再删去极点 $(17,17,17)$。极点连向全部其余 18 站，所以接地后二次型是 $\sum_i|v_i|^2$ 加上每条内部边的非负平方，且由最大行和得 $I\le H_q(\gamma)\le35I$。该界对所有真实 $\gamma$ 及所有重数成立，也包含相位重合。$H_{-q}=\overline{H_q}$。复算取 $q=1$，外部探测联络不改变所给的壳时钟。此模型将壳背景视为外部坐标常数，变动的内外混合联络需要另算。[原弧相位与十九点图](https://github.com/the-omega-institute/trureturing-experiments/blob/61d10356c3118f3a00b424820966a8db36e51853/experiments/ch39-omega-research/replay/ch39-shell-clock-holonomy.py)

取共同无量纲权 $d\omega(u)$，为任意非零有限正权的有限节点 $u>0$。例如 $d\omega=du/u$ 乘相同调节函数时，可将其换成给定有限积分权，以下先用有限节点。采用 $\Gamma=-\log Z$ 并用 $\log \lambda=-\int_0^\infty e^{-u\lambda}du/u$ 的热核表示（相同的归一常数约定），一圈作用的带号热迹为

$$
 \Gamma_\omega=\int\left[-\operatorname{Tr}e^{-uP_+}-\operatorname{Tr}e^{-uP_-}
                +\tfrac12\operatorname{Tr}e^{-uP_D}\right]d\omega(u).
$$

其中 $P_\pm=\nabla_\pm^*\nabla_\pm+\xi_\pm R+Q_\pm$，$P_D=D_A^2+Q$。实标量、复标量、Dirac 与 Majorana 的权依次为 $-1/2,-1,+1/2,+1/4$，Dirac 与 Majorana 的表中旋量迹均按四复分量取。实标量行用实表示的复化计迹。Majorana 的 Pfaffian 振幅比 Dirac 少一半，要求实表示。非零 $U(1)$ 荷需结合成实二维旋转表示，不能对单个非零荷复线直接取 Majorana。两份同一实表示的实标量与一份 Majorana 平衡，按该实表示的复化维数计其系数为下述 Dirac 配对的一半。对于平直 $\mathbb R^4$ 的真空，每个动量、每个共同质量的权是 $-1-1+4/2=0$。同样适用于周期自旋、平凡联络的平四环面。热或扭转边界条件须匹配标量与旋量的平直外谱。[Vassilevich，式 (1.16)–(1.18) 与 (3.41)][heat]

## 算子系数与物理符号

取 $P=-(\nabla^\mu\nabla_\mu+E)+Q$，$\Omega_{\mu\nu}=[\nabla_\mu,\nabla_\nu]$。质量保持精确，每块的局域系数共同乘 $(4\pi u)^{-2}h(u)$，其中 $h(u)=\operatorname{tr}e^{-uQ}$。下表剥去该因子，依次读取 $1,u,u^2$ 的系数。设 $F^2=F_{\mu\nu}F^{\mu\nu}$，$\Delta=\nabla^\mu\nabla_\mu$，以及

$$
 T=5R^2-2\lVert\mathrm{Ric}\rVert^2+2\lVert\mathrm{Riem}\rVert^2+12\Delta R .
$$

| 未加权算子迹 | $a_0$ | $a_2$ | $a_4$ |
| --- | ---: | --- | --- |
| 每一标量分量 | 1 | $(1/6-\xi)R$ | $[T+(-60\xi+180\xi^2)R^2-60\xi\Delta R]/360-q^2F^2/12$ |
| 每一四分量 Dirac 块 | 4 | $-R/3$ | $(5R^2-8\lVert\mathrm{Ric}\rVert^2-7\lVert\mathrm{Riem}\rVert^2-12\Delta R)/360+2q^2F^2/3$ |

Vassilevich 的 $a_2$ 为 $\operatorname{tr}(R/6+E)$，$a_4$ 中含 $\operatorname{tr}(T+60RE+180E^2+60\Delta E+30\Omega_{\mu\nu}\Omega^{\mu\nu})/360$。标量 $E=-\xi R$，$\Omega=iqF$。Dirac 的 $E=-R/4+iq[\gamma^\mu,\gamma^\nu]F_{\mu\nu}/4$。从 $\{\gamma^\mu,\gamma^\nu\}=2g^{\mu\nu}$ 得 Clifford 曲率项一次迹为零，平方迹为 $2q^2F^2$。自旋联络的 $\operatorname{tr}\Omega_{\rm spin}^2=-\lVert\mathrm{Riem}\rVert^2/2$，与外联络的交叉迹为零。规范项是 $2q^2F^2/2-4q^2F^2/12$。反向荷给同一 $q^2F^2$。也可用平直常磁场独立读规范项。单磁平面的 Landau 简并度 $|qB|/(2\pi)$、能级 $(2n+1)|qB|$ 给标量因子 $x/\sinh x$，其中 $x=u|qB|$。两个自旋本征值各二重给 Dirac 的额外因子 $4\cosh x$。因此带号和为 $2x\tanh(x/2)=x^2+O(x^4)$，与 $F^2=2B^2$ 的表中加权和一致。[Vassilevich，式 (3.27) 与 (4.26)–(4.28)][heat]

写 $I_j=\int u^{-j}h(u)d\omega(u)$，$\kappa=1/2-\xi_+-\xi_-$，按欧氏作用 $V-KR+F^2/(4g_{\rm ind}^2)$ 读取

$$
 V=0,\qquad K=\frac{\kappa I_1}{16\pi^2},\qquad g_{\rm ind}^{-2}=\frac{2q^2 I_0}{16\pi^2}.
$$

有限节点下可在 $g\mapsto L^2g$ 保持 $A,Q,\omega$ 固定，用外部热时 $u/L^2$ 提取系数。Einstein 项按 $L^2$ 缩放，$F^2$ 与二次曲率积分为 $L^0$，下阶余项为 $O(L^{-2})$。平直真空的消零本身是全指数恒等式。正 $K$ 的充要条件为 $\xi_++\xi_-<1/2$。两标量最小耦合时 $\kappa=1/2$，两者共形耦合时 $\kappa=1/6$。选择最小耦合作为复算实例。壳质量与热律在这些模型中不依赖观测目标。曲率平方项一般保留，例如最小耦合时带号的积分密度（去掉 $I_0/(16\pi^2)$）为 $-\big(R^2+\lVert\mathrm{Riem}\rVert^2\big)/48+q^2F^2/2$。正连续动能、正常统计和正质量给通常的自由物质内容。该有限热积分不能单独证明带重力的理论幺正性。使用高斯积分时假设两个标量算子为正。固定壳质量和光滑闭背景时，充分增大 $L$ 即可保证此条件。曲背景上的 $\xi_\pm$、调节权、功能积分测度及全阶配对的保护机制仍须由物理模型给定。

## 原正体积项与小非零目标

如果这份行列式是唯一体积来源，则该一圈阶的平直 $V=0$ 且 $G=(16\pi K)^{-1}>0$。若原有 $C\operatorname{Tr}$ 的正谱作用也进入同一作用，配对物质贡献的平直系数仍为零，原有正体积系数完整保留。在同一归一化节点权 $\int d\omega=1$ 与同一质量谱的例子中，

$$
 V_{\rm tot}=\frac{4CI_2}{16\pi^2},\qquad K_{\rm tot}=\frac{(C/3+\kappa)I_1}{16\pi^2},\qquad
 \Lambda G=\frac{2\pi C}{(C/3+\kappa)^2}\frac{I_2}{I_1^2}
 \ge\frac{2\pi C}{18(C/3+\kappa)^2}.
$$

这里 $\Lambda=V_{\rm tot}/(2K_{\rm tot})$，并用 $I_2I_0\ge I_1^2$ 和 $I_0\le18$。$C=1,\kappa=1/2$ 给 $4\pi/25$ 的下确界，固定有限正质量与正节点时为严格下界，单节点趋向 $u=0$ 可逼近。异于此假设的原有体积项、引力或光场测度、希格斯势、未配对场和高圈项需计入总作用。物理截止或重整化条件与压低残余真空值的机制仍须导出。[正谱下界与既有作用](ch39-mass-resummed-positive-vacuum-bound.md)

可定量区分精确消零与微正目标。仅为灵敏度计算，把两标量的质量平方同增 $\delta\ge0$，Dirac 固定，保持同一有限节点权和最小耦合。此时

$$
 V(\delta)=\frac{2}{16\pi^2}\int u^{-2}h(u)(1-e^{-u\delta})d\omega(u),\qquad
 K(\delta)=\frac1{16\pi^2}\int u^{-1}h(u)(1/6+e^{-u\delta}/3)d\omega(u).
$$

$\delta\downarrow0$ 时 $\Lambda G=2G(0)\delta+O(\delta^2)$，故微小正值在线性阶需要模型独立给出 $G(0)\delta$ 的微小量级。此计算中的 $\delta$ 是外加扰动，原配对作用的预测值是零。

本项给第四问一个有限候选的局部 Newton 项和精确消零。四维洛伦兹连续极限、动力学无质量螺旋度 $\pm2$、绝对 $G$ 与观测正 $\Lambda G$ 仍待从原主联络推导。第一问只得到单个外部 $U(1)$ 的一圈动能，三耦合阈值与希格斯匹配未得。第二问需手征三代，该物质块为矢量型。第三问仍需味谱、混合与重子算符选择律。按同一作用的验收为 **0/4**。[量子几何 §33.9][book] · [Omega 统一原研究目标][omega]

## 复算

在本目录使用 Python 3.12 和 python-flint 0.9.0 运行 `python3 -B ch39-paired-matter-common-heat.py`。程序按全临界带计数确认第 1、35、36 枚正高度，用固定源的球壳数据重建带双钟的接地荷一矩阵。取 $\mu^2/M^2=1/16$、$uM^2=1,2$、共同等权。以矩阵幂迹和逐谱 Taylor 余项给热迹区间，写入两套热系数读数。零点只用于有限见证，逐点恒等对全部实际纵坐标按重数成立，不依赖 RH、零点筛选或对密度的假设。两个热时分别保留 18 个质量模式。各高度的第一节点热迹分别在下列区间内，完整二节点及牛顿、规范系数见证书。[复算源码](ch39-paired-matter-common-heat.py) · [区间证书](ch39-paired-matter-common-heat.json)

| 实际正零点编号 | $h(M^{-2})$ |
| ---: | --- |
| 1 | $[7.857701914298,7.857701914299]$ |
| 35 | $[7.849142603024,7.849142603025]$ |
| 36 | $[7.846167104186,7.846167104187]$ |

[book]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#L585-L593
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/omega-unification/zh/README.md#L13-L19
[heat]: https://doi.org/10.1016/j.physrep.2003.09.002
