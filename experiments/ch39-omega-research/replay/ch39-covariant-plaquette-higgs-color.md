# 两个基本方环在联合相位盒中选出一个纯希格斯基态

在第 12207 枚附近的两个半宽 $0.001$ 弧度的联合相位盒内，给定原五链背景和按顺序编号的第一、第二晶格方向，两个有向基本方环即可选出一条希格斯色线。将这一选择压缩到全格希格斯最低空间，得到一份迹一、秩一的相干制备。它在同一规范轨道上协变。[符号恒等式及全格区间核验](ch39-covariant-plaquette-higgs-color.py) · [两个联合盒的定义](ch39-joint-gauge-yukawa-rh-density.md)

**方环与符号。** 从同一格点 $x$ 分别沿 $(+1,+2,-1,-2)$ 和 $(-1,-2,+1,+2)$ 两条闭路行走。二者在有向 $1$–$2$ 平面中有相同绕向，经过两个不同的基本面。在均匀表示中它们为 $W_{++}=UVU^\dagger V^\dagger$ 与 $W_{--}=U^\dagger V^\dagger UV$。在一般表示中每一步都取其起点处的输运，反向步取相邻正向链的伴随。两条闭路均可收缩；跨边界的步按原周期格识别。定义
$$
 T(x)=\frac{W_{++}(x)-W_{++}^\dagger(x)+W_{--}(x)-W_{--}^\dagger(x)}{4i}.
$$

写 $U=\cos\alpha+i\sin\alpha\,n\cdot\sigma$，$V=\cos\beta+i\sin\beta\,m\cdot\sigma$，其中 $n=(1,0,0)$、$m=(\kappa,s,0)$、$\kappa=\sqrt{8741547/12563572}$、$s=\sqrt{1-\kappa^2}$。记 $d=\cos\alpha\cos\beta-\kappa\sin\alpha\sin\beta$、$q=\sin\alpha\sin\beta\,(n\times m)$。由 Pauli 乘法，$UV$ 与 $VU$ 的四元数分别为 $(d,p-q),(d,p+q)$，$p$ 落在两轴平面。$W_{++}=(UV)(VU)^\dagger$ 的向量部为 $-2dq+2p\times q$。同时反转两角时 $p$ 反号、$q$ 保持，给出 $W_{--}$ 的向量部。取平均便有严格恒等式
$$
 T=-2d\,\sin\alpha\sin\beta\,s\,\sigma_z .
$$
脚本以符号矩阵直接展开两侧并验证所有系数相等。区间计算在两个完整方盒上都给出 $0.0066037<-2d\sin\alpha\sin\beta\,s<0.0069713$，故在这个表示中 $\mathbf1_{(0,\infty)}(T)=e_1e_1^\dagger$。晶格方向的次序与环的绕向是制备协议的一部分；同时反转两环绕向会交换两条色线。

**全局纯态。** 令 $P_H$ 为同一组链给出的全格希格斯最低谱投影，$Q=\bigoplus_x\mathbf1_{(0,\infty)}(T(x))$。逐盒穷举 $14281$ 个反号动量代表，唯一最低动量为 $k=0$，与竞争动量的得分间隔超过 $0.12508$。该动量的希格斯色块为标量、色秩为二。设 $v(x)=13^{-2}$ 为 $13^4$ 格上的归一常数模，在均匀表示中
$$
 P_H=|v\rangle\langle v|\otimes I_2,\qquad
 P_HQP_H=|v\otimes e_1\rangle\langle v\otimes e_1|.
$$
压缩结果的迹和秩均为一，格点 $x,y$ 间的矩阵元为 $e_1e_1^\dagger/13^4$，保留了全格相干性。方环选择是局域的，投影到最低空间这一步使用全格信息。

任意周期局域规范换标 $g_x\in SU(2)$ 把每个基点环变为 $g_xW(x)g_x^\dagger$。取 $G=\bigoplus_xg_x$，则 $Q$ 与 $P_H$ 都按 $X\mapsto GXG^\dagger$ 变换。制备纯态在新表示中的核为 $g_xe_1e_1^\dagger g_y^\dagger/13^4$，其与同一背景上协变观测的迹配对保持不变。对 $SU(2)$ 联络的复共轭，$T[W^*]=-T[W]^*$；这是同一构造在共轭表示中的变换律。对固定背景的共轭希格斯通道 $\widetilde H=i\sigma_y H^*$ 使用互补色线。

**同一纯态的原汤川强度。** 原读数对平坦右手单态的两个自旋求和。原公式中的 $1/d_H$ 只用于将整片希格斯基态按秩均匀混合。本处 $d_H=2$，均匀制备是 $\rho=I_2/2$。改取任意 $\rho\ge0$、$\operatorname{tr}\rho=1$ 的零动量希格斯色密度时，每站凝聚模方仍为 $m$，强度为 $J_\rho=m\,\operatorname{tr}[P(I_2\otimes\rho)]$，其中 $P$ 是零动量处的完整最低左余域谱投影。[原自旋求和与制备归一](后续十六枚零点的零动量单态汤川强度预注册.md)

令 $j=i\sigma_y$，$K$ 为复共轭。每个 $SU(2)$ 色链以及原 Wilson 跳跃的自旋块都是 $I,i\sigma_x,i\sigma_y,i\sigma_z$ 的实线性组合，各自受 $jK$ 固定。零动量处所有 Fourier 因子为一，于是正手征左平方块 $L(0)$、其完整最低投影 $P$ 及任意实谱函数 $F(L(0))$ 都受 $(j\otimes j)K$ 固定。对自旋取偏迹，$R=\operatorname{tr}_{\rm spin}P$ 满足 $j\overline Rj^\dagger=R$。由于 $jK$ 将三个 Pauli 矩阵都变号，厄米矩阵 $R$ 的三个 Pauli 系数全为零。取总迹给出
$$
 R=\frac{\operatorname{rank}P}{2}I_2,\qquad
 J_\rho=\frac{m\,\operatorname{rank}P}{2}\ge\frac m2>0.49196.
$$
全格证书在两个整盒中分别确认费米最低动量为零、$P$ 非空、$m/2>0.49196$。因此同一背景上，方环选出的纯态、其互补纯态与均匀制备给出完全相同的自旋求和强度。公式也涵盖最低本征值简并的情形。[零动量左余域与 Wilson 对称性](ch39-selected-overlap-dirac-singular-gap.py)

**反转环向与三档平台谱。** 令 $V_a\chi=\chi\otimes e_a$。对任意受上述反幺正对称固定的厄米算子 $A$，$B_a=V_a^\dagger A V_a$ 满足 $B_2=j\overline{B_1}j^\dagger$。因此反转环向会交换制备的纯色投影，两个自旋压缩却等谱。这个关系同时适用于最低投影 $A=P$ 和零动量平台读出 $A=F(L(0))$。取已认证的 $F(x)=1+\max(1-64x,0)$ 时，零动量的两个归一平方强度分别落入 $(1.73311,1.80435)$、$(1.89199,1.93531)$；其余所有动量均处在标量平台，贡献强度 $1$ 共 $57120$ 重。同一份方环纯态遂兼有原 $J$ 的下界和平台的三档谱，两种环向均给出重数 $(57120,1,1)$。[平台三档及全谱区间](ch39-plateau-left-three-levels.md)

此构造给出固定背景上的制备规则。周期格、两个相位盒和它们的规范轨道保证了上述秩一结论。联合规范–希格斯动力学是否自行选出这个纯态，是另一个变分问题。

在固定链背景上，对原五链希格斯作用加入非负方环耦合，还能分类其全部经典极小场与横向色隙。[同一方环的变分选态](ch39-variational-plaquette-higgs-minima.md)
