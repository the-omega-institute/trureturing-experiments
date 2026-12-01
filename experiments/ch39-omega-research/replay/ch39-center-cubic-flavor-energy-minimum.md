# 原五步 003 通量的中心不变三次幂动能

固定欧氏四环面、原五步度量、定向和线丛联络后，引入独立的动力学场 $g\in SU(3)_F$。响应 $f(g)=(I+2g^3)^*(I+2g^3)$ 对所有味李代数方向给出严格正动能。原通量在六阶点的归一能量为 $60$，这是对 $g$ 的全局最小值。该点同时满足无源 Einstein–Yang–Mills 方程和 $g$ 的驻点方程，并保留原见证的手征 Dirac 核 $(3,0)$。额外的场 $g$ 与响应函数是本模型的输入。书中的实际零点钟与同一主联络选择问题仍开放。[固定五步见证 §5](https://github.com/the-omega-institute/trureturing-experiments/blob/74e4e30da23bff786ff160f495e13a66706b6b98/experiments/ch39-omega-research/replay/ch39-native-five-link-coupled-seven-weight-obstruction.md#5-任意正定-cartan-动能下的原度量反例)

## 1. 原通量与归一化

用 $T^4=\mathbb R^4/\mathbb Z^4$、$e^i=dx_i$、取向 $e^{1234}$，以及 $G=I_4-J_4/5$，其中 $J_4$ 各项为一。沿用固定证书的平行分裂 $L_1\oplus L_2\oplus L_3$、行列式平凡化、平凡 SM 联络，以及两条零指标线的四分之一周平坦修饰 $\eta_1=e^3/4$、$\eta_2=e^1/4$、$\eta_3=-\eta_1-\eta_2$。归一化实通量为

$$
z_1=u=e^{12},\qquad
z_2=v=Su=e^{13}-e^{14}+e^{23}-e^{24}+3e^{34},\qquad
z_3=-u-v,\qquad S=\sqrt5\,\star_G .
$$

固定证书的联络约定是 $\nabla=d-iA$，所以物理曲率为 $F=-2\pi i\,\operatorname{diag}(z_1,z_2,z_3)$。$u,v$ 的楔平方为零且 $\int u\wedge v=3$，故线指标为 $(0,0,3)$。余标架的 Gram 矩阵是 $C=G^{-1}=I_4+J_4$。二形式以递增下标列作坐标时，点范数由 $\bigwedge^2 C$ 给出，即 $|z|_G^2=z_{\mu\nu}z^{\mu\nu}/2$，其中分量收缩求和遍历全部有序对。$|u|^2=2\cdot2-1=3$，$|v|^2=5|u|^2=15$，且 $\langle u,v\rangle_G=0$ 由 $u\wedge u=0$ 得到。因此

$$
M=\operatorname{diag}(|z_1|_G^2,|z_2|_G^2,|z_3|_G^2)
=\operatorname{diag}(3,15,18).
$$

规范作用量取 $c\int_{T^4}\sum_{\mu<\nu}\operatorname{tr}\bigl(f(g)F_{\hat\mu\hat\nu}^* F_{\hat\mu\hat\nu}\bigr)\,dV_G$，帽号表示正交标架，$c>0$ 为统一系数。除去 $c(2\pi)^2$ 后，点能量是 $E(g)=\operatorname{tr}(f(g)M)$。胞体积为 $1/\sqrt5$，所以常值能量的作用量是 $c(2\pi)^2 E(g)/\sqrt5$。若求和遍历全部有序对，则出现共同的二倍因子。[固定应力与二形式 Gram 的复算](ch39-three-family-cartan-native-metric-discriminant.py) · [原通量与平坦修饰的复算](ch39-native-five-link-coupled-seven-weight-obstruction.py)

## 2. 正动能与场方程

令 $h=g^3$，则 $f(g)=5I+2(h+h^*)$，其各本征值为 $5+4\cos t$，其中 $e^{it}$ 是 $h$ 的本征值。故 $I\le f(g)\le 9I$，两个端点可同时达到。中心元 $\zeta I$ 满足 $\zeta^3=1$，所以 $f(\zeta g)=f(g)$。在规范变换 $U$ 下，群值伴随丛中的 $g$ 作 $g\mapsto UgU^{-1}$，$f(g)$ 同样共轭变换。由于 $X$ 和 $X^*$ 也同时共轭，循环迹给出规范不变性。对整个 $\mathfrak{su}(3)_F$ 有

$$
\operatorname{tr}(X^*X)
\le \operatorname{tr}(f(g)X^*X)
\le 9\operatorname{tr}(X^*X).
$$

取 $\omega=e^{i\pi/3}$ 和 $g_0=\operatorname{diag}(\omega^{-2},\omega,\omega)$。过渡函数保持三线分裂，所以 $g_0$ 定义了全局的平行截面。其行列式为一，$g_0^3=\operatorname{diag}(1,-1,-1)$，$f(g_0)=\operatorname{diag}(9,1,1)$。在固定证书的 Cartan 坐标 $x_1,x_2,-x_1-x_2$ 中，三线权重 $w_i$ 给出矩阵

$$
K=\begin{pmatrix} w_1+w_3 & w_3 \\ w_3 & w_2+w_3 \end{pmatrix}.
$$

在 $g_0$ 上有 $K=\bigl(\begin{smallmatrix}10&1\\1&2\end{smallmatrix}\bigr)$，$\det K=19$ 且 $K_{11}=5K_{22}$。因为 $u$ 简单而 $v=\sqrt5\,\star u$，可在有向正交余标架中写 $u=s\,\theta^{12}$、$v=\sqrt5s\,\theta^{34}$。实二形式应力 $T(z)_{\mu\nu}=z_{\mu\rho}z_\nu{}^\rho-\tfrac12|z|_G^2G_{\mu\nu}$ 在这两块上的交叉项为零，故 $T(v)=-5T(u)$，$T(-u-v)=-4T(u)$。总应力正比于 $(w_1-5w_2-4w_3)T(u)=(K_{11}-5K_{22})T(u)$，在 $g_0$ 处为零。固定 $g$ 时 $f$ 没有度量依赖，因此这里正是作用量的度量变分。$G$ 平直，取 $\Lambda=0$ 即满足 Einstein 方程。

变分联络时固定独立场 $g$。在 Hilbert–Schmidt 内积下，李代数上的动能映射是 $\mathcal K_f(X)=\Pi_{\mathfrak{su}(3)}(\{f,X\}/2)$，其中 $\{f,X\}=fX+Xf$，投影去除反厄米矩阵的迹。由 $\delta F=D_A\delta A$ 和无边界积分分部，味规范方程为 $D_A^*\mathcal K_f(F)=0$。此处 $f(g_0)$ 和 $F$ 平行，故该式成立。SM 场可用普通正动能，平凡 SM 联络满足其方程。

对 $g$ 作任意局域切向变分，写 $\delta h=hY$，$Y^*=-Y$。当 $h=g_0^3=h^*$ 时，$\delta f=2[h,Y]$。因 $[M,h]=0$，有 $\delta E=2\operatorname{tr}([M,h]Y)=0$，包括全部非对角变分。如果另加 $\lambda\int|D_Ag|^2\,dV_G$，$\lambda>0$，取通常的 Hilbert–Schmidt 范数，则 $D_Ag_0=0$，该项对联络、度量及 $g$ 的一阶变分都为零。

取同一联络的最小耦合自旋 Dirac 算子。两条零指标线的四分之一周和乐给 $D^2/\pi^2$ 下界 $5/16$、$1/8$。第三线的两块磁通同号，反手征严格有隙，指标三给实际核 $(3,0)$。固定见证也覆盖味对偶及全部十六种自旋结构。若把最小耦合费米子列入经典变分，取零经典旋量，Dirac 方程成立且电流与应力为零。手征维数仍由该背景上的线性 Dirac 算子读取。[实际零模的固定证明](ch39-native-five-link-coupled-seven-weight-obstruction.md#5-任意正定-cartan-动能下的原度量反例)

## 3. 固定通量下的全局最小值

设 $n=(3,15,18)$ 是 $M$ 的有序本征值，把 $f$ 的本征值按 $r_1\ge r_2\ge r_3$ 排列。设 $q_i$ 是 $f$ 在 $M$ 本征基上的对角元。每个 $q_i$ 是 $r_j$ 的凸组合，$\sum_i q_i=\sum_j r_j$。因此

$$
\begin{aligned}
\operatorname{tr}(Mf)
&=n_1\textstyle\sum_j r_j+(n_2-n_1)(q_2+q_3)+(n_3-n_2)q_3\\
&\ge n_1r_1+n_2r_2+n_3r_3.
\end{aligned}
$$

这里 $q_2+q_3=\sum_j r_j-q_1\ge r_2+r_3$，且 $q_3\ge r_3$。把相位随本征值一起指派到对应的线即可取到重排下界。三相位仍满足 $\prod_i e^{it_i}=1$，因为 $\det h=1$。于是只需在指派后的角上控制 $\sum_i n_i\cos t_i$。

令 $t_j'=t_j-\pi$（$j=2,3$），则 $t_1\equiv-(t_2'+t_3')\pmod{2\pi}$。记 $z=e^{it_2'}$、$w=e^{it_3'}$ 以及 $A=1-z$、$B=z(1-w)$。积弦分解 $1-zw=A+B$ 给出三角不等式。再用加权 Cauchy–Schwarz，

$$
|1-zw|^2 \le (|A|+|B|)^2
\le (1/n_2+1/n_3)\bigl(n_2|A|^2+n_3|B|^2\bigr).
$$

用 $|1-e^{it}|^2=2(1-\cos t)$ 得所需全角不等式

$$
n_1(1-\cos(t_2'+t_3'))
\le n_2(1-\cos t_2')+n_3(1-\cos t_3').
$$

当 $n_1<n_2n_3/(n_2+n_3)$ 时，右侧为正就取严格号。这里 $3<270/33$，且 $n_1(1/n_2+1/n_3)=11/30$。同一个不等式可用下面的有理平方和恒等式核对，其系数与余量全部是有理数。对复数 $A,B$，把模平方读作实部与虚部的平方和即可。

$$
\begin{aligned}
n_2|A|^2+n_3|B|^2-n_1|A+B|^2
&=\left(\frac{n_2n_3}{n_2+n_3}-n_1\right)|A+B|^2
+\frac{|n_2 A-n_3 B|^2}{n_2+n_3}\\
&=\frac{57}{11}|A+B|^2+\frac{|15A-18B|^2}{33}.
\end{aligned}
$$

重排下界与 $60$ 的差恰为上式的两倍。等号强制 $A=B=0$，即指派后的三次幂相位为 $(1,-1,-1)$。代入得到

$$
\min_{g\in SU(3)} E(g)
= 5(3+15+18)+4(3-15-18)
= 3\cdot9+15+18=60.
$$

最小值只对固定 $G$ 和固定通量下的 $g$ 求取。逐点不等式也给出固定这些背景时对任意光滑 $g(x)$ 的积分下界。若含正的 $|D_Ag|^2$ 项，平行的 $g_0$ 同样达到总作用量的这一下界。

## 4. 全部等号与整数幅度

要使实际迹也取等，重排证明要求 $q_1=r_1$ 和 $q_3=r_3$，因为两段 $n_i$ 间隙都严格正。最小点有 $r=(9,1,1)$，所以 $L_1$ 必为 $9$ 的本征线，其正交补 $L_2\oplus L_3$ 是二重本征空间。换言之，若 $P_1$ 是短通量线的正交投影，全部等号恰为 $g^3=2P_1-I$。$g$ 与 $g^3$ 总是交换，所以它在两块上分别取

$$
g|_{L_1}=\omega^{2k},\qquad
g|_{L_2\oplus L_3}\sim\operatorname{diag}(\omega^{2\ell+1},\omega^{2m+1}),
\qquad k+\ell+m+1\equiv0\pmod3 .
$$

其中 $k,\ell,m$ 取模三，$\sim$ 允许在二维块上作任意酉共轭。给定两个负号立方根的无序选择，行列式条件唯一决定正号立方根，共六种根型。若两个根相同，二维块是标量。若不同，可以自由选择块内相互正交的两条本征线。若另计正的 $|D_Ag|^2$ 项，场的等号还要求 $D_Ag=0$。在原联络中 $[F,g]=0$ 是平行性的必要条件，第二、第三线曲率互异，故此时 $g$ 亦在原三线分裂上对角，根值沿每线恒定。

在互素正整数幅度的两项族 $|a+bg^3|^2$ 中，能量的相位项是 $2ab\sum_i n_i\cos t_i$，故最小相位与上节相同。最大权是 $U=(a+b)^2$，最小权是 $L=(a-b)^2$。任意正权的零应力条件 $w_1=5w_2+4w_3$ 都要求 $U\ge9L$。在这个全局最小相位上，三权恰为 $(U,L,L)$，故零应力要求 $U=9L$，最小值与最大值之比恰为 $1/9$。于是 $a+b=3|a-b|$，等价于 $\max(a,b)=2\min(a,b)$。互素性给 $\{a,b\}=\{1,2\}$，交换幅度不改变响应。

原纯四次弦长 $(2I-g-g^*)^2$ 在同一个六阶点给出相同权重 $(9,1,1)$。它在该点的独立 $g$ 变分的归一能量梯度为 $\sqrt3(48,54)$，在 $g=I$ 的动能为零。[纯四次弦长的固定通量变分](ch39-quartic-zero-clock-flavor-witness.md#4-变分独立的和乐与变分联络)

## 5. 实际零点钟与复算

原双钟的直接对角读法若取 $g(\gamma)=\operatorname{diag}((UV)^{-1},U,V)$，$U=e^{ia\gamma}$，$V=e^{ib\gamma}$，则取到上述最小值须 $U^3=V^3=-1$。这会使 $a\gamma/(2\pi)$ 与 $b\gamma/(2\pi)$ 都是非零有理数，而书中冻结的频率分离给出 $a/b$ 无理。因此这个直接读法在任意非零高度都无法精确选中最小点，包括实际正零点。由实际零点钟选取辅助场的其他字典，以及由同一主联络选出度量、通量、响应和物质的机制，仍待推导。四问仍开放。[双钟频率分离](https://github.com/the-omega-institute/trureturing-books/blob/main/books/omega-unification/zh/ch07-chiral-three-generations.md#thm-ou-ch07-two-clock-frequency-separation) · [原书四问](https://github.com/the-omega-institute/trureturing-books/blob/main/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md)

在本目录用标准库运行以下命令。脚本先核对固定输入的 SHA-256，再用整数与有理数重放二形式归一化、应力、零方向和乐、六阶根型、最小能量和平方和系数。连续相位与共轭方向由上面的代数证明覆盖。费米子核维数采用固定源的解析谱证明。[复算脚本](ch39-center-cubic-flavor-energy-minimum.py)

~~~sh
python3 -B ch39-center-cubic-flavor-energy-minimum.py
~~~
