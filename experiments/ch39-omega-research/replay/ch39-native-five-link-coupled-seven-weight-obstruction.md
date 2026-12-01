# 原五步度量上七权三代零模的应力障碍与反例

在同一个标记平直四环面上，取 $G=I_4-J_4/5$。对下述全局分裂、常数整通量模型，若七个逐权 Dirac 核都具有手征维数 $(3,0)$，则**所有标准模型规范曲率都必须为零**。这个结论使用味与标准模型规范场的总应力，允许活跃 Cartan 场的任意正定动能内积。若味场保留完整 $SU(3)_F$ 的伴随不变动能，则七权目标完全不可达。若动能定义在约化的味 Cartan 上并可任取正定矩阵，则七权目标可达。下文在原度量上给出实际零模的反例。 [固定五步度量与迹内积障碍](https://github.com/the-omega-institute/trureturing-experiments/blob/fe82fa6cd4333c2c3ac336bc130f57335867de47/experiments/ch39-omega-research/replay/ch39-three-family-cartan-native-metric-discriminant.md)

## 1. 物理曲率和指标

取 $T^4=\mathbb R^4/\mathbb Z^4$，$e^i=dx_i$，取向 $e^{1234}$，记 $x\cdot y=\int_{T^4}x\wedge y$、$q(x)=x\cdot x/2$。整二形式的 $q$ 为整数。下文将实曲率除以 $2\pi$，并把常形式和它的上同调类等同。

标准模型主联络取 $G_{\rm SM}=S(U(3)\times U(2))$ 的标记约化。完整色作用平行，所以定义色丛的和乐为标量，定义弱丛则由给定的电磁生成元分为有序的两条平行线。取带联络的线丛 $A,R$，写成 $V=(A^{-1})^{\oplus3}$、$W=(A\otimes R)\oplus(A^2\otimes R^{-1})$，设 $\lambda=c_1(A)$、$\rho=c_1(R)$。于是 $V$ 的每色曲率为 $-\lambda$，$W$ 的两支为 $\lambda+\rho$ 与 $2\lambda-\rho$，满足 $\det V\otimes\det W$ 的联络平凡化。用整数荷 $6Y,2T_3$ 表示覆盖李代数的两个分量时，它们的归一化曲率分别为 $\lambda/2$ 和 $\rho-\lambda/2$。$V$ 中标量色曲率已计入这两个分量的表示作用，$SU(3)_c$ 的无迹曲率为零。所有 SM 曲率分量的实张成空间恰为 $\langle\lambda,\rho\rangle_{\mathbb R}$。该计算只用了李代数分解，$\lambda/2$ 无须定义整的超荷覆盖线丛。 [标记约化与权表](ch39-parallel-em-flavor-seven-weight-image.md)

由 $V\otimes W,W^*,\Lambda^2 V,V^*,\det W$ 读取七个权。以 $(Q_+,Q_-,L_+,L_-,u^c,d^c,e^c)$ 排列，其中 $L_+$ 来自 $W_-$ 的对偶，未加味曲率依次是

$$
w=(\rho,\ \lambda-\rho,\ -2\lambda+\rho,\ -\lambda-\rho,\ -2\lambda,\ \lambda,\ 3\lambda).
$$

味基本丛为三条平行线之和，归一化曲率 $z_1+z_2+z_3=0$。每个 SM 多重态选一个符号 $\epsilon=\pm1$，对应味基本或对偶，两条弱权共用该多重态的符号。普通味单态 Higgs 的夸克 Yukawa 要求 $u^c,d^c$ 的味符号相同，且与 $Q$ 相反，因为 $\mathbf 3\otimes\overline{\mathbf 3}$ 含平凡表示。证明只用 $\epsilon_u=\epsilon_d$，因此允许轻子相对于夸克独立选符号，也覆盖轻子双态与单态须相反的情形。

每个权按每色或无色计一次。它的 Dirac 算子由三条线 $w_j+\epsilon_j z_i$ 的扭曲算子直和而成。$T^4$ 切丛平凡，指标公式给出单线指标 $q(w_j+\epsilon_j z_i)$，因而该权的总指标等于 $N+3q(w_j)$，其中 $N=\sum_i q(z_i)$。若实际核维数为 $(3,0)$，各直和分量的负手征维数均为零，故三个单线指标均非负，总指标为三。比较 $u^c,d^c$ 给 $q(\lambda)=0$，再比较 $Q_+,d^c$ 和 $Q_-,d^c$ 得 $q(\rho)=\lambda\cdot\rho=0$，且 $N=3$。 [自旋 Dirac 指标公式](https://doi.org/10.2307/1970715)

## 2. 零总应力约束整个曲率空间

设 $f_a$ 为全部 Cartan 曲率分量，$K$ 为它们在二次动能项中的实对称正定矩阵。所有应力均以 $K$ 收缩，包括允许的交叉项。无源平直 Einstein 方程取迹给 $\Lambda=0$，因为四维规范应力无迹。于是总规范应力为零。将二形式分解为 $f_a^\pm$。零总应力等价于

$$
\sum_{a,b}K_{ab}f_a^+\otimes f_b^-=0.
$$

为核对这个等价关系，在有向正交余标架上以 $\theta^{12}\pm\theta^{34},\theta^{13}\mp\theta^{24},\theta^{14}\pm\theta^{23}$ 为两组基。相应反对称矩阵 $B_i,C_j$ 跨组对易，每组满足四元数关系。纯自对偶或纯反自对偶形式的应力恒为零。对一个自对偶基元与一个反自对偶基元的和，混合应力为 $-2B_iC_j$。这些矩阵对称无迹。在 $\operatorname{tr}(B_i B_k C_j C_l)$ 中，各同组乘积的标量部分为 $-\delta_{ik}I$ 和 $-\delta_{jl}I$，其余项的迹为零，因为单组基元无迹且两组基元 Frobenius 正交。故九个混合矩阵的 Frobenius Gram 为 $16I_9$，给出到无迹对称应力的同构。极化即得任意 $K$ 的等价式。

令 $L$ 的列为 $f_a$，$L_\pm$ 是其两个 Hodge 投影。上式说 $L_+K^{1/2}$ 和 $L_-K^{1/2}$ 的行空间互相正交。把两块堆叠后，秩等于两秩之和。又因 $K^{1/2}$ 可逆，$\operatorname{im} L$ 的维数等于 $\operatorname{im} L_+\oplus\operatorname{im}L_-$ 的维数，且前者包含在后者中。两者相等，故真实曲率空间

$$
\mathcal W=\langle z_1,z_2,\lambda,\rho\rangle_{\mathbb R}
$$

在 $\star$ 下稳定。楔积在 $\mathcal W$ 上非退化，因为对任何非零 $x\in\mathcal W$，$\star x\in\mathcal W$ 且 $x\cdot\star x>0$。这一步允许各单场应力非零。

## 3. 七权目标迫使标准模型规范曲率为零

记 $n_i=q(z_i)$、$v_i=z_i\cdot\lambda$。三个弱单态的逐线非负条件给 $n_i+c v_i\ge0$，其中 $c$ 遍历 $-2\epsilon_u,\epsilon_u,3\epsilon_e$。这组数有正有负，最大值与最小值之差为 4 或 5。对 $v_i>0$ 取最小系数，对 $v_i<0$ 取最大系数。由 $\sum_i v_i=0$ 得

$$
3=\sum_i n_i\ \ge\ (\max c-\min c)\sum_{v_i>0}v_i.
$$

各 $v_i$ 为整数，故全为零。这样 $\lambda$ 与 $\mathcal W$ 的所有生成元楔积为零，包括 $\lambda$ 自身和 $\rho$。由非退化性得 $\lambda=0$。

此时两条夸克弱权为 $\pm\rho$，所以 $n_i\ge |z_i\cdot\rho|$。设 $\rho\ne0$。若所有 $z_i\cdot\rho=0$，则 $\rho$ 与整个 $\mathcal W$ 楔积为零，矛盾。因为三个配对整数和为零且绝对值之和至多三，它们必为 $(-1,0,1)$ 的一个置换。

在整二形式基 $(e^{12},e^{13},e^{14},e^{23},e^{24},e^{34})$ 上，记 $B$ 为楔积矩阵，$B^2=I_6$。原度量有 $G^{-1}=I_4+J_4$、$\det G=1/5$，故

$$
S=\sqrt5\,\star=B\bigwedge\nolimits^2 (I_4+J_4)
\quad\text{为整矩阵},\qquad S^2=5I_6.
$$

$\mathcal W$ 由整形式生成，$\mathcal W_{\mathbb Q}=\mathcal W\cap\mathbb Q^6$ 的有理维数等于 $\dim_{\mathbb R}\mathcal W$。它在 $S$ 下稳定，因而是 $\mathbb Q[t]/(t^2-5)$ 上的向量空间。其有理维数为偶数。$\lambda=0$ 后 $\mathcal W$ 由至多三条形式生成，此时非零，所以维数正好为二。

取 $z$ 为与 $\rho$ 配对为 $1$ 的那条味线，令 $\tau=z-q(z)\rho$。它是整形式，并满足

$$
q(\rho)=q(\tau)=0,\qquad \rho\cdot\tau=1.
$$

两条形式分别原始，因为都与一个整类配对为一。四维中非零且楔平方为零的二形式可分解为两个一形式的楔积。对任一这样的原始整形式，其因子平面是有理的，可由与该二形式楔积为零这一线性方程给出。用平面与 $H^1(T^4;\mathbb Z)$ 的交得到饱和秩二子格。该子格的基可扩展成整格基，所以其基的楔积生成平面上的所有整二形式。由原始性，取适当定向后可写 $\rho=a_1\wedge a_2$、$\tau=b_1\wedge b_2$，四个因子均整。$\rho\cdot\tau=1$ 又表明四个因子组成定向幺模基。

$\mathcal W$ 的两条零平方线就是 $\mathbb R\rho$ 和 $\mathbb R\tau$。Hodge 星保持楔平方，且 $\rho\cdot\star\rho>0$，所以 $\star\rho$ 在 $\tau$ 线上。用正交余标架展开简单形式即知，$\star\rho$ 的因子平面是 $\rho$ 因子平面在 $G^{-1}$ 下的正交补。这样原余切整格 $(\mathbb Z^4,I_4+J_4)$ 就须分裂为两个正交的秩二整格。该格的平方范数为 $\sum_i x_i^2+(\sum_i x_i)^2$，总为偶数，因此每个秩二块的 Gram 为 $\begin{pmatrix}2a&b\\b&2c\end{pmatrix}$。它的正整数行列式 $4ac-b^2$ 模四为 0 或 3，至少为三。两块行列式之积至少为九，与幺模基下原行列式五矛盾。故 $\rho=0$。

四维二形式上的 Hodge 星在正共形缩放下不变。整体正尺度缩放同时保留平直性，所以整条排除适用，并可用归一化的 $I_4+J_4$ 作格判据。非常数共形因子仍保留 Hodge 代数，但须另验平直 Einstein 方程的前提。整标记变换保持整格与行列式。若使用有理坐标，须同时变换实际周期格，幺模性仍相对于这个格。只有 $\sqrt5\,\star$ 的有理性与平方等于五用于偶维结论，末步还使用原度量对应的余切整格。

## 4. 完整味群的迹动能排除剩余情形

现在 SM 曲率为零，交叉应力也为零。完整 $SU(3)_F$ 上的伴随不变正动能内积是基本表示迹内积的正倍数。这可由简单李代数的伴随表示及不变内积的对应自伴随映射得到，该映射的每个本征空间都是理想。用独立曲率 $(z_1,z_2)$ 表达 $\sum_i T(z_i)$ 时，收缩矩阵为 $M=\begin{pmatrix}2&1\\1&2\end{pmatrix}$。若有应力为零的非零味曲率，其空间由上面的偶维结论必为二阶，而且不能是纯自对偶或纯反自对偶，否则 $S$ 在有理非零向量上等于无理数乘法 $\pm\sqrt5$。故楔积矩阵 $P$ 的符号为 $(1,1)$。

在列基 $L M^{1/2}$ 中，$L=(z_1,z_2)$，两组 Hodge 投影的行空间正交，分别给出自对偶和反自对偶子空间的坐标。楔积矩阵 $M^{1/2}P M^{1/2}$ 在这两组坐标上分别正定和负定，无交叉项。故原列基中 $\star$ 的矩阵为 $\operatorname{sign}(MP)$，其中符号函数在正、负谱上取 $\pm1$。令 $\Delta=(\operatorname{tr} MP)^2-4\det(MP)>0$，对两个异号本征值作线性插值，得到

$$
\operatorname{sign}(MP)=\frac{2MP-(\operatorname{tr} MP)I_2}{\sqrt\Delta}.
$$

$\sqrt5\,\star$ 在有理列基上有理，分子是非零有理矩阵，所以 $5/\Delta$ 必为有理平方。另一方面，$P_{ii}=2n_i$，$P_{12}=n_3-n_1-n_2$，代入给

$$
\Delta=16(a^2+ab+b^2),\qquad a=n_1-n_2,\quad b=n_2-n_3.
$$

模五的零点只有 $(0,0)$。若 $b$ 非零模五，$a/b$ 的二次方程有判别式 $-3\equiv2$，在模五下无根。若 $b$ 为零模五，$a$ 也须为零模五。因此将 $a,b$ 的公因子五幂除尽后，括号不再被五整除，故非零 $\Delta$ 的五进赋值为偶数。这与 $5/\Delta$ 是平方矛盾。于是迹动能下味曲率也为零，与 $N=3$ 矛盾。该排除也适用于 SM 活跃时允许任意混合、但在纯味方向上限制为该迹内积的总动能。 [固定 $A_2$ 判别式证书](ch39-three-family-cartan-native-metric-discriminant.py)

## 5. 任意正定 Cartan 动能下的原度量反例

在给定的全局味 Cartan 约化上，取 SM 联络平凡，并令

$$
u=e^{12},\qquad v=Su=e^{13}-e^{14}+e^{23}-e^{24}+3e^{34},
\qquad (z_1,z_2,z_3)=(u,v,-u-v).
$$

$q(u)=q(v)=0$，$u\cdot v=3$，$q(z_3)=3$。用 $z_1,z_2$ 为 Cartan 场坐标，取 $K=\operatorname{diag}(5,1)$。这两个坐标对应对角生成元 $\operatorname{diag}(1,0,-1),\operatorname{diag}(0,1,-1)$ 的曲率分量。$v=\sqrt5\,\star u$。任意实二形式在正交余标架可写成两个正交面积形式之和，Hodge 星交换两系数，因此 $T(\star u)=-T(u)$。总应力 $5T(u)+T(v)$ 恰为零，且这两个单场应力均非零。另给 SM 方向任意正动能块即可得到全部场上的正定内积。通量为常闭形式，在对角联络下 $d_A(K\star F)=0$，从而满足无源规范方程及 $\Lambda=0$ 的平直 Einstein 方程。该动能定义在全局 Cartan 约化上。若要求完整 $SU(3)_F$ 规范不变性，上一节的不变内积条件适用。

为实现实际零模，写 $E_i=\partial_{x_i}$，在线丛 $L_i$ 上取覆盖坐标的实联络势和整周期过渡函数

$$
\begin{aligned}
A_i&=2\pi\left(\sum_{j<k}z_{i,jk}x_j\,dx_k+\eta_i\right),\qquad \nabla_i=d-iA_i,\\
t_i(m,x)&=\exp\left(2\pi i\sum_{j<k}z_{i,jk}m_jx_k\right),\\
\eta_1&=e^3/4,\qquad \eta_2=e^1/4,\qquad \eta_3=-\eta_1-\eta_2 .
\end{aligned}
$$

整通量保证过渡余循环，且行列式的过渡函数与联络均平凡。$u$ 沿 $E_3$、$v$ 沿 $E_1-E_2$ 收缩为零。对这种零方向的整闭路 $d$，沿线积分再除以过渡函数给出和乐周数 $\tfrac12\sum_{j<k}z_{i,jk}d_jd_k+\eta_i(d)$（模一）。两条闭路的第一项均为零，第二项均为 $1/4$。任意自旋结构最多再加半周。取对偶会反转线丛的相位，因而在两种味符号下，离整数的距离都为 $1/4$。

对任一线的常曲率，取有向正交余标架写成 $f\,\theta^{12}+h\,\theta^{34}$。令 $\Pi_j=-i\nabla_j$，$K_{jk}=i c(\theta^j)c(\theta^k)$。Weitzenböck 公式给 $D^2=\nabla^*\nabla-2\pi(f K_{12}+h K_{34})$，两块手征由 $K_{12}K_{34}$ 区分。由 $\|(\Pi_1\pm i\Pi_2)\psi\|^2\ge0$ 和 $[\Pi_1,\Pi_2]=2\pi i f$ 得第一个磁平面的动能下界 $2\pi|f|$，第二个平面同理为 $2\pi|h|$。对前两线，磁平面下界抵消该平面的自旋项下界。零曲率平面包含上述有相位的闭路，其单位方向再提供正下界 $(2\pi/4)^2/|d|_G^2$。两线 $D^2$ 的下界分别为 $5\pi^2/16$ 与 $\pi^2/8$，所以两种手征均无零模。

第三线或其对偶满足 $fh>0$，因为 $q(z_3)=3$。负手征块上两个自旋符号相反，曲率项的绝对值至多 $2\pi|f-h|$，从而 $D^2\ge4\pi\min(|f|,|h|)>0$。结合指标三，该线实际手征维数为 $(3,0)$。SM 联络平凡时每个权都只读相应的味基本或对偶，故同一个背景给出七组 $(3,0)$，任一自旋结构均适用。

作为已公开的度量对照，固定证书在同一整标记上改取立方度量 $g=I_4$，给出标准迹动能下的 $z_1=e^{12}+e^{13}+e^{14}$、$z_2=\star_{I_4}z_1$、$z_3=-z_1-z_2$，并用四分之一周平坦修饰证明实际味核为 $(3,0)$。取平凡 SM 联络即可用于七权，取味对偶也保留这两个核维数。 [已公开的立方环面见证](ch39-three-family-cartan-native-metric-discriminant.md#立方环面上的丛和乐与零模)

## 6. 范围与精确复算

证明使用同一四维底空间上的经典、无源、欧氏、平直 Einstein 方程和二次规范应力。允许非平直引力、额外应力、额外曲率分量或不保留完整平行色作用时，需重新确定曲率空间及其秩。使用不同扭曲表示、非全局分裂味丛或洛伦兹方程时，也需另作谱和场方程分析。这里的手征核来自普通自旋 Dirac 算子。五步格点重叠核的物种和相互作用外尔测度，以及从共同主联络选择度量和动能，仍属于第 39 章的开放问题。 [原四问](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md)

在本目录用 Python 3 标准库重放。脚本核对固定证书的字节摘要，复用其中的有理外代数和应力计算。它检查物理权重、非负条件下的有限整数分支、两类判别式和反例的整通量、应力、和乐及谱下界所需的精确数据。实际核维数由第 5 节的解析证明给出。 [复算脚本](ch39-native-five-link-coupled-seven-weight-obstruction.py)

~~~sh
python3 -B ch39-native-five-link-coupled-seven-weight-obstruction.py
~~~
