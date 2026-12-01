# 等权五步环面上三味磁通的轨道与动能条件数

固定有向四环面 $T^4=\mathbb R^4/\mathbb Z^4$ 的整标记、取向 $dx_1\wedge dx_2\wedge dx_3\wedge dx_4$ 和协变度量 $G=I_4-J_4/5$。纯 $SU(3)_F$ 的全局分裂常数整通量若满足无源欧氏 Einstein–Yang–Mills 方程，并在味基本表示给出实际 Dirac 核 $(3,0)$，线指标必为 $(0,0,3)$ 的置换。磁通恰有 20 个无序三元组、120 个带颜色标签的三元组。前者在五步的保向置换群 $A_5$ 下构成一个轨道。每个三元组均有一组固定和乐，同时适用于全部 16 种自旋结构。在下文指定的余根基中，容许的正定动能恰为 $K=\bigl(\begin{smallmatrix}5c&b\\b&c\end{smallmatrix}\bigr)$，其中 $c>0$、$|b|<\sqrt5\,c$。相对于完整味群的迹动能，最小广义谱条件数在 $b/c=5/6$ 达到，精确值为 $(31+4\sqrt{31})/(31-4\sqrt{31})$。

## 模型与两种分拆的排除

味基本丛具有平行分裂 $L_1\oplus L_2\oplus L_3$，并带行列式联络的平行平凡化。记 $e^i=dx_i$、$F_i=-2\pi i z_i$，其中 $z_i\in\Lambda^2\mathbb Z^4$ 是常二形式，$z_1+z_2+z_3=0$。动能使用约化 Cartan 李代数上的常数实对称正定双线性型。引力方程取这一个规范场为全部经典应力源，费米子作为自旋 Dirac 谱探针。取 $x\cdot y=\int_{T^4}x\wedge y$ 和 $q(x)=x\cdot x/2$，线指标为 $\operatorname{ind}_{\mathbb C}D^+_{L_i}=q(z_i)$。因此负手征核全空时，各线指标非负。总和为三只允许 $(1,1,1)$、$(0,1,2)$、$(0,0,3)$ 三种有序大小分拆。[自旋 Dirac 指标](https://doi.org/10.2307/1970715)

平坦 Einstein 方程取迹给 $\Lambda=0$。四维的无迹对称应力由规范曲率的自对偶与反自对偶部分的混合项给出。设 $L$ 的两列是 Cartan 曲率分量，$L_\pm$ 为其 Hodge 投影。固定证书给出零应力等价于 $L_+ K L_-^{\mathsf T}=0$。于是 $L_\pm K^{1/2}$ 的行空间正交，堆叠矩阵的秩等于两行块秩之和。由 $K>0$，曲率实张成空间 $W$ 的维数等于两个投影像空间的维数之和。$W$ 包含于两投影像的直和，因而等于该直和并在 $\star$ 下稳定。[固定零应力证书，第 2 节](https://github.com/the-omega-institute/trureturing-experiments/blob/74e4e30da23bff786ff160f495e13a66706b6b98/experiments/ch39-omega-research/replay/ch39-native-five-link-coupled-seven-weight-obstruction.md#2-零总应力约束整个曲率空间)

余切整格的 Gram 为 $C=G^{-1}=I_4+J_4$，$\det C=5$。在基 $(e^{12},e^{13},e^{14},e^{23},e^{24},e^{34})$ 中令 $B$ 为楔积矩阵，$B^2=I_6$，则

$$
H=\bigwedge\nolimits^2 C,\qquad S=\sqrt5\,\star=BH,\qquad S^2=5I_6.
$$

这里 $S$ 为整矩阵。$W$ 由整向量生成，它的有理点在 $S$ 下稳定，从而构成 $\mathbb Q(\sqrt5)$ 上的向量空间。$W$ 非零且实维至多二，所以维数恰为二。若 $W$ 完全落入同一个 Hodge 特征空间，非零有理 $x\in W$ 会满足 $Sx=\pm\sqrt5\,x$，不可能。两个 Hodge 特征空间各贡献一维，故 $W$ 上的楔积型签名为 $(1,1)$。

设线指标按大小排列为 $(n_1,n_2,n_3)$。取前两条曲率为列基，互配对为 $n_3-n_1-n_2$。在三种分拆下，楔积 Gram 依次是

$$
\begin{pmatrix}2&-1\\-1&2\end{pmatrix},
\qquad
\begin{pmatrix}0&1\\1&2\end{pmatrix},
\qquad
\begin{pmatrix}0&3\\3&0\end{pmatrix}.
$$

第一个 Gram 正定，所以排除 $(1,1,1)$。在 $(0,1,2)$ 中，取 $p=z_1$、$r=z_2-z_1$，则 $q(p)=q(r)=0$、$p\cdot r=1$。如下的格论证也排除任意 $W$ 内的一对单位楔配对零形式。

若两个整零形式配对为一，两者均原始，因为任何公共整因子也整除楔配对。非零楔平方为零的二形式是简单形式，其因子平面由 $\alpha\wedge p=0$ 或 $\alpha\wedge r=0$ 定义，因而有理。因子平面与余切整格的交是饱和秩二格。其格基可扩成全格的基，所以原始二形式恰为该秩二格的一组定向基的楔积。配对为一说明两个格基合起来是原四维整格的一组幺模基。星算子保持楔平方，又满足 $p\cdot\star p>0$，故它交换 $W$ 的两条零线。对简单形式，取正交余标架可见 $\star p$ 的因子平面是 $p$ 因子平面的正交补。因此这组幺模基把 $C$ 正交分成两个整二元块。原格偶性来自 $x^{\mathsf T}Cx=\sum_i x_i^2+(\sum_i x_i)^2$。每个偶整二元块的正行列式模四为 $0$ 或 $3$，所以至少为三。两块行列式之积至少为九，与 $\det C=5$ 矛盾。

## 20 组通量与取向

在 $(0,0,3)$ 中两条零形式的楔配对为三。把它们分别写成正整数乘各自的原始部分。若其中一个倍数大于一，则倍数之积为三，原始部分的配对为一，已被上述偶格论证排除。故两条通量都原始。按零线交换性写 $Su=a v$、$Sv=d u$。$S$ 整且 $u,v$ 原始，所以 $a,d$ 为整数。由 $u\cdot v=3$ 及 $v\cdot S v,u\cdot S u>0$，两者均为正。$ad=5$ 说明可唯一按短、长排序，使得

$$
Su=v,\qquad Sv=5u,\qquad
u^{\mathsf T}Hu=3,\qquad v^{\mathsf T}Hv=15.
$$

把余切整格映到根格 $A_4=\{x\in\mathbb Z^5:\sum_i x_i=0\}$，映射为 $e^i\mapsto\epsilon_i-\epsilon_5$，其中 $\epsilon_i$ 是五维标准正交基。该基的 Gram 正是 $C$。外平方嵌入后，$H$ 范数平方为十个边系数的平方和。前六个坐标对 $1\le i<j\le4$ 的系数仍是原六元组的系数，其余四个边系数是这些边的带符号顶点流量。因此 $H\succeq I_6$。范数平方为三的整二形式在五个顶点间恰有三条系数为 $\pm1$ 的边。$\Lambda^2 A_4$ 中的二形式与 $\sum_i\epsilon_i$ 作内缩为零，所以每个顶点流入等于流出。三条边必组成一个有向三角形。每个三角形上的两种取向均由 $(\epsilon_i-\epsilon_k)\wedge(\epsilon_j-\epsilon_k)$ 给出。它们原始且简单，恰为十个 $A_2$ 根平面的两种定向。含顶点 5 的六个三角形给出 12 个带符号的单坐标六元组，其余四个给出 8 个三坐标六元组。

对每个这样的 $u$，置 $v=Su$。$v$ 原始，因为若其整系数公共因子大于一，该因子同时整除 $Sv=5u$，并整除 $u\cdot v=3$。两条零形式加上 $-u-v$ 得到所需有向磁通，线指标为 $(0,0,3)$。第三条由指标三唯一识别，短、长零形式由范数区分。因此从无序三元组可以唯一读回 $u$。代表元为

$$
u_0=e^{12},\qquad v_0=e^{13}-e^{14}+e^{23}-e^{24}+3e^{34}.
$$

五顶点的置换作用在 $\sum_i x_i=0$ 的行列式为它本身的符号，因为垂直的全 1 方向被固定。$A_5$ 对有向三角形传递。任何实现两个有向三角形对应的奇置换都可再交换目标三角形之外的两个顶点，使其变偶而保持三角形映像。因此 $A_5$ 对磁通三元组传递，短形式的稳定子是三角形的三个循环置换。味 Weyl 群只排列三条线，同步重标动能。两条零形式同时反号的代表元也能由保向置换得到，例如交换三角形上的两个顶点并交换余下两个顶点。

若 $\phi$ 是反向整等距，令 $P=\phi^*$ 在二形式上作用。固定原空间取向时 $SP=-PS$、$q(Pz)=-q(z)$。于是主动拉回的解变为 $(Pu,-S(Pu),-Pu+S(Pu))$，其实际 Dirac 核在传递相同联络和自旋结构时为 $(0,3)$。味 Weyl 重标和味对偶均保持楔平方，故均不能补偿底空间的取向翻转。同一取向上的正手征解应改用偶置换。如果只是用一个反向坐标基重写同一几何数据，须把取向和手征约定一起带到新坐标中。若把新坐标体积重新定义为正向，就会交换手征标签。

## 零方向和乐与实际 Dirac 核

对常整二形式 $z=\sum_{i<j}z_{ij}e^{ij}$，在万有覆盖上取 $A_z/(2\pi)=\sum_{i<j}z_{ij}x_i\,dx_j+\eta$，联络为 $d-iA_z$。三条线的 $\eta$ 是平坦修饰，模整一形式取值，且和为零模整一形式。可选总和准确为零的代表。周期 $n\in\mathbb Z^4$ 的过渡乘子为 $\exp(2\pi i\sum_{i<j}z_{ij}n_i x_j)$。整通量保证余循环，迹零保证行列式平凡。常曲率与常 $K$ 给出 $d_A(K\star F)=0$。

对一条秩二通量线，令 $N_z=\{n\in\mathbb Z^4:\iota_n z=0\}$。这是饱和秩二格。写自旋结构为 $s\in(\frac12\mathbb Z/\mathbb Z)^4$。沿 $N_z$ 的整闭路，含自旋的和乐周数为

$$
\theta_{z,\eta,s}(n)
=\tfrac12\sum_{i<j}z_{ij}n_i n_j+(\eta+s)(n)\pmod{1}.
$$

该表达是 $N_z$ 上的字符，在其任一整基上检查即可。若某闭路和乐非平凡，零平面沿该闭路的协变动能有严格正下界
$(2\pi\,\operatorname{dist}(\theta_{z,\eta,s}(n),\mathbb Z))^2/\|n\|_G^2$，抵消磁平面自旋项之后仍正，故两个核皆空。若字符平凡，沿零平面平行的旋量由商二环面上的磁线与二维自旋旋量给出，再张量零平面的常旋量。这个下降成立，因为曲率在零方向收缩为零，且沿整个零方向周期格的合成和乐平凡。原始简单通量在商环面上给次数 $\pm1$。二维磁动能下界消去与磁场符号相反的手征，二维指标给一个零模。零平面的两个常手征分量使四维每个手征各有一个零模。任何零模均须沿零平面平行，这是磁平面配方平方与零方向动能之和达到零的必要条件。

对满秩第三线，取有向正交余标架中的通量为 $f\,\vartheta^{12}+h\,\vartheta^{34}$。磁动能下界为 $2\pi(|f|+|h|)$，来自各磁平面协变动量的配方平方。此线 $q=3$，故 $fh>0$。负手征块的自旋项绝对值至多 $2\pi|f-h|$，从而有正下界 $4\pi\min(|f|,|h|)$。指标给出 $(3,0)$，独立于所有平坦修饰。综合三线，实际核的充要条件是两条零线上的 $\theta_{z,\eta,s}$ 都非平凡。若恰有 $m$ 条零线的字符平凡，则核为 $(3+m,m)$。要求同一联络对全部 16 种自旋结构都给 $(3,0)$，当且仅当两条零线上各自的无自旋和乐字符都不属于二扭点。这里使用 $N_z$ 饱和，故环境格上的半整自旋字符限制到 $N_z$ 时能取到全部二扭点。

在代表元上沿用固定证书的 $\eta_u=e^3/4$、$\eta_v=e^1/4$、$\eta_3=-\eta_u-\eta_v$。两条零方向格的整基分别可取

$$
N_{u_0}:\ (E_3,E_4),\qquad
N_{v_0}:\ (E_1-E_2,\ 3E_1+E_3+E_4).
$$

两条线在各自第一条闭路上的磁性项均为零，平坦项均为四分之一周。任意自旋结构可加半周，味对偶可逆转线和乐，因此到整数距离恒为 $1/4$。两条线的 $D^2$ 下界分别为 $5\pi^2/16$ 和 $\pi^2/8$。若改用其他平坦修饰，按上述基读取的和乐坐标如下，其中 $\xi=\eta+s$，每条线取自己的 $\eta$。

$$
u_0:\ (\xi_3,\xi_4),\qquad
v_0:\ (\xi_1-\xi_2,\tfrac12+3\xi_1+\xi_3+\xi_4)\pmod{\mathbb Z^2}.
$$

例如无附加平坦修饰且取周期自旋结构时，$u_0$ 的字符平凡，$v_0$ 的第二个坐标为半周，故此时核为 $(4,1)$。[固定联络与谱下界，第 5 节](https://github.com/the-omega-institute/trureturing-experiments/blob/74e4e30da23bff786ff160f495e13a66706b6b98/experiments/ch39-omega-research/replay/ch39-native-five-link-coupled-seven-weight-obstruction.md#5-任意正定-cartan-动能下的原度量反例)

保向整等距拉回完整联络，并由切向逆映射传递零方向闭路。自旋字符也拉回，遍历原来的 16 种。为在原坐标的严格上三角势约定中复算，若 $P_1$ 是余切变换、$U$ 的严格上三角系数为 $z_{ij}$，设 $Q=P_1 U P_1^{\mathsf T}$，$U'$ 为由 $Q-Q^{\mathsf T}$ 确定的严格上三角矩阵。$R=Q-U'$ 为对称整矩阵。去掉二次规范势 $\frac12x^{\mathsf T}Rx-\frac12\operatorname{diag}(R)\cdot x$ 的微分后，新的平坦修饰为 $P_1\eta+\frac12\operatorname{diag}(Q)$。过渡相位的差为整周，因为 $\frac12(n^{\mathsf T}Rn-\operatorname{diag}(R)\cdot n)$ 总为整数。三条线的修正仍和为零。这个换框使任一轨道磁通都承接同一代表元的四分之一周见证及谱下界。

## 完整的正定动能族

按 $(z_1,z_2,z_3)=(u,v,-u-v)$ 排列，使用 $h_1=\operatorname{diag}(1,0,-1)$、$h_2=\operatorname{diag}(0,1,-1)$ 作为余根基，省略两个公共的酉或曲率因子。$v^+=\sqrt5\,u^+$，$v^-=-\sqrt5\,u^-$。对称 $K$ 的混合系数抵消，故零应力条件的左边是 $(K_{11}-5K_{22})u^+\otimes u^-$。两个投影均非零，所以全部且仅有

$$
K=\begin{pmatrix}5c&b\\ b&c\end{pmatrix},\qquad c>0,\quad |b|<\sqrt5\,c .
$$

这也是充分条件，因为场方程的规范部分已由常曲率满足。若预先在固定的颜色标签中给定 $K$，把它随重标一起搬到短、长零线对应的余根基，即可逐个标签排列检验此式。迹动能 $K_0=\bigl(\begin{smallmatrix}2&1\\1&2\end{smallmatrix}\bigr)$ 及其正倍数均不满足。对完整 $SU(3)_F$ 上伴随不变的正动能，只允许这种正倍数。

令 $x=b/c$，广义谱是 $K_0^{-1/2} K K_0^{-1/2}$ 的正特征值。两值之比随 $(\operatorname{tr}K_0^{-1} K)^2/\det(K_0^{-1}K)$ 严格递增，因为该量等于 $\kappa+2+\kappa^{-1}$。直接计算得

$$
\frac{(\operatorname{tr}K_0^{-1}K)^2}{\det(K_0^{-1}K)}
=\frac{4(6-x)^2}{3(5-x^2)},\qquad
5(6-x)^2-31(5-x^2)=(6x-5)^2.
$$

所以唯一的最优形状为 $x=5/6$，整体尺度 $c$ 任意。此时广义特征值为 $c(31\pm4\sqrt{31})/18$，给出开头的精确下界。对 $K,K_0$ 同时换余根基不改变广义谱，因而该下界覆盖所有颜色 Weyl 标记。

## 七权可转用的背景与复算

固定提交中的七权定理覆盖标记约化 $G_{\rm SM}=S(U(3)\times U(2))$、完整平行色作用、按电磁生成元分裂弱丛、齐次整曲率、普通味符号且 $\epsilon_u=\epsilon_d$，以及允许混合的全 Cartan 正定动能。若七个逐色或无色权都要 $(3,0)$，该定理迫使 SM 曲率为零。剩余全部磁背景就是上述 20 个无序三元组。SM 曲率为零后，混合动能项不再贡献应力，只需总动能的味限制满足上式。SM 联络平凡时，同一四分之一周见证给七权的基本或对偶核。若 SM 联络平坦且某权有平坦字符 $\beta_j$，该权每条味线采用 $(z,\eta)\mapsto(\epsilon_j z,\epsilon_j\eta+\beta_j)$，逐权检查两条零方向的合成字符。对固定有限个平坦权，坏和乐的条件是有限个真仿射子环面，可同时为十六种自旋结构选取避开的味平坦修饰。[固定七权排除，第 1 至 3 节](https://github.com/the-omega-institute/trureturing-experiments/blob/74e4e30da23bff786ff160f495e13a66706b6b98/experiments/ch39-omega-research/replay/ch39-native-five-link-coupled-seven-weight-obstruction.md)

分类识别的是固定整格与精确度量上的连续模型。二元块排除使用偶余切 Gram 与行列式五，轨道计数还使用精确的 $A_4$ Gram。书中五步重叠指标有其物种因子与取向约定，见指定光滑区间的 $-3\operatorname{Pf}(C)$。此处连续线指标采用给定取向下的 $q(z)$。从同一主联络决定通量、动能和和乐，以及书中四个开放问题，仍待原条件下推导。[原著四问](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [五步重叠指标](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch07-s02-lattice-weyl-and-taste-matching.md#L45)

Python 标准库脚本按 SHA-256 核对固定提交中的两份先验证书，再用整数与有理数复算分拆 Gram、短形式穷举、三角形轨道、各通量的直接应力、保向与反向基变换、零方向和乐与最小条件数所需的矩阵恒等式。实际核维数由上述解析证明和指标公式给出。在 replay 目录运行下列命令。[固定提交](https://github.com/the-omega-institute/trureturing-experiments/tree/74e4e30da23bff786ff160f495e13a66706b6b98/experiments/ch39-omega-research/replay) · [复算脚本](ch39-native-three-flavor-flux-orbits-kinetic-gap.py)

~~~sh
python3 -B ch39-native-three-flavor-flux-orbits-kinetic-gap.py
~~~
