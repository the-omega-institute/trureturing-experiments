# 横向三挠平移的 Heisenberg 提升与三个手征零模

固定全纯三盖 $h:C_{g=3}\to E$，记 $A=\widehat E$ 和 $X=C\times A$。在单条全纯物质线的整通量族 $f=kc+m\alpha+n\beta$ 上，$G=A[3]$ 有保持联络的投影提升，当且仅当 $3\mid k,n$ 且所用的实际曲率在 $G$ 下不变。对每个满足整除条件的线丛，均能选到这样的 Chern 联络。中心交换子的指数为 $n/3\bmod 3$，所以普通下降要求 $9\mid n$。取 $(k,m,n)=(3,8,3)$ 并选指定的平坦扭曲，可在同一 Chern 联络上得到紧欧氏 Einstein–Maxwell 鞍点及完整物理手征核 $(3,0)$。

纵向三盖上的三循环按三个一维字符作用。横向三挠平移在下述模型中则有非平凡中心交换子，三个零模共同承载一个三维不可约表示。[纵向三盖的反射与字符](ch39-three-cover-flavor-reflection.md) · [两钟相乘](ch39-clock-multiplication-and-flux.md) · [单位混合通量的剪切鞍点](ch39-three-mode-kaehler-gravity-obstruction.md)

## 全纯线和实际联络上的提升

令 $p,q$ 是两个投影，$\alpha,\beta$ 是两因子的面积一类的拉回，$P_h=(h,\mathrm{id})^*\mathcal P$ 来自规一化 Poincaré 线，$c=c_1(P_h)$。取

$$
L=P_h^{\otimes k}\otimes p^*M\otimes q^*N,\qquad
\deg M=m,\quad \deg N=n.
$$

同类的任意平坦扭曲可并入 $M,N$，因为乘积的 $\operatorname{Pic}^0$ 是两因子的 $\operatorname{Pic}^0$ 之积。对 $t_a(x,y)=(x,y+a)$，二可加性及椭圆的平方定理给出

$$
t_a^*L\otimes L^{-1}
\simeq p^*h^*\mathcal P_{ka}\otimes q^*(t_a^*N\otimes N^{-1}).
$$

在 $A\to\operatorname{Pic}^0(A)$ 的主极化约定 $a\mapsto t_a^*\mathcal O_A(0)\otimes\mathcal O_A(0)^{-1}$ 下，横向因子对应 $na$。分别限制到两个切片可单独读出两个因子。若 $h^*D\simeq\mathcal O_C$，则 $\operatorname{Nm}_h h^*D=D^3$ 给 $D^3\simeq\mathcal O_E$。非平凡的此类 $D$ 给出连通的三阶酉字符覆盖 $E'\to E$。由于拉回字符平凡，$h$ 提升到 $E'$，其提升度数为一，迫使 $C\simeq E'$ 具有亏格一。故 $h^*$ 单射。于是 $t_a$ 有全纯提升恰当 $ka=na=0$。任一非零三挠元已强制 $3\mid k,n$，两条独立生成元同时提升的条件相同。原 $k=1$ 连单个非零三挠平移都没有此种提升。[全纯三盖的纵向字符证明](ch39-saddle-longitudinal-holonomy.md) · [Birkenhake–Lange，极化与 theta 群](https://doi.org/10.1007/978-3-662-06307-1)

设 $\nabla^2=-iF$ 是给定 Hermitian 度量的 Chern 联络。酉保联络提升要求 $t_a^*F=F$。若曲率不变且全纯提升存在，沿提升拉回的 Hermitian 度量与原度量的比值，其对数在紧连通 $X$ 上为实 pluriharmonic 函数，因而为常数。重标定提升后它是酉同构，由 Chern 联络的唯一性保持 $\nabla$。每个满足整除条件的全纯线都可用不变曲率。给任意 Hermitian 度量，从九个同构拉回的度量取几何平均，所得 Chern 曲率是九个曲率的平均。对已经给定的不变度量，实际 Maxwell 调和曲率也自动不变，因为 $t_a$ 是同位于恒等的等距变换，且调和代表唯一。任意 Hermitian 度量上的整除条件单独不足，例如用横向周期坐标 $u$ 的 $\cos(2\pi u)$ 作非零度量势，会使原有不变曲率受到非三挠不变的扰动。

各酉提升的差为常数 $U(1)$，所以选择每个 $a$ 的提升后，乘法至多差中心相位。普通等变还要求这些相位可由重标定全部消去。

## 中心交换子、下降与净指标

在一条横向纤维上，$L$ 的限制是横向次数 $n$ 的线，混合因子在纤维上只加平坦扭曲。全局交换子覆盖恒等、在 $X$ 上为常数，可在这条纤维计算。用定向周期一坐标 $(u,v)$，次数 $n$ 的恒曲率模型在普遍覆盖上取连接 $d-2\pi i n u\,dv$。单位 $u$ 平移的纤维因子是 $\exp(2\pi i n v)$，单位 $v$ 平移的因子是一。沿 $u,v$ 各三分之一的提升可分别取

$$
U:(u,v,z)\mapsto (u+\tfrac13,v,e^{2\pi i n v/3}z),\qquad
V:(u,v,z)\mapsto (u,v+\tfrac13,z).
$$

当 $3\mid n$ 时，两者与格点识别相容并保联络。先作 $V$ 再作 $U$ 与反序相较，多出 $\exp(2\pi i n/9)$。任意平坦部分只给生成元的常数相位。该计算也适用于其他符合条件的 Chern 联络，因为全纯提升的交换子只依赖线丛。令 $\zeta=e^{2\pi i/3}$，用有序生成元的整数坐标表示 $a,b\in \mathbb F_3^2$，则

$$
[U,V]=\zeta^\ell,\qquad
e_L(a,b)=\zeta^{\ell\det(a,b)},\qquad \ell=n/3\bmod 3.
$$

交换两生成元取逆。若 $\ell=0$，可把两个对易提升各自重标定至三次方为一，得到普通等变结构。若 $\ell\ne0$，重标定无法改动交换子。可把生成元各自重标定至三次方为一，此时它们与 $\zeta I$ 生成 27 阶有限 Heisenberg 群。允许所有酉相位时得到其中心 $U(1)$ 扩张。

普通等变线沿自由作用下降到 $X/G$，识别商映射为 $1_C\times[3]_A$。商映射拉回保持 $\alpha$，把 $\beta,c$ 分别乘 $9,3$，与普通等变条件 $3\mid k,9\mid n$ 相符。对实曲率约定 $[F/(2\pi)]=f$，复定向下 $\alpha\beta=1$、$c^2=-6$，其余基元配对为零。混合项的 $-6$ 来自椭圆积的庞加莱平方 $-2$ 乘盖度三。两曲线切丛的第一庞特里亚金类都为零，其拉回直和也有 $p_1=0$。故复定向自旋 Dirac 指标为 $f^2/2=mn-3k^2$。沿用原壳反于复定向的物理手征约定，精确整数条件为

$$
I=3k^2-mn,\qquad
k=3r,\ n=3s\ \Longrightarrow\ I=3(9r^2-ms).
$$

普通下降时 $s\in3\mathbb Z$ 且 $I\in9\mathbb Z$。原始中心字符下 $s\notin3\mathbb Z$，允许 $I=3$，精确条件是 $ms=9r^2-1$。例如 $r=s=1$ 强制 $m=8$。同一原始交换子下若改取 $m=9$，指标为零。因此有限群约束的是重数的整除性，净三还需要指定通量。[有限平坦下降](https://stacks.math.columbia.edu/tag/023R) · [原有杯积与手征约定](ch39-three-mode-kaehler-gravity-obstruction.md)

## 剪切、指定平坦扭曲与全部镜像情形

以主极化把 $h(x)$ 视为 $A$ 上的点，取加号使规一化 $P_h$ 对应加法的混合项。令 $T(x,y)=(x,y+h(x))$，于是

$$
T^*\alpha=\alpha,\qquad T^*\beta=\beta+c+3\alpha.
$$

在剪切前乘积上选次数 $-1$ 的纵向线 $M_{-1}$ 和次数 $3$ 的横向线 $N_3$。取

$$
L=T^*(p^*M_{-1}\otimes q^*N_3),\qquad
c_1(L)=-\alpha+3(\beta+c+3\alpha)=3c+8\alpha+3\beta .
$$

这是全纯线的实际构造。对 $N_3=\mathcal O_A(3[0])$ 由平方定理也得 $L\simeq P_h^{\otimes3}\otimes p^*(M_{-1}\otimes h^*N_3)\otimes q^*N_3$。同类其他全纯线在剪切前仅差两因子的平坦扭曲。$T$ 与所有横向平移对易。

在剪切前坐标选纵向自旋线 $S^2\simeq K_C$，横向自旋线 $\eta^2\simeq\mathcal O_A$。所有自旋线皆为这种乘积并可沿 $T$ 搬运。令 $x_0$ 是原循环三盖一个全分歧点，给任意非零 $a\in A[3]$ 取

$$
D_0=\mathcal O_C(x_0)\otimes h^*\mathcal P_a,\qquad
M_{-1}=D_0\otimes S^{-1}.
$$

若次数一的 $D_0$ 有截面，就有 $D_0\simeq\mathcal O_C(x)$ 对某点 $x$。取范数给 $\mathcal O_E(h(x))\simeq\mathcal O_E(h(x_0))$，因为 $\mathcal P_a^3\simeq\mathcal O_E$。椭圆的次数一除子类辨识点，故 $h(x)=h(x_0)$。全分歧纤维只有 $x_0$，导致 $h^*\mathcal P_a$ 平凡，与单射及 $a\ne0$ 矛盾。八个非零三挠选择都给出无截面的 $D_0$。即使只假设三盖而未选全分歧点，给定任意 $x_0$ 后也至多有三个三挠选择能有截面，因为 $h^{-1}(h(x_0))$ 最多三个点。若还需要纵向旋转相容的选择，可取先前给出的 $S=\mathcal O_C(P'+Q')$ 并令 $x_0=P'$。[原三盖的分歧点与自旋线](ch39-shell-three-unpaired-zero-modes.md#显式分歧模型与三种旋转字符)

对任意固定自旋及平坦扭曲，设剪切前的纵向有效计算线为 $D=S\otimes M_{-1}\otimes\xi$，其中 $\xi$ 是纵向平线。因为 $\deg D=1$，其截面数 $d=h^0(C,D)$ 只能为零或一。两个独立截面会给出度数至多一的非常值映射到 $\mathbb P^1$，与亏格三矛盾。Riemann–Roch 给 $h^1(C,D)=d+1$。横向线 $N_3\otimes\eta$ 加任意横向平线后仍有 $(h^0,h^1)=(3,0)$。Künneth 公式给 $X$ 上的 Dolbeault 维数 $(3d,3(d+1),0)$。Kähler 自旋 Dirac 算子是自旋线扭曲的 $\sqrt2(\bar\partial+\bar\partial^*)$。沿原物理取向读出

$$
(\dim\ker D_{\mathrm{phys}}^+,\dim\ker D_{\mathrm{phys}}^-)
=\begin{cases}
(3,0),&D\not\simeq\mathcal O_C(x)\text{ 对所有 }x\in C,\\
(6,3),&D\simeq\mathcal O_C(x)\text{ 对某个 }x\in C.
\end{cases}
$$

故任一纵向自旋下，出现镜像的平坦扭曲正是 $\operatorname{Pic}^0(C)$ 中 Abel 曲线的一个平移，复余维二。若固定一条规范线而遍历全部自旋，在剪切前坐标逐一检查 $S\otimes M_{-1}$ 是否落在 $\{\mathcal O_C(x)\}$ 即可。横向的四种自旋及任意横向平线均不改变这一判定。也可选纵向平线躲开全部 64 条自旋对应的 Abel 曲线，使所有 256 种自旋皆无镜像。保持指定 $S$ 时，上述 $D_0$ 给 $(3,0)$，把其三挠扭曲取为零则给 $(6,3)$，两种情形的规范曲率一致。[Lawson–Michelsohn，自旋 Dirac 算子](https://doi.org/10.1515/9781400883912) · [Stacks Project，曲线 Riemann–Roch](https://stacks.math.columbia.edu/tag/0BS6)

## 同一 Chern 联络的紧欧氏鞍点

在剪切前选面积 $B_C,B_A$ 的纵向常负曲率和横向平坦度量，面积形式为 $\sigma_C,\sigma_A$。对两条线的 Hermitian 度量作 Poisson 调整，取它们的常密度 Chern 联络。单条外积规范线的曲率为

$$
F'=s_C\sigma_C+s_A\sigma_A,\qquad
s_C=-2\pi/B_C,\quad s_A=6\pi/B_A.
$$

两面积形式平行，故 $dF'=d{*}F'=0$。按先前欧氏作用的约定，$\kappa=8\pi G_{\mathrm N}/e^2>0$。两个 Ricci 本征值分别是 $-8\pi/B_C,0$，应力本征值是 $\pm(s_C^2-s_A^2)/2$，各重二。代入 $\operatorname{Ric}=\Lambda g+\kappa T_F$ 给出

$$
\Lambda=-\frac{4\pi}{B_C},\qquad
\frac{9}{B_A^2}=\frac{1}{B_C^2}+\frac{2}{\pi\kappa B_C}.
$$

给定 $\kappa,B_C>0$，右式唯一决定正的 $B_A$。同时沿 $T$ 拉回乘积度量和外积规范联络，取 $F=T^*F'$。此曲率既是 Maxwell 源，也是单位荷 Dirac 扭曲线 $L$ 的实际 Chern 曲率。半典范自旋线仍按拉回度量取得其自旋联络。横向平移保持度量和 $F$。剪切前的横向自旋线满足 $[3]^*\eta\simeq\eta$，因为 $\eta$ 是二挠线。取商上自旋的拉回可让横向平移保持自旋平方同构和自旋联络，给出普通提升。因此物理 Dirac 算子与提升对易，规范中心交换子原样作用于零模。平坦扭曲保持 $F$ 及这组场方程，镜像判据依旧由上面的 $D$ 给出。

原坐标的横向纤维面积是 $B_A$，原纵切片是剪切前的图 $y+h(x)$，诱导面积为 $B_C+3B_A$，在该切片的规范通量为 $(-1+3\cdot3)2\pi=8(2\pi)$。选 $\kappa=1$ 和 $B_C/(2\pi)=B_A/(2\pi)=2$，得到 $s_C=-1/2,s_A=3/2,\Lambda=-1$。在此归一化下 $R=-4$，两 Ricci 本征值为 $(-2,0)$，$\int_X F\wedge *F/(2\pi)^2=10$，鞍点作用除以 $4\pi^2/e^2$ 为 $9$。这些常数用来精确复算面积和应力。[欧氏作用及符号](ch39-three-mode-einstein-maxwell.md) · [同一场的剪切鞍点原型](ch39-three-mode-kaehler-gravity-obstruction.md)

## 零模上的 Weyl 矩阵与质量平方

在无镜像见证中，纵向 $H^1(C,D_0)$ 是一维，横向 $H^0(A,N_3\otimes\eta)$ 是三维。选定相位后，令 $e_j$ 为从 $U$ 的单位特征值向量沿 $V$ 生成的有序基，$j\in\mathbb F_3$。取 $Ue_j=\zeta^j e_j,\ Ve_j=e_{j+1}$，则

$$
U=\begin{pmatrix}1&0&0\\0&\zeta&0\\0&0&\zeta^2\end{pmatrix},\qquad
V=\begin{pmatrix}0&0&1\\1&0&0\\0&1&0\end{pmatrix},\qquad UV=\zeta VU .
$$

在任一有限维酉表示上，若 $UV=\zeta^\ell VU$ 且 $\ell\ne0$，$V$ 按长度三的循环置换 $U$ 的特征子空间。各循环三维副本都不可约，因为与 $U$ 对易的算子在该基上为对角，与 $V$ 对易又迫使三个对角元相等。故两手征维数各自都是三的倍数。复算用 $W_{a,b}=V^bU^a$ 的正规序，得到乘法相位 $\zeta^{\ell a b'}$，并逐项比较曲率交换子。

若 Yukawa 真空对这同一横向有限群保持精确协变，使质量映射 $Y$ 从右空间到左三重态且 $YY^\dagger$ 与两个左生成元对易，则 $YY^\dagger=\lambda I_3$，$\lambda\ge0$。中性真空下的等变 Yukawa 映射满足该条件，抵消后仅余一维酉字符的变换也会在 $YY^\dagger$ 中消失。对完全保持该群的独立三重态，非零质量仍简并。观测的非简并谱要求另外给出对称性约束如何放宽或如何引入更多态。

## 复算与物理边界

在本目录运行标准库入口。

~~~sh
python3 -ISB ch39-finite-heisenberg-three-mode.py
~~~

脚本核对 $81$ 个模九余类、$6859$ 个带符号整数通量输入、每个中心指数的 $729$ 个有限群乘积，以及剪切陈数、两手征维数公式和有理鞍点输入。全纯线同构、三挠扭曲的无截面证明和一般面积存在性由上面的论证给出。[精确复算](ch39-finite-heisenberg-three-mode.py)

这份附加模型采用 $k=3$ 及原切片非零通量 $m=8$。原 $k=1$ 仍受横向提升障碍，其纵向三循环继续只给三种一维字符。把附加模型用于第 39 章第二问和第四问，仍需从原作用导出混合刻度、面通量、平坦选择及破简并的 Yukawa，且需将紧欧氏负 $\Lambda$ 鞍点连到物理洛伦兹引力。原壳状态的物理三代和原四问仍开放。[书中四问总账](https://github.com/the-omega-institute/trureturing-books/blob/55c02ced587b4e5c4e1603e5fa61f6c19d5bdb66/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#L11)
