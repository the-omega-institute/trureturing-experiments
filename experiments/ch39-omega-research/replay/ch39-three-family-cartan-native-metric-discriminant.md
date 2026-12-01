# 等权五步度量下的三手征零模与行列式平方类

在定向平直自旋四环面上，取 $SU(3)_F$ 基本表示的三条并行线丛，曲率常数、对易且总迹为零。单位立方度量允许总规范应力为零，且内部 Dirac 核恰有三个正手征零模，负手征核为空。书中等权五步符号给出的度量行列式属于有理平方类 $5$。这个平方类下，总应力为零的此类背景连非零总指标都无法实现。以下是书面推导与整数、有理数复算。

## 立方环面上的丛、和乐与零模

取 $T^4=\mathbb R^4/\mathbb Z^4$，$e^i=dx_i$，$E_i=\partial_{x_i}$，按 $e^{1234}$ 定向且令 $\int e^{1234}=1$。本文选 Dirac 手征标签使
$$
\operatorname{ind}D^+_a=n_a=\frac12\int z_a\wedge z_a,\qquad
c_1(L_a)=z_a .
$$
这是平直环面上的 Dirac 指标公式，$\widehat A(T^4)=1$。自旋结构与平坦扭转均保持该指标。取
$$
z_1=e^{12}+e^{13}+e^{14},\qquad
z_2=*z_1=e^{34}-e^{24}+e^{23},\qquad z_3=-z_1-z_2 .
$$
前两形式是秩二简单形式，$\int z_1\wedge z_2=3$。第三形式是自对偶且 $\int z_3^2=6$，因此线指标依次为 $(0,0,3)$。单线应力取 $T_{ij}(F)=F_{ik}F_j{}^k-\tfrac14 g_{ij}F_{kl}F^{kl}$，使用实曲率 $F=2\pi z$。简单形式 $F_1$ 与 $*F_1$ 占据互补的正交二平面，强度相同，故 $T(*F_1)=-T(F_1)$。一般实二形式也可在定向正交标架写成两个正交面积形式之和，Hodge 星互换其系数，同一应力恒等式成立。第三线单独零应力，三线相加为零。曲率是平行的，亦满足 $d_A*F=0$。

为固定磁性和扭转和乐的相位，在线 $L_a$ 的覆盖平凡化中取 $\nabla=d-iA_a$，写 $z_a=\sum_{i<j}z_{a,ij}e^{ij}$，并令
$$
A_a=2\pi\Bigl(\sum_{i<j}z_{a,ij}x_i\,dx_j+\eta_a\Bigr),\qquad
t_a(m,x)=\exp\Bigl(2\pi i\sum_{i<j}z_{a,ij} m_i x_j\Bigr).
$$
截面满足 $\psi(x+m)=t_a(m,x)\psi(x)$。整通量保证晶格余循环恒等式。$\sum_a z_a=\sum_a\eta_a=0$ 保证各过渡函数和联络行列式平凡，即 $L_3=(L_1\otimes L_2)^{-1}$ 的联络也由同一选取给出。取
$$
\eta_1=\eta_2=(e^1+e^2)/4,\qquad \eta_3=-(e^1+e^2)/2 .
$$
叠加的平坦和乐字符是 $W_1=W_2=\operatorname{diag}(i,i,-1)$，$W_3=W_4=I_3$，下标为四条坐标周期。每个字符的行列式均为一。这些是加在磁性联络上的平坦部分。

沿 $z_a$ 的积分零方向 $v$，直线周期的和乐为基点无关的
$$
\exp\left(2\pi i\left[\tfrac12\sum_{i<j}z_{a,ij}v_i v_j+\eta_a(v)\right]\right).
$$
这是沿线积分后除以末端过渡函数的结果，基点项为 $-z_a(v,x)=0$。第一线用 $v_1=E_2-E_3$，第二线用 $v_2=E_1$。两条周期的括号中磁性相位均为零，平坦相位均为 $1/4$。任一自旋结构仅附加 $0$ 或 $1/2$，故总相位到整数的距离恒为 $1/4$。同一组平坦字符适用于全部十六种自旋结构。

对平行曲率可在实定向正交标架取 $z=f e^{12}+h e^{34}$。平直扭曲 Weitzenböck 公式可写成
$$
D^2=\nabla^*\nabla-2\pi(f K_{12}+h K_{34}),\qquad
K_{ij}=i\,c(e^i)c(e^j).
$$
这里 $c(e^i)^2=-1$，两个 $K$ 是彼此对易的厄米对合，且手征算子取 $K_{12}K_{34}$。记 $\Pi_j=-i\nabla_j$。由 $[\Pi_1,\Pi_2]=2\pi i f$ 和 $\|(\Pi_1\pm i\Pi_2)\psi\|^2\ge0$，有 $\Pi_1^2+\Pi_2^2\ge 2\pi |f|$。另一对给出 $2\pi|h|$。这些是整体二次型不等式，依靠常向量场与度量相容联络，允许正交标架在晶格中的方向为无理数。每个非零磁平面的轨道下界足以抵消该平面可能的负自旋项。

- 对秩二线，剩下零曲率平面的动能下界。沿上面选出的闭轨，周期谱给出 $\nabla^*\nabla$ 中该单位方向的贡献至少 $(2\pi/4)^2/|v|^2$。故 $D_1^2\ge\pi^2/8$、$D_2^2\ge\pi^2/4$，两线两种手征都没有零模。
- 对第三线可取 $f=h=\sqrt3$，因为自对偶且 $|z_3|^2=6$。负手征块上的曲率项恒为零，动能至少 $4\pi\sqrt3$。因此 $\ker D_3^-=0$，指标公式给出 $\dim_\mathbb C\ker D_3^+=3$。相同的非零平方谱在两个手征块由 $D_3$ 配对，故这条线离零的平方谱也至少为 $4\pi\sqrt3$。更一般地，若 $fh>0$，负手征曲率项的绝对值至多 $2\pi|f-h|$，故该手征块至少为 $4\pi\min(|f|,|h|)>0$。

这给出完整内部核 $(\dim\ker D^+,\dim\ker D^-)=(3,0)$，且 $D^2$ 在立方见证的核正交补上至少为 $\pi^2/8$。这里的零模有三重数，集中在同一条味线。

## 零总应力固定通量平面的 Hodge 星

对任意正定度量设 $H=\Lambda^2T^*$，$H^\pm=\ker(*\mp1)$，$z_a^\pm$ 为两种投影。固定任意定向正交余标架。用 $e^{12}\pm e^{34},\,e^{13}\mp e^{24},\,e^{14}\pm e^{23}$ 作两组三元基。两组基的反对称矩阵 $B_i,C_j$ 彼此交换，每组各满足四元数乘法关系，所有 $B_i,C_j$ 均无迹，且 $\operatorname{tr}(B_iC_j)=0$。因此九个对称无迹矩阵 $-2B_iC_j$ 的 Frobenius 内积矩阵为 $16I_9$。对 $z=z^++z^-$，各纯块应力为零，混合应力正是这个映射作用于 $z^+\otimes z^-$。这是从 $H^+\otimes H^-$ 到对称无迹张量的同构，脚本独立逐个算出九个矩阵。故零总应力等价于
$$
\sum_{a=1}^3 z_a^+\otimes z_a^-=0 .
$$
颜色系数使用基本表示的迹内积。对任意 $u\in H^+,w\in H^-$，颜色向量 $(\langle z_a^+,u\rangle)_a$ 和 $(\langle z_a^-,w\rangle)_a$ 因此正交，两者均位于三维颜色空间的零和超平面。

令 $L:\mathbb R^2\longrightarrow H$ 的两列为 $z_1,z_2$，$P=L(\mathbb R^2)$，$L_\pm$ 为对应的 Hodge 投影，且令
$$
M=\begin{pmatrix}2&1\\1&2\end{pmatrix},\qquad
Q_{ab}=\int z_a\wedge z_b,\quad a,b\in\{1,2\}.
$$
消去第三列 $z_3=-z_1-z_2$ 后，上式成为 $L_+ M L_-^{\mathsf T}=0$。由于 $M$ 正定，$L_\pm M^{1/2}$ 的行空间正交。堆叠两块矩阵的秩等于两块秩之和，也等于 $\operatorname{rank}L$。而 $P$ 包含在其投影像的直和中，两者维数已相等，故 $P=\operatorname{im}L_+\oplus\operatorname{im}L_-$。因此 $P$ 对 Hodge 星不变，楔积限制在正、负块上分别正定、负定。此证明也涵盖零或一维的像。

当两列独立，定义列坐标中的 $S$ 使 $*L=LS$。取 $U_\pm=\operatorname{im}(L_\pm M^{1/2})^{\mathsf T}$。在系数基 $LM^{1/2}$ 中，$U_\pm$ 分别映到 $H^\pm$，因为另一块在其上消失。矩阵 $\widetilde Q=M^{1/2}QM^{1/2}$ 在这两个正交块上分别为正定、负定，故该系数基上的 Hodge 星为 $\operatorname{sign}(\widetilde Q)$。矩阵符号按实特征值给出绝对值为一的正负号。变回原列坐标得到
$$
S=M^{1/2}\operatorname{sign}(\widetilde Q)M^{-1/2}=\operatorname{sign}(MQ).
$$
若把 $(*z_1,*z_2)$ 写成作用在形式列数组的左矩阵，则取转置 $\operatorname{sign}(QM)$。不定平面有两个异号特征值，令 $\Delta=(\operatorname{tr}MQ)^2-4\det(MQ)>0$，按两个特征值线性插值得
$$
S=\frac{2MQ-(\operatorname{tr}MQ)I}{\sqrt\Delta}.
$$

## 三种分拆及有理度量

对所选有向周期基，度量矩阵 $g$ 有理且正定，体积系数是 $\sqrt d$，其中 $d=\det g$。若 $B$ 是六个二形式坐标基的楔积矩阵，则 $B^2=I$，由 $\alpha\wedge *\beta=\langle\alpha,\beta\rangle_g\,dV$ 得
$$
*=\sqrt d\,R,\qquad R=B\,\bigwedge^2 g^{-1}\in M_6(\mathbb Q).
$$
因为 $L$ 有整系数，取有理左逆可见 $S/\sqrt d$ 有理。若 $P$ 是纯自对偶平面，$S=I$，所以 $d$ 是有理平方。若 $P$ 是不定平面，$2MQ-(\operatorname{tr}MQ)I$ 是非零有理矩阵，故 $d\Delta$ 是有理平方。以 $\mathbb Q^\times/(\mathbb Q^\times)^2$ 表示即 $[d]=[\Delta]$。在不定情形，各星矩阵条目生成的数域为 $\mathbb Q(\sqrt\Delta)$。

无负手征零模要求每条线指标非负。总指标为三时，置换三条线后只有下表各行。由 $z_3=-z_1-z_2$ 有 $Q_{12}=n_3-n_1-n_2$。每行的 $Q$ 都非退化，所以各自必为独立两列。

| 线指标 | $Q$ | $MQ$ 的特征值 | 星矩阵的数域 | 必要的 $[\det g]$ |
|---|---|---|---|---|
| $(1,1,1)$ | $\begin{pmatrix}2&-1\\-1&2\end{pmatrix}$ | $3,3$ | $\mathbb Q$，纯自对偶 | $1$ |
| $(0,1,2)$ | $\begin{pmatrix}0&1\\1&2\end{pmatrix}$ | $3\pm2\sqrt3$ | $\mathbb Q(\sqrt3)$ | $3$ |
| $(0,0,3)$ | $\begin{pmatrix}0&3\\3&0\end{pmatrix}$ | $9,-3$ | $\mathbb Q$ | $1$ |

前一行的特征多项式判别式为零，取平方类的是度量行列式。后两行的特征判别式分别为 $48$ 与 $144$。分拆表给出必要条件，各平方类也有见证。这里的见证允许分别选定一个度量。

- $(1,1,1)$ 取 $g=A^{\mathsf T}A$，$A=\begin{pmatrix}1&0&0&0\\-1&1&0&0\\0&-1&1&0\\0&0&-1&2\end{pmatrix}$。从立方度量拉回 $e^{12}+e^{34}+e^{13}-e^{24}$ 与 $-e^{13}+e^{24}+e^{14}+e^{23}$，各除以二后仍整，且 $\det g=4$。三个线形式全自对偶且非零，因此每线恰有一个正手征零模。
- $(0,1,2)$ 取 $g=\operatorname{diag}(3,1,1,1)$，$z_1=e^{12},\,z_2=e^{12}+e^{34},\,z_3=-2e^{12}-e^{34}$。正交标架下，两种系数的平方和各为 $2$，故总应力为零。第一线沿 $E_3$ 加四分之一周平坦相位、第三线加其相反数、第二线保持原样。第一线两种手征均消失，后两线的两平面磁强度同号，Weitzenböck 下界排除负手征，故正手征重数为一及二。
- $(0,0,3)$ 由上述立方背景实现。

单位立方度量上，$(0,1,2)$ 已被平方类排除。对 $(1,1,1)$，任一自对偶整形式在上文三元自对偶基上的坐标为三个整数，其指标是坐标的平方和。指标一只可能是带符号的坐标单位向量，任两条这样的形式的楔积配对为偶数，无法达到该分拆要求的 $Q_{12}=-1$。因此 $(0,0,3)$ 也是单位立方度量唯一可实现的分拆。

若三条整通量共线且其中一条非零，可写作 $z_a=k_a z$，$z$ 是原始整二形式，$k_a$ 为整数且和为零。于是 $\sum n_a=\tfrac12\int z^2\sum k_a^2$ 为偶数，因为环面的二阶交配对为偶型，且 $\sum k_a^2\equiv\sum k_a=0\bmod2$。三线全零也给出总指标零。对于共线非零的应力抵消，$\sum k_a^2>0$ 还强制 $T(z)=0$，即该线是自对偶或反自对偶，故有理度量行列式须为平方。

### 平方类 5 的进一步限制

放开指标正负与总和，仍有 $\operatorname{tr}(MQ)=2(n_1+n_2+n_3)$。在不定平面上令 $a=n_1-n_2,\ b=n_2-n_3$，展开得到
$$
\Delta=16(a^2+ab+b^2).
$$
模 $5$ 时这个二次型只有 $(0,0)$ 一个零点。若 $b$ 不被 $5$ 整除，$a/b$ 将是判别式 $-3\equiv2\bmod5$ 的二次方程的根，然而 $2$ 是模 $5$ 的非平方。若 $b$ 能被 $5$ 整除，则 $a$ 亦然。除去 $a,b$ 的共同 $5$ 幂后，$v_5(\Delta)$ 因此是偶数，排除了平方类 $5$。零判别式只出现在三指标相等的情形，与不定平面的 $\Delta>0$ 不相容。纯手征平面或一维像则要求 $d$ 为平方。因此在有理度量的行列式属于平方类 $5$ 时，零总应力强制所有这些常数对角曲率为零。平坦扭转至多留下成对零模。

## 书中度量与公开五步符号

- 《量子计算的几何直觉》第 39 章 §11 采用正四维单纯形的五个步向定义自由重叠算子，并讨论均匀弱链双重态的逐动量手征配对与空间变化背景的净指数。第 39 章 §9 的 Regge 见证给出正四维单形的十条等长棱、铰链面积与二面角。[§11 的三锥及局域闭合五链](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#L618) · [§9 的正四维单形](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s09-unified-arc-forces-and-planck-convergence.md#L357)
- 《Ω 统一》§7.2.2 明定 $g=I_4-J_4/5$ 为常数通量和五步重叠核的共同度量。第十章也用它作周期 Freudenthal–Kuhn Regge 剖分的平直背景，另有一节通过共享四面体定义五正则对偶图。该图的邻接算子只给出组合传播关系。正则度本身无法指定晶格周期基上的 Gram。[五步核](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch07-s02-lattice-weyl-and-taste-matching.md#L45) · [Regge 背景与对偶图](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch10-regge-gravity-and-spin2.md)
- 公开五步 Wilson 符号取 $E=(I_4;-\mathbf1^\mathsf T)$，步向 $v_a=\widetilde e_a-\mathbf1/5$ 位于 $\mathbb R^5$ 的零和超平面。相位角是 $\theta=Ek$，其中 $k_i$ 是对四个独立周期取值的余动量角。自由符号的 Wilson 部分为 $5-\sum_a\cos\theta_a$，Clifford 向量为 $s=\sum_a v_a\sin\theta_a$。$V=(v_1,\ldots,v_5)$ 满足 $V^{\mathsf T}V=I_5-J_5/5$，且 $E^\mathsf T\mathbf1=0$。因此在任一同相自由锥 $q=0,\pm2\pi/5$ 处，$|\delta s|^2=\cos^2q\,k^\mathsf T E^\mathsf T E k$。重叠归一化只再乘正标量。等边权标量动能 $2\sum_a(1-\cos\theta_a)$ 的二阶项也给 $E^\mathsf T E=I_4+J_4$。两者都是作用在余动量上的逆度量 $g^{-1}$，归一化后给同一协变 Gram $g=I_4-J_4/5$。[固定公开符号与余动量二次型](Ω复算说明.md#L2446) · [五步 Gram 复算](ch39-simplex-overlap.py) · [实际双钟背景的相位约束](五步弱联络的方环读数与零模球面分类.md#L78)
- 正四维单形的单位棱若取自同一顶点，四条棱的互夹余弦是 $+1/2$，故原始欧氏棱基的 Gram 为 $(I_4+J_4)/2$。五条等权步向本身可视为重心到五个顶点的向量，互夹余弦为 $-1/4$，前四条在本文约定的单位下给书中 $I_4-J_4/5$。两套周期基各自形成可选的平坦环面输入。实际五步平移符号指定了后一种协变 Gram。周期格、主单形棱和对偶邻接各有自己的定义。

| 矩阵 | $\det$ | 有理平方类 |
|---|---:|---:|
| 五步动能逆度量 $I_4+J_4$ | $5$ | $5$ |
| 五步协变 Gram $I_4-J_4/5$ | $1/5$ | $5$ |
| 单位原始棱 Gram $(I_4+J_4)/2$ | $5/16$ | $5$ |
| 单位原始棱的倒易 Gram $2(I_4-J_4/5)$ | $16/5$ | $5$ |

有理周期基变换把行列式乘一个有理平方，取逆也保持平方类。Hodge 星在四维中间次数上对共形缩放不变。用实正交坐标把某一平直 Gram 写成 $I_4$ 时，周期格也会一起改变。把度量换成 $I_4$ 并继续使用同一整周期基，才是本文立方见证的输入。仅给五条链的邻接或任意重配动能权也不能固定上述 Gram。

## 第二陈数和谱隙的适用范围

对 $E=L_1\oplus L_2\oplus L_3$，有 $c_2(E)=\sum_{a<b}z_a z_b=-\tfrac12\sum_a z_a^2$，因此总指标 $+3$ 对应 $\langle c_2(E),[T^4]\rangle=-3$。立方见证给出了指定内部扭曲 Dirac 算子在固定环面上的非零谱下界。拓扑荷只固定指标，重场质量算子、Wilson 调节核、五步格点重叠算子的准确零模数和相互作用外尔测度各需自己的谱或测度分析。书中指定光滑区间的五步重叠指标有三锥因子并采用其自身手征符号，典型公式为 $-3\operatorname{Pf}(C)$，这里计算的是单个连续自旋 Dirac 算子的 $\operatorname{Pf}(C)$。曲率在立方见证中平行，但带非零通量的周期势需要过渡函数，书中逐动量的常链配对另有平移不变有限格假设。[书中五步重叠指标](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch07-s02-lattice-weyl-and-taste-matching.md)

分拆表采用全局三条并行线丛，允许每条线同时有自对偶和反自对偶分量。平方类 $5$ 的排除还适用于协变常数的对易曲率带有重复颜色本征值的情形。并行输运保留各共同曲率本征子丛。若本征值彼此不同，三个子丛就是三条线。若重数为二和一，两块实曲率可写成 $2\pi z I_2$ 和 $-4\pi z$，其中 $2z$ 是秩二块的行列式类，故 $z$ 有理。总应力正比于 $6T(z)$。若 $z\neq0$，零应力要求 $z$ 自对偶或反自对偶，从而要求有理平方行列式。三重本征值由无迹条件直接给出零曲率。任意非对易 Yang–Mills 背景超出该域。把三个内部零模用作物理三代仍须指定约化、其他物质表示和共同主联络动力学。第 39 章四问仍开放。[第二问的现行验收范围](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#L92)

## 固定输入与复算

在本目录运行 Python 3 标准库脚本。它用有理数运算核对九个混合应力分量、三组见证的楔积和应力、Hodge 星归一、所有自旋结构的零方向相位、分拆判别式、模 $5$ 判据及五步 Gram。谱的解析部分来自上面的 Weitzenböck 不等式、手征配对和指标公式。[复算脚本](ch39-three-family-cartan-native-metric-discriminant.py)

~~~sh
python3 -B ch39-three-family-cartan-native-metric-discriminant.py
~~~

公开实验的目录以提交 `dddaba37956408cc6e5f5a03acb78468a88f294a` 为准，五步自由符号取 `622e8a24531a945b35afcdef3ebd14f8c6d071e6` 的原说明，五步 Gram 与光滑通量证书取 `ba0ac9539cdb641744054bf3a0398494f4cba1c8`，双钟动量约束取 `ce88cb69819ea3ce21d8a70f4b26b79e8feccdf9`。书中引文均固定在 `19b800373421b28780bf33457a2c5287b80a2628`。[公开实验目录](../README.md) · [光滑磁通证书](ch39-smooth-flux-index.py)

复算退出码为 `0`，标准错误为空。标准输出为 1215 字节，含末尾换行，SHA-256 为 `2f022bf23329302476a9080e4d75ff18cef5d09d71e9b0c100882e1cb805f053`。
