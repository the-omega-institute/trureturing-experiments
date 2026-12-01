# 四带四元数 Berry 联络的平坦环面 Einstein–Yang–Mills 障碍

在闭定向光滑四环面上，固定带平直环境联络 $d$ 的平凡丛 $\mathbb H^2$。令 $P$ 为任意光滑四元数秩一正交投影，把 $E=\operatorname{im}P$ 的 Berry 联络 $\nabla=P\,d$ 作为唯一的 $SU(2)_F=\operatorname{Sp}(1)$ 场。经典无源欧氏 Einstein–Yang–Mills 方程在 $\Lambda=0$、$\kappa>0$ 时要求度量平坦，而且要求 $P$ 对应的映射 $f:T^4\to\mathbb H P^1$ 处处有 $\operatorname{rank}df\le1$。反过来，平坦度量和满足这个秩限制的投影给出解，曲率恒为零。因而全部非零第二陈数均被排除。这个书面证明把第二问的净手征指标和第四问的引力场方程放在同一指定模型里检验。 [原 §33.9](https://github.com/the-omega-institute/trureturing-books/blob/01da22c293acfa3501a8a8265c5588a20232948d/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [第二问](https://github.com/the-omega-institute/trureturing-books/blob/01da22c293acfa3501a8a8265c5588a20232948d/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q2-interacting-chiral-lattice) · [第四问](https://github.com/the-omega-institute/trureturing-books/blob/01da22c293acfa3501a8a8265c5588a20232948d/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q4-lorentzian-gravity-and-dark-energy)

## 场方程与任意平坦度量

取纤维内积 $\langle X,Y\rangle=-\tfrac12\operatorname{tr}_{\mathbb C^2}(XY)$。杨–米尔斯耦合常数吸收到 $\kappa$。在正交标架中，方程及应力为

$$
\begin{aligned}
d_A F_A&=0,\qquad d_A\star_g F_A=0,\\
\operatorname{Ric}_g-\tfrac12 R_g g+\Lambda g&=\kappa T,\\
T_{ij}&=\sum_k\langle F_{ik},F_{jk}\rangle
-\tfrac14\delta_{ij}\sum_{k,l}\langle F_{kl},F_{kl}\rangle .
\end{aligned}
$$

四维的 $T$ 无迹，故 $R_g=4\Lambda=0$。四环面排除处处正标量曲率。小曲率扭曲证明取坐标周期 $N$ 的有限覆盖和实曲率 $2\pi N^{-2}(dx^{12}+dx^{34})$ 的线丛。其 Dirac 指标为一，扭曲 Lichnerowicz 公式的曲率项一致为 $O(N^{-2})$。若原度量有正的标量曲率下界，则充分大覆盖上的两个手征核均为零，矛盾。现在若 $R_g=0$ 且 $\operatorname{Ric}_g\not\equiv0$，令 $m>0$ 是 $|\operatorname{Ric}_g|^2$ 的体积平均。解 $\Delta h=(|\operatorname{Ric}_g|^2-m)/3$，其中 $\Delta=\operatorname{div}\operatorname{grad}$。由缩并 Bianchi 恒等式，沿 $-\operatorname{Ric}_g+hg$ 的标量曲率一阶变分为 $|\operatorname{Ric}_g|^2-3\Delta h=m$。紧致性使足够小的正时间产生处处正标量曲率，再次矛盾。故 $\operatorname{Ric}_g=0$。Bochner 恒等式和 $b_1=4$ 给出全局平行正交余标架，因此 $g$ 平坦，Einstein 方程随即给出 $T=0$。 [四环面 Maxwell 证书的标量曲率证明](ch39-three-family-torus-einstein-maxwell-source.md) · [Gromov–Lawson，Publ. Math. IHÉS 58 (1983), 83–196](https://www.numdam.org/item/PMIHES_1983__58__83_0/)

平行余标架提升后积分成完备万有覆盖上的欧氏坐标，甲板变换保持每一条余标架，故以满秩格 $\Gamma$ 平移作用。以下用 $\mathbb R^4/\Gamma$ 表示这个度量环面。原环面坐标可以是任意光滑坐标，平移格也无需正交或等长。

## 重言四元数线和 BPST 曲率

四元数秩一正交投影等价于 $\mathbb H^2$ 中的一条右四元数线。于是 $E=f^*\mathcal H$，其中 $\mathcal H$ 是 $\mathbb H P^1$ 的重言丛。用 $q=x_1+x_2\mathbf i+x_3\mathbf j+x_4\mathbf k$ 作仿射图。令 $D=1+|q|^2$，取单位框

$$
u=\frac{(1,q)^{\mathsf T}}{\sqrt D},\qquad
v=\frac{(-\bar q,1)^{\mathsf T}}{\sqrt D}.
$$

重言联络的一形式为 $u^\dagger du=\operatorname{Im}(\bar q\,dq)/D$。因 $v^\dagger du=dq/D$，其曲率为

$$
\mathcal F=du^\dagger(I-uu^\dagger)\wedge du
          =\frac{d\bar q\wedge dq}{D^2}.
$$

逆球极投影 $q\mapsto (2q,1-|q|^2)/D$ 将仿射图识别为单位圆四球面去掉南极。取 $\theta^i=2\,dx_i/D$，以北极的前四个坐标为正向，记 $\theta^{ij}=\theta^i\wedge\theta^j$。于是

$$
\mathcal F=\tfrac12\big[
\mathbf i(\theta^{12}-\theta^{34})+
\mathbf j(\theta^{13}+\theta^{24})+
\mathbf k(\theta^{14}-\theta^{23})\big].
$$

三个二形式各有范数 $\sqrt{2}$，除以 $\sqrt{2}$ 即为正交归一的反自对偶基。曲率来自光滑投影联络，可在另一图中按局部框的共轭变换延拓。换目标取向即交换对偶符号。这是单位荷重言 BPST 联络的一个规范。 [Belavin–Polyakov–Schwartz–Tyupkin，Phys. Lett. B 59 (1975), 85–87](https://doi.org/10.1016/0370-2693(75)90163-X)

以反厄米曲率记 $c_2(E)=[\operatorname{tr}_{\mathbb C^2}(F_A\wedge F_A)/(8\pi^2)]$。上式给 $\operatorname{tr}_{\mathbb C^2}(\mathcal F\wedge\mathcal F)=3\,dV_{S^4}$，而单位圆四球面的体积为 $8\pi^2/3$。故

$$
F_A=f^*\mathcal F,\qquad
\langle c_2(E),[T^4]\rangle=\deg f,\qquad
\operatorname{tr}(F_A\wedge F_A)=3f^*dV_{S^4}.
$$

非零荷至少要求一个满秩点。局部 $SU(2)_F$ 框的变换共轭曲率，在伴随三维空间中作正交旋转，保留应力、第二陈数及对偶性。这里固定四元数结构和环境联络。若更换环境框，同时变换 $d$ 的联络表达式，所得几何对象相同。只旋转 $P$ 而保持环境联络为原来的 $d$，可以改变 Berry 联络，仍属于此处量化的投影族。

## 对偶分支中的共形延拓

在满秩点，用两边的定向正交标架作奇异值分解，记带符号对角元为 $a_1,\ldots,a_4$，奇异值为 $|a_i|>0$。拉回三个基二形式后，若它们在源端同为自对偶或同为反自对偶，比较互补坐标平面的系数绝对值得

$$
 |a_1a_2|=|a_3a_4|,\qquad
 |a_1a_3|=|a_2a_4|,\qquad
 |a_1a_4|=|a_2a_3|.
$$

于是四个奇异值相等，$df$ 共形，允许反向。源端取向固定时，目标的反自对偶性在 $df$ 保向处保持，在反向处交换。任一对偶分支给零应力，Bianchi 恒等式也给出无源杨–米尔斯方程。

设 $U$ 是提升 $\widetilde f:\mathbb R^4\to S^4$ 的满秩集的一个连通分支，且其上每点都共形。四维 Liouville 定理给出一个球面 Möbius 变换 $M$，使 $\widetilde f=M|_U$，其中先把源 $\mathbb R^4$ 视为去掉无穷远点的球面。反向的情形包含一个正交反射。局部公式可由平坦性直接得到。在目标的球极图中，共形局部微分同胚将欧氏度量拉回为 $e^{2\varphi}\delta$。两边度量都平坦，故 Schouten 张量的共形变换公式给

$$
0=-D^2\varphi+d\varphi\otimes d\varphi-\tfrac12|D\varphi|^2\delta .
$$

令 $u_0=e^{-\varphi}>0$，得 $D^2u_0=(|Du_0|^2/2u_0)\delta$。对角元的共同值在每个方向的导数都为零，因为可取另一方向的对角元再交换混合偏导。故局部 $u_0=A|x|^2+b\cdot x+c$，并且 $A\ge0$、$4Ac=|b|^2$。若 $A=0$，共形因子恒定，局部映射为相似变换。若 $A>0$，则 $u_0=A|x-p|^2$，作反演 $x\mapsto (x-p)/|x-p|^2$ 后也化为局部相似变换。恒定因子的结论由欧氏局部等距保持平直联络得到。每个局部表达都延拓为球面上的 Möbius 变换。它们是实解析的，在非空开集上一致即全局一致，连通性因此给出 $U$ 上的同一个 $M$。

若 $p\in\partial U$ 是有限点，嵌入 $S^4\subset\mathbb R^5$ 比较 $\widetilde f$ 与 $M$ 的值和一阶导数。二者沿 $U$ 相等，连续性使它们在 $p$ 也相等。球面上的 $M$ 在每点微分可逆，包括落在目标球极图之外的点。因此 $p$ 有一个连通满秩邻域与 $U$ 相交，于是 $p\in U$，矛盾。非空的 $U$ 只能是整个 $\mathbb R^4$。$M$ 限制在 $\mathbb R^4$ 上仍单射，而 $\widetilde f$ 对每个 $\Gamma$ 平移周期，故这样的满秩分支不存在。由此排除非零荷的自对偶和反自对偶分支。

## 任意对偶性的零应力

在一点用奇异值分解，记 $\lambda_i=a_i^2$。目标曲率三元组中，每个坐标二平面恰出现一次，其系数为 $\pm1/2$。因此 $\sum_\alpha |F^\alpha_{ij}|^2=\lambda_i\lambda_j/4$（$i\ne j$）。对 $i\ne j$，固定共同指标 $k$ 后，两个非零的 $ik$ 和 $jk$ 平面分属不同的互补对，故收缩的非对角元为零。于是

$$
4T_{ii}=\lambda_i\sum_{j\ne i}\lambda_j-\tfrac12\sum_{p<q}\lambda_p\lambda_q,\qquad
4(T_{ii}-T_{jj})=(\lambda_i-\lambda_j)\!\sum_{k\ne i,j}\lambda_k .
$$

满秩时，零应力使任意两项 $\lambda_i,\lambda_j$ 相等，立即得到共形性。秩二或秩三时，取一项正和一项零，剩下的两项至少还有一项正，故应力非零。秩零或秩一时，拉回的全部二形式为零。四个奇异值相等时应力也为零。在任意源正交标架，设 $G=(df)^*df$，同一公式写成

$$
4T=(\operatorname{tr}G)G-G^2
-\tfrac14\big[(\operatorname{tr}G)^2-\operatorname{tr}(G^2)\big]I .
$$

平坦度量和零应力使每个满秩点都满足上一节的共形延拓前提。满秩点不存在，秩二和三也被应力排除，故 $F_A=0$。这证明开头的充要条件。排除过程只需 Einstein 方程，零曲率自动满足余下的无源方程。

对一般 $SU(2)$ 曲率，零应力可以来自不同李代数方向。取一点处的二形式 $\mathbf i(e^{12}+e^{34})+\mathbf j(e^{12}-e^{34})$，两个正交方向各自给零应力，整体同时有非零自对偶分量和反自对偶分量。一般 $SU(2)$ 联络甚至可在平坦环面给出非零荷解。例如单位周期等边环面上取 $E=L\oplus L^{-1}$ 的可约联络，曲率为 $\operatorname{diag}(iB,-iB)$，$B=2\pi(dx^{12}-dx^{34})$。$B/(2\pi)$ 整周期且平行反自对偶，因而应力为零，无源方程成立，$\langle c_2(E),[T^4]\rangle=-\langle c_1(L)^2,[T^4]\rangle=2$。该联络无法实现为上述四带投影联络。单实曲率的 $U(1)$ Maxwell 模型则可用非零调和自对偶通量在平坦度量上实现。 [固定标量味线和调和替换](ch39-three-family-torus-einstein-maxwell-source.md) · [复秩一投影的模数下界](ch39-minimum-berry-bands-flat-flavor-gravity.md)

## 最近邻 Wilson 投影的精确检查

采用题设四轴最近邻符号。它的 $T^4$ 是各动量周期 $2\pi$ 的环面，这里将它指定为场方程的底空间。书中的五步单纯形核另有其输运和轻锥条件。 [五步单纯形核及其指数对照](https://github.com/the-omega-institute/trureturing-books/blob/01da22c293acfa3501a8a8265c5588a20232948d/books/omega-unification/zh/ch07-s02-lattice-weyl-and-taste-matching.md)

设 $s_i=\sin k_i$、$c_i=\cos k_i$、$m=1+\sum_i c_i$，$d=(s_1,s_2,s_3,s_4,m)$ 且 $n=d/N,\ N=|d|$。$N^2=5+2\sum_i c_i+2\sum_{i<j}c_ic_j$ 对各 $c_i$ 分别仿射，故可在 $[-1,1]^4$ 的角点取得最小值 $1$。写 $z=n_1+n_2\mathbf i+n_3\mathbf j+n_4\mathbf k$，投影为

$$
P(n)=\tfrac12\begin{pmatrix}1+n_5 & \bar z\\ z & 1-n_5\end{pmatrix}.
$$

这给出与上文同取向的 $f=n$。有向 Jacobian 由归一化的行列式给出

$$
J_n=\det[\partial_1d,\ldots,\partial_4d,d]/N^5
=\frac{m\prod_i c_i+\sum_i s_i^2\prod_{j\ne i}c_j}{N^5}
=\frac{\prod_i c_i+\sum_i\prod_{j\ne i}c_j}{N^5}.
$$

若所有 $c_i\ne0$，则 $Dd$ 单射，单位化把秩最多降一，故 $J_n\ne0$ 时秩四，否则秩三。若恰有 $r\ge1$ 个 $c_i=0$，则 $Dn(w)=0$ 等价于 $Dd(w)=t d$ 对某个实数 $t$。从任一零余弦所在行得 $t=0$。非零余弦所在行令相应 $w_i=0$，最后一行只留下一个独立条件 $\sum_{c_i=0}s_iw_i=0$。核维数 $r-1$，故秩为 $5-r$。

南北极的全部原像均有 $s_i=0$。令 $\ell$ 为其中取到 $k_i=\pi$ 的坐标数。质量 $m=5-2\ell$，且在等边动量度量 $g_0=\sum_i dk_i^2$ 下，$G=m^{-2}I$。全部角点均为满秩，且在 $g_0$ 下应力为零。

| $\ell$ | 原像个数 | $m$ | 目标极点 | 局部度数符号 |
|---:|---:|---:|---|---:|
| 0 | 1 | 5 | 北 | $+1$ |
| 1 | 4 | 3 | 北 | $-1$ |
| 2 | 6 | 1 | 北 | $+1$ |
| 3 | 4 | $-1$ | 南 | $+1$ |
| 4 | 1 | $-3$ | 南 | $-1$ |

北极计数 $1-4+6=3$，南极计数 $4-1=3$。$k=(0,0,0,0)$ 与 $k=(\pi,0,0,0)$ 同为北极的正则原像，局部荷密度异号。任何正定源度量下，自对偶或反自对偶曲率的 $\operatorname{tr}(F_A\wedge F_A)$ 都有固定的弱符号，故这两个点已排除 Wilson 联络的全局对偶性。

取前 $r$ 个坐标为 $\pi/2$，其余为零，$r=1,2,3,4$。令 $L=r+(5-r)^2=N^2$。投影导数的 $G$ 在首 $r$ 个方向为各元等于 $r/L^2$ 的矩阵，其余为 $L^{-1}I_{4-r}$，两块混合为零。下表列出 $g_0$ 下的值，$4T$ 采用上面的 BPST 与迹归一化。

| $r$ | $\operatorname{rank}Dn$ | $G$ 的特征值 | $4T$ 的特征值（升序） |
|---:|---:|---|---|
| 1 | 4 | $1/289,1/17,1/17,1/17$ | $-24/4913,8/4913,8/4913,8/4913$ |
| 2 | 3 | $4/121,0,1/11,1/11$ | $-19/2662,-3/2662,1/242,1/242$ |
| 3 | 2 | $9/49,0,0,1/7$ | $-9/686,-9/686,9/686,9/686$ |
| 4 | 1 | $16/25,0,0,0$ | $0,0,0,0$ |

$r=2,3$ 的点凭秩就迫使任意正定 $g$ 下应力非零。$r=4$ 处 $Dn$ 的秩仍为一，但曲率为零。这里的 Wilson 角点符号只用来计算度数，轻锥或实际费米零模数还需对应的费米算子。

## 指标与模型边界

复四带由平凡 $\mathbb H^2$ 给出。所选 Berry 丛是四元数秩一、复秩二，四个带是环境空间的复维数。对更多环境四元数带、其他占据秩或独立可变的规范联络，目标几何或曲率公式随之改变。这里取纯 $SU(2)_F$ 曲率作为唯一应力源。辅助色、弱、超荷背景若只作指标探针，仍可另行指定。若它们也进入总应力，或者另加入物质场、源电流及不同的引力方程，就需要检验新的场方程。

在同一自旋四环面，基本表示扭曲的手征 Dirac 指标为
$\operatorname{ind}D_E^+=\langle\widehat A(T^4)\operatorname{ch}(E),[T^4]\rangle=-\langle c_2(E),[T^4]\rangle$。
故这里的 Wilson 投影给 $c_2=+3$、按此手征约定的指标为 $-3$，交换手征标签可读为 $+3$。若另张量复背景丛 $V$，指标为 $\langle 2\operatorname{ch}_2(V)-\operatorname{rk}_{\mathbb C}(V)c_2(E),[T^4]\rangle$。扭曲指标计算左右核维数之差，容许成对零模，并且对应指定表示。恰好三个标准模型世代还需要场表示、镜像控制及动力学选择。第四问所需的洛伦兹连续引力、引力常数和暗能量也各有独立条件。原四问保持开放。 [Atiyah–Singer 指标公式](https://doi.org/10.2307/1970717)

## 复算

在实验的 replay 目录运行

    python3 -I ch39-quaternionic-four-band-flat-yang-mills-obstruction.py

脚本只用 Python 标准库和精确有理数，直接收缩反自对偶三元组，交叉检查 Gram 公式，并计算十六个角点和四个秩见证。普适的共形延拓由上文的证明给出。 [复算源码](ch39-quaternionic-four-band-flat-yang-mills-obstruction.py)
