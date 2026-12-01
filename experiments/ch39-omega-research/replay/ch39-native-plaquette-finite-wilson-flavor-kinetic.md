# 等权五步环面的原生 Wilson 方格味动能

在有向标记四环面上，取公开证书的分裂 $SU(3)_F$ 联络和等权五步平坦度量 $G_0=I_4-J_4/5$。十个原生方格的 Wilson 和乐给出同一联络的正定、完整规范不变的味动能。对证书中的 $003$ 通量族，三个味线权重为 $(99,19,1)$，总经典规范应力为零。该联络在任意光滑联络方向上的作用首变分也为零。七权的实际三重正手征核沿用普通连续自旋 Dirac 算子的证明。以下均为该欧氏模型中的结果。[零应力及七权证书](https://github.com/the-omega-institute/trureturing-experiments/blob/230bdac434e472ee53883b3248662a42b920140e/experiments/ch39-omega-research/replay/ch39-native-five-link-coupled-seven-weight-obstruction.md) · [通量分类](https://github.com/the-omega-institute/trureturing-experiments/blob/230bdac434e472ee53883b3248662a42b920140e/experiments/ch39-omega-research/replay/ch39-native-three-flavor-flux-orbits-kinetic-gap.md)

## 十个方格和有理过滤器

设 $d_1,\ldots,d_4$ 是标记的坐标切向基，$d_5=-d_1-\cdots-d_4$。在原生分辨率 $L=13$，用 $\gamma_{ij,x}$ 表示从 $x$ 按 $d_i/13,d_j/13,-d_i/13,-d_j/13$ 依次走的直线闭路，$W_{ij}[A](x)$ 为其以 $x$ 为基点的平行输运。对任意分辨率 $L\ge2$ 的推广，边为 $d_i/L$，面积为 $L^{-2}$，取 $N=L^2$。如果几何路径始终固定为 $d_i/13$，单位通量的方格根阶始终是 $169$。此时可一直用 $D_{169}$。若仍代入 $D_{L^2}$，要在这些固定方格上得到相同的零读数，恰需 $13\mid L$。

令 $\dagger$ 为味丛的酉伴随，定义

$$
D_N(W)=\frac1N\sum_{k=0}^{N-1}W^k,\qquad
P_N(W)=D_N(W)^\dagger D_N(W),\qquad
C=\sum_{1\le i<j\le5}P_N(W_{ij}),\qquad B=I+2C^2.
$$

$D_N$ 的各次幂都重复原方格，系数为有理数。十项使用同一联络、同一过滤器及同一权重。反走同一个有基点的闭路给 $W_{ji}=W_{ij}^{-1}=W_{ij}^\dagger$。$D_N(W)$ 是酉矩阵 $W$ 的正规多项式，故 $P_N(W^\dagger)=P_N(W)$。五步的任意重标只重排十项或翻转其方向，因此 $C$ 对步置换对称。这里每个和乐仍在原基点 $x$ 的纤维内。

酉规范变换在 $x$ 处同时共轭所有 $W_{ij},C,B,X$，所以 $K_A(X)=\operatorname{tr}(B X^\dagger X)$ 规范不变。该二次型适用于任意曲率分量，也适用于任意同纤维自同态 $X$。三角不等式给 $0\le P_N\le I$，故 $0\le C\le10I$ 且

$$
\operatorname{tr}(X^\dagger X)\le K_A(X)\le 201\operatorname{tr}(X^\dagger X).
$$

公式在完整 $SU(3)_F$ 联络空间有定义。全局味线分裂只用于求见证值，作用的输入仍是同一条 $A$。

## 整数通量及全部二十个通量组

取 $e^i=dx_i$，$u=e^{12}$，$v=e^{13}-e^{14}+e^{23}-e^{24}+3e^{34}$，$w=-u-v$。令 $z_1=u,z_2=v,z_3=w$，约定线联络为 $d-iA_z$，其中 $dA_z=2\pi z$。在覆盖空间绕方格积分，再用周期过渡函数下降，得到

$$
W_{ij}=\operatorname{diag}_{z=u,v,w}\!\left(\zeta_N^{z(d_i,d_j)}\right),\qquad
\zeta_N=e^{2\pi i/N}.
$$

四条边的平坦和乐相消。证书中 $\eta_u=e^3/4,\eta_v=e^1/4,\eta_w=-\eta_u-\eta_v$ 是原见证联络的平坦修饰，它们对这些可缩闭路读数不起作用。

| 方格 $ij$ | $u(d_i,d_j)$ | $v(d_i,d_j)$ | $w(d_i,d_j)$ |
| --- | ---: | ---: | ---: |
| 12 | 1 | 0 | -1 |
| 13 | 0 | 1 | -1 |
| 14 | 0 | -1 | 1 |
| 15 | -1 | 0 | 1 |
| 23 | 0 | 1 | -1 |
| 24 | 0 | -1 | 1 |
| 25 | 1 | 0 | -1 |
| 34 | 0 | 3 | -3 |
| 35 | 0 | -1 | 1 |
| 45 | 0 | 1 | -1 |

例如 $v(d_3,d_5)=v(d_1,d_3)+v(d_2,d_3)-v(d_3,d_4)=1+1-3=-1$。表中实际整数的绝对值至多为 3，$N\ge4$ 时只有整数零给单位根 $1$。几何和在 $W=1$ 时为 $D_N=1$，在其他 $N$ 次单位根给 $D_N=0$。于是零指数数目为 $(7,3,0)$，从而

$$
C=\operatorname{diag}(7,3,0),\qquad
B=\operatorname{diag}(99,19,1).
$$

公开分类把短形式 $u$ 识别为 $A_4$ 的有向三角形，给出 $2\binom53=20$ 个无味标记通量组。等权五步的保向置换群 $A_5$ 对它们传递，长形式随 $v=\sqrt5\,\star_{G_0}u$ 一起搬运。对每个保向步置换，十个整数只重排或逐面变号，因而零数严格相同。搬运完整联络和自旋结构也搬运零方向和乐。六种味线排列给出 120 组带标记见证，$C,B$ 同步共轭。主动反向拉回仍保留各线的零面数和零应力，但在固定原取向下把 $v=\sqrt5\,\star u$ 改为 $v'=-\sqrt5\,\star u'$，并把正手征 $(3,0)$ 换成 $(0,3)$。[保向分类和完整联络搬运](https://github.com/the-omega-institute/trureturing-experiments/blob/230bdac434e472ee53883b3248662a42b920140e/experiments/ch39-omega-research/replay/ch39-native-three-flavor-flux-orbits-kinetic-gap.md)

## 最低次标量转移和度量变分

在余根 $h_1=\operatorname{diag}(1,0,-1),h_2=\operatorname{diag}(0,1,-1)$ 中，三条味线权重 $\omega_1,\omega_2,\omega_3$ 诱导的矩阵为

$$
K=\begin{pmatrix}\omega_1+\omega_3&\omega_3\\
\omega_3&\omega_2+\omega_3\end{pmatrix}
=\begin{pmatrix}100&1\\1&20\end{pmatrix}.
$$

令 $T(z)$ 为单条实二形式的欧氏 Maxwell 应力，忽略共同正曲率因子。四维 $T(\star z)=-T(z)$，且 $z,\star z$ 的极化交叉应力为零，因为应力只取自对偶和反自对偶分量的混合项。由 $v=\sqrt5\,\star u$ 得 $T(v)=-5T(u)$，$T(w)=-4T(u)$。短形式 $u$ 非零且简单，有 $T(u)\ne0$，所以总应力消失等价于

$$
\omega_1-5\omega_2-4\omega_3=0
\quad\Longleftrightarrow\quad K_{11}=5K_{22}.
$$

对公共标量多项式 $\omega_\ell=f(C_{\ell\ell})$，条件为 $f(7)-5f(3)-4f(0)=0$。若 $f(t)=a+bt$，必须 $b=-a$。正性要求 $a=f(0)>0$，而 $f(7)=-6a<0$，故一次及常数均不可用。若 $f(t)=a+bt^2$，则 $4b-8a=0$。取 $a>0,b=2a$ 即在全部 $0\le t\le10$ 严格为正。正整数系数去掉共同因子后唯一为 $(a,b)=(1,2)$。二次是该标量转移的最小次数。以上权重由这个应力条件和指定转移族确定。

将味曲率用厄米约定写为 $\mathcal F=i\,\operatorname{curv}(\nabla)$，取实欧氏作用

$$
S_F[A,G]=\frac12\int_{T^4}
  \operatorname{tr}\left(B[A]\,\mathcal F_{\mu\nu}\mathcal F^{\mu\nu}\right)\,d\operatorname{vol}_G .
$$

随意变动 $G(x)$ 时固定标记、坐标边曲线、丛的酉结构和联络。平行输运沿同一参数曲线，故 $\delta_G W_{ij}=0$ 和 $\delta_G B=0$。只需变动曲率的指标收缩和体积，得上述加权 Maxwell 应力。在 $G_0$ 下它逐点消失，因 $99-5\cdot19-4=0$。若把方格改成随度量变化的测地回路，还需计入路径变分。这里标记是背景数据。将标记和场一并拉回时，作用按张量和路径自然变换。

## 任意规范联络方向的首变分

对任意紧群的酉表示，$P_N(W)=p_N(W)$ 是厄米 Laurent 多项式。

$$
p_N(z)=\frac{1}{N^2}\sum_{k=-(N-1)}^{N-1}(N-|k|)z^k,\qquad
p_N(e^{i\theta})=
\left|\frac{\sin(N\theta/2)}{N\sin(\theta/2)}\right|^2.
$$

在 $\theta=0\pmod{2\pi}$，$p_N=1$，一阶角导数为零，展开为 $1-(N^2-1)\theta^2/12+O(\theta^4)$。其他 $N$ 次单位根对应 $D_N$ 的单零点，故 $p_N$ 沿圆周有二阶零点，一阶角导数也是零。于是 $p'_N(\lambda)=0$ 对所有 $N$ 次单位根成立，因为角导数为 $i\lambda p'_N(\lambda)$。

对任意背景联络及任意光滑变分 $\alpha=\dot\nabla$，记 $U(t,s)$ 为沿回路从 $s$ 到 $t$ 的输运。微分输运方程得到

$$
\dot W=YW,\qquad
Y=-\int_0^1 U(1,s)\,\alpha_{\gamma(s)}(\dot\gamma(s))\,U(s,1)\,ds .
$$

$Y$ 是基点上表示的反厄米李代数元。此式对固定丛上的任意光滑联络成立。在见证的局部平行味框中写 $W=\operatorname{diag}(\lambda_\ell)$。Laurent 多项式逐幂求导得到

$$
(\dot P_N)_{ab}=p_N[\lambda_a,\lambda_b]\,\dot W_{ab},
\qquad
p_N[\lambda,\mu]=\begin{cases}
\bigl(p_N(\lambda)-p_N(\mu)\bigr)/(\lambda-\mu),&\lambda\ne\mu,\\
p'_N(\lambda),&\lambda=\mu.
\end{cases}
$$

此式适用于重根和任意反厄米 $Y$，因而也适用于任意酉子群实际允许的方向。见证上每条对角元独立消失，跨峰与零点的非对角元则可以非零。故 $\dot C_{\ell\ell}=0$ 且 $\dot B=2(C\dot C+\dot C C)$ 也有零对角。即使 $\alpha$ 破坏平行分裂，由于背景的 $\mathcal F_{\mu\nu}\mathcal F^{\mu\nu}$ 是对角阵，$\operatorname{tr}(\dot B\,\mathcal F_{\mu\nu}\mathcal F^{\mu\nu})=0$ 仍逐点成立。固定度量下，第一行给任意联络的作用变分，第二行取该见证。

$$
\begin{aligned}
\dot S_F
 &=\tfrac12\int \operatorname{tr}\!\left(\dot B\,\mathcal F_{\mu\nu}\mathcal F^{\mu\nu}
 + B\,\dot{\mathcal F}_{\mu\nu}\mathcal F^{\mu\nu}
 + B\,\mathcal F_{\mu\nu}\dot{\mathcal F}^{\mu\nu}\right)d\operatorname{vol}_G\\
 &=\int \operatorname{tr}\!\left(B\,\mathcal F^{\mu\nu}\dot{\mathcal F}_{\mu\nu}\right)d\operatorname{vol}_{G_0}.
\end{aligned}
$$

最后一步用迹的循环性及背景上 $[B,\mathcal F]=0$。$\dot{\mathcal F}=i\,d_\nabla\alpha$，在闭环面上分部积分。$d_\nabla(B\star_{G_0}\mathcal F)=0$，因为 $B$ 在全局平行分裂上常数，$\mathcal F$ 是平坦标记中的平行常二形式。故 $\dot S_F=0$。这是完整无源场方程在该见证的检查。一般联络上的场方程仍含和乐变分项。

## Einstein 方程、有限格点与零点选择

取欧氏 Einstein 方程 $\mathrm{Ric}-\frac12 RG+\Lambda G=8\pi G_N T$，以这里的规范作用为经典应力源，SM 联络取平凡并可配独立的正迹动能，费米子作为谱探针。平坦 $G_0$ 与逐点 $T=0$ 在 $\Lambda=0$ 时满足此方程，任意 $G_N$ 都满足同一等式。这个平坦背景没有观测 $G_N$ 的灵敏度。$G_0$、标记、作用族和积分通量均作为模型数据，$\Lambda=0$ 是这组平坦场方程的相容条件。由此待求的物理引力机制仍包括度量及耦合的选择、洛伦兹传播和宇宙学常数的非循环标定。

在连续环面上，每个 $x$ 都有这十条有限长度回路，作用的 $X$ 来自光滑曲率，度量由连续收缩进入。取样到 $13^4$ 格点时，过渡函数给出完全相同的方格和乐。格点上每个方格的 $C,B$ 因而精确，然而连续作用的变分不包含格点 Wilson–Dirac 矩阵的谱分析。沿用公开证书的整周期四分之一周和乐，前两条线的连续 $D^2$ 谱下界分别为 $5\pi^2/16,\pi^2/8$，第三条线由满秩正商 $q(w)=\int w\wedge w/2=3$ 与负手征谱隙给 $(3,0)$。原七个 SM 权在平凡 SM 背景上各自张量味基本或对偶，故各权有相同的连续核维数。这个计数对全部十六种自旋结构成立。[七权的连续谱证明](https://github.com/the-omega-institute/trureturing-experiments/blob/230bdac434e472ee53883b3248662a42b920140e/experiments/ch39-omega-research/replay/ch39-native-five-link-coupled-seven-weight-obstruction.md#5-任意正定-cartan-动能下的原度量反例)

书中三物种五步重叠核取 $H=\gamma_5(D_W-m)$。原光滑磁通证书用 $m=139/40$，即 $D_W$ 加的有符号质量为 $-139/40$。保留原符号、原第五链闭合定义及原光滑假设十分重要。光滑区给的是带手征取向和三物种因子的 $-3\,\operatorname{Pf}$，而线丛连续指标为 $q(z)$。原生 $L=13$ 见证中的非零单位荷方格主转数绝对值至少为 $1/169$，超过该光滑证书中的 $2^{-29}$。书中质量为 $-1$ 的 Wilson 行列式线使用独立的容许性条件。这里的 $B$ 放在规范曲率二次型内，任何关于原有限矩阵的有隙证明、精确谱和手征零模重数都需要该矩阵本身及其第五链约定。[书中五步重叠核及有符号质量](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch07-s02-lattice-weyl-and-taste-matching.md#L45)

相同曲率的平坦修饰共享全部十个方格读数、作用和应力，但可有不同的 Dirac 核。例如代表元取零平坦修饰及周期自旋结构时，连续核为 $(4,1)$。因此作用无法从这些平坦联络扭转中选出指定的零模实现。若允许平凡通量扇区，平坦联络给规范作用的绝对下界零，$003$ 解的作用为正。当前构造给出非平凡通量扇区的驻点，扇区内的极小性需要另外证明。它也没有算术双钟或黎曼零点输入。规则先选定公共转移族，再用已知通量的零应力条件确定系数。由原圆弧主联络独立导出该转移族、通量、平坦修饰及实际零点选择，仍是开放要求。原著四问继续开放。[原著四问](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)

## 固定分辨率、次数上界和归一化

将 Laurent 次数定义为最大绝对绕数。要求在全部 $N$ 次单位根上分别取单位峰和其余零值，并在单位圆上非负，则次数 $d\ge N-1$。乘 $z^d$ 后是次数至多 $2d$ 的普通多项式，而每个非单位根至少二重。这里的 $p_N$ 达到下界。

只针对该通量族实际出现的 $\pm1,\pm3$ 则可缩短。若系数仍为有理数，每个不同的目标根阶 $q=N/\gcd(N,r)$ 强制整组 $\Phi_q$ 的根出现。非负性使它们至少二重，同一计数给 Laurent 次数的精确下界 $\sum_q\varphi(q)$。取归一振幅 $\prod_q\Phi_q(z)/\Phi_q(1)$ 的模平方达到。原生 $N=169$ 只需一个 $\Phi_{169}$，所以可用 $D_{13}(W^{13})$，有 13 项，Laurent 次数 156。对任意素数 $L=p\ge5$，该下界为 $p^2-p$，故在随 $L$ 缩边且保持有理系数的条件下，不能有独立于 $L$ 的统一次数上界。一般 $L\ge4$ 可用 $D_L(W^L)$，因实际非零指数均不被 $L$ 整除，且其峰值仍为 1。对 $L=2,3$，$D_{L^2}$ 直接适用。

若允许随 $L$ 变化的实代数系数，仅要求非负以及指定点的值和首阶零，对 $L\ge3$ 令 $t=(z+z^{-1})/2$，可取

$$
p(z)=\prod_{r\in\{1,3\}}
 \left(\frac{t-\cos(2\pi r/N)}{1-\cos(2\pi r/N)}\right)^2 .
$$

它的 Laurent 次数为 4，由四个双零点知道此次数最小。若还预留 $\pm2$，补 $r=2$ 后次数为 6。小格 $N=4$ 的 $\pm1,\pm3$ 合并成一对，$t^2$ 已可用。实代数系数的四次版本的圆周上确界随 $N$ 增长为 $\Theta(N^8)$，因为两个分母各为 $\Theta(N^{-2})$，并可在 $z=-1$ 取得同阶值。加上第三对零点时增长为 $\Theta(N^{12})$。若要求 $\|p_L\|_\infty\le M$ 一致、并将角距 $2\pi/N$ 内的值从 1 降到 0，三角多项式的 Bernstein 不等式与中值定理给 $d\ge N/(2\pi M)$。若要求整族连系数也固定，连续性即排除 $p(1)=1$ 而沿这些趋近 $1$ 的零点全取零。

$D_N$ 的算子范数至多 1。用二进制合成可在 $O(\log N)$ 次矩阵乘法内计算几何和，利用 $S_{2m}(W)=(I+W^m)S_m(W)$，其中 $S_m=\sum_{k=0}^{m-1}W^k$，并同时保留 $W^m$。计算次数可以压低，展开后的最大绕数仍按上面的界计。构造及变分全为点态，均匀分布或 Haar 性质不作假设。若只用圆周归一 Haar 测度记滤波范数，Parseval 给 $\|D_N\|_2^2=1/N$、$\|p_N\|_2^2=(2N^2+1)/(3N^3)$。

## 精确复算

在本目录运行下列命令。[复算脚本](ch39-native-plaquette-finite-wilson-flavor-kinetic.py)

~~~sh
python3 -B ch39-native-plaquette-finite-wilson-flavor-kinetic.py
~~~

脚本用原线丛过渡函数在 $13^4$ 个基点逐面精确核对代表元，共 285610 个方格。再用整数和有理数检查全部二十组取向固定的通量、120 组排列、带权应力与同一联络的平坦修饰搬运。它在 $\mathbf Z[t]/(t^{169}-1,\Phi_{169}(t))$ 中用循环卷积坐标计算过滤器，并逐矩阵元核对任意切向量 $\dot W=YW$ 的线性系数。负幂按酉逆元求导。运行只依赖 Python 标准库与下面三份已公开脚本。[公开固定树](https://github.com/the-omega-institute/trureturing-experiments/tree/230bdac434e472ee53883b3248662a42b920140e/experiments/ch39-omega-research/replay)

| 固定重放输入 | SHA-256 |
| --- | --- |
| ch39-native-three-flavor-flux-orbits-kinetic-gap.py | e715275c039fce5e409d29b1e8f8881e8e6370921cf1f2bd20a9d2ab47c6507f |
| ch39-native-five-link-coupled-seven-weight-obstruction.py | 3cad83c388278e34ae55e1587b33777dfa7cf6966f3e9b0579dbf19db0838a55 |
| ch39-three-family-cartan-native-metric-discriminant.py | 83fceac1a38e8923f7fd7c97cde721563de9e9f84ea9343e7fd54f6e4be77247 |
