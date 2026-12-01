# 原五步度量上十个 Wilson 三角回路诱导的七权动能

在标记的欧氏四环面上，由同一个 $SU(3)_F$ 联络读取十个三角回路，再用它们的厄米和定义曲率动能，可以在原度量 $G=I_4-J_4/5$ 上实现七权各有三个正手征零模。公开的 $(0,0,3)$ 通量联络在这个作用量下是驻点。规范场的应力逐点为零，平坦度量满足零宇宙常数的 Einstein 方程。构造采用固定仿射路径、二次传递函数和证书中的平坦和乐。[通量轨道与自旋和乐 230bdac43](https://github.com/the-omega-institute/trureturing-experiments/blob/230bdac43/experiments/ch39-omega-research/replay/ch39-native-three-flavor-flux-orbits-kinetic-gap.md) · [原度量七权证书 74e4e30da](https://github.com/the-omega-institute/trureturing-experiments/blob/74e4e30da23bff786ff160f495e13a66706b6b98/experiments/ch39-omega-research/replay/ch39-native-five-link-coupled-seven-weight-obstruction.md)

## 十个回路与作用量

取 $T^4=\mathbb R^4/\mathbb Z^4$，取向 $e^{1234}$，其中 $e^i=dx_i$。令 $d_i=E_i$（$1\le i\le4$），$d_5=-\sum_{i=1}^4E_i$。对每个 $x$，在覆盖空间取仿射三角形 $(\tilde x,\tilde x+d_i,\tilde x+d_j)$，沿三条直边走一周，再投影至环面。选择另一提升只会平移整个三角形一个周期。投影的边界从 $x$ 出发并回到 $x$，以投影的三角形为跨面。单边可有非零绕数，整个回路仍可缩。记其基点和乐为 $W_{ij}[A](x)$。

把十个回路等权相加，每项系数为一。交换 $i,j$ 反转同一基点回路，$W_{ji}=W_{ij}^{-1}=W_{ij}^\dagger$，故厄米和与反转选择无关。

$$
C[A](x)=\sum_{i<j}\frac{W_{ij}[A](x)+W_{ij}[A](x)^\dagger}{2},
\qquad P[A](x)=f(C[A](x)),\qquad f(t)=(t+6)^2+2.
$$

基点规范变换同时共轭 $C,P,F_A$。每个厄米部介于 $-I$ 与 $I$，故 $-10I\le C\le10I$。由谱演算，$P\succeq2I$。令 $h$ 为任意欧氏度量，以固定的纤维厄米结构记矩阵伴随为 $\dagger$，定义

$$
M_h(F_A)=\tfrac12 h^{\mu\rho}h^{\nu\sigma}
             F_{\mu\nu}^\dagger F_{\rho\sigma},\qquad
S_F[A,h]=\int_{T^4}\operatorname{tr}\bigl(P[A]M_h(F_A)\bigr)\,dV_h .
$$

在 $h$ 的正交标架中，被积函数是 $\sum_{\mu<\nu}\|F_{\mu\nu}P^{1/2}\|_{\mathrm{HS}}^2$，因此对任意味曲率严格正定。加上通常的 Einstein–Hilbert 项，取 $\Lambda=0$。标准模型联络取平凡联络，若加入它的通常 Yang–Mills 项，其一阶变分和应力均为零。费米场的经典背景取零，七权用同一联络作 Dirac 谱读数。作用量中的群值读数全部由 $A$ 给出。

## $(0,0,3)$ 联络上的精确值

取 $S=\sqrt5\,\star_G$。三条平行线上的曲率为 $-2\pi i(z_1,z_2,z_3)$，其中

$$
u=e^{12},\qquad
v=Su=e^{13}-e^{14}+e^{23}-e^{24}+3e^{34},\qquad
(z_1,z_2,z_3)=(u,v,-u-v).
$$

用原证书的三条整线丛和迹零平坦修饰
$\eta_u=e^3/4$、$\eta_v=e^1/4$、$\eta_3=-\eta_u-\eta_v$。
在线丛分裂下，Stokes 公式给出三角形上每条曲率线的和乐
$\exp(2\pi i\,z_k(d_i,d_j)/2)=(-1)^{z_k(d_i,d_j)}$。曲率恒定，所以该式对每个 $x$ 成立。平坦修饰在可缩回路上积分为零。

| 回路 $ij$ | $u(d_i,d_j)$ | $v(d_i,d_j)$ |
| --- | ---: | ---: |
| 12 | 1 | 0 |
| 13 | 0 | 1 |
| 14 | 0 | −1 |
| 15 | −1 | 0 |
| 23 | 0 | 1 |
| 24 | 0 | −1 |
| 25 | 1 | 0 |
| 34 | 0 | 3 |
| 35 | 0 | −1 |
| 45 | 0 | 1 |

七个奇偶对为 $(0,1)$，三个为 $(1,0)$。第三线每次都取符号 $-1$。每个 $W_{ij}$ 都是行列式一的厄米对合矩阵，因此

$$
C=\operatorname{diag}(4,-4,-10),\qquad
P=\operatorname{diag}(102,6,18),\qquad
K=\begin{pmatrix}120&18\\18&24\end{pmatrix}.
$$

这里 $K$ 是在 $\operatorname{diag}(1,0,-1)$、$\operatorname{diag}(0,1,-1)$ 两个余根生成元上的动能矩阵。一般权重 $w_k=f(C_{kk})$ 给
$K_{11}=w_1+w_3$、$K_{22}=w_2+w_3$、$K_{12}=w_3$。

## 任意光滑非阿贝尔联络变分

在固定味丛上取任意光滑 $\mathfrak{su}(3)_F$ 值一形式 $a$，令 $A_t=A+ta$。每个回路的和乐沿 $t$ 仍是酉矩阵，其导数可写为 $\dot W=XW$，其中 $X=\dot W W^\dagger$ 反厄米。背景 $W=W^\dagger$，所以

$$
\frac{d}{dt}\bigg|_0\frac{W+W^\dagger}{2}
  =\tfrac12(XW-WX).
$$

每个背景 $W$ 在同一个平行线分裂中为对角矩阵，故上式逐点对角为零，$\dot C$ 也一样。对实标量多项式 $f(t)=\alpha t^2+\beta t+\gamma$，有
$\dot P=\alpha(C\dot C+\dot C C)+\beta\dot C$。曲率收缩 $M_G(F_A)$ 为对角矩阵，于是 $\operatorname{tr}(M_G(F_A)\dot P)=0$。这个等式在每个基点成立，涵盖所有光滑联络方向及其非对角部分。它允许 $\dot C$ 有非零非对角分量。

其余一阶项来自 $\dot F_A=d_A a$。用 End 丛值二形式的内积，可写成
$2\operatorname{Re}\int_{T^4}\langle F_AP,d_Aa\rangle_G\,dV_G$。
由于曲率是平行分裂上的常系数二形式且 $G$ 平坦，$F_A$ 对联络和 Levi-Civita 导数平行。$P$ 在同一分裂上的系数常数，也平行。故 $d_A^\dagger(F_AP)=0$，闭环面上分部积分后一阶项为零。

## 度量变分与动能分类

变动 $h$ 时固定上述仿射三角形的参数曲线和联络。$W,C,P$ 均独立于 $h$，故度量变分只作用在曲率的协变收缩和体积元上。由此所得是普通规范应力，逐线用 $w_k$ 加权。把共同曲率因子 $(2\pi)^2$ 及作用量归一化省略，记单线应力为
$T(z)_{\mu\nu}=z_{\mu\rho}z_{\nu}{}^\rho-\tfrac14G_{\mu\nu}z_{\rho\sigma}z^{\rho\sigma}$。

在有向正交标架中，简单形式 $u$ 可写为 $a\,\vartheta^{12}$，于是 $v=\sqrt5\,a\,\vartheta^{34}$。二形式 $p\vartheta^{12}+q\vartheta^{34}$ 的应力对角为 $(p^2-q^2)(1,1,-1,-1)/2$。所以 $T(u)\ne0$、$T(v)=-5T(u)$、$T(-u-v)=-4T(u)$。总应力为

$$
T_F=(w_1-5w_2-4w_3)T(u)=(K_{11}-5K_{22})T(u)=0.
$$

最后一个等号使用 $102-5\cdot6-4\cdot18=0$。等式在每个 $x$ 成立，所以 $G$ 的平直 Einstein 张量与该源相容。

用同一个实多项式逐线取值且次数至多为二时，零应力充要条件为

$$
f(4)-5f(-4)-4f(-10)=-464\alpha+64\beta-8\gamma=0,
\qquad \gamma=8\beta-58\alpha.
$$

若要求 $f$ 在整个 $[-10,10]$ 上严格正，则 $f(-8)=6\alpha>0$，排除了常数和一次函数。令 $r=\beta/\alpha$。由 $f(0)>0$ 得 $r>29/4$。当 $r\le20$ 时，最小值在 $t=-r/2$，且 $f(t)/\alpha$ 的最小值为 $6-(r-16)^2/4$。当 $r>20$ 时，最小值在 $t=-10$，相应值为 $42-2r$。合并两段得到完整分类

$$
\alpha>0,\qquad 16-2\sqrt6<\frac{\beta}{\alpha}<21,
\qquad \gamma=8\beta-58\alpha .
$$

选取 $(\alpha,\beta,\gamma)=(1,12,38)$ 还使 $f$ 在整个实轴上至少为二。正性和零应力允许上述一族系数，回路对称性没有进一步选定这一个多项式。

## 全部 20 组通量与手征核

五步满足 $G(d_i,d_j)=\delta_{ij}-1/5$。五个方向的置换由整线性等距实现。其行列式为置换的符号，因为五维置换表示的全一方向固定，而余下四维是五步的切向表示。$A_5$ 保持取向，并置换十个基点回路，必要时反转个别回路。对等距 $\phi$，$\phi\circ\gamma_{ij}(x)$ 正是相应的回路或其逆，基点为 $\phi(x)$。于是 $C[\phi^*A]=\phi^* C[A]$，$P$ 和应力亦随之拉回。味 Weyl 置换同时重新标记曲率线与权重。固定轨道证书给出 20 个无序组和 120 个有标签组。复算逐组验证 20 个短形式的回路读数和全部 16 个应力分量。[保向轨道与线标签](https://github.com/the-omega-institute/trureturing-experiments/blob/230bdac43/experiments/ch39-omega-research/replay/ch39-native-three-flavor-flux-orbits-kinetic-gap.md#20-组通量与取向)

两个零指标线各有一个磁零方向整周期。代表元上分别选 $E_3$ 与 $E_1-E_2$，平坦和乐在这两个周期上均为四分之一周。加任意自旋结构的半整字符，或取味对偶，距整周始终为 $1/4$。第一、第二线的 $D^2/\pi^2$ 正下界分别为 $5/16$、$1/8$。第三线满秩且指标为 $3$，其负手征块由两个正向磁平面的配方平方给严格正下界，故该线维数为 $(3,0)$。味对偶同时反转两磁平面，保留指标与负手征下界。标准模型联络平凡时，七个逐色或无色权各自只需读这两种味表示之一。整等距同时搬运联络、零方向周期和自旋字符，因此全部 20 组都保留七权的 $(3,0)$，并覆盖全部 16 种自旋结构。反向整等距保持 Wilson 作用量的对称性，并交换手征标签。[和乐与谱下界](https://github.com/the-omega-institute/trureturing-experiments/blob/230bdac43/experiments/ch39-omega-research/replay/ch39-native-three-flavor-flux-orbits-kinetic-gap.md#零方向和乐与实际-dirac-核)

## 与书中四问的关系

十个三角形都固定在标记的仿射结构上，离开该结构须同时说明如何搬运路径。闭合边 $d_j-d_i$ 是直弦。它与任何原五步及其反向都不同，模 $13$ 也是如此。用两条原链经 $\tilde x+d_i+d_j$ 拼接时，整个回路围出平行四边形。在常整通量下，每条线的转数成为整数 $z_k(d_i,d_j)$，对应单位和乐。十个原三角回路对这里的平坦味修饰无感。去掉四分之一周修饰并取周期自旋结构，作用量读数相同，实际核变成 $(4,1)$。这一例区分了作用量的驻点条件与选择手征和乐的条件。[五步核与格点指数](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch07-s02-lattice-weyl-and-taste-matching.md#L45) · [无平坦修饰的核](https://github.com/the-omega-institute/trureturing-experiments/blob/230bdac43/experiments/ch39-omega-research/replay/ch39-native-three-flavor-flux-orbits-kinetic-gap.md#零方向和乐与实际-dirac-核)

上述构造在标记连续统上加入一条指定的非局域动能律，并验证了一阶驻点。回路、传递函数、通量与手征和乐仍待从书中主联络的原作用量选出。原书的四问继续开放。[原书第 39 章四问](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)

## 精确复算

在本目录以 Python 标准库运行。脚本校验下列输入的 SHA-256，以整数和有理数重算回路、切向矩阵恒等式、应力和和乐搬运。实际核维数由上文引用的 Dirac 谱证明给出。[复算脚本](ch39-symmetric-five-step-wilson-induced-kinetic.py)

~~~sh
python3 -B ch39-symmetric-five-step-wilson-induced-kinetic.py
~~~

| 固定输入 | SHA-256 |
| --- | --- |
| [通量轨道 230bdac43](https://github.com/the-omega-institute/trureturing-experiments/blob/230bdac43/experiments/ch39-omega-research/replay/ch39-native-three-flavor-flux-orbits-kinetic-gap.py) | e715275c039fce5e409d29b1e8f8881e8e6370921cf1f2bd20a9d2ab47c6507f |
| [七权证书 74e4e30da](https://github.com/the-omega-institute/trureturing-experiments/blob/74e4e30da23bff786ff160f495e13a66706b6b98/experiments/ch39-omega-research/replay/ch39-native-five-link-coupled-seven-weight-obstruction.py) | 3cad83c388278e34ae55e1587b33777dfa7cf6966f3e9b0579dbf19db0838a55 |
| [外代数与应力 74e4e30da](https://github.com/the-omega-institute/trureturing-experiments/blob/74e4e30da23bff786ff160f495e13a66706b6b98/experiments/ch39-omega-research/replay/ch39-three-family-cartan-native-metric-discriminant.py) | 83fceac1a38e8923f7fd7c97cde721563de9e9f84ea9343e7fd54f6e4be77247 |
