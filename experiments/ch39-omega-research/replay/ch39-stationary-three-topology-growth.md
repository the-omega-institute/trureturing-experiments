# 第四问的标准平稳三空间分类

设 $\Sigma$ 是紧致、无边界、连通的光滑三流形。在 $\mathbb R_t\times\Sigma$ 上取

$$
g=-V^2(dt-\beta)^2+h,
\qquad V>0,\qquad h>0,
\qquad b=\max_\Sigma V|\beta|_h<1,
$$

其中 $V,h,\beta$ 光滑且与 $t$ 无关，以 $K=\partial_t$ 定未来方向，取圆球 Ricci 为正的号规。
每条未来零射线有唯一满足 $E=-g(K,k)=1$ 的代表向量。沿仿射零测地线 $E$ 由 Killing 方程守恒。
归一条件覆盖全部未来零方向，Ricci 收缩的符号在正比例缩放和反转下都保持。
在公开提交 `0f344ebed6a95e2e2e131ca54e1bc3237a45135e` 的比较式取 $n=3$ 和 $\kappa=0$，
全零方向 $\operatorname{Ric}_g(k,k)\ge0$ 蕴含下式。[固定版本的体积比较](https://github.com/the-omega-institute/trureturing-experiments/blob/0f344ebed6a95e2e2e131ca54e1bc3237a45135e/experiments/ch39-omega-research/replay/ch39-stationary-null-volume-growth.md)

$$
\operatorname{Vol}_h B_{\widetilde\Sigma}(p,R)
\leq \frac{|\mathbb S^2|}{3v_-V(p)^2}C^3R^3,
\qquad
C=\frac{v_+^2}{v_-}\frac{1+b}{1-b}.
\tag{1}
$$

这里 $v_-=\min V$，$v_+=\max V$，球和体积均用拉回至空间万有覆叠的 $h$。
由此可判定度规的拓扑存在性。这样的全零收敛度规存在，当且仅当 $\Sigma$ 可取球面、
$S^2\times\mathbb R$ 或欧氏几何。三类覆盖的实际增长次数分别为 $0,1,3$。

## 从体积到基本群

设 $\Gamma=\pi_1(\Sigma)$。闭光滑流形有有限 CW 分解，故 $\Gamma$ 有限生成。任选有限对称生成集。
紧底空间使
$\Gamma$ 自由、适当且余紧地等距作用在完备的黎曼万有覆叠上。Milnor–Švarc 引理给出
轨道映射 $\gamma\mapsto\gamma p$ 的拟等距。取足够小的 $\delta>0$，轨道点的 $\delta$ 球
成两两不交的等体积球。增大到某个固定半径后，轨道球覆盖整个万有覆叠。这两项装球与覆盖比较
使词球计数和黎曼球体积在半径作线性变换后互相控制。由 (1) 得

$$
|B_{\pi_1(\Sigma)}(N)|=O(N^3).
\tag{2}
$$

Gromov 的定理由 (2) 推出 $\Gamma$ 有有限指数幂零子群 $N$。有限指数包含是拟等距，
故增长次数可在 $N$ 上计算。令 $N_1=N$，$N_{i+1}=[N,N_i]$。Bass–Guivarc'h 公式给出

$$
|B_\Gamma(L)|=\Theta(L^D),
\qquad D=\sum_{i\ge1} i\,\operatorname{rank}_{\mathbb Z}(N_i/N_{i+1})\le3 .
\tag{3}
$$

对可定向的闭连通三流形，椭圆化处理有限 $\Gamma$，得到圆 $S^3$ 的自由有限商。
无限虚拟幂零群也是虚拟可解群。闭可定向情形的虚拟可解基本群分类给出
$S^2\times S^1$、$\mathbb{RP}^3\#\mathbb{RP}^3$，或一个有限覆叠为 $T^2$ 在 $S^1$ 上的丛。
这里可以使用几何化所给出的分类。素分解的基本群为自由积，非平凡的自由积除
$C_2*C_2$ 外含非交换自由子群。闭、可定向且不可约的剩余情形中，几何分解和
虚拟可解条件给出欧氏、Nil 或 Sol 的环面丛有限覆叠。
[有限群的椭圆化](https://arxiv.org/abs/math/0307245)
[Evans–Moser 的原始分类](https://doi.org/10.1090/S0002-9947-1972-0301742-6)
[几何化表与虚拟可解分类，定理 1.20](https://arxiv.org/abs/1205.0202)

环面丛的群为 $\mathbb Z^2\rtimes_A\mathbb Z$，$A\in\mathrm{SL}(2,\mathbb Z)$。
有限阶 $A$ 在有限覆叠上变成恒等，得到欧氏类和 $D=3$。
非有限阶且有重根 $\pm1$ 的 $A$ 在取幂后有整基表示
$\left(\begin{smallmatrix}1&k\\0&1\end{smallmatrix}\right)$，$k\ne0$。
基圆生成元 $t$、纤维生成元 $y$ 和 $[t,y]=x^k$ 生成一个有限指数的离散 Heisenberg 子群。
它的下中心商秩是 $2,1$，故 $D=2+2=4$。
双曲单值矩阵的 $A^r-I$ 对每个 $r\ge1$ 都在 $\mathbb Q^2$ 上可逆。
任何有限指数子群都含有某个 $t^r$ 和非零纤维向量 $v$，重复取交换子给出
$(A^r-I)^jv\ne0$，排除虚拟幂零。这也解释了 Sol 中出现的 $\mathbb Z^2$ 是纤维子群，
其指数为无穷。[Scott 的几何与环面丛分类](https://doi.org/10.1112/blms/15.5.401)

## 精确分类

对不可定向的 $\Sigma$，把度规拉回连通的定向双覆叠。曲率前提与词增长次数保持。
双覆叠若有下表所列几何，其有限甲板群作用可取为该型几何度规的等距作用，所以几何度规可下降。
这一步可用 Dinkelbach–Leeb 关于闭几何三流形光滑有限群作用的结论及其采用的 Meeks–Scott 结果。
取向反转的 $O(4)$ 等距变换有 $+1$ 特征值，从而在 $S^3$ 上有不动点，因此球面类只给出可定向的自由商。
[Dinkelbach–Leeb，Theorem E 和 Theorem 5.6](https://arxiv.org/abs/0801.0803)
[Meeks–Scott](https://doi.org/10.1007/BF01389073)

| 空间几何 | 基本群 | 增长次数 | 可用的空间度规 $h$ |
| --- | --- | ---: | --- |
| 球面 | 有限 | $0$ | 单位圆 $S^3$ 的自由有限商 |
| $S^2\times\mathbb R$ | 虚拟 $\mathbb Z$ | $1$ | 单位圆 $S^2$ 与直线的乘积度规的紧商 |
| 欧氏 | 虚拟 $\mathbb Z^3$ | $3$ | 平坦三环面的自由有限等距商 |

在 $S^2\times\mathbb R$ 上写 $T(u,s)=(u,s+L)$、$A(u,s)=(-u,s)$ 和 $J(u,s)=(-u,-s)$，
其中 $L>0$。仅用 $T$ 得 $S^2\times S^1$，用 $T,J$ 得 $\mathbb{RP}^3\#\mathbb{RP}^3$
且群为无限二面体。两者均可定向。用 $T,A$ 得 $\mathbb{RP}^2\times S^1$，基本群为
$C_2\times\mathbb Z$。用 $AT$ 得不可定向的 $S^2$ 丛，基本群为 $\mathbb Z$。
这两个不可定向例和 $\mathbb{RP}^3\#\mathbb{RP}^3$ 均有 $S^2\times S^1$ 双覆叠。
欧氏类允许 Bieberbach 群带非平凡有限线性和乐。Nil 的有限商仍保留次数 $4$。
[四种 $S^2\times\mathbb R$ 紧商](https://arxiv.org/pdf/0801.0803#page=35)

$\mathbb Z^2$ 作为抽象群的次数是 $2$，本来符合 (2)。若闭连通三流形的基本群虚拟
$\mathbb Z^2$，相应闭可定向有限覆叠仍虚拟 $\mathbb Z^2$，与上述闭三流形列表矛盾。
容许边界时 $T^2\times[0,1]$ 的基本群正是 $\mathbb Z^2$。

## Nil 词球的四次增长

取

$$
H(\mathbb Z)=\{(a,b,c):a,b,c\in\mathbb Z\},
\qquad
(a,b,c)(a',b',c')=(a+a',b+b',c+c'+ab'),
$$

并令 $X=(1,0,0)$、$Y=(0,1,0)$、$Z=[X,Y]=(0,0,1)$，交换子约定为 $[X,Y]=XYX^{-1}Y^{-1}$。
词距取对称生成集 $\{X^{\pm1},Y^{\pm1}\}$。给定整数
$m\geq1$，每个 $0\leq c<m^2$ 唯一写成 $c=mq+r$，其中
$0\leq q,r<m$。因为 $Z$ 中心，

$$
Z^c=[X^m,Y^q][X^r,Y],
$$

且右端给出长度至多

$$
(2m+2q)+(2r+2)\leq 6m-2.
$$

于是对 $0\leq a,b\leq m$ 和 $0\leq c<m^2$，元素
$X^aY^bZ^c=(a,b,ab+c)$ 两两不同，且字长至多 $a+b+6m-2\leq8m-2$。给定 $R\ge6$，令

$$
m=\left\lfloor\frac{R+2}{8}\right\rfloor .
$$

则半径 $R$ 的词球满足

$$
|B_{H(\mathbb Z)}(R)|\ge (m+1)^2m^2,\qquad
\liminf_{R\to\infty}\frac{|B_{H(\mathbb Z)}(R)|}{R^4}\ge 8^{-4}.
$$

从单位元开始逐字右乘 $X^{\pm1},Y^{\pm1}$。长度 $L$ 内 $|a|,|b|\le L$，每一步
使 $c$ 改变至多 $L$，故 $|c|\le L^2$。于是
$|B(L)|\le (2L+1)^2(2L^2+1)$，次数恰为 $4$。换生成集和有限扩张保留次数。

Nil 空间对任意闭商上的 $h$ 都有 $\Theta(R^4)$ 的覆盖球体积，因此体积熵
$H=\limsup_{R\to\infty}R^{-1}\log\operatorname{Vol}_h B_h(p,R)$ 等于零。旧的 $H>0$ 障碍
在这里仅给出平凡下界。式 (1) 排除了四次增长，迫使任意满足本文平稳前提的 Nil 度规在
某点某个 $E=1$ 的零方向上有严格负的 $\operatorname{Ric}_g(k,k)$。若同时满足四维
Einstein 方程且牛顿常数为正，该方向的物质应力满足 $T(k,k)<0$，即违反零能量条件。

## 反向度规与物理边界

对静态积

$$
g=-dt^2+h,
$$

若 $k=\partial_t+X$ 为零向量，则 $h(X,X)=1$，并且

$$
\operatorname{Ric}_g(k,k)=\operatorname{Ric}_h(X,X).
$$

圆 $S^3$ 的 $\operatorname{Ric}_h=2h$，$S^2\times\mathbb R$ 的 Ricci 特征值为
$(1,1,0)$，平坦空间的 Ricci 为 $0$。这些局部曲率数据在等距商上保持。取 $V=1$
和 $\beta=0$ 即给出每个可实现空间拓扑的一种度规，且 $b=0$、$E=1$。
反向结论是对空间拓扑的存在命题。原三元组 $(h,V,\beta)$ 仍须独立验证其零向曲率。
此条件性分类没有从有限算术输入构造洛伦兹度规，第四问仍开放。

该结论只涉及零向收缩。四维 Einstein 方程写成

$$
G_{\mu\nu}+\Lambda g_{\mu\nu}=\frac{8\pi G}{c^4}T_{\mu\nu}.
$$

对任意零向量 $k$，$g(k,k)=0$，所以

$$
\operatorname{Ric}(k,k)=\frac{8\pi G}{c^4}T(k,k).
$$

宇宙学常数项完全消失。纯 $\Lambda$ 真空的完整方程为
$\operatorname{Ric}_g=\Lambda g$，在所有零方向上给出同一个等号
$\operatorname{Ric}_g(k,k)=0$。因此零方向收缩本身对 $\Lambda$ 的大小和符号没有辨识力。
球面和 $S^2\times\mathbb R$ 上述静态积只实现零收敛。其 Ricci 的时间分量为零而空间分量
非零，故这两个构造都不满足纯 $\Lambda$ 真空方程。

在本文的全局紧截面条件下，完整真空方程另有一个更强的判别。取 $K^\flat=g(K,\cdot)$，
$F=dK^\flat$。由 Killing 方程和协变导数换序得
$\nabla^aF_{ab}=-2\operatorname{Ric}_{bc}K^c$。在定向情形，完整真空方程于是给出
$d(*F)=2\Lambda *K^\flat$。在 $t=\mathrm{const}$ 截面上的拉回
$(*K^\flat)|_\Sigma=V\,d\operatorname{Vol}_h$，正负号取决于截面取向而积分绝对值严格为正。
Stokes 定理给出 $0=2\Lambda\int_\Sigma *K^\flat$，故 $\Lambda=0$。
不可定向情形可在定向双覆叠上应用同一论证。[Killing 场的 Komar 恒等式](https://doi.org/10.1103/PhysRev.113.934)

进一步写 $\theta=dt-\beta$、$e^0=V\theta$，取时空取向 $e^0\wedge d\operatorname{Vol}_h$。
则

$$
F=2e^0\wedge dV+V^2d\beta,\qquad
*F=-2*_h dV+V^3\theta\wedge *_h d\beta.
$$

真空下 $d(*F)=0$ 且 $\mathcal L_K(*F)=0$，Cartan 公式给出
$d(V^3*_h d\beta)=0$。因为 $\beta$ 是 $\Sigma$ 上的全局一形式，
$d(\beta\wedge V^3*_h d\beta)=V^3|d\beta|_h^2\,d\operatorname{Vol}_h$。
再用闭截面上的 Stokes 定理得 $d\beta=0$，于是 $d(*F)=0$ 化为 $\Delta_h V=0$。
紧连通性使 $V$ 为常数。局部换时间坐标消去闭 $\beta$ 后，$\operatorname{Ric}_h=0$，
而三维 Ricci 平坦即平坦。故完整纯真空方程在此全局标准平稳范围内只容许
$\Lambda=0$ 的欧氏空间类。该结论来自完整方程和紧截面的积分。

## 一手来源与适用前提

1. A. S. Švarc, “A volume invariant of coverings,” *Dokl. Akad. Nauk SSSR* **105** (1955), 32–34。J. Milnor, “A note on curvature and fundamental group,” *J. Differential Geometry* **2** (1968), 1–7。两篇原始工作建立黎曼覆盖体积与基本群词球的增长比较。[Milnor 原文](https://doi.org/10.4310/jdg/1214501132)
2. M. Gromov, “Groups of polynomial growth and expanding maps,” *Publ. Math. IHÉS* **53** (1981), 53–73。首页引言的 Main theorem 从有限生成和多项式增长推出有限指数幂零子群，§1 重述 Švarc–Milnor 的覆盖体积比较。[Gromov 原文](https://www.numdam.org/item/PMIHES_1981__53__53_0/)
3. H. Bass, “The degree of polynomial growth of finitely generated nilpotent groups,” *Proc. London Math. Soc.* (3) **25** (1972), 603–614。Y. Guivarc’h, “Croissance polynomiale et périodes des fonctions harmoniques,” *Bull. Soc. Math. France* **101** (1973), 333–379。式 (3) 用于有限生成的离散幂零子群，按下中心列商的整数秩计数。[Bass 原文](https://doi.org/10.1112/plms/s3-25.4.603) [Guivarc’h 原文](https://www.numdam.org/item/BSMF_1973__101__333_0/)
4. B. Evans and L. Moser, “Solvable fundamental groups of compact 3-manifolds,” *Trans. Amer. Math. Soc.* **168** (1972), 189–210，§4 的可解群分类。P. Scott, “The geometries of 3-manifolds,” *Bull. London Math. Soc.* **15** (1983), 401–487，§4 的 Seifert 几何、§5 的 Sol 几何和环面丛。几何化后的闭可定向虚拟可解版本可直接核对 Aschenbrenner–Friedl–Wilton，定理 1.20。[Evans–Moser](https://doi.org/10.1090/S0002-9947-1972-0301742-6) [Scott](https://doi.org/10.1112/blms/15.5.401) [定理 1.20](https://arxiv.org/abs/1205.0202)
5. G. Perelman, “Ricci flow with surgery on three-manifolds,” §8.2，以及 “Finite extinction time for the solutions to the Ricci flow on certain three-manifolds,” 引言及定理 1.1，给出闭可定向情形的手术和椭圆化依据。J. Dinkelbach 与 B. Leeb 的 Theorem E、§5.6 及 W. H. Meeks III 与 P. Scott 处理已具相应几何的闭三流形上的光滑有限群作用，用于定向双覆叠的几何下降。[Perelman 手术论文](https://arxiv.org/abs/math/0303109) [Perelman 有限灭绝论文](https://arxiv.org/abs/math/0307245) [Dinkelbach–Leeb](https://arxiv.org/abs/0801.0803) [Meeks–Scott](https://doi.org/10.1007/BF01389073)

在本目录复算。

```sh
python3 -IB ch39-stationary-three-topology-growth.py
```

脚本用标准库和精确整数复算 Bass–Guivarc’h 权和，并逐字计算每个中心字和平面前缀。
固定前缀的中心坐标相差 $c$，不同前缀的平面坐标已不同。半径 $402$ 时，
复算输出 $6\,502\,500$ 个相异元素，所构造字的最大长度为 $398$。
