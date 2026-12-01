# 一般标准平稳时空的零收敛与体积增长障碍

## 结论与归一化

设 $\Sigma$ 是光滑闭连通 $n$ 维流形，$n\ge2$，时空为 $\mathbb R\times\Sigma$，度规为

$$
g=-V^2(dt-\beta)^2+h,\qquad V>0,\qquad b=\max_\Sigma V|\beta|_h<1,
$$

其中 $V,h,\beta$ 光滑且与时间无关，$h$ 正定。取圆球 Ricci 为正的曲率号规。置 $K=\partial_t$，以 $K$ 定未来方向，令

$$
v_- = \min_\Sigma V,\qquad v_+ = \max_\Sigma V,\qquad
m=n-1,\qquad C=\frac{v_+^2}{v_-}\frac{1+b}{1-b}.
$$

只在未来零向量 $k$ 满足 $E=-g(K,k)=1$ 时定义

$$
\kappa_*^2=\max\left\{0,\max_{x,k:E=1}\frac{-\operatorname{Ric}_g(k,k)}{m}\right\}.
$$

第二个最大值在时间平移商的紧单位方向球丛上取得。闭连通空间在 $n=0,1$ 时的万有覆盖至多线性增长，故指数增长的假设自动排除这两个维数。将 $h$ 拉回空间万有覆盖 $\widetilde\Sigma$，令

$$
H=\limsup_{R\to\infty}\frac{\log\operatorname{Vol}_h B_h(p,R)}{R}.
$$

该数与基点无关。则有

$$
\boxed{H\le m\,C\kappa_*}\, .
$$

更强的有限半径估计是，若所有归一零方向满足 $\operatorname{Ric}_g(k,k)\ge-m\kappa^2$，记 $S_\kappa(s)=\sinh(\kappa s)/\kappa$（$\kappa=0$ 时为 $s$），则

$$
\boxed{\operatorname{Vol}_h B_h(p,R)
\le \frac{|\mathbb S^{n-1}|}{v_- V(p)^m}
\int_0^{CR} S_\kappa(s)^m\,ds.}
$$

故在全零收敛条件下，万有覆盖的球体积至多按 $R^n$ 增长；只要 $H>0$，就存在 $E=1$ 的零向量使

$$
\operatorname{Ric}_g(k,k)\le-\frac{H^2}{(n-1)C^2}<0.
$$

以上结论在上述全局标准平稳分解与 $b<1$ 的条件下，容许任意 $d\beta$。[静态定量障碍](ch39-static-negative-null-bound.md) · [静态多项式词增长](ch39-static-null-volume-growth.md)

## 1. 万有覆盖、Fermat 长度和仿射长度

以下在 $\widetilde M=\mathbb R\times\widetilde\Sigma$ 上论证。度规与 $K,V,h,\beta$ 由覆盖拉回。覆盖局部等距，曲率下界及 $v_-,v_+,b$ 保持。$h$ 完备，因为底空间紧致，测地线在底空间延长后可以提升。零向量 $k=(\dot t,w)$ 的未来条件给出

$$
E=V^2(\dot t-\beta(w))>0,\qquad |w|_h=E/V.
$$

Killing 方程保证 $E$ 沿仿射零测地线恒定。所有非零零方向都可正向定标为 $E=1$，故

$$
|w|_h=1/V,\qquad \dot t=V^{-2}+\beta(w),\qquad
\dot t\ge(1-b)/V^2>0.
$$

度规逆给出 $g^{-1}(dt,dt)=-V^{-2}+|\beta|_h^2<0$，故 $t$ 为时间函数。更一般地，任意未来因果曲线满足 $\dot t\ge F(w)$，零曲线恰取等号，其中

$$
F(w)=V^{-1}|w|_h+\beta(w),\qquad
c_-|w|_h\le F(w)\le c_+|w|_h,
\quad c_-=(1-b)/v_+,\quad c_+=(1+b)/v_- .
$$

这是光学黎曼度规 $V^{-2}h$ 的强凸 Randers 度规，因为 $|\beta|_{V^{-2}h}<1$。它在覆盖上前向、后向完备。事实上对应的有向长度距离 $d_F$ 由 $c_-d_h$ 和 $c_+d_h$ 夹住，前向或后向 Cauchy 序列都在 $h$ 中收敛，且通过上界得到相应的 $F$ 收敛。Finsler Hopf–Rinow 定理保证每个 $q\ne p$ 有一条光滑正则的前向最短曲线 $x$。也可用双边长度界、$h$ 的紧闭球及弧长参数的紧性作直接极小化，再用强凸性和局部正常邻域得到极小线的光滑性。

从 $(0,p)$ 按 $t(s)=\int_0^s F(\dot x)\,du$ 提升这条曲线为未来零曲线，重参数化使 $ds=V\,dl_h$，即 $E=1$。这条提升最早抵达 $\mathbb R\times\{q\}$。它确为仿射零测地线，证明如下。写 $k$ 为切向，$a=\nabla_k k$，因 Killing 方程及 $E$ 恒定有 $g(K,a)=0$。任取固定空间端点的光滑空间变分，再按未来零条件积分提升，记其切变场 $J$。所有变分曲线皆零，故 $g(D_sJ,k)=0$。由 $\partial_s g(J,k)=g(J,a)$ 积分得

$$
\int g(J,a)\,ds=-T'(0)=0,
$$

其中 $T$ 为终点到达时刻，$T'(0)=0$ 来自 Fermat 最短性。空间变分场可任意选取紧支撑；因为 $g(K,a)=0$，同一空间变分的任意时间分量给出相同的 $g(J,a)$。变分基本引理给出 $a=0$。

归一零测地线在底空间的归一方向球丛上具有光滑的约化测地线流。这个球丛紧致，流在全部仿射时间存在。时间分量 $\dot t$ 有界，积分后也能全时延长。于是从固定初点出发的全部归一零射线可在空间覆盖上延长到所有 $s\ge0$。此处用到了局部等距的路径提升性质。

若 $d_h(p,q)\le R$，则上述最短曲线的仿射长度 $s_q$ 满足

$$
s_q=\int V\,dl_h\le v_+ L_h(x)
\le v_+ c_-^{-1}d_F(p,q)
\le v_+ c_-^{-1}c_+R=CR.
$$

这个估计只涉及 $\beta$ 的范数上界，最短曲线一般是非可逆的 Finsler 测地线。

## 2. 到达时间二阶变分排除内部屏幕共轭点

固定一条上述最早到达的仿射零射线 $\gamma:[0,L]\to\widetilde M$，平行输运初点的 $m$ 个正交单位屏幕向量 $e_i$，取为 $k^\perp$ 中与 $k$ 独立的正定子空间标架。屏幕商 $k^\perp/\mathbb R k$ 有正定内积，平行输运保持它。令 $\mathcal R_{ij}=g(R(e_j,k)k,e_i)$。它对称并满足

$$
\operatorname{tr}\mathcal R=\operatorname{Ric}_g(k,k).
$$

取另一零向量 $N$ 使 $g(N,k)=-1$ 且 $N$ 与各 $e_i$ 正交，在 $(k,N,e_i)$ 零标架中求曲率迹即可。两个零标架的交叉项分别因 $R(k,k)=0$ 及 $g(R(N,k)k,k)=0$ 消去。

对任意沿 $\gamma$ 的 $J\in k^\perp$ 且首尾为零的分段光滑场，可以任取其空间投影 $Y$，以 $x_u(s)=\exp^h_{x(s)}(uY(s))$ 作空间变分，按未来零条件提升。得到的变分场 $\widehat J$ 满足 $g(\widehat J,k)=0$，因为初点固定，且 $\partial_s g(\widehat J,k)=g(D_s\widehat J,k)=0$。它与 $J$ 同空间投影，差为 $fK$。由 $g(K,k)=-1$ 得 $f=0$，所以 $\widehat J=J$。小 $u$ 时各段速度仍非零，起终空间点固定，终点时刻 $T(u)$ 具有极小值。这里的变分参数区间固定为原仿射区间，毋须要求邻近曲线是仿射测地线。

对始终为零的曲线能量 $\frac12\int_0^L g(\dot\gamma_u,\dot\gamma_u)\,ds=0$ 作二阶变分。首端固定，尾端是 $(T(u),q)$，故 $T'(0)=0$ 且尾端的变分加速度为 $T''(0)K$。因 $g(K,k)=-1$，二阶边界项为 $-T''(0)$，从而

$$
0\le T''(0)=I(J,J)
=\int_0^L\big[g(D_sJ,D_sJ)-g(R(J,k)k,J)\big]\,ds.
$$

分段光滑情形在各段作变分，内部边界项由连续变分场及原射线的光滑切向抵消。指标型 $I$ 只依赖屏幕分量，因为增加任意 $f k$ 不改变两项被积式。于是 $I$ 在首尾为零的屏幕场上半正定。

若存在内部屏幕共轭时刻 $s_0\in(0,L)$，则屏幕 Jacobi 方程 $y''+\mathcal R y=0$ 有非零解 $y(0)=y(s_0)=0$。在 $s_0$ 后延拓为零，得分段光滑屏幕场 $\widetilde y$，有 $I(\widetilde y,\widetilde y)=0$。任取两端为零的光滑场 $z$，分部积分给 $I(\widetilde y,z)=\langle y'(s_0),z(s_0)\rangle$。ODE 唯一性保证 $y'(s_0)\ne0$，故取 $z(s_0)=y'(s_0)$，则 $I(\widetilde y-\epsilon z,\widetilde y-\epsilon z)<0$ 对足够小的 $\epsilon>0$ 成立，矛盾。

屏幕共轭与通常零测地线上的点共轭等价。屏幕 Jacobi 解可提升为正交于 $k$ 的 Jacobi 场 $J$，初值为 $J(0)=0$；若其屏幕分量在 $s_0$ 为零，则 $J(s_0)=c k(s_0)$，减去平凡 Jacobi 场 $(cs/s_0) k$ 即得到两端为零且非平凡的全 Jacobi 场。反过来，两端为零的全 Jacobi 场满足 $g(J,k)''=0$，故 $g(J,k)=0$。若其屏幕分量恒零，则 $J=f k$ 且 $f''=0$，两端为零迫使 $J=0$。本证明允许第一共轭点恰在终点，届时屏幕行列式连续地降至零。

## 3. 角初值与 Sachs 比较

固定 $p$，用 $h_p$ 的单位方向球 $u\in S_p\widetilde\Sigma$ 参数化所有 $E=1$ 的初始零向量

$$
k_0(u)=\left(V(p)^{-2}+\beta_p(u)/V(p),\ u/V(p)\right).
$$

定义水平提升 $\mathcal H(w)=(\beta(w),w)$。若 $\xi$ 是方向球的单位切向量，则 $\partial_\xi k_0=\mathcal H(\xi)/V(p)$。角 Jacobi 场 $J_i=\partial_{\xi_i}\gamma_u(s)$ 有 $J_i(0)=0$、$D_sJ_i(0)=\mathcal H(\xi_i)/V(p)$。由零测地线变分，$g(J_i,k)=0$ 沿射线恒成立。初点处 $\mathcal H(\xi_i)$ 正好构成正交单位屏幕标架。

将角场投影到平行屏幕标架，列坐标组成 $m\times m$ 矩阵 $D(s)$，满足

$$
D''+\mathcal R D=0,\qquad D(0)=0,\quad D'(0)=I_m/V(p).
$$

首个屏幕共轭点之前，$\det D>0$。Wronskian $D^{\mathsf T}D'-D'^{\mathsf T}D=0$ 恒成立，故形变算子 $B=D'D^{-1}$ 对称。这一步来自从一点发出的零射线束，容许原平稳度规的 $d\beta\ne0$。它给出无扭曲的屏幕束。令 $j=(\det D)^{1/m}$，由矩阵 Riccati 方程 $B'+B^2+\mathcal R=0$ 取迹得

$$
\frac{j''}{j}=-\frac{\operatorname{Ric}_g(k,k)}m
-\frac{\operatorname{tr}(B^2)}m+\frac{(\operatorname{tr} B)^2}{m^2}\le\kappa^2,
\qquad j(0)=0,\quad j'(0)=1/V(p).
$$

取 $z=S_\kappa$，则 $z''=\kappa^2 z$、$z'(0)=1$，从而 $(j'z-jz')'\le0$，初点极限为零。故 $j/z$ 非增且初点极限为 $1/V(p)$，即

$$
0<\det D(s)\le\left(\frac{S_\kappa(s)}{V(p)}\right)^m.
$$

首个共轭点处取连续极限，上界仍成立。零曲率下界 $\kappa=0$ 时 $S_0(s)=s$。

## 4. 空间投影体积 Jacobian 与覆盖

记零射线当前切向为 $k=(\dot t,w)$，$|w|_h=1/V$。设 $J=(\tau,Y)\in k^\perp$。用 $g(J,k)=0$ 和 $V^2(\dot t-\beta(w))=1$ 得

$$
\tau-\beta(Y)=h(Y,w),\qquad
 g(J,J')=h(Y,Y')-V^2h(Y,w)h(Y',w)=h(Y_\perp,Y'_\perp)
$$

对任意两个正交于 $k$ 的场 $J,J'$ 成立，其中 $Y_\perp$ 是相对 $w$ 的 $h$ 正交投影。因此 $k^\perp/\mathbb R k$ 到 $w^\perp$ 的空间正交投影是等距同构。角 Jacobi 场的屏幕 Gram 行列式为 $|\det D|^2$。径向导数的空间分量是 $w$，由 Gram 行列式或楔积公式可知，空间投影映射

$$
P(s,u)=\pi_\Sigma\gamma_u(s)
$$

关于 $ds\,d\sigma_{h_p}(u)$ 和 $d\operatorname{Vol}_h$ 的绝对 Jacobian 恰为

$$
J_hP=|w|_h\sqrt{\det[g(J_i,J_j)]}=\frac{|\det D(s)|}{V(P(s,u))}.
$$

此式在角场屏幕退化时也成立。漂移项在屏幕等距关系中被精确消去，径向因子仍为 $1/V$。

为覆盖整个球，取可测的最短参数集合

$$
A_R=\{(s,u):0<s\le CR,\ d_h(p,P(s,u))\le R,\
t(s,u)=d_F(p,P(s,u))\}.
$$

各项连续，因而集合 Borel 可测。每个 $q\in B_h(p,R)\setminus\{p\}$ 都有至少一个最短提升给出原像，$s_q\le CR$。第 2 节保证 $A_R$ 的每个参数处于该射线首个屏幕共轭点之前或恰在该点，因此 Jacobian 上界有效。面积公式按原像个数计入体积，故

$$
\operatorname{Vol}_h B_h(p,R)
\le\int_{A_R}J_hP(s,u)\,ds\,d\sigma_{h_p}(u)
\le \frac{|\mathbb S^{n-1}|}{v_- V(p)^m}\int_0^{CR}S_\kappa(s)^m\,ds.
$$

映射在有限闭参数圆柱上光滑，局部 Lipschitz，适用面积公式，且原点体积为零。多条最短射线只增大计重积分。首个共轭点恰为终点时 Jacobian 为零，面积公式也纳入了这些端点，毋须假设切割集光滑或径向映射全局单射。

取 $\kappa=0$ 得 $\operatorname{Vol}_h B_h(p,R)\le|\mathbb S^{n-1}|C^nR^n/(n v_-V(p)^m)$。取 $\kappa>0$，利用 $S_\kappa(s)\le e^{\kappa s}/(2\kappa)$ 并取对数增长率，得到 $H\le m\kappa C$，尤其可取 $\kappa=\kappa_*$. 基点更换时用三角不等式把两个基点的球互相包含在半径大小相差一个固定常数的球内，故上极限相同。

## 5. 亏格三乘圆、源条件与时间换规

设 $\Sigma=C_g\times S^1$，$C_g$ 为闭定向亏格 $g\ge2$ 的曲面。由曲面群表示 $\prod_{i=1}^g[a_i,b_i]=1$，令 $b_i\mapsto1$、$a_i\mapsto$ 自由基，给出 $\pi_1(\Sigma)\twoheadrightarrow F_g$。取同基点的 $g$ 条光滑环路映到自由基，各自的 $h$ 长度与反向长度均至多 $D_0>0$。长度 $N$ 的约化字给出 $2g(2g-1)^{N-1}$ 个不同甲板轨道点，距提升基点至多 $ND_0$。取足够小的提升球 $B_h(p,\delta)$，其甲板平移两两不交且各有相同正体积。它们包含在 $B_h(p,ND_0+\delta)$ 中。故 $H\ge\log(2g-1)/D_0$，特别是亏格三时

$$
\min_{E=1}\operatorname{Ric}_g(k,k)\le
-\frac{\log^2 5}{2C^2D_0^2}.
$$

这是对任意给定 $V,h,\beta$ 的定量界，$D_0$ 也由给定的 $h$ 决定。四维 Einstein 方程沿任意零方向收缩时，宇宙学常数项和标量曲率项皆消去。正耦合常数 $8\pi G/c^4$ 下，零收敛与零能量条件等价。对于此处的任意标准平稳度规，满足全 NEC 的实物质源均被排除。平稳观测者的单位时向量 $U=K/V$，局部观测者归一化的零向量为 $q=Vk$，故 $T(q,q)=V^2\operatorname{Ric}(k,k)c^4/(8\pi G)$，也有负值。平稳漂移允许能流，$T(q,q)$ 包含 $2T(U,e)$，其中 $q=U+e$、$e$ 为水平单位空间方向。

在全局换规 $t'=a t+f(x)$、$a>0$、$f$ 光滑单值时，同一时空度规写为

$$
V'=V/a,\qquad \beta'=a\beta+df,\qquad h'=h,\qquad
K'=K/a,\qquad F'=aF+df.
$$

当 $\max V'|\beta'|_h<1$ 时，新 Fermat 度规仍强凸。固定空间端点的路径长度增添同一个端点差 $f(q)-f(p)$ 并乘以 $a$，最短空间曲线保持。新归一零向量为 $k'=a k$（视为同一时空中的几何向量），对应仿射参数 $s'=s/a$；$\kappa_*'=a\kappa_*$，角屏幕初值 $1/V'(p)=a/V(p)$，故 $S_{\kappa_*'}(s')/V'(p)=S_{\kappa_*}(s)/V(p)$。单位径向参数的 Jacobian 增加 $a$ 倍，同时 $ds'=ds/a$，体积积分保持。若 $f=0$，则 $b'=b$、$C'=C/a$，熵界的数值也保持。一般 $df\ne0$ 时 $b'$ 可以变动，$C'$ 中的漂移因子应重新计算。实际 $H$、同一几何零线的 Ricci 符号和最短曲线集合保持。对于失去 $b'<1$ 的新坐标，可回到原有的正定 Randers 时间截面使用上述结论。

若 $h$ 改取任意另一闭空间黎曼度规，其拉回度规与原度规有全局双边长度及体积比较，故 $H>0$ 是此闭空间的拓扑增长性质。平坦三环面配常数 $V$ 和常数 $\beta$（$V|\beta|<1$）达到 $R^3$ 型增长且零 Ricci；在其覆盖上空间射线为 $P(s,u)=p+su/V$，屏幕面积为 $(s/V)^2$，体积密度为 $s^2/V^3$。常漂移可在底空间具有非零周期，因此该检验也覆盖不能用单值时间换规全局消掉的 $\beta$。一般的 $d\beta\ne0$ 情形由前述指标型与屏幕证明涵盖。

## 6. 公开数学依据与有理复算

整个零收敛至体积增长的推导见上文。所用的标准背景包括以下文献，可作为后续书面证明的引用起点。

- D. Bao, S.-S. Chern, Z. Shen, *An Introduction to Riemann–Finsler Geometry*, Springer, 2000，关于 Randers 强凸性、完备性与 Finsler Hopf–Rinow 定理。
- E. Caponio, M. A. Javaloyes, M. Sánchez, *On the interplay between Lorentzian causality and Finsler metrics of Randers type*, Revista Matemática Iberoamericana 27 (2011), 919–952，关于标准平稳 Lorentz 度规的 Fermat 距离与因果关系。[arXiv:0903.3501](https://arxiv.org/abs/0903.3501)
- B. O'Neill, *Semi-Riemannian Geometry with Applications to Relativity*, Academic Press, 1983，关于半黎曼 Jacobi 场、指标型和零共轭点。
- L. C. Evans, R. F. Gariepy, *Measure Theory and Fine Properties of Functions*, revised edition, CRC Press, 2015，关于 Lipschitz 映射的面积公式。

本次文件检索限定在书库工作树内，文献条目来自标准数学资料的书目知识，尚未逐页核对原著。非静态部分的变分、Jacobi 比较和投影公式已独立写出，可直接复核。

在本目录执行

```sh
python3 -IB ch39-stationary-null-volume-growth.py
```

复算使用 Python 标准库的有理数，并复用 [已有的二阶度规数据计算器](ch39-lorentz-fiber-cone-rigidity.py)。它在 $n=2,3,4,5$ 的坐标局部数据中分别检查 $E=1$、零条件、角初值、屏幕内积及投影 Jacobian（含反向取向和退化共轭型数据），四组都取 $d\beta_{xy}=1/3$ 且 lapse 和空间度规有非零导数。时间换规带非零 $df$、Hessian 及三阶导数，独立重算 Ricci，在四组例中均确证 $a=3/2$ 时 $\operatorname{Ric}(k',k')=(9/4)\operatorname{Ric}(k,k)$。平坦常漂移例给屏幕面积 $121/49$，空间 Jacobian $242/147$。固定端点的平坦横向变化 $x_u(s)=(s/V,u s(1-s),0)$ 在 $0\le s\le1$ 上给出到达时间二阶变分与屏幕指标型的共同值 $1/3$。另取 $v_-=1/2,v_+=3/2,b=2/5$，得到 $C=21/2$，在时间缩放 $a=5/3$ 时变为 $63/10$。有理复算检验局部公式的归一化与符号，覆盖及任意度规的全局结论由上述解析推导保证。[复算源码](ch39-stationary-null-volume-growth.py)

本结果给出第四问中光滑全局平稳经典引力候选的拓扑障碍。达到第四问的第一性原理目标还需从原有限算术作用建立对应连续几何及有效方程，导出四维相互作用自旋二极限、牛顿常数与暗能量。原四问仍开放。
