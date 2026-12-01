# 闭曲面翘曲静态时空的零向 Ricci 面积界

设 $C$ 为闭连通可定向亏格 $g\ge2$ 的曲面，$g_C$ 为任意光滑黎曼度量，$f\in C^\infty(C)$ 且 $f>0$。在 $\mathbb R_t\times C\times S^1_z$ 上取

$$
g_{\mathrm L}=g_C+f^2(-dt^2+dz^2).
$$

令 $g_o=f^{-2}g_C$、$v=f^{-1}$、$a=\min_C v=1/f_{\max}$、$M=\max_C v=1/f_{\min}$、$R=M/a$。物理曲面面积和光学曲面面积为

$$
A_C=\int_C dA_{g_C},\qquad A_o=\int_C dA_{g_o}
    =\int_C f^{-2}\,dA_{g_C},\qquad a^2A_C\le A_o\le M^2 A_C .
$$

空间切片的光学度量为 $h_o=g_o+dz^2$。对任一 $h_o$ 单位向量 $e$，令 $k=\partial_t+e$，$q=k/f$。静止观测者 $u=\partial_t/f$ 满足 $g_{\mathrm L}(u,q)=-1$。记 $B_t=\max[-\operatorname{Ric}_{g_{\mathrm L}}(k,k)]$ 和 $B_u=\max[-\operatorname{Ric}_{g_{\mathrm L}}(q,q)]$，最大值取遍空间切片与单位方向。定义

$$
H=4\pi(g-1),\qquad
C_1=\frac{R+R^{-1}}2,\qquad C_2=\frac{R^2+R^{-2}}2,\qquad
C_u=\max\!\left(1,\frac{R^2+R^{-4}}2\right).
$$

一般静态三维比较与下文的二维比较合起来给出

$$
\boxed{
\begin{aligned}
B_t&\ge \frac{H}{A_o}\max\!\left(\frac{1}{2C_1^2},\,\frac{1}{C_2^2}\right)>0,\\
B_u&\ge \frac{Ha^2}{A_o}\max\!\left(\frac12,\,\frac{1}{C_u^2}\right)
    \ge \frac{H}{R^2 A_C}\max\!\left(\frac12,\,\frac{1}{C_u^2}\right)>0 .
\end{aligned}}
$$

即各归一化下都存在纯曲面传播方向上的零向量，其 Ricci 收缩至多为相应下界的负值。静态基准中的 $A,A_u$ 分别等于这里的 $B_t/2,B_u/2$。两条三维面积界由基准的熵上界直接推出。当 $C_2<\sqrt{2}\,C_1$ 时，二维界严格改进坐标归一化的三维常数。对观测者归一化，改进条件为 $C_u<\sqrt2$。其中 $1\le R\le\sqrt{(1+\sqrt5)/2}$ 时 $C_u=1$，面积界的系数是三维结果的两倍。[固定提交的静态三维比较](https://github.com/the-omega-institute/trureturing-experiments/blob/bdcf4a9d75b1548b711273ffec2453d8c71e75d6/experiments/ch39-omega-research/replay/ch39-static-negative-null-bound.md)

## 曲面体积熵

对闭曲面的任意光滑黎曼度量 $h$，令 $h_{\rm vol}(h)=\lim_{r\to\infty}r^{-1}\log\operatorname{Area}_{\tilde h}B_{\tilde h}(p,r)$，球取在万有覆叠上。闭底空间保证极限存在且与 $p$ 无关。光学切片的万有覆叠为 $(\widetilde C,\tilde g_o)\times\mathbb R$。其半径 $L>1$ 的乘积球包含 $B_{\tilde g_o}(p,\sqrt{L^2-1})\times(-1,1)$，并含于 $B_{\tilde g_o}(p,L)\times(-L,L)$。取体积增长率得到 $h_{\rm vol}(h_o)=h_{\rm vol}(g_o)$，与圆周周期无关。对数内的面积或体积可除以相应的固定单位量，极限只取决于半径的单位。

Katok 的 *Entropy and closed geodesies*，*Ergodic Theory and Dynamical Systems* **2** (1982)，339–365，§1(A) 定义 $h_\sigma$ 为测地流拓扑熵，$P_\sigma^s$ 为按各非平凡自由同伦类的最短长度计数的增长指数。§3(A) 定理 3.1（第 355 页）给出

$$
h_\sigma\ \ge\ P_\sigma^s\ \ge\ \rho_\sigma^{-1}
   \sqrt{\frac{-2\pi\chi(C)}{\operatorname{Area}_\sigma(C)}}\
   \ge\sqrt{\frac{-2\pi\chi(C)}{\operatorname{Area}_\sigma(C)}} ,
$$

其中 $\rho_\sigma$ 是以等面积双曲代表作平均的长度因子。原文 §1(C) 1.5 及 §2(C) 2.6（第 348 页）使用 $P_\sigma^s\le h_{\rm vol}(\sigma)\le h_\sigma$。第一步也可直接由甲板变换计数得到。以固定紧基本域代表每个最短闭曲线的提升起点，把其甲板位移改测于同一固定基点，最多增加两倍该域直径。不同类给出不同甲板变换，轨道点周围的互不相交小球给体积增长下界。Manning 的 *Topological entropy for geodesic flows*，*Annals of Mathematics* **110** (1979)，567–573，是原文 2.6 所引的体积增长极限和拓扑熵比较。这里经 $P_\sigma^s$ 得到体积熵的下界，也可独立如下证明。[Katok 原文，第 348、355 页](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/S0143385700001656) · [Manning DOI](https://doi.org/10.2307/1971239)

统一化取 $h$ 的同类常曲率 $-1$ 代表 $h_0$，写 $h=\lambda^2 h_0$。Gauss–Bonnet 给 $A_0=H$。令 $\mu=A_0^{-1}\int_C\lambda\,dA_{h_0}>0$。以归一化 Liouville 测度在 $T^1(C,h_0)$ 上选起始方向。测地流保持该测度，且其底面边缘测度是 $dA_{h_0}/A_0$。因此每个 $r>1$，半径 $r$ 的双曲径向段的 $h$ 长度 $L_h=\int_0^r\lambda(\gamma(s))\,ds$ 的平均恰为 $\mu r$。对任意 $\epsilon>0$，Markov 不等式给长度至多 $(\mu+\epsilon)r$ 的方向比例至少 $\delta=\epsilon/(\mu+\epsilon)>0$。按起点分解测度，可为每个 $r$ 选一个起点 $x_r$，使它的方向中至少 $\delta/2$ 满足该长度界。

把 $x_r$ 提升到距固定万有覆叠基点 $p$ 的 $h_0$ 距离至多底面直径处。每个合格方向在径向区间 $[r-1,r]$ 的全部点，距此提升起点的 $h$ 距离至多 $(\mu+\epsilon)r$，因为前缀长度随径向参数递增。距 $p$ 至多再加常数 $D=(\max_C\lambda)\operatorname{diam}_{h_0}(C)$。双曲极坐标的环带面积密度为 $\sinh s\,ds\,d\theta$，而 $dA_h\ge(\min_C\lambda)^2dA_{h_0}$。因此

$$
\operatorname{Area}_{\tilde h}B_{\tilde h}(p,(\mu+\epsilon)r+D)
\ \ge\ \pi\delta(\min_C\lambda)^2\,[\cosh r-\cosh(r-1)] .
$$

这对每个 $r>1$ 成立，取指数增长率后令 $\epsilon\downarrow0$，得到 $h_{\rm vol}(h)\ge1/\mu$。Cauchy–Schwarz 给 $\mu^2\le A_h/H$，仅当 $\lambda$ 常数时取等。因此

$$
h_{\rm vol}(h)^2 A_h\ge H ,
$$

且等号恰为常负曲率度量。反向等号由常曲率 $-\kappa^2$ 的球面积 $2\pi(\cosh(\kappa r)-1)/\kappa^2$ 得到。此证明使用合格角比例与完整环带面积，也允许每个半径选不同起点。

## 二维径向 Jacobi 比较

共形写法为 $g_{\mathrm L}=e^{2\varphi}\bar g$，其中 $\bar g=-dt^2+h_o$、$\varphi=-\log v$。用圆球曲率为正的符号，四维 Ricci 的共形变换沿 $k$ 仅留下 $\operatorname{Ric}_{\bar g}(k,k)-2(\operatorname{Hess}_{\bar g}\varphi-d\varphi\otimes d\varphi)(k,k)$。括号内张量为 $-v^{-1}\operatorname{Hess}_{\bar g}v$，故

$$
\operatorname{Ric}_{g_{\mathrm L}}(k,k)
 =K_o |e_C|_{g_o}^2+2v^{-1}\operatorname{Hess}_{g_o}v(e_C,e_C).
$$

$e_C$ 是 $e$ 的曲面分量。联络是光学积联络，$v$ 仅依赖曲面。纯圆方向收缩为零，斜向的收缩等于相应纯曲面方向收缩乘 $|e_C|_{g_o}^2$。单位方向丛紧致，所以上面定义的两个最大值都存在。正值一旦成立，最大值便在纯曲面方向达到。

在光学曲面万有覆叠上取单位速径向最短测地线 $\gamma$。直到切点前，标量 Jacobi 密度 $j>0$ 满足 $j''=-K_o j$、$j(0)=0$、$j'(0)=1$。曲面单位向量的零向收缩给

$$
j''\le (B_t+2v''/v)j,\qquad
j''\le (B_u/v^2+2v''/v)j .
$$

这里 $v$ 和导数均沿 $\gamma$。令 $w=j/v^2$、$P=v^4w'=v^2j'-(v^2)'j$。利用 $(v^2)''/v^2=2v''/v+2(v'/v)^2$ 得

$$
w'=P/v^4,\qquad
P'\le B_t v^4 w,\qquad P'\le B_u v^2 w .
$$

两条上界均舍去了项 $-2(v'/v)^2 v^4w\le0$。若对应的 $B=0$，$P\le P(0)=v(0)^2$ 使 $j=O(r)$，与正体积熵矛盾。

对 $B_t>0$，取 $Y=P_+/(\sqrt{B_t}\,a^2 M^2)$、$X=v^4/(a^2M^2)\in[R^{-2},R^2]$。在 $P>0$ 时，$w'=\sqrt{B_t}\,X^{-1}Y$、$Y'\le\sqrt{B_t}\,Xw$。对 $E=w^2+Y^2$，用 $2wY\le E$ 得 $E'\le 2C_2\sqrt{B_t}\,E$。在 $P\le0$ 时 $E'\le0$，因为 $P_+^2$ 在零处可微且 $ww'\le0$。故 $j(r)\le v(r)^2\sqrt{E(0)}\exp(C_2\sqrt{B_t}\,r)$。

对 $B_u>0$，改取 $Y=P_+/(a^3\sqrt{B_u})$、$X=v/a\in[1,R]$。在 $P>0$ 时，$w'=(\sqrt{B_u}/a)X^{-4}Y$、$Y'\le(\sqrt{B_u}/a)X^2w$。函数 $X^{-4}+X^2$ 在 $X>0$ 上凸，故区间最大值为 $2C_u$。仍有 $E'\le2C_u(\sqrt{B_u}/a)E$，$P\le0$ 时 $E'\le0$。这里 $R^2+R^{-4}-2=(R^2-1)(R^4-R^2-1)/R^4$ 给出上述 $C_u=1$ 的区间。

前因子由 $0<a\le v\le M$ 统一控制。积分切点前的 $j$ 得到球面积上界。最短径向线段内部无共轭点，切割轨迹在极坐标面积公式中为零测。于是

$$
h_{\rm vol}(g_o)\le C_2\sqrt{B_t},\qquad
h_{\rm vol}(g_o)\le (C_u/a)\sqrt{B_u}.
$$

坐标界的改进区间也可写成 $C_1<(\sqrt2+\sqrt{10})/4$，因为 $C_2=2C_1^2-1$。完全沿用三维比较时，只有 $h_{\rm vol}(g_o)\le\sqrt2 C_1\sqrt{B_t}$ 和 $h_{\rm vol}(g_o)\le\sqrt2\sqrt{B_u}/a$。

首节两条面积界的等号要求 $g_o$ 常负曲率，因为非常曲率时 $h_{\rm vol}(g_o)^2 A_o>H$。若 $K_o=-\kappa_o^2$ 而 $R>1$，在 $v$ 的全局最大点有 $\operatorname{Hess}_{g_o}v\le0$，故 $B_t\ge\kappa_o^2$、$B_u\ge M^2\kappa_o^2$。此时 $H/A_o=\kappa_o^2$，坐标界系数小于 $1$，观测者界系数至多为 $1$ 且 $a<M$。因此两条面积界均严格。常翘曲且 $g_o$ 常负曲率时，两条界均达到。

## 三盖、归一化与可达性

书中的循环三盖以椭圆曲线为底，有两个全分歧点。Riemann–Hurwitz 给 $\chi(C)=3\cdot0-2(3-1)=-4$，$g=3$，故 $H=8\pi$。在公开鞍点的面积参数 $u_{\rm area}$ 下，$A_C=2\pi u_{\rm area}$ 且 $K_C=-4/u_{\rm area}$。以下用物理长度单位 $\ell$ 写原壳归一 $u_{\rm area}=\ell^2$，即 $K_C=-4/\ell^2$。如 $f$ 在此固定物理曲面上变化，$A_o=2\pi\ell^2\langle f^{-2}\rangle_{g_C}$，其中平均按 $dA_{g_C}/A_C$。保留光滑分歧曲面的正定度量，全分歧处也适用。[书中三盖](https://github.com/the-omega-institute/trureturing-books/blob/f54e34484ecc530a3b5aa10a0c5e494bdd28881c/books/omega-unification/zh/ch08-flavor-hierarchy-and-ckm.md#L36) · [公开鞍点面积、曲率与归一](https://github.com/the-omega-institute/trureturing-experiments/blob/bdcf4a9d75b1548b711273ffec2453d8c71e75d6/experiments/ch39-omega-research/replay/ch39-lorentz-product-flux-obstruction.md)

在这个归一化下，$H/A_o=4/(\ell^2\langle f^{-2}\rangle_{g_C})$，$Ha^2/A_o=4/(\ell^2 f_{\max}^2\langle f^{-2}\rangle_{g_C})$。若三盖仅给定光滑曲面而物理度量任取，面积界仍按 $H=8\pi$ 使用 $A_C,A_o$ 的实际值。

对任意常值 $f=f_0>0$，$A_o=A_C/f_0^2$，光学曲率为 $f_0^2K_C=-4f_0^2/\ell^2$，球增长熵为 $2f_0/\ell$。原度量是直积，纯曲面单位方向给出

$$
B_t=4f_0^2/\ell^2,\qquad B_u=4/\ell^2 .
$$

两条二维界齐达等号，三维的两条面积界分别只有 $2f_0^2/\ell^2$ 和 $2/\ell^2$。同一等号计算适用于每个 $g\ge2$ 的任意常负曲率和常翘曲。常翘曲时，固定物理面积而允许任意 $g_C$，$B_u= -\min K_C\ge H/A_C$，且等号由曲率连续性与 Gauss–Bonnet 强制 $K_C$ 常数。

对固定 $K_C=-4/\ell^2$ 与任意变 $f$，还有曲率更强的局部证书。取 $f$ 的全局最大点和该点 $\operatorname{Hess}_{g_C} f$ 的较大本征值 $\lambda_2$ 对应的单位向量 $\hat e$。记另一本征值为 $\lambda_1$。从翘曲积的 Ricci 公式，纯曲面方向 $q=u+\hat e$ 的收缩为

$$
\operatorname{Ric}_{g_{\mathrm L}}(q,q)
 =K_C+\frac{\Delta f-2\operatorname{Hess}_{g_C}f(\hat e,\hat e)}{f}
    +\frac{|\nabla f|_{g_C}^2}{f^2}
 =K_C+\frac{\lambda_1-\lambda_2}{f_{\max}}\le -4/\ell^2 .
$$

在极值点使用了 $df=0$ 和 $\lambda_1\le\lambda_2$。同一个 $k=f_{\max}q$ 给 $B_t\ge4 f_{\max}^2/\ell^2$。局部证书也适用于任意 $g_C$ 上 $f$ 的临界点，右端曲率取该点的 $K_C$。固定常负曲率时，下界在包含常 $f$ 的类中最优。对同一曲面，取光滑非恒定 $\psi$、$f=f_0(1+\epsilon\psi)$ 并令 $\epsilon\to0$，曲率收缩随 $f$ 的两阶导数一致趋于常翘曲情形，因此两个下界也可由变 $f$ 的族逼近。[公开翘曲 Ricci 恒等式](https://github.com/the-omega-institute/trureturing-experiments/blob/bdcf4a9d75b1548b711273ffec2453d8c71e75d6/experiments/ch39-omega-research/replay/ch39-lorentz-warped-null-energy.md)

若 $t,z$ 用长度单位，$f$ 无量纲，$A_C,A_o$ 以长度平方计，$B_t,B_u$ 以长度负二次方计。若 $t,z$ 同用秒（$z$ 按固定速度折算），$f$ 以长度每秒计，$A_o$ 以秒平方计，$B_t$ 以秒负二次方计。$A_C$ 和 $B_u$ 仍分别是长度平方和长度负二次方。$t,z$ 同时重标为 $\alpha t,\alpha z$ 时，$f\mapsto f/\alpha$、$A_o\mapsto\alpha^2A_o$、$B_t\mapsto B_t/\alpha^2$，$B_u$ 与 $a^2/A_o$ 不变。

四维 Einstein 方程采用 $8\pi G/c^4$ 耦合。沿 $q$ 收缩时迹项与 $\Lambda$ 项都为零。在静态正交标架中，时间反射给出 $T(u,\hat e)=0$，其中 $\hat e=e/f$ 为物理空间单位向量。能量密度 $\rho=T(u,u)$ 和方向压强 $p_{\hat e}=T(\hat e,\hat e)$ 满足

$$
\min(\rho+p_{\hat e})=-\frac{c^4}{8\pi G}B_u
\ \le\ -\frac{c^4}{8\pi G}\frac{Ha^2}{A_o}
               \max\!\left(\frac12,\frac{1}{C_u^2}\right)<0 .
$$

原壳固定 $K_C=-4/\ell^2$ 的局部证书使右端可取 $-c^4/(2\pi G\ell^2)$，单位为能量密度。它在常翘曲时达到。曲率尺度 $\ell$ 来自所指定物理度量。任意满足点态 NEC 的物质源都被排除，包括正耦合实 Maxwell 场，其零向应力是与零向量正交的协向量 $\iota_q F$ 的非负范数平方乘正系数。

## 适用范围与复算

已证明范围为指定的光滑闭曲面与平坦正交洛伦兹纤维。把 $z$ 解紧为 $\mathbb R$ 时光学万有覆叠相同，最大值仍由紧底曲面及单位方向确定，故各界继续成立。对固定 $R>1$、任意底度量的最优面积常数仍待确定。有限壳到所用光滑度量、归一化尺度及零向曲率的极限对应仍需证明。第四问中的相互作用洛伦兹自旋二极限、绝对牛顿标度和辐射稳定微正暗能量仍开放，原四问均保持开放。[第四问原文](https://github.com/the-omega-institute/trureturing-books/blob/f54e34484ecc530a3b5aa10a0c5e494bdd28881c/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q4-lorentzian-gravity-and-dark-energy)

在本目录以 Python 3 标准库执行。程序直接从有理度量的坐标一、二阶导数复算零向 Ricci，检验三盖 Euler 数、单位缩放、常翘曲各界、二维比较的系数与变翘曲极值点。熵不等式和比较的极限由上面的解析证明给出。[复算程序](ch39-genus-area-null-bound.py)

~~~sh
python3 -IB ch39-genus-area-null-bound.py
shasum -a 256 ch39-genus-area-null-bound.md ch39-genus-area-null-bound.py
~~~
