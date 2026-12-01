# 静态时空的负零向 Ricci 下界

## 结论

令 $g_{\mathrm L}=-b^2dt^2+h$ 为 $\mathbb R\times S$ 上的光滑静态度规。$S$ 是无边界紧连通流形，$n=\dim S>1$，$b>0$ 和 $h$ 与 $t$ 无关。记 $m=n-1$、$h_o=b^{-2}h$、$v=b^{-1}$。设

$$
a=\min_S v,\qquad M=\max_S v,\qquad R_v=M/a,\qquad
C=\frac{R_v+R_v^{-1}}2 .
$$

沿光学单位方向 $e$ 取 $k=\partial_t+e$，定义
$A=\max\{0,\sup_{x,e}[-\operatorname{Ric}_{g_{\mathrm L}}(k,k)/m]\}$。
体积熵 $h_{\rm vol}$ 用 $(S,h_o)$ 的万有覆叠上的光学球与光学体积定义。则

$$
h_{\rm vol}\le m C\sqrt A\le m R_v\sqrt A .
$$

若 $\pi_1(S)$ 映满 $F_d$（$d\ge2$），且有同基点的 $d$ 条环路映为一个自由基，光学长度都不超过 $D$，则

$$
\frac{\log(2d-1)}{D}\le h_{\rm vol},\qquad
A\ge \left[\frac{\log(2d-1)}{m C D}\right]^2
  \ge \left[\frac{a}{M}\frac{\log(2d-1)}{m D}\right]^2>0 .
$$

在 $S=C_g\times S^1$ 上，$C_g$ 是闭可定向属 $g\ge2$ 曲面，故 $n=3$。投影到曲面后，在标准关系 $\prod_{i=1}^g[\alpha_i,\beta_i]=1$ 中令 $\beta_i\mapsto 1$、$\alpha_i\mapsto x_i$，即得 $d=g$。有限的 $D$ 可取这些基点环路的光学长度最大值。

## 从光学曲率到球体积

取使圆球 Ricci 为正的符号约定。写 $\bar g=-dt^2+h_o$ 与 $g_{\mathrm L}=e^{2\varphi}\bar g$，其中 $\varphi=-\log v$。共形变化的联络差为 $X(\varphi)Y+Y(\varphi)X-\bar g(X,Y)\bar\nabla\varphi$。取曲率迹并沿 $\bar g$ 的零向 $k$ 收缩时，倍乘 $\bar g$ 的项消失，余项为 $-m(\bar\nabla^2\varphi-d\varphi\otimes d\varphi)(k,k)$。乘积度规与时间无关性于是给出

$$
\operatorname{Ric}_{g_{\mathrm L}}(k,k)=
\operatorname{Ric}_{h_o}(e,e)+m\,v^{-1}\operatorname{Hess}_{h_o}v(e,e).
$$

在完备的光学万有覆叠上固定基点。沿一条从该点出发的单位速测地线 $\gamma(r)$，把 $v$ 拉回到这条射线上。在平行正交标架中，法向 Jacobi 矩阵 $J$ 满足 $J(0)=0$、$J'(0)=I$、$J''+\mathcal R J=0$，其中 $\mathcal R X=\mathrm{Riem}(X,\dot\gamma)\dot\gamma$。第一共轭点之前 $J$ 可逆且 $\det J>0$。Wronskian $J^{\mathsf T}J'-J'^{\mathsf T}J$ 恒为零，故 $B=J'J^{-1}$ 对称。令 $j=(\det J)^{1/m}$，则 $j(0)=0,\ j'(0)=1$。对 $B'+B^2+\mathcal R=0$ 取迹，再用 $\operatorname{tr}(B^2)\ge(\operatorname{tr}B)^2/m$，得

$$
\frac{j''}{j}
=-\frac{\operatorname{Ric}_{h_o}(\dot\gamma,\dot\gamma)}m
 -\frac{\operatorname{tr}(B^2)}m+\frac{(\operatorname{tr}B)^2}{m^2}
\le A+\frac{v''}{v}.
$$

设 $w=j/v$、$P=v^2w'$。于是

$$
P'=v j''-v''j\le A v^2w,\qquad w'=P/v^2,\qquad
w(0)=0,\quad P(0)=v(0).
$$

若 $A=0$，则 $P\le v(0)$ 给出 $j(r)\le (M v(0)/a^2)r$。若 $A>0$，设
$y=\max(P,0)/(\sqrt A\,aM)$、$E=w^2+y^2$。
在 $P>0$ 的区间，置 $x=v^2/(aM)\in[R_v^{-1},R_v]$。由于 $w,y\ge0$，

$$
E'\le 2\sqrt A(x+x^{-1})wy
\le \sqrt A(x+x^{-1})E
\le 2C\sqrt A\,E .
$$

在 $P\le0$ 时 $E'\le0$，因为 $(P_+)^2$ 在 $P=0$ 也可微，且 $ww'\le0$。积分得 $j(r)\le M\sqrt{E(0)}\,e^{C\sqrt A r}$。这些上界的前因子可用 $v(0)\le M$ 统一，因而对所有射线有效。

为把射线估计用于整个球，先考虑一条长度 $\ell$ 的最短测地线。若 $r_0\in(0,\ell)$ 是共轭点，取其上两端为零的非零法向 Jacobi 场 $Y$，越过 $r_0$ 后将其延为零，得分段光滑场 $\widetilde Y$。对能量的第二变分指标型 $I$ 分段积分，得 $I(\widetilde Y,\widetilde Y)=0$ 及 $I(\widetilde Y,Z)=\langle Y'(r_0),Z(r_0)\rangle$。$Y'(r_0)\ne0$，故可选两端为零且 $I(\widetilde Y,Z)>0$ 的光滑场 $Z$。小正数 $\epsilon$ 使 $I(\widetilde Y-\epsilon Z,\widetilde Y-\epsilon Z)<0$，与长度最短矛盾。若第一共轭点恰好是终点，极坐标 Jacobian $\det J$ 在该点为零。

由完备性，球内每一点都能由一条最短射线抵达。对 $(r,\theta)\mapsto\exp_{\tilde p}(r\theta)$ 只取 $0<r<L$ 且 $d(\tilde p,\exp_{\tilde p}(r\theta))=r$ 的可测参数集合。面积公式按原像个数计体积，因而该集合上 $|\det J|$ 的积分是球体积的上界。等价地，可在正则点用可数局部坐标片做换元并计重，临界值集合由 Sard 定理为零测。这样同时覆盖有多个最短原像的点与可能共轭的终点。用上一段估计，$A=0$ 时球体积至多按 $L^n$ 增长，$A>0$ 时至多按 $e^{m C\sqrt A L}$ 增长。

## 自由群的长度与熵

任意长度为 $k_0\ge1$ 的约化字，可将基环路和反向环路按字串接，得到长度至多 $k_0 D$ 的环路。不同约化字在 $F_d$ 中的像不同，故它们的提升终点是 光学万有覆叠上不同的甲板轨道点。这里有 $2d(2d-1)^{k_0-1}$ 个这样的终点。取光学基点的一个足够小的提升球，半径为 $\delta>0$，使所有甲板平移的同半径球互不相交。它们有同一正体积，且落在 $\tilde p$ 的半径 $k_0D+\delta$ 的闭球内。令 $k_0=\lfloor (L-\delta)/D\rfloor$，即得下极限至少为 $\log(2d-1)/D$。

球体积的指数增长率确有极限。令 $N(r)$ 计数距 $\tilde p$ 至多 $r$ 的甲板轨道点，取 $L_0>\operatorname{diam}(S,h_o)$。轨道的 $L_0$ 邻域覆盖万有覆叠，因为可以从底空间把一条通向基点的最短线提升到任意点。对 $N(r+s+2L_0)$ 中任一终点，沿最短线走到距离 $r+L_0$ 处（较短时取终点），再选 $L_0$ 内的轨道点。于是
$N(r+s+2L_0)\le N(r+2L_0)N(s+2L_0)$。
对 $\log N(t+2L_0)$ 用次可加性，分解 $t$ 为固定步长的整数倍与有界余数，得到除以 $t$ 后的极限。互不相交的小球给出体积下界，半径 $L_0$ 的轨道球覆盖给出体积上界，两界只改变计数半径的一个常数与体积的固定倍数。因此球体积有同一指数率。任意两个基点的球半径可用两点距离互相平移比较，故所得熵与基点无关。

## 时间单位与静止观测者

若 $t'=\alpha t$、$\alpha>0$，则 $b'=b/\alpha$、$v'=\alpha v$、$h'_o=\alpha^2h_o$。光学单位方向变为 $e'=e/\alpha$，于是 $k'=k/\alpha$。因此

$$
D'=\alpha D,\qquad h'_{\rm vol}=h_{\rm vol}/\alpha,\qquad
A'=A/\alpha^2,\qquad C'=C .
$$

若 $t$ 用秒、空间线元平方以平方米计，$b$ 用米每秒，$h_o$ 所测的 $D$ 用秒，$A$ 用秒的负二次方。若改用长度坐标 $ct$，则 $D$ 用米，$A$ 用米的负二次方。

静止观测者的单位时向量是 $u=\partial_t/b$。其空间单位方向是 $\hat e=e/b$，观测者归一化的零向量为 $q=u+\hat e=v k$，满足 $g_{\mathrm L}(u,q)=-1$。在四维 Einstein 方程
$\operatorname{Ric}_{g_{\mathrm L}}-\tfrac12\mathrm{Scal}_{g_{\mathrm L}}g_{\mathrm L}+\Lambda g_{\mathrm L}=(8\pi G/c^4)T$
中，沿 $q$ 收缩时标量曲率项与宇宙学常数项消失。静态时间反射给出 $\operatorname{Ric}_{g_{\mathrm L}}(u,\hat e)=0$，故 $T(u,\hat e)=0$。写能量密度 $\rho=T(u,u)$、方向压强 $p_{\hat e}=T(\hat e,\hat e)$，则

$$
\rho+p_{\hat e}=T(q,q)=\frac{c^4}{8\pi G}v^2\operatorname{Ric}_{g_{\mathrm L}}(k,k),\qquad
A=\frac{4\pi G}{c^4}\max\{0,\sup[-b^2(\rho+p_{\hat e})]\}.
$$

若使用质量密度，应在 $\rho+p_{\hat e}$ 中代入质量密度乘 $c^2$。若用范数平方为 $-c^2$ 的四速度 $U=cu$，静止观测者能量密度为 $T(U,U)/c^2$。

直接用观测者归一化还能去掉能量下界中的 $C$。记 $A_u=\max\{0,\sup[-\operatorname{Ric}_{g_{\mathrm L}}(q,q)/m]\}$。同一射线不等式变为 $P'\le A_u w$。若 $A_u=0$，仍只有多项式体积增长。若 $A_u>0$，在上述平方和中令 $y=P_+/(a\sqrt{A_u})$。当 $P>0$ 时，$w'\le(\sqrt{A_u}/a)y$、$y'\le(\sqrt{A_u}/a)w$，故 $E'\le2(\sqrt{A_u}/a)E$。其余射线和球体积论证照用，得 $h_{\rm vol}\le m\sqrt{A_u}/a$。因此在 $S=C_g\times S^1$ 上必有点与方向满足

$$
\rho+p_{\hat e}\le
-\frac{c^4}{4\pi G}\left(\frac{a h_{\rm vol}}{2}\right)^2
\le -\frac{c^4}{4\pi G}\left(\frac{a\log(2g-1)}{2D}\right)^2 .
$$

$a h_{\rm vol}$ 与 $a/D$ 均以逆长度计，且在 $t'=\alpha t$ 下不变。紧性使两个曲率最坏值在光学单位切球丛上达到。

## 达到上界与严格间隙

- 取 $v=1$，$h_o$ 为一个闭常曲率 $-\kappa^2$ 的双曲 $n$ 维流形。$A=\kappa^2$，而万有覆叠的极坐标密度为 $(\sinh(\kappa r)/\kappa)^{n-1}$，故 $h_{\rm vol}=(n-1)\kappa$。这在闭静态切片的一般类中达到熵上界，四维时可取闭双曲三流形。
- 在要求的拓扑上，取 $v=1$、$h_o=h_{C_g,-\kappa^2}+dz^2$。万有覆叠为 $\mathbb H^2_{-\kappa^2}\times\mathbb R$，且 $A=\kappa^2/2$，取纯曲面方向达到。其球体积夹在 $2\,\operatorname{Area} B_{\mathbb H^2}(\sqrt{L^2-1})$ 与 $2L\,\operatorname{Area} B_{\mathbb H^2}(L)$ 之间（$L>1$）。双曲圆盘面积为 $2\pi(\cosh(\kappa L)-1)/\kappa^2$，故 $h_{\rm vol}=\kappa<\sqrt2\,\kappa$。用正 $4g$ 边形，内角 $\pi/(2g)$，按标准曲面字配边。所有顶点粘成一点，角和为 $2\pi$。边界的 $\alpha_i$ 环路长度均为 $D=2\kappa^{-1}\operatorname{arcosh}(\cot(\pi/(4g)))$，由中心、边中点、顶点构成的双曲直角三角形得出。取 $g=2,\ \kappa=1$，得 $D\approx3.057141839$，这里的下界 $[\log(3)/(2D)]^2\approx0.032284773$，实际 $A=1/2$。此族中缩小 $\kappa$ 会按 $D^{-2}$ 缩小 $A$。
- 仍取该乘积光学度规，但令圆周长为 $2\pi$、$\kappa=1/2$、$v(z)=1+\tfrac12\cos z$。物理空间度规为 $h=v^{-2}h_o$。写 $s=dz(e)$，零向 Ricci 为 $-\kappa^2(1-s^2)+2(v''/v)s^2$。故 $A=\max(1/8,1/3)=1/3$、$A_u=\max(9/32,3/4)=3/4$，两最坏值均由 $z=0$ 的纯圆方向达到。$R_v=3,\ C=5/3$，实际熵仍是 $1/2$。取 $t'=3t$ 后，$A'=1/27$，$A_u$ 仍为 $3/4$。

本证明未确定 $C_g\times S^1$ 上的最优熵常数及最优 $D$ 型常数。结论以给定的光滑静态度规为前提。在有限比较数据上应用它，需要独立建立光学度规、环路长度和零向曲率误差的对应。原有四问仍开放。

## 公开依据与复算

光学张量是 $N=1$ 的 Bakry–Émery Ricci 张量，取密度函数 $f=m\log v$ 有 $\operatorname{Ric}_{h_o}+\operatorname{Hess} f+df\otimes df/m=\operatorname{Ric}_{h_o}+m\,\operatorname{Hess}v/v$。Wylie 与 Yeroshkin 的定理 4.5 使用这类张量的曲率下界做加权体积比较。这里的非加权体积熵界由上面的射线证明直接得到。[On the geometry of Riemannian manifolds with density](https://arxiv.org/abs/1602.08000)

对照了固定公开提交的研究目录与相关标题。既有十二条短弦引力障碍比较截止 52 与 56 的有限算子，给出距离 $>0.0325$。这里的 $0.032284773$ 来自属二双曲乘积的环路长度与约化字计数。[公开研究索引](https://github.com/the-omega-institute/trureturing-experiments/tree/9ccccd063854e436d8148b175cf4084dd50922a0/experiments/ch39-omega-research) · [十二条短弦证据](https://github.com/the-omega-institute/trureturing-experiments/blob/050c4d63996fcbe02d0698e049fe98142c7ce43e/experiments/ch39-omega-research/replay/ch39-gravity-radius52-leaf-bound.md)

在本文件所在目录运行 `python3 -B ch39-static-negative-null-bound.py`。程序用度规的局部二阶数据直接计算联络与 Ricci，验证 32 组有理收缩。它还枚举 $F_2$ 的各长度约化字，并以 Simpson 求积复算光学乘积球。下表的有限半径读数为浮点近似，熵极限和不等式由上面的解析证明确定。[复算程序](ch39-static-negative-null-bound.py)

| $L$ | 乘积球 $\log(\operatorname{Vol} B(L))/L$ | 双曲三维球 $\log(\operatorname{Vol} B(L))/L$ |
|---:|---:|---:|
| 4 | 1.646189960 | 2.111550183 |
| 8 | 1.381453624 | 2.056447388 |
| 16 | 1.214109277 | 2.028223919 |
| 32 | 1.118269665 | |
| 64 | 1.064643815 | |

约化字长度 $1$ 至 $6$ 的计数为 $4,12,36,108,324,972$。变 lapse 例的输出为 `R=3 C=5/3 A=1/3 A_tprime=1/27 A_observer=3/4`。
