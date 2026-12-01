# 定常单位纤维度规的 Randers 体积障碍

设 $(C,h)$ 是闭连通定向曲面，亏格 $m\ge2$。记 $K$ 为 $h$ 的高斯曲率，允许变号。在 $\mathbb R_t\times P$ 上取

$$
g=h-(dt+A)^2+\vartheta^2,\qquad dA=a\,\mathrm{vol}_h,
\qquad d\vartheta=b\,\mathrm{vol}_h .
$$

这里 $P\to C$ 是主圆丛，$\vartheta=dz+B$ 是归一为 $\vartheta(\partial_z)=1$ 的空间联络。也可取平凡的实空间纤维。省略了从 $C$ 的拉回。$A$ 是全局一形式，在一次全局时间换规后满足 $\alpha=\sup_C|A|_h<1$。令 $\mathfrak h(h)$ 为 $(C,h)$ 的万有覆盖的 $h$ 体积熵，并令 $T=\partial_t$。则某个底面点和某个单位水平提升 $v$ 满足

$$
\operatorname{Ric}_g(T+v,T+v)
+\frac{b^2}{2}
+\bigl(1-\alpha\bigr)^2\mathfrak h(h)^2\le0 .
$$

因此该类度规一律违反零收敛条件。若用正牛顿常数的 Einstein 方程定义应力张量，沿同一零方向也违反零能量条件。纯底面方向已经给出定量界

$$
\max_{C,\ |v|_h=1}\bigl[-\operatorname{Ric}_g(T+v,T+v)\bigr]
\ge
\frac{\min_C b^2}{2}+(1-\alpha)^2\frac{4\pi(m-1)}{\operatorname{Area}_h(C)} .
$$

以下给出书面推导及有限有理复算。

## 零向 Ricci 与磁曲率的符号

取 $h(JX,Y)=\mathrm{vol}_h(X,Y)$，曲率号规为 $R(X,Y)Z=\nabla_X\nabla_YZ-\nabla_Y\nabla_XZ-\nabla_{[X,Y]}Z$。写 $Z=\partial_z$、$p=aT+bZ$，用 $G=\operatorname{diag}(-1,1)$ 表示竖直内积。以同一字母表示底向量和其水平提升，水平括号的竖直分量是 $-\mathrm{vol}_h(X,Y)p$。对常系数竖直平移场 $U,V$，Koszul 公式给出

$$
\begin{aligned}
\nabla_XY&=(\nabla_X^hY)^H-\tfrac12\mathrm{vol}_h(X,Y)p,\\
\nabla_XU=\nabla_UX&=\tfrac12G(p,U)JX,\qquad \nabla_UV=0 .
\end{aligned}
$$

水平截面曲率为 $K-3G(p,p)/4$。竖直有符号迹补回 $G(p,p)/4$，所以 $\operatorname{Ric}_g(X,X)=K-G(p,p)/2$ 对单位水平 $X$ 成立。$R(X,U)V=G(p,U)G(p,V)X/4$ 给出竖直 Ricci 为 $G(p,U)G(p,V)/2$。求混合迹时，在底面协变导数为零的标架中，$R(e_i,X)U$ 的水平导数项为 $\tfrac12[e_i(G(p,U))JX-X(G(p,U))Je_i]$。竖直缩并为零，故

$$
\operatorname{Ric}_g(X,U)=\tfrac12G(dp(JX),U),\qquad
\operatorname{Ric}_g(T+v,T+v)=K+a^2-\tfrac12 b^2-da(Jv).
$$

以 $-v$ 代 $v$ 得到另一符号。独立坐标复算也验证了 $T+v$ 的收缩。[常通量及全局周期](ch39-lorentz-torus-connection-flux.md)

定义 $\varepsilon\in\{1,-1\}$ 对应的 Randers 范数 $F_\varepsilon(w)=|w|_h-\varepsilon A(w)$、磁强度 $c=\varepsilon a$ 和磁曲率

$$
q_\varepsilon(x,v)=K+c^2-dc(Jv).
$$

于是 $q_\varepsilon(x,v)=\operatorname{Ric}_g(T+\varepsilon v,T+\varepsilon v)+b^2/2$。两种符号下 $q_\varepsilon$ 的全局最小值相同，等于 $\min_C(K+a^2-|\nabla^h a|_h)$。

## 极小曲线、转角与终点参数

在万有覆盖上仍用原来的记号。对任意切向量 $w$ 有

$$
(1-\alpha)|w|_h\le F_\varepsilon(w)\le(1+\alpha)|w|_h.
$$

$F_\varepsilon$ 是光滑于非零切向量的强凸 Finsler 范数。$D_w^2(F_\varepsilon^2/2)$ 是 $D_wF_\varepsilon\otimes D_wF_\varepsilon+F_\varepsilon D_w^2|w|_h$，第二项控制横向，第一项在径向为正。长度比较和 $h$ 的完备性使闭前向距离球紧致，故 Finsler Hopf–Rinow 给出从固定 $o$ 到任一点的前向极小测地线。这里可对两个符号各取自己的极小线。以 $h$ 弧长 $s$ 重参数化，记 $v=\dot\gamma$，则一阶变分的内部项是 $\langle-\nabla_v^h v+cJv,W\rangle_h$，所以 $\nabla_v^h v=cJv$。单位磁测地线从紧致单位切丛的全局流提升得到，故在覆盖上对所有 $s$ 有定义。

以有向初始角 $\theta$ 参数化单位方向。写 $E_\varepsilon(s,\theta)=\gamma_\theta(s)$，在固定 $s$ 下求导得 $W=\partial_\theta E_\varepsilon=xv+yJv$。单位速度的变分给 $x'=cy$。变分磁方程的法向分量为

$$
(y'+cx)'+Ky=dc(W),\qquad
y''+q_\varepsilon(\gamma_\theta,v)y=0,\qquad
y(0)=0,\quad y'(0)=1 .
$$

其中 $dc(W)=xdc(v)+ydc(Jv)$，$c'=dc(v)$。初始角的弧度单位使 $\nabla_sW(0)=Jv(0)$。以 $(v,Jv)$ 为定向标架，$E_\varepsilon$ 相对于 $ds\,d\theta$ 与 $d\mathrm{vol}_h$ 的带符号 Jacobian 为 $y$。

Finsler 极坐标用的是 $\tau(s,\theta)=\int_0^s F_\varepsilon(v(u,\theta))\,du$。$\tau_s=F_\varepsilon(v)>0$，故可在每条射线上用 $\tau$ 作参数。初始 $F_\varepsilon$ 单位方向是 $v(0,\theta)/F_\varepsilon(v(0,\theta))$，这与 $h$ 单位方向一一光滑对应。固定 $\tau$ 的角导数变成 $W+s_\theta v$，径向导数变成 $v/F_\varepsilon(v)$，所以 Jacobian 为 $y/F_\varepsilon(v)$。在任一正时间，指数映射降秩恰好发生在 $y=0$。例如平面磁强度 $c=1$ 时，取初始速度 $(1,0)$，磁线为 $(\sin s,1-\cos s)$，得 $x=1-\cos s$、$y=\sin s$。在 $s=\pi$ 时 $W=2v$。取以 $(0,1)$ 为中心的圆盘和势 $A=\bigl((1-y_{\rm coord})dx_{\rm coord}+x_{\rm coord}dy_{\rm coord}\bigr)/2$，半径介于 $1$ 和 $2$，则 $F_+$ 强凸。在这条射线上 $\tau_s=1/2$，且固定 $\tau$ 时 $s_\theta=-(1-\cos s)$，端点角导数在 $s=\pi$ 恰为零。

## 极小线内部无共轭点

可直接用 Randers 长度的第二变分。用任意参数 $s$ 写变分速度 $u$，长度的一阶变分内部向量是 $-\nabla_s(u/|u|_h)+cJu$。在单位速临界曲线上沿 $W=xv+yJv$ 线性化，其切向分量为零，法向分量为

$$
-(y'+cx)'-Ky+dc(W)+c(x'-cy)=-y''-q_\varepsilon y .
$$

两端固定的法向场 $Y=yJv$、$D=zJv$ 的指标型因此是

$$
I(Y,D)=\int (y'z'-q_\varepsilon yz)\,ds.
$$

它在极小线上的光滑固定端点场上半正定，经 $H^1_0$ 逼近也在分段光滑连续场上半正定。若角变分的 $y$ 在极小段内部的 $s_0>0$ 消失，把 $y$ 延零至该段终点。分部积分得 $I(Y,Y)=0$，以及 $I(Y,D)=y'(s_0)z(s_0)$。由二阶方程的初值唯一性，$y'(s_0)\ne0$。可取 $z(s_0)=1$ 得非零交叉项。半正定二次型的零向量必须与所有场正交，矛盾。由 $y'(0)=1$ 得 $y>0$ 在极小段内部，且终点可有 $y=0$。沿同一初始方向延长时，凡一段极小，它的所有前缀均极小，否则可替换前缀以缩短全段。

## 面积公式、割点与熵

令 $\kappa^2=\max\{0,-\min q_+\}$，两种符号均有 $q_\varepsilon\ge-\kappa^2$。取 $S_\kappa(s)=\sinh(\kappa s)/\kappa$，$\kappa=0$ 时定义为 $s$。在一条极小磁线的内部，

$$
(y'S_\kappa-yS_\kappa')'=-(q_\varepsilon+\kappa^2)y S_\kappa\le0.
$$

由初值，$y/S_\kappa$ 从 $1$ 起不增，故 $0\le y(s)\le S_\kappa(s)$，连续延伸至极小线终点。若 NEC 成立，$\kappa=0$。

沿任一从 $o$ 到 $x$ 的 $h$ 极小线，两种 Randers 长度之和恰为 $2d_h(o,x)$。对每个 $x\in B_h(o,R)$，至少一号的前向 Randers 距离不超过 $R$。该号的极小磁线的 $h$ 弧长至多 $L=R/(1-\alpha)$。于是两个参数集合的像覆盖该球去掉基点。集合分别为

$$
D_\varepsilon(L)=
\{(s,\theta):0<s\le L,\quad
 d_{F_\varepsilon}(o,E_\varepsilon(s,\theta))=\tau(s,\theta)\}.
$$

距离连续，所以这些集合可测。若定义每个方向的割时为极小前缀区间的上端点，有限割时图也可测。具体地，割时至少为 $s$ 当且仅当上式的极小等式在 $s$ 成立。割时图与每条径向纤维至多相交一次，按 Fubini 为零测集，其像亦因局部 Lipschitz 性为零面积。可直接把图纳入 $D_\varepsilon(L)$。面积公式将像上的原像个数积分，自动计入非唯一最短路，且 Jacobian 为零的参数不给积分贡献。于是在 $h$ 面积下

$$
\mathrm{Area}_h B_h(o,R)
\le \sum_{\varepsilon=\pm1}\int_{D_\varepsilon(L)} |y|\,ds\,d\theta
\le4\pi\int_0^L S_\kappa(s)\,ds.
$$

特别地，$\kappa=0$ 时上界为 $2\pi R^2/(1-\alpha)^2$。一号前向距离球也可独立使用面积公式，此时单凭长度比较覆盖 $h$ 球需要把 $L$ 取成 $(1+\alpha)R/(1-\alpha)$。两个符号的覆盖消去分子的 $1+\alpha$。

闭曲面群映满 $F_2$。选两条同基点环路映为自由基，令 $D$ 为其 $h$ 长度的最大值。不同自由群约化字的任意指定提升属于不同覆盖变换，词长至多 $n$ 的这些提升把基点移至 $h$ 距离至多 $nD$ 处。以这些像为中心的足够小的固定半径球两两不交，因此体积熵 $\mathfrak h(h)=\limsup_{R\to\infty}R^{-1}\log\mathrm{Area}_h B_h(o,R)$ 至少为 $\log 3/D>0$。面积上界反向给 $\mathfrak h(h)\le\kappa/(1-\alpha)$。故 $\kappa>0$，取使 $q_+$ 达最小的点与方向，即得首式。亏格面积界所用的 $\mathfrak h(h)^2\operatorname{Area}_h(C)\ge 4\pi(m-1)$ 可由一致化、双曲 Liouville 平均和 Cauchy–Schwarz 推出。取 $A=B=0$ 与常负曲率 $h$，首式等号可达到。还可对全局时间换规后可达的 $\alpha$ 取下确界，因为 $a,b,h$ 及归一化零向 Ricci 保持相同。[曲面熵面积界的证明](ch39-genus-area-null-bound.md)

## 空间通量与第四问

圆纤维的联络只通过 $b$ 进入所取方向的 Ricci，$db$ 项落在与 $\partial_z$ 的混合分量。若圆坐标周期为 $2\pi$，容许任何整数 $\frac1{2\pi}\int_C b\,\mathrm{vol}_h$，以及该周期内任意光滑通量分布。$dA$ 的周期为零，因为 $A$ 全局。$\alpha<1$ 还给出 $g^{-1}(dt,dt)=-1+|A|_h^2<0$。均匀间隙用于 Randers 完备性和体积比较。现有双曲平面临界例在每一点都有 $|A|_h<1$，但 $\sup|A|_h=1$，并满足零收敛，具体展示了不能直接以点态严格性替代非紧底面上的统一间隙。[双曲平面临界例](ch39-lorentz-torus-connection-flux.md#有时间函数的临界例子)

已有全局静态结果允许一般紧空间截面度量和可变 lapse。本节覆盖单位纤维系数、两支联络可有曲率的定常类，也涵盖常通量方法遇到的底曲率变号情形。两项结果都以连续度规为输入。书中第四问仍需从同一算术主联络导出四维洛伦兹自旋二传播、绝对引力标度与辐射稳定的真空归一。原四问仍开放。[全局静态障碍](ch39-static-null-volume-growth.md) · [静态定量界](ch39-static-negative-null-bound.md) · [原四问](https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [第四问](https://github.com/the-omega-institute/trureturing-books/blob/f54e34484ecc530a3b5aa10a0c5e494bdd28881c/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q4-lorentzian-gravity-and-dark-energy)

## 复算

在公开复算包解压目录运行

    python3 -IB ch39-stationary-randers-null-obstruction.py

脚本用精确分数从坐标度规二阶导数计算含变通量的完整 Ricci 张量，并比较两种零方向。它独立检查平面变磁强度下转角场的三阶系数，并用圆形磁线的有理三角读数检查固定 $h$ 弧长与固定 Randers 弧长的端点导数，包括首个共轭点。另逐项枚举两个非对称范数的有限反向长度和自由群的词球。全域结论来自上面的变分和面积公式。
