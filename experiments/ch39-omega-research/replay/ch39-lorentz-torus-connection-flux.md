# 有纤维联络曲率的洛伦兹 Killing 度量

在闭连通定向曲面上，固定二维洛伦兹纤维内积与全局平移群，允许联络通量 $p(x)$ 任意光滑。若底曲率有一点为负，全零能量条件迫使通量处处类时且同向。它的积分必须是一个非零类时纤维周期，沿该周期走一圈就是闭类时曲线。Gauss–Bonnet 因而把障碍推广到亏格至少二的任意底面度量。只保留非紧时间和类空空间周期时，这个类时积分违反曲率的周期条件。本节是第四问指定模型内的书面推导。底曲率、纤维内积和 Einstein 耦合均为输入。[第四问](https://github.com/the-omega-institute/trureturing-books/blob/f2ffbdbc34f6d73c3bc462e7770632d463fc364f/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#L105) · [无扭直积基准](ch39-lorentz-product-flux-obstruction.md) · [无扭翘曲基准](ch39-lorentz-warped-null-energy.md)

## 连接与 Ricci 张量

设 $(C,h)$ 是定向黎曼曲面，高斯曲率为 $K(x)$。取二维实纤维平移代数 $V$，其常内积 $G$ 号规为 $(-+)$。局部写

$$
g=h+G_{AB}\theta^A\theta^B,\qquad
\theta^A=dy^A+A^A,\qquad dA=p\,\operatorname{vol}_h,\qquad p:C\to V .
$$

使用 $R(X,Y)Z=\nabla_X\nabla_YZ-\nabla_Y\nabla_XZ-\nabla_{[X,Y]}Z$。将底向量与水平提升都记为 $X,Y$，用 $U,W$ 表示常系数竖直 Killing 场。令 $s=G(p,p)$，$a(U)=G(p,U)$，并取 $h(JX,Y)=\operatorname{vol}_h(X,Y)$。水平括号为 $[X,Y]=[X,Y]_{C}^{H}-\operatorname{vol}_h(X,Y)p$，其余括号满足 $[X,U]=[U,W]=0$。Koszul 公式于是给出

$$
\begin{aligned}
\nabla_XY&=(\nabla^h_XY)^H-\tfrac12\operatorname{vol}_h(X,Y)p,\\
\nabla_XU&=\nabla_UX=\tfrac12 a(U)JX,\qquad
\nabla_UW=0 .
\end{aligned}
$$

取在所算点底协变导数为零的定向正交标架 $e_1,e_2$。计算 $R(e_1,e_2)e_2$ 的水平分量时，$-\nabla_{e_2}\nabla_{e_1}e_2$ 的纤维修正贡献 $-s e_1/4$，括号的竖直项贡献 $-s e_1/2$。对 $p$ 求导的项是竖直的。因此水平截面曲率为 $K-3s/4$。由 $J^2=-1$ 得 $R(X,U)W=a(U)a(W)X/4$。竖直标架的有符号缩并给水平 Ricci 增加 $(s/4)h$，水平两个方向的缩并给竖直 Ricci 增加 $a\otimes a/2$。纯竖直曲率为零。混合迹中，$R(W,X)U$ 的竖直投影为零，$R(e_i,X)U$ 的水平投影为

$$
\tfrac12\bigl(e_i(a(U))JX-X(a(U))Je_i\bigr).
$$

这里用了 $U$ 的系数恒定以及 $\nabla^h J=0$。对 $e_i$ 缩并时，$h(Je_i,e_i)=0$，剩下的导数为 $(JX)(a(U))/2$。所以

$$
\begin{aligned}
\operatorname{Ric}(X,Y)&=(K-s/2)h(X,Y),\\
\operatorname{Ric}(U,W)&=\tfrac12 a(U)a(W),\\
\operatorname{Ric}(X,U)&=\tfrac12 G(dp(JX),U),\qquad
\operatorname{Scal}=2K-s/2 .
\end{aligned}
$$

## 零能量条件与等号

纯竖直零向量 $n$ 的收缩为 $G(p,n)^2/2\ge0$，等号恰在 $G(p,n)=0$。其余零向量可归一化为 $k=X+u$，其中 $|X|_h=1$、$G(u,u)=-1$。将 $u$ 在底面上用常系数延拓。对 $k_\pm=\pm X+u$ 有

$$
Q_\pm=\operatorname{Ric}(k_\pm,k_\pm)
=D(u)\pm G(dp(JX),u),\qquad
D(u)=K-\tfrac12s+\tfrac12G(p,u)^2.
$$

平均给出纯代数必要条件 $D(u)\ge0$。让 $\pm X$ 遍历单位圆，得到全 NEC 的充要条件

$$
\bigl|dG(p,u)\bigr|_h\le D(u)
\quad\text{对每个单位类时 }u .
\tag{1}
$$

| 通量类型 | $D$ 的下确界 | 平均非负的充要条件 |
| --- | --- | --- |
| 类时 $s<0$ | $K-s$，在 $u=\pm p/\sqrt{-s}$ 取到 | $K\ge s$ |
| 类空 $s>0$ | $K-s/2$，在 $u$ 与 $p$ 正交时取到 | $K\ge s/2$ |
| 非零类光 $s=0$ | $K$，仅在无限 boost 的极限趋近 | $K\ge0$ |
| $p=0$ | $K$，每个混合方向均取到 | $K\ge0$ |

类时与类空两行分别在 $p$ 的静止标架或纯空间标架中取极值。若 $dp=0$，表中条件就是全 NEC。类光一行可取 $G=\operatorname{diag}(-1,1)$、$p=c(1,1)$ 和 $u=((B+B^{-1})/2,(B-B^{-1})/2)$，其中 $B>0$。此时 $G(p,u)=-c/B$。在 $K=-\kappa<0$ 的点，任取 $B\ge |c|/\sqrt{\kappa}$ 即得 $D(u)\le-\kappa/2$，故两个归一化零向量中至少一个的 Ricci 收缩不超过 $-\kappa/2$。类空和零通量在该点的相应上界是 $-\kappa$。

若表中的下确界为零且在 $u_0$ 取到，令 $u_t=\cosh(t)u_0+\sinh(t)w$，其中 $w$ 是与 $u_0$ 正交的单位类空向量。式 (1) 在 $t=0$ 强迫 $dG(p,u_0)=0$。由于 $D(u_t)=O(t^2)$，将 (1) 除以 $|\sinh t|$ 并取极限，又得 $dG(p,w)=0$，故该点 $dp=0$。这涵盖类时临界 $K=s$、类空临界 $K=s/2$ 及零通量且 $K=0$。反过来，$dp=0$ 时这些临界点都满足全 NEC，取到 $D=0$ 的 $u$ 对应任意水平单位 $X$ 的等号。非零类光通量且 $K=0$ 的临界点也有 $dp=0$，见下节。此时混合零方向的收缩严格为正，仅在无界 boost 的极限趋零，纯竖直平行于 $p$ 的零方向取等号。一般固定 $u$ 的混合等号恰在 $D(u)=|dG(p,u)|_h$，且 $JX$ 取使导数项为 $-D(u)$ 的方向。若两边为零，每个 $X$ 都取等号。

Einstein 方程 $\operatorname{Ric}-\tfrac12\operatorname{Scal}\,g+\Lambda g=8\pi G_{\rm N}T$ 在零向量上给 $8\pi G_{\rm N}T(k,k)=\operatorname{Ric}(k,k)$。取 $G_{\rm N}>0$，式 (1) 就判定由此几何定义的 Einstein 应力是否满足零能量条件。取常数 $\Lambda$，该应力由收缩 Bianchi 恒等式守恒。$F^A=dA^A$ 是度量的平移曲率，积分周期来自丛的拓扑。另加源自由 Ampère 方程 $d(*_hF)=0$ 时，$*_hF=p$ 才被强制为常量。

## 光锥分量的符号刚性

固定 $V$ 的全局正交基 $e_0,e_1$，令 $p=ae_0+be_1$。取 $u=e_0$，式 (1) 给出 $|da|_h\le K+a^2-b^2/2$。若 $K\le0$，沿任意有限长的单位速路径，在 $a\ne0$ 的一段上有 $|(1/a)'|\le1$。从 $a\ne0$ 的点出发，故而不能在有限长度内到达零点。仅用这个估计，$a\ne0$、$|b|=|a|$ 的类光退化仍需检查。

在 $K\le0$ 下，若 $|da|_h=a^2$，则 $K=b=0$。当 $a\ne0$ 时，对 $u_t=(\cosh t,\sinh t)$ 将 (1) 两边平方，差为

$$
D(u_t)^2-|dG(p,u_t)|_h^2
=\tfrac14a^4\sinh^4 t-|db|_h^2\sinh^2 t
+2\langle da,db\rangle_h\cosh t\sinh t .
$$

差对正负小 $t$ 都非负，先令线性项为零，再令二次项为零，得 $db=0$。反过来，$K=b=0$、$|da|_h=a^2$ 且 $db=0$ 时，式 (1) 对所有 $u$ 成立。若 $a=0$，则 $p=0$ 的临界情形已给出 $dp=0$。

令 $r=a+b$、$q=a-b$，则 $s=-rq$。对 $B>0$ 取单位类时向量 $u_B=((B+B^{-1})/2,(B-B^{-1})/2)$。式 (1) 变为

$$
|\theta(B)|_h\le 2D(u_B),\qquad
\theta(B)=B^{-1}dr+B\,dq,\qquad
D(u_B)=K+\tfrac12rq+\tfrac18(B^{-1}r+Bq)^2 .
\tag{2}
$$

沿一条任意的有限长光滑路径，取常数 $M>0$ 使 $|r|,|q|\le M$，并令 $K_*=\max(0,\sup K)$，上确界只在该路径上取。若 $q\ne0$，在所算点取 $B=M/|q|$，用两个固定向量 $u_B,u_{2B}$ 测量导数。两个 $D$ 都至多为 $K_*+2M^2$，因为 $B\ge1$ 且 $|Bq|=M$。由

$$
\theta(2B)-\tfrac12\theta(B)=\tfrac32 B\,dq
$$

得到 $|dq|_h\le 2(K_*+2M^2)|q|/M$。若 $q=0$，取任意 $B\ge1$，同一估计在 $B\to\infty$ 时给 $dq=0$。交换 $r,q$ 并以 $B^{-1}$ 代替 $B$ 得到 $r$ 的同一界。沿路径由 $|q'|\le c|q|$ 得 $|q(\ell)|\ge |q(0)|e^{-c\ell}$，其中 $c=2(K_*+2M^2)/M$。连通底面上，$q$ 与 $r$ 各自恒零或处处保持同一严格符号。

若某点 $K<0$，该点由表中条件必有 $rq\ge -K>0$。两个分量因此在全底面同号，$p$ 处处类时且时间取向一致。该结论也覆盖底曲率同时有正区和负区的情况。类空分支要求处处 $K\ge s/2>0$。非零类光分支要求处处 $K\ge0$。若在类光临界点 $q=0$、$r\ne0$、$K=0$，式 (2) 给 $dq=0$，再给 $|dr|\le r^2/(4B)$ 对每个 $B>0$，所以 $dp=0$。若是另一条光线，交换两个分量。特别地，$K\equiv0$ 时，只剩类时通量、非零常类光通量及零通量；后一种使 Ricci 恒为零。

## 闭底面的周期条件

设 $(C,h)$ 闭、连通且定向。取主平移丛，纤维为 $V/L$，$L$ 是实际坐标位移构成的离散周期群。曲率 $F$ 可在某个此类丛上全局实现的充要条件是

$$
P=\int_C F=\int_C p(x)\operatorname{vol}_h\in L .
$$

投影到 $V/\operatorname{span}_{\mathbb R}L$ 后，非紧坐标上的平移丛平凡，曲率积分由 Stokes 为零。选取 $L$ 的基后，每个紧坐标的曲率积分除以对应周期就是第一 Chern 数，至多差一个取向号。反过来，这些整数确定圆丛的拓扑类。先在这样的丛上选一条联络，再将目标曲率与其曲率的差写成底面一形式的外微分，便可得到所需联络。两者的曲率积分相同时，差的正合性来自闭连通定向曲面的顶次 de Rham 同调。常通量且亏格三时，Gauss–Bonnet 给 $K\mathcal A=-8\pi$，其中 $\mathcal A$ 是总面积。在 $L=2\pi\Gamma$ 的约定下，还原为 $(-4/K)p\in\Gamma$。

当 $p$ 处处类时时，$P$ 的两个光锥分量 $\int_C r\,\operatorname{vol}_h$、$\int_C q\,\operatorname{vol}_h$ 有同一严格符号，其乘积为正，故 $G(P,P)<0$。对任一纤维中的点 $m$，曲线 $\lambda\mapsto m+[\lambda P]$ 的切向量恒为 $P$，周期为 $1$。Gauss–Bonnet 保证亏格至少二时有负曲率点，因此任意这类底面度量都给出该结论。若底面是环面且 $K$ 不是恒零，曲率积分为零也保证有负曲率点。

- 对 $\mathbb R^2$ 纤维，$P=0$ 与任一非零分量保持严格符号矛盾。因此闭底面上的全 NEC 迫使 $p=0$、$K\ge0$。
- 对非紧时间与周期空间 $\mathbb R_t\times S^1_z$，若周期生成元类空，湮灭它的时间线性坐标给出 $\int_C F^t=0$。即使周期生成元在原坐标中倾斜，$P$ 也只能与它平行，故类时通量模型无法全局实现。若允许周期类光，则已有闭零曲线，仍无法容纳类时 $P$。若周期类时，其竖直轨道已有闭类时曲线。
- 若 $L$ 有两个独立周期，类时开锥包含周期基底下的有理方向，缩放后得到类时周期。固定常类时 $p$ 时，若额外允许保持 $G,p$ 的仿射拼接，线性稳定子至多含正交空间直线上的反射。经至多二重闭覆叠回到纯平移情形，闭类时曲线投影到原时空。

## 正曲率底面的变通量例

在单位圆球 $S^2$ 上令 $z$ 为高度，取 $p=b(z)e_1$，$b(z)=(2+z)/4$。取空间周期 $2\pi e_1$。由 $\int_{S^2}z\,\operatorname{vol}_h=0$ 得 $P=2\pi e_1$，其 Chern 数为一，且时间联络可直接取 $dt$。量 $|\nabla z|^2=1-z^2$ 给出

$$
\frac{|db|_h^2}{b^2}=\frac{1-z^2}{(2+z)^2}\le\frac13,\qquad b^2\le\frac9{16}.
$$

第一个界来自 $(2+z)^2-3(1-z^2)=(2z+1)^2$。对任意单位类时 $u$，令 $v=|u^1|$。完成平方即得

$$
D(u)-|dG(p,u)|_h
=1-\tfrac12 b^2+\tfrac12 b^2v^2-|db|_h v
\ge 1-\tfrac12 b^2-\frac{|db|_h^2}{2b^2}
\ge \frac{53}{96}.
$$

全 NEC 成立。实时间 $t$ 满足 $g^{-1}(dt,dt)=-1$，因此该全局例稳定因果。其通量处处类空，底曲率处处为正。

## 有时间函数的临界例子

在完整双曲平面 $H^2_{-\kappa^2}$ 上取 $\kappa>0$，用径向距离 $r$ 与角 $\phi$ 写

$$
\begin{aligned}
h&=dr^2+\frac{\sinh^2(\kappa r)}{\kappa^2}d\phi^2,\\
g&=h-\bigl(dt+A^t\bigr)^2+dz^2,\qquad
A^t=\frac{q}{\kappa^2}\bigl(\cosh(\kappa r)-1\bigr)d\phi .
\end{aligned}
$$

取 $q>0$，$t\in\mathbb R$，$z$ 可取周期 $2\pi$。$A^t$ 在极点光滑延伸，因为 $\bigl(\cosh(\kappa r)-1\bigr)/r^2$ 是 $r^2$ 的光滑函数，且 $r^2d\phi$ 光滑。其曲率为 $q\,\operatorname{vol}_h$，所以 $p=(q,0)$ 且零能量条件等价于 $q\ge\kappa$。逆度量给

$$
g^{-1}(dt,dt)=-1+\frac{q^2}{\kappa^2}\tanh^2(\kappa r/2).
$$

临界值 $q=\kappa$ 时，$dt$ 处处类时，$t$ 是全局时间函数，故该例稳定因果。它也给出任意闭双曲底面的局部片模型。$q>\kappa$ 时，小圆盘上仍有时间函数，但在完整双曲平面的该度量上，充分大的 $r$ 处固定 $t,z$ 的角圆为闭类时曲线。其切向量平方除以底面角向平方是 $1-(q/\kappa)^2\tanh^2(\kappa r/2)$。因此在这个全双曲平面例族里，两项条件同时成立恰在临界值。

以上结论来自选定的洛伦兹度量。第四问还要求从同一算术主联络和配分函数给出洛伦兹度量、传播与耦合归一。黎曼零点谱和有限算术输入在本推导中没有参与确定 $p$、$K$、$G$ 或 $G_{\rm N}$。[第 39 章节选与开放问题](https://github.com/the-omega-institute/trureturing-books/blob/f54e34484ecc530a3b5aa10a0c5e494bdd28881c/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q4-lorentzian-gravity-and-dark-energy)

## 有理数复算

在公开复算包的解压目录运行以下命令。程序从黎曼正规坐标的度量二阶导数计算 Christoffel 符号及其导数，据此缩并 Ricci，并与水平提升推导逐块对照。其余有理数见证核对零向平均、临界小 boost、光锥导数的两点消元、周期的因果类型、正曲率例的平方下界和径向例的因果符号。全方向极值与全局丛结论由上面的解析证明给出。

    python3 ch39-lorentz-torus-connection-flux.py
