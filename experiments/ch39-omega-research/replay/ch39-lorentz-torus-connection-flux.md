# 有纤维联络曲率的洛伦兹 Killing 度量

在常负曲率黎曼底面上，二维洛伦兹 Killing 纤维的常通量可以局部补足零向 Ricci。充要条件是通量向量 $p$ 类时，且 $-G(p,p)\ge -K$。闭亏格三底面上，若要求全局纤维和因果性，通量的周期条件排除了这条途径。本节是第四问指定模型内的书面推导。所用底曲率、纤维内积和 Einstein 耦合均为输入。[第四问](https://github.com/the-omega-institute/trureturing-books/blob/f2ffbdbc34f6d73c3bc462e7770632d463fc364f/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#L105) · [无扭直积基准](ch39-lorentz-product-flux-obstruction.md) · [无扭翘曲基准](ch39-lorentz-warped-null-energy.md)

## 连接与 Ricci 张量

设 $(C,h)$ 是定向黎曼曲面，高斯曲率 $K$ 为常数。取二维实纤维平移代数 $V$，其常内积 $G$ 号规为 $(-+)$。局部写

$$
g=h+G_{AB}\theta^A\theta^B,\qquad
\theta^A=dy^A+A^A,\qquad dA=p\,\operatorname{vol}_h,\qquad p\in V .
$$

使用 $R(X,Y)Z=\nabla_X\nabla_YZ-\nabla_Y\nabla_XZ-\nabla_{[X,Y]}Z$。将底向量与水平提升都记为 $X,Y$，用 $U,W$ 表示常系数竖直 Killing 场。令 $s=G(p,p)$，$a(U)=G(p,U)$，并取 $h(JX,Y)=\operatorname{vol}_h(X,Y)$。水平括号为 $[X,Y]=[X,Y]_{C}^{H}-\operatorname{vol}_h(X,Y)p$，其余括号满足 $[X,U]=[U,W]=0$。Koszul 公式于是给出

$$
\begin{aligned}
\nabla_XY&=(\nabla^h_XY)^H-\tfrac12\operatorname{vol}_h(X,Y)p,\\
\nabla_XU&=\nabla_UX=\tfrac12 a(U)JX,\qquad
\nabla_UW=0 .
\end{aligned}
$$

取在所算点底协变导数为零的定向正交标架 $e_1,e_2$。计算 $R(e_1,e_2)e_2$ 的水平分量时，$-\nabla_{e_2}\nabla_{e_1}e_2$ 的纤维修正贡献 $-s e_1/4$，括号的竖直项贡献 $-s e_1/2$。因此水平截面曲率为 $K-3s/4$。由 $J^2=-1$ 得 $R(X,U)W=a(U)a(W)X/4$。竖直标架的有符号缩并给水平 Ricci 增加 $(s/4)h$，水平两个方向的缩并给竖直 Ricci 增加 $a\otimes a/2$。纯竖直曲率为零。由于 $\nabla^h J=0$ 且 $a(U)$ 常数，$R(e_i,X)U$ 在该点只有竖直分量，$R(W,X)U$ 只有水平分量，所以混合迹为零。于是

$$
\begin{aligned}
\operatorname{Ric}(X,Y)&=(K-s/2)h(X,Y),\\
\operatorname{Ric}(U,W)&=\tfrac12 a(U)a(W),\\
\operatorname{Ric}(X,U)&=0,\qquad
\operatorname{Scal}=2K-s/2 .
\end{aligned}
$$

## 零能量条件的精确分类

对任意零向量 $k=X+U$，有 $G(U,U)=-|X|_h^2$。纯竖直的零向量给 $\operatorname{Ric}(k,k)=a(U)^2/2\ge0$。其余方向令 $u=U/|X|_h$，则 $G(u,u)=-1$，且

$$
\frac{\operatorname{Ric}(k,k)}{|X|_h^2}
= K-\frac{s}{2}+\frac{a(u)^2}{2}.
$$

| 通量类型 | 混合零向收缩的归一化下确界 | 所有零向收缩非负的充要条件 |
| --- | --- | --- |
| 类时 $s<0$ | $K-s$，在 $u=\pm p/\sqrt{-s}$ 取到 | $K\ge s$ |
| 类空 $s>0$ | $K-s/2$，在 $u$ 与 $p$ 正交时取到 | $K\ge s/2$ |
| 非零类光 $s=0$ | $K$，仅在无限 boost 的极限趋近 | $K\ge0$ |
| $p=0$ | $K$，每个混合方向均取到 | $K\ge0$ |

类时与类空两行可分别在 $p$ 的静止标架或纯空间标架中直接取极值。类光一行取 $G=\operatorname{diag}(-1,1)$、$p=c(1,1)$ 和 $u=((b+b^{-1})/2,(b-b^{-1})/2)$，其中 $b>0$。此时 $a(u)=-c/b$。若 $K<0$，任何 $b>|c|/\sqrt{-2K}$ 都给出有限的负零向收缩。类时临界值 $s=K<0$ 的零收缩由 $U\parallel p$ 的混合零方向实现。

Einstein 方程 $\operatorname{Ric}-\tfrac12\operatorname{Scal}\,g+\Lambda g=8\pi G_{\rm N}T$ 在零向量上给 $8\pi G_{\rm N}T(k,k)=\operatorname{Ric}(k,k)$。只需 $G_{\rm N}>0$，上表就精确判定由此几何定义的 Einstein 应力是否满足零能量条件。该应力由收缩 Bianchi 恒等式守恒，此处取 $\Lambda$ 为常数。$F^A=dA^A$ 属于度量的平移联络，独立的物质场方程和算术来源仍需给定。

## 闭亏格三底面的周期条件

先取主平移丛，完整纤维为 $V/L$，其中 $L$ 是实际坐标位移构成的离散周期群。设 $\mathcal A=\int_C\operatorname{vol}_h$。Gauss–Bonnet 给 $K\mathcal A=-8\pi$，所以 $K<0$。全局曲率存在的充要条件为

$$
\int_C F=\mathcal A p\in L .
$$

具体而言，每个非紧实坐标投影到 $V/\operatorname{span}_{\mathbb R}L$ 后给平凡平移丛上的全局联络形式，其曲率积分由 Stokes 为零。若某个紧坐标的周期为 $2\pi$，其曲率积分除以 $2\pi$ 是相应第一 Chern 数。在写作约定 $L=2\pi\Gamma$ 下，条件等价于 $(-4/K)p\in\Gamma$。反过来，各整数给出曲面上的圆丛，可选联络实现这些周期。初选曲率与目标曲率具有相同积分，两者之差是精确的向量值二形式，给联络加上底面一形式即可调到所定常通量。

- 对 $\mathbb R^2$ 纤维，全局条件令 $p=0$。
- 对单值时间与周期空间 $\mathbb R_t\times S^1_z$，空间周期生成元必须类空才可避免纤维内的闭因果曲线。即使空间生成元在原 $(y^0,y^1)$ 坐标中倾斜，单值时间对应湮灭此生成元的实线性坐标。通量的时间投影必须为零，故非零 $p$ 与该类空生成元平行。在正交坐标、空间周期 $2\pi$ 时，$p^t=0$ 且 $(-4/K)p^z\in\mathbb Z$。实时间坐标可全局选取。时间联络的平坦和乐仍可能存在，能否把该坐标当作时间函数要另查其梯度。
- 若单一周期类时或类光，它沿纤维给出闭类时或闭零曲线。若有两个独立周期，类时开锥含某个周期向量，因为在周期基底中有理方向稠密。因而洛伦兹 $T^2$ 纤维本身含闭类时曲线。

特别地，任何满足零能量条件的全局解都须让非零类时向量 $\mathcal A p$ 成为周期，它的竖直轨道是闭类时曲线。若还允许保持 $G$ 与非零 $p$ 的仿射纤维拼接，类时 $p$ 的线性稳定子至多是其正交空间直线上的反射。经至多二重的闭底面覆叠后，拼接成为纯平移，同一周期论证在覆叠上成立，闭类时曲线亦投影到原时空。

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

在公开复算包的解压目录运行以下命令。程序从黎曼正规坐标的度量二阶导数计算 Christoffel 符号及其导数，由此缩并 Ricci，与水平提升推导逐块对照。它还核对全分类的边界见证、亏格三的整数周期，以及径向例的两个因果符号。复算采用整数和有理数。全方向极值与全局丛结论用上面的解析证明。

    python3 ch39-lorentz-torus-connection-flux.py
