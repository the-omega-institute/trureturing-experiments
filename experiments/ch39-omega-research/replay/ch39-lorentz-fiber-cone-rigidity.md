# 平坦洛伦兹纤维的光锥刚性

设 $(C,h)$ 是光滑闭连通黎曼曲面，$V$ 是二维实 Killing 生成元空间。用同一个固定标架 $(T,Z)=(\partial_t,\partial_z)$ 识别各纤维的生成元，取平坦纤维和正交分块度规
$$
g=h_{ij}(x)\,dx^i dx^j+G_{AB}(x)\,dy^A dy^B.
$$
这里 $G:C\to\operatorname{Sym}^2 V^*$ 光滑，$\det G<0$，且 $G(Z,Z)>0$ 处处成立。$dy^A$ 是与固定生成元互为对偶的纤维形式，纤维坐标可以有周期。采用 $\Delta_h=\operatorname{div}_h\nabla$，Ricci 符号使圆球具有正曲率。下文用 NEC 表示对指定零方向的 $\operatorname{Ric}_g(k,k)\ge0$。在耦合常数为正的 Einstein 方程中，标量曲率项和宇宙常数项在零向收缩时都消去。

在这些假设下，两条纯竖直零线上的 NEC 等价于 $G=f^2G_0$，其中 $f:C\to(0,\infty)$ 光滑，$G_0$ 是固定洛伦兹型双线性形式。此时纯竖直零向 Ricci 恒为零。若 $C$ 是亏格三的闭定向曲面，则任意 $h$ 都存在一个带非零水平分量的零向量使 Ricci 严格为负。因而两个纯竖直分支和全部水平单位方向的类时纤维补偿无法同时满足 NEC。这扩展了预先取 $G=f^2G_0$ 的翘曲模型。[原翘曲证书](ch39-lorentz-warped-null-energy.md)

## 纤维 Ricci 公式

记 $\rho=\sqrt{-\det G}$。在坐标标架中，除 $h$ 的 Christoffel 符号外，可能非零的只有
$$
\Gamma^i_{AB}=-\tfrac12 h^{ij}\partial_jG_{AB},\qquad
\Gamma^A_{iB}=\Gamma^A_{Bi}=\tfrac12(G^{-1}\partial_iG)^A{}_B,\qquad
\Gamma^A_{iA}=\partial_i\log\rho
$$
（最后一项对 $A$ 求和）。用
$$
\operatorname{Ric}_{\beta\gamma}
=\partial_\alpha\Gamma^\alpha_{\beta\gamma}
-\partial_\gamma\Gamma^\alpha_{\alpha\beta}
+\Gamma^\alpha_{\alpha\lambda}\Gamma^\lambda_{\beta\gamma}
-\Gamma^\alpha_{\gamma\lambda}\Gamma^\lambda_{\alpha\beta}
$$
缩并。在任一点取 $h$ 的法坐标。对两个竖直下标，第一项为 $-\frac12\Delta_h G$，第二项为零，第三项为 $-\frac12 h^{ij}\partial_i\log\rho\,\partial_jG$。最后一项有两项缩并，分别把 $(\alpha,\lambda)$ 取为水平与竖直、竖直与水平，各贡献 $\frac14h^{ij}\partial_iG\,G^{-1}\partial_jG$。由于结果写成了底面上的张量，得到
$$
\operatorname{Ric}_g|_V
=-\tfrac12\Delta_h G-\tfrac12 h^{ij}\partial_i\log\rho\,\partial_jG
+\tfrac12h^{ij}\partial_iG\,G^{-1}\partial_jG .
\tag{1}
$$
这里 $\Delta_h$ 分别作用于固定标架中的矩阵项。混合 Ricci 分量为零。其导数项只能取纤维导数或含本来为零的 Christoffel 符号，乘积项也没有相配的水平、竖直下标。

## 光锥斜率与漂移

令 $H=G(Z,Z)>0$。二次式 $G(T+sZ,T+sZ)$ 有两个不同实根
$$
c_\pm=\frac{-G(T,Z)\pm\rho}{H},\qquad c_+>c_-.
$$
二者是 $C$ 上的全局光滑实函数。每条竖直零线都能唯一取 $T$ 系数为 $1$，因为 $Z$ 类空。纤维二次型写作 $H(dz-c_+dt)(dz-c_-dt)$，乘积按二次型解释，故 $G_{tz}=-H(c_++c_-)/2$。有 $\rho=H(c_+-c_-)/2$。紧性使 $H$ 和根距各有严格正的下界。

任选一个分支 $c$，以 $b$ 表示另一支，置 $\delta=c-b$、$k=T+cZ$、$\ell=T+bZ$。以下矩阵导数先在固定 Killing 标架中取，再插入点上的 $k,\ell$。直接由二次型得
$$
G(k,Z)=\tfrac12H\delta,\qquad G(\ell,Z)=-\tfrac12H\delta,\qquad
B:=G(k,\ell)=-\tfrac12H\delta^2.
$$
对 $G(k,k)=0$ 作全导数，得 $(\partial_iG)(k,k)=-H\delta\,\partial_i c$。对 $G(k,\ell)=B$ 作全导数并减去两项来自斜率的导数，得
$$
(\partial_iG)(k,\ell)
=\partial_i B+\tfrac12H\delta\,\partial_i(c-b)
=B\left(\frac{\partial_iH}{H}+\frac{\partial_i\delta}{\delta}\right)
=B\,\partial_i\log\rho .
$$
在 $(k,\ell)$ 中，$G^{-1}$ 的两个非对角项是 $1/B$，对角项为零。因此
$$
h^{ij}(\partial_iG\,G^{-1}\partial_jG)(k,k)
=-2H\delta\,\langle dc,d\log\rho\rangle_h.
$$
计算 $(\Delta_hG)(k,k)$ 时，把 $s=c(p)$ 固定为常数，先对 $H(s-c)(s-b)$ 取拉普拉斯，再在 $p$ 代入。此时一个因子为零，另一个因子为 $\delta$，所以
$$
(\Delta_hG)(k,k)
=-H\delta\,\Delta_hc-2\delta\,\langle dH,dc\rangle_h
+2H\,\langle dc,db\rangle_h .
$$
将三项代回 (1)，再用 $d\log\rho=d\log H+d\delta/\delta$，得
$$
\boxed{\quad
\operatorname{Ric}_g(k,k)=\frac{H\delta}{2}
\left[\Delta_h c+
\left\langle d\log H-\frac{d(c+b)}{\delta},dc\right\rangle_h\right].
\quad}
\tag{2}
$$
每个二次梯度项都含 $dc$。对给定的 $G$，将 $\nabla\log H-(\nabla c+\nabla b)/\delta$ 视为已知向量场，括号内就是作用于 $c$ 的线性椭圆算子 $L_c$，系数光滑且无零阶项。同一个写法适用于任一分支，且归一化 $k$ 的缩放只会把 Ricci 收缩乘以正平方。

上支的 $H\delta/2$ 为正，故上支 NEC 给出 $L_{c_+}c_+\ge0$。$c_+$ 在闭曲面上取得最大值，强极大值原理迫使它恒定。下支的系数为负，故下支 NEC 给出 $L_{c_-}c_-\le0$。对 $-c_-$ 用强极大值原理，同样得到 $c_-$ 恒定。两条斜率固定后，可取 $f=\sqrt H$，取 $G_0$ 为这两条固定斜率在 $H=1$ 时的二次型。反之，固定 $G_0$ 使两条斜率恒定，代回 (2) 给出两个分支处处饱和。

对分别翘曲的对角纤维 $-a^2dt^2+b^2dz^2$，令 $r=a/b$，两斜率为 $\pm r$，$H=b^2$。两支的收缩均为 $r\,\operatorname{div}_h(b^2\nabla r)$。由 $b^2\nabla r=b\nabla a-a\nabla b$，也可写成 $a^2(\Delta_h a/a-\Delta_h b/b)$。此时只需在闭曲面上对散度积分并用 $r>0$，就知该散度恒为零，从而 $r$ 恒定。

## 任意底面度规的亏格三障碍

设 $\hat h=f^{-2}h$、$u=\log f$、$w=f^{-1}$，则 $g=e^{2u}\bar g$，其中 $\bar g=\hat h+G_0$。任一零向量 $k=e+v$ 满足 $G_0(v,v)=-\hat h(e,e)$。反过来，每个水平 $e$ 都可取 $v=|e|_{\hat h}T_0$，其中 $T_0$ 是一个固定的 $G_0$ 单位类时向量。四维共形变换给出
$$
\operatorname{Ric}_{g}=\operatorname{Ric}_{\bar g}
-2\operatorname{Hess}_{\bar g}u+2\,du\otimes du
-\big(\Delta_{\bar g}u+2|du|_{\bar g}^2\big)\bar g .
$$
最后一项在零向量上消去。平直纤维对 $\operatorname{Ric}_{\bar g}$ 没有贡献，乘积连接使 $\operatorname{Hess}_{\bar g}u(k,k)=\operatorname{Hess}_{\hat h}u(e,e)$。再用 $w=e^{-u}$ 得
$$
\operatorname{Ric}_g(k,k)
=K_{\hat h}\hat h(e,e)-2\operatorname{Hess}_{\hat h}u(e,e)+2\,du(e)^2
=\left(K_{\hat h}\hat h+\frac{2}{w}\operatorname{Hess}_{\hat h}w\right)(e,e).
\tag{3}
$$
因此全 NEC 等价于括号中的张量半正定。置 $\phi=-2\log f$，该张量就是二维的 $\operatorname{Ric}^0_\phi=\operatorname{Ric}_{\hat h}+\operatorname{Hess}_{\hat h}\phi+\frac12d\phi\otimes d\phi$。

亏格 $\gamma\ge1$ 时，$H_1(C;\mathbb Z)=\mathbb Z^{2\gamma}$，于是万有覆叠为非紧完备空间。取长度趋于无穷的最短测地线段，用甲板变换把中点送入同一个紧集。该紧集可取为半径为底面直径的闭球，因为任意底面最短路都可从固定提升点开始提升。中点及单位切向的收敛子列给出极限测地线，其每段仍由距离连续性实现最短，因此是度量线。由于 $C$ 紧且 $f>0$，提升的 $\phi$ 有上界。若 (3) 处处半正定，则满足 Wylie 推论 1.3 的 $\mathrm{CD}(0,N)$ 条件，取 $N=0<1$。该推论给出万有覆叠的黎曼直积分裂 $\mathbb R\times L$。$L$ 为一维，故 $\hat h$ 平坦，Gauss–Bonnet 要求 $2\pi\chi(C)=0$。亏格三有 $\chi(C)=-4$，故 (3) 必在某个 $e\ne0$ 上严格为负。 [原翘曲证书的分裂论证](ch39-lorentz-warped-null-energy.md#度量线分裂和闭曲面的分类) · [Wylie 推论 1.3](https://arxiv.org/pdf/1506.03800v2#page=2)

纯竖直 NEC 留下任意正的 $f$。例如取 $\hat h$ 为单位圆球、$q$ 为球面高度、$w=1+q/2$、$f=1/w$、$h=f^2\hat h$，再取固定非对角 $G_0=(dz-\frac32dt)(dz+\frac12dt)$。由 $\operatorname{Hess}_{\hat h}q=-q\hat h$，(3) 为 $\frac{1-q/2}{1+q/2}\hat h(e,e)$，对 $e\ne0$ 严格为正，两个纯竖直分支则取零。把底面换成亏格三，竖直饱和仍成立，(3) 必出现负值。

证明的输入是整张底面的光滑度规、固定 Killing 标架及逐点竖直不等式。若用某一枚 Riemann $\zeta$ 零点生成候选几何，每个候选仍须单独核对这些假设，公式中没有零点高度。若只知道某一点的 Riemann 曲率张量为零，也无法推出全局光锥刚性。例如可在平坦环面的一个小圆盘内以光滑紧支扰动改动一条斜率并保持根距为正，盘外度规仍平坦，盘内某点必违反一支竖直 NEC。

## 扭曲连接

允许 $\theta^A=dy^A+A^A$，取 $g=h+G_{AB}\theta^A\theta^B$。记 $\mathcal F=dA^A U_A$ 为取值于 Killing 代数的曲率，$U_A=\partial_{y^A}$。在水平提升标架 $E_i$ 中，$[E_i,E_j]=-\mathcal F_{ij}$ 加上底面括号的提升，$[E_i,U_A]=0$。Koszul 公式使 $\nabla_{E_i}E_j$ 多出竖直项 $-\mathcal F_{ij}/2$，使 $\nabla_{E_i}U_A=\nabla_{U_A}E_i$ 多出水平项 $T_A(E_i)$，其中
$$
h(T_A(E_i),E_j)=\tfrac12 G(U_A,\mathcal F_{ij}).
$$
$\nabla_{U_A}U_B=-\frac12(\nabla_hG_{AB})^{\mathrm{hor}}$ 与无扭曲时相同。用 $R(X,U_A)U_B=\nabla_X\nabla_{U_A}U_B-\nabla_{U_A}\nabla_XU_B-\nabla_{[X,U_A]}U_B$ 求迹。对水平 $X$，第一项的新贡献是竖直的，第二项额外给出水平项 $-T_A T_B X$，第三项为零。对竖直 $X$，连接的新水平项在取竖直迹时消去。对 $U_A=U_B=k$ 收缩，并在一点取 $h$ 的正交单位标架 $(E_1,E_2)$，得
$$
\operatorname{Ric}^{A}_g(k,k)
=\operatorname{Ric}^{A=0}_g(k,k)+\tfrac12 G\big(k,\mathcal F(E_1,E_2)\big)^2 .
\tag{4}
$$
右端第一项是对相同 $h,G$ 计算的 (2)。第二项可抵消该分支的负值。

例如在平坦底面环面取 $x,y$ 模 $2\pi$，置 $m(x)=\sin^4 x/32$，取
$$
g=dx^2+dy^2-dt^2+(dz-\cos x\,dy-m(x)dt)^2 .
$$
$Z$ 处处单位类空，$c_\pm=m\pm1$ 都不恒定。这里 $\mathcal F=(\sin x\,dx\wedge dy)Z$，两支的 $G(k_\pm,Z)$ 为 $\pm1$。由 (2) 和 (4)，两支的 Ricci 收缩为 $\pm m''-(m')^2+\frac12\sin^2 x$。因 $|m''|\le(12/32)\sin^2 x$ 且 $(m')^2\le(16/32^2)\sin^2 x$，两支都至少为 $(7/64)\sin^2 x$。在 $x=\pi/2$ 分别为 $3/8,5/8$。

同一反例机制也适用于任意闭底面。取在坐标盘内支撑的 $A^z$，使 $|dA^z(E_1,E_2)|$ 在较小闭盘上有正下界。取支撑在小盘内部的非恒定 $m$，用纤维形式 $-dt^2+(dz+A^z-m\,dt)^2$。把 $m$ 乘以足够小的正数，使 $|\Delta_hm|+|dm|_h^2$ 小于小盘内曲率平方项的下界。小盘外 $m$ 及其导数为零。于是两支满足竖直 NEC 且光锥随底点变化，包括亏格三的底面。

## 缺少全局斜率

即使有全局固定 Killing 标架，若取消共同的类空生成元，刚性也可失败。在平坦底面环面仍取 $x$ 模 $2\pi$，令
$$
G(x)=
\begin{pmatrix}-\cos x&\sin x\\ \sin x&\cos x\end{pmatrix}.
$$
有 $G^{-1}=G$、$\rho=1$、$G''=-G$、$(G')^2=I$、$G'G=-GG'$，所以 $G'G^{-1}G'=-G$。式 (1) 给出整块竖直 Ricci 恒零。$G(x+\pi)=-G(x)$ 表明没有固定向量能处处类空，光锥则随 $x$ 转动。

如果只要求 $Z$ 全局固定，却允许其余 Killing 标架具有线性和乐，也能失去全局实斜率。在 $\mathbb R^2_{x,y}\times\mathbb R_t\times S^1_z$ 取 $dx^2+dy^2+dz^2-e^{2x}dt^2$，以 $(x,y,t,z)\mapsto(x+1,y,e^{-1}t,z)$ 及 $y\mapsto y+1$ 取商。两变换都是等距映射，底面为平坦环面，$Z$ 下降为单位类空生成元，$\partial_t$ 只给出局部固定标架。局部斜率 $\pm e^x$ 随和乐缩放，(2) 在所用归一化下给出两支均为 $e^{2x}>0$。因此即使连接在局部是正交平坦的，单有 $Z$ 也无法替代全局固定生成元空间的识别。

这些模型给出第四问所涉经典几何的条件性障碍。由同一主联络推出四维相互作用洛伦兹引力、绝对牛顿标度和辐射稳定微正暗能量仍是开放问题，原四问均开放。[第四问](https://github.com/the-omega-institute/trureturing-books/blob/f54e34484ecc530a3b5aa10a0c5e494bdd28881c/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q4-lorentzian-gravity-and-dark-energy)

## 有理二阶导数复算

在本目录运行 Python 3 标准库脚本。

~~~sh
python3 -IB ch39-lorentz-fiber-cone-rigidity.py
~~~

程序直接从完整坐标度规的有理值、梯度和二阶偏导计算 Christoffel 符号及其一阶偏导，再缩并得到 Ricci。它逐项与 (1) 比较，并独立计算 (2) 的两侧。一般例中 $h$ 和 $G$ 都有非对角项，两支的拉普拉斯、$d\log H$ 漂移和光锥漂移均非零，两支收缩分别为 $2473459/2318400$ 和 $1510151/13330800$。只留下同号斜率二阶导数的例子给出 $2,-2$，固定一条斜率的例子给出 $0,-1060789/13330800$。分别翘曲的对角例给出 $4/3,4/3$。翘曲非恒定的非对角共形例按矩阵项核对 (3)，并给出竖直饱和和一个负的混合收缩。程序还复算旋转光锥的三个有理点、线性和乐的一个点及扭曲环面的三个有理点。全局恒定和亏格障碍由上面的书面推导给出。[复算源码](ch39-lorentz-fiber-cone-rigidity.py)
