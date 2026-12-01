# 平坦洛伦兹纤维的翘曲零能量障碍

设 $C$ 为连通闭定向曲面，$g_C$ 为任意光滑 Riemannian 度量，$f:C\to(0,\infty)$ 光滑。取正交翘曲度量
$$
g=g_C+f^2\eta_{1,1},\qquad \eta_{1,1}=-dt^2+dz^2 .
$$
采用球面高斯曲率为正的约定和 $\Delta=\operatorname{div}\nabla$。以下是在公开直积结果上作的书面推导，涵盖任意正翘曲和任意常数 $\Lambda$。[直积基准](https://github.com/the-omega-institute/trureturing-experiments/blob/52ff9e14d45f481ed2369279f08a3c6d1f97bed0/experiments/ch39-omega-research/replay/ch39-lorentz-product-flux-obstruction.md)

## 负曲率时的极小点证书

以 $i,j$ 表示曲面坐标、$\alpha,\beta$ 表示纤维坐标。除了 $g_C$ 的 Christoffel 符号，非零项来自 $\Gamma^i_{\alpha\beta}=-f\,(\nabla^i f)\eta_{\alpha\beta}$ 与 $\Gamma^\alpha_{i\beta}=(\partial_i f/f)\delta^\alpha_\beta$ 及其下标对称项。缩并得
$$
\operatorname{Ric}_g|_{TC}=K_C g_C-\frac{2}{f}\operatorname{Hess}_{g_C}f,\qquad
\operatorname{Ric}_g|_{\mathrm{fib}}=-(f\Delta_{g_C} f+|\nabla f|^2_{g_C})\eta_{1,1},\qquad
\operatorname{Ric}_g(TC,T\mathrm{fib})=0 .
$$
水平修正等于 $-2(\operatorname{Hess}\log f+d\log f\otimes d\log f)$，纤维修正等于 $-\operatorname{div}(f\nabla f)\eta_{1,1}$。对 $g_C$ 单位向量 $e$，取 $k=e+f^{-1}\partial_t$，则
$$
\operatorname{Ric}_g(k,k)=K_C+\frac{\Delta_{g_C} f-2\operatorname{Hess}_{g_C}f(e,e)}{f}
                         +\frac{|\nabla f|_{g_C}^2}{f^2}.
$$
紧性给出全局极小点 $p$。此处 $df=0$，设 Hessian 相对 $g_C$ 的本征值为 $0\le\lambda_{\min}\le\lambda_{\max}$。取 $e$ 为最大本征值的单位本征向量，就有
$$
\operatorname{Ric}_g(k,k)\big|_p
=K_C(p)+\frac{\lambda_{\min}-\lambda_{\max}}{f(p)}
\le K_C(p).
$$
所以 $K_C<0$ 处处成立时，任意 $f$ 都给出一条严格负的零向收缩。只要某个全局极小点满足 $K_C(p)<0$，同一证书便成立。

任意满足 Einstein 方程且耦合 $\kappa>0$ 的实应力都有 $\kappa T(k,k)=\operatorname{Ric}_g(k,k)$。标量曲率项和 $\Lambda g$ 都被 $g(k,k)=0$ 消去。实 Maxwell 场满足点态零能量条件（NEC），因为 $T(k,k)=g^{-1}(\iota_kF,\iota_kF)\ge0$。正交于零向量的协向量具有非负平方范数。故上述严格负值排除任何满足 NEC 的源，允许 Maxwell 场本身带跨因子分量。

## 任意曲面度量的光学判据

置 $\hat g=f^{-2}g_C$、$u=\log f$，则 $g=e^{2u}\bar g$，其中 $\bar g=\hat g+\eta_{1,1}$。若 $k=(e,v)$ 为零向量，则 $\eta_{1,1}(v,v)=-\hat g(e,e)$。每个水平 $e$ 都可取 $v=|e|_{\hat g}\partial_t$，而在 $e=0$ 时 $v$ 可为任意纤维零向量。四维共形 Ricci 公式为
$$
\operatorname{Ric}_{e^{2u}\bar g}
=\operatorname{Ric}_{\bar g}-2\operatorname{Hess}_{\bar g}u+2\,du\otimes du
-(\Delta_{\bar g}u+2|du|_{\bar g}^2)\bar g .
$$
由于 $u$ 只依赖曲面，产品连接给出 $\operatorname{Hess}_{\bar g}u(k,k)=\operatorname{Hess}_{\hat g}u(e,e)$，而平坦纤维的 Ricci 张量为零。于是
$$
\operatorname{Ric}_g(k,k)
=\operatorname{Ric}_{\hat g}(e,e)-2\operatorname{Hess}_{\hat g}u(e,e)+2[du(e)]^2.
$$
纯纤维零向量恒饱和。令 $\phi=-2\log f$、$w=f^{-1}$。在 Riemannian 实维数 $n=2$、有效维数 $N\ne n$ 下，Wylie 的约定是 $\operatorname{Ric}^N_\phi=\operatorname{Ric}_{\hat g}+\operatorname{Hess}_{\hat g}\phi-d\phi\otimes d\phi/(N-n)$。取 $N=0$，上式给出等价条件
$$
\operatorname{Ric}_g(k,k)\ge0\quad\text{对所有零向量 }k
\quad\Longleftrightarrow\quad
\operatorname{Ric}^0_\phi
=\operatorname{Ric}_{\hat g}+\operatorname{Hess}_{\hat g}\phi+\tfrac12d\phi\otimes d\phi
=K_{\hat g}\hat g+\frac{2}{w}\operatorname{Hess}_{\hat g}w\ \ge0 .
$$
因此所用曲率下界是光学度量的带权 $\mathrm{CD}(0,0)$。这里 $\mathrm{CD}$ 采用原文定义 1.1 的光滑张量意义。[Wylie 原文 v2，定义 1.1](https://arxiv.org/pdf/1506.03800v2#page=1)

## 度量线、分裂和闭曲面的分类

若 $C$ 的亏格 $\gamma\ge1$，则 $H_1(C;\mathbb Z)=\mathbb Z^{2\gamma}$，故普遍盖 $\widetilde C$ 有无限多张。提升后的光学度量完备，$\widetilde C$ 非紧，甲板变换是等距且作用余紧。取长度趋于无穷的单位速最短线段，以其中点为参数零点，再用甲板变换将中点移入同一紧集。这个紧集可取为以固定点为中心、半径等于底面直径的闭球，因为底面最短路径可从该固定点提升，且甲板变换在每条点纤维上传递。中点的单位切向量有收敛子列。测地流的连续性与距离的连续性保证极限测地线的每个有限子段仍实现两端距离，所以极限是定义在整条 $\mathbb R$ 上的度量线。

$f$ 在闭曲面上有严格正的最小值，故提升的 $\phi=-2\log f$ 有上界。提升空间完备且含度量线，零向收缩非负给出 $\mathrm{CD}(0,0)$，所以满足 Wylie 推论 1.3 的假设。推论给出黎曼等距直积 $\mathbb R\times L$，其中 $\phi$ 仅依赖 $L$。原文定理 1.2 在 $N=1$ 时给出沿 $\mathbb R$ 的翘曲积。推论的证明用到 $\operatorname{Ric}_\phi^1(\partial_r,\partial_r)=0$，于是
$$
\operatorname{Ric}_\phi^N(\partial_r,\partial_r)
=\frac{N-1}{(n-1)(n-N)}\big(\partial_r\phi\big)^2.
$$
严格负的系数与 $\operatorname{Ric}^N_\phi\ge0$ 联立，强制 $\partial_r\phi=0$ 并消除分裂中的翘曲。[Wylie，定理 1.2 与推论 1.3](https://arxiv.org/pdf/1506.03800v2#page=2) · [推论的证明](https://arxiv.org/pdf/1506.03800v2#page=10) · [期刊 DOI](https://doi.org/10.1090/tran/7003)

$L$ 是一维，直积的高斯曲率恒为零。曲率通过局部等距覆盖下降，故 $K_{\hat g}\equiv0$。Gauss–Bonnet 给出 $0=\int_C K_{\hat g}\,dA_{\hat g}=2\pi\chi(C)$。因此有以下结论。

- 亏格 $\gamma\ge2$ 时，对每一个 $g_C$ 和每一个正 $f$，都存在 $\operatorname{Ric}_g(k,k)<0$ 的零方向。任意 $\Lambda$ 下都无法用满足 NEC 的源实现该 Einstein 几何。
- $\chi(C)=0$ 时，$\operatorname{Ric}_g(k,k)\ge0$ 对所有零方向成立，当且仅当 $g_C$ 平坦且 $f$ 常数。必要性由 $K_{\hat g}=0$ 得到 $\operatorname{Hess}_{\hat g}w\ge0$，从而 $\Delta_{\hat g}w\ge0$。闭曲面上 $\int_C\Delta_{\hat g}w\,dA_{\hat g}=0$，故 $w$ 调和并由紧性和连通性为常数。于是 $g_C=f^2\hat g$ 也平坦。充分性来自平坦直积，其全部零向收缩为零。在四维无迹 Maxwell 应力的情形，若还要求完整 Einstein 方程，则取迹给出 $\Lambda=0$，方程随即给出 $T=0$，由实场在正交标架中的能量密度 $(|E|^2+|B|^2)/2$ 得到 $F=0$。

因此对固定的闭定向曲面，存在某对 $(g_C,f)$ 满足几何 NEC 当且仅当 $\chi(C)\ge0$。平坦环面的零向收缩处处为零。下述球面族在水平分量非零的零向量上严格为正，在纯纤维零向量上取零。

## 精确例与阈值

1. **负曲率曲面。** 在闭常曲率 $-4$ 曲面的上半平面局部图中，取 $g_C=(dx^2+dy^2)/(4y^2)$，令 $f=1+x^2+2(y-1)^2$ 于 $p=(0,1)$ 附近成立。可用取值于 $[0,1]$ 的光滑截断，把二次项与图外的正常数作凸组合，因而全局 $f\ge1$ 且 $p$ 为极小点。两个主 Hessian 值分别是 $8,16$。相应的 $g_C$ 单位水平向量给出零向收缩 $4,-12$，故选择最大本征方向对点态证书有实质作用。
2. **平坦光学环面。** 取 $x,y$ 模 $2\pi$、$\hat g=dx^2+dy^2$、$f=2+\cos x$。水平 $e=\partial_x$ 的零向收缩在 $x=\pi,0,\pi/2$ 分别为 $-2,2/3,1$。任意常数 $f>0$ 则给出饱和例。
3. **球面。** 取单位圆球光学度量，以 $q$ 表示单位球的高度函数，令 $w=1+a q$，$|a|<1$，$f=1/w$。单位球上 $\operatorname{Hess}q=-q\hat g$，故 $\operatorname{Ric}^0_\phi=\dfrac{1-a q}{1+a q}\hat g$ 恒正。由二维共形曲率公式 $K_{g_C}=w^2(1+\Delta_{\hat g}\log w)$，以及 $\Delta q=-2q$、$|\nabla q|^2=1-q^2$，得到 $K_{g_C}=1-a^2$。当 $a=1/2$ 时，北极和从南极作球极投影所得的坐标点 $(1/2,1/3)$ 的带权系数分别为 $1/3,75/121$，原曲率均为 $3/4$。
4. **Wylie 的 $N=1$ 阈值。** 在 $\mathbb R^2$ 上取 $h=dr^2+e^{2b(r)}ds^2$ 与势 $\phi=b(r)=-\log\cosh r$。Cauchy 列的 $r$ 坐标有界，长度小于一的连接曲线留在一个固定的稍宽 $r$ 带上。该带上 $e^{2b}$ 有正下界，故 $s$ 坐标也成 Cauchy 列，度量完备。固定 $s$ 的 $r$ 直线实现两端距离，$\phi\le0$。在正交标架中，$K_h=-b''-(b')^2$，$\operatorname{Hess}\phi=\operatorname{diag}(b'', (b')^2)$。所以 $\operatorname{Ric}^1_\phi=\operatorname{diag}(0,-b'')\ge0$，但 $K_h(0)=1$。在 $\tanh r=1/2$ 时，$\operatorname{Ric}^0_\phi(\partial_r,\partial_r)=-1/8$。该完备二维例只有翘曲分裂结论。

结论的适用范围是平坦洛伦兹纤维与闭曲面的正交翘曲度量。具有真正混合的非正交纤维、曲纤维及非紧底面的模型需各自检验。这里得到的是第四问所涉经典几何的零能量障碍，原四问仍开放。[第四问](https://github.com/the-omega-institute/trureturing-books/blob/f2ffbdbc34f6d73c3bc462e7770632d463fc364f/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#L105)

## 复算

在本目录以 Python 3 标准库运行下列命令。程序从有理度量值及其一、二阶坐标导数计算四维 Christoffel 符号与 Ricci 张量，逐矩阵项核对零向收缩的原度量和光学度量公式，并复算上述精确点值。全局结论使用前面的书面证明。

~~~sh
python3 -IB ch39-lorentz-warped-null-energy.py
shasum -a 256 ch39-lorentz-warped-null-energy.md ch39-lorentz-warped-null-energy.py
~~~
