# 闭欧氏鞍点的实洛伦兹乘积与通量约束

取号规 $(-+++)$、$\kappa>0$ 和 $\Lambda<0$。闭欧氏鞍点的曲率对 $(2\Lambda,0)$ 有局部实洛伦兹 Einstein–Maxwell 实现，时间必须位于负曲率因子。此时所有实解的 Maxwell 场都沿两个面积形式，且 $E^2+B^2=-2\Lambda/\kappa$。原闭定向亏格三曲面不能成为这个洛伦兹因子。若还保持原环面的面积与磁周期，单位通量鞍点的非零欧氏纵向场会要求 $E^2<0$。这是第四问所设经典模型内的手工推导。[第四问](https://github.com/the-omega-institute/trureturing-books/blob/f2ffbdbc34f6d73c3bc462e7770632d463fc364f/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#L105)

## 欧氏输入

公开鞍点经过全局剪切后是 $C\times T^2$，其中 $C$ 是闭定向亏格三曲面，两个因子的面积为 $A_C=2\pi u$、$A_T=2\pi v$。取乘积取向并写
$$
F_{\mathrm E}=s\,\sigma_C+t\,\sigma_T,\qquad
s=M/u,\qquad t=n/v.
$$
$\sigma_C,\sigma_T$ 是两个度量的面积形式，两个归一化的曲率周期为 $(M,n)$。原显式单位通量族有 $n=\pm1$、$M=-3n$。直接将 $F_{\mathrm E}$ 放进正交标架，应力的两块系数依次为 $(s^2-t^2)/2$、$(t^2-s^2)/2$。因此以球面为正曲率、$\kappa=8\pi G/e^2$、背景旋量为零的单场方程给出
$$
K_C=2\Lambda=-4/u,\qquad K_T=0,\qquad
D:=t^2-s^2=-2\Lambda/\kappa>0.
$$
其中 $K_Cu=-4$ 也由 Gauss–Bonnet 得到。$G,e^2,\Lambda$ 是模型输入。固定公开基线已经给出欧氏方程、通量归一化和形状 Hessian。本实验补的是允许任意实 $F$ 的两种洛伦兹时间配置，以及同一几何上的通量保持条件。[公开剪切模型](https://github.com/the-omega-institute/trureturing-experiments/blob/bbfaf10d8e4ffa7b9688a7aa2d3932865ec278f5/experiments/ch39-omega-research/replay/ch39-three-mode-saddle-moduli.md#L13) · [固定基线的形状 Hessian](https://github.com/the-omega-institute/trureturing-experiments/blob/bbfaf10d8e4ffa7b9688a7aa2d3932865ec278f5/experiments/ch39-omega-research/replay/ch39-torus-shape-metric-hessian.md)

## 时间在平坦因子

采用
$$
T_{ab}=F_{ac}F_b{}^c-\tfrac14g_{ab}F_{cd}F^{cd},\qquad
\operatorname{Ric}=\Lambda g+\kappa T,\qquad
dF=d{*}F=0 .
$$
四维 Maxwell 应力无迹，因此上述 Ricci 形式等价于 Einstein 方程。对任意零向量 $k$，置 $w=\iota_k F$。反对称性给 $w(k)=0$。取正交标架并将 $k$ 写成 $\alpha(e_0+e_1)$，则 $w_0=-w_1$，从而
$$
T(k,k)=g^{-1}(w,w)=w_2^2+w_3^2\ge 0 .
$$
这是实 Maxwell 场的零能量条件。证明只用点态实性和反对称性。

令 $e_0$ 是平坦洛伦兹因子的单位类时向量，$e_2$ 是负曲率 Riemannian 因子的单位向量。对 $k=e_0+e_2$，二维 Ricci 张量为 $Kg$，故
$$
\operatorname{Ric}(k,k)=K_C=2\Lambda<0 .
$$
$\Lambda g(k,k)$ 为零，而 $\kappa T(k,k)\ge0$。任何带负曲率空间块和平坦时间块的这种直积都出现局部矛盾。这个结论涵盖带跨因子分量的任意实 $F$，也涵盖若干独立实 Maxwell 场的正耦合应力和。

## 时间在负曲率因子

令洛伦兹二维因子为 $L$。其曲率必取 $K_L=2\Lambda$，局部模型是 $\mathrm{AdS}_2$。例如设 $\ell^2=-1/(2\Lambda)$，局部度量 $\ell^2(-d\tau^2+dy^2)/y^2$ 的 Ricci 张量等于 $-g_L/\ell^2$。平坦 $T^2$ 可保留原度量。在同时适配两块的正交标架中，$k_\pm=e_0\pm e_1$ 有 $\operatorname{Ric}(k_\pm,k_\pm)=0$。两条零方向要求
$$
0=T(k_\pm,k_\pm)=(F_{02}\pm F_{12})^2+(F_{03}\pm F_{13})^2.
$$
对实 $F$，两式合起来强制 $F_{02}=F_{03}=F_{12}=F_{13}=0$。于是 $F=E\,\sigma_L+B\,\sigma_T$，其中 $\sigma_L=e^0\wedge e^1$、$\sigma_T=e^2\wedge e^3$。取体积形式 $\sigma_L\wedge\sigma_T$，则
$$
{*}_{\mathrm L}\sigma_L=-\sigma_T,\qquad
{*}_{\mathrm L}\sigma_T=\sigma_L.
$$
两面积形式都闭合。$dF=0$ 给 $d_T E=0$、$d_L B=0$，而 $d{*}_{\mathrm L}F=0$ 给 $d_T B=0$、$d_L E=0$。所以 $E,B$ 在连通块上是常量。

按 $L,T^2$ 分块，应力为 $(-\rho g_L,\rho g_T)$，其中 $\rho=(E^2+B^2)/2$。完整方程化为
$$
K_L=\Lambda-\kappa\rho,\qquad 0=\Lambda+\kappa\rho.
$$
故实常量 $E,B$ 给出源自由局部解的充要条件是
$$
E^2+B^2=-2\Lambda/\kappa=D.
$$
在 $\mathrm{AdS}_2$ 的可缩局部片与整个平坦环面的乘积上，若还要求 $F$ 是单位荷 $U(1)$ 联络的实曲率，需且只需额外满足 $A_TB/(2\pi)\in\mathbb Z$。这来自唯一的整二周期 $T^2$，在该片上可分别取环面线丛的联络与纵向面积形式的局部原始形式。

## 延续场与保持周期

在上半平面的同一局部图使用 $x$ 表示欧氏坐标，以 $\tau=-ix$ 将洛伦兹度量拉回为欧氏度量。相容的取向下 $\sigma_L$ 拉回成 $-i\sigma_C$，$\sigma_T$ 保持。因此逐项 Wick 延续要求
$$
s=-iE,\qquad t=B,\qquad E=is.
$$
这个替换满足双线性复化方程，因为 $E^2+B^2=t^2-s^2$。逆向旋转给相反的虚数号。若改为旋转平坦因子，在以该因子为电块的标架中，形式替换为 $E=it,\ B=s$。此时 $\kappa(E^2+B^2)=2\Lambda<0$，只能在同一双线性复化下解释。

在保留的定向环面上，定义电周期为 $\int_{T^2}{*}F$，磁周期为 $\int_{T^2}F$。欧氏 Hodge 星交换两块，故
$$
(Q_{\mathrm E},P_{\mathrm E})=(A_Ts,A_Tt),\qquad
(Q_{\mathrm L},P_{\mathrm L})=(-A_TE,A_T B).
$$
于是逐项 Wick 延续给 $Q_{\mathrm L}=-iQ_{\mathrm E}$、$P_{\mathrm L}=P_{\mathrm E}$。当 $s\ne0$，原电周期无法以同一实值通过该延续保留。欧氏的另一个有向积分 $\int_C F_{\mathrm E}=A_Cs=2\pi M$ 是沿原曲面的曲率周期。$C$ 并非局部洛伦兹产品中的闭周期，故这个整数也没有由该延续给出的对应纵向积分。

即使允许重新选择实场，固定原环面面积与磁周期也强制 $B=t$，进而 $E^2=-s^2$。具有非零 $s$ 的单位通量族全被排除。若 $s=0$，则 $E=0$、$B=t$ 是同时保持两个周期的局部实解。

若只在固定环面上保持同一个数值 $Q_{\mathrm L}=Q_{\mathrm E}$，可以取 $E=-s$，实解存在恰当且仅当 $t^2\ge2s^2$，此时 $B^2=t^2-2s^2$。这是重新选源的条件。若还要求实曲率的磁周期量子化，原单位通量且 $s\ne0$ 时会有 $|vB|<1$，因而必须 $B=0$，只剩临界等号 $t^2=2s^2$。若允许改变环面面积为 $A'_T$，则当且仅当
$$
A'_T/A_T=\sqrt{(s^2+t^2)/(t^2-s^2)}
$$
时，可用 $E=-s A_T/A'_T$、$B=t A_T/A'_T$ 同时匹配两个实环面周期和原曲率对。此时磁整数保持，但重新缩放了环面并重新选择了实场。

## 全局范围

闭定向曲面上的时定向 Lorentz 度量给出一个处处非零的类时向量场。Poincaré–Hopf 随即要求欧拉数为零。若无时定向，取双层时定向覆盖，在覆盖上应用同一论证。覆盖的欧拉数是底面的两倍，所以底面仍须满足 $\chi=0$。闭亏格三曲面的 $\chi=2-2g=-4$ 排除了这样的度量，且对曲率常量没有额外要求。

四维乘积的 $\chi(C\times T^2)=\chi(C)\chi(T^2)=0$。环面提供一个全局单位切向量 $U$，在正定乘积度量 $h$ 中将该方向的号翻转，即 $g=h-2U^\flat\otimes U^\flat$，便得到同一流形上的 Lorentz 度量。这一构造让时间位于平坦因子，已被前述零能量计算排除为实 Einstein–Maxwell 解。原剪切产生的坐标混合项是同一产品的拉回，结论仍适用。改变实际曲率分块的非乘积度量需另查 $\operatorname{Ric}(k,k)$ 和场方程。复化后平方和的实非负性也失效，上面的虚电场只给出局部复解。这些结果约束所选曲率数据的经典产品延续。原四问仍开放，第四问中的四维相互作用引力极限、牛顿常数和微正暗能量尚无此处的推导。[研究图谱](https://github.com/the-omega-institute/trureturing-experiments/blob/bbfaf10d8e4ffa7b9688a7aa2d3932865ec278f5/experiments/ch39-omega-research/README.md#统一问题研究图谱)

## 精确复算

从本目录运行 Python 3 标准库脚本。脚本以六个基向量和十五个两两和确定三个零方向收缩式的全部二次系数，直接比较张量收缩和平方和。它另由二维 Christoffel 公式独立复算两种号规的 Ricci 张量，核对 Hodge 星、未取迹反演的 Einstein 残差和有理周期。全局论证见上文。

~~~sh
python3 -IB ch39-lorentz-product-flux-obstruction.py
shasum -a 256 ch39-lorentz-product-flux-obstruction.md ch39-lorentz-product-flux-obstruction.py
~~~

原单位通量有理例取 $(u,v,\kappa,\Lambda,s,t)=(1,1/5,1/4,-2,-3,5)$。平坦时间下混合零方向的 Ricci 收缩是 $-4$。负曲率时间下为 $+4$，曲面两条零方向的收缩均为零。另选的实局部场包括 $(E,B)=(12/5,16/5)$ 和纯电解 $(4,0)$，后者在原环面上的磁周期为整数零。固定原磁周期 $2\pi$ 则会要求 $E^2=-9$。第二个单位通量有理例取 $(u,v,\kappa,\Lambda,s,t)=(1,2/11,16/85,-2,-3,11/2)$。实场 $(E,B)=(3,7/2)$ 保持归一化电周期 $-6/11$，磁周期从 $1$ 变成 $7/11$，故只作为实二形式的例子。[复算脚本](ch39-lorentz-product-flux-obstruction.py)
