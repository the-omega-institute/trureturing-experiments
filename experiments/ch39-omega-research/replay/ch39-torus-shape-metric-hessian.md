# 单位通量欧氏鞍点的环面形状 Hessian

在剪切后的光滑闭乘积 $X=C_{T,q}\times T^2$ 上，允许环面形状随曲面坐标变化，并逐点固定环面面积。两种实的环面无迹形变给出四维横向无迹（TT）度量扰动。它们张成完整经典 Einstein–Maxwell Hessian 的一个不变块。以四维自然 $L^2$ 度量表示作用 Hessian，这一块是两份 $\Delta_C/(32\pi G)$，其中 $\Delta_C=-\operatorname{div}_C\nabla$。在单位通量三盖碰撞族中，平凡根支给六枚趋零的正形状本征值，八个非平凡根支各给两枚，均计重数。每个光滑鞍点还有两枚恒为零的常数形状模。以下是经典模型内的手工推导和符号复算。[固定公开基线](https://github.com/the-omega-institute/trureturing-experiments/tree/b75e3851c178e228b003a8e52bf46324b0f66e16/experiments/ch39-omega-research) · [原碰撞谱](ch39-three-cover-collision-neutral-spectrum.md)

## 背景与允许的变分

设 $g=g_C\oplus G_0$，其中 $g_C$ 的 Gauss 曲率是 $K_C=2\Lambda<0$，$G_0$ 是平坦环面的常系数 Gram 矩阵。面积分别是 $2\pi u,2\pi v$。取 $F=s\,\mathrm{vol}_C+t\,\mathrm{vol}_A$，其中 $\mathrm{vol}_A$ 是背景环面面积形式，$s=M/u,\ t=n/v$，单位通量时 $n=\pm1,\ M=-3n$。记 $\kappa=8\pi G/e^2>0,\ P=4\pi^2/e^2$。令 $|F|^2=F_{\mu\nu}F^{\mu\nu}/2$。作用和场方程采用
$$
S=-\frac{1}{16\pi G}\int_X(R-2\Lambda)\,dV
       +\frac{1}{2e^2}\int_X |F|^2\,dV,\qquad
\operatorname{Ric}=\Lambda g+\kappa T,\qquad dF=d{*}F=0,
$$
$$
T_{\mu\nu}=F_{\mu\rho}F_\nu{}^\rho-\tfrac14 g_{\mu\nu}F_{\rho\sigma}F^{\rho\sigma}.
$$
两块应力系数是 $(s^2-t^2)/2$ 和 $(t^2-s^2)/2$。因此 $K_C=2\Lambda$ 和 $\kappa(s^2-t^2)=2\Lambda$ 同时解两个 Ricci 方程。亏格三的 Gauss–Bonnet 给 $K_C=-4/u$，故 $u=-2/\Lambda$。[曲率及剪切约定](ch39-three-mode-saddle-moduli.md) · [经典作用归一化](ch39-three-mode-flux-saddle-action.md)

令 $H$ 为相对于 $G_0$ 自伴随的常系数无迹端同态，写 $\mathcal H=G_0H$ 表示相应的协变对称张量。在平行的正交余标架中可取两偏振
$$
H_1=\frac{1}{\sqrt 2}\begin{pmatrix}1&0\\0&-1\end{pmatrix},\qquad
H_2=\frac{1}{\sqrt 2}\begin{pmatrix}0&1\\1&0\end{pmatrix}.
$$
常系数张量在任意平坦环面的平移格下都能下降。对实光滑 $f$ 取
$$
 g_\varepsilon=g_C\oplus G(x,\varepsilon),\qquad
 G=G_0\exp(\varepsilon fH),\qquad A_\varepsilon=A_0.
$$
这里 $A_0$ 是固定通量线丛上的背景联络。因 $\det G=\det G_0$，固定同一微分形式 $F$ 即可固定两个通量密度。切向量为 $h_{ab}=f\mathcal H_{ab}$，$h_{ij}=h_{ia}=0$，联络分量 $a=\dot A=0$。下文 $i,j$ 是底指标，$a,b$ 是环面指标。

在乘积背景上 $\operatorname{tr}_g h=f\operatorname{tr}H=0$。底指标的散度分量为零，因为乘积联络保留两个切分布且 $h$ 无底指标。环面指标的散度仅含环面导数，因平移不变也为零。对任意全局向量场 $V$，闭流形上的分部积分给 $\langle h,\mathcal L_Vg\rangle_{L^2}=-2\langle \nabla^\mu h_{\mu\nu},V^\nu\rangle_{L^2}=0$。以自然的分块 $L^2$ 作为场空间内积，规范轨道切向量可写成 $(\mathcal L_Vg,\iota_VF+d\chi)$，其中 $\chi$ 表示无穷小 $U(1)$ 规范变换。因为 $a=0$，形状切向量与整个轨道正交。任何落在轨道切空间内的这类变分都因其 $L^2$ 范数为零而消失。此论证也覆盖环面常数形变。允许变动周期格的局部线性坐标变换一般不给标记环面上的全局向量场。

## 曲率、Maxwell 变分与 Hessian

令 $B_i=G^{-1}\partial_iG/2$。除底联络外，非零的 Christoffel 符号为
$$
 \Gamma^a_{ib}=(B_i)^a{}_b,\qquad
 \Gamma^i_{ab}=-\tfrac12 g_C^{ij}\partial_jG_{ab}
$$
及下标交换，其中 $\Gamma^k_{ij}$ 仍是底联络。这里
$B_i=(\varepsilon/2)(\partial_i f)H$，$\operatorname{tr}B_i=0$。代入 Ricci 收缩给
$$
\begin{aligned}
 \operatorname{Ric}_{ij}(g_\varepsilon)&=\operatorname{Ric}_{ij}(g_C)-\operatorname{tr}(B_i B_j),&
 \operatorname{Ric}_{ia}(g_\varepsilon)&=0,\\
 \operatorname{Ric}_{ab}(g_\varepsilon)&=-\tfrac12\nabla_C^i\partial_iG_{ab}
       +\tfrac12 g_C^{ij}(\partial_iG\,G^{-1}\partial_jG)_{ab}
       =\tfrac{\varepsilon}{2}(GH)_{ab}\Delta_C f,&
 R(g_\varepsilon)&=R_C-\tfrac{\varepsilon^2}{4}\operatorname{tr}(H^2)|df|_{g_C}^2.
\end{aligned}
$$
底块中通常出现的 $-\nabla_j\operatorname{tr}B_i$ 和环面块中与 $\operatorname{tr}B_i$ 相乘的项在此都消失。环面 Ricci 的两项各有 $(\partial f)^2GH^2$ 的贡献，系数相抵。采用圆球正曲率的号规，混合 Riemann 分量线性化为
$\dot R_{iajb}=-\tfrac12(\nabla_i\nabla_j f)\mathcal H_{ab}$。
纯底 Riemann 块恒定，纯环面 Riemann 块从二阶开始。混合 Riemann 分量收缩到纵向 Ricci 时取环面迹，故一阶消失，收缩到环面 Ricci 则留下拉普拉斯。取迹反演后底方程的二阶残差 $-\operatorname{tr}(B_iB_j)$ 表明一般非恒定 $f$ 会在非线性阶反馈到底度量。

在乘积取向上，Hodge 星沿此路径始终交换 $\mathrm{vol}_C$ 和 $\mathrm{vol}_A$，即 ${*}_\varepsilon F=s\,\mathrm{vol}_A+t\,\mathrm{vol}_C$。整体反向取向只使这个等式右侧整体变号。两面积形式固定且闭合，所以 $dF=d{*}_\varepsilon F=0$ 沿整条路径成立。应力始终有 $T_{ij}=(s^2-t^2)g_{C,ij}/2,\ T_{ia}=0,\ T_{ab}=(t^2-s^2)G_{ab}/2$。在环面度量方程中，$\Lambda \dot g_{ab}+\kappa \dot T_{ab}=0$，因为背景环面是平坦的。底和混合方程的一阶项全为零，并且 $\dot R=0$。用未取迹反演的残差 $E=\operatorname{Ric}-Rg/2+\Lambda g-\kappa T$，得到
$$
 \dot E_{ij}=\dot E_{ia}=0,\qquad
 \dot E_{ab}=\tfrac12(\Delta_C f)\mathcal H_{ab},\qquad
 \delta(d{*}F)=0.
$$

对协变度量作变分时，作用的度量梯度是 $E/(16\pi G)$。在鞍点求导时，内积及体积随度量变化的各项都乘上零残差。联络梯度的导数也为零，因为整条路径都满足 Maxwell 方程。因此用四维自然 $L^2$ 识别二次型与算子时，完整 Hessian 作用为
$$
 (f\mathcal H,0)\longmapsto
 \left(\frac{\Delta_C f}{32\pi G}\mathcal H,0\right).
$$
这覆盖任意测试度量和联络的混合配对。对一般两偏振组合 $f_1\mathcal H_1+f_2\mathcal H_2$，线性性给出同样的结论。闭流形上二阶变分对称，加上该块的规范正交性，该块在分块 $L^2$ 的规范商上仍与正交补解耦。结论限于此处的经典作用、固定拓扑通量扇区和指定归一化。

体积、宇宙学项和 Maxwell 项沿形状路径恒定。精确曲率式给
$$
 S[g_\varepsilon,A_0]-S[g_0,A_0]
 =\frac{\varepsilon^2}{8\kappa e^2}
       \operatorname{tr}(H^2)\int_X|df|_{g_C}^2\,dV,\qquad
 S''(0)=\frac{1}{32\pi G}\int_X|\nabla h|^2\,dV.
$$
这区分了 $\varepsilon^2$ 的系数和 Hessian 二次变分。以 $S/P$ 和底测度 $dA_C/(2\pi)$ 表示时，$\varepsilon^2$ 的系数是
$(v/(8\kappa))\operatorname{tr}(H^2)\int_C |df|^2\,dA_C/(2\pi)$。
非恒定形变有正二次变分。常数形变是逐点保面积的平坦环面模，整条路径仍为解。若只允许平坦乘积形状变化，允许的形状变分只有常数模。若把每条环面纤维的形状（例如标记的复结构）作为外部硬条件，则连常数模在内的这些形状变分都被排除。仅把背景形状取相同以比较不同 $C_{T,q}$，并未对 Hessian 的变分空间施加该硬条件。

## 碰撞小谱及其物理范围

在曲率 $-1$ 的底度量上复核原计数。围住两分歧点的合成单值为 $1+2=0\bmod 3$，故有三条一次环提升。尾部由非零分歧单值连接为一块。椭圆侧的 $\mathbb Z/3$ 平移字符为零时有三条叶轨道，非零时只有一条。因此剪开三条短曲线后有 $c=4$ 或 $c=2$ 个带固定周长截线的核。原公开模型的局部光滑化 $xy=q$ 给出三条短测地线，曲率 $-1$ 的长度 $\ell_e(q)\to0$。

在每个核上取独立常数，并在领口 $|r|\le 1$ 线性接两端值。领口面积密度为 $\ell_e\cosh r$。若相邻核常数之差为 $d_e$，该试函数的领口能量是 $\ell_e\sinh(1)d_e^2/2$。核面积有一致正下界，故这个 $c$ 维试空间的最大 Rayleigh 商至多是 $C_1\max_e\ell_e(q)$。反向估计取核平均为零的函数。在领口半边，按固定角度对 $\partial_r(e^r |f|^2)$ 积分并使用 Young 不等式，得
$$
 \int_0^w e^r|f|^2\,dr
 \le 2e^w|f(w)|^2+4\int_0^w e^r|\partial_r f|^2\,dr .
$$
用 $\ell_e e^r/2\le\ell_e\cosh r\le\ell_e e^r$ 和核上的一致 Poincaré、边界迹估计，核平均为零的全体函数满足 $\|f\|_2^2\le C_2\int|\nabla f|^2$。极小极大原理遂给恰好 $c-1$ 个正本征值趋零，下一枚有 $1/C_2$ 的一致下界。固定 $G,e^2,\Lambda$ 时把底曲率缩放到 $2\Lambda$，本征值乘 $-2\Lambda$。再乘 $1/(32\pi G)$ 并计入两种偏振，得到平凡支的六枚和任一非平凡支的两枚，以及其余形状正谱的统一下界。可取一个共同正阈值给出两类计数。估计给出领口长度控制的上界，未标定具体 $q$ 或数值阈值。计数针对形状块，完整 Hessian 的其他块可有额外小谱。[稳定极限、领口几何与九支复算](ch39-three-cover-collision-neutral-spectrum.md)

这些模式的环面 Kaluza–Klein 动量为零。它们的两个分量在二维底的坐标变换下是标量场，作为四维欧氏度量变分则是 TT 张量。第四问还要求得到四维洛伦兹无质量螺旋度 $\pm2$ 传播子、牛顿常数的归一化和微正宇宙学常数的非循环导出。此模型输入 $G$ 和负 $\Lambda$，这里得到的是紧欧氏鞍点的谱结论，四问保持开放。[原四问](../README.md#统一问题研究图谱)

## 齐次面积变分

在固定整数 $M,n$ 下，分别匀速缩放两个因子的度量，保持 $F$ 的微分形式固定，两个通量密度随面积变化。使用 $R_C=-8/u$ 可在离开鞍点时得到
$$
 S/P=(4v+\Lambda uv)/\kappa+\tfrac12(M^2 v/u+n^2u/v).
$$
先固定 $\Lambda,\kappa,M,n$ 对 $u,v$ 求导，再代入鞍点条件。第一次导数为零，第二次导数矩阵为
$$
 D^2(S/P)=
 \begin{pmatrix}(v/u)s^2&-t^2\\-t^2&(u/v)t^2\end{pmatrix},\qquad
 \det D^2(S/P)=t^2(s^2-t^2)=2\Lambda t^2/\kappa<0.
$$
所以这两个齐次面积方向的惯性指数各一正、一负。同向缩放 $g\mapsto e^\varepsilon g$ 的面积切向量为 $(u,v)$，二次变分为 $2\Lambda uv/\kappa<0$，是一个纯共形负方向。反向缩放的切向量 $(u,-v)$ 二次变分为 $uv(s^2+3t^2)>0$。这些齐次面积方向与上述 TT 形状块的 Hessian 混合配对恒为零。若将两面积也作为外部硬条件，齐次面积方向不属于受约束变分空间。

## 复算

在本目录用 Python 3 和 SymPy 运行，实测版本为 Python 3.12.13、SymPy 1.14.0。

~~~sh
python3 -EB ch39-torus-shape-metric-hessian.py
python3 -ISB ch39-three-cover-collision-neutral-spectrum.py
shasum -a 256 ch39-torus-shape-metric-hessian.md ch39-torus-shape-metric-hessian.py
~~~

新脚本在曲率 $-4/u$ 的上半平面局部坐标中，从四维 Christoffel 和 Riemann 公式直接计算，用任意符号 $f,\partial f,\partial^2 f$ 和两个任意实偏振系数核对到所需阶。固定通量同时核对抬指标后的 Maxwell 反对称张量密度及其散度、完整 Einstein 残差的一阶项和作用密度的二阶系数。脚本从面积作用独立求导，取 $u=1,\ v=1/5,\ \kappa=1/4,\ \Lambda=-2,\ n=\pm1$ 得到有理矩阵 $\left(\begin{smallmatrix}9/5&-25\\-25&125\end{smallmatrix}\right)$，对照行列式 $-400$、共形方向 $-16/5$、反向缩放 $84/5$。原脚本复算九条根支的图。连续小谱估计和全局规范正交性由上面的书面推导给出。[符号复算脚本](ch39-torus-shape-metric-hessian.py)
