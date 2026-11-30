# 三重椭圆覆盖的自旋推前与横向扭曲

设 $h:C\to E$ 是复数域上的三重全纯覆盖，$C$ 光滑连通且亏格为三，$E$ 是带原点 $O$ 的椭圆曲线。任取 theta 特征 $S^2\simeq K_C$。记 $\widehat E=\operatorname{Pic}^0(E)$，$\mathcal P$ 为零截面上平凡的庞加莱线丛，并约定 $\mathcal P|_{E\times\{\xi\}}\simeq \xi$。在 $X=C\times\widehat E$ 上令 $p,q$ 为两个投影，$P_h=(h,\mathrm{id})^*\mathcal P$。对任意横向全纯秩 $r$ 丛 $B$，都成立

$$
\left(\dim H^{0,j}\bigl(X,P_h\otimes p^*S\otimes q^*B\bigr)\right)_{j=0,1,2}
=(0,3r,0).
$$

这里可把横向自旋平线并入 $B$。特别地，横向线丛的任意整数次数 $n$ 都给出 $(0,3,0)$。此前的三模证明沿横向椭圆投影，处理了平坦横向扭曲。下文沿 $C$ 投影，先求得横向参数空间上的全纯推前。[已公开的三模模型及取向](ch39-shell-three-unpaired-zero-modes.md)

## 自旋推前半稳定

$h$ 是有限平坦映射，因为目标是光滑曲线且推前的局部模无挠。$V=h_*S$ 因而是秩三向量丛。由 $\deg S=2$ 和 Riemann–Roch，

$$
\deg V=\chi(E,V)=\chi(C,S)=2+1-3=0 .
$$

若 $\deg M>0$，由伴随和次数判据有

$$
\operatorname{Hom}_E(M,V)
=\operatorname{Hom}_C(h^*M,S)
=H^0\bigl(C,S\otimes(h^*M)^{-1}\bigr)=0,
\qquad \deg\bigl(S\otimes(h^*M)^{-1}\bigr)=2-3\deg M<0 .
$$

因此 $V$ 没有正次数线子丛。有限平坦相对对偶给出

$$
V^\vee\simeq h_*(S^{-1}\otimes K_C\otimes h^*K_E^{-1})\simeq h_*S=V ,
$$

其中使用 $S^2\simeq K_C$ 和 $K_E\simeq\mathcal O_E$。负次数线商的对偶会在 $V^\vee$ 中给出正次数线子丛，故也被排除。若有正次数秩二子层，可先饱和，次数只会增加。饱和子丛的商是次数为负的线丛，矛盾。秩三的真子层次数至多为零，因为其商的长度非负。故 $V$ 半稳定。

椭圆上次数零的稳定丛只能是线丛。设这样的稳定丛 $W$ 有秩 $m>1$。任取度零线丛 $A$，若有非零 $A\to W$，其像的饱和会给出次数至少为零的线子丛，违反稳定性。固定 $a\in E$，对任一点 $b$，$H^0(E,W(a-b))=0$，所以 $H^0(E,W(a))\to W(a)|_b$ 单射。另一方面 $\chi(E,W(a))=m$，故 $h^0(E,W(a))\ge m$。因此每个求值映射都是同构，全局求值便平凡化了 $W(a)$，与 $\deg W(a)=m$ 矛盾。将此应用于 $V$ 的 Jordan–Hölder 滤过，三个稳定因子 $A_i$ 都是度零线丛，因而各自有平坦酉代表。

## Fourier–Mukai 推前与横向 Dolbeault 核

令 $p_E,q_E$ 为 $E\times\widehat E$ 的投影。对任一度零线丛 $A$，设 $N=\mathcal P\otimes p_E^*A$。取一点 $a\in E$，沿除子 $\{a\}\times\widehat E$ 扭一次。每条 $E$ 纤维上的 $N(a)$ 次数为一，有 $h^0=1$、$h^1=0$。由扭除子短正合列和上同调基变换，$Rq_{E*}N$ 由两个线丛之间的求值映射表示，源在次数零、靶在次数一。

在参数 $\xi$ 处，$N(a)_\xi$ 的生成截面恰有一个简单零点 $z(\xi)$，由 $\mathcal O_E(z(\xi)-a)\simeq A\otimes\xi$ 决定。椭圆的 Abel 同构说明 $\xi\mapsto z(\xi)$ 是平移后的同构。零除子是这个映射的图，它与固定截面 $\{a\}\times\widehat E$ 横截于 $\xi=A^{-1}$。因此求值映射在该点恰有一个简单零点，作为层态射单射，余核为长度一的摩天楼层。故

$$
\Phi(A):=Rq_{E*}(\mathcal P\otimes p_E^*A)
\simeq\mathbb C_{A^{-1}}[-1].
$$

在参数 $A^{-1}$ 上，平凡线的纤维上同调在次数零和一各有一维。它来自上述两项复形在该点的导出纤维，和次数零的直接像层为零相容。

对 Jordan–Hölder 滤过使用长正合列，每添一个 $A_i$，次数一的直接像便多一个长度一的商。得到 $\Phi(V)\simeq T[-1]$，其中 $T$ 是长度三的零维层，支撑点是 $A_i^{-1}$，各点长度按因子重数相加。重合的因子一般可能产生非平凡扩张。

令 $H=h\times\mathrm{id}_{\widehat E}$。有限映射 $H$ 的高阶直接像消失，且 $H_*p^*S=p_E^*V$。两次投影公式于是给出

$$
Rq_*(P_h\otimes p^*S\otimes q^*B)
\simeq \Phi(V)\otimes B
\simeq (T\otimes B)[-1].
$$

在每个支撑点附近 $B$ 局部自由，故 $T\otimes B$ 的长度为 $3r$。零维层只有零阶全局上同调，其全局截面复维数等于总长度。Leray 和 Dolbeault 同构给出所述三个维数。

在固定的乘积复结构上，可选任意 Kähler 度量，包括非乘积度量。以其诱导的自旋联络和扭曲丛的 Hermitian Chern 联络，Dirac 算子为 $\sqrt2(\bar\partial+\bar\partial^*)$。Hodge 定理把完整核识别为上述上同调。以复取向记偶次为正手征，核维数为 $(0,3r)$。以已公开三模模型的反向物理取向记号，维数为 $(3r,0)$。[原模型的手征约定](ch39-shell-three-unpaired-zero-modes.md#沿横向椭圆计算所有上同调)

## 显式三循环盖的三个支撑点

取 $E:y^2=x^3-x+1$，$Q=(0,1)$，$P=(1/4,7/8)$，以及 $f=y-1+x/2$。代入切线 $y=1-x/2$ 后，$x^3-x+1-(1-x/2)^2=x^2(x-1/4)$。在这两个交点处，$y+(1-x/2)$ 是单位，且 $x-x(P)$ 或 $x-x(Q)$ 是局部参数，故 $\operatorname{ord}_P(f)=1$、$\operatorname{ord}_Q(f)=2$。在 $O$ 处，$x,y$ 分别有二、三阶极点，故 $\operatorname{div}(f)=P+2Q-3O$。

令 $C$ 为 $t^3=f$ 的归一化。$P$ 的赋值保证方程在函数域上不可约。$P,Q$ 全分歧，$O$ 上方不分歧。在 $O$ 取局部参数 $u$，则 $(ut)^3=u^3f$ 是单位方程，上方三个点均有 $\operatorname{ord}(t)=-1$。在两个全分歧点 $P',Q'$，$\operatorname{ord}(t)$ 分别为 $1,2$。拉回 $E$ 的无零点全纯一形式，在 $P',Q'$ 各有二阶零点，因此 $S=\mathcal O_C(P'+Q')$ 是 theta 特征，Riemann–Hurwitz 给出 $g(C)=3$。

令生成元作用于函数为 $t\mapsto\zeta t$。字符 $\zeta^j$ 的有理截面写成 $a\,t^j$，$a\in\mathbb C(E)$。在 $P',Q'$ 上各允一次极点，在 $O$ 的三个原像上要求全纯。因此基曲线的三个端点条件依次是 $3\operatorname{ord}_P(a)+j\ge-1$、$3\operatorname{ord}_Q(a)+2j\ge-1$ 和 $\operatorname{ord}_O(a)-j\ge0$。其余点上 $t$ 为单位。对 $j$ 逐一取整，得到 $V$ 的三个字符线丛。

| $j$ | $P,Q,O$ 处允许的 $\operatorname{ord}(a)$ 下界 | 字符线丛 |
| --- | --- | --- |
| $0$ | $(0,0,0)$ | $\mathcal O_E$ |
| $1$ | $(0,-1,1)$ | $\mathcal O_E(Q-O)$ |
| $2$ | $(-1,-1,2)$ | $\mathcal O_E(P+Q-2O)\simeq\mathcal O_E(O-Q)$ |

最后一个同构由 $\operatorname{div}(f)$ 给出。令 $L_Q=\mathcal O_E(Q-O)$。按本篇的庞加莱归一化，三个字符按顺序支持在 $\mathcal O_E,L_Q^{-1},L_Q$。用切线斜率 $-1/2$ 得到 $2Q=(1/4,-7/8)=-P$。Nagell–Lutz 定理要求短整系数 Weierstrass 方程的有限有理挠点具有整数坐标。若 $Q$ 挠，则有限点 $2Q$ 也挠，与其 $x$ 坐标 $1/4$ 矛盾。故三点互异，各自支撑一个长度一的直和分量。横向丛 $B$ 的扭曲在支撑点 $\xi$ 贡献 $T|_\xi\otimes B|_\xi$，其中 $\dim T|_\xi=1$。因此三个字符在 $H^1$ 中各贡献 $r$ 维。

## 一般二分歧点循环盖

设 $P\ne Q$，用 $M^3\simeq\mathcal O_E(P+2Q)$ 和该除子的截面构造正规化三循环盖，仍取 $S=\mathcal O_C(P'+Q')$。在 $M$ 的局部标架下，$j$ 次幂的有理系数是 $M^{-j}$ 的有理截面。分歧端点的修正除子分别为 $\lfloor(j+1)/3\rfloor P$ 和 $\lfloor(2j+1)/3\rfloor Q$。于是

$$
V\simeq\mathcal O_E\oplus L\oplus L^{-1},
\qquad L=M^{-1}(Q),\qquad
L^{-1}=M(-Q)\simeq M^{-2}(P+Q),\qquad L^{3}\simeq\mathcal O_E(Q-P).
$$

因 $P\ne Q$，Abel 同构给出 $L\ne\mathcal O_E$。两个互逆点重合当且仅当 $L$ 为非平凡二挠线丛，此时 $T$ 在原点的长度为一，在 $L$ 的长度为二。这里长度二来自两个字符的摩天楼层直和。对固定 $P,Q$，这种重合要求 $\mathcal O_E(Q-P)$ 为非平凡二挠，且恰选到 $L=\mathcal O_E(Q-P)$ 的立方根。反过来，在该条件下取 $M=\mathcal O_E(Q)\otimes L^{-1}$ 即可实现。其他选择给三个不同点。

## 横向规范丛、场方程与参数

若给定的横向规范丛经物质表示得到全纯关联丛 $B_R$，算子在 $X$ 上耦合 $P_h\otimes q^*B_R$，再按自旋结构张量 $p^*S$ 与横向自旋平线。上述计数读取 $r=\operatorname{rk}_{\mathbb C}B_R$。对次数 $n$ 的横向线 $A_n$，若物质对这个横向因子带整数荷 $k$，则取 $B_R=A_n^{\otimes k}$，横向通量为 $kn$，共同的 $P_h$ 固定。若单位荷直接耦合张量线 $P_h\otimes q^*A_n$，其实曲率为 $F_h+q^*F_{A_n}$。独立的 Maxwell 线若只通过引力耦合，物质扭曲仍只读取 $P_h$ 与自旋。这两种曲率在 Einstein–Maxwell 方程中给出的应力不同。乘积度量下的同场约束和独立场的面积条件见已公开模型。在加入一个横向通量量子的同一条线丛上，取剪切 Kähler 度量已有负 $\Lambda$ 的显式解。[同一联络的负宇宙常数解](ch39-three-mode-kaehler-gravity-obstruction.md)[已公开的 Einstein–Maxwell 分析](ch39-three-mode-einstein-maxwell.md)

三个点是 $Rq_*$ 在全纯参数空间 $\widehat E$ 上的支撑。Dirac 核由 $X$ 上的光滑调和旋量给出，非零光滑截面必在某个开集非零。按上述假设，五个表示的完整核计入色与弱分量后仍读取 $3(6,2,3,3,1)$。这个计算预设了共同几何线、全纯覆盖、扭曲方式和表示，物理三代的动力学选择与第 39 章原四问仍开放。[五个表示与纵向联络的已公开计算](ch39-shell-three-mode-sm-gauge-restriction.md) · [五表示的普通自旋指标约束](ch39-sm-five-index-image.md) · [原四问](../README.md#统一问题研究图谱)

## 有限复算

在本目录运行以下命令。脚本只用 Python 标准库的精确有理算术，核对切线交点多项式、三个字符各自的端点赋值界、$P=-2Q$ 和三个对偶支撑的有理坐标。任意 $S$、任意横向 $B$ 的结论由上面的书面证明给出。[复算脚本](ch39-three-cover-spin-fourier-support.py)

~~~sh
python3 -B ch39-three-cover-spin-fourier-support.py
~~~
