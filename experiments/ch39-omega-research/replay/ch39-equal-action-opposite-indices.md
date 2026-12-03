# 原秩五 Wilson 动能的等作用反手征驻点

固定标记环面 $T^4=\mathbb R^4/\mathbb Z^4$、度量 $G_0=I_4-J_4/5$、五步 $d_i=\partial_i\ (1\le i\le4)$、$d_5=-\sum_{i=1}^4d_i$ 及原生直线方格 $d_i/13,d_j/13,-d_i/13,-d_j/13$。作用采用原秩五扩展的 $B=17I+C^2$，其中 $C=\sum_{i<j}|D_{169}(W_{ij})|^2$，$D_{169}(W)=\sum_{k=0}^{168}W^k/169$。对任意给定的有限标记格细化，存在两条光滑联络，共享原背景的全部格边矩阵。两条联络的原味规范作用密度逐点相等，应力和两类首变分均为零，普通连续 Dirac 净指标异号。源为固定公开树 `d94ab855c99fab8971faa754b5e2d63636e21bea`。[秩五作用](https://github.com/the-omega-institute/trureturing-experiments/blob/d94ab855c99fab8971faa754b5e2d63636e21bea/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [原生路径和作用归一](https://github.com/the-omega-institute/trureturing-experiments/blob/d94ab855c99fab8971faa754b5e2d63636e21bea/experiments/ch39-omega-research/replay/ch39-native-plaquette-finite-wilson-flavor-kinetic.md)

## 通量、指标和原作用

取向为 $dx_1\wedge dx_2\wedge dx_3\wedge dx_4$。在线丛约定 $\nabla=d-2\pi i\,\mathcal A$ 中，用实整二形式 $f=d\mathcal A$ 记通量。五条线依次为 $u,v,w,u,-u$，其中 $u=e^{12}$，$v=e^{13}-e^{14}+e^{23}-e^{24}+3e^{34}$，$w=-u-v$。标准三角磁势 $\mathcal A=\sum_{i<j}f_{ij}x_i dx_j+\eta$ 中，保留原双钟 $(x,y)$ 的三条恒定平坦项 $\eta_u=xe^3+ye^4$、$\eta_v=x(e^1-3e^3)+ye^3$、$\eta_w=-\eta_u-\eta_v$。新线保留 $\eta_u+\kappa$ 和 $-\eta_u-\kappa$，$\kappa=e^3/6+e^4/3$。这里双钟坐标和环面坐标分别用在平坦项与三角磁势中。固定同一自旋结构和同一平坦 SM 背景。后文相位差与这些平坦项无关，对双钟的任意共同实提升成立。[原双钟的标记平坦项](https://github.com/the-omega-institute/trureturing-experiments/blob/d94ab855c99fab8971faa754b5e2d63636e21bea/experiments/ch39-omega-research/replay/ch39-real-zero-clock-flat-twists-three-chiral-modes.md)

令 $S=\sqrt5\star_{G_0}$，逐线置 $f'=af+bSf$。余度量为 $I+J$，体积为 $1/\sqrt5$。二形式内积矩阵是余度量的二阶子式。$S$ 的矩阵取该矩阵的带符号互补行，故为整数矩阵。$S^2=5I$，且 $Su=v$。五条新通量之和仍为零，三角磁势及平坦项之和也为零，给出行列式一的平行分裂联络。

设 $a\equiv1,\ b\equiv0\pmod{169}$。每个原生 Wilson 根的指数为 $f(d_i,d_j)\bmod169$，与源联络一致，对任意连续基点成立。原十面中三种线的非零值为 $\pm1,\pm3$ 的子集。数单位峰得到 $C=\operatorname{diag}(7,3,0,7,7)$，所以权为 $(66,26,17,66,66)$。取第三条线为其余四条的负和，Cartan 动能矩阵在这个坐标中一直为 $\operatorname{diag}(66,26,66,66)+17J_4$。直接按二阶子式与 $q(f)=f_{12}f_{34}-f_{13}f_{24}+f_{14}f_{23}$ 计算如下。

| $f$ | $u$ | $v$ | $w$ | $u$ | $-u$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| $q(f)$ | 0 | 0 | 3 | 0 | 0 |
| $\lVert f\rVert^2_{G_0}$ | 3 | 15 | 18 | 3 | 3 |
| $\langle f,Sf\rangle_{G_0}$ | 0 | 0 | 30 | 0 | 0 |

平坦四环面的 $\widehat A$ 在正次数为零，故普通连续旋量 Dirac 指标为 $\sum q(f')$，其中 $q(f)=\tfrac12\int f\wedge f$。由 $\sqrt5\,d\operatorname{vol}_{G_0}=dx_1dx_2dx_3dx_4$，交叉楔积的积分为 $\int f\wedge Sf=\lVert f\rVert^2_{G_0}$，且 $q(Sf)=5q(f)$。因此

$$
\begin{aligned}
I(a,b)&=3(a^2+5b^2)+42ab,\\
E(a,b)&=\sum_{\ell=1}^5 B_{\ell\ell}\lVert f'_\ell\rVert^2_{G_0}
=1290(a^2+5b^2)+1020ab\\
&=30\,[43(a^2+5b^2)+34ab].
\end{aligned}
$$

$1290=3\cdot66\cdot3+26\cdot15+17\cdot18$，$1020=2\cdot17\cdot30$。$E$ 是以归一 Haar 测度积分、提去曲率因子后的无量纲常密度。原作用的 $\mathcal F=i\operatorname{curv}\nabla$ 含 $2\pi$，$\tfrac12\operatorname{tr}(B\mathcal F_{\mu\nu}\mathcal F^{\mu\nu})=(2\pi)^2E$ 是相对于度量体积的点态密度，$S_F=(2\pi)^2 E/\sqrt5$。反转取向并保留同一批物理场时，$S$ 变号，改用参数 $(a,-b)$ 表示同一场，指标变号且能量不变。若在反取向下固定参数记号 $(a,b)$，两多项式分别为 $-3(a^2+5b^2)+42ab$ 和 $1290(a^2+5b^2)-1020ab$。线丛对偶令 $f'\mapsto-f'$，在同一取向下保持指数。任何共同平坦权及自旋扭转也保持该指标。

## 完整联络与固定路径的度量驻定

四维欧氏 Maxwell 应力只含自对偶与反自对偶分量的混合项。$a+bS$ 在两类分量上分别乘 $a+b\sqrt5$ 和 $a-b\sqrt5$，故 $T(f')=(a^2-5b^2)T(f)$。原来 $T(v)=-5T(u)$、$T(w)=-4T(u)$、$T(-u)=T(u)$，因此权和为 $(3\cdot66-5\cdot26-4\cdot17)T(u)=0$。固定路径、丛与联络做任意光滑度量变分时，$\delta_G W=\delta_G B=0$，指标收缩与体积的变分由该零应力给出。

任意光滑 $SU(5)$ 联络变分可以破坏平行分裂。Laurent 多项式 $p(z)$ 由 $p(W)=D_{169}(W)^\dagger D_{169}(W)$ 定义。每个原生根 $\lambda$ 上 $p'(\lambda)=0$，因非单位根是模平方的双零点，而单位峰的一阶角导数为零。矩阵微分在相同 $W$ 上逐项相同，系数为 Laurent 差商，重根用导数。于是任意 $\delta W$ 都有 $\operatorname{diag}(\delta C)=0$ 和 $\operatorname{diag}(\delta B)=0$。跨峰与零点的非对角项可以存在，且联络到 $W$ 的微分还依赖回路子段输运。这里所需的共同首变分结论是 $\operatorname{tr}(\delta B\,\mathcal F_{\mu\nu}\mathcal F^{\mu\nu})=0$，因为背景曲率平方为对角阵。余下曲率变分经闭环面分部积分，由 $d_\nabla(B\star\mathcal F)=0$ 消失，因 $B$ 和曲率在平行线分裂中为常数。每条联络在其自身丛上的完整光滑联络空间中均满足原无源场方程。平坦 SM 项的二次曲率变分也为零。若加上原讨论的欧氏 Einstein 方程，固定平坦度量在 $\Lambda=0$ 下满足该方程。

## 含环绕的全部有限链

令给定的有限细化包含于标记坐标格 $N^{-1}\mathbb Z^4/\mathbb Z^4$，取 $Q=\operatorname{lcm}(N,13)$ 和 $M=2Q^2$。对 $a=1\bmod M$、$b=0\bmod M$，每条线的通量差 $\Delta f$ 都在 $M\mathbb Z^6$。整数平移 $n$ 的三角规范过渡为 $\exp(2\pi i\sum_{i<j} f_{ij}n_i x_j)$。其余群接合项是整数周，故给出线丛。限制到格点时各差值过渡因子都是 1。

具体地，从 $p/Q$ 直行 $r/Q$，其中 $p,r\in\mathbb Z^4$，将终点写为 $q/Q+n$。以周为单位的直边相位含斜向积分和终点换框，其公式为

$$
\frac{\eta(r)}Q+\sum_{i<j}f_{ij}
 \left(\frac{(2p_i+r_i)r_j}{2Q^2}-\frac{n_i q_j}{Q}\right)\pmod{\mathbb Z}.
$$

替换 $f$ 为 $f'$ 只增加整数周，因为分母整除 $M$。因此逐边的 $SU(5)$ 矩阵在这些标记截面中相等，逆边、所有有序链与绕行链也相等。特别在标记原点，周期向量 $d\in\mathbb Z^4$ 的直 toron 相位为 $\eta(d)+\frac12\sum_{i<j} f_{ij}d_i d_j$。四个坐标周期保留原平坦扭转，第五周期的磁性半整数项也原样保留模一的值。图标记、路径、自旋及固定 SM 角色可直接沿用。此证构造的量词是每个有限细化或有限细化族各有一对见证，通量随公分母变化。

## 等能对与辨识范围

取 $c=1+2M$、$t=M$。两组参数 $(a_+,b_+)=(c+17t,-43t)$ 与 $(a_-,b_-)=(c-17t,43t)$ 都满足所需同余。$E$ 的极化交叉项中，$(1,0)$ 与 $(17,-43)$ 正交，因为 $43\cdot17+17(-43)=0$。代入得

$$
\begin{aligned}
E_+=E_-&=1290c^2+11553240t^2,\\
I_+&=3c^2-1704ct-2100t^2=3-1692M-5496M^2<0,\\
I_-&=3c^2+1704ct-2100t^2=3+1716M+1320M^2>0.
\end{aligned}
$$

原生 $N=13$ 时 $M=338$，两指标为 $-628456917$ 和 $151382091$，共同 $E=1320479594970$。原联络的 $E=1290$。同时给出原味规范场方程、固定路径度量驻定、精确总作用和全部给定格链，仍无法在这一对中辨识净手征符号。这里比较的是两个拓扑扇区的驻点。若指定源丛的拓扑类，其连续指标已由该类固定。若允许平凡通量扇区，平坦联络给原非负味规范作用取零，故这两个高作用驻点均非跨扇区全局极小。各自扇区的 Hessian 符号和稳定性仍需判定。

无权曲率平方密度的差为 $-2304ct$（同一 Haar 归一）。连续带手征迹也能区分它们。连续指标只给 $\dim\ker D^+-\dim\ker D^-$，这里没有计算完整核重数、正谱或原一圈阈值。任何只由相同有限链矩阵及共同离散输入构造的算子都相同。原微观第五链重叠算子的谱、手征模数及其同普通连续指数的对应，需要独立的核、质量、光滑性或容许性论证。这里使用的原生根中最小非零主转数为 $1/169$，已超出原三物种光滑证书的 $2^{-29}$ 条件。加入额外连续场、量子回馈、拓扑项、通量上界或驻点选择条件会改变辨识问题。

## 精确复算

在下载包解出的目录执行以下命令。脚本使用 Python 标准库，按整式与有理数核对两种取向的 Hodge、Pfaffian、方格、过滤值与导数、Maxwell 应力、两对整数例及闭合环绕。$N=2$ 的例子同时检查原生 $13$ 格与独立二分格。通用有限格的结论由上面的同余公式证明。[复算程序](ch39-equal-action-opposite-indices.py) · [精确证书](ch39-equal-action-opposite-indices.json) · [下载包](../ch39-omega-math-replay.zip)

```sh
python3 -B ch39-equal-action-opposite-indices.py | diff -u ch39-equal-action-opposite-indices.json -
```
