# 静态零收敛与基本群体积增长

设 $S$ 是连通、无边界的光滑 $n$ 维流形，$n\ge 2$。在 $\mathbb R_t\times S$ 上设 $g=-b^2dt^2+h$，其中 $b>0$ 光滑，$h$ 是任意光滑黎曼度量，两者均与 $t$ 无关。若 $\operatorname{Ric}_g(k,k)\ge 0$ 对所有零向量 $k$ 成立，则在 $S$ 紧致时，任意有限生成集的基本群词球满足 $\lvert B_{\pi_1(S)}(N)\rvert=O((1+N)^n)$。特别地，闭定向曲面 $C_g$ 的亏格 $g\ge 2$ 时，$C_g\times S^1$ 上无此类度量。以下是连续几何的书面推导。

## 从零收敛到光学曲率

写 $q=h/b^2$、$v=1/b$、$\bar g=-dt^2+q$，于是 $g=v^{-2}\bar g$。采用使圆球 Ricci 曲率为正的约定。令 $d=n+1$，$f=-\log v$。两个联络之差为 $C^a_{ij}=\delta^a_i f_j+\delta^a_j f_i-\bar g_{ij}f^a$，其中指标由 $\bar g$ 升降。把 $C$ 代入 Ricci 的联络差公式，导数项 $\bar\nabla_aC^a_{ij}-\bar\nabla_j C^a_{ia}$ 等于 $-(d-2)f_{ij}-\bar g_{ij}\bar\Delta f$。二次项 $C^a_{ab}C^b_{ij}-C^a_{jb}C^b_{ia}$ 等于 $(d-2)(f_i f_j-\lvert df\rvert_{\bar g}^2\bar g_{ij})$。由 $\bar\nabla^2f-df\otimes df=-v^{-1}\bar\nabla^2v$ 得

$$
\operatorname{Ric}_g=\operatorname{Ric}_{\bar g}
+(n-1)v^{-1}\bar\nabla^2v
+\left(v^{-1}\bar\Delta v-nv^{-2}\lvert dv\rvert_{\bar g}^2\right)\bar g .
$$

写 $k=\alpha\partial_t+X$。零条件是 $\alpha^2=q(X,X)$，故最后一项收缩为零。$\bar g$ 的积联络和 $v$ 的时间独立性使得 $\operatorname{Ric}_{\bar g}(k,k)=\operatorname{Ric}_q(X,X)$、$\bar\nabla^2v(k,k)=\nabla_q^2v(X,X)$。每个空间向量都可这样提升，因此零收敛等价于

$$
T=\operatorname{Ric}_q+(n-1)v^{-1}\nabla_q^2v\ \ge 0
$$

作为对称二次型。此步只用到静态度量。

## 极坐标与 Jacobi 行列式

紧致无边界的 $S$ 上，$q$ 完备且 $0<a=\min_S v\le v\le A=\max_S v$。拉回到万有覆盖 $\widetilde S$ 后仍记为 $q,v$。测地线可从底空间延拓后提升，故覆盖也完备。固定 $p\in\widetilde S$，令 $\gamma(r)=\exp_p(r\theta)$ 为初始方向 $\theta$ 的单位速径向测地线。定义切割时间 $c(\theta)=\sup\{r\ge 0:d_q(p,\gamma(r))=r\}$，允许 $+\infty$。等式成立的时间是从零起的闭区间或整个半轴，因极小线段的前缀亦极小。

当 $0<r<c(\theta)$，径向线段唯一极小。若另有极小线段到 $\gamma(r)$，沿原线补至某个极小延长点，得到带拐角的最短路。正常坐标邻域内可缩短该拐角。同向接合则由测地线初值唯一性给出原线段。$r$ 也不是共轭时间。否则有一个非零 Jacobi 场 $J$ 在 $0,r$ 为零，将它沿一条更长的极小延长段延成分段光滑的零场。第二变分的指标形式 $I$ 在固定端点的场上半正定，分部积分给 $I(J,J)=0$ 及 $I(J,V)=\langle J'(r),V(r)\rangle$。选 $V(r)=J'(r)\ne0$ 即与半正定矛盾。

令 $m=n-1$。在沿 $\gamma$ 的平行正交法向标架中，$D(r)$ 是初值 $D(0)=0$、$D'(0)=I_m$ 的 Jacobi 矩阵，满足 $D''+\mathcal R D=0$，其中 $\mathcal R(Y)=R(Y,\gamma')\gamma'$。极坐标体积密度为 $J_q=\det D>0$，因 $D$ 在切点前可逆，且在原点附近为 $rI_m+O(r^3)$。令 $j=J_q^{1/m}$、$U=D'D^{-1}$。$D^\top D'-D'^\top D$ 由 Jacobi 方程为常量且初值为零，所以 $U$ 对称。由 $U'+U^2+\mathcal R=0$ 与 $j'/j=\operatorname{tr}U/m$，

$$
\frac{j''}{j}
=-\frac{\operatorname{Ric}_q(\gamma',\gamma')}{m}
-\frac{\operatorname{tr}U^2}{m}+\frac{(\operatorname{tr}U)^2}{m^2}
\le -\frac{\operatorname{Ric}_q(\gamma',\gamma')}{m}
\le\frac{v''}{v}.
$$

最后一个 $v''$ 是 $v\circ\gamma$ 的二阶导数，由测地线方程等于 $\nabla_q^2v(\gamma',\gamma')$。因 $j(0)=0$、$j'(0)=1$，取 $W=j'v-jv'$ 得

$$
W'=vj''-jv''\le0,\qquad
W(0)=v(p),\qquad
\left(\frac{j}{v}\right)'=\frac{W}{v^2}.
$$

对每条切点前的射线积分即得

$$
0\le\frac{j(r)}{v(\gamma(r))}
\le v(p)\int_0^r\frac{ds}{v(\gamma(s))^2}
\le\frac{v(p)}{a^2}\,r.
$$

## 切点与光学球体积

对任意 $s>0$，集合 $\{\theta:c(\theta)\ge s\}$ 闭，因为它由连续的距离等式定义。因此有限切割时间的图可测，与每条径向纤维至多交于一点，按 Fubini 为零测集。映入 $T_p\widetilde S$ 的极坐标变换和随后的指数映射在有界坐标片上局部 Lipschitz，故图的像仍为零体积。Hopf–Rinow 给每个点一条极小测地线。因此球内除了 $p$ 和这张图的像，皆由 $0<r<c(\theta)$ 参数化。

该极坐标域是开集。给定 $r<c(\theta)$，先取 $r<s<c(\theta)$。到趋于 $\gamma(s)$ 的点的极小初速度，其长度趋于 $s$，各收敛子列都须趋于唯一的极小初速度 $s\theta$。在该速度的指数映射逆函数邻域中，附近射线至时刻 $s$ 的段遂仍极小。因此 $r$ 周围有一块切点前的开域。指数映射在该域单射且处处非奇异，可据此作通常的体积换元。

令 $\omega_n$ 为欧氏单位 $n$ 球体积。将 $J_q=j^m$ 对 $0<r<\min(R,c(\theta))$ 及单位方向积分，用 $v\le A$ 得

$$
\operatorname{Vol}_q B_q(p,R)
\le \omega_n\left(\frac{v(p)A}{a^2}\right)^m R^n
\le \omega_n(A/a)^{2m}R^n .
$$

若只知全域下界 $v\ge a>0$，同一积分对光学加权体积 $d\mu=v^{-m}\,d\operatorname{Vol}_q$ 仍给

$$
\mu(B_q(p,R))\le \omega_n\left(\frac{v(p)}{a^2}\right)^m R^n .
$$

因为其极坐标密度正是 $(j/v)^m$，下式中的装球论证可直接用 $\mu$。

## 从光学球体积到词增长

令 $\Gamma$ 为覆盖变换群的任意有限生成子群。取一个有限对称生成集 $F$ 并设 $L=\max_{s\in F}d_q(p,sp)$。平凡群可直接计数。覆盖变换保持 $q$ 与 $v$。取 $p$ 的一块由均匀覆叠邻域提升的开片 $V$，使得不同覆盖变换将它送入不同开片。取 $\rho>0$ 使 $B_q(p,\rho)\subset V$。因此各 $\gamma B_q(p,\rho)$ 两两不交，均有相同且为正的光学体积和加权体积。若 $\gamma=s_1\cdots s_k$、$k\le N$，逐段用等距性得 $d_q(p,\gamma p)\le kL$。这些小球都在 $B_q(p,NL+\rho)$ 内。于是

$$
|B_\Gamma(N)|\,\mu(B_q(p,\rho))
\le \mu(B_q(p,NL+\rho))
\le \omega_n\left(\frac{v(p)}{a^2}\right)^m(NL+\rho)^n .
$$

闭光滑 $S$ 有有限 CW 分解，故其基本群有限生成。对闭定向亏格 $g\ge2$ 的 $C_g$，表示中的生成元为 $a_i,b_i$，唯一关系为 $\prod_i[a_i,b_i]=1$。令所有 $b_i$ 映到单位元，$a_i$ 映到自由生成元，即满射到 $F_g$，继而到 $F_2$。$C_g\times S^1$ 或 $C_g\times\mathbb R$ 的基本群先投影到 $\pi_1(C_g)$，也有此商。两枚自由生成元各选一个原像，取这两个原像及其逆元的最大词长 $D$。$F_2$ 的词球半径 $N$ 内有 $2\cdot3^N-1$ 个元素，均有原群词长至多 $DN$ 的原像。这与三次上界矛盾。

三次指数可达到。平直三环面取常数 $b$，则 $T=0$，万有覆盖为平直三维空间。对 $\mathbb Z^3$ 的标准生成集，从三个坐标中选 $j$ 个非零坐标、选各自符号、再选和至多 $N$ 的正整数绝对值得到词球计数 $\sum_{j=0}^3\binom3j2^j\binom Nj$。该式对 $N$ 的次数恰为三。

## 未紧化方向与边界

在 $C_g\times\mathbb R_z$ 上，若存在 $L_z>0$ 使 $z\mapsto z+L_z$ 保持 $h$ 与 $b$，则连同时间坐标的恒等作用取商，得到 $C_g\times S^1$ 上同样零收敛的光滑静态度量。这包括连续平移对称，允许 $h$ 有混合分量。一般的非周期情形也有直接判据。只要 $q$ 完备且 $\sup b<\infty$，由加权球估计即排除 $C_g\times\mathbb R$。$h$ 完备且 $b$ 有此上界便足够，因为 $q\ge(\sup b)^{-2}h$，并且两度量诱导同一局部拓扑。

缺少 lapse 上界时，即使 $q$ 完备也可存在全局静态解。取 $C_g$ 上曲率为 $-1$ 的光滑度量 $k$，令

$$
q=dz^2+e^{2z}k,\qquad v=\exp\bigl(z+(1-e^{-2z})/4\bigr),\qquad
g=v^{-2}(-dt^2+q).
$$

$q$ 完备，因为有界 $q$ 球的 $z$ 坐标有界，且闭曲面上的有界 $z$ 带紧致。设 $F=e^z$。对曲面切向提升 $Y,Z$，其 Levi-Civita 联络有 $\nabla_Y\partial_z=(F'/F)Y$、$\nabla_Y Z=\nabla_Y^k Z-FF'k(Y,Z)\partial_z$。由此径向截面曲率为 $-F''/F=-1$，切向截面曲率为 $(-1-(F')^2)/F^2=-1-e^{-2z}$。$v$ 的 Hessian 在径向是 $v''$，在每个单位切向是 $v'F'/F$。混合分量为零。置 $d=v'/v=1+e^{-2z}/2$，得到

$$
T_{zz}=2(d'+d^2-1)=\tfrac12 e^{-4z},\qquad
T_{\mathrm{tan}}=-2-e^{-2z}+2d=0 .
$$

$v\to0$ 于 $z\to-\infty$，故 $b$ 无上界。此例的 $h=v^{-2}q$ 沿 $z\to+\infty$ 的定曲面点曲线长度有限。若“紧截面”允许边界，把同一度量限制在 $C_g\times[-1,1]$，曲率条件仍成立，而指数基本群依旧。这给出了有边界版本的反例。

## 有限有理复算

在实验仓根执行

```sh
python3 experiments/ch39-omega-research/replay/ch39-static-null-volume-growth.py
```

- 在平直光学坐标中选带混合项的正二次 $v$。从物理度量分量的二阶 jet 直接组成 Christoffel 符号和 Ricci 张量，以精确分数核对全部分量以及四个零方向的收缩。
- 对单位三维球面 $S^3$ 取 $v=1+\frac12\cos r$，$r$ 从北极计。$\cos r$ 是环境空间的北向高度，切向求导给 $\nabla_q^2(\cos r)=-(\cos r)q$。从北极 $p$ 的指数映射为 $\cos r\,p+\sin r\,\theta$，首个切点在对跖处 $r=\pi$。此时切点前有 $T=2q/v$，$j=\sin r$，$W=\cos r+1/2$，$W'=-\sin r$。取半角切值 $\tan(r/2)\in\{0,1/3,1/2,1,2,3\}$，各读数均为有理数。另核对切点的端点值 $j=0,W=-1/2$。
- 对非紧反例取 $e^{-z}\in\{1/4,1/2,1,2,4\}$，其曲率及归一化 Hessian 均为有理数。另逐层枚举 $F_2$ 与 $\mathbb Z^3$ 的词球到半径 $6$，半径 $6$ 时分别有 $1457$ 和 $377$ 个元素。

脚本执行以上固定有限检查。全域断言由张量恒等式、极坐标比较和装球论证推出。

## 公开结果核对

在加权几何文献中取权势 $f_{\mathrm w}=m\log v$，则 $T=\operatorname{Ric}_{f_{\mathrm w}}^1=\operatorname{Ric}_q+\nabla_q^2 f_{\mathrm w}+df_{\mathrm w}\otimes df_{\mathrm w}/(n-1)$，而 $e^{-f_{\mathrm w}}\,d\operatorname{Vol}_q=d\mu$。Wylie–Yeroshkin 的 Theorem 2.7 给出相同的加权上界，随后明述权势有下界时有限生成基本群子群的增长次数至多 $n$。Wylie 的 Theorem 1.5(1) 进一步证明，紧致 $CD(0,1)$ 空间的基本群也是某个紧致非负截面曲率流形的基本群。上文的光学化与 $W$ 比较独立推出这里需要的结论。[Wylie–Yeroshkin, arXiv:1602.08000v1](https://arxiv.org/abs/1602.08000v1) · [Wylie, arXiv:1506.03800v2](https://arxiv.org/abs/1506.03800v2)

实验仓公开基准中的五壳引力结果给出特定短弦门的有限校准和第十二壳留出，研究总图及书中 §33.9 把共同主联络导出的连续引力与非循环真空标定列为开放问题。这里给出预设静态连续度量后的拓扑限制，原四问仍开放。[固定实验总图](https://github.com/the-omega-institute/trureturing-experiments/blob/050c4d63996fcbe02d0698e049fe98142c7ce43e/experiments/ch39-omega-research/README.md) · [五壳与留出](https://github.com/the-omega-institute/trureturing-experiments/blob/050c4d63996fcbe02d0698e049fe98142c7ce43e/experiments/ch39-omega-research/replay/ch39-five-shell-split-bond.md) · [书中四问](https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)
