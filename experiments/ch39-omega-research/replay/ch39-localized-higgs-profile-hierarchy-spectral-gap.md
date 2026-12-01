# 局域希格斯剖面、三代重叠与统一夸克谱隙

在原五步四环面 $G_0=I_4-J_4/5$ 上，对 $SU(3)_F$ 或 $SU(5)_F$ 的荷三自对偶活动块，**积分协变动能小不足以推广单平面波的质量比下界**。固定一个有限的物理尺度 $M=M_{\rm KK}$，可使整族充分小的光滑瞬子在全部平坦扭转下的非零夸克质量均至少 $1\,\mathrm{TeV}$。在零超荷位移处，有单位归一的光滑希格斯剖面，其内动能 Rayleigh 商趋于零，两支归一零模质量矩阵的奇异值趋于 $(0,1,1)$。局域顶角始终是同一标量逐点乘味单位算子。下文也给出固定正质量比，以及非零超荷相位的精确轻标量窗口。 [被检验的单平面波界，edcbb173c](https://github.com/the-omega-institute/trureturing-experiments/commit/edcbb173c) · [原界及复算](ch39-stable-kernel-light-higgs-yukawa-gap.md) · [小泡与零模证明](ch39-stable-nahm-quantum-metric-ckm.md)

## 1. 荷二底联络与荷一泡

令 $X=\mathbb R^4/\mathbb Z^4$，物理取向为 $dx^{1234}$，$V=\operatorname{vol}_{G_0}(X)=1/\sqrt5$。在反向 Kähler 环面上，对 $r_F=3,5$ 取 Mukai 向量 $(r_F,0,-2)$。它本原，平方为 $4r_F$，排除了 Yoshioka Remark 4.4(i) 中第三分量为 $-1$ 的线丛例外。沿固定证书的斜率室论证，在实际 Kähler 类取稳定丛的 Hermitian–Einstein 联络，并除去平坦行列式角色。得到物理荷 $\int_X\operatorname{ch}_2=2$ 的不可约 $SU(r_F)$ 自对偶底联络 $A_0$。 [Yoshioka，Remark 4.4(i)](https://arxiv.org/pdf/math/0009001v2#page=20) · [Greb–Toma，定理 6.6](https://doi.org/10.14231/ag-2017-003) · [Uhlenbeck–Yau](https://doi.org/10.1002/cpa.3160390714) · [原度量、极化与行列式](ch39-rank-five-self-dual-stable-replacement.md#2-光滑不可约-su5-的存在)

在反向取向使用 ASD 胶合。底联络的障碍算子 $2d_{A_0}^+d_{A_0}^{+*}$ 在平直度量上是无迹伴随值自对偶二形式的协变 Laplace 算子。平行二形式框把其核化为平行无迹伴随截面，不可约性令核为零。球面端取标准荷一 $SU(2)$ 瞬子，嵌入 $SU(r_F)$。圆球的正标量曲率及 $W^+=F^+=0$ 消去其障碍空间。用带标架的正则瞬子胶合在任意 $p\in X$ 得到光滑 $A_\rho$，$0<\rho\ll1$，总荷为三。在 $X\setminus\{p\}$ 的紧集上，胶合识别下 $A_\rho\to A_0$ 为 $C^\infty$。球面端是局部插入模型。秩三构造在同一标记度量与拓扑扇区内，无需额外要求三重覆盖的对称性。 [Donaldson–Kronheimer，《The Geometry of Four-Manifolds》，瞬子胶合](https://global.oup.com/academic/product/the-geometry-of-four-manifolds-9780198502692) · [固定研究的荷二加荷一构造](ch39-stable-nahm-quantum-metric-ckm.md) · [给定实验树 c93ba236](https://github.com/the-omega-institute/trureturing-experiments/tree/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research)

原共振源确定这里复用的度量、带荷表和短线相位约定。它的一圈交点使用分裂磁塔和 Wilson 味动能。本构造使用普通迹 Yang–Mills 作用的自对偶极小。短线相位在这里是外供的平坦标准模型角色。 [b4268aef 固定正文](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [同修订复算](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py) · [自对偶替代的超荷来源](ch39-rank-five-self-dual-stable-replacement.md#5-普通作用的稳定范围与超荷来源)

## 2. 整族小泡的统一正谱隙

以下范数先用 $G_0$。把自旋结构并入 $\xi\in\widehat X$，令平坦联络为 $d-2\pi i\xi$，$T_{\rho,\xi}=D^+_{A_\rho,\xi}$。在选定手征下，自对偶与平直性给

$$
T_{\rho,\xi}T_{\rho,\xi}^*=1_{S^-}\otimes L_{\rho,\xi},
\qquad L_{\rho,\xi}=\nabla_{A_\rho,\xi}^*\nabla_{A_\rho,\xi}.
$$

$A_0$ 的不可约性排除每个扭转上的平行基本截面。令 $g_0=\min_{\xi\in\widehat X}\lambda_1(L_{0,\xi})^{1/2}>0$。在周期框中改变 $\xi$ 只对 Dirac 算子加范数为 $2\pi|\Delta\xi|_{G_0^{-1}}$ 的有界 Clifford 项。孤立谱投影连续，底联络的核维数恒为二。对偶丛的谱通过共轭反转角色。紧对偶环面上的最小值因而同时覆盖基本与对偶及全部自旋结构。 [底联络的扭转与手征证明](ch39-rank-five-self-dual-stable-replacement.md#3-全扭转手征核和-nahm-的荷一界限) · [Kato，有界扰动与孤立谱](https://doi.org/10.1007/978-3-642-66282-9)

需要对 $\rho\to0$ 也一致。设 $\rho_j\to0,\ \xi_j\to\xi_\infty$，并取单位截面 $u_j$，使 $L_{\rho_j,\xi_j}$ 的 Rayleigh 商有界。Kato 不等式 $|d|u_j||\le |\nabla u_j|$ 与固定环面的 Sobolev 不等式给 $\|u_j\|_4\le C$。小球内的质量平方至多 $C^2\operatorname{vol}(B_b)^{1/2}=O(b^2)$。球外用局部 Rellich 得到强 $L^2$ 子序列和弱 $H^1$ 极限，取球半径趋零的对角子序列可保留单位质量。极限的协变导数平方积分至多为原能量下极限。该截面跨点属于 $H^1$。在测试截面中插入半径 $b$ 截断时，额外项由 $\|u\|_{L^2(B_{2b})}\|d\kappa_b\|_2=O(b^2)$ 控制。于是

$$
\liminf_{\rho\to0}\ \inf_{\xi}\lambda_1(L_{\rho,\xi})\ \ge\ g_0^2.
$$

同一论证作用于无迹伴随丛并省去扭转，排除充分小 $\rho$ 的平行无迹截面，也给出 $A_\rho$ 的不可约性。可统一取 **$G=g_0/\sqrt2$**，选 $\rho_0>0$ 使所有 $0<\rho<\rho_0$、所有 $\xi$ 的非零 Dirac 绝对谱至少为 $G$。负手征核为空，指标给 $\dim\ker T_{\rho,\xi}=3$。 [同一小泡族的紧性基础](ch39-stable-nahm-quantum-metric-ckm.md)

还可用球外连接误差判定何时达到这个下界。令 $C=C_S(1+G)$，其中 $\|u\|_4\le C_S(\|u\|_2+\|\nabla u\|_2)$。假定有 $\|u\|_2=1,\ \|\nabla_{\rho,\xi}u\|_2\le G$。先选嵌入球半径 $b$ 使 $C^2\operatorname{vol}(B_b)^{1/2}\le1/16$，再取 $0<a<b$。令 $\kappa$ 在 $B_a$ 内为零、在 $B_b$ 外为一、在环带上线性依赖 $\log(d(p,x)/a)$。其 $\|d\kappa\|_4^4=2\pi^2/\log(b/a)^3$。取 $a$ 足够小使 $C\|d\kappa\|_4\le g_0/16$。只要球外胶合规范有 $\|A_\rho-A_0\|_{\infty,X\setminus B_a}\le g_0/16$，搬运后的 $\kappa u$ 就满足 $\|\kappa u\|_2^2\ge15/16$，且底联络下的导数范数至多 $(1/\sqrt2+1/8)g_0<7g_0/8$，与底联络下界矛盾。此判据对全部 $\xi$ 共用。$g_0,C_S$ 及球外收敛速率依赖所选底联络及胶合，固定资料未给它们的数值。

取物理内度量 $R^2G_0$，$M=2\pi/R$。选定一个有限的 $M$ 满足

$$
M\ge \max\bigl(1000\ {\rm GeV},\,2\pi(1000\ {\rm GeV})/G\bigr).
$$

于是未破缺夸克塔的非零质量至少 $MG/(2\pi)\ge1000\,\mathrm{GeV}$，底联络的无量纲谱隙也满足 $Mg_0/(2\pi)\ge\sqrt2\,(1000\,\mathrm{GeV})$。尺度选定后不随泡或截断半径改变。对任一预先给定的 $M$，本文的保证以此式为充分条件。这里选用纯活动块。若加平行旁观线，必须另验其夸克扭转正谱。 [物理单位与旁观线条件](ch39-stable-kernel-light-higgs-yukawa-gap.md)

## 3. 标量截断及三代重叠

令 $0<\epsilon\le1/10$，距离使用 $G_0$。取实光滑 $0\le f_\epsilon\le1$，在 $B_\epsilon(p)$ 为零，在 $X\setminus B_{2\epsilon}(p)$ 为一，且 $|df_\epsilon|\le2/\epsilon$。可先用在 $[5/4,7/4]$ 上线性过渡的函数，与支撑在 $(-1/4,1/4)$ 的单位质量非负光滑核卷积，再以距离除以 $\epsilon$ 作参数。由 $G_0\succeq I_4/5$，注入半径至少 $1/(2\sqrt5)>2\epsilon$。四维球体积是 $\pi^2 r^4/2$，故

$$
\int_X|df_\epsilon|^2\le30\pi^2\epsilon^2,\qquad
\int_X f_\epsilon^2\ge V-8\pi^2\epsilon^4>3/8 .
$$

写 $q=6Y$，$(q_Q,q_{u^c},q_{d^c},q_H)=(1,-4,2,3)$。上下顶角分别使用同一电荷 $+3$ 剖面及其共轭。味基本和对偶的求值配对与平行自旋配对把顶角化成 Hermitian 重叠。令 $U_n(x)=e^{2\pi i n\cdot x}$，$n\in\mathbb Z^4$，$\chi$ 为外供超荷角色的实提升。取剖面 $U_nf_\epsilon/\|f_\epsilon\|_2$，搬运整数相位后，左端角色为 $\xi=s+\chi$，两右端为 $\xi\pm\delta$，其中 $\delta=3\chi-n$，$s$ 是共同自旋角色。变换 $\chi\mapsto\chi+k,\ n\mapsto n+3k$ 时，$\delta$ 固定且三空间共同搬运。设 $h_0=M|\delta|_{G_0^{-1}}$。由于 $f_\epsilon$ 为实，协变导数的实部和纯虚相位项在平方范数中正交。物理 Rayleigh 商的平方根 $m_{\rm R}$ 满足

$$
m_{\rm R}^2
= h_0^2+\frac{M^2}{4\pi^2}\frac{\int|df_\epsilon|^2}{\int f_\epsilon^2}
\le h_0^2+20M^2\epsilon^2 .
$$

$R^{-2}$ 来自物理度量，其体积因子在商中相消。把标量按物理体积归一时再乘 $R^{-2}$，它只给质量矩阵加共同因子。只要 $h_0<130\,\mathrm{GeV}$，可取 $\epsilon^2\le ((130\,\mathrm{GeV}/M)^2-|\delta|^2)/40$ 同时满足轻标量预算。 [荷算术、共轭与平面波搬运](ch39-stable-kernel-light-higgs-yukawa-gap.md#3-平面波换框给出两支重叠)

令 $K_{\rho,a}=\ker T_{\rho,a}$，$P_{\rho,a}$ 为相应正交投影。用常数模式的标量幅度作单位，剖面产生的无量纲重叠为

$$
Y_{\pm,\rho,\epsilon}
= \frac{\sqrt V}{\|f_\epsilon\|_2}\,
P_{\rho,\xi}\,f_\epsilon\big|_{K_{\rho,\xi\pm\delta}} .
$$

先研究去掉共同因子的矩阵。固定任一角色 $a$。取底核两枚正交单位零模 $\psi^a_1,\psi^a_2$，截断延拓到 $A_\rho$。固定截断半径 $b$ 后，先让 $\rho\to0$，球外连接误差在残差中趋零。截断导数乘底模的 $L^2$ 范数为 $O(b)$，因为底模光滑，且 $\|d\kappa_b\|_2=O(b)$。用 $\|(1-P_{\rho,a})v\|_2\le \|T_{\rho,a}v\|_2/G$ 投影并正交化。再令 $b\to0$ 取对角选择，得到两枚在 $L^2$ 中趋于底模的荷三零模 $\psi^a_{1,\rho},\psi^a_{2,\rho}$。可在去点胶合框中比较 $L^2$，将缩小的内球中的比较框延伸为可测等距识别即可。

取这两枚的正交补中的任一单位零模 $\eta^a_\rho$。局部椭圆估计给每个球外紧集的光滑子序列收敛。极限为 $L^2$ Dirac 解并可跨点延拓。测试误差有界于 $\|\eta\|_2\|d\kappa_b\|_2$ 乘测试截面的上确界，随 $b$ 趋零。由两枚底模的强 $L^2$ 收敛，极限与整个底核正交，故为零。每个固定球外 $\|\eta^a_\rho\|_{L^2(X\setminus B_b)}\to0$。在各端点使用这一步只用了指标的三维核、两枚底模与正交性。 [底模投影及集中模的原证明](ch39-stable-nahm-quantum-metric-ckm.md)

在 $\delta=0$ 时，共同核上的 $B=P_{\rho,\xi}f_\epsilon|_{K_{\rho,\xi}}$ 是满足 $0\preceq B\preceq I$ 的 Hermitian 算子。记

$$
e_{\rho,\epsilon}=\sum_{i=1}^2\|\psi^\xi_{i,\rho}\|_{L^2(B_{2\epsilon})}^2,
\qquad
d_{\rho,\epsilon}=\|\eta^\xi_\rho\|_{L^2(X\setminus B_\epsilon)}^2.
$$

两维底模子空间上 $I-B$ 的最大本征值至多为其压缩的迹 $\le e_{\rho,\epsilon}$。在集中模上的 Rayleigh 读数至多为 $d_{\rho,\epsilon}$，且每个底泡交叉元的模平方也至多为 $d_{\rho,\epsilon}$。按升序排列的本征值由极小极大原理满足

$$
0\le\lambda_1(B)\le d_{\rho,\epsilon},\qquad
1-e_{\rho,\epsilon}\le\lambda_2(B)\le\lambda_3(B)\le1 .
$$

固定 $\epsilon$，令 $\rho\to0$，$d_{\rho,\epsilon}\to0$，$e_{\rho,\epsilon}$ 的极限为两枚底模在球内的质量平方之和 $O(\epsilon^4)$。随后令 $\epsilon\to0$。也可逐个固定 $\epsilon_j\downarrow0$，取 $\rho_j<\min(\rho_0,1/j)$ 使泡外质量和底模误差均小于 $1/j$。归一因子在 $[1,(1-200\epsilon^4)^{-1/2}]$，因而三重叠本征值及奇异值沿该构造趋于 $(0,1,1)$。在 $\chi=0$ 取 $n=0$，同时 $m_{\rm R}\to0$。在 $3\chi=n$ 的非平凡三阶角色下，乘 $U_n$ 后也有完全相同的结论。

### 正的固定质量比

给定任意 $0<r_*<1$。在零位移选定允许的 $\epsilon_1$，取 $\rho$ 充分小使该处质量比小于 $r_*$。固定此光滑 $A_\rho$ 并使 $\epsilon$ 从 $\epsilon_1$ 向零缩小，剖面收敛到一且三维压缩趋于恒等。对任一正半径，矩阵元连续，最大奇异值严格为正。介值定理给 $\epsilon\in(0,\epsilon_1)$ 恰好实现 $r_*$，剖面保留严格为零的内球。也可固定半径，把 $f_\epsilon$ 改为 $t+(1-t)f_\epsilon$。去共同因子后的三个本征值变为 $t+(1-t)\lambda_i(B)$。若原比小于 $r_*$，取

$$
t=\frac{r_*\lambda_3-\lambda_1}{(1-\lambda_1)-r_*(1-\lambda_3)}\in(0,1)
$$

可精确得到所需比例。提高底值会降低截断的动能商。两支矩阵的左手平方为同一 $B^2$ 的常数倍，可以用同一左手本征基，故零位移没有物理 CKM 混合或 CP 破坏。简并子空间的基可自由选择。

## 4. 非零超荷位移

任取 $\chi$，令 $n$ 是 $3\chi$ 在倒格范数中的最近整波数。由平坦标量的 Fourier 谱，任意剖面都有 $m_{\rm R}\ge h_0=M\,\operatorname{dist}_{G_0^{-1}}(3\chi,\mathbb Z^4)$。任意满足 $0<h_0<130\,\mathrm{GeV}$ 的固定相位都允许上述截断。原短线 $\chi=d(dx^3-dx^4)$ 给 $h_0^2/M^2=2\,\operatorname{dist}(3d,\mathbb Z)^2$。若 $h_0>130\,\mathrm{GeV}$，无满足预算的剖面。若 $h_0=130\,\mathrm{GeV}$，Rayleigh 等号强迫在最低标量本征空间中。这里 $G_0^{-1}=I+J$ 的最短非零倒格长度为 $\sqrt2$。由于 $M\ge1000\,\mathrm{GeV}$，该轻窗中最近点唯一，边界只留下原单平面波界。上下端的位移必为 $\pm\delta$，由同一超荷背景和同一希格斯给定。 [短线角色](ch39-hypercharge-from-native-short-flavor-line.md) · [协变标量动量与最近波](ch39-stable-kernel-light-higgs-yukawa-gap.md)

在每个端点采用上一节的两枚底模与一枚集中模。固定 $\epsilon$，先令 $\rho\to0$。重叠矩阵的含集中模的行和列均趋于零，由球外质量和 $f_\epsilon|_{B_\epsilon}=0$ 直接得出。其 $2\times2$ 子块趋于底模间的截断重叠。随后令 $\epsilon\to0$，该子块趋于 $B_\pm^0=P_{0,\xi}|_{K_{0,\xi\pm\delta}}$，这里下标 $0$ 表示荷二联络。Clifford 有界扰动在底核上给

$$
\bigl\|(1-P_{0,\xi})v\bigr\|_2
\le \frac{2\pi|\delta|}{g_0}\|v\|_2
\qquad (v\in K_{0,\xi\pm\delta}) .
$$

两端底核同为二维。故两个较大的极限奇异值都在

$$
\left[\sqrt{1-\frac{h_0^2}{(Mg_0/(2\pi))^2}},\,1\right]
\ \subset\
\left[\sqrt{\frac{19831}{20000}},\,1\right]
$$

内，其下端点大于 $0.9957$，第三个趋零。固定非零位移时，$m_{\rm R}\to h_0$。位移也趋零时，在底核下界中可令较大的两值共同趋于一。整族正谱隙和两个上端点所用尺度相同。 [两端谱投影的残差估计](ch39-stable-kernel-light-higgs-yukawa-gap.md#4-两端-weyl-谱隙的界)

在非零位移处也可保持严格为零的内球并实现任一支指定的质量比 $0<r_*<\sqrt{9831}/100$。在允许的 $\epsilon_1$ 处先取 $\rho$ 足够小，使两支质量比低于目标。然后保持该光滑联络，缩半径至零的极限恢复单平面波，原界给两支质量比均至少 $\sqrt{9831}/100$。沿路径固定两端各两枚趋于底模的零模。它们在各自核中给出的 $2\times2$ 平面波子块的范数接近荷二底模重叠的范数。乘 $1-f_\epsilon$ 的误差统一由两端各自的底模在 $B_{2\epsilon_1}$ 上的 $L^2$ 范数控制。先取 $\epsilon_1$ 小，再取 $\rho$ 小，这个子块在 $0<\epsilon\le\epsilon_1$ 保持非零，故质量比连续，介值定理给出所需比例。

同一剖面也能同时给两支严格为正且接近的固定小质量比。证明中无需假定不同荷的集中模相同。给定两角色 $a,b$，取平滑单位相位 $W$ 在固定小球 $B_\ell(p)$ 内满足 $dW=2\pi i(a-b)W$，在 $B_{2\ell}$ 外为一，可将局部线性相位的实指数用截断延展。$T_{\rho,a}(W\eta_\rho^b)$ 的残差只在 $B_\ell$ 外，范数趋零。统一谱隙让 $W\eta_\rho^b$ 逼近 $K_{\rho,a}$。它仍集中在同一点，故与该端两枚强 $L^2$ 收敛的底模内积趋零。再令 $\ell\to0$，用 $\|W-1\|_\infty=O(\ell|a-b|)$，得到 $|\langle\eta_\rho^a,\eta_\rho^b\rangle|\to1$。因此在同一剖面 $t+(1-t)f_\epsilon$ 下，按同样的迭代极限，去共同因子的三个奇异值收敛到 $t$ 和 $B_\pm^0$ 的两个奇异值。取 $0<t<\sqrt{19831/20000}$，两支质量比的极限均在 $[t,t/\sqrt{19831/20000}]$，并在充分小的有限参数处严格为正。不同支的质量比由同一选择耦合，非零位移的 CKM 矩阵及 CP 相位在这里未确定。

## 5. 场的含义和 Q3 的边界

试探剖面由手工给定，在原自由协变 Laplace 算子下叠加了多个波数。零位移时自由最低态是常模或其整数规范像。对自由标量，试探 Rayleigh 商只给最低几何本征值的上界。小泡可以集中费米子零模，因为正手征 Dirac 平方含曲率项，无法由负手征的协变 Laplace 谱隙给正手征零模一致的逐点界。单平面波残差使用有界的零阶 Clifford 扰动。对于截断剖面，Leibniz 项是 $c(df_\epsilon)\psi$，涉及费米子本身加权的动能。标量积分只控制 $\int |df_\epsilon|^2$，无法给所有联络的这个乘法范数一个统一小界。固定单个光滑联络时，在零位移将截断缩到一点，重叠恢复恒等。层级来自泡尺度与截断尺度的相对选择。

在零位移，一个附加的统一零模上界足以恢复某种小动能控制。设任意单位零模满足 $\|u\|_\infty\le B_\infty$，并令 $\Phi$ 是用常模幅度归一的非负标量，$\|\Phi\|_2=\sqrt V$。记 $\bar\Phi=V^{-1}\int_X\Phi$。Poincaré 不等式及 $G_0^{-1}$ 的最短倒格长度给

$$
\|\Phi-\bar\Phi\|_2\le \frac{\sqrt V\,m_{\rm R}}{\sqrt2 M},\qquad
\bar\Phi^2\ge1-\frac{m_{\rm R}^2}{2M^2},\qquad
\|P\Phi P-\bar\Phi I\|\le B_\infty\|\Phi-\bar\Phi\|_2 .
$$

最后一项由两个单位零模间的矩阵元和 Cauchy–Schwarz 得出。固定光滑联络可取有限的 $B_\infty$，有一致椭圆估计的光滑紧族亦然。集中模排除胶合族上的统一 $B_\infty$。

固定拓扑扇区内的普通味 Yang–Mills 作用在每个光滑自对偶解上取绝对极小，Hessian 非负并允许模空间零方向。上述 Dirac 谱隙在附加的一致 $C^0$ 扰动球中有定量余量。若 $\|D_B-D_{A_\rho}\|_{L^2\to L^2}\le \kappa<G$，则 $\|D_B^-v\|_2\ge(G-\kappa)\|v\|_2$，指标继续保证恰有三枚正手征零模，反手征无核。非零 Dirac 绝对谱至少为 $G-\kappa$。若还要求这类波动之后保留 $1\,\mathrm{TeV}$，尺度满足 $M(G-\kappa)/(2\pi)\ge1000\,\mathrm{GeV}$ 即可。每枚正尺度解都光滑。球面泡贡献非零集中能量，故当 $\rho\downarrow0$ 时没有统一的曲率上界，物理长度为 $R\rho$，截断物理半径为 $R\epsilon$。这个一致的谱结论使用连接差的乘法算子范数。对固定的一对 $(\rho,\epsilon)$，Riesz 投影连续也使严格的质量比不等式在充分小的扰动下保留。实际规范波动的质量、紫外截止和格点可容许条件属于各自的动力学与尺度检验。 [普通作用与模空间](ch39-rank-five-self-dual-stable-replacement.md#5-普通作用的稳定范围与超荷来源)

若把剖面当作预设的真空方向，其 Rayleigh 商贡献正的几何二次项，重叠奇异值给所指定真空幅下的树级零模质量比。标量势若只有该正二次项及正四次项，极小值在零场。要得到非零真空与轻物理极点，还须在同一模型求出标量背景方程、Hessian、轻重混合及四维自能匹配。这里没有引入能选出截断剖面的势，也没有把几何动能换算成极点质量。Q3 中由共同动力学导出九味、CKM 和质子算符依然开放，原 §33.9 四问仍是第一性原理意义下的 $0/4$。 [几何二次项与电弱势](ch39-rank-nine-quartic-and-electroweak-test.md#正几何质量真空与二次项) · [Q3 的公开验收条件](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q3-unified-flavor-and-proton) · [原四问](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)

## 复算

在本目录运行 Python 标准库脚本。它固定五份输入的 SHA-256 并复用原平面波脚本的荷与相位检验。新增部分以有理数核对球和壳的体积系数、截断斜率和分母、物理动能界、含非零交叉元的三维压缩本征值、正质量比的截断底值和非零相位的底模奇异值界。连续联络存在性、统一谱隙及集中极限由上文解析证明给出。 [复算脚本](ch39-localized-higgs-profile-hierarchy-spectral-gap.py)

~~~sh
python3 -B ch39-localized-higgs-profile-hierarchy-spectral-gap.py
~~~

使用 Python 3.12.13 实跑退出码为 0，标准错误为空，标准输出 566 字节。输出 SHA-256 为 `988f0dafe8ad2c8f29d56a719afb25d667231902d6d5fe64a127c477079ad0d9`，脚本 SHA-256 为 `a7dce4a30bb0dc597903765b9234211152f12ce5beae1341b0faf8f03da87c38`。
