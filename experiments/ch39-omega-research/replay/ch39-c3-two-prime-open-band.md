# 两枚素数的正温三循环势无法在开放达标带选中实际零点

在原十九点壳两臂 $C_3$ Gibbs 模型中，固定正温和至少两枚互异、未旋转、带正权的素数。每个正 ζ 零点在非零 Wilson 角都有严格的同背景相位松弛能差。若原规范流在该点的同一能标对整个紧顶输入带有严格余量，则有正自然下密度的更晚实际编号在同一能标达标，且节省超过该能差的一半。因此开放达标带的全局最低自由能无法选中任何这样的实际编号。这个结论覆盖全部符合前提的编号。此前的六枚条件降能是单素数的有限比较。[原全温配分势][c3] · [原六枚比较][six]

## 同角相位最优与精确算术障碍

设 $P$ 为有限组互异素数，$w_p>0$，$\lambda=\sum_{p\in P}w_p$，$\tau=T\lambda^2>0$。以周为角单位，令 $\omega=e^{2\pi i/3}$ 并记

$$
C(d)=1-e^{2\pi i d},\qquad W=C(d)\sum_{p\in P}w_p z_p,\qquad a=\lambda|C(d)|,
$$

$$
Z(W)=\frac{7e^{-\Re W/\tau}+6e^{-\Re(\omega W)/\tau}+6e^{-\Re(\bar\omega W)/\tau}}{19}.
$$

三种重数来自一个不动点和六个三循环。固定 $k=|W|/\tau>0$，令 $\psi=\arg(-W)$。把 $e^{k\cos\psi}$ 写成两个指数幂级数的乘积后，每个正频率的 Fourier 系数都严格为正。三项加权合并在 $3\mid n$ 时乘 $19$，其余乘 $1$。各项在 $\psi=0$ 同时取最大值，频率一的严格正系数使这个方向唯一。在该方向，分子 $7e^k+12e^{-k/2}$ 的导数 $7e^k-6e^{-k/2}$ 在 $k\ge0$ 严格为正。三角不等式给 $|W|\le a$，等号要求全部正权相位相同。因此对 $d\ne0\bmod1$，联合最大值及其唯一相位向量为

$$
Z_*=\frac{7e^{a/\tau}+12e^{-a/(2\tau)}}{19},\qquad
z_p=z_*(d)=-\frac{\overline{C(d)}}{|C(d)|}\quad(p\in P).
$$

在 $d=0$ 时 $Z=Z_*=1$。

沿用原壳弧 $\theta_s=\arccos(1-s/1734)$，$\alpha=\theta_{724}-\theta_{244}$，$\beta=\theta_{724}-\theta_{804}$。对任意实 $\gamma>0$，取 $u=\alpha\gamma/(2\pi)\bmod1$、$d=\beta\gamma/(2\pi)\bmod1$、$z_p=e^{i\gamma\log p}$。假定非零角上两枚互异素数 $p,q$ 同时达到 $z_*$。由 $z_*^2=-e^{-2\pi i d}$，存在奇整数 $r_p,r_q$ 使

$$
\gamma(\beta+2\log p)=\pi r_p,\qquad
\gamma(\beta+2\log q)=\pi r_q.
$$

消去 $\gamma$ 得 $(r_q-r_p)\beta+\log R=0$，其中 $R=p^{2r_q}q^{-2r_p}$ 是正有理数。两个奇整数均非零，故唯一分解给出 $R\ne1$。由于 $e^{i\beta}$ 是代数数，等式将给出 $R^i=(e^{i\beta})^{r_p-r_q}$ 为代数数。Gelfond–Schneider 定理断言 $R^i=\exp(i\log R)$ 超越，矛盾。这一步对任意正高度成立，使用原弧的代数相位和未旋转的素数钟。它也是公开联合 Haar 证明中非零字符判据的一个实例。[原双钟与有限素数的频率证书][haar]

## 固定能标的降能开盒

固定径向尺度 $M>0$ 与模型常数。设 $B(u,d,M)$ 是相位无关的连续基线，写

$$
E(u,d,\mathbf z;M)=B(u,d,M)+M^4\bigl(F_{A(u)}(d;M)-\tau\log Z(W)\bigr).
$$

原相对绕行势 $F_{A(u)}$ 在稳定首钟区域连续。比较同一个 $u,d,M$ 时，$B$ 和 $F_{A(u)}$ 精确相消。令 $E_*(u,d;M)$ 为联合相位松弛能量，则每枚非零角实际编号 $n$ 的差为

$$
\delta_n=E(u_n,d_n,\mathbf z_n;M)-E_*(u_n,d_n;M)
       =M^4\tau\log [Z_*(d_n)/Z(W_n)]>0.
$$

这里先固定 $u,d$ 求能差。寻找后继时允许 $u,d$ 在各自开邻域变化。[稳定联络与全热迹连续性][six]

在某个固定规范能标 $\mu_n$ 上，若原相位无关的流满足 $\sup_{y\in Y}\Delta(u_n,d_n,M;\mu_n,y)<\varepsilon$，且三支逆耦合在整个紧顶输入带 $Y$ 上严格为正，则联合连续性和 $Y$ 的紧性给出同一 $\mu_n$ 上的共同开邻域。也可直接指定 $(u,d)$ 的开放验收集。验收若涉及相位，须要求松弛点本身属于验收集的内部。能量连续性在松弛点 $(u_n,d_n,(z_*(d_n))_{p\in P})$ 的一个开邻域内给出 $E<E_n-\delta_n/2$。取包含在这两个邻域内的非空开盒 $Q_n$，同时保留稳定性、非零角与全部验收条件。

按正零点高度升序及解析重数编号。冻结经典 RH 把所有非平凡零点放在临界线，固定频率 Landau 公式把每个非平凡字符的和控制为 $O_{\rm freq}(H)$，而 $N(H)\sim H\log H/(2\pi)$。公开的频率证书排除零频，Weyl 判据因而给出双钟与有限素数钟的乘积 Haar 极限。$Q_n$ 的边界为零测，命中的计重自然密度等于其正 Haar 体积。删除 $n'\le n$ 的有限前缀后，所有合格且节省超过 $\delta_n/2$ 的后继编号仍有至少该值的自然下密度。首次命中编号和盒宽的数值仍未知。[《OMEGA MATH》][omega] · [冻结经典 RH][rh] · [Landau 与联合 Haar][haar]

若整段开带避开 $d=0$，非零角条件自动成立。对第 39 章原五塔、自旋 $0011$、两档 168 复标量、固定 $M=2\times10^{16}\,\mathrm{GeV}$ 的原规范处方，在 $|d|\le1.874\times10^{-9}$ 周、$10^{13}\le\mu/\mathrm{GeV}\le10^{15}$ 和整个 $Y=[0.8573,0.8659]$ 上已有全尺度证书 $\Delta>0.00118$。因此 $d=0$ 在 $\Delta<0.001$ 的验收带中已被排除。更换规范处方后须重新检验零角。精确交点、固定角等式及仅有闭边界的验收集需要独立的命中论证。[原全尺度低角排除][zero-angle]

## 下确界与径向试探

固定 $M$，令非空开集 $D$ 为相位无关的合格 $(u,d)$ 区域。对每个 $\epsilon>0$，若 $m=\inf_D E_*$ 有限，先选 $D$ 内能量小于 $m+\epsilon/2$ 的松弛点，再用连续性和实际序列稠密性在其合格开邻域得到实际能量小于 $m+\epsilon$ 的编号。反向不等式由相位松弛给出。若 $m=-\infty$，用任意低的有限阈值作同一步即可。故合格实际状态与连续相位松弛的能量下确界相同。闭包边界也可包含在连续优化域内，条件是近下确界的点可由合格内点连续逼近。合格实际角全为非零时，该实际下确界无取得者。

若逐编号在半径上优化且初始编号的径向最小值在某个合格 $M$ 达到，只要每个开盒后继也可用同一 $M$ 作合格径向试探，其优化能量就比初始最小值低逾 $\delta_n/2$。此条件使用同一个 $M$ 上的基线相消。逐编号只有径向下确界时，一个充分条件是存在合格试探 $M$，初始编号在 $M$ 的能量距自身下确界小于 $\delta_n(M)/2$。

## 一个有全临界带计数的双素数例

取 $p=2,3$ 各有权 $\lambda/2$，$M=2\times10^{16}\,\mathrm{GeV}$，$\lambda=10^9/M=5\times10^{-8}$，$T=29/21$。在第 $8{,}533{,}062{,}591$ 枚正零点，固定二进有理端点的全临界带计数分别是 $8{,}533{,}062{,}590$ 和 $8{,}533{,}062{,}591$，Hardy $Z$ 异号为 $(-1,+1)$。脚本用 24 次保号二分收紧高度区间，再把同一高度盒传给 $u,d,z_2,z_3$。所用端点和原规范流上界来自同一固定见证。本脚本重算计数和能差。[固定计数与全顶带流证书][fixed]

| 读数 | 严格包围 |
| --- | --- |
| $u$ | $(0.49395425101523,\ 0.49395425101526)$ |
| $10^9d$ | $(6.8128340246,\ 6.8128340371)$ |
| 实际 $Z$ | $(1.050150069556,\ 1.050150070309)$ |
| 松弛 $Z_*$ | $(1.148076711980,\ 1.148076712997)$ |
| 同角节省 $\delta_n/(10^{48}\,\mathrm{GeV}^4)$ | $(49.24754583,\ 49.24754674)$ |

原规范流在 $\log(\mu_n/(1\,\mathrm{TeV}))=26.6508$ 对整个 $Y$ 有 $\Delta<0.000360069$ 及正逆耦合。沿用其相位无关的阈值时，有正下密度的更晚实际编号在该能标仍低于 $0.001$ 容差，能量节省逾 $2.462377291\times10^{49}\,\mathrm{GeV}^4$。[固定尺度的全顶认证][fixed]

解包后在复算目录用 Python 3.12.13、python-flint 0.9.0 与单线程 192 位 Arb，运行下列两条命令。两次均退出 0，标准错误为空，标准输出相同。源码 SHA-256 为 fa20430d132d194d71b43d258c58f8d6582934adcc5e521b5f58c7c122989b7e，标准输出 SHA-256 为 5828e626d39bdf348fff12f625a2db0bb6bb181814449b7c3c3feb37007a264d。[Arb 源码][replay] · [下载包](../ch39-omega-math-replay.zip)

    python3 -B ch39-c3-two-prime-open-band.py
    python3 -B -O ch39-c3-two-prime-open-band.py

单素数的精确命中、离散有界编号前缀的最小者和相位依赖基线的联合最优仍需各自的论证。这里沿用共同壳作用及相位无关规范阈值作为模型输入。同一物理作用产生它们及温比、稳定半径、跨联络真空基线，以及同能标的两项严格规范等式，仍属统一问题。[模型及原全温适用范围][c3]

[replay]: ch39-c3-two-prime-open-band.py
[c3]: https://github.com/the-omega-institute/trureturing-experiments/blob/6d4814e869b7395011ccaca60be50df60b40b1fb/experiments/ch39-omega-research/replay/ch39-berend-c3-all-temperature.md
[six]: https://github.com/the-omega-institute/trureturing-experiments/blob/81b5726a5daad81d04571d9bf41670249ab810b2/experiments/ch39-omega-research/replay/ch39-nineteen-shell-gibbs-mirrors.md
[haar]: https://github.com/the-omega-institute/trureturing-experiments/blob/780d5a1096efec76d6c7abdb77d83ea8dbdef8c1/experiments/ch39-omega-research/replay/ch39-two-clocks-prime-phases.md
[fixed]: https://github.com/the-omega-institute/trureturing-experiments/blob/6ac4813cec63e400aa874f34e0de6048975e8002/experiments/ch39-omega-research/replay/ch39-three-scale-reflected-zero-pairs.md
[zero-angle]: https://github.com/the-omega-institute/trureturing-experiments/blob/c837646511f50ffa8ce4a56e71502d0f372b0c4a/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-all-scale-low-angle.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
