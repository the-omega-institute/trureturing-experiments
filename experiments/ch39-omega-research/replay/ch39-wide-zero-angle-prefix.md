# 高度一千万以内的宽零角窗与两档质量规范流

在原壳双钟下，$0<\gamma\le10^7$、$|d|\le10^{-7}$ 周的闭角窗恰有一枚正非平凡 ζ 零点。按全临界带重数编号，它是 **7,372,546**，最近整周 $k=33{,}363$，高度 $\gamma=3765062.639462156787041\ldots$，首钟 $u\simeq0.784159755955289$，差钟 $d\simeq+5.771039903594412\times10^{-8}$ 周。该高度前缀共含 21,136,125 枚正零点（计重）。幸存者在原两档体质量模型的两个固定能标均超过 $\Delta=10^{-3}$，且整个前缀无一命中已公开的六组角盒及其负角反射。[双钟与实验场表][fields] · [六组固定场表角盒][boxes] · [复算程序][replay]

## 闭角窗的覆盖和割线余项

令 $\theta_a=\arccos(1-a/1734)$、$v=(\theta_{804}-\theta_{724})/(2\pi)>0$，以及
```math
u=\left\{\gamma\frac{\theta_{724}-\theta_{244}}{2\pi}\right\},\qquad d=k-v\gamma,\qquad h=\frac{\epsilon}{v},\quad \epsilon=10^{-7}.
```
取最近整数 $k$。于是 $|d|\le\epsilon$ 等价于 $\gamma\in[c_k-h,c_k+h]$，其中 $c_k=k/v$。对 $T=10^7$，Arb 给出 $K=\lfloor vT+\epsilon\rfloor=88{,}612$，且 $(K+\epsilon)/v<T<(K+1-\epsilon)/v$。负 $k$ 的窗在负高度，$k=0$ 的正半窗在 $(0,1)$ 内而 $N(1)=0$。其余各闭窗均完整保留，两端点都在所证范围内。

对任意 $1\le k\le K$ 和 $|\xi|\le h$，在 $s_0=\tfrac12+i(c_k+\xi)$ 周围取半径 $R=1/8$ 的复圆盘。盘内 $3/8\le\sigma=\Re s\le5/8$，并有 $|s-1|>1$、$|s|<N$，其中 $N=T+2$。将 ζ 级数对整数计数作 Euler 分部求和，先在 $\Re s>1$ 得恒等式，再由解析延拓用于圆盘。
```math
\zeta(s)=\sum_{n=1}^{N}n^{-s}+\frac{N^{1-s}}{s-1}
          -s\int_N^\infty\{x\}x^{-s-1}\,dx .
```
有限和由 $1+\int_1^N x^{-3/8}dx\le1+(8/5)N^{5/8}$ 控制。中项至多为 $N^{5/8}$。积分项至多为 $|s|N^{-\sigma}/\sigma\le(8/3)N^{5/8}$。所以盘上统一有 $|\zeta(s)|\le M=1+(8/5+1+8/3)N^{5/8}$。Cauchy 公式给 $|\zeta''(s_0)|\le 2!M/R^2=M_2$，而 $f_k(\xi)=\zeta(\tfrac12+i(c_k+\xi))$ 的实参数二阶导也有同一模长上界。

令 $L_k(\xi)=f_k(0)+(\xi/h)(f_k(h)-f_k(0))$，沿虚轴从 $0$、$h$ 的两个定点作割线。围绕 $0$ 的一阶 Taylor 积分余项在 $\xi$ 处至多为 $M_2\xi^2/2$，在 $h$ 处至多为 $M_2h^2/2$。相减给 $|f_k(\xi)-L_k(\xi)|\le M_2(\xi^2+|\xi|h)/2\le M_2h^2<0.002036$，覆盖向 $\xi=-h$ 的外插。又有 $|\xi/h|\le1$，因此只要两次定点 Arb ζ 求值能核证
```math
|f_k(0)|>|f_k(h)-f_k(0)|+M_2h^2,
```
整个闭窗的临界线 ζ 值就避开零。该测试排除 88,507 个闭窗。将这些临界线排除提升至全临界带，只需 Platt–Trudgian 已发表的有限高度验证，其范围覆盖 $0<\gamma\le3\times10^{12}$。同一临界线结论也可由《OMEGA MATH》引用的冻结经典 RH 声明提供。本文的闭窗枚举及编号是 Arb 有限证书。[有限高度定理][finite-rh] · [OMEGA MATH 的证据边界][omega] · [冻结 RH 声明][rh] · [Arb ζ 与计数][arb]

## 105 个端点计数

余下 105 窗各取严格外包的精确二进有理端点，以 $2^{-45}$ 为网格。令 $N(x)$ 为正高度全临界带零点的计重总数。104 窗的两端计数相同。$k=33{,}363$ 窗的外端点 $a,b$ 分别为 $132471364844428533315\cdot2^{-45}$ 和 $132471364845222654739\cdot2^{-45}$。它们给出 $N(a)=7{,}372{,}545$、$N(b)=7{,}372{,}546$，且 Hardy $Z(a)Z(b)<0$。计数差一和变号共同隔离一枚简单临界线零点。55 次二进有理二分保留有符号括区，并由整个高度盒确认 $5.77103990\times10^{-8}<d<5.77103991\times10^{-8}$，首钟距半整数格大于 $0.2158$ 周。故该点位于原闭角窗内，并有自己的稳定相邻步味联络。[稳定首钟判据][stable] · [复算程序][replay]

`984f0938` 的一亿高度证书使用 $|d|\le1.60\times10^{-14}$ 周，为原周期谱的一圈千分之一匹配服务。这里改为 $10^{-7}$ 周，可检验两档体质量谱的非零角见证盒。完整一亿高度宽窗可沿用同一算法。截止需扩大到 $K=886{,}120$，并以 $N=10^8+2$ 重算余项，约为 $0.00858541$。已隔离的第 61,929,922 枚在高度约 $2.7244\times10^7$ 命中纯规范外侧容差段，完整一亿宽窗的候选数和排序仍待求。[原一圈窄窗][narrow] · [两档模型外侧见证][boxes]

## 两个固定能标的全塔流

沿用固定自旋 $0011$、原五座 Dirac 味塔、$M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}$、1 TeV 中心规范耦合 $(0.467453,0.63811,1.0583)$。周期复标量场表的 $10^9\,\mathrm{GeV}$ 档在 $(6Y,\dim r_2,\dim r_3)=(1,2,3),(-4,1,3),(2,1,3),(-3,2,1),(6,1,1)$ 各取 $10,9,9,15,9$ 份。零体质量档在前两个表示各取 $2,1$ 份。取未破缺、零标量 VEV 的热权模型。纯规范两圈在 $t=\log(\mu/\mathrm{TeV})=26.9053541$。含顶的两圈规范及一圈顶流在 $t=26.90320645$，覆盖整个初值带 $y_t(1\,\mathrm{TeV})\in[0.8573,0.8659]$。[场表与模型][fields] · [含顶全塔推进][flow]

| 流 | $D_{12}=A_1-A_2$ | $D_{23}=A_2-A_3$ | $D_{13}=A_1-A_3$ | $\Delta$ |
| --- | ---: | ---: | ---: | ---: |
| 纯规范 | $(0.0768322,0.0768324)$ | $(-0.0796665,-0.0796663)$ | $(-0.0028342,-0.0028340)$ | $(0.0796663,0.0796665)$ |
| 含顶全带 | $(0.08035,0.08045)$ | $(-0.08289,-0.08271)$ | $(-0.00251,-0.00149)$ | $(0.08271,0.08289)$ |

$A_i=4\pi/g_i^2$。两次复算均有 $A_i>27$、$A_3>A_1>A_2$，故极差为 $-D_{23}$。各标量零动量权使用 $\exp[-e^{-2t}((m/\mathrm{TeV})^2+2(qM_{\rm KK}d/\mathrm{TeV})^2)]$。移角后的 Dirac 平方谱隙大于 $0.11999$，非零标量动量满足 $Q[n+qde]\ge0.99Q[n]$。两个终点均有热参数 $a=(M_{\rm KK}/\mu)^2>1707$，于是先前全时段中每座 Dirac 塔热权小于 $10^{-87}$，每标量表示的非零动量热权小于 $10^{-732}$。逐行乘绝对群系数后，区间推进以 $10^{-80}$ 封闭全塔向量场尾项。时间步长 $2^{-9}$，管内三阶导控制二阶 Taylor 余项，步内全塔偏差逐坐标加上 $10^{-80}h_{\rm step}e^{h_{\rm step}/4}$。同一高度盒经 Arb 直接换算为唯一幸存者的角输入。[半角色谱隙][gap] · [时间推进及群系数][flow] · [复算程序][replay]

在 $s=10^9|d|$ 坐标中，已公开的两套流的交点角盒依次为 $[2.02,2.16], [6.95,7.45], [89,95]$ 和 $[2.16,2.32], [6.60,7.05], [90.5,96.5]$。各自的固定能标千分之一容差子段包含于相应角盒，六盒都在本次闭角窗内。唯一幸存者有 $s\simeq57.710399$，因此前缀无一落入这些盒及子段。此结论的物理范围是这六组已认证的匹配见证与幸存者的两个指定能标。全短线角、全能标的必要条件仍待建立。[六组角盒与容差子段][boxes]

## 真空条件与有限证书

同一稳定味联络 $A=A(u)$ 的一圈势差满足 $2.72\times10^{-17}<(V_A(de)-V_A(0))/M_{\rm KK}^4<3.54\times10^{-12}$，由公开的 $0.0081858d^2$ 与 $1060d^2$ 二次界推出。固定联络时零角仍是整 Wilson 环面的唯一角势极小。去零绕行的一圈物质势在四维 Einstein 标架中，固定其余变量放开半径时，也没有联立的半径与短线角局部极小。统一问题仍需给出选择味背景和场谱的同一作用量、跨味联络的共同零角能量基线、零 VEV 的动力学、同一减除方案下含相互作用的有质量阈值和 Wilson 势，以及完整径向引力项。[固定联络的角势][fields] · [全圆半径证书][radial]

## 复算

使用 Python 3.12、python-flint 0.9.0、FLINT 3.6.0。在本目录运行首条命令复现算术与全塔流。第二条只调用 Arb，脚本可独立复制运行。更改 Python 优化模式保留所有严格检查。端点计数摘要按递增 $k$ 将 $k,a2^{45},b2^{45},N(a),N(b)$ 写成逗号分隔的 ASCII 行，逐行附 LF 并依次送入 SHA-256。本次摘要为 `5f4571f86590827ba2f4093f4b794d18904a3c2a3dd8be12c2332bcf14ae52b7`。

~~~sh
python3 -B -O ch39-wide-zero-angle-prefix.py
python3 -B ch39-wide-zero-angle-prefix.py --prefix-only
~~~

[replay]: ch39-wide-zero-angle-prefix.py
[flow]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[fields]: https://github.com/the-omega-institute/trureturing-experiments/blob/655776a7c37061b31e8888fd7f608d39fb069e07/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-periodic-scalars.md
[boxes]: https://github.com/the-omega-institute/trureturing-experiments/blob/82b467fe48d3bbadc48b69a15de44fb8e251a021/experiments/ch39-omega-research/replay/ch39-fixed-mass-split-wilson-crossings.md
[gap]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-small-wilson-angle-excludes-all-common-matching-windows.md
[stable]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-adjacent-serre-real-phase-separation.md
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[narrow]: https://github.com/the-omega-institute/trureturing-experiments/blob/984f0938dd65ae03b4d151928981f933f42bef50/experiments/ch39-omega-research/replay/ch39-periodic-scalars-hundred-million-height.md
[finite-rh]: https://doi.org/10.1112/blms.12460
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[arb]: https://flintlib.org/doc/acb_dirichlet.html#c.acb_dirichlet_zeta_nzeros
