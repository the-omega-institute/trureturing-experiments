# 609 路由的两处热迹力能否确定 Wilson 角

在 \(x=2\sin(\pi\cdot6.899\times10^{-9})/\lambda\)、\(y=x/2\)、\(\lambda=5\times10^{-8}\) 处，普通等重迹只需两个不同能级就能同时复现 609 路由的两处力至绝对误差 \(10^{-3}\)。代入原物质势后，替代势在原 \([6.8990,6.8995]\) 纳周闭盒上严格递增，在更宽的规范窗内选出另一个绝对角。两能级与重数在看到两处力之后选定，用于检验辨识力。[原有限迹及固定联络真空][parent] · [区间复算][replay]

## 两处力与最小状态数

令 \(N=21\cdot609=12789\)。对含重数的普通有限等重迹，写成
\[
 Z(u)=\frac1D\sum_{i=1}^{D} e^{Nu a_i},\qquad K(u)=\frac{\log Z(u)}{N},\qquad R(u)=K'(u).
\]
这里 \(N a_i\) 是取迹指数中的本征值，\(D\) 是总状态数。对照取 \(a_{\rm L}=0.2257\)、\(a_{\rm H}=0.399\)，重数分别为 \(10^{421}\)、\(1\)。令 \(\delta=a_{\rm H}-a_{\rm L}=0.1733\)。倾斜权中高态赔率为 \(q(u)=\exp(Nu\delta)/10^{421}\)，所以
\[
 R_{\rm alt}(u)=a_{\rm L}+\delta\frac{q(u)}{1+q(u)},\qquad
 R'_{\rm alt}(u)=N\delta^2\frac{q(u)}{(1+q(u))^2}.
\]
用公开正系数卷积复算原力。下表读数四舍五入，差值的严格比较由 Arb 完成。[原卷积][parent] · [复算][replay]

| 力点 | 原 \(R_{609}\) | \(R_{\rm alt}\) | 绝对差约值 |
| --- | ---: | ---: | ---: |
| \(y\) | \(0.2248746905998215835\) | \(0.2257300800998925547\) | \(0.000855389500071\) |
| \(x\) | \(0.3999544770513636219\) | \(0.399\)（亏量 \(<10^{-413}\)） | \(0.000954477051364\) |

一般等重迹中，倾斜概率 \(p_i=e^{Nx a_i}/(D Z(x))\) 的熵 \(-\sum p_i\log p_i\ge0\) 给出
\[
 \log D\ge N(xR(x)-K(x)).
\]
又 \(R'=N\,\mathrm{Var}_u(a_i)\ge0\)、\(K(0)=0\)，按 \([0,y]\) 和 \([y,x]\) 两段积分可得 \(K(x)\le yR(y)+(x-y)R(x)\)。所以 \(\log_{10} D\ge Ny(R(x)-R(y))/\log 10\)。用两次容差最坏方向相减，舍入读数给下界 \(416.7093669305\ldots\)，直接用原迹力给 \(416.7093668138\ldots\)。两种读数约定均得到
\[
 10^{416.70936}<D_{\min}\le1+10^{421},
\]
其中 \(D_{\min}\) 对匹配这两个力点的普通等重迹取最小。上界见证只有两个不同本征值。[两力维数下界][dimension] · [本次复算][replay]

## 固定联络的闭盒势导

沿原单条短线，令 \(t=|d|\) 以周计，\(u(t)=2\sin(\pi t)/\lambda\)。保留原相对物质势 \(F_A\)，把角项替换为 \(-\lambda^2 K_{\rm alt}(u(t))\)。于是
\[
 H'_{A,\rm alt}(t)=t\frac{F'_A(t)}{t}-2\pi\lambda\cos(\pi t)R_{\rm alt}(u(t)).
\]
对指定平坦壁底，或每个固定且充分靠壁的稳定 \(A\)，原曲率复算同时包围 \(F_A'(t)/t\) 与 \(F_A''(t)\) 于 \((18.212591575,18.212593635)\)。直接代入闭盒 \(10^9t\in[6.8990,6.8995]\)，得到整个盒上 \(2.9912\times10^{-10}<H'_{A,\rm alt}<3.0825\times10^{-10}\)。盒首、盒尾均严格为正，原 609 迹在这两端则异号。两处力的 \(10^{-3}\) 误差经乘 \(2\pi\lambda\cos(\pi t)\) 后可达约 \(3.14\times10^{-10}\)，而原端点势导的绝对值小于 \(7.4\times10^{-13}\)。因此与原力相差不到容差的高态饱和值已经足以改变根盒的符号。[原端点与物质界][parent] · [闭盒复算][replay]

在整个 \([6.718,6.90]\) 纳周窗，\(u(t)\) 递增且 \(q(u(t))^{-1}<10^{-391}\)。由 \(0\le R'_{\rm alt}\le N\delta^2/q\) 及
\[
 H''_{A,\rm alt}(t)=F_A''(t)-(2\pi)^2\cos^2(\pi t)R'_{\rm alt}(u(t))
 +2\pi^2\lambda\sin(\pi t)R_{\rm alt}(u(t)),
\]
得到全窗严格曲率界 \((18.21259157,18.21259364)\)，导数按以周计的角求取。有理端点检验如下。[复算][replay]

| \(10^9t\) | \(H'_{A,\rm alt}\) 的严格包围 |
| ---: | ---: |
| \(6.882575\) | \((-1.95\times10^{-14},-5.2\times10^{-15})\) |
| \(6.882577\) | \((1.70\times10^{-14},3.13\times10^{-14})\) |
| \(6.899000\) | \((2.9912\times10^{-10},2.9914\times10^{-10})\) |
| \(6.899500\) | \((3.0822\times10^{-10},3.0825\times10^{-10})\) |

故每个这样的固定 \(A\) 在宽闭窗有唯一极小绝对角，位于 \((6.882575,6.882577)\) 纳周。反射给两个有号短线极小。联络邻域沿用原 \(C^2\) 证书，首钟宽度未数值化。[靠壁极限][wall] · [区间复算][replay]

## 规范容差与额外力点

规范流仍使用原五座 Dirac 塔、自旋 \(0011\)、两档共 168 个周期复标量、零标量 VEV、\(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\) 和指定 1 TeV 规范中心。原宽角窗证书给出 \(\forall (d,y_t)\ \exists\mu\in[10^{13},10^{15}]\,\mathrm{GeV}\) 使逆耦合极差 \(\Delta<0.001\)。替代窄角盒还能用共同能标。固定 \(\log(\mu/(1\,\mathrm{TeV}))=26.65176\)，对新闭盒的每个绝对角、两个符号和全部 \(y_t(1\,\mathrm{TeV})\in[0.8573,0.8659]\)，八个闭顶盒给出 \(\Delta<0.00076\)。这个推论沿用既定阈值和规范流，替代热迹只进入角势。[原宽角流][flow] · [共同能标复算][replay]

加入零倾斜的力读数可把该对照与原迹分开。原壳的未倾斜均值 \(R_{609}(0)=1/19\)，对照的 \(R_{\rm alt}(0)\) 约为 \(0.2257\)。各自取 \(R(y)-R(0)\)，两模型之差严格位于 \((0.1722,0.1723)\)。将谱平移 \(N c\) 只会给 \(R\) 加同一个 \(c\)，所以此判据对可调能量零点不变。即使两模型在每个单点都允许 \(10^{-3}\) 的误差，两个中心差的误差带也不相交。[未倾斜均值][parent] · [复算][replay]

## 适用范围与复算

这是普通等重单参迹与短线固定联络的有限反例。它使用观察后选定的谱、指定平坦壁或满足原靠壁条件的固定联络，以及原物质势和规范流。跨联络比较、径向与混合稳定性、替代谱的物理实现及其阈值反馈，仍需原作用的额外输入。冻结 RH 定位经典非平凡零点的临界线。实际编号能否进入替代角盒仍需有限计数、隔离和相位界，或另给有效的逼近证书。这里的有限算术是路由卷积与区间判定。[OMEGA MATH][omega] · [冻结 RH][rh] · [实际编号先例][zeros] · [统一问题][book]

使用 Python 3.12 和 python-flint 0.9.0，在本目录或复算包的解压根目录运行。

~~~sh
python3 -B -O ch39-609-two-force-identifiability.py
~~~

程序以 SHA-256 固定 bf4922b2 的原迹计算入口，复用该入口的依赖校验、原物质闭盒和全塔规范余项。退出零表示两点容差、维数下界、零点平移不变判据、角盒符号与曲率，以及共同能标均通过。[复算脚本][replay] · [复算包][zip]

[parent]: https://github.com/the-omega-institute/trureturing-experiments/blob/bf4922b2fe6b0678582e2cfc31143713e67ac0ae/experiments/ch39-omega-research/replay/ch39-finite-routed-wilson-trace.md
[dimension]: https://github.com/the-omega-institute/trureturing-experiments/blob/cc828d4ad80e8e131809fbed76e86d0a2402bbb1/experiments/ch39-omega-research/replay/ch39-finite-routing-dimension-stability.md
[replay]: ch39-609-two-force-identifiability.py
[wall]: ch39-serre-integer-wall-haar-curvature.md
[flow]: ch39-c5-wall-angle-all-scale.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[zeros]: ch39-two-fixed-mass-actual-zeros.md
[book]: https://github.com/the-omega-institute/trureturing-books/blob/de8d3946cfab91e5d5daf183bd9fee05f9372d5e/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[zip]: ../ch39-omega-math-replay.zip
