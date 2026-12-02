# 两档体质量下六枚 Wilson 角的干涉势驻定检验

固定原五座 Dirac 味塔、自旋 \(0011\)、七行两档普通周期味单态复标量、零标量 VEV 和 \(M=M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)。六枚正 ζ 零点在各自角支的固定能标上已满足全顶带规范容差。对每枚，取首钟所选的稳定味联络 \(A=A(u)\)。令 \(e=(0,0,1,-1)\)，且 \(F_A(d)=[V_A(de)-V_A(0)]/M^4\)，\(u,d\) 均以周计。给定单位相位 \(z\)，本实验选取 \(\lambda=10^9\,\mathrm{GeV}/M=5\times10^{-8}\)，加入假设的无量纲干涉项
\[
G_{A,z}(d)=F_A(d)+\lambda\Re\bigl[z(1-e^{2\pi i d})\bigr].
\]
原书未给出该干涉项及其系数。用十九站壳首钟 \(z=e^{2\pi i u}\) 时，六枚均无法在差钟方向驻定。改用 \(z=2^{i\gamma_n}\) 时，只有第 \(8533062591\) 枚通过差钟斜率的必要区间检验。若素数相位也独立变分且势对该坐标的依赖仅来自干涉项，该枚同样无法驻定。[六枚规范容差][six] · [原角势与曲率][curvature] · [完整 Arb 复算][replay]

## 有限输入

设 \(\theta_s=\arccos(1-s/1734)\)。由同一个实际高度 \(\gamma_n\) 计算
\[
a=\frac{\theta_{724}-\theta_{244}}{2\pi},\quad
v=\frac{\theta_{804}-\theta_{724}}{2\pi},\quad
u=\{a\gamma_n\},\quad d=k-v\gamma_n,\qquad k=\operatorname{nint}(v\gamma_n).
\]
固定端点隔离证书给出 \(\gamma_n\)，十九站壳的两条弧差给出两个速率。Arb 严格包围 \(a\in(0.0655890240899239239,0.0655890240899239242)\) 和 \(v\in(0.0088612071550310858,0.0088612071550310861)\)。计算各编号的差钟时，核实整数 \(k\) 最近且唯一。各首钟与稳定壁 \(0,1/2\bmod1\) 相距均大于 \(0.005\) 周。计算导数时，\(u,d\) 是独立局部坐标。沿 \(d\) 变分固定 \(u\) 及其联络 \(A(u)\)。[两弧、低支及中支高度盒][six] · [外支高度盒][outer]

| 正零点编号 \(n\) | 最近整数 \(k\) | \(u\) 严格包围 | \(10^9 d\) 严格包围（周） |
| ---: | ---: | ---: | ---: |
| 11261467729 | 32672857 | (0.723541873657, 0.723541873660) | (2.210681617, 2.210681620) |
| 17407131733 | 49436372 | (0.735381132110, 0.735381132113) | (−2.221624332, −2.221624329) |
| 8533062591 | 25101755 | (0.493954251014, 0.493954251017) | (6.812834031, 6.812834034) |
| 9246927185 | 27092488 | (0.683222517732, 0.683222517735) | (−6.815134003, −6.815134000) |
| 1665780304 | 5336817 | (0.972137368997, 0.972137369000) | (−93.379535541, −93.379535538) |
| 2852211511 | 8877903 | (0.660822441227, 0.660822441230) | (93.415232594, 93.415232597) |

复用两份固定源码的全临界带计数盒和有号差钟包围。将窄差钟包围反解为精确二进有理高度盒，核对其在计数盒内。全带端点计数为 \((n-1,n)\)，窄盒端点的 Hardy \(Z\) 严格异号，因此窄盒包含该编号的唯一简单临界线零点。再做 24 次保留异号的二分，由同一高度盒向两钟和 \(\gamma_n\log 2\) 传播区间。有限零点证书使用计重数值计数和变号。《OMEGA MATH》引用的冻结 RH 给出全局临界线结论。[计数盒与相位重放][prime] · [《OMEGA MATH》][omega] · [冻结 RH][rh]

## 差钟驻定

设 \(z=e^{2\pi i x}\)。对 \(d\ne0\)，
\[
\partial_d G_{A,z}(d)=F_A'(d)+2\pi\lambda\sin(2\pi(x+d))
=d\left(\frac{F_A'(d)}{d}-r_x(d)\right),
\qquad
r_x(d)=-\frac{2\pi\lambda\sin(2\pi(x+d))}{d}.
\]
六枚均在 \(0<|d|<d_*=93.49\times10^{-9}\) 周内。由 \(8c908aef\) 的一致曲率界和 \(F_A'(0)=0\)，有
\[
L=4.2566196<\frac{F_A'(d)}{d}<33.888472=U .
\]
因此驻定须有 \(r_x(d)\in(L,U)\)。若 \(r_x(d)\le L\) 或 \(r_x(d)\ge U\)，真实总斜率的绝对值严格大于 \(|d|\) 乘所需斜率到 \([L,U]\) 的距离。其符号分别是 \(\operatorname{sgn}(d)\) 或 \(-\operatorname{sgn}(d)\)。下表的斜率以 \(M^4\) 归一化，变量单位为周。下界列给出符号和 \(10^{12}|\partial_d G_{A,z}|\) 的严格下界。[固定联络的曲率界][curvature] · [区间比较][replay]

| \(n\) | 原首钟要求 \(r_u(d)\) | 原首钟符号和下界 | 素数钟要求 \(r_{\gamma_n\log 2/(2\pi)}(d)\) | 素数钟符号和下界 |
| ---: | ---: | ---: | ---: | ---: |
| 11261467729 | (140.150517, 140.150520) | − / 234911.54 | (48.915141, 48.915144) | − / 33219.17 |
| 17407131733 | (−140.813601, −140.813598) | − / 322291.51 | (−58.427609, −58.427606) | − / 139260.79 |
| 8533062591 | (−1.751247, −1.751244) | + / 40930.57 | (11.995881, 11.995884) | 区间检验通过 |
| 9246927185 | (−42.098913, −42.098910) | − / 315919.14 | (−45.816752, −45.816749) | − / 341256.71 |
| 1665780304 | (−0.585979, −0.585976) | − / 452199.45 | (−2.823325, −2.823322) | − / 661121.81 |
| 2852211511 | (2.848783, 2.848786) | + / 131513.22 | (−2.331120, −2.331117) | + / 615395.03 |

固定素数相位时，第 \(8533062591\) 枚的 \(d\) 驻定仍需知道实际 \(F_A'(d)/d\) 是否等于所要求的斜率。若令 \(x\) 成为自由的素数相位坐标，保持 \(A\) 固定，则
\[
\partial_x G_{A,z}(d)=4\pi\lambda\sin(\pi d)\cos(2\pi x+\pi d).
\]
同一高度盒给第 \(8533062591\) 枚 \(10^{14}\partial_x G_{A,z}(d)\in(1.29848,1.29851)\)，故该模型中两坐标无法同时驻定。若另有相位势 \(B(x)\)，新驻定条件要求其导数恰抵消上式。[素数相位输入][prime] · [严格导数包围][replay]

## 自由相位在固定味联络上的最小角配对

保持 \(A\) 和 \(M\) 固定，把 \(x\) 视作独立自由角，沿圆周取 \(|d|\le1/2\)。干涉项是 \(2\lambda\sin(\pi d)\sin(2\pi x+\pi d)\)。对 \(d\ne0\)，在正侧取 \(x=3/4-d/2\bmod1\)，在负侧取 \(x=1/4-d/2\bmod1\)，各有唯一相位极小。消去 \(x\) 后，偶函数 \(F_A\) 给有效角势 \(H_A(t)=F_A(t)-2\lambda\sin(\pi t)\)，其中 \(t=|d|\in[0,1/2]\)。

全圆角势下界 \(F_A(t)\ge0.0081858t^2\) 给 \(H_A(t)>0\) 对 \(t\ge4\times10^{-5}\) 成立，因为 \(0.0081858(4\times10^{-5})>2\pi\lambda\)。近零有 \(H_A(0)=0\)、\(H_A'(0^+)=-2\pi\lambda<0\)。在 \(0\le t\le4\times10^{-5}\) 上沿用 \(8c908aef\) 的曲率变差估计。绕行截断 \(J=10^6\)，近壳上界随半径平方缩放，远壳上界不随半径变化。从 \(F_A''(0)>L\) 扣除两项后仍有 \(F_A''(t)>4\)。所以 \(H_A''(t)=F_A''(t)+2\lambda\pi^2\sin(\pi t)>0\)，且 \(H_A'(d_*)>0\)，因为 \(Ld_*>2\pi\lambda\)。由此 \(H_A\) 的唯一全圆最小绝对角 \(t_A\) 满足
\[
F_A'(t_A)=2\pi\lambda\cos(\pi t_A),\qquad
9.2702\times10^{-9}<\frac{2\pi\lambda\cos(\pi d_*)}{U}
<t_A<\frac{2\pi\lambda}{L}<7.3806\times10^{-8}.
\]
两枚全圆极小点为 \((x,d)=(3/4-t_A/2,t_A)\) 和 \((1/4+t_A/2,-t_A)\)（相位模一）。在 \(0<|d|\le d_*\) 内，相位的另一驻定支使干涉项取极大，沿 \(t\) 的斜率为 \(F_A'(t)+2\pi\lambda\cos(\pi t)>0\)。六个实际角的绝对值全在 \(t_A\) 的严格包围之外，因此在固定 \(A\) 且无其他相位势时，即使自由调整相位，六个实际角也都无法成为两坐标的联合驻点。第 39 章的统一仍需从共同作用推出角选择及其耦合、味背景基线、有限半径稳定与相同尺度的精确规范交汇。[全圆角下界][gap] · [绕行曲率估计][curvature] · [原一圈径向证书][radial]

## 重放

在本目录以 Python 3 和 python-flint 0.9.0 运行。程序复用固定摘要的相位和零点隔离源码。每个显示区间及离零下界均经单线程、192 位 Arb 严格比较。原曲率界可另用其纯有理重放程序核对。

~~~sh
python3 -B ch39-native-clock-interference-stationarity.py
python3 -B -O ch39-native-clock-interference-stationarity.py
python3 -B ch39-two-fixed-mass-cross-background-angle-cost.py
~~~

[replay]: ch39-native-clock-interference-stationarity.py
[prime]: https://github.com/the-omega-institute/trureturing-experiments/blob/780d5a1096efec76d6c7abdb77d83ea8dbdef8c1/experiments/ch39-omega-research/replay/ch39-two-clocks-prime-phases.md
[six]: https://github.com/the-omega-institute/trureturing-experiments/blob/6ac4813cec63e400aa874f34e0de6048975e8002/experiments/ch39-omega-research/replay/ch39-three-scale-reflected-zero-pairs.md
[outer]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[curvature]: https://github.com/the-omega-institute/trureturing-experiments/blob/8c908aef439f7319a6fc5152fc5cf7277eefc414/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-cross-background-angle-cost.md
[gap]: https://github.com/the-omega-institute/trureturing-experiments/blob/8347fe7548e0d70d70af8c174a113860206d475c/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-absolute-vacuum-gap.md
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
