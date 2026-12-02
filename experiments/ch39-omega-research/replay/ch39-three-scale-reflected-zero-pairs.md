# 同一有限五步格上的三组差钟异号零点

固定原相邻步对 Serre 味联络族、自旋 \(0011\)、五座 Dirac 塔、七行两档普通周期标量及 \(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)。在 \(1\,\mathrm{TeV}\) 取 \(g=(0.467453,0.63811,1.0583)\)、\(y_t\in[0.8573,0.8659]\) 和零标量 VEV。定义 \(t=\log(\mu/1\,\mathrm{TeV})\)、\(A_i=4\pi/g_i^2\)、\(\Delta=\max_i A_i-\min_i A_i\)。下表每支用一个固定能标。每枚零点在自己的光滑味联络与带符号 Wilson 角上，对整个顶输入区间均达到所列严格极差上界。[原连续模型与外支复算][outer] · [本页 Arb 复算][replay]

| 角支 | 固定 \(t\) | 正高度零点编号 \(n\) | \(k\) | 首钟 \(u\)（约） | 差钟 \(d\)（周，约） | 全顶带 \(\Delta\) 上界 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 低 | 26.62457383 | 11261467729 | 32672857 | 0.72354187365892 | \(+2.2106816189\times10^{-9}\) | 0.000788444 |
| 低 | 26.62457383 | 17407131733 | 49436372 | 0.73538113211171 | \(-2.2216243301\times10^{-9}\) | 0.000452556 |
| 中 | 26.6508 | 8533062591 | 25101755 | 0.49395425101525 | \(+6.812834032\times10^{-9}\) | 0.000360069 |
| 中 | 26.6508 | 9246927185 | 27092488 | 0.68322251773328 | \(-6.815134002\times10^{-9}\) | 0.000309079 |
| 外 | 26.90320645 | 2852211511 | 8877903 | 0.66082244122865 | \(+9.34152325955\times10^{-8}\) | 0.0001090 |
| 外 | 26.90320645 | 1665780304 | 5336817 | 0.97213736899855 | \(-9.33795355398\times10^{-8}\) | 0.0001421 |

三能标依次约为 \(3.6551525,3.7522812,4.8296327\)（单位 \(10^{14}\,\mathrm{GeV}\)）。三组的绝对差钟分别落在 \(10^9|d|\in(2.210,2.222),(6.812,6.816),(93.37,93.42)\)。每对由两个正高度的实际零点给出两侧的见证，首钟和绝对角都可逐点不同。相同的是该支的场表、能标和顶输入带。

## 零点的有限算术证书

令 \(\theta_s=\arccos(1-s/1734)\)。高度为 \(\gamma\) 时，
\[
 u=\left\{\frac{\theta_{724}-\theta_{244}}{2\pi}\gamma\right\},\qquad
 d=k-\frac{\theta_{804}-\theta_{724}}{2\pi}\gamma ,
\]
其中 \(k\) 取第二钟最近的整数。低支和中支的高度端点是下列整数各除以 \(2^{44}\)。用 192 位 Arb 核对全临界带端点计数 \(N=(n-1,n)\) 与 Hardy \(Z\) 异号。计数按重数，故以一枚简单临界线零点解释全部计数增量。再用 30 次严格异号二分确定相位盒，核验最近整数 \(k\) 和 \(u\) 到半整数格严格大于 \(0.005\)。离壁最近的中支首钟 \(u\approx0.49395425101525\)，距离约 \(0.00604574898475\)。外支使用原 32a07d22 逐点证书，其首钟距离已分别大于 \(0.0278\) 和 \(0.1608\)。[外支端点与算法][outer] · [本页 Arb 复算][replay]

| \(n\) | 左端分子 | 右端分子 |
| ---: | ---: | ---: |
| 11261467729 | 64865539072772435363584 | 64865539072772435524394 |
| 17407131733 | 98146204954838003659757 | 98146204954838003820567 |
| 8533062591 | 49834603375751943190948 | 49834603375751943595951 |
| 9246927185 | 53786812672752152966864 | 53786812672752153371867 |

《OMEGA MATH》援引的冻结声明给出 RH 的全局临界线结论。表中的编号、相位和稳定余量各由有限计数与 Arb 区间认证。场表、低能边界值和固有时热权是物理模型的指定输入。[OMEGA MATH][omega] · [冻结 RH][rh] · [连续模型][outer]

## 共用有限格边长

对每个背景，在同一 \(L^4\) 周期五步格上取 \(m=1\) 单锥重叠核及五步标量差分。六个连续输入都属于 \(U_{0.005}\)。共同取时间窗 \([0,26.90320645]\) 和热参窗 \([a(26.90320645),a(0)]\)，其中 \(a(t)=(M_{\rm KK}/(1\,\mathrm{TeV}))^2e^{-2t}\)。窗下端为正，包含三支轨道所用的全部热参。连续流沿用 32a07d22 的七行标量群系数、原五座 Dirac 塔与顶反馈。其标量非零动量层、Dirac 尾项和两圈流误差均可用最长时间的界，时间步逐步封闭 \(A_i>10\)、\(\log(y_t^2)<0\) 的管，直接推进 \(D_{12}=A_1-A_2\) 和 \(D_{23}=A_2-A_3\)。因此 \(\Delta=\max(|D_{12}|,|D_{23}|,|D_{12}+D_{23}|)\) 的估计涵盖全顶初值区间。[连续证书][outer] · [本页 Arb 复算][replay]

10a381df 的手征簇和全热迹收敛证明对 \(U_{0.005}\) 与平坦角色统一。取一个公共 \(L_*\)，同时越过手征门槛并使五个费米权和七个标量权在共同窗上的误差至多 \(10^{-17}\)。对零层向量场的 Lipschitz 界 \(1/2\) 和热权系数行和界 \(1000\)，均可沿用 10a381df 第 4 节。有限与连续轨线同初值，比较估计为
\[
 \|X_L(t)-X(t)\|_\infty
 \le 2(1000\cdot10^{-17}+2\cdot10^{-80})(e^{t/2}-1)
 <2\times10^{-8}.
\]
连续管到比较域边界有余量，故有限流也在比较域内。极差的 \(2\)-Lipschitz 性给 \(|\Delta_L-\Delta|<4\times10^{-8}\)。最大表值 \(0.000788444+4\times10^{-8}=0.000788484<0.001\)，严格余量至少 \(0.000211516\)。[有限格证明 §§1–4][grid] · [余量复算][replay]

因此对每个整数 \(L\ge L_*\)、每枚所列背景及其全部顶输入，五个表示的物理手征核各为 \((\dim S^+,\dim S^-)=(3,0)\)，按有限物质热权处方在各支固定能标上均有正逆耦合与 \(\Delta_L<0.001\)。六个背景在同样的格距和边长上分别取各自的联络与扭转。\(L_*\) 由紧性和统一收敛给出，数值仍待估计。原校准的十三项味读数证书适用于 \(|d|\le 10^{-7}\) 的连续模型角域。有限格上的相应味算子、读数与误差还需独立建立。[有限格证明][grid] · [连续味证书][flavor]

## 低支与外带的角激发能

令 \(F_A(d)=[V_A(de)-V_A(0)]/M_{\rm KK}^4\)，其中 \(e=(0,0,1,-1)\)，作角变分时固定自己的联络 \(A=A(u)\)。8c908aef 对 \(|d|\le93.49\times10^{-9}\) 统一给出 \(4.2566196<F_A''(d)<33.888472\)，并有 \(F_A(0)=F_A'(0)=0\)。令 \(F_{B}(d_o)\) 为任一稳定背景 \(B\) 在原外带 \(93.325\le10^9|d_o|\le93.49\) 的相对激发能。对低支角的上界 \(b\) 积分两次给出
\[
 0<\frac{F_A(d)}{F_B(d_o)}
 <\frac{33.888472\,b^2}{4.2566196(93.325\times10^{-9})^2}.
\]
两枚低支的 \(b\) 分别取 \(2.210682\times10^{-9}\) 和 \(2.221625\times10^{-9}\)，上式分别严格小于 \(0.004468\) 和 \(0.004512\)。每枚低支的角激发能比任意外带点低逾 \(2.9524\times10^{51}\,\mathrm{GeV}^4\)。比较绝对势时还要加入 \(V_A(0)-V_B(0)\)。低支总势较低的充要条件是该基线差小于 \(M_{\rm KK}^4[F_B(d_o)-F_A(d)]\)。[曲率与同减除比较][curvature] · [余量复算][replay]

这些实际编号使三支容差窗各有两侧见证。原一圈相对角势仍沿每枚背景的短线朝零角降能，原固定切片的全短线径向证书仍排除非零绕行物质势的有限半径极小。统一问题还需要从实际作用导出选定味背景及其共同减除下的零角基线、Wilson 与半径稳定机制、标量 VEV、有限格相互作用阈值，以及两项独立规范差同时严格为零的条件。[角势比较][curvature] · [全圆径向证书][radial] · [有限格模型边界][grid]

## 重放

在本目录或复算包的解压根目录运行。使用 Python 3.12 和 python-flint 0.9.0。本页脚本重放四枚低、中支编号的算术和流，核验共同格的解析误差预算与角能比较。外支编号和连续流由原脚本重放。有限格门槛的存在用 10a381df 的书面证明。

~~~sh
python3 -B -O ch39-three-scale-reflected-zero-pairs.py
python3 -B -O ch39-two-fixed-mass-actual-zeros.py
~~~

[replay]: ch39-three-scale-reflected-zero-pairs.py
[outer]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[grid]: https://github.com/the-omega-institute/trureturing-experiments/blob/10a381df577f5bf4e21424f83f03c234eb141a88/experiments/ch39-omega-research/replay/ch39-uniform-overlap-heat-trace-and-all-finite-gauge-chirality.md
[curvature]: https://github.com/the-omega-institute/trureturing-experiments/blob/8c908aef439f7319a6fc5152fc5cf7277eefc414/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-cross-background-angle-cost.md
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[flavor]: https://github.com/the-omega-institute/trureturing-experiments/blob/3e6d143ca1a6c16c541401e01e04f9b89e07d5f2/experiments/ch39-omega-research/replay/ch39-six-edge-algebraic-quark-observables.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
