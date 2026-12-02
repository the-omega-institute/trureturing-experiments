# 两档体质量的纯规范两圈流在两枚实际 ζ 零点同尺度近合

在固定的两档体质量、规范中心与双钟读出下，两枚实际正非平凡零点 $n=991831665,1939980794$ 都满足 $\Delta=\max_i A_i-\min_i A_i<10^{-3}$。两者共用精确小数 $t=\log(\mu/(1\,\mathrm{TeV}))=26.9053541$，对应 $\mu/\mathrm{GeV}\in(484001624469813,484001624469814)$。三支逆耦合 $A_i=4\pi/g_i^2$ 都大于 27。流使用纯规范两圈系数和全塔热权。下表给出每枚零点各自的严格开区间，及对应联络自身的相对一圈物质势界。[区间复算][replay] · [完整输出][output]

| $n$ | 最近整数 $k$ | 首钟 $u$ 约值 | 差钟 $d$ 约值（周） | $\Delta$ 的认证区间 | $[V_{A(u)}(de)-V_{A(u)}(0)]/M_{\rm KK}^4$ 的认证区间 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 991831665 | 3269801 | 0.059908528540263095 | $+9.18359228731\times10^{-8}$ | $(6.3832,6.3863)\times10^{-5}$ | $(6.90\times10^{-17},8.95\times10^{-12})$ |
| 1939980794 | 6164177 | 0.382315372790993522 | $-9.19088329781\times10^{-8}$ | $(1.05868,1.05898)\times10^{-4}$ | $(6.91\times10^{-17},8.96\times10^{-12})$ |

## 算术输入和味背景

令 $\theta_s=\arccos(1-s/1734)$，取
$$
u=\left\{\frac{\theta_{724}-\theta_{244}}{2\pi}\gamma\right\},\qquad
v=\frac{\theta_{804}-\theta_{724}}{2\pi}>0,\qquad d=k-v\gamma.
$$
从精确二进有理数盒 $(369001755.9375,369001755.953125)$ 和 $(695636259.5,695636259.515625)$ 起步。每盒全临界带的计重端点计数是 $(n-1,n)$，临界线 Hardy $Z$ 分别为 $(-,+)$ 和 $(+,-)$。因此各盒隔离一枚实际编号的简单临界线零点。随后以严格符号二分 86 次，将最终整个高度盒传播到两个钟，并用 $|d|<9.20\times10^{-8}$ 验证最近整周。两枚有限编号由计数与异号得到，所用推导无需冻结 RH。OMEGA MATH 第十五章引用的冻结声明 `D5.S3.Zeros.GRH.riemannHypothesis` 提供全局临界线结论。这里的流、零点隔离和稳定性是公开书面推导与 Arb 区间复算。[书稿双钟][book] · [OMEGA MATH][omega] · [冻结 RH][rh]

原 $C_5$ 等变相邻步 Serre 族的稳定判据为 $u\notin\tfrac12\mathbb Z$。两盒到半整数格的距离严格大于 0.0599 和 0.1176。另在每个实际 $u$ 盒上，直接按二维 theta 级数计算原五张不变除子的归一化截面，用已证的高斯尾封闭无穷和。两枚的最小模分别约为 0.0918566173658 和 0.167529187835，程序逐个认证十个模都大于 0.05。应用原稳定判据后，各自有稳定味丛与对应的自对偶味联络 $A(u)$。[Serre 构造和稳定性][stable] · [区间复算][replay]

## 固定谱与全塔误差

使用自旋 $0011$、$M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}$、原五座味塔与在 1 TeV 给定的 $g=(0.467453,0.63811,1.0583)$。七组周期、味单态复标量的 $(6Y,\dim r_2,\dim r_3,N,m/\mathrm{GeV})$ 为
$$
(1,2,3,10,10^9),\quad (-4,1,3,9,10^9),\quad (2,1,3,9,10^9),\quad (-3,2,1,15,10^9),\quad (6,1,1,9,10^9),\quad (1,2,3,2,0),\quad (-4,1,3,1,0).
$$
取 $e=(0,0,1,-1)$ 及 $b=de$。对 $q=6Y$，零动量标量的热权为 $\exp[-e^{-2t}((m/\mu_0)^2+2(qM_{\rm KK}d/\mu_0)^2)]$，其中 $\mu_0=1\,\mathrm{TeV}$。同一表示的全塔热权乘相应的一圈和两圈规范项。采用 ad7a1ba2 的群指标、投影行和首出时间管 Taylor 步进。复标量的 $\delta b_i=NT_i/3$ 与 $\delta B_{ij}=NT_i(4C_j+2C_i(G)\delta_{ij}/3)$ 使用 $T_1=(3/5)Y^2\dim r_2\dim r_3$。本次方程只含规范项，顶汤川反馈系数取零。三个 $A_i$ 与两条差 $D_{12},D_{23}$ 直接推进，再由 $D_{13}=D_{12}+D_{23}$ 取最大绝对值。[固定场表][table] · [两圈群指标与区间步进][ode]

在所用终点，$a=(M_{\rm KK}/\mu)^2>1707$。半角色谱隙在移角后严格大于 $0.11999$，标量非零动量满足 $Q[n+qde]\ge0.99Q[n]$。热项在终点最大，每座 Dirac 塔的遗漏热权小于 $7.82\times10^{-89}$，每组周期标量的非零动量热权小于 $5.65\times10^{-734}$。在 $A_i>10$ 的已核验时间管中，包括两条差在内的各行全塔向量场误差小于 $\epsilon=10^{-80}$，零动量向量场的最大行和 Lipschitz 常数小于 $1/4$。每步的三阶时间余项在整段时间管上取界，同时在每个坐标加入 $\epsilon h e^{h/4}$ 覆盖全塔差。Arb 使用 192 位与 $h=1/512$，最后一步取到同一精确小数终点。每枚均用其独立隔离的差钟区间积分。[半角色谱隙][gap] · [区间复算][replay]

## 物理选择与选择偏差

零层 RK4 扫描用于发现外侧交点附近的尺度与角窗。两枚编号是从该窄角窗筛出的见证，带符号互反，每枚保留各自原生首钟和差钟。给定场表、低能输入与共用能标后，逐编号无需调参。样本选择依赖命中窗口，两个结果只支持存在性，首个命中、命中频率和盲预测精度均无此证据。三个逆耦合的极差认证为正。这一比较的观测量是共用尺度的有限容差。

对于同一 $A(u)$，由原费米子相对势及所加周期标量的绕行界，归一化势差落在 $0.0081858d^2$ 与 $1060d^2$ 之间。两枚的正代价都意味着零 Wilson 角是同一味联络上的较低一圈能量竞争者。若另一作用提供角选择，将见证角降至零角以下至少要抵消表中的正势差，并还需验证该角的驻点条件和完整涨落稳定性。长期统一仍需要从同一作用量推出场表、体质量、标量真空期望值以及味背景的选择。把规范热权插值用于物理两圈匹配还需确定有质量两圈阈值和重整化方案。[原费米子相对势][energy] · [两档场全角势界][table]

## 重放

使用 Python 3.12 与 python-flint 0.9.0，从本目录或公开 ZIP 的解包根目录运行。

~~~sh
python3 -B ch39-two-fixed-mass-pure-gauge-actual-zeros.py > replay-output.txt
shasum -a 256 replay-output.txt
~~~

本次 stdout 的 SHA-256 为 `031182f7fa32c9ff09c3a9e6f889addfa2aaf2ce9b39fbaadfc6025334b96735`。

[replay]: ch39-two-fixed-mass-pure-gauge-actual-zeros.py
[output]: ch39-two-fixed-mass-pure-gauge-actual-zeros-output.txt
[book]: https://github.com/the-omega-institute/trureturing-books/pull/5520
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[stable]: ch39-adjacent-serre-real-phase-separation.md
[table]: https://github.com/the-omega-institute/trureturing-experiments/blob/655776a7c37061b31e8888fd7f608d39fb069e07/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-periodic-scalars.md
[ode]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad7a1ba2c84f038e746d6d05bc6c3cb5b3c42b79/experiments/ch39-omega-research/replay/ch39-fixed-body-wilson-top-crossing.md
[gap]: ch39-small-wilson-angle-excludes-all-common-matching-windows.md
[energy]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
