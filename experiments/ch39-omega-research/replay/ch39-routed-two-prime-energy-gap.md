# 十九态有限路由的实际零点自由能差

取原差钟、未旋转的素数 \(2,3\) 和 \(H=10^{10}\)。在 \(0<\gamma\le H\) 与 \(0<|d|\le20\) 纳周内，实际 ζ 零点的两枚素数相位中，至少一枚距连续最优方向严格超过 \(0.001\) 周。对指定十九态 Gibbs 模型，这给出正的同角自由能差。取 \(\lambda=5\times10^{-8}\) 以及 \(q_2=q_3=1/2\) 时，609 复本的闭角盒 \([6.8990,6.8995]\) 纳周上，每源无量纲自由能差严格大于 \(1.1257\times10^{-21}\)。与同一固定背景上的连续全圆最小值比较也成立。零角的两臂振幅为零，所有素数相位等能。[609 复本模型及全圆证书][routed] · [本次逐盒证书][data]

## 有限高度与两种符号

令 \(\theta_j=\arccos(1-j/1734)\)、\(\delta=\theta_{804}-\theta_{724}>0\)、\(v=\delta/(2\pi)\)，差钟的近零代表是 \(d=k-v\gamma\)。记 \(\sigma=\operatorname{sgn}(d)\)、\(h=20\times 10^{-9}\)、\(a_p=\log p/\delta\)。当 \(d\ne0\)，原素数读出 \(z_p=\exp(i\gamma\log p)\) 和最优方向 \(z_*(d)=\exp[-i\pi(d+\sigma/2)]\) 的短弧距，以周为单位等于
\[
 e_p(k,d)=\operatorname{dist}\bigl(a_pk+(1/2-a_p)d+\sigma/4,\mathbb Z\bigr).
\]
在所给高度与角窗，\(0\le k\le\lfloor Hv+h\rfloor=88\,612\,071\)。两个符号分别使用中心 \(\sigma h/2\) 和半径 \(h/2\)。筛内让 \(|d|\) 到零的单侧闭盒只用于覆盖正宽区间。物理相位在 \(d=0\) 由两臂合力为零直接处理。[窄盒固定点证书及相位公式][previous]

以 \(Q=2^{64}\) 作循环模数，对各 \(a_p\) 和中心偏移 \(\sigma[(1/2-a_p)h/2+1/4]\) 先将乘 \(Q\) 的区间认证为可唯一取最近整数，再按 \(Q\) 约化。整数绕数乘字及其进位在无符号 64 位模运算中精确执行。实相位和整数中心读数的短弧差至多
\[
 \max_{p=2,3}|1/2-a_p|h/2 + \frac{k_{\max}+1}{2Q}
 \le 192322668954336979\times10^{-24}\ \text{周}.
\]
半格误差同时覆盖频率乘绕数及一次偏移。程序对误差加 \(1/1000\) 周的阈值向外取整，得到 \(18\,450\,291\,800\,763\,326\) 个字格。两项循环距离都小于等于此值的候选有负支 351 盒、正支 356 盒。以升序的整数二元组写为 ASCII 的「\(k\) 空格 \(\sigma\) 换行」，摘要为 80f51426fb6bcbc841ea651360344cc3bff2c23b824b0d3af50e908968068920。这一组整数候选恰与原 \(6.79\) 纳周窄盒的摘要相同。本证书逐一验证宽盒，覆盖新增角域。[逐盒数据][data] · [复算程序][replay]

每个候选将完整闭角区间经 \(\gamma=(k-d)/v\) 映成闭高度区间。用分母 \(2^{64}\) 向外取整，再在两端各加一个外侧刻度，保证实际闭盒严格落在两个有理端点之间。Arb 在 226 盒直接认证临界线上的 \(|\zeta|>0\)，在 169 盒认证两半区间的 \(|\zeta|>0\)。另 312 盒的两个有理端点均得到精确整数 \(N(t)\)，且两端计重数相等。后者排除整个临界带中介于两端之间的零点。前者借《OMEGA MATH》引用的冻结经典 RH，将临界线非零性推广到相同高度处的全部非平凡零点。以 Arb 核对 \(N(10^{10})=32\,130\,158\,315\)，707 盒全部排除。[OMEGA MATH][omega] · [冻结 RH][rh] · [FLINT 端点计重][count] · [逐盒数据][data]

## 任一路由的自由能差

在同一角 \(d\) 与固定物质背景 \(A\) 上比较实际相位和连续相位最优。令
\[
 s=21,\qquad x=\frac{2\sin(\pi|d|)}{\lambda},\qquad
 w=\sum_p q_p z_p\overline{z_*(d)},\qquad u=1-\Re w,\qquad \sum_p q_p=1,\quad q_p>0 .
\]
在本次有限算术范围内，只要 \(2,3\) 都有正权，\(u>u_0=\min(q_2,q_3)[1-\cos(2\pi/1000)]>0\)。因为 \(|w|\le1\)，汇的归一迹可以直接比较。

设每源 \(M\) 枚可分辨标记、每汇 \(M\) 份壳，给定一条路由的荷载 \(n_a\)。相应的实非负倾斜为 \(k_a=xn_a/M\)，总和为 \(s x\)。记 \(\omega=\exp(2\pi i/3)\) 并令
\[
 S(y)=\frac{e^{\Re y}+6\sum_{j=0}^2 e^{\Re(\omega^j y)}}{19}.
\]
三循环和只保留 Fourier 次数为三的倍数的项。各系数 \(I_{3m}(|y|)\) 有非负幂级数，故在 \(|y|\le k_a\) 的圆盘上，这一和在 \(y=k_a\) 达到最大。单独的第十九态于是给出
\[
 S(k_a)-S(k_aw)\ge \frac{e^{k_a}-e^{k_a(1-u)}}{19}.
\]
应用 \(S(k_a)\le e^{k_a}\) 与 \(-\log(1-b)\ge b\)，得到单壳对数差至少为 \((1-e^{-k_a u})/19\)。再由 \(\sum_a(1-e^{-k_a u})\ge1-e^{-s x u}\)，固定路由的实际配分最多为相位对齐配分乘 \(e^{-M(1-e^{-s x u})/19}\)。对路由按共同的非负权求和，继承同一因子。每源统计自由能使用归一 \(-\lambda^2\log Z/(sM)\)，共同的物质项相消。因此
\[
 \Delta F \ge \frac{\lambda^2}{19s}(1-e^{-s x u})
 > \frac{\lambda^2}{19s}(1-e^{-s x u_0}).
\]
这个界与 \(M\) 无关。只取均衡荷载时也成立。若直接用单十九态壳温比 \(T\)，相同的单壳推导给出 \(\lambda^2T(1-e^{-x u/T})/19\)。函数 \(a\mapsto(1-e^{-a x u})/a\) 在 \(a>0\) 递减，因此 \(1/T\le21\) 时可沿用上面较弱的统一界。正温、相同路由权、共同角和物质背景均属于输入。[路由模型][routed] · [单温角盒][temperatures]

## 有向数值与真空范围

以下闭盒的两种符号都适用。取 \(q_2=q_3=1/2\) 且无其他素数。\(x\) 在该范围随 \(|d|\) 增加，表中用角盒左端复算下界。自由能按原有限模型的 \(M_{\rm KK}^4\) 无量纲化。

| 模型与角盒 \(\lvert d\rvert\)（纳周） | \(\Delta F\) 严格下界 | \(\Delta F/\lambda^2\) 严格下界 |
| --- | --- | --- |
| 每源每汇 609 份 \([6.8990,6.8995]\) | \(1.1257\times10^{-21}\) | \(4.50299751144\times10^{-7}\) |
| 均衡 \(29/21\)，\([6.790266,6.790273]\) | \(1.1080\times10^{-21}\) | \(4.43203278665\times10^{-7}\) |
| 均衡 \(29/15\)，\([2.281899,2.281901]\) | \(3.7237\times10^{-22}\) | \(1.48949171603\times10^{-7}\) |

第一行也界定了该角盒内每个实际编号对同一模型连续全圆最小值的差，因为后者至多等于同角的连续相位最优值。条件句涵盖落进角盒的任一实际编号，本次宽窗筛排的是双相位门，角盒自身的实际编号仍需另作筛选。对 \(d\ne0\) 与任意正高度，两条原素数钟的精确对齐还受已公布的混合频率超越性排除。对固定背景的 609 模型，零角在全圆极小盒之外。两条结果合起来给出该模型对每个实际编号的全圆严格差。\(H\le10^{10}\) 的定量界随 \(|d|\) 趋零而退化。固定背景上，已知联合 Haar 等分布给出逼近非零最优角与相位的任意高编号，故全高度下确界与连续最小值相等。[全圆模型证书][routed] · [两素数精确排除与逼近][exact]

这些自由能是给定正温和有限配分下的量。对居中 Poisson 正温制备，实际编号另有谱权。双门事件在前 \(H\) 内质量为零，用零中心、宽度 \(1/2\) 的制备时，沿用同一截止高度的尾界，宽盒双门的单次命中概率严格小于 \(1.617614666\times10^{-8}\)。制备的最高质量标签需要把谱权和 Gibbs 权一起比较。统一问题仍需在同一作用中确定温比、联络、角与传播规范场，控制跨联络的绝对能量与径向、混合方向，并计算原五塔和两档 168 个周期复标量对阈值的反馈。固定首钟壁或满足原条件的邻近固定平滑 \(A\)、自旋 0011 与固定 \(M_{\rm KK}\) 仍是 609 物理比较的输入。[Poisson 质量与尾界][previous] · [章中统一问题][book]

## 复算

在公开包解包根目录或 replay 目录，用 Python 3.12、python-flint 0.9.0 和 NumPy 2.5.4 运行。程序单线程，按 192 位 Arb 重算整数阈值、各有号高度盒和表中严格下界，再比较逐盒 JSON。

~~~sh
python3 -B -O ch39-routed-two-prime-energy-gap.py --compare ch39-routed-two-prime-energy-gap.json
~~~

[replay]: ch39-routed-two-prime-energy-gap.py
[data]: ch39-routed-two-prime-energy-gap.json
[routed]: https://github.com/the-omega-institute/trureturing-experiments/blob/bf4922b2fe6b0678582e2cfc31143713e67ac0ae/experiments/ch39-omega-research/replay/ch39-finite-routed-wilson-trace.md
[previous]: https://github.com/the-omega-institute/trureturing-experiments/blob/4417f976fbdf7a9d703f9cd1518701b806f58e66/experiments/ch39-omega-research/replay/ch39-centered-poisson-gauge-windows.md
[exact]: https://github.com/the-omega-institute/trureturing-experiments/blob/76c281533f4ec7a846c6ea4cba7451985165ab1f/experiments/ch39-omega-research/replay/ch39-c3-actual-zero-prime-phase-exclusion.md
[temperatures]: https://github.com/the-omega-institute/trureturing-experiments/blob/bb1c7346640f933f10fadc6e2b84e48ad68ffb8c/experiments/ch39-omega-research/replay/ch39-berend-c3-minimum-count-temperature.md
[count]: https://python-flint.readthedocs.io/en/latest/arb.html#flint.arb.zeta_nzeros
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/23358dcfdaaf2c194b0f816c26833ccb9ee542e5/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[book]: https://github.com/the-omega-institute/trureturing-books/blob/de8d3946cfab91e5d5daf183bd9fee05f9372d5e/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
