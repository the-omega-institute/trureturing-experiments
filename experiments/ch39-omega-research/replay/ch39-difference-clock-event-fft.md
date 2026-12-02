# 在差钟事件格点上发现并认证四枚实际零点

对原相邻步双钟，在两段差钟事件窗中用分块 Riemann–Siegel FFT 筛候选，再用 Arb 独立认证四枚单零点的全局编号及双钟。四枚的首钟都在相邻步 Serre 族的光滑稳定域。该程序的输入只有壳几何、筛选目标和四个高度种子，计算无需规范两圈积分。[双钟原构造][book] · [稳定域][stable] · [程序][replay] · [认证输出][certificate]

写 θ_D = arccos(1 − D/1734)，a = (θ₇₂₄ − θ₂₄₄)/(2π)，b = (θ₈₀₄ − θ₂₄₄)/(2π)，v = b − a。原钟 x = aγ mod 1，y = bγ mod 1，均取 [0,1) 代表。事件高度为 tₖ = k/v，附近的有号差钟取 d = k − vγ，单位为周。下表小数为近似值。认证输出把 x、y 和 d 各夹在相邻的 10⁻¹⁸ 网格点之间，并给出 x 与 y 的整数提升。每行都有 ⌊bγ⌋ − ⌊aγ⌋ = k，因此在这四个窗口内，所列代表满足 d = x − y。

| 筛选档 | 事件 k | 计重编号 n | 高度 γ | 原首钟 x | 原次钟 y | 有号差钟 d |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 纯规范 | 3269801 | 991831665 | 369001755.9451173214339918 | 0.059908528540263095 | 0.059908436704340222 | +9.18359228731×10⁻⁸ |
| 纯规范 | 6164177 | 1939980794 | 695636259.50221535010957864 | 0.382315372790993522 | 0.382315464699826500 | −9.19088329781×10⁻⁸ |
| 含顶 | 5336817 | 1665780304 | 602267490.94450792419074513 | 0.972137368998545103 | 0.972137462378080643 | −9.33795355398×10⁻⁸ |
| 含顶 | 8877903 | 2852211511 | 1001884150.17014259946751592 | 0.660822441228651523 | 0.660822347813418928 | +9.34152325954×10⁻⁸ |

$$9.18\times10^{-8}<|d|<9.20\times10^{-8}$$
是本次两个纯规范筛选样本的算术包围，两个含顶样本满足
$$9.33\times10^{-8}<|d|<9.35\times10^{-8}.$$
原八份周期弱双态固定体质量的公开纯规范角盒在 $5.0684$ 至 $5.0691$ 乘 $10^{-12}$ 周，原含顶角盒在 $5.168$ 至 $5.184$ 乘 $10^{-12}$ 周。两套角盒与本次算术带互斥。本次结果给出可代入相应新模型的有限输入。是否达到规范近交汇，需要在同一实际双钟处应用相应场表和能标的全塔证书。把近交汇提升为由作用选择的真空还需要完整相对作用及其允许变分。原固定交点的一圈费米子相对势是这项动力学比较的既有输入。[原八双态纯规范][gauge] · [原八双态含顶][top] · [固定交点费米子相对势][fermion]

## 分块筛选

纯规范扫描 $3\,000\,000\le k\le6\,499\,999$，以 $9.187\times10^{-8}$ 为 $|d|$ 目标，半宽 $1.5\times10^{-9}$。含顶扫描 $5\,000\,000\le k\le12\,999\,999$，三个目标为 $2.23545286\times10^{-9}$、$6.82515237\times10^{-9}$ 和 $9.34127332\times10^{-8}$，半宽均为 $6\times10^{-10}$。本次选定的两枚含顶样本来自第三个目标。公开复算分别输出了 6 和 14 个浮点候选。筛选允许漏报和误报，候选顺序只反映扫描顺序。[纯规范扫描输出][gauge-out] · [含顶扫描输出][top-out]

在一个 8192 点的块中，令 $m$ 为中点事件编号，$j=k-m$。Riemann–Siegel 主和中的每个复指数以模一频率 $f_n=\log(n)/(2\pi v)\bmod1$ 写成 $\exp(-2\pi i m f_n)\exp(-2\pi i j f_n)$。把 $f_n$ 舍入到最近的 $1/16384$ 格点，将偏移的指数展开为 12 项 Taylor 多项式。公共截断内，同一频格的系数先求和，每一阶各用一次 FFT 求全部整数 $j$。对数加权的主和以相同方式求出。跨过块内截断的少数项直接相加。最后结合 Riemann–Siegel 首修正项与主和的导数作一步 Newton 预测，筛选 $d\simeq v Z(t_k)/Z'(t_k)$。这里的截断、浮点误差与 Newton 定位误差均未给出适用于筛选全窗的包围。

公开实验已有固定事件窗计数、实际与平滑差钟对照，以及用有限 Dirichlet 和认证两个较低全局编号的程序。本次复用原钟定义与编号口径，新增均匀差钟事件格点上的分块 FFT 和四个指定窗口的独立认证。[事件窗计数][events] · [实际与平滑差钟][seams] · [既有有限 Dirichlet 和认证][prior]

## 四点证书

给定十进制高度种子，先在整数分子网格 $2^{-80}\mathbb Z$ 上取距种子约 $10^{-6}$ 的两个端点 $l,r$。使用 python-flint 的常数项 Hardy $Z$ 求值，在两端得到严格异号。Arb 的全局计数 $N(T)$ 计入 $0<\operatorname{Im}\rho\le T$ 的**所有**非平凡零点及重数。程序在两个精确二进制端点要求计数球各等于一个精确整数，并核对 $N(l)=n-1$、$N(r)=n$。连续的实 Hardy 函数因异号在开窗内有临界线零点。计数差为一，故这个零点简单，所列 $n$ 是实际计重编号。之后按严格 Hardy 符号二分整数分子，直到相邻分子。最终高度与两钟包围全部用 Arb 运算，认证过程无需 FFT 输出或按编号取零点。[FLINT 计数接口][flint] · [精确分子、端点计数与符号输出][certificate]

这四点的临界线位置已由上述局部论证和总计数给出。Omega Math 第十五章引用的冻结 RH 声明适用于全体非平凡零点。这里的有限区间则由 Arb 复算给出，证据类型为区间证书。[Omega Math][omega] · [冻结声明][rh]

## 复算

在复算目录或公开 ZIP 解包目录执行。默认认证只需 python-flint 0.9.0（FLINT 3.6.0）。可选发现另需 NumPy，本次用 2.5.4。Python 3.12.13、Darwin arm64 上，三组普通与优化模式的输出分别逐字节相同。两档扫描各约 4 秒与 9 秒。发现的浮点末位可能随环境变化。

~~~sh
python3 -B ch39-difference-clock-event-fft.py
python3 -B -O ch39-difference-clock-event-fft.py

python3 -B ch39-difference-clock-event-fft.py discover gauge
python3 -B -O ch39-difference-clock-event-fft.py discover gauge
python3 -B ch39-difference-clock-event-fft.py discover top
python3 -B -O ch39-difference-clock-event-fft.py discover top
~~~

| stdout | SHA-256 |
| --- | --- |
| 默认认证 | 4c9d37ea786af4d0f0aad98c7c3fd036176437546838c434a6924de8ed5e4803 |
| 纯规范扫描 | 050d420fa086cee92f558800dff53b0cd3fb0d5c7a64601b8e6493f1a9496116 |
| 含顶扫描 | d4381a6eb834d08c55a227c8e89a3351363b2dc4e52ec230b5057f8dfea7bdfe |

[book]: https://github.com/the-omega-institute/trureturing-books/pull/5520
[stable]: ch39-adjacent-serre-real-phase-separation.md
[gauge]: ch39-periodic-scalars-fixed-mass-two-loop-wilson.md
[top]: ch39-fixed-body-wilson-top-crossing.md
[fermion]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[events]: ch39-periodic-scalars-every-wilson-zero-event.md
[seams]: ch39-actual-smooth-difference-clock-seams.md
[prior]: ch39-two-actual-zeros-finite-dirichlet-count.md
[flint]: https://flintlib.org/doc/acb_dirichlet.html#c.acb_dirichlet_zeta_nzeros
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[replay]: ch39-difference-clock-event-fft.py
[certificate]: ch39-difference-clock-event-fft-certify.stdout.json
[gauge-out]: ch39-difference-clock-event-fft-gauge.stdout.txt
[top-out]: ch39-difference-clock-event-fft-top.stdout.txt
