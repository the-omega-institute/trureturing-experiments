# 高度一亿以内的原周期 Wilson 零角闭窗排除

在原普通周期标量模型内，任何能使三支逆耦合极差至多 $10^{-3}$ 的实际正黎曼零点，均须满足高度 $t>10^8$、按重数的序号 $n\ge248{,}008{,}026$。Arb 直接排除了原差钟的 886,121 个闭窗。全临界带计数给出 $N(10^8)=248{,}008{,}025$。[固定周期谱全圆必要条件][circle] · [区间复算][replay]

## 模型中的必要窗

沿用书库 #5520 的双钟和 dd3e074 的同联络费米子相对势。全谱阈值取自旋 $0011$、原五座 Dirac 塔、九份质量 $10^9\,\mathrm{GeV}$ 的完整普通周期复标量家族和八份共同质量约 $13673.79466\,\mathrm{GeV}$ 的周期弱双重态。KK 标尺为 $2\times10^{16}\,\mathrm{GeV}$，使用 1 TeV 中心耦合与原零角调谐的固定匹配尺度约 $5.0017863\times10^{13}\,\mathrm{GeV}$。对光滑、自对偶、保联络 $C_5$ 等变的荷三 $SU(2)$ 味联络，完整热核短线阈值的全圆结论给出

$$
\Delta=\max_i A_i-\min_i A_i\le10^{-3}
\quad\Longrightarrow\quad |d|<\delta,\qquad
\delta=\frac{16}{10^{15}}\ \text{周}.
$$

本次有限排除只用这一必要条件。[书库 #5520][book] · [费米子相对势 dd3e074][potential] · [热核与短线阈值全圆排除 §4][circle]

令 $\theta_D=\arccos(1-D/1734)$，$v=(\theta_{804}-\theta_{724})/(2\pi)>0$。在高度 $t$，差钟 $d$ 是 $-vt\bmod 1$ 的最短有号代表。因此 $|d|\le\delta$ 等价于 $t$ 落入某个闭窗

$$
I_k=\big[(k-\delta)/v,(k+\delta)/v\big],\qquad k\in\mathbb Z.
$$

旧的半周高度格实验以 $vt=k+\tfrac12$ 为格心，排除另一固定模型的精确交汇。本次格心为 $vt=k$，覆盖千分之一阈值的整条必要角带及两个端点。既有百万高度实验还确定了较早前缀的最近零角编号。[旧半周精确交汇证书][halfturn] · [百万高度最近编号][million]

## 闭窗与全临界带计数

在 160 位 Arb 中对 $\arccos$、$\pi$、频率和闭窗端点做外向运算。令实球 $J_k$ 包住闭窗 $I_k$，直接计算 `acb(1/2, J_k).zeta()` 包围 $\zeta(1/2+iJ_k)$，实部输入精确取 $1/2$。复球若排除零，程序向下取整其模长下界至 $10^{-18}$ 网格。冻结声明 `D5.S3.Zeros.GRH.riemannHypothesis` 把非平凡零点定位到临界线，所以该复球排除闭窗内任意非平凡零点。临界线定位由 Lean 冻结声明提供，有限排除由 Arb 复算，逆耦合推论使用上文的模型阈值。[冻结 RH 声明][frozen-rh] · [Omega Math 的 RH 来源][omega] · [FLINT 复 ζ 接口][flint-zeta]

若整窗的 ζ 包围包含复数零，程序在实高度内二分并检验覆盖的子窗。仍有未决时，比较两个严格外包的精确二进有理高度的全临界带计数。两端计数相等即可由单调性排除原闭窗中的所有零点，这一步独立于 RH。计数若增加，程序逐序号包围新增零点高度并核对闭窗归属。两种后备路径的使用次数均为零，因而没有命中编号或对应逆耦合三元组。[FLINT 全临界带计数][flint-count]

计算从 $k=0$ 的完整闭窗 $[-\delta/v,\delta/v]$ 开始。其正半段覆盖原点邻域，$N(0)=0$，而 $k=-1$ 窗的右端严格小于零。两次截止均用 Arb 定出 $K=\lfloor Tv+\delta\rfloor$，并验证 $(K+\delta)/v<T<(K+1-\delta)/v$。这覆盖前 $K+1$ 个闭窗并排除下一窗截入。下表各有理高度均为所列整数乘以 $2^{-72}$。截止护栏是 $T-2^{-72}$ 和 $T+2^{-72}$，两端与精确 $T$ 的三个计数相等，所以截止高度也没有零点。$N$ 计正高度的全临界带零点及其重数。[区间复算][replay]

| $T$ | $K$ | 最后一窗右端的上界分子 | 下一窗左端的下界分子 | $N(T-2^{-72})=N(T)=N(T+2^{-72})$ |
| ---: | ---: | ---: | ---: | ---: |
| $10^7$ | 88,612 | 47223626697685188098654075970 | 47224159623549604697725692372 | 21,136,125 |
| $10^8$ | 886,120 | 472236266976851880909799435207 | 472236799902716297508871051610 | 248,008,025 |

| $T$ | 直接排除的闭窗 | 细分／改用计数 | 统一模长下界 | 产生最小计算下界的 $k$ |
| ---: | ---: | ---: | ---: | ---: |
| $10^7$ | 88,613 | 0／0 | $20751521345533/10^{18}$ | 33,363 |
| $10^8$ | 886,121 | 0／0 | $5656855474283/10^{18}$ | 879,275 |

表中的模长下界适用于每个所列截止的所有闭窗。由闭窗覆盖，$10^8$ 内每枚实际正零点的角距严格大于 $1.60\times10^{-14}$ 周，进而在固定周期模型内 $\Delta>10^{-3}$。已公开的逐事件渐近结果保证充分晚的事件会有满足更小充分窗的稳定零点。首次达标序号仍待确定。长期的真空选择还需要统一作用确定允许的周期谱、调谐质量及跨首钟比较所需的共同味能基线。dd3e074 的相对势比较使用同一味联络。[充分窗与渐近计数][late] · [同联络相对势][potential]

## 复算

使用 Python 3.12.13、python-flint 0.9.0 和 FLINT 3.6.0。在 `replay` 或解压后的复算包目录运行以下命令。默认单进程，`--jobs` 只影响本地算术进程数。程序每块处理至多 4,096 个窗口，只保留块摘要、下界及后备计数，按 $k$ 递增归并。输出 JSON 包含两次截止和计数。`--height 10000000` 可单独复算首个截止。窗口关系、计数、高度护栏及模长下界的判断均用 Arb 或整数，复算不需要外部零点列表。[复算包][archive] · [复算程序][replay]

~~~sh
python3 -B ch39-periodic-scalars-hundred-million-height.py --height 10000000 --jobs 12
python3 -B ch39-periodic-scalars-hundred-million-height.py --jobs 12
python3 -B -O ch39-periodic-scalars-hundred-million-height.py --jobs 12
~~~

| 证据 | SHA-256 |
| --- | --- |
| $10^7$ 有序块摘要 | `abbb89820661a1d0c2f1b424b0c59a60423b9deaddea1c0a4843fb5b1f297b3f` |
| $10^8$ 有序块摘要 | `7b4a01b66ab67ce82d674775e4454249fad6aa88136ddaaa4a30ab5eb6776f3a` |
| $10^7$ 单独运行的标准输出 | `eb80246b5cbc85bc1996c06512b1f43c8e76d9d023b8d1ee791fa2c8da4edb05` |
| $10^8$ 标准输出，普通运行与 ZIP 解压后的 `-O` 复算相同 | `27529fee5872cf82a0972993d9d749fdd2edeb2b523f379a59a6cf2cd01ec482` |

每个块对 ASCII JSON 行逐次哈希，每行记录格索引、方法及有理下界分子。块摘要另记起止索引、三种处理方式的数量、最小下界及其索引，并以相同编码按序汇入截止摘要。首轮的全部块也在最终轮次中重算，首轮与扩展轮的 $10^7$ 摘要一致。

[book]: https://github.com/the-omega-institute/trureturing-books/pull/5520
[potential]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[circle]: https://github.com/the-omega-institute/trureturing-experiments/blob/2637811a61f1d545bde2f28b9656c115d80c7a76/experiments/ch39-omega-research/replay/ch39-periodic-scalars-full-circle-exclusion.md
[halfturn]: ch39-sparse-half-turn-height-lattice-finite-zero-exclusion.md
[million]: ch39-periodic-scalars-million-height-prefix.md
[late]: ch39-periodic-scalars-every-wilson-zero-event.md
[frozen-rh]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[flint-zeta]: https://flintlib.org/doc/acb_dirichlet.html#c.acb_dirichlet_zeta
[flint-count]: https://flintlib.org/doc/acb_dirichlet.html#c.acb_dirichlet_zeta_nzeros
[archive]: ../ch39-omega-math-replay.zip
[replay]: ch39-periodic-scalars-hundred-million-height.py
