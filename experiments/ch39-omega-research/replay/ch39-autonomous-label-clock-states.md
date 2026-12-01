# 连号双钟标签所需的最少自治状态

固定第 35 枚参考塔、十二份目标塔及闭窗 $-0.45\le w\le-0.40$、$10^{15}\le\mu/\mathrm{GeV}\le10^{16}$。记 $G_n$ 为第 $n$ 枚实际正零点的唯一规范交点标签，$J_n$ 为同窗有唯一交点且固定右手零动量源的汤川投影严格大于 $0.49196$ 的标签。以下按原零点编号，每号读一次。书中从同一主联络无事后拟合推出四问的目标仍为 0/4。[旧目录模型与真值](ch39-full-catalog-gauge-yukawa-report.md) · [原书四问](https://github.com/the-omega-institute/trureturing-books/blob/f54e34484ecc530a3b5aa10a0c5e494bdd28881c/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)

## 允许截在运行中时，最少为 $N-L$

取有限集 $S$、指定初态 $q_0$、固定的下一状态函数 $f:S\to S$ 和只读当前状态的输出函数 $o:S\to A$。令 $w_n=o(f^{n-1}(q_0))$。机器每号只走一步，输出与下一步均由当前状态决定。第 1 号为第 0 拍。若要把连续双钟的首相位移到原点，令 $\widetilde\phi_n=\omega(\gamma_n-\gamma_1)\bmod 2\pi$，同时把相位事件 $E$ 平移为 $E-\omega\gamma_1$。这保留每号标签和原编号。套索在其入口取周期相位 0，整词仍从第 1 号开始。

对任意非空有限词 $w_1\cdots w_N$，令 $L$ 为曾在更早位置出现的最长后缀长度，允许重叠。没有非空重复后缀时置 $L=0$。则能产生该前缀且尾部容许继续的最少状态数恰为 $m=N-L$。

**下界。** 若第 $i$ 与第 $j$ 次读同一状态，$1\le i<j\le N$，确定性使 $w_i\cdots w_{i+N-j}=w_j\cdots w_N$。当 $j\le m$ 时，这给出长于 $L$ 的较早重复。因此前 $m$ 个已读状态两两不同。

**构造。** 取状态 $0,\ldots,m-1$，依次存 $w_1,\ldots,w_m$，直走到 $m-1$。若 $L>0$，设较早出现从第 $a$ 号开始。把 $m-1$ 接回 $a-1$，周期为 $p=m+1-a$。后缀的相等式即 $w_n=w_{n-p}$（$m<n\le N$）。按 $n$ 递增使用该式，右端再落入已复现的后缀也成立，因而包括发生重叠的情形。若 $L=0$，将最后状态接到自身。该构造达到下界，并给出任意有限前缀的一种无限延伸。

**机器自行按时停机。** 若用部分后继 $f:S\to\mathrm{Option}\,S$，并规定在输出当前状态后发现无后继便终止，则前 $N$ 个输出状态都须不同。若其中有回返，后继沿同一圈继续有定义，便会继续输出。直链的末状态无后继，恰需 $N$ 个状态。若约定另设并计入不输出的终止态，则用 $N+1$ 个状态。观察者在第 $N$ 次读数后自行停止时，内部机器仍可用 $N-L$ 态。若允许输入真实高度、相位或编号，有限状态读出可由输入驱动，状态下界的命题前提随之改变。

## 两个真值前缀

编号范围均含首尾。两标签同时输出时用 $2G_n+J_n$ 表示有序对。每行的较早见证都是唯一的。见证与后缀分别在同一相对位置有两个非零符号，其余位置为零。

| 截至 $N$ | 输出 | 最少态 | $L$ | 后缀 | 较早见证 | 后缀非零编号 | 见证非零编号 |
| ---: | --- | ---: | ---: | --- | --- | --- | --- |
| 72152 | 规范、联合各自或成对 | 71738 | 414 | 71739–72152 | 22243–22656 | 71953、72031 | 22457、22535 |
| 77152 | 规范 | 76701 | 451 | 76702–77152 | 73909–74359 | 76867、77034 | 74074、74241 |
| 77152 | 联合单独或成对 | 76790 | 362 | 76791–77152 | 76048–76409 | 76867、77034 | 76124、76291 |

三行的零起算套索入口和周期分别是 $(22242,49496)$、$(73908,2793)$、$(76047,743)$。见证与后缀的前一个符号依次为 $(1,0)$、$(0,1)$、$(1,0)$，成对读出把相应的 1 换为 3。两个算法对所有可能的较早位置取最大值，再逐号跑完整的后继表。准确按时停机时，各自或同时读出均需该行的 $N$ 个输出态。

固定公开输入为 `trureturing-experiments@9b17ba79a54606b9af5e225d10475dd8d7f4fd91`。旧目录由 562 个规范根编号、逐根汤川区间和两个位图摘要交叉核对，联合为 515 枚。随后五段各 1000 枚，规范阳性数为 6、6、5、9、6，联合阳性数为 6、4、5、7、6，合计 594 个规范阳性、543 个联合阳性。首批的联合位图由六行真值区间推出，并与该批的规范真值逐位相同。其余四批的两张位图均核对原始十六进制与摘要。首末编号、排序、无重叠无空缺、联合包含于规范、各段字节拼接、整前缀位图全部由程序断言。[固定提交](https://github.com/the-omega-institute/trureturing-experiments/commit/9b17ba79a54606b9af5e225d10475dd8d7f4fd91) · [首批规范](ch39-next-thousand-secant-verification.md) · [首批联合](ch39-next-thousand-gauge-yukawa.md) · [第二批](ch39-prospective-joint-second-thousand-verification.md) · [第三批](ch39-prime-sum-third-thousand-verification.md) · [第四批](ch39-rational-grid-fourth-thousand-verification.md) · [第五批](ch39-prime-square-fifth-thousand-verification.md)

## 为何同一台机器无法覆盖所有连号

原模型的双钟轨道为 $\phi(t)=\omega t\bmod 2\pi$，其中 $\omega=(\theta_{724}-\theta_{244},\theta_{804}-\theta_{244})$、$\theta_d=\arccos(1-d/1734)$。三只单位复转子各在不同虚二次域，平方自由部分分别为 $49166,2534,14874$。对每只转子，二倍实部是非整数有理数，所以它不是单位根。在复合域的乘法群模扭元、张量 $\mathbb Q$ 后，三只转子落在三个不同的符号特征空间，各自非零，故线性独立。任一整系数双钟零频关系都会给出三只转子的乘积关系。于是连续双钟的每条正向轨道在环面稠密。[原弧频率与 Galois 论证](ch39-零点与标准模型规范群积分.md)

联合事件有完整真内盒，内部也给出规范唯一根。两个事件的共同假内盒来自全窗无根证书。给每个内盒再取一个较小开盒。任一初相都在某个正时间进入该小盒。所有这类到达时间的逆平移开集覆盖紧环面，取有限子覆盖便给出与初相无关的最大等待高度。小盒闭包与原盒边界有正距离，因此每次进入小盒都可留出统一的正高度区间在原盒内。用 RH 上的 $S(t)=O(\log t/\log\log t)$ 代入 Riemann–von Mangoldt 计数，对任意固定 $\delta>0$，充分高处每个长 $\delta$ 的区间都有零点，计重数。这既给出逐号网眼趋零，也让两只真值位在有界高度间隔内各自反复取到 0 和 1。[联合真内盒](ch39-joint-gauge-yukawa-rh-density.md) · [规范无根盒](相邻两枚实际零点周围的双钟角与全高能窗根数.md) · [RH 高度比较](ch39-rh-capped-prime-grid.md)

固定单位高度的变化次数也有统一界。将任意起始相位 $z$ 视为参数，在有限角图内考察 $\{s\in[0,1]:z+\omega s\in E\}$。两个原事件由紧正域上的解析两圈流、有限阈值排序和谱条件定义，属于 $\mathbb R_{\mathrm{an}}$。单位高度上的旋转由有界角的三角函数给出，同样可定义。对这个族作相容的胞腔分解，任一参数纤维最多由固定数目的区间和孤点组成，数目与起点高度无关。计入孤点和开闭端点后，单调高度取样的标签变化次数仍有统一上界。RH 给 $N(T+1)-N(T)\sim(\log T)/(2\pi)$，故任意高处的单位高度块中都有任意长的连号常值段。之后必在有界高度内再取到相反标签，从而该常值段会结束。直接用两个内盒的统一停留时间，也能分别得到任意长且会结束的 0 段和 1 段。[全相位事件的可定义性](ch39-global-gauge-yukawa-natural-density.md)

把有限自治表的全部状态交给下节的 `orbitReturn_exists`，得到某一入口及正回返周期 $p$。回返后相同状态产生相同后续读数。若一个周期中两种标签都出现，尾部的每个常值段长度至多 $p-1$。若一个周期全是同一标签，之后便永远保持该标签。两个结论都与反复翻转且已结束的常值段长度无界相矛盾。逐段也有有限下界。对长度为 $r$ 且随后翻转的常值段，段内两个已读状态若相同，两次到达之间的常值循环就会永久重复。因此该段的 $r$ 个状态及其翻转后的状态共需至少 $r+1$ 态。一次同时输出两位同样受限，因为投影到任一位仍由同一状态表生成。这个推论使用固定模型、原零点的 RH 计数以及每号一步的接口。允许外部时钟继续输入真实高度或相位，也允许为每个有界目录分别选择状态表。

## Lean 源码和书库钉版

omegamath PR 92 合入 `f84797b0a61bbdd5615daba34cf2c9462bd4d7eb`。实际使用的是 `Omega.Computability.ArchiveOrbitReturn.orbitReturn_exists` 的有限状态回返原理。对 `S : Type`、`[DecidableEq S]`、`next : S → S`、`states : List S`、`complete : ∀ s, s ∈ states` 和 `start : S`，声明的结论为

~~~lean
∃ entry period, orbitReturn next states start = some (entry, period) ∧
  0 < period ∧ clockOrbit next start (entry + period) = clockOrbit next start entry
~~~

`clockOrbit next start : Nat → S` 每拍迭代 `next`。在本模型中下一拍只有一个动作，标签由 `o : S → A` 读取。对回返等式两端反复应用 `next`，再应用 `o`，即得读数尾部周期。有限前缀的下界与达到它的构造由本文给出。`jointOrbitReturn_exists` 另为两个初态提供共同回返窗口。[实际声明与回返构造](https://github.com/the-omega-institute/omegamath/blob/f84797b0a61bbdd5615daba34cf2c9462bd4d7eb/src/OmegaMath/Computability/ArchiveClockOrbitReturn.lean#L88) · [clockOrbit 定义](https://github.com/the-omega-institute/omegamath/blob/f84797b0a61bbdd5615daba34cf2c9462bd4d7eb/src/OmegaMath/Computability/ArchiveClockOneActionPeriod.lean#L27)

`Omega.Computability.ArchiveFiniteActions.startsRadius_correct` 对总后继、`reading : S → A → R`、`cost : S → A → Int` 和完整的状态与动作列表，说明半径 `r : Nat` 可作统一档案解码，当且仅当 `∃ radius, startsRadius next reading cost states actions starts = some radius ∧ radius ≤ r`。`Omega.Computability.ArchiveFinitePartialActions.partialStartsRadius_correct` 增加 `legal : S → A → Bool`，左端为 `HasUniformArchiveDecoder (partialStep next legal reading) cost equalReading starts r`，右端对应 `partialStartsRadius`，返回类型为 `Option Nat`。`partial_starts_iff_tagged` 把非法动作改用带当前状态的标签后得到等价解码条件。此处的半径是成本解码半径。取单一动作、`legal≡true` 后，状态轨道恰是上述自治设定。部分动作的合法性可标记终止，但必须由状态决定，仍受前缀内部回返的限制。[有限总动作](https://github.com/the-omega-institute/omegamath/blob/f84797b0a61bbdd5615daba34cf2c9462bd4d7eb/src/OmegaMath/Computability/ArchiveClockFiniteActions.lean#L276) · [有限部分动作](https://github.com/the-omega-institute/omegamath/blob/f84797b0a61bbdd5615daba34cf2c9462bd4d7eb/src/OmegaMath/Computability/ArchiveClockFinitePartialActions.lean#L27)

书库的 `trureturing.lock.json` 钉住 `trureturing@a93ac745c3afb58d6ec61d9a0a8ba002948f43b7`。该提交的 `lakefile.toml` 与 `lake-manifest.json` 都钉 `omegamath@7c27e57f7671c6739b42c5c0b6639f9dd3108f50`，其完整源码树没有 PR 92 的上述三个模块。书库已登记的 `archive_clock_recovery_and_finite_ambiguity`、`visible_weighted_archive_radius_iff`、`has_visible_archive_decoder_through_iff` 各有自己的冻结记录，陈述涉及档案恢复、有限证书及有截断的解码半径。该钉版上另有冻结定理 `riemannHypothesis : RiemannHypothesis`。本文的物理标签与最少状态公式用公开区间证书、书面证明及复算给出。对固定公开实验树按「重复后缀」「最长后缀」「longest repeated suffix」「最小自治状态」查重，已有相邻段、全相位和高度误差结论可复用，未检出相同的最小状态计算。[书库锁](https://github.com/the-omega-institute/trureturing-books/blob/f54e34484ecc530a3b5aa10a0c5e494bdd28881c/trureturing.lock.json) · [trureturing 依赖钉版](https://github.com/the-omega-institute/trureturing/blob/a93ac745c3afb58d6ec61d9a0a8ba002948f43b7/lake-manifest.json) · [RH 源码](https://github.com/the-omega-institute/trureturing/blob/a93ac745c3afb58d6ec61d9a0a8ba002948f43b7/D5/S3/Zeros/GRH.lean#L18) · [RH 冻结状态](https://github.com/the-omega-institute/trureturing/blob/a93ac745c3afb58d6ec61d9a0a8ba002948f43b7/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json)

## 复算

在 `experiments/ch39-omega-research/replay` 目录运行

~~~sh
python3 -B ch39-autonomous-label-clock-states.py --self-test
python3 -B ch39-autonomous-label-clock-states.py --self-test --heights
~~~

第一条只用 Python 标准库。对逆序词分别用 Z 算法与 KMP 前缀函数。Z 值给每个较晚起点的最长前缀匹配。KMP 的前缀函数给每个结束点上、以全词首位开头的最长真 border。任一较晚出现的逆序前缀会成为某一前缀的真 border，反向亦然。两路独立枚举见证，时间与空间均为 $O(N)$。另用逐位比较穷尽长度 1 到 8 的 510 个二元词，用所有最多 4 态的二元输出及后继表核对小规模最少态，并枚举部分后继的可达停机时刻。

第二条使用 python-flint，256 位重算五批全部 5000 个实际高度，核对每段的端点零点计数、逐项定点包围、公开摘要和规范阳性行的高度码，并核对旧目录首末高度、56000 处零点总数与五个跨段连接。它读取既有的规范求根与汤川区间证书。完整物理求解入口及此前的交叉运行在各真值报告中。各二元位图为高位优先，每位一个编号。成对词按 $2G+J$ 每号一字节。程序输出六段各自位图和两个整前缀的摘要。以 Python 3.12.13 和 python-flint 0.9.0 运行第二条命令，stdout 的 SHA-256 为 `65bd78f4fdf17a20ce8e40086159ee744879972bf7071dd08805727cf9a2a229`。[复算程序](ch39-autonomous-label-clock-states.py)

| 前缀 | 对象 | SHA-256 |
| ---: | --- | --- |
| 72152 | 规范位图 | `922b4b7a8d5609fca0ca6b47e501f5e5cf36d4e235554f1933c29c3271dae7d4` |
| 72152 | 联合位图 | `a90dd192cdf7c47769d3c8a6f59539192150ebbf0aa0f527c00d999ed38f0166` |
| 72152 | 成对词 | `feda43aa99d6e29ca6c7b86c35357c61778952aa63d61b726533ddd6336b3067` |
| 77152 | 规范位图 | `0aacd9a5ad35106f61f5d93fe5ca89d54a6086f9e98c5a672558d53b7e0cdf15` |
| 77152 | 联合位图 | `f33465c7cfd7b9b299e0f98b61d52199512d429304af228cdfe954d14dc597c1` |
| 77152 | 成对词 | `352ad1211c876b8b7a691bc1941c6ed51c74c6fac506712cd2fa876d7c48a59a` |
