# 原双钟在两个指定 Wilson 真空角闭窗的真实零点排除

取原短线角
\[
\theta_D=\arccos(1-D/1734),\qquad
v=\frac{\theta_{804}-\theta_{724}}{2\pi},\qquad
d=k-v\gamma.
\]
在最近整周 \(k\) 的提升上，取两个闭窗
\[
J_+=[6.790266,6.790273]\times10^{-9},\qquad
J_-=-J_+ .
\]
**在 \(0<\gamma\le 10^7\) 内，逐格严格排除两窗，覆盖 21,136,125 个计重正零点。拼接已公开的宽窗普查和本次直接补扫，结论提高至 \(0<\gamma\le 110{,}000{,}000\)，覆盖 274,477,426 个计重正零点。** 每个有号窗宽 \(7\times10^{-15}\) 周。枚举只用差钟，所有首钟和素数相位均允许。[选角模型][model] · [复算源码][replay] · [区间结果][json]

## 闭窗覆盖和计重

记 \(a=6790266/10^{15}\)、\(b=6790273/10^{15}\)。给定有号范围 \([d_1,d_2]\)，高度闭盒为
\[
\left[\frac{k-d_2}{v},\frac{k-d_1}{v}\right]\cap[0,H].
\]
Arb 重算 \(0<v=0.00886120715503108594440810768989877334\ldots\)，并核对 \(0<a<b<1/2\)。两有号盒在宽盒 \([(k-b)/v,(k+b)/v]\) 内。因为 \(b<1/2\)，不同 \(k\) 的宽盒互不交，且 \(k\) 是唯一最近整数。负 \(k\) 的盒都在零以下。\(k=0\) 的正半盒有 \(\gamma\le b/v<1/2\)，而 \(N(0)=N(1/2)=0\)。此处 \(N\) 是全临界带按解析重数计的正纵坐标总数。[原双钟][clock] · [FLINT 计数][count]

每个截止高度计算 \(K=\lfloor vH+b\rfloor\)。三个截止均严格夹在末盒和下一盒之间，即 \((K+b)/v < H < (K+1-b)/v\)。在 \(H-2^{-24},H,H+2^{-24}\) 三处取精确二进有理高度，得到相同整数计数。由计数单调性，截止高度及其邻域没有零点，闭前缀的计重总数和端点归属确定。[区间结果][json]

| \(H\) | \(K\) | 三个截止计数各为 |
| ---: | ---: | ---: |
| 10,000,000 | 88,612 | 21,136,125 |
| 100,000,000 | 886,120 | 248,008,025 |
| 110,000,000 | 974,732 | 274,477,426 |

程序用 Arb 将左右高度端点分别向外取界，再用 `union` 构成包住整个闭盒的高度球。首选一次求 \(\zeta(1/2+iI_k)\) 的复球。只在复球有限且与零不交时验收。否则分别检查两侧有号闭盒。若一侧复球仍不确定，用严格外包的二进有理护栏比较 \(N\)。计数无增量即排除整个闭盒，包含两端。如果有增量，逐个按实际计重编号定位，验证每个候选的高度护栏、条带计数以及它与有号角窗的关系。首个确认命中报告实际编号、角符号和计数护栏。单重命中还必须通过 Hardy \(Z\) 两端严格异号。与闭窗边界的交叠若无法判定，程序报错。直接扫描的两段在分窗后皆通过复球判据。[FLINT ζ][zeta] · [复算源码][replay]

| 实测直接扫描 | 整数窗 | 宽复球排除 | 拆成两侧的格点 | 有号复球排除 |
| --- | --- | ---: | ---: | ---: |
| 低段 | \(0\ldots88612\)，含单独计数的 \(k=0\) | 86,960 | 1,652 | 3,304 |
| 新增高段 | \(886121\ldots974732\) | 83,195 | 5,417 | 10,834 |

临界线上无零的复球结论通过《OMEGA MATH》引用的冻结 `D5.S3.Zeros.GRH.riemannHypothesis` 覆盖整个临界带。临界线定位与计重数是独立输入。此处无需假定零点单重，也无需输入零点目录或拟合的光滑高度。[OMEGA MATH][omega] · [冻结声明][rh]

## 拼接至一亿一千万

固定提交 `7fe79f9f661c9a912b0e4032456c2ff514ee2810` 的公开普查已覆盖 \(0<\gamma\le10^8\) 中的整个 \(|d|\le5.78\times10^{-8}\) 周闭带。两目标窗都在该带中。该普查给出 17 个实际计重编号和各自的精确二进有理高度护栏。新程序核对普查文本的 SHA-256，重算这 17 个护栏的条带计数和 \(d=k-v\gamma\) 复算区间。最靠近目标负窗的第 72,129,444 枚有 \(d\simeq-5.40830732780509\times10^{-9}\)，最靠近目标正窗的第 41,548,776 枚有 \(d\simeq+1.036677757032386\times10^{-8}\)。所有 17 个护栏的相位像均与两目标窗严格分离。[已发表的宽窗覆盖与完整性证明][prior] · [17 枚区间结果][json]

\(10^8\) 严格夹在 \(k=886120\) 的右端与 \(k=886121\) 的左端之间。新增高段从 \(886121\) 开始连续扫描到 \(974732\)，把排除推进到 \(1.1\times10^8\)。这段覆盖追加的 \(26{,}469{,}401\) 个计重正零点。合并结论使用原普查的完整性证明，新程序单独核对其 17 枚候选的角窗归属和拼接端点。[新增高段计数][json]

## 复算与适用范围

在 `replay/` 或 ZIP 解包目录运行以下命令。实测 Python 3.12.13、python-flint 0.9.0、FLINT 3.6.0，144 位 Arb 单线程。低段普通和优化模式输出一致，约 18 秒。两个优化分段的窗口统计之和与完整低段相同。高段约 63 秒，先前普查 17 枚的复核小于 1 秒。JSON 保存实际的两个直接区段、两份独立低段输出及 17 枚的有号区间。需要完全逐格重放 \(1.1\times10^8\) 时，可用最后一条命令，或在同一高度下按任意连续的 `--k-from`、`--k-through` 闭整数段分开执行，合并时验证覆盖 \(0\ldots974732\)。[下载包][archive] · [区间结果][json]

~~~sh
python3 -B ch39-signed-wilson-zero-prefix.py
python3 -B -O ch39-signed-wilson-zero-prefix.py --k-from 0 --k-through 44306
python3 -B -O ch39-signed-wilson-zero-prefix.py --k-from 44307 --k-through 88612
python3 -B ch39-signed-wilson-zero-prefix.py --check-prior-census
python3 -B -O ch39-signed-wilson-zero-prefix.py --height 110000000 --k-from 886121
python3 -B -O ch39-signed-wilson-zero-prefix.py --height 110000000
~~~

这两个窗口是 (T=29/21) 的指定物理输入，来自整周平坦壁或充分邻壁的固定味联络、原五座 Dirac 塔、两档 168 个周期复标量和自旋 (0011) 的模型。坐标用参考尺度 (M_0=2\times10^{16}\,\mathrm{GeV})。当半径移动且理论只控制 (M|d|/M_0) 时，需另给实际 (d) 的区间才能应用本证书。原规范容差的其余角、超过所证高度的零点、另一计数温比和已发表的其他实际匹配候选均在证书范围外。全模型还需同一作用决定味背景、绝对局域匹配、半径与选角。[模型输入与径向边界][model] · [移动半径][radion] · [其他实际编号][actual] · [另一温比][temperature]

[model]: ch39-c3-neutral-magnetic-radion.md
[radion]: ch39-positive-winding-vacuum.md
[temperature]: ch39-berend-c3-minimum-count-temperature.md
[actual]: ch39-two-mass-actual-zeta-matching.md
[clock]: ch39-wide-zero-angle-prefix.md
[count]: https://flintlib.org/doc/acb_dirichlet/acb_dirichlet_zeta_nzeros.html
[zeta]: https://flintlib.org/doc/acb_dirichlet/acb_dirichlet_zeta.html
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md
[rh]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[prior]: https://github.com/the-omega-institute/trureturing-experiments/blob/7fe79f9f661c9a912b0e4032456c2ff514ee2810/experiments/ch39-omega-research/replay/ch39-periodic-scalars-hundred-million-nearest.md
[replay]: ch39-signed-wilson-zero-prefix.py
[json]: ch39-signed-wilson-zero-prefix.json
[archive]: ../ch39-omega-math-replay.zip
