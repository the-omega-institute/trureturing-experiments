# 高度 \(3\times10^9\) 内的两个原 Wilson 选角窗

前 9,064,192,826 个按解析重数编号的正非平凡零点，在原温比 \(29/21\) 与 \(29/15\) 的四个有号闭角窗中均无命中。新增高度段 \((2\times10^9,3\times10^9]\) 含 3,150,461,161 个计重零点，编号从 5,913,731,666 到 9,064,192,826。[固定前缀][prefix] · [分段证书][certificate]

| 温比 | 负窗的分子闭区间 | 正窗的分子闭区间 | 窗内零点（负窗，正窗） |
| --- | --- | --- | --- |
| \(29/21\) | \([-6790273,-6790266]\) | \([6790266,6790273]\) | 0，0 |
| \(29/15\) | \([-2281901,-2281899]\) | \([2281899,2281901]\) | 0，0 |

角度以周计，分母为 \(10^{15}\)。设 \(\theta_j=\arccos(1-j/1734)\)，\(v=(\theta_{804}-\theta_{724})/(2\pi)\)，\(d=k-v\gamma\)。有号闭窗 \([a,b]\) 的高度逆像为 \([(k-b)/v,(k-a)/v]\)。令 \(R=6790273/10^{15}\)。向外舍入核对两个切点都处在相邻绕数的宽盒之间。

\[
17722414+R<2\times10^9v<17722415-R,\qquad
26583621+R<3\times10^9v<26583622-R.
\]

因此新增段正好覆盖 \(k=17722415,\ldots,26583621\)。每个绕数的四个闭高度窗互不相交。32 段接续排除 8,861,207 个绕数的 35,444,828 个闭高度窗，累计排除 106,334,486 个。固定切点两侧各以 \(2^{-72}\) 取精确探针，两侧及切点计数相同。内部接缝取 \((k+1/2)/v\)，并用严格外包的二进有理探针复算全临界带两侧的等计数。这样可逐段衔接计重编号，也可核对每个绕数只归入一段。[分段证书][certificate] · [Arb 计数][count]

~~~
(0, 2×10⁹]                             (2×10⁹, 3×10⁹]
d769e74e                                32 个连续绕数段
70,889,658 个已排除闭窗                 35,444,828 个新增排除闭窗
                 共同接缝 N(2×10⁹) = 5,913,731,665
~~~

## 数值证据与复算

同一工作树的 30 个 CLI runner 均收取终态。30 条 runner 生命周期在 2026-12-02 14:24:41 至 15:00:41 UTC 共同交叠 2,160 秒。此时间交集来自 runner 回执。数值覆盖采用各段原始结果、补算块和实际计重。第 03 段采用 oracle 后的数值回退，第 21 段采用原生求值回执。六份未归集全段数值的结果由第 02、07、18、22、24、30 段的 204 个有向 Arb 块补齐。[运行与数值回执][certificate]

原第 11 段的 \(29/21\) 两个有号窗向零各偏了 \(10^{-12}\) 周。原源码和摘要保留在机器证书中，公布的覆盖使用按准确原端点重算的 34 块。少数原回执里的二进探针经过小数转写，正式计重接缝使用重新求得的精确整数分子。窗上的严格正模覆盖闭端点及内部任意重数的临界线零点。[复算程序][replay] · [分段证书][certificate]

Python 3.12、python-flint 0.9.0、FLINT 3.6.0。在复算目录或 ZIP 解包根目录，第一条命令复算接缝计数并核对机器覆盖，第二条数值重放第 11 段的指定有向块并比对分流摘要，第三条重放第 11 段全段。省略参数会重放全部 32 个新增段。不同原回执可使用各自的分流编码，公开重放统一用宽盒、四个有号窄盒和必要时八个闭子盒。[复算包][zip]

~~~sh
python3 -B ch39-two-gauge-angle-zero-three-billion.py --audit-only
python3 -B ch39-two-gauge-angle-zero-three-billion.py --block 20491542
python3 -B ch39-two-gauge-angle-zero-three-billion.py --segment 11
~~~

## 算术和模型范围

《OMEGA MATH》引用的冻结经典 RH 给出正非平凡零点的临界线定位。有限高度上的无命中来自闭窗区间计算。选窗依赖原十九点贝伦德壳、\(C_3=(7,6,6)\)、自旋 \(0011\)、原五塔、两档共 168 个周期复标量及原质量比。首钟采用原整数壁或满足原稳定条件的固定邻壁。任何额外首钟或素数门进一步限制这四个窗时，有限排除仍成立。较宽规范容差已有实际零点见证。正宽开窗的计重渐近密度已有联合分布结果。原窄窗的首次命中，以及同一作用下的温比选择、共同能标和真空稳定性仍待确定。[《OMEGA MATH》][omega] · [冻结 RH][rh] · [原模型与选角][angles] · [较宽容差见证][witnesses] · [联合分布][haar] · [研究图谱][map]

[prefix]: https://github.com/the-omega-institute/trureturing-experiments/blob/d769e74ed4f6eb29da9813065f3da4a2ac2e2a1a/experiments/ch39-omega-research/replay/ch39-two-gauge-angle-zero-two-billion.md
[certificate]: ch39-two-gauge-angle-zero-three-billion.json
[replay]: ch39-two-gauge-angle-zero-three-billion.py
[angles]: ch39-berend-c3-minimum-count-temperature.md
[witnesses]: ch39-three-scale-reflected-zero-pairs.md
[haar]: ch39-two-clocks-prime-phases.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/23358dcfdaaf2c194b0f816c26833ccb9ee542e5/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[count]: https://python-flint.readthedocs.io/en/latest/arb.html#flint.arb.zeta_nzeros
[map]: ../README.md#统一问题研究图谱
[zip]: ../ch39-omega-math-replay.zip
