# 三十亿至四十亿高度带的两个原 Wilson 选角窗

在 \(3\times10^9<\gamma\le4\times10^9\) 内，35,444,828 个闭高度窗全部排除。两个温比的正、负角窗各有 0 个实际零点命中。

在三十亿切点，已公开前缀的末绕数为 26,583,621，计重末编号为 9,064,192,826。两份证书使用相同四窗，接续后从零至四十亿高度合计核验 141,779,314 个闭高度窗，覆盖前 12,268,734,529 个计重编号。[三十亿固定前缀][prior]

| 温比 | 负窗的分子闭区间 | 正窗的分子闭区间 |
| --- | --- | --- |
| \(29/21\) | \([-6790273,-6790266]\) | \([6790266,6790273]\) |
| \(29/15\) | \([-2281901,-2281899]\) | \([2281899,2281901]\) |

角度以周计，分母为 \(10^{15}\)。令 \(\theta_j=\arccos(1-j/1734)\)，\(v=(\theta_{804}-\theta_{724})/(2\pi)>0\)，\(d=k-v\gamma\)。有号闭窗 \([a,b]\) 的高度逆像为 \([(k-b)/v,(k-a)/v]\)。令 \(R=6790273/10^{15}\)。向外舍入的区间计算验证两个切点均位于绕数宽盒之间。

\[
26583621+R<3\times10^9 v<26583622-R,\qquad
35444828+R<4\times10^9 v<35444829-R.
\]

共有 8,861,207 个候选绕数。令 \(A=26583622\)，\(L=8861207\)。第 \(s\) 段使用 \([A+\lfloor(s-1)L/32\rfloor,A+\lfloor sL/32\rfloor-1]\)，共 32 个连续不交叠的整数段。每个绕数下四个闭高度窗不相交。每个切点 \(h\) 的三个精确探针 \(h-2^{-72},h,h+2^{-72}\) 给出相同的 \(N\)。左端为 9,064,192,826，右端为 12,268,734,529。整个目标带因此包含 3,204,541,703 个计重正非平凡零点，其编号为 9,064,192,827 至 12,268,734,529。[分段证书][certificate] · [Arb 计数][count]

Arb 将整段高度映到 \(\zeta(1/2+i\gamma)\) 的包络。模严格为正时，两个闭端与内部的任意重数零点均被排除。《OMEGA MATH》引用的冻结经典 RH 提供非平凡零点的临界线定位，使该排除适用于全临界带。原角窗来自指定十九点贝伦德壳、\(C_3=(7,6,6)\)、自旋 \(0011\)、原五塔和两档共 168 个周期复标量分量。首钟取原整数壁或满足原稳定性条件的固定邻壁。原温比、质量比及规范流属于模型输入。更高高度的首次窄窗命中，以及由同一物理作用同时给出角、尺度与稳定真空，仍待求解。[冻结 RH][rh] · [《OMEGA MATH》][omega] · [原模型与选角][angles]

## 数值证据与复算

同一工作树的 30 条正式 CLI runner 均已收取终态。已记开始与结束时间的共同交叠为 2026-12-02 15:51:20 至 15:59:49 UTC，共 509 秒。25 条交付完整分段数值，其中第 24 段使用保留的 ASCII 数值字段及原回执的字节摘要。另三条回执为弃权，两条 CLI 载体非零退出。第 15 段使用原生数值及退出事件。第 12 段的 oracle 回退保留首绕数四窗及计重结果，第 18 段亦保留首绕数四窗。[运行与数值回执][certificate]

第 12、13、17、18、20、27 段的补算保留 204 个原子记录，共 1,661,475 个绕数。每块至多 8,192 个绕数，记录宽盒通过数、窄盒分流数、分流 SHA-256 及每个未决子盒的坐标。原回执与补算块保存在证书内，覆盖合计每个闭窗计一次。

用 Python 3.12 和 python-flint 0.9.0（FLINT 3.6.0）在复算包根目录运行以下命令。审计复算两端计数与覆盖分割，单段重放和全带重放则重新求值。复用既有求值内核，先试覆盖四窗的宽盒，再试四个闭窄盒，必要时用 224 位精度检查八个闭子盒。[复算程序][replay] · [复算包][zip]

~~~sh
python3 -B ch39-two-gauge-angle-zero-three-to-four-billion.py --audit-only
python3 -B ch39-two-gauge-angle-zero-three-to-four-billion.py --segment 12
python3 -B ch39-two-gauge-angle-zero-three-to-four-billion.py
~~~

[angles]: ch39-berend-c3-minimum-count-temperature.md
[certificate]: ch39-two-gauge-angle-zero-three-to-four-billion.json
[replay]: ch39-two-gauge-angle-zero-three-to-four-billion.py
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/23358dcfdaaf2c194b0f816c26833ccb9ee542e5/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[count]: https://python-flint.readthedocs.io/en/latest/arb.html#flint.arb.zeta_nzeros
[zip]: ../ch39-omega-math-replay.zip
[prior]: https://github.com/the-omega-institute/trureturing-experiments/blob/9e9bed3fea539d406020a3e185764a9261cd6012/experiments/ch39-omega-research/replay/ch39-two-gauge-angle-zero-three-billion.md
