# 高度 \(2\times10^9\) 内的两个原 Wilson 选角窗

前 5,913,731,665 个按解析重数编号的正非平凡零点，在原温比 \(29/21\) 与 \(29/15\) 的四个有号闭角窗中均无命中。新增高度段 \((10^9,2\times10^9]\) 含 3,067,183,633 个计重零点，编号为 2,846,548,033 至 5,913,731,665。下列窗以周为单位，端点全取有理数，分母为 \(10^{15}\)。计算使用原差钟与 \(\zeta\)。[分段证书][certificate] · [原选角窗][angles]

| 温比 | 负窗的分子闭区间 | 正窗的分子闭区间 | 窗内零点（负窗，正窗） |
| --- | --- | --- | --- |
| \(29/21\) | \([-6790273,-6790266]\) | \([6790266,6790273]\) | 0，0 |
| \(29/15\) | \([-2281901,-2281899]\) | \([2281899,2281901]\) | 0，0 |

## 闭窗覆盖和计重

令 \(\theta_j=\arccos(1-j/1734)\)，\(v=(\theta_{804}-\theta_{724})/(2\pi)>0\)，\(d=k-v\gamma\)。对有号闭窗 \([a,b]\)，高度逆像为 \([(k-b)/v,(k-a)/v]\)。因 \(R=6790273/10^{15}<1/2\)，每个被测高度至多对应一个绕数。Arb 用向外舍入核对了下列严格界。

\[
8861207+R<10^9v<8861208-R,\qquad
17722414+R<2\times10^9v<17722415-R.
\]

两个高度切点各处于相邻整数绕数的全宽盒之间。新增四窗完整覆盖 \(k=8861208,\ldots,17722414\)，共 8,861,207 个绕数与 35,444,828 个闭高度窗。固定的 \(10^9\) 前缀含 35,444,830 个非空窗，合计 70,889,658 个。每个切点 \(h\) 的三组二进有理探针 \(h-2^{-72},h,h+2^{-72}\) 使 `zeta_nzeros` 返回相同的精确计重整数。计数单调，因此切点附近无零点。每个绕数段也用严格外包整数高度和同样的探针核对了计重边界。整个区间上的模球严格为正可排除任意重数的临界线零点。冻结的经典 RH 给出全体非平凡零点的临界线定位，因此同一闭盒结论适用于全临界带。由共轭对称与所给窗的号对称也得到负高度的反射结论。[固定前缀][prefix] · [《OMEGA MATH》][omega] · [冻结 RH][rh] · [Arb 计数][count]

## 分片证书与复算

32 段以 \(A=8861208\)、\(L=8861207\) 分割。对第 \(s\) 段，闭界为 \([A+\lfloor(s-1)L/32\rfloor,A+\lfloor sL/32\rfloor-1]\)。程序复用前缀的 Arb 核，先试包含四窗的宽盒，再单独求四个原窄盒。必要时以 224 位精度求窄盒的八个闭有理子盒。任一子盒缺少严格非零界时，该段命令失败。摘要记录注明来自哪种数值回执及其摘要范围。重放核对闭界、计数与四窗均非零这一结论。各原数值回执可采用不同的轨迹编码。[复算源][replay]

第 01 段使用已完成的恢复回执，第 03 段使用原生数值结果。第 02、08、12、15、27、28 段及第 05 段尾部用 228 个已完成的区间复算分片覆盖，首个 8,192 绕数分片的分流摘要已独立复现。第 05 段的前 84,398 个绕数来自已完成的部分扫描。第 31 段的清单列出 19 个相接块并覆盖全部 276,913 个绕数，原回执的块数字段为 18。额外复算覆盖清单的第 19 块。证书将该独立结果列作交叉核验，合计时每个绕数只计一次。[证书与摘要][certificate]

装入 Python 3.12 和 python-flint 0.9.0（FLINT 3.6.0）。在 `replay` 或复算包解包根目录运行。第一条核对固定前缀、分片闭界和全部计重边界，第二条数值重放单段，第三条数值重放 32 个新增段。[复算包][zip]

~~~sh
python3 -B ch39-two-gauge-angle-zero-two-billion.py --audit-only
python3 -B ch39-two-gauge-angle-zero-two-billion.py --segment 31
python3 -B ch39-two-gauge-angle-zero-two-billion.py
~~~

## 物理适用范围

两支角窗来自指定十九点贝伦德壳、\(C_3=(7,6,6)\)、自旋 \(0011\)、原五塔、两档 168 个周期复标量和 \(m/M_0=5\times10^{-8}\)。选角采用原整周平坦首钟壁或符合原条件的固定稳定邻壁。原选角的全部有号窗口上已作有限算术排除，即使再加首钟或素数门，窗口的子集也同样受排除。较宽规范容差已有独立实际零点见证。对更高高度，双钟的渐近等分布仍给兼容正宽开窗正计重密度。首次窄窗命中编号，以及从同一物理作用选定温比、共同能标、角与稳定真空，仍是独立问题。[原选角证书][angles] · [较宽容差见证][witnesses] · [联合分布][haar] · [研究图谱][map]

~~~mermaid
flowchart LR
  A["固定公开前缀 H = 10⁹"] --> C["前 5,913,731,665 个计重编号<br/>原四个有号闭窗无命中"]
  B["新增 32 段<br/>35,444,828 个闭高度窗"] --> C
  R["冻结经典 RH<br/>非平凡零点的临界线定位"] --> C
~~~

[angles]: ch39-berend-c3-minimum-count-temperature.md
[certificate]: ch39-two-gauge-angle-zero-two-billion.json
[replay]: ch39-two-gauge-angle-zero-two-billion.py
[prefix]: https://github.com/the-omega-institute/trureturing-experiments/blob/22ee7b0910449bd399448004c7a91a5818ee4309/experiments/ch39-omega-research/replay/ch39-two-gauge-angle-zero-billion.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/23358dcfdaaf2c194b0f816c26833ccb9ee542e5/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[count]: https://python-flint.readthedocs.io/en/latest/arb.html#flint.arb.zeta_nzeros
[witnesses]: ch39-three-scale-reflected-zero-pairs.md
[haar]: ch39-two-clocks-prime-phases.md
[map]: ../README.md#统一问题研究图谱
[zip]: ../ch39-omega-math-replay.zip
