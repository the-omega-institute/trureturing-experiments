# 两个固定味核在精确规范角子带的有限排除

对按解析重数编号的实际正 ζ 零点，分别固定标定核 $(29,443)$ 与 $(31,389)$，各取原模型对应的一条精确三规范交汇子带及其负反射。**在整个高度前缀 $(0,10^{10}]$，两支均无同编号的规范角与五项味联合命中，未决为 0。** 高度前缀含 $32{,}130{,}158{,}315$ 枚计重零点，含校准编号。[机器证书][certificate] · [两条精确规范角子带][gauge]

| 标定编号 | 固定素数对 | $10^9\lvert d\rvert$ 的闭子段 | 原分片整数相位候选（负号／正号） | 联合命中 |
| ---: | --- | --- | ---: | ---: |
| $9{,}246{,}927{,}185$ | $(29,443)$ | $[6.824,6.826]$ | $94{,}300$／$94{,}300$ | 0 |
| $17{,}407{,}131{,}733$ | $(31,389)$ | $[2.235,2.236]$ | $22{,}092$／$22{,}092$ | 0 |

两枚标定的 $10^9d$ 分别约为 $-6.8151340$ 与 $-2.2216243$，各在本支新子段外。此前的标定后普查使用原固定尺度及原容差角窗。本次范围从第 1 枚起算，使用允许逐编号选顶初值的精确规范角证书。[固定核标定及原窗口][prior]

## 同一编号上的闭条件

设 $	heta_j=\arccos(1-j/1734)$，$v=(\theta_{804}-\theta_{724})/(2\pi)>0$。在同一个 $\gamma_n$ 处读出 $u=\{(\theta_{724}-\theta_{244})\gamma_n/(2\pi)\}$ 和 $d=k-v\gamma_n$。要求 $u\in[0.005,0.495]\cup[0.505,0.995]$，且 $d$ 在对应的有号闭子段内。对同一 $\gamma_n$，固定正定核的唯一变化量为 $\phi=-\gamma_n\log(q/p)\pmod{2\pi}$。原 1 TeV 味盒为

| 读数 | 闭区间 |
| --- | --- |
| $\theta_{12}$ | $[0.22622,0.22786]$ |
| $\theta_{23}$ | $[0.04233,0.04317]$ |
| $\theta_{13}$ | $[0.00369,0.00385]$ |
| $\delta$ | $[1.116,1.162]$ |
| $\rho=(\lambda_s-\lambda_d)/(\lambda_b-\lambda_d)$ | $[0.000396,0.000404]$ |

五项同时成立要求 $t=\tan(\phi/2)$ 位于下表的对应闭外弧，且 $\phi$ 在第一象限。程序从标定零点重构两核，并重放四象限的五项区间判定。闭外弧和公开数据逐项一致。[固定核及完整相位弧][arcs]

| 素数对 | $t$ 的有理闭外弧 |
| --- | --- |
| $(29,443)$ | $[29590804587723857/144115188075855872,\ 60196732951510643/288230376151711744]$ |
| $(31,389)$ | $[2090100503125181/36028797018963968,\ 16949602840784797/288230376151711744]$ |

## 有限前缀的覆盖

1. 对 $(0,10^8]$，复核全带端点计数 $248{,}008{,}025$。公开全表穷尽 $|d|\le5.78\times10^{-8}$ 的 17 枚零点。重新计算其严格外端计数、Hardy 异号和有向差钟区间。两支的正负号闭子段都与这 17 个区间严格分离。[一亿高度全表][lower] · [机器证书][certificate]
2. 对 $(10^8,10^{10}]$，对每个核与每种 $d$ 符号都穷尽闭绕数 $886{,}121\le k\le88{,}612{,}071$。两端的相邻绕数在高度域外。若 $r=\log(q/p)/(2\pi v)$，正相位为 $r(k-d)$。把 $r$ 四舍五入到模 $2^{64}$ 的整字，按最大绕数向外包住漂移，再用直接枚举与独立的 Euclidean floor-sum 核对有号余数区间。对留下的绕数，验证唯一相位提升，把味外弧的高度区间与对应的有号规范高度闭区间相交，再把两端各向外扩 $2^{-90}$。
3. 对所有保留的高度盒，Arb 给出临界线 ζ 非零覆盖，或在确定为非零的两个外端点给出相同的全带计数。独立复算共检查 232,784 个有号盒。Arb 直接或分段排除 232,783 个，余下一盒的外端计数相等。原分片使用各自的精度和细分策略，有三盒由外端计数判空。每支的占用盒和未决盒均为空。因此连略去首钟限制后的必要条件集合也没有实际零点，完整的稳定首钟条件随之排除。原计数为有号盒数，每个符号独立保留，不能用它估计真实零点的重数。[区间复算源码][replay] · [机器证书][certificate]

冻结声明 `D5.S3.Zeros.GRH.riemannHypothesis` 给出非平凡零点的临界线定位。Arb 给出有限端点计数、区间非零性和参数包围。精确交汇的量词来自指定热谱和截断流模型。在稳定首钟和对应闭角段内，每个固定 $(u,d)$ 允许选取 $y_t(1\,\mathrm{TeV})\in[0.8573,0.8659]$ 与一个三支共用的匹配尺度 $\mu$。每枚零点可以有各自的 $y_t$ 和 $\mu$。原五塔和两档 168 个周期复标量分量的场表、固定 $M_{\rm KK}$、1 TeV 中心输入以及味核标定均属于模型输入。[冻结 RH][rh] · [规范流与量词][gauge]

本结论只涉及这两个配对和这段高度。由规范角的单独正密度与味闭弧的宽度，还需同编号的联合算术分布才能推出该固定配置的长期命中。要从同一作用得到无参预测，还需共同选出顶初值、味核和稳定 Wilson 真空。原半周费米子相对势已有同联络的更低能角为对照，因此须另给完整作用中的稳定性结论。[第 39 章起点][book] · [费米子相对势][vacuum] · [研究图谱][atlas]

## 复算与并发记录

已收齐同一工作树的 30 个不同 SSHX flight，各有正式退出记录、持久数值输出和源码摘要。runner 记录交集为 2026-12-02 22:35:55 至 22:40:16 UTC，共 261 秒。同步 CLI 调用的文件元数据给出相符的交集边界，边界含进程启动及退出记录开销。数值包保存 30 份原始 JSON 及其 30 份源码，逐文件 SHA-256 见并发记录。[并发记录][runners] · [原分片数值与源码][shards]

本次使用 Python 3.12.13、python-flint 0.9.0 与 NumPy 2.5.4，15 个计算进程用时约 123 秒。使用相同依赖，在公开复算包解压目录运行。JSON 包含每支每符号的筛选计数、分片的候选记录摘要和有限前缀边界。独立复算沿用原 15 个分片的闭绕数切界，逐符号覆盖同一闭域。[完整下载包][archive] · [预期 JSON][certificate]

~~~sh
set -e
output="$(mktemp)"
python3 -B ch39-fixed-flavor-exact-gauge-prefix.py --jobs 8 > "$output"
cmp "$output" ch39-fixed-flavor-exact-gauge-prefix.json
unzip -t ch39-fixed-flavor-exact-gauge-prefix-shards.zip
rm "$output"
~~~

[certificate]: ch39-fixed-flavor-exact-gauge-prefix.json
[gauge]: ch39-fixed-angle-top-exact-gauge-density.md
[prior]: ch39-frozen-natural-two-prime-post-calibration.md
[arcs]: ch39-frozen-two-prime-ckm-phase-arcs.md
[lower]: ch39-periodic-scalars-hundred-million-nearest.md
[replay]: ch39-fixed-flavor-exact-gauge-prefix.py
[runners]: ch39-fixed-flavor-exact-gauge-prefix-runners.json
[shards]: ch39-fixed-flavor-exact-gauge-prefix-shards.zip
[archive]: ../ch39-omega-math-replay.zip
[atlas]: ../README.md#统一问题研究图谱
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[book]: https://github.com/the-omega-institute/trureturing-books/pull/5520
[vacuum]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
