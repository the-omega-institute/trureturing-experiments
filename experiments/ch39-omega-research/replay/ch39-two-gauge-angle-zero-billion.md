# 高度 \(10^9\) 内的两个原 Wilson 选角窗

在 \(0<\gamma\le10^9\) 内，前 2,846,548,032 个按重数编号的正非平凡零点，没有一个进入 \(T=29/21\) 或 \(T=29/15\) 的原 Wilson 选角窗。每支包括正、负两个闭窗。计算只使用原差钟及 \(\zeta\)，无素数相位门或首钟预筛。[分段证书][certificate] · [Arb 复算][replay] · [原物理角窗][angles]

| 温比 | \(10^9 \lvert d\rvert\) 的闭区间 | 负角命中 | 正角命中 |
| --- | --- | ---: | ---: |
| \(29/21\) | \([6.790266,6.790273]\) | 0 | 0 |
| \(29/15\) | \([2.281899,2.281901]\) | 0 | 0 |

## 闭窗覆盖与计重

取原双钟的差速 \(v=(\theta_{804}-\theta_{724})/(2\pi)\)，其中 \(\theta_j=\arccos(1-j/1734)\)。差角以周为单位，近零代表为 \(d=k-v\gamma\)。设 \(M=6.790273\times10^{-9}<1/2\)。对每个有号闭窗 \([a,b]\)，唯一可能的 \(k\) 决定整个高度逆像 \([(k-b)/v,(k-a)/v]\)。Arb 给出以下严格界。

\[
886120+M<10^8v<886121-M,\qquad
8861207+M<10^9v<8861208-M.
\]

因为 \(k=v\gamma+d\) 且 \(|d|\le M\)，正高度只需 \(0\le k\le8861207\)。在 \(k=0\) 只有两个负角窗的高度为正。在其余 \(k\) 上四个闭盒均为正。两个截止高度都处于完整闭盒之间，因此拼接时没有半盒或漏掉的端点。由 \(\zeta(\bar s)=\overline{\zeta(s)}\) 也得到负高度的反射结论。[原差钟与前缀][prefix] · [端点复算][replay]

| 区间 | 闭绕数范围 | 非空有号闭盒 |
| --- | --- | ---: |
| 已公开前缀 | \(0\ldots886120\) | 3,544,482 |
| 32 段扩展 | \(886121\ldots8861207\) | 31,900,348 |
| 合计 | \(0\ldots8861207\) | 35,444,830 |

以 \(H=10^9\) 和 \(\epsilon=2^{-40}\) 计算全临界带精确计重数，得到 \(N(H-\epsilon)=N(H+\epsilon)=2{,}846{,}548{,}032\)。计数单调，故 \(N(H)\) 同值，截点附近没有零点。区间求值以临界线为域。由《OMEGA MATH》引用的冻结经典 RH 声明 \(\texttt{riemannHypothesis}\)，每个非平凡零点都在临界线上，因此临界线闭盒的非零性排除任意重数的命中。[《OMEGA MATH》第十五章][omega] · [冻结声明][rh] · [FLINT 计数][count]

## 复算与分段回执

扩展共有 7,975,087 个绕数。对段号 \(s=1,\ldots,32\)，闭界为

\[
\left[
886121+\left\lfloor\frac{(s-1)7975087}{32}\right\rfloor,\quad
886120+\left\lfloor\frac{s\,7975087}{32}\right\rfloor
\right].
\]

程序先用 112 位 Arb 对包含四个原窗的宽盒求 \(\zeta(1/2+it)\) 的复球。宽盒只有在复球有限且模球严格为正时才通过。宽盒未决时，程序逐个重做原四闭盒。若窄盒仍未决，则用 224 位复算其八个闭有理子盒。任何一个子盒未能严格排除都报错。这个判据直接覆盖闭盒内每一点，偶重零点也无法越过判据。[Arb 源码][replay]

回执按闭界、四窗证书数和零残余汇合。第 07 段使用调度验收的数值回执，第 13、24 段使用结束后的完整复核，第 32 段使用独立完整回执。其余 28 段使用已验收的并行回执。证书逐段记录原 SHA-256 摘要及其各自的序列化描述。各回执的轨迹字段、顺序和舍入单位可不同。复算只比对闭界、通过盒数和全部非零结论。公开 JSON 不包含其原哈希输入字节。[分段证书][certificate]

使用 Python 3.12、python-flint 0.9.0（FLINT 3.6.0），在复算目录或解包根目录运行下列命令。第一条重算覆盖和端点计数。第二条数值重放指定扩展段，可分别分算 1 到 32。第三条顺序重放全部扩展段。最后一条重放拼接的旧前缀。各数值命令在所选范围得出全部闭盒非零后才退出 0。[ZIP][zip]

~~~sh
python3 -B ch39-two-gauge-angle-zero-billion.py --audit-only
python3 -B ch39-two-gauge-angle-zero-billion.py --segment 24
python3 -B ch39-two-gauge-angle-zero-billion.py
python3 -B ch39-two-gauge-angle-zero-prefix.py --compare ch39-two-gauge-angle-zero-prefix.json
~~~

## 制备概率与物理范围

原书的零中心、宽度 \(1/2\) 的 Cauchy/Poisson 制备把绝对高度大于 \(10^9\) 的总概率严格压在 \(1.449967033424\times10^{-7}\) 以下。两支原窗的命中事件只能来自这段尾部，因此单次命中概率也严格小于该值，独立重制备至首次命中的平均次数严格大于 \(6{,}896{,}708.52\)。双素数门的 \(10^{10}\) 高度结论用于 \(29/21\) 窄窗再要求 \(p=2,3\) 相位各距最优值至多 \(0.001\) 周的事件。[制备、尾和与双素数门][poisson]

~~~mermaid
flowchart LR
  A["原四个有号闭盒<br/>k = 0…886120"] --> C["同一闭盒贯通 H = 10⁹<br/>前 2,846,548,032 个计重编号无命中"]
  B["原四个有号闭盒<br/>k = 886121…8861207，32 段"] --> C
  C --> D["居中制备的两支命中仅来自 γ > 10⁹"]
  E["29/21 闭盒 ∩ 两素数相位门"] --> F["独立证书排除至 H = 10¹⁰"]
~~~

两窗来自原十九点贝伦德壳、\(C_3=(7,6,6)\)、自旋 \(0011\)、\(m/M_0=5\times10^{-8}\)、原五塔与两档 168 个周期复标量，并取指定整周平坦首钟壁或满足原邻壁条件的固定稳定首钟。额外的首钟限制仍须服从这两个闭窗内的有限排除。较宽规范容差已有实际高编号见证。高度 \(10^9\) 之后，已证双钟 Haar 等分布为正宽角窗和兼容稳定首钟开窗给出正计重密度，有限证书没有给出首次命中的编号。统一问题仍需从同一物理作用选出温比、首钟和角，并控制共同能量、阈值和真空稳定性。[原选角证书][angles] · [较宽容差见证][witnesses] · [联合分布][haar] · [研究图谱][map]

[angles]: ch39-berend-c3-minimum-count-temperature.md
[certificate]: ch39-two-gauge-angle-zero-billion.json
[replay]: ch39-two-gauge-angle-zero-billion.py
[prefix]: https://github.com/the-omega-institute/trureturing-experiments/blob/f011efbcb7f96788e09c5facfd281846e8702d71/experiments/ch39-omega-research/replay/ch39-two-gauge-angle-zero-prefix.md
[poisson]: ch39-centered-poisson-gauge-windows.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/23358dcfdaaf2c194b0f816c26833ccb9ee542e5/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[count]: https://python-flint.readthedocs.io/en/latest/arb.html#flint.arb.zeta_nzeros
[witnesses]: ch39-three-scale-reflected-zero-pairs.md
[haar]: ch39-two-clocks-prime-phases.md
[map]: ../README.md#统一问题研究图谱
[zip]: ../ch39-omega-math-replay.zip
