# 用有理区间合成两个闭窗的零点计数

取固定实验中的两个闭窗 $[e_1,e_2]$ 与 $[e_3,e_4]$。原物理窗证书给出四个边界的严格有理夹逼 $a_j<e_j<b_j$，其中 $a_j,b_j$ 对应 `ej-`、`ej+`。连同搜索段 $[58850,58854]$ 的两对护栏，合并器只接受公开提交中给出的十二个精确高度。两个子计算分别提供解析主项 $M(t)$ 和连续辐角项 $S(t)$ 的闭区间。[物理窗和有理夹逼](https://github.com/the-omega-institute/trureturing-experiments/blob/dd65d398e8b2ef06bc69589628e1953c4f280bab/experiments/ch39-omega-research/replay/ch39-window-first-zero-count.md) · [固定的十二个高度](https://github.com/the-omega-institute/trureturing-experiments/blob/81a588da17e9cd5a853e626b0f7684c9b738598b/experiments/ch39-omega-research/replay/ch39-prime-only-window-endpoints.py)

## 标准解析定理

令 $N(t)$ 按解析重数计入满足 $0<\operatorname{Im}\rho\le t$ 的非平凡 ζ 零点。取

$$
M(t)=1+\frac{\theta(t)}{\pi},\qquad
\theta(t)=\operatorname{Im}\log\Gamma\left(\frac14+\frac{it}2\right)-\frac{t}2\log\pi.
$$

这里的 $\log\Gamma$ 是右半平面上在正实轴取实值的解析支。$S(t)=\arg\zeta(1/2+it)/\pi$ 的辐角从 $2$ 处的零辐角沿 $2\to 2+it\to 1/2+it$ 连续延拓。在竖直段，$\operatorname{Re}\zeta(2+iu)\ge 1-\sum_{n\ge2}n^{-2}\ge1/4$。辐角轨须证明余下横段全程无零点，并包围这条连续支。ζ 的函数方程与共轭关系给出 $\rho\mapsto1-\bar\rho$ 的同高度对称，从而排除该高度左半临界带的零点。此时 Riemann–von Mangoldt 精确公式给出 $N(t)=M(t)+S(t)$。公式、对称性和下述推论均无条件。[Titchmarsh《The Theory of the Riemann Zeta-Function》第 2 版 §9.3](https://doi.org/10.1093/oso/9780198533696.001.0001)

## 运行时的整数与有理数计算

两个输入的顶层都含 `endpoints` 数组。每一轨的 `label` 须与下表一一对应，`t` 的精确值须与该标签的高度相等。行可任意排列。每个区间都按下界、上界排列，允许两个界相等。

- 主项轨使用整数 `t_num`、`t_den`（也接受 `t_numerator`、`t_denominator`），或使用 `t: [分子, 分母]`、`t: {"numerator": 分子, "denominator": 分母}`。`m_interval: [L, U]` 的两个端点可用 JSON 整数或十进制整数字符串表示，程序也接受这两种形式的分母。正整数 `m_scale` 是分母，表示 $[L/\texttt{m\_scale},U/\texttt{m\_scale}]$，可在各行给出或由顶层统一提供。
- 辐角轨的 `t` 是分数字符串。`S_interval` 是两个精确分数或整数字符串，例如 `["-3/7", "-2/7"]`。

合并器用标准库 `Fraction` 将 $M$ 和 $S$ 的两个闭区间相加，得到 $[l,u]=[M_{\rm lo}+S_{\rm lo},M_{\rm hi}+S_{\rm hi}]$。其中的整数范围是从 $\lceil l\rceil$ 到 $\lfloor u\rfloor$，含两端。两者相等时，这个整数才是唯一候选。有证书保证 $N(t)\in[l,u]$，它就等于 $N(t)$。两种参数的结果会逐高度比较导出的整数，且分别要求两次主项区间相交、两次辐角区间相交。读入已生成的 JSON 时，运行时只做整数与有理数运算及输入摘要，不求任何超越函数或查询零点库。直接运行两轨时，端点解析余项和路径非消失的依据来自两份复算脚本。

## 从端点整数到闭窗

若 $N(a_j)=N(b_j)$，则 $(a_j,b_j]$ 内的总重数为零。又因查询高度 $a_j$ 无零点，整个闭夹逼 $[a_j,b_j]$ 无零点，尤其 $e_j$ 本身无零点。故对 $[e_j,e_k]$，窗内重数和为 $N(a_k)-N(b_j)$。正差对应从 $N(b_j)+1$ 到 $N(a_k)$ 的连续编号。差为零时，窗内无零点。任何一对夹逼两侧计数不同，合并器会报告该夹逼，留待进一步确定边界归属。

下表列出从两轨区间隔离出的十二个整数，逐项与公开实验 `81a588da` 相符。程序的输入只有端点高度及两个区间。

| 标签 | 精确高度 $t$ | 区间隔离出的 $N(t)$ |
|---|---:|---:|
| `58850-2^-20` | $61708697599/1048576$ | 76288 |
| `58850+2^-20` | $61708697601/1048576$ | 76288 |
| `e1-` | $7898843997425/134217728$ | 76289 |
| `e1+` | $7898843997937/134217728$ | 76289 |
| `e2-` | $15797746643271/268435456$ | 76289 |
| `e2+` | $15797746643783/268435456$ | 76289 |
| `e3-` | $31595677209597/536870912$ | 76290 |
| `e3+` | $31595677211645/536870912$ | 76290 |
| `e4-` | $63191588501641/1073741824$ | 76291 |
| `e4+` | $63191588501769/1073741824$ | 76291 |
| `58854-2^-20` | $61712891903/1048576$ | 76294 |
| `58854+2^-20` | $61712891905/1048576$ | 76294 |

代入上述公式，$[e_1,e_2]$ 的计重和为 $76289-76289=0$，$[e_3,e_4]$ 的计重和为 $76291-76290=1$，后一窗唯一的编号是 $76290+1=76291$。总重数为一直接给出单零点。其对称像 $1-\bar\rho$ 仍在同一高度。若 $\rho\ne1-\bar\rho$，窗内至少有两个零点，因此 $\operatorname{Re}\rho=1/2$。[公开实验的计数证书](https://github.com/the-omega-institute/trureturing-experiments/blob/81a588da17e9cd5a853e626b0f7684c9b738598b/experiments/ch39-omega-research/replay/ch39-prime-only-window-endpoints.md)

## 复算

在 `replay` 目录中，用已完成的两份 JSON 执行一组合并。也可附 `--compare` 比较第二参数组。输出含原始输入的 SHA-256、各高度的有理区间、导出的计数及两个闭窗的编号范围。

```sh
python3 -B ch39-integer-prime-window-count.py theta.json argument.json
python3 -B ch39-integer-prime-window-count.py theta.json argument.json \
  --compare theta-recheck.json argument-recheck.json
```

`--run` 依次运行同目录的 `ch39-integer-window-theta.py` 与 `ch39-integer-prime-window-argument.py`，先用各自默认参数，再用各自的 `--recheck`。如果最终脚本采用其他复算选项，可分别用可重复的 `--theta-recheck-arg=ARG` 和 `--argument-recheck-arg=ARG` 指定。两轨须各自重算全部十二个高度并以 JSON 写入标准输出。

```sh
python3 -B ch39-integer-prime-window-count.py --run
```

在公开复算包的独立解压目录中运行 `--run`，两组参数各自恢复了上述十二个整数，标准输出的 SHA-256 为 `c0035f9681df6c4eac9e76d401331130d61a7d0b616087fd456b288110dd89b2`。交换两组拱因子与辐角的配对，十二个整数逐项相同。对全部四种配对，每个和区间的两端距其唯一整数均小于 $10^{-10}$。此次复算范围是十二个规定高度及由其夹逼的两个给定物理窗。第 39 章原四问仍开放。[合并脚本](ch39-integer-prime-window-count.py) · [四问及其验收标准](https://trureturing.org/trureturing-books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.html)
