# 五站原始返回量的实际零点混淆普查至 111 亿

在原十九站壳矩阵中取单位边幅。令 \(M(\gamma)\) 为站点 \(0,6,9,11,14\) 的五个未归一化三步返回量 \((A(\gamma)^3)_{ii}\)，以实际正零点编号 \(n_*=2{,}852{,}211{,}511\) 为参考，记其高度为 \(\gamma_*\)。若每个坐标允许绝对误差 \(10^{-5}\)，两个真值的闭误差盒相交，恰当且仅当
\[
\|M(\gamma)-M(\gamma_*)\|_\infty\le 2\cdot 10^{-5}.
\]
必要性来自逐坐标的三角不等式，充分性由两组真值的逐坐标中点给出。待识别的输入限定为黎曼 \(\zeta\) 函数的实际正非平凡零点，按虚部递增、计重编号。读数系数、站点、参考输入与误差单位均固定。高度映射只取虚部，覆盖论证也容许重数。[原五站模型与低高度证书](ch39-raw-moment-zero-id.md) · [参考零点的二进高度证书](ch39-outer-actual-zero-exact-gauge.json)

旧证书覆盖 \(0<\gamma\le 1{,}100{,}000{,}000\)。它给出的临界每站误差下界大于 \(0.0000295663639\)，所以该段内只有参考编号的闭误差盒与参考盒相交。本次快照接续 40 个闭高度片，在 \([1{,}100{,}000{,}000,11{,}100{,}000{,}000]\) 逐片合计 69,812 个需做端点计数的窗，混淆命中为 0。因此在 \(0<\gamma\le 11{,}100{,}000{,}000\) 内，只有参考编号的闭误差盒与参考盒相交。本次快照在 2026-12-03 10:16:39 UTC 读取第 0 至 39 片的最终 JSON 文件，第 40 片起超出本快照。前 16 条片记录与 51 亿版逐字段一致，新接续的 24 片合计 41,885 个计数窗。[旧数值证书](ch39-raw-moment-zero-id.json) · [51 亿版清单](https://github.com/the-omega-institute/trureturing-experiments/blob/e96b1c4299e8f3daeb816586f973f72a20150140/experiments/ch39-omega-research/replay/ch39-shell-zero-alias-prefix.json) · [连续片清单](ch39-shell-zero-alias-prefix.json)

## 候选覆盖和计数

旧证书覆盖整个相对双钟环面。读数距离至多 \(6\cdot10^{-5}\) 时，两只钟的相对相位各至多 \(1/20000\) 周，故本实验较小的阈值也满足该必要条件。令 \(\theta_j=\arccos(1-j/1734)\)，\(a=(\theta_{724}-\theta_{244})/(2\pi)\)，\(b=(\theta_{724}-\theta_{804})/(2\pi)\)。写参考相位为 \(u,d\)，两钟的整圈提升为 \(k,\ell\)。置 \(r=b/a\)，\(P=-13177425\)，\(Q=97536874\)。整数 \(Pk-Q\ell\) 落在以 \((P-Qr)k+Q(d-ru)\) 为中心、半宽 \(Q(1+|r|)/20000\) 的区间内。每片用高度端点约束 \(k\)，跨度小于 \(Q\)，故用 \(P^{-1}\bmod Q\) 可遍历该片全部相容的 \((k,\ell)\)。[双钟模逆说明](ch39-shell-zero-alias-census.md) · [扫描程序](ch39-shell-zero-alias-census.py)

对两个相位带的高度交集，先用五站原始返回量的 Arb 区间下界排除超阈值的窗。对余下各窗，将两端向外扩到 \(2^{-52}\) 的格点，以 \(N(y)-N(x)\) 取得每个 \((x,y]\) 的全部计重编号，再二分隔离并复算其读数距离。端点外扩保留闭候选窗。程序要求保留的零点围证严格落在所属高度片内，并能严格判定读数阈值。每片的 SHA-256 依序承诺各窗两端的整数格点和两次计重值。第 0 片还与此前公开的独立文件比较。[第一片证书](ch39-shell-zero-alias-first-strip.json) · [逐片证书](ch39-shell-zero-alias-prefix.json)

## 111 亿端点

FLINT 的 \(N(t)\) 计数域为 \(0<\operatorname{Im}\rho\le t\)，按重数计。在 \(T=11{,}100{,}000{,}000\) 两侧，\(N(T-2^{-52})=N(T+2^{-52})=35{,}848{,}840{,}207\)。同样核对 41 个片边界。每个边界两侧的 Arb 计数各只允许同一个整数，且两数相等，所以这些边界处均无零点。Arb 隔离相邻编号，以下十进区间均向外舍入。[FLINT 计数契约](https://flintlib.org/doc/acb_dirichlet.html) · [端点证书](ch39-shell-zero-alias-prefix.json)

| 计重编号 | 正虚部的闭包围 |
| --- | --- |
| 35,848,840,207 | \([11099999999.971285105767,\ 11099999999.971285105768]\) |
| 35,848,840,208 | \([11100000000.520475510666,\ 11100000000.520475510667]\) |

## 复算

用 Python 3.12、python-flint 0.9.0（FLINT 3.6.0），可只解压以下命令列出的成员。普通重放逐片检查编号、端点、字段和摘要，核对参考源与第一片，重算端点的计数及相邻零点，若记录有命中则复核该零点附近的读数。带 `--part 39` 时，另外重扫编号 39 的完整高度片，从候选覆盖和零点计数重新生成该片记录，与清单逐字段比较。对某一片的排除结果作独立复核时，用它的编号运行 `--part`。[公开归档验证器](ch39-shell-zero-alias-prefix.py) · [复算包](../ch39-omega-math-replay.zip)

~~~sh
unzip ch39-omega-math-replay.zip \
  ch39-shell-zero-alias-prefix.py ch39-shell-zero-alias-prefix.json \
  ch39-shell-zero-alias-census.py ch39-shell-zero-alias-first-strip.json \
  ch39-raw-moment-zero-id.py ch39-actual-zero-clock-neighbor.py \
  ch39-shell-clock-transfer-map.py ch39-shell-clock-holonomy.py \
  ch39-outer-actual-zero-exact-gauge.json
python3 -B ch39-shell-zero-alias-prefix.py
python3 -B ch39-shell-zero-alias-prefix.py --part 39
~~~

以下命令独立核对各片边界两侧的计重数，并打印最终端点。

~~~python
import json
from pathlib import Path

from flint import arb, ctx

manifest = json.loads(Path("ch39-shell-zero-alias-prefix.json").read_bytes())
strips = manifest["strips"]
boundaries = [strips[0]["height"][0], *(row["height"][1] for row in strips)]
ctx.prec = 160
eps = arb(2) ** -52
for boundary in boundaries:
    t = arb(boundary)
    left, right = [(t + delta).zeta_nzeros().unique_fmpz() for delta in (-eps, eps)]
    assert left is not None and left == right
assert [int(left), int(right)] == manifest["endpoint"]["counts_with_multiplicity"]
print(boundaries[-1], int(right))
~~~
