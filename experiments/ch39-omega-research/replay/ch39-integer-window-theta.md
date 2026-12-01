# 十二个物理窗守卫高度的黎曼–西格尔拱因子

对固定的十二个正有理高度 $t$，用整数和有理数运算包围 $M(t)=1+\theta(t)/\pi$。两套配置各自计算全部十二项。默认区间宽 $10^{-30}$，复核区间宽 $10^{-38}$。下表两列均给出区间下端的整数分子。若该列分母为 $D$、分子为 $L$，区间即为 $[L/D,(L+1)/D]$。高度沿用固定提交 `81a588da17e9cd5a853e626b0f7684c9b738598b`。[高度来源](https://github.com/the-omega-institute/trureturing-experiments/blob/81a588da17e9cd5a853e626b0f7684c9b738598b/experiments/ch39-omega-research/replay/ch39-prime-only-window-endpoints.py)

| 守卫 | 默认下端分子，$D=10^{30}$ | `--recheck` 下端分子，$D=10^{38}$ |
|---|---:|---:|
| $58850-2^{-20}$ | 76287913943098032225051013716431431 | 7628791394309803222505101371643143123952588 |
| $58850+2^{-20}$ | 76287913945874085218437110756491447 | 7628791394587408521843711075649144719339297 |
| $e_{1,-}$ | 76289331301102308215111424212603540 | 7628933130110230821511142421260354087758767 |
| $e_{1,+}$ | 76289331306654424248320784921845230 | 7628933130665442424832078492184523090932956 |
| $e_{2,-}$ | 76289649292220130858453801319221719 | 7628964929222013085845380131922171990908094 |
| $e_{2,+}$ | 76289649294996190002023158726466032 | 7628964929499619000202315872646603203803764 |
| $e_{3,-}$ | 76290147906908656248602068248825322 | 7629014790690865624860206824882532201899737 |
| $e_{3,+}$ | 76290147912460778069941303163601069 | 7629014791246077806994130316360106961373523 |
| $e_{4,-}$ | 76290465205376723421656472672160836 | 7629046520537672342165647267216083684809545 |
| $e_{4,+}$ | 76290465205550227298854161700779034 | 7629046520555022729885416170077903439472263 |
| $58854-2^{-20}$ | 76293735769820053744987405594083141 | 7629373576982005374498740559408314158941011 |
| $58854+2^{-20}$ | 76293735772596127370736938768292308 | 7629373577259612737073693876829230845766574 |

## 解析支与平移公式

令 $x=1/4$、$y=t/2$、$z=x+iy$。取右半平面上在正实轴为实值的解析 $\log\Gamma$，定义 $\theta(t)=\operatorname{Im}\log\Gamma(z)-y\log\pi$。对整数平移 $m\ge0$，写 $X=x+m$、$w=X+iy$。Gamma 递推在正实轴上给出对数等式，由解析延拓可在右半平面上逐项相减

$$
\log\Gamma(z)=\log\Gamma(w)-\sum_{j=0}^{m-1}\operatorname{Log}(z+j).
$$

这里 $\operatorname{Log}$ 取主支。由于 $X,y>0$，$\log|w|=\log y+\tfrac12\log(1+(X/y)^2)$，$\arg w=\pi/2-\arctan(X/y)$。对 $z+j$ 用相同象限的辐角公式。把这些表达式代入 Stirling 主项 $(w-\tfrac12)\operatorname{Log}w-w+\tfrac12\log(2\pi)$，$\pi/2$ 各项相加后得到 $(X-\tfrac12-m)\pi/2=-\pi/8$。保留 $k$ 项修正后得到

$$
\begin{aligned}
\theta(t)={}& y(\log y-\log\pi-1)-\frac{\pi}{8}
 +\frac{y}{2}\log\bigl(1+(X/y)^2\bigr)
 +(\tfrac12-X)\arctan(X/y)\\
&+\sum_{j=0}^{m-1}\arctan((x+j)/y)
 +\operatorname{Im}\sum_{j=1}^{k} c_j w^{1-2j}
 +\operatorname{Im}R_k(w),
\qquad c_j=\frac{B_{2j}}{2j(2j-1)} .
\end{aligned}
$$

## Stirling 余项与整数运算

保留 $k$ 项时，DLMF 对 $\log\Gamma$ 余项给出的界为首个省略项的模乘以 $\sec^{2(k+1)}(\arg w/2)$。右半平面上 $\sec^2(\arg w/2)<2$，且 $|w|\ge y$，因此可用有理界

$$
|\operatorname{Im} R_k(w)|\le |R_k(w)|
 \le \frac{2^{k+1}|c_{k+1}|}{y^{2k+1}}.
$$

十二个高度都满足 $y>29424$。默认保留前三项，$c_4=-1/1680$，统一余项界小于 $5\cdot10^{-34}$。复核保留前四项，$c_5=1/1188$，统一余项界小于 $1.64\cdot10^{-42}$。程序用精确有理数对 $w^{-1}=(X-iy)/(X^2+y^2)$ 及其奇次幂进行运算，并将余项对称加到 $\theta$ 的区间上。[DLMF §5.11(ii)](https://dlmf.nist.gov/5.11#ii)

程序用 Machin 恒等式 $\pi=16\arctan(1/5)-4\arctan(1/239)$ 构造 $\pi$ 的包围。所有反正切输入均在 $[0,1/5]$，用交错级数的前 40 项和前 41 项之和分别作下界与上界。对数先用二进制位长把正有理数 $v\ge1$ 写成 $2^a u$，其中 $1\le u<2$。以 $q=(u-1)/(u+1)$ 展开 $\log u=2\operatorname{atanh}q$，取前 88 项。由 $0\le q\le1/3$，余项介于 $0$ 和 $2q^{177}/(177(1-q^2))$ 之间，故可用较宽的上界 $3q^{177}/177$。同一公式在 $u=2$ 计算 $\log2$。由单调性在 $\pi$ 区间两端包围 $\log\pi$。区间以 $2^{-256}$ 为单位，运算和十进制输出均向外取整。有限重放只调用 Python 标准库和同目录的定点原语，运行中所有数值都由整数或精确有理数给出。[定点原语](ch39-integer-hardy-readout.py)

## 两套配置与 Arb 对照

默认取 $(m,k)=(0,3)$。复核取 $(m,k)=(16,4)$，独立计算平移后的主项、十六项分支补偿和新的 Stirling 截断。两套配置共享级数和定点原语。十二个复核区间均严格落在对应的默认区间内，向外舍入到同一 $10^{-30}$ 网格后逐项相等。

在本文件所在目录用 Python 3.12.13 复算。输出为 UTF-8 JSON，包含末尾换行。

~~~sh
set -o pipefail
python3 -B -S ch39-integer-window-theta.py | shasum -a 256
python3 -B -S ch39-integer-window-theta.py --recheck | shasum -a 256
shasum -a 256 ch39-integer-window-theta.py ch39-integer-hardy-readout.py
~~~

| SHA-256 对象 | 摘要 |
|---|---|
| 默认 stdout | `96ca62ce8d30236f23120e68d92c2be56f9a9e95757d2ecd201ef1b3d4cb5f7b` |
| `--recheck` stdout | `fd2b283742ff7955112240ac0f340b5e9f684b333cb0e3d425e3857fa44acd89` |
| `ch39-integer-window-theta.py` | `ca788129789ade1b3d1f2badcbd9cce36e4d3a97511ae578701f28b8982be2b2` |
| `ch39-integer-hardy-readout.py` | `93b676c02650442a3376ed739320a6ced80797ca079845c8a96b8252144e0f92` |

另用 python-flint 0.9.0（FLINT 3.6.0）以 256 位精度调用 Arb 的解析 `lgamma`。将 Arb 的向外端点还原为精确二进制有理数再比较。对每套配置的十二个高度，均有 $0<L_{\rm decimal}<L_{\rm binary}<L_{\rm Arb}\le U_{\rm Arb}<U_{\rm binary}<U_{\rm decimal}$。默认输出的左右余裕分别大于 $10^{-32}$ 和 $9\cdot10^{-32}$，复核输出的左右余裕分别大于 $7\cdot10^{-40}$ 和 $10^{-39}$。[Arb 解析分支](https://flintlib.org/doc/acb.html#c.acb_lgamma)

~~~sh
python3 -B - <<'PY'
from fractions import Fraction
from runpy import run_path

from flint import acb, arb, ctx

theta = run_path("ch39-integer-window-theta.py")
ctx.prec = 256
pi = arb.pi()

def dyadic(endpoint):
    mantissa, exponent = map(int, endpoint.man_exp())
    return Fraction(mantissa) * Fraction(2)**exponent

default, recheck = (theta["certificate"](mode) for mode in (False, True))
for coarse, fine in zip(default["endpoints"], recheck["endpoints"], strict=True):
    assert (coarse["label"], coarse["t"]) == (fine["label"], fine["t"])
    n, d = coarse["t"]["numerator"], coarse["t"]["denominator"]
    y = arb(n) / (2*d)
    value = 1 + (acb(arb(1)/4, y).lgamma().imag - y*pi.log()) / pi
    arb_lo, arb_hi = dyadic(value.lower()), dyadic(value.upper())
    bounds = []
    for report, row, margins in (
        (default, coarse, (Fraction(1, 10**32), Fraction(9, 10**32))),
        (recheck, fine, (Fraction(7, 10**40), Fraction(1, 10**39))),
    ):
        lo, hi = [Fraction(int(u), int(report["m_scale"])) for u in row["m_interval"]]
        ball = theta["archimedean_factor"](
            Fraction(n, d), report["gamma_shift"], report["stirling_terms"]
        )
        unit = theta["UNIT"]
        assert 0 < lo < Fraction(ball.lo, unit) < arb_lo <= arb_hi
        assert arb_hi < Fraction(ball.hi, unit) < hi
        assert arb_lo - lo > margins[0] and hi - arb_hi > margins[1]
        bounds.append((lo, hi))
    (lo, hi), (fine_lo, fine_hi) = bounds
    assert lo < fine_lo < fine_hi < hi
print(f"Arb: {len(default['endpoints'])} heights, 2 configurations, both margins positive")
PY
~~~

## 使用范围

$M(t)$ 是 Riemann–von Mangoldt 公式的平滑项。本次拱因子包围覆盖表中十二个高度。在这些高度，另证的 ζ 水平路径零自由与连续辐角区间给出 $N(t)=M(t)+S(t)$。逐项相加后各区间有唯一整数，依次为 $76288,76288,76289,76289,76289,76289,76290,76290,76291,76291,76294,76294$。每个物理边界两侧的守卫计数相等，故整个有理夹逼内无零点。两个闭物理窗的计重分别为 $0$ 和 $1$。第二窗的唯一零点编号为 $76291$，由零点对称性它在临界线上且为单零点。第 39 章从同一主联络推出的四问仍开放。[ζ 辐角证书](ch39-integer-prime-window-argument.md) · [闭窗计数与边界来源](https://github.com/the-omega-institute/trureturing-experiments/blob/81a588da17e9cd5a853e626b0f7684c9b738598b/experiments/ch39-omega-research/replay/ch39-prime-only-window-endpoints.md) · [四问的验收标准](https://trureturing.org/trureturing-books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.html)
