# 双钟实高度轨道首次进入精化规范三元组的有理矩形

固定靶点 #99596 与 #4194321、第一参考 #132 及第一反馈强度 \(s=0.77845\)。在已认证的局部规范三元组 \((w,L,\alpha_\star^{-1})\) 上，把第二参考根的两只原钟相位外包取倍，得到双钟轨道的有理闭矩形。轨道首次进入该矩形的高度约为 \(507219364650432.813208647056308\)，第二次约为 \(2669729061871451.718930211085567\)。两次都有严格正长的共同入窗区间。因此 \(0\le T\le 507219364650432\) 的所有实高度都排除，包括这个高度范围内整个临界带的实际零点纵坐标。此下界只用双钟几何。碰到矩形是命中固定根相位的必要条件，矩形内的精确根是否被命中仍待判定。第 39 章四问仍开放。[固定三元组](https://github.com/the-omega-institute/trureturing-experiments/blob/6389f53789bf6c134d7a56dc4dbccfd5ea3fc121/experiments/ch39-omega-research/replay/ch39-two-target-full-gauge-triple-reference-domain.md) · [精化根证书及固定源复算](https://github.com/the-omega-institute/trureturing-experiments/blob/3c16512f3510b7417f27603a8be106f4cc7b2c8f/experiments/ch39-omega-research/replay/ch39-actual-reference-paired-observables-at-triple.md)

## 有理矩形与整数前缀计数

精化根证书按 \((w,L,t,u_*,v_*)\) 输出五对整数端点。取 \(\texttt{refined\_triple\_root\_e18}\) 的零基下标 3 和 4，将各端点乘以 \(2\cdot10^{-18}\)，得到

$$
[a_-,a_+]\times[b_-,b_+]
=10^{-18}[290000367290401234,290000367290402234]
\times10^{-18}[763422814252122370,763422814252125098].
$$

这四个有理数定义待检矩形。在两坐标中，端点都严格位于 \(0\) 与 \(1\) 之间。沿用已发布绕行证书的 \(\theta_d=\arccos(1-d/1734)\) 与 \((\nu_1,\nu_2)=(\theta_{724}-\theta_{244},\theta_{804}-\theta_{244})/\pi\)。取正实高度 \(T\) 时，双钟周数为 \((\{\nu_1 T\},\{\nu_2 T\})\)。用 256 位 Arb 围住两个频率，然后将外端点换成分母 \(10^{60}\) 的有理数。后续地板和与高度边界均用整数或有理数计算。 [固定频率与地板和](https://github.com/the-omega-institute/trureturing-experiments/blob/5ec2d3b6afc1d8da2a30e368f89b8cf4df960e37/experiments/ch39-omega-research/replay/ch39-billion-height-actual-reference-exclusion.py)

对整数绕行对 \((k,\ell)\)，令 \(r=\nu_2/\nu_1\)。若有共同高度，则

$$
r k+r a_- - b_+\ \le\ \ell\ \le\ r k+r a_+-b_-.
$$

设 \(r^-,r^+\) 为由频率端点相除所得的有理界。取 \(D=10^{40}\)、\(K=10^{15}\)，复算验证 \(\lfloor Dr^-\rfloor=\lfloor Dr^+\rfloor=p\)。令 \(B_-=\lfloor D(r^-a_- -b_+)\rfloor\)、\(B_+=\lceil D(r^+a_+-b_-)\rceil+K\)。对 \(0\le k\le K\)，由 \(0\le Dr-p<1\) 得到必要条件 \(pk+B_-\le D\ell\le pk+B_+\)。这些整数为

| 量 | 精确整数 |
| --- | ---: |
| \(p\) | \(11351019820462976484754917327878643957557\) |
| \(B_-\) | \(-4342428225466363526487797247374723741262\) |
| \(B_+\) | \(-4342428225466324895467975784398238986344\) |

由于 \(B_+-B_-<D\)，每个 \(k\) 至多给出一个整数 \(\ell\)。对 \(0\le k<n\) 的候选计数为

$$
C(n)=\sum_{0\le k<n}\left(
\left\lfloor\frac{pk+B_+}{D}\right\rfloor
-\left\lfloor\frac{pk+B_- -1}{D}\right\rfloor\right).
$$

用固定证书的欧几里得地板和对前缀二分，无须逐个检查绕行。第一项 \(k_1=66536046253866\) 满足 \((C(k_1),C(k_1+1))=(0,1)\)，对应 \(\ell_1=75525197980287\)。第二项 \(k_2=350209847505313\) 满足 \((C(k_2),C(k_2+1))=(1,2)\)，对应 \(\ell_2=397523892035412\)。因第一轴的窗口按 \(k\) 严格排序，证实这两对各自的交集有正长，就足以确定轨道最早的两次入窗。 \(T\ge0\) 只能对应 \(k\ge0\)。 [地板和复算](ch39-first-refined-triple-winding.py)

## 相交高度区间的内外界

每对整数的确切入窗区间是

$$
I_{k,\ell}=
\left[\frac{k+a_-}{\nu_1},\frac{k+a_+}{\nu_1}\right]
\cap
\left[\frac{\ell+b_-}{\nu_2},\frac{\ell+b_+}{\nu_2}\right].
$$

对每个固定相位端点 \(x\)，用有理界 \(x/\nu_i^+\) 和 \(x/\nu_i^-\) 围住 \(x/\nu_i\)。左端取两轴左端的最大值，右端取两轴右端的最小值。对每个端点分别计算上下界，再以 \(10^{-30}\) 为单位向外和向内取整。复算同时证明，两次的共同左端都由第二轴决定，共同右端都由第一轴决定。

| 入窗 | 有理外界 | 有理内界 |
| --- | --- | --- |
| 第一次 | \([507219364650432.813208647056308005783732239845,\ 507219364650432.813208647056313262255760102314]\) | \([507219364650432.813208647056308005783732239846,\ 507219364650432.813208647056313262255760102313]\) |
| 第二次 | \([2669729061871451.718930211085566627790802908992,\ 2669729061871451.718930211085573407357837507817]\) | \([2669729061871451.718930211085566627790802908993,\ 2669729061871451.718930211085573407357837507816]\) |

每行的内界严格有正长，包含在确切交集内，确切交集又包含在外界内。两边夹定左右端点各至一个 \(10^{-30}\) 单位。第一次外界的左端严格高于 \(507219364650432\)，从而得到不调用 ζ 函数的实高度排除。此排除的对象是固定三元组要求的相位，可包含两钟的周期平移。

## 最先两段的临界线检验

把每段有理外界的端点分别转为 128 位 Arb 区间，取并包作为 \(\operatorname{Im}z\)，固定 \(\operatorname{Re}z=1/2\)。每段作一次 Arb 复 ζ 区间求值。把 \(|\zeta(z)|\) 的上下界按 \(10^{-6}\) 向外取整，第一段得 \([690148,690149]10^{-6}\)，第二段得 \([639109,639111]10^{-6}\)。因此两个外界内的整段临界线均无零点。这项检验只覆盖临界线。若假设黎曼猜想，则两段之内整个临界带也无实际零点纵坐标。[Arb 复 ζ 区间求值](https://flintlib.org/doc/acb.html)

## 固定源复算

先按精化根证书页给出的固定 Git 对象和命令复算 \(\texttt{ch39-actual-reference-paired-observables-at-triple.json}\)。本结果使用下表中的确切字节，JSON 摘要包含末尾换行。 [精化根证书的复算命令](ch39-actual-reference-paired-observables-at-triple.md#复算)

| 输入 | SHA-256 |
| --- | --- |
| \(\texttt{ch39-actual-reference-paired-observables-at-triple.py}\) | \(\texttt{51dae0ffb8fae932a0bff2ffedfc6bc625f0bb0c965c91879a060b9defcc001e}\) |
| 精化根证书 JSON | \(\texttt{f8939b159ed13713df20e8077b0052286208527003b6428b40d7ba7c6670adc2}\) |
| 提交 \(\texttt{5ec2d3b6afc1d8da2a30e368f89b8cf4df960e37}\) 的 \(\texttt{ch39-billion-height-actual-reference-exclusion.py}\) | \(\texttt{dec8b060229822a4251a15e88f53e3832d1a7ced7e4de80186366a119bce4ba2}\) |

在公开实验仓库根目录运行以下命令。程序用 Python 3 和 python-flint 0.9.0，输出相位、频率、整数前缀及两次入窗的有理内外界。

~~~sh
set -eu
replay=experiments/ch39-omega-research/replay
root=.cache/ch39-paired-observables-replay/ch39-actual-reference-paired-observables-at-triple.json
scratch=$(mktemp -d .cache/ch39-first-refined-triple-winding.XXXXXXXX)
pinned=ch39-billion-height-actual-reference-exclusion.py
git show "5ec2d3b6afc1d8da2a30e368f89b8cf4df960e37:$replay/$pinned" > "$scratch/$pinned"
python3 -B "$replay/ch39-first-refined-triple-winding.py" "$root" "$scratch/$pinned"
~~~

在最后一条命令末尾分别加上 `--critical-line 1` 和 `--critical-line 2`，即可逐段复算临界线非零界。省略这两个选项时只计算双钟几何。
