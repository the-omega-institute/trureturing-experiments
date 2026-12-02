# 六枚实际 ζ 零点的二元 A4 标量行列式

固定 $M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}$、七行共 168 个周期复标量分量及二元 $A_4$ 格的单位跃迁权重。每个分量取全部 16 个内态。令 $D_n(s)$ 为第 $n$ 枚正高度 ζ 零点的这 2688 个本征值的乘积，$s\ge0$ 是同时加在每行上的无量纲质量平方。取低支正差钟为参照。$s=0$ 仍含原来两档体质量。下表区间端点均向外取整。[六枚角输入][angles] · [二元格与场表][binary] · [复算][replay]

| 角支与差钟符号 | 正高度零点编号 $n$ | 有号差钟 $d$ 的有理开区间（周） | $D_n(0)/D_{11261467729}(0)$ |
| --- | ---: | --- | --- |
| 低+ | 11261467729 | $(2.210681,2.210682)\times10^{-9}$ | $1$（精确） |
| 低− | 17407131733 | $(-2.221625,-2.221624)\times10^{-9}$ | $(1.547360,1.547484)$ |
| 中+ | 8533062591 | $(6.812833,6.812835)\times10^{-9}$ | $(5.525110,5.525661)\times10^{69}$ |
| 中− | 9246927185 | $(-6.815135,-6.815133)\times10^{-9}$ | $(5.917383,5.917973)\times10^{69}$ |
| 外− | 1665780304 | $(-9.33795355399,-9.33795355397)\times10^{-8}$ | $(1.683124,1.683193)\times10^{406}$ |
| 外+ | 2852211511 | $(9.34152325953,9.34152325955)\times10^{-8}$ | $(1.912256,1.912333)\times10^{406}$ |

行列式按表严格递增，对每个有限 $s\ge0$ 均成立。相邻两支中，较远支最小值除以较近支最大值给出最小分隔倍率。令 $h_*=(10^9\,\mathrm{GeV}/M_{\rm KK})^2=1/(4\times10^{14})$。在 $s=0$，任意中支与低支的倍率大于 $3.57\times10^{69}$，任意外支与中支的倍率大于 $2.84\times10^{336}$。

| 共同移量 $s$ | 中+ / 低− | 外− / 中− |
| --- | --- | --- |
| $0$ | $(3.570526,3.570882)\times10^{69}$ | $(2.844203,2.844374)\times10^{336}$ |
| $h_*$ | $(1.155986,1.156057)\times10^{42}$ | $(1.078587,1.078634)\times10^{307}$ |
| $10^{-8}$ | $(1.000102,1.000103)$ | $(1.021697,1.021698)$ |
| $\lim_{s\to\infty}s^2(R(s)-1)$ | $(3.285536,3.285540)\times10^{-11}$ | $(6.870070,6.870071)\times10^{-9}$ |

## 有限有理复算

低、中支沿用 [6ac4813c][angles] 的四个有号盒，外支沿用它所引的逐点证书及 [6095d6a6][binary] 的有理外包。源证书使用全临界带计重计数差一与 Hardy $Z$ 异号来识别各编号，已有宽度足以分开全部六个 $|d|$ 盒和所列倍率。《OMEGA MATH》所引冻结 RH 给出经典 ζ 非平凡零点的全局临界线定位。六枚编号及角盒由前述有限证书提供。[《OMEGA MATH》][omega] · [冻结 RH][rh]

按行写 $(q,g_r,h_r)$，其中 $q=6Y$，$g_r$ 是弱维数、色维数和副本数的乘积。前五行的 $(q,g_r)$ 为 $(1,60),(-4,27),(2,27),(-3,30),(6,9)$，$h_r=h_*$。末两行为 $(1,12),(-4,3)$，$h_r=0$。沿指定短根，置 $v_{n,r}=2-2\cos(2\pi qd_n)$。偶宇称配对的 16 态单分量行列式为

$$
D_h(v)=[h(h+8)+4v][(h+8)(h+16)+4v]^3(h+8)^6(h+16)^2,
\qquad
D_n(s)=\prod_r D_{h_r+s}(v_{n,r})^{g_r}.
$$

主计算从有理角盒出发。用 Machin 恒等式及 $\arctan(1/5),\arctan(1/239)$ 的相邻交错截断夹逼 $\pi$，两处分别用 18 和 6 项起截。以 $[x_-,x_+]$ 包住 $2\pi|qd_n|$ 后，$0<x_-<x_+<1$ 保证

$$
x_-^2-\frac{x_+^4}{12}<v_{n,r}
 <x_+^2-\frac{x_-^4}{12}+\frac{x_+^6}{360}.
$$

两端外舍到 $10^{-36}$ 的格上。两个含 $v$ 的因子在每行正且严格递增，同一 $h$ 的其他因子在比值中消去。以远点下端除近点上端给下界，反过来给上界，按复分量数连乘。每次乘法都向外取整。程序也直接核验每一荷的序和参照比值区间的分离。整个主计算使用整数和有理数。[复算][replay]

## 共同质量与模型边界

对任意表中较远、较近两点，令 $R(s)=D_{\rm 远}(s)/D_{\rm 近}(s)$。每个含角因子的比都是 $1+4(v_{\rm 远}-v_{\rm 近})/A(s)$，其中 $A(s)$ 为近点的对应因子，严格正且随 $s$ 增长。故 $R(s)>1$ 且随 $s$ 严格下降至 $1$。6095d6a6 的成对逆幂迹递增性还给出 $(-1)^j(\log R)^{(j)}(s)>0$，其中 $j=0,1,\ldots$。两个随角变化的因子各自是首项系数为一的二次式，重数分别为 1 和 3，故 $\lim_{s\to\infty}s^2(R(s)-1)=16\sum_r g_r(v_{\rm 远,r}-v_{\rm 近,r})$。末行由同一角盒计算。[逆幂迹证明][binary] · [任意有限循环格角序][cyclic]

零角处，15 个无质量复分量各有一个零模，所以 $\log D(s,0)=15\log s+O(1)$ 于 $s\downarrow0$。固定 $s=0$ 而令 $d\to0$，这 15 个模也给 $D(0,d)\sim C|d|^{30}$，其中 $C>0$。这是小角倍率的解析背景，有理证书只使用上表的六个正谱盒。

这里的 $D_n(s)$ 是有限内行列式。若在同一二元模型外加四维欧氏动量，$s=p_E^2/M_{\rm KK}^2$ 时 $\log R(s)$ 是逐动量的相对对数。上面的 $s^{-2}$ 首项系数严格为正，四维径向积分含 $\int^\infty s\log R(s)\,ds$，故裸积分有对数紫外发散。16cb3767 计算的是连续全塔的非零绕行差，使用其四维热核与共同减除方案。第 39 章仍需由同一作用给出有限格与连续塔的标尺和减除匹配、各味背景的共同势基线、Wilson 角和半径的稳定机制，以及两项规范差同时为零的条件。[连续全塔四维计算][four-dimensional] · [三支规范容差][angles]

在本目录用 Python 3.12 标准库重放。

~~~sh
python3 -B ch39-finite-binary-a4-six-actual-zero-determinants.py
python3 -B -O ch39-finite-binary-a4-six-actual-zero-determinants.py
~~~

[replay]: ch39-finite-binary-a4-six-actual-zero-determinants.py
[angles]: https://github.com/the-omega-institute/trureturing-experiments/blob/6ac4813cec63e400aa874f34e0de6048975e8002/experiments/ch39-omega-research/replay/ch39-three-scale-reflected-zero-pairs.md
[binary]: https://github.com/the-omega-institute/trureturing-experiments/blob/6095d6a6969359ef09d0022f675e949fa876281e/experiments/ch39-omega-research/replay/ch39-finite-binary-a4-two-actual-zero-determinants.md
[cyclic]: https://github.com/the-omega-institute/trureturing-experiments/blob/0baf9433072593b52348624651cdedb95b4ad7f3/experiments/ch39-omega-research/replay/ch39-all-finite-cyclic-a4-grids-scalar-angle-order.md
[four-dimensional]: https://github.com/the-omega-institute/trureturing-experiments/blob/16cb3767f67649a97cca525c431028bbaba2b290/experiments/ch39-omega-research/replay/ch39-two-actual-zeros-uv-finite-newton-and-vacuum-split.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
