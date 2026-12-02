# 倒数 ζ 留数加权的实际零点窗与 CKM 相干核

固定两枚自然双源见证 `(n,p,q)=(9246927185,29,443),(17407131733,31,389)`，使用正相位 `log(q/p)` 和原 1 TeV 四角闭盒。下型归一平方质量谱固定为 $(0,1/2500,1)$。 [相容核全盒证书][cp]

## 从局部留数到窗平均

对每枚已计重的单零点 $\rho_j=1/2+i\gamma_{n+j}$，令
$$
r_j=\operatorname{Res}_{s=\rho_j}\frac{1}{\zeta(s)}
=\frac{1}{\zeta'(\rho_j)},\qquad a_j=|r_j|^2>0.
$$
两源在同一枚零点共用振幅 $r_j$。外积的 $pq$ 元含积 $r_j\overline{r_j}=a_j$，以及相对相位
$$
z_j=\exp\!\big(i(\gamma_{n+j}-\gamma_n)\log(q/p)\big).
$$
用 $\sqrt{K_{pp}K_{qq}}$ 归一化后，两源的常数强度约去。锚点规范固定为 $S_{0p}=S_{0q}=1$，且 $z_0=1$。这里使用 $1/\zeta$ 的局部 Laurent 留数和解析导数，适用范围是两段已认证的指定零点。

对按编号对称、单调的预制备包络，写 $b_{-j}=b_j$、$b_0\ge\cdots\ge b_H\ge b_{H+1}=0$，且至少一个 $b_j>0$。定义
$$
A_h=\sum_{|j|\le h}a_j,\qquad C_h=\frac{1}{A_h}\sum_{|j|\le h}a_jz_j.
$$
在这个模型中，有效窗权重 $a_jb_j$ 一般左右不同。对 $b_j=\sum_{h\ge|j|}(b_h-b_{h+1})$ 交换有限求和，得到
$$
\frac{\sum_j a_jb_jz_j}{\sum_j a_jb_j}
=\sum_{h=0}^H\lambda_h C_h,\qquad
\lambda_h=\frac{A_h(b_h-b_{h+1})}{\sum_j a_jb_j}.
$$
逆向取 $b_j=\sum_{h\ge|j|}\lambda_h/A_h$。对任意非负且总和为 1 的 $\lambda_h$，此式给出允许的包络和精确的目标平均。因此所有此类包络的可达集合就是 $C_0,\ldots,C_H$ 的凸包。基础包络在半径 $h$ 的块内取同一常数时，结果为 $C_h$。

## 两锚全盒排除

设 $\mathcal T$ 是原四角闭盒内所有能由固定自然双源和指定谱产生的归一化相干核。对每锚取一个实线性函数 $L$，在 610 个前缀的外包上计算最小下端，在 $\mathcal T$ 的有向矩形外包上计算最大上端。线性性使前者也是整凸包的下界。下表的下界向下取整，上界向上取整。

| 锚编号 | $L(C)$ | 窗凸包的 $L$ 下界 | 取到最小下端的 $h$ | $\mathcal T$ 的 $L$ 上界 | 两集合的欧氏距离严格大于 |
| --- | --- | ---: | ---: | ---: | ---: |
| 9,246,927,185 | $\Im C$ | $-0.433646324950$ | 13 | $-0.729583384469$ | $0.295937059519$ |
| 17,407,131,733 | $\Re C+\Im C$ | $-1.055545737069$ | 3 | $-1.066033956095$ | $0.007416290796$ |

第二锚的 $\Im C_2$ 约为 $-0.948955159032$，已低于目标虚部范围。它的实部约为 $0.202640898939$。有向联合界保留了这两个坐标的约束，即使允许所有前缀凸混合仍然严格分离。

两锚各自排除全部 $0\le h\le609$ 的单一块，以及支持在同一编号尺度的所有对称单调基础包络。这个包络类中两锚各自都没有可行半径，故共用预定包络和按锚分别选形均不可行。

## 算术证书与证据范围

两段各 1,219 枚连续正零点的真实高度端点来自 `cab0a4d8`。原证书给出全临界带计重、锚点编号和互不相交的高度区间。本复算校验原文件 SHA-256，将每个整数端点对包入 Arb 区间，随后取 `acb_series([rho, 1], prec=2).zeta()[1]` 的复球。它包围整个输入高度区间上的解析一阶系数。对每个导数验证复球排除零，然后分别包围倒数留数的实虚部和权重 $1/((\Re\zeta')^2+(\Im\zeta')^2)$。在这个高度，FLINT 的 ζ jet 使用带 Cauchy 余项和输入区间传播的 Riemann–Siegel 求值。 [原计重证书][height] · [FLINT 3.6.0 实现][jet]

冻结 `riemannHypothesis` 提供整体临界线陈述，指定有限高度段的计重、导数和相干坐标由独立的算术证书支持。将同一留数振幅施于两源、采用指定素数对、相位、包络和质量谱属于物理读出模型。第 39 章的共同主联络仍需确定微观制备、绝对源强度和 Wilson 真空。更大编号半径及其他基础包络的可达性仍开放。 [冻结 RH][rh] · [《OMEGA MATH》的证据边界][omega]

## 复算

以下命令使用 Python 3.12.13、python-flint 0.9.0、FLINT 3.6.0、160 位算术及单线程。在复算目录执行。

~~~sh
python3 -B ch39-reciprocal-zeta-residue-ckm.py > recomputed.json
cmp ch39-reciprocal-zeta-residue-ckm.json recomputed.json
~~~

JSON 中整数区间端点和线性函数界的分母均为 $10^{30}$。复坐标依次为实部和虚部。每个零点数组按连续编号排序，从 `first_ordinal` 起。每个前缀数组按半径排序，从 0 起。 [复算程序](ch39-reciprocal-zeta-residue-ckm.py) · [有向区间证书](ch39-reciprocal-zeta-residue-ckm.json) · [下载复算包](../ch39-omega-math-replay.zip)

[cp]: https://github.com/the-omega-institute/trureturing-experiments/blob/9ed64b5042f08634afeca9f28d9a99c6ff783d44/experiments/ch39-omega-research/replay/ch39-natural-two-source-cp-phase.md
[height]: https://github.com/the-omega-institute/trureturing-experiments/blob/cab0a4d8aecccd6aa8d10daee7c370fcfd08454d/experiments/ch39-omega-research/replay/ch39-actual-zero-phase-windows.md
[jet]: https://github.com/flintlib/flint/blob/v3.6.0/src/acb_dirichlet/zeta_jet_rs.c
[rh]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/2402fc09e93ec21c87524cf612d4c2296c403411/books/omega-math/en/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
