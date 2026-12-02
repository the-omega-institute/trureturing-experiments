# 实际黎曼零点的对称单调窗与 CKM 相干核

固定两枚自然双源见证 $(n,p,q)=(9246927185,29,443),(17407131733,31,389)$。在各自的实际锚点，所有支持于相对编号 $[-609,609]$ 的非负、左右对称、随离锚距离不增的窗，都与原 1 TeV 闭盒的完整 CKM 相容相干核严格分离。对窗口相位取反仍严格分离。 [原全盒重构][cp]

## 定向相位和凸包

固定自然源 $S_{jr}=r^{-j(1/2+i\gamma_n)}$、$r\in\{p,q\}$，指数按 $(2,1,0)$ 分配给 PDG 的 $u,c,t$ 行。每个编号偏移贡献两源的锚定相位 $e^{-i(\gamma_{n+j}-\gamma_n)\log r}$。计算 $u_j u_j^\dagger$ 的 $pq$ 元时，第二个分量取共轭，因此归一后
$$
z_j=\exp\!\left(i(\gamma_{n+j}-\gamma_n)\log(q/p)\right),\qquad z_0=1.
$$
两个正源强度从 $K_{pq}/\sqrt{K_{pp}K_{qq}}$ 约去。翻转指数号则得到 $\overline z_j$，而锚点规范 $S_{0p}=S_{0q}=1$ 固定，模型没有额外的整体相位。若窗口和目标共用相反的定向约定，两边同时共轭，欧氏距离保持。

令 $C_h=(2h+1)^{-1}\sum_{j=-h}^{h}z_j$，$H=609$。把权重归一为 $\sum_{j=-H}^H w_j=1$，令 $w_{H+1}=0$ 且 $w_{-j}=w_j$。离散 Abel 恒等式给出
$$
\sum_{j=-H}^H w_j z_j
=\sum_{h=0}^H \lambda_h C_h,\qquad
\lambda_h=(2h+1)(w_h-w_{h+1})\ge0,\qquad
\sum_{h=0}^H \lambda_h=1.
$$
反向取 $w_j=\sum_{h=|j|}^H\lambda_h/(2h+1)$ 即恢复一组这样的窗。因此可达集恰为全部 610 个 $C_h$ 的凸包。等式只使用序号对称性，左右实际高度差可不同。$C_0=1$ 精确落在实轴。

## 有限计重与有向极值

程序用 python-flint 的 `acb.zeta_zeros(n-609,1219)` 直接获得每组连续正零点的 Arb 盒。每个盒在临界线上，且相邻高度盒严格分离。四个精确二进点的 `arb.zeta_nzeros` 返回全临界带计重 $N(t)$。整段两端之间的计数差恰为 1,219，所以在这段内每个盒各含一枚单重零点，所有编号连续。锚两侧的计数差为一，锚高也落在原 CKM 的独立二进证书内。完整证书记录计重端点、全部高度盒、相邻高度差的统一正下界和每个前缀的复数外包。 [FLINT 的计重定义][flint] · [原锚高证书][cp]

| 锚编号 | 全段两端 $N(t)$ | 锚两侧 $N(t)$ | 整个凸包的虚部外包 | 虚部最小、最大对应的 $h$ | 最大 $\lvert\Im C_h\rvert$ |
| --- | --- | --- | --- | --- | --- |
| 9,246,927,185 | 9,246,926,575 → 9,246,927,794 | 9,246,927,184 → 9,246,927,185 | $[-0.128188672385,\ 0.102917649872]$ | $5,1$ | $0.128188672385$（向上取整），$h=5$ |
| 17,407,131,733 | 17,407,131,123 → 17,407,132,342 | 17,407,131,732 → 17,407,131,733 | $[-0.199652571447,\ 0.025671159940]$ | $5,10$ | $0.199652571447$（向上取整），$h=5$ |

证书用各极值前缀与其余前缀分离的虚部区间核验唯一性。另把全部 2,438 个带编号高度与 LMFDB 的 Platt 数据核对，两者的高度差均小于 $2\times10^{-30}$。 [第一段][platt-a] · [第二段][platt-b]负号的凸包虚部由正号的区间 $[l,u]$ 精确反射为 $[-u,-l]$。中心十九枚等权窗给出以下显示近似值，证书保留向外取整的区间。

| 锚编号 | $C_9$ |
| --- | --- |
| 9,246,927,185 | $0.077188960271729283445580+0.031278663397188197366900i$ |
| 17,407,131,733 | $0.098242193371464394806676+0.024743007853763588119256i$ |

## 到完整 CKM 相容集的距离

沿用 [9ed64b50][cp] 的正 $\delta$ 支、平方质量谱 $(0,1/2500,1)$ 和 1 TeV 四角闭盒。记 $\mathcal T$ 为该盒内所有相容核的归一化复数 $K_{pq}/\sqrt{K_{pp}K_{qq}}$。源常数项皆为 1，因此原证书的有向虚部就是此坐标的虚部。以原证书的 $K_{pp},K_{qq},\Re K_{pq}$ 的全盒区间，再包围归一化实部。实部为负，对角元为正，实部分子、对角乘积均取各自上端即给出实部上界。

对每种窗口取向和每组锚，取下表所列有理法向 $(a,b)$。在全部 610 个前缀盒上取 $a\Re C+b\Im C$ 的最小下端，在 $\mathcal T$ 上取同一表达式的上界。两界之差除以 $\sqrt{a^2+b^2}$，由柯西–施瓦茨不等式给出两集合的欧氏距离下界。上界取原全盒证书的一个相容内点，并在窗口凸包内使用表中的点。所有显示区间都朝外取整。

| 锚编号 | 相位指数号 | 分离线法向 $(a,b)$ | 到 $\mathcal T$ 的距离外包 | 距离上界的窗口点 |
| --- | --- | --- | --- | --- |
| 9,246,927,185 | $+$ | $(0,1)$ | $[0.601394712084,\ 0.606480254956]$ | $(C_0+99C_5)/100$ |
| 9,246,927,185 | $-$ | $(5,22)$ | $[0.700953075896,\ 0.702368045162]$ | $\overline C_{37}$ |
| 17,407,131,733 | $+$ | $(1,2)$ | $[0.456458158909,\ 0.462560724195]$ | $C_5$ |
| 17,407,131,733 | $-$ | $(2,3)$ | $[0.738682843151,\ 0.746207784783]$ | $\overline C_{111}$ |

即使对每锚任取正、负号窗口的凸混合，$\lvert\Im C\rvert$ 仍分别小于 $0.128188672385$ 和 $0.199652571447$。原全盒证书的虚部上端分别低于 $-0.729583384469$ 和 $-0.609205762855$，纯虚部分离依然成立。

## 证据范围和复算

冻结定理 `riemannHypothesis` 给出全体非平凡零点的临界线位置。上述计重、高度和相位区间是独立的有限算术证书。固定自然双源、锚定相位、对称单调窗和指定质量谱属于物理读出模型的输入。在这个模型中，实际零点间距的不均匀性产生的有向相干量不足以补 CKM 的 CP 缺口。另一个公开的七零点构造允许逐态选择不对称权重，能覆盖完整相容盒。共同物理作用推导出的素数对、逐态权重、源强度和 Wilson 真空选择仍待确定。 [冻结 RH][rh] · [《OMEGA MATH》的证据边界][omega] · [七零点构造][adjacent]

在复算目录用 Python 3.12、python-flint 0.9.0 和 FLINT 3.6.0，160 位 Arb 算术。JSON 中十进端点的分母是 $10^{30}$，计重点的分母是 $2^{32}$。坐标区间均按实部、虚部排列。运行会重新隔离两段实际零点并核对全临界带计重。

~~~sh
python3 -B ch39-actual-zero-phase-windows.py > recomputed.json
cmp ch39-actual-zero-phase-windows.json recomputed.json
~~~

[复算源码](ch39-actual-zero-phase-windows.py) · [完整区间证书](ch39-actual-zero-phase-windows.json) · [下载复算包](../ch39-omega-math-replay.zip)

[cp]: https://github.com/the-omega-institute/trureturing-experiments/blob/9ed64b5042f08634afeca9f28d9a99c6ff783d44/experiments/ch39-omega-research/replay/ch39-natural-two-source-cp-phase.md
[adjacent]: https://github.com/the-omega-institute/trureturing-experiments/blob/73cd2502654e2a61155e2048a3b48f486d18028f/experiments/ch39-omega-research/replay/ch39-adjacent-zero-coherent-kernel.md
[flint]: https://flintlib.org/doc/acb_dirichlet.html#c.acb_dirichlet_zeta_nzeros
[rh]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/2402fc09e93ec21c87524cf612d4c2296c403411/books/omega-math/en/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[platt-a]: https://www.lmfdb.org/zeros/zeta/list?N=9246926576&limit=1219&format=plain
[platt-b]: https://www.lmfdb.org/zeros/zeta/list?N=17407131124&limit=1219&format=plain
