# 十九态壳的五步置换与均匀 Gram 迹

固定自然双素数幂源、1 TeV 有向 CKM 四角闭盒与下型归一平方质量谱 $(0,1/2500,1)$。第 9,246,927,185 枚正零点配 $(29,443)$，第 17,407,131,733 枚配 $(31,389)$。即便允许任意整体相位，两个全盒都严格排除单份十九态上的普通置换迹。允许各份十九态独立选取置换时，抽象五阶作用的最小份数分别为 **13** 和 **7**。这两个最小值可由与原三坐标轮换对易的置换达到。 [原双源和有向盒][cp] · [原等权三字符全盒][coherence]

## 原壳与四环面的作用

原书明确给出壳上的三坐标轮换 $P$，其点置换是一个固定点 $(17,17,17)$ 加六个三循环，复表示重数为 $(7,6,6)$。Serre 模型的五步轮换 $R$ 循环置换标记四环面上的五条格步 $v_i$，并提升到秩二丛。该构造给出的是四环面及其丛上的作用。本文在十九态基上另检验抽象置换提升。此前的正五次角色结论允许逐候选任选五个正权，所得 $C=\sum_j w_j e^{2\pi ij/5}$ 覆盖正五边形内部。均匀置换迹的可达集合由循环中的固定点计数决定。 [十九点壳][shell] · [五步 Serre 作用][serre] · [正权五边形][pentagon]

若进一步要求置换保持原壳边及其平方弦长，原壳连非平凡的五阶置换都排除。枚举 $x^2+y^2+z^2=867$ 的全部非负整点，每个点按到所有点的边标签多重集分类，其中非边用独立标签。保留边阈值为 $804$。初级类大小为 $1,3,3,6,6$，而 $(13,13,23)$ 在一类三点内，所以任何五阶对称性都固定它。再按到该锚的边标签细分，得到三个单点类与八个二点类。五阶对称性在这些小类上都平凡。这个检验只用原几何的边标签。

## 固定点计数

令 $U,V$ 是同一 $N$ 态正交基上的置换矩阵，使用归一化均匀迹

$$
C=e^{i\phi}\operatorname{Tr}(U^\dagger V)/N .
$$

$U^\dagger V$ 的对角元为 $1$ 当且仅当该态由两只源送到同一点，其余为 $0$。所以 $N|C|=\#\operatorname{Fix}(V^{-1}U)$。对 $N\ge2$，可达值为 $0,1,\dots,N-2,N$。固定 $r\le N-2$ 点时，在余下点上取一个长 $N-r$ 的循环。恒等置换给 $r=N$。若 $U,V$ 是同一个五阶置换 $W$ 的不同幂，相对置换在所有五循环上均无固定点，故固定点数为 $N-5k$，其中 $k$ 为 $W$ 的五循环数。

在单份原三循环模型上，与 $P$ 对易的置换必固定极点，并交换六个三点轨道。一个被保留的三点轨道上只允许循环平移，故固定点数可取 $1,4,\dots,19$，全部可用独立的三循环平移实现。若相对置换还有精确五阶，它在六轨道上的动作必须含一条五循环，留下一个轨道。证明是轨道置换映射的核由六个三阶循环平移组成，没有五阶元素。在保留的轨道与极点上，五阶作用必须平凡。交换的十五个站恰分成三条五循环。因此，容许恒等相对作用时，该模型每块的固定点数集合是 $\{4,19\}$。例如把五个三点轨道依序交换，并保持每个轨道内部的坐标轮换位置，就得到三条五循环及四固定点。

## 全盒与最小份数

复算从两个原编号的全临界带计重端点及 Hardy $Z$ 异号重新包围高度。按原轻列消元只需覆盖闭矩形 $(\theta_{23},\theta_{13})$。回推的 $\theta_{12}$ 或 $\cos\delta$ 区间与原盒不交时排除整格。其余终止格取交并包围 $|C|^2$，使用直接相干式与原核行列式公式的交。两条自由轴上的子格都是闭格，共用有理中点。

| 编号 | 检查格 | 保留终止格 | 排除终止格 | 未决 | 平方模 $\lvert C\rvert^2$ 严格外包 |
| --- | ---: | ---: | ---: | ---: | --- |
| 9,246,927,185 | 707 | 335 | 19 | 0 | $(553/1000,1151/2000)$ |
| 17,407,131,733 | 119 | 47 | 13 | 0 | $(59/100,6093/10000)$ |

两个外包都严格介于 $(14/19)^2$ 与 $(15/19)^2$ 之间。对 $h$ 块独立置换的等权直和，固定点总数 $s$ 是 $h$ 个单块计数之和，平方模为 $s^2/(19h)^2$。下表用有理数枚举了所有更小的 $h$，并逐模式构造了首个命中的显式块置换。公共五阶生成元可在部分块上作用为恒等。也可逐块取同一个非平凡生成元，对需保留的块令 $U=V$，对两块参与五循环的块取 $U=W$、$V=W^2$。

| 每块相对置换 | 单块固定点集合 | 9,246,927,185 的最小 $(h,s)$ | 17,407,131,733 的最小 $(h,s)$ |
| --- | --- | --- | --- |
| 普通置换 | $0,\ldots,17,19$ | $(3,43)$ | $(3,44)$ |
| 与原 $C_3$ 对易 | $1,4,\ldots,19$ | $(5,71)$ | $(5,74)$ |
| 同一 $C_5$ 生成元的幂 | $4,9,14,19$ | $(13,187)$ | $(7,103)$ |
| 同一 $C_5$ 生成元的幂且与原 $C_3$ 对易 | $4,19$ | $(13,187)$ | $(7,103)$ |

更紧的上界在未要求 $C_3$ 对易时起作用。主例在 $h=12$、$s=173$ 的平方模 $29929/51984$ 和对照在 $h=6$、$s=89$ 的 $7921/12996$ 落入旧外包，严格高于各自新上界。若所有块复用同一对置换，归一化迹与单块相同，对任意 $h$ 都排除。若每块都要求非平凡的五阶相对置换，则单块至多固定 $14$ 点，平均仍至多 $14/19$。这也覆盖在每块都忠实且两源使用同一对不同幂的情形。

## 精确正见证

固定各行的有理 $\theta_{13}$，在 $\theta_{23}$ 的闭线段上回推另两角。每条线段由 64 个闭子段核验，四角始终严格在盒内，$\cos\delta$ 严格在 $(-1,1)$，$K$ 正定且有向 $J>0$。两端的平方模包围值与目标有严格异号，因此连续性给出精确命中。五阶两栏共用见证，每例均只有两块各移动十五点，其余块的相对置换为恒等。

| 编号 | 模式 | $\theta_{13}$ | $\theta_{23}$ 闭线段 | 目标 $\lvert C\rvert^2$ |
| --- | --- | ---: | --- | ---: |
| 9,246,927,185 | 普通 | $0.003811$ | $[0.04235,0.04259]$ | $1849/3249$ |
| 9,246,927,185 | 与 $C_3$ 对易 | $0.003710$ | $[0.04235,0.04256]$ | $5041/9025$ |
| 9,246,927,185 | 五阶 | $0.003842$ | $[0.04235,0.04259]$ | $34969/61009$ |
| 17,407,131,733 | 普通 | $0.003729$ | $[0.04312,0.04316]$ | $1936/3249$ |
| 17,407,131,733 | 与 $C_3$ 对易 | $0.003836$ | $[0.04313,0.04316]$ | $5476/9025$ |
| 17,407,131,733 | 五阶 | $0.003765$ | $[0.04312,0.04316]$ | $10609/17689$ |

在精确命中处取外部相位 $C/|C|$。两源各乘正尺度 $\sqrt{K_{pp}}$、$\sqrt{K_{qq}}$ 后恢复完整的复 Gram 核。报告保留根的有理区间、九项 CKM 模的端点重构与块置换的像表。

## 算术与物理边界

《OMEGA MATH》所引冻结 RH 给出经典 $\zeta$ 非平凡零点的临界线位置。两枚实际编号与高度、相位及 CKM 区间来自有限证书。均匀迹、固定双素数源、质量谱、整体相位自由和份数都是模型输入。长期统一问题仍缺同一物理作用对壳上味源、共同相位和实际 Wilson 真空的导出。若要求五步作用保留原壳的标记边，抽象直和正见证所用的活动块已经被壳几何排除。 [冻结 RH][rh] · [OMEGA MATH][omega] · [原统一问题][open]

在复算目录以 Python 3.12 和 python-flint 0.9.0 运行。Arb 使用 192 位、单线程。区间数据中按比例记录的端点统一除以 $10^{18}$。

~~~sh
python3 -B ch39-nineteen-shell-permutation-gram.py > recomputed.json
cmp ch39-nineteen-shell-permutation-gram.json recomputed.json
~~~

[复算程序](ch39-nineteen-shell-permutation-gram.py) · [有向区间与显式置换](ch39-nineteen-shell-permutation-gram.json) · [下载复算包](../ch39-omega-math-replay.zip)

[cp]: https://github.com/the-omega-institute/trureturing-experiments/blob/9ed64b5042f08634afeca9f28d9a99c6ff783d44/experiments/ch39-omega-research/replay/ch39-natural-two-source-cp-phase.md
[coherence]: https://github.com/the-omega-institute/trureturing-experiments/blob/108c71213fe882754597b611a0c937eb5942e412/experiments/ch39-omega-research/replay/ch39-equal-shell-coherence-modulus.md
[shell]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/omega-unification/zh/ch01-behrend-shell-and-frequencies.md
[serre]: https://github.com/the-omega-institute/trureturing-experiments/blob/61933acbd859d5edd5fb3411b8776de20a74ffd0/experiments/ch39-omega-research/replay/ch39-cyclic-serre-minimal-reduced-equivariant-charge.md
[pentagon]: https://github.com/the-omega-institute/trureturing-experiments/blob/36736632/experiments/ch39-omega-research/replay/ch39-nineteen-shell-source-coherence.md
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/2402fc09e93ec21c87524cf612d4c2296c403411/books/omega-math/en/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[open]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
