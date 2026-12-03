# 原 Wilson 味真空所需的高圈份额与指数尾界

**模型内书面证明与 Arb 区间证书。** 固定十九点贝伦德球壳、原两只钟、529 个三角面及原三星辐边软化。考察加性 Wilson 作用，同一组归一非负绕行权 $w_k$ 用于每个正零点高度。目标为 $t_*=(-0.01046,,-0.01046+d)$，其中 $d$ 为第 11661 枚实际黎曼零点在原 724、804 双钟上的主值相位差，约为 $0.14965576381076885$ 弧度。六个参考味面的相位按整数标签成共轭对，所以味读数是 $\cos(x-y)$ 的正倍数，此处取 $x-y=-d$ 支。全局比较在整个双钟环面上进行，允许能量并列。第 11661 枚提供参考味读数，目标双角由此读数与指定的 $x_*$ 共同定义。[原目标与对偶][original] · [原钟与壳几何][geometry] · [六面读数][flavor] · [专著第 13 章][book]

## 重放第 105 阶的必要条件

用原归一化 $w_k=a_k/\sum_j a_j$，其中 $a_k\ge0$ 且分母正且有限。记单位辐边的第 $k$ 项为 $E_k^0$，六个带钟软化面的贡献为 $B_k$。略去与角无关的项后，软化量为 $\delta$ 时的作用是 $\sum_k w_k(E_k^0-\delta B_k)$。原 $\delta(\gamma)$ 形如正的常数除以 $\gamma^2+c_0$。实际正零点高度无界，且至少给出两个不同的 $\delta$。如果 $t_*$ 在每个这样的高度全局取小，则单位辐边极限也满足全局比较，并且在两个高度的驻点方程相减后
\[
\sum_k w_k\nabla E_k^0(t_*)=\sum_k w_k\nabla B_k(t_*)=0.
\]
有限支撑自动满足所需收敛性。全阶版本只需 $\sum_k k w_k<\infty$，因为能量项一致有界，梯度项一致为 $O(k)$。[原作用与辐边][action] · [原跨高度证书][original]

用原源码的四个网格竞争点 $z_j$、正乘子 $b_j$ 及四分量乘子 $v$，定义
\[
 D_k=\mathbf 1_{k=105}
 +\sum_j b_j\big(E_k^0(t_*)-E_k^0(z_j)\big)
 -v\cdot\big(\nabla E_k^0(t_*),\nabla B_k(t_*)\big).
\]
必要条件为 $\sum_k w_kD_k\le w_{105}$。独立复算用整数球壳逐面重建作用，发现 $1\le k\le105$ 的最小 $D_k$ 在 $k=32$，落在 $(0.0686743023139,0.0686743023141)$。因此只要 $w_k=0$ 对所有 $k>105$ 成立，就**严格**需要 $w_{105}>0.068674$。支撑无需充满前 105 阶。此必要条件已公开。原 14 项见证在该目标处先固定九项，再用归一化和四条驻点方程解五项，给出的是选定味目标后的系数。[原对偶与见证][original] · [已有结果的书面记录][prior]

若 $w_1\ge\cdots\ge w_{105}$，则 $105w_{105}\le1$。上界 $1/105\simeq0.009523809524$ 恰由均匀前缀达到。若 $kw_k$ 非增，逐项有 $w_k\ge105w_{105}/k$，故锐上界为 $1/(105H_{105})\simeq0.001818933574$，等号权为 $w_k=1/(kH_{105})$，其中 $H_{105}=\sum_{k=1}^{105}1/k$。非负混合和共同归一化保持这些不等式。例如正标量传输矩 $a_k=\int_{[0,1]}r^k\,d\mu(r)$ 属于第一类，并带有对数展开因子 $1/k$ 的正混合 $a_k=k^{-1}\int_{[0,1]}r^k\,d\mu(r)$ 属于第二类。有限截断已排除这两类对原真空的解释，对积分中具体传播率与质量无须赋值。专著已有对全阶单调律的更一般排除。[已有全阶单调证书][monotone] · [专著第 13.3 节][book-monotone]

## 用同一对偶控制非单调尾部

三个带钟频率 $(1,0),(0,1),(1,-1)$ 上分别有 42、42、12 个面，其中软化面数为 3、3、0。单面硬作用差的绝对值至多 2。方向 $f$ 上的单面梯度与乘子配对后，绝对值至多 $k|f\cdot v_0|$，软化梯度同理，用 $v_1$。因此每个 $k>105$ 都满足
\[
 |D_k|\le A+Bk,\qquad A=68.70588245568,\quad B=0.70663183503.
\]
例如令 $M_0=\sum_{k>105} w_k$、$M_1=\sum_{k>105} k w_k$。当 $M_0<1$ 时，原对偶已强迫
\[
 w_{105}>0.068674(1-M_0)-AM_0-BM_1.
\]
第一矩可控制高阶梯度，允许尾部有无限多个非零项。

令 $c=0.068674$、$t=w_{105}$。以下两种各自充分的条件排除全阶真空。$s_k$ 在一行内对所有正整数 $k$ 取同一公式。

| $s_k$ | 全部前缀要求 $1\le k\le105$ | 全部尾部要求 $k>105$ | $\sum_{k\le105}s_k(D_k-c)$ | $\sum_{k>105}s_k\rho^{k-105}(c-D_k)_+$ |
|---|---|---|---|---|
| $1$ | $w_k\ge t$ | $w_k\le t(24/25)^{k-105}$ | $>466$ | $<455$ |
| $105/k$ | $w_k\ge105t/k$ | $w_k\le(105t/k)(99/100)^{k-105}$ | $>1496$ | $<839$ |

在前缀中 $D_k-c>0$，故前缀超额至少为表中第四列乘 $t$。尾部负项至多为第五列乘 $t$。归一化给出 $\sum_k w_k D_k\ge c+(P-L)t$，其中 $P,L$ 为表中两列的和式。两行均满足 $P-L>1$，与 $\sum_k w_kD_k\le t$ 矛盾。条件只逐项比较 $w_k$ 与第 105 阶或其指数包络，域内可有非单调前缀和非单调尾部。正传输混合若所有传播率 $r\le\rho$，也满足相应包络。

两行皆用 Arb 复算 $1\le k\le2048$。$2048$ 是逐项计算的末阶。余尾起于 $m=2049$，由有理数公式
\[
 \sum_{k\ge m}\rho^{k-105}=\frac{\rho^{m-105}}{1-\rho}=Q,\qquad
 \sum_{k\ge m}k\rho^{k-105}=Q\left(m+\frac{\rho}{1-\rho}\right)
\]
给出质量和第一矩。余下的第五列贡献至多为 $s_m Q[c+A+B(m+\rho/(1-\rho))]$，两行分别小于 $1.32\times10^{-30}$ 与 $2.67\times10^{-5}$。故全阶结论没有绕数上限。[独立复算程序][replay]

## 适用范围与复算

这项排除约束第三问中的味真空选择，也约束把这个固定味真空放进四问共同作用的方案。尚需从同一微观作用导出实际绕行权，并核对该作用对应的规范与希格斯读出、相互作用手征世代、质量与质子保护、以及自旋二引力与宇宙学常数。带秩或自旋扭转的环路只有在导出相应非负系数和包络之后才适用。所引“正绕行真空”报告讨论另一个邻壁正能量极小，采用一次径向系数标定。[四问与联合验收](https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/omega-unification/en/README.md#01-origin-of-the-four-questions-and-the-scientific-weight-of-04) · [邻壁正能量模型][radial]

用 Python 3.12 与 python-flint 0.9.0 在源码目录或复算包解压目录执行以下命令。程序从整数壳、原钟定义和固定对偶有理数重建逐面量，独立调用 Arb 包围编号零点及三角函数。书面恒等式、锐界和无穷尾界由上文推导。实验来源固定为 `fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8`，原对偶脚本的 SHA-256 为 `37b60842538835134a5c4179b6929876e99590d5714c2cb5f6c86f4ba7e35a17`。

```sh
python3 -B ch39-positive-transfer-winding-tail.py
```

[original]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-height-independent-flavor-vacuum.py
[action]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-mincut-global-winding.py
[geometry]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-arc-relative-determinant.py
[flavor]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-chiral-neutral-flavor-phase.py
[prior]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/%CE%A9%E5%A4%8D%E7%AE%97%E8%AF%B4%E6%98%8E.md#L17617
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-positive-winding-vacuum.md
[monotone]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-monotone-winding-action.py
[book]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/omega-unification/en/ch13-winding-ladder-and-joint-vacuum.md
[book-monotone]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/omega-unification/en/ch13-winding-ladder-and-joint-vacuum.md#133-monotone-weight-and-native-autocorrelation-exclusions
[replay]: ch39-positive-transfer-winding-tail.py
