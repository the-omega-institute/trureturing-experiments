# 高度十亿以内的实际零点无法命中已定位的规范三元组根

取第 99,596 与第 4,194,321 枚正虚部零点为两个靶点，第一参考固定为第 132 枚，第一反馈强度固定为 $0.77845$。在原始镜像 $12+1$ 塔及九味流的已认证局部解中，第二参考取连续双钟相位时，两组能精确共用阈值 $w$、对数能标 $L$ 和逆耦合 $\alpha_\star^{-1}$。若第二参考改用实际零点，任何 $0<\gamma\le 10^9$ 的零点纵坐标都无法产生这个根所需的钟相位。这个高度界约为原先 230 万的 435 倍。结论覆盖固定连续解及产生相同双倍相位的周期平移。别处的解和改变第一参考或强度后的精确匹配仍开放。[局部解、模型假设及根的唯一性](https://github.com/the-omega-institute/trureturing-experiments/blob/6389f53789bf6c134d7a56dc4dbccfd5ea3fc121/experiments/ch39-omega-research/replay/ch39-two-target-full-gauge-triple-reference-domain.md)

## 两个相位把候选高度压到 13 段

写 $\theta_d=\arccos(1-d/1734)$，$\nu_1=(\theta_{724}-\theta_{244})/\pi$，$\nu_2=(\theta_{804}-\theta_{244})/\pi$，$r=\nu_2/\nu_1$。相位以原双钟的周数计。已定位的根满足

$$
u\in[0.145000178688,0.145000188616],\qquad
v\in[0.381711389738,0.381711424546].
$$

输运读双倍相位。若高度 $\gamma$ 命中根，必有整数 $k,\ell$ 满足

$$
\gamma=(k+2u)/\nu_1,\qquad \ell=r k+2(ru-v).
$$

由 $0<2u<1$ 及高度上界，取 $0\le k\le K=\lceil10^9\nu_1\rceil=131178049$ 已覆盖所有可能。令 $D=10^{40}$，$p=\lfloor Dr\rfloor$，$h=2(ru-v)$。脚本用 200 位 Arb 区间给出 $h$ 的包围 $[h_-,h_+]$。取 $B_-=\lfloor D h_-\rfloor-1$、$B_+=\lceil D h_+\rceil+K+1$，便有

$$
pk+B_-\le D\ell\le pk+B_+ .
$$

这是对整个根角矩形向外放宽的必要条件。区间宽度小于 $D$，每个 $k$ 至多贡献一个 $\ell$。前 $n$ 个绕行的候选数因此等于

$$
\sum_{0\le k<n}
\left(\left\lfloor\frac{pk+B_+}{D}\right\rfloor-
      \left\lfloor\frac{pk+B_- -1}{D}\right\rfloor\right).
$$

脚本用整数欧几里得算法计算两项地板和，再按前缀计数定位每个候选。逐项复算则从 $B_+\bmod D$ 开始，每步加 $p\bmod D$ 再取余，当且仅当余数至多 $B_+-B_-$ 时记录该绕行。遍历全部 131,178,050 项与地板和给出相同的 13 个编号。第一项为 $k=1993971$，其高度约为 15,200,495.187，最后一项为 $k=129943404$，高度约为 990,588,029.728。以下复算输出全部 13 项的精确二进制有理端点。[整数筛选及完整遍历](ch39-billion-height-actual-reference-exclusion.py)

## 全临界带的实际零点计数

对每个候选 $k$，把 $(k+2u)/\nu_1$ 的整个区间严格放进两个分母为 $2^{24}$ 的有理高度之间。对左、右端分别用 Arb 的零点计数函数计算 $N(T)$，按重数计入所有正虚部非平凡零点。每个端点都返回可唯一确定的整数，13 段中每段的左右计数均相等。第一段两端均为 33,140,994，最后一段两端均为 2,818,265,517。候选高度严格处于端点之间，故每一段都排除了实际纵坐标。这个有限排除使用全临界带计数，可以独立于 RH 复核。实际参考角逼近连续根的等分布结论与这里的有限高度排除相容。[Arb 零点计数](https://flintlib.org/doc/acb_dirichlet.html) · [双钟等分布的适用条件](ch39-dilated-zero-phase-independence.md)

## 从公开实验仓库复算

在仓库根目录使用 Python 3.12 与 python-flint 0.9.0。程序核对已发布相位区间的源文哈希。两种命令给出逐字节相同的 JSON，依次记录每个候选的绕行编号、左右高度分子及左右计数。

~~~sh
python3 -B experiments/ch39-omega-research/replay/ch39-billion-height-actual-reference-exclusion.py
python3 -B experiments/ch39-omega-research/replay/ch39-billion-height-actual-reference-exclusion.py --exhaustive
~~~
