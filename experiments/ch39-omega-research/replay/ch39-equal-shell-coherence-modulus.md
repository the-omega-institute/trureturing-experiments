# 自由相位下的十九态壳相干模

固定第 9,246,927,185 枚正零点、素数 $(29,443)$、1 TeV CKM 四角闭盒及归一平方质量谱 $(0,1/2500,1)$。每壳的两源各有 $(7,6,6)$ 个三循环字符，所有配对等权。即使允许相干项乘任意单位复数，**最少需要四份完整十九态壳**。两套边缘可逐壳满足。对照第 17,407,131,733 枚和 $(31,389)$，一壳即有见证。

## CKM 全盒消元

沿用自然幂源 $S_{jp}=p^{-j(1/2+igamma_n)}$、$S_{jq}=q^{-j(1/2+igamma_n)}$，以 $j=(2,1,0)$ 排到 PDG 的 $u,c,t$ 行。令 $W$ 为 $S^\dagger$ 的单位核向量，$(U,M,T)$ 为它的三项模平方。相容的 CKM 轻列必须有这三项模平方。已公开的消元由 $|V_{ud}|^2=U$ 和 $|V_{td}|^2=T$ 恢复 $\theta_{12}$ 与正支 $\delta$，中间项由归一性恢复。自由坐标只剩 $(\theta_{23},\theta_{13})$。 [自然幂源及原见证][prior] · [全盒消元与重构][cp]

记 $G=V\operatorname{diag}(0,\rho,1)V^\dagger$、$\rho=1/2500$、$D_{ii}=W_i/V_{id}$、$L=(S^\dagger S)^{-1}S^\dagger$。相容点上，$D$ 是对角酉矩阵，$S L$ 投影到 $W^\perp$。因此唯一的核 $K=L D G D^\dagger L^\dagger$ 恢复 $S K S^\dagger=DGD^\dagger$，从而恢复全部四角及有向 $J$。把 $S$ 写成 $W^\perp$ 的标准正交基乘可逆二阶矩阵，取行列式便得 $\det K=\rho/\det(S^\dagger S)>0$。设 $C=K_{pq}/\sqrt{K_{pp}K_{qq}}$，则

$$
|C|^2=\frac{(\Re K_{pq})^2+(\Im K_{pq})^2}{K_{pp}K_{qq}}
=1-\frac{\rho}{\det(S^\dagger S)K_{pp}K_{qq}}.
$$

程序用 192 位 Arb 对两个表达式取交包围，交替二分两根闭自由轴。回推角的外包与目标盒不交时整格排除，其余格覆盖所有相容点，含边界。以下区间的端点严格包住相容值。

| 编号及素数 | 检查格 | 保留格 | 排除格 | 未决 | 全盒 $\lvert C\rvert^2$ |
| --- | ---: | ---: | ---: | ---: | --- |
| 9,246,927,185 · 29,443 | 615 | 290 | 18 | 0 | $(553/1000,72/125)$ |
| 17,407,131,733 · 31,389 | 99 | 40 | 10 | 0 | $(59/100,61/100)$ |

## 等权字符的最小壳数

用 $i,j\in\mathbb Z/3$ 标记两源字符，$B_{ij}$ 为配对数，$n_k=\sum_i B_{i,i+k}$。令 $N=19h$、$\omega=e^{2\pi i/3}$，未旋转的归一相干数为 $(n_0+n_1\omega+n_2\omega^2)/N$。乘任意单位复数后，它的模平方仍为 $Q/N^2$，其中 $Q=\sum_k n_k^2-n_0n_1-n_1n_2-n_2n_0$。有限起始素数幂只给原两列各乘一个非零复数，重标核后归一相干模保持不变。

程序枚举所有和为 $N$ 的有序非负整数三元组。另枚举行列边缘同为 $(7h,6h,6h)$ 的运输表。前两行各自遍历其整数分拆，第三行由列边缘唯一恢复。若第三行非负，其行和自动正确。

| 壳数 $h$ | 全部差计数三元组 | 有运输表的三元组 | 不加边缘时落入主例外包的 $Q$ | 加边缘后落入主例外包的 $Q$ |
| ---: | ---: | ---: | --- | --- |
| 1 | 210 | 70 | 无 | 无 |
| 2 | 780 | 258 | 无 | 无 |
| 3 | 1,711 | 565 | 1812、1839 | 无 |
| 4 | 3,003 | 991 | 3199、3211、3229、3253、3283、3319 | 3199、3211、3229、3253、3283、3319 |

一壳的 210 组差计数有 38 个不同半径。距离证书按 $Q$ 列出每个半径及其严格距离，包含未加边缘的候选。最接近外包的 $Q=211$。统一下界为平方模距离严格大于 $383/45125$，模距离严格大于 $0.005571206103481068$。二壳外包两侧的最近可运输分子为 793 和 841，统一除以 $38^2$。

三壳的两个半径来自 $(1,9,47)$、$(0,10,47)$ 各自的排列。相同边缘给出
$\sum_{ij}(j-i)B_{ij}=0$，故 $n_1+2n_2\equiv0\pmod3$，这里等价于 $n_1\equiv n_2\pmod3$。两组三元组各含三个不同的模三余数，因而所有排列均排除。

## 四壳精确见证

主例的四壳合计运输表为

$$
 B=\begin{pmatrix}
 25&0&3\\
 3&19&2\\
 0&5&19
 \end{pmatrix}.
$$

它是三份 $\operatorname{diag}(7,6,6)$ 加一份
$\begin{pmatrix}4&0&3\\3&1&2\\0&5&1\end{pmatrix}$。每份的两套边缘均为 $(7,6,6)$。差计数为 $(63,2,11)$，给出 $|C|^2=3253/5776$。

固定 $\theta_{13}=0.003762$，让 $\theta_{23}$ 沿闭线段 $[0.04234,0.04258]$ 变化。两端的 $|C|^2$ 分别约为 $0.565273773652901$ 和 $0.561266217574517$，程序用有向值验证它们严格夹住 $3253/5776$。64 个闭段验证四角始终严格在盒内，回推余弦严格在 $(-1,1)$，有向 $J>0$ 且 $K$ 正定。两端另外从重构 Gram 的谱投影与有向三边积读回质量谱及四角。连续性给出一个精确根。证书以异号二分将该根夹到宽度小于 $9\times10^{-13}$ 弧度的有理区间。相应四角约为

$$
(0.226293838487,\ 0.0424652776964,\ 0.003762,\ 1.12284577179).
$$

该点 $J\approx3.14452\times10^{-5}$，$\det K\approx0.0184991$。令 $C_0=(63+2\omega+11\omega^2)/76$。取整体旋转 $C/C_0$ 即逐点对齐相位。两源的正总体尺度 $\sqrt{K_{pp}}$ 与 $\sqrt{K_{qq}}$ 恢复核对角。各壳内所有配对仍等权。

对照组的单壳表为 $\begin{pmatrix}6&1&0\\0&5&1\\1&0&5\end{pmatrix}$，差计数 $(16,3,0)$，模平方 $217/361$。固定 $\theta_{13}=0.003778$，$\theta_{23}\in[0.04312,0.04316]$，端点模平方约为 $0.601163564462435$ 与 $0.600438265394748$。同一验证给出精确根、四角在窗内、$K$ 正定与 $J>0$。

## 算术与物理输入

《OMEGA MATH》所引冻结 RH 给出经典 $\zeta$ 非平凡零点的临界线位置。这里两枚指定编号的高度来自独立的全临界带计重、Hardy $Z$ 异号和二分证书，程序重新运行并核对公开高度盒。等权壳配对、两源边缘、正总体幅度、可自由取值的整体相位和物理 CKM 盒是本模型的输入。仍需从共同作用推出实际相对相位、配对与源尺度，并证明该作用选定同一物理窗口中的 Wilson 真空。 既有 609 等权路由证书还给出该主例的更低竞争角，排除了该路由下的全局最低。 [冻结 RH][rh] · [OMEGA MATH][omega] · [609 路由真空比较][vacuum]

## 复算

在本复算目录或下载包解压根目录使用 Python 3.12.13 和 python-flint 0.9.0。上游消元程序、数据及其依赖由摘要固定。输出中的 Arb 整数端点统一除以 $10^{18}$，高度盒另用二进指数，有理坐标与距离另记分数。

~~~sh
python3 -B ch39-equal-shell-coherence-modulus.py > recomputed.json
cmp ch39-equal-shell-coherence-modulus.json recomputed.json
~~~

[Arb 复算](ch39-equal-shell-coherence-modulus.py) · [有向区间、全部一壳距离及运输表](ch39-equal-shell-coherence-modulus.json) · [下载复算包](../ch39-omega-math-replay.zip)

[prior]: https://github.com/the-omega-institute/trureturing-experiments/blob/7e56b2badcf9f8fb7c4d29e04fce4e6067a36b33/experiments/ch39-omega-research/replay/ch39-natural-coherent-two-prime-five-zeros.md
[cp]: https://github.com/the-omega-institute/trureturing-experiments/blob/9ed64b5042f08634afeca9f28d9a99c6ff783d44/experiments/ch39-omega-research/replay/ch39-natural-two-source-cp-phase.md
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/2402fc09e93ec21c87524cf612d4c2296c403411/books/omega-math/en/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[vacuum]: https://github.com/the-omega-institute/trureturing-experiments/blob/2485dd6c1e547600bbec64e175627716af9ae35e/experiments/ch39-omega-research/replay/ch39-flavor-pair-609-vacuum.md
