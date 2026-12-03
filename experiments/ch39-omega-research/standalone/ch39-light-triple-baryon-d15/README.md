# 维数十五的三重重子算符

在只有标准模型轻场、且保持所选重子三重性的四维 EFT 中，最低维的局域重子数违背有九种场组成。三代的 \((\Delta B,\Delta L)=(3,1)\) 部门共有 **880,335** 个独立复算符方向，另有共轭部门。证据是场组成的书面推导、整数特征标计算及两套独立的精确复算方法。已有记录给出维数下界、达到该下界的例子和 \(B-L\) 守恒的维数十八见证。这里计算各场组成的全部独立收缩重数。[既有结果][prior] · [源荷表][charges]

## 场组成

用 \(Q,L\) 表示左手夸克和轻子双重态，用 \(U=(u^c)^\dagger,D=(d^c)^\dagger,E=(e^c)^\dagger\) 表示右手单态。表中的 \(\Delta B,\Delta L\) 是多项式的荷。取 \(\Delta B=3\)。九个净夸克和洛伦兹标量的偶费米数要求至少十个外尔场。在维数十五，唯一可能是九个 \(Q,U,D\) 和一个轻子。十个夸克或反夸克的净数是偶数。额外导数、Higgs 或场强均会提高维数。

设 \(q,u,d\) 为三个夸克重数。总 \(6Y\) 为 \(q+4u-2d+y_\ell=3q+6u-18+y_\ell\)。对 \(L,L^\dagger,E,E^\dagger\)，\(y_\ell\) 分别是 \(-3,3,-6,6\)。两个洛伦兹旋量因子的基本表示数各须为偶。对 \(L,L^\dagger\)，超荷条件迫使 \(q\) 为奇数，只有 \(L\) 满足无点旋量的偶数条件。对 \(E,E^\dagger\)，它迫使 \(q\) 为偶数，只有 \(E\) 满足该条件。弱中心的偶数条件随之成立。剩余的非负整数解恰为表中九行。

| 轻子 | \(q\) | \(u\) | \(d\) | 一代 | 两代 | 三代 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| \(L\) | 1 | 3 | 5 | 1 | 928 | 50,841 |
| \(L\) | 3 | 2 | 4 | 4 | 3,188 | 177,093 |
| \(L\) | 5 | 1 | 3 | 3 | 3,024 | 173,259 |
| \(L\) | 7 | 0 | 2 | 1 | 844 | 48,222 |
| \(E\) | 0 | 4 | 5 | 1 | 700 | 38,151 |
| \(E\) | 2 | 3 | 4 | 3 | 2,300 | 125,685 |
| \(E\) | 4 | 2 | 3 | 2 | 2,896 | 170,586 |
| \(E\) | 6 | 1 | 2 | 1 | 1,424 | 84,564 |
| \(E\) | 8 | 0 | 1 | 0 | 192 | 11,934 |
| 合计 | | | | **16** | **15,496** | **880,335** |

计数含味指标及所有独立色、弱和旋量收缩，取复线性维数。场恒等式与 Grassmann 反对称性已计入。按典范维数和通常 SMEFT 方程约化，分部积分须有维数十四、同荷的玻色流，至少十个费米场已超出预算。含一个费米运动方程的同荷项若能给十个费米场，至少为 \(5/2+9(3/2)=16\)。玻色运动方程同样无法在维数十五消去任何方向。共轭部门的维数相同，对应 \((-3,-1)\)。表仅用最小标准模型场表。

## 特征标

对 \(n\) 代，令 \(C=\mathbb C^3\) 为色基本表示，\(W\) 为弱基本表示，\(S_\pm\) 为复化洛伦兹群两个旋量表示，\(J=\mathbb C^n\) 记录任意味。令 \(V_Q=C\otimes W\otimes S_+\otimes J\)，\(V_U,V_D=C\otimes S_-\otimes J\)。相应轻子表示分别为 \(W\otimes S_+\otimes J\) 或 \(S_-\otimes J\)。独立多项式数为
\[
\dim\left(\Lambda^q V_Q\otimes\Lambda^u V_U\otimes
\Lambda^d V_D\otimes V_\ell\right)^{SU(3)\times SU(2)_W\times SU(2)_+\times SU(2)_-}.
\]
洛伦兹计数可用两个紧致 \(SU(2)\) 因子，因为它们与复化旋量代数有同样的不变张量。整数权中的每一项记录三个色槽占用数和两倍弱、旋量权。外幂的特征标是 \([t^m]\prod_\lambda(1+te^\lambda)^{m_\lambda}\)，其中 \(m_\lambda\) 是该场权的重数。通过分组的二项展开计算，并用外幂的 Newton 恒等式逐项复核。

对每个 \(SU(2)\)，用权 \(j\) 的重数减权 \(j+2\) 的重数，得到最高权 \(j\) 的重数。目标是与唯一轻子张量配成单态的表示。九个色基本表示的 \(SU(3)\) 单态对应 \(U(3)\) 的 \(\det^3\)。用 \(\rho=(2,1,0)\) 的交替和读取
\[
\sum_{\sigma\in S_3}\operatorname{sgn}(\sigma)\,
[x^{(3,3,3)+\rho-\sigma\rho}]\chi(x).
\]
第二套投影用各因子的 Weyl 分母模平方做环面常数项，并除以 \(6\cdot 2^3\)。程序逐行要求两个结果相等，另检查每个外幂特征标在单位元取值等于相应二项系数。Hilbert 级数文献给出了同类计数框架。[Hilbert 级数][hilbert] · [算符维数的荷奇偶关系][kobach]

三代的每一行均为 \(\Delta(B-L)=2\)。表中方向在第三问的规范与三重性约束下可写。其 Wilson 系数、强子矩阵元、微观理论中的量子三重性，以及四问共同的动力学匹配仍需推导。[原四问][questions]

## 复算

在仓库根目录运行，使用 Python 3.12 标准库。程序逐字节重建 JSON 证书。

~~~sh
set -o pipefail
lab=experiments/ch39-omega-research/standalone/ch39-light-triple-baryon-d15
python3 -B "$lab/replay.py" | diff -u "$lab/certificate.json" -
~~~

[prior]: https://github.com/the-omega-institute/trureturing-experiments/blob/7badc8183762647835a77b384e02cd71df8c2822/experiments/ch39-omega-research/replay/%CE%A9%E5%A4%8D%E7%AE%97%E8%AF%B4%E6%98%8E.md#%E9%87%8D%E5%AD%90%E4%B8%89%E9%87%8D%E6%80%A7%E5%85%81%E8%AE%B8%E7%9A%84%E6%9C%80%E5%B0%8F%E9%87%8D%E5%AD%90%E6%95%B0%E7%A0%B4%E5%9D%8F%E7%AE%97%E7%AC%A6
[charges]: https://github.com/the-omega-institute/trureturing-experiments/blob/7badc8183762647835a77b384e02cd71df8c2822/experiments/ch39-omega-research/replay/ch39-geometric-baryon-triality.md
[hilbert]: https://arxiv.org/abs/1512.03433v2
[kobach]: https://arxiv.org/abs/1604.05726v1
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
