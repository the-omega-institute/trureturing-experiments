# 球壳的模 37 三循环与涡旋指标

十九点球壳的 135 条无向边中，37 是唯一一个有理素数，其本原 Berry 范数的奇赋值支撑恰为六条平方弦长 804 的边。对三个已有的素数活跃能级 \(11,17,19\)，模 37 的十二次幂依次为 \(1,26,10\)。在九维活跃空间上加上 \(R=B^{12}\) 的有限域条件，恰留下三个不同三循环特征的一维空间。升到特征零后，它们的角色与施加自由三阶平移等变性的涡旋指标一致。证据为固定有限模型中的书面证明与精确整数证书。[原球壳][shell] · [36 窗的活跃能级][transfer] · [三循环协变性][cycle]

## 球壳范数的唯一性

沿用原连接的本原整数对 \((u,v)\)，即 Berry 因子在单位化前的代表 \(u+i\sqrt3\,v\)，其中 \(\gcd(u,v)=1\)。反向边取共轭，故范数 \(N=u^2+3v^2\) 在无向边上定义。复算器逐边试除本原范数，储存每个出现过的素数对应的无向边集合 \(\{e:\nu_\ell(N_e)\text{ 为奇数}\}\)。当试除数的平方大于剩余因子时，若剩余因子大于一，它必为素数。未出现过的素数在所有边上的赋值都为零，而目标集合非空。804 弦的六个范数同为 \(4773=3\cdot37\cdot43\)。3 和 43 也在其他弦类上出现奇赋值，因此恰有 37 的集合等于目标边集。[完整弦长、范数与因式分解](ch39-prime37-regular.json)

## 模 37 算子

在删去极点 \((17,17,17)\) 后的 18 维空间，以 \(B\) 表示保留全图度数的中性接地拉普拉斯。取 \(g(x,y,z)=(y,z,x)\)，约定 \(R e_s=e_{g(s)}\)。整数核对给出 \(R^3=I\) 和 \(RB=BR\)。先由固定的 36 窗证书读出三个活跃素数，再在 \(\mathbb F_{37}\) 中构造 \(W=\bigoplus_{p=11,17,19}\ker(B-pI)\)。高斯消元给每个 \(B\) 本征空间维数三，且与 \(R\) 的三条特征 \(1,10,26\) 各相交于一维。有限域乘法群阶为 36，因此十二次幂落在三次单位根群。

| \(p\) | \(p^{12}\bmod37\) | \(R-B^{12}\) 在该 \(B\) 能级的特征值 |
| --- | --- | --- |
| 11 | 1 | 0、9、25 |
| 17 | 26 | 0、12、21 |
| 19 | 10 | 0、16、28 |

每个差分特征值在该行出现一次。限制到 \(W\) 后零值重数三，其余六值各一次，秩为六。直接对全 18 维做同一消元给秩 13、核维数五，所以三条匹配线的结论依赖活跃空间限制。原 36 窗证书的秩 18 是双向跃迁算子在矩阵空间上的秩。这里的差分算子作用在站点向量上。[原跃迁算子的定义][transfer] · [模 37 消元](ch39-prime37-regular.py)

## 特征零提升与两种约定

设 \(\omega=(-1+i\sqrt3)/2\)，\(\mathcal O=\mathbb Z[\omega]\)，\(K=\mathbb Q(\omega)\)。两个约化映射 \(\omega\mapsto r\in\{26,10\}\) 的核是 37 上方的两个素理想 \((37,\omega-r)\)。它们因 \(t^2+t+1\) 在模 37 有两个互异根而分裂。分别约化 \(u+(1+2\omega)v\) 时，804 类的十二条有向边在两个素理想下各有六条消失，两个集合互为反向。按原升序地址，每个素理想消去其中三条边。因此有理范数判据没有给出全局的素理想选择。

令 \(f\) 为原球壳矩阵的无重根零化多项式，\(F_p=f/(t-p)\)。证书在整数矩阵上核对 \((B-pI)F_p(B)=0\)、\(\operatorname{tr}F_p(B)=3F_p(p)\)，且 \(F_p(p)\) 模 37 可逆。于是 \(F_p(B)/F_p(p)\) 在特征零给出秩三谱投影。对 \(\lambda=1,\omega,\omega^2\) 求
\[
v_{p,\lambda}=(I+\lambda^{-1}R+\lambda^{-2}R^2)F_p(B)e_j .
\]
证书给出 \(j\)，使该向量在两个素理想下约化均非零，并直接检验 \(Bv_{p,\lambda}=pv_{p,\lambda}\) 及 \(Rv_{p,\lambda}=\lambda v_{p,\lambda}\)。三个互异特征在特征零合计三维，所以每个 \((p,\lambda)\) 共同本征空间已经是一条线。其本原局部格的约化就是对应的有限域线。

固定 \(R\) 后，\(\omega\mapsto26\) 给出三个能级上的特征 \((1,\omega,\omega^2)\)，\(\omega\mapsto10\) 给出 \((1,\omega^2,\omega)\)。反转坐标三循环同样交换后两项，同时更换素理想与三循环方向则恢复原来的标记。各选择的角色都是 \((3,0,0)\)。这里提升的是三次单位根特征线。在 \(K\) 上保留普通整数幂 \(p^{12}\) 会使其大于 1，无法等于这些单位根。[提升证书](ch39-prime37-regular.json) · [原无重根零化多项式][cycle]

## 与第二、三问的关系

在固定涡旋背景和正手征约定下，已有普通指标 \(+3\) 及反手征谱隙。再假设所比较的 Dirac 问题带有覆盖自由三阶平移的真正 \(C_3\) 等变作用。则等变指标的非恒等元角色由等变 Lefschetz 公式在不动点集上求和，两项均为零。故等变指标是正则表示，借反手征谱隙也就是正手征核的表示。原先三个同角色且均属平凡表示的素数线角色为 \((3,3,3)\)。条件选择后的三条线复化后与涡旋核有抽象等变同构。逐线识别需要额外数据，角色无法确定物理映射。[涡旋普通指标与谱隙][vortex] · [等变固定点公式][lefschetz]

第二问得到一个条件性的角色匹配。还需从同一微观作用导出 \(R=B^{12}\) 的模 37 方程及其活跃空间、确定方向约定如何进入微观比较，并构造到连续涡旋的等变映射。把该同余作为微观方程是新的模型假设。第三问若继续要求上、下型汤川作用在同一三条互异特征线组成的左空间上且都保持 \(C_3\) 协变，则两个左 Gram 矩阵仍在共同的特征基底中对角，仍不能产生非零 CKM 型 CP。味层级、质子选择定则及第一、四问所需的物理量仍待推导。[协变汤川限制][cycle] · [原四问](../README.md#统一问题研究图谱)

## 复算

在公开下载包的解压目录或仓库的 `replay/` 目录用 Python 3.12 标准库运行。程序核对两个固定输入的 SHA-256。实际零点的 36 窗运算由上游证书负责，本次只读取其中的活跃能级。

~~~sh
python3 -B ch39-prime37-regular.py | diff - ch39-prime37-regular.json
~~~

[复算器](ch39-prime37-regular.py) · [整数证书](ch39-prime37-regular.json)

[shell]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-shell-clock-holonomy.py
[transfer]: https://github.com/the-omega-institute/trureturing-experiments/blob/0f66ffb57accee8b1a209ce261d3259de86f0de1/experiments/ch39-omega-research/replay/ch39-grounded-shell-prime-transitions.md
[cycle]: https://github.com/the-omega-institute/trureturing-experiments/blob/22dfb2e3a1553b338723d3cb5733745eda4dd248/experiments/ch39-omega-research/replay/ch39-grounded-triplet-cp.md
[vortex]: https://github.com/the-omega-institute/trureturing-experiments/blob/9714a9fd9f7e02b054158d6628d1c7b4eb93e60e/experiments/ch39-omega-research/replay/ch39-vortex-seven-chiral-kernels.md
[lefschetz]: https://doi.org/10.2307/1970694
