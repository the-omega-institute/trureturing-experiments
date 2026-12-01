# 五步三代构造的零点留出评分

按重数编号的第 2–257 枚实际正零点及同编号平滑中点，在固定的五步循环主极化模型中各有 256 个严格正的读数 \(D\)。实际侧的最小值在第 200 枚，平滑侧在第 170 枚，两侧各自的最小编号唯一。两侧各有 14 项低于 \(2^{-20}\)，其中 10 项编号相同、8 项阈值分类相异。第 1 枚只用于固定构造。[预登记 ce287878](https://github.com/the-omega-institute/trureturing-experiments/blob/ce287878a0ed65d2c58a0c132e4850f34bd7571b/experiments/ch39-omega-research/replay/ch39-cyclic-serre-zero-holdout-design.md) · [首枚证书 5e5fe96f](https://github.com/the-omega-institute/trureturing-experiments/blob/5e5fe96ffd5292d280f1565bbd733ba82b82b54f/experiments/ch39-omega-research/replay/ch39-cyclic-serre-explicit-first-zero-theta.md)

## 有限评分

| 输入 | \(D>0\) | \(D=0\) | 未决 | 唯一最小编号 | 最小 \(D\) 的下、上界（单位 \(10^{-36}\)） | 其余编号的最小下界（同单位） |
|---|---:|---:|---:|---:|---|---:|
| 实际 \(\gamma_n\) | 256 | 0 | 0 | 200 | \([42006521173720040787570,\ 42006521173720040787571]\) | \(10122205125259907475489472\)（141） |
| 平滑 \(g_n\) | 256 | 0 | 0 | 170 | \([2448165711974499104468332,\ 2448165711974499104468333]\) | \(90250022578707834342687984\)（220） |

各行的最小值上界严格小于其余编号的下界。两侧最小值分别约为 \(4.20065\times10^{-14}\) 和 \(2.44817\times10^{-12}\)。阈值交叉表的行取实际输入，列取平滑输入。

| \(D\) 相对 \(\tau=2^{-20}\) | 平滑 \(<\tau\) | 平滑 \(>\tau\) |
|---|---:|---:|
| 实际 \(<\tau\) | 10 | 4 |
| 实际 \(>\tau\) | 4 | 238 |

两侧阈值等号和未决各为零。共同低于阈值的编号是 87、132、141、170、180、190、200、210、220、251。仅实际侧低于阈值的是 4、14、79、105。仅平滑侧低于阈值的是 47、96、151、241。

## 高度的严格编号

实际侧用 acb.zeta_zeros 建议二进网格端点 \(a=j/2^{128}\)、\(b=(j+1)/2^{128}\)。随后对每个编号核对全临界带正高计数 \(N(a)=n-1,\ N(b)=n\)，并用原证书的 Hardy \(Z\) 算法核对两端严格异号。变号给出开区间内的临界线零点。全带计数跳一保证它是按重数的第 \(n\) 枚且为单零点。下游取由 \([a,b]\) 构造的外向区间。这两个逐号检验足以认证编号和临界线位置，因此本次有限计算无需全局 RH 或零点等分布。[FLINT 全带计数接口](https://flintlib.org/doc/acb_dirichlet.html#c.acb_dirichlet_zeta_nzeros) · [已复用的 Hardy 函数](ch39-four-high-magnetic-targets.py)

平滑侧仅由编号反解 \(\vartheta(g_n)=\pi(n-3/2)\)。以右半平面上在正实轴为实的连续 \(\log\Gamma\) 支计算 \(\vartheta(t)=\Im\log\Gamma(1/4+it/2)-(t/2)\log\pi\)。若 \(\psi=\Gamma'/\Gamma\)，则 \(\vartheta'(t)=(\Re\psi(1/4+it/2)-\log\pi)/2\)。在 \(\Re\psi\) 的级数中，第 \(m\) 项为 \(1/(m+1)-(m+1/4)/((m+1/4)^2+(t/2)^2)\)，它在 \(t>0\) 严格递增。程序用区间验证 \(\vartheta'(14)>0\)，且 \(\vartheta(14)\) 小于最小目标，\(\vartheta(512)\) 大于最大目标。由于 \(\vartheta(0)=0\) 且 \(\vartheta\) 在 \([0,14]\) 凸，两端都低于最小目标，故这些根位于唯一上升支。整数二分将每根夹在网格 \(2^{-128}\) 的相邻点之间，并重新认证两端严格异号。[DLMF §5.7，digamma 级数](https://dlmf.nist.gov/5.7.E6) · [平滑计数中点定义](零点相对平滑计数的偏移如何改变规范交点.md)

## 同一归一的逐样本证书

两侧共用 \(t=\{(\theta_{724}-\theta_{244})T/(2\pi)\}\)，其中 \(\theta_d=\arccos(1-d/1734)\)，并沿用 \(G=I_4-\mathbf1\mathbf1^{\mathsf T}/5\)、循环不变主极化 \(f=(0,1,-1,0,1,0)\)、五个 \(tv_i\) 和首枚证书的四列二阶 theta 基。整个高度区间送入首钟，逐项确认取分数部分与中心化时的整数分支，且 \(0<t<1\)。每个 \(v_i-v_j\) 都是本原向量，因此五点互异。[固定秩五源文 b4268aef](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [同版复算](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py) · [固定实验树 c93ba236](https://github.com/the-omega-institute/trureturing-experiments/tree/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research)

写周期矩阵为 \(\Omega=X+iY\)，辛坐标方向为 \((p_v,q_v)\)，中心化的相位为 \(c=t-\lfloor t+1/2\rfloor\)，则提升点为 \(z=c(p_v+\Omega q_v)\)。四列的共同正行因子为 \(\exp(-2\pi c^2 q_v^{\mathsf T}Yq_v)\)。原截断窗 \(\lVert n\rVert_\infty\le8\) 中令 \(w=n+\sigma/2\)，第 \(\sigma\) 列的每项分解为

$$
\exp(2\pi i w^{\mathsf T}\Omega w)\,
\exp\bigl(2\pi c\, w^{\mathsf T}[-Yq_v+i(p_v+Xq_v)]\bigr)\,
\exp(-2\pi c^2 q_v^{\mathsf T}Yq_v).
$$

第一因子可跨样本缓存，第二因子可按 \(2w_1,2w_2\) 的整数值分别缓存。首枚证书的行界给出 \(Y\succ I/2\)，在这组中心提升上 \(|\sigma_i/2+c(q_v)_i|\le1\)。因此每列截断的遗漏模长至多 \(2(3+2e^{-\pi}/(1-e^{-\pi}))\,2e^{-64\pi}/(1-e^{-17\pi})<5.92\times10^{-87}\)。实部和虚部各用此界向外扩张，再以复数区间计算全部五个四点行列式的模长。把模长的下端向下、上端向上取到 \(10^{-36}\) 网格后，分别对五个下端和五个上端取最小值，得到 \(D\) 的包围。全窗最小值用同一规则，任何下界不超过全窗最小上界的编号均保留为候选。[首枚证书的周期、归一和余项](ch39-cyclic-serre-explicit-first-zero-theta.md#3-外向区间计算) · [DLMF §21.2–21.3](https://dlmf.nist.gov/21.2)

每个样本的五个子式模长在这组归一中有循环对称给出的精确并列。上述正因子给出与周期平移相容的 Hermitian 范数，其对应曲率是 \(2f\) 的平移不变代表。循环 \(R\) 保持 \(f\) 和 \(L\)。把它在 \(L^{\otimes2}\) 上的提升乘一个常数，可令其五次幂为单位。拉回的度量与原度量有相同曲率，两者的比在紧复环面上为常数。五次幂条件迫使该常数为一。因此轮转五个取值行时，各行在单位平凡化中只差一个单位相位，并共用一个截面基变换。该变换的五次幂为单位，行列式模长为一，所以轮转遗漏行不改子式模长。复算仍计算五个子式。这里的并列发生在每个样本的五个子式之间，各侧全窗最小编号仍唯一。[循环不变极化与半特征](ch39-cyclic-serre-explicit-first-zero-theta.md#2-周期矩阵与唯一对称特征) · [DLMF §21.3 的平移公式](https://dlmf.nist.gov/21.3)

## 荷三构造的范围

在每个认证样本上，任四点的 \(|2L|\) 取值同构。若某个平移 \(\Theta+u\) 含这四点，它的截面与 \(\Theta-u\) 的截面相乘，由平方定理给出一个同时在这四点消失的非零 \(2L\) 截面，矛盾。因此任意 theta 平移最多含三点。任四点的取值同构也给出五点的 Cayley–Bacharach 条件。照首枚证书的实 Kähler 斜率论证，面积至多 \(f\cdot\omega\) 的非零有效除子只能是 \(f\) 类，故不能含五点。于是 Serre 扩张 \(0\to L^{-1}\to E\to LI_Z\to0\) 局部自由且稳定，反向定向的 \(c_2(E)=5-f^2=3\)。Hermitian–Einstein 联络在物理定向下自对偶，固定每个样本的联络后，对每个自旋结构及平坦酉线扭转得到连续 Dirac 核 \((3,0)\)。[首枚证书的实斜率与联络证明](ch39-cyclic-serre-explicit-first-zero-theta.md#4-实斜率与扩张) · [Milne，平方定理](https://www.jmilne.org/math/CourseNotes/AV.pdf) · [Uhlenbeck–Yau](https://doi.org/10.1002/cpa.3160390714)

512 个样本共用给定标记、度量、主极化和轨道规则。固定这套输入时，拓扑荷对实际与平滑输入相同，归一后的阈值分类有上述 8 处差异。阈值判别依赖所用基和行归一，例如截面基整体变换会把各子式模长乘以变换行列式的模长。本次只认证指定编号和两种输入。原 §33.9 四问仍开放，尤其从同一主联络导出四维相互作用格点的手征测度仍属第二问的缺口。[原书 §33.9](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [《Omega 统一》总账](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q1-action-and-ew)

## 复算

在本目录用 Python 3.12.13、python-flint 0.9.0（FLINT 3.6.0）执行。程序以 SHA-256 核对本地预登记文本、首枚脚本和首枚脚本所列源文件，采用单线程 256 位 Arb。默认打印汇总，--rows 另输出 256 行成对证书。每侧记录高度下端整数 \(j\)、首钟整周数、按遗漏第 1–5 行顺序的五个模长包围和 \(D\) 包围。只对 256 行证书哈希，按编号升序、JSON 键排序、无多余空格、ASCII 编码、每行以 LF 结尾。证书 281318 字节，SHA-256 为 b32f3a138b314f2112a83392171998146fb0a98d3a8ab69a6db341d52e115cd0。[复算程序](ch39-cyclic-serre-zero-holdout-score.py)

另用首枚脚本的未分解求和复算 512 个高度，所有对应的子式包围都有交集，\(D\) 的网格包围、分类与最小编号一致。实际侧第 175 项和平滑侧第 65、108、117、147、149、253 项的个别子式网格端点随求和式改变。未分解的逐项记录摘要为 808f1e9abc5a324e334d2af8d0eab44eb1d0fb18f985ef087cb9bd45551e4296。

~~~sh
python3 -B ch39-cyclic-serre-zero-holdout-score.py --rows
~~~
