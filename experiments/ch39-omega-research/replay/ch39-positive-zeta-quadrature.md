# 实际正 ζ 零点上的有限正权 Haar 求积

固定四环面 $X=(\mathbb R/\mathbb Z)^4$ 的单位 Haar 测度，令
$$
x_n=\left(\frac{\gamma_n\log p}{2\pi}\bmod1\right)_{p=2,3,5,7},
\qquad \chi_m(x)=e^{2\pi i m\cdot x}.
$$
其中 $\gamma_n$ 按高度与重数编号。存在 89 个来自首 512 枚实际正非平凡零点的基点，以及严格正的实权 $w_i^*$，满足
$$
\sum_i w_i^*=1,\qquad \sum_i w_i^*\chi_m(x_{n_i})=0
\quad (m\in S\setminus\{0\}),\qquad
S=\{-1,0,1\}^4\cup\{\pm2e_j:1\le j\le4\}.
$$
此式对频率在 $S$ 内的任意复三角多项式精确等于 Haar 积分。显式二进有理权的总质量也严格为一，每个上述非零复矩的绝对误差小于 $4\times10^{-14}$。JSON 给出全部编号、高度夹逼、权重与有限地址。精确性为下述书面证明加 Arb 有限证书。[原混合方环判据][mixed] · [原实际零点基点][primes]

## 1. 方阵与候选搜索

$S$ 有 89 个元素，含 44 对非零相反频率。每对选字典序为正的一项，按字典序记为 $m_l$。规定 $A$ 的第 $i$ 列为
$$
a_i=(1,\ (\cos(2\pi m_l\cdot x_{n_i}))_{l=1}^{44},\
          (\sin(2\pi m_l\cdot x_{n_i}))_{l=1}^{44})^\mathsf T .
$$
目标 $b=(1,0,\ldots,0)^\mathsf T$。这里余弦、正弦各占一行，因此基本规则的方阵维数为 89。先在 512 列上用双精度 log-sum-exp 的 Newton 搜索找到近似可行的正权。随后反复对最早的 90 个活动列取零空间方向 $v$，令其最大绝对值分量为正，用 $\min_{v_j>0}p_j/v_j$ 的步长减去该方向，去掉一个零权列。到 89 列时解方阵并核对近似权。顺序、阈值和线搜索均固定，复算程序的 `--discover` 可重做这一步。在 Python 3.12.13、NumPy 2.5.4（单线程）、python-flint 0.9.0 上产生与固定编号证书相同的输出。不同浮点线性代数实现可能选择另一组支持，必须重新认证该组。

这是有限正求积的标准凸几何思路（如 Carathéodory/Tchakaloff 型求积）；具体贡献是对固定四素数实际零点序列给出一个满秩的、独立于被测场的显式可认证规则。原八点回放针对给定曲率场，原 Weyl 结论是渐近的。检索公开研究树 [68467e75][novelty] 的求积、矩条件和基点结果，已发表的 SU(5) Haar 代数求积作用于群变量，原基点报告也没有上述实际零点全频率方阵证书。[一般正求积][tchakaloff] · [原 SU(5) 群求积][su5]

## 2. 确切实权证书

每个支持编号调用所钉原脚本的 `actual_basepoint`。先由 Arb 提议长度 $2^{-100}$ 的二进高度夹逼，再在两个精确有理端点调用全临界带计重 `zeta_nzeros`，要求结果恰为 $n-1,n$。同时验证 Hardy $Z$ 的两端严格异号。因此夹逼中正好有该编号临界线零点（计重为一）。89 枚全部通过。由此对 $\gamma_n\log p$、实正弦与余弦进行 192 位 Arb 向外舍入运算，得到包含确切矩阵 $A$ 的区间矩阵。核心 Arb 计数与 Hardy 判据沿用原公开代码，本有限证明不需要把全体零点的渐近分布当作有限假设。[所钉编号认证][primes]

取区间中点矩阵的数值逆作为提议，各分量取最近的整数倍 $2^{-64}$，得精确有理方阵 $P$。用整数分母 $2^{48}$ 舍入 $P b$ 的每一权，将最后的单位质量差加至最大权。得到JSON 中的显式有理向量 $w$。程序核实 $P,w$ 的每一分量为精确的 Arb 数、整数权均为正、整数和等于分母。故单位质量严格成立。

对确切的 $A,P,b,w$，令
$$
R=I-PA,\qquad r=P(b-Aw),\qquad
\rho=\|R\|_\infty,\qquad s=\|r\|_\infty.
$$
矩阵范数为最大绝对行和。对区间矩阵乘法与行绝对值和取向上端点，证书给
$$
\rho<8.587\times10^{-18},\qquad
s<2.078\times10^{-14},\qquad
\frac{s}{1-\rho}<2.078\times10^{-14}.
$$
因此 $PA=I-R$ 可逆（Neumann 级数），由方阵的乘积可逆知 $P,A$ 都可逆。映射 $z\mapsto Rz+Pb$ 为收缩，其唯一不动点
$w^*=w+(I-R)^{-1}r$ 满足 $Aw^*=b$，且 $\|w^*-w\|_\infty\le s/(1-\rho)$。最小显式权为 $111562014849/2^{48}>0.0003963$，远大于改正量，故精确权严格为正。矩阵首行给精确质量一，其余各行给所有 88 个非零复矩严格为零（含共轭频率）。绝对误差上界适用于固定实际零点矩阵，而非浮点近似矩阵。无须存放完整逆矩阵，代码明确定义并生成精确二进 $P$，JSON 保存其整数矩阵摘要与向上取整的范数界。

对显式有理权，另以未预条件化残差的对应正弦余弦行组成复矩，对每对代表频率核对绝对值的区间上界，并独立累加复指数进行复核。最大复矩小于 $3.898411246\times10^{-14}$，统一使用 $\mu=4\times10^{-14}$。因此对 $q(x)=\sum_{m\in S}\widehat q_m\chi_m(x)+r_0(x)$，若已知 $r_0$ 的一致范数界，有限仪器的求积误差满足
$$
\left|\sum_i w_i q(x_{n_i})-\int_X q\right|
\le \mu\sum_{m\in S\setminus\{0\}}|\widehat q_m|+2\|r_0\|_\infty.
$$
对绝对收敛 Fourier 尾部还可用其非零系数绝对值和，因为每个未覆盖复矩的模至多一。精确隐式权去掉第一项。此矩阵证书覆盖整个三值立方及四对二倍轴频率，其余频率仅受正权单位质量的通用界控制。任意无限 Fourier 类的精确 Haar 求积不在此有限结果内。

## 3. 非恒定混合方环场的有限仪器

沿用原固定秩五场、方向、普通迹及 $h=1/256$。取反短线通量、非对易二维子块幅度 $a=1/2$ 和全局标量扰动幅度 $\alpha=1/100$。曲率的整数 Pfaffian 和为 $-3$。令 $t=2\pi\alpha$，则原 Chern–Weil 密度为
$$
q=-3+3b-c+2bc,qquad
b=t(\cos(2\pi x_1)+\cos(2\pi x_2)),\quad
c=t(\cos(2\pi x_3)+\cos(2\pi x_4)).
$$
它是非恒定的有符号曲率密度。所有非恒定频率属于三值立方，额外二倍轴频率属于预先指定的可复用范围。其非恒定系数绝对值和不超过 $8t+8t^2<0.535$。精确正权积分恰为 $-3$，有理权求积误差小于 $2.14\times10^{-14}$。

令 $K,D$ 分别为原证书的坐标曲率及其一阶协变导数上界，取 $C_5=15/(4\pi^2)$。每基点读取六个互补方环的普通实迹，用原公式中的相对方向、迹差和 $1/(8\pi^2h^4)$ 因子构造 $Q_h$。原证明给
$$
 |Q_h-q|\le C_5(2KDh+K^3h^2),\qquad
 |\widehat Q_h-Q_h|\le\frac{6\eta}{8\pi^2h^4}.
$$
只要每个普通实迹绝对误差 $\eta\le10^{-10}$（若读归一化迹则至多 $2\times10^{-11}$），六项误差由后一式控制。

若仪器仅能实现有理相位地址，JSON 另给实际基点各坐标最近的 $2^{-40}$ 倍数（模一）。程序逐坐标确认其周期距离严格小于 $2^{-40}$。利用原证明的 $|\partial_a q|\le2C_5 KD$，地址引起的密度误差至多 $8C_5KD2^{-40}$。在近似地址处测方环时仍使用同一全局的小面偏差，普通实迹误差相对于该地址的确切输运计量。额外物理定位误差需要计入实际地址距离界。

| 量 | 严格向上显示界 |
|---|---:|
| $K$ | 20.140 |
| $D$ | 2.981 |
| 小面偏差 | 0.225533 |
| 有理权求积误差 | $2.14\times10^{-14}$ |
| 六迹误差传递 | 0.032638 |
| 有理地址密度误差 | $1.660\times10^{-10}$ |
| 总误差（含有限地址） | 0.258171 |

因此 89 个基点的 534 个原始实迹及这些显式正权给出唯一最近整数 $-3$。在确切基点上逐点用所钉场公式重放非对易矩阵输运，核对六个迹与密度、非对易性和点态偏差。Arb 给有理权混合方环均值约 $-2.999999954040752514732100$，有理权密度均值约 $-3.000000000000001281601604$。这里的数值是解析场回放，仪器误差是充分容差。

## 4. 范围与复算

这是 Q2 的有限 Haar 测量子问题。规则的支持及权重只依赖几何基点和预先指定的频率，对任何具有该频谱的固定场都可使用，并可用上述尾界处理已定量控制的其他场。向原四问推广仍需从同一个十九点贝伦德球壳作用选择物理联络、证明定量曲率及导数界或密度频谱尾界，建立物理格点 Weyl 核与连续指数的对应、稳定的荷三扇区以及排除额外镜像对。没有弧钟筛选。若实际装置要求筛选，须对允许支持另作认证；此处未声称 89 个支持点满足额外弧钟条件。四问共同作用的验收仍为 0/4。这里的数学证据为书面证明与有限 Arb 证书，未提交 Lean 形式化声明。原十九点球壳与 Omega 算术角色沿用固定来源。[Q2 原问题][q2] · [原证据与限制][mixed]

在公开 replay 目录执行

~~~sh
python3 -B ch39-positive-zeta-quadrature.py > result.json
cmp result.json ch39-positive-zeta-quadrature.json
~~~

固定三份输入脚本经 SHA-256 核验，程序对每一编号重新认证。JSON 的每个 `rows_ordinal_height_lower_weight_numerator` 元素为 $[n,L,k]$，高度在 $(L/2^{100},(L+1)/2^{100})$，仪器权为 $k/2^{48}$。同顺序的地址分子除以 $2^{40}$。字段名为 `*_upper` 的整数均除以 `bound_denominator`（(10^{24})）。默认无需 NumPy，候选搜索复现可运行 `OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B ch39-positive-zeta-quadrature.py --discover`。使用 Python 3.12.13、python-flint 0.9.0。所有有限计算输出包含在紧凑 JSON 中。

[mixed]: https://github.com/the-omega-institute/trureturing-experiments/blob/2466382419731213a2822b8582185911e8520616/experiments/ch39-omega-research/replay/ch39-mixed-plaquette-index.md
[primes]: https://github.com/the-omega-institute/trureturing-experiments/blob/bd4072f14f6fd51117275c4dbe25102885d89871/experiments/ch39-omega-research/replay/ch39-prime-basepoint-chiral.md
[novelty]: https://github.com/the-omega-institute/trureturing-experiments/tree/68467e75fc94a2e7c3ee3ea2068df9ab2b340c6a/experiments/ch39-omega-research/replay
[su5]: https://github.com/the-omega-institute/trureturing-experiments/blob/68467e75fc94a2e7c3ee3ea2068df9ab2b340c6a/experiments/ch39-omega-research/replay/ch39-su5-weighted-cubature.py
[tchakaloff]: https://arxiv.org/abs/math/0502473
[q2]: https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
