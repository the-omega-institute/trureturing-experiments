# 相同的两体 Ω 读数容许不同的三边点击奇偶率

在单位四元数球面上取三个自旋子 $q_1,q_2,q_3$，令 $a=q_1\cdot q_2$、$b=q_2\cdot q_3$、$c=q_3\cdot q_1$。原 Ω 比较模型给出 $\kappa(q_i,q_j)=(1+q_i\cdot q_j)/2$。共同的双侧单位四元数门是实正交变换，保持这三个数。对固定虚单位 $i$ 和角速率 $\omega$，书中右 Hopf 圆纤维上的作用 $q\mapsto q\exp(i\omega t)$ 在三点采用同一相位时保持三个内积。各自沿不同路径作水平提升时，相位还取决于路径。[Ω 四元数比较模型](https://github.com/the-omega-institute/trureturing/blob/b0a5b1f1/D5/S3/Quantum/AURICOmega/QuaternionComparisonModel.lean#L71) · [双侧 64 门与 S 弧的原定义](https://github.com/the-omega-institute/trureturing-books/blob/f5d61edac457fbde195bc69c8f12adf38e32b452/books/quantum-geometry/en/ch38-s18-taiji-clifford-hopf-and-sixty-four-hexagram-fractran-gates.md)

**制备。** 取 Haar 乘积测度作参考，写 $P_i=q_iq_i^T$、$A_i=P_i-I/4$。三体统计量与一族密度为
$$
F=\operatorname{tr}(A_1A_2A_3)=abc-(a^2+b^2+c^2)/4+1/8,\qquad f_t=1+tF.
$$
因为 $\mathbb E P_i=I/4$，对任意两个自旋子给定其值时，参考测度下 $F$ 的条件均值为零。因此每种可行的 $f_t$ 都归一，任意两只自旋子的完整边缘都等于独立 Haar 对。三只同时施加任意共同双侧门仍保持全分布。各自换代表元 $q_i\mapsto-q_i$ 也保持 $F$。按重数枚举正零点高度 $\gamma_n$，每组独立于初始自旋子抽取同一枚序号 $N$，取 $\Pr(N=n)=\gamma_n^{-2}/\sum_m\gamma_m^{-2}$。零点计数 $O(T\log T)$ 保证分母收敛。给定 $N=n$，若对三只自旋子同时施加固定的正交变换 $R_n$，任意两个变换后的自旋子与 $N$ 的联合律都等于 $\mathcal L(N)\otimes\mu\otimes\mu$，其中 $\mu$ 是归一 Haar 测度。[逆平方谱的制备与归一](ch39-xi-common-ordinal.md) · [RH 原声明](https://github.com/the-omega-institute/trureturing/blob/e38bec90e0cbaa89370ee5f6cd7dfa7c7a6dbf86/D5/S3/Zeros/GRH.lean#L18)

**可行参数的全区间。** 因为可以换自旋子符号，取 $0\le a\le1$。固定前两个自旋子，以 $q_1+q_2$ 及 $q_1-q_2$ 的单位方向和它们的正交补分解第三只。$F$ 是三个值以相应投影长度平方为权的凸组合
$$
a^2/4+a/4-1/8,\qquad a^2/4-a/4-1/8,\qquad 1/8-a^2/4.
$$
平行情形按连续性取极限。全域最小值 $-3/16$ 在 $a=1/2$、第三点取差方向处达到，最大值 $3/8$ 在三点共线时达到。因此 $-8/3\le t\le16/3$ 恰为非负密度的参数区间。区间外存在开集使密度为负。

**可测差。** 在参考 Haar 律下 $\mathbb E(abc)=1/16$，且 $\mathbb E(Fabc)=\mathbb E F^2=1/192$。第一式先对第三点积分，第二式的交叉项由条件均值为零消去。平方矩的精确复算把第一点旋转至 $e_1$，将中间内积的幂展开，用
$$
\mathbb E_{S^{d-1}} \prod_i q_i^{2k_i}
 =\frac{\prod_i(2k_i-1)!!}{d(d+2)\cdots(d+2\sum_i k_i-2)}
$$
逐项积分，有奇数次坐标的项为零。程序在 $d=4$ 直接给出上述分数。[有理数重放](ch39-spinor-triangle-law.py)

固定同一组三只有符号代表元的制备，为三条边各取独立的均匀随机数 $U_{ij}\in[0,1]$。当 $U_{ij}\le\kappa(q_i,q_j)$ 时该边输出 $+1$，其余输出 $-1$。实体比较器实现这项实验须保持同一组三体制备，并给出该条件乘积律或相同的条件乘积均值 $abc$。三个符号的积为正的概率为 $(1+\mathbb E_t abc)/2$。在两个端点制备，它分别等于 $151/288$ 与 $157/288$，相差整整 $1/48$。换任一自旋子的符号使两条相邻边的内积同时变号，条件奇偶率因此可下降到实射线。三条边若取自独立制备批次，则得不到这个同组三体量。两体观测、共用算术时钟和共同双侧门的平稳性仍留下参数 $t$。从具体作用量确定 $t$ 需要另给动力学。

联合记录两条边的精确重叠也带有三点信息。例如 $\mathbb E_t(a^2b^2)=1/16+t/384$。在参考 Haar 律下固定中间点，则 $a,b$ 独立，且 $\mathbb E[F\mid a,b]=\tfrac23(a^2-1/4)(b^2-1/4)$。这是因为给定 $a,b$ 后，垂直中间点的两个切方向在 $S^2$ 上独立均匀，内积均值零、二次矩 $1/3$。再代入 $\mathbb E a^2=1/4,\mathbb E a^4=1/8$ 即得结果。两种制备的同一对边缘相同，拼合相邻两对的读数需要同时保留第三点。
