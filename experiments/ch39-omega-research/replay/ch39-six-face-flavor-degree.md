# 六面模型中，两个与三个夸克混合窗口所需的最低相位谐波阶数

在第 11661 个正零点标定的 Yukawa 正支上，令味角为 $\phi$，取 $c=(816/\sqrt{667443})\cos\phi$、$\beta=\arccos c$ 和 $s=e^{i\beta/3}$。对均匀圆周测度施加归一化的非负三角多项式权 $f$，其最高频率记为 $K$。同一权下，令 $u,b$ 分别为 $|V_{ub}|^2, |V_{cb}|^2$ 的期望，$j$ 为带符号 Jarlskog 不变量的期望。模型的两个均方根分别进入 $(0.003731,0.003733)$、$(0.04182,0.04184)$ 所需的最小 $K$ 是 19。若还要求 $0.00003079<j<0.00003081$，最小 $K$ 是 114。上述窗口沿用第八章的数值，对均方根与均值的检验在此定义。导出这种相位选择权的作用量仍开放。[第八章窗口](https://github.com/the-omega-institute/trureturing-books/blob/3b15ba78699d5b5002202c4aeb88ea26718d1b0f/books/omega-unification/zh/ch08-flavor-boundaries-and-gates.md) · [两行余弦估计、局部误差和参考支](https://github.com/the-omega-institute/trureturing-books/pull/4730)

令 $f=|\sum_{h=0}^K a_h e^{ih\phi}|^2$，$\sum|a_h|^2=1$。Fejér–Riesz 定理保证这样覆盖所有允许的权。对实偶观测量 $g$，均值是矩阵 $T_g=(\hat g_{h-k})_{h,k=0}^K$ 的 Rayleigh 商。两模的上夸克窗口要求第一余弦均值 $m_1>0.9888112874$。$T_{\cos\phi}$ 是相邻系数 $1/2$ 的路径矩阵，最大本征值为 $\cos(\pi/(K+2))$，故 $K\le18$ 不可行。取 $a_h=\sqrt{2/21}\sin((h+1)\pi/21)$，$0\le h\le19$，把其模方按 $10^{-5}$ 比例掺入均匀权，即取 $f=10^{-5}+(1-10^{-5})|\sum a_h e^{ih\phi}|^2$。三个余弦均值代回两行估计即同时入窗。[两模见证和区间](https://github.com/the-omega-institute/trureturing-books/issues/4069#issuecomment-7303088018)

三项检验须对相同的系数向量成立。程序用 $\widehat U,\widehat B,\widehat J$ 表示三种观测量的有限有理 Toeplitz 近似。前两项用已认证的三阶余弦式，矩阵算子范数误差分别至多 $1.14\times10^{-16}$、$7.24\times10^{-17}$。第三项用 $J=P(c)\sqrt{(1-c^2)/D(c)}$，其中 $D$ 是 $YY^\dagger/(0.01401)^2$ 特征多项式的判别式，三次以下的 $P$ 来自三个非对角元乘积虚部除以 $\sin\beta$。在 $|\operatorname{Im}\phi|\le0.01$，按 $\operatorname{Re}c$ 分成 64 格，逐格验证 $\operatorname{Re}(1-c^2)>0$、$\operatorname{Re}D>0$ 和 $|J|<0.00029$。两项平方根采用正轴延拓。周期解析性给出 $|\hat J_k|\le0.00029 e^{-0.01|k|}$。用 4096 点梯形求和，$|k|\le114$ 的系数混叠误差小于 $3.1\times10^{-21}$。取 $10^{-17}$ 网格有理数后逐项区间核对，总逐项误差小于 $10^{-17}$，115 维以内的矩阵范数误差至多 $115\times10^{-17}$。

令 $\lambda=1.34793$，$u_+=(0.003733)^2$，$j_-=0.00003079$。在 $K=113$ 置
$$
A=(j_--\lambda u_+-10^{-10})I-\widehat J+\lambda\widehat U .
$$
$\det(xI+2\times10^{22}A)$ 的 115 个系数均为严格正整数，故对所有 $x\ge0$ 无根。实对称性推出 $A$ 正定。从而当 $u\le u_+$ 时，$j<0.000030789900002$，严格低于要求。较低阶系数补零即归入 113 阶。这个排除只用上夸克一行和 CP 下限，足以排除三项联合。

在 $K=114$，数据中的两个 115 项整数向量 $a,b$ 各自除以自身欧氏范数。混合二者的模方多项式，第一项权重为 $249006799/10^9$。所得非负权的三个均值由同一组有理自相关系数给出。区间计算得 $0.00373295981767<\sqrt u<0.00373295981772$、$0.04182963526972<\sqrt b<0.04182963526974$、$0.000030791359005<j<0.000030791359009$。实系数搜索不进入下界证明，该下界也涵盖全部复系数。[整数向量](ch39-six-face-flavor-degree.json) · [可执行证书](ch39-six-face-flavor-degree.py)

复算环境为 Python 3.13 与 python-flint 0.9.0。在本目录运行 `python ch39-six-face-flavor-degree.py`。
