# 三模 \(C_3\) 字符与 CKM 的自发 CP 破缺

本实验只取左手零模空间为输入。在 \(\rho\)-相容的自旋线和度量下，三个同手征零模分别带 \(C_3\) 的三个不同字符。五表示的核维数结论在原工作指定的纵向规范背景下成立。这里取保留这三个左手字符的情形作有限味模型，不从核维数推导 Yukawa 顶角。[五表示的手征核与背景条件（e47550ac）](https://github.com/the-omega-institute/trureturing-experiments/blob/e47550ac7a2c7a7dd90fec735de19eb9ac49b3b9/experiments/ch39-omega-research/replay/ch39-shell-three-mode-sm-gauge-restriction.md) · [三零模的字符分解（adcee65a）](https://github.com/the-omega-institute/trureturing-experiments/blob/adcee65aa174f2b7ea26ff95d950d95afce8f65f/experiments/ch39-omega-research/replay/ch39-shell-three-unpaired-zero-modes.md)

## 单个确定字符的真空

设 \(R_L\)、\(R_{R,f}\) 分别是共同左手空间和 \(f=u,d\) 的右手空间上 \(C_3\) 生成元的酉表示。若一个 Higgs 真空使每个质量矩阵整体只带一个字符，写作 \(R_LY_fR_{R,f}^\dagger=\omega^{q_f}Y_f\)，其中 \(\omega=e^{2\pi i/3}\)，且 \(q_u,q_d\) 可不同。则

$$
R_L(Y_fY_f^\dagger)R_L^\dagger
=(\omega^{q_f}Y_f)(\omega^{q_f}Y_f)^\dagger=Y_fY_f^\dagger.
$$

三个左手字符各占一维。因此 \(H_u\) 与 \(H_d\) 都在共同字符基对角化。每种质量平方谱各自非简并时，CKM 只余重排与重相位，故 \(J=0\)。这个推导覆盖全部 \(q_f\bmod3\) 及任意右手字符重数。对角字符基中，同一右手列只能为一个左手行提供非零元，脚本额外枚举三维右手空间的 81 种荷与字符表。

## 两种字符相干时的闭环

在整体字符条件下，一个字符不足以产生混合。以下构造用一个额外相干字符达到 \(J\ne0\)。取两种右手空间的表示同为 \(R=\operatorname{diag}(1,\omega^2,\omega)\)，并设

$$
S=\begin{pmatrix}0&1&0\\0&0&1\\1&0&0\end{pmatrix},\qquad
Y_u=\operatorname{diag}(u_1,u_2,u_3),\qquad
Y_d(z)=A+zBS,\quad A=\operatorname{diag}(a_i),\quad B=\operatorname{diag}(b_i).
$$

所有 \(u_i,a_i,b_i\) 取实数，\(a_i\ne0\)。由于 \(RSR^\dagger=\omega S\)，场作用 \(z\mapsto\omega z\) 满足 \(Y_d(\omega z)=RY_d(z)R^\dagger\)。实系数给出 \(Y_d(\bar z)=\overline{Y_d(z)}\)，上型矩阵也满足 CP。荷一指 \(C_3\) 味字符。这里把 \(z\) 视为电弱单态的有效味序参量。给定低能双线性项 \(-\bar u_L Y_u u_R-\bar d_L(A+zBS)d_R+\mathrm{h.c.}\)，其中 \(A\) 和 \(Y_u\) 是固定的中性质量项。单场势只含动态标量 \(z\)。

记 \(h_i=u_i^2\)、\(\Delta_u=(h_2-h_1)(h_3-h_1)(h_3-h_2)\)。由 \(H_d=Y_dY_d^\dagger\) 得到三个正向非对角元 \(b_1a_2z,b_2a_3z,b_3a_1z\)。因此闭环乘积为

$$
P=(H_d)_{12}(H_d)_{23}(H_d)_{31}
  =\left(\prod_{i=1}^3 a_i b_i\right)z^3.
$$

定义 \([H_u,H_d]=H_uH_d-H_dH_u\)。其对角元为零，非对角元为 \((h_i-h_j)(H_d)_{ij}\)。行列式只余两个三循环，系数分别为 \(\Delta_u\) 和 \(-\Delta_u\)。写 \(z=re^{i\phi}\) 得

$$
\boxed{\det[H_u,H_d]=\Delta_u(P-\bar P)
=2i\,\Delta_u\left(\prod_{i=1}^{3} a_i b_i\right)r^3\sin(3\phi).}
$$

给下型质量平方按升序排序，记其三个差的乘积为 \(\Delta_d\)。三味 Jarlskog 恒等式给出 \(J^2=(\operatorname{Im}P)^2/\Delta_d^2\)（两谱各自非简并）。故上下型谱非简并时，\(J\ne0\) 当且仅当 \(\bigl(\prod_i a_i b_i\bigr)\operatorname{Im}(z^3)\ne0\)。任一循环腿消失、\(z=0\) 或相位满足 \(\sin3\phi=0\) 都使这个闭环的 CP 不变量消失。质量矩阵本身满足 \(\det Y_d=\prod_i a_i+z^3\prod_i b_i\)。[Jarlskog 的交换子恒等式](https://doi.org/10.1103/PhysRevLett.55.1039)

## 单场势的最低次数

对四维中有标准二次动能、质量维数为一的单复标量，树级可重整化非导数势的总次数至多四。取精确 \(C_3\) 以及作用为复共轭的 CP，且标量势中无其他 VEV。单项式 \(z^p\bar z^q\) 需满足 \(p-q=0\bmod3\)，CP 把它与共轭项配对。总次数至多四时，角相关项只有 \(\kappa\operatorname{Re}(z^3)\)。写 \(r=|z|\) 时，稳定势的任一非零半径全局极小点须同时最小化该半径圆上的势。若 \(\kappa\ne0\)，选中的角满足 \(\cos3\phi=\pm1\)，所以 \(\sin3\phi=0\)。原点也保留 CP。对 \(r>0\)，保留某个 \(\rho^k\mathrm{CP}\) 等价于 \(z=\omega^k\bar z\)，也等价于 \(z^3\) 为实数。

**平坦相位。** 若 \(\kappa=0\)，且全局最小集含一个非零半径，它就含整条对应的圆。圆上既有保留 \(\rho^k\mathrm{CP}\) 的点，也有 \(\sin3\phi\ne0\) 的点。标量势对这些相位能量相同，因而没有孤立的 CP 破缺选择。例如 \(1+(|z|^2-2)^2\) 在 \(|z|=\sqrt2\) 的整条圆上达到最小值。

总次数至多五时，新出现的角相关项只有 \(|z|^2\operatorname{Re}(z^3)\)。固定半径后，角势仍是 \(\cos3\phi\) 的仿射函数。在 \(\sin3\phi\ne0\) 的极小点，\(\cos3\phi\) 的系数必须为零，整条同半径圆上的势能相等。这排除了孤立的局部和全局极小点。非零五次项还会使稳定性失败，因为最高齐次项沿相反射线变号。六次首次允许 \(\operatorname{Re}(z^6)=2(\operatorname{Re}z^3)^2-|z|^6\)，可以把 \(\cos3\phi\) 锁在 \((-1,1)\) 内。下例达到总次数六这个下界。

## 全局真空与有理 CKM 见证

用固定的标量单位 \(\mu>0\) 将场量写为 \(\Phi=\mu z\)，物理势为 \(\mu^4V(z)\)。取标准正动能，并直接指定归一化势及味系数

$$
V(z)=1+(|z|^2-2)^2+[\operatorname{Re}(z^3)+2]^2,\qquad
Y_u=\operatorname{diag}(1,2,3),\quad A=\operatorname{diag}(1,2,3),\quad B=I.
$$

势处处至少为 \(1\)，且随 \(|z|\to\infty\) 趋于 \(+\infty\)。两项残差同时消失当且仅当 \(|z|^2=2\) 且 \(z^3=-2\pm2i\)。全部全局极小点为 \(\omega^k(1+i)\) 与 \(\omega^k(1-i)\)，\(k=0,1,2\)。两条 \(C_3\) 轨道由 CP 交换，每一点都破缺 \(\rho^k\mathrm{CP}\) 的所有候选。其 \(\cos3\phi=-1/\sqrt2\)，且 \(\sin3\phi=\pm1/\sqrt2\)。在 \(z=1+i\) 的实坐标 Hessian 为 \(\left(\begin{smallmatrix}8&8\\8&80\end{smallmatrix}\right)\)，行列式为 \(576\)，故正定。其余极小点由正交的旋转、反射得到，Hessian 也正定。精确 CP 使两种符号同能。选取任一真空会给出带符号的 \(J\)，势本身给出 \(|J|\) 和两条共轭分支。

取其中高斯整数代表 \(z=1+i\)。\(H_u=\operatorname{diag}(1,4,9)\)，下型质量矩阵可逆，\(\det Y_d=4+2i\)，且

$$
H_d=\begin{pmatrix}3&2+2i&1-i\\2-2i&6&3+3i\\1+i&3-3i&11\end{pmatrix},
\qquad
\det[H_u,H_d]=2880i.
$$

\(H_d\) 的首一特征多项式为 \(p(t)=t^3-20t^2+89t-20\)。\(p\) 在 \((0,1),(6,7),(13,14)\) 三个互不相交区间各有端点异号，故三根全为正且非简并。判别式为 \(338524\)，\(\operatorname{Im}P=12\)，所以

$$
J^2=\frac{144}{338524}=\frac{36}{84631}>0.
$$

这个机制有一族系数可用。把两项残差改为 \(|z|^2-R_0\) 与 \(\operatorname{Re}(z^3)-c\)，只要 \(R_0>0\) 且 \(c^2<R_0^3\)，六个全局极小点都满足 \(\operatorname{Im}(z^3)=\pm\sqrt{R_0^3-c^2}\ne0\)。整数见证取 \(R_0=2,c=-2\) 以得到高斯整数代表。

标量、树级作用、\(C_3\) 及 CP 的作用规则、实味顶角和相位锁定系数都是模型输入。对味行列式计算，共相角 \(\phi\) 随 \(z\) 给定。对完整的有限模型，允许的共相角从给定标量势的极小条件求出。计算没有使用 zeta 零点高度、RH 关联钟角或 CKM 实测值。第三问所需的共同算术作用、观测味谱及质子算符的紫外系数仍开放。[第三问原文](https://github.com/the-omega-institute/trureturing-books/blob/f2ffbdbc34f6d73c3bc462e7770632d463fc364f/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#L99)

## 与公开复算的关系

公开实验已有 \(Y_d=I+iS\)、\(Y_u=\operatorname{diag}(1,2,4)\) 的双字符例子。本实验沿用它的循环结构，增加任意实对角 \(A,B\) 的精确通式、单场势的次数下界和可同时复算势与味谱的整数见证。[双字符旧例](https://github.com/the-omega-institute/trureturing-experiments/blob/ef314a269f33ca536458b3e1d8c6abf4dcccf7ba/experiments/ch39-omega-research/replay/ch39-chiral-two-step-flavor-characters.py#L53)

另一公开构造从双钟六个三角形取相位，并在第 11661 枚零点处标定实 Yukawa 系数。另一个名字相近的带荷 Higgs 复算研究第 36 枚零点的荷三壳场局部四次势。这里的六次单场势和 Gaussian 整数见证不需要这些外部参数或壳场数据。[六面相位与标定](https://github.com/the-omega-institute/trureturing-experiments/blob/ef314a269f33ca536458b3e1d8c6abf4dcccf7ba/experiments/ch39-omega-research/replay/ch39-chiral-neutral-flavor-phase.py) · [带荷壳场真空](https://github.com/the-omega-institute/trureturing-experiments/blob/e47550ac7a2c7a7dd90fec735de19eb9ac49b3b9/experiments/ch39-omega-research/replay/ch39-charged-higgs-vacuum.py)

## 复算

在本目录用 Python 3 和 SymPy 运行。核对已用 SymPy 1.14.0 完成。[复算脚本](ch39-three-mode-charged-higgs-cp.py)

~~~sh
python3 -B ch39-three-mode-charged-higgs-cp.py
~~~

程序输出精确 JSON。断言核对字符支撑、符号矩阵行列式、允许的标量单项式、旋转和共轭不变性、六个极小点、Hessian、质量谱的有理隔离区间及 \(J^2\)。断言失败时程序以非零状态退出。
