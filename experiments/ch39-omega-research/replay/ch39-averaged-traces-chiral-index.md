# 无 Maxwell 残量先验的 55 条平移平均复迹正三判据

**命题。** 固定标记且定向的四环面 $X=\mathbb R^4/\mathbb Z^4$、度量 $g=I-J/5$、单位 Haar 测度 $dx$ 和原半格。任意光滑秩五酉联络须具有五条全局平行线丛的直和分裂，行列式线丛平凡。以周归一实曲率 $F_j$ 记能量 $E=\int_X\sum_j|F_j|_g^2dx$。取原通量多重集

$$
R=(S,L,-S-L,S,-S),\quad
S=(1,0,0,0,0,0),\quad L=(0,1,-1,1,-1,3)
$$

（坐标序 $12,13,14,23,24,34$）。$P$ 沿五步 $e_1,e_2,e_3,e_4,-\sum_i e_i$ 各走一半，$Q_i$ 为六个坐标半格方圈。观测 $P^k$ 及 $P^kQ_i$ 的归一化复 Wilson 迹的**全环面平移 Haar 均值**，$k=0,1,2,3,4,-3,-2,-1$，除去已知单位字，共 55 项。若每个均值距目标常曲率值的复数模长至多 $10^{-11}$，且 $E<82$，则连续 Dirac 净指标为 $+3$。观测不需要逐线标签，也不需要任何 Maxwell 残量先验。容差对整个 $E<82$ 一致成立，因而涵盖 $E\le80$、$E\le1290/17$ 等固定上界。能量 82 时已有指标 $-9$ 的常曲率精确同迹见证。数值容差是保守的充分界，尚未求最优值。[55 字原定义](ch39-gauge-invariant-chiral-index.md) · [整数能隙](ch39-yang-mills-flux-lift-gap.md)

## 实通量的正则性与紧性

对每个 $P,Q_i$，在覆盖空间选固定的有限平面三角形链填充 $D$，边界是相应的有向多边形（例如从初始顶点向各边作扇形）。周期投影后令 $f_{Dj}(x)=\int_{x+D}F_j$。这是全局实函数，和乐为 $e^{2\pi i f_{Dj}}$，同基点字的相位按乘法计算。固定实提升至关重要。令整数常二形式 $B_j$ 为 $F_j$ 所在 Chern 类的调和代表。Fubini 与平移不变性给 $\bar f_{Dj}=\int_D B_j$，而 Minkowski 不等式给 $\|f_{Dj}\|_2\le\operatorname{area}_g(D)\|F_j\|_2$（链面积计重数）。

由 $dF_j=0$、Cartan 公式和 Stokes 定理，

$$
\partial_a f_{Dj}(x)=\int_{x+\partial D}\iota_{e_a}F_j,\qquad
\|\partial_a f_{Dj}\|_2\le |e_a|_g\,\ell_g(\partial D)\|F_j\|_2.
$$

各坐标向量范数小于一，半步长小于 $1/2$，故七个填充都满足 $\ell_g(\partial D)<5/2$。能量约束同时给全部 35 个实函数的 $H^1$ 一致界。Hodge 正交给 $\sum_j|B_j|_g^2\le E$，且 $\sum_j B_j=0$。

在任意逼近目标的候选序列中，给五条全局线任意编号，按 Rellich 紧嵌入取共同子序列，实函数强 $L^2$ 收敛，弱 $H^1$ 收敛。因相位指数函数 Lipschitz，全部 55 项均值传到极限。整数调和曲率的二次型正定，固定 $E<82$ 下允许的有序整数帧只有有限多个。因此可在取子序列时将 $B_j$ 固定为同一帧，若每个成员指标不同于 $+3$，该帧亦不同于 $+3$。极限通量均值仍为各自固定的调和通量。这里不要求序列的实际能量与 82 保持一致的正距离。

## 精确均值的刚性

在概率空间 $\Omega=X\times\{1,\ldots,5\}$（Haar 乘均匀线计数）写 $z=e^{2\pi i f_P}$、$q_i=e^{2\pi i f_{Q_i}}$。令 $\zeta=e^{2\pi i/8}$。目标锚根集合 $A=\{\zeta,\zeta^3,\zeta^4,\zeta^7\}$，重数依次 $2,1,1,1$。每个锚根 $\alpha$ 内目标 $q_i$ 均为同一个四次单位根 $\beta_{\alpha i}$。目标重数及六坐标相位由证书列出。

令 $p(z)=\prod_{\alpha\in A}(z-\alpha)$。在单位圆上 $|p|^2$ 的 Laurent 次数至多四，负四次矩由正四次矩的共轭取得。精确 55 项匹配使 $\mathbb E|p|^2=0$，故 $z\in A$ 几乎处处。Lagrange 多项式 $\ell_\alpha(z)=\prod_{\gamma\in A\setminus\{\alpha\}}(z-\gamma)/(\alpha-\gamma)$ 在根集上就是指示函数。用次数至多三的矩及混合矩，得到 $\mathbb P(z=\alpha)=m_\alpha/5$ 与 $\mathbb E[1_{z=\alpha}q_i]=(m_\alpha/5)\beta_{\alpha i}$。单位相位的三角不等式取等（或直接展开 $|q_i-\beta_{\alpha i}|^2$）给 $q_i=\beta_{\alpha i}$ 几乎处处。

对每条线，极限的 $H^1$ 实通量 $f_P$ 取值于 $(1/8)\mathbb Z$，$f_{Q_i}$ 取值于 $(1/4)\mathbb Z$。用 Sobolev 链式法则于 Lipschitz 函数

$$
G_m(t)=t-\frac{\sin(2\pi mt)}{2\pi m}.
$$

在 $m^{-1}\mathbb Z$ 上 $G_m(t)=t$ 且 $G_m'(t)=0$，故相应 $f=G_m(f)$ 的弱梯度为零。连通环面上的 Poincaré 不等式给常数 $f=\bar f$。每条线于是具有同一锚根下的六面目标相位，五条线的重数也匹配，包括完全相同的两条短线。由整数能隙，详见下节，调和曲率帧就是 $R$ 的某个排列。上述反证已给出统一正容差的存在性。Rellich 与 Sobolev 链式法则是这里的无限维数学定理。

## 显式容差

设 55 项的最大误差为 $\eta$，多项式或 Laurent 多项式的系数绝对值和记为 $\|\cdot\|_{\mathrm{coef},1}$。令 $r(z)=\prod_{h\notin\{1,3,4,7\}}(z-\zeta^h)$。有限证书在 $\mathbb Z[\zeta]$ 中核对 $pr=z^8-1$、$\|p\|_{\mathrm{coef},1},\|r\|_{\mathrm{coef},1}\le5$、$\|\ell_\alpha\|_{\mathrm{coef},1}<2$。从锚矩直接得到

$$
\mathbb E|p(z)|^2\le25\eta,\qquad
\|z^8-1\|_{L^2(\Omega)}\le25\sqrt\eta .
$$

令 $w_\alpha=|\ell_\alpha|^2$，其 Laurent 次数至多三，系数和至多四。由混合矩以及锚矩，

$$
\begin{aligned}
|\mathbb Ew_\alpha-m_\alpha/5|&\le4\eta,\\
|\mathbb E(w_\alpha q_i)-(m_\alpha/5)\beta_{\alpha i}|&\le4\eta,\\
\mathbb E[w_\alpha|q_i-\beta_{\alpha i}|^2]&\le16\eta .
\end{aligned}
$$

多项式插值恒等式 $\sum_\alpha\ell_\alpha=1$ 给 $\sum_\alpha w_\alpha\ge1/4$。由于 $\beta_{\alpha i}^4=1$，$|q_i^4-1|\le4|q_i-\beta_{\alpha i}|$，所以

$$
\mathbb E|q_i^4-1|^2\le4\cdot16\sum_\alpha\mathbb E[w_\alpha|q_i-\beta_{\alpha i}|^2]\le4096\eta.
$$

这一步只使用原有的 55 项平均复迹，包含 $P^kQ_i$ 的负幂锚矩。

对任一填充，将 $G_m$ 应用于五条线的实通量，其中 $m=8$ 或 $4$。记 $\rho=\|e^{2\pi imf}-1\|_{L^2(\Omega)}$。有 $|f-G_m(f)|\le |e^{2\pi imf}-1|/(2\pi m)$ 和 $|G_m'(f)|\le |e^{2\pi imf}-1|$。单位坐标环面上的 $L^1$ Poincaré 估计为 $\int|u-\bar u|\le\sum_{a=1}^4\int|\partial_a u|$，可沿四个坐标依次连接两个点，积分两点后由一维基本定理取得。

在上述不等式中每条线分别取空间均值，再对线平均。Cauchy–Schwarz 和 Stokes 估计给 $\sum_a\|\partial_a f\|_{L^2(\Omega)}\le 10\sqrt{82/5}<41$，于是

$$
\mathbb E|f-\bar f_j|
\le 2\mathbb E|f-G_m(f)|+\sum_a\mathbb E|\partial_a G_m(f)|
\le\left(\frac1{\pi m}+41\right)\rho
\le42\rho.
$$

故 $P$ 的实通量相对各自调和均值的绝对偏差平均至多 $42\cdot25\sqrt\eta$，$Q_i$ 至多 $42\cdot64\sqrt\eta$。对任一字，调和迹与实际 Haar 迹的差距由 $|e^{2\pi it}-e^{2\pi is}|\le2\pi|t-s|$ 控制。由于 $|k|\le4$、$2\pi<7$，其距目标至多

$$
\eta+7\cdot42(4\cdot25+64)\sqrt\eta
=\eta+48216\sqrt\eta.
$$

当 $\eta\le10^{-11}$，用 $\sqrt\eta<1/300000$ 得此界严格小于 $0.160721<1/5$。

## 从全部调和角色到整数帧

任意整数 $B_j$ 的锚根为八次单位根，六个小面相位为四次单位根。对 8 个 $k$ 做离散 Fourier 变换并将归一迹乘五，读出锚扇区的整数重数及每个小面在该扇区的高斯整数迹。每项 Fourier 系数距目标严格小于一，故完全相同。取等迫使非空扇区内每个小面的相位都是对应的目标标量。以同一个排列匹配全部七个角色（重数二的两条短线相同）。面积的整数计算给 $P$ 的通量为六分量之和除以八，$Q_i$ 为对应分量除以四。因而匹配后必有 $B_j=R_j+4v_j$，$v_j\in\mathbb Z^6$、$\sum_i(v_j)_i$ 为偶数、$\sum_jv_j=0$。

公开的整数能隙证书在二次型 $Q(b)=\sum_{a<b}b_{ab}^2+\sum_a(\sum_b b_{ab})^2$ 下核对非零提升的能量最小为 82。其有限枚举部分由本次复算再次执行。由于调和能量不超过实际能量且 $E<82$，只能取 $v_j=0$。平坦四环面上的 Dirac 指标为 $\sum_j\operatorname{Pf}(B_j)=3$，与自旋结构和平坦扭转无关。上述显式估计绕过了紧性反证，不需要先提取极限。

## 证据范围

- [原 55 字判据](ch39-gauge-invariant-chiral-index.md) 约束固定基点复迹并使用总 Maxwell 残量。在固定有限半格上，[光滑管构造](ch39-smooth-holonomy-small-energy.md) 可让指标零的平凡分裂丛以任意小能量精确复制原边输运。本命题的均值是连续 Haar 积分，有限基点观测或无误差控制的数值求积不具备这里的保证。
- [点态曲率上界与格链判据](ch39-curvature-cap-link-index.md) 使用带顶点识别的真实输运及点态曲率上界，观测假设不同。[无源 Yang–Mills 的非五线分裂反例](ch39-source-free-holonomy-indices.md) 的秩二泡族甚至在 Haar 平均下也产生任意接近的错误指标 0、6。几乎每个平移后的固定字都避开泡点，沿泡外光滑收敛的子序列可用迹的统一有界性和支配收敛。由此五条全局平行线的前提在本结论中有实质作用。
- [有限精确复算](ch39-averaged-traces-chiral-index.py) · [JSON 证书](ch39-averaged-traces-chiral-index.json) 核对几何面积、55 项目标八次单位根系数、插值多项式与有理界、以及已有的整数能隙枚举。分析部分为上述书面证明，包括全局实提升、Stokes、Hodge、Poincaré、Rellich 及 Sobolev 链式法则，有限程序没有形式化验证这些定理。
