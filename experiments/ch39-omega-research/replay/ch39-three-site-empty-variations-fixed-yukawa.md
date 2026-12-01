# 固定完整汤川矩阵时，空站一阶检验的三站边界

在第 43 枚实际正黎曼零点的六站 Wilson 模型中，固定任意三个站 $S$，记其余三个站为 $E$。对每个 $z\in\mathbb C^{3\times3}$ 且 $\|z\|_F\le 2^{-30}$，在 $\|(x,\lambda)\|_2\le 2^{-16}$ 内恰有一对解。场 $x$ 支撑于 $S$，完整上型汤川压缩为 $z$，沿 $E$ 中每条保持该矩阵的实方向，迹作用的一阶导数均为零。若 $z\ne0$，三个指定站全都非零。至多两站的任何非零场，只要每站矩阵的算子范数至多 $1$，就有保持完整压缩的空站下降方向。两条结论对任意实 $\mu$ 成立。

## 固定数据与读出

站编号取 $0,\ldots,5$，对径站对是 $(0,1),(2,3),(4,5)$。每站 $X_i\in\mathbb C^{3\times3}$，令 $X=\operatorname{diag}(X_0,\ldots,X_5)$。输运矩阵 $A,B$ 来自实验提交 `094757d102fa9130d1137483e5f1458e29a17e38` 的 `hops()`。置 $C=-B$、$H=\operatorname{diag}(A,C)$、$W(X)=\left(\begin{smallmatrix}0&X\\X^\dagger&0\end{smallmatrix}\right)$ 与 $D=H+W(X)$。输运使用 $\gamma_{43}(\theta_5-\theta_3)$ 和 $\gamma_{43}(\theta_7-\theta_3)$，其中 $\theta_d=\arccos(1-d/26)$。纵坐标 $\gamma_{43}$ 夹在 `129.57870419995605098576803390617997360864095` 和 `129.57870419995605098576803390617997360864096` 之间，两个端点的正零点计数分别是 42、43。以下取迹作用

$$
\Phi_\mu(X)=\operatorname{Tr}\left(D^6-12D^4-\frac{\mu}{2}D^2\right)
-\operatorname{Tr}\left(H^6-12H^4-\frac{\mu}{2}H^2\right).
$$

公开源码给出输运、零点用法与六次迹的二次项。这里固定四次迹系数 $-12$，并保留自由实参数 $\mu$。 [六站输运与块矩阵](https://github.com/the-omega-institute/trureturing-experiments/blob/094757d102fa9130d1137483e5f1458e29a17e38/experiments/ch39-omega-research/replay/ch39-shell-gw-quartic-spectral-action.py) · [零点选择](https://github.com/the-omega-institute/trureturing-experiments/blob/094757d102fa9130d1137483e5f1458e29a17e38/experiments/ch39-omega-research/replay/ch39-shell-gw-selected-zero.py) · [六次迹与压缩读出](https://github.com/the-omega-institute/trureturing-experiments/blob/094757d102fa9130d1137483e5f1458e29a17e38/experiments/ch39-omega-research/replay/ch39-shell-gw-sextic-spectral-mode.py)

取源码中正负手征的 Wilson 零模正交基 $L,R$，以 $L_i,R_i$ 表示对应三个站内坐标的行块，以 $\varphi_i$ 表示输运给出的站相位。读出为

$$
Z(X)=\sum_{i=0}^5\varphi_i L_i^{\mathsf T}X_i^{\mathsf T}R_i .
$$

站编号在外，两个矩阵下标按行优先展开。输入坐标 $(i,a,b)$ 到输出坐标 $(p,q)$ 的系数为 $\varphi_i L_{3i+b,p}R_{3i+a,q}$。两个普通转置来自原读出，后面方程中的 $Z_E^\dagger$ 来自约束映射的 Hermitian 伴随。复算对复数非对称场调用原 `compressed_yukawa`。展开系数给出的区间与原矩阵乘积逐项重叠，去掉 $X_i$ 转置时至少有一项区间分离。 [零模基](https://github.com/the-omega-institute/trureturing-experiments/blob/094757d102fa9130d1137483e5f1458e29a17e38/experiments/ch39-omega-research/replay/ch39-shell-gw-local-yukawa.py) · [相位与显式压缩](https://github.com/the-omega-institute/trureturing-experiments/blob/094757d102fa9130d1137483e5f1458e29a17e38/experiments/ch39-omega-research/replay/ch39-shell-gw-higgs-low-band.py)

## 空站方程

令 $\mathcal P_{\rm loc}$ 保留站对角块，$(\,\cdot\,)_{LR}$ 取手征右上块。对实参数 $t$，迹的循环性与 $D=D^\dagger$ 给出

$$
\left.\frac{d}{dt}\Phi_\mu(X+t\Delta X)\right|_{t=0}
=2\operatorname{Re}\operatorname{Tr}\bigl((\Delta X)^\dagger G(X)\bigr),
\qquad
G(X)=\mathcal P_{\rm loc}\bigl[(6D^5-48D^3-\mu D)_{LR}\bigr].
$$

设 $X_i=0$ 对每个 $i\in E$ 成立。取 $E$ 的站对角块时，以 $W$ 开头或结尾的字均消失。手征右上块只收奇数枚 $W$。含一枚 $W$ 的字给出线性项，$D^5$ 中含三枚 $W$ 的字只剩 $HW^3H$，其右上块为 $AXX^\dagger XC$。$D^3$ 的三枚 $W$ 和 $\mu D$ 的右上块在 $E$ 上都消失。因此，令 $x=\operatorname{vec}X_S$，$\nu(x)=\operatorname{vec}(X_iX_i^\dagger X_i)_{i\in S}$，就有

$$
g_E=\operatorname{vec}G(X)_E=Q_{ES}x+J_{ES}\nu(x),
$$

$$
Q(U)=\mathcal P_{\rm loc}\left(
6\sum_{k=0}^4 A^{4-k}UC^k-48\sum_{k=0}^{2}A^{2-k}UC^k\right),
\qquad J(U)=6\mathcal P_{\rm loc}(AUC).
$$

这里 $Q_{ES},J_{ES}$ 是输入取 $S$、输出取 $E$ 的子块。复算另用原迹矩的二次项例程核对 $Q$，并在一个复数三站场上直接乘出 $D^5,D^3,D$，核对抽取的 $g_E$。

沿空站移动 $\eta$ 时，整个矩阵保持恒定的条件是 $Z_E\eta=0$。由于 $Z$ 复线性，条件对直线上的任意实 $t$ 成立。要求 $2\operatorname{Re}(\eta^\dagger g_E)=0$ 对所有 $\eta\in\ker Z_E$ 成立，等价于 $g_E\in(\ker Z_E)^\perp=\operatorname{im}Z_E^\dagger$。实部为零时还可以测试 $i\eta$，得到虚部也为零。于是待解方程为

$$
F_S(x,\lambda)=
\binom{Q_{ES}x+J_{ES}\nu(x)-Z_E^\dagger\lambda}{Z_Sx}
=\binom{0}{\operatorname{vec}z}.
$$

## 三站的解析解与统一半径

对三站，$x\in\mathbb C^{27}$、$\lambda\in\mathbb C^9$。$F_S$ 是实解析映射，三次项在原点的一阶导数为零。其实导数由下列复线性矩阵给出

$$
M_S=\begin{pmatrix}Q_{ES}&-Z_E^\dagger\\Z_S&0\end{pmatrix}\in\mathbb C^{36\times36}.
$$

复球行列式认证全部 20 个 $M_S$ 的行列式模严格大于 $3.14\times10^{15}$。对 $M_S^\dagger M_S-(3867/10^7)^2 I$ 的 720 个顺序主子式使用 Sylvester 判据，得到全部 $\sigma_{\min}(M_S)>0.0003867>1/3000$。对于 $S=(0,1,2)$，用双精度 SVD 产生候选向量，再用球算术严格验证其 Rayleigh 商小于 $(3868/10^7)^2$，所以 20 个最小奇异值中的最小值属于 $(0.0003867,0.0003868)$。复可逆性蕴涵实可逆性，实解析逆函数定理给出原点处唯一的实解析解芽。

令 $w=(x,\lambda)$、$R=2^{-16}$、$r=2^{-30}$。各范数采用展开坐标的 Euclidean 范数，对应场和读出的 Frobenius 范数。球算术给出 $\|J_{ES}\|_{\rm op}\le\|J_{ES}\|_F<51$。用 Frobenius 范数的次乘性和三因子乘积逐项作差可得

$$
\|\nu(x)\|\le\|x\|^3,\qquad
\|\nu(x)-\nu(x')\|\le 3R^2\|x-x'\|\quad
(\|x\|,\|x'\|\le R).
$$

把方程写成压缩映射

$$
T_z(w)=M_S^{-1}\binom{-J_{ES}\nu(x)}{\operatorname{vec}z}.
$$

当 $\|z\|_F\le r$ 且 $\|w\|\le R$，有 $\|T_z(w)\|\le 3000(r+51R^3)<R/5$。其 Lipschitz 常数至多 $3\cdot3000\cdot51R^2<1/1000$。两个比较均由有理算术核验。因此闭球内有唯一解，且原点附近它与实解析解芽一致。相同导数估计也给出闭球内每个解处的可逆性，因为 $\|M_S^{-1}\mathrm D_w(J_{ES}\nu(x),0)\|<1$。

三个站在非零读出时确有占据。令 $D_{S,i}$ 为 $M_S^{-1}\binom{0_{27\times9}}{I_9}$ 中对应站 $i$ 的九行。对全部 60 个 $D_{S,i}$，球算术验证 $\sigma_{\min}(D_{S,i})>1/100$。固定点方程给出

$$
\|w\|\le\frac{3000}{1-3000\cdot51R^2}\|z\|_F<3001\|z\|_F
\quad (z\ne0).
$$

用固定点方程减去线性解，对每站有

$$
\|x_i-D_{S,i}\operatorname{vec}z\|
\le 3000\cdot51\cdot3001^3\|z\|_F^3
<\tfrac1{100}\|z\|_F
\quad(0<\|z\|_F\le r).
$$

故 $x_i\ne0$。空站集合此时恰为 $E$。例如，把源实验采用的参考向量 $(0.8616,0.00311,0.00000615)$ 放在对角线上并乘以 $2^{-31}$，所得矩阵在球内，三个奇异值的比例保持原值。这里共同尺度可自由选取，例子只检验质量比例。 [参考汤川参数](https://github.com/the-omega-institute/trureturing-experiments/blob/094757d102fa9130d1137483e5f1458e29a17e38/experiments/ch39-omega-research/replay/ch39-shell-gw-higgs-low-band.py)

## 两站排除与完整驻点反例

对任意覆盖候选支撑的站对 $S$，以 $P_E=I-Z_E^\dagger(Z_EZ_E^\dagger)^{-1}Z_E$ 投影到 $\ker Z_E$。逐对认证 $Z_EZ_E^\dagger$ 正定以及

$$
\sigma_{\min}(P_EQ_{ES})>\alpha,\qquad
\|P_EJ_{ES}\|_{\rm op}<\beta .
$$

对径站对取 $(\alpha,\beta)=(16.6,14.5)$，其余站对取 $(14.5,13.5)$。当每站 $\|X_i\|_{\rm op}\le1$，有 $\|\nu(x)\|_2\le\|x\|_2$。对非零场，取 $f=P_EQ_{ES}x$ 与 $\eta=-f/\|f\|_2$。于是 $Z_E\eta=0$，且斜率严格小于 $-2(\alpha-\beta)\|x\|_2\le-2\|x\|_2$。一站场任选含该站的站对即可。三站闭球内的非零解则通过实际空站的一阶检验，因而三站是这个幅度域内的最小支撑数。

完整的固定读出驻点另要求 $g_S=Z_S^\dagger\lambda$。三站块矩阵可逆意味着 $Z_E^\dagger$ 单射，所以检验这条额外方程时乘子已经由空站梯度唯一决定。取 $\mu=0$、$S=(0,1,2)$ 与 $z=tE_{00}$，其中 $E_{00}$ 是只有左上角为 $1$ 的矩阵单位。记 $(x',\lambda')$ 为该分支对实 $t$ 在零点的导数，它等于 $M_S^{-1}\binom{0}{\operatorname{vec}E_{00}}$。在 $S$ 上，完整梯度的线性部分为 $Q_{SS}x$，因此完整驻点残差的一阶系数是 $Q_{SS}x'-Z_S^\dagger\lambda'$。复算给出其范数大于 $1$，数值约为 $251.208576462$。残差在所有足够小的非零实 $t$ 上非零。此时完整半梯度在 $\ker Z$ 的投影非零，取其反向便得到同时适用于固定读出问题和自由问题的下降方向。

## 复算

把脚本与固定提交的公开源码放在同一 `replay/` 目录。需要 Python 3、`python-flint` 和 NumPy。复算先核对 14 个源码的 SHA-256，再在 288 位精度下构造矩阵。读出、输运与零模由公开同目录脚本生成。本次使用 Python 3.12.13、python-flint 0.9.0、NumPy 2.5.4，退出码为 0。 [固定提交的公开复算目录](https://github.com/the-omega-institute/trureturing-experiments/tree/094757d102fa9130d1137483e5f1458e29a17e38/experiments/ch39-omega-research/replay) · [本次复算脚本](ch39-three-site-empty-variations-fixed-yukawa.py)

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B ch39-three-site-empty-variations-fixed-yukawa.py
```

| 检查 | 复算结果 |
| --- | --- |
| 第 43 枚正零点 | 两端点计数 42、43 |
| 15 个站对 | 三类正顺序主子式分别为 135、270、270 |
| 20 个三站复块 | 行列式模均大于 $3.14\times10^{15}$，720 个正顺序主子式 |
| 60 个逐站导数块 | 行列式模均大于 36598，540 个正顺序主子式 |
| 三次系数 | $\max_S\|J_{ES}\|_F<51$，计算所得最大上界约为 50.91168825 |
| 压缩映射及支撑 | 自映射比例 $\le 98323125/536870912$，Lipschitz 上界 $57375/536870912$，逐站线性化误差除以 $\|z\|_F$ 严格小于 $1/100$ |

结论限于第 43 枚实际正零点、给定六站输运、给定迹系数和完整上型 Wilson 压缩。两站排除使用每站算子范数上界 $1$，三站存在唯一性使用上述局部双球。这个模型内结果给出空站一阶检验的支撑边界。绝对质量标定、其他费米子部门的共同动力学和更高阶变分仍待研究。原第 39 章提出的四问仍开放。 [原书 §33.9 的四问](https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)
