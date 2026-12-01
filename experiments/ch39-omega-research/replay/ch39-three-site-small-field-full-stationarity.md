# 六站六次迹模型的三站小场驻点排除

在第 43 枚实际正黎曼零点的六站 Wilson 模型中，对任意实数 $\mu$，每个支撑至多三站、且 $0<\|x\|_F\le 2^{-8}$ 的场，都有保持完整上型 Wilson 压缩 $Z(x)$ 的严格下降方向。因此这些场在固定压缩的纤维和自由六站场空间中均无驻点。变分可使用全部六站。若小场通过空站一阶检验，完整驻点方程在占站上的残差范数仍大于 $\sqrt{1+\mu^2}\,\|x\|_F/50$。

对任意三站集合和每个 $0<\|z\|_F\le 2^{-14}$，在场半径 $2^{-8}$ 内存在唯一通过空站检验且压缩为 $z$ 的场，三个指定站均有非零场值。该场的占站残差大于 $\sqrt{1+\mu^2}\,\|z\|_F$。

## 固定输入和精确半梯度

站号为 $0,\ldots,5$，对径站是 $i\mathbin{\mathtt{xor}}1$。记 $U=\operatorname{diag}(U_i)$，其中 $U_i\in\mathbb C^{3\times3}$。将站块依站号按行展开为 $x$。向量用 Euclidean 范数，场和压缩矩阵用 Frobenius 范数，线性算子用诱导范数。取源实验的跃迁 $A_0,B_0$，置 $C_0=-B_0$，并设

$$
H=\operatorname{diag}(A_0,C_0),\qquad
W=\begin{pmatrix}0&U\\U^\dagger&0\end{pmatrix},\qquad M=H+W .
$$

跃迁采用 $\gamma_{43}(\theta_5-\theta_3)$ 和 $\gamma_{43}(\theta_7-\theta_3)$，其中 $\theta_d=\arccos(1-d/26)$。复算核对第 43 枚零点的实部为 $1/2$，下列两个端点的正零点计数分别为 42 和 43。

$$
129.57870419995605098576803390617997360864095
<\gamma_{43}<
129.57870419995605098576803390617997360864096 .
$$

每站有四条非对径异站跃迁。源函数 link 在非最短边给出单位矩阵，在最短边给出由三角函数构造的酉二阶子块，另有一条单位方向。最短边交换坐标值 3 和 4，因此反向交换该子块的两个坐标，得到伴随。源函数 transported_spectra 的标量边相位有单位模，反向为共轭。其分母是两个自旋子的内积模。由于各站自旋子第一分量的模 $\sqrt{26}+z_i$ 大于第二分量的模 $\sqrt{26-z_i^2}$，其中 $z_i\in\{1,3,4\}$，内积非零。由此 $A_0,C_0$ 厄米。对每站的四项块和应用 Cauchy–Schwarz，再对六站求和，得到 $\|H\|=\max(\|A_0\|,\|C_0\|)\le4$。 [跃迁与手征分块，固定提交 094757d10](https://github.com/the-omega-institute/trureturing-experiments/blob/094757d102fa9130d1137483e5f1458e29a17e38/experiments/ch39-omega-research/replay/ch39-shell-gw-quartic-spectral-action.py) · [酉输运](https://github.com/the-omega-institute/trureturing-experiments/blob/094757d102fa9130d1137483e5f1458e29a17e38/experiments/ch39-omega-research/replay/ch39-shell-gw-symmetric-links.py) · [标量相位](https://github.com/the-omega-institute/trureturing-experiments/blob/094757d102fa9130d1137483e5f1458e29a17e38/experiments/ch39-omega-research/replay/ch39-shell-gw-higgs-low-band.py)

完整读出为 $Z(U)=\sum_i\varphi_i L_i^{\mathsf T}U_i^{\mathsf T}R_i$。$L_i,R_i$ 分别为正、负荷 Wilson 零模基的站块，$\varphi_i$ 为站相位。读出矩阵的第 $(a,b)$ 行、第 $(i,r,s)$ 列系数为 $\varphi_i(L_i)_{sa}(R_i)_{rb}$。两个 $\mathsf T$ 均取普通转置。Wilson 核由厄米的壳核、反向取共轭的边相位、互为伴随的输运和实对角项构成，故精确厄米。源算法在 $\pm1/100$ 用厄米消元认证其惯性和谱隙，再用矩阵符号迭代包围对应谱投影的手征子块，把标量截断误差纳入球半径。精确投影的全空间秩为 15，所以它在指定的 18 维手征空间上至少有三维零空间。区间求解认证尾部 15 阶子块可逆，故零空间恰有三维。源算法解出首三行为单位矩阵的零模框架，再用 Cholesky 因子正交化。 [Wilson 零模基](https://github.com/the-omega-institute/trureturing-experiments/blob/094757d102fa9130d1137483e5f1458e29a17e38/experiments/ch39-omega-research/replay/ch39-shell-gw-local-yukawa.py) · [荷共轭投影和边相位](https://github.com/the-omega-institute/trureturing-experiments/blob/094757d102fa9130d1137483e5f1458e29a17e38/experiments/ch39-omega-research/replay/ch39-shell-gw-charge-conjugation.py) · [源压缩与六次迹二次项](https://github.com/the-omega-institute/trureturing-experiments/blob/094757d102fa9130d1137483e5f1458e29a17e38/experiments/ch39-omega-research/replay/ch39-shell-gw-sextic-spectral-mode.py)

作用取

$$
\Phi_\mu(U)=\operatorname{Tr}(M^6-12M^4-\mu M^2/2)
-\operatorname{Tr}(H^6-12H^4-\mu H^2/2).
$$

对实参数变分，迹的循环性给出 $\mathrm d\operatorname{Tr}(M^k)[\delta M]=k\operatorname{Tr}(M^{k-1}\delta M)$。$\delta M$ 的两个手征块互为伴随。用 $\mathcal L$ 保留站对角块，即得

$$
\mathrm d\Phi_\mu(U)[\delta U]=2\operatorname{Re}\operatorname{Tr}(\delta U^\dagger G),
\qquad G=\mathcal L[(6M^5-48M^3-\mu M)_{LR}] .
$$

含一个 $W$ 的乘积项给出线性算子 $Q$，质量项贡献 $-\mu U$。定义

$$
\begin{aligned}
Q(V)&=\mathcal L\left[6\sum_{k=0}^4 A_0^{4-k}VC_0^k
 -48\sum_{k=0}^2 A_0^{2-k}VC_0^k\right],\\
J(V)&=6\mathcal L(A_0VC_0).
\end{aligned}
$$

取任意覆盖支撑的三站集合 $S$，记 $E=S^c$。以下 $x$ 仅记录 $S$ 上的 27 个复坐标，设 $y=\nu(x)=\operatorname{vec}(U_iU_i^\dagger U_i)_{i\in S}$，将半梯度分为 $g_E,g_S$。右上块只取奇数个 $W$。在 $E$ 上，以 $W$ 开头或结尾的项都消失，所以三次项只剩 $6HW^3H$，五次项和质量项均为零。精确方程为

$$
g_E=Q_{ES}x+J_{ES}y,\qquad g_S=Q_{SS}x-\mu x+N_S(x).
$$

设 $t=\|x\|$。$M^5$ 中有 $\binom53=10$ 个三次项，每项的右上块是两枚跃迁因子和三枚 $U$ 或 $U^\dagger$ 的乘积。用一个场因子的 Frobenius 范数、其余因子的算子范数，并使用站投影不增范数，得到每项上界 $16t^3$。$M^3$ 的三次项和 $M^5$ 的五次项各有一个，故

$$
\|y\|\le t^3,\qquad
\|N_S(x)\|\le(6\cdot10\cdot16+48)t^3+6t^5=1008t^3+6t^5.
$$

## 空站消元和占站残差

令 $z=Z_Sx$，也用 $z$ 表示压缩矩阵的九维展开。空站检验要求 $\operatorname{Re}(\eta^\dagger g_E)=0$ 对所有 $\eta\in\ker Z_E$ 成立。以 $i\eta$ 再测虚部，即得条件等价于 $g_E=Z_E^\dagger\lambda$。完整固定压缩驻点还要求同一个乘子满足 $g_S=Z_S^\dagger\lambda$，自由驻点可取 $\lambda=0$。

定义

$$
D=\begin{pmatrix}Q_{ES}&-Z_E^\dagger\\Z_S&0\end{pmatrix},\quad
W_z=D^{-1}\binom{0}{I_9}=\binom{X}{\Lambda},\quad
W_y=D^{-1}\binom{J_{ES}}{0}.
$$

设 $T$ 为 $W_y$ 的首 27 行，$L_S=[Q_{SS},-Z_S^\dagger]$，$A=L_SW_z=Q_{SS}X-Z_S^\dagger\Lambda$，$B=L_SW_y$。于是空站检验与下列方程精确等价。

$$
\binom{x}{\lambda}=W_z z-W_y y,\qquad x=Xz-T\nu(x).
$$

对全部三站组合，球 Gram 证书给出 $D$ 可逆、$\sigma_{\min}(Z_E^\dagger)>1/8$，以及

$$
\sigma_{\min}([A,X])>\sigma_*=\frac{86999}{50000}=1.73998,\qquad
\|X\|<44,\quad\|T\|<2,\quad\|B\|<140,\quad\|W_z\|<3000,\quad\|W_y\|<300 .
$$

每站对应的 $9\times9$ 子块 $X_i$ 都有 $\sigma_{\min}(X_i)>1/100$，全场读出满足 $\|Z\|<1$。$Z_E^\dagger$ 单射，所以通过空站检验时乘子唯一，且 $\|\lambda\|\le3000\|z\|+300t^3$。

回代占站半梯度的残差 $f_S=g_S-Z_S^\dagger\lambda$，得到

$$
f_S=(A-\mu X)z+(N_S(x)-By+\mu Ty).
$$

将 $[A,X]$ 作用于 $(z,-\mu z)$，线性项的范数至少为 $\sigma_*\sqrt{1+\mu^2}\|z\|$。令 $R=2^{-8}$、$K=1150+6R^2$。对 $t\le R$，余项范数至多为 $(1148+2|\mu|)t^3+6t^5\le K\sqrt{1+\mu^2}\,t^3$。因此对全部实 $\mu$ 有

$$
\|f_S\|\ge\sqrt{1+\mu^2}\big(\sigma_*\|z\|-Kt^3\big).
\tag{1}
$$

## 压缩半径和任意小场

取 $r=2^{-14}$。逐站对三因子乘积作差，得 $\|\nu(x)-\nu(x')\|\le3R^2\|x-x'\|$，其中两输入均在场闭球内。若 $\|z\|\le r$，映射 $x\mapsto Xz-T\nu(x)$ 将半径 $R$ 的闭球映入自身，因为 $44r+2R^3<R$。它的 Lipschitz 常数至多为 $6R^2=3/32768$。Banach 不动点定理给出唯一场，回代给出唯一乘子。实解析隐函数定理给出该分支的解析性，因为非线性部分的导数范数严格小于 1。

对每个通过空站检验、且 $t\le R$ 的场，回代还给出

$$
(1-2R^2)t\le44\|z\|,\qquad t\le45\|z\|.
\tag{2}
$$

由于 $3000+300\cdot45R^2<3001$，有 $\|(x,\lambda)\|\le3001\|z\|$。原点的线性化为 $(Xz,\Lambda z)$，与实际解的偏差范数至多为 $300\cdot45^3\|z\|^3$。逐站有 $\|x_i-X_i z\|\le2\cdot45^3\|z\|^3$。当 $0<\|z\|\le r$，利用 $2\cdot45^3 r^2=91125/134217728<1/100$，知三个 $x_i$ 均非零。同时

$$
K45^3 r^2=\frac{3433881873375}{8796093022208}<\frac12<\sigma_*-1 .
$$

故 (1) 在非零读出分支上给出 $\|f_S\|>\sqrt{1+\mu^2}\|z\|$。

对任意场只需 $t\le R$。只要通过空站检验，(2) 即排除 $z=0$ 的非零场。结合 (1) 得

$$
\frac{\|f_S\|}{\sqrt{1+\mu^2}\,t}
\ge \sigma_*\frac{1-2R^2}{44}-KR^2
=\frac{147613894497}{6710886400000}>\frac1{50}
\qquad (0<t\le R).
$$

这一步覆盖读出超过 $r$ 的小场，也覆盖指定的三个站中有些场值实际为零的情形。

## 保持完整压缩的下降方向

空站检验失败时，将 $g_E$ 正交投影到 $\ker Z_E$，取投影的相反方向，站集 $S$ 上的变分取零。空站检验通过时，已证 $f_S\ne0$。可显式取

$$
\delta x_S=-f_S,\qquad
\delta x_E=Z_E^\dagger(Z_EZ_E^\dagger)^{-1}Z_S f_S .
$$

$Z_E$ 满行秩，故 $Z(x+t\delta x)=Z(x)$ 对任意实 $t$ 成立。从全半梯度减去 $Z^\dagger\lambda$，保压缩方向的导数不变，空站残差为零。因此 $\mathrm d\Phi_\mu[\delta x]=-2\|f_S\|^2$。由于 $\|Z_S\|<1$ 且 $Z_E$ 的最小范数右逆范数小于 8，单位方向的斜率小于 $-2\|f_S\|/\sqrt{65}$。沿该直线取充分小的正步长即严格降低作用。

也可将 $\mu$ 解释为固定二次迹的拉格朗日乘子，因为 $\operatorname{Tr}(M^2-H^2)=2\|x\|^2$。非零三站场的全场向量与压缩约束的法空间 $\operatorname{im}Z^\dagger$ 线性独立。若该向量等于 $Z^\dagger\lambda$，其空站块会迫使 $Z_E^\dagger\lambda=0$，从而全场为零。因此同时固定 $Z$ 和二次迹的约束面在该场处正则。若 $\Phi_0$ 在此约束面驻定，则存在实 $\mu$ 和复乘子 $\lambda$ 使 $g(\Phi_0)-\mu x=Z^\dagger\lambda$，与上述全域排除矛盾。将 $\Phi_0$ 的半梯度投影到该面的实切空间并取反向，得到严格下降的切向量。正则性保证有保持两个约束的局部曲线实现此切向量。

例如取 $z=2^{-15}\operatorname{diag}(0.00000615,\,0.00311,\,0.8616)$。其范数在读出闭球内，三个上型奇异值保留源参考比例。每种三站选择都有一个通过空站检验的匹配场，且上式构造的下降方向保留整个上型矩阵。整体尺度在此作为输入。 [源参考上型奇异值](https://github.com/the-omega-institute/trureturing-experiments/blob/094757d102fa9130d1137483e5f1458e29a17e38/experiments/ch39-omega-research/replay/ch39-shell-gw-higgs-low-band.py)

## 复算与量词

在公开实验同一 replay 目录运行下述命令。脚本验证公开两站证书文件的 SHA-256，并复用其源核验和矩阵构造函数。源核验覆盖 14 个原始代码文件。计算采用 320 位球精度，保留源程序较低精度计算的球半径。脚本以乘积递推独立核对原迹导数，并用复数非对称场检查转置读出、空站乘积项消失及占站三次、五次项。 [复算脚本](ch39-three-site-small-field-full-stationarity.py) · [公开两站证书 6db5683b](https://github.com/the-omega-institute/trureturing-experiments/blob/6db5683b2a13f785ddce702cb234047801c667ad/experiments/ch39-omega-research/replay/ch39-sparse-six-site-all-amplitudes-yukawa.py)

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B ch39-three-site-small-field-full-stationarity.py
~~~

本次使用 Python 3.12.13、python-flint 0.9.0、NumPy 2.5.4 和 SymPy 1.14.0，程序退出码为 0。对下界检查 $F^\dagger F-b^2I\succ0$，对上界检查 $b^2I-F^\dagger F\succ0$。精确 Gram 矩阵厄米，各顺序主子式的实部球严格为正，故由 Sylvester 判据得到正定。

| 证书 | 严格通过数 |
| --- | ---: |
| $\|Z\|<1$ | 9 |
| $\sigma_{\min}(D)>1/3000$ | 720 |
| $\sigma_{\min}(Z_E^\dagger)>1/8$ | 180 |
| $\sigma_{\min}([A,X])>1.73998$ | 360 |
| $\|X\|<44$ 与 $\|T\|<2$ | 180 + 540 |
| $\|B\|<140$、$\|W_z\|<3000$ 与 $\|W_y\|<300$ | 540 + 180 + 540 |
| 60 个站块 $\sigma_{\min}(X_i)>1/100$ | 540 |
| 合计 | 3789 |

双精度 SVD 给出最小奇异值的最小近似 $1.739994165518$，达到该显示精度的三站组合为 $(0,1,4)$、$(0,2,3)$、$(2,4,5)$。两处半径、收缩常数和残差界由有理算术核对。

空站一阶检验允许三个站承载任意足够小的上型矩阵。六站联合变分给出本次小场排除。公开两站证书覆盖一站和两站的全部非零幅度，下降方向只用空站。恰三站超出本场半径、四至六站场，以及其他零点或迹系数的情形仍待计算。原书的规范阈值与 Higgs 标定、四维格点手征三代、联合味谱与质子选择定则、洛伦兹引力连续统四问依旧开放（0/4）。 [三站空站检验](ch39-three-site-empty-variations-fixed-yukawa.md) · [两站全幅度结论](https://github.com/the-omega-institute/trureturing-experiments/blob/6db5683b2a13f785ddce702cb234047801c667ad/experiments/ch39-omega-research/replay/ch39-sparse-six-site-all-amplitudes-yukawa.md) · [原书 §33.9](https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)
