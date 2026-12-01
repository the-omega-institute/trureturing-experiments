# 第 43 枚实际零点的六站六次迹作用：固定完整上型 Wilson 矩阵的全幅度下降定理

## 模型与结论

在固定的六站 Wilson 模型中，站号为 $0,\ldots,5$，每站场 $X_i\in\mathbb C^{3\times3}$。将它们按站排成矩阵 $X=\operatorname{diag}(X_0,\ldots,X_5)\in\mathbb C^{18\times18}$。取源实验的跃迁矩阵 $A,B_0$，记 $C=-B_0$，并设

$$
H=\operatorname{diag}(A,C),\qquad
W(X)=\begin{pmatrix}0&X\\X^\dagger&0\end{pmatrix},\qquad D=H+W(X).
$$

站点、相位及有向输运沿用固定实验提交 `094757d102fa9130d1137483e5f1458e29a17e38`。具体地，`hops()` 给出非对径异站的块 $A_{ij}=-s_{ij}U_{ij}$、$(B_0)_{ij}=U_{ij}$，其中 $s_{ij}$ 来自 `transported_spectra()`，$U_{ij}$ 是从站 $j$ 向站 $i$ 的味输运。其余块为零。反向输运为伴随，故 $A,C,D$ 厄米。两角取

$$
p=\gamma(\theta_5-\theta_3),\quad
q=\gamma(\theta_7-\theta_3),\quad
\theta_d=\arccos(1-d/26),
$$

其中 $\gamma$ 是黎曼 ζ 函数第 43 枚实际正零点的纵坐标。复算独立核对

$$
129.57870419995605098576803390617997360864095
<\gamma<
129.57870419995605098576803390617997360864096.
$$

两个端点的零点计数分别为 42 和 43。本结论只用这一实际零点。

考察固定六次迹作用，对任意实数 $\mu$ 定义

$$
\Phi_\mu(X)=\operatorname{Tr}(D^6-12D^4-\mu D^2/2)
 -\operatorname{Tr}(H^6-12H^4-\mu H^2/2).
$$

完整上型 Wilson 压缩为

$$
Z(X)=\sum_{i=0}^5 \phi_i L_i^T X_i^T R_i\in\mathbb C^{3\times3}.
$$

这里 $\phi_i$ 为源实验的自旋相位，$L,R\in\mathbb C^{18\times3}$ 是对应正负荷的 Wilson 零模正交基，$L_i,R_i$ 是各自的三行站块。转置 $T$ 与伴随 $\dagger$ 按上式严格区分。压缩公式沿用源代码 `compressed_yukawa()`，包括全部九个复矩阵元。[固定提交的源实验](https://github.com/the-omega-institute/trureturing-experiments/tree/094757d102fa9130d1137483e5f1458e29a17e38/experiments/ch39-omega-research/replay) · [跃迁与双手征矩阵](ch39-shell-gw-quartic-spectral-action.py) · [Wilson 零模基](ch39-shell-gw-local-yukawa.py) · [相位](ch39-shell-gw-higgs-low-band.py) · [六次矩与压缩公式](ch39-shell-gw-sextic-spectral-mode.py)。

**定理（书面证明与严格球算术证书）。** 对每个非零、至多支撑在两个站上的场 $X$，任取覆盖其支撑的两站集合 $S$，令 $E=S^c$。存在仅支撑在 $E$ 的变分 $\Delta X$，满足

$$
\|\Delta X\|_F=1,\qquad
Z(X+t\Delta X)=Z(X)\quad(t\in\mathbb R),
$$

并且同时对全部 $\mu\in\mathbb R$ 有

$$
\left.\frac{d}{dt}\Phi_\mu(X+t\Delta X)\right|_{t=0}
<-\frac{\|X\|_F}{128}.
$$

范数为原作用无量纲单位下的 Frobenius 范数。全部非零幅度均包含在量词内，各站允许任意复矩阵。因而这样的场即使命中三代上型质量，仍不能成为全场空间或固定完整 $Z$ 的局部极小元。同一方向适用于任意 $\mu$。

## 空站半梯度与精确保压缩

令 $\mathcal L$ 表示取六个站对角块。对实参数变分，迹的循环性给出

$$
\frac{d}{dt}\Phi_\mu(X+t\Delta X)\bigg|_0
=2\operatorname{Re}\operatorname{Tr}\left[
(\Delta X)^\dagger\mathcal L(6D^5-48D^3-\mu D)_{LR}\right],
$$

其中下标 $LR$ 取右上 $18\times18$ 手征块。系数 2 来自上、下两个互为伴随的块。

在 $E$ 的站对角块中，凡展开字首或字尾含有 $W$ 的项均为零，因为 $X_E=0$。含偶数个 $W$ 的字贡献到手征对角块。于是 $D^5$ 中剩余三次场项仅有 $HW^3H$，其右上块是 $AXX^\dagger XC$。$D^3$ 中的三次场项以及 $\mu D$ 的右上空站块均为零。

定义复线性算子

$$
\begin{aligned}
Q(U)&=\mathcal L\left[6\sum_{k=0}^4 A^{4-k}UC^k
 -48\sum_{k=0}^2 A^{2-k}UC^k\right],\\
J(U)&=6\mathcal L(AUC).
\end{aligned}
$$

逐站按行向量化，先按站号、再按行号、最后按列号排列。令

$$
x=\operatorname{vec}(X_S),\qquad
y=\operatorname{vec}((XX^\dagger X)_S).
$$

每个向量有 18 个复坐标。空站半梯度为 $g_E=Q_{E,S}x+J_{E,S}y\in\mathbb C^{36}$。特别地，质量项的空站导数严格为零。

令 $Z_E$ 是从空站的 36 个复坐标到 $\operatorname{vec} Z$ 的 $9\times36$ 矩阵。按上述转置约定，其整场矩阵的第 $(a,b)$ 行、第 $(i,r,s)$ 列为 $\phi_i (L_i)_{sa}(R_i)_{rb}$。证书逐对证明 $Z_E Z_E^\dagger\succ0$，故

$$
P=I_{36}-Z_E^\dagger(Z_E Z_E^\dagger)^{-1}Z_E
$$

是到 $\ker Z_E$ 的正交投影。记

$$
M=P[\,Q_{E,S}\ \ J_{E,S}\,],\qquad
w=\binom{x}{y},\qquad f=Mw=Pg_E.
$$

若 $f\ne0$，取 $\Delta x_E=-f/\|f\|_2$、$\Delta x_S=0$，并还原为站对角矩阵 $\Delta X$。线性与 $Z_EP=0$ 保证所有实 $t$ 上的完整矩阵恒等式。利用 $P^\dagger=P=P^2$，作用导数恰等于 $-2\|f\|_2$。

## 对全部幅度成立的厄米二次型证书

对每个覆盖站对 $S$，构造一个 $18\times18$ 的站块对角厄米乘子 $B=\operatorname{diag}(B_s:s\in S)$。每个 $B_s$ 是以下 18 个厄米矩阵的实线性组合。

按 $a=0,1,2$、$b=a,\ldots,2$ 的次序，先取实对称矩阵 $H_{ab}=E_{ab}+E_{ba}$（对角元只取一次），再在 $a\ne b$ 时取 $i E_{ab}-i E_{ba}$。对每个这样的 $H$，依次放入左乘矩阵 $H\otimes I_3$ 和右乘矩阵 $I_3\otimes H^T$。每站的 18 个系数均是整数除以 4096。十五对的全部 540 个分子已嵌入复算脚本。

令

$$
F=I_{18}-iB,\qquad
T=\frac12\begin{pmatrix}0&F\\ F^\dagger&0\end{pmatrix}.
$$

对真实的场向量及其三次乘积，$\langle x,By\rangle$ 为实数。因为左乘项对应

$$
\operatorname{Tr}(X_s^\dagger H X_s X_s^\dagger X_s)
=\operatorname{Tr}\big[H(X_s X_s^\dagger)^2\big],
$$

右乘项对应

$$
\operatorname{Tr}(X_s^\dagger X_s X_s^\dagger X_s H)
=\operatorname{Tr}\big[H(X_s^\dagger X_s)^2\big].
$$

两项均为两个厄米矩阵乘积的迹，因迹循环性而为实数。于是有精确恒等式

$$
w^\dagger T w
=\operatorname{Re}(x^\dagger F y)
=\sum_{s\in S}\operatorname{Tr}((X_s^\dagger X_s)^2)>0
\qquad (X\ne0).
$$

有限证书的核心是对全部十五个站对逐一核验

$$
K_S=1024 M^\dagger M -T-\frac1{64} I_{36}\succ0.
\tag{1}
$$

此处正定性是在整个 $\mathbb C^{36}$ 上的严格矩阵不等式。由 (1) 代入实际的 $w\ne0$，得到

$$
1024\|f\|_2^2
> w^\dagger T w + \frac1{64}(\|x\|_2^2+\|y\|_2^2)
>\frac1{64}\|x\|_2^2.
$$

除以 1024 再取正平方根，$\sqrt{1024\cdot64}=256$。因此

$$
\|f\|_2>\frac{\|x\|_2}{256}
=\frac{\|X\|_F}{256}>0,
\qquad
-2\|f\|_2<-\frac{\|X\|_F}{128}.
$$

由作用的多项式光滑性，存在充分小的正 $t$ 使作用严格降低，同时完整压缩恒定。这完成定理证明。论证没有用到 $\|y\|/\|x\|$ 的上界，因此涵盖大幅度场、任意质量比及任意实质量系数。

## 严格有限复算

复算脚本使用 Python 3、NumPy 和 python-flint，所需源代码均位于同一 `replay/` 目录，源文件的内容身份由脚本中的 blob 摘要逐一核对。Wilson 零模基按源算法用有隙厄米核的符号迭代、含误差投影、线性求解和 Gram 正交化包围；其符号迭代截断误差已进入球半径。压缩投影中的逆由球矩阵线性求解得到。

对每一对分别计算 $Z_E Z_E^\dagger$ 的 9 个顺序主子式和 $K_S$ 的 36 个顺序主子式。精确矩阵按定义厄米，Sylvester 判据要求所有子式的实部球下端严格为正。脚本在 320 位精度下执行求解与正定检查，承接源程序 240–288 位预计算球的误差半径。所有乘子均为精确二进有理数。

在 `replay/` 目录运行

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B ch39-sparse-six-site-all-amplitudes-yukawa.py
```

本次以 python-flint 0.9.0 运行，退出码 0。

| 证书 | 严格通过数 |
| --- | ---: |
| 15 对的读出 Gram 矩阵顺序主子式 | 135/135 |
| 15 对的移位矩阵 $K_S$ 顺序主子式 | 540/540 |
| 合计 | 675/675 |

未移位矩阵 $1024M^\dagger M-T$ 的双精度最小特征值在全部十五对中最低约为 $0.0164037133$。严格下界 $1/64=0.015625$ 由上述球算术证明，浮点特征值仅作为诊断。

另外，脚本直接递推 $(D+tW(\Delta X))^k$ 在 $t=0$ 处的一次系数，独立复算两个大幅度对照场的原作用导数。所列斜率已除以 $\|X\|_F$。

| 非零支撑 | $\|X\|_F$（近似） | 归一化直接迹导数（近似） |
| --- | ---: | ---: |
| $\{0\}$ | 10.0498756211 | −2129.48635215 |
| $\{0,1\}$ | 14.4913767462 | −2782.77155591 |

两例的二次迹导数球均包含零，六次与四次迹组合导数球均与 $-2\|Pg_E\|_2$ 的球相交，且其上端严格小于 $-\|X\|_F/128$。全幅度结论由矩阵证书和解析推导确立。[独立复算脚本及全部乘子](ch39-sparse-six-site-all-amplitudes-yukawa.py)。

## 适用范围

这是固定六站有限模型的局部极小排除，涵盖完整上型 Wilson 矩阵的每个稀疏纤维。零场、三至六站场的极小性，以及其他高度、完整上下型味动力学和其他作用系数均仍待研究。六次与四次迹系数、零点和 Wilson 输运来自所选模型输入。按《量子计算的几何直觉》§33.9 的原有验收，规范交汇与阈值、格点手征三代、味谱与质子选择定则、引力连续统的四项第一性原理问题依旧开放（0/4）。本结果是有限模型内可复算的数学排除。
