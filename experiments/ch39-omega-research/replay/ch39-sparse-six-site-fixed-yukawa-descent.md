# 第 43 枚实际零点上固定汤川矩阵时的六站下降方向

在第 43 枚黎曼 ζ 正零点的六站 Wilson 模型中，设非零场 $X$ 至多占据两站，每站的算子范数至多为 $1$。对任意实数 $\mu$，下文指定的六次迹作用 $\Phi_\mu$ 都有一个 Frobenius 单位下降方向 $\Delta X$，只在覆盖站对以外的四站取值。沿整条直线 $X+t\Delta X$，上型 $3\times3$ 复汤川矩阵逐项相同。在 $t=0$ 的斜率严格小于 $-2\|X\|_F$。因此，即使精确命中三代质量，满足这些条件的场也无法在固定完整读出的场空间中成为局部极小。

## 模型与允许的变分

站号为 $0,\dots,5$，取六个 $(1,3,4)$ 的坐标排列及原编号。对径站对为 $(0,1),(2,3),(4,5)$。取 $\gamma=\operatorname{Im}\rho_{43}$，以 $\theta_d=\arccos(1-d/26)$ 定义 $p=\gamma(\theta_5-\theta_3)$、$q=\gamma(\theta_7-\theta_3)$。复算用 Arb 包住 $\rho_{43}$，其临界线实部为 $1/2$，纵坐标位于

$$
(129.57870419995605098576803390617997360864095,\quad
  129.57870419995605098576803390617997360864096).
$$

两端点的正零点计数分别为 $42,43$，以重数计。[站点编号](https://github.com/the-omega-institute/trureturing-experiments/blob/094757d102fa9130d1137483e5f1458e29a17e38/experiments/ch39-omega-research/replay/ch39-shell-gw-face-flux.py#L27-L39) · [算术角与输运](https://github.com/the-omega-institute/trureturing-experiments/blob/094757d102fa9130d1137483e5f1458e29a17e38/experiments/ch39-omega-research/replay/ch39-shell-gw-quartic-spectral-action.py#L7-L28)

每站有任意复矩阵 $X_i\in\mathbb C^{3\times3}$，嵌入为 $X=\operatorname{diag}(X_0,\ldots,X_5)$，共 $108$ 个实自由度。令 $(A,B)$ 为原 `hops()` 的两个 $18\times18$ 矩阵，$C=-B$。在边 $j\to i$ 上，$B_{ij}$ 是味输运块，$A_{ij}=-s_{ij}B_{ij}$，其中 $s_{ij}$ 为自旋输运相位。站自身及对径块为零。反向味输运为原输运的伴随，自旋相位满足 $s_{ji}=\overline{s_{ij}}$，故 $A,C$ 都厄米。双手征矩阵和相对迹作用取为

$$
H=\begin{pmatrix}A&0\\0&C\end{pmatrix},\qquad
W(X)=\begin{pmatrix}0&X\\X^\dagger&0\end{pmatrix},\qquad D=H+W(X),
$$

$$
\Phi_\mu(X)=\operatorname{Tr}\bigl(D^6-12D^4-\tfrac{\mu}{2}D^2\bigr)
-\operatorname{Tr}\bigl(H^6-12H^4-\tfrac{\mu}{2}H^2\bigr).
$$

右下块的负号来自原 `full(A,B,X)`，负四次系数 $-12$ 是此处所检作用的输入。[倍增矩阵及原迹约定](https://github.com/the-omega-institute/trureturing-experiments/blob/094757d102fa9130d1137483e5f1458e29a17e38/experiments/ch39-omega-research/replay/ch39-shell-gw-quartic-spectral-action.py#L31-L57) · [自旋相位与味输运](https://github.com/the-omega-institute/trureturing-experiments/blob/094757d102fa9130d1137483e5f1458e29a17e38/experiments/ch39-omega-research/replay/ch39-shell-gw-higgs-low-band.py#L36-L59) · [有向味链](https://github.com/the-omega-institute/trureturing-experiments/blob/094757d102fa9130d1137483e5f1458e29a17e38/experiments/ch39-omega-research/replay/ch39-shell-gw-symmetric-links.py#L15-L32)

固定 Wilson 零模基 $L=\mathrm{zero\_basis}(1)$、$R=\mathrm{zero\_basis}(-1)$。$L_i,R_i$ 为第 $i$ 站的三行，$\phi_i$ 为同站的自旋相位。令

$$
Z(X)=\sum_{i=0}^5\phi_i L_i^{\mathsf T}X_i^{\mathsf T}R_i.
$$

两个转置均为普通转置，所以 $Z$ 对 $X$ 复线性。固定 $Z$ 便固定全部九个复数矩阵元，也固定按同一正尺度读取的奇异值。复算重查 Wilson 核在 $\pm1/100$ 处的惯性与反手征零模的排除条件。原基底算法用实谱上的多项式迭代包住符号矩阵，再解零空间尾块并作 Gram 归一化。[Wilson 核与零模检验](https://github.com/the-omega-institute/trureturing-experiments/blob/094757d102fa9130d1137483e5f1458e29a17e38/experiments/ch39-omega-research/replay/ch39-shell-gw-selected-zero.py#L35-L40) · [零模基底](https://github.com/the-omega-institute/trureturing-experiments/blob/094757d102fa9130d1137483e5f1458e29a17e38/experiments/ch39-omega-research/replay/ch39-shell-gw-local-yukawa.py#L20-L53) · [完整压缩公式](https://github.com/the-omega-institute/trureturing-experiments/blob/094757d102fa9130d1137483e5f1458e29a17e38/experiments/ch39-omega-research/replay/ch39-shell-gw-sextic-spectral-mode.py#L32-L41)

取任意覆盖 $\operatorname{supp}X$ 的两站集合 $S$，令 $E=S^{\mathrm c}$。结论对每一个这样的 $S$、所有 $X\ne0$ 且 $\max_{i\in S}\|X_i\|_{\rm op}\le1$ 的场，以及每个 $\mu\in\mathbb R$ 成立。变分固定零点、输运、Wilson 基底、作用系数、$\mu$ 和 $X_S$，在 $E$ 上允许任意复站块，只受 $Z(\Delta X)=0$ 约束。新增站可被占据。由于 $\|\Delta X\|_F=1$，在 $|t|\le1$ 时，每个空站的扰动块算子范数仍至多为 $1$。因此结论同时排除固定 $Z$ 的子空间及其逐站范数闭域中的局部极小，也排除在这两个域中放开 $Z$ 后的局部极小。如果把稀疏支撑也作为硬约束，证明使用的直线超出该约束。

$X=0$ 排除在此结论之外。$\Gamma=\operatorname{diag}(I_{18},-I_{18})$ 满足 $\Gamma D(X)\Gamma=D(-X)$，故 $\Phi_\mu$ 对 $X$ 为偶函数，零场处所有一阶方向导数均为零。

## 从迹作用到固定读出的方向

用 $\operatorname{loc}$ 取 $18\times18$ 矩阵的六个站对角块，用下标 $LR$ 取 $36\times36$ 矩阵的右上手征块。迹的循环性给出原作用的实方向导数

$$
\mathrm d\Phi_\mu(X)[\Delta X]
=2\operatorname{Re}\operatorname{Tr}\!
 \left[(\Delta X)^\dagger\operatorname{loc}
 \bigl((6D^5-48D^3-\mu D)_{LR}\bigr)\right].
$$

在 $E$ 的站对角块中，积首或积尾是 $W$ 的字为零，因为 $W$ 在该站的行和列都为零。只有奇数枚 $W$ 的字能到达右上块。一枚 $W$ 时，$H^{m-1-k}WH^k$ 的右上块为 $A^{m-1-k}XC^k$。三枚 $W$ 时，$D^5$ 只剩 $HW^3H$，其右上块为 $A(XX^\dagger X)C$。$D^3$ 的三枚 $W$、$D^5$ 的五枚 $W$ 及 $-\mu D$ 的右上块在空站都为零。

按站号、块内按行展平。令 $x=\operatorname{vec}(X_S)$、$y=\operatorname{vec}((XX^\dagger X)_S)$。定义站对角块上的复线性映射

$$
\begin{aligned}
Q(U)&=\operatorname{loc}\!\left(
6\sum_{k=0}^{4}A^{4-k}UC^k-48\sum_{k=0}^{2}A^{2-k}UC^k\right),\\
J(U)&=6\operatorname{loc}(AUC).
\end{aligned}
$$

那么空站上的半梯度是 $g_E=Q_{E,S}x+J_{E,S}y$。这里 $Q_{E,S}$、$J_{E,S}$ 只取从 $S$ 到 $E$ 的矩阵块。脚本把 $Q$ 逐元与原六次及四次迹的二次系数组合对照，核对 $C^k=(-1)^kB^k$ 及系数 $6,-48$。[公用二次系数](https://github.com/the-omega-institute/trureturing-experiments/blob/094757d102fa9130d1137483e5f1458e29a17e38/experiments/ch39-omega-research/replay/ch39-shell-gw-sextic-spectral-mode.py#L16-L25)

记 $B_E$ 为从 $E$ 的 $36$ 个复数坐标到 $\operatorname{vec}Z$ 的 $9\times36$ 矩阵。站 $i$ 的输入 $(X_i)_{uv}$ 对输出 $Z_{ab}$ 的系数为 $\phi_i(L_i)_{va}(R_i)_{ub}$。证书给出 $B_EB_E^\dagger\succ0$，故

$$
P_E=I_{36}-B_E^\dagger(B_EB_E^\dagger)^{-1}B_E
$$

为到 $27$ 维复零空间 $\ker B_E$ 的正交投影。球算术证实下列三个厄米矩阵的顺序主子式严格为正。

$$
B_EB_E^\dagger,\quad
(P_EQ_{E,S})^\dagger(P_EQ_{E,S})-\alpha^2 I_{18},\quad
\beta^2 I_{18}-(P_EJ_{E,S})^\dagger(P_EJ_{E,S}).
$$

| 覆盖站对 $S$ | 对数 | $\alpha$ | $\beta$ | 归一化斜率的严格上界 |
| --- | ---: | ---: | ---: | ---: |
| $(0,1),(2,3),(4,5)$ | 3 | 16.6 | 14.5 | $-4.2$ |
| 其余站对 | 12 | 14.5 | 13.5 | $-2$ |

每对检查 $9+18+18$ 个顺序主子式，三类共 $135+270+270=675$ 个。由 Sylvester 判据，
$\sigma_{\min}(P_EQ_{E,S})>\alpha$ 且 $\|P_EJ_{E,S}\|_{\rm op}<\beta$。

取 $f=P_EQ_{E,S}x$。因为 $x\ne0$，有 $\|f\|_2>\alpha\|x\|_2$。令

$$
(\operatorname{vec}\Delta X)_S=0,\qquad
(\operatorname{vec}\Delta X)_E=-f/\|f\|_2.
$$

此方向的 Frobenius 范数为 $1$，且 $B_Ef=0$，所以 $Z(X+t\Delta X)=Z(X)$ 对所有实数 $t$ 成立。逐站有 $\|X_iX_i^\dagger X_i\|_F\le\|X_i\|_{\rm op}^2\|X_i\|_F$，故 $\|y\|_2\le\|x\|_2$。由 $P_E$ 自伴及 Cauchy–Schwarz 不等式，

$$
\begin{aligned}
\mathrm d\Phi_\mu(X)[\Delta X]
 &=-2\|f\|_2
   -2\operatorname{Re}\left\langle f/\|f\|_2,\,P_EJ_{E,S}y\right\rangle\\
 &<-2(\alpha-\beta)\|x\|_2
 \le -2\|X\|_F .
\end{aligned}
$$

$\Phi_\mu$ 是实多项式。严格负导数保证充分小的正 $t$ 保持上述约束并降低作用。证明与质量目标无关。

## 一份合成例与复算

只在第 $0$ 站反解 $9\times9$ 读出，令 $Z(X)=\operatorname{diag}(0.8616,0.00311,0.00000615)/32$。这些十进制量按精确有理数处理。单站读出行列式的球排除零，故等式由逆的定义精确成立。三个奇异值正且严格降序，$\sqrt{\sigma_2^2+\sigma_3^2}/\|Z\|_F<0.00362$。以 $(0,1)$ 为覆盖站对，直接对幂乘积的系数递推。设 $V=W(\Delta X)$，取 $M_0=I$、$N_0=0$，用 $M_{k+1}=M_kD$、$N_{k+1}=N_kD+M_kV$，则 $\operatorname{Tr}N_k$ 是 $\operatorname{Tr}((D+tV)^k)$ 的一次系数。二次迹的一次系数因支撑不相交而精确为零。六次与四次迹组合的直接球包围和投影公式的球包围相交。

将复算脚本置于固定实验版本的 `replay/` 目录，与原文件放在一起。需要 Python 3、`python-flint`、`numpy` 与 `sympy`。后两者由原模型的同目录依赖加载。复算只使用这些已安装的依赖和同目录文件。[固定实验目录](https://github.com/the-omega-institute/trureturing-experiments/tree/094757d102fa9130d1137483e5f1458e29a17e38/experiments/ch39-omega-research/replay) · [复算脚本](ch39-sparse-six-site-fixed-yukawa-descent.py)

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B ch39-sparse-six-site-fixed-yukawa-descent.py
```

```text
python-flint 0.9.0, 288 bits
positive zero 43, endpoint counts (42, 43)
public quadratic and Yukawa conventions checked
15 station pairs, positive leading minors (readout, linear, cubic) = [135, 270, 270]
synthetic example, Frobenius norm = [0.710952143938195846 +/- 7.77e-20]
direct trace slope = [-79.7475732152906812 +/- 2.57e-17]
normalized slope = [-112.170100189223509 +/- 7.82e-17]
```

若用作前瞻留出检验，先封存独立标定方提交的 $X$、$\mu$、覆盖站对 $S$ 和完整 $Z(X)$。可预先沿用合成例的质量门，要求三奇异值皆正且 $\sqrt{\sigma_2^2+\sigma_3^2}/\|Z\|_F<0.00362$。单站有多个覆盖对时可预先约定取字典序首对。空站斜率及其投影留给评估方，封存后按上式确定方向，再用原迹递推核验归一化斜率 $h=\mathrm d\Phi_\mu(X)[\Delta X]/\|X\|_F$。若球的上端小于 $0$，即可排除局部极小。上端小于 $-2$ 则同时核实定量界。确认输入满足全部假设后，若球的下端达到 $-2$，定量界即被证伪。若球跨越所检边界，该项保留未决。此次执行使用一份人为指定读出的合成例。独立标定候选的前瞻留出仍待执行。

这是一项有限模型的手工推导和严格区间核算。若把幅度界改为 $r$，证明给出的下降保证以 $\beta r^2<\alpha$ 为限。任意幅度下的排除、三站及以上的真空选择、其他零点、其他部门和混合矩阵的共同动力学仍待研究。原第 39 章四问均开放。[《量子计算的几何直觉》§33.9 四问](https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [《Ω 统一》开放路线图](https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q3-unified-flavor-and-proton)
