# 第 36 枚高度向平滑中点移动时，二倍角先失去净三

固定公开提交 `b54bd8af` 的第 36 目标、第 35 参考、磁绕数 75 和四个倍角。沿同一个高度
$T=\gamma_{36}+u(g_{36}-\gamma_{36})$，$0\le u\le1$，磁端读第 $k$ 倍角 $75k\, T(s_{724},s_{804})\bmod1$，$k=1,2,3,4$。规范端的十二座目标塔共读 $T(s_{724},s_{804})\bmod1$，第十三座塔读固定参考 $\gamma_{35}$。这里 $s_d=[\arccos(1-d/1734)-\arccos(1-244/1734)]/(2\pi)$，$g_{36}$ 解 $1+\vartheta(g_{36})/\pi=35.5$。从第 36 枚实际零点出发的高度容差至少为 $0.00025708454728723$。闭窗结果如下，表中的有限小数是精确有理数。 [原绕数和 Wilson 核](https://github.com/the-omega-institute/trureturing-experiments/blob/b54bd8af/experiments/ch39-omega-research/replay/ch39-zero36-small-magnetic-winding.md)

| 高度闭窗 | 四个可逆磁核的净指数 | 原参数盒 $B$ 内的规范根 |
| --- | --- | --- |
| $[\gamma_{36},114.3204780]$ | $(3,3,0,1)$ | 每个 $t\in[0,1]$ 恰一 |
| $[114.3204784,114.3204786]$ | $(3,2,0,1)$ | 每个 $t\in[0,1]$ 恰一 |

二倍角的**第一个奇异高度**在 $(114.3204780,114.3204784)$ 内，夹逼宽 $4\times10^{-7}$。由闭区间覆盖，二倍角在左端之前一直可逆且净三。到右端已变为可逆净二，连续 Hermitian 谱在两个有理端点之间必须碰到零。首角、三倍角和四倍角在从实际端到失败窗右端的整个区间都可逆，指数分别为 $3,0,1$。因此第一个失去可逆净三的倍角是二倍角。夹逼内的奇异点个数未判定。成功半径对应 $u\approx0.00342578$，失败窗约为 $u\in[0.00343111,0.00343378]$。书中四问仍开放。

## 统一的 Schur 扰动界

沿用 $13^4$ 周期格、闭合五链、单位颜色链和质量 $139/40$。固定公开证书重建 $G$、425 条改边和 259 个改边站，确认自由 Wilson 隙大于 $1/10$。压缩后的 $1036$ 阶矩阵为 $S_k(T)=G^{-1}+K_k(T)$，自由 Schur 惯性为 $(518,518)$，净指数为 $n_-(S_k)-518$。全核与 $S_k$ 在同一高度同时奇异或同时可逆。计算中使用共同的 Hermitian 近似逆 $A$，并用 Arb 验证 $\|G^{-1}-A\|_2<10^{-9}$。 [自由核、压缩与 Woodbury 界](ch39-free-torus-magnetic-cover.md#完整核schur-块与闭盒证书)

对标签 $(p_e,q_e)$ 的一条改边，令 $\omega_e=150\pi(p_es_{724}+q_es_{804})$。该边的相位是 $\exp(i k\omega_e T)$，相位乘的自旋系数是 $\gamma_5(\gamma_j-I)/2$，其算子范数为 1。每条边按两端各自所在的块行计入。Arb 认证
$$
\max_v \sum_{e\ni v}|\omega_e|<586,\qquad
\max_v \sum_{e\ni v}\omega_e^2<48043.
$$

因此四个倍角共享 $\|S_k(c+d)-S_k(c)\|_2\le 586k|d|$，且其一阶 Taylor 余项至多 $48043k^2d^2/2$。两个界都对完整 Schur 算子成立。

每格的 NumPy 特征对只提出试探。把中心近似矩阵、试探基 $V$ 和对角阵 $D$ 写成 $2^{-44}$ 格点。对矩阵的原始 Arb 球逐项核对量化误差，未改边的项只核对一次。用 FLINT 精确整数点积计算 $V^*V-I$ 和 $MV-VD$，逐项的上界乘矩阵维数给出算子范数界。若 $g=\|V^*V-I\|_2<1$，极分解的酉因子 $U$ 满足 $\|U-V\|_2\le g$。因此 $U^*S_k(c)U$ 与 $D$ 的算子范数差可用 Arb 所围的方程残差、$g(\|M\|_2+\|D\|_2)$、中心矩阵量化误差和共同逆误差之和控制。这给出从中心按序谱到整个闭格的严格合同界。二倍角奇异夹逼的两端还直接用复 Arb 矩阵乘法检验带隙的正负子空间合同，两端分别得到 $(521,515)$ 和 $(520,516)$。

靠近零模的闭格使用同一扰动界的准线性版本。固定中心提出的单位试探列 $v$，写
$$
 S_k(T)=\begin{pmatrix} a & b^*\\ b & D_\perp\end{pmatrix},
 \qquad f=a-b^*D_\perp^{-1}b .
$$
中心按序谱和 $\|b(c)\|_2$ 认证压缩 $D_\perp(c)$ 的惯性。Weyl 界在整格保留其谱隙 $d_\perp>0$。对 $a(T)$ 和 $b(T)$ 分别包住中心值、一阶导数和统一 Taylor 余项。用 $\|b\|_2^2/d_\perp$ 围住 Schur 修正的绝对值。若 $f$ 全格与零分离，则由合同得到完整 Schur 惯性，其谱隙至少为 $\min(d_\perp,|f|)/(1+\|b\|_2/d_\perp)^2$。未通过的闭格二分。所有成功闭格相接覆盖到表中的有理端点。

| 磁阶与覆盖终点 | 闭格数 | 准线性格数 | Schur 隙下界乘 $10^{15}$ |
| --- | ---: | ---: | ---: |
| 首角至 $114.3204786$ | 9 | 9 | 1322026967032 |
| 二倍角至 $114.3204780$ | 42 | 42 | 152659523 |
| 三倍角至 $114.3204786$ | 1 | 0 | 263982623285306 |
| 四倍角至 $114.3204786$ | 26 | 26 | 771899700224 |
| 二倍角失败窗 | 1 | 1 | 212908502 |

## 原规范盒的连续强度

$\gamma_{36}$ 和 $\gamma_{35}$ 由 Arb 球与两侧全零点计数核对编号。平滑中点由 Arb 的 $\log\Gamma$ 两端异号以及 $\tfrac12(\operatorname{Re}\psi(1/4+iT/2)-\log\pi)>0$ 认证。第 35 参考全程在原参考角盒内。第 36 目标路径在 $[\gamma_{36},114.3203064]$ 留在原 $X$ 内，随后先遇到 804 角上边界，交面高度在 $(114.3203064109,114.3203064110)$。本实验沿高度重新认证了后四个相接闭段，继续使用原 $B=[-0.435,-0.427]\times[28.51,28.76]$ 和每个连续反馈强度 $t\in[0,1]$。 [固定闭盒的存在、唯一与连续性](https://github.com/the-omega-institute/trureturing-experiments/blob/fcb5c88f840f89138ca3ed7ab9a12858fc331fbd/experiments/ch39-omega-research/replay/ch39-all-strength-gauge-root-continuation.md)

后四段取有理中点，按十九站边的相位速度在整个高度段包住每个荷的九个轻本征值。沿用原 Dirichlet-to-Neumann 铅笔对能量的单调界、完整反馈向内映射和矩阵味伴随。原参考角盒仍整盒使用。参数映射在 $B$ 四面的向内裕量均严格为正，范数 $\max(|\Delta w|,|\Delta L|/16)$ 下的压缩常数均小于 $0.171$。于是对于这些高度、原参考盒中每个角和每个 $t\in[0,1]$，$B$ 内恰有一个根。根对高度、参考角和反馈强度联合连续，四个小闭段与前段的唯一根在公共端点相合。

## 复算

使用 Python 3.12、NumPy 和 python-flint，FLINT 与 BLAS 各一线程。参数一指向已解压的 `fcb5c88f` 固定公开包。参数二是原 `ch39-all-strength-gauge-root-neighborhood.py` 的标准输出，SHA-256 为 `222381089dcd4dc2271201d90383e579e7af8c6abe0d889cb6a21e4d97c5e2cc`。在本书工作树中，可直接使用 `.cache/ch39-zero36-small-magnetic-winding.zCyBXxbH/fcb5c88f` 和同级的 `gauge.json`。程序核对输入摘要并重跑规范唯一性，再验证四个完整前缀、二倍角失败窗和夹逼两端。 [固定公开 ZIP](https://github.com/the-omega-institute/trureturing-experiments/blob/fcb5c88f840f89138ca3ed7ab9a12858fc331fbd/experiments/ch39-omega-research/ch39-omega-math-replay.zip) · [复算源](ch39-zero36-magnetic-height-crossings.py)

~~~sh
python3 -B ch39-zero36-magnetic-height-crossings.py /path/to/fcb5c88f /path/to/gauge.json
~~~
