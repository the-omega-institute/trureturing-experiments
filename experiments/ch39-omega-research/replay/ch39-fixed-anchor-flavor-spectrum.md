# 两枚固定实际零点锚的低能味谱不能以迹极值选出共同平移

沿用第 9,246,927,185 与 17,407,131,733 枚正 ζ 零点、原素数对、半步 $h=702.5938195$、等权十九态壳的 $(6,7,6)$ 重数和源强 $x^2=1/24$。在固定尺度下，凡通过完整 1 TeV CKM 四角、正向 $J$ 和平方质量差比 $1/2500$ 的相对 $\pm1\%$ 窗的平移，每锚的迹和最大本征值都严格落在共同平移 $c=6/5$ 与 $c=0$ 的两个实际零点读数之间。这个同向的谱比较对每枚锚分别成立。 [原共同平移存在证明][existence] · [本次证书][data]

## 用三个对角元包围完整味窗

每枚锚的高度记为 $\gamma$，素数对分别为 $(29,443)$ 和 $(31,389)$，$L=\log(q/p)$。固定 $S_{j,r}=r^{-j/2-i\gamma j}$，行依次取 $j=2,1,0$，源列 $r=p,q$。写

$$
K=\begin{pmatrix}x^2&xC\\x\bar C&1\end{pmatrix},\quad
H=SKS^\dagger,\quad
w_j=\frac{e^{ij\gamma L}}{(pq)^{j/2}},\quad g=(S^\dagger S)_{qp}=\sum_j w_j .
$$

$H$ 是减去固定公共谱移后的原生矩阵，源常数项固定为 1。两正本征值按 $\lambda_+>\lambda_->0$ 排序，第三条为 0。用标准 CKM 约定，令 $\rho=\lambda_-/\lambda_+$。行重定相位不改变对角元，因此对任何完整味窗命中，

$$
\begin{aligned}
d_j&=\rho|V_{j2}|^2+|V_{j3}|^2,\\
2x\Re(w_j)\Re C-2x\Im(w_j)\Im C-d_j\lambda_+
  &=-\left(x^2p^{-j}+q^{-j}\right).
\end{aligned}
$$

这里的 $V_{jk}$ 按上式行序对应 $u,c,t$。角盒是 $[0.22622,0.22786]\times[0.04233,0.04317]\times[0.00369,0.00385]\times[1.116,1.162]$，质量比闭段是 $[0.000396,0.000404]$。取原表的闭盒，各轴把精确有理段等分成四份，两个锚各核对 $4^5=1024$ 盒。160 位 Arb 在每盒验证行列式排除零并包围三元线性解。下表用向外放宽的数值。这个必要条件包围覆盖所有完整 CKM 命中，包括未定位的实际平移。 [CKM 矩阵约定][ckm] · [锚高证书][anchors] · [本次复算][replay]

| 锚编号 | $\operatorname{tr}H=(1+\rho)\lambda_+$ | $\Im(gC)$ |
| ---: | ---: | ---: |
| 9,246,927,185 | $(0.9719,\ 1.0145)$ | $(-0.852,\ -0.694)$ |
| 17,407,131,733 | $(0.8291,\ 0.8665)$ | $(-0.908,\ -0.371)$ |

## 实际最近零点对照

按 $k=-1,0,1$ 对 $\gamma+c+kh$ 取实际最近正零点，记选中的高度为 $r_k$。使用同一公式 $C=\sum_k b_k e^{+iL(r_k-\gamma)}/19$，其中 $(b_{-1},b_0,b_1)=(6,7,6)$。两个 $c=0$ 的中央读数取公开已认证的简单锚点。其余十个目标用 Arb 全临界带计数和连续编号包围，逐一验证整个目标球严格位于两枚相邻零点之间，并严格处于它们的中点一侧。证书保留有向相干量、所选高度和各中点的严格距离。[FLINT 零点程序][flint] · [有向数据][data]

设 $A=(S^\dagger S)_{pp}$、$B=(S^\dagger S)_{qq}$。用迹、二阶主子式之和 $P$ 和较大根计算

$$
T=Ax^2+B+2x\Re(gC),\qquad
P=x^2(AB-|g|^2)(1-|C|^2),\qquad
\lambda_+=\frac{T+\sqrt{T^2-4P}}{2},\quad \lambda_-=\frac{P}{\lambda_+}.
$$

| 锚编号 | $c$ | 三枚实际零点编号 | $T$（约） | $\lambda_+$（约） | $\lambda_-$（约） |
| ---: | ---: | --- | ---: | ---: | ---: |
| 9,246,927,185 | $6/5$ | 9,246,924,952 / 9,246,927,188 / 9,246,929,425 | 0.7305576887654 | 0.7300965075839 | 0.0004611811814934 |
| 9,246,927,185 | $0$ | 9,246,924,947 / 9,246,927,185 / 9,246,929,421 | 1.339524799650 | 1.339197379625 | 0.0003274200253479 |
| 17,407,131,733 | $6/5$ | 17,407,129,432 / 17,407,131,736 / 17,407,134,040 | 0.7766276024559 | 0.7761394447796 | 0.0004881576762649 |
| 17,407,131,733 | $0$ | 17,407,129,429 / 17,407,131,733 / 17,407,134,037 | 1.360343336661 | 1.360118457678 | 0.0002248789827895 |

### 谱和的全局比较

按降序写三条本征值。对 $k=1,2,3$，以 $S_k(c)$ 表示前 $k$ 条本征值的和，则 $S_k(6/5)<S_k(c_{\rm fit})<S_k(0)$。第三个部分和与第二个相同。由弱主序（weak submajorization），同一个非减凸函数 $f$ 的谱和 $\operatorname{tr}f(H)$ 遵循同向弱不等式。

严格性也可直接得到。对任一相邻比较，记有较大部分和的一方为 $B$，较小者为 $A$。对 $0\le s<\lambda_+(B)$，$\sum_j(\lambda_j-s)_+$ 等于各个降序部分和减相应的 $ks$ 后与 0 取最大值。若 $A$ 的最大值由正的 $k$ 取得，$B$ 在同一项严格更大。若 $A$ 的最大值为 0，$B$ 的首项严格为正。把 $f$ 写成常量、斜率非负的线性项和以非负测度加权的 $(t-s)_+$，得到比较严格当且仅当 $f$ 在 $[0,\lambda_+(B)]$ 上非常数。

所以 $\operatorname{tr}H^r$ 对每个固定 $r\ge1$ 在两侧都严格分开。在包含 $0$ 与 $6/5$ 的平移域上，兼容平移既不能是迹或该幂谱和的全局最低，也不能是全局最高。每锚逐一成立。任意固定非负权和，只要至少一项权为正且该项在所比较谱段上有严格性，也有同样的结论。结论比较的是各锚在**同一**平移下的值，允许两锚用各自固定的正单位换算。若另加平移势 $U(c)$，要使 $\sum_i a_i T_i(c)+U(c)$ 在合格平移 $c_*$ 处达到全局最低，固定非负权 $a_i$ 至少一项为正时，必须有 $U(6/5)-U(c_*)>0.2413a_1+0.0524a_2$。 [严格区间比较][data]

## 连续平移和热源

对连续相位母模型，

$$
C(c)=e^{iLc}\frac{7+12\cos(Lh)}{19},\qquad
T'(c)=-2xL\Im(gC(c)).
$$

上述闭盒分别给 $T'>0.77$ 和 $T'>0.38$，因此任何固定非负且至少一项为正的迹权和都不能在合格连续平移处驻定。实际最近零点读出随 $c$ 分段常数，单元内部迹导数为零，边界可能跳变。对实际模型使用上面的全局值比较。 [斜率复算][data]

若谱作用取 $\operatorname{tr}e^{+\beta H}$，$\beta>0$，它是严格递增凸谱和。若取通常正能量热迹 $Z_\beta=\operatorname{tr}e^{-\beta H}$，指数则为递减凸函数。以下比较使用原生无量纲单位。

- $0<\beta\le1/10$ 时，$Z_\beta(6/5)>Z_\beta(\mathrm{fit})>Z_\beta(0)$。对每组相邻迹比较 $T_A<T_B$，用 $1-y\le e^{-y}\le1-y+y^2/2$ 得 $Z_\beta(A)-Z_\beta(B)\ge\beta(T_B-T_A)-\beta^2 T_B^2/2$。证书逐组验证 $T_B-T_A>T_B^2/20$。
- $\beta\ge20$ 时，$Z_\beta(0)>Z_\beta(\mathrm{fit})>Z_\beta(6/5)$。逐组按较轻本征值从小到大记作 $A,B$。证书给出 $\lambda_-(B)-\lambda_-(A)>1/20000$、$\lambda_+(B)-\lambda_-(A)>18/25$。比较式除以 $e^{-\beta\lambda_-(A)}$ 后，下界为 $1-e^{-\beta/20000}-e^{-18\beta/25}$，在 $\beta=20$ 已严格为正且随 $\beta$ 增加。

两段均逐锚成立，适用于在同段内使用同一有效逆温度的正加权热迹。中间温段、一般单调函数以及随 $c$ 改变的归一化需要各自的比较。固定 $H_{\rm phys}=sH+bI$（$s>0$）保持迹与降序部分和的比较，普通热迹将逆温度换为 $\beta s$ 并整体乘 $e^{-\beta b}$。 [热迹区间证书][data]

本实验测试的是把固定低能质量方阵谱用作平移作用的模型。冻结 RH 提供临界线零点的数学身份，公开的全带计数及 Arb 包围提供有限编号和取整证据。主联络仍需给出为何在平移域上采用哪一种谱作用、共同尺度及额外的平移依赖项。Wilson 短线、五塔和 609 热迹属于原物质谱模型，自身与这里的 $3\times3$ 味方阵之间的作用映射仍待建立。 [OMEGA MATH 的 RH 依据][omega] · [冻结 RH][rh] · [原 609 路由][route] · [第 39 章统一问题][open]

## 复算

在解压的复算目录使用 Python 3 和 python-flint 0.9.0。程序校验三份公开输入的 SHA-256，独立重算 2048 个区间线性系统和两锚的真实最近点。证书中的实区间以分母 $10^{18}$ 向外取整。

~~~sh
python3 -B -O ch39-fixed-anchor-flavor-spectrum.py > spectrum-recomputed.json
cmp ch39-fixed-anchor-flavor-spectrum.json spectrum-recomputed.json
~~~

[existence]: ch39-fixed-anchor-actual-zero-translation.md
[ckm]: ch39-two-prime-schur-ckm.py
[anchors]: ch39-natural-coherent-two-prime-five-zeros.md
[flint]: https://flintlib.org/doc/acb_dirichlet.html
[data]: ch39-fixed-anchor-flavor-spectrum.json
[replay]: ch39-fixed-anchor-flavor-spectrum.py
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[route]: ch39-ckm-density-609.md
[open]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
