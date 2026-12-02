# 三支短线匹配角的额外 Dirac 塔必要整数门槛

固定五步四环面、原五座自旋 $0011$ 的荷三基本 $\mathrm{SU}(2)$ 味 Dirac 塔、168 个两档普通周期复标量分量、零标量 VEV、$M=M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}$。在每个固定稳定味联络上沿 $b=d(0,0,1,-1)$ 变分，$d$ 以周为单位。允许额外有限份同型 Dirac 塔，每份具有整数六倍超荷 $q=6Y$、色弱维数 $D\in\mathbb Z_{\ge1}$、普通周期或二阶自旋角色、角无关的非负固定体质量。保持原覆盖核的自对偶与基本味秩假设。若额外塔的 $\sum Dq^2\le36$，完整一圈非零绕行物质相对势 $F(d)=[V(de)-V(0)]/M^4$ 满足

$$
F''(d)>0.0839\quad (|d|\le93.49\times10^{-9}),\qquad
\operatorname{sgn}(d)F'(d)>0.0839|d|\quad(0<|d|\le93.49\times10^{-9}).
$$

故将小角作为独立连续 Wilson 模量时，在低、中、外三支非零近匹配角上得到一圈物质驻点的必要整数条件是 $\sum Dq^2\ge37$。此条件统一于所有允许的固定味联络、所有额外塔体质量和该类自旋角色。[原曲率及场表][curvature] · [三对连续全顶带交点][branches] · [复算][replay]

## 质量衰减的相对界

记 $q_*(w)=|w|^2-(\sum_i w_i)^2/5$、$\ell=w_3-w_4$，以及

$$
S_J=\sum_{0<\operatorname{diam}(w,0)\le J}\ell^2 q_*^{-4},\quad
S=S_\infty,\quad k=\frac{3}{2\sqrt{5}\,\pi^6}.
$$

五个坐标平移类的置换平均使十对差平方有相同壳和，$\sum_{i<j}(w_i-w_j)^2=5q_*$，故 $S_J=\frac12\sum_{0<\operatorname{diam}\le J}q_*^{-3}$。直径 $j$ 有 $20j^3+10j$ 个代表，$q_*\ge j^2/2$。积分尾给 $S-S_J<40/J^2+10/J^4$。8c908aef 的 $J=6$ 枚举已有 $S_6>21$，本次复算只重查这 9030 个代表。

重档质量比 $\beta=10^9/M=5\times10^{-8}$。以 $v=\pi^2q_*/\tau$ 换元，质量绕行积分与无质量绕行积分之比为

$$
r(w)=\frac1{6}\int_0^\infty v^3e^{-v}e^{-\beta^2\pi^2q_*/v}\,dv,
\qquad 0\le1-r(w)\le\frac{\beta^2\pi^2q_*}{3}.
$$

末界由 $1-e^{-x}\le x$ 得到。五个数落在直径 $j$ 区间内，取区间中点作中心给 $q_*\le5j^2/4$。令 $J=1000$，近壳的质量损失比例严格小于 $1.042\times10^{-8}$，外壳相对二阶矩严格小于

$$
\frac{S-S_J}{S}<\frac{40/J^2+10/J^4}{21}<1.905\times10^{-6}.
$$

所有绕行以同一正二阶权求平均，其总损失不超过这两项之和。重标量的荷二矩为 1194，轻标量为 60。故重标量在 $kS$ 单位下的曲率损失小于 0.002287。仅使用解析壳尾与 $J=6$ 的下界，无需枚举 $J=1000$。

## 整数预算与非零角

沿用原费米行列式号、四维 Dirac 因子 2 及负手征覆盖核的秩 4 支配 $|a_w|\le4k_w$。二阶角色只乘 $\pm1$，基本味的平行四元数反酉给实绕行系数，$w$ 与 $-w$ 成对，新增每座塔的角势为偶函数。非负固定体质量乘 $e^{-\tau(m/M)^2}\le1$，所以每份新增塔的负零角曲率绝对界为 $8Dq^2 kS$。原五塔的对应界为 $960kS$。绝对二阶矩有限，保证整个角圆的 $C^2$ 性与 $F'(0)=0$。[原覆盖核支配][fermion] · [一致二阶微分][variation]

令 $B=\sum Dq^2$。当 $B\le36$ 时，

$$
\frac{F''(0)}{kS}>1254-960-8B-0.002287
\ge6-0.002287 .
$$

原绝对系数荷矩为 $W_2=2214,\, W_4=40518$。在该整数预算内，每个带荷项 $Dq^2\le36$ 且 $D\ge1$ 强制 $q^2\le36$。因此新增 $W_4\le8\cdot36\cdot36$，完整 $W_2\le2502,\, W_4\le50886$。

对归一化势的二阶导数差应用 0b7f81b9 的近远壳估计。取角壳切分 $K=10^6$，有限近壳用 $1-\cos x\le x^2/2$，远壳用 $1-\cos x\le2$。在全部 $|d|\le93.49\times10^{-9}$ 上，

$$
\frac{|F''(d)-F''(0)|}{kS}
\le
\frac{8(2\pi)^2d^2W_4[20(1+\log K)+10\zeta(3)]+
2W_2(40/K^2+10/K^4)}{S}
<0.000002128 .
$$

所用四阶壳和仅截到 $K$，远壳仍用二阶矩。复算取 $\pi^2<10,\,\log(10^6)<14,\,\zeta(3)\le5/4,\,S>21$。由此

$$
F''(d)/(kS)>5.9977 .
$$

又 $k>1/1500$，故 $F''(d)>0.0839$。从零角积分即得严格向外增势及向零角恢复力。单份 $D=1,\,q=6$ 恰耗预算 36，也必失败。原 $(Q,D,L)$ 表示各单独新增一座时，$(q,D)=(1,6),(2,3),(-3,2)$ 的预算分别为 6、12、18，都必失败。任意维数的单个 $q=1,2,-3$ 塔分别至少需要 $D\ge37,10,5$ 才越过必要门槛。大荷数、更多表示或较高预算仅使该整数排除失去适用性，实际驻点还取决于带符号绕行核及质量。高阶平坦角色若产生非偶角势，零角斜率可以非零，需重新分析。相互作用势、纯规范绕行势及非独立平坦角变分也需各自的动力学条件。

## 标准模型商群与完整 SU(5) 多重态

令 $\omega_3=e^{2\pi i/3}$。标准模型的 $\mathbb Z_6$ 商由
$z=(\omega_3 I_3,-I_2,e^{i\pi/3})$ 生成的中心子群定义，$\mathrm U(1)$ 的角色为 $u\mapsto u^q$，$q=6Y\in\mathbb Z$。在固定超荷的色弱空间上记维数为 $D=\dim R_3\,\dim R_2$。两个色弱群各自给出作用在该空间上的表示 $\rho_3,\rho_2$。其行列式是连续角色，微分消失于交换子，而 $\mathfrak{su}(3)$ 与 $\mathfrak{su}(2)$ 各由交换子张成。两群连通，故两个行列式恒等于一。表示在商群上定义时，$z$ 作用为恒等，取行列式得

$$
1=\det\!\big(\rho_3(\omega_3 I_3)\rho_2(-I_2)e^{i\pi q/3}I_D\big)
  = e^{i\pi qD/3}.
$$

所以 $6\mid Dq$，从而 $6\mid Dq^2$。若表示含多个超荷块，则逐块应用并相加。所有新增塔的 $B$ 因而为 6 的倍数。结合 $B>36$，必要门槛为 $B\ge42$。

对完整有限维 $\mathrm{SU}(5)$ 多重态，用标准嵌入 $\operatorname{diag}(u^{-2}g_3,u^3g_2)$，其核正是上述 $\mathbb Z_6$。用厄米对角生成元 $H=\operatorname{diag}(-2,-2,-2,3,3)=6Y$ 与 $H_0=\operatorname{diag}(1,-1,0,0,0)$。对任意这样的表示 $R$，记 $X_R$ 为 $\rho_R(e^{itX})=e^{itX_R}$ 的生成元。因为 $e^{2\pi i H_0}=I_5$，$(H_0)_R$ 的权 $\lambda$ 均为整数。又因 $\mathrm{SU}(5)$ 连通且李代数由交换子张成，$\det \rho_R$ 恒为一，故 $\sum_\lambda\lambda=0$（含重数）。于是 $\sum_\lambda\lambda^2\equiv\sum_\lambda\lambda=0\pmod 2$。归一化 Dynkin 指数

$$
I(R)=\frac{\operatorname{Tr}_R((H_0)_R^2)}{2}
$$

为非负整数，基本表示的指数为一。为核对归一化，对 $\sum_i x_i=0$ 的 $X=\operatorname{diag}(x_1,\ldots,x_5)$，二次型 $\operatorname{Tr}_R(X_R^2)$ 在坐标置换下不变，因为每个置换在 $\mathrm{SU}(5)$ 中都有同样共轭作用的代表。将二次型通过减去坐标均值延拓到 $\mathbb R^5$，置换不变性使其对角系数相同、非对角系数也相同。限制回零和超平面，二次型为常数乘 $\sum_i x_i^2$。在 $H_0$ 上确定常数为 $I(R)$，故

$$
\operatorname{Tr}_R((6Y)^2)
 = I(R)\,[3(-2)^2+2\cdot3^2]=30I(R).
$$

完整计入时，这个迹正是各色弱块 $Dq^2$ 按重数的和。额外塔若按完整 $\mathrm{SU}(5)$ 多重态计入且各色弱块仍满足原角势假设，$B$ 就是 30 的倍数，必要门槛为 $B\ge60$。两种门槛只给驻点的严格必要条件。达到门槛后的导数符号仍由实际绕行系数和质量决定。

## 三支算术角与四维代价

公开全顶带三对连续交点的 $10^9|d|$ 闭盒分别为 $[2.230,2.241]$、$[6.817,6.833]$ 和 $[93.38,93.45]$。该书面介值及 Arb 证书在每个稳定首钟和每个实测顶初值上成立。外支另有全顶有限匹配闭带 $[93.325,93.49]$。低、中支的任意固定正容差实际编号存在性由原三支双钟 Haar 计数及匹配流的连续性给出。现有有限证书还给出三支各一正角、一负角的实际编号。表中每支用固定尺度 $t=\log(\mu/(1\,\mathrm{TeV}))$，每枚用自身的稳定味联络，极差上界覆盖整个实测顶初值带。[三支证书与 RH 密度][branches] · [六枚实际编号与复算][six-zeros] · [有限外支零点隔离][zeros] · [外支全顶带][outer]

| 支 | 正零点编号 | $10^9 d$ 严格开区间 | 固定 $t$ | 全顶带极差上界 |
| --- | ---: | --- | ---: | ---: |
| 低 | 11261467729 | $(2.210681,2.210682)$ | 26.62457383 | 0.000788444 |
| 低 | 17407131733 | $(-2.221625,-2.221624)$ | 26.62457383 | 0.000452556 |
| 中 | 8533062591 | $(6.812833,6.812835)$ | 26.6508 | 0.000360069 |
| 中 | 9246927185 | $(-6.815135,-6.815133)$ | 26.6508 | 0.000309079 |
| 外 | 1665780304 | $(-93.3795355399,-93.3795355397)$ | 26.90320645 | 0.0001421 |
| 外 | 2852211511 | $(93.4152325953,93.4152325955)$ | 26.90320645 | 0.0001090 |

表中六点给出 $\Delta<0.001$ 的有限容差见证，精确交点要求两个独立规范差同时为零。上面的整个闭角区间证明覆盖这些支的所有实际近匹配角（包括正负反射），与编号、首钟、顶输入无关。新增物质还会改变规范流，因此原固定场表的匹配窗口须在新增谱上重验。

每一个完整四维 Dirac 多重态的 GUT 归一化 $\mathrm U(1)_Y$ 一圈系数（约定 $16\pi^2\,dg_1/d\log\mu=b_1g_1^3$）增加

$$
\Delta b_{1,r}=\frac43\frac35 D_r(q_r/6)^2=\frac{D_r q_r^2}{45}.
$$

若从每座新增塔各计一个完整正谱四维 Dirac 层，必要的全激活系数代价为 $\Delta b_1\ge37/45$。在上述两种附加表示条件下，分别收紧至 $42/45=14/15$ 与 $60/45=4/3$。若第 $r$ 座塔在某一组被计入的层中有 $n_r$ 个完整 Dirac 多重态，含味与简并度，代价为 $\sum_r n_r D_rq_r^2/45$。计算某能标的热权有效系数时，$n_r$ 应换成相应质量依赖权重之和，可能因高体质量或 KK 隙而受到强烈抑制。以上 37/45 界及两个表示条件下的强化界是每座塔贡献至少一个完整全激活 Dirac 层时的离散迹代价。原 Kato 因子 4 是覆盖负手征热核秩，不能再把它乘入每个单独四维 Dirac 层的迹。可能的手征 Weyl 零模按各自手征系数及其实际重数计算。完整质量谱、阈值窗与新增塔引入的味指标仍是模型输入。

《OMEGA MATH》引用的冻结 RH 声明确立非平凡零点的临界线位置。表中六枚编号各有全临界带计数差一及 Hardy 变号的有限证书，低、中支的计重逼近依赖双钟算术输入。本页门槛属于固定模型上的独立书面推导与有理数复算。它约束额外自由物质的一圈角力，完整统一仍需共同作用产生非零角、味背景、场表、稳定半径、相互作用及重验规范交点。[OMEGA MATH][omega] · [冻结 RH][rh]

## 复算

在本目录使用 Python 3 标准库。普通和优化模式使用相同严格检查。脚本以整数和有理数重算曲率、两种表示条件下的最小预算与全激活系数，以及六枚输入角盒在统一曲率窗口内的严格包含。零点计数、相位隔离与全顶带流由所引 Arb 证书复算。[六枚实际编号与复算][six-zeros] · [有限外支零点隔离][zeros]

~~~sh
python3 -B ch39-three-branch-dirac-integer-budget.py
python3 -B -O ch39-three-branch-dirac-integer-budget.py
~~~

[replay]: ch39-three-branch-dirac-integer-budget.py
[curvature]: https://github.com/the-omega-institute/trureturing-experiments/blob/8c908aef439f7319a6fc5152fc5cf7277eefc414/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-cross-background-angle-cost.md
[variation]: https://github.com/the-omega-institute/trureturing-experiments/blob/0b7f81b9708c2c4e371b74ecdcecd0be5b322d49/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-short-line-restoring-force.md
[fermion]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[branches]: https://github.com/the-omega-institute/trureturing-experiments/blob/61428a3130aab833f4d219372b55f739b693ce02/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-full-top-three-exact-crossings.md
[zeros]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[outer]: https://github.com/the-omega-institute/trureturing-experiments/blob/54f3906dae3b5b91682c765e925c888fa573b88f/experiments/ch39-omega-research/replay/ch39-extended-stable-compact-density-with-two-physical-zeros.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[six-zeros]: https://github.com/the-omega-institute/trureturing-experiments/blob/6ac4813cec63e400aa874f34e0de6048975e8002/experiments/ch39-omega-research/replay/ch39-three-scale-reflected-zero-pairs.md
