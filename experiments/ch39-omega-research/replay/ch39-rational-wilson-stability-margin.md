# 有理 Wilson 差钟的全高度稳定性与有限余量

固定原贝伦德壳和相邻步对 Serre 族。差钟在任何正高度精确取有理周数时，首钟必为无理数，给出光滑斜率稳定的味丛。在 $0<x\le 10^8$、差钟既约分母至多 6 的范围，首钟到半整格的最小距离属于 $[2.4662112285,2.4662113166]\times10^{-8}$。唯一取到最小值的格点在 $d=5/6$，高度约为 $31\,095\,782.08091220557$。五张归一化 theta 的最小模统一大于 $3.8226274\times10^{-8}$。这些界覆盖连续高度上的精确有理差钟。额外的零点输入决定哪些格点对应实际编号。[相邻步对的精确稳定域][stability] · [固定尺度与半周交点，书库 #5520][book]

## 1. 原相位的整数消元

令 $\theta_D=\arccos(1-D/1734)$，$A=\theta_{724}-\theta_{244}>0$，$B=\theta_{804}-\theta_{724}>0$，$a=A/(2\pi)$，$b=B/(2\pi)$。实提升为 $u=ax$、$d=-bx$，记 $\alpha=A/B$。原频率证明中的三个 $z_D=e^{i\theta_D}$ 可分别写为

$$
z_{244}=\frac{745+2\sqrt{-49166}}{867},\qquad
z_{724}=\frac{505+14\sqrt{-2534}}{867},\qquad
z_{804}=\frac{465+6\sqrt{-14874}}{867}.
$$

将三个整数乘方并核对 $867^2$ 即验单位模和余弦。素数 $61,181,67$ 分别只出现在对应根号内的整数里，赋值恰为一。因此三个平方类独立，复合域有八个符号自同构，每个根号可单独变号。三个 $z_D+z_D^{-1}$ 的有理迹均不是整数，故三者皆为无限阶。对关系 $\prod_D z_D^{c_D}=1$ 单独翻转第 $D$ 根并与原关系作商，得到 $z_D^{2c_D}=1$，即 $c_D=0$。这复核了六磁盒和 f454a4630 用不同 Galois 特征作正交投影的原证，本处用独有素因子的赋值显式核对可单独翻转。[六磁盒的原证明][six] · [f454a4630 的范数证明][norm]

若 $\alpha=M/N$，则 $NA-MB=0$ 产生指数 $(-N,N+M,-M)$ 的非平凡关系。故 $A/B$ 无理。模一有理与实提升有理等价，且 $x>0$ 时两提升均非零。于是二者不能同时有理。任何精确有理 $d$ 都迫使 $u\notin\tfrac12\mathbb Z$。首钟在整周或非整数半周时，差钟必无理。两个提升在 $x=0$ 同为零。它们的模一整周也只在该处同时发生。

更一般地，两个不同高度若首钟相同模一，则差钟之差必为无理数模一。证明是对高度差应用同一消元。尤其在所有精确有理差钟的高度上，首钟相位两两不同。因此 dd3e074 把 $1/2$ 改为 $0$ 的同味联络变分，不能由这条轨迹上的另一个同首钟高度实现。[固定联络的相对费米子势][potential]

已有公开结果包括六磁盒的无有理角点、书中双钟的显式频率分离，以及半周格的有限 ζ 非零性检查。本次计算给出各有理差钟格的首钟稳定距离和取到最小值的高度。[六磁盒 §闭盒与频率的算术条件][six] · [冻结频率分离在书中的陈述][frequency] · [半周前 32,768 格的 ζ 证书][half]

## 2. 任意有限高度和分母的范数下界

取 $0<x\le T$，令 $d=p/q\bmod1$，其中 $0\le p<q$ 且取既约分数。必有 $m=q b x\in\mathbb Z_{>0}$，$m\equiv-p\pmod q$。以 $n=\lfloor 2u+1/2\rfloor$ 表示最近半整数的两倍。写 $r=\operatorname{dist}(u,\tfrac12\mathbb Z)$，则

$$
|\Lambda|=|2m A-qn B|=2qB r,\qquad
e^{i\Lambda}=z_{244}^{-2m}z_{724}^{\,2m+qn}z_{804}^{-qn}.
$$

令 $L=4m+2qn$。$867^L(e^{i\Lambda}-1)$ 是非零代数整数。其余七个共轭的 $|e^{i\Lambda}-1|$ 均至多 2。取范数并用 $|e^{i\Lambda}-1|\le|\Lambda|$，得到 $1\le128\cdot867^{8L}|\Lambda|$。有理角证书给 $0<B<1/16$，从而

$$
r > \frac{1}{16q\cdot 867^{8L}}.
$$

若只给上界 $q\le Q$，取程序给出的有理速度上端 $a_+,b_+$，令 $L_*=4\lfloor Q b_+T\rfloor+2Q\lfloor2a_+T+1/2\rfloor$。统一下界是 $r>1/(16Q\cdot867^{8L_*})$，只需保留幂的底数和整数指数。由原稳定域证书，$\tau(u)\ge(124/125)r$，其中 $\tau$ 是五张指定归一化 theta 截面的最小模。指数界和下节格点算法都使用同一半整格距离。[原范数估计][norm] · [稳定模长证书][stability]

## 3. 确定有限格上的最小值

固定 $p/q$ 时，高度恰为 $x=m/(qb)$，其中 $m=m_0+qj$，$m_0=1+((-p-1)\bmod q)$，$j\ge0$，$m\le\lfloor qbT\rfloor$。这处理了负差钟、整周接缝和排除 $x=0$。分母上界 $Q$ 的并集可按每个 $1\le q\le Q$ 的格 $m=1,2,\ldots,\lfloor qbT\rfloor$ 计算，候选以有理提升 $m/q$ 去重。固定有理差钟的首钟沿该序列的步长是无理数 $\alpha$，无理旋转的稠密性使 $r$ 的下确界为零。因此稳定性虽对所有有限高度成立，统一正余量仍依赖高度上界。

程序复用公开的整数平方根夹界、$\theta_D=2\arctan\sqrt{D/(3468-D)}$ 的交错级数和 Machin 的 $\pi$ 公式，把 $a,b,\alpha$ 外向取整到 $2^{-80}$ 的有理网格。$\lfloor qb_-T\rfloor=\lfloor qb_+T\rfloor$ 确定闭端点的候选总数。写 $2\alpha_-/q=P/H$ 为既约分数。在一个候选格上，$2\alpha_- m/q$ 到整数的距离等于 $\min(s,H-s)/H$，其中 $s=(Pm)\bmod H$。这是一个整数余数极小值问题。[既有有理角程序][angles]

设 $z_j$ 是未取余的等差整数序列。$\lfloor z_j/H\rfloor-\lfloor (z_j-k)/H\rfloor$ 恰指示 $z_j\bmod H<k$。对两端余数区间用该式，按余数半径二分定位最小值，再按前缀长度二分找取到该值的项。计算取整和 $F(N,H,C,D)=\sum_{j=0}^{N-1}\lfloor(Cj+D)/H\rfloor$ 时先提取 $C,D$ 的整商。归约后令 $CN+D=HL+R$。当 $L>0$ 时，第 $k$ 层的点数是 $\lfloor(H(L-k)+R)/C\rfloor$，$1\le k\le L$，于是剩余和为 $F(L,C,H,R)$，模数按欧几里得算法下降。单个格的工作量是 $O((\log H+\log N)\log H)$ 次整数运算。[欧几里得取整和接口][floors]

所有点的 $r$ 相对参考斜率的误差至多 $E=(\alpha_+-\alpha_-)m_{\max}'/q$，其中 $m_{\max}'$ 是格内末项。若最小余数距离分子为 $s_*$，程序验证半径 $s_*+\lfloor4HE\rfloor$ 内仅有一项。其余项的参考 $r$ 至少多出严格大于 $2E$，故同一项也是实斜率下的唯一最小项。再以它自己的首钟有理盒给出以下闭区间。对给定输入，若固定精度无法认证端点或最小项，程序以非零状态报出未定的比较。

表中 $m/q$ 是最小项的精确 $|d|$ 提升，高度等于 $(m/q)/b$。末列以 $10^{-18}$ 周为单位。每个分母上界行包含全部满足条件的有理差钟。

| 高度上界 | 差钟条件 | 候选数 | 最小项 $m/q$ | $2$ 倍最近半整数 | $10^{18}r_{\min}$ 的闭区间 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| $10^4$ | 0 | 88 | 56 | 829 | [1690884220680218, 1690884220680219] |
| $10^4$ | 1/2 | 89 | 107/2 | 792 | [2848887396314433, 2848887396314434] |
| $10^4$ | 1/6 | 88 | 443/6 | 1093 | [741255088575407, 741255088575408] |
| $10^4$ | 5/6 | 89 | 229/6 | 565 | [2640513352785030, 2640513352785031] |
| $10^4$ | 2/5 | 89 | 433/5 | 1282 | [2742311187305232, 2742311187305234] |
| $10^4$ | 分母至多 6，取于 4/5 | — | 331/5 | 980 | [213152418018401, 213152418018402] |
| $10^6$ | 0 | 8861 | 7985 | 118207 | [30544680920473, 30544680920500] |
| $10^6$ | 1/2 | 8861 | 5617/2 | 41576 | [20565468207235, 20565468207245] |
| $10^6$ | 1/6 | 8861 | 21587/6 | 53261 | [3326404237743, 3326404237755] |
| $10^6$ | 5/6 | 8862 | 26323/6 | 64946 | [27218276682730, 27218276682745] |
| $10^6$ | 2/5 | 8861 | 2368/5 | 7011 | [14335123466992, 14335123466995] |
| $10^6$ | 分母至多 6，取于 1/5 | — | 35189/5 | 104185 | [1874433986488, 1874433986512] |
| $10^8$ | 0 | 886120 | 425517 | 6299197 | [340514558781, 340514560141] |
| $10^8$ | 1/2 | 886121 | 1653277/2 | 12237252 | [73986336855, 73986339496] |
| $10^8$ | 1/6 | 886120 | 899825/6 | 2220113 | [315852446496, 315852446976] |
| $10^8$ | 5/6 | 886121 | 1653277/6 | 4079084 | [24662112285, 24662113166] |
| $10^8$ | 2/5 | 886121 | 802243/5 | 2375222 | [106611288258, 106611288771] |
| $10^8$ | 分母至多 6，取于 5/6 | — | 1653277/6 | 4079084 | [24662112285, 24662113166] |

## 4. 实际编号和动力学

固定冻结版本的经典 RH 确定 $\zeta$ 非平凡零点的实部。上面的有理差钟筛选应用于任意正高度，因而适用于每个恰好通过该条件的实际编号。判定具体编号仍需比较其纵坐标与格点，并在相位上验证规范谱匹配。半周 ζ 证书已有自己的有限排除范围。这里的最小项是连续高度格中的元素，各行的分母上界与距离证书可独立复算。推导采用有限整数与有理算术证书，配合经典书面稳定性论证。冻结的 RH 和双钟频率分离是各自独立的声明。[冻结 RH][rh] · [《Omega Math》的证据边界][omega] · [原半周格的有限 ζ 排除][half]

若模型允许在同一味联络上独立改变 Wilson 角，dd3e074 给出固定标尺半周交点到零差钟的费米子降能，幅度大于 $0.0392655 M_{\rm KK}^4$。若只允许原高度轨迹上的背景，首钟约束强制不同有理角格点使用不同首钟相位，实际能量排序还需主作用给出跨味联络的公共能量基线和允许变分。已有固定尺度的零点竞争证书分别使用连续共同基线和 1-Lipschitz 共同基线，在其各自的容差下排除了近交汇编号作为能量最低态。[固定联络的相对势][potential] · [全自旋的条件竞争证书](ch39-original-five-tower-all-spin-exclusion.md) · [60 枚实际零点的有限竞争证书](ch39-finite-actual-zero-wilson-competitor-cover.md)

可选的经典强化使用 Gelfond–Schneider。$z=z_{804}/z_{724}$ 与 $w=z_{724}/z_{244}$ 都代数且为无限阶。取 $iB$ 为 $z$ 的复对数，则幂 $z^\alpha$ 的该分支值是 $\exp(iB\alpha)=w$。若已证无理的 $\alpha$ 为代数数，这与 Gelfond–Schneider 矛盾，故 $A/B$ 超越。有限余量证书只需整数消元和有理角界。[Schneider 原文][gs]

## 复算

在完整复算包解压目录运行，所需的角界程序也在同一目录。使用 Python 3 标准库。普通和优化模式应逐字节一致。输出包括外向有理速度端点、每个格的最小距离和高度盒、以及 theta 的统一有理下界。以默认输入重放，含末行换行的 JSON 的 SHA-256 是 a89813e0e9814c194cb09c3687b0f829e5af0435785f54e2f3aaf35046c13d3f。

~~~sh
python3 -B ch39-rational-wilson-stability-margin.py
python3 -O -B ch39-rational-wilson-stability-margin.py
python3 -B ch39-rational-wilson-stability-margin.py --height 100000000 --phase 1/2 --max-denominator 6
~~~

[复算程序](ch39-rational-wilson-stability-margin.py)

[stability]: https://github.com/the-omega-institute/trureturing-experiments/blob/93fa51bfbe12983f52d356755c733b769fafea2b/experiments/ch39-omega-research/replay/ch39-adjacent-serre-real-phase-separation.md
[book]: https://github.com/the-omega-institute/trureturing-books/pull/5520
[six]: https://github.com/the-omega-institute/trureturing-experiments/blob/e33935a6a/experiments/ch39-omega-research/replay/ch39-six-magnetic-box-frequency.md
[norm]: https://github.com/the-omega-institute/trureturing-experiments/blob/f454a4630a07f7b64acc4226d0e6ccaba0e42f7c/experiments/ch39-omega-research/replay/ch39-rh-reciprocal-log-dyadic-phase-boxes-fixed-scale.md
[frequency]: https://github.com/the-omega-institute/trureturing-books/blob/268bda810e83a7ebea8c4aecd516c4a473396364/books/omega-unification/zh/ch07-chiral-three-generations.md#thm-ou-ch07-two-clock-frequency-separation
[half]: https://github.com/the-omega-institute/trureturing-experiments/blob/fe6c558c9bd889a66b7b9a2ac740f0ed381efc3c/experiments/ch39-omega-research/replay/ch39-sparse-half-turn-height-lattice-finite-zero-exclusion.md
[angles]: ch39-effective-zero-switch-threshold.py
[floors]: https://atcoder.github.io/ac-library/production/document_en/math.html#floor_sum
[potential]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[gs]: https://doi.org/10.1515/crll.1935.172.65
