# 同一素数钟的两条反号路径与六枚实际零点的能隙

固定 8c908aef 的五座 Dirac 塔、自旋 $0011$、七行两档普通周期味单态复标量、零标量 VEV 及 $M=M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}$。令 $e=(0,0,1,-1)$，短线 Wilson 角 $d$ 以周计，选 $|d|\le1/2$ 的代表。固定味联络 $A$，其一圈相对势为 $F_A(d)=[V_A(de)-V_A(0)]/M^4$。本次为短线选定一个待检验的交叉作用。用同一最小素数钟 $z=2^{i\gamma}$，两条路径分别给 $z$ 与 $ze^{2\pi i d}$，振幅等量反号。预先取既有重档的质量比 $\lambda=\beta=10^9\,\mathrm{GeV}/M=5\times10^{-8}$，得到归一化角能

$$
G_A(d,z)=F_A(d)+P(d,z),\qquad P(d,z)=\lambda\Re[z(1-e^{2\pi i d})].
$$

在单一素数钟、整数 Wilson 谐波的路径和中，要求相互作用对每个 $z$ 在 $d=0$ 消去。单个非零路径无法满足该条件。两条可取 Wilson 指数 $0,1$，其系数和为零。选择实正的第一振幅 $\lambda$ 也是模型输入。原书与五塔行列式给出基础模型，本页检验新设的共同作用。[固定场表与相对势][base] · [原两档流][outer]

对每个固定允许的 $A$，连续最低能恰有两个点，Wilson 角分别为 $\pm d_A$，其中 $9.27\times10^{-9}<d_A<73.82\times10^{-9}$ 周。六枚已有全顶带容差匹配证书的实际零点都在极小角范围之外。保留每枚自身的有符号素数相位后，各自到固定首钟最低能的差严格大于 $5.61\times10^{-16}$，恢复单位后大于 $8.97\times10^{49}\,\mathrm{GeV}^4$。在任意有限、连续、下有界的角无关味基线上，这也是六枚各自到实际零点总体下确界的下界。[三支六枚实际证书][six] · [Arb 复算][replay]

## 消元与全局极小

由于 $P(d,z)=2\lambda\sin(\pi d)\Im(ze^{i\pi d})$，连续允许 $|z|=1$ 时有

$$
H_A(d)=\min_{|z|=1}G_A(d,z)=F_A(d)-2\lambda|\sin\pi d|,\qquad
z_*(d)=-i\,\operatorname{sgn}(d)e^{-i\pi d}\quad(d\ne0).
$$

非零角的最优相位 $z_*(d)$ 唯一。在 $d=0$ 时 $P=0$ 对所有 $z$ 成立。$F_A$ 的实绕行系数按反向绕行配对，故 $F_A$ 偶且 $F_A(0)=F'_A(0)=0$，二阶级数一致收敛。[覆盖核、配对和尾界][shell]

令 $r_0=93.49\times10^{-9}$、$r=4\times10^{-5}$，单位为周。下节证明

$$
F_A''(d)>4.2522\quad (|d|\le r),\qquad
4.2566196<F_A''(d)<33.888472\quad (|d|\le r_0).
$$

对 $r\le|d|\le1/2$，用全角下界 $F_A(d)\ge0.0081858d^2$ 和 $2\lambda|\sin\pi d|\le2\pi\lambda|d|$。由于 $0.0081858 r>2\pi\lambda$，该外区 $H_A(d)>0$。在正半侧 $(0,r]$，$H_A''(d)=F_A''(d)+2\pi^2\lambda\sin\pi d>0$。右导数 $H_A'(0+)=-2\pi\lambda<0$，而 $H_A'(r_0)>4.2566196r_0-2\pi\lambda>0$。故正侧的唯一最低点 $d_A$ 在 $(0,r_0)$，负侧由偶性得到唯一最低点 $-d_A$。两者之能低于 $H_A(0)=0$，外区已排除。角无关基线在固定 $A$ 的导数和同联络能差中相消。[全短线二次下界][mass]

设 $c_-=4.2566196$、$c_+=33.888472$ 及 $a=2\pi\lambda$。由 $F_A'(d_A)=a\cos(\pi d_A)$，积分曲率得

$$
\frac{a\cos(\pi r_0)}{c_+}<d_A<\frac{a}{c_-}.
$$

这给出上述数值范围。对所有 $A$ 用同一试点 $t=a/c_+$，结合 $H_A(d)\ge c_-d^2/2-a|d|$ 在 $|d|\le r_0$ 的下估计，有

$$
-\frac{a^2}{2c_-}\le H_A(d_A)
 \le \frac{c_+t^2}{2}-2\lambda\sin(\pi t).
$$

脚本给出 $-1.16\times10^{-14}<H_A(d_A)<-1.45\times10^{-15}$。能差乘 $M^4=1.6\times10^{65}\,\mathrm{GeV}^4$ 后在 $(-1.856\times10^{51},-2.32\times10^{50})\,\mathrm{GeV}^4$ 内。交叉作用的量纲系数为 $\lambda M^4=8\times10^{57}\,\mathrm{GeV}^4$。$z$、周数 $d$ 及 $\beta$ 无量纲。归一化角导数乘 $M^4$ 恢复能量密度，改用弧度时每阶导数再除以相应幂次的 $2\pi$。

## 两个角窗的曲率证书

写 $q_*(w)=|w|^2-(\sum_i w_i)^2/5$、$\ell=w_3-w_4$，用 $(w_1,w_2,w_3,w_4,0)$ 表示五元组的共同整数平移商。直径 $j$ 的层有 $20j^3+10j$ 项，且 $q_*\ge j^2/2$、$|\ell|\le j$。完整直径层的十对坐标差对称，故 $\sum\ell^2 q_*^{-4}=\frac12\sum q_*^{-3}$。令 $S_J$ 为直径不超过 $J$ 的角色二次矩，$S$ 为全矩，则 $S-S_J<40/J^2+10/J^4$。复用 8c908aef 的有理枚举，$J=12$ 有 122460 项，$21.65824063<S_{12}<21.65824064$、$S<21.93650067$，该有限壳内 $q_*\le172.8$。[壳计数和归一化][base] · [径向证书的直径壳][radial]

令 $C=6/(16\sqrt5\pi^8)$、$k=C(2\pi)^2$。零角标量二阶系数非负。重标量的固有时积分与无质量积分之比，在有限壳上至少为 $1-\beta^2\pi^2q_*/3$，由 $e^{-x}\ge1-x$ 及 Gamma 积分得到。原费米覆盖核绝对权的荷二次矩为 960，两档标量分别为 60 和 1194。设 $\varepsilon=\beta^2\pi^2(172.8)/3$，则

$$
F_A''(0)\ge k[(60+1194(1-\varepsilon))S_{12}-960S],
\qquad |F_A''(d)|\le kW_2S .
$$

合计绝对荷矩 $W_2=2214$、$W_4=40518$。在每绕行的曲率变差中，近壳用 $1-\cos y\le y^2/2$，远尾用 $1-\cos y\le2$。在直径 $J=10^6$ 处拆开，得

$$
|F_A''(d)-F_A''(0)|
\le 8C(2\pi)^4 d^2 W_4[20(1+\log J)+10\zeta(3)]
   +32kW_2(10/J^2+5/(2J^4)).
$$

前一项用 $\sum_{j\le J}j^{-1}\le1+\log J$，后一项对递减壳尾用积分。四次矩只作用于有限壳。用 Arb 与有理数计算，变差在 $|d|\le r$ 严格小于 $0.00441$，在 $|d|\le r_0$ 严格小于 $2.46\times10^{-8}$。零角下界的计算值约为 $4.25661962644$，全圆绝对曲率上界小于 $33.888472$。相减即得两个窗的严格曲率界。[有界壳尾][shell] · [常数复算][replay]

## 六枚实际零点

按全临界带重数给正零点编号。程序从公开的有理高度护栏复算计数差一及 Hardy $Z$ 异号，再作严格二进符号细化。每枚高度给出稳定首钟 $u_n$、居中有号角 $d_n=k_n-(\theta_{804}-\theta_{724})\gamma_n/(2\pi)$，以及 $z_n=\exp(i\gamma_n\log2)$，其中 $\theta_s=\arccos(1-s/1734)$。对两枚外支使用原证书的 86 步细化，对低、中支用公开的 30 步。角和首钟为近似显示，后三列由有理护栏与 Arb 严格比较。[两枚外支护栏][outer] · [低中支护栏及六枚匹配结果][six] · [重放][replay]

| 实际编号 $n$ | $u_n$ 约值 | $10^9d_n$ 约值 | $10^{16}P(d_n,z_n)$ 严格包围 | $10^{16}$ 倍相位罚项下界 | $10^{16}$ 倍同首钟能隙严格包围 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 11261467729 | 0.723541873659 | 2.210681619 | $(-2.391,-2.390)$ | 4.55 | $(5.61,874)$ |
| 17407131733 | 0.735381132112 | $-2.221624330$ | $(2.883,2.884)$ | 9.86 | $(10.92,879)$ |
| 8533062591 | 0.493954251015 | 6.812834032 | $(-5.568,-5.567)$ | 15.83 | $(15.96,777)$ |
| 9246927185 | 0.683222517733 | $-6.815134002$ | $(21.280,21.281)$ | 42.69 | $(42.81,804)$ |
| 1665780304 | 0.972137368999 | $-93.379535540$ | $(246.186,246.187)$ | 539.54 | $(547.68,1739)$ |
| 2852211511 | 0.660822441229 | 93.415232595 | $(203.422,203.423)$ | 496.89 | $(505.06,1697)$ |

具体令 $\Pi(d,z)=P(d,z)+2\lambda|\sin\pi d|\ge0$，设 $s_n=\big||d_n|-d_{A(u_n)}\big|$，并记 $D_n=G_{A(u_n)}(d_n,z_n)-H_{A(u_n)}(d_{A(u_n)})$。在 $|d_n|$ 与 $d_{A(u_n)}$ 之间积分两次，得到

$$
\frac{c_-}{2}s_n^2+\Pi(d_n,z_n)
\le D_n
\le \frac{c_++2\lambda\pi^2}{2}s_n^2+\Pi(d_n,z_n).
$$

用极小角范围的最近和最远端点约束 $s_n$，再按实际有符号相位计算 $P$。六枚均有正的角距和相位罚项。规范流读数沿用公开的原场表热权与三个固定能标。交叉作用若也进入规范流，须给出它的阈值和流方程。[原流证书][six]

## 实际零点的联合下确界

设稳定首钟集 $U=\mathbb T\setminus\{0,1/2\}$，其中 $\mathbb T=\mathbb R/\mathbb Z$。采用 $u=\{(\theta_{724}-\theta_{244})\gamma/(2\pi)\}$ 及上述 $d$。三钟 $(u,d,\arg z/(2\pi))$ 在实际正零点上按重数 Haar 等分布。一个整数 Fourier 模的频率为

$$
\xi=h(\theta_{724}-\theta_{244})+j(\theta_{724}-\theta_{804})+m\log2.
$$

$m=0$ 时原双钟代数频率分离处理非零 $(h,j)$。若 $m\ne0$ 且 $\xi=0$，则前两个频率的指数给出的代数乘积等于 $2^{-im}$。Gelfond–Schneider 定理给出 $2^{-im}$ 超越，因为底数 2 为代数数，指数 $-im$ 为非有理代数数，取实 $\log 2$ 所给的幂值。故每个非平凡频率均非零。由《OMEGA MATH》所引的冻结经典 RH 声明 $\mathrm{GRH.riemannHypothesis}$，零点有 $\rho=1/2+i\gamma$。固定 $X=\exp|\xi|>1$ 的兰道公式给对应计重字符和 $O_X(T)$，允许素数幂主项，负频取共轭。除以 $N(T)\sim T\log T/(2\pi)$，由 Weyl 判据得三钟的 Haar 极限。截断在同高重数块内部也给同一极限，因为一块的重数为 $O(\log T)$。冻结 RH 提供全局临界线输入。六枚有限隔离各由计数和变号见证。[代数双钟分离与兰道公式][freq] · [稳定域计数][band] · [OMEGA MATH][omega] · [冻结 RH][rh]

令 $B(u)$ 为共同处方的物理零角基线，假设在 $U$ 上有限、连续、下有界。由稳定味联络的局部光滑性、固定正固有时的热核连续性和统一绝对可和的绕行积分支配，$F_{A(u)}(d)$ 在稳定域联合连续。定义 $E(u,d,z)=B(u)+M^4G_{A(u)}(d,z)$，则

$$
\inf_{n:\,u_n\in U} E(u_n,d_n,z_n)
=\inf_{u\in U}\left[B(u)+M^4 H_{A(u)}(d_{A(u)})\right].
$$

一边由逐点下界，另一边取任一稳定首钟的连续极小点附近的开盒。连续性使盒内各值接近同一首钟的最低能，Haar 极限赋予每个固定开盒正自然密度，故可取任意晚的实际编号。若约束到闭的稳定紧集 $U_\eta=\{u:\operatorname{dist}(u,\{0,1/2\})\ge\eta\}$，$0<\eta<1/4$，同一论证从首钟盒内侧逼近端点。六枚的共同下界也适用于包含相应编号的这些比较域。每枚有正密度的低能实际竞争者，因为在其自身首钟附近有能量严格低于该枚的开盒。若基线无下界，则总体下确界为 $-\infty$，同首钟比较和低能实际竞争者依然成立。[局部热核连续性][old] · [原两档绝对能隙与基线][absolute]

实际编号取得有限联合下确界要求其首钟取得上式右边的下确界，并同时有 $|d_n|=d_{A(u_n)}$ 和 $z_n=z_*(d_n)$。把两条最优相位曲线限制到已证的两段闭角范围，得到闭的 Haar 零测集，故精确取得的编号集自然密度为零。精确等式是否成立和首个竞争编号仍待确定。六枚实测角和原三对连续交点盒均与极小角范围分离，盒外的规范匹配仍可能存在。旧全能标低角排除只到 $1.874\times10^{-9}$ 周。[三对连续交点盒][three] · [旧全尺度低角证书][low]

完整真空还需要共同作用给出味基线、径向与标量稳定、素数钟的物理实现，以及两个独立规范差严格同时为零的证据。原全圆径向证书适用于原非零绕行一圈物质势。新项若随 $M$ 变化，须给定它在半径变分及相应标架下的完整形式。本页角极小与六点能隙来自给定模型的书面推导和区间复算。[原全圆径向证书][radial]

## 复算

从本目录或公开复算包解包根运行，使用 Python 3.12、python-flint 0.9.0 和 FLINT 3.6.0。程序核对三个输入源码的 SHA-256，复算壳矩、两窗曲率、外区排除及试点、六枚计数与符号、共同能隙和单位换算。普通与优化模式均退出 0，标准输出 SHA-256 为 a549a719d5483e6c31ebb823b8d4baac29ca9c0fe49dc7427042037659ed6a05。脚本 SHA-256 为 9759ee7e80fedcdaa5a9118a95d30259171935cf6b23bdb78e3da72b5fdc689a。[重放][replay]

~~~sh
python3 -B ch39-two-fixed-mass-prime-clock-cross-action.py
python3 -B -O ch39-two-fixed-mass-prime-clock-cross-action.py
~~~

[replay]: ch39-two-fixed-mass-prime-clock-cross-action.py
[base]: https://github.com/the-omega-institute/trureturing-experiments/blob/8c908aef439f7319a6fc5152fc5cf7277eefc414/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-cross-background-angle-cost.md
[shell]: https://github.com/the-omega-institute/trureturing-experiments/blob/0b7f81b9708c2c4e371b74ecdcecd0be5b322d49/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-short-line-restoring-force.md
[mass]: https://github.com/the-omega-institute/trureturing-experiments/blob/655776a7c37061b31e8888fd7f608d39fb069e07/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-periodic-scalars.md
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[outer]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[six]: https://github.com/the-omega-institute/trureturing-experiments/blob/6ac4813cec63e400aa874f34e0de6048975e8002/experiments/ch39-omega-research/replay/ch39-three-scale-reflected-zero-pairs.md
[three]: https://github.com/the-omega-institute/trureturing-experiments/blob/4dc12c81a753ee3ed6ed750f0b58386cda0354ba/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-full-top-three-exact-crossings.md
[low]: https://github.com/the-omega-institute/trureturing-experiments/blob/c837646511f50ffa8ce4a56e71502d0f372b0c4a/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-all-scale-low-angle.md
[absolute]: https://github.com/the-omega-institute/trureturing-experiments/blob/4dc12c81a753ee3ed6ed750f0b58386cda0354ba/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-absolute-vacuum-gap.md
[old]: https://github.com/the-omega-institute/trureturing-experiments/blob/8c908aef439f7319a6fc5152fc5cf7277eefc414/experiments/ch39-omega-research/replay/ch39-actual-five-tower-matches-are-not-vacua.md
[freq]: https://github.com/the-omega-institute/trureturing-experiments/blob/655776a7c37061b31e8888fd7f608d39fb069e07/experiments/ch39-omega-research/replay/ch39-rh-reciprocal-log-dyadic-phase-boxes-fixed-scale.md
[band]: https://github.com/the-omega-institute/trureturing-experiments/blob/54f3906dae3b5b91682c765e925c888fa573b88f/experiments/ch39-omega-research/replay/ch39-extended-stable-compact-density-with-two-physical-zeros.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
