# 固定壁 609 路由的实际零点试探态

在指定整周首钟平坦壁固定联络 \(A=P_+\oplus P_-\) 与参考半径 \(M_0^{-1}\) 上，取 \(M_0=2\times10^{16}\,\mathrm{GeV}\)，未旋转的素数 \(2,3\) 各一半权。令 \(H_*\) 为同一壁、同一半径上相位可变时的短线全圆最小值。记 \(G_{10^{10}}\) 为前 \(32\,130\,158\,315\) 枚按重数编号的正非平凡 ζ 零点中离散最低值与 \(H_*\) 的差。自由能以 \(M_0^4\) 为单位，每源归一。复算给出
\[
 1.1257436\times10^{-21}<G_{10^{10}}\le 4.93115408\times10^{-17}.
\]
上界由第 \(72\,129\,444\) 枚给出。它在复算的九枚见证中能量最低。全前缀最优编号仍待定位。[全角下界][circle] · [逐号区间证书][data] · [复算][replay]

## 共同零点与路由多项式

取 \(\lambda=10^9\,\mathrm{GeV}/M_0=5\times10^{-8}\)、原五座 Dirac 塔、自旋 \(0011\)、两档共 168 个周期复标量、零标量 VEV。短线 \(e=(0,0,1,-1)\)，角 \(d\) 以周计，取靠近零的有号代表。共同物质减除为 \(F_A(d)=[V_A(de)-V_A(0)]/M_0^4\)，且 \(F_A(0)=F'_A(0)=0\)。路由零角配分为一，故总自由能以零角作共同基线。未减除的 \(V_A(0)/M_0^4\) 可加回所有值，能差中的该项相消。[固定壁曲率][wall] · [原有限迹][trace]

每枚零点的 \(d=k-\gamma(\theta_{804}-\theta_{724})/(2\pi)\) 与 \(z_p=\exp(i\gamma\log p)\) 来自同一高度区间，其中 \(\theta_j=\arccos(1-j/1734)\)。令 \(t=|d|\)、\(x=2\sin(\pi t)/\lambda\)、\(z_*=\exp[-i\pi(d+\operatorname{sgn}(d)/2)]\)，并置 \(w=(z_2+z_3)\overline{z_*}/2\)。十九态重数 \(7,6,6\) 给出
\[
 S(kw)=\frac{7e^{k\Re w}+6e^{k\Re(\omega w)}+6e^{k\Re(\omega^2 w)}}{19},
 \qquad \omega=e^{2\pi i/3}.
\]
设 \(r=29\)、\(s=21\)、\(M=609\)、\(N=sM=12\,789\)。每个可分辨标记独立均匀选汇，各汇荷载进入同一个多项式
\[
 B_w(v)=\sum_{j=0}^{N}\frac{(N/r)^j}{j!}\,S(jxw/M)^M\,v^j,\qquad
 Z_w(x)=\frac{N!}{N^N}[v^N]B_w(v)^r .
\]
程序用实 Arb 球做正系数截断卷积，先包围系数再取对数，实际势是 \(F_A(d)-\lambda^2\log Z_w(x)/N\)。连续最优相位对应 \(w=1\)。程序在角盒中点核对两份实现的 \(\log Z/N\)。[原有限迹][trace] · [程序][replay]

## 连续极小与全前缀

公开全圆证书给出 \(H_A''>2.3049\) 于 \([6.85,6.95]\) 纳周，并把全局极小绝对角 \(t_*\) 限在 \([6.899,6.8995]\) 纳周。导数按周计。取试探角 \(c=6.89925\) 纳周。将平坦壁的 Ewald 零角曲率区间加上 \([-\delta(t),\delta(t)]\)，其中 \(\delta(t)\) 为原有限壳和绝对尾给出的漂移界。此区间同时控制小角 \(F_A''\)、\(F_A'(t)/t\) 和 \(2F_A(t)/t^2\)。设 \(L_c,U_c\) 包住对齐势在 \(c\) 的能量，\(D_c\) 是其导数绝对值上界。强凸下切线给
\[
 L_c-\frac{D_c^2}{2\cdot2.3049}\le H_*\le U_c .
\]
因此 \(H_*\in[-5.500366564,-5.500366560]\times10^{-17}\)。复算也核对角盒端点导数异号。[原有限迹][trace] · [本页复算][replay]

较早的 707 盒有限算术证书在 \(0<|d|\le20\) 纳周排除两个绝对相位同时过门，并给出 609 窄角盒的下界 \(1.1257\times10^{-21}\)。后续全角证明拼接同角相位罚、极小附近强凸性、连续外区弦界与远区恢复力，在整个短线圆得到严格下界 \(1.1257436\times10^{-21}\)。本页固定引用该全角结果。程序核对其 JSON 摘要及模型参数，并重算 \(N(10^{10})=32\,130\,158\,315\)。[707 盒算术证书][gap] · [固定版本全角下界][circle]

## 逐号能量与原规范流

| 正高度零点编号 | \(10^9d\)（约） | \(H_A(d,z_2,z_3)\) 闭区间 | \(H_A(d,z_2,z_3)-H_*\) 闭区间 |
| ---: | ---: | ---: | ---: |
| 72,129,444 | -5.408307328 | \([-5.69212492,-5.69212489]\times10^{-18}\) | \([4.931154068,4.931154074]\times10^{-17}\) |
| 138,053,051 | -1.873340356 | \([7.85094775,7.85094777]\times10^{-18}\) | \([6.285461336,6.28546134]\times10^{-17}\) |
| 406,099,704 | 0.601062863 | \([-3.25879396,-3.25879395]\times10^{-18}\) | \([5.174487164,5.174487168]\times10^{-17}\) |
| 1,665,780,304 | -93.379535540 | \([5.541967525347,5.541967546744]\times10^{-14}\) | \([5.547467891907,5.547467913308]\times10^{-14}\) |
| 2,852,211,511 | 93.415232595 | \([7.005857417726,7.005857439156]\times10^{-14}\) | \([7.011357784286,7.011357805719]\times10^{-14}\) |
| 8,533,062,591 | 6.812834032 | \([2.5320185697,2.5320185701]\times10^{-16}\) | \([3.0820552257,3.0820552265]\times10^{-16}\) |
| 9,246,927,185 | -6.815134002 | \([2.6815078395,2.6815078399]\times10^{-16}\) | \([3.2315444955,3.2315444963]\times10^{-16}\) |
| 11,261,467,729 | 2.210681619 | \([4.673682399,4.6736824]\times10^{-17}\) | \([1.0174048959,1.0174048964]\times10^{-16}\) |
| 17,407,131,733 | -2.221624330 | \([3.438222262,3.438222263]\times10^{-17}\) | \([8.938588822,8.938588826]\times10^{-17}\) |

第 \(8\,533\,062\,591\) 枚及其反射支伙伴用真实的两条绝对相位。此前的同编号 CP 研究给出相对相位和两条绝对短弧误差。质量层级研究给出同角相位罚下界及指定有理质量与 CP 输入的排除。本页各表值来自完整路由配分。[同编号 CP][cp] · [原反射对][reflected] · [相对相位下界][mass]

原流使用 \(y_t(1\,\mathrm{TeV})\in[0.8573,0.8659]\)、\(\mu\in[10^{13},10^{15}]\,\mathrm{GeV}\) 及 \(g(1\,\mathrm{TeV})=(0.467453,0.63811,1.0583)\)。复用同一平坦壁谱隙、全塔尾项与含顶两圈区间流。八个顶输入闭盒覆盖全带。两支差严格递减，\(D_{13}=0\) 给每个输入的最优能标。原处方把壳统计项留在势中，规范阈值只用原带荷场。[原壁谱与两圈流][flow]

- **第 \(72\,129\,444\) 枚。** 指定双投影权 \(a=2,b=1\) 下，\(J\in[0.0135488524523423,0.0135488524523424]\)。固定壁上对每个顶初值和每个允许能标都有 \(\Delta>0.0108\)。它给无规范限制的离散最低值上界。
- **第 \(17\,407\,131\,733\) 枚。** 在固定壁，\(\log(\mu/\mathrm{TeV})=26.62457383\) 时全顶带 \(\Delta<0.000452\)。因此逐顶可选和全带共同能标两个要求都成立。相同双投影给 \(J\in[-0.0111035454488731,-0.0111035454488730]\)。它是四枚通过固定壁复算的低、中支见证中能量最低者，对再要求共同规范容差和该模型非零 CP 的子集给出能差上界 \(8.93858883\times10^{-17}\)。
- **第 \(8\,533\,062\,591\) 枚。** 在固定壁的 \(\log(\mu/\mathrm{TeV})=26.6508\) 上，全顶带 \(\Delta<0.000319\)。同一尺度第 \(9\,246\,927\,185\) 枚有 \(\Delta<0.000268\)。这两枚都在原中支通过带，绝对角在 609 连续极小窄盒之外。第 \(11\,261\,467\,729\) 枚使用低支共同能标 \(26.62457383\)，全顶带 \(\Delta<0.000788\)。

CP 采用 \(z=z_2\bar z_3\)、上型按壳字符对角且非简并、下型两秩一投影。若 \(c=\Re z\)、\(D=\sqrt{1+8((1+2c)/3)^2}\)，则 \(J=-\Im z/[6(2+c)D]\)。区间检查保证 \(D<3\) 及 \(J\ne0\)。等权 \(1/2,1/2\) 用于统计势。CP 读数另用外加的 \(2:1\) 投影权。相同双投影的最轻列等模障碍仍成立。固定壁的规范容差也未给出严格规范相等。[CP 公式与 CKM 障碍][cp] · [逐号证书][data]

逐号算术由精确二进高度端点的全临界带 \(N=(n-1,n)\) 与内盒 Hardy \(Z\) 异号认证。保号二分后的同一高度区间传至 \(d,z_2,z_3\) 和 CP 读数。冻结 RH 确定全局临界线位置，公开相位筛的临界线非零分支使用该结论。十九态壳统计、固定联络、参考半径与规范热权属于物理输入。自然首钟 \(u_n\) 保留为算术读数。若改用各自的自然联络 \(A(u_n)\)，需独立验证跨联络零角基线和邻壁条件。径向稳定性、壳对传播阈值的反馈及同一作用导出质量与混合仍待解决。[OMEGA MATH][omega] · [冻结 RH][rh] · [固定壁流输入][flow]

使用 Python 3.12、python-flint 0.9.0。在 replay 目录或[复算包][archive]解压根目录运行。程序以单线程 192 位 Arb 输出有向整数区间，能量、相位和规范流刻度各见 JSON。

~~~sh
python3 -B -O ch39-routed-actual-zero-trial.py --compare ch39-routed-actual-zero-trial.json
~~~

[data]: ch39-routed-actual-zero-trial.json
[replay]: ch39-routed-actual-zero-trial.py
[archive]: ../ch39-omega-math-replay.zip
[wall]: https://github.com/the-omega-institute/trureturing-experiments/blob/bf4922b2fe6b0678582e2cfc31143713e67ac0ae/experiments/ch39-omega-research/replay/ch39-serre-integer-wall-haar-curvature.md
[trace]: https://github.com/the-omega-institute/trureturing-experiments/blob/bf4922b2fe6b0678582e2cfc31143713e67ac0ae/experiments/ch39-omega-research/replay/ch39-finite-routed-wilson-trace.md
[circle]: https://github.com/the-omega-institute/trureturing-experiments/blob/ce7c94d55eaf283f1e2c86e0898747e67119bd2b/experiments/ch39-omega-research/replay/ch39-609-prefix-circle-gap.md
[gap]: https://github.com/the-omega-institute/trureturing-experiments/blob/91e38a965bd09b636ee3d17376f5f6d8e2864642/experiments/ch39-omega-research/replay/ch39-routed-two-prime-energy-gap.md
[cp]: https://github.com/the-omega-institute/trureturing-experiments/blob/ee6bce472c9cbc3b2944b824da1eb8df24a9e0b1/experiments/ch39-omega-research/replay/ch39-three-character-prime-clock-cp.md
[reflected]: https://github.com/the-omega-institute/trureturing-experiments/blob/6ac4813cec63e400aa874f34e0de6048975e8002/experiments/ch39-omega-research/replay/ch39-three-scale-reflected-zero-pairs.md
[mass]: https://github.com/the-omega-institute/trureturing-experiments/blob/19725faa9542a8b5223420faff5d1ad30ba478b0/experiments/ch39-omega-research/replay/ch39-two-prime-mass-cp-routing.md
[flow]: https://github.com/the-omega-institute/trureturing-experiments/blob/aa1a44a261a03d7a1f4bc69c641b98c858a51489/experiments/ch39-omega-research/replay/ch39-c5-wall-angle-all-scale.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/23358dcfdaaf2c194b0f816c26833ccb9ee542e5/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
