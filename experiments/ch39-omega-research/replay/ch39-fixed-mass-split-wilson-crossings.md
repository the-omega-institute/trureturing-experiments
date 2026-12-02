# 固定两档质量的三对全塔交点与实际 ζ 编号

固定自旋 $0011$、原五座 Dirac 味塔、$M_{\rm KK}=2\times10^{16}$ GeV，和 1 TeV 规范耦合 $(0.467453,0.63811,1.0583)$。另取周期复标量。重档为 $10^9$ GeV，按 $q=6Y$、弱维、色维排列的五个表示 $(1,2,3),(-4,1,3),(2,1,3),(-3,2,1),(6,1,1)$ 各取 $10,9,9,15,9$ 份。零体质量档取前两个表示各 $2,1$ 份。采用未破缺、零标量 VEV 的共同热权模型。沿 $b=de$、$e=(0,0,1,-1)$，置 $s=10^9d$ 和 $t=\log(\mu/1\,\mathrm{TeV})$。每个固定合格的味联络在下表每个正角盒及其负角反射中各有至少一个三支相等的交点。含顶流固定 $y_t(1\,\mathrm{TeV})=0.8616$。 [合并书稿 #5520][book] · [固定场表][fields] · [另一场表的含顶证书][method]

| 流 | 正 $s$ 盒 | $t$ 盒 | 左、右角面余差符号 |
| --- | --- | --- | --- |
| 纯规范 | $[2.02,2.16]$ | $[26.613,26.644]$ | $-,+$ |
| 纯规范 | $[6.95,7.45]$ | $[26.61,26.71]$ | $+,-$ |
| 纯规范 | $[89,95]$ | $[26.84,26.98]$ | $-,+$ |
| 含顶 | $[2.16,2.32]$ | $[26.609,26.640]$ | $-,+$ |
| 含顶 | $[6.60,7.05]$ | $[26.60,26.71]$ | $+,-$ |
| 含顶 | $[90.5,96.5]$ | $[26.83,26.98]$ | $-,+$ |

零层 RK4 只用于选择角面和时间盒。区间证书给出盒内存在性以及固定角下投影根的唯一性。角根的唯一性和盒外总根数仍待判定。

## 两圈流与全塔夹逼

令 $A_i=4\pi/g_i^2$，$Q[n]=|n|^2+(\sum_k n_k)^2$，$a=(M_{\rm KK}/\mu)^2$。每标量表示的热权是 $\sum_n\exp[-(m/\mu)^2-aQ[n+qde]]$。其一圈及两圈系数逐项取
$$
 b_{ri}= N_r T_{ri}/3,\qquad
 B_{rij}=N_r T_{ri}\left(4C_{rj}+\tfrac23 C_i(G)\delta_{ij}\right).
$$
Dirac 表示取 $4T_{ri}/3$ 与 $T_{ri}(4C_{rj}+\tfrac{20}{3}C_i(G)\delta_{ij})$。用各表示热权分别乘入系数，再加 SM 基线。含顶流采用 $z=y_t^2$、$c=(17/10,3/2,2)$、$d^t=(17/20,9/4,8)$，方程为
$$
 A_i'=-\frac{b_i}{2\pi}-\frac{1}{8\pi^2}\sum_j\frac{B_{ij}}{A_j}
       +\frac{c_i z}{32\pi^3},\qquad
 (\log z)'=\frac{(9/2)z-4\pi\sum_j d_j^t/A_j}{8\pi^2}.
$$
纯规范流的汤川贡献为零。两个流各自重新积分。

对 $|s|\le105$，$|q|\le6$，平坦位移的 $Q$ 范数至多 $6\sqrt2\,105\cdot10^{-9}$。反三角不等式给每个 $n\ne0$ 的 $Q[n+qde]\ge0.99 Q[n]$。由 $Q[n]\ge |n|_1$ 得非零层热权上界 $8x(1+x^2)/(1-x)^4$，其中 $x=e^{-0.99a}$。原五座 Dirac 塔在半角色的平方谱隙大于 $0.12$，加入平坦位移后仍大于 $0.11999$，且热核支配给 $K(5)<4.1$。故 $a\ge5$ 时完整 Dirac 热权小于 $4.1e^{-0.11999(a-5)}$。在 $t\le27$ 的全窗，逐标量非零层小于 $2.29\times10^{-607}$，逐 Dirac 塔小于 $1.73\times10^{-73}$。复算把尾权逐行乘以绝对群系数，检查方程的尾强迫绝对值小于 $10^{-68}$。 [半角色谱隙][gap] · [热权推进][method]

采用 $P=A_1-A_3$、$R=A_2-(A_1+A_3)/2$。区间步进对每一步检查 $A_i>10$ 和 $P'<0$，并以首次退出界验证截断解和全塔解的时间管。截断解的二阶 Taylor 多项式由管上三阶导数包余项。截断向量场在管上的行和 Lipschitz 常数小于 $1/4$，故在步长 $h$ 内，同起点的全塔解偏离至多 $10^{-68}h e^{h/4}$。每个角盒公共时间面的 $P$ 异号，唯一的投影根 $t_P(s)$ 因而在盒内且连续。两个角端点各用较窄时间管认证 $R(t_P(s),s)$ 的符号。沿投影根再用一次介值定理得到交点。标量动量反演给热权关于 $s$ 为偶函数。原费米子热迹的绕行系数为实，半角色加减位移的热权相同，因此相同时间也适用于负角。 [原费米子绕行][energy] · [区间复算][replay]

## 固定有理子段与实际编号

在下列闭角子段及其负反射上，用所列固定有理 $t$ 计算 $\Delta=\max A_i-\min A_i$，全塔极差严格小于 $1/1000$。复算将每段等分为两个区间，覆盖整段。

| 流 | 正 $s$ 子段 | 固定 $t$ |
| --- | --- | --- |
| 纯规范 | $[2.086,2.088]$ | $26.62827$ |
| 纯规范 | $[7.186,7.191]$ | $26.65750$ |
| 纯规范 | $[91.85,91.93]$ | $26.90535$ |
| 含顶 | $[2.234,2.237]$ | $26.62457$ |
| 含顶 | $[6.822,6.828]$ | $26.65081$ |
| 含顶 | $[93.38,93.45]$ | $26.90321$ |

第 **61,929,922** 枚计重实际正零点给出 $u\simeq0.5930330123355$、$s\simeq91.9112952$。LMFDB 只提供定位值。脚本在 $7668608208637335885628/2^{48}$ 及相邻右端点独立求临界带计数，恰为 $61929921,61929922$，两端 Hardy $Z$ 严格异号。该隔离盒唯一含所报编号的零点，且零点简单。用整个高度盒计算原首钟和差钟，首钟到半整格的距离严格大于 $0.093$。按原二维 theta 定义另算的五个归一化模量均大于 $0.09$。因此可用这个编号自身的稳定相邻步对味联络。 [定位值][lmfdb] · [稳定判据与原首钟][stability] · [固定尺度几何][book]

此编号进入纯规范外根的有理子段。在 $t=26.905345$ 和该角的唯一投影根处，纯规范极差都在 $(0.00007,0.0002)$。含顶流在 $t=26.90346$ 和该角的唯一投影根处都在 $(0.003,0.004)$。两套流都排除这个编号在 $0\le t\le27$ 的精确交汇。两套流的首根和中根见证盒都在 $|d|<5.78\times10^{-8}$ 周内。已公开的完整前缀在此带内逐一认证了 17 枚零点，其中没有一枚落进这些盒。故四个内侧盒及其反射的命中高度均大于 $10^8$。外根子段的首个命中和更高能标的排除仍待验证。 [一亿高度前缀][prefix]

## 统一问题的证据边界

经典 RH 的冻结声明为原双钟的倍高窗逼近定理提供临界线输入。这里的有限编号由带计数和 Hardy $Z$ 直接认证。交点、容差、稳定判据的应用属于书面推导与 Arb 复算。原相对费米子势加上这张场表的普通周期标量后，655776a7 给出每个固定味联络上的零角严格最低点。因而本页两圈交点处仍有正的一圈相对角代价。完整统一还需从同一作用量推导场表、体质量、零 VEV、味背景选择及可比较的有质量两圈阈值与相互作用有效势。 [Omega Math][omega] · [冻结 RH][rh] · [双钟盒计数][boxes] · [零角相对势][fields]

安装 python-flint 0.9.0，在复算目录或下载包解压根运行两种模式。

```sh
python3 -B ch39-fixed-mass-split-wilson-crossings.py
python3 -B -O ch39-fixed-mass-split-wilson-crossings.py
```

[book]: https://github.com/the-omega-institute/trureturing-books/pull/5520
[fields]: https://github.com/the-omega-institute/trureturing-experiments/blob/655776a7/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-periodic-scalars.md
[method]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad7a1ba2/experiments/ch39-omega-research/replay/ch39-fixed-body-wilson-top-crossing.md
[energy]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[gap]: ch39-small-wilson-angle-excludes-all-common-matching-windows.md
[replay]: ch39-fixed-mass-split-wilson-crossings.py
[lmfdb]: https://www.lmfdb.org/zeros/zeta/?N=61929922
[stability]: ch39-adjacent-serre-real-phase-separation.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[boxes]: ch39-rh-reciprocal-log-dyadic-phase-boxes-fixed-scale.md
[prefix]: https://github.com/the-omega-institute/trureturing-experiments/blob/7fe79f9f661c9a912b0e4032456c2ff514ee2810/experiments/ch39-omega-research/replay/ch39-periodic-scalars-hundred-million-nearest.md
