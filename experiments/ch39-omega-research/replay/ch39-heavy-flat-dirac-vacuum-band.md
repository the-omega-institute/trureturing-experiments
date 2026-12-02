# 八十重周期 Dirac 塔的宏观短线真空带与全能标规范排除

固定公开修订 [9c024373][model] 的全部场表和处方、任一光滑保联络五循环等变自对偶荷三稳定味联络 $A$、自旋 $0011$ 及 $M=M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}$。80 座周期平坦味双态超荷单态塔各有 $q=6$、体质量 $M/2$，七行周期复标量仍取原两个体质量档及零 VEV。短 Wilson 线为 $b=de$、$e=(0,0,1,-1)$，令 $|d|$ 表示到整数周的距离。

1. 对同一个 $A$ 和同一个零角基线，完整一圈物质势在 $|d|\le0.065$ 或 $|d|\ge0.095$ 时严格高于 $d_0=0.079$ 处的势，差大于 $0.00444M^4$。因此每个固定 $A$ 的短线整圆全局极小均满足 $0.065<|d|<0.095$。
2. 在整个闭带 $0.065\le |d|\le0.095$，原共同热权两圈规范流和一圈顶汤川流的每个正解在全部 $1\,\mathrm{TeV}\le\mu\le M$ 存在的尺度上满足 $\Delta=\max_i A_i-\min_i A_i>1.27$，统一覆盖 $y_t(1\,\mathrm{TeV})\in[0.8573,0.8659]$。微扰管 $A_i>10$ 的首次退出只能由 $A_1$ 在 $t>30$ 触发。此后形式正解的弱、色支仍分别大于 18。

故这份固定自由谱模型的每个连续短线全圆真空都排除规范交汇和原 $\Delta<0.001$ 容差。 [家族与质量输入][outer] · [流方程][flow] · [重塔模型][model] · [Arb 复算][replay]

## 一、同联络的全圆相对势证书

写 $q_*(w)=|w|^2-(\sum_iw_i)^2/5$、$\ell=w_3-w_4$、$C=3/(8\sqrt5\pi^8)$。定义

$$
R_\beta(Q)=\frac16\int_0^\infty v^3e^{-v-\beta^2\pi^2 Q/v}\,dv
=\frac{x^4K_4(x)}{48},\qquad x=2\pi\beta\sqrt Q.
$$

其中 $R_0=1$，且 $0<R_\beta\le1$。对某个角 $d$ 定义 $c_q(w;d)=\cos(2\pi q\ell d_0)-\cos(2\pi q\ell d)$。

原标量行的 $(|q|,D,\beta)$ 依次为 $(1,60,5\times10^{-8})$, $(4,27,5\times10^{-8})$, $(2,27,5\times10^{-8})$, $(3,30,5\times10^{-8})$, $(6,9,5\times10^{-8})$, $(1,12,0)$, $(4,3,0)$。$D$ 是份数乘弱、色维数。80 座重塔的系数为 $-640$。共同未知味热核的绕行系数为实，绝对值至多四倍自由核。原费米行的 $(|q|,D)$ 为 $(1,6),(4,3),(2,3),(3,2),(6,1)$。因为所有总角色都含同一二阶自旋 $h=e/2$，其绕行符号共为 $(-1)^\ell$。故先对五行求和再取绝对值，得到

$$
\frac{V_A(d)-V_A(d_0)}{M^4}\ge C\sum_{w\ne0}q_*^{-4}
\left[
\sum_{r\in S}D_r R_{\beta_r}(q_*)c_{q_r}
-640 R_{1/2}(q_*)c_6
-8\left|\sum_{r\in F}D_r c_{q_r}\right|
\right].
$$

此界使用同一个 $A$ 和同一个热核，允许任意符合假设的味曲率。绝对值内的和保留共同核所给的抵消。[原绕行支配与减除][energy] · [自由重塔核][model]

令 $j=\max(0,w_i)-\min(0,w_i)$。五个提升值的方差给 $q_*\ge j^2/2$。固定直径 $j$ 的有向绕行数为 $(j+1)^5-2j^5+(j-1)^5=20j^3+10j$，可通过将最小提升移为零计数。故 $J=12$ 外的绝对尾满足

$$
C\cdot2(168+640+8\cdot15)\sum_{j>J}(20j^3+10j)16j^{-8}
< C\cdot2(168+640+8\cdot15)16
\left(5/J^4+10/(6J^6)\right)<0.000127.
$$

有限部分逐项包括两档标量质量及重塔 Bessel 衰减。枚举 122460 个直径不超过 12 的非零绕行代表，按 $5q_*,|\ell|$ 聚合。以 $[i/10000,(i+1)/10000]$ 的闭区间覆盖 $[0,0.065]\cup[0.095,1/2]$ 共 4700 格。每格用 Arb 128 位外包余弦差、有限和和共同核绝对值，再减全尾。最小格下界读数约 $0.00444153548410$，程序逐格严格检验 $>0.00444$。热核实性及自由谱给势的偶性，均匀绝对收敛给整圆连续性，故得到全体固定联络的极小带。[复算][replay]

## 二、闭带上的全谱规范排除

记 $t=\log(\mu/\mathrm{TeV})$、$T=\log(2\times10^{13})$、$a=e^{2(T-t)}\ge1$、$z=y_t^2$。群系数与原处方相同。

$$
 A_i'=-\frac{b_i}{2\pi}-\frac{1}{8\pi^2}\sum_j\frac{B_{ij}}{A_j}
       +\frac{c_i z}{32\pi^3},\qquad
 (\log z)'=\frac{(9/2)z-4\pi(0.85/A_1+2.25/A_2+8/A_3)}{8\pi^2}.
$$

$c=(1.7,1.5,2)$。各表示的一圈和两圈系数均乘自己的完整热权。程序直接用 $T_1=(q^2/60)\dim r_2\dim r_3$、其余 Dynkin 指标及表示二次 Casimir 重建矩阵。重塔的单模 $b_1=4/5,B_{11}=36/25$，共同热权 $H=4e^{-a/4}\Theta_{6de}(a)$，乘 80。其弱与色行全为零。

### 热权上界

令 $r_q=\|1/2+qd\|_{\mathbb R/\mathbb Z}$。原 Gram 论证对 $R^2$ 旋转后的一对单位味最低截面适用。两条乘积标量线的最低平方动量均为 $4r_q^2$，因为两对相反步值的支撑不交且最短提升可平衡。若味最低平方谱为 $s$，联合导数能量界给 $s\ge r_q^2(2-B^2)$，其中 $B^2\le e^{3s}\Theta_0(3)$。若 $r_q>0$ 且 $s\le0.48r_q^2$，则 $s\le0.12$。由 $e^{0.36}\Theta_0(3)+0.48<1.985$ 得 $2-B^2>0.495$，矛盾。因此 $s>0.48r_q^2$。对 $q=6$ 直接使用零谱隙。标量最低平方动量为 $2\|qd\|^2$。[原 Gram 证明][gram]

| $\lvert q\rvert$ | 1 | 4 | 2 | 3 | 6 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 标量圆距离下界 | .065 | .26 | .13 | .195 | .39 |
| 原 Dirac 半角色圆距离下界 | .405 | .12 | .31 | .215 | 0 |

对 $a\ge5$ 逐行用 $K_q(a)\le4.1e^{-(a-5)g_q}$ 及 $S_q(a)\le1.025e^{-(a-5)h_q}$，其中 $g_q,h_q$ 分别为表中距离平方乘 $0.48,2$。标量体质量在这一步取零只增大热权。对 $1\le a<5$ 使用自由热迹支配 $4\Theta_0(a),\Theta_0(a)$。重塔全程用 $H\le4e^{-a/4}\Theta_0(a)$。$\Theta_0(a)$ 枚举 $|n_i|\le5$，余项用第 $j\ge6$ 壳至多 $80j^3$ 项、$Q[n]\ge j^2$ 及相邻项比至多 $(7/6)^3e^{-13a}$。逐项热权随 $t$ 单调非降。以 $1/100$ 的时间网格到 30.62 后加终点 $T$，逐格右端上界乘格长，证实任一固定 $A,d$ 的累积热权上界。所有高层均包含在界中。

### 管域与两个规范差

任一正解上有 $A_3<11.23+1.15t$ 和 $z<1$。在首次 $z=1$ 前，色支上边界处 $A_3'\le7/(2\pi)+26/(8\pi^2\cdot11.23)+2/(32\pi^3)<1.15$。积分顶方程给凸上界

$$
\log z(t)\le 2\log(0.8659)+
\frac{(9/2)t-(32\pi/1.15)\log(1+1.15t/11.23)}{8\pi^2}.
$$

两端严格为负。故首次 $z=1$ 不存在，且 $A_1$ 始终严格下降。

在 $A_i>10$ 管内，从每个方程保留 SM 一圈斜率，丢掉有利的两圈与顶项，其余负项使用 $1/A_j<1/10$ 和累积热权上界。首次退出估计给 $A_1>13$ 至 $t=30$，弱、色支在任何首次退出之前都严格大于 10。弱、色两支在 $t>30$ 的首次 $A_1=10$ 处均大于 36.5。

对任一差 $A_i-A_j$ 分别使用系数差的单侧估计，即只保留所求方向的系数。低段至 27 的 $D_{23}=A_2-A_3$ 下界使用右端累积热权及负 SM 一圈斜率。其余区段求 $D_{12}=A_1-A_2$ 上界，用左端的负 SM 一圈贡献和右端的正载荷。直接顶项分别用 $z<1$ 或 $z>0$ 控制。得到严格外放的界。

| 时间段 | 分离 |
| --- | --- |
| $[0,27]$ | $D_{23}>1.81045$ |
| $[27,28]$ | $D_{12}<-4.29769$ |
| $[28,29]$ | $D_{12}<-4.70206$ |
| $[29,30]$ | $D_{12}<-3.53668$ |
| $[30,T]$（首次退出前） | $D_{12}<-1.27579$ |

最高能段 $D_{23}$ 的单独零点仍待判定。两条独立差的时间覆盖已经严格排除三支相等。

若首次 $A_1=10$ 出现，发生于 $t>30$ 且 $a<3.51$。对 $a\in[1,3]$ 用 $\Theta_0(a)<4.44$，对 $a\in[3,3.51]$ 用 $\Theta_0(a)<1.05$。重塔最近动量单独给 $H\ge4e^{-3a/4}$，因 $Q[n+6de]\le1/2$ 可由一对相反最短提升达到。两段逐矩阵核验总 $B_{21},B_{31}<B_{11}$。由 $A_1'\le-B_{11}/(8\pi^2 A_1)$，随后弱、色支中全部 $1/A_1$ 负项的积分各小于 10。在两支仍大于 10 的时间管内，其余全部负载荷各由先前全时间积分上界控制，SM 余项有利。程序验证两支下界均严格大于 18，封闭首次退出论证。此时 $A_1\le10$，仍有大于 8 的极差。正解若触及 $A_1=0$，该流的正定义域已终止。

## 三、算术与物理范围

上述两个结论在每一个固定稳定联络切片分别成立。它们也覆盖共同连续模型中联络和 Wilson 角可独立变动时的任何全局最小，因为固定该联络后仍可使用同一角竞争者。若实际正零点的首钟和差钟被限制为相关的有限编号，则每个编号只提供其自身角，有限前缀未必含同联络的参照角。跨首钟变分需要同一个稳定族的有效连续性与共同味基线。渐近稠密结论还需原双钟盒计数及相应的极限论证。

《OMEGA MATH》引用的冻结经典 RH 提供全局临界线输入。原六枚有限编号的全临界带计数及 Hardy $Z$ 变号、角隔离、全顶带匹配见 [原有限见证][outer] 和 [重塔增量证书][model]。它们的角远小于本带下限，因此连续真空排除未改变原有限匹配计算。当前证书为书面推导与严格数值区间检查，独立于 RH。扩展到相互作用修正势、味联络与半径选择、全角空间动力学、同一减除方案的有质量两圈阈值仍需对应模型输入。 [Omega Math][omega] · [冻结 RH][rh]

## 重放

使用 Python 3.12 和 python-flint 0.9.0，在 replay 目录运行

~~~sh
python3 -B ch39-heavy-flat-dirac-vacuum-band.py
python3 -B -O ch39-heavy-flat-dirac-vacuum-band.py
~~~

[replay]: ch39-heavy-flat-dirac-vacuum-band.py
[model]: https://github.com/the-omega-institute/trureturing-experiments/blob/9c0243738014fa850d5a049a8b5ddcd5f58470ef/experiments/ch39-omega-research/replay/ch39-heavy-flat-dirac-wilson-instability.md
[outer]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[flow]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad7a1ba2c84f038e746d6d05bc6c3cb5b3c42b79/experiments/ch39-omega-research/replay/ch39-fixed-body-wilson-top-crossing.md
[energy]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[gram]: https://github.com/the-omega-institute/trureturing-experiments/blob/9c0243738014fa850d5a049a8b5ddcd5f58470ef/experiments/ch39-omega-research/replay/ch39-equivariant-low-spectrum-spin-gauge-obstruction.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
