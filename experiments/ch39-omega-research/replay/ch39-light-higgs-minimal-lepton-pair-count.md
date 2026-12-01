# 轻体希格斯下短线轻子对的一圈计数

在同一 $1\,\mathrm{TeV}$ 边界上，若短线的 $(L,E)$ 与 $(Q,U,D)$ 各自严格等谱，尖阈值交汇至少需要 **六条活跃轻子短线**。整个输入盒都给出这个整数下界。对 $h\le130\,\mathrm{GeV}$，原生几何的尖阈值与有限固有时两种处方都排除**至多五条新增短线**。若新增线数任意，尖阈值处方容许恰有五条活跃轻子短线，本文给出同一几何内的对偶直和构造。每条活跃轻子短线计一次，其中 $L$ 和 $E$ 分别是一个矢量型 Dirac 层。这里的「活跃」指尖阈值下至少一个层有正曝光量。没有尖开关的固有时处方用总短线数陈述排除域。

## 局域汤川项与质量配对

沿用原秩五模型的短磁通量 $\pm u$、零磁周期、七个带荷权与规范零模顶角。将弱权合回标准模型表示，依次写 $(Q,U,D,L,E)=(Q,u^c,d^c,L,e^c)$。整数荷 $q=6Y$ 为 $(1,-4,2,-3,6)$，味符号 $\epsilon=(+,-,-,+,-)$。原双钟只通过 $d=x-y$ 给出超荷和乐，零磁周期上的向量记为 $e=(1,-1)$。对任意一条短线，记其味角为 $f$，共同费米子自旋角为 $s\in\{0,1/2\}^2$，则 $a_r=s+\epsilon_r f+q_r d e$。 [b4268aef 的模型与全谱](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [固定源复算](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py)

只取一份周期、味中性、超荷 $q_H=3$ 的最小耦合复体双重态。把它的内协变拉普拉斯用费米子相同的 $M=M_{\rm KK}$ 和原度量标定。取 $k$ 为 $3d$ 的最近整数，记 $\delta=3d-k$。标量倒格度量为 $G_4=I_4+\mathbf 1\mathbf 1^{\mathsf T}$，最靠近整数格的代表是 $(0,0,\delta,-\delta)$，因为它逐坐标取最近格点且坐标和为零。故其几何动量质量为 $h=\sqrt2 M|\delta|$。文中的 $130\,\mathrm{GeV}$ 界加在这个量上。若动力学只约束极点质量，允许负二次项抵消内动能、独立标量动能归一化、额外标量平坦和乐或四维局域化，则须重新建立同一个 $h$ 界。以该唯一标量轻模构成 SM 基线。所算费米质量是未破缺谱的 Dirac 质量，局域汤川顶角的强度与破缺后的谱需要另行推导。 [5c09622be 的质量三角不等式](https://github.com/the-omega-institute/trureturing-experiments/blob/5c09622be/experiments/ch39-omega-research/replay/ch39-light-bulk-higgs-native-short-gap.md) · [轻标量及正 KK 模](ch39-rank-five-light-higgs-proper-time-bound.md#希格斯轻模与正质量-kk-模)

三个局域顶角 $QUH,QDH^\dagger,LEH^\dagger$ 的味、超荷与自旋角色相消。它们要求 $a_Q+a_U=-3de$、$a_Q+a_D=a_L+a_E=3de$，等式取模整数格。乘上 $\epsilon_r$ 可重标每条费米子格，得到共同味角加 $r_rd e$，其中 $r=(1,4,-2,-3,-6)$，因为 $\epsilon_rs\equiv s$。对应后项的整数动量平移 $\pm ke$，使 $(Q,U),(Q,D),(L,E)$ 的动量向量各差 $\pm\delta e$。共用磁层 $j$ 的质量是该向量与磁分量一起的范数，$G_u=\frac13\left(\begin{smallmatrix}4&1\\1&4\end{smallmatrix}\right)$ 且 $G_u e=e$。反三角不等式逐格给出
\[
 |m_U-m_Q|,\quad |m_D-m_Q|,\quad |m_E-m_L|\le h .
\]
对最轻质量各自取最小值也成立。$h=0$ 时两个组各自全谱相等，配对本身只用了共同角色和等距质量算子。角色匹配给出局域顶角的和乐条件，实际汤川矩阵还取决于波函数积分。 [原短线超荷角色](ch39-hypercharge-from-native-short-flavor-line.md) · [整格配对](ch39-rank-five-light-higgs-proper-time-bound.md#三条短线的整格配对)

取 $10^3\le\mu/\mathrm{GeV}\le10^{15}$ 与 $M/\mathrm{GeV}\ge 10^{16}$。尖阈值下，因为 $G_u\succeq I$ 且非零磁层平方隙大于 $M^2/2$，每线每表示至多一层能开启。正标量 KK 层的平方隙大于 $1.99M^2$。原长线的自由方向读不到超荷和乐，原满秩线的角由平移吸收，两个完整谱在三支上分别只给共同位移。原三手征代已计入 SM 系数，额外成对的零模亦按 Dirac 层计。本文采用固定低能边界与同源相对谱处方。富含带荷阈值时的低能数据重拟合、有限反项、绝对高能匹配或高圈项各有自己的输入。 [原模型谱与计数](ch39-three-chiral-vectorlike-resonance-extension.md) · [c93ba236 的共同边界](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-relative-dirac-boundary-scheme.md)

## 两个投影与输入盒

设 $\mu_0=1000\,\mathrm{GeV}$，$t=\log(\mu/\mu_0)$，$A_i=4\pi/g_i^2$，$g_1$ 采用 GUT 归一。记 $b=(41/10,-19/6,-7)$，$b_r=4T(r)/3$ 为 Dirac 跑动向量。完整家族在三支上均为 $8/3$，所以 $b_Q+b_U+b_D$ 与 $-(b_L+b_E)$ 的投影相同。轻子组向量是 $b_L+b_E=(6/5,2/3,0)$。取 $X=(X_1,X_2,X_3)$ 的差 $(X_{12},X_{23})$，两组斜率 $(109/15,23/6)$ 与 $(8/15,2/3)$ 的行列式为 $14/5$。定义两行独立投影
\[
 P_t X=\frac5{14}\left(\frac23 X_{12}-\frac8{15}X_{23}\right),\qquad
 P_V X=\frac5{14}\left(-\frac{23}{6}X_{12}+\frac{109}{15}X_{23}\right).
\]
令 $(t_0,V_0)=(P_t,P_V)(2\pi A(\mu_0))$。在尖阈值下，质量 $m$ 的曝光量为
\[
 W(m)=\left[\log\frac{\mu}{\max(m,\mu_0)}\right]_+,\qquad 0\le W\le t.
\]
若在 $h=0$ 记 $V=\sum_{\rm 短线}(W_L-W_Q)$，两投影给出的交汇方程恰为 $t=t_0$、$V=V_0$，共同逆耦合另须为正。每条活跃线至多提供 $t$，所以 $V\le Nt$，其中 $N$ 是活跃轻子短线数。这一计数只用场表、曝光量界和组内退化。它也适用于具有相同场表与假设的其他几何。若多层开启，$N$ 应按可贡献的层计数。 [源一圈归一](ch39-three-chiral-vectorlike-resonance-extension.md#四维阈值需要多少双重态)

中心值 $g=(0.467453,0.63811,1.0583)$ 给出 $t_0=16.3569576590807\ldots$、$V_0=91.0655722225561\ldots$，以及 $\mu_0e^{t_0}\simeq1.27\times10^{10}\,\mathrm{GeV}$。对三个坐标各自加上 $\pm(0.000027,0.00003,0.0030)$，每个 $g_i\mapsto 8\pi^2/g_i^2$ 严格单调，因此对应一个逆耦合坐标盒。两行及其线性组合的端点在八个角取得。对比值，盒内任一点是角点的凸组合，$V_0/t_0$ 可写成以相应正的 $t_0$ 重新加权的角点比值凸组合。以下小数界均向外取整。 [输入表 2](https://arxiv.org/html/2510.01312v2#Sx1.T2) · [原输入盒复算约定](ch39-rank-five-input-box-two-doublets.md#输入盒的精确极值)

| 量 | 严格下界 | 严格上界 |
| --- | ---: | ---: |
| $t_0$ | 16.26339 | 16.45117 |
| $V_0$ | 89.89444 | 92.22788 |
| $V_0/t_0$ | 5.46432 | 5.67089 |
| $V_0-5t_0$ | 7.63862 | 10.91089 |

故 $h=0$ 的整个尖阈值输入盒满足 $N\ge6$。对 $0\le h\le130\,\mathrm{GeV}$，保留 $V=\sum(W_L-W_Q)$，并引入每条线的 $\Delta_U=W_U-W_Q$、$\Delta_D=W_D-W_Q$、$\Delta_E=W_E-W_L$。截在 $\mu_0$ 以及取正部给出 $|\Delta_r|\le \Delta=\log(1+130/1000)$。由同一场表得到各行权重

| $r$ | $Q$ | $U$ | $D$ | $L$ | $E$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| $21P_tb_r$ | $-12$ | $8$ | $4$ | $-4$ | $4$ |
| $21P_Vb_r$ | $90$ | $-67$ | $-44$ | $44$ | $-23$ |
| $21(P_V-5P_t)b_r$ | $150$ | $-107$ | $-64$ | $64$ | $-43$ |

三支交点须满足
\[
 t_0=t+\frac1{21}\sum(8\Delta_U+4\Delta_D+4\Delta_E),\qquad
 V_0=V-\frac1{21}\sum(67\Delta_U+44\Delta_D+23\Delta_E).
\]
总短线数为 $S$ 时，两项误差界分别为 $(16/21)S\Delta$ 和 $(134/21)S\Delta$。$S\le6$ 时前者小于 $0.55871$，后者小于 $4.67919$。直接保留同一输入角与同一配对误差，得到
\[
 7.63862<V_0-5t_0
 \le (N-5)t+\frac{214}{21}S\Delta .
\]
$S\le6$ 且 $N\le5$ 时，右边严格小于左边，余量 $>0.16588$。这个推论只需场表、一轻层、质量配对和固定边界。另一个对任意有限 $S$ 成立的界来自 $P_V+(15/2)P_t$。其 $Q,U,D$ 权为 $0,-1/3,-2/3$，$L,E$ 权为 $2/3,1/3$。故 $V_0+(15/2)t_0\le(N+15/2)t$。整个输入盒的左侧大于 $(15/2)\log(10^{12})$，所以尖阈值窗内至少有一条活跃轻子短线。

## 原生短线与模三支路

当 $k\equiv0\bmod 3$，$Q$ 与 $L$ 角差 $4de$ 的余量为 $(4/3)\delta e$。由此 $|m_L-m_Q|\le4h/3$ 且 $|W_L-W_Q|\le(4/3)\Delta$。若 $S\le6$，第二投影至多为 $6(4/3+134/21)\Delta<5.66$，输入盒却要求 $V_0>89.89444$。若 $h=0$，此支路对任意 $S$ 都有 $V=0$。

当 $k\not\equiv0\bmod3$，原生短线固定 $f=(x,y)$，$L$ 的角两坐标之差为 $s_3-s_4-5d$。模一后，$s_3-s_4-5k/3$ 的距离至少 $1/6$。于是
\[
 \frac{m_{L,\rm native}}{M}
 \ge \frac{1/6-5|\delta|/3}{\sqrt2}>0.11,\qquad
 m_{E,\rm native}\ge m_{L,\rm native}-h>0.1M .
\]
原生 $L,E$ 都不开启。$S\le6$ 时新增线至多五条，因此 $N\le5$。两支路合起来排除至多五条新增短线。$h=0$ 时若有交点，六条活跃线必须全部新增。 [原模三排除与谱隙](ch39-light-bulk-higgs-native-short-gap.md#规范投影与原短线的两个相位情形)

有限固有时取 $W_{\rm PT}(m)=\frac12\int_{\mu^{-2}}^{\mu_0^{-2}}e^{-sm^2}\,ds/s$，仍有 $0\le W_{\rm PT}\le t$。单层 Lipschitz 常数至多 $2\sqrt5/(7\mu_0)$。其导数绝对值在 $p=m/\mu_0>0$ 时受 $(1-e^{-p^2})/(p\mu_0)$ 控制，最大点的 $u=p^2$ 满足 $e^u=1+2u$ 且 $u>5/4$。故配对误差用 $D_{\rm PT}=2\sqrt5\,h/(7\mu_0)\le0.083054$。对每个投影，六条线及标量正 KK 的尾贡献绝对值各小于 $10^{-8}$。具体地，每表示远格点与正磁层的曝光量分别受 $B(8,0.249)$ 和 $B(32,0.5)$ 控制，标量正 KK 受 $B(64,1.99)$ 控制，其中 $B(C,g)=C e^{-99g}/(200g)$。这些界来自 $\tau=(M/\mu)^2\ge100$、最近格点之外的范数至少 $1/2-h/M$、磁隙及 $\tau=1$ 的高斯热迹。轻标量用质量 $h$ 代替基线近似时，只加 $b_L[W_{\rm PT}(h)-t]/4$，第三行投影对此项非正。

在 $k\not\equiv0\bmod3$ 支路，原生 $m_L>\mu$ 给 $W_{\rm PT}(m_L)\le e^{-1}/2<1/2$，其余至多五条线各给 $W_L-W_Q\le t$。代入 $P_V-5P_t$，得交汇必要量的缺口 $>2.06$。在 $k\equiv0\bmod3$ 支路，$W_L-W_Q\le(4/3)D_{\rm PT}$，同一投影的缺口 $>1.89$。这些有限固有时界覆盖固定物质表的完整塔，包括恰好零质量的额外 Dirac 层。 [秩五模型的固有时尾与标量计数](ch39-rank-five-light-higgs-proper-time-bound.md#全部远动量与磁激发)

## 任意线数时的尖阈值反例

用连续双钟相位、周期自旋、$M=10^{16}\,\mathrm{GeV}$、$\mu=10^{14}\,\mathrm{GeV}$、$h=100\,\mathrm{GeV}$ 和中心输入。令 $\delta=h/(\sqrt2M)$、$d=(1+\delta)/3$，并取 $x+y=1/2$。在原生短线上，各组的重标角坐标和为 $1/2$，故没有任何带荷层开启。以下每一对都加原短曲率线与其对偶，味角取 $f,-f$。因此每对的总行列式联络平凡，秩二曲率的平方楔积为零，原满秩线的三个净手征家族保持原样。

- 加 $K=48\,000\,000\,000\,000$ 个同角的对偶线对。对第一条线令 $f=[(\mu-z)/(\sqrt2 M)]e-de$。当 $z\in(99.05,99.08)\,\mathrm{GeV}$，重标的 $Q,U,D$ 质量分别是 $\mu-z,\mu-z+h,\mu-z-h$，所以只有 $Q,D$ 有正曝光量。该线的 $L,E$ 和对偶线全部带荷组都重，相关格角分量离整数至少 $1/3-0.011$。
- 再加两对相同的对偶线。取 $f$ 沿 $(1,1)$，令 $M\|f\|_{G_u}=m$，$m\in(30000,40000)\,\mathrm{GeV}$。这四条线上，$L$ 与 $E$ 的质量分别为 $\sqrt{m^2+h^2}$、$\sqrt{m^2+4h^2}$，夸克组重。
- 最后加一对 $f=\mu e/(\sqrt2 M)$ 的对偶线。第一条的 $L,E$ 质量为 $\mu-h,\mu-2h$，对偶的为 $\mu+h,\mu+2h$。因此恰多一条活跃轻子线。两条的夸克组均重。

上述轻组的格角范数小于 $0.011$，所以应用所给整数平移后保留的格点是最近点。其他各组由坐标距离或坐标和下界保证重隙；全部正磁层及正标量 KK 也在能窗之外。五条活跃线上均有两个轻子层开启。

记 $X_t(z,m)$ 和 $X_V(z,m)$ 为所有新增阈值的两投影。对每个闭区间里的 $m$，$t+X_t(z,m)-t_0$ 随 $z$ 严格下降，在 $z=99.05$ 端严格为正，在 $z=99.08$ 端严格为负。这里每个夸克线对的 $P_t$ 贡献是 $[-12W(\mu-z)+4W(\mu-z-h)]/21$，其余 $P_t$ 项只随 $m$ 变化。由此有唯一连续根 $z(m)$。$P_V$ 的夸克部分为 $K[90W(\mu-z)-44W(\mu-z-h)]/21$，随 $z$ 严格增加。取两端包住它，得 $X_V(z(m),m)-V_0$ 在 $m=30000$ 时大于 $0.21$，在 $m=40000$ 时小于 $-0.90$。介值定理给出同时满足的交点。整个根盒内，交点的第三支逆耦合大于 $19$。尖阈值下一圈逆耦合随对数能量是分段凹的，所以三支从正的固定边界到交点始终为正。

这是允许大量对偶直和与共同相位微调时的有限一圈模型交点。它利用许多夸克线的微小非退化曝光量。构造只需要求给定能窗及 $h$ 界，自身携带巨大的味秩。证明适用于选定连续相位和尖阈值固定边界。实际黎曼零点的精确命中、由原主联络选定这些味角、富含阈值时的低能输入转换与高圈可靠性都需要独立证据。

## 复算

在本目录运行。脚本读源模型的场表，用有理数复算投影与模三剩余类，用单线程 192 位 Arb 核对八角点、固有时尾、反例的端面符号与共同逆耦合下界。解析证明负责区间内部、完整谱的层计数与根的存在性。 [复算程序](ch39-light-higgs-minimal-lepton-pair-count.py)

~~~sh
python3 -B ch39-light-higgs-minimal-lepton-pair-count.py
~~~

本次以 python-flint 0.9.0 运行，退出码为 0。得到尖阈值排除余量 $>0.16588$、固有时两支路统一余量 $>1.89$，及反例根盒 $99.05<z/\mathrm{GeV}<99.08$、$30000<m/\mathrm{GeV}<40000$。结果约束第 39 章第一问的固定一圈模型。原书关于同一主联络的四项无拟合推导均仍开放。 [《量子计算的几何直觉》§33.9 四问](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [《Omega 统一论》四问总账](https://github.com/the-omega-institute/trureturing-books/blob/main/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md)
