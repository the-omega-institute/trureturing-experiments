# 固定首零点绕数的近交汇在全体零点中有多稀少？

固定首枚正零点标定的绕数和 KK 标尺。令命中表示在闭能窗 $[4.9,5.1]\times10^{13}\,\mathrm{GeV}$ 内存在一个共同能标，使三个一圈逆耦合均为正且极差至多 $0.01$。全谱尖阈值模型在全部正非平凡零点的计重编号上有自然密度 $\delta_{0.01}$，并满足

$$
\boxed{1.30062\times10^{-13}<\delta_{0.01}<1.47132\times10^{-13}}.
$$

同一模型、同一能窗的**精确**交汇密度为 **0**，首枚是已认证的精确交点。只开两条新增 $L$ 双重态时，近交汇的质量带在整张相位环面上的面积约为 $1.31680\times10^{-13}$。下界从这条带扣除竞争层，上界另计竞争层可产生的命中。容差由本题固定。复算只在标定时读取第 1 枚零点。[冻结设计 329c5638](https://github.com/the-omega-institute/trureturing-experiments/blob/329c56380159f188c324930c5fd6e1e2b2c92264/experiments/ch39-omega-research/replay/ch39-first-zero-winding-holdout-design.md) · [扩展模型 b4268aef](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md)

## 固定输入和全谱

令 $\mu_0=10^3\,\mathrm{GeV}$，$t=\log(\mu/\mu_0)$，$t_l,t_h$ 为闭窗两端，$A_i^0=4\pi/g_i^2$。采用 $g=(0.467453,0.63811,1.0583)$，$b=(41/10,-19/6,-7)$。为把同一尖阈值处方用于整个相位环面，取固定边界下的阈值增量
$$
W_m(t)=[\log(\mu/m)]_+-[\log(\mu_0/m)]_+.
$$
这里 $m\le\mu_0$ 时取 $W_m(t)=t$，包括零质量的连续极限。每支逆耦合为
$$
A_i(t)=A_i^0-\frac{b_i t+\sum_\alpha\Delta b_{i,\alpha}W_{m_\alpha}(t)}{2\pi}.
$$
该式固定 $A_i(\mu_0)=A_i^0$。低于 $1\,\mathrm{TeV}$ 的额外带电层需要重新匹配实验边界时，可把含这种层的相位全部剔除。本文给出的两端界对这项限制也成立。[低能中心输入 c93ba2368](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-spacelike-vacuum-polarization-dirac-thresholds.md) · [Antusch、Hinze、Saad，表 2](https://arxiv.org/html/2510.01312v2#Sx1.T2)

令 $D_{ij}=A_i-A_j$，$b_{ij}=b_i-b_j$，上标 $0$ 表示边界值。设 $J=b_{23}D_{12}-b_{12}D_{23}$。两条新增 Dirac $L$ 双重态所需的总对数权重及等质量交点为
$$
W_*=-15\pi J_0/44,\qquad
t_*=\frac{2\pi D^0_{23}-2W_*/3}{b_{23}},\qquad
m_*=\mu_0\exp(t_*-W_*/2).
$$
固定 $\eta=905759x-726773y$、$d=x-y$，角以周计。记 $|\eta|$ 为到最近整数的距离，$e_1=|\eta_1|$ 为首枚的绕角距离。再令
$$
c=\sqrt{10/3},\qquad M=M_{\rm KK}=\frac{m_*}{c e_1},\qquad r=\mu_h/M .
$$
首枚复算给出 $e_1\simeq5.16251166498709\times10^{-13}$，$M\simeq1.93610730854315\times10^{16}\,\mathrm{GeV}$，$m_*\simeq18248.61223636\,\mathrm{GeV}$。程序用高度 14 和 15 的临界带计重值 0 和 1，以及内部有理端点上的 Hardy $Z$ 异号，认证首枚及其钟角。该枚窗内只有双重态的两条 $L$ 层开启，对应 $\mu_*\simeq5.00178632\times10^{13}\,\mathrm{GeV}$，共同逆耦合约为 $38.66618$。[双钟及原三重核](ch39-real-zero-clock-flat-twists-three-chiral-modes.md#原始频率与全局扭转) · [首枚标定和固定谱](ch39-first-zero-winding-holdout-score.md#固定输入与零点编号)

短线的归一化平方质量为 $G[a+n]$，其中 $n\in\mathbb Z^2$，$G[(p,q)]=5(p+q)^2/6+(p-q)^2/2$。用整数超荷 $q_j=6Y_j$ 与味符号 $\epsilon_j$，原短线角可取 $B_{\epsilon_j q_j}(x,y)$，其中 $B_j(x,y)=(x+jd,y-jd)$。新增短线的磁曲率相反，两条读同一平坦部分。整体味反号可由格点反号吸收，因此它们具有相同的合成角代表 $(\eta+k_jd,\eta-k_jd)$，$k_j=3+\epsilon_j q_j$。记 $p_j=1+2\epsilon_jq_j$。原 $Q,D$ 的短线谱相同，其相位代表只差一次坐标交换。质量足够低的新增 $L$ 层为两条质量均等于 $Mc|\eta|$ 的 Dirac 双重态。[固定设计的同平坦部分](ch39-first-zero-winding-holdout-design.md) · [原短线倒格与磁基态重数](ch39-hypercharge-from-native-short-flavor-line.md#两枚实际零点的首-landau-层以下谱) · [原 $Q,D$ 等谱](ch39-actual-zero-native-gauge-threshold-resonance-density.md#单手征谱与局部行列式)

| 表示 $j$ | $p_j$ | $k_j$ | 单层 $\Delta b_{23}$ | 单层在 $2\pi F$ 中的系数 |
| --- | ---: | ---: | ---: | ---: |
| $Q$ | 3 | 4 | $2/3$ | $23/33$ |
| $U=u^c$ | 9 | 7 | $-2/3$ | $-23/66$ |
| $D=d^c$ | $-3$ | 1 | $-2/3$ | 0 |
| $L$ | $-5$ | 0 | $2/3$ | 0 |
| $E=e^c$ | $-11$ | $-3$ | 0 | $-23/66$ |

上表的 $F=D_{23}+(5/44)J$。每层 $\Delta b_i=4T_i/3$，$T_1=(3/5)d_3d_2 Y^2$，$T_2$、$T_3$ 用基本表示迹 $1/2$ 乘另一因子的维数。$\Delta b_{23}=\Delta b_2-\Delta b_3$，$2\pi F$ 中的系数乘各层的 $W_m$。新增层按两份计，原 $Q,D$ 对 $D_{23}$ 的贡献相消。中性场的规范迹为零。长线 $v$ 和满秩线 $w$ 的整家族阈值给共同平移，故在 $J,D_{23},F$ 中逐层相消。三个手征族已计入基准。由于 $r^2<1/32$，短、长线每个谱分支至多有一个磁基态动量进入窗内。居中格点以外的任一动量的归一化平方质量分别至少为 $1/4$、$1/32$。全部正磁激发（包括 $w$ 的全部正谱）至少有 $\sqrt3/\pi$。因此表中层及至多一个 $v$ 整家族已覆盖窗内全部带荷阈值。[长线、满秩线与逐层相消](ch39-actual-zero-native-gauge-threshold-resonance-density.md#相对一圈读数) · [尖阈值的全谱覆盖](ch39-first-zero-winding-holdout-score.md#正谱覆盖)

## 仅两条新增 $L$ 的质量带

仅两条新增 $L$ 开启时，$|D_{23}|\le\tau=0.01$ 要求它们的总权重 $W\ge W_*-\frac32 b_{23}(t_h-t_*)-3\pi\tau>t_h$。在 $\mu_0\le m\le\mu$ 的对数区间写 $v=\log(m/m_*)$。对 $m<\mu_0$，等价地用 $m_{\rm eff}=\mu_0$ 代入 $v$。置 $u=t-t_*$，三个差乘以 $2\pi$ 后为
$$
2\pi(D_{12},D_{23},D_{13})
=\left(-\frac{101}{15}u-\frac{8}{15}v,\;
        -\frac{31}{6}u+\frac43 v,\;
        -\frac{119}{10}u+\frac45 v\right).
$$
令
$$
a=\frac{101}{15},\qquad b=\frac{31}{6},\qquad
\rho=\frac{4/5}{a+b},\qquad \sigma=\frac8{15}+a\rho .
$$
在 $u=\rho v$ 时 $D_{13}=0$ 且 $D_{12}=-D_{23}$。两项随 $u$ 同向严格下降，所以任意偏移都使其中一项的绝对值增大。此时最小极差为 $\sigma|v|/(2\pi)$。令 $V=2\pi\tau/\sigma$。复算验证 $[-\rho V,\rho V]$ 落在能窗对 $u$ 的范围内，且 $m_*e^{-V}>\mu_0,\ m_*e^V<\mu_l$，故亚 TeV 的新增 $L$ 也不会扩大这条带。两侧绕角带 $I$ 和其面积 $B$ 为
$$
I=\{e_1e^{-V}\le |\eta|\le e_1e^V\},\qquad
B=2e_1(e^V-e^{-V}) .
$$
在该带取 $u=\rho v$。即使有 $v$ 线的整家族开启，$A_3$ 至少为 $A_*-\frac{7\rho V}{2\pi}-\frac{(8/3)t_h}{2\pi}$，其中 $A_*=A_3^0+7t_* /(2\pi)$。这个下界大于 $\tau$，故三个逆耦合均为正。

## 整映射与竞争层的条件面积

取 $\eta$ 在 $[-1/2,1/2)$ 的代表元，并取 $d$ 模一。相位映射的矩阵、行列式和覆盖次数分别为
$$
\begin{pmatrix}905759&-726773\\ 1&-1\end{pmatrix},
\qquad -178986,\qquad H=178986 .
$$
这是满秩的环面同态。其推前是归一化 Haar 测度，每个 $(\eta,d)$ 上的 $H$ 个原像等权。具体地，写 $x=y+d$，则 $y=(\eta-905759d+j)/H$，$0\le j<H$。在一次固定 $(\eta,d)$ 的条件积分中，$s=x+y=2y+d\bmod1$ 取 $H/2$ 个等权点，间距 $2/H$。对任意 $|\eta|$ 条件，$d$ 仍均匀。以下按这个网格积分，避免把 $s$ 当成第三个独立的连续变量。

对 $0<\varrho\le r$，原短线某表示的质量至多 $M\varrho$ 蕴含
$$
\|p_jd\|\le\sqrt2\,\varrho,\qquad
\|s\|\le \sqrt{6/5}\,\varrho=2\varrho/c.
$$
更直接地，给定 $d$ 后使 $|p_jd-\ell|\le\sqrt2\,\varrho$ 的整数 $\ell$ 唯一。在整数格上，动量的和与差同奇偶，因此在固定 $d$ 的提升中要求 $s$ 到 $\ell+2\mathbb Z$ 的距离至多 $2\varrho/c$。当 $y$ 遍历模一原像，$s$ 的实提升 $2y+d$ 在长为 2 的圆上走 $H$ 个间距 $2/H$ 的点。一个半径 $2\varrho/c$ 的窗口给条件上界 $2\varrho/c+1/H$。共振条 $\|p_j d\|\le\sqrt2\,\varrho$ 在 $d$ 上的测度是 $2\sqrt2\,\varrho$。相乘得到任意固定 $\eta$ 上单个原短线质量事件的上界
$$
P_o(\varrho)=2\sqrt2\,\varrho\,\big(2\varrho/c+1/H\big).
$$
直接应用 $G\succeq I$ 时，$G[a]\le\varrho^2$ 的相位必须位于半径 $\varrho$ 的圆盘中。原短线各映射 $B_{\epsilon_j q_j}$ 满秩，故它把 Haar 测度推前为 Haar 测度。单个原短线的无条件面积因此也至多 $4\varrho^2$。这一更便宜的界用于吸收极深的质量尾。

新增竞争层 $k\ne0$ 的格质量有下界，且在能进入窗内的格点上可写为
$$
m^2/M^2=c^2(\eta-\nu/2)^2+2(kd-\ell/2)^2,\qquad
\nu\equiv\ell\pmod 2 .
$$
因此 $\eta$ 落在 0 或半周附近，在给定奇偶上，$d$ 落在中心 $j/|k|$ 或 $(2j+1)/(2|k|)$ 的条内，半宽至多 $r/(\sqrt2|k|)$。同一奇偶下合并同心条并取较宽的半宽。非重合中心的条不相交，复算以有理数 $r/\sqrt2<1/500$ 检查全部间距。每个奇偶分别得到半宽因子和 $275/84$、$74/21$，偶支的总长上界为
$$
P_a=\frac{2r}{\sqrt2}\frac{275}{84}.
$$
具体到 $Q$，它的中心为 $j/4$ 或 $(2j+1)/8$。结合 $P_o$ 使用的原短线条，复算用 $\sqrt2r<1/250$ 检查新增 $Q$ 与新增 $U,E$、原 $U,E$ 的条。不同中心之间无交集，唯一的同心情形在偶支 $d=0$。在这个交集附近取 $d$ 的居中提升，新增 $Q,D,L$ 同用 $\nu=\ell=0$ 的格点，质量按 $|k|$ 单调。

## 完整命中集的上界

定义 $u_h=t_h-t_*$，并用 $W_{aj},W_{oj}$ 表示单份新增和原短线 $j$ 的权重。表中系数给出
$$
2\pi F=\frac{23}{33}
\left[-\frac{11}{2}u+2W_{aQ}-W_{aU}-W_{aE}
+W_{oQ}-\frac{W_{oU}+W_{oE}}2\right].
$$
对于极差至多 $\tau$ 的三支耦合，有 $|F|\le(115/264)\tau$，因为 $F=(23/132)D_{23}+(115/264)D_{12}$，作为 $A_1,A_2,A_3$ 的线性形式，其正系数和为 $115/264$。另由 $D_{23}$ 得
$$
2W_{aL}+W_{oL}+2W_{aQ}\ \ge\
W_*-\tfrac32 b_{23}u_h-3\pi\tau .
$$
省去的 $U,D$ 项在等式左端带负号，$oQ,oD$ 相消。右边大于 $t_h$，所以无新增 $L$ 时必有新增 $Q$ 开启。

先排除 $W_{aL}=0$ 的命中。远离偶支 $d=0$ 的 $Q$ 条内，没有任何 $U,E$ 竞争层，$F$ 给 $2W_{aQ}\le C_Q$，其中
$$
C_Q=\tfrac54\pi\tau+\tfrac{11}2 u_h .
$$
偶支 $d=0$ 的 $Q$ 条中，新增 $L$ 未开启即 $Mc|\eta|\ge\mu$，于是 $m_{aQ}\ge Mc|\eta|\ge\mu$。这与 $Q$ 开启矛盾。故所有命中均有新增 $L$ 开启。其质量条件又迫使 $|\eta|\le r/c$，落在偶支。

在偶支 $d=0$ 的 $Q$ 条内，$W_{aQ}\le W_{aL}$ 且 $W_{aD}\ge W_{aQ}$，因为 $|k_D|=1<4$。在 $D_{23}$ 的必要条件中，$2W_{aQ}-2W_{aD}\le0$，所以 $2W_{aL}+W_{oL}\ge W_*-\tfrac32 b_{23}u_h-3\pi\tau$。在其它 $Q$ 条内用 $2W_{aQ}\le C_Q$。$Q$ 未开启时该上界也成立。全域得到
$$
2W_{aL}+W_{oL}\ge W_*-\tfrac32 b_{23}u-3\pi\tau-C_Q .
$$
对 $W_{aL}>0$ 有 $W_{aL}\le t-\log(Mc|\eta|/\mu_0)$。结合 $W_*=2\log(\mu_*/m_*)$，推出逐相位的必要条件
$$
|\eta|\le K\exp(W_{oL}/2),\qquad
K=e_1\exp\!\left(\tfrac{31}{8}u_h+\tfrac{3\pi\tau}{2}+\tfrac12 C_Q\right).
$$
这里 $W_{oL}$ 可取窗上端的权重，因为它随能标单调。$K$ 约为 $6.27773\times10^{-13}$。当原 $L$ 在上端没有权重时，完整命中在 $|\eta|\le K$ 内。若在上端也无其它竞争层，命中只能落在 $I$。其余相位可用 $P_a+3P_o(r)$ 控制，其中原 $Q,D$ 算一支，原 $U,E$ 各一支。因此此部分的上界为 $B+2K(P_a+3P_o(r))$。

原 $L$ 在窗上端有权重时，以整数 $j$ 分层 $j\le W_{oL}(t_h)<j+1$，$0\le j<25$。固定边界给 $W_{oL}(t_h)\le t_h<25$。第 $j$ 层的质量至多 $\mu_h e^{-j}$，绕角宽度至多 $2K e^{(j+1)/2}$。对每层用 $P_o(r e^{-j})$ 并把两个几何和扩展到无穷。为统一覆盖任意低质量，亦可先把 $m_{oL}\le\mu_h e^{-25}$ 的相位用无条件面积界计入。由此得原 $L$ 的附加贡献上界
$$
C_L =
4K\sqrt2\,r e^{1/2}
\left(\frac{2r/c}{1-e^{-3/2}}+\frac{1/H}{1-e^{-1/2}}\right)
+4(r e^{-25})^2 .
$$
两个指数分别来自共振条宽与网格窗宽的乘积，以及共振条宽与单网格点误差的乘积。末项是极低质量区的外接方形面积。

下界从 $I$ 上排除全部竞争层，面积至少 $B(1-P_a-4P_o(r))$。其中原短线的四支是 $Q/D,U,L,E$。为同时覆盖要求所有额外带荷质量高于 $\mu_0$ 的口径，还可扣除长线 $v$ 的亚 TeV 区域。长线的倒格 $\succeq I/8$，相位为平移后的 $(x,y)$，故面积至多 $32(\mu_0/M)^2$。其余进入这个下界的相位上，两条新增 $L$ 质量高于 $\mu_0$，其它短线层质量高于 $\mu_h$。所以可复用的上下界为
$$
B(1-P_a-4P_o(r))-32(\mu_0/M)^2
\ \le\ \operatorname{Haar}(\text{完整命中})
\ \le\ B+2K(P_a+3P_o(r))+C_L .
$$

## 实际编号密度与精确交汇

原双钟在全部正非平凡零点的纵坐标上按重数无条件 Haar 等分布。所用公开证明以复合二次域的字符分离双钟的任意非零频率，利用 Landau 零点和及偏离临界线的零点计数界验证 Weyl 判据，并控制末端同高重数。任何固定的 Jordan 可测相位事件因此都具有等于 Haar 测度的编号密度。[逐字符的实际零点等分布证明](ch39-actual-zero-native-gauge-threshold-resonance-density.md#haar-面积就是实际编号密度)

全谱筛选将相位环面和闭能窗划为有限块。质量在有界的相位坐标图上由有限二次式取平方根给出，阈权是对数与有限分段线性运算。命中条件含有限个布尔比较和对 $t\in[t_l,t_h]$ 的存在量词，在实指数域 $\mathbb R_{\exp}$ 中可定义。由 o-minimal 单元分解，平面可定义集的边界维数至多 1，故 Haar 测度为零。相位坐标图接缝及本模型的质量零点同样可按定义纳入。于是完整近交汇集的编号密度存在，物理正性条件与剔除低质量层的口径都适用。[Wilkie 的实指数域 o-minimal 定理](https://doi.org/10.1090/S0894-0347-96-00216-6)

精确交汇需要单独排除正面积。略去共同平移，在相位与能标的某一阈值分块上，令 $(s_{12},s_{23})$ 为两差的总 $b$ 系数。对尖阈值段消去 $t$ 后，精确交汇要求
$$
s_{23}(2\pi D_{12}^0)-s_{12}(2\pi D_{23}^0)
+ \sum_\alpha
 (s_{23}\Delta b_{12,\alpha}-s_{12}\Delta b_{23,\alpha})
 \log(m_\alpha/\mu_0)=0 .
$$
这里求和只含具有实际质量截距的已开启层。在固定边界处已活跃的层仍计入斜率，其截距为零。阈值恰在能标处时，两种相邻公式都给同一读数。这项必要条件把有能标自由度的交集投影到二维相位域。

$Q/D$ 原短线共用一个开启位，加上原 $U,L,E$ 和五种新增表示的双层开启位，总计 $2^9$ 个斜率组合。复算以精确有理数验证所有 $s_{23}D_{12}^0/(4\pi)-s_{12}D_{23}^0/(4\pi)$ 非零。其绝对值最小者大于 $0.05818$，也排除了两斜率同时为零。若上式在某个开相位片恒等成立，把所有 $m_\alpha^2/M^2$ 写为相位坐标上的有理多项式 $P_\alpha$。对恒等式求导并将有理系数同乘公分母，得 $\sum_\alpha n_\alpha\,\nabla P_\alpha/P_\alpha=0$，其中 $n_\alpha$ 为整数。因此 $\prod_\alpha P_\alpha^{n_\alpha}$ 为常数，且每个不可约因子的净指数为零。

原短线的二次式秩二，只有一个实零点，因此在实多项式环不可约。新增 $k\ne0$ 同理。唯一秩一项是新增 $L$，它的一次因子只能来自自身，因此其合并后指数必为零。对于两个秩二二次式，比较它们在 $(1,1)$ 与 $(1,-1)$ 基中的混合项。原短线的混合项为零。新增层的混合项非零，因为 $\eta$ 在两方向的变化分别为 $178986$ 和 $1632532$，且 $d$ 在第一方向的变化为零。成比例项只能来自同一类短线。同一类各项在 $(1,1)$ 方向有相同的首项系数，比例必为 1。因此相同多项式的指数分别相消，每组的 $\log(m_\alpha/\mu_0)$ 也随之相消。这与边界项非零矛盾。

每个分片上的消元函数因此是非恒零的实解析函数。其零集面积为零。有限多片和格点选择边界的并面积仍为零，结合可定义性可应用实际零点等分布。这证明精确交汇的计重编号密度为零。首枚精确交汇是其中的已知见证。

## 区间复算

在本目录运行以下命令。Python 程序复用只读的双钟与 Hardy 符号证书，校验冻结设计及谱源的 SHA-256，只隔离首枚零点。它用精确分数检查整映射、共振条交集和斜率组合，用单线程 192 位 Arb 核对严格不等式、下界以及完整上界。程序输出的整数端点向外取整。[复算程序](ch39-first-zero-winding-population-density.py) · [扩展模型的独立复算 b4268aef](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py)

~~~sh
python3 -B ch39-first-zero-winding-population-density.py
~~~

实跑使用 python-flint 0.9.0 与 FLINT 3.6.0，退出码 0。下表前两项为条件上界的区间。后四项的整数端点都以 $10^{28}$ 为分母，所给界取相应的外端点。

| 量 | Arb 包围或整数端点 |
| --- | --- |
| 新增竞争层 $P_a$ | $[0.012195768088,\ 0.012195768089]$ |
| 单个原短线 $P_o(r)$ | $[0.000021540569,\ 0.000021540570]$ |
| 两条新增 $L$ 的相位带 $B$ | $[1316801608944436,\ 1316801608944437]$ |
| 原 $L$ 可增加的面积上界，几何和部分 | $[575050009440,\ 575050009441]$ |
| 有利区域面积下界 | $[1300628743274961,\ 1300628743274962]$ |
| 完整命中集面积上界 | $[1471311425463558,\ 1471311425463559]$ |

这些界控制固定模型和固定窗的总体极限。可观测的有限编号频率还需要定量差异界或经过认证的零点计数。绕数与 $M$ 仍来自首枚标定。原 §33.9 的规范与希格斯阈值闭合、格点外尔谱和三代截断、汤川及重子选择定则、洛伦兹引力与绝对尺度四问均开放。[原书 §33.9](https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)
