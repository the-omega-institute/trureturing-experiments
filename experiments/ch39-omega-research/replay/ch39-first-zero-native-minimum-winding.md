# 原生超荷标记下首枚实际零点的最小与次小绕数

固定第一枚正非平凡黎曼零点、原五步环面的周期自旋、$1\,\mathrm{TeV}$ 三支耦合中心值与共同质量标尺 $M_{\rm KK}\in[10^{16},3\cdot10^{16}]\,\mathrm{GeV}$。沿用公开留出的原生超荷与同平坦部分的两条新增味线。令 $w_{\rm cost}=\max(|a|,|b|)$。在全部非零整数标记中，使完整一圈有限固有时谱有正逆耦合交点的最小成本为 **905759**，次小为 **963390**。两者各只有一个同时变号类。若还要求尖阈值有交点，允许两种处方各自选同一区间内的标尺，最小与次小成本相同。

| 成本 | 字典序正代表 $(a,b)$ | 相位距离 | 尖阈值 $M_{\rm KK}$（GeV，近似） | 固有时 $M_{\rm KK}$（GeV，近似） |
| ---: | --- | ---: | ---: | ---: |
| 905759 | $(905759,-726773)$ | $5.16251166498709\cdot10^{-13}$ | $1.93610730854315\cdot10^{16}$ | $1.45073682542981\cdot10^{16}$ |
| 963390 | $(698486,963390)$ | $3.92815871682876\cdot10^{-13}$ | $2.54449407102623\cdot10^{16}$ | $1.90660467766283\cdot10^{16}$ |

对表中每个标记及其反号，固有时在允许的标尺区间和全部 $\mu>0$ 上恰有一组 $(M_{\rm KK},\mu)$。两种处方的交汇能量均约 $5.00178632189316\cdot10^{13}\,\mathrm{GeV}$。公开留出采用尖阈值和固定标尺，检验第 2–257 枚零点的预注册闭窗。本证明研究首枚零点，标尺按处方选定。[固定留出设计](https://github.com/the-omega-institute/trureturing-experiments/blob/329c56380159f188c324930c5fd6e1e2b2c92264/experiments/ch39-omega-research/replay/ch39-first-zero-winding-holdout-design.md) · [固定留出结果](https://github.com/the-omega-institute/trureturing-experiments/blob/27910297215c74dc243528c5c6d6a79da0f8caeb/experiments/ch39-omega-research/replay/ch39-first-zero-winding-holdout-score.md)

## 原生标记的磁谱与全相位下界

令 $x,y$ 为以周计的双钟，$\delta=x-y$，$\eta=ax+by-k\in[-1/2,1/2]$，其中 $k$ 是最近整数。令 $r=|\eta|$。在 $E_3,E_4$ 零格上超荷读 $\chi=\delta(1,-1)$。两条新增味线的曲率分别为 $+u,-u$，都接同一个平坦角色 $f=3\delta(1,-1)+\eta(1,1)$。原满秩线 $w$ 的平坦角色减去 $2f$，故行列式联络平凡。满秩曲率把空间平移映成任意平坦角色，平移保持度量和周期自旋，故补偿前后的手征块分别等谱。两条新增线换曲率号只交换横向自旋极化。秩五原模型给出曲率、磁退化度和 Dynkin 迹。固定留出的原生标记决定以下角，而本地旧证书用外加 $\chi=(1,-1)/6$ 和相反的平坦角色，其整数搜索可直接复用。[秩五模型](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [固定留出谱代码](https://github.com/the-omega-institute/trureturing-experiments/blob/27910297215c74dc243528c5c6d6a79da0f8caeb/experiments/ch39-omega-research/replay/ch39-first-zero-winding-holdout-score.py) · [平坦补偿与磁边界推导](ch39-first-zero-traceless-flat-completion.md)

按 $(Q,U,D,L,E)$ 取整数超荷 $q=(1,-4,2,-3,6)$ 与味符号 $\epsilon=(+1,-1,-1,+1,-1)$。原短线角为 $(\epsilon x+q\delta,\epsilon y-q\delta)$，原长线角为 $\epsilon(x,y+1/2)$。原长线的半周来自磁接边，其正谱跨表示相同。两条新增线逐表示的角相同，都为

$$
c=((3\epsilon+q)\delta+\epsilon\eta,-(3\epsilon+q)\delta+\epsilon\eta).
$$

因此改变 $\eta$ 的号对应 $c(-\eta)=-\operatorname{swap}(c(\eta))$，平方谱不变。写 $\lambda=m^2/M_{\rm KK}^2$。一个秩二线的磁基态有 $\lambda=G[n+c]$，$n\in\mathbb Z^2$。短线 $G_u[p]=5(p_1+p_2)^2/6+(p_1-p_2)^2/2\succeq I$，长线 $G_v[p]=2(p_1-p_2/2)^2+p_2^2/6\succeq I/8$。磁激发的步长至少 $\beta=\sqrt3/\pi>1/2$。正谱每层按一个内手征块计，以得到四维 Dirac 重数。满秩线的三个手征零模已在低能基线中。可选中性权的规范迹为零。[磁步长与归一化](ch39-global-finite-energy-dirac-threshold-window.md#精确热谱和投影)

复算直接用首零点的相位区间验证原短线逐坐标居中后的平方欧氏长度 $>0.03$，故其所有 $\lambda>0.03$。原长线的居中格点有 $G_v[p]>0.03$，其余格点有 $G_v[p]\ge1/32>0.03$。新增线取两坐标之差可得

$$
\lambda\ge\frac12\|2(3\epsilon+q)\delta\|^2 ,
$$

其中 $\|\cdot\|$ 表示到整数的距离。对 $U,D,E$，三个下界分别约为 $0.03037861,0.03137549,0.03087504$，均严格大于 $0.03$。对 $Q$，下界为 $2.0116579044\ldots\cdot10^{-6}>2\cdot10^{-6}$，故 $m_Q>1.4\cdot10^{13}\,\mathrm{GeV}$。每条新增线上至多一个 $Q$ 格点的 $\lambda$ 可低于 $0.03$，因为除逐坐标居中的格点以外，总有一个坐标绝对值至少 $1/2$。若 $r\le1/8$，每个新增 $Q$ 的坐标距整数至少 $\|4\delta\|-1/8$，其平方严格大于 $0.03$。每条新增 $L$ 的中心格点有 $m=M_{\rm KK}\sqrt{10/3}\,r$，其余 $\lambda\ge1/4$。若 $r\ge1/8$，新增 $L$ 的全部动量格点均有 $\lambda\ge2(1/8)^2>0.03$。

## 有限固有时的所有正能量

置 $\mu_0=1000\,\mathrm{GeV}$，$t=\log(\mu/\mu_0)$，$A_i(0)=4\pi/g_i^2$，$g=(0.467453,0.63811,1.0583)$，$b=(41/10,-19/6,-7)$。单个质量 $m$ 的 Dirac 表示以 $-2T_i W/(3\pi)$ 改变 $A_i=\alpha_i^{-1}$，其中 $T_i$ 是群指标且

$$
W(m,t)=\tfrac12\int_{\mu^{-2}}^{\mu_0^{-2}} e^{-sm^2}\frac{ds}{s}.
$$

记 $D_{ij}=A_i-A_j$，$b_{ij}=b_i-b_j$，并取 $J=b_{23}D_{12}-b_{12}D_{23}$、$F=D_{23}+(5/44)J$。变换可逆。将 $T_i$ 投影到 $J,F$ 前保留共同系数 $-2W/(3\pi)$，投影权重分别为

$$
(-9,67/10,22/5,-22/5,23/10),\qquad
(-23/44,23/88,0,0,23/88).
$$

两组都和为零，故原长线和满秩线的共同谱从两方程中消去。两份新增中心 $L$ 对 $J$ 合计贡献 $2CW$，$C=44/(15\pi)$，对 $F$ 逐一抵消。写 $W_*=-J_0/C$、$t_*=(2\pi D_{23}(0)-2W_*/3)/b_{23}$，则 $F$ 基线为 $-s_*(t-t_*)$，其中 $s_*=b_{23}/(2\pi)$。有 $J_0\approx-40.58190$，$W_*\approx43.46311$，$t_*\approx24.63564604$。[1 TeV 输入及减除基准](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-spacelike-vacuum-polarization-dirac-thresholds.md) · [原固有时阈值函数](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py)

对所有固定 $M_{\rm KK}$ 与 $\eta$，$F$ 严格递减。证明用 $\tau=sM_{\rm KK}^2$ 和 $A=(M_{\rm KK}/\mu)^2$。短线单手征热迹为 $K_c(A)=\coth(\beta A/2)\sum_n e^{-A G_u[n+c]}$，逐项微分给

$$
F'(t)=-s_*\left[1-\frac1{11}\sum_{u,+u,-u}
             (2K_Q(A)-K_U(A)-K_E(A))\right].
$$

任意有限能量闭区间上，热迹及相应积分有绝对收敛包络，故可在积分端点逐项微分。对 $A\ge3$，用 $G_u\succeq I$，再用平移的一维高斯和在零平移取最大值。丢弃负项并用 $n^2\ge1+3(n-1)$，三线之和至多

$$
6\coth(3\beta/2)\left(1+\frac{2e^{-3}}{1-e^{-9}}\right)^2<10.69 .
$$

对 $A\le3$，Poisson 求和后每线零频抵消，其余角色组合的模至多 4。$G_u^{-1}[k]=(4/5)(k_2-k_1/4)^2+3k_1^2/4$，交换两坐标可知 $G_u^{-1}[k]\ge(3/4)\|k\|_\infty^2$。对于 $p\ge3\pi^2/4$，$A^{-1}\coth(\beta A/2)e^{-p/A}$ 的对数导数至少 $p/A^2-2/A>0$。以 $A=3$ 控制每项，在 $\|k\|_\infty=n$ 层计 $8n$ 个频率。令 $\rho=e^{-\pi^2/4}$，所得上界为

$$
12\,\frac{\pi\sqrt{3/5}}{3}\coth(3\beta/2)
      \frac{8\rho}{(1-\rho^3)^2}<9.74 .
$$

两界均小于 $11$，所以包括 $t<0$ 在内的全部有限 $t$ 上都有 $F'<0$。因 $F(0)=s_*t_*>0$，$0<\mu\le\mu_0$ 没有共同零点。

对任一 $\lambda>0.03$ 的重谱子集，每个表示在 $\tau=1$ 的总单手征迹小于 $3000$。具体地，四条秩二线的倒 Gram 均 $\succeq I/8$，角取居中提升，以 $|n+c|\ge |n|/2$ 的逐坐标界和高斯积分，动量迹最多 $(1+\sqrt{32\pi})^2<144$，磁重数因子小于 $1+2/(e^{1/2}-1)<5$。满秩线的三重轨道、至多四个自旋态和两组步长大于 $1/2$ 的磁振子给出 $12/(1-e^{-1/2})^2<80$。故每个表示的重谱在 $\tau\ge1$ 迹小于 $3000e^{-0.03(\tau-1)}$。每支群指标和为 2。对 $t\ge0$ 和 $A\ge A_0\ge1$，重谱对各逆耦合的改变量 $H_i$ 满足

$$
|H_i| \le h(A_0) = \frac{2\cdot3000}{3\pi\,0.03 A_0}e^{-0.03(A_0-1)}.
$$

这里积分上端可延至无穷以取上界。若 $v=\log M_{\rm KK}$，则 $|\partial_t H_i|$ 和 $|\partial_v H_i|$ 均至多 $0.03 A_0 h(A_0)$。前者直接取积分下端。后者来自两端的指数差，且 $t\ge0$ 时其绝对值受下端指数控制。计算 $J,F$ 的误差和导数时，取相应逆耦合投影系数的绝对值之和。

在 $t=t_*+2$ 时，$A>700$，$h(700)<2.37\cdot10^{-8}$。把两份新增中心 $Q$ 用最低质量 $1.4\cdot10^{13}\,\mathrm{GeV}$ 代入，向上界定它们合计给 $F$ 的增量，得到 $<0.85$，实际计算的上界约 $0.66232515$。所有其余能改变 $F$ 的谱由重谱包络控制。基线 $-2s_*<-1.2$，故 $F(t_*+2)<0$。由严格递减性，所有可能的共同零点满足 $0<t<t_*+2$。

在该整段上，若 $r\ge1/8$，所有 $L$ 已有重谱界。两份中心 $Q$ 给 $J$ 的正改变量最多 $13$，因为 $W$ 随 $\mu$ 增加且随质量减小。其余贡献用 $h(700)$，故 $J<0$。若 $r\le1/8$，所有 $Q$ 同样进入重谱包络，此时可把 $F$ 的负端缩到 $t_*+0.01$，因为那里 $A>39000$。$F$ 在 $t_*\pm0.01$ 异号，故其唯一零点位于两端之间，且由 $h(39000)<10^{-500}$ 得

$$
|t-t_*|<10^{-490}\quad(F=0,\ r\le1/8).
$$

在这个时段，若 $r\ge8\cdot10^{-13}$，以 $10^{16}\sqrt{10/3}\cdot8\cdot10^{-13}\,\mathrm{GeV}$ 为两份 $L$ 的质量下界并取 $t=t_*+0.01$，计算得含重谱误差的 $J$ 上界小于 $-0.10$。因此只有 $r<8\cdot10^{-13}$ 可能交汇。$r=0$ 亦无解。在仅累加正质量塔的定义下，两额外零质量层从阈值和中去除，$F=0$ 时 $J<0$。若按质量趋零的连续延拓将两层作为额外无质量 Dirac 双重态计入，则 $W(0,t)=t$，$F=0$ 时 $J>0$。

## 必要性、充分性与唯一性

对 $0<r<8\cdot10^{-13}$，在 $F=0$ 时，区间复算对 $t$ 误差和所有重谱误差取最坏端点。$J$ 在下列质量区间的下端严格为正，上端严格为负。随 $m$ 单调的轻谱项加一致重谱界，保证每个交点的每份 $L$ 质量严格夹在两端之间，单位为 GeV。

$$
m_-=13673.79466389255526535858200250,\qquad
m_+=13673.79466389255526535858200252 .
$$

代入 $m=M_{\rm KK}\sqrt{10/3}\,r$，得到固有时必要带 $I_{\rm out}$，以及使两个标尺端面的 $L$ 质量严格夹住 $[m_-,m_+]$ 的充分带 $I_{\rm pt}$。

$$
I_{\rm out}=[2.49648,7.48945]\cdot10^{-13},\qquad
I_{\rm pt}=[2.49649,7.48944]\cdot10^{-13}.
$$

对每个 $r\in I_{\rm out}$，$F=0$ 在整段 $M_{\rm KK}$ 上定义连续可微的 $t_F(v)$，并满足上述 $t$ 误差。令 $P(v)=J(t_F(v),e^v)$。用重谱导数界，$|t_F'|\le d_F/(s_*-d_F)$，其中 $d_F$ 为 $F$ 重谱的导数上界。在整段标尺上有 $4000<m<42000$ GeV，因而 $e^{-m^2/\mu_0^2}<0.01$、$e^{-m^2/\mu^2}>0.99$。轻谱的 $\partial_v W=e^{-m^2/\mu_0^2}-e^{-m^2/\mu^2}<-0.98$，且 $0\le\partial_t W\le1$。加上由 $h(39000)$ 得到的重谱导数，区间运算给出 $P'(v)<-1$。因此全正能量下有固有时交点，当且仅当 $r\in I_{\rm out}$ 且

$$
P(\log 10^{16})\ge0\ge P(\log(3\cdot10^{16})).
$$

满足此条件时，交点在标尺和能量上都唯一，包含标尺端点可能取等号的情形。在 $I_{\rm pt}$ 上，两个符号由质量夹逼严格保证。在交点处，$A_3=A_3(0)+7t/(2\pi)+H_3\in(38.66617,38.66619)$，因为 $L$ 无色，所以共同逆耦合为正。由 $|t-t_*|<10^{-490}$ 得全部此类交点都落在原预注册的 $[4.9,5.1]\cdot10^{13}\,\mathrm{GeV}$ 闭窗内。

对尖阈值，取 $\mu_*=\mu_0e^{t_*}$ 和两份相同轻质量 $m_{\rm sh}=\mu_*e^{-W_*/2}\approx18248.61223636\,\mathrm{GeV}$。只要 $m_{\rm sh}/(\sqrt{10/3}\,r)$ 在允许的标尺内，并且 $r\in I_{\rm pt}$，其余带荷谱的 $\lambda>0.03$，在 $\mu_*$ 全部关闭。把 $W_{\rm sh}=[\log(\mu_*/m_{\rm sh})]_+$ 代入即有严格交点。在 $I_{\rm both}=[3.33173,7.48944]\cdot10^{-13}\subset I_{\rm pt}$ 上，此标尺条件由复算严格验证。最优性的必要性仅用固有时全域外包，所以额外的尖阈值解无法降低两种处方共同要求下的最小成本。

## 整数枚举与复算

首零点由 Arb 验证 $N(14)=0$、$N(15)=1$ 及 $\rho_1=1/2+i\gamma_1$ 落在该高度区间。$N$ 按重数计全临界带正非平凡零点。采用公开双钟的实提升 $x,y=\gamma_1(\theta_{724}-\theta_{244},\theta_{804}-\theta_{244})/(2\pi)$，其中 $\theta_d=\arccos(1-d/1734)$。把 $y$ 减 1 会改变整数标签 $k$，余量保持相同。256 位 Arb 对两个实提升复验原算术证书的 $2^{-192}$ 网格区间。[原弦角和双钟](ch39-actual-zero-native-gauge-threshold-resonance-density.md#相对一圈读数) · [Arb 计数接口](https://python-flint.readthedocs.io/en/latest/arb.html#flint.arb.zeta_nzeros)

脚本封装旧本地证书的整格数据，直接验证整变换的行列式为 1，并以有理算术给出有限枚举。沿用 $Q=2^{168}$、$S=2^{106}$、$X=\operatorname{round}(Qx)$、$Y=\operatorname{round}(Qy)$。原格的三行依次是 $(S,0,X),(0,S,Y),(0,0,-Q)$，以旧证书的单模变换得到行基 $B$。若标记成本至多 $w_{\rm cost}$ 且 $|ax+by-k|\le R=7.5\cdot10^{-13}$，则原格向量 $v_0=(Sa,Sb,aX+bY-kQ)$ 满足逐坐标界 $|v_{0,i}|\le d_i$，$d=(Sw_{\rm cost},Sw_{\rm cost},QR+w_{\rm cost})$。第三项中的 $w_{\rm cost}$ 是两次舍入的总误差上界。缩减基系数 $c=v_0 B^{-1}$ 为整数，每个分量至多 $\lfloor\sum_i d_i |(B^{-1})_{ij}|\rfloor$。两个成本上限 $905759,963390$ 都得到分量界 $(3,1,0)$，各逐一检查 21 个系数向量，以原盒和实相位区间复筛。$I_{\rm out}$ 完全包含于 $[0,R]$。

| 缩减基系数 $c$ | $(a,b,k)$ | 成本 | $r$（近似） | 严格判定 |
| --- | --- | ---: | ---: | --- |
| $(1,0,0)$ | $(349243,481695,830681)$ | 481695 | $1.96407935841438\cdot10^{-13}$ | 低于 $I_{\rm out}$，相隔 $>5.32\cdot10^{-14}$ |
| $(2,-1,0)$ | $(905759,-726773,74906)$ | 905759 | $5.16251166498709\cdot10^{-13}$ | 在 $I_{\rm both}$，离两端均 $>1.83\cdot10^{-13}$ |
| $(2,0,0)$ | $(698486,963390,1661362)$ | 963390 | $3.92815871682876\cdot10^{-13}$ | 在 $I_{\rm both}$，离两端均 $>5.96\cdot10^{-14}$ |

成本截到 $905759$ 的盒只有前两行，扩到 $963390$ 只增加第三行。每行 $k$ 都经实提升区间验证为唯一最近整数。字典序正代表排除了零标记，且每个同时变号类恰计一次。因此第一行排除、其余两行各自严格交汇，即给最小值与次小值。复算脚本直接列出二进有理相位端点、整基变换与筛选规则，并核对缩减基的整可逆性。

在本目录用 python-flint 0.9.0 复算，保持断言启用。运行已验证退出码 0，两个盒分别返回 2、3 个候选，固有时两份 $L$ 的质量区间与上表标尺均由严格包围导出。[区间与有理格复算程序](ch39-first-zero-native-minimum-winding.py)

~~~sh
python3 -B ch39-first-zero-native-minimum-winding.py
~~~

结论依赖固定原生路由、指定一圈匹配和可选标尺。原 §33.9 要求从同一主联络无事后拟合地导出的规范及电弱标度、相互作用手征三代、统一味与质子算符、洛伦兹引力及暗能量四问仍开放。[原 §33.9](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [四问账本](https://github.com/the-omega-institute/trureturing-books/blob/main/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md)
