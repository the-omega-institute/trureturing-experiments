# 从同一条短磁线拉回平坦扭转并得到三代模型的一圈交点

在有标记的五步四环面上，用原短磁线的联络给新增对偶线提供扭转。交换短零平面的两个基向量，在原共振中心产生所需的六阶相位，整个钟角族的扭转由同一联络给出。下面的开盒占实际正零点计重编号的自然密度 $10^{-26}$。在盒内每个高度，周期自旋下的尖阈值与有限固有时处方各有一个局部交点，三支逆耦合在 $5.0017863\times10^{13}\,\mathrm{GeV}$ 附近相等。两个交点分别使用按各自匹配条件求出的共同质量标尺。七个带荷权的三重连续手征核对全部 16 种自旋成立。计算沿用未破缺标准模型的四维有效边界，希格斯的内空间动力学需要单独闭合。 [原秩五实验及复算](ch39-three-chiral-vectorlike-resonance-extension.md) · [指定提交 b4268aef](https://github.com/the-omega-institute/trureturing-experiments/commit/b4268aef0620204f39eb346a5c4f4520d944cd6e) · [指定提交 c93ba23](https://github.com/the-omega-institute/trureturing-experiments/commit/c93ba23686a3890d7ccfe5c81ff18b636f90c038)

## 整格拉回与等变性

令 $T=\mathbb R^4/\mathbb Z^4$，五步为 $d_i=E_i$（$i\le4$）及 $d_5=-\sum_{i=1}^4E_i$。采用 $G_0=I_4-\mathbf1\mathbf1^{\mathsf T}/5$ 与取向 $e^{1234}$。原三线的磁通为 $u=e^{12}$、$v=\sqrt5\,\star_{G_0}u$、$w=-u-v$。记 $z=(x,y)^{\mathsf T}$，角度以周为单位。原平坦项为
$$
 \eta_u=xe^3+ye^4,\qquad
 \eta_v=x(e^1-3e^3)+ye^3,\qquad
 \eta_w=-\eta_u-\eta_v.
$$
短通量的零平面 $N_u=\ker u=\langle E_3,E_4\rangle_{\mathbb R}$ 的周期格是饱和子格。沿该平面的任意整周期 $n$，短线的磁性相位为零，原短线的和乐是 $\exp(2\pi i\eta_u(n))$。 [原钟、磁势换框及饱和零格](ch39-real-zero-clock-flat-twists-three-chiral-modes.md#磁零平面与手征计数)

取基点为原点的线性环面自映射
$$
 A_0(r_1,r_2,r_3,r_4)=(0,0,r_4,r_3).
$$
它是整矩阵，像在 $N_u$，故 $A_0^*u=0$。拉回原短线的带联络丛 $A_0^*L_u$ 沿任意整周期 $n$ 读出原短线在 $A_0n$ 上的和乐。由此
$$
 \kappa(z)=y e^3+x e^4.
$$
更换 $x,y$ 的提升只增加整字符。取 $M=L_u\otimes A_0^*L_u$，并添入 $M\oplus M^*$。两条新线的平坦项分别为 $\pm(\eta_u+\kappa)$，曲率为 $\pm u$，带联络行列式平凡，且 $c_2$ 仍取原值。在 $p=(1/3,1/6)$ 处，$\kappa(p)=(1/6)e^3+(1/3)e^4$ 的阶恰为六。对任意正高度，双钟至少有一个无理坐标，交换拉回的角色因而具有无限阶。这里选定的是整格映射，公式中没有常数 Wilson 项。 [原秩五的拓扑条件](ch39-three-chiral-vectorlike-resonance-extension.md#线共轭和原三代)

主动换标记 $R$ 时，联络拉回为 $R^*L_u$，映射搬成 $R^{-1}A_0R$。二者按函子律给出原平坦线的拉回。只读无标记保向通量时，代表元有稳定子 $\langle(1\,2\,5)\rangle$，在 $N_u$ 上恒等。整映射 $A$ 的像在 $N_u$ 时，与该稳定子对易当且仅当
$$
 A E_1=A E_2=A d_5=a,\qquad 3a=-A(E_3+E_4).
$$
原交换 $S(E_3)=E_4,\ S(E_4)=E_3$ 迫使 $3a=-(E_3+E_4)$，没有整解。这个障碍针对 $A_0$ 的绝对周期角色。即使允许与固定有限中心角色相差，若要求在整个连通钟角环面上相等，差角色连续且在原点为单位，所以只能恒等。甚至只要求在 $p$ 处匹配两个短周期并让 $E_1,E_2$ 上的角色为零，也有障碍。写两个短周期按六分之一周计的分子为 $1,2\bmod 6$，三个等读数的周期 $d_1,d_2,d_5$ 的分子就必须满足 $3k+1+2=0\bmod 6$，即 $k$ 为奇数。 [稳定子、整格及最小迹前提](ch39-minimum-integral-null-pullback-hypercharge.md#二十个背景与长零平面)

若读数只保留短周期角色的差，可取 $S+r\mathbf1\mathbf1^{\mathsf T}$ 作为短平面上的矩阵，其中 $r\equiv 1\bmod3$，并用上式确定 $a$。这族矩阵保留交换在反对角线上的特征值 $-1$，因此不满足原超荷最小迹构造的半正定条件。取 $r=-2$ 得到有明确作用于全格的等变见证
$$
 A_{\mathrm{eq}}=\begin{pmatrix}
 0&0&0&0\\0&0&0&0\\1&1&-2&-1\\1&1&-1&-2
 \end{pmatrix},\qquad
 \kappa_{\mathrm{eq}}-\kappa=(x+y)(e^1+e^2-2e^3-2e^4).
$$
商去短角色的公共 $U(1)$ 后得到同一读数。两坐标共有的相位一般连续变化。在 $p$ 处，短周期上的差为整周，$E_1,E_2$ 上的差各为半周。后二者作用于新增二线块为 $-I_2$，在该点可视作这块的 $\mathrm{SU}(2)$ 中心，基本表示能读出这两个 Wilson 相位。它们在完整味 $\mathrm{SU}(5)$ 中作用为 $\operatorname{diag}(1,1,1,-1,-1)$。下面的等谱性给出一个比读数取商更直接的理由，使等变映射也能重用交点证书。等变的是短线拉回规则。原长线钟角在只有通量和两个不随置换变换的外部钟角时仍违反稳定子条件。 [原长线的稳定子固定角色](ch39-real-zero-clock-flat-twists-three-chiral-modes.md#五步标记和-a_5)

## 全部和乐、手征计数与希格斯

保留原超荷平坦字符 $\chi=(x-y)(e^3-e^4)$，通过 $h\mapsto\operatorname{diag}(h^{-2}I_3,h^3I_2)$ 接入 $S(U(3)\times U(2))$。写 $q=6Y$、$\epsilon=\pm1$ 为味基本或对偶，$s\in(\tfrac12\mathbb Z/\mathbb Z)^4$ 为自旋角色。三条原线的平坦修饰为 $\epsilon\eta_j+q\chi+s$，其中 $j=u,v,w$。新增两线为 $\pm\epsilon(\eta_u+\kappa)+q\chi+s$ 或用 $\kappa_{\mathrm{eq}}$ 代替。完整的整周期和乐还含磁性项。对通量 $f$ 的原上三角势，起点 $b$ 的 $n$ 周期加上 $f(b,n)+\sum_{i<j}f_{ij}n_i n_j/2$ 周。这里 $f$ 已含线和味符号。长线零格基为 $(E_1-E_2,3E_1+E_3+E_4)$，其合成角是 $\epsilon(x,1/2+y)+(s_1-s_2,3s_1+s_3+s_4)$，$\chi$ 在这两周期上均为零。 [超荷商群、权及谱](ch39-hypercharge-from-native-short-flavor-line.md#商群表示与实际三重核) · [上三角规范的周期公式](ch39-native-three-mode-magnetic-translation-yukawa.md#1-有符号通量与两个平移群)

在短平面写 $D=x-y,\ B=x+y,\ j=(1,1)^{\mathsf T},\ k=(1,-1)^{\mathsf T}$。去掉自旋项 $(s_3,s_4)$ 后，三条短线上的角分别为
$$
 a_0=\epsilon z+qDk,\qquad a_\pm=\pm\epsilon Bj+qDk.
$$
等变映射把 $a_\pm$ 变为 $-S a_\pm$，其中 $S$ 交换坐标。短周期倒格 $G_u=\frac13\begin{psmallmatrix}4&1\\1&4\end{psmallmatrix}$ 与 Fourier 格对 $-S$ 不变，磁激发也相同。两种映射在周期自旋时的全部短线 Dirac 质量谱相同。在一般自旋下变换配对时交换 $s_3,s_4$。下表各项已按模一约化，以 $1/6$ 周为单位，取 $p$ 和周期自旋。它也适用于等变映射。

| 表示 | $(q,\epsilon)$ | 原 $u$ | 新 $+u$ | 新 $-u$ |
| --- | --- | --- | --- | --- |
| $Q$ | $(1,+1)$ | $(3,0)$ | $(4,2)$ | $(4,2)$ |
| $u^c$ | $(-4,-1)$ | $(0,3)$ | $(5,1)$ | $(5,1)$ |
| $d^c$ | $(2,-1)$ | $(0,3)$ | $(5,1)$ | $(5,1)$ |
| $L$ | $(-3,+1)$ | $(5,4)$ | $(0,0)$ | $(0,0)$ |
| $e^c$ | $(6,-1)$ | $(4,5)$ | $(3,3)$ | $(3,3)$ |
| 可选 $N^c$ | $(0,-1)$ | $(4,5)$ | $(3,3)$ | $(3,3)$ |

$a_0$ 的线性矩阵行列式为 $1+2\epsilon q$。$a_\pm$ 的对角与反对角特征值分别是 $\pm2\epsilon$ 和 $2q$。所以对任意 $q\ne0$，三个短格上若出现零动量，则整周条件连同半整自旋角经有理逆矩阵给出有理 $x,y$。长格的同一条件也直接给出有理 $x,y$。这与每个正高度的双钟无理性矛盾。满秩线 $w$ 和其对偶各有指标 $3$，两平面磁场同号，负内手征块有隙 $D_{\rm Dirac}^2\ge4\pi\sqrt3$。所以每个带荷权的核恰为 $(3,0)$，$Q,L$ 各两个弱权，色只提供同谱重数。这是连续内算子的结论。 [两频的无理性与同号磁场配方](ch39-real-zero-clock-flat-twists-three-chiral-modes.md#原始频率与全局扭转)

若同式加入 $N^c$，新增短线的和乐只读 $B$，其周角矩阵降秩。该两线产生零动量的精确条件是 $s_3=s_4$ 且 $B\equiv s_3\bmod1$。在下文盒内 $1/2<B<1$，所以 $N^c$ 也有 $(3,0)$。此论证把全部 16 种自旋的中性结论限制在此盒。$N^c$ 的规范迹为零，接入中性汤川与 Majorana 块后须另算物理混合谱。未破缺背景的核计数是这些耦合之前的读数。

若让味单态 Higgs $H$ 最小耦合到同一个超荷联络，它的内线为 $\mathcal H^3$，平坦相位为 $3D(e^3-e^4)$，在 $p$ 处两个短周期的和乐均为 $-1$。取周期平移边界和同一归一化质量单位，$G_0^{-1}=I_4+\mathbf1\mathbf1^{\mathsf T}$ 给 Higgs 最低内动能平方
$$
 \lambda_{\min}(H)=2\operatorname{dist}(3D,\mathbb Z)^2>0.49
$$
于下文盒内。下界由后两坐标到最近整数的距离得到，取相反的最近整数且前两动量为零即取等。最小耦合的平行 Higgs 零模在该盒不存在。局域 $Qu^cH,\ Qd^c\widetilde H,\ Le^c\widetilde H,\ LN^cH$ 的平坦相位按 $q$ 守恒相消，其中 $\widetilde H$ 是带反号超荷的共轭双重态，味表示也有基本与对偶的配对。这保证乘积丛的规范荷相容，投影后的汤川奇异值、轻 Higgs 的来源和耦合系统的真空仍需计算。本文的一圈处方把一个四维 SM Higgs 计入低能 $b$，并采用规范零模在内部味模上恒等作用的读法。重谱尾界适用于下述费米塔，额外标量塔或变更后的 SM 边界须重新匹配。 [固定的 1 TeV 边界与场表](ch39-global-finite-energy-dirac-threshold-window.md) · [磁平移对汤川矩阵的约束](ch39-native-three-mode-magnetic-translation-yukawa.md#4-单个希格斯字符的汤川质量平方)

## 正面积盒与完整阈值

取开盒
$$
 \Omega=\{(x,y)=p+(\delta_x,\delta_y):\ 2/10^{13}<\delta_x,\delta_y<3/10^{13}\}.
$$
以下估计也适用于闭包，且固定周期自旋。记 $M_{\rm KK}$ 为公共质量单位，$\lambda$ 为 $D_{\rm Dirac}^2/(4\pi^2)$ 的谱值。两条新增 $L$ 在 $p$ 各有一个磁基态动量共振。偏离 $p$ 后两条最轻质量均为 $m=M_{\rm KK}r(z)$，其中
$$
 r(z)^2=\frac{10}{3}(\delta_x+\delta_y)^2+
             18(\delta_x-\delta_y)^2,\qquad
 7.3\times10^{-13}<r(z)<1.12\times10^{-12}.
$$
二次型来自 $a_\pm-a_\pm(p)=\pm(\delta_x+\delta_y)j-3(\delta_x-\delta_y)k$。用较小对角和得下界，用凸二次型在盒四角的最大值取上界。每条短线沿正交磁平面的次数绝对值为一，磁基态在两侧内手征各出现一次，配成一个四维 Dirac 双重态。原短线及其余新短线表示至少一角离整数 $>1/10$，$G_u\succeq I_2$。两轻分支的次格层也满足这个距离下界。长线两格角分别离整数 $>1/4$，其倒格 $\begin{psmallmatrix}2&3\\3&6\end{psmallmatrix}^{-1}\succeq I_2/8$。所有正磁激发的归一化平方质量至少为 $\sqrt3/\pi>1/2$。因此除两轻 $L$ 和已计入低能基准的三个手征家族外，所有带荷谱有 $\lambda>1/100$。 [单内手征的磁态重数与整格高斯和](ch39-actual-zero-native-gauge-threshold-resonance-density.md#单手征谱与局部行列式)

用 $\mu_0=10^3\,\mathrm{GeV}$ 的中心输入 $A_i^0=4\pi/g_i^2$，$g=(0.467453,0.63811,1.0583)$。定义 $t=\log(\mu/\mu_0)$、$b=(41/10,-19/6,-7)$、$D_{ij}=A_i-A_j$、$b_{ij}=b_i-b_j$，并令
$$
 J=b_{23}D_{12}-b_{12}D_{23},\qquad F=D_{23}+\tfrac5{44}J.
$$
每个轻 $L$ 给 $\Delta A_i=-b^L_i W/(2\pi)$，$b^L=(2/5,2/3,0)$。在本矩形所有轻质量高于 $\mu_0$ 且低于 $\mu$，尖阈值取 $W=\log(\mu/m)$，固有时取 $W=[E_1((m/\mu)^2)-E_1((m/\mu_0)^2)]/2$。$J$ 的两个轻模修正合计为 $2\cdot44W/(15\pi)$，$F$ 的轻模修正逐个相消。记 $W_*=-15\pi J(0)/44=43.46311401531\ldots$ 为所需总暴露量，其中 $J(0)$ 由 1 TeV 边界给定，$t_*=[2\pi(A_2^0-A_3^0)-2W_*/3]/b_{23}=24.63564604295\ldots$。 [1 TeV 输入表 2](https://arxiv.org/html/2510.01312v2#Sx1.T2) · [原共同边界证书](ch39-global-finite-energy-dirac-threshold-window.py)

在 $10^{16}\le M_{\rm KK}/\mathrm{GeV}\le3\times10^{16}$ 及 $|t-t_*|\le0.01$ 的闭矩形内，尖阈值完全不启动重费米谱。固有时计算设 $\tau=sM_{\rm KK}^2$，$a=(M_{\rm KK}/\mu)^2>10^4$。在 $\tau=1$，短线和长线的高斯格和均 $\le(1+\sqrt{32\pi})^2<144$，源于一维平移格和的中心项及两侧高斯积分界。每格磁重数因子 $1+2/(\exp(\sqrt3/\pi)-1)<5$。满秩线的两组磁激发步长为 $\sqrt3/\pi,\sqrt{15}/\pi$，用三重轨道简并和至多四重自旋给 $12/(1-e^{-1/2})^2<80$。四条秩二线加一条满秩线的单内手征重谱热迹对每个表示都小于 $3000e^{-(\tau-1)/100}$（$\tau\ge1$）。各支迹指标之和为 $2$，所以每支逆耦合的完整重谱余量 $H_i$ 满足
$$
 |H_i|\le\frac{2}{3\pi}\frac{300000}{a}\,e^{-(a-1)/100}<2.4\times10^{-43}.
$$
令 $\sigma=\log(M_{\rm KK}/\mathrm{GeV})$。逐项对 $t,\sigma$ 微分时，$\partial_t W=e^{-(m/\mu)^2}$，$\partial_\sigma W=-e^{-(m/\mu)^2}+e^{-(m/\mu_0)^2}$。故每个重谱偏导的绝对值不超过 $\frac{4}{3\pi}3000e^{-99.99}<5\times10^{-41}$。统一指数界也允许在矩形上逐项积分和微分。 [原秩五的单手征尾界](ch39-three-chiral-vectorlike-resonance-extension.md#完整塔的有理相位盒)

固有时重项进入 $J$ 的绝对值至多 $(111/5)\max|H_i|$，进入 $F$ 的绝对值至多 $(2+(5/44)(111/5))\max|H_i|$。两处方都有 $F=-b_{23}(t-t_*)/(2\pi)+H_F$。下表是闭矩形四个面上严格成立的单侧界，适用于每个 $z\in\overline\Omega$。$J$ 的两面用质量区间与 $W$ 对 $\mu,m$ 的单调性取端点。

| 处方 | $J$ 在 $M_{\rm KK}=10^{16}\,\mathrm{GeV}$ | $J$ 在 $M_{\rm KK}=3\times10^{16}\,\mathrm{GeV}$ | $F$ 在 $t=t_*-0.01$ | $F$ 在 $t=t_*+0.01$ |
| --- | --- | --- | --- | --- |
| 尖阈值 | $>0.88$ | $<-0.32$ | $>0.006$ | $<-0.006$ |
| 固有时 | $>0.34$ | $<-0.85$ | $>0.006$ | $<-0.006$ |

$\partial_t F<-0.60$，所以给定 $\sigma,z$，$F=0$ 在两面之间恰有一条支，且 $|t-t_*|<10^{-40}$。沿该支，尖阈值 $dJ/d\sigma=-88/(15\pi)$，固有时则由 $ -\partial_\sigma W>0.99$、$0\le\partial_t W\le1$ 与上面的重谱偏导界得 $dJ/d\sigma<-1.8$。两张质量面保证 $J$ 在该支上各有唯一零点。$J=F=0$ 等价于两个耦合差为零。共同逆耦合在 $(38.65,38.68)$。尖阈值的两个轻质量相等，各在 $(18248.61,18248.62)\,\mathrm{GeV}$，固有时各在 $(13673,13675)\,\mathrm{GeV}$。 [192 位 Arb 复算](ch39-zero-clock-native-twist-crossing.py)

## 实际零点、标尺与模型范围

原壳用 $\theta_d=\arccos(1-d/1734)$ 及
$$
 z(\gamma)=\frac{\gamma}{2\pi}(\theta_{724}-\theta_{244},\ \theta_{804}-\theta_{244})\pmod{\mathbb Z^2}.
$$
复算核对三个原相位的虚二次域互异且各相位无限阶所用的整数条件。对任一非零 Weyl 频率，特征正交给两钟的线性组合非零。Landau 零点和公式配合函数方程的同高对称及 Ford–Zaharescu 的离线零点计数界，给相位在所有实际正非平凡零点的纵坐标上无条件 Haar 等分布，零点按重数计。开盒边界面积为零，因此落盒编号的自然密度恰为 $10^{-26}$，每枚都满足以上结论。这里用密度定理保证无限多枚，未定位落在这个盒内的具体编号。 [逐字符等分布的原推导](ch39-actual-zero-native-gauge-threshold-resonance-density.md#haar-面积就是实际编号密度) · [Landau 公式与零点偏移界](https://arxiv.org/pdf/math/0405459v2)

尖阈值在盒内精确给出 $M_{\rm KK}=\mu_0 e^{t_*-W_*/2}/r(z)$。固有时也用 $M_{\rm KK}r(z)=m$ 固定两个轻质量，但其匹配值来自固有时核与有界重尾。在两处方中，给定盒内 $z$ 与边界会唯一选出矩形内的尺度。事先固定矩形内任意一个 $M_{\rm KK}$，盒内满足精确公共零点的实际编号密度为零。尖阈值下这是非恒定二次型的水平集。固有时下，固定 $M_{\rm KK}$ 后沿 $F=0$ 代入的 $J$ 对盒内 $z$ 实解析。可在每个盒内点把谐波及磁级的指数和扩到一个小复邻域并用高斯衰减作一致控制，隐函数定理适用，因为 $\partial_tF<-0.60$。取两点 $\delta_x=\delta_y=2.1/10^{13}$ 与 $2.9/10^{13}$，其 $r$ 比为 $29/21$。用 $ -\partial_{\log m} W>0.99$ 和 $|t-t_*|<10^{-40}$ 得两点的 $J$ 值相差 $>0.5$，重尾已计入。非恒零实解析函数的零集面积为零，盒边界也为零，故 Weyl 等分布给所述零密度。该结论限于本盒和所证能窗。

原秩五 Wilson 方格动能 $17I+C^2$ 仍给 $C$ 的读数 $(7,3,0,7,7)$，因为所有方格可缩，新增平坦角色对这些读数无影响。应力权重仍满足 $3\cdot66-5\cdot26-4\cdot17=0$，原不含物质回馈的一阶驻点论证适用。这个经典作用允许连续改变平坦输入，未给出零点、拉回规则或绝对质量单位的动力学选择。上面的两个一圈交点还依赖各自的阈值处方、中心输入及未破缺四维场表。原书四问的无拟合闭合仍为 $0/4$。 [原 Wilson 作用的变分](ch39-native-plaquette-finite-wilson-flavor-kinetic.md) · [原书四问](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [统一专著证据边界](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md)

## 复算

在本目录用 Python 3.10 或更新版本及 python-flint 0.9.0 运行。复算钉住所读本地公开证书的 SHA-256，核对 20 个短通量背景的稳定子、相位和手征条件所需的整格数据，并以单线程 192 位 Arb 验证四个面、重谱余量及导数界。指定提交用于引用。运行时核验的是本地证书内容摘要。 [复算程序](ch39-zero-clock-native-twist-crossing.py)

~~~sh
python3 -B ch39-zero-clock-native-twist-crossing.py
~~~
