# 固定 KK 标尺下三支一圈交汇的相位弧与实际零点密度

固定 $M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}$、原双钟、两条对偶短磁线的六阶扭转和 $1\,\mathrm{TeV}$ 处的中心边界。尖阈值与有限固有时各有一条连续双钟相位弧，使三支逆耦合严格相等，公共值在 $(38.65,38.68)$。在各自指定相位矩形内，对每个固定 $0<\varepsilon\le10^{-3}$，按重数编号的实际黎曼零点中，三支逆耦合极差小于 $\varepsilon$ 的自然密度严格大于 $10^{-25}\varepsilon$。密度的首项为 $C\varepsilon$，两种处方分别有

$$
10^{25}C_{\rm sh}\in(1.886,1.888),\qquad
10^{25}C_{\rm pt}\in(1.414,1.416).
$$

尖阈值对这些零点统一使用物理能量 $\mu_* = 5.001786321893\ldots\times10^{13}\,\mathrm{GeV}$。有限固有时的线性密度使用由一个固定消元方程逐相位确定的能量，其对数偏离 $\log(\mu_*/\mu_0)$ 小于 $10^{-209}$。有限固有时也可冻结一个物理能量，得到至少 $1.25\times10^{-25}\varepsilon^2$ 的下密度。实际零点能否命中精确交汇仍开放。以下密度与相位弧均限指定扩展和一圈处方。

## 固定输入与量词

原实验在正面积相位盒上先取零点，再为该零点选取 $M_{\rm KK}\in[10^{16},3\times10^{16}]\,\mathrm{GeV}$，两种处方可各选自己的标尺。这里先固定一个共同的 $M_{\rm KK}$。对每种处方及每个预先给定的 $\varepsilon>0$，在该固定标尺下有正下密度的实际零点，其三支耦合能在同一个物理能量处落入误差 $\varepsilon$。取 $\varepsilon\downarrow0$ 可选出严格递增的实际编号序列。这里讨论的是逆耦合极差。由于 $A_i$ 在命中处远离零，$g_i=\sqrt{4\pi/A_i}$ 也可任意接近。类空动量减除的 $c93ba236$ 给出的是单份原生七权塔的全环面下界，采用另一种一圈核。[扩展与原量词，b4268aef](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [原区间程序](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py) · [单塔类空减除，c93ba236](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-spacelike-vacuum-polarization-dirac-thresholds.md)

取相位以周为单位，$\theta_d=\arccos(1-d/1734)$，$\omega=(\theta_{724}-\theta_{244},\theta_{804}-\theta_{244})$，$z(\gamma)=\gamma\omega/(2\pi)\bmod\mathbb Z^2$。周期自旋下，新增对偶磁线沿短线零格的平坦扭转分别为 $\pm(1/6,1/3)$。原短线诱导的超荷角色仍是 $(x-y)(e^3-e^4)$。以双轻模共振中心 $p=(1/3,1/6)$ 为原点，在同一个实提升内取

$$
z=p+\frac{\eta}{2}(u+v,u-v),\qquad
\eta=10^{-12},\qquad |v|\le \frac1{50}.
$$

尖阈值的矩形取 $u\in[0.95,1.05]$，固有时的矩形取 $u\in[0.70,0.80]$。仅有两个矢量型 $L$ 双重态处于轻质量区，分别来自两条新增磁线。令 $m_0=M_{\rm KK}\eta=20000\,\mathrm{GeV}$。原短线的 Gram 矩阵给出精确质量

$$
m_\pm^2=m_0^2 L_\pm(u,v),\qquad
L_\pm(u,v)=\frac56 u^2+\frac{k_\pm^2}{2}v^2,\qquad (k_+,k_-)=(5,7).
$$

两个矩形中两态质量均在 $(10,20)\,\mathrm{TeV}$。短线的其他基态在至少一坐标离整数超过 $1/10$。短线倒格 $G$ 介于 $I$ 与 $(5/3)I$。长线角为 $(x,1/2+y)$，两个坐标离整数均超过 $1/4$，其倒格 $G_v\succeq I/8$。所有正磁激发的归一化平方能量至少为 $\sqrt3/\pi>1/2$。所以其余正谱均有 $\lambda=m^2/M_{\rm KK}^2>1/100$。满秩线原有的三个手征零模已计入标准模型。全相位的短线与长线条件在任意正高度均避开额外零模，原三代核保持原实验的结论。[短线和乐及带荷相位](ch39-hypercharge-from-native-short-flavor-line.md) · [零格与三代核](ch39-real-zero-clock-flat-twists-three-chiral-modes.md)

## 消去物理能量

取 $t=\log(\mu/\mu_0)$，$\mu_0=10^3\,\mathrm{GeV}$，$A_i^0=4\pi/g_i^2$，表 2 的 GUT 归一化中心值为 $g=(0.467453,0.63811,1.0583)$。设 $D_{ij}=A_i-A_j$，$b=(41/10,-19/6,-7)$，$b_{ij}=b_i-b_j$，并令

$$
J=b_{23}D_{12}-b_{12}D_{23},\qquad
\Phi=D_{23}+\frac5{44}J,\qquad
W_*=-\frac{15\pi}{44}J_0,\qquad
t_*=\frac{2\pi D_{23}^0-2W_*/3}{b_{23}}.
$$

$J_0$ 是 $t=0$ 的边界值。复算得 $W_*=43.46311401531\ldots$、$t_*=24.63564604295\ldots$。一个 $L$ 的一圈系数为 $(2/5,2/3,0)$。若 $W$ 是轻态的阈值因子，其逆耦合贡献为 $-b^L W/(2\pi)$。用 $H_i$ 表示完整重谱对 $A_i$ 的贡献，并记 $J_H=b_{23}(H_1-H_2)-b_{12}(H_2-H_3)$、$\Phi_H=H_2-H_3+(5/44)J_H$，则

$$
J=\frac{44}{15\pi}(W_++W_- - W_*)+J_H,\qquad
\Phi=-\frac{b_{23}}{2\pi}(t-t_*)+\Phi_H .
$$

轻态在 $\Phi$ 中逐层抵消。下文只在 $|t-t_*|\le0.01$ 判定能量根。$\Phi=J=0$ 等价于原三支相等。该等价性用到 $b_{23}=23/6$ 非零。[中心输入表 2](https://arxiv.org/html/2510.01312v2#Sx1.T2) · [边界及一圈谱归一化](ch39-global-finite-energy-dirac-threshold-window.md)

**尖阈值。** 全窗口内 $m_\pm<\mu$ 且重态均高于 $\mu$，故 $H_i=0$，$t=t_*$，$W_\pm=\log(\mu_*/m_\pm)$。区域内三线交汇的精确相位方程为

$$
L_+(u,v)L_-(u,v)=\left(\frac{\mu_*}{m_0}\right)^4 e^{-2W_*},
\qquad \mu_*=\mu_0 e^{t_*}.
$$

固定 $v$ 后，左端在 $u>0$ 上严格增加，所得弧是上述四次曲线在指定矩形中的正 $u$ 分支。

**有限固有时。** 取 $W_\pm=\tfrac12[E_1(m_\pm^2/\mu^2)-E_1(m_\pm^2/\mu_0^2)]$。令 $K_j^{\rm h}(\tau,z)$ 为表示 $j$ 的单手征重谱热迹，对 $\lambda>0$ 按正谱逐项计一次 Dirac 层，去掉两个轻模与已计入边界的原三代。精确余项为

$$
H_i(t,z)=-\frac1{3\pi}\sum_j T_i(j)
\int_{(M_{\rm KK}/\mu)^2}^{(M_{\rm KK}/\mu_0)^2}
K_j^{\rm h}(\tau,z)\,\frac{d\tau}{\tau}.
$$

记 $\sigma=1/100$。原谱每个表示有四条秩二线和一条满秩线。$\tau=1$ 时，秩二线的位移二维高斯和小于 $(1+\sqrt{32\pi})^2<144$。这个界用 $G_u,G_v\succeq I/8$，每维取最近整数后两边距离均至少为 $n/2$，再以高斯积分控制两尾。单手征磁因子小于 $5$，满秩正谱热迹小于 $12/(1-e^{-1/2})^2<80$。故 $K_j^{\rm h}(1,z)<3000$，$\tau\ge1$ 时 $K_j^{\rm h}(\tau,z)<3000e^{-\sigma(\tau-1)}$。各规范支的 $\sum_j T_i(j)=2$。[完整塔的单手征谱和重数](ch39-three-chiral-vectorlike-resonance-extension.md#完整塔的有理相位盒)

短线各角的 $u,v$ 导数在每坐标绝对值不超过 $(1+2|q|)\eta$，长线的相应界为 $\eta$ 且 $G_v\preceq (8/3)I$。对任一重层，$\lambda$ 是倒格二次型加上与钟角无关的磁能。由 Cauchy–Schwarz，两方向都有 $|\partial_\xi\lambda|\le2\sqrt\lambda\,\|\partial_\xi a\|_G\le\lambda$，$\xi=u,v$。满秩线能量为常数。于是相位求导时用 $\tau\lambda e^{-\tau\lambda/2}\le2/e<1$，剩余热核因子可用 $K_j^{\rm h}(\tau/2,z)$ 控制。在能窗中 $\tau$ 的积分下端 $a>10^5$。以 $a_0=10^5$ 代替 $a$，三个类型的绝对包络分别为

$$
\frac{6000}{3\pi}\frac{e^{-\sigma(a_0-1)}}{\sigma a_0},\qquad
\frac{6000}{3\pi}\,2e^{-\sigma(a_0-1)},\qquad
\frac{6000}{3\pi}\frac{e^{-\sigma(a_0/2-1)}}{\sigma a_0/2}.
$$

它们依次控制 $H_i$、$\partial_tH_i$、$\partial_uH_i$ 与 $\partial_vH_i$。每个严格小于 $h=10^{-210}$。更高相位导数只引入格点及固有时的多项式因子，可由留出一部分高斯指数控制。因此重谱积分在矩形内及其小邻域光滑，逐项求导有效。

由这些界，$\Phi$ 对 $t$ 严格下降，在窗口两端异号。对每个相位，唯一能量根 $t=T(u,v)$ 可由隐函数定理光滑延拓，满足 $|T-t_*|,|T_u|,|T_v|<10h$。例如 $\Phi_H$ 及其各一阶偏导均被 $(2+(5/44)(111/5))h$ 控制，主斜率的绝对值为 $b_{23}/(2\pi)>0.6$。于是完整固有时处方的**精确**交汇方程为

$$
J\bigl(T(u,v),z(u,v)\bigr)=0,\qquad
T=t_*+\frac{2\pi}{b_{23}}\Phi_H(T,z).
$$

此定义保留完整重谱，也保留轻态的 $1\,\mathrm{TeV}$ 减项。尖阈值可统一记 $T=t_*$。两种处方在交汇弧上均有 $A_3=A_3^0+7T/(2\pi)+H_3\in(38.65,38.68)$。

## 正则弧与密度首项

在 $\Phi=0$ 上，$D_{12}=J/22$，$D_{23}=-5J/44$，$D_{13}=-3J/44$。因此令 $R(u,v)=\tfrac5{44}J(T(u,v),z(u,v))$，逆耦合极差恰为 $|R|$。尖阈值中 $R=(W_++W_- -W_*)/(3\pi)$。固有时中，把轻态代在 $t_*$ 并暂略重谱，可得 $R$ 的近似值，绝对误差小于 $10^{-200}$。计算 $R_u$ 时在 $|T-t_*|\le10^{-50}$ 内包住轻态导数，另将重谱相位导数和 $J_tT_u$ 以 $10^{-200}$ 包住。$R_v$ 可同样处理。固定 $t$ 的轻谱对 $u$ 的负导数为

$$
\frac{1}{3\pi}\sum_{\pm}\frac{5u}{6L_\pm}
\begin{cases}
1,&\text{尖阈值},\\
e^{-m_\pm^2/\mu^2}-e^{-m_\pm^2/\mu_0^2},&\text{有限固有时}.
\end{cases}
$$

区间复算得到全矩形上 $0.1<-R_u<0.4$，左、右 $u$ 面分别满足 $R>10^{-3}$ 和 $R<-10^{-3}$。面上的极值只需包住 $t_*$ 的轻谱在 $|v|=1/50$ 与 $v=0$ 的值，并加上述重谱误差，因为轻态阈值对质量严格下降。于是每个 $v\in[-1/50,1/50]$ 有唯一交汇根 $u=U(v)$，整条弧是正则图像，且穷尽各自矩形与能窗内的交汇。$v=0$ 时尖阈值 $U(0)\simeq0.9995176565$，固有时 $U(0)\simeq0.7489445784$。 [区间复算](ch39-fixed-scale-zero-crossing-density.py)

相位为周时 Haar 面积元是 $\eta^2\,du\,dv/2$。记 $\mathcal S_\varepsilon$ 为指定矩形内 $|R|<\varepsilon$ 的相位。对每个 $v$，用 $r=R(u,v)$ 作为横坐标，得到

$$
\begin{aligned}
\operatorname{Haar}(\mathcal S_\varepsilon)
&=\frac{\eta^2}{2}\int_{-1/50}^{1/50}
  \int_{-\varepsilon}^{\varepsilon}
  \frac{dr\,dv}{|R_u(u(r,v),v)|},\\
&=C\varepsilon+O(\varepsilon^3),\qquad
C=\eta^2\int_{-1/50}^{1/50}\frac{dv}{|R_u(U(v),v)|}.
\end{aligned}
$$

余项来自对横坐标倒雅可比的 Taylor 展开，线性项在对称积分中抵消，二阶导数在紧带上一致有界。$|R_u|<0.4$ 直接给严格下界 $10^{-25}\varepsilon$。复算将 $|v|\le1/50$ 分成 $64$ 个等宽段，在端点以 $44$ 次有理二分围住根。段内以固定 $t_*$ 的轻谱对 $|v|$ 的单调性扩展根包络，保留完整谱误差。再对每段取倒导数的区间并乘段长。正、负 $v$ 两侧共用这些包络，允许重谱的两侧取值不同。所得为开头的两个 $C$ 区间。

每个给定 $0<\varepsilon\le10^{-3}$，条带边界包含于两条正则水平曲线及矩形边，面积为零。对原双钟，$e^{i\theta_d}$ 的实部分子为 $(745,505,465)$、公分母为 $867$。它们落在三个不同的虚二次域且各自无限阶，在复合域按二次特征作 Galois 加权乘积，可排除任意非平凡整关系，故每个非零相位字符的频率非零。Landau 公式对每个固定频率的加权零点和给出 $O(T)$。由函数方程同高反射配对和 Ford–Zaharescu 引理 2 去掉临界线偏移权，误差为 $O(T/\log T)$。除以计重零点数 $N(T)\sim T\log T/(2\pi)$，Weyl 判据给出无条件二维 Haar 等分布。末端同高重数的 $O(\log T)$ 误差允许改用前 $N$ 枚实际编号。因而条带的**自然密度等于**上述面积，全相位允许择能量的命中集合至少有这个下密度。先固定 $\varepsilon$ 取编号极限，然后才取 $\varepsilon\downarrow0$。矩形内精确弧本身的命中密度为零，是否包含某枚实际零点仍待证明。[双钟逐字符推导](ch39-actual-zero-native-gauge-threshold-resonance-density.md#haar-面积就是实际编号密度) · [频率分离与有限样本范围](ch39-six-magnetic-box-frequency.md) · [Ford–Zaharescu](https://arxiv.org/pdf/math/0405459v2)

**固定物理能量的固有时命中。** 取一次 $t_c=T(U(0),0)$，对所有零点都使用 $\mu_0e^{t_c}$。整矩形上 $|R_u|<0.4$、$|R_v|<1$、$|\partial_tD_{ij}|<3$，区间程序核对这些界。沿 $T$ 曲面有 $|D_{ij}|\le |R|$，从 $T(u,v)$ 改到 $t_c$ 至多增加 $30h(|u-U(0)|+|v|)$。因此对每个 $0<\varepsilon\le10^{-3}$，中心在 $(U(0),0)$、两坐标半宽均为 $\varepsilon/4$ 的开方盒在原矩形内，且固定 $t_c$ 时极差小于 $\varepsilon$。其 Haar 面积为 $\eta^2\varepsilon^2/8$，给出开头的下密度。这一子盒使用同一个能量，线性首项所用的能量则是 $\Phi=0$ 的相位函数。

## 有限高度排除与适用范围

令 $\alpha=\omega_2/\omega_1$。如果某个正高度到达任一矩形，则对整数 $n,m$ 有 $\gamma\omega_1/(2\pi)=n+1/3+\eta(u+v)/2$ 和 $\gamma\omega_2/(2\pi)=m+1/6+\eta(u-v)/2$。置 $Q=6n+2$、$P=6m+1$，则

$$
|Q\alpha-P|\le3\eta\bigl((\alpha-1)1.05+(1+\alpha)/50\bigr).
$$

Arb 验证 $\omega_1/(2\pi)<1/15$ 及 $|\alpha-a/q|<1.6\times10^{-24}$，其中 $(a,q)=(345730428137,304580939515)$。因为 $2a-q\equiv3\bmod6$，有 $|Qa/q-P|\ge3/q$。若 $0<\gamma\le10^{13}$，则 $0<Q<(2/5)10^{13}+6\eta$，该下界大于相位误差与有理逼近误差之和，矛盾。因此两矩形在这段高度内排除整个钟轨，特别排除了所有实际零点。首个正命中编号尚无有限零点计数证书。这里的证明给出正密度及任意精度的存在性。

固定标尺和扭转是模型输入。计算沿用扩展的味动能、未破缺标准模型的零模规范作用与一圈跑动。原书要求从同一主联络无事后拟合推出的四项结论仍开放，包括规范与希格斯阈值闭合、非微扰手征三代、汤川谱与重子选择定则、引力连续统及真空尺度。 [《量子计算的几何直觉》§33.9](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [《OMEGA 统一》终章](https://github.com/the-omega-institute/trureturing-books/blob/main/books/omega-unification/zh/coda.md)

## 复算

在本目录运行下列命令。脚本核对源文件 SHA-256，重用原通量、相位和边界证书，用精确有理数和单线程 Arb 证明谱隙、完整余项、残差面符号、导数、面积系数及有限高度排除。新计算的工作精度为 $256$ 位，旧边界证书自身保留 $192$ 位。 [复算程序](ch39-fixed-scale-zero-crossing-density.py)

~~~sh
python3 -B ch39-fixed-scale-zero-crossing-density.py
~~~
