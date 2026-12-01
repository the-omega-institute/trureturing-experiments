# 半周期平坦味线在实际零点上的共振条带

在有标记的五步四环面中，把两条新增对偶短磁线的绝对平坦角色固定为半周期 \(h=(1/2,1/2)\)。按重数排列全部正非平凡黎曼零点时，下述条带的自然密度恰为 \(1/(3\cdot10^{15})\)，是原六阶扭转盒的 \(250\,000\,000\,000\,000/3\) 倍。每个入选高度都有三个严格无质量的手征家族，以及两个同质量、严格正质量的矢量型轻子 Dirac 双重态。计入全塔后，每个高度都可在同一标尺区间内达到精确的一圈交汇。也可以在每种阈值处方中全体共用一个固定标尺，在同一能量把三支逆耦合的极差压到 \(0.0012\) 以下。 [原六阶扭转实验 b4268aef0](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [实验上下文 c93ba236](https://github.com/the-omega-institute/trureturing-experiments/tree/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research)

## 半周期分支与两条等谱线

保留原度量 \(G_0=I_4-\mathbf1\mathbf1^{\mathsf T}/5\)、原味丛 \(E(z)\) 的通量 \((u,v,w)=(e^{12},\sqrt5\,\star_{G_0}e^{12},-u-v)\) 和原双钟 \(z=(x,y)\)。在标记零周期格 \(N_u=\langle E_3,E_4\rangle\) 上写 \(d=x-y\bmod1\)、\(\ell=e^3-e^4\)。原短味线诱导的标准模型中心角色仍为 \(d\ell\)。以 \(L_{u,0}\) 表示原短线去掉钟角后的磁线。令 \(\mathcal F_h\) 为 \(\mathbb Z^4\) 的字符 \(n\mapsto(-1)^{n_3+n_4}\) 对应的平坦线，置
\[
M=L_{u,0}\otimes\mathcal F_h,\qquad
E'(z)=E(z)\oplus M\oplus M^*.
\]
\(\mathcal F_h\) 恰为二阶，两个新增味方向上的平坦 Wilson 元素为 \(\operatorname{diag}(1,1,1,-1,-1)\)（沿 \(E_3,E_4\)），属于保持原味块与新增味块的 \(S(U(3)\times U(2))\) 的中心。沿 \(E_1,E_2\) 取恒等。也可把同一字符看成仅施加在新增扇区的相对自旋角色，本文的谱始终使用原周期自旋。若从随钟变化的 \(L_u(z)\) 记账，则 \(M=L_u(z)\otimes\mathcal F_{h-z}\)，所以 \(\kappa(z)=h-z\)。构造选择的是一次固定的绝对字符 \(h\)。味丛行列式联络保持平凡。由 \(u\wedge u=0\)，\(c_2(E')=c_2(E)\)。 [原短线超荷处方](ch39-hypercharge-from-native-short-flavor-line.md) · [原味丛与磁零平面](ch39-real-zero-clock-flat-twists-three-chiral-modes.md#磁零平面与手征计数)

记 \(q=6Y\)，\(\epsilon=\pm1\) 为原味基本或对偶的符号。新增两线在周期自旋下的零格角为
\[
a_\pm=\pm\epsilon h+qd(1,-1).
\]
二者相差整字符。去掉整体味符号后，角写成 \(h+\epsilon qd(1,-1)\) 与 \(h-\epsilon qd(1,-1)\)，由反演 \(a\mapsto-a\bmod\mathbb Z^2\) 相连。格点 \(n\mapsto-n\) 保持倒 Gram 的平方。磁振子的间隔由 \(|u|\) 决定，商磁二环面上的磁次数为 \(\pm1\)，给出一重磁基态。因此两条线对同一个表示的正谱带重数相同，对全部 \(z\) 成立。一般 \(h\mapsto-h\) 会交换两条线的谱，半周期是该反射的定点。这里的固定数据包括短线、两个零周期的标记及该非平凡定点。 [原单手征磁谱](ch39-actual-zero-native-gauge-threshold-resonance-density.md#单手征谱与局部行列式) · [共同质量归一化](ch39-global-finite-energy-dirac-threshold-window.md#精确热谱和投影)

短线的归一倒 Gram 为 \(G_u=\frac13\left(\begin{smallmatrix}4&1\\1&4\end{smallmatrix}\right)\)。它满足 \(G_u\succeq I\)，在反对角方向的特征值为 \(1\)。对 \(L\) 的 \(q=-3\)，两个角的分量之和为整数，最近整格可以给出反对角剩余。任意动量的 Euclidean 平方至少为两坐标到整数的距离平方之和，该反对角剩余恰实现这个下界。因此两塔的最轻质量对整个相位环面均为
\[
\frac{m_L}{M_{\rm KK}}=\sqrt2\,\operatorname{dist}(3d-1/2,\mathbb Z).
\]
零质量的三条圆周为 \(d\in\{1/6,1/2,5/6\}\)。在 \(d_0=1/6\) 这一支的最近零质量圆周邻域，令 \(\delta=d-d_0\) 取实提升，则 \(m_L/M_{\rm KK}=\sqrt{18}\,|\delta|\)。切向角不进入质量公式。

## 实际零点条带与一致谱隙

选取共振线的一侧和紧切向弧，
\[
\mathcal S=\{(x,y):\ d-1/6\in[199,201]/10^{15},\quad y\in[1/12,1/4]\}.
\]
这里 \(0<y+d<1\)，故可在同一坐标图写 \(x=y+d\)。令
\[
\nu=(\theta_{724}-\theta_{244},\theta_{804}-\theta_{244})/(2\pi),
\qquad \theta_b=\arccos(1-b/1734).
\]
对于任一实际零点纵坐标 \(\gamma\)，条带判据就是
\[
\{(\nu_1-\nu_2)\gamma\}\in 1/6+[199,201]/10^{15},
\qquad \{\nu_2\gamma\}\in[1/12,1/4].
\]
这两个区间的选择同时控制横向质量与切向原塔谱隙。

按重数计的 \(\gamma_n\) 使 \(\gamma_n\nu\bmod\mathbb Z^2\) 无条件二维 Haar 等分布。所引证明对任一非平凡 Weyl 字符使用三个壳相位的不同二次 Galois 特征，得到 \(m\cdot\nu\ne0\)。对固定 \(X=\exp(2\pi|m\cdot\nu|)>1\)，Landau 零点和与 Ford–Zaharescu 的离线零点计数界给出归一 Weyl 和趋零。同高的末段重数为 \(O(\log T)\)，因而可用前 \(N\) 枚零点计自然密度。变换 \((x,y)\mapsto(x-y,y)\) 是行列式为 \(1\) 的整环面自同构。条带边界零测，故自然密度恰为
\[
\frac{201-199}{10^{15}}\left(\frac14-\frac1{12}\right)
=\frac{1}{3\cdot10^{15}}.
\]
这给出无穷多枚实际零点。原 \(4\cdot10^{-30}\) 盒与本条带使用不同的味扭转处方。密度倍数比较的是这两个明确的充分区域。证明给出渐近存在，首个入选编号未定位。 [原双钟逐字符等分布证明](ch39-actual-zero-native-gauge-threshold-resonance-density.md#haar-面积就是实际编号密度) · [原相位盒](ch39-three-chiral-vectorlike-resonance-extension.md#完整塔的有理相位盒)

以下界以周期自旋计。统一以 \(M_{\rm KK}\) 为质量单位，把 \(\lambda=m^2/M_{\rm KK}^2\) 记作归一平方质量。

- **原短线 \(u\)。** 各带荷表示的零格合成角之和为 \(\epsilon(x+y)\)，超荷贡献在和中抵消。条带上 \(x+y=2y+d\in[1/3,3/4]\)，合成角至少有一个坐标距整数不小于 \(1/8\)。由 \(G_u\succeq I\)，整个短线塔的 \(\lambda\ge1/64>1/100\)。
- **原长线 \(v\)。** 超荷角色在整个长线零格上消失。两个周期角为 \(\epsilon(x,1/2+y)\)，其未乘 \(\epsilon\) 的两个分量均在 \([1/4,3/4]\)。周期 Gram 为 \(\left(\begin{smallmatrix}2&3\\3&6\end{smallmatrix}\right)\)，迹为 \(8\)，故倒 Gram 至少为 \(I/8\)，\(\lambda\ge2(1/4)^2/8=1/64\)。
- **新增两条短线。** 在 \(d_0\)，除 \(L\) 外，\(Q,u^c,d^c,e^c,N^c\) 的两角到整数的距离均至少为 \(1/6\)。条带的最大漂移为 \(6\delta\)，留下超过 \(1/10\) 的一致距离。在两条轻 \(L\) 塔上，最轻格点唯一，其余格点至少有一个分量距原点不小于 \(1-3\delta\)。所有正磁激发的间隔至少为 \(\sqrt3/\pi>1/2\)。
- **原满秩线 \(w\)。** 常磁场在两个有向平面上的磁系数同号，绝对值分别为 \(\sqrt3,\sqrt{15}\)。负手征有隙，指标 \(\frac12\int w\wedge w=3\) 给正手征三个零模，味对偶同时翻转两个磁系数并保留结论。其余谱由两手征配对，\(\lambda\ge\sqrt3/\pi\)。 [原满秩线核与手征配对](ch39-real-zero-clock-flat-twists-three-chiral-modes.md#磁零平面与手征计数)

故每个标准模型权恰有三重 \((3,0)\) 核，七个带荷权组成三个完整的手征家族。新增轻 \(L\) 模的 \(\delta>0\)，故质量严格为正。每条新增线的最低磁层在两个内手征块各有一个态，它们由内 Dirac 算子配成一个四维质量模。四维左手记号为 \(L\oplus L^c\)，每条线贡献一个完整的矢量型 Dirac 双重态。两条线的副本数为二。上述两对及三代以外的所有谱有统一下界 \(\lambda>1/100\)。 [原新增场的电荷共轭与 Dirac 计数](ch39-three-chiral-vectorlike-resonance-extension.md#线共轭和原三代)

## 全塔一圈能窗和固定标尺

沿用固定 \(1\,\mathrm{TeV}\) 边界、GUT 归一化中心值 \(g=(0.467453,0.63811,1.0583)\) 及标准模型斜率 \(b=(41/10,-19/6,-7)\)。令 \(A_i=\alpha_i^{-1}\)、\(D_{ij}=A_i-A_j\)、\(t=\log(\mu/\mu_0)\)、\(J=b_{23}D_{12}-b_{12}D_{23}\)，其中 \(b_{ij}=b_i-b_j\)。尖阈值用 \(W=[\log(\mu/m)]_+\)，有限固有时用 \(W=\frac12\int_{\mu^{-2}}^{\mu_0^{-2}} e^{-sm^2}\,ds/s\)。一个 Dirac 双重态的额外斜率为 \((2/5,2/3,0)\)。两对同质量双重态的总暴露量为 \(2W\)。轻谱交汇的方程为
\[
W_*=-15\pi J_0/44,\qquad
t_*=\frac{2\pi D_{23}^0-2W_*/3}{b_{23}}.
\]
这里 \(W_*=43.46311401531\ldots\)、\(t_*=24.63564604295\ldots\)，轻谱交汇能量 \(\mu_*=\mu_0e^{t_*}\) 约为 \(5.0017863\times10^{13}\,\mathrm{GeV}\)。 [输入表 2](https://arxiv.org/html/2510.01312v2#Sx1.T2) · [阈值方程与归一化](ch39-three-chiral-vectorlike-resonance-extension.md#四维阈值需要多少双重态)

在 \(|t-t_*|\le10^{-3}\)、\(10^{16}\le M_{\rm KK}/\mathrm{GeV}\le3\times10^{16}\) 内，全部重质量大于 \(10^{15}\,\mathrm{GeV}\)，也严格大于 \(\mu\)，尖阈值的重谱余项为零。有限固有时下，\(\tau=sM_{\rm KK}^2\) 的积分下端 \(a=(M_{\rm KK}/\mu)^2>10^4\)。每个表示的单手征重谱热迹在 \(\tau=1\) 小于 \(3000\)。四条秩二线的二维高斯和各由 \((1+\sqrt{32\pi})^2<144\) 控制，磁自旋因子各小于 \(5\)。高斯和可用一维平移格在半径 \(r\) 内至多 \(1+2r\) 个点的计数逐维积分。满秩线计入三重磁简并及至多四个自旋态，热迹小于 \(12/(1-e^{-1/2})^2<80\)。故重谱在 \(\tau\ge1\) 有 \(3000e^{-(\tau-1)/100}\) 的包络。每个规范支的整代群迹和为 \(2\)，于是重谱对每支绝对逆耦合的余量满足
\[
 |H_i|\le \frac{2}{3\pi}\,\frac{300000}{a}e^{-(a-1)/100}
 < 2.40\times10^{-43}.
\]
此绝对估计包括原 \(v,w\) 塔。 [完整塔热谱与原包络](ch39-three-chiral-vectorlike-resonance-extension.md#完整塔的有理相位盒) · [有限固有时边界](ch39-global-finite-energy-dirac-threshold-window.md#有限一圈方案和共同低能匹配)

令 \(F=D_{23}+(5/44)J\)，轻阈值在 \(F\) 中逐对抵消，故 \(F=-b_{23}(t-t_*)/(2\pi)\) 加上线性组合的重谱余量。以 \(J\) 在下表各标尺区间的两端作另两张面。\(W(m,\mu)\) 随质量增大而减小，随能量升高而增大，因而四面最坏值只需取 \(\delta\) 和 \(t\) 的区间端点。表中界已计入重谱。两对面分别严格异号，由 Poincaré–Miranda 定理，每个条带相位在每种处方中至少有一个交汇。

| 阈值处方 | 精确交汇的统一 \(M_{\rm KK}\) 区间（GeV） | 低标尺面 \(J\) 下界 | 高标尺面 \(J\) 上界 | 每对交汇质量（GeV） |
| --- | ---: | ---: | ---: | ---: |
| 尖阈值 | \([2.13,2.17]\times10^{16}\) | \(0.0068\) | \(-0.0055\) | \((18248,18249)\) |
| 有限固有时 | \([1.60,1.63]\times10^{16}\) | \(0.0021\) | \(-0.0101\) | \((13673,13675)\) |

在尖阈值交汇处 \(t=t_*\)。给定条带内的 \(\delta\)，精确标尺为 \(M_{\rm KK}=\mu_*e^{-W_*/2}/(\sqrt{18}\,\delta)\)。在有限固有时交汇处用 \(F=0\) 及重谱界得 \(|t-t_*|<10^{-40}\)。全部交汇能量均在 \((5.00178,5.00179)\times10^{13}\,\mathrm{GeV}\)，共同逆耦合在 \((38.66617,38.66619)\)。质量区间由 \(J=0\) 及暴露量的质量单调性得出。两对的质量逐相位恰相等。

近交汇也可以在所选条带上用每种处方各一个共同的标尺。尖阈值固定 \(M_{\rm KK}=2.1506\times10^{16}\,\mathrm{GeV}\)，有限固有时固定 \(M_{\rm KK}=1.6115\times10^{16}\,\mathrm{GeV}\)。在 \(\mu_*\) 处，两端点质量给出 \(|2W-W_*|<0.011\)。由三支斜率的最大差，逆耦合极差小于 \(0.011/(3\pi)+2\max_i|H_i|<0.0012\)。因此这一近交汇容差内无需逐零点拟合质量标尺。尖阈值若固定标尺并要求精确交汇，则 \(m_L=\mu_*e^{-W_*/2}\) 将条带中的 \(\delta\) 固定为单一实数。相应相位集合 Haar 零测，实际零点自然密度为零。 [区间复算](ch39-stationary-half-period-zero-band.py)

## 经典驻定的适用范围

采用原扩展的正味动能 \(B=17 I+C^2\)，其中 \(C=\sum_{i<j}D_{169}(W_{ij})^\dagger D_{169}(W_{ij})\)，\(D_{169}(W)=\frac1{169}\sum_{k=0}^{168}W^k\)。十个 Wilson 方格的标记路径固定。它们可缩，在平行分裂背景中只读曲率。换成半周期字符后，五条线的 \(C\) 读数仍为 \((7,3,0,7,7)\)，由通量分量逐一确定。应力比例仍为 \(T(v)=-5T(u)\)、\(T(w)=-4T(u)\)、\(T(-u)=T(u)\)，故总应力的系数为 \(3\cdot66-5\cdot26-4\cdot17=0\)。在任意光滑联络变分中，过滤器在各根角的导数为零，\(\delta B\) 的对角元为零，与对角曲率平方配对后消失。曲率项由 \(d_A(B\star\mathcal F)=0\) 分部积分消失。平坦 SM 中心联络在独立的曲率二次作用中也有零首变分和零应力。 [Wilson 过滤器的完整首变分](ch39-native-plaquette-finite-wilson-flavor-kinetic.md#任意规范联络方向的首变分) · [扩展动能与应力](ch39-three-chiral-vectorlike-resonance-extension.md#经典作用与适用范围)

该经典作用沿整族平坦角色等值，因而无法在其中选出半周期或某个实际高度。这里以标记中心角色定义分支，建立的是经典驻定、连续 Dirac 核与指定的一圈能窗结果。作用的二阶稳定性与量子反馈另需判定。计算使用未破缺 SM、规范零模在内味谱上的恒等耦合及给定低能边界。原 §33.9 的规范和电弱标度、主联络的相互作用手征三代、统一味与质子算符、洛伦兹引力和暗能量四问仍开放。 [原书 §33.9](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [四问开放账本](https://github.com/the-omega-institute/trureturing-books/blob/main/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md)

## 复算

在本目录用已安装 python-flint 的 Python 运行脚本。它按 SHA-256 核对本地源证书，以精确分数核对条带、密度比、非共振谱隙和壳相位的二次特征输入，并用 192 位 Arb 验证重谱包络、交汇面符号及共同标尺的误差。实际零点的存在由上面的 Weyl 证明给出。 [复算程序](ch39-stationary-half-period-zero-band.py)

~~~sh
python3 -B ch39-stationary-half-period-zero-band.py
~~~
