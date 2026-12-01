# 自对偶味联络、轻体希格斯与六对轻子阈值

在原五步标记四环面上，给定光滑不可约、物理自对偶且荷为三的 \(SU(r)\) 联络。加入一条读双钟的平坦味线、三条整数倍超荷角色的平坦味线，以及一条行列式补偿线，得到普通迹 Yang–Mills 作用在固定丛上的全局极小。每个带荷标准模型权留下三个连续手征零模。取周期自旋和绕数 \(k=32\)，在标准模型 \(1\,\mathrm{TeV}\) 中心边界的尖阈值一圈模型中，可在实际黎曼零点上选取共同 KK 标尺，使三支约在 \(1.22310\times10^{10}\,\mathrm{GeV}\) 相交。味中性体希格斯的最低几何质量约为 \(97.4894\,\mathrm{GeV}\)，六个 \(L\) 和六个 \(E=e^c\) Dirac 多重态的质量各约为 \(3022.17\) 和 \(2924.68\,\mathrm{GeV}\)。有限固有时处方也有条件交点。两种证明都要求共同标尺达到依赖瞬子正谱隙的下界。 [原秩五实验 b4268aef0](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [轻体希格斯排除 5c09622be](https://github.com/the-omega-institute/trureturing-experiments/blob/5c09622be83a5a126444653540468ea66abd361d/experiments/ch39-omega-research/replay/ch39-light-bulk-higgs-native-short-gap.md) · [秩五负模 1b3e0270e](https://github.com/the-omega-institute/trureturing-experiments/blob/1b3e0270eb3f6a1be71e541f719614968c5e8491/experiments/ch39-omega-research/replay/ch39-rank-five-dynamical-wilson-boson.md)

## 标记、味和乐及行列式

固定 \(X=\mathbb R^4/\mathbb Z^4\)、物理取向 \(dx_1\wedge\cdots\wedge dx_4\) 和 \(G_0=I_4-\mathbf 1\mathbf 1^{\mathsf T}/5\)。余切格基写 \(e^i=dx_i\)，整周期基写 \(E_i\)。令 \(\ell=e^3-e^4\)、\(v=E_3-E_4\)，\(v^\flat_{G_0}=\ell\)。以周为单位，\(\mathcal F_\alpha\) 表示平坦线，沿周期 \(n\) 的和乐为 \(e^{2\pi i\alpha(n)}\)。取双钟 \(z=(x,y)\)、\(d=x-y\bmod 1\) 及 \(\eta=xe^3+ye^4\)。指定 \(\mathcal F_\eta\) 为原生读线。沿原标记的原始闭路 \(v\) 取线和乐得到 \(e^{2\pi i d}\)。环面整映射 \(P(n)=\ell(n)v\) 因而给出

\[
\mathcal H=P^*\mathcal F_\eta=\mathcal F_{d\ell}.
\]

它经 \(H\mapsto\operatorname{diag}(H^{-2}I_3,H^3 I_2)\) 进入 \(G_6=S(U(3)\times U(2))\)，给每个标准模型表示赋 \(\mathcal H^{q}\)，其中 \(q=6Y\)。因此只有双钟读线和标记闭路作为超荷角的输入。选定的平坦读线使用原短磁线的闭路规则，曲率已经改为零。 [原闭路拉回与整商群表示](ch39-hypercharge-from-native-short-flavor-line.md)

存在输入 \(A\) 是给定 \(X,G_0\) 上光滑不可约的 \(SU(r)\) 联络，\(r\ge2\)，满足 \(F_A=*F_A\)、\(\int_X\operatorname{ch}_2(E)=3\)（\(\int_X c_2(E)=-3\)）。反自对偶荷的版本交换手征及外部 Weyl 相关约定。以下推导对每个满足输入的 \(A\) 成立。独立的连续几何实验在同一标记和度量下给出 \(r=3\) 的稳定向量丛构造，使用 Yoshioka 的局部自由层存在结论、实际丰沛锥内的斜率稳定室和 Uhlenbeck–Yau 定理。这里保持显式存在前提，并把尺度结论写成对所选 \(A\) 的陈述。 [同度量的稳定丛构造](ch39-native-nonabelian-instanton-three-modes.md) · [Yoshioka，Remark 4.4(i)](https://arxiv.org/pdf/math/0009001v2#page=20) · [Uhlenbeck–Yau](https://doi.org/10.1002/cpa.3160390714)

对预先固定的整数 \(k_1,k_2,k_3\)，味丛及联络取直和

\[
\mathcal E=E\oplus\mathcal F_\eta
 \oplus\bigoplus_{j=1}^3\mathcal H^{3k_j}
 \oplus\mathcal F_{-\eta}\otimes\mathcal H^{-3(k_1+k_2+k_3)} .
\]

最后一线在选定条带上对所列物质表示保持重质量。它同样参与标准基本或对偶味表示。行列式有指定的平行平凡化，丛为 \(SU(r+5)\)，曲率为 \(F_A\oplus0\)，陈数与 \(E\) 相同。改变 \(x,y\) 的整提升时，所有味线的变换均是沿内环面的整绕数规范变换，乘积为一。仅用原生线和三条共振线、改把行列式逆注入曲率块的做法也可在条带上将这个平坦角除以 \(r\)，把平坦线张量到 \(E\)。在整个钟角环面上，为固定 \(E,A\) 选单值标量 \(r\) 次根一般有障碍。以 \(E_3\) 为例，待开根角在两钟方向的绕数为 \(\pm(1+3\sum_j k_j,-3\sum_j k_j)\)，两分量互素，不能同时整除 \(r\)。任何依赖额外丛同构的整体拼接需另证。补偿线的整数方案在整个钟角环面上已有定义。

用闭相位条带

\[
 \delta=3d-1\in[0,10^{-4}],\quad
 y\in\left[\tfrac18-\tfrac1{32},\tfrac18+\tfrac1{32}\right],
 \qquad x=y+(1+\delta)/3 ,
\]

在其内部取实际模型点。其他固定 \(k_j\) 可把 \(\delta\) 的上端缩至 \(\min(10^{-4},1/[12(2+\max_j|k_j|)])\)。原生线沿 \(E_3+E_4\) 的相位在 \((1/2,2/3)\)，补偿线是它的负相位，三条共振线在该周期上为一。曲率块没有平行平坦直因子。所以在这族背景上可按曲率零的平行因子和该和乐区间识别读线，且这个识别随规范变换搬运。在任意味联络变分上仍有下面的能量界。离开这族的联络未必保有可读的平行线，因而这里的读法给出的是标记背景族上的超荷联络。

## 普通迹作用与连续 Dirac 核

用 \(\langle U,V\rangle=-\operatorname{tr}(UV)\) 定义内积，将作用写成 \(S(B)=\|F_B\|_2^2\)，省去整体正系数。在同一丛的全部光滑 \(SU(r+5)\) 联络上，

\[
 S(B)=\int_X-\operatorname{tr}(F_B\wedge F_B)+2\|F_B^-\|_2^2 .
\]

首项由 Chern–Weil 固定为 \(8\pi^2\int_X\operatorname{ch}_2(\mathcal E)=24\pi^2\)。构造的直和达到下界。允许块间、块内及平坦角的任意联络变分，仍有全局极小和非负整 Hessian。该极小可以有规范方向和真实模空间零方向。自对偶曲率的应力逐点为零。若将平坦 SM 联络作为乘积群内独立变分，其普通正迹作用也在零曲率处取全局下界。此处的经典稳定性针对固定内度量和拓扑类上的内部普通 Yang–Mills，量子物质、引力及半径势需要独立动力学。 [原秩五非对角负模](ch39-rank-five-dynamical-wilson-boson.md) · [自对偶应力与手征约定](ch39-native-nonabelian-instanton-three-modes.md#4-两手征核应力和味稳定子)

沿用 \(Q,U=u^c,D=d^c,L,E=e^c,N=N^c\) 的 \((q,\epsilon)=(1,+),(-4,-),(2,-),(-3,+),(6,-),(0,-)\)，其中正负号选基本或对偶味丛，\(N^c\) 可选。每个表示的任一权上，曲率块扭转为 \(E^{(\epsilon)}\otimes\mathcal H^q\)。在 \(S^-\) 上，自对偶二形式的 Clifford 作用为零，且 \(G_0\) 平坦，故 \(D^+D^-=\nabla^*\nabla\)。任一自旋结构和额外平坦扭转只给原和乐乘标量字符。\(S^-\) 的两个平坦旋量分量中，任何非零平行截面都会给出 \(E^{(\epsilon)}\) 的和乐不变线，违背不可约。这样反手征核为空。平坦 \(T^4\) 的 \(\widehat A=1\)，平坦扭转及对偶保留顶次陈特征 \(3\)，由指标定理得每权 \((3,0)\)。正质量处 \(D^+/\sqrt{\lambda}\) 把两侧相应本征空间等距配对。采用相关的内外手征条件时，一个正手征内部态与其配对给一个四维 Dirac 多重态。颜色和弱维数在四维群迹里再乘一次。 [Atiyah–Singer 指标定理](https://doi.org/10.2307/1970715) · [原模型的内外手征与重数约定](ch39-three-chiral-vectorlike-resonance-extension.md#线共轭和原三代)

曲率块的最低正**质量比**记为 \(\Delta\)，即 \(\min\sqrt{\lambda}\)，其中 \(\lambda\) 是无量纲 \((D/(2\pi))^2\) 的正本征值。在固定 \(A\)、全部平坦扭转的紧参数环面、有限自旋结构与上述表示上，\(\Delta>0\)。可直接在 \(S^-\) 上用协变 Laplace 算子的最低本征值证明。局部用平坦角色的实提升识别同一 Sobolev 域，系数平滑变化。最低本征值由闭二次型的 min–max 连续性取得，参数换提升时算子作酉共轭，故连续性下降到参数环面。紧致性与逐点无核给严格正最小值，\(D^+\) 把所有 \(S^+\) 正谱送到同一集合。若 \(A\) 也变，只要是一族在局部酉标架中连续的光滑不可约自对偶联络，且参数空间紧，论证照用。全瞬子模空间的退化极限可能使这项论证失效。这里没有计算 \(\Delta\) 的数值下界。

## 平坦谱与轻体希格斯

记 \(M=M_{\rm KK}\) 为共同动量换算，\(m=M\sqrt\lambda\)。周期自旋下一条平坦线的合成相位为 \(a\)，动量 \(n+a\) 的归一化平方质量为

\[
 |n+a|^2_{G_0^{-1}}=\sum_i(n_i+a_i)^2+\bigg(\sum_i(n_i+a_i)\bigg)^2 ,
 \qquad n\in\mathbb Z^4 .
\]

对 \(a=t\ell\)，逐坐标取最近整数，第三、第四坐标的余量可取为相反数，因而坐标和为零，欧氏下界可达。所得范数为 \(\sqrt2\,\|t\|\)，且 \(\|t\|<1/2\) 时最近动量唯一。带荷的味中性体 Higgs 是周期复双重态，\(q_H=3\)，故最低几何动量质量 \(h=M\sqrt2\,\|3d\|=M\sqrt2\,\delta\)。其余 Higgs 自由动量至少为 \(M-h\)。对共振线，将相位和动量同乘 \(\epsilon\)，合成相位变为 \((3k_j+\epsilon q)d\ell\)。于是 \(r_q=\epsilon q=(1,4,-2,-3,-6,0)\)。前三项模三均是 \(1\)，相位离整格至少 \(1/3-(|k_j|+2)\delta\ge1/4\)。后三项分别给 \(m_L=|k_j-1|h,\ m_E=|k_j-2|h,\ m_N=|k_j|h\)。最近动量之外，各共振线轻扇区的其他动量距零至少 \(1-\sqrt2/12\)（以 \(M\) 为单位）。每个非零动量在每个内手征下有两个复旋量，故两份 Dirac 多重态，三条线合计各六份。重数已经覆盖四维狄拉克场的电荷共轭。 [原倒格和 Higgs 几何质量](ch39-rank-five-light-higgs-global-gauge-bound.md)

原生与补偿线上的末两坐标和分别为 \(\pm(x+y)\)（可再乘味符号）。超荷和所有额外绕数都沿 \(\ell\)，故不改变这个和。加任一自旋角色之后，该和到整数的距离至少 \(1/12-1/16-1/30000>1/64\)。由 Cauchy–Schwarz，所有这些动量的质量比 \(>1/(64\sqrt2)>1/128\)。共振线若用了非周期自旋，在前两坐标任一半整时质量比至少 \(1/2\)。若只在末两坐标有半整移位，至少一个坐标离整数 \(1/12\) 或更多。因而条带内三代手征核的结论覆盖全部 16 种自旋结构，低阈值构造使用周期自旋。等式 \(d=1/3\) 的周期自旋边缘上，三条共振线为 \(L,E,N\) 分别增添 \((6,6)\) 成对核。主构造以 \(\delta>0\) 和 \(k_j\notin\{0,1,2\}\) 排除这些额外零模。整个谱中除已列轻层与三代核外，费米子和 Higgs 的质量统一超过或等于 \(M\rho\)，其中 \(\rho=\min(\Delta,1/128)>0\)。输入尺度在相位趋近边缘时可放大，使 \(h\) 落在所需物理窗。

## 三支一圈交点与整数绕数

固定 \(1\,\mathrm{TeV}\) 边界 \(\mu_0\)、\(g=(0.467453,0.63811,1.0583)\)、\(A_i^0=4\pi/g_i^2\)，三支顺序为 \(Y_{\rm GUT},SU(2)_L,SU(3)_c\)。基准含三个手征族和一个轻 Higgs，取 \(b=(41/10,-19/6,-7)\) 的一圈未破缺 SM 跑动。外部规范场使用 SM 零模，其生成元在内谱上逐表示为恒等作用。令 \(t=\log(\mu/\mu_0)\)、\(D=A_2-A_3\)、\(B_{23}=23/6\)，并取

\[
 J=(23/6,-111/10,109/15)\cdot A.
\]

该投影消去 SM 一圈斜率及共同逆耦合。单个 Dirac 多重态的贡献是 \(-2T_i W/(3\pi)\)，其中 \(T(L)=(3/10,1/2,0)\)、\(T(E)=(3/5,0,0)\)。\(W_L,W_E\) 各记三条线的单层曝光平均（每条线的两个自旋重数已计入系数）。暂只保留 \(L,E\)，得到

\[
 D=D^0-\frac{B_{23}}{2\pi}t-\frac{2}{\pi}W_L,\qquad
 J=J^0+\frac{42W_L+46(W_L-W_E)}{5\pi}.
\]

\(D=J=0\) 等价于三线重合，因为 \(J=B_{23}(A_1-A_2)-(109/15)D\)。相同轻质量时，\(L+E\) 的一圈投影仍为正，故原三条短磁线的轻 Higgs 排除与此处不冲突。原排除的每条短磁线只有一个 Dirac 层，此处有两个。 [中心边界表 2](https://arxiv.org/html/2510.01312v2#Sx1.T2) · [原轻 Higgs 投影界](ch39-light-bulk-higgs-native-short-gap.md#规范投影与原短线的两个相位情形)

尖阈值为 \(W(m,t)=[\log(\mu/\max(m,\mu_0))]_+\)。各 \(L,E\) 均开启且高于 \(\mu_0\) 时，设 \(a,b_E\) 分别为三个 \(|k_j-1|,|k_j-2|\) 的几何平均，\(R=b_E/a\)。显式解为

\[
 W_L=-\frac{5\pi J^0}{42}-\frac{23}{21}\log R,\qquad
 t=\frac{2\pi D^0-4W_L}{B_{23}},\qquad
 h=\frac{\mu_0 e^{t-W_L}}{a}.
\]

在相同整数 \(k\) 下，可将 \(h\) 写作 \(C(b_E/a)^{47/21}/a\)，其中 \(C=\mu_0\exp((2\pi D^0-4W_0)/B_{23}-W_0)\)，\(W_0=-5\pi J^0/42\)。在 \(k\le0\) 支上 \(b_E=a+1\)，该式严格随 \(a\) 下降。在 \(k\ge3\) 支上 \(b_E=a-1\)，随 \(a\) 先增后减，转折点 \(a=68/21\)。因此在 \(k\in[3,23]\) 只需比较端点，而 \(k=24\)、\(k=-26\)、\(k=-27\) 分别认证两端的通过与排除。对通过的两支，\(R\in[22/23,29/28]\)，该闭区间端点认证全部质量在 \(2600\) 至 \(3800\,\mathrm{GeV}\)，\(16<t<17\)。这些界对 \(\log R\) 的仿射表达取端点成立。

这项共同整数分类也覆盖尖阈值钳位。若 \(h\le130\,\mathrm{GeV}\)，则 \(|m_L-m_E|\le h\)，从而 \(|W_L-W_E|\le \eta_0=\log(1+130/\mu_0)\)。任一个阈值在 \(\mu_0\) 或以下时，\(W_L\ge t-\eta_0\)。\(D=0\) 又要求 \(t\ge 2\pi D^0/(B_{23}+4)\)，代入给 \(J>0.85\)。任一个阈值在 \(\mu\) 或以上则 \(W_L\le\eta_0\)，有 \(J<0\)。所以在这个仅有 \(L,E\) 的共同整数谱和中心边界下，轻 Higgs 尖阈值交点的允许整数恰为 \(k\le-27\) 或 \(k\ge24\)。\(k=1,2\) 也由钳位排除，且分别给额外无质量 \(L,E\)。选 \(k=32\) 给首页数值和公共 \(A\in(29.400,29.405)\)。混合绕数如 \((31,32,33)\) 也给 \(97<h<98\,\mathrm{GeV}\) 的全开启交点。式中的 \(\mu\) 位于源实验的 \(1\,\mathrm{TeV}\) 至 \(10^{15}\,\mathrm{GeV}\) 窗内，但低于原秩五双重态交点约三个半数量级。

当 \(M\rho>1.3\times10^{10}\,\mathrm{GeV}\) 时，在本证书的交点窗内，所有其余正谱在尖阈值处方中给零增量，以上 \(k=32\) 的解才成为完整谱的精确尖阈值解。\(M\ge10^{16}\,\mathrm{GeV}\) 仍需结合这个依赖 \(\Delta\) 的条件。这里的 \(1\,\mathrm{TeV}\) 输入是固定的 SM 提取中心值。新的实验联合拟合、两圈方程与长程 UV 边界各需自己的验收。 [固定单塔类空处方及其边界 c93ba236](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-spacelike-vacuum-polarization-dirac-thresholds.md)

若要覆盖同表三个独立的 \(1\,\mathrm{TeV}\) 边际区间，可固定 \(k=33\)。\(t,\log(h/\mu_0),A_*\) 都是 \(A_i^0\) 的仿射函数加常数。各 \(A_i^0\) 随 \(g_i\) 单调，八个顶点即覆盖整个盒。区间复算得到 \(16<t<16.42\)、\(70<h/\mathrm{GeV}<127\)、\(28<A_*<31\)，两种轻子均在 \(\mu_0\) 和 \(\mu\) 之间，且 \(\mu<1.4\times10^{10}\,\mathrm{GeV}\)。取 \(M\rho>1.4\times10^{10}\,\mathrm{GeV}\) 并逐输入、逐实际零点定标，得到整个独立输入盒的完整谱尖阈值交点。这个额外量化仍使用源表的边际区间和原匹配处方。 [边际输入的定义](ch39-rank-five-light-higgs-global-gauge-bound.md#投影符号和全盒比较)

## 有限固有时的完整重谱

用共同核 \(W_{\rm pt}(m,t)=\tfrac12\int_{\mu^{-2}}^{\mu_0^{-2}}e^{-s m^2}\,ds/s\)，保持同一固定低能边界和 SM 基线。对 \(k=32\) 在矩形 \(16.31\le t\le16.33,\ 70\le h/\mathrm{GeV}\le76\) 上令 \(F=D+(5/21)J\)。暂只计轻态时有

\[
 F=-\frac{B_{23}}{2\pi}(t-t_{\rm sh})
       +\frac{46}{21\pi}\big[W_L-W_E-\log(30/31)\big].
\]

中括号的绝对值可用 \(m_L^2/(2\mu^2)+e^{-u}/(2u)\) 界住，其中 \(u=(m_E/\mu_0)^2\)。无截止的质量差积分等于 \(\log(m_E/m_L)\)，去掉 \(s<\mu^{-2}\) 的误差由指数差的 Lipschitz 界给出，去掉 \(s>\mu_0^{-2}\) 的误差由 \(E_1(u)\le e^{-u}/u\) 给出。复算在两张 \(t\) 面给 \(F>0.004\)、\(F<-0.004\)。\(W_L\) 逐 \(t\) 增长，使用相同的方括号误差界，可在 \(h=70,76\,\mathrm{GeV}\) 两面分别得到 \(J>0.05\)、\(J<-0.05\)。

归一化时间 \(\tau=sM^2\) 下，曲率块的单内手征正谱热迹等于 \(S^-\) 上协变 Laplace 算子的热迹。酉联络的热核支配给 \(\operatorname{Tr}(e^{-\nabla^*\nabla/(2\pi)^2})\le2r\,\operatorname{Tr}(e^{-\Delta_X/(2\pi)^2})\)，\(\Delta_X\) 取正标量 Laplace 算子。标量迹由 \(G_0^{-1}\succeq I_4\) 和一维高斯和界给 \((1+\sqrt\pi)^4<64\)。平坦费米子及标量线也满足同样的支配，去掉已计入轻谱的层只会降低正迹。在 \(\tau=1\) 用 \(C_{\rm th}=128(r+5)\) 同时界每个多重态的重谱热迹。于 \(\tau\ge1\)，再乘 \(e^{-(\tau-1)\rho^2}\) 即得重谱包络。取 \(\mu_+=1.3\times10^{10}\,\mathrm{GeV}\)、\(a_*=(M_{\min}/\mu_+)^2\ge1\)。对每个 \(M\ge M_{\min}\)，整座被省略的物质重塔（包括体 Higgs 的重标量层）对任一 \(A_i\) 的增量绝对值不超过

\[
 \frac{C_{\rm th}}{2a_*\rho^2}\,e^{-(a_*-1)\rho^2}.
\]

积分中用 \(1/\tau\le1/a_*\)，Dirac 的总 \(\sum T_i=2\)，复标量的 \(b_i=T_i/3\) 且 \(T_i\le1/2\)，两类权重系数和小于一。选择 \(M_{\min}\) 使该界 \(<10^{-4}\)，则 \(|J_{\rm heavy}|<(111/5)10^{-4}\) 及 \(|F_{\rm heavy}|<(2+111/21)10^{-4}\)。故四面严格符号保持。固定实际零点相位，将 \(M\) 随 \(h\) 变为 \(h/(\sqrt2\delta)\)，只要矩形最小 \(h\) 所需的 \(M\) 已超过 \(M_{\min}\)，Poincaré–Miranda 定理给公共零点。该窗内 \(A_3=A_3^0+7t/(2\pi)\) 加一个小于 \(10^{-4}\) 的重谱修正，故三支公共值为正。重谱余量的存在性界来自积分下端起的指数尾。瞬子谱的数值未知使物理 \(M_{\min}\) 仍未知。 [原固定固有时窗](ch39-three-chiral-vectorlike-resonance-extension.md#完整塔的有理相位盒) · [热核支配，Hess–Schrader–Uhlenbrock](https://doi.org/10.1215/S0012-7094-77-04443-X)

有限固有时核的重尾指数衰减。类空极化核的重尾则为幂次，在四维内塔上应按整塔相对谱选择 UV 减除和局域项。c93ba236 的单塔界使用该文件特定的共同减除，给的是不同曲率块和阈值处方。此处的交点计算有明确的尖阈值或有限固有时适用域，扩展后的类空交点未认证。 [c93ba236 的整塔相对谱收敛条件](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-spacelike-vacuum-polarization-dirac-thresholds.md#同一参考谱与相对极化的收敛)

## 实际零点、尺度量词及编号界

原钟为 \(z(\gamma)=\gamma(s_1,s_2)\bmod1\)，\(2\pi(s_1,s_2)=(\theta_{724}-\theta_{244},\theta_{804}-\theta_{244})\)，\(\theta_j=\arccos(1-j/1734)\)。按正非平凡零点纵坐标、计解析重数的双钟无条件 Haar 等分布。该结论来自逐字符的 Landau 公式和临界线偏移计数界。整数换坐标 \((x,y)\mapsto(d,y)\) 保持 Haar 测度。若 \(I\) 是条带中 \(d\) 的开区间，长度 \(w>0\)，且 \(y\in(1/8-1/32,1/8+1/32)\)，该盒命中的自然密度为 \(w/16\)。 [实际纵坐标的逐字符证明](ch39-actual-zero-native-gauge-threshold-resonance-density.md#haar-面积就是实际编号密度) · [Ford–Zaharescu](https://arxiv.org/pdf/math/0405459v2)

可以认证一枚相位见证。对精确十进制端点 \(144299.37437700\) 和 \(144299.37437702\)，FLINT 的全临界带计重接口分别给 \(207654\) 和 \(207655\)。端点计数差为一，闭窗内唯一的一枚是第 \(207655\) 枚。将整个高度区间送入双钟，得到 \(0.000053911<\delta<0.000053913\)、\(0.12179086<y<0.12179088\)。它命中上述条带的内部。以该相位和 \(h_{\rm sh}\) 定标，\(M\) 约为 \(1.28\times10^6\,\mathrm{GeV}\)，低于完整交点所用标尺下界。这枚零点作为相位与联络构造的有限见证。 [1b3e0270e 的计重方法与接口](https://github.com/the-omega-institute/trureturing-experiments/blob/1b3e0270eb3f6a1be71e541f719614968c5e8491/experiments/ch39-omega-research/replay/ch39-first-zero-holdout-finite-arithmetic.md#零点身份和有理输入)

- 给定任何有限标尺下界 \(B>0\)，选 \(0<\delta<\min(10^{-4},h_{\rm sh}/(\sqrt2\max(B,M_{\min})))\) 的开条带。无穷多实际 \(\gamma_n\) 命中，每枚都可取精确的 \(M=h_{\rm sh}/(\sqrt2\delta_n)\ge\max(B,M_{\min})\) 得尖阈值交点。有限固有时使用 \(70\,\mathrm{GeV}\) 替换上式的 \(h_{\rm sh}\)，再对每枚命中零点在连续标尺窗上求根。这是 \(\forall B\ \exists^\infty n\ \exists M\ge B\)。
- 预先固定足够大的有限 \(M\) 时，可把 \(d\) 夹进任意窄的 \(h\) 目标区间 \((h_1,h_2)\) 所给条带，宽度 \(w=(h_2-h_1)/(3\sqrt2 M)\)。于是对每个 \(\varepsilon>0\)，以尖阈值解的 \(t_{\rm sh}\) 固定能量，缩窄以 \(h_{\rm sh}\) 为中心的条带即可让无穷多实际零点的三支极差小于 \(\varepsilon\)。每个预设 \(M\) 上的密度随 \(1/M\) 缩放。固定 \(M\) 的精确尖阈值相交要求等式 \(\delta_n=h_{\rm sh}/(\sqrt2 M)\)，从而可有精确命中的 \(M\) 至多可数。有限固有时的余量也随 \(M\) 增大一致趋零，但固定标尺时要达到任意精度还需单独验证完整函数。
- 对下面的条件编号界，任取 \(0<w\le10^{-4}\) 的上述 \(d\) 开区间。令 \(v_0=s_2-s_1\)。复算得 \(1/125<v_0<1/100\)、\(0<s_2<3/40\)，以及 \(p=7402,\ q_0=881,\ \gcd(p,q_0)=1,\ |q_0s_2/v_0-p|<1/q_0\)。从任意高度 \(B+w/2\) 以后取首次 \(d\) 到区间中心的高度，再每隔 \(1/v_0\) 取一点，共 \(q_0\) 点。对应 \(y\) 角是步长 \(s_2/v_0\) 的旋转。比较 \(p/q_0\) 等分格，可使某个中心 \(y\) 与 \(1/8\) 的圆周距严格小于 \(3/(2q_0)\)。围绕该高度取长度 \(w\) 的窗，两坐标漂移分别至多 \(v_0 w/2,s_2w/2\)，故整个窗在盒内，且窗落在 \([B,B+110126)\) 内。

为把最后的连续高度窗变成实际零点短窗，沿用 Simonič 在 RH 下的 \(|S(T)|\) 界和 Brent–Platt–Trudgian 的 \(1/(150T)\) 余量。取 \(K_{\rm RH}=\lceil100/w\rceil\)、\(U=2^{2^{K_{\rm RH}}}\)。对 \(T\ge U\) 有 \(\log T>32\)、\(\log\log T>K_{\rm RH}/2\) 及 \(T>100/w\)。右连续 \(N(T)\) 的计数主项导数大于 \((15/112)\log T\)，而 \(\log(T+w)\le(1+1/32)\log T\)。由两个端点的误差得

\[
 N(T+w)-N(T)>
 \left[\frac{15}{112}-\frac{24}{25}(2+1/32)\frac{2}{100}
                          -\frac1{7500}\right]w\log T
 =\frac{19907}{210000}\,w\log T>0.
\]

取 \(B=U\) 得命中高度低于 \(2U\)。同一个显式计数界给 \(N(2U)<2U\log(2U)<U^2\)，所以 RH 条件下至少一个实际命中编号满足 \(n<2^{2^{K_{\rm RH}+1}}\)。例如可复算纯相位盒 \(10^{-5}<\delta<2\cdot10^{-5}\)，\(w=1/300000\)，其条件编号界是 \(2^{2^{30000001}}\)。该示例只认证相位命中。要使编号界同属可交点的物理条带，\(w\) 必须按上面已确认的尺度和谱隙条件确定。满足完整交点标尺条件的具体编号仍未定位。 [既有序号证书与端点计数](ch39-actual-resonance-ordinal-bound.md) · [Simonič，推论 1](https://arxiv.org/pdf/2010.13307v2) · [Brent–Platt–Trudgian，引理 2](https://arxiv.org/pdf/2009.13791)

## Higgs、外部物质及原四问

\(h\) 是味中性周期体标量的内协变动量产生的正质量尺度。最低层的树级二次系数还含外加标量势的二次项。若要求这一层发生电弱破缺，树级单双重态模型须给出净负二次系数。破缺相的极点质量还取决于四次项、波函数与自能。\(h<130\,\mathrm{GeV}\) 只满足源模型的几何约束。乘积规范群 \(G_6\times SU(r+5)_F\) 的弱中心仍在整个伴随上平凡，故纯联络的伴随涨落无法给 \(q=3\) 的弱双重态。这里的体 Higgs 和外部相关手征物质都是显式的场表输入。选用味中性 Yukawa 顶角时，\(L H^\dagger E\) 上三个最轻平坦动量允许守恒，因为三个 \(\ell\) 系数恰为 \((k-1)3d,(2-k)3d,-3d\)，各最近整数提升也相加为零。顶角大小、破缺后轻重混合、物质圈对平坦角及半径势的回馈未由普通 Yang–Mills 确定。 [1b3e0270e 的伴随弱中心障碍](https://github.com/the-omega-institute/trureturing-experiments/blob/1b3e0270eb3f6a1be71e541f719614968c5e8491/experiments/ch39-omega-research/replay/ch39-rank-five-higgs-adjoint-representation.md)

完整味稳定群包含对 \(E\) 作相位 \(t_F I_r\)、同时用补偿线吸收 \(t_F^{-r}\) 的连续味圆。三条同角色的线还给一个酉三重块，在不同绕数的一般相位上可分裂。三个手征族的味荷为 \(\epsilon\)。以 \(2T(\mathbf2)=1\) 计，轻谱的 \(SU(2)_L^2 U(1)_F\) 混合反常为 \(3(3+1)=12\)。每个有味不变质量的正谱 Dirac 对在该迹中自行相消。若把完整味群当作外部四维规范动力学，需加入反常匹配或改变场表，且新增带荷场须重新纳入阈值。若推广到含体规范塔的模型，规范层及其匹配也需计入。此处三支计算仅使用外部 SM 规范零模。轻场味荷是 \(X=3B+L\)。带色和弱收缩的 \(H(d^cL)^3\) 有 \((\Delta B,\Delta L)=(-1,3)\)，超荷和 \(X\) 都为零。三代可提供非零 Grassmann 收缩，故这个味稳定子不能给一般的 \(|\Delta B|=1\) 禁戒，也未决定 Wilson 系数或质子寿命。 [局域混合反常与十维收缩](ch39-rank-five-baryon-flavor-anomaly.md#5-汤川与重子算符) · [书中重子三重性](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch09-proton-stability-and-baryon-triality.md)

原四问仍开放，分别涉及同一主联络给出的规范阈值与极点希格斯、相互作用格点三代、汤川与质子选择定则、洛伦兹引力与尺度。 [原书 §33.9](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [《Omega 统一》四问总账](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md)

## 复算

在本目录运行，使用 Python 3 与 python-flint 0.9.0。脚本固定具名源证书的 SHA-256，以分数和单线程 192 位 Arb 核对群迹、整格相位界、共同整数的端点、尖阈值质量、固有时四面符号及 RH 条件编号界的有理常数。解析部分给出稳定性、谱隙存在与相位密度。输出记录相位见证 phase_witness_ordinal 为 207655 和待定位的 crossing_witness_ordinal 为 null。\(\Delta\) 保留为未知正数。 [复算程序](ch39-self-dual-flat-flavor-bulk-higgs-crossing.py)

~~~sh
python3 -B ch39-self-dual-flat-flavor-bulk-higgs-crossing.py
~~~

本次复算退出码为 0。输出给出尖阈值交点 12230991504.166… GeV、有限固有时的 70 至 76 GeV 几何质量窗和 RH 条件旋转块宽 110126。
