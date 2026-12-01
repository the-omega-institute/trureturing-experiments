# 秩五交汇的费米子一圈半径势

在原周期自旋、固定标记和固定全部无量纲和乐的秩五扩展上，每个标准模型分量的单内手征热迹有 $t^2$ 系数 $-29/(40\sqrt5\,\pi^2)$。对应正谱 $\zeta(-2)=-29/(20\sqrt5\,\pi^2)$。在固定外部度量、$M_{\rm KK}=1/R$ 的单位下，费米子的一圈势含 $+29M_{\rm KK}^4\log(M_{\rm KK}^2/\mu_R^2)/(320\sqrt5\,\pi^4)$ 每分量。单独保留这种尺度依赖时，任何给定的有限四次曲率归一化都产生一个严格径向极小值。谱决定对数斜率，有限 $F^4$ 耦合决定极小值落在哪里。

## 标记、度量和完整内谱

沿用周期一坐标、取向 $dx^1\wedge dx^2\wedge dx^3\wedge dx^4$、$G_0=I_4-J_4/5$ 和周期自旋。取 $G_R=R^2G_0$，其中 $R$ 是长度标尺，坐标圈长度为 $R\sqrt{4/5}$。源阈值计算使用 $m=M\sqrt{D_{\rm int}^2}$、$M_{\rm KK}=2\pi M$。因此在此伸缩中 $M=1/(2\pi R)$，$P=D_{\rm int}^2/(4\pi^2)$ 是无量纲平方算子，$m^2=R^{-2}\lambda(P)$，$t=s/R^2$，$s$ 为物理固有时。五条味线的通量为 $(u,v,w,u,-u)$，其中 $u=e^{12}$、$v=\sqrt5\,\star_{G_0}u$、$w=-u-v$。线曲率为 $-2\pi i$ 乘通量。基本与对偶同时反转一条线上的全部磁场，超荷读到源文指定的平坦短线角色。三个短线各有自己的自由动量移位，其中两条含固定六阶扭转。每一分量取源文指定的单份手征塔，保持外部 SM 未破缺并使用最小耦合。 [秩五谱与周期自旋，b4268aef](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [后续实验树，c93ba236](https://github.com/the-omega-institute/trureturing-experiments/tree/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay) · [单位与短线 Poisson 公式](ch39-global-finite-energy-dirac-threshold-window.md#精确热谱和投影)

记 $K_\pm(t)=\operatorname{Tr}_{S^\pm}e^{-tP}$，先保留零模。在秩二线的零平面上，$H$ 是整周期基的 Gram 矩阵，$a$ 是合成和乐。短线 $H_u=\frac15\left(\begin{smallmatrix}4&-1\\-1&4\end{smallmatrix}\right)$，长线 $H_v=\left(\begin{smallmatrix}2&3\\3&6\end{smallmatrix}\right)$。两类磁商的绝对度数均为一。短线由 $u(E_1,E_2)=1$ 给出，长线的整通量系数最大公因数为一，且零格是饱和子格。每个自由动量扇区的一份磁基态和两份正磁层激发给出两个手征各自的热迹

$$
K_\pm^{\rm rk\,2}(t,a)
=\Theta_{H,a}(t)\left(1+2\sum_{j\ge1}e^{-2k jt}\right)
=\Theta_{H,a}(t)\coth(kt),
\qquad
\Theta_{H,a}(t)=\sum_{n\in\mathbb Z^2}e^{-tH^{-1}[n+a]} .
$$

步长 $2k$ 在短线上为 $\sqrt3/\pi$，长线上为 $\sqrt{15}/\pi$。磁场反号交换横向两个自旋标签，固定四维内手征仍各有一份基态。Poisson 求和给

$$
\Theta_{H,a}(t)=\frac{\pi\sqrt{\det H}}{t}
\sum_{\ell\in\mathbb Z^2}e^{-\pi^2H[\ell]/t}\,e^{2\pi i\ell\cdot a}.
$$

因此秩二线的局域项由 $C\coth(kt)/t$ 给出，$C=\pi\sqrt{\det H}$。长短线的 $C/k$ 均为 $2\pi^2/\sqrt5$，因为 $\det H_u=3/5$、$\det H_v=3$。 [零格、磁简并与倒格](ch39-hypercharge-from-native-short-flavor-line.md#两枚实际零点的首-landau-层以下谱) · [两种 Gram 和满秩指标](ch39-real-zero-clock-flat-twists-three-chiral-modes.md#用零平面完整-gram-矩阵求精确最坏谱隙)

满秩线的两个正交磁场同号，绝对值在通量单位下为 $\sqrt3,\sqrt{15}$，而 $\int w\wedge w/2=3$。两组振子的每个轨道层有三重简并。平坦张量积只改变磁平移实现，保持振子谱与简并。令 $k_1=\sqrt3/(2\pi)$、$k_2=\sqrt{15}/(2\pi)$，$r_i=e^{-2k_it}$。正手征中，磁自旋位移是 $(0,0)$ 和 $(1,1)$，负手征中是 $(1,0)$ 和 $(0,1)$。乘轨道热和 $3/((1-r_1)(1-r_2))$ 得

$$
K_\pm^{w}(t)
=\frac32\bigl(\coth(k_1t)\coth(k_2t)\pm1\bigr).
$$

两个磁场同时反号只互换同一个手征里的两种自旋配置。恒差 $K_+^w-K_-^w=3$ 等于指标。更一般地，在每个 $\lambda>0$ 上，$\lambda^{-1/2}D_{\rm int}/(2\pi)$ 是两个内手征本征空间间的酉同构。每个这样的配对给一个四维复 Dirac 场。源交汇盒和所有实际正高度上，秩二线都没有零模，满秩线给三个四维 Weyl 零模每分量。在盒外的恰共振相位，秩二线可能添零模，以下局域系数仍适用。 [磁场配方平方和指标](ch39-real-zero-clock-flat-twists-three-chiral-modes.md#磁零平面与手征计数) · [秩五配对和全相位盒](ch39-three-chiral-vectorlike-resonance-extension.md#线共轭和原三代)

## $t^2$ 系数和费米子对数

用 $x\coth x=1+x^2/3-x^4/45+O(x^6)$。秩二线的 $t^2$ 系数是 $-Ck^3/45$。满秩线的系数是

$$
\frac{3}{2k_1k_2}
\left(\frac{k_1^2k_2^2}{9}-\frac{k_1^4+k_2^4}{45}\right)
=-\frac{1}{40\sqrt5\,\pi^2}.
$$

三条短线各给 $-1/(40\sqrt5\,\pi^2)$，长线给 $-25/(40\sqrt5\,\pi^2)$。五线求和，在任一内手征得到

$$
K_\pm(t)=\frac{10\pi^2}{\sqrt5\,t^2}+
\frac{7}{\sqrt5}\pm\frac32-
\frac{29}{40\sqrt5\,\pi^2}t^2+O(t^4).
$$

把零模减去只改常数项。记 $\zeta_P(z)=\sum_{\lambda>0}\lambda^{-z}$ 为**每个 Dirac 配对计一次**的谱 ζ 函数。用减零后的热迹作 Mellin 变换，在 $z=-2$ 附近，$t^2$ 项给积分的极点 $a_{t^2}/(z+2)$，且 $1/\Gamma(z)=2(z+2)+O((z+2)^2)$。于是

$$
\zeta_P(-2)=2a_{t^2}=-\frac{29}{20\sqrt5\,\pi^2}.
$$

全内自旋 $S^+\oplus S^-$ 的两个系数各加倍。若沿用周期一参考度量上的未归一 $D_{\rm int}^2=4\pi^2P$，则单手征的 $\zeta_{D_{\rm int}^2}(-2)=-116\pi^2/(5\sqrt5)$。物理 $G_R$ 上的 $\zeta_{D_R^2}(-2)$ 则为 $M_{\rm KK}^4\zeta_P(-2)$。

四维复 Dirac 行列式每个正质量给欧氏真空势 $-2\int d^4p/(2\pi)^4\,\log(p^2+m^2)$。四分量 Dirac 矩阵的行列式是 $(p^2+m^2)^2$，Grassmann 积分给有效作用的负号。对 $m^2$ 求导、作维数减除再积分，给出 $-m^4[\log(m^2/\mu_R^2)-3/2]/(16\pi^2)$。因而固定外部度量的单分量结果可写成

$$
V_{J,f}= M_{\rm KK}^4
\left[A_{\rm det}(a)+B_1\log\!\left(\frac{M_{\rm KK}^2}{\mu_R^2}\right)\right],
\qquad B_1=-\frac{\zeta_P(-2)}{16\pi^2}
=\frac{29}{320\sqrt5\,\pi^4}=0.000416067244463\ldots>0 .
$$

例如按上式逐质量减除后用谱 ζ 延拓，$A_{\rm det}=[\zeta_P'(-2)+(3/2)\zeta_P(-2)]/(16\pi^2)$。这给出一种有限部分处方。采用全内迹也可用 $+1/(16\pi^2)\int_0^\infty ds\,s^{-3}(K_++K_-)$ 表示未减除的费米子势。每个正谱配对出现两次，每个零模 Weyl 出现一次。三枚质量为零的 Weyl 场在平直四维的维数减除中没有质量对数。物理 SM 的总势要按弱和色乘数 $(6,3,3,2,1)$ 对 $(Q,u^c,d^c,L,e^c)$ 求和。源文七权的表把颜色合在表示内。最小 SM 给 $B=15B_1=0.00624100866695\ldots$，若另有一份同处方的 $N^c$ 则给 $16B_1$。三个手征家族来自同一座内塔的指标，无须再乘三。

## 和乐的有限差与局域反项

当两个背景只改变平坦数据且其余条件相同，用未减零的热迹可直接算和乐 Casimir 差

$$
\frac{V_{J,f}(a)-V_{J,f}(a_0)}{M_{\rm KK}^4}
=\frac1{8\pi^2}\int_0^\infty \frac{dt}{t^3}
\bigl(K_+(t,a)-K_+(t,a_0)\bigr)
$$

每个 SM 分量各算一次。满秩项相消，秩二项的 Poisson 零频相消，剩余项在 $t\downarrow0$ 指数衰减。大 $t$ 热迹有界，积分连恰共振相位也收敛。用未减零的迹保持两个背景相同的紫外相减，即使它们的零模维数不同。两点间的差固定了 $A_{\rm det}$ 的相位依赖，加在同一通量背景上的有限局域项在该差中消去。相位固定时，差势只有整体 $M_{\rm KK}^4$ 幂次。 [Poisson 零频与相位差](ch39-global-finite-energy-dirac-threshold-window.md#磁基态在有限窗内的直接上界)

绝对势的 UV 系数来自局域磁曲率。在 $G_R$ 的正交框架中令 $b_1,b_2$ 为实曲率的两个磁场强度，涵盖秩二时的 $b_2=0$。每线的物理 $s^2$ 热密度系数为

$$
\frac{2}{(4\pi)^2}
\left(\frac{b_1^2b_2^2}{9}-\frac{b_1^4+b_2^4}{45}\right)
=\frac{2}{45(4\pi)^2}\bigl[7b_1^2b_2^2-(b_1^2+b_2^2)^2\bigr].
$$

积分体积 $R^4/\sqrt5$ 并代入 $b_i=2\pi s_i/R^2$，得到上述 $M_{\rm KK}^4 a_{t^2}$。四维外部动量热迹带 $s^{-2}$，所以该项在乘积八维行列式中产生 $\int ds/s$。所需局域减除是相应四次曲率不变量的线性组合。即使只允许局域规范不变项，独立的有限 $\operatorname{tr}[(\mathcal F_{ab}\mathcal F^{ab})^2]$ 在五线背景上有非零积分，按 $R^{-4}$ 缩放。于是势的常数系数 $A=A_{\rm det}+A_{\rm loc}$ 有自由的有限归一化。固定 $R$ 时一圈 $\mu_R$ 独立性要求 $dA/d\log\mu_R=2B$。换减除点并随之运行 $A$ 保持同一个物理尺度。选定某个 $\mu_R$ 并任意置零有限耦合等于另加匹配条件。

源作用在相同标记路径上取 $B_F=17I+C^2$，五线权重 $66,26,17,66,66$，逐点应力抵消 $3\cdot66-5\cdot26-4\cdot17=0$。同倍率缩放保持 Wilson 读数和这条等式。固定外部度量时，内部二次 Yang–Mills 积分有 $R^4 R^{-4}=1$ 的尺度因子，径向力为零，绝对能量仍进入重力方程。若把模型扩为乘积局域有效作用，八维宇宙学项给 $c_\Lambda R^4$，内部 Einstein 项在平坦半径切片上为零，外部 Einstein 项的系数正比于 $R^4$ 并参与框架选择，二次 YM 项贡献常数。相应地，平直乘积上的一圈切断发散中，取两内手征的平均热迹，物理 $s^{-2}$ 项随 $R^4$ 缩放，$s^0$ 项随 $R^0$ 缩放。Einstein 项须从带度量曲率的热迹检验。这些局域项的有限系数各需物理条件。原味作用给出的只是指定的二次动能，四次曲率有限系数仍独立。 [源经典作用与适用范围](ch39-three-chiral-vectorlike-resonance-extension.md#经典作用与适用范围) · [Wilson 路径固定时的度量变分](ch39-native-plaquette-finite-wilson-flavor-kinetic.md#最低次标量转移和度量变分)

## 驻点、框架和匹配区间

先固定外部乘积度量，只保留径向有力的费米子一圈项与同幂次的有限 $F^4$ 项，记 $L(R)=A+B\log(1/(R^2\mu_R^2))$。常数项在此变分可以任取。由 $dL/d\log R=-2B$，$V_J=R^{-4}L$ 的唯一驻点满足 $L_*=-B/2$，并有

$$
R_*=\mu_R^{-1}\exp\!\left(\frac{A}{2B}+\frac14\right),\qquad
M_{{\rm KK},*}=\mu_R\exp\!\left(-\frac{A}{2B}-\frac14\right),
\qquad
V_J''(R_*)=\frac{8B}{R_*^6}.
$$

在这一截断势中它是严格极小值，关于 $\log R$ 的二阶导数为 $8B/R_*^4$。该项在驻点的势值为 $-B/(2R_*^4)$，其上的完整真空能仍取决于独立项。式中的 $M_{{\rm KK},*}$ 在一圈下为重整化群不变量，数值随匹配后的有限 $A$ 改变。在固定相位、给定减除单位 $\mu_R$ 时，驻点落在源交汇质量窗的充要条件为

$$
2\log\frac{\mu_R}{3\cdot10^{16}\,{\rm GeV}}-\frac12
\ \le\ \frac{A}{B}\ \le\
2\log\frac{\mu_R}{10^{16}\,{\rm GeV}}-\frac12 .
$$

例如取 $\mu_R=10^{16}\,\mathrm{GeV}$，区间为 $[-2.697224577336\ldots,-0.5]$，宽度 $2\log3$。源证书对相位盒内每个实际高度分别允许尖阈值或有限固有时的一圈交点，交汇能量约 $5.0018\times10^{13}\,\mathrm{GeV}$。精确共同匹配须把该相位和该阈值处方的某个共同 KK 标尺 $M_{\rm cr}$ 代入 $A/B=2\log(\mu_R/M_{\rm cr})-1/2$。窗口只检验量级。独立 $F^4$ 条件、相位稳定性及其他场的势未在交点证书中给出。 [源相位盒、整塔阈值和交点](ch39-three-chiral-vectorlike-resonance-extension.md#完整塔的有理相位盒)

若另假定标准八维 Einstein 动能并要求四维 Planck 系数固定，设 $x=R/R_0$，则 $g_E=x^4g_J$，$m_E=x^{-2}m_J$，而同一已匹配作用在常半径上有 $V_E=x^{-8}V_J$。保持上述乘积框架的匹配数据时，$V_E=R_0^8R^{-12}L(R)$ 的截断驻点为

$$
R_{*,E}=\mu_R^{-1}\exp\!\left(\frac A{2B}+\frac1{12}\right),\qquad
\left.\frac{d^2 V_E}{d(\log R)^2}\right|_{*,E}
=24B R_0^8/R_{*,E}^{12}>0 .
$$

此处 $\mu_R$ 仍指乘积框架匹配单位。用爱因斯坦框架能量书写同一对数时，减除单位要一起变为 $x^{-2}\mu_R$。如改在固定的爱因斯坦框架减除点表达，必须连同匹配项的相应变化保留同一个作用。一般局域势中，宇宙学项和二次 YM 项此时分别按 $R^{-4}$ 和 $R^{-8}$ 缩放，会进入径向方程。具体地，取乘积势 $V_J=c_\Lambda R^4+c_{\rm YM}+R^{-4}L$，则爱因斯坦框架驻点方程为

$$
-4c_\Lambda R^4-8c_{\rm YM}+R^{-4}(-12L-2B)=0 .
$$

所以截断驻点及其曲率需要验证其余势项、半径动能和适用能窗。若还要求平直的四维外部度量，须同时满足完整势为零。保持原框架的交点质量窗也须保持四维边界输入的单位。费米子对数项的正系数在给定匹配后可以稳定一个半径，绝对标尺仍由 $F^4$ 有限耦合相对外部基准的匹配决定。环面形状、和乐、其他场、外部 Einstein 方程及量子联络首变分都在单方向检验之外。

## 与既有证书的范围

三零模的共形迹反常证书用 $a,c,b$ 检验四维曲面乘积的曲率方程。此处的对数来自完整带磁曲率内塔的短固有时，外部取平直时仍存在。连续长度实验给出保持其参考平均体积所需的裸体积系数界 $\Lambda_{\rm bare}\ell_{\rm P}^2>2.6\times10^{-11}$，其积分测度与作用输入和这里的内塔行列式各自独立。它不提供 $A_{\rm loc}$ 的匹配值。四问的无拟合账本仍为 $0/4$，本计算给定了扩展模型的一项一圈谱系数与条件径向极值。 [三零模迹证书](ch39-three-mode-conformal-anomaly.md) · [微观体积复算](ch39-cosmological-volume-scale.py) · [原书四问](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)

在 replay 目录用 Python 和现有 python-flint 运行复算。脚本核对所读源文件的 SHA-256，复用原交汇证书的相位与通量检查，从标记度量算磁强度和两个零格 Gram，从有理截断级数导出热系数，再用 192 位 Arb 检查对数系数包围和质量窗端点。 [复算脚本](ch39-rank-five-radion-scale-anomaly.py)

~~~sh
python3 -B ch39-rank-five-radion-scale-anomaly.py
~~~
