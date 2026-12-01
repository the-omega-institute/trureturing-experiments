# 首零点类空标定与后 256 枚零点的整塔检验

固定 \(1\,\mathrm{TeV}\) 的中心边界、周期自旋和首零点绕数 \((905759,-726773)\)。在一圈类空真空极化模型中，第 1 枚零点有相对交点。一个共用标尺 \(M_{\rm KK}\in(8.38,8.42)\times10^{15}\,\mathrm{GeV}\) 使两项独立逆耦合差同在 \(Q\in(5.0012015,5.0023712)\times10^{13}\,\mathrm{GeV}\) 归零。在整个闭尺度区间，按重数编号第 2 至 257 枚的每一枚、闭能窗 \([4.9,5.1]\times10^{13}\,\mathrm{GeV}\) 的每个 \(Q\)，逆耦合极差均 **严格大于 \(4.28790\)**。把类空核直接用在原先的尖阈值标尺上，首枚在同一能窗也失去交点，留出极差严格大于 \(4.44259\)。这里的重标定只使用首枚，所有谱层与所有留出零点共用一个 \(M_{\rm KK}\)。[同平坦路由与尖阈值计分 279102972](https://github.com/the-omega-institute/trureturing-experiments/blob/27910297215c74dc243528c5c6d6a79da0f8caeb/experiments/ch39-omega-research/replay/ch39-first-zero-winding-holdout-score.md) · [类空匹配与紫外约定 430686b8d](https://github.com/the-omega-institute/trureturing-experiments/blob/430686b8d/experiments/ch39-omega-research/replay/ch39-spacelike-rank-five-relative-crossing.md)

## 固定几何、边界与核

设 \(\theta_d=\arccos(1-d/1734)\)，两个钟角是 \((x,y)=\gamma(\theta_{724}-\theta_{244},\theta_{804}-\theta_{244})/(2\pi)\pmod 1\) 的 \([0,1)\) 代表元。令 \(d=x-y\)，\(\eta\in(-1/2,1/2)\) 是 \(905759x-726773y\) 的代表元。按 \((Q_{\rm quark},u^c,d^c,L,e^c)\) 排列，\(q_r=6Y_r=(1,-4,2,-3,6)\)，\(\epsilon_r=(+1,-1,-1,+1,-1)\)。两种短线平坦部分 \(f\) 为
\[
 f_{\rm u}=(x,y),\qquad f_{\rm add}=(3d+\eta,-3d+\eta),\qquad
 a_{f,r}=\epsilon_r f+q_r d(1,-1).
\]
原短线计一次。新增两条曲率相反而平坦部分相同，交换横向手征后正谱相同，因此 \(f_{\rm add}\) 计两次。关闭超荷角色的同源参考用 \(a^0_{f,r}=\epsilon_r f\)，反转味符号保持整谱。原满秩线上的行列式补偿由磁平移吸收，长线的超荷角色在零格上消失，两条线都逐层给出等谱完整家族，系数对三支相同。满秩线的三个净手征族计入标准模型基线。这个路由取自计分的同平坦补全，原秩五构造提供磁谱、简并和边界方程。[原秩五构造 b4268aef](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [原秩五程序](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py) · [同平坦联络补全](https://github.com/the-omega-institute/trureturing-experiments/blob/27910297215c74dc243528c5c6d6a79da0f8caeb/experiments/ch39-omega-research/replay/ch39-first-zero-traceless-flat-completion.md)

短线的质量平方以 \(M_{\rm KK}^2\) 为单位为 \(\lambda=G[n+a]+jh\)，其中
\[
 G=\tfrac13\begin{pmatrix}4&1\\1&4\end{pmatrix},\quad
 H=G^{-1},\quad h=\sqrt3/\pi,\quad n\in\mathbb Z^2,\ j\ge0.
\]
每个 \(n\) 的 \(j=0\) 层计一个 Dirac 场，\(j\ge1\) 层计两个。取两个坐标的中心代表元后，将 \(n=0,j=0\) 的 \(\lambda_{f,r}=G[a_{f,r}]\) 提出。其余动量及磁激发进入整塔余项。首枚新增 \(L\) 的角是 \((\eta,\eta)\)，两质量均为 \(M_{\rm KK}\sqrt{10/3}|\eta_1|\)。在首枚，其余短线显式提出的带荷层有 \(\lambda>0.03\)。[短线谱和重数](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-spacelike-vacuum-polarization-dirac-thresholds.md#同一参考谱与相对极化的收敛)

在 \(Q_0=1000\,\mathrm{GeV}\) 直接规定 \(A_i^0=4\pi/g_i^2\)，\(g=(0.467453,0.63811,1.0583)\)，采用 GUT 归一化的 \(g_1\) 和无质量标准模型系数 \(b=(41/10,-19/6,-7)\)。单层给 \(\Delta A_i=-T_iS_m/(3\pi)\)，其中 \(X\in[0,1]\) 密度为 \(6x(1-x)\)，\(u=X(1-X)\)，且
\[
 S_m(Q)=\mathbb E\log\frac{m^2+uQ^2}{m^2+uQ_0^2}.
\]
对 \(Q\ge Q_0\)，\(S_m\) 非负、随 \(Q\) 增、随 \(m\) 减，且 \(S_m\le(Q^2-Q_0^2)/(5m^2)\)。以 \(\delta=(Q^2-Q_0^2)/M_{\rm KK}^2\) 记窗口长度，\(S_m=\int_0^\infty W(\tau)e^{-\tau\lambda}\,d\tau/\tau\)，其中 \(W=\mathbb E(e^{-\tau uQ_0^2/M_{\rm KK}^2}-e^{-\tau uQ^2/M_{\rm KK}^2})\) 满足 \(0\le W/\tau\le\delta/5\)。模型边界采用文献中心值作为给定读数，含附加物质的实验重提取与完整 \(\overline{\rm MS}\)-MOM 转换仍需外部匹配。[核、归一化与方案匹配 c93ba236](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-spacelike-vacuum-polarization-dirac-thresholds.md#1-tev-减法与方案匹配) · [中心输入表 2](https://arxiv.org/html/2510.01312v2#Sx1.T2)

## 整塔余项

对逆耦合线性组合 \(P\)，令 \(w_r=P\cdot T(r)\)，其中 \(T(r)\) 包括旁观群维数。每条线有 \(\sum_r w_r=0\)。在同一个无量纲固有时下限处先相减，任一短线的关闭超荷参考因等谱而消失，长线和满秩线的贡献也消失。带超荷热迹
\[
 K_a(\tau)=\coth(h\tau/2)\sum_{n\in\mathbb Z^2}e^{-\tau G[n+a]}
\]
的 Poisson 零频与 \(a\) 无关，带权求和后准确抵消。设 \(p=3\pi^2/5,\ \rho=e^{-p},\ C=\pi\sqrt{3/5}\)。在 \(0<\tau\le1\)，去零频的热迹的绝对积分至多
\[
 B_{\rm P}=\frac{8C(1+2/h)\rho}{p(1-\rho)^2}.
\]
这是由 \(H\succeq(3/5)I\)、最大坐标范数 \(j\) 的壳计 \(8j\) 点和 \(\coth(h\tau/2)\le(1+2/h)/\tau\) 求得。每个被提出的中心磁基态在这一段最多再贡献 \(1\)。[共同截断和 Poisson 包络](https://github.com/the-omega-institute/trureturing-experiments/blob/430686b8d/experiments/ch39-omega-research/replay/ch39-spacelike-rank-five-relative-crossing.md#共同类空核与-poisson-紫外抵消)

在 \(\tau\ge1\)，提出中心基态后的余谱是非负的。记
\[
 a_0=1+e^{-3/4}+\frac{e^{-2}}{1-e^{-4}}+\frac{e^{-15/4}}{1-e^{-5}},
 \qquad U(\tau)=a_0e^{-\tau/4}.
\]
中心代表元的单坐标非零格和至多 \(U(\tau)\)，因为正负第 \(j\) 个整数距代表元至少 \(j-1/2,j\)，而 \(G\succeq I\)。因此每表示的余谱逐点至多
\[
 B(\tau)=2U+U^2+\frac{2e^{-h\tau}}{1-e^{-h}}(1+U)^2.
\]
由于每条线的正、负权绝对值各合计 \(\sum_r|w_r|/2\)，这段的带符号余谱绝对值至多 \(B(\tau)\sum_r|w_r|/2\)。按 \(\int_1^\infty e^{-v\tau}d\tau=e^{-v}/v\) 逐项积分，得到
\[
 C_{\rm tail}=B_{\rm P}+1+\tfrac12\int_1^\infty B(\tau)d\tau
     <16.627646,\qquad
 |e_P|\le \frac{\delta}{15\pi}\,3\!\sum_r|w_r|\,C_{\rm tail}.
\]
因子 3 是三条短线的总重数。表达式对任意中心相位一致成立，并覆盖无限自由动量及所有磁激发。上述可积包络与显式中心层也给出 \(Q,M_{\rm KK}>0\) 在证书矩形内的连续性。[原尾项公式及磁因子](https://github.com/the-omega-institute/trureturing-experiments/blob/430686b8d/experiments/ch39-omega-research/replay/ch39-spacelike-rank-five-relative-crossing.md#全谱误差和-poincarémiranda-矩形)

## 首枚标定与绝对归一化

写 \(D_{ij}=A_i-A_j\)、\(J=b_{23}D_{12}-b_{12}D_{23}\)、\(F=D_{23}+(5/44)J\)，\(t=\log(Q/Q_0)\)。这三个组合 \(J,F,D_{23}\) 的每条线 \(\sum_r|w_r|\) 分别是 \(134/5,23/22,2\)。\(J\) 消去标准模型跑动，两个轻 \(L\) 的总贡献为 \(44S_m/(15\pi)\)。\(F\) 消去两个轻 \(L\)，故给
\[
 J=J_0+\frac{44}{15\pi}S_m(Q)+E_J,\qquad
 F=-\frac{b_{23}}{2\pi}(t-t_*)+E_F,\qquad
 t_*=\frac{2\pi}{b_{23}}\bigl(D_{23}^0+\tfrac5{44}J_0\bigr).
\]
此处 \(E_J,E_F\) 同时包含整塔余项和首枚其余已提出的中心层。把后者用 \(S_m\le\delta/(5\lambda)\) 逐项乘绝对迹权。整个闭能窗、全部 \(M_{\rm KK}\ge8.0\times10^{15}\,\mathrm{GeV}\) 上，复算得 \(|E_J|<0.002029\)、\(|E_F|<0.00007133\)。轻层的标定用
\[
 L_m=2\log(Q/m)-5/3-(Q_0/m)^2/5,\qquad
 L_m\le S_m\le L_m+\tfrac3{140}(Q_0/m)^4+6(m/Q)^2.
\]
这是用 \(\mathbb E\log u=-5/3\)、\(\mathbb E(1/u)=6\)、\(\mathbb E u^2=3/70\) 与 \(\log(1+v)\) 的一、二阶界所得。[轻层界与两投影](https://github.com/the-omega-institute/trureturing-experiments/blob/430686b8d/experiments/ch39-omega-research/replay/ch39-spacelike-rank-five-relative-crossing.md#全谱误差和-poincarémiranda-矩形)

在 \(t=t_*\pm0.0002\)、\(M_{\rm KK}\in[8.38,8.42]\times10^{15}\,\mathrm{GeV}\) 围成的矩形中，两个 \(t\) 面上的 \(F\) 异号，绝对余量大于 \(0.00005068\)。在 \(M_{\rm KK}\) 的低面 \(J>0.00223\)，高面 \(J<-0.001825\)。Poincaré–Miranda 给出内部 \(J=F=0\)，因 \(b_{23}\ne0\) 等价于 \(D_{12}=D_{23}=0\)。由 \(F=0\) 得 \(|t-t_*|<0.000116917\)，给出开头的根能量区间，两个轻质量各在 \((7898.49,7936.20)\,\mathrm{GeV}\)。同一误差界和 \(S_m\) 关于质量的单调性，把两个 \(J\) 面的严格符号分别延伸至低面以下且 \(M_{\rm KK}\ge8.0\times10^{15}\,\mathrm{GeV}\) 的区域、高面以上的区域，能量限于 \(F=0\) 所需的窄条带。因此在该尺度射线与闭能窗内，**每个**首枚相对交点都在已证矩形内部。原尖阈值标尺约为 \(1.9361073085431475\times10^{16}\,\mathrm{GeV}\)，在其上整个闭能窗满足 \(J<-1.5\)。

绝对读数采用 430686b8d 的共同参考有限部。记 \(K_{\rm ref}\) 为三短线的关闭超荷热迹加长线和满秩线的正谱热迹，\(r=Q/M_{\rm KK}\)，\(r_0=Q_0/M_{\rm KK}\)。在 \(0<\tau\le1\) 从 \(W K_{\rm ref}\) 中减去
\[
 \frac{10\pi^2}{\sqrt5\,\tau^2}
 \left(\frac{\delta}{5}\tau-\frac{3(r^4-r_0^4)}{140}\tau^2\right)
\]
后按 \(-2/(3\pi)\int d\tau/\tau\) 取有限部。在首枚，同源参考的原短线、新短线、长线的中心平方质量下界分别为 \(0.008,0.25,0.0625\)。用这些界进入该证书的绝对热迹积分，再加色支的相对谱和定位误差。取约定的零额外有限局域系数时，交点共同逆耦合在 \((38.66408,38.66828)\)。物理绝对归一化仍需外部确定共同有限局域项。若它写成 \(k_2\delta+k_4(r^4-r_0^4)\)，则正性的充要条件为 \(k_2+(r^2+r_0^2)k_4>-A_{\rm fin,*}/\delta_*\)，临界右端在 \((-1.097,-1.085)\times10^6\)。这些系数在本文中只用于说明归一化的依赖，模型内校准沿用零系数约定。任意共同平移均在差及极差里消去。[共同有限部及允许的局域项](https://github.com/the-omega-institute/trureturing-experiments/blob/430686b8d/experiments/ch39-omega-research/replay/ch39-spacelike-rank-five-relative-crossing.md#正的绝对逆耦合及剩余共同匹配)

## 逐枚留出下界

令 \(R=\max_iA_i-\min_iA_i\)，因此 \(R\ge D_{23}\)。每条短线的 \(D_{23}\) 权为 \((1/2,-1/2,-1/2,1/2,0)\)。对任何 \(Q\) 在闭窗内、\(M_{\rm KK}\ge M_{\rm lo}\)，标准模型的 \(D_{23}\) 最小于 \(Q_h=5.1\times10^{13}\,\mathrm{GeV}\)。只保留会压低 \(D_{23}\) 的原短线和新增短线的 \(Q_{\rm quark},L\) 中心层，用 \(S_{M_{\rm lo}\sqrt{\lambda}}(Q_h)\) 控制各暴露，另减去上述整塔余项上界。因此对每个留出编号 \(n\)，
\[
 D_{23}\ \ge\ D_{23}^0-\frac{b_{23}}{2\pi}\log(Q_h/Q_0)
 -\frac1{3\pi}\sum_{f,r:\,w_r>0}\!\!m_f w_r S_{M_{\rm lo}\sqrt{\lambda_{f,r}(n)}}(Q_h)
 -\frac{6C_{\rm tail}}{15\pi}(Q_h/M_{\rm lo})^2,
 \qquad (m_{\rm u},m_{\rm add})=(1,2).
\]
其余中心层的贡献因符号已知而满足此单侧不等式。谱尾误差与这五种表示的全部权有关，包含窗上质量。

为严谨求 \(S_m\) 的上界，令 \(z=Q^2/(4m^2+Q^2)\)，\(z_0=Q_0^2/(4m^2+Q_0^2)\)。变量 \(v=|2X-1|\) 在 \([0,1]\) 的密度为 \(3(1-v^2)/2\)，所以
\[
 S_m(Q)=\log\frac{4m^2+Q^2}{4m^2+Q_0^2}
   -\sum_{k=1}^\infty\frac{3(z^k-z_0^k)}{k(2k+1)(2k+3)}.
\]
\(z\ge z_0\) 使尾项非负。仅从前项扣 24 项便得上界。程序在整个高度盒上传播相位并逐行取向外下界。

| 共同标尺范围，单位 GeV | 留出极差严格下界 | 整塔余项绝对上界 |
| --- | ---: | ---: |
| 首枚类空标定闭区间 \([8.38,8.42]\times10^{15}\) | \(4.28790\) | \(7.842\times10^{-5}\) |
| 原尖阈值标尺代入类空核 \(1.9361073085431475\ldots\times10^{16}\) | \(4.44259\) | \(1.470\times10^{-5}\) |
| 整个 \(M_{\rm KK}\ge8.0\times10^{15}\) 射线 | \(4.27858\) | \(8.605\times10^{-5}\) |

三行的最小证书下界都来自第 160 枚。它们是单侧数值界，实际极差的极小点和精确极小值仍待定位。证书覆盖指定的 256 枚及整个闭能窗，并排除尺度射线上以同一个标尺同时拟合首枚和留出的可能性。更小标尺、其他能窗、后续零点、重新提取的低能边界与高圈项均超出已证量词。书中关于阈值与希格斯标定、四维格点手征三代、汤川与重子选择定则、引力连续统与绝对标度的四问仍开放。[量子几何 §33.9 四问](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [四问与主联络尺度的证据总账](https://github.com/the-omega-institute/trureturing-books/blob/main/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#151-四问全景总账四项模型内见证与零项无拟合推导)

## 复算

在本目录运行。实测环境为 python-flint 0.9.0、FLINT 3.6.0，单线程 192 位 Arb。脚本核对本地固定输入摘要，重做 257 个分母为 \(2^{128}\) 的分离高度盒两端 Hardy \(Z\) 异号和截至 \(3855/8\) 的全临界带计重。由计数等于盒数，每盒恰有一枚单重零点。256 条留出下界按编号递增输出，每个尺度范围各一条 JSON 记录，其中下界整数的公分母为 \(10^{12}\)。高度端点行摘要为 `2e1a2d4c123f7c0684fbe0a47931fa02d4d7e6ca2fc6b58f0852b0ec4783c58e`，与尖阈值计分的高度证书一致。[固定零点计分程序](https://github.com/the-omega-institute/trureturing-experiments/blob/27910297215c74dc243528c5c6d6a79da0f8caeb/experiments/ch39-omega-research/replay/ch39-first-zero-winding-holdout-score.py) · [FLINT 3.6.0 零点计重契约](https://github.com/flintlib/flint/blob/v3.6.0/doc/source/acb_dirichlet.rst#L730) · [类空重放](ch39-first-zero-holdout-spacelike-matching.py)

~~~sh
python3 -B ch39-first-zero-holdout-spacelike-matching.py
~~~
