# 两档周期标量的首项规范门户不足以补合 Higgs 四次边界

沿原两档体质量的含顶两圈规范流，取额外标量零 VEV、每个门户在 1 TeV 为零。采用下文定义的逐表示有效热阈值，只保留纯规范产生的首项门户源，以及这些门户在一圈 Higgs 四次 beta 中的平方贡献。对整个角带 \(9.334\times10^{-8}\le |d|\le9.349\times10^{-8}\)、整个顶带 \(0.8573\le y_t(1\,\mathrm{TeV})\le0.8659\) 和指定低能运行值 \(\lambda(173.34\,\mathrm{GeV})\in[0.125,0.128]\)，在共同固定尺度 \(t_*=\log(\mu_*/(1\,\mathrm{TeV}))=26.90320645\) 上，
\[
 0\le\int_0^{t_*}\Delta\beta_\lambda(t)\,dt<0.001373,\qquad
 -0.0302<\lambda(\mu_*)<-0.01046 .
\]
因此在同一跑动上若只允许终点匹配 \(\lambda(\mu_*^+)=\lambda(\mu_*^-)+\delta\lambda_*\)，并要求 \(\lambda(\mu_*^+)=0\)，则 \(0.01046<\delta\lambda_*<0.0302\)。该区间是无量纲四次耦合的终点缺口。区间积分已经计入门户贡献在四次方程里的后续跑动。[原全塔规范证书][crossing] · [零门户基线][baseline] · [本次独立复算][replay]

## 物理输入与有限算术见证

固定 \(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)、自旋 \(0011\)、原五座 Dirac 味塔、短线 \(de\)（\(e=(0,0,1,-1)\)）以及 \(g(1\,\mathrm{TeV})=(0.467453,0.63811,1.0583)\)，其中 \(g_1^2=5g_Y^2/3\)。保留一份轻 SM Higgs。新增周期复标量以 \((q=6Y,\dim r_2,\dim r_3,N_r,m_r/\mathrm{GeV})\) 排列为
\[
\begin{gathered}
(1,2,3,10,10^9),\ (-4,1,3,9,10^9),\ (2,1,3,9,10^9),\\
(-3,2,1,15,10^9),\ (6,1,1,9,10^9),\ (1,2,3,2,0),\ (-4,1,3,1,0).
\end{gathered}
\]
两个档位合计 \(168\) 个复分量。低能四次窗口是给定的运行参数盒。把极点质量换算成这个盒需要同一重整化方案下的有限匹配输入。共同尺度满足 \(482963273787050<\mu_*/\mathrm{GeV}<482963273787051\)。[场表与输入][crossing] · [低能边界约定][baseline]

原证书用全临界带计重数和 Hardy \(Z\) 的反号分别隔离正 ζ 零点 \(1665780304\) 与 \(2852211511\)。两枚各自的有号差钟约为 \(-9.33795355398359\times10^{-8}\) 与 \(+9.34152325954771\times10^{-8}\)，都严格落入本次闭角带。在各自的实际角，全顶带的规范极差严格小于 \(0.0001421\) 和 \(0.0001090\)。本次四次界覆盖整个连续角带。规范容差证书针对这两个实际角，两个角相对各自味联络的零角都付出正的一圈势代价。《OMEGA MATH》引用的冻结 RH 声明给出经典 ζ 零点的全局临界线结论。有限编号与差钟由原证书单独认证，热阈值及边界是物理模型输入。[有限编号、首钟和势差][crossing] · [OMEGA MATH][omega] · [冻结 RH][rh]

## 从规范质量矩阵读出门户

写 \(x=H^\dagger H\)、\(y=S^\dagger S\)，四次归一取 \(V\supset\lambda x^2+\kappa_m xy\)，其中 \(S\) 沿弱权 \(m\) 取背景。取 \(H\) 的下分量为背景，\(T_3 H=-H/2\)，并记 \(a=g_Y^2,\ b=g_2^2,\ Y=q/6\)。在 \((W^1,W^2,W^3,B)\) 基中，从 \(|D\phi|^2\) 中 \(A_iA_j/2\) 的系数读出
\[
\frac{M_H^2}{x}=
\begin{pmatrix}
(b/2)I_3 & -(\sqrt{ab}/2)\mathbf e_3\\
-(\sqrt{ab}/2)\mathbf e_3^\mathsf T & a/2
\end{pmatrix},
\qquad
\frac{M_{S,m}^2}{y}=
\begin{pmatrix}
(b/2)I_3 & 2Y m\sqrt{ab}\,\mathbf e_3\\
2Y m\sqrt{ab}\,\mathbf e_3^\mathsf T & 2Y^2 a
\end{pmatrix}
\]
右式适用于弱双重态 \(m=\pm1/2\)。弱单态只保留 \(BB\) 项。\(M_H^2\) 的色行列为零，故纯色和混色质量块均从混合迹消失。规范一圈对数的 \(3\,\operatorname{Tr}(M_H^2 M_{S,m}^2)/(xy)\) 给出 \(16\pi^2\beta_{\kappa_m}\) 的纯规范源。系数 3 来自规范自由度，\(\operatorname{Tr}((M_H^2+M_S^2)^2)\) 的交叉迹有系数 2，\(\log(\cdots/\mu^2)\) 的尺度导数给出另一个 2。于是单态源为 \(B_0=3Y^2 a^2\)，双重态的源为
\[
 B_m=3Y^2a^2+\frac94 b^2-6Ymab,\qquad m=\pm\tfrac12 .
\]
因此两个分量的交叉项分别是 \(\mp3Yab\)。下标按弱权标记时，正弱权对应式中的负号。双重态源严格为正，可写成 \(3(Ya-mb)^2+\tfrac32b^2\)。对每个复标量分量，\(m_S^2+\kappa_m x\) 的标量一圈对数中有两个实自由度，给出 \(16\pi^2\Delta\beta_\lambda=\kappa_m^2\) 的未加权系数。每份表示再乘色维数和复制数。[有理系数复算][replay]

## 热权处方和积分证书

记 \(\tau=(M_{\rm KK}/\mu)^2\)、\(Q[n]=|n|^2+(\sum_i n_i)^2\)，对表中每一行用
\[
 \Theta_r(t,d)=\sum_{n\in\mathbb Z^4}
 \exp[-\tau((m_r/M_{\rm KK})^2+Q[n+q_rde])] .
\]
沿给定规范和顶轨道，模型允许每一行的两个阶段分别衰减，分别取可积的 \(0\le w_r^{\mathrm{gen}},w_r^{\mathrm{fb}}\le\Theta_r\)。取 \(t\ge0\) 时
\[
\kappa_{r,m}'=\frac{w_r^{\mathrm{gen}} B_m}{16\pi^2},
\qquad
0\le\Delta\beta_\lambda\le
\frac{1}{16\pi^2}\sum_{r,m}N_r\dim(r_3)\,w_r^{\mathrm{fb}}\kappa_{r,m}^2 .
\]
这里 \(r\) 索引场表中的质量与表示，复分量指标 \(m\) 只枚举弱权。两阶段也可按分量独立选权，只要满足同一上界。\(t<0\) 的四次轨道采用 SM top-only beta，热塔对规范轨道的贡献仍有下述误差包围。此处的门户及反馈是逐表示、由同一谱热迹控制的有效阈值模型。完整相互作用 KK 理论若含非对角动量门户、额外规范层或相关阈值，需要由作用量另行导出它的 beta 和匹配。

原半角色平方根隙大于 \(\sqrt{0.12}\)，热迹在 \(\tau=5\) 小于 \(4.1\)。平移的范数至多 \(\sqrt2\max_r|q_r d|\)，给移后 Dirac 平方隙 \(>0.11999\)，并使 \(Q[n+q_rde]\ge0.99Q[n]\) 对所有 \(n\ne0\) 成立。利用 \(Q[n]\ge\|n\|_1\)，非零标量热迹尾至多 \(8s(1+s^2)/(1-s)^4\)，其中 \(s=e^{-0.99\tau}\)。每座 Dirac 塔热迹至多 \(4.1e^{-0.11999(\tau-5)}\)。终点仍有 \(\tau>1714\)，故从 1 TeV 到终点两个尾项分别小于 \(4\times10^{-737}\)、\(3.3\times10^{-89}\)。门户两阶段的权重均取零动量热权加完整非零尾的上界。规范流将尾项和 Dirac 全塔纳入每行 \(10^{-80}\) 的速度余项。173.34 GeV 至 1 TeV 段的全部新增规范速度余项小于 \(10^{-60}\)。[原半角色热迹和隙][gap] · [本次尾项与质量盒检验][replay]

独立复算使用 128 位 Arb。对每个时间格先用首离开不等式包住 \(A_i=4\pi/g_i^2,\ \log y_t^2\) 的整段轨道。用每格的规范上界及热迹上界累积门户端点上界。由源非负，格末上界同时包住该格的全部门户。逐格加总最大平方反馈来包住源积分。对同一规范和顶轨道，四次方程保序。下端解取新增源为零，上端解取格内常数源上界，分别验证四次方程的整格首离开不等式。基础四次方程为
\[
 16\pi^2\lambda'_{\rm base}
 =24\lambda^2+(12y_t^2-9b-3a)\lambda
 +\tfrac38[2b^2+(a+b)^2]-6y_t^4.
\]
两组不同时间网格均严格验证开头的界。下表列出复算程序给出的上界近似读数，公开界已外向放宽。

| 低段、高段格数 | 门户源积分上界 | \(\lambda(\mu_*)\) 上界 |
| --- | ---: | ---: |
| 1024、16384 | 0.001371849766330 | −0.01046598980162 |
| 2048、32768 | 0.001371517235027 | −0.01047025723949 |

## 与以前的 Higgs 计算及统一问题的关系

同一两档模型已有关闭门户的临界值计算，固定弱窗口的终点为 \((-0.03015,-0.01178)\)。原始镜像透射模型在另外两枚实际零点 \(99596,4194321\) 的精确规范根上用九味矩阵流反推四次边界。另一份十六重双重态模型则用两个外给异号门户和五个截止权在电弱驻点匹配引力及规范。这些模型的场谱、门户初值和匹配条件各自独立。[同轨道零门户基线][baseline] · [原始镜像四次边界][mirror] · [两个外给门户的驻点解][old-portals]

这里计算了纯规范源生成的首项反馈。完整一圈门户方程中的齐次和二次项、标量自耦合、其他直接 Yukawa、两圈标量 beta 与有限匹配均需单独输入。要判定第 39 章的统一问题，还需从同一作用量导出这些输入及角真空的选择机制。在允许固定味联络和角作半径变分的一圈非零绕行模型中，原径向证书也要求额外项产生正径向曲率。该要求和本次四次边界缺口是不同条件。[全圆径向证书][radial] · [书中统一问题][book]

## 重放

在复算目录或公开复算包解压目录中使用 Python 3.12 或更新版本及 python-flint 0.9.0。

~~~sh
python3 -B ch39-two-fixed-mass-gauge-induced-higgs-portals.py
python3 -B -O ch39-two-fixed-mass-gauge-induced-higgs-portals.py --steps 32768
~~~

[replay]: ch39-two-fixed-mass-gauge-induced-higgs-portals.py
[crossing]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[baseline]: https://github.com/the-omega-institute/trureturing-experiments/blob/7b1420c5d10d8acb62522e30b64c571cfee4ec2f/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-higgs-weak-critical-quartic.md
[gap]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-small-wilson-angle-excludes-all-common-matching-windows.md
[mirror]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-joint-zeros-higgs-critical-quartic.md
[old-portals]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/两层重标量门户在电弱驻点同时匹配引力与规范.md
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[book]: https://github.com/the-omega-institute/trureturing-books/blob/main/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
