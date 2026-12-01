# 光滑荷三 Serre 塔的谱上界、超荷正性与周期希格斯质量

在五步四环面上，任意光滑荷三自对偶 \(SU(2)\) 味联络的 \(U\) 塔都有至少 \(256\) 个正质量四维 Dirac 层满足 \(m<213M_{\rm KK}\)。这个上界对所有平坦扭转和所有费米子自旋结构一致。沿用固定 1 TeV 边界、规范零模和五塔的绝对有限固有时跑动，若 \(\mu\ge10^{13}\,\mathrm{GeV}\) 且 \(A_1(\mu)=4\pi/g_1^2(\mu)>0\)，必有
\[
 M_{\rm KK}>\frac{\mu}{1704}>5.86\times10^9\,\mathrm{GeV}.
\]
再取原生五循环等变背景、1 TeV **中心输入**和原高能统一窗 \(10^{13}\le\mu/\mathrm{GeV}\le10^{17}\)。五塔交汇的唯一未排除自旋掩码为 \(0011\)。同一超荷和乐上的周期味单态希格斯若只作为质量探针，并具有非负附加质量平方，则在任何正交点必须有 \(m_H>3.72\times10^9\,\mathrm{GeV}\)。要求 \(m_H\le130\,\mathrm{GeV}\) 与该交点不相容。 [固定五塔和量纲 8e1619cc2][tower] · [固定自旋来源 0a208a279][spin-source] · [原生体希格斯的内动量][higgs]

## 1. 单位四环面上的试探截面

取 \(X=\mathbb R^4/\mathbb Z^4\)、\(G_0=I_4-\mathbf 1\mathbf 1^{\mathsf T}/5\)、\(G_0^{-1}=I_4+\mathbf1\mathbf1^{\mathsf T}\)。四个标记周期为一。令 \(m\in\mathbb Z^4\)，将 \(m\) 补为 \(v=(m_1,m_2,m_3,m_4,0)\)，则
\[
 5m^{\mathsf T}G_0m=\sum_{i<j}(v_i-v_j)^2 .
\]
若 \(m\ne0\)，按 \(v_i\) 的某一取值把五个坐标分成非空两组，至少有 \(k(5-k)\ge4\) 对整数相差至少一。故最短原格平方长为 \(4/5\)，由 \(m=(1,0,0,0)\) 取到。取 \(4^4\) 个中心 \((i_1,i_2,i_3,i_4)/4\)，每个 \(i_j\in\{0,1,2,3\}\)。不同中心间任意差的提升是一个非零整数向量除以四，故距离至少 \(\sqrt{1/20}\)。因此以这些中心作 \(R=1/12\) 的 \(256\) 个闭球，彼此不交。半径小于注入半径，每球在 \(G_0\) 正交坐标中是普通欧氏四球，体积 \(V_B=\pi^2R^4/2\)。以下积分用真实度量体积。 [原格归一化与最短向量][tower]

在基本味表示上用反厄米矩阵的 Hilbert–Schmidt 范数 \(|M|_{\rm HS}^2=-\operatorname{tr}M^2\)，以及正交标架中的二形式范数 \(|F|^2=\sum_{i<j}|F_{ij}|_{\rm HS}^2\)。在物理取向下自对偶给 \(\int_X |F|^2dV=-\int_X\operatorname{tr}(F\wedge F)=24\pi^2\)。考虑 \(E\otimes F_\theta\) 上的联络 \(\nabla_\theta\)，\(F_\theta\) 可取任意平坦酉线。局部平行单位坐标吸收该线，曲率及其范数仍由 \(E\) 给出。 [荷三能量与物理取向][energy] · [味丛及平坦扭转][tower]

固定一个球 \(B\) 并在其中任取 \(a\)。沿由 \(a\) 到 \(x\) 的线段平行移动任一单位正交基，得到光滑酉径向标架。设 \(A^a\) 为其联络一形式，\(y=a+t(x-a)\)。径向条件为 \((x-a)^jA_j^a(x)=0\)。把条件代入曲率公式得 \((x-a)^jF_{ji}(x)=(x-a)^j\partial_j A_i^a(x)+A_i^a(x)\)。应用于射线上各点并积分 \(d(t A_i^a(y))/dt\)，得到
\[
 A_i^a(x)=\int_0^1 t(x-a)^j F^a_{ji}(a+t(x-a))\,dt .
\]
这里 \(F^a\) 用同一由 \(a\) 平移的标架表示。酉平移保持范数。对收缩 \(\iota_w F\) 把第一个正交轴取在 \(w\) 的方向，即得 \(|\iota_wF|^2\le |w|^2|F|^2\)。带权 Cauchy–Schwarz 用 \(\int_0^1 t\,dt=1/2\) 及 \(|x-a|\le 2R\)，给出
\[
 |A^a(x)|^2\le2R^2\int_0^1 t\,|F(a+t(x-a))|^2\,dt .
\]
在 \(B\times B\) 积分。若 \(t\ge1/2\)，固定 \(a\) 后把 \(x\) 换成 \(y\)，Jacobian 为 \(t^4\ge1/16\)。若 \(t<1/2\)，固定 \(x\) 后把 \(a\) 换成 \(y\)，Jacobian 为 \((1-t)^4\ge1/16\)。凸性使两种换元的像都落在 \(B\) 内。在任一情形，双积分至多为 \(16V_B\int_B|F|^2\)。因此
\[
 \frac{1}{V_B}\int_B da\int_B |A^a(x)|^2\,dx
 \le 16R^2\int_B |F|^2\,dV .
\]
至少存在一个 \(a\in B\)，使该标架的积分不超过这个上界。这个论证只用光滑性和积分曲率能量，允许曲率在球内集中。

在该标架中取单位常向量 \(\xi\)，并取一根平行单位负手征旋量。令 \(\chi\) 是从球心量起的实径向 Lipschitz 截断，在半径 \(R/2\) 内等于一，从那里向外线性降至球边界的零，在球外为零。以 \(u=\chi\xi\) 乘所选旋量并延零，得到全局 \(H^1\) 截面。由于每个 \(A_i^a\) 反厄米，导数的交叉项含 \(\operatorname{Re}\langle\xi,A_i^a\xi\rangle=0\)。因此
\[
 \|u\|_2^2\ge\frac{V_B}{16},\qquad
 \|\nabla_\theta u\|_2^2
 \le \frac{4V_B}{R^2}+16R^2\int_B|F|^2\,dV .
\]
在平坦底和源文物理自对偶取向下，负手征平方满足 \(H_\theta=D^+D^-=\nabla_\theta^*\nabla_\theta\)，包括旋量的平坦自旋符号线。将局部曲率能量上界为 \(24\pi^2\)，各截面的 Rayleigh 商至多
\[
 \frac{64}{R^2}+\frac{256R^2\cdot24\pi^2}{V_B}
 =\frac{12352}{R^2}=1778688.
\]
不同球的截面彼此正交，二次型也没有交叉项。它们张成一个 \(256\) 维复线性空间，整个空间的 Rayleigh 商受同一上界控制。由 min–max 得 \(\lambda_{256}(H_\theta)\le1778688\)，特征值按复重数排序。 [负手征 Weitzenböck 公式及源文计数][tower]

若 \(H_\theta\) 有零模，它是平行截面。非零平行截面处处非零，每个 \(F_{ij}\) 都须在基本味纤维中杀掉一个非零向量。无迹反厄米 \(2\times2\) 矩阵的特征值成 \(\pm i\kappa\) 对，故每个 \(F_{ij}=0\)，与曲率能量矛盾。每个正本征值的负手征平方模与 \(D^-\) 给出的另一手征伙伴组成一个四维 Dirac 层。色维数由群迹计入。源文定义 \(m/M_{\rm KK}=\sqrt{\lambda}/(2\pi)\)，所以
\[
 \frac{m_{256}}{M_{\rm KK}}
 \le \frac{\sqrt{1778688}}{2\pi}<213 .
\]
空间截断只用于构造试探空间。每个结论在原生 Serre 族的所有光滑内点直接成立，也适用于同度量、同荷数的其他光滑自对偶联络。 [质量单位、正谱配对和色指标][tower]

## 2. 绝对超荷逆耦合给出 KK 下界

取 \(\mu_0=10^3\,\mathrm{GeV}\)。固定各支在 \(\mu_0\) 的逆耦合，并以
\[
 W_\mu(m)=\frac12\int_{\mu^{-2}}^{\mu_0^{-2}}e^{-s m^2}\,\frac{ds}{s}
\]
作实际质量层的曝光量。每个额外 Dirac 层给 \(\delta A_i=-b_iW_\mu(m)/(2\pi)\)。规范零模与三代、一个四维轻希格斯已在基线 \(b_{\rm SM}=(41/10,-19/6,-7)\) 中。对于 \(U=(\bar{\mathbf3},\mathbf1)_{-2/3}\)，GUT 归一给 \(b_1^U=(4/3)(3/5)(2/3)^2\cdot3=16/15\)。五塔的其余带荷层对 \(A_1\) 同样给非正增量。基线的 \(b_1^{\rm SM}>0\)，在整个源 1 TeV 边际输入盒上，基线于 \(\mu\ge\mu_0\) 至多为 \(4\pi/(0.467453-0.000027)^2<58\)。 [1 TeV 边界与有限窗][boundary] · [GUT 归一群迹][tower]

若 \(M_{\rm KK}\le\mu/(8\cdot213)\)，上述 \(256\) 层均满足 \(m\le\mu/8\)。换元 \(v=s\mu^2\)，且 \((\mu/\mu_0)^2\ge32\)。利用 \(e^{-x}\ge1-x\) 在 \(1\le v\le32\) 上积分得
\[
 W_\mu(m)\ge\frac12\int_1^{32}\left(1-\frac{v}{64}\right)\frac{dv}{v}
 =\frac12\left(5\log2-\frac{31}{64}\right)
 >\frac{547}{384}.
\]
末步由 \(\log 2=2\int_0^{1/3}dt/(1-t^2)>2/3\) 得到。只保留这 \(256\) 个 \(U\) 层，用 \(\pi<22/7\) 得
\[
 A_1(\mu)<58-\frac{256(16/15)}{2\pi}\frac{547}{384}
 <58-\frac{30632}{495}<0 .
\]
所以 \(A_1(\mu)>0\) 要求 \(M_{\rm KK}>\mu/1704\)。若固定同一边界且额外态只提供 \(b_1\ge0\) 的绝对曝光量，此下界也成立。绝对逆耦合使用完整物理窗和未减参考塔的总谱。带任意时间权重的相对匹配、自由增加的局域有限项，以及超荷带电规范矢量给正逆耦合增量的场表，须另算这一预算。

## 3. 唯一余掩码上的周期希格斯

给定原生五循环等变联络和共同费米子自旋结构，保留原场表和中心输入 \(g=(0.467453,0.63811,1.0583)\)。低谱证书先留下 \(0000\) 与 \(0011\)。原高能窗的周期自旋排除证书覆盖 \(0000\) 的中央弧、其余角以及 \(d=\pm1/3\) 的卫星弧。余下 \(0011\) 表示 \(\sigma=(0,0,1/2,1/2)\)。令 \(d=x-y\bmod1\)，圆距离写成 \(\|z\|=\operatorname{dist}(z,\mathbb Z)\)。源文对该掩码给必要条件
\[
 \big\|d+\tfrac12\big\|< r
 \quad\text{或}\quad
 \big\|3d+\tfrac12\big\|<r,\qquad r=\frac{2097}{125000}.
\]
第一条蕴含 \(\|3d+1/2\|=\|3(d+1/2)\|<3r\)，第二条直接蕴含同一界。圆上的零与半周相距 \(1/2\)，三角不等式给
\[
 \|3d\|>\frac12-3r=\frac{56209}{125000}.
\]
所用筛选是交点的必要条件。它的角宽沿用中心输入证书，上一节单独的 KK 界适用于整个输入盒。 [固定高能窗来源 0a208a279][spin-source] · [两掩码和必要角弧][masks] · [周期中央弧和外角][periodic-central] · [周期卫星弧与合并判定][periodic-satellites]

取 \(H=(\mathbf1,\mathbf2)_{1/2}\)，即 \(q_H=6Y_H=3\)。该复标量在味群下为单态，取周期标量边界，只感受超荷角色 \(3d(0,0,1,-1)\)。任一动量的质量平方以 \(M_{\rm KK}^2\) 为单位，等于 \(p^{\mathsf T}G_0^{-1}p=\sum_i p_i^2+(\sum_i p_i)^2\)，其中 \(p=n+3d(0,0,1,-1)\) 且 \(n\in\mathbb Z^4\)。后两个坐标分别给至少 \(\|3d\|^2\)；用最近整数 \(k\) 取 \(n=(0,0,-k,k)\)，坐标和为零，达到下界。因此最低几何质量为 \(\sqrt2\|3d\|M_{\rm KK}\)。若附加裸质量平方或门户在所检背景上作为非负二次型加入，Rayleigh 商给 \(m_H\) 至少为这一值。由 \(2(56209/125000)^2>(127/200)^2\) 及上一节结果，
\[
 m_H>\frac{127}{200} M_{\rm KK}>
 \frac{127}{200\cdot1704}\mu.
\]
在 \(\mu\ge10^{13}\,\mathrm{GeV}\) 时得到 \(m_H>3.72\times10^9\,\mathrm{GeV}\)。若假设原能窗内有这样的交点，同一必要不等式和 \(m_H\le130\,\mathrm{GeV}\) 要求 \(\mu<44304000/127\,\mathrm{GeV}<348851\,\mathrm{GeV}\)，低于原窗。 [周期味单态希格斯的质量公式][higgs]

## 4. 把希格斯纳入跑动时的计数

上述交点检验采用原五个带荷 Dirac 塔和原 SM 基线，同时读取标量的最低质量。若将同一复标量作为传播场纳入一圈跑动，每个四维双重态计 \(b^H=(1/10,1/6,0)\)。它在原消尺度投影 \(J=(23/6,-111/10,109/15)\cdot A\) 上给 \(w_J\cdot b^H=-22/15\)，在周期卫星弧的 \(V=(2/3,-6/5,8/15)\cdot A\) 上给 \(w_V\cdot b^H=-2/15\)。所以完整新跑动增加了有投影的标量阈值，若重组基线还改变其一圈斜率。原自旋筛选和角弧不能直接沿用。

若用标量塔的最低一层替换原四维希格斯，先从基线减去该轻双重态的无质量曝光 \(b^H\log(\mu/\mu_0)\) 所对应的项，再以有限质量核计入所有标量层。等价地，在原基线上给被替换的一层加 \(W_\mu(m_0)-\log(\mu/\mu_0)\) 的修正，其他层逐个增加 \(W_\mu(m_n)\)，两者均乘 \(-b^H/(2\pi)\)。按动量重数计层，最低质量并列时只抵消一份基线；纯平坦谱在 \(\|3d\|=0\) 时有一个精确零动量质量层，该层的质量为零时 \(W_\mu(0)=\log(\mu/\mu_0)\)。即使采用这样的替换，剩余基线的 \(b_1^{\rm SM}-b_1^H=4>0\)，故固定边界下第 2 节的超荷正性下界仍成立。 [有限固有时的轻模与 KK 计数][higgs-running]

排除约束的是几何动量及非负二次项给出的模型质量。物理希格斯极点质量需要电弱真空、二次项匹配、四次耦合和自能的独立推导。原第 39 章从同一主联络导出规范与电弱标定、相互作用手征三代、味及质子选择律、洛伦兹引力及真空尺度的四问仍开放，第一性原理验收为 \(0/4\)。 [原书 §33.9][book] · [《Omega 统一论》第十五章][omega]

## 5. 精确算术复算

同目录的脚本只使用 Python 标准库。Machin 恒等式 \(\pi=16\arctan(1/5)-4\arctan(1/239)\) 与交错级数的奇偶部分和认证 \(157/50<\pi<22/7\)。脚本用有理数检验球的分离、Jacobian 常数、Rayleigh 界、质量单位、曝光量、逆耦合预算、希格斯角弧蕴含的质量以及两项标量投影。光滑背景的全称量化由第 1 节解析证明给出。 [有理复算](ch39-uniform-covariant-levels-positive-hypercharge-higgs.py)

~~~sh
python3 -B ch39-uniform-covariant-levels-positive-hypercharge-higgs.py
~~~

本次执行退出码 \(0\)，标准错误为空。

~~~text
256 disjoint balls: center distance squared >= 1/20
lambda_256 <= 1778688; m_256 < 213 M_KK
At m <= mu/8: W > 547/384; U subtraction > 30632/495
Fixed 1 TeV boundary: A1 < 58 before tower subtraction; M_KK > mu/1704
Spin 0011: dist(3d,Z) > 56209/125000; m_H > 127/200 M_KK
At mu >= 10000000000000 GeV: m_H > 3720000000 GeV
At m_H <= 130 GeV: mu < 44304000/127 GeV < 348851 GeV
~~~

同目录的低谱掩码、周期中央弧、周期卫星弧与原生体希格斯四份源复算本次也分别退出 \(0\)。低谱脚本给半宽 \(0.016776\) 与掩码 \(0000,0011\)，中央弧脚本覆盖 \(|d|\le1/12\)，卫星弧脚本在原高能窗排除 \(0000\) 的余弧。 [低谱掩码复算](ch39-equivariant-low-spectrum-spin-gauge-obstruction.py) · [中央弧复算](ch39-periodic-spin-common-light-tower-cancellation.py) · [卫星弧复算](ch39-periodic-spin-one-third-high-window-exclusion.py) · [原生体希格斯复算](ch39-light-bulk-higgs-native-short-gap.py)

[tower]: https://github.com/the-omega-institute/trureturing-experiments/blob/8e1619cc2c425fd18a24607a84becfabc6ba4fd1/experiments/ch39-omega-research/replay/ch39-uniform-collision-gauge-window-on-interior.md
[energy]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad85f436e6163e9114f81b4718ff6107db6871c0/experiments/ch39-omega-research/replay/ch39-cyclic-serre-integer-phase-bubbling.md
[boundary]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad85f436e6163e9114f81b4718ff6107db6871c0/experiments/ch39-omega-research/replay/ch39-global-finite-energy-dirac-threshold-window.md
[spin-source]: https://github.com/the-omega-institute/trureturing-experiments/commit/0a208a2795dbdffd7fd3f398ce9d45cb706135e7
[masks]: ch39-equivariant-low-spectrum-spin-gauge-obstruction.md
[periodic-central]: ch39-periodic-spin-common-light-tower-cancellation.md
[periodic-satellites]: ch39-periodic-spin-one-third-high-window-exclusion.md
[higgs]: ch39-light-bulk-higgs-native-short-gap.md#同一超荷联络给出的质量三角不等式
[higgs-running]: ch39-rank-five-light-higgs-proper-time-bound.md#希格斯轻模与正质量-kk-模
[book]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#153-四座精炼的开放问题路标
