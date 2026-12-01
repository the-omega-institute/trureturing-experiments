# 轻体希格斯条件下，高能窗正交点所需的短线数

在原 \(1\,\mathrm{TeV}\) 输入盒内，设 \(10^{13}\le\mu/\mathrm{GeV}\le10^{17}\)、\(M_{\rm KK}\ge10\mu\)。尖阈值一圈模型中，每条短线每个表示只计最近层。同一短线满足 \(|m_U-m_Q|,|m_D-m_Q|,|m_E-m_L|\le h\le130\,\mathrm{GeV}\)，另外允许任意非负的完整物质共同跑动量。若三支在 \(\mu\) 正值相交，单凭质量差就有 \(N>6.22939\times10^{11}\)。采用原生短线的同一整格和乐后，任意相位及 16 种共同自旋结构均有 \(N>2.49149\times10^{12}\)。希格斯最近整数 \(k\equiv0\pmod3\) 时，下界升至 \(5.74786\times10^{22}\)。\(N\) 计全部短磁线，包括一条原生短线及未开启的副本。也可用实际有层开启的线数代入这些下界，因为全静默线的贡献为零。

原场表和谱归一取自指定的秩五源。输入盒取三支边际扰动区间 \(g=(0.467453,0.63811,1.0583)\pm(0.000027,0.00003,0.0030)\)，各坐标独立，\(g_1=\sqrt{5/3}g_Y\)。这是固定的 SM 提取边界。指定的 c93ba236 工作给出另一种类空核，并解释有限转换与低能重提取。本文的数界使用尖阈值与零额外有限边界项。 [b4268aef 的谱与场表](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [原源程序](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py) · [输入盒](ch39-rank-five-input-box-two-doublets.md#输入盒的精确极值) · [Antusch、Hinze、Saad 表 2](https://arxiv.org/html/2510.01312v2#Sx1.T2) · [c93ba236 类空核](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-spacelike-vacuum-polarization-dirac-thresholds.md) · [c93ba236 的边界方案](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-relative-dirac-boundary-scheme.md)

## 消去完整的轻子组

置 \(\mu_0=1000\,\mathrm{GeV}\)、\(t=\log(\mu/\mu_0)\)、\(A_i=4\pi/g_i^2\)、\(X=2\pi A(\mu_0)\)。每层的曝光量为 \(W(m)=[\log(\mu/\max(\mu_0,m))]_+\)。令 \(S\ge0\) 为以 \(2\pi A\) 为单位的普适减量，运行方程为

\[
 2\pi A(\mu)=X-bt-S\mathbf 1-\sum_{\rm 线}\sum_r\beta_r W_r,\qquad
 b=(41/10,-19/6,-7).
\]

每个额外四维 Dirac 表示给 \(\beta_r=4T_r/3\)。若 \(q=6Y\)，色和弱维数为 \(c,w\)，则 \(T_1=q^2cw/60\)，其余两支取基本表示迹 \(1/2\) 乘旁观维数。弱双重态的两个权已计入 \(w\)，每条带荷短线的磁基态重数是一。可选中性 \(N^c\) 的三支迹全零。

| 表示 | \(Q\) | \(U=u^c\) | \(D=d^c\) | \(L\) | \(E=e^c\) |
| --- | ---: | ---: | ---: | ---: | ---: |
| \(\beta_1\) | \(2/15\) | \(16/15\) | \(4/15\) | \(2/5\) | \(4/5\) |
| \(\beta_2\) | \(2\) | \(0\) | \(0\) | \(2/3\) | \(0\) |
| \(\beta_3\) | \(4/3\) | \(2/3\) | \(2/3\) | \(0\) | \(0\) |
| \(p\cdot\beta_r\) | \(-12\) | \(8\) | \(4\) | \(-4\) | \(4\) |

完整 Dirac 家族的迹和是 \((8/3)\mathbf 1\)，而 \(\beta_L+\beta_E=(6/5,2/3,0)\)。取 \((15/2)(\beta_L+\beta_E)\times\mathbf1=(5,-9,4)=p\)，所以 \(p\) 同时消去共同方向及整个 \(LE\) 组，\(p\cdot b=21\)。交点必满足

\[
 D:=21t-p\cdot X=\sum_{\rm 线}H_\ell,\quad
 H_\ell=8(W_Q-W_U)+4(W_Q-W_D)+4(W_L-W_E).
\]

由 \(A_2(\mu)>0\) 及 \(S\ge0\) 得到

\[
 2\sum W_Q+\frac23\sum W_L<B_2(t),\qquad
 B_2(t)=X_2+\frac{19}{6}t.
\]

因此 \(12\sum W_Q+4\sum W_L<6B_2(t)\)。在差分方程已满足的点，弱支正性就是三支共同值的正性。这里只用了正性，允许共同逆耦合任意接近零。完整物质每加一份非负普适位移，都会消耗弱支限额。

## 单条质量差与整窗下界

设 \(\delta_s=\log(1+h/s)\)。若 \(W(m)>0\)，令 \(s=\max(\mu_0,m)=\mu e^{-W(m)}\)。由 \(m'\le m+h\) 有 \(\max(\mu_0,m')\le s+h\)，而在上端截断只会缩小曝光量之差。因此

\[
 W(m)-W(m')\le\min\left\{W(m),\log(1+h e^{W(m)}/\mu)\right\}.
\]

\(W(m)=0\) 时左边非正。该推导涵盖 \(m=0\)、两端低于 \(\mu_0\)、两端高于 \(\mu\)，以及跨过任一端点的情况。函数 \(f(W)=\log(1+h e^W/\mu)\) 在 \([0,t]\) 凸，故由两端点弦得

\[
 W(m)-W(m')\le \delta_\mu+(\delta_{\mu_0}-\delta_\mu)W(m)/t .
\]

交点遂有 \(D\le16N\delta_\mu+6(\delta_{\mu_0}-\delta_\mu)B_2(t)/t\)。若 \(h=0\)，全部 \(H_\ell=0\)，整个高窗的 \(D>0\) 直接排除交点。其余情况可代入上限 \(h_{\rm cap}\le130\)，记 \(d_0=\log(1+h_{\rm cap}/\mu_0)\) 和 \(u=h_{\rm cap}/\mu\)。一个更简单且适合数值比较的必要条件为

\[
 N>\frac{R(t,X)}{16u},\qquad
 R(t,X)=21t-p\cdot X-6d_0(X_2/t+19/6).
\]

\(R\) 对 \(t\) 的导数 \(21+6d_0X_2/t^2\) 为正。对 \(X_2\) 的系数 \(9-6d_0/t>0\)，故同一个最有利角点 \(g_f=(0.467426,0.63814,1.0553)\) 同时给出整个输入盒的最小分子。在 \(\mu=10^{13}\,\mathrm{GeV}\)、\(h_{\rm cap}=130\,\mathrm{GeV}\)，该角点给 \(p\cdot X=345.4744729364\ldots\)、\(B_2=266.8062597263\ldots\)、\(D=138.0683965924\ldots\)、\(R=129.5714000056\ldots\)，且 \(16u=2.08\times10^{-10}\)。随 \(\mu\) 增长，分子增加、分母下降。

可用原包络两段相交的端点改进。把 \(h\) 取到 \(h_{\rm cap}\)，置 \(q_*=-\log(1-u)\) 及 \(a=(d_0-q_*)/(t-q_*)\)。包络在 \(W<q_*\) 恰为直线 \(W\)，在 \(W\ge q_*\) 恰为 \(f(W)\)。两段共同受 \(q_*(1-a)+aW\) 支配。由于 \(0<a<d_0/t\)，原下界可将分母替换为 \(16q_*(1-a)\)。在子窗 \([\mu_{\min},10^{17}\,\mathrm{GeV}]\) 上可用 \(u_{\max}=h_{\rm cap}/\mu_{\min}\) 和 \(t_{\max}=\log(10^{17}\,\mathrm{GeV}/\mu_0)\)，统一估计 \(q_*\le u_{\max}/(1-u_{\max})\)、\(a\ge(d_0+\log(1-u_{\max}))/t_{\max}\)。

## 原生短线、模三及一阶抵消

原度量给短线倒格 \(G_u=\tfrac13\left(\begin{smallmatrix}4&1\\1&4\end{smallmatrix}\right)\succeq I\) 与 \(G_u e=e\)，\(e=(1,-1)\)。写 \(d=x-y\)，\(3d=k+\delta\)，其中 \(k\) 为最邻近整数。周期、味中性的最小耦合体希格斯最低内动量质量为 \(h=\sqrt2 M_{\rm KK}|\delta|\)。费米子的平坦角为 \(s+\epsilon_r f+q_r d e\)，\(f\) 可逐线任取，且包括对偶味线的反号。用 \(\epsilon_r\) 取负等距重标并用 \(2s=0\bmod\mathbb{Z}^2\)，五个角成为 \(s+f+c_r d e\)，\(c=(1,4,-2,-3,-6)\)。因此 \(U,D\) 在 \(Q\) 两侧相差 \(\pm\delta e\)，\(E\) 与 \(L\) 相差 \(-\delta e\)。反三角不等式给出三项质量差。16 种四环面自旋只通过零磁周期的两个半整分量平移这些角，其余两个自旋分量只改磁二维环面的平坦字符，磁次数绝对值仍为一。若短线恰有零动量，正负内手征成对，按额外 Dirac 层从边界计。原满秩线给出的三个净手征家族已计入 \(b\)。 [原生质量三角不等式](ch39-light-bulk-higgs-native-short-gap.md#同一超荷联络给出的质量三角不等式) · [零磁周期与磁手征计数](ch39-real-zero-clock-flat-twists-three-chiral-modes.md#磁零平面与手征计数) · [整格和重数](ch39-rank-five-light-higgs-proper-time-bound.md#三条短线的整格配对)

取 \(\rho=0.9999\)。若某线 \(m_Q<\rho\mu\) 或 \(m_L<\rho\mu\)，该线至少消耗 \((2/3)\log(1/\rho)\) 的弱支限额，所以这种线少于 \(3B_2/(2\log(1/\rho))\) 条。对这些线使用上一节的弦界，合计至多 \(6d_0 B_2/t+24uB_2/\log(1/\rho)\)。其余线的 \(m_Q,m_L\ge\rho\mu\)。若组内有态开启，以其质量小于 \(\mu\) 的最近代表为起点重标同组各动量，所得质量至多 \(\mu+14h/3<M_{\rm KK}/2\)。因此这些动量都是唯一最近代表，即使有质量越过 \(\mu\) 也成立。质量远大于 \(\mu_0\)，所以曝光量仅在 \(\mu\) 取正部。

当 \(k\not\equiv0\pmod3\)，\(Q,L\) 角的商环面距离至少 \(\sqrt2(1/3-4|\delta|/3)\)。若两组各有一个活跃层，三角不等式和质量差将把该距离压至 \((2\mu+2h)/M_{\rm KK}\)，严格矛盾。因此每条线至多开启一组。原生线 \(f=(x,y)\) 的 \(L\) 角沿两坐标之差还有更直接的下界。\(s_3-s_4-5k/3\) 到整数至少为 \(1/6\)，故 \(m_L/M_{\rm KK}\ge(1/6-5|\delta|/3)/\sqrt2\)，且 \(m_E\ge m_L-h>\mu\)。

在夸克组，若 \(W_Q=0\)，则 \(H_\ell\le0\)。否则用质量单位的代表 \(z\) 和偏移向量 \(v\)，\(\|v\|=h\)，令 \(F(x)=\log(\mu/\|z+xv\|)\)。暴露量为 \([F]_+\)。\(Q\) 开启时 \(H_\ell\le12F(0)-8F(1)-4F(-1)\)，因为另两权为负。导数满足 \(|F'(0)|\le h/m_Q\)、\(|F''|\le(h/(\rho\mu-h))^2\)。一般地，范数来自正定内积，二阶导数是 \(2\langle z+xv,v\rangle^2/\|z+xv\|^4-\|v\|^2/\|z+xv\|^2\)。泰勒式的一阶项为 \(-4F'(0)\)，故

\[
 H_\ell\le C_1(u):=\frac{4u}{\rho}+6\left(\frac{u}{\rho-u}\right)^2 .
\]

若开启的是 \(LE\) 组，\(H_\ell\le4\log(1+h/m_L)\le4u/\rho\)；这里 \(W_L=0\) 时取 \(H_\ell\le0\) 即可。

当 \(k\equiv0\pmod3\)，五个代表共用 \(z+xv\)，位置及权重为

\[
 x_r=(0,1,-1,-4/3,-7/3),\qquad a_r=(12,-8,-4,4,-4).
\]

\(\sum a_r=\sum a_rx_r=0\)。对任意凸函数 \(G\)，有 \(\sum a_rG(x_r)\le0\)。验证只需在五个有序结点算 \(\sum a_r(x_r-y)_+\)，依次为 \(0,-4,-4,-8,0\)。凸函数的结点线性插值是一个仿射函数加这些折线的非负组合。令 \(K=(u/(\rho-7u/3))^2\)，上面的二阶导数估计给 \(F''\ge-K\)。于是 \([F(x)]_++Kx^2/2=\max(F(x)+Kx^2/2,Kx^2/2)\) 是凸函数。代入并用 \(-\sum a_rx_r^2/2=40/3\)，得到

\[
 H_\ell\le C_0(u):=\frac{40}{3}\left(\frac{u}{\rho-7u/3}\right)^2 .
\]

取正部可能在任何结点改变活跃层数，上述凸性依然成立。另一部分线使用同一个弱支限额。统一的整数必要条件是

\[
 N>\frac{R(t,X)-24u B_2(t)/\log(1/\rho)}{C_j(u)},\qquad
 j=\begin{cases}0,&3\mid k,\\1,&3\nmid k.\end{cases}
\]

固定子窗时用最有利输入角及最低能量下界化 \(R\)，用最高能量和 \(g_2\) 下端上界化 \(B_2<296.008804\)，并用 \(u_{\max}\) 上界化扣除量和分母。所有数均向下取整，表内等号一律排除。

| \(\mu_{\min}\)（GeV） | \(h_{\rm cap}\)（GeV） | 弦 | 改进端点 | \(3\nmid k\) | \(3\mid k\) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| \(10^{13}\) | 130 | \(6.22939\times10^{11}\) | \(6.25\times10^{11}\) | \(2.49149\times10^{12}\) | \(5.74786\times10^{22}\) |
| \(10^{14}\) | 130 | \(8.58110\times10^{12}\) | \(8.60\times10^{12}\) | \(3.43209\times10^{13}\) | \(7.91784\times10^{24}\) |
| \(10^{14}\) | 100 | \(1.12646\times10^{13}\) | \(1.129\times10^{13}\) | \(4.50540\times10^{13}\) | \(1.35121\times10^{25}\) |
| \(10^{17}\) | 130 | \(1.56131\times10^{16}\) | \(1.567\times10^{16}\) | \(6.24462\times10^{16}\) | \(1.44063\times10^{31}\) |

## KK 范围、固定见证与复算

短线的次格点质量至少 \(M_{\rm KK}/2\)，因为 \(G_u\succeq I\)，两个严格低于 \(M_{\rm KK}/2\) 的格点会相距不足 \(M_{\rm KK}\)。最近格点并列时二者都在该界之上或等于该界。正磁激发首个可能质量为 \(M_{\rm KK}\sqrt{\sqrt3/\pi}>M_{\rm KK}/\sqrt2\)。正标量 KK 的下一层大于 \(M_{\rm KK}/2\)，原规范零模之上的非零格动量质量至少 \(M_{\rm KK}\)。原长线读不到超荷角色，满秩线平坦扭转可由平移吸收，故其完整家族的正层逐层普适。在固定 \(M_{\rm KK}\) 时，本文认证窗精确取给定窗与 \(\mu\le M_{\rm KK}/10\) 的交集。例如 \(M_{\rm KK}=10^{16}\,\mathrm{GeV}\) 时只覆盖 \(10^{13}\) 到 \(10^{15}\,\mathrm{GeV}\)。覆盖整个高窗要求 \(M_{\rm KK}\ge10^{18}\,\mathrm{GeV}\)。窗中可有远低于 \(M_{\rm KK}\) 的最近 Dirac 层，其开启已计入。能量高于 \(M_{\rm KK}/10\) 的点在量词域外，包括载有多个非普适 KK 层或规范 KK 模的情形。这是固定一圈模型的必要条件。高重数时能否使用微扰展开、重拟合低边界后会怎样、或者有限固有时与类空方案的替代数界，都需要各自计算。 [原磁谱与标尺](ch39-three-chiral-vectorlike-resonance-extension.md#完整塔的有理相位盒) · [标量和规范 KK](ch39-six-short-pairs-bulk-higgs-gauge-witness.md#相位盒与完整阈下谱) · [c93ba236 的低能重提取](ch39-relative-dirac-boundary-scheme.md#轻带电态对低能输入的直接影响)

秩九的绕数 26 见证有六条新增短线，中心输入给 \(12665753268.28<\mu_*/\mathrm{GeV}<12665753268.30\)、\(h\simeq124.55864\,\mathrm{GeV}\) 和 \(29.44018<A_*<29.44019\)。交点低于高窗下端约 790 倍。该相位盒证书和上述方程均已复跑。任务所给标识 532584080 与本地文件版本的对应关系尚待独立核验，数值以具名证书为准。 [秩九见证](ch39-six-short-pairs-bulk-higgs-gauge-witness.md#两个对数方程) · [秩九原复算](ch39-six-short-pairs-bulk-higgs-gauge-witness.py)

固定高重数见证取 \(\mu=10^{14}\,\mathrm{GeV}\)、\(M_{\rm KK}=10^{16}\,\mathrm{GeV}\)、\(h=100\,\mathrm{GeV}\)、周期自旋及 \(k=1\)。\(48\,000\,000\,000\,000\) 个夸克对偶线对加三个轻子对偶线对和原短线，总计 \(96\,000\,000\,000\,007\) 条短线。其中有 \(48\,000\,000\,000\,000\) 条活跃夸克线和五条活跃轻子线。新脚本从表示迹独立构造 \(p\) 和另一行 \(v=(-115,333,-218)/84\)。后者消去 SM 跑动及共同位移。脚本重放两行投影的端面符号、对第一参数的单调性与 \(A_*>19\) 的界，保留原证书根盒 \(99.05<z/\mathrm{GeV}<99.08\)、\(30000<m/\mathrm{GeV}<40000\)。由第一行的唯一连续根和第二行端点的异号得到正值交点。该见证的总线数约为本窗 \(k=1\) 下界的 2.13 倍，活跃线数约为下界的 1.07 倍。尖阈值逆耦合对 \(\log\mu\) 分段凹，原见证边界和交点为正，故两端之间三支全正。 [高重数见证及根盒](ch39-light-higgs-minimal-lepton-pair-count.md#任意线数时的尖阈值反例) · [原高重数复算](ch39-light-higgs-minimal-lepton-pair-count.py)

在本目录运行下述命令。脚本核验源字节摘要，从原场表计算有理迹，遍历自旋及模三剩余类，并用单线程 192 位 Arb 验证严格数界与两个见证的数值断言。解析证明覆盖相位、能量与质量的连续量词。 [本次复算脚本](ch39-positive-high-window-higgs-multiplicity.py)

~~~sh
python3 -B ch39-positive-high-window-higgs-multiplicity.py
~~~

本次复算退出码为 0。第 39 章原四问仍开放。这个约束属于第一问中指定的轻体希格斯、一圈跑动及固定边界模型。 [原书 §33.9 四问](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [附卷四问总账](https://github.com/the-omega-institute/trureturing-books/blob/main/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md)
