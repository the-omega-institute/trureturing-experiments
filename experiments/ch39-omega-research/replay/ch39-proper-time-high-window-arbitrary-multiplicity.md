# 光滑固有时下进入高能统一窗需要多少重数

取统一能窗 \(10^{13}\le\mu/\mathrm{GeV}\le10^{17}\)，配对质量差至多 \(h\le130\,\mathrm{GeV}\)。在原 1 TeV 输入盒、原费米场表和正的共同逆耦合下，若额外复希格斯型标量的曝光量至多为 80，有限四维谱需要超过 \(\exp(10^{18})\) 个带荷 Dirac 多重态才能交汇。如果全部配对质量都低于 \(10^9\mu\)，则任意重数都不能交汇。保留原短磁线的无限 KK 层时，若 \(M_{\rm KK}\ge10^{13}\,\mathrm{GeV}\)，同一标量条件给短线数 \(S\) 的界 \(\log S>10^{18}-90\)。原单份体希格斯在 \(M_{\rm KK}\ge0.7\mu\) 时满足该标量条件。

## 场表、边界与弱支预算

沿用五个带荷 Dirac 表示 \((Q,U,D,L,E)\)、未破缺的规范零模顶角以及三个原手征家族。每个配齐的场组满足 \(|m_U-m_Q|,|m_D-m_Q|,|m_E-m_L|\le h\)。短线模型中 \(h=\sqrt2 M_{\rm KK}\operatorname{dist}(3(x-y),\mathbb Z)\)。三个配对可各自整格平移，质量向量相差一个范数为 \(h\) 的位移。磁层及重数相同，故配对覆盖全塔。130 GeV 的假设约束这个几何质量。原参考谱的完整家族只给三支共同位移。以下弱支预算使用物理谱的正物质贡献，或已计入相应共同匹配的绝对逆耦合。若只给参考减法后的有符号弱支，还需独立给出正曝光量预算。 [b4268aef 源模型](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [源程序](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py) · [c93ba236 的边界与绝对匹配](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-relative-dirac-boundary-scheme.md) · [整格质量配对](ch39-light-higgs-minimal-lepton-pair-count.md#局域汤川项与质量配对)

设 \(\mu_0=10^3\,\mathrm{GeV}\)、\(t=\log(\mu/\mu_0)\)、\(A_i=4\pi/g_i^2\)，其中 \(g_1=\sqrt{5/3}\,g_Y\)。源输入盒中心为 \((0.467453,0.63811,1.0583)\)，独立边际半宽为 \((0.000027,0.00003,0.0030)\)。基线 \(b=(41/10,-19/6,-7)\) 包含一个无质量近似的复希格斯双重态。额外 Dirac 模的逆耦合变化为 \(-b_r W_\mu(m)/(2\pi)\)，其中 \(b_r=4T(r)/3\)，
\[
 W_\mu(m)=\frac12\int_{\mu^{-2}}^{\mu_0^{-2}} e^{-sm^2}\frac{ds}{s},
 \qquad W_\mu(0)=t .
\]
以 \(X_r\) 表示各 Dirac 表示的曝光量之和，以 \(X_H^+\) 表示额外复希格斯型标量的曝光量。用实际轻标量质量替换基线时，记 \(\ell=t-W_\mu(h)\)，保留原近似时取 \(\ell=0\)。额外标量与这项替换分别给 \(X_H^+\) 与 \(-\ell\)，两者的系数均为 \(b_H=(1/10,1/6,0)\)。 [c93ba236 的输入盒](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-spacelike-vacuum-polarization-dirac-thresholds.md) · [Antusch、Hinze、Saad 表 2](https://arxiv.org/html/2510.01312v2#Sx1.T2) · [原标量计数](ch39-rank-five-light-higgs-proper-time-bound.md#希格斯轻模与正质量-kk-模)

原投影 \(P_t\) 给 \(p=21P_t=(5,-9,4)\)。有 \(p\cdot\mathbf1=0\)、\(p\cdot b=21\)、\(p\cdot b_r=(-12,8,4,-4,4)_r\)，且 \(p\cdot b_H=-1\)。令 \(t_0=2\pi p\cdot A(\mu_0)/21\)。倒耦合坐标盒的八角给 \(16.26339<t_0<16.45117\)。交汇时
\[
 21(t-t_0)=8(X_Q-X_U)+4(X_Q-X_D)+4(X_L-X_E)+X_H^+-\ell .
\]
三个正向差值分别以 \(Q,Q,L\) 的质量为准。其弱系数为 \(b_{2,Q}=2\)、\(b_{2,L}=2/3\)，所以 \(12X_Q+4X_L=6(2X_Q+(2/3)X_L)\)。由 \(A_2(\mu)>0\) 得
\[
 2X_Q+\frac23X_L<B_2(t):=\frac{8\pi^2}{0.63808^2}+\frac{19}{6}t+\frac{\ell}{6}.
\]
额外物质的弱贡献均非负，包括额外标量的 \(X_H^+/6\)。这里把后者从支出中放宽，只保留费米预算。由 \(1-e^{-z}\le z\) 得 \(0\le\ell\le h^2/(2\mu_0^2)\) 和 \(B_2<297\)。置 \(c=0.03\)，用 \(\ell\) 的统一上界替入，\(21(t-16.45117)-6cB_2(t)\) 的下界随 \(t\) 增加。在 \(t=10\log10\) 检查即得整个能窗的余量 \(>90\)。 [原两投影与边际盒](ch39-light-higgs-minimal-lepton-pair-count.md#两个投影与输入盒)

## 分段相对界与有限四维谱

对 \(m>0\)，
\[
 |W_\mu'(m)|=\frac{e^{-(m/\mu)^2}-e^{-(m/\mu_0)^2}}{m}
 \le\min\{m/\mu_0^2,1/m\}\le 1/\mu_0 .
\]
零处取连续延拓。对 \(m\le m_*=10^5\,\mathrm{GeV}\)，在原积分中保留 \([\mu^{-2},(10m_*)^{-2}]\) 得 \(W_\mu(m)\ge e^{-0.01}\log(\mu/(10m_*))\)。由此 \((W_\mu(m)-W_\mu(m+h))/W_\mu(m)<0.0082\)。

对 \(m>0\)，在原窗内将 \(e^{-m^2s}ds/s\) 归一作概率测度。相对差至多 \((2mh+h^2)\mathbb E[s]\)。以 \(a=\mu^{-2}\) 起始的平移指数分布 \(a+\mathrm{Exp}(m^2)\) 按非增权 \(s^{-1}\mathbf1_{s\le\mu_0^{-2}}\) 重加权得到该测度。递增变量与非增权的协方差非正，故 \(\mathbb E[s]\le a+1/m^2\)，于是
\[
 \frac{W_\mu(m)-W_\mu(m+h)}{W_\mu(m)}
 \le (2mh+h^2)\left(\frac1{\mu^2}+\frac1{m^2}\right).
\]
令 \(m_{\rm cut}=10^9\mu\)。在 \(m_*\le m\le m_{\rm cut}\)，右侧不超过 \(2h10^9/\mu+h^2/\mu^2+2h/m_*+h^2/m_*^2<0.028602<c\)。若配对差为正，则 \(Q\) 或 \(L\) 的质量就是该对的较小质量，故能直接用其曝光量乘 \(c\)。固定任意 \(h>0\) 时，\(s\ge a\) 也给 \(W_\mu(m+h)/W_\mu(m)\le e^{-(2mh+h^2)/\mu^2}\)。随 \(m\to\infty\)，相对差趋于 1。

把正的配对差按其较小质量分开。质量在 \(m_{\rm cut}\) 以内的总投影至多 \(6cB_2\)。令 \(L_*=10^{18}\)，对超重项有 \(z=(m/\mu)^2>L_*\)。用 \(1/s\le\mu^2\) 得
\[
 W_\mu(m)\le\frac{e^{-z}}{2z}<\frac{e^{-L_*}}{2L_*}.
\]
有限谱中，计重数的一个带荷 Dirac 多重态至多承载 12 的超重差值权。故超重投影至多 \(6N e^{-L_*}/L_*\)。交汇需要超重投影 \(>90-X_H^+\)，所以在 \(X_H^+\le80\) 时有 \(N>(10L_*/6)e^{L_*}>\exp(10^{18})\)。只有基线轻标量时，超重投影须超过 90。若 \(h=0\)，所有配对差都为零，在该标量上限下直接排除交汇。如果有效四维场表的质量上限取 \(1.3\times10^{19}\,\mathrm{GeV}\)，它低于整个能窗中的最小 \(m_{\rm cut}=10^{22}\,\mathrm{GeV}\)，也排除任何重数的交汇。该上限是一个条件式例子，参照原书给出的普朗克量级。 [原书的普朗克能标](https://github.com/the-omega-institute/trureturing-books/blob/main/books/quantum-geometry/zh/ch39-s09-unified-arc-forces-and-planck-convergence.md)

## 无限 KK 层与单份体希格斯

置 \(M=M_{\rm KK}\)、\(\tau=sM^2\)。每条短线每个带荷表示的无量纲热迹为
\[
 K(\tau)=\sum_{n\in\mathbb Z^2}e^{-\tau G[n+u]}
 \left(1+\frac{2}{e^{\tau\sqrt3/\pi}-1}\right),
 \qquad G=\tfrac13\begin{pmatrix}4&1\\1&4\end{pmatrix}\succeq I.
\]
一维平移高斯和的 Poisson 傅里叶系数均为正，故整数平移时最大。积分比较给该最大值 \(\le1+\sqrt{\pi/\tau}\)。在 \(0<\tau\le1\)，因 \(\sqrt3/\pi>1/2\)，磁因子至多 \(5/\tau\)。再用热迹单调性，得 \(K(\tau)\le40\max(1,\tau^{-2})\)。该界包含配对质量恰为零的层，亦保证在有限正下端的曝光量积分中绝对收敛。原长线和满秩线在规范差中逐层抵消。其弱支正贡献只会减少可用预算。 [原短线热谱及磁层重数](ch39-global-finite-energy-dirac-threshold-window.md#精确热谱和投影)

对 \(z>L_*\) 写 \(e^{-z}=e^{-(1-1/L_*)z}e^{-z/L_*}\)。每表示的超重曝光量至多
\[
 \frac{e^{-L_*+1}}{2L_*}\,K\!\left(\frac{(M/\mu)^2}{L_*}\right).
\]
若 \(M\ge10^{13}\,\mathrm{GeV}\)，此处热时间在整个窗内至少 \(10^{-26}\)，故 \(K\le40\cdot10^{52}\)。每短线有 \(12+4=16\) 的总差值权。全超重投影至多 \(8S(40\cdot10^{52})e^{-L_*+1}/L_*\)。令该量 \(>10\) 得 \(\log S>L_*-90\)。\(S\) 数原短线及新增对偶短线，允许每条线有无限 KK 层。其他塔若给定热迹上界，可直接代入同一尾公式。

单份最小耦合体希格斯用自己的格子 \(G_4=I+\mathbf1\mathbf1^{\mathsf T}\)。轻模 \(n=0\) 已由 \(\ell\) 计入。对 \(n\ne0\)，\(G_4[n]\) 是正偶数，所以质量平方至少 \((\sqrt2-h/M)^2M^2>1.99M^2\)，这里 \(M\ge0.7\mu\)。在 \(\tau=1\) 的全格热迹 \(<64\)，所以正重层在 \(\tau\ge1\) 由 \(64e^{-1.99(\tau-1)}\) 控制。在 \(\tau\le1\)，四维格和至多 \(64\tau^{-2}\)。当 \(M\ge\mu\) 时，把积分上端放至无穷，分母 \(\tau\) 用 1 下界，得 \(X_H^+<64/(2\cdot1.99)<16.1\)。当 \(0.7\mu\le M<\mu\)，还需从 \((M/\mu)^2\) 积至 1，额外曝光量至多 \(16((10/7)^4-1)\)，合计 \(X_H^+<67\)。 [原标量倒格与平方隙](ch39-rank-five-light-higgs-proper-time-bound.md#希格斯轻模与正质量-kk-模)

标量上限有独立内容。允许独立复希格斯型标量时，用中心输入、\(\mu=10^{13}\,\mathrm{GeV}\) 和基线轻模，令 \(X_H^+=21(t-t_0)\) 可满足第一投影。第二个原投影 \(P_V\) 有 \(P_V b_H=11/21\)，故一组等质量 \(L,E\) 可提供所欠 \(V_0-(11/21)X_H^+\)，其中 \(V_0=2\pi P_V A(\mu_0)\)。脚本验证八个等质量标量和一组 \(L,E\) 的目标曝光量可由 \([\mu_0,\mu]\) 内的质量取到，弱支支出 \(<40\)。若保留五表示全场表，加一组足够重的等质量 \(Q,U,D\)，把其共同曝光量加到 \(L,E\) 的目标即可保持两个投影和正弱支。若单份标量塔低至 \(M<0.7\mu\)，本报告给出的费米重数界仍以实际标量曝光量为条件。

## 尖阈值对照与超重的形式交点

原构造在 \(\mu=10^{14}\,\mathrm{GeV}\)、\(M=10^{16}\,\mathrm{GeV}\)、\(h=100\,\mathrm{GeV}\) 用 \(4.8\times10^{13}\) 个夸克对偶线对。\(Q\) 质量在 \(\mu\) 下方约 \(99.06\,\mathrm{GeV}\)，\(U\) 刚好在上方，\(D\) 在 \(Q\) 下方约 \(100\,\mathrm{GeV}\)。尖阈值的 \(Q\) 每份曝光量只有约 \(10^{-12}\)，\(U\) 为零，所以可在有限弱预算中容纳大量层。换成固有时核，在 \(m=\mu\) 已有 \(W_\mu(\mu)>0.10969\)。同一谱仅这批 \(Q\) 的弱支支出就 \(>9\times10^{12}\)，远高于 297。尖阈值交点的共同逆耦合大于 19。用该处的 SM 弱基线 \(A_2^{\rm SM}<48\) 作比较，刚开启的 \(Q\) 给物种增强量 \(\alpha_2\sum T_2/(4\pi)>10^{11}\)。因此这组尖阈值模型交点超出了可控微扰一圈的物理解释范围。 [原尖阈值几何见证与根盒](ch39-light-higgs-minimal-lepton-pair-count.md#任意线数时的尖阈值反例)

允许任意有限重数和任意大的质量时，光滑处方也有形式交点。用中心输入、\(\mu=10^{14}\,\mathrm{GeV}\)、\(h=100\,\mathrm{GeV}\) 和基线轻标量，取 \(K\) 组夸克 \(m_Q=m,\ m_U=m_D=m+h\)。令 \(D=21(t-t_0)\)、\(m_b=10^{26}\,\mathrm{GeV}\) 及 \(F(m)=12(W_\mu(m)-W_\mu(m+h))\)。取 \(K=\lceil D/F(m_b)\rceil\)。\(F\) 正、连续且趋零，故存在 \(m\ge m_b\) 使 \(KF(m)=D\)。定义 \(r=W_\mu(m+h)/W_\mu(m)\le e^{-2}<0.136\)。令 \(z_b=(m_b/\mu)^2=10^{24}\)。在变量 \(u=m_b^2s\) 下保留 \([z_b,z_b+1]\)，给 \(W_\mu(m_b)\) 的下界 \(e^{-z_b-1}/[2(z_b+1)]\)。全积分上界为 \(e^{-z_b}/(2z_b)\)。由这两界和 \(r\le e^{-2}\) 得
\[
 10^{24}<\log K<10^{24}+70 .
\]

此时夸克的第二投影为 \((t-t_0)(90-111r)/[12(1-r)]\)，还欠 23 至 27 的曝光量。取两组各自等质量的 \(L,E\) 即可补齐，每组目标小于 13.5。要得到 \(K\) 份完整五表示组，余下 \(K-2\) 组可取等质量 \(L,E\) 使其正曝光量合计小于 1，再从前两组的目标中扣回。弱支总支出小于 60，低于中心输入本身的弱预算。共同逆耦合为正，且 \(\partial_t W_\mu(m)=e^{-(m/\mu)^2}\) 随 \(t\) 增加，三支逆耦合均凹，所以从正的共同起点到交点全程保持正值。取 \(z=(m/\mu)^2\)，用 \(D=KF(m)\le6Ke^{-z}/z\)，即使在 \(Q\) 的物种增强量中乘上 \(e^{-z}\)，仍有 \(\alpha_2(3/2)Ke^{-z}/(4\pi)>10^{22}\)。该谱的夸克质量也远高于上述有效理论上限。它是超出微扰物理适用范围的四维形式解。其几何实现和实际零点选择均待推导。

## 复算与范围

~~~sh
python3 -B ch39-proper-time-high-window-arbitrary-multiplicity.py
~~~

脚本固定 b4268aef、c93ba236 和尖阈值证书在工作树中的源文件摘要，复用原场表和尖阈值根盒，用有理数与单线程 192 位 Arb 验证输入角点、相对界、热迹常数和形式交点的区间条件。全域不等式与存在性由上述推导给出。以 python-flint 0.9.0 复算退出码为 0。 [复算程序](ch39-proper-time-high-window-arbitrary-multiplicity.py)

结果适用于固定共同边界、配对正物质谱、指定规范顶角与固有时一圈核。类空动量减除的超重衰减另需估计。轻希格斯几何质量与物理极点质量的联系、富含带荷态时的低能匹配与高圈控制均需要各自的输入。从同一主联络无拟合推出规范与电弱尺度、相互作用的手征三代、味谱与质子选择定则、洛伦兹引力与绝对尺度的原四问均仍开放。 [《量子计算的几何直觉》§33.9](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [《Omega 统一论》第十五章](https://github.com/the-omega-institute/trureturing-books/blob/main/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md)
