# 两枚固定实际零点的原差钟中性读数锐 Fourier 次数

固定第 \(1665780304\) 和 \(2852211511\) 枚正 \(\zeta\) 零点。沿用各自的首钟 \(u\)、有号差钟 \(d\)、两档体质量模型及其全顶带规范匹配。在 \(t=\log(\mu/(1\,\mathrm{TeV}))=26.90320645\) 上，原证书覆盖 \(y_t(1\,\mathrm{TeV})\in[0.8573,0.8659]\) 的完整区间，两枚的规范逆耦合绝对极差分别严格小于 \(0.0001421\) 与 \(0.0001090\)。差钟以周为单位，仍是 \(d=k-(\theta_{804}-\theta_{724})\gamma/(2\pi)\)，其中 \(k\) 为最近整周，\(\theta_s=\arccos(1-s/1734)\)。[实际编号和全塔匹配][zeros]

六面味模型的零差钟坐标为 \(A=c_{\mathrm{six}}(0)\)。只把味坐标放宽为 \(c(d)=A\,p(2\pi d)\)，固定原六面的 \(U(c)=|V_{ub}|^2\) 和有号 Jarlskog 不变量 \(J(c)\)。取第 11661 枚零点的原六面参考 \((U_0,J_0)\)。在任意实三角多项式 \(p\) 满足 \(p(0)=1\) 且 \(|p(t)|\le1\) 对整圆成立的前提下，令两枚编号各自满足
\[
\big|U(c(d))/U_0-1\big|<0.001,\qquad
\big|J(c(d))/J_0-1\big|<0.001 .
\]
所需的最小 Fourier 次数恰为 **254897**，由 \(p(t)=\cos(254897t)\) 达到。次数是非零 Fourier 项中最大的绝对频率，允许正弦项及任意有符号的实三角系数。[六面投影和共同参考][flavor] · [Arb 复算][replay]

## 整圆幅度如何限制原点附近的下降

设 \(K\ge1\) 且 \(\deg p\le K\)。则
\[
p(t)\ge\cos(Kt)\qquad (|t|\le\pi/K).
\]
若有 \(0<\theta<\pi/K\) 满足 \(p(\theta)<\cos(K\theta)\)，取充分小的 \(\delta>0\)，再取 \(0<\varepsilon<1-\cos\delta\)。由严格反设及连续性，可同时令 \(\theta<(\pi-\delta)/K\) 且
\[
F(\theta)<0,\qquad F(t)=(1-\varepsilon)p(t)-\cos(Kt+\delta).
\]
在 \(t_j=(j\pi-\delta)/K\) 处，\(|(1-\varepsilon)p(t_j)|\le1-\varepsilon\)，故 \(F(t_j)\) 有与 \((-1)^j\) 相反的严格符号。又 \(F(0)=1-\varepsilon-\cos\delta>0\)。四点 \(t_0,0,\theta,t_1\) 上依次为负、正、负、正，在 \((t_0,t_1)\) 中至少产生三个互异零点。其余 \(2K-1\) 个区间 \((t_j,t_{j+1})\) 各至少有一根，故在长度 \(2\pi\) 的区间内部至少有 \(2K+2\) 个互异零点。对 \(z=e^{it}\)，乘 \(z^K\) 将 \(F(t)\) 对应的 Laurent 多项式变成次数至多 \(2K\) 的普通多项式。该多项式非零，因为 \(F(0)>0\)。零点数矛盾。对负 \(t\) 应用同一论证于 \(p(-t)\)。在 \(t=0\) 有等号，在 \(t=\pm\pi/K\) 用全圆下界 \(p(t)\ge-1\)。\(K=0\) 时 \(p\equiv1\)。

## 第一枚零点排除所有较小次数

第一枚的完整差钟盒在 \((-9.33795355399\times10^{-8},-9.33795355397\times10^{-8})\) 周。令 \(r=0.02380213024\)。纯有理比较给出
\[
254896.64<\frac{r}{9.33795355399\times10^{-8}}<254897 .
\]
因此 \(1\le K\le254896\) 时 \(K|d|<r<1/2\)。交错比较和余弦在 \([0,\pi]\) 上的单调性给出 \(c(d)\ge A\cos(2\pi r)\)，这里 \(A>0\)。\(K=0\) 的 \(c(d)=A\) 也满足该界。[差钟盒][zeros] · [有理比较][replay]

已公开的全域证书给出 \(U'(c)<-0.000912273\) 于 \([-1,1]\)。复算用谱投影在 512 个闭格上逐格重验该界，并直接在 \(c=A\cos(2\pi r)\) 上验证 \(U(c)/U_0-1<-0.0010006829\)。由于 \(U\) 递减，所有上述次数在第一枚的整个差钟盒上都违反 \(U\) 的千分之一条件。[全域单调性][monotonic] · [边界投影复算][replay]

## 两个完整钟盒上的达到证书

取 \(K=254897\)。Arb 以 256 位计算同一个六面参考，得到 \(A\simeq0.9988104268918618605713\)、\(U_0\simeq1.3927824\times10^{-5}\)、\(J_0\simeq3.116993528755470472573\times10^{-5}\)。程序以各自整个差钟盒计算坐标和两项相对误差。首钟仍由原证书固定，在这项中性读数里只出现差钟。表中误差是严格上界。[完整钟盒][zeros] · [同一参考和两盒复算][replay]

| 正零点编号 | 差钟盒（周） | \(U\) 相对误差 | \(J\) 相对误差 |
| ---: | --- | ---: | ---: |
| 1665780304 | \((-9.33795355399,-9.33795355397)\times10^{-8}\) | 0.000998647 | 0.000609971 |
| 2852211511 | \((+9.34152325953,+9.34152325955)\times10^{-8}\) | 0.000440956 | 0.000269287 |

在本目录或公开复算包的解包根目录，使用 Python 3.12 和 python-flint 0.9.0 运行下列命令。

~~~sh
python3 -B ch39-native-neutral-fourier-degree.py
~~~

## 第 39 章第一问的证据范围

《OMEGA MATH》所引的冻结声明 \(\texttt{riemannHypothesis : RiemannHypothesis}\) 给出经典 \(\zeta\) 的非平凡零点全在临界线上。两枚指定编号的有限算术证据来自独立的全临界带计数、Hardy \(Z\) 异号与高度盒细化。此处的锐界来自书面交错证明与六面模型的区间计算。它依赖固定编号、尺度、原差钟、无额外偏置的归一化 \(c=A p\) 和整圆幅度约束。第一问仍缺少从同一物理作用导出额外函数 \(p\) 与选择真空的机制。其他尺度、带偏置或改变归一化的读数，以及一般作用的动力学，各有自己的输入与判定问题。[OMEGA MATH][omega] · [冻结 RH][rh] · [有限算术和模型输入][zeros]

[replay]: ch39-native-neutral-fourier-degree.py
[zeros]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[flavor]: https://github.com/the-omega-institute/trureturing-experiments/blob/94af00fe098389e18a50d5f2740b493ab236384c/experiments/ch39-omega-research/replay/ch39-two-gauge-zeros-minimal-flavor-character.md
[monotonic]: https://github.com/the-omega-institute/trureturing-experiments/blob/1e48b7f0d08621eddb80d55d87d6851e4dad9168/experiments/ch39-omega-research/replay/ch39-native-q1-q3-all-scale-exclusion.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
