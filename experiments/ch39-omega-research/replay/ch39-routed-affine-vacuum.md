# 路由平移商的中性、二次角色与短线真空

取 \(r=29\)、\(M=609\)、\(N=21M=12789\)、\(b=19^{609}\)、\(\lambda=5\times10^{-8}\) 和微温 \(\lambda^2\)。在指定整周平坦壁或每个固定且充分靠壁的平滑味联络 \(A\) 上，把汇平移作规范商，再取余下 \(C_{28}\) 的中性或二次角色。各扇区在原微观相位优化后的短线圆上都有唯一的最小绝对角 \(6.899<10^9t<6.8995\)，有向角各有一对反射极小。沿用原五塔、自旋 0011、两档 168 个周期复标量及阈值处方，同一能标约 \(3.7558851272\times10^{14}\,\mathrm{GeV}\) 仍给全顶带规范极差 \(<0.000736\)。[原全圆势与规范流][baseline]

## 扭迹和归一

把汇标号识别为 \(\mathbb F_{29}\)。用首标记发往 \(0\) 的唯一代表构成平移轨道基。原空间维数 \(D=29^N b^{29}\)，商空间维数 \(I=D/29\)。仿射守恒的对角权在每条平移轨道上恒定，因而普通归一迹就是原 \(Z\)。

在商基上，阶 \(d>1\) 的乘数固定任一路由代表时，每枚标记都发往 \(0\)。余下 28 个汇形成 \(28/d\) 条循环，每圈的壳列基标签相同。活跃汇有 \(b\) 个壳列标签，其读出与未用汇无关。令 \(Z_{\rm one}\) 为在全送一汇的条件下按条件迹维数归一的配分。该乘数的加权迹为 \(b^{1+28/d}Z_{\rm one}\)。用酉投影 \(P_j=28^{-1}\sum_{a=0}^{27}e^{-2\pi ija/28}U^a\) 同时取加权迹和维数，得到
\[
 K_j=\sum_{d\mid28,\,d>1}c_d(j)b^{28/d},\qquad
 \dim W_j=\frac{I+bK_j}{28},\qquad
 Z_j=\frac{Z+\eta_jZ_{\rm one}}{1+\eta_j},\qquad
 \eta_j=\frac{bK_j}{I}=\frac{K_j}{29^{N-1}b^{28}} .
\]
在 \(d=2,4,7,14,28\) 的顺序下，Ramanujan 和的中性系数为 \((1,2,6,6,12)\)，二次系数为 \((1,-2,6,6,-12)\)。因此
\[
 K_0=b^{14}+2b^7+6b^4+6b^2+12b,\qquad
 K_{14}=b^{14}-2b^7+6b^4+6b^2-12b .
\]
整数复算给出 \(0<K_{14}<K_0<27b^{14}\) 和 \(27\cdot10^{10901}<19^{8526}\)。[整数复算][script]

对原均匀路由的任意仿射不变正 Boltzmann 权，且空汇与标记角解耦，\(Z\ge p_0 Z_{\rm one}\)，其中 \(p_0=29^{1-N}\) 是全标记送往任一汇的概率。写 \(\delta=27b^{-14}<10^{-10901}\)。由 \(\eta_j<p_0\delta\) 与 \(Z_{\rm one}/Z\le p_0^{-1}\)，得到 \(\lvert Z_j/Z-1\rvert<\delta\)。原模型的正 Fourier–Bessel 权和三角不等式使统一相位对齐逐路由达到最大值，含全送一汇的路由。正混合继承这组相位最优点。[相位对齐][baseline]

## 全圆余量与角的次序

以 \(x=2\sin(\pi t)/\lambda\) 倾斜，令 \(Y=V/N\in[-1/2,1]\)、\(K=\log Z/N\)、\(R=K'\)、\(\widehat K_j=\log Z_j/N\)。扇区的倾斜分布是原倾斜分布和全送一汇倾斜分布的混合，后者的权重 \(\alpha=\eta_j Z_{\rm one}/(Z+\eta_j Z_{\rm one})<\delta\)。两项 \(\log(1+\eta_j Z_{\rm one}/Z)\) 与 \(\log(1+\eta_j)\) 均在 \([0,\delta)\)。由混合均值、方差公式，
\[
 |\widehat K_j-K|<\delta/N,\qquad
 |\widehat K_j'-R|<\tfrac32\delta,\qquad
 |\widehat K_j''-R'|<\tfrac{45}{16}N\delta .
\]
末式使用宽度 \(3/2\) 给出的方差上界 \(9/16\)，以及两均值差平方上界 \(9/4\)。对角以周为单位应用链式法则，\(H_j=F_A-\lambda^2\widehat K_j\) 满足
\[
 |H_j-H_A|<\lambda^2\delta/N,\qquad
 |H_j'-H_A'|<5\times10^{-7}\delta,\qquad
 |H_j''-H_A''|<1.5\times10^6\delta .
\]
数值系数用 \(\pi<22/7\) 和 \(N=12789\) 核验。[常数复算][script]

全圆比较使用缩放能量 \(10^{18}H\)。16 个外侧闭盒的原能量下界超过 \(6.89925\) 纳周试探能量上界 \(10^{-6}\) 以上，两点的投影扰动和小于 \(10^{-6}\)。原试探能量上界小于 \(-10^{-6}\)。在 \([6.85,6.95]\) 纳周，原曲率 \(>2.3049\)，投影曲率 \(>2.3048\)。在 \(6.899\)、\(6.8995\) 纳周，原导数分别小于 \(-7.1\times10^{-13}\)、大于 \(6.1\times10^{-13}\)，投影改变量小于 \(10^{-14}\)。在 \(17.25\) 纳周至 \(4\times10^{-5}\) 周，原恢复力和 \(\widehat K_j'\le1\) 保证正导数。更远处 \(Z_j\le e^{Nx}\)，原远区势下界严格为正。[Arb 复算][script] · [原恢复力与远区界][baseline]

在对齐的任意 \(x>0\)，令 \(g(u)=\log((7e^u+12e^{-u/2})/19)\)。\(g(0)=0\)，且 \(g''>0\)。有至少两汇荷载的路由 \(n_a\) 满足 \(\sum_a M g(xn_a/M)<M g(xN/M)\)，其响应 \(\sum_a(n_a/N)g'(xn_a/M)\) 也严格小于 \(g'(xN/M)\)。因此 \(Z_0>Z_{14}>Z\)，在极小窗内 \(H_0'<H_{14}'<H_A'\)。三个唯一绝对角的次序为 \(t_{\rm full}<t_{14}<t_0\)，每个扇区相对完整迹的位移小于 \(2.2\times10^{-7}\delta\) 周。原规范流在整个闭角盒及两个符号上给出共同能标 \(u=\log(\mu/(1\,\mathrm{TeV}))=26.65176\)，覆盖 \(y_t(1\,\mathrm{TeV})\in[0.8573,0.8659]\)。[原规范流证书][baseline]

## 联合荷与手征核

各源 \(s\) 的荷由 \(J_{sa}=\sum_h n_{sh}K_{ha}\) 记录，其中 \(h\) 枚举汇，\(a\in\{0,1,2\}\) 枚举壳角色。原全角族的对角作用由整个 \(J\) 给出。至少两汇的路由在仿射群下自由，因为固定两个不同汇的仿射变换为单位元。对于全送一汇，只有活跃壳列贡献 \(J\)，其余汇提供乘法置换表征。

写 \(J^*\) 为每源荷 \((M^2,0,0)\)。若 \(J\ne J^*\)，按首次送达顺序选第一个含非零角色的已用汇，再选最早的该类壳。把该角色的六个标签作三对互换。此对合保持联合荷并与剩余乘法交换。把原态送至配对态的乘数须固定所有已用汇，无法改动所选标签，所以对合配对不同轨道，每轨道对在每个角色贡献偶维。

按 \(d=1,2,4,7,14,28\) 排列，全空间迹模 56 为 \((27,27,1,27,27,1)\)，\(J^*\) 的迹为 \((7,7,21,7,7,21)\)。恒等元在 \(J^*\) 的迹由首标记固定于零、按已用额外汇数容斥得到，非恒等元迹为 \(7^M b^{28/d}\)。两个分子的 Ramanujan 和都只有 \(j=14\) 余 28，其余余 0。逐联合荷、逐字符配对，得到与全部原角作用和 \(C_{28}\) 对易的奇自伴 \(D_{\rm int}\)，其核是 \(J^*\) 二次扇区的一条正手征线。若另给恰有三条正手征几何零模，标准偶积平方为两非负因子平方之和，总核维数为 \((3,0)\)。中性扇区内该构造可逆。若整个仿射群都施加严格不变性，则只留中性扇区。[联合荷与偶积][quotient]

## 复算与范围

在 \(p=3,5,7\) 的小模型分别枚举 \(19683,15625,15309\) 个商态及 \(207,9,9\) 个联合荷块。用显式乘法轨道逐块核对所有角色的重数，并逐系数核对两种归一配分。中性和二次维数分别为 \((9882,9801)\)、\((3950,3925)\)、\((2577,2544)\)。整数复算仅用标准库，全圆和共同能标用 Python 3.12 与 python-flint 0.9.0。程序核对复用源码的 SHA-256。[复算入口][script]

~~~sh
python3 -B -O ch39-routed-affine-vacuum.py
~~~

《OMEGA MATH》所引冻结 RH 给出非平凡零点的临界线位置。本证书来自有限组合、正权与区间运算。实际编号角的实现仍须有限的零点计数、隔离和相位区间。短线、固定联络、单一微观相位方向、路由、温标、传播截断、剩余角色约束和几何核是模型输入。跨联络比较、阈值反馈、自同一局域作用推出场表和角色、严格规范相等仍属长期统一问题。[OMEGA MATH][omega] · [冻结 RH][rh] · [有限算术筛选][finite] · [统一问题][book]

[script]: ch39-routed-affine-vacuum.py
[baseline]: https://github.com/the-omega-institute/trureturing-experiments/blob/bf4922b2fe6b0678582e2cfc31143713e67ac0ae/experiments/ch39-omega-research/replay/ch39-finite-routed-wilson-trace.md
[quotient]: https://github.com/the-omega-institute/trureturing-experiments/blob/d14b32adbaefd8c5bb5940f05b3db6222cc4ebd0/experiments/ch39-omega-research/replay/ch39-routed-translation-quotient.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[finite]: ch39-routed-two-prime-energy-gap.md
[book]: https://github.com/the-omega-institute/trureturing-books/blob/de8d3946cfab91e5d5daf183bd9fee05f9372d5e/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
