# 重周期 Dirac 模型的宏观候选阱排除规范匹配

在 9c024373 的连续热阈值模型中，对任一满足其假设的稳定味联络 \(A(u)\)、两个闭角窗 \(0.065\le |d|\le0.095\)、任意 \(1\,\mathrm{TeV}\le\mu\le10^{15}\,\mathrm{GeV}\)，以及整个 \(y_t(1\,\mathrm{TeV})\in[0.8573,0.8659]\)，有
$$
A_2-A_3>2.13.
$$
原 \(q=6\) Dirac 塔在 \(d=\pm1/12\) 的半角色抵消点也在结论内。因此，若短线全圆极小证书将真空定位到这两个候选阱，每一个这样的真空都与 \(\Delta\le0.001\) 的规范匹配条件互斥。规范流界独立于极小点的位置证明，也逐点适用于双钟读进该窗的实际零点。此前两档场表的六枚小角匹配属于不同角窗。[80 塔模型及六枚见证][heavy] · [两档场表][outer] · [纯有理数复算][replay]

## 全谱热权

取 \(e=(0,0,1,-1)\)、\(M=2\times10^{16}\,\mathrm{GeV}\)、\(a=(M/\mu)^2\)。写 \(\|z\|_{\mathbb T}\) 为到最近整数的距离。对周期标量，平方动量 \(Q[n+ze]=|n+ze|^2+(\sum_i(n+ze)_i)^2\) 至少为 \(2\|z\|_{\mathbb T}^2\)。周期 Poisson 级数的系数非负，故任意平移热迹在热时 5 上至多为无平移值 \(\Theta_0(5)\)。略去非负体质量后，每一标量分量的热权满足
$$
S_q(a,d)<1.025\,e^{-2(a-5)\|qd\|_{\mathbb T}^2}.
$$

对原五座 Dirac 塔，取总角色 \(ze=(\tfrac12+qd)e\) 和 \(r=\|z\|_{\mathbb T}\)。两步 \(C_5\) 旋转将五步角色 \((0,0,z,-z,0)\) 送到 \((z,-z,0,0,0)\)。同一单位低模与旋转像的内积和外积都落在标量线上，两条线各有四个非零步值组成两对互反分量，最小平方动量都是 \(4r^2\)。令 \(s\) 为原秩二协变平方的最低归一化本征值，\(B\) 为低模的 \(L^\infty\) 范数。在体积概率测度下，两项合用 Gram 恒等式，经积分得到联合范数平方下界 \(2B^2-B^4\)。由两个协变导数的联合三角不等式，归一化联合导数能量至多 \(4B^2s\)。于是 \(s\ge r^2(2-B^2)\)。点态热半群 Kato 界给 \(B^2\le e^{3s}\Theta_0(3)\)。若 \(r>0\) 且 \(s\le(12/25)r^2\)，则 \(s\le3/25\)，而 \(e^{9/25}\Theta_0(3)<38/25\)，原 Gram 下界严格大于 \((12/25)r^2\)，产生矛盾。\(r=0\) 可取下界零。再用包含两重自旋、二重味维数的 Kato 迹支配，得到
$$
K_q(a,d)<4.1\,e^{-(12/25)(a-5)\|\frac12+qd\|_{\mathbb T}^2}.
$$
以上估计只要求同一稳定联络满足平行行列式、自对偶负手征平方与保联络 \(C_5\) 等变性。[联合 Gram 界与两步旋转][gram] · [热迹和群迹归一化][circle]

复算只枚举动量立方体 \([-1,1]^4\)。写 \(x=e^{-\tau}\)，用 \(Q[n]\ge |n|^2\) 和 \(k^2\ge4+(k-2)\)（\(k\ge2\)），立方体外尾至多 \(8x^4(1-x)^{-1}[(1+x)/(1-x)]^3\)。在 \(\tau=5,3\) 检查上段所需的两个严格界。新增 80 座平坦塔每座热迹为 \(H=4e^{-a/4}\Theta_{6de}(a)<5e^{-100}<10^{-40}\)。此式用同一 Poisson 支配，或将角色平移到 \([-1/2,1/2]^4\) 后逐坐标求几何级数。[新增塔完整热权][heavy]

对两个角窗，按相同顺序列出每种角色的最近整数距离下界及热权上界。标量的重、轻行都用对应表示的同一上界。

| 表示及荷 \(q\) | 标量距离下界 | 原 Dirac 距离下界 | 标量热权上界 | 原 Dirac 热权上界 |
| --- | ---: | ---: | ---: | ---: |
| \(Q,\ 1\) | 0.065 | 0.405 | 0.037 | \(10^{-12}\) |
| \(U,\ -4\) | 0.26 | 0.12 | \(10^{-22}\) | 0.28 |
| \(D,\ 2\) | 0.13 | 0.31 | \(2\cdot10^{-6}\) | \(10^{-7}\) |
| \(L,\ -3\) | 0.195 | 0.215 | \(10^{-12}\) | 0.0007 |
| \(E,\ 6\) | 0.39 | 0 | \(10^{-50}\) | 4.1 |

设 \(t=\log(\mu/1\,\mathrm{TeV})\)、\(t_*=\log(10^{12})<T=27.64\)。则 \(a(t)=400e^{2(t_*-t)}\)。若 \(w\le C e^{-\lambda(a-5)}\)、\(\lambda>0\)，并且在 \(a=400\) 用有理数 \(W\) 界住右侧，则
$$
\int_0^t w(s)\,ds\ \le\ \frac{W}{800\lambda},\qquad 0\le t\le t_*.
$$
这是将 \(a(s)-400\ge800(t_*-s)\) 代入正指数尾后积分的结果。

## 规范流的首次退出与净差

置 \(z_t=\log(y_t^2)\)。沿原方程，规范流为 \(A_i'=-b_i/(2\pi)-\sum_j B_{ij}/(8\pi^2 A_j)+c_i e^{z_t}/(32\pi^3)\)，其中 \(b_i,B_{ij}\) 含逐塔热权，\(c=(17/10,3/2,2)\)。顶方程为
$$
z_t'=\frac{(9/2)e^{z_t}-4\pi[(17/20)/A_1+(9/4)/A_2+8/A_3]}{8\pi^2}.
$$
群指标取 \(T_i\) 含旁观表示维数。每份复标量的系数为 \(b_i=T_i/3\)、\(B_{ij}=T_i[4C_j+(2/3)C_i^{\rm adj}\delta_{ij}]\)。每个 Dirac 模用 \(4T_i/3\)，并将矩阵中的 \(2/3\) 换为 \(20/3\)。场表按五行 \(10,9,9,15,9\) 份重标量，两行 \(2Q,1U\) 无质量标量，原五塔及 80 座新 \(E\) 塔取和。每塔的自旋和味重数已在热权中。[原两圈群系数][groups] · [规范流及顶项][top]

以 \(A_i>10,\ z_t<0\) 为首次退出管。管内用上表逐行加权，在规范矩阵中仅取正元可得 \(A_1'>-1.30,\ A_2'>0,\ A_3'>1\)。由于额外物质对 \(A_3'\) 的贡献非正，SM 的 \(-26\) 对角项与顶项给
$$
A_3'\le \frac{7}{2\pi}+\frac{26}{80\pi^2}+\frac{2}{32\pi^3}<1.17.
$$
初值满足 \(A_1(0)>57,\ A_2(0)>30,\ 11<A_3(0)<11.25,\ z_0<-0.28\)。因此 \(A_i\) 各自保有严格余量，且 \(A_3(t)\) 夹在 \(11+t\) 和 \(11.25+1.17t\) 之间。使用 \(\pi_{\rm lo}=3.14159\)，顶方程分子至多为 \(f(t)=9/2-32\pi_{\rm lo}/(11.25+1.17t)\)。\(f\) 递增，其积分在 \([0,T]\) 上为凸函数，最大值在端点。\(f\) 本身凹，所以用两个等长时间区间的中点严格界住 \(\int_0^T f\)，上界为 \((T/2)[f(T/4)+f(3T/4)]\)。取该数与零的较大者，再除 \(8\pi_{\rm lo}^2\)，可得 \(z_t<-0.09\)。初值到所有边界均有正余量。满谱权连续有界，规范与顶向量场在这些状态上有界且在状态变量上局部 Lipschitz，因此解可以延拓至 \(t_*\)，首次退出无法发生。

对 \(D_{23}=A_2-A_3\)，SM 一圈系数差为 \(23/6\)，两圈矩阵行差为 \((-1/5,4/3,38)\)，顶列差为 \(-1/2\)。色单塔 \(U,D\) 的一圈及两圈行差均非正，可丢去其提高 \(D_{23}\) 的项。原 \(E\) 和新增 80 座 \(E\) 的行差全为零，因而无需为 \(d=\pm1/12\) 单独切分，也无需猜测该点的最低味能。其余不利物质项用上式曝光和 \(A_i>10\) 界住，合计严格小于 0.003。又有 \(\int_0^{t_*} A_3^{-1}dt <\log(1+T/11)<1.26\)。因此复算验证如下单个有理不等式，其中 \(L_{\rm matter}\) 是按各塔曝光上界求出的不利项之和。
$$
4\pi_{\rm lo}\left(\frac1{g_2^2}-\frac1{g_3^2}\right)
-T\left(\frac{23/6}{2\pi_{\rm lo}}+\frac{1/2}{32\pi_{\rm lo}^3}\right)
-\frac{(4/3)T/30+38\cdot1.26}{8\pi_{\rm lo}^2}
-L_{\rm matter}>2.13 .
$$
所有指数比较使用非负参数的泰勒下界，所需上界由首个省略项和几何余项给出。\(\pi\) 的有理上下界来自 Machin 公式的交错部分和。程序使用 Python 标准库整数和分数，执行同一组有限有理不等式。覆盖来自解析单调性、谱比较和首次退出论证。

冻结 RH 确立实际非平凡零点的临界线，有限编号和角盒由已有的计数与 Hardy \(Z\) 证书提供。此处的匹配排除对窗中每个角成立，因而无需额外的算术筛选。自由平坦重塔的场表、质量、零新 Yukawa 与门户、原低能边界及热插值处方都是物理输入。后续的联合真空问题涉及全圆极小定位、味背景与径向选择、相互作用，以及共同作用能否产生同时满足真空条件和规范匹配的角。本文的能窗止于 \(10^{15}\,\mathrm{GeV}\)，此后重阈值与微扰性需要另外处理。[OMEGA MATH][omega] · [冻结 RH][rh] · [有限编号及原全顶带匹配][outer]

## 重放

在复算目录或公开 ZIP 解包目录运行。

~~~sh
python3 -B ch39-heavy-flat-dirac-macro-well-gauge-gap.py
python3 -B -O ch39-heavy-flat-dirac-macro-well-gauge-gap.py
~~~

[replay]: ch39-heavy-flat-dirac-macro-well-gauge-gap.py
[heavy]: https://github.com/the-omega-institute/trureturing-experiments/blob/9c0243738014fa850d5a049a8b5ddcd5f58470ef/experiments/ch39-omega-research/replay/ch39-heavy-flat-dirac-wilson-instability.md
[outer]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[gram]: https://github.com/the-omega-institute/trureturing-experiments/blob/9c0243738014fa850d5a049a8b5ddcd5f58470ef/experiments/ch39-omega-research/replay/ch39-equivariant-low-spectrum-spin-gauge-obstruction.md
[circle]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-full-circle-exclusion.md
[top]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-periodic-scalars-top-yukawa-flow.py
[groups]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-adjacent-fixed-kk-coupled-two-loop-threshold-flow.py
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
