# 两档体质量下两枚实际 ζ 零点的同尺度全塔匹配

固定原五座 Dirac 味塔、自旋 \(0011\)、\(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\) 和 1 TeV 的规范中心 \(g=(0.467453,0.63811,1.0583)\)。标量采用 655776a7 的两个体质量档。两枚正非平凡零点各用自身的稳定首钟和有号差钟。对两枚编号分别固定模型输入后，任取 \(y_t(1\,\mathrm{TeV})\in[0.8573,0.8659]\)，在同一预选 \(t=\log(\mu/(1\,\mathrm{TeV}))=26.90320645\) 上，三个全塔逆耦合均大于 \(27.65\)，且绝对极差 \(\Delta=\max_i A_i-\min_i A_i\) 满足下表的严格上界。因此两枚各自覆盖整个实测顶参数带，均满足原容差 \(\Delta<0.001\)。尺度在 \((482963273787050,482963273787051)\,\mathrm{GeV}\)。[固定场表][table] · [含顶全塔方法][ode] · [独立复算][replay]

| 正零点编号 \(n\) | 最近整周 \(k\) | 首钟 \(u\) 约值 | 差钟 \(d\) 约值（周） | \(y_t=0.8616\) 的 \(\Delta\) 上界 | 全带逐输入的 \(\Delta\) 上界 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1665780304 | 5336817 | 0.972137368998545103 | \(-9.33795355398359\times10^{-8}\) | 0.0000770 | 0.0001421 |
| 2852211511 | 8877903 | 0.660822441228651523 | \(+9.34152325954771\times10^{-8}\) | 0.00000582 | 0.0001090 |

预选尺度来自外侧交点的零层 RK4 发现性估计。证书固定该尺度，直接跑动两个实际角，分别使用顶中心的点初值和整个顶带的区间初值。这里的结论是固定尺度的有限容差匹配。相等条件是两个独立差同时为零。

## 实际编号与稳定首钟

置 \(\theta_s=\arccos(1-s/1734)\)，取

\[
u=\left\{\frac{\theta_{724}-\theta_{244}}{2\pi}\gamma\right\},\qquad
v=\frac{\theta_{804}-\theta_{724}}{2\pi},\qquad d=k-v\gamma.
\]

Arb 以精确二进有理数为端点，分别对 \((602267490.9375,602267490.953125)\) 和 \((1001884150.15625,1001884150.1875)\) 计算全临界带计重的 \(N(t)\) 与临界线 Hardy \(Z(t)\)。两盒的端点计数依次是 \((1665780303,1665780304)\) 和 \((2852211510,2852211511)\)，端点符号分别为 \((+,-)\) 和 \((-,+)\)。计数差一与连续函数异号合起来，隔离了两枚各自编号的简单临界线零点。每盒再以严格 Hardy 符号二分 86 次，得到高度约 \(602267490.94450792419074513\) 和 \(1001884150.17014259946751592\)。角度用细化后的整个高度盒计算，验证 \(k\) 确为最近整周。首钟到半整数格的距离分别大于 \(0.0278\) 和 \(0.1608\)，可应用已公开的精确稳定性判据。[双钟约定与书稿][book] · [稳定域][stable] · [复算][replay]

《OMEGA MATH》引用的冻结 RH 声明确立经典 ζ 零点的全局临界线结论。上述两个有限编号还各自由计数和实际变号见证。编号、稳定性、规范流及相对势的证据是公开书面推导与区间复算。[OMEGA MATH][omega] · [冻结 RH 声明][rh]

## 全塔余项与区间传播

标量的 \((6Y,\dim r_2,\dim r_3,N_r,m_r/\mathrm{GeV})\) 依次为
\((1,2,3,10,10^9)\)、\((-4,1,3,9,10^9)\)、\((2,1,3,9,10^9)\)、\((-3,2,1,15,10^9)\)、\((6,1,1,9,10^9)\)、\((1,2,3,2,0)\)、\((-4,1,3,1,0)\)。沿 \(b=de\)、\(e=(0,0,1,-1)\)，标量零动量权为 \(\exp[-e^{-2t}((m_r/\mu_0)^2+2(6Y_r M_{\rm KK}d/\mu_0)^2)]\)。同一表示的热权用于一圈与两圈规范系数，顶项沿用 SM 顶汤川的一圈跑动及其两圈规范反馈。三支 \(A_i=4\pi/g_i^2\)、\(D_{12}\)、\(D_{23}\) 和 \(\log(y_t^2)\) 联立推进，由 \(D_{13}=D_{12}+D_{23}\) 封闭绝对极差。[流方程与群系数][ode] · [固定场表][table]

到预选尺度为止，\(a=(M_{\rm KK}/\mu)^2>1714\)。在 \(|d|<9.35\times10^{-8}\) 内，半角色谱隙的平方根至多下降 \(\sqrt2\,|6Y_r d|\)，移角后的平方谱隙严格大于 \(0.11999\)。保留原五塔的全部热迹时，每座 Dirac 塔的热权小于 \(3.3\times10^{-89}\)。标量非零动量层满足 \(Q[n+6Y_rde]\ge0.99Q[n]\)，每个表示的高层热权小于 \(4\times10^{-737}\)。两类界均用终点算出，可用于此前整个时间区间和每个允许的稳定味联络。[半角色谱隙][gap] · [复算][replay]

在 \(A_i>10,\ \log(y_t^2)<0\) 的时间管内，各行完整向量场与零层向量场之差小于 \(\epsilon=10^{-80}\)，零层向量场的最大行和 Lipschitz 界为 \(1/4\)。每步首先以速度界封闭两条流的时间管，再用管内三阶余项推进零层方程。由同起点比较，在每个坐标加上半径 \(\epsilon h e^{h/4}\) 以覆盖完整流，其中 \(h\) 是步长。证书始终保留每个真实角的区间与顶带的整个区间。上表较末位数读数取外向放宽，并由程序以严格不等式逐项检查。[复算][replay]

## 角势与物理输入

对于每枚零点自己的味联络 \(A(u)\)，原费米子相对行列式和两档标量给出
\[
7.13\times10^{-17}<
\frac{V_{A(u)}(de)-V_{A(u)}(0)}{M_{\rm KK}^4}
<9.26\times10^{-12}.
\]
这里应用 655776a7 已证的全环面零角最小性和方向二次界。故两枚匹配角均有正的一圈势代价。连续真空的选择仍需能产生该角的动力学。味联络的零角基线、无质量标量的真空期望值、含相互作用的 Wilson 势及相同减除方案下的有质量两圈阈值是物理模型尚需的输入。[原费米子相对势][energy] · [两档场的一圈势界][table]

## 重放

在本目录或公开复算 ZIP 的解包根目录，使用 Python 3.12 和 python-flint 0.9.0。两种模式都执行所有严格检查。

~~~sh
python3 -B ch39-two-fixed-mass-actual-zeros.py
python3 -B -O ch39-two-fixed-mass-actual-zeros.py
~~~

[replay]: ch39-two-fixed-mass-actual-zeros.py
[table]: https://github.com/the-omega-institute/trureturing-experiments/blob/655776a7c37061b31e8888fd7f608d39fb069e07/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-periodic-scalars.md
[ode]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad7a1ba2c84f038e746d6d05bc6c3cb5b3c42b79/experiments/ch39-omega-research/replay/ch39-fixed-body-wilson-top-crossing.md
[energy]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[book]: https://github.com/the-omega-institute/trureturing-books/pull/5520
[stable]: ch39-adjacent-serre-real-phase-separation.md
[gap]: ch39-small-wilson-angle-excludes-all-common-matching-windows.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
