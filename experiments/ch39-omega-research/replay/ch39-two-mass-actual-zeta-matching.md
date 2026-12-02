# 两档固定体质量下达到千分之一容差的实际 ζ 零点

固定书库 #5520 的原双钟、\(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)、自旋 \(0011\)、原五座 Dirac 塔、未破缺且标量 VEV 为零的背景，以及 1 TeV 的 \(g=(0.467453,0.63811,1.0583)\)。周期复标量沿用 655776a7 的场表。采用全塔、共同热权的两圈规范流，以下两个实际正零点各自给出稳定的首钟及尺度 \(A_1=A_3<A_2\)。三支逆耦合的极差 \(\Delta=A_2-A_3\) 严格小于 \(10^{-3}\)。[书稿 #5520][book] · [固定两档场表][fields] · [全塔两圈方法][method]

| 两圈模型 | 实际编号 \(n\) | 高度 \(\gamma_n\) 约值 | 首钟 \(u\) 约值 | 差钟 \(d\) 约值（周） | \(t=\log(\mu/(1\,\mathrm{TeV}))\) 严格夹区间 | \(\Delta\) 严格夹区间 |
| --- | ---: | ---: | ---: | ---: | --- | --- |
| 纯规范 | 61,929,922 | 27,244,369.280187669 | 0.5930330123355 | \(+9.191129518042\times10^{-8}\) | \((26.90534575,26.90534615)\) | \((0.000103,0.000106)\) |
| 含 SM 顶流，\(y_t(1\,\mathrm{TeV})=0.8616\) | 332,714,659 | 131,817,931.751759844 | 0.5011501241405 | \(-9.370000362871\times10^{-8}\) | \((26.90315465,26.90315510)\) | \((0.000620,0.000623)\) |

尺度分别约为 \(4.83998\times10^{14}\) 和 \(4.82938\times10^{14}\,\mathrm{GeV}\)。两档质量 \(0,10^9\,\mathrm{GeV}\)、低能输入和 \(M_{\rm KK}\) 都在筛选前固定。按 \((6Y,\text{弱维},\text{色维},\text{份数})\) 记，重档为 \((1,2,3,10),(-4,1,3,9),(2,1,3,9),(-3,2,1,15),(6,1,1,9)\)，轻档为 \((1,2,3,2),(-4,1,3,1)\)。闭合两支的尺度由流方程选出，第三支保有表列的严格正残差。[复算][replay]

## 编号与稳定首钟

令 \(\vartheta_D=\arccos(1-D/1734)\)，\(w=(\vartheta_{724}-\vartheta_{244})/(2\pi)\)，\(v=(\vartheta_{804}-\vartheta_{724})/(2\pi)>0\)。从 \(\gamma\approx k/v\) 的离散高度事件出发，浮点 Riemann–Siegel 筛过接近零的事件，零层 RK4 再筛两圈残差。证书只重放选中的两个 \(k=241418,1168066\)。筛选未做完整前缀计数，最早达标编号与其他角带的命中情况仍开放。

对每个候选，程序在给定种子两侧取精确二进有理高度，以 Hardy \(Z\) 的严格异号确认临界线有零点，并以全临界带的 \(N(T)\) 确认两侧计数恰为 \(n-1,n\)。因此该夹区间恰有一枚零点，且按重数计为第 \(n\) 枚。用 Arb 的序号零点球收紧 \(\gamma_n\)，得 \(u=w\gamma_n\bmod1\) 与有号短提升 \(d=k-v\gamma_n\)。这两个有限编号的判定独立于全高度 RH。Omega Math 引用的冻结 RH 声明是一般临界线定位的来源。[Omega Math 第十五章][omega] · [冻结声明][rh] · [全临界带计数接口][flint]

在标记周期矩阵上，用特征 \((2\alpha;2\beta)=(1,1;1,0)\) 直接检查 \(u(1,1,0,0)\) 相对五张平移 theta 除子的模长。逐张 Arb 下界都大于 \(0.001\)，高斯尾已计入。轨道的五个相邻步对之差为本原向量，首钟在 \((0,1)\) 内，故五点互异。沿用公开相邻步对判据，两组各自给出稳定 Serre 丛及源文取向下的荷三自对偶味联络。这里的稳定性指味丛稳定。[相邻步对判据][serre] · [标记 theta 与尾界][theta]

## 全塔两圈残差与角势

设 \(e=(0,0,1,-1)\)、\(b=de\)、\(Q[n]=|n|^2+(\sum_i n_i)^2\)。每个标量分量的零动量热权为
\[
 \exp\!\left[-e^{-2t}\left((m_r/(1\,\mathrm{TeV}))^2+
           2q_r^2(M_{\rm KK}/(1\,\mathrm{TeV}))^2d^2\right)\right].
\]
程序逐表示重算一圈和两圈群系数，依场表合计各热权。含顶流采用 ad7a1ba2 的 SM 顶列及 \(\log(y_t^2)\) 方程。两例均满足 \(|d|<10^{-7}\)。由标量反三角不等式，非零动量项有 \(Q[n+q_rde]\ge0.99Q[n]\)。自旋半角色的原平方根谱隙，经算子范数偏移 \(\sqrt2|q_rd|\)，给五座费米子塔各自的平方隙大于 \(0.11999\)。在整个 \(0\le t\le27\) 内，每个标量非零动量热迹小于 \(10^{-600}\)，每座完整 Dirac 塔的热迹小于 \(10^{-72}\)。[逐塔误差方法][method] · [半角色谱隙][gap]

对 \(A_1,A_2,A_3,D_{13}=A_1-A_3,D_{23}=A_2-A_3\) 的投影行，以群系数的绝对值和 \(A_i>10\) 将合计的尾项包在 \(10^{-65}\) 内。每步使用 ad7a1ba2 的首次退出时间管和二阶 Taylor 包围，按逐行 Lipschitz 界 \(1/4\) 加入全塔误差。全塔 \(D_{13}'<0\) 覆盖从 1 TeV 到所报右时间面。两个时间面的 \(D_{13}\) 严格异号，因而各盒各含一个 \(A_1=A_3\) 尺度。程序在整个夹区间上包围 \(D_{23}\) 和三支正逆耦合，得到表中严格残差。这是固定输入的模型数值证书，几何判据沿用书面证明。

在每个编号自身的同一味联络上，dd3e074 的费米子相对势和九份周期家族的覆盖界给 \(\delta V/M_{\rm KK}^4>0.0081858 d^2\)。额外周期标量给非负角代价。沿短线以置换对称性对绕行二阶矩求和，按原五塔八倍标量绝对权与本场表合计荷平方矩 \(2214\)，得上界 \(107d^2\)。两例的归一化自由一圈角代价均在 \((6\times10^{-17},10^{-12})\) 内。同联络的零角仍有更低的势。由统一作用选择非零角、比较不同首钟的共同味能基线、以及给出带质量两圈阈值的完整物理减除方案，仍需要额外动力学。[原费米子势][energy] · [两档场表的势下界][fields] · [短线二阶矩][method] · [全短线径向结果][radial]

## 复算

用 Python 3.12 与 python-flint 0.9.0，在源码目录或 ZIP 解包根目录运行。

~~~sh
python3 -B ch39-two-mass-actual-zeta-matching.py
python3 -B -O ch39-two-mass-actual-zeta-matching.py
~~~

普通与优化模式的 stdout 相同，SHA-256 为 `487b4c2589ffb7d37e68d7bf6b75628369ef34096b2e0cdc9c82a7e3776292d9`。两种模式都执行编号、稳定性、热迹尾项和残差检查。[复算程序][replay] · [复算包][zip]

[book]: https://github.com/the-omega-institute/trureturing-books/pull/5520
[fields]: ch39-two-fixed-mass-periodic-scalars.md
[method]: ch39-fixed-body-wilson-top-crossing.md
[energy]: ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[serre]: ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md
[theta]: ch39-cyclic-serre-explicit-first-zero-theta.py
[gap]: ch39-small-wilson-angle-excludes-all-common-matching-windows.md
[radial]: ch39-periodic-scalars-all-angle-radial.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[flint]: https://flintlib.org/doc/acb_dirichlet.html#c.acb_dirichlet_zeta_nzeros
[replay]: ch39-two-mass-actual-zeta-matching.py
[zip]: ../ch39-omega-math-replay.zip
