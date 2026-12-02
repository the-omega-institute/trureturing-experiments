# 609 路由模型的有限零点前缀全短线能差

固定指定整周首钟平坦壁的味联络 \(A\)，或逐个固定满足原曲率邻域与稳定性条件的靠壁 \(A\)。在原 609 路由模型中，只取未旋转的素数 \(2,3\)，各权 \(1/2\)。记 \(H_A(t)\) 为相同 \(A\)、相同物质参考零点下的连续相位优化势，\(H_A^*=\min_{0\le t\le1/2}H_A(t)\)。令 \(\gamma\) 为实际正非平凡 \(\zeta\) 零点的高度，其短线角取原差钟 \(d=k-v\gamma\bmod 1\) 的有号代表，\(t=|d|\)。对 \(0<\gamma\le10^{10}\) 的全部 \(32\,130\,158\,315\) 个计重零点，有

\[
F_{\rm actual}(A,\gamma)-H_A^*>1.1257436\times10^{-21}.
\]

角域为整个短线圆 \(d\in\mathbb R/\mathbb Z\)，包括两种符号、零角和半周接缝。差钟和两枚素数钟均使用同一 \(\gamma\)。上述常数也适用于有限前缀中实际自由能的最小值。定标 \(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\) 时，每源物理自由能差严格大于 \(1.80118976\times10^{44}\,\mathrm{GeV}^4\)。取每源每汇 609 份、21 源、29 汇、均匀路由、\(\lambda=5\times10^{-8}\)、微温 \(\lambda^2\)、原五座 Dirac 塔和两档共 168 个周期复标量、自旋 \(0011\)、零标量 VEV。[固定联络与 609 取迹][routed] · [本次证书][data]

## 有限算术输入

沿用原差钟 \(v=(\theta_{804}-\theta_{724})/(2\pi)\)，\(\theta_j=\arccos(1-j/1734)\)。对 \(0<t\le20\) 纳周，已公开的双相位字筛留下 707 个有号绕数盒。226 盒用临界线上的正模下界排除，169 盒用两个半盒的正模下界排除，312 盒用两个有理端点的全临界带计重相等排除。《OMEGA MATH》所引的冻结定理 \(\mathtt{riemannHypothesis}:\mathtt{RiemannHypothesis}\) 把临界线非零性用于同高度的全部非平凡零点。\(N(10^{10})=32\,130\,158\,315\) 来自原 Arb 端点计数。新程序校验原证书摘要、逐盒高度覆盖和已存判据，继承字筛完备性及各盒的零点排除。[OMEGA MATH][omega] · [冻结 RH][rh] · [公开筛法和数值判据][arithmetic] · [707 盒证书][prefix]

原排除证明至少一枚素数相位与同角最优方向的距离严格超过 \(1/1000\) 周。令
\[
x(t)=2\sin(\pi t)/\lambda,\qquad
u_0=(1-\cos(2\pi/1000))/2,\qquad
B(t)=\frac{\lambda^2}{19\cdot21}\bigl(1-e^{-21x(t)u_0}\bigr).
\]
十九态壳的单态差和三循环迹的最大性给出 \(F_{\rm actual}(A,\gamma)>H_A(t)+B(t)\) 于 \(0<t\le20\) 纳周。\(B(0)=0\)，零角的实际两臂与连续两臂有同一零振幅。对任意角，连续相位优化均给 \(F_{\rm actual}(A,\gamma)\ge H_A(t)\)。[同角自由能差推导][arithmetic]

## 极小点及局部能差

复算用 \(y=10^9t\)、\(h_A(y)=10^{18}H_A(y/10^9)\) 和 \(b(y)=10^{18}B(y/10^9)\)，故 \(h_A''(y)=H_A''(t)\)。用正系数有限卷积重新包围 \(K=\log Z/(21\cdot609)\)、\(K'\) 和 \(K''\)。按原端点切线与中心二阶矩分子弦界，四个闭区间给出 \(h_A''>2.3049\) 于 \(y\in[6.85,6.95]\)。在 \(6.899,6.8995\) 的导数分别严格为负、正。局部极小的 \(y_*\) 在这两端之间。以下连续外区比较也逐盒给出严格正差，所以其实是全圆极小的唯一绝对角。[配分卷积、端点切线和曲率证明][routed] · [本次证书][data]

由 \(x'(t)=2\pi\cos(\pi t)/\lambda\)，得 \(0\le B'(t)\le L=2\pi\lambda u_0/19\) 于短线绝对角域。在 \(t\in[6.85,6.95]\times10^{-9}\)，写 \(z=|t-t_*|\)，其中 \(t_*=10^{-9}y_*\)。用单调性、导数界和强凸性，
\[
F_{\rm actual}(A,\gamma)-H_A(t_*)>
 B(6.899\times10^{-9})-Lz+\frac{2.3049}{2}z^2
 \ \ge\ B(6.899\times10^{-9})-\frac{L^2}{2(2.3049)}.
\]
在 \(y\) 单位使用的罚项斜率上界是 \(10^9L\)。无量纲的 \(B(6.899\times10^{-9})\) 约为 \(1.12574937786187\times10^{-21}\)，完成平方扣除的量约为 \(5.77706286046\times10^{-27}\)。所得下界包围在 \(1.125743600799\ldots\times10^{-21}\) 附近，严格超过所报常数。[有向数值与整数刻度][data]

## 闭盒覆盖与连续远区

\(y=6.89925\) 的试探上界使用靠壁曲率包围的上端。其缩放值上包围约为 \(-55.003641102348\)。原程序的 15 个起始弦盒覆盖 \([0,6.85]\) 与 \([6.95,17.25]\)。对每个闭盒 \([a,b]\)，取 \(2500K(x(a)),2500K(x(b))\) 的有理上端点。它们的仿射弦加 \(2500\times10^{-14}\) 是整个热项上界，因为 \(K\) 凸且 \(0\le K'\le1\)，正弦插值在全段的 \(x\) 误差小于 \(10^{-14}\)。从 \(18.212591575\,y^2/2\) 减去该弦，在闭盒内取有理二次式的最小值。使用这个未经加罚项的连续势下界减试探上界，再加 \(b(a)\) 的有理下端。左端 \(a=0\) 的盒加零。一次二分 \([6,6.5]\) 后，16 个闭盒都通过同一目标常数。连续势下界减试探上界的最小缩放余量超过 \(0.001218849939268\)，加左端罚项后的最小缩放余量超过 \(0.002279497710867\)，二者均出现在 \([6.5,6.72]\)。[逐叶整数刻度与图][data] · [原曲率输入][routed]

在 \(17.25\) 纳周单独求连续势下界，其减试探上界大于 \(2.65095231601578\times10^{-16}\)（无量纲）。原 \(F_A'(t)/t\) 下界与 \(K'\le1\) 把严格递增延续到 \(93.49\) 纳周。在 \(93.49\) 纳周，原恢复力下界已经大于 \(2\pi\lambda\)，而 \(F_A''>4\) 把这个恢复力下界延续到 \(4\times10^{-5}\) 周。更远处用 \(Z\le e^{21\cdot609x}\) 及 \(F_A(t)\ge0.0081858\,t^2\)，得到 \(H_A(t)\ge0\) 至半周。零能相对试探上界的差大于 \(5.50036411023479\times10^{-17}\)。后两段用 \(H_A(t)\le F_{\rm actual}(A,\gamma)\) 即已够用。[原恢复力及全圆势界][two-arm] · [边界绝对能差][data]

![逐盒与局部的严格能差下界，角以纳周计](ch39-609-prefix-circle-gap.png)

## 适用范围与开放输入

该差值比较的是全圆连续最优和有限前缀实际读出的两个自由能基线。若比较两基线的附加物理效应，其每源相对改变量的绝对值低于上述能差，就保留两者的严格排序。这项比较的共同物质零点固定在同一个 \(A\)。跨联络绝对能量、径向与混合方向的稳定性、路由壳对阈值的反馈及单一作用导出这些参数仍需物理输入。冻结 RH 的作用是确定临界线位置，数值门限来自有限算术证书和固定模型中的取迹不等式。[原物理范围][routed] · [第 39 章统一问题][book]

对固定 \(A\)，原差钟和未旋转双素数钟的联合 Haar 等分布允许任意高编号同时逼近非零连续最优角及其双相位。有限配分与物质势连续，故全高度实际读出的下确界等于 \(H_A^*\)。这使全高度的统一正下界为零，同时允许本前缀有严格正差。[联合 Haar 与任意高编号逼近][exact]

## 复算

在公开复算包解包根目录或 replay 目录，用 Python 3.12、python-flint 0.9.0 单线程运行。图可选，用 matplotlib 3.11.2 从同一份证书生成。

~~~sh
python3 -B -O ch39-609-prefix-circle-gap.py --compare ch39-609-prefix-circle-gap.json
python3 -B -O ch39-609-prefix-circle-gap.py --compare ch39-609-prefix-circle-gap.json --plot ch39-609-prefix-circle-gap.png
~~~

证书中的能量整数刻度等于相应有向边界乘 \(10^{18}\) 后再乘 \(10^{15}\)。程序计算无量纲常数，并以 \((2\times10^{16}\,\mathrm{GeV})^4\) 单次换算物理界。Arb 包围超越函数及有限迹，弦盒最小值及刻度用精确有理数计算。[复算源码][replay] · [证书][data] · [研究图](ch39-609-prefix-circle-gap.png)

[replay]: ch39-609-prefix-circle-gap.py
[data]: ch39-609-prefix-circle-gap.json
[routed]: https://github.com/the-omega-institute/trureturing-experiments/blob/bf4922b2fe6b0678582e2cfc31143713e67ac0ae/experiments/ch39-omega-research/replay/ch39-finite-routed-wilson-trace.md
[arithmetic]: https://github.com/the-omega-institute/trureturing-experiments/blob/91e38a965bd09b636ee3d17376f5f6d8e2864642/experiments/ch39-omega-research/replay/ch39-routed-two-prime-energy-gap.md
[prefix]: https://github.com/the-omega-institute/trureturing-experiments/blob/91e38a965bd09b636ee3d17376f5f6d8e2864642/experiments/ch39-omega-research/replay/ch39-routed-two-prime-energy-gap.json
[two-arm]: https://github.com/the-omega-institute/trureturing-experiments/blob/bf4922b2fe6b0678582e2cfc31143713e67ac0ae/experiments/ch39-omega-research/replay/ch39-two-arm-finite-haar-wilson.md
[exact]: https://github.com/the-omega-institute/trureturing-experiments/blob/76c281533f4ec7a846c6ea4cba7451985165ab1f/experiments/ch39-omega-research/replay/ch39-c3-actual-zero-prime-phase-exclusion.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/23358dcfdaaf2c194b0f816c26833ccb9ee542e5/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[book]: https://github.com/the-omega-institute/trureturing-books/blob/de8d3946cfab91e5d5daf183bd9fee05f9372d5e/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
