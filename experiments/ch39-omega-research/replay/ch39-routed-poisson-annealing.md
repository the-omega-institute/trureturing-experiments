# 609 路由的全角能隙与全编号 Poisson 制备

在指定整周平坦壁或满足原曲率条件的固定邻壁光滑联络 \(A\) 上，取原短线 \(e=(0,0,1,-1)\)、参考 \(M_0=M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)、\(m=10^9\,\mathrm{GeV}\) 和 \(\lambda=m/M_0=5\times10^{-8}\)。沿用原五座 Dirac 塔、自旋 \(0011\)、两档共 168 个周期复标量、零标量 VEV、21 源与 29 汇，每源和每汇各 609 份。素数 \(2,3\) 各占 \(1/2\)，相位取原未旋转读数。\(H_n\) 是正 ζ 零点第 \(n\) 个计重编号在其实际短线角和实际双素数相位上的归一势。令 \(H_*\) 是同一 \(A,M_0\) 上连续短线全圆与两个自由相位的最小值，\(G_n=H_n-H_*\)。[原全圆模型][trace] · [双素数相位代价][sieve]

在高度 \(H=10^{10}\) 处，全部前 \(32\,130\,158\,315\) 个计重正编号满足 \(G_n>\delta=1.1257\times10^{-21}\)，所有编号满足 \(G_n\ge0\)。零中心、宽度 \(1/2\) 的折叠 Poisson 制备全尾质量小于 \(\alpha=1.617614666\times10^{-8}\)。由此得到严格正的全编号平均与每个外层 \(\theta>0\) 的归一自由能下界。[固定全角证书][circle] · [制备证书][data] · [原尾界][poisson]

## 从同角罚项到全角统一下界

设 \(t=|d|\in[0,1/2]\)，\(h_A(t)\) 为已对齐连续相位的势，\(t_*\) 为其唯一绝对角极小。对齐最大化各固定路由配分，因此 \(H_n\ge h_A(|d_n|)\ge H_*=h_A(t_*)\)。原有相位筛在 \(0<t\le20\times10^{-9}\) 周、\(0<\gamma\le H\) 共排除 707 个有号候选盒。在这一范围，两枚素数至少一枚偏离对齐方向超过 \(0.001\) 周。取
\[
u_0=\frac{1-\cos(2\pi/1000)}{2},\qquad
x(t)=\frac{2\sin(\pi t)}{\lambda},\qquad
P(t)=\frac{\lambda^2}{19\cdot21}\bigl(1-e^{-21x(t)u_0}\bigr).
\]
固定路由的单壳比较和正权路由平均给出 \(G_n\ge h_A(t)-H_*+P(t)\)。\(P(0)=0\) 处直接用臂幅为零的等式。这一筛只在所列高度和角范围内提供定量罚项。[有号双门与有限零点计数][sieve]

- **内区 \([6.85,6.95]\) 纳周。** 正系数卷积与四个闭盒给出 \(h_A''>\kappa=2.3049\) 以及 \(10^9t_*\in(6.899,6.8995)\)。设 \(a=6.899\times10^{-9}\) 周，\(r=(a-t)_+\)，\(L=2\pi\lambda u_0/19\)。由 \(0\le P'\le L\) 与强凸性得 \(P(t)\ge P(a)-Lr\)、\(h_A(t)-H_*\ge\kappa r^2/2\)。配方给 \(G_n\ge P(a)-L^2/(2\kappa)>1.1257436007990\times10^{-21}\)。
- **近外区至 17.25 纳周。** 复算原 16 个弦盒。设 \(y=10^9t\)，以 \(K(x)=\log Z(x)/N\) 的端点弦加正弦插值误差 \(10^{-14}\) 上界统计项，以原物质曲率下界得到二次势下界。逐盒减去同一试探角 \(6.89925\) 纳周的势上界，再加盒左端的 \(P\)，最小有向余量为 \(0.002279497710867\times10^{-18}\)。闭盒包含零角。
- **远外区。** 在 17.25 纳周直接核对无相位罚项的弦界已比试探势高出 \(\delta\)。原恢复力保证 \(h_A\) 从此递增到 \(4\times10^{-5}\) 周。此后到半周，\(h_A(t)\ge0.0081858\,t^2-2\pi\lambda t>0\)，而原试探势低于 \(-\delta\)。这一段覆盖所有相位。[固定全圆方法和远区界][trace] · [向下取整逐盒数据][circle-data]

## 全编号的平均与正温

记 \(\gamma_n>0\) 为计重纵标。折叠配对制备按
\[
D=1+\gamma_{\rm E}/2-\tfrac12\log(4\pi),\qquad
w_n=\bigl[D(1/4+\gamma_n^2)\bigr]^{-1}
\]
取样，所有 \(w_n>0\) 且 \(\sum_n w_n=1\)。固定 \(A,M_0\) 时，短线圆与两个相位圆构成紧空间。物质相对势连续，有限正配分的对数连续，故 \(G_n\) 一致有界。记 \(b=\sum_{\gamma_n>H}w_n<\alpha\)。分开前缀与尾部得到
\[
\mathbb E_wG>(1-\alpha)\delta
 =1.125699981790511704838\times10^{-21},\qquad
\Pr_w(G\le\delta)\le b<\alpha .
\]
因此有超过 \(0.99999998382385334\) 的制备质量落在严格高于 \(\delta\) 的事件。若独立重复这项制备，\(k\) 次至少一次观测到 \(G\le\delta\) 的概率至多 \(1-(1-\alpha)^k\le k\alpha\)。[原全谱归一与计重尾界][poisson]

为编号另选一个正参数 \(\theta\)，单位与 \(G\) 相同，定义归一外层退火自由能
\[
\mathcal F(\theta)=-\theta\log\!\left(\sum_n w_n e^{-G_n/\theta}\right).
\]
前缀各项指数小于 \(e^{-\delta/\theta}\)，尾部各项至多为 1。因此
\[
\mathcal F(\theta)>-\theta\log\!\left[\alpha+(1-\alpha)e^{-\delta/\theta}\right]>0.
\]
Jensen 给出 \(\mathcal F(\theta)\le\mathbb E_wG\)。内层热迹已在 \(H_n\) 内以 \(-\lambda^2\log Z/N\) 计入，\(N=21\cdot609=12789\)，其微温取 \(\lambda^2\)。外层在这项能量之上以 \(w_n\) 再平均。把 \(\lambda^2/N\) 用作外层参数只是下表的一个取值。[内层微温与配分][trace] · [Arb 数值证书][data]

| 外层参数 | \(\mathcal F(\theta)\) 的严格下界 |
| --- | ---: |
| \(\lambda^2/N\) | \(1.1256999817379\times10^{-21}\) |
| \(\delta\) | \(1.1256999687109\times10^{-21}\) |
| \(\delta/100\) | \(2.019475193139\times10^{-22}\) |

给定 \(A,M_0\)，连续最优角的任一正宽邻域与共移双素数对齐相位的任一正宽邻域包含联合钟的非空开集。原混合频率分离、Landau 估计和 Weyl 判据给出其中有任意高的实际计重编号。由连续性 \(\inf_n G_n=0\)。对任意 \(\varepsilon>0\)，取一个 \(G_n<\varepsilon\) 的固定编号，则 \(0\le\mathcal F(\theta)\le G_n-\theta\log w_n\)。令 \(\theta\downarrow0\) 再令 \(\varepsilon\downarrow0\) 得 \(\mathcal F(\theta)\to0\)。精确双素数对齐的混合频率排除仍成立，零角也因全圆极小为非零而有正差。这给出逐号严格正与全高度下确界为零的同一实例。Haar 极限提供逼近存在性，首个实际编号和相应制备质量需要有效证书。[精确对齐排除与 Haar 开盒][haar]

## 参考能量密度与局域标定

固定半径的原计算以每源 \(M_{\rm KK}^4\) 无量纲化。在径向模型的四维 Einstein 标架，\(Q=M_0^{-8}M_{\rm KK}^{12}\)，所以参考点的 \(Q_0=M_0^4=1.6\times10^{65}\,\mathrm{GeV}^4\)。按原每源归一，\(Q_0\delta=1.80112\times10^{44}\,\mathrm{GeV}^4\)，前缀的相对能差与全编号平均相对能差均严格超过 \(1.80\times10^{44}\,\mathrm{GeV}^4\)。正温自由能则按自己的温度界换算，例如 \(\theta=\delta/100\) 给 \(Q_0\mathcal F>3.23\times10^{43}\,\mathrm{GeV}^4\)。[每源归一][sieve] · [Einstein 标架归一][radion]

若在同一个固定 \(A,M_0\) 上用共同的局域常数把连续最优的能量标为零，实际编号配置的相对余量就是 \(Q_0G_n\)。采用这套制备的能量平均时，该统计扇区留下 \(Q_0\mathbb E_wG\) 的正余量。在同一背景把所有势加上另一个相同常数，只会平移绝对能量基线，\(G_n\)、其分布及相对于该基线的退火自由能保持等效。绝对真空能若另作标定，需用引力有效作用中的重整化局域项固定共同基线。释放半径时这些局域项可有实际径向导数，释放联络时也须重新比较跨联络能量。要和暗能量观测比较，还须从共同作用确定所选制备或动力学态，推导其应力张量及压力，并控制反项和其余场的贡献。现有差值和外层参数无从决定观测的宇宙学常数、真空状态方程或量子引力动力学。[径向作用和匹配条件][radion] · [统一问题][book]

## 证据与复算

冻结的 \(\texttt{riemannHypothesis}\) 把经典 ζ 的非平凡零点置于临界线，供有限临界线排除和全谱 Poisson 恒等式使用。有限筛的 707 盒及 113 个计重端点取自固定证书。本席用原有限迹独立核对全角覆盖。公开复算校验全角证书和外区余量，并由 192 位 Arb 重算内区组合界、尾格求和、正温例和单位换算。\(10^{10}\) 尾段在后来更新的公开 JSON 中逐项相同。全号逼近另用联合 Haar 结果。联络、半径、有限路由、两素数权重、制备律与正温解释属于给定模型。[OMEGA MATH][omega] · [冻结 RH][rh] · [固定尾格][tail-data]

在公开复算目录或下载包解包根目录用 Python 3.12 和 python-flint 0.9.0 运行。程序校验三个输入的 SHA-256，输出有向整数下界。全角的逐盒有限迹、原 707 盒的求值以及尾格的零点计数可按各固定来源单独重放。[复算源码][replay] · [机器证书][data]

~~~sh
python3 -B -O ch39-routed-poisson-annealing.py > /tmp/ch39-routed-poisson-annealing.json
cmp /tmp/ch39-routed-poisson-annealing.json ch39-routed-poisson-annealing.json
~~~

[circle]: https://github.com/the-omega-institute/trureturing-experiments/blob/ce7c94d55eaf283f1e2c86e0898747e67119bd2b/experiments/ch39-omega-research/replay/ch39-609-prefix-circle-gap.md
[circle-data]: https://github.com/the-omega-institute/trureturing-experiments/blob/ce7c94d55eaf283f1e2c86e0898747e67119bd2b/experiments/ch39-omega-research/replay/ch39-609-prefix-circle-gap.json
[trace]: https://github.com/the-omega-institute/trureturing-experiments/blob/bf4922b2fe6b0678582e2cfc31143713e67ac0ae/experiments/ch39-omega-research/replay/ch39-finite-routed-wilson-trace.md
[sieve]: https://github.com/the-omega-institute/trureturing-experiments/blob/91e38a965bd09b636ee3d17376f5f6d8e2864642/experiments/ch39-omega-research/replay/ch39-routed-two-prime-energy-gap.md
[poisson]: https://github.com/the-omega-institute/trureturing-experiments/blob/4417f976fbdf7a9d703f9cd1518701b806f58e66/experiments/ch39-omega-research/replay/ch39-centered-poisson-gauge-windows.md
[tail-data]: https://github.com/the-omega-institute/trureturing-experiments/blob/22ee7b0910449bd399448004c7a91a5818ee4309/experiments/ch39-omega-research/replay/ch39-centered-poisson-gauge-windows.json
[haar]: https://github.com/the-omega-institute/trureturing-experiments/blob/76c281533f4ec7a846c6ea4cba7451985165ab1f/experiments/ch39-omega-research/replay/ch39-c3-actual-zero-prime-phase-exclusion.md
[radion]: https://github.com/the-omega-institute/trureturing-experiments/blob/58a34ab2d97e70baf8b066e13faabd9407594a12/experiments/ch39-omega-research/replay/ch39-finite-routed-radion.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/23358dcfdaaf2c194b0f816c26833ccb9ee542e5/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[book]: https://github.com/the-omega-institute/trureturing-books/blob/de8d3946cfab91e5d5daf183bd9fee05f9372d5e/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[replay]: ch39-routed-poisson-annealing.py
[data]: ch39-routed-poisson-annealing.json
