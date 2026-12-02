# Wilson 角的驻点密度与正密度匹配证书

第 39 章的固定两档质量证书在 \(t=\log(\mu/(1\,\mathrm{TeV}))=26.90320645\) 认证了整段顶输入带上的规范与六边十三项味读数。它包含差钟的两条闭带
\[
I=\pm[93.38,93.45]\times10^{-9}\quad\text{（周）}.
\]
首钟稳定且差钟落在 \(I\) 的编号构成集合 \(W\)。它的计重自然密度恰为 \(\delta=2(93.45-93.38)10^{-9}=1.4\times10^{-10}\)。以下证明给出同一条件下这些读数与沿可自由变化的 Wilson 角达到驻点之间的分界。[固定尺度的联合证书][witness]

## 算术输入与角变分

设 \(\mathbb T=\mathbb R/\mathbb Z\)，取 \(\theta_s=\arccos(1-s/1734)\)、\(\alpha=\theta_{724}-\theta_{244}\)、\(\beta=\theta_{724}-\theta_{804}\)。原生双钟是 \(x_n=(u_n,d_n)=(\alpha\gamma_n,\beta\gamma_n)/(2\pi)\bmod\mathbb Z^2\)，\(\gamma_n\) 为正非平凡 \(\zeta\) 零点高度，按解析重数编号。Omega Math 引用的冻结定理 **D5.S3.Zeros.GRH.riemannHypothesis** 给出临界线。原双钟的频率分离给出 \(h\alpha+j\beta\ne0\) 对每个非零整数对成立。由已发表的兰道公式，固定 \(x=\exp(|h\alpha+j\beta|)>1\) 时，临界线上 \(\sum_{0<\gamma\le T}x^{i\gamma}=O_x(T)\)，含可能出现的素数幂主项。对负频率取共轭。用 \(N(T)\sim T\log T/(2\pi)\) 归一化，Weyl 判据给出
\[
\mu_N=\frac1N\sum_{n\le N}\delta_{x_n}\ \Longrightarrow\ m_{\mathbb T^2}.
\]
这里 \(m_{\mathbb T^2}\) 是归一化 Haar 测度。按编号截断可落在同高重数块内部，块长由零点计数式控制为 \(O(\log T)\)，故极限相同。固定证书的稳定域 \(U=\mathbb T\setminus\{0,1/2\}\) 与 \(I\) 给出 Haar 边界零测的 \(U\times I\)。因此 \(W\) 的自然密度等于 \(|I|\)。[双钟与计数证明][witness] · [Omega Math 的 RH 证据][omega] · [冻结声明][rh]

用弧度 \(\theta=2\pi d\bmod 2\pi\)，令 \(F=\partial_\theta V\) 和 \(H=\partial_\theta^2V\)。\(V(u,\theta)\) 是一个预先给定的周期势族，角变分固定 \(u\) 与该支的其余物理输入。如果全作用允许这个自由变分，光滑局部极小必有 \(F=0\) 和 \(H\ge0\)。统一正刚度 \(H\ge\kappa>0\) 是额外前提。对作为独立动力学变量的首钟或径向模，还需其各自的驻定条件，联合稳定性还需控制混合变分。

## 定理一。解析非平坦势的精确驻点编号

设稳定首钟的边界是有限点集 \(B\subset\mathbb T\)，每个稳定分支定义在一个连通开条带 \(J\times\mathbb T\) 上，其中 \(J\) 是去掉 \(B\) 后的区间，或无边界时的整圆。若 \(V\) 在该条带上关于两变量实解析，且 \(F\) 在该条带上不恒为零，则该支上满足 \(F(u_n,2\pi d_n)=0\) 的编号自然上密度为零。有限个这样的分支并集也有自然上密度零。

**证明。** 在每支选 \(F(u_*,\theta_*)\ne0\)。解析函数 \(u\mapsto F(u,\theta_*)\) 的零点离散，因此除一个一维零测的首钟集合外，每个 \(u\) 的角切片 \(F(u,\cdot)\) 都是非恒零的圆上解析函数，只有有限个零点。Fubini 给出二维零测。为将它传给编号，取小闭管
\[
D_\eta=\{(u,d):\operatorname{dist}_{\mathbb T}(u,B)\le\eta\}.
\]
当 \(B\ne\varnothing\) 时，\(m(D_\eta)\le 2|B|\eta\)。在离边界至少 \(\eta\) 的闭片上，连续 \(F\) 的精确零集是环面上的紧零测集。原驻点集合包含在这些有限个紧零集与 \(D_\eta\) 的并中。由 Portmanteau 的闭集上界，访问上密度至多 \(2|B|\eta\)。令 \(\eta\downarrow0\) 即得。无边界时直接用全环面的紧零集。坐标缝 \(d=\pm1/2\) 的两侧代表同一个圆点。若证明用开坐标图，也可再给缝线加宽 \(2\eta\) 的闭管。

若 \(F\) 在某支恒零，则对该支的每个 \(u\)，\(V\) 仅依赖 \(u\)，整圆都驻定，该势沿 Wilson 方向没有选择力。该支若覆盖正测首钟区，便可产生正密度的精确驻点编号。解析非平坦分支允许少数 \(u\) 切片整圆平坦，证明已把这些切片计入零集中。仅有光滑性时，正测平区也可出现在一个非恒平分支内。例如在圆上选一个支撑于真弧的光滑凸起作 \(V\)，其支撑外的开弧有 \(F=H=0\)。那条开弧本身就给正密度。非解析情形的零测结论需要进一步条件。

### 连续二阶角导数与正刚度

即使 \(V\) 依赖 \(u\) 的方式非解析，只要在每支 \(F,H\) 联合连续且 \(\partial_\theta F=H\)，满足 \(F=0,\ H\ge\kappa>0\) 的编号仍有自然上密度零。每个首钟闭片上的该集合是紧集。任意点附近都有一块 \(H>\kappa/2\) 的双钟坐标矩形，每个固定 \(u\) 的切片在该矩形至多有一个 \(F\) 的零点。用紧性取有限个矩形，再用 Fubini 得到闭片上的紧零测集。若 \(F\) 对两变量为 \(C^1\)，这些局部零集也可直接由隐函数定理写成图像。边界管的处理同上。

## 定理二。有限 Fourier 次数的准驻点密度

令 \(K\ge0\) 为整数。假设对每个 \(u\)，\(V(u,\cdot)\) 是次数至多 \(K\) 的实三角多项式，系数关于 \(u\) 连续。给定 \(\varepsilon\ge0\) 与 \(\kappa>0\)，则
\[
C_{\varepsilon,\kappa}=\{(u,d): |F(u,2\pi d)|\le\varepsilon,\quad H(u,2\pi d)\ge\kappa\}
\]
为闭集，且其编号访问自然上密度不超过
\[
\boxed{\min\!\left(1,\frac{K\varepsilon}{\pi\kappa}\right)} .
\]

**证明。** 固定 \(u\)。\(H-\kappa\) 的圆均值为 \(-\kappa\)，故它非恒零且在某点为负。若 \(K=0\) 则 \(H=0\)，集合为空。其余情形，\(H-\kappa\) 乘上 \(z^K\) 后成为 \(z=e^{i\theta}\) 的非零多项式，次数至多 \(2K\)。因此圆上零点至多 \(2K\) 个。把零点两侧皆非负的弧拼接成同一段，\(\{H\ge\kappa\}\) 的每个正长度分支恰有两个不同端点，端点不被不同分支共用。负值点允许在圆上选一处切口，故最多 \(K\) 条这样的弧。孤立切点是有限零测集。沿每条弧以弧度计，\(F\) 严格递增，且对弧上 \(\theta_1\le\theta_2\) 有 \(F(\theta_2)-F(\theta_1)\ge\kappa(\theta_2-\theta_1)\)。落在 \([-\varepsilon,\varepsilon]\) 的那段长至多 \(2\varepsilon/\kappa\)。除以 \(2\pi\) 并用 Fubini 得到 Haar 测度上界，再由 Portmanteau 的闭集上界得到访问上密度。即使 \(\varepsilon=0\) 时某些编号精确命中，闭集上界仍为零。

若系数只在稳定分支内连续，对每个首钟闭片应用同一闭集上界，再让有限边界管的宽度趋零。对每个 \(u\) 只有一支可用时，积分中仍只计该支，即使 \(V\) 随 \(u\) 移动最低角也一样。若同一 \(u\) 同时允许多支且命中任意一支即可，需对其取并。若重叠的支次数分别为 \(K_j\)，共同阈值下可用 \(\min(1,\varepsilon\sum_j K_j/(\pi\kappa))\)。这里要求每支在整个角圆上是周期三角多项式。任意拼接的分段角势没有该 \(K\) 的根数保证。

## 固定证书必须满足的容差与有限例

解析非平坦条件下，\(W\) 中虽有正密度的编号达到规范与味读数容差，精确角驻定的子集仍只有自然密度零。因此在这种势下，\(W\) 中非驻定的编号自然密度仍为 \(\delta\)。若要求 \(W\) 整个集合满足定理二的准驻点与刚度，比较下密度和上密度，\(K\ge1\) 时必有
\[
\frac{\varepsilon}{\kappa}\ \ge\ \frac{\pi\delta}{K}
=\frac{\pi}{K}\,1.4\times10^{-10}.
\]
这里导数变量是弧度，\(\pi\delta\) 介于 \(4.3982297150\times10^{-10}\) 与 \(4.3982297151\times10^{-10}\) 之间。若 \(\varepsilon<\pi\kappa\delta/K\)，则 \(W\) 内不满足双重阈值的编号自然下密度至少为 \(\delta-K\varepsilon/(\pi\kappa)>0\)。\(K=0\) 时任意 \(\varepsilon\) 都无法达到正刚度。

取示范势 \(V=1-\cos\theta\)。在 \(I\) 两条完整闭带上，Arb 给出 \(5.86\times10^{-7}<|F|<5.88\times10^{-7}\) 和 \(H>0.999999999999\)，其中 \(F\) 的符号同 \(d\)。取上界为 \(\varepsilon\)、曲率下界为 \(\kappa\)，定理二的密度上界在 \(1.87\times10^{-7}\) 与 \(1.88\times10^{-7}\) 之间。两枚已认证的实际编号 \(1665780304\) 和 \(2852211511\) 也满足该导数与曲率界，角向势导数 \(F\) 分别约为 \(-5.86720925695\times10^{-7}\) 和 \(+5.86945216911\times10^{-7}\)。第一枚在 \(I\) 外，第二枚在正带内。两枚的高度、计重编号和稳定首钟由证书复算，规范匹配见原报告。余弦势在这里是明确给定的示范输入。[原双编号证书][actual] · [区间复算][replay]

可在复算目录或公开 ZIP 解包根，用 Python 3 和 python-flint 0.9.0 执行。程序重跑两枚实际零点的端点总计数、Hardy 变号和双钟隔离，并计算整个 \(I\) 及各自角盒上的导数。规范流和味读数的区间推进沿用已公开的独立复算入口。

~~~sh
python3 -B ch39-wilson-stationary-density-bound.py
python3 -B -O ch39-wilson-stationary-density-bound.py
~~~

## 真空选择还需的输入

固定场表的物理一圈证据还给出两个独立判据。每个联络的零角在同联络相对势中具有严格最低能量，因此 \(I\) 内各角有更低的同联络竞争角。固定标记、形状和味联络时，全圆非零绕行物质项至多有一个有限径向驻点，若有则为严格极大。将这些模型结论用于完整作用需要指定同一减除下的总势，处理零角味联络基线、零体质量标量的 VEV、相互作用项和引力径向项。[同联络相对势][potential] · [全圆径向证书][radial]

如果总势用次数 \(K\) 的多项式截断，且余项一阶和二阶角导数的统一绝对上界分别为 \(r_1\) 和 \(r_2<\kappa\)，那么总势的 \((\varepsilon,\kappa)\) 事件必落在截断势的 \((\varepsilon+r_1,\kappa-r_2)\) 事件内。可用这对阈值代入定理二。单个或零密度的实际编号仍可能确切驻定，其物理判定还需逐号证明精确方程和其余允许方向的稳定性。若角被约束为离散选择，驻点定理的自由角变分前提就不适用。

[witness]: https://github.com/the-omega-institute/trureturing-experiments/blob/8d7e764a5c6d53ac3ecbe85289f2e34a033ee967/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-joint-six-edge-density.md
[actual]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[potential]: ch39-two-fixed-mass-periodic-scalars.md
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[replay]: ch39-wilson-stationary-density-bound.py
