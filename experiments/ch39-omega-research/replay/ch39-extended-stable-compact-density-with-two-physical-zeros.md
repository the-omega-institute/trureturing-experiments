# 稳定紧集上的双钟联合匹配与两枚实际 ζ 零点

在原两档质量模型中，固定 \(t=\log(\mu/(1\,\mathrm{TeV}))=26.90320645\)。对每个满足 \(93.325\le 10^9|d|\le93.49\) 的差钟、每个稳定首钟 \(u\)，以及整个顶初值带 \(y_t(1\,\mathrm{TeV})\in[0.8573,0.8659]\)，三支逆耦合均严格大于 \(27.65\)，极差 \(\Delta\) 严格小于 \(0.000465\)，原六边十三项味读数均通过千分之一相对容差。要求首钟离稳定壁至少 \(1/50\) 周时，该联合达标集合在实际正零点编号中的计重自然下密度至少为 \(3.036\times10^{-10}\)。第 \(1665780304\) 和 \(2852211511\) 枚已隔离的实际零点均在这个盒内。[原全顶窗][old] · [两枚实际编号][zeros] · [十三项味证书][flavor]

## 新增闭格和两枚见证

规范流沿用原五座 Dirac 味塔、自旋 \(0011\)、短线 \(b=d(0,0,1,-1)\)、\(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)、1 TeV 规范中心 \(g=(0.467453,0.63811,1.0583)\) 及同一两档周期标量质量表。共同热权方程取零标量 VEV。新增的一个闭格 \(s=10^9|d|\in[93.325,93.34]\) 以 192 位 Arb 和 \(1/512\) 有理步长推进整个顶带，包含最后短步。原首次退出时间管及热迹余项覆盖全塔。直接推进 \(D_{12}\) 和 \(D_{23}\)，用 \(\max(|D_{12}|,|D_{23}|,|D_{12}+D_{23}|)\) 控制 \(\Delta\)。[原模型及全塔误差][zeros] · [新增闭格复算][replay]

| \(s\) 闭段 | 三支逆耦合的严格下界 | \(\Delta\) 的严格上界 |
| --- | ---: | ---: |
| \([93.325,93.34]\) | \(27.65602544\) | \(0.000384190397436\) |
| \([93.34,93.49]\) | \(27.65\) | \(0.000465\) |

新增闭格的 Arb 极差上界约为 \(0.00038419039743565565\)，表中采用向外放宽的严格界。两段在 \(93.34\) 共用闭端点。标量保留项依赖 \(d^2\)，全塔余项对正负两段及全部稳定首钟一致。最大绝对差钟 \(93.49\times10^{-9}\) 同时位于原谱界半径 \(9.35\times10^{-8}\) 和十三味窗口 \(10^{-7}\) 以内。九个 CKM 模方、三个下型 Yukawa 奇异值及有号 \(J\) 的相对误差组上界分别为 \(0.000885\)、\(0.000000157\) 和 \(0.000541\)，参考值取原编号 \(11661\) 的固定标定。[全顶窗拼接][old] · [十三项味证书][flavor]

| 实际编号 \(n\) | 首钟 \(u_n\) 约值 | 到稳定壁距离的严格下界 | \(10^9d_n\) 严格包围 |
| ---: | ---: | ---: | --- |
| \(1665780304\) | \(0.9721373689985451\) | \(0.0278\) | \((-93.3795355399,-93.3795355397)\) |
| \(2852211511\) | \(0.6608224412286515\) | \(0.1608\) | \((93.4152325953,93.4152325955)\) |

原有限算术证书用全临界带计数差一及 Hardy \(Z\) 变号分别隔离两枚简单临界线零点。本次用其严格有理钟盒复核归属。两枚首钟都严格越过紧集的最小壁距，各自的有号差钟都严格位于对应反射段内部。[零点隔离与时钟证书][zeros]

## 盒测度与计重自然密度

在单位周圆上，令 \(U=(\mathbb R/\mathbb Z)\setminus\{0,1/2\}\)，\(K=U_{1/50}=\{u:\operatorname{dist}(u,\{0,1/2\})\ge1/50\}\)。\(K\) 的两个闭区间是 \([1/50,12/25]\) 和 \([13/25,49/50]\)，长度之和为 \(23/25\)。取
\[
 I=10^{-9}\bigl([-93.49,-93.325]\cup[93.325,93.49]\bigr).
\]
于是
\[
 |I|=2(93.49-93.325)10^{-9}=3.30\times10^{-10},\qquad
 |K\times I|=\frac{23}{25}|I|=\frac{759}{2500000000000}=3.036\times10^{-10}.
\]

沿用原双钟，设 \(\theta_s=\arccos(1-s/1734)\)、\(\alpha=\theta_{724}-\theta_{244}\)、\(\beta=\theta_{724}-\theta_{804}\)。用实际正零点高度 \(\gamma_n\) 读取 \(u_n=\{\alpha\gamma_n/(2\pi)\}\)，\(d_n\) 取 \(\beta\gamma_n/(2\pi)\) 的居中代表。《OMEGA MATH》所引用的冻结经典 RH 声明给出全局临界线定位。原频率分离保证每个非平凡整数对 \((h,j)\) 对应 \(h\alpha+j\beta\ne0\)。固定 \(x=\exp(|h\alpha+j\beta|)>1\)，兰道公式在 RH 下给出相应字符和 \(O_x(T)\)，负频用共轭处理。以 \(N(T)\sim T\log T/(2\pi)\) 归一化，再由 Weyl 判据得到双钟的 Haar 极限。单个同高重数块为 \(O(\log T)\)，截断在重数块内部也保留该极限。[原双钟密度证明][joint] · [OMEGA MATH][omega] · [冻结 RH][rh]

\(K\times I\) 与 \(U\times I\) 的边界均为 Haar 零测。两个盒的实际编号命中具有等于各自面积的自然密度。由包含关系，紧集上联合达标的自然下密度至少为 \(3.036\times10^{-10}\)，严格超过 \(3\times10^{-10}\)。仅从首钟圆剔除两个坏相位时，全部稳定首钟上联合达标的自然下密度至少为 \(3.30\times10^{-10}\)。这些下界只计入认证盒内的命中。密度推导尚无数值起算高度。[原双钟计数与量词][joint]

## 同一格点细化与动力学所需输入

首钟壁距保留了同一相邻步对 Serre 族的稳定子区间。原定量分离式给出 \(K\) 上归一化 theta 截面最小模 \(\tau(u)\ge (124/125)(1/50)=0.01984\)。这使细化过程能在稳定子区间内取参数极限，避开整周支点碰撞和半周严格半稳定的退化。在原 HYM 联络局部光滑依赖及紧族条件下，用同一有序五步平行输运、单锥调节质量 \(m=1\) 和 \(h=1/N\)，公开重叠核证明给出一个共同的有限 \(N_0\)。对每个 \(N\ge N_0\)，该族的物理手征核维数为 \((3,0)\)，包括相应的平坦扭转。已有证明给出固定背景或紧光滑族的门槛存在性，具体 \(N_0\) 尚无数值。这里的 theta 界是稳定壁裕量，格点 Wilson 核隙及正谱热权仍由各自的算子估计控制。[稳定域和 theta 界][stable] · [单锥手征核及紧族量词][overlap]

将规范匹配移到同一有限格上的附加条件是独立认证有限费米塔的正谱热权。证书须在整个紧盒、整个跑动区间和同一归一化下控制相对连续塔的误差，包括遗漏层，并给出足以经流传播保住容差的界。手征零模计数只约束核。已公开的有限标量格比较覆盖旧闭段，使用连续 Dirac 塔。有限费米塔的相应独立误差界尚未取得。新增闭格的结果使用连续全塔模型。[有限标量格的已证范围与输入][scalar-grid]

两枚已隔离编号的角在同一联络的原相对一圈势中有正能量代价。允许固定形状、味联络与角度作半径变分时，原五塔与周期标量的非零绕行一圈物质势在整条短线圆上无有限半径局部极小。完整统一仍需要共同作用给出场表、六边读出、Wilson 角和真空选择，确定相互作用及局部项，并验证径向稳定和两个规范差的严格同时为零。[两枚零点的角势比较][zeros] · [全圆径向排除][radial]

## 复算

在复算目录使用 Python 3 与 python-flint 0.9.0。入口核对固定脚本的 SHA-256，复用已发布的旧闭段和零点证书，检查两个钟盒归属与有理面积，并重跑新增的一个 Arb 闭格。

~~~sh
python3 -B -O ch39-extended-stable-compact-density-with-two-physical-zeros.py
~~~

[replay]: ch39-extended-stable-compact-density-with-two-physical-zeros.py
[old]: https://github.com/the-omega-institute/trureturing-experiments/blob/7f4c9b98acecfca2941363d08aa7847fdd52ad91/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-full-top-extended-joint-box.md
[zeros]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[joint]: https://github.com/the-omega-institute/trureturing-experiments/blob/8d7e764a5c6d53ac3ecbe85289f2e34a033ee967/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-joint-six-edge-density.md
[flavor]: https://github.com/the-omega-institute/trureturing-experiments/blob/3e6d143ca1a6c16c541401e01e04f9b89e07d5f2/experiments/ch39-omega-research/replay/ch39-six-edge-algebraic-quark-observables.md
[stable]: https://github.com/the-omega-institute/trureturing-experiments/blob/7f4c9b98acecfca2941363d08aa7847fdd52ad91/experiments/ch39-omega-research/replay/ch39-adjacent-serre-real-phase-separation.md
[overlap]: https://github.com/the-omega-institute/trureturing-experiments/blob/7f4c9b98acecfca2941363d08aa7847fdd52ad91/experiments/ch39-omega-research/replay/ch39-single-cone-overlap-no-extra-chiral-pairs-smooth-bundle.md
[scalar-grid]: https://github.com/the-omega-institute/trureturing-experiments/blob/1af6cce848cc66de19429c0d2bf88d2547f73453/experiments/ch39-omega-research/replay/ch39-finite-scalar-grid-retains-two-zero-full-top-gauge-window.md
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
