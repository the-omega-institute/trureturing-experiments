# 原生五点三代构造前 257 枚实际零点的自旋与规范角审计

固定原双钟、五步 Serre 荷三构造及共同固有时一圈匹配。前 257 枚实际正黎曼零点中，**209 枚不满足周期或半周期自旋的任何一个必要角条件**，24 枚仅满足周期自旋的必要角条件，24 枚仅满足半周期自旋的必要角条件。这 48 枚的交点仍未决。首枚已构造三代连续手征核的零点属于 209 枚之一。若全局低谱自旋排除（其公开证明状态待确认）成立，这 209 枚在全部 16 种自旋下均排除指定规范交点。以下独立复核较宽的角门槛及其算术后果。[固定碰撞场表 ad85f436e][collision] · [既有阈值界][window] · [首枚 Serre 证书][first] · [256 枚留出评分][holdout]


## 原高能窗的逐号结果

在给定 1 TeV 中心输入和 \(10^{13}\) 至 \(10^{17}\) GeV 能窗内，周期自旋的中央角区与三分之一周附近均已排除。唯一余下的自旋是 \((0,0,1/2,1/2)\)，规范交点要求 \(\|d+1/2\|_{\mathbb T}\) 或 \(\|3d+1/2\|_{\mathbb T}\) 小于 \(2097/125000\)。用下文同一份逐号向外区间与这一有理数比较，前 257 枚实际零点排除 242 枚，余下的编号为

~~~text
12  27  44  63  64  105  127  128  174  175  198  199  200  224  250
~~~

这些编号通过必要角窗，三支逆耦合是否在相同尺度相等仍待判断。同编号平滑中点有 13 枚通过，比实际列少第 175、250 枚。第 1 枚虽在原五步 Serre 构造中有三个同手征零模，在此处的高能窗仍排除规范交点。对同一角窗，原双钟的等分布给出至少 \(11801/12500\) 的编号下自然密度被排除。程序的 `high_window_candidates` 项列出实际与平滑两份名单。[自旋及严格角窗](ch39-equivariant-low-spectrum-spin-gauge-obstruction.md) · [周期自旋中央角区](ch39-periodic-spin-common-light-tower-cancellation.md) · [周期自旋全圆结论](ch39-periodic-spin-one-third-high-window-exclusion.md)

## 1. 从全谱必要条件到有限算术

取 \(G_0=I-\mathbf1\mathbf1^{\mathsf T}/5\)，五步 \(v_1,\ldots,v_4=e_1,\ldots,e_4\)，\(v_5=-\sum_{i=1}^4v_i\)。原生五循环保持 \(G_0\)。用正则、等变、自对偶的秩二 \(SU(2)\) 味联络及原短线角色。令

\[
 \theta_D=\arccos(1-D/1734),\quad
 x=\left\{\frac{(\theta_{724}-\theta_{244})\gamma}{2\pi}\right\},\quad
 d=\left\{\frac{(\theta_{724}-\theta_{804})\gamma}{2\pi}\right\}.
\]

花括号是取分数部分，角以周为单位。\(x\) 决定五点 \(xv_i\)，\(d\) 决定外部平坦超荷 \(qd(e^3-e^4)\)。本次使用同一实际高度产生两个角。源短味线及等变 Serre 结构见[原短线][short]、[等变提升][lift]。

设 \(s_q\) 为负手征协变平方最低本征值除以 \(4\pi^2\)，共同正标尺 \(M_{\rm KK}\) 给平方质量 \(M_{\rm KK}^2s_q\)。在 1 TeV 原中心输入、原五个带荷 Dirac 塔、未破缺规范零模的匹配中，记 \(A_i=4\pi/g_i^2\)，

\[
 J=\frac{23}{6}(A_1-A_2)-\frac{109}{15}(A_2-A_3),\qquad
 J_0=-40.58190070119\ldots .
\]

五塔 \(Q,U,D,L,E\) 的荷为 \(1,-4,2,-3,6\)，投影权为 \(-12,134/15,88/15,-88/15,46/15\)。设 \(F=\sum c_q K_q\)。原全局热迹界的短时部分使用 \(\sum c_q=0\)，给 \(\int_0^T|F|\,d\tau/\tau\le2PS(T)\)，其中 \(P=268/15\)。长时仅需 \(-F\le12 K_Q+(88/15)K_L\)。若 \(s_Q,s_L\ge1/3000=:s_*\)，则利用各自的正热迹界及共同可测权重 \(0\le H\le1\)，

\[
 J\le J_0+\frac P{4\pi}
 \big(2S(T)+L(T)e^{Ts_*}E_1(Ts_*)\big)<-0.99202
 \quad(T=15/4).
\]

此处复用既有绕数和、格热迹及指数积分的有向界，在同一分割时间重算该不等式。因而 \(J=0\) 强制 \(Q,L\) 至少一塔满足 \(s_q<1/3000\)，与共同标尺大小及高能匹配窗端点无关。正、负权塔的符号使这里无须假设其余三塔的下谱界。[全标尺背景判据及复算][window] · [场表与谱约定][collision]

**独立的宽门槛推导。** 令 \(\eta=\sigma+qd(e^3-e^4)\)，\(\sigma\in\{0,1/2\}^4\)。自对偶性使负手征平方为协变 Laplace 算子，除去常旋量重数取秩二扭转丛的 \(L^2\) 单位低模 \(u\)。等变性把它搬运到角色 \(\eta'=(R^k)^*\eta\) 的同能低模 \(v\)。以概率体积归一，由 Kato 热核支配与 Cauchy–Schwarz，

\[
 \|u\|_\infty^2=\|v\|_\infty^2=B^2
 \le e^{3s_q}\sum_{n\in\mathbb Z^4} e^{-3(\sum_i n_i^2+(\sum_i n_i)^2)}
 <1.053.
\]

数值界保留 \(\|n\|_\infty\le8\)，外侧第 \(j\) 层的重数至多 \(80j^3\)，以几何比界定正尾。行列式平行平凡化给 \(f=\langle u,v\rangle\)、\(w=u\wedge v\) 两个标量截面，角色分别为 \(\eta'-\eta,\eta'+\eta\)。Gram 恒等式与 \((B^2-|u|^2)(B^2-|v|^2)\ge0\) 给 \(\|f\|_2^2+\|w\|_2^2\ge B^2(2-B^2)\)。各自的导数乘积法则给 \(\|\nabla f\|_2^2/(4\pi^2),\|\nabla w\|_2^2/(4\pi^2)\le4B^2s_q\)。故两角色的最低标量平方动量 \(g_-^2,g_+^2\) 满足

\[
 \min(g_-^2,g_+^2)\le\frac{8s_q}{2-B^2}<0.054^2.
\]

倒格范数 \(\|\xi\|_*^2=\sum_{i=1}^4\xi_i^2+(\sum_{i=1}^4\xi_i)^2\) 等于五步实提升平方和。令 \(h_i=\eta(v_i)\bmod1\)。取 \(k=1\)，存在一个共同符号 \(\epsilon=\pm1\)，全部 \(\operatorname{dist}(h_{i+1}-\epsilon h_i,\mathbb Z)<0.054\)。沿不读短线角的 \(5,1,2\) 三步，半整数必相同为 \(b\in\{0,1/2\}\)。步 3、4 写成 \(b+\delta_3,b+\delta_4\bmod1\)，其中 \(|\delta_i|<0.054\)。五步和为零模一强制 \(5b+\delta_3+\delta_4\in\mathbb Z\)，故 \(b=0\) 且 \(\sigma_3=\sigma_4=a\)。余下自旋正是 \(\sigma=(0,0,a,a)\)。

取 \(k=2\)，写 \(z=qd+a\bmod1\)，五步值为 \((0,0,z,-z,0)\)，旋转后为 \((z,-z,0,0,0)\)。和与差的四个非零分量组成两对互反值，取配对的最短提升即可满足实和为零，因此两标量最小平方动量均为 \(4\operatorname{dist}(z,\mathbb Z)^2\)。代入上界得

\[
 \operatorname{dist}(qd+a,\mathbb Z)^2\le \frac{2s_q}{2-B^2}
 < (27/1000)^2.
\]

这里 \(a=0,1/2\) 时反号保持圆距离，故 \(q_L=-3\) 可用 \(q=3\)。本次只使用较宽的 \(27/1000\) 门槛。独立推导核对了 14 种自旋的排除机制和宽角界。原解析稿 [ch39-equivariant-low-spectrum-spin-gauge-obstruction](ch39-equivariant-low-spectrum-spin-gauge-obstruction.md) 的公开版本待核实，物理排除结论仍按其全局解析假设陈述。此推导应用于指定等变联络、平行行列式、正则三代核、五塔与共同固有时处方。

## 2. 257 对严格编号与外向比较

实际侧令 \(\gamma_n\) 为非平凡正零点纵坐标，按重数排序。FLINT 建议二进区间 \([j/2^{128},(j+1)/2^{128}]\)，程序分别验证全临界带计数 \(N(j/2^{128})=n-1,\ N((j+1)/2^{128})=n\)，以及连续 Hardy \(Z\) 在两端严格异号。后一项给出临界线零点，前一项保证编号和单重性。全部 257 项各自通过两项守卫。独立逐号取根和批量取根建议的二进区间也逐项相同。

同编号平滑中点 \(g_n\) 取
\[
 \vartheta(g_n)=\pi(n-3/2),\qquad
 \vartheta(t)=\Im\log\Gamma(1/4+it/2)-(t/2)\log\pi
\]
在 \(t>14\) 的上升支。由 digamma 正项导数级数，\(\Re\psi(1/4+it/2)\) 严格递增，程序核验 \(\vartheta'(14)>0\) 及上下端点的严格不等式。整数二分给所有 \(g_n\) 的同宽二进区间，尤其首枚沿用上升支约定。第 2–257 枚的实际及平滑高度区间下端与既有 Serre 评分脚本完全相同。本次也核验每个高度的 \(0<x<1\)。前 257 枚实际样本及第 2–257 枚平滑对照的三代 Serre 连续模型，已有逐样本的四点子式证书及稳定性证明。全实相位定理覆盖首枚平滑中点，因为本次也认证其首钟严格处在内区。首枚实际 \(x=0.92708282782569018223\ldots\)。[首枚几何证书][first] · [原留出评分][holdout] · [全相位例外定理][phase] · [FLINT 全带计数](https://flintlib.org/doc/acb_dirichlet.html#c.acb_dirichlet_zeta_nzeros) · [平滑中点](零点相对平滑计数的偏移如何改变规范交点.md)

将整个高度区间送入短线斜率，认证取分数部分的整数分支，再用 Arb 向外包围四个 \(r_{q,a}=\operatorname{dist}(qd+a,\mathbb Z)\)。以 \(10^{-36}\) 为十进网格，逐项向下取下端、向上取上端。上端严格小于 \(27/1000\) 才通过，下端严格大于该值才排除。两种输入各有 1028 项严格比较，等号与数值未决均为零。每种自旋对 \(q=1,3\) 取并。

| 输入 | 两种均未通过 | 仅周期 | 仅半周期 | 两种都通过 |
| --- | ---: | ---: | ---: | ---: |
| 实际 \(\gamma_n\) | 209 | 24 | 24 | 0 |
| 平滑 \(g_n\) | 210 | 23 | 24 | 0 |

实际侧周期未决编号为 6、19、34、35、36、53、54、73、93、94、95、116、139、161、162、163、164、186、187、211、235、236、237、238。

实际侧半周期自旋 \((0,0,1/2,1/2)\) 未决编号为 **12、13、27、44、62、63、64、84、105、126、127、128、129、150、174、175、197、198、199、200、201、224、249、250**。

实际侧最窄比较出现在第 84 枚、半周期 \(q=3\)，其距离约为 \(0.02690128649712107445217\)。到阈值的严格余量包围（单位 \(10^{-36}\)）为
\([98713502878925547829641329281669,98713502878925547829641329281670]\)，约 \(9.87135\times10^{-5}\)。它也是实际侧两自旋并判据的最窄余量。平滑侧对应最窄余量在第 54 枚周期 \(q=3\)，为 \(0.00018482223063186044130\ldots\)，方向为排除。

首枚实际短线角的外向包围为
\[
10^{-36}[874749272439662750992286281222643536,\,
874749272439662750992286281222643537].
\]
四个距离如下（表中取近似值，严格区间见逐号证书）。

| 首枚距离 | 周期 \(q=1\) | 周期 \(q=3\) | 半周期 \(q=1\) | 半周期 \(q=3\) |
|---|---:|---:|---:|---:|
| 实际 | 0.125250727560337249 | 0.375752182681011747 | 0.374749272439662751 | 0.124247817318988253 |
| 平滑 | 0.128646293286123548 | 0.385938879858370645 | 0.371353706713876452 | 0.114061120141629355 |

首枚平滑 \(d=0.87135370671387645171705\ldots\)，同一斜率 \((\theta_{724}-\theta_{804})/(2\pi)\) 乘 \(\gamma_1-g_1=-0.38319448652753986008\ldots\)，短线角的带符号差为 \(+0.00339556572578629927524\ldots\) 周。两种输入均落在两种必要角集合之外。全部 257 对的实提升角差绝对值小于 \(1/2\)，因此也给最短圆距离。最大绝对差在第 34 枚，约 \(0.008806649736886397212\) 周。

实际和平滑掩码的交叉表如下。

| 实际 \ 平滑 | 均未通过 | 仅周期 | 仅半周期 |
|---|---:|---:|---:|
| 均未通过 | 207 | 0 | 2 |
| 仅周期 | 1 | 23 | 0 |
| 仅半周期 | 2 | 0 | 22 |

故五处分类改变。下表的有符号差为实际与平滑短线角实提升之差，数值为近似。

| 编号 | 实际 | 平滑 | 短线差（周） |
|---:|---|---|---:|
| 54 | 周期 | 均未通过 | +0.00501496811504 |
| 83 | 均未通过 | 半周期 | +0.00517324115150 |
| 151 | 均未通过 | 半周期 | −0.00491707774720 |
| 175 | 半周期 | 均未通过 | +0.00402911167909 |
| 201 | 半周期 | 均未通过 | +0.00317184139849 |

这提供了原始实际短线角的有限算术影响。首枚的三代手征核与指定全谱规范匹配的必要条件不能同时实现（条件如第 1 节）。其余通过角筛的项仍须独立验证完整匹配。全样本包含已经用于构造的首枚及此前评过的 256 枚，属于回顾性比较。未来前向检验需事先固定新编号、场表、权重类和角判据，再认证实际高度与匹配。

## 3. 精确弧长与 Weyl 极限

记 \(\rho=27/1000\)。周期的弧心为 \(0,1/3,2/3\)，半周期的弧心为 \(1/6,1/2,5/6\)。每组 \(q=1\) 的半宽 \(\rho\) 弧包含同心的 \(q=3\) 半宽 \(\rho/3\) 弧，另两条半宽 \(\rho/3\) 弧互不重合。两组弧间的最邻近心距 \(1/6>2\rho\)。所以每个自旋掩码的并长恰为 \(2\rho+4\rho/3=9/100\)，两种自旋的并长恰为 \(18/100\)。

原实际双钟的无条件 Weyl 定理按重数排序。投影 \(d=x-y\bmod1\) 将二维 Haar 测度推到圆周 Haar 测度。圆弧边界为有限点，第一钟碰撞线 \(x=0\) 的原像亦为空测集，故角必要集合的实际编号自然密度为每种 **9%**、可任选两种自旋时 **18%**。由全局解析条件，在给定模型的正则内区可推出至少 82% 的实际编号排除全部自旋下的交点，固定任一余下自旋则至少排除 91%。有限样本的 209/257 和 24/257 各是实测频率。自然密度结论覆盖所有正零点的编号极限，有限新编号的命中时限待定。[原 Weyl 逐字符证明][haar] · [Ford–Zaharescu](https://arxiv.org/pdf/math/0405459v2)

## 4. 复算

在 replay 目录执行。Python 3.12.13、python-flint 0.9.0、FLINT 3.6.0，Arb 单线程 256 位。下面第一条同时核对本地来源 SHA-256、先前 256 对高度下端、逐枚取根及热常数。第二条输出完整逐号记录与汇总，第三条只输出给定编号的相同记录，可将本脚本独立复制到有 python-flint 的环境中使用。

~~~sh
python3 -B ch39-native-first-257-spin-gauge-arc-audit.py --check-sources
python3 -B ch39-native-first-257-spin-gauge-arc-audit.py --rows
python3 -B ch39-native-first-257-spin-gauge-arc-audit.py --ordinal 84
~~~

默认汇总中记录摘要仅覆盖 257 条按编号升序的 JSON 行（键排序、无多余空格、ASCII，每行 LF），共 526251 字节，SHA-256 为 **8cbfba3003abb65be8acc1796737f40649b1811fc2358e2008507b84166f2739**。高度下端的单位为 \(2^{-128}\)，其上端为下一格。所有有符号高度差、相位和距离区间的单位为 \(10^{-36}\)。整数分支、计数、Hardy 符号、平滑端点符号及比较结果均包含在逐号记录中。实际复算退出 0，标准错误为空。抽取第 1、34、54、83、84、151、175、201、257 枚使用独立单号命令复算，逐号 JSON 字节相同。[Python 复算](ch39-native-first-257-spin-gauge-arc-audit.py)

来源锚点沿用本次任务指定的 [ad85f436e][collision]、[8e1619cc2][source8]、[7d1bfb593][source7]，本地复算以脚本列出的内容 SHA-256 固定输入。直接读取三个固定公开提交的原文件，核对 ad85f436e 的碰撞谱正文、8e1619cc2 的阈值正文及脚本与全实相位正文、7d1bfb593 的留出评分正文及脚本，六个文件与本地字节及相应 SHA-256 完全一致。本文的解析推导只使用全局绕数和低谱估计，碰撞中心及周期卫星的额外排除留给其各自已公开的独立证据。

结论仅用于原生固定模型的一圈共同固有时规范匹配。相互作用格点手征测度、汤川与质子、洛伦兹引力与暗能量、规范阈值及电弱标度的第一性原理推导均仍开放，原四问总账为 **0/4**。[《量子计算的几何直觉》§33.9][book] · [《Omega 统一》§15.3][omega]

[collision]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad85f436e6163e9114f81b4718ff6107db6871c0/experiments/ch39-omega-research/replay/ch39-instantonic-collision-twist-spectrum.md
[window]: https://github.com/the-omega-institute/trureturing-experiments/blob/8e1619cc2/experiments/ch39-omega-research/replay/ch39-uniform-collision-gauge-window-on-interior.md
[short]: https://github.com/the-omega-institute/trureturing-experiments/blob/33d7380518bf00d384d59afd3a896b5348af5751/experiments/ch39-omega-research/replay/ch39-hypercharge-from-native-short-flavor-line.md
[lift]: https://github.com/the-omega-institute/trureturing-experiments/blob/7aff911026e0e166b42fb40425eb4f3a5f622bec/experiments/ch39-omega-research/replay/ch39-cyclic-serre-family-characters-and-ckm.md
[first]: https://github.com/the-omega-institute/trureturing-experiments/blob/5e5fe96ffd5292d280f1565bbd733ba82b82b54f/experiments/ch39-omega-research/replay/ch39-cyclic-serre-explicit-first-zero-theta.md
[holdout]: https://github.com/the-omega-institute/trureturing-experiments/blob/7d1bfb593/experiments/ch39-omega-research/replay/ch39-cyclic-serre-zero-holdout-score.md
[phase]: https://github.com/the-omega-institute/trureturing-experiments/blob/8e1619cc2/experiments/ch39-omega-research/replay/ch39-cyclic-serre-phase-exception-set.md
[haar]: https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-six-magnetic-box-frequency.md#逐字符的零点平均
[source8]: https://github.com/the-omega-institute/trureturing-experiments/tree/8e1619cc2/experiments/ch39-omega-research
[source7]: https://github.com/the-omega-institute/trureturing-experiments/tree/7d1bfb593/experiments/ch39-omega-research
[book]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q1-action-and-ew
