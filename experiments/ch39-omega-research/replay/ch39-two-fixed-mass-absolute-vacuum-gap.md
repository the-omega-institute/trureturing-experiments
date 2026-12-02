# 固定两档质量模型的全尺度绝对真空能隙

固定原五座 Dirac 味塔、自旋 \(0011\)、七行共 168 个普通周期味单态复标量分量（体质量 \(0\) 和 \(10^9\,\mathrm{GeV}\)）、零标量 VEV、\(M=M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)，以及原 1 TeV 规范中心 \(g=(0.467453,0.63811,1.0583)\)。用周计 Wilson 角 \(b=de\)，\(e=(0,0,1,-1)\)，取 \(|d|\le1/2\) 的代表。对首钟 \(u\) 决定的稳定联络 \(A=A(u)\)，令 \(F_A(d)=[V_A(de)-V_A(0)]/M^4\)，\(E(u,d)=B(u)+M^4F_A(d)\)。共同处方给出的味基线 \(B(u)=V_{A(u)}(0)\) 可以是稳定域上任意有限、连续且下有界的函数。对每个在允许尺度 \(\mu\in[10^{13},10^{15}]\,\mathrm{GeV}\) 和顶输入 \(y_t(1\,\mathrm{TeV})\in[0.8573,0.8659]\) 中某处满足 \(\Delta\le 0.001\) 的实际编号，其绝对能量距同域下确界严格超过 \(1.1958949200288\times10^{48}\,\mathrm{GeV}^4\)。[固定场表和两枚有限算术见证][model] · [全尺度排除][flow]

## 下确界与全尺度能隙

令 \(U=(\mathbb R/\mathbb Z)\setminus\{0,1/2\}\)。取 \(S=U\)，或取整个紧集 \(S=U_\eta=\{u:\operatorname{dist}(u,\{0,1/2\})\ge\eta\}\)，其中 \(0<\eta<1/4\)。记 \(m_S=\inf_{u\in S}B(u)\)。既有整体下确界证明以稳定首钟和零角的联合逼近为依据。这里在固定两档场表上沿用该论证。由全圆下界 \(F_A(d)\ge0.0081858d^2\) 得 \(E\ge m_S\)。对每个 \(r>0\)，连续性使 \(B<m_S+r/2\) 在 \(S\) 内含有一个开弧，即使紧集上的最小值位于端点也可从内侧取弧。由 \(F_A(0)=F_A'(0)=0\) 和 \(F_A''(d)<33.888472\)，当 \(|d|\le d_*:=93.49\times10^{-9}\) 时有统一上界 \(F_A(d)\le17d^2\)。在上述开弧上再取正宽的零角窗，使 \(17M^4d^2<r/2\)。双钟 Haar 等分布给出这块开矩形的正计重自然密度，所以存在实际编号，且有无穷多枚满足 \(E<m_S+r\)。因此
\[
\inf_{n:\,u_n\in S} E(u_n,d_n)=\inf_{u\in S}B(u)=m_S .
\]
证明覆盖非退化的 \(U_\eta\)。端点 \(\eta=1/4\) 只留下两个首钟相位，Haar 等分布对这些指定相位的精确命中不提供保证。若在 \(U\) 上 \(B\) 无下界，同一开矩形论证对任意负能量目标都成立，绝对下确界为 \(-\infty\)，此时相对它的有限真空能隙没有定义。若有限下确界被实际编号取得，则需同时有 \(d_n=0\) 和 \(B(u_n)=m_S\)。[已有总能下确界 §3][prior] · [同场表双钟 Haar 与稳定紧集][haar] · [统一曲率][near]

全尺度证书 \(c8376465\) 给出 \(|d|\le d_0:=1.874\times10^{-9}\) 时整个尺度与顶输入带上 \(\Delta>0.00118\)。任一达标点因此满足 \(|d|>d_0\)。用 \(8c908aef\) 在 \(0<|d|\le d_*\) 的 \(F_A(d)>4.25661d^2/2\)。在 \(d_*<|d|\le1/2\) 用 \(655776a7\) 的全环面下界 \(0.0040929|b|^2\)，沿短线等于 \(0.0081858d^2\)。两个分支的右端常数由有理数运算得到
\[
\begin{aligned}
d_0<|d|\le d_*:\qquad M^4F_A(d)&>1.1958949200288\times10^{48}\,\mathrm{GeV}^4,\\
d_*<|d|\le1/2:\qquad M^4F_A(d)&>1.14475205476128\times10^{49}\,\mathrm{GeV}^4 .
\end{aligned}
\]
记较小常数为 \(G\)。因为 \(B(u)\ge m_S\)，每枚达标编号都满足 \(E(u_n,d_n)-m_S>G>1.19\times10^{48}\,\mathrm{GeV}^4\)。[全尺度闭角窗][flow] · [近角曲率][near] · [全环面势下界][far] · [有理复算][replay]

取 \(0<r<G\)。含有首枚 \(E<m_S+r\) 见证的每个有限前缀，在限制到 \(u_n\in S\) 后，都有绝对能量最小值小于 \(m_S+r\)。因而这些前缀的每个最小者均在允许的全能标内失配。起始编号依赖 \(B,S,r\)，本证明未给数值。对任意两枚首钟相异的编号，可以用有界连续函数独立改变其两处基线值，故两点的有限能量次序可以翻转。两点共用首钟时，基线差为零。上述全局能隙适用于每个这样的 \(B\)。[原跨联络两点比较][near]

## 近似最小化与额外角势的阈值

令 \(\varepsilon\ge0\) 为选中点超过所比较集合下确界的允许能量误差。保持上述规范流时，原势下任何 \(\varepsilon<G\) 的全局近似最小者均失配。对充分长的有限前缀也成立，取 \(r<G-\varepsilon\)。

加上有界势能密度 \(P(u,d)\)，令 \(E_P=E+P\)。以下范围均在比较域 \(S\times(\mathbb R/\mathbb Z)\) 上取。

- 对任意有界 \(P\)，定义总振幅 \(\Omega=\sup P-\inf P\)。由 \(\inf E_P\le m_S+\sup P\)，每枚达标点相对新下确界的能隙严格大于 \(G-\Omega\)。只要 \(\varepsilon+\Omega<G\)，就排除达标的近似最小者。若仅有模常数的上界 \(|P-C|\le a\)，可用 \(\varepsilon+2a<G\)。当 \(\varepsilon=0\) 时相应的 \(a\) 门槛为 \(5.979474600144\times10^{47}\,\mathrm{GeV}^4\)。
- 若 \(P\) 在每个 \((u,0)\) 处联合连续，可将 \(P(u,0)\) 纳入基线 \(\widetilde B(u)=B(u)+P(u,0)\)。定义相对同联络零角的最大降能 \(a_-=\sup_{u,d}[P(u,0)-P(u,d)]\)。开矩形逼近给 \(\inf E_P\le\inf_S\widetilde B\)，且每枚达标点有 \(E_P>\inf_S\widetilde B+G-a_-\)。故只要 \(\varepsilon+a_-<G\) 就仍排除达标者。也可用固定首钟时的角势振幅 \(\sup_u(\sup_d P(u,d)-\inf_d P(u,d))\) 或 \(\sup_{u,d}|P(u,d)-P(u,0)|\) 代替 \(a_-\)。两式均允许基线随首钟变化。

这两个扰动结论同样覆盖充分长的有限前缀。对总振幅用 \(E<m_S+r\) 的见证，对角向振幅用 \(E_P<\inf_S\widetilde B+r\) 的见证，分别取 \(r\) 小于剩余裕量。若给出的是每点能量估计误差至多 \(a\)，两点能量差在最坏情形下有 \(2a\) 的误差，可用相同的总振幅预算。所有这些结论都把 \(\Delta\) 当作原固定规范流的判据。改变阈值、流方程或允许变分的相互作用，需要另证新的匹配必要角距。[全尺度匹配条件][flow]

统一减除常数 \(C\) 令 \(E\) 与其下确界同移，既保留能隙也保留各能量导数。加入真正的角相互作用可以改变 \(\partial_d E\)。若允许在固定联络上连续变角，驻点条件为 \(M^4F_A'(d)+\partial_d P=0\)，振幅界本身不控制导数。径向驻定还需检验完整作用在对应标架的径向导数和 Hessian。既有全圆证书显示，在允许固定形状、联络和角度变半径时，非零绕行的原一圈物质势没有有限半径局部极小。完整理论仍需从共同作用给出跨联络基线、物质谱、径向局部项及可变分的场。若在引力作用中改变物理宇宙学常数项，引力方程也会改变。[角向回复力][force] · [全圆径向证书][radial]

《OMEGA MATH》引用的冻结 RH 声明提供临界线输入。双钟 Haar 使用公开的频率分离与字符和推导。两枚已知编号各自的临界带计数与 Hardy \(Z\) 变号是独立的有限算术证书。上述能隙与稳健阈值为固定物理模型内的书面推导，数值部分复用已公开的全尺度规范流和角势证书。零角精确命中及原统一问题的完整动力学选择仍开放。[《OMEGA MATH》][omega] · [冻结 RH][rh] · [双钟 Haar][haar] · [两枚编号][model]

在本目录用 Python 3 标准库复算有理端点、严格不等式和振幅预算。普通与优化模式的标准输出一致，SHA-256 为 `5babd104fd319814ea838a71a3519d1f2c7cf032f794898155169885bdc49633`。[复算程序][replay]

~~~sh
python3 -B ch39-two-fixed-mass-absolute-vacuum-gap.py
python3 -B -O ch39-two-fixed-mass-absolute-vacuum-gap.py
~~~

[replay]: ch39-two-fixed-mass-absolute-vacuum-gap.py
[flow]: https://github.com/the-omega-institute/trureturing-experiments/blob/c837646511f50ffa8ce4a56e71502d0f372b0c4a/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-all-scale-low-angle.md
[near]: https://github.com/the-omega-institute/trureturing-experiments/blob/8c908aef439f7319a6fc5152fc5cf7277eefc414/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-cross-background-angle-cost.md
[far]: https://github.com/the-omega-institute/trureturing-experiments/blob/655776a7c37061b31e8888fd7f608d39fb069e07/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-periodic-scalars.md
[model]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[prior]: https://github.com/the-omega-institute/trureturing-experiments/blob/c837646511f50ffa8ce4a56e71502d0f372b0c4a/experiments/ch39-omega-research/replay/ch39-periodic-scalars-every-wilson-zero-event.md#3-相邻命中的编号空档与味相位
[haar]: https://github.com/the-omega-institute/trureturing-experiments/blob/54f3906dae3b5b91682c765e925c888fa573b88f/experiments/ch39-omega-research/replay/ch39-extended-stable-compact-density-with-two-physical-zeros.md
[force]: https://github.com/the-omega-institute/trureturing-experiments/blob/0b7f81b9708c2c4e371b74ecdcecd0be5b322d49/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-short-line-restoring-force.md
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
