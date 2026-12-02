# 实际 ζ 零点的双钟与有限素数相位

令 $\gamma_n$ 为黎曼 ζ 函数全部正非平凡零点的高度，按升序及解析重数编号。设 $\theta_s=\arccos(1-s/1734)$，$\alpha=\theta_{724}-\theta_{244}$，$\beta=\theta_{724}-\theta_{804}$。任取预先固定的 $u_0,d_0\in\mathbb T=\mathbb R/\mathbb Z$，并令

$$
u_n=u_0+\frac{\alpha\gamma_n}{2\pi}\pmod 1,\qquad
d_n=d_0+\frac{\beta\gamma_n}{2\pi}\pmod 1 .
$$

$u_n$ 以 $[0,1)$ 表示，$d_n$ 以 $[-1/2,1/2)$ 表示。原物理实验取 $u_0=d_0=0$。给定任意有限个互异素数 $P=\{p_1,\ldots,p_r\}$，取 $z_{p,n}=p^{i\gamma_n}$。实际编号列 $(u_n,d_n,z_n)$ 在 $\mathbb T^2\times(S^1)^r$ 上按乘积 Haar 测度等分布。任何预先固定的素数相位旋转也保持该结论。以下使用《OMEGA MATH》所引的冻结经典 RH，延伸已公开的双钟等分布与单 Wilson 钟的素数幂共振计算。[《OMEGA MATH》][omega] · [冻结 RH][rh] · [双钟 Haar][two-clock] · [全标量塔次主项][residual]

## 逐字符的频率与 Landau 主项

取字符指标 $(h,j,\ell)\in\mathbb Z^2\times\mathbb Z^r$，令 $R=\prod_{p\in P}p^{\ell_p}\in\mathbb Q_{>0}$。写 $\chi(u,d,z)=e^{2\pi i(hu+jd)}\prod_p z_p^{\ell_p}$，则

$$
\chi(u_n,d_n,z_n)
=C\,e^{i\lambda\gamma_n},\qquad
C=e^{2\pi i(hu_0+jd_0)},\qquad
\lambda=h\alpha+j\beta+\log R .
$$

素数钟以周数写是 $\gamma_n\log p/(2\pi)$，因此字符频率里的对数前系数是 $1$。若预先把各个 $z_p$ 旋转固定角，只在 $C$ 中多出相应的单位模因子。

取 $\xi_s=e^{i\theta_s}$。它们均为代数数，因为余弦是有理数，正弦是有理数的平方根。于是 $e^{i(h\alpha+j\beta)}=\xi_{244}^{-h}\xi_{724}^{h+j}\xi_{804}^{-j}$ 是代数数。已公开的两弧非零字符证书排除 $h\alpha+j\beta=0$，除非 $h=j=0$。具体地，原壳弧差的系数从 $(h,j)$ 变为 $(h+j,-j)$，所用变换在整数格上可逆。若 $R=1$，唯一分解给出 $\ell=0$，只需这个双钟证书。若 $R\ne1$，$\lambda=0$ 会给出 $R^i=e^{-i(h\alpha+j\beta)}$。此处 $R^i$ 取实对数对应的值，Gelfond–Schneider 定理断言它超越，因为 $R$ 是异于 $0,1$ 的代数数，$i$ 是代数无理数。因此每个非平凡字符的 $\lambda$ 都非零。[两弧非零字符证书][arcs] · [双钟换基][two-clock] · [Gelfond–Schneider 定理][gs]

还有一个精确的共振分类。若 $x=e^{|\lambda|}=q^a$，其中 $q$ 是素数、$a$ 是正整数，令 $\sigma=\operatorname{sgn}\lambda$，则 $S=q^{\sigma a}/R=e^{h\alpha+j\beta}$ 是正有理数。若 $S\ne1$，Gelfond–Schneider 与 $S^i=\xi_{244}^{-h}\xi_{724}^{h+j}\xi_{804}^{-j}$ 矛盾。若 $S=1$，双钟证书给出 $h=j=0$。唯一分解随即给出 $q\in P$，$\ell_q=\sigma a$，其余指数为零。反方向直接代入。这些纯素数幂字符是全部共振。

记 $N(T)=\#\{n:\gamma_n\le T\}$。对每个上述非零频率，固定 $x=e^{|\lambda|}>1$。冻结 RH 给出 $\rho=1/2+i\gamma_n$，使 Landau 和中的 $x^\rho/\sqrt{x}$ 等于 $e^{i|\lambda|\gamma_n}$。负频取这一和的共轭。于是逐字符有

$$
\sum_{\gamma_n\le T}\chi(u_n,d_n,z_n)
=-C\,\frac{T\Lambda(x)}{2\pi\sqrt x}+O_x(\log T).
$$

这里实变量的 $\Lambda(x)$ 只在正整数素数幂上取非零值。由 Riemann–von Mangoldt 计数，$N(T)\sim T\log T/(2\pi)$，所以除以 $N(T)$ 后所有非平凡字符都趋零。平凡字符恒等于一。在编号截断处若有同高度重数块，$N(T+1)-N(T-1)=O(\log T)$，不足以改变平均。Weyl 判据给出乘积 Haar 极限。特别地，每个预先固定且边界 Haar 零测的集合有自然命中密度等于其 Haar 测度，每个非空开集有正命中下密度。这个固定字符论证给出任意高编号后的命中存在性，起算高度仍待估计。[Landau 原式][landau] · [Ford–Zaharescu 式 (1.1)][ford] · [原双钟计数][arcs]

## 素数开窗内的绝对能量下确界

固定原相邻步对 Serre 味联络族、自旋 $0011$、五座 Dirac 味塔、七行普通周期复标量及零标量 VEV。标量两档体质量为 $0$ 和 $10^9\,\mathrm{GeV}$，$M=M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}$。沿短线 $b=de$，其中 $e=(0,0,1,-1)$，沿用原热权、同背景零角减除及固定规范流。令 $U=\mathbb T\setminus\{0,1/2\}$，$A=A(u)$。已有证书对各稳定联络给出

$$
F_A(d)=\frac{V_A(de)-V_A(0)}{M^4}
\ \ge\ 0.0081858d^2 \quad (|d|\le1/2),\qquad
F_A(d)\le 17d^2 \quad (|d|\le d_*),\quad d_*=93.49\times10^{-9}.
$$

上界由 $F_A(0)=F_A'(0)=0$ 及一致曲率上界 $33.888472$ 得到。两界都用 $d$ 的周数代表。[原两档全塔热处方][outer] · [全尺度绝对能隙与圆周、曲率界][gap]

任取预先固定的非空集合 $D\subset U\times(S^1)^r$，并取任意有限、相对连续且下有界的 $B:D\to\mathbb R$。要求 $D\subset\overline{\operatorname{int}D}$，内点与闭包在 $U\times(S^1)^r$ 中取。例子包括 $U$ 或整个 $U_\eta=\{u:\operatorname{dist}(u,\{0,1/2\})\ge\eta\}$ 与任意非空素数开窗或其闭包的乘积，其中 $0<\eta<1/4$。更一般地，证明只需要每个 $\varepsilon>0$ 的相对次水平集 $B<\inf_D B+\varepsilon$ 含有环境空间的一块非空开集。边界可从内侧逼近时，极小值落在边界也适用。只指定一个素数相位或只取没有内侧的首钟边界时，精确命中需要单独的输入。

在实际编号中保留 $(u_n,z_n)\in D$，定义 $E_n=B(u_n,z_n)+M^4F_{A(u_n)}(d_n)$。令 $m_D=\inf_DB$。全圆下界给出 $E_n\ge m_D$。任给 $\varepsilon>0$，相对连续性与内侧逼近给出含在 $D$ 内的非空开集，其上 $B<m_D+\varepsilon/2$。再取零角开窗，其中 $|d|<d_*$ 且 $17M^4 d^2<\varepsilon/2$。两者的乘积有正 Haar 体积，因而无穷多枚实际编号达到 $E_n<m_D+\varepsilon$。特别地，

$$
\inf_{n:\,(u_n,z_n)\in D} E_n=\inf_{(u,z)\in D} B(u,z).
$$

若 $D$ 取正实半圆门 $\Re z_2>0$，任意固定且边界 Haar 零测的双钟事件与此门的交集，具有原事件 Haar 测度的一半作为计重自然密度。这个量词允许在 $u,z$ 上同时开固定窗口，能量结论仍要求 $d$ 可逼近零。

在原规范流中，固定 $g(1\,\mathrm{TeV})=(0.467453,0.63811,1.0583)$。若某枚保留编号在 $\mu\in[10^{13},10^{15}]\,\mathrm{GeV}$、$y_t(1\,\mathrm{TeV})\in[0.8573,0.8659]$ 中至少一对参数达到规范逆耦合极差 $\Delta\le0.001$，则全尺度证书给出 $|d_n|>1.874\times10^{-9}$。在 $|d_n|\le d_*$ 用曲率下界 $4.25661$，在 $|d_n|>d_*$ 用全圆下界。两段的严格能量下界依次为 $1.1958949200288\times10^{48}\,\mathrm{GeV}^4$ 和 $1.14475205476128\times10^{49}\,\mathrm{GeV}^4$。因此每枚这样的编号满足

$$
E_n-\inf_{m:\,(u_m,z_m)\in D}E_m
>1.1958949200288\times10^{48}\,\mathrm{GeV}^4 .
$$

如果保留集内的实际编号取得能量下确界，必须同时有 $d_n=0$ 和 $B(u_n,z_n)=m_D$。由等分布还能得出，对每个固定 $D,B$，足够长的编号前缀所保留的绝对最小者都失配。这里只沿用原流的规范达标标准。若改变塔谱、热处方、尺度或顶输入范围，规范排除与势界须在新模型重算。[原全尺度排除][scale] · [能隙两段与有理重放][gap]

## 连续双钟读数的最佳重建误差

对固定的 $p\in P$，任取连续 $f:\mathbb T^2\to\mathbb C$，以复平面弦距 $|z_{p,n}-f(u_n,d_n)|$ 衡量误差。联合列稠密，故按实际编号取上确界等于在整个积环面取最大值。给定 $(u,d)$ 时，圆上距 $f(u,d)$ 最远的点给出 $1+|f(u,d)|$。Haar 极限下的经验均方由同一个积测度给出

$$
\begin{aligned}
\sup_{n\ge1}|z_{p,n}-f(u_n,d_n)|&=1+\|f\|_\infty,\\
\lim_{N\to\infty}\frac1N\sum_{n=1}^N|z_{p,n}-f(u_n,d_n)|^2
&=1+\int_{\mathbb T^2}|f(u,d)|^2\,du\,dd.
\end{aligned}
$$

因此任意复数读出的最优一致误差与最优均方误差均为 $1$，都由 $f\equiv0$ 取得。若要求读出在单位圆上，两项分别恒为 $2$ 和 $2$。只重建 $\Re z_p$ 时，允许实值读出的对应最优值为 $1$ 和 $1/2$，也由零读出取得。若仅在固定、正体积且边界 Haar 零测的双钟窗内评分，极限均方公式改用窗内归一化 Haar，最优值相同。通过连续双钟读数再作任意连续后处理，仍属于上述 $f$。这些误差使用按实际编号的全列或固定双钟窗平均，有限的已选编号可有不同的最佳误差。

$ff37c2765$ 对全标量塔读数 $P(d)$ 给出的素数幂残差使用 $T^{-1}$ 归一化，且减去了同编号平滑中点。它在 $m=p^a$ 的载频下留下 $-\Lambda(m)\overline P/(2\pi\sqrt m)$。在 $N(T)^{-1}$ 归一化下，$T/N(T)\to0$。本页的 Haar 极限和该次主项相容，且上述共振分类指出了该残差可出现在哪些固定字符上。[全塔次主项与同编号减项][residual]

## 六枚有编号的素数相位

沿用六枚已经通过原全顶带规范容差的编号。有限门固定为 $\Re z_2>0$，不根据输出选门。下表每对为 $(\Re z_p,\Im z_p)$ 的十进制中心。真实坐标与列出的每个中心之差严格小于 $10^{-6}$。六枚皆已判定门的严格符号。[六编号与全顶带][six] · [Arb 复算][replay]

| 角支 | 正高度编号 $n$ | $z_2$ 坐标中心 | $z_3$ 坐标中心 | $z_5$ 坐标中心 | 门结果 |
| --- | ---: | --- | --- | --- | --- |
| 低 | 11261467729 | $(-0.938894,-0.344207)$ | $(0.878985,0.476849)$ | $(-0.498577,0.866845)$ | 未通过 |
| 低 | 17407131733 | $(0.910650,-0.413180)$ | $(0.561934,-0.827182)$ | $(0.384204,-0.923248)$ | 通过 |
| 中 | 8533062591 | $(0.965570,-0.260142)$ | $(0.446393,0.894837)$ | $(-0.561406,0.827541)$ | 通过 |
| 中 | 9246927185 | $(-0.110159,-0.993914)$ | $(0.839847,-0.542824)$ | $(-0.875807,0.482662)$ | 未通过 |
| 外 | 1665780304 | $(-0.543831,-0.839195)$ | $(-0.806458,-0.591291)$ | $(-0.882365,0.470565)$ | 未通过 |
| 外 | 2852211511 | $(-0.720785,0.693158)$ | $(0.628019,0.778198)$ | $(-0.900147,0.435586)$ | 未通过 |

低、中支用原精确二进有理窄盒。外支用原外盒核对计数，用原窄差钟盒反解高度并向外取到精确二进端点。六枚都重算原外端点的全临界带计重计数 $(n-1,n)$，并核验相位高度盒包含于计数盒、两端 Hardy $Z$ 严格异号。计数增量与异号一起给出对应编号的唯一简单零点。再把整个高度盒传播到 $\cos(\gamma_n\log p)$ 和 $\sin(\gamma_n\log p)$。有限标签因此有自己的区间证书。六枚中两枚过门，这组预选样本的比例与全列 Haar 频率是两个不同的量。[低、中支精确端点][six] · [外支精确端点与窄差钟][outer]

在本目录或复算包解压根目录，用 Python 3.12.13、python-flint 0.9.0 和单线程 192 位 Arb 执行。脚本固定输入源码摘要，并检查每个显示坐标的严格区间。第二条命令复算旧能隙常数。

~~~sh
python3 -B ch39-two-clocks-prime-phases.py
python3 -B ch39-two-fixed-mass-absolute-vacuum-gap.py
~~~

联合 Haar 是调用冻结 RH 的书面推导。原物理模型只用算术相位给背景加标签，$B(u,z)$ 的形状及它的共同零角减除须由物理输入给出。即使允许这个基线随任意有限组素数相位变化，固定流与固定角势下的达标样本仍有上述严格能隙。完整统一问题仍需共同作用选取联络和角、给出半径稳定机制、标量真空与相互作用阈值，并在同一尺度使两项独立规范差严格为零。[全圆径向证书][radial] · [统一问题][roadmap]

[replay]: ch39-two-clocks-prime-phases.py
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[two-clock]: https://github.com/the-omega-institute/trureturing-experiments/blob/54f3906dae3b5b91682c765e925c888fa573b88f/experiments/ch39-omega-research/replay/ch39-extended-stable-compact-density-with-two-physical-zeros.md
[arcs]: https://github.com/the-omega-institute/trureturing-experiments/blob/6ac4813cec63e400aa874f34e0de6048975e8002/experiments/ch39-omega-research/replay/ch39-six-magnetic-box-frequency.md#闭盒与频率的算术条件
[gs]: https://mathworld.wolfram.com/GelfondsTheorem.html
[landau]: https://doi.org/10.1007/BF01456808
[ford]: https://arxiv.org/pdf/math/0405459v2
[six]: https://github.com/the-omega-institute/trureturing-experiments/blob/6ac4813cec63e400aa874f34e0de6048975e8002/experiments/ch39-omega-research/replay/ch39-three-scale-reflected-zero-pairs.md
[outer]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[gap]: https://github.com/the-omega-institute/trureturing-experiments/blob/8347fe7548e0d70d70af8c174a113860206d475c/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-absolute-vacuum-gap.md
[scale]: https://github.com/the-omega-institute/trureturing-experiments/blob/c837646511f50ffa8ce4a56e71502d0f372b0c4a/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-all-scale-low-angle.md
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[residual]: https://github.com/the-omega-institute/trureturing-experiments/blob/ff37c276518baf473721434c9b15efa2303062a7/experiments/ch39-omega-research/replay/ch39-kk-scalar-prime-power-residual.md
[roadmap]: https://github.com/the-omega-institute/trureturing-books/blob/b53823eda621cb67caaa82154565975a3e070a60/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md
