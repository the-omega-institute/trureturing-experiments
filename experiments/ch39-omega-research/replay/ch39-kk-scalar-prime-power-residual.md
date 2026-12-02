# 七行 KK 标量全塔的同编号素数幂残差

固定原五步内度量、$M=2\times10^{16}\,\mathrm{GeV}$，以及原两档质量的七行普通周期复标量。取完整四维一圈行列式的平坦真空能密度 $V$ 或最小耦合曲率系数 $H$，后者按有效作用密度中的 $-HR/(16\pi)$ 定义。令 $P(d)=V(d)-V(0)$ 或 $H(d)-H(0)$，角 $d$ 以周计。写 $\alpha=\theta_{804}-\theta_{724}>0$，其中 $\theta_a=\arccos(1-a/1734)$，并取原差钟速度 $v=\alpha/(2\pi)$。对每个固定整数 $m\ge2$，令 $f(t)=m^{it}P(-vt)$。记 $\gamma_n$ 为按高度和解析重数排的全部正非平凡 ζ 零点纵坐标，$N(T)=\#\{n:\gamma_n\le T\}$，$g_n$ 为同编号光滑中点，即 $1+\vartheta(g_n)/\pi=n-\tfrac12$ 的上升支解。记 $\overline P=\int_0^1 P(d)\,dd$。由冻结经典 RH 提供临界线位置，得

$$
\lim_{T\to\infty}\frac1T\sum_{n\le N(T)}[f(\gamma_n)-f(g_n)]
=
\lim_{T\to\infty}\frac1T\sum_{n\le N(T)}(\gamma_n-g_n)f'(g_n)
=-\frac{\Lambda(m)}{2\pi\sqrt m}\,\overline P .
$$

这里 $\Lambda(p^j)=\log p$，其余整数的权为零。两个和都使用前 $N(T)$ 个编号，保留端点重数。全塔均值严格满足 $\overline{P_V}>0$、$\overline{P_H}<0$，所以在固定素数幂通道，真空能偏差的极限为负，曲率系数偏差的极限为正。以下是书面推导和均值区间复算。[原有限多项式][finite] · [原七行模型及两枚有限零点][ewald] · [《OMEGA MATH》][omega] · [冻结 RH 声明][rh]

## 全塔的正则性与 Haar 均值

每行取整数荷 $q_r=6Y_r$、复分量数 $b_r=N_r\dim r_2\dim r_3$、平方质量比 $s_r=(m_r/M)^2$。按源场表，$(q_r,b_r,m_r/\mathrm{GeV})$ 依次为 $(1,60,10^9),(-4,27,10^9),(2,27,10^9),(-3,30,10^9),(6,9,10^9),(1,12,0),(-4,3,0)$。令 $e=(0,0,1,-1)$、$Q(n)=|n|^2+(\sum n_i)^2$，写 $K_d(z)=\sum_r b_r e^{-s_rz}\sum_{n\in\mathbb Z^4}e^{-zQ(n+q_rde)}$。相对读数是

$$
P_V=-\frac{M^4}{16\pi^2}\int_0^\infty z^{-3}(K_d-K_0)\,dz,\qquad
P_H=\frac{M^2}{6\pi}\int_0^\infty z^{-2}(K_d-K_0)\,dz .
$$

在 $z=\pi$ 分割后，低段的 Poisson 绕行逐行消去 $w=0$，其余项有 $e^{-\pi^2Q^*(w)/z}$，$Q^*(w)=|w|^2-(\sum w_i)^2/5$。任意固定阶的角导数只增加绕行分量的幂，短时段这些级数及积分仍一致收敛。高段中，若 $s_r>0$ 则全谱有正下界。若 $s_r=0$，仅在 $q_r d\in\mathbb Z$ 的有限个角有一个平方质量为零的直格层。局部角坐标 $h=d-d_0$ 下，该层的 $X=s_r+Q(n+q_rde)$ 恰为 $2q_r^2h^2$。除去这一层后，在固定小邻域其余层一致有隙，且大格点的 $X\gg |n|^2$。高段的其余项可任意阶求导。相减的零角项是常数，$X=0$ 时高段积分本身有限。[原 Ewald 分割与归一化][ewald]

写 $I_p(X)=\int_\pi^\infty z^{-p}e^{-zX}\,dz$。由 $I_1=E_1(\pi X)=-\log X+\text{解析项}$ 及 $I_p=(\pi^{1-p}e^{-\pi X}-XI_{p-1})/(p-1)$，$I_2$ 的奇性恰是 $X\log X$，$I_3$ 的奇性是 $-\tfrac12 X^2\log X$。故 $P_V$ 二阶导数连续有界，$P_H$ 连续可微且其弱二阶导数在每个奇点至多为 $O(1+|\log|h||)$。两个读数都属 $H^2(\mathbb R/\mathbb Z)$。曲率导数的模连续性为 $O(\delta\log(e/\delta))$，因为任意长度 $\delta$ 的区间内，积分每个对数奇性至多为 $O(\delta\log(e/\delta))$。这些性质在所有折返处按周期延拓。

均值可以直接由全固有时绕行计算。令 $\ell=w_3-w_4$、$L_w=\pi^2Q^*(w)$，$B_j(s,L)=\int_0^\infty z^{-j-1}e^{-sz-L/z}\,dz$。则

$$
\frac{\overline{P_V}}{M^4}=\frac1{16\sqrt5}\sum_r b_r\sum_{\ell\ne0}B_4(s_r,L_w),\qquad
\frac{\overline{P_H}}{M^2}=-\frac{\pi}{6\sqrt5}\sum_r b_r\sum_{\ell\ne0}B_3(s_r,L_w).
$$

每个非恒定余弦的 Haar 平均为零，$1-\cos(2\pi q_r\ell d)$ 的平均为一。对偶格直径 $j$ 的壳有 $20j^3+10j$ 项，$Q^*(w)\ge j^2/2$，且 $0<B_a(s,L)\le(a-1)!L^{-a}$，故全和绝对收敛。两均值的符号已由 $w=(0,0,1,0)$ 的严格贡献决定。[全圆格证书][radial]

## 增长频带与同编号极限

设 $c_k=\int_0^1P(d)e^{-2\pi ikd}\,dd$，取 $\lambda_k=\log m-k\alpha$。由 $H^2$ 和 Cauchy–Schwarz，

$$
\sum_{|k|>K}|c_k| \le
\left(\sum_k k^4|c_k|^2\right)^{1/2}
\left(\sum_{|k|>K}k^{-4}\right)^{1/2}=O(K^{-3/2}).
$$

这既给出一致收敛的 Fourier 展开，也给出把 $|k|>K$ 丢出两个和的总归一误差 $O(\log T\,K^{-3/2})$。以下取 $K=\lfloor\kappa\log T\rfloor$，$\kappa=1/(32\alpha)$。对充分大 $T$，频带内 $|\lambda_k|\le(\log T)/16$。

所有 $\lambda_k$ 非零。对 $k\ne0$，若 $\lambda_k=0$ 或 $\lambda_k=\pm\log(p^j)$，则 $r=e^{\lambda_k}/m$ 为正有理数。$r=1$ 会迫使 $k\alpha=0$。若 $r\ne1$，Gelfond–Schneider 给 $r^i$ 超越，但 $r^i=e^{-ik\alpha}=(e^{i\theta_{724}}/e^{i\theta_{804}})^k$ 是代数数。故只有 $k=0$ 可共振。又因为 $\lambda_k$ 是公差非零的离散序列，$a_m=\min_k|\lambda_k|>0$，且 $|\lambda_k|$ 随 $|k|$ 线性增长。这里固定了 $m$，无需估计增长频带距各素数幂有多近。[原弧代数证书][algebra]

令 $A(\lambda,T)=\sum_{\gamma_n\le T}e^{i\lambda\gamma_n}$。对固定 $\lambda\ne0$，Landau 公式在 RH 下给 $A(\lambda,T)/T\to-\Lambda(e^{|\lambda|})/(2\pi e^{|\lambda|/2})$，其中实变量 $\Lambda$ 只在整数素数幂取非零值。对增长带，用 Gonek 定理 1。令 $x=e^{|\lambda|}$，近幂误差为 $O(\log x\min(T,x/\langle x\rangle))$，$\langle x\rangle$ 到最近且异于 $x$ 的素数幂。除以 $T\sqrt x$ 后，主项与近幂误差共由 $O(|\lambda|e^{-|\lambda|/2})$ 控制。其余两项为

$$
O\!\left(\frac{\sqrt x\,\log(2xT)\log\log(3x)}{T}
 +\frac{\log(2T)}{T\sqrt x\,|\lambda|}\right)=o(1)
$$

且一致于全带，因为 $x\le T^{1/16}$、$|\lambda|\ge a_m$。负频率取共轭。于是保留带内先取固定 $k$ 的极限，再由 $|c_k|$ 的可和性及一致上界控制剩余项。唯一留下的系数是 $c_0=\overline P$。[Gonek 定理 1][gonek] · [Milinovich 引理 4.1][milinovich] · [原递减近幂权的应用][frequency]

对光滑和，先舍去 $g_n<\sqrt T$ 的 $O(\sqrt T\log T)$ 项。$g_{N(T)+1}\le T+O(1)$，由计数误差 $O(\log T)$ 和 $\vartheta'(t)/\pi\asymp\log t$ 得出。Stirling 公式给 $\vartheta'(t)/\pi=(2\pi)^{-1}\log(t/(2\pi))+O(t^{-2})$ 且最终严格递增，所以在剩余区段相邻间距单调递减，且一致介于 $(2\pi+o(1))/\log T$ 和 $(4\pi+o(1))/\log T$ 所给的下、上界。令 $\eta_n=|\lambda|(g_{n+1}-g_n)$，增长带内有 $0<\eta_n<\pi$。对正频用 $z_n=e^{i|\lambda|g_n}$，将 $z_n=(z_{n+1}-z_n)/(e^{i\eta_n}-1)$ 分部求和。倒数的实部恒定，虚部 $-\tfrac12\cot(\eta_n/2)$ 单调，端点和总变差为 $O(\log T/|\lambda|)$。于是全段光滑和在该带内统一为 $O(\sqrt T\log T+\log T/a_m)=o(T)$。结合上面的 Fourier 尾，光滑全和除以 $T$ 趋零。[原固定频率的光滑中点估计][finite]

## 一阶位移与有限复算

写 $\Delta_n=\gamma_n-g_n$。同编号有序匹配和 Selberg 的 $S(t)$ 均方给 $\Delta_n=O(1)$ 及 $Q_T=\sum_{n\le N(T)}\Delta_n^2=O(T\log\log T/\log T)$。对 $P_V$，$f''$ 有界，一阶总余项为 $O(Q_T)$。对 $P_H$，周期曲率读数的导数模连续性传给 $f'$。选固定 $B\ge1$ 使 $|\Delta_n|^2\le B$，逐项积分余项可界为 $C|\Delta_n|^2\log(eB/|\Delta_n|^2)$，在零位移取零。由 $x\log(eB/x)$ 在 $[0,B]$ 凹且递增，Jensen 给总余项 $O(Q_T\log(eBN(T)/Q_T))=O(T(\log\log T)^2/\log T)$，其中用到了 $N(T)\asymp T\log T$ 与 $Q_T$ 的上界。两种余项除以 $T$ 都趋零。[有序匹配与高度矩][finite] · [Selberg 型矩界，Simonič–Trudgian–Turnage-Butterbaugh 定理 5][moments]

独立程序枚举直径至多 24 的五元组，以 Arb 算重档 $B_j=2(s/L)^{j/2}K_j(2\sqrt{sL})$ 和零质量档的精确函数式，再按上述壳数积分上界覆盖全部剩余绕行。取预定载频 $m=2$ 给以下严格区间。表中量均按 $M^4$ 或 $M^2$ 归一，依序使用对应物理量的单位。$m=4$ 给同一素数权 $\log 2$，$m=6$ 的极限严格等于零。[独立复算程序][replay]

| 读数 | Haar 均值 | $m=2$ 的归一极限 |
| --- | --- | --- |
| $P_V/M^4$ | $(0.05376636,0.05376709)$ | $(-0.004194181,-0.004194124)$ |
| $P_H/M^2$ | $(-2.011172,-1.999800)$ | $(0.15599733,0.15688438)$ |

使用 Python 3.12.13、python-flint 0.9.0、单线程 160 位 Arb。从公开实验的 replay 目录可直接执行。普通与优化模式的标准输出一致。

~~~sh
python3 -B ch39-kk-scalar-prime-power-residual.py
~~~

Landau 1911 年的固定频公式已给素数幂原子。Ford–Zaharescu 的定理 1 给单圆探针的 $T$ 级偏差，要求绝对连续且导数的 $L^1$ 平移模为 $o(1/\log(1/\delta))$。同文推论 5 在 RH 下将其推广到所有绝对连续的单圆探针。此处的探针带独立载频，在由 $\log m$ 和 $\alpha$ 生成的两个角上取样。上述带限证明把通用素数幂公式落实到同编号光滑减项与一阶高度位移，并确定完整 KK 行列式的均值及相反的两种符号。有限截止的偏差还含未消失的非恒定模式，限式不提供首个可检测高度。[Landau 原文][landau] · [Ford–Zaharescu 定理 1 与推论 5][ford]

冻结 RH 的用途是临界线替换。两枚实际匹配零点有各自的有限计数和 Hardy 异号证书。这里的极限与均值使用同一个固定标量背景、同一几何与共同角零点减法。联合真空选择仍须给出含原五座 Dirac 塔、味联络基线、相互作用与引力局部项的共同作用及稳定性。第 39 章原四问仍开放。[两枚有限证书与全塔差][ewald] · [原统一问题][roadmap]

[finite]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-prime-power-smooth-residual.md
[ewald]: https://github.com/the-omega-institute/trureturing-experiments/blob/16cb3767f67649a97cca525c431028bbaba2b290/experiments/ch39-omega-research/replay/ch39-two-actual-zeros-uv-finite-newton-and-vacuum-split.md
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[algebra]: ch39-six-magnetic-box-frequency.md#闭盒与频率的算术条件
[frequency]: https://github.com/the-omega-institute/trureturing-experiments/blob/f454a4630a07f7b64acc4226d0e6ccaba0e42f7c/experiments/ch39-omega-research/replay/ch39-rh-reciprocal-log-dyadic-phase-boxes-fixed-scale.md
[gonek]: https://doi.org/10.1090/conm/143/1210528
[milinovich]: https://arxiv.org/pdf/0806.0786
[landau]: https://doi.org/10.1007/BF01456808
[ford]: https://arxiv.org/pdf/math/0405459v2
[moments]: https://arxiv.org/abs/2010.10675
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[roadmap]: https://github.com/the-omega-institute/trureturing-books/blob/b53823eda621cb67caaa82154565975a3e070a60/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md
[replay]: ch39-kk-scalar-prime-power-residual.py
