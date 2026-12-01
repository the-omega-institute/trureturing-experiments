# 有界 Gram 尺度修正与实际零点高度的均方误差

令 $\gamma_n$ 为按重数排列的全部正黎曼零点纵坐标。沿黎曼–西格尔函数的上升支取 $M(t)=1+\vartheta(t)/\pi$ 与 $M(g_n)=n-\tfrac12$，固定这一编号而不作重排。以自然对数计，
$$
\frac{1}{N}\sum_{n\le N}(\gamma_n-g_n)^2
\sim \frac{2\log\log N}{(\log N)^2}.
$$
任意逐点限制在固定常数个当地 Gram 间隔内的修正 $H_n$ 具有同一首项。对原双钟的高能闭窗，$H_n$ 和 $g_n$ 的有根判定在前 $N$ 项中的分歧比例为 $O_{E,C}(1/\log N)$，其中 $C$ 是位移上限的固定倍数。高度均方和窗口结论均允许多重零点，并使用无条件的零点计数。

## 连续均方的系数

采用 $S(t)=\pi^{-1}\arg\zeta(1/2+it)$，沿 $2\to2+it\to 1/2+it$ 延续辐角，起始辐角取零。对某个固定 $0<\xi\le1/88$，令 $Y=X^{3\xi}$ 和 $P_X(t)=\sum_{p\le Y}\sin(t\log p)/\sqrt p$，其中 $p$ 遍历素数。Simonič、Trudgian 与 Turnage-Butterbaugh 的引理 1 无条件提供定理 5 的零点密度假设。取其式 (16) 中 $k=1$，得到
$$
\int_X^{2X}|S(t)+P_X(t)/\pi|^2\,dt=O_\xi(X).
$$
这项近似可追溯至 Selberg, *Contributions to the theory of the Riemann zeta-function*, Arch. Math. Naturvid. 48 (1946), 89–155，式 (5.3)。这里直接用现代文献中核准的同一归一化及均方残差。[定理 5、式 (16) 与引理 1](https://arxiv.org/pdf/2010.10675) · [期刊版本](https://doi.org/10.1090/tran/8571)

展开 $P_X^2$，对角线的 $\sin^2(t\log p)$ 积分为 $X/2+O(1)$。异素数的差频满足 $|\log(p/q)|\ge 1/Y$，和频至少为 $\log 4$。所以非对角积分的绝对总量为 $O(Y(\sum_{p\le Y}p^{-1/2})^2)=O(Y^2)$。素数倒数和为 $\log\log Y+O(1)=\log\log X+O_\xi(1)$，且 $Y^2=o(X)$，得到
$$
\int_X^{2X}P_X(t)^2\,dt=\tfrac X2\log\log X+O_\xi(X).
$$
Cauchy–Schwarz 将残差引起的均方差控制在 $O_\xi(X\sqrt{\log\log X})$。在 $[T/2,T],[T/4,T/2],\ldots$ 相加，低于固定起算高度的积分有限。对 $F(x)=x\log\log x$，有 $F(2X)-F(X)=X\log\log X+O(X/\log X)$，故分段主项望远镜求和给出
$$
\int_2^T S(t)^2\,dt\sim \frac{T\log\log T}{2\pi^2}.
$$
素数倒数和采用 Mertens 公式。[Mertens 的素数求和公式](https://doi.org/10.1515/crll.1874.78.46)

## 交叉编号、截尾与高度换算

记 $A(t)=\#\{n:\gamma_n\le t\}$、$B(t)=\#\{n:g_n\le t\}$，用 $A_N=\min(A,N)$、$B_N=\min(B,N)$ 截尾。令 $I_N(t)$ 为严格大于两计数较小值且不超过较大值的编号集，令 $T=\max(\gamma_N,g_N)$。在 $\gamma_n$ 与 $g_n$ 之间对 $2|t-g_n|$ 积分给 $(\gamma_n-g_n)^2$，所以
$$
\sum_{n\le N}(\gamma_n-g_n)^2=2\int_0^T\sum_{n\in I_N(t)}|t-g_n|\,dt.
$$
同一高度处的多个实际零点各占一个编号。即使第 $N$ 项截在一次多重跳跃内，截尾计数仍逐编号选出跨过 $t$ 的区间。积分端点的约定只影响零测集。[有序匹配恒等式及计数约定](ch39-actual-smooth-gauge-disagreement-rate.md)

充分大的 $t$ 上，除实际高度外有 $A=M+S$，而 $B=\lfloor M+\tfrac12\rfloor$。设 $r=M+\tfrac12-B\in[0,1)$、$d=A-B$，令 $I(t)$ 为未截尾的交叉编号。若 $d\ge0$，计数距离依次为 $1-r,\ldots,d-r$。若 $d=-m<0$，距离为 $r,\ldots,r+m-1$。两种情形合并为
$$
\begin{aligned}
\sum_{n\in I(t)}|M(t)-n+\tfrac12|
&=\frac{d^2}{2}+d(\tfrac12-r)\\
&=\frac{S(t)^2-(r-\tfrac12)^2}{2},
\end{aligned}
$$
其中 $d=S+r-\tfrac12$。因此取整修正既可写为 $O(|d|)$，也可在把 $d$ 换回 $S$ 后精确吸收为每个 $t$ 上至多 $1/8$ 的误差。

由 $S(t)=O(\log t)$ 和计数公式，与 $\gamma_n$ 相同高度的所有编号都夹在 $M(\gamma_n)+O(\log\gamma_n)$ 内。这里用 $A(\gamma_n-)$ 和 $A(\gamma_n)$ 两侧的极限。Stirling 公式给
$$
M'(t)=\frac{\log(t/2\pi)}{2\pi}+O(t^{-2}).
$$
计数与反演先给 $\gamma_n,g_n\sim2\pi n/\log n$，再由均值定理得 $|\gamma_n-g_n|=O(1)$。选常数 $K>\sup_n|\gamma_n-g_n|$，再令 $L=T/(\log T)^4$。对 $L\le t\le T-K$ 两计数均未触及截尾。对跨越该 $t$ 的每个编号，$t$ 到 $g_n$ 距离小于 $K$，故在所经区间上 $M'=\frac{\log T}{2\pi}\bigl(1+O(\log\log T/\log T)\bigr)$，一致成立。因此
$$
2\sum_{n\in I_N(t)} |t-g_n|
=\frac{2\pi}{\log T}\bigl(1+O(\log\log T/\log T)\bigr)
   \bigl[S(t)^2-(r-\tfrac12)^2\bigr].
$$

在 $[0,L]$ 有交叉的编号至少有一个端点不超过 $L$，至多 $A(L)+B(L)=O(L\log L)$ 项，每项全段的平方贡献有界。在 $[T-K,T]$，$|I_N(t)|\le |A(t)-B(t)|=O(\log T)$，各距离小于 $K$，故这段积分为 $O(\log T)$。两段均为 $o(T\log\log T/\log T)$。连续均方在这些区间中舍去的量也可直接控制。在 $[2,L]$ 至多 $O(L(\log T)^2)$，在末端至多 $O((\log T)^2)$。取整项的积分为 $O(T)$。代入连续主项得到
$$
\sum_{n\le N}(\gamma_n-g_n)^2\sim
\frac{2\pi}{\log T}\frac{T\log\log T}{2\pi^2}
=\frac{T\log\log T}{\pi\log T}.
$$
最后用 $N\sim T\log T/(2\pi)$ 与 $\log T\sim\log N$ 得到所列系数 $2$。

## 有界修正的误差与原双钟标签

令整数 Gram 点 $G_j$ 在上升支上满足 $\vartheta(G_j)=j\pi$，取 $d_n=G_{n-1}-G_{n-2}$，于是 $g_n$ 夹在这两个端点之间。Stirling 公式与均值定理给 $d_n\sim 2\pi/\log n$。若 $|H_n-g_n|\le C d_n$，对 $\sqrt N\le n\le N$ 有 $|H_n-g_n|=O(C/\log N)$，其余 $O(\sqrt N)$ 项用一致有界的间距。写 $\|a\|_{2,N}=(N^{-1}\sum_{n\le N}|a_n|^2)^{1/2}$，反三角不等式给
$$
\left|\|\gamma-H\|_{2,N}-\|\gamma-g\|_{2,N}\right|
\le \|H-g\|_{2,N}=O_C(1/\log N).
$$
而 $\|\gamma-g\|_{2,N}\sim \sqrt{2\log\log N}/\log N$，所以平方后的领先系数对任意这样的 $H_n$ 都是 $2$。这同样适用于依赖真实高度或彼此无序的修正。

固定第 35 枚实际参考塔及两个原钟频率 $\omega=(\theta_{724}-\theta_{244},\theta_{804}-\theta_{244})$，其中 $\theta_d=\arccos(1-d/1734)$。设 $x_n=\omega g_n/(2\pi)\bmod\mathbb Z^2$。在 $-0.45\le w\le-0.40$、$10^{15}\le\mu/{\rm GeV}\le10^{16}$ 的闭窗内，把三支逆耦合有共同交点的相位记作 $E$。从 $g_n$ 走到 $H_n$ 时，若端点分类不同，沿程必触及 $\partial E$。对 $n\ge\sqrt N$，双钟路径总位移至多 $O(C/\log N)$，所以这些分歧的平滑相位均落在半径 $\eta=K_C/\log N$ 的边界邻域。选固定 $K_C$ 同时满足这一位移和 Fejér 估计的最低尺度。[高能窗边界与 Fejér 方盒覆盖](ch39-actual-smooth-gauge-disagreement-rate.md) · [双钟低频一致估计](ch39-joint-phase-disagreement-rate.md)

边界邻域可盖以 $O_E(1/\eta)$ 个边长 $O(\eta)$ 的方盒，每盒的取样比例至多 $O(\eta^2+\epsilon_N)$，其中 $\epsilon_N=N^{-1/2}+N^{-3/4}\log N$。故 $H_n$ 与 $g_n$ 的分歧比例至多
$$
N^{-1/2}+O_E(\eta+\epsilon_N/\eta)=O_{E,C}(1/\log N).
$$
这个常数在固定的位移上限 $C$ 内对所有修正同时成立。由逐项标签三角不等式，$\gamma$ 对 $H$ 的分歧比例与 $\gamma$ 对 $g$ 的分歧比例之差的绝对值，也至多为 $O_{E,C}(1/\log N)$。

## 截至第 72152 枚的有限复算

用旧目录的 $2^{-80}$ 最近定点码和已认证的平滑中点。按同编号比较，末项满足 $\gamma_{72152}<56000<g_{72152}$。程序核对两列的 SHA-256，检查整个定点目录的截尾积分等于逐项平方和，再用包含三重高度和四种截尾的整数例子检查计数。每个真高度与其定点码最多相差半码，程序将两列相减的一整码半宽传入均方误差的区间。有限例子选 $H_n=g_{\max(1,n-1)}$。$g_n-g_{n-1}\sim d_n$，故此固定单步位移符合 Gram 尺度条件。它的标签直接从封存的 $g$ 位图移位取得。[实际高度输入与认证](ch39-prime-two-integer-input.py) · [两套封存的规范窗标签和平滑定点摘要](ch39-catalog-smooth-gauge-comparison-results.md)

| $N=72152$，按编号比较 | 数值 |
| --- | ---: |
| $N^{-1}\sum(\gamma_n-g_n)^2$ | $0.05705775295617086$ |
| 平滑高度误差的均方根 | $0.2388676473618202$ |
| 渐近首项 $2\log\log N/(\log N)^2$ | $0.03859261821394578$ |
| 实际均方误差除以渐近首项 | $1.478462866651337$ |
| $N^{-1}\sum(\gamma_n-H_n)^2$ | $0.6731330689008365$ |
| 单步修正的均方误差除以渐近首项 | $17.44201611741372$ |
| $H$ 与 $g$ 的窗口分歧 | $1106/72152$ |
| $\gamma$ 与 $g$ 的窗口分歧 | $478/72152$ |
| $\gamma$ 与 $H$ 的窗口分歧 | $1044/72152$ |

单步修正与原平滑判定各有 560 个有根标签，首次分歧在第 36 枚。表中的比是固定样本对首项的数值对照。渐近推导未提供适用于 $N=72152$ 的有效误差界，也未给出 Fejér 估计在该样本上的数值常数。全部输入限于既有目录的前 72152 个编号。

在本目录用安装了 python-flint 的 Python 重放。[有限复算脚本](ch39-gram-scale-height-variance.py)

~~~sh
python3 -B ch39-gram-scale-height-variance.py
~~~
