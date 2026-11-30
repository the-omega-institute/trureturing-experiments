# 真实零点与平滑中点的规范窗分歧率

令 $\gamma_n$ 为按重数递增排列的全部正黎曼零点纵坐标，$g_n$ 为同编号的平滑计数中点。固定十九站壳和第 35 枚实际零点的参考塔，分别将目标塔高度取为 $\gamma_n$、$g_n$。记 $D_E(N)$ 为前 $N$ 个编号中原高能闭窗的有根标签出现分歧的比例。对每个固定偶数 $p\ge2$，有
$$
D_E(N)\ll_{E,p}
\left(\frac{\sqrt{\log\log N}}{\log N}\right)^{p/(p+1)} .
$$
二阶矩即给出 $O_E((\log\log N)^{1/3}/(\log N)^{2/3})$。任给 $\varepsilon>0$，选择足够大的固定偶数 $p$ 可得 $D_E(N)=O_{E,\varepsilon}((\log N)^{-1+\varepsilon})$。常数依赖固定壳钟与事件，尚未标定可用于有限样本的起算编号。这是对全部非平凡零点**纵坐标**的无条件估计。

设 $\theta_d=\arccos(1-d/1734)$，$\omega=(\theta_{724}-\theta_{244},\theta_{804}-\theta_{244})$。本文用原两钟角 $\omega t\bmod 2\pi$。事件 $E$ 要求在 $-0.45\le w\le-0.40$、$10^{15}\le\mu/{\rm GeV}\le10^{16}$ 的闭窗内三支逆耦合有共同交点，即对窗参数作存在量化。已有全域解析正流和有限阈值排序的论证给出该事件在紧相位环面内全局次解析。因此边界由有限多个点和有限条可求长弧覆盖，半径 $\eta$ 的边界邻域可用 $O_E(1/\eta)$ 个边长 $O(\eta)$ 的方盒覆盖。相同的几何条件也已对“唯一根且 $J>0.49196$”的联合事件证明，以下估计同样适用。此前联合事件借 RH 上逐点位移界得到的分歧率为 $O_E(1/\log\log N)$。[全域可定义性与规范流正性](ch39-global-gauge-yukawa-natural-density.md) · [已有的弧长覆盖与平滑钟低频估计](ch39-joint-phase-disagreement-rate.md)

## 零点计数、平滑中点与有序匹配

记 $A(t)=\#\{n:\gamma_n\le t\}$，$B(t)=\#\{n:g_n\le t\}$。令 $\vartheta$ 为黎曼–西格尔函数，$M(t)=1+\vartheta(t)/\pi$，在上升支用 $M(g_n)=n-\tfrac12$。于是充分大的 $t$ 上有 $B(t)=\lfloor M(t)+1/2\rfloor$。Riemann–von Mangoldt 公式在零点纵坐标之外给 $A(t)=M(t)+S(t)$，$S(t)=\pi^{-1}\arg\zeta(1/2+it)$ 采用标准连续路径约定。$A$ 在跳点用右连续值，有限区间上这至多改变零测集。Stirling 公式给 $M'(t)=\frac{1}{2\pi}\log(t/2\pi)+O(t^{-2})$，计数公式及无条件 $S(t)=O(\log t)$ 给 $\gamma_n,g_n\sim 2\pi n/\log n$，以及 $|\gamma_n-g_n|=O(1)$。后一结论在多重零点取计数的左右极限，将该高度的每个编号夹在同一个 $M(\gamma_n)+O(\log\gamma_n)$ 区间。[平滑中点约定与有限带目录](ch39-catalog-smooth-gauge-comparison-results.md)

对前 $N$ 项分别截断两个计数为 $A_N=\min(N,A),B_N=\min(N,B)$。在几乎每个 $t$，其间的编号 $\min(A_N,B_N)<n\le\max(A_N,B_N)$ 恰是 $\gamma_n$ 与 $g_n$ 分处 $t$ 两侧的编号，记为 $I_N(t)$。有精确恒等式
$$
\sum_{n\le N}|\gamma_n-g_n|^p
=p\int_0^{T_N}\ \sum_{n\in I_N(t)}|t-g_n|^{p-1}\,dt,\qquad
T_N=\max(\gamma_N,g_N).
$$
每一项只在自己的两个端点之间积分即得证明。取 $p=1$ 时右边是两个截断计数间的绝对面积。截断处理了两列末项可能处于不同高度，以及最后一个实际零点具有重数的情形。

舍去 $n<\sqrt N$ 的 $O(\sqrt N)$ 个有界位移项。对其余编号和跨过的任一 $t$，两个端点都在高度 $\gg\sqrt N/\log N$ 以上且至多为 $T_N$，故 $M'$ 在 $t$ 至 $g_n$ 之间 $\gg\log N$。在交叉位置，$n$ 处于未截断的 $A(t),B(t)$ 之间，故 $|M(t)-(n-\tfrac12)|\le |S(t)|+2$，同时 $|I_N(t)|\le|A(t)-B(t)|\le|S(t)|+1$。将
$|t-g_n|\ll (1+|S(t)|)/\log N$ 代入恒等式，即得
$$
\sum_{n\le N}|\gamma_n-g_n|^p
\ll_p \sqrt N+
(\log N)^{1-p}\int_{2}^{T_N}(1+|S(t)|)^p\,dt .
$$
初始固定高度区间可并入常数。这一比较只用计重的有序计数，允许多条零点共享纵坐标。

## 所需的无条件固定偶阶矩

对固定 $p=2k$，Selberg 型无条件矩估计给
$$
\int_2^T |S(t)|^{2k}\,dt\ll_k T(\log\log T)^k.
$$
一种可核对假设的来源是 Simonič、Trudgian 与 Turnage-Butterbaugh 的引理 1 和定理 5，式 (16)。引理 1 给出定理所需的无条件零点密度估计。固定 $0<\xi\le1/88$ 与 $k$，在 $[T,2T]$ 上得到 $S(t)+\pi^{-1}\sum_{\ell\le T^{3\xi/k}}\sin(t\log\ell)/\sqrt\ell$ 的 $2k$ 阶绝对矩为 $O_k(T)$，其中 $\ell$ 遍历素数。[原文定理 5 与引理 1](https://arxiv.org/pdf/2010.10675) · [期刊版本](https://doi.org/10.1090/tran/8571)

为从该式直接得到所列的 $S(t)$ 矩，把复素数和的 $k$ 次幂写成长度 $Y\le T^{3\xi}$ 的 Dirichlet 多项式 $\sum_{j\le Y}a_j j^{it}$。由素因子分解唯一性，每个有序 $k$ 元组乘积至多来自 $k!$ 个排列，故 $\sum_j|a_j|^2\le k!(\sum_{\ell\le T^{3\xi/k}}\ell^{-1})^k\ll_k(\log\log T)^k$。积分平方时，对角项为 $T\sum|a_j|^2$。异指标满足 $|\log(j/l)|\gg1/Y$，故非对角项绝对总量 $\ll Y(\sum|a_j|)^2\le Y^2\sum|a_j|^2$，而 $Y^2\le T^{6\xi}<T$。虚部由复和的模控制。合并定理 5，再把区间按二倍分段相加，就得所需矩。这里始终先固定 $k$。

由于 $T_N\asymp N/\log N$，写 $v_N=\sqrt{\log\log N}/\log N$，便有
$$
\frac1N\sum_{n\le N}|\gamma_n-g_n|^p\ll_p v_N^p .
$$
这同时给出平均位移 $O(v_N)$，以及超过高度阈值 $\eta$ 的比例 $O_p((v_N/\eta)^p)$。

## 平滑相位在缩小边界邻域中的占比

将相位除以 $2\pi$，写 $x_n=\omega g_n/(2\pi)\bmod\mathbb Z^2$。此前对固定壳钟的谐波逐项估计，在 $0<\|h\|_\infty\le H=\lfloor\log N/1024\rfloor$ 上给出
$$
\left|\frac1N\sum_{n\le N}e^{2\pi i h\cdot x_n}\right|
 \ll N^{-1/2}+N^{-3/4}\log N=:\epsilon_N .
$$
这里常数对整个频带一致。该估计只用固定弧转子的代数范数隔离界、$g_n$ 的单调间距和分部求和。原证明由此得到 $O(1/\log N)$ 的矩形星差异度。对缩小方盒可保留上述逐谐波信息，使方盒数增加时的误差仍足够小。[平滑中点谐波的频带、常数与推导](ch39-joint-phase-disagreement-rate.md)

一维取归一化 Fejér 核
$$
K_m(x)=m^{-2}\left|\sum_{j=0}^{m-1}e^{2\pi i jx}\right|^2 .
$$
它的 Fourier 系数为 $(m-|j|)/m^2$，$|j|<m$，非负、总和一，常数项为 $1/m$。当 $\|x\|_{\mathbb T}\le1/(2m)$，由正弦比得 $K_m(x)\ge4/\pi^2$。以任意 $z$ 为盒心，乘积 $K_m(x_1-z_1)K_m(x_2-z_2)$ 的 Fourier 系数绝对值之和仍为一，常数项为 $m^{-2}$。所以在 $m-1\le H$ 时，轴平行、边长 $1/m$ 的任一闭方盒，其平滑取样占比至多为 $O(m^{-2}+\epsilon_N)$。平移相位或跨越零角都不影响这个上界。

给定充分小的 $\eta\ge C_0/\log N$，按固定比例取整数 $m\asymp1/\eta$，令这些方盒容下上述边界覆盖且 $m-1\le H$。总共 $O_E(1/\eta)$ 个盒，故
$$
\frac1N\#\{n\le N:\operatorname{dist}_\infty(x_n,\partial E)\le\eta\}
\ll_E \eta+\epsilon_N/\eta\ll_E\eta .
$$
这里 $E$ 已随环面的坐标归一化。若只用原有矩形差异度，边界管上界为 $O_E(\eta+1/(\eta\log N))$。与上节二阶位移矩合并，取 $\eta=(\log N)^{-1/2}$ 已得分歧率 $O_E((\log N)^{-1/2})$。

将高度从 $g_n$ 连续移至 $\gamma_n$。若两端分处 $E$ 内外，沿程必触及边界，包括端点自身恰在边界的情况。双角以常速度 $\omega/(2\pi)$ 运动，因此除非平滑相位落在 $O(\eta)$ 边界邻域，两个分类只能在 $|\gamma_n-g_n|>\eta$ 时不同。于是
$$
D_E(N)\ll_{E,p}\eta+(v_N/\eta)^p .
$$
取 $\eta=v_N^{p/(p+1)}$，对固定 $p$ 它最终大于 $C_0/\log N$，给出文首结论。取 $p$ 使 $1/(p+1)<\varepsilon$，还可将残余的 $\log\log N$ 因子吸收到 $(\log N)^\varepsilon$ 的余量中。此证明没有要求位移与规范标签统计独立。

## 有限目录与 RH 的位置

同编号比较的 72152 枚真实零点中，322 枚在真实与平滑目标塔上都开启规范窗，240 枚仅在真实侧开启，238 枚仅在平滑侧开启，71352 枚两侧均无根。实际的分歧比例为 $478/72152=239/36076$，首次分歧在第 236 枚。末项有 $\gamma_{72152}<56000<g_{72152}$，仍按同一编号比较。渐近估计没有为这个有限比例提供数值上界。复算入口由两张既有清单重建位图，另以含重复高度与不同截尾的有理数据核对有序积分恒等式。[有限目录与完整闭窗求解](ch39-catalog-smooth-gauge-comparison-results.md) · [有限支持复算](ch39-actual-smooth-gauge-disagreement-rate.py)

原取样中 $\gamma_n$ 记录所有非平凡零点的正纵坐标，重数进入计数 $A$。这些零点全部位于临界线的整体解释可使用书库的 RH 冻结声明。以上速率只调用无条件的计数公式、$S(t)$ 矩和确定的平滑钟谐波界。单独选取某个未知临界线子序列并重新编号会改变匹配。固定高度带的有限临界线认证及封存的规范窗分类提供了前述 478 行分歧的依据。[RH 冻结声明与取样约定](ch39-global-gauge-yukawa-natural-density.md) · [有限高度带的计数认证](素数二单窗整壳判定只需有限临界线认证.md)

~~~sh
python3 -ISB ch39-actual-smooth-gauge-disagreement-rate.py
~~~
