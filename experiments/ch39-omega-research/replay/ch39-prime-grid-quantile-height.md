# 有限素数网格的同编号零点高度均方上界

设 $\gamma_1\le\gamma_2\le\cdots$ 是 $\zeta$ 的所有正的非平凡零点纵坐标，按重数列出。令 $\vartheta(t)=\operatorname{Im}\log\Gamma(1/4+it/2)-(t/2)\log\pi$，其中 $\log\Gamma$ 在右半平面解析，在正实轴取实值。沿 $\vartheta$ 的高处上升支取 $M(t)=1+\vartheta(t)/\pi$，以 $M(g_n)=n-\tfrac12$ 定义同编号的平滑中点。以下取 $T$ 充分大，$Q=\log T$、$Y=T^{1/1000}$，并设

$$
a=T/2,\qquad b=3T,\qquad m=\lceil (b-a)Q\rceil,\qquad
\Delta=(b-a)/m,\qquad t_j=a+j\Delta\quad(0\le j<m).
$$

令

$$
P_Y(t)=\sum_{p\le Y}\frac{\sin(t\log p)}{\sqrt p},\quad
F(t)=M(t)-P_Y(t)/\pi,\quad
F_j=\lfloor F(t_j)+\tfrac12\rfloor,\quad
\widehat\gamma_n=a+\Delta\,\#\{0\le j<m:F_j<n\}.
$$

取闭窗 $J=\{n:T\le g_n\le 2T\}$，$N_T=|J|$。下面给出无条件纸面证明

$$
\sum_{n\in J}|\widehat\gamma_n-\gamma_n|^2\ll \frac{T}{Q},
\qquad
\frac{1}{N_T}\sum_{n\in J}|\widehat\gamma_n-\gamma_n|^2
\ll\frac{1}{Q^2}.
\tag{1}
$$

因此高度均方根是 $O(1/Q)$。传统 Gram 点的方程为 $\vartheta(t)\in\pi\mathbb Z$，与所用平滑中点的半整数相位不同，两种网格在本窗的相邻间距均为 $(2\pi/Q)(1+O(1/Q))$。

## 绝对编号与固定截点的六次矩

令 $A(t)=\#\{n:\gamma_n\le t\}$。Riemann–von Mangoldt 计数公式给出 $A=M+S$，在非零点纵坐标处成立。这里 $S(t)=\pi^{-1}\arg\zeta(1/2+it)$，从 $2$ 沿 $2+it$ 到 $1/2+it$ 连续取辐角。标准公式以零点两侧平均计数时，取右极限即得到本文的 $A$。也可直接从下列论文式 (4) 的常数 $7/8$ 与 Stirling 展开得到 $A(t)=M(t)+S(t)+O(t^{-1})$，这一近似已足够用于以下所有估计。Stirling 展开给

$$
M(t)=\frac{t}{2\pi}\log\frac{t}{2\pi}-\frac{t}{2\pi}+\frac78+O(t^{-1}),
\qquad
M'(t)=\frac{\log(t/2\pi)}{2\pi}+O(t^{-2}).
$$

常数项固定了同一个从首枚正纵坐标开始的编号。后续每次比较都使用 $A$ 或它的近似值作为绝对计数。标准无条件界 $S(t)=O(\log t)$ 给出 $A(t)-M(t)=O(Q)$，在 $[T/4,4T]$ 一致成立，跳点由右极限处理。因 $M$ 在该区间上升，$J$ 恰好是闭区间 $[M(T)+1/2,M(2T)+1/2]$ 内的整数，故 $N_T=TQ/(2\pi)+O(T)$。[Simonič、Trudgian 与 Turnage-Butterbaugh，v1，引言及式 (4)](https://arxiv.org/pdf/2010.10675v1)

在该论文定理 5 式 (16) 中取 $k=3$、$\varepsilon=1/88$、固定 $x_0\ge e^{16}$。引理 1 以 $L=642.86$ 对全部 $\sigma\in[1/2,1]$ 给出所需的密度界 (15)，取 $U\ge T_0\ge e^{1408}/2$ 并满足定理所列的起算条件。于是

$$
\int_U^{2U}\left|S(t)+\frac{1}{\pi}
\sum_{p\le U^{1/88}}\frac{\sin(t\log p)}{\sqrt p}\right|^6dt\ll U.
\tag{2}
$$

这是固定参数的 Selberg 近似。其指数由 $3\varepsilon/k$ 得到，加号决定了 $F$ 中的减号。[论文 v1，定理 5、引理 1 及 §3.2](https://arxiv.org/pdf/2010.10675v1) · [期刊 DOI](https://doi.org/10.1090/tran/8571)

以下素数多项式的六次矩可直接展开。令 $D(t)=\sum_{p\le X}c_pp^{it}$。写 $D(t)^3=\sum_{\ell\le X^3}b_\ell\ell^{it}$，由唯一分解，每个素数多重集的排列数至多 $6$，故 $\sum |b_\ell|^2\le 6(\sum |c_p|^2)^3$。若 $1\le d<\ell\le X^3$，则 $\log(\ell/d)\ge1/X^3$。在任意长度 $O(T)$ 的区间 $I$ 上，积分的非对角项绝对值至多 $2X^3(\sum|b_\ell|)^2\le 2X^6\sum|b_\ell|^2$。当 $X^6=O(T)$ 时，

$$
\int_I|D(t)|^6dt\ll T\left(\sum_{p\le X}|c_p|^2\right)^3.
\tag{3}
$$

用 $U=T/4,T/2,T,2T$ 的区间覆盖 $I_0=[T/4,4T]$。在每段令 $X=U^{1/88}$，对足够大的 $T$ 有 $Y\le X$。Mertens 素数倒数公式给 $\sum_{Y<p\le X}1/p=\log(\log X/\log Y)+O(1)=O(1)$，常数允许依赖固定的 $1/1000$。以 (3) 控制从 (2) 删去的尾和，再用 $\lvert x+y\rvert^6\le 2^5(\lvert x\rvert^6+\lvert y\rvert^6)$，得

$$
\int_{I_0}|S+P_Y/\pi|^6\ll T,\qquad
\int_{I_0}|F-A|^6\ll T.
\tag{4}
$$

对导数应用 (3)，系数为 $(\log p)/\sqrt p$。同一 Mertens 公式给 $\sum_{p\le x}(\log p)^2/p\ll(\log x)^2$。例如将 $\log p$ 按上界 $\log x/2^j$ 作倍半分段，每段的素数倒数和为 $O(1)$，平方上界按 $4^{-j}$ 衰减，最后接到 $\log 2$。于是 $\int_{I_0}|P_Y'|^6\ll TQ^6$，结合 $M'=O(Q)$ 得 $\int_a^b|F'|^6\ll TQ^6$。[Mertens 素数倒数公式及证明](https://terrytao.wordpress.com/2013/12/11/mertens-theorems/#mertens-2)

## 左端常值化、排序与边界

在每一格 $[t_j,t_{j+1})$ 令 $V(t)=F_j$，其中 $t_m=b$。Hölder 给

$$
\int_{t_j}^{t_{j+1}} |F(t)-F(t_j)|^6\,dt
\le \Delta^6 \int_{t_j}^{t_{j+1}} |F'(s)|^6\,ds.
$$

事实上，对每个 $t$ 先以 $(t-t_j)^5\int_{t_j}^t|F'|^6$ 界住被积项，再将积分区间扩大到该格。由于 $\Delta\le Q^{-1}$、取整误差至多 $1/2$，由 (4) 得 $\int_a^b|V-A|^6\ll T$。

设 $\widehat A$ 把 $F_j$ 增排后依次赋给相同格子。以下重排不等式适用于本窗上任意有界 $V$ 与非降 $A$。对 $x$、$y$，$|x-y|^6$ 等于

$$
30\iint_{u<v}(v-u)^4
\left(\mathbf{1}_{x\le u,\, v<y}+\mathbf{1}_{y\le u,\, v<x}\right)\,du\,dv.
$$

积分区域是较小值和较大值之间的三角形，直接积分给两值之差的六次幂。把此式积分于 $t$。在重排后，两个交集各由左端初段和右端末段组成。维持各集合长度时，交集长度恰达下界 $\max(0,\ell_1+\ell_2-(b-a))$。因此

$$
\int_a^b|\widehat A-A|^6\le \int_a^b|V-A|^6\ll T.
\tag{5}
$$

增排也保持逐点次序的几乎处处不等式。若 $f\le g$，各阈值的次水平集 $\{f\le u\}$ 至少与 $\{g\le u\}$ 一样长，故两者增排后仍有此序。由 $|P_Y|\le\sum_{k\le Y}k^{-1/2}\le2\sqrt Y$、$|M(t)-M(t_j)|\ll\Delta Q$ 及 $A-M=O(Q)$，有 $|V-A|\le D_0$，其中可取 $D_0=C(1+Q+\sqrt Y)$ 且 $D_0=o(TQ)$。对 $A-D_0\le V\le A+D_0$ 增排，得到 $|\widehat A-A|\le D_0$。两计数在 $[a,b)$ 右连续，故该界在每个 $t<b$ 均成立。

排序后，小于 $n$ 的格子恰好组成一个前缀，因而对所有 $t\in[a,b)$ 有 $\widehat\gamma_n\le t$ 当且仅当 $n\le\widehat A(t)$。全格满足 $F_j\ge n$ 时起点为 $a$，全格满足 $F_j<n$ 时终点为 $b$。严格的小于号使值等于 $n$ 的格子从达到该编号时开始计入。

对 $n\in J$，$A(3T/4)+D_0<n\le A(9T/4)-D_0$，因为 $M'\asymp Q$ 且两端分别与评分窗相隔 $T/4$。于是 $\gamma_n$ 和 $\widehat\gamma_n$ 均在 $(3T/4,9T/4]$。这一论证允许 $g_n$ 等于 $T$ 或 $2T$，也允许 $\gamma_n$ 在评分窗外。设 $k=A(t)$、$r=|A(t)-\widehat A(t)|$。对 $a\le t<b$ 及 $1\le R\le 2\max(1,D_0)$，均有

$$
A(T/4)+1\le k-R,\qquad k+R+1\le A(4T),
\tag{6}
$$

其中 $R$ 取整数。因为 $A(a)-A(T/4)$ 和 $A(4T)-A(b)$ 都是 $\asymp TQ$，跨度两端的零点均在 $I_0$。由此可以使用超出预测网格的真零点来估计误差，预测定义只读网格。

## 无条件的相邻间距三次矩

对 $0<h<|I_0|$、$r_h=hQ\ge1$，在 $I_h=[T/4,4T-h]$ 上应用 (4) 到 $t$ 和 $t+h$，再用 (3) 处理 $P_Y(t+h)-P_Y(t)$。其复多项式系数平方和满足

$$
\sum_{p\le Y}\frac{|e^{ih\log p}-1|^2}{p}
\ll 1+\log(2+r_h).
$$

若 $h\log Y\le1$，全和至多 $h^2\sum_{p\le Y}(\log p)^2/p\ll1$。若 $h\log Y>1$ 且 $e^{1/h}\ge2$，在 $e^{1/h}$ 分段，低段同理是 $O(1)$，高段以 Mertens 公式给出 $O(1+\log(h\log Y))$。若 $e^{1/h}<2$，则 $r_h>Q/\log 2$，以全素数倒数和可得所需界。由 $A=M+S$，或由其带 $O(T^{-1})$ 余项的版本，

$$
\int_{I_h}\big|
A(t+h)-A(t)-(M(t+h)-M(t))
\big|^6\,dt
\ll T(1+\log(2+r_h))^3.
\tag{7}
$$

记 $d_k=\gamma_{k+1}-\gamma_k$，只求和于两端均在 $I_0$ 的间距。相邻零点之间 $A$ 恒定。在该区间无条件 $A-M=O(Q)$、$M'\gg Q$，取同一空隙内部的两点可得其距离为 $O(1)$，再取两侧极限得 $d_k=O(1)$。对 $d_k\ge2h$，起点 $t$ 可以在 $(\gamma_k,\gamma_{k+1}-h)$ 内移动，此段长度 $d_k-h\ge d_k/2$，各段互不相交且位于 $I_h$。这些起点满足 $A(t+h)=A(t)$ 与 $M(t+h)-M(t)\gg hQ$。所以 (7) 的 Markov 不等式给

$$
\sum_{d_k\ge2h}d_k
\ll T\,\frac{(1+\log(2+r_h))^3}{r_h^6}.
$$

当 $d_k<2/Q$ 时，用 $d_k^3\le4d_k/Q^2$ 及 $\sum d_k\le |I_0|$。其余间距按 $2r_h/Q\le d_k<4r_h/Q$ 分层，$r_h=2^j$、$j\ge0$。每层的三次矩至多
$O(T(1+\log(2+r_h))^3/(Q^2 r_h^4))$，可求和。因此

$$
\sum_{\substack{k:\,T/4\le\gamma_k\le\gamma_{k+1}\le4T}}d_k^3\ll T/Q^2.
\tag{8}
$$

重数造成的零间距自然计入。经典的 $S(t+h)-S(t)$ 矩已有 Fujii、Tsang 等人的工作，所引论文定理 2 综述其范围。这里从 (4) 直接复得所需间距矩。[论文 v1，定理 2 与 §2–3](https://arxiv.org/pdf/2010.10675v1)

## 从跨编号的计数误差到高度平方和

对于 $n\in J$，积分 $2|t-\gamma_n|$ 沿 $\gamma_n$ 与 $\widehat\gamma_n$ 之间的区间，值等于两端差的平方。由边界已证这段在 $[a,b]$ 内。每个 $t$，跨过该点的所有编号是夹在两计数之间的整数，含较大的端点。因而

$$
\sum_{n\in J}|\widehat\gamma_n-\gamma_n|^2
=2\int_a^b
\sum_{\substack{n\in J\\ \min(A(t),\widehat A(t))<n\le\max(A(t),\widehat A(t))}}
|t-\gamma_n|\,dt .
\tag{9}
$$

对 $r>0$，划分为 $E_R=\{R/2<r\le R\}$，$R=1,2,4,\ldots$。由于 $r$ 是整数，首层恰为 $r=1$。由 (5)，$|E_R|\ll T/R^6$，首层可直接用 $|E_1|\le b-a$。非空层满足 $R\le 2\max(1,D_0)$。当 $t\in E_R$，有 $\gamma_k\le t<\gamma_{k+1}$，且每个跨号的真高度与 $t$ 均在 $[\gamma_{k-R},\gamma_{k+R+1}]$ 中。定义

$$
W_R(t)=\gamma_{k+R+1}-\gamma_{k-R}=\sum_{i=-R}^{R}d_{k+i}.
$$

被积内和至多 $R W_R(t)$。记 $G_3$ 为 (8) 的左端。由 (6)，可将 $I_0$ 之外未纳入 $G_3$ 的间距在下式中写成零。分段 $\gamma_k\le t<\gamma_{k+1}$ 的积分长度至多 $d_k$，故离散 Hölder 给

$$
\begin{aligned}
\int_a^b W_R(t)^2dt
&\le \sum_k d_k\left(\sum_{i=-R}^{R}d_{k+i}\right)^2\\
&\le G_3^{1/3}
\left(\sum_k\left(\sum_{i=-R}^{R}d_{k+i}\right)^3\right)^{2/3}\\
&\le (2R+1)^2G_3.
\end{aligned}
$$

最后一步把一个窗口和的三次方界为 $(2R+1)^2$ 倍各间距的立方和，然后每个 $d_k^3$ 至多被计入 $2R+1$ 次。此处通过 $d_k$ 作为高度积分的权重，零间距对应长度为零的区间。于是 (9) 中每层的内和积分至多

$$
R\,|E_R|^{1/2}\|W_R\|_{L^2([a,b])}
\ll R\,\frac{\sqrt T}{R^3}\,\frac{R\sqrt T}{Q}
=\frac{T}{RQ}.
$$

对二进层求和得到 $O(T/Q)$。再除以 $N_T\sim TQ/(2\pi)$ 即得 (1)。

## 有限求值、比较范围与复算

对有理输入 $T>1$，可用整个位数 $B=\operatorname{bitlength}(\lceil T\rceil)$，取 $m=\lceil(b-a)B\rceil$ 与 $\Delta=(b-a)/m$。网格等宽，端点、左样点及最终预报都是有理数。因为 $B\asymp\log T$，上面的左端常值化估计仍然适用。比较整数 $p^{1000}$ 与有理 $T$ 可以枚举全部入选素数。若额外固定纳入 $2,3,5$，在 $T\ge5^{1000}$ 时素数集合完全相同。

每个格点可先求一个有理数，其与 $F(t_j)$ 的距离已认证小于 $1/4$，再按 $\lfloor x+1/2\rfloor$ 对该有理数取整。这样整数样值与 $F(t_j)$ 的误差至多 $3/4$，证明只需要其有一个统一常数上界。即使精确样值恰好是半整数，该规则也在有限步结束。不同认证近似可以产生不同的整数表，各表都满足式 (1) 的均方上界。评分所用 $g_n$ 不进入预报。

例如置 $z=1/4+it_j/2$，取整数 $N>2|z|$。右半平面的 $\log\Gamma(z)$ 可用有限和计算，其截断余项满足 $|R_N|\le |z|^2/N$。

$$
\log\Gamma(z)=-\log z-\gamma_{\mathrm E}z+
\sum_{\ell=1}^{N}\bigl(z/\ell-\log(1+z/\ell)\bigr)+R_N.
$$

该界来自 $|w-\log(1+w)|\le |w|^2$（$|w|\le1/2$）以及平方倒数和的积分余项。欧拉常数可由 $H_K-\log K$ 近似，误差至多 $1/K$。取足够大的整数 $N,K$，再对有限个对数、正弦、平方根及 $\pi$ 用带余项的有理区间计算，即可认证所需精度。[DLMF 的 Gamma 乘积式 (5.8.2)](https://dlmf.nist.gov/5.8.E2)

已公开的单步修正在 $Y=T^{1/(\log Q)^2}$ 给出均方首项 $4\log\log Q/Q^2$。这里的 $O(Q^{-2})$ 是网格反演与固定指数截点配合得到的上界。不同截点不能用于推断两种算法在同一截点上的实际误差顺序。式 (2) 引用 Selberg 型矩估计。式 (8) 推导所需的经典间距矩，式 (9) 将计数误差转为这一具体预报的高度误差。结论范围限于按重数的高度均方上界，原四问仍开放。[固定公开版本的单步修正](https://github.com/the-omega-institute/trureturing-experiments/blob/f71e0f24ea65770e83bb48303d3e9553199460df/experiments/ch39-omega-research/replay/ch39-prime-sum-height-variance.md) · [第 39 章四问的公开研究图谱](https://github.com/the-omega-institute/trureturing-experiments/blob/a4f58eb982c311f4f44e6cd29ba3f332a7acd625/experiments/ch39-omega-research/README.md)

同目录的复算使用合成有理数。它穷举计重高度与原始样值，检查绝对编号、严格阈值、排序的六次矩和最大误差不等式、闭窗端点、双向跨号、用于跨度的间距三次矩不等式以及 (9) 的积分恒等式。另用有理例子检查左端常值化与取整误差。复算范围是有限变换和等式。渐近估计由上面的纸面证明承担。

~~~sh
python3 -ISB ch39-prime-grid-quantile-height.py
~~~

所核对论文 v1 PDF 的 SHA-256 为 aa78ceb922a96a0a75c87ee1739369cfae3931aef381609fcc681e2d4ce4aad7。
