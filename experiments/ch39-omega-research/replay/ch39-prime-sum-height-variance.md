# 短素数和消去平滑零点高度均方的首项

令 $\gamma_n$ 为全部非平凡黎曼零点的正纵坐标，按重数递增排列。沿黎曼–西格尔函数的上升支取 $M(t)=1+\vartheta(t)/\pi$ 与 $M(g_n)=n-\tfrac12$。记 $Q=\log T$、$L=\log Q$、$J=\{n:T\le g_n\le 2T\}$、$N_T=|J|$，所有对数取自然底。对 $Y\ge2$ 令

$$
P_Y(t)=\sum_{p\le Y}\frac{\sin(t\log p)}{\sqrt p},
\qquad H_n=g_n+\frac{P_Y(g_n)}{\pi M'(g_n)}.
$$

这是纸面推导。对充分大的 $T$，一致地取 $2\le Y\le T^{3/88}$，记 $D=\log(\log T/\log Y)$。有

$$
\frac{1}{N_T}\sum_{n\in J}(\gamma_n-H_n)^2
=\frac{2D}{Q^2}
+O\!\left(\frac{\sqrt{1+D}+L\log Y/Q}{Q^2}\right).
\tag{1}
$$

- $Y=T^{1/L^2}$ 时，均方等于 $(4\log L+O(\sqrt{\log L}))/Q^2$，故平滑中点的 $2L/Q^2$ 首项整个消去。
- $Y=\exp(Q^a)$ 且固定 $0<a<1$ 时，均方等于 $(2(1-a)L+O_a(\sqrt L))/Q^2$，剩余首项系数是原系数的 $1-a$。

在这两种截点下，计算 $H_n$ 的输入只有 $n,T,\vartheta$ 和素数。以下按 $g_n$ 选定闭窗，因此同编号的 $\gamma_n$ 可以落在窗外。基准平滑中点在同一窗的均方是 $(2L+O(\sqrt L))/Q^2$。[平滑高度均方的公开推导](ch39-gram-scale-height-variance.md) · [计重匹配及原规范窗](ch39-actual-smooth-gauge-disagreement-rate.md)

## 无条件的连续均方

将 $S(t)$ 取为 $\pi^{-1}\arg\zeta(\tfrac12+it)$，辐角从 $2$ 出发，沿 $2+it$ 到达 $\tfrac12+it$。论文引言给出同一路径及跳点的左右平均约定。Simonič、Trudgian 与 Turnage-Butterbaugh 的定理 5 假设式 (15) 的零点密度界。引理 1 对全部 $\sigma\in[1/2,1]$ 提供该界，取密度常数 $642.86$ 和 $T_0\ge e^{1408}/2$ 即可。固定 $\varepsilon=1/88$ 与文中 $x_0$，在满足定理起算条件后，式 (16) 对每个固定 $k$ 给出

$$
\int_T^{2T}\left|S(t)+\pi^{-1}P_{T^{3/(88k)}}(t)\right|^{2k}dt
\ll_k T.
\tag{2}
$$

原式的加号、$\pi^{-1}$ 和指数 $3\varepsilon/k$ 分别决定预报符号、比例和所用长和的长度。该文 §3 将 (16) 溯至 Selberg 1946 年论文式 (5.3)。使用固定 $\varepsilon$ 的 (2)，所以无需将其常数延伸到随 $T$ 缩小的 $\varepsilon$。[论文 v1，引言、定理 5 与引理 1](https://arxiv.org/pdf/2010.10675v1) · [期刊版 DOI](https://doi.org/10.1090/tran/8571)

记 $W=T^{3/88}$。设 $R_W=S+P_W/\pi$，由 (2) 的 $k=1$ 有 $\|R_W\|_2\ll\sqrt T$。对尾和 $P_W-P_Y$ 展开平方。每个同素数项的正弦平方积分是 $T/2+O(1)$，异素数的差频至少 $1/W$，和频至少 $\log 4$。异项的绝对积分总量是 $O(W(\sum_{p\le W}p^{-1/2})^2)=O(W^2)$。Mertens 素数倒数公式给 $\sum_{Y<p\le W}p^{-1}=\log\log W-\log\log Y+O(1)=D+O(1)$，误差对 $Y\ge2$ 一致。因此

$$
\int_T^{2T}(P_W-P_Y)^2\,dt=\tfrac T2 D+O(T).
$$

在 $S+P_Y/\pi=R_W-(P_W-P_Y)/\pi$ 中保留这个尾和整体。Cauchy–Schwarz 给出

$$
\int_T^{2T}(S+P_Y/\pi)^2\,dt
=\frac{TD}{2\pi^2}+O\bigl(T\sqrt{1+D}\bigr).
\tag{3}
$$

同理，直接对 $P_W$ 使用 Mertens 公式和 $k=1$，得 $\int_T^{2T}S^2=(TL)/(2\pi^2)+O(T\sqrt L)$。这两次应用分别把交叉误差控制在尾和与全和的均方根尺度。[Mertens 公式 (2) 及证明](https://terrytao.wordpress.com/2013/12/11/mertens-theorems/#mertens-2)

交叉换点还需六次矩。取 $k=3$。将 $\sum_{p\le T^{1/88}}p^{-1/2+it}$ 立方，得到长度 $W$ 的多项式 $\sum_m a_m m^{it}$。唯一分解给 $\sum_m |a_m|^2\le 3!(\sum_{p\le T^{1/88}}1/p)^3\ll L^3$。对多项式的平方积分，异项至多 $O(W(\sum_m|a_m|)^2)=O(W^2\sum_m|a_m|^2)$。取虚部的六次矩再用 (2)，得到 $\int_T^{2T}(1+|S|)^6\ll TL^3$。

以下还用到 $\|P_Y\|_2\ll\sqrt{TL}$、$\|P_Y'\|_2\ll\sqrt T\log Y$ 和 $\|P_Y\|_\infty\ll\sqrt Y$。前两条的积分区间可扩成 $[T-K,2T+K]$，其中 $K$ 是固定常数。导数的系数为 $(\log p)/\sqrt p$，其平方和由 Mertens 公式分部求和得 $O((\log Y)^2)$。差频控制给导数的异项 $O(Y^2(\log Y)^2)$，因为 $\sum_{p\le Y}(\log p)/\sqrt p\ll \sqrt Y\log Y$，而 $Y^2=o(T)$。

## 有序交叉与闭窗

取右连续计重函数 $A(t)=\#\{n:\gamma_n\le t\}$ 和 $B(t)=\#\{n:g_n\le t\}$。几乎处处 $A=M+S$，充分高处 $B=\lfloor M+\tfrac12\rfloor$。Riemann–von Mangoldt 公式与无条件 $S(t)=O(\log t)$ 给 $\gamma_n,g_n\sim2\pi n/\log n$。在 $\gamma_n$ 用 $A(\gamma_n-)$ 与 $A(\gamma_n)$ 夹住整个重数跳跃，得 $|M(\gamma_n)-(n-\tfrac12)|=O(\log\gamma_n)$。由 Stirling 公式

$$
M'(t)=\frac{\log(t/2\pi)}{2\pi}+O(t^{-2}),
\qquad M''(t)=O(1/t).
$$

在同编号的两个端点之间用均值定理，得 $|\delta_n|=|\gamma_n-g_n|\le K$，增大固定 $K$ 可纳入有限个低编号。令 $c=Q/(2\pi)$。在 $[T-K,2T+K]$ 有 $M'=c+O(1)$，且 $N_T=cT+O(T)$。

几乎每个 $t$ 上，全部跨过 $t$ 的编号 $I(t)$ 恰在两计数之间。写 $d=A-B$、$q=M-B\in[-\tfrac12,\tfrac12)$，则 $d=S+q$。对每个交叉编号，

$$
|I(t)|\le 1+|S(t)|,\qquad |t-g_n|\ll (1+|S(t)|)/Q.
\tag{4}
$$

第二条来自 $|M(t)-(n-\tfrac12)|\le 1+|S(t)|$ 与 $M'\gg Q$。令 $I_J(t)=I(t)\cap J$。当 $T+K<t<2T-K$ 时，$I_J(t)=I(t)$。将 $J$ 的交叉积分换为全编号在 $[T,2T]$ 的交叉积分，只在两条宽 $2K$ 的边缘带有差异。每条带出现的相关编号的 $g_n$ 都在相应端点的固定距离内，故各有 $O(Q)$ 个，并且每个编号的交叉长度至多 $K$。$g_n=T,2T$ 的编号按闭窗纳入。重数跳跃只影响计数间有几个编号，单个端点的值在普通积分中属于零测集。

对 $d>0$，$|M(t)-(n-\tfrac12)|$ 在交叉编号上为 $j-\tfrac12-q$，$1\le j\le d$。对 $d=-m<0$，这些值为 $j+\tfrac12+q$，$0\le j<m$。两者的和均为 $(S^2-q^2)/2$。逐交叉区间积分 $2|t-g_n|$ 给 $\delta_n^2$，以 $M'=c+O(1)$ 换算距离，得到

$$
\sum_{n\in J}\delta_n^2
=\frac1c\int_T^{2T} S(t)^2\,dt
+O(T/Q+TL/Q^2+Q).
\tag{5}
$$

其中 $T/Q$ 来自 $\int q^2/c$，$TL/Q^2$ 来自 $1/M'-1/c=O(Q^{-2})$。

## 带权交叉的符号与换点误差

对每个编号，$\delta_n P_Y(g_n)=\int_{g_n}^{\gamma_n}P_Y(g_n)\,dt$。当 $\gamma_n>g_n$，区间内部有 $B>A$，符号为正。另一方向的符号为负。因此，把权换成 $P_Y(t)$ 并换到公共窗后，主积分是 $-\int_T^{2T} (A-B)P_Y\,dt$。边缘带的总误差是 $O(Q\sqrt Y)$。在公共窗内，记 $u=\log Y$，第 $j$ 层用 $R_j=2^j\sqrt L$。第零层为 $1+|S|\le R_0$，第 $j\ge1$ 层为 $R_{j-1}<1+|S|\le R_j$。六次矩给第 $j$ 层的测度 $\ll T2^{-6j}$，第零层用 $T$。

对该层的每个 $t$，(4) 将所有换点误差的绝对和控制为

$$
\ll R_j\int_{|s-t|\le C R_j/Q}|P'_Y(s)|\,
          \mathbf 1_{[T-K,\,2T+K]}(s)\,ds.
$$

把截断后的 $|P'_Y|$ 延拓为零。卷积核的 $L^1$ 范数是 $2CR_j/Q$。用 Young 不等式控制卷积的 $L^2$ 范数，再与该层的指示函数作 Cauchy–Schwarz，总误差 $\ll TLu\,2^{-j}/Q$。求和给 $O(TLu/Q)$。

整数中点取整误差 $q(t)=M(t)-\lfloor M(t)+\tfrac12\rfloor$ 在计数变量的每个周期均值为零。它在计数变量中有有界连续周期原函数

$$
F(x)=\tfrac12(x-\lfloor x+\tfrac12\rfloor)^2.
$$

于是 $\int qP_Y=[F(M)P_Y/M']_T^{2T}-\int F(M)(P_Y/M')'\,dt$，绝对值

$$
\ll \sqrt Y/Q+Tu/Q+\sqrt L/Q^2.
$$

这里最后两项分别用 $\int |P_Y'|\ll Tu$ 和 $M''=O(T^{-1})$。合并得

$$
\sum_{n\in J}\delta_n P_Y(g_n)
=-\int_T^{2T} S(t)P_Y(t)\,dt
+O(TLu/Q+Q\sqrt Y).
\tag{6}
$$

这个符号与 (2) 一致。只用 $|q|\le1/2$ 会给取整积分上界 $O(T\sqrt L)$，该量进入均方后大于 $Y=T^{1/L^2}$ 的余项尺度。

## 取样平方与合并

用闭区间的 Stieltjes 积分 $\sum_{n\in J}P_Y(g_n)^2=\int_{[T,2T]}P_Y^2\,dB$，对 $B-M$ 分部积分。左端用 $B(T-)-M(T)$，右端用 $B(2T)-M(2T)$，因此两端恰好纳入。两端贡献为 $O(Y)$，内部误差为 $O(\int |P_Y P_Y'|)=O(T\sqrt L u)$。用 $M'=c+O(1)$ 得

$$
\sum_{n\in J}P_Y(g_n)^2
=c\int_T^{2T}P_Y(t)^2\,dt+O(TL+T\sqrt L u+Y).
\tag{7}
$$

先暂以 $c$ 代 $M'(g_n)$。展开平方，用 (5)–(7)，得到

$$
\sum_{n\in J}\left(\delta_n-\frac{P_Y(g_n)}{\pi c}\right)^2
=\frac1c\int_T^{2T}(S+P_Y/\pi)^2\,dt
+O\!\left(\frac TQ+\frac{TL(1+u)}{Q^2}\right).
$$

在既定 $Y$ 范围，边缘项 $O(Q+\sqrt Y+Y/Q^2)$ 可吸收到 $O(T/Q)$。由 (5)、(7)，$\sum\delta_n^2\ll TL/Q$、$\sum P_Y(g_n)^2\ll TQL$。恢复实际 $M'(g_n)$ 时，改动向量的 $\ell^2$ 范数 $\ll \sqrt{TQL}/Q^2$，故平方和改动 $\ll TL/Q^2$。用 $N_T=cT+O(T)$ 除，再代入 (3)，得到 (1)。相同的归一化在 (5) 给出未经修正的基准。系数中的 $4\pi^2$ 来自两次计数到高度的换算，连续均方中的 $1/(2\pi^2)$ 来自正弦平方与 $S$ 的归一化。

## 适用范围与有限复算

上述证明只用无条件的计数公式、密度估计、固定矩与素数倒数和。它对全部计重纵坐标成立，因此允许同高重数与潜在非临界线零点。若另将序列定义成只含临界线零点，则需独立识别该序列与全部纵坐标是否一致。公式 (1) 是按编号的均方结论，逐项误差仍由具体高度决定，也没有从这里标定有限样本的可用起算高度。

原双钟高能闭窗的标签是固定参考塔与所取目标塔相位上的有根判定。设相位为 $x(h)=\omega h/(2\pi)\bmod\mathbb Z^2$，窗口事件为 $E$。任意 $\eta>0$，$\gamma_n$ 与 $H_n$ 的标签分歧比例至多为

$$
\frac{\#\{n\in J:\operatorname{dist}(x(H_n),\partial E)
                   \le \|\omega/(2\pi)\|\eta\}}{N_T}
+\frac{1}{N_T\eta^2}\sum_{n\in J}(\gamma_n-H_n)^2.
$$

第一项需要对改正后的相位独立估计。已公开的平滑取样边界管上界以 $x(g_n)$ 为中心，应用在这里需要再控制 $x(H_n)-x(g_n)$。由此保留物理端点标签、四问与新测试段的独立验证范围。[原高能窗与平滑相位边界管](ch39-actual-smooth-gauge-disagreement-rate.md)

复算在有理格点上穷举 462 个计重序列和每列三个闭窗，共 1386 例。线性测试权 $P(t)=t$ 允许从计数积分和逐编号原函数分别计算带权交叉，检查两个交叉方向、重复高度、窗外端点、平方和、闭窗 Stieltjes 边界项和周期原函数。程序只用合成有理数，并读取零行真实高度目录。复算的对象是有限恒等式，渐近的误差项由上面的纸面证明给出。[复算程序](ch39-prime-sum-height-variance.py)

~~~sh
python3 -ISB ch39-prime-sum-height-variance.py
~~~

两份已有公开推导读取于固定基准 [23e5250a56cdf7c2e16cd23174e0b4c48e6a9905](https://github.com/the-omega-institute/trureturing-experiments/tree/23e5250a56cdf7c2e16cd23174e0b4c48e6a9905/experiments/ch39-omega-research/replay)。核对的论文 v1 PDF 的 SHA-256 为 aa78ceb922a96a0a75c87ee1739369cfae3931aef381609fcc681e2d4ce4aad7。
