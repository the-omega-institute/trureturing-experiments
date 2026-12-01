# 固定频率纵坐标和的兰道主项

按解析重数计全部非平凡零点，正纵坐标取 $0<\gamma\le T$，含上端点。对每个固定实数 $x>1$，无条件有

$$
\sum_{0<\gamma\le T} e^{i\gamma\log x}
=-\frac{\Lambda(x)}{2\pi\sqrt{x}}T
+O_x\!\left(\frac{T}{\log T}\right).
$$

这里 $\Lambda(p^k)=\log p$，$k\ge1$，其余实数取零。经典 RH 将余项收紧为 $O_x(\log T)$。除以 $N(T)$ 后，保留精确主项 $-\Lambda(x)T/(2\pi\sqrt{x}N(T))$，两个余项分别为 $O_x((\log T)^{-2})$ 和 $O_x(T^{-1})$。Ford–Zaharescu 已用同高反射和 Selberg 密度证明这一转移，见其 §3 式 (3.8)。Ford–Soundararajan–Zaharescu 在 §1 式 (1.6) 后明确重述该界。[Ford–Zaharescu（2005），引理 2 与式 (3.8)](https://arxiv.org/pdf/math/0405459v2#page=9) · [Ford–Soundararajan–Zaharescu，§1 式 (1.6) 后](https://arxiv.org/pdf/0805.2745v3#page=4)

## 同高反射与一致密度

记 $\lambda=\log x$，$d_\rho=|\beta-1/2|$。由函数方程与共轭，$\rho\mapsto1-\bar\rho$ 保持 $\gamma$ 和解析重数。若 $m$ 重的右侧零点在偏移 $d>0$ 处，则同高左侧也为 $m$ 重。该对在 $x^{-1/2}\sum x^\rho$ 与 $\sum x^{i\gamma}$ 中的差恰为 $2m e^{i\lambda\gamma}(\cosh(\lambda d)-1)$。临界线上的差为零。仅取正高度时用同高配对。加入负高度时，另有共轭一对，四项合为 $4m\cos(\lambda\gamma)(\cosh(\lambda d)-1)$。同高的不同零点都保留。由于 $d\le1/2$，

$$
\left|\sum_{0<\gamma\le T}(x^{\rho-1/2}-x^{i\gamma})\right|
\le\frac{\lambda^2\cosh(\lambda/2)}2
     \sum_{0<\gamma\le T}d_\rho^2 .
$$

加权和本身直接用经典兰道公式 $\sum_{0<\gamma\le T}x^\rho=-T\Lambda(x)/(2\pi)+O_x(\log T)$。Gonek 的 *A Formula of Landau and Mean Values of* $\zeta(s)$ 首页式 (1) 给出固定 $x$ 的原式，定理 1 式 (3) 则保留对 $x$ 的依赖。 [Gonek，首页](https://www.sas.rochester.edu/mth/people/faculty/gonek-steve/assets/pdf/8-landau-form.pdf#page=1)

令 $D(u;U,V)$ 按重数计 $U<\gamma\le V$ 中 $\beta>1/2+u$ 的零点。Selberg 的 *Contributions to the theory of the Riemann zeta-function*，*Arch. Math. Naturvid.* **48** (1946)，no. 5，89–155，定理 1 给出双倍窗密度界。Simonič–Trudgian–Turnage-Butterbaugh 在 arXiv:2010.10675v1 §3 式 (15) 与引理 1 明示

$$
D(u;U,2U)\le 642.86\, U^{1-u/4}\log U
\qquad(0\le u\le 1/2,\ U\ge \tfrac12 e^{1408}).
$$

常数与起始高度同时适用于 $1/2\le\sigma=1/2+u\le1$，$\log U$ 恰为一次方。作者在 $[1/2,0.646]$ 用 Simonič (2020) 定理 1，在其余范围用经 Kadiri–Lumley–Ng 式 (1.5) 更正的 Ramaré 界吸收额外的对数幂。Ford–Zaharescu 的引理 2 也直接给出前缀版，引用 Titchmarsh 第二版定理 9.19C，计 $|\gamma|\le T,\ \beta\ge\sigma$，并在整段 $\sigma\in[1/2,1]$ 一致。局部缓存 `ch39-simonic-st.txt` 的标题是 *On explicit estimates for* $S(t)$, $S_1(t)$, *and* $\zeta(1/2+it)$ *under the Riemann hypothesis*。本处的带常数估计来自三作者的无条件零点间距论文。 [三作者论文，式 (15)](https://arxiv.org/pdf/2010.10675v1#page=7) · [同篇引理 1](https://arxiv.org/pdf/2010.10675v1#page=8) · [Ford–Zaharescu，引理 2](https://arxiv.org/pdf/math/0405459v2#page=7)

同高反射给出分层恒等式。若 $D(u;U,V)\le Ae^{-ru}$，$u>0$，则

$$
\sum_{U<\gamma\le V}d_\rho^2
=4\int_0^{1/2}uD(u;U,V)\,du
\le \frac{4A}{r^2}.
$$

阈值处的 $>$ 与 $\ge$ 只改变有限个积分点。取 $A=642.86\,U\log U$、$r=\log U/4$，得到双倍窗平方和至多 $64\cdot642.86\,U/\log U$。把 $(0,T]$ 分成双倍窗，$U\ge\sqrt T$ 的部分由几何级数控制，其余用 $d_\rho^2\le1/4$ 及 $N(2\sqrt T)=O(\sqrt T\log T)$。因此前缀平方和为 $O(T/\log T)$。若以 $0<|\lambda|<r$ 直接积分双曲余弦差，反射余项的模还至多为

$$
2|\lambda|\int_0^{1/2}\sinh(|\lambda|u)D(u;U,V)\,du
\ \le\ \frac{2A\lambda^2}{r^2-\lambda^2}.
$$

对固定频率，以上密度界已给出 $o(T)$。若采用随高度收缩的阈值 $\varepsilon(T)$ 分段，近侧可用 $O(T\log T\,\varepsilon(T)^2)$，远侧需要在所选阈值处证明 $D(\varepsilon(T);0,T)=o(T)$。仅知每个固定 $\sigma>1/2$ 的密度界，尚缺在 $\varepsilon(T)=o((\log T)^{-1/2})$ 处同时控制远侧的依据。一致的 Selberg 界允许取 $\varepsilon(T)=8\log\log T/\log T$，直接分层积分省去分段上界中的 $(\log\log T)^2$ 因子。

RH 下每个 $d_\rho$ 为零。$O_x(\log T)$ 作为对实截断高度一致的误差，其对数阶有相应下界。写 $R_\lambda(t)=\sum_{0<\gamma\le t}e^{i\lambda\gamma}+\Lambda(x)t/(2\pi\sqrt{x})$，在 $(U,2U]$ 上对 $\int e^{-i\lambda t}\,dR_\lambda(t)$ 分部积分。左边等于 $N(2U)-N(U)+O_\lambda(1)$，右边模至多为 $(2+|\lambda|U)\sup_{[U,2U]}|R_\lambda|$。由黎曼–冯·曼戈尔特公式，

$$
\liminf_{U\to\infty}\frac{\sup_{U\le t\le2U}|R_\lambda(t)|}{\log U}
\ge\frac{1}{2\pi|\lambda|}.
$$

## 有限字符与原壳双钟

对固定的有限指数和 $F(t)=\sum_\lambda c_\lambda e^{i\lambda t}$，先合并相同频率。记

$$
\kappa_F=\sum_{\lambda\ne0}c_\lambda
  \frac{\Lambda(e^{|\lambda|})}{2\pi e^{|\lambda|/2}}.
$$

负频率由正频率的共轭得到，主项仍为相同实系数乘该模的 $c_\lambda$。于是 $\sum_{0<\gamma\le T}F(\gamma)=c_0N(T)-T\kappa_F+O_F(T/\log T)$，RH 下余项为 $O_F(\log T)$。有固定初相的字符可把初相吸收入系数。对 $T<t\le bT$（固定 $b>1$）作差时，非恒定项的主项为 $-(b-1)T\kappa_F$。使用固定 $w\in C_c^1(0,\infty)$ 作权 $w(\gamma/T)$，Stieltjes 分部积分给出中心化主项 $-T\kappa_F\int_0^\infty w(v)\,dv$，余项分别为 $O_{F,w}(T/\log T)$ 和 $O_{F,w}(\log T)$。

原十九点壳记 $\theta_d=\arccos(1-d/1734)$，$a=\theta_{724}-\theta_{244}$、$b=\theta_{804}-\theta_{244}$。双钟的频率为 $\lambda=k a+l b$，整数荷也可并入 $k,l$。三相位的平方类 $-d(3468-d)$ 分别有独占素因子 $13,181,37$，所以共同多二次域可单独共轭每个相位。$e^{i\theta_{724}}$ 与 $e^{i\theta_{804}}$ 的有理迹 $2\cos\theta_d$ 均非整数，故两者均有无限阶。若 $k a+l b=0$，指数化并分别共轭 724 与 804 的相位就强迫 $k=l=0$。对非零 $(k,l)$，$e^{i|\lambda|}$ 是代数数。若 $x=e^{|\lambda|}$ 为代数数，则 Gelfond–Schneider 定理使 $x^i=e^{i|\lambda|}$ 为超越数。因此 $x$ 必为超越数，$\kappa_F=0$ 对只含原壳双钟字符的有限和成立。常数模给出环面 Haar 均值，固定非恒定模的标准化余项为 $O_F((\log T)^{-2})$，RH 下为 $O_F(T^{-1})$。同高反射传递已有冻结声明，书中也给出了原弧固定模的同阶比较。 [《欧米伽统一论》§2.3](https://github.com/the-omega-institute/trureturing-books/blob/main/books/omega-unification/zh/ch02-quaternion-clocks-and-haar-zeros.md#sec-ou-2-3) · [双钟的平方类与密度传递](https://github.com/the-omega-institute/trureturing-books/blob/main/books/omega-unification/zh/ch07-chiral-three-generations.md#thm-ou-ch07-zeta-density-transfer)

这里的高度窗是硬前缀、固定比例窗或宽度与 $T$ 同阶的光滑窗。原壳 $W(\gamma-T)=(\sin((\gamma-T)/128)/((\gamma-T)/128))^4$ 使用固定宽度，读出 $\log p^k$ 的邻近频带。固定频率前缀的绝对误差在宽度固定的窗上仍可超过窗内素数项，故该显式公式的条件另行处理。 [原壳窗与近频素数幂](黎曼显式公式中的素数幂与十一处规范交点.md)

## 以光滑计数中点为基准的一阶项

沿用已登记的 $B(t)=1+\vartheta(t)/\pi$ 和 $B(g_n)=n-\tfrac12$，令 $\delta_n=\gamma_n-g_n$。在足够高处 $B$ 单调且 $B'(t)\asymp\log t$，$B''(t)>0$，由 $\vartheta$ 的 Stirling 展开及其导数可得。有限个起始编号只贡献 $O_F(1)$。在跳点外 $N(t)=B(t)+S(t)$，两侧极限给出同高重数的整个编号区间。由 $S(t)=O(\log t)$，在 $T<\gamma_n\le 2T$ 上有 $|\delta_n|\le C$，其中 $C$ 不依赖编号和 $T$。经典 RH 下 Littlewood 的 $S(t)=O(\log t/\log\log t)$ 给出逐号 $|\delta_n|=O(1/\log\log\gamma_n)$。 [光滑中点的原约定](零点相对平滑计数的偏移如何改变规范交点.md) · [Chirre–Quesada-Herrera，式 (1.2)](https://arxiv.org/pdf/2006.08503v2#page=2)

平方和用实高度上的均方控制。令 $G(t)=\lfloor B(t)+1/2\rfloor$。对 $T<\gamma_n\le2T$，由 $B'\gg\log T$，

$$
\frac12|\delta_n|^2
=\int_{\min(g_n,\gamma_n)}^{\max(g_n,\gamma_n)}|t-g_n|\,dt
\ll\frac1{\log T}\int_{\min(g_n,\gamma_n)}^{\max(g_n,\gamma_n)}
                  |B(t)-(n-\tfrac12)|\,dt .
$$

在几乎每个 $t$，横跨 $t$ 的编号介于 $N(t)$ 与 $G(t)$ 之间，共至多 $|N(t)-G(t)|$ 个。各编号的 $|B(t)-(n-\tfrac12)|$ 至多 $|N(t)-G(t)|+1$。因此这些积分之和由 $\int_{T-C}^{2T+C}(1+|S(t)|)^2\,dt$ 控制。Selberg (1946) 定理 6 的无条件均方 $\int_0^V |S(t)|^2dt\ll V\log\log V$ 给出

$$
\sum_{T<\gamma_n\le 2T}|\delta_n|^2
\ll T\frac{\log\log T}{\log T}.
$$

对 $U\ge\sqrt T$ 的双倍窗求和，较低部分由一致的 $O(1)$ 位移与计数界处理，前缀仍为同阶。此处使用 $S(t)$ 的均方，与上一节对 $\beta-1/2$ 的密度积分分别作用于高度位移与横向位移。 [Chirre–Quesada-Herrera，式 (1.4) 及 Selberg 定理出处](https://arxiv.org/pdf/2006.08503v2#page=2)

对固定 $\lambda\ne0$，有 $\sum_{n\le M}e^{i\lambda g_n}=O_\lambda(\log g_M)$。取 $\lambda>0$ 即可。令 $z_n=e^{i\lambda g_n}$，$\eta_n=\lambda(g_{n+1}-g_n)$，最终 $0<\eta_n<\pi$ 且单调递减。将 $z_n$ 写成 $(z_{n+1}-z_n)/(e^{i\eta_n}-1)$ 后分部求和。因 $(e^{i\eta}-1)^{-1}=-1/2-(i/2)\cot(\eta/2)$，系数的总变差和端项由 $O(1/\eta_M)$ 控制，且 $1/\eta_M=O_\lambda(\log g_M)$。取 $M=N(T)$ 时 $g_M=T+O(1)$，由 $N(T)-B(T)=O(\log T)$ 和 $B'\asymp\log T$ 得到。

逐项的实高度 Taylor 余项满足

$$
\left|e^{i\lambda\gamma_n}-e^{i\lambda g_n}
-i\lambda\delta_n e^{i\lambda g_n}\right|
\le\tfrac12\lambda^2\delta_n^2 .
$$

因此对任意上述固定有限和，线性高度修正为

$$
\sum_{n\le N(T)}\delta_n F'(g_n)
=-T\kappa_F+O_F\!\left(T\frac{\log\log T}{\log T}\right).
$$

更具体地，单频的 $\sum_{n\le N(T)}\delta_n e^{i\lambda g_n}$ 的 $T$ 级系数为 $i\,\Lambda(e^{|\lambda|})/(2\pi\lambda e^{|\lambda|/2})$。原壳双钟的非零频率系数全部为零。若以 $g_n+s\delta_n$ 作插值，$0\le s\le1$，从平滑读数起的总变化等于 $s\sum\delta_n F'(g_n)$，余项至多 $\tfrac12 s^2\|F''\|_\infty\sum\delta_n^2$。在 RH 下，完整读数差 $\sum_{n\le N(T)}(F(\gamma_n)-F(g_n))$ 的兰道余项收紧到 $O_F(\log T)$。线性项单独分离时，上式的二阶总预算仍为 $O_F(T\log\log T/\log T)$，更小的余项需要控制带相位的高阶和。四项统一问题仍开放。

取已经复算的整数载频 $m\ge2$ 和有限双钟三角多项式 $P$，令 $F(t)=m^{it}P(at,bt)$。上面的系数可直接写成 $\kappa_F=\Lambda(m)\operatorname{mean}(P)/(2\pi\sqrt m)$，其中均值指两角环面上的归一化面积平均。事实上，非恒定壳频 $\nu=ka+lb$ 的 $e^\nu$ 是超越数，故 $m e^\nu$ 及其倒数均不可能是整数素数幂，也不可能等于 1。仅常数模留下主项。于是同编号零点高度的一阶位移，无条件地以 $O_{m,P}(\log\log T/\log T)$ 的归一余项读出这个带负号的素数幂权。对有限截止的 36 组实算仍可逐项检查二阶余项。[预定载频、四个探针与有限重放](ch39-prime-power-smooth-residual.md)

## 复算

从当前工作树根运行，Python 依赖已有的 `python-flint`。无参数时运行有理合对和积分预算。有 `--witness` 时，另读取既有第 36 枚零点证书，验证 SHA-256、端点计数和高度差，并用 Arb 核对两只壳钟及 $2a-b$ 的 Taylor 余项。合成零点组含同高多对、重数、临界线零点以及截止之后的四重组，指数权重精确取 $x=2^8$ 的有理幂。它给出正高度 13 个带重数项、复修正 $-85/8+(3/2)i$ 和横向平方和 $5/8$。该组用于核对公式与端点，解析密度由文献给出。 [原第 36 枚证书的编号和高度包围](ch39-zero36-prime-smooth-winding.md)

~~~sh
replay=.cache/ch39-experiments-public/experiments/ch39-omega-research/replay
python3 -B "$replay/ch39-landau-ordinate-density-correction.py" \
  --witness .cache/ch39-sshx30-1796064143087/last-seven-smooth-nine-dec1-smooth.out
~~~

[重放程序](ch39-landau-ordinate-density-correction.py)

| 第 36 枚零点字符 | Taylor 余项模（约） | 二阶预算（约） |
| --- | ---: | ---: |
| $e^{iat}$ | $0.00047820442226$ | $0.00047821712721$ |
| $e^{ibt}$ | $0.00061614087889$ | $0.00061616197058$ |
| $e^{i(2a-b)t}$ | $0.00035772253422$ | $0.00035772964364$ |
