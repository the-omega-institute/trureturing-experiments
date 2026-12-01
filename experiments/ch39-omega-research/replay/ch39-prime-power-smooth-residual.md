# 同编号零点高度的线性残差读出素数幂

固定整数 $m\ge2$ 和双钟三角多项式 $P(x)=\sum_h c_h e^{ih\cdot x}$，令 $f(t)=m^{it}P(\omega t)$，$c_0=\operatorname{mean}(P)$ 取归一的环面 Haar 平均。将实际零点和光滑计数中点按相同编号配对，在经典 RH 下有

$$
\boxed{\begin{aligned}
\frac{1}{T}\sum_{n\le N(T)}\bigl(f(\gamma_n)-f(g_n)\bigr)
 &= -\frac{\Lambda(m)}{2\pi\sqrt m}c_0
    + O_{m,P,\omega}\!\left(\frac{\log T}{T}\right),\\
\frac{1}{T}\sum_{n\le N(T)}(\gamma_n-g_n)f'(g_n)
 &= -\frac{\Lambda(m)}{2\pi\sqrt m}c_0
    + O_{m,P,\omega}\!\left(\frac{\log\log T}{\log T}\right).
\end{aligned}}
$$

$\Lambda(p^k)=\log p$，其余整数处为零。两行的 $T$ 级主项相同。下文给出它们之差的精确二阶积分式。该余项界只依赖同编号的绝对高度矩，对全部正纵坐标无条件成立。数值部分重放原两方环、十环总作用与纯载频。[两个原方环](ch39-prime-weighted-spectral-rank.md) · [总作用的固定频公式](ch39-prime-weighted-arc-characters.md)

## 编号与平滑字符

记 $\gamma_n$ 为按高度递增、按解析重数重复的非平凡零点正纵坐标，$N(T)=\#\{n:0<\gamma_n\le T\}$ 取右连续值。令 $\vartheta(t)=\Im\log\Gamma(1/4+it/2)-(t/2)\log\pi$，取从实轴连续的支。光滑计数 $\mathcal N(t)=1+\vartheta(t)/\pi$，$g_n$ 取上升支上满足 $\mathcal N(g_n)=n-1/2$ 的高度。每个硬截止 $T$ 的实际和平滑和都取前 $N(T)$ 项，哪怕末一项 $g_{N(T)}$ 超过 $T$。若平滑和独立以 $g_n\le T$ 截止，项数只相差 $O(\log T)$。这是因为在充分高处 $B(t):=\#\{n:g_n\le t\}=\lfloor\mathcal N(t)+1/2\rfloor$，而 Riemann–von Mangoldt 给 $N(t)=\mathcal N(t)+S(t)$（跳点外），$S(t)=\pi^{-1}\arg\zeta(1/2+it)=O(\log t)$，跳点取左右极限。若改用恰好前 $M$ 个编号，可取 $T=\gamma_M$，然后从完整截止去掉至多 $O(\log T)$ 个同高重数项。所有有界读数的截止差均为 $O(\log T)$。下节证明的 $\gamma_n-g_n=O(1)$ 使线性项也满足这个截止误差。[原平滑中点定义](零点相对平滑计数的偏移如何改变规范交点.md)

由 Stirling 公式，$\vartheta'(t)=\tfrac12\log(t/2\pi)+O(t^{-2})$ 且 $\vartheta''(t)=1/(2t)+O(t^{-3})$。故充分靠后的间距 $g_{n+1}-g_n$ 单调递减，量级为 $1/\log g_n$。固定 $\lambda>0$，记 $z_n=e^{i\lambda g_n}$、$d_n=\lambda(g_{n+1}-g_n)$。从 $0<d_n<\pi$ 起，

$$
z_n=\frac{z_{n+1}-z_n}{e^{id_n}-1},
\qquad
\frac{1}{e^{id_n}-1}=-\frac12-\frac i2\cot(d_n/2).
$$

倒数的实部固定，虚部单调。分部求和的端点及总变差合计 $O_\lambda(\log g_{M+1})$，较早的有限项是 $O_\lambda(1)$。负频率取共轭。由于 $g_{N(T)+1}\sim T$，每个固定 $\lambda\ne0$ 的平滑字符和为 $O_\lambda(\log T)$。[纯载频的平滑对照](同一双钟相位的等权平均与素数幂的有限谱修正.md)

弧差 $\omega=(\theta_{724}-\theta_{244},\theta_{804}-\theta_{244})$，其中 $\theta_d=\arccos(1-d/1734)$。对 $h\ne0$，已有代数证书给出 $h\cdot\omega\ne0$，且

$$
e^{ih\cdot\omega}=z_{244}^{-h_1-h_2}z_{724}^{h_1}z_{804}^{h_2},
\qquad z_d=e^{i\theta_d},
$$

为代数数。证书的三个虚二次域各异，三个 $z_d$ 又都是无限阶。对整数幂关系施加复合域的所有 Galois 自同构，再按其中一个域的符号特征取带符号乘积，由特征正交可分离出该 $z_d$ 的单独幂。该幂只能是零。这就排除了 $h\ne0$ 时 $h\cdot\omega=0$。[三个相位的算术证书](ch39-six-magnetic-box-frequency.md#闭盒与频率的算术条件)

令 $\lambda_h=\log m+h\cdot\omega$。若 $h=0$，则 $\lambda_0=\log m>0$。若 $h\ne0$ 且 $\lambda_h\in\{0,\pm\log q\}$，其中 $q$ 为任意整数素数幂，则 $r=e^{\lambda_h}/m$ 为正有理数。$r=1$ 将推出 $h\cdot\omega=0$。$r\ne1$ 时，取实对数得到 $r^i=e^{ih\cdot\omega}$，Gelfond–Schneider 定理却给出 $r^i$ 超越。故全部 $\lambda_h$ 非零，折叠到正频后只有 $h=0$ 可能有素数幂共振。对固定 $m,P$ 相加，$\sum_{n\le N(T)} f(g_n)=O_{m,P,\omega}(\log T)$。[原固定移频论证](ch39-prime-weighted-arc-characters.md#固定移频的共振分类)

## 绝对高度均方与二阶等式

计数公式给 $\gamma_n,g_n\sim 2\pi n/\log n$。写 $\Delta_n=\gamma_n-g_n$。同高重数中任一编号 $n$ 都位于实际计数的左右极限之间，故 $|\mathcal N(\gamma_n)-(n-1/2)|=O(\log\gamma_n)$。由 $\mathcal N'\asymp\log\gamma_n$ 在两个高度之间的量级得到 $|\Delta_n|=O(1)$。

取 $M=N(T)$。将 $N(t)$ 与 $B(t)$ 各截到 $M$，令 $I_M(t)$ 为夹在两个截断计数之间的编号集合，即恰有一个配对端点不高于 $t$ 的编号。对 $p\ge1$，有序匹配给出

$$
\sum_{n\le M}|\Delta_n|^p
=p\int_0^{\max(\gamma_M,g_M)}\ \sum_{n\in I_M(t)} |t-g_n|^{p-1}\,dt.
$$

每项只在自身两端点之间积分。分出 $n<\sqrt M$ 的 $O(\sqrt M)$ 个有界位移项。其余编号的积分高度及 $g_n$ 都在 $\gg \sqrt M/\log M$ 以上，所以 $\mathcal N'$ 在它们之间 $\gg\log M$。交叉编号满足 $|I_M(t)|\le |N(t)-B(t)|\le |S(t)|+1$，且 $|n-1/2-\mathcal N(t)|\le |S(t)|+2$。因此 $|t-g_n|\ll(1+|S(t)|)/\log M$。Selberg 型无条件矩估计 $\int_2^U |S(t)|^{2k}\,dt\ll_k U(\log\log U)^k$ 适用于固定 $k$。对 $p=3$ 在二阶、四阶之间用 Cauchy–Schwarz。因 $\max(\gamma_M,g_M)\le T+O(1)$，$\log M\asymp\log T$，得到

$$
\sum_{n\le N(T)}\Delta_n^2\ll\frac{T\log\log T}{\log T}=o(T),
\qquad
\sum_{n\le N(T)}|\Delta_n|^3\ll
\frac{T(\log\log T)^{3/2}}{(\log T)^2}.
$$

这里的平方以绝对纵坐标为单位，均方除以 $N(T)$ 后是 $O(\log\log T/(\log T)^2)$。[有序计数迁移与 Selberg 型矩的来源](ch39-actual-smooth-gauge-disagreement-rate.md#零点计数平滑中点与有序匹配) · [Simonič、Trudgian、Turnage-Butterbaugh，引理 1 和定理 5](https://arxiv.org/abs/2010.10675)

记 $A_T=\sum_{n\le N(T)} f(\gamma_n)$、$G_T=\sum_{n\le N(T)} f(g_n)$ 和 $L_T=\sum_{n\le N(T)}\Delta_n f'(g_n)$。逐项积分给出精确的二阶等式

$$
\begin{aligned}
A_T-G_T &= L_T+R_T,\\
R_T &= \sum_{n\le N(T)}\Delta_n^2
           \int_0^1 (1-u) f''(g_n+u\Delta_n)\,du .
\end{aligned}
$$

特别地，单字符的 $|e^{i\lambda\Delta}-1-i\lambda\Delta|\le \lambda^2\Delta^2/2$ 对一切实 $\Delta$ 成立。将 $f$ 展开为固定频的有限和，记 $C_j=\sum_h |c_h||\lambda_h|^j$，就有

$$
|R_T|\le\frac{C_2}{2}\sum_{n\le N(T)}\Delta_n^2
 =O_{m,P,\omega}\!\left(\frac{T\log\log T}{\log T}\right),\qquad
\left|R_T-\frac12\sum_{n\le N(T)}\Delta_n^2 f''(g_n)\right|
\le\frac{C_3}{6}\sum_{n\le N(T)}|\Delta_n|^3 .
$$

在密度一的编号上，绝对位移小于任一预先给定的正阈值。具体地，$|\Delta_n|\ge\eta$ 的比例为 $O(\eta^{-2}\log\log T/(\log T)^2)$。对固定 Lipschitz 读数，两列的等权平均差由 Cauchy–Schwarz 控制在 $O(\sqrt{\log\log T}/\log T)$。这和下文以 $T$ 归一的非零偏差兼容，因为 $N(T)\sim T\log T/(2\pi)$，换回按零点数归一后，该偏差趋零。

## 经典 RH 下的素数幂主项

在经典 RH 下，$\rho=1/2+i\gamma$。对 $\lambda_h>0$，固定 $x=e^{\lambda_h}$，Landau 公式给 $\sum_{0<\gamma\le T}x^\rho=-T\Lambda(x)/(2\pi)+O_x(\log T)$，然后除以 $\sqrt x$。把 $\Lambda$ 在实数 $x>1$ 上延拓为素数幂之外取零。若 $\lambda_h<0$，取 $x=e^{-\lambda_h}$，对正频字符和取共轭，实主项的负号保留。由共振分类，唯一可能的主项是 $-T\Lambda(m)c_0/(2\pi\sqrt m)$。减去 $G_T=O_{m,P,\omega}(\log T)$ 给出第一行，再减去 $R_T=o(T)$ 得第二行。由此，线性高度残差在 $T$ 尺度上带有同一素数幂权。若采用旧实验的乘子 $-2\pi\sqrt m/T$，两行对应的主项均为 $+\Lambda(m)c_0$。[Landau 公式 (1.1)](https://arxiv.org/pdf/math/0405459v2) · [书库调用的经典 RH 冻结声明](https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json)

## 三个硬截止的区间复算

固定 $m=16,17,18$，$T=512,1024,2048$。Arb 重新计数每个截止，计算前 $1562$ 枚临界线零点并与已有 80 位定点表逐号夹合。每个截止的在线数达到全部零点计数。光滑高度用对数 Gamma 方程的端点变号及盒内正导数认证。上升支的唯一性来自
$$
\Re\psi(1/4+it/2)
=-\gamma_{\rm E}
 +\sum_{k\ge0}\left(\frac1{k+1}
  -\frac{k+1/4}{(k+1/4)^2+(t/2)^2}\right)
$$
在 $t>0$ 严格递增，且 $\vartheta'(t)=\tfrac12(\Re\psi(1/4+it/2)-\log\pi)$ 最终为正。三处独立平滑截止的项数恰好与实际计数相等。

| $T$ | $N(T)$ | $\sum\Delta_n^2$ | $\sum\Delta_n^2/T$ | 高度均方根 |
| ---: | ---: | ---: | ---: | ---: |
| 512 | 278 | 47.06685791 | 0.09192746 | 0.41146718 |
| 1024 | 668 | 93.47120227 | 0.09128047 | 0.37406811 |
| 2048 | 1561 | 182.33625311 | 0.08903137 | 0.34177088 |

取十环总作用 $P=8E[1+2(A+B)-4E]$，其中 $A=\sin^2 x_1$、$B=\sin^2 x_2$、$E=sAB$、$s=3822025/12563572$。$c_0=8s-\tfrac92s^2$，$m=16,17,18$ 的条件极限依次约为 $-0.055635,-0.220616,0$。下表全部读数除以 $T$，复值四舍五入到五位小数，最后一列为向上舍入的严格上界。

| $T$ | $m$ | $A_T/T$ | $G_T/T$ | $(A_T-G_T)/T$ | $L_T/T$ | $\lvert R_T\rvert/T$ 约值 | $C_2\sum\Delta_n^2/(2T)$ 上界 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 512 | 16 | $0.06554-0.01740i$ | $-0.10065-0.03752i$ | $0.16619+0.02013i$ | $0.01193+0.01302i$ | 0.154423 | 3.70938703 |
| 512 | 17 | $-0.30418+0.04315i$ | $-0.10240-0.02234i$ | $-0.20178+0.06549i$ | $-0.27791+0.04153i$ | 0.079810 | 3.85465455 |
| 512 | 18 | $0.07626+0.03532i$ | $0.03129-0.03963i$ | $0.04497+0.07495i$ | $0.00230-0.00794i$ | 0.093227 | 3.99449410 |
| 1024 | 16 | $-0.03010+0.06668i$ | $-0.07788-0.01563i$ | $0.04778+0.08231i$ | $-0.08603+0.07223i$ | 0.134185 | 3.68328035 |
| 1024 | 17 | $-0.26876+0.01283i$ | $-0.05092+0.01076i$ | $-0.21784+0.00207i$ | $-0.24666+0.01097i$ | 0.030164 | 3.82752547 |
| 1024 | 18 | $0.09117+0.06423i$ | $0.03497-0.00703i$ | $0.05620+0.07126i$ | $-0.01101+0.01369i$ | 0.088499 | 3.96638083 |
| 2048 | 16 | $-0.08681-0.00182i$ | $-0.03520-0.00700i$ | $-0.05161+0.00519i$ | $-0.17974+0.02650i$ | 0.129886 | 3.59252648 |
| 2048 | 17 | $-0.28433+0.00688i$ | $-0.02345+0.00489i$ | $-0.26088+0.00199i$ | $-0.24453+0.00478i$ | 0.016586 | 3.73321748 |
| 2048 | 18 | $0.04105+0.06823i$ | $0.01494-0.00237i$ | $0.02611+0.07060i$ | $-0.07538+0.05763i$ | 0.102309 | 3.86865153 |

在 $T=2048,m=16$，十环总作用的实际减平滑值距条件极限约 $0.006564$，线性读数距该极限约 $0.126901$。该窗的实测线性余项约 $0.129886$，再加二阶项后约 $0.038191$。同一截止的 $m=17$ 加入二阶项后却从 $0.016586$ 升至 $0.079996$。对两个独立方环 $P_{12},P_{15}$，在 $T=2048,m=16$ 处线性余项分别约 $0.009287,0.022844$，同窗纯载频余项约 $0.031457$。有限窗口里线性与二次近似的精度取决于读数和载频。

在复算目录运行，使用 Python 3.12.13、python-flint 0.9.0、192 位 Arb、单线程。程序逐通道对照直接作用式、链式求导与 Fourier 和，给出四种读数的全部 36 组区间，另核对一阶、二阶余项的绝对上界。JSON 中带下标 1e8 的区间以 $10^8$ 倍的整数表示，复值先列实部区间，再列虚部区间。高度矩字段按字段名区分原始和与除以 $T$ 的和。[复算程序](ch39-prime-power-smooth-residual.py) · [固定高度表](ch39-prime-two-zero-heights.u96be) · [固定频证书](ch39-integer-wilson-prime-bands.py)

~~~sh
python3 -B ch39-prime-power-smooth-residual.py
~~~

上述偏差适用于固定的算术谱读数。第 39 章原四问仍开放。[原书 §33.9](https://github.com/the-omega-institute/trureturing-books/blob/main/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)
