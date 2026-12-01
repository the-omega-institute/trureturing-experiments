# 按编号输运黎曼零点高度与两钟谱读数

**书面推导（无条件）。** 令 $\gamma_n$ 为全临界带内非平凡零点的正纵坐标，按重数和高度排列。沿黎曼–西格尔相位的上升支取固定对照
$$
\vartheta(t)=\Im\log\Gamma(\tfrac14+\tfrac{it}{2})-\tfrac t2\log\pi,\qquad
\bar N(t)=1+\vartheta(t)/\pi,\qquad
\bar N(g_n)=n-\tfrac12 .
$$
其中 $\log\Gamma$ 自正实轴连续延拓。记 $N(t)=\#\{n:\gamma_n\le t\}$、$N_g(t)=\#\{n:g_n\le t\}$。设 $\epsilon_T=\sqrt{\log\log T}/\log T$，则
$$
\sum_{n\le N(T)}|\gamma_n-g_n|\ll T\sqrt{\log\log T},
\qquad
\frac1{N(T)}\sum_{n\le N(T)}|\gamma_n-g_n|\ll \epsilon_T .
$$
前 $M$ 个任意编号的同一平均为 $O(\sqrt{\log\log M}/\log M)$，也涵盖截在同一多重高度中间的 $M$。已有规范窗研究给出固定偶阶矩和固定事件的分歧率。本篇取计数差的第一阶面积，并用它比较随观测窗变化的连续读数。[编号与个别规范窗对照](零点相对平滑计数的偏移如何改变规范交点.md) · [固定事件与高阶输运](ch39-actual-smooth-gauge-disagreement-rate.md)

## 截端后的计数面积

对任意编号上限 $M$，置 $A=\min(N,M)$、$B=\min(N_g,M)$，并记 $c_{a,b}(x)=\min(b,\max(a,x))$。在几乎每个 $t$ 上，恰有 $|A(t)-B(t)|$ 对的两端分居 $t$ 的两侧。这些对的编号从 $\min(A(t),B(t))+1$ 到 $\max(A(t),B(t))$。逐对积分给出
$$
\int_a^b |A(t)-B(t)|\,dt
  =\sum_{n=1}^M |c_{a,b}(\gamma_n)-c_{a,b}(g_n)|.
$$
取 $a=0$、$b\ge\max(\gamma_M,g_M)$ 即得全位移。两列在 $b$ 的计数可能不同，直接在 $b=T$ 截高时，右侧是截后的位移。相同纵坐标处的实际零点各占一个编号。计数取右连续值，单点取值对积分无影响。

在充分大的 $t$ 上，$\bar N$ 严格递增且 $N_g(t)=\lfloor\bar N(t)+1/2\rfloor$。较低高度用上升支所定义的中点列计数。离开零点纵坐标，Riemann–von Mangoldt 公式给 $N(t)=\bar N(t)+S(t)$，其中 $S=\pi^{-1}\arg\zeta(1/2+it)$，辐角自 $2$ 沿 $2+it$ 到 $1/2+it$ 连续延拓。因此 $|A-B|\le|N-N_g|\le |S|+1/2$ 在高处几乎处处成立。Stirling 公式给 $\bar N'(t)=\log(t/(2\pi))/(2\pi)+O(t^{-2})$，经典点态界给 $N(t)-\bar N(t)=O(\log t)$（Titchmarsh, *The Theory of the Riemann Zeta-Function*, Heath-Brown 修订第二版，§9.3–9.4）。这个界也适用于跳点的左右极限。它把 $\bar N(g_{N(T)})=N(T)-1/2$ 夹在 $\bar N(T-C)$ 和 $\bar N(T+C)$ 之间，$C$ 是充分大的固定常数。取上端 $b=T+C$ 就能容纳两个编号前缀。任意 $M$ 则可取 $T=g_M$。因为 $N(T-C)<M\le N(T+C)$，同一个夹法适用，并且 $M\asymp T\log T$。

连续均方用 Selberg 的无条件结果 $\int_0^X |S(t)|^2\,dt\ll X\log\log X$。可核对的标准出处是 Selberg, *Contributions to the theory of the Riemann zeta-function*, Arch. Math. Naturvid. 48 (1946), 89–155，式 (5.3) 的短素数和近似。逐项核对采用 Simonič、Trudgian、Turnage-Butterbaugh 的定理 5。其引理 1 给出定理假设中的无条件零点密度界。取 $k=1$ 及固定 $0<\xi\le1/88$，式 (16) 将同一归一化的 $S(t)$ 与 $-\pi^{-1}\sum_{p\le Y}\sin(t\log p)/\sqrt p$ 的均方差限制在 $O_\xi(X)$，其中 $Y=X^{3\xi}$，积分区间为 $[X,2X]$。平方展开的对角项为 $O(X\sum_{p\le Y}p^{-1})$。异素数的差频至少为 $1/Y$，和频至少为 $\log 4$，故非对角项的绝对总量为 $O(Y(\sum_{p\le Y}p^{-1/2})^2)=O(Y^2)=o(X)$。Mertens 的素数倒数和给出 $O(X\log\log X)$，按二分区间求和并计入固定低段即得从 $0$ 积分的版本。[定理 5、式 (16)、引理 1 与 Selberg 原文定位](https://arxiv.org/pdf/2010.10675v1) · [Mertens 原文](https://doi.org/10.1515/crll.1874.78.46)

现在对计数差积分，低处有限部分为 $O(1)$。Cauchy–Schwarz 给
$$
\int_0^{T+C}|A-B|
\ll 1+T+\sqrt{(T+C)\int_0^{T+C}|S(t)|^2\,dt}
\ll T\sqrt{\log\log T}.
$$
用 $N(T)\sim (T/2\pi)\log T$ 归一化即得所述上界。从同一编号前缀取任何 $I_T$ 且 $m_T=|I_T|\asymp T\log T$，平均上界仍成立，例如按实际高度 $\alpha T<\gamma_n\le T$ 取固定 $0<\alpha<1$。对较小的 $I_T$，全局推导直接给 $O(T\sqrt{\log\log T}/m_T)$。

## 同一窗内可变绕数的读数

设 $\alpha_d=\arccos(1-d/1734)$，原两钟角速度为
$\omega=(\alpha_{724}-\alpha_{244},\alpha_{804}-\alpha_{244})$。用两坐标最短弧长之和作为环面距离。观测窗 $I_T$ 内两列共用整数 $h_T$ 和角原点 $x_0$，以 $x_T(t)=x_0+h_T\omega t\bmod 2\pi$ 记相位。给定取值于赋范空间的有界 Lipschitz 读数 $F_T$，置 $B_T=\|F_T\|_\infty$、$L_T=\operatorname{Lip}(F_T)$。逐号用最短弧长控制，再取平均，得到
$$
\frac1{m_T}\sum_{n\in I_T}\|F_T(x_T(\gamma_n))-F_T(x_T(g_n))\|
\le \min\{2B_T,\ C L_T |h_T|\|\omega\|_1\epsilon_T\}
$$
其中 $m_T\asymp T\log T$。两列读数平均值之差也满足此界。固定读数与绕数给 $O(\epsilon_T)$。若 $L_T=O(1)$，则所有 $|h_T|=o(\log T/\sqrt{\log\log T})$ 共用这一收敛判据。也可令两钟各取窗内固定的 $h_{1,T},h_{2,T}$，把 $|h_T|\|\omega\|_1$ 换成 $\sum_i |h_{i,T}\omega_i|$。固定第 35 枚实际参考塔时，可把它并入 $F_T$ 的参数。若也替换参考塔的固定高度，其读数误差需按参考角的 Lipschitz 常数单独计入，前缀扩大不会缩小该固定项。[壳角与固定编号输入](ch39-first36-nine-primes-to-wilson.md)

单个角字符 $e^{ik\cdot x_T(t)}$ 的高度频率恰为 $\lambda_T=h_T\,k\cdot\omega$，允许 $k=k_T$。其平均替换误差至多 $\min(2,C|\lambda_T|\epsilon_T)$，因此只需控制实际投影频率，即使两项相消。对平滑频带的投射
$$
P_T(t)=\int e^{iu(t-c_T)}\,d\nu_T(u)
$$
用同一个窗心 $c_T$ 和同一有限复测度 $\nu_T$，则平均误差至多
$$
\int\min(2,C|u|\epsilon_T)\,d|\nu_T|(u).
$$
这里也允许带通离散谐波，令 $\nu_T$ 在各高度频率处取其系数。固定窗宽的光滑频带可随 $T$ 移动。若总变差一致有界且支撑在 $|u|\le U_T$，$U_T\epsilon_T\to0$ 保障收敛。更一般地可要求 $\epsilon_T\int |u|\,d|\nu_T|(u)\to0$。光滑窗的频率中心仍计入 $|u|$。仅凭平均高度位移不能保证任意频率下的收敛，例如位移 $\epsilon_T$ 在频率 $\pi/\epsilon_T$ 下已产生半周相差。若同时在高度上乘有界 Lipschitz 包络 $w_T(t)$，令 $B_w=\|w_T\|_\infty$，上式乘 $B_w$，再加 $C\epsilon_T\operatorname{Lip}(w_T)\|\nu_T\|_{\rm TV}$。若还乘 $F_T(x_T(t))$，对该因子用前述两钟读数界并按乘积误差相加，各项乘其余因子的上确界。给定同窗，所有估计只涉及配对替换误差。

## 谱隙与截断

令 $H_T(x)$ 为同一有限维 Hermitian 核，设其算子范数 Lipschitz 常数为 $K_T$，维数为 $d_T$。按升序并计重数写出特征值。Weyl 不等式给每个特征值和隙函数 $q_T(x)=\min_j |\lambda_j(H_T(x))|$ 的 Lipschitz 常数至多为 $K_T$。因此对有界 Lipschitz 的实值测试 $f$，$F_T(x)=d_T^{-1}\operatorname{tr} f(H_T(x))$ 可取 $L_T\le K_T\operatorname{Lip}(f)$，而 $B_T\le\|f\|_\infty$。例如将实值 Lipschitz 测试截到 $[-B,B]$，其 Lipschitz 常数不增。此界也适用于谱测度的有界 Lipschitz 距离，谱测度在每个编号上给每枚特征值质量 $1/d_T$，再在窗口内平均。

令 $\mu_\gamma,\mu_g$ 分别给两列的窗口相位每个编号质量 $1/m_T$。任取 $r\ge0$、$\eta>0$，由配对和 Markov 不等式，
$$
\begin{aligned}
\mu_\gamma\{q_T\le r\}
 &\le \mu_g\{q_T\le r+\eta\}
 +\min\!\left(1,\frac{C K_T |h_T|\|\omega\|_1\epsilon_T}{\eta}\right).
\end{aligned}
$$
交换两列也成立。同样地，用 $\mu_g\{q_T\le\eta\}$ 加右侧的异常比例，就能控制两列在零处的惯性判读分歧，因为移动算子范数小于平滑核的隙即可保住正负惯性。此式保留实测或另外证明的边界层占比作为输入。固定编号证书给出了更细的局部信息，例如第 35、36 枚的固定模型交点与绕数 75 的谱隙。原第 39 章四问仍开放。[固定编号和四个 Wilson 隙](ch39-first36-nine-primes-to-wilson.md)

## 九素数有限复算

脚本直接用相邻证书源码的算术入口，在 $116$ 处做一次总计数并盲扫 Hardy 变号。九枚底素数为 $2,3,5,7,11,13,17,19,23$。总计数为 36，36 个彼此分离的 $2^{-36}$ 实际高度格由 1224 次二分评价得到。平滑列用 Arb 的 $\log\Gamma$ 求 36 个同宽格。在 $t=10$ 认证 $\bar N'(10)>0$ 及 $|\bar N(10)|<1/2$。对固定 $x=1/4$，$\Re\psi(x+iy)$ 的收敛级数每个随 $y>0$ 变化的项均递增，所以 $\bar N'$ 此后为正。两个严格端点符号足以认证每个平滑格的编号。[九素数余项和总数证明](ch39-first36-nine-primes-to-wilson.md)

把每个格的中心写作分母 $2^{37}$ 的整数码。程序分别以整数计数扫描计算面积、逐项裁剪计算位移和，并检查完全一致。后一个窗口在左右两端各截到一对的内部。下表两组计数依次给实际列和平滑列。

| 窗口 | 左、右端计数 | 面积与位移和的精确分子（公分母 $2^{37}$） | 除以 36 的平均位移 |
| --- | --- | ---: | ---: |
| $[10,116]$ | $(0,0)$、$(36,36)$ | $2187113440458$ | $0.4420373525050915$ |
| $[57/4,915/8]$ | $(1,0)$、$(36,35)$ | $2168484982772$ | $0.4382723561567319$ |

裁剪是 1-Lipschitz，两个格中心替换为各自真高度时，每对位移变化至多 $2^{-36}$。故表中精确位移和与真值的绝对差至多 $36\cdot2^{-36}$，归一化后至多 $2^{-36}$。程序另核对一个含三重跳跃且编号前缀截在跳跃内的整数例。表中数字只描述这两个有限窗口。

从工作树根目录运行，依赖 Python 与 python-flint。复算用 python-flint 0.9.0、Arb 160 位单线程，退出码 0。JSON 输出保存两列格端点、端点计数和精确面积分数。[复算源码](ch39-prime-clock-average-height-transport.py)

~~~sh
python3 -B .cache/ch39-experiments-public/experiments/ch39-omega-research/replay/ch39-prime-clock-average-height-transport.py
~~~
