# 有噪余弦读数估计方差：显式估计与读数时刻

本文接在同目录的 `cosine-variance-leading-constant.md` 之后，编号接着它的定理 1–8，从定理 9 开始。那里的定理 6 (i) 说：纵标之间的整数关系秩有限时，首项常数是 $\frac12\sqrt L$；但所用的估计取可行方差上、下确界的中点，没有显式公式，也没有测点数的界。本文做四件事。

1. 定理 9：纵标之间没有系数绝对值不超过 $K+1$ 的非零整数关系时（纵标在 $\mathbb Q$ 上线性无关是特例），给出显式估计。读哪些时滞、权怎么算、最坏误差多大，都写成公式。误差是 $\frac12\sqrt{L\eta}\,(1+\frac1K)+O(\eta^{3/4})$，所以首项常数 $\frac12\sqrt L$ 由显式估计取到。所需最大读数时刻 $T=Nh$ 的界由三个量决定：高度 $X$（Fejér 核时 $X<19.17\,\eta^{-1/4}$）以下的纵标个数 $n$、它们的和，以及它们的小系数整数线性型的最小非零绝对值 $\varepsilon_F$。
2. 定理 10：这种依赖去不掉。任何最坏误差不超过 $(\frac12+\varepsilon)\sqrt{L\eta}$ 的估计（$\varepsilon<J^*-\frac12$），在 $\eta$ 足够小时，读数时刻都必须超过某个常数除以 $|\gamma'-3\gamma|$，这里 $(\gamma,\gamma')$ 是临界高度附近的纵标对。要无条件地给出 $T$ 的上界，就得先证明临界高度附近 $|\gamma'-3\gamma|$ 的下界。
3. 定理 11、12：假设能放宽多少。只排除比恰为 $3$ 的纵标对不够：比为任一奇数 $p\ge3$ 的无穷多对也会把上极限抬到 $C_p\sqrt L>\frac12\sqrt L$。反过来，只排除系数绝对值不超过 $K+1$ 的关系，就有 $c_+\le\frac12\sqrt{\sec\frac\pi{K+2}}\,\sqrt L$；$K\ge12$ 时它严格小于 $J^*\sqrt L$。
4. 最后一节列出没有做成的部分：关系秩 $r>0$ 时的显式估计，以及 $T$、$N$、$h$ 的最优增长。

复算程序是同目录的 `cosine-variance-explicit-estimator-check.py`。

## 与已归档定理的关系

- 定理 9 对应定理 6 (i) 中 $\Lambda=0$ 的情形。定理 6 (i) 的估计取可行方差上、下确界的中点，论证用 Kronecker 定理与 Prokhorov 定理，没有显式公式。定理 9 写出了权与测点，只用几何级数估计；它只要求条件 $(\mathrm H_\eta)$，不要求 $\Lambda=0$。$\Lambda$ 的秩为正时，结论仍只有定理 6 (i)。
- 定理 10 加强定理 7。定理 7 用高处纵标间隙的上界 $\bar\varepsilon$，得到 $R\ge J^*\sqrt{L\eta}\,(1+T\bar\varepsilon/S)^{-1/2}(1-o(1))$。定理 10 对每个 $\eta$ 给出不含 $o(1)$ 的不等式，并把 $\bar\varepsilon$ 换成临界高度窗口内最小的 $|a-3b|$。
- 定理 11 推广定理 6 (ii)：$p=3$ 就是定理 6 (ii)。
- 定理 12 落在定理 6 (iii) 的区间内。它用一个与“秩有限”互不包含的条件，把上端从 $J^*\sqrt L$ 压低。
- 定理 9 (c) 与定理 8 对照。定理 8 只给出必要条件：两种模型中 $T\ge\eta^{o(1)}$，连续模型中 $N\ge\eta^{-1/4+o(1)}$。定理 9 (c) 给出一组充分的 $T$ 与 $N$，它们随 $1/\eta$ 指数增长。

## 记号

沿用已归档说明的记号：$g=\gamma_1$，$M_2=247$，$M_4=73653$，$L=M_4-g^4$，$J^*=2\cdot3^{-5/4}$，$S=8/(3\sqrt3)$；实际模型中 $G$ 的律支撑在正纵标集 $\Gamma$ 上，$\mathbb EG^2\le M_2$，$\mathbb EG^4\le M_4$；估计者预先选 $h\in(0,H]$，收到 $A_j=\mathbb E\cos(jhG)$（$1\le j\le N$）的报告 $y_j$，$|y_j-A_j|\le\eta$；$c_\pm$ 是 $\inf_NR(N,H,\eta)/\sqrt\eta$ 在 $\eta\downarrow0$ 时的上、下极限。新增记号：

- 最大读数时刻 $T=Nh$。题目里说的“最大时滞”就是它；书中的 $H$ 是步长的上界，不是最大时滞。
- 对有限集 $F\subset\Gamma$ 与整数 $K\ge1$，令 $S_F=\sum_{\gamma\in F}\gamma$，

$$
\varepsilon_{F,K+1}=\min\Bigl\{\Bigl|\sum_{\gamma\in F}m_\gamma\gamma\Bigr|:\ m\in\mathbb Z^F,\ 0<\max_\gamma|m_\gamma|\le K+1\Bigr\}.
$$

  它为正，当且仅当 $F$ 中的纵标之间没有系数绝对值都不超过 $K+1$ 的非零整数关系。它衡量这些纵标被小系数整数关系同时逼近的程度。
- 核：非负的实偶三角多项式 $\kappa(x)=\sum_{|m|\le K}k_me^{imx}$，$k_0=1$，$k_{\pm1}=a\in(0,1]$，$s=\sum_m|k_m|$。Fejér 核取 $k_m=1-|m|/(K+1)$，于是 $\kappa(x)=|\sum_{r=0}^Ke^{irx}|^2/(K+1)$、$a=K/(K+1)$、$s=K+1$。另一个可用的核：取 $\sigma_r=\sin(r\pi/(K+2))$，$1\le r\le K+1$，令 $\kappa(x)=|\sum_r\sigma_re^{irx}|^2/\sum_r\sigma_r^2$；它的系数都为正，$a=\cos(\pi/(K+2))$，$s=2\cot^2(\pi/(2K+4))/(K+2)$。下文称它为正弦核。

## 定理

9. **显式估计。** 取整数 $K\ge1$、核如上、$\theta\in(0,1]$，设 $0<\eta\le a/(2(1+\theta))$。令

   $$
   \lambda=\sqrt{\frac{(1+\theta)\,\eta}{4aL}},\quad M=\frac1{4\lambda}+\lambda g^4,\quad \alpha=\frac{M+g^2}2,\quad \beta=\frac{M-g^2}2,\quad X^2=\frac{1+(1/a-1)/2}{\lambda}=\frac{1+a}{\sqrt{a(1+\theta)}}\sqrt{\frac L\eta},
   $$

   $F=\Gamma\cap(0,X]$，$n=|F|$，$\varepsilon_F=\varepsilon_{F,K+1}$。设 $\varepsilon_F>0$（下称条件 $(\mathrm H_\eta)$）。下面的条件里，$\varepsilon_F$ 可以换成它的任一正下界，例如用纵标的球算术区间逐个排除 $m$ 得到的下界。
   - (a) 二阶矩。对 $\gamma\in F$ 令 $\varphi_\gamma=\arccos\bigl((\min(\gamma^2,M)-\alpha)/\beta\bigr)\in[0,\pi]$。步长 $h$ 满足 $h\le H$ 与 $h\le\pi/((K+1)S_F)$，测点数满足 $Nh\ge3\pi s^n/(\theta\eta\varepsilon_F)$。令 $Q_j=\prod_{\gamma\in F}\kappa(jh\gamma-\varphi_\gamma)\ge0$，$\rho_j=Q_j/\sum_{i\le N}Q_i$，

     $$
     \widehat S=\alpha+\frac\beta a\sum_{j=1}^N\rho_jy_j+\frac{\lambda L}2 .
     $$

     则对每个合规律与每份合规报告，$|\widehat S-\mathbb EG^2|\le\frac12\sqrt{(1+\theta)/a}\,\sqrt{L\eta}$。Fejér 核取 $\theta=1/K$ 时，右边等于 $\frac12(1+\frac1K)\sqrt{L\eta}$，此时 $X^2=\frac{2K+1}{K+1}\sqrt{L/\eta}$。
   - (b) 方差。令 $c_0=\pi/(6M_4)^{1/4}$，$h_m=c_0\eta^{1/4}$，$q=\bigl\lceil h_m\max\bigl((K+1)S_F/\pi,\,1/H\bigr)\bigr\rceil$，$h=h_m/q$；$k=\max(1,\lceil\log_2(1/\eta)\rceil)$，$N_m=\lceil k/(7h_m)\rceil$；$N\ge\max\bigl(3\pi s^n/(\theta\eta\varepsilon_Fh),\,qN_m\bigr)$。令

     $$
     b=\frac\pi{2h_m}-\frac4{\pi h_m}\sum_{\substack{1\le j\le N_m\\ j\ \mathrm{odd}}}\frac{\operatorname{sinc}(14jh_m/k)^k\,y_{qj}}{j^2},\qquad \widehat m=\min\bigl(\max(b,0),\sqrt{M_2}\bigr),\qquad \widehat V=\widehat S-\widehat m^2 .
     $$

     则 $|\widehat V-\operatorname{Var}G|\le\frac12\sqrt{(1+\theta)/a}\,\sqrt{L\eta}+2\sqrt{M_2}\,\epsilon_m(\eta)$，其中

     $$
     \epsilon_m(\eta)=\frac{M_4\,\eta^{3/4}}{\bigl((6M_4)^{1/4}-14\eta^{1/4}\bigr)^3}+\frac12(6M_4)^{1/4}\eta^{3/4}+\frac{28\eta}\pi .
     $$

     $\eta\to0$ 时 $2\sqrt{M_2}\,\epsilon_m=(540.2847+o(1))\,\eta^{3/4}$，相对 $\frac12\sqrt{L\eta}$ 是 $(5.8830+o(1))\,\eta^{1/4}$。
   - (c) 推论。假设全体正纵标在 $\mathbb Q$ 上线性无关（这一点未知）。取 Fejér 核、$\theta=1/K$、$K=K(\eta)\to\infty$，则每个 $\eta$ 都满足 $(\mathrm H_\eta)$，$\eta\le K^2/(2(K+1)^2)$ 时最坏误差至多 $\frac12\sqrt{L\eta}\,\bigl(1+\frac1K+(5.8830+o(1))\eta^{1/4}\bigr)$。附录 D.9 的下界是 $(\frac12-o(1))\sqrt{L\eta}$，所以这个显式估计取到首项常数。所用读数满足

     $$
     T=Nh\le\max\Bigl(A+h,\ \frac k7+h_m\Bigr),\qquad N\le\frac Th,\qquad \frac1h\le\frac{(K+1)S_F}\pi+\frac1H+\frac1{c_0\eta^{1/4}},\qquad A=\frac{3\pi K(K+1)^n}{\eta\,\varepsilon_F},
     $$

     $\eta$ 小时 $A$ 远大于 $k/7+h_m$。其中 $X=\sqrt{(2K+1)/(K+1)}\,(L/\eta)^{1/4}$，$n=N_\zeta(X)=\frac X{2\pi}\log\frac X{2\pi e}+O(\log X)$，$S_F\le nX$。于是 $\log T=n\log(K+1)+\log(1/\varepsilon_F)+O(\log(K/\eta))$，$n=(c_n+o(1))\,\eta^{-1/4}\log(1/\eta)$，$c_n=\sqrt2L^{1/4}/(8\pi)\approx0.763$。例如 $K=\lceil\log_2(1/\eta)\rceil$ 时 $\log T=(1+o(1))\,n\log\log(1/\eta)+\log(1/\varepsilon_F)$。
10. **读数时刻的下界。** 某个估计（任意 $N$、$h$ 与估计规则）只用时刻不超过 $T$ 的读数，在实际模型中的最坏误差至多为 $E$。取纵标 $b<a$，$a\ge23$，记 $\delta=|a-3b|$，$P=(a-b)(a+b-2g)$，设 $8E<P$。令 $c_E=\bigl(1-\sqrt{1-8E/P}\bigr)/2$，即 $\frac12c_E(1-c_E)P=E$ 的较小根，$c_a=L/(a^4-g^4)$。若 $c_E<c_a$，则

    $$
    T\,\delta\ \ge\ \frac{2\eta}{c_E}-S .
    $$

    推论：固定 $0<\varepsilon<J^*-\frac12$，记 $\kappa_\varepsilon=\bigl(J^*/(\frac12+\varepsilon)\bigr)^2-1>0$，$a_*=\bigl(4L/(9(\frac12+\varepsilon)\sqrt{L\eta})\bigr)^{1/2}$，再固定 $\xi\in(0,1)$。若对一列 $\eta\to0$，估计的最坏误差至多 $(\frac12+\varepsilon)\sqrt{L\eta}$，则

    $$
    T\ \ge\ \frac{S\bigl((1+\kappa_\varepsilon)^{1-\xi}-1\bigr)-o(1)}{\delta_\xi(\eta)},\qquad \delta_\xi(\eta)=\min\bigl\{|a-3b|:\ a\in W_\eta,\ b\in\Gamma\bigr\},
    $$

    其中 $W_\eta=[(1+\kappa_\varepsilon)^{-\xi/2}a_*,\,(1-\varrho_\eta)a_*]$，$\varrho_\eta\to0$ 且 $\varrho_\eta a_*\to\infty$。$W_\eta\subset(0,X]$，所以对 $K\ge2$ 有 $\varepsilon_F\le\delta_\xi(\eta)$：定理 9 的上界含因子 $1/\varepsilon_F\ge1/\delta_\xi(\eta)$，这里的下界含因子 $1/\delta_\xi(\eta)$。临界高度附近若有一对 $\gamma'=3\gamma$，$\delta_\xi=0$，任何有限的 $T$ 都不够。由已有结果 4，高处纵标间隙趋于零，所以 $\delta_\xi(\eta)\to0$，右边趋于无穷；这就重新得到定理 7 的结论。
11. **奇数比的纵标对。** 对奇数 $p\ge3$，令 $S_p=\max_{-1\le x\le1}|T_p(x)-x|$（$T_p$ 是 Chebyshev 多项式），$C_p=\frac12(1-p^{-2})\sqrt{2/S_p}$。则 $S_p<2(1-p^{-2})^2$，即 $C_p>\frac12$。若有无穷多对纵标满足 $\gamma'=p\gamma$，则 $c_+\ge C_p\sqrt L$。数值上 $C_3=J^*$，$C_5=0.5037700\ldots$，$C_7=0.5021428\ldots$，$C_9=0.5013530\ldots$；在算过的 $p\le51$ 内 $C_p$ 随 $p$ 减小。由 $1+\cos(\pi/p)\le S_p\le2$（左端是 $x=\cos(\pi/p)$ 处 $|T_p(x)-x|$ 的值），$C_p\to\frac12$。$p$ 为偶数时 $S_p=2$，同样的构造只给出 $\frac12(1-p^{-2})<\frac12$。
12. **只排除小系数关系。** 设对某个整数 $K\ge1$，全体正纵标之间没有系数绝对值都不超过 $K+1$ 的非零整数关系。则 $c_+\le\frac12\sqrt{\sec\frac\pi{K+2}}\,\sqrt L$。$K=12$ 时系数为 $0.5063884\ldots<J^*$；$K=11$ 时为 $0.5074268\ldots>J^*$。$K\to\infty$ 时它趋于 $\frac12$。改用 Fejér 核得到 $\frac12\sqrt{1+1/K}\,\sqrt L$，$K\ge38$ 时才小于 $J^*\sqrt L$。在定理 9 的方法里，给定 $K$ 时正弦核是最好的选择：$K$ 次非负余弦多项式在 $k_0=1$ 下 $k_1$ 的最大值就是 $\cos\frac\pi{K+2}$（Fejér 与 Egerváry–Szász 的经典结果，文献结果，未核对原文）。

**说明（秩的增长速度）。** 记 $r(t)$ 为支撑在 $(0,t]$ 上的关系的秩。定理 6 (i) 用的是 $r$ 有界。只限制 $r$ 的增长速度不够：对任一无界的不减函数 $\bar r$，可以写出抽象的正数集，它的全部关系都由稀疏放置的 $3:1$ 对生成，$r(t)\le\bar r(t)$ 处处成立，并且有无穷多对 $\gamma'=3\gamma$。定理 6 (ii) 的两律构造只用到 $g$、这些对和两条矩界，在这样的集合上同样成立，于是 $c_+=J^*\sqrt L$。这只说明增长速度类的假设推不出 $\frac12\sqrt L$，并不是关于 $\zeta$ 纵标的断言。能证的放宽方向是定理 12：限制关系系数的大小，而不是关系的个数。

**各条的依据。** 定理 9–12、两条说明与两个推论都是本文写出的书面证明，没有形式化。程序检查证明里的恒等式与数值常数，在实际纵标上算出定理 9 的规模与定理 10 的下界，并在一个小例子上把定理 9 的估计从头到尾算一遍（见“运行”）。

## 用到的已有结果

1. 附录 D.9“支撑离零的间隙”一节的折叠均值估计。该节的论证对一般参数给出：已知 $G\ge14$、$\mathbb EG^4\le M_4$，若 $\pi/h_m>14$ 且 $N_m\ge2k/(14h_m)$（这保证 $j>N_m$ 的乘子绝对值至多 $2^{-k}$），精确读数下的误差至多 $M_4/(\pi/h_m-14)^3+4\cdot2^{-k}/(\pi N_mh_m)$。报告误差另加至多 $\frac{4\eta}{\pi h_m}\sum_{j\ \mathrm{odd}}j^{-2}=\pi\eta/(2h_m)$。同节“有限等距余弦读数与方差”的下界 $R\ge(\frac12\sqrt L-o(1))\sqrt\eta$。
2. 已归档说明的定理 6、7 的陈述与证明，用于比较；定理 10 与定理 11 的证明沿用定理 6 (ii) 与定理 7 的两律构造。
3. 第 3 章 3.2 节的零点计数 $N_\zeta(t)=\ell(t)+O(\log t)$，用于定理 9 (c) 中 $n$ 的渐近式，以及定理 10 推论里的纵标间隙有界（已归档说明已有结果 2）。
4. 经典黎曼猜想的冻结定理 `D5.S3.Zeros.GRH.riemannHypothesis` 与 Littlewood 的辐角项估计，即已归档说明“用到的已有结果”第 3 条，只用于定理 10 后面的一句话：纵标间隙趋于零，所以 $\delta_\xi(\eta)\to0$。Littlewood 的估计按通行表述引用，没有对照原文核对。
5. 第一正纵标的区间 $(14.134725139,14.134725145)$。

定理 9 不用 Kronecker 定理：显式的几何级数估计代替了闭包论证。程序用 python-flint 按编号隔离纵标，计数的正确性依赖该库的零点隔离算法，本文没有独立核对这个算法。

## 证明

**定理 9 (a)。** 记 $d=1/a-1\ge0$，$x=\gamma^2$。

第一步，截断。由 $M$ 的定义，$x-M-\lambda(x^2-g^4)=-\lambda\bigl(x-\frac1{2\lambda}\bigr)^2$。所以 $x\ge g^2$ 时 $0\le x-\min(x,M)\le\lambda(x^2-g^4)$：$x\le M$ 时左式为零；$x>M$ 时用这个恒等式。记 $f(\gamma)=\min(\gamma^2,M)$。由 $\eta\le a/(2(1+\theta))$，$\lambda^2g^4=\frac{(1+\theta)\eta}a\cdot\frac{g^4}{4L}\le\frac{g^4}{8L}<0.148<\frac14$，故 $0<\lambda g^2<\frac12$，$2\beta=M-g^2=(1-2\lambda g^2)^2/(4\lambda)$ 给出 $0<\beta\le1/(8\lambda)$。对 $\gamma\in\Gamma$ 有 $f(\gamma)\in[g^2,M]$，所以 $\varphi_\gamma$ 有定义，且 $f(\gamma)=\alpha+\beta\cos\varphi_\gamma$。

第二步，高处的纵标。设 $\gamma>X$，$\psi\in[-1,1]$，$P=\alpha+(\beta/a)\psi$。则 $P\in[g^2-\beta d,\ M+\beta d]$。直接展开得

$$
\lambda\bigl(X^2-M-\beta d\bigr)=\Bigl(\tfrac34-\lambda^2g^4\Bigr)+\tfrac38d+\tfrac12d\lambda g^2(1-\lambda g^2)\ge0,
$$

所以 $\gamma^2>X^2\ge M+\beta d\ge P$。又 $\lambda x^2-x-\lambda g^4+g^2-\beta d=\lambda(x-\frac1{2\lambda})^2-(2+d)\beta$，而 $X^2-\frac1{2\lambda}=\frac{1+d}{2\lambda}\ge0$、

$$
\lambda\Bigl(\lambda\bigl(X^2-\tfrac1{2\lambda}\bigr)^2-(2+d)\beta\Bigr)=\tfrac18(3d+2d^2)+\tfrac12(2+d)\lambda g^2(1-\lambda g^2)\ge0,
$$

所以 $\gamma^2-P\le\gamma^2-g^2+\beta d\le\lambda(\gamma^4-g^4)$。合起来，$0\le\gamma^2-P\le\lambda(\gamma^4-g^4)$。

第三步，核平均。$Q_j=\sum_mq_me^{ijh\,m\cdot\gamma}$，$m$ 取遍 $\mathbb Z^F$ 中 $\max|m_\gamma|\le K$ 的向量，$q_m=\prod_\gamma k_{m_\gamma}e^{-im_\gamma\varphi_\gamma}$，所以 $q_0=1$、$\sum_m|q_m|=s^n$。对 $\gamma_0\in F$，$Q_j\cos(jh\gamma_0)=\sum_mr_me^{ijh\,m\cdot\gamma}$，$\max|m_\gamma|\le K+1$，$r_0=\frac12(q_{e_{\gamma_0}}+q_{-e_{\gamma_0}})=a\cos\varphi_{\gamma_0}$，$\sum_m|r_m|\le s^n$。对 $m\ne0$，由 $(\mathrm H_\eta)$，$\vartheta=h\,m\cdot\gamma$ 满足 $h\varepsilon_F\le|\vartheta|\le h(K+1)S_F\le\pi$。于是

$$
\Bigl|\frac1N\sum_{j=1}^Ne^{ij\vartheta}\Bigr|=\frac{|\sin(N\vartheta/2)|}{N|\sin(\vartheta/2)|}\le\frac{\pi}{N|\vartheta|}\le\frac\pi{T\varepsilon_F},
$$

这里用了 $|u|\le\frac\pi2$ 时 $|\sin u|\ge2|u|/\pi$。记 $\epsilon_*=\pi s^n/(T\varepsilon_F)\le\theta\eta/3\le\frac13$，得 $|\frac1N\sum_jQ_j-1|\le\epsilon_*$，$|\frac1N\sum_jQ_j\cos(jh\gamma_0)-a\cos\varphi_{\gamma_0}|\le\epsilon_*$。所以 $\sum_jQ_j>0$，$\rho$ 是概率向量；记 $\psi(\gamma)=\sum_j\rho_j\cos(jh\gamma)$，则对 $\gamma_0\in F$，

$$
|\psi(\gamma_0)-a\cos\varphi_{\gamma_0}|\le\frac{\epsilon_*+|a\cos\varphi_{\gamma_0}|\,\epsilon_*}{1-\epsilon_*}\le3\epsilon_*\le\theta\eta .
$$

第四步，合起来。令 $P(\gamma)=\alpha+(\beta/a)\psi(\gamma)$。对 $\gamma\in F$，$f-P=-(\beta/a)(\psi-a\cos\varphi_\gamma)$，所以 $|f-P|\le(\beta/a)\theta\eta$，再用第一步；对 $\gamma>X$，$\psi\in[-1,1]$，用第二步。于是对每个 $\gamma\in\Gamma$，

$$
-\frac\beta a\theta\eta\ \le\ \gamma^2-P(\gamma)\ \le\ \lambda(\gamma^4-g^4)+\frac\beta a\theta\eta .
$$

取期望，并用 $0\le\mathbb EG^4-g^4\le L$，得 $-\frac\beta a\theta\eta\le\mathbb EG^2-\mathbb EP(G)\le\lambda L+\frac\beta a\theta\eta$。而 $\mathbb EP(G)=\alpha+\frac\beta a\sum_j\rho_jA_j$，所以

$$
\widehat S-\mathbb EG^2=\frac\beta a\sum_j\rho_j(y_j-A_j)+\Bigl(\mathbb EP(G)+\frac{\lambda L}2-\mathbb EG^2\Bigr),
$$

第一项至多 $\frac\beta a\eta$，第二项至多 $\frac{\lambda L}2+\frac\beta a\theta\eta$。由 $\beta\le1/(8\lambda)$，合计至多 $\frac{\lambda L}2+\frac{(1+\theta)\eta}{8a\lambda}$。所取的 $\lambda$ 使两项相等，都等于 $\frac14\sqrt{(1+\theta)L\eta/a}$，这也是这个和对 $\lambda>0$ 的最小值。合计 $\frac12\sqrt{(1+\theta)/a}\,\sqrt{L\eta}$。Fejér 核取 $\theta=1/K$ 时，$(1+\theta)/a=(1+\frac1K)^2$。

**定理 9 (b)。** $h=h_m/q$ 满足 $h\le H$、$h\le\pi/((K+1)S_F)$，读数 $y_{qj}$ 是时刻 $jh_m$ 的报告，所以 (a) 与折叠均值都可用。$\pi/h_m=(6M_4)^{1/4}\eta^{-1/4}\ge25.78>14$，$N_mh_m\ge2k/14$，$2^{-k}\le\eta$。由已有结果 1，$|b-\mathbb EG|\le M_4/(\pi/h_m-14)^3+28\eta/(\pi k)+\pi\eta/(2h_m)\le\epsilon_m(\eta)$。$\mathbb EG\in[g,\sqrt{M_2}]$，截断不增大误差，$|\widehat m^2-(\mathbb EG)^2|\le2\sqrt{M_2}\,\epsilon_m$。再与 (a) 相加。$c_0$ 使 $M_4c^3/\pi^3+\pi/(2c)$ 最小，最小值为 $\frac23(6M_4)^{1/4}$，这就是 $\epsilon_m$ 的首项。

**定理 9 (c)。** 线性无关时没有任何非零关系，$\varepsilon_F>0$。$X$ 的表达式见 (a)。取 $N=\max(\lceil A/h\rceil,qN_m)$，则 $Nh\le\max(A+h,\,N_mh_m)$，而 $N_mh_m\le k/7+h_m$。$1/h=q/h_m\le(K+1)S_F/\pi+1/H+1/h_m$。$n$ 的渐近式来自已有结果 3。抽屉原理给出 $\varepsilon_F$ 的无条件上界：$\{0,\ldots,K+1\}^F$ 中的 $(K+2)^n$ 个向量 $m$ 使 $m\cdot\gamma\in[0,(K+1)S_F]$，其中两个相差至多 $(K+1)S_F/((K+2)^n-1)$，它们的差是合格的非零向量。所以这个 $T$ 的界不小于 $3\pi K(K+1)^n((K+2)^n-1)/(\eta(K+1)S_F)$，增长至少是 $\exp((2+o(1))\,n\log K)$。

**定理 10。** 设 $T\delta<2\eta/c_E-S$。取 $c\in(c_E,c_a)$ 足够接近 $c_E$，使 $c(S+T\delta)<2\eta$。比较 $\mu=(1-c)\delta_g+c\delta_a$ 与 $\nu=(1-c)\delta_g+c\delta_b$。$c<c_a$ 使四阶矩不超过 $M_4$；二阶矩至多 $g^2+c_a(a^2-g^2)=g^2+L/(a^2+g^2)\le g^2+L/(23^2+g^2)<247$。时刻 $t\le T$ 处，

$$
|\cos ta-\cos tb|\le|\cos ta-\cos3tb|+|\cos3tb-\cos tb|\le t\delta+S,
$$

所以两律读数相差至多 $c(S+T\delta)<2\eta$，它们能给出同一份报告。直接计算 $V(\mu)-V(\nu)=c(1-c)(a-b)(a+b-2g)=c(1-c)P$。$c_a\le c_{23}<\frac12$，$c(1-c)$ 在 $(0,\frac12)$ 上递增，所以半个方差差 $\frac12c(1-c)P>E$，与最坏误差至多 $E$ 矛盾。

推论：$E=(\frac12+\varepsilon)\sqrt{L\eta}$。固定常数 $D_0$。对 $a\in W_\eta$ 与 $\delta\le D_0$ 的 $b$，$P=\frac89a^2(1+O(1/a))$，$c_E=\frac{9E}{4a^2}(1+O(1/a))$，$c_a=\frac L{a^4}(1+O(a^{-4}))$。$a_*$ 的定义使 $\frac{9E}{4a_*^2}=\frac L{a_*^4}$，所以 $a\le(1-\varrho_\eta)a_*$ 且 $\varrho_\eta a_*\to\infty$ 时 $c_E<c_a$。又 $\frac{2\eta}{c_E}=\frac{8\eta a^2}{9E}(1+O(1/a))=S(1+\kappa_\varepsilon)\frac{a^2}{a_*^2}(1+O(1/a))$，因为 $\frac{32}{81(\frac12+\varepsilon)^2}=S\frac{(J^*)^2}{(\frac12+\varepsilon)^2}$。$a\ge(1+\kappa_\varepsilon)^{-\xi/2}a_*$ 时它至少是 $S(1+\kappa_\varepsilon)^{1-\xi}(1-o(1))$，$o(1)$ 对 $\delta\le D_0$ 一致。代入定理 10，对这些对得 $T\delta\ge S((1+\kappa_\varepsilon)^{1-\xi}-1)-o(1)$。纵标间隙有界（已归档说明已有结果 2），$W_\eta$ 的长度趋于无穷，所以 $\eta$ 小时 $W_\eta$ 里有纵标 $a$；取 $b$ 为离 $a/3$ 最近的纵标，$|a-3b|$ 不超过某个常数 $D_0$。于是 $\delta_\xi(\eta)\le D_0$，最小值在 $\delta\le D_0$ 的对上取到，推论成立。$a_*<X$ 是因为 $a_*^2=\frac{8/9}{1+2\varepsilon}\sqrt{L/\eta}<\sqrt2\sqrt{L/\eta}\le\frac{1+a}{\sqrt{a(1+\theta)}}\sqrt{L/\eta}=X^2$；$m=e_a-3e_b$ 的系数绝对值至多 $3\le K+1$，所以 $\varepsilon_F\le\delta$。

**定理 11。** 先证 $S_p<s_p:=2(1-p^{-2})^2$。令 $f(u)=\cos u-\cos pu$，则 $S_p=\max_{[0,\pi]}|f|$。$p$ 为奇数时 $f(\pi-u)=-f(u)$，所以只需看 $u\in[0,\frac\pi2]$。这时 $-f\le1-\cos u\le1<s_p$。若 $\cos u<s_p-1$，则 $f\le1+\cos u<s_p$。若 $\cos u\ge s_p-1=1-\frac4{p^2}+\frac2{p^4}$，则 $2\sin^2\frac u2\le\frac4{p^2}$，$u\le2\arcsin(\sqrt2/p)$，$pu\le\Psi_p:=2p\arcsin(\sqrt2/p)$。$\arcsin(y)/y$ 在 $(0,1]$ 上递增，所以 $\Psi_p$ 随 $p$ 递减；$p\ge11$ 时 $\Psi_p\le\Psi_{11}=2.83628<\pi$，$\cos$ 在 $[0,\Psi_{11}]$ 上递减，故 $f\le1-\cos\Psi_{11}=1.95375<s_{11}=1.96708\le s_p$。$p=3,5,7,9$ 时，程序用精确的 Sturm 计数验证 $s_p\mp(T_p(x)-x)$ 在 $[-1,1]$ 上没有根，且在 $0$ 处为正。$S_p<s_p$ 与 $C_p>\frac12$ 等价。

再证下界。对一对 $(\gamma,p\gamma)$，令 $c=L/(p^4\gamma^4-g^4)$、$\eta_\gamma=cS_p/2$，比较 $(1-c)\delta_g+c\delta_{p\gamma}$ 与 $(1-c)\delta_g+c\delta_\gamma$。$p\gamma\ge23$ 时两律合规。对一切实数 $t$，$|\cos tp\gamma-\cos t\gamma|=|T_p(\cos t\gamma)-\cos t\gamma|\le S_p$，所以全部读数相差至多 $2\eta_\gamma$。方差之差为 $c(1-c)(p-1)\gamma((p+1)\gamma-2g)$，其一半除以 $\sqrt{\eta_\gamma}$ 等于 $\frac12(1-c)(p-1)((p+1)-2g/\gamma)\gamma^2\sqrt c\sqrt{2/S_p}$，在 $\gamma\to\infty$ 时趋于 $\frac12(1-p^{-2})\sqrt{2/S_p}\sqrt L=C_p\sqrt L$，因为 $\gamma^2\sqrt c\to\sqrt L/p^2$。$\eta_\gamma\to0$，所以 $c_+\ge C_p\sqrt L$。偶数 $p$：$T_p(-1)-(-1)=2$，$S_p=2$，构造给出 $\frac12(1-p^{-2})$。$p=3$ 时 $S_3=S$，$C_3=\frac49\sqrt{2/S}=J^*$，就是定理 6 (ii)。

**定理 12。** 假设使每个 $\eta$ 都满足 $(\mathrm H_\eta)$。正弦核是平方模除以正数，所以非负、实、偶，系数为 $k_m=\sum_r\sigma_r\sigma_{r+|m|}/\sum_r\sigma_r^2>0$，$k_0=1$，$s=(\sum_r\sigma_r)^2/\sum_r\sigma_r^2=2\cot^2(\pi/(2K+4))/(K+2)$。记 $\omega=\pi/(K+2)$。$\sum_{r=1}^{K+1}\sin^2r\omega=\frac{K+2}2$。$\sum_{r=1}^K\sin r\omega\sin(r+1)\omega=\frac12\bigl(K\cos\omega-\sum_{r=1}^K\cos(2r+1)\omega\bigr)$，而 $\sum_{r=0}^{K+1}\cos(2r+1)\omega=\operatorname{Re}\,e^{i\omega}\frac{e^{2i(K+2)\omega}-1}{e^{2i\omega}-1}=0$，首末两项之和为 $2\cos\omega$，所以 $\sum_{r=1}^K\cos(2r+1)\omega=-2\cos\omega$，$a=k_1=\cos\omega$。固定 $\theta\in(0,1]$，对 $\eta\le a/(2(1+\theta))$ 用定理 9 (b)；$N$ 不受限制，所以 $\inf_NR(N,H,\eta)\le\frac12\sqrt{(1+\theta)\sec\omega}\,\sqrt{L\eta}+O(\eta^{3/4})$。除以 $\sqrt\eta$ 取上极限，再令 $\theta\to0$ 即得。Fejér 核相应地给出 $\frac12\sqrt{(K+1)/K}$。$\sec\frac\pi{K+2}$ 随 $K$ 递减，所以门槛由 $K=11,12$ 两处的数值决定，见程序。

与定理 11 一致：$K=12$ 时假设排除了 $p\le13$ 的 $p:1$ 对，程序核对 $15\le p\le51$ 的奇数 $p$ 都有 $C_p<\frac12\sqrt{\sec\frac\pi{14}}$。

**说明（近似纵标）。** 估计要用 $F$ 中纵标的值。若只知 $|\tilde\gamma-\gamma|\le\tau$，用 $\tilde\gamma$ 算 $Q_j$，则 $|Q(jh\tilde\gamma)-Q(jh\gamma)|\le s^nK\,nT\tau$，两个平均各多出这么多。把第三步的条件改成 $\epsilon_*\le\theta\eta/6$ 与 $s^nKnT\tau\le\theta\eta/6$，结论不变。目标相位也用 $\tilde\gamma$ 计算时，界里另加 $(2X+\tau)\tau$。所需精度约为 $2n\log_2s+\log_2(1/\varepsilon_F)$ 位，可由零点的球算术隔离提供。

## 复核

另一位读者逐步重推了定理 9 (a) 的四步（截断恒等式与 $\beta\le1/(8\lambda)$、高处纵标的两条不等式、核平均的几何级数估计、合并与 $\lambda$ 的选取）、定理 9 (b) 的常数 $540.28$ 与 $5.883$、定理 10 的两律比较与 $S=8/(3\sqrt3)$、定理 11 的下界常数 $C_p$ 以及定理 12 中正弦核的 $a$ 与 $s$。又另写程序在实际纵标上检验定理 9 (a)：$\eta=0.1$、$K=2$（$n=4$，$\varepsilon_F=0.012845$，$N\approx1.03\times10^8$）与 $\eta=0.05$、$K=1$（$n=5$，$\varepsilon_F=0.0053365$），第四步的逐点不等式在前 $120$ 个纵标上都成立，误差预算不超过定理的界；$C_3,C_5,C_7,C_9$ 与 $K=11,12$ 两处的常数用网格重算，与文中数值相符。重跑复算程序，$37$ 项全部 `[ok]`，$30$ s。没有复核的部分：定理 10 推论里的渐近展开只读过；定理 11 中 $p\ge11$ 的球算术不等式与 $p\le9$ 的 Sturm 计数、D 组的纵标隔离都只靠程序。

## 没有做成的与剩下的问题

1. **关系秩 $r>0$ 时的显式估计没有做成。** 卡在这里：若 $F$ 的某个子集 $F_0$ 上有小系数关系，$\varepsilon_F=0$，第三步的几何级数估计失效，乘积核的平均只能落在轨道闭包 $C_{F_0}$（满足全部关系的相位构成的子环面）上。对照 E2 显示了后果：高度 $(g,3g)$ 上的目标相位 $(\pi/3,\pi/3)$ 不满足 $3\cdot\frac\pi3\equiv\frac\pi3$，乘积核平均与目标差 $0.144$，$N$ 增大十倍不变。$\eta\to0$ 时 $F_0$ 上的目标值 $\cos\varphi_\gamma$ 都趋于 $-1$，而相位 $(\pi,\ldots,\pi)$ 未必在 $C_{F_0}$ 上：关系 $\gamma_c=\gamma_a+\gamma_b$ 使 $\cos$ 在三处不能同时接近 $-1$。所以非负权做不到，可行的路线是取权 $-\rho_j$：核在 $F_0$ 上的相位放在 $0$（它总在 $C_{F_0}$ 上），在 $F\setminus F_0$ 上放在 $\varphi_\gamma+\pi$，权的绝对值之和仍为 $1$，噪声放大不变；$F_0$ 上的偏差再用点质量的线性估计修正。要完成这条路线还缺三个定量结论：乘积核限制在 $C_{F_0}$ 上时一阶平均趋于 $a$ 的速度；$F\setminus F_0$ 上对 $\Lambda$ 以外的整数向量的 Weyl 和下界；点质量估计对其他纵标的泄漏的一致控制。修正系数含 $\beta$ 与上述一阶平均之差的乘积，只有这三项都定量成立，误差才是 $(\frac12+o(1))\sqrt{L\eta}$。这些都没有写完，所以秩 $r>0$ 时能证的最强陈述仍是定理 6 (i)（非显式），另有定理 12（只需排除小系数关系，常数略大于 $\frac12\sqrt L$）。
2. **读数时刻的真实增长未定。** 上界（定理 9 (c)）$\log T=n\log(K+1)+\log(1/\varepsilon_F)+O(\log(K/\eta))$，$n\asymp\eta^{-1/4}\log(1/\eta)$；抽屉原理使它至少是 $\exp((2+o(1))n\log K)$。下界只有定理 10 的 $T\gtrsim1/\delta_\xi(\eta)$ 与定理 8 (i) 的 $T\ge\eta^{o(1)}$。在实际纵标上算，$\eta=10^{-6},10^{-8}$ 时定理 10 给不出正的下界：$g$ 带来的 $O(1/a)$ 修正大于窗口的相对宽度 $\kappa_\varepsilon/2\le1.3\%$。$\eta=10^{-12}$、误差 $0.501\sqrt{L\eta}$ 时下界是 $T\ge2.609$（纵标对 $\gamma_{3718},\gamma_{13373}$，$|a-3b|=0.006664$）。而 $\eta=10^{-8}$、$K=10$ 时，定理 9 所需的 $\log_{10}T$ 已不小于 $2973$（见“运行”中的表）。指数因子 $s^n$ 是否必要，是否存在读数时刻只随 $1/\eta$ 多项式增长的估计，都不知道。
3. **步长。** 定理 9 用 $h\le\pi/((K+1)S_F)$，约为 $\eta^{1/2}/(K\log(1/\eta))$，这是证明的需要，不是已知的必要条件。问题框里的问题“实际纵标是否也迫使 $h=O(\eta^{1/4})$”仍然开放：定理 8 (ii) 的论证把质量放在 $g+2\pi m/h$，那不一定是纵标。
4. **无条件的首项常数**仍只知道 $\frac12\sqrt L\le c_-\le c_+\le J^*\sqrt L$。定理 11 说明：要证 $c_+=\frac12\sqrt L$，至少要排除每个奇数比 $p$ 的无穷多对纵标；定理 12 说明：排除系数不超过 $13$ 的全部关系就足以把 $c_+$ 压到 $J^*\sqrt L$ 以下。三个以上纵标的关系（例如 $\gamma_c=\gamma_a+\gamma_b$）在无穷多处出现时是否也抬高 $c_+$，没有分析。
5. 定理 9 的 $T$、$N$ 依赖 $\varepsilon_F$，而 $\varepsilon_F$ 没有已知的无条件下界；据我们所知，连“没有纵标对满足 $\gamma'=3\gamma$”也没有被证明（这一句没有查文献核对）。

## 运行

```sh
python3 -B experiments/ch39-omega-research/replay/cosine-variance-explicit-estimator-check.py
```

需要 Python 3、sympy、numpy、scipy 与 python-flint 0.9.0，不读任何文件，单核约半分钟。输出每项一行 `[ok]` 或 `[FAIL]`，全部通过时末行为 `RESULT: as stated`，否则以退出码 $1$ 结束。各组检查：

- A：定理 9 证明中的恒等式（sympy 精确化简）：截断恒等式、$\beta$ 的表达式、高处纵标的两条不等式、$\lambda$ 的选取与最优性、常数与 $X^2$ 的化简、Fejér 核与正弦核的系数（正弦核用 128 位球算术，$K\le60$）、两律方差差的公式、均值步长的最优化；乘积核的 Fourier 系数用网格 FFT 做浮点抽查。
- B：常数的球算术值，以及定理 12 中 $K\ge12$（正弦核）与 $K\ge38$（Fejér 核）的门槛。
- C：定理 11：$p=3,5,7,9$ 的精确 Sturm 计数，$p\ge11$ 的球算术不等式，$C_p$ 的数值，以及与定理 12 的一致性。
- D：用 flint 隔离前 $1500$ 个纵标，严格计数 $n$，算定理 9 的规模；再按编号取高处纵标，算定理 10 的下界。结果见下面两段。
- E：在 $\gamma_1,\gamma_2,\gamma_3$ 上取 $K=3$，浮点核验第三步的平均估计（$\varepsilon_F=0.3601$，$N=855489$，偏差 $3.0\times10^{-5}$，界 $0.105$）。
- G：定理 9 (a) 的整体检验（浮点）。$\eta=0.1$、Fejér 核 $K=2$、$\theta=\frac12$ 时 $F=\{\gamma_1,\ldots,\gamma_4\}$，$\varepsilon_F\ge0.01285$，$N=102825206$。$\psi$ 用几何级数的闭式求和算出，并在两个纵标上与逐项求和对照（相差 $1.3\times10^{-12}$）。第四步的逐点不等式在前 $1500$ 个纵标上成立。对支撑在前 $1500$ 个纵标上的合规律与最坏的报告误差，用线性规划求得估计的最坏误差 $25.18$，不超过定理的界 $43.56$。
- 必须失败的对照：E2（有精确关系时核平均不收敛到目标：在高度 $(g,3g)$ 上偏差 $0.144$，$N$ 增大十倍不变）；F1（$M$ 去掉 $\lambda g^4$ 后截断不等式在 $x=1/(2\lambda)$ 处不成立）；F2（$X^2$ 取 $1/(2\lambda)$ 或 $1/(4\lambda)$ 时高处的两条不等式之一不成立）；F3（去掉 $1/a$ 的阻尼后，$\eta=10^{-6}$、$K=10$ 时估计在 $\delta_g$ 上偏移至少 $3785$，远超定理的界 $0.101$）；G2（$\eta=0.03$、$K=2$ 时，去掉 $1/a$ 的估计在 $\delta_g$ 上的最坏误差 $44.98$ 超过界 $23.86$，原估计为 $16.02$）；C3（偶数比的对不抬高常数）。对照输出 `[ok]` 表示变异确实被测出。

定理 9 的规模（Fejér 核，$K=10$，$\theta=1/K$）。$n$ 是严格计数；$\log_{10}T$ 等于第五列加 $\log_{10}(1/\varepsilon_F)$；末列用抽屉原理的 $\varepsilon_F\le(K+1)S_F/((K+2)^n-1)$，是本方法所需 $\log_{10}T$ 的下界，不是必要条件。

| $\eta$ | $X$ | $n$ | $S_F$ | $\log_{10}\bigl(3\pi K(K+1)^n/\eta\bigr)$ | 末列 |
| --- | --- | --- | --- | --- | --- |
| $10^{-4}$ | $187.2575$ | $73$ | $8220.197$ | $81.996$ | $155.820$ |
| $10^{-6}$ | $592.1602$ | $335$ | $112863.4$ | $356.841$ | $712.273$ |
| $10^{-8}$ | $1872.575$ | $1401$ | $1450650$ | $1468.97$ | $2973.70$ |

定理 10 的下界（$b$ 取离 $a/3$ 最近的纵标）。$\eta=10^{-6},10^{-8}$ 时窗口内没有给出正下界的纵标对。$\eta=10^{-10}$ 时：误差 $0.501\sqrt{L\eta}$ 要求 $T\ge0.2253$（$\gamma_{933},\gamma_{3499}$，$|a-3b|=0.07031$），误差 $0.503\sqrt{L\eta}$ 要求 $T\ge0.02356$（$\gamma_{931},\gamma_{3492}$）。$\eta=10^{-12}$ 时两者分别要求 $T\ge2.609$ 与 $T\ge1.680$，都来自 $\gamma_{3718},\gamma_{13373}$，$|a-3b|=0.006664$。
