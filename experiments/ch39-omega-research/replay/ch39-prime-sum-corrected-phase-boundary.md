# 素数和修正后的原壳双钟边界管

令 $T$ 充分大，$Q=\log T$、$L=\log Q$、$Y=T^{1/L^2}$，对这一高度带统一使用同一个 $Y$。取黎曼–西格尔平滑计数 $M(t)=1+\vartheta(t)/\pi$，在上升支令 $M(g_n)=n-\tfrac12$。定义
$$
P_Y(t)=\sum_{p\le Y}\frac{\sin(t\log p)}{\sqrt p},
\qquad h(t)=t+\frac{P_Y(t)}{\pi M'(t)},
\qquad H_n=h(g_n).
$$
原壳双钟用 $\omega=(\theta_{724}-\theta_{244},\theta_{804}-\theta_{244})$，其中 $\theta_d=\arccos(1-d/1734)$。写 $x(t)=\omega t/(2\pi)\bmod\mathbb Z^2$，环面距离取坐标圆周距离的最大值。所有编号平均 $\langle\cdot\rangle_T$ 都只取 $T\le g_n\le 2T$。编号数 $N_T=M(2T)-M(T)+O(1)\asymp TQ$。[公开模型的原壳钟](ch39-零点与标准模型规范群积分.md) · [高能闭窗与编号约定](ch39-gram-scale-height-variance.md)

对固定全局次解析事件 $E\subset\mathbb T^2$，有统一估计
$$
\left\langle\mathbf 1_{\{\operatorname{dist}(x(H_n),\partial E)\le\eta\}}\right\rangle_T
\ll_E \eta+Q^{-1}\qquad(0\le\eta\le 1).
\tag{1}
$$
特别地，$Q^{-1}\le\eta\le 1$ 时右边为 $O_E(\eta)$。该结论也适用于任何边界可用有限条可求长弧与有限个点覆盖的固定事件。高能闭窗的三支规范交点事件，以及同窗唯一交点且 $J>0.49196$ 的联合事件，使用公开原壳模型的固定参考塔。公开模型的全域正流证书将有限个活动计数的解析流限制在紧正盒上。有限阈值排序、闭参数窗内的存在或唯一量化，以及可逆 Wilson 核上的谱投影与迹条件都在 $\mathbb R_{\mathrm{an}}$ 中可定义。即便排除奇异核，相应定义域仍可定义。因此这两个事件都满足 (1) 的几何前提。边界管证明只用固定事件、平滑中点与素数。参考塔是事件自身的固定模型参数。[原窗、全域正流和联合事件的定义](ch39-global-gauge-yukawa-natural-density.md)

## 素数多项式的导数高矩

以下固定长度常数 $K\ge 2$，在 $I=[T-K,2T+K]$ 上工作。稍后的均方比较可以按需要取更大的固定 $K$。此处 $M'(t)=\tfrac1{2\pi}\log(t/(2\pi))+O(T^{-2})\asymp Q$，$M''(t)=O(1/T)$，由黎曼–西格尔函数的 Stirling 展开及其导数得出。

设 $D(t)=\sum_{p\le Z}a_p p^{it}$。将 $D^j$ 写成 $\sum_{m\le X}b_m m^{it}$，取 $X=Z^j$。同一乘积的有序素数组至多有 $j!$ 个，因此 Cauchy–Schwarz 给出 $\sum_m|b_m|^2\le j!(\sum_p |a_p|^2)^j$。异指标 $u,v\le X$ 满足 $|\log(u/v)|\ge X^{-1}$。积分异频的绝对值至多 $2X$，且 $(\sum_m|b_m|)^2\le X\sum_m|b_m|^2$。所以
$$
\int_I |D(t)|^{2j}\,dt
\le (|I|+2X^2)j!\left(\sum_{p\le Z}|a_p|^2\right)^j .
\tag{2}
$$
该系数界对增长的整数 $j$ 仍成立。记 $A_1(z)=\sum_{p\le z}(\log p)/p$。由
$\sum_{p\le z}\lfloor z/p\rfloor\log p\le\log(\lfloor z\rfloor!)$
及 $\lfloor z/p\rfloor\ge z/(2p)$，得 $A_1(z)\le 2\log z$。于是
$\sum_{p\le Y}(\log p)^2/p\le 2(\log Y)^2$。$P'_Y$ 是系数 $a_p=(\log p)/\sqrt p$ 的复和实部。取 $k=\lfloor L^2/10\rfloor$，则 $X=Y^k\le T^{1/10}$，$X^2\le T^{1/5}$，且
$$
\frac1T\int_I (|P'_Y(t)|/Q)^{2k}\,dt
\le 4k!\left(\frac{2}{L^4}\right)^k
\le 4\left(\frac{2k}{L^4}\right)^k .
\tag{3}
$$
$\lvert P_Y\rvert\le 2\sqrt Y$，直接求导得到
$$
h'-1=\frac{P'_Y}{\pi M'}-\frac{P_Y M''}{\pi(M')^2}.
$$
第二项一致为 $O(\sqrt Y/(TQ^2))$。结合 (3) 与初等幂矩不等式，某个绝对常数 $C_1$ 使 $T^{-1}\int_I |h'-1|^{2k}\le (C_1/L)^{2k}$。写 $W=\{t\in I:|h'-1|>1/2\}$。在 $W$ 上，$1+|h'|\le 2+|h'-1|\le 3\cdot 2^{2k}|h'-1|^{2k}$。对每个固定 $A>0$，
$$
\int_W (1+|h'|)\,dt \ll_A TQ^{-A}.
\tag{4}
$$
因为 $Q=e^L$ 而 $k\asymp L^2$，这里即便乘上固定次幂的 $L$ 也可吸收到任意 $Q^{-A}$。证明只用一阶导数 $h'$。

## 原壳的连续直线流

在虚二次域的复合域中写 $\alpha_d=e^{i\theta_d}=(1734-d+\sqrt{-d(3468-d)})/1734$。对 $d=244,724,804$，三个 $d(3468-d)$ 的无平方因子部分分别是 $2\cdot13\cdot31\cdot61$、$2\cdot7\cdot181$、$2\cdot3\cdot37\cdot67$。每一类有另外两类未含的素因子，所以三个负平方类独立。复合域次数八，可分别将任一 $\alpha_d$ 取逆而固定另外两个。$\alpha_d+\alpha_d^{-1}=2-d/867$ 为非整数有理数，故 $\alpha_d$ 若为单位根将违反代数整数性。

对整数频率 $v=(r,s)\ne0$，令 $\lambda=v\cdot\omega$，$z=e^{i\lambda}=\alpha_{724}^r\alpha_{804}^s\alpha_{244}^{-r-s}$。如果 $z=1$，分别翻转 724 和 804 再相除会使 $\alpha_{724}^{2r}=\alpha_{804}^{2s}=1$，从而 $r=s=0$。若 $\|v\|_\infty\le B$，则 $m=1734^{4B}$ 清掉 $z-1$ 的分母。$m(z-1)$ 的非零整数域范数绝对值至少为一，另外七个共轭各至多 $2m$。得到
$$
|\lambda|\ge |z-1|\ge 2^{-7}1734^{-32B}.
\tag{5}
$$
取 $B=\lfloor Q/1024\rfloor$，由 $\log1734<8$，任意高度区间 $J$ 上有
$T^{-1}|\int_J e^{i\lambda u}\,du|\le 256 T^{-3/4}$，在该非零频带内一致。这里对连续高度用的是原频率本身。[已公开的原壳低频隔离方法](ch39-joint-phase-disagreement-rate.md)

设 $U_\rho=\{x:\operatorname{dist}(x,\partial E)\le\rho\}$。全局次解析边界在二维环面上维数至多一，有限分层后，其一维弧在有限坐标图内可切成两坐标都单调的有限段。故这些弧可求长。每隔至多 $\rho$ 的弧长取一点，再以这些点和孤立边界点为盒心，便能用 $O_E(1/\rho)$ 个边长 $4\rho$ 的盒覆盖 $U_\rho$。对边长 $1/b$ 的盒，取归一到峰值一的 Fejér 核
$$
K_b(x)=b^{-2}\left|\sum_{j=0}^{b-1}e^{2\pi i jx}\right|^2 .
$$
在 $\|x\|_{\mathbb T}\le1/(2b)$ 有 $K_b(x)\ge4/\pi^2$。两个平移核相乘可在常数倍下优控闭盒的示性函数，频带在 $\|v\|_\infty<b$，常数项 $b^{-2}$，系数绝对值总和一。对 $\rho\ge C_0/Q$，选 $b\asymp1/\rho$ 使盒覆盖成立且 $b-1\le B$。当 $|J|\ll T$ 时，盒积分除以 $T$ 至多 $O(\rho^2+T^{-3/4})$。加总得到
$$
\frac{1}{T}|\{u\in J:x(u)\in U_\rho\}|
\ll_E \rho+T^{-3/4}/\rho\ll_E \rho .
\tag{6}
$$
这里 $C_0$ 可取固定绝对常数。对大半径可直接用 $|J|\ll T$。有限分层使用限制解析结构的胞腔分解。[次解析几何参考](https://doi.org/10.1017/CBO9780511525919)

## 从有折返的高度流到编号

对任意 Borel 集 $B_0\subset\mathbb R$，其示性函数的一维原函数 $F(s)=\int_0^s\mathbf 1_{B_0}(u)\,du$ 是 Lipschitz 函数。复合 $F\circ h$ 也是 Lipschitz 的。在 $h'=0$ 的点其导数为零。在 $h'\ne 0$ 的局部 $C^1$ 反函数区间，原函数的零测不可微集的逆像仍是零测集，故链式公式几乎处处有效。若 $I=[a,b]$，即有
$$
\int_I\mathbf 1_{B_0}(h(t))h'(t)\,dt
=\int_{h(a)}^{h(b)}\mathbf 1_{B_0}(u)\,du .
\tag{7}
$$
由于 $|h(t)-t|\ll \sqrt Y/Q=o(T)$，$h(a)<h(b)$，且端点区间长度 $O(T)$。令 $B_0=x^{-1}(U_\rho)$，记 $V=\int_I\mathbf 1_{B_0}(h(t))\,dt$。将 $1-h'$ 的贡献在 $I\setminus W$ 上用 $V/2$ 控制，在 $W$ 上用 (4) 控制。由 (6) 和 (7)，
$$
V\le O_E(T\rho)+\tfrac12 V+O_A(TQ^{-A}).
\tag{8}
$$
因此 $V\ll_E T\rho$ 对 $\rho\ge C_0/Q$ 一致，允许 $h$ 偶尔折返或停滞。

取编号格 $J_n=[M^{-1}(n-1),M^{-1}(n)]$，包含 $g_n$，长度一致为 $\asymp Q^{-1}$，且全部在 $I$ 内。称一格为坏格若 $|J_n|^{-1}\int_{J_n}|h'-1|>1/2$。由 Jensen，每枚坏格消耗至少 $|J_n|2^{-2k}$ 的高矩积分。格内点仅在端点重叠，故坏格数 $\ll_A TQ\cdot Q^{-A}$。其余每格内
$$
|h(t)-H_n|\le |J_n|+\int_{J_n}|h'-1|\le 3|J_n|/2 .
$$
若该格的 $x(H_n)\in U_\eta$，整格的 $x(h(t))$ 都落入 $U_{\eta+C_2/Q}$。取 $\rho=\eta+(C_0+C_2)/Q$，按每格的最小长度计入 (8)，再单独加上坏格比例，即得 (1)。

## 同编号的高度均方

令 $\gamma_n$ 为正非平凡零点的纵坐标，按高度并计重。这一节比较的均方为
$$
\left\langle|\gamma_n-H_n|^2\right\rangle_T
\ll \frac{1+\log L}{Q^2}.
\tag{9}
$$
所需文献输入是 Riemann–von Mangoldt 计数 $A(t)=M(t)+S(t)$（跳点之外），$S(t)=O(\log t)$，以及 Simonič、Trudgian 与 Turnage-Butterbaugh 的定理 5 式 (16)。取固定 $\xi=1/100$、矩阶 $k=1$，其引理 1 无条件提供零点密度输入。式 (16) 对 $X=U^{3\xi}$ 给出
$$
\int_U^{2U}\left|S(t)+P_X(t)/\pi\right|^2dt\ll U .
$$
对 $U=T/2,T,2T$，充分大时 $Y<X$。由 $A_1(z)\le 2\log z$ 分部求和，
$$
\sum_{Y<p\le X}\frac1p \le 2+2\log\frac{\log X}{\log Y}
\ll 1+\log L .
$$
用 (2) 的 $j=1$ 控制 $P_X-P_Y$，因 $X^2=o(T)$，得到
$$
F_0(t)=M(t)-P_Y(t)/\pi,\quad R(t)=A(t)-F_0(t),\qquad
\int_I |R(t)|^2dt\ll T(1+\log L).
\tag{10}
$$
此处 $A$ 取右连续计数。选择 $K$ 足够大，使所有相关编号都满足 $|\gamma_n-g_n|<K/4$。这是计数余项与 $M'\asymp Q$ 的结论，在多重零点处用 $A$ 的左右极限夹住每个编号。可先从计数及上升反演得到 $g_n\sim\gamma_n\sim 2\pi n/\log n$，再在两点间应用均值定理。[文献定理 5、式 (16) 与引理 1](https://arxiv.org/pdf/2010.10675) · [期刊版本](https://doi.org/10.1090/tran/8571)

令 $d_n=|H_n-g_n|$。在 $J_n$ 上对 $|P_Y(g_n)|\le |P_Y(t)|+\int_{J_n}|P'_Y|$ 取 $q=2,4$ 次幂、平均并用 Hölder，得到
$$
\left\langle d_n^q\right\rangle_T
\ll_q \frac{1}{TQ^q}\int_I\bigl(|P_Y|^q+Q^{-q}|P'_Y|^q\bigr)\,dt
\ll_q \frac{L^{q/2}}{Q^q}.
\tag{11}
$$
最后一步用 (2) 的 $j=q/2$，并由 $A_1$ 分部求和得 $\sum_{p\le Y}1/p\ll L$。$d_n>1$ 的均方误差贡献由四阶界控制为 $O(L^2/Q^4)$，因为 $|\gamma_n-H_n|\le K/4+d_n$。

还需在好的编号附近控制 $P_Y$ 的局部变化。对每个半径 $\ell=2^j/Q$，从 $j=0$ 取到首个 $\ell\ge K/2$，考察以 $g_n$ 为中心的 $2\ell$ 长区间。每点进入 $O(1+Q\ell)$ 个这样的区间，且全部在 $I$ 内。设 $u(t)=|P'_Y(t)|/Q$。该半径上若 $u$ 的平均超过 $D/L$，Jensen 与区间重叠界给出这一类编号数 $\ll Q(L/D)^{2k}\int_I u^{2k}$。由 (3)，取足够大的固定 $D$，再加总 $O(L)$ 个半径，坏编号比例 $\ll_A Q^{-A}$。对余下编号，每个 $|t-g_n|\le K/2$ 都有
$$
|P_Y(t)-P_Y(g_n)|\ll (Q/L)(|t-g_n|+Q^{-1}).
\tag{12}
$$
取覆盖这段的最小半径即可。满足 $d_n\le1$ 的坏编号误差有界，其均方贡献 $\ll_A Q^{-A}$。

对同时满足 (12) 和 $d_n\le1$ 的编号，整段 $[\gamma_n,H_n]$（端点按大小排列）在 $|t-g_n|\le K/2$。由定义与 Taylor 公式，
$$
F_0(t)-(n-\tfrac12)= M'(g_n)(t-H_n)
+O\!\left(\frac{Q}{L}(|t-H_n|+d_n+Q^{-1})\right).
$$
因此某个固定大常数 $D_1$ 使 $r_n=D_1(d_n+Q^{-1})/L$ 满足以下性质。在段内且 $|t-H_n|>r_n$ 时，$F_0(t)-(n-\tfrac12)$ 与 $t-H_n$ 同号，绝对值至少 $cQ|t-H_n|$。

若 $H_n<t<\gamma_n$，则 $A(t)\le n-1$。若 $\gamma_n<t<H_n$，则 $A(t)\ge n$。两种情形都使半整数 $n-\tfrac12$ 落在 $A(t)$ 和 $F_0(t)$ 之间，且 $|t-H_n|\ll |R(t)|/Q$。固定 $t$，这样的半整数最多 $|R(t)|+1$ 个。只要至少一个出现，由整数计数和半整数的间隔就有 $|R(t)|\ge1/2$。所以远于各自 $r_n$ 的交叉部分，在固定 $t$ 处满足 $\sum_n 2|t-H_n|\ll |R(t)|^2/Q$。每编号沿端点间积分 $2|t-H_n|$ 得平方误差，距离 $H_n$ 不超过 $r_n$ 的部分至多 $r_n^2$。因此加总并除以 $N_T$，用 (10) 与 (11)，得到
$$
\left\langle|\gamma_n-H_n|^2\right\rangle_T
\ll \frac{1}{TQ^2}\int_I |R(t)|^2\,dt
    +\frac{\left\langle(d_n+Q^{-1})^2\right\rangle_T}{L^2}
    +\frac{L^2}{Q^4}+Q^{-4}
\ll \frac{1+\log L}{Q^2}.
$$
只用真实计数的有序性与跳点两侧关系，允许 $H_n$ 无序及真实纵坐标重复。这里引用解析计数与文献矩估计，无须逐枚读取实际纵坐标。

## 窗口分类失配

如果 $x(H_n)$ 与 $x(\gamma_n)$ 的 $E$ 标签相异，则双钟沿两高度之间的线段遇到边界。因此，要么 $x(H_n)$ 在半径 $O_\omega(\eta)$ 的管内，要么 $|\gamma_n-H_n|>\eta$。用 (1) 和 (9) 分别控制，得到
$$
\left\langle\big|\mathbf 1_E(x(H_n))-\mathbf 1_E(x(\gamma_n))\big|\right\rangle_T
\ll_E \eta+\frac{1+\log L}{Q^2\eta^2},
\qquad Q^{-1}\le\eta\le c_0
\tag{13}
$$
（$c_0>0$ 固定）。取 $\eta=(1+\log L)^{1/3}Q^{-2/3}$，右边同阶。与 $g_n$ 标签比较则可另用 (11)，把 (13) 的分子 $1+\log L$ 换成 $L$。这些界针对固定 $E$ 的二值标签，具体交点的尺度或 J 值需要各自的稳定性估计。

已公开的平滑高度固定偶阶估计给 $O_{E,p}((\sqrt L/Q)^{p/(p+1)})$ 的失配上界。与该族相比，(13) 的优化界相对 $p=2$ 改善了对数因子，固定 $p>2$ 的原上界则有更好的 $Q$ 幂次。这里比较的是上界的渐近量级，实际失配率需要单独证据。文中未标定适用于既有有限高度带的模型常数或起算高度。原四问仍开放。[原有固定偶阶失配估计](ch39-actual-smooth-gauge-disagreement-rate.md)

## 复算

在本目录运行以下命令。

~~~sh
python3 -ISB ch39-prime-sum-corrected-phase-boundary.py
~~~

脚本用整数复核原壳平方类和素数乘积的对角系数，用有理算术复核折返与停滞时的有向积分、编号格转移，以及含重数且预测无序时的交叉积分。全部算例为构造数据。渐近结论由上面的估计给出。
