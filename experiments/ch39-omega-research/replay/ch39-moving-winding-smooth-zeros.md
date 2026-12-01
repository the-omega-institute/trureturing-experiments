# 同一目录的增长绕数下，真实零点与光滑中点的 Wilson 读数

令 $\gamma_n$ 为按解析重数排列的全部正非平凡零点纵坐标。令 $g(x)$ 为上升支上满足 $1+\vartheta(g(x))/\pi=x-\tfrac12$ 的光滑逆计数，$g_n=g(n)$。取原双钟 $\omega=(\theta_{724}-\theta_{244},\theta_{804}-\theta_{244})$，其中 $\theta_d=\arccos(1-d/1734)$。在 $\mathbb T^2=(\mathbb R/\mathbb Z)^2$ 上以周为单位，记 $v=\omega/(2\pi)$、$x_n=vg_n$、$y_n=v\gamma_n$。相位均取模 $\mathbb Z^2$。编号沿用计重的全零点目录。

固定原 $13^4$ 周期格、闭合五链、单位色链和 Wilson 质量 $139/40$。以 $S(x)=G^{-1}+K(x)$ 表示原 1036 阶 Schur 块。可逆时读 $F(x)=n_-(S(x))-518$，此即完整 Wilson 核的净指数。固定任意有限非空整数倍角集合 $J\subset\mathbb Z\setminus\{0\}$，例如 $J=\{1,2,3,4\}$。记 $R(z)=(F(kz))_{k\in J}$。若任一所需核奇异，把该编号计为例外，故下式还上界任何在奇异点另设标签后的分歧比例。[原核和 Schur 公式](ch39-free-torus-magnetic-cover.md#完整核schur-块与闭盒证书)

令 $H(N)\ge1$ 为任意实值截止，取其中的有号整数绕数。记

$$
D_J(N,h)=\frac1N\#\{n\le N:\ R(hx_n)\ \text{或}\ R(hy_n)\ \text{未定义，或两读数不同}\}.
$$

若 $H(N)=o(\log N/\sqrt{\log\log N})$，则无条件地有

$$
\lim_{N\to\infty}\max_{1\le |h|\le H(N)}D_J(N,h)=0. \tag{1}
$$

精确量词是先固定 $J$ 和函数 $H$。每给 $\varepsilon>0$，存在 $N_0(J,H,\varepsilon)$，使每个 $N\ge N_0$ 和范围内每个整数 $h$ 都有 $D_J(N,h)<\varepsilon$。可看完整目录后才为整批选一个 $h$。若需要同时核对未绕的规范端，可以加上任一固定、边界 Haar 零测的原角事件 $E$ 的标签，例如已有几何证明的固定参考塔高能有根判定。其额外分歧比例用同一论证取 $h=1$ 并把奇异集换成 $\partial E$。因此，对指标和这一规范标签的任何固定逻辑组合，结论也成立。原第 39 章四问仍开放。[高能窗边界](ch39-actual-smooth-gauge-disagreement-rate.md)

## 平滑双钟的统一等分布

固定测试字符 $m\in\mathbb Z^2\setminus\{0\}$，设 $a=m\cdot\omega$。原三条弦的代数转子分属不同虚二次域，字符分离给出 $a\ne0$。逆计数的导数在 $t\to\infty$ 时满足

$$
g'(t)\sim\frac{2\pi}{\log t},\qquad
g''(t)\sim-\frac{2\pi}{t(\log t)^2}.
$$

这两式可直接取已有逆计数导数展开的前两阶，常数平移不影响首项。[字符分离与逆计数导数](ch39-dilated-zero-phase-independence.md)

对 $n\ge\lceil\sqrt N\rceil$，相邻辐度增量 $\Delta_n=ha(g(n+1)-g(n))$ 同号、单调，且 $|\Delta_n|\asymp_m |h|/\log N$。若 $H=o(\log N)$，则所有这些增量最终都满足 $|\Delta_n|<\pi$。设 $z_n=e^{iha g(n)}$、$b_n=(e^{i\Delta_n}-1)^{-1}$。由 $z_n=b_n(z_{n+1}-z_n)$ 作离散分部求和。$b_n=-\tfrac12-\tfrac i2\cot(\Delta_n/2)$ 的实部固定、虚部单调，端点模和总变差均为 $O_m(\log N/|h|)$。有限前缀按项取绝对值，得到

$$
\frac1N\left|\sum_{n\le N}e^{iha g(n)}\right|
\ll_m N^{-1/2}+\frac{\log N}{N|h|}. \tag{2}
$$

还可允许任意固定 $c>0$ 下的 $1\le|h|\le c\log N$。当增量可接近 $2\pi$ 的整数倍时，用二阶导数估计。将 $\sqrt N$ 到 $N$ 按从 $N$ 向下的二倍区间分段，记一段为 $[X,2X]$ 或其截段。对以周为单位的相位函数 $f(t)=ha g(t)/(2\pi)$，在这一段上 $|f''|\asymp_m\lambda_X=|h|/(X(\log X)^2)$。van der Corput 二阶估计给这段的字符和绝对值至多 $O_m(X\sqrt{\lambda_X}+\lambda_X^{-1/2})$。各段 $\log X\asymp\log N$，且 $\sqrt X$ 的和为 $O(\sqrt N)$，故

$$
\frac1N\left|\sum_{n\le N}e^{iha g(n)}\right|
\ll_m N^{-1/2}+\frac{1}{\sqrt N}
\left(\frac{\sqrt{|h|}}{\log N}+\frac{\log N}{\sqrt{|h|}}\right).
\tag{3}
$$

这给所述 $c\log N$ 窗口内逐字符统一的 $O_{m,c}(\log N/\sqrt N)$ 上界。对每个固定连续函数 $\phi$，先在紧环面上一致逼近为有限三角多项式，再用 (2) 或 (3)，即得

$$
\lim_{N\to\infty}\sup_{1\le |h|\le c\log N}
\left|\frac1N\sum_{n\le N}\phi(hx_n)-\int\phi\,d\mu\right|=0 ,
$$

其中 $\mu$ 为归一 Haar 测度。字符和中的常数可以依赖 $m$，近似多项式在取 $N\to\infty$ 前固定。这一结论也适用于每个固定边界零测集合的指示函数。

## 固定奇异集和高度均方

改边的整数地址 $(p,q)$ 给出单项式 $e^{2\pi i(px_1+qx_2)}$ 及其共轭。故 $P(z)=\det S(z)$ 是有限 Laurent 多项式在单位环面上的限制。$K(0)=0$ 且自由 Schur 块 $G^{-1}$ 可逆，所以 $P(0)\ne0$。对每个固定 $k$，$P(kz)$ 在 $z=0$ 也非零。一个非零二元 Laurent 多项式的单位环面零集为 Haar 零测。将其看作第二变量的 Laurent 多项式，选一个非零的第一变量系数。除该系数在单位圆上的有限零点之外，第二变量的根也只有有限个。Fubini 定理完成证明。因此

$$
B_J=\bigcup_{k\in J}\{z:\det S(kz)=0\}
$$

是固定的闭 Haar 零集，与 $h$、$N$ 无关。惯性在可逆域的每条连续路径上恒定。令 $B_J^{[\delta]}$ 为按环面最大范数距离定义的闭 $\delta$ 邻域。若 $hx_n$ 在 $B_J^{[\delta]}$ 外且 $|h|\|v\|_\infty|\gamma_n-g_n|\le\delta$，则连接两相位的高度直线路径投影到环面后始终离开 $B_J$。两个端点都可逆，全部读数相同。因此

$$
D_J(N,h)\le
\frac1N\#\{n\le N:hx_n\in B_J^{[\delta]}\}
+\frac{\|v\|_\infty^2 H(N)^2}{\delta^2}
  \frac1N\sum_{n\le N}|\gamma_n-g_n|^2. \tag{4}
$$

对固定 $\delta>0$，用连续函数
$\phi_\delta(z)=\max(0,1-\operatorname{dist}_\infty(z,B_J^{[\delta]})/\delta)$
盖住闭罩的指示函数。其积分至多 $\mu(B_J^{[2\delta]})$。统一 Weyl 估计给 (4) 第一项的上极限这一上界。若奇异集为空，可直接取第一项为零。已有同编号无条件均方首项为 $2\log\log N/(\log N)^2$，使第二项在指定增长窗口内对固定 $\delta$ 一致趋零。最后让 $\delta\downarrow0$，闭罩的测度趋零，得到 (1)。这也覆盖任一端点奇异和多重零点跨越目录截尾的情形。[同编号均方及截尾](ch39-gram-scale-height-variance.md)

## 高度替换的尺度与逐号选绕数

令 $r_N=\sqrt{\log\log N}/\log N$。在未取模的最大范数中，共同绕数 $h$ 造成的两相位差均方根为 $(\sqrt 2+o(1))|h|\|v\|_\infty r_N$，误差项只来自同一个高度均方公式。对 $h=\lfloor c\log N\rfloor$，该均方根按 $\sqrt{\log\log N}$ 增长。

在临界阶 $h\asymp 1/r_N$，还可以用已有的无条件四阶矩证明一部分目录项的**取模相位**确实相隔固定正距离。令 $Y_n=(\gamma_n-g_n)/r_N$，用 $\mathbb E_N$ 记前 $N$ 项的均值。已知 $\mathbb E_N Y_n^2\to2$ 且 $\mathbb E_N Y_n^4\le C$，某个固定 $C$ 对充分大的 $N$ 成立。充分大时 $\mathbb E_N(Y_n^2\mathbf 1_{|Y_n|\ge1})\ge 1/2$，Cauchy–Schwarz 给 $\mathbb P_N(|Y_n|\ge1)\ge1/(4C)$。选固定 $B>1$ 使 $C/B^4<1/(8C)$，于是 $1\le|Y_n|\le B$ 的比例至少 $1/(8C)$。取 $a>0$ 满足 $a\|v\|_\infty B<1/4$，设 $h_N=\lfloor a/r_N\rfloor$。充分大时 $a/2\le h_Nr_N\le a$。在这批编号上两角差的绝对值均小于 $1/4$ 周，故其取模距离等于未取模距离，且至少为 $a\|v\|_\infty/2$。结论只涉及相位距离。临界窗的原 Wilson 标签分歧比例仍待判定。[同编号矩上界，取四阶](ch39-actual-smooth-gauge-disagreement-rate.md)

在 (1) 中最大值在目录平均之外。若每个编号都事后选 $h_n$，则所算的是

$$
\frac1N\sum_{n\le N}\max_{1\le|h|\le H(N)}
{\bf1}_{\{\text{第 }n\text{ 项在 }h\text{ 下例外或分歧}\}}.
$$

此时奇异集的闭罩条件变成「至少一个 $h$ 命中」，需要控制所有这些命中的并集。固定有限绕数可以逐列相加。下面的有理角例表明，增长绕数下每列很少分歧与每行都有分歧可以同时发生。

## 截止 75 的有限复算

对原 Wilson 核，直接复用四条固定 Arb 合同。九个素数 $2,3,5,7,11,13,17,19,23$ 和截至 26 项的有限式重算切口计数 $(34,35,35,36)$，并认证第 35、36 枚简单零点的 $2^{-36}$ 高度格。将第 36 枚整格传入合同，在共同 $h=75$ 下实际四项指数为 $(3,3,0,1)$。另用原逆计数对 $g_{36}$ 作 80 次二分，并将其整高度球的 $150$ 倍角送入原 1036 阶 Arb 合同。第二项正负惯性各为 $518$，所以该项指数为 $0$，两边完整 Wilson 核均有严格正隙。由此 $J=\{1,2,3,4\}$ 时，$D_J(36,75)\ge1/36$。这条下界已足够记录截止内的一个严格分歧。对联合标签「有规范根且前两项净三」，实际侧的原角盒给出全强度规范根，光滑侧则因第二项为零被排除。[九素数切口和传递界](ch39-nine-primes-zero35-zero36.md) · [规范根证书](ch39-all-strength-gauge-root-continuation.md) · [光滑逆计数与同核对照](ch39-zero36-prime-smooth-winding.md)

另取单钟硬阈值 $\ell(t)=\mathbf 1_{\{t\bmod1<1/2\}}$。对每个奇数 $q\in(H/2,H]$，取一行 $(1/q+\epsilon,1/q-\epsilon)$，其中 $\epsilon=1/(4H^2)$。当 $q$ 不整除 $h$ 时，$h/q$ 到整数或半整数的距离至少 $1/(2q)$，而 $|h|\epsilon\le1/(4H)$。因此两端得到相同标签。当 $q$ 整除 $h$ 时，范围 $1\le |h|\le H$ 中只能有 $h=\pm q$，两端恰在整数两侧，标签不同。取 $H=75$ 时共有 19 行。共同绕数的最大分歧比例为 $1/19$，逐行最大值的平均为 $1$。所用标签为独立的有理角示例，原核的有限证书单列如上。

在 early-creek 工作树根目录执行下列命令。程序固定现有源码和合同的摘要，复用九素数证书与原 Schur 实现，按一线程运行 Arb 和 BLAS。已有合同的路径作为唯一位置参数传入。[复算脚本](ch39-moving-winding-smooth-zeros.py)

~~~sh
python3 -B \
  .cache/ch39-experiments-public/experiments/ch39-omega-research/replay/ch39-moving-winding-smooth-zeros.py \
  .cache/ch39-sshx30-1796064143087/zero36-minimum-independent-arb-prefix.jsonl
~~~
