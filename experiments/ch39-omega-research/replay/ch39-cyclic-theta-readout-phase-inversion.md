# 循环 Serre 行列式的相位反演与零点分布

固定五步环面、循环主极化与阶二 theta 基。把任一四点取值行列式除以它在半周期的值，得到同一个实函数 \(D(t)\)。它在 \(0<t<1/2\) 上处处有 \(D'(t)>0\)，在 \(1/2<t<1\) 上处处有 \(D'(t)<0\)。相位圆上仅有 \(0\) 与 \(1/2\) 两个临界点。任一确切读数给出唯一的折叠相位 \(\tau=\min(t,1-t)\)，从而确定标记五点配置至多差整体反射。对按重数计的实际黎曼零点首钟，读数的 \(p\) 分位数恰为 \(D(p/2)\)。下文给出覆盖整个半周期的书面推导与外向复算。[相位源证书 ff182336f][exception] · [本篇复算](ch39-cyclic-theta-readout-phase-inversion.py)

## 固定的行列式

源秩五模型的度量为 \(G=I_4-\mathbf1\mathbf1^{\mathsf T}/5\)。取 \(v_i=E_i\)（\(i=1,\ldots,4\)）及 \(v_5=-\sum_{i=1}^4E_i\)，点为 \(tv_i\bmod\mathbb Z^4\)。反转物理取向后，用交替形式 \(f=(0,1,-1,0,1,0)\) 的正自对偶分量确定复结构和主极化。辛基为 \((E_1,E_2,E_3,E_3+E_4)\)，周期矩阵 \(\Omega=X+iY\) 由首枚零点证书的标记算法给出。复坐标 \(z=p+\Omega q\) 中，\(p=(u_1,u_2)\)、\(q=(u_3-u_4,u_4)\)。沿每一步保留直线提升 \(u=tv_i\)。[秩五源文][rank-five] · [源复算][rank-five-py] · [固定实验树][tree] · [首枚构造与周期矩阵][first]

对每个 \(\alpha\) 取基截面 \(\theta[\alpha,0](2z\mid 2\Omega)\)，顺序是 \((0,0),(0,1/2),(1/2,0),(1/2,1/2)\)。共同的行乘子为 \(\exp(2\pi i q^{\mathsf T}z)\)，其模长 \(\exp(-2\pi q^{\mathsf T}Yq)\) 与首枚证书相同。设 \(w=n+\alpha\)（\(n\in\mathbb Z^2\)）。相乘后的截面取值为
\[
 S_{\alpha}(p,q)=\sum_{n\in\mathbb Z^2}\exp P_{n,\alpha}(t),\qquad
 P_{n,\alpha}(t)=2\pi i\big[(w+q)^{\mathsf T}\Omega(w+q)+(2w+q)^{\mathsf T}p\big].
\]
记五行 \(r_j=(S_\alpha(tv_{j+1}))_\alpha\)（\(j=0,\ldots,4\)），删去 \(v_i\) 对应的行后按原次序取行列式 \(d_i\)。沿实 \(t\) 定义 \(D(t)=d_i(t)/d_i(1/2)\)。[行乘子与取值分解，§1–2][exception] · [DLMF §21][dlmf]

设 \(\zeta=\exp(2\pi i/5)\)，\(g_m=\sum_{j=0}^4\zeta^{-mj}S_0(tv_{j+1})\)。源证书的循环作用 \(r_{j+1}=r_j M\)、\(M^5=I\) 与半周期的四个非零特征分量给出精确分解
\[
 {\cal M}=\{0,1,2,4\},\qquad
 f_m(t)=\frac{g_m(t)}{g_m(1/2)},\qquad
 D(t)=\prod_{m\in{\cal M}} f_m(t).
\]
这里 \(f_m\) 是函数，\(f\) 是交替形式。四个特征行在半周期各占一个一维特征空间，五阶 Fourier 矩阵相应的四阶余子式都非零，因此各 \(d_i\) 只差固定非零倍数。沿步号的格反射保持 \(G\) 并反转 \(f\)，在截面空间给出反线性同构，使 \(d_1(t)=c\overline{d_1(t)}\) 对实 \(t\) 成立，常数 \(c\) 在取比值时消去。于是 \(D\) 为实。各行解析、偶且一周期，故 \(f_m'(0)=f_m'(1/2)=0\)，同时 \(f_m(0)=0\) 对 \(m\ne0\) 成立，因为零相位的五行完全相同。沿相位圆的整体反射为 \(t\mapsto1-t\)。它来自环面上的 \(-I\)，后者保持标记度量与主极化。[精确分解与实性证明，§2][exception]

原预注册的读数是 \(D_{\rm raw}(t)=\min_i |d_i(t)|\)，仍含每行的模长归一。循环轮换删行子式只带行置换符号和 \(\det M\)，其模长为一。因此 \(|d_i(1/2)|=A\) 为五个子式的共同标尺。因 \(D\ge0\)，有 \(D_{\rm raw}(t)=A D(t)\)。复算将每个半周期行列式的模包围在 \(1.27864806111323477<A<1.27864806111323479\)，并在 \(t=1/4\) 直接用四列和五个子式复核换算。原始读数的分位数乘 \(A\)，在累计分布中则将阈值除以 \(A\)。[预注册的基和读数][holdout] · [本篇复算](ch39-cyclic-theta-readout-phase-inversion.py)

## 半周期上的全区间导数证书

在 \(0\le t\le1/2\) 时，\(p,q\) 的分量绝对值至多 \(1/2\)，两者斜率的分量绝对值至多 1。周期矩阵的区间验证给 \(Y\succ I/2\)、\(\max_{ij}|\Omega_{ij}|<2\)。设 \(m=\max_i|n_i|\ge9\)。有一个 \(|w_i+q_i|\ge m-1\)，故 \(\Re P\le-3(m-1)^2/2\)。逐项微分得到 \(|P'|\le 40\pi(m+1)<150(m+1)\) 及 \(|P''|\le40\pi<126\)。例如 \(P'/(2\pi i)=2q'^{\mathsf T}\Omega(w+q)+q'^{\mathsf T}p+(2w+q)^{\mathsf T}p'\)，三项分别由 \(16(m+1),1,4m+3\) 控制。指数为二次多项式。从零到四阶，导数除以 \(e^P\) 依次为
\[
 1,\ P',\ (P')^2+P'',\ (P')^3+3P'P'',\
 (P')^4+6(P')^2P''+3(P'')^2.
\]
每项及其四阶以内导数都由 \([200(m+1)]^4 e^{-3(m-1)^2/2}\) 控制。四次多项式的上界除以 \((m+1)^4\) 后随 \(m\) 递减，故只须在 \(m=9\) 检查。更低阶上界由同一四阶多项式的绝对系数包住。每层有 \(8m\) 项，相邻层上界之比在 \(m=9\) 最大且小于 \(1/2\)。因此截在 \(|n_i|\le8\) 后，对每行和每阶的总遗漏模长上界为 \(16\cdot9\cdot2000^4 e^{-96}<4.680\times10^{-27}\)。这个可和的界也允许逐项求导。复算把尾界的上端点同时加进复球实、虚两部分的误差半径，取值、微分和除法均保留外向误差。[源截断方案，§3][exception] · [Arb 球算术][arb] · [本篇复算](ch39-cyclic-theta-readout-phase-inversion.py)

以下对复值函数的闭区间求值均指包含该区间全部像的外向复球。取 \(\delta=1/64\)。在 \(0<t\le\delta\)，对 \(m\ne0\) 两次积分 \(f_m''\)，得
\[
 \frac{f_m(t)}{t^2}=\int_0^1(1-s) f_m''(st)\,ds,\qquad
 \frac{f_m'(t)}t=\int_0^1 f_m''(st)\,ds .
\]
用 \(f_m''([0,\delta])/2\) 与 \(f_m''([0,\delta])\) 分别包围它们。对 \(D'\) 的各乘积项取出公因子 \(t^5\)。若导数落在 \(f_0\) 上，余下是 \(t f_0'(t)\prod_{m\ne0}(f_m(t)/t^2)\)。若导数落在 \(f_m\) 上（\(m\ne0\)），余下是 \(f_0(t)(f_m'(t)/t)\prod_{j\notin\{0,m\}}f_j(t)/t^2\)。在靠近半周期的一段直接包围 \(D''\)，再由 \(D'(1/2)=0\) 向左积分。在中段对每个闭子区间 \(I\) 取有理中点 \(s\)，使用
\[
 D'(I)\subset D'(s)+(I-s)D''(I).
\]
二等分只在包围尚不能判为严格正时执行。所有分割点由闭区间覆盖。

| 区间 | 所证量 | 闭子区间数 | 严格界 |
| --- | --- | ---: | ---: |
| \((0,1/64]\) | \(D'(t)/t^5\) | 1 个端点 Taylor 区间 | \(>6000\) |
| \([1/64,31/64]\) | \(D'(t)\) | 47 | \(>2\times10^{-6}\) |
| \([31/64,1/2]\) | \(D''(t)\) | 16 | \(<-44\) |

三个区间给出开半周期处处 \(D'>0\)。另一半由 \(D(1-t)=D(t)\) 得 \(D'<0\)。零相位是六阶零点，半周期是唯一全局极大，\(D(0)=0,\ D(1/2)=1\)。\(D'\) 在零相位有五阶零点，在半周期有一阶零点。对于任意 \(d\in(0,1)\)，有且只有两个圆周原像 \(t=\tau\) 与 \(t=1-\tau\)，其中 \(\tau=(D|_{[0,1/2]})^{-1}(d)\)。端点读数 \(0,1\) 分别只有原像 \(0,1/2\)。给定确切内部读数可在半周期上用有向比较夹住 \(\tau\)。若一次中点比较未定，可在中点两侧取更细的有理试点，只更新能严格判号的一端。复算给 \(D=1/2\) 的 \(\tau\) 在 \((0.3394313534245,0.3394313534255)\)。[本篇复算](ch39-cyclic-theta-readout-phase-inversion.py)

## 计重零点的精确分布

令 \(\gamma_n>0\) 为非平凡零点正纵坐标，按高度递增、按重数计。以周为单位，\(t_n=\{a\gamma_n/(2\pi)\}\)，其中 \(a=\arccos(1-724/1734)-\arccos(1-244/1734)>0\)。原双钟的无条件等分布取第一坐标即可。单钟也可直接用 Hlawka 等分布，频率 \(a\ne0\)。对固定阈值 \(d\in(0,1)\)，\(\{t:D(t)<d\}\) 由零相位两侧长度都是 \(\tau(d)\) 的两段组成，边界只含有限个点。因而其编号自然密度等于总弧长。令 \(F\) 表示这一极限分布的累计函数，则
\[
 F(d)=
 \begin{cases}
 0 & d\le0,\\
 2\,\tau(d) & 0<d<1,\\
 1 & d\ge1,
 \end{cases}
 \qquad
 Q(p)=D(p/2)\quad(0\le p\le1),\qquad
 F'(d)=\frac{2}{D'(\tau(d))}\quad(0<d<1).
\]
分位数端点按连续延拓理解。每个水平集的编号密度为零，所以严格或非严格阈值给同一个 \(F\)。每个可能读数的百分位恰为 \(2\tau\)。边界零密度允许个别编号精确碰到边界，对每枚零点排除 \(t_n=0\) 仍需额外的算术结论。[原双钟的逐字符证明][haar] · [Ford–Zaharescu，§1][ford]

| \(p\) | \(Q(p)\) 约值 |
| ---: | ---: |
| \(1/4\) | \(0.004275757021624329\) |
| \(1/2\) | \(0.153301383560724586\) |
| \(3/4\) | \(0.665625856534150223\) |

低读数端有 \(D(t)=Ct^6+O(t^8)\)。令 \(L_0=f_0(0)\)、\(L_m=f_m''(0)/2\)（\(m\ne0\)），则 \(C=\prod_m L_m\in(1356.2280136121,1356.2280136123)\)。为给 Taylor 余项一个显式界，把 \(f_0(t)\) 与其余三个 \(f_m(t)/t^2\) 都写成 \(L_m+t^2 e_m(t)\)。偶性和积分余项给
\[
 e_0(t)\in f_0''([0,\delta])/2,\qquad e_m(t)\in f_m^{(4)}([0,\delta])/24\quad(m\ne0).
\]
令 \(E_m\) 为这些复球的模长上界，\(U_m=|L_m|+\delta^2 E_m\)。望远镜式乘积估计给 \(|D(t)/t^6-C|\le t^2\sum_m E_m\prod_{j\ne m}U_j\)。复算以同一四阶尾界认证该和小于 \(K=21000\)，并给 \(D(\delta)>1.96\times10^{-8}\)。

取 \(0<\varepsilon\le1.96\times10^{-8}\)，于是 \(\tau=\tau(\varepsilon)<\delta\)。写 \(\varepsilon=\tau^6(C+e)\)，其中 \(|e|\le K\tau^2\)。以 \(C_-=1356.2280136121\) 和 \(\eta=K\delta^2/C_-<1\) 记统一界，则
\[
 \tau^2\le\Big(\frac{\varepsilon}{C_--K\delta^2}\Big)^{1/3},\qquad
 \frac{F(\varepsilon)}{2C^{-1/6}\varepsilon^{1/6}}=(1+e/C)^{-1/6}.
\]
在 \([-\eta,\eta]\) 上对最后一个幂函数求导，把相对误差界化为
\[
 \left|\frac{F(\varepsilon)}{2C^{-1/6}\varepsilon^{1/6}}-1\right|
 \le\frac{K(1-\eta)^{-7/6}}{6C_-(C_--K\delta^2)^{1/3}}\,\varepsilon^{1/3}
 <0.235\,\varepsilon^{1/3}.
\]
首项系数 \(2C^{-1/6}\) 约为 \(0.601138500784885750\)，给定整段上的相对误差小于 \(0.000634\)。另一端 \(D(1/2+s)=1+Bs^2+O(s^4)\)，其中 \(B\in(-24.75723578451,-24.75723578450)\)，故 \(1-F(1-\varepsilon)\sim2(-B)^{-1/2}\varepsilon^{1/2}\)。这是先取编号密度极限、再令阈值逼近端点所得的结果。[端点源系数][exception] · [本篇复算](ch39-cyclic-theta-readout-phase-inversion.py)

## 有限素数钟与平滑中点

对同一编号，平滑对照 \(g_n\) 是 \(1+\vartheta(g_n)/\pi=n-1/2\) 的上升支解，其中 \(\vartheta\) 为连续的 Riemann–Siegel 角。实际和平滑高度产生相同读数的充要条件是
\[
 a(\gamma_n-g_n)\in2\pi\mathbb Z
 \quad\text{或}\quad a(\gamma_n+g_n)\in2\pi\mathbb Z.
\]
有限素数复算用有限素数相位构造 Dirichlet 和、Euler–Maclaurin 与 Stirling 余项，并在给定高度格的端点认证 Hardy \(Z\) 变号。编号还须由零点计数或已固定的编号证书确认。把整个高度格映到首钟，再折叠到半周期，即可用单调性传递成读数区间。高度的整周数和反射方向需要独立信息。对第 1 枚，复算仅用原编号证书的计数 \(0,1\)，并在包含该细格的九素数格 \([971330915547,971330915548]/2^{36}\) 重做 Hardy 两端变号。平滑侧则认证上升支的中点方程。第 2–257 枚预注册留出未纳入本次读数复算或评分。[九素数算法及其独立计数][nine] · [原编号证书][first] · [留出设计][holdout]

| 第 1 枚的高度输入 | 折叠相位 \(\tau\) 的严格区间 | \(D\) 的严格区间 | 百分位 \(2\tau\) 约值 |
| --- | --- | --- | ---: |
| 有限素数格内的实际零点 | \((0.0729171721735,0.0729171721746)\) | \((0.00019109186081,0.00019109186089)\) | \(0.14583434435\) |
| 平滑计数中点 | \((0.047783819766328,0.047783819766330)\) | \((0.0000157028161619,0.0000157028161621)\) | \(0.09556763953\) |

两列的总体极限分布相同。已证编号输运给 \(N^{-1}\sum_{n\le N}|\gamma_n-g_n|\ll\sqrt{\log\log N}/\log N\)。任一固定第 \(k\) 个首钟字符的两列平均之差，模长至多 \(|ka|\) 乘这个平均位移。因此平滑首钟也满足 Weyl 判据，推得同一个 \(F,Q\)。对任一固定内部阈值，逐号分类的分歧也具有零自然密度。给定 \(\beta>0\)，分歧只会发生在相位改变量至少 \(\beta\) 的编号，或实际相位处于阈值边界的 \(\beta\) 邻域。前者由平均位移和 Markov 不等式给零密度，后者上密度至多 \(4\beta\)，再令 \(\beta\) 趋零。首枚分离与共同的极限分布由此可以同时成立。[同编号高度输运][transport]

这个行列式衡量固定基底与共同归一下的四点取值同构。其非零性接到源模型的 Serre 扩张和连续荷三见证。这里的给定数据是钟、极化和截面基。质量、作用与相互作用格点测度各需自身的谱或动力学证据。以同一主联络无拟合推出阈值与电弱标度、四维相互作用手征三代、统一味与质子选择律、洛伦兹引力与微正暗能量四问仍开放。[第 39 章 §33.9][book] · [《Omega 统一》§15.3][omega]

## 复算

在本 replay 目录执行。

~~~sh
python3 -B ch39-cyclic-theta-readout-phase-inversion.py
~~~

Python 3.12.13 与 python-flint 0.9.0 下采用 192 位 Arb 单线程。退出码为 0，标准错误为空。含末尾换行的 1558 字节标准输出 SHA-256 为 07f3f53245ff14123b7622dfe197c564b7a6e6026708da8f14f882effb2bf637。另重跑 ff182336f 的原相位证书，退出码为 0，标准错误为空，2179 字节标准输出 SHA-256 为 4e7bcb913ff6ea3cbcade79f842bdba32cc1ccb435066da0ab494d3406f8b454，与源文一致。新脚本验证所复用源码的 SHA-256，从原证书取得标记、周期、theta 指数与首枚编号护栏，并重新计算这里的导数覆盖、分位数及有限素数对照。[本篇复算](ch39-cyclic-theta-readout-phase-inversion.py) · [原相位复算][exception-py]

[exception]: https://github.com/the-omega-institute/trureturing-experiments/blob/ff182336f/experiments/ch39-omega-research/replay/ch39-cyclic-serre-phase-exception-set.md
[exception-py]: https://github.com/the-omega-institute/trureturing-experiments/blob/ff182336f/experiments/ch39-omega-research/replay/ch39-cyclic-serre-phase-exception-set.py
[rank-five]: https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md
[rank-five-py]: https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py
[tree]: https://github.com/the-omega-institute/trureturing-experiments/tree/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research
[first]: https://github.com/the-omega-institute/trureturing-experiments/blob/5e5fe96ffd5292d280f1565bbd733ba82b82b54f/experiments/ch39-omega-research/replay/ch39-cyclic-serre-explicit-first-zero-theta.md
[holdout]: ch39-cyclic-serre-zero-holdout-design.md
[haar]: ch39-actual-zero-native-gauge-threshold-resonance-density.md#haar-面积就是实际编号密度
[transport]: ch39-prime-clock-average-height-transport.md
[nine]: ch39-first36-nine-primes-to-wilson.md
[ford]: https://doi.org/10.1515/crll.2005.2005.579.145
[dlmf]: https://dlmf.nist.gov/21.2
[arb]: https://flintlib.org/doc/arb.html
[book]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q1-action-and-ew
