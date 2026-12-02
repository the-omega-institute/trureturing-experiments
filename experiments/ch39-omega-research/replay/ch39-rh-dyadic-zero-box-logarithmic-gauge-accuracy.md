# RH 下每个充分高倍高窗的双钟命中与固定尺度规范精度

假设经典黎曼假设。存在常数 \(C,c,T_0>0\)，使对每个实数 \(T\ge T_0\) 及任意双钟盒中心，\((T,2T]\) 内至少有 \(cT\) 枚实际非平凡黎曼零点的钟角落在开盒内。盒在两个坐标上的半宽均为 \(C/\sqrt{\log T}\) 弧度，按解析重数计。中心可随 \(T\) 改变，盒可跨周期接缝。

取相邻步对 Serre 模型的中心 \((2\pi u_*,\pi)\) 后，每枚命中在固定的 \(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\) 与 \(\mu_* = 6.6994323374\ldots\times10^{14}\,\mathrm{GeV}\) 处，仍给每个表示恰好三个同手征零模、三支正逆耦合和 \(O((\log T)^{-1/2})\) 的逆耦合极差。角半宽的常数只取决于算术估计和盒权函数。规范极差的常数另含局部谱的 Lipschitz 界。证明给出渐近起算条件，\(T_0\) 和 \(u_*\) 均未数值化，实际零点上的严格等耦合未决。原四问按同一主联络无事后拟合仍为 \(0/4\)。[固定实验版本][source] · [相邻步对交点][crossing] · [《量子计算的几何直觉》§33.9][book] · [《Omega 统一》§15.3][omega-book]

## 1. 双钟频率带

令 \(\theta_D=\arccos(1-D/1734)\)，并固定两个每单位高度的弧度速度

$$
\omega=(\theta_{724}-\theta_{244},\theta_{804}-\theta_{244}),\qquad
\omega'=(\omega_1,\omega_1-\omega_2).
$$

在弧度环面 \(\mathbb R^2/(2\pi\mathbb Z)^2\) 记 \(\phi(\gamma)=\gamma\omega\bmod 2\pi\) 或 \(\gamma\omega'\bmod 2\pi\)。后者除以 \(2\pi\) 即原交点证书的 \((u,d)=(x,x-y)\)。两个坐标系中分别用自己的盒和无穷范数。下文用 \(\nu\) 表示其中任一速度。字符为 \(e^{ik\cdot\phi}\)，所以实频率为 \(\lambda=|k\cdot\nu|\)。这里的内积保留实数角速度，无须先对 \(2\pi\) 取余。[双钟与非零频率][resonance] · [固定差钟定义][crossing]

设 \(H=\|k\|_\infty\ge1\)。写 \(z_D=e^{i\theta_D}=(a_D+\sqrt{-r_D})/867\)，其中 \(a=(745,505,465)\)，\(r=(196664,496664,535464)\)，根取正虚部。三个有理迹 \(2a_D/867\) 都非整数，故相位均为无限阶。三个虚二次域的 \(r_D\) 与两两乘积均非平方，相应 Galois 符号特征两两不同。若相位积 \(\eta=\prod_D z_D^{v_D}=1\)，对复合域所有共轭以第 \(D\) 个特征值为指数取积，特征正交给 \(z_D^{[F:\mathbb Q]v_D}=1\)。于是每个 \(v_D=0\)。

对原钟，\(v=(-k_1-k_2,k_1,k_2)\)。对相邻步对钟，\(v=(-k_1,k_1+k_2,-k_2)\)。两者均有 \(m=\sum_D |v_D|\le4H\)，且 \(k\ne0\) 时 \(v\ne0\)。又 \(867z_D^{\pm1}\) 为代数整数，\(\alpha=867^m(\eta-1)\) 为非零代数整数。域次数 \(f=[F:\mathbb Q]\le8\)，每个共轭的 \(\eta\) 模长为一。由

$$
1\le |N_{F/\mathbb Q}\alpha|
\le 867^{mf}|\eta-1|\,2^{f-1},\qquad
|\eta-1|\le |k\cdot\nu|
$$

得到 \(\lambda\ge(128\cdot867^{32H})^{-1}\)。以下使用书中稍宽的下界 \((128\cdot1734^{32H})^{-1}\)。两种 \(\nu\) 的坐标绝对值之和都小于 \(2\pi\)，故 \(\lambda<2\pi H\)。[书中频率分离定理][frequency] · [原固定矩形证书的频带][boxes]

写 \(L=\log T\)，选 \(K=\lfloor L/(128\log1734)\rfloor\)。对 \(0<H\le K\) 且 \(x=e^\lambda\)，上述两端给

$$
1<x\le T^{1/4},\qquad (\log x)^{-1}\le 128T^{1/4}.
\tag{1}
$$

## 2. 一致显式公式与倍高窗

Landau–Gonek 公式对实数 \(x,U>1\) 一致成立。取实对数定义 \(x^\rho\)，\(\rho=\beta+i\gamma\) 遍历全部非平凡零点，重数计入，上端取 \(0<\gamma\le U\)。令 \(\langle x\rangle\) 是 \(x\) 到最近且异于自身的素数幂 \(p^j\) 的距离，\(j\ge1\)。在正整数素数幂上取 \(\Lambda(x)=\log p\)，在其余实数上取零。公式为

$$
\begin{aligned}
\sum_{0<\gamma\le U}x^\rho
={}&-\frac{U}{2\pi}\Lambda(x)
+O\!\left(x\log(2xU)\log\log(3x)\right)\\
&+O\!\left(\log x\,\min(U,x/\langle x\rangle)\right)
+O\!\left(\log(2U)\min(U,1/\log x)\right).
\end{aligned}
\tag{2}
$$

三个隐含常数均为绝对常数。距离并列时取任一最近幂。\(x\) 本身为素数幂时由主项处理，并在定义最近距离时略去自身。接近素数幂的项精确带 \(\log x\)，乘子中没有 \(\log U\)。靠近 \(1\) 时 \(\log\log(3x)>0\)，最后一项保留 \(\min(U,1/\log x)\)。Ford–Zaharescu 的一致公式把最近素数幂 \(n_x\) 的贡献写成 \(-\Lambda(n_x)(2\pi)^{-1}\int_0^U e^{it\log(x/n_x)}\,dt\)，其中允许 \(n_x=x\)。积分绝对值至多 \(U\)。取不小于 \(x\) 的最小 \(2^j\) 作比较即有 \(n_x\le2x\)。[Gonek，定理 1][gonek] · [Milinovich，引理 4.1 的完整转述][milinovich] · [Ford–Zaharescu，引理 1 与式 (3.1)][ford]

在 RH 下除以 \(\sqrt{x}\) 即把每个零点项换为 \(e^{i\lambda\gamma}\)。由 \(\sup_{x>1}(\log x)/\sqrt{x}=2/e\)，式 (2) 的精确幂主项与近幂误差分别为 \(O(U)\)。近幂误差直接用 \(\min(U,x/\langle x\rangle)\le U\)，无须素数幂间隔下界。对 \(U=T,2T\) 用式 (1)，其余两项除以 \(\sqrt{x}\) 后分别为 \(O(T^{1/8}L^2)\) 和 \(O(T^{1/4}L)\)。因此两个前缀和均为 \(O(T)\)，常数对频带中的所有 \(k\) 一致。\(k\cdot\nu<0\) 时取共轭。FZ 式 (3.1) 也给同一结论，其最近幂积分除以 \(\sqrt{x}\) 为 \(O(U)\)，其余项用式 (1) 即为 \(o(T)\)。[一致公式与误差][ford]

用两个前缀之差得到精确的半开窗 \((T,2T]\)，所以即使窗端是零点高度也可使用该式。Riemann–von Mangoldt 公式给

$$
M(T)=N(2T)-N(T)=\frac{T\log T}{2\pi}+O(T).
$$

若用式 (2) 的单侧延拓来解释端点，固定 \(x\) 从相邻的非零点高度右逼近即可同时保留上端的全部重数，误差界也保持。记 \(\mu_T=M(T)^{-1}\sum_{T<\gamma\le2T}\delta_{\phi(\gamma)}\)。存在 \(B>0\)，使充分大的 \(T\) 上

$$
\max_{0<\|k\|_\infty\le K}\left|\int e^{ik\cdot\phi}\,d\mu_T(\phi)\right|
\le \frac{B}{\log T}.
\tag{3}
$$

这里 \(B\) 与中心、重数及任何模型耦合无关。作为比较，二维 Erdős–Turán–Koksma 的盒差异界为 \(O(K^{-1}+B(1+\log K)^2/L)\)，因为字符权 \(1/[\max(1,|k_1|)\max(1,|k_2|)]\) 的总和为 \(O((1+\log K)^2)\)。平移盒和周期接缝由至多有限个半开矩形处理，开盒以内部半开矩形逼近。取 \(K\) 如上，差异为 \(O((\log\log T)^2/\log T)\)。边半宽 \(C_1\log\log T/\sqrt{\log T}\) 的盒面积超过该差异时，统一给出 \(\gg T(\log\log T)^2\) 枚计重命中。[二维矩形差异界][boxes] · [Riemann–von Mangoldt 与计重约定][ford]

## 3. 四重卷积给出 \(1/\sqrt{\log T}\) 半宽

在实线上取 \(g(t)=2\mathbf 1_{[-1/4,1/4]}(t)\)，令 \(b=\tfrac12 g^{*4}\)。由概率密度卷积，\(0\le b\le1\)，\(b\) 支撑于 \([-1,1]\) 且端点为零，积分为 \(1/2\)。\(b\) 是 \(C^2\) 的三次 B 样条，变换为 \(\frac12\operatorname{sinc}^4(\xi/4)\)，其中 \(\operatorname{sinc}(s)=\sin(s)/s\) 且在零点取 \(1\)。对 \(0<\delta\le1\) 和中心 \(p\)，把两个坐标的 \(b((\phi_i-p_i)/\delta)\) 分别周期化后取积 \(F_{p,\delta}\)。每个坐标最多一个非零提升。故 \(0\le F_{p,\delta}\le \mathbf 1_{Q(p,\delta)}\)，其中 \(Q\) 是两坐标圆周距离都严格小于 \(\delta\) 的盒。

用 Haar 概率测度， Fourier 系数和均值为

$$
\widehat F_{p,\delta}(k)=
\left(\frac{\delta}{4\pi}\right)^2 e^{-ik\cdot p}
\prod_{j=1}^2\operatorname{sinc}^4(k_j\delta/4),
\qquad m_\delta=\widehat F_{p,\delta}(0)=\frac{\delta^2}{16\pi^2}.
$$

系数绝对可和。取中心为零则全非负，故 \(\sum_k|\widehat F_{p,\delta}(k)|=F_{0,\delta}(0)=4/9\)，与 \(p,\delta\) 无关。最后一个等式可用 \(g*g(t)=2(1-2|t|)\) 于 \(|t|\le1/2\) 并在外取零，积分 \(\tfrac12\int_{\mathbb R}(g*g)^2=2/3=b(0)\)。对截断尾，以 \(r(n)=\min(1,(4/(\delta|n|))^4)\) 为一维上界且 \(r(0)=1\)。单调积分比较给

$$
\sum_{n\in\mathbb Z}r(n)\le1+\frac{32}{3\delta},\qquad
\sum_{|n|>K}r(n)\le\frac{512}{3\delta^4 K^3}.
$$

在至少一个坐标越过 \(K\) 时用这两个和相乘并乘二，得到

$$
\sum_{\|k\|_\infty>K}|\widehat F_{p,\delta}(k)|
\le 2m_\delta\left(1+\frac{32}{3\delta}\right)\frac{512}{3\delta^4 K^3}
= O((\delta K)^{-3}).
\tag{4}
$$

现取 \(C=8\pi\sqrt{B+1}\)，\(\delta=C/\sqrt L\)。取充分大的 \(T\) 使 \(K\ge1\)、\(\delta\le1\) 且式 (4) 至多 \(1/L\)，因为 \(\delta K\asymp\sqrt L\)。对截断带用式 (3)，对尾用每个字符均值至多一，得

$$
\int F_{p,\delta}\,d\mu_T\ \ge\ m_\delta-\frac{B}{L}-O(L^{-3/2})
\ \ge\ \frac{m_\delta}{2}.
$$

从 \(M(T)\ge TL/(4\pi)\) 得到计重和下界

$$
\#\{\gamma\in(T,2T]:\phi(\gamma)\in Q(p,\delta)\}
\ \ge\ \sum_{T<\gamma\le2T}F_{p,\delta}(\phi(\gamma))
\ \ge\ \frac{C^2}{128\pi^3}T .
$$

所有下界都对 \(p\) 一致。半宽来自方盒均值的二次尺度和一致字符误差的 \(L^{-1}\) 尺度。使用可绝对求和的权函数，避免直接相加示性函数字符权所产生的两个调和和。高度窗固定为 \((T,2T]\)，其分母和误差均按该长度估计。先前逐号 \(O(1/\log\log n)\) 的平滑中点替换控制的是另一种误差，倍高窗的盒命中直接由实际零点和给出。[原逐号 RH 包络][smooth]

## 4. 同一交点的角误差传到规范极差

采用固定交点证书的自旋 \(0011\)、零模规范场、五个有规范迹的质量塔、1 TeV 中心输入和有限固有时一圈处方。取一个由该证书保证存在的稳定相位 \(u_*\in(0,1/2)\)，写 \(p_*=(2\pi u_*,\pi)\)。两尺度按证书的物理公式固定。\(A_i(p_*)=A_*\in(38,39)\)。在 \(p_*\) 的一个闭小盒中，\(u\) 保持在稳定区，味联络光滑不可约。自对偶、负手征 Bochner 消失和固定指标 \(3\) 给每种表示的核 \((3,0)\)，包括任意近邻差钟所带的平坦扭转。[构造、指数和固定两尺度][crossing]

局部正则性可从原解析稳定丛族和 Hermitian–Yang–Mills 方程得到。沿参数盘光滑识别底层丛并固定行列式度量，在无迹 Hermitian 端同态上求解度量方程。线性化是椭圆联络 Laplacian 的常数倍，核由无迹平行端同态组成，不可约性使核为零。在 Hölder 空间上用椭圆隐函数定理，再由椭圆正则性提升，得到联络对实参数局部 \(C^1\) 且 \(C^0\) 导数有界。通过度量的正平方根作光滑酉识别，在同一 Hilbert 空间比较谱。差钟在此小盒中取实提升，各荷的附加平坦联络系数是差钟的仿射函数。令 \(h=\|\phi-p_*\|_\infty\) 为局部弧度距离。每个负手征归一化协变导数 \(\nabla_\phi/(2\pi)\) 与中心算子之差，从 \(L^2\) 到 \(L^2\) 一形式的零阶算子范数至多 \(D h\)。

对任意截面先用三角不等式比较两个协变导数的范数，再对共同形式域用 min–max。按重数排序的归一化平方能量 \(s_j(\phi)\) 满足

$$
|\sqrt{s_j(\phi)}-\sqrt{s_j(p_*)}|\le D h .
$$

故在 \(h\le1\) 时有 \(|s_j(\phi)-s_j(p_*)|\le D' h(1+s_j(p_*))\)。缩小该盒使 \(D'h\le1/2\)，则 \(\min(s_j(\phi),s_j(p_*))\ge s_j(p_*)/2-1/2\)。两尺度固定后，固有时端点 \(0<a<b<\infty\) 固定。对 \(\tau\in[a,b]\) 用中值不等式逐层估计

$$
|e^{-\tau s_j(\phi)}-e^{-\tau s_j(p_*)}|
\le bD'e^{b/2}h(1+s_j(p_*))e^{-a s_j(p_*)/2}.
$$

右边求和有限，因为 \((1+s)e^{-as/2}\) 由常数倍的 \(e^{-as/4}\) 控制，而中心热迹在 \(a/4>0\) 有限。对 \(\tfrac12\int_a^b d\tau/\tau\) 积分，再取原五塔一圈系数的有限线性组合，得到各支 \(|A_i(\phi)-A_*|\le D_A h\)。于是极差至多 \(2D_A h\)。取同一个算术常数 \(C\)，只增大起算高度让新盒落在稳定小盒内并保持 \(D_A\delta<A_*\)，即得逐窗三模、正性和 \(2D_A C/\sqrt{\log T}\) 的极差界。[稳定族的联络、负手征谱和有限窗][crossing]

## 5. 有限复算

在 replay 目录用 Python 3.12.13 和 python-flint 0.9.0 执行。复算先核对固定源文件摘要，调用原交点证书的双钟算术检查，再用单线程 192 位 Arb 复算两个坐标系中各 \(624\) 个非零字符的频率上下界。对 \((\delta,K)=(1/2,32),(1/4,128),(1/8,512)\)，由精确总和 \(4/9\) 减去截断和验证严格正尾落在式 (4) 的上界内。[复算程序][replay] · [原交点复算][crossing-replay]

~~~sh
python3 -B ch39-rh-dyadic-zero-box-logarithmic-gauge-accuracy.py
~~~

复算退出码为 0，标准错误为空。含末行换行的标准输出为 498 字节，SHA-256 为 d51212a0d6b516cf462dc538056873fd4e43985c1d410ae884b6d6eb624ca07f。

有限实例取相邻步对坐标、固定有理周数中心，即弧度 \((0,\pi)\) 与 \((\pi/2,\pi)\)，半宽固定用 \(2/\sqrt{\log T}\)。Arb 在五个边界高度两侧各 \(2^{-40}\) 的计重值一致，逐号零点球严格位于对应的窗内，圆周距离区间和盒边界严格分离。四窗合计 \(110\) 枚零点。下表的中心与半宽系数专用于重放，\(u_*\)、物理交点的准确命中编号及渐近下界的数值起点未由此确定。[Python-FLINT 零点计数][flint-count] · [逐号定位][flint-zero]

| 高度窗 | 窗内计重数 | 中心 \((0,\pi)\) 命中编号 | 中心 \((\pi/2,\pi)\) 命中编号 |
| --- | ---: | --- | --- |
| \((16,32]\) | 3 | 无 | 无 |
| \((32,64]\) | 10 | 8, 9, 13, 14 | 9, 10 |
| \((64,128]\) | 28 | 无 | 15, 16 |
| \((128,256]\) | 69 | 55, 61, 62, 63, 64, 70, 71 | 56, 57, 64, 65, 71 |

原交点脚本独立以退出码 0 重放，复核了固定能标、全塔尾界与公共逆耦合的正性。本次量化结论只涉及该交点模型中实际零点的近交汇。§33.9 的两圈规范与电弱尺度、相互作用格点上的手征三代、汤川与质子稳定、引力与暗能量四项仍开放。[原交点复算][crossing-replay] · [原四问][book] · [四问验收][omega-book]

[source]: https://github.com/the-omega-institute/trureturing-experiments/tree/7a09d7d46f49a319378f27a5b498c11fb7bd0f89/experiments/ch39-omega-research/replay
[crossing]: ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md
[crossing-replay]: ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.py
[resonance]: ch39-actual-zero-native-gauge-threshold-resonance-density.md#haar-面积就是实际编号密度
[smooth]: ch39-rh-uniform-smooth-clock-geometry.md
[boxes]: ch39-six-magnetic-box-frequency.md#矩形误差与有限编号范围
[frequency]: https://github.com/the-omega-institute/trureturing-books/blob/main/books/omega-unification/zh/ch07-chiral-three-generations.md#thm-ou-ch07-two-clock-frequency-separation
[book]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[omega-book]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#153-四座精炼的开放问题路标
[gonek]: https://doi.org/10.1090/conm/143/1210528
[milinovich]: https://arxiv.org/pdf/0806.0786
[ford]: https://arxiv.org/pdf/math/0405459v2
[flint-count]: https://python-flint.readthedocs.io/en/latest/arb.html#flint.arb.zeta_nzeros
[flint-zero]: https://python-flint.readthedocs.io/en/latest/acb.html#flint.acb.zeta_zero
[replay]: ch39-rh-dyadic-zero-box-logarithmic-gauge-accuracy.py
