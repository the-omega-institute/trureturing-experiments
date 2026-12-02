# 十九点壳三循环的六枚实际 Wilson 角镜像与同规范容差降能

固定原五座 Dirac 味塔、自旋 $0011$、七行两档普通周期复标量、零标量 VEV、$M=M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}$，以及每枚的真实 $A_n=A(u_n)$ 与 $z_n=2^{i\gamma_n}$。取 $\lambda=5\times10^{-8}$、$\tau=\lambda^2=2.5\times10^{-15}$。在十九点壳的三循环对数配分势下，17407131733、8533062591、9246927185 三枚的同联络镜像较低，两枚外支不满足角驻定条件。唯一余下的 11261467729 需要约 $20.115$ 的平均曲率。在同一 $(u,d)$ 优化素数相位，六枚最小节省也超过 $5.10\times10^{48}\,\mathrm{GeV}^4$。保留原全塔流和与素数相位无关的连续能量基线时，每枚都有正下密度的较晚实际编号，在自身原定能标保持全顶带规范容差并超过该节省门槛。[原六枚见证][six] · [复算][replay]

## 镜像与固定相位驻定

真实壳为 $S_{17}=\{(a,b,c)\in\mathbb Z_{\ge0}^3:a^2+b^2+c^2=3\cdot17^2\}$。坐标三循环 $P(a,b,c)=(b,c,a)$ 有一个固定点 $(17,17,17)$ 和六个三点轨道，因此本征值 $1,\omega,\omega^2$（$\omega=e^{2\pi i/3}$）的重数为 $m=(7,6,6)$。令 $e=(0,0,1,-1)$、$F_A(d)=[V_A(de)-V_A(0)]/M^4$，写 $z=e^{i\phi}$，其中 $\phi$ 用弧度，$u,d$ 用周。取算子实部 $\operatorname{Re}X=(X+X^\dagger)/2$，归一化迹为

$$
\begin{aligned}
Z(\phi,d)&=\frac1{19}\operatorname{Tr}\exp[-\lambda\,\operatorname{Re}(zP(1-e^{2\pi i d}))/\tau]
          =\frac1{19}\sum_{j=0}^2 m_j e^{x_j},\\
x_j&=-\frac{2\sin(\pi d)}{\lambda}\sin(\phi+2\pi j/3+\pi d),\\
H_{A,z}(d)&=F_A(d)-\tau\log Z(\phi,d).
\end{aligned}
$$

由于 $F_A$ 是偶函数，同一 $A,z$ 上的镜像差等于 $\tau\log[Z(\phi,-d)/Z(\phi,d)]$。正号排除允许整条短线角变分时的全局极小。固定 $u,z$，有 $x_j'=-(2\pi/\lambda)\sin(\phi+2\pi j/3+2\pi d)$。非零角的驻定要求

$$
\frac{F_A'(d)}d=r(\phi,d)=\frac{\tau}{d}
                 \frac{\sum_j m_j e^{x_j}x_j'}{\sum_j m_j e^{x_j}} .
$$

因 $F_A'(0)=0$，左边是平均曲率 $\int_0^1 F_A''(td)\,dt$。原证书在 $0<|d|\le93.49\times10^{-9}$ 周给出统一界 $4.2566196<F_A'(d)/d<33.888472$。两枚外支的 $r<3.27$ 排除局部角驻定。11261467729 只通过必要的平均曲率范围检验。镜像与驻定检验用于所写的 $H$。另加随 $d$ 变动的基线时，镜像结论需要该基线在两角相等，驻定等式需要计入其角导数。[真实十九点壳][shell] · [原偶性与曲率][curve]

沿用 $\theta_s=\arccos(1-s/1734)$、$u=\{(\theta_{724}-\theta_{244})\gamma/(2\pi)\}$、$d=k-(\theta_{804}-\theta_{724})\gamma/(2\pi)$，其中 $k$ 取最近整数。复用 780d5a10 的有界计数矩形和 fdaa33dc 的有号 $d$ 盒。复算核对每个全临界带计数 $(n-1,n)$ 与内盒 Hardy $Z$ 异号，再保号二分 24 次，将同一高度盒传播到 $u,d,\phi=\gamma\log 2$。六枚都严格离稳定壁 $0,1/2\bmod1$ 超过 $0.005$ 周，且 $|d|<9.35\times10^{-8}$ 周。[全带计数与相位][prime] · [有号差钟][clock] · [复算][replay]

| 支 | 实际编号 $n$ | $10^{15}[H(d_n)-H(-d_n)]$ | $r(\phi_n,d_n)$ | 相位节省（$10^{48}\,\mathrm{GeV}^4$） |
| --- | ---: | ---: | ---: | ---: |
| 低 | 11261467729 | $(-0.02111225,-0.02111222)$ | $(20.114964,20.114967)$ | $(5.114276,5.114279)$ |
| 低 | 17407131733 | $(0.02580363,0.02580366)$ | $(17.168543,17.168546)$ | $(8.866829,8.866832)$ |
| 中 | 8533062591 | $(0.02784529,0.02784532)$ | $(15.463081,15.463084)$ | $(33.410611,33.410614)$ |
| 中 | 9246927185 | $(0.31215981,0.31215984)$ | $(13.627105,13.627108)$ | $(50.589598,50.589601)$ |
| 外 | 1665780304 | $(-1.12157568,-1.12157565)$ | $(2.996114,2.996117)$ | $(575.297138,575.297141)$ |
| 外 | 2852211511 | $(-7.74631481,-7.74631478)$ | $(3.264830,3.264833)$ | $(198.781250,198.781253)$ |

## 同一 $(u,d)$ 的最优相位

置 $s=2|\sin(\pi d)|/\lambda$，$\psi=\phi+\pi d+\operatorname{sgn}(d)\pi/2$，于是 $x_j=s\cos(\psi+2\pi j/3)$。迹的分子是 $6\sum_{j=0}^2 e^{s\cos(\psi+2\pi j/3)}+e^{s\cos\psi}$。展开 $e^{s\cos\psi}=e^{(s/2)e^{i\psi}}e^{(s/2)e^{-i\psi}}$ 的两个幂级数，得到绝对收敛、非负且正负对称的 Fourier 系数。三个旋转求和只保留频率为三的倍数的项，所有余弦同时在 $\psi=0$ 取一。额外的一项在 $s>0$ 时只在 $\psi=0\bmod2\pi$ 取最大值。故

$$
z^*(d)=e^{-i(\pi d+\operatorname{sgn}(d)\pi/2)},\qquad
Z^*(d)=\frac{7e^s+12e^{-s/2}}{19}.
$$

表中节省是 $M^4\tau\log[Z^*(d_n)/Z(\phi_n,d_n)]$。两边的 $F_{A_n}(d_n)$ 完全相消。$M^4=1.6\times10^{65}\,\mathrm{GeV}^4$，由固定 KK 尺度决定。程序也从复数原式分别计算普通、反射与最优迹，核对其与实三项公式的区间重叠。[全温相位最优式][temperature] · [复算][replay]

## 同一固定能标上的较晚实际编号

保留原规范热权处方、$\mu_0=1\,\mathrm{TeV}$、$g(\mu_0)=(0.467453,0.63811,1.0583)$、顶输入 $Y=[0.8573,0.8659]$。假定三循环项只改势，原规范流不依赖素数相位。设 $\Delta=\max_i(4\pi/g_i^2)-\min_i(4\pi/g_i^2)$，$\mu_n=\mu_0e^{t_n}$。每枚在下表固定 $t_n$ 上，整个 $Y$ 的三支逆耦合为正，且 $\Delta$ 有严格上界。若另有相位依赖的规范阈值，需重新在最佳相位点核验这个余量。[三支连续流][six] · [外支复算][outer]

| 编号 | $t_n$ | $\mu_n$（约 $10^{14}\,\mathrm{GeV}$） | $\sup_{y\in Y}\Delta(t_n)$ 严格上界 |
| ---: | ---: | ---: | ---: |
| 11261467729 | 26.62457383 | 3.655152467352 | 0.000788444 |
| 17407131733 | 26.62457383 | 3.655152467352 | 0.000452556 |
| 8533062591 | 26.6508 | 3.752281207635 | 0.000360069 |
| 9246927185 | 26.6508 | 3.752281207635 | 0.000309079 |
| 1665780304 | 26.90320645 | 4.829632737871 | 0.0001421 |
| 2852211511 | 26.90320645 | 4.829632737871 | 0.0001090 |

在每枚的稳定邻域，光滑味联络经局部酉识别连续依赖 $u$。全热迹在正的紧热参窗内连续，有限谱窗的连续性可由统一热尾传给全谱。记原绕行平方长度为 $q_*(w)$。原相对势的覆盖热核连续，非零绕行项积分由可求和的 $\sum_{w\ne0}q_*(w)^{-4}$ 统一支配，故 $F_{A(u)}(d)$ 连续。规范流在正逆耦合时间管内连续依赖热权及顶初值。由于 $Y$ 紧，表内的严格余量在一个共同的 $(u,d)$ 邻域对全 $Y$ 延续。[稳定联络、热迹与流 §§1–4][grid] · [原相对势的覆盖支配][fermion]

取 $E(u,d,z)=B(u,d)+M^4H_{A(u),z}(d)$。$B$ 可以是以 $\mathrm{GeV}^4$ 为单位、在对应稳定邻域连续、独立于素数相位的共同减除基线。取 $B=0$ 即比较原相对势。对 $p_n^*=(u_n,d_n,z^*(d_n))$，基线相消，严格有

$$
E(p_n^*) < E(u_n,d_n,z_n)-5.10\times10^{48}\,\mathrm{GeV}^4 .
$$

能量连续性把此不等式传给 $p_n^*$ 周围一个开矩形 $Q_n$。可把矩形取在稳定壁之外，并让其 $(u,d)$ 投影包含在原能标的全顶带余量邻域内。该矩形有正的乘积 Haar 测度，边界为零测。780d5a10 对 $(u_{n'},d_{n'},2^{i\gamma_{n'}})$ 的联合等分布给出命中 $Q_n$ 的自然密度等于 $\operatorname{Haar}(Q_n)>0$。删去 $n'\le n$ 的有限前缀不改密度，因此合格的较晚编号集合至少具有正自然下密度。论证未定量给出 $Q_n$ 的宽度、密度数值或下一个编号。联合等分布调用《OMEGA MATH》引用的冻结 RH，有限六枚的实际编号和能量差各有独立区间见证。[三相位等分布][prime] · [《OMEGA MATH》][omega] · [冻结 RH][rh]

可为六个邻域固定同一个足够细的五步格。六个中心都严格属于 $U_{0.005}$。在共同紧邻域上，选 $L$ 越过 10a381df 的 Wilson 核隙、手征与热迹门槛，并按 6ac4813c 的三支共同时间窗取热权误差至多 $10^{-17}$。每个中心有限格的 $\Delta$ 变化 $<4\times10^{-8}$，余量至少 $0.000211516$。固定 $L$ 后，局部酉识别使链矩阵连续，核隙使其矩阵符号连续，所以有限热迹和跑动终值连续。用顶带紧性缩小同一个格上的六个矩形，即保留全顶容差。该推论的能量仍可用上述连续势。若采用格上的相位独立连续基线和相对势，在十九点配分式保持时，同点能差仍精确相消。改变配分项的格点作用需要另证中心严格能差及连续性。格边长门槛未定量。[六中心的格误差预算][six] · [紧族核隙与有限热权][grid]

## 固定指数表上的符号判定

若备选配分或阈值在同一实标尺 $s$ 上是有限指数和，且 $Z_2>0$，则 $Z_1/Z_2>c$ 等价于 $Z_1-cZ_2>0$。合并同指数并去掉零系数后，若还有项，令 $x=e^s$，所得为 $\sum_{j=0}^k b_jx^{a_j}$，$a_0<\cdots<a_k$。广义 Descartes 法则给出正实根数（计重）至多为 $b_j$ 的符号变换数。除以 $x^{a_0}$ 后求导，导数系数的符号为去掉首项的符号列，可按项数归纳。若首两项异号，Rolle 定理至多增加一根。若首两项同号，归一后的函数在 $0^+$ 起初沿首项符号远离零，所以在第一个根以前另需一个导数根，补回该界。由此一个符号变换配合两个异号端点可隔离唯一一根。系数全抵消时差恒为零。此判据要求指数率固定。本页镜像用直接区间比较。

## 复算

在 780d5a10 的复算 ZIP 解包根目录加入本页脚本和 fdaa33dc 的有号差钟脚本。用 Python 3.12.13、python-flint 0.9.0、单线程 192 位 Arb。普通和优化模式均退出 0，标准错误为空，标准输出逐字节一致。源码 SHA-256 为 577353731bead088e932c2c0f5953ec587e8fd269bef044d1f1023e6b0f08c69，标准输出 SHA-256 为 fa4dc9eece2c6427430496d5f4e44e247037b00a3904f2960b32d35048991a18。[固定复算包][zip] · [曲率及相位输入][clock] · [有号差钟脚本][clock-replay] · [本页脚本][replay]

    python3 -B ch39-nineteen-shell-gibbs-mirrors.py
    python3 -B -O ch39-nineteen-shell-gibbs-mirrors.py
    python3 -B -O ch39-three-scale-reflected-zero-pairs.py
    python3 -B -O ch39-two-fixed-mass-actual-zeros.py
    python3 -B ch39-two-fixed-mass-cross-background-angle-cost.py
    python3 -B ch39-periodic-scalars-all-angle-radial.py

低、中、外三支原全顶带、统一角曲率和全圆径向壳证书均已重放。辅助独立较粗步进对两枚外支的全带上界约为 $0.000142672$ 和 $0.000112255$，两者仍通过 $0.001$。表值来自固定源码所得的较窄区间。全圆径向证书适用于原一圈非零绕行物质势。本页固定 $M$，三循环项的物理来源、它与基线的径向延伸、完整作用的阈值和半径稳定机制，以及在同一能标的两项独立规范差严格为零，仍需独立输入或证明。[外支证书][outer] · [全圆径向证书][radial]

[replay]: ch39-nineteen-shell-gibbs-mirrors.py
[prime]: https://github.com/the-omega-institute/trureturing-experiments/blob/780d5a1096efec76d6c7abdb77d83ea8dbdef8c1/experiments/ch39-omega-research/replay/ch39-two-clocks-prime-phases.md
[clock]: https://github.com/the-omega-institute/trureturing-experiments/blob/fdaa33dcbf2893b37344d7af5a0666f399221d9a/experiments/ch39-omega-research/replay/ch39-native-clock-interference-stationarity.md
[clock-replay]: https://github.com/the-omega-institute/trureturing-experiments/blob/fdaa33dcbf2893b37344d7af5a0666f399221d9a/experiments/ch39-omega-research/replay/ch39-native-clock-interference-stationarity.py
[shell]: https://github.com/the-omega-institute/trureturing-experiments/blob/fdaa33dcbf2893b37344d7af5a0666f399221d9a/experiments/ch39-omega-research/replay/ch39-nineteen-lattice-shells.py
[six]: https://github.com/the-omega-institute/trureturing-experiments/blob/6ac4813cec63e400aa874f34e0de6048975e8002/experiments/ch39-omega-research/replay/ch39-three-scale-reflected-zero-pairs.md
[outer]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[curve]: https://github.com/the-omega-institute/trureturing-experiments/blob/8c908aef439f7319a6fc5152fc5cf7277eefc414/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-cross-background-angle-cost.md
[grid]: https://github.com/the-omega-institute/trureturing-experiments/blob/10a381df577f5bf4e21424f83f03c234eb141a88/experiments/ch39-omega-research/replay/ch39-uniform-overlap-heat-trace-and-all-finite-gauge-chirality.md
[fermion]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[zip]: https://github.com/the-omega-institute/trureturing-experiments/blob/780d5a1096efec76d6c7abdb77d83ea8dbdef8c1/experiments/ch39-omega-research/ch39-omega-math-replay.zip
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[temperature]: https://github.com/the-omega-institute/trureturing-experiments/blob/6d4814e869b7395011ccaca60be50df60b40b1fb/experiments/ch39-omega-research/replay/ch39-berend-c3-all-temperature.md
