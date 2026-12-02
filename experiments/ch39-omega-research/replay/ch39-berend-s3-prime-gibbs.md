# 贝伦德十九点的 \(S_3\) 置换给出两种 Wilson 壁的真空窗

沿用原五座 Dirac 味塔、自旋 \(0011\)、七行两档周期复标量、零标量 VEV 和固定 \(M=M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)。令 \(e=(0,0,1,-1)\)，短线 \(b=de\) 上的 \(d\) 以周计，\(F_A(d)=[V_A(de)-V_A(0)]/M^4\)。在原一圈角势上加一个指定的有限维作用。把原贝伦德球壳的坐标置换 \(P\) 固定，取 \(z\in S^1\)，并记 \(\lambda=10^9\,\mathrm{GeV}/M=5\times10^{-8}\)、\(\tau=\lambda^2\)。归一化后的势为

\[
G_{A,P}(d,z)=F_A(d)-\tau\log\!\left(\frac1{19}\operatorname{Tr}
\exp\!\left[-\frac{\lambda}{\tau}\operatorname{Re}\{zP(1-e^{2\pi i d})\}\right]\right).
\]

矩阵实部取 Hermitian 部分。对实际正零点编号，\(z_n=2^{i\gamma_n}\)，另用原双钟给出 \(u_n,d_n\) 和稳定味联络 \(A(u_n)\)。\(\tau\) 是此作用的无量纲参数。取固定物理几何，对 \(d\) 和共同素数相位 \(z\) 作独立的连续变分时，两种壁各有下表中的一对全局极小。两角互为反号，表中给绝对值。每行也覆盖对应壁两侧充分近的稳定首钟。[原场表][model] · [原双钟及两壁][geometry] · [独立复算][replay]

| 坐标置换 \(P\) | 整首钟壁，五阶和乐（纳周） | 半首钟壁，平凡和乐（纳周） |
| --- | ---: | ---: |
| 恒等 | \((17.247,17.252)\) | \((10.773,10.777)\) |
| 交换 | \((16.891,16.897)\) | \((9.385,9.395)\) |
| 三循环 | \((14.768,14.777)\) | \((2.166,2.169)\) |

若额外作用只进入角势，沿用 39ca25cd 的场表、共同热权、两圈规范流与一圈 SM 顶流，则表中前五个窗口在整个 \(10^{13}\) 至 \(10^{15}\,\mathrm{GeV}\) 与整个顶初值带 \([0.8573,0.8659]\) 内均失配。证书给 \(\Delta>0.0035\)。这项规范结论用在稳定联络上。半首钟附近的三循环极小是“所有稳定联络的三类极小都落入原排除窗”的反例。对整个闭窗 \([2.166,2.169]\) 纳周，单个闭角盒已给同尺度窗和全顶带中的 \(\Delta>0.00114\) 及三支逆耦合大于 \(11.09\)。所以两壁附近的六个窗口都排除原容差。恒等置换的极小在任意稳定 \(A\) 上都落入 39ca25cd 的排除窗。[恢复角全尺度证书][flow] · [低角证书][low-flow]

## 整数点、迹和相位变分

穷举 \(x,y\ge0\) 且 \(x^2+y^2\le867\)，对 \(867-x^2-y^2\) 取整数平方根并检查平方等式。十九点的排序轨道代表是 \((1,5,29),(7,17,23),(11,11,25),(13,13,23),(17,17,17)\)，轨道大小依次为 \(6,6,3,3,1\)。直接逐点作用六个坐标置换，恒等固定 19 个点，交换固定 3 个点并交换另外 8 对，三循环固定 1 个点并轮换另外 6 个三元组。故谱重数依次为 \(1^{19}\)、\(1^{11}(-1)^8\) 和 \(1^7\omega^6\bar\omega^6\)，\(\omega=e^{2\pi i/3}\)。归一化迹的分母为 19。[贝伦德原壳复算][shell]

写 \(t=|d|\in[0,1/2]\)、\(s=2\sin(\pi t)/\lambda\)。当 \(d\ne0\)，取 \(\varphi=\arg(z/z_*(d))\)，其中 \(z_*(d)=-i\,\operatorname{sgn}(d)e^{-i\pi d}\)。对 \(P\) 的谱角 \(\vartheta_j\)，指数是 \(s\cos(\varphi+\vartheta_j)\)。用
\(e^{s\cos\theta}=I_0(s)+2\sum_{k\ge1}I_k(s)\cos(k\theta)\)，得到

\[
\frac1{19}\sum_{j=1}^{19}e^{s\cos(\varphi+\vartheta_j)}
=I_0(s)+\frac2{19}\sum_{k\ge1}I_k(s)\operatorname{Tr}P^k\cos(k\varphi).
\]

级数在固定 \(s\) 绝对收敛。\(s>0\) 时 \(I_k(s)>0\)，且 \(\operatorname{Tr}P^k\) 正是 \(P^k\) 的固定点数。三类的 \(\operatorname{Tr}P>0\)，因此最大迹恰在 \(\varphi=0\bmod2\pi\) 取得。于是自由相位的最低包络为 \(H_{A,P}(t)=F_A(t)-\tau\log Z_P(s)\)，三类配分函数为

\[
 Z_{\rm id}(s)=e^s,\qquad
 Z_{\rm tr}(s)=(11e^s+8e^{-s})/19,\qquad
 Z_{\rm cyc}(s)=(7e^s+12e^{-s/2})/19.
\]

\(d=0\) 时原迹恒为 19。若另准许在三类 \(P\) 间独立变分，并给它们相同基线，则 \(s>0\) 时 \(Z_{\rm id}>Z_{\rm tr},Z_{\rm cyc}\)，联合极小由恒等类达到。给定实际 \(z_n\) 时，能量是 \(G_{A,P}(d_n,z_n)\)。上式 \(H_{A,P}\) 是逐 \(d\) 消去一个共同相位所得的下包络。若另对共同相位作均匀 Haar 积分，加在对数内的一阶配分函数为 \(I_0(s)\)，适用于三类 \(P\)。[均匀统计相位模型][statistical]

## 全圆极小与邻域

令 \(m=(\log Z_P)'\)。在正半圈，\(H'=F'_A-2\pi\lambda\cos(\pi t)m(s)\)。\(m\) 是谱余弦的加权均值，始终 \(0<m\le1\)。\(m'\) 是方差。需要比较的力除以 \(t\) 后为

\[
D_P(t)=2\pi\lambda\cos(\pi t)\frac{m(s)}t .
\]

\(D_P(t)\) 在 \(0<t<1/2\) 严格下降。恒等类有 \(m=1\)。对另外两类，写 \(Z=(a e^s+b e^{c s})/19\)、\(r=(b/a)e^{-(1-c)s}\)，其中 \((a,b,c)=(11,8,-1)\) 或 \((7,12,-1/2)\)。于是 \(m=(1+cr)/(1+r)\)、\(m'=(1-c)^2r/(1+r)^2\)。对交换类 \(r<1\)，\(m''=-(1-c)^3r(1-r)/(1+r)^3<0\)，由 \(m(0)>0\) 得 \(s m'-m<0\)。对三循环类，\(s m'-m\) 在 \(r=1\) 取得最大，值为 \((3/8)\log(12/7)-1/4<0\)。故 \(m(s)/s\) 严格下降。再乘正且递减的 \(\cos(\pi t)\) 和 \(\sin(\pi t)/t\) 给出 \(D_P\) 的下降。

原场表的全圆界为 \(F_A(t)\ge0.0081858t^2\)。两壁由稳定侧取极限也继承该界、偶性和 \(F_A(0)=F_A'(0)=0\)。由于 \(\log Z_P(s)\le s\)，在 \(t\ge4\times10^{-5}\) 有 \(H>0\)。在 \(93.49\) 纳周至 \(4\times10^{-5}\) 周的闭段，\(F_A''>4.2522\) 使 \(H'>0\)。从零开始的右导数是 \(-2\pi\lambda\,\operatorname{Tr}P/19<0\)。剩余待判的区间是 \(0<t<93.49\) 纳周。[全圆下界][field] · [宽窄角曲率][cross]

在五阶壁和半周平凡壁，及其各自充分小的稳定邻域内，Arb 证书使用窄角区间的曲率界 \((L,U)=(18.2104,18.2151)\) 和 \((29.1545,29.1593)\)。因为 \(F'_A(t)/t\in(L,U)\)，逐行验证表的下端 \(a\) 有 \(D_P(a)>U\)，上端 \(b\) 有 \(D_P(b)<L\)。\(D_P\) 递减，故在表外的窄角区间已有严格导数符号。在 \([a,b]\) 上，

\[
 H''=F_A''+2\pi^2\lambda\sin(\pi t)m(s)
             -(2\pi)^2\cos^2(\pi t)m'(s).
\]

当 \(r(a)<1\)，用 \(m'(s(a))\) 控制方差，否则用 \((1-c)^2/4\)。程序给 \(6<H''<34\) 于表中的每个闭区间。故正侧只有一个极小 \(t_*\)，负侧由偶性给出 \(-t_*\)，两点能量低于零角。每个闭区间还满足 \(3(t-t_*)^2\le H(t)-H(t_*)\le17(t-t_*)^2\)，单位为 \(M^4\) 和周。给定符号的共同最优相位为 \(z_*(d)\)。对任意稳定 \(A\) 的恒等类，原窄角曲率上下界 \(4.2566196,33.888472\) 给 \(9.27<10^9t_*<73.82\)，且 \(H''>4.2522\) 于整个宽角区间。三类在任意稳定 \(A\) 上的全部全局极小均有 \(10^9|d|<73.82\)，这是在排除窗右端将 \(D_P\) 与统一曲率下界比较所得。[宽窄角曲率标准][cross] · [严格复算][replay]

## 壁曲率的有限计数及稳定侧极限

原相邻步 Serre 族稳定域为 \(U=\mathbb T\setminus\{0,1/2\}\)。其整首钟壁的 Uhlenbeck 平坦底为两个互逆和乐 \(\pm\boldsymbol1/5\)，半首钟壁为两条平凡线。取 \(\xi=1/5\) 或 \(0\)，并令 \(w=(w_1,w_2,w_3,w_4,0)\) 模共同整平移，\(q_*(w)=\sum_j w_j^2-(\sum_jw_j)^2/5\)，\(\ell=w_3-w_4\)。平坦 Dirac 热迹的绕行系数为 \(4k_w\cos(2\pi\xi\sum_j w_j)\)，4 已计两味线和两负手征旋量。自旋角色另给 \((-1)^\ell\)。两种角色在整平移下定义良好。[两端的平坦角色和谱收敛][geometry] · [原相对行列式与绕行归一化][energy]

令 \(k=3/(2\sqrt5\pi^6)\)，\(W(s_w)=\Gamma(4)^{-1}\int_0^\infty v^3 e^{-v-s_w/v}dv\)，\(s_w=\lambda^2\pi^2 q_*(w)\)。两档标量的荷平方矩是 \(60,1194\)，五塔计其 Dirac 归一化后的荷平方矩为 \(960\)。相对角势的壁曲率为

\[
 F_{\xi}''(0)=k\sum_{w\ne0}\frac{\ell^2}{q_*^4}
 \left[60+1194 W(s_w)-960(-1)^\ell\cos(2\pi\xi\textstyle\sum_j w_j)\right].
\]

用 \(1-s_w/3\le W(s_w)\le1\)。按直径 \(j\le J=140\) 枚举排序五元组 \(0\le x\le y\le z\le j\)，即 \((0,x,y,z,j)\)。每组重数为 \(5!/\prod n_i!\)。总长度 \(5q_*\) 是十对坐标差的平方和。有号长度将每对平方差乘该整数差的奇偶号。每对坐标在排列平均中权重为 \(1/10\)，故两种长度分别对应 \(\ell^2\) 的无号及有号和。\(q_*(w)\le5J^2/4\) 来自区间 \([0,J]\) 上的方差上界。尾部用 \(20j^3+10j\) 个直径 \(j\) 代表和 \(q_*\ge j^2/2\)，从而无号二次矩的尾小于 \(40/J^2+10/J^4\)，也控制有号尾的绝对值。另有公开的 Ewald 复算给出整周壁的更窄曲率界。这里的整数截断同时覆盖两个壁。Arb 给五阶壁 \(18.21047<F''(0)<18.215\)，平凡壁 \(29.15460<F''(0)<29.15913\)。枚举首先用直径 3 的全有序直接计数核对分组公式。[尾界和曲率系数][moments] · [整周壁 Ewald 复算][ewald] · [径向壳的独立来源][radial] · [本次复算][replay]

任意稳定序列趋壁，在每个固定正固有时和固定角色上，原点容量的 min–max 谱收敛加统一热迹尾给出热迹收敛到平坦底。对整个角色环面取 Fourier 系数，支配来自同一热迹界。对每个非零绕行在固有时积分再用 \(|a_w|\le4k_w\)。最终连同两阶角导数的级数由 \(\sum \ell^2q_*^{-4}<\infty\) 控制，故 \(F_{A(u)}\to F_\xi\) 在整个短线圆上为 \(C^2\) 收敛。结合统一的窄角曲率变差 \(<2.46\times10^{-8}\) 与表中界的严格余量，各行延伸至相应壁两侧某个穿孔首钟邻域。公开谱收敛目前给存在性，尚缺可复算的首钟邻域宽度。泡不另作为平坦底正谱中的新粒子层，原稳定侧的共同手征零模在相对角势中相消。[谱收敛及手征计数][geometry] · [覆盖核][energy]

## 半首钟三循环的小角全尺度检验

该角盒在原排除带之外。复用 39ca25cd 的逐塔绝对误差、全顶带初值和全时间导数符号。角盒绝对上端低于原谱隙和热尾验证的上端，两个符号共用同一零动量质量平方盒。直接将 \([2.166,2.169]\) 纳周的有理端点送入公开的全尺度切时函数。它验证两个投影在物理时间窗都严格下降，并在有理切时 \(t_c=26.62535381317138671875\) 同时认证 \(D_{12}>0.00114\) 与 \(-D_{23}>0.00114\)。切时之前使用 \(D_{12}\)，之后使用 \(-D_{23}\) 下界极差。全窗逆耦合下界大于 \(11.09\)。公用的两圈阈值条件和 \(A\) 的范围沿用原连续稳定背景模型。[切时和全塔尾][flow] · [低角输入][low-flow] · [新闭盒复算][replay]

## 实际零点、固定相位和联合下确界

复用六枚已通过原规范全顶带容差的公开高度护栏。Arb 重新核对各自全临界带端点计数 \((n-1,n)\)、两端 Hardy \(Z\) 异号、细化后有号 \(d_n\) 和稳定 \(u_n\)，再计算实际 \(z_n\)。同一 \(A(u_n)\) 和 \(d_n\) 上，固定素数相位的势减去自由相位包络所给的罚项如下，单位为 \(10^{-16}M^4\)，表值为近似显示。程序对全部 18 项严格认证归一化罚项 \(>3.19\times10^{-17}\)，恢复单位后 \(>5.104\times10^{48}\,\mathrm{GeV}^4\)。[六枚原护栏和规范匹配][cross] · [三循环的固定相位镜像与较晚编号][mirrors] · [两枚外支源证书][model] · [复算][replay]

| 正零点编号 \(n\) | 恒等 | 交换 | 三循环 |
| ---: | ---: | ---: | ---: |
| 11261467729 | 4.555 | 1.512 | 0.320 |
| 17407131733 | 9.863 | 2.305 | 0.554 |
| 8533062591 | 15.835 | 9.357 | 2.088 |
| 9246927185 | 42.690 | 5.583 | 3.162 |
| 1665780304 | 539.547 | 55.135 | 35.956 |
| 2852211511 | 496.895 | 98.011 | 12.424 |

设共同处方的零角基线 \(B(u)\) 在 \(U\) 上有限、连续且下有界。依照《OMEGA MATH》引用的冻结经典 RH，原三钟等分布证明使用 \(\rho=1/2+i\gamma_n\) 把 Landau 的零点和换成纯相位和。非平凡字符频率由代数弧差分离及 Gelfond–Schneider 判为非零。经 \(N(T)\) 归一化后，固定素数幂的 Landau 主项也趋零，故 \((u_n,d_n,z_n)\) 在积环面 Haar 等分布。\(G\) 连续，任何稳定首钟上的连续极小可从开盒用任意晚的实际编号逼近。因此对每个固定 \(P\) 有

\[
 \inf_{n:\ u_n\in U} \{ B(u_n)+M^4G_{A(u_n),P}(d_n,z_n)\}
   =\inf_{u\in U} \{ B(u)+M^4\min_d H_{A(u),P}(|d|)\}.
\]

同式适用于可从内侧逼近的稳定紧首钟区间。表中的严格罚项于是也是这六枚各自距实际编号下确界的严格下界。此等号来自联合稠密性和连续性。指定首钟、精确对齐的素数相位和连续最优 \(d\) 能否由同一实际编号同时取得，尚需额外算术证据。若基线随 \(z\) 变化，必须在联合连续势上同时最小化该基线与附加作用。若基线允许逼近壁且有连续延拓，壁值可作为下确界竞争者，具体胜者仍取决于基线。[三钟 Haar][haar] · [《OMEGA MATH》][omega] · [冻结 RH][rh]

这个结果固定 \(M\) 与短线几何。径向证书 590c3795 管原 Gaussian 物质项。若令 \(M\) 变动，\(\lambda,\tau\) 也会变，整个额外项在共同 Einstein 标架下的导数与局部作用须另行计算。全稳定域的交换与三循环真空分布、味基线、径向稳定性、真实零点精确命中、标量及额外角作用的物理来源，以及原两项规范差同时严格为零均是下一层的输入。冻结 RH、有限零点隔离与模型的角真空各有独立的证据。[全圆径向证书][radial] · [四问路线图][roadmap]

## 复算

在 replay 目录用 Python 3.12.13 和 python-flint 0.9.0 执行下列命令。程序检查固定公开输入的 SHA-256。源码 SHA-256 为 `16879d06c1e02046e52a1294836424fadb42d0092d63fa9e3488649dbdba069d`，标准输出 SHA-256 为 `de446c159b60943b19f1c5fd61acae507fa73b68b4b3162b74c6777e53fb0000`。退出 0，标准错误为空。39ca25cd 的全尺度证书和 590c3795 的全圆径向壳证书也直接重跑，所得输出摘要与其公开记录分别为 `bdf3ef8c4bea54af173f6da280d0ed78236e6f0b98a15dd61c4f100cde2d4ab6` 和 `f39ae2c889899b6f7cf703529f6f8dde59a46dc0e73ff2f5c72284257b673da3`，皆退出 0。六枚实际零点的高度通过严格区间二分重算，全部角势结论用解析不等式及 Arb 检查。

~~~sh
python3 -B -O ch39-berend-s3-prime-gibbs.py
~~~

[mirrors]: https://github.com/the-omega-institute/trureturing-experiments/blob/81b5726a5daad81d04571d9bf41670249ab810b2/experiments/ch39-omega-research/replay/ch39-nineteen-shell-gibbs-mirrors.md
[replay]: ch39-berend-s3-prime-gibbs.py
[shell]: https://github.com/the-omega-institute/trureturing-experiments/blob/39ca25cd6c502d4e156cbe7e31329e2cdab91486/experiments/ch39-omega-research/replay/ch39-nineteen-lattice-shells.py
[ewald]: https://github.com/the-omega-institute/trureturing-experiments/blob/12a777f1794f72a2080083b469bb4b1f63bfb5e5/experiments/ch39-omega-research/replay/ch39-serre-integer-wall-haar-curvature.md
[geometry]: https://github.com/the-omega-institute/trureturing-experiments/blob/4a0fd49b801d95db84805d4a145287d4cba1ca04/experiments/ch39-omega-research/replay/ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md
[model]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[field]: https://github.com/the-omega-institute/trureturing-experiments/blob/655776a7c37061b31e8888fd7f608d39fb069e07/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-periodic-scalars.md
[energy]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[moments]: https://github.com/the-omega-institute/trureturing-experiments/blob/8c908aef439f7319a6fc5152fc5cf7277eefc414/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-cross-background-angle-cost.md
[cross]: https://github.com/the-omega-institute/trureturing-experiments/blob/aa1a44a261a03d7a1f4bc69c641b98c858a51489/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-prime-clock-cross-action.md
[statistical]: https://github.com/the-omega-institute/trureturing-experiments/blob/aa1a44a261a03d7a1f4bc69c641b98c858a51489/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-statistical-prime-phase.md
[flow]: https://github.com/the-omega-institute/trureturing-experiments/blob/39ca25cd6c502d4e156cbe7e31329e2cdab91486/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-restoring-band-all-scale.md
[low-flow]: https://github.com/the-omega-institute/trureturing-experiments/blob/c837646511f50ffa8ce4a56e71502d0f372b0c4a/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-all-scale-low-angle.md
[haar]: https://github.com/the-omega-institute/trureturing-experiments/blob/39ca25cd6c502d4e156cbe7e31329e2cdab91486/experiments/ch39-omega-research/replay/ch39-two-clocks-prime-phases.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[roadmap]: https://github.com/the-omega-institute/trureturing-books/blob/b53823eda621cb67caaa82154565975a3e070a60/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md
