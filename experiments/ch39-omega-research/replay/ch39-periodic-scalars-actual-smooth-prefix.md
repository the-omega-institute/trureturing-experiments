# 同编号实际零点与平滑中点的零 Wilson 角比较

固定周期标量扩展模型的两只壳钟。前 $N=1{,}747{,}146$ 个同编号样本中，实际谱有 6 枚、平滑谱有 7 枚落在 $\lvert d\rvert\le2\times10^{-6}$ 周内，两个编号集的交集为空。实际谱的唯一最近编号为 $151487$，平滑谱的唯一最近编号为 $21304$。两者在固定匹配尺度的逆耦合极差分别为 $2.65704639702007\ldots$ 和 $2.74133621515555\ldots$。[实际前缀证书][actual] · [固定模型][model] · [Arb 复算][script]

## 同一编号与全窗覆盖

令 $\theta_D=\arccos(1-D/1734)$，$\alpha=(\theta_{724}-\theta_{244})/(2\pi)$，$s=(\theta_{804}-\theta_{724})/(2\pi)$。取 $u=\alpha t\bmod1$，$d=j-st$，其中 $j$ 是最近整周。$s=0.00886120715503108594\ldots$ 周每单位高度。$\gamma_n$ 为按解析重数排列的全部非平凡零点正纵坐标。对照 $g_n$ 是黎曼–西格尔相位 $\vartheta(g_n)=\pi(n-3/2)$ 在上升支的解。两列使用同一个线性相位投影 $t\mapsto st\bmod1$，而平滑高度 $g_n$ 的间距随 $\vartheta'$ 变化。[原平滑计数约定][rate]

令 $M(t)=1+\vartheta(t)/\pi$。在 $t\ge10$，$\vartheta'(t)=(\Re\psi(1/4+it/2)-\log\pi)/2$ 严格为正。对 $a>0$，实部级数
$$
\Re\psi(a+iy)=-\gamma+\sum_{k\ge0}\left(\frac1{k+1}-\frac{k+a}{(k+a)^2+y^2}\right)
$$
的每项随 $y>0$ 增长。Arb 核对 $\vartheta'(10)>0$ 与 $M(10)+1/2<1$。因此该支上 $B(t)=\#\{n:g_n\le t\}=\lfloor M(t)+1/2\rfloor$。脚本单独围证
$$
g_N=999999.99547179483219078458\ldots<10^6
 <g_{N+1}=1000000.5200483045738564\ldots .
$$

以 $\gamma_n\le10^6$ 的实际计数确定 $N$，再用上式确认平滑列的同编号截尾。两列只需覆盖
$$
 I_j=[(j-r)/s,(j+r)/s]\cap[0,10^6],\qquad
 r=2\times10^{-6},\qquad j=0,\ldots,8861 .
$$
窗口两两分离。脚本对端点作精确二进有理内外护栏。平滑侧逐窗用 $B$ 比较外护栏，非空窗再核对内护栏计数相同。第 0 窗右端低于第一个中点。实际侧沿用 b2c9a0b5 的全临界带覆盖，验证时重放其全带计数入口。对候选与其同编号对照，脚本逐枚重算 $A(L)=n-1$、$A(R)=n$ 及 Hardy $Z$ 异号，并以严格相位二分围住同编号平滑中点。两份名单的并集共 13 个编号，程序对每个编号的两列都打印完整 $2^{-96}$ 高度护栏、首钟和有号差钟球。平滑覆盖枚举 8,862 个整周窗，无须逐一求解前 $N$ 个中点。[实际全临界带复算][actual] · [同编号脚本][script]

| 列 | $\lvert d\rvert\le 2\times10^{-6}$ 的全部编号（按编号升序） |
| --- | --- |
| $\gamma_n$ | 10993、151487、275144、701454、1478793、1479643 |
| $g_n$ | 21304、385187、1146192、1270792、1273101、1310510、1568626 |

| 编号 $n$ | $j$ | $d(\gamma_n)$（周，约） | $d(g_n)$（周，约） |
| ---: | ---: | ---: | ---: |
| 21304 | 169 | $+2.12693764384453\times10^{-3}$ | $+1.95200311486172\times10^{-7}$ |
| 151487 | 963 | $-1.28882894891418\times10^{-7}$ | $-1.24268512461790\times10^{-3}$ |

同编号的两列在这两例中使用相同的整周提升，故 $d(\gamma_n)-d(g_n)=-s(\gamma_n-g_n)$。严格比较整个 Arb 角距球得到两列各自唯一的有限最小值，以及 $\lvert d(\gamma_{151487})\rvert<\lvert d(g_{21304})\rvert$。两个最小值都严格大于 $10^{-7}$ 周。以此前缀角距下界代入全圆证书，两列每个具有稳定首钟的编号均满足 $\Delta>0.05160$，因而没有 $\Delta\le0.001$ 的稳定命中。这里按角距选取最近编号。[全圆极差界][circle]

## 固定参数下的规范差与相对势

沿用自旋 $0011$、$M_{\rm KK}=2\times10^{16}$ GeV、九份质量 $10^9$ GeV 的周期复标量家族、八份弱双重态及 $1$ TeV 中心输入 $(0.467453,0.63811,1.0583)$。匹配尺度 $\mu=5.001786321893156\ldots\times10^{13}$ GeV 用原消元式，$m_H=13673.794663892555\ldots$ GeV 用原曝光方程的夹逼根。有限窗曝光主项为 $F(x)=(E_1(ax)-E_1(cx))/2$，其中 $a=(M_{\rm KK}/\mu)^2$、$c=(M_{\rm KK}/10^3)^2$。荷 $q$ 的主层平方质量由 $x=(m/M_{\rm KK})^2$ 变为 $x+2q^2d^2$。代入原群迹和有限窗余项，两个最近点的 $A_i$ 均满足 $A_2>A_1>A_3$。[零角精确匹配][model] · [小角余项界][tolerance]

| 高度 | $A_1$（约） | $A_2$（约） | $A_3$（约） | $\Delta=A_2-A_3$ 的严格区间 |
| --- | ---: | ---: | ---: | --- |
| $\gamma_{151487}$ | 32.84586410313007 | 33.01805167803419 | 30.36100528101412 | $(2.65704639702006,2.65704639702008)$ |
| $g_{21304}$ | 33.29266058731571 | 33.48757321034657 | 30.74623699519103 | $(2.74133621515554,2.74133621515555)$ |

两者首钟约为 $0.94872098083380$ 和 $0.90688711647207$ 周，均在相邻步 Serre 联络的稳定域。对各自的固定联络 $A(u)$，令 $e=(0,0,1,-1)$。将角距球代入原四维绕行估计
$$
0.0081858d^2<\frac{V_A(de)-V_A(0)}{M_{\rm KK}^4}<105d^2
$$
得到实际最近点的能差区间 $(1.3597\times10^{-16},1.745\times10^{-12})$，平滑最近点为 $(3.1190\times10^{-16},4.001\times10^{-12})$。区间重叠。总真空的编号排序还需要同一作用给出不同 $A(u)$ 的基线能 $V_{A(u)}(0)$。[联络稳定域][serre] · [费米子相对势][energy] · [扩展模型的四维曲率与绕行界][tolerance]

## 计数余项怎样移动有限候选

令 $A(t)=\#\{n:\gamma_n\le t\}$，$\rho(t)=B(t)-M(t)$。在跳点外，Riemann–von Mangoldt 公式给
$$
  A(t)-B(t)=S(t)-\rho(t),\qquad \rho(t)\in(-1/2,1/2].
$$
对固定前缀，记 $A_N=\min(N,A)$、$B_N=\min(N,B)$。在任一连续高度 $t$，两种高度位于 $t$ 两侧的编号恰为 $\min(A_N(t),B_N(t))<n\le\max(A_N(t),B_N(t))$，这里分界采用 $\le t$ 和 $>t$。在角窗 $[L,R]$ 两端都无跳点时，实际候选是整数块 $(A_N(L),A_N(R)]$，平滑候选是 $(B_N(L),B_N(R)]$。闭窗左端遇到跳点时使用左极限。$S-\rho$ 移动这两个编号边界。[同编号位移的计数恒等式][rate]

| 整周中心 $j$ | 实际计数左、右 | 平滑计数左、右 | $S$ 在两端护栏间的代表值（约） |
| ---: | --- | --- | --- |
| 169 | $21304,\ 21304$ | $21303,\ 21304$ | $+0.500259913,\ +0.499683865$ |
| 963 | $151486,\ 151487$ | $151486,\ 151486$ | $-0.281848276,\ +0.717450657$ |

第 169 窗的实际左计数多一，删去平滑块唯一的 21304。第 963 窗的实际右计数多一，加入 151487。对这两个窗及另外 11 个非空窗，内外护栏在同一端的 $A,B$ 分别相等，脚本在护栏中点围证 $S=A-M$。$S(t)$ 是零点计数余项。其无条件偶阶矩可经素数和估计，同编号高度偏移在线性字符投影中也有带 $\Lambda(m)$ 的主项。这里的有限硬窗依靠两个端点的整数计数确定候选。[素数和与余项矩][rate] · [固定字符的素数幂主项及其 RH 条件][prime]

## 固定角带的渐近频率

固定 $0<\delta<1/2$，令 $E_\delta=\{t:\|st\|_{\mathbb T}\le\delta\}$，$v_N=\sqrt{\log\log N}/\log N$。已发表的同编号位移证明给出 $N^{-1}\sum_{n\le N}|\gamma_n-g_n|^p\ll_p v_N^p$（固定偶数 $p\ge2$）。平滑相位的一维区间差异度为 $O(1/\log N)$。直接证明在 $n\ge\sqrt N$ 上用单调间距 $\asymp1/\log N$。对 $1\le h\le c_s\log N$，增量 $2\pi hs(g_{n+1}-g_n)$ 落在 $(0,\pi)$，分部求和给逐谐波和 $O(\log N/(hs))$。初始项贡献至多 $\sqrt N$。Erdős–Turán 不等式给上述差异度，截断频带的常数依赖固定的 $s$。[位移矩][rate] · [单调间距分部求和][harmonic]

若标签不同，则 $sg_n\bmod1$ 落在 $\pm\delta$ 两个边界的 $\eta$ 邻域，或 $|\gamma_n-g_n|>\eta/s$。前者比例为 $O(\eta+1/\log N)$，后者由矩界给 $O_{s,p}((v_N/\eta)^p)$。取 $\eta=v_N^{p/(p+1)}$，误标率为
$$
 O_{\delta,s,p}\big(v_N^{p/(p+1)}\big).
$$
两列固定角带的自然密度皆为 $2\delta$，同编号误标密度为零。这个渐近界的常数未给出百万前缀的数值阈值，也未控制随样本缩小的最小角距。固定模型的 $\Delta\le0.001$ 全事件由 $1.55\times10^{-14}$ 的充分带和 $1.60\times10^{-14}$ 的必要带夹定。将同样的误标结论用于该全事件还需判定中间带，或证明该事件边界邻域具有所需的测度与覆盖界。[已发表的规范窗分歧率][rate] · [周期模型全圆夹界][circle]

Omega Math 所引冻结 RH 声明给临界线定位。有限全带计数、平滑中点与有限窗谱比较依靠区间算术和书面推导。当前欠缺首次达标高度的有效计数或逐编号认证，以及精确零角与实际零点是否重合的判据。物理统一还需要由同一作用给出味联络基线、场谱与尺度。[Omega Math 第十五章][omega] · [冻结 RH 声明][rh] · [倍高窗计数][boxes]

## 复算

使用 Python 3.12 和 python-flint 0.9.0。在源码或 ZIP 解压后的复算目录运行下列命令。程序核对原普查及模型输入的 SHA-256，并使用单线程 256 位 Arb。

~~~sh
python3 -B ch39-periodic-scalars-actual-smooth-prefix.py
python3 -B -O ch39-periodic-scalars-actual-smooth-prefix.py
python3 -B -O ch39-periodic-scalars-million-height-prefix.py --count-only
~~~

公开脚本的普通、优化和 ZIP 重放标准输出相同（8,073 字节），SHA-256 为 755be632c94a9647e736f7af0e8a2c11f0e14db1c8b8218004283567944aa326。实际侧全带计数重放的输出为 3,156 字节，SHA-256 为 4ed46a5ada979a5eedb7595c1689bfb876a66960d63d98121e13613727f383ec。

[actual]: ch39-periodic-scalars-million-height-prefix.md
[model]: ch39-periodic-scalars-zero-wilson-crossing.md
[script]: ch39-periodic-scalars-actual-smooth-prefix.py
[tolerance]: ch39-periodic-scalars-actual-zero-angle-tolerance.md
[circle]: ch39-periodic-scalars-full-circle-exclusion.md
[serre]: ch39-adjacent-serre-real-phase-separation.md
[energy]: ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[rate]: ch39-actual-smooth-gauge-disagreement-rate.md
[prime]: ch39-prime-power-smooth-residual.md
[harmonic]: ch39-joint-phase-disagreement-rate.md
[boxes]: ch39-rh-reciprocal-log-dyadic-phase-boxes-fixed-scale.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md
[rh]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
