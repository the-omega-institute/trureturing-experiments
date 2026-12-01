# 秩五模型的顶夸克汤川跑动无法恢复原 KK 窗内的三支交汇

在秩五短磁线模型的原闭相位盒及 $10^{16}\le M_{\rm KK}/\mathrm{GeV}\le3\times10^{16}$ 内，取 1 TeV 的独立边际输入盒、两圈规范流和一圈汤川流，逐轻双重态作连续尖阈值匹配。只保留顶夸克，或同时联立顶、底、$\tau$ 三个汤川耦合，均排除 $1\,\mathrm{TeV}\le\mu\le10^{15}\,\mathrm{GeV}$ 内的三支交汇。对每组输入、每个相位和每个共同标尺，定位尺度的投影只有一根，能标在 $(4.3673,4.9489)\times10^{13}\,\mathrm{GeV}$。该根上的有号失配满足 $4.1068<J<7.3126$，三支逆耦合的极差大于 $0.4666$。[原秩五模型 b4268aef0](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [输入盒、分裂质量与纯规范两圈结果](ch39-rank-five-input-box-two-doublets.md) · [区间复算](ch39-rank-five-top-yukawa-threshold-obstruction.py)

## 1 TeV 边界与逐质量开启

用 $g_1=\sqrt{5/3}\,g_Y$，$\mu_0=1000\,\mathrm{GeV}$，$t=\log(\mu/\mu_0)$，$a_i(t)=4\pi/g_i(t)^2$，$A_i=a_i(0)$。输入采用 Antusch、Hinze、Saad 的 $\overline{\mathrm{MS}}$ 表 2 的 1 TeV 列。

| 参数 | 中心 | 边际半宽 |
| --- | ---: | ---: |
| $g_1$ | $0.467453$ | $0.000027$ |
| $g_2$ | $0.63811$ | $0.00003$ |
| $g_3$ | $1.0583$ | $0.0030$ |
| $y_t$ | $0.8616$ | $0.0043$ |
| $y_b$ | $0.01401$ | $0.00009$ |
| $y_\tau$ | $0.010101$ | $0.000002$ |

每项闭区间独立取值。表 2 报的是 SM 提取的 $1\sigma$ 边际 HPD 区间，这里的笛卡尔积用作确定性输入域，联合置信水平需要另行核定。只保留顶夸克时取 $y_b=y_\tau=0$。两种情形都置零前两代汤川耦合，忽略 CKM 味混合和新双重态与 SM 的混合，置零新汤川耦合。用未破缺谱的质量作尖阈值，跨阈值时 $a_i,y_f$ 连续，有限匹配项取零。结果适用于所列的圈级截断与匹配约定。上游 c93ba2368 的类空单塔计算和本地相对 Dirac 减除说明给出了各自的一圈边界约定。[Antusch、Hinze、Saad §2 与表 2](https://arxiv.org/html/2510.01312v2#Sx1.T2) · [c93ba2368 的类空单塔证书](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-spacelike-vacuum-polarization-dirac-thresholds.md) · [相对 Dirac 有限转换](ch39-relative-dirac-boundary-scheme.md)

令 $\delta_x,\delta_y\in[499,501]/10^{15}$，相位为 $(1/3,1/6)+(\delta_x,\delta_y)$。两条 Dirac $(1,2)_{-1/2}$ 谱线取同一个 $M=M_{\rm KK}$，质量为 $m_\pm=M c_\pm$，其中

$$
c_\pm^2=\tfrac56(\delta_x+\delta_y)^2+
         \tfrac{k_\pm^2}{2}(\delta_x-\delta_y)^2,\qquad
(k_+,k_-)=(5,7).
$$

两个平方质量对每一相位偏移的偏导下界为 $(5/3)2\delta_{\min}-49(\delta_{\max}-\delta_{\min})>0$。所以两条谱线分别由 $c_{\min}=\sqrt{10/3}\,\delta_{\min}$ 和 $c_{\max}=\sqrt{10/3}\,\delta_{\max}$ 包住。每条质量都在 $(9110.45,27440.91)\,\mathrm{GeV}$。下文用 $s_\pm=\log(m_\pm/\mu_0)$ 的共同区间包络，允许实际质量分裂及对角线上的重合阈值。这个区间放宽了两质量的相关性，因而覆盖原谱中的每对质量和盒中每枚实际零点。上游谱隙 $m_{\mathrm{heavy}}>M/10$ 保证闭能窗的上端 $10^{15}\,\mathrm{GeV}$ 也低于所有其余正质量层。[同一标尺下的分裂谱与重隙](ch39-rank-five-input-box-two-doublets.md#一个共同-kk-标尺与重谱余量) · [固定版本的通量与相位复算](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py)

## 截断方程与两个投影

设 $x_f=y_f^2$，按 $t,b,\tau$ 排列。$n(t)\in\{0,1,2\}$ 是已开启的轻场数。两圈规范和一圈汤川方程为

$$
\begin{aligned}
\dot a_i
 &= -\frac{b_i+n b_i^L}{2\pi}
    -\frac{1}{8\pi^2}\sum_j\frac{B_{ij}+n\Delta B_{ij}}{a_j}
    +\frac{1}{32\pi^3}\sum_f C_{if}x_f,\
\dot x_f
 &= \frac{x_f}{8\pi^2}\left(\sum_{f'} S_{ff'}x_{f'}
                            -\sum_j G_{fj}g_j^2\right),\\
g_j^2=\frac{4\pi}{a_j}.
\end{aligned}
$$

其中 $b=(41/10,-19/6,-7)$、$b^L=(2/5,2/3,0)$，矩阵为

$$
\begin{gathered}
B=\begin{pmatrix}199/50&27/10&44/5\\9/10&35/6&12\\11/10&9/2&-26\end{pmatrix},
\qquad
\Delta B=\begin{pmatrix}9/50&9/10&0\\3/10&49/6&0\\0&0&0\end{pmatrix},
\\
C=\begin{pmatrix}17/10&1/2&3/2\\3/2&3/2&1/2\\2&2&0\end{pmatrix},
\qquad
S=\begin{pmatrix}9/2&3/2&1\\3/2&9/2&1\\3&3&5/2\end{pmatrix},
\qquad
G=\begin{pmatrix}17/20&9/4&8\\1/4&9/4&8\\9/4&9/4&0\end{pmatrix}.
\end{gathered}
$$

Buttazzo 等附录 B.1 的式 (96)–(98) 给出 $B,C$，附录 B.4 的式 (101)–(103) 的一圈项给出 $S,G$。原式用 $d/d\log\bar\mu^2$，改为 $d/dt$ 乘 2，再用 $d(4\pi/g_i^2)/dt=-4\pi(g_i^2)^{-2}d(g_i^2)/dt$，得规范方程中正号的 $C/(32\pi^3)$。在只保留顶夸克的情形，$16\pi^2\dot y_t=y_t[(9/2)y_t^2-(17/20)g_1^2-(9/4)g_2^2-8g_3^2]$，也可由 Luo 与 Xiao 式 (2)、(3) 读出。没有新汤川顶角，故在所用圈级中两条新双重态通过规范跑动影响 SM 汤川方程。每个 Dirac 双重态贡献 $b_i^L=4T_i^L/3$ 和 $\Delta B_{ij}=4T_i^L C_j^L+\delta_{ij}(20/3)C_A(i)T_i^L$，其中 $T^L=(3/10,1/2,0)$、$C^L=(3/20,3/4,0)$、$C_A=(0,2,3)$。[Buttazzo 等，JHEP 12 (2013) 089，附录 B](https://arxiv.org/pdf/1307.3536#page=36) · [出版 DOI](https://doi.org/10.1007/JHEP12(2013)089) · [Luo 与 Xiao，Phys. Rev. Lett. 90 (2003) 011601](https://doi.org/10.1103/PhysRevLett.90.011601) · [Dirac 两圈增量](ch39-rank-five-input-box-two-doublets.md#两圈纯规范轻场流)

令 $p=(5,-3,-2)$、$w=(23/6,-111/10,109/15)$，$T(a)=\pi p\cdot a/22$，$J(a)=w\cdot a$。两投影相互独立且都消去共同逆耦合，交汇恰须 $T=J=0$。有 $p\cdot b=44$、$p\cdot b^L=0$、$w\cdot b=0$、$w\cdot b^L=-88/15$。令 $L(a)=T(a)+(15\pi/88)J(a)$。记 $Q_g(t)$、$Q_Y(t)$ 为规范方程后两项沿实际联立路径的时间积分，并令 $V(t)=(t-s_+)_++(t-s_-)_+$。积分式为

$$
a(t)=A-\frac{b t+b^L V(t)}{2\pi}+Q_g(t)+Q_Y(t).
$$

只保留顶夸克时 $T(Q_Y)=0$ 恰好成立。含底、$\tau$ 时用 $pC=(0,-6,6)$ 投影。若 $T(a(t))=0$ 且 $t>\max(s_+,s_-)$，则 $V=2t-s_+-s_-$，从而

$$
J(a(t))=\frac{88}{15\pi}
\left[L(A)+L(Q_g(t))-\frac{s_++s_-}{2}\right]
+\frac{(22/5)I_t-(9/5)I_b+(9/5)I_\tau}{32\pi^3},
\qquad I_f(t)=\int_0^t x_f(u)\,du .
$$

其中 $wC=(22/5,-1/5,1/5)$ 给出向 $J$ 的直接贡献，$(4/15)pC$ 给出因消去尺度而附加的贡献，故总系数为 $(w+(4/15)p)C=(22/5,-9/5,9/5)$。顶夸克的直接贡献为正，且规范积分 $Q_g$ 使用含汤川反馈的实际规范轨迹。对底、$\tau$ 的直接项和消去尺度后的项分别包围，二者通过 $y_t$ 与规范耦合产生的间接影响由完整联立流覆盖。又因 $T=0$ 时 $a_1=(3a_2+2a_3)/5$，所以 $J=(44/5)(a_3-a_2)$，此时三支逆耦合极差为 $5|J|/44$。

## 区间证书

程序用有理数定义十进制输入、圈级系数与投影，使用单线程 192 位 Arb 做向外包围。初值 $T(A)$ 与 $L(A)$ 在 $A_i=4\pi/g_i^2$ 坐标中为线性式，按每项系数的符号取对应盒角。

对每个长度 $h=1/64$ 的时间段，用端点和质量界包住 $V(t)$，用精确的一圈积分式包住 $A-(bt+b^LV)/(2\pi)$。对可能包含任何轻阈值的时间段，在两圈项中取 $n=0,1,2$ 的并包。每段在左端状态盒上，将 $Q_g+Q_Y$ 的各坐标外扩 $h/8$，将 $x_t$ 外扩 $h/4$，将 $x_b,x_\tau$ 各外扩 $h/4096$。程序在所得管内逐坐标检验 $a_i,x_f>0$，以及各状态导数的绝对值严格小于对应的外扩半径除以 $h$。若真实解首次离管，积分导数所得位移严格小于外扩半径，与首次离管矛盾。对固定质量，分段方程在正状态域局部光滑，有限个跃变点配以连续状态，故该论证也给出全段存在和延拓。端点用 $h$ 乘管内导数更新，截取段内任意位置时用 $[0,h]$ 乘同一包围。积分 $T(Q_g)$、$L(Q_g)$ 时先对有理矩阵的列作投影，再乘区间 $1/a_j$，保留系数中的精确抵消；各 $I_f$ 沿同一状态管积分。

两种流的每一段均验证 $dT(a(t))/dt<-0.99$（阈值点用连续性连接）。在 $t=24.5$ 得 $T>0.03757$，在 $t=24.625$ 得 $T<-0.03533$。因此每条轨迹都有且仅有一根，且根在两轻质量以上。以下为直接用 Arb 与十进制界比较所验得的开区间，覆盖根所在的整个时间条带内的积分包围。程序积分到 $t=28$ 以覆盖能窗上端 $\log(10^{12})$，物理结论取在 $\mu\le10^{15}\,\mathrm{GeV}$ 的重隙内。

| 量 | 仅顶夸克 | 顶、底、$\tau$ 联立 |
| --- | ---: | ---: |
| $L(Q_g)$ | $(2.8515,2.9283)$ | $(2.8515,2.9283)$ |
| $I_t$ | $(8.802,10.842)$ | $(8.802,10.842)$ |
| $I_b$ | $0$ | $(0.001739,0.002673)$ |
| $I_\tau$ | $0$ | $(0.002372,0.002665)$ |
| 顶的直接 $J$ 项 | $(0.03903,0.04809)$ | $(0.03903,0.04809)$ |
| 底的直接 $J$ 项 | $0$ | $(-5.387,-3.506)\times10^{-7}$ |
| $\tau$ 的直接 $J$ 项 | $0$ | $(4.783,5.372)\times10^{-7}$ |
| 底的 $J$ 项（消去尺度后） | $0$ | $(-4.849,-3.155)\times10^{-6}$ |
| $\tau$ 的 $J$ 项（消去尺度后） | $0$ | $(4.304,4.835)\times10^{-6}$ |
| $J$ 在投影零点 | $(4.1068,7.3126)$ | $(4.1068,7.3126)$ |
| 三支逆耦合在投影零点的极差 | $(0.4666,0.8310)$ | $(0.4666,0.8310)$ |

## 复算与原书范围

在本目录用 Python 和 python-flint 0.9.0 运行以下命令。程序检查输入盒、固定模型与类空证书的 SHA-256，复用原通量和相位检查，并要求每个区间断言通过。此次运行退出码为 0，两组流均输出 `J at the projected root in (4.1068, 7.3126)`。[复算程序](ch39-rank-five-top-yukawa-threshold-obstruction.py) · [原输入盒复算程序](ch39-rank-five-input-box-two-doublets.py)

~~~sh
python3 -B ch39-rank-five-top-yukawa-threshold-obstruction.py
~~~

这里检验的是固定扭转、谱形与 1 TeV 输入下的尖阈值轻场方程。原 §33.9 的规范阈值与希格斯标定、非微扰格点外尔三代、味谱与重子算符、洛伦兹引力与绝对尺度四项仍开放。第一项还要求从同一主联络推出物理阈值和有限匹配，并同时给出电弱标度及希格斯读数。[《量子计算的几何直觉》§33.9](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [《Omega 统一论》四问](https://github.com/the-omega-institute/trureturing-books/blob/main/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md)
