# 轻质量劈裂下，任意有限重数的类空一圈高能排除

固定 \(1\,\mathrm{TeV}\) 的三支绝对逆耦合。四维场表由无质量近似的标准模型与任意有限份矢量型 Dirac 夸克块 \(QUD\) 和轻子块 \(LE\) 组成。若各块内 \(|m_U-m_Q|,|m_D-m_Q|,|m_E-m_L|\le h\le130\,\mathrm{GeV}\)，那么在 \(10^{13}\le Q/\mathrm{GeV}\le10^{17}\) 的每一点，只要 \(A_2(Q)>0\)，三支逆耦合的极差便严格大于 \(2.2100\)。边界覆盖公开 \(1\,\mathrm{TeV}\) 输入的整个矩形，质量可为零，两个类型的块数可分别取任意有限非负整数。一个已有轻希格斯可用其有限质量类空核替换，另加复希格斯型双重态时，排除由其总阈值权重决定。

## 固定输入与场表

记 \(Q_0=1000\,\mathrm{GeV}\)、\(t=\log(Q/Q_0)\)、\(A_i^0=4\pi/g_i^2\)、\(g_1=\sqrt{5/3}\,g_Y\)。把表 2 的三个边际区间直接指定为本模型在共同类空点的绝对读数，取其笛卡尔积

\[
g_1\in[0.467426,0.467480],\qquad
g_2\in[0.63808,0.63814],\qquad
g_3\in[1.0553,1.0613].
\]

基线 \(b=(41/10,-19/6,-7)\) 含四维规范零模、三代手征费米子与一个按无质量计的 Higgs 复双重态。额外 Dirac 态使用共同动量减除，记 \(u=x(1-x)\)，

\[
W(m;Q)=3\int_0^1 u\log\frac{m^2+uQ^2}{m^2+uQ_0^2}\,dx,\qquad
2\pi A_i(Q)=2\pi A_i^0-b_it-\sum_r b_i^r W(m_r;Q).
\]

源证书将同一个核记作 \(S_m=2W(m;Q)\)。单场 \(b_i^r=4T_i(r)/3\)，其中 \(T_i\) 含旁观群维数，\(W(0;Q)=t\) 复现无质量 Dirac 的一圈系数。\(W(m;Q)>0\) 对每个有限 \(m\ge0\)、\(Q>Q_0\) 成立。这里的边界是对有效电荷的条件输入。用新场表从低能观测量重新提取耦合需要相应的有限匹配。 [Antusch、Hinze、Saad 表 2](https://arxiv.org/html/2510.01312v2#Sx1.T2) · [\(c93ba236\) 的 Ward 横向极化与归一化](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-spacelike-vacuum-polarization-dirac-thresholds.md) · [同一固定版本的边界转换](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-relative-dirac-boundary-scheme.md)

令 \(p=(5,-9,4)\)，则 \(p\cdot\mathbf 1=0\)、\(p\cdot b=21\)。源场表中 \(U,D,E\) 可用共轭记号，电荷平方与 Dynkin 指标相同。以下每行计一份四维 Dirac 表示。

| 场 | \((d_3,d_2)_Y\) | \((b_1^r,b_2^r,b_3^r)\) | \(-p\cdot b^r\) |
| --- | --- | --- | ---: |
| \(Q\) | \((3,2)_{1/6}\) | \((2/15,2,4/3)\) | \(12\) |
| \(U\) | \((\bar 3,1)_{-2/3}\) | \((16/15,0,2/3)\) | \(-8\) |
| \(D\) | \((\bar 3,1)_{1/3}\) | \((4/15,0,2/3)\) | \(-4\) |
| \(L\) | \((1,2)_{-1/2}\) | \((2/5,2/3,0)\) | \(4\) |
| \(E\) | \((1,1)_1\) | \((4/5,0,0)\) | \(-4\) |

例如 \(T_1=(3/5)Y^2 d_3d_2\)。\(p\) 分别消去等质量的 \(QUD\) 块和 \(LE\) 块，因此弱支可以直接约束块内劈裂的累积贡献。可选中性 Dirac 态的三项指标均为零。 [\(b4268aef\) 的源场表与计数](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [源复算](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py)

## 单层相对界

对 \(m>0\)，置 \(z=(Q^2-Q_0^2)u/(m^2+Q_0^2 u)\)。对数核的负质量导数为

\[
-\partial_m\log(1+z)=\frac{2m}{m^2+Q_0^2u}\frac{z}{1+z}
 \le \frac2m\log(1+z).
\]

这里用到 \(\log(1+z)\ge z/(1+z)\)。积分得 \(0\le -W'/W\le 2/m\)。直接从两分母之差也有

\[
0\le -W'(m)
\le 6m\int_0^1 \frac{u}{m^2+Q_0^2u}\,dx
\le \min(1/m,6m/Q_0^2)\le\frac{\sqrt6}{Q_0}.
\]

对数积分在 \(m\downarrow0\) 时由常数 \(\log(Q^2/Q_0^2)\) 控制，故 \(W\) 连续延拓至零。绝对 Lipschitz 界延拓到含零的闭区间。若 \(m'\le m\)，所求单侧差非正。若 \(m\le m'\le m+h\) 且 \(m\ge M>0\)，则

\[
W(m)-W(m')\le \bigl[1-(m/m')^2\bigr]W(m)
\le (2h/M)W(m).
\]

对 \(m\le M=10^5\,\mathrm{GeV}\)，用 \(x\in[1/4,3/4]\)、\(u\ge3/16\) 及 \(\int_{1/4}^{3/4}3u\,dx=11/32\)。比值 \((m^2+uQ^2)/(m^2+uQ_0^2)\) 对 \(m\) 递减、对 \(u,Q\) 递增。在下端 \(Q_{\min}=10^{13}\,\mathrm{GeV}\) 得

\[
W(m;Q)\ge \frac{11}{32}\log\frac{M^2+(3/16)Q_{\min}^2}{M^2+(3/16)Q_0^2}
=12.0887821\ldots .
\]

这个分割为轻区给出相对差 \(<0.026342\)，重区给出 \(\le0.0026\)。还可用

\[
-W'(m)\le \frac3{Q_0}\int_0^1\sqrt u\,dx=\frac{3\pi}{8Q_0},
\qquad
W(m;Q)\ge \frac12\log\frac{Q_{\min}^2}{M^2+Q_0^2/4}-\frac56
\quad (m\le M).
\]

第一式用 \(m/(m^2+Q_0^2u)\le1/(2Q_0\sqrt u)\)。第二式用分子 \(\ge uQ_{\min}^2\)、分母 \(\le M^2+Q_0^2/4\) 及 \(\int_0^1 3u\log u\,dx=-5/6\)。改取 \(M=32000\,\mathrm{GeV}\)，轻区和重区的相对差上界依次是 \(0.008178322\) 与 \(0.008125\)。因此在整段能窗内可统一取

\[
\boxed{W(m;Q)-W(m';Q)\le c W(m;Q),\qquad c=0.00818,\quad
       m,m'\ge0,\quad |m-m'|\le h\le130\,\mathrm{GeV}.}
\]

两区都可将 \(c\) 乘以 \(h/(130\,\mathrm{GeV})\)。在投影中始终以对应的弱双重态 \(Q\) 或 \(L\) 作第一个质量。

## 弱支正性给出的三支极差

用 \(a=2\pi A(Q)\)、\(B=2\pi A_2^0+19t/6\) 与 \(T=2\pi p\cdot A^0/21\)。只有 Dirac 新态时，

\[
\begin{aligned}
p\cdot a={}&-21(t-T)
+\sum_{QUD}\bigl[8(W_Q-W_U)+4(W_Q-W_D)\bigr]
+4\sum_{LE}(W_L-W_E),\\
K={}&2\sum_{QUD} W_Q+\frac23\sum_{LE}W_L<B .
\end{aligned}
\]

第二行来自 \(A_2>0\)。第一行中的累积修正 \(\le6cK\)。整个输入与能量盒上 \(T<16.451166\)、\(21(t-T)>138.06839\)、\(B<296.009\)，而 \(6cB<15\)。由 \(p\cdot\mathbf1=0\) 及正权之和为 \(9\)，若 \(R=\max_i A_i-\min_i A_i\)，则 \(|p\cdot a|\le18\pi R\)。

直接极小化 \(21(t-T)-6cB\) 得更强的统一界。它对 \(t\) 的斜率 \(21-19c>0\)，而对 \(2\pi A_i^0\) 的系数为 \((-5,9-6c,-4)\)。因 \(g_i^{-2}\) 递减，最不利角点取 \(Q=10^{13}\,\mathrm{GeV}\)、\(g=(0.467426,0.63814,1.0553)\)。此处表达式为 \(124.973545365\ldots\)，故

\[
\boxed{R>2.2100\qquad (A_2(Q)>0).}
\]

这也排除所有三支均为正的交点。该论证只在目标 \(Q\) 使用 \(A_2>0\)，无需假设中间能标全程保持正值。

## 标量与弱支额度共同变化

对于最小耦合复双重态 \(H=(1,2)_{1/2}\)，横向标量真空极化的两个三点顶角给 Feynman 参数权 \((1-2x)^2\)，四点顶角补全横向张量。按无质量极限归一化的同点减除为

\[
W_H(m;Q)=\frac32\int_0^1(1-2x)^2
     \log\frac{m^2+uQ^2}{m^2+uQ_0^2}\,dx,\qquad
b_H=(1/10,1/6,0),\quad p\cdot b_H=-1.
\]

该核连续地从 \(W_H(0;Q)=t\) 随质量递减至零。若以有限质量 \(m_{\rm light}\le130\,\mathrm{GeV}\) 替换基线中的单个轻双重态，令 \(\delta=t-W_H(m_{\rm light};Q)\)。则 \(0\le\delta<0.378\)。确切地说，令 \(r=(m_{\rm light}/Q_0)^2\)，用两端的对数差，在 \(0<x\le1/2\) 取 \(u\ge x/2\) 和 \((1-2x)^2\le1\)，得到 \(\delta\le3\int_0^{1/2}\log(1+2r/x)\,dx\)。上限在 \(r=(130/1000)^2\) 为 \(0.377939136\ldots\)。零质量基线对应 \(\delta=0\)。 [标量 Feynman 参数权与有限转换](ch39-relative-dirac-boundary-scheme.md#共同参考绝对校准与全塔求和)

若另外保留有限份复 Higgs 型双重态，记它们的总类空曝光量为 \(S=\sum_H W_H(m_H;Q)\)。扣除它们消耗的弱支额度、补上已有轻模的质量修正，得到

\[
\begin{aligned}
K&< B-(S-\delta)/6,\\
p\cdot a &\le -21(t-T)+6cK+S-\delta
       <-21(t-T)+6cB+(1-c)(S-\delta),\\
R&> \frac{21(t-T)-6cB-(1-c)(S-\delta)}{18\pi}.
\end{aligned}
\]

轻模有限质量使下界变强。\(S\le126.0042\) 时仍足以排除正交点。若额外双重态数目至多为 \(n\)，可用 \(S\le nt\)。对 \(n=1,5\)，代入后的表达式仍在 \(t\) 下端与同一输入角点最小，极差分别 \(>1.8061\)、\(>0.1907\)。这些数为类空有限质量核的保守界，允许额外双重态有任意质量。

对正质量层，可用 \(W_H(m;Q)\le\min(t,(Q^2-Q_0^2)/(20m^2))\)。这里将对数用 \(z=(Q^2-Q_0^2)u/(m^2+Q_0^2u)\) 控制，再用 \(\tfrac32\int_0^1(1-2x)^2u\,dx=1/20\)。有限标量 KK 谱有已知质量和重数时，可直接累加这个界，不必把每层都当成无质量。

只有谱非负性时，任意标量内容可以恢复交点。一个例子取上述最不利角点，记 \(B_i=2\pi A_i^0-b_i t\)、\(D=-p\cdot B_{\rm vec}\)，其中 \(B_{\rm vec}=(B_1,B_2,B_3)\)，并保持 \(\delta=0\)。取六个等质量额外复双重态使 \(S=D=138.068396592\ldots<6t\)，一个等质量 \(QUD\) 块使其共同曝光量为 \(1\)，一个等质量 \(LE\) 块使其共同曝光量为 \(1+3(B_2-B_3)/2-D/4\)，该数位于 \((0,t)\)。各种质量由核的连续单调性实现，费米子仍满足配对。第一条独立差由 \(p\cdot a=0\) 消去，第二条由 \(a_2-a_3=0\) 消去。共同值为 \((B_3-8/3)/(2\pi)=36.5122005\ldots>0\)。更一般地，把额外正谱在 \(a\) 中的扣减记作 \(C_i\ge0\)，则 \(p\cdot a<-21(t-T)+6cB-(1-c)\delta-p\cdot C-6cC_2\)。特定标量或其他带荷态的排除需要相应表示或曝光量的界。

## 尖阈值高能见证及同谱的类空检验

固定提交 \(532584080c047319c10725c6b333f7ebc35a46ad\) 的秩九证书给出 \(N=26\) 的绕数与约 \(1.2666\times10^{10}\,\mathrm{GeV}\) 的低能尖阈值交点。它明确提供六份 \(LE\) 轻层和同线质量差 \(h\)。该固定文本的场表和能标不足以定位指定的高能大重数谱。以下另构造同一机制的高能见证并对同一质量表直接更换核。此见证使用有限四维场表，质量作为输入。 [\(532584080c\) 的秩九正文](https://github.com/the-omega-institute/trureturing-experiments/blob/532584080c047319c10725c6b333f7ebc35a46ad/experiments/ch39-omega-research/replay/ch39-six-short-pairs-bulk-higgs-gauge-witness.md) · [固定有理复算](https://github.com/the-omega-institute/trureturing-experiments/blob/532584080c047319c10725c6b333f7ebc35a46ad/experiments/ch39-omega-research/replay/ch39-six-short-pairs-bulk-higgs-gauge-witness.py)

尖阈值 \(W_{\rm sh}(m;Q)=[\log(Q/\max(m,Q_0))]_+\)。用中心输入，令 \(B_i(t)=2\pi A_i^0-b_it\)。消去只有 \(L\) 的贡献，解得

\[
t_*=\frac{2\pi(5A_1^0-3A_2^0-2A_3^0)}{44},
\quad Q_*=Q_0e^{t_*}=5.00178632189316\ldots\times10^{13}\,\mathrm{GeV},
\quad d_*=\tfrac32[B_2(t_*)-B_3(t_*)]=43.4631140153\ldots .
\]

取 \(N_*=2\times10^{13}\) 份 \(LE\)，令 \(m_E=Q_*\)、\(m_L=Q_*\exp(-d_*/N_*)\)。同块质量差约 \(108.697\,\mathrm{GeV}\)，总尖阈值曝光量为 \((d_*,0)\)。交点共同 \(A_*=38.66617879\ldots\)，沿 \(Q_0\) 到 \(Q_*\) 的尖阈值三支均为正。\(A_1\) 单调下降、\(A_3\) 上升，\(A_2\) 在共同 \(L\) 阈值前上升、随后下降，故检查两端即可。若要求完整五元组，可添同数目的 \(QUD\)，三种质量在 \(Q_*\) 取齐，尖阈值结果保持。 [原相同中心值的两条双重态方程](ch39-three-chiral-vectorlike-resonance-extension.md#四维阈值需要多少双重态)

固定这个 \(Q_*\)、中心输入且只用 \(LE\) 时，交点方程强制每个 \(E\) 的尖阈值曝光为零。因此每个 \(m_E\ge Q_*\)，每个 \(m_L\ge Q_*-h\)。在 \(h=130\,\mathrm{GeV}\) 时，最少份数恰为 \(\lceil d_*/\log[Q_*/(Q_*-h)]\rceil=16\,722\,554\,552\,953\)。下界来自单块最大曝光，取这个份数后调共同 \(m_L\) 即取到总曝光 \(d_*\)。

换用 Ward 核，每份 \(L\) 和 \(E\) 的曝光量都落在 \((0.09,0.092)\)。仅 \(LE\) 块就给 \(A_2(Q_*)<-10^{11}\)。同质量 \(QUD\) 的贡献会使 \(A_2\) 进一步减小。尖阈值在 \(m=Q\) 的相对差可以达到一，因为伴侣的曝光量精确为零。类空核在这个质量处已有有限正曝光，每个靠近折点的弱双重态都消耗弱支额度。全窗的投影界涵盖改选能量、输入、质量和有限重数后的所有正交点。

## 绝对归一化与无限塔

给 \(A(Q)\) 添加一个在 \(Q_0\) 消失的共同局域项 \(P(Q^2)\mathbf1\)，会保持所有耦合差与 1 TeV 读数，但会改变 \(A_2>0\) 隐含的弱支额度。这个自由度甚至能使某些有限配对谱得到正交点。仍取中心输入和 \(Q_*,d_*\)，放置 \(1000\) 个相同 \(LE\) 块，\(m_L=Q_0\)。当 \(m_E\) 从 \(Q_0\) 连续增至 \(Q_0+130\,\mathrm{GeV}\) 时，总差从零涨至 \(d_*\) 以上。后一个比较可对 \(x\in[1/4,3/4]\) 及该质量区间使用

\[
-W'(m)\ \ge\ 6Q_0\frac{11}{96}
\left[\frac{1}{(Q_0+130\,\mathrm{GeV})^2+Q_0^2/4}
      -\frac{1}{Q_0^2+(3/16)Q_*^2}\right] .
\]

令总 \(L\) 曝光为 \(Y_L=1000W(Q_0;Q_*)\)，调到总 \(E\) 曝光 \(Y_L-d_*\)，并使等质量 \(QUD\) 块的总曝光 \(X=Y_L-d_*\)。取 \(1000\) 个这样的夸克块即可实现 \(0<X<1000t_*\)。这时 \(LE\) 的扣减等于纯 \(L\) 曝光 \(d_*\) 加等质量 \(LE\) 曝光 \(X\)。与等质量 \(QUD\) 的贡献合计后，额外扣减是共同方向 \((8/3)X\mathbf1\)。三支相等于 \(A_*-(8/3)X/(2\pi)<0\)。允许自由选择 \(P(s)=\eta(s-Q_0^2)\) 时，大到足以抬高这个共同值的 \(\eta\) 就给出正交点。这个显式例子说明绝对归一化和局域动量项的限定是证明所需的输入。

有限截断必须按**完整配对块**保留质量与重数。可先固定共同标签，再截取有限个标签，每个 \(Q\) 标签各带一枚 \(U,D\)，每个 \(L\) 标签带一枚 \(E\)。简并按份数展开后同样操作。若用质量定义截断，可保留块内最大质量 \(\le\Lambda\) 的整块，或以锚 \(Q,L\) 的质量 \(\le\Lambda\) 保留全块，后者允许伴侣重至 \(\Lambda+h\)。硬切每个表示的 \(\{m_r\le\Lambda\}\) 可能留下无伴侣的边缘态。若采用逐表示硬切，则需证明截下来的各表示存在保持重数的配对，或另算边缘项。例如 \(m_Q=\Lambda-h/2,m_U=m_D=\Lambda+h/2\) 时，仅保留 \(Q\) 的投影项为 \(12W_Q\)，而原块才有相对界。对短磁线的整塔，可在共同磁层指标和经过整数平移配对的格标签上选取有限子集。 [整格及磁层重数的配对构造](ch39-rank-five-light-higgs-proper-time-bound.md#三条短线的整格配对)

若递增的整块截断在给定 \(Q\) 上有逐支有限的非负裸谱和、同一固定边界以及正的极限 \(A_2(Q)\)，上述估计可对绝对和取极限。一般无限 KK 塔的重模 \(W(m;Q)\sim(Q^2-Q_0^2)/(10m^2)\)。映到四维后，若计数随 \(m^4\) 增长，绝对和会发散。相对热迹可以经同源减法收敛，仍需指定绝对 UV 匹配以及局域项才能用弱支正性来约束裸谱和。因此有限结果直接适用于所列有效场表及满足上述收敛条件的极限。UV 重整化无限塔的绝对弱预算需单独证明。计算只涉及实正欧氏动量上一圈截断的逆耦合。数值为负表示该固定模型在该点评估失去正性，不能据此定位传播子极点或判断高圈效应。原 §33.9 的规范与希格斯标定、非微扰手征三代、味谱与重子数破坏、引力与绝对尺度四问仍开放。 [同源相对谱与绝对校准](ch39-relative-dirac-boundary-scheme.md#共同参考绝对校准与全塔求和) · [原书 §33.9 四问](https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [《OMEGA 统一》第十五章](https://github.com/the-omega-institute/trureturing-books/blob/main/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md)

## 复算

在本目录执行下列命令。脚本核对源文件的 SHA-256，复用秩九源脚本的场表、基线与中心输入。它以有理数检验投影系数，用单线程 192 位 Arb 核对余量、角点、标量反例与尖阈值同谱实验。类空积分利用 \(x\in[0,1/2]\) 上被积函数单调，将 512 段左右端和作为两侧界。全质量和全能窗的保证来自上面的解析不等式。 [复算脚本](ch39-spacelike-high-window-arbitrary-multiplicity.py)

~~~sh
python3 -B ch39-spacelike-high-window-arbitrary-multiplicity.py
~~~
