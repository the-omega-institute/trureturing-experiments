# 轻几何 Higgs 的高能交点到弱支一圈极点有多远

在 $10^{13}\le\mu/\mathrm{GeV}\le10^{17}$，只要固定边界的三支尖阈值一圈方程在 $\mu$ 有共同正逆耦合，且几何 Higgs 质量 $h\le130\,\mathrm{GeV}$，允许加入任意有限条原型短磁线。弱支形式极点满足 $\Lambda_2-\mu<1508\,\mathrm{GeV}$，交点高侧的重数加权一圈参数 $b_2g_2^2/(16\pi^2)>3.31\times10^9$。该数值包含任意共同 KK 标尺下的完整费米子塔与一份周期体 Higgs 塔。也可加入指定的平坦四环面 SM 规范非零塔，冻结 Wilson 零标量时两界仍成立。若同时保留至多四份弱、色共同阈值的 Wilson 伴随标量，统一常数为 $4008\,\mathrm{GeV}$ 与 $1.24\times10^9$。结论约束给定一圈模型的正耦合延拓。物理匹配和非微扰演化需要独立计算。 [规范塔的场表与阈值](ch39-native-gauge-bulk-tower-high-window.md)

## 场表、边界与质量配对

固定 $\mu_0=1000\,\mathrm{GeV}$、$t=\log(\mu/\mu_0)$、$A_i=4\pi/g_i^2$，用 $g_1=\sqrt{5/3}\,g_Y$。取 $g_i(\mu_0)$ 的独立闭盒 $(0.467453\pm0.000027,\,0.63811\pm0.00003,\,1.0583\pm0.0030)$。SM 基线 $b=(41/10,-19/6,-7)$ 含三代手征核、规范零模和一份轻 Higgs。一圈分段连续匹配在每个质量阈值开启场 $r$，定义
\[
 W_r(\mu)=\left[\log\frac{\mu}{\max(m_r,\mu_0)}\right]_+,\qquad
 2\pi A_i(\mu)=2\pi A_i^0-b_i t-\sum_r b_{i,r}W_r(\mu).
\]
此处固定表列 $\overline{\rm MS}$ 低能参数，逐阈值在质量点连续匹配，附加有限匹配取零。质量为零的额外 Dirac 对取 $W=t$，未配对的原三代只计入基线一次。几何轻 Higgs 的质量低于 $\mu_0$，故尖阈值下 $W(h)=t$。输入盒由论文边际半宽构成。方案转换、实验联合置信域、额外轻态参与的低能重新拟合及未知 UV 匹配需要各自的输入。 [Antusch、Hinze、Saad 表 2](https://arxiv.org/html/2510.01312v2#Sx1.T2) · [零动量匹配文献](https://arxiv.org/abs/hep-ph/9708255) · [c93ba236 的共同边界与类空减除](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-relative-dirac-boundary-scheme.md)

每条短磁线保留源模型的 $q=6Y$、味符号和共同自旋结构。反转格点吸收味符号后，$(Q,U,D,L,E)$ 的相位系数为 $(1,4,-2,-3,-6)$，公共超荷角为 $d=x_{\rm clock}-y_{\rm clock}$。设 $k$ 是 $3d$ 的一个最近整数，$h=\sqrt2 M|3d-k|$，其中 $M>0$ 是共同 KK 质量单位。对 $(Q,U),(Q,D),(L,E)$ 各自平移整数格点，剩余动量差为 $\pm(3d-k)(1,-1)$。$G_u=\frac13\left(\begin{smallmatrix}4&1\\1&4\end{smallmatrix}\right)$ 使其范数乘 $M$ 恰为 $h$。固定相同磁层，两质量是同一范数去读相差该向量的两点，故 $|m_Q-m_U|,\,|m_Q-m_D|,\,|m_L-m_E|\le h$。同一对的重数相等，基磁层每格点一份，正磁层每格点两份。证明逐格覆盖多层同时开启、相位共振及恰为零的轻层。相位可以来自实际黎曼零点，证明对整个相位环面有效。若用 $e^{i\theta}=(1+i\xi)/(1-i\xi)$ 的 Cayley 坐标给出输入，$\xi=\infty$ 对应 $-1$，同一整格配对也适用于该相位。若仅给出通过二次项抵消后的 Higgs 极点质量，需要另证上述几何动能界。 [b4268aef 的源模型](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [固定源场表与重放](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py) · [整格配对和 Higgs 的几何质量](ch39-light-higgs-minimal-lepton-pair-count.md)

取 $p=(5,-9,4)$，$p\cdot\mathbf 1=0$，$p\cdot b=21$，$T_0=2\pi\,p\cdot A^0/21$，$U=21(t-T_0)$。用 $b_r=4T(r)/3$ 计算 Dirac 指标，$p\cdot b_r=(-12,8,4,-4,4)$，$b_{2,Q}=2$、$b_{2,L}=2/3$。原长磁线与满秩线的额外层各自为等谱完整家族，$b_r$ 相加为 $(8/3,8/3,8/3)$，故投影为零，其绝对屏蔽预算仍保留。短线在投影方程中给出
\[
 \mathcal P=\sum_{\rm 各线、格点、磁层}
 \bigl[8(W_Q-W_U)+4(W_Q-W_D)+4(W_L-W_E)\bigr].
\]
只有物质且无较重 Higgs 层时，交点给 $U=\mathcal P$。对有限正 $M,\mu$，局部谱有限。截断以上全部尖阈值权重恰为零。 [完整正谱的配对、长线和满秩塔](ch39-native-gauge-bulk-tower-high-window.md#一圈边界与配对)

## 截断和凸函数的弦界

令 $a=130\,\mathrm{GeV}$，$F_0=\log(1+a/\mu)$，$F_t=\log(1+a/\mu_0)$，$c=(F_t-F_0)/t$。对任一配对，以 $Q$ 或 $L$ 为基准，记 $w=W(m)$。当 $w=0$ 时，差 $W(m)-W(m')\le0$，不消耗弦界的常数项。若 $w>0$，则 $\max(m,\mu_0)=\mu e^{-w}$，而 $\max(m',\mu_0)\le\max(m,\mu_0)+a$。考虑阈值截断，
\[
 W(m)-W(m')\le\min\{w,\,\log(1+(a/\mu)e^w)\}
                 \le F_0+c w.
\]
第二个不等式是 $f(w)=\log(1+(a/\mu)e^w)$ 在 $[0,t]$ 上的凸弦界，$f''(w)>0$。因此端点恰好 $m=\mu$ 的基准项不计作活跃，即使其配对场已开启。$m\le\mu_0$ 或 $m=0$ 可直接取 $w=t$。

定义 $D=\sum_{Q,L:\,W>0} b_{2,r}$，$S=\sum_{Q,L}b_{2,r}W_r$，两和均计实际重数。$Q$ 的总系数 $8+4=6b_{2,Q}$，$L$ 的系数 $4=6b_{2,L}$，于是
\[
 \mathcal P\le6 F_0 D+6c S,\qquad
 B_2=2\pi A_2^0+\tfrac{19}{6}t,\qquad Y=2\pi A_* .
\]
无额外玻色场时 $0<Y\le B_2$，$S\le B_2-Y$。特别地
\[
 21(t-T_0)<6 F_0 D+6(B_2/t)(F_t-F_0).
\]
这个较弱的式子已迫使交点高侧有大正斜率系数。保留 $Y$ 在预算中的扣减会给出更小的极点距离。

## 任意交点的距离与圈参数

写 $J\le\mathcal P$、$S\le B-Y$，其中 $B$ 是相应弱支预算的上界。若从交点向上到待证终点的一圈 $b_2(\nu)\ge D-d_2$，定义
\[
 r=\frac{6F_0 B}{J-6F_0d_2},\qquad
 J-6cB-6F_0 d_2>0 .
\]
由 $Y>0$ 与 $Y\le B$ 得
\[
 \frac{b_2(\nu)}{Y}
 \ge \frac{J-6cB-6F_0d_2}{6F_0Y}+\frac{c}{F_0}
 \ge \frac1r.
\]
这里分母中的 $Y$ 取交点值。对 $s=\log(\nu/\mu)\ge0$ 积分得 $2\pi A_2(\nu)\le Y(1-s/r)$。若斜率估计覆盖候选区间 $[\mu,\mu e^r]$，连续性保证第一个弱支零点满足
\[
 \log(\Lambda_2/\mu)\le r,\qquad \Lambda_2-\mu\le\mu(e^r-1).
\]
弱支的分段一圈耦合在每段按分式变换演化。由一段的左端 $g^2$ 向前运行 $s$，得 $g^2/(1-b_2 g^2s/(8\pi^2))$。跨阈值连续拼接等于在逆耦合坐标累加区间斜率，分母为零对应弱支的无穷远端点。交点高侧及其后的任一正弱支点满足
\[
 \eta_2(\nu)=\frac{b_2(\nu)g_2^2(\nu)}{16\pi^2}
           =\frac{b_2(\nu)}{2[2\pi A_2(\nu)]}\ge\frac1{2r}.
\]
在 $0\le s<r$ 时可把下界强化为 $1/[2r(1-s/r)]$。定义 $\eta_2$ 等同于在每个分段内取 $\tfrac12\,d\log g_2^2/d\log\nu$。阈值本身取高侧导数。按活跃短线物质的二次迹定义的参数 $\sum T_2(r)g_2^2/(16\pi^2)$ 至少是同一保守下界的 $3/4$，因为 $\sum T_2=3D/4$。这些重数加权量描述真空极化对数的系数及一圈方程的变化率。高圈系数和非微扰谱需要另外计算。

无额外玻色场时取 $J=U$、$B=B_2$、$d_2=19/6$。所有在 $\mu$ 有正曝光的 $Q,L$ 在更高能量持续开启，其余正物质只增加 $b_2$。任意 $t>0$ 如满足上述显式不等式，距极点的对数上界为
\[
 r_{\rm mat}(t)=\frac{6F_0 B_2}{21(t-T_0)-19F_0}.
\]
本输入盒从 $t=17$ 起即满足充分条件。验证时用 $c\le F_t/t$，$B_2/t$ 与 $F_0$ 非增，且 $U$ 随 $t$ 增加。秩九文献的 $1.2666\times10^{10}\,\mathrm{GeV}$ 交点低于本文的高能窗。源秩五见证的 $5.00\times10^{13}\,\mathrm{GeV}$ 交点在窗内，但其相位盒 $d\simeq1/6$，给周期体 Higgs 几何质量 $h\simeq M/\sqrt2$。 [低能窗秩九交点](ch39-six-short-pairs-bulk-higgs-gauge-witness.md) · [源秩五见证的几何 Higgs 质量](ch39-native-gauge-bulk-tower-high-window.md#原见证有效理论范围与复算)

## 任意 KK 标尺下的一份 Higgs 塔

无额外 Higgs 层时，上式对任意共同 $M$ 已成立。保留一份完整周期体 Higgs 的正 KK 层，记其额外曝光总和为 $H$，其投影修正为 $+H$，并从 $B_2$ 扣去 $H/6$。扣除原满秩线正塔的弱屏蔽 $C$ 后，可取 $J=U-H,\ B=B_2-C-H/6$。下列统一估计使用实际未减去共同项的正物质屏蔽。只保留相对塔而交由其他匹配项承担绝对耦合的方案需重新给出预算。

写 $x=\mu/M$。源满秩线的磁步长为 $\omega=\sqrt3/\pi$、$\omega'=\sqrt{15}/\pi$。正手征三重轨道简并在 $j\omega+k\omega'$ 上乘 $1+\mathbf1_{j,k\ge1}$。未翻转的自旋通道从 $(0,0)$ 开始，两个自旋都翻转的同手征通道从 $(1,1)$ 开始。零层剔除后，每个 $(j,k)$ 的完整家族三支系数均为 $8(1+\mathbf1_{j,k\ge1})$。特别地，超荷逆耦合为正给 $C<2\pi A_1^0-(41/10)t<267$。在 $x=13/4$，仅此塔已给 $C>327$，且检验中所有使用的质量都高于 $\mu_0$。对固定 $\mu$ 把 $x$ 增大时，曝光单调增加，即使质量降到 $\mu_0$ 以下也成立。于是每个正交点都有 $x<13/4$。规范塔的超荷系数为零，故同一论证也覆盖后节的规范塔。 [源满秩振子、磁步长和轨道简并](ch39-three-chiral-vectorlike-resonance-extension.md#完整塔的有理相位盒) · [满秩线等谱以及三代的计入](ch39-two-actual-native-dirac-determinant-thresholds.md#热迹与行列式)

对 $n\in\mathbb Z^4\setminus\{0\}$，记 $k_n=|n|^2+(\sum_i n_i)^2$。标量质量满足 $m_{H,n}\ge M\sqrt{k_n}-h\ge(1-10^{-10})M\sqrt{k_n}$。只需 $k_n\le10$ 的五壳，每个有符号 $n$ 对应一份复双重态。写 $\bar H(x)=\sum_{n\ne0}[\log(x/((1-10^{-10})\sqrt{k_n}))]_+$，则 $H\le\bar H(x)<60$。对于下表每个移动后壳阈值，左侧已开启的满秩振子权给出 $C$ 对 $\log x$ 的斜率下界。第三列是 $\bar H$ 的高侧斜率。

| $k_n$ | 该壳重数 | $\bar H$ 累计斜率 | $C$ 已开启斜率下界 |
| ---: | ---: | ---: | ---: |
| 2 | 20 | 20 | 48 |
| 4 | 30 | 50 | 192 |
| 6 | 60 | 110 | 416 |
| 8 | 60 | 170 | 768 |
| 10 | 120 | 290 | 1168 |

$C\ge0$ 在首壳前已成立，之后每段 $C$ 的斜率至少为 $\bar H$ 的两倍。故在所需全域 $C\ge2H$。这一步允许 $M$ 很高使 $H=C=0$，也允许许多磁层开启。复算枚举 $|n_i|\le3$，域外平方范数至少为 $16$，而 $k_n$ 均为偶数。满秩振子的指标 $j,k$ 从 $0$ 取至 $21$ 且去掉 $(0,0)$，更大的指标即使只取较小步长也超过 $(13/4)^2$。

因此 $B\le B_2-\tfrac{13}{6}H$。整个能窗有 $U-H-6cB-19F_0>68$，并且 $\tfrac{13}{6}(U-19F_0)>B_2$。后一个比较可在低能端检查 $B_2/(U-19F_0)$ 的上包络，其分母用 $F_0\le a/10^{13}\,\mathrm{GeV}$ 的固定上界。把 $B$ 与 $J$ 代回 $r$ 即得
\[
 \frac{6F_0(B_2-C-H/6)}{U-H-19F_0}
 \le \frac{6F_0 B_2}{U-19F_0}.
\]
故这座 Higgs 塔在任意共同 KK 标尺上均不放宽距离或圈参数的主界。解析覆盖用了源满秩塔仍在同一标尺、三代已进基线、其正谱逐层带完整家族的事实。

## 规范 KK、Wilson 标量及额外场的阈值

取源四环面的 SM 规范塔，伴随和乐平凡。每个有符号非零动量 $n$ 包含矢量、鬼和内部规范分量，合计 $b^G=(0,-6,-9)$，质量 $M\sqrt{k_n}$。同一内分量的弱与色 Wilson 伴随标量取共同质量或共同冻结，每份系数 $(0,1/3,1/2)$。记非零规范层曝光为 $K$，Wilson 曝光为 $Z$。完全冻结时 $Z=0$，至多四份共同质量时 $0\le Z\le4t$。有
\[
 \mathcal P=U-Z+18K-H,\qquad S\le B_2+6K-Z/3-Y .
\]
其中 \(H=0\) 也覆盖省去 Higgs 正塔的情形。上节的质量下界给 $H\le K+\epsilon_H$，$\epsilon_H=3\times10^{-8}$。对每个 $n$，最多少掉 $10^{-10}$ 的质量比例，曝光增量至多 $-\log(1-10^{-10})$，即使仅 $H$ 已开启也一样。至多 290 个指标贡献，故误差小于 $\epsilon_H$。 [规范系数、真实傅里叶模以及 Wilson 零标量](ch39-native-gauge-bulk-tower-high-window.md#局部八维作用与规范模计数)

先在固定的候选区间 $[\mu,\mu+5000\,\mathrm{GeV}]$ 作斜率比较。已经证明 $x<13/4$，故该段的 $\nu/M<\sqrt{12}$，包括有规范层恰在交点或之后开启的情形。最多 290 份规范非零模能反屏蔽，每份在弱支减 $6$。定义 $d_G=19/6+6\cdot290$，于是全段有 $b_2(\nu)\ge D-d_G$。选择
\[
 B=B_2+6K-Z/3,\qquad J=U-Z+17K-\epsilon_H,\qquad d_2=d_G .
\]
条件 $J-6cB-6F_0d_G>25$ 由 $K<60,\ B_2<297,\ U-Z>45.96,\ c\le F_t/\log(10^{10})$ 给出。利用 $17(B_2-Z/3)>6U$，可知
\[
 \frac{B_2+6K-Z/3}{U-Z+17K-\epsilon_H-6F_0d_G}
 \le \frac{B_2-Z/3}{U-Z-\epsilon_H-6F_0d_G}.
\]
右侧随 $Z$ 增加，因为 $B_2>U/3$。因此固定上限 $Z\le q t$ 时，可在右侧取 $Z=q t$，其中 $q=0$ 或 $4$ 足以给出两个端点包络。所得距离小于 $5000\,\mathrm{GeV}$，所以用于推导的斜率区间已经包含候选极点。未假定规范模式在交点以上保持关闭。

在 $M\ge10\mu$ 时，首个非零规范质量为 $\sqrt2M$，非零 Higgs KK 层质量至少 $\sqrt2M-h$，两者一直高于本文的候选端点。更一般地，给定距离 $L$，条件 $M>(\mu+L+h)/\sqrt2$ 足以让这两塔到 $\mu+L$ 都不开启。可用规范塔的实际阈值删去未开启反屏蔽项。Wilson 零标量如已保留，仍要在交点方程计 $Z$。对其他已指定的额外场，可直接使用 $J=U+\sum p\cdot b_r W_r$、$B=B_2-\sum b_{2,r}W_r$，和候选区间
\[
 d_2=\tfrac{19}{6}+\sup_{\nu}\sum_{\text{额外反屏蔽场}:\,m_r\le\nu}|b_{2,r}|.
\]
这两项求和排除已在 $\mathcal P$ 内计入的短线表示，等谱完整家族可从 $B$ 中扣除或作为未使用的正屏蔽。若所有反屏蔽场的质量大于候选端点，第二项为零。只在候选端点检验区间阈值与 $J-6cB-6F_0d_2>0$ 即可应用通式。弱、色 Wilson 标量独立劈裂、一般矢量或无限未指定反屏蔽谱需用自己的 $p\cdot b_r$ 和阈值。额外带荷玻色场若在交点前开启，可以改变投影的必要量，必须在比较中保留其曝光。

## 常数、Cayley 复算与可延拓能窗

令 $C_{2,\max}=193.92754$、$T_{\max}=16.45117$，这两个有理上界分别包住 $2\pi A_2^0$ 与 $T_0$。令 $a=130\,\mathrm{GeV}$、$\mu_{\min}=10^{13}\,\mathrm{GeV}$，定义
\[
 L_q(t)=
 \frac{6a[C_{2,\max}+(19/6-q/3)t]}
 {(21-q)t-21T_{\max}-\epsilon_H-6(a/\mu_{\min})d_G}.
\]
上文所有情形均有 $r\le L_q(t)/\mu$，其中无规范塔的一份 Higgs 情形也可用 $q=0$。分式分母全窗为正。对 $t$ 求导时其分子的常号为负，故 $L_q(t)$ 严格下降。用 $e^v-1\le v/(1-v)$ 于 $0\le v<1$，得到对于每个 $t$ 的界
\[
 \Lambda_2-\mu\le\frac{L_q(t)}{1-L_q(t)/\mu},\qquad
 \eta_2(\mu^+)\ge\frac{\mu}{2L_q(t)}.
\]
距离右侧递减，圈参数右侧递增。表中每行的常数适用于该行能量至 $10^{17}\,\mathrm{GeV}$ 的整个闭区间。零拷贝列包含不加规范塔或冻结其 Wilson 标量的情形，四拷贝列覆盖至多四份共同阈值 Wilson 标量。

| 交点能量下端 $\mathrm{GeV}$ | $q=0$ 距离上界 $\mathrm{GeV}$ | $q=0$ 圈参数下界 | $q=4$ 距离上界 $\mathrm{GeV}$ | $q=4$ 圈参数下界 |
| ---: | ---: | ---: | ---: | ---: |
| $10^{13}$ | 1508 | $3.31\times10^9$ | 4008 | $1.24\times10^9$ |
| $10^{14}$ | 1147 | $4.35\times10^{10}$ | 2203 | $2.26\times10^{10}$ |
| $10^{15}$ | 935 | $5.34\times10^{11}$ | 1536 | $3.25\times10^{11}$ |
| $10^{16}$ | 796 | $6.28\times10^{12}$ | 1188 | $4.20\times10^{12}$ |
| $10^{17}$ | 697 | $7.17\times10^{13}$ | 975 | $5.13\times10^{13}$ |

如读数是按树级弱荷归一的交换系数 $g_2^2$，要求交点后该系数保持在交点值的 $R>1$ 倍以内，则该一圈模型最多容许 $\mu[\exp((1-1/R)r)-1]$ 的连续正弱支延拓。若另一支先失去正性，可共同延拓的区间更短。$q=0$ 时，交点后 $\Delta\mu<754\,\mathrm{GeV}$ 已达到两倍读数阈值。若要求 $\eta_2\le1$，交点高侧本身已经超出此范围。以上量都不依赖新增秩。该交换系数是指定方案的量，若要预测实验截面、衰变率或物理截止，仍需固定可观测量、破缺谱、完整振幅和匹配，并控制微扰展开。固有时与类空核的阈值平滑，故这里的活跃集合、弦截断和分段斜率证书只用于尖阈值。 [物理振幅、有限转换与共同匹配的区别](ch39-relative-dirac-boundary-scheme.md#类空读数与单个-dirac-层的有限转换)

复算以单线程 192 位 Arb 检查八个边界顶点、完整家族与投影权、振子和五个正 KK 壳、比较余量及表中向外取整的常数。对用于连续能窗的两个对数，另用有理 Cayley 变量 $u=(x-1)/(x+1)$ 独立核算。把 $x$ 按二次幂约到 $[1,2]$ 后，$\log x=2\sum_{j\ge0}u^{2j+1}/(2j+1)$。保留前 48 项，余项在 $[0,\,2u^{97}/(97(1-u^2))]$，从而检查 $\log(10^{10})>23.02585092994$、$\log(1.13)<0.122217633$。这项核查用精确有理数。表内能量端点、正斜率和指数转换由有向区间核对。表中是统一上界，无需假设某个完整谱能逼近这些常数。 [复算程序](ch39-all-crossings-weak-landau-distance.py)

在已有连续相位见证中，$\mu=10^{14}\,\mathrm{GeV}$、$M=10^{16}\,\mathrm{GeV}$、$h=100\,\mathrm{GeV}$，$48\times10^{12}$ 个夸克对偶线对各给一个活跃 $Q$，另有五个活跃的 $L$。在原根盒上以 $Y$ 的单调性取四个角，交点后一圈弱支在 $\mu+100\,\mathrm{GeV}$ 开启最后一条对偶线的 $L$，随后在 $\mu+(125.5,126.5)\,\mathrm{GeV}$ 穿零。该根盒来自原模型的端面符号和连续性，实际零点精确命中仍开放。 [原连续相位见证与根盒](ch39-light-higgs-minimal-lepton-pair-count.md#任意线数时的尖阈值反例)

在本目录用 Python 和 python-flint 0.9.0 运行。此次新证书及四个相邻证书均退出 0。

~~~sh
python3 -B ch39-all-crossings-weak-landau-distance.py
python3 -B ch39-three-chiral-vectorlike-resonance-extension.py
python3 -B ch39-relative-dirac-boundary-scheme.py
python3 -B ch39-light-higgs-minimal-lepton-pair-count.py
python3 -B ch39-native-gauge-bulk-tower-high-window.py
~~~

原 §33.9 的四问仍开放，包括从同一主联络无拟合地导出规范阈值与电弱标定、格点手征三代、味谱与重子选择定则，以及洛伦兹引力与绝对尺度。本文给出第一问一个固定一圈模型的必要条件。 [原书四问](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [《OMEGA 统一》总账](https://github.com/the-omega-institute/trureturing-books/blob/main/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md)
