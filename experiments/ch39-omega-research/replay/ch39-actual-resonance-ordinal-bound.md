# 双重态共振相位盒的实际零点序号上界

取经典黎曼假设（RH）为输入。记 $\gamma_n$ 为 $\zeta$ 函数全部正非平凡零点的纵坐标，按高度递增，每个零点按解析重数计。对 b4268aef0 公布的面积 $4\cdot10^{-30}$ 的双钟盒，存在命中其严格内部的编号
$$
1\le n<2^{\,2^{\,2000000000000001}}.
$$
更具体地，设 $U=2^{\,2^{\,2000000000000000}}$，$W=84309477610034541$。对每个实数 $B\ge U$，在 $(B,B+W)$ 内至少有一枚纵坐标使双钟落入盒的严格内部。取 $B=U$ 就得到序号上界。首个命中及具体命中编号仍未定位。这里的条件上界是书面推导，RH 输入可用书库所引的冻结声明。[固定实验 b4268aef0](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [冻结的经典临界线声明](https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json)

## 从任意起点进入双钟盒

沿用原壳的 $\theta_d=\arccos(1-d/1734)$。以周为单位，记
$$
s_1=\frac{\theta_{724}-\theta_{244}}{2\pi},\qquad
s_2=\frac{\theta_{804}-\theta_{244}}{2\pi},\qquad
z(t)=(s_1t,s_2t)\bmod\mathbb Z^2.
$$
原盒是 $(1/3,1/6)+[499,501]^2/10^{15}$，所以中点为 $c=(1/3,1/6)+(500,500)/10^{15}$，两轴半宽均为 $\varepsilon=10^{-15}$ 周。复算从固定脚本读取偏移，与公开时钟定义一起核对。公开六盒证明按第一钟的整数圈数把入盒化成第二钟的圆周旋转。这里在第一钟中线上使用同一旋转，导出可对任意起点使用的有限跨度。[原盒与谱阈值](ch39-three-chiral-vectorlike-resonance-extension.md#完整塔的有理相位盒) · [原双钟](ch39-actual-zero-native-gauge-threshold-resonance-density.md#相对一圈读数) · [六盒的旋转与入边计数](ch39-six-magnetic-box-frequency.md#进入次数与零点编号数)

令 $r=s_2/s_1$。从 $r$ 的连分数取分母首次超过 $3\cdot10^{15}$ 的渐近分数 $p/q$。256 位 Arb 区间及整数最大公因数认证
$$
\frac1{20}<s_j<\frac3{40}\quad(j=1,2),\qquad
\gcd(p,q)=1,\quad |qr-p|<1/q,\qquad
(p,q)=(4784992757021908,4215473880501727).
$$
对任意初相 $\phi$ 和目标相位 $c_2$，$j=0,\ldots,q-1$ 时的 $\phi+jp/q\bmod1$ 正好是平移后的 $q$ 等分格。取离 $c_2$ 最近的一格，圆周距离至多 $1/(2q)$。把 $jp/q$ 换成 $jr$，所选格的位移严格小于 $1/q$。因而某个 $j$ 使 $\phi+jr$ 到 $c_2$ 的圆周距离严格小于 $3/(2q)$。这个格覆盖证明只核对分数及误差，对 $q$ 个格点无需逐一求值。

设 $h=3/(2\cdot10^{14})$。从 $B+h/2$ 起取第一钟首次到达 $c_1\bmod1$ 的高度 $t_0$，它满足 $B+h/2\le t_0<B+h/2+1/s_1$。接下来考察 $t_j=t_0+j/s_1$，$0\le j<q$。第一钟保持在 $c_1\bmod1$，第二钟是初相 $s_2t_0$ 的步长 $r$ 旋转。取上段所选 $j$，令 $a=t_j-h/2$。在闭窗 $[a,a+h]$ 内，两钟相对 $t_j$ 各变化至多 $(3/40)(h/2)$ 周。因此整个窗映入盒的严格内部，因为
$$
\frac{3}{2q}+\frac3{40}\frac h2<\varepsilon.
$$
相位余量超过 $8\cdot10^{-17}$ 周。窗的左端 $a\ge B$，右端小于 $B+q/s_1+h<B+20q+1=B+W$。这一步允许初相任意，包含无法直接数值约化天文高度的情形。

## 从短高度窗读出正零点

取右连续计数 $N(t)=\#\{n:0<\gamma_n\le t\}$，并令
$$
M(t)=\frac{t}{2\pi}\left(\log\frac{t}{2\pi}-1\right)+\frac78,\qquad
C(t)=\frac{24}{25}\frac{\log t}{\log\log t}+\frac1{150t}.
$$
所有对数取自然底。对 $t>2\pi$，Simonič 的推论 1 在 RH 下给出 $|S(t)|\le (24/25)\log t/\log\log t$。Brent、Platt 与 Trudgian 的引理 2 给出计数主项与 $S(t)$ 之间至多 $1/(150t)$ 的余量。先在非零点高度合并两界，再从右趋近任意端点，得到 $|N(t)-M(t)|\le C(t)$。重零点和同高零点都按右侧的完整跳跃计。以下直接给出长度 $h$ 的零点窗阈值。[Simonič，arXiv:2010.13307v2，推论 1](https://arxiv.org/pdf/2010.13307v2) · [Brent–Platt–Trudgian，arXiv:2009.13791，引理 2](https://arxiv.org/pdf/2009.13791) · [公开的显式编号界](ch39-nearby-index-reference.md#逐号高度差与相位余量)

写 $K=2\cdot10^{15}$，$D=10^{18}$，$\ell_0=13\cdot10^{14}$，于是 $U=2^{2^K}>2^{64}>D$。复算核对
$$
\log D>32,\qquad \log\log U=K\log2+\log\log2>\ell_0,\qquad
\log 2<1,\qquad 2<2\pi<7,\qquad \log(2\pi)<2.
$$
对任意 $t\ge U$，记 $x=\log t>32$。由 $M'(v)=\log(v/(2\pi))/(2\pi)$ 在正高度递增，
$$
M(t+h)-M(t)>\frac{15h}{112}\,x .
$$
另一方面 $t+h<2t$，所以 $\log(t+h)<x+1\le(1+1/32)x$，两个端点的 $\log\log$ 均大于 $\ell_0$。两个 Stirling 余量之和至多 $1/(75D)\le x/(75D)$。因此
$$
\begin{aligned}
N(t+h)-N(t)
&\ge M(t+h)-M(t)-C(t)-C(t+h)\\
&>\left[\frac{15h}{112}
  -\frac{24}{25}\frac{2+1/32}{\ell_0}-\frac1{75D}\right]\log t\\
&=\frac{534361}{1050000000000000000000}\log t
>\frac{\log t}{2\cdot10^{15}}>0 .
\end{aligned}
$$
于是每个 $(t,t+h]$ 在 $t\ge U$ 时都有实际零点。将它用于已构造的 $t=a$，便得到落在原盒内部的实际零点。这条推导还覆盖窗端点本身恰为零点的情况。

## 从高度上界到绝对序号

取 $B=U$。因 $W<D<U$，所得命中高度小于 $2U$。对 $t\ge U$，上面的常数也给出 $C(t)<\log t$ 与 $M(t)<(t/2)\log t+1$，故 $N(t)<t\log t$。对 $u\ge16$，函数 $u-2\log(2u)$ 在 $16$ 为正且严格递增。因此
$$
n\le N(2U)<2U\log(2U)<U^2=2^{\,2^{\,K+1}} .
$$
这个上界适用于最早命中编号。给定较低高度的新候选窗时，若直接认证两端计数，窗 $(a,a+h]$ 的全部编号恰为 $N(a)+1,\ldots,N(a+h)$。公开的有限 Dirichlet 证书以这个规则给出了其他钟角上的两个确切编号。本次短窗由覆盖论证保证存在，端点并无逐点计数值。[先定高度窗再读取编号](ch39-window-first-zero-count.md) · [有限 Dirichlet 和及端点计数实例](ch39-two-actual-zeros-finite-dirichlet-count.md)

## 与公开证据的衔接

原盒的无条件正密度结论用逐字符 Landau 公式。非零原钟频率 $\lambda$ 的 $e^{i|\lambda|}$ 是代数数。若 $e^{|\lambda|}$ 是素数幂，则 Gelfond–Schneider 定理使同一个 $e^{i|\lambda|}$ 为超越数。这排除了精确素数幂共振。公开有限频带估计仍需考虑近素数幂主项，其矩形频率误差带有隐含常数。本次上界只用连续旋转覆盖和显式零点计数。[公开的 Landau 主项](ch39-landau-ordinate-density-correction.md#有限字符与原壳双钟) · [公开的有限频带误差](ch39-six-magnetic-box-frequency.md#矩形误差与有限编号范围)

该编号上界适用于 b4268aef0 的扩展模型所用盒。其两个新增轻双重态、六阶扭转和共同质量标尺沿用原证书。c93ba236 的极差下界针对有限类空动量处方下的单份七权塔。两份实验各有自己的谱和匹配边界。原章从同一主联络推出耦合、阈值和选择定则等四问仍开放。[扩展模型的输入](ch39-three-chiral-vectorlike-resonance-extension.md#经典作用与适用范围) · [c93ba236 的单塔排除](https://github.com/the-omega-institute/trureturing-experiments/commit/c93ba23686a3890d7ccfe5c81ff18b636f90c038) · [原书 §33.9](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)

## 复算

在本目录使用 Python 3.12.13 与 python-flint 0.9.0 执行。脚本核对固定输入的 SHA-256，以整数、有理数和单线程 Arb 验证上述严格不等式。高度和编号用整数指数式输出。输出中的 hitting_ordinal 为 null。

~~~sh
python3 -B ch39-actual-resonance-ordinal-bound.py
~~~

本次运行退出码为 0，输出的 height_block 为 84309477610034541，certified_positive_ordinal_strict_upper 为 $2^{\,2^{\,2000000000000001}}$。另行重放了 b4268aef0 的相位盒与完整谱阈值证书，退出码为 0。[本次复算](ch39-actual-resonance-ordinal-bound.py) · [原盒复算](ch39-three-chiral-vectorlike-resonance-extension.py)
