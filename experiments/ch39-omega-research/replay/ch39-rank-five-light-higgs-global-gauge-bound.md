# 轻的体 Higgs 排除秩五模型的全相位一圈交汇

在原生秩五连续 Dirac 模型中，固定公开的 1 TeV 三支边际输入盒，取 \(10^3\le\mu/{\rm GeV}\le10^{15}\)、\(M_{\rm KK}\ge10^{16}\,{\rm GeV}\)，对额外四维态使用连续分段的一圈尖阈值。加入同一体几何上的轻 Higgs 条件 \(m_H^{\rm geom}\le130\,{\rm GeV}\) 后，任意相位、任意共同费米子自旋结构都没有三支交点。即使三条短线的味角可以任意变化，三支逆耦合的极差也大于 \(0.26496396\)。在固定六阶扭转的原秩五模型中，极差大于 \(1.37964589\)。[固定秩五模型 b4268aef0](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [公开输入盒 430686b8d](https://github.com/the-omega-institute/trureturing-experiments/commit/430686b8d) · [数值复算](ch39-rank-five-light-higgs-global-gauge-bound.py)

## 体 Higgs 条件与相位距离

周期为一的四环面取 \(G_0=I_4-\mathbf1\mathbf1^{\mathsf T}/5\)，超荷中心的平坦角色为 \(\chi=d(e^3-e^4)\)。在原钟角上 \(d=x-y\bmod1\)。假定单个标准模型 Higgs 双重态是味中性的周期体标量，超荷 \(q_H=6Y_H=3\)，并与同一联络最小耦合。若内部算子的共同换算是 \(m=M\sqrt{\lambda}\)，动量中的 \(2\pi\) 给出 \(M_{\rm KK}=2\pi M\)。标量的平坦协变 Laplace 算子以同一个 \(M_{\rm KK}\) 定标。由于 \(G_0^{-1}=I_4+\mathbf1\mathbf1^{\mathsf T}\)，对 \((0,0,3d,-3d)\) 的每个整格提升，欧氏平方至少为 \(2\|3d\|_{\mathbb R/\mathbb Z}^2\)。令后三、四坐标用互为相反数的最近整数提升，两坐标和为零，附加的平方项也为零，达到该下界。因此

\[
m_H^{\rm geom}=M_{\rm KK}\sqrt{2}\,\|3d\|_{\mathbb R/\mathbb Z}.
\]

这里 \(m_H^{\rm geom}\) 是四维二次项中来自内部动能的正质量尺度。定理直接约束此尺度。若用轻 Higgs 的物理质量作为约 \(130\,{\rm GeV}\) 的几何上界，须采用额外的紫外质量匹配假设，要求这个贡献本身保持在弱尺度，且没有裸二次项或其他负贡献抵消较大的几何项。破缺相的极点质量还取决于有效势和自能，单凭实测极点质量无法推出上述不等式。膜上局域的 Higgs 不受这里的体动量公式约束。允许二次项抵消的体模型也可以绕过轻几何质量条件。在最低允许的 KK 标尺处，\(130\,{\rm GeV}\) 要求 \(\|3d\|_{\mathbb R/\mathbb Z}<9.193\times10^{-15}\)，更高的标尺进一步收紧此角宽。[短线超荷角色与标尺](ch39-hypercharge-from-native-short-flavor-line.md) · [原有限窗的质量换算](ch39-global-finite-energy-dirac-threshold-window.md#精确热谱和投影)

在任意一条曲率为 \(\pm u=\pm e^{12}\) 的短线上，磁零格由 \(E_3,E_4\) 生成，倒格为 \(G=\frac13\bigl(\begin{smallmatrix}4&1\\1&4\end{smallmatrix}\bigr)\)。记 \(e=(1,-1)\)，任意平坦味角为 \(h\)，共同半整数自旋限制为 \(s\)。五个完整多重态 \(j=(Q,U,D,L,E)=(Q,u^c,d^c,L,e^c)\) 的磁基态角是

\[
a_j=\epsilon_j h+q_j d e+s,\qquad
q=(1,-4,2,-3,6),\quad \epsilon=(+,-,-,+,-).
\]

记 \(\mathrm d_G\) 为 \(G\) 范数诱导的二维商环面距离。乘上 \(\epsilon_j\) 保持到格点的距离，且 \(\epsilon_j s=s\bmod\mathbb Z^2\)，因此可用共同角 \(h+s\) 加上 \(r_j d e\)，其中 \(r=\epsilon q=(1,4,-2,-3,-6)\)。\(U-Q,\ D-Q,\ E-L\) 的 \(r\) 差分别为 \(3,-3,-3\)。因 \(G\succeq I\) 且 \(G e=e\)，独立取两坐标最近整数可达到 \(\mathrm d_G(3d e,0)=\sqrt2\|3d\|_{\mathbb R/\mathbb Z}\)。用反三角不等式比较 \(m_j=M_{\rm KK}\mathrm d_G(a_j,0)\)，得到

\[
|m_U-m_Q|,\quad |m_D-m_Q|,\quad |m_E-m_L|\ \le\ m_H^{\rm geom}.
\]

该比较允许三条短线分别有不同的 \(h\)，也覆盖反向磁线、相位落在整格和最近点并列的情形。带荷表示须共享费米子自旋结构，Higgs 取周期玻色边界。[味符号、全谱与磁基态重数](ch39-hypercharge-from-native-short-flavor-line.md#商群表示与实际三重核)

## 完整阈值账本

固定源模型共有通量 \((u,v,w,u,-u)\)，其中 \(v=\sqrt5\,\star_{G_0}u\)、\(w=-u-v\)。长线 \(v\) 的磁零格基为 \(E_1-E_2,\ 3E_1+E_3+E_4\)，\(\chi\) 在两者上均为零。味对偶在固定自旋下给等谱，故长线的五个表示在每层成完整家族。满秩 \(w\) 线上的平坦扭转可由磁平移去除，对偶也给等谱。它的三重净手征核已计入 SM，其正层同样给完整家族。两线逐层都有 \(\sum_j T_i(j)=2\) 对三支相等，因而在 \(J\) 中精确抵消。长线若有额外零 Dirac 层也按完整家族处理。[长线零格、满秩磁平移与核](ch39-two-actual-native-dirac-determinant-thresholds.md#热迹与行列式) · [完整家族指标](ch39-global-finite-energy-dirac-threshold-window.md#精确热谱和投影)

短线磁激发的归一化平方质量至少为 \(\sqrt3/\pi>1/2\)。两个不同的短线自由整数动量的 \(G\) 距离至少为 \(1\)，所以各表示在每条短线上最多一个动量的质量不超过 \(\mu\le M_{\rm KK}/10\)。磁基态的横向磁线次数绝对值为 \(1\)，每个这样的动量只给一个四维 Dirac 多重态。左右手组成一对，在零质量处同样按一个额外 Dirac 态计。两套弱分量和颜色简并由表示的 Dynkin 指标计入。若加入 \(N^c\)，其三个指标为零。Higgs 的最轻双重态计入 SM 的 \(b\)，在本文给出质量界的范围内其余体标量动量的质量至少为 \(M_{\rm KK}-m_H^{\rm geom}>\mu\)。若同时从这张周期环面读取 SM 伴随规范场的 KK 层，中心角色对伴随表示作用平凡，其非零自由动量质量至少为 \(M_{\rm KK}\)。[短线正层及原模型 Dirac 对计数](ch39-three-chiral-vectorlike-resonance-extension.md#线共轭和原三代)

对于固定六阶扭转 \(\kappa=(1/6,1/3)\)，原短线的味角为 \(z=(x,y)\)，两条新增线为 \(\pm(z+\kappa)\)。用味符号归一后，新增负线可再整体翻转相位，且共同 \(s\) 模整格不变。这样任一表示在原线上的相位坐标和模一为 \(x+y+s_1+s_2\)，在两条新增线上均多出 \(1/2\)。若某条短线上有活跃质量层，存在一个 \(G\) 范数不超过 \(\mu/M_{\rm KK}\le1/10\) 的相位提升；它的坐标和绝对值至多为 \(\sqrt{6/5}/10\)。两种坐标和相差半周，\(2\sqrt{6/5}/10<1/2\)，故原短线与任一新增短线不能同时活跃。这个固定扭转至多有两条短线活跃。一般平坦味角的论证保留三条。[固定六阶扭转与谱](ch39-three-chiral-vectorlike-resonance-extension.md#线共轭和原三代)

## 投影、符号和全盒比较

用 \(A_i=4\pi/g_i^2\)、\(g_1=\sqrt{5/3}\,g_Y\)，以 \(b=(41/10,-19/6,-7)\) 跑动未破缺的 SM 基线。令

\[
t=\log(\mu/\mu_0),\quad \mu_0=10^3\,{\rm GeV},\quad
J=w\cdot A,\quad w=(23/6,-111/10,109/15).
\]

\(w\) 消去共同方向和 \(b\)。一个 Dirac 多重态的尖阈值是

\[
W_j=[\log(\mu/\max(m_j,\mu_0))]_+,\qquad
\delta A_i=-\frac{2}{3\pi}T_i(j)W_j.
\]

\(T_1=\frac35Y^2\dim R_3\dim R_2\)，\(T_2,T_3\) 用基本表示指标 \(1/2\) 并乘旁观维数。于是 \(c_j=w\cdot T(j)=(-9,6.7,4.4,-4.4,2.3)\)，其中 \(c_Q+c_U+c_D=2.1\)、\(c_L+c_E=-2.1\)。每条短线对 \(J\) 的增益是 \(2S/(3\pi)\)，其中

\[
S=9W_Q-6.7W_U-4.4W_D+4.4W_L-2.3W_E.
\]

若在较高质量的上界试算中对 SM Higgs 自身也做尖阈值，共同边界下 \(J\) 只会更低。一个复标量的 \(b^H=T^H/3\)，其中 \(T^H=(3/10,1/2,0)\)，故相对含无质量 Higgs 的基线，变化为 \((11/(15\pi))(W_H-t)\le0\)。

从同一 \(1\,{\rm TeV}\) 边界出发，采用闭盒 \(g_1\in[0.467426,0.467480]\)、\(g_2\in[0.63808,0.63814]\)、\(g_3\in[1.0553,1.0613]\)。逐坐标单调性给出最小所需增益

\[
J_*=\min_g[-J(\mu_0)]
 =-4\pi\sum_i\frac{w_i}{(0.467426,\ 0.63814,\ 1.0553)_i^2}
 =40.06000838261947\ldots .
\]

这里把三个 SM 提取的边际区间作为确定性联合扰动域，运行使用盒内给定边界与零有限匹配的尖阈值。\(c93ba2368\) 的类空真空极化采用不同阈值核，且例证为单塔。若轻新态改变低能参数的实验提取，新的边界拟合须另行求得。[表 2 与提取约定](https://arxiv.org/html/2510.01312v2#Sx1.T2) · [430686b8d 的秩五输入盒](https://github.com/the-omega-institute/trureturing-experiments/commit/430686b8d) · [c93ba2368 的固定边界与类空单塔](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-spacelike-vacuum-polarization-dirac-thresholds.md)

令 \(\ell=m_H^{\rm geom}/\mu_0,\ \eta=\log(1+\ell)\)。若一对质量相差至多 \(m_H^{\rm geom}\)，截在 \(\mu_0\) 以上的质量比至多 \(1+\ell\)，再截到能窗上端和下端可得 \(|W_i-W_j|\le\min(t,\eta)\)。将 \(S\) 写为

\[
2.1(W_L-W_Q)+6.7(W_Q-W_U)+4.4(W_Q-W_D)+2.3(W_L-W_E),
\]

就得到题给的 \(S\le 2.1t+13.4\min(t,\eta)\)。令 \(t_{\max}=\log(10^{12})\)，以三条短线计，在 \(m_H^{\rm geom}\le130\,{\rm GeV}\) 时 \(\Delta J\le (2/\pi)(2.1t_{\max}+13.4\eta)<37.98255675<38.2\)。对任意 \(A\)，因为 \(w\cdot\mathbf 1=0\)，从 \(A_i\) 中减去最小值后可直接估计

\[
|J|\le (111/10)(\max_i A_i-\min_i A_i).
\]

因此仅用题给上界已得到极差大于 \(0.1871578\)。

## 同时利用暴露量的两个截断

令 \(R=e^t\)、\(R_{\max}=10^{12}\)。对 \(\ell<R_{\max}-1\)，只用三对质量差约束和尖阈值形状，任意 \(0\le t\le t_{\max}\) 的每线最优上界为

\[
S\ \le\
F(\ell)=\max\!\left\{13.4\eta,\
                  2.1t_{\max}+2.3\eta
                  +9\log\frac{R_{\max}}{R_{\max}-\ell}\right\}.
\]

当 \(t\le\eta\) 时，丢弃 \(S\) 中的负项即得 \(S\le13.4t\)。当 \(t\ge\eta\) 时，轻子部分至多 \(2.1t+2.3\eta\)，由 \(m_L=\mu_0,\ m_E=\mu_0(1+\ell)\) 达到。对夸克部分，给定 \(a=m_Q/\mu_0\) 后，把 \(m_U,m_D\) 取至上界 \(\mu_0(a+\ell)\) 使其最大。\(a\le1\) 时上界在 \(a=1\) 达到。\(1\le a\le R-\ell\) 时该部分为

\[
-2.1t-9\log a+11.1\log(a+\ell).
\]

导数的符号由 \(2.1 a-9\ell\) 决定，最大值在端点。\(a\ge R-\ell\) 时 \(U,D\) 的贡献为零且 \(W_Q\) 非增。因此夸克部分的最大值为 \(11.1\eta-2.1t\) 和 \(9\log(R/(R-\ell))\) 中较大的一项。加上轻子部分，前一项成为 \(13.4\eta\)，后一项 \(2.1t+2.3\eta+9\log(e^t/(e^t-\ell))\) 在 \(t\) 上凸，其最大值在 \(\eta\) 或 \(t_{\max}\) 处。两边各有独立质量见证，因此 \(F\) 是放宽为这些质量差约束之后的最优单线界。

用 \(n=3\) 或 \(n=2\) 条活跃短线，总增益至多 \(2nF/(3\pi)\)。下表的质量上限是相应证书的严格排除区间上端，由上界等于 \(J_*\) 定义。根所在的小区间为有向包围。取低端仍有严格排除。超过该根时，证书的比较失去判别力，实际相位的 \(J\) 还须满足更强的共同谱约束及第二个独立交汇方程。

| 上界使用的条件 | \(130\,{\rm GeV}\) 时 \(\Delta J\) 上界 | \(130\,{\rm GeV}\) 时逆耦合极差下界 | 零余量质量根的包围（GeV） |
| --- | ---: | ---: | ---: |
| 原估计，三条短线 | \(37.98255675\) | \(0.1871578\) | \((441.586157,441.586158)\) |
| 优化质量差上界，三条短线 | \(37.11890836\) | \(0.26496396\) | \((7422.076226,7422.076227)\) |
| 优化质量差上界，源模型固定扭转 | \(24.74593891\) | \(1.37964589\) | \((1144925.615443,1144925.615444)\) |

在 \(130\,{\rm GeV}\) 时最后一行给出 \(J<-15.31406947\)。三线原估计的质量根有闭式 \(\mu_0\{\exp[(\pi J_*/2-2.1t_{\max})/13.4]-1\}\)。三线优化界的根由 \(F\) 的第二项给出。两线优化界的根由第一项给出，等于 \(\mu_0[\exp(3\pi J_*/(4\cdot13.4))-1]\)。

## 复算与章内范围

在本目录运行下面命令。默认执行单线程 192 位 Arb 和独立的有理数区间路径。已核对上游谱、输入盒和类空边界文件的 SHA-256，并重新从表示计算指标、最有利角点、增益与三个根的包围。两条数值路径均通过，退出码为 0。只装标准库时，加 --rational-only 可运行有理数路径。[复算脚本](ch39-rank-five-light-higgs-global-gauge-bound.py)

~~~sh
python3 -B ch39-rank-five-light-higgs-global-gauge-bound.py
~~~

有理数路径把对数的自变量缩放为 \(2^k v\)，\(1\le v<2\)，用 \(z=(v-1)/(v+1)\) 的 \(2\operatorname{atanh}(z)\) 正项级数求界。保留 \(N=48\) 项后，尾项至多 \(2z^{2N+1}/[(2N+1)(1-z^2)]\)，\(\log2\) 用 \(z=1/3\)。\(\pi\) 由 Machin 恒等式和交错余项包围。所有根区间用两端严格异号验证。

原双重态共振盒在 \(d=1/6+(\delta_x-\delta_y)\) 附近，\(\|3d\|_{\mathbb R/\mathbb Z}\) 接近 \(1/2\)，此体 Higgs 的几何质量接近 \(M_{\rm KK}/\sqrt2\)。原交点见证因而位于轻体 Higgs 假设之外。全域排除覆盖任意连续相位，也就覆盖任意实际零点采样，且无需零点计数或等分布。结果限于所列物质谱、共同 KK 标尺、尖阈值一圈处方以及轻 Higgs 的额外紫外假设。原 §33.9 的四问仍开放，包括同一主联络的阈值和 Higgs 标定、非微扰格点手征三代、汤川与重子算符、洛伦兹引力与绝对尺度。[原共振盒](ch39-three-chiral-vectorlike-resonance-extension.md#完整塔的有理相位盒) · [原书 §33.9 四问](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [《Omega 统一论》第四章](https://github.com/the-omega-institute/trureturing-books/blob/main/books/omega-unification/zh/ch04-gauge-crossings-and-monotone-barriers.md)
