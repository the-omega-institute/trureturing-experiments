# 两档标量的 Higgs 临界四次边界要求非零低能门户

沿两档标量及原五座 Dirac 塔的固定尺度规范轨道，保留门户的规范再生源与门户平方对 Higgs 四次项的反馈。对整个输入窗，若十条门户通道的 1 TeV 边界向量满足 \(\|\kappa^0\|_\infty\le 0.02408\)，则 \(\lambda(\mu_\star)\le -0.000008101851\)。若把各通道的 1 TeV 边界统一设为正 \(0.0445\)，则 \(\lambda(\mu_\star)\ge 0.000029377677\)。所以任何满足 \(\lambda(\mu_\star)=0\) 的边界向量都须有 \(\|\kappa^0\|_\infty>0.02408\)。对每条固定的规范与顶汤川轨道及每个允许的弱尺度四次初值，至少有一个共同正边界 \(k\in(0.02408,0.0445)\) 达到零。此处的裸门户是截断方程在 1 TeV 的边界值。[区间复算][replay]

## 有限算术输入和反射

固定 \(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)、\(\mu_0=1\,\mathrm{TeV}\)、自旋 \(0011\) 与 \(\log(\mu_\star/\mu_0)=26.90320645\)。目标尺度严格介于 \(482963273787050\) 和 \(482963273787051\,\mathrm{GeV}\)。公开零点证书给出两枚实际编号的稳定首钟、严格差钟盒，以及在同一尺度上覆盖整个 \(y_t(\mu_0)\in[0.8573,0.8659]\) 的逆耦合极差界。[实际编号、钟相与规范匹配证书][zeros]

| 正 ζ 零点编号 | 证书中的 \(d\) 盒（周） | 复算严格包含该盒的窗（周） |
| ---: | --- | --- |
| 1665780304 | \([-9.33795355399,-9.33795355397]\times10^{-8}\) | \([-9.349,-9.334]\times10^{-8}\) |
| 2852211511 | \([9.34152325953,9.34152325955]\times10^{-8}\) | \([9.334,9.349]\times10^{-8}\) |

普通周期标量的质量平方为 \(m_r^2+M_{\rm KK}^2Q[n+q_r d e]\)，其中 \(q_r=6Y_r\)、\(e=(0,0,1,-1)\)、\(Q[n]=|n|^2+(\sum n_i)^2\)。令 \(n\mapsto -n\) 给出 \(d\mapsto-d\) 的全谱反射。固定味联络时，原 \(SU(2)\) 味双重态的平行反线性结构把平坦线扭转 \(\sigma+q_r d e\) 送到其负，而 \(2\sigma\) 是整数向量。负手征协变 Laplace 谱因此在反射下相同，其正谱给出有质量 Dirac 层。两枚零点各沿本身的味联络，谱界对各自适用。复算在整个 \(|d|\in[9.334,9.349]\times10^{-8}\) 上同时包住两类热权，并与整个顶输入带和整个弱尺度四次输入带做直积。[负手征谱与平坦扭转][dirac] · [严格盒与热界][zeros]

《OMEGA MATH》引用的冻结 RH 声明给出经典 ζ 零点都位于临界线上的全局结论。这里两枚有限编号与差钟盒沿用公开证书中的全临界带计数、Hardy \(Z\) 异号及区间二分。规范轨道、门户方程和端点符号分别来自指定物理截断与区间复算。[OMEGA MATH][omega] · [冻结 RH][rh] · [有限零点证书][zeros]

## 归一化与物理输入

取 \(t=\log(\mu/\mu_0)\)、\(A_i=4\pi/g_i^2\)、\(g_1^2=5g_Y^2/3\)、\(z=y_t^2\)。规范初值 \(g(\mu_0)=(0.467453,0.63811,1.0583)\)。规范部门为两圈热权插值与顶汤川反馈，顶汤川部门取一圈。对各部门的 \(b_i,B_{ij}\) 用对应的热迹加权，记结果为 \(b_i(t),B_{ij}(t)\)。计算使用
\[
\dot A_i=-\frac{b_i(t)}{2\pi}-\sum_j\frac{B_{ij}(t)}{8\pi^2 A_j}
  +\frac{c_i z}{32\pi^3},\qquad
\frac{d\log z}{dt}=\frac{(9/2)z-\sum_j d_jg_j^2}{8\pi^2}.
\]
由两支顶外尔表示得到 \(c=(17/10,3/2,2)\)，\(d=(17/20,9/4,8)\)。标量场表与原五塔均沿用公开两档证书。[规范流与表示系数][gauge] · [顶归一化][top] · [固定场表][zeros]

四次项定义为 \(V(H)\supset\lambda(H^\dagger H)^2\)，指定 \(\lambda(173.34\,\mathrm{GeV})\in[0.125,0.128]\) 为运行输入。固定 Higgs 方向，标量通道 \(j\) 的门户令其质量平方增加 \(\kappa_j H^\dagger H\)。双重态的两个弱分量分别计入，色与复制数作重数 \(m_j\)，共十条通道、168 个复分量。记 \(W_j(t)\) 为对应标量塔每个复分量的全热权。门户从 \(t=0\) 起按下式再生
\[
16\pi^2\dot\kappa_j=W_j(t)G_j(t),\qquad
G_j=
\begin{cases}
3Y_j^2g_Y^4 & \text{弱单态},\\
3Y_j^2g_Y^4+\tfrac94g_2^4\pm 3Y_jg_Y^2g_2^2 & \text{弱双重态}.
\end{cases}
\]
这里 \(G_j\) 来自纯规范的一圈有效势。若 \(M_V^2\) 是常标量背景的矢量质量矩阵，则 \(16\pi^2\beta_V\) 的纯规范部分为 \(\tfrac32\operatorname{tr}[(M_V^2)^2]\)。对 \(H\) 和带超荷 \(Y_j\) 的复标量取两块质量矩阵的交叉迹。超荷对角块给 \(3Y_j^2g_Y^4\)，双重态的三个弱对角块合计给 \(9g_2^4/4\)，混合块按弱权 \(T^3=\pm1/2\) 给两个相反项。程序逐时间片验证 \(G_j>0\)。

Higgs 四次方程为
\[
16\pi^2\dot\lambda
 =24\lambda^2+(12z-9g_2^2-3g_Y^2)\lambda
   +\tfrac38\bigl[2g_2^4+(g_2^2+g_Y^2)^2\bigr]-6z^2
   +\sum_j m_j W_j\kappa_j^2.
\]
每个复分量有两个实分量，标量平方迹的 \(1/2\) 与这两个实分量相消，故单复分量的反馈系数为 \(\kappa_j^2\) 乘一份热权。1 TeV 以下以同一规范及顶轨道反向包围系数，再正向传播弱尺度四次输入，四次方程在此段只用 SM 项。物理范围限于上述规范再生源和门户平方反馈。完整耦合 RG、有限阈值匹配以及 Higgs 极点质量换算需要另外给定。

## 比较定理和区间算法

令 \(p_j(t)=\int_0^t W_j(s)G_j(s)/(16\pi^2)\,ds\ge0\)。在时间片 \(I_i=[t_i,t_{i+1}]\) 分别认证 \(W_j\) 的下、上界 \(w_j^-,w_j^+\)，并由该片的积分界累加 \(p_j^-(t_i),p_j^+(t_{i+1})\)。若 \(|\kappa_j^0|\le\rho\)，则 \(|\kappa_j^0+p_j(t)|\le\rho+p_j^+(t_{i+1})\)。故对任意符号的向量可使用
\[
 F^+_{\rho,i}
 =\frac{1}{16\pi^2}\sum_j m_j w_j^+(\rho+p_j^+(t_{i+1}))^2
\]
作四次方程反馈项的上界。非负反馈的通用下界是零。只在共同正初值 \(\kappa_j^0=k\ge0\) 时另用
\[
 F^-_{k,i}
 =\frac{1}{16\pi^2}\sum_j m_j w_j^-(k+p_j^-(t_i))^2
\]
作下界，因为正初值与非负增量同向。范数必要界只用 \(F^+_{0.02408,i}\) 的严格负端点。\(F^-_{0.0445,i}\) 用于共同正端点的严格正见证。

给定任一实际背景，把四次方程写成 \(\dot x=a x^2+B(t)x+C(t)+F(t)\)。两条分别以较大初值、较大强迫和较小初值、较小强迫出发的解 \(x_+,x_-\)，其差满足
\[
 (x_+-x_-)'=[a(x_++x_-)+B(t)](x_+-x_-)+F_+-F_-.
\]
积分因子给出 \(x_+\ge x_-\)，允许分段常数的比较强迫。零反馈下界和 \(F^+_{0.0445,i}\) 上界的时间管均有限，夹住共同门户从 \(0.02408\) 到 \(0.0445\) 的所有轨道，并保证该区间内的解延伸到 \(\mu_\star\)。右端关于状态局部 Lipschitz，且连续依赖 \(k\)，故每条固定轨道可用介值定理找到至少一个正根。各轨道的根可以不同，结论逐轨道成立。

复算用 128 位 Arb。以 \(1/512\) 为最大对数步长，弱尺度至 1 TeV 共 898 片，1 TeV 至 \(\mu_\star\) 共 13775 片。每个时间片对标量保留零动量精确公式，添加全非零动量热迹的上界。终点的 \(a=(M_{\rm KK}/\mu)^2>1714\) 给出全程标量余热权 \(<4\times10^{-737}\)，每个 Dirac 塔热权 \(<3.3\times10^{-89}\)。后者使用公开的半角色谱界 \(\sqrt{0.12}\)、热时 5 的热迹界 4.1 和移角的反三角不等式。带上这些余项后，用扩张状态盒验证导数乘步长严格小于扩张半径，再以管内导数包围端点。比较四次方程时对每个端点分别验证同样的首出条件。每片系数同时包围所有允许输入与整片时间。[公开热谱推导][heat] · [复算源码][replay]

| 复算读数 | 外向取整的包围 |
| --- | --- |
| \(\lambda(1\,\mathrm{TeV})\) | \([0.093126798543,\ 0.099073148592]\) |
| \(\lambda(\mu_\star)\)，通用下界（覆盖 \(\|\kappa^0\|_\infty\le0.0445\)） | \(\ge -0.030156885511\) |
| \(\lambda(\mu_\star)\)，任意符号且 \(\|\kappa^0\|_\infty\le0.02408\) | \(\le -0.000008101851 <0\) |
| \(\lambda(\mu_\star)\)，共同正初值 \(0.0445\) | \([0.000029377677,\ 0.019216590484]\) |

## 与统一问题的关系

公开的全圆径向证书在固定谱的非零绕行一圈势上排除了有限半径局部极小。这次算出的门户条件是在指定尺度附加 \(\lambda(\mu_\star)=0\) 时的边界约束。长期问题仍需要从作用量推出门户边界、相互作用对 Wilson 势和径向力的贡献，以及选择真实算术角和半径的完整动力学。[全圆径向证书][radial] · [原书问题][book]

## 重放

在公开 Git 检出的根目录运行。脚本从固定提交读取三个公开源文件。若本地缺少该对象，先运行下面第一行。复算使用 Python 3.12.13 和 python-flint 0.9.0，单线程。程序输出 JSON，字段后缀 e12 表示按 \(10^{12}\) 放大后向外取整的整数。普通及优化模式均执行严格符号检查。

~~~sh
git fetch origin 32a07d2270399ed20447eff0fbadfecd4c3d6b36
python3 -B experiments/ch39-omega-research/replay/ch39-critical-quartic-requires-a-bare-portal.py
python3 -B -O experiments/ch39-omega-research/replay/ch39-critical-quartic-requires-a-bare-portal.py
~~~

[replay]: ch39-critical-quartic-requires-a-bare-portal.py
[zeros]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[dirac]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-trivial-flat-boundary-physical-gauge-intersection.md
[heat]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-small-wilson-angle-excludes-all-common-matching-windows.py
[gauge]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-adjacent-fixed-kk-coupled-two-loop-threshold-flow.md
[top]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-periodic-scalars-top-yukawa-flow.py
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c3795/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[book]: https://github.com/the-omega-institute/trureturing-books/pull/5520
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
