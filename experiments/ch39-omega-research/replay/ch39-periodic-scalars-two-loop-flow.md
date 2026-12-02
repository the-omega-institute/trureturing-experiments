# 固定周期复标量模型的纯规范两圈检验

固定自旋 \(0011\equiv h=e/2\)、Wilson 角 \(b=0\)、原五座 Dirac 塔、九份 \(10^9\,\mathrm{GeV}\) 周期复标量家族、八份同质量 \(m_H\) 的周期复弱双态，以及原 1 TeV 中心边界与 \(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)。在共同固有时热核插值的纯规范两圈流中，对每个允许的光滑、保联络 \(C_5\) 等变、自对偶荷三 \(SU(2)\) 味联络，固定原一圈质量时，单调改变能标至 \(M_{\rm KK}\) 也无法恢复三支交汇。若允许重新调质量，则每个固定味联络在下列闭盒内部至少有一个交点：
\[
\log(\mu/\mathrm{TeV})\in[24.772333,24.772337],\qquad
m_H/\mathrm{GeV}\in[430290,430335].
\]
交点能量在 \((5.73439,5.73442)\times10^{13}\,\mathrm{GeV}\)，公共逆耦合在 \((28.181545,28.181547)\)。盒内唯一性、盒外的其他重调根及一个对所有味联络都精确匹配的共同质量仍待判定。[一圈固定模型][one] · [共同插值定义][two] · [复算][replay]

## 场表与比较投影

设 \(t=\log(\mu/\mu_0)\)，\(a(t)=(M_{\rm KK}/\mu_0)^2e^{-2t}\)，\(A_i=4\pi/g_i^2\)，\(\mu_0=10^3\,\mathrm{GeV}\)。将 \(g_i=(0.467453,0.63811,1.0583)\) 作为精确十进制输入。设 \(K_S=\Theta_0(a)e^{-(10^9/\mu)^2}\)、\(K_H=\Theta_0(a)e^{-(m_H/\mu)^2}\)，其中 \(\Theta_0(a)=\sum_{n\in\mathbb Z^4}\exp[-a(|n|^2+(\sum n_i)^2)]\)。五座正谱费米子塔在零角都用 \(K_D=K_h(a)\)。三代手征零模已计入 SM。用同一热权乘两圈与一圈系数，积分从 \(t=0\) 开始，保留有限 1 TeV 端点：
\[
 A_i'=-\frac{b_i^{\rm SM}+b_i^S K_S+b_i^H K_H+b_i^D K_D}{2\pi}
 -\frac{1}{8\pi^2}\sum_j\frac{B_{ij}^{\rm SM}+B_{ij}^S K_S+B_{ij}^H K_H+B_{ij}^D K_D}{A_j}.
\]
每份复标量给 \(b_i=T_i/3\)、\(B_{ij}=4T_i C_j+\delta_{ij}(2/3)C_A(i)T_i\)。每个 Dirac 层给 \(4T_i/3\) 和 \(4T_i C_j+\delta_{ij}(20/3)C_A(i)T_i\)。按场表精确加总，\(b^{\rm SM}=(41/10,-19/6,-7)\)、\(b^S=(6,6,6)\)、\(b^H=(4/5,4/3,0)\)、\(b^D=(8/3,8/3,8/3)\)。SM 的两圈矩阵也由三代 Weyl 场、一个复 Higgs 双态及纯规范项重建，并与原式核对。[标量与费米子规范系数，式 (30)、(107)–(110)][lwx] · [SM 约定与旧复算][two]

取 \(P=(5,-3,-2)\)，\(p=P\cdot A=5D_{12}+2D_{23}\)，\(D_{ij}=A_i-A_j\)。此投影的一圈导数恒为 \(-44/(2\pi)\)。四个两圈投影行依次为
\[
 PB^{\rm SM}=(15,-13,60),\quad PB^S=(90,-234,-216),\quad
 PB^H=(0,-16,0),\quad PB^D=(10,-98,-96).
\]
八个复双态和两个同表示 Dirac 双态的一圈向量相同。在相同质量、相同热权及同一个 \(A\) 上，复标量减 Dirac 的两圈系数矩阵是
\[
 B^H-B^{2D}=
 \begin{pmatrix}27/25&27/5&0\\9/5&1&0\\0&0&0\end{pmatrix}.
\]
投影得到 \((0,24,0)\)，即导数改变量 \(-24K_H/(8\pi^2 A_2)\)。这里 \(K_H=1\) 的未加权比较只是这个式子的特例。[一圈消元及质量定义][one] · [旧 Dirac 系数][two]

## 原质量失配与全窗排除

用原精确定义 \(t_0=2\pi p(0)/44\) 和 \(m_H\in(13673.79465,13673.79467)\,\mathrm{GeV}\)。一圈的质量根按有限热积分定义，复算包络整个质量区间。在 \(t_0=24.635646042949466\ldots\)，区间积分给出
\[
 0.45660<D_{12}<0.45662,\qquad -0.64999<D_{23}<-0.64997.
\]
三支读数约为 \((27.971357,27.514749,28.164732)\)。在 \(0\le t\le28\)，每个积分时间管都验证 \(p'<0\) 和三支正性。两端 \(p(24.77)>0>p(24.80)\)，且 \(D_{23}(24.77)<-0.75\)。整个夹区间内 \(D_{23}'<0\)，所以在唯一可能令 \(p=0\) 的能标仍有 \(D_{23}<-0.75\)。[复算][replay]

令 \(T=\log(M_{\rm KK}/\mu_0)\)。在 \([28,T]\)，用固定的整数动量壳和高斯立方尾计算 \(\Theta_0\) 上界。利用精确热权随 \(t\) 非减，取 512 格右端和，给出两个标量曝光各小于 \(3.20\)，五塔共用的单塔曝光小于 \(7.20\)。标量用 \(\Theta_0(a)\) 上界，费米子用 \(4\Theta_0(a)\)，在 \(a\ge5\) 还可取 \(4.1e^{-0.12(a-5)}\)。假设首次到达 \(A_i=13\)，将前三支方程中所有可增加 \(A_i\) 的项丢弃，用相应曝光和 \(1/A_j\le1/13\) 界下降量，所得三支仍都大于 13。因此三支延续到 \(T\)。点态 \(\Theta_0(a)\le\Theta_0(1)<4.44\)，代入投影行的负列得 \(p'<-1.6\)。由于 \(p(28)<0\)，这段也排除交汇。上端 \(\mu=M_{\rm KK}\) 包含在证书中。[五塔半角色 Gram 界][gap] · [完整计算][replay]

## 积分误差与重调根

在 \(0\le t\le28\)，全非零周期动量权重至多 \(8x(1+x^2)/(1-x)^4\)，\(x=e^{-a(28)}\)，该上界小于 \(7.1\times10^{-83}\)。原五塔的 \(s(h)>0.12\) 及 \(K_h(5)<4.1\) 给 \(K_D<8.1\times10^{-10}\)。在 \(A_j>10\) 的区域内，以上尾项对前三行及额外累积的 \(p\) 行各造成小于 \(10^{-8}\) 的向量场扰动。截去这两种尾项后，四行关于三支 \(A_j\) 的行和 Lipschitz 界小于 \(1/4\)。这些界同时适用于每个允许的味联络与质量盒内的每个参数。[一圈格和][one] · [五塔谱隙][gap]

程序以 \(1/512\) 为主步长，并调整最后一格以到达指定端点或端点区间。每步用起点包络加半宽 \(0.1\) 的三维时间管。三支速度上界乘以步长严格小于 \(0.1\)，所以全谱和截尾解都留在管内。截尾 ODE 用二阶 Taylor 前进，三阶余项 \(h^3 A^{(3)}/6\) 在整个管上向外计算，\(p\) 同步积分以保留消元。每步额外加入 \(10^{-8}h e^{h/4}\) 的对称区间，包住以相同起点出发的全谱解与截尾解之差。该比较来自积分型 Grönwall 界。尾界与局部截断误差都随区间传播。[区间复算][replay]

重调盒的低、高 \(t\) 面分别有 \(p>0\)、\(p<0\)，整个盒上 \(p'<0\)。固定任一允许的味联络后，对每个盒内质量都有唯一的投影根，且该根的尺度随质量连续。质量低面在整个时间区间有 \(D_{23}<0\)，质量高面有 \(D_{23}>0\)。沿投影根应用介值定理，得到盒内三支相等。盒内的色支包络给公共逆耦合界。所有正质量 \(m_H\) 的周期双态在一圈相对势中都增加非负项，所以重调质量仍保留原一圈的严格零角势能极小。两圈真空有效势需另算。[原零角势能证明，基于 dd3e074][one] · [复算][replay]

## 算术输入与物理缺口

在原稳定相位弧选 \(u_0\)，对其味联络选一个上述盒内交点，并固定这对能标和质量。谱连续性与正性使两圈解在 \((u_0,0)\) 附近连续。以该中心使用经典 RH 的已有倍高窗盒计数，每个充分高的 \((T_{\rm z},2T_{\rm z}]\) 至少有 \(cT_{\rm z}/\log T_{\rm z}\) 枚计重实际零点落入半宽 \(C/\log T_{\rm z}\) 的相位盒。同一能标与质量下，这些编号的规范极差趋零。有限起算高度、给定容差的首个实际编号与精确零角编号仍缺可用证书。此处用冻结经典 RH 提供盒计数的临界线输入，盒计数、热核和 ODE 判断各依其公开书面证明与区间证书。[Omega Math 第十五章][omega] · [经典 RH 冻结声明][rh] · [倍高窗计数][count] · [谱连续性][two]

原物理第一问还缺同一减除方案的质量相关两圈阈值、有限匹配和低能边界转换、Yukawa 与标量跑动，以及从主作用得到场内容、质量和味背景的动力学。已知的原 Wilson 相对势、算术命中与这里的再调质量各提供了不同的模型输入或约束。[书库合并 #5520][book] · [原费米子相对势][energy]

## 复算

在源码目录或归档展开目录用 Python 3.12 和 python-flint 0.9.0 运行：

~~~sh
python3 -B ch39-periodic-scalars-two-loop-flow.py
python3 -B -O ch39-periodic-scalars-two-loop-flow.py
~~~

[one]: ch39-periodic-scalars-zero-wilson-crossing.md
[two]: ch39-adjacent-fixed-kk-coupled-two-loop-threshold-flow.md
[lwx]: https://arxiv.org/pdf/hep-ph/0211440v3
[gap]: ch39-small-wilson-angle-excludes-all-common-matching-windows.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[count]: ch39-rh-reciprocal-log-dyadic-phase-boxes-fixed-scale.md
[book]: https://github.com/the-omega-institute/trureturing-books/pull/5520
[energy]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[replay]: ch39-periodic-scalars-two-loop-flow.py
