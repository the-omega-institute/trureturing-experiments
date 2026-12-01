# 三对短磁线上的轻体希格斯与一圈规范交点

在原五步四环面上将味丛秩从 3 扩到 9。新增三对对偶短磁线后，固定原超荷联络和 $1\,\mathrm{TeV}$ 中心输入。对下面盒内的**每个**双钟相位，都有一个共同的 KK 标尺 $M$，使周期味中性体希格斯的最低内动量质量 $h$ 约为 $124.5586378843\,\mathrm{GeV}$。在未破缺 SM 的一圈尖阈值有效理论中，三支逆耦合于 $\mu_*\simeq1.2665753268\times10^{10}\,\mathrm{GeV}$ 相等。低于 $10^{15}\,\mathrm{GeV}$ 的额外带荷层恰为六个 Dirac 轻子双重态和六个 Dirac 带电单态。共同标尺随相位选取，整个盒内连续内 Dirac 核逐 SM 权为 $(3,0)$。盒内含无穷多个实际正非平凡零点的纵坐标，按重数计自然密度为 $1.6\times10^{-31}$。[原秩五背景与归一化 $b4268aef$](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [秩五全相位禁阻 $5c09622$](https://github.com/the-omega-institute/trureturing-experiments/blob/5c09622be83a5a126444653540468ea66abd361d/experiments/ch39-omega-research/replay/ch39-light-bulk-higgs-native-short-gap.md)

## 九条线与绝对平坦角

取 $T^4=\mathbb R^4/\mathbb Z^4$、取向 $e^{1234}$ 和 $G_0=I_4-\mathbf 1\mathbf 1^{\mathsf T}/5$。原曲率以 $-2\pi i$ 为单位，依次为
$$
 u=e^{12},\qquad v=e^{13}-e^{14}+e^{23}-e^{24}+3e^{34},\qquad w=-u-v.
$$
保留原味平坦提升 $\eta_u=xe^3+ye^4$、$\eta_v=x(e^1-3e^3)+ye^3$、$\eta_w=-\eta_u-\eta_v$。记 $d=x-y$、$\ell=e^3-e^4$、$\chi=d\ell$。原来的整拉回 $P:t\mapsto \ell(t)(E_3-E_4)$ 满足 $P^*u=0$，且 $P^*(L_u,\nabla_u)$ 的平坦角色正是 $\chi$。取原零平面上平坦提升为零的磁线 $L_u^0$，令 $N$ 为正整数。加上三份
$$
 L_+=(L_u^0)\otimes \mathcal F_{3N\chi},\qquad
 L_-=(L_+)^*.
$$
因此制备的是曲率 $\pm u$ 上的**绝对**平坦角 $\pm N(3d)(1,-1)$。每条新增线的平坦部分经原短线整拉回后取 $\pm3N$ 次幂，只有整数 $N$ 需要指定。原线仍读各自的平坦角。[原短线的内在整拉回](ch39-hypercharge-from-native-short-flavor-line.md#由同一味联络取闭路) · [原线磁性项与平坦提升](ch39-real-zero-clock-flat-twists-three-chiral-modes.md#磁零平面与手征计数)

曲率和与平坦提升之和都恰为零。更换 $x,y$ 的整提升时各平坦项变动整字符，九项仍相加为零。因此行列式联络平凡。记 $\operatorname{Pf}(z)=\int z\wedge z/2$。九项为 $(0,0,3,0,0,0,0,0,0)$。$c_1=0$，且 $c_2=-3[e^{1234}]$ 沿用原三线值。加上平坦超荷 $q\chi$ 或自旋角色都保持各指标。味对偶反转磁场，四维 Pfaffian 在反号下不变。

## 相位盒与完整阈下谱

所有角以周计，$M$ 使用原 KK 归一，使内 Dirac 协变动量的平方质量为 $M^2 D^2/(4\pi^2)$。令 $e=(1,-1)$。选开盒
$$
 x=\tfrac12+\xi,\quad y=\tfrac16+\eta,\qquad
 \xi\in(18,22)/10^{16},\quad \eta\in(-2,2)/10^{16}.
$$
面积为 $16/10^{32}$。在其闭包，$d=\tfrac13+\xi-\eta$，故
$$
 \delta=3d-1\in[48,72]/10^{16}.
$$
记 $\lVert a\rVert$ 为 $a$ 到最近整数的距离。盒内 $\lVert3d\rVert=\delta$。周期味中性希格斯取 $q=6Y=3$，其动量偏移为 $(0,0,3d,-3d)$。减去整向量 $(0,0,1,-1)$ 后，残差坐标和为零。$G_0^{-1}=I_4+\mathbf 1\mathbf 1^{\mathsf T}$ 在这个方向给欧氏长度，于是最低质量为
$$
 h(z,M)=\sqrt2\,M\delta.
$$
每个不同的整动量与该最近整向量的欧氏距离至少为一。因残差长度小于 $1/2$，其余 Higgs 动量质量大于 $M/2$。最低的一层作为 SM 的一个复标量双重态计一次。[轻体 Higgs 的原谱与归一化](https://github.com/the-omega-institute/trureturing-experiments/blob/5c09622be83a5a126444653540468ea66abd361d/experiments/ch39-omega-research/replay/ch39-light-bulk-higgs-native-short-gap.md#同一超荷联络给出的质量三角不等式)

取五种带荷表示 $(Q,U^c,D^c,L,E^c)$ 的 $(q,\epsilon)=(6Y,\mathrm{味符号})$ 分别为 $(1,+),(-4,-),(2,-),(-3,+),(6,-)$。跑动取周期费米子自旋，模型使用 SM 场表，右手中微子为可选的中性扩展。设 $\sigma=\pm1$ 标记新增磁线。它的零磁周期角为
$$
 a_{\sigma,r}=(\sigma\epsilon_r N+q_r/3)(1+\delta)e.
$$
对 $L,E^c$，系数为整 $c=\sigma\epsilon_r N+q_r/3$，减去 $ce$ 后的残差为 $c\delta e$。短线逆 Gram 为 $G_u=\tfrac13\bigl(\begin{smallmatrix}4&1\\1&4\end{smallmatrix}\bigr)$，满足 $G_u e=e$ 和 $G_u\succeq I$。沿这两种整减移，唯一最轻层的质量为
$$
 m_L=(N-1)h,\ (N+1)h,\qquad m_E=(N-2)h,\ (N+2)h,
$$
每项有三份。对 $N=25,26,27$，$\sqrt2(N+2)\delta<1/2$，所以每个其他整动量的质量大于 $M/2$。短线磁基态的横向磁次数绝对值为一。每个非零动量的两个内手征合成一个四维 Dirac 表示，双重态的两个弱权仍按一个双重态计算。若另加中性 $N^c$，六条新线上会有 $Nh$ 的额外中性 Dirac 态，其规范一圈增量为零。本文的阈下场表采用不含该可选场的 SM。[短线磁基态重数与表示迹](ch39-hypercharge-from-native-short-flavor-line.md#两枚实际零点的首-landau-层以下谱) · [原 Dirac 阈值复算程序](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py)

其余层在整个闭包满足下述严格界。角到格点的距离以每一坐标单独估计即可。

- 新增线的夸克角在 $\delta=0$ 的第一坐标到 $\tfrac12\mathbb Z$ 距离为 $1/6$，因为 $q=1,-4,2$ 都与 3 互素。偏移至多 $(N+2)\delta$，于是在盒中即使加半整自旋角色也仍距整数大于 $1/7$。每层 $m>M/7$。
- 原短线的第二坐标为 $\epsilon y-qd$。在 $(1/2,1/6)$ 到 $\tfrac12\mathbb Z$ 距离为 $1/6$，全盒偏移不超过 $146/10^{16}$。故所有带荷表示在原短线同样有 $m>M/7$。
- 原长线在基 $(E_1-E_2,3E_1+E_3+E_4)$ 上读不到 $\chi$。周期自旋时第二角 $\pm(1/2+y)$ 到整数的距离大于 $1/4$。长线动量代价为 $2(a-b/2)^2+b^2/6$，其中 $a,b$ 是两个角减整数后的残差。故 $m^2/M^2>1/96>1/100$。
- 原满秩线的三个零模计入 SM。原线和新增线的一切正磁激发有 $m^2/M^2\ge\sqrt3/\pi>1/2$，包括满秩线核的正交补。SM 中心和乐对伴随平凡。四维 SM 规范场若带内动量塔，其任一非零格动量的 $G_0^{-1}$ 长度至少一，所以胶子与电弱规范零模之上均有 $m\ge M$。有效场表仅取 SM 四维规范矢量作跑动探针，内部联络是背景数据。

因此周期自旋的其他全部正质量层满足 $m>M/10$。上述核计数还可扩到同一盒内全部 16 种费米子自旋。原长线第二角到半整格仍大于 $1/7$。新增 $L,E^c$ 的残差第一坐标是非零的 $c\delta$，且绝对值小于 $1/10$，加半整数也无法成为整数。原满秩 $w$ 或 $w^*$ 的两个磁场分别同号，相反手征块有严格正隙。指标 3 于是落实为实际核 $(3,0)$。这是连续内 Dirac 谱的计数。[原磁步长和全塔谱](ch39-three-chiral-vectorlike-resonance-extension.md#完整塔的有理相位盒) · [原长线与满秩线核](ch39-real-zero-clock-flat-twists-three-chiral-modes.md#磁零平面与手征计数)

## 两个对数方程

取 $\mu_0=1000\,\mathrm{GeV}$、$g=(0.467453,0.63811,1.0583)$ 和 $A_i^0=4\pi/g_i^2$，按 GUT 归一超荷、弱、色排列。低能中心值按 SM 提取并作为共同边界。此处采用尖阈值，$W(m,\mu)=[\log(\mu/\max(m,\mu_0))]_+$。SM 一圈系数是 $b=(41/10,-19/6,-7)$。一份 $L$ 或 $E^c$ Dirac 层分别加 $b^L=(2/5,2/3,0)$、$b^E=(4/5,0,0)$。若所有轻层阈值位于 $(\mu_0,\mu)$，记
$$
 t=\log(\mu/\mu_0),\quad s=\log(h/\mu_0),\quad
 K_L=3\log(N^2-1),\quad K_E=3\log(N^2-4).
$$
两组总曝光量分别为 $6(t-s)-K_L$ 与 $6(t-s)-K_E$。令 $D_{ij}^0=A_i^0-A_j^0$。取 $2\pi(A_1-A_2)=2\pi(A_2-A_3)=0$，得到
$$
 \begin{pmatrix}157/15&-16/5\\47/6&-4\end{pmatrix}
 \binom{t}{s}
 =
 \binom{2\pi D^0_{12}-4K_L/15+4K_E/5}{2\pi D^0_{23}+2K_L/3}.
$$
行列式为 $-84/5$。直接消元给
$$
 t=\frac{5}{21}\left[2\pi(D^0_{12}-\tfrac45D^0_{23})+\tfrac45(K_E-K_L)\right],
 \qquad
 s=\frac{47}{24}t-\frac{2\pi D^0_{23}}4-\frac{K_L}{6}.
$$
[1 TeV 输入表 2](https://arxiv.org/html/2510.01312v2#Sx1.T2) · [边界方案 $c93ba236$ 与类空比较](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-relative-dirac-boundary-scheme.md)

标准库复算给出严格开区间，单位均为 GeV。

| $N$ | $h$ | $\mu_*$ |
| ---: | ---: | ---: |
| 25 | $(129.4959196877,129.4959196878)$ | $(12663112291.98,12663112292.00)$ |
| 26 | $(124.5586378842,124.5586378844)$ | $(12665753268.28,12665753268.30)$ |
| 27 | $(119.9825188296,119.9825188298)$ | $(12668105386.81,12668105386.83)$ |

三个整数都满足 $0<h<130\,\mathrm{GeV}$。$N=26$ 是看过这些结果后选取的整数，三者中它给出最接近 $125\,\mathrm{GeV}$ 的几何质量。对 $N=26$，轻层质量约为 $3113.97,3363.08\,\mathrm{GeV}$（$L$）与 $2989.41,3487.64\,\mathrm{GeV}$（$E^c$）。对每个盒内相位取 $M=h/(\sqrt2\delta)$。对三个整数均有 $10^{16}<M/\mathrm{GeV}<3\times10^{16}$，其中 $N=26$ 给出 $1.22\times10^{16}<M/\mathrm{GeV}<1.84\times10^{16}$。因此其他全部正层高于 $10^{15}\,\mathrm{GeV}$，而十二个轻 Dirac 层都高于边界且低于 $\mu_*$。尖阈值方程的分支假设在整个盒内已满足。$A_3^0+7t/(2\pi)=A_*\in(29.44018,29.44019)$ 对 $N=26$ 为正。对每个取定的 $M$，$A_2-A_3$ 在 $1\,\mathrm{TeV}$ 至 $10^{15}\,\mathrm{GeV}$ 严格递减，因 $b_{23}>0$ 且每个开启的 $L$ 都增加 $b_{23}$，故交点在该窗唯一。

这与秩五禁阻的计数相容。同线的 $L,E^c$ 质量差仍恰为 $h$。禁阻在非零模三分支至多有两条新增短线贡献大的 $W_L-W_Q$。这里有六条，各自的 $W_Q=0$ 而 $W_L>0$。整绕数改变 $L,E^c$ 共振附近的绝对质量，线的份数改变规范差的总斜率。[秩五禁阻的投影上界](https://github.com/the-omega-institute/trureturing-experiments/blob/5c09622be83a5a126444653540468ea66abd361d/experiments/ch39-omega-research/replay/ch39-light-bulk-higgs-native-short-gap.md#规范投影与原短线的两个相位情形)

## 实际零点与经典应力

原钟按 $(x,y)=\gamma(\theta_{724}-\theta_{244},\,\theta_{804}-\theta_{244})/(2\pi)\bmod\mathbb Z^2$ 定义，$\theta_D=\arccos(1-D/1734)$。公开证书用三个不同虚二次域的特征正交排除非零整数钟频组合为零。对每个固定 Weyl 频率 $\lambda\ne0$，Landau 公式给出 $O_\lambda(T)$ 的零点和界。用函数方程配对实部后，离线零点计数界给出将实部移至 $1/2$ 的误差 $O_\lambda(T/\log T)$。以 $N(T)\sim T\log T/(2\pi)$ 归一，整个临界带的零点纵坐标的字符平均趋零。这个无条件 Haar 等分布结论适用于边界面积为零的本盒，自然密度为 $16/10^{32}$。故无穷多个纵坐标命中同一套整数构造。此处只用密度定理证明存在，首个命中的编号未定位。[原双钟的逐字符证明](ch39-actual-zero-native-gauge-threshold-resonance-density.md#haar-面积就是实际编号密度) · [零点偏移估计](https://arxiv.org/pdf/math/0405459v2)

经典味应力可用原十个标记 Wilson 方格过滤器 $C$ 和一个重新选定的公共转移抵消。九条线的 $C$ 读数为 $(7,3,0,7,7,7,7,7,7)$。各线光滑曲率的 Maxwell 应力以 $T(u)$ 为单位依次是 $(1,-5,-4,1,1,1,1,1,1)$。$B=aI+bC^2$ 的总应力系数为 $-2a+298b$，选 $B=149I+C^2$ 给 $7\cdot198-5\cdot158-4\cdot149=0$。原 $I+2C^2$ 在秩九的读数为 $594T(u)$。对固定标记路径，方格过滤器在全部单位根处一阶导数为零，故任意联络变分下 $\dot B$ 对角为零，含 $\dot B$ 的曲率迹项消失。另一个变分项经分部积分为零，因为 $B\star\mathcal F$ 协变闭。平坦 SM 联络的曲率项也无经典应力。这是连续欧氏味作用的驻点，仅需同一标记路径的过滤器。秩九涨落的二阶谱、可能的快子与量子回馈仍待确定。该作用沿平坦扭转族恒定，$N$、相位和 $M$ 均无动力学选择。[Wilson 方格变分](ch39-native-plaquette-finite-wilson-flavor-kinetic.md#任意规范联络方向的首变分) · [秩五的负模计算](ch39-rank-five-dynamical-wilson-boson.md)

这个模型给出外部谱背景上的运动学存在性。数值 $h$ 仅量内协变梯度，物理 Higgs 极点、真空与自发破缺仍需作用量及量子计算。低交点给出的量是三支一圈逆耦合相等。质子寿命还需要重子数破坏算符、强度与强子矩阵元。有限格点三代、混合、引力及原同一主联络的无拟合闭合都超出此见证。§33.9 的原四问仍开放。[书中四问](https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)

## 有理复算

在本目录执行。脚本以整通量和有理相位端点校验谱隙和重数所用的有限条件，以 Machin 公式的交错部分和包围 $\pi$，用 $\log a=2\operatorname{arctanh}((a-1)/(a+1))$ 的正级数及几何余项包围对数。二进尺度归约使 $1\le a\le2$。比较候选质量端点的对数即可验证数值区间。连续磁谱和零点密度使用上文标明的解析证明。[复算脚本](ch39-six-short-pairs-bulk-higgs-gauge-witness.py)

~~~sh
python3 -B ch39-six-short-pairs-bulk-higgs-gauge-witness.py
~~~
