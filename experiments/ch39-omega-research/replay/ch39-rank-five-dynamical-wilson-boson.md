# 秩五 Wilson 味动能的非对角磁矢量不稳定性

取原秩五分裂味丛、标记五步、常磁通和 $B[A]=17I+C[A]^2$，在加入外部物质前允许完整 $SU(5)_F$ 联络波动。令 $h=z+\kappa$，角以周为单位。在费米子 Casimir 驻点 $h_0=(1/2,1/2)$，$\operatorname{Hom}(M^*,M)$ 有两份复四维标量，其平方质量精确等于 $-\sqrt3\,M_{\rm KK}^2/\pi$。它们来自内部规范矢量的同一圆极化及二重磁简并。FP 鬼场在这一荷支有严格正的内部谱。对任意 $z,\kappa$，这一荷支与 $\operatorname{Hom}(M^*,L_u)$ 各至少有两份复模满足
$$
\frac{m^2}{M_{\rm KK}^2}\le \frac{8}{15}-\frac{\sqrt3}{\pi}
=-0.0179955620884587\ldots .
$$
此界使用完整 Wilson 动能的二阶变分。固定味联络时，味规范场和鬼场均不进入积分。[秩五源文与动能选择](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md#经典作用与适用范围) · [秩五源复算](ch39-three-chiral-vectorlike-resonance-extension.py) · [费米子驻点](ch39-casimir-stationary-short-line-resonance.md) · [任务给定的实验树](https://github.com/the-omega-institute/trureturing-experiments/tree/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research)

## 模型与伴随荷支

内部空间为 $T^4=\mathbb R^4/\mathbb Z^4$，度量 $g_0=I_4-J_4/5$。线丛联络用 $D=d-iA$，厄米曲率为 $\mathcal F=i\operatorname{curv}(D)$。依次标记五条线
$$
(L_1,L_2,L_3,L_4,L_5)=(L_u,L_v,L_w,M,M^*),
\qquad \mathcal F_j=2\pi(u,v,-u-v,u,-u)_j,
$$
其中 $u=e^{12}$，$v=e^{13}-e^{14}+e^{23}-e^{24}+3e^{34}=\sqrt5\,\star u$。味规范场是 SM 中性伴随场。$\operatorname{Hom}(L_j,L_i)$ 的联络由第 $i$ 条减第 $j$ 条，故其曲率是 $\mathcal F_i-\mathcal F_j$。无迹厄米性给 4 个实对角分量和 10 个复非对角分量，反向根由复共轭给出。第 4、5 条线在 $u$ 的零格 $(d_3,d_4)$ 上的平坦角是 $h,-h$，所以 $45$ 根读 $2h$。同样 $15$ 根读 $z+h$。这些角没有物质的超荷或自旋字符。[秩五扩展的线联络](ch39-three-chiral-vectorlike-resonance-extension.md#线共轭和原三代) · [原三条线的平坦提升](ch39-real-zero-clock-flat-twists-three-chiral-modes.md#原始频率与全局扭转)

原作用定义内部欧氏 Hessian。为读取四维质量，取外部平坦四维与内环面的乘积，用同一 $B[A]$ 乘所有曲率分量。十条方格仍完全在内部，每个外部点各算一次。以源文 $M_{\rm KK}=2\pi M$ 换算内部谱，继续外部时间到洛伦兹号。这一乘积动力学给空间 Wilson 路径和正的二次时间动能。在纯内部欧氏模型中同一计算直接给作用的物理负方向。[原 Wilson 路径和连续曲率作用](ch39-native-plaquette-finite-wilson-flavor-kinetic.md#最低次标量转移和度量变分) · [共同能标的定义](ch39-source-clock-gauge-mismatch-light-mode.md#相对固有时行列式)

写根曲率为 $2\pi(Au+B_vv)$。在正交内标架中，两个可能非零的磁场大小为 $b_1=2\pi\sqrt3\,|A|$、$b_2=2\pi\sqrt{15}\,|B_v|$。以下的简并是每个零格动量、每层磁振子的复轨道简并。

| 根 $ij$ | $(A,B_v)$ | 磁秩 | 轨道简并 |
| --- | ---: | ---: | ---: |
| 12 | $(1,-1)$ | 4 | 3 |
| 13 | $(2,1)$ | 4 | 6 |
| 14 | $(0,0)$ | 0 | 1 |
| 15 | $(2,0)$ | 2 | 2 |
| 23 | $(1,2)$ | 4 | 6 |
| 24 | $(-1,1)$ | 4 | 3 |
| 25 | $(1,1)$ | 4 | 3 |
| 34 | $(-2,-1)$ | 4 | 6 |
| 35 | $(0,-1)$ | 2 | 1 |
| 45 | $(2,0)$ | 2 | 2 |

秩二时在零方向做协变 Fourier 展开。每个扇区沿磁平面的商二环面有一个磁线丛，平坦角仅改它的过渡相。其次数的绝对值为 $|A|$ 或 $|B_v|$，因为 $u,v$ 都是原始整通量。正通量取与降算子一致的复结构，磁基态满足协变 $\bar\partial f=0$。亏格一 Riemann–Roch 给次数个基态，负次数对偶丛无全纯截面。负通量取共轭。升降关系 $[D_1,D_2]=-ib$ 给每层相同简并。秩四有两对升降算子，磁基态简并由与两磁场同号取向的指标给出，等于 $|\int(Au+B_vv)^2/2|=3|AB_v|$。也可用该复结构下的环面全纯线丛指标，此时反手征振子有正隙。[磁零方向下降和配方平方](ch39-native-three-flavor-flux-orbits-kinetic-gap.md#零方向和乐与实际-dirac-核) · [原双钟的两个零格](ch39-real-zero-clock-flat-twists-three-chiral-modes.md#磁零平面与手征计数)

## 局域磁矢量和鬼场

对标准迹 Yang–Mills，常曲率背景的 Feynman 规范矢量算子为 $-\partial_{\rm ext}^2-D_{\rm int}^2+2i\mathcal F^{ij}_{mn}$，矩阵项作用于内部指标。由
$$
\delta F_{mn}=D_m a_n-D_n a_m,\qquad
F_{mn}[A+\epsilon a]
=F^0_{mn}+\epsilon\delta F_{mn}-i\epsilon^2[a_m,a_n]
$$
展开曲率平方时，协变导数换序与背景乘二次曲率各给一个磁项。对每个磁平面，两圆极化相对标量磁拉普拉斯偏移 $\pm2b_j$。标量磁谱为 $\lambda_0=Q(n+\alpha)+\sum_j(2\ell_j+1)b_j$，其中 $Q$ 是用零格逆 Gram 得到的动量平方，含 $4\pi^2$。零格角的符号可随 Fourier 整数同时翻转。每个磁平面外的向量指标都给未偏移的 $\lambda_0$。秩四没有自由动量。秩零的 $14$ 根使用 $g_0^{-1}$ 和角 $(0,0,-\kappa_1,-\kappa_2)$。$35$ 根用长线零格 Gram $\bigl(\begin{smallmatrix}2&3\\3&6\end{smallmatrix}\bigr)$，角为 $(-x,-(1/2+y)+\kappa_1+\kappa_2)$，其中 $1/2$ 是长线的磁过渡相。[长线基与磁过渡相](ch39-native-three-flavor-flux-orbits-kinetic-gap.md#零方向和乐与实际-dirac-核) · [磁矢量负模的经典文献，Nielsen–Olesen，Nucl. Phys. B 144 (1978), 376–396](https://doi.org/10.1016/0550-3213(78)90377-2)

一条非对角共轭根对算一份复规范场。实矢量的 $+\tfrac12\operatorname{Tr}_{\rm adj}\log$ 在该根对为一份复矢量迹，复 Grassmann 鬼场的 $-\operatorname{Tr}_{\rm adj}\log$ 给两份标量迹，鬼场算子为 $-\partial_{\rm ext}^2-D_{\rm int}^2$。对磁秩 $2r$，局域模型中矢量减鬼场的内部热迹为
$$
K_{\rm loc}(s)=\operatorname{Tr}_{ij}e^{-s(-D_{\rm int}^2)}
\left(6-2r+2\sum_{j=1}^r\cosh(2sb_j)\right).
$$
短磁平面有 4 个外部指标、2 个未偏移内部指标和两种圆极化。扣 2 个鬼场权重后，净计数为 4 个未偏移分支加两种圆极化。高频极化数为每条复根对 6，对应八维质量为零的规范场。对纯内部四维规范积分，以 2 代替公式中的 6。

在 $45$ 根定义 $\beta=\sqrt3/\pi$、$t=sM_{\rm KK}^2$、$G=\frac13\bigl(\begin{smallmatrix}4&1\\1&4\end{smallmatrix}\bigr)$、$\Theta_\alpha(t)=\sum_n e^{-tG[n+\alpha]}$。它的局域规范热迹为
$$
K_{\rm loc}^{45}(t)
=2\Theta_{2h}(t)\frac{e^{-\beta t}}{1-e^{-2\beta t}}
   \bigl(4+2\cosh(2\beta t)\bigr).
$$
在 $h_0$ 它的最低项是 $2e^{+\beta t}$，而最低的标量与鬼场内部平方质量为 $+\beta M_{\rm KK}^2$。这里的热迹是局域算子的谱公式。所选 Wilson 作用还给矢量算子一个空间非局域项。[短线零格 Gram 和质量单位](ch39-source-clock-gauge-mismatch-light-mode.md#相对固有时行列式)

## 完整 Wilson 二次变分

写 $N=169$、$D_N(W)=N^{-1}\sum_{k=0}^{N-1}W^k$、$P_N=D_N^\dagger D_N$、$C=\sum_{\gamma=1}^{10}P_N(W_\gamma)$。原作用沿同一联络计算 $B=17I+C^2$ 和 $\frac12\int\operatorname{tr}(B F_{mn}F^{mn})$，在乘积上把曲率指标扩到八维。记 $B_\nu=\partial_\epsilon^\nu B[A+\epsilon a]|_0$、$f=\delta F$、$q=-i[a_m,a_n]$。以缩并曲率指标为约定，Hessian 是
$$
S''=\int\operatorname{tr}\!\left(
 B_0(f^2+F_0q+qF_0)+B_1(F_0f+fF_0)+\tfrac12 B_2F_0^2
\right).
$$
这给每个荷支的实际二次型，包括不同 $C$ 读数的根。平行对角规范群保持背景与作用，二次型因此按这些根对分块。以常数 $B_0$ 诱导的正内积施加背景 Feynman 规范，鬼场仍由规范条件的线性化 $D^\dagger D$ 给出。不同背景权重的根一般有 $B_1,B_2$ 贡献，且局域曲率括号也有两端的权重。上节的局域热迹不能直接作为这些根的 Wilson 热迹。[Wilson 滤波器与一阶分差公式](ch39-native-plaquette-finite-wilson-flavor-kinetic.md#任意规范联络方向的首变分)

对 $15$ 和 $45$，只扰动该两线块内的非对角元。其余三线的输运完全固定。两条线的曲率为 $\pm 2\pi u$，两端 $C_0=cI_2$、$B_0=\omega I_2$，其中 $c=7$、$\omega=66$。方格按 $12,13,14,15,23,24,25,34,35,45$ 排，$u$ 的指数为 $(1,0,0,-1,0,0,1,0,0,0)$，$-u$ 取负。按方格背景值分别求变分。

- 在三个非零面，两特征值 $\lambda_\pm=\exp(\pm2\pi i/N)$ 互异，且 $D_N(\lambda_\pm)=0$。$\dot W$ 在两线块中纯非对角，其 $D_N$ 一阶分差为零。因此 $D_N(W_\epsilon)=O(\epsilon^2)$，$P_N(W_\epsilon)=O(\epsilon^4)$。
- 在七个零面，两线块 $W_0=I_2$。定义 $Y_\gamma=-i\dot W_\gamma$，并写 $\ell_\gamma(a)=(Y_\gamma)_{ij}$。沿酉路径，
  $$
  P_N(W_\epsilon)=I_2-\epsilon^2\gamma_NY_\gamma^2+O(\epsilon^3),\qquad
  \gamma_N=\frac{N^2-1}{12}=2380.
  $$
  此式来自 $P_N$ 沿圆周的一阶导数为零、二阶导数为 $-2\gamma_N$。两线块中 $Y_\gamma^2=|\ell_\gamma(a)|^2I_2$。

所以 $B_1=0$，且两线块 $B_2=-4c\gamma_N\sum_{\gamma:u(\gamma)=0}|\ell_\gamma(a)|^2 I_2$。以复根场的外部动能系数 $2\omega$ 归一，内部 Wilson 矢量算子等于局域 Yang–Mills 算子加上
$$
-\frac{2c\gamma_N}{\omega}\, b^2
 \sum_{\gamma:u(\gamma)=0}\ell_\gamma^\dagger\ell_\gamma ,
\qquad b=2\pi\sqrt3,\qquad \frac{2c\gamma_N}{\omega}=\frac{16660}{33}.
$$
这里 $b$ 是单条味线的磁场，根场的磁场为 $2b$。该归一化使用 $\sum_{m,n}(F^0_j)_{mn}(F^0_j)^{mn}=2b^2$，并同时计一对共轭根。方格线积分作用在内部矢量分量上，在外部点上代数相乘，所以二阶修正不含外部导数。有限路径长度与酉平行输运给 $\ell_\gamma$ 的 $L^2$ 有界性。它还消掉沿规范轨道的扰动 $D\lambda$，因为单位和乐的无穷小共轭为零。因此修正保持协变无散度子空间，在该子空间是有界的负半定扰动，保持局域内部算子的紧预解式。[源方格路径、整数与切向复算](ch39-native-plaquette-finite-wilson-flavor-kinetic.py)

## 物理负模及全角度界

在 $15$ 或 $45$ 根取短磁平面的正交标架 $(\vartheta^1,\vartheta^2)$ 和正磁场 $2b$。设 $f$ 为任意固定零格动量下的磁基态，满足 $(D_1+i D_2)f=0$。取 $a=f(\vartheta^1+i\vartheta^2)$。其协变散度为零，磁矩阵 $2i\mathcal F^{ij}$ 在这个极化上取本征值 $-4b$。标量基态的磁能为 $2b$，所以二重磁基态子空间的局域平方质量除以 $M_{\rm KK}^2$ 都是
$$
G[n+\alpha]-\beta,\qquad \alpha=2h\ \text{或}\ z+h .
$$
标量鬼场在该根的内部谱至少为 $+\beta M_{\rm KK}^2$。协变无散度向量若是 $D\lambda$，则 $D^\dagger D\lambda=0$，与这个鬼场隙矛盾。因为 $B_0$ 对两端相等且平行，外部规范场与无散度内部模的二次交叉项经分部积分消失。于是内部负方向在乘积模型中给真正的四维标量。负半定 Wilson 修正与极小极大原理给每根至少两份复模达到上述试验子空间的平方质量上界。

在 $h_0$，$45$ 根沿整个零平面的和乐平凡，取零协变动量。磁基态及磁平面协向量下降到 $(x_1,x_2)$ 商环面。可在两条线各自的零格平坦角上保留相同的共同平坦因子，其输运在闭方格上相消。七个零面的两条边投影共线，故商环面内的闭路径沿同一直线往返。任意从商环面拉回的两线块扰动都给这些零面 $\ell_\gamma(a)=0$。这使 Wilson 算子的修正直接湮灭上述两份磁基态极化，因此两份都是全算子的精确负本征态，平方质量为 $-\beta M_{\rm KK}^2$。

对任意角 $\alpha$，将其模整数约入单位方格。方格沿连接 $(1,0)$ 和 $(0,1)$ 的线分成两个反射全等三角形。第一个三角形在 $G$ 范数下的外心为 $c_*=(2/5,2/5)$，外接平方半径为 $R^2=8/15$。设点 $p$ 的重心权为 $t_j$，三个顶点为 $p_j$，则
$$
\sum_j t_jG[p-p_j]=R^2-G[p-c_*]\le R^2.
$$
至少一个格点的距离平方不超过 $R^2$。应用到两条根各自的 $\alpha$，即得总计至少四份复负模的全角度界。此界对固定六阶 $\kappa$ 的每个实际双钟输入成立。在费米子报告的 $\|h-h_0\|_\infty<4\cdot10^{-5}$ 角盒，$45$ 根取 $n=(-1,-1)$，直接有 $G[2h-(1,1)]\le (40/3)(4\cdot10^{-5})^2$，故它的两份复模都有 $m^2/M_{\rm KK}^2<-0.55132887$。整个证明不要求找到某枚零点，也不要求 $d=x-y$ 落在费米子的开相位带。[费米子角盒与原固定六阶相位盒](ch39-casimir-stationary-short-line-resonance.md#开相位带与轻双重态)

## 玻色一圈量的适用范围

在完整动力学中，实际一圈高斯量是按复根对加总的 $\operatorname{Tr}\log K_{1,B}-2\operatorname{Tr}\log K_0$，其中上节 Hessian 与背景规范项给 $K_{1,B}$。半周期处已显式求出的两份复负模给
$$
2\int_{\mathbb R^4}\frac{d^4p}{(2\pi)^4}\log(p^2-\beta M_{\rm KK}^2+i0).
$$
实欧氏高斯积分沿这两个方向发散，故这组背景没有可用于选取味角的实稳定玻色一圈势。若取同一个 $+i0$ 对数分支，单份平方质量 $-\mu^2$ 的复模在 $p^2<\mu^2$ 给每单位四维体积的虚部 $\mu^4/(32\pi)$。半周期的两份精确模已给 $\operatorname{Im}V_{\rm bos}/M_{\rm KK}^4\ge \beta^2/(16\pi)>0.00604$。全角度四份模给相应下界 $4(\beta-8/15)^2/(32\pi)>1.28\cdot10^{-5}$。这些是对同一分支的高斯负谱贡献界，未求出其余根的全 Wilson 谱或一圈实部。

若味联络是预设的背景源，味规范场和味鬼场的量子贡献为零。若只对保持平行线分裂的 Cartan 联络做积分，中性扰动的闭路和曲率只读同一背景磁通，其高斯量与平坦味角无关。在这两个受限问题中，原报告的费米子势把 $h_0$ 判为局部极大，其结论适用原场表和相位带。完整味动力学的树级负模在加入外部物质前已存在。这里固定内部度量、通量、路径和动能，分析的是连续 $SU(5)_F$ 模型。书中有限格点外尔算子的容许性和传递矩阵需要独立的输入。原书的规范与电弱标度、非微扰手征三代、味谱及质子定则、洛伦兹引力与暗能量四问仍开放。[费米子 Hessian 证书](ch39-casimir-stationary-short-line-resonance.md) · [有限格点问题](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch07-s02-lattice-weyl-and-taste-matching.md#L45) · [原书四问](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)

## 复算

在本目录使用 Python 和现有 python-flint 执行。程序核对源文件的 SHA-256，调用原相位检查和 Wilson 圆分计算，精确核对根通量、方格指数、二阶系数、极化与鬼场计数和零格覆盖半径，再以单线程 128 位 Arb 核对严格数值界。连续负模的存在与半周期取等来自上面的解析推导。[复算程序](ch39-rank-five-dynamical-wilson-boson.py)

~~~sh
python3 -B ch39-rank-five-dynamical-wilson-boson.py
~~~
