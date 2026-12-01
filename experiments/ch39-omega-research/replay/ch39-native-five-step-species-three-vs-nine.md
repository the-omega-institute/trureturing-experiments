# 原五步 Wilson 核把三手征连续指标乘成九

在书中 §7.2.2 的严格闭合五步核上，取调节质量 $m=139/40$、原生 $003$ 味通量以及零标准模型曲率。逐色逐弱权离散化该联络时，对所有边长 $N\ge 40133$ 的等边周期格，书中约定的重叠净指标是 $-9$。反转手征标签得到 $+9$。同一连续背景的核维数是 $(3,0)$。前一个整数来自三锥调节器的度和三条味线的普法夫量，后一个整数来自单份普通连续 Dirac 算子。在 $13^4$ 格点上已复算实际周期磁链和第五步，最大方格转数为 $3/169$，该体积的 Wilson 惯性尚未确定。[书中核与指数律][book] · [有限盒证明][smooth] · [固定 $003$ 背景][witness]

## 同一个自由符号的质量相图

令 $E=(I_4;-\mathbf1^{\mathsf T})$，前四个角为坐标周期基的 Bloch 角，第五个为其和的负值。设 $G=I_4-J_4/5$。五个物理步向 $v_a$ 的 Gram 矩阵是 $EGE^{\mathsf T}=I_5-J_5/5$。原回放以单位 Wilson 系数、零裸费米子质量定义
$$
 W=5-\sum_{a=1}^5\cos p_a,\qquad s=\sum_{a=1}^5v_a\sin p_a,\qquad
 X=W-m+i\gamma(s),\quad H=\gamma_5 X .
$$
自由 $H^2=R^2 I$，其中 $R^2=(W-m)^2+|s|^2$，$D_{\mathrm{ov}}=1+X/R$。在磁背景上，沿用同一五个自旋系数，分别以 $(T_a+T_a^\dagger)/2$ 与 $(T_a-T_a^\dagger)/(2i)$ 替换余弦与正弦，并固定 $T_5=(T_1T_2T_3T_4)^{-1}$。这也固定了非交换时的路径次序。[原自由符号和尖锐谱隙][symbol] · [光滑场核的定义][smooth]

Gram 矩阵的零空间由 $\mathbf1$ 张成，所以 $s=0$ 恰当五个正弦相等。设多数支单位相位为 $b$，另一支为 $-\bar b$，后者的重数 $n\in\{0,1,2\}$。$b=\pm i$ 时两支合一且五相位乘积不为一。闭合条件和临界质量分别为
$$
 b^{\,5-2n}=(-1)^n,\qquad
 W=5-(5-2n)\Re b .
$$
因此所有相位的阶都整除 $30$。给定 $n$ 后，少数支可占任意 $n$ 个位置。以原点的动量到 Clifford 向量定向为正，Jacobian 符号等于 $E^{\mathsf T}\operatorname{diag}(\cos p_a)E$ 的行列式符号。抽出公因子 $\Re b$ 的四次幂，余下的行列式是
$$
 (\prod_a\sigma_a)\sum_a\sigma_a=(-1)^n(5-2n),
$$
其中 $\sigma_a=\pm1$ 区分两支。此式由对角矩阵加秩一矩阵的行列式公式得到，所有根均非退化。设 $A=(25-5\sqrt5)/4$、$B=7/2$、$U=(25+5\sqrt5)/4$。

| 临界 $m$ | 多数相位 $b$ | $n$ | 新轻锥数 | 每锥相对定向 | 越过该值后的轻锥数 | 越过该值后的度 |
|---:|---|---:|---:|---:|---:|---:|
| $0$ | $1$ | 0 | 1 | $+1$ | 1 | $-1$ |
| $A$ | $e^{\pm2\pi i/5}$ | 0 | 2 | $+1$ | 3 | $-3$ |
| $B$ | $e^{\pm i\pi/3}$ | 1 | 10 | $-1$ | 13 | $+7$ |
| $4$ | $1$ | 2 | 10 | $+1$ | 23 | $-3$ |
| $8$ | $-1$ | 1 | 5 | $-1$ | 28 | $+2$ |
| $U$ | $e^{\pm4\pi i/5}$ | 0 | 2 | $+1$ | 30 | $0$ |

当 $m<0$ 时轻锥数和度均为零。表中每行最后两列适用于直到下一临界值的开区间，末行适用于 $m>U$。在临界值处连续自由符号的 $R$ 有零点。其余质量的重叠零点恰为 $s=0,W<m$。归一向量 $(s,W-m)/R$ 的南极定向在前四分量坐标中为负，因此度是表中已进入的全部相对定向之和的负值。第一物种窗为 $0<m<A$。书选 $A<139/40<B$，其中自由核尖锐谱隙为 $139/40-A>1/50$。平凡周期 $13^4$ 自由格只精确采到原点，因为 $13$ 和 $30$ 互素。光滑磁场的倍数由整个 Bloch 环面的度给出，采样到的自由零点数是有限周期盒的另一项数据。[书中质量窗][book] · [固定符号复算][cones]

## 固定联络怎样进入有限格

取 $dx^{1234}$ 为正向，坐标周期一，$c_1(L_z)=z$，二形式顺序为 $12,13,14,23,24,34$。令 $q(z)=z_{12}z_{34}-z_{13}z_{24}+z_{14}z_{23}$ 与 $S=\sqrt5\,*_G$。固定见证用
$$
 u=(1,0,0,0,0,0),\qquad v=Su=(0,1,-1,1,-1,3),\qquad w=-u-v,
$$
故 $q(u),q(v),q(w)=(0,0,3)$。联络在覆盖空间写成 $\nabla=d-2\pi i(\sum_{a<b}z_{ab}x_a\,dx_b+\eta)$，周期移位的过渡函数为 $\exp(2\pi i\sum_{a<b}z_{ab}n_a x_b)$。令 $(x,y)$ 表示原壳双钟的周数，三条线的平坦项是
$$
 \eta_u=xe^3+ye^4,\qquad
 \eta_v=x(e^1-3e^3)+ye^3,\qquad
 \eta_w=-\eta_u-\eta_v.
$$
逐权使用 $z\mapsto\epsilon z,\ \eta\mapsto\epsilon\eta+\beta$，其中 $\epsilon=\pm1$ 分别给基本味丛或对偶味丛，$\beta$ 是零 SM 曲率下该权的平坦周字符。四个可交换的 SM 周期和乐可同时对角化。自旋结构的周期符号等效于附加半整字符。[固定连续联络及逐权假设][witness]

平坦修饰的三处相位各有具体来源。

- 沿磁零方向的周期 $n$，无自旋和乐有磁性项 $\tfrac12\sum_{a<b}z_{ab}n_an_b$。因此 $u$ 在 $(E_3,E_4)$ 上给 $(x,y)$，$v$ 在 $(E_1-E_2,3E_1+E_3+E_4)$ 上给 $(x,\tfrac12+y)$。原证书还固定了坐标搬运时的半整修正。若余切变换为 $P$、磁势系数为严格上三角矩阵 $U_z$，则搬运的平坦项为 $P\eta+\frac12\operatorname{diag}(P U_z P^{\mathsf T})$。原壳正高度的两个钟中至少一个无理，有限阶 $\beta$ 加上自旋字符仍排除两条零指标线的零动量。第三线的指标 $3$ 与磁场配方平方给恰三个正手征零模。任意实平坦扭转保持指标，连续零核的上述排除使用有限阶前提。 [磁零平面与 $A_5$ 搬运][witness]
- 取格距 $h=1/N$，格址 $r\in\{0,\ldots,N-1\}^4$。把正向步的终点纤维搬回起点，坐标链的相位周数为
  $$
  t_i(r)=-h^2\sum_{a<i}z_{ai} r_a-h\eta_i+
         h\,\mathbf1_{r_i=N-1}\sum_{b>i}z_{ib}r_b
          +\mathbf1_{r_i=N-1}s_i^{\mathrm{spin}} .
  $$
  这里 $\eta$ 已含权的平坦和乐，$s_i^{\mathrm{spin}}\in\{0,1/2\}$。第三项来自磁性过渡函数。无论有无这些平坦和乐，按 $T_iT_jT_i^{-1}T_j^{-1}$ 记，$ij$ 方格主转数为 $-z_{ij}/N^2$（在本算例各 $N\ge13$），片总磁通 $C=-z$。相反规整方向给 $C=z$，而 $q(-z)=q(z)$。
- 第五步严格用逆路径。以同一始端、同一终点的直负对角链为基准，有序第五链的周相位多 $h^2\sum_{a<b}z_{ab}/2$，三条线依次多 $h^2(1,3,-4)/2$。沿对应正对角路径积分时，先走第 $a$ 步再走第 $b$ 步使 $x_a\,dx_b$ 比直线多积分 $h^2/2$，取逆给上述符号。端点过渡函数与平坦项在比较中相消。由此得到书中要求的精确闭合核。另取直线对角链、改变次序或搬运后重新排序，须另外验证相应路径和核的保隙性。

## 光滑指数、十三格和调节质量

固定回放的有限盒公式适用于周期盒中四个坐标方向的单位荷 $U(1)$ 链、四维坐标取向 $1234$、严格有序第五步、$m=139/40$，以及六类坐标方格在**实际耦合的每条权线**上满足 $\max|f_{ij}|\le2^{-29}$。核定义为 $H=\gamma_5 X$，$\gamma_5=\gamma_1\gamma_2\gamma_3\gamma_4$，指标 $I=-\frac12\operatorname{Tr}\operatorname{sign}(H)$。固定证明把方格主转数同伦到常通量，在有理磁通网格上用负谱秩的整数性把三阶差分锁为零，再由自由负谱丛的四次陈特征定标。中心平坦和乐可在有隙族内连续改变。结果 $I=-3q(C)$ 是有限盒恒等式，已包含格距修正。公开脚本核验其中的有限估计、秩和定向，书面证明使用向量丛 $K$ 理论。[适用条件与证明][smooth] · [固定算术证书][smooth-code]

此背景 $\max|z_{ij}|=3$，所以 $N\ge\lceil\sqrt{3\cdot2^{29}}\rceil=40133$ 足够，且是满足该条适用界的最小等边整数边长。两条简形式线的指标为零，第三线给 $-9$。公式适用于每个单独弱权和色权；保留两个弱权时，完整双重态指标相加为 $-18$。味对偶、旋转平坦相位或改变自旋都保持这个净数。采用相反的格点手征符号会反转每个净指标。

$13^4$ 格实际的六类闭合磁面均已逐址复算，含所有接缝，合计核对了 514098 个方格和 85683 个第五步。$u$ 的最大转数为 $1/169$，$v,w$ 的最大转数均为 $3/169$。它们超过 $2^{-29}$。两条秩二线的交替型在模 $13$ 上秩二。满秩线 $\det(w_{ij})=9$，所以在 $\mathbb Z/169$ 上仍非退化。其常磁平移的两个 Weyl 对都用阶 $169$ 的时钟。每个不可约磁块因此有 $169^2=13^4$ 个非自旋维度，恰填满整个周期格。磁平移在这里给出一个 $114244$ 阶自旋块，普通 Bloch 分块与局域缺陷的低秩压缩均不给小块。经核对，现有小体积证书的输入是另一种局域磁纹理，不能搬用其惯性值。十三格的精确结论目前是构造、转数和分块规模。真实 $I$ 还取决于指定平坦参数下完整 $H$ 的可逆性和正负惯性，本次未取得其惯性证书。[另一磁纹理的有限证书与支撑][coarse]

改取第一窗内的 $m=1/16$，有可复用的有限盒证明。在 $W\ge1/8$ 处 $R\ge1/16$。在 $W\le1/8$ 处所有 $\cos p_a\ge7/8$，主角总和为零，正弦跨零或全零。Cauchy 不等式给 $(\sum\sin p_a)^2\le4\sum\sin^2 p_a$，从而 $|s|^2\ge 3W/8$ 且 $R^2\ge (1/16)^2$。原帐篷谱隙估计仍给 $1/100$ 的有限磁隙。固定的第一窗见证对符号多项式换用范数界 $16$、次数 $10240000k$，由南极一个原像得到同一光滑界内 $I=-q(C)$。所以同一 $003$ 背景在该质量给每权 $-3$。对第一窗任一固定质量，自由符号在紧环面上有正下界。把帐篷误差压到该下界以下，再按新隙和核范数选差分参数，同一证明给足够细的格上每权 $-3$。可容许的方格转数界一般依赖质量。它改变了调节器的自由物种数。连续调节质量从第一窗到书中窗，自由 $H$ 在 $A$ 闭隙。有隙规范场上指数沿连续调节不变，所以任何连接这两个有隙磁端点的质量路径也必闭隙。保留 $139/40$ 而要求每权净 $-3$，在上述光滑分裂域内等价于 $\sum_j q(C_j)=1$。[第一窗的固定有限盒证明][single]

## 秩三平直应力下的净一

在此段始终用原生 $G$、常系数整通量、行列式联络平凡、三条并行线、零 SM 曲率。设 $z_3=-z_1-z_2$。零 Maxwell 总应力等价于通量协方差的 Hodge 混合块为零。对标准迹或任何给通量系数平面正定二次型的固定 Cartan 动能，协方差像就是通量张成平面，所以该有理平面对 $S$ 不变。秩零给零指标。非零秩一会给整数矩阵 $S$ 一个有理本征值，但 $S^2=5I$。即使撤去应力等式，共线通量 $z_i=k_i z_0$ 也给偶数总指标，因为 $\sum k_i=0$ 且 $\sum k_i^2\equiv0\bmod2$。[Hodge 协方差证明][stress]

假定三线指标都非负，总和为 $1$，则仅可取 $(0,0,1)$ 的排列。把零指标线记为 $u_0,v_0$，有 $u_0\wedge v_0=dx^{1234}$。这两条非零简单形式都是原始整向量，其间有两条不同的有理楔积零直线。$S$ 把两条直线交换，因为它按因子 $5$ 放大楔积，且无有理本征线。由原始性，$Su_0=a v_0,\ Sv_0=b u_0$ 的 $a,b$ 为整数，$ab=5$。由正定性 $u_0\wedge Su_0>0$ 得 $a>0$。换名后 $a=1,b=5$。于是 $v_0=Su_0$，两线在 $G$ 的二形式内积中正交，而且
$$
 1=u_0^{\mathsf T} B_{\wedge} S u_0
   = |u_0|_G^2
   = \sum_{i<j}(u_0)_{ij}^2+\sum_i\left(\sum_j(u_0)_{ij}\right)^2 .
$$
最后一式由 $G^{-1}=I+J$ 展开；第一项若等于 $1$，$u_0$ 是坐标简单形式，第二项等于 $2$。事实上非零整形式的右侧最小正值为 $3$。坐标平方和等于 $2$ 时，两条不同坐标边的整数散度无法全部消去。坐标平方和至少 $3$ 时已达所需下界。故原生度量中没有所需楔积一正交原始零线对。该排除同时覆盖正定加权动能。若三线指标都严格为正，整数性已给总和至少 $3$。

对标准基本表示迹动能，固定证书有更强的无条件符号排除。取前两条独立线的楔积矩阵 $Q$，迹动能的系数矩阵为 $M=\left(\begin{smallmatrix}2&1\\1&2\end{smallmatrix}\right)$。秩二 $S$-不变有理平面同时含一条实自对偶和一条实反自对偶线。它的 Hodge 星是 $\operatorname{sign}(MQ)$，所以当 $\Delta=(\operatorname{tr}MQ)^2-4\det(MQ)>0$ 时其条目生成 $\mathbb Q(\sqrt{\Delta})=\mathbb Q(\sqrt5)$。写 $a=q(z_1)-q(z_2),b=q(z_2)-q(z_3)$，展开得 $\Delta=16(a^2+ab+b^2)$。模 $5$ 下该二次型只在 $(0,0)$ 为零，因为判别式 $-3\equiv2\bmod5$ 非平方。除去 $a,b$ 的共同 $5$ 次幂后，$v_5(\Delta)$ 为偶数，与平方类 $5$ 矛盾。故标准迹动能强制曲率全零，允许负线指标也无济于事。原 $003$ 见证用另一个正定 Cartan 动能，例如逐线权 $(99,19,1)$，其标准迹总应力非零。[标准迹排除][stress] · [原 $003$ 的加权驻点][witness]

放宽到可选择的固定正定加权 Cartan 动能，混合符号的净一确实可达。取 $z=e^{12}+e^{23}+e^{34}$，有 $q(z)=1$、$|z|_G^2=5$，并取
$$
 (z_1,z_2,z_3)=(z,Sz-2z,z-Sz),\qquad (k_1,k_2,k_3)=(5,1,1).
$$
在 $(z,Sz)$ 基中，$\sum k_i z_i z_i^{\mathsf T}$ 的系数矩阵为 $\left(\begin{smallmatrix}10&-3\\-3&2\end{smallmatrix}\right)$，被 $X\mapsto SXS^{\mathsf T}/5$ 固定。这给零总应力，常对易曲率也给无源场方程。三线 $q$ 为 $(1,-1,1)$。每条线非退化，磁场配方平方排除其少数手征，故连续核为 $(2,1)$，任何平坦字符都保持该分拆。这个反手征重数已是混合符号净一的最小值。严格保持该分裂并用原质量时，各线格点净指标为 $(-3,+3,-3)$，从而至少六个负手征与三个正手征零模，净值为 $-3$。将反手征配对移除要求额外的动力学与允许的味混合。

## 四维手征读数的条件

五步重叠指标计量的是四维同一格点背景中两个手征核维数之差。全 Dirac 重叠算子满足 $\{\gamma_5,D\}=D\gamma_5D$，有 $\widehat\gamma_5=\gamma_5(1-D)$ 以及 $D\widehat\gamma_5=-\gamma_5D$。在 $H$ 可逆时 $D=1+\gamma_5\operatorname{sign}(H)$，$I=\operatorname{Tr}[\gamma_5(1-D/2)]=n_+-n_-$。给定背景的净指数不决定成对零模的数量，也不决定哪个自由锥对应哪一代。保持分裂时，各条线的指数分别给本线零模下界。书中同手征物种来自对自由 Dirac 算子另选一个 Weyl 投影。要把任一净数作为相互作用的四维三代谱，须给足完整 SM 表示的手征投影、选定味态的配对与传播、以及允许规范场空间上局域且规范等变的 Weyl 行列式测度。该测度还涉及投影线丛的局域可积性、整体和乐和微扰及全局反常。书中十九点壳升维核的测度结论有自己的算子和规范扇区。固定味背景兼容某个 SM 稳定子，只给该背景的检验。若把味群也动态规范化，相关表示和混合反常须纳入同一测度。第 39 章四问的验收仍开放。[书中 Weyl 测度的适用域][book] · [第 39 章四问][questions]

## 复算

在公开实验的回放目录运行以下命令。脚本只用 Python 标准库，按 SHA-256 核对四项固定输入，复用已有整外代数，逐项检验相位分支及定向、秩三应力、磁零格相位、$13^4$ 全格周期磁链和第五步修正，并用整数平方界认证最小光滑边长。连续磁核、有限盒全局指标与规范测度的适用范围由各处书面推导确定。[复算源码](ch39-native-five-step-species-three-vs-nine.py)

~~~sh
python3 -B ch39-native-five-step-species-three-vs-nine.py
~~~

[book]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-unification/zh/ch07-s02-lattice-weyl-and-taste-matching.md#L45
[symbol]: https://github.com/the-omega-institute/trureturing-experiments/blob/ba0ac9539cdb641744054bf3a0398494f4cba1c8/experiments/ch39-omega-research/replay/%CE%A9%E5%A4%8D%E7%AE%97%E8%AF%B4%E6%98%8E.md#L2434
[cones]: https://github.com/the-omega-institute/trureturing-experiments/blob/ba0ac9539cdb641744054bf3a0398494f4cba1c8/experiments/ch39-omega-research/replay/ch39-simplex-overlap.py
[smooth]: https://github.com/the-omega-institute/trureturing-experiments/blob/ba0ac9539cdb641744054bf3a0398494f4cba1c8/experiments/ch39-omega-research/replay/%CE%A9%E5%A4%8D%E7%AE%97%E8%AF%B4%E6%98%8E.md#L2816
[smooth-code]: https://github.com/the-omega-institute/trureturing-experiments/blob/ba0ac9539cdb641744054bf3a0398494f4cba1c8/experiments/ch39-omega-research/replay/ch39-smooth-flux-index.py
[witness]: https://github.com/the-omega-institute/trureturing-experiments/blob/bbdcc460ce6c39e80ae1b7fef50cb427d4af52c0/experiments/ch39-omega-research/replay/ch39-real-zero-clock-flat-twists-three-chiral-modes.md
[single]: https://github.com/the-omega-institute/trureturing-experiments/blob/f9fd88dd35f2fe6a258b74e7a36352d68b5eb284/experiments/ch39-omega-research/replay/%CE%A9%E5%A4%8D%E7%AE%97%E8%AF%B4%E6%98%8E.md#L5605
[stress]: https://github.com/the-omega-institute/trureturing-experiments/blob/fe82fa6cd4333c2c3ac336bc130f57335867de47/experiments/ch39-omega-research/replay/ch39-three-family-cartan-native-metric-discriminant.md
[coarse]: ch39-single-species-full-torus.md
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
