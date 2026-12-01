# 普通自对偶三代核的轻体希格斯与夸克谱隙

在同一个荷三不可约自对偶味块上，取规范动能归一的局域味单态标量汤川项。设两支夸克各有一个与代指标无关的系数，希格斯只占据唯一最低内平面波。它的几何质量记为 $h$。归一后的每支 $3\times3$ 汤川矩阵都是两组三维 Dirac 零模的重叠。若该支两个端点的最小正 Dirac 质量分别为 $G_Q,G_X$，则其奇异值满足

$$
\sqrt{\max\{0,1-h^2/\max(G_Q,G_X)^2\}}\ \le\ \sigma_{\min}\ \le\ \sigma_{\max}\ \le\ 1.
$$

因此，若 $h\le130\,\mathrm{GeV}$ 且正谱矢量型夸克都在 $1\,\mathrm{TeV}$ 或以上，每支非零树级零模质量矩阵的最小质量至少是最大质量的 $\sqrt{9831}/100>0.99151$。反过来，若同支最小与最大之比至多 $1/20$，**两个**端点都必须有低于 $131\,\mathrm{GeV}$ 的正 Dirac 质量。结论逐支适用于全部满足前提的相位。证明使用完整连续内 Dirac 谱的首个正质量。

## 1. 自对偶块与共同的质量单位

取标记环面 $X=\mathbb R^4/\mathbb Z^4$、物理取向和 $g_0=I-J_4/5$，其中 $J_4$ 为全一矩阵。物理内度量为 $R^2 g_0$，$M_{\rm KK}=2\pi/R$。用 `cfc31480c` 的秩三瞬子块 $E_3$ 或同处的不可约秩五整块。二者都是普通迹 Yang–Mills 作用的自对偶绝对极小。秩三块先在三重商上用本原 Mukai 向量 $(3,dy_1\wedge dy_2,-1)$ 取得稳定丛，拉回并去迹后仍不可约，物理取向下 $\int_X\operatorname{ch}_2=3$。固定的存在性证明给出了实际度量下的稳定性、行列式平凡化和自对偶性。较早的分裂磁线模型给出七权荷表、短线角色和一圈阈值见证。该见证的磁塔及 Wilson 味动能与本处所取的普通自对偶块属于不同背景。 [普通自对偶替代 `cfc31480c`，§2、§4、§5](https://github.com/the-omega-institute/trureturing-experiments/commit/cfc31480c) · [本地替代证明与复算](ch39-rank-five-self-dual-stable-replacement.md) · [秩三覆盖与不可约性](ch39-native-nonabelian-instanton-three-modes.md#3-三重覆盖把本原输入变成荷三的-su3-丛) · [原分裂模型 `b4268aef` 的正文](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [同提交复算](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py) · [给定实验树 `c93ba236`](https://github.com/the-omega-institute/trureturing-experiments/tree/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research)

固定任一共同自旋结构。将平坦酉线 $\mathcal F_a$ 写在一个全局周期框中，联络为 $d-2\pi i a$，$a$ 为实常系数一形式，和乐为 $e^{2\pi i a(k)}$。记 $D_a^+$ 为味基本块从 $S^+$ 到 $S^-$ 的物理 Weyl 算子，$D_a^-=(D_a^+)^*$。物理自对偶曲率在 $S^-$ 上的 Clifford 作用为零，平直度量和自旋联络给出 $D_a^+D_a^-=\nabla_a^*\nabla_a$。其核是平行截面。自旋符号与 $\mathcal F_a$ 均只乘标量角色，任何非零平行截面的自旋分量都会给味块一条和乐不变线，违背不可约性。故 $\ker D_a^-=0$。平坦扭转的有理陈特征等于秩，$\widehat A(TX)=1$，指标为 $\int_X\operatorname{ch}_2(E)=3$。于是 $K_a=\ker D_a^+$ 的复维数恒为三。对偶保留自对偶性、不可约性和 $\operatorname{ch}_2$，结论也适用于味对偶块。 [固定证明 §3](ch39-rank-five-self-dual-stable-replacement.md#3-全扭转手征核和-nahm-的荷一界限) · [Atiyah–Singer 指标定理](https://doi.org/10.2307/1970715)

超荷用 $q=6Y$。共同的平坦角色 $\chi$ 外供给普通自对偶块，也可取原磁短线处方的数值 $\chi=d(e^3-e^4)$，$d=x-y$。稳定块的三维核对所有实平坦扭转成立。原来从非零磁曲率平行线读出 $\chi$ 的方法以该平行线为前提。 [原超荷读出](ch39-hypercharge-from-native-short-flavor-line.md#由同一味联络取闭路) · [稳定块的超荷来源](ch39-rank-five-self-dual-stable-replacement.md#5-普通作用的稳定范围与超荷来源)

## 2. 允许的标量双线性与电荷共轭

在 $S(U(3)\times U(2))$ 的基本丛 $V,W$ 中，中心线嵌入是 $t\mapsto\operatorname{diag}(t^{-2}I_3,t^3 I_2)$。规定 $Q\in V\otimes W$、$U^c\in\wedge^2 V$、$D^c\in V^\vee$，味表示依次为 $E,E^\vee,E^\vee$。取味单态 $H\in W$，$\widetilde H$ 为其 Hermitian 对偶，$H$ 的中性分量满足 $T_3+Y=0$。色单态弱双重态的整超荷满足 $q\equiv3\pmod6$，因为给群商送入单位元的 $(e^{2\pi i/3}I_3,-I_2,e^{i\pi/3})$ 必须作用平凡。最小绝对值为 $3$。两支相应的荷和为 $1-4+3=0$ 与 $1+2-3=0$。上型规范收缩到 $\det V\otimes\det W\simeq\mathbf 1$，下型沿 $V\otimes V^\vee$ 和 $W\otimes W^\vee$ 作评价。固定一个颜色和中性希格斯分量，使用单位规范收缩，其余共同常数可并入两支系数。 [原荷表与商群表示](ch39-hypercharge-from-native-short-flavor-line.md#商群表示与实际三重核)

两支四维项都用两个独立的左手 Weyl 场，以四维 $SL(2,\mathbb C)$ 的交错张量缩并，再乘内自旋交错式和味评价。为固定内式，令 $S^+$ 与 $S^-$ 在正交标架中各为四元数 $\mathbb H$，复结构为右乘 $i$。取 $j_\pm$ 为右乘 $j$，故 $j_\pm$ 反酉且 $j_\pm^2=-1$。把物理取向的正交余标架依次对应到 $(1,i,j,-k)$。以四元数 $v$ 表示实余向量时，取 $c(v)(s_+,s_-)=(-\bar v s_-,v s_+)$。此取向下自对偶二形式在 $S^-$ 上作用为零，例如 $c(e^1)c(e^2)+c(e^3)c(e^4)$ 在 $S^-$ 上的两项分别左乘 $i,-i$。左乘与右乘交换，故 $j_-$ 与 $j_+$ 交织 Weyl Clifford 作用。两自旋因子由单位四元数左乘，$j_\pm$ 在自旋丛上全局平行，自旋的 $\pm1$ 过渡函数也与它交换。取 Hermitian 内积第一槽反线性。味对偶与平坦线的 Hermitian 识别分别给出平行反酉映射 $E^\vee\to E$ 与 $\mathcal F_a\to\mathcal F_{-a}$。它们和 $j_\pm$ 张量成手征保持的反酉 $J_\pm$。张量平衡关系使该映射对总复数标量取一次共轭。用不含额外 $i$ 的 $\sum c(e^j)\nabla_j$ 约定，有

$$
D^+_{E,-a}J_+=J_-D^+_{E^\vee,a}.
$$

因此 $\langle J_+ x,q\rangle$ 双线性，等同于内自旋交错收缩和味评价。特别地，$U^c$ 与 $D^c$ 的零模经 $J_+$ 分别落在味基本块的 $K_{4\chi}$ 和 $K_{-2\chi}$，相应正谱也保持。若以独立的边界选择赋予两费米子不同的自旋角色，双线性会带额外符号角色。这里的周期标量采用共同自旋结构。

八维局域洛伦兹标量还要求相容的八维费米子表示。复化后 $\mathrm{Spin}(1,7)$ 的半自旋为 $\Delta_8^\pm$。在 $\Lambda^*\mathbb C^4$ 的外代数模型中，配对 $[\tau(s)\wedge t]_4$ 取顶次系数，$\tau$ 反转外积因子。外乘和内缩都对此配对自伴，故其 Clifford 交换子反自伴并生成自旋作用。外乘的等式来自 $\tau(v\wedge s)=\tau(s)\wedge v$。内缩的等式来自 $\tau(\iota s)=(-1)^{p-1}\iota\tau(s)$ 与 $\iota(\tau(s)\wedge t)=0$ 在 $p+\deg t=5$ 的情况。互补次数 $p,4-p$ 同奇偶性，配对分别在同手征半自旋上非退化且对称。交换两槽的符号为 $(-1)^{(4-p)(3-p)/2+p(4-p)-p(p-1)/2}=1$。两半自旋不等价且各自对偶于自身，所以异手征间无复双线性标量。按四外维加四内维分解，同一八维手征包含 $S_{\mathrm{4d},L}\otimes S^+$ 分支。配对在此分支上等于两个交错式的乘积，整体常数可吸收进系数。取 $Q,U^c,D^c$ 为该八维手征的独立复 Weyl 场，就实现本文使用的两支。若取同手征八维场的 Dirac 共轭标量 $\bar\Psi\Psi'$，因 Lorentz Dirac 共轭翻转手征投影而恒为零。若用两未共轭场且其八维手征相反，上述标量也消失。即使自旋允许，若味表示乘积不含单态，例如同为 $SU(3)_F$ 基本且 $H$ 为味单态，顶角仍为零。正谱界适用于此处明确给定的双线性，某支完全被禁止时该支的精确结果为零矩阵。

## 3. 平面波换框给出两支重叠

设 $V_X$ 是物理内体积，记 $U_n(z)=e^{2\pi i n\cdot z}$。在固定的带标记周期框中，荷三希格斯的归一最低模为 $U_{n_0}/\sqrt{V_X}$，其中 $n_0\in\mathbb Z^4$ 最小化 $|3\chi-n|_{g_0^{-1}}$。中性凝聚若只在此模上，两个顶角分别乘 $U_{n_0}$ 和 $U_{-n_0}$。定义

$$
\delta=3\chi-n_0,\qquad h=M_{\rm KK}|\delta|_{g_0^{-1}}.
$$

在原短线方向，$g_0^{-1}=I+J_4$，故平方范数是各坐标平方和再加坐标和的平方。$n_0=(0,0,k,-k)$ 同时逐坐标最短且让坐标和为零，其中 $k$ 是 $3d$ 的最近整数。于是 $h=\sqrt2 M_{\rm KK}\operatorname{dist}(3d,\mathbb Z)$。若 $3d$ 是半整数，两个这样的最低波并列。本结论采用唯一最低波，排除了任意最低波叠加的情形。 [原轻体希格斯的几何质量](ch39-light-bulk-higgs-native-short-gap.md#同一超荷联络给出的质量三角不等式)

周期相位 $U_n$ 与非平凡味丛的全部过渡函数交换，且 $D_{a+n}^+U_n=U_nD_a^+$。它在共同定义域上酉等价地搬运核与正谱。把希格斯相位移进 Hermitian 内积的第一槽，上、下型的共轭对端分别乘 $U_{-n_0}$、$U_{n_0}$，落在

$$
K_{4\chi-n_0}=K_{\chi+\delta},\qquad
K_{-2\chi+n_0}=K_{\chi-\delta}.
$$

换实提升 $\chi\mapsto\chi+k$ 时，$n_0\mapsto n_0+3k$。三个核一同由 $U_k$ 搬运，$\delta$ 与重叠奇异值不变。令 $I_a:\mathbb C^3\to\mathcal H^+$ 为某个核正交基的等距嵌入。在四维用正交代基，除去每支的标量系数和 $V_X^{-1/2}$ 后，双线性在左手两场记号下的条目为 $\langle I_{\chi\pm\delta} e_j,I_\chi e_i\rangle$。改用对端共轭的右手记号可取重叠矩阵 $A_\pm=I_\chi^*I_{\chi\pm\delta}$。两表法至多取共轭、转置和酉基变换，有相同奇异值。模的逐点绝对值恒定是这里能用原 $L^2$ 正交投影的条件。

## 4. 两端 Weyl 谱隙的界

在共同的 $L^2$ 自旋味空间 $\mathcal H^\pm$ 上，$D_a^+$ 取闭定义域 $H^1(S^+\otimes E)$，各端平坦线用同一全局周期框识别。紧环面椭圆正则性给出此域。复合算子 $D_a^-D_a^+$ 的域为 $H^2$，自伴、非负且有紧预解式。令 $P_a$ 为到 $K_a$ 的正交投影，并令

$$
G_a^2=\min\bigl(\operatorname{spec}(D_a^-D_a^+)\setminus\{0\}\bigr).
$$

$G_a>0$，与全 Dirac 算子 $\left(\begin{smallmatrix}0&D_a^-\\D_a^+&0\end{smallmatrix}\right)$ 的最小正绝对谱相同。在 $S^-$ 上它也是 $D_a^+D_a^-$ 的最低本征值的平方根。对任一正本征对，$D_a^+\phi=\lambda\eta$、$D_a^-\eta=\lambda\phi$。从同一八维 Weyl 动能降到四维时，这一对在同一规范表示内给左右四维 Weyl 成分，质量为 $\lambda$，故在设定的未破缺、正则归一质量谱中是矢量型 Dirac 对。

若 $b=a\pm\delta$，则 $B=D_b^+-D_a^+$ 是 Weyl Clifford 乘法 $-iM_{\rm KK}c^+(b-a)$。因 $c^+(v)^*c^+(v)=|v|^2\operatorname{Id}$，其 $L^2$ 范数为 $h$。谱定理对每个 $f\in H^1$ 给出 $G_a\|(1-P_a)f\|\le\|D_a^+ f\|$。特别地，任意 $f\in K_b$ 光滑且满足

$$
\|(1-P_a)f\|\le \frac{\|D_a^+f\|}{G_a}
=\frac{\|Bf\|}{G_a}\le\frac{h}{G_a}\|f\|.
$$

由正交平方和，$P_a|_{K_b}$ 的最小奇异值平方至少为 $\max(0,1-h^2/G_a^2)$，最大奇异值至多为一。交换 $a,b$，$P_b|_{K_a}$ 是前一个压缩的伴随。两个核都为三维，伴随有完全相同的三枚奇异值。因此也可用 $G_b$，取较大的端点谱隙得到开头的界。$h=0$ 时三个核一致，归一矩阵俱为酉。$h\ge\max(G_a,G_b)$ 时下界为零。证明不需要沿连接两端的路径寻找最小谱隙。

## 5. 质量层级、规范阈值和旁观者

给定某支非零整体系数与中性真空幅，树级零模质量为共同标量乘三枚 $\sigma_i$。若要达到 $m_{\min}/m_{\max}\le r<1$，则 $\sigma_{\min}\le r\sigma_{\max}\le r$，所以该支必须满足

$$
G_Q\le \frac{h}{\sqrt{1-r^2}},\qquad
G_X\le \frac{h}{\sqrt{1-r^2}}\quad (X=U^c\ \text{或}\ D^c).
$$

该推论在 $h\ge\max(G_Q,G_X)$ 时同样成立。两支若分别满足 $r_u,r_d$，共有的 $G_Q$ 必须服从两阈的较小值，$G_U,G_D$ 分别服从各自一支的阈。观测比较须把相关质量或 Yukawa 跑到同一匹配尺度和方案。用公开复算的 $1\,\mathrm{TeV}$ 中心输入，$y_c/y_t=311/86160<0.00361$，$y_s/y_b=134/7005<0.01913$。最小与最大之比各不超过相应的中间与最大之比。因此以这两个小数为匹配上限，在 $h\le130\,\mathrm{GeV}$ 时上支两端均低于 $130.001\,\mathrm{GeV}$，下支两端均低于 $130.024\,\mathrm{GeV}$。整个同支质量谱在两端均至少 $1\,\mathrm{TeV}$ 时满足 $(m_{\min}/m_{\max})^2\ge9831/10000$。这项下界实际上只需该支至少有一个端点达到 $1\,\mathrm{TeV}$。 [公开的九味中心输入](ch39-light-yukawa-magnetic-targets.md#输入与适用范围)

设一对或多对矢量型轻子旁观者通过直和加到普通自对偶模型。可采用另有平坦角色的独立无色轻子场，或把固定证明 §4 中的 $\mathcal F_\rho\oplus\mathcal F_{-\rho}$ 作为味束的平行补块。后者的曲率为零，行列式与瞬子荷保持，普通作用的自对偶极小条件保持。轻子专属块与夸克的色表示不同。若旁观平坦味线附于每个代表，味评价 $E\oplus\mathcal F_\rho\oplus\mathcal F_{-\rho}$ 与其对偶的内积为分块正交，$J$ 和 $U_n$ 也逐块搬运，故夸克瞬子块的 Dirac 谱和重叠都是原来的限制。整塔最轻质量可由别块给出，证明所需的仍是瞬子块的 $G_Q,G_U,G_D$。在 $\rho=e^1/3$、$\chi=d(e^3-e^4)$ 的例子中，任一自旋结构的第一角 $s_1\pm1/3$ 距整数至少 $1/6$，平坦味线没有配对零模。若其他扭转使旁观线在夸克表示内产生精确零模，三维限制依然成立，但完整轻夸克质量矩阵还包含额外镜像态，三代匹配须另验。用轻子阈值补规范跑动仍须复算相应模型的全谱。 [平坦旁观线与核计数](ch39-rank-five-self-dual-stable-replacement.md#4-原度量上的秩三块与两条平坦线) · [旧分裂模型的双重态阈值](ch39-three-chiral-vectorlike-resonance-extension.md#完整塔的有理相位盒)

这些质量关系约束同支奇异值。左手矩阵的平方压缩是 $I_\chi^*P_{\chi\pm\delta}I_\chi$，近单位矩阵只约束其本征值与一的距离。简并时任意基都可对角化，微小且互不对易的扰动也可有很不同的本征基。因此这里得不出 CKM 角、CP 相位或跨支质量比。$h$ 是标量的协变动量，$G$ 是未破缺背景中正则归一的 Dirac 质量。用于极点质量或已混合的完整轻重质量矩阵时，需要独立的阈值与重整化匹配，并控制重模混合。这里也未从势导出 $v$、$\lambda$ 或极点希格斯质量。三代数仍来自指定拓扑荷与连续指标。原书四问按同一主联络、无事后拟合的要求均开放。 [原书 §33.9 四问](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [《Omega 统一》第十五章](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md)

## 6. 达界见证与有限复算

在有理系数的 $\mathbb C^4\to\mathbb C$ Weyl 型行算子中取 $A=(5,0,0,0)$、$B=(-9/5,12/5,0,0)$。三端 $A,A+B,A-B$ 的核都为三维，$\|B\|=3$，端点谱隙的平方分别为 $25,16,52$。用第一端核的标准正交基，压缩正交投影的两份 Gram 对角元分别为 $(16/25,1,1)$ 和 $(289/325,1,1)$。上支精确达到 $1-9/25$，且 $\sigma_{\max}=1$，所以同支比值界和较大端点的反推界同时取等。另一支有非平凡角度并满足自己的较大端点界。这是一般谱隙证明的有限达界例，矩形扰动模拟的是算子范数条件。直和一个谱隙为 $1/6$ 的旁观块也保持两份夸克 Gram 矩阵。

实际环面 Dirac 还有一个渐近达界例。换用矩形度量 $\operatorname{diag}(1,1,9,1)$，取单位周期坐标，并以 $e^3=3dx_3$、其余 $e^i=dx_i$ 作正交余标架。取酉线曲率 $F=-2\pi i(dx_1\wedge dx_2+3dx_3\wedge dx_4)$，自对偶且 $\int\operatorname{ch}_2=3$。令 $\mathfrak b=2\pi$ 为两个正交磁平面的共同磁强。在每个平面上，$[\nabla_1,\nabla_2]=-i\mathfrak b$ 的交换关系给 $-\nabla_1^2-\nabla_2^2=(\nabla_1+i\nabla_2)^*(\nabla_1+i\nabla_2)+\mathfrak b$，另一平面同理。故标量协变 Laplacian 至少为 $2\mathfrak b$，对任何平坦扭转都成立。负手征 Laplacian 相同，所以负手征核空。指标给三个正手征零模。正手征曲率项夹在 $-2\mathfrak b$ 和 $2\mathfrak b$ 之间，因为每个 $-i c(e^i)c(e^j)$ 的本征值为 $\pm1$。由 $D^2\phi=0$ 及上述两个非负二次型之和，每个正手征零模都是标量 Laplacian 的 $2\mathfrak b$ 本征态。平行 Clifford 乘法保持该标量本征值，所以真实谱隙 $G=\sqrt{2\mathfrak b}$，各扭转相同。

在一条平坦参数直线上写 $D_t^+=D_0^++tC$，$C$ 为实余向量的零阶 Clifford 扰动，$h=|t|\|C\|$。$D_0^+$ 从 $K_0^\perp\cap H^1$ 到 $\mathcal H^-$ 可逆，由椭圆估计逆有界。小 $t$ 时在该补空间用 Neumann 级数求逆，得到 $K_t$ 是 $K_0$ 上的图，图算子的一阶项为 $-t (D_0^+|_{K_0^\perp})^{-1}C|_{K_0}$。$C\phi$ 位于负手征最低 Laplacian 空间，故逆把其范数恰除以 $G$。于是对单位 $\phi\in K_0$，图的一阶法向范数为 $|t|\|C\|/G$。在有限维核上余项一致，图的归一公式给 $1-\sigma_{\min}^2=(h/G)^2+O((h/G)^3)$。这说明二次损失系数在真实自对偶环面 Dirac 类中可渐近达到。此例的度量、非零第一陈类与指定的普通 $SU(3)_F$ 块有别。指定块的非零相位是否达到等号，仍无实例。

在本目录运行以下命令。只用 Python 标准库，直接复用固定自对偶证书及其源文件摘要。新增计算用整数和分数核对商群荷、最近波及其并列情形、反酉自旋与 Clifford 恒等式、数值门槛、直和、达界矩阵及矩形环面见证的整通量。解析存在性、无限维投影不等式与连续环面渐近式由上文证明。 [复算脚本](ch39-stable-kernel-light-higgs-yukawa-gap.py)

~~~sh
python3 -B ch39-stable-kernel-light-higgs-yukawa-gap.py
~~~

Python 3.12.13 实跑退出码为 0，标准错误为空。含末行换行的标准输出共 1967 字节，SHA-256 为 `29c5b8e7d1e8fc3df6775ad0315adb597f16e8023efd297a382245fbadaefb72`。脚本 SHA-256 为 `115eade91aebc556c473784eff6bee6d9f68624e0e6f7104dcb4de70be7c2d33`。
