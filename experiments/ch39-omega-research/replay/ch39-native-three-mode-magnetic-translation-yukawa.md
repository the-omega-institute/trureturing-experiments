# 003 味通量的共同磁平移与三代汤川约束

在公开分类的等权五步四环面上，三条味线同时保持联络的底空间平移群是 $K_{\rm all}=\langle(0,0,1/3,1/3)\rangle\simeq\mathbb Z_3$。它在三个正手征零模上各有一个一维字符。任意保持该平移、且每个汤川通道只带一个希格斯字符的上、下型矩阵，其左手质量平方有共同的本征基。每个通道仍允许三个不同的奇异值。这里使用连续 Dirac 核和通常的同一个左手夸克双重态。 [003 通量分类](https://github.com/the-omega-institute/trureturing-experiments/blob/230bdac434e472ee53883b3248662a42b920140e/experiments/ch39-omega-research/replay/ch39-native-three-flavor-flux-orbits-kinetic-gap.md) · [原生 Wilson 方格作用](https://github.com/the-omega-institute/trureturing-experiments/blob/5ad68e0650db61d1ac07ffbf34e5c70f51bc92a1/experiments/ch39-omega-research/replay/ch39-native-plaquette-finite-wilson-flavor-kinetic.md)

## 1. 有符号通量与两个平移群

取 $e^i=dx_i$，$E_i$ 为对偶的切向整基，取向为 $e^{1234}$，度量为 $G=I_4-J_4/5$。用 $F_z=-2\pi i z$ 的联络约定。代表元的有符号系数按 $12,13,14,23,24,34$ 排列。

| 线 | 六个有符号系数 | Pfaffian |
| --- | --- | ---: |
| $u=e^{12}$ | $(1,0,0,0,0,0)$ | 0 |
| $v=Su,\ S=\sqrt5\,\star_G$ | $(0,1,-1,1,-1,3)$ | 0 |
| $w=-u-v$ | $(-1,-1,1,-1,1,-3)$ | $3$ |

定义反对称矩阵 $Z_{ij}=z_{ij}$（$i<j$），于是 $(\iota_t z)(n)=t^{\mathsf T}Zn$。给定平坦修饰 $\eta$，上三角规范下的势为 $A_z/(2\pi)=x^{\mathsf T}U\,dx+\eta$，其中 $U$ 为 $Z$ 的严格上三角部分。起点 $x$ 的整周期 $n$ 上，平行输运再乘周期过渡函数的逆，给和乐周数 $z(x,n)+n^{\mathsf T}Un/2+\eta(n)$。平移 $t$ 改变它 $z(t,n)$ 周。因此 $\iota_tz$ 必须整。此条件也充分，下节构造提升。三条曲率不同，任何覆盖平移且保持联络的酉映射都须逐线保持曲率的共同特征空间。三条线提升的行列式可取为一，因为 $u+v+w=0$ 且有平行行列式平凡化。味 Weyl 重标只将同一检验的三条线重新排序。

把三张 $Z$ 的行堆叠起来。其整行格的一组基为

$$
 e^1,\quad e^2,\quad e^3-e^4,\quad 3e^4 .
$$

前两项取自 $u$ 的负第二行及第一行。第三项是 $v$ 的第一行。末项是 $v$ 的第三行加 $e^1+e^2$。反向包含可逐行检查，每行的第三、四坐标之和是 3 的倍数。该基的行列式为 3，左上三阶块行列式为 1，故堆叠矩阵的 Smith 非零因子为 $(1,1,1,3)$。等价地，令 $t=(a,b,c,d)$，条件为 $a,b,c-d,3d\in\mathbb Z$。模掉 $\mathbb Z^4$ 后只剩 $0,t_0,2t_0$，其中 $t_0=(0,0,1,1)/3$。

单独第三条线上，令

$$
 p=(1,-1,1,0),\qquad r=(-1,1,0,1),\qquad t_1=p/3.
$$

整列基 $(E_1,E_2,p,r)$ 的行列式为 1。在该基下 $Z_w$ 化为 $(-J)\oplus(-3J)$，其中 $J=\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)$。两个整交替块给类型 $(1,3)$、Smith 因子 $(1,1,3,3)$ 和 $K_3=\langle t_0,t_1\rangle\simeq\mathbb Z_3^2$，因为 $3t_0=p+r$。Pfaffian 是 $(-1)(-3)=3$。决定两群差别的有符号内缩为

| 平移 | $\iota_t u$ | $\iota_t v$ | $\iota_t w$ |
| --- | --- | --- | --- |
| $t_0$ | $(0,0,0,0)$ | $(0,0,-1,1)$ | $(0,0,1,-1)$ |
| $t_1$ | $(1/3,1/3,0,0)$ | $(-1/3,-1/3,0,1)$ | $(0,0,0,-1)$ |

特别地，$w(t_0,t_1)=1/3$。保向整等距 $f$ 将背景拉回时，平移向量随 $f^{-1}$ 搬运。分类中的 20 组无标记通量都在同一 $A_5$ 轨道，六种谱线标记给 120 组，平移群及交换子一并传递。味表示取对偶使三个通量同时变号，合同条件不变，交换子的周数反号。 [保向分类与对偶约定](https://github.com/the-omega-institute/trureturing-experiments/blob/230bdac434e472ee53883b3248662a42b920140e/experiments/ch39-omega-research/replay/ch39-native-three-flavor-flux-orbits-kinetic-gap.md#20-组通量与取向)

## 2. 提升、平坦修饰、全部自旋结构

写自旋结构为 $s\in\{0,\tfrac12\}^4$，用覆盖空间上的平行自旋框。周期条件和拉回方向的提升定义为

$$
\begin{aligned}
\psi(x+n)&=e^{2\pi i(n^{\mathsf T}U x+s(n))}\psi(x),\\
(T_t\psi)(x)&=e^{-2\pi i\,t^{\mathsf T}U x}\psi(x+t).
\end{aligned}
$$

平移造成的势差由前面的相位补偿，故 $T_t$ 与 Dirac 算子和手征分级相容。新的周期条件与原条件相差 $e^{-2\pi i z(t,n)}$，所以 $T_t$ 在同一线丛的旋量上有定义恰当且仅当 $\iota_tz$ 整。反向拉回的提升会改变个别公式的相位约定。以上约定给出

$$
\begin{aligned}
T_tT_{t'}&=e^{-2\pi i\,t'^{\mathsf T}Ut}T_{t+t'},\\
T_tT_{t'}T_t^{-1}T_{t'}^{-1}&=e^{2\pi i z(t,t')}\,I,\\
T_{t+n}&=e^{2\pi i(n^{\mathsf T}Ut+s(n))}T_t,\qquad
T_t^3=e^{2\pi i(s(3t)-3t^{\mathsf T}Ut)}I\quad(3t\in\mathbb Z^4).
\end{aligned}
$$

常数平坦势 $\eta$ 在微分补偿中相消。若选择把沿 $t$ 的平坦输运也乘入提升，$T_t$ 多出常相位 $e^{-2\pi i\eta(t)}$，立方多出 $e^{-2\pi i\eta(3t)}$，交换子不变。同理，乘任意单位标量 $\kappa(t)$ 只把乘法律改乘 $\kappa(t)\kappa(t')/\kappa(t+t')$，使用固定代表元时还需上式的整平移相位。对 $t_0$，三个 $3t_0^{\mathsf T}U t_0$ 依次为 $0,1,-1$，所以此规范下三条线的提升立方都是 $e^{2\pi i(s_3+s_4)}I$。第三线上 $3t_1^{\mathsf T}U_w t_1=1/3$，味符号 $\epsilon=\pm1$ 时 $T_{t_1}^3=e^{2\pi i(s_1-s_2+s_3-\epsilon/3)}I$。除去立方根相位即可在单个核上将各生成元规一化为三阶。

一般地，若用 $G_t(x)\colon E_{x+t}\to E_x$ 作规范补偿，两个提升的积相对于所选 $t+t'$ 提升多出 $G_t(x)G_{t'}(x+t)G_{t+t'}(x)^{-1}$，并包含选定自旋提升的相位。这个规范比值覆盖恒等且保持联络，因而是平行自同构。对连续味稳定子 $\mathrm U(1)^2$，第三线的每个波函数承受同一标量。

第三条线的非退化曲率在有向正交框中是 $f\,\vartheta^{12}+h\,\vartheta^{34}$，其 Pfaffian 为正，故 $fh>0$。两个磁平面的动能配方给 $2\pi(|f|+|h|)$ 的下界。负手征自旋项的绝对值至多 $2\pi|f-h|$，所以该手征有 $4\pi\min(|f|,|h|)>0$ 的平方谱隙。指标 $\tfrac12\int w\wedge w=3$ 给 $(3,0)$。同时翻转 $f,h$ 保持该指标和谱隙。平坦修饰与自旋符号不改配方或指标。 [满秩与秩二线的连续核证书](https://github.com/the-omega-institute/trureturing-experiments/blob/230bdac434e472ee53883b3248662a42b920140e/experiments/ch39-omega-research/replay/ch39-native-three-flavor-flux-orbits-kinetic-gap.md#零方向和乐与实际-dirac-核)

整条味丛恰有三模还需要两条秩二线没有零模。其零方向格基分别为 $(E_3,E_4)$ 和 $(E_1-E_2,3E_1+E_3+E_4)$。每条线的零方向角色在一个整零方向 $n$ 上为

$$
\theta(n)=\epsilon\bigl(n^{\mathsf T}U n/2+\eta(n)\bigr)+s(n)\pmod1 .
$$

该角色非平凡时，至少一条零方向周期条件给严格正的协变动能。角色平凡时，沿零方向平行下降至二维磁环面，原始通量给一枚二维零模，与平坦零平面的两个常旋量相乘，给四维 $(1,1)$。公开见证取 $\eta_u=e^3/4,\ \eta_v=e^1/4,\ \eta_w=-\eta_u-\eta_v$。分别沿 $E_3$ 与 $E_1-E_2$，磁项为 0，且合成角色到整数的距离都是 $1/4$。这对 16 种 $s$ 和两种 $\epsilon$ 同时成立，以平坦 SM 权零为例。若 SM 权另带平坦字符 $\beta$，则上式另加 $\beta(n)$。用任意平坦扭转时，$K_{\rm all}$ 与第三线的三字符仍在。若有 $m$ 条秩二线的合成角色变平凡，则全核为 $(3+m,m)$，三模的汤川结论适用于第三线的三维空间，投影到整个轻谱需重查重数。 [原七权条件](https://github.com/the-omega-institute/trureturing-experiments/blob/230bdac434e472ee53883b3248662a42b920140e/experiments/ch39-omega-research/replay/ch39-native-five-link-coupled-seven-weight-obstruction.md)

## 3. 三个单重字符

在满秩线的正手征核上，记 $A=T_{t_0}$、$B=T_{t_1}$ 与 $\omega=e^{2\pi i/3}$。有限 Heisenberg 关系是

$$
AB=\omega^\epsilon BA.
$$

若 $Av=\lambda v$，则 $v,Bv,B^2v$ 的 $A$ 本征值依次是 $\lambda,\omega^\epsilon\lambda,\omega^{2\epsilon}\lambda$。三个不同值已耗尽三维核。因此在去掉 $A^3$ 的立方根相位后，恰有 $1,\omega,\omega^2$ 各一次。等价地，$B^{-1}A^kB=\omega^{\epsilon k}A^k$，所以 $k=1,2$ 的迹都是 0。规一化后的字符投影秩为 $(3+0+0)/3=1$。对偶互换两个非平凡角色在这条本征轨道上的顺序。$B$ 在这里只作用于满秩线，可用于推导 $A$ 的谱。整个联络的提升在 $t_1$ 处因上表两条分数内缩而失败。

## 4. 单个希格斯字符的汤川质量平方

取 $Y_f:R_f\to Q$，其中 $f=u,d$ 共用同一个左手空间 $Q$ 和同一个酉提升 $U_Q$，对应的右手提升 $U_f$ 可以不同。用项 $\bar Q\,Y_f R_f\,h_f$ 固定约定。若 $h_f$ 的平移相位是 $\chi_f$，则不变性等价于

$$
\chi_f U_Q^\dagger Y_f U_f=Y_f
\quad\Longleftrightarrow\quad
U_QY_fU_f^\dagger=\chi_fY_f.
$$

中性希格斯取 $\chi_f=1$。对于同一双重态 $H$ 和它的共轭 $\widetilde H$，两通道可带相反字符。若用全左手记号 $u^c,d^c$，上式的 $R_f$ 指其粒子取向的共轭空间，故要取共轭表示的提升。设同一生成元的立方仅在规范意义下闭合，即 $U_Q^3=c_QI,\ U_f^3=c_fI$。三次协变式给非零矩阵的相容条件 $\chi_f^3=c_Q/c_f$，正是希格斯立方相位所需的规范荷等式。若重新定相 $U_Q\mapsto a_QU_Q,\ U_f\mapsto a_fU_f$，协变式中的比较相位变为 $(a_Q/a_f)\chi_f$。使用同一个实际提升及其规范补偿时，这些相位对整个张量相消。

对任一单位相位 $\chi_f$，取上述矩阵与其伴随之积，便有

$$
U_QH_fU_Q^\dagger=H_f,\qquad H_f=Y_fY_f^\dagger .
$$

在 $U_Q$ 的单重本征基中，$(\lambda_i-\lambda_j)(H_f)_{ij}=0$，所以 $H_u,H_d$ 都对角且 $[H_u,H_d]=0$。允许的非零矩阵元须满足 $\lambda_{Q,i}/\lambda_{f,j}=\chi_f$。在两边各有三字符且相容条件成立时，这是一个置换支撑，每个允许位置的系数可独立选择。比如相同角色次序、中性通道可取 $Y_f=\operatorname{diag}(1,2,3)$，从而得到三个不同的奇异值。固定荷的规范不变动能若另有正定 Hermitian 矩阵，可先用与提升可交换的正平方根规一化，以上论证随之保留。

通常的弱带电流在同一个 $Q$ 上按味恒等映射配对。有非简并质量时，质量排序与定相至多给 CKM 一个带相位的置换矩阵。它可以改变质量标签的弱配对，每个质量本征态仍只耦合一个对方本征态。所有由不同两行、两列构成的 Jarlskog 四元乘积虚部为零。有简并时，可以选共同本征基。简并子空间的任意换基给出的表观混合角或相位不构成质量与通常弱流的物理不变量。使用任何基都有 $\operatorname{tr}([H_u,H_d]^3)=0$。对一个单字符希格斯，代入任意 VEV $h_f$ 后左平方只多出 $|h_f|^2$。即使 VEV 本身变相，这个模型的质量平方仍遵从同一约束。

## 5. 作用、真空与一个可复算的破缺例

原生方格作用在每个 $x$ 用同一组位移路径，平移把任一路径送到相同路径在平移后的基点。与平坦度量体积一起，这使连续作用对平移协变，其积分平移不变。公开见证的三线有符号面指数包含第 $12$ 面的 $(1,0,-1)$ 和第 $34$ 面的 $(0,3,-3)$。滤波权 $(99,19,1)$ 只读各条线的指数为零的面数。整周期 Wilson 和乐还读到 $z(t,n)\bmod1$，由它们确定固定联络的平移稳定子。在公开的 $13^4$ 周期站点采样中，基本表示的逐面和乐区分三条线。因此同样须逐线比较包绕四个基本周期的和乐，盖空间提升又给充分性。底空间平移只能取 $1/13$ 的整倍数，与 $\langle t_0\rangle$ 的交只有恒等元。对于其他同样能由有符号面和乐区分三条线的 $L$ 分点采样，交的阶数为 $\gcd(L,3)$。这里的三个连续零模依赖连续算子。有限格的有符号 Wilson 质量、手征约定及谱隙需按其自身算子验证。 [原生路径、有限采样与有符号 Wilson 核](https://github.com/the-omega-institute/trureturing-experiments/blob/5ad68e0650db61d1ac07ffbf34e5c70f51bc92a1/experiments/ch39-omega-research/replay/ch39-native-plaquette-finite-wilson-flavor-kinetic.md#einstein-方程有限格点与零点选择) · [书中五步重叠指标](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch07-s02-lattice-weyl-and-taste-matching.md#L45)

若只要求伴随丛的平移，规范中心可吸收三条线共同的平坦三扭角色。具体地，$\tau=(-1,1,1,0)/3$ 对三条线的内缩依次为 $(-1,-1,0,0)/3,\ (-1,-1,0,3)/3,\ (2,2,0,-3)/3$。三者模整格相同，所以任意两条线的差通量可提升。共同角色在基本表示非平凡，$\tau$ 只把基本味线送到扭过这个平坦角色的线。这种伴随提升以基本物质的平坦扭转为代价，无法作为固定 $Q$ 上的额外平移。保持固定背景的规范依赖系数，若由该背景协变地产生，也必须在共同提升下协变。改规范框得到等价矩阵及相同的质量平方交换关系。

要在这些三模上改变质量平方的对齐，可以在作用中加入另一种平移字符，并让两个字符同时进入同一个真空质量矩阵。取各费米子提升 $D=\operatorname{diag}(1,\omega,\omega^2)$，定义 $S e_j=e_{j+1\bmod3}$，故 $DSD^\dagger=\omega S$。取两个同标准模型规范表示、味中性的希格斯双重态 $h_0,h_1$，它们分别带平移字符 $1,\omega$。写下型项的有限矩阵为 $2h_0 I+h_1 S$，上型只用 $\widetilde h_0$ 乘 $\operatorname{diag}(1,2,3)$。每一项都保持共同平移。比如取下列非负的规范与平移不变标量势。

$$
V=(\|h_0\|^2-1)^2+(\|h_1\|^2-1)^2+\bigl|(h_0^\dagger h_1)^3+i\bigr|^2 .
$$

取归一化的中性 VEV $h_0=1,h_1=i$ 时三项均为零。规范不变量 $h_0^\dagger h_1$ 在平移下旋转，因此这个真空只保留恒等底平移。于是

$$
\begin{aligned}
H_u&=\operatorname{diag}(1,4,9),&
H_d&=5I+2i(S-S^\dagger),\\
\operatorname{spec}(H_d)&=\{5-2\sqrt3,5,5+2\sqrt3\},&
\operatorname{tr}([H_u,H_d]^3)&=5760i.
\end{aligned}
$$

最后一式用 $(H_d)_{01}(H_d)_{12}(H_d)_{20}=8i$ 与有向上型平方差乘积 $(-3)(-5)(8)=120$ 即可重算。上型保持给定顺序，下型按 $5,5+2\sqrt3,5-2\sqrt3$ 排列时，CKM 矩阵为 $V_{jk}=\omega^{jk}/\sqrt3$。在此顺序下 $\operatorname{Im}(V_{00}V_{11}V_{01}^*V_{10}^*)=\sqrt3/18$。把第二种字符改成交由平移旋转的固定外源，冻结同样的系数也给这一矩阵，但固定外源会在相互作用中显式破缺平移。原生规范作用给出味通量的一个驻点。附加场、外源及其真空是上述有限模型的额外输入。原四问仍开放。 [原著四问](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)

## 6. 复算与输入

在公开实验仓的 replay 目录运行以下命令。Python 标准库脚本检查固定输入摘要，复用原证书的整通量、度量和面指数，输出 Smith 见证、有符号内缩、20/120 组的计数、16 种自旋结构各两种味符号的相位以及两希格斯的交换子迹。连续核维数由上面的指标和手征谱隙证明给出。 [复算脚本](ch39-native-three-mode-magnetic-translation-yukawa.py)

~~~sh
python3 -B ch39-native-three-mode-magnetic-translation-yukawa.py
~~~

| 公开提交 | 同目录输入 | SHA-256 |
| --- | --- | --- |
| [230bdac43](https://github.com/the-omega-institute/trureturing-experiments/commit/230bdac434e472ee53883b3248662a42b920140e) | ch39-native-three-flavor-flux-orbits-kinetic-gap.md | 1d2b0f6714736cecfcf13d2033e0a7d112d16e0c95bdfe4b669190597c712302 |
| 230bdac43 | ch39-native-three-flavor-flux-orbits-kinetic-gap.py | e715275c039fce5e409d29b1e8f8881e8e6370921cf1f2bd20a9d2ab47c6507f |
| 230bdac43 | ch39-native-five-link-coupled-seven-weight-obstruction.py | 3cad83c388278e34ae55e1587b33777dfa7cf6966f3e9b0579dbf19db0838a55 |
| 230bdac43 | ch39-three-family-cartan-native-metric-discriminant.py | 83fceac1a38e8923f7fd7c97cde721563de9e9f84ea9343e7fd54f6e4be77247 |
| [5ad68e065](https://github.com/the-omega-institute/trureturing-experiments/commit/5ad68e0650db61d1ac07ffbf34e5c70f51bc92a1) | ch39-native-plaquette-finite-wilson-flavor-kinetic.md | 4b36faf1819f3062e8b7aeafd340b926ab29ef10ebe75c08a9661181cc36de03 |
| 5ad68e065 | ch39-native-plaquette-finite-wilson-flavor-kinetic.py | 3cc48a317e085117412dc2f7b4e14677fdc3d8c959f162a70048426c8d707131 |
