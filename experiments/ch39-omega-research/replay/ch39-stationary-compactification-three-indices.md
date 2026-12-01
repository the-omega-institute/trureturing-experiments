# 平稳时间紧化与共同 Spinᶜ 三代指标

设 $\Sigma$ 为闭连通定向光滑三流形，$f\colon\Sigma\to\Sigma$ 为保向微分同胚。把 $[0,1]\times\Sigma$ 的两端按 $(1,z)\sim(0,f(z))$ 粘合，得到定向四维映射环面 $M_f$。恒等单值给出 $S^1\times\Sigma$。周期化只用于测试闭四维的椭圆 Dirac 指标，任意 $f$ 都可用于这个拓扑测试。若要求给定的标准平稳系数也能粘合，则另需 $f^*h=h,\ f^*\beta=\beta,\ f^*V=V$。[标准平稳的零收敛分类](ch39-stationary-three-topology-growth.md)

**书面结论。** 所有 $M_f$ 均有 $\sigma(M_f)=0$。取原共同规范丛的五个完整指标，若行列式类 $d=k\,c_1(W)$，则任意整数 $k$ 都无法实现三代目标。若允许独立选择 $d$ 和规范丛，目标可实现当且仅当
$$
r=\dim_{\mathbb Q}\ker(f^*-1\mid H^1(\Sigma;\mathbb Q))>0.
$$
对积空间，条件就是 $b_1(\Sigma)>0$。若还要求 $c_1(W)$ 在自由交格上非零，则条件加强为 $r\ge2$。[原五指标与字符约束](ch39-spin-c-common-determinant.md)

## 王正合列与签名

记 $i\colon\Sigma\hookrightarrow M_f$ 为一个定向纤维的嵌入。王正合列中间一段给出
$$
0\longrightarrow
\operatorname{coker}(f^*-1\mid H^1(\Sigma))
\xrightarrow{i_!} H^2(M_f)
\xrightarrow{i^*}
\ker(f^*-1\mid H^2(\Sigma))
\longrightarrow0 .
$$
这里用 $\mathbb Z$ 或 $\mathbb Q$ 系数均成立。把底圆在纤维处切开可见左箭头是余维一的 Gysin 映射。相对上同调里的箭头沿小法向区间乘 Thom 类，再映到绝对上同调。采用相容取向，投影公式给
$$
\langle i_!u\smile z,[M_f]\rangle=\langle u\smile i^*z,[\Sigma]\rangle .
$$
因 $i^*i_!=0$，左端的像是全零配对子空间。纤维上的 Poincaré 配对使 $H^2(\Sigma;\mathbb Q)$ 成为 $H^1(\Sigma;\mathbb Q)$ 的对偶。$f$ 保向，所以其在两边的作用互逆对偶。于是 $H^2$ 的不变子空间与 $H^1$ 的余不变量对偶，两者维数都为 $r$。因此 $b_2(M_f)=2r$，而中维交配对有一个 $r$ 维全零配对子空间。实交配对由 Poincaré 对偶非退化，正负惯性指数均至少为 $r$，其和为 $2r$，故各等于 $r$，包括 $r=0$ 的情形。因此 $\sigma(M_f)=r-r=0$。

## 五个指标的共同约束

记 $x=c_1(W)=-c_1(V)$，$A=\langle x^2,[M_f]\rangle$，$B=\langle dx,[M_f]\rangle$，$b=\langle c_2(V),[M_f]\rangle$，$c=\langle c_2(W),[M_f]\rangle$，以及 $g=(\langle d^2,[M_f]\rangle-\sigma)/8$。按 $(Q,L,u^c,d^c,e^c)$ 排列，五行完整指标为
$$
\left(6g+\tfrac{3A+B}{2}-2b-3c,\quad
2g+\tfrac{A-B}{2}-c,\quad
3g+A-B-b,\quad
3g+\tfrac{A+B}{2}-b,\quad
g+\tfrac{A+B}{2}\right).
$$
以 $(1,-3,-4,2,6)$ 加权求和给 $10B$，而 $I_{e^c}-I_{u^c}+I_{d^c}=g+2B$。目标 $(18,6,9,9,3)$ 使这两项分别为 $0,3$。从后三个待定量对应的 $e^c,d^c,L$ 三行得到 $(g,A,B,b,c)=(3,0,0,0,0)$。反代给原五元组，故在 $M_f$ 上等价于
$$
\langle d^2,[M_f]\rangle=24,\qquad
A=B=b=c=0,\qquad d\bmod2=w_2(TM_f).
$$
最后一项是 Spinᶜ 行列式的提升条件。字符行列式 $d=kx$ 使 $\langle d^2,[M_f]\rangle=k^2A=0$，因此目标要求的签名必须是 $-24$，与映射环面签名矛盾。普通自旋 Dirac 情形 $d=0$ 也给 $g=0$。[指标反解与 Spinᶜ 提升条件](ch39-spin-c-common-determinant.md#指标与整数反解)

## 任意单值的整格构造

令 $\mathcal L=H^2(M_f;\mathbb Z)/\operatorname{Tor}$，记交配对为 $\cdot$。它是幺模整格。把王列左端的像在 $\mathcal L$ 中饱和，得到原始的秩 $r$ 全零配对子格 $U$。饱和指取像的有理张成空间与 $\mathcal L$ 的交，因而也覆盖由挠类造成的非原始像。由秩和非退化性，$U^\perp=U$。原始性使 $U$ 是自由群的直和因子，每个整数线性泛函可延伸到 $\mathcal L$。结合幺模性，给定 $U$ 的基 $e_i$，可找 $y_j$ 满足 $e_i\cdot y_j=\delta_{ij}$。配对映射 $\mathcal L\to U^*$ 的核为 $U$，所以 $e_i,y_j$ 合成整基。对每个 $i<j$，令 $y_j\leftarrow y_j-(y_i\cdot y_j)e_i$ 可消去这一非对角元，并保持其他非对角元与所有 $e_i\cdot y_j$，往 $y_i$ 加 $e_i$ 的整数倍使 $y_i^2$ 每次改变偶数。得到 $r$ 个正交平面，每个的矩阵为
$$
\begin{pmatrix}0&1\\1&\varepsilon_i\end{pmatrix},
\qquad \varepsilon_i\in\{0,1\}.
$$

在第 $i$ 个平面，$a_i e_i+b_i y_i$ 为特征向量的条件是 $b_i$ 偶且 $a_i\equiv\varepsilon_i\bmod2$。特征向量 $\kappa$ 的定义是 $\kappa\cdot z\equiv z^2\bmod2$ 对每个 $z\in\mathcal L$ 成立。若 $r\ge1$，在首平面取 $2e_1+6y_1$（$\varepsilon_1=0$）或 $e_1+4y_1$（$\varepsilon_1=1$）。两者的平方分别为 $2\cdot2\cdot6=24$ 与 $2\cdot1\cdot4+4^2=24$。在每个其余平面取 $\varepsilon_i e_i$，其平方为零。总向量 $\kappa$ 为特征，且 $\kappa^2=24$。

下面把这个自由格向量提升成真正的 Spinᶜ 行列式类。取任意整提升 $d_0$ 到 $H^2(M_f;\mathbb Z)$，以 $\rho$ 记模二约化。由吴公式，$\rho d_0$ 与 $w_2$ 在自由的整数二维同调循环上的求值相同。对挠循环 $z\in H_2(M_f;\mathbb Z)$，其整数 Poincaré 对偶 $u$ 也是挠类。吴公式给 $\langle w_2,\rho z\rangle=\langle\rho(u^2),[M_f]_2\rangle=0$，因为 $H^4(M_f;\mathbb Z)\cong\mathbb Z$ 且 $u^2$ 为挠。于是差 $\rho d_0-w_2$ 在所有整循环上求值为零，按万有系数定理属于 $\operatorname{Ext}(H_1(M_f;\mathbb Z),\mathbb Z/2)$。系数约化给出的
$$
\operatorname{Ext}(H_1(M_f;\mathbb Z),\mathbb Z)
\longrightarrow \operatorname{Ext}(H_1(M_f;\mathbb Z),\mathbb Z/2)
$$
满射。在每个循环挠直和因子上，这是 $\mathbb Z/n\to(\mathbb Z/2)/n(\mathbb Z/2)$。前者作为整数上同调中的挠子群，故可选挠类 $t$ 使 $d=d_0+t$ 约化为 $w_2$。挠修正保持所有整交数。复线丛由 $H^2(M_f;\mathbb Z)$ 分类，模二条件保证该线可作为 Spinᶜ 行列式。

取 $x=0$，或在 $r\ge2$ 时取自由类 $x=e_2$ 的任意整提升，此时 $x^2=dx=0$。取 $c_1(A_x)=x$ 的线丛，令 $V=A_x^{-1}\oplus\mathbf1^2,\ W=A_x\oplus\mathbf1$，沿用自然的共同平凡化 $\det V\otimes\det W\simeq\mathbf1$。这些丛的第二陈类为零，可配同一个 $S(U(3)\times U(2))$ 规范联络。若 $r=0$，任何 $d$ 的平方都为零。若 $r=1$ 且 $d^2=24$，签名型为 $(1,1)$，$d$ 的正交补负定，所有满足 $x^2=dx=0$ 的 $x$ 都是挠类。故在 $r=1$ 时，若只要求 $x\ne0$，允许目标的充要条件是 $\operatorname{Tor}H^2(M_f;\mathbb Z)\ne0$。对已经固定的独立 $d$，在可自由选规范丛时，条件就是 $d\bmod2=w_2$ 与 $d^2=24$。

## 自旋、二挠与积空间

每个定向闭三流形可自旋。吴公式给 $v_2=0$，因为 $\mathrm{Sq}^2$ 在次数一上为零，故 $w_2=v_2+w_1^2=0$。在 $M_f$ 上，切丛分解为竖直切丛加一条平凡实线。$M_f$ 可自旋当且仅当 $f$ 固定 $\Sigma$ 的某个自旋结构的同构类。从圆柱上的竖直自旋结构限制到两端得到必要性，沿自旋结构同构粘合得到充分性。自旋结构组成 $H^1(\Sigma;\mathbb Z/2)$ 的挠子，故此判据使用单值在该挠子上的仿射作用。$r$ 只读取有理线性作用。

在自旋背景有 $d\bmod2=0\iff d\in 2H^2(M_f;\mathbb Z)$，由系数序列 $\mathbb Z\xrightarrow{2}\mathbb Z\to\mathbb Z/2$ 的正合性得出。固定自由格向量 $\kappa$ 后，能完成所需提升的挠修正组成 $t_0+2\operatorname{Tor}$，其中 $t_0$ 由 $w_2$ 和所取整提升决定。奇阶挠分量可任取，因为其倍增可逆。二初级分量须满足这个陪集条件。阶二元素若来自 $\mathbb Z/2$ 直和因子，便无法由该因子中的元素加倍得到。在 $\mathbb Z/4$ 里，阶二元素本身是一个倍增。扭曲自旋结构所用线丛的第一陈类相差一个二挠类时，可以给出相同的行列式类与指标。

取 $\Sigma=S^2\times S^1$ 作奇交格例。令 $f(s,z)=(s,R_s z)$，$s$ 绕空间圆一周时 $R_s$ 围固定轴转一周。则 $M_f$ 是底为 $T^2$ 的定向 $S^2$ 丛，固定北极给一个截面。该截面的法向平面丛由绕数一的平面转动粘合，Euler 数为 $\pm1$，所以截面自交为奇数。这个 $f$ 与恒等单值都有 $r=1$，而前者的映射环面有奇交格且不可自旋。

偶交格本身也无法检测全部 $w_2$。例如取球面空间 $L(8,3)$，按生成元 $\gamma(z_1,z_2)=(\zeta z_1,\zeta^3 z_2)$ 取商，其中 $\zeta=\exp(2\pi i/8)$。坐标交换 $f$ 保向并将 $\gamma$ 共轭到 $\gamma^3$。在 $\mathrm{Spin}(4)$ 中，取 $\gamma$ 的提升 $\hat\gamma$，它对应两正交平面的半角 $\pi/8,3\pi/8$，且 $\hat\gamma^8=1$。两种自旋结构对应 $+\hat\gamma$ 与 $-\hat\gamma$ 的循环群提升，这由 $S^3$ 的唯一自旋结构与 $\mathbb R^4=\mathbb C^2$ 的定向法线标架限制得到。坐标交换的任一提升把半角互换。第二半角与 $\hat\gamma^3$ 相差 $\pi$，所以共轭给 $-\hat\gamma^3$。因 3 为奇数，两个循环群提升被交换，$M_f$ 不可自旋。王列给 $H^2(M_f;\mathbb Z)=\ker(3-1\mid\mathbb Z/8)\cong\mathbb Z/2$，所以非零 $w_2$ 由挠类提升。此处 $r=0$，交格为零，故仍无三代目标。

对积 $M=S^1\times\Sigma$，取时间圆生成元 $\tau$ 并把时间放在取向首位。Künneth 分解给
$$
H^2(M;\mathbb Z)=H^2(\Sigma;\mathbb Z)\oplus \tau H^1(\Sigma;\mathbb Z).
$$
取 $H^1(\Sigma;\mathbb Z)$ 的基 $u_i$ 和 $H^2(\Sigma;\mathbb Z)/\operatorname{Tor}$ 的对偶基的整提升 $v_j$，使 $\langle u_i v_j,[\Sigma]\rangle=\delta_{ij}$。于是 $e_i=\tau u_i,\ y_i=v_i$ 给 $b_1(\Sigma)$ 个偶双曲平面。积可自旋。任取两个整数向量 $p,q$ 及挠类 $t$，设
$$
d=2\left(\sum_i p_i e_i+\sum_i q_i y_i+t\right).
$$
有 $\langle d^2,[M]\rangle=8\,p\cdot q$，故对积，全部可实现目标的独立行列式正是上述 $p\cdot q=3$ 的类。可取 $p_1=1,q_1=3$，其余为零。以 $c_1=e_1+3y_1$ 的线丛扭曲任一积自旋结构即得一个显式 Spinᶜ 提升。

## 三种标准平稳空间的判据

以下空间均按第四问分类的定向部分取闭商。球面类的基本群有限，故 $b_1=0$。$S^2\times\mathbb R$ 类的两个定向紧商是 $S^2\times S^1$ 和 $\mathbb{RP}^3\#\mathbb{RP}^3$。后者的第一整同调为 $(\mathbb Z/2)^2$，故 $b_1=0$。欧氏类取平移三环面有限覆盖，$H^1(\Sigma;\mathbb Q)$ 是有限线性和乐的不变空间。和乐在 $\mathrm{SO}(3)$ 内，若固定二维子空间就固定其正交轴，因而平凡。故 $b_1\in\{0,1,3\}$，且 $b_1=3$ 时 $\Sigma=T^3$。[第四问的标准平稳拓扑分类](ch39-stationary-three-topology-growth.md#精确分类)

| 定向空间 $\Sigma$ | 积上的独立行列式 | $M_f$ 上的独立行列式 |
| --- | --- | --- |
| 球面空间 | 无 | 无 |
| $S^2\times S^1$ | 有 | 当且仅当 $f^*=+1$ 作用在 $H^1(\Sigma;\mathbb Z)$ |
| $\mathbb{RP}^3\#\mathbb{RP}^3$ | 无 | 无 |
| 欧氏，$b_1=0$ | 无 | 无 |
| 欧氏，$b_1=1$ | 有 | 当且仅当 $f^*=+1$ 作用在 $H^1(\Sigma;\mathbb Z)$ |
| 欧氏，$T^3$ | 有 | 当且仅当 $f^*$ 在 $H^1(\Sigma;\mathbb Q)$ 有特征值 $1$ |

在 $S^2\times S^1$ 的积上，取 $e_1$ 为时间圆与空间圆生成元的杯积，$y_1$ 为球面面积的单位整类。在 $T^3$ 的积上，取空间生成元 $u_1,u_2,u_3$，可令 $e_1=\tau u_1,\ y_1=u_2u_3$，另取 $x=\tau u_2$ 给非零自由规范类。平坦 $b_1=1$ 的例子可取二维环面按 $-I$ 粘成的空间，配沿单值粘合的平坦度规。其 $H_1=\mathbb Z\oplus(\mathbb Z/2)^2$，取自由生成元及其 Poincaré 对偶配成 $e_1,y_1$，用同一 $d=2e_1+6y_1$。在其积上可取任一非零二挠类作 $x$。独立行列式 $d$ 的这两个 $\mathbb Z/2$ 挠分量必须为零。所有挠分量的整交数均为零。

## 非紧平稳时空与两问的边界

从 $\mathbb R\times\Sigma$ 到 $M_f$ 是拉回底圆万有覆叠得到的覆盖。非紧空间形变收缩到 $\Sigma$，故普通 $H^4$ 与 $H_4$ 都为零。上面的平方、签名和指标关系用的是闭四维基本类。覆盖拉回会丢掉依赖时间圆的交数，例如从 $M_f$ 拉回一个平方为 $24$ 的 $d$，其普通平方落在零群。紧支撑上同调和局部有限基本类需要相应的支撑条件才能配对。非紧 Dirac 的 Fredholm 性和指标另取决于算子的定义域、无穷远条件及可能的端谱贡献，因此闭流形的存在构造与排除式均无直接的非紧推论。

这项周期化检验给第二问的净手征数加上一项闭四维拓扑条件。独立行列式的实现用了事先选择的 Spinᶜ 背景，第二问的动力学选代、相互作用外尔测度与连续极限仍待确定。第四问的空间分类依赖全局标准平稳与零收敛假设，洛伦兹连续引力与暗能量的推导仍待确定。原四问保持开放。[第二问共同作用量要求](https://github.com/the-omega-institute/trureturing-books/blob/main/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [四问验收口径](https://github.com/the-omega-institute/trureturing-books/blob/main/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q2-interacting-chiral-lattice)

## 复算

在当前目录用 Python 3.10 或更新版本运行。

~~~sh
python3 -IB ch39-stationary-compactification-three-indices.py
~~~

脚本沿用既有五指标与反解。它用给定整数矩阵复算 13 个单值实例的不变秩，其中三环面例覆盖 $r=0,1,2,3$。它还核验秩不超过三的全部 15 个交格奇偶块模型，检查签名、特征同余、五个指标以及挠例的倍增与球面单值数据。流形交格、行列式提升与非紧边界由上面的书面论证给出。[本项脚本](ch39-stationary-compactification-three-indices.py) · [既有指标脚本](ch39-spin-c-common-determinant.py)
