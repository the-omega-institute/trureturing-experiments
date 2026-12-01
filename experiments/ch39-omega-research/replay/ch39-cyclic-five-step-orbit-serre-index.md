# 原生五步循环上的等变 Serre 三代指标

固定原生五步、度量 $G_0=I_4-\mathbf1\mathbf1^{\mathsf T}/5$ 和五角星整二形式 $f=(0,1,-1,0,1,0)$。它们给出一张固定的主极化阿贝尔曲面 $A$。在周期圆 $x=t v_1$ 上，除有限个 $t\bmod 1$ 外，单个自由 $C_5$ 轨道给出一个斜率稳定的秩二 Serre 扩张。扩张可作行列式平凡的 $C_5$ 等变提升，并在原物理取向上给出自对偶 $SU(2)$ 味联络。令 $t$ 取原壳第一只钟在实际黎曼零点的读数，则可作此构造的零点编号有自然密度一。每个所得联络在任意自旋结构、任意平坦酉线扭转下，基本和对偶味表示各有手征核 $(3,0)$。

度量和物理手征沿用 `b4268aef0620204f39eb346a5c4f4520d944cd6e` 的秩五共振模型。固定实验树 `c93ba23686a3890d7ccfe5c81ff18b636f90c038` 给出了另一条连续荷三与手征消失的路线。五点 Serre 列沿用 `0f1564476` 的构造，那里从五个独立的一般点选样，这里固定循环不变的极化，在同一周期圆上构造一组受循环约束的五点。[秩五源文][source] · [源复算][source-replay] · [固定树上的不可约味联络][earlier] · [一般五点的书面证明][generic]

## 1. 原格、复结构与完整 Néron–Severi 格

取 $v_i=e_i (1\le i\le4)$、$v_5=-\sum_{i=1}^4 e_i$，令 $R v_i=v_{i+1}$，下标模五。五步的 Gram 矩阵是 $I_5-J_5/5$，故 $R$ 保持 $G_0$。在四个整基向量上，$R$ 的各列为 $e_2,e_3,e_4,-\mathbf1$，其特征多项式是 $1+X+X^2+X^3+X^4$，行列式为一。以下二形式坐标按 $(12,13,14,23,24,34)$，物理取向为 $dx_1\wedge\cdots\wedge dx_4$。[原生五步与 Gram 矩阵](ch39-native-five-step-species-three-vs-nine.md#同一个自由符号的质量相图)

设 $K=\bigwedge^2G_0^{-1}$，$B$ 为物理取向的楔积配对矩阵，$S=\sqrt5\,*_{\rm phys}=BK$。这里 $G_0^{-1}=I_4+J_4$、$S^2=5I_6$、环面体积 $v=1/\sqrt5$。交换到反向取向后，$*_-=-S/\sqrt5$。在六坐标上求 $R^*d=d$，得到

$$
d(a,b)=(a,b,-b,a,b,a)=a p+b f,\qquad p=(1,0,0,1,0,1).
$$

也可用循环读出这组等式，依次令 $d(v_i,v_{i+1})=a$、$d(v_i,v_{i+2})=b$，另两种有向间隔由反对称性给出。矩阵乘法和 Pfaffian 公式给出

$$
S p=2p-f,\qquad Sf=-p-2f,\qquad
|d(a,b)|_{G_0}^2=5(a^2+b^2),\qquad
\operatorname{Pf}_{\rm phys}(d(a,b))=a^2-ab-b^2.
$$

所以 $f^2=2$（反向交数），$f_+=(f-Sf/\sqrt5)/2$ 满足 $|f_+|^2=5/2+\sqrt5$。以 `0f1564476` 的相同方法置

$$
\omega=\frac{\sqrt2\, f_+}{|f_+|},\qquad G_0(Iu,w)=\omega(u,w).
$$

范数平方为二的反向自对偶二形式给出常系数正交复结构 $I$，可积且保留原度量。$R$ 保持 $f,G_0$ 及取向，故保持 $\omega$ 并关于 $I$ 全纯。其复取向为反向取向。$f$ 是实 $(1,1)$ 形式，两个厄米特特征值的和、积皆正，分别来自 $f\cdot\omega>0$ 与 $f^2>0$。因此 $f$ 是正定整 Riemann 形式，给出阿贝尔曲面及主极化，后者由 $f^2/2=1$ 得出。[一般五点构造的复结构][generic] · [Milne，《Abelian Varieties》，§2、§11][milne]

反向自对偶部分在 $\mathbb R f_+$ 中，是常系数实二形式为 $(1,1)$ 的充要条件。若 $d$ 有理且为 $(1,1)$，则

$$
d-Sd/\sqrt5=\lambda(f-Sf/\sqrt5).
$$

在右侧因子非零的任一坐标取商，得 $\lambda$ 属于 $\mathbb Q(\sqrt5)$。写 $\lambda=u+w\sqrt5$ 并比较有理部，得 $d=u f-w Sf$。反向自对偶投影把 $Sf$ 送到 $-\sqrt5 f_+$，故其逆命题也成立。所有调和二形式在平坦环面上都有常系数，Lefschetz $(1,1)$ 定理遂给出完整的格

$$
\operatorname{NS}(A)_{\mathbb Q}=\langle f,Sf\rangle_{\mathbb Q}
=\langle p,f\rangle_{\mathbb Q}=H^2(A,\mathbb Q)^{R^*},\qquad
\operatorname{NS}(A)=\mathbb Z p\oplus\mathbb Z f.
$$

整性由前两个坐标恰为 $a,b$ 得到。平方为零的有理类只有零，因为 $a^2-ab-b^2=0$ 的两条零线的斜率含 $\sqrt5$。任何椭圆子群可平移成不相交的纤维，因而会给出一个正面积、平方为零的类。故 $A$ 无椭圆因子或椭圆子曲线，在二维即为单纯阿贝尔曲面。

## 2. 面积界与 theta 平移

令 $A_d=d\cdot\omega$ 表示面积，$A_f=v\sqrt{5+2\sqrt5}$。非零有效除子 $D$ 的类 $d$ 具有 $A_d>0$ 且 $d^2\ge0$，后者可通过平移 $D$ 与其各不可约分量作适当相交得到。对 $A_d\le A_f$，Hodge 指标不等式和整格偶性给出

$$
d^2\le \frac{A_d^2}{\omega^2}\le\frac{A_f^2}{\omega^2}
=1+\frac{\sqrt5}{2}<4,\qquad d^2\in2\mathbb Z.
$$

无非零各向同性类，故 $d^2=2$。对 $(1,1)$ 类有 $d^2=v(2|d_+|^2-|d|^2)$、$A_d=v\sqrt2|d_+|$，所以

$$
5(a^2+b^2)=|d|^2=(A_d/v)^2-d^2/v\le 5.
$$

条件 $d^2=2$ 从这几个整向量中只留下 $\pm f$，正面积选出 $f$。对任意整类单独施加面积条件时还需要平方非负假设。譬如 $p^2=-2$，且 $p\cdot\omega/A_f=1/(2+\sqrt5)$。

每条带类 $f$ 的线丛均丰沛，由 Kodaira 消没及 Riemann–Roch 有恰一条截面线。主极化把 $A$ 同构到 $\mathrm{Pic}^0(A)$，故这些有效除子是同一 theta 除子的全体平移。每个非零不可约有效分量的自交至少为二，分量间交数非负，而 theta 总自交为二，故 theta 不可约且约化。平移稳定子是平凡的，因为稳定除子的平移落在主极化同态的核内。以上结论涵盖可约或带重数的潜在小面积除子。[主极化及平移同态][milne]

## 3. 唯一对称不变线丛与轨道取值

主极化 $f$ 的对称代表构成 $\mathrm{Pic}^0(A)[2]$ 的挠空间。具体地，对一个代表 $L_0$，用 $\mathrm{Pic}^0(A)$ 中的平方根消去 $[-1]^*L_0$ 与 $L_0$ 的差，剩余选择恰为二扭。$R$ 在挠空间上仿射作用。$\det(R^k-1)=5$ 对 $k=1,2,3,4$ 成立，故在 $A[2]$ 上各 $R^k$ 只固定零，在对偶二扭上也如此。于是仿射不动点方程的线性部分 $1-R^*$ 可逆，有唯一解 $L$。$R^*L\simeq L$ 给出线性化，把一次提升的五次方标量取五次根即可将其归一为恒等。还可以规定 $R$ 在原点纤维上恒等，从而固定这个初始线性化。记 $\Theta$ 为 $L$ 的唯一有效除子，则 $R\Theta=\Theta$。[对称线丛与极化][milne]

令 $V=H^0(A,L^2)$。由 $K_A\simeq\mathcal O_A$、Kodaira 消没和 Riemann–Roch，有 $\dim V=(2f)^2/2=4$。$L^2$ 的 theta 群给出 $A[2]$ 的中心扩张。每个二扭点 $u$ 的平移提升给出 $T_u\in\operatorname{End}(V)$，确定到标量。交换子配对对主极化的平方是完美的。按共轭作用，各 $T_u$ 分别落在不同的特征字符中，因为 $T_w T_u T_w^{-1}=e(w,u)T_u$。从而这十六条线张成 $\operatorname{End}(V)$，其中 $T_0$ 是恒等算子。设 $U$ 是 $R$ 在线性化后的 $V$ 上的作用。它在共轭下将 $T_u$ 的线送到 $T_{Ru}$ 的线。每个 $1\le k\le4$ 的共轭作用只有恒等算子的一条基线不被置换，且其特征值为一，所以

$$
\operatorname{tr}(\operatorname{Ad}U^k)=|\operatorname{tr}(U^k)|^2=1.
$$

用字符正交，若 $m_j$ 为 $U$ 的五种字符重数，则 $\sum m_j^2=(16+4)/5=4$，而 $\sum m_j=4$。四个特征字符各出现一次。[Mumford，*On the equations defining abelian varieties I*，theta 群及交换子配对](https://doi.org/10.1007/BF01404513)

取 $\zeta=e^{2\pi i/5}$，令 $J\subset\mathbb Z/5$ 是出现的四个字符指数，$s_m$ 为相应特征截面。假定 $x$ 有自由轨道且避开这四条截面的零除子。用提升的 $R^j$ 从 $x$ 搬运纤维坐标至 $R^j x$，在这些坐标里取值矩阵为 $(\zeta^{-jm}s_m(x))_{j,m}$。这里对截面的群作用带逆底映射。全五阶 Fourier 矩阵的逆为其共轭转置除以五，每个逆元都非零。由伴随矩阵公式，任意四行、四列的子式均非零。故任去掉一个轨道点，剩下四点的取值映射都是同构，得到 $L^2\otimes K_A$ 的 Cayley–Bacharach 条件。切换到等变的典范线丛 $K_A$ 只给截面及取值加共同字符，数值秩相同。[五点 Serre 判据][serre]

若一个 theta 平移包含整个自由轨道 $Z$，它必经过第一、第二个不同的点 $x,Rx$。这种平移参数落在 $(x-\Theta)\cap(Rx-\Theta)$。两条曲线因平移稳定子平凡而相异，且均不可约、交数为二，故至多有两个参数。包含 $Z$ 的参数集合由 $R$ 置换，而长度为五的循环不能在这个集合上出现。所有候选均固定于 $R$。因为 $R\Theta=\Theta$，全部 $R$-不变的 theta 平移由 $\ker(R-1)$ 参数化，而该群的阶是周期格指数 $|\det(R-1)|=5$。因此，为斜率稳定性，只需让 $x$ 避开这五条平移。对自由轨道，落在其中任何一条就会使整个轨道落在同一条。

## 4. 原周期圆与实际零点密度

闭实子群 $C=\{t v_1\bmod\mathbb Z^4:t\in\mathbb R/\mathbb Z\}$ 的 Zariski 闭包是代数子群，因为加法与取逆是代数映射。它无限，故单位分支维数为正。由单纯性，该分支就是 $A$，所以 $C$ 在 $A$ 中 Zariski 稠密。任一真除子与 $C$ 只有有限个交点。事实上，沿实参数在局部拉回全纯定义函数，得到实解析函数。若零点在紧圆上聚积，局部恒为零。由解析延拓，整圆将落入该除子，与稠密性矛盾。自由轨道条件在圆上的唯一失败点是 $t=0\bmod 1$，由 $R v_1-v_1=e_2-e_1$ 得出。定义有限例外集 $B_C$，收录该点、四个特征截面 零除子和五个不变 theta 平移在圆上的交点。

固定原壳第一相位，以周为单位取

$$
t_n=\alpha\gamma_n\pmod 1,\qquad
\alpha=\frac{\theta_{724}-\theta_{244}}{2\pi},\qquad
\theta_d=\arccos(1-d/1734).
$$

因为 $\theta_{724}>\theta_{244}$，$\alpha$ 非零。Hlawka 的已发表单相位结论适用于任一固定非零实 $\alpha$，对全部正非平凡零点的纵坐标按重数计，$\{\alpha\gamma_n\}$ 无条件等分布。对每个非零整数 $m$，取 $\lambda=2\pi|m\alpha|>0$。Landau 公式给 $\sum_{0<\gamma\le T}(e^\lambda)^{\rho-1/2}=O_\lambda(T)$。利用同高零点实部的对称性及偏移尾界，换成纵坐标纯相位时误差为 $O_\lambda(T/\log T)$。负频率由共轭得到。除以 $N(T)\sim T\log T/(2\pi)$ 即得平均趋零，按编号截断时同高重数末段为 $O(\log T)$。有限集 $B_C$ 的 Haar 测度及边界测度均为零，故 $\{n:t_n\notin B_C\}$ 的自然密度为一。$G_0,I,f,L$ 和初始线性化全程固定，第 5 节的线性化调整也只作一次。各零点分别指定轨道及底层全纯扩张。这是按重数计的渐近比例，复算未定位首个合格编号或例外相位的数值。[原相位及公开证明](ch39-actual-zero-native-gauge-threshold-resonance-density.md#haar-面积就是实际编号密度) · [Ford–Zaharescu，§1 的 Hlawka 结论、式（1.1）与引理 2](https://doi.org/10.1515/crll.2005.2005.579.145)

## 5. 等变扩张、平凡行列式与实斜率稳定性

取任一 $t\notin B_C$。对 $0\to I_Z\to\mathcal O_A\to\mathcal O_Z\to0$ 应用 $\operatorname{Ext}^\bullet(-,L^{-2})$。由 $H^1(L^{-2})=0$ 和 Serre 对偶，扩张空间 $\operatorname{Ext}^1(I_Z,L^{-2})$ 是 $H^0(L^2\otimes K_A)\to H^0(Z,L^2\otimes K_A|_Z)$ 的对偶核。它是一维，五个局部残量都非零，因为任何四点取值均独立。局部正则环中，点的极大理想由两个局部参数生成，其 Koszul 列给出了自由中间项的扩张生成元。局部残量非零即是该生成元的单位倍。张量 $L$ 后得到局部自由列

$$
0\longrightarrow L^{-1}\longrightarrow E\longrightarrow L I_Z\longrightarrow0,
\qquad c_1(E)=0,\quad\int_A c_2(E)=5-f^2=3.
$$

这里用 $\operatorname{ch}(I_Z)=1-[Z]$。所有非零扩张类相差一个标量，可用改变端点标量同构得到同一底层向量丛。[Serre 取值与局部自由判据][serre] · [同一度量的一般五点版][generic]

保留典范线丛上的自然线性化。若 $L^2$ 的四个字符缺指数 $m_0$，而 $K_A$ 的字符为 $\zeta^\kappa$，则上述 Ext 线的字符为 $\zeta^{-m_0-\kappa}$。这是因为自由轨道上的取值空间是正则表示，余核为缺失字符，Ext 是其对偶。把 $L$ 的线性化乘以 $\zeta^r$ 使 $2r+m_0+\kappa\equiv0\pmod5$，唯一可解。这个调整在所有好相位上相同，因为 $m_0$ 来自固定的 $H^0(L^2)$。此时非零扩张类等变不变，每个群元提升到扩张列。端点固定时，提升的歧义由 $\operatorname{Hom}(LI_Z,L^{-1})=0$ 排除，后式由截面延过余维二化为 $H^0(L^{-2})=0$。因此提升满足群律。两端线性化在点外相消，给出等变的行列式平凡化。平凡化及其逆全纯延过五点。

依照上面的直接纤维作用约定，还可读出 $\kappa=1$。在 $R$ 的两张实旋转平面上，以 $J_k=(R-\cos(2\pi k/5))/\sin(2\pi k/5)$ 为正旋转复结构，$k=1,2$。不变形式 $f$ 在两平面上没有交叉项。$f(v_1,R^jv_1)$ 依次为 $(0,0,1,-1,0)$，其第 $k$ 个正弦系数为 $(4/5)\sin(4\pi k/5)$。这个系数等于该平面上 $f$ 相对于 $G_0(J_k\,\cdot,\cdot)$ 的倍率乘以 $v_1$ 投影范数的平方。因此两个倍率分别为正、负。$I$ 与 $R$ 交换且使 $f$ 正定，所以在两平面上依次等于 $J_1,-J_2$。$R$ 的复切特征值为 $\zeta,\zeta^{-2}$，其行列式的逆即 $K_A$ 的纤维字符 $\zeta$。

若秩一子层可能破坏斜率稳定性，可取饱和使斜率不降。饱和子层 $M$ 为线丛，因为其双对偶嵌入 $E$，且 $E/M$ 无挠。若 $M\to L I_Z$ 的合成映射为零，则 $M$ 映入 $L^{-1}$，故 $M\cdot\omega\le -A_f<0$。若合成非零，取 $L M^{-1}$ 的对应截面，得到包含 $Z$ 的有效除子 $D$，满足 $0<D\cdot\omega=A_f-M\cdot\omega$。在 $M\cdot\omega\ge0$ 时，第 2 节迫使 $D$ 为 theta 平移，而第 3 节已在给定轨道排除。故 $E$ 对实际 $\omega$ 稳定。

## 6. 连续手征三重数与模型范围

由 Uhlenbeck–Yau 定理，$E$ 有光滑 Hermitian–Einstein 联络。固定全纯行列式平凡化的常模长并归一后，联络有平行行列式平凡化。$R$ 保持 $\omega$ 和该平凡化，固定行列式的 Hermitian–Einstein 度量由稳定性唯一，故联络 $C_5$ 等变。零斜率排除平行真子丛，曲率是反向取向下的本原 $(1,1)$ 形式，故在原物理取向上自对偶，$\int_{\rm phys}\operatorname{ch}_2(E)=3$。自对偶性逐点消去标准迹 Yang–Mills 应力，由 Bianchi 恒等式得到经典 Yang–Mills 方程。[Uhlenbeck–Yau 主定理](https://doi.org/10.1002/cpa.3160390714) · [原物理取向及应力约定][earlier]

原度量平坦，自对偶曲率在负手征旋量上的 Clifford 项消失。任意自旋结构和任意平坦酉线扭转都只给自旋或味和乐乘标量字符。Weitzenböck 公式使负手征核等于平行截面，而这样的非零截面将给出味和乐保持的线，违背不可约性。正手征维数由平坦环面指标定理补足为三。对偶也自对偶、不可约并有相同顶次陈特征，因此两种味表示均有 $(3,0)$。原七权若取平凡标准模型联络，或各自只作平坦标量扭转，按逐色、逐弱权得到三个同手征模。$SU(2)$ 味丛上的循环提升适用于所有构造出的 $E$。若要求循环也作用于某一个指定自旋结构的 Dirac 算子，还须该结构在 $R$ 下不变。由于 $\det(R-1)$ 为奇数，在这十六种结构中只有周期结构不变，其平坦旋量提升可选为五阶。若另有平坦酉扭转，其字符也须在循环下不变才能保留这一对称。[连续手征消失和七权][earlier] · [Atiyah–Singer 指标定理](https://doi.org/10.2307/1970715)

单个自由轨道、循环读向、五角星极化、选用第一只壳钟及其 $v_1$ 嵌入、$SU(2)$ 味表示都是本构造的指定输入。三重数由一轨五点减去主极化自交二得到。原四问保持开放。第二问仍需要同一主联络下的代数动力学选择及相互作用格点外尔测度。第一、三、四问各自仍需规范与希格斯阈值、汤川与重子选择律、洛伦兹引力与暗能量的第一性原理推导。[原书 §33.9 四问](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [《Omega 统一》第十五章第二问](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q2-interacting-chiral-lattice)

## 7. 有限复算

在本目录运行标准库脚本。它校验源文件的 SHA-256，并复用一般五点证书的外代数运算。它用整算术和有理数核对 $G_0,R,S$、不变格、范数和 Pfaffian、面积整数候选、全环面固定点数与二扭固定点数，以及全部 25 个四阶 Fourier 子式。它还核对典范线丛字符的符号输入、消去 Ext 字符的同余式和陈数。除子的存在与规避、等分布和手征消失由前述解析论证给出。[复算脚本](ch39-cyclic-five-step-orbit-serre-index.py)

```sh
python3 -B ch39-cyclic-five-step-orbit-serre-index.py
```

Python 3.12.13 实际复算退出 0，标准错误为空。标准输出共 387 字节，含末尾换行的 SHA-256 为 `94f6e383187656666606b9355cf284d479f201393ce9a09545c7d8e693dc6239`。

[source]: https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md
[source-replay]: https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py
[earlier]: https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-native-nonabelian-instanton-three-modes.md
[generic]: ch39-metric-serre-three-charge-self-dual-bundle.md
[milne]: https://www.jmilne.org/math/CourseNotes/AV.pdf
[serre]: https://doi.org/10.1017/CBO9780511711985 "Huybrechts–Lehn, The Geometry of Moduli Spaces of Sheaves, 2nd ed., Theorem 5.1.1"
