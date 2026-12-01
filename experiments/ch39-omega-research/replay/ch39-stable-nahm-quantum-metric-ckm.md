# 荷三自对偶块的 Nahm 量子度量与最小 CKM 界

在原五步四环面的不可约荷三自对偶块上，最小单平面波汤川模型给出一对相反平坦位移的左手重叠平方。令 $s=h/G$，其中 $h$ 是 Dirac 算子的位移范数，$G>0$ 是中心点的非零 Dirac 谱隙下界。对实数 $|s|\leq 1/4$，交换子的五阶项是 $-2s^5[B,D]$，其范数至多 $(128/9)|s|^5$，扣掉五阶项后的余项至多 $(896/9)|s|^7$。量子度量在切向各向同性，系数是三代空间上的正定 Green 压缩。原度量与原拓扑扇区都有非标量实例。固定证书给出稳定丛存在性，未指定可用来读取该代表元的 Green 矩阵或数值谱隙。[固定共振源](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [共振复算](ch39-three-chiral-vectorlike-resonance-extension.py) · [任务给定实验树](https://github.com/the-omega-institute/trureturing-experiments/tree/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research) · [cfc31480c 的自对偶替代](ch39-rank-five-self-dual-stable-replacement.md)

## 固定几何及汤川双线性

取 $X=\mathbb R^4/\mathbb Z^4$、物理取向 $dx^{1234}$ 和协变度量 $G_0=I_4-J_4/5$。令 $A$ 为 cfc31480c 的自对偶替代中的不可约活动块。该证书的秩五方案为整个 $SU(5)$ 丛，另一个方案为秩三覆盖块 $E_3$ 配两条平坦旁观线。以下公式分别适用于这两个不可约块。两者均有 $\int_X\operatorname{ch}_2=3$ 与平行平凡的行列式。选 $T_\xi=D^+_\xi:S^+\otimes E\to S^-\otimes E$，令 $K_\xi=\ker T_\xi$，$P_\xi$ 为环境 $L^2$ 空间中的正交投影。把自旋结构并入 $\xi$。在每个平坦扭转上，平直性和自对偶性给出 $T_\xi T_\xi^\dagger=1_{S^-}\otimes L_\xi$，其中 $L_\xi=\nabla_\xi^*\nabla_\xi$。任一平行截面会给不可约块一条平行线，故 $L_\xi$ 可逆且 $\ker T_\xi^\dagger=0$。指标给出 $\dim_\mathbb C K_\xi=3$。平坦旁观线只在另行验证其无零模的角色范围内可纳入轻谱，且味单态顶角保持这项正交分解。[秩五证书第 3、4 节](ch39-rank-five-self-dual-stable-replacement.md) · [秩三原构造第 3、4 节](ch39-native-nonabelian-instanton-three-modes.md)

汤川顶角采用内部正手征自旋子的平行交替配对，乘味基本与对偶的求值配对。两份反线性识别的张量积把味对偶的右侧全左手波函数整体反线性地送到味基本波函数，并反转平坦角色。内部自旋配对于是可写为 $L^2$ Hermitian 重叠。左手两分量共用 $Q$ 的零模空间，动能取其 $L^2$ 归一，通常的弱带电流在该空间上按恒等配对。顶角的局域味系数为空间常数，希格斯和共轭希格斯各只带一个互为共轭的平面波剖面，绝对值恒定。两部门允许不同的常数耦合 $g_\pm$。

具体取 $q=6Y$。$Q,u^c,d^c$ 的 $q$ 为 $1,-4,2$，右波函数经上述识别变为 $4,-2$。若两模相应乘 $U_n(x)=e^{2\pi in\cdot x}$ 和 $U_{-n}$，约定 $\nabla_\xi=\nabla_A+2\pi i\xi$，则 $T_\eta U_n=U_nT_{\eta+n}$。在同一周期平坦规范里，右空间经乘法后的角色相对于左中心是 $\pm\Delta$，其中 $\Delta=3\chi-n$，$\chi$ 是外供的超荷角色提升。这个写法同时移动波数与角色的整数代表时给出同一物理位移。若使用短线方向 $\chi\parallel dx^3-dx^4$，则 $\|dx^3-dx^4\|_{G_0^{-1}}^2=2$。原分裂线读出的超荷角在自对偶替代中仍是外供。取 $h=2\pi\|\Delta\|_{G_0^{-1}}$，把从中心沿 $\Delta$ 的一条仿射直线重参数化为 $s=h/G$，波函数相位乘法已经吸收到 $K_{\pm s}$ 中。映射 $Y_\pm=g_\pm P_0|_{K_{\pm s}}$，于是
$$
H_\pm=Y_\pm Y_\pm^\dagger=|g_\pm|^2 C_\pm,\qquad
C_\pm=P_0P_{\pm s}P_0\big|_{K_0}.
$$
若用希格斯真空值换算质量平方，可把对应的常数也并入 $g_\pm$。$\Delta=0$ 时两重叠平方都为 $I$。下面的闭窗 $|s|\le1/4$ 等价于 $\|\Delta\|_{G_0^{-1}}\le G/(8\pi)$。重叠等式依赖上述双线性、共同弱流和单一纯相位剖面。[原短线超荷拉回](ch39-hypercharge-from-native-short-flavor-line.md) · [旧实验的左右手空间与单字符约定](ch39-native-three-mode-magnetic-translation-yukawa.md#4-单个希格斯字符的汤川质量平方)

## Riesz 圆及五阶系数的统一余项

写 $P=P_0$，$Q_\perp=1-P$ 作用于正手征空间。全 Dirac 算子 $\mathcal D_0=\begin{psmallmatrix}0&T_0^\dagger\\ T_0&0\end{psmallmatrix}$ 自伴且有紧预解式。取 $0<G\le\operatorname{dist}(0,\operatorname{spec}(\mathcal D_0)\setminus\{0\})$。沿这一条固定方向有 $T_z=T_0+zG\Gamma$，$\Gamma$ 是单位余切方向的酉 Weyl Clifford 矩阵，$\mathcal D_z=\mathcal D_0+zG\begin{psmallmatrix}0&\Gamma^\dagger\\ \Gamma&0\end{psmallmatrix}$。复参数上下两项都用 $z$。取逆时针圆 $|\lambda|=G/2$，$\|(\lambda-\mathcal D_0)^{-1}\|\le 2/G$。对 $|z|<1/2$，Neumann 展开和积分
$$
\mathcal P(z)=\frac1{2\pi i}\oint_{|\lambda|=G/2}(\lambda-\mathcal D_z)^{-1}\,d\lambda
$$
给出算子范数全纯的投影，其 $z^n$ 系数范数至多 $2^n$。在实轴上，圆内投影的秩保持三，且全扭转核仍是这三支正手征零模；故它延拓了 $P(z)$。大规范变换在重叠的角色图中给酉共轭。对任一固定光滑不可约联络，局部有界扰动、恒定核维数和紧致对偶环面给出严格正的全扭转谱隙下界，因而可以在全部中心点、方向和自旋结构上统一选 $G$。证明也接受每个中心各自的 $G$。数字常数对允许的算子与方向一致，$G$ 的绝对数值依赖所选联络。[Kato，有界扰动与孤立谱投影](https://doi.org/10.1007/978-3-642-66282-9) · [全扭转核的固定源证明](ch39-rank-five-self-dual-stable-replacement.md#3-全扭转手征核和-nahm-的荷一界限)

用手征结构收紧系数界。令 $R=T_0^\dagger(T_0T_0^\dagger)^{-1}$，值域在 $Q_\perp$，$\|R\|\le 1/G$。写 $X=RG\Gamma|_{K_0}$、$Z=RG\Gamma|_{Q_\perp}$，二者范数至多一。将 $T_z(v+w)=0$ 左乘 $R$，即得 $w=L(z)v$，其中
$$
L(z)=-z(I+zZ)^{-1}X,\qquad
L^\sharp(z)=-zX^\dagger(I+zZ^\dagger)^{-1}.
$$
在实轴，图空间投影的左上块是 $(I+L^\dagger L)^{-1}$。在 $|z|<1/2$ 以 $L^\sharp(z)$ 延拓，经恒等定理与 Riesz 压缩相同。令 $C(z)=I+\sum_{n\ge2}A_nz^n$。系数范数逐项受标量正系数控制。$L$ 和 $L^\sharp$ 各由 $u/(1-u)$ 控制，逆式的非恒定部分由
$$
\sum_{j\ge 1}\left(\frac{u^2}{(1-u)^2}\right)^j=\frac{u^2}{1-2u}
$$
控制。因此 $\|A_n\|\le 2^{n-2}$，$\|B\|\le 1$，$\|D\|\le 2$，其中
$$
B=A_2=-X^\dagger X=-P(P')^2P,\qquad
D=A_3=X^\dagger(Z+Z^\dagger)X.
$$
导数按 $s$ 取。所有级数在 $|s|<1/2$ 绝对收敛。

令 $E_s=(C_++C_-)/2-I$，$O_s=(C_+-C_-)/2$。交换子恰为 $-2[E_s,O_s]$。偶部从 $s^2B$ 起，奇部从 $s^3D$ 起。以 $u=|s|$ 记
$$
\begin{aligned}
\|[C_+,C_-]\| &\le F(u):=\frac{8u^5}{(1-4u^2)^2},\\
\|[C_+,C_-]+2s^5[B,D]\|
 &\le R_7(u):=8u^5\left(\frac1{(1-4u^2)^2}-1\right)
 =\frac{64u^7(1-2u^2)}{(1-4u^2)^2}.
\end{aligned}
$$
第一行来自 $\|E_s\|\le u^2/(1-4u^2)$、$\|O_s\|\le2u^3/(1-4u^2)$ 和 $\|[E_s,O_s]\|\le2\|E_s\|\|O_s\|$。第二行删除双级数中唯一的 $(2,3)$ 配对。系数均非负的几何级数给出 $|s|\le1/4$ 上的常数 $128/9$ 与 $896/9$。交换子奇性来自交换 $\pm s$ 的两个算子。第五阶是第一个允许出现的项，某一固定联络上它是否消失可由 $[B,D]$ 判定。

## Nahm 曲率、Green 压缩与标量检验

令 $\mathsf M=-B$。对扭转方向 $v$ 记 $\Gamma_v=\partial_vT_\xi$。对平行的 $S^\pm$ 自旋因子，$R^\dagger R=(T_\xi T_\xi^\dagger)^{-1}=1_{S^-}\otimes L_\xi^{-1}$。微分 $T_\xi P_\xi=0$ 得 $(1-P_\xi)\partial_vP_\xi|_{K_\xi}=-R\Gamma_v|_{K_\xi}$。于是对任意实余切方向 $v,w$，对称的端同态值量子度量满足
$$
\begin{aligned}
\mathcal Q_\xi(v,w)
 &=\frac12P_\xi\big(\Gamma_v^\dagger R^\dagger R\Gamma_w+
                      \Gamma_w^\dagger R^\dagger R\Gamma_v\big)P_\xi\\
 &=(2\pi)^2\langle v,w\rangle_{G_0^{-1}}\,M_\xi,\qquad
 M_\xi=P_\xi(1_{S^+}\otimes L_\xi^{-1})P_\xi\big|_{K_\xi}.
\end{aligned}
$$
对于归一化位移 $s$，$\mathsf M=G^2M_{\xi_0}$。$M_\xi$ 正定，由于 $L_\xi^{-1}$ 严格正且三模有限维。各向同性来自 Clifford 对称乘积，因而取迹所得标量度量也各向同性。Nahm 连接 $\widehat\nabla=P_\xi d$ 的曲率为相同 $\Gamma_v^\dagger R^\dagger R\Gamma_w$ 表达式取反对称差。经典环面 Nahm 变换在此交换秩与荷，秩五与秩三输入分别给 $(3,5)$ 与 $(3,3)$。曲率条件约束反对称的自旋乘积，$M_\xi$ 则读出投影后的另一项独立算符。原联络的不可约性作用在原束平行端同态上，Schur 引理也适用于对偶束的平行端同态，$M_\xi$ 的定义尚未给出该平行性。[Braam–van Baal 的周期 Nahm 变换](https://doi.org/10.1007/BF01257416) · [van Baal 的 Green 与曲率公式](https://arxiv.org/pdf/hep-th/9512223v2)

沿仿射直线固定 $G$，还可把五阶系数写成协变形式。令 $\mathsf M(s)=P_s(P_s')^2P_s$ 随中心移动，$B=-\mathsf M(0)$。由 $P_s^2=P_s$ 得 $PP'P=0$ 与 $PP''P=-2P(P')^2P$。对后一式求导并以 $P$ 双边压缩，来自两外侧导数的 $P(P')^3P$ 为零，得到 $PP'''P=-3P(P''P'+P'P'')P$。故 $D=-\widehat\nabla_s\mathsf M(0)/2$，五阶系数为 $-[\mathsf M,\widehat\nabla_s\mathsf M]_{s=0}$。即使 $\mathsf M$ 有三个不同本征值，五阶系数仍取决于它的本征线沿该方向怎样移动。

秩三覆盖构造提供一个实际的对称检验。写 $p:X\to Y$、$E_3=p^*V_Y\otimes M^{-1}$ 与 $c_1(M)=dx^{12}$。$M^3=p^*\det V_Y$ 的联络给 $M$ 常曲率。生成盖变换 $t=E_1/3$ 把 $M$ 送到相差平坦角色 $\pm dx^2/3$ 的线，符号随拉回约定。于是盖变换在 Nahm 基底上移动角色。它给不同点的 $M_\xi$ 以酉协变，并没有给同一纤维三条共同字符。且 $E_3$ 无这样的非平凡平坦三扭自同构。若存在，拉回到消掉角色的三重覆盖即给平行酉端同态。盖生成元以本原三次根乘其本征值，必须出现循环相换的三条平行本征线。这些线的自对偶曲率都须为零，因为有限指标换格只把 $\det G_0=1/5$ 乘有理平方，任何整自对偶二形式仍为零。这与拉回荷非零矛盾。这个检验没有用到原分裂通量的磁平移生成元。[秩三覆盖与非平方行列式](ch39-rank-five-self-dual-stable-replacement.md#4-原度量上的秩三块与两条平坦线)

**原度量和同秩电荷扇区中的非标量实例。** 对 $r=3$ 或 $5$，先在同一个反向 Kähler 环面上用 Mukai 向量 $(r,0,-2)$ 取得稳定局部自由丛。它本原、平方 $4r>0$，不属于第三分量 $-1$ 的例外。用固定源的实际极化室与行列式去扭论证，得到物理荷二的不可约自对偶 $SU(r)$ 联络 $A_0$。其自对偶方程的障碍空间在反向取向为 $\ker d^+_{A_0}d^{+*}_{A_0}$ 作用于伴随值自对偶二形式。平直和 ASD 使该算子成为协变 Laplace 算子的正倍数。平行无迹伴随截面由不可约性排除，故 $A_0$ 正则。把一枚标准荷一 $SU(2)$ 瞬子嵌入 $SU(r)$，在任一点 $x_*$ 用正则瞬子拼接定理加入小泡，得到同一原度量上的荷三 $A_\rho$，在 $X\setminus\{x_*\}$ 上经规范以 $C^\infty_{\rm loc}$ 收敛到 $A_0$。球面泡的障碍空间由正标量曲率及 ASD 的 Weitzenböck 公式消失。原底的无迹协变 Laplace 正下界也在该族上保持，故小泡解不可约。以下紧性论证同样给出这个下界。[固定稳定丛构造及所引 Yoshioka 定理](ch39-rank-five-self-dual-stable-replacement.md#2-光滑不可约-su5-的存在) · [Donaldson–Kronheimer，瞬子拼接定理](https://global.oup.com/academic/product/the-geometry-of-four-manifolds-9780198502692)

固定任意一个角色和自旋。对满足 $\|\phi_\rho\|_2+\|\nabla_{A_\rho}\phi_\rho\|_2\le c$ 的截面，Kato 不等式和固定度量的 $H^1\to L^4$ 给统一 $L^4$ 界。故小球 $B_\epsilon(x_*)$ 内的 $L^2$ 质量平方至多 $C\epsilon^2$。如果协变 Laplace 没有统一正下界，可取单位范数、动能趋零的截面。在泡外用局部 Rellich 紧性，配合小球估计，得到一个保留单位范数的平行极限，矛盾。同一论证适用于上段的无迹伴随 Laplace。令 $G_*>0$ 为所取得的 Dirac 非零谱隙下界，这一步只使用其存在性。

取 $A_0$ 的两枚正交归一零模 $\psi_1,\psi_2$。先在半径 $\epsilon$ 的小球外截断，再用泡外规范搬到 $A_\rho$。固定 $\epsilon$ 再令 $\rho\to0$，Dirac 残差的 $L^2$ 范数上界为 $O(\epsilon)$，因为截断导数为 $O(\epsilon^{-1})$ 且四维过渡区体积 $O(\epsilon^4)$。选趋零的对角序列。由 $\|(1-P_\rho)u\|\le\|T_\rho u\|/G_*$，投影并正交化得到两枚趋于背景零模的 $\psi_{1,\rho},\psi_{2,\rho}$。剩余正交单位零模 $\eta_\rho$ 在泡外局部有光滑子序列极限。极限 $L^2$，且 Dirac 解可跨点延拓，测试函数截断的误差由 $\|d\chi_\epsilon\|_2=O(\epsilon)$ 控制。正交性推出极限同时与两枚背景零模正交，因而为零。每个固定球外 $\eta_\rho$ 的质量趋零。

写 $\mathcal L_\rho=1_{S^+}\otimes L_\rho$。$\mathcal L_\rho^{-1}\eta_\rho$ 由统一协变 Laplace 下界和能量等式有统一 $H^1$ 的协变范数，故有统一 $L^4$ 界。把内积分成球内外，先用球内 $L^2$ 范数 $O(\epsilon)$，再令球外 $\eta_\rho$ 的质量趋零，得到
$$
\langle\eta_\rho,\mathcal L_\rho^{-1}\eta_\rho\rangle\longrightarrow 0.
$$
另一方面取固定支撑远离泡点的光滑截面 $f$，使 $\langle f,\psi_1\rangle\ne0$。则
$$
\langle\psi_{1,\rho},\mathcal L_\rho^{-1}\psi_{1,\rho}\rangle
\ \geq\
\frac{|\langle f,\psi_{1,\rho}\rangle|^2}{\langle f,\mathcal L_\rho f\rangle}
$$
有严格正的下界。两个对角读数分开，故 $M_\xi$ 非标量。对秩五，这些连接本身属于固定源的同一稳定丛扇区。对秩三，该论证覆盖同一拓扑型的不可约块，未要求三重商构造的盖协变性。固定源对它所选覆盖代表没有提供 $M_\xi$ 的本征值或 $[\mathsf M,\widehat\nabla_s\mathsf M]$ 的数值。

另一个可直接复核的 Green 矩阵在单位立方环面上。令两线的整自对偶通量为 $F_1=dx^{12}+dx^{34}$、$F_2=F_1+dx^{13}-dx^{24}$，连接曲率为 $-2\pi iF_j$。各通量的 Pfaffian 为 $1,2$，两个磁平面绝对强度分别为 $b_j=1,\sqrt2$，每条线的协变 Laplace 在正手征零模上的本征值为 $4\pi b_j$。这是两组磁振子下界 $2\pi b_j+2\pi b_j$ 与自旋项最低值 $-4\pi b_j$ 的饱和。因此三模 $M_\xi=(4\pi)^{-1}\operatorname{diag}(1,1/\sqrt2,1/\sqrt2)$。这是可约且 $c_1\ne0$ 的显式 Clifford 公式检验。固定证书第 5 节的平方行列式、三条通量各荷一的例子在各活动线上有相同磁强度，给标量 Green 压缩。[磁振子与手征核](ch39-native-three-mode-magnetic-translation-yukawa.md#2-提升平坦修饰全部自旋结构) · [平方行列式三线实例](ch39-rank-five-self-dual-stable-replacement.md#5-普通作用的稳定范围与超荷来源)

## 质量排序、CKM 界与 Jarlskog 行列式

设 $s\ne0$、$g_\pm\ne0$，并令 $M_\pm=(I-C_\pm)/s^2$。两者共享同一个二阶极限 $\mathsf M=-B$。由收敛级数，
$$
\|M_\pm-\mathsf M\|\le e(u):=\frac{2u}{1-2u},\qquad
\|M_+-M_-\|\le d(u):=\frac{4u}{1-4u^2}.
$$
若 $\mathsf M$ 谱简单，记相邻本征值最小间隔为 $\delta>0$。满足 $\delta>2e(u)$ 时，按共同的 $\mathsf M$ 次序配对，两部门质量分别简单且各自的归一化平方质量间隔至少为 $s^2(\delta-2e)$。两部门按物理质量递增排序时同时反转 $\mathsf M$ 次序。令 $V$ 为这两个正交归一左本征基的重叠，$\kappa=d(u)/(\delta-2e(u))$。对 $M_-$ 的第 $j$ 个单位本征向量 $v_j$，
$$
(M_+-\lambda_j(M_-))v_j=(M_+-M_-)v_j.
$$
在 $M_+$ 的本征基展开，所有 $i\ne j$ 项的分母由 Weyl 界下限为 $\delta-2e(u)$。故 $\sum_{i\ne j}|V_{ij}|^2\le\kappa^2$。同样交换两部门得到行界。若 $\kappa<1$，通常三角参数满足
$$
\sin\theta_{13},\quad\sin\theta_{12},\quad\sin\theta_{23}\ \leq\ \kappa .
$$
例如 $|V_{12}|^2\le\kappa^2-|V_{13}|^2$ 给 $|V_{12}|^2/(1-|V_{13}|^2)\le\kappa^2$。$\theta_{23}$ 用第三列得到。只分开了不同的 $\mathsf M$ 谱簇时，同一残差证明给出跨簇泄漏的界，簇内需要更高阶谱隙。

若 $\gamma=\delta-2e(u)>d(u)$，还可直接用五阶交换子收紧角界。设 $u_j$ 为 $M_+$ 的单位本征向量，$\mu_j=\langle u_j,M_-u_j\rangle$。由 $[M_+,M_-]u_j=(M_+-\lambda_j(M_+))M_-u_j$，可得 $\|(M_--\mu_j)u_j\|\le\|[M_+,M_-]\|/\gamma$。对 $i\ne j$，$|\lambda_i(M_-)-\mu_j|\ge\gamma-d(u)$。交换两部门也成立，所以可再取下式与原 $\kappa$ 的较小值。
$$
\frac{\min\{F(u),\, 2u^5\|[B,D]\|+R_7(u)\}}
     {u^4\gamma(\gamma-d(u))}.
$$
例如简单量子度量且 $[B,D]=0$ 时，这给出 $O(u^3)$ 的角界。

任给 $s$，设 $\Delta_\pm=\prod_{i<j}|\lambda_i(C_\pm)-\lambda_j(C_\pm)|$。对非简并质量，Jarlskog 恒等式为
$$
|\det[C_+,C_-]|=2|J|\,\Delta_+\Delta_-.
$$
它可由 $C_+$ 对角基中直接展开，行列式绝对值为 $2\Delta_+|\operatorname{Im}((C_-)_{12}(C_-)_{23}(C_-)_{31})|$，后一个虚部由 $C_-=V\operatorname{diag}(\lambda(C_-))V^\dagger$ 得 $|J|\Delta_-$。有精确重根时，交换子行列式仍为零。物理质量平方的同一行列式要乘 $|g_+g_-|^6$。令 $K=[C_+,C_-]$，$iK$ 是无迹三维 Hermitian 矩阵。绝对值最大的本征值的模为 $m=\|K\|$，另两根同号或含零且绝对值和为 $m$，故
$$
|\det K|\le \frac{\|K\|^3}{4}\le \frac{F(u)^3}{4}.
$$
这个 $O(s^{15})$ 界不需要质量开隙。若 $\mathsf M$ 有重根，$[B,D]$ 的秩至多二。取 $K_5=-2s^5[B,D]$，按列替换展开行列式给 $|\det K-\det K_5|\le3F(u)^2 R_7(u)$，从而重根情形可取 $O(s^{17})$ 界。若 $\mathsf M$ 是标量，可直接取 $R_7(u)^3/4=O(s^{21})$。在简单量子度量的条件下，$\Delta_\pm\ge |s|^6(\delta-2e)^3$，故 $|J|\le F(u)^3/[8|s|^{12}(\delta-2e)^6]$，在固定 $\delta>0$ 下为 $O(|s|^3)$。[Jarlskog 恒等式](https://doi.org/10.1103/PhysRevLett.55.1039)

精确简并允许在等质量空间任意换基，表观角度与四元积可随换基改变。近简并也能使小行列式与大角度同时出现。一个精确的压缩投影对照取
$$
A=\operatorname{diag}(1,-1,0),\quad
D_0=\begin{pmatrix}0&1&0\\1&0&0\\0&0&0\end{pmatrix},\quad
C(t)=I-\frac{t^2}{4}(I+\varepsilon A+tD_0).
$$
小 $\varepsilon,|t|$ 时这是图投影的压缩，图算子取 $t[(I+\varepsilon A+tD_0)/4]^{1/2}C(t)^{-1/2}$。令 $\varepsilon=s>0$，在 $t=\pm s$ 的谱各自简单，最小间隔为 $s^3\sqrt2/4$。活跃二平面的本征线重叠概率为 $1/2$，对应 $\pi/4$ 的混合角，行列式为零。这个例子随 $s$ 选越来越接近简并的中心度量。对固定实解析曲线，Rellich 本征分支可在两侧连续标号，允许另行研究更高阶开隙，因而这里没有断言固定曲线可在任意小的位移下保持同一个大角度。

旧磁平移实验在分裂满秩线上借助同时保持联络的三阶操作及三个单重字符，得出精确共同对角化。本次五阶界适用于不可约活动块，依据是相反平坦位移、同一中心投影和有隙解析性。即便没有共同字符，五阶和七阶界也成立，系数允许非零。原四问仍开放，特别是由同一主联络选定背景与超荷角色、给出可数值认证的 $G$ 及 $M_\xi$、将最小双线性与完整味作用律和物理质量匹配。[磁平移旧实验](ch39-native-three-mode-magnetic-translation-yukawa.md) · [原著四问](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [《Omega 统一》第八章](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch08-flavor-hierarchy-and-ckm.md)

## 实际复算

在同一实验目录使用 Python 和已有的 python-flint。脚本核对六份输入的 SHA-256，精确检查 Weyl Clifford 关系、短线方向范数、盖扭转的阶、两个有理常数以及简并夹角对照。还用三维核、三维补空间的仿射手征矩阵 $T_t=[tX,\,I+tZ]$ 检验五阶出现和 CP 行列式可非零，其中
$$
X=\operatorname{diag}(3/5,5/13,8/17),\qquad
Z=\begin{pmatrix}0&4/5&0\\0&0&12/13\\15i/17&0&0\end{pmatrix}.
$$
$XX^\dagger+ZZ^\dagger=I$，使扰动 $[X,Z]$ 的算子范数为一。它是有限仿射 Dirac 图的比较模型。脚本以六维有理实矩阵表示三个复维度，按精确分数验证 $|\det(-2[B,D])|=328790376972288/1237891499927785625$，并在 $s=1/4,1/8,1/32$ 逐一检验非零交换子、七阶余项及行列式界。光滑拼接与 Green 极限由上面的解析论证给出。[本次重放脚本](ch39-stable-nahm-quantum-metric-ckm.py)

~~~sh
python3 -B ch39-stable-nahm-quantum-metric-ckm.py
~~~

实际使用 Python 3.12.13，退出码 0，标准错误 0 字节，标准输出 663 字节，含末尾换行的 SHA-256 为 <code>332ae17e3609a9306fb17e42f3a6010ca3779364e7830b5b0629b0a5a182b215</code>。共振源和秩五替代的原脚本也各以退出码 0 重放，前者给尖阈值单质量窗 $17850,18660\,\mathrm{GeV}$ 与固有时单质量窗 $13370,13980\,\mathrm{GeV}$，后者复核 $\det G_0=1/5$、$(\sqrt5 *_{\rm phys})^2=5I_6$ 及秩三覆盖与旁观线。它们提供背景证据，这些阈值窗来自原分裂共振模型。[共振脚本](ch39-three-chiral-vectorlike-resonance-extension.py) · [稳定替代脚本](ch39-rank-five-self-dual-stable-replacement.py)
