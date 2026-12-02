# 原生荷三自对偶味联络的正曲率导数作用

取物理取向下的原生平坦四环面 \(X=\mathbb R^4/\mathbb Z^4\)、
\(G_0=I_4-\mathbf1\mathbf1^{\mathsf T}/5\)。用反 Hermitian 曲率及基本表示的迹，记
\(k=\int_X\operatorname{ch}_2(E)\)（物理取向），故荷三自对偶 \(SU(2)\) 味联络满足
\(\int_X |F_A|^2dV=24\pi^2\)。这里沿用原两档标量与实际零点复算的味联络类型。
[固定五塔与两档标量][table] · [原度量和荷的约定][heat]

## 1. 正局部作用与 Einstein 幂次

用参考度量 \(G_0\) 定义
\[
 I(A)=\int_X |F_A|^2|\nabla_A F_A|^2\,dV,\qquad
 J_\nabla(A)=\int_X|\nabla_A F_A|^2\,dV .
\]
正范数是 \(|F|^2=-\tfrac12\operatorname{tr}(F_{ab}F^{ab})\)、
\(|\nabla_A F|^2=-\tfrac12\operatorname{tr}(D_cF_{ab}D^c F^{ab})\)，其中导数含内部 Levi-Civita 联络。
在八维洛伦兹作用中取纯内部项
\(-\lambda_8\int \sqrt{|g_J|}\sqrt{g_{\rm int}}\,|F|^2|\nabla_A F|^2\)，其中
\(\lambda_8>0\) 是沿径向路径固定的作用系数。负号按四维作用的 \(-V\) 约定。该密度是规范不变的迹收缩，在原五循环的保向等距作用下不变。

沿原截断的径向路径固定 \(A\)、标记和角，取 \(g_{\rm int}=(2\pi/M)^2G_0\)、
\(f=(M_0/M)^4\) 及 \(g_E=f g_J\)。两个范数平方分别给 \((M/2\pi)^4\) 和
\((M/2\pi)^6\)，内部体积给 \((2\pi/M)^4\)，外部换框给 \(f^{-2}=(M/M_0)^8\)。于是
\[
 V_{14}(M,A)=h_{14}(A)M^{14},\qquad
 h_{14}(A)=\alpha_{14}I(A),\quad
 \alpha_{14}=\lambda_8(2\pi)^{-6}M_0^{-8}>0.
\]
单独的梯度平方项同样给 \(h_{10}(A)M^{10}\)，其中
\(h_{10}(A)=\lambda_\nabla(2\pi)^{-2}M_0^{-8}J_\nabla(A)>0\) 若 \(\lambda_\nabla>0\)。
下文允许省略这个可选项，即 \(h_{10}=0\)。
[原 Einstein 换框与呼吸动能][three]

任一只用内部 \(F\)、协变导数、度量和取向的完全收缩多项式单项式，若有 \(q\) 个曲率因子和 \(r\) 次协变导数，其正交架权为 \(2q+r\)。度量与四维取向张量的秩均为偶数，完全收缩要求 \(2q+r\) 为偶数。Einstein 势的幂为 \(4+2q+r\)。所以 14 是超出 12 端点的最小可能单幂，\(F^2(\nabla_A F)^2\) 以 \((q,r)=(4,2)\) 实现它。梯度平方以 \((q,r)=(2,2)\) 给 10。此分类的前提是纯内部局部多项式和固定系数。外曲率、尺度对数、其他场与非局部紫外贡献各有自己的作用输入。

## 2. 逐联络严格正

固定源文 §3 在整坐标二形式基底上给出 \(*_{G_0}=N/\sqrt5\)，其中 \(N\) 为有理矩阵，故 \(*z=z\) 对有理向量只可能有 \(z=0\)。如果 \(F_A\) 平行，平行标架下各曲率分量由 \([D_i,D_j]F_{kl}=0\) 互相交换。共同特征子丛由平行输运保持，每块的曲率为 \(if\,1_m\)，其中 \(f\) 是常系数实自对偶二形式。行列式给 \(mf/(2\pi)\) 为整类，故 \(f=0\)。这与荷三的固定能量矛盾，因而 \(\nabla_A F_A\not\equiv0\)。同一论证适用于固定有限秩的酉味丛和相同迹归一化。
[固定提交的六阶热系数稿 §3][heat]

令 \(w=|F_A|^2\)。度量相容性和 Cauchy–Schwarz 给
\[
 |dw|^2=4|\langle F_A,\nabla_A F_A\rangle|^2
 \le 4 |F_A|^2|\nabla_A F_A|^2.
\]
如果 \(I(A)=0\)，右侧的光滑非负密度处处为零。于是 \(w\) 在连通的 \(X\) 上恒定，由荷三能量得 \(w=24\pi^2/\operatorname{vol}(X)>0\)。原密度处处为零随即推出 \(\nabla_A F_A=0\)，矛盾。因此每个允许的 \(A\) 都有 \(I(A)>0\) 和 \(J_\nabla(A)>0\)。

## 3. 固定丛上的统一下界、达到性与等变闭性

固定一个光滑荷三 \(SU(2)\) 丛 \(E\)。记 \(E_3=24\pi^2\)、
\(V_X=1/\sqrt5\)、\(\overline w=E_3/V_X\)。在 \(I(A)\le L\) 的子水平集上，
Poincaré 和四维 \(H^1\hookrightarrow L^4\) Sobolev 不等式给
\[
 \|dw\|_2^2\le4L,\qquad
 \|w-\overline w\|_2^2\le4C_P L,\qquad
 \|w\|_4\le C_S\left(4(1+C_P)L+\frac{E_3^2}{V_X}\right)^{1/2}.
\]
因此每个可测集 \(B\subset X\) 都有
\[
 \int_B |F_A|^2dV\le
 C_S\left(4(1+C_P)L+\frac{E_3^2}{V_X}\right)^{1/2}
 \operatorname{vol}(B)^{3/4}.
\]
缩小球半径使局部能量一致低于 Uhlenbeck 小能量阈值。自对偶蕴含 Yang–Mills，故四维自对偶模空间紧性给子序列在规范下全域光滑收敛。能量测度无原子，没有荷损失或跨泡点换丛，极限可取在固定光滑丛 \(E\)。\(I\) 对这种收敛连续。应用于趋向下确界的序列，得到全体光滑自对偶联络上的下界
\[
 0<\delta_E=\min_{A\ {\rm SD\ on}\ E} I(A)
\]
（模空间非空时）。正性来自第 2 节对极限联络的结论。
[Uhlenbeck 紧性][uhlenbeck] · [可去奇点][removal] · [原度量上的同类应用][density]

若另固定 \(C_5\) 的光滑 \(SU(2)\) 等变提升 \(\tau\)，达到性可保留整个提升。设 \(A_n\) 保持 \(\tau\)，经普通规范变换 \(u_n\) 后 \(A'_n\to A_\infty\) 光滑。对每个群元素 \(g\)，令 \(\tau_n(g)=u_n\tau(g)u_n^{-1}\)，它在 \(g\) 覆盖下保持 \(A'_n\)。在局部酉标架中其矩阵 \(T_{n,g}(x)\) 满足
\[
 dT_{n,g}=T_{n,g} A'_n-(g^*A'_n)T_{n,g}.
\]
矩阵零阶范数由酉性固定，右侧的联络系数全阶有界。逐次微分给 \(T_{n,g}\) 的全阶局部界。由紧性、有限覆盖和有限群取同一子列，所有 \(T_{n,g}\) 光滑收敛。群律与保联络关系传到极限，给 \(A_\infty\) 上的提升 \(\tau_\infty\)。

提升的共轭类型也闭合。对充分大的 \(n\)，在关联秩二丛上令
\[
 S_n=\frac1{|C_5|}\sum_g \tau_\infty(g)\tau_n(g)^{-1}.
\]
每项覆盖恒等，\(S_n\) 逼近恒等而处处可逆。群律给 \(S_n\tau_n(g)=\tau_\infty(g)S_n\)，其中等式两侧是覆盖 \(g\) 的映射。两个提升均保持 \(SU(2)\) 基本表示的 Hermitian 和四元数结构。线性平均仍四元数线性，其酉极分解 \(v_n=S_n(S_n^*S_n)^{-1/2}\) 是 \(SU(2)\) 规范变换，仍交织两提升。于是 \(v_n u_n\) 把 \(\tau\) 共轭到 \(\tau_\infty\)。固定一个这样的共轭作回拉，便在原提升下得到保持 \(\tau\) 的光滑极限。这里平均的是关联向量丛的交织映射。
因此每个非空固定提升扇区都有达到的最小值
\[
 \delta_{E,\tau}=\min_{A\ {\rm SD},\ \tau^*A=A}I(A)\ \ge\ \delta_E>0.
\]
全体自对偶下界已覆盖同一个 \(E\) 上的所有等变类型。原荷三见证给出非空的具体扇区。上述最小值依赖固定几何、丛与迹归一化，扇区最小值还依赖提升。这里没有求出最小值或给出其数值正下界，也未断言另外指定的 Serre 子族或稳定首钟开区间包含极小联络。
[原荷三非空等变扇区][equivariant]

## 4. 固定半径与指定能量的径向条件

在 5ed34869 的原模型内令
\[
 V=aM^4+bM^8+cM^{12}+h_{10}M^{10}+h_{14}M^{14}+U(M,A,d),
 \qquad b\ge0 .
\]
\(U\) 是原五塔与普通周期标量的固定绕行势。取 \(D=\partial_{\log M}\)、
\(P=(D-4)(D-12)\)。源文的全圆证书给
\(-PU=\kappa M^{12}{\cal B}(M,d)\)，其中 \(\kappa=M_0^{-8}\)，
\({\cal B}>0\) 若有任一严格正体质量，全部无质量时 \({\cal B}=0\)。
[三幂源文及核公式][three] · [完整壳前缀及尾界][prefix]

固定 \(M_*>0,A,d\)、其余系数和目标 \(E=V(M_*)\ge0\)。令 \(W=V-aM^4-cM^{12}\)，以下量均在 \(M_*\) 处取值。两端系数 \(a,c\) 可调时，\(V=E\)、\(DV=0\) 的唯一解为
\[
 aM_*^4=\frac{12(E-W)+DW}{8},\qquad
 cM_*^{12}=\frac{-4(E-W)-DW}{8}.
\]
在该驻点 \(D^2V=PV-48E\)。于是径向质量平方严格为正的充要不等式为
\[
 \boxed{\quad
 20 h_{14}M_*^{14}>
 48E+16 bM_*^8+12 h_{10}M_*^{10}
       +\kappa M_*^{12}{\cal B}(M_*,d).
 \quad} \tag{1}
\]
原两导数 EH 呼吸模的质量平方为 \(D^2V/(12M_{\rm Pl}^2)\)。式 (1) 使用了
\(PM^{14}=20M^{14}\) 和 \(PM^{10}=-12M^{10}\)。因此单独给梯度平方一个正系数会加深负曲率。对任一指定背景和有限尺度，\(I(A)>0\) 使式 (1) 给出有限的 \(\alpha_{14}\) 开阈值。下界 \(\delta_E\) 可用于固定丛上的统一充分条件，例如省略 \(h_{10}\)、其余系数统一有界并在指定有限尺度上比较整个短线圆时。该比较允许逐背景解出 \(a,c\)，一个共用的 \(a,c\) 仍需独立验证。

若“严格极小”包括退化驻点，式 (1) 的反向严格不等式给径向极大。等号时用
\(t=\log(M/M_*)\) 的高阶项。固定正体质量下，绕行核在 \(M_*\) 邻域实解析，理由是 \(s=m^2/M^2\) 可局部复化到 \(\Re s>0\)，绕行积分由可和的 \(6L^{-4}\) 一致支配。无质量项是精确单幂。对 \(j\ge3\)，消去端点后
\[
 D^j V =
 \frac{(12\cdot4^j-4\cdot12^j)(E-W)+(4^j-12^j)DW}{8}
 + D^j W.
\]
等号时第一个非零高阶导数为偶阶且为正，恰好给退化严格极小。奇阶或偶阶负值均不给极小。全阶为零时局部恒平。若 \(PU=0\)，曲率等号处再用 \(DPV=D^3V\) 得
\[
 D^3V=672E+96bM_*^8+48h_{10}M_*^{10}>0
\]
（\(h_{14}>0\) 蕴含前三项至少一项为正）。在这一纯幂切片里，式 (1) 也恰好判定通常意义的严格局部极小。

## 5. 两枚实际零点处的有限尺度范围

在 32a07d22 的固定两档表上，\(M_*=2\times10^{16}\,{\rm GeV}\)，
正质量档有 153 个复分量，均为 \(10^9\,{\rm GeV}\)，故各有
\(s=1/(4\cdot 10^{14})\)。全圆皆有
\[
 6.8\times10^{-19}<{\cal B}(M_*,d)<1.34\times10^{-13}.
\]
下端用原三幂证书的 \(7Ns/3888000\)。上端用 \(\Psi\le24\) 与
\(\sum_{w\ne0}q_*(w)^{-3}\le340\)。后一界来自直径 \(j\) 的 \(20j^3+10j\) 个代表、
\(q_*\ge j^2/2\) 和积分比较
\(160\sum_{j\ge1}j^{-3}+80\sum_{j\ge1}j^{-5}\le340\)。再用
\(\sqrt5>2,\ \pi>3\)，得有理上界 \(24\cdot340 Ns/(16\cdot2\cdot3^6)\)。
这两个端点界定了式 (1) 中归一化的绕行代价。物理的 \(\alpha_{14}\) 仍需作用输入。
[两档标量与两枚编号][zeros] · [原三幂下界][three] · [原完整壳证书][prefix]

这档质量还可判定式 (1) 的等号。令 \(Q=-PU\) 并沿固定 \(A,d\) 求导。
按源文 \(K=sL^{-3}\Psi(sL)\) 的记法，\((14-D)Q\) 使用同一绕行和，
但以 \(H(z)=4\Psi(z)+2z\Psi'(z)=48 f_1(z)-8z^2 f_3(z)\) 代替 \(\Psi(z)\)。
全域有 \(-16\le H(z)\le96\)，因为 \(f_1(0)=2\)，且
\((zv)^2 e^{-zv}\le1\)。又由 \(1-e^{-zv}\le zv\) 得
\(96-H(z)\le48z+8z^2\)，使用了 \(f_2(0)=f_3(0)=1\)。
取 590c3795 的最后一个完整壳 \(5q_*=420\)。此前
\(z=s\pi^2 q_* \le 840s\)。把 \(H\) 替换为 96 在此前造成的总误差至多为
\(340(48\cdot840s+8(840s)^2)\)，其余全尾用 \(96\) 乘原绝对尾界。
于是带余弦的全和 \(\sum_{w\ne0}q_*^{-3}\cos(2\pi\ell q_i d) H(s\pi^2 q_*)\)
大于 \(96\cdot0.58787083193-340(48\cdot840s+8(840s)^2)>56\)。
每个有质量分量都给 \((14-D)Q\) 正贡献，且导数交换由 \(q_*^{-3}\) 的可和支配成立。
曲率等号处
\[
 D^3V=672E+96bM_*^8+48h_{10}M_*^{10}+(14-D)Q>0.
\]
因此本节的固定能标与质量表上，式 (1) 也恰好判定通常意义的严格径向局部极小，覆盖整个短线圆。
[完整壳证书][prefix] · [有理余量复算](ch39-native-charge-three-positive-curvature-action.py)

该估计同时适用于编号 1665780304 和 2852211511 各自的稳定荷三味联络与实际短线角。这两枚由有限计数、Hardy 变号和区间跑动给出固定尺度的有限容差匹配。OMEGA MATH 引用的冻结经典 RH 声明确立全局临界线定理。这里的径向恒等式、曲率正性与紧性独立于该算术输入。正作用只取决于 \(A\) 和尺度，在固定 \(A\) 下沿独立短 Wilson 角没有额外力矩。第四问仍需要作用给定系数、味场与角的联合驻定、内度量方程与稳定性，以及真空能的绝对匹配。
[有限算术与阈值证书][zeros] · [OMEGA MATH][omega] · [冻结 RH][rh] · [第四问][q4]

## 6. 有限代数重放

在本目录或公开复算 ZIP 的解包根目录运行 Python 标准库程序。

~~~sh
python3 -B ch39-native-charge-three-positive-curvature-action.py
~~~

程序复用原生外代数与全圆壳证书，核对权、端点消元、两档场表的有限尺度上下界、纯幂曲率等号及两档表等号处的三阶正余量。光滑紧性与等变闭性的证明见第 3 节。
[重放程序](ch39-native-charge-three-positive-curvature-action.py)

[heat]: https://github.com/the-omega-institute/trureturing-experiments/blob/5ed348692fc2ccdc24c483a5b2517d0258cdc26b/experiments/ch39-omega-research/replay/ch39-selfdual-spectral-heat-sixth-coefficient.md#3-严格正性与实际起泡
[three]: https://github.com/the-omega-institute/trureturing-experiments/blob/5ed348692fc2ccdc24c483a5b2517d0258cdc26b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-eh-three-powers.md
[prefix]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[table]: https://github.com/the-omega-institute/trureturing-experiments/blob/655776a7c37061b31e8888fd7f608d39fb069e07/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-periodic-scalars.md
[zeros]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[equivariant]: https://github.com/the-omega-institute/trureturing-experiments/blob/5ed348692fc2ccdc24c483a5b2517d0258cdc26b/experiments/ch39-omega-research/replay/ch39-cyclic-fixed-fiber-charge-congruence.md
[density]: https://github.com/the-omega-institute/trureturing-experiments/blob/5ed348692fc2ccdc24c483a5b2517d0258cdc26b/experiments/ch39-omega-research/replay/ch39-su2-constant-density-independent-test.md#4-uhlenbeck-紧性与浓缩的-l1-代价
[uhlenbeck]: https://doi.org/10.1007/BF01947069
[removal]: https://doi.org/10.1007/BF01947068
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[q4]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
