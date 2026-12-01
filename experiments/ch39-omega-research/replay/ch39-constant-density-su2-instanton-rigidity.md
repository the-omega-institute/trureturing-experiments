# 平坦四环面上常密度 \(SU(2)\) 瞬子的刚性

设 \(X\) 是任意定向的平坦紧四环面，\(A\) 是光滑 \(SU(2)\) 联络，\(F_A=*F_A\)。若 \(|F_A|^2\) 是正的常数，则 \(F_A\) 协变平行，且 \(A\) 约化到 \(U(1)\)。在基本表示中，平行分裂为 \(E=L\oplus L^{-1}\)，物理取向下的荷 \(k=-\langle c_2(E),[X]\rangle\) 等于 \(c_1(L)\) 的正偶数自交。在原五步度量 \(G_0=I_4-J_4/5\) 上，自对偶空间没有非零整类，所以所有非零荷 \(SU(2)\) 瞬子的密度都不恒定。固定 \(G_0\) 和非零荷后，它们的密度距常数还有一致的定性 \(L^1\) 正下界。

## 1. 从 Bianchi 恒等式到粗拉普拉斯

平坦四环面的覆盖群含满秩平移格。由于覆盖群 \(\mathbb Z^4\) 交换，每个元素的线性部分都固定这组平移向量，因此覆盖群全由平移组成。取全局平行的正向标准正交余标架 \(e^1,\ldots,e^4\)。取曲率约定 \(F=dA+A\wedge A\)，作用在伴随丛上的换位子为 \([\nabla_i,\nabla_j]Z=[F_{ij},Z]\)。规范内积是 \(\langle U,V\rangle=-\operatorname{tr}_{\mathbb C^2}(UV)\)。令

$$
\omega_1=e^{12}+e^{34},\qquad
\omega_2=e^{13}-e^{24},\qquad
\omega_3=e^{14}+e^{23},\qquad
F=\sum_{a=1}^3 X_a\omega_a.
$$

每个 \(\omega_a\) 的范数平方为 2，故 \(|F|^2=2|X|^2\)，其中 \(|X|^2=\sum_a|X_a|^2\)。下文纤维梯度和 Hessian 都按三份伴随丛的直和内积计算。用标量算子 \(\Delta=\sum_i e_i^2\)，用粗拉普拉斯 \(\nabla^*\nabla=-\sum_i\nabla_i^2\)。

自对偶性和 \(D_AF=0\) 给出 \(D_A^*F=0\)。在分量中，\(\sum_k\nabla_k F_{ki}=0\)。对 Bianchi 方程 \(\nabla_kF_{ij}+\nabla_iF_{jk}+\nabla_jF_{ki}=0\) 施加 \(\sum_k\nabla_k\)，交换混合导数，再用散度条件，得到

$$
\begin{aligned}
(\nabla^*\nabla F)_{ij}
 &=\sum_k\bigl([F_{ki},F_{jk}]+[F_{kj},F_{ki}]\bigr)\\
 &=-2\sum_k [F_{ki},F_{kj}].
\end{aligned}
$$

依基序 \(12,13,14,23,24,34\)，曲率分量为 \((X_1,X_2,X_3,X_3,-X_2,X_1)\)。前三个独立方程为

$$
\nabla^*\nabla X_1=-4[X_2,X_3],\qquad
\nabla^*\nabla X_2=-4[X_3,X_1],\qquad
\nabla^*\nabla X_3=-4[X_1,X_2].
$$

例如 \(ij=12\) 时，\(k=3,4\) 分别贡献 \([-X_2,-X_3]\) 和 \([-X_3,X_2]\)，两项均为 \([X_2,X_3]\)。整系数脚本复算全部 \(4\times4\) 个分量的三个有向括号系数。取

$$
q(X)=-\langle X_1,[X_2,X_3]\rangle,\qquad
\operatorname{grad}_X q
=-\bigl([X_2,X_3],[X_3,X_1],[X_1,X_2]\bigr).
$$

梯度公式来自规范内积的伴随不变性。因此 \(\nabla^*\nabla X=c\operatorname{grad}_Xq\)，此基下 \(c=4\)。若用单位基 \(\omega_a/\sqrt2\)，用新的分量和同一三线性定义，则 \(c=2\sqrt2\)。[有限代数复算](ch39-constant-density-su2-instanton-rigidity.py)

## 2. 最小值原理与伴随丛

由 \(q\) 的齐次次数和标量拉普拉斯的符号，

$$
\tfrac12\Delta|X|^2
=|\nabla X|^2-\langle X,\nabla^*\nabla X\rangle
=|\nabla X|^2-3c q.
$$

常密度给 \(|\nabla X|^2=12q\)，特别是 \(q\ge0\)。\(q\) 在规范变换下不变，伴随联络保持三线性张量。故协变链式法则给出

$$
\Delta q=\sum_{i=1}^4 \operatorname{Hess}_X q(\nabla_iX,\nabla_iX)
 -c|\operatorname{grad}_X q|^2.
$$

令 \(Y=(Y_1,Y_2,Y_3)\)。Hessian 的对角值为

$$
\operatorname{Hess}_X q(Y,Y)=-2\bigl(
 \langle X_1,[Y_2,Y_3]\rangle
+\langle X_2,[Y_3,Y_1]\rangle
+\langle X_3,[Y_1,Y_2]\rangle\bigr).
$$

在 \(T_j=-i\sigma_j\) 的 Pauli 基下，\([T_1,T_2]=2T_3\) 及循环式，\(\langle T_i,T_j\rangle=2\delta_{ij}\)。于是 \(|[U,V]|\le\sqrt2|U||V|\)。令 \(M=|X|\) 为常数，用 \(\sum_{(b,c)=(1,2),(2,3),(3,1)}|Y_b||Y_c|\le |Y|^2\)，得到

$$
(\Delta-C)q\le 0,\qquad C=24\sqrt2\,M\ge0.
$$

对 \(-q\) 应用非正零阶项的强最大值原理。若 \(q\) 在任何一点取零，\(-q\) 在内部取非负最大值 \(0\)，因此 \(q\equiv0\)。连通性给出另一个分支 \(q>0\) 处处成立。[Evans，《Partial Differential Equations》，第 2 版，§6.4](https://doi.org/10.1090/gsm/019)

若 \(q>0\)，在 Pauli 坐标中 \(q=-4\det(X_1,X_2,X_3)\)，故三个全局截面给实秩三的 \(\operatorname{ad}E\) 一个处处标架。这会迫使 \(p_1(\operatorname{ad}E)=0\)。为核对系数，设基本丛的形式陈根为 \(x,-x\)，则复化伴随丛 \(\operatorname{End}_0(E)\) 的形式陈根为 \(0,2x,-2x\)。于是

$$
p_1(\operatorname{ad}E)=-c_2(\operatorname{End}_0(E))
=4x^2=-4c_2(E).
$$

这里 \(c_2(E)\) 的积分由 Chern–Weil 公式固定。反厄米曲率满足

$$
k=\int_X\operatorname{ch}_2(E)
=-\frac1{8\pi^2}\int_X\operatorname{tr}(F\wedge F)
=\frac1{8\pi^2}\int_X |F|^2\,d\operatorname{vol}>0.
$$

因此 \(q>0\) 分支与 \(p_1\) 的非零积分矛盾。余下 \(q\equiv0\)，故 \(\nabla X=0\) 和 \(\nabla_A F=0\)。至少一个 \(X_a\) 为处处非零的平行无迹反厄米端同态。其两个不同的本征值固定，给出两个平行复线丛。行列式的平行平凡化把第二条线识别为第一条的对偶，和乐因而落在 \(SU(2)\) 的一个 \(U(1)\) 中。若 \(F=0\)，平坦环面的基本群交换，酉和乐也可同时对角化。反自对偶情形可反转基空间取向，再应用同一证明。

## 3. 可实现的电荷与原五步度量

对分裂 \(L\oplus L^{-1}\)，设 \(x=c_1(L)\)，则 \(c_2(E)=-x^2\)，荷 \(k=\int_X x^2\)。线曲率为闭自对偶二形式乘纯虚数，故为调和代表。反过来，若非零整二类 \(x\) 的调和代表 \(f\) 自对偶，可取 \(c_1(L)=x\)，并选酉联络使 \(F_L=-2\pi i f\)。这是把任意初始线曲率和目标曲率之间的恰当二形式差用一形式吸收到联络中。平坦环面上的调和形式平行，所得 \(SU(2)\) 分裂曲率有常密度。给定度量与荷 \(k>0\)，常密度瞬子的存在等价于存在满足 \(\int_X x^2=k\) 的整自对偶类。

在周期一的任意正向标记中，若 \(x\) 的系数按 \(12,13,14,23,24,34\) 排列，其平方为

$$
\int_X x^2=2(x_{12}x_{34}-x_{13}x_{24}+x_{14}x_{23}).
$$

因此奇数荷在所有平坦四环面度量上都排除。正偶数荷可在特定平坦度量实现。对任意整数 \(m\ge1\)，取 \(h=\operatorname{diag}(m,m,1,1)\) 和 \(f=m\,dx^{12}+dx^{34}\)。Hodge 星满足 \(*_h dx^{12}=dx^{34}/m\)、\(*_h dx^{34}=m\,dx^{12}\)，所以 \(f\) 自对偶，荷为 \(2m\)。

原五步度量 \(G_0=I_4-J_4/5\) 的 \(G_0^{-1}=I_4+J_4\)，\(\det G_0=1/5\)。记整二形式基中的楔积配对阵为 \(B\)。由 Hodge 星定义，

$$
S=\sqrt5\,*_{G_0}=B\bigwedge\nolimits^2G_0^{-1}\in M_6(\mathbb Z),
\qquad S^2=5I_6.
$$

若非零有理向量 \(v\) 满足 \(Sv=\pm\sqrt5\,v\)，取 \(v\) 的一个非零分量即可用两个有理数的比得到 \(\pm\sqrt5\)，矛盾。原度量及其常数缩放的两种对偶子空间都没有非零整类。这里同时使用了常密度刚性和整通量障碍。[原共振的标记与度量](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [原共振复算](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py) · [对应的秩五 Hodge 计算](ch39-rank-five-self-dual-stable-replacement.md#1-原度量的复结构与整通量障碍)

提交 \(0f1564476\) 在 \(G_0\) 上用五点 Hartshorne–Serre 扩张给出不可约 \(SU(2)\) 联络。反向复定向下 \(c_2\) 的积分是 \(5-2=3\)，回到物理定向后 \(k=3\)。刚性定理说明每个这类联络的密度均有空间变化。已有另一份荷三见证用稳定丛模空间构造不可约 \(SU(2)\) 块。平坦标量张量及增添平坦旁观线都保留该块在标准迹下的密度，故同样有空间变化。四维欧氏自对偶应力仍逐点为零。[固定 Serre 证明](https://github.com/the-omega-institute/trureturing-experiments/blob/0f1564476/experiments/ch39-omega-research/replay/ch39-metric-serre-three-charge-self-dual-bundle.md) · [Serre 复算](https://github.com/the-omega-institute/trureturing-experiments/blob/0f1564476/experiments/ch39-omega-research/replay/ch39-metric-serre-three-charge-self-dual-bundle.py) · [固定实验树 \(c93ba236\) 的秩二块](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-native-nonabelian-instanton-three-modes.md#5-独立的可约-su2-块见证)

## 4. 八维普通 Einstein–Yang–Mills

取光滑闭连通内四环面 \((X,h)\)，允许 \(h\) 起初弯曲。外部为最大对称 Lorentz 四维度规 \(\bar g_4\)，总度规 \(G=e^{2a(y)}\bar g_4+h\)。假设光滑规范场只有内部曲率，自对偶性相对于 \(h\)。采用无其他场或源的普通最小耦合，\(\kappa_8>0\)、\(g_8^2>0\) 和 \(\Lambda_8\) 均为常数。作用量密度为

$$
\frac{R(G)-2\Lambda_8}{2\kappa_8}
-\frac{\langle F_{MN},F^{MN}\rangle}{2g_8^2}.
$$

八维规范方程 \(D(*_G F)=0\) 和 Bianchi 恒等式给 \(d(e^{4a})\wedge F=0\)。非零点处，任选一个非零实规范分量 \(f\)。自对偶性给 \(|\alpha\wedge f|^2=\frac12|\alpha|^2|f|^2\)，所以 \(da=0\) 于 \(F\ne0\) 的开集。单用规范方程也可推广到全环面。内部的 \(F\) 满足 \((D_AD_A^*+D_A^*D_A)F=0\)。这个局部椭圆系统有对角的标量拉普拉斯主部及光滑低阶系数，标量唯一延拓估计可对各分量求和，用以排除非平凡解在开集上消失。于是 \(F\not\equiv0\) 时 \(F\ne0\) 的点稠密，连续的 \(da\) 在全环面为零。[既有八维推导及 Aronszajn 唯一延拓出处](ch39-self-dual-torus-warp-einstein-obstruction.md#自对偶性与常翘曲)

在规范代数的正交基逐分量使用 \(f_{mp}f_n{}^p=\tfrac12|f|^2h_{mn}\)，得到 \(T_{mn}=T_{\mu m}=0\)、\(T_{\mu\nu}=-\rho G_{\mu\nu}\)，其中 \(\rho=|F|_h^2/g_8^2\)。常翘曲吸收到外度规，记其物理截面曲率为 \(K\)，内标量曲率为 \(s_h\)。内 Einstein 方程为

$$
\operatorname{Ric}(h)-\tfrac12s_h h+(\Lambda_8-6K)h=0.
$$

取迹得 \(\operatorname{Ric}(h)=\lambda h\)，\(\lambda=\Lambda_8-6K\)。外方程给 \(-3K-2\lambda+\Lambda_8=-\kappa_8\rho\)，故 \(\rho\) 恒定。也可把这两组局域方程用于 \(\{F\ne0\}\) 的任一连通分支。该分支有固定的 \(\rho>0\)，故其闭包仍在 \(\{F\ne0\}\) 内且属于该分支。分支因而既开且闭，整个耦合系统也由此推出全局常翘曲。

四维 Chern–Gauss–Bonnet 按全缩并范数给

$$
32\pi^2\chi(X)=\int_X\bigl(|\operatorname{Rm}|^2-4|\operatorname{Ric}|^2+s_h^2\bigr)\,d\operatorname{vol}_h.
$$

由于 \(h\) 是 Einstein 且 \(\chi(T^4)=0\)，右侧只余 \(\int_X|\operatorname{Rm}|^2\)，所以 \(h\) 平坦，\(\lambda=0\)。因此场方程要求

$$
K=-\kappa_8\rho/3,\qquad
\Lambda_8=-2\kappa_8\rho,\qquad
\rho=\frac{8\pi^2 k}{g_8^2\operatorname{Vol}_h(X)}.
$$

对单个 \(SU(2)\) 规范场，完整的非零解须有平行分裂。反过来，若给定平坦内度规和相容的非零整自对偶类，取相应分裂联络，外部取上述曲率的 AdS 度规。在 \(\Lambda_8\) 满足该等式时各分块均成立。故荷三 Serre 联络、任意平坦内度规上的奇数荷，以及固定 \(G_0\) 上的所有非零荷均排除。这里要求由该 \(SU(2)\) 场单独提供源的密度。多份有曲率的规范场若共同入源，Einstein 方程约束的是它们的总密度。[八维作用、分块方程及 Gauss–Bonnet](ch39-self-dual-torus-warp-einstein-obstruction.md#内度规从-einstein-到平坦)

对 \(SU(5)\) 的标准迹自对偶场，八维几何分块及 \((\Delta-C)q\le0\) 仍成立，其中 \(C\) 用该李代数的括号范数上界。若 \(q\equiv0\)，仍有 \(\nabla X=0\)。由 \([\nabla_i,\nabla_j]X_a=[F_{ij},X_a]=0\)，各 \(X_a\) 两两交换。其共同本征空间给出平行分块，每块曲率是自对偶二形式乘恒等。块的行列式曲率是该形式乘块秩，由整 \(c_1\) 约束，因此在 \(G_0\) 上各块均平坦。于是原度量上若有非零常密度 \(SU(5)\) 瞬子，必有 \(q>0\) 处处。三线性量的非零只给实秩 \(24\) 的伴随丛一个平凡秩三子丛，Pontryagin 类可以由秩 \(21\) 的补丛承担。原 \(G_0\) 上不可约荷三 \(SU(5)\) 常密度的存在性仍开放。原共振扩展的 Wilson 和乐权重 \(B[A]=17I+C[A]^2\) 另有自己的场方程，此处的八维结论使用常系数标准迹作用。[秩五稳定丛构造](ch39-rank-five-self-dual-stable-replacement.md) · [共振模型的 Wilson 动能](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md#经典作用与适用范围)

## 5. 固定荷的 \(L^1\) 下界

固定 \((X,G_0)\) 和 \(k>0\)，并假定所论的自对偶 \(SU(2)\) 模空间非空。记 \(\bar u_k=8\pi^2 k/\operatorname{Vol}_{G_0}X\)。假如有一列该扇区的光滑联络 \(A_j\)，使 \(\||F_{A_j}|^2-\bar u_k\|_{L^1}\to0\)，则能量测度在总变差下收敛于 \(\bar u_k\,d\operatorname{vol}_{G_0}\)。若允许每项用自己的常数 \(b_j\)，积分恒等式给 \(\operatorname{Vol}_{G_0}X\,|b_j-\bar u_k|\le\||F_{A_j}|^2-b_j\|_{L^1}\)，所以这也会迫使密度趋于 \(\bar u_k\)。

把基空间取向反转即可使用反自对偶模空间的 Uhlenbeck 紧致性与可去奇点定理。换回原取向，存在子列、有限集合 \(\Sigma\) 和一条光滑自对偶极限联络 \(A_\infty\)。子列经局部规范在 \(\Sigma\) 外光滑收敛，且曲率能量测度弱收敛为

$$
|F_{A_\infty}|^2\,d\operatorname{vol}_{G_0}
+8\pi^2\sum_{p\in\Sigma}m_p\delta_p,\qquad m_p\in\mathbb Z_{>0}.
$$

假设中的总变差极限是无原子的，因此没有泡，且极限的积分保留 \(8\pi^2k\)。弱极限还给 \(|F_{A_\infty}|^2=\bar u_k\) 几乎处处，光滑性将等式推广到处处。这与 \(G_0\) 的整通量障碍和刚性定理矛盾。于是

$$
\inf_{\substack{F_A=*F_A\\\int_X\operatorname{ch}_2(E)=k}}
\ \inf_{b\in\mathbb R}\ \big\||F_A|^2-b\big\|_{L^1(G_0)}>0 .
$$

此正值依赖固定的度量和荷，对该扇区的所有模空间点一致。紧致性论证给出定性结论，数值大小仍未求得。荷三扇区由上述两份构造保证非空。[Donaldson–Kronheimer，《The Geometry of Four-Manifolds》，§4.4，条件 4.4.2 和定理 4.4.3](https://doi.org/10.1093/oso/9780198535539.001.0001) · [Uhlenbeck，*Removable singularities in Yang-Mills fields*](https://doi.org/10.1007/BF01947068)

## 6. 范围与复算

这个排除适用于普通八维作用的指定纯内部自对偶 ansatz。书中阈值及希格斯、相互作用格点手征三代、汤川混合及质子选择定则、洛伦兹引力及微正暗能量四问，按同一主联络无事后拟合的要求，仍为 \(0/4\)。[《量子计算的几何直觉》§33.9](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [《Omega 统一》第十五章第四问](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q4-lorentzian-gravity-and-dark-energy)

在本目录用 Python 3 标准库运行下列命令。脚本核对输入摘要，并复用有理外代数及八维缩并。它检查取向、粗拉普拉斯的有向括号系数、三线性梯度和 Hessian、陈根、整 Hodge 星和偶数荷见证。全局极值原理、Gauss–Bonnet 与紧致性由正文证明和所引定理承担。[复算脚本](ch39-constant-density-su2-instanton-rigidity.py)

~~~sh
python3 -IB ch39-constant-density-su2-instanton-rigidity.py
~~~

实测 Python 3.12.13 退出码为 0，标准错误为空。标准输出共 552 字节，含末尾换行的 SHA-256 为 9930a2bc20c4513d2142599d74d26c5c644015ebf522d01076882229e164b15a。既有 Serre 和八维缩并脚本也分别以退出码 0 完成复算。
