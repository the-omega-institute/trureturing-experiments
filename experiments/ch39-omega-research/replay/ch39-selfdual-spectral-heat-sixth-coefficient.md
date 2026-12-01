# 原生平坦四环面上自对偶联络的六阶热系数

在原生平坦四环面上，光滑自对偶联络的物理负手征 Dirac 平方具有积分热系数
\[
a_6(D^+D^-)=\frac{\|\nabla_A F\|_2^2}{90(4\pi)^2}.
\]
这是热迹展开的 \(s^1\) 项，适用于任意平坦酉线角色和全部 16 种自旋结构。已有荷三拼接族的绝对正谱随联络改变，即使度量、荷与几何作用相同。

## 1. 归一化与原式

取 \(X=\mathbb R^4/\mathbb Z^4\)、\(G_0=I_4-J_4/5\)、物理取向及体积 \(V=1/\sqrt5\)。用全局平行正交标架，记 \(D_i=\nabla_{A,i}\)、\([D_i,D_j]=F_{ij}\)、\(F_{ij;k}=D_kF_{ij}\)。\(F\) 取反 Hermitian 约定，\(\operatorname{tr}\) 取基本表示的普通复矩阵迹。二形式范数为 \(|F|^2=-\tfrac12\sum_{ij}\operatorname{tr}(F_{ij}F_{ij})\)，\(|\nabla_AF|^2\) 同样取有序二形式指标的半和。自对偶荷 \(k=\int_X\operatorname{ch}_2(E)=-\frac1{8\pi^2}\int_X\operatorname{tr}(F\wedge F)\)，故 \(\|F\|_2^2=8\pi^2k\)。底环面沿用固定的短线共振报告，此处曲率输入是光滑自对偶块。该报告的分裂磁线场表和加权味动能有各自的假设。[固定共振报告](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [原复算](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py)

令 \(P_L=\nabla_{A\otimes L}^*\nabla_{A\otimes L}\)，其中 \(L\) 是任意平坦酉线。令 \(\operatorname{Tr}e^{-sP_L}\sim\sum_{j\ge0}a_{2j}(P_L)s^{j-2}\)，\(a_{2j}\) 已含 \((4\pi)^{-2}\)。Vassilevich 的式 (2.10) 定义 \(\Omega=d\omega+\omega\wedge\omega\)，与这里的 \(F\) 同号。式 (4.29) 的 \(360^{-1}f\) 项首两行，在 \(f=1\)、Riemann 曲率和 Laplace 型零阶端同态都为零时，给出
\[
a_6(P_L)=\frac{(4\pi)^{-2}}{360}\int_X\operatorname{tr}\!\left(
8F_{ij;k}F_{ij;k}+2F_{ij;j}F_{ik;k}
+12F_{ij;kk}F_{ij}-12F_{ij}F_{jk}F_{ki}\right)dV .
\tag{1}
\]
式 (4.29) 下的正文将六阶系数的原计算归于 Gilkey，见参考文献 [244]。[Vassilevich, *Heat kernel expansion: user's manual*, §4.1，第 40 页](https://arxiv.org/pdf/hep-th/0306138#page=40) · [同文式 (2.10)，第 12 页](https://arxiv.org/pdf/hep-th/0306138#page=12) · [Gilkey, *J. Differential Geometry* 10 (1975), 601–618](https://doi.org/10.4310/jdg/1214433164)

## 2. 导数项与三次迹

设 \(I=\int_X\operatorname{tr}(F_{ij;k}F_{ij;k})dV\)，\(T=\int_X\operatorname{tr}(F_{ij}F_{jk}F_{ki})dV\)。自对偶与 Bianchi 恒等式给 Yang–Mills 方程 \(D_kF_{ki}=0\)，所以 (1) 中的散度乘积为零。用 \(D_k\) 微分 \(D_kF_{ij}=-D_iF_{jk}-D_jF_{ki}\)，再移换微分次序，得到
\[
D_kD_kF_{ij}=-[F_{ki},F_{jk}]-[F_{kj},F_{ki}]
           =2[F_{ki},F_{kj}],\qquad
\nabla_A^*\nabla_AF_{ij}=-2[F_{ki},F_{kj}].
\]
在完全收缩的迹中交换哑指标 \(i,j\)，得到 \(\operatorname{tr}(F_{ij}F_{ki}F_{kj})=\operatorname{tr}(F_{ij}F_{jk}F_{ki})\) 的求和等式。另一个次序 \(\operatorname{tr}(F_{ij}F_{kj}F_{ki})\) 的求和为其负值。闭环面上的迹配对分部积分遂给
\[
I=-\int_X\operatorname{tr}(F_{ij}D_kD_kF_{ij})dV=-4T .
\]
因此 (1) 的分子为 \(8I-12I-12T=-I\)，即
\[
a_6(P_L)=-\frac{I}{360(4\pi)^2}
=\frac{\|\nabla_AF\|_2^2}{180(4\pi)^2}.
\tag{2}
\]

按物理取向记 \(D^+:S^+\to S^-\)、\(D^-=(D^+)^*\)，省略丛和扭转因子。自对偶二形式的 Clifford 作用在 \(S^-\) 上为零。每种自旋结构在其秩二平坦因子上以同一个 \(\{\pm1\}\) 角色作用，记相应平坦线为 \(L_{\rm spin}\)。Lichnerowicz 恒等式给
\[
D^+D^-\simeq P_{L\otimes L_{\rm spin}}\oplus P_{L\otimes L_{\rm spin}} .
\]
因此负手征系数是 (2) 的两倍。Dirac 平方的正谱在两手征间按重数配对。增删零模只改变 \(s^0\) 项，因此 \(a_6\) 也判别负手征正谱和按一次手征配对计数的正质量谱。对任一固定有限维酉表示 \(R\) 可用 \(-\operatorname{tr}_R\) 代替基本迹。由于 \(\mathfrak{su}(r)\) 在 \(r\ge2\) 时为单 Lie 代数，非平凡表示的迹形式是基本迹形式的正倍数。对偶表示的倍数为一。[相同取向的手征约定](ch39-native-nonabelian-instanton-three-modes.md)

## 3. 严格正性与实际起泡

式 (2) 给 \(a_6=0\) 当且仅当 \(\nabla_AF=0\)。在平坦底的平行标架下，此时每个 \(F_{ij}\) 都是平行无迹端同态，不可约性令其为零。因此每个非零荷不可约瞬子在基本表示上都有 \(a_6>0\)，每个曲率平行的可约联络则给零。在指定 \(G_0\) 上还可排除任何非零荷的曲率平行解。事实上，\([D_i,D_j]F_{kl}=0\) 使各 \(F_{ij}\) 互相交换，产生全局平行的共同特征子丛。在每块上 \(F=if\,1\)，其中 \(f\) 是实常系数自对偶二形式。设块秩为 \(m\)，其行列式的第一陈类给 \(mf/(2\pi)\) 为整类，整体符号不影响整性。由于 \(G_0\) 有理且 \(\det G_0=1/5\)，Hodge 星在整坐标二形式基底中为 \(1/\sqrt5\) 乘有理矩阵。这样的矩阵没有非零有理自对偶向量，故各块 \(f=0\)。

任取固定度量上的荷三光滑自对偶序列。其曲率 \(L^2\) 能量为 \(24\pi^2\)。Kato 不等式给 \(u=|F|\in H^1(X)\) 且 \(|du|\le|\nabla_AF|\)。四维 Sobolev 不等式与 Hölder 不等式给每个可测集 \(B\subset X\) 上的统一估计
\[
\int_B|F|^2dV\le\operatorname{vol}(B)^{1/2}\|u\|_4^2
\le C_S\operatorname{vol}(B)^{1/2}
      \left(\|\nabla_AF\|_2^2+24\pi^2\right).
\tag{3}
\]
若曲率能量测度沿该序列弱收敛且极限在 \(p\) 有正原子，任取含 \(p\) 的开球，球内能量的下极限至少为原子质量。假定存在 \(\|\nabla_AF\|_2^2\) 有界的子列，(3) 给随球半径趋零的统一上界，矛盾。因此沿该起泡序列 \(\|\nabla_AF\|_2^2\to+\infty\)。同一估计直接适用于存在缩球正能量下界的参数族。发散的量词沿已验证发生集中的族或子列成立。

## 4. 荷三拼接族的绝对谱

固定报告 edcbb173c 在反向取向的原环面上，从本原 Mukai 向量 \((r,0,-2)\) 构造斜率稳定的局部自由丛，\(r=3\) 或 \(5\)。该向量平方为 \(4r>0\)，且第三分量排除秩 \(r\)、第一陈类零的 Yoshioka 例外。原度量的非平方 Hodge 星排除实 Kähler 类上的有理斜率墙。同一斜率室中的一般极化和行列式平坦去扭将该构造落到固定度量与平行平凡行列式上，给不可约荷二底 \(A_0\)。于是 \(H^0_{A_0}=0\)。反向取向下，平坦度量和 ASD 条件使 \(d^+_{A_0}d^{+,*}_{A_0}\) 为粗 Laplace 算子的正倍数。自对偶二形式有平行全局标架，故 \(H^2_{A_0}=0\) 也由 \(H^0_{A_0}=0\) 得出。泡点邻域平坦。圆 \(S^4\) 上的嵌入荷一 BPST 给居中的 ASD 球面分量，其障碍空间由球面正标量曲率消失。Feehan–Leness 的 Theorem 3(2)–(4) 适用。固定底、泡、粘接标架和泡点，取小正尺度的光滑 ASD 模空间联络，换回物理取向得到固定度量上的荷三自对偶族。定理在 Uhlenbeck 拓扑中的边界收敛给能量测度极限 \(|F_{A_0}|^2dV+8\pi^2\delta_p\)。[固定的荷二底与拼接族](https://github.com/the-omega-institute/trureturing-experiments/blob/edcbb173c/experiments/ch39-omega-research/replay/ch39-stable-nahm-quantum-metric-ckm.md) · [既有单泡构造第 1 节](ch39-curvature-coupled-ground-higgs-bubble.md) · [原度量的极化与行列式](ch39-rank-five-self-dual-stable-replacement.md) · [Greb–Toma, 定理 6.6](https://doi.org/10.14231/ag-2017-003) · [Yoshioka, Remark 4.4(i)](https://doi.org/10.1007/s002080100255) · [Feehan–Leness, Theorem 3 与 Corollary 4](https://arxiv.org/pdf/1910.14580#page=7)

每个正尺度的联络光滑，其 \(a_6\) 有限。由 (2)–(3)，沿已验证的泡端 \(a_6\to+\infty\)。对任一固定正尺度，所有充分小的尺度都给不同的 \(a_6\)，因而实际正谱有别。可由此在族内选取无穷多个两两不等谱的成员。整个比较固定 \(k=3\)、\(r\)、\(G_0\) 和标准几何作用 \(24\pi^2\)。它可在任一固定非平凡味表示和共同平坦角色上完成。由于每个成员的 \(a_6\) 对角色和自旋结构独立，比较两成员时分别选择角色及自旋仍能区分其正谱。

## 5. 荷差与紫外减除

固定同一味联络时，平坦线在每个小球上有平行标架，所以各角色的热核局部系数逐阶相同。若夸克部门分别用 \(E\) 与酉对偶 \(E^\vee\)，复共轭把后者的标量算子配到 \(E\) 上反角色的算子。配合秩二手征公式，基本与对偶的全部局部系数亦逐阶相同。比较每份内部表示、采用相同外部重数时，任意两种只进入平坦角色的超荷给
\[
\operatorname{Tr}e^{-sD^+_{q_1}D^-_{q_1}}
-\operatorname{Tr}e^{-sD^+_{q_2}D^-_{q_2}}=O(s^N)
\quad(s\downarrow0)
\]
对每个 \(N\) 都成立。有限时热迹和阈值取决于全局谱。三支规范耦合使用各场的群迹权重，共同局部系数在相应组合的权重和为零时抵消。含曲率不同的味块或额外算子势时，各块的局部系数分别进入加权和。[固定的原生类空动量减除模型](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-spacelike-vacuum-polarization-dirac-thresholds.md)

式 (4.26)–(4.28) 给协变标量的 \(a_0=rV/(4\pi)^2\)、\(a_2=0\)、\(a_4=-k/12\)。负手征均取两倍。同 \(r,k\) 和度量的全热迹相减后从 \(O(s)\) 起，相对于固有时测度 \(ds/s\) 在紫外可积。单个 \(a_6s\) 项自身也在紫外可积。若预先扣去零模，需在 \(s^0\) 项另计所扣重数。在荷三拼接族的小泡端，基本表示的负手征核为空，正手征核为三维。有限阈值或有效作用还需要给定匹配处方、权重和质量输入。这里的短时展开适用于每个固定光滑联络。本计算保留原章四问的开放状态，按原书从同一主联络无事后拟合推导的标准仍是 0/4。[既有小泡核计算](ch39-curvature-coupled-ground-higgs-bubble.md) · [原书 §33.9](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)

## 6. BPST 精确复算

在欧氏正交坐标中取 \(t_a=-i\sigma_a\)，记 \(\eta^a_{bc}=\epsilon_{abc}\)、\(\eta^a_{b4}=\delta_{ab}\)、\(\eta_{ij}=\sum_a\eta^a_{ij}t_a\)。设 \(q=|x|^2+\rho^2\)。BPST 的正则规范为 \(A_i=\sum_j\eta_{ij}x_j/q\)，直接微分给 \(F_{ij}=f\eta_{ij}\)，\(f=-2\rho^2/q^2\)。旋转以常数规范变换作用于自对偶基底，完全收缩的迹只依赖 \(r=|x|\)。在 \(x=(0,0,0,r)\)，有 \(D_4F_{ij}=f'\eta_{ij}\)、\(D_aF_{ij}=(r/q)f[t_a,\eta_{ij}]\)。又 \(\sum_a[t_a,[t_a,\eta_{ij}]]=-8\eta_{ij}\)，所以 \(D_kD_kF_{ij}=(f''+3f'/r-8r^2 f/q^2)\eta_{ij}=32\rho^4 q^{-4}\eta_{ij}\)。程序逐项检查显式联络的曲率分子中所有坐标二次单项式，并以四元数乘法枚举全部有序指标。它核对 Yang–Mills 收缩并用
\[
\int_0^\infty\frac{u^h}{(1+u)^6}\,du=\frac{h!(4-h)!}{5!}\quad(h=1,2),\qquad
u=r^2/\rho^2
\]
完成径向积分。程序还核对了手征体积元、负手征曲率耦合及复秩二。[精确复算脚本](ch39-selfdual-spectral-heat-sixth-coefficient.py)

在本目录运行

~~~sh
python3 -B ch39-selfdual-spectral-heat-sixth-coefficient.py
~~~

实际输出为

~~~text
BPST I, L, T [pi^2/rho^2] = -384/5, 384/5, 96/5
BPST scalar and S^- a6 [1/rho^2] = 1/75, 2/75
Self-dual Clifford coupling on S^- = 0, complex rank = 2
~~~

这里 \(L=\int\operatorname{tr}(F_{ij;kk}F_{ij})\)。BPST 无穷远的分部积分边界项因曲率衰减消失。对单位尺度，Dunne 等人给出标量有效作用的首个逆质量幂项 \(-1/(75m^2)\)，与其固有时积分式 (4) 的整体负号及本文的 \(a_6=1/75\) 相合。该积分数值对应欧氏 BPST，环面拼接族的发散由 (3) 得到。[Dunne、Hur、Lee、Min, *Precise Quark Mass Dependence of Instanton Determinant*, 式 (4) 及相邻的大质量展开](https://arxiv.org/pdf/hep-th/0410190#page=1)
