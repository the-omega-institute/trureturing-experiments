# 原生短线和乐与五循环 Dirac 丛提升

固定五步度量 \(G_0=I_4-\boldsymbol 1\boldsymbol 1^{\mathsf T}/5\)，以及原生 Serre 族任一光滑不可约荷三 \(SU(2)\) 味联络 \(A\)。假定 \(A\) 已有覆盖原五循环 \(g\) 的五阶保联络提升。外部 SM 平坦背景取平凡，五个带荷表示共用自旋结构 \(\sigma\)，并由原双钟读出短线角 \(d\in\mathbb R/\mathbb Z\)。五个实际带扭转的内 Dirac 算子在同一背景上保有 \(C_5\) 当且仅当 \(d=0\) 且 \(\sigma\) 为周期自旋。允许味规范变换补偿也得到这一等价。此时五塔质量与重数逐层相同，在共同匹配的一圈阈值模型中 \(J=J_0<0\)。[原生荷三及短线谱 ad85f436e][collision] · [五循环 Serre 提升][characters] · [共同阈值及边界 8e1619cc2][window]

## 1. 荷三味联络的平坦自扭曲

令 \(E\) 是 \(X=T^4\) 上带不可约酉联络的秩二丛，\(\det E\) 有平行平凡化，且 \(\langle c_2(E),[X]\rangle\ne0\)。对任意平坦酉线 \(T\)，存在覆盖恒等映射、保持联络的酉同构 \(\Phi:E\to E\otimes T\)，当且仅当 \(T\) 有平行单位截面。取行列式得到 \(T^{\otimes 2}\) 的平行单位截面 \(s\)，因此 \(T\) 的和乐取值于 \(\{\pm1\}\)。这是平坦酉线的条件，涉及完整和乐。

若符号和乐非平凡，其核定义连通双覆盖 \(p:Y\to X\)，其中 \(Y=\mathbb R^4/\ker(\operatorname{hol}_T)\) 仍是环面。存在 \(p^*T\) 的平行单位截面 \(\tau\)，可选成 \(\tau^{\otimes 2}=p^*s\)。非平凡甲板变换 \(\iota\) 是一次平移，且 \(\iota^*\tau=-\tau\)。以 \(\tau\) 识别 \(p^*T\) 后，\(p^*\Phi\) 给 \(p^*E\) 的平行酉自同构 \(B\)。在 \(p\circ\iota=p\) 的纤维识别下 \(\iota^*B=-B\)。于是 \(B^2\) 下降到 \(E\) 的平行自同构，由不可约性为 \(\lambda I\)，其中 \(|\lambda|=1\)。迹 \(\operatorname{tr}B\) 平行且 \(Y\) 连通，故为常数。它同时在 \(\iota\) 下变号，故为零。

取 \(a^2=\lambda\)。投影 \((I\pm B/a)/2\) 给出两个秩一的平行特征子丛 \(M_\pm\)，本征值为 \(\pm a\)。甲板变换交换两个子丛。平移同伦于恒等映射，因此 \(\iota^*\) 在 \(H^2(Y;\mathbb Z)\) 上恒等，给 \(c_1(M_+)=c_1(M_-)\)。由 \(\det p^*E\) 平凡及 \(H^2(Y;\mathbb Z)\) 无挠，两类均为零。于是

\[
 p^*c_2(E)=c_1(M_+)c_1(M_-)=0,\qquad
 \langle p^*c_2(E),[Y]\rangle=2\langle c_2(E),[X]\rangle.
\]

这与荷非零矛盾。反向同构由 \(T\) 的平行单位截面给出。因此对任意两条平坦线 \(F_\theta,F_\eta\)，带联络的 \(E F_\theta\simeq E F_\eta\) 当且仅当 \(\theta=\eta\)。这一步对任意非零荷成立。碰撞源的平坦双对偶加点状荷是理想极限，本论证在全环面上使用光滑荷三联络。[光滑内点与理想端点][collision]

## 2. 完整 Clifford 符号强制保联络同构

五个全左手 SM 表示用 \(Q,U,D,L,E_{\rm SM}\) 表示，其中 \(U,D\) 是反三重态，荷按 \(q=6Y\) 分别取 \(1,-4,2,-3,6\)。源场表在某些表示上用味对偶。\(SU(2)\) 的平行行列式交替式给出复线性等变同构 \(E^\vee\simeq E\)。令 \(F_\theta\) 的和乐为 \(\exp(2\pi i\theta)\)，\(e=e^3-e^4=(0,0,1,-1)\)，\(F_\sigma\) 是自旋结构相对于周期结构的符号线。写 \(S_0=S_0^+\oplus S_0^-\) 为周期 Clifford 旋量丛，\(W_q\) 为外部规范表示空间。在本节平凡规范背景中，算子作用于

\[
 S_0\otimes E\otimes F_\theta\otimes\underline{W_q},\qquad
 \theta=\sigma+qd\,e .
\]

考虑覆盖 \(g\) 的光滑复线性酉作用，保持 SM 表示，交织完整 Dirac 算子。也可要求它用两手征酉映射交织 \(D^+\) 与 \(D^-\)。比较主符号后，此作用须按 \(g\) 旋转 Clifford 乘法。周期自旋上取一个固定的五阶 Spin 提升 \(\widehat g\)，剥去它后，每个纤维上的剩余映射与所有 \(c(\xi)\) 交换。四维复 Clifford 代数在 \(S_0\) 上生成整个矩阵代数，故剩余映射形如 \(\mathbf1_{S_0}\otimes B\)。将两端都拉回到同一底点，Dirac 交织的零阶条件变为 \(\sum_j c(e^j_{\rm orth})\otimes(\nabla_j B)=0\)，这里 \(e^j_{\rm orth}\) 是局部正交余标架，\(\nabla\) 是两端扭转因子的 Hom 联络。乘 \(c(e^k_{\rm orth})\) 后取旋量迹，利用 \(\operatorname{tr}(c(e^k_{\rm orth})c(e^j_{\rm orth}))=-4\delta_{jk}\)，得到每个 \(\nabla_k B=0\)。[Spin 提升与手征约定][characters] · [Dirac 与 Clifford 联络][spin]

用原 \(E\) 的保联络 \(g\) 提升识别拉回的味因子，\(B\) 因而给出 \(E F_\theta\otimes\underline{W_q}\) 与 \(E F_{g^*\theta}\otimes\underline{W_q}\) 之间的平行同构。即便允许混合同一表示的平凡多重度，在全局平行规范基中也至少有一个平行块 \(E F_\theta\to E F_{g^*\theta}\) 非零。平坦扭转保持味联络不可约，故该块是同构，其 \(B^\dagger B\) 为正标量，归一后得到酉同构。第 1 节给 \(g^*\theta=\theta\)。反之，固定的 \(\theta\) 有覆盖 \(g\) 的平坦线提升，在普适覆盖平行框中取 \((x,z)\mapsto(gx,z)\)。与 \(\widehat g\)、原味提升及规范恒等作用张量相乘，给出真正的五阶作用。对全部表示可共用上述周期自旋和味提升。原点归一的平坦线提升与张量积相容。

这个判据针对同一背景中的局部 Dirac 对称。旋转把 \(\theta\) 的算子送到 \(g^*\theta\) 的算子，对任意 \(\theta\) 都给两背景间的等谱。仅比较 \(D^2\)、正谱或三维零模空间，无法推出完整丛的局部作用。若另行要求提升独立作用于所选 Spin 主丛，周期自旋本身也须固定。上面的实际张量丛判据允许单个表示的自旋符号与平坦荷线合并。[非固定背景的轨道表示][characters]

## 3. 五循环固定点与五塔

取周期格的五步 \(v_i=e_i\ (1\le i\le4)\)、\(v_5=-\sum_{i=1}^4v_i\)，且 \(g(v_i)=v_{i+1}\)（下标模五）。固定角色在五步上读同一值 \(u\)，闭合关系给 \(5u=0\bmod1\)。因此全部固定角色为

\[
 \widehat X^g=\{(j,j,j,j)/5:j=0,\ldots,4\}.
\]

也可用 \(\det(g-I)=5\) 计数，\((g^*-I)\theta=0\) 模整数的解恰为上述五个。底环面的固定点群同样有五点，由 \((-4,-3,-2,-1)/5\) 生成。模二时 \(g-I\) 可逆，故 16 个自旋结构中只有 \(\sigma=0\) 固定。短线圆 \(de=(0,0,d,-d)\) 与固定角色群仅在零点相交。[五步矩阵与固定点][characters]

对单个非零荷 \(q\)，\(\sigma+qd e\) 的前两坐标为半整数。一个固定角色的共同坐标既为半整数又为五分整数，只能为零。于是可能的单塔提升恰为

\[
\begin{array}{c|c}
\sigma & qd\bmod1\\ \hline
0&0\\
(0,0,1/2,1/2)&1/2
\end{array}
\]

每个 \(q\) 合有 \(2|q|\) 组 \((\sigma,d)\)，两行的总扭转均为零。若同时要求五种表示，而 \(Q,D\) 共用同一自旋结构，则 \(\theta_D-\theta_Q=(2-1)de=de\) 也须固定。因此 \(d=0\)，且共同 \(\sigma=0\)。这个结论对每个合格内相位、每个 \(d\) 与任意正共同 KK 标尺都成立。

## 4. 常中心变换与另加平坦规范和乐

在固定平凡规范背景中，常值 SM 中心变换只在表示纤维上乘常相位，与闭路平行输运交换。它能调整某个已存在提升的作用角色，无法改变 \(\theta\) 或弥补 \(g^*\theta-\theta\)。对实际四维 SM 五种 Weyl 表示，还可直接检验常中心元素无法在五种表示上一律给 \(-1\)。写中心元素的代表为 \((\zeta_3^a,(-1)^b,z)\)，其中 \(z=e^{i\phi}\) 按整数荷 \(q=6Y\) 作用。\(U,D\) 都是色反三重态和弱单态。若这两者同为 \(-1\)，两相位之比给 \(z^6=1\)，而 \(E_{\rm SM}\) 要求 \(z^6=-1\)。这个检验也适用于其表示可下降的 SM 中心商。[实际荷表][short] · [SM 中心商的约定](https://arxiv.org/abs/1910.11277)

若准许另加一条平坦超荷线 \(F_\beta\)，令 \(b_{\rm tot}=de+\beta\)。同样用两塔之差，五塔共同提升当且仅当 \(b_{\rm tot}\in\widehat X^g\) 且 \(\sigma=0\)。若另给的 \(\beta\) 自身已固定，仍强制 \(d=0\)。若可自由取 \(\beta\)，对每个 \(d\) 和 \(j\) 都可取

\[
 \beta=(j,j,j,j)/5-de .
\]

当 \(d\ne0\) 时，\(\beta\) 本身也随旋转改变。此构造将原短线分量抵消，所得规范背景的总和乐是 \(P_j=F_{(j,j,j,j)/5}\)。\(j\ne0\) 给真正非平凡的总和乐，它在任意步差 \(v_i-v_k\) 上读零。若要求总角色保留原非零 \(de\)，固定角色条件仍排除它。附加一条非固定的平坦线改变了原模型的背景数据。

更一般地，允许一个独立的平坦 SM 联络，把原短线中心 Wilson 线乘入其和乐，记总和乐为 \(\rho:\pi_1(X)\to G_{\rm SM}\)。在表示 \(a\) 上，\(\rho_a\) 的酉矩阵两两交换，可同时对角化，其平坦角色多重集记为 \(\mathcal M_a\)。第 2 节的 Clifford 论证仍把交织限制在扭转因子的平行块上。将两端按平坦角色分解后，第 1 节禁止不同角色之间的非零平行块。故实际场丛的共同提升等价于每个多重集 \(\mathcal M_a+\sigma\) 在 \(g^*\) 下固定。充分性由在各角色重数空间上取恒等，再用各固定线的五阶提升给出，理由如下。

\(D,L,E_{\rm SM}\) 的规范复维数为 \(3,2,1\)。其中每个固定多重集的角色都逐条固定，因为任何非固定角色的轨道长度是五。\(U\) 也为三维，且 \(\mathcal M_U=\mathcal M_D-\ell\)，其中 \(\ell\) 是 \(E_{\rm SM}\) 的超荷六角色。选 \(\mathcal M_D\) 中任一角色并与其 \(U\) 伴侣相减，得到 \(\ell\) 固定。单态又给 \(\ell+\sigma\) 固定，故 \(\sigma=0\)。\(Q\simeq D^\vee\otimes L^\vee\) 作为规范表示，因而其角色也逐条固定。

对最大中心商 \(G_6=(SU(3)\times SU(2)\times U(1)_{6Y})/\mathbb Z_6\)，\(D,L\) 的直和忠实。事实上，若这两个表示都取恒等，则色、弱矩阵分别为 \(z^2 I_3,z^3 I_2\) 且 \(z^6=1\)，这正给分子群中的对角 \(\mathbb Z_6\)。于是实际场丛判据在 \(G_6\) 上还给 \(\rho\circ g_*=\rho\)，并由同一主丛提升实现。若额外平坦联络单独就有保联络的主丛提升，则其 \(D,L\) 角色多重集固定，因维数小于五而逐条固定。在 \(D\) 的每条角色上加 \(2de\)，在 \(L\) 的每条角色上加 \(-3de\)，两组总角色若仍固定，则 \(2de\) 与 \(3de\) 都固定，相减给 \(d=0\)。对于其他中心商，若也要求把总联络的提升实现到其主丛，应检查该群中的原始和乐。本节采用固定的 SM 表示和通常的自旋结构。

## 5. 一圈投影、实际双钟与第 39 章范围

在原平凡外部规范背景中，共同提升要求五个带荷塔全部取 \(F_0\)。荷三自对偶背景的三个同手征零模已计入低能 SM 基线，正谱的每个共同质量层各给一份完整矢量型家族。三支的 Dirac 一圈系数在每层相加均为 \(8/3\)。沿用 \(A_i=4\pi/g_i^2\) 和

\[
 J=\frac{23}{6}(A_1-A_2)-\frac{109}{15}(A_2-A_3),
\]

一圈 SM 基线与塔的等量位移都保持 \(J\)。因此任意共同固有时权重和任意正共同 KK 标尺均给 \(\Delta J=0\) 及 \(J=J_0=-40.58190070119\ldots\)（原 1 TeV 中心输入）。三支相交须 \(J=0\)。五塔普适的推论在含附加平坦背景时要求另行核对各塔，允许固定非平凡总和乐的情形可给不同角色。8e1619cc2 的碰撞端点及近端点排除使用谱的估计，覆盖 \(d\ne0\) 的许多背景。本篇的提升判据使用完整 Clifford 符号和光滑联络，在所有合格内相位成立。[8e1619cc2 内点阈值与场表][window] · [8e1619cc2 碰撞端点阈值][flat]

原实际正零点按重数编号为 \(\gamma_n\)。令 \(\vartheta_D=\arccos(1-D/1734)\)，则

\[
 (x_n,y_n)=\frac{\gamma_n}{2\pi}
 (\vartheta_{724}-\vartheta_{244},\vartheta_{804}-\vartheta_{244})\bmod1,\qquad
 d_n=x_n-y_n\bmod1 .
\]

实际双钟的 Haar 等分布给 \(d_n\) 按重数在圆上等分布。对任意 \(0<\varepsilon<1/2\)，精确命中 \(d_n=0\) 的编号落在 \(\operatorname{dist}(d_n,\mathbb Z)<\varepsilon\) 中，故其上自然密度至多 \(2\varepsilon\)，自然密度为零。这也适用于进一步限制到 \(0<x_n<1\) 的正则编号。是否存在精确命中的实际编号仍待独立的算术证明。连续高度上的周期命中条件为 \(\gamma(\vartheta_{724}-\vartheta_{804})/(2\pi)\in\mathbb Z\)。[原短线拉回][short] · [实际双钟无条件等分布][haar] · [原生内相位与正则编号][phase]

原第 39 章四问仍开放，按同一主联络且无事后拟合的交付标准为 \(0/4\)。此处的条件只用于要求该原生背景的完整带荷 Dirac 算子同时保有 \(C_5\) 的模型。书中四问的陈述给出各自的动力学与定量目标。 [《量子计算的几何直觉》§33.9.4][book] · [《Omega 统一》§15.3][omega]

## 6. 有限复算

在 replay 目录运行下列命令。脚本固定四份本地 Python 输入的 SHA-256，复用循环 Serre 的整矩阵检查和碰撞源的自旋与荷表，以有理数覆盖所有角色候选。每种荷的有限候选来自第三坐标方程 \(qd=\theta_3-\sigma_3\bmod1\)，逐组代回四个坐标。常中心检验枚举满足 \(E_{\rm SM}\) 相位为 \(-1\) 的 36 个候选。最后复算三支场表之和、投影系数及中心输入 \(J_0\) 的符号。双覆盖、Dirac 交织和实际零点的密度使用上文的证明与公开输入。[复算程序][replay]

~~~sh
python3 -B ch39-cyclic-lift-of-full-twisted-fermion-bundles.py
~~~

实际运行使用 Python 3.12.13，退出码为 0，标准错误为空。标准输出含末尾换行共 394 字节，SHA-256 为 3fca91bbc6a06e5be85dadafad6aea4d95933501a31799504ad8b1d9fb0615dd。

~~~text
fixed flat characters: j*(1,1,1,1)/5, j=0,...,4
Q q=1: 2 pairs (sigma,d)
U q=-4: 8 pairs (sigma,d)
D q=2: 4 pairs (sigma,d)
L q=-3: 6 pairs (sigma,d)
E q=6: 12 pairs (sigma,d)
simultaneous native lift: sigma=0000, d=0
extra flat hypercharge at d=1/7: 5 fixed totals
SM center: 0 common fermion minus signs among 36 candidates
universal Dirac tower: sum(b1,b2,b3)=(8/3,8/3,8/3), Delta J=0, J0<0
~~~

[characters]: https://github.com/the-omega-institute/trureturing-experiments/blob/7aff911026e0e166b42fb40425eb4f3a5f622bec/experiments/ch39-omega-research/replay/ch39-cyclic-serre-family-characters-and-ckm.md
[collision]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad85f436e6163e9114f81b4718ff6107db6871c0/experiments/ch39-omega-research/replay/ch39-instantonic-collision-twist-spectrum.md
[window]: https://github.com/the-omega-institute/trureturing-experiments/blob/8e1619cc2c425fd18a24607a84becfabc6ba4fd1/experiments/ch39-omega-research/replay/ch39-uniform-collision-gauge-window-on-interior.md
[flat]: https://github.com/the-omega-institute/trureturing-experiments/blob/8e1619cc2c425fd18a24607a84becfabc6ba4fd1/experiments/ch39-omega-research/replay/ch39-flat-collision-three-gauge-threshold.md
[spin]: https://doi.org/10.1515/9781400883912
[short]: https://github.com/the-omega-institute/trureturing-experiments/blob/33d7380518bf00d384d59afd3a896b5348af5751/experiments/ch39-omega-research/replay/ch39-hypercharge-from-native-short-flavor-line.md
[haar]: https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-six-magnetic-box-frequency.md#逐字符的零点平均
[phase]: ch39-cyclic-serre-phase-exception-set.md#5-量词serre-扩张与零点编号
[book]: https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q1-action-and-ew
[replay]: ch39-cyclic-lift-of-full-twisted-fermion-bundles.py
