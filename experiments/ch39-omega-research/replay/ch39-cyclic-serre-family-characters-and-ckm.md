# 五循环 Serre 三代的角色与汤川矩阵

在标记四环面上固定原五步度量 \(G_0=I_4-J_4/5\) 和五角星主极化 \(f=(0,1,-1,0,1,0)\)。假定 \(Z\) 是一条已通过四点取值检验的自由 \(C_5\) 五点轨道，并给出斜率稳定、局部自由的 Serre 扩张 \(0\to L^{-1}\to E\to L I_Z\to0\)。用行列式平凡的味提升、真正的五阶自旋提升和原点归一的平坦线提升，每条 \(C_5\) 不变的酉平坦线 \(P_t\) 都给出三个同手征 Dirac 零模，三个角色两两不同。若 \(L\) 是对称极化的第 \(s\) 个固定点平移，角色指数集是
\[
A_{s,t}=-st+T_t,\qquad
T_t=
\begin{cases}
\{0,2,3\}, &t=0,\ \pm2,\\
\{0,1,4\}, &t=\pm1 ,
\end{cases}
\qquad s,t\in\mathbb Z/5.
\]
两支夸克共用一个左端，且各支有效 Higgs 剖面各带单一角色时，汤川矩阵每行每列至多一个允许项。两支左质量平方同时对角，非简并时 CKM 只有重排和可重定相的相位。

## 1. 固定输入和角色约定

用 \(e_1,\ldots,e_4\) 标记周期格，令 \(e_5=-\sum_{j=1}^4 e_j\)。生成元 \(g\) 循环 \(e_1\mapsto e_2\mapsto\cdots\mapsto e_5\mapsto e_1\)。用 \(\zeta=e^{2\pi i/5}\)，\(\chi(g)=\zeta\)。若 \(\Phi_g\) 在纤维上覆盖 \(g\)，截面表示为 \((g\sigma)(x)=\Phi_g\sigma(g^{-1}x)\)。二形式按 \((12,13,14,23,24,34)\) 排列，\(f(e_j,e_{j+2})=1\) 且 \(f(e_j,e_{j+1})=0\)，下标视为模五。矩阵满足 \(g^{\mathsf T}G_0g=G_0\)、\(g^*f=f\)、\(\operatorname{Pf}_{\rm phys}(f)=-1\)。复取向与原物理取向相反，因而 \(\int f^2=2\)。

五点假设采用公开 Serre 证书第 3 节的四点取值、局部自由和实际 Kähler 斜率条件。该证书选用另一个主极化 \(e^{12}-e^{34}\)，并在全部有序五点中选点。本结论将五角星极化的自由轨道与稳定性作为输入。度量、物理手征和超荷符号沿用固定共振来源，手征约定亦见固定的早先瞬子证书第 4、5 节。[公开 Serre 假设与联络证明](https://github.com/the-omega-institute/trureturing-experiments/blob/0f1564476fa933b56098ee0c4de10c62b9758e5e/experiments/ch39-omega-research/replay/ch39-metric-serre-three-charge-self-dual-bundle.md#3-构造扩张并检查实斜率) · [公开 Serre 复算](https://github.com/the-omega-institute/trureturing-experiments/blob/0f1564476fa933b56098ee0c4de10c62b9758e5e/experiments/ch39-omega-research/replay/ch39-metric-serre-three-charge-self-dual-bundle.py) · [固定共振模型](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [固定共振复算及荷表](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py) · [固定先验瞬子证书](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-native-nonabelian-instanton-three-modes.md#4-两手征核应力和味稳定子)

在 \(\mathbb R^5/\mathbb R(1,1,1,1,1)\) 的正交投影视图中，\(G_0\) 来自欧氏积。令 \(B\) 满足 \(f(u,v)=G_0(Bu,v)\)。对 \(v_k=\sum_{j=1}^5\zeta^{-jk}e_j\)，有 \(gv_k=\zeta^k v_k\)，而 \(B\) 的特征值为 \(2i\sin(4\pi k/5)\)。一致的复结构在两个实旋转平面上由 \(f(u,Ju)>0\) 选定，从而 \(T^{1,0}\) 的权为 \(1,3\)。正定 \(f\) 定义主极化。截面作用下 \(K=\Lambda^{2,0}T^*X\) 的自然纤维角色是 \(\chi^{-(1+3)}=\chi\)，其底层全纯线平凡。每个非单位 \(g^k\) 的不动点集相同，恰有五点
\[
X^g=\{t x:t\in\mathbb Z/5\},\qquad
x=(-4,-3,-2,-1)/5\bmod\mathbb Z^4 .
\]
因为 \((g-I)x=e_1\)，且 \(\det(g-I)=5\)，该 \(x\) 生成不动点群。

## 2. 主极化与固定平坦线的精确迹

取 \(L_0\) 为 \(f\) 类中唯一的对称、\(g\)-不变线丛，提升在原点作用为 \(1\)。在 Appell–Humbert 描述中，取第一变量复线性的 Hermitian 形式 \(H(u,v)=f(u,Jv)-if(u,v)\)。对称半角色 \(\alpha\) 满足 \(\alpha(m+n)=\alpha(m)\alpha(n)(-1)^{f(m,n)}\)。循环要求四个基向量同号，并且 \(\alpha(e_5)=\alpha(e_1)\)。由 \(\sum_{i<j\le4}f(e_i,e_j)=1\) 得它们均为 \(-1\)。这组值与 \(g\) 保持 \(f\) 一起给出唯一的 \(g\)-不变对称半角色。全纯过渡因子 \(\alpha(m)\exp(\pi H(v,m)+\pi H(m,m)/2)\) 在度量归一框中变成 \(\alpha(m)e^{-\pi i f(v,m)}\)。生成元把 \((v,z)\) 送到 \((gv,z)\)。在固定点 \(t x\)，回到原框须除以格移 \(t e_1\) 的因子，因 \(f(x,e_1)=1/5\) 得
\[
\lambda_t=\alpha(t e_1)^{-1}e^{\pi i f(t x,t e_1)}
=(-1)^t e^{\pi i t^2/5}
=\zeta^{w_t},\qquad w_t=3t^2\bmod 5.
\]
[Appell–Humbert 与主极化，Birkenhake–Lange，第 2 章](https://doi.org/10.1007/978-3-662-06307-1)

定义 \(P_t=t_{t x}^*L_0\otimes L_0^{-1}\)，其中 \(t_y\) 表示平移 \(y\)。主极化给 \(X\simeq\operatorname{Pic}^0(X)\) 的群同构，且与 \(g\) 的协变作用相容，所以 \(P_t\) 枚举全部五条不变平坦酉线。和乐取 \(\exp(2\pi i f(t x,m))\)。具体地，
\[
(f(x,e_1),\ldots,f(x,e_4))=(1,1,-4,1)/5.
\]
因此和乐向量模整格为 \((t,t,t,t)/5\)。也可直接检查，任一固定和乐 \(\theta\) 必须在五个 \(e_j\) 上取同值，且五倍该值为零。给每条 \(P_t\) 取原点纤维作用为 \(1\) 的酉提升。该归一化与张量积和逆相容，且在平坦平行框中可用 \((v,z)\mapsto(gv,z)\)。写 \(L_s=t_{s x}^*L_0\) 并先取原点归一提升，那么它是平移所得提升再乘 \(\chi^{-w_s}\)。所有不变的 \(f\) 类线丛都这样得到。

对 \(L_0^m\) 取 \(m=1,2\)。Kodaira 消没与 Riemann–Roch 给 \(\dim H^0(L_0^m)=m^2\)，高阶上同调消失。截面作用使用 \(g^{-1}\) 的底映射，故全纯 Lefschetz 在 \(g^k\) 处的分母是
\[
D_k=(1-\zeta^{-k})(1-\zeta^{-3k}),
\qquad
\operatorname{tr}(g^k\mid H^0(L_0^m))=\frac{\sum_{t=0}^4\zeta^{k m w_t}}{D_k}
\qquad(k=1,2,3,4).
\]
在 \(\mathbb Z[\zeta]\) 中，\(\sum_t\zeta^{w_t}=1+2\zeta^2+2\zeta^3=\zeta^2D_1\)，而 \(\sum_t\zeta^{2w_t}=-(1+2\zeta^2+2\zeta^3)\)。替换 \(\zeta\mapsto\zeta^k\) 得其余三项。加上单位元处的维数便得到 \(H^0(L_0)=\chi^2\) 与 \(H^0(L_0^2)=\bigoplus_{j\ne2}\chi^j\)。[Atiyah–Bott，全纯 Lefschetz 公式](https://doi.org/10.2307/1970694)

## 3. 行列式平凡的 Serre 提升与上同调

记 \(\mathcal R=\bigoplus_{j=0}^4\chi^j\)。自由轨道上五个纤维的任何等变直和都是 \(\mathcal R\)，因为选一个纤维向量后可沿群搬运成循环基。对原点归一的 \(L_s\)，Serre 扩张类位于
\[
0\longrightarrow \operatorname{Ext}^1(I_Z,L_s^{-2})
  \longrightarrow \operatorname{Ext}^2(\mathcal O_Z,L_s^{-2})
  \longrightarrow H^2(L_s^{-2}) .
\]
中项是 \(\mathcal R\)。末箭头是 \(H^0(K L_s^2)\) 到五点纤维的取值映射的对偶，四点条件使其满射，包括乘上 \(K\) 的底层全纯平凡线之后。末项是 \(H^0(K L_s^2)^\vee\)，从 \(\mathcal R\) 中缺去指数
\[
d_s=-(1+2-2w_s)=2+2w_s\bmod5 .
\]
因此扩张类空间是一条 \(\chi^{d_s}\) 线。将 \(L_s\) 提升乘 \(\chi^{\ell_s}\)，同时令子线 \(L_s^{-1}\) 取逆提升，扩张类权变为 \(d_s-2\ell_s\)。取唯一解 \(\ell_s=1+w_s\) 得非零不变扩张类。此时 \(L_s\) 的提升等于平移所得提升乘 \(\chi\)。

不变类给保持两端提升的五阶作用。具体地，保持扩张的生成元同构可由类不变取得。诱导两端恒等的自同构由 \(\operatorname{Hom}(L_s I_Z,L_s^{-1})=H^0(L_s^{-2})=0\) 消去，所以五次复合是恒等。行列式在点外由逆线提升的乘积等变平凡化，跨余维二延拓。稳定性给唯一的 Hermitian–Einstein 联络，固定行列式度量后 \(g\) 保持它。该联络的曲率在复取向下反自对偶，在物理取向下自对偶。行列式平凡化也给出平行的复线性等变同构 \(E\simeq E^\vee\)。由于稳定丛的全纯自同构为标量，两个覆盖同一 \(g\) 的五阶行列式平凡提升只能相差一个同时为二次和五次单位根的标量，故相同。[公开 Serre 联络](https://github.com/the-omega-institute/trureturing-experiments/blob/0f1564476fa933b56098ee0c4de10c62b9758e5e/experiments/ch39-omega-research/replay/ch39-metric-serre-three-charge-self-dual-bundle.md#4-原定向下的联络手征与作用) · [Uhlenbeck–Yau 主定理](https://doi.org/10.1002/cpa.3160390714)

记 \(a_{s,t}\) 和 \(b_{s,t}\) 分别为 \(H^0(L_s P_t)\) 和 \(H^2(L_s^{-1}P_t)\) 的权，此处和下文均用已调好的行列式平凡提升。第一条线的底层等于 \(L_{s+t}\)，其原点纤维权为 \(1+w_s\)，相对 \(L_{s+t}\) 的平移提升须乘 \(\chi^{1+w_s-w_{s+t}}\)。第二条线经等变 Serre 对偶是 \(H^0(KL_sP_{-t})^\vee\)。因此
\[
a_{s,t}=3+w_s-w_{s+t}=3-3t^2-st,\qquad
b_{s,t}=-1-a_{s,-t}.
\]
稳定性给 \(H^0(E P_t)=0\)，因为非零截面给非负斜率子层。对偶稳定性与底层 \(K\simeq\mathcal O\) 给 \(H^2(E P_t)=0\)。主极化正线和负线的消没给 \(H^1(L_s P_t)=H^1(L_s^{-1}P_t)=0\)。两条长正合列合成
\[
0\longrightarrow \chi^{a_{s,t}}\longrightarrow
\underbrace{H^0(Z,L_sP_t|_Z)}_{\mathcal R}
\longrightarrow H^1(L_s I_ZP_t)\longrightarrow 0,\qquad
0\longrightarrow H^1(E P_t)\longrightarrow H^1(L_s I_ZP_t)
\longrightarrow\chi^{b_{s,t}}\longrightarrow 0 .
\]
第二个末箭头满射且中项已缺 \(a_{s,t}\)，故 \(a_{s,t}\ne b_{s,t}\)。有限群复表示的半单性给
\[
H^1(E P_t)\simeq
\bigoplus_{j\in(\mathbb Z/5)\setminus\{a_{s,t},b_{s,t}\}}\chi^j.
\]
同一消没和两列的维数计算对任意酉平坦 \(P\) 也成立，给 \(h^1(E P)=3\)。上面的角色分解用到了 \(P_t\) 的等变性。

## 4. 真自旋提升与物理手征

原点固定的旋转在平坦环面上保持周期自旋结构。其余结构相差 \(\operatorname{Hom}(\mathbb Z^4,\{\pm1\})\)，而 \(g-I\) 的行列式 \(5\) 在模二下可逆，所以周期结构是唯一固定的结构。拉回自然 \(K\) 提升到周期平方根 \(S\) 时，\(S\) 的五阶纤维权 \(r\) 须满足 \(2r=1\bmod5\)，故 \(r=3\)。例如在两个实平面用角 \(2\pi/5,-4\pi/5\) 的连续提升时，\(S\) 因子为 \(e^{i\pi/5}\)，五次方为 \(-1\)。乘覆盖核中的 \(-1\) 得真正五阶提升，因子为 \(\zeta^3\)。

在 Kähler 度量中，自旋 Dirac 等于 \(\sqrt2(\bar\partial+\bar\partial^*)\) 作用于 \((0,\bullet)\) 形式张量 \(S E P_t\)。复取向与物理相反，故奇度 \((0,1)\) 对应原证书的 \(D^+\)，偶度对应 \(D^-\)。等变 Hodge 同构与消没给
\[
\ker D_{\rm phys}^+(E P_t)\simeq \chi^3\otimes H^1(E P_t),
\qquad \ker D_{\rm phys}^-(E P_t)=0 .
\]
物理正手征自旋纤维的权为 \(\{\pm1\}\)，负手征为 \(\{\pm2\}\)，与自旋双覆盖的行列式一致。物理零模缺去的权是 \(a_{s,t}+3=-st+(1-3t^2)\) 和 \(b_{s,t}+3=-st-(1-3t^2)\)。于是得到开头的 \(A_{s,t}\)，而 \(H^1(E P_t)\) 的指数集为 \(2+A_{s,t}\)。若给平坦线提升再乘 \(\chi^p\)，两组指数整体平移 \(p\)。这是各场的等变数据，\(K\)、真自旋和味行列式的提升已由上述条件固定。[Kähler 自旋 Dirac 公式，Lawson–Michelsohn，《Spin Geometry》，第 II 章](https://doi.org/10.1515/9781400883912)

| \(s\backslash t\) | 0 | 1 | 2 | 3 | 4 |
| --- | --- | --- | --- | --- | --- |
| 0 | \(0,2,3\) | \(0,1,4\) | \(0,2,3\) | \(0,2,3\) | \(0,1,4\) |
| 1 | \(0,2,3\) | \(0,3,4\) | \(0,1,3\) | \(0,2,4\) | \(0,1,2\) |
| 2 | \(0,2,3\) | \(2,3,4\) | \(1,3,4\) | \(1,2,4\) | \(1,2,3\) |
| 3 | \(0,2,3\) | \(1,2,3\) | \(1,2,4\) | \(1,3,4\) | \(2,3,4\) |
| 4 | \(0,2,3\) | \(0,1,2\) | \(0,2,4\) | \(0,1,3\) | \(0,3,4\) |

## 5. 局域汤川顶角的零模秩和 CKM

采用已允许的局域 Lorentz 与规范缩并，外部左手记号为 \(Q,X^c\)，其中 \(X^c=U^c\) 或 \(D^c\)。\(SU(2)\) 味基本表示的平行交替式 \(\varepsilon_E\) 对两份基本场给复双线性缩并。若一端取味对偶，则用评价 \(E\otimes E^\vee\to\mathbb C\)。两种写法由 \(\det E\) 的等变平凡化识别。弱双重态的规范交替式另在弱表示上作用。内正手征自旋的平行交替式与味配对均为 \(g\)-不变张量。改写成 Hermitian 重叠时，带电共轭场经反酉识别到物理右端，反转其全部平坦和乐及角色。该反酉识别由内自旋的四元数结构和味 Hermitian 对偶组成，交织 Dirac 算子，且两份伪实结构合成的实结构平方为 \(+1\)。因此 \(Q\) 的权记为 \(a\)、\(X^c\) 的权记为 \(c\)，右端共轭波的权就是 \(-c\)。表中也有 \(A_{s,-t}=-A_{s,t}\)。[局域双线性、荷表与八维手征条件](ch39-stable-kernel-light-higgs-yukawa-gap.md#2-允许的标量双线性与电荷共轭)

设凝聚的标量剖面是一个权为 \(h\) 的特征截面，并把任何参与顶角的背景系数角色计入 \(h\)。顶角的平坦因子须一起张量成平凡线。例如只有两费米子与标量带平坦因子时，标量因子须为 \(P_{-(t_L+t_C)}\)。规范表示还须允许单态缩并。\(C_5\)-协变顶角乘上三个波函数后取不变积分，故 \(Y_{a,c}\) 允许非零的必要条件是 \(a+c+h=0\bmod5\)。在右端物理波基中写 \(b=-c\)，条件为 \(b=a+h\)。因此对原点归一的左端扭转 \(P_{t_L}\) 和全左手共轭场扭转 \(P_{t_C}\)，
\[
\operatorname{rank}Y\ \le\
\left|(A_{s,t_L}+h)\cap A_{s,-t_C}\right|.
\]
每行每列至多一个允许项，实际秩等于实际非零项数。允许满秩当且仅当 \(T_{t_L}=T_{t_C}\) 且 \(h=s(t_L+t_C)\bmod5\)。证明是两个三元集合相差平移时，它们的补集二元组的无向差必须相同。两个类型的补集分别是 \(\{1,4\}\) 和 \(\{2,3\}\)，无向差不同。相同类型的非空真子集没有非零平移稳定子。若各场另带本征角色 \(p_L,p_C\)，公式照用，并将条件中的有效 \(h\) 替换为 \(h+p_L+p_C\)。几何重叠可进一步使允许项为零。

同一 \(Q\) 左端取 \(L^2\) 正交归一角色基，两支的 \(YY^\dagger\) 在此基都对角。只要轻场弱带电流是公共 \(Q\) 空间的恒等配对，非简并时 CKM 的每行每列只有一个单位模项，混合中的 CP 不变量为零。质量简并时可在等质量子空间旋转基，两个左质量平方仍有共同本征基。不同有效标量角色的凝聚分量可在同一支叠加不同允许项，此时结论仅逐角色分量成立。[原弱带电流与单剖面设定](ch39-stable-nahm-quantum-metric-ckm.md#固定几何及汤川双线性)

\(h\) 是完整剖面受 \(g\) 的作用，包含标量本征角色。旋转不变的完整剖面是 \(h=0\)，即使剖面非恒定。一个本征角色平凡的标量场仍可占据 \(h\ne0\) 的空间模，协变顶角则按该模选取矩阵项。在平坦平行框和原点归一提升下，单一傅里叶波被搬到旋转后的动量。唯一固定的实动量是零，故单一不变平面波所用的平坦线必须平凡。非零动量的五波轨道可线性组合成任一角色的剖面。共轭 Higgs 剖面将 \(h\) 变为 \(-h\)，两支分别满足上述条件。若两端扭转互逆且取均匀味单态常数 Higgs 与统一局域系数，Hermitian 重叠是同一核的内积，此时允许的三个项确实同时非零，只要耦合与凝聚非零。

对共同的不变超荷线 \(P_t\)，固定源的全左手荷为 \(q_Q=1,\ q_{U^c}=-4,\ q_{D^c}=2\)，Higgs 的荷分别为 \(3,-3\)。上支的两个全左手扭转指标 \(t,-4t\) 模五同型。下支的两个指标为 \(t,2t\)，在所有 \(t\ne0\) 时分属不同类型。因此单角色凝聚的下支秩至多二，对每种 \(h\) 都成立。原共振源的具体超荷线为 \((x_{\rm clk}-y_{\rm clk})(e^3-e^4)\)。按第 2 节的固定和乐判据，荷 \(q\) 的扭转仅在 \(q(x_{\rm clk}-y_{\rm clk})\in\mathbb Z\) 时固定，此时该荷线平凡。特别地，对该源处方要求 \(Q\) 固定即要求共同超荷线平凡。非平凡固定 \(P_t\) 的秩约束适用于允许另外指定 \(P_t\) 的模型。[固定源的短线和乐与荷表](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md#线共轭和原三代)

## 6. 非固定超荷线的轨道表示

一般平坦线 \(P\) 的三维手征核记为 \(V(P)\)。若 \(g\) 搬运 \(P\) 到不同的平坦线 \(gP\)，Dirac 等距给 \(V(P)\to V(gP)\)。对周期自旋与上述 \(E\) 提升，取平坦平行框可使五步合成为恒等。因为 \(5\) 是素数，完整轨道的稳定子平凡。若将五个背景的核放在同一个直和，群作用循环置换其三维块，给出
\[
\bigoplus_{j=0}^4 V(g^jP)
\simeq \operatorname{Ind}_{\{1\}}^{C_5}V(P)
\simeq \mathcal R^{\oplus 3}.
\]
每个角色的重数为三。角色本征向量经轨道上的傅里叶变换同时涉及五个背景。协变顶角在这些背景间搬运矩阵元。在固定非不变背景内，只有稳定子作用，故 C5 不提供该背景自身的三条角色标签或矩阵元守恒。若顶角三个端点的背景元组有非固定分量，其对角稳定子也平凡。

## 7. 精确复算与四问边界

在本目录运行。脚本复用公开 Serre 脚本的整数矩阵函数，检查格与度量、模二自旋结构、固定点半角色，以及用 \(\Phi_5\) 约化的四个非单位 Lefschetz 迹。它复算 \(25\) 组 Dirac 角色和 \(625\) 组单角色汤川允许位置，其中秩上限为 \(1,2,3\) 的分别有 \(190,370,65\) 组。轨道假设、上同调等变性与零模顶角的论证见上文。[复算程序](ch39-cyclic-serre-family-characters-and-ckm.py)

~~~sh
python3 -B ch39-cyclic-serre-family-characters-and-ckm.py
~~~

本次在 Python 3.12.13 上运行，退出码为 0，标准错误为空。含末尾换行的 370 字节标准输出 SHA-256 为 `b1969130b38fb11be38c753ec2dc46485dad7c37c36da4e5d158c684e69b64f9`。

第 39 章四问仍开放，按从同一主联络出发且无事后拟合的标准为 \(0/4\)。这里给出指定 \(C_5\) 稳定背景的连续内 Dirac 角色及零模顶角约束。轨道与联络的动力学选择、相互作用格点手征测度、统一量化质量与混合、质子、规范阈值和引力仍由原问题约束。[《量子计算的几何直觉》§33.9](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [《Omega 统一》§15.3](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q1-action-and-ew)
