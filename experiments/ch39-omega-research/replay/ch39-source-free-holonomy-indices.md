# 精确无源 Yang–Mills 下，55 个可缩 Wilson 迹仍不能识别净指标

固定五步四环面、原半格和原 55 个带标记字。允许光滑的 \(SU(5)\) 味联络跨拓扑扇区取值。对任意读数容差 \(\eta>0\)，存在两条**精确**满足 \(d_A^*F_A=0\) 的联络。它们的连续基本表示 Dirac 净指标分别为 \(0\) 和 \(6\)，能量同为 \(42+6\sqrt5<82\)。每条联络在 55 项归一化复迹上到原指标 \(+3\) 背景的逐项绝对误差均小于 \(\eta\)，且两条联络的读数也可同时彼此相差小于 \(\eta\)。特别地，原 \(0.001\) 误差条件允许三个指标。原先的正三判据以平行的五线分裂为前提。[55 项原判据][readout] · [公开荷三 Serre 族 §§1、4–6][bubble]

## 固定背景、行列式与能量

取 \(X=\mathbb R^4/\mathbb Z^4\)，物理取向为 \(dx^1\wedge dx^2\wedge dx^3\wedge dx^4\)，度量 \(G_0=I-\mathbf1\mathbf1^{\mathsf T}/5\)。记曲率的周归一形式为 \(iF/(2\pi)\)。在 \(12,13,14,23,24,34\) 基中，原五线曲率为
\[
 (S,L,-S-L,S,-S),\qquad
 S=(1,0,0,0,0,0),\quad L=(0,1,-1,1,-1,3).
\]
第 1、4 条线的 Hermitian 线丛可辨认为同一个 \(L_S\)。原共振模型在第 4 条上另有平坦扭转 \(\kappa=(0,0,1/6,1/3)\)，第 5 条带其对偶。若记原第 1 条连接为 \(B_1\)，取共同连接 \(B=B_1\otimes\mathcal F_{\kappa/2}\)，使用这些实数提升取半。于是带连接的 \(B^{\otimes 2}\) 同构于原第 1、4 条线的张量积。若使用去掉平坦扭转的曲率帧，则取 \(\kappa=0\)。两种情况下都保留各自参考帧的第 2、3、5 条完整连接。\(B\) 的中心曲率为 \(F_B=-2\pi i S\)，在 \(G_0\) 下调和。[原线、平坦扭转及平行平凡行列式][frame] · [原通量与半格约定][paths]

记公开 Serre 联络为 \(a_t\)，\(t\notin\mathbb Z\)。固定
\[
 p=(1,2,3,4)/11\bmod\mathbb Z^4,\qquad
 \tau_{-p}(x)=x-p,\qquad \sigma(x_1,x_2,x_3,x_4)=(x_2,x_1,x_3,x_4).
\]
以 \(a_{t,+}=\tau_{-p}^*a_t\) 和 \(a_{t,-}=(\sigma\circ\tau_{-p})^*a_t\) 分别组成候选。两映射都保持 \(G_0\)，因为平移保持常系数度量且交换矩阵同时保持 \(I\) 和 \(\mathbf1\mathbf1^{\mathsf T}\)。\(\sigma\) 整可逆且行列式为 \(-1\)，交换自对偶与反自对偶。公开族在物理取向下自对偶且 \(\int_X\mathrm{ch}_2=3\)，故拉回后的荷为 \(+3,-3\)。两者都在 \(p\) 浓缩。[全实相位存在性与稳定性][phase] · [物理取向、失荷与光滑收敛][bubble]

把原第 1、4 条替换为 \(B\otimes a_{t,\pm}\) 的秩二块，记所得秩五联络为 \(A_{t,\pm}\)。秩二块的行列式连接是 \(B^{\otimes2}\otimes\det a_{t,\pm}=B^{\otimes2}\)。与其余三线相乘便得到原来带平行平凡化的行列式。这给出真正的 \(SU(5)\) 联络。秩二块曲率与伴随余微分分别为
\[
 F_{B\otimes a}=F_B I_2+F_a,\qquad
 d_{B\otimes a}^*F_{B\otimes a}=(d^*F_B) I_2+d_a^*F_a=0 .
\]
中心项作用在伴随表示上为零。第一项因调和性消失，第二项由 Bianchi 恒等式和 \(*F_a=\pm F_a\) 消失。保留的三条线同样调和，且直和联络保持每个块。故总方程逐点成立，在每个非整数相位都精确为零。Serre 块有不可约的酉和乐，整个连接允许 \(2+1+1+1\) 的平行分裂。[公开族的稳定性和 HYM 连接][bubble] · [Uhlenbeck–Yau][uy]

能量沿用原阈值的正迹归一，
\[
 E(A)=\frac{\sqrt5}{4\pi^2}\int_X |F_A|^2\,dV_{G_0}.
\]
这里 \(|F|^2\) 用基本表示负迹与二形式范数，且 \(dV_{G_0}=dx/\sqrt5\)，\(dx\) 为单位 Haar 体积。对常整数线曲率，\(G_0^{-1}=I+\mathbf1\mathbf1^{\mathsf T}\)，故这正是原二次型 \(Q(g)=\sum_{i<j}g_{ij}^2+\sum_i(\sum_j g_{ij})^2\)，五线分别给 \(3,15,18,3,3\)。张量块内 \(F_B I_2\) 和 \(F_a\) 点点正交，因为 \(\operatorname{tr}F_a=0\)。中心项恰重现两条短线的能量。按物理取向，
\[
 q=-\frac1{8\pi^2}\int_X\operatorname{tr}(F_a\wedge F_a),
 \qquad
 \int_X|F_a|^2\,dV_{G_0}=8\pi^2 |q|=24\pi^2.
\]
因此两支在每个相位均有 \(E=42+6\sqrt5\)。严格不等式由 \(6\sqrt5<40\) 得到。[原能量口径和阈值][energy] · [公开族的曲率能量][bubble]

平坦环面上 \(\widehat A(TX)=1\)，因此 \(\operatorname{ind}_{\mathbb C}D^+=\int_X\mathrm{ch}_2\)，对每种自旋结构均成立。线的积分为其通量的 Pfaffian，原五线依次为 \(0,0,3,0,0\)。\(\mathrm{ch}_2(B\otimes a)=\mathrm{ch}_2(a)+c_1(B)^2\)，因为 \(\mathrm{ch}_1(a)=0\) 且 \(\operatorname{rank}a=2\)。\(S^2=0\)，故保留三线的 \(+3\) 加上秩二块的 \(q\)，给 \(3-3=0\) 与 \(3+3=6\)。这是连续净指标，亦适用于基本表示的对偶与附加平坦线扭转。[物理手征约定][chirality] · [Atiyah–Singer 指标定理][as]

## 固定图、平坦角色与 55 项迹

半格顶点为 \(x_i\in\{0,1/2\}\)。每条标记边沿 \(e_1,\ldots,e_4,-\mathbf1\) 中的一步走一半。对坐标边，任一不动坐标模一取 \(0\) 或 \(1/2\)。对第五步边，任意坐标差模一取 \(0\) 或 \(1/2\)。在 \(p\) 处，每个坐标和每个不同坐标的差到这两个值的圆距离至少 \(1/11\)。每个所用整数协向量 \(dx^i\) 或 \(dx^i-dx^j\) 的 \(G_0^{-1}\) 范数为 \(\sqrt2\)。相应圆值函数是 \(\sqrt2\)-Lipschitz，给出 \(d_{G_0}(p,\text{半格图})\ge1/(11\sqrt2)\)。此界也覆盖反向边、端点和穿越周期边界的边。整张图是远离泡点的紧集。[原五步嵌入][paths] · [逐边有理证书][certificate]

公开族的平坦底为 \(\Theta\pm T\) 两张平移的极化平坦线，其中 \(T=(4,3,2,1)/5\)，极化形式 \(f=(0,1,-1,0,1,0)\)。极化同态给出互逆的两个酉角色，作为无序对可写为 \(\chi^{\pm1}(m)=\exp(\pm2\pi i f(T,m))\)，\(m\in\mathbb Z^4\)。例如，Appell–Humbert 乘子在 \(\tau_T^*L\otimes L^{-1}\) 上多出 \(\exp(\pi H(T,m))\)。去掉实部的全纯换标把它化为 \(\exp(\pi(H(T,m)-H(m,T)))\)，由 \(\operatorname{Im}H=-f\) 得此角色或其逆，取逆只交换两条平坦线。\(5f(T,e_i)=(-1,-1,4,-1)\)，故 \(\chi^{\pm1}(m)=\exp(\mp2\pi i\sum_i m_i/5)\)。这对角色有正好五阶。平移诱导基本群恒等，\(\sigma\) 又保持 \(\sum_i m_i\)，所以两支的底平坦和乐字符相同。[双对偶平坦分裂][bubble] · [Appell–Humbert 约定][ah] · [极化同态][milne]

取 \(P=(1,2,3,4,5)\)，\(Q_{ij}=(i,j,-i,-j)\) 对应坐标小面。原字为 \(P^k\) 和 \(P^kQ_{ij}\)，\(k=0,1,2,3,4,-3,-2,-1\)，略去空字。每个字在覆盖空间的位移为零，因而可缩。证书逐字列出位移、面积、五个八次单位根的指数与归一迹的分子。未缩放的五边形双倍面积六分量全为 1，半格上面积分母为 8，故 \(P\) 的指数为 \((1,3,4,1,7)\)。\(Q_{ij}\) 的指数由相应通量分量乘 2 得到，与串接后的面积相加相容。[55 项定义][readout] · [原八次单位根复算][paths] · [逐字证书][certificate]

对每个可缩字 \(w\)，原两短线和 \(B\) 的圈和乐等于同一个单位复数 \(b(w)\)。原因是平坦扭转在该字上取 1。三个保留项抵消后，归一迹差精确为
\[
 W_{t,\pm}(w)-W_{\rm ref}(w)
      =\frac{b(w)}{5}\bigl(\operatorname{tr} U_{t,\pm}(w)-2\bigr),
 \qquad U_{t,\pm}(w)=\operatorname{Hol}_{a_{t,\pm}}(w).
\]
秩二张量块的行列式和乐是 \(b(w)^2\)，因为 \(\det U_{t,\pm}(w)=1\)。对任意非整数趋整周相位序列，公开泡极限定理给一个子序列，在避开 \(p\) 的紧邻域内按规范光滑收敛。固定分段光滑路径上的平行输运由一阶线性方程给出，随联络光滑收敛而收敛。取闭路迹使基点的规范共轭消失。延拓到整个 \(X\) 的底平坦和乐在每个可缩字上为 \(I_2\)，即使所选收缩扫过 \(p\)。任取有限个这样的字，子序列极限的全部误差都为零。若某一支的有限集合最大误差沿非整数相位趋整周时不趋零，从违例序列再取上述子序列即矛盾。对两支均取小于 \(\eta/2\) 的误差窗口再求交，得到同一相位下两支到参考与彼此间所需的界。论证适用于图上任一预先给定的有限可缩闭路集，或避开 \(p\) 的任一有限可缩路径集。[平坦底与泡外光滑收敛][bubble] · [Uhlenbeck 紧致性][compact]

## 精度、非可缩圈和选相位

- **非可缩圈。** 对覆盖位移 \(m\ne0\) 的字，秩二极限迹是 \(2\cos(2\pi\sum_i m_i/5)\) 乘 \(b(w)\)。原两线在这类圈上的和乐还依赖相对平坦扭转。取半格的两段 \(e_1/2\) 组成的整周期，\(\kappa(e_1)=0\) 使原两线与 \(B\) 有同一圈和乐，而两支的极限归一迹到原值的距离为 \((2-2\cos(2\pi/5))/5=(5-\sqrt5)/10\)。两支之间则有相同的平坦角色极限，故彼此的迹差在任意给定的有限个固定图闭路上也趋于零。[原六阶平坦扭转][frame] · [五阶底角色][bubble]
- **零误差与无界字长。** 对这项替换，单个可缩字精确复制原迹当且仅当 \(U_{t,\pm}(w)=I_2\)，因为 \(SU(2)\) 元素的迹等于 2 只在单位元。全部 55 项的精确复制等价于 \(P\) 和六个 \(Q_{ij}\) 的七个秩二和乐同时为单位元。给出的证明是任意正误差的逼近，有限相位是否出现七个精确等式由本证据未决。若某个可缩字的秩二和乐本征角为 \(0<\theta\le\pi\)，取最小 \(n\ge1\) 使 \(n\theta\ge\pi/2\)，就有 \(n\theta\le3\pi/2\)，于是该字的第 \(n\) 次幂与原归一迹至少差 \(2/5\)。因此当容差小于 \(2/5\) 时，对无界字长的所有可缩字取统一误差界会要求所有这类和乐精确为单位元。
- **固定零点与实际正零点序列。** 若把 \(t\) 绑定到原首钟，取 \(t_n=\{\gamma_n[\arccos(1-724/1734)-\arccos(1-244/1734)]/(2\pi)\}\)，\(\gamma_n>0\) 按高度与重数编号。单相位 Haar 等分布确保每个 \(0<t_n<\epsilon\) 的正长邻弧含无穷多项，故可选共同的严格非整数正零点子序列，两支同时满足任给的正精度。固定某个预先指定的零点并绑定其相位时，需另验该相位的 Wilson 误差，本证明不给定编号或精度到编号的有效界。恰在整数相位，荷三 Serre 纤维没有这组光滑联络，泡外极限的光滑平坦延拓已经丢失秩二块的荷，所得总净指标回到 \(+3\)。等分布不排除密度零的实际零点正中整数。若首钟只用于指定参考帧，秩二块的连续相位也可独立选取，因为原参考的平坦扭转消失于可缩圈。[首钟例外集与实际零点量词][phase] · [泡极限][bubble] · [Ford–Zaharescu §1][zeros]
- **选择范围。** 两支用同一平移、同一中心连接和同一相位，选择是否施加坐标交换就改变净指标。这里把 \(E<82\) 当作上限，两支甚至有同一个精确能量 \(42+6\sqrt5\)。若额外指定能量精确等于原参考的 \(42\)，这两支会被排除。无源方程只给普通二次作用的驻点条件。极小性、其他作用、固定拓扑丛、各味荷的独立频谱或格点手征算子，都需要另列输入。[原常分裂类的能量极小性][energy] · [原 Wilson 加权作用与适用范围][frame]

## 复算

在公开下载包解压后的 replay 文件所在目录运行下列命令。使用 Python 3 标准库，保持断言启用。程序检查固定 Git 对象中七个来源文件的 SHA-256，再计算 55 行字数据、平移和反射的有限输入、平坦字符、原线的 Pfaffian 和二次能量。上文使用的荷三联络、泡外收敛和 Yang–Mills 恒等式来自解析论证。程序输出是有限数据的证书。

~~~sh
python3 -B ch39-source-free-holonomy-indices.py > /tmp/ch39-source-free-holonomy-indices.json
cmp /tmp/ch39-source-free-holonomy-indices.json ch39-source-free-holonomy-indices.json
python3 -B ch39-cyclic-serre-integer-phase-bubbling.py
~~~

本地 Python 3.12.13 的证书输出 SHA-256 为 \(\mathtt{0b6c8507ef15db22e22038865abb389edbb84621bcf8820e02de679a79d2426b}\)。[复算程序][replay] · [有限证书][certificate] · [Serre 有限复算][bubble-py]

[readout]: https://github.com/the-omega-institute/trureturing-experiments/blob/d94ab855c99fab8971faa754b5e2d63636e21bea/experiments/ch39-omega-research/replay/ch39-gauge-invariant-chiral-index.md
[paths]: https://github.com/the-omega-institute/trureturing-experiments/blob/d94ab855c99fab8971faa754b5e2d63636e21bea/experiments/ch39-omega-research/replay/ch39-five-step-orientation-loop.md
[frame]: https://github.com/the-omega-institute/trureturing-experiments/blob/d94ab855c99fab8971faa754b5e2d63636e21bea/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md
[energy]: https://github.com/the-omega-institute/trureturing-experiments/blob/d94ab855c99fab8971faa754b5e2d63636e21bea/experiments/ch39-omega-research/replay/ch39-yang-mills-flux-lift-gap.md
[bubble]: https://github.com/the-omega-institute/trureturing-experiments/blob/d94ab855c99fab8971faa754b5e2d63636e21bea/experiments/ch39-omega-research/replay/ch39-cyclic-serre-integer-phase-bubbling.md
[bubble-py]: https://github.com/the-omega-institute/trureturing-experiments/blob/d94ab855c99fab8971faa754b5e2d63636e21bea/experiments/ch39-omega-research/replay/ch39-cyclic-serre-integer-phase-bubbling.py
[phase]: https://github.com/the-omega-institute/trureturing-experiments/blob/d94ab855c99fab8971faa754b5e2d63636e21bea/experiments/ch39-omega-research/replay/ch39-cyclic-serre-phase-exception-set.md
[chirality]: https://github.com/the-omega-institute/trureturing-experiments/blob/d94ab855c99fab8971faa754b5e2d63636e21bea/experiments/ch39-omega-research/replay/ch39-metric-serre-three-charge-self-dual-bundle.md#4-原定向下的联络手征与作用
[ah]: https://doi.org/10.1007/978-3-662-06307-1
[milne]: https://www.jmilne.org/math/CourseNotes/AV.pdf
[uy]: https://doi.org/10.1002/cpa.3160390714
[compact]: https://doi.org/10.1007/BF01947060
[as]: https://annals.math.princeton.edu/1968/87-3/p07
[zeros]: https://doi.org/10.1515/crll.2005.2005.579.145
[replay]: ch39-source-free-holonomy-indices.py
[certificate]: ch39-source-free-holonomy-indices.json
