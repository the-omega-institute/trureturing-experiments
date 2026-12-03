# 格外 BPST 泡改变 \(SU(5)\) 联络的连续手征指标

在公开实验提交 d94ab855c99fab8971faa754b5e2d63636e21bea 的五步平坦四环面上，固定正三调和通量联络和任一张有限半格。每个 \(\delta>0\) 都有两份光滑 \(SU(5)\) 联络，带平行的行列式平凡化，与原联络逐条格边有完全相同的平行输运，能量 \(E<82\)，规范协变的 Yang–Mills 方程残量 \(\mathcal J<\delta\)。两份联络的基本表示连续 Dirac 净指标分别为 \(2,4\)。这给出删除平行五线分裂假设后的反例，连基于 55 条 Wilson 字的零误差观测也无法分辨。单泡能量极限为 \(42+2\sqrt5\)。[固定公开实验](https://github.com/the-omega-institute/trureturing-experiments/blob/d94ab855c99fab8971faa754b5e2d63636e21bea/experiments/ch39-omega-research/replay/ch39-gauge-invariant-chiral-index.md)

## 度量、测度和参考联络

取 \(X=\mathbb R^4/\mathbb Z^4\)，取向为 \(dx^1\wedge dx^2\wedge dx^3\wedge dx^4\)，度量 \(G_0=I-J/5\)，其中 \(J\) 为全一矩阵。采用基本表示上的反厄米曲率 \(F_A=dA+A\wedge A\)，反厄米内积 \(-\operatorname{tr}(UV)\) 和二形式范数 \(|F|^2=\sum_{\mu<\nu}|F_{\mu\nu}|^2\)。迹不除以秩，二次能量不乘 \(1/2\)。设 \(\mathcal F_A=iF_A/(2\pi)\)，在厄米矩阵上用 \(\operatorname{tr}(UV)\)。公开实验使用单位 Haar 测度 \(dx\)。其曲率能量与在一般联络上的协变残量为
\[
 E(A)=\int_X|\mathcal F_A|^2_{G_0}\,dx,\qquad
 \mathcal J(A)=\|D_A^*\mathcal F_A\|_{L^2(dx)} .
\]
这里 \(D_A^*=-*_{G_0}D_A*_{G_0}\) 作用于二形式。两个测度相差一个常数，故更换测度不改变形式伴随算子。在平行分裂下此范数恰是原逐线 Maxwell 残量的平方和开根号。由 \(\det G_0=1/5\) 得
\[
 \begin{aligned}
 dx&=\sqrt5\,dV_{G_0},\\
 E(A)&=\frac{\sqrt5}{(2\pi)^2}\int_X|F_A|^2_{G_0}\,dV_{G_0},\\
 \mathcal J(A)&=\frac{5^{1/4}}{2\pi}\|D_A^*F_A\|_{L^2(dV_{G_0})}.
 \end{aligned}
\]
使用同一测度时，物理曲率的平方能量与源范数分别是归一值的 \((2\pi)^2\) 倍和 \(2\pi\) 倍。若把物理范数改用全缩并 \(\sum_{\mu,\nu}\)，平方能量还需乘二。

在 \(12,13,14,23,24,34\) 顺序下令 \(S=(1,0,0,0,0,0)\)、\(L=(0,1,-1,1,-1,3)\)。参考曲率的五条实归一分量分别为 \(S,L,-S-L,S,-S\)，总和为零。固定原行列式的平行平凡化和原平坦角色。逆度量 \(G_0^{-1}=I+J\) 给二形式二次型
\[
 Q(f)=\sum_{i<j}f_{ij}^2+\sum_i\left(\sum_j f_{ij}\right)^2,
 \qquad f_{ji}=-f_{ij}.
\]
五项能量为 \(3,15,18,3,3\)，五项 Pfaffian 为 \(0,0,3,0,0\)。于是 \(E(A_0)=42\)、\(I(A_0)=3\) 且 \(D_{A_0}^*F_{A_0}=0\)。原半格阈值 \(82\) 来自常曲率分裂提升。[五步背景和通量](https://github.com/the-omega-institute/trureturing-experiments/blob/d94ab855c99fab8971faa754b5e2d63636e21bea/experiments/ch39-omega-research/replay/ch39-five-step-orientation-loop.md) · [原分裂能隙](https://github.com/the-omega-institute/trureturing-experiments/blob/d94ab855c99fab8971faa754b5e2d63636e21bea/experiments/ch39-omega-research/replay/ch39-yang-mills-flux-lift-gap.md)

## 格边保持和光滑粘接

设 \(\Gamma\) 是有限格边及其端点的并。它闭且内部为空。取一点 \(p\notin\Gamma\) 和半径 \(4\rho\) 的闭球，要求其与 \(\Gamma\) 不交且小于注入半径。固定度量平坦，故可在球中使用正向正交欧氏坐标 \(y\)，写 \(r=|y|\)。任意有限多个不同的中心都可用充分小的公共 \(\rho\) 取得互不相交的闭球。证书另外为原半格验证了八个具体有理中心。半格的轴向边有三个固定的半整数坐标，第五步的边则有半整数的 \(x^1-x^2\) 模一，足以检验八个球与整张格的距离。

在球内选与平行五线分裂相容的行列式为一的酉框，并取径向规范。每条线的势可写成 \(A_h=\iota_y F_{A_0}/2\)，分量与 \(y\) 线性。该势与原局部势有相同曲率，所以两者之差在球内是恰当一形式。作用于五条线的规范可选总相位为零。令 \(b(r/\rho)A_h\) 替代局部参考势，其中 \(b\) 光滑，\(0\le b\le1\)，在 \(r\le3\rho\) 为零，在 \(r\ge4\rho\) 为一。此截断保持同一底丛并在小球内产生一段零联络区域。球外继续使用原参考联络。

把 \(y\) 识别为四元数 \(q=y^0+y^1\mathbf i+y^2\mathbf j+y^3\mathbf k\)。在内球框中写
\[
 g(q)=q/r,\qquad \theta=g^{-1}dg,\qquad
 f_\lambda(r)=\frac{r^2}{r^2+\lambda^2},\qquad
 A_{\rm in}=\widehat f\,\theta,\qquad
 \widehat f=1+\chi(r/\rho)(f_\lambda-1),
\]
其中 \(\chi\) 光滑，\(0\le\chi\le1\)，在 \(r\le\rho\) 为一，在 \(r\ge2\rho\) 为零。由 \(f_\lambda\theta=\operatorname{Im}(\bar q\,dq)/(r^2+\lambda^2)\)，势在中心光滑。内图取 \(r<5\rho/2\)，外图取 \(r>2\rho\) 并延伸到球外。在重叠环带用 \(g\) 嵌入为 \(\operatorname{diag}(g,I_3)\) 的过渡，约定 \(A_{\rm in}=g^{-1}A_{\rm out}g+g^{-1}dg\)。内图此时为纯规范，外图此时为零，正好相容。把 \(q\) 预先作一次定向反射可得另一符号。两种过渡矩阵都在 \(SU(5)\)，原行列式的平行平凡化延伸到内图。

该构造给出球外丛和联络的指定同一化。全格边位于同一化区域，故在原顶点框中每条边的输运矩阵逐项相等。逆边、跨周期边及任意基于这些边的 Wilson 字也相等。即使另行规定了固定的格算子，只要其输入只有这些格边数据，格算子也完全相同。

## 球面度数和连续指标

取 \(SU(2)\) 的单位四元数方向 \((\mathbf i,\mathbf j,\mathbf k)\) 定向，\(g=q/r\) 的度数为 \(+1\)。采用向外法向在前的球面取向。在单位元处 \(\theta=\mathbf i\,d y^1+\mathbf j\,d y^2+\mathbf k\,d y^3\) 限制到球面，\(\operatorname{tr}(\theta^3)\) 是球面体积形式的 \(-12\) 倍。左平移保持两者，所以球面积分为 \(-24\pi^2\)。对内图的径向势，Maurer–Cartan 等式给
\[
 F=\widehat f'\,dr\wedge\theta+(\widehat f^2-\widehat f)\theta\wedge\theta,\qquad
 \operatorname{tr}(F\wedge F)
 =2\widehat f'(\widehat f^2-\widehat f)\,dr\wedge\operatorname{tr}(\theta^3).
\]
径向积分的系数由端值 \(0,1\) 给出 \(2(1/3-1/2)=-1/3\)，所以球内积分是 \(8\pi^2\)。于是对于这里指定的框变换方向，度数 \(+1\) 给 \(\int\operatorname{ch}_2=-1\)，球坐标反射后变为 \(+1\)。背景截断仍在同一丛上，保留原 \(\int\operatorname{ch}_2=3\)。在加泡之前整个内图曲率为零，因此加泡的陈特征增量恰是上述球内积分乘 \(-1/(8\pi^2)\)。这里 \(c_1=0\)，故 \(c_2\) 的增量与 \(\operatorname{ch}_2\) 的增量反号。

平坦四环面上 \(\widehat A(TX)=1\)。采用原实验的 \(D^+:S^+\otimes E\to S^-\otimes E\)，任意自旋结构下 \(I=\operatorname{ind}D^+=\int_X\operatorname{ch}_2(E)\)。因此两个指标是 \(2,4\)。在泡核，两个不同曲率系数沿不对易的四元数单位方向，有非零矩阵交换子。任何平行五线分裂都会使所有曲率系数在同一纤维中对角化，因此这两份联络确实没有这种分裂。改变指标所需的丛变化局限在球面粘接，若事先固定全局拓扑丛，指标即由陈类固定。[Atiyah–Singer 指标定理](https://doi.org/10.2307/1970715)

## 两个截断壳的残量与能量

以下 \(\partial^j\) 指正交坐标的普通导数。\(O\) 常数依赖固定的光滑截断函数、度量、矩阵内积与参考曲率，独立于 \(0<\lambda\le\rho\le1\)。两处截断壳之间的零联络区域将它们的能量与残量贡献分开，两个截断场的交叉项为零。

在背景壳 \(3\rho\le r\le4\rho\)，局部势线性，\(\partial^j b(r/\rho)=O(\rho^{-j})\) 对 \(j=0,1,2\) 成立，所以 \(|\partial^j(b A_h)|=O(\rho^{1-j})\)。该势逐线对角，楔积二次项与协变散度的交换子均消失。背景曲率为 \(O(1)\)，散度为 \(O(\rho^{-1})\)。截去背景核心和改变外壳造成的总能量误差为 \(O(\rho^4)\)。壳体积为 \(O(\rho^4)\)，故散度的 \(L^2\) 范数为 \(O(\rho)\)。

在泡壳 \(\rho\le r\le2\rho\) 用消去纯规范的框计算。在此框中势为
\[
 a=-\chi(r/\rho)\frac{\lambda^2}{r^2+\lambda^2}\,dg\,g^{-1}.
\]
\(dg\,g^{-1}\) 具有齐次度 \(-1\) 的光滑系数，其 \(j\) 阶导数为 \(O(r^{-1-j})\)。令 \(c=\lambda^2/(r^2+\lambda^2)\)，则
\[
 c'=-\frac{2\lambda^2r}{(r^2+\lambda^2)^2},\qquad
 c''=-\frac{2\lambda^2}{(r^2+\lambda^2)^2}
       +\frac{8\lambda^2r^2}{(r^2+\lambda^2)^3}.
\]
于是 \(|c|,|c'|,|c''|\) 分别至多为 \(\lambda^2/r^2,\,2\lambda^2/r^3,\,10\lambda^2/r^4\)。径向函数的直角坐标 Hessian 还含 \(c'/r\)，同样属于 \(O(\lambda^2/r^4)\)。用乘积法则得到
\[
 |a|=O(\lambda^2\rho^{-3}),\qquad
 |\partial a|=O(\lambda^2\rho^{-4}),\qquad
 |\partial^2a|=O(\lambda^2\rho^{-5}).
\]
令 \(F=da+a\wedge a\)。协变余微分的分量为 \((D_a^* F)_j=-\sum_i(\partial_iF_{ij}+[a_i,F_{ij}])\)。包括二次和三次项后，
\[
 \begin{aligned}
 |F|&=O(\lambda^2\rho^{-4}+\lambda^4\rho^{-6}),\\
 |D_a^*F|&=O(\lambda^2\rho^{-5}+\lambda^4\rho^{-7}+\lambda^6\rho^{-9}).
 \end{aligned}
\]
泡核是精确自对偶或反自对偶 BPST，因 Bianchi 恒等式有 \(D_A^*F_A=0\)。球外的调和参考联络也满足该方程。泡壳的体积平方根给 \(L^2\) 范数一个 \(O(\rho^2)\) 因子，因此
\[
 \mathcal J(A)=O\!\left(\rho+\frac{\lambda^2}{\rho^3}
                         +\frac{\lambda^4}{\rho^5}
                         +\frac{\lambda^6}{\rho^7}\right).
\]
取 \(\lambda=\rho^2\) 即得 \(O(\rho)\)。同样的平方积分给泡壳能量
\[
 O\!\left((\lambda/\rho)^4+(\lambda/\rho)^6+(\lambda/\rho)^8\right).
\]

在泡核，取正向正交余标架 \((dr,e^1,e^2,e^3)\) 使 \(\theta=\sum_i T_i e^i/r\)，其中 \(T_i=\mathbf i,\mathbf j,\mathbf k\) 在基本表示中的平方皆为 \(-I_2\)。各曲率分量是 \(2\lambda^2/(r^2+\lambda^2)^2\) 乘 \(T_i(dr\wedge e^i-e^j\wedge e^k)\)，\((i,j,k)\) 循环取值。这个符号给反自对偶，符合前面的负指标。反射给自对偶，密度相同。按负迹和 \(i/(2\pi)\) 归一，乘欧氏球面面积 \(2\pi^2r^3\)，所得径向能量为
\[
 \frac{24\lambda^4 r^3}{(r^2+\lambda^2)^4}\,dr.
\]
以 \(t=r^2/\lambda^2\) 代换，整数和有理系数积分变为 \(\int 12t/(1+t)^4\,dt\)，全积分为 \(2\)。从半径 \(\rho\) 向外的原 BPST 尾积分为 \(2\epsilon^4(3+\epsilon^2)/(1+\epsilon^2)^3\le6\epsilon^4\)，其中 \(\epsilon=\lambda/\rho\)。截断泡能量与 \(2\) 的差由尾积分与壳能量控制。乘 Haar 因子并加回背景后，
\[
 E(A)=42+2\sqrt5+
 O\!\left(\rho^4+(\lambda/\rho)^4+(\lambda/\rho)^6+(\lambda/\rho)^8\right).
\]
取 \(\lambda=\rho^2\) 即为 \(42+2\sqrt5+O(\rho^4)\)。以 \(dV_{G_0}\) 和未归一曲率计算时，每个泡的极限增量为 \(8\pi^2\)。[BPST 原论文](https://doi.org/10.1016/0370-2693(75)90163-X)

固定泡心 \(p\) 时，Haar 能量测度弱收敛到 \(|\mathcal F_{A_0}|^2dx+2\sqrt5\,\delta_p\)。对任意连续检验函数，泡能量积分与该泡总能量乘检验函数在 \(p\) 处的值之差，由球上检验函数的振幅乘有界的泡能量控制。原背景能量测度的改变量在总变差下为 \(O(\rho^4)\)。同理，带定向的 \(\operatorname{ch}_2\) 密度弱收敛到原密度加 \(\sigma\,\delta_p\)，其中 \(\sigma=\pm1\) 是指标增量。这里用到 \(|\operatorname{tr}(F\wedge F)|\le |F|^2\,dV_{G_0}\) 和球内陈特征积分的精确值。与此相对，平方残量测度的总质量为 \(O(\rho^2)\)，故趋于零。

## 多泡保证和适用边界

固定 \(k\) 个不交球，令 \(\sigma_a\) 为第 \(a\) 个泡的指标增量。能量逐球相加，残量的平方范数逐球相加，指标也逐球相加。取公共 \(\rho\) 和 \(\lambda=\rho^2\) 时
\[
 I=3+\sum_{a=1}^k\sigma_a,\qquad
 E=42+2\sqrt5\,k+O(k\rho^4),\qquad
 \mathcal J=O(\sqrt{k}\rho).
\]
恰用 \(k\) 泡时可实现 \(3-k,3-k+2,\ldots,3+k\)。允许至多 \(k\) 泡时可实现区间 \([3-k,3+k]\) 的每个整数。因为 \(20/9<\sqrt5<9/4\)，八泡极限小于 \(78\)，九泡极限大于 \(82\)，与泡符号无关。故在 \(E<82\) 且残量任意小的要求下，保证覆盖 \([-5,11]\) 的全部整数。这个保证是对指定构造的充分范围，九泡比较只约束该小尺度极限。

若要在一般 \(SU(5)\) 联络中恢复原来的指标唯一性，还缺一个能约束格外第二陈荷的条件及其核验，例如由模型独立给出一个能排除单位泡浓缩的尺度一致曲率控制。此反例使用固定平坦度量、可变全局丛、基本表示的连续 Dirac 指标与标准迹的协变残量。有限参数下这里给出残量上界，指标区间只列出保证可达的值。精确无源解、全局能量最优、单侧零模个数和原物理作用量的选态均需各自的证据。

## 同已公开瞬子及 Berry 实验的关系

- 原逐边细管结果在平凡分裂丛上可将能量逼近零，并给连续指标零。原 Maxwell 补充结果在临界 \(L^{3/2}\) 也可使残量趋零。这里保留的是 \(L^2\) 控制，拓扑增量来自球面 \(SU(2)\) 过渡。[逐边细管](https://github.com/the-omega-institute/trureturing-experiments/blob/d94ab855c99fab8971faa754b5e2d63636e21bea/experiments/ch39-omega-research/replay/ch39-smooth-holonomy-small-energy.md) · [原 Maxwell 检验](https://github.com/the-omega-institute/trureturing-experiments/blob/d94ab855c99fab8971faa754b5e2d63636e21bea/experiments/ch39-omega-research/replay/ch39-near-maxwell-chiral-index.md)
- 全环面的 \(SU(3)\) 瞬子及秩五自对偶替代在预先给定的荷三扇区得到精确自对偶联络及手征核，未要求复现原整张格边。循环 Serre 结果跟踪指定荷三精确解族在整周相位的浓缩，得到原点总失荷三，未确定重标度后的泡数。这里在指定格外位置显式插入可独立选符号的单位荷核，保留原调和背景和格边。[原生 \(SU(3)\) 瞬子](https://github.com/the-omega-institute/trureturing-experiments/blob/d94ab855c99fab8971faa754b5e2d63636e21bea/experiments/ch39-omega-research/replay/ch39-native-nonabelian-instanton-three-modes.md) · [秩五替代](https://github.com/the-omega-institute/trureturing-experiments/blob/d94ab855c99fab8971faa754b5e2d63636e21bea/experiments/ch39-omega-research/replay/ch39-rank-five-self-dual-stable-replacement.md) · [Serre 浓缩](https://github.com/the-omega-institute/trureturing-experiments/blob/d94ab855c99fab8971faa754b5e2d63636e21bea/experiments/ch39-omega-research/replay/ch39-cyclic-serre-integer-phase-bubbling.md)
- 四带四元数 Berry 工作已显式写出重言丛的单位荷 BPST 曲率，并检验指定 Berry 投影进入无源 Einstein–Yang–Mills 的障碍。有限程 Bloch 工作约束非零第一陈周期的 Fourier 支持。本构造用通常的 \(SU(5)\) 联络与相对粘接，既无需指定有限带投影，也未推导有限程 Berry 实现或耦合 Einstein 方程。[四带 Berry 障碍](https://github.com/the-omega-institute/trureturing-experiments/blob/d94ab855c99fab8971faa754b5e2d63636e21bea/experiments/ch39-omega-research/replay/ch39-quaternionic-four-band-flat-yang-mills-obstruction.md) · [有限程 Berry 障碍](https://github.com/the-omega-institute/trureturing-experiments/blob/d94ab855c99fab8971faa754b5e2d63636e21bea/experiments/ch39-omega-research/replay/ch39-finite-range-berry-curvature-fourier-obstruction.md)

## 有理复算

在本目录运行以下命令，标准输出与同目录的 JSON 对照。

~~~sh
python3 -IB ch39-off-graph-instanton-certificate.py
~~~

程序独立复算度量与参考通量、八个有理中心、四元数迹与曲率密度系数、径向原函数、截断估计的幂次、八泡阈值及指标集合。连续构造、光滑性及 \(O\) 估计由前面的书面推导给出。程序不计算 \(O\) 常数对应的具体残量阈值。
