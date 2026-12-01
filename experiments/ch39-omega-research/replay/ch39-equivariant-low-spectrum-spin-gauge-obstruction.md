# 五循环低谱的自旋限制与原生规范阈值排除

固定五步度量 \(G_0\)、原短线超荷角色和给定的一圈场表。对每条覆盖原生五循环的光滑自对偶 \(SU(2)\) 联络，在任一内区正则相位、任一正共同 KK 标尺及任一共同固有时权重下，16 种自旋中有 **14 种在整条短线角色圆上排除三耦合交点**。其余两种写作 \(\sigma=(0,0,a,a)\)，其中 \(a=0,1/2\)。令 \(d=x-y\bmod1\) 为原双钟的短线角，并以 \(\|h\|_{\mathbb T}=\operatorname{dist}(h,\mathbb Z)\) 表示到整数的距离。交点必须满足

\[
 \|d+a\|_{\mathbb T}<\frac{2097}{125000}
 \quad\text{或}\quad
 \|3d+a\|_{\mathbb T}<\frac{2097}{125000},
 \qquad \frac{2097}{125000}=0.016776.
\]

对每种余下的自旋，严格排除区的原双钟 Haar 测度至少为 \(11801/12500=94.408\%\)。同时排除全部自旋的严格排除区至少有 \(5551/6250=88.816\%\)。这两个数也给按重数编号的实际正黎曼零点的排除下自然密度。余弧内是否存在交点仍待定。[固定谱约定][collision] · [共同阈值证书][window] · [原双钟等分布][haar]

## 1. 几何、自旋与协变平方

取 \(X=\mathbb R^4/\mathbb Z^4\)，周期均为一。五步为 \(v_i=e_i\)（\(1\le i\le4\)）及 \(v_5=-\sum_{i=1}^4v_i\)。原生生成元 \(R\) 循环这五个步长，且保持取向及 \(G_0=I-\boldsymbol1\boldsymbol1^{\mathsf T}/5\)。对偶范数为

\[
 \|\xi\|_*^2=\sum_{i=1}^4\xi_i^2+\Big(\sum_{i=1}^4\xi_i\Big)^2.
\]

等变假设给出覆盖 \(R\) 的保酉、保联络丛同构。原生五点 Serre 族在所有 \(0<t<1\) 上满足这一假设。四点取值给一维扩张类空间，原生五循环保持它，通过给子线与商线选取互逆的提升可消去扩张类的权，因为 \(2\) 在模 \(5\) 下可逆。稳定丛上固定行列式的 Hermitian–Einstein 联络由唯一性保持这个提升。[全内相位稳定性][phase] · [等变提升][lift]

平直环面上的周期自旋给平凡的负手征旋量丛 \(S_0^-\)，复秩二。物理自旋结构 \(\sigma\in\{0,1/2\}^4\) 为两根旋量共同乘平坦符号线 \(F_\sigma\)。本模型的某表示带额外角色 \(F_{qd e}\)，其中 \(e=e^3-e^4\)。先把物理自旋折入标量扭转 \(\theta=\sigma+qd e\)。物理自对偶使负手征的 Clifford 曲率项为零，而底度量的标量曲率为零。故其平方算子为

\[
 D^+D^-=\mathbf 1_{S_0^-}\otimes\nabla_\theta^*\nabla_\theta
 \quad\text{于 } S_0^-\otimes E\otimes F_\theta .
\]

周期自旋上的 \(R\) 可由作用于常旋量的 Spin 提升实现。旋转后，物理自旋符号和超荷角分别作拉回，两者的总角色变为 \((R^k)^*\theta\)。因而可以在两个标量扭转间比较秩二的协变谱。这个比较允许旋转搬运至另一种物理自旋。两个正谱自旋重数仍计入规范热迹。以下 \(\lambda_1(E\otimes F_\theta)\) 是秩二协变平方的最低本征值，含可能的零值，\(s=\lambda_1/(4\pi^2)\)。此处的纯谱结论也适用于可约联络。[物理手征、角色及量纲][collision]

## 2. 两个低模的标量能量

以体积概率测度 \(d\mu=dV/\operatorname{vol}(X)\) 归一化。设 \(u\) 是在 \(E\otimes F_\theta\) 上的单位低本征截面。旋转得 \(v\) 在 \(E\otimes F_{\theta'}\) 上，\(\theta'=(R^k)^*\theta\)，其 \(L^2(d\mu)\) 范数及平方本征值与 \(u\) 相同。记 \(B=\|u\|_\infty=\|v\|_\infty\)。Kato 热半群支配及 Cauchy–Schwarz 给任一 \(T>0\)

\[
 B\le e^{Ts/2}\left(\sum_{n\in\mathbb Z^4}e^{-T\|n\|_*^2}\right)^{1/2}.
\]

具体地，\(u=e^{Ts/2}e^{-T\nabla_\theta^*\nabla_\theta/(8\pi^2)}u\)。取点态范数后以同时间的周期标量热核作用于 \(|u|\)。该热核的每行 \(L^2(d\mu)\) 范数平方是归一化时间 \(T\) 的对角热核，由 Fourier 求和给出上式，无需乘味秩。复算使用原阈值证书的动量壳重数及立方体尾界。取 \(T=3\) 且 \(s\le1/3000\) 给 \(B^2<1.053\)。取 \(T=6\) 给

| \(s\) 上界 | \(B^2\) 严格上界 |
| ---: | ---: |
| \(1/3000\) | \(1.002126\) |
| \(1/3560\) | \(1.001810\) |

热证书保留 \(\|n\|_\infty\le8\) 的全部格点。省略的第 \(j\) 壳重数至多 \(80j^3\)，其能量至少 \(j^2\)。从 \(j=9\) 起用相邻上界项的几何比控制正尾，取 \(T=3,6\) 两处均小于 \(10^{-90}\)。[Kato 型支配][kato] · [格和算法][window] · [本篇复算][replay]

令 \(f=\langle u,v\rangle\)（内积对第一变量共轭线性），\(w=u\wedge v\)。因为 \(\det E\) 有平行单位截面，\(f,w\) 分别落在角色 \(\theta'-\theta\)、\(\theta'+\theta\) 的标量线上。秩二纤维的 Gram 恒等式给

\[
 |f|^2+|w|^2=|u|^2|v|^2,\qquad
 \|f\|_2^2+\|w\|_2^2\ge 2B^2-B^4.
\]

第二式来自积分 \((B^2-|u|^2)(B^2-|v|^2)\ge0\)。对任一实正交切向量 \(X\)，\((\nabla_X f,\nabla_X w)\) 是
\((\langle\nabla_Xu,v\rangle,\nabla_Xu\wedge v)\) 与
\((\langle u,\nabla_Xv\rangle,u\wedge\nabla_Xv)\) 的和。
Gram 恒等式给两项的范数分别为 \(|\nabla_Xu||v|\) 与 \(|u||\nabla_Xv|\)。对联合 \(L^2\) 范数作一次三角不等式，并代入 \(\|\nabla_\theta u\|_2=\|\nabla_{\theta'}v\|_2=2\pi\sqrt s\)，得

\[
 (2\pi)^{-2}(\|\nabla f\|_2^2+\|\nabla w\|_2^2)\le4B^2s.
\]

因此若 \(g_\pm^2=\min_{n\in\mathbb Z^4}\|n+\theta'\pm\theta\|_*^2\) 为标量的最低归一化平方动量，则

\[
 g_-^2\|f\|_2^2+g_+^2\|w\|_2^2\le4B^2s,\qquad
 \min(g_-^2,g_+^2)\le\frac{4s}{2-B^2}.
 \tag{1}
\]

这里 \(B^2<2\)，且零标量间隙也可直接代入 (1)。若分别对两个导数应用三角不等式，得到各自的上界 \(4B^2s\)。只用各自上界和 \(T=3\) 已能得出下一节的两个 \(0.054,0.027\) 门槛。联合导数的估计把第二个门槛继续收紧。

## 3. 五步角色筛出两种自旋

把角色写成五个步值 \(h_i=\theta(v_i)\bmod1\)。它们的和为零模一。对任一标量角色 \(\beta\)，倒格范数的最小值等于所有 \(\sum_i b_i^2\) 中的最小值，其中 \(b_i\equiv\beta(v_i)\bmod1\) 且 \(\sum_i b_i=0\) 为实等式。理由是前四个 \(b_i\) 任取实提升之后，第五个必为其和的相反数。特别地，每个步的圆距离都至多相应的 \(g\)。

取 \(k=1\)。由 (1) 与 \(s\le1/3000\)，至少一组和或差的 \(g<0.054\)。相邻五步因此满足同一个全局符号 \(\epsilon\in\{1,-1\}\)，使 \(\|h_{i+1}-\epsilon h_i\|_{\mathbb T}<0.054\)。步 \(5,1,2\) 不读短线角，各只取 \(0,1/2\)。这些半整角色在反号下固定，相邻的半整角色距离只可能是零或 \(1/2\)。沿 \(5\to1\to2\) 得到三个相同的锚值 \(b\)。步 3、4 各与一端锚值相邻，分别可写成 \(b+\delta_3,b+\delta_4\bmod1\)，其中 \(|\delta_i|<0.054\)。闭合条件给 \(5b+\delta_3+\delta_4\in\mathbb Z\)。因 \(|\delta_3+\delta_4|<0.108<1/2\)，只能有 \(b=0\)。又 \(h_3+h_4=\sigma_3+\sigma_4\bmod1\)，故 \(\sigma_3=\sigma_4=a\) 且 \(\sigma_1=\sigma_2=0\)。

独立的有理复核直接枚举 16 个半整自旋和 \(k=1\) 的两种符号。对每组，以五步各自的最短圆距离平方和下界有闭合约束的真间隙。对 \(qd\) 取整圈，在所有半整切点分段，再精确比较二次式的驻点和端点。两种余下自旋各有最小值零，其他 14 种的这一放松下界在整圈至少为 \(1/8\)。因此两种自旋的限制也可由这个独立的标量计算推出。[有理掩码复算][replay]

现在令 \(z=qd+a\bmod1\)。在五步上 \(\theta=(0,0,z,-z,0)\)，而 \((R^2)^*\theta=(z,-z,0,0,0)\)。两种标量角色各有两对互反的非零候选分量，令 \(r=\|z\|_{\mathbb T}\)。逐坐标给出下界 \(4r^2\)，每对取相反的最短提升可达到该值并使五步实和为零。即使 \(r=1/2\) 的提升有并列，也可成对选取。故 \(g_-^2=g_+^2=4r^2\)。由 (1) 得

\[
 r^2\le\frac{s}{2-B^2}.
\]

于是对于任一 \(q\) 及任一物理自旋结构，谱假设 \(s\le1/3000\) 强制 \(\sigma=(0,0,a,a)\) 且 \(r<0.01828\)，蕴含所求的 \(r<0.027\)。较低的 \(s\le1/3560\) 强制同一自旋条件和 \(r<0.016776\)。证明只依赖秩二、平行行列式、五步等距等变性及负手征协变平方，对曲率大小及内相位离碰撞端点的距离均无额外要求。[常数与五步平衡提升复算][replay]

## 4. 一圈交点只需排查两个负权塔

沿用同一低能基线 \(J_0=-40.58190070119\ldots\) 和投影

\[
 J=\frac{23}{6}(A_1-A_2)-\frac{109}{15}(A_2-A_3),\qquad A_i=4\pi/g_i^2 .
\]

场表为 \(Q,U,D,L,E\) 五塔及投影为零的中性塔。味基本与对偶通过 \(SU(2)\) 平行交替式识别。五塔的 \(q=(1,-4,2,-3,6)\) 及 \(c=(-12,134/15,88/15,-88/15,46/15)\)。令 \(P=268/15\) 为负权绝对值之和，亦为正权之和。用无量纲固有时 \(\tau\)、全热迹 \(K_a\) 及共同权重 \(0\le H(\tau)\le1\)，

\[
 F(\tau)=\sum_a c_a K_a(\tau),\qquad
 J=J_0-\frac1{4\pi}\int_0^\infty H(\tau)F(\tau)\,\frac{d\tau}{\tau}.
\]

应用到给定的内区正则荷三场表时，负手征热迹是正谱塔的热迹。零本征截面将是 \(E\otimes F_\theta\) 的平行截面，迫使 \(SU(2)\) 曲率既在一条线上为零又无迹，从而处处为零，与荷三不相容。对其他保持同一场表的不可约背景，平行截面同样为空。若考虑额外负手征零模，以下积分上界使用完整的 \(K_a\)，正权的零模允许其积分贡献为负无穷。处方若另行删去零模并改变低能基线，则需要相应的新匹配。[原热迹、场表及边界][window]

短时照用原证书的绕数抵消。保留全部五塔使零绕数项由 \(\sum c_a=0\) 精确消去，故 \(\int_0^T |F|\,d\tau/\tau\le2P S(T)\)，其中 \(S(T)\) 是原证书的绕数和。长时只取单侧上界

\[
 -F(\tau)\le 12K_Q(\tau)+\frac{88}{15}K_L(\tau).
\]

设 \(Q,L\) 的最低平方谱都至少为 \(s_*>0\)。对 \(\tau\ge T\)，每个有关热迹至多 \(L(T)e^{-(\tau-T)s_*}\)，其中 \(L(T)=4\sum_ne^{-T\|n\|_*^2}\)。秩四系数含两重负手征自旋。积分得到

\[
 J\le J_0+\frac{P}{4\pi}\left(2S(T)+L(T)e^{T s_*}E_1(T s_*)\right).
\]

在原分割 \(T=15/4\)，复算 \(s_*=1/3000\) 给 \(J<-0.99202\)，而 \(s_*=1/3560\) 仍给 \(J<-0.01491\)。因此 \(J\ge0\) 强制 \(Q,L\) 中至少一个 \(s<1/3560\)。物理固有时转成 \(\tau\) 后，任一正共同 \(M_{\rm KK}\) 的窗仍属于上述权重类。三支相等必有 \(J=0\)。将第 3 节应用于 \(q_Q=1\) 或 \(q_L=-3\)，并利用 \(a=-a\bmod1\)，得开篇结论。另在 \(d=0\bmod1\)，五个角色完全相同，\(J=J_0\)，所以这一个圆周点也受排除。[绕数估计及长时积分][window] · [单侧常数复算][replay]

## 5. 原双钟与实际零点的排除面积

设 \(\vartheta_D=\arccos(1-D/1734)\)，原钟为

\[
 (x,y)=\frac{\gamma}{2\pi}
 \big(\vartheta_{724}-\vartheta_{244},\ \vartheta_{804}-\vartheta_{244}\big)
 \bmod\mathbb Z^2 .
\]

短线拉回给 \(d=x-y\)。对任意等变背景应用本文判据时，沿用这个给定的外部超荷角。映射 \((x,y)\mapsto d\) 是整环面的满射同态，故 \(d\) 的推前 Haar 测度是归一化圆长。固定 \(a\) 及 \(\rho=0.016776\)，\(Q\) 的一条弧半宽 \(\rho\)，圆心 \(a\)。\(L\) 的三条弧半宽 \(\rho/3\)，\(a=0\) 时圆心 \(0,1/3,2/3\)，\(a=1/2\) 时为 \(1/6,1/2,5/6\)。同心的 \(L\) 弧在 \(Q\) 弧内，其余互不相交。每种自旋的余弧并长为 \(2\rho+4\rho/3=699/12500\)。两个自旋的余弧也互不相交，因为跨组中心最近相距 \(1/6>2\rho\)。故全部余弧并长 \(699/6250\)。其补集给严格排除区的准确证书面积，述及实际全部排除集合时是下界。条件 \(0<x<1\) 排掉的首钟单线及这些弧的原像边界都具有 Haar 测度零。[原短线角][short] · [有理圆弧并长][replay]

对真实正零点 \(\gamma_n\)，使用原双钟按解析重数的无条件 Haar 等分布。来源逐个验证非平凡整数混合频率，使用 Landau 公式与 Ford–Zaharescu 右偏移计数控制，再由 Weyl 判据得到二维结论。复算核对三相位的非整有理迹及虚二次域两两互异的判据。面积集合的边界为空测集，故排除证书集合的编号自然密度等于其 Haar 面积。首钟恰为整数的编号密度为零。限制到内区正则编号仍得同一密度下界，也允许自旋随编号选择而使用 \(88.816\%\) 的共同下界。[实际正零点的逐字符证明][haar]

## 6. 复算与适用范围

在 replay 目录用 Python 3.12.13、python-flint 0.9.0 执行下列命令。它以 SHA-256 固定本地来源，复用 ad85f436e 的角色与格谱及原阈值证书的权重、绕数和、热迹和指数积分，独立核对 16 个自旋掩码、两个旋转标量间隙的步值和实提升条件、双钟算术与圆弧并长。数值证书使用 Arb 单线程 192 位，掩码和弧长使用精确有理数。[复算脚本][replay]

~~~sh
python3 -B ch39-equivariant-low-spectrum-spin-gauge-obstruction.py
~~~

实际退出码为 0，标准错误为空。标准输出如下。

~~~text
polarization f(T,e_i)=(-1,-1,4,-1)/5; P gives j=1 up to inverse
Actual endpoint charged gap = 7/40
Q,L gaps >= 1/3000: J < -0.99202
Q,L gaps >= 1/3560: J < -0.01491
s <= 1/3000: B^2 < 1.002126, phase radius < 0.018280
s <= 1/3560: B^2 < 1.001810, phase radius < 0.016776
k=1 masks: 0000, 0011; rejected relaxed squared gaps >= 1/8
k=2: both scalar gap squares equal 4 dist(z,Z)^2
source clocks: (244,724,804), d=x-y; Q,L charges: (1,-3)
Haar necessary arcs: 699/12500 per surviving spin; 699/6250 for either
Haar excluded: 11801/12500 per surviving spin; 5551/6250 for both
~~~

规范推论适用于指定未破缺规范零模、共同固有时匹配及持有原场表的联络。原第 39 章关于规范阈值与希格斯、相互作用手征三代、汤川混合与质子、洛伦兹引力与暗能量的四问依旧开放，同一主联络无事后拟合的验收仍为 \(0/4\)。[《量子计算的几何直觉》§33.9.4][book] · [《Omega 统一》§15.3][omega]

[collision]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad85f436e6163e9114f81b4718ff6107db6871c0/experiments/ch39-omega-research/replay/ch39-instantonic-collision-twist-spectrum.md
[window]: ch39-uniform-collision-gauge-window-on-interior.md
[phase]: ch39-cyclic-serre-phase-exception-set.md
[lift]: https://github.com/the-omega-institute/trureturing-experiments/blob/7aff911026e0e166b42fb40425eb4f3a5f622bec/experiments/ch39-omega-research/replay/ch39-cyclic-serre-family-characters-and-ckm.md
[short]: https://github.com/the-omega-institute/trureturing-experiments/blob/33d7380518bf00d384d59afd3a896b5348af5751/experiments/ch39-omega-research/replay/ch39-hypercharge-from-native-short-flavor-line.md
[haar]: https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-six-magnetic-box-frequency.md#逐字符的零点平均
[kato]: https://doi.org/10.4310/jdg/1214435380 "Hess–Schrader–Uhlenbrock, JDG 15 (1980), 27–37"
[book]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q1-action-and-ew
[replay]: ch39-equivariant-low-spectrum-spin-gauge-obstruction.py
