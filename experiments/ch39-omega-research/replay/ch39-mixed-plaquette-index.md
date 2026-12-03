# 四素数基点的互补方环与连续净手征指标

在物理取向的原四环面上，固定一个光滑酉秩五联络。在同一基点测六个实 Wilson 迹，即每对互补小方环按两种相对方向拼接的迹。用已知的曲率与一阶协变导数上界控制方环偏差，并对基点求积。若总误差严格小于半个指标单位，取最近整数即可恢复连续 \(\operatorname{ind}D^+\)。公式直接作用在原秩五纤维上，适用于不可约联络。下文是书面证明，有限数值另有精确整数与 Arb 复算。

## 取向、规范和读数

沿用 \(X=\mathbb R^4/\mathbb Z^4\)、\(G=I_4-J_4/5\)、\(dx=dx_1\,dx_2\,dx_3\,dx_4\) 的物理取向与单位 Haar 测度。正手征号按 \(D^+\colon S^+\otimes E\to S^-\otimes E\) 及该取向。取 \(\nabla=d+A\)、\(F=dA+A\wedge A=\sum_{i<j}F_{ij}\,dx_i\wedge dx_j\) 反厄米，\(c_1=[i\,\operatorname{tr}F/(2\pi)]\)。环面切丛平凡，指标定理与 Chern–Weil 给
\[
\operatorname{ind}D^+=\int_X\operatorname{ch}_2(E)
=-\frac1{8\pi^2}\int_X\operatorname{tr}(F\wedge F)
=\int_X q(x)\,dx ,
\quad
q(x)=-\frac1{4\pi^2}
 \operatorname{tr}(F_{12}F_{34}-F_{13}F_{24}+F_{14}F_{23}).
\]
三对互补面的符号为 \(+,-,+\)。交换两个二形式因子保持楔积号，取迹后也保持矩阵乘积的值，因此 \(F\wedge F\) 给两份同值项。这里积分的是坐标体积形式的系数，归一化里无需再乘 \(\sqrt{\det G}\)。自旋结构与平坦扭转不改变此指标。[指标定理][as] · [原五步与通量][original]

令 \(U_{ij}(x,h)\) 为从 \(x\) 沿 \(+i,+j,-i,-j\) 走边长 \(h\) 的平行输运，\(0<h\le1/2\)。线性作用右因子先作用。\(U_{ij}^*\) 是反向方环的输运。记 \(B_{ij}=-(U_{ij}-U_{ij}^*)/(2h^2)\)，定义
\[
Q_h(x)=-\frac{1}{16\pi^2 h^4}
 \sum_{(ij,kl,\sigma)}\sigma\,\operatorname{tr}
   [(U_{ij}-U_{ij}^*)(U_{kl}-U_{kl}^*)] ,
\quad(ij,kl,\sigma)=(12,34,+1),(13,24,-1),(14,23,+1).
\]
同一对中的两个方环必须有共同基点，平移时两者一起移动。换规范在该纤维对所有输运作同一酉共轭。相乘后取迹给实数，且
\[
\operatorname{tr}[(U-U^*)(V-V^*)]=2\operatorname{Re}\{\operatorname{tr}(UV)-\operatorname{tr}(UV^*)\}.
\]
因此只需六个实迹。以上采用普通迹。若读数取 \(\operatorname{tr}/5\)，代回时乘五。此式实现的是常见格点场强 \(F\wedge F\) 的单角方环近似及其误差控制。指标取整的对象是给定光滑联络的连续 Dirac 算子。[格点拓扑荷与 Dirac 指标的先行文献][adams]

原 55 个字为半格五步闭路 \(P\) 的七个幂以及 \(P^k Q_{ab}\) 的 48 项，其中 \(Q_{ab}\) 是单个半格坐标方环。它们读取固定尺度的复迹，旧正三结论使用平行五线分裂及能量条件。本读数读取两个互补坐标方环在**同一纤维内**的配对，不使用 \(P\)、参考曲率匹配、线标签或重建完整格边。单面谱无法替代配对。例如取 \(H=\operatorname{diag}(1,-1,0,0,0)\)，两套恒定反厄米曲率 \(-2\pi i H(dx^{12}\pm dx^{34})\) 可由整通量线丛构造，所有单面输运的谱相同，指标分别是 \(+2,-2\)。在 \(12,34\) 的混合项中，\(\operatorname{tr}[(U-U^*)(V-V^*)]\) 分别为 \(-8\sin^2(2\pi h^2)\) 与 \(+8\sin^2(2\pi h^2)\)。[原 55 个字及误差判据][old] · [旧迹在较大联络类的无源反例][alias]

## 小面误差与取整

算子范数均取各纤维的 Hermitian 范数。设
\[
K=\max_{i<j}\|F_{ij}\|_{\infty,\mathrm{op}},\qquad
D=\max_{a,i<j}\|\nabla_a F_{ij}\|_{\infty,\mathrm{op}},
\]
或使用已独立验证的上界。指标读数所需的是**坐标分量**的这些界。协变导数在端同态丛上，坐标轴及其二重向量平行。可逐面把 \(K,D\) 换成该面的界和两条轴方向的导数界。

在方形的仿射提升中令 \((s,t)\in[0,h]^2\)。从 \(x\) 沿底边的 \(i\) 方向再沿 \(j\) 方向平行输运起始标架。该规范有 \(A_j=0,\ A_i(s,0)=0\)，并且 \(\widetilde F_{ij}=-\partial_t A_i\)。回路只剩顶边从 \(s=h\) 回 \(s=0\) 的输运。重新参数化 \(u=h-s\)，输运 \(W\) 满足
\[
W'(u)=C(u)W(u),\qquad C(u)=A_i(h-u,h)=-\int_0^h\widetilde F_{ij}(h-u,t)\,dt,\qquad W(0)=I.
\]
覆盖图上的构造也适用于穿过周期接缝的方形。矩阵 \(\widetilde F\) 是带回 \(E_x\) 的曲率。沿实际选取的两段路径积分协变导数得
\(\|\widetilde F(s,t)-F_{ij}(x)\|\le sD_i+tD_j\)，其中 \(D_i=\|\nabla_i F_{ij}\|_\infty\) 等。面积平均误差至多 \(h(D_i+D_j)/2\le Dh\)。

\(C\) 反厄米且 \(\|C(u)\|\le hK\)。由酉性，\(\|W(u)-I\|\le uhK\)。在积分方程中插回这一界给
\[
\left\|U_{ij}-I-\int_0^h C(u)\,du\right\|\le \frac{K^2h^4}{2}.
\]
这个余项保留有序输运中的全部非对易项。一次积分的符号是 \(-h^2F_{ij}(x)\) 到首阶。取反厄米部分是算子范数收缩，故
\[
\|B_{ij}\|\le K,\qquad \|B_{ij}-F_{ij}(x)\|\le Dh+\tfrac12K^2h^2 .
\]
用两项乘积差展开和 \(|\operatorname{tr}(MN)|\le5\|M\|\|N\|\)，令 \(C_5=15/(4\pi^2)\)，得
\[
  |Q_h(x)-q(x)|\le b_h=C_5(2KD h+K^3h^2).
\]
例如令 \(b>0\) 为留给方环的预算，以下任一正边长足够
\[
h\le \min\left\{\frac12,\frac{b}{4C_5KD},\sqrt{\frac{b}{2C_5 K^3}}\right\}.
\]
分母为零的项省去。也可直接检验 \(b_h\le b\)。

若实际送入公式的矩阵 \(\widehat U_{ij}\) 在共同纤维规范下满足 \(\|\widehat U_{ij}-U_{ij}\|\le\epsilon\)，其反厄米读数误差至多 \(v=\epsilon/h^2\)。允许测得的 \(\widehat U_{ij}\) 非酉，以它的伴随代入。对六个误差用乘积展开给
\[
  |\widehat Q_h-Q_h|\le d_{\rm obs}=C_5(2Kv+v^2).
\]
给定预算 \(d>0\)，充分的原矩阵精度为
\(\epsilon\le h^2(\sqrt{K^2+d/C_5}-K)\)。
若仪器直接给六个实迹，且每个普通迹误差至多 \(\eta\)，则可用 \(d_{\rm obs}=6\eta/(8\pi^2 h^4)\)。采用不同精度时把六项绝对误差相加。数值舍入误差也计入读数预算。

给定基点 \(x_n\)，若 \(e_N\) 严格控制 \(|N^{-1}\sum_n q(x_n)-\int q|\)（允许用非严格上界），则
\[
\left|\frac1N\sum_n\widehat Q_h(x_n)-\operatorname{ind}D^+\right|\le b_h+d_{\rm obs}+e_N .
\]
右端 \(<1/2\) 时有唯一最近整数。这一验证不需要对目标指数做拟合。若使用预先指定的子样本，\(N\) 在此式中取实际样本数。

## 实际零点求积及固定场条件

按高度与解析重数编号实际正 ζ 零点 \(\frac12+i\gamma_n\)。以原素数顺序 \(p=(2,3,5,7)\) 取 \(x_{n,j}=\{\gamma_n\log p_j/(2\pi)\}\)。对非零 \(m\in\mathbb Z^4\)，唯一分解给 \(r=\prod p_j^{m_j}\ne1\)。取 \(y=\max(r,r^{-1})>1\)。RH 给零点在临界线上，Landau 的固定 \(y\) 公式给（\(r<1\) 时取共轭）
\[
\sum_{0<\gamma_n\le T}\exp(2\pi i m\cdot x_n)
=-\frac{\Lambda(y)}{2\pi\sqrt y}T+O_y(\log T).
\]
\(N(T)\sim T\log T/(2\pi)\)。固定非零频率的归一化和是 \(O_m(1/\log T)\)，\(\Lambda(y)=0\) 时为 \(O_m(1/T)\)。编号截断可少取一个同高度重数块，误差不超过 \(O(\log T)/N(T)\)，由单位高度区间计数界所得。Weyl 判据给 \(x_n\) 的 Haar 极限。有限 Fourier 多项式的求积可逐频相加并继承固定频率的界。一般光滑 \(q\) 可用三角多项式一致逼近得收敛，这一步未给统一的高度速率。[冻结 RH][rh] · [Landau 原式][landau] · [归一化与分布][ford] · [原基点及弧钟非共振][primes]

对一般场也可给有限、可核对的求积上界。每个坐标导数满足 \(|\partial_a q|\le L=2C_5KD\)，因为 \(\partial_a\operatorname{tr}(MN)=\operatorname{tr}((\nabla_a M)N+M\nabla_a N)\)。且 \(\|q\|_\infty\le C_5K^2\)。等分各轴为 \(J\) 段，以各小盒的中心代表该盒。周期坐标 \(\ell^1\) 距离至多 \(2/J\)。若 \(f_\ell\) 为样本落入盒 \(\ell\) 的比例，则
\[
e_N\le \frac{4L}{J}+C_5K^2\sum_{\ell=1}^{J^4}|f_\ell-J^{-4}|.
\]
第一项来自样本与 Haar 积分各换一次盒中心。对不确定的盒归属可取所有可能计数的上界。固定 \(J\) 的频数距离趋于零，再取任意大的 \(J\)，得到收敛。有共用 \(K,D\) 的联络类时，同一个盒界同时控制该类中的求积。若保留固定且边界零测、有正 Haar 面积的**原双弧钟窗**，所钉联合 Haar 证明同样给保留子样本的各盒频数极限。按素数相位另外筛选则应使用该筛选后的基点测度。[双钟和四素数的联合证明][primes]

同一次平均始终测同一个场。允许在改变 \(N\) 后重选一个整批共用的场，只要给出共同的 \(K,D\) 与对应误差预算。若每枚零点另取联络，即使各场的 \(K,D\) 一致有界，交替读取指数 \(+3,-3\) 的两个恒定背景就可使平均趋零。对固定有限基点集和有限多个 \(h\)，全部方环的边是有限图。已发表的细管构造能在平凡丛上复制该图的逐边输运，因而也复制所有这些混合迹，并可使积分能量任意小。由此，仅凭积分能量及有限 Wilson 观测无法保证指标唯一。上述误差界的已知点态控制和共同场量词各有实际用途。[原有限图构造及其假设][tubes]

## 整数指标与 Arb 回放

取 \(h=1/256\) 和首八枚实际正零点，无弧钟筛选。证书沿用已发表的二进有理夹逼程序，每枚检查临界带计重计数和 Hardy \(Z\) 两端异号，四个素数相位由这些夹逼区间给出。以下复算都作用于秩五矩阵。基准背景也允许原平坦扭转，因为这里的闭路在覆盖空间封闭，标量平坦输运会抵消。[原参考常曲率][original] · [原实际零点夹逼][primes]

- **原 \(+3\) 场。** 以周归一通量为 \((S,L,-S-L,S,-S)\)，\(S=dx^{12}\)、\(L=dx^{13}-dx^{14}+dx^{23}-dx^{24}+3dx^{34}\)。曲率为 \(-2\pi i\) 乘通量。整数 Pfaffian 为 \((0,0,3,0,0)\)。每个方环沿正方向的输运是 \(\exp(2\pi i h^2 f_{ij})\)。本例 \(D=0\)，Haar 求积误差严格为零。
- **不同指标的非对易场。** 为检验估计器，把 \(S\) 改为 \(-S\) 给有相同秩与平凡行列式的 \(-3\) 丛。其两条相同短线构成 \(L_{-S}\otimes\mathbb C^2\)。在该二维块加常值 \(\mathfrak{su}(2)\) 势 \(a(i\sigma_x\,dx_1+i\sigma_y\,dx_2+i\sigma_x\,dx_3+i\sigma_z\,dx_4)\)，\(a=1/2\)。在线 \(L_L\) 与末线分别加 \(-2\pi i\beta\) 及 \(+2\pi i\beta\)，其中
  \[
  \beta=\alpha\left[\sin(2\pi x_1)dx_2-\sin(2\pi x_2)dx_1+
                 \sin(2\pi x_3)dx_4-\sin(2\pi x_4)dx_3\right],\qquad \alpha=1/100.
  \]
  都是全局联络扰动，指标由同一丛的整数 Pfaffian 给出 \(-3\)。实测用的二维块输运以四个矩阵指数乘得 \(e^{hB_j}e^{hB_i}e^{-hB_j}e^{-hB_i}\) 并乘中心相位，其中 \(B_i=a i\sigma_{k_i}\)。其互补平面 \(12,34\) 的曲率交换子有绝对值 \(1/2\) 的矩阵元，回放验证相应方环交换子的一个矩阵元绝对值大于 \(10^{-11}\)。二维块无共同平行线。全秩五场有平行子块，回放不假定整个秩五不可约。

取 \(\tau=2\pi\)。两例统一使用 \(K\le3\tau+2\tau^2\alpha+2a^2\)、\(D\le\tau^3\alpha+4a^3\)，原场取 \(a=\alpha=0\)。标量扰动的每个面分量由该面两项余弦给出，一次坐标微分只作用其中一项。二维块中 \(\|B_i\|=a\)，曲率的新增部分是 \([B_i,B_j]\)，协变导数的新增部分是 \([B_\ell,[B_i,B_j]]\)。非恒定例令 \(b=\tau\alpha(\cos(2\pi x_1)+\cos(2\pi x_2))\)，\(c=\tau\alpha(\cos(2\pi x_3)+\cos(2\pi x_4))\)。迹乘积直接给 \(q=-3+3b-c+2bc\)。二维块的互补曲率乘积均迹零，其中心通量仅在 \(12\) 面。\(b,c,bc\) 的 Haar 积分均为零，有限四相位求积误差直接用该多项式区间求值。边积分也有闭式，例如 \(12\) 面的 \(\beta\) 通量为 \(\alpha h\sum_{j=1,2}[\sin(2\pi(x_j+h))-\sin(2\pi x_j)]\)。[原正、负通量配置][original]

| 固定场 | 八点观测器均值（约） | 小面偏差上界 | 求积误差上界 | 若每个方环矩阵误差 \(\le10^{-8}\)，其贡献上界 | 总误差上界 | 恢复指标 |
|---|---:|---:|---:|---:|---:|---:|
| 原常曲率 | \(2.999999954041\) | \(0.038829\) | \(0\) | \(0.009388\) | \(0.048217\) | \(+3\) |
| 四相位非恒定非对易 | \(-3.082628715056\) | \(0.225533\) | \(0.082882\) | \(0.010030\) | \(0.318445\) | \(-3\) |

数表的误差列为向上取整的显示界，精确上界在证书中。非对易例首枚零点的交换子矩阵元绝对值约 \(1.1641480\times10^{-10}\)。两例都对混合实迹做了跨子块的酉共轭检验。误差预算中的矩阵误差是允许值，表中均值用解析输运的 Arb 区间计算。[复算](ch39-mixed-plaquette-index.py) · [证书](ch39-mixed-plaquette-index.json)

将本页、复算脚本及两份所钉 Python 输入放在同一目录，用 Python 3.12、python-flint 0.9.0 运行 \(\texttt{python3 -B ch39-mixed-plaquette-index.py}\)。输出应与 JSON 逐字相同。复算检查输入 SHA-256、两份固定源码的原通量一致性、整数 Pfaffian、实际零点计数、六个迹的两种计算、共轭不变性、算子范数误差预算及整数取整。Arb 回放验证有限计算。一般曲率估计与求积是上面的书面证明，所依赖的 RH 是已冻结结果。

## 第二问的证据范围

- **点态曲率帽与完整格边。** 已发表判据在统一顶点对齐下比较完整格边与参考场，推出丛同构。原五线参考在各轴五等分、边误差 \(0.001\) 和所列曲率帽下恢复 \(+3\)。本法输出连续净指标，输入是互补方环迹、点态曲率和导数控制及求积误差。每个基点的代数读数较少，所需边长和测量精度由其自身的误差界决定。[曲率帽结果][cap]
- **有限能量密度带宽。** 已发表结果在原加权作用 \(\le1290\)、曲率能量密度带宽 \(0,1,2\) 和完整边矩阵误差 \(0.001\) 下，分别用每轴 \(6,11,15\) 等分推出一般 \(SU(5)\) 的 \(+3\)。其中从标量带宽得到点态曲率帽。标量能量密度的带宽界本身未给本法使用的协变导数上界。这里无带宽前提，非恒定例的有限 Fourier 密度只用于精确核对该例的求积。[有限谱结果][band]
- **秩五规范替代。** 现有同度量的不可约自对偶 \(SU(5)\) 场，用普通 Yang–Mills 作用并指定荷三扇区，得全平坦扭转的 \((3,0)\)。本读数对其中任一固定光滑场也适用，给定误差输入后只恢复差 \(\dim\ker D^+-\dim\ker D^-\)。该存在证明没有提供此处需要的数值 \(K,D\) 或实例小方环值。[自对偶秩五替代][sd]
- **原四问。** 本实验给第二问的连续、净手征部分一个可复算的正测试。仍需从同一个十九点贝伦德壳微观作用非拟合地选择光滑场及荷三扇区，给出可控正则性和格边到连续输运的关系，证明物理格点 Weyl 核与该指标对应并排除额外镜像对。四问共同作用的验收仍是 \(0/4\)。这里实际零点负责基点求积。原壳几何及 Omega 算术的使用范围保留在所钉来源与其冻结 RH 中。[原四问][q2] · [原壳弧钟及素数角色][primes]

[as]: https://doi.org/10.2307/1970715
[adams]: https://arxiv.org/abs/hep-lat/0001014
[original]: https://github.com/the-omega-institute/trureturing-experiments/blob/bfc3b5d0f9a99511f3d22607331223d3b1291ea7/experiments/ch39-omega-research/replay/ch39-five-step-orientation-loop.md
[old]: https://github.com/the-omega-institute/trureturing-experiments/blob/d94ab855c99fab8971faa754b5e2d63636e21bea/experiments/ch39-omega-research/replay/ch39-gauge-invariant-chiral-index.md
[alias]: https://github.com/the-omega-institute/trureturing-experiments/blob/768d48ac4c41b0403f76c720b05a631c7ef27734/experiments/ch39-omega-research/replay/ch39-source-free-holonomy-indices.md
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[landau]: https://doi.org/10.1007/BF01456808
[ford]: https://arxiv.org/pdf/math/0405459v2
[primes]: https://github.com/the-omega-institute/trureturing-experiments/blob/bd4072f14f6fd51117275c4dbe25102885d89871/experiments/ch39-omega-research/replay/ch39-prime-basepoint-chiral.md
[tubes]: https://github.com/the-omega-institute/trureturing-experiments/blob/d94ab855c99fab8971faa754b5e2d63636e21bea/experiments/ch39-omega-research/replay/ch39-smooth-holonomy-small-energy.md
[cap]: https://github.com/the-omega-institute/trureturing-experiments/blob/34ce527434e039c3f82de6319c0d80cea1b4ac30/experiments/ch39-omega-research/replay/ch39-curvature-cap-link-index.md
[band]: https://github.com/the-omega-institute/trureturing-experiments/blob/08afa4543debf983936602f15c3f1785f3dd86a8/experiments/ch39-omega-research/replay/ch39-finite-spectrum-chiral-resolution.md
[sd]: https://github.com/the-omega-institute/trureturing-experiments/blob/cfc31480cb7aab2183365d2d85ef049765ab4830/experiments/ch39-omega-research/replay/ch39-rank-five-self-dual-stable-replacement.md
[q2]: https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
