# 周期自旋中央角弧的五座 Dirac 塔一圈排除

在原度量的标记四环面上，对每个联络等变的光滑自对偶 \(SU(2)\) 背景、每个共同 KK 标尺和每个共同的可测固有时权重 \(0\le w\le 1\)，周期自旋 \(\sigma=0\) 下的固定五塔在 \(|d|\le 1/12\) 满足

\[
 \Delta J<28.237172,\qquad J<-11.822 .
\]

因此源文 1 TeV 边际输入盒中的三支耦合无一圈交点。该闭弧包含 \(|d|\le0.027\)，中央 \(d=0\) 时 \(\Delta J=0\) 精确成立。估计对未扭转谱隙一致，包括未扭转谱隙为零的背景。对计入零质量矢量型 Dirac 对的完整五塔，同一证明还排除 \(\operatorname{dist}(3d,\mathbb Z)\ge1/400\) 的所有周期自旋角，严格界为 \(\Delta J<40.035777\)。合并后，完整五塔的这一周期自旋截面只余 \(d=\pm1/3\) 周围半宽 \(1/1200\) 的两条开弧。原高能窗内，这两条弧也落入另一组投影的严格排除范围。[三分之一周的两段闭弧](ch39-periodic-spin-one-third-high-window-exclusion.md) [短时证书][heat] · [谱与计数约定][spectrum] · [1 TeV 输入盒][boundary] · [区间复算](ch39-periodic-spin-common-light-tower-cancellation.py)

## 1. 几何、谱和一圈投影

取 \(X=\mathbb R^4/\mathbb Z^4\)、\(G_0=I-\mathbf1\mathbf1^{\mathsf T}/5\)，体积 \(V=1/\sqrt5\)，倒格矩阵 \(G_0^{-1}=I+\mathbf1\mathbf1^{\mathsf T}\)。标记步为 \(v_1,\ldots,v_4\)（四个标准基向量）及 \(v_5=-\sum_{i=1}^4v_i\)。五步轮换 \(R v_i=v_{i+1}\)（下标模五）保持度量，因为 \(G_0(v_i,v_j)=\delta_{ij}-1/5\)。背景的等变性指 \(R\) 有保持 \(SU(2)\) 联络的酉提升。这使 \(R^2\) 的拉回在扭转前后给出等距的协变能量。记丛为 \(\mathcal E\)，平坦线为 \(F_\theta\)，其特征标按 \(\theta\in\mathbb R^4/\mathbb Z^4\) 记，并设 \(e=(0,0,1,-1)\)、\(\theta_a=q_a d e\)。五种荷按 \(Q,U,D,L,E\) 排列为 \((1,-4,2,-3,6)\)，共同角 \(d\) 以一周为周期。 [五步标记与等变提升](ch39-cyclic-fixed-fiber-charge-congruence.md) · [固定五塔][spectrum]

在源文取向下，Weitzenböck 公式在负手征上消去自对偶曲率项。周期自旋的负手征旋量平行而有复维二。因此

\[
 H_\theta=(D^-_\theta)^*D^-_\theta
 = I_2\otimes\nabla_\theta^*\nabla_\theta,\qquad
 E_k(\theta)=\frac{\lambda_k(H_\theta)}{4\pi^2}=\frac{m_k^2}{M_{\rm KK}^2},
 \qquad K_\theta(\tau)=\sum_{k\ge1}e^{-\tau E_k(\theta)}.
\]

升序编号含重数及零值，故已计两重负手征自旋。每个正特征值的负手征模与它的正手征伙伴合为一个四维 Dirac 多重态。基本与对偶味表示由 \(SU(2)\) 的平行体积形式等同。正手征净指标不随平坦扭转改变，完整净手征家族的 \(b_i\) 在三支上等量，因而在下述投影中为零。对 \(d\ne0\) 的中央弧，第 3 节将排除所有负手征零模。 [手征、单位和层计数][spectrum]

按 GUT 归一写 \(A_i=4\pi/g_i^2\)、\(b_{12}=109/15\)、\(b_{23}=23/6\)，并令

\[
 \begin{aligned}
 J&=b_{23}(A_1-A_2)-b_{12}(A_2-A_3),\\
 \Delta J&=-\frac1{4\pi}\int_0^\infty
             w(\tau)\sum_a c_aK_{\theta_a}(\tau)\,\frac{d\tau}{\tau}.
 \end{aligned}
\]

五种 Dirac 指标 \(b_i^a=(4/3)T_i(a)\) 投影为
\((c_Q,c_U,c_D,c_L,c_E)=(-180,134,88,-88,46)/15\)。
令 \(P=\sum_{c_a>0}c_a=268/15=\sum_{c_a<0}|c_a|\)。同一固有时窗口在任意共同标尺下给同一个 \(w(\tau)\) 作用于五种表示。定义先在热迹内作投影，\(\sum c_a=0\) 也使关闭和乐的共同参考谱严格抵消。三线交点要求 \(J=J_0+\Delta J=0\)。在 1 TeV 中心输入，\(-J_0\in(40.58190070,40.58190071)\)。边际盒用 \(g=(0.467453\pm0.000027,\ 0.63811\pm0.00003,\ 1.0583\pm0.0030)\)。\(-J_0\) 在第一、三支取低端、第二支取高端时最小，其值大于 \(40.06000838\)。 [全塔符号与归一化][heat] · [边际盒来源][boundary]

## 2. 在时间 3 截开的紫外项和长时谱尾

在普适覆盖上用 Kato 半群支配比较协变热核与同度量标量高斯热核。作用于复秩四，其第 \(m\in\mathbb Z^4\) 个绕数迹系数满足

\[
 |h_m(\tau)|
 \le\frac{4\pi^2}{\sqrt5\,\tau^2}e^{-c_m/\tau},
 \qquad c_m=\pi^2 m^{\mathsf T}G_0m .
\]

平坦扭转只给每项乘甲板角色，\(m=0\) 与扭转无关，在五塔投影中消去。其余项的角色系数模至多 \(2P\)。从 \(0\) 到 \(3\) 逐项积分正上界得到

\[
 |\Delta J_{\tau<3}|\le \frac{2P}{4\pi} S(3),
 \qquad
 S(T)=\frac{4\pi^2}{\sqrt5}
     \sum_{m\ne0}\frac{(1+c_m/T)e^{-c_m/T}}{c_m^2}.
\]

同一热核支配对迹给 \(K_\theta(\tau)\le4\Theta(\tau)\)，其中
\(\Theta(\tau)=\sum_{n\in\mathbb Z^4}\exp[-\tau(|n|^2+(\sum_i n_i)^2)]\)。
固定证书按二次型计重数，枚举 \([-8,8]^4\)，在外壳半径 \(k\ge9\) 用重数上界 \(80k^3\)。绕数与倒格分别用 \(m^{\mathsf T}G_0m\ge |m|^2/5\) 和 \(n^{\mathsf T}G_0^{-1}n\ge|n|^2\) 控制遗漏壳，首项后的比值由 \(k=9\) 的比值上界。由此 \(S(3)<0.991544\) 且 \(4\Theta(3)<4.2\)。 [固定绕数与格和证书][heat] · [固定复算][heat-py]

按第 1 节的计数 \(5e^{-3E_5}\le K_\theta(3)<4.2\)，故所有表示和所有这些光滑背景均有

\[
 E_5>\frac{\log(5/4.2)}{3}>0.055 .
\]

对 \(\tau\ge3\)，从第 5 项起的迹至多 \(4.2e^{-(\tau-3)0.055}\)。取 \(\Delta J\) 的上界时，尾中只需保留 \(c_a<0\) 的 \(Q,L\)。于是其贡献至多

\[
  \frac{P}{4\pi}\,4.2e^{3(0.055)}E_1(3(0.055))<9.740318,
  \qquad E_1(x)=\int_x^\infty e^{-t}\frac{dt}{t}.
\]

紫外界为 \(2.819524\)。两步都逐背景成立，使用的常数与曲率、拓扑荷及最低质量无关。对中央弧的非零 \(d\)，以及第 5 节的外角条件，负系数塔都具有正隙。因而上界适用于任意共同时间权重。在外角有正系数的精确零模时，若 \(w\) 延伸到无穷且投影的长时积分发散，它只可能趋向 \(-\infty\)。有限物理时间窗的积分始终有限。 [区间复算](ch39-periodic-spin-common-light-tower-cancellation.py)

## 3. 五步轮换给扭转质量下界

令 \(z\in\mathbb R\)，\(\rho(z)=\operatorname{dist}(z,\mathbb Z)\)。用概率体积 \(d\mu=dV/V\) 归一化 \(L^2\) 范数，写 \(\mathcal D_\theta=(2\pi)^{-1}\nabla_\theta\) 和 \(\mathcal L_\theta=\mathcal D_\theta^*\mathcal D_\theta\)。在复秩二的 \(\mathcal E\otimes F_{ze}\) 取单位最低本征截面 \(u\)，本征值 \(s=E_1(ze)\)。施加 \(R^2\) 拉回及等变提升得到另一单位截面 \(v\)，本征值同为 \(s\)。角色在五个标记步上分别是 \((0,0,z,-z,0)\) 和 \((z,-z,0,0,0)\)。

协变半群在时间 2 受标量半群支配。后者的 \(L^2(d\mu)\) 到点值范数平方为时间 4 的对角热核 \(\Theta(4)\)，所以

\[
 |u|^2,\ |v|^2\le B^2=e^{4s}\Theta(4),\qquad \Theta(4)<1.007 .
\]

两角色相加或相减后都恰有四个坐标为 \(\pm z\)，另一个为零。把倒格向量看成五个和为零的坐标，范数平方是五个坐标的平方和，整数动量移位为 \((n_1,\ldots,n_4,-\sum_i n_i)\)。因此和、差两条平坦标量线的最低归一能量都至少为 \(4\rho(z)^2\)。厄米内积 \(f=\langle u,v\rangle\) 是差角色上的截面，外积 \(g=u\wedge v\) 经平行行列式识别为和角色上的截面。两者各满足

\[
 \|\mathcal D f\|_2,\ \|\mathcal D g\|_2
 \le \|v\|_\infty\|\mathcal D u\|_2
       +\|u\|_\infty\|\mathcal D v\|_2
 \le2B\sqrt{s}.
\]

这里每处 \(\mathcal D\) 取所在丛的归一化联络。复秩二的 Gram 恒等式与 \((B^2-|u|^2)(B^2-|v|^2)\ge0\) 给

\[
 \|f\|_2^2+\|g\|_2^2
 =\int_X |u|^2|v|^2\,d\mu\ge 2B^2-B^4.
\]

用标量线谱隙分别测试 \(f,g\) 并相加，得到 \(4\rho(z)^2(2B^2-B^4)\le8B^2s\)，即 \(s\ge (1-B^2/2)\rho(z)^2\)。若 \(s\le1/25\)，则 \(1-e^{4/25}(1.007)/2>(63/100)^2\)。若 \(s>1/25\)，质量本身大于 \(1/5\)。所以对全部谱序号

\[
 \sqrt{E_k(ze)}\ge \min\{1/5,\ 0.63\,\rho(z)\}.
\]

在 \(|d|\le0.027\)，五荷都有 \(|q_a d|\le0.162\)，故每塔得到 \(\sqrt{E_k(\theta_a)}\ge 0.63|q_a d|\)。以上推导从扭转后的本征截面出发，对未扭转质量没有正下界前提。 [倒格与手征算子][spectrum] · [常数复算](ch39-periodic-spin-common-light-tower-cancellation.py)

## 4. 中央弧的四个低层成对积分

基本味表示有平行反酉算子 \(j\)，局部写成标准交替矩阵乘复共轭，且与 \(SU(2)\) 结构群交换。它连同线丛的共轭给出 \(ze\) 与 \(-ze\) 等谱的反酉识别。可在各塔用 \(|q_a|\) 代替 \(q_a\)。同一 Sobolev 定义域上，两角色的 \(D^-\) 相差算子范数为 \(2\pi\|\delta\|_*\) 的 Clifford 乘子，\(\delta\) 为角色的实提升之差。对 \(\|D^-u\|_2\) 的三角不等式应用升序奇异值的 min–max，再交换角色，得到

\[
 \big|\sqrt{E_k(qde)}-\sqrt{E_k(pde)}\big|
 \le \sqrt2\,\big||q|-|p|\big|\,|d|
\]

对每个 \(k\) 同时成立，且 \(\|e\|_*=\sqrt2\)。另一种用法是把角色先以整数移位和反号折到 \([0,1/2]\)，此时质量差至多 \(\sqrt2|\rho(qd)-\rho(pd)|\)。两种估计都直接作用于升序谱，简并处也适用。 [固定源的奇异值比较][spectrum]

对固定 \(k\le4\)，以源为负 \(c\) 的表示、目标为正 \(c\) 的表示作以下配对。行入量减出量给原 \(c_a\)。

| 源与目标 | 系数 | \(\big||q|-|p|\big|/|q|\) |
| --- | ---: | ---: |
| \(Q\to D\) | \(88/15\) | \(1\) |
| \(Q\to U\) | \(92/15\) | \(3\) |
| \(L\to U\) | \(42/15\) | \(1/3\) |
| \(L\to E\) | \(46/15\) | \(1\) |

令 \(a=E_{k,-}>0\)、\(b=E_{k,+}\ge0\) 分别为一对源、目标的平方质量。若 \(b\le a\)，\(\exp(-a\tau)-\exp(-b\tau)\le0\)。若 \(b>a\)，则对所有 \(\tau>0\) 差为非负，积分从 \([3,\infty)\) 扩为 \((0,\infty)\) 并取单位权得到 Frullani 积分。因此

\[
 \int_3^\infty w(\tau)(e^{-a\tau}-e^{-b\tau})\,\frac{d\tau}{\tau}
 \le \log\max(1,b/a).
\]

在 \(0<|d|\le1/12\)，各 \(q_a d\) 都在 \([-1/2,1/2]\setminus\{0\}\)，故全部五塔无零负手征模。仅需对两个源塔使用线性部分的下界，因为 \(0.63\cdot 3/12<1/5\)。对任一配对，质量比较给

\[
 \log\max(1,b/a)\le
 2\log\!\left(1+\frac{\sqrt2\,\big||q|-|p|\big|}{0.63\,|q|}\right).
\]

将四个序号和配对系数相乘并除以 \(4\pi\)，得到轻模上界 \(15.677331\)。用未舍入常数与第 2 节两项相加得到严格上界 \(28.237172\)。\(d=0\) 时五塔逐项相同，热迹投影逐时间为零。若共同零模单独归入低能场表，其净投影也为零。 [区间复算](ch39-periodic-spin-common-light-tower-cancellation.py)

## 5. 其余周期角与剩余问题

对 \(\operatorname{dist}(3d,\mathbb Z)\ge1/400\)，令 \(\rho_j=\operatorname{dist}(j d,\mathbb Z)\)。折叠距离满足 \(|\rho_i-\rho_j|\le \rho_{i-j}\le1/2\)，且 \(\rho_{3}\le3\rho_1\)。在一般角需要估计的是 \(|\rho_p-\rho_q|/\min(1/5,0.63\rho_q)\)，其中 \(p,q\) 取绝对荷。

- \(Q\to D\) 和 \(L\to E\) 的目标荷为源荷两倍，分子至多 \(\rho_q\) 和 \(1/2\)。分别在下界的线性段与常数段比较，两对均至多 \(\max(1/0.63,5/2)=5/2\)。
- \(Q\to U\) 的分子至多 \(3\rho_1\) 和 \(1/2\)，比值至多 \(\max(3/0.63,5/2)=3/0.63\)。
- \(L\to U\) 的分子至多 \(1/2\)，分母至少 \(0.63/400\)，比值至多 \(200/0.63\)。

把这些比值代入第 4 节的 \(2\log(1+\sqrt2\,\text{比值})\)，轻模界为 \(27.475936\)。用未舍入常数合并后 \(\Delta J<40.035777\)，故整个输入盒有 \(J<-0.024\)。若 \(d\in[-1/2,1/2]\) 且 \(\operatorname{dist}(3d,\mathbb Z)<1/400\)，则 \(d\) 距 \(0,1/3,-1/3\) 之一小于 \(1/1200\)。其中中央一条已由第 4 节排除。

外角结论采用完整塔，即有负手征零模时也计入对应的零质量矢量型 Dirac 对。这是保持第 2 节紫外抵消的计数。对只计正质量、且把额外零质量对移出规范流的约定，外角论证直接适用于无此类零模的背景。若未扭转联络有零模，外角中仍需单独处理该约定下的 \(|d|=1/6,1/4,1/2\)，因为这些点至少有一个正系数塔的角色为整数。中央弧的结论在两种计数中都成立。

结果只约束固定场表、固定低能匹配和共同权重的一圈规范投影。尚需处理靠近 \(d=\pm1/3\) 的角、非平凡半周期自旋结构，以及从原主联络同时导出规范与希格斯匹配、手征三代、汤川与质子选择定则、引力与真空标定。原四问按其第一性原理标准仍为 \(0/4\)。 [《量子计算的几何直觉》§33.9][book] · [《OMEGA 统一》四问][omega]

## 6. 复算

在本目录用 Python 3.12.13 和 python-flint 0.9.0 执行。脚本先校验固定来源的 SHA-256，复用公开绕数证书的格和与余尾函数，在单线程 192 位的 Arb 球算术中检验以下区间、边际输入角点、群指标配对及五步角色排列。关于光滑背景的全称量化由第 2–5 节的推导给出。

~~~sh
python3 -B ch39-periodic-spin-common-light-tower-cancellation.py
~~~

实际退出码为 0，标准错误为空，标准输出如下。

~~~text
Required Delta J at 1 TeV center in (40.58190070, 40.58190071)
Minimum required Delta J in input box in (40.06000838, 40.06000839)
S(3) in (0.991543, 0.991544)
Rank-four heat majorant at 3 in (4.199041, 4.199042)
Theta(4) in (1.006712, 1.006713)
Uniform lower bound for E5 in (0.05811779, 0.05811780)
UV bound in (2.819523, 2.819524)
IR upper-tail bound in (9.740317, 9.740318)
Central four-mode bound in (15.677330, 15.677331)
Central total bound in (28.237171, 28.237172)
Other periodic angles, four-mode bound in (27.475935, 27.475936)
Other periodic angles, total bound in (40.035776, 40.035777)
Certified: |d| <= 1/12; also dist(3d, Z) >= 1/400 (full towers).
~~~

[heat]: https://github.com/the-omega-institute/trureturing-experiments/blob/8e1619cc2c425fd18a24607a84becfabc6ba4fd1/experiments/ch39-omega-research/replay/ch39-uniform-collision-gauge-window-on-interior.md
[heat-py]: https://github.com/the-omega-institute/trureturing-experiments/blob/8e1619cc2c425fd18a24607a84becfabc6ba4fd1/experiments/ch39-omega-research/replay/ch39-uniform-collision-gauge-window-on-interior.py
[spectrum]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad85f436e6163e9114f81b4718ff6107db6871c0/experiments/ch39-omega-research/replay/ch39-instantonic-collision-twist-spectrum.md
[boundary]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad85f436e6163e9114f81b4718ff6107db6871c0/experiments/ch39-omega-research/replay/ch39-global-finite-energy-dirac-threshold-window.md
[book]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q1-action-and-ew
