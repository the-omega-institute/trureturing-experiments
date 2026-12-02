# 固定两档体质量与 1 TeV 中心输入的一圈匹配

固定原五步度量、五座 Dirac 塔、自旋 \(0011\)、\(M_{\rm KK}=2\times10^{16}\) GeV、1 TeV 中心耦合 \(g^0=(0.467453,0.63811,1.0583)\)，以及九份 \(10^9\) GeV 的完整周期复标量家族。取未破缺、零标量 VEV 的一圈有限固有时处方。新增普通周期复标量在零体质量档取 \(2Q+U\)，在 \(10^9\) GeV 档取 \(Q+6L\)。两档质量事先固定。每个合格味联络的整四维 Wilson 环面上，\(b=0\) 仍是唯一角势最低点。其上唯一的本场表最优尺度满足

\[
571105419055250 < \mu_*/\mathrm{GeV} < 571105419055285,\qquad
0.0001356686961 < \Delta_* < 0.0001356686963 .
\]

三支逆耦合均大于 24.7，满足 \(0.001\) 的一圈匹配容差。对任意有限维复 \(G_6\) 表示和任意非负整数重数的同类周期复标量，只要仍限于上述两档质量、\(b=0\)、\(10^{13}\le\mu/\mathrm{GeV}\le10^{15}\) 且三支逆耦合为正，就有 \(\Delta>7.2\times10^{-8}\)。前一个区间给可达到的上界，后一个界排除全类精确交汇。全类的最优场表与极差尚未求出。[书稿 #5520][book] · [原费米子相对势][fermion] · [两档质量证书][replay]

全零体质量的对照 65c5b5596 给 \(\Delta_{\min}\simeq0.003978387479\)。两档离散场表把该极差缩小约 29.3 倍。放开低能边际输入的 fced2e4a5 在六份无质量标量上通过改变 \(g_3\) 得到精确交汇。本实验固定三个低能中心值，选择场表示、档位与重数，再对同一场表求匹配尺度。[单档质量对照][massless] · [输入盒实验][input-box]

## 零角的匹配和势差

令 \(A_i=\alpha_i^{-1}\)、\(A_i^0=4\pi/(g_i^0)^2\)、\(D_{ij}=A_i-A_j\) 及 \(\Delta=\max(|D_{12}|,|D_{23}|,|D_{12}+D_{23}|)\)。写 \(t=\log(\mu/\mu_0)\)、\(\mu_0=10^3\) GeV、\(a=(M_{\rm KK}/\mu)^2\)、\(c=(M_{\rm KK}/\mu_0)^2\)，并令 \(m_0=0\)、\(m_1=10^9\) GeV。周期曝光为

\[
W_j=\frac12\int_a^c e^{-\tau(m_j/M_{\rm KK})^2}\Theta_0(\tau)\,\frac{d\tau}{\tau},
\qquad
\Theta_0(\tau)=\sum_{n\in\mathbb Z^4}e^{-\tau Q[n]},\quad
Q[n]=|n|^2+\Big(\sum_i n_i\Big)^2.
\]

原五塔在 \(b=0\) 共用半角色曝光，三支系数各为 \(8/3\)。九份重家族共用 \(W_1\)，三支系数各为 6。这两项在差方程里精确消去，检验绝对值时保留。按 \(T_1=(3/5)Y^2\dim(r_3)\dim(r_2)\) 及 \(\beta_i=T_i/3\)，两档增量分别为 \((1/3,1,5/6)\)、\((19/30,3/2,1/3)\)。将每档斜率写成 \((i,j)=(30(\beta_1-\beta_2),6(\beta_2-\beta_3))\)，SM 和两档分别给 \((218,23),(-20,1),(-26,7)\)。故

\[
\begin{aligned}
60\pi D_{12}&=60\pi D_{12}^0-218t+20W_0+26W_1,\\
12\pi D_{23}&=12\pi D_{23}^0-23t-W_0-7W_1 .
\end{aligned}
\]

由 \(W_j'(t)=\Theta_0(a)e^{-(m_j/\mu)^2}\)，窗内两差严格下降。第一式用 \(218>46\Theta_0(400)\)，第二式各项导数同号。若总差非负，极差是 \(D_{12},D_{23},D_{12}+D_{23}\) 三项最大值，因而严格下降。总差非正时取各项的负值，极差严格上升。Arb 在报告首列的尺度两端复核总差严格异号，并在整个尺度夹区间上用消去共同项后的差方程核对极差。根处 \(A_1=A_3<A_2\)，两端支约为 \(24.718596237255\)，中间支约为 \(24.718731905951\)。从 1 TeV 跑到此点，超荷支单调下降，其余两支由 \(W_j\le W_0\) 及半角色谱隙得到 \(A_i>7\)。[原有限窗处方与半角色下界][periodic] · [复算][replay]

对每个光滑、自对偶、保联络 \(C_5\) 等变的荷三 \(SU(2)\) 味联络 \(A\)，保留九份家族的相对势下界 \(0.0040929 M_{\rm KK}^4|b|^2\)，\(b\) 用最近整数立方的代表。额外场的自由复标量行列式对每条非零绕行 \(w\) 加上正权乘 \(1-\cos(2\pi q\,w\cdot b)\)，其中 \(q=6Y\)。即使质量为零，完整绕行积分也与 \(q_*(w)^{-4}\) 成正比，其中 \(q_*(w)=w^{\mathsf T}(I-\mathbf 1\mathbf 1^{\mathsf T}/5)w\)。直径 \(j\) 的整格壳有 \(20j^3+10j\) 项且 \(q_*(w)\ge j^2/2\)，绝对和收敛。故在每个固定 \(A\) 上，所有新增场均保留零角的严格全局最小性。无质量标量的四维零模及其 VEV 仍需标量动力学决定。联合真空还依赖味联络的零角基线。[原绕行势][fermion] · [九份家族的全环面证明][periodic]

## 整格与整个能窗的严格下界

商群为 \(G_6=(SU(3)\times SU(2)\times U(1))/\mathbb Z_6\)。沿用 65c5b5596 的整格论证。对不可约复表示，记带重数的色、弱指标为 \(T_3,T_2\)，色弱维数为 \(d_3,d_2\)。商群中心关系使 \(M=\operatorname{diag}(1,1,-2)/3+\operatorname{diag}(1,-1)/2+q/6\) 的权全为整数，三个加数各作用于其因子。简单余根平方迹为 \(4T_a\)，是偶数，因为整权满足 \(k^2\equiv k\pmod 2\) 且权和为零。由相乘因子上的无迹性消去交叉项，

\[
j=2(T_2-T_3)\in\mathbb Z,\qquad
i+2j=6\operatorname{tr}M^2-12(T_2+T_3)\in6\mathbb Z .
\]

指标对直和相加，因此每档的 \(v_j=((i+2j)/6,j)\) 都是整向量。换坐标后 \(v_{\rm SM}=(44,23)\)。写

\[
Z=(10\pi D^0_{12}+4\pi D^0_{23},\,12\pi D^0_{23}),\qquad
R=(10\pi D_{12}+4\pi D_{23},\,12\pi D_{23}).
\]

则 \(R=Z-(44,23)t-W_0v_0-W_1v_1\)。

全窗有 \(a\ge400\)。因 \(Q[n]\ge|n|_1\)，\(\Theta_0(a)-1\le8z(1+z^2)/(1-z)^4\)，\(z=e^{-a}\)。设 \(C=\log(10^6)+\gamma_{\rm E}/2\)。用 \(E_1(x)=\int_x^\infty e^{-s}ds/s\)，得到

\[
W_0=t+\delta_0,\qquad W_1=t-C+\delta_1,\qquad
0\le\delta_0<10^{-171},\quad |\delta_1|<5.000001\times10^{-9}.
\]

具体地，取 \(x=(m_1/\mu)^2\le10^{-8}\)，则 \(E_1(x)=-\gamma_{\rm E}-\log x+\int_0^x(1-e^{-s})ds/s\)。积分介于 0 和 \(x\)。\(W_1\) 还含 1 TeV 减项 \(-E_1(10^{12})/2\) 和正 KK 尾。以上界合并四项，并给 \(W_1\ge t-C-E_1(10^{12})/2>8.92\)。

令 \(\beta^{(0)},\beta^{(1)}\) 为两档新增标量的逐支指标和。每个分量皆非负。若 \(A_i>0\)，去掉原五塔的非负共同折扣可放宽预算，给

\[
8.92(\beta_i^{(0)}+\beta_i^{(1)})
 < 2\pi A_i^0-\beta_i^{\rm SM}t-6\left(t-C-\frac12E_1(10^{12})\right).
\]

右侧是 \(t\) 的仿射函数，前两支的最大值在窗左端，第三支在右端。逐支上界为 \(214,214,183\)，故总指标逐支小于 \(24,24,21\)，每档也满足同一界。对非负重数的任何有限维表示，只要三支在该尺度为正，都得到这些预算。群平凡量的任意重数不进入斜率，其他贡献按其非负群指标计入。

设 \(v=(44,23)+v_0+v_1\)。用增量坐标 \((5\beta_1-3\beta_2-2\beta_3,\,6(\beta_2-\beta_3))\)，全窗的总斜率落在整数矩形 \([-70,164]\times[-103,167]\)。单档横、纵坐标的绝对值至多 120、144。矩形是预算推出的外包络，允许额外的不可实现场表。若 \(v\ne0\)，取 \(u=v/\gcd(v_x,v_y)\)、\(f=\det(u,Z)/C\)、\(k=\det(u,v_1)\in\mathbb Z\)。用
\[
R=Z-tv+Cv_1-\delta_0v_0-\delta_1v_1
\]
作行列式消去 \(t\)。由于 \((D_{12},D_{23})/\Delta\) 位于 \(|x|,|y|,|x+y|\le1\) 的六边形，逐顶点给
\[
|\det(u,R)|\le K(u)\Delta,\qquad
K(u)=\pi\max(10|u_y|,\,|12u_x-4u_y|,\,|12u_x+6u_y|).
\]

记 \(B(u)=(144|u_x|+120|u_y|)10^{-171}\)，\(\epsilon=5.000001\times10^{-9}\)，\(D=7.2\times10^{-8}\)。若 \(\Delta\le D\)，则 \(|Cf+(C-\delta_1)k|\le K(u)D+B(u)\)。程序逐方向检查 \(K(u)D+B(u)+\epsilon(|f|+1)<C\)，于是 \(|k|<|f|+1\)。因此有必要条件

\[
C\,\operatorname{dist}(f,\mathbb Z)\le K(u)D+B(u)+\epsilon(|f|+1).
\]

程序枚举了矩形所含的全部 38,762 个非零原始方向，用 Arb 核对最近整数及相反的严格不等式。扣除余项后除以 \(K(u)\) 的最小证书读数约为 \(7.2077635672\times10^{-8}\)，来自 \((83,134)\)。当 \(v=0\) 时，改用横坐标的 \(|R_x|\le10\pi\Delta\) 和 \(Z_x/C\) 的最近整数距离，余项至多 \(120(10^{-171}+\epsilon)\)。这一类也被严格排除。该证书所扫的是零角的完整能标窗，允许任意有限维复表示。它将正性用于每个被检验的尺度，允许原五塔曝光随味联络改变。[商群斜率格][massless] · [完整方向扫描][replay]

## 一维角半径、实际编号与倍高窗

沿 \(b=de,\ e=(0,0,1,-1)\) 取差钟最近整周的提升 \(d\)。对每个周期标量，零动量层的有效质量平方是 \(m_j^2+2M_{\rm KK}^2 q^2d^2\)，用同一 \(E_1\) 差计算曝光。其余 KK 层用
\[
\sqrt{Q[n+qde]}\ge(1-\sqrt2\,|qd|)\sqrt{Q[n]},\qquad n\ne0,
\]
故可在 \(a(1-\sqrt2|qd|)^2\) 处控制 \(\Theta_0-1\)。自由 Poisson 绕行系数全正，任意角的标量曝光至多为同质量零角曝光。对 \(|d|\le r\)，完整曝光损失介于零和「零角完整曝光减去半径 \(r\) 的零动量曝光」之间。原五座费米子塔的同谱平方根变差至多 \(\sqrt2|qd|\)。在 \(|d|\le10^{-3}\) 时每塔平方谱隙大于 \(0.11419\)，由 \(K_\theta(5)\le4\Theta_0(5)\) 得 \(\mu_*\) 处每塔曝光小于 \(10^{-60}\)。逐对乘 \(|\beta_{r,i}-\beta_{r,j}|/(2\pi)\) 求和，得到与 \(A\) 无关的容差。[原低角同谱界][gap] · [复算][replay]

| 半径 \(r\)，以周计 | \(\lvert\Delta(A,de)-\Delta_*\rvert\) 上界 | \(\Delta(A,de)\) 上界 |
| --- | --- | --- |
| \(4\times10^{-16}\) | \(5.295\times10^{-5}\) | \(2\times10^{-4}\) |
| \(1.6\times10^{-15}\) | \(0.000841736\) | \(0.001\) |

两行都给严格容差及三支 \(A_i>24.7\)。稳定首钟域为 \(u\notin\tfrac12\mathbb Z\)。无条件的双钟 Haar 等分布给出计重自然密度恰为 \(3.2\times10^{-15}\) 的稳定子集，取 \(|d|\le1.6\times10^{-15}\) 的整条带并去掉不稳定的首钟。全部达标编号的下自然密度至少为这个值。四枚已有稳定首钟隔离的编号 \(237,315,483,754\)，在本模型固定尺度处的极差依次落在 \((2.07108,2.07110)\)、\((2.97974,2.97977)\)、\((2.98716,2.98720)\)、\((2.94375,2.94378)\)。[双钟等分布 §6][adjacent] · [稳定首钟判据][stability] · [四枚实际编号隔离][ordinals]

由零角 Poisson 二阶矩沿 \(e\) 的界 \(S_e(\tau)\le \tau\Theta_0(\tau)/\pi^2\)，每对逆耦合差的变化至多 \(1.4\times10^{28}d^2\)。取 \(c\) 控制无质量标量及原五塔的积分，用 \((M_{\rm KK}/m_1)^2\) 控制同一积分的重质量项。原五塔由实绕行系数与秩四热核支配得二阶因子 4，其规范系数另为同表示标量的 4 倍。势差二阶上界用 \(1-\cos s\le s^2/2\)、\((w\cdot b)^2\le5q_*(w)|b|^2\) 与 \(\sum_{w\ne0}q_*(w)^{-3}\le340\)。色弱重数加权的荷平方总和计入八倍原费米子支配权为 2214，故
\[
|\Delta(A,de)-\Delta_*|\le1.4\times10^{28}d^2,\qquad
0.0081858d^2\le\frac{V_A(de)-V_A(0)}{M_{\rm KK}^4}\le1060d^2 .
\]
这些二次界同时覆盖整个 \(|d|\le10^{-3}\) 邻域。[零角绕行矩][periodic] · [复算][replay]

Omega Math 第十五章引用的冻结声明 D5/S3/Zeros/GRH.riemannHypothesis 提供经典 RH 的临界线输入。对该输入使用公开的 Landau–Gonek 与双钟字符和盒计数，取稳定中心 \((u_0,d_0)=(1/4,0)\)。若其弧度半宽为 \(C_{\rm RH}/\log T\)，令 \(H=C_{\rm RH}/(2\pi)\)。每个充分高的 \((T,2T]\) 都有至少 \(c_{\rm RH}T/\log T\) 枚计重实际零点，满足 \(|d|\le H/\log T\)，各用自身稳定的 \(A(u)\) 并保有原三重同手征核。在同一 \(\mu_*\) 上，极差偏离 \(\Delta_*\) 至多 \(1.4\times10^{28}H^2/(\log T)^2\)，归一化相对自身零角的能差至多 \(1060H^2/(\log T)^2\)。充分高时，盒落入表中相应半径并给出严格容差。首个达标编号仍需要有效的盒常数与起算高度，或新的有限零点隔离。实际编号的逼近和连续角势最小性给出不同的观察量。长期统一还需要同一作用量给出新增场表、质量、零标量 VEV、味背景选择，以及对一圈匹配的适用性检验。本页的模型结论为书面推导及 Arb 区间证书。[Omega Math 证据边界][omega] · [#5520 所钉的 RH 声明][rh] · [RH 倍高窗计数][boxes]

## 复算

在实验目录的复算子目录或 ZIP 解包目录，用 Python 3.12 和 python-flint 0.9.0 执行以下任一命令。程序使用 256 位 Arb 严格比较，复核固定公开输入、匹配根、耦合正性、全窗整格排除和实际编号的有限读数。[复算][replay]

~~~sh
python3 -B ch39-two-fixed-mass-periodic-scalars.py
python3 -B -O ch39-two-fixed-mass-periodic-scalars.py
~~~

[book]: https://github.com/the-omega-institute/trureturing-books/pull/5520
[fermion]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[periodic]: ch39-periodic-scalars-zero-wilson-crossing.md
[massless]: https://github.com/the-omega-institute/trureturing-experiments/blob/65c5b559641513fefaf8831703133c662b1f4f1f/experiments/ch39-omega-research/replay/ch39-massless-periodic-scalar-gauge-minimax.md
[input-box]: ch39-periodic-scalars-marginal-input-box.md
[gap]: ch39-small-wilson-angle-excludes-all-common-matching-windows.md
[adjacent]: ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md
[stability]: ch39-adjacent-serre-real-phase-separation.md
[ordinals]: ch39-zero-angle-ordinals-and-universal-gauge-spread.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[boxes]: ch39-rh-reciprocal-log-dyadic-phase-boxes-fixed-scale.md
[replay]: ch39-two-fixed-mass-periodic-scalars.py
