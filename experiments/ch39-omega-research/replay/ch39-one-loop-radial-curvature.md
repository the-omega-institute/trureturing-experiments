# 秩五费米对数与固定通量半径的正能极小条件

在固定形状、标记、通量和无量纲 Wilson 和乐的平坦四环面上，保留八维 Einstein–Hilbert 动能、体积项、正二次通量能及已发表的无体质量秩五费米塔一圈势。正能径向极小在这个截断的参数空间内存在，但要求费米对数的径向曲率贡献超过固定通量的贡献。在原味动能归一化下，这一必要条件已把一个单位荷的 Cartan 规范耦合推到 \(g_{4,T}^2>4.91\times 10^4\)，因而原费米系数无法提供微扰可控的正能径向极小。下文给出精确充要条件与书面推导。 [秩五热系数][heat] · [固定通量呼吸模][rolling] · [原味动能][extension]

## 固定匹配与 Einstein 势

令 \(h=R_0^2G_0\)、\(R=R_0b\)、\(b=e^\sigma\)、\(M_0=R_0^{-1}\)。按固定通量约定，\(g_E=b^4g_J\)、\(\sqrt{-g_J}=b^{-8}\sqrt{-g_E}\)、\(M_P^2=M_8^6\operatorname{Vol}(h)\)，且正则径向场为 \(\phi=\sqrt{12}M_P\sigma\)。内部体积按 \(b^4\) 缩放。固定二形式曲率的全缩并按 \(b^{-4}\) 缩放，四次曲率密度按 \(b^{-8}\) 缩放，内在 Einstein 曲率在此平坦切片为零。故 \(\Lambda_8\)、\(F^2\) 与 \(F^4\) 的 Jordan 势幂次依次为 \(b^4,1,b^{-4}\)，乘 \(b^{-8}\) 后为 \(b^{-4},b^{-8},b^{-12}\)。外部 Einstein 项给出上述 Weyl 因子和动能。这里只保留其固定的八维两导数系数，曲率与通量的混合算子、其它导数项及其它场的行列式需要独立匹配。 [固定通量约定][rolling]

内谱写成 \(m_J^2=M_0^2 b^{-2}\lambda\)，其中 \(\lambda\) 由固定形状、通量和无量纲和乐给定。原周期自旋计算在每个 SM 分量上给出单内手征 \(a_{t^2}=-29/(40\sqrt5\pi^2)\) 和正谱 \(\zeta_P(-2)=2a_{t^2}\)。每个正谱 Dirac 对计一次，乘物理 SM 的 15 个分量，得到
\[
\beta=15\,\frac{29}{320\sqrt5\,\pi^4},\qquad K=\beta M_0^4.
\]
有限和乐 Casimir 差从同一局域背景间的热迹差得到。零 Poisson 频率相消，差值在紫外有限。固定和乐后它在 Jordan 势中精确按 \(b^{-4}\) 缩放。绝对常数部分含一个处方下的有限行列式 \(f(h,a)\) 与同幂次的匹配项 \(c_4\)。精确零质量 Weyl 模在平直四维减除中无质量对数。热迹减去零模只改 \(t^0\)，故原秩五相位盒里有很轻的正特征值，恰共振时有额外零模，两种情况的 \(a_{t^2}\) 相同。 [热迹与有限相位差][heat] · [实际零点相位盒与轻模的谱隙][extension]

在固定 Jordan 减除尺度 \(\mu_J\) 上写
\[
V_J=A b^4+B+b^{-4}
  \left[f(h,a)+c_4(\mu_J)+K\log(M_0^2 b^{-2}/\mu_J^2)\right],\qquad B>0 .
\]
\(A=M_P^2\Lambda_8\) 和 \(B\) 指相应局域项的匹配值。取 \(y=b^{-4}\) 后
\[
V=Ay+By^2+y^3(C+D\log y),\qquad
C=f+c_4(\mu_J)+K\log(M_0^2/\mu_J^2),\qquad D=K/2>0 .
\]
有限 Casimir 与局域四次曲率项给 \(b^{-12}\)，对数给 \(-2K b^{-12}\log b\)。\(A,C\) 是目前未由统一微观作用给定的匹配输入。有限减除改变 \(f,c_4\) 的分配，固定物理匹配时保持其和。尺度变换 \(\mu_J\to\mu'_J\) 要同时按 \(d c_4/d\log\mu_J=2K\) 运行。体积、固定通量能及 Einstein 系数的有限匹配也须随处方一致地重述。 [局域反项与匹配][heat]

常半径上 \(m_E=b^{-2}m_J\)，所以直接在固定 \(\bar\mu_E\) 上写行列式时有 \(K\log(M_0^2 b^{-6}/\bar\mu_E^2)\)。用 Einstein 单位表达原匹配点，尺度为 \(b^{-2}\mu_J\)。在固定 \(\bar\mu_E\) 上，同一作用的四次曲率系数须加上
\[
2K\log\!\left(\frac{\bar\mu_E}{b^{-2}\mu_J}\right)
\]
后乘 \(y^3\)。该局域匹配项贡献 \(-K\log y\)，与行列式的 \((3/2)K\log y\) 相加得到 \(D\log y\)。在 Einstein 变量里把该匹配值改选为半径无关常数会指定另一套作用。 [原匹配尺度的换算][heat]

## 正能驻点的曲率与充要条件

设 \(\mathcal D_\sigma=\partial_\sigma\)。沿此径向切片，
\[
(\mathcal D_\sigma+4)(\mathcal D_\sigma+12)V
   =-16By^2+32Dy^3.
\]
它消去体积项和所有 \(y^3\) 的常数贡献，保留费米对数。由于 \(V_{,\sigma}=0\) 时 \(V_{,\sigma\sigma}=16y^2 V_{,yy}\)，驻点满足
\[
 y^2V_{,yy}+3V=y^2(2Dy-B).
\]
该恒等式使用匹配后的总势。记 \(L=C+D\log y\)、\(q=B/y\)、\(\rho=V/y^3\)，则
\[
 A=-2By-y^2(3L+D),\qquad
 \rho=-q-2L-D,\qquad
 V_{,yy}/y=2D-q-3\rho .
\]
在 \(V>0\) 的驻点，径向极小的充要条件是
\[
 0<\rho<(2D-q)/3
 \quad\Longleftrightarrow\quad
 -\frac{2q+5D}{6}<L<-\frac{q+D}{2}.
\]
若 \(V_{,yy}=0\) 且 \(\rho>0\)，则 \(q<2D\) 且 \(V_{,yyy}=6D-2q>0\)，因而是驻定拐点。右端的等号给零能边界。对于任一 \(y\) 使 \(0<q<2D\)，任选上述开区间的 \(L\)，再按驻定式给定 \(A\)，就得到一组形式参数的正能极小。这一构造允许独立选系数，是严格的存在证据。

固定所有系数时，还可在求驻点前判断存在性。若 \(D\le0\)，正能极小为空。若 \(D>0\)，令
\[
 y_0=B/(2D),\qquad
 G(y)=B/y+2(C+D\log y)+D,\qquad
 S(y)=2D-B/y+3G(y).
\]
必要条件为 \(G(y_0)<0\)，等价于 \(C+D\log y_0<-3D/2\)。在 \(y>y_0\) 上，\(G\) 严格递增至 \(+\infty\)，故有唯一根 \(y_+>y_0\)。\(S(y_0)<0<S(y_+)\)，且 \(yS'(y)=6D-2B/y>0\)，故有唯一根 \(y_c\in(y_0,y_+)\)。令 \(J(y)=2By+y^2(3L+D)\)，则 \(J'=yS>0\) 于 \((y_c,y_+)\)，且 \(V'=A+J\)。因此存在唯一正能径向极小，当且仅当
\[
 -J(y_+)<A<-J(y_c).
\]
这些是从原三幂曲率消元推广出的对数条件。 [前置三幂曲率界][powers]

当 \(D=0\)，正能驻点是径向极大。在该常场 de Sitter 背景 \(H^2=V/(3M_P^2)\) 下，
\[
\frac{m_\phi^2}{H^2}=-12+\frac{4(2D-q)}{\rho}
=-12-\frac{4By^2}{V}\quad (D=0).
\]
径向线性扰动的增长分支按 \(e^{\nu N}\) 放大，\(\nu=(\sqrt{9-4m_\phi^2/H^2}-3)/2>(\sqrt{57}-3)/2\simeq2.2749172\) 每 e-fold。该增长界用于近驻点线性区间。精确静止解或任意小的初始增长分量允许任意久的近驻点停留，滚动源文的时长锐界使用了另一势的全程斜率。\(D>0\) 且 \(2Dy\le B\) 时仍有 \(m_\phi^2/H^2\le-12\)。 [经典滚动时长的适用域][rolling] · [无对数的三幂结果][powers]

## 通量归一化、可控尺度与四问范围

在 \(S_{\rm YM}=-\int\sqrt{-G}\,\langle F_{MN},F^{MN}\rangle/(4g_{8,F}^2)\) 中取带原权重 \(66,26,17,66,66\) 的正味迹，\(F/(2\pi i)\) 为五线整数通量。参考形状 \(G_0=I_4-J_4/5\) 的体积因子为 \(1/\sqrt5\)，五线半缩并平方和的无权值与带权值分别为 \(42\) 和 \(1290\)。带权 \(B=2580\pi^2/(\sqrt5\,g_{8,F}^2)\)。故在物理半径 \(R\) 上，
\[
 \frac{2Dy}{B}=\frac{29}{55040\pi^6}\frac{g_{8,F}^2}{R^4}.
\]
这是费米对数与通量在径向消元中的比值，有限 \(F^4\) 的任意匹配值在这里消去。如果存在正能极小，总三次项还须满足 \(-Ly/B>(1+D/q)/2>3/4\)。采用同一通量上的无权基本迹会把比值前因子改为 \(29/(1792\pi^6)\)，也会丢失原带权的经典无迹内应力抵消。 [五线动能与应力][extension] · [迹及全缩并约定][rolling]

原一圈费米贡献要求 \(g_{8,F}^2/R^4>55040\pi^6/29\simeq1.82465\times10^6\) 才能放松上述质量界。对与背景对易的单位荷生成元 \(T=\operatorname{diag}(1,0,-1,0,0)\)，权迹为 \(66+17=83\)。所以树级 \(g_{4,T}^2=\sqrt5\,g_{8,F}^2/(83R^4)\)，阈值对应 \(g_{4,T}^2>4.9157\times10^4\)。若令规范背景为固定外源，形式模型仍容许上节的参数构造。若它是带最小耦合物质的动力学味规范场，在该点树级耦合已远超常用弱耦合参数 \(g_{4,T}^2/(16\pi^2)\ll1\) 的范围。这个耦合由味动能定义，原 SM 规范阈值的交点数值不决定它。 [原味最小耦合与 SM 交点][extension]

KK 分离另有条件。若被积分掉的最低正特征值为 \(\lambda_{\rm gap}\)，其 Einstein 能隙平方为 \(\lambda_{\rm gap}y^{3/2}/R_0^2\)。在正能极小处，
\[
 \frac{H^2}{m_{\rm gap}^2}
   =\frac{R_0^2 y^{3/2}\rho}{3M_P^2\lambda_{\rm gap}},\qquad
 \frac{m_\phi^2}{m_{\rm gap}^2}
   =\frac{4R_0^2 y^{3/2}(2D-q-3\rho)}{3M_P^2\lambda_{\rm gap}} .
\]
用自由匹配值或独立 Einstein 系数可以在形式模型中使这些比值很小。物理检验还需小于八维截止的磁场、引力曲率及尺度，并要决定轻态何时留在有效理论里。原交汇盒的两支正质量 \(L\) 模仅为 \(9.0\) 至 \(9.2\) 乘 \(10^{-13}\) 个 Jordan 几何 KK 单位，Weyl 缩放保持此比。真实零点只经和乐影响有限谱、有限 Casimir 及能隙。本页未选定一个实际零点编号，也未使用十九点壳读出匹配系数。 [交汇盒里的轻谱][extension]

改变形状会改变磁本征值、通量能、局域热系数及有限 Casimir，充要条件应在新切片上重新求值。径向极小要成为共同真空，还需形状、Wilson 和乐、联络及可能的翘曲方程同时驻定，并需检验完整 Hessian。原共振的独立 Wilson 方向已有负曲率。其他场的对数、显式体质量、量子修正的引力动能或更高算子可能改写势或动能，需从同一给定作用计算。结论覆盖第四问的一个必要的径向稳定性检验。第一问的绝对规范和电弱标尺、第二问的交互手征测度与动态三代、第三问的味谱和质子选择规则以及第四问的绝对 Newton 归一与辐射稳定正真空能仍需共同作用证据。无拟合的四问计数仍为 \(0/4\)。 [角向曲率][angle] · [四问原文][questions]

## 复算

在本目录运行下面的命令。程序核对两篇原始结果及味动能的 SHA-256，精确计算消元系数和通量缩并，并给出有理的正能极小、驻定拐点、零能极小及无对数不稳定点。数值列为所列精确公式的近似。一般充要条件由上述书面推导给出。 [程序](ch39-one-loop-radial-curvature.py) · [输出](ch39-one-loop-radial-curvature.json)

~~~sh
python3 -B ch39-one-loop-radial-curvature.py
~~~

[heat]: https://github.com/the-omega-institute/trureturing-experiments/blob/23f8b99d0056b3db23062ddc73b1b7119879749e/experiments/ch39-omega-research/replay/ch39-rank-five-radion-scale-anomaly.md
[rolling]: https://github.com/the-omega-institute/trureturing-experiments/blob/23f8b99d0056b3db23062ddc73b1b7119879749e/experiments/ch39-omega-research/replay/ch39-radion-rolling-bounds.md
[extension]: https://github.com/the-omega-institute/trureturing-experiments/blob/23f8b99d0056b3db23062ddc73b1b7119879749e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md
[powers]: https://github.com/the-omega-institute/trureturing-experiments/blob/23f8b99d0056b3db23062ddc73b1b7119879749e/experiments/ch39-omega-research/replay/ch39-periodic-scalars-eh-three-powers.md
[angle]: https://github.com/the-omega-institute/trureturing-experiments/blob/23f8b99d0056b3db23062ddc73b1b7119879749e/experiments/ch39-omega-research/replay/ch39-casimir-stationary-short-line-resonance.md
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/d9cf471af3eeb2744bc432a4082ffd94cde235dc/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md
