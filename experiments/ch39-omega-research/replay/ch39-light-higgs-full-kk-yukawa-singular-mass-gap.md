# 轻体希格斯的完整 KK 夸克质量谱

取荷三、五循环等变的光滑自对偶 \(SU(2)\) 味联络，并沿用五塔的未破缺一圈绝对固有时处方。若高能窗内在同一能标有 \(A_1,A_3>0\)，且凝聚在几何质量 \(h\le130\,\mathrm{GeV}\) 的单个最低平面波上，则 \(Q\) 端未破缺谱隙 \(g_Q>2618.46559\,\mathrm{GeV}\)。对正则归一的八维 Weyl 动能和一个局域、味普适、无导数的八维洛伦兹标量汤川顶角，记逐支真空质量幅为 \(y\ge0\)。三枚轻质量在 \(y>0\) 时满足 \(0.99876680\,y<m_1\le m_2\le m_3\le y\)，任意 \(y\) 下第四枚质量 \(m_4>2487.61652\,\mathrm{GeV}\)。这些是把全部 KK 模一起对角化所得的树级质量界。上型与下型分别与同尺度直接匹配的夸克层级矛盾。 [给定实验源 7a09d7d46f49][source] · [色谱隙证书][color] · [原零模重叠与局域顶角 §2–4][overlap]

## 1. 模型范围和共同酉框

用标记环面 \(X=\mathbb R^4/\mathbb Z^4\)、度量 \(R^2(I-J_4/5)\)、\(M_{\rm KK}=2\pi/R\)，以及同一个物理费米子自旋结构。沿用色谱隙证书的 \(1\,\mathrm{TeV}\) 规范输入边际盒、\(10^{13}\le\mu/\mathrm{GeV}\le10^{17}\) 的高能窗、原五塔场表，以及周期味单态希格斯探针或完整荷三标量塔替换。证书给出未破缺谱的 \(g_Q\) 界，对全部允许的相位、自旋、光滑联络和正 \(M_{\rm KK}\) 成立。本推导另取一个中性、定模长的凝聚剖面，使用证书的未破缺背景及规范输入。以单色、固定电荷计质量重数。颜色的三份简并由规范对称性给出。 [已固定的阈值、场表、数值 §1–4][color] · [未破缺 KK 物质计数][matter]

沿用 \(q=6Y\) 的荷 \(Q,U^c,D^c,H=(1,-4,2,3)\)。两种独立的原八维共轭单态分别用 \(H,\widetilde H\) 缩并。沿用周期框 \(\nabla_a=\nabla_0-2\pi i a\)。设 \(\chi=d(e^3-e^4)\)、\(n_0\in\mathbb Z^4\) 为选中的最低波、\(\delta=3\chi-n_0\)。与 \(Q\) 比较的一对端点是 \(a=\chi\)、\(b=\chi+\delta\)（上型）或 \(b=\chi-\delta\)（下型）。这里对端先作自旋与味反酉共轭，扭转变为 \(4\chi\) 或 \(-2\chi\)，再乘 \(e^{-2\pi i n_0\cdot z}\) 或 \(e^{2\pi i n_0\cdot z}\)。周期乘子保留全部 Sobolev 域，也把完整汤川乘法变为常数。这里的 \(h=M_{\rm KK}|\delta|_{(I-J_4/5)^{-1}}\) 是几何动量。 [超荷、配对和换框 §2–3][overlap] · [本场表下的秩二应用 §5][color]

在共同 \(\mathcal H^+\oplus\mathcal H^-\) 上记 \(T_i=D_i^+\colon H^1(S^+\otimes E)\to\mathcal H^-\)，\(D_i=\left(\begin{smallmatrix}0&T_i^*\\T_i&0\end{smallmatrix}\right)\)，其中 \(i=1,2\) 分别取 \(a,b\)。\(D_1-D_2\) 是常系数余向量 Clifford 乘法，\(\|D_1-D_2\|=\|T_1-T_2\|=h\)。两端都满足 \(\ker T_i^*=\{0\}\) 和 \(\dim_{\mathbb C}\ker T_i=3\)。自对偶使 \(T_iT_i^*\) 成为负旋量的协变拉普拉斯。非零平行截面会给出非零平行味分量，迫使无迹反厄米秩二曲率逐点为零，与荷三矛盾。平坦扭转保持 Atiyah–Singer 指数 \(+3\)。令 \(g_i\) 为第 \(i\) 端未破缺的首个正质量。因负手征无核，\(g_i=\inf_{\|u\|=1}\|T_i^*u\|\)，下确界在共同的负手征 \(H^1\) 域取。由三角不等式及同一奇异值 min–max，有 \(|g_1-g_2|\le h\)，从而 \(g_1=g_Q\)、\(G=\min(g_1,g_2)\ge g_Q-h>2488.46559\,\mathrm{GeV}\)。 [秩二手征消失][color] · [Clifford 范数、定义域与正谱配对 §4][overlap]

## 2. 从局域顶角得到质量算符

物质假设取一份 \(Q\) 和一份原共轭单态 \(X^c=U^c\) 或 \(D^c\) 的独立复八维 Weyl 场。原两场有相同八维手征，且具有正则归一的标准动能。局域顶角取原文的同手征复双线性及 Hermitian 共轭。这个八维标量在固定半旋量上由一个整体系数决定。把原共轭单态重写成 \(X=(X^c)^{\rm c}\) 后，它成为相反八维手征间的 Dirac 共轭标量。 [八维同手征双线性与四维分支 §2][overlap] · [四维物质与 KK 伙伴计数][matter]

具体取外部签名 \((+---)\)、\(\Gamma^\mu=\gamma^\mu\otimes I\)、\(\Gamma^{3+j}=\gamma_5\otimes c(e^j)\)，其中 \(c(e^j)^*=-c(e^j)\)，内手征算符记为 \(\tau\)。固定八维手征记号 \(\Gamma_*=\gamma_5\otimes\tau\)。外部反线性电荷共轭 \(C_4=i\gamma^2\,\mathrm{conj}\)（Weyl 表象）把四个 \(\gamma^\mu\) 及 \(\gamma_5\) 取反。内自旋反酉 \(j_+\oplus j_-\) 保持 \(\tau\) 并与实 \(c(e^j)\) 交换。它们按复张量平衡合成一次反线性，给 \(C_8\Gamma^M C_8^{-1}=-\Gamma^M\)、\(C_8\Gamma_* C_8^{-1}=-\Gamma_*\)，并交织共轭的 \(i\Gamma^M\nabla_M\)。味丛与超荷线同时用其 Hermitian 对偶识别。局域配对 \(\overline{(X^c)^{\rm c}}\,Q\) 是对称且非退化的同手征旋量双线性，与原配对相差一个共同常数。固定中性规范收缩后，常数和真空幅并入该支耦合。整体相位可由场重相去掉，留下 \(y\ge0\)；两支可以有不同的 \(y\)。 [原四元数 Clifford 约定及配对唯一性 §2][overlap] · [显式 \(\mathrm{Cl}(1,7)\) 复算][replay]

令 \(Q_L\) 的内手征为正，于是 \(Q_R\) 为负，\(X_R\) 为正、\(X_L\) 为负。采用 \(\bar\Psi i\Gamma^M\nabla_M\Psi-\bar L M R+\mathrm{h.c.}\) 的质量号约定。动能的内项 \(i\gamma_5\otimes D_i\) 在右到左质量图中给 \(-iD_i\) 的对应分块。中性标量及其 Hermitian 共轭分别给 \(\bar Q_L X_R\) 和 \(\bar X_L Q_R\) 的同一实 \(y\)。以 \(R=(Q_-,X_+)\)、\(L=(Q_+,X_-)\) 为顺序，质量图与自伴算符为
\[
M=\begin{pmatrix}-iT_1^*&yI_+\\yI_-&-iT_2\end{pmatrix},
\qquad
\begin{pmatrix}0&M\\ M^*&0\end{pmatrix}_{L\oplus R}.
\]
改为物种顺序 \((Q_+,Q_-,X_+,X_-)\)，对两份负内手征同时用相位 \(i\) 作酉换基，得到
\[
\mathcal A_y=\begin{pmatrix}D_1&yI\\yI&-D_2\end{pmatrix},
\qquad
\Sigma=\operatorname{diag}(\tau,-\tau),\qquad
\Sigma\mathcal A_y=-\mathcal A_y\Sigma .
\]
这给最小的自伴实现。每个未破缺正 Dirac 模的伙伴已经来自原 Weyl 动能，无需增添独立费米子。原三枚 \(Q\) 零模属于 \(\Sigma=+1\)，共轭后的三枚 \(X\) 零模属于 \(\Sigma=-1\)。两份质量符号是一份四维 Dirac 场的两种自伴谱符号，正奇异值每份只计一次。同一个八维不变顶角固定相对号，只有整体系数可以独立赋给两支。 [原连续 KK 提升与正负谱计数][matter] · [旋量表示前提 §2][overlap]

## 3. 全塔质量界和轻支数目

\(D_i\) 在 \(H^1\) 上自伴，紧环面椭圆性给紧预解式。\(yI\) 有界，因此 \(\mathcal A_y\) 在原 \(H^1\) 直和域上也自伴且有紧预解式。下文使用平方的闭二次型 \(\|\mathcal A_y f\|^2\)，型域为该 \(H^1\) 直和域。共同周期框内，在光滑核上平方再延拓成二次型，得到
\[
\mathcal A_y^2=
\begin{pmatrix}D_1^2+y^2&y(D_1-D_2)\\y(D_1-D_2)&D_2^2+y^2\end{pmatrix}.
\tag{1}
\]
所以任一质量 \(m\) 都满足 \(m^2\ge y^2-yh\)。若 \(m\) 已知，则 \(y\le \bigl(h+\sqrt{h^2+4m^2}\bigr)/2\)。 [完整定义域与有界 Clifford 差 §4][overlap]

更强的界来自 \(\Sigma=-1\) 子空间 \(\mathcal H^-\oplus\mathcal H^+\)。令 \(B=T_1-T_2\)。式 (1) 在这里的左下块为 \(y B^*\)，\(Q_-\) 对角块为 \(T_1T_1^*+y^2\)，\(X_+\) 对角块为 \(T_2^*T_2+y^2\)。对任意型域向量 \((u,v)\)，扣除 \(y^2\) 后的期望至少为
\[
g_Q^2\|u\|^2-2yh\|u\|\|v\|.
\]
取数值对称矩阵 \(\left(\begin{smallmatrix}g_Q^2&-yh\\-yh&0\end{smallmatrix}\right)\) 的最小本征值，得到完整质量的下界
\[
m_j^2\ \ge\
y^2-\frac{2y^2h^2}{g_Q^2+\sqrt{g_Q^4+4y^2h^2}}
\ \ge\ y^2(1-h^2/g_Q^2).
\tag{2}
\]
也可对 \(s=m^2-y^2\le0\) 精确消去 \(u\)，此时 \(T_1T_1^*-s\) 在整个 \(\mathcal H^-\) 可逆。剩下的 Schur 方程为
\[
\bigl[T_2^*T_2-s-y^2B^*(T_1T_1^*-s)^{-1}B\bigr]v=0.
\]
故 \(-s\le y^2h^2/(g_Q^2-s)\)，重得式 (2)。这个消元保留了负手征完整预解式的所有重模。因 \(\Sigma\) 与 \(\mathcal A_y\) 反交换，两个 \(\Sigma\) 子空间上平方的正谱按重数配对。\(M\) 的未破缺 Fredholm 指数为 \(3-3=0\)，有界零阶项作为 \(H^1\to L^2\) 的紧扰动保持指数。\(y>0\) 时式 (2) 使 \(\ker M=\{0\}\)，零指数给 \(\ker M^*=\{0\}\)。因此全算符无额外精确零模。

在 \(\Sigma=-1\) 上，三维试探空间 \(0\oplus\ker T_2\) 的平方型恰为 \(y^2\|\cdot\|^2\)，所以 min–max 给 \(m_3\le y\)。在它的正交补中，未破缺平方型至少为 \(G^2\|\cdot\|^2\)，式 (1) 的非对角项型范数至多 \(yh\)。再用 min–max 得
\[
m_4^2\ge G^2+y^2-yh\ge (g_Q-h)^2-h^2/4.
\tag{3}
\]
质量按升序、含复重数计，\(y=0\) 时也计三枚零。只要 \(yh<G^2\)，就恰有三枚质量不超过 \(y\)，并与重支分离。连续改变 \(y\) 时，\(M\) 的奇异值满足 min–max 的 Lipschitz 界 \(|m_j(y')-m_j(y)|\le |y'-y|\)，因为其差在固定 \(H^1\) 域上有此范数。这三枚在连通的轻支区间内延续自 \(y=0\) 的配对零模。\(h=0\) 时式 (2) 和试探上界给三枚质量恰为 \(y\)。

也可从原零模投影直接控制混合。设 \(P=\operatorname{diag}(P_1,P_2)\) 为未破缺核投影。两核等维，两个方向的最大主角正弦相同，且 \(\|(1-P_1)P_2\|\le h/g_Q\)。因此 \(P\mathcal A_yP\) 的正特征值至少为 \(y\sqrt{1-h^2/g_Q^2}\)，与正交补的耦合范数至多 \(yh/g_Q\)。当 \(y+m<G\) 时，正交补上的未破缺算符经范数至多 \(y\) 的扰动后，在 \(m\) 处的预解式范数至多 \(1/(G-y-m)\)。零模 Schur 修正的范数于是至多 \(y^2(h/g_Q)^2/(G-y-m)\)。它也随 \(y\to0\) 相对消失。式 (2) 直接使用无核的负手征块，省去这项从投影下界扣减的损失。 [原两端主角界 §4][overlap]

## 4. 同尺度质量比较与相对号的检验

取 \(g_Q>2618.46559\,\mathrm{GeV}\)、\(h\le130\,\mathrm{GeV}\) 代入式 (2)–(3)。对每支的非零 \(y\)，即使把 \(180\,\mathrm{GeV}\)（上型）与 \(5\,\mathrm{GeV}\)（下型）作为宽松的质量上限，任一上限以内的质量也分别要求 \(y<180.223\) 或 \(y<5.007\,\mathrm{GeV}\)。两区间均满足 \(yh<G^2\)。因此在整个相应幅值区间恰有三枚正质量不超过 \(y\)，其比例满足
\[
\frac{m_1}{m_3},\ \frac{m_2}{m_3}\ >0.99876680 .
\]
界与 \(y\) 无关，覆盖 \(y\to0^+\)。其余全塔质量都大于 \(2487.61652\,\mathrm{GeV}\)。输入 \(y=0\) 时，三枚零质量本身无法匹配任一观测支。 [有理舍入与原色证书复算][replay]

同一 \(1\,\mathrm{TeV}\) 九味参考的六个夸克 Yukawa 分量取现有 \(1\sigma\) 边际盒。遍历该盒，\(y_c/y_t<0.00369\)、\(y_s/y_b<0.01947\)。用同尺度共同的真空归一系数换成每支树级质量时该系数从比值消去。若也采用 \(v=246.22\,\mathrm{GeV}\) 作直接 GeV 换算，则 \(m_t<151\,\mathrm{GeV}\)、\(m_b<2.46\,\mathrm{GeV}\)，落在上述宽松区域。仅需用中间与最重之比，两个支已各自矛盾。这里的比较条件是把正则树级质量算符与同尺度同方案的参考质量直接匹配。若物理匹配包含额外的阈值、波函数重整化、圈级顶角或跑动，则仍需给出这些项对质量比的独立控制。高能正性也沿用未破缺谱的既有处方。凝聚的存在及其对背景的反作用属于另外的动力学输入。 [既有 1 TeV 参考值][reference] · [六味边际盒][input] · [公开输入的表 2][data] · [共同真空归一约定][vev]

若只给定四维零模顶角，并允许重伙伴的四维标量系数独立赋号，则同一零模投影可以对应不同全谱。令重伙伴顶角相对反号，相当于在 \(\mathcal A_y\) 的两个非对角块中把 \(yI\) 换为 \(y\tau\)。再对 \(X\) 乘 \(\tau\)，得到两对角都是 \(+D_i\) 的自伴算符。当 \(h=0\)、\(D_1=D_2=D\) 时，每个正 Dirac 层 \(\lambda\) 的质量为 \(|\lambda-y|\) 与 \(\lambda+y\)，三对原零模仍给 \(y\)。例如抽象 Weyl 塔取 \(y=3000\,\mathrm{GeV}\)，安排三个正层在 \(3000+0.001,\ 3000+1,\ 3000+150\) GeV，其余正层在 \(6000\,\mathrm{GeV}\) 以上，便有三枚来源于重层的轻质量 \(0.001,\ 1,\ 150\) GeV，未破缺间隙仍超过原数值下界。这个谱例检验相对号的必要性。它使用独立的四维伙伴顶角，内手征插入 \(\tau\) 破坏把内外方向相混的八维局域洛伦兹不变性。单个八维 Weyl 标量顶角固定第 2 节的符号。 [原旋量表示条件 §2][overlap] · [有限有理反例][replay]

第一问的规范与电弱匹配、第二问的原生格点三代、第三问的味谱及重子选择、第四问的洛伦兹引力连续统，按原书同一主联络且无事后拟合的验收仍为 \(0/4\)。 [原四问][book] · [《Omega 统一》第十五章][omega]

## 5. 复算

在 `replay` 目录执行 `python3 -B ch39-light-higgs-full-kk-yukawa-singular-mass-gap.py`。使用 Python 3.12.13 和 python-flint 0.9.0，Arb 取 192 位、单线程。程序核对六个固定源的 SHA-256，直接运行既有色谱隙及零模证书，再复算八维 Clifford 符号、有实际混合的有限质量矩阵、相对号反例和边际盒不等式。有混合的有限例沿用原矩形 Weyl 行，\(g_Q=5,g_2=4,h=3,y=1\)。原投影给最小平方质量 \(16/25\)，完整有限矩阵用顺序主子式给 \((16/25,13/20)\) 内的严格包围。连续算符的全谱证明见第 3 节。 [复算脚本][replay] · [原矩形 Weyl 行 §6][overlap]

本次退出码为 0，标准错误为空。以下为新增部分的实际标准输出末七行。

~~~text
Cl(1,7): charge conjugation reverses 8D chirality and the scalar bilinear is symmetric on each original Weyl sector.
Full finite scalar witness: 16/25 < lightest mass squared < 13/20, with two other light masses equal to 1.
Independent mirror sign at h=0: y=3000 gives heavy-origin masses 0.001, 1, 150 GeV.
At y>0, all scalar masses satisfy m/y > 0.99876680, and each of the three light masses is at most y.
For all y, m4 > 2487.61652 GeV. A mass <=180 (<=5) GeV implies y<180.223 (<5.007) GeV.
1 TeV input box: c/t < 0.00369 and s/b < 0.01947. At v=246.22 GeV, t<151 and b<2.46 GeV.
Full KK arithmetic replay passed.
~~~

[source]: https://github.com/the-omega-institute/trureturing-experiments/tree/7a09d7d46f49a319378f27a5b498c11fb7bd0f89/experiments/ch39-omega-research
[color]: ch39-light-periodic-higgs-positive-color-forces-quark-gap.md
[overlap]: ch39-stable-kernel-light-higgs-yukawa-gap.md
[matter]: ch39-native-dirac-tower-gauge-threshold-projection.md
[reference]: ch39-light-yukawa-magnetic-targets.md#输入与适用范围
[input]: ch39-four-site-physical-cap-window.py
[data]: https://arxiv.org/html/2510.01312v2#Sx1.T2
[vev]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch34-s14-lorentz-and-standard-model-octave.md
[book]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md
[replay]: ch39-light-higgs-full-kk-yukawa-singular-mass-gap.py
