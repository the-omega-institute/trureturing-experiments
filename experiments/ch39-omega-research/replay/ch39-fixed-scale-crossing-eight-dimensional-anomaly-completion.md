# 固定尺度三代交点的八维局部反常补全

在相邻步对 Serre 模型中，保留共同自旋 \(0011\)、原五个费米子塔及其全部扭转。加入两份与原场反八维手征的完整标准模型味单态家族，分别张量 \(P_T\) 与 \(P_T^{-1}\)。任意标准模型和 \(SU(2)_F\) 曲率及任意切丛曲率下，合计八维局部反常多项式 \(I_{10}\) 恒为零。两份旁观者在半周附近均有正质量隙。在原 \(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\) 与精确 \(\mu_*=\mu_0e^{L_*}\) 上，扩展模型有一个光滑稳定相位，使每种带荷表示仍恰有三个同手征零模，三支逆耦合同时相等且在 \((38,39)\) 内。这里的规范场表取原四维规范零模。 [给定实验树 e53f2fe3be48d5edcc2d761d286034c7574a4171][snapshot] · [原固定尺度 §3–6][fixed] · [八维场表与反常动机 §3][su5]

## 1. 场表和五阶平坦线

在标记四环面上令 \(v_i=e_i\)（\(1\le i\le4\)）、\(v_5=-\sum_{i=1}^4v_i\)、\(Rv_i=v_{i+1}\)，度量 \(G_0=I-J/5\)，主极化 \(f=(0,1,-1,0,1,0)\) 按 \(12,13,14,23,24,34\) 排列。取
\[
 e=e^3-e^4,\qquad \sigma=e/2\bmod\Lambda^*,\qquad
 \theta_q(d)=\sigma+qd e,\qquad d=x-y\bmod1 .
\]
\(\sigma\) 在前四周期上的位为 \(0011\)。原场为正八维手征，味块取相邻步对族 \(Z(u)=\{u(v_i+v_{i+1})\}\) 所定的 \(E_u\) 或 \(E_u^\vee\)。原五个规范表示分别为 \(Q,U=u^c,D=d^c,L,E=e^c\)，超荷 \(q=6Y\) 依次为 \(1,-4,2,-3,6\)。在稳定区，\(SU(2)\) 平行交错式识别两种味块。负内手征平方是协变 Laplacian，不可约性排除平行截面。平坦张量保持物理取向下的 Dirac 指标 \(3\)，所以原场逐表示的内核为 \((3,0)\)。可选的原中性场规范权重为零，其 \(SU(2)_F\) 双重态对下述度十局部反常也为零。 [固定尺度 §1、3][fixed] · [碰撞谱 §2–3][spectrum]

旧 SU(5) 方案以沿 \(v_1\) 的共同反周期边界为旁观者开隙。对原五塔和原短线角色，该自旋条件落在整条相位圆排除一圈交点的 14 种之内。本补全用旁观者的平坦线开隙，物理自旋仍取 \(0011\)。 [旧补全的边界选择 §3][su5] · [共同自旋排除 §3–4][spin-bound]

新增两个独立复 Weyl 家族，每份都是上述五个 SM 表示各一份的直和，味单态，且八维手征均为负。以 \(j\in\mathbb Z/5\) 标记在五步上同取 \(j/5\bmod1\) 的平坦线，其前四周期协向量为 \(p_j=(j/5)\boldsymbol1\)。两份家族指定为 \(P_T\) 与 \(P_T^{-1}\)，其中
\[
 T=(4,3,2,1)/5,\qquad (R-I)T=-v_1,\qquad
 f(T,\cdot)=(-1,-1,4,-1)/5.
\]
按 \(e^{2\pi i f(T,v)}\) 取和乐时 \(P_T\) 对应 \(j=4\)，其逆对应 \(j=1\)。若用 \(-T\) 或采用相反的极化同态号，两条线交换。完整家族内各表示共用同一条新增平坦线，仍各取原来的超荷位移 \(qd e\) 和共同 \(\sigma\)。八维场表的反常符号取决于手征，两新增家族若一正一负，其贡献就彼此相消，原反常仍在。 [主极化和乐约定 §1–2][characters] · [旋转固定线计算 §4][spectrum] · [分组用原超荷根 §1–2][polarized]

| 场 | 色、弱表示 | \(q=6Y\) |
| --- | --- | ---: |
| \(Q\) | \((\mathbf3,\mathbf2)\) | 1 |
| \(U=u^c\) | \((\overline{\mathbf3},\mathbf1)\) | −4 |
| \(D=d^c\) | \((\overline{\mathbf3},\mathbf1)\) | 2 |
| \(L\) | \((\mathbf1,\mathbf2)\) | −3 |
| \(E=e^c\) | \((\mathbf1,\mathbf1)\) | 6 |

固定线的分类可从五步关系直接读出。\(R\) 不变迫使五个步值相同，它们的和为零模一，所以共同值是 \(j/5\)。四个非零固定角色都恰为五阶，逐个是单点旋转轨道。取逆后只有 \(\{\pm1\},\{\pm2\}\) 两种，用旋转无法互换。整个 \(\operatorname{Pic}^0(X)[5]\) 有 \(5^4=625\) 个角色，另外 620 个分成 124 条长度五的轨道。两条线组成的旋转不变集合只能用固定线。给定有序五步与 \(f\)，可以用 \(T\) 的极化像选出无序对 \(\{\pm1\}\)。将起始步换成 \(R^k v_1\) 给同一个环面点，因为 \(R^kT\equiv T\)。同一对也由 \(u=0\) 的已证平坦双对偶选出。仅要求“非零且固定”容许两种逆对。将选定的两条线赋给新增八维场是模型输入。旋转固定性指平坦和乐。共同自旋 \(0011\) 在 \(C_5\) 下有五个不同拉回，源文的真正五阶自旋提升适用于固定的周期自旋。 [固定点与自旋提升 §1、4][characters] · [相邻步碰撞 §2][fixed]

## 2. 每份 Weyl 的完整 Dirac 重数

以 \(R_X^2G_0\) 为内度量，\(M_{\rm KK}=2\pi/R_X\)。对给定的 \(j,q,d\)，令 \(\alpha=p_j+(\tfrac12+qd)e\) 取任一实提升，令
\[
 Q_*(t)=|t|^2+\left(\sum_{i=1}^4t_i\right)^2,\qquad
 s_n(q,d,j)=Q_*(n+\alpha),\quad n\in\mathbb Z^4 .
\]
物理质量为 \(M_{\rm KK}\sqrt{s_n}\)，取 \(n+\alpha\) 的 Fourier 约定与取 \(n-\alpha\) 给相同多重集。对每一个 \(s>0\)，**单份八维 Weyl、单个 SM 规范多重态**的四维 Dirac 重数是
\[
 m_{q,j,d}(s)=2\,\#\{n\in\mathbb Z^4:Q_*(n+\alpha)=s\}.
\]
平方算子在两维内负手征旋量空间上是 \(s_n\) 乘恒等。在正质量处归一化 Clifford 作用将两维内负手征与两维内正手征互为等距配对。八维 Weyl 分支于是每个动量形成两个四维 Dirac 多重态。八维手征反向会交换外部左右手分支，正谱计数相同。若 \(s_n=0\)，两内手征空间各有两维，故出现两个外左、两个外右的质量零多重态，即两对零质量的矢量型手征对。零动量的存在充要条件是 \(\alpha\in\Lambda^*\)，且满足时只有一个动量。表和公式按完整规范多重态计数，若按分量计数须另乘其色弱维数。 [正方谱与平坦计数 §2–3][spectrum]

等价的全谱生成法是令 \(\alpha_a=\alpha(v_a)\)，取
\[
 m_{q,j,d}(s)=2\,\#\big\{t\in\mathbb R^5 : t_a\equiv\alpha_a\bmod1,\
 \textstyle\sum_a t_a=0,\ \sum_a t_a^2=s\big\},\quad s>0.
\]
若 \(D\) 是五个 \(\alpha_a\) 的公分母，设 \(h_a=D\alpha_a\)。则任意平方壳 \(s>0\) 的重数是
\[
 2[z^0 v^{D^2s}]\prod_{a=1}^5
 \left(\sum_{m\in\mathbb Z} z^{Dm+h_a}v^{(Dm+h_a)^2}\right).
\]
每个给定平方截断只有有限项。这两式给任意相位或任意有理相位下的逐壳重数。把第三、四坐标交换后再整体取负的格等距变换，将 \(p_j+(\tfrac12+qd)e\) 送到 \(-p_j+(\tfrac12+qd)e\)。两互逆角色对所有 \(d\) 和每种 \(q\) 都严格等谱。因此指定的两份旁观者相加时，上式的正谱重数再乘二。 [格范数及谱定义 §3][spectrum] · [复算][replay]

在 \(d=1/2\)，奇荷 \(Q,L\) 的总自旋及超荷角色是零，偶荷 \(U,D,E\) 的角色为 \(e/2\)。求最低平方壳时，将五步值化为 \([0,1)\) 中的残数 \(r_a\)，置 \(h=\sum_a r_a\)。最优提升各值的最大差至多一，否则从最大值减一、给最小值加一会降低范数。由实和为零，除全零解外各值都在 \((-1,1)\)，故须从 \(h\) 个残数减一。每次代价为 \(1-2r_a\)，最小值由最大的 \(h\) 个残数取得。下表列出每份 Weyl 的完整有限前缀 \(0<s\le3\)，记 \(s\mapsto m(s)\)。最低平方壳和重数亦由复算逐表示验证。 [五步平衡提升 §2][polarized] · [谱壳复算][replay]

| 固定线 | 规范多重态 | 零质量手征对 | 正平方壳及每份重数 |
| --- | --- | ---: | --- |
| \(j=0\) | \(Q,L\) | 2 | \(2\mapsto40\) |
| \(j=0\) | \(U,D,E\) | 0 | \(1/2\mapsto4,\ 3/2\mapsto12,\ 5/2\mapsto24\) |
| \(j=\pm1\) | \(Q,L\) | 0 | \(4/5\mapsto10,\ 14/5\mapsto60\) |
| \(j=\pm1\) | \(U,D,E\) | 0 | \(3/10\mapsto2,\ 13/10\mapsto12,\ 23/10\mapsto22\) |
| \(j=\pm2\) | \(Q,L\) | 0 | \(6/5\mapsto20\) |
| \(j=\pm2\) | \(U,D,E\) | 0 | \(7/10\mapsto6,\ 17/10\mapsto16,\ 27/10\mapsto20\) |

对于 \(j\ne0\)，前两个动量坐标恒为 \(j/5\bmod1\)，故全相位圆中
\[
 s_n\ge 2\,\operatorname{dist}(j/5,\mathbb Z)^2>0.
\]
在 \(|d-1/2|\le1/100\)，每个动量的归一化质量由三角不等式至多移动 \(|q|\sqrt2\,|d-1/2|\)。所有五荷、所有非零固定线均有
\[
 \sqrt{s_n}\ge\sqrt{3/10}-6\sqrt2/100>\sqrt{1/5}.
\]
所以这个闭带每个旁观者的质量严格大于 \(M_{\rm KK}/\sqrt5\)。平坦线为平凡时，零层的条件为 \(1/2+qd\in\mathbb Z\)。半周处每份平凡旁观者给 \(Q,L\) 各两对零质量矢量型多重态。 [原谱的角色 Lipschitz 界 §2][spectrum] · [区间复算][replay]

## 3. 八维规范及混合局部反常

用 \(q\) 为整数荷定义
\[
 (g_3,g_2,z)\longmapsto
          \operatorname{diag}(z^{-2}g_3,z^3 g_2)\in SU(5),\qquad
 \mathcal R=\Lambda^2\mathbf5\oplus\overline{\mathbf5}.
\]
将 \(\mathcal R\) 沿此同态限制，恰得五个 SM 表示 \(Q,U,D,L,E\)，表示也通过 \(S(U(3)\times U(2))\)。这个限制仅用于计算特征形式。四维跑动的规范场是原来的 SM 零模。 [表示分解 §1–3][su5] · [原零模规范匹配 §3–4][fixed]

记 \(\operatorname{ch}_k\) 为实形式度 \(2k\) 的项。若 \(x_a\) 为基本表示的曲率根，令 \(p_k=\sum_a x_a^k\)，则 \(p_1=0\)。\(\mathcal R\) 的根为 \(x_a+x_b\)（\(a<b\)）和 \(-x_a\)，故
\[
 \operatorname{Tr}_{\mathcal R}X=0,\qquad
 \operatorname{Tr}_{\mathcal R}X^3=(5-4)p_3-p_3=0,\qquad
 \operatorname{Tr}_{\mathcal R}X^5=-12p_5+10p_2p_3.
\]
这些迹等式作为不变多项式成立，可限制到任意 SM 曲率并用极化得到所有混合项。在超荷生成元 \(\operatorname{diag}(-2,-2,-2,3,3)\) 上，单份 \(\mathcal R\) 的五次迹为 \(4710-390=4320\)。原味双重态使它成为 \(8640\)。 [SU(5) 迹及符号 §3][su5] · [精确复算][replay]

用 \(\mathcal D\) 表示 \(SU(2)_F\) 基本表示，\(t,-t\) 为其曲率根。味基本与对偶的特征形式相同，因此即便逐表示按原表取不同符号，原场的特征形式仍为 \(\operatorname{ch}(\mathcal R)\operatorname{ch}(\mathcal D)\)。平坦线在局部的 Chern 形式等于 \(1\)，含共同自旋在内的扭转也无新增曲率。两份反八维手征分别贡献负的一份 \(\mathcal R\)。采用复 Weyl 的指数公式，完整和为
\[
 \begin{aligned}
 I_{10}
 &=\big[\widehat A(T_{\rm spacetime})\,
 \operatorname{ch}(\mathcal R)
       \big(\operatorname{ch}(\mathcal D)-2\big)\big]_{10},\\
 \operatorname{ch}(\mathcal D)-2&=t^2+t^4/12+\cdots .
 \end{aligned}
\]
由于 \(\widehat A=1-p_1(T)/24+(7p_1(T)^2-4p_2(T))/5760+\cdots\) 只有 \(4k\) 度，度十只能出现 \(t^2\operatorname{ch}_3(\mathcal R)\)、\(t^4\operatorname{ch}_1(\mathcal R)/12\) 和 \(-p_1(T)t^2\operatorname{ch}_1(\mathcal R)/24\)。三个项分别为零。这个形式恒等式覆盖任意四个规范因子及任意八维切丛曲率，包含纯规范、混合规范及混合引力项。纯引力在形式度十没有 \(\widehat A\) 项。可选的 SM 中性味双重态同样只有 \(4k\) 度。 [Alvarez-Gaumé–Witten 指数多项式 §3][agw] · [带符号的独立 Cartan 系数复算][replay]

旁观者的 \(P_T^{\pm1}\) 在本计算中是固定、非动力学和乐。如果赋予两份旁观者相同的额外 \(U(1)\) 电荷而原场中性，就会出现该 \(U(1)\) 的非零五次迹。如果额外 \(U(1)\) 对两份赋相反单位荷、原场中性，局部多项式仍相消，因为新增特征因子变为 \(e^c+e^{-c}\)，其中 \(c=F/(2\pi i)\)，其差与 \(\operatorname{ch}(\mathcal D)\) 只有 \(4k\) 度。一般背景或规范化选择须指定所用群与荷。局部恒等式留下纯味及混合的大规范变换、离散或扭结背景的全局反常判定，以及相互作用格点 Weyl 测度的构造。 [反常公式][agw] · [原格点验收][book]

## 4. 固定能量的全塔交点

沿用有限固有时处方，记 \(\mu_0=10^3\,\mathrm{GeV}\)、\(a=(M_{\rm KK}/\mu)^2\)、\(b=(M_{\rm KK}/\mu_0)^2\)，单层权
\[
 w(s)=\frac12\int_a^b e^{-\tau s}\frac{d\tau}{\tau},
 \qquad w(0)=\log(\mu/\mu_0).
\]
对原 Serre 塔记 \(W_o,W_e\) 为半周两组的逐表示权。旁观者权 \(W_o^{\rm sp},W_e^{\rm sp}\) 各自已经求和两份家族，每层按上述正 Dirac 重数乘 \(w(s)\)。在指定非零选择没有零层。奇偶组的单 Dirac 多重态系数和为
\[
 B_o=(8/15,8/3,4/3),\qquad B_e=(32/15,0,4/3).
\]
其中一般表示的一圈系数为 \((q^2d_3d_2/45,\;4d_3T_2/3,\;4d_2T_3/3)\)，\(T_{\rm fund}=1/2\)。每种旁观者的四维正质量 Dirac 模按同系数进阈值，与其母场的八维手征符号无关。 [原热权与一圈约定 §3–4][fixed]

设 \(A_i=4\pi/g_i^2\)、\(g_1=\sqrt{5/3}\,g_Y\)、\(A^0\) 取 \(g(\mu_0)=(0.467453,0.63811,1.0583)\)，\(b^{\rm SM}=(41/10,-19/6,-7)\)。在 \(d=1/2\)，写 \(S_{o,e}=W_{o,e}+W_{o,e}^{\rm sp}\)，则
\[
 A=A^0-\frac{b^{\rm SM}\log(\mu/\mu_0)+B_o S_o+B_e S_e}{2\pi}.
\]
令 \(P=(5,3,-8)\)。有 \(P\cdot\boldsymbol1=0\)、\(P\cdot B_o=P\cdot B_e=0\)、\(P\cdot b^{\rm SM}=67\)。因此三支相等必有
\[
 L_*=\frac{2\pi P\cdot A^0}{67},\qquad \mu_*=\mu_0e^{L_*}.
\]
这个式子已是原模型的精确交点能量。取 \(D^0_{23}=A_2^0-A_3^0\)，在该能量 \(D_{23}=0\) 等价于
\[
 S_o-S_e=W_*=
 \frac{2\pi D^0_{23}-(23/6)L_*}{4/3}.
\]
由 \(P\cdot A=5D_{12}+8D_{23}\)，两式一起充要。用原数值按有理输入算得 \(14.27147026<W_*<14.27147028\)，\(\mu_*/\mathrm{GeV}\in(669943233741440.89,669943233741440.90)\)，
\[
 891.21806465215654<a_*<891.21806465215655,\qquad b=4\times10^{26}.
\]
[原消元和中心输入 §4][fixed] · [复算][replay]

对两份旁观者的任何一组，负内手征平方为秩四平坦协变 Laplacian。Kato 半群支配给 \(K(1)\le4\sum_{n}e^{-Q_*(n)}<100\)，末界可用 \(Q_*(n)\ge |n|^2\ge\sum_i|n_i|\) 得到。对谱下界 \(s\ge g>0\) 有
\[
 \frac12\int_{a_*}^b K(\tau)\frac{d\tau}{\tau}
 \le \frac{50e^{-(a_*-1)g}}{a_*g}.
\]
此界同时适用于截去零层的子塔。半周处用表中的最小平方隙，\(j=\pm1\) 的偶荷界小于 \(2\times10^{-117}\)，\(j=\pm2\) 的偶荷界小于 \(2\times10^{-272}\)。相应的奇荷权严格小于偶荷权。确切地说，偶荷的最低壳有重数 \(m_e=4\) 或 \(12\)，其在 \([a_*,a_*+1]\) 上已贡献至少 \(m_e e^{-(a_*+1)g_e}/(2(a_*+1))\)，大于奇荷全塔的上界。故
\[
 -2\times10^{-117}<\Delta_{\{\pm1\}}<0,\qquad
 -2\times10^{-272}<\Delta_{\{\pm2\}}<0,\qquad
 \Delta=W_o^{\rm sp}-W_e^{\rm sp}.
\]
同一逆对的两条线全谱相等。如果两份家族独立选择四个非零固定角色中的任一条，两个单线改变量相加，仍有 \(-2\times10^{-117}<\Delta<0\)。在整条 \(|d-1/2|\le1/100\) 带上，每一表示的两份新增权均小于 \(1.4\times10^{-78}\)。 [半群迹支配 §4][fixed] · [Hess–Schrader–Uhlenbrock][kato] · [区间复算][replay]

源相邻步对族在 \(u=0\) 的平坦极限为 \(P_T\oplus P_T^{-1}\)，两原塔的权各小于 \(10^{-25}\)。在 \(u=1/2\) 的平凡平坦极限，原奇荷塔的四个极限零层给 \(4L_*\)，而偶荷权小于 \(10^{-170}\)。所以
\[
 (W_o-W_e+\Delta)(0)<W_*,
 \qquad (W_o-W_e+\Delta)(1/2)>108>W_* .
\]
内部半稳定相位也是上述两种符号类型，取决于其平坦双对偶是否平凡。源谱证书以有限点截断和 Kato–Sobolev 估计给逐层收敛，以统一热迹包络延拓有限窗积分。于是 \(W_o-W_e+\Delta\) 在闭区间连续，等于 \(W_*\) 的相位至少一个，且每个这样的相位都在光滑稳定区。因 \(\Delta<0\)，它满足 \(W_o-W_e=W_*-\Delta>W_*\)，与原五塔的半周交点相位不同。这里的光滑性指联络和局部谱权。交点相位数值、唯一性和沿 \(u\) 横截性尚未求得。不同非零选择的存在结论逐一成立，各自可取自己的 \(u_*\)。 [稳定性、谱连续性和原端点 §1–4][fixed] · [谱收敛 §2][spectrum]

在所求相位，原偶荷塔的秩二 Gram 界给 \(W_e<10^{-12}\)。色支的公共值为
\[
 A_* = A_3^0+\frac{7L_*-(4/3)W_*-(8/3)(W_e+W_e^{\rm sp})}{2\pi}.
\]
代入全塔界仍严格有 \(38<A_*<39\)。若允许任何一份旁观者用平凡平坦线，在原相同中心边界处把零质量对的贡献计入一圈系数，等价于赋 \(w(0)=L_*\)。该份奇荷至少增加 \(2L_*\)，其偶荷只有重谱，权小于 \(6\times10^{-195}\)。对每个稳定 \(u\)，原 \(W_o-W_e>-10^{-12}\)，所以只要有一份平凡旁观者，\(S_o-S_e>54>W_*\)。此时半周条件在同一匹配约定下排除交点，并伴有额外的零质量矢量型对。 [原偶荷 Gram 界 §5][fixed] · [区间复算][replay]

## 5. 实际黎曼零点与原四问

按重数记实际正非平凡黎曼零点纵坐标 \(\gamma_n\)。仍用 \(\vartheta_D=\arccos(1-D/1734)\) 和
\[
 (x_n,y_n)=\frac{\gamma_n}{2\pi}
 (\vartheta_{724}-\vartheta_{244},\,\vartheta_{804}-\vartheta_{244})\bmod1,\qquad
 (u_n,d_n)=(x_n,x_n-y_n).
\]
原双钟的二维 Haar 等分布以固定代数频率和零点 Weyl 平均推出，适用于全部实际正非平凡零点的纵坐标，无需 RH。对任意预定 \(\varepsilon>0\)，在本次扩展交点周围取稳定区内的开矩形 \(I\)，且 \(|d-1/2|<1/100\)。完整热权连续，故可使矩形内各支为正且 \(\max_i A_i-\min_i A_i<\varepsilon\)。每个命中都有原三重同手征核及旁观者质量隙，尺度均为同一个 \(M_{\rm KK},\mu_*\)。命中这个矩形的编号有自然密度 \(\operatorname{area}(I)>0\)，全部满足条件的编号至少有此正下密度。每个固定选择都可取其各自的矩形。 [原双钟等分布与纵坐标编号 §6][fixed] · [Weyl 估计所用 Ford–Zaharescu](https://arxiv.org/abs/math/0405459v2)

在 RH 下，还可将已有短高段证书的任意盒中心覆盖应用于本次交点。稳定区的原谱权关于 \((u,d)\) 局部 Lipschitz。新增塔由显式平坦动量和同一半群支配获得同样性质。具体地，记某塔的归一化质量升序列为 \(v_k\)。局部一致的逐层常数 \(B\) 给 \(|v_k(z)-v_k(z')|\le B\|z-z'\|_\infty\)。求 \(e^{-\tau v^2}\) 的导数并用中值定理，逐层上界可取
\[
 2B\sqrt{\tau}\,\|z-z'\|_\infty
       (e^{-\tau v_k(z)^2/2}+e^{-\tau v_k(z')^2/2}).
\]
求和后由统一的 \(K(\tau/2)\) 包络在 \([a_*,b]\) 上积给有限常数。取扩展交点的闭稳定盒半径 \(0<\rho\le1/100\)，收小到三支正。于是对每个 \(\nu>0\)，在每个充分高的 \((T,T+(\log T)^\nu)\) 内至少有一个实际零点，其固定尺度极差至多 \(L\max(4,2762/\nu)/\log\log T\)，\(L\) 为盒内逆耦合差的 Lipschitz 常数。这里的存在和密度结论都不确定首命中编号或实际零点上的精确零残差。 [任意中心的覆盖与 RH 计数 §2–4][rh]

本报告的场表是给定五塔实验外加两份旁观者，原五塔证书按其本身的场表引用。所证明的是指定中心输入及一圈有限固有时模型的连续谱交点和八维微扰局部反常相消。按同一主联络、无事后拟合的验收，规范及电弱能标、相互作用格点手征三代、汤川谱与质子稳定、引力与暗能量四问均开放，完成数为 \(0/4\)。 [《量子计算的几何直觉》§33.9.4][book] · [《Omega 统一》§15.3][omega]

## 6. 复算

在 replay 目录，用 Python 3.12.13 和 python-flint 0.9.0 运行以下命令。默认入口对本地九份输入核对 SHA-256，并重放原固定尺度证书。新检查枚举五阶角色和格壳，逐项验证带手征符号的独立 Cartan 单项式系数，并以单线程 192 位 Arb 核对两个固定尺度、全塔上界、端点符号和正性。关于任意曲率的多项式恒等、稳定联络和实际零点的量词由上述证明给出。 [复算程序][replay]

~~~sh
python3 -B ch39-fixed-scale-crossing-eight-dimensional-anomaly-completion.py
~~~

实际执行退出 0，标准错误 0 字节。含末行换行的标准输出为 2682 字节，SHA-256 为 f9c3c9dc36c89b5945ff0093afd931149ea2f324b714bb014c51640d1b4fb327。单份塔可按角色 \(j\)、整数荷 \(q\)、有理差钟 \(d\) 和无量纲平方能量截止查询。以下实际例返回零对数 0，随后是 \(4/5\) 处 10 层和 \(14/5\) 处 60 层。把参数换成 \(0,1,1/2,0\) 则返回两对零层。 [复算程序][replay]

~~~sh
python3 -B ch39-fixed-scale-crossing-eight-dimensional-anomaly-completion.py --shells 4 -3 1/2 3
~~~

[snapshot]: https://github.com/the-omega-institute/trureturing-experiments/tree/e53f2fe3be48d5edcc2d761d286034c7574a4171/experiments/ch39-omega-research
[fixed]: https://github.com/the-omega-institute/trureturing-experiments/blob/4a0fd49b801d95db84805d4a145287d4cba1ca04/experiments/ch39-omega-research/replay/ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md
[su5]: ch39-native-su5-gut-extension-test.md#3-八维场表全部三次顶角与反常
[spectrum]: ch39-instantonic-collision-twist-spectrum.md
[characters]: ch39-cyclic-serre-family-characters-and-ckm.md
[polarized]: ch39-polarized-adjacent-step-derives-spin-and-charge-line.md
[spin-bound]: https://github.com/the-omega-institute/trureturing-experiments/blob/e93a258ff17c1aafaf03cad655971f3cfa9cd962/experiments/ch39-omega-research/replay/ch39-equivariant-low-spectrum-spin-gauge-obstruction.md
[rh]: ch39-rh-shrinking-tolerance-fixed-scale-actual-crossings.md
[agw]: https://doi.org/10.1016/0550-3213(84)90066-X
[kato]: https://doi.org/10.4310/jdg/1214435380
[book]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#153-四座精炼的开放问题路标
[replay]: ch39-fixed-scale-crossing-eight-dimensional-anomaly-completion.py
