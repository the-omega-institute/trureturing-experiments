# 非零弱 Cartan 通量、七权三正手征零模与平坦欧氏引力

固定公开提交 `489e28ec4b6873a4b5be0c553da39b191c4d3c27` 的三条整味通量。取超荷类 \(\lambda=0\)，弱 Cartan 通量 \(\rho=dy_1\wedge dy_3\)。对任意正的味与弱动能系数，都可选一张显式平坦度量，使两个扇区的非零应力逐点相消。单一组行列式一的有理味和乐同时适用于全部 16 种自旋结构。七个公开 SM 权逐色或无色各有三枚正手征零模，负手征核为空。在同一常曲率分裂模型内，零总应力与七权精确 \((3,0)\) 强制 \(\lambda=0\)。以下是书面证明和精确复算。 [固定 SU(3) 味通量](https://github.com/the-omega-institute/trureturing-experiments/blob/489e28ec4b6873a4b5be0c553da39b191c4d3c27/experiments/ch39-omega-research/replay/ch39-su3-cartan-exact-three-chiral-gravity.md) · [固定七权分解](https://github.com/the-omega-institute/trureturing-experiments/blob/489e28ec4b6873a4b5be0c553da39b191c4d3c27/experiments/ch39-omega-research/replay/ch39-parallel-em-flavor-seven-weight-image.md)

## 1. 取向、规范线与曲率

在 \(T^4=\mathbb R^4/\mathbb Z^4\) 上沿用源文 \(y=(x_1,x_4,x_2,x_3)\)。该置换有两个逆序。以下用 \(e_{ab}=dy_a\wedge dy_b\)，以 \(\int d^4y=1\) 定向，记 \(q(u,v)=\int u\wedge v\)。因此 \(e_{13}\) 在原 \(x\) 标记中是 \(dx_1\wedge dx_2\)。固定通量和新弱通量为
\[
z_1=e_{13}-e_{24},\qquad z_2=e_{14}+e_{23}+e_{24},
\qquad z_3=-e_{13}-e_{14}-e_{23},\qquad \rho=e_{13}.
\]
三条味通量之和为零，\(q(z_i,z_i)=2\)，\(q(z_i,z_j)=-1\) 对 \(i\ne j\)。由 \(e_{13}\wedge e_{24}=-d^4y\) 得 \(q(\rho,\rho)=0\) 和 \((q(z_i,\rho))_{i=1}^3=(1,-1,0)\)。

设 \(A,R\) 是公开七权模型的两条线，\(\lambda=c_1(A),\rho=c_1(R)\)。SM 群用 \(S(U(3)\times U(2))\) 表示，定义丛为 \(V=A^{-1}\otimes\mathbb C^3\) 和 \(W=(A\otimes R)\oplus(A^2\otimes R^{-1})\)。取 \(A\) 为平凡线及平凡联络，\(V\) 因此平凡，\(W=R\oplus R^{-1}\) 是行列式一的弱丛，其曲率特征值为 \(-2\pi i(\rho,-\rho)\)。在由 \(y_1,y_3\) 张成的坐标二环面上，弱本征线的陈数为 \(+1,-1\)。弱曲率非零，单位荷整通量为一。色和超荷曲率都为零。

一般情形的覆盖映射为 \((g_3,g_2,u)\mapsto(u^{-2}g_3,u^3 g_2)\)。将曲率写成实二形式 \(iF/(2\pi)\) 时，\(U(1)_{6Y}\) 的单位荷曲率是 \(\lambda/2\)，因为 \(V\) 的中心曲率为 \(-\lambda\)。弱生成元 \(2T_3=\operatorname{diag}(1,-1)\) 的系数为 \(\rho-\tfrac12\lambda\)，即 \(W\) 两个特征曲率去掉共同的 \(3\lambda/2\) 后的首项。用物理生成元 \(Y,T_3\) 写某个权的实曲率时，其值为 \(6Y(\lambda/2)+(2T_3)(\rho-\tfrac12\lambda)\)。在商群上 \(\lambda/2\) 可半整。在本见证上可直接取直积群联络。七权的未扭曲陈类为
\[
\begin{array}{c|rrrrrrr}
 &Q_+&Q_-&L_+&L_-&u^c&d^c&e^c\\ \hline
\eta & \rho & \lambda-\rho & \rho-2\lambda & -\lambda-\rho
     &-2\lambda&\lambda&3\lambda .
\end{array}
\]
味选择记作 \(\epsilon=+1\)（基本）或 \(-1\)（反基本），每个弱双重态共用一个选择。扭曲线的通量是 \(\eta+\epsilon z_i\)。 [七权与覆盖归一化](https://github.com/the-omega-institute/trureturing-experiments/blob/489e28ec4b6873a4b5be0c553da39b191c4d3c27/experiments/ch39-omega-research/replay/ch39-parallel-em-flavor-seven-weight-image.md)

对任意整通量 \(c=\sum c_{ij}e_{ij}\) 和平坦增量 \(h\)（单位为周），使用源文的三角规范
\[
\nabla=d-2\pi i\Big(\sum_{i<j} c_{ij}y_i\,dy_j+h\Big),\qquad
\psi(y+v)=\exp\Big(2\pi i\sum_{i<j}c_{ij}v_i y_j\Big)\psi(y).
\]
整数性使平移满足余循环条件，势的平移差与乘子的对数微分相消。此式给出全局酉线，\(F=-2\pi i c\)，并与张量及对偶相容。味线取 \(c=z_i\)，令三条 \(h_i\) 的和为零，行列式联络即平凡。弱线 \(R\) 取 \(c=\rho,h=0\)。

## 2. 包含味与 SM 应力的显式平坦解

各规范简单因子用正内积 \(-\operatorname{tr}\)（定义表示），作用动能系数记 \(k_F,k_W>0\)。色与超荷也各取正系数。把总应力除去 \((2\pi)^2 k_F\) 后，得到 \(\sum_i T(z_i)+tT(\rho)\)，其中 \(t=2k_W/k_F\)。因子二来自弱曲率的两个本征值。色与超荷的曲率均为零。单条线的应力按 \(T(c)_{ij}=c_{ik}G^{k\ell}c_{j\ell}-G_{ij}c_{k\ell}c^{k\ell}/4\) 计算。

令
\[
a=\frac{1+\sqrt{9+8t}}2,\quad A_g=\begin{pmatrix}a&1\\1&2\end{pmatrix},
\quad d=2a-1,\quad B_g=A_g/d,\quad G=\operatorname{diag}(A_g,B_g).
\]
因为 \(a>2\)，两块正定且 \(\det G=1\)。令 \(H=B_g^{-1}=\left(\begin{smallmatrix}2&-1\\-1&a\end{smallmatrix}\right)\)。四条形式都只有混合项 \(\sum M_{ij}dy_i\wedge dy_{2+j}\)，矩阵依次为
\[
M_1=\begin{pmatrix}1&0\\0&-1\end{pmatrix},\quad
M_2=\begin{pmatrix}0&1\\1&1\end{pmatrix},\quad
M_3=-M_1-M_2,\quad M_\rho=\begin{pmatrix}1&0\\0&0\end{pmatrix}.
\]
所有矩阵对称。设 \(X=\sum_i M_i H M_i^{\mathsf T}+t M_\rho H M_\rho^{\mathsf T}\)。直接乘得
\[
X=\begin{pmatrix}2+2a+2t&a+1\\a+1&2a+2\end{pmatrix}=(a+1)A_g,
\]
其中等式用 \((a-2)(a+1)=2t\)。加权曲率缩并 \(c_{\mu\rho}G^{\rho\sigma}c_{\nu\sigma}\) 因而为 \(\operatorname{diag}(X,X/d)=(a+1)G\)，去迹值恰为零。

当 \(k_W=k_F\) 时 \(a=3\)，显式有理体积一度量和单个弱线的应力为
\[
G=\operatorname{diag}\!\left(\begin{pmatrix}3&1\\1&2\end{pmatrix},
\frac15\begin{pmatrix}3&1\\1&2\end{pmatrix}\right),\qquad
T(\rho)=\operatorname{diag}\!\left(\frac15\begin{pmatrix}4&-2\\-2&-4\end{pmatrix},
\frac1{25}\begin{pmatrix}4&-2\\-2&-4\end{pmatrix}\right).
\]
味应力除去共同因子后为 \(-2T(\rho)\)，弱应力为 \(+2T(\rho)\)。因此两扇区各有非零应力。全部曲率常数且在局部 Cartan 平凡化中与势对易，\(d_{\mathcal A}F=d_{\mathcal A}*F=0\)。平坦度量的 Ricci 张量为零。四维纯 Yang–Mills 应力无迹，平坦 Einstein 方程要求宇宙常数 \(\Lambda_{\rm cos}=0\)，在该值下任意正引力耦合都满足方程。

## 3. 两个手征核与全部自旋结构

扭曲 Dirac 指标为 \(I_i=q(\eta+\epsilon z_i,\eta+\epsilon z_i)/2\)，因为环面切丛平凡。取与固定文献一致的手征算子 \(\Gamma=-c(e^1)c(e^2)c(e^3)c(e^4)\)，此处 \(e^j\) 为正向正交余标架。对任意常曲率线，在这样的实标架中可写实通量 \(f e^1\wedge e^2+g e^3\wedge e^4\)，所以 \(I_i\) 的符号由 \(fg\) 给出。正交向量场在商环面上全局定义，标架无需沿周期晶格。

令 \(K_{12}=i c(e^1)c(e^2)\)、\(K_{34}=i c(e^3)c(e^4)\)。它们是彼此对易的厄米对合，\(\Gamma=K_{12}K_{34}\)。扭曲 Weitzenböck 公式为 \(D^2=\nabla^*\nabla-2\pi(fK_{12}+gK_{34})\)。对 \(\Pi_j=-i\nabla_j\)，有 \([\Pi_1,\Pi_2]=2\pi if\)。展开 \(\|(\Pi_1\pm i\Pi_2)\psi\|^2\ge0\) 得 \(\Pi_1^2+\Pi_2^2\ge2\pi|f|\)，第二平面同理。若 \(fg>0\)，在负手征上两对合的本征值异号，曲率项最多降能 \(2\pi|f-g|\)。故
\[
D^2|_{S^-}\ \ge\ 2\pi(|f|+|g|-|f-g|)=4\pi\min(|f|,|g|)>0.
\]
指标于是给出精确核 \((I_i,0)\)。此证明适用于任意自旋结构和平坦增量。 [固定手征及指标约定](https://github.com/the-omega-institute/trureturing-experiments/blob/489e28ec4b6873a4b5be0c553da39b191c4d3c27/experiments/ch39-omega-research/replay/ch39-su3-cartan-exact-three-chiral-gravity.md#3-两个手征核及七权) · [Atiyah–Singer 指标公式](https://doi.org/10.2307/1970715)

秩二时可取 \(g=0\)，\(\nabla^*\nabla\) 在磁平面的下界已抵消自旋项，故 \(D^2\) 在任一手征上都由零曲率平面的动能从下控制。整矩阵的零空间 \(N\) 有有理基，确定紧子环面 \(N/(N\cap\mathbb Z^4)\)。三角规范中，沿 \(v\in N\cap\mathbb Z^4\) 的闭轨酉和乐为
\[
\exp\!\left(2\pi i\left[\tfrac12\sum_{i<j}c_{ij}v_i v_j+h(v)\right]\right).
\]
沿轨道积分并除以终点平移乘子后，基点项为 \(-c(v,y)=0\)。自旋结构再乘 \(\exp(2\pi i s(v))\)，其中 \(s\in\{0,1/2\}^4\)。合计相位为 \(\theta\bmod 1\) 的匀长周期 \(|v|_G\)，其方向动能下界为 \((2\pi\,\operatorname{dist}(\theta,\mathbb Z)/|v|_G)^2\)。这可对每个沿 \(v\) 的闭轨应用一维 Fourier 展开后积分。若和乐沿任何一个零方向周期非平凡，两种手征都无零模。

对有限组秩二线，可各固定一个非零整零方向周期。令 \(h_1,h_2\) 为任意平坦字符，\(h_3=-h_1-h_2\)。每个障碍等式对这八维字符环面都是一个有余维的闭子集，因为对应字符 \(\epsilon h_i(v)\) 非常值。把任意预选的平坦 SM 和乐及全部 16 个自旋结构都计入后，有限个障碍之外仍是开稠密集，其中有有理点。

本例的线指标以及核分配如下。

| 权 | \(\epsilon=+1\) 时三条线指标 | \(\epsilon=-1\) 时三条线指标 |
| --- | --- | --- |
| \(Q_+,L_+\) | \((2,0,1)\) | \((0,2,1)\) |
| \(Q_-,L_-\) | \((0,2,1)\) | \((2,0,1)\) |
| \(u^c,d^c,e^c\) | \((1,1,1)\) | \((1,1,1)\) |

两种零指标曲率（允许整体反号）为 \(z_1-\rho=-e_{24}\) 及 \(z_2+\rho=(dy_1+dy_2)\wedge(dy_3+dy_4)\)，均为秩二。分别取零方向周期 \(v_1=(1,0,0,0)\)、\(v_2=(1,-1,0,0)\)。两者的磁性相位都为零。选
\[
h_1=h_2=\tfrac14dy_1,\qquad h_3=-\tfrac12dy_1.
\]
沿 \(y_1\) 的附加味和乐为 \(\operatorname{diag}(i,i,-1)\)，其余基本周期的附加和乐为单位元。沿两条选定的零方向周期，\(\epsilon h_i(v_i)=\pm 1/4\)，加上自旋相位后到整数的距离仍为 \(1/4\)。在本度量族上，两条向量都满足 \(|v_i|_G^2=a\)，故零指标线有 \(D^2\ge\pi^2/(4a)\)。表中正指标就是相应正手征重数，零指标线两手征核均空。七权各为 \((3,0)\)，完整五表示的正手征计数为 \((18,6,9,9,3)\)。

## 4. 正动能协方差与零总应力判据

将各实二形式曲率写作 \(f_a\)，允许零项和线性依赖，并以对曲率分量正定的动能矩阵 \(K\) 缩并。取曲率跨度 \(\mathcal P\) 的任意基列映射 \(L\)，写 \(f_a=L b_a\)，令 \(B\) 的列为 \(b_a\)。于是 \(C=BKB^{\mathsf T}\) 正定，因为 \(B\) 满行秩。记 \(Q=L^{\mathsf T}qL\)，并用 \(L_\pm\) 表示 \(L\) 在某度量的自对偶、反自对偶空间上的投影。

纯自对偶或纯反自对偶二形式的应力为零。混合项给同构 \(\Lambda^+\otimes\Lambda^-\to\operatorname{Sym}^2_0 T^*\)。在正交余标架中取三对互补坐标二形式的自对偶和反自对偶组合，记其反对称矩阵为 \(U_i,V_j\)。每组三矩阵平方为 \(-I\)，同组不同矩阵的乘积为同组第三矩阵（差一个符号），两组彼此对易，且 \(\operatorname{tr}(U_iV_j)=0\)。混合应力的九个像为 \(-2U_iV_j\)，由这些恒等式得 Frobenius 内积矩阵为 \(16I_9\)。故零总应力等价于 \(L_+ C L_-^{\mathsf T}=0\)。

将 \(D=L C^{1/2}\) 分成两块，则混合块为 \(D_+D_-^{\mathsf T}\)。它为零时，两块的行空间正交，其秩之和等于堆叠矩阵 \(D\) 的秩，也就是 \(\dim\mathcal P\)。因此 \(\mathcal P=\operatorname{im}D_+\oplus\operatorname{im}D_-\) 对 Hodge 星不变。两块上楔积型分别正定、负定且互相正交，故 \(Q\) 非退化。反向来看，若 \(\mathcal P\) 对星不变，在适应该分解的列基上混合应力为零恰是 \(C\) 的正负交叉块为零。

也可从 \(C,Q\) 直接确定适配度量。令 \(\widetilde Q=C^{1/2} Q C^{1/2}\)。在零应力度量下，\(D_\pm\) 的两个正交行空间就是 \(\widetilde Q\) 的正负谱子空间，因为 \(\widetilde Q\) 在两块间正交且在其上分别定号。回到 \(L\) 坐标，\(*|_{\mathcal P}\) 必为 \(\operatorname{sign}(CQ)\)，含义是把正负特征值分别替换为 \(+1,-1\)。若 \(Q\) 非退化，先取上述谱子空间，通过 \(L C^{1/2}\) 映到 \(\mathcal P\)。在 \(\mathcal P^{\perp_q}\) 内加入互相正交的正负子空间，补足整个二形式空间的 \((3,3)\) 分解。这给出星的正三平面，也使 \(D_\pm\) 按构造有正交行空间。

任意楔积正三平面都来自一张同取向的正定共形度量。取参考欧氏度量的正负分解，任一正三平面是从参考正空间到负空间的严格收缩的图。沿收缩的线段到零，可连续选取楔积正交归一的正负标架，于是 \(SO_0(3,3)\) 把参考正三平面移到目标。\(SL(4,\mathbb R)\) 在二形式上的作用保楔积，其微分单射。若一个无穷小线性映射在每对独立坐标一形式的楔积上都作用为零，依次比较非对角项和两个对角项之和可知该映射为零。两 Lie 代数同为十五维，故作用的像在连通群 \(SO_0(3,3)\) 中是开子群，等于整个群。将参考度量作对应变换，就得到所求 Hodge 正三平面。取其常系数代表即为固定周期晶格上的平坦度量。这样证明了正动能下，存在零总应力平坦度量当且仅当完整曲率跨度的楔积型非退化。

本例按 \((z_1,z_2,\rho)\) 的数据为
\[
Q=\begin{pmatrix}2&-1&1\\-1&2&-1\\1&-1&0\end{pmatrix},\qquad
C=\begin{pmatrix}2&1&0\\1&2&0\\0&0&t\end{pmatrix}.
\]
\(\det Q=-2\)，签名是 \((2,1)\)。令 \(b=z_1-z_2\)。算子 \(CQ\) 的正特征向量为 \(z_1+z_2\) 和 \(b+(a-2)\rho\)，对应特征值 \(3,a+1\)。其负特征向量是 \(b-(a+1)\rho\)，对应特征值 \(2-a\)。

这里还有一个对原五步度量的限制。若 \(G\) 在标记周期基上为有理矩阵，则 \(*=\sqrt{\det G}\,R_G\)，其中 \(R_G\) 有理。曲率跨度有整基且对星不变，故 \(\operatorname{tr}(*|_{\mathcal P})/\sqrt{\det G}\) 为有理数。签名 \((2,1)\) 给出迹为 \(1\)，所以 \(\det G\) 必为有理平方。书中等权五步协变 Gram \(I_4-J_4/5\) 的行列式为 \(1/5\)，排除任何满足第 5 节条件的非零弱通量在该度量上与固定味通量相消。此论证覆盖任何正动能协方差。 [《Ω 统一》五步度量](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch07-s02-lattice-weyl-and-taste-matching.md#L45)

## 5. 非零超荷障碍及弱通量的充要条件

取任意常系数整类 \(\lambda,\rho\)，味通量固定如上。若七权各有精确核 \((3,0)\)，各权净指标必为三。\(\sum_i z_i=0\) 给总指标 \(3+\tfrac32 q(\eta,\eta)\)，故各权的 \(\eta\) 均为零平方。代入 \(e^c,Q_+,Q_-\) 即得 \(q(\lambda,\lambda)=q(\rho,\rho)=q(\lambda,\rho)=0\)。

在 \(e^c\) 的三个分裂线里，\(I_i=1+3\epsilon q(z_i,\lambda)\)。负手征总核为零意味着每条线的指标非负。三线指标和为三，所以各 \(I_i\in[0,3]\)。整性和模三条件只允许 \(I_i=1\)，不论共轭符号。因此 \(q(z_i,\lambda)=0\) 对每条线成立。第 1 节的覆盖字典表明，整个曲率跨度是 \(\operatorname{span}_{\mathbb R}(z_1,z_2,\lambda,\rho)\)，其中包括超荷曲率与弱曲率的独立 Lie 分量，色曲率为零。于是 \(\lambda\) 在此跨度的楔积根空间内。零总应力与正动能使根空间为零，故 \(\lambda=0\)。由于 \(H^2(T^4;\mathbb Z)\) 无挠，整类也为零。在此常曲率模型下，超荷曲率于是为零，仍允许平坦超荷和乐。若另要求协变常数的非零标准 Higgs 中性分量，则 \(R=A^2\) 作为带联络的线丛，此时还会有 \(\rho=2\lambda=0\)。 [七权模型的 Higgs 条件](https://github.com/the-omega-institute/trureturing-experiments/blob/489e28ec4b6873a4b5be0c553da39b191c4d3c27/experiments/ch39-omega-research/replay/ch39-parallel-em-flavor-seven-weight-image.md#全部七权为三及商群希格斯条件)

在 \(\lambda=0\) 下，给定非零整 \(\rho\)，存在这样的平坦解与精确核，当且仅当 \(q(\rho,\rho)=0\) 且三个 \(q(z_i,\rho)\) 是 \((1,-1,0)\) 的排列。必要性来自双重态的两权指标 \(1\pm\epsilon q(z_i,\rho)\) 必须同时非负，故三个整数落在 \(\{-1,0,1\}\) 且和为零。若三者全零，非零 \(\rho\) 就是曲率跨度的楔积根向量。对充分性，味平面本身正定，非零零平方的 \(\rho\) 在味平面的正交投影非零。其剩余正交分量的平方是该正投影平方的相反数，故总跨度的签名为 \((2,1)\)。第 4 节给任意正动能下的平坦应力度量。每个零指标曲率为非零秩二形式，因为 \(z_i\) 的正平方与 \(\rho\) 的零平方排除 \(\epsilon z_i\pm\rho=0\)。第 3 节的有限组和乐论证给出一组行列式一的有理字符，覆盖全部自旋结构。\(\rho=0\) 时回到原味平面的纯味构造，也可保留任意平坦规范和乐。

## 6. 与公开记录的关系及复算

- 固定 SU(3) 记录已给同一 \(z_i\) 在平凡 SM 背景上的纯味解。固定七权记录及其秩二扩展给带非零等方 SM 通量的净指标，并允许出现镜像对。本见证加入实际弱曲率，要求精确核与两个扇区合计的应力。标量味线 Einstein–Maxwell 记录用一个自对偶曲率承担应力。此处给出含弱曲率的完整协方差判据。 [纯味解](ch39-su3-cartan-exact-three-chiral-gravity.md) · [七权净指标](ch39-parallel-em-flavor-seven-weight-image.md) · [秩二味背景](ch39-nonabelian-flavor-three-index-symmetry-anomalies.md) · [标量味线](ch39-three-family-torus-einstein-maxwell-source.md)
- 核计数用经典 Dirac 探针，场方程的源为这些纯规范动能项。非分裂曲率、额外曲率或物质应力、更换底空间以及有源方程超出障碍的假设。非平凡弱背景的质量投影另依赖实际 Higgs 及波函数。这里的欧氏平坦解、通量和字符来自模型输入，原主联络的算术推导、四维洛伦兹极限和动力学选态仍属原四问。 [固定味中心与 Yukawa 对照](ch39-su3-center-triplication-yukawa-proton.md) · [原著 §33.9 四问](https://github.com/the-omega-institute/trureturing-books/blob/01da22c293acfa3501a8a8265c5588a20232948d/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [《Ω 统一》四问总账](https://github.com/the-omega-institute/trureturing-books/blob/01da22c293acfa3501a8a8265c5588a20232948d/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md)

在 replay 目录运行下列命令。程序核对相邻固定源码的摘要并复用它的整通量、七权表与有理矩阵运算。它独立缩并两组正动能比（\(1\) 与 \(7/16\)），检验总应力、混合块、两种味符号的逐线指标、秩二零方向和全部自旋相位。核维数由第 3 节的解析证明和指标公式推出。 [本复算](ch39-coupled-weak-cartan-three-chiral-gravity.py) · [固定输入源码](https://github.com/the-omega-institute/trureturing-experiments/blob/489e28ec4b6873a4b5be0c553da39b191c4d3c27/experiments/ch39-omega-research/replay/ch39-su3-cartan-exact-three-chiral-gravity.py)

~~~sh
python3 -B ch39-coupled-weak-cartan-three-chiral-gravity.py
~~~
