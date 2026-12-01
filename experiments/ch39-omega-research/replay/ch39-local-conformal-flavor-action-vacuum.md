# 局域共形味作用量在原五步环面上的零应力与真空正则性

原五步度量上的 \(003\) 通量可由只依赖曲率的 \(SU(3)_F\) 共轭不变作用量 \(L=\operatorname{tr}M+(3362/155)e_3(M)/e_2(M)\) 支持。该作用在四维共形不变，在指定通量上满足无源规范方程并给出零应力，真空处则只有 \(C^{1,1}\) 正则性。若要求真空处二阶可微，局域、无导数且关于 \(F\) 二次齐次的味作用只能是标准迹 Yang–Mills 项与拓扑 \(\theta\) 项之和。保留正动能和公开七权模型的其余前提时，原度量上七个逐色或无色权的实际核不能同时为 \((3,0)\)。[通量及七权证书 74e4e30da](https://github.com/the-omega-institute/trureturing-experiments/blob/74e4e30da23bff786ff160f495e13a66706b6b98/experiments/ch39-omega-research/replay/ch39-native-five-link-coupled-seven-weight-obstruction.md) · [通量轨道复算](ch39-native-three-flavor-flux-orbits-kinetic-gap.md)

## 1. 只用曲率的作用量

取定向欧氏 \(T^4=\mathbb R^4/\mathbb Z^4\)、度量 \(G=I_4-J_4/5\)，取向为 \(dx_1\wedge dx_2\wedge dx_3\wedge dx_4\)。在味基本表示上取反厄米、无迹的曲率 \(F\)，在正交余标架中令 \(X_a=iF_a\)，其中 \(a\) 遍历六个单位二形式分量。定义

$$
M=\sum_{a=1}^6 X_a^2
 =\tfrac14 g^{\mu\rho}g^{\nu\sigma}\{X_{\mu\nu},X_{\rho\sigma}\},\qquad
L=\operatorname{tr}M+\lambda h(M),\qquad
h(M)=\frac{\det M}{e_2(M)} .
$$

这里 \(\{U,V\}=UV+VU\)，\(e_2(M)=\tfrac12[(\operatorname{tr}M)^2-\operatorname{tr}M^2]\)。对 \(M>0\)，\(h=(\operatorname{tr}M^{-1})^{-1}\)。此收缩给 \(M\ge0\)，且 \(M\) 随规范变换共轭。度量共形变换 \(g\mapsto e^{2\omega}g\) 使 \(M\mapsto e^{-4\omega}M\)。\(L\) 关于 \(M\) 一次齐次，因而 \(L\,dV_g\) 在四维共形不变。作用量只读取各点的 \(F,g\)，不需要独立群元、参考味轴或 Wilson 闭路。

在 \(M>0\) 上，\(dh=\operatorname{tr}(h^2M^{-2}\delta M)\)。记 \(W=I+\lambda h^2M^{-2}\)，则

$$
\delta L=\operatorname{tr}(W\delta M),\qquad
\operatorname{tr}(WM)=L .
$$

用 \(\delta S=\tfrac12\int T_{\mu\nu}\delta g^{\mu\nu}dV_g\) 定义应力。在对角背景第 \(i\) 线有实曲率 \(f_i=iF_i\)、\(m_i=|f_i|_g^2\)，于是

$$
T_{\mu\nu}=2\sum_i w_i (f_i)_{\mu\rho}(f_i)_\nu{}^\rho-Lg_{\mu\nu}
 =2\sum_i w_i\Big[(f_i)_{\mu\rho}(f_i)_\nu{}^\rho-\tfrac12 m_i g_{\mu\nu}\Big],
\qquad w_i=1+\lambda h^2/m_i^2 .
$$

第一阶变分只取一次 \(W\)。欧拉恒等式将体积变分分配给各线，应力恒无迹。规范变分用 \(\delta X=i\,d_A\delta A\)，分部积分给 \(d_A\star\mathcal P_{\mathfrak{su}(3)}(WF+FW)=0\)，其中 \(\mathcal P_{\mathfrak{su}(3)}\) 去掉迹。对固定平坦度量与常曲率的平行对角联络，\(F,M,W\) 都平行，故该方程对全部味联络方向成立。可给标准模型各因子配通常的正迹动能，取标准模型联络平凡。

### 原五步通量

按原证书取 \(F=-2\pi i\,\operatorname{diag}(u,v,-u-v)\)，其中

$$
u=dx_1\wedge dx_2,\qquad
v=\sqrt5\,\star_Gu=dx^{13}-dx^{14}+dx^{23}-dx^{24}+3dx^{34}.
$$

由于 \(u\) 是简单形式，\(\langle u,v\rangle_G=0\)。\(G^{-1}=I_4+J_4\) 给 \(|u|^2=3\)，故 \(|v|^2=15\)、\(|-u-v|^2=18\)。设 \(c>0\) 是公共因子，在本收缩及曲率单位下 \(c=(2\pi)^2\)。得到

$$
(m_1,m_2,m_3)=c(3,15,18),\quad
\frac{h}{c}=\frac{90}{41},\quad
\big(h/m_1,h/m_2,h/m_3\big)=\frac{(30,6,5)}{41}.
$$

在有向正交余标架上，\(u\) 与 \(v\) 分别占据互补的正交面积平面。令 \(\mathcal T\) 表示上式方括号内的 Maxwell 应力，则 \(\mathcal T(v)=-5\mathcal T(u)\)、\(\mathcal T(-u-v)=-4\mathcal T(u)\)，且 \(\mathcal T(u)\ne0\)。零应力的充要条件因此为

$$
w_1-5w_2-4w_3=-8+\lambda\frac{900-5\cdot36-4\cdot25}{41^2}
 =-8+\lambda\frac{620}{1681}=0 .
$$

唯一解为 \(\lambda=3362/155\)，与 \(c\) 无关。三个权严格为正，分别为 \(391/31,\,227/155,\,41/31\)。在两条独立通量的余根基上，作用量的一阶应力收缩为

$$
K=\begin{pmatrix}w_1+w_3&w_3\\w_3&w_2+w_3\end{pmatrix}
 =\begin{pmatrix}432/31&41/31\\41/31&432/155\end{pmatrix},
\qquad \det K=5749/155.
$$

这给定了三条线在该背景上的有效权，它们由一个共轭不变函数生成。同一个 \(A_5\) 保向轨道的二十组通量都满足此应力判据，按短、长、非零指标重排后 \(K\) 相同。味基本丛和 \(M\) 的秩均为三，磁二形式的实张成空间维数为二。取 \(\Lambda=0\) 即满足平直 Einstein 方程。两条零指标线保持原证书的四分之一周平坦修饰 \(\eta_u=dx_3/4,\ \eta_v=dx_1/4\)，第三线取 \(-\eta_u-\eta_v\)。原闭路谱隙给前两线 \(D^2/\pi^2\) 的下界 \(5/16,1/8\)，第三线由磁动能下界排除负手征核、由指标给出三个正手征零模。味基本及对偶都保留这个读数，适用于七个权和全部十六种自旋结构。经典费米场取零，Dirac 算子在同一背景上作为谱探针。[原见证与实际核证明](ch39-native-five-link-coupled-seven-weight-obstruction.md#5-任意正定-cartan-动能下的原度量反例) · [保向轨道与平坦修饰](ch39-native-three-flavor-flux-orbits-kinetic-gap.md)

## 2. 半正定边界和真空

在整个 \(3\times3\) 半正定锥上取 \(h=0\) 于奇异矩阵。由 \(0<h\le\min_i m_i\) 可知这是唯一的连续延拓。以下区分自变量 \(M\) 和真正的味曲率 \(F\)。

- 秩三处 \(h\) 实解析，包括重本征值。秩二处 \(e_2>0\)，同一有理式在 Hermitian 矩阵空间给出实解析延拓，微分 \(\delta h=\operatorname{tr}(P_{\ker M}\delta M)\)。沿 \(F\) 变分时，\(M=\sum X_a^2\) 蕴含每个 \(X_a\) 都湮灭 \(\ker M\)，故此点的 \(\delta h\) 为零。
- 秩一处取 \(M=\operatorname{diag}(a,0,0)\)，\(a>0\)。沿分别抬升两个零本征值的方向，单独的一侧导数为零，同时抬升的导数为 \(1/2\)，由 \(h(\operatorname{diag}(a,t,t))=at/(2a+t)\) 得到。线性微分无法同时给出这些方向导数。秩零处，三个秩一坐标射线上的导数为零，而沿 \(tI\) 的导数为 \(1/3\)，同样没有线性微分。
- 对无迹 Hermitian \(X_a\)，\(\ker M=\bigcap_a\ker X_a\) 若有二维，每个 \(X_a\) 就只作用在同一条线，无迹性迫使 \(X_a=0\)。所以非零 \(\mathfrak{su}(3)\) 曲率只遇到秩二或秩三，\(h(M(F))\) 在该去心空间上实解析。由二次齐次性知 \(L(F)=O(\|F\|^2)\)，故 \(dL(0)=0\)。梯度和 Hessian 分别按一次与零次齐次缩放，且单位曲率球面上的 Hessian 有界。沿线段积分 Hessian，经过原点的线段按两段积分，给出 Lipschitz 梯度。因此 \(L\in C^{1,1}\)。

真空处没有 Hessian。取 \(X=\operatorname{diag}(1,-1,0)\,\vartheta^{12}\)、\(Y=\operatorname{diag}(1,0,-1)\,\vartheta^{34}\)，这里 \(X,Y\) 表示 Hermitian 曲率 \(iF\)。两条单独射线的 \(h\) 都为零，而 \(X\pm Y\) 的 \(M=\operatorname{diag}(2,1,1)\) 给 \(h=2/5\)。迹项满足平行四边形恒等式。完整 \(L\) 的差

$$
L(X+Y)+L(X-Y)-2L(X)-2L(Y)=\frac45\,\lambda=\frac{13448}{775}
$$

在共同缩放 \(t\) 下恰乘 \(t^2\)。存在一个真空二阶 Taylor 型就会使此差为 \(o(t^2)\)。这一结果也适用于任意非零的同型修正系数。

## 3. 规范主符号的适用范围

正 \(W\) 保证正的一阶应力权，二阶变分还包含 \(D^2h\)。对规范方程，取单位余向量 \(\xi\)，在横向规范 \(\iota_\xi a=0\) 上检验 \(B=\xi\wedge a\) 的曲率 Hessian。该空间是 \(\mathcal S_\xi=\xi\wedge\xi^\perp\) 张成的二形式方向，规范退化沿平行于 \(\xi\) 的势方向。以下以味联络方程和固定欧氏度量为范围。

**对角块。** 缩放曲率使 \(f_1=\alpha,\ f_2=\sqrt5\,\beta,\ f_3=-\alpha-\sqrt5\,\beta\)，其中 \(\alpha=\vartheta^{12}\)、\(\beta=\vartheta^{34}\)。曲率 Hessian 不受这个公共缩放影响。在对角无迹变分中，每线的二阶变化有 \(m_i'=2\langle f_i,B_i\rangle\)、\(m_i''=2|B_i|^2\)。对 \(d=(d_i)\) 有

$$
D^2h(m)[d,d]=2h^2\left[h\left(\sum_i d_i/m_i^2\right)^2-\sum_i d_i^2/m_i^3\right]\le0 .
$$

不等式由 Cauchy–Schwarz 得到。对两条独立 Cartan 系数，沿单位 \(\alpha,\beta\) 的 Hessian 分别为

$$
H_\alpha=\frac1{6355}
\begin{pmatrix}40320&26410\\26410&33024\end{pmatrix},\qquad
H_\beta=\frac1{6355}
\begin{pmatrix}165120&7210\\7210&8064\end{pmatrix}.
$$

首个主子式都为正，行列式依次为 \(75436/4805,152236/4805\)。为覆盖任意横向符号，设 \(P_\xi\) 是到 \(\mathcal S_\xi\) 的正交投影。\(P_\xi\alpha=\xi\wedge\iota_{\xi^\sharp}\alpha\)、\(P_\xi\beta=\xi\wedge\iota_{\xi^\sharp}\beta\) 相互正交，长度 \(r,s\) 满足 \(r^2+s^2=1\)，因为两个面积平面正交且互补。在这些投影的单位方向上分别写两组 Cartan 系数 \(x,y\)。令 \(A_\alpha x,A_\beta y\) 表示两个纯面积变分在半正定型 \(-\lambda D^2h\) 的平方根作用下的 \(m'\)。一般方向的负项是 \(-\|r A_\alpha x+s A_\beta y\|^2\)，其绝对值至多 \(\|A_\alpha x\|^2+\|A_\beta y\|^2\)。正项 \(2\sum_i w_i|B_i|^2\) 按正交二形式方向直接相加。因此两纯块的正定性及其余正项控制所有 \(\xi\)，包括 \(r=0\) 或 \(s=0\)。

**非对角块。** 在单位酉基中，每对 \(i<j\) 的扰动由一个复二形式 \(b\in\mathcal S_\xi\otimes\mathbb C\) 表示。在该子空间，\(\delta M_{ij}=\langle f_i+f_j,b\rangle\)，其中实二形式的配对作复线性延伸。微分 \(W\) 的非对角条目除以 \(\delta M_{ij}\) 得到差商

$$
\frac{w_i-w_j}{m_i-m_j}=-\lambda h^2\frac{m_i+m_j}{m_i^2m_j^2} .
$$

所以此块的曲率 Hessian 是 \(2(w_i+w_j)|b|^2\) 加上 \(2(w_i-w_j)/(m_i-m_j)\) 乘 \(|\langle f_i+f_j,b\rangle|^2\)。基点为对角，诸块彼此无二阶交叉项。若 \(k\) 是余下的线，\(f_i+f_j=-f_k\)，三个 \(\|P_\xi f_k\|^2\) 的上界分别为 \(3c,15c,15c\)。第三个上界来自互补投影的平方权重 \(r^2,s^2\)。按 \((ij)=(12),(13),(23)\) 代入，Hessian 的下界是 \(2|b|^2\) 分别乘 \(22/155,82/31,82/31\)。由有限维连续性和单位协向量球面的紧性，指定通量及其邻域在规范退化之外具有强椭圆主符号。

完整曲率 Hessian 在这同一通量处已有负方向。在上述归一化取 \(B=\operatorname{diag}(-1,0,1)\alpha+\sqrt5\,\operatorname{diag}(0,1,-1)\beta\)，其二阶值为 \(-38592/1271\)。强椭圆只检验 \(\xi\wedge a\)。在另一满秩背景 \(iF=\operatorname{diag}(1,1,-2)\alpha\) 上，取 \(B=\operatorname{diag}(1,-1,0)\alpha=\vartheta^1\wedge(\operatorname{diag}(1,-1,0)\vartheta^2)\)，二阶值为 \(-198428/4185\)。沿 \(iF_t=\operatorname{diag}(1,t,-1-t)\alpha\) 从 \(t=0\) 到 \(t=1\) 固定 \(\xi=\vartheta^1\)。起点的 \(M\) 秩为二，\(h(M(F))\) 在这里为零且在邻域非负，故其 Hessian 半正定，迹项使符号正定。终点有上述负方向。横向符号的最小本征值连续，故某个 \(0<t<1\) 的满秩 \(M\) 上符号奇异。二次齐次使这类反例能缩放到任意弱场。真空处本身没有一个确定的线性化符号。

## 4. 真空二阶可微时的分类和七权排除

在一点固定正交余标架。令实曲率空间为 \(V=\Lambda^2\mathbb R^{4*}\otimes\mathfrak{su}(3)_F\)。设标量 \(L\) 只依赖曲率、度量与取向，规范不变且 \(SO(4)\) 不变，并满足 \(L(tF)=t^2L(F)\)（\(t>0\)）。若在零点有二阶 Taylor 展开，则 \(L(0)=0\)、\(DL(0)=0\)，对任意 \(F\) 有

$$
L(F)=\lim_{t\downarrow0}t^{-2}L(tF)=\tfrac12 D^2L(0)[F,F] .
$$

次序很重要。先在整个曲率空间使用二次齐次性得到一个固定二次型，再施加群对称。有限通量上的方向二阶导数不足以替代零点的二阶 Taylor 展开。

用 \(\star^2=1\) 将二形式分为 \(\Lambda^2_+\oplus\Lambda^2_-\)。\(SO(4)\) 保持这两个三维欧氏空间，其同态 \(SO(4)\to SO(3)_+\times SO(3)_-\) 满射。理由是微分核在 \(\Lambda^2\) 上平凡。若 \(C\in\mathfrak{so}(4)\) 湮灭所有 \(e_i\wedge e_j\)，对各异的 \(i,j,k\) 读取 \(C(e_i\wedge e_j)\) 中 \(e_k\wedge e_j\) 的系数就得 \(C_{ki}=0\)。两边李代数维数均为六，像因而是连通目标群的开子群，即全群。于是可以只转动自对偶分量或只转动反自对偶分量。

设 \(Q\) 是二次型的极化双线性型。对任意两个味向量和简单张量，若一个二形式在 \(+\) 空间、另一个在 \(-\) 空间，则取只在 \(+\) 空间把前者反号的半周转动。\(Q\) 既不变又反号，故所有 \(+/-\) 偶合系数为零。对同一个手征空间固定两个味向量，任意 \(SO(3)\) 不变的二形式双线性收缩是欧氏内积的倍数。用坐标轴半周转动消去非对角条目，再用转动交换坐标轴检验三个对角条目相等，即得此结论。剩下的两个味双线性型分别对称且伴随不变。

反厄米约定下，\(b(U,V)=-\operatorname{tr}(UV)\) 给标准正内积。每个剩余味双线性型可写为 \(b(U,AV)\)，其中 \(A\) 关于 \(b\) 自伴随并与伴随作用交换。\(A\) 的实本征空间对所有 \(\operatorname{ad}_X\) 不变，故是 \(\mathfrak{su}(3)\) 的理想。简单性迫使 \(A\) 只有一个本征值。这既覆盖正定型，也覆盖任意带号型。故

$$
\begin{aligned}
L(F)&=a_+\|F^+\|_b^2+a_-\|F^-\|_b^2 \\
&=a\,\operatorname{tr}M+\theta\,\langle F,\star F\rangle_b ,
\qquad
a=\tfrac12(a_++a_-),\quad \theta=\tfrac12(a_+-a_-).
\end{aligned}
$$

用此迹符号，\(\langle F,\star F\rangle_b\,dV_g=-\operatorname{tr}(F\wedge F)\)。它与度量无关，在闭环面的一阶联络变分也为零，由 Bianchi 恒等式写成全微分。空间常数的 \(\theta\) 项对经典应力及规范主符号的贡献均为零。若要求实密度对全部 \(F\) 非负，则 \(a_\pm\ge0\)，等价于 \(a\ge|\theta|\)。公开模型的正动能要求 \(a>0\)。取 \(a=0\) 的纯拓扑项会使规范方程失去二阶动能，超出该前提。

若同时允许标准模型各因子的场强进入这类局域作用，在有一维中心的已发表直和李代数上，对每个 \(+\) 或 \(-\) 块仍只能在各简单因子和中心各给一个系数。独立的规范因子消去所有跨因子双线性项。具体地，若 \(X,Y\) 在一个简单理想内而 \(Z\) 在别的因子或中心，伴随不变性给 \(Q([X,Y],Z)=-Q(Y,[X,Z])=0\)，而该理想由交换子生成。各因子可有各自的迹归一化与 \(\theta\) 系数。全部 \(\theta\) 密度对度量变分都为零。

因此公开七权证书的二次应力推理适用。其前提是固定标记的 \(G\)（也允许常数正倍数），闭、平直、欧氏、无源 Einstein 方程，齐次整曲率、全局平行分裂、标记的标准模型约化及通常的夸克 Yukawa 味赋号。要求七个逐权实际核维数为 \((3,0)\) 时，证书第 1–3 节在允许任意正定 Cartan 动能的条件下已迫使全部标准模型曲率为零。剩余纯味通量在线指标 \((0,0,3)\) 的轨道上，标准迹的三个应力权都是 \(a\)，给 \(w_1-5w_2-4w_3=-8a\ne0\)。纯味分类排除了其他线指标分拆。也可直接用七权证书第 4 节的 \(A_2\) 判别式排除全部分拆。正的迹归一不改变排除，取向决定 \(\theta\) 项和指标的符号，\(\theta\) 仍无应力。[七权证书第 1–4 节](ch39-native-five-link-coupled-seven-weight-obstruction.md) · [纯味分拆和条件数](ch39-native-three-flavor-flux-orbits-kinetic-gap.md)

## 5. 固定尺度可保留正规真空

可以引入一个物理量纲固定、与度量变分无关的 \(E>0\)，其单位等于 \(e_2(M)\) 的单位。选

$$
h_E(M)=\frac{e_3(M)}{e_2(M)+E(1-e_2(M)/E)^4},
\qquad L_E=\operatorname{tr}M+\lambda h_E(M).
$$

分母在整个半正定锥上严格为正。\(L_E\) 在真空实解析且 \(h_E(M(F))=O(\|F\|^6)\)，所以真空 Hessian 是正的标准迹项。选 \(E=369c^2\)，即指定通量的 \(e_2(M)\)。附加分母项在那里四阶消失，因而 \(h_E\) 与 \(h\) 在此点的值、一阶与二阶导数都相同。零应力、规范驻点、局部规范椭圆性及 Dirac 读数随之保留。常数正缩放改变通量谱后，原先调到 \(E\) 的等式一般会失去。

在除去共同曲率单位 \(c\) 的计算中，\(E=369\)、见证处 \(e_3=810\)。若把场强减半，\(M\) 除以四，此时 \(h_E(M/4)=92160/2243561 < (90/41)/4\)。固定尺度破坏严格二次齐次性和 Weyl 不变性。若同时坚持真空 \(C^2\) 与原来的严格齐次性，上一节的分类适用。

选择 \(h\) 的谱函数、为目标应力确定 \(\lambda\)、引入正规化时将 \(E\) 放在见证处，都是本模型的动力学输入。已公开的整通量及平坦修饰也是背景输入。这里得到的是原度量上的欧氏连续统驻点和给定作用量类别内的排除。原书四问仍开放。[书中第 33.9 节原问题](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [统一四问的验收口径](https://github.com/the-omega-institute/trureturing-books/blob/main/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md)

## 复算

在同目录用 Python 标准库执行。脚本以 SHA-256 固定轨道复算源码及其两份证书，重算通量、应力、规范主符号的有理数界、真空二阶差及定尺度示例。群不变分类、Dirac 核与整个符号空间的论证见上文及所引证书。[复算脚本](ch39-local-conformal-flavor-action-vacuum.py) · [任务给定的公开版本 230bdac43](https://github.com/the-omega-institute/trureturing-experiments/commit/230bdac43)

~~~sh
python3 -B ch39-local-conformal-flavor-action-vacuum.py
~~~
