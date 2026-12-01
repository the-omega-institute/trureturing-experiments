# 曲率耦合的标量基态与荷三瞬子的一支弱重叠

在原生平坦四环面上，从光滑不可约荷二自对偶联络拼接一枚 BPST 瞬子，取得实际自对偶荷三联络族 \(A_\rho\)。在平凡标量 Wilson 角色上，给定任意固定正曲率耦合 \(\kappa\)，取局域标量二次算子 \(-\Delta+\kappa|F_{A_\rho}|^2\) 的正归一基态 \(H_\rho\)。当泡尺度 \(\rho\to0\)，基态本征值趋向光滑荷二底的基态本征值。三维 Dirac 核的乘法压缩 \(P_\rho H_\rho P_\rho|_{\ker D_\rho^+}\) 的本征值趋于一枚零与两枚严格正值。原底的反手征协变 Laplace 谱隙在拼接中保持正下界。这给出了实际标量本征态产生任意小的一支树级重叠比的连续模型。

按下面的物理单位，先选共同质量单位 \(M\)，再选任意充分小但固定的 \(\kappa>0\)，最后选充分小的 \(\rho>0\)，可以同时取得 \(h<130\,\mathrm{GeV}\)、\(G>1\,\mathrm{TeV}\) 及任意指定的正的最小质量比上界。这里 \(h^2\) 是正标量二次算子的最低本征值，\(G\) 是活动味块的完整非零 Dirac 质量下界。若另给固定的有限紫外曲率截止，允许的 \(\rho\) 有下限，因而此存在性论证需要另行检验实际可用的参数区间。

## 1. 几何、荷与拼接输入

沿用原分裂共振的标记环面 \(X=\mathbb R^4/\mathbb Z^4\)、\(G_0=I_4-J_4/5\)、物理取向和周期坐标。取 \(B:\mathbb R^4\to\mathbf1^\perp\subset\mathbb R^5\) 为

\[
B x=(x_1,x_2,x_3,x_4,0)^{\mathsf T}
       -\frac{\sum_i x_i}{5}\mathbf1 .
\]

于是 \(B^{\mathsf T}B=G_0,\ \det G_0=1/5,\ G_0^{-1}=I_4+J_4\)。在注入半径内用这个五坐标超平面的正交标架定义欧氏球、半径和 BPST 缩放，体积 \(V=\int_X dV_0=1/\sqrt5\)。规范曲率范数采用基本表示的负迹及标准二形式范数，因而自对偶荷 \(k=\int_X\operatorname{ch}_2(E)>0\) 给 \(\int_X|F|^2\,dV_0=8\pi^2k\)。以下先在参考度量上书写所有算子和归一化。

按 edcbb173c 的荷二底构造固定 \(r=3\) 或 \(5\)。在反向取向的实际 Kähler 环面上取本原 Mukai 向量 \((r,0,-2)\)，其平方 \(4r>0\)，且避开斜率稳定局部自由层的例外 \(r\,v(L)-[\mathrm{pt}]\)。原度量的非平方 Hodge 星排除有理斜率墙，故一般有理极化上的稳定层在该实 Kähler 类下仍稳定。Hermitian–Einstein 联络及行列式平坦去扭给物理取向下自对偶的不可约 \(SU(r)\) 联络 \(A_0\)，荷二。不可约性使无迹平行伴随截面为零，反向取向的 ASD 障碍算子在平坦度量上为协变 Laplacian 的正倍数，所以 \(H^0=H^2=0\)。[固定荷二构造](https://github.com/the-omega-institute/trureturing-experiments/blob/edcbb173c/experiments/ch39-omega-research/replay/ch39-stable-nahm-quantum-metric-ckm.md) · [实际极化与去扭](ch39-rank-five-self-dual-stable-replacement.md) · [Yoshioka Remark 4.4(i)](https://doi.org/10.1007/s002080100255) · [Greb–Toma 定理 6.6](https://doi.org/10.14231/ag-2017-003)

固定泡点 \(p\)、一个 \(SU(2)\subset SU(r)\) 嵌入及纤维粘接标架。球面荷一 BPST 的 ASD 障碍由圆球正标量曲率的 Weitzenböck 公式消失。Feehan–Leness 的单泡局部拼接定理（Theorem 3，假定底的 \(H^0,H^2\) 消失及泡点邻域共形平坦，允许紧 Lie 群）适用于此处的反向取向和固定平坦度量。它给泡树边界 \((A_0,A_{\rm BPST},p)\) 附近的实际 ASD 联络，回到物理取向即荷三自对偶联络。用泡中心、物理参考度量中的尺度 \(\rho\) 标号，允许中心 \(p_\rho\to p\)。选取一条趋向该边界的族，底和重标度泡在相应规范中有以下局部收敛性质。

\[
\begin{split}
A_\rho&\longrightarrow A_0
    \quad\text{于 }X\setminus\{p\}\text{ 的紧子集},\\
\widehat A_\rho(y):=(y\mapsto p_\rho+\rho y)^*A_\rho
    &\longrightarrow A_{\rm BPST}(y)
    \quad\text{于 }\mathbb R^4\text{ 的紧子集}.
\end{split}
\]

这里采用泡树拓扑中的底、泡分量收敛及 ASD 局部规范正则性得到 \(C^\infty_{\rm loc}\) 版本。泡的荷一与底的荷二加满总荷三，因此没有附加曲率泡。下文实际只需底和泡的局部光滑联络收敛。仅有粗 Uhlenbeck 理想联络 \((A_0,p)\) 的收敛、或任意截断再相加而未经 ASD 修正的联络，均不足以直接调用后面的 Dirac 核结论。[Feehan–Leness, Theorem 3、Corollary 4 与 §5、§9](https://arxiv.org/abs/1910.14580) · [Donaldson–Kronheimer, The Geometry of Four-Manifolds](https://global.oup.com/academic/product/the-geometry-of-four-manifolds-9780198502692)

## 2. 标量基态的变分收敛

先把曲率门户的参考单位系数记为 \(a>0\)，固定它后令 \(\rho\to0\)。定义闭二次型及其最低本征对

\[
q_\rho(u)=\int_X (|du|^2+a|F_{A_\rho}|^2|u|^2)\,dV_0,
\qquad
q_\rho(H_\rho)=\lambda_\rho,\quad
\|H_\rho\|_2=1.
\]

每个固定 \(\rho>0\) 的势光滑、非负，型域为 \(H^1(X)\)，关联算子有紧预解式。热半群的严格正性给唯一正归一基态。底的 \(q_0,H_0,\lambda_0\) 同理。由总曲率能量和常数试探态 \(V^{-1/2}\) 得

\[
0<\lambda_0\le \frac{16\pi^2a}{V},\qquad
0<\lambda_\rho\le \frac{24\pi^2a}{V}.
\]

严格正号来自非零荷，零能量会要求 \(u\) 为非零常数且 \(F=0\) 几乎处处。

**Mosco 下界。** 若 \(u_\rho\rightharpoonup u\) 于 \(L^2\)，沿达下极限的序列假设 \(q_\rho(u_\rho)\) 有界，则 \(u_\rho\) 的 \(H^1\) 范数有界。抽取子序列得到弱 \(H^1\)、强 \(L^2\) 收敛。梯度平方范数弱下半连续。对任意固定 \(\epsilon>0\)，在 \(X\setminus B_\epsilon(p)\) 势一致收敛，强 \(L^2\) 给这部分势能收敛。由于其余势非负，令 \(\epsilon\downarrow0\) 得

\[
q_0(u)\le\liminf_{\rho\to0}q_\rho(u_\rho).
\]

**Mosco 上界。** 先取光滑 \(u\)。令 \(\zeta_\epsilon\) 在 \(B_\epsilon(p)\) 为零，在 \(X\setminus B_{2\epsilon}(p)\) 为一，中间可取径向线性 Lipschitz 截断。过渡区体积为 \(15\pi^2\epsilon^4/2\)，导数范数至多 \(1/\epsilon\)。于是 \(\zeta_\epsilon u\to u\) 于 \(H^1\)，梯度截断的附加 \(L^2\) 范数为 \(O(\epsilon)\)，而 \(q_0(\zeta_\epsilon u)\to q_0(u)\)。固定 \(\epsilon\) 后，泡外曲率收敛给 \(q_\rho(\zeta_\epsilon u)\to q_0(\zeta_\epsilon u)\)。令 \(\epsilon\) 随 \(\rho\) 足够慢地趋零即得恢复序列。一般 \(H^1\) 输入由光滑稠密性及对角选择得到相同结论。

取 \(u=H_0\) 的归一恢复序列作 Rayleigh 试探，得到 \(\limsup\lambda_\rho\le\lambda_0\)。反向取任意基态子序列，统一 \(H^1\) 界与 Rellich 保证强 \(L^2\) 极限仍归一，Mosco 下界说明该极限是底的非负基态。由简单性和正号归一，整个族满足

\[
\lambda_\rho\to\lambda_0,\qquad H_\rho\to H_0\quad\text{于 }L^2(X).
\]

此外梯度能量和势能各自都有对应的下极限下界，其和趋向两项下界的和。因此各自收敛，且梯度弱收敛伴范数收敛给 \(H_\rho\to H_0\) 于 \(H^1(X)\)。对于任意收缩到 \(p\) 的球 \(B_{s_\rho}(p_\rho)\)，从总势能减去固定球外的势能再令固定球半径趋零可得

\[
\int_{B_{s_\rho}(p_\rho)} a|F_{A_\rho}|^2H_\rho^2\,dV_0
\longrightarrow 0. \tag{1}
\]

这是泡核势能消失的结论。仅用总能量有界只能得到重标度标量在核心的 \(L^2\) 有界性。它不能给出下面的重叠消失。

**统一上界。** 由 Feynman–Kac 或热方程的比较原理，对 \(t>0\)，\(0<H_\rho=e^{t\lambda_\rho}e^{-t(-\Delta+a|F|^2)}H_\rho\le e^{t\lambda_\rho}e^{t\Delta}H_\rho\)。Cauchy–Schwarz 给 \(\|H_\rho\|_\infty\le e^{t\lambda_\rho}\sqrt{K_0(2t;p,p)}\)，其中平坦热核的对角值与点无关。取 \(t=1/(4\pi^2)\)，利用 \(G_0^{-1}=I+J\) 及单调高斯尾的积分上界，

\[
\begin{split}
K_0(2t;p,p)
&=\frac1V\sum_{n\in\mathbb Z^4}e^{-2n^{\mathsf T}G_0^{-1}n}\\
&\le \frac1V(1+\sqrt{\pi/2})^4,\\
\|H_\rho\|_\infty
&\le C_H:=\frac{25}{4\sqrt V}\exp(6a/V).
\end{split}
\]

这里的常数以 \(192\) 位 Arb 验证严格不等式 \((1+\sqrt{\pi/2})^2<25/4\)。在泡外，椭圆正则性结合局部光滑势收敛还给出 \(H_\rho\to H_0\) 于 \(C^\infty_{\rm loc}\)。底 \(H_0\) 在紧连通环面上严格正，故 \(\min_X H_0>0\)。

## 3. 实际 Dirac 核的无颈质量证明

固定任意自旋结构和实平坦角色。物理自对偶曲率在 \(S^-\) 上的 Clifford 作用为零，给

\[
D_\rho^+D_\rho^-=\nabla_\rho^*\nabla_\rho
\quad\text{在 }S^-\otimes E_\rho\otimes\mathcal F_\xi .
\]

底上无平行截面，因平坦自旋和 \(\mathcal F_\xi\) 的和乐为标量，平行负手征旋量的非零自旋分量会提供味基本丛的平行线。不可约性排除之。指标在参考环面为 \(\int_X\operatorname{ch}_2\)，故底核维数二。

设 \(\gamma_0\) 为底上最小正 Dirac 绝对谱值，可进一步取在紧平坦角色环面及有限自旋结构集合上的最小值，由有限自旋结构和有界零阶平坦扭转所给的谱连续性，这一最小值严格正。证明拼接族小尺度时有 \(\nabla_\rho^*\nabla_\rho\ge(\gamma_0/2)^2\)。若无此严格下界，取单位负手征截面 \(\omega_\rho\) 的动能不大于该界。Kato 不等式与固定平坦度量的 Sobolev 不等式给统一 \(L^4\) 界。任意半径 \(\epsilon\) 球内的平方质量至多

\[
\|\omega_\rho\|_4^2\left(\frac{\pi^2\epsilon^4}{2}\right)^{1/2}.
\]

泡外用局部光滑规范和 Rellich 取得弱局部 \(H^1\)、强局部 \(L^2\) 极限。若角色也变化，先取收敛子序列并用局部实提升。球内估计保证极限总 \(L^2\) 范数仍为一。底的协变动能下半连续，且极限可延拓为 \(H^1\) 截面。具体地，底束在球内用光滑标架，有限协变梯度和 \(L^2\) 范数给有限普通梯度。分布检验时挖点截断的导数项用被测光滑函数有界性、\(\|d\zeta_\epsilon\|_2=O(\epsilon)\) 和极限截面的 \(L^2\) 范数控制，故没有点支撑的额外弱梯度。所得底截面动能至多 \((\gamma_0/2)^2\)，与定义矛盾。同一证明在无迹伴随丛上排除新出现的平行伴随截面，给小泡联络的不可约性。对偶味表示的结论由酉对偶与手征保持的电荷共轭得到。

因此小泡负手征核为空，正手征核恰有三维。记 \(P_\rho\) 为其 \(L^2\) 投影，\(\gamma_*=\gamma_0/2\)。配对的非零 Dirac 谱给

\[
\|(1-P_\rho)u\|_2\le\gamma_*^{-1}\|D_\rho^+u\|_2.
\]

对泡态，固定重标度半径内的联络收敛缺少足以抵消 Dirac 微分尺度 \(\rho^{-1}\) 的速率。可改用以下直接由真实反手征算子得出的投影估计。取 \(v\in(\ker D_\rho^+)^\perp\) 单位截面，由有隙闭值域配对，可写为 \(v=D_\rho^-\omega\)。在反手征 Weitzenböck 恒等式中 \(\|\nabla_\rho\omega\|_2=\|v\|_2=1\)，且 \(\|\omega\|_2\le\gamma_*^{-1}\)。固定几何的 Sobolev 不等式及 Kato 给

\[
\|\omega\|_4\le S(1+\gamma_*^{-1})=:C_D.
\]

于是对任意 \(H^1\) 试探正手征截面 \(u\)，对 \(v\) 作上确界得到尺度临界的投影估计

\[
\|(1-P_\rho)u\|_2
\le C_D\|D_\rho^+u\|_{4/3}. \tag{2}
\]

常数 \(S,\gamma_*\) 是固定几何和所选底的解析常数，目前未取得其经认证的数值。式 (2) 避免了用未给出的拼接误差速率推断 \(L^2\) Dirac 残差趋零。

**两枚底模。** 将底的一组正交归一零模 \(\psi_1,\psi_2\) 乘上 \(\zeta_\epsilon\)，固定 \(\epsilon\) 用泡外规范搬到 \(A_\rho\)。截断 Dirac 残差 \(L^2\) 范数为 \(O(\epsilon)\)，联络替换残差随 \(\rho\to0\) 消失。再令 \(\epsilon\downarrow0\) 作对角选择并投影、Gram 正交归一，得到 \(\psi_{j,\rho}\in\ker D_\rho^+\)。这两枚在泡外趋于 \(\psi_j\)，且无集中质量。更准确地说，它们与按上述截断搬入的底旋量的 \(L^2\) 差趋零。

**泡模与其尾边界。** 单位尺度荷一 BPST 在圆球 \(S^4\) 的共形图上可取正手征自旋丛对偶的自旋联络。其正手征张量自旋中含恒等平行截面。在嵌入的 \(SU(2)\) 分量内取这一零模，经立体投影的 Dirac 共形协变性搬至欧氏空间，归一后得 \(\beta\)，

\[
D_{\rm BPST}^+\beta=0,\qquad
|\beta(y)|^2=\frac{2}{\pi^2(1+|y|^2)^3},\qquad
|F_{\rm BPST}(y)|^2=\frac{48}{(1+|y|^2)^4}.
\]

解释密度常数。圆球的立体投影因子为 \(2/(1+|y|^2)\)，旋量共形权重为 \(3/2\)，故平方密度含三次幂。球面旋量恒等截面有恒定范数，按欧氏 \(L^2\) 归一即上式。曲率的平方有四次幂，常因子由球面基本荷一能量 \(8\pi^2\) 决定。公式亦可在原书 BPST 作用量处核对。圆球反手征核由正标量曲率排除，指数为一，故嵌入块给一枚泡的 \(L^2\) 模。下文只需这枚模的存在与密度。[原书 BPST 能量](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s09-unified-arc-forces-and-planck-convergence.md) · [Lawson–Michelsohn, Spin Geometry, Dirac 算子的共形协变性](https://press.princeton.edu/books/hardcover/9780691085425/spin-geometry)

在五坐标超平面正交标架的 \(y\) 变量中，令 \(\chi_L\) 在 \(|y|\le L\) 为一、\(|y|\ge2L\) 为零，中间径向线性。由于 \(dV_y=2\pi^2|y|^3d|y|\) 对径向积分成立，精确得到

\[
\begin{split}
\int_{\mathbb R^4}|\beta|^4\,dy &= \frac{1}{5\pi^2},\\
T(L):=\int_{|y|>L}|\beta|^2\,dy
&=\frac{2}{1+L^2}-\frac{1}{(1+L^2)^2},\\
\|d\chi_L\|_4^4 &\le \frac{15\pi^2}{2}.
\end{split}
\]

固定 \(L\) 再令 \(\rho\to0\)，用重标度规范把 \(\chi_L\beta\) 搬回球 \(B_{2L\rho}(p_\rho)\) 得 \(u_{\rho,L}=\rho^{-2}\chi_L(y)\beta(y)\)，延拓为零。这是实际 \(A_\rho\) 束上的 \(H^1\) 截面。平坦角色在重标度局部规范中的联络趋零，且自旋在这张小球上平坦。计算 Dirac 残差的 \(L^{4/3}\) 范数时，导数的 \(\rho^{-3}\) 与体积的 \(\rho^{4/(4/3)}\) 恰好抵消。故

\[
\begin{split}
\limsup_{\rho\to0}\|D_\rho^+u_{\rho,L}\|_{4/3}
&\le \|d\chi_L\,\beta\|_{4/3}\\
&\le (15\pi^2/2)^{1/4}\sqrt{T(L)}.
\end{split}
\]

第一行的误差是固定 \(B_{2L}\) 上 \(\widehat A_\rho-A_{\rm BPST}\) 的一致范数乘固定截断旋量的 \(L^{4/3}\) 范数，随 \(\rho\to0\) 消失。由 (2)，取 \(L=L(\rho)\to\infty\) 足够慢且 \(\rho L(\rho)\to0\)，可使 \(\|(1-P_\rho)u_{\rho,L(\rho)}\|_2\to0\)，同时 \(\|u_{\rho,L(\rho)}\|_2\to1\)。其与两枚 \(\psi_{j,\rho}\) 的内积趋零，因支撑收缩到泡点而两底模无集中质量。投影后扣去两底模分量并正归一，得到第三枚实际核向量 \(\eta_\rho\)，和原截断泡旋量的 \(L^2\) 差趋零。

这证明了真实 Dirac 核的无颈质量性质。对每个固定 \(L>0\)，

\[
\lim_{\rho\to0}\int_{X\setminus B_{L\rho}(p_\rho)}
                   |\eta_\rho|^2\,dV_0=T(L),
\qquad
\lim_{L\to\infty}\limsup_{\rho\to0}
\int_{X\setminus B_{L\rho}(p_\rho)}|\eta_\rho|^2\,dV_0=0. \tag{3}
\]

因为截断泡旋量最终在任意固定重标度球上与 \(\beta\) 的密度一致，且归一总质量趋一，第一式随 \(L^2\) 近似成立。尤其颈区 \(B_\epsilon(p)\setminus B_{L\rho}(p_\rho)\) 的质量由总泡外质量所界。这样同时控制底、泡和颈区，所用 Dirac 残差来自已经拼接修正的自对偶联络，并通过有隙的反手征方程投影到其真正的核。无需把近似零模当成精确零模。

## 4. 核重叠的极限

固定 \(L>0\)。在重标度泡球内，一致曲率收敛及 BPST 密度严格正给充分小的 \(\rho\) 满足

\[
\rho^4 |F_{A_\rho}(p_\rho+\rho y)|^2\ge c_L
:=\frac{24}{(1+L^2)^4},\quad |y|\le L .
\]

于是 (1) 直接控制核心重标度标量，

\[
\int_{B_L}H_\rho(p_\rho+\rho y)^2\,dy
\le
\frac{\int_{B_{L\rho}(p_\rho)}a|F_{A_\rho}|^2H_\rho^2\,dV_0}{a c_L}
\longrightarrow 0.
\]

核心上用 Cauchy–Schwarz，\(H_\rho\) 与 \(|\beta|^2\) 的积分至多为上式左侧的平方根乘 \(1/(\sqrt5\pi)\)。球外用 \(C_H T(L)\) 控制。实际泡旋量与截断泡旋量的 \(L^2\) 差趋零，且 \(H_\rho\) 统一有界，故用近似泡密度替换内积产生趋零的误差。先让 \(\rho\to0\)，再令 \(L\to\infty\) 得

\[
\langle\eta_\rho,H_\rho\eta_\rho\rangle\to0.
\]

非负乘法算子的 Cauchy–Schwarz 给

\[
|\langle \psi_{j,\rho},H_\rho\eta_\rho\rangle|^2
\le \langle\psi_{j,\rho},H_\rho\psi_{j,\rho}\rangle
    \langle\eta_\rho,H_\rho\eta_\rho\rangle\longrightarrow0.
\]

底模的重叠在泡外由局部收敛取得极限，在固定小球内由无集中质量和统一标量上界控制。因而在三维上述正交基中，有矩阵范数收敛

\[
Y_\rho:=P_\rho H_\rho P_\rho|_{K_\rho}
\longrightarrow
\begin{pmatrix} B_0&0\\0&0\end{pmatrix},
\qquad
(B_0)_{ij}=\int_X H_0\,\langle\psi_i,\psi_j\rangle\,dV_0.
\]

设 \(b_1\ge b_2\) 为 \(B_0\) 的本征值。对任意单位两维系数向量，组合的底模仍单位归一，故 \(0<\min H_0\le b_2\le b_1\le\max H_0\)。每个有限 \(\rho>0\) 的 \(Y_\rho\) 都严格正定，三枚奇异值等于其本征值。若以从小到大次序记 \(m_{\rho,1},m_{\rho,2},m_{\rho,3}\) 为局域味单态树级顶角产生的零模质量，且共同非零 Yukawa 系数与中性凝聚幅只提供一个乘数，则

\[
\frac{m_{\rho,1}}{m_{\rho,3}}\to0,\qquad
\frac{m_{\rho,2}}{m_{\rho,3}}\to b_2/b_1>0 .
\]

两枚底支的比有非零极限，允许简并。该模型只保证一支可任意压低。若还令 \(a\downarrow0\)，底势一致趋零，底基态一致趋向 \(V^{-1/2}\)，故 \(b_2/b_1\to1\)。而对任意固定 \(\rho>0\) 若先令 \(a\downarrow0\)，三支均趋相同重叠。两个极限顺序不同。此处固定正系数后才取小泡，式 (1) 除以 \(a c_L\) 也明确使用了这一顺序。

原平面波轻 Higgs 的谱隙界将全部形状信息化为平坦字符的 Dirac 零阶差。这里的标量乘子改变了空间幅度，上述乘法压缩极限的机制正来自该改变。若 \(3\chi\) 为整数角色，按原配对推导作周期酉换框，上下支的端点核可识别，归一质量均由同一个正乘法压缩读取。真实八维局域双线性及味表示仍采用原证书的前提。[平面波轻 Higgs 与双线性](ch39-stable-kernel-light-higgs-yukawa-gap.md)

## 5. 物理单位与定量充分条件

令物理度量为 \(g=M^{-2}G_0\)，即 \(M\) 是逆长度，原周期一 Dirac 算子的无量纲正本征值为 \(\gamma\) 时物理质量为 \(M\gamma\)。原共振写成 \(M_{\rm KK}=2\pi M\)。物理曲率平方为 \(M^4|F|_0^2\)，故对量纲为长度平方的物理 \(\kappa>0\)，参考门户系数、物理最低二次质量与 Dirac 谱隙是

\[
a=\kappa M^2,\qquad h_\rho^2=M^2\lambda_\rho,\qquad
G_\rho=M\gamma_\rho.
\]

物理 \(L^2\) 归一的标量与旋量各比参考度量下乘 \(M^2\)，而内体积元乘 \(M^{-4}\)，因此物理乘法压缩是 \(M^2Y_\rho\)，共同乘数不改变质量比。

固定一个荷二底，取 \(\gamma_0>0\) 如第 3 节。对每个 \(M\ge2000\,\mathrm{GeV}/\gamma_0\)，当泡足够小有 \(G_\rho>1000\,\mathrm{GeV}\)（由上述反证法可取严格下界）。选择固定的物理门户 \(0<\kappa\) 满足

\[
\kappa M^4 < \frac{130^2\,\mathrm{GeV}^2\,V}{16\pi^2}.
\]

则由基态本征值收敛及荷二常数试探态，有充分小的泡使 \(h_\rho<130\,\mathrm{GeV}\)。一个更保守、对所有荷三泡尺度都有效的有理充分条件为

\[
0<\kappa M^4\le 30\,\mathrm{GeV}^2
\ \Longrightarrow\
h_\rho^2\le 24\pi^2\sqrt5\,\kappa M^4
<\frac{784080}{49}\,\mathrm{GeV}^2
<127^2\,\mathrm{GeV}^2.
\]

复算用 \(\pi<22/7,\sqrt5<9/4\) 与精确有理数认证最后两个严格界。因此对固定底及所选有限 \(M\)，**每个**满足这个充分条件的固定正 \(\kappa\)，以及每个目标质量比 \(0<\delta<1\)，存在 \(\rho_\delta>0\)，使所有 \(0<\rho<\rho_\delta\) 同时满足 \(G_\rho>1\,\mathrm{TeV}\)、\(h_\rho<130\,\mathrm{GeV}\)、\(m_{\rho,1}/m_{\rho,3}<\delta\)。这个量化允许 \(\kappa\) 任意小，\(\rho_\delta\) 依赖于它。实际底的谱隙 \(\gamma_0\)、拼接误差速率、\(b_1,b_2\) 和 \(\rho_\delta\) 尚无数值区间证书，因此未给出一枚具有确定物理 \(M,\kappa,\rho\) 的数值背景。

## 6. 有限截止、算术角色及物理适用范围

若要求物理曲率范数处处 \(|F|_g\le\Lambda_{\rm EFT}^2\)，由泡中心的重标度密度，对充分小的 \(\rho\) 有

\[
|F_{A_\rho}(p_\rho)|_g^2\ge 24M^4/\rho^4,\qquad
\rho\ge 24^{1/4}M/\Lambda_{\rm EFT}.
\]

因此固定 \(M,\Lambda_{\rm EFT}\) 下可供变分极限使用的泡尺度有严格正下限。物理泡半径为 \(\rho/M\)。EFT 还可能需要导数算符的独立控制。若始终保持上述有限曲率截止并在固定 \(M\) 下令 \(\kappa\to0\)，则物理势满足 \(0\le W\le\kappa\Lambda_{\rm EFT}^4\) 一致趋零，标量基态趋向物理归一常数，甚至可由热半群比较得出一致收敛。事实上对任意固定 \(t>0\)，

\[
e^{-t\|W\|_\infty}e^{t\Delta}
\ \le e^{-t(-\Delta+W)}\le e^{t\Delta}
\quad\text{在非负输入上}.
\]

用 \(\lambda\le \|W\|_\infty\)、自由 Laplace 严格正的首个非零本征值（参考值 \(8\pi^2\)）和自由热核对常数投影的统一逼近，先取足够大的固定 \(t\)，再令 \(\|W\|_\infty\to0\)。结合 \(L^2\) 归一性即得一致趋于常数。于是这种有限截止且弱门户的极限不能保证强重叠层级。实际允许的截止窗、独立高维算符与所需泡尺度的相容性仍待证。

原双钟记 \(z=(x,y)\)，短线角色处方为 \(\chi=(x-y)(e^3-e^4)\)。若标量超荷取 \(q_H=3\)，标量平凡角色要求 \(3(x-y)\in\mathbb Z\)（周期标量）。这是相位环面上 Haar 零测的集合。原等分布定理给开相位盒内实际正黎曼零点高度的存在性，精确命中这个等式仍未获证。两条轻 \(L\) 的固定共振盒中心为 \(z=(1/3,1/6)\)，在那里 \(3(x-y)=1/2\)，与本节的平凡角色中心有别。原分裂磁塔的正交谱与 Wilson 加权动能也不同于普通迹作用下的不可约瞬子。 [原秩五分裂共振 b4268aef](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [实际高度等分布](ch39-actual-zero-native-gauge-threshold-resonance-density.md#haar-面积就是实际编号密度)

仍有一种条件性的实际相位结论。在任意固定有限小泡 \(\rho>0\) 与给定正门户 \(a\) 上，选 \(x=y=0\) 使两部门的全部平坦角色都平凡。取第 5 节严格质量、谱隙和重叠比裕量。相位稍变时，标量算子改为带平坦角色的 \(\nabla_H^*\nabla_H+a|F|^2\)。在局部的实字符提升中它是同一 \(H^2\) 域上的解析椭圆算子族，平凡角色的标量基态简单，故有连续选择的归一复基态。Dirac 有隙的核投影同样随平坦角色连续，维数恒定。有限维局域重叠 \(I_{\chi}^*\overline{H_{\chi}}I_{4\chi}\)（或另一支 \(I_{\chi}^*H_{\chi}I_{-2\chi}\)，按原双线性的共轭约定取相应的乘子）随相位连续，奇异值随之连续，于是存在一个严格开相位邻域仍保持这些裕量。由原双钟的二维 Haar 等分布，该邻域含无穷多个实际零点高度。这里的算术只检验相位输入的可达性，邻域大小尚无经认证的下界，且这些相位是否同时满足原阈值条件还需独立分析。

本分析以 \(A_\rho\) 为固定背景上的标量二次问题，使用外给局域规范不变正曲率门户、指定拓扑荷、标尺和味表示。其曲率依赖若进入完整作用，在标量取得非零期望值时也会参与规范及度量变分，联合驻点需重新求解。原 c93ba236 的类空真空极化共同减除边界以及 b4268aef 的尖阈值、有限固有时交点都以各自完整 Dirac 谱为输入，不能直接用于这里的新联络。该构造给未破缺正二次质量读数与树级压缩奇异值比，电弱净二次质量、四次耦合、Higgs 极点质量、轻重混合修正、CKM/PMNS、质子算符及曲率截止内的实际实现仍待论证。原书第 39 章源码所列 §33.9 四问按同一主联络无事后拟合的标准均开放。[固定类空极化 c93ba236](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-spacelike-vacuum-polarization-dirac-thresholds.md) · [《Omega 统一》希格斯门户](https://github.com/the-omega-institute/trureturing-books/blob/main/books/omega-unification/zh/ch06-higgs-portals-and-electroweak-scale.md) · [原书四问](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)

## 7. 实际复算

进入本 replay 目录，使用已有的 Python 及 python-flint 运行

~~~sh
python3 -B ch39-curvature-coupled-ground-higgs-bubble.py
~~~

脚本固定十份输入文件的 SHA-256，直接调用 b4268aef 的相位算术证书，精确检查五坐标投影的 Gram、逆度量、行列式，使用径向积分的有理尾公式检查 BPST 曲率总能量、归一泡零模的 \(L^2,L^4\) 常数及半径 \(L=1,2,4,8,16,32,64\) 的尾质量与核心曲率下界。它还用 \(192\) 位 Arb 和有理数检查热核上界及物理质量常数。连续联络、基态、投影及极限的证明在上文，实际底谱隙以及拼接尺度没有由有限算术程序测量。[复算程序](ch39-curvature-coupled-ground-higgs-bubble.py)

实际执行使用 Python 3.12.13，退出码为 0，标准错误为 0 字节，标准输出含末尾换行共 1022 字节，SHA-256 为 `a6cfe416822d7ac011f71a04448fefc7af4191322df186f0574cebce0f924ca7`。脚本 SHA-256 为 `c3c11ba43c1e7965af945d953b773d2efdfad92625f3e3a555c4422853725b47`。题定的 b4268aef、c93ba236 与 edcbb173c 上述三个主源的 Markdown 和 Python 均从固定公开修订读取并与本地副本逐字节核对。
