# 固定平坦四环面上 SU(2) 自对偶联络的常作用密度检验

在闭定向平坦四环面上，光滑 \(SU(2)\) 自对偶联络的标准迹作用密度若为常数，则曲率平行。若常密度为正，联络还保留一条复线，因而不可约的正荷联络必有非恒定密度。在原标记度量 \(G_0=I_4-\mathbf1\mathbf1^{\mathsf T}/5\) 上，平行的非零自对偶 \(SU(2)\) 曲率也被整数 Hodge 格排除。对每个固定正整数荷，归一化能量密度与常数在 \(L^1\) 中有模空间一致的正距离。第 5 节给出可计算的下界。这里用标准迹二次作用，任取共同正倍数给出同一归一化距离。

原模型的度量、曲率约定和短线通量取自指定的 \(\texttt{b4268aef0620204f39eb346a5c4f4520d944cd6e}\) 文件。共用外代数证书及荷三连续统背景也在指定的 \(\texttt{c93ba23686a3890d7ccfe5c81ff18b636f90c038}\) 读取。附脚本固定并核对这四个文件的 SHA-256。本报告独立使用曲率方程和整数二类。钟角与阈值计算不进入估计。 [原模型与标记度量](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md#线共轭和原三代) · [原模型回放](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py) · [固定外代数证书](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-three-family-cartan-native-metric-discriminant.py) · [固定荷三背景](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-native-nonabelian-instanton-three-modes.md#5-独立的可约-su2-块见证)

## 1. 取向、曲率方程和行列式

取全局正向平行正交余标架 \(e^1,\ldots,e^4\)，令
\[
 \theta_1=e^{12}+e^{34},\qquad
 \theta_2=e^{13}-e^{24},\qquad
 \theta_3=e^{14}+e^{23},\qquad \omega_i=\theta_i/\sqrt2 .
\]
自对偶框的取向由这个有序框指定。颜色端取 \(T_a=-i\sigma_a/\sqrt2\)、内积 \(-\operatorname{tr}(XY)\)，故 \([T_a,T_b]=\sqrt2\,\varepsilon_{abc}T_c\)。令 \(F=\sum_i m_i\omega_i\)，矩阵 \(M\) 的三列是 \(m_i\)，\(d=\det M\)，\(S=|M|^2=|F|^2\)，\(Q=\sum_\mu|D_\mu M|^2\)。伴随规范变换保向，所以 \(d\) 是全局标量。下文的 \(\Delta=\sum_\mu\partial_\mu^2\) 在极大点非正，\(\Delta_A=\sum_\mu D_\mu^2\)。

Bianchi 恒等式与自对偶给 \(D_\mu F_{\mu\nu}=0\)。交换协变导数得到
\[
 \Delta_A F_{ij}
 =\sum_\mu D_\mu(D_iF_{\mu j}-D_jF_{\mu i})
 =2\sum_\mu[F_{\mu i},F_{\mu j}].
\]
以 \(F_{12}=F_{34}=m_1/\sqrt2,\ F_{13}=-F_{24}=m_2/\sqrt2,\ F_{14}=F_{23}=m_3/\sqrt2\) 代入，得到
\[
 \Delta_A M=4\,\operatorname{cof} M,\qquad
 \tfrac12\Delta S=Q+12d,
 \quad \operatorname{cof}M=(m_2\times m_3,m_3\times m_1,m_1\times m_2).
\]
例如 \(ij=12\) 的两项是 \([F_{31},F_{32}]\) 与 \([F_{41},F_{42}]\)，同号相加。这个分量计算对应 Bourguignon–Lawson 定理 3.10 的平坦自对偶情形。Gursky–Kelleher–Streets 引该定理给出引理 2.1，式 (2.2)–(2.3)。其曲率括号与迹范数有各自的归一化。 [Bourguignon–Lawson, Commun. Math. Phys. 79 (1981), 189–230](https://doi.org/10.1007/BF01942061) · [Gursky–Kelleher–Streets §2，引理 2.1](https://arxiv.org/pdf/1708.01157#page=3)

在上面的两个取向中，令 \(H_\mu=D_\mu M\) 且 \(h_{\mu i}\) 为其列。行列式的乘积规则给
\[
 \Delta d=4|\operatorname{cof}M|^2+
 2\sum_{\mu,(i,j,k)\ {\rm cyclic}}
     m_i\cdot(h_{\mu j}\times h_{\mu k}),\qquad
 \bigl|\Delta d-4|\operatorname{cof}M|^2\bigr|\le 2\sqrt S\,Q.
\]
该式可在一点采用局部平行规范框推导，也可直接对三重积用保内积、保取向的协变导数。界来自每个 \(|m_i|\le\sqrt S\) 与 \(\sum_{\rm cyc}|h_j||h_k|\le\sum_j|h_j|^2\)。若把自对偶框的取向反转，带号行列式和其拉普拉斯同时反号，曲率方程的余子式系数也反号。

行列式拉普拉斯没有普适固定符号。取标准欧氏 \(\mathbb R^4\)，令 \(s=|x|^2\)，取 BPST 规范势 \(A_i=\sqrt2\sum_{a,j}(\theta_a)_{ij}x_jT_a/(1+s)\)。在 \(x=(\sqrt s,0,0,0)\) 代入 \(F_{ij}=\partial_i A_j-\partial_j A_i+[A_i,A_j]\)，得到 \(M=-4 I_3/(1+s)^2\)。旋转在自对偶框上诱导 \(SO(3)\) 作用，并可由伴随颜色旋转补偿，故该读数确定每个半径上的 \(d=-64/(1+s)^6\)。由 \(\Delta f(s)=4s f''(s)+8f'(s)\) 得 \(\Delta d=1536(2-5s)/(1+s)^8\)。这是变密度局部解。 [Belavin–Polyakov–Schwarz–Tyupkin, Phys. Lett. B 59 (1975), 85–87](https://doi.org/10.1016/0370-2693(75)90163-X)

即使加上常密度的一阶约束和迹化的二阶约束，逐点代数也不足以推出 \(\Delta d\ge0\)。取 \(M=-\operatorname{diag}(8,1,1)\)，把以下四个矩阵同时乘以 \(\sqrt{256/11}\)，作为 \(D_1M,\ldots,D_4M\)。
\[
 \operatorname{diag}(-1/4,1,1),\qquad
 \begin{pmatrix}0&0&0\\0&0&-1\\0&1&0\end{pmatrix},\qquad
 \begin{pmatrix}0&0&-1/4\\0&0&0\\0&0&0\end{pmatrix},\qquad 0 .
\]
它们满足自对偶曲率的 12 条实 Yang–Mills 一阶方程和 \(\nabla S=0\)。未缩放的平方范数和为 \(33/8\)，故 \(Q=96=-12d\)。未缩放的行列式 Hessian 项为 \(-31\)，得到 \(\Delta d=516-31(256/11)=-2260/11\)。该算例只对所列逐点方程作证，未主张这些导数来自一个常密度解。 [精确回放](ch39-su2-constant-density-independent-test.py)

## 2. 秩一零点与全局和乐

若 \(S\equiv S_0>0\)，则 \(Q=-12d\)，故 \(u=-d\ge0\)。上一节给出
\[
  \Delta u-24\sqrt{S_0}\,u\le -4|\operatorname{cof}M|^2\le0 .
\]
在秩二零点，\(u\) 取最小值且右边严格为负，直接矛盾。秩一零点使余子式消失，仍可对 \(-u\) 使用强最大值原理。算子零阶项为 \(-24\sqrt{S_0}\le0\)，而 \(-u\) 取到非负极大值 \(0\)，所以 \(u\equiv0\)。随即 \(Q=0\)。三个 \(m_i\) 全局平行，且至少一个处处非零。其在基本表示中的两个特征复线由谱投影给出并受联络保持。 [Gilbarg–Trudinger, 第 3 章，定理 3.5](https://doi.org/10.1007/978-3-642-61798-0)

若 \(d\) 处处严格为负，三个全局截面 \(m_i\) 给出 \(\operatorname{ad}P\) 的平凡化。设 \(E=P\times_{SU(2)}\mathbb C^2\)，则 \(p_1(\operatorname{ad}P)=-4c_2(E)\)。例如若 \(E\) 的形式陈根为 \(x,-x\)，\((\operatorname{ad}P)_{\mathbb C}\) 的陈根是 \(2x,0,-2x\)，直接给出该式。记正荷为 \(k=\langle\operatorname{ch}_2(E),[T^4]\rangle=-\langle c_2(E),[T^4]\rangle\)。Chern–Weil 给 \(8\pi^2 k=\int S\,dV\)，所以正密度下 \(p_1\) 的顶次积分为 \(4k>0\)，与平凡化矛盾。这个拓扑论证也给出每个正荷曲率矩阵至少有一个行列式零点，适用于变密度。 \(S\equiv0\) 时曲率平行的结论直接成立。 [Donaldson–Kronheimer, 第 2 章 §2.1](https://doi.org/10.1093/oso/9780198535539.001.0001)

正规化子 \(N_{SU(2)}(U(1))\) 可保留一根无向伴随轴，且其非连通分支会反转该轴。这里一个非零的全局平行 \(m_i\) 固定了轴的方向，完整和乐位于该向量的中心化子 \(U(1)\)。对真正的 \(SU(2)\) 联络，射影平坦即伴随曲率为零，因中心李代数为零而给出 \(F=0\)。平坦 \(SU(2)\) 联络的和乐来自 \(\mathbb Z^4\) 的交换像，可同时对角化。平坦 \(SO(3)\) 丛可有绕两圈分别为 \(\operatorname{diag}(1,-1,-1)\) 和 \(\operatorname{diag}(-1,1,-1)\) 的和乐，其 \(SU(2)\) 提升反交换，在这两个方向的二环面上有非零 \(w_2\)。允许这种扭转会改变丛的假设。射影平坦 \(U(2)\) 联络还可有标量曲率，受其行列式线约束。

## 3. 原整数 Hodge 格与改变度量的对照

在 \(x_i\bmod1\) 的标记坐标中，\(G_0^{-1}=I+\mathbf1\mathbf1^{\mathsf T}\)，\(\det G_0=1/5\)。用坐标二形式的字典顺序，\(*_{G_0}=N/\sqrt5\)，其中 \(N\) 是整数矩阵且 \(N^2=5I\)。实自对偶的有理向量 \(z\) 必满足 \(Nz=\sqrt5\,z\)，故 \(z=0\)。自对偶线联络的曲率闭且余闭，于平坦环面上由其平行调和代表给出。若一个 \(SU(2)\) 联络可约，则它分裂成 \(L\oplus L^{-1}\)，曲率由 \(c_1(L)\) 的整数调和代表给出。于是原度量下这类自对偶联络全平坦。固定荷 \(k>0\) 的模空间若非空，其每个点均不可约。 [外代数证书](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-three-family-cartan-native-metric-discriminant.py)

改用 \(G_m=\operatorname{diag}(1,1,m,m)\)，其中 \(m\) 为正整数，通量 \(z=dx^{12}+m\,dx^{34}\) 整且自对偶。取 \(c_1(L)=[z]\)，在线丛上选 \(F_L=-2\pi i z\)。这种酉联络可由任一酉联络加全局虚值一形式得到，因为目标与原曲率同类。其对偶加直和给 \(SU(2)\) 联络，\(k=\int z^2=2m\)，\(S=16\pi^2\) 处处恒定，标准迹应力逐点为零。这是改变度量后，允许可约联络时的反例。该类的荷总为偶数，因为 \(H^2(T^4;\mathbb Z)\) 的平方配对为偶数。 \(G_m\) 上的不可约联络仍服从第 2 节。 [精确回放](ch39-su2-constant-density-independent-test.py)

## 4. Uhlenbeck 紧性与浓缩的 \(L^1\) 代价

固定 \(G_0,k\)，令 \(V=1/\sqrt5\)、\(E_k=8\pi^2k\)、\(\overline S=E_k/V\)，并定义
\[
 {\cal D}(A)=\int_{T^4}\left|\frac{S}{E_k}-\frac1V\right|\,dV
   =\frac{1}{V}\int_{T^4}\left|\frac{S}{\overline S}-1\right|\,dV .
\]
在任一 Uhlenbeck 收敛子列，归一化能量测度弱收敛到非负的平滑部分加原子，原子总质量 \(m/k\)，\(m\) 为丢失的整数荷。将有限个浓缩点罩入球并使每个球的边界无极限测度。对这些球的并集 \(U\) 应用 \({\cal D}(A)\ge 2\big(\int_U S/E_k-\operatorname{vol}(U)/V\big)\) 并取序列下极限，再令并集体积趋零，得到 \(\liminf{\cal D}\ge2m/k\)。这个因子二来自两测度总质量同为一，正负差质量相等。

若 \(\inf {\cal D}=0\)，趋零序列的理想极限因此无泡，经过规范后在全环面光滑收敛。极限有同一正荷和常密度，与第 2–3 节矛盾。在紧性论证中，闭流形、固定光滑度量和固定能量已经足够。取相反取向即可用经典 ASD 版本，无需假设度量一般或极限不可约。 [Uhlenbeck, 局部 Coulomb 紧性](https://doi.org/10.1007/BF01947069) · [Uhlenbeck, 可去奇点](https://doi.org/10.1007/BF01947068) · [Donaldson–Kronheimer §4.4，定理 4.4.3–4.4.4](https://doi.org/10.1093/oso/9780198535539.001.0001)

文献核对采用公开的 Gursky–Kelleher–Streets 引理 2.1 和 Feehan §4.1 定义 4.1–4.2 对上述原典的具体定位。Bourguignon–Lawson 与 Uhlenbeck 的原刊 PDF 下载返回 HTML，故其书目从 DOI 元数据核实。Feehan 的论文另有单连通假设，此处只引用它对 Donaldson–Kronheimer 一般紧性定理和能量测度的定位。第 1 节和第 5 节的分量与定量推导均已直接给出。 [Feehan §4.1](https://arxiv.org/pdf/1504.05741#page=37)

## 5. 原度量的一个显式下界

以下常数只依赖 \(k\)，用于给出 \({\cal D}(A)\ge\delta_k>0\)。它们取了保守裕量。所有范数、积分和球半径均用 \(G_0\)。记 \(\omega_4=\pi^2/2\)，并置
\[
 \vartheta=2^{-12},\quad
 r=\min\{1/8,(\vartheta/(\pi^2\overline S))^{1/4}\},\quad
 B=\max\{1,1/(16r^2)\},\quad
 \rho=\min\{1/8,1/(8\sqrt B)\},\quad K=2/\rho^4 .
\]

**曲率和一阶导数。** 若 \({\cal D}<\vartheta/E_k\)，任一 \(r\)-球内的 \(\int S\) 小于 \(\vartheta\)，因为基准质量至多 \(\vartheta/2\) 且正偏差的全局积分为 \(E_k{\cal D}/2\)。 \(G_0\) 的最小特征值 \(1/5\) 给单射半径至少 \(1/(2\sqrt5)>1/8\)。设 \(f=\sqrt S\)。在 \(f>0\) 处由分量方程和 \(|\operatorname{cof}M|\le S\) 得 \(\Delta f\ge-4f^2\)。球内取使 \((r-\operatorname{dist}(x,\cdot))^2 f\) 最大的点 \(p\)。若其值至少 \(1/16\)，则 \(p\) 的 \(\ell=1/(8\sqrt{f(p)})\)-球在原球内，且球上 \(f\le4f(p)\)。弱意义下 \(\Delta f\ge-64f(p)^2\) 也跨越零点成立，例如以 \(\sqrt{S+\epsilon}\) 正则化，保留非负的梯度项后取极限。四维球面均值在每一半径 \(t\le\ell\) 至少为 \(f(p)-64f(p)^2 t^2/8\ge7f(p)/8\)。积分并用 Jensen 得 \(\int_{B_\ell(p)} f^2\ge \omega_4(7/8)^2/8^4>\vartheta\)，矛盾。故取原球中心给 \(f\le B\)。

交换协变导数给
\[
 \Delta_A D_\nu M
   =4D_\nu(\operatorname{cof}M)+2\sum_\mu[F_{\mu\nu},D_\mu M].
\]
其中 \(\sum_\mu D_\mu F_{\mu\nu}=0\) 消去导数曲率项。用
\(|D_\nu(\operatorname{cof}M)|\le 2B|D_\nu M|\)、\(|F_{\mu\nu}|\le B\) 和 \(|[X,Y]|\le\sqrt2|X||Y|\)，得 \(\Delta Q\ge-64B Q\)。例如两个收缩项在 \(\tfrac12\Delta Q\) 中各至多贡献 \(8BQ\) 与 \(8\sqrt2\,BQ\) 的负值。于是平坦坐标上的 \(Q(x)\exp(\sqrt{64B}\,t)\) 在五维 \(\rho\)-球内次调和。用球均值并对 \(t\) 积分，得 \(\|Q\|_\infty\le K\int Q\)，因为 \(\sqrt{64B}\rho\le1\) 且 \(2e/\omega_5<2\)，\(\omega_5=8\pi^2/15\)。积分 \(\tfrac12\Delta S=Q+12d\)，由 \(|d|\le B S\) 得 \(\int Q\le12 B E_k\)。因此 \(S\) 的 Lipschitz 常数至多 \(L=2B\sqrt{12KBE_k}\)。

**控制行列式与导数。** 设 \(\|S-\overline S\|_\infty<\eta\)，并令
\[
 C=24B,\qquad b=(8\pi)^{-2}\exp(-1/4-2C),\qquad
 u=B\eta-d-B(S-\overline S).
\]
由 \(\Delta d\ge4|\operatorname{cof}M|^2-2BQ\) 及 \(Q=\tfrac12\Delta S-12d\)，
\[
 (-\Delta+C)u\ge4|\operatorname{cof}M|^2+CB(\eta-S+\overline S)\ge0.
\]
其 Green 核处处至少为 \(b\)。将欧氏热核沿晶格求和，任两点的坐标差可取于 \([-1/2,1/2]^4\)，故有长度至多 \(1\) 的一项。在 \(1\le t\le2\) 此项至少 \((8\pi)^{-2}e^{-1/4}\)。乘 \(e^{-Ct}\) 并在这段时间积分即得该 Green 核界。在某个 \(d=0\) 的点，\(u\le2B\eta\)。以非负源 \((-\Delta+C)u\) 表示 \(u\)，得 \(C\int u\le2 B\eta/b\)。由 \(S-\overline S\) 的积分为零，
\[
 \int Q=-12\int d=12\left(\int u-B\eta V\right)\le \eta/b,\qquad
 \|Q\|_\infty\le K\eta/b .
\]

**整数线丛见证。** 置 \(a=\sqrt{\overline S/12}\)，\(R=B+1\)，\(h=\min\{1/2,a/20,1/(80R)\}\)，取 \(\eta=\min\{1,b a^2 h/(2K)\}\)。选择一点 \(p\) 满足 \(S(p)\ge\overline S\)，以及一个固定的单位自对偶方向 \(v\) 使 \(|M(p)v|\ge\sqrt{\overline S/3}=2a\)。任一点到 \(p\) 有长度至多 1 的路径。沿路径平行输运并用 \(\|Q\|_\infty\le a^2 h/2\)，得 \(|Mv|\ge a\) 处处成立。故 \(n=Mv/|Mv|\) 是全局单位颜色截面，且 \(|D n|^2\le Q/a^2\)。在基本表示中取 \(n\) 的 \(-i/\sqrt2\) 特征线和正交投影 \(P=(I+i\sqrt2\,n)/2\)。其诱导联络是 \(P D_A\)，Chern 实曲率为
\[
  \beta=\frac{i}{2\pi}\operatorname{tr}\bigl(P F+P(D_A P)\wedge(D_A P)\bigr)
        =\frac{\alpha}{2\pi\sqrt2}+\mathcal E,\qquad
  \alpha=\langle n,F\rangle,\quad |\mathcal E|\le |D n|^2.
\]
投影曲率式由将 \(P D_A\) 连用两次并用 \(P(D_A P)P=0\) 得到。每个方向上 \(\|D_\mu P\|_{\rm op}=|D_\mu n|/2\)，从而每个误差分量至多 \(|D_\mu n|\,|D_\nu n|/(4\pi)\)，足以给出所用界。 \(\alpha\) 自对偶，与 \(v\) 的配对至少 \(a\)。故 \(\beta\) 的调和代表 \(z\) 是非零整数二类，因为其与 \(v\) 的平均配对至少 \(a/(2\pi\sqrt2)-h/2>0\)。且 \(|z|_{G_0}\le R\)、\(|z^-|_{G_0}\le h/2\)，这里用平坦环面上调和代表由坐标分量的平均给出。

在坐标二形式中，\(|z|_{\rm coord}\le|z|_{G_0}\le\sqrt5\,|z|_{\rm coord}\)，且 \(\|N\|_{\rm coord}\le5\)。取 \(z_j\ne0\)。整数 \((Nz)_j^2-5z_j^2\) 非零，所以
\[
 |z^-|_{G_0}\ge \left|\frac{\sqrt5\, z_j-(Nz)_j}{2\sqrt5}\right|
 \ge\frac{1}{2\sqrt5(\sqrt5+5)R}>\frac1{40R}.
\]
与 \(|z^-|_{G_0}\le h/2\) 矛盾。

**由 \(L^1\) 触发以上各界。** 若 \(\sup|S-\overline S|\ge\eta\)，在取得该极值的点周围半径 \(r'=\min\{1/8,\eta/(2L)\}\) 的球中，\(|S-\overline S|\ge\eta/2\)。其积分至少 \(\omega_4 (r')^4\eta/2\)。因此一个满足所需两项前提的显式下界为
\[
 \boxed{\displaystyle
 {\cal D}(A)\ge \delta_k=
 \min\left\{\frac{\vartheta}{E_k},
       \frac{\omega_4\,\eta}{2E_k}
       \left(\min\{1/8,\eta/(2L)\}\right)^4\right\}.}
\]
还可以用纯二进制下界。由 \(3<\pi<\sqrt{10}\)、\(2<\sqrt5<3\) 得 \(E_k<2^7 k\)、\(\overline S<2^8 k\)、\(1<a\) 和 \(B=\max\{4,4\pi\sqrt{\overline S}\}\le2^8k\)。于是 \(C<2^{13}k\)、\(K\le2^{29}k^2\)、\(R\le2^9k\) 和 \(L\le2^{33}k^3\)。由 \(e<4\) 得 \(b\ge 2^{-32768k-12}\)。再用 \(h\ge2^{-16}/k\) 得 \(\eta\ge2^{-32768k-58}/k^3\)。代回框中，两个候选项均至少为 \(2^{-163840k-433}k^{-28}\)。第二项用 \(\omega_4/2>1\) 和 \(\min\{1/8,\eta/(2L)\}\ge2^{-32768k-92}k^{-6}\)。

该界对固定 \(G_0\) 的全部光滑正荷 \(SU(2)\) 自对偶联络逐荷成立，允许该荷的模空间为空。数值很小。模空间实际最小值与跨荷统一距离仍未确定。

## 回放与范围

在实验仓的 replay 目录运行。脚本用标准库中的精确分数计算，调用固定外代数证书，核对六组曲率分量、形式导数反例、BPST 符号变化、原 Hodge 数域和三组有理 Hodge 度量。第 5 节的椭圆估计及量词由正文证明。回放同时核对用于显式下界的有限常数关系。 [回放程序](ch39-su2-constant-density-independent-test.py)

~~~sh
python3 -B ch39-su2-constant-density-independent-test.py
~~~

本次回放退出码为 0，输出如下。

~~~text
fixed_input_hashes_verified=4
component_cofactor_factor=4 scalar_half_laplacian_det_factor=12
formal_jet_norm2=33/8 scale2=256/11 det_hessian=-31 lap_det=-2260/11
BPST_r_squared=0,2/5,1 determinant_laplacian_sign=+,0,-
native_det_g=1/5 hodge_numerator_integral=True hodge_numerator_square=5I
rational_Hodge_example_charges=2,4,6
normalized_L1_lower_bound=2^(-163840*k-433)*k^(-28), k>=1
~~~

结论适用于固定取向、光滑连续联络、平坦四环面和标准迹密度。正荷自对偶曲率可有零经典 Yang–Mills 应力，同时具有非恒定作用密度。原书四项从同一主联络出发的定量问题仍为 OPEN。 [《量子计算的几何直觉》§33.9 四问](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [《Omega 统一》§15.3](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#153-四座精炼的开放问题路标)
