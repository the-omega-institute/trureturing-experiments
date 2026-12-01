# 五循环等变的非约化 Serre 零概形给出荷二

在五步标记环面上，取原度量 \(G_0=I_4-\mathbf1\mathbf1^{\mathsf T}/5\) 和五角星主极化 \(f=(0,1,-1,0,1,0)\)。设 \(s=(-4,-3,-2,-1)/5\bmod\mathbb Z^4\) 为五循环不动子群的生成元。在 \(s\) 的线性复坐标 \((x,y)\) 中，取 \(I_{Z,s}=(x^2,y^2)\)。这个长度四的零概形给出 \(G_0\) 下斜率稳定、局部自由、等变行列式平凡的秩二 Serre 扩张
\[
0\longrightarrow L^{-1}\longrightarrow E\longrightarrow LI_Z\longrightarrow0.
\]
其复定向荷 \(c_2(E)=2\)。原点的直线四重点 \((y,x^4)\) 和 \(\pm s\) 上沿同一特征方向的两个二重点也各给一例。长度三的等变 Serre 对全部不能同时满足局部自由与稳定。因而约化点得到的荷三最小性在容许重数后降为荷二。

此处用已发表的五点构造所采用的复定向、稳定性和 Serre 方法。其极化 \(e^{12}-e^{34}\) 在本篇替换为 \(f\)，故 Hodge 格、小面积除子、五循环局部字符和截面 jet 都在下面重算。固定的共振模型给出标记、度量与手征约定，早先荷三构造给出背景。这三份来源的本地副本用复算脚本所列 SHA-256 固定。[已发表五点构造 0f1564476](https://github.com/the-omega-institute/trureturing-experiments/blob/0f1564476fa933b56098ee0c4de10c62b9758e5e/experiments/ch39-omega-research/replay/ch39-metric-serre-three-charge-self-dual-bundle.md) · [固定共振源文 b4268aef](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [同提交的复算](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py) · [固定早期荷三见证 c93ba236，第 5 节](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-native-nonabelian-instanton-three-modes.md#5-独立的可约-su2-块见证)

## 1. 五角星极化与实际斜率

按 \(12,13,14,23,24,34\) 排列整二形式。记 \(P=(1,0,0,1,0,1)\)，\(R\) 循环移动 \(v_0,\ldots,v_4=(e_1,e_2,e_3,e_4,-\mathbf1)\)。直接代入得 \(R^*f=f\)、\(R^*G_0=G_0\)、\(\det(R^k-I)=5\)（\(1\le k\le4\)），且 \(Rs-s=e_1\) 对所取提升成立。因此五个固定点恰为 \(p_t=ts\)，\(t\in \mathbb Z/5\)。任何长度至多四的 \(R\)-不变零概形都支撑在这些点，其他轨道长度为五。

反转物理取向，记 \(v=1/\sqrt5\)、\(S=\sqrt5 *_\mathrm{phys}\)、\(f_+=(f-Sf/\sqrt5)/2\)。取 \(\omega=\sqrt2\,f_+/|f_+|\)，用 \(G_0(Ju,w)=\omega(u,w)\) 定义平坦复结构。与已发表构造同理，\(\omega\) 的平方范数为二且在复定向自对偶，\(J^2=-I\)。本例的算术为
\[
Sf=-P-2f,\qquad S^2=5I,\qquad f^2=2,\qquad
(P^2,Pf,f^2)=(-2,1,2),\qquad |aP+bf|^2=5(a^2+b^2).
\]
\(f\) 为实 \((1,1)\) 形式，正面积及正平方给出两个正厄米特特征值。因此 \(f\) 是整的正 Riemann 形式且为主极化。若有理 \((1,1)\) 形式 \(d\) 满足 \(d-Sd/\sqrt5=\lambda(f-Sf/\sqrt5)\)，取一个非零分量求比，得 \(\lambda\in\mathbb Q(\sqrt5)\)。比较有理部分得 \(d\in\mathbb Q f+\mathbb Q Sf\)。\(P,f\) 在 \(12,13\) 分量形成单位子式，故整 \((1,1)\) 格为 \(\mathbb ZP+\mathbb Zf\)。平方为 \(2(b^2+ab-a^2)\)，其零射线斜率无理，故无非零整平方零类。阿贝尔曲面中的椭圆子曲线自交为零，所以本曲面简单。[Riemann 形式与极化同态，Milne《Abelian Varieties》§§2, 11](https://www.jmilne.org/math/CourseNotes/AV.pdf)

每个有效除子数值有效，因为可用一个一般平移与任何指定曲线相交而无公共分量。若 \(0<D\cdot\omega\le f\cdot\omega\)，Hodge 指标给
\[
0<D^2\le \frac{(f\cdot\omega)^2}{\omega^2}=1+\frac{\sqrt5}{2}<4.
\]
左侧严格来自无整平方零类。平方为偶数，故 \(D^2=2\)。由自对偶和反自对偶分解，
\[
|d|^2=\frac{(D\cdot\omega)^2}{v^2}-\frac{D^2}{v}\le5.
\]
整格范数只许 \(\pm P,\pm f\)，平方及正面积选出 \(f\)。所有这个类的有效除子都是同一个 theta 除子的平移。这里用到主极化同态给 \(A\simeq\operatorname{Pic}^0(A)\)，以及 Riemann–Roch 和 Kodaira 消没给每个相应线丛 \(h^0=1\)。

每张 theta 除子不可约且约化。各不可约分量自交至少二，互交非负，总平方二只容一个重数一的分量。它的算术亏格为二，正规化的亏格也至少二。理由是有理曲线到环面的映射恒定，椭圆曲线到环面的映射是平移后的群同态，简单性排除其非恒定像。因此 theta 除子是光滑的亏格二曲线。

对任一上述 Serre 扩张，若有非负斜率的秩一子层，可饱和成线丛 \(M\)。合成 \(M\to LI_Z\) 必非零，否则 \(M\to L^{-1}\) 给负斜率。非零合成给出一个包含 \(Z\) 的有效除子，面积 \((f-c_1(M))\cdot\omega\le f\cdot\omega\)。反过来，若某张 \(\Theta'\) 含 \(Z\)，则 \(M=L\otimes\mathcal O(-\Theta')\) 平坦，\(\mathcal O(-\Theta')\to I_Z\) 给 \(M\to LI_Z\)。此映射必提升到 \(E\)，因为 \(\operatorname{Ext}^1(M,L^{-1})=H^1(L^{-1}\otimes M^{-1})=0\)（对偶后是丰沛线丛的消没）。故稳定当且仅当没有 theta 平移包含 \(Z\)。

长度至少三时，含 \(Z\) 的 theta 平移至多一张。两张不同者无公共分量，交长为二。若 \(Z\) 等变，唯一的一张必 \(R\)-不变。以 \(R\)-不变的 \(\Theta_0\) 为起点，所有这样的平移只有 \(\Theta_j=\Theta_0+js\)。因为主极化的平移稳定子平凡，\(R\Theta_j=\Theta_j\) 等价于平移参数为固定点。

## 2. 线性化、固定点和局部方程

取 \(\zeta=\exp(2\pi i/5)\)。权 \(w\) 表示字符 \(R\mapsto\zeta^w\)，截面作用用 \(R^{-1}\) 拉回自变量及 \(R\) 推送纤维。\(f(v_j,v_{j+2})=1\)，且只有有向距离 \(\pm2\) 的配对非零。令 \(w_k=\sum_j\zeta^{-kj}v_j\)，则 \(Rw_k=\zeta^k w_k\)，并有 \(f(w_k,\bar w_k)=10i\sin(4\pi k/5)\)。在正复方向上该配对的虚部为正，故复切权为 \(1,3\)。在每个固定点取从覆盖空间平移得来的线性坐标，使点的作用为 \((x,y)\mapsto(\zeta x,\zeta^3 y)\)。函数 \(x,y\) 的权为 \(4,2\)，典范线丛的等变权为 \(4+2=1\bmod5\)。

令 \(L_0\) 为对称的 \(R\)-不变主极化，提升在原点归一为 1。以 Appell–Humbert 乘子 \(a_\lambda(z)=(-1)^{q(\lambda)}\exp\!\big(\pi H(z,\lambda)+\pi H(\lambda,\lambda)/2\big)\) 写它，\(H\) 在首变量复线性且 \(\operatorname{Im}H=-f\)。模二细化 \(q\) 的极化是 \(f\bmod2\)。不变性令四个 \(q(e_i)\) 相等。又 \(q(-\mathbf1)=\sum_{i<j} f(e_i,e_j)=1\bmod2\)，所以它们全为 1，并且该选择确实在五步下不变。\(R\) 在覆盖空间的线纤维上直接作用为恒等，\(p_t\) 上的纤维相位则为 \(a_{t e_1}(ts)^{-1}\)。酉性消去该乘子的实指数部分，且 \(f(ts,t e_1)=t^2/5\)，得到
\[
\ell_t=\operatorname{wt}(L_0|_{p_t})=3t^2\bmod5,\qquad
b_t=\operatorname{wt}(2L_0|_{p_t})=t^2\bmod5 .
\]
每个 \(R\)-不变且 \(c_1=f\) 的线丛都是 \(L_0\) 的五个固定平移之一，换用其中一个只需重定原点并选择线性化。若先给一个等变 Serre 对，双对偶后的商和子线必给这类不变线丛。下文用 \(2L_0\) 表示 \(L_0^{\otimes2}\)。[Appell–Humbert，Birkenhake–Lange《Complex Abelian Varieties》第 2 章](https://doi.org/10.1007/978-3-662-06307-1)

Kodaira 消没与 Riemann–Roch 给 \(h^0(L_0)=1,h^0(2L_0)=4\)。用全纯 Lefschetz 公式，非恒等元 \(R^k\) 的分母为 \((1-\zeta^{4k})(1-\zeta^{2k})\)。分子由五个纤维权求和。模 \(\Phi_5(X)=1+X+X^2+X^3+X^4\) 的 \(k=1\) 恒等式为
\[
\begin{aligned}
\sum_t \zeta^{3t^2}&=(1-\zeta^4)(1-\zeta^2)\zeta^2,\\
\sum_t \zeta^{t^2}&=(1-\zeta^4)(1-\zeta^2)(-\zeta^2).
\end{aligned}
\]
Galois 共轭给其他三式，故 \(H^0(L_0)\) 权为 2，\(H^0(2L_0)\) 恰有 \(0,1,3,4\) 且各一次。反演 \([-1]\) 在 \(A[2]\) 的 \(2L_0\) 纤维上均为 \(+1\)（取 \(L_0\) 的对合提升再平方）。Lefschetz 迹为 \(16/4=4\)，故 \(H^0(2L_0)\) 全偶。在原点用反演不变的局部框架，所有奇数总次数的项消失。局部等变框架可由平均得到。[全纯 Lefschetz 公式，Atiyah–Bott《A Lefschetz Fixed Point Formula for Elliptic Complexes I》](https://annals.math.princeton.edu/1967/86-2/p01)

\(\Theta_0\) 在 \(p_0,p_1,p_{-1}\) 必消失，因为这些点的纤维权与截面权 2 不同。亏格二曲线上的这个五阶作用有效，Riemann–Hurwitz 给 \(2=5(2g'-2)+4n\)，唯一解为商亏格零和三个固定点。因此这三个正是 \(\Theta_0\) 的全部固定点，\(\Theta_j\) 含 \(p_t\) 恰在 \(t-j=0,\pm1\)。在 \(p_0\) 的 theta 方程线性项权 2，故切向为 \(x\) 轴。在 \(p_{\pm1}\) 的方程线性项权 \(2-\ell_{\pm1}=4\)，故切向为 \(y\) 轴。用覆盖空间的仿射坐标，\(\Theta_j\) 在 \(p_t\) 的图形具有以下首项
\[
\begin{array}{c|l}
t-j &\text{方程}\\ \hline
0 & y=\alpha x^3+O(x^8)\\
\pm1 & x=\beta_{t-j}y^2+O(y^7)
\end{array}
\qquad
\alpha\ne0,\quad \beta_-=-\beta_+\ne0 .
\]
五阶权分别限制指数为 \(3,2\bmod5\)。常系数全纯一形式限制到 \(\Theta_0\) 的映射是同构。若非零 \(\eta\) 的限制为零，则 \(i\eta\wedge\bar\eta\) 在曲线上的积分为零，与它和正类 \(f\) 的严格正交数矛盾。两边维数同为二。若 \(\alpha=0\)，\(dy\) 在曲线上至少七阶消失。若 \(\beta_\pm=0\)，\(dx\) 至少六阶消失。两者都超过典范除子次数二。反演把 \(p_1\) 与 \(p_{-1}\) 交换并使两个平面坐标变号，给出 \(\beta_-=-\beta_+\)。

## 3. 局部完全交和等变 Serre 判据

下表精确使用上述固定仿射坐标。\(c\) 为任意复数。理想写在 \(\mathbb C[[x,y]]\) 中，且含 \(\mathfrak m^4\)，所以这些有限 jet 也定义实际的代数零概形。

| 类型 | 长度 | 理想 | socle |
| --- | ---: | --- | --- |
| 点 | 1 | \((x,y)\) | \(1\) |
| \(X_2\) | 2 | \((y,x^2)\) | \(x\) |
| \(Y_2\) | 2 | \((x,y^2)\) | \(y\) |
| \(X_3\) | 3 | \((y,x^3)\) | \(x^2\) |
| \(Y_3(c)\) | 3 | \((x-cy^2,y^3)\) | \(y^2\) |
| \(X_4(c)\) | 4 | \((y-cx^3,x^4)\) | \(x^3\) |
| \(Y_4(c)\) | 4 | \((x-cy^2,y^4)\) | \(y^3\) |
| \(Q\) | 4 | \((x^2,y^2)\) | \(xy\) |

若商的嵌入维数为一，其切线必为两条特征轴之一，沿轴参数生成 \(\mathbb C[z]/(z^m)\)。横向坐标只能写成二阶以上且同权的幂，指数同余给出表中各 \(c\)。若嵌入维数为二，长度三的商为 \(\mathbb C[[x,y]]/\mathfrak m^2\)，其 socle 维数二，排除完全交。长度四的 Hilbert 函数为 \((1,2,1)\)，且 \(\mathfrak m^3=0\) 于商。二次单项式 \(x^2,xy,y^2\) 权互异，所以只可保留一个。完全交是 Gorenstein，乘法在两条切方向与一维二次 socle 之间须非退化，故只可保留 \(xy\)。于是理想正是 \((x^2,y^2)\)。

用局部 Koszul 解、\(H^1(L_0^{-2})=0\) 与 Serre 对偶得到
\[
\operatorname{Ext}^1(I_Z,L_0^{-2})
=\ker\left[
H^0(K_A\otimes L_0^2|_Z)^*
 \longrightarrow H^0(K_A\otimes L_0^2)^*
\right].
\]
局部 Ext 在每个支点是局部商环上的秩一自由模。用对偶泛函表示时，它的生成元恰为在该点 socle 上非零的泛函。局部 Koszul 扩张由生成元给出自由的中间层。反过来，若扩张局部自由，取局部秩二基后其截面是定义 \(Z\) 的正则序列，所以此类必须为生成元。这给出所用的 Cayley–Bacharach 判据，包含非约化支点。[Huybrechts–Lehn《The Geometry of Moduli Spaces of Sheaves》第 2 版，Thm. 5.1.1](https://doi.org/10.1017/CBO9780511711985)

用归一化的 \(L_0\) 把每处 socle 在 \(H^0(2L_0|_Z)\) 的权记作 \(w\)（即 \(b_t\) 加表中的单项式权）。上表各局部基权互异。要得到等变局部自由扩张，所有局部 socle 权必须相同。若共同权为 \(w\)，最初的 Ext 特征为 \(-1-w\)。令 \(L=L_0\otimes\chi^r\)，其中 \(\chi(R)=\zeta\)，则 Ext 权再减 \(2r\)，故唯一选择
\[
r=-(1+w)/2\bmod5 .
\]
取不变类即可得到等变扩张。具体地，保持两端恒等的扩张自同构由 \(\operatorname{Hom}(LI_Z,L^{-1})=H^0(L^{-2})=0\) 控制，因此该类的不变性给出两端指定作用上的唯一提升和群律。两端的线性化互为对偶，补集上的行列式平凡化延拓为等变平凡化。固定支点的 \(E\) 纤维权也可直接由两个理想生成元的权各加 \(\ell_t+r\) 得到。

在共同权 \(w\) 上，\(H^0(2L_0)\) 至多一维，故条件等价于以下标量判据。若从唯一该权截面读出的各 socle 分量为 \(a_i\)（缺权时均为零），须有 \(\sum_i a_i u_i=0\) 且所有 \(u_i\ne0\)。复数域上恰在非零 \(a_i\) 的数目为零或至少二时有解。若至少二，超平面不会含于任何坐标超平面，有限个真子空间的并覆盖不了它。此判据给出等变的 Cayley–Bacharach 条件，普通的非等变关系可以混合多个权。

## 4. 全部 socle jet

记 \(\operatorname{sgn}(t)\) 用代表元 \(t=0,\pm1,\pm2\) 取符号。每格先列 socle 权，再列该权截面的分量为零的条件。“全”指恒为零。叙述中的 \(\beta_{\pm1}\) 与 \(\beta_\pm\) 同义。

| 类型 | \(t=0\) 权／零条件 | \(|t|=1\) 权／零条件 | \(|t|=2\) 权／零条件 |
| --- | --- | --- | --- |
| 点 | \(0\)／无 | \(1\)／无 | \(4\)／无 |
| \(X_2\) | \(4\)／全 | \(0\)／无 | \(3\)／无 |
| \(Y_2\) | \(2\)／全 | \(3\)／无 | \(1\)／无 |
| \(X_3\) | \(3\)／无 | \(4\)／无 | \(2\)／全 |
| \(Y_3(c)\) | \(4\)／无 | \(0\)／\(c=\beta_{-t}\) | \(3\)／\(c=\beta_{t/2}\) |
| \(X_4(c)\) | \(2\)／全 | \(3\)／\(c=\alpha\) | \(1\)／\(c=-2\alpha\) |
| \(Y_4(c)\) | \(1\)／\(c=0\) | \(2\)／全 | \(0\)／\(c=\beta_{-\operatorname{sgn}(t)}\) |
| \(Q\) | \(1\)／无 | \(2\)／全 | \(0\)／无 |

为验证这些零条件，设 \(\theta(z)\) 为 \(L_0\) 截面在覆盖空间的表示。\(S_a(z)=\theta(z-a)\theta(z+a)\) 是 \(2L_0\) 的截面，因为两个平移乘子的 \(a\) 部分相消。这个公式也给出局部全纯参数族 \(a\mapsto S_a\)。任意 \(p\) 可选 \(a\) 使两因子在 \(p\) 都非零，故 \(2L_0\) 无基点。记 \(S_j=S_{js}\)（\(j=0,1,2\)）。各自除子 \(\Theta_j+\Theta_{-j}\) 不变，故它们是特征截面。在原点 \(S_0\) 以 \(y^2\) 开始，\(S_1\) 以 \(x^2\) 开始，\(S_2\) 非零，所以权依次为 \(4,3,0\)。

原点的余下权 1 截面具有非零 \(xy\) 项。为见此，取 \(a\) 遍历 \(\Theta_0\)。当 \(p=0\) 时，\(S_a\) 的二次首项是 \(\Theta_0\) 在 \(a\) 的法向线性式的平方乘非零常数。高斯映射遍历全部法向方向。若常值，某个非零常系数一形式会恒在曲线上为零，与第 2 节的限制同构矛盾。平方项因而张成所有二次式，投影到权 1 即得。原点的奇次项全无。将 \(x=cy^2\) 代入权 1 截面，\(Y_4(c)\) 的三次项只来自 \(xy\)，故恰在 \(c=0\) 消失。

当 \(|t|=1\)，\(S_0\) 的 \(\Theta_0\) 因子切向为 \(y\)，给 \(X_3\) 非零 \(x^2\) 项。\(S_1\) 在该点只有中心为 \(p_t\) 的 theta 因子，首项为 \(y-\alpha x^3\)，给 \(Y_2\) 的导数及 \(X_4(c)\) 的 \(c-\alpha\)。\(S_2\) 在该点只有 \(\Theta_{2t}\) 因子，首项为 \(x-\beta_{-t}y^2\)，给 \(X_2\) 的导数及 \(Y_3(c)\) 的 \(c-\beta_{-t}\)。每个单位因子只乘这些首个相关系数以非零常数。

当 \(|t|=2\)，\(S_1\) 在该点只有 \(\Theta_{t/2}\) 因子，首项为 \(x-\beta_{t/2}y^2\)，给 \(X_2\) 与 \(Y_3(c)\)。\(S_2\) 的两个因子在该点都消失，分别以 \(y-\alpha x^3\) 和 \(x-\beta_{-\operatorname{sgn}(t)}y^2\) 为方程，故 \(Q\) 的 \(xy\) 非零且 \(Y_4(c)\) 的三次系数正比于 \(c-\beta_{-\operatorname{sgn}(t)}\)。为取得权 1 截面，在 \(a=p_t\) 沿 \(x\) 方向对 \(S_a\) 求导，再投影到权 1。写 \(d\) 为平移参数，两因子的相关项为
\[
(y-\alpha(x-d)^3)\,(x+d-\beta_{-\operatorname{sgn}(t)}y^2).
\]
沿 \(x=0\) 求导得到 \(y\) 的系数 \(1\)，沿 \(y=0\) 求导得到 \(x^3\) 的系数 \(3\alpha-\alpha=2\alpha\)，共同乘以两个单位在该点的乘积。单位的平移导数沿 \(y=0\) 只从四次起，沿 \(x=0\) 只从三次起。两项的总权均为 \(b_t+2=1\)，投影保留它们。于是 \(Y_2\) 的导数非零，\(X_4(c)\) 的 socle 分量正比于 \(c+2\alpha\)。由于 \(\alpha\ne0\)，这里唯一消失参数 \(-2\alpha\) 与 \(0,\alpha\) 都不同。

## 5. 稳定的荷二与长度三的排除

稳定性可逐项读第 2 节的 theta 方程。对固定支点 \(p_t\)，\(\Theta_j\) 含点的条件是 \(t-j=0,\pm1\)。对 \(X_m\) 必 \(j=t\)，且 \(m=4\) 还需 \(c=\alpha\)。对 \(Y_m\) 必 \(t-j=\pm1\)，且 \(m=3,4\) 还需 \(c=\beta_{t-j}\)。任意光滑 theta 方程具有非零线性项，所以一张 theta 不能包含 \(Q\)。

以下长度四的局部自由等变对稳定。

- \(Q\) 位于 \(s\) 或 \(-s\) 时，唯一 socle 权是缺席的 2，无障碍。没有 theta 包含它。例 \(p_1\) 取 \(r=1\)，支点上 \(E\) 的权是 \(2,3\)。具体的 Ext 类是式中取 \(xy\) 系数的泛函，用 \(dx\wedge dy\) 与局部等变线丛框架表示。它在 \(1,x,y\) 上为零，在 \(xy\) 上为一。
- 原点的 \(X_4(0)\) 的 socle 权为 2。唯一可含它的 \(\Theta_0\) 具有非零三次系数 \(\alpha\)，排除包含。原点的 \(Y_4(0)\) 也稳定。权 1 截面的三次直线 jet 因偶性消失，两个可能的 theta 在该方向各有非零二次横项。
- \(\pm s\) 各放一个 \(X_2\)。两处均为权 0，且两个导数均非零，取 \((u_1,u_2)=(a_2,-a_1)\)。要包含一个 \(X_2\)，theta 的平移中心必须为该支点，所以不能同时覆盖这两处。这里 \(r=2\)。若两处都换为 \(Y_2\)，等变扩张仍存在，但 \(\Theta_0\) 包含两点的切向零概形，故不稳定。
- 在 \(\pm2s\) 单取 \(X_4(-2\alpha)\)。权 1 的截面确切消失到所需阶，且 \(-2\alpha\ne\alpha\) 排除 theta 包含。另一个极端是原点的 \(Q\)，其权 1 系数非零，单支点不会给局部自由扩张。

长度三时，单支点可能的扩张来自 \(\pm2s\) 的 \(X_3\) 或非原点的 \(Y_3(c)\)。前者由中心 theta 包含，后者的零系数正好强制相应 \(\beta\) 使一个 theta 包含。对 \(2+1\)，共同权且两个分量可用的组合只有在 \(\pm s\) 的 \(X_2\) 加原点，或在 \(\pm2s\) 的 \(Y_2\) 加任意一个 \(\pm s\)。前一类由中心 theta 包含，后一类由两张非中心候选中含该单点的一张包含。三或四个约化点的纤维权在五点上的重数至多二，因此不同支点之间无法共享同一权。这个排除使用等变的 Serre 子线与商线。它与允许一个完整五点轨道的荷三构造相容。

下表是全支集的有限复算。每一项先按真实支点和理想类型计数，然后按参数的判定条件划分。\(X_4(c)\) 用 \(0,\alpha,-2\alpha,\text{其他}\)，\(Y_3(c),Y_4(c)\) 用 \(0,\beta_+,\beta_-,\text{其他}\)。它们是参数层的数目，允许参数层有连续多个概形，也允许同一零概形有多种扩张类。

| 长度分拆 | 参数层 | 有局部自由等变扩张 | 稳定 |
| --- | ---: | ---: | ---: |
| \(3\) | 25 | 6 | 0 |
| \(2+1\) | 40 | 6 | 0 |
| \(1+1+1\) | 10 | 0 | 0 |
| \(4\) | 45 | 21 | 12 |
| \(3+1\) | 100 | 18 | 12 |
| \(2+2\) | 40 | 8 | 5 |
| \(2+1+1\) | 60 | 3 | 3 |
| \(1+1+1+1\) | 5 | 0 | 0 |

## 6. 联络、适用范围和四问

Chern 字符给 \(c_2(E)=\operatorname{length}(Z)-f^2=\operatorname{length}(Z)-2\)。稳定扩张在实际的平坦 Kähler 度量上有 Hermitian–Einstein 联络。取等变行列式平凡化并归一行列式度量后，解的唯一性使 \(R\) 保存联络。稳定性给不可约，行列式平凡给 \(SU(2)\)，本原 \((1,1)\) 曲率在复定向反自对偶，故在物理定向自对偶且物理荷 \(\int\operatorname{ch}_2(E)=2\)。沿用固定见证的 Dirac 约定，平坦酉线扭转后负手征的 Weitzenböck 算子是粗 Laplace 算子，不可约性排除平行截面，指标给手征核 \((2,0)\)。[Uhlenbeck–Yau 主定理](https://doi.org/10.1002/cpa.3160390714) · [已发表五点构造的手征证明，第 4 节](https://github.com/the-omega-institute/trureturing-experiments/blob/0f1564476fa933b56098ee0c4de10c62b9758e5e/experiments/ch39-omega-research/replay/ch39-metric-serre-three-charge-self-dual-bundle.md#4-原定向下的联络手征与作用)

任意同一复曲面上的等变稳定秩二丛 \(E\) 若带等变平凡行列式，可用 \(\dim H^0(E\otimes L_0)\) 区分是否来自这个极化的 Serre 对。正维时取一个特征截面，并用字符归一。截面若带非零除子部分 \(D\)，饱和的子线斜率为 \((D-f)\cdot\omega\)，稳定性要求 \(D\cdot\omega<f\cdot\omega\)，与第 1 节的有效除子界矛盾。因此截面的零概形是空集或余维二的完全交，并给正合列。维数为零的丛没有这一极化的 Serre 对。换用其他 \(R\)-不变极化线丛时分别检验 \(H^0(E\otimes L_j)\)。表中计数的对象是带指定 Serre 截面的对，未计算非 Serre 荷二瞬子的存在性或模空间。一般秩二荷一仍可独立排除。对稳定行列式平凡的荷一丛，任取平坦 \(B\)，\(H^0(E\otimes B)=H^2(E\otimes B)=0\)，故 Fourier–Mukai 的唯一直接像 \(R^1\) 是秩一向量丛。沿 Poincaré 丛应用 Grothendieck–Riemann–Roch，其 \(c_1=0\)，而 \(\mathrm{ch}_2\) 是正负二倍点类。这里二倍来自 \(E\) 的秩，Poincaré 类的四次项除以 \(4!\) 沿原环面积分是对偶环面的生成元（混合类来自两格的完美配对）。线丛有 \(\mathrm{ch}_2=c_1^2/2=0\)，矛盾。荷零的自对偶联络由能量恒等式为平坦联络，交换的环面基本群使其秩二酉和乐可约。[Fourier–Mukai 的 Poincaré 核，Mukai《Duality between \(D(X)\) and \(D(\hat X)\)》](https://doi.org/10.1017/S002776300001922X)

第 39 章原四问仍为 \(0/4\) 闭合。这里消除的是一个指定稳定瞬子构造的荷数下界，背景仍由所选几何、拓扑扇区和零概形指定。相互作用格点测度、同源耦合与希格斯阈值、味混合和质子算符、洛伦兹引力及暗能量仍各有原书所列的开放条件。[《量子计算的几何直觉》§33.9](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [《Omega 统一》§15.3](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q1-action-and-ew)

## 7. 精确复算

在本目录运行以下命令。程序用标准库整数及有理数核对固定来源摘要、标记格、切权、对称提升的纤维权和四条 Lefschetz 共轭式，随后枚举局部参数层、等变关系、theta 包含与见证的行列式字符。jet 的非零性由第 4 节的曲线和乘积证明给出，程序核对其有限后果。[复算程序](ch39-cyclic-serre-punctual-charge-two.py)

~~~sh
python3 -B ch39-cyclic-serre-punctual-charge-two.py
~~~

Python 3.12.13 实跑退出 0，标准错误为空。含末尾换行的 1429 字节标准输出 SHA-256 为 989a0f19e9bef2194560c096aa7c0e3886b07bc590bba36969c0cebdd1486fc3。
