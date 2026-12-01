# 实际黎曼零点首钟的绝对 Dirac 谱与第六热系数分布

固定原贝伦德壳首钟、五步标记四环面、循环主极化和秩二 Serre 扩张。对每个非整周相位 \(t\)，记 \(H(t)\) 为物理负手征 Dirac 平方热迹中 \(s^1\) 的系数。该系数在相位碰撞时趋于 \(+\infty\)。在按重数编号的实际黎曼零点上，超过任意有限阈值的编号有严格正的自然密度，且该密度随阈值趋于无穷而趋零。两列同编号的实际纵坐标与平滑中点给同一个无原子极限分布，其 \(H\) 值之差在自然密度意义下趋零。绝对正谱可从实际零点中选出无限多份两两不等谱的样本。下述结论是固定内部味背景的书面证明。[原生五步轨道](ch39-cyclic-five-step-orbit-serre-index.md) · [全相位证书](ch39-cyclic-serre-phase-exception-set.md)

## 1. 原时钟与稳定联络

令 \(X=\mathbb R^4/\mathbb Z^4\)，\(G_0=I_4-\mathbf1\mathbf1^{\mathsf T}/5\)，体积 \(V=1/\sqrt5\)。取 \(v_1,\dots,v_4=e_1,\dots,e_4\)、\(v_5=-\sum_{i=1}^4e_i\)，\(Rv_j=v_{j+1}\)（下标模五）。以 \(f=(0,1,-1,0,1,0)\) 的反物理取向自对偶投影归一得到原 Kähler 形式 \(\omega\)。在复取向上 \(f^2=2\)。\(L\) 的底层线丛为 \(f\) 类唯一的 \(R\)-不变对称主极化。原壳的弦长平方 \(244,724\) 给首钟
\[
 a=\arccos(1-724/1734)-\arccos(1-244/1734)>0,\quad
 \alpha=a/(2\pi),\qquad t_n=\{\alpha\gamma_n\}.
\]
这里 \(\gamma_n\) 是全临界带内所有正非平凡零点的纵坐标，按高度和重数编号。轨道 \(Z_t=\{tv_j\bmod\mathbb Z^4\}_{j=1}^5\) 直接使用该相位。公开提交 d94023006 给出的四点取值归一化行列式记 \(D_\theta(t)\)。它随折叠相位 \(\min(t,1-t)\) 严格递增，从 0 到 1。原首枚实零点有 \(0.92708282782569018223<t_1<0.92708282782569018224\)。[d94023006](https://github.com/the-omega-institute/trureturing-experiments/commit/d94023006ca4d177ec1717a374c1067834a42940) · [原壳首钟源码](ch39-arc-relative-determinant.py) · [行列式反演](ch39-cyclic-theta-readout-phase-inversion.md) · [首枚零点证书](ch39-cyclic-serre-explicit-first-zero-theta.md)

对 \(0<t<1\)，各 \(v_i-v_j\) 本原，故五点互异。已复跑的全相位证书给任意四点上的 \(H^0(L^2)\) 取值同构。Serre 的对偶核为一维且五个局部分量皆非零，故给局部自由扩张
\[
 0\longrightarrow L^{-1}\longrightarrow E_t\longrightarrow LI_{Z_t}\longrightarrow0,
 \qquad \det E_t\simeq\mathcal O_X,\qquad c_2(E_t)=5-f^2=3 .
\]
非零有效除子的最小 \(\omega\)-面积由 \(f\) 类取得，其中每个除子都是 theta 平移。若有非负斜率子线，其合成到 \(LI_{Z_t}\) 非零，且产生面积至多 \(f\cdot\omega\) 的有效除子包含 \(Z_t\)。该除子必非空。若 \(\Theta+u\) 包含四点，与 \(\Theta-u\) 的截面乘积便给出 \(L^2\) 中在同样四点消失的非零截面，违反取值同构。这些条件给实际 \(G_0,\omega\) 上的斜率稳定性。固定平凡行列式的 Hermitian–Einstein 对应给唯一的酉规范类 \(A_t\)，不可约且在物理取向上自对偶。主极化、循环规则、味基本表示、度量和物理取向全是固定模型输入。[全相位证书 §5](ch39-cyclic-serre-phase-exception-set.md) · [面积与 Serre 判据](ch39-cyclic-serre-punctual-charge-two.md) · [Uhlenbeck–Yau 主定理](https://doi.org/10.1002/cpa.3160390714)

## 2. 碰撞的双对偶和三单位荷

在 \(t=0\) 的复参数圆盘内，五点可用线性复坐标缩放为 \((t\zeta^j,t\zeta^{3j})\)，其中 \(\zeta=e^{2\pi i/5}\)。切权为 \(1,3\)，而 \(v_1\) 的两个投影非零，因为 \(v_1\) 的实轨道张成四维。五点平坦闭包由
\[
 (y^2-tx,\ x^3-t^2y,\ x^2y-t^3)
\]
切出。三个关系将单项式约化为 \(1,x,y,x^2,xy\)。这五列在非零纤维上的取值是带非零列因子的五阶 Fourier 基，故生成的商在参数上自由。中心理想 \(I_{Z_0}=(y^2,x^3,x^2y)\) 的商长为五，socle 为 \(\langle x^2,xy\rangle\)。

取 \(L\) 的底层对称提升在原点的权为零。采用函数正向拉回 \(r\mapsto r\circ R\)，在原点附近的不变 \(L^2\) 框内，公开全相位证书的 \(H^0(L^2)\) 权为 \(0,1,2,4\)。在五元基中 \(y\) 权为 \(3\)。用恒定体积形式辨认 \(K_XL^2\) 与 \(L^2\) 的底层线丛，取 \(\lambda=[y]\) 得到湮灭全局取值的相对对偶泛函。对 \(t\ne0\) 它的五个局部分量是 \(\zeta^{-3j}/(5t)\) 乘非零框因子。此处的正向拉回权和直接纤维作用的权互逆，且自然 \(K_X\) 还带权，故用 \(K_X\) 的等变 Ext 计算须将这两项同时计入。底层 Ext 的 \([y]\) 计算通过固定体积形式完成。有限平坦零概形的相对局部对偶将取值模的对偶辨认为相对局部 Ext，且与取纤维交换。因 \(H^1(L^{-2})=0\)，\(\lambda\) 唯一升为全局扩张类，障碍就是对全局取值的限制，已为零。两端平坦给平坦的 \(\mathcal E\)。开区间的证书及全纯延拓使穿孔小圆盘内四点取值同构也成立。[取值作用和相位证书 §2–5](ch39-cyclic-serre-phase-exception-set.md) · [相对 Ext 的正则相位构造](ch39-cyclic-serre-invariant-moduli-dimension.md) · [有限态射的对偶](https://stacks.math.columbia.edu/chapter/48)

中心乘法配对 \((u,v)\mapsto[y](uv)\) 的非零基对只有 \((1,y),(y,1)\)。其零化子为 \(\langle x,x^2,xy\rangle\)。故 \(\lambda_0\) 从长二概形 \(W=(x,y^2)\) 的商上拉回，在 \(W\) 唯一的 socle 方向 \(y\) 上非零。\(W\) 的 Serre 扩张 \(E_W\) 局部自由，\(\mathcal E_0\) 是 \(E_W\) 沿 \(LI_{Z_0}\hookrightarrow LI_W\) 的拉回。于是 \(\mathcal E_0^{**}=E_W\)，商仅支撑于原点、长度三，且 \(c_2(E_W)=2-f^2=0\)。

令 \(p=(-4,-3,-2,-1)/5\bmod\mathbb Z^4\)。两张 theta 平移 \(\Theta\pm p\) 的局部方程在 \(I_W/\mathfrak m I_W\) 分别正比于 \(x-\beta y^2,x+\beta y^2\)，其中 \(\beta\ne0\)。主极化将 \(\pm p\) 送到互逆五阶平坦线 \(P_\pm\)。两张平移定义 \(P_\pm\to LI_W\)，由 \(H^1(L^{-1}P_\pm^{-1})=0\) 分别提升至 \(E_W\)。由于 \(W\) 是扩张截面的零概形，\(E_W|_0\to LI_W/\mathfrak m LI_W\) 为同构。两条提升在原点独立，楔积是平凡线丛的非零常截面，故 \(E_W=P_+\oplus P_-\)。可取 \(P_+\) 沿每个标记周期的和乐为 \(e^{2\pi i/5}\)，由 \(f(p,\cdot)=(1,1,-4,1)/5\) 得出，互换分支不影响结论。[固定点与二阶系数 §2](ch39-cyclic-serre-punctual-charge-two.md) · [主极化平移与和乐](ch39-cyclic-serre-family-characters-and-ckm.md)

\(\mathcal E_0\) 是同斜率的平坦多稳定丛 \(E_W\) 的余维二修改，因而斜率半稳定。固定 \(G_0\) 的 Kähler 形式是 Gauduchon，参数盘约化，秩二族平坦无挠、行列式和 \(c_2\) 固定。Buchdahl–Teleman–Toma 的定义 2.1 和定理 2.2 给出 Donaldson–Uhlenbeck 比较映射的连续性。中心的双对偶已多稳定，泡循环遂由上述长度三的商给出。取 \(t-1\) 为相位提升处理另一端，得到整个穿孔实圆的极限
\[
 (A_t)_{\rm DU}\longrightarrow (A_{\rm flat}(P_+\oplus P_-),3[0]),\qquad
 |F_{A_t}|^2dV_0\rightharpoonup24\pi^2\delta_0.
\]
碰撞证书的 Hilbert–Burch 呈示与独立的乘法配对推导给同一商长度。整数重数三只记录一个位置的总荷。尺度剖面与泡树各分量仍待定。[Buchdahl–Teleman–Toma，定义 2.1、定理 2.2](https://arxiv.org/pdf/1612.09451)

## 3. 绝对谱的系数和显式局部下界

写 \(F=F_{A_t}\)，约定曲率反 Hermitian，迹取 \(SU(2)\) 基本表示的普通复迹。二形式范数为 \(|F|^2=-\tfrac12\sum_{ij}\operatorname{tr}(F_{ij}F_{ij})\)，\(|\nabla_AF|^2\) 取同一半和。物理取向上 \(\int\operatorname{ch}_2(E)=3\)，从而
\[
 \|F\|_2^2=-\int_X\operatorname{tr}(F\wedge F)=24\pi^2.
\]
记 \(P=\nabla_{A_t\otimes Q}^*\nabla_{A_t\otimes Q}\)，\(Q\) 是酉平坦线。物理负手征 \(S^-\) 上，自对偶曲率的 Clifford 作用为零，Lichnerowicz 公式给 \(D^+D^- \simeq P\oplus P\)，其中自旋结构的共同秩一符号角色已吸收到 \(Q\)。下文热迹的 \(s\) 为算子 \(D^2\) 的热时间。对正质量 \(|D|\) 的谱从各质量平方构造热迹。两手征的正平方谱逐重数配对，所以取全正谱时除以二即可恢复该热系数。核只改变常数项。指标给正手征核恰为三维。

在平直正交标架中记 \(I=\int\operatorname{tr}(F_{ij;k}F_{ij;k})dV_0\)、\(T=\int\operatorname{tr}(F_{ij}F_{jk}F_{ki})dV_0\)。自对偶及 Bianchi 恒等式给杨–米尔斯方程。再由 Bianchi 恒等式与微分换位得 \(D_kD_kF_{ij}=2[F_{ki},F_{kj}]\)，此处 \(D_k=\nabla_{A,k}\) 且重复指标求和。用迹的循环性和哑指标交换，积分得 \(I=-4T\)。Vassilevich 式 (4.29) 对 \(P\) 的积分热系数分子为 \(8I-12I-12T=-I\)，其中中项已分部积分，散度项由杨–米尔斯方程消失。设 \(B=\|\nabla_A F\|_2^2=-I/2\)，两份平坦自旋分量给
\[
 H(t)=a_6(D^+D^-)=\frac{B}{90(4\pi)^2}=\frac{B}{1440\pi^2}.
\]
物理负手征的核为空，因为扭转后的平行截面会给 \(E_t\) 一条平行线。由式 (4.26)–(4.28) 及曲率能量，
\[
 H(t)=\lim_{s\downarrow0}\frac{\operatorname{Tr}e^{-sD^+D^-}
                 -4V(4\pi)^{-2}s^{-2}+1/2}{s}.
\]
这给出从每个固定相位的绝对正谱核对 \(H\) 的途径。基本及对偶表示的迹形式相同，每种自旋结构及每条平坦酉线都给同一 \(H\)。物理质量比较须固定单位。若用共同缩放 \(D\mapsto M D\)，则该系数变为 \(M^2H\)。[Vassilevich，§4.1，式 (4.26)–(4.29)](https://arxiv.org/pdf/hep-th/0306138#page=40) · [Gilkey 的六阶系数](https://doi.org/10.4310/jdg/1214433164)

下面在标记格上给出有限常数。用坐标 Haar 概率测度 \(dx\)，对标量 \(u\ge0\) 和 \(q=u^3\)，在每条坐标圆上
\[
 q(x)\le a_i(x_{\widehat i}),\qquad
 a_i=\int_0^1(q+|\partial_i q|)\,dx_i .
\]
这由在该圆上选取一个函数值不超过平均值的点，再用全变差得到。对 \(q^{4/3}\le\prod_i a_i^{1/3}\) 按坐标依次用 Hölder 积分（先积第一个坐标时，\(a_1\) 与它无关，对其余三因子用指数 3，此后对仍依赖当前坐标的三个因子作同样操作），得 \(\|q\|_{4/3,dx}\le\prod_i\|a_i\|_{1,dx}^{1/4}\)。均值不等式及 Cauchy–Schwarz 给
\[
 \|u\|_{4,dx}
 \le \|u\|_{2,dx}+\tfrac34\sum_i\|\partial_i u\|_{2,dx}
 \le \|u\|_{2,dx}+\tfrac32\|\nabla_{G_0}u\|_{2,dx}.
\]
最后一步用 \(G_0^{-1}=I+\mathbf1\mathbf1^{\mathsf T}\)。取 \(u=|F|\)，Kato 不等式给 \(|du|_{G_0}\le|\nabla_AF|\)，上述计算可用弱导数。因 \(dV_0=V\,dx\)，对 \(0<r\le1/5\) 有 \(\operatorname{vol}(B_r)=\pi^2r^4/2\)，这里的半径按 \(G_0\) 度量。每个非零格向量长度至少 \(1/\sqrt5\)，足以保证该球的体积公式。由局部 Hölder 得到
\[
 \begin{aligned}
 \int_{B_r}|F|^2dV_0
 &\le \frac{\pi\,5^{1/4}}{\sqrt2}\, r^2
        \big(\sqrt{24\pi^2}+\tfrac32\sqrt B\big)^2\\
 &\le 4r^2\big(48\pi^2+\tfrac92 B\big).
 \end{aligned}
\]
因此原点度量球若收集至少 \(12\pi^2\) 能量，便有
\[
 H(t)\ \ge\ \frac{3/r^2-48}{6480}.
\]
弱收敛保证对每个固定的开球 \(B_r(0)\)，充分接近零相位时已超过该半荷能量阈值。给任一有限 \(h\)，先固定足够小的 \(r\) 使右端大于 \(h\)，再取相位趋零。这样得到双侧的 \(H(t)\to+\infty\)，全程无需假定泡尺度和相位间的关系。式中给出可用局部能量实测核对的门槛。例如 \(B_{1/64}(0)\) 内超过半荷能量便推出 \(H(t)\ge17/9\)。把固定的 \(r\) 换成随相位缩小的 \(r(t)\) 需要独立的缩球能量证据。

## 4. 正则相位的实解析性

在任意 \(t_0\in(0,1)\) 的小复参数盘内，五个移动点为分离的全纯图，四点取值同构为开条件。一维对偶核构成全纯线，选非零局部生成元给出局部自由的全纯 Serre 族，并取全纯平凡行列式。这里使用 \(H^1(L^{-2})=0\) 将相对对偶核升为扩张，稳定性仍用第 1 节的四点条件。沿实参数把各纤维实解析地拉回固定光滑丛。具体可在乘积坐标片取行列式一全纯框，用仅依赖空间坐标的光滑单位分解拼接参数方向的连接，再沿实参数平行搬运。局部系数对实参数解析，在紧底及较小圆盘上具有各固定有限阶空间范数中的解析估计。得到的 \(\bar\partial_t\) 在相应 Hölder 空间中实解析地变化。[相对扩张的构造 §4](ch39-cyclic-serre-invariant-moduli-dimension.md)

令 \(h_0\) 为 \(t_0\) 的 Hermitian–Einstein 度量，写附近度量 \(h=h_0e^u\)，\(u\) 为 \(h_0\)-Hermitian 无迹端同态。将 \(i\Lambda_\omega F(\bar\partial_t,h)\) 以 \(e^{u/2}\) 共轭到固定的 \(h_0\)-Hermitian 无迹空间。这是实解析映射 \(C^{k,\eta}\to C^{k-2,\eta}\)，其中 \(k\ge4\)、\(0<\eta<1\)。局部 Chern 联络式只用空间微分、乘积、指数和矩阵逆。共轭的线性项在方程解处消失。对 \(u\) 的线性化为 \(i\Lambda_\omega\bar\partial_{A_0}\partial_{A_0}\)，在 \(i\Lambda_\omega F_{A_0}=0\) 处由 Kähler 恒等式等于端同态的 Dolbeault Laplacian（采用正 Laplacian）。积分配对显示其核是全纯端同态。稳定性给全纯端同态仅有标量，无迹部分核为零。椭圆自伴性与 Schauder 理论给所列 Hölder 空间之间的同构。实解析隐函数定理给局部 \(u(t)\)，椭圆正则性和 Hermitian–Einstein 唯一性将其对应到 \(A_t\)。曲率及其一个协变导数依赖于有限阶空间导数，故 \(H(t)\) 实解析。\(H\) 在每个紧子弧上一致有界、连续。若 \(H(t)=0\)，平行曲率在平底标架中给平行无迹端同态，不可约性使 \(F=0\)，与荷三矛盾。因此 \(H>0\)。[Hermitian–Einstein 存在与唯一性](https://doi.org/10.1002/cpa.3160390714)

反演 \(x\mapsto-x\) 保持 \(G_0,J,L\)，并把 Serre 扩张底层丛拉回为相位 \(1-t\) 的丛。HE 唯一性及热系数公式给 \(H(t)=H(1-t)\)。于是给定精确 \(D_\theta\in(0,1]\) 可用 d94023006 的反演定位 \(H\) 的自变量。第 2–3 节给 \(D_\theta\to0^+\) 时对应的 \(H\to+\infty\)。行列式的六阶退化尚未提供 \(H\) 对 \(D_\theta\) 的发散指数、单调性或有限相位的谱数值。[行列式反演及六阶端点](ch39-cyclic-theta-readout-phase-inversion.md)

## 5. 零点编号的分布与配对输运

记 \(m\) 为相位圆的 Haar 概率测度，\(U_\delta=\{t:d_{\mathbb T}(t,0)<\delta\}\)（\(0<\delta<1/2\)）。Hlawka 的单频等分布对任意固定非零 \(\alpha\) 和全部正纵坐标按重数计无条件成立。其可核对路径是对频率 \(2\pi|k\alpha|\) 使用 Landau 和式，按同高的 \(\beta,1-\beta\) 对称性换成纯纵坐标相位，比较误差由离临界线的零点密度界控制。归一化分母为 \(N(T)\sim T\log T/(2\pi)\)。截在同高重数内部时最多改动 \(O(\log T)\) 项。于是实际相位击中 \(0\) 的编号集上密度至多 \(m(U_\delta)=2\delta\) 对所有 \(\delta\) 成立，故自然密度为零。逐枚排除 \(\alpha\gamma_n\in\mathbb Z\) 仍开放。所有有限实阈值计数直接略去该异常编号，或先以任一共同有限值填补，两种约定的极限相同。[Ford–Zaharescu §1 与引理 2](https://doi.org/10.1515/crll.2005.2005.579.145) · [原生单钟的编号证明](ch39-cyclic-five-step-orbit-serre-index.md)

令 \(\nu=H_*m\)，积分域为正则相位，概率质量为一。对每个有界连续的 \(\varphi:\mathbb R\to\mathbb R\)，\(\varphi(H)\) 在圆上至多于 \(0\) 不连续，故两侧可用连续函数夹逼或由 Weyl 判据的 Riemann 可积版本，实际编号的平均趋于 \(\int\varphi\,d\nu\)。第 4 节的实解析性与第 3 节的发散使 \(H\) 在连通的 \((0,1)\) 上非常数。对每个有限 \(h\)，水平集 \(\{H=h\}\) 离散，且由发散限制在紧子弧内，因而为有限集。故 \(\nu\) 无原子，每个固定实阈值都有
\[
 \lim_{N\to\infty}\frac1N\#\{n\le N:t_n\ne0,\ H(t_n)>h\}
 =\nu((h,\infty))=m\{t\in(0,1):H(t)>h\}.
\]
严格或非严格上尾具有相同极限。对有限 \(h\)，端点发散使 \(H>h\) 覆盖两个正长的穿孔邻弧，故上尾严格正。独立地，令 \(M_\delta=\max_{[\delta,1-\delta]}H\)。若 \(h>M_\delta\)，上尾只落在 \(U_\delta\)，占比极限至多 \(2\delta\)，再令 \(\delta\downarrow0\)。因此上尾在阈值趋于无穷时趋零，次序是先取编号极限，再升高阈值。也可用公开行列式证书给出的几何读数表达界。写 \(\tau(d)\) 为 \(D_\theta\) 在半圆上的逆函数。如果已经验证 \(0<D_\theta(t)<d_-\) 蕴含 \(H(t)>h\)，且 \(D_\theta(t)\ge d_+\) 蕴含 \(H(t)\le h\)，则尾密度介于 \(2\tau(d_-)\) 与 \(2\tau(d_+)\) 之间，其中 \(0<d_\pm<1\)。两道蕴含仍须由热系数或局部能量控制核对。\(H\) 在内部达到正最小值，像是 \([\min H,\infty)\)，任一与此区间内部相交的非空开区间有正 \(\nu\) 测度。

令 \(g_n\) 为上升支 \(1+\vartheta(g_n)/\pi=n-\tfrac12\) 的解，\(\tilde t_n=\{\alpha g_n\}\)。有序计数的截端面积恒等式将 \(\sum_{n\le N}|\gamma_n-g_n|\) 写为两列截断计数之差的绝对值积分。Riemann–von Mangoldt 把计数差界为 \(1+|S(t)|\)，上端高度为 \(O(N/\log N)\)。Selberg 无条件连续均方 \(\int_2^T|S(t)|^2dt\ll T\log\log T\) 给平均高度位移 \(O(\sqrt{\log\log N}/\log N)\)。这套比较保留重复纵坐标与截在重数中间的任意前缀。圆距离不大于 \(\alpha|\gamma_n-g_n|\)。Weyl 字符在圆上 Lipschitz，故平滑相位也等分布，平滑相位等于零的编号仍只有密度零。[同编号输运及无条件矩](ch39-actual-smooth-gauge-disagreement-rate.md) · [一阶面积证明](ch39-prime-clock-average-height-transport.md)

对每个固定 \(\varepsilon>0\)，先删两列落入 \(U_\delta\) 的编号，删去部分的上密度至多 \(4\delta\)。在余下的闭弧上由 \(H\) 一致连续，存在 \(\eta>0\) 使相位圆距小于 \(\eta\) 即给 \(|H(t_n)-H(\tilde t_n)|<\varepsilon\)。Markov 不等式和输运估计给圆距至少 \(\eta\) 的编号密度为零。令 \(\delta\downarrow0\)，即有
\[
 \lim_{N\to\infty}N^{-1}\#\{n\le N:t_n\tilde t_n\ne0,\
 |H(t_n)-H(\tilde t_n)|>\varepsilon\}=0 .
\]
若两列对固定阈值 \(h\) 的分类不同，必有上述差值大于 \(\varepsilon\)，或实际侧落在 \([h-\varepsilon,h+\varepsilon]\)。先取编号极限，再用 \(\nu(\{h\})=0\) 令 \(\varepsilon\downarrow0\)，得每个固定阈值的分类分歧也有零自然密度。这里的量词只给逐固定阈值的渐近频率。矩收敛还需一致可积性，移动阈值需控制相应误差。首枚实际与平滑折叠相位经 Arb 认证互异，个别有限编号的 \(H\) 值及等谱判定仍需求解该相位的连接或算子。行列式数值及规范阈值的有限编号读数各有其独立定义。

每条合格实际子序列若 \(t_n\to0\) 都有 \(H(t_n)\to+\infty\)。反过来，正则相位的紧弧有界性使任何 \(H(t_{n_j})\to+\infty\) 的子序列都满足 \(d_{\mathbb T}(t_{n_j},0)\to0\)。逐次取更大编号及更高的 \(H\) 严格阈值，即得到无穷多两两不等谱的实际纵坐标。同一纵坐标的重数只重复同一相位，严格增加的 \(H\) 排除了这种重复。所有比较可在同一固定质量单位下进行。发散的是由整个绝对正谱确定的局部热系数。逐个固定序号的 Dirac 本征值或谱隙的发散需要各自的谱收敛论证。原四问仍开放，按同一主联络无事后拟合的标准为 **0/4**。[《量子计算的几何直觉》§33.9][book] · [《Omega 统一》§15.3][omega]

## 6. 可携复算

在 replay 目录用 Python 3 与 python-flint 执行。脚本固定已公开的相邻源文件摘要，使用首枚证书的精确高度格、Arb 全带计数和首个计数中点的有向区间。固定 \(\Re z=1/4\) 时，digamma 级数中 \(\Re\psi(z)\) 的每个依赖正虚部的项都递增。因此左端导数为正与两端异号认证上升支的中点。脚本也独立复算格内积、中心乘法配对、热系数常数和球半径下界。Hermitian–Einstein 方程、弱收敛和无限编号极限由上文证明。脚本提供有限的相位区间与局部能量判据。[复算源码](ch39-actual-zero-heat-spectrum-collision-law.py)

~~~sh
python3 -B ch39-actual-zero-heat-spectrum-collision-law.py
~~~

Python 3.12.13、python-flint 0.9.0，256 位 Arb、单线程，退出 0，标准错误为空。含末尾换行的 572 字节标准输出 SHA-256 为 `a1453a99f2f68249c4387b0e648b4a5016d86ca14dd74ccae4e8c437e673c5ad`。此外原首零点、全相位、d94023006 行列式反演以及本地两份碰撞证书和六阶热系数证书均复跑退出 0。本地碰撞与热系数证书的公开版本尚未确认，其所需证明已写在第 2–3 节。球内能量至少 \(12\pi^2\) 时，下表给严格正的可检验下界。

| \(r\) | \(1/8\) | \(1/16\) | \(1/32\) | \(1/64\) |
| --- | ---: | ---: | ---: | ---: |
| \(H\) 下界 | \(1/45\) | \(1/9\) | \(7/15\) | \(17/9\) |

[book]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#153-四座精炼的开放问题路标
