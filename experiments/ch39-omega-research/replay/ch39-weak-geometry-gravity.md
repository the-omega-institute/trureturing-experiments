# 中心弱磁通的 Kähler 引力障碍与 Higgs 阈值两侧的尺度势

固定复结构、味通量及弱行列式联络后，中心弱磁场给出的内部应力在每一点都破坏 Kähler Ricci 张量的 \(J\) 不变性。无翘曲时，这直接排除内部 Einstein 方程。允许光滑翘曲时，同一分量在闭四环面上的积分仍给出矛盾。沿固定平坦形状改变内部尺度，穿过弱 Higgs 阈值也无法产生非负能量的四维 Einstein 标架径向极小值。下文给出这两个模型内结果的书面证明及精确算术复算。[味涡旋引力基线][gravity] · [固定弱行列式的模型][weak]

## 作用与固定数据

取 \(X=\mathbb R^4/\mathbb Z^4\)，\(z_1=x_1+ix_2,\ z_2=x_3+ix_4\)，\(\beta=dx_1\wedge dx_3\)。八维作用采用基线的 Einstein–Hilbert 项 \((R-2\Lambda_8)/(2\kappa_8)\)，\(\kappa_8>0\)，并用同一度规耦合两组相加的最小两导数物质项。所有物质场只有内部分量并只依赖 \(X\)。费米子是探针。

味项沿用 \(L=B^3\)、\(c_1(L)=3e_{12}+9e_{34}\) 和一组三分量截面 \(s\)。在 \(L\) 的单位荷约定下，曲率为实二形式 \(F\)，磁能密度为 \(\rho_F=|F|_h^2/(2e^2)\)，势为 \(V_F=e^2(\tau-|s|^2)^2/2\)。以下局部证明只要求 \(F^{0,2}=0\) 和 \(\bar\partial_a s=0\)。非零 BPS 涡旋满足这两项，零凝聚的平行参考曲率 \(F_0=2\pi(3e_{12}+9e_{34})\) 也满足。

弱项在 \(W=A^3\oplus\mathbf 1\) 上固定行列式联络及曲率 \(6\pi\beta\)，磁能密度采用 Hermitian 曲率约定 \(\rho_W=\operatorname{tr}|F_W|_h^2/(2g^2)\)。双重态 \(H\) 的势为 \(\lambda_H(|H|^2-v^2)^2\)。取 \(e,g>0,\ \tau>0,\ v^2\ge0\)，径向结果采用 \(\lambda_H\ge g^2/4\)。中心正常态为 \(F_W=3\pi\beta I_2,\ H=0\)，因此 \(\rho_W=(3\pi)^2|\beta|_h^2/g^2\)，弱势密度为 \(V_0=\lambda_H(v^2)^2\)。固定的行列式联络从 \(13\) 二环面拉回，沿核纤维方向的扭转取平凡。[弱中心联络及其粘接][weak] · [味 BPS 能量及存在范围][flavor]

## 逐点和积分障碍

设 \(G=f^2 g_4+h\)，\(g_4\) 是四维 Lorentz 度规，\(f>0\) 光滑。用基线八维 Einstein 方程的迹反转系数 \(1/6\)，令 \(\rho=\rho_F+\rho_W\)、\(\mathsf H_{mn}=\operatorname{Re}\sum_j\langle D_ms_j,D_ns_j\rangle\)、\(U=V_F+V_0+\Lambda_8/\kappa_8\)。在正常态，内部方程是
\[
\operatorname{Ric}(h)_{mn}-4f^{-1}(\nabla_h^2 f)_{mn}
=\kappa_8\left[
   \frac{F_{mp}F_n{}^p}{e^2}+\mathsf S_{W,mn}
   +2\mathsf H_{mn}+\frac{U-\rho}{3}h_{mn}
 \right],
\qquad
\mathsf S_W(Y,Y')
=\frac{2(3\pi)^2}{g^2}
 \langle\iota_Y\beta,\iota_{Y'}\beta\rangle_{h^{-1}}.
\]
其中系数 \(4\) 来自四个外部维度。弱应力中的因子 \(2\) 是 \(\operatorname{tr} I_2\)，且 \(\operatorname{tr}_h\mathsf S_W=4\rho_W\)。

取 \(h\) 为标记复结构 \(J\) 的任意 Kähler 度规。\(\operatorname{Ric}(h)\)、味 Maxwell 缩并张量和 \(\mathsf H\) 都是 \(J\) 不变的，分别由 Kähler 性、\(F\) 的 \((1,1)\) 型以及 \(D_{JY}s=iD_Ys\) 得出。标量项乘 \(h\) 也有同一不变性。取 \(Y=\partial_2\)。则 \(\mathsf S_W(Y,Y)=0\) 而 \(\mathsf S_W(JY,JY)=2(3\pi)^2|dx_3|_{h^{-1}}^2/g^2>0\)。于是常数 \(f\) 时内部方程在每点矛盾，任意裸 \(\Lambda_8\) 与外部曲率皆如此。在对角形状的正交标架中，内部 Ricci 源的 \(11-22\) 差恰为 \(2\kappa_8\rho_W\)。障碍覆盖味零凝聚区域，也排除味单独存在时的 \(1:3\) 自对偶 Bradlow 端点加上中心弱场后的直积。相较基线依赖变动 \(F\wedge F/dV_h\) 的外部方程，这里使用独立的内部张量分量。[基线的外部方程与端点][gravity]

对一般 \(f\)，复双线性延拓所有张量，置 \(Z=(d\bar z_1)^{\sharp_h}\)，这是全局 \((1,0)\) 向量。Kähler 联络在复坐标中的混合 Christoffel 符号为零，故 \(\nabla_{\partial/\partial z_j}d\bar z_1=0\)。升指标得到 \(\nabla_{\partial/\partial z_j}Z=0\)，因此 \(\nabla_ZZ=0\) 且 \(\operatorname{div}_h Z=0\)。写
\[
a=|dx_1|^2_{h^{-1}},\quad d=|dx_3|^2_{h^{-1}},\quad
b=\langle dx_1,dx_3\rangle_{h^{-1}},\quad
c=\langle dx_2,dx_3\rangle_{h^{-1}} .
\]
Hermitian 余度规的正定性给 \(ad-b^2-c^2>0\)。代入 \(\iota_Z\beta=a\,dx_3-(b-ic)dx_1\)，可得
\[
\mathsf S_W(Z,Z)=\frac{2(3\pi)^2}{g^2}a(ad-b^2-c^2)>0 .
\]
每个 \(J\) 不变的对称张量在 \((Z,Z)\) 上为零。内部方程因此要求 \(-4Z(Zf)=\kappa_8 f\,\mathsf S_W(Z,Z)\)。在闭四环面上按 \(dV_h\) 积分，左端是 \(-4\operatorname{div}_h((Zf)Z)\) 的积分，等于零。右端严格为正。

任意光滑内度规下，基线的共形标量曲率式可取总磁能密度 \(\rho\) 及新增常数势 \(V_0\)。令 \(A=\log f\) 和 \(K_F=\operatorname{tr}_h\mathsf H\)，括号
\[
\Lambda_8+\kappa_8(V_F+V_0+2\rho+\tfrac32K_F)+|dA|_h^2
\]
必须在某处为负或恒为零。由于 \(\rho_W>0\) 逐点成立，中心正常态的任何耦合解都需要 \(\Lambda_8/\kappa_8<-V_0\)。即使满足这条必要条件，前述 Kähler 障碍仍成立。[共形恒等式及环面标量曲率论证][gravity]

## 四维 Einstein 标架和两个阈值

选定数值上单位四体积的常 Hermitian 形状 \(h_0\)，令 \(h_r=r h_0\)，\(r>0\)。以无量纲标记坐标计，\(r\) 是面积尺度，长度尺度是 \(\sqrt r\)，内体积是 \(r^2\)。定义
\[
\begin{gathered}
P=\Lambda_{\omega_0}F_0/(2\pi),\qquad
\chi=e^2\tau/(2\pi),\qquad C=4\pi^2/e^2,\qquad
b_0=3\pi|\beta|_{h_0}, \qquad M=b_0^2/g^2,\\
r_F=P/\chi,\qquad r_H=b_0/(2\lambda_H v^2),\qquad
L_8=\Lambda_8/\kappa_8 .
\end{gathered}
\]
当 \(v^2=0\) 时置 \(r_H=\infty\)。因为 \(h_0\) 为单位四体积的 Hermitian 形状，\(P^2\ge108\) 且 \(b_0\ge3\pi\)。方形与面积比 \(1:3\) 的形状依次给 \(P=12,6\sqrt3\)，两者的 \(b_0\) 都为 \(3\pi\)。

由 \(4+4\) 无翘曲约化，静态四维 Einstein 标架势等于内部积分能量乘 \((\mathcal V_*/r^2)^2\)，其中 \(\mathcal V_*\) 是固定参考四体积。具体地，若外部未重标度的度规为 \(g_J\)，置 \(g_J=(\mathcal V_*/r^2)g_E\)，使 \(r^2 R(g_J)\,dV_{g_J}\) 的 Einstein–Hilbert 系数为 \(\mathcal V_*\)。下文从势中约去固定的正因子 \(\mathcal V_*^2\)，于是乘子为 \(r^{-4}\)。在自然单位下，\([r]=L^2\)、\([e^2]=[g^2]=[\lambda_H]=L^4\)、\([\tau]=[v^2]=L^{-6}\)、\([C]=[M]=L^{-4}\)，且 \([V_0]=[L_8]=L^{-8}\)。因此约化势各项的单位是 \(L^{-12}\)，乘回 \(\mathcal V_*^2\) 后是四维能量密度的 \(L^{-4}\)。

味极小能量在 \(r>r_F\) 由 BPS 涡旋达到，在 \(r\le r_F\) 由 \(s=0,\ F=F_0\) 达到。沿固定形状，味贡献与弱正常态的精确贡献为
\[
\mathcal V_F(r)=\frac{C}{r^4}\left[\chi rP-27+\tfrac12(P-\chi r)_+^2\right],
\qquad
\mathcal V_W^N(r)=\frac{M}{r^4}+\frac{V_0}{r^2}.
\]
裸项为 \(L_8/r^2\)。味项在 \(r_F\) 一阶连续。[味势与原尺度约化][flavor]

此处弱磁场模长为 \(b_0/r\)。弱平方分解用 \(\ker\beta\) 的正交补中的常单位标架，故在斜形环面上也成立。投影到 \(13\) 二环面给出带常诱导度规的 黎曼浸没。中心联络从这个商拉回。商上的正磁场定义一个次数三的秩二全纯丛，Riemann–Roch 给出非零最低带截面。它拉回后沿核方向平行，协变动能的 Rayleigh 商恰为 \(b_0/r\)。平方分解因此证明 \(r\le r_H\) 时中心正常态达到弱能量的下确界。若 \(r>r_H\)，最低带方向的二次变分为负，能量严格低于所有 \(H=0\) 配置。两个严格阈值之间的共存区间是 \(r_F<r<r_H\)。当 \(v^2>0\)，区间非空当且仅当 \(e^2\tau/(2\lambda_Hv^2)>2\pi P/b_0\)。方形与 \(1:3\) 的右端分别是 \(8,4\sqrt3\)。这一阈值判断使用商上的最低带见证。下述径向估计直接在四维配置空间上取下确界。[弱平方分解与最低带构造][weak]

## 穿过 Higgs 阈值

令 \(E_W^{\min}(r)=r^4\mathcal V_W^{\min}(r)\) 为内部弱能量的下确界，设 \(r_H<\infty\) 且 \(r\ge r_H\)。平方分解的剩余势为 \(-\delta |H|^2+\eta|H|^4\)，其中 \(\delta=2\lambda_Hv^2-b_0/r\)，\(\eta=\lambda_H-g^2/4\)。当 \(\eta>0\) 固定时，丢掉非负平方，逐点对 \(|H|^2\ge0\) 极小化，得到
\[
0\le M+r^2V_0-E_W^{\min}(r)\le \frac{r^2\delta^2}{4\eta}.
\]
下界在 \(r>r_H\) 严格。由于 \(\delta=O(r-r_H)\)，弱下确界在 \(r_H\) 的一阶导数与正常分支相同。[两种正交形状上已知的严格四次系数结果][quartic]

若 \(\eta=0\)、\(v^2>0\)，可以在全部常 Hermitian 形状上求出破缺侧的精确能量。取原分裂联络 \(F_W=\operatorname{diag}(6\pi\beta,0)\) 与平凡直和项上的平行 \(H\)，令 \(|H|^2=v^2\)。其内部能量为 \(2M\)，与 \(r\) 无关。在 \(r_H\)，有 \(r_H^2V_0=M\)，正常态也给 \(2M\)。任一固定弱配置的内部能量是 \(A_W+rB_W+r^2D_W\)，三个系数依次来自磁能、标量动能和势，均非负。随 \(r\) 单调不减，所以每个配置在 \(r\ge r_H\) 都至少给 \(2M\)，分裂配置取等。弱 Einstein 标架势因而确为
\[
\mathcal V_W^{\min}(r)=
\begin{cases}
M/r^4+V_0/r^2,&r\le r_H,\\
2M/r^4,&r\ge r_H .
\end{cases}
\]
左右斜率分别为 \(-6M/r_H^5\)、\(-8M/r_H^5\)。斜率向下跳，因此加上一阶可微的味项及裸项后，阈值处不能成为径向局部极小值。

若 \(r>r_H\) 的光滑弱极小配置取等，和该配置在 \(r_H\) 的能量比较就得 \(B_W=D_W=0\)。平行且定模的非零 \(H\) 张成平凡线，固定行列式联络给出互补线的曲率 \(6\pi\beta\)。由此弱 Higgs 动能应力为零，弱磁应力是中心情形的两倍。逐点和翘曲积分证明都适用于这个临界四次耦合的破缺源。

## 约化势的全尺度界

对每个固定物质配置，约去共同正常数的 Einstein 标架能量为 \(A/r^4+B/r^3+D/r^2\)，其中 \(A\ge M>0\) 由固定弱行列式的磁能平方分解给出，\(B,D\ge0\)。配置空间独立于 \(r\)。取 \(r_2>r_1\)、\(t=r_1/r_2\)，对每个配置用 \(t^4\) 作下界，并对 \(A\) 用 \(t^4\)、其余项用 \(t^2\) 作上界，再取下确界。记总约化势 \(\mathcal V=\mathcal V_{\rm mat}^{\min}+L_8/r^2\)，则
\[
t^4\mathcal V_{\rm mat}^{\min}(r_1)
\le \mathcal V_{\rm mat}^{\min}(r_2)
\le t^2\mathcal V_{\rm mat}^{\min}(r_1),\qquad
\mathcal V(r_2)\le t^2\mathcal V(r_1)-(t^2-t^4)\frac{M}{r_1^4}.
\]
第一对界给出下确界对 \(r\) 连续。若 \(L_8\ge0\)，总势为正且严格下降。对任意 \(L_8\)，只要 \(\mathcal V(r_1)\ge0\)，右侧任意近邻的势都严格低于 \(\mathcal V(r_1)\)，所以不存在非负能量的径向局部极小值。

在全部 \(r>0\)，固定行列式给弱内部能量下界 \(M\)，平行分裂试探配置给上界 \(2M\)。固定形状上远尺度的总势因此为 \(L_8/r^2+C\chi P/r^3+O(r^{-4})\)。对 \(L_8<0\)，当 \(\mathcal V_{\rm mat}^{\min}(r_1)<|L_8|/(2r_1^2)\) 时，标度下界给
\[
\mathcal V(r_2)-\mathcal V(r_1)
\ge (1-t^2)\bigl[|L_8|/r_1^2-(1+t^2)\mathcal V_{\rm mat}^{\min}(r_1)\bigr]>0 .
\]
势从下方趋于零。小尺度的正磁能发散及连续性还保证这一约化线上达到一个有限的负能量全局极小值。局部 Einstein 方程在中心正常态和上述精确破缺分支仍受 Kähler 障碍约束。

## 四问范围与复算

- Q1 得到指定弱作用内的经典内部阈值、穿越时的导数及临界四次耦合的精确破缺能量。两圈规范匹配、物理 Higgs 质量、尺度律及零点选择仍是开放推导。 [Q1][q1]
- Q2 的味通量已固定。还需从壳与零点动力学选出三代，并构造相互作用手征测度。 [Q2][q2]
- Q3 的费米子作为探针。跨零点的质量与混合律以及质子六维算符系数仍待从同一作用导出。 [Q3][q3]
- Q4 排除了上述 Kähler 源和固定平坦形状上的非负经典径向极小值。局部模型输入包括八维 \(\kappa_8,\Lambda_8\)。洛伦兹自旋二连续极限、牛顿常数的绝对归一化与辐射稳定微正暗能量仍是开放推导。 [Q4][q4]

解析结论由上述书面证明给出。精确算术复算核对弱磁张量在正有理 Hermitian 余度规上的缩并、八维迹反转系数、临界系数和径向标度。复算包取出同名脚本与 JSON 即可运行。

~~~sh
python3 -IB ch39-weak-geometry-gravity.py | diff - ch39-weak-geometry-gravity.json
~~~

[复算程序](ch39-weak-geometry-gravity.py) · [精确结果](ch39-weak-geometry-gravity.json)

[gravity]: https://github.com/the-omega-institute/trureturing-experiments/blob/6a6eb5bed81ef94e3b9db95fd525cb79e74a0e65/experiments/ch39-omega-research/replay/ch39-three-condensate-vortex-gravity.md
[weak]: https://github.com/the-omega-institute/trureturing-experiments/blob/9a41f86532639d920249cb02f7defc802e7d4d64/experiments/ch39-omega-research/replay/ch39-central-weak-vortex.md
[flavor]: https://github.com/the-omega-institute/trureturing-experiments/blob/90853d2451c5f793e86caa5e1c6a4fb9a60715cf/experiments/ch39-omega-research/replay/ch39-three-condensate-vortex-shape.md
[quartic]: https://github.com/the-omega-institute/trureturing-experiments/blob/4f26411ee64dd6cc647955e9f1d18a0c9eabb567/experiments/ch39-omega-research/replay/ch39-weak-quartic-selection.md
[q1]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q1-action-and-ew
[q2]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q2-interacting-chiral-lattice
[q3]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q3-unified-flavor-and-proton
[q4]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q4-lorentzian-gravity-and-dark-energy
