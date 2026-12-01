# 周期自旋在 \(d=\pm1/3\) 邻域的高能交汇排除

固定原五步四环面、短线超荷和乐、1 TeV 边界和给定的一圈场表。对每条在物理取向下自对偶、并有保联络 \(C_5\) 提升的光滑 \(SU(2)\) 味联络，取周期自旋。若 \(d=d_0+\epsilon\bmod1\)，其中 \(d_0=\pm1/3\) 且 \(|\epsilon|\le0.0091\)，则对每个正共同 KK 标尺、每个共同固有时权重 \(0\le w\le1\)，均有
\[
 |\Delta V|<2.00014,\qquad
 V=\tfrac23(A_1-A_2)-\tfrac8{15}(A_2-A_3),\qquad A_i=4\pi/g_i^2.
\]
原窗 \(10^{13}\le\mu/\mathrm{GeV}\le10^{17}\) 中，中心输入至少需要 \(\Delta V>2.97188\)，源输入误差盒内至少需要 \(\Delta V>2.92990\)。因此整个误差盒内均有 \(V<-0.9297\)，两段闭弧上三支逆耦合无法相等。证明对联络一致，适用于荷三扇区的全部此类光滑背景，也适用于下述精确谱条件。 [谱与场表][collision] · [共同固有时证书][window] · [1 TeV 边界][boundary] · [原高能窗][high-window]

## 1. 质量、群迹和运行符号

令 \(G_0=I_4-J_4/5\)，四个周期均为一。倒格范数是 \(\|\xi\|_*^2=|\xi|^2+(\sum_i\xi_i)^2\)。味丛记作 \(E\)，其行列式有单位平行截面。取平坦角色 \(F_\theta\)，自对偶性使负手征平方成为
\[
 D^+D^-=\mathbf1_{S_0^-}\otimes\nabla_\theta^*\nabla_\theta ,
 \qquad \dim_{\mathbb C} S_0^-=2.
\]
若其第 \(k\) 个本征值为 \(\lambda_{\theta,k}\)，按重数计 \(m_{\theta,k}=M_{\rm KK}\sqrt{s_{\theta,k}}\)，其中 \(s_{\theta,k}=\lambda_{\theta,k}/(4\pi^2)\)。于是 \(K_\theta(\tau)=\sum_k e^{-\tau s_{\theta,k}}\) 已含两重负手征自旋。每个正谱负手征模与正手征伙伴组成一个四维 Dirac 层。荷三扇区内，平行味线会迫使无迹曲率处处为零，因而五塔均为正谱，净手征三代计入标准模型基线。更一般的谱界可以用含零本征值的完整负手征谱，有限窗中矢量型零模同样按 Dirac 层计。 [量纲、手征配对与五个群迹][collision]

写 \(e=(0,0,1,-1)\)、\(\theta_a=q_a d e\)。GUT 归一给 \(Y=q_a/6\)、\(T_1=(3/5)Y^2d_3d_2\)。色、弱基本表示的指标各为 \(1/2\)，再乘旁观维数。每个 Dirac 层的 \(b^a=(4/3)T(a)\)，投影行向量为 \(p=(2/3,-6/5,8/15)\)。

| 表示 | \(q_a\) | \(b^a\) | \(c_a=p\cdot b^a\) |
| --- | ---: | --- | ---: |
| \(Q\) | \(1\) | \((2/15,2,4/3)\) | \(-8/5\) |
| \(U\) | \(-4\) | \((16/15,0,2/3)\) | \(16/15\) |
| \(D\) | \(2\) | \((4/15,0,2/3)\) | \(8/15\) |
| \(L\) | \(-3\) | \((2/5,2/3,0)\) | \(-8/15\) |
| \(E\) | \(6\) | \((4/5,0,0)\) | \(8/15\) |

中性表示的权为零。五行 \(b^a\) 之和为 \((8/3,8/3,8/3)\)。若物理固有时为 \(u\)，令 \(\tau=uM_{\rm KK}^2\)，则 \(du/u=d\tau/\tau\)。将同一个权 \(w\) 用于五塔，有
\[
 \Delta V=-\frac{1}{4\pi}\int_0^\infty w(\tau)
            \sum_a c_a K_{\theta_a}(\tau)\,\frac{d\tau}{\tau}.
\]
有限物理窗 \(u\in[\mu^{-2},\mu_0^{-2}]\) 是其中的特例。对一个无质量 Dirac 层，当 \(\mu\ge\mu_0\) 时该窗的积分是 \(2\log(\mu/\mu_0)\)，故逆耦合改变量为 \(-b^a\log(\mu/\mu_0)/(2\pi)\)。共同参考谱或各支共同等量匹配在投影内消去。 [原有限窗处方][boundary]

\(SU(2)\) 的平行交替式识别基本与对偶表示。其平行反线性等距映射也给 \(K_{ze}=K_{-ze}\)，谱按重数相等。加整数角色只重标截面。在 \(d=d_0\)，三个夸克角色经反号及整数平移一致，两个轻子角色均为整数。令 \(I_q,I_\ell\) 为这两组共同谱的加权积分。对有限窗，三支修正除共同等量位移外为 \(-(I_\ell-I_q)B_{LE}/(4\pi)\)，其中 \(B_{LE}=(6/5,2/3,0)\)。由于 \(p\cdot B_{LE}=0\)，共振圆心的 \(\Delta V=0\)。对一般共同权，可在投影的被积式内先作同样的取消。

## 2. 用五循环给短线谱加下界

先在秩二味丛上取 \(L^2(dV/\mathrm{vol}(X))\) 归一的最低本征截面 \(u_1\)，角色为 \(ze\)，平方质量为 \(s=\|\nabla u_1\|_2^2/(4\pi^2)\)。原循环 \(R\) 轮换五步 \(v_1,\ldots,v_5\)，其中 \(v_i\) 为前四个整基步而 \(v_5=-\sum_{i=1}^4v_i\)。用等变的保联络同构把 \(u_1\) 旋转得 \(u_2\)，其角色为 \((R^2)^*(ze)\)，能量和范数相同。五步上的两个角色分别是 \((0,0,z,-z,0)\) 和 \((z,-z,0,0,0)\)。其和与差的标量平方谱隙均为 \(4\|z\|_{\mathbb T}^2\)，其中 \(\|z\|_{\mathbb T}=\operatorname{dist}(z,\mathbb Z)\)。各步分别取最近整数给出下界，两个互反对各取相反的最短实提升，使五分量实和为零并达到该界。 [五步几何][rotation] · [联合导数估计][masks]

令 \(B\) 为两截面的共同无穷范数上界。对标量周期热核用 Kato 半群支配，再以 Cauchy–Schwarz 估计归一化时间 2 的每行 \(L^2\) 范数，得
\[
 B^2=e^{4s}\Theta(4),\qquad
 \Theta(t)=\sum_{n\in\mathbb Z^4}e^{-t\|n\|_*^2}.
\]
这里等式选定可用的上界 \(B\)。置 \(f=\langle u_1,u_2\rangle\)、\(h=u_1\wedge u_2\)，它们分别为角色差与和的标量截面。Gram 恒等式给 \(|f|^2+|h|^2=|u_1|^2|u_2|^2\)。对 \((B^2-|u_1|^2)(B^2-|u_2|^2)\ge0\) 积分，便得到
\[
 \|f\|_2^2+\|h\|_2^2\ge B^2(2-B^2).
\]
对 \((f,h)\) 用乘积法则。两项分别只微分 \(u_1\) 或 \(u_2\)，Gram 恒等式把各项的点态范数化为 \(|\nabla u_1||u_2|\) 或 \(|u_1||\nabla u_2|\)。联合 \(L^2\) 三角不等式给
\[
 \frac{\|\nabla f\|_2^2+\|\nabla h\|_2^2}{4\pi^2}\le4B^2s.
\]
对左边用两个标量谱隙的下界，消去 \(4B^2\)，得到 \(s\ge(2-B^2)\|z\|_{\mathbb T}^2\)。如果 \(s\le0.04\)，复算认证 \(B^2<1.1815<2-0.90^2\)。若 \(s>0.04\)，质量根本身大于 \(0.2\)。所以对全部有序层（包括两重旋量）均有
\[
 \sqrt{s_{ze,k}}\ge\min(0.2,\,0.90\|z\|_{\mathbb T}).
\]
此处只用等变秩二协变平方、平行行列式和固定度量，允许任意曲率大小。

在同一周期平凡化上，\(\nabla_{ze}/(2\pi)\) 与 \(\nabla_{z'e}/(2\pi)\) 相差常值乘法算子，其范数是 \(\sqrt{2}|z-z'|\)。对任一试探子空间，三角不等式比较这两个算子作用于单位向量的范数，再对所有给定维数的子空间作极小化，得有序质量根的 Lipschitz 不等式。整数平移和反号可先用于任一端。

## 3. 全部谱层的积分界

记 \(P=32/15\)，正权和与负权绝对值和各为 \(P\)。在 \(0<\tau\le3\)，零绕数项在 \(\sum c_a K_{\theta_a}\) 中精确消去。每个其余绕数的绝对热核由秩四的标量高斯上界控制。用 \(c_n=\pi^2 n^{\mathsf T}G_0 n\)，原证书给
\[
 S(T)=\frac{4\pi^2}{\sqrt5}
       \sum_{n\ne0}\frac{(1+c_n/T)e^{-c_n/T}}{c_n^2},
 \qquad S(3)<0.991544.
\]
因此这段对 \(|\Delta V|\) 的贡献至多 \(2P S(3)/(4\pi)\)。从 \(\tau=3\) 起，将前四层与 \(k\ge5\) 分开。原证书的热迹支配给 \(K_a(3)\le4\Theta(3)<4.2\)，而 \(5e^{-3s_{a,5}}\le K_a(3)\)，故
\[
 s_{a,k}\ge s_{a,5}\ge \log(5/4.2)/3>0.055\qquad(k\ge5).
\]
五塔的尾迹各自介于零与 \(4.2e^{-0.055(\tau-3)}\) 之间，因而带符号的尾迹绝对值至多 \(P\) 倍此上界。用 \(E_1(x)=\int_x^\infty e^{-t}\,dt/t\)，该段贡献至多 \(P\cdot4.2e^{0.165}E_1(0.165)/(4\pi)\)。 [绕数和、热迹与尾界][window]

前四层逐序号配对。带负权的 \(Q\) 与 \(U,D\) 比较，配对权为 \(16/15,8/15\)。带负权的 \(L\) 与 \(E\) 比较，配对权为 \(8/15\)。这三对的荷和分别为 \(-3,3,3\)，故将配对的一端反号后，差由整数和 \(\pm3\epsilon\) 构成。有序质量根之差至多 \(3\sqrt2|\epsilon|\)。在夸克三塔上，\(\|q_a d\|_{\mathbb T}\ge 1/3-4|\epsilon|\)，于是两端较小的质量根仍不低于 \(0.2\)。轻子角色的圆距离为 \(3|\epsilon|,6|\epsilon|\)，故较小质量根至少是 \(0.90\cdot3|\epsilon|\)。于 \(\epsilon\ne0\)，两类配对中大质量与小质量之比分别至多
\[
 R_q=1+3\sqrt2(0.0091)/0.2,\qquad R_\ell=1+\sqrt2/0.90.
\]
当 \(\epsilon=0\) 时逐层完全等谱，允许两个轻子对应质量同时为零。对任意两正质量 \(m_1,m_2\)，热指数之差在正时间轴上恒号，故任意共同窗的绝对积分至多
\[
 \int_0^\infty |e^{-\tau(m_1/M_{\rm KK})^2}-e^{-\tau(m_2/M_{\rm KK})^2}|
 \frac{d\tau}{\tau}=2|\log(m_2/m_1)|.
\]
等式由先沿平方质量积分再交换正积分次序取得。四层总贡献至多 \(8((8/5)\log R_q+(8/15)\log R_\ell)/(4\pi)\)。三项之和的区间为 \((2.00013,2.00014)\)。成对相减同时处理 \(\epsilon=0\) 和任意接近零的 \(\epsilon\)，投影积分对所有共同可测 \(w\) 绝对可积。

## 4. 原能窗与余下相位

标准模型的 \(b^{\rm SM}=(41/10,-19/6,-7)\) 给 \(p\cdot b^{\rm SM}=14/5\)。因此 \(dV_{\rm SM}/d\log\mu=-(14/5)/(2\pi)\)。取 \(\mu_0=1\) TeV，原 \(g\) 的中心值与矩形半宽分别为 \((0.467453,0.63811,1.0583)\) 和 \((0.000027,0.00003,0.0030)\)。中心 \(V_{\rm SM}\) 的零点是 \(\log_{10}(\mu/\mathrm{GeV})=10.10373645\ldots\)。在误差盒上 \(V_{\rm SM}\) 最大的角点依次取 \(g_1\) 的下端、\(g_2\) 的上端、\(g_3\) 的下端。整个高能窗中，最大值达到于左端 \(\mu=10^{13}\,\mathrm{GeV}\)。两类输入所需的正 \(\Delta V\) 均超过三项积分预算。 [边界定义与出处][boundary] · [原高能窗][high-window]

在弧外可以用已知的消尺度投影 \(J=(23/6)(A_1-A_2)-(109/15)(A_2-A_3)\)。若 \(Q,L\) 的最低平方质量均至少为 \(1/3000\)（单位 \(M_{\rm KK}^2\)），其单侧热迹界只需这两个负权塔的正隙，在上述整个误差盒内给 \(J<-0.4701\)。若其中一塔低于这个门槛，把第 2 节的 \(B^2\) 改取 \(e^{6s}\Theta(6)\)，可得 \(\|q_a d\|_{\mathbb T}<0.01828\)。对 \(L\) 而言，其两条非中心候选弧半宽为 \(0.01828/3<0.0091\)，已由本文排除。在 \(d=0\bmod1\) 五塔等谱，\(J=J_0<0\)。中心余弧 \(\|d\|_{\mathbb T}<0.01828\) 包含在已获排除的 \(\|d\|_{\mathbb T}\le1/12\) 中。因而在原 \(10^{13}\) 至 \(10^{17}\) GeV 能窗内，周期自旋的整个相位圆都排除交点。结合给定 1 TeV 中心边界的十四种自旋排除，只余 \((0,0,1/2,1/2)\) 上的必要角窗；其总长度至多为 \(699/12500\)。 [中央弧与共同轻谱](ch39-periodic-spin-common-light-tower-cancellation.md) · [已有自旋与低谱排除][masks] · [单侧热迹证书][window]

第 3 节还给出一个直接的谱判据。保持同一场表与共同窗，要求短时投影积分满足同一个 \(2P S(3)\) 上界、五塔均满足 \(K_a(3)<4.2\)，且前四层逐序号满足上述两类质量比界（零质量须成对相等），便得到同一投影排除。五循环的作用是对所有指定 \(SU(2)\) 背景推出这些配对界。物理结论限于给定一圈场表与共同匹配。第 39 章原四问依旧开放，由同一主联络无事后拟合的验收仍为 \(0/4\)。 [《量子计算的几何直觉》原四问][book] · [《Omega 统一》第十五章][omega]

## 5. 区间复算

在同一 replay 目录用 Python 3.12.13 和 python-flint 0.9.0 执行。脚本固定输入的 SHA-256，用精确有理数核对荷表、群迹与旋转步值，复用原证书的格壳和、几何尾界及指数积分算法。其余常数以单线程 192 位 Arb 区间验证，覆盖整弧的论证由上述解析不等式给出。 [复算脚本](ch39-periodic-spin-one-third-high-window-exclusion.py)

~~~sh
python3 -B ch39-periodic-spin-one-third-high-window-exclusion.py
~~~

实际退出码为 0，标准错误为空。

~~~text
Upper expression for B^2 at s <= 0.04 in (1.1813, 1.1815)
S(3) in (0.991543, 0.991544)
4 Theta(3) in (4.199041, 4.199042)
UV bound in (0.33665, 0.33666)
Long-time tail bound in (1.16302, 1.16303)
First four levels bound in (0.50044, 0.50046)
Total |Delta V| bound in (2.00013, 2.00014)
Center SM zero log10(mu/GeV) in (10.103736, 10.103737)
Min required Delta V, center in (2.97188, 2.97189)
Min required Delta V, input box in (2.92990, 2.92991)
If both Q,L gaps >= 1/3000, J < -0.4701 throughout the input box.
Periodic complement: only 0 < dist(d,Z) < 0.01828 remains to be checked.
Both closed periodic-spin satellite arcs excluded throughout the original high window.
~~~

[collision]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad85f436e6163e9114f81b4718ff6107db6871c0/experiments/ch39-omega-research/replay/ch39-instantonic-collision-twist-spectrum.md
[window]: https://github.com/the-omega-institute/trureturing-experiments/blob/8e1619cc2c425fd18a24607a84becfabc6ba4fd1/experiments/ch39-omega-research/replay/ch39-uniform-collision-gauge-window-on-interior.md
[boundary]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad85f436e6163e9114f81b4718ff6107db6871c0/experiments/ch39-omega-research/replay/ch39-global-finite-energy-dirac-threshold-window.md
[high-window]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch04-gauge-crossings-and-monotone-barriers.md#sec-ou-ch04-s01
[rotation]: ch39-cyclic-five-step-orbit-serre-index.md
[masks]: ch39-equivariant-low-spectrum-spin-gauge-obstruction.md
[book]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q1-action-and-ew
