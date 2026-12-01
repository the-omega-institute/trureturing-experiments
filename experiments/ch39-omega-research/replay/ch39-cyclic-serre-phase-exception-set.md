# 五步循环 Serre 构造的全部实相位例外

固定原贝伦德壳的首钟、原五步和首枚零点见证所选的五角星主极化。令 \(Z(t)=\{t v_i\bmod\mathbb Z^4:1\le i\le5\}\)。在闭区间 \([0,1]\) 上，五点构造**恰在 \(t=0,1\) 失败**，这两个端点代表同一个相位。对每个实数 \(0<t<1\)，五点互异，任选四点对 \(H^0(X,L^{\otimes2})\) 的取值都是同构，且任意平移的 theta 除子至多含其中三点。因此每个这样的 \(t\)，包括 \(1/2\)，都给出相对于原度量所定 Kähler 类的斜率稳定秩二 Serre 扩张，复取向下 \(c_2=3\)。证据为下文的解析推导和外向区间复算。[首枚零点见证][first] · [首枚复算][first-py] · [本篇复算](ch39-cyclic-serre-phase-exception-set.py)

## 1. 标记及归一化

取 \(v_i=E_i\)（\(1\le i\le4\)）、\(v_5=-\sum_{i=1}^4 E_i\)，并令 \(R v_i=v_{i+1}\)，下标模五。度量为 \(G=I_4-\mathbf1\mathbf1^{\mathsf T}/5\)。整交替形式 \(f=(0,1,-1,0,1,0)\) 的分量依次为 \(12,13,14,23,24,34\)。反转物理取向，以 \(f_+=(f-*_{\rm phys}f)/2\) 定 \(\omega=\sqrt{2}f_+/|f_+|_G\)，四环面的复结构 \(J\) 满足 \(G(Ju,w)=\omega(u,w)\)。这些选择给出 \(f\) 的主极化和 \(R\) 的全纯作用。标记度量及物理手征的源为固定秩五模型，极化及周期标记沿用首枚零点见证。[秩五源文][source] · [秩五复算][source-py] · [固定实验树][tree] · [首枚见证 §1–2][first]

辛基为 \((E_1,E_2,E_3,E_3+E_4)\)。在此基中写实坐标 \(u=(p,q)\)，其中 \(p=(u_1,u_2)\)、\(q=(u_3-u_4,u_4)\) 的右边使用原整基坐标。复坐标 \(z=p+\Omega q\) 的首组周期为 \(I_2\)。设辛基中 \(J\) 的前两列为 \(\binom{U}{W}\)，则 \(\Omega=(-U+iI_2)W^{-1}\)。记 \(Y=\Im\Omega\)。复算从这组定义向外计算 \(\Omega\)，核对 \(Y\succ I_2/2\) 和 \(\max_{ij}|\Omega_{ij}|<2\)。定义
\[
\begin{aligned}
S_{\ell,\alpha,\beta}(p,q)
  &= e^{\pi i\ell q^{\mathsf T}z}\,
     \theta[\alpha,\beta](\ell z\mid \ell\Omega)\\
  &=\sum_{n\in\mathbb Z^2}\exp\!\left(
  \pi i\ell\big[(w+q)^{\mathsf T}\Omega(w+q)+(2w+q)^{\mathsf T}p\big]
  +2\pi i w^{\mathsf T}\beta\right),\qquad w=n+\alpha.
\end{aligned}
\]
这里的指数前因子含有实正模长和相位。沿各条直线使用未折回的提升 \(p(t),q(t)\)，避免在 \(1/2\) 改变提升。主线丛 \(L\) 取唯一的循环不变对称特征 \((2\alpha;2\beta)=(1,1;1,0)\)，其 theta 除子记为 \(\Theta\)。平方线丛的有序基由 \(\ell=2\)、\(\alpha=(0,0),(0,1/2),(1/2,0),(1/2,1/2)\)、\(\beta=0\) 给出。基的周期乘子相同，Fourier 指数在四个不同的模二类，故线性无关。主极化及消没给 \(h^0(L^{\otimes2})=4\)，所以这四个函数构成一组截面基。[特征与平方线丛的推导][first] · [DLMF §21.2–21.3](https://dlmf.nist.gov/21.2)

每条仿射线的指数是 \(t\) 的二次多项式。在任一紧复 \(t\) 集上，关于 \(n\) 的实部有负定二次项、至多线性增长的扰动及有界常数。因此级数局部一致绝对收敛，各取值和行列式关于 \(t\) 整解析。首枚实际正零点的见证在 \(t_\star\in(0.92708282782569018223119,0.92708282782569018223120)\) 认证了五个行列式和五张不变 theta 平移的非零取值。从其所用的中心化提升切换到这里的未折回提升，只会乘非零的周期因子及归一化因子。因而这些函数各自具有至少一个非零点。解析零点孤立，紧集 \([0,1]\) 上只有有限个。下文确定确切位置和阶数。[首枚见证 §1、§3][first]

## 2. 四点行列式的精确分解

记 \(r_j(t)\) 为点 \(tv_{j+1}\) 的四个归一化平方截面取值组成的行，\(j=0,\ldots,4\)。用
\[
H(z,w)=\bar z^{\mathsf T}Y^{-1}w,\qquad
F(z)=e^{\pi\ell z^{\mathsf T}Y^{-1}z/2}\theta[\alpha,\beta](\ell z\mid\ell\Omega)
\]
写出同一截面的全纯表示，则 \(S=e^{-\pi\ell H(z,z)/2}F(z)\)。在 \(\ell=2,\ \beta=0,\ 2\alpha\in\mathbb Z^2\) 时，标准 theta 周期公式给
\[
 F(z+\lambda)=
 e^{\pi\ell H(\lambda,z)+\pi\ell H(\lambda,\lambda)/2}F(z)
 \qquad (\lambda=p_0+\Omega q_0,\ p_0,q_0\in\mathbb Z^2).
\]
常数相位 \(\exp(\pi i\ell q_0^{\mathsf T}p_0+2\pi i\ell\alpha^{\mathsf T}p_0)\) 为一。\(H\) 的虚部就是 \(f\)，故 \(R\) 保持 \(H\) 和此周期律。于是 \(F\mapsto F\circ R\) 在线性空间上给一个固定矩阵 \(M\)，满足 \(M^5=I\)。归一化实因子也保持，因而 \(r_{j+1}=r_j M\)（下标模五）。同一周期律给 \(S(u+\lambda)=e^{2\pi i f(\lambda,u)}S(u)\)。对 \(u=tv_{j+1},\lambda=v_{j+1}\)，其因子恰为一。四个基截面都是偶函数，归一化因子也为偶函数，故每个 \(r_j\) 同时为偶函数和一周期函数。[theta 周期律][dlmf]

令 \(\zeta=e^{2\pi i/5}\)，并定义
\[
 b_m(t)=\sum_{j=0}^4\zeta^{-mj}r_j(t),\qquad
 g_m(t)=\sum_{j=0}^4\zeta^{-mj}S_{2,0,0}(tv_{j+1}) .
\]
\(b_m(t)\) 是 \(M\) 的左 \(\zeta^m\) 特征行或零行，\(g_m(t)\) 是它的第一坐标。区间复算在 \(1/2\) 认证 \(m\in\mathcal M=\{0,1,2,4\}\) 的四个 \(g_m\) 非零。空间维数为四，故这四个特征空间各为一维且 \(m=3\) 的特征空间为零。取 \(B_m=b_m(1/2)/g_m(1/2)\)，则 \(b_m(t)=g_m(t)B_m\)。Fourier 反演给出
\[
 r_j(t)=\frac15\sum_{m\in\mathcal M}\zeta^{jm}g_m(t)B_m.
\]
五阶 Fourier 矩阵的逆等于共轭转置除以五，每个逆元非零。由余子式公式，删任一行和缺失的第 \(3\) 列后，四阶子式都非零。令 \(d_i(t)\) 为去掉 \(v_i\) 后按原顺序取行的行列式。每个 \(d_i\) 都等于四因子的乘积乘以一个非零常数，且其归一化精确相同
\[
 D(t)=\frac{d_i(t)}{d_i(1/2)}
     =\prod_{m\in\mathcal M}\frac{g_m(t)}{g_m(1/2)} .
\]
它的零点和阶数同时适用于五个四点子集。[循环特征与 Fourier 子式的独立推导](ch39-cyclic-five-step-orbit-serre-index.md#3-唯一对称不变线丛与轨道取值)

把步号绕 \(v_1\) 反射的格映射 \(A\) 固定 \(v_1\)，交换 \(v_2,v_5\) 与 \(v_3,v_4\)。整矩阵核对 \(A\) 保持 \(G\) 和物理取向并反转 \(f\)，所以也反转 \(\omega\)，满足 \(AJ=-JA\)。它把 \(H\) 送到其共轭。因上述平方截面的周期律，\(F\mapsto\overline{F\circ A}\) 是该截面空间的反线性同构，给 \(r(Au)=\overline{r(u)}K\)，其中 \(K\) 为常可逆矩阵。去掉 \(v_1\) 后余下四点被 \(A\) 置换。取行列式给 \(d_1(t)=c\overline{d_1(t)}\)，\(c\) 与 \(t\) 无关。在 \(t=1/2\) 除去同样的因子，得 \(D(t)\) 对实 \(t\) 为实。

## 3. 整个相位圆的区间证书

截断方窗为 \(|n_i|\le8\)。写上式的指数为 \(P_n(t)\)，\(m=\max_i|n_i|\)。下文实际计算的线满足 \(|p_i|\le2\)、\(|q_i+\alpha_i|\le1\)、\(|2w_i+q_i|\le2m+2\)，且各斜率绝对值至多一。由 \(Y\succ I/2\)，当 \(m\ge9\) 时
\[
 \Re P_n\le-\tfrac32(m-1)^2,\qquad
 |P_n'|\le150(m+1),\qquad |P_n''|\le126.
\]
后两式来自逐项微分和 \(|\Omega_{ij}|<2\)，例如 \(|P_n'|\le\pi\ell(20(m+1)+4)\)，\(|P_n''|\le20\pi\ell\)。因此被舍弃的每一项及其一、二阶导数的模长都不超过
\[
 (200(m+1))^2 e^{-3(m-1)^2/2}.
\]
第 \(m\) 层有 \(8m\) 项。相邻层上界的比至多 \((10/9)(11/10)^2e^{-51/2}<1/2\)，整个尾项及其各阶导数的遗漏量都小于 \(16\cdot9\cdot2000^2e^{-96}<2\cdot10^{-33}\)。复算将尾界的上端点加入实部、虚部的误差半径。矩阵、截断和导数中的所有算术使用 Arb 外向球。[Arb 球算术](https://flintlib.org/doc/arb.html) · [复算程序](ch39-cyclic-serre-phase-exception-set.py)

以 \(h_m(t)=\Re(c_m g_m(t))\) 作实投影，按 \(m=0,1,2,4\) 取 \(c_m=(1,\zeta,\zeta,\zeta^4)\)。每个正值区间以有理中点 \(s\) 作 \(h(I)\subset h(s)+(I-s)h'(I)\)，不足以证明正值的区间二等分。端点段直接包围所需导数。各小区间均为闭区间，覆盖包括所有分割点。令 \(\delta=1/32\)。

| 区间 | 所证实量 | 闭子区间数 | 共同严格下界 |
| --- | --- | ---: | ---: |
| \([0,\delta]\) | \(h_0\) | 1 | 4.963006119 |
| \([0,\delta]\) | \(h_1'',h_2'',h_4''\) | 1 | 6.381494221 |
| \([\delta,1/2]\) | \(h_0,h_1,h_2,h_4\) | 11 | 0.001207660 |

在 \(t=0\)，五行相同，故 \(g_1(0)=g_2(0)=g_4(0)=0\)。偶性给三者的一阶导数为零。对这三个投影，在 \((0,\delta]\) 两次积分严格正的二阶导数，得到 \(h_m(t)>0\) 及二阶零点的精确阶数。表中第三行覆盖余下的闭半区间。由偶性与周期性，\(g_m(1-t)=g_m(t)\)，因此这一证明覆盖每个实 \(0<t<1\)。归一化行列式为实，在开区间上无零点且 \(D(1/2)=1\)，故全程为正。

若 \(s\) 表示到任一端点的有号偏移，则 \(D(s)=D(1+s)=Cs^6+O(s^8)\)，其中
\[
 C=\frac{g_0(0)}{g_0(1/2)}
    \prod_{m\in\{1,2,4\}}\frac{g_m''(0)}{2g_m(1/2)}
    \in(1356.2280136121,1356.2280136123).
\]
等价地，\(D(t)/\sin^6(\pi t)\) 在整数处延拓为严格正的实解析周期函数，端点值为 \(C/\pi^6\)。在内点对称中心，
\[
 D(1/2+s)=1+Bs^2+O(s^4),\qquad
 B=\tfrac12\sum_{m\in\mathcal M}g_m''(1/2)/g_m(1/2)
 \in(-24.75723578451,-24.75723578450).
\]
\(B\) 的公式利用各因子在半周期的一阶导数精确为零。半周期是这个归一化行列式的严格局部极大点，并且取值同构。

## 4. 五张不变 theta 平移

令 \(T=(4,3,2,1)/5\)（原整基坐标）。\(\ker(I-R)=\langle T\rangle\) 是五阶群，因为 \((I-R)(5T)=5v_1\) 且 \(\det(I-R)=5\)。主极化同态是同构，故同类的循环不变 theta 除子恰为 \(\Theta+kT\)，\(k\bmod5\)。沿 \(tv_1\) 记
\[
 F_k(t)=S_{1,(1/2,1/2),(1/2,0)}
 \bigl((t-4k/5,-3k/5),(-k/5,-k/5)\bigr).
\]
因此 \(F_k(t)=0\) 恰等价于 \(tv_1\in\Theta+kT\)，也等价于五点全在这张除子上。特征为奇，故 \(F_{-k}(t)=-F_k(-t)\)。沿 \(tv_1\) 加一周的乘子为 \(e^{\pi i(1-k/5)}\)，于是
\[
 F_{-k}(t)=-e^{-\pi i(1-k/5)}F_k(1-t).
\]
特别地，\(F_0(1-t)=F_0(t)\)。这些恒等式允许只计算 \(k=0,1,2\)，其余两个除子用 \(k=-1,-2\) 代表。[五个固定平移及特征][first] · [theta 周期律][dlmf]

\(\Theta\) 是光滑属二曲线。所选极化的完整 Néron–Severi 格没有非零平方零类，故 \(X\) 单纯。每个有效不可约分量的 \(f\)-度至少二，而 \(f\cdot\Theta=2\)，所以 \(\Theta\) 约化且不可约。其算术属为二，若奇异则正规化属至多一，与单纯阿贝尔曲面上无这种曲线矛盾。\(R\) 在曲线上的作用为五阶，Riemann–Hurwitz 给 \(2=5(2g'-2)+4r\)，唯一可能为商属 \(g'=0\) 和固定点数 \(r=3\)。奇特征给 \(0\in\Theta\)。下表的 \(k=2\) 行在 \(t=0\) 排除 \(-2T\in\Theta\)，对称性也排除 \(2T\in\Theta\)。由三个固定点的精确计数，余下 \(\pm T\) 都在 \(\Theta\) 上。故 \(F_0,F_{\pm1}\) 在两个端点精确为零，这一步使用解析几何而非数值近零判定。[光滑性、Riemann–Hurwitz 及格的计算](ch39-native-half-step-kummer-serre-witness.md#2-唯一不变-theta-及五点的避让)

| \(k\) | 区间 | 所证实量 | 闭子区间数 | 共同严格下界 |
| ---: | --- | --- | ---: | ---: |
| 0 | \([0,\delta]\) | \(-\Re F'_0\) | 1 | 2.363041189 |
| 0 | \([\delta,1/2]\) | \(-\Re F_0\) | 2 | 0.022780565 |
| 1 | \([0,\delta]\) | \(-\Im F'_1\) | 1 | 1.751039807 |
| 1 | \([\delta,1-\delta]\) | \(-\Im F_1\) | 5 | 0.010607241 |
| 1 | \([1-\delta,1]\) | \(\Im F'_1\) | 1 | 1.436917138 |
| 2 | \([0,1]\) | \(-\Re F_2\) | 2 | 0.039498560 |

从端点零值沿表中相应导数积分，得 \(F_0,F_1\) 在开区间上处处非零，两个端点均为单零点。上述对称关系给 \(F_{-1}\) 同样结论，且 \(F_{\pm2}\) 在整个闭区间上无零点。以第 1 节的归一化，\(F'_0(0)\) 约为 \(-2.416650456015+0.78521733206950i\)，\(F'_1(0)\) 约为 \(-1.8287308783116i\)。另一端点的一阶系数为 \(F'_k(1)=e^{\pi i(1-k/5)}F'_k(0)\)。在 \(1/2\)，复算给 \(|F_0|>0.83,\ |F_1|>0.63,\ |F_2|>0.89\)，对称式给 \(|F_{-k}|=|F_k|\)。因此半周期附近也无 theta 例外，且 \(F'_0(1/2)=0\) 由对称性精确给出。[端点与半周期的区间输出](ch39-cyclic-serre-phase-exception-set.py)

## 5. 量词、Serre 扩张与零点编号

各 \(v_i-v_j\) 是本原整向量，故若 \(t(v_i-v_j)\) 落回整格，\(t\) 必是整数。于是对任意实 \(0<t<1\)，\(Z(t)\) 是五个不同的点。若任意平移 \(\Theta+u\) 含其中四点，由平方定理，\(\Theta+u\) 与 \(\Theta-u\) 的截面乘积给在这四点消失的非零 \(L^{\otimes2}\) 截面，和 \(D(t)\ne0\) 矛盾。故对每一个平移，至多含三个轨道点。第 4 节给出对五张指定不变除子更强的逐点避让。取值同构给一维的五点对偶关系且每个局部残量非零，因此 Serre 扩张 \(0\to L^{-1}\to E\to L I_Z\to0\) 局部自由，\(\det E\simeq\mathcal O_X\)，\(c_2=5-f^2=3\)。固定度量的面积界把潜在的非负斜率饱和秩一子层化为含 \(Z\) 的 theta 平移，已被排除。端点的 \(Z\) 退化为一个点，无法作为这一构造的五点输入。[平方定理](https://www.jmilne.org/math/CourseNotes/AV.pdf) · [Serre 与实斜率验证][first] · [一般五点扩张](ch39-metric-serre-three-charge-self-dual-bundle.md)

设 \(\gamma_n>0\) 是全部非平凡黎曼零点的正纵坐标，按高度排序并计重。取
\[
 a=\arccos(1-724/1734)-\arccos(1-244/1734),\qquad
 t_n=\{\gamma_n a/(2\pi)\}.
\]
Hlawka 单相位等分布对任意固定非零频率适用，或由公开实验的原双钟 Haar 等分布取第一坐标。这里 \(a>0\)，故 \((t_n)\) 在相位圆无条件 Haar 等分布。唯一例外为单点 \(0\bmod1\)，用长度任意小的闭弧夹逼可得失败编号的自然密度为零，允许此构造的编号自然密度为一。逐枚命题恰等价于 \(\gamma_n a\notin2\pi\mathbb Z\) 对每个 \(n\) 成立。等分布允许单点被密度零的子序列命中，尚无逐枚排除这种等式的证明。这里的重放只输入连续相位，首枚证书用于复用标记和验证解析函数非恒零。[原双钟的编号等分布](ch39-actual-zero-native-gauge-threshold-resonance-density.md#haar-面积就是实际编号密度) · [Ford–Zaharescu §1 的单相位结果](https://doi.org/10.1515/crll.2005.2005.579.145)

Uhlenbeck–Yau 和连续 Dirac 指标的推导与首枚见证相同，适用于每个允许相位给出的联络。循环主极化、首钟嵌入和味表示是构造输入。第 39 章 §33.9 原四问仍开放。特别是这份结果给出模型内的连续三重手征核，原第二问还要求同一主联络导出代数选择及相互作用格点手征测度。[首枚见证 §4][first] · [第 39 章 §33.9][book] · [《Omega 统一》第十五章][omega]

## 6. 重放

在本 replay 目录运行下列命令。

~~~sh
python3 -B ch39-cyclic-serre-phase-exception-set.py
~~~

脚本校验首枚见证文本、脚本和其固定输入的 SHA-256，并复用其标记周期程序。Python 3.12.13、python-flint 0.9.0、单线程和 192 位精度下退出 0，标准错误为空。含末尾换行的 2179 字节标准输出的 SHA-256 是 **4e7bcb913ff6ea3cbcade79f842bdba32cc1ccb435066da0ab494d3406f8b454**。另以首枚原证书的 256 位精度运行其原入口，退出 0，标准错误为空，1523 字节标准输出的 SHA-256 是 **98318a84588f390b8a8edfb595bf74c092cb3b990dc1b2006a030c25d7cfdea4**，与原证书记载一致。[本篇复算](ch39-cyclic-serre-phase-exception-set.py) · [首枚原证书][first-py]

[first]: https://github.com/the-omega-institute/trureturing-experiments/blob/5e5fe96ffd5292d280f1565bbd733ba82b82b54f/experiments/ch39-omega-research/replay/ch39-cyclic-serre-explicit-first-zero-theta.md
[first-py]: https://github.com/the-omega-institute/trureturing-experiments/blob/5e5fe96ffd5292d280f1565bbd733ba82b82b54f/experiments/ch39-omega-research/replay/ch39-cyclic-serre-explicit-first-zero-theta.py
[source]: https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md
[source-py]: https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py
[tree]: https://github.com/the-omega-institute/trureturing-experiments/tree/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research
[dlmf]: https://dlmf.nist.gov/21.3
[book]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q2-interacting-chiral-lattice
