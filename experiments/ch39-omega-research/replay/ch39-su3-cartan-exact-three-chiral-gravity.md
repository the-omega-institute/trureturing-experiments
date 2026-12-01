# 同一四环面上的 \(SU(3)_F\) Cartan 联络与三个正手征零模

在带标准取向的 \(T^4=\mathbb R^4/\mathbb Z^4\) 上，以下一个 \(SU(3)_F\) 联络与一个平坦度量共同满足 \(\Lambda=0\) 的经典无源欧氏 Einstein–Yang–Mills 方程。对平凡标准模型背景，七种逐色或无色权线各张量味基本表示 \(\mathbf3\) 或反基本表示 \(\overline{\mathbf3}\)，结果都是 \((\dim_{\mathbb C}\ker D^+,\dim_{\mathbb C}\ker D^-)=(3,0)\)。这对全部 16 种自旋结构和任何保持行列式联络的 Cartan 平坦和乐成立。以下为书面证明与有理数复算。

## 1. 整通量、取向与 Hodge 星

令 \(e_{ij}=dx_i\wedge dx_j\)，以 \(dx_1\wedge dx_2\wedge dx_3\wedge dx_4\) 为正向。取
\[
z_1=e_{12}+e_{34},\qquad z_2=-e_{34}+e_{13}-e_{24},\qquad
z_3=-e_{12}-e_{13}+e_{24}.
\]
按 \(z_1,z_2,z_3\) 排列，\(\int_{T^4}z_i\wedge z_j\) 的对角为 \(2\)，非对角为 \(-1\)，且 \(\sum_i z_i=0\)。符号来自 \(e_{12}e_{34}=e_{14}e_{23}=+e_{1234}\)、\(e_{13}e_{24}=-e_{1234}\)，这里并列表示楔积。

令 \(y=(x_1,x_4,x_2,x_3)\)。这个排列有两个逆序，故保持取向。写 \(z=\sum_{a,b=1}^2 M_{ab}\,dy_a\wedge dy_{2+b}\)，则三个矩阵依次为
\[
M_1=\begin{pmatrix}1&0\\0&-1\end{pmatrix},\quad
M_2=\begin{pmatrix}0&1\\1&1\end{pmatrix},\quad
M_3=\begin{pmatrix}-1&-1\\-1&0\end{pmatrix}.
\]
在此坐标取
\[
G=\operatorname{diag}(A,B),\qquad A=\begin{pmatrix}2&1\\1&2\end{pmatrix},
\qquad B=A/3 .
\]
顺序主子式为 \(2,3,2,1\)，故 \(G\) 正定，\(\sqrt{\det G}=1\)，总体积为一。按 \(y\) 的六个升序二形式 \((12,13,14,23,24,34)\) 排列，\(\star\) 的列为基二形式的像，矩阵是
\[
[\star_G]=\frac13
\begin{pmatrix}
0&0&0&0&0&9\\
0&-1&2&2&-4&0\\
0&-2&1&4&-2&0\\
0&-2&4&1&-2&0\\
0&-4&2&2&-1&0\\
1&0&0&0&0&0
\end{pmatrix}.
\]
它由 \((\star z)_{ab}=\sqrt{\det G}\sum_{i<j}\varepsilon_{ijab}(G^{-1}ZG^{-1})_{ij}\) 得到，其中 \(Z_{ij}=z(\partial_{y_i},\partial_{y_j})\)。代入三个六元组 \((0,1,0,0,-1,0),(0,0,1,1,1,0),(0,-1,-1,-1,0,0)\) 给出 \(\star_G z_i=z_i\)。

也可用独立的块矩阵判据。每个 \(M_i\) 的行列式为 \(-1\)，且 \(M_iB^{-1}M_i^{\mathsf T}=A\)，其中 \(B^{-1}=\left(\begin{smallmatrix}2&-1\\-1&2\end{smallmatrix}\right)\)。所以 \(A^{-1/2}M_iB^{-1/2}\) 是行列式 \(-1\) 的正交阵，其对应二形式在正向正交标架中的范数平方是 \(2\)。混合二形式的楔平方为 \(-2\det(M_i)d^4y=2\,dV_G\)，故反自对偶部分为零。

## 2. 全局联络与场方程

写 \(z_\ell=\sum_{i<j}c^{(\ell)}_{ij} e_{ij}\)。在覆盖空间的单位框中取酉联络 \(\nabla_\ell=d+a_\ell\)，其中
\[
a_\ell(x)=-2\pi i\sum_{i<j}c^{(\ell)}_{ij}x_i\,dx_j,\qquad
f_\ell(x+n)=\exp\!\left(2\pi i\sum_{i<j}c^{(\ell)}_{ij}n_i x_j\right)f_\ell(x).
\]
依次平移 \(m,n\) 与直接平移 \(m+n\) 的指数相差 \(2\pi i\) 乘一个整数。平移乘子的对数微分等于 \(a_\ell(x)-a_\ell(x+n)\)，故协变微分下降到光滑线丛 \(L_\ell\)。曲率是 \(F_\ell=-2\pi i z_\ell\)，约定 \(c_1(L_\ell)=[iF_\ell/(2\pi)]=[z_\ell]\)。三个乘子的积为 \(1\)，三个 \(a_\ell\) 的和为零。因此 \(E=L_1\oplus L_2\oplus L_3\) 的行列式带指定平行平凡化，直和联络是全局 \(SU(3)_F\) 联络。二形式曲率在环面上是常系数；上述线性势给出其在万有覆盖上的表达。[七权证书的平移乘子构造](https://github.com/the-omega-institute/trureturing-experiments/blob/6389f53789bf6c134d7a56dc4dbccfd5ea3fc121/experiments/ch39-omega-research/replay/ch39-parallel-em-flavor-seven-weight-image.md)

用 \(\mathcal A=\operatorname{diag}(a_\ell)\) 和 \(F_{\mathcal A}=\operatorname{diag}(F_\ell)\) 表示这一个联络及其曲率。因为各对角项彼此交换且 \(z_\ell\) 闭合，\(d_\mathcal A F_\mathcal A=dF_\mathcal A=0\)。自对偶性给 \(d_\mathcal A\star_G F_\mathcal A=0\)。在 \(-\operatorname{tr}_{\mathbb C^3}\) 内积下，Yang–Mills 应力是三条线应力之和。去掉公共因子 \((2\pi)^2\)，第 \(\ell\) 条线的应力是
\[
T_{\mu\nu}^{(\ell)}=z_{\ell,\mu\rho}G^{\rho\sigma}z_{\ell,\nu\sigma}
-\tfrac14G_{\mu\nu}z_{\ell,\rho\sigma}z_\ell^{\rho\sigma}.
\]
第一项为 \(G\)。其两个对角块分别为 \(M_\ell B^{-1}M_\ell^{\mathsf T}\) 与 \(M_\ell^{\mathsf T}A^{-1}M_\ell\)，后者由前者及 \(M_\ell\) 可逆而等于 \(B\)。缩并给 \(z_{\ell,\rho\sigma}z_\ell^{\rho\sigma}=4\)，故各线应力逐点为零。平坦度量有 \(\operatorname{Ric}=R=0\)，平凡 SM 背景的场强也为零，于是 \(\operatorname{Ric}-\tfrac12 R G+\Lambda G=\kappa T\) 在 \(\Lambda=0\) 对任意 \(\kappa>0\) 成立。作为对照，在原坐标等边度量下总应力去掉 \((2\pi)^2\) 后的 \(14,41,23,32\) 项皆为 \(2\)，其余为零。

## 3. 两个手征核及七权

取 \(D^+\colon S^+\otimes L\to S^-\otimes L\)，\(D^-=(D^+)^*\)。在正向正交余标架中 \(c(e^a)^2=-1\)，手征元为 \(\Gamma=-c(e^1)c(e^2)c(e^3)c(e^4)\)，而 \(c(\star\alpha)=c(\alpha)\Gamma\) 对二形式成立。逐个互补坐标对即给出此式的符号。所以自对偶曲率的 Clifford 作用在 \(S^-\) 上为零。负手征的扭曲 Lichnerowicz–Weitzenböck 公式于是约化为
\[
D^+D^-\big|_{S^-\otimes L_\ell}=\nabla^*\nabla ,
\]
其中 \(R_G/4=0\)。紧致无边界给出 \(\|D^-\psi\|^2=\|\nabla\psi\|^2\)，故负手征零模必平行。扭曲旋量曲率是 \(F_\ell\operatorname{Id}\)，因为平坦度量的自旋曲率为零。对每条线可取一对坐标方向使 \(F_\ell\) 的值为非零标量，平行截面必须被该标量消去，因而恒为零。这个局部曲率论证覆盖所有自旋结构，并允许每条线张量任意平坦酉线。只要三条附加平坦和乐之积为 \(1\)，修改后的直和联络仍保持行列式平凡化。平坦的 SM 权线也可并入这一核计算。

环面切丛平凡，\(\widehat A(TT^4)=1\)。扭曲 Dirac 指标为
\[
\operatorname{ind}_{\mathbb C}D^+_{L_\ell}
=\tfrac12\int_{T^4}z_\ell^2=1 .
\]
故每线确切核维数为 \((1,0)\)。对偶线将曲率变为 \(-F_\ell\)，仍非零、自对偶，且杯平方不变。对 \(E\) 和 \(E^\vee\) 都能在直和上逐线相加得到 \((3,0)\)。两者均有 \(\langle c_2,[T^4]\rangle=-3\) 和 \(\langle\operatorname{ch}_2,[T^4]\rangle=3\)。翻转底空间取向会交换手征标签。 [Atiyah–Singer 指标公式](https://doi.org/10.2307/1970715)

沿用七权 \(Q_+,Q_-,L_+,L_-,u^c,d^c,e^c\)，其中有色权逐色计。平凡 SM 联络使每条规范权线的曲率和和乐均平凡，所有权的味扭曲均可取 \(\mathbf3\) 或 \(\overline{\mathbf3}\)。例如两个双重态取 \(\mathbf3\)，三个单态取 \(\overline{\mathbf3}\)。完整五表示 \(Q,L,u^c,d^c,e^c\) 的正手征维数依次为 \((18,6,9,9,3)\)，负手征维数都为零。[固定七权及颜色重数](https://github.com/the-omega-institute/trureturing-experiments/blob/6389f53789bf6c134d7a56dc4dbccfd5ea3fc121/experiments/ch39-omega-research/replay/ch39-parallel-em-flavor-seven-weight-image.md)

旧零 Gram 条件只控制总指标。设一条 SM 权线的陈类为 \(\eta\)，味符号为 \(\epsilon=\pm1\)。该权的三个分量指标是
\[
I_i=1+\epsilon\int_{T^4}z_i\eta+\tfrac12\int_{T^4}\eta^2,\qquad
\sum_i I_i=3+\tfrac32\int_{T^4}\eta^2 .
\]
旧模型取 \(\lambda,r\) 的三个 Gram 条目为零，各权 \(\eta\) 是 \(\lambda,r\) 的整线性组合，因此总指标仍为 \(3\)。例如用旧证书中的 \(\lambda=2e_{13},\,r=e_{14}\)，有 \(u^c\) 的 \(\eta=-2\lambda\)，三个指标为 \((1,-3,5)\) 或 \((1,5,-3)\)。两种味符号都迫使负手征核至少为 \(3\)，正手征核至少为 \(6\)。这个背景用作指标对照，场方程的上述解取平凡 SM 场。[固定非零零 Gram 例子](https://github.com/the-omega-institute/trureturing-experiments/blob/6389f53789bf6c134d7a56dc4dbccfd5ea3fc121/experiments/ch39-omega-research/replay/ch39-nonabelian-flavor-three-index-symmetry-anomalies.md)

## 4. 最小秩、度量自由度与中心

秩一且行列式联络平凡时指数为零。基本表示下可约到 Cartan 的 \(SU(2)\) 丛为 \(L\oplus L^\vee\)，总指标为 \(\int c_1(L)^2\)，而四环面上任意整二类的平方均为偶数。具体地，若 \(c=\sum_{i<j}c_{ij}e_{ij}\)，则 \(\int c^2=2(c_{12}c_{34}-c_{13}c_{24}+c_{14}c_{23})\)。所以在行列式一、全局分裂为线且各线承载非零常通量的范围内，最小复秩为三。对自对偶的最小秩解，各非零整通量贡献至少一个正指标，故总指标为三时每条线的平方必须是 \(2\)。迹零随即迫使三条互配对为 \(-1\)。[秩二非 Cartan 净三指标的固定对照](https://github.com/the-omega-institute/trureturing-experiments/blob/6389f53789bf6c134d7a56dc4dbccfd5ea3fc121/experiments/ch39-omega-research/replay/ch39-nonabelian-flavor-three-index-symmetry-anomalies.md)

固定通量与坐标标记后，共同自对偶的带标记平坦度量仍有三个形状参数和一个整体尺度。设 \(P=\operatorname{span}_{\mathbb R}(z_1,z_2)\)，其楔积型正定。四维的正定取向共形度量由其 Hodge 正三平面 \(H^+\subset\Lambda^2\mathbb R^{4*}\) 唯一确定。固定 \(P\subset H^+\)，再选 \(P^\perp\) 中的一条正线即确定 \(H^+\)。\(P^\perp\) 的签名为 \((1,3)\)，正线空间有实维三。在单位体积时只有这三维参数。这里保持通量和整坐标标记，未对整格自同构取商。

\(12,13\) 两个坐标方向的曲率系数分别是 \((1,0,-1),(0,1,-1)\)，在 \(\mathfrak{su}(3)\) 中生成对角 Cartan。局部小闭路的和乐生成整个对角极大环面 \(T^2\)，全局平移乘子也落在该环面。联络的平行规范自同构由和乐的中心化子给出，故也是 \(T^2\)。固定曲率时两条独立的 \(U(1)\) 平坦字符给出 \((\mathbb R/\mathbb Z)^8\) 的带标签和乐自由度，第三条由行列式约束确定。中心 \(\mathbb Z_3\subset T^2\) 的生成元 \(\omega I_3\) 在基本味零模上按 \(\omega=e^{2\pi i/3}\) 作用，在反基本味零模上按 \(\omega^{-1}\) 作用。这里计数的是固定联络的经典探针谱。

## 5. 固定公开对照与复算

在公开实验提交 `6389f53789bf6c134d7a56dc4dbccfd5ea3fc121` 中，从研究索引定位七权分解、秩二味丛、平坦 Maxwell 解和三盖的精确核。再在固定 replay 记录中检索 Cartan、共同自对偶通量和 Einstein–Yang–Mills 的写法，未找到兼具本例的行列式一三线通量、同一度量零应力以及七权精确两手征核的记录。已有标量味线在平坦 \(T^4\) 上给出自对偶净指标三。三盖已有两个核的精确计数，同场引力解使用该曲面的负 \(\Lambda\) Einstein–Maxwell 分支。这里新增一个最小秩的行列式一 Cartan 解，以同一度量和同一联络给出零应力及精确核，并对旧零 Gram 例子给出镜像下界。[固定研究索引](https://github.com/the-omega-institute/trureturing-experiments/blob/6389f53789bf6c134d7a56dc4dbccfd5ea3fc121/experiments/ch39-omega-research/README.md) · [平坦 Maxwell 解](https://github.com/the-omega-institute/trureturing-experiments/blob/6389f53789bf6c134d7a56dc4dbccfd5ea3fc121/experiments/ch39-omega-research/replay/ch39-three-family-torus-einstein-maxwell-source.md) · [三盖的精确核](https://github.com/the-omega-institute/trureturing-experiments/blob/6389f53789bf6c134d7a56dc4dbccfd5ea3fc121/experiments/ch39-omega-research/replay/ch39-shell-three-unpaired-zero-modes.md) · [负宇宙常数的三盖解](https://github.com/the-omega-institute/trureturing-experiments/blob/6389f53789bf6c134d7a56dc4dbccfd5ea3fc121/experiments/ch39-omega-research/replay/ch39-three-mode-kaehler-gravity-obstruction.md)

通量、度量和味表示作为模型输入。原主联络的算术来源、动力学选态和四维洛伦兹引力仍待推导，原四问保持开放。 [原著 §33.9 四问](https://github.com/the-omega-institute/trureturing-books/blob/01da22c293acfa3501a8a8265c5588a20232948d/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [《Omega 统一》第七章](https://github.com/the-omega-institute/trureturing-books/blob/01da22c293acfa3501a8a8265c5588a20232948d/books/omega-unification/zh/ch07-chiral-three-generations.md) · [第十五章的开放问题](https://github.com/the-omega-institute/trureturing-books/blob/01da22c293acfa3501a8a8265c5588a20232948d/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md)

在 replay 目录运行 [复算源码](ch39-su3-cartan-exact-three-chiral-gravity.py)。

~~~sh
python3 -B ch39-su3-cartan-exact-three-chiral-gravity.py
~~~

程序使用标准库整数与有理数，核对平移乘子和势的系数、通量 Gram 矩阵、逆度量、Hodge 星及其取向符号、Clifford 互补符号、两个通量符号的应力、线指标及旧零 Gram 逐线反例。Yang–Mills 方程由常曲率与自对偶性推出。输出中的核维数应用第 3 节的解析消失证明和指标定理。Python 3.12.13 两次重放均退出 \(0\)，标准错误为空，标准输出逐字节相同。标准输出摘要含终止换行。

| 复算对象 | SHA-256 |
| --- | --- |
| Python 源码 | ec6d99d38f6d4bc5acfe49ce62355195111f3df109eac5afcfbe08a3681668fa |
| 标准输出 | 46d3c925b7f516e74f95013157dd526a09be22ffebd6de92df9048fbd5295069 |
