# 首枚黎曼零点的五步循环轨道给出三荷 Serre 扩张

在标记四环面上取 \(G=I_4-\mathbf 1\mathbf 1^{\mathsf T}/5\)，让 \(R\) 循环置换原五步 \(v_1,\ldots,v_5\)，其中 \(v_i=E_i\)（\(1\le i\le4\)），\(v_5=-\sum_i E_i\)。反转物理取向，从整二形式 \(f=(0,1,-1,0,1,0)\) 的自对偶部分取复结构。取首枚实际正非平凡黎曼零点的原贝伦德弧首钟（以周计）为 \(t\)。五点 \(Z=\{t v_i\bmod\mathbb Z^4\}_{i=1}^5\) 满足唯一循环不变对称主极化 \(L\) 的任四点 \(|2L|\) 取值同构。五点逐一避开同一极化类中五张循环不变的 theta 除子，且任意平移的 theta 除子至多含其中三点。这给出实际 Kähler 类上的稳定秩二五点扩张，反向定向下 \(c_2=3\)。

标记、物理取向与度量沿用秩五扩展。先前的 Serre 见证使用另一整二形式和一般五点。这里固定循环不变的形式，直接检验由源钟给出的完整轨道。[固定秩五源文](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [同提交复算](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py) · [固定公开实验树](https://github.com/the-omega-institute/trureturing-experiments/tree/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research) · [一般五点的 Serre 论证](ch39-metric-serre-three-charge-self-dual-bundle.md)

## 1. 固定高度、五步和复结构

令 \(\gamma_1\) 为首枚零点的正纵坐标，\(\theta_d=\arccos(1-d/1734)\)。半径平方为 \(867\) 的原壳首个弧角差是 \(a=\theta_{724}-\theta_{244}\)。用

$$
t=\frac{\gamma_1 a}{2\pi}\pmod 1,\qquad 0\le t<1.
$$

复用原首零点证书的两个有理端点 \(j/2^{144}\) 与 \((j+1)/2^{144}\)，其中 \(j=315214903837090054196991144341761833617343424\)。Arb 在端点核对全临界带计数为 \(0,1\)，Hardy \(Z\) 一负一正，因此高度区间内是首枚简单零点，且它在临界线上。把整个区间送入上式，得到 \(0.92708282782569018223119<t<0.92708282782569018223120\)。轨道直接采用这个原钟读数，倍率为一，附加相位为零。每个 \(v_i-v_j\)（\(i\ne j\)）都是本原整向量，所以 \(0<t<1\) 使五点两两不同。[原弧角与两钟实现](ch39-arc-relative-determinant.py) · [编号护栏及首钟](ch39-first-zero-traceless-flat-completion.md#零点编号和有限整数搜索) · [全带计数接口](https://flintlib.org/doc/acb_dirichlet.html#c.acb_dirichlet_zeta_nzeros)

二形式分量按 \(12,13,14,23,24,34\) 排列。记 \(V=1/\sqrt5\) 为单胞体积，\(S=\sqrt5\,*_{\rm phys}\)。整数计算给 \(R^5=1\)、\(R^*G=G\)、\(R^*f=f\) 及

$$
h=(1,0,0,1,0,1),\qquad Sf=-2f-h,\qquad
|f|_G^2=5,\qquad
(f^2,f\cdot h,h^2)=(2,1,-2).
$$

交数用反向取向。写 \(f_+=(f-Sf/\sqrt5)/2\) 及 \(\omega=\sqrt2 f_+/|f_+|\)。反向自对偶、范数为 \(\sqrt2\) 的 \(\omega\) 给出正交复结构 \(J\)，约定 \(G(Ju,w)=\omega(u,w)\)。它是常系数张量，下降为 Kähler 环面 \(X\) 上的复结构。由于 \(R\) 保持物理取向、度量和 \(f\)，它保持 \(\omega\) 并与 \(J\) 交换。\(f\) 的反向自对偶成分平行于 \(\omega\)，所以 \(f\) 为 \((1,1)\) 型。其两个厄米特特征值的乘积由 \(f^2>0\) 得正，和由 \(f\cdot\omega=V\sqrt2|f_+|>0\) 得正。故 \(f\) 定义主极化，Riemann–Roch 与 Kodaira 消没给 \(h^0(L)=1\)、\(h^0(L^{\otimes2})=4\)。[Milne，《Abelian Varieties》，第一章 §2、§11](https://www.jmilne.org/math/CourseNotes/AV.pdf)

## 2. 周期矩阵与唯一对称特征

取 \(f\) 的辛基 \((a_1,a_2,b_1,b_2)=(E_1,E_2,E_3,E_3+E_4)\)，满足 \(f(a_i,b_j)=\delta_{ij}\)。设 \(J a\) 的上下两块系数矩阵为 \(U,W\)，即 \(J a_j=\sum_i(a_i U_{ij}+b_i W_{ij})\)。在复坐标中令 \(a\) 的周期矩阵为单位阵。于是

$$
 U+\Omega W=iI_2,\qquad
 \Omega=(-U+iI_2)W^{-1}=X_{\Omega}+iY_{\Omega}.
$$

程序从 \(J=-G^{-1}[\omega]\) 和辛基计算这两个块，其中 \([\omega]\) 是交替形式矩阵，向量采用列约定。Riemann 双线性关系保证 \(\Omega\) 对称，区间计算给出 \(Y_{\Omega,ii}-|Y_{\Omega,ij}|>1/2\)（\(j\ne i\)），故 \(Y_{\Omega}\succ I_2/2\)。

对每个 \(2\alpha,2\beta\in\{0,1\}^2\)，theta 特征 \([\alpha,\beta]\) 对应的对称线丛，其格半特征为 \((-1)^{q(p,q')}\)，其中 \(p,q'\in\mathbb Z^2\)，指数是

$$
 q(p,q')=p^{\mathsf T}q'+(2\alpha)^{\mathsf T}p+(2\beta)^{\mathsf T}q'\pmod 2.
$$

这也可由 theta 的周期因子得到。沿 \(p+\Omega q'\) 平移的常数符号取自 \(\exp(2\pi i(\alpha^{\mathsf T}p-\beta^{\mathsf T}q'))\)，半特征的交叉项是 \((-1)^{p^{\mathsf T}q'}\)。\(R\) 在辛基中的矩阵为

$$
\begin{pmatrix}
0&0&0&-1\\
1&0&0&-1\\
0&1&-1&-1\\
0&0&1&0
\end{pmatrix}.
$$

它保持 \(f\)，所以 \(q\circ R\) 与 \(q\) 的差是模二线性式。在四个基向量上比较即足够。枚举十六个特征只留下 \((2\alpha;2\beta)=(1,1;1,0)\)。这固定了对称线丛 \(L\) 及其唯一有效除子 \(\Theta\)。任一同 \(c_1=f\) 的线丛都可唯一写成 \(t_{-u}^*L\)，其中 \(t_{-u}\) 是平移。它循环不变当且仅当 \(Ru=u\) 在环面上成立。由 \(\det(I-R)=5\) 及 \((I-R)(4,3,2,1)^{\mathsf T}=5E_1\)，五张循环不变除子为 \(\Theta+kT\)，其中 \(T=(4,3,2,1)/5\)，\(0\le k<5\)。对称还要求 \(2kT=0\)，故其中只有 \(\Theta\) 对称。一般而言，同一极化类的对称主线丛相差二阶平坦扭转，所以它们的平方线丛与 \(|2L|\) 取值秩相同。[Birkenhake–Lange，《Complex Abelian Varieties》，第 2 版，第 2–3 章](https://doi.org/10.1007/978-3-662-06307-1) · [DLMF §21.3](https://dlmf.nist.gov/21.3)

## 3. 外向区间计算

线丛 \(L^{\otimes2}\) 的截面基取 \(\theta[\sigma/2,0](2z\mid2\Omega)\)，\(\sigma\in\{0,1\}^2\)。直接由周期公式可核对四个函数的平方线丛因子相同。它们关于整数实周期的 Fourier 指标分别处于四个互异模二类，故线性无关。维数为四使其成基。取值在每点可使用任一周期提升，变化只为整行乘同一个非零因子。对主 theta 除子则用第 2 节的特征。[DLMF §21.2–21.3](https://dlmf.nist.gov/21.2)

把待测点写成 \(z=p+\Omega q'\)，其中标记坐标 \((u_1,u_2,u_3,u_4)\) 给 \(p=(u_1,u_2)\)、\(q'=(u_3-u_4,u_4)\)。各坐标取中心化提升于 \((-1/2,1/2)\)。在 \(\theta[\alpha,\beta](\ell z\mid\ell\Omega)\) 上乘实正因子 \(\exp(-\pi\ell (q')^{\mathsf T}Y_{\Omega}q')\)。它在 \(\ell=2\) 时对同一行的四个截面相同。令 \(w=n+\alpha\)。归一化后，格点 \(n\in\mathbb Z^2\) 的指数为

$$
-\pi\ell (w+q')^{\mathsf T}Y_{\Omega}(w+q')
+i\pi\bigl(\ell w^{\mathsf T}X_{\Omega}w+
2w^{\mathsf T}(\ell(p+X_{\Omega}q')+\beta)\bigr).
$$

保留 \(\max_i|n_i|\le N=8\)。因 \(|\alpha_i+q'_i|\le1\) 且 \(Y_{\Omega}\succ I_2/2\)，令 \(b=\pi\ell/2\)，每项的绝对值由两个一维因子 \(\exp[-b\max(|n_i|-1,0)^2]\) 的乘积控制。一维总和至多 \(3+2e^{-b}/(1-e^{-b})\)。当 \(|n_i|\ge N+1\)，第一个指数至多 \(-bN^2\)，后续相邻项的比至多 \(e^{-b(2N+1)}\)。对方窗两条坐标取并集，得到整个遗漏复级数的绝对值上界

$$
2\left(3+\frac{2e^{-b}}{1-e^{-b}}\right)
\frac{2e^{-bN^2}}{1-e^{-b(2N+1)}}.
$$

在 \(\ell=1,2\) 时该上界分别小于 \(3.09\times10^{-43}\)、\(5.92\times10^{-87}\)。程序以 Arb 计算正项上界，把它的上端点加作复球实、虚部分的误差半径，再对所得复球作行列式或取模。每项舍入、周期矩阵及首零点高度的不确定性均进入区间。五个四点子矩阵分别检查，归一化行列式模长均严格在 \((0.0002443392373747,0.0002443392373749)\)。

每行区间同时包住相应除子对五个轨道点的取值模长。每项计算用 \(t v_i-kT\) 在同一对称特征下取值。

| \(k\) | 五个归一化 theta 模长均落入的开区间 |
| --- | --- |
| 0 | \((0.18398536849,0.18398536851)\) |
| 1 | \((0.13281331104,0.13281331107)\) |
| 2 | \((1.12592216239,1.12592216243)\) |
| 3 | \((1.12592216239,1.12592216243)\) |
| 4 | \((0.13281331104,0.13281331107)\) |

平移参数任意时，设 \(\Theta+u\) 含四个轨道点。由平方定理，\(\mathcal O(\Theta+u)\otimes\mathcal O(\Theta-u)\simeq L^{\otimes2}\)。两张除子的非零截面相乘，得到在那四点消失的非零截面，与四点同构矛盾。因此没有平移的 theta 除子含四个或五个轨道点。逐点避让的量词是上表五张循环不变的除子。对全体平移，量词是每一张至多含三点。[Milne，第一章 §5 的平方定理](https://www.jmilne.org/math/CourseNotes/AV.pdf)

## 4. 实斜率与扩张

任一有理 \((1,1)\) 类 \(d\) 的常系数代表满足 \(d-Sd/\sqrt5=\lambda(f-Sf/\sqrt5)\)。对一项非零坐标取比，得 \(\lambda\in\mathbb Q(\sqrt5)\)。比较有理部可知 \(d\) 属于 \(\mathbb Q f+\mathbb Q Sf\)。反向自对偶投影说明这一有理平面全为 \((1,1)\) 型。由 \(Sf=-2f-h\) 以及 \(12,13\) 位置上的单位子式，整 Néron–Severi 格为 \(\mathbb Z f\oplus\mathbb Z h\)。

设非零有效除子 \(D\) 的面积满足 \(0<D\cdot\omega\le f\cdot\omega\)。把 \(D\) 平移至与自身无共同分量，得 \(D^2\ge0\)。Hodge 指标不等式给 \(D^2\le(f\cdot\omega)^2/\omega^2=1+\sqrt5/2<4\)。若 \(c_1(D)=m f+n h\)，则 \(D^2/2=m^2+mn-n^2\)。其零根斜率无理，故非零整数类没有平方零，剩余 \(D^2=2\)。令 \(\kappa=\sqrt5-2\in(0,1/2)\)。由 \(h=-Sf-2f\) 得 \(r=(D\cdot\omega)/(f\cdot\omega)=m+\kappa n\in(0,1]\)。代入平方二条件，

$$
1=r^2+(1-2\kappa) r n-(1+\kappa-\kappa^2)n^2.
$$

当 \(n\ne0\) 时，右边至多 \(1+(1-2\kappa)|n|-(1+\kappa-\kappa^2)n^2<1\)，因为 \(1+\kappa-\kappa^2>1-2\kappa>0\)。故 \(n=0,m=1\)，面积界内只需排除 \(f\) 类。一切该类有效除子均为 \(\Theta\) 的平移，且第 3 节已经排除它们包含 \(Z\)。

任四点取值同构，故五点对 \(L^{\otimes2}=K_X\otimes L^{\otimes2}\) 满足 Cayley–Bacharach。五点取值的对偶核为一维，任一非零核向量的五个坐标都非零。它给出局部自由扩张

$$
0\longrightarrow L^{-1}\longrightarrow E\longrightarrow L I_Z\longrightarrow0.
$$

行列式全纯平凡，\(c_2(E)=5-f^2=3\)（反向定向）。如有非负斜率秩一饱和子层 \(M\)，它是线丛。它不能映入负斜率的 \(L^{-1}\)，因而合成 \(M\to LI_Z\) 给出包含 \(Z\) 的非零除子，面积 \((f-c_1(M))\cdot\omega\le f\cdot\omega\)。前一段排除了这种除子，故 \(E\) 对实际度量的 Kähler 类斜率稳定。\(R\) 保持 \(Z,L\)，拉回只会把一维扩张空间的非零类乘以非零常数，故 \(R^*E\simeq E\)。[Serre 扩张的局部自由与斜率细节](ch39-metric-serre-three-charge-self-dual-bundle.md#3-构造扩张并检查实斜率) · [Huybrechts–Lehn，第 2 版，Thm. 5.1.1](https://doi.org/10.1017/CBO9780511711985)

Uhlenbeck–Yau 给出不可约的 \(SU(2)\) Hermitian–Einstein 联络。其反向定向曲率是反自对偶，换回物理取向后为自对偶，\(\int_{\rm phys}\operatorname{ch}_2(E)=+3\)。固定联络后，每种自旋结构及每条平坦酉线扭转的连续 Dirac 算子都有 \((3,0)\) 手征核。物理负手征的 Weitzenböck 曲率项消失，平行截面被不可约性排除，指标给出正手征三重；紧致的平坦角色环面给正谱共同下界的存在性。这一见证的输入是给定的标记度量、循环不变的 \(f\) 和首钟轨道，谱隙未定量，也没有把轨道取值推广至其他零点、其他复结构或任意五阶扭点。第 39 章 §33.9 原四问仍开放，尤其第二问仍需从同一主联络推出代数选择和相互作用手征格点测度。[Uhlenbeck–Yau 主定理](https://doi.org/10.1002/cpa.3160390714) · [连续手征与谱隙论证](ch39-metric-serre-three-charge-self-dual-bundle.md#4-原定向下的联络手征与作用) · [第 39 章 §33.9](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [《Omega 统一》第十五章 §15.3](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q1-action-and-ew)

## 5. 复算

在 replay 目录运行下列命令。程序以 SHA-256 固定读取的公开输入，使用单线程 256 位 Arb。Python 3.12.13 与 python-flint 0.9.0 上，两次均退出 0，标准错误为空。含末尾换行的 1523 字节标准输出 SHA-256 为 `98318a84588f390b8a8edfb595bf74c092cb3b990dc1b2006a030c25d7cfdea4`。[复算程序](ch39-cyclic-serre-explicit-first-zero-theta.py)

~~~sh
python3 -B ch39-cyclic-serre-explicit-first-zero-theta.py
~~~
