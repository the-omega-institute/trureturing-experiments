# 相邻步 Serre 味联络决定首钟相位

固定标记底环面、五角星主极化与相邻步 Serre 族。在其光滑稳定实相位上，覆盖底环面恒等的 \(SU(2)\) 规范同构满足
\[
 [A_u]=[A_{u'}]\quad\Longleftrightarrow\quad u=u'\pmod1.
\]
因此沿原正高度双钟固定这样的味规范类时，至多一个高度能给有限阶 Wilson 角。半周与精确零角无法在同类出现。在固定尺度的一圈精确交点上，同类的连续高度仍可逼近零角，并得到更低的费米子势。下文给出书面证明及全实相位的外向区间复算，结论独立于 RH。[相邻步族的构造与稳定域][adjacent] · [复算程序][replay]

## 1. 原点归一的提升与相邻步投影

令 \(X=\mathbb R^4/\mathbb Z^4\)，\(v_0,\ldots,v_3=e_1,\ldots,e_4\)、\(v_4=-\sum_{a=1}^4e_a\)，\(Rv_j=v_{j+1}\)，下标按五循环。用 \(G_0=I-\mathbf1\mathbf1^{\mathsf T}/5\) 和交替形式 \(f=(0,1,-1,0,1,0)\) 决定源文的复结构与主极化。设 \(w_j=v_j+v_{j+1}\)，\(Z(u)=\{u w_j\bmod\mathbb Z^4\}\)。每对差 \(w_j-w_k\) 都是本原整向量，所以 \(u\notin\mathbb Z\) 时五点互异，成为自由的 \(C_5=\langle R\rangle\) 轨道。取对称不变主线丛 \(L_0\)，其 \(R\) 提升在原点的纤维上为 \(1\)。写 \(\zeta=e^{2\pi i/5}\)，\(\chi(R)=\zeta\)，\(L=L_0\otimes\chi\)。此处 \(\chi\) 改变线性化。源文在每个非整数实相位构造不变非零 Serre 扩张类。取其稳定纤维 \(E_u\) 以及固定行列式的 Hermitian–Yang–Mills 联络 \(A_u\)。[相邻步 Serre 扩张 §1][adjacent]

辛基 \((e_1,e_2,e_3,e_3+e_4)\) 给坐标 \(z=p+\Omega q'\)，\(Y=\Im\Omega\)。对 \(L_0^2\) 采用下式中的公开单位框。
\[
 S(z)=S_{2,0,0}(p,q')=e^{2\pi i(q')^{\mathsf T}z}\theta[0,0](2z\mid 2\Omega).
\]
在全纯框中，同一截面是 \(F(z)=e^{\pi z^{\mathsf T}Y^{-1}z}\theta[0,0](2z\mid2\Omega)\)。二者满足 \(S(z)=e^{-\pi H(z,z)}F(z)\)，其中 \(H(z,w)=\bar z^{\mathsf T}Y^{-1}w\) 且 \(\Im H=f\)。由 theta 周期公式，\(F(z+\lambda)=e^{2\pi H(\lambda,z)+\pi H(\lambda,\lambda)}F(z)\)。在单位框中便有 \(S(z+\lambda)=e^{2\pi i f(\lambda,z)}S(z)\)。平方消去主线丛半角色的符号。\(R\) 保持 \(H\)，所以在这两个覆盖框中都可用 \((z,b)\mapsto(Rz,b)\) 作用。它是五阶提升且在原点为 \(1\)，因而等于 \(L_0\) 原点归一提升的平方。任何两个全纯线丛提升之商是紧环面上的非零全纯函数，原点值相同即使其恒等。在非原点固定点折回格代表时仍须乘相应的格相位。下式始终用 \(R^j(uw_0)=uw_j\) 的未折回提升。[单位框周期律 §2][circle] · [原点提升及固定点纤维 §2][characters]

设 \(B\) 为上述 \(R\) 提升作用于 \(H^0(L_0^2)\) 的算子，按 \((BS)(z)=S(R^{-1}z)\) 取底映射逆向拉回。在 \(L^2\) 上，算子是 \(\zeta^2 B\)。因此
\[
 5(P_0 S)(uw_0)
   =\sum_{k=0}^4 \zeta^{2k}S(R^{-k}uw_0)
   =\sum_{j=0}^4 \zeta^{-2j} S(uw_j)
   =g(u),
 \qquad
 P_0=\tfrac15\sum_{k=0}^4(\zeta^2 B)^k .
\]
这里 \(S\) 也视作 \(L^2\) 的底层截面。系数里的负号来自 \(j=-k\bmod5\)。投影选取 \(B\) 的权 \(3\) 空间，乘 \(\chi^2\) 后成为不变直线。复算独立从全纯 Lefschetz 四个非恒等迹重查 \(H^0(L_0^2)\) 的权 \(0,1,3,4\) 与 \(K_X\) 的权 \(1\)。[权重及截面作用 §2][characters] · [复算程序][replay]

## 2. 覆盖全实相位的非消失界

每条 \(S(uw_j)\) 都是偶函数。格移 \(uw_j\mapsto uw_j+w_j\) 的乘子为 \(1\)，因为 \(f(w_j,uw_j)=0\)。故 \(g\) 偶且一周期。从 \(\sum_j\zeta^{-2j}=0\) 得 \(g(0)=0\)，偶性给 \(g'(0)=0\)。只需检验 \(0<u\le 1/2\)。单步族 \(\{uv_j\}\) 的四点行列式证书提供单位框与级数工具。下列区间重新使用相邻步 \(w_j\) 的五条直线，只测试上述一个投影。[原单步区间证书 §§1–3][circle] · [复算程序][replay]

五条辛坐标方向 \((p_j,q_j)\) 依次是 \(((1,1),(0,0))\)、\(((0,1),(1,0))\)、\(((0,0),(0,1))\)、\(((-1,-1),(-1,0))\)、\(((0,-1),(0,-1))\)。每条的级数项为
\[
 e^{\phi_{n,j}(u)},\qquad
 \phi_{n,j}(u)=2\pi i\big[(n+u q_j)^{\mathsf T}\Omega(n+u q_j)
               +(2n+u q_j)^{\mathsf T}u p_j\big].
\]
截断到 \(\max|n_i|\le8\)。以公开的标记计算验证 \(Y\succ I/2\)、\(\max_{a,b}|\Omega_{ab}|<2\)。因为 \(\|q_j\|_1\le1,\ \|p_j\|_1\le2,\ |q_j^{\mathsf T}p_j|\le1\)，对 \(m=\max|n_i|\ge9\) 及 \(0\le u\le1/2\) 有
\[
 |e^{\phi_{n,j}}|\le e^{-\pi(m-1/2)^2},\qquad
 |\phi_{n,j}'|\le24\pi(m+1/2),\qquad
 |\phi_{n,j}''|\le12\pi.
\]
因此该项及其前两阶导数的模均小于 \( (200(m+1))^2 e^{-3(m-1)^2/2}\)。第 \(m\) 壳有 \(8m\) 项，壳上界相邻比从 \(m=9\) 起小于 \(1/2\)。复用同一几何级数尾证书，把小于 \(2\times10^{-33}\) 的每条尾界加入实、虚球的半径，然后在复球中合成投影。高斯界也给实半区间上逐项二次微分所需的一致收敛。[尾界与有理覆盖程序][circle-code]

单线程 192 位 Arb 使用有理闭区间。在第一段直接包络二阶导数。在第二段用区间中点值与闭区间的一阶导数作均值包络。每个被分割的区间均由两闭子区间覆盖。

| 范围 | 下界对象 | 通过的区间数 | 严格下界 |
| --- | --- | ---: | ---: |
| \([0,1/32]\) | \(\Re g''-20\) | 2 | \(0.582328053\) |
| \([1/32,1/2]\) | \(\Re g-(39/10)u^2\) | 14 | \(0.003167055\) |

首段用 \(g(0)=g'(0)=0\) 两次积分，给出 \(\Re g(u)>10u^2\)。次段直接给出所需的界。于是
\[
 \Re g(u)>\tfrac{39}{10}\operatorname{dist}(u,\mathbb Z)^2
 \qquad (u\in\mathbb R\setminus\mathbb Z).
\]
固定单位框下可单独核对 \(\Re g(1/2)\in(0.986962378,0.986962380)\)。这里 \(u=1/2\) 是首钟的半周，轨道在 \(\Theta_0\) 上，处于半稳定端点。该点纳入 theta 认证，味规范类结论使用光滑稳定相位。[半稳定端点 §2][adjacent] · [复算程序][replay]

## 3. 从规范类恢复轨道

张量 \(L\) 后，等变 Serre 序列为
\[
 0\longrightarrow\mathcal O_X
  \xrightarrow{s_u}E_u\otimes L
  \longrightarrow L^2 I_{Z(u)}
  \longrightarrow0 .
\]
左端带平凡提升。不变平方截面由第 1 节的投影生成，第 2 节保证它在 \(uw_0\) 非零。通过等变性，它在整条轨道都非零。所以 \(H^0(L^2 I_{Z(u)})^{C_5}=0\)。整体截面取不变部得 \(H^0(E_u\otimes L)^{C_5}=\mathbb C s_u\)。这个结论需要的是不变直线的非消失，允许其他权的截面消失。\(s_u\) 的零概形正是 \(Z(u)\)。局部把秩二截面写作 \((a,b)\)，其余核的一阶 Fitting 理想由 \(a,b\) 生成。局部环是正则二维局部环，约化点的极大理想由两个正则参数生成，理想模的关系由这两个参数的 Koszul 关系生成。因此商 \(L^2 I_{Z(u)}\) 的一阶 Fitting 理想正是 \(I_{Z(u)}\)。

原 Serre 等变结构保持行列式平凡化。稳定性下的 Hermitian–Yang–Mills 唯一性使它保持 \(A_u\) 与行列式归一的 Hermitian 度量。若两个酉提升覆盖同一个 \(R\)、都保持 \(A_u\) 和行列式，二者之商是覆盖恒等的平行 \(SU(2)\) 自同构。不可约性使它属于 \(\{I,-I\}\)。在两者都满足五次方为 \(I\) 时，中心差也须满足 \(\epsilon^5=I\)，故 \(\epsilon=I\)。设 \(U\) 是覆盖恒等的 \(SU(2)\) 规范同构且 \(U^* A_{u'}=A_u\)。它交织 \(A^{0,1}\) 给出的全纯结构，且把 \(u'\) 的五阶提升输送为 \(u\) 的五阶提升。再张量同一条固定的 \(L\)，\(U\) 就将不变截面直线和它的零概形一并对应，给出 \(Z(u)=Z(u')\)。[五阶保行列式提升 §3][characters] · [稳定联络的构造 §1][adjacent]

在标记子环面 \(x_3=x_4=0\bmod1\) 上，\(Z(u)\) 恰有一点 \((u,u,0,0)\)。其余四个 \(w_j\) 的末两坐标至少一项为 \(\pm1\)，非整数 \(u\) 时该坐标非零。这一点的第一坐标直接给出 \(u\bmod1\)。反过来，差整周给同一个 \(Z\) 和相同两端线性化。源文的不变扩张空间是一条直线，非零类只差标量，故给同构底层丛，对应的行列式可以用常数归一。固定行列式的 Hermitian–Yang–Mills 唯一性给 \([A_u]=[A_{u'}]\)。这个等价关系使用覆盖恒等、保行列式的 \(SU(2)\) 规范同构和指定的相邻步族。

## 4. 固定类、固定角与实际零点

写 \(\vartheta_D=\arccos(1-D/1734)\)。取原两钟的正实频率
\[
 \alpha=\frac{\vartheta_{724}-\vartheta_{244}}{2\pi},
 \qquad
 \beta=\frac{\vartheta_{804}-\vartheta_{724}}{2\pi},
 \qquad
 u=\alpha\gamma\bmod1,\qquad d=-\beta\gamma\bmod1 .
\]
这里 \(\gamma>0\)。\(\alpha/\beta\) 无理。确实，若 \(m\alpha=n\beta\)（正整数 \(m,n\)），则 \(z_{724}^{m+n}z_{244}^{-m}z_{804}^{-n}=1\)，其中 \(z_D=e^{i\vartheta_D}\)。三束在平方类 \(-49166,-2534,-14874\) 所给的虚二次域，分别有独有的奇素因子 \(13,181,67\)。所以在合成域中可独立翻转根号，单翻 \(z_{244}\) 并和原式相除强制 \(z_{244}^{2m}=1\)。其有理迹 \(1490/867\) 不是整数，故它不是代数整数，也不是单位根。[双钟代数与等分布 §6][adjacent]

对给定的稳定类 \([A_u]\)，第 3 节固定 \(u\bmod1\)。有限阶意指 \(d\in\mathbb Q/\mathbb Z\)，短线方向 \((0,0,1,-1)\) 为本原整方向。设 \(q=\beta\gamma\)。在原连续正高度双钟上，有
\[
 \begin{split}
 & [A_u]\ \text{可达某个有限阶差钟}\\
 &\qquad\Longleftrightarrow\quad
    u=(\alpha/\beta)q\bmod1\quad\text{对某个 }q\in\mathbb Q_{>0}.
 \end{split}
\]
若两个有理 \(q\) 都满足式子，其差乘无理数 \(\alpha/\beta\) 就是整数，故两者相同。存在时 \(\gamma=q/\beta\) 且 \(d=-q\bmod1\)。固定一个具体的有理 \(d\) 时，还要求 \(q\equiv-d\bmod1\)。该集合由一个有理偏移加整数组成并保留正项，沿首钟是无理旋转的正向轨道，因此在每条开稳定弧上稠密。相位到规范类单射使不同有理 \(d\) 对应的类集合互斥。全部有限阶可达的首钟相位构成可数集，圆周 Haar 测度为零。

对固定实际零点，应代入其纵坐标 \(\gamma_n\)，两个角随之同时给定。例如，同一味规范类可否同时接收一个 \(d=1/2\) 和一个 \(d=0\) 的实际零点？若均为稳定相位，则两者对应不同的有理 \(q\)，上式排除了这种可能。对其他任意两枚实际零点，首钟完全相同时只得到 \(\alpha(\gamma_n-\gamma_m)\in\mathbb Z\)。本证书对这类纵坐标差不作排除，允许同高度重数。

这限定了 \(dd3e074e2\) 所比较的物理变化。原五塔的一圈精确交点上，固定同一味联络并把独立差钟由半周调到零，费米子相对势降低 \(0.0392655\) 至 \(0.03934031\) 个 \(M_{\rm KK}^4\)。按原双钟，这一同类的有限阶竞争角不可达。\(9ccb78954\) 对离整周至多 \(1/1000\) 的带内角给出独立的原五塔极差 \(>3.63\)，覆盖任意匹配能标及共同固有时窗。从同一联络的独立角比较还不能读出沿双钟同时变化的味背景和差钟的总势。[固定联络相对势][potential] · [低差钟全窗排除][small-angle]

若连续正高度仍可自由选取，固定首钟代表 $u_0\in[0,1)$ 后，所有同类高度为 $\gamma_k=(u_0+k)/\alpha>0$。这些高度的 $d_k$ 构成步长为 $-\beta/\alpha$ 的无理旋转，因而在整圆稠密。若其中一项给半周，仍可用同类的其他高度任意逼近零角。固定联络的全固有时相对费米子势对 $d$ 连续。正固有时的热迹由角色连续性和统一谱尾控制。短时端的零绕行项在相减时抵消，其他项由与角无关的绕行高斯和支配。长时端用统一的 $K_\theta(\tau)\le4\sum_n e^{-Q[n]}$（$\tau\ge1$），乘上 $\tau^{-3}$ 后可积。故在以半周实现原固定尺度精确交点的味联络上，足够靠近零的这类连续高度也给较低费米子势。选出这些高度的论证只用了连续双钟。若再要求高度来自实际零点，还需判断此同类等差高度列上有哪些零点。[全固有时积分与绕行支配 §§1–2][potential]

在原五塔固定 \(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\) 和 \(\mu_*\) 下，半周刚性以及既有消元给出精确相交的检查。给定实际纵坐标，须有 \(q\in\mathbb Z_{\ge0}+1/2\)，由 \(u=(\alpha/\beta)q\bmod1\) 得到稳定的味联络，且该相位的 \(W_o-W_e=W_*\)。正性沿用源文对固定处方、稳定味联络和半周的偶塔谱界。对指定半整数 \(q\)，若以临界线零点为实际输入，就须认证精确等式 \(\zeta(1/2+iq/\beta)=0\) 和上述曝光差等式。把临界线用作全部实际纵坐标的判定还依赖 RH 或相应高度段的有限验证。已公开的前 \(7{,}230{,}353\) 枚排除及固定容差逼近有各自的量词。RH 对精确半周是否命中指定高度不给出虚部等式。自由补偿角、完整有效势的动力学选择以及第 39 章的统一验收仍然开放。[固定尺度半周必要条件][rigidity] · [有限高度的实际零点排除][finite] · [曝光差消元 §§4–6][adjacent]

## 5. 复算

在公开 ZIP 解包后的复算目录运行两条命令。需要 Python 与 `python-flint`，核验使用 Python 3.12.13、python-flint 0.9.0。程序先核对七份公开输入的 SHA-256，复用 theta 与 Lefschetz 工具。调用所依赖的断言以优化级别 0 编译，故外层的 `-O` 也会执行标记、尾界和覆盖检查。结果是书面推导和区间证书。复算按《Omega Math》第 5 章的去分母方法核对三束相位。写 \(z_D=(c_D+i k_D\sqrt{s_D})/867\)，用整数恒等式 \(c_D^2+k_D^2s_D=867^2\) 直接核对单位圆条件。该章的有理 Cayley 声明是独立的冻结证明，适用于其声明中的有理坐标。这里的 theta 投影与规范类单射的证据是书面推导与 Arb 证书。[《Omega Math》第 5 章](https://the-omega-institute.github.io/trureturing-books/omega-math/zh/ch05-rational-cayley-rotations.html) · [复算程序][replay]

~~~sh
python3 -B ch39-adjacent-pair-gauge-class-wilson-rigidity.py
python3 -B -O ch39-adjacent-pair-gauge-class-wilson-rigidity.py
~~~

[adjacent]: https://github.com/the-omega-institute/trureturing-experiments/blob/4a0fd49b801d95db84805d4a145287d4cba1ca04/experiments/ch39-omega-research/replay/ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md
[circle]: https://github.com/the-omega-institute/trureturing-experiments/blob/8e1619cc2c425fd18a24607a84becfabc6ba4fd1/experiments/ch39-omega-research/replay/ch39-cyclic-serre-phase-exception-set.md
[circle-code]: https://github.com/the-omega-institute/trureturing-experiments/blob/8e1619cc2c425fd18a24607a84becfabc6ba4fd1/experiments/ch39-omega-research/replay/ch39-cyclic-serre-phase-exception-set.py
[characters]: https://github.com/the-omega-institute/trureturing-experiments/blob/7aff911026e0e166b42fb40425eb4f3a5f622bec/experiments/ch39-omega-research/replay/ch39-cyclic-serre-family-characters-and-ckm.md
[potential]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[small-angle]: https://github.com/the-omega-institute/trureturing-experiments/blob/9ccb78954024199c7b4e956121781e8f6d2e4617/experiments/ch39-omega-research/replay/ch39-small-wilson-angle-excludes-all-common-matching-windows.md
[rigidity]: https://github.com/the-omega-institute/trureturing-experiments/blob/ab213f6a2ff2aae3d13d4604dbabff40f1ca3252/experiments/ch39-omega-research/replay/ch39-fixed-energy-half-turn-rigidity-all-smooth-phases.md
[finite]: https://github.com/the-omega-institute/trureturing-experiments/blob/0e1f6fe2b5c7fd98677c213c14331f2c7d5c66f9/experiments/ch39-omega-research/replay/ch39-sparse-half-turn-height-lattice-finite-zero-exclusion.md
[replay]: ch39-adjacent-pair-gauge-class-wilson-rigidity.py
