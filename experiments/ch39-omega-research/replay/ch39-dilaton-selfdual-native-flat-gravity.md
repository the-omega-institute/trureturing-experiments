# 标量依赖的规范耦合能否解除平坦四环面的引力障碍？

在任意固定平坦的闭四环面上，包括原标记度规 \(G_0=I_4-J_4/5\)，普通八维 Einstein 引力、一个正动能实标量和纯内部非零自对偶规范场的光滑解必有常翘曲、常标量和常正规范能量密度。这个结论适用于 \(Z=e^{\lambda\phi}\) 的全部有限实数 \(\lambda\)，也适用于在标量值域上严格单调的任意光滑正函数 \(Z\)，允许 \(Z'\) 取零。物理外部截面曲率固定为 \(K=-\kappa_8\rho/3<0\)。荷三 \(SU(2)\) 在任意平坦四环面上均无此类解，在 \(G_0\) 上结论覆盖一切非零荷 \(SU(2)\)。[旧常耦合 EYM 证书](https://github.com/the-omega-institute/trureturing-experiments/blob/13b427137/experiments/ch39-omega-research/replay/ch39-self-dual-torus-warp-einstein-obstruction.md) · [常密度 \(SU(2)\) 刚性证书](https://github.com/the-omega-institute/trureturing-experiments/blob/ff182336f/experiments/ch39-omega-research/replay/ch39-constant-density-su2-instanton-rigidity.md)

## 作用与场方程

取定向、光滑、闭连通的 \(X\cong T^4\)，度规为 \(G=e^{2A(y)}\bar g_4+h\)，其中 \(h\) 正定，\(\bar g_4\) 为 Lorentz 最大对称度规，截面曲率记为 \(\bar K\)。取圆球截面曲率为正的符号，记 \(\Delta_h=\operatorname{div}_h\nabla_h\)。实标量 \(\phi(y)\) 取正号正则动能，标量取值可为任意实数。光滑紧规范群联络取固定正定的 \(\operatorname{Ad}\) 不变内积，\(F\) 为纯内曲率且 \(*_hF=F\)、\(F\not\equiv0\)。混合曲率为零使内部联络在外部分量置零的局部规范下与外坐标无关。记 \(\kappa=\kappa_8=8\pi G_8>0\)、\(g_8^2>0\)，取势 \(V\) 包括一切常数真空项。令 \(q(y)=|F|_h^2\)、\(\rho=Z(\phi)q/g_8^2\)，其中 \(|F|_h^2=\langle F_{mn},F^{mn}\rangle/2\)。此归一化与旧 EYM 证书相同。作用为

$$
 S=\int d\operatorname{vol}_G\left[\frac{R(G)}{2\kappa}
 -\frac12|d\phi|_h^2 - V(\phi)
 -\frac{Z(\phi)}{2g_8^2}\langle F_{MN},F^{MN}\rangle\right].
$$

上式的标量动能已代入纯内梯度，其协变形式使用 \(G^{MN}\partial_M\phi\,\partial_N\phi\)。自对偶二形式满足 \(f_{mp}f_n{}^p=\frac12|f|^2h_{mn}\)，故规范应力的内块为零，外块为 \(-\rho G_{\mu\nu}\)。标量的应力为 \(d\phi\otimes d\phi-(|d\phi|^2/2+V)G\)。八维迹反转 \(R_{MN}=\kappa(T_{MN}-TG_{MN}/6)\) 和标量变分给出

$$
\begin{aligned}
3\bar K e^{-2A}-\Delta_h A-4|dA|_h^2
   &=\frac{\kappa}{3}(V-\rho),\\
\operatorname{Ric}(h)-4(\nabla_h^2 A+dA\otimes dA)
   &=\kappa\,d\phi\otimes d\phi+\frac{\kappa}{3}(V+2\rho)h,\\
\Delta_h\phi+4\langle dA,d\phi\rangle_h
   &=V'(\phi)+\frac{Z'(\phi)}{g_8^2}q(y).
\end{aligned}
$$

取内方程迹并减去外方程的四倍，得到一条消去势值的恒等式。此步适用于任意光滑内度规。

$$
 R(h)=12\bar K e^{-2A}+4\kappa\rho+\kappa|d\phi|_h^2-12|dA|_h^2. \tag{1}
$$

## 加权 Yang–Mills 与平坦刚性

八维规范方程 \(D(Z*_G F)=0\) 在纯内场上化为 \(D(e^{4A}Z *_hF)=0\)。由 Bianchi 恒等式 \(DF=0\) 和自对偶性，

$$
 d(e^{4A}Z)\wedge F=0.
$$

在 \(F\ne0\) 处选一个非零的实规范分量 \(f\)。在定向正交基中 \(|\alpha\wedge f|^2=|\alpha|^2|f|^2/2\)，故一形式 \(d(e^{4A}Z)\) 在该处为零。内部同时有 \(DF=D_h^*F=0\)，所以 \(F\) 满足 \( (DD_h^*+D_h^*D)F=0\)。在局部标架中，二阶主符号为标量正定度规符号乘恒等，联络项是光滑的低阶系数。标量主部的椭圆唯一延拓适用于此系统，可对各分量用同一标量估计后求和吸收低阶项。因此非零集稠密，连续性与连通性给出全局关系

$$
 4A+\log Z(\phi)=C. \tag{2}
$$

椭圆唯一延拓所用的标量估计见 Aronszajn, *J. Math. Pures Appl.* **36** (1957), 235–249。旧 EYM 证书的稠密性论证已使用同一内部算子。[旧证书的唯一延拓论证](ch39-self-dual-torus-warp-einstein-obstruction.md#自对偶性与常翘曲)

固定平坦 \(h\) 时，内方程无迹部分为

$$
 \left(\nabla_h^2 A+dA\otimes dA+\frac{\kappa}{4}d\phi\otimes d\phi\right)_{\mathrm{tf}}=0. \tag{3}
$$

若 \(Z=e^{\lambda\phi}\)、\(\lambda\ne0\)，则 \(\phi=(C-4A)/\lambda\)。取 \(c=1+4\kappa/\lambda^2>0\)，式 (3) 就是 \((\nabla_h^2 A+c\,dA\otimes dA)_{\mathrm{tf}}=0\)，等价于 \((\nabla_h^2 e^{cA})_{\mathrm{tf}}=0\)。任意光滑函数 \(u\) 的积分 Bochner 恒等式在闭平坦四环面上给出 \(\int|\nabla_h^2u|^2=\int(\Delta_hu)^2\)。纯迹 Hessian 的范数平方又是 \((\Delta_hu)^2/4\)，故 \(\Delta_hu=0\)，由闭连通性得 \(u\) 为常数。取 \(u=e^{cA}\) 得 \(A,\phi\) 均为常数。此证明不选取特定格形状或体积。

若 \(\lambda=0\)，式 (2) 直接给 \(A\) 常数。式 (3) 迫使 \(d\phi=0\)，因为非零秩一张量在四维不可能为纯迹。标量方程于是要求 \(V'(\phi_0)=0\)。仅用 \(\Delta_h\phi=V'(\phi)\) 时，任意势的常值结论没有这一秩一论证。

## 一般单调 \(Z\) 的精确重参数化

写 \(a(t)=(C-\log Z(t))/4\)，于是 \(A=a(\phi)\)。当 \(Z'\) 在紧标量值域上处处非零时，\(a^{-1}\) 光滑，式 (3) 变成 \((\nabla^2 A+b(A)dA\otimes dA)_{\mathrm{tf}}=0\)，其中

$$
 b(s)=1+\frac{\kappa}{4}\big((a^{-1})'(s)\big)^2
     =1+\frac{4\kappa}{\big[(\log Z)'(a^{-1}(s))\big]^2}.
$$

给定 \(s_*\) 于翘曲值域中，定义 \(f(s)=\int_{s_*}^{s}\exp(\int_{s_*}^{r} b(v)\,dv)\,dr\)。此时 \(f'>0\)、\(f''=bf'\)，故 \((\nabla^2 f(A))_{\mathrm{tf}}=0\)。同一积分恒等式使 \(A\) 与 \(\phi\) 都为常数。

严格单调的光滑函数可有临界点。此时在所有 \(a'\ne0\) 的标量开区间上使用同一个重参数化公式，并用完整场方程跨过可能的临界值。设 \(\phi\) 非常数，则严格单调性使 \(A\) 非常数。选 \(dA(p)\ne0\)，取集合 \(\{t:a'(t)\ne0\}\) 中包含 \(\phi(p)\) 的最大开区间，并令 \(\Omega\) 为其原像中包含 \(p\) 的连通分支。式 \(\nabla^2 u=(\Delta_h u/4)h\) 对 \(u=f(A)\) 在 \(\Omega\) 成立。平坦导数可交换，取散度得 \(d\Delta_hu=(1/4)d\Delta_hu\)，故 \(\nabla^2u=c_*h\)，其中 \(c_*\) 在 \(\Omega\) 上为常数。

沿从 \(p\) 出发、初速度为 \(-\nabla u/|\nabla u|\) 的单位速率平坦测地线，\(u(t)=u(0)-|\nabla u(p)|t+c_*t^2/2\)，只要留在 \(\Omega\)。若 \(c_*\le0\)，则 \(u,A\) 严格下降。由于 \(f''=bf'>0\)，下降方向的 \(f'\) 有上界，而 \(A\) 值域有界，所以 \(u\) 有下界。测地线须在有限时刻离开 \(\Omega\)。在离开点 \(a'=0\)。否则该点仍在同一个开连通分支内，可继续测地线。由 \(\nabla u=f'(A)a'(\phi)\nabla\phi\) 得 \(\nabla u\to0\)，与 \(u'\le-|\nabla u(p)|<0\) 矛盾。因此 \(c_*>0\)。

在 \(p\) 附近的平坦提升中，\(u=c_*|x-x_*|^2/2+u_*\) 对某个中心 \(x_*\) 和常数 \(u_*\) 成立。局域的 \(A,\phi\) 都是 \(u\) 的函数，所以 \(A,\phi,|dA|^2,|d\phi|^2\) 只依赖 \(|x-x_*|\)。由式 (1) 在 \(R(h)=0\) 时解出 \(\rho\)，再乘以 \(g_8^2/Z\)，可知 \(q=|F|_h^2\) 在此邻域也为径向函数。

内部联络满足普通 Yang–Mills 方程 \(D_h^*F=0\)。平坦坐标小球上取局域 Coulomb 规范，联络方程变成以标量 Laplace 算子为主部、以联络分量及一阶导数的多项式为非线性项的椭圆系统。小球上的局域规范存在，光滑解适用解析椭圆正则性，所以规范不变量 \(q\) 在平坦坐标中为实解析。将 \(q\) 提升到 \(\mathbb R^4\)，绕 \(x_*\) 的每个无穷小旋转作用在 \(q\) 上都是解析函数，并在上述邻域消失，故处处消失。格周期性又使绕 \(x_*+v\) 的无穷小旋转作用为零，其中 \(v\) 为任一格向量。两组旋转的差给出所有垂直于 \(v\) 的平移导数。用两个线性无关的格向量，得到 \(dq=0\)。所用局域规范与解析正则性分别见 Uhlenbeck, *Connections with \(L^p\) bounds on curvature*, *Comm. Math. Phys.* **83** (1982), 31–42，以及 Morrey, *Multiple Integrals in the Calculus of Variations*, Springer, 1966，第 6 章。

于是 \(q=q_0>0\)。在 \(\phi\) 的两个全局极值处，\(d\phi=dA=0\)。由式 (1) 和 (2)，两处都满足 \(3\bar K e^{2A}=-\kappa e^C q_0/g_8^2<0\)。这迫使两个极值对应同一 \(A\)。严格单调性又迫使两处 \(\phi\) 相同，与假设矛盾。此论证覆盖导数零点，包括值域端点和累积零点，所需的径向解析延拓对象是普通 Yang–Mills 密度 \(q\)。

## 直积解的充要条件、荷与体积

将常数 \(A_0\) 吸收到物理外度规，令 \(K=e^{-2A_0}\bar K\)。设 \(\phi=\phi_0\)。内外 Einstein 分块和标量方程等价于

$$
 q=q_0>0,\qquad
 \rho=\frac{Z(\phi_0)}{g_8^2}q_0,\qquad
 V(\phi_0)=-2\rho,\qquad
 K=-\frac{\kappa\rho}{3},\qquad
 V'(\phi_0)=-\frac{Z'(\phi_0)}{Z(\phi_0)}\rho . \tag{4}
$$

给定同一固定平坦 \(h\) 上任意一个光滑常密度自对偶联络，只要存在同时满足式 (4) 中势值及斜率的 \(\phi_0\)，配上相应截面曲率的外 AdS 度规就构成解。Bianchi 恒等式给出规范方程，式 (4) 给出所有 Einstein 与标量分块。势值相当于旧模型的 \(\Lambda_8/\kappa\)，自由加常数只能调势值。固定非零指数耦合要求 \(V'=-\lambda\rho\)，故该背景的标量一般不在裸势的驻点。若 \(Z'(\phi_0)=0\)，则恰需 \(V'(\phi_0)=0\)。这是一组经典场方程的存在条件，扰动谱、模量稳定性及量子修正仍需各自验证。

在 \(SU(n)\) 基本表示取 \(\langle U,W\rangle=-\operatorname{tr}(UW)\)。按物理取向，\(k=-\langle c_2(E),[X]\rangle=\int_X q\,d\operatorname{vol}_h/(8\pi^2)>0\)。令 \(\mathcal V=\operatorname{Vol}_h(X)\)，所得

$$
 q_0=\frac{8\pi^2 k}{\mathcal V},\qquad
 K=-\frac{8\pi^2\kappa k}{3\mathcal V}\frac{Z(\phi_0)}{g_8^2}.
$$

在 \(h=L^2G_0\) 的周期一格上，\(\mathcal V=L^4/\sqrt 5\)。在固定 \(k,\kappa,\mathcal V\) 和有效八维耦合 \(g_{8,\mathrm{eff}}^2=g_8^2/Z(\phi_0)\) 时，\(K\) 的绝对值固定。对存在且沿内空间协变平行、取同一迹归一的规范零模，树级体积约化给 \(g_{\mathrm{YM},4}^{-2}=\mathcal V Z(\phi_0)/g_8^2\)，而 Einstein 动能给 \(\kappa_4=\kappa/\mathcal V\)。固定该四维耦合、\(\kappa_4\)、体积和荷时，\(K=-8\pi^2\kappa_4 k/(3 g_{\mathrm{YM},4}^{2}\mathcal V)\)。可观测的真空曲率为 \(R_4=12K\)，等效四维宇宙常数为 \(3K\)。存在连续规范零模要检查和乐的中心化子，树级体积公式只作用于符合这些条件的模式。

在有限正体积、正 \(\kappa\)、正有限有效耦合和非零荷时，Minkowski 与 de Sitter 均被排除。形式上的 \(|K|\to0\) 可以来自 \(Z/g_8^2\to0\)、\(\mathcal V\to\infty\) 或 \(\kappa\to0\)，各自还须满足势的两个条件，并改变相应的规范或引力量。固定其余八维参数而令 \(\lambda\to0\)、\(\phi_0\) 有界时，\(Z\to1\)，曲率回到常耦合的负值，且斜率条件趋于 \(V'=0\)。按自然单位，\([\kappa]=\mathrm{length}^6\)、\([\phi]=\mathrm{length}^{-3}\)、\([\lambda]=\mathrm{length}^3\)，故 \(4\kappa/\lambda^2\) 无量纲。

对 \(SU(2)\)，既有刚性证书从常密度推出曲率协变平行及 \(E=L\oplus L^{-1}\) 的平行分裂。于是 \(k=\langle c_1(L)^2,[T^4]\rangle\) 为正偶数，因为 \(T^4\) 的整二形式交叉格为偶。荷三因此在任意平坦标记下被排除。原度规的 \(\sqrt5\,*_h\) 为整矩阵，两个特征值是 \(\pm\sqrt5\)，所以自对偶二形式空间没有非零有理类，\(G_0\) 上正偶荷的常密度分裂场也被排除。对一般紧群，负曲率及常密度条件仍成立。荷的整值归一和常密度存在性需分别检查对应群与丛。旧 EYM 证书在改标记平坦度规给出标准迹分裂 \(SU(5)\) 荷三的常密度见证，原 \(G_0\) 上不可约 \(SU(5)\) 荷三的常密度存在性仍未判定。[刚性和荷的复算](ch39-constant-density-su2-instanton-rigidity.py) · [替代平坦标记的分裂例](ch39-self-dual-torus-warp-einstein-obstruction.md#荷体积与常密度的存在)

## 允许内度规在固定平坦共形类中变化

令 \(h=e^{2B}h_0\)，\(h_0\) 为任一固定平坦度规，\(B\) 光滑。四维二形式的 Hodge 星共形不变，式 (2) 仍成立。式 (1) 结合 \(R(h)=-6e^{-2B}(\Delta_0B+|dB|_0^2)\)，乘以 \(e^{2B}\) 并对 \(d\operatorname{vol}_0\) 积分，得到

$$
 12\bar K\int_X e^{2B-2A}\,d\operatorname{vol}_0
 =-\int_X\left[6|dB|_0^2+
 \left(\kappa-\frac34[(\log Z)'(\phi)]^2\right)|d\phi|_0^2
 +4\kappa e^{2B}\rho\right]d\operatorname{vol}_0. \tag{5}
$$

若 \(|(\log Z)'|^2\le4\kappa/3\) 在整个标量值域成立，包括指数耦合的 \(\lambda^2\le4\kappa/3\)，则右侧严格为负，故 \(\bar K<0\)。负号也适用于每个 \(y\) 处外切片的物理曲率 \(e^{-2A(y)}\bar K\)。这一共形结论允许翘曲和标量变化。对更大斜率，式 (5) 的梯度项可变号，外曲率的符号与可能的非常值解在此范围待判定。式 (3) 的纯迹 Hessian 结论用到 \(h\) 本身平坦，共形内度规的一般局域方程含内 Ricci 无迹项。此处只对全局形如 \(e^{2B}h_0\) 的光滑内度规给出式 (5)。

## 与原共振扩展的关系

原共振证书的五条线在 \(G_0\) 上使用由标记 Wilson 环得到的 \(B_{\mathrm{Wilson}}=17I+C_{\mathrm{Wilson}}^2\)，给出权重 \((66,26,17,66,66)\) 和逐点应力抵消 \(3\cdot66-5\cdot26-4\cdot17=0\)。这里的 \(Z(\phi)\) 对固定正定内积的全部规范分量作同一标量乘法。旧 EYM 复算也显示原五条线在标准迹下的内应力非零。因此本文的自对偶假设对应更换为标准迹自对偶曲率的候选模型，原标记输运、完整塔阈值与三代谱要按各自的原条件检验。[固定原报告 b4268aef](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [固定原复算](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py) · [固定实验树 c93ba236](https://github.com/the-omega-institute/trureturing-experiments/tree/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research)

结论的作用范围是光滑无源、两导数、Einstein 框架的八维经典作用，内空间紧致无边界，最大对称外时空，规范曲率纯内且自对偶。第四问要求从离散体系推出四维 Lorentz 自旋二传播、绝对牛顿标定和辐射稳定的微正暗能量。本结果约束一种经典候选背景。按同一主联络且无事后拟合的原口径，四问仍为 \(0/4\)。[原书 §33.9 四问](https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [《Omega 统一》第四问](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q4-lorentzian-gravity-and-dark-energy)

## 独立符号复算

在本目录以可导入 SymPy 的 Python 运行。复算从坐标 Christoffel 符号缩并混合维度的 Ricci 张量，逐项比对内外块、自对偶应力与楔乘单射、迹反转、势变分、重参数化和 \(G_0\) 上的 Fourier 无迹因子 \(3/4\)。式 (5) 的局部迹恒等式及斜率系数均有符号校验。唯一延拓、Bochner 积分、径向解析延拓与荷三排除分别用正文证明和既有刚性证书。[本次符号复算](ch39-dilaton-selfdual-native-flat-gravity.py)

~~~sh
python3 -B ch39-dilaton-selfdual-native-flat-gravity.py
~~~

实测 Python 3.12.13 与 SymPy 1.14.0 退出码为 0，标准错误为空，标准输出为 304 字节，含末尾换行的 SHA-256 为 739f730f1c75703a00776735c45e64a783c26377e9459fb5701ef0f7c24253bf。旧 EYM、常密度刚性与原共振扩展三个既有脚本也分别以 Python 3.12.13 退出 0。原共振脚本在 192 位 Arb 下复得约 \(5.0017863\times10^{13}\,\mathrm{GeV}\) 的一圈交点。
