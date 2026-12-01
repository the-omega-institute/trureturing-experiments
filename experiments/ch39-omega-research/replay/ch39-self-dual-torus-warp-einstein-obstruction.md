# 荷三自对偶四环面的八维 Einstein–Yang–Mills 曲率障碍

在光滑闭连通的四环面上，纯内部、非零自对偶曲率若与普通八维 Einstein–Yang–Mills 方程共同成立，就强制翘曲为常数、内度规平坦、规范能量密度为正的常数。外部四维截面曲率为 \(K=-\kappa_8\rho/3\)，八维宇宙常数必须为 \(\Lambda_8=-2\kappa_8\rho\)。因此 Minkowski 和 de Sitter 外部几何均被排除。固定荷三后，密度和两种曲率由内体积及耦合确定。本报告未判定原五步度规上是否存在常密度的不可约 \(SU(5)_F\) 荷三瞬子。改变内平坦度规后，已有可复算的荷三分裂例可组成 AdS 解。[原秩五共振模型](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [任务给定的实验树](https://github.com/the-omega-institute/trureturing-experiments/tree/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research) · [标准迹荷三替代及分裂例](ch39-rank-five-self-dual-stable-replacement.md)

## 方程和归一化

取 \(X\cong T^4\) 光滑、闭、连通、定向，\(h\) 为任意光滑 Riemannian 度规。八维度规为 \(G=e^{2A(y)}\bar g_4+h\)，\(A\) 光滑，\(\bar g_4\) 为最大对称 Lorentz 度规。取曲率符号使圆球截面曲率为正。取光滑酉联络，曲率 \(F\) 纯内部，即 \(F_{\mu\nu}=F_{\mu m}=0\)。局部可用平行输运将外部联络分量置零，此时混合曲率为零使内部联络独立于外坐标。以下方程可用 \(X\) 上联络的拉回来写，任何额外的平坦外部和乐都不改变局域方程。假定 \(*_hF=F\) 且 \(F\not\equiv0\)。采用反厄米曲率、基本表示内积 \(\langle U,V\rangle=-\operatorname{tr}(UV)\)，\(|F|_h^2=\tfrac12\langle F_{mn},F^{mn}\rangle\)。所有有曲率的规范场计入 \(F\)，采用固定正定的规范内积。荷的具体系数以下按单个 \(SU(5)_F\) 基本表示标准迹计算。用自然单位，取 \(\kappa_8=8\pi G_8>0\)、\(g_8^2>0\) 和常数 \(\Lambda_8\)。作用为

$$
S=\int d\operatorname{vol}_G
\left[\frac{R(G)-2\Lambda_8}{2\kappa_8}
-\frac{\langle F_{MN},F^{MN}\rangle}{2g_8^2}\right].
$$

记 Einstein 张量为 \(\mathcal G_{MN}\)，场方程为

$$
\mathcal G_{MN}+\Lambda_8 G_{MN}=\kappa_8 T_{MN},\qquad
D(*_G F)=0,\qquad
T_{MN}=\frac{2}{g_8^2}\left(\langle F_{MP},F_N{}^P\rangle
-\frac14 G_{MN}\langle F_{PQ},F^{PQ}\rangle\right).
$$

实自对偶二形式 \(f\) 满足 \(f_{mp}f_n{}^p=\tfrac12|f|^2 h_{mn}\)。在规范代数的正交基逐分量相加，得到

$$
T_{mn}=T_{\mu m}=0,\qquad
T_{\mu\nu}=-\rho(y)G_{\mu\nu},\qquad
\rho=\frac{|F|_h^2}{g_8^2}.
$$

这里的内应力恒等式逐点成立。仅知某个内应力分量或投影的积分为零，不能代入局域 Einstein 方程完成抵消。按 \(G\) 取迹，上述八维应力仍有 \(T^M{}_M=-4\rho\)。

## 自对偶性与常翘曲

八维 Hodge 星作用在内部二形式上给出 \(*_G F=e^{4A}\operatorname{vol}_{\bar g_4}\wedge *_hF\)，整体取向符号不影响方程。由 Bianchi 恒等式 \(DF=0\) 得

$$
0=D(e^{4A} *_h F)=d(e^{4A})\wedge F.
$$

在 \(F(y)\ne0\) 的点选任意一个非零实规范分量 \(f\)。它满足 \(f\wedge f=|f|_h^2\operatorname{vol}_h\)，故是非退化二形式。更直接地，在定向正交标架的自对偶三元基下，\(|\alpha\wedge f|^2=\tfrac12|\alpha|^2|f|^2\) 对任意实一形式 \(\alpha\) 成立。因此 \(dA=0\) 在开集 \(U=\{y\in X:F(y)\ne0\}\) 上成立。

单用规范方程即可把结论推广到整个 \(X\)。在内部，\(DF=D_h^*F=0\)，所以 \(F\) 满足 \((DD_h^*+D_h^*D)F=0\)。在光滑坐标和局部酉标架下，该方程的二阶主部是度规标量 Laplace 算子乘恒等，联络和曲率只进入光滑低阶系数。适用于标量主部的椭圆系统唯一延拓排除 \(F\) 在非空开集上恒零而又在同一连通分量上非零。局部可对各分量用同一个标量 Carleman 估计，求和后吸收一阶和零阶项。于是 \(U\) 稠密，连续的 \(dA\) 在全 \(X\) 上为零。光滑性保证该论证所用的局部系数正则性，局部规范选择不要求丛平凡。等价的解析依据是 Aronszajn 的二阶椭圆唯一延拓估计。参见 N. Aronszajn, *A unique continuation theorem for solutions of elliptic partial differential equations or inequalities of second order*, J. Math. Pures Appl. 36 (1957), 235–249。

完整耦合系统还有一条不依赖唯一延拓的证明。在 \(U\) 的任一连通分支，翘曲为常数，故 \(g_{4,\mathrm{phys}}=e^{2A}\bar g_4\) 在该分支有固定截面曲率 \(K\)。内部方程给出 \(\operatorname{Ric}(h)=\lambda h\) 和 \(\lambda=\Lambda_8-6K\)，外部方程随后给出固定的 \(\rho>0\)。下节列出这两个局部直积分块的缩并。这个分支的闭包由密度连续性仍在 \(U\) 内，且在 \(U\) 内连通，故包含于同一分支。于是该分支同时开且闭，连通性给出 \(U=X\) 和全局常翘曲。

## 内度规从 Einstein 到平坦

将常翘曲吸收到物理四维度规 \(g_{4,\mathrm{phys}}\) 后，以 \(K\) 表示它的截面曲率。若 \(\bar g_4\) 的截面曲率为 \(\bar K\)，则 \(K=e^{-2A}\bar K\)。直积上 \(\operatorname{Ric}(G)_{\mu\nu}=3K G_{\mu\nu}\)，\(R(G)=12K+s_h\)，其中 \(s_h\) 是内部标量曲率。内方程为

$$
\operatorname{Ric}(h)-\tfrac12s_h h+(\Lambda_8-6K)h=0.
$$

取内迹即 \(s_h=4(\Lambda_8-6K)\)。因此 \(\operatorname{Ric}(h)=\lambda h\)，\(\lambda=\Lambda_8-6K\) 是常数。外方程约化成 \(-3K-2\lambda+\Lambda_8=-\kappa_8\rho(y)\)，所以 \(\rho\) 为常数。

采用曲率张量全缩并范数，四维 Chern–Gauss–Bonnet 给出

$$
32\pi^2\chi(X)=\int_X\bigl(|\operatorname{Rm}(h)|^2-4|\operatorname{Ric}(h)|^2+s_h^2\bigr)\,d\operatorname{vol}_h.
$$

Einstein 条件使 \(4|\operatorname{Ric}(h)|^2=s_h^2\)。由 \(\chi(T^4)=0\)，剩下的连续非负积分迫使 \(\operatorname{Rm}(h)=0\) 处处成立，因而 \(\lambda=0\)。这一步只用 Euler 数和 Einstein 条件。所用曲率积分公式见 A. L. Besse, *Einstein Manifolds*, Springer, 第 6 章。

平坦时两个分块成为

$$
-6K+\Lambda_8=0,\qquad -3K+\Lambda_8=-\kappa_8\rho.
$$

所以 \(K=-\kappa_8\rho/3<0\)，\(\Lambda_8=6K=-2\kappa_8\rho<0\)。反过来，任取平坦内环面和常密度自对偶联络，再以这两个等式固定外截面曲率与八维常数，就满足该 ansatz 下全部场方程。因此在固定度规与拓扑扇区内，这组条件把 AdS 解的存在归约为常密度瞬子的存在，再加上固定参数时的标量等式。

## 荷、体积与常密度的存在

在物理取向下取 \(k=\int_X\operatorname{ch}_2(E)=-\int_X\operatorname{tr}(F\wedge F)/(8\pi^2)\)。对于 \(SU(5)\)，这是 \(-\int_X c_2(E)\)。自对偶性直接给出 \(-\operatorname{tr}(F\wedge F)=|F|_h^2\,d\operatorname{vol}_h\)，故 \(\int_X\rho\,d\operatorname{vol}_h=8\pi^2 k/g_8^2\)。这条积分式对任意内度规上的自对偶联络均成立。令 \(V=\operatorname{Vol}_h(X)\)，耦合解因密度恒定而有

$$
\rho=\frac{8\pi^2 k}{g_8^2 V},\qquad
K=-\frac{8\pi^2\kappa_8 k}{3g_8^2 V},\qquad
\Lambda_8=-\frac{16\pi^2\kappa_8 k}{g_8^2 V}.
$$

原秩五替代取 \(k=3\)。在周期一的有标记格上，若 \(h=L^2(I_4-J_4/5)\)，其中 \(J_4\) 各条目为一，则 \(V=L^4/\sqrt5\) 且 \(K=-8\pi^2\sqrt5\,\kappa_8/(g_8^2 L^4)\)。自然单位中 \([\kappa_8]=\mathrm{length}^6\)、\([g_8^2]=\mathrm{length}^4\)、\([V]=\mathrm{length}^4\)、\([\rho]=\mathrm{length}^{-8}\)。\(K,\Lambda_8\) 都有 \(\mathrm{length}^{-2}\) 量纲，物理外标量曲率为 \(12K\)，AdS 半径为 \((-K)^{-1/2}\)。

原 \(G_0=I_4-J_4/5\) 的 Hodge 分子 \(\sqrt5\,*_h\) 在整二形式基中为整矩阵，平方是 \(5I\)。任意共形改度规 \(h\mapsto e^{2\sigma}h\) 保持四维二形式的 Hodge 星，并把 \(|F|_h^2\) 乘以 \(e^{-4\sigma}\)。是否自对偶只依赖共形类，能量密度和内 Einstein 方程还依赖具体度规。可约到酉线的自对偶曲率各为调和二形式，因平坦且环面闭合而有常系数。其整陈类在有理格中，而上述矩阵的特征值为 \(\pm\sqrt5\)，故两个 Hodge 特征空间均无非零有理向量。原标记度规上分裂酉线的荷因此为零。对不可约 \(SU(5)\) 联络，若曲率协变平行，则相对全局平行余标架的各个曲率分量都是平行的无迹反厄米端同态。Schur 引理使各个分量为零。常范数条件本身只给一个标量方程，不能据此推出曲率协变平行。现有稳定丛构造给出原 \(G_0\) 上的不可约自对偶联络与全扭转三重手征核，原 \(G_0\) 上不可约荷三联络的常密度存在性在此仍未判定。[原度规 Hodge 星与不可约瞬子的构造](ch39-rank-five-self-dual-stable-replacement.md)

在另一平坦标记度规 \(h=L^2(H\oplus H)\)、\(H=\left(\begin{smallmatrix}2&1\\1&2\end{smallmatrix}\right)\) 上，复用既有三条线的整曲率类

$$
f_1=e^{13}-e^{24},\qquad f_2=e^{14}+e^{23}+e^{24},\qquad f_3=-f_1-f_2.
$$

每条有 \(*_h f_i=f_i\) 及 \(\tfrac12\int_X f_i\wedge f_i=1\)。前两条取曲率 \(-2\pi i f_i\)，第三条取前两条张量积的对偶，再直和一对互为对偶的平坦线。总行列式有平行平凡化，得到荷三且密度恒定的分裂 \(SU(5)\) 联络。这里 \(V=3L^4\)、\(\rho=8\pi^2/(g_8^2 L^4)\)，再按上式取 \(K\) 和 \(\Lambda_8\) 即为八维 AdS 直积解。平坦线在扭转抵消其角色时给成对零模，所以这个见证仅给出荷三的 Einstein–Yang–Mills 存在性，与原度规上全扭转恰三重核的不可约背景有不同的谱条件。[整自对偶线的原证书](ch39-rank-five-self-dual-stable-replacement.md#5-普通作用的稳定范围与超荷来源)

## 旧曲率障碍与耦合范围

旧翘曲证书处理闭二维底流形和平坦二维 Lorentz 纤维。它以混合零方向的 Ricci 收缩和零能量条件排除负 Euler 数，并在二维环面的等号情形迫使平坦和常翘曲。这里底和纤维各为四维，外部允许非零截面曲率。纯外零向量上 \(T(k,k)=0\)，但常翘曲之后混合零向量满足 \(T(k,k)=\rho|k_{\mathrm{int}}|_h^2\)。所得 AdS 直积在混合方向严格满足正的零向收缩。决定曲率数值的是内外 Einstein 分块与自对偶规范方程。[旧翘曲零能量证书](ch39-lorentz-warped-null-energy.md)

原矢量型共振扩展采用由 Wilson 和乐决定的 \(B=17I+C^2\)。五条曲率线的权重为 \((66,26,17,66,66)\)，以 \(3\cdot66-5\cdot26-4\cdot17=0\) 得到的是该作用在指定分裂背景的逐点内部应力抵消。复算在标准迹下重算了同一批曲率，内部应力有非零分量。原一圈阈值采用 1 TeV 输入、固定六阶平坦扭转与选定的共同 KK 标尺。自对偶替代改用标准迹、改变完整曲率谱，并失去原短磁线的超荷输运读数。AdS 曲率关系不给原阈值交点或该输运读数。以物理四维度规作经典体积约化，有 \(\kappa_4=\kappa_8/V\)。在存在相同迹归一的平行规范零模时，相应树级规范动能有 \(g_{\mathrm{YM},4}^{-2}=V/g_8^2\)。不可约 \(SU(5)_F\) 背景的连续味规范零模需由和乐的中心化子判断，这个体积公式也不固定三支标准模型的跑动耦合。四维 Einstein 真空曲率簿记给出 \(\Lambda_{\mathrm{eff},4}=3K=\Lambda_8+\kappa_8\rho\)。[原共振的固定证书](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py) · [荷三替代的超荷来源](ch39-rank-five-self-dual-stable-replacement.md#5-普通作用的稳定范围与超荷来源)

耦合改成标量函数时可精确定位变化。若在 Einstein 框架中用光滑正函数 \(Z(\phi)\) 乘规范动能，并保持 \(F\) 内部自对偶，则规范方程改为 \(d(e^{4A}Z(\phi))\wedge F=0\)。同样的内部椭圆方程使非零集稠密，故 \(4A+\log Z(\phi)\) 为常数。此时标量梯度和势能各有自己的局域应力，内外 Einstein 分块需要重算。这条关系本身不给某个 dilaton 模型的存在解。以上曲率结论适用场为光滑、无奇点及边界、正定内度规、正的常数耦合、纯内部曲率、最大对称外部和同一最小耦合八维作用，且包含全部源项的条件。原四问按同一主联络无事后拟合的标准仍为 \(0/4\)。[原书 §33.9 四问](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [《Omega 统一》第四问](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q4-lorentzian-gravity-and-dark-energy)

## 精确复算

在本目录运行 Python 3 标准库脚本。程序核对固定输入摘要并复用外代数计算。它用极化核对逐点内应力和楔乘单射的二次恒等式，从八维直积 Riemann 张量缩并得到两组 Einstein 系数，并用有理数验证两种标记度规的 Hodge 算术、分裂荷三例的密度和旧 Wilson 权重的应力对照。全局唯一延拓、Gauss–Bonnet 与分裂见证的构造见前面的书面证明。[复算脚本](ch39-self-dual-torus-warp-einstein-obstruction.py)

~~~sh
python3 -IB ch39-self-dual-torus-warp-einstein-obstruction.py
~~~

实测 Python 3.12.13 退出码为 0，标准错误为空，标准输出为 446 字节，含末尾换行的 SHA-256 为 bb048fe57a515ac5a194c590e666e1f87db05e8c370f60cda39433f47b825e04。
