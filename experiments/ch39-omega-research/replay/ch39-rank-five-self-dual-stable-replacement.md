# 原五步四环面上的荷三秩五自对偶替代

固定 \(X=\mathbb R^4/\mathbb Z^4\)、物理取向 \(dx_1\wedge dx_2\wedge dx_3\wedge dx_4\) 和协变度量 \(G_0=I_4-J_4/5\)。普通正定迹 Yang–Mills 作用在这个**指定**环面的荷三拓扑扇区内有光滑不可约的 \(SU(5)_F\) 绝对极小。它的曲率自对偶，行列式带平行平凡化，物理取向下 \((\int\operatorname{ch}_2,\int c_2)=(3,-3)\)。每个标准模型权的味基本表示和对偶表示，在全部 16 种自旋结构及**整个**平坦超荷扭转环面上均有 \((\dim_{\mathbb C}\ker D^+,\dim_{\mathbb C}\ker D^-)=(3,0)\)。荷三是拓扑输入。

原共振模型把两条短磁线加到分裂的三味丛上，采用依赖 Wilson 和乐的正权重 \(B[A]\)。其完整二阶变分已有磁矢量负方向证书。这里保留秩、带符号的拓扑荷、取向和度量，改用标准迹作用与非分裂联络。原短磁线超荷的输运数据须另行供给，原矢量型双重态阈值与交点需要重新计算。[固定秩五源文](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [固定源复算](ch39-three-chiral-vectorlike-resonance-extension.py) · [Wilson 矢量负方向](ch39-rank-five-dynamical-wilson-boson.md) · [任务给定的实验树](https://github.com/the-omega-institute/trureturing-experiments/tree/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research)

## 1. 原度量的复结构与整通量障碍

设 \(e^i=dx_i\)，以 \(B\) 表示按物理取向积分的二形式楔积配对矩阵，基序为 \(12,13,14,23,24,34\)。在平直周期格上，调和形式有常系数，整上同调类的调和代表有整数系数。由 \(G_0^{-1}=I+J\) 和 \(\det G_0=1/5\) 得

$$
S=\sqrt5\,*_{\rm phys}=B\,\bigwedge\nolimits^2 G_0^{-1},\qquad S\in M_6(\mathbb Z),\qquad S^2=5I_6.
$$

若非零有理向量 \(f\) 满足 \(Sf=\pm\sqrt5\, f\)，任一非零坐标便给出有理的 \(\sqrt5\)，矛盾。更一般地，对任意有理正定 Gram \(G\)，\(*_{G}=(\det G)^{1/2}B\,\bigwedge^2G^{-1}\)。若 \(\det G\) 在 \(\mathbb Q^\times\) 中为非平方，两个 Hodge 特征空间都没有非零有理类。有限指数换格只给行列式乘有理平方，结论随之成立。

平行分裂成酉线的自对偶或反自对偶联络，其每条线的曲率 \(F_L\) 闭且余闭，故为调和二形式。取 \(c_1(L)=[iF_L/(2\pi)]\)。非平方结论迫使每条线的曲率为零，荷也为零。这也排除原来的恒定整阿贝尔磁通在 \(G_0\) 上成为同手征瞬子。对一般平行块，其行列式曲率同样闭且同手征，因此每块的 \(c_1=0\) 且行列式联络平坦。

将 \(X\) 取反向记为 \(X_-\)，其星算子为 \(-*_{\rm phys}\)。取

$$
\alpha=e^{12},\qquad \beta=S\alpha=e^{13}-e^{14}+e^{23}-e^{24}+3e^{34},
\qquad \omega=\frac{\alpha-\beta/\sqrt5}{\sqrt3}.
$$

\(\omega\) 在反向自对偶，\(G_0\) 范数平方为 \(2\)。以 \(G_0(Iv,w)=\omega(v,w)\) 定义的恒定正交复结构 \(I\) 满足 \(I^2=-1\)，可积且与反向取向相容。由同一个 \(G_0\) 得到 Kähler 环面。实 \((1,1)\) 空间等于 \(\mathbb R\omega\oplus\Lambda^-_-\)，所以 \(\alpha,\beta\) 都是整 \((1,1)\) 类。在 \(X_-\) 上 \(\alpha^2=\beta^2=0,\ \alpha\cdot\beta=-3\)。取 \(h=3(\alpha-\beta)\)，则 \(h^2=54\) 且 \(h\cdot\omega=9(1+1/\sqrt5)/\sqrt3>0\)。相对 \(\omega\) 的两个厄米特征值有正积与正和，故 \(h\) 正定，给出极化。由 Lefschetz \((1,1)\) 定理，\(\alpha,\beta\) 在 Néron–Severi 格中，故实际的 \([\omega]\) 在实丰沛锥内。[原度量 Kähler 构造与三重商](ch39-native-nonabelian-instanton-three-modes.md#1-反向取向下的精确-kähler-结构)

## 2. 光滑不可约 \(SU(5)\) 的存在

对固定拓扑型，Greb–Toma 的斜率室定理在曲面上作用于实丰沛锥，墙局部有限且由非零有理类 \(\xi\) 的方程 \(\xi\cdot H=0\) 给出。在 \([\omega]\) 上若 \(\xi\) 为这样的墙类，则其恒定 \((1,1)\) 代表与 \(\omega\) 正交，属于反向的反自对偶空间。第 1 节给出 \(\xi=0\) 的矛盾。因此可在 \([\omega]\) 的同一个斜率室内取足够接近的一般有理丰沛类，避开 Yoshioka 的局部有限极化墙，乘正整数取整 \(H\)。对于在整个锥斜率相同的子层，斜率比较也一致。于是 \(H\) 下的斜率稳定丛同时在实际 \(\omega\) 下斜率稳定。这里用整极化取得向量丛，用原度量求联络。[Greb–Toma，期刊版定理 6.6](https://doi.org/10.14231/ag-2017-003) · [预印本定理 6.7](https://arxiv.org/pdf/1303.2480)

Yoshioka 的 Remark 4.4(i) 在阿贝尔曲面上对正的、本原且 Mukai 平方为正的向量，给出一般 \(H\) 下**斜率稳定的局部自由层**，例外为 \(v=r\,v(L)-[\mathrm{pt}]\)。阿贝尔曲面的 Todd 类为 \(1\)。在 \(X_-\) 上取 \(v=(5,0,-3)\)，第三项为 \(\int_{X_-}\operatorname{ch}_2\)。它本原且 \(v^2=30\)。例外式的第一陈类会迫使 \(5c_1(L)=0\)。整二上同调无挠，故 \(c_1(L)=0\)，例外式的第三项只能为 \(-1\)。取得一个在 \(\omega\) 下稳定的光滑秩五向量丛 \(V\)。[Yoshioka，Remark 4.4(i)，预印本第 20 页](https://arxiv.org/pdf/math/0009001v2#page=20) · [期刊版](https://doi.org/10.1007/s002080100255)

由 Uhlenbeck–Yau 定理，\(V\) 有光滑酉 Hermitian–Einstein 联络。其斜率为零，曲率是本原 \((1,1)\) 形式，因而在 \(X_-\) 上反自对偶。行列式曲率同时是调和的和上同调平凡的，故为零。选取其平坦角色的一个五次根 \(M\)。存在性可逐一在 \(\mathbb Z^4\) 的四个生成元上取 \(U(1)\) 根并延拓成角色。张量 \(M^{-1}\) 后得到行列式带平行平凡化的 \(SU(5)\) 联络 \(A\)，曲率保持自对偶于物理取向。若原来有真平行子丛，它是全纯子丛且由 Hermitian–Einstein 方程有同一斜率，违背稳定性。标量平坦张量保持这项不可约性。这样得到通常的周期 \(SU(5)\) 束与联络，其局部规范势通过满足严格余圈条件的周期过渡函数拼合。非零 \(c_2\) 表示丛拓扑非平凡。[Uhlenbeck–Yau](https://doi.org/10.1002/cpa.3160390714)

手征取 \(D^+\colon S^+\otimes E\to S^-\otimes E\)，使物理自对偶二形式的 Clifford 作用在 \(S^-\) 上为零。上面的反向复取向给 \((\int_{X_-}\operatorname{ch}_2,\int_{X_-}c_2)=(-3,3)\)。反回物理取向后两积分变号，得到 \(F=*_{\rm phys}F\)、\((3,-3)\)。也可在固定物理取向下构造反自对偶版本。交换 \(x_1,x_2\) 是 \(G_0\) 的反向整等距，拉回后有 \(F=-*_{\rm phys}F\)、\((-3,3)\)，手征核改为 \((0,3)\)。酉对偶保留二阶陈特征、对偶性与物理手征。

## 3. 全扭转手征核和 Nahm 的荷一界限

将平坦角色写为 \(\chi\in\widehat X=(\mathbb R/\mathbb Z)^4\)，记相应酉线为 \(\mathcal F_\chi\)。超荷 \(q=6Y\) 取整，标准模型的五个带荷多重态 \(Q,u^c,d^c,L,e^c\) 依次用 \(q=1,-4,2,-3,6\)，可选中性态用 \(q=0\)。每个固定的弱权和色权按味基本或对偶张量 \(\mathcal F_{q\chi}\)。自旋结构相对周期自旋给 \(s\in\{0,\tfrac12\}^4\) 的平坦符号字符。

在 \(S^-\otimes E^{(\epsilon)}\otimes\mathcal F_{q\chi}\) 上，\(E^{(+1)}=E,\ E^{(-1)}=E^\vee\)。平直和自对偶性令扭曲 Weitzenböck 公式化为 \(D^+D^-=\nabla^*\nabla\)。闭环面上的核等于平行截面。负手征自旋因子在平行框中是两个相同的符号字符，任一平行截面的非零分量会给 \(E^{(\epsilon)}\) 一条由和乐保持的线。不可约性排除这种线，故 \(\ker D^-=0\) 对每个 \(s,\chi,q,\epsilon\) 成立。平坦扭转在指标中只贡献秩，且 \(\widehat A(TX)=1\)。于是

$$
\operatorname{ind}_{\mathbb C}D^+=\int_X\operatorname{ch}_2(E^{(\epsilon)})=3,\qquad
(\dim\ker D^+,\dim\ker D^-)=(3,0).
$$

任一已固定的这种光滑不可约联络还有对扭转一致的正非零谱隙。局部线性改变平坦参数给 Dirac 算子加有界零阶项。谱投影连续，核维数在整个紧扭转环面恒为三，故局部的非零谱隙可由有限覆盖取正下界。该证明给定性存在，尚未给可用于阈值的数值。[Atiyah–Singer 指标定理](https://doi.org/10.2307/1970715) · [同一手征约定与七权](ch39-native-nonabelian-instanton-three-modes.md#4-两手征核应力和味稳定子)

经典周期 Nahm 变换的适用条件是无平坦直因子。上述消失使所有平坦扭转的核组成光滑向量丛，正交投影联络在对偶环面上仍自对偶。若原秩为 \(r\)、物理 \(\int\operatorname{ch}_2=k>0\) 且 \(c_1=0\)，族指标给对偶秩 \(k\)、第一陈类零、物理 \(\int\operatorname{ch}_2=r\)。取对偶坐标按原余格基定向，Poincaré 线的四次方顶项除以 \(4!\) 给正号，因为将交替的四个 \(dx_i,dz_i\) 重排需要六次换位。对偶的平坦行列式若需指定平行平凡化，可再取根消掉。故本例的 \((r,k)=(5,3)\) 变成对偶度量上的 \((3,5)\)，原环面上的 \((3,3)\) 另见第 4 节。

若 \(k=1\)，无平坦直因子的同类输入会变成 \(c_1=0\) 的线，线的 \(\operatorname{ch}_2=c_1^2/2=0\)，与对偶读数 \(r>0\) 矛盾。在 \(G_0\) 上，这也排除可约的总荷一解。按酉和乐不可约分块，每个块的 \(c_1=0\) 如第 1 节。所有非平坦块的荷都是正整数，平坦块荷为零。总荷一迫使某个非平坦不可约块自身为荷一，仍受上述矛盾约束。扭边界和非紧环面有各自的变换前提。[Braam–van Baal](https://doi.org/10.1007/BF01257416) · [van Baal，周期 Nahm 变换第 2 节](https://arxiv.org/pdf/hep-th/9512223v2) · [无平坦直因子条件与 Dirac 公式](https://arxiv.org/pdf/hep-th/9811112v1#page=3)

## 4. 原度量上的秩三块与两条平坦线

现有荷三 \(SU(3)\) 证书先在同度量和复结构的三重商 \(Y=\mathbb R^4/((\tfrac13\mathbb Z)\oplus\mathbb Z^3)\) 构造。第 1 节的 \(h\) 在 \(Y\) 仍为整正 \((1,1)\) 类，实际的 \([\omega]\) 仍位于一般斜率室内。在 \(dy_1=3dx_1\) 的整坐标中取 \(a=dy_1\wedge dy_2\)，向量 \(v_Y=(3,a,-1)\) 本原、平方为 \(6\)，且 \(a\) 的原始性排除线丛例外。按第 2 节的稳定丛定理与室论证取一个 \(V_Y\) 及其光滑 Hermitian–Einstein 联络。拉回到 \(X_-\) 有 \(c_1=3\alpha\)、顶次陈特征 \(-3\)。给一条 \(c_1=\alpha\) 的酉线 \(M\) 选联络，使其三次张量恰为拉回的行列式联络。可从任意酉联络出发，把两个三次联络的差除以三再加回。由 \(\alpha^2=0\)，\(E_3=p^*V_Y\otimes M^{-1}\) 有行列式平行平凡化，顶次陈特征仍为 \(-3\)。去迹曲率在复取向反自对偶。

若拉回去迹后 \(E_3\) 可约，酉秩三至少有一条平行线。每条平行线由第 1 节平坦。两条不同的平行线会张成平坦二平面，行列式平凡又迫使余线平坦，违背荷三。所以若可约，平行线恰有一条。张量回 \(M\) 后，商覆盖的变换必须保持 \(p^*V_Y\) 的这条唯一平行线，它会下降到稳定的 \(V_Y\)，矛盾。故 \(E_3\) 不可约。其物理手征核仍由第 3 节给出。这里用本原向量 \(v_Y\) 构造，最终向量 \((3,0,-3)\) 为非本原。[秩三覆盖与不可约性证明](ch39-native-nonabelian-instanton-three-modes.md#3-三重覆盖把本原输入变成荷三的-su3-丛)

可取 \(E_3\oplus\mathcal F_\rho\oplus\mathcal F_{-\rho}\) 作为秩五替代，行列式与荷保持，且仍是普通作用的自对偶极小。给定 \(s,\chi,q,\epsilon\)，设 \(m\) 为 \(\pm\rho\) 两条旁观线中满足 \(s+q\chi\pm\epsilon\rho=0\) 于 \(\widehat X\) 的条数。平坦线的每一手征在有效角色为零时恰有两根平行旋量，否则为零。因此全丛的核为

$$
(\dim\ker D^+,\dim\ker D^-)=(3+2m,\,2m).
$$

对任一带荷权，乘 \(q\ne0\) 在 \(\widehat X\) 上满射，所以任意固定的旁观线总有会产生配对零模的扭转。取 \(\rho=e^1/3\)，两条抵消条件互斥，每个给定 \(s,q,\epsilon\) 的例外集有 \(2|q|^4\) 点。此例若只使用原短线方向的外供扭转 \(\chi=t(e^3-e^4)\)，则 \(s_1\pm1/3\) 到整数的距离至少 \(1/6\)，所有荷和自旋都给 \(m=0\)。在该子环面内，两条平坦旁观线各有 \(|D|\) 下界 \(2\pi/6\)，因为 \(G_0^{-1}=I+J\succeq I\) 且周期取一。在整个扭转环面上平坦块的谱隙可闭合，完整分裂丛也失去通常光滑 Nahm 核丛的前提。

## 5. 普通作用的稳定范围与超荷来源

用反厄米曲率与基本表示内积 \(\langle U,V\rangle=-\operatorname{tr}(UV)\)，约定 \(S_{\rm YM}=g^{-2}\int_X-\operatorname{tr}(F\wedge *F)\) 且 \(g^2>0\)。若 \(k=\int_X\operatorname{ch}_2>0\)，固定拓扑型下

$$
S_{\rm YM}=\frac{8\pi^2 k}{g^2}+\frac{2}{g^2}\|F^-\|^2.
$$

因此自对偶场的 Hessian 沿任一光滑联络变分 \(a\) 为 \(4g^{-2}\|(d_Aa)^-\|^2\ge 0\)，允许规范和模空间零方向。这是普通欧氏作用下的局部二次结论和全局能量界。自对偶曲率配合 Bianchi 恒等式给 Yang–Mills 方程。每个实曲率分量满足 \(f_{\mu\rho}f_\nu{}^\rho=\tfrac14 G_{\mu\nu}f_{\rho\sigma}f^{\rho\sigma}\)，故标准迹的应力逐点为零，即便总作用严格为正。

旧超荷构造用磁短线 \(L_u\) 及其 \(u=e^{12}\) 曲率。补边 \(d=E_3-E_4\) 在磁零格内，\(\ell=d^\flat=e^3-e^4\)，\(P=d\otimes\ell\) 为整环面自同态。其平坦拉回 \(P^*L_u\) 的闭路和乐由 \({\rm Hol}_{L_u}(d)\) 给出，原双钟得到角色 \((x-y)\ell\)，在 \(x-y\notin\mathbb Z\) 时非平凡。不可约秩五联络无平行线，秩三加平坦线的版本也无这种非零磁曲率平行线。原 \(P\) 仍由几何定义，原短线输运缺失。可以外供同一角色，或用独立标定的平坦线输运提供该角色。上述 \(\pm e^1/3\) 旁观线沿 \(d\) 的和乐为一，本身供不出原相位。行列式平行平凡化也只给平凡字符。[原短线、整环面自同态与超荷嵌入](ch39-hypercharge-from-native-short-flavor-line.md#由同一味联络取闭路)

若把阿贝尔分裂作为额外条件，改变度量是一个可检验的单项放宽。例如在原周期格取 \(G_\square=H\oplus H\)，\(H=\bigl(\begin{smallmatrix}2&1\\1&2\end{smallmatrix}\bigr)\)，其行列式为 \(9\)。三个整自对偶线通量 \(f_1=e^{13}-e^{24}\)、\(f_2=e^{14}+e^{23}+e^{24}\)、\(f_3=-f_1-f_2\) 各有 \(\int f_i^2/2=1\)。赋予各线曲率 \(-2\pi i f_i\)，取第三条线为前两条张量积的对偶，另加一对对偶平坦线，就得到行列式平行平凡的荷三秩五例。每条非零曲率线在任意平坦扭转下无平行截面，按上述公式各贡献 \((1,0)\)，平坦线按有效角色给配对。更一般地，任何同号自对偶的整线分拆中，每条非零曲率线贡献至少一单位整数荷。因此荷三、秩五的全阿贝尔同手征解至少留两条平坦线，也无法对整张超荷扭转环面在所有带荷权上保持精确三重核。

原四问仍开放。此处取得的是固定欧氏连续模型的荷三全扭转手征核与普通作用极小。共同主联络的荷选择、相互作用格点外尔测度、规范阈值和电弱标尺、味混合及质子算符、洛伦兹引力和真空标定仍待各自的动态推导。[《量子计算的几何直觉》§33.9](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [《Omega 统一》第十五章](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md)

## 复算

在 replay 目录运行 Python 标准库脚本。它核对七份固定输入的 SHA-256，复用外代数与秩三覆盖证书，以精确有理数检查 Hodge 星、超荷拉回、陈数符号、Nahm 顶项方向、旁观线角色反例和平方行列式下的整自对偶见证。光滑存在与谱计数由上面的文献定理及解析推导给出。[复算脚本](ch39-rank-five-self-dual-stable-replacement.py) · [固定外代数证书](https://github.com/the-omega-institute/trureturing-experiments/blob/230bdac434e472ee53883b3248662a42b920140e/experiments/ch39-omega-research/replay/ch39-three-family-cartan-native-metric-discriminant.py)

~~~sh
python3 -B ch39-rank-five-self-dual-stable-replacement.py
~~~

实际用 Python 3.12.13 运行，退出码为 0，标准错误为空，标准输出为 1114 字节。含末尾换行的标准输出 SHA-256 为 \( \texttt{76f40b1a6503125a8aaf54cef85931e813947e40254f44c7da721aa16ac4040e} \)。
