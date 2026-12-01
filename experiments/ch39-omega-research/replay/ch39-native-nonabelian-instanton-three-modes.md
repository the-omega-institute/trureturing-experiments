# 原五步平坦四环面上的不可约味瞬子与三个手征零模

在 \(X=\mathbb R^4/\mathbb Z^4\) 上固定物理取向 \(dx_1\wedge dx_2\wedge dx_3\wedge dx_4\) 和协变度量 \(G=I_4-J_4/5\)，其中 \(J_4\) 是全一矩阵。存在光滑不可约的 \(SU(3)_F\) 联络 \(A\)，满足 \(F_A=*_{\rm phys}F_A\)，且在物理取向下 \(\int_X\operatorname{ch}_2(E)=3\)、\(\int_X c_2(E)=-3\)。用平凡标准模型联络时，同一个 \(A\) 使七个逐色或无色权的连续扭曲 Dirac 算子，在全部 16 种自旋结构上各有 \((\dim_{\mathbb C}\ker D^+,\dim_{\mathbb C}\ker D^-)=(3,0)\)。联络在标准基本表示迹动能下的应力逐点为零。下文用阿贝尔曲面上的稳定向量丛和精确三重覆盖证明存在性。

## 1. 反向取向下的精确 Kähler 结构

记 \(X_-\) 为反向取向的 \(X\)，格和度量照旧。记 \(e^{ij}=dx_i\wedge dx_j\)，在二形式的基 \((12,13,14,23,24,34)\) 中，以 \(B\) 表示物理取向的楔积配对矩阵。由 \(G^{-1}=I_4+J_4\)、\(\det G=1/5\)，得到

\[
S=\sqrt5\,*_{\rm phys}=B\,\bigwedge\nolimits^2G^{-1}\in M_6(\mathbb Z),
\qquad S^2=5I_6,\qquad *_{-}=-*_{\rm phys}.
\]

因此任一 Hodge 特征空间的有理部分都是零。这里用平移不变形式表示平坦环面上的调和上同调类。有理性相对于周期格定义，在有限指数换格后等价。取

\[
\alpha=e^{12},\qquad \beta=S\alpha=e^{13}-e^{14}+e^{23}-e^{24}+3e^{34},
\qquad w=\alpha-\beta/\sqrt5 .
\]

有 \(S\beta=5\alpha\)，所以 \(w\) 是 \(X_-\) 的自对偶形式。两形式的 \(G\) 范数平方分别为 \(3,15\)，内积为零，故 \(|w|_G^2=6\)。反向定向正交余标架中，任一范数平方为 \(2\) 的自对偶二形式都是某个相容正交复结构的 Kähler 形式。令 \(\omega=w/\sqrt3\)，所得复结构 \(I\) 恒定，因而可积并可下降到任意平移晶格。其复取向为反向取向，\(\omega\) 的度量恰为 \(G\)。在 Kähler 曲面上，实 \((1,1)\) 二形式分解为 \(\mathbb R\omega\oplus\Lambda^-_-\)。所以 \(\alpha,\beta\) 都是 \((1,1)\) 形式，它们分别是 \(w\) 与反自对偶形式 \(\alpha+\beta/\sqrt5\) 的线性组合。

令

\[
Y=\mathbb R^4/((\tfrac13\mathbb Z)\oplus\mathbb Z^3),\qquad
p:X_-\longrightarrow Y,\qquad y=(3x_1,x_2,x_3,x_4).
\]

给 \(Y\) 同一个恒定 \(I\)、度量和反向取向。\(p\) 是三重正则全纯局部等距覆盖。下文把两环面上的恒定形式都写成 \(dx_i\) 坐标，只有 \(dy_i\) 是 \(Y\) 的整余切基。令 \(h=3(\alpha-\beta)\)。它是 \(Y\) 上的整 \((1,1)\) 类。在 \(X_-\) 上有 \(\alpha^2=\beta^2=0\)、\(\alpha\cdot\beta=-3\)，因此 \(h^2=54\)、\(h\cdot\omega=9(1+1/\sqrt5)/\sqrt3>0\)。在 \(Y\) 上两个配对各除以三。作为恒定实 \((1,1)\) 形式，\(h\) 相对 \(\omega\) 的两个厄米特征值的积、和都为正，所以 \(h\) 正定。它给出两环面上的极化，故二者都是阿贝尔曲面。特别地，实际的 \([\omega]\) 落在实丰沛锥内。的确，\(3\alpha,3\beta\) 都是整 \((1,1)\) 类，由 Lefschetz \((1,1)\) 定理属于 \({\rm NS}\)，而 \([\omega]\) 是其张成空间中的 Kähler 类。这里用到射影性以构造稳定丛，Hermitian–Einstein 方程将用原来的 \(\omega\) 求解。

## 2. 在实际极化下取得光滑稳定丛

对 \(Z=X_-\) 或 \(Y\)，任一有理 \((1,1)\) 类 \(\xi\) 若满足 \(\xi\cdot[\omega]=0\)，其恒定代表就是 \(*_-\) 的 \(-1\) 特征向量，因而 \(\xi=0\)。对固定秩和陈类，斜率稳定性的墙在实丰沛锥内局部有限，墙的方程为 \(\xi\cdot H=0\)，其中 \(\xi\) 是非零有理 \((1,1)\) 类。Greb–Toma 的期刊版定理 6.6 在曲面上直接作用于实丰沛类，因为 \(H^{\dim Z-1}=H\)。故可在 \([\omega]\) 所在开室选取一般有理丰沛类，把它乘正整数得到整丰沛极化 \(H\)。乘正整数保持斜率稳定性。若子层的第一陈类除以秩与整丛相同，则二者的斜率在整个锥上相等，因而这种等式无需另设墙。第 3 节给出的向量在 \(Y\) 上还排除了这种等式。[Greb–Toma，期刊版定理 6.6](https://doi.org/10.14231/ag-2017-003) · [预印本定理 6.7](https://arxiv.org/pdf/1303.2480)

Yoshioka 在 *Moduli spaces of stable sheaves on abelian surfaces* 的 Remark 4.4(i) 给出本处所需的存在性。设 \(v=(r,c_1,s)\) 本原，\(r\ge2\)，\(c_1\in{\rm NS}(Z)\)，\(v^2=c_1^2-2rs>0\)。对一般丰沛极化，相应模空间含斜率稳定的局部自由层，例外为 \(v=r\,v(L)-[\mathrm{pt}]\)，其中 \(L\) 是线丛。点类 \([\mathrm{pt}]\) 的积分为 \(1\)，而 \(s=\int_Z\operatorname{ch}_2\)，因为阿贝尔曲面的 Todd 类为 \(1\)。对下文两个本原向量，均先选同室的整 \(H\)，再把所得向量丛的斜率稳定性转到 \([\omega]\)。随后用 Uhlenbeck–Yau 的紧 Kähler 稳定丛定理得到光滑酉 Hermitian–Einstein 联络。若一真子丛由该联络平行保持，限制联络有相同斜率，与稳定性矛盾。[Yoshioka，Remark 4.4(i)，预印本第 20 页](https://arxiv.org/pdf/math/0009001v2#page=20) · [期刊版](https://doi.org/10.1007/s002080100255) · [Uhlenbeck–Yau](https://doi.org/10.1002/cpa.3160390714)

在复取向下，酉 Hermitian–Einstein 联络的曲率满足 \(F^{0,2}=0\) 和 \(i\Lambda_\omega F=\lambda\,{\rm Id}\)，故无迹部分 \(F^0=F-\tfrac1r\operatorname{tr}F\,{\rm Id}\) 是原度量上的本原 \((1,1)\) 形式，因而反自对偶。下面用行列式的单位酉根在全局上实现去迹。

## 3. 三重覆盖把本原输入变成荷三的 \(SU(3)\) 丛

在 \(Y\) 上取 \(a=dy_1\wedge dy_2=3\alpha\) 和 \(v_Y=(3,a,-1)\)。\(a\) 是原始整 \((1,1)\) 类，\(a^2=0\)，故 \(v_Y\) 本原且 \(v_Y^2=6\)。它的第一陈类也排除了 \(3\,v(L)-[\mathrm{pt}]\) 例外。对秩 \(k=1,2\) 的子层，若 \(c_1/k=a/3\)，则 \(3c_1=k a\)，与 \(a\) 原始矛盾。第 2 节因此给出具有这些陈类的 \(\omega\)-稳定向量丛 \(V\to Y\) 和不可约的 Hermitian–Einstein 联络。

拉回 \(X_-\) 后，\(c_1(p^*V)=3\alpha\)。取光滑酉线丛 \(M\) 使 \(c_1(M)=\alpha\)。由线丛分类有酉同构 \(M^{\otimes3}\cong \det(p^*V)\)。给 \(M\) 选取酉联络使三次张量联络恰为拉回的行列式联络。做法是从任意酉联络出发，把两个三次张量联络之差除以三后加到初始联络上。令 \(E=p^*V\otimes M^{-1}\) 并取张量联络 \(A\)，所得行列式具有指定平行平凡化。局部有

\[
F_A=p^*\left(F_V-\tfrac13\operatorname{tr}F_V\,{\rm Id}\right),\qquad
*_{-}F_A=-F_A .
\]

在 \(X_-\) 上的拓扑计算给出

\[
\begin{aligned}
c_1(E)&=3\alpha-3\alpha=0,\\
\int_{X_-}\operatorname{ch}_2(E)
  &=3\,(-1)+(3\alpha)\cdot(-\alpha)+\tfrac32\alpha^2=-3,\\
\int_{X_-}c_2(E)&=3 .
\end{aligned}
\]

推导使用覆盖次数三、\(\operatorname{ch}(W\otimes M^{-1})=\operatorname{ch}(W)e^{-\alpha}\) 和 \(\alpha^2=0\)。回到物理取向后，Hodge 星反号，两个顶次积分亦反号，得到自对偶以及 \((\int_X\operatorname{ch}_2,\int_X c_2)=(3,-3)\)。最终 Mukai 向量是非本原的 \((3,0,-3)\)。存在性定理应用在商环面上的本原向量 \(v_Y\)。

### 拉回后仍不可约

若 \(E\) 可约，由秩三和酉性，存在平行线 \(L\subset E\)。其曲率自 \(F_A\) 限制而来，是闭的反自对偶二形式，因而调和，且给出 \(c_1(L)\) 的实代表。原星算子的反向反自对偶空间没有非零有理向量，又因 \(H^2(X,\mathbb Z)\) 无挠，故 \(c_1(L)=0\)、曲率为零。若有两条不同的平行线，它们张成一个平行的平坦二平面。其正交补线也平坦，因为 \(\operatorname{tr}F_A=0\)。这会令 \(F_A=0\)，与 \(\int_{X_-}c_2(E)=3\) 矛盾。因此若可约，平行线恰有一条。

张量 \(M\) 给出 \(p^*V\) 和 \(E\) 的平行子丛之间的双射。覆盖变换自然作用在 \(p^*V\) 并保持拉回联络，因而保持这条唯一的平行线。该线随覆盖下降到 \(V\) 上，违背 \(V\) 的 \(\omega\)-稳定性。故 \(A\) 不可约。其曲率也不能协变常数。否则在全局平行基 \(dx_i\) 中，每个曲率系数都是平行自同态，按 Schur 引理为标量。各系数的迹为零，故曲率会消失，与 \(c_2\) 的取值矛盾。

## 4. 两手征核、应力和味稳定子

在物理取向下沿用第 39 章的 Dirac 手征，\(D^+:S^+\otimes E\to S^-\otimes E\)，\(D^-=(D^+)^*\)。自对偶二形式的 Clifford 作用在 \(S^-\) 上为零。度量平坦，任一自旋结构的自旋联络也平坦，所以扭曲 Lichnerowicz–Weitzenböck 公式给出 \(D^+D^-=\nabla^*\nabla\) 于 \(S^-\otimes E\)。闭环面上 \(D^-\) 的核因此恰由平行截面组成。每种自旋结构相对周期自旋结构的改变都是一个平坦符号字符 \(\epsilon:\mathbb Z^4\to\{\pm1\}\)，在 \(S^-\) 的两根平坦旋量上同为标量。平行截面的每个非零分量都会在 \(E\) 的纤维中给出一条受和乐保持的线，故核为零。额外张量平坦酉线也只乘标量字符。同样的论证适用于 \(E^\vee\)，对偶联络自对偶且不可约。这个消失论证适用于任一满足本报告条件的不可约联络。[先验证书的 Clifford 手征约定](ch39-su3-cartan-exact-three-chiral-gravity.md#3-两个手征核及七权)

平坦环面 \(\widehat A(TX)=1\)，平坦扭转的有理陈特征为秩。由于 \(\operatorname{ch}_2(E^\vee)=\operatorname{ch}_2(E)\)，两个味表示的 \(\operatorname{ind}_{\mathbb C}D^+\) 均为 \(3\)。于是一个权，无论用基本还是对偶味表示，都给 \((3,0)\)。七权按 \(Q_+,Q_-,L_+,L_-,u^c,d^c,e^c\) 排列，夸克逐色计。计入颜色并合并弱双重态后，五个完整表示 \(Q,L,u^c,d^c,e^c\) 的正手征维数依次为 \((18,6,9,9,3)\)。[Atiyah–Singer 指标定理](https://doi.org/10.2307/1970715) · [七权约定](ch39-parallel-em-flavor-seven-weight-image.md)

标准动能用 \(\langle U,V\rangle=-\operatorname{tr}_{\mathbb C^3}(UV)\)。在此内积的正交规范基中，每个实曲率分量都是自对偶二形式 \(f\)。四维恒等式 \(f_{\mu\rho}f_\nu{}^\rho=\tfrac14 G_{\mu\nu}f_{\rho\sigma}f^{\rho\sigma}\) 逐分量消去 Yang–Mills 应力。Bianchi 恒等式和自对偶性又给 \(d_A *_G F_A=0\)。配上 \(G\) 的零 Ricci 曲率、\(\Lambda=0\)、SM 场强为零，得到经典无源欧氏 Einstein–Yang–Mills 解，费米子取作谱探针。非零拓扑荷与零局部应力相容，Yang–Mills 作用为正。

味规范群内的联络稳定子是和乐的中心化子。基本表示不可约，Schur 引理给出酉中心化子为标量，行列式一再限制为 \(\mu_3=\{\zeta I_3:\zeta^3=1\}\)。它在基本和对偶的三维核上分别以 \(\zeta\) 和 \(\zeta^{-1}\) 作标量作用。零模的三重数给出复向量空间的维数，尚需要模型来指定代基、Yukawa 耦合及量子味规范反常的处理。

## 5. 独立的可约 \(SU(2)\) 块见证

直接在 \(X_-\) 上取 \(v_2=(2,0,-3)\)。这是本原向量，\(v_2^2=12\)。若它等于 \(2v(L)-[\mathrm{pt}]\)，第一陈类会迫使 \(c_1(L)=0\)，继而顶次项应为 \(-1\)。因此第 2 节给出光滑秩二稳定丛及原 \(\omega\) 上的 Hermitian–Einstein 联络。拓扑行列式平凡，按第 3 节的酉开根将其行列式联络平凡化，得到光滑不可约 \(SU(2)\) 联络 \(A_2\)。曲率在物理取向下自对偶，且 \(\int_{X_-}c_2=3\)。平直四环面上的 \(SU(2)\) 高荷瞬子已有文献先例。Ford、Pawlowski、Tok、Wipf 的论文引言与 van Baal 的综述把荷 \(k>1\) 的存在归于 Taubes。此处的指定晶格和秩二稳定丛直接满足第 1–2 节的假设。所核文献给出高荷存在背景，下面另行推导平坦线修饰与七权全自旋核。[Ford 等，引言](https://doi.org/10.1016/S0550-3213(00)00704-5) · [van Baal 综述，第 1 节](https://arxiv.org/pdf/hep-th/9512223v2) · [Taubes 原文书目](https://doi.org/10.4310/jdg/1214438690)

取平坦酉线 \(P\) 的字符 \(\rho(m)=\exp(2\pi i m_1/5)\)，则

\[
(E_2\otimes P)\oplus P^{-2},\qquad
(A_2\otimes\nabla_P)\oplus\nabla_{P^{-2}}
\]

有平行平凡化的行列式、自对偶曲率和相同的 \(c_2\)。秩二块及其对偶的反手征核仍由不可约性排空，正手征维数由指标定理为三。旁观平坦线 \(P^{-2}\) 及其对偶的字符在第一周期分别为 \(\exp(\mp4\pi i/5)\)，均无法由任一自旋符号抵消。平坦 Weitzenböck 公式于是排空这条线的两个手征。一般条件是旁观线字符 \(\chi\) 满足 \(\chi^2\ne1\)，并配以满足行列式约束的秩二平坦修饰。若用上述 \(\rho\) 参数，则条件为 \(\rho^4\ne1\)。例如 \(P\) 平凡时，周期自旋结构会给旁观线各两个正、负手征零模，完整核变为 \((5,2)\)。可约联络的 \(SU(3)\) 稳定子是 \(\{\operatorname{diag}(t I_2,t^{-2}):t\in U(1)\}\)。这一块见证有相同的七权核，保留一条平行线和连续味稳定子。

## 6. 既有障碍的适用范围与复算

在平凡平坦背景上，\(b^+(X_-)=3\)，ASD 变形复形的障碍空间是 \(\mathfrak{su}(3)\)-值的自对偶调和二形式，实维 \(24\)。该背景还保留整个 \(SU(3)\) 稳定子。要求无障碍和不可约背景的拼接定理因此没有满足前提。普通 Nahm 变换在闭平坦四环面上要求无平坦直因子，以保证所有平坦扭转的相反手征核消失。它交换秩与荷，保持本题的 \((3,3)\) 参数对，所以这里的存在性由稳定丛构造给出。[Braam–van Baal](https://doi.org/10.1007/BF01257416) · [van Baal 对无平坦直因子的说明](https://arxiv.org/pdf/hep-th/9811112v1)

固定提交 \(\texttt{230bdac43}\) 的分类覆盖全局分裂的三条味线、齐次整通量与正定约化 Cartan 动能。其 20 组磁通的线指标为 \((0,0,3)\) 的置换，在固定基下零应力要求 \(K_{11}=5K_{22}\)，标准迹不满足，允许的约化动能相对于迹的最小条件数为 \((31+4\sqrt{31})/(31-4\sqrt{31})\approx6.10\)。本例在同一度量和完整 \(SU(3)_F\) 标准迹下由自对偶性消应力。三重数属于不可约丛的 Dirac 核，因而没有那三条全局平行味线的逐线指标。对照的可约二加一分拆同样越过三条平行线的假设。[固定提交](https://github.com/the-omega-institute/trureturing-experiments/commit/230bdac434e472ee53883b3248662a42b920140e) · [该提交的通量和动能证书](https://github.com/the-omega-institute/trureturing-experiments/blob/230bdac434e472ee53883b3248662a42b920140e/experiments/ch39-omega-research/replay/ch39-native-three-flavor-flux-orbits-kinetic-gap.md)

本报告计算四维紧欧氏连续模型中的谱。原第 39 章的四问保持开放，其中第二问仍需从同一主联络选出三代及推出相互作用外尔测度。第 4 节的零经典应力也没有提供洛伦兹自旋二或微正暗能量的推导。这里的荷三是构造输入。构造保证存在性，尚没有给出局部规范势的闭式表达或定量的非零 Dirac 谱隙。由于闭环面上 Dirac 算子有紧预解式，每一选定背景、表示和自旋结构的非零谱与零有正距离。[第 39 章 §33.9](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [《Omega 统一》第十五章第二问](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q2-interacting-chiral-lattice)

在 replay 目录运行下列命令。标准库脚本复用固定提交的有理外代数证书，核对原 Gram、Hodge 星、两类楔积、商格的整数性与次数、Mukai 平方、顶次陈数、自旋字符和七权乘数。斜率稳定丛及联络的存在来自引用的定理。不可约性、两个核和应力由上面的解析论证得出。[复算程序](ch39-native-nonabelian-instanton-three-modes.py) · [固定外代数证书](https://github.com/the-omega-institute/trureturing-experiments/blob/230bdac434e472ee53883b3248662a42b920140e/experiments/ch39-omega-research/replay/ch39-three-family-cartan-native-metric-discriminant.py)

~~~sh
python3 -B ch39-native-nonabelian-instanton-three-modes.py
~~~

Python 3.12.13 的两次复算均退出 \(0\)，标准错误为空，543 字节的标准输出逐字节一致。含末尾换行的标准输出 SHA-256 为 \(\texttt{7d3da47f14415ae4c50f74a9cfb012eecf1e874151c335806cd6c0687d5b724e}\)。
