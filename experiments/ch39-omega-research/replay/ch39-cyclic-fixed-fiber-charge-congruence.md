# 原生五步四环面的固定纤维共轭类决定荷的模五余数

设 \(X=\mathbb R^4/\mathbb Z^4\) 为原生标记四环面，\(R\) 为五步轮换。用五芒星极化 \(f\) 确定复取向，记 \(k(E)=\langle c_2(E),[X]_{\rm cx}\rangle\)。对**任意光滑 \(C_5\) 等变 \(SU(2)\) 丛**，设提升在五个固定点 \(p_j\) 的纤维权为 \(\{a_j,-a_j\}\)。则
\[
k(E)\equiv -\frac{1}{3}\sum_{j=0}^4 a_j^2\pmod 5 .
\]
分母是复切权 \(1,3\) 的乘积，逆在 \(\mathbb F_5\) 中取。每个有标记的五点共轭类元组都可实现，且该元组的全部光滑拓扑荷恰为这个余类。

取 \(L\) 为五芒星主极化的唯一 \(R\) 不变对称线丛。若五点共轭类逐点等于 \(L_\chi\oplus L_\chi^{-1}\) 的共轭类，其中 \(\chi\) 为任意一个全局字符，则 \(k\equiv -f^2\equiv3\bmod5\)。这一扇区的最小正荷为三。按实际零点构造的稳定自由轨道 Serre 丛在同一个字符归一化下实现三荷。独立的非约化四阶喷射实现荷二，它在原点的纤维类与该归一化的三荷例不同。固定几何与手征约定沿用共振模型和先前瞬子证书。 [固定共振源文][source] · [固定共振复算][source-py] · [先前瞬子证书][previous] · [约化 Serre 对的原最小性][reduced]

## 1. 标记、作用与取向

取 \(v_i=e_i\)（\(1\le i\le4\)）、\(v_5=-\sum_{i=1}^4e_i\)，且 \(Rv_i=v_{i+1}\)，下标模五。度量 \(G_0=I_4-\mathbf1\mathbf1^{\mathsf T}/5\)。\(f=(0,1,-1,0,1,0)\) 按 \(12,13,14,23,24,34\) 排列，满足 \(f(v_i,v_{i+2})=1\) 和 \(f(v_i,v_{i+1})=0\)。原物理取向是标记正向，\(\operatorname{Pf}_{\rm phys}(f)=-1\)。用 \(f\) 的反向自对偶分量定原度量的 Kähler 形式，所得复取向与物理取向相反，故 \(f^2=\langle f\smile f,[X]_{\rm cx}\rangle=2\)。因 \(\det E\) 等变平凡，\(\operatorname{ch}_2(E)=-c_2(E)\)，于是 \(\int_{\rm phys}\operatorname{ch}_2(E)=k(E)\)。 [原度量、复结构与手征约定][orbit] · [先前瞬子证书][previous]

令 \(\zeta=e^{2\pi i/5}\)。权 \(a\) 表示 \(R\) 在固定纤维上直接作用为 \(\zeta^a\)，截面作用则用逆底映射。对 \(u_b=\sum_{i=1}^5\zeta^{-ib}v_i\)，有 \(Ru_b=\zeta^bu_b\) 和 \(f(u_b,\overline u_b)=10i\sin(4\pi b/5)\)。复结构使 \(f\) 正定，故选取正虚部的两条复切特征线，权为 \(1,3\)，自然典范线 \(K_X\) 的直接纤维权为 \(-(1+3)\equiv1\)。取 \(x=(-4,-3,-2,-1)/5\)。由于 \((R-I)x=e_1\) 且 \(\det(R^m-I)=5\)（\(1\le m\le4\)），五个固定点为 \(p_j=jx\bmod\mathbb Z^4\)，其余点轨道长度为五。固定点的平移复坐标给出相同切作用。 \(SU(2)\) 共轭类由 \(a\) 到符号确定。 [固定点与切权推导](ch39-cyclic-serre-family-characters-and-ckm.md#1-固定输入和角色约定)

## 2. 等变切除

设 \(E_0,E_1\) 的五点纤维共轭类逐点相同。在每个 \(p_j\) 取一个小不变球 \(B_j\)，各球及其稍大的不变邻域互不相交。先对两个丛各取一个 \(SU(2)\) 联络，再对群作用取平均。由球心向外作径向平行搬运，得到从 \(B_j\times(E_i)_{p_j}\) 到球上丛的等变 \(SU(2)\) 平凡化，群在第二因子始终按球心的表示作用。固定点的一个 \(SU(2)\) 交织同构在此框中恒定，故给出整个邻域的等变同构。用不变截断函数把两个联络在小球及边界的双侧领圈内都改为各自径向框中的平凡联络。联络空间的仿射性保证过渡区仍为光滑等变 \(SU(2)\) 联络。两者在领圈中由恒定交织同构匹配，球内二阶 Chern 形式为零。

令 \(M=X\setminus\bigcup_j\operatorname{int}B_j\)。把 \(M\) 与反向的第二份 \(-M\) 沿边界恒等粘合，利用领圈取得闭有向光滑四流形 \(D\)。边界恒等在这两份诱导的边界取向之间反向。用刚才的领圈同构把 \(E_1|_M\) 与 \(E_0|_{-M}\) 及其联络粘成等变丛 \(\widehat E\)。\(C_5\) 在 \(D\) 上作用自由、保向，故 \(D\to D/C_5\) 是五重有向覆盖，且 \(\widehat E\) 连同联络从商上的 \(SU(2)\) 丛 \(\bar E\) 拉回。用 Chern–Weil 形式和两份补集的相对取向得到
\[
k(E_1)-k(E_0)
 =\int_M c_2(\nabla_1)-\int_M c_2(\nabla_0)
 =\langle c_2(\widehat E),[D]\rangle
 =5\langle c_2(\bar E),[D/C_5]\rangle .
\]
因此逐点固定共轭类足以确定荷模五。此切除论证适用于有相同定向底作用、孤立固定点且固定点外自由的光滑情形。球上比较只使用等变 \(SU(2)\) 结构。 [Chern–Weil 与特征类，Bott–Tu 第 IV 章](https://doi.org/10.1007/978-1-4757-3951-0)

## 3. 局部粘合给出公式与精确实现

在一个复切权为 \((w_1,w_2)\) 的球上，令内部丛是表示 \(\rho_a=\operatorname{diag}(\zeta^a,\zeta^{-a})\) 的乘积丛，外部丛取纤维作用平凡的乘积丛。若 \(a\neq0\)，取 \(m,n\in\{1,2,3,4\}\) 使 \(mw_1=a\)、\(nw_2=-a\)（模五），令
\[
F(z_1,z_2)=(z_1^m,z_2^n).
\]
它在边界处处非零，且 \(F(Rz)=\rho_a F(z)\)。令 \(h(z)\in SU(2)\) 的第一列为 \(F(z)/\|F(z)\|\)。任一单位向量 \((u,v)\) 唯一决定这样的矩阵，第二列为 \((-\overline v,\overline u)\)，所以 \(h(Rz)=\rho_a h(z)\)。以 \(h\) 将外框坐标送入内框坐标，沿领圈径向延拓，便得到光滑等变粘合。若 \(a=0\)，用恒等粘合与常值截面。

外部常值截面 \((1,0)\) 进入内框后是归一化的 \(F\)。在球内可用正标量乘 \(F\) 延拓，取球心附近的标量为一，故局部只在球心有零点。复秩二的最高 Chern 类等于底层实丛按复取向的 Euler 类。球心指数为 \(+mn\)，因为充分小且两个坐标均非零的复正则值有 \(mn\) 个原像，每个原像处复 Jacobian 非零，对应实 Jacobian 行列式为正。用这条截面计算 \(k\) 固定了粘合映射的方向和公式的符号。于是
\[
d(a)=mn\equiv-\frac{a^2}{w_1w_2}\pmod5,\qquad d(0)=0 .
\]
用三个共轭类代表 \(a=0,1,2\)，在本环面的 \((1,3)\) 权下，可分别取常值截面、\((z_1,z_2^3)\)、\((z_1^2,z_2)\)，所以局部**整数**指数为 \(0,3,2\)。在五球同时实施，得到参考丛的 \(k_0=\sum_j d(a_j)\)。与任意同纤维类的丛作第 2 节比较，得开头的公式。选反的纤维权或改用另一生成元，分子、分母在模五公式中给出同一结果。 [Euler 类与最高 Chern 类，Milnor–Stasheff，第 9、14 节](https://doi.org/10.1515/9781400881826)

取任意一个自由轨道，在其五点周围取互不相交且避开固定球的有向小球。选首球上的 \(SU(2)\) 框并用群作用传到其余四球。把原丛在五球内部换成乘积丛，沿首球边界以一个 \(S^3\to SU(2)\simeq S^3\) 的光滑映射重新粘合，另外四处用其等变搬运。映射以第一列标识 \(S^3\)，球边界用复取向诱导的外法向约定。按外框入内框的约定，第一次粘合的相对 \(c_2\) 等于该映射的有号度 \(b\)。可在单个球和反向的原球粘成的 \(S^4\) 上验证这一点，外部常值截面在内球边界变为第一列，延拓的零点指数之和即边界度。\(R\) 保向，故五处的改变同号，总改变量为 \(5b\)。\(\pi_3(S^3)\cong\mathbb Z\) 的每个度都有光滑代表，取 \(b=(k-k_0)/5\) 即精确实现任意允许的整数 \(k\)。

这一实现给出光滑等变丛，并可对联络取平均以得到等变联络。自对偶方程、全纯稳定性和不可约性需要另外证明。对原物理取向，平坦底上的连续味 Dirac 净指标为 \(k\)。实际三重正手征核由下述稳定见证实现，其中负手征核按原证明消失。 [连续手征与固定度量的稳定构造][orbit] · [Atiyah–Singer 指标定理](https://doi.org/10.2307/1970715)

## 4. 五芒星主线丛与两种独立荷见证

把 \(L\) 的初始提升归一为原点权零。其对称 Appell–Humbert 半角色在四个标记基向量上均取 \(-1\)。这是因为 \(R\) 要求五个循环向量同号，且 \(v_5=-\sum_{i=1}^4v_i\) 的半角色由交叉项 \(\sum_{i<j}f(e_i,e_j)=1\) 决定。覆盖空间上的提升在纤维坐标中为恒等。\(p_j\) 的提升 \(jx\) 被送到 \(jx+je_1\)，回到原框须除以该格移的酉乘子。由 \(f(x,e_1)=1/5\)，直接纤维角色是
\[
(-1)^j e^{\pi i j^2/5}=\zeta^{3j^2},\qquad
(w_0,\ldots,w_4)=(0,3,2,2,3).
\]
取 \(\chi(R)=\zeta^r\)，上下两条线用逆提升，纤维权为 \(\{\pm(w_j+r)\}\)。\(L_\chi\oplus L_\chi^{-1}\) 的总 Chern 类直接给出 \(k=-f^2=-2\)，所以切除已给出目标同余。用新公式独立核对，\(\sum_j(3j^2+r)^2\equiv1\) 对全部五种 \(r\) 成立，乘 \(-3^{-1}\) 得 \(3\)。下表以 \(0,1,2\) 代表相应无序权对，点顺序固定为 \(p_0,\dots,p_4\)。 [半角色公式](ch39-cyclic-serre-family-characters-and-ckm.md#2-主极化与固定平坦线的精确迹) · [Appell–Humbert，Birkenhake–Lange 第 2 章](https://doi.org/10.1007/978-3-662-06307-1)

| 全局字符指数 \(r\) | 五点共轭类代表 | 局部粘合参考荷 \(k_0\) | 复 \(c_2\) 模五 |
| ---: | --- | ---: | ---: |
| 0 | \((0,2,2,2,2)\) | 8 | 3 |
| 1 | \((1,1,2,2,1)\) | 13 | 3 |
| 2 | \((2,0,1,1,0)\) | 8 | 3 |
| 3 | \((2,1,0,0,1)\) | 8 | 3 |
| 4 | \((1,2,1,1,2)\) | 13 | 3 |

**荷三实际零点见证。** 对首钟相位 \(t\) 的自由轨道 \(Z=\{t v_i\}\)，四点取值同构及实际极化斜率稳定性在原构造的好相位上成立。有限例外集的补集在实际正零点编号中有自然密度一，首枚实际零点也已有独立区间见证。局部自由列 \(0\to L^{-1}\to E\to L I_Z\to0\) 的荷为 \(5-f^2=3\)。其行列式平凡提升需固定端点线性化。原点归一的 \(H^0(L^2)\) 缺权 \(2\)，因为全纯 Lefschetz 分子在非单位元处是 \(\sum_j\zeta^{2w_j}\)，除以 \((1-\zeta^{-1})(1-\zeta^{-3})\) 得 \(-\zeta^2\)，其余非单位迹由共轭代入得到。单位元处维数为四。加上 \(K_X\) 的权 \(1\)，自由轨道的正则取值表示的余核缺口为 \(2+1=3\)，故对偶 Ext 线的初始权为 \(-3\)。给正端 \(L\) 加 \(r\)、给负端 \(L^{-1}\) 加 \(-r\)，Ext 线权变为 \(-3-2r\)。唯一不变选择是 \(r=1\)。各相位使用同一选择。\(\operatorname{Hom}(LI_Z,L^{-1})=H^0(L^{-2})=0\) 保证固定两端的提升满足群律，端点行列式平凡化跨有限集延拓。五个固定点均在 \(Z\) 外，故逐点的纤维正合列在有限群表示范畴中分裂，得 \(\{\pm(w_j+1)\}\)。参考荷为 \(13\)，与原扩张荷 \(3\) 差 \(10\)。稳定性和 Hermitian–Einstein 联络给出原取向的自对偶不可约见证，连续核为 \((3,0)\)。 [首枚实际零点见证][first] · [首枚区间复算][first-py] · [通用轨道与密度][orbit] · [Lefschetz 迹及端点字符](ch39-cyclic-serre-family-characters-and-ckm.md#3-行列式平凡的-serre-提升与上同调)

**荷二四阶喷射见证。** 独立见证在原点用理想 \((s,t^4)\)，底点坐标 \(t,s\) 的直接复切权为 \(1,3\)，零概形长度四。源文用拉回权 \(4\) 调整正端线，换为这里的直接权是 \(r=-4\equiv1\)。亦可由 socle \(t^3\) 重算。自然 \(K_X\) 权为 \(1\)，\(t^3\) 作为函数权为 \(-3\)，故不变单位残量要求 \(2r+1-3=0\)。在原点把扩张向剩余域取纤维，局部自由中间项与理想的两个极小生成元张量 \(L_\chi\) 的纤维相同，因二者都是二维且商映射诱导满射。生成元 \(s,t^4\) 的函数权为 \(-3,-4\)，故原点纤维权为 \(1-3,1-4\equiv3,2\)。其他四点仍按 \(w_j+1\) 取逆对。五点共轭类变为 \((2,1,2,2,1)\)，参考荷为 \(12\equiv2\)，与独立的长度计算 \(4-f^2=2\) 一致。它与表内 \(r=1\) 行只差原点，且与任一行均不相同。该见证本身有稳定不可约、自对偶的代表和连续核 \((2,0)\)。 [四阶喷射、稳定性及原取向][jet] · [四阶喷射精确复算][jet-py]

若五处味 \(SU(2)\) 提升具有同一共轭类 \(a\)，包括五处恒等，则 \(k\equiv -5a^2/3\equiv0\)。这也由与常纤维表示的平凡乘积丛切除比较得到。周期自旋结构下，\(R\) 本身的真正五阶自旋提升在固定点的两份半自旋 \(SU(2)\) 表示分别具有恒定权对 \(\{\pm1\}\)、\(\{\pm2\}\)。若味提升指定为其中一份恒定型，同样推出 \(k\equiv0\)。只指定底空间的自旋提升时，味丛的五点共轭类仍须单独给出。 [真正五阶自旋提升](ch39-cyclic-serre-family-characters-and-ckm.md#4-真自旋提升与物理手征)

## 5. 复算与原四问

本目录中的标准库程序校验 11 个本地输入的 SHA-256，复用现有的固定点、半角色和 Lefschetz 迹运算，以整数和有理数重算复切权、\(f^2\)、局部粘合的指数及两份 Serre 提升。它枚举全部 \(3^5=243\) 个有标记共轭类元组。按余数 \(0,1,2,3,4\) 计数分别为 \(53,45,50,50,45\)。对每个元组，它检查从 \(-10\) 到 \(15\) 中全部符合余同的目标荷，共 1268 项。构造给出整个整数余类，有限枚举检查局部指数与自由轨道改变量的算术。 [有限复算程序](ch39-cyclic-fixed-fiber-charge-congruence.py)

~~~sh
python3 -B ch39-cyclic-fixed-fiber-charge-congruence.py
~~~

在 Python 3.12.13 下实际运行退出 0，标准错误为空，含末尾换行的标准输出为 692 字节，SHA-256 为 `99b81f64556fc62fcc06c94ed263aff32f644817721417054cf3636241b387d5`。首枚零点区间证书（python-flint 0.9.0）、通用五轨道整数证书与四阶喷射整数证书也在本地实际运行，均退出 0 且标准错误为空。

| 复算 | stdout 字节数 | stdout SHA-256 |
| --- | ---: | --- |
| 首枚实际零点 | 1523 | `98318a84588f390b8a8edfb595bf74c092cb3b990dc1b2006a030c25d7cfdea4` |
| 通用五轨道 | 387 | `94f6e383187656666606b9355cf284d479f201393ce9a09545c7d8e693dc6239` |
| 四阶喷射 | 429 | `52212786c5fc9885143523b706ec64251f49b7318aee10cd1b38486aa89c8a5b` |

固定共振、先前瞬子、首枚零点及荷二原提交中的九份相关文件已同本地副本逐字节比较，全部相同。光滑粘合、Chern 数的比较及各个余类的无限整数实现由第 2–3 节的书面证明给出。

指定非均匀固定纤维类是本模型的物理输入。第二问仍需从同一主联络推出该选择，以及相互作用四维手征格点测度。按原书的第一性原理标准四问仍为 \(0/4\)。 [《量子计算的几何直觉》§33.9 四问][book] · [《Omega 统一》第 15 章第二问][omega]

[source]: https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md
[source-py]: https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py
[previous]: https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-native-nonabelian-instanton-three-modes.md
[orbit]: https://github.com/the-omega-institute/trureturing-experiments/blob/61933acbd859d5edd5fb3411b8776de20a74ffd0/experiments/ch39-omega-research/replay/ch39-cyclic-five-step-orbit-serre-index.md
[reduced]: https://github.com/the-omega-institute/trureturing-experiments/blob/61933acbd859d5edd5fb3411b8776de20a74ffd0/experiments/ch39-omega-research/replay/ch39-cyclic-serre-minimal-reduced-equivariant-charge.md
[first]: https://github.com/the-omega-institute/trureturing-experiments/blob/5e5fe96ffd5292d280f1565bbd733ba82b82b54f/experiments/ch39-omega-research/replay/ch39-cyclic-serre-explicit-first-zero-theta.md
[first-py]: https://github.com/the-omega-institute/trureturing-experiments/blob/5e5fe96ffd5292d280f1565bbd733ba82b82b54f/experiments/ch39-omega-research/replay/ch39-cyclic-serre-explicit-first-zero-theta.py
[jet]: https://github.com/the-omega-institute/trureturing-experiments/blob/61933acbd859d5edd5fb3411b8776de20a74ffd0/experiments/ch39-omega-research/replay/ch39-four-jet-weierstrass-cyclic-charge-two.md
[jet-py]: https://github.com/the-omega-institute/trureturing-experiments/blob/61933acbd859d5edd5fb3411b8776de20a74ffd0/experiments/ch39-omega-research/replay/ch39-four-jet-weierstrass-cyclic-charge-two.py
[book]: https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q2-interacting-chiral-lattice
