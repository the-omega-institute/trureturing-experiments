# 十九点球壳坐标三循环与重子三重性

把坐标三循环 \(R\) 作用在接地壳的三个素数带上，逐带取 \(\omega\) 本征线。这个秩三复投影在指定的自由 Wilson–overlap 核中给每个轻家族同一个几何荷。用同一壳的 \(E_{19}\) 轮廓写同站点乘顶角，源模型的 30 个重 Dirac 分量都有非零质量，锁定真空留下的 \(F\) 给 \(QQQL\) 相位 \(\omega^2\)。三条轻线的站点支撑却两两不交。均匀点乘及下述锁定插入只给一代非零轻 Yukawa，任何直接同站的双轻顶角在这个素数基中都没有代际非对角元。证据等级为指定有限模型内的书面证明、精确代数复算，以及所继承的有限零点外向区间证书。[自由核与零点窗口][free] · [点乘及荷证书](ch39-geometric-baryon-triality.json)

## 三条定向壳谱线

采用原图的 19 个站、135 条无向边及固定极点 \((17,17,17)\)。删去极点行列，保留全图度数，记所得中性实拉普拉斯为 \(L_0\)。按图源码的顺序把余下 18 站从 \(0\) 到 \(17\) 编号。取 \(R e_{(x,y,z)}=e_{(y,z,x)}\)、\(\omega=e^{2\pi i/3}\) 及
\[
 C_q=\tfrac13\sum_{k=0}^2\omega^{-qk}R^k,\qquad
 U=E_{11}\oplus E_{17}\oplus E_{19},\qquad
 P_\omega=C_1\sum_{p=11,17,19} Q_p ,
 \quad E_p=\ker(L_0-pI).
\]
\(Q_p\) 是中性谱投影。无重特征多项式
\[
 f(t)=(t-1)(t^2-28t+191)(t^3-41t^2+537t-2201)
             (t-11)(t-17)(t-19)
\]
给出 \(Q_p=f_p(L_0)/f_p(p)\)，其中 \(f_p=f/(t-p)\)。每个 \(Q_p\) 与 \(R\) 对易，逐带的 \((I,R,R^2)\) 迹精确为 \((3,0,0)\)。因此每带限制是 \(C_3\) 正则表示，\(C_qQ_p\) 是三个互相正交的秩一投影。\(P_\omega\) 是厄米幂等，秩三，\(RP_\omega=\omega P_\omega\)。三个带标签来自先前在 \(2^{23}\) 以下计重 \(17\,495\,678\) 枚实际正零点的 36 窗筛选。三窗由统一阈值 \(1\) 保留，读出 \(11,17,19\)。本次复算使用该区间产物，未用零点拟合顶角。[固定图源码][graph] · [36 窗复算][windows] · [原三带投影][free]

可直接生成所有轮廓。设 \(f_{p,q}\) 为下列向量，不预作归一。

| \(p\) | \(f_{p,q}\) |
|---|---|
| 11 | \(3C_q(e_0-e_2)\) |
| 17 | \(3C_q(e_9-e_{10})\) |
| 19 | \(q=0\) 时在 \(6,7,8\) 值为 \(-5\)，余处为 \(1\)。\(q=1,2\) 时取 \(3C_q e_6\) |

前两行各由两个不交的三循环组成，配对站上的振幅相反。在三个轻 \(\omega\) 轮廓中，前两条线各占六站，第三条占 \(6,7,8\)。这三组支撑不交，平方范数为 \(6,6,3\)。\(f_{19,1}\) 在 \(6,7,8\) 的值依次为 \(1,\omega^2,\omega\)，且 \(f_{19,2}=\overline{f_{19,1}}\)。[精确站点轮廓](ch39-geometric-baryon-triality.json)

交换头两个坐标的纯坐标反射 \(J\) 保持中性 \(L_0\)，满足 \(JRJ=R^{-1}\)，从而 \(JP_\omega J=P_{\bar\omega}\) 且两投影正交。选择 \(P_\omega\) 即选择 \(R\) 指定的取向及 \(\operatorname{Im}\omega>0\) 的特征线。中性实标量壳及 \(L_0\) 的谱函数保持反射，不能单独作此选择。原有向 Berry 数据提供一个已给定的取向结构。实际三循环逐边保持两个钟指数及 Berry 整数对，反射改变 270 条有向边中的 228 条 Berry 整数对。它仍不强制哪条特征线取正 Wilson 质量。[原有向运输及反射][oriented]

**原磁跳跃的障碍。** 对单位边幅取 \(H_{ij}\) 为从 \(j\) 至 \(i\) 的原双钟乘单位 Berry 因子。看站点 \(i=(11,11,25)\)。它不在任何轻 \(\omega\) 轮廓的支撑中。从 \(6,7,8\) 到该站的钟指数均为零，Berry 分子依次是 \(1,69-i\sqrt3,69+i\sqrt3\)。直接得到
\[
 (H f_{19,1})_i=1-\frac{36}{\sqrt{1191}}\ne0 .
\]
在 \(H\) 上加任意对角项也无法清掉这一分量。这个证人适用于整个钟环面，因而覆盖每个实际零点的钟输入。实际磁跳跃保持总 \(\omega\) 扇区，却不保持所选的三条素数线的直和。自由构造确实使用中性谱投影作为独立写入的壳质量。若要求在不另作压缩或修改的情况下让原单位幅磁跳跃保持该轻子空间，此证人给出排除。[运输约定][transport] · [泄漏复算](ch39-geometric-baryon-triality.py)

## 自由手征账本与锁定真空

在源构造的四维周期格、单位规范链和 \(r=1\) 下，以 \(M=2P_\omega-I\) 替换原 Wilson 质量。对壳特征值 \(m=\pm1\)，置 \(x_\mu=1-\cos p_\mu\)、\(W=\sum_\mu x_\mu\)。Wilson 核平方仍为
\[
 A_m^\dagger A_m=\big[1+2\!\sum_{\mu<\nu}x_\mu x_\nu+(1-m)2W\big]I .
\]
两块最小值皆为 \(1\)。只有 \(m=+1,p=0\) 的 overlap 算子有零模。取两个规范多重态 \(\psi\in(\bar5,1),\chi\in(1,10)\)，在各自同一个壳空间上施加该质量。每个多重态有三份相同几何荷的自由 Dirac 锥。按源构造另外施加 Ginsparg–Wilson 左手约束，留下 \(3(5+10)\) 个轻左手多重态分量。自由净指标为零。选左手、选规范表示和质量符号均为模型输入。选出的三代是秩三结果，弱反常的整除条件本身容许任意三的倍数。

可把新增场各取作一份壳值多重态 \(S\in(\wedge^2 5,1),T\in(1,\overline{10})\)，用 \(2Q_{19}-I\) 作两者的自由质量，并施加同一左手约束。于是 \(S_a,T_b\) 是同一带内各三条几何特征线上的系数。这里选择了重场的带及表示，重场的三种荷随 \(Q_{19}\) 的正则表示而来。轻、重间的其他允许质量混合按源模型置零。例如第 19 带的靶轻基本与 \(T_2\) 可有中性的裸双线性，零混合是保留源轻多重态的参数选择。实际 Wilson 投影涉及多个壳站，所用空间上的点乘相互作用仍逐站。在四维时空中，自由 Wilson 核是最邻近作用，overlap 及其左手投影一般为指数局域。给四维链指定跨壳对角的连续规范作用及 \(R^k\) 输运后，这些投影与链相容。自由谱隙公式适用于单位链。负质量块在任意这种酉链上有正定 Hermite 部 \(\ge I\)，可经保持谱隙的凸插值接到 \(I\)。正质量块在非平凡链上的手征测度需独立核对。[源自由核、左手约束和局域性][free] · [源重配对与反常][heavy]

在规范基本 \(V=C\oplus W\) 上取 \(A=\operatorname{diag}(\omega I_3,I_2)\)，在十维靶的 \(CC,CW,WW\) 块取 \(B=\operatorname{diag}(I_3,\omega I_6,1)\)。两者行列式为一。记 \(\rho=\wedge^2\)、\(P_C\) 为到 \(\wedge^2 C\) 的投影、\(Q_C=I-P_C\)。两份矩阵场均按 \(bX\rho(g)^{-1}\) 型规范变换，分别取壳轮廓
\[
 X(s)=x_s X,\quad Y(s)=y_s Y,\qquad x=f_{19,1},\quad y=f_{19,0}.
\]
令 \(X=vP_C,\ Y=vQ_C\) 且 \(v>0\)。源相位 \(\rho(A)\) 在三块上的指数为 \((2,1,0)\)，靶相位为 \((0,1,0)\)。所以 \(F=(A,B,R^{-1})\) 逐站固定这两个凝聚。连续方程 \(bP_C=P_C\rho(g),\ bQ_C=Q_C\rho(g)\) 强制 \(b=\rho(g)\) 且 \(g\) 保持色三平面，这给 \(H=S(U(3)\times U(2))\)。全部离散分量可乘 \(F\) 的适当幂回到 \(H\)，且 \(F\) 与 \(H\) 对易。稳定子为对角 \(H\times\langle F\rangle\)。

还可在指定轮廓的截断内精确保留源六次势和标量动能。四维正则动能分别用 \(1/3\) 与 \(1/90\) 乘逐站范数和。将源势拆成规范不变量后逐项作同站收缩，再除以相应的轮廓和。例如，四次交叉项 \(\operatorname{Tr}(X^\dagger X Y^\dagger Y)\) 的乘数为 \(\sum_s |x_s|^2 y_s^2=75\)。一般乘数都是 \(\sum_s |x_s|^{2m}y_s^{2n}>0\)，因 \(x,y\) 在 \(6,7,8\) 同时非零。于是截断后正好得到源势，在给定代表上五个非负项同时取零，按源文的全局分类取得互补投影真空。若采用源文的可选行列式相位固定，则 \(\sum_s x_s^3 y_s^7=-234375\)，且 \(\sum_s |x_s|^6 y_s^{14}>0\)。可按这两个数分别缩放 \(D_3\) 的实线性项及 \(|D_3|^2\) 项。若另外在壳方向显式加 \(L_0\) 标量二次型，本见证中的三个标量轮廓都在 \(E_{19}\)，该二次项可计入截断的质量系数。势、截断、取向与系数来自这些指定选择，任意站点自由度放开后的最低点未由此确定。[源锁定势和最低点分类][locking]

## 同站重质量与轻顶角

逐站取 \(T(s)X(s)S(s)\) 和 \(T(s)Y(s)S(s)\) 并对所有壳站求和，另加厄米共轭。规范指标及两个左手旋量各按源顶角收缩。用 \(S_a,T_b\) 的轮廓 \(f_{19,a},f_{19,b}\)，矩阵元分别是 \(\sum_s f_{19,b}(s)x_s f_{19,a}(s)\) 与 \(\sum_s f_{19,b}(s)y_s f_{19,a}(s)\)。旋转不变的求和仅容许 \(b=-a-1\) 与 \(b=-a\)。在所列次序 \(a=0,1,2\) 中，非零条目精确为

| 锁定块 | \(b\) | 条目，省去 \(v\) 及整体顶角系数 | 三维行列式 |
|---|---|---|---:|
| \(CC\) | \(-a-1\) | \((-15,3,-15)\) | \(-675\) |
| \(CW,WW\) | \(-a\) | \((-360,-15,-15)\) | \(81000\) |

这只需两个共同非零系数，每个锁定场一项。两行分别重复三次、七次，合成 \(30\times30\) 满秩交叉质量。逐线归一只乘非零因子。记 \(r_{ij},b_{ij}\) 为 \(\rho(A),B\) 对应块的模三指数。重对的 \(F\) 指数 \(r_{ij}-a\) 与 \(-b_{ij}-b\) 相反。[重配对源式][heavy] · [原始矩阵和行列式](ch39-geometric-baryon-triality.json)

轻弱双重态取自源 \(h\in(5,1)\)，几何轮廓 \(f_{19,2}=\bar x\)。其 \(F\) 指数在弱、色块分别为 \(1,2\)。源 \(h^\dagger T_X h/2\) 中 \(T_X\) 是由 \(X^\dagger X\) 收缩得到的五维算子。在指定截断内，除以 \(\sum |x|^4=3\) 可从同站项恢复它，令颜色伙伴质量平方为 \(v^2\)。对弱方向取源节假定的非零真空 \(h\propto e_5\)，其中 \(e_5\) 为五维基本的下弱分量。下述稳定子计算以这个真空为条件，源模型里的色分裂项本身不给出非零弱值或弱尺度。[源轻希格斯与色分裂][higgs] · [源非零弱真空条件][em]

与 \(h\) 的轻场有效三次耦合须区分两层规范群。在高能群中，裸 \(\chi\chi h\) 和 \(\chi\psi\bar h\) 的中心荷分别为 \((1,2)\) 和 \((-2,1)\)，按模 \(5,10\) 记。以下同站不变量给出非零轻 Yukawa 的局部见证：
\[
 \epsilon_{ijklm}(X^\dagger\chi)^{ij}(Y^\dagger\chi)^{kl}h^m,\qquad
 \psi_i(Y^\dagger\chi)^{ij}\bar h_j .
\]
每个 \(X^\dagger\chi,Y^\dagger\chi\) 都变为源外平方，旋量用不变双线性收缩。两项的几何指数和均为零。真空上第一项把 \(CC\) 的 \(u^c\) 与 \(CW\) 的 \(Q\) 配对，第二项在 \(Qd^c\) 和 \(Le^c\) 部门给普通 Higgs 耦合。两项的未归一站点因子在唯一非零的 \(19,19\) 条目均为 \(-15\)，另乘相应锁定真空尺度和规范收缩归一。裸有效上型点乘的几何荷是 \(1+1+2\equiv1\)，必须借带荷锁定轮廓才能得到该上型见证。

即使将 Higgs 的 \(q=2\) 轮廓允许取遍 \(U\)，均匀裸下型点乘也只保留 \(19,19\)。共轭轮廓的对应点乘张量 \(111\) 在 \(19,19,19\) 的值为 \(3\)，其余为零。异带项逐点为零，同带的 \(11,17\) 项因成对符号相消。用上面的固定 \(X,Y,h\) 得到的两种规范完成仍只有这一代。更一般地，任何直接收缩两个轻场且只在同一个站点求值的顶角，乘任意站点权或任意背景标量都不能产生跨带条目，因为两个不同轻谱线的逐点乘积恒为零。在同样限制下，引入多个这样的矩阵也无法生成物理 CKM 混合。该排除限于直接同站轻轮廓收缩。传播、重场消元或其他微观结构若能给跨站的有效核，须另作计算。[精确三次与锁定插入](ch39-geometric-baryon-triality.json)

## 中心、弱破缺及测度

原轻场在高能群上都取几何指数 \(q=1\)。下表用左手约定，并取 \(F\) 的离散指数模三。

| 多重态 | \(H\) 的超荷 | 规范部分 \(A\) 或 \(B\) 的指数 | \(F\) |
|---|---:|---:|---:|
| \(Q\) | \(1/6\) | 1 | 0 |
| \(u^c\) | \(-2/3\) | 0 | 2 |
| \(d^c\) | \(1/3\) | 2 | 1 |
| \(L\) | \(-1/2\) | 0 | 2 |
| \(e^c\) | \(1\) | 0 | 2 |
| \(h_{\rm weak}\) | \(1/2\) | 0 | 1 |

无色的 \(QQQL\) 缩并用三个颜色基本、四个弱双重态及零总超荷，因此通过 \(H\) 的中心及连续 Gauss 约束，但其 \(F\) 指数为 \(2\)。作为未锁定的裸多项式，其高能中心荷是 \((-1,3)\)。在高能群写规范不变量要加锁定插入。例如将三个 \(\chi\) 以 \(Y^\dagger\) 拉到外平方后可作规范收缩，锁定后 \(Q\) 部分仍在 \(Y\) 块，旋转指数却仍非零。任何在保持 \(F\) 的真空中得到 \(QQQL\) 的算符都会遇到同一剩余相位。在本轮廓的直接均匀同站和中，四轻谱线的点乘积分也全部为零。弱破缺以下，令 \(S_{\rm em}=\omega^s\)，任意色块 \(C_{\rm em}\in U(3)\)，\(D=\det C_{\rm em}\)。唯一保持 \(h\propto e_5\) 的弱块为
\[
 W_{\rm em}=\operatorname{diag}(D^{-1} S_{\rm em},S_{\rm em}^{-1}).
\]
群为 \(U(3)\times\langle F_{\rm em}\rangle\)，\(F_{\rm em}=F\) 乘弱 \(SU(2)\) 的 \(\operatorname{diag}(\omega,\omega^{-1})\)。按 \(u,d,u^c,d^c,e,e^c,\nu\) 排列，指数为 \((1,2,2,1,1,2,0)\)，即 \(2Q_{\rm em}-B_{\rm baryon}\) 模三。电中性无色算符的指数为 \(-\Delta B\) 模三。[源残余群与共轭权][em]

这个 \(R\) 是实际站点置换。模型中没有第二个独立 \(z\) 作用。它的荷可以在点乘之前由壳函数直接读出。在轻场表示上，非平凡 \(R^k\) 无法由连续群补偿为单位，因为所需的标量基本矩阵在五维和十维上都不满足行列式约束。因此联合作用的抽象群仍是 \(SU(5)\times SU(10)\times C_3\)，\(F\) 在连续 Gauss 单态上有独立读数。若只施加共同坐标旋转，它是全局对称。若将每个四维站的壳参考系局域化，边须另有 \(R^{k_{xy}}\) 的置换输运及相应离散 Gauss 约束。几何置换同样作用于这些链接，无需另一套 \(z\) 变量。允许哪些置换和乐、采用哪种规范动力及是否对其积分，均需另行指定。若连续规范变换也独立依赖每个壳站，就不再维持这里的壳投影截断。[源连续群闭合与离散因子][closure]

每个 \(SU(5)\) 外平方左手场的立方系数等于基本，抵消一份 \(\bar5\)。每个 \(SU(10)\) 共轭基本抵消一份靶基本。按源 \(2T\) 指数，\(R\,SU(5)^2,R\,SU(10)^2\) 的荷和都是三的倍数。用 \(0,\pm1\) 提升，\(R\) 的线性及立方和各为 \(45\)，分别通过模 \(3,9\) 检验。低能一代有四个弱双重态，三个 \(Q\) 的 \(F\) 荷为零，一个 \(L\) 为二。在单位弱瞬子背景，\(N\) 代读 \(\omega^{2N}\)，在通常重对质量且无流入或额外轻扇区时要求 \(3\mid N\)。单位弱瞬子或源文双面单位光滑磁通是外加拓扑测试。后者在单锥五步调节器中取磁通账本 \((-A-B,0,0,A,B)\)，给每代 \(\mathcal I_B=\mathcal I_L=1\)。这与平直自由 Wilson 核的零指标分属两个背景和调节器。[连续与离散荷检验][heavy] · [光滑双面单位通量][smooth]

还须区分连续靶数的外部单位通量。若保留连续靶数及其忠实 \(U(10)\) 背景，引入靶行列式单位通量及三阶透镜空间旋转和乐，源文的约化 \(\eta\) 混合读数仍为 \(-1/3\) 周。系数来自 \(3-(0^2+1^2+(-1)^2)=1\)，乘源自旋填充的 \((-2/3)/2\)。把和乐实现为 \(R\) 的拼接保留这个相位，几何命名不改变费米子所见的特征标。固定全局旋转且只使用无旋转扭曲的背景时不插入这项测试。若加入显式 \(D_3\) 项固定靶相位，连续靶数已显式破缺，此混合量对应不同的对称性选择。[源忠实单位通量与 APS 推导][eta]

量子选择定则要求作用、背景域及测度共同保持残余对称。源五步 Weyl 调节器在指定粗糙连续环面背景上即使取单位离散边，连续稳定子也读到测度荷 \(144\)，普通不变重质量无法消去。该反例属于源调节器，全域结论不能由前述荷同余取得。弱真空严格平行、链约化到上式 \(U(3)\times C_3\)，且使用有隙的共轭相容 Weyl 核时，源配对论证适用。若 \(S_{\rm em}\) 由几何旋转边读出，三个有荷输运 \(C_{\rm em}D^{-1}S_{\rm em},C_{\rm em}S_{\rm em}^{-1},DS_{\rm em}\) 各有精确共轭伴侣，另有一条自由中性线。配对加自由参考线可选等变测度。在这类域及其源文明定的有隙邻域内，保持对称的积分给出 \(\Delta B\not\equiv0\bmod3\) 的单态局域项系数为零。零希格斯背景、未约化的整个相互作用规范场域及物理量子真空积分仍需证明。[粗糙连续背景反例][rough] · [约化链的测度构造][em]

## 与原四问的关系

- 第一问。保留指定锁定势及色、弱分裂结构，仍待同一原作用推出势、能标、规范跑动和 Higgs 极点质量。
- 第二问。零点选出的三条 \(\omega\) 线在指定自由核中各给一个轻锥。物理手征测度、拓扑荷与三代唯一性仍待推出。原双钟磁跳跃对这三条线还有上述精确泄漏。
- 第三问。重质量满秩、轻 \(QQQL\) 的经典相位和受限背景的测度条件已有见证。均匀同站模型的轻 Yukawa 秩至多一，直接同站双轻耦合无法产生跨带混合。全部味观测与完整的物理质子选择定则仍待同一作用给出。
- 第四问。这里没有得到时空动力、牛顿常数或真空能的共同标定。

## 复算

从公开 Git 提交的复算目录运行。Python 3.12、SymPy 1.14.0。脚本逐字节核对固定的球壳源码和先前零点与自由核证书，独立重建中性谱分块、置换、七个有荷权的共轭表、自由 \(4^4\) 动量检验和所有点乘。先前零点区间另由原自由核入口及其依赖复算。[本次源码](ch39-geometric-baryon-triality.py) · [原自由核入口][free]

~~~sh
python3 -B ch39-geometric-baryon-triality.py | diff - ch39-geometric-baryon-triality.json
~~~

[free]: https://github.com/the-omega-institute/trureturing-experiments/blob/c2391d0190a1906d4eb4cbf1a5e62872e6cff580/experiments/ch39-omega-research/replay/ch39-grounded-free-overlap.md
[graph]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-shell-clock-holonomy.py
[windows]: https://github.com/the-omega-institute/trureturing-experiments/blob/0f66ffb57accee8b1a209ce261d3259de86f0de1/experiments/ch39-omega-research/replay/ch39-grounded-shell-prime-transitions.md
[oriented]: https://github.com/the-omega-institute/trureturing-experiments/blob/22dfb2e3a1553b338723d3cb5733745eda4dd248/experiments/ch39-omega-research/replay/ch39-grounded-triplet-cp.md
[transport]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-shell-clock-holonomy.md
[locking]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/%CE%A9%E5%A4%8D%E7%AE%97%E8%AF%B4%E6%98%8E.md#保留壳三重相位的色弱真空与六次势
[heavy]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/%CE%A9%E5%A4%8D%E7%AE%97%E8%AF%B4%E6%98%8E.md#三代手征物质与不破坏壳相位的重费米子质量
[higgs]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/%CE%A9%E5%A4%8D%E7%AE%97%E8%AF%B4%E6%98%8E.md#用同一组色弱真空质量匹配三支低能耦合
[em]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/%CE%A9%E5%A4%8D%E7%AE%97%E8%AF%B4%E6%98%8E.md#电弱希格斯留下的重子三重性与粗糙边上的测度
[closure]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/%CE%A9%E5%A4%8D%E7%AE%97%E8%AF%B4%E6%98%8E.md#完整规范顶点在壳三重相位下生成的李代数
[smooth]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/%CE%A9%E5%A4%8D%E7%AE%97%E8%AF%B4%E6%98%8E.md#单锥五步核与三代重子轻子指数
[eta]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/%CE%A9%E5%A4%8D%E7%AE%97%E8%AF%B4%E6%98%8E.md#在一个具体的自旋背景上检出靶数与三重群的混合反常
[rough]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/%CE%A9%E5%A4%8D%E7%AE%97%E8%AF%B4%E6%98%8E.md#无离散边场时连续稳定子强制的指数平行四边形律
