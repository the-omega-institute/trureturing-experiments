# 原十三格秩五过滤作用的实指标项有锐阈值

在固定有向标记四环面上，让光滑、行列式联络平凡的 \(SU(5)\) 联络遍历全部拓扑扇区。原作用以周曲率和单位 Haar 测度归一。对实能量 \(E_B-\mu I\)，临界值是 \(\mu_* = 34\sqrt5\)。当 \(|\mu|<\mu_*\) 时极小恰为平坦联络。当 \(|\mu|=\mu_*\) 时平坦联络仍取到零，并且是平行谐和五线类中唯一的极小曲率。当 \(|\mu|>\mu_*\) 时下确界为 \(-\infty\)，发散序列的指标符号为 \(\operatorname{sgn}\mu\)。因此遍历全体扇区时，实线性项无法让 \(+3\) 独占全局极小。固定任一有限格图的全部边输运仍保留每个光滑扇区的下确界。本文给出书面证明，整数部分附精确证书。[原作用与归一][budget] · [固定公开来源树][pin] · [有限证书](ch39-filtered-real-index-tilt.json)

## 度量、指标与等号

令 \(X=\mathbb R^4/\mathbb Z^4\)，取 \(dx^1\wedge dx^2\wedge dx^3\wedge dx^4\) 为正向，\(g=I_4-J_4/5\)（\(J_4\) 为全一矩阵），且 \(dV_g=dx/\sqrt5\)。设 \(d_1,\ldots,d_4\) 为标记坐标基，\(d_5=-\sum_{i=1}^4d_i\)。十个 \(W_{ij}[A](x)\) 是从每个 \(x\) 沿 \(d_i/13,d_j/13,-d_i/13,-d_j/13\) 走的平移方格输运。仍用原过滤器
\[
D(W)=169^{-1}\sum_{k=0}^{168}W^k,\qquad
C[A]=\sum_{i<j}D(W_{ij})^\dagger D(W_{ij}),\qquad B[A]=17\,1+C[A]^2 .
\]
令 \(F=i\,\operatorname{curv}(A)/(2\pi)\) 为厄米曲率，曲率范数使用基本表示的普通迹及正交余标架中 \(a<b\) 的分量。平坦切丛及 \(c_1=0\) 给出 \(I=\frac12\int_X\operatorname{tr}(F\wedge F)=-\langle c_2,[X]\rangle\)，在任意固定自旋结构下成立。对每个固定丛，\(I\) 是常量，故实线性项在该丛上没有联络首变分。在固定路径下，原未除 \(2\pi\) 的物理欧氏味作用是 \((2\pi)^2 E_B/\sqrt5\)，相应的线性系数临界绝对值为 \(136\pi^2\)。[秩五作用与原平坦扭转][rank5] · [特征形式与量纲][bubble] · [Atiyah–Singer 指标定理][index]

每个 \(W\) 酉，故 \(\|D(W)\|\le1\)，于是 \(0\le C\le10\,1\) 及 \(17\,1\le B\le117\,1\)。加权项的非负余量为 \(R(A)=\int_X\sum_{a<b}\|F_{ab}C[A]\|_{\rm HS}^2\,dx\)，由循环迹恒等式得到 \(E_B=17\int_X|F|^2dx+R\)。Hodge 分解给 \(\operatorname{tr}(F\wedge F)=(|F^+|^2-|F^-|^2)dV_g\)。对 \(\sigma=\pm1\) 有精确恒等式
\[
E_B-\sigma\mu_* I
   =34\int_X |F^{-\sigma}|^2\,dx+R(A).
\tag{1}
\]
这推出 \(E_B\ge\mu_*|I|\)。次临界时，指标非零给严格正值，指标为零的场取等当且仅当 \(F=0\)。临界时任意光滑联络取等的充要条件为 \(*F=\sigma F\) 且 \(F_{ab}C[A]=0\) 对所有分量和基点成立，非零曲率必给 \(\sigma I>0\)。因此临界时平坦场是全空间的全局极小。非平坦非阿贝尔饱和子的普遍存在性或排除仍未判定。[原过滤作用的冒泡下界][bubble]

对于平行五线的谐和曲率，各线是常系数整数二形式。按 \(12,13,14,23,24,34\) 排列坐标，记 \(J\) 为楔积配对矩阵，\(M\) 为二形式余度量矩阵。\(J^2=1\)，而 \(M\) 由 \(g^{-1}=I_4+J_4\) 的二阶子式组成。定义 \(N=JM\)，则 \(*=N/\sqrt5\) 且 \(N^2=5\,1\)。若有非零有理向量 \(f\) 满足 \(Nf=\sigma\sqrt5f\)，取一个非零坐标即可把 \(\sqrt5\) 写成有理数。因此临界谐和五线极小曲率唯一为全零。平坦和乐仍按给定扭转区分。

## 同一余类中的双符号 Pell 序列

在上述坐标次序中写 \(f=(a,b,c,d,e,h)\)。十面值按 \(12,13,14,15,23,24,25,34,35,45\) 排列，分别为
\[
(a,b,c,-a-b-c,d,e,a-d-e,h,b+d-h,c+e+h).
\]
因 \(\sum_{i=1}^5 d_i\otimes d_i=g^{-1}\)，这些值的平方和为 \(Q(f)=f^\mathsf{T}Mf\)。记 \(\mathrm{Pf}(f)=ah-be+cd=f^\mathsf{T}Jf/2\)。

取整形式 \(r=(-3,-1,2,-2,-2,-2)\)，其十面值为 \((-3,-1,2,2,-2,-2,1,-2,-1,-2)\)。取 \(v=Nr=(-3,5,-4,-2,4,-4)\)。直接有
\[
Q(r)=36,\quad Q(v)=180,\quad r^\mathsf{T}Mv=0,\quad
\mathrm{Pf}(r)=\mathrm{Pf}(v)=0,\quad r^\mathsf{T}Jv=36.
\]
令 \(U=(9+4\sqrt5)^{182}>1\)，\(p_n+q_n\sqrt5=U^n\)，\(n\ge1\)。乘 \(9+4\sqrt5\) 的模 169 递推为 \((p,q)\mapsto(9p+20q,4p+9q)\)，从 \((1,0)\) 出发第 91 步为 \((168,0)\)，第 182 步回到 \((1,0)\)。故 \(p_n\equiv1,\ q_n\equiv0\pmod{169}\)。两支都用同一余类
\[
f_{n,\sigma}=p_n r+\sigma q_n v\equiv r\pmod{169}.
\]
十面值在此余类均非零。相应方格根都是非平凡 169 次单位根，所以两条活跃线的 \(D\) 均为零，其过滤权逐点恒为 17。其余三条线的曲率为零。

五线束 \(L_{f_{n,\sigma}}\oplus L_{-f_{n,\sigma}}\oplus\mathbf1^3\) 带平凡行列式联络。整数二形式可用覆盖空间中的三角势及整数周期接合实现。两磁性线先取对偶联络，再按原标记附加任意指定的、总张量积带平行平凡化的五个平坦因子。可缩方格上的这些因子相消，固定的外部钟、RH 平坦线或自旋扭转也无需改变。因此结论逐个适用于真实零点给出的任何此类兼容扭转。扇区通过改变整曲率得到。[线丛接合及平坦扭转][released] · [原实际零点模型中的扭转][rank5]

这里 \(I=72\sigma p_nq_n\)，而 \(E_B=1224(p_n^2+5q_n^2)\)。归一曲率方向趋于 \(r+\sigma v/\sqrt5\)，这是非零的 \(\sigma\) 对偶方向，每个面的实线性读数均非零。Pell 共轭给 \(p_n-\sqrt5q_n=U^{-n}\)，故
\[
E_B-\mu_*|I|=1224\,U^{-2n},\qquad |I|\longrightarrow\infty .
\tag{2}
\]
这同时给出真正的界常数锐性和临界处非零扇区间没有统一正间隔。对 \(|\mu|>\mu_*\)，选 \(\sigma=\operatorname{sgn}\mu\)，则 \(E_B-\mu I=1224U^{-2n}-(|\mu|-\mu_*)|I|\to-\infty\)。选择反支会给正向增长。有限复算还检查 \(p=339,\ q=169\) 的同余见证，在 \(\mu=\pm77\) 已有严格负值。

## 光滑固定有限图与下确界

固定有限嵌入格图 \(\Gamma\)，允许把相交、重合及复合路径细分为同一个有限图。每条几何边选一个取向，反向使用逆输运。每个顶点选定与行列式平凡化相容的酉标架时，所有丛的边数据都属于同一个紧度量空间 \(SU(5)^{E(\Gamma)}\)。去掉这些标架时使用顶点换框的紧群商 \(SU(5)^{E(\Gamma)}/SU(5)^{V(\Gamma)}\) 及其 Borel \(\sigma\) 代数。紧群的等距作用使商可度量。光滑联络上的输运映射连续。由这些有限矩阵构造的 Wilson 字及其 Borel 读数因此有共同观测空间，也可比较逐边确切目标。顶点框可在各丛独立指定。

给定同一丛上的任意光滑背景 \(A\) 和目标 \(G_e\in SU(5)\)。在每条边的内点取一小段和三个法向方向的细管，各管两两不交且只碰自己的边。沿轴用原 \(A\) 的平行标架，并把标架光滑延到管内。若 \(P_e\) 为背景输运矩阵，在源端平行标架中取 \(X_e\in\mathfrak{su}(5)\) 使 \(\exp X_e=P_e^{-1}G_e\)。这样的迹零反厄米对数由酉对角化和整数角提升给出。加联络一形式 \(-\chi(y/\epsilon)h_e(s)X_e\,ds\)，其中 \(\chi(0)=1\)，\(h_e\) 在内段紧支撑、积分为一。采用 \(\nabla=d+A\) 的输运符号，轴上的新累计输运矩阵恰为 \(P_e\exp X_e=G_e\)，因为轴上原势为零，修改始终沿同一个 \(X_e\)。管外延零光滑。连接差 \(a_\epsilon\) 满足
\[
\|a_\epsilon\|_2=O(\epsilon^{3/2}),\qquad
\|a_\epsilon\|_{H^1_A}=O(\epsilon^{1/2}),
\]
来自横截体积 \(\epsilon^3\) 及横向梯度 \(\epsilon^{-1}\)。常数可依 \(A\)、图和目标而变。原丛和行列式平凡化保持。若另把固定平坦扭转编码为有限个有基点的周期和乐，可把这些边纳入图并同时规定相容目标。对于对角背景和目标，可令所有修正对角。若还把固定平坦角定义为相对于选定常曲率代表的调和投影，可用一张离图小球上的单位积分截断函数乘同一常值对角一形式，减去修正的平均值。这个补偿保持边数据且随管径在 \(H^1\) 中趋零。[原平凡丛对角细管及其它谐和扇区][tubes]

完整加权作用也连续于这条逼近路径。四维 Sobolev 嵌入 \(H^1\hookrightarrow L^4\) 和曲率差公式给 \(F[A+a_\epsilon]\to F[A]\) 于 \(L^2\)。对同一丛上的两条光滑联络，沿翻译路径 \(x+\gamma\) 的酉输运 Duhamel 公式把输运差的算子范数控制在 \(\int_\gamma |a(x+\gamma(s))|\,ds\)。取 \(x\) 的 Haar \(L^2\) 范数，以 Minkowski 不等式和平移不变性得上界 \(\operatorname{length}_g(\gamma)\|a\|_2\)。特别地，每个平移方格的输运差趋于零于 \(L^2(dx)\)。酉群上有限矩阵多项式 \(B\) 对十个输运有一致 Lipschitz 界，由矩阵幂差的望远镜求和可得。因此 \(B[A+a_\epsilon]-B[A]\to0\) 于 \(L^2(dx)\)。先以 \(117\) 的一致界比较曲率平方，再以光滑 \(F[A]\) 的有界性比较剩余系数积分，便得 \(E_B[A+a_\epsilon]\to E_B[A]\)。比较中的和乐和曲率均在同一丛纤维内配对。

对每个给定光滑丛，任意背景都可按上述方法逼近到精确图数据类中，所以该类的 \(E_B-\mu I\) 下确界等于释放图数据时的值。此结论也可再对同指标的丛取下确界。对每个 Pell 背景分别细化管径，可使作用改变小于 \(1/n\)，保留式 (2) 的趋零临界余量和超临界负发散。这个陈述针对每张预先固定的有限图。逐点曲率帽、强 \(L^p\) 控制或固定所有连续平移的方格会改变允许场的集合。

### 图约束下的达到性

当 \(|\mu|\le\mu_*\) 时，每个有限观测的全扇区下确界都是零，零指标扇区总能逼近它。次临界时达到要求有实现该图的平坦场，例如参考图上一条非平凡的可缩回路就阻止达到。临界时按式 (1) 判定达到。

对包含某一顶点处全部十个原生方格的参考观测，可进一步排除临界达到。该顶点的 \(C\) 与 \(\operatorname{diag}(7,3,0,7,7)\) 酉共轭，故附近至少有四个正特征值。若式 (1) 取等，则 \(F_{ab}C=0\) 及厄米性使 \(F_{ab}\) 支撑在至多一维的核上。无迹性遂使曲率在该开邻域消失。自对偶或反自对偶蕴含 \(d_AF=d_A^*F=0\)。在局部光滑标架内，曲率的 Hodge 方程有标量 Laplace 主部，且其下阶项由局部有界系数乘 \(F,\partial F\) 构成。椭圆唯一延拓使 \(F\) 在整个连通环面消失。参考观测含非平凡的可缩方格，所以这种平坦场不存在。其它临界图数据的达到性依赖饱和条件。一个包含正三的有限数据类即使只谈达到者，也不足以从下确界结论普遍断定其达到者的指标。[秩五参考方格][budget] · [椭圆唯一延拓][uc]

## 与章中原问题的关系

实 \(\mu\) 在 Euclidean 权重中给正实逸度 \(e^{\mu I}\)。若 Euclidean 作用的拓扑项取纯虚 \(-i\theta I\) 且 \(\theta\) 为实，得到相位 \(e^{i\theta I}\)，模仍为一。本文的变分阈值针对实能量。相位干涉、带测度的扇区和及物质回馈需要各自的输入。

公开结果已经给过固定有限指标的谐和极值、平凡丛的低能对角图复制和耗散泡的 \(34\sqrt5\) 下界。这里的新结论是任意实系数的全部扇区阈值、带固定过滤权的显式双符号锐性序列，以及完整非局部加权作用在同一有限观测下的逐扇区下确界不变性。固定五个等变纤维类的手征热迹模型允许 \(I\equiv3\bmod5\)，其 \(+3\) 选择使用了该类和不同作用。固定荷三自对偶丛上的正高阶曲率项给出径向控制，其假设也不同。由原统一作用无拟合地推导任何扇区约束、非线性稳定项及其系数仍待建立。[释放观测的谐和分类][released] · [冒泡下界][bubble] · [正径向作用][positive] · [受限等变热迹作用][heat] · [有曲率帽的图恢复][cap]

第 39 章第二问由此排除一种净指标选择机制。真正的相互作用格点三代及其表示重数仍需推导。第一问的规范和电弱闭合、第三问的味和质子动力学、第四问的连续引力和真空标定均不由此解决。书面证明与有限整数复算为这里的证据，统一总账仍为 \(0/4\)。[原四问][questions]

## 精确重放

在公开复算目录或 ZIP 的复算根目录，用 Python 标准库运行。

~~~sh
python3 -B ch39-filtered-real-index-tilt.py | diff -u ch39-filtered-real-index-tilt.json -
~~~

程序独立对比二阶子式和十面的 Gram 矩阵，用楔积及原模型的 Pfaffian 实现复核指标，并核对模 169 的周期、双支取号、有限 \(\mu=77\) 见证和原参考值 \(1290\)。分析与达到性的证明见正文。[复算程序](ch39-filtered-real-index-tilt.py)

[pin]: https://github.com/the-omega-institute/trureturing-experiments/tree/07fa3e0c43d9e94f1cab96799c86fe02bbdcdf26/experiments/ch39-omega-research/replay
[rank5]: https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md#经典作用与适用范围
[budget]: https://github.com/the-omega-institute/trureturing-experiments/blob/c4dab193e17c1f805f6bed0ed119bd16a869eab7/experiments/ch39-omega-research/replay/ch39-filtered-action-chiral-budget.md
[released]: https://github.com/the-omega-institute/trureturing-experiments/blob/a952a1952d3f984b9db1a193e9c7fc142d2f2c3a/experiments/ch39-omega-research/replay/ch39-released-filtered-split-minima.md
[bubble]: https://github.com/the-omega-institute/trureturing-experiments/blob/bb8217009b57f02461317aa91e3887ad0c4fd357/experiments/ch39-omega-research/replay/ch39-filtered-action-bubble-defect.md
[tubes]: https://github.com/the-omega-institute/trureturing-experiments/blob/988d59488dd49dfdf6d38414258c654d33da0c31/experiments/ch39-omega-research/replay/ch39-smooth-holonomy-small-energy.md
[cap]: https://github.com/the-omega-institute/trureturing-experiments/blob/34ce527434e039c3f82de6319c0d80cea1b4ac30/experiments/ch39-omega-research/replay/ch39-curvature-cap-link-index.md
[positive]: https://github.com/the-omega-institute/trureturing-experiments/blob/ecb38812e741ddba3d505ef4ffe087c5b19aaafc/experiments/ch39-omega-research/replay/ch39-native-charge-three-positive-curvature-action.md
[heat]: https://github.com/the-omega-institute/trureturing-experiments/blob/dedd836fa369734457b681a97216ec48fb1af1a4/experiments/ch39-omega-research/replay/ch39-local-chiral-heat-selects-charge-three.md
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[index]: https://annals.math.princeton.edu/1968/87-3/p07
[uc]: https://doi.org/10.1007/BF02591624
