# 固定链输运时用轴向质量源读出连续手征指标

固定实际黎曼零点的编号、参考五线联络、图的基点和每条测量边的输运。若费米子探针能读到连续联络，质量相位转过 \(2\pi/17\) 的一次复比值就能区分原格外泡构造保证可达的 17 个指标。仅用归一能量界 \(E<82\) 时，转过 \(2\pi/37\) 足以区分所有候选整数。另在第 11366 枚实际零点直接计算指定十九站边站核的行列式，三个轮换扇区分别转四分之一周都读出 \(i\)，同时转动读出 \(-i\)。以下为书面推导与有限复算。[固定格边的单位泡][offgraph] · [同零点无源联络][alias] · [十九站手征核][shell]

## 两个原反例

取原五步四环面的物理取向、\(G_0=I-\mathbf1\mathbf1^{\mathsf T}/5\) 与基本表示指标 \(I=n_+-n_-=\int_X\mathrm{ch}_2\)。固定编号 \(n\) 与实际纵坐标 \(\gamma_n\)，保留参考的通量、平坦扭转与行列式平凡化。可将五步半格及格外泡心共同平移到原四素数基点所定的位置。平移保持距离及度量，背景在每个球内的平坦项可在局部消去，故原截断估计仍适用。参考值 \(3\) 与单泡值 \(2,4\) 在同一边框中逐边完全相等，因此逆边和任意路径字也相等。至多八泡给出 \([-5,11]\) 的逐值见证，Yang–Mills 残量可任意小。移去能量帽后，对每个有限泡数都能选取足够多不交格外球，因此同一链数据可对应任意整数。[格外泡的能量和指标][offgraph] · [素数基点和参考场][alias]

同零点的另一原构造用两份精确无源 Serre 联络与参考联络，三场指标为 \(0,3,6\)。逐项任意接近的是同一 \(n\) 的 55 项有限 Wilson 字，经过 19 条正标记半格边。原证书的充分首钟阈值和具名命中仍未确定。下文的相位分离在每个满足原充分条件的编号成立，沿用其下密度。十九站贝伦德球壳则有 135 条原边，构成另一张图。下文的矩形正例选原 12 条钟边和其余 10 个站方程，使用原边相位。[无源证书及其量词][alias] · [球壳的固定矩形核][shell]

## 配对谱与质量源

令 \(D^*=-D\)、\(\Gamma^2=1\)、\(\Gamma^*=\Gamma\) 且 \(\{\Gamma,D\}=0\)。取 \(P_\pm=(1\pm\Gamma)/2\) 与同一正质量 \(m\)，设
\[
 M(u)=D+m(uP_++u^{-1}P_-),\qquad u\in\mathbb C^\times.
\]
非零谱在手征基中成二阶块，块行列式为 \(m^2+\lambda^2\)，其中 \(\lambda>0\) 为该块的正奇异值。零块给 \(m^{n_++n_-}u^{n_+-n_-}\)。同一背景、同一配对截止下，在两个源值读出
\[
  \frac{Z_A(u_2;0,0)}{Z_A(u_1;0,0)}
   =\frac{\det M_A(u_2)}{\det M_A(u_1)}
   =(u_2/u_1)^{I_A}.
\]
对连续谱，比值在每一共同截止处相同。规范不变的轴源规约用共同正规化消去非零谱。约定源依赖的拓扑反项为零。\(u=e^s\) 即 \(\phi=-is\) 的解析续推，正负手征质量分别为 \(me^{\pm s}\)，故给出指数的实指数源。若改用轴向荷密度或热边界条件来定义虚化学势，需另证其配对与边界关系。

二次 Grassmann 泛函为 \(\det M\exp(\bar\eta M^{-1}\eta)\)。带平衡手征维数且严格反对易的有限空间始终有 \(I=0\)，普通轴变换的测度因子是 1。连续配对测度的轴变换 \(\psi\mapsto e^{i\phi\Gamma/2}\psi\)、\(\bar\psi\mapsto\bar\psi e^{i\phi\Gamma/2}\) 有 Jacobian \(e^{-i\phi I}\)。用逆变换消去质量角给出上式的正号。规范表示为矢量型的 Dirac 场仍可有这一全局轴响应。若镜像在同源下有反指标，两块相位相消。对独立块与整数源荷 \(q_j\)，可见指数为 \(\sum_j q_jI_j\)，取决于荷与手征约定。若 \(n_++n_->0\)，严格无质量且无插入时两个行列式都为零。给出的比值是正质量极限。源插入能饱和零模，\(mM(1)^{-1}\) 在降到零质量时给出零模投影。

有限 GW 情形取 \(D^\dagger=\Gamma D\Gamma\)、\(\{\Gamma,D\}=aD\Gamma D\)。令 \(C=1-aD/2\)、\(\widehat\Gamma=\Gamma(1-aD)\)，则 \(\widehat\Gamma^2=1\)、\(\Gamma D=-D\widehat\Gamma\) 和 \(C\widehat\Gamma=\Gamma C\)。置 \(U=e^{i\phi\Gamma/2}\)、\(V=e^{i\phi\widehat\Gamma/2}\)。改进质量 \(m e^{i\phi\Gamma}C\) 给 \(M(\phi)=UM(0)V\)。含 Grassmann 源的关系是
\[
 Z_A(\phi;\bar\eta,\eta)
 = e^{i\phi I_A} Z_A(0;\bar\eta V^{-1},U^{-1}\eta),\qquad
 I_A=\tfrac12\operatorname{Tr}(\Gamma+\widehat\Gamma)=\operatorname{Tr}(\Gamma C).
\]
连续成对谱用 \(V=U\) 及同一配对规约。非零 Grassmann 源仍通过变换后的传播子进入比值。

GW 非实谱对 \(\lambda,\bar\lambda\) 满足 \(\lambda+\bar\lambda=a|\lambda|^2\)。改进式的对因子为 \(|\lambda|^2+m^2|1-a\lambda/2|^2\)，直接加 \(m e^{i\phi\Gamma}\) 给 \(|\lambda|^2+m^2+m(\lambda+\bar\lambda)\cos\phi\)。手征为 \(\pm\) 的 \(2/a\) 接触态在改进式中给常数 \(2/a\)，在直接式中给 \(2/a+m e^{\pm i\phi}\)。因此直接式在有限质量时有额外相位依赖。例取 \(a=m=1\)、三个正手征零模、三个负手征接触态及 \(\lambda=(8+4i)/5\) 的共轭对。改进基准行列式为 \(136/5\)，四分之一周的比值为 \(-i\)，直接式为 \((-77-14i)/333\)。[有限格精确轴对称][luscher] · [秩五 GW 约定][rankfive]

## 最少相位读数及精度

一次读数指同一场的一个复比值，使用两个源值。若已有零角基准则只需新增一个。取 \(u_2/u_1=i\)：

| 事先给定的指标集合 | 对应复比值 |
| --- | --- |
| 格外反例 \(2,3,4\) | \(-1,-i,1\) |
| 同零点无源族 \(0,3,6\) | \(1,-i,-1\) |
| 有号候选 \(-3,0,+3\) | \(i,1,-i\) |

每行的最小距离是 \(\sqrt2\)，绝对误差严格小于 \(1/\sqrt2\) 时可唯一判定。第一行的所有图输运完全相等，因此一次读数是该观测类的最少额外读数。四分之一周同时最大化前两行各自集合内的最坏距离。将相位差写为 \(2\pi x\)，对称性约化到 \(0\le x\le1/2\)。最小圆周距离为 \(\min_{k\in\{1,2,3,6\}}\|kx\|\)。在 \([0,1/4]\)、\([1/4,3/8]\) 与 \([3/8,1/2]\) 分别用 \(k=1,3,2\) 得上界 \(1/4\)，在 \(x=1/4\) 达界。混合不同标签后用四分之一周会混淆跨行指标。

若只判 \(\{-3,0,3\}\)，取 \(2\pi/9\) 使三点等分，最佳误差半径为 \(\sqrt3/2\)。若只判 \(0,3\)，取 \(\pi/3\) 得 \(1,-1\)。若已知绝对值为 3，取 \(\pi/6\) 得 \(-i,i\)。两点均为对径，故最佳误差半径为 1。

连续整数区间有 \(N\) 个候选时，一次相位差 \(2\pi/N\) 产生 \(N\) 个不同的单位根。判定根的剩余类即可恢复整数。任意 \(N\) 个圆点中有一对距离至多 \(2\sin(\pi/N)\)，等分达到该界。\(N=17\) 覆盖原构造的 \([-5,11]\)。一般场用二形式的点态界 \(|\operatorname{tr}(\mathcal F\wedge\mathcal F)|\le|\mathcal F|^2\,dV_{G_0}\)，结合 \(dx=\sqrt5\,dV_{G_0}\) 得 \(E\ge2\sqrt5\,|I|\)。由 \(20\cdot18^2<82^2<20\cdot19^2\) 可用 \([-18,18]\) 和 \(N=37\)。真正达到这个能量外界的同图联络还未分类。两种 \(N\) 的最佳误差半径都是严格小于 \(\sin(\pi/N)\)，有理充分条件为 \(3/N\)，由 \(x=31/(10N)\) 的下界 \(x-x^3/6>3/N\) 得到。若角度标定误差至多 \(\delta\) 弧度，\(|I|\delta\) 也需计入复比值误差。

对无界整数，精确的 \(u=(3+4i)/5\) 有无限阶。若它是单位根，则 \(u+\bar u=6/5\) 是有理代数整数，矛盾。因此一次无误差读数已有单射。任意有限组固定相位在无界整数上则没有统一的正误差半径。将 \(Q^k+1\) 个整数倍的 \(k\) 相位点放入 \(Q^k\) 个小盒，两点之差给非零位移 \(r\)。在任意给定指数处加上 \(r\)，每个复比值的改变量至多 \(2\pi/Q\)。有理角还存在精确周期混淆。

实续推源 \(u_2/u_1=2\) 给 \(2^I\)，一个比值在相对误差严格小于 \(1/3\) 时可唯一判定全部整数，此阈值锐利。若使用绝对误差，取两个相反的实源得 \((2^I,2^{-I})\)。相邻两点的 sup 距离是 \(\max(2^I,2^{-I-1})\ge1\)，非相邻点也满足。两比值各误差小于 \(1/2\) 即足够。指标 \(-3,0,3\) 的精确输出依次为 \((1/8,8),(1,1),(8,1/8)\)。该方案依赖归一化和随 \(|I|\) 增长的动态范围。

## 固定核的复算与四问范围

若有限核、源、插入和测度都是固定图输入的函数，格外反例在所有源值上的完整泛函都严格相同。这些输入只给一个有限格指标。上面的连续相位读数需要一个能看到格外泡的四维算子，或对每份光滑背景分别采用足够细且匹配已证的调节器。[原逐边相等结论][offgraph]

在第 11366 枚实际零点选用原十九站矩形核 \(\mathcal B\)，固定原相位，取 \(D=i\bigl(\begin{smallmatrix}0&\mathcal B\\\mathcal B^\dagger&0\end{smallmatrix}\bigr)\)，行块取正手征。单位正质量的 \(41\times41\) 行列式在 \(u=i,-i,2\) 给比值 \(-i,i,8\)，各数值残差的区间模小于 \(10^{-35}\)。独立计算 \(\det(1+\mathcal B^\dagger\mathcal B)\) 核对基准。\(C_3\) 三扇区分别为 \(8\times7,7\times6,7\times6\)，逐扇区转四分之一周都得 \(i\)。满列秩由原证明给出，所以各有一个单侧零模。全局相位只见到总和，\((1,1,1)\) 与 \((3,0,0)\) 都给同一净相位。逐扇区施源需要独立规定不变分解与源耦合。[原十九站核与三扇区][shell]

秩五十三格见证在 \(R=\overline{\mathbf5}_F\otimes\det W\) 内的五块指标为 \((0,0,3,0,0)\)。统一施改进质量源或只对 \(w\) 线施源，四分之一周都给 \(-i\)。证书在第 99596 与 4194321 枚实际零点排除了四条零指标线的零模，\(w\) 块仍允许 \((3+b,b)\)，任意 \(b\) 给同一全局响应。四轴参考核与原五步核的物种与符号须各按原约定。[原四轴十三格指标及格点范围][rankfive]

上述比值固定在外给的背景。对背景再积分时，若其余作用与源无关，得到基准权下 \(u^{I_A}\) 的加权平均，权重须由作用决定。固定二次模型的全部独立 Grassmann 源还可复原传播子，但需要事先规定算子、测度与源空间。Q2 仍缺原四维 Weyl 算子及其相互作用测度、镜像消除和三代的动力学选取。Q3 仍缺标量顶角、汤川谱、混合与重子算符。Q1 的阈值和 Q4 的引力及真空极限也仍开放。原壳测度报告已使用正质量消失阶数与整数面通量，原秩五报告已计算味反常张量。这里增加固定原链时的有号读数、最少相位比值与精度界，并在原完整矩形核上复算扇区响应。[原问题][four] · [已有壳磁通与测度][prior] · [已有秩五味反常][flavor]

## 复算

用 Python 3 和 python-flint 运行。程序校验五份输入的 SHA-256，标准输出逐字节匹配同名 JSON。可加 --archive 与 ZIP 路径直接读取归档。连续格外泡的比值使用书面证明。直接区间行列式计算对应球壳正例与有限 GW 接触项。

~~~sh
python3 -B ch39-fixed-transport-axial-source.py | cmp - ch39-fixed-transport-axial-source.json
~~~

[复算程序](ch39-fixed-transport-axial-source.py) · [复算结果](ch39-fixed-transport-axial-source.json)

[offgraph]: https://github.com/the-omega-institute/trureturing-experiments/blob/5a8f4d150737c218cdb4cd2407dd8b94e19bb669/experiments/ch39-omega-research/replay/ch39-off-graph-instanton-derivation.md
[alias]: https://github.com/the-omega-institute/trureturing-experiments/blob/54c29eb1db488c21325a90d2ec77162a53ba612b/experiments/ch39-omega-research/replay/ch39-same-zero-prime-transport-alias.md
[shell]: https://github.com/the-omega-institute/trureturing-experiments/blob/23f8b99d0056b3db23062ddc73b1b7119879749e/experiments/ch39-omega-research/replay/第五壳边站关联的三种手征零模.md
[rankfive]: https://github.com/the-omega-institute/trureturing-experiments/blob/1b3e0270eb3f6a1be71e541f719614968c5e8491/experiments/ch39-omega-research/replay/ch39-rank-five-lattice-chiral-three-index.md
[luscher]: https://arxiv.org/abs/hep-lat/9802011
[four]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[prior]: https://github.com/the-omega-institute/trureturing-experiments/blob/23f8b99d0056b3db23062ddc73b1b7119879749e/experiments/ch39-omega-research/replay/十三与十四个等权零点的原物质行列式选择.md#纯色通量下的四维手征测度检验
[flavor]: https://github.com/the-omega-institute/trureturing-experiments/blob/23f8b99d0056b3db23062ddc73b1b7119879749e/experiments/ch39-omega-research/replay/ch39-rank-five-baryon-flavor-anomaly.md
