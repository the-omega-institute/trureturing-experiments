# 保持完整标准模型的五阶和乐与普适费米子阈值

在原五步环面上，固定同一个光滑不可约荷三自对偶 \(SU(2)\) 味联络、五座带荷 Dirac 塔和原标准模型一圈边界。味联络须已有覆盖五循环的五阶保联络提升。允许另加任意平坦 \(G_6=S(U(3)\times U(2))\) Wilson 线。若五个完整 Dirac 算子在同一背景上都保有 \(C_5\)，且保留全部四维色、弱无质量规范矢量，则总规范和乐有且仅有五个规范等价类。自旋结构为周期自旋，五类用总中心角色 \(P_j\) 标记，\(j\in\mathbb Z/5\)。其中四类和乐非平凡。每一类的正谱都按 \(\mathbf{10}\) 与 \(\bar{\mathbf5}\) 分组，两组各自只移动三支逆耦合的共同值。原 1 TeV 中心输入给出严格的一圈排除。三支逆耦合的极差至少为 \(3.656027090197\ldots\)，在原跑动曲线上于 \(\mu\simeq2.3951560\times10^{14}\,\mathrm{GeV}\) 精确取到。 [完整扭转丛提升 §§1–5][lift] · [固定阈值 8e1619cc2][threshold] · [原能窗来源 0a208a279][spin-source]

## 1. 总和乐、五循环与规范等价

令 \(X=\mathbb R^4/\Lambda\)，\(\Lambda=\mathbb Z^4\)，底度量 \(G_0=I-\mathbf1\mathbf1^{\mathsf T}/5\)。用 \(v_i=e_i\)（\(1\le i\le4\)）、\(v_5=-\sum_{i=1}^4v_i\)，五循环 \(g\) 满足 \(g_*v_i=v_{i+1}\)。固定平坦角色在五步上取同一值，闭合关系使其五次幂为一。这给全部固定角色 \(P_j=F_{(j,j,j,j)/5}\)，以及 \(\Lambda/(g_*-1)\Lambda\simeq\mathbb Z/5\)。原短线是 \(\ell_d=d(e^3-e^4)\)，其中 \(e^i\) 是格的对偶基，角坐标按 \(\mathbb R/\mathbb Z\) 计。把短线与附加平坦联络相乘后，记总规范和乐为 \(\rho:\Lambda\to G_6\)。下式使用三维及二维定义表示 \(C,W\)，其整数超荷 \(q=6Y\) 分别为 \(-2,3\)。 [原短线来源][short] · [五步固定角色与提升判据][lift]

\[
 Q=C\otimes W,\qquad U=\Lambda^2 C,\qquad D=C^\vee,\qquad
 L=W^\vee,\qquad E_{\rm SM}=\det W .
\]

固定论证采用通常局部、复线性、酉的 Dirac 交织，并保持五种场的规范表示。先用源文的周期 Spin 提升及味提升比对拉回算子。完整 Clifford 主符号迫使剩余纤维映射在旋量因子上为恒等。零阶 Dirac 方程再迫使剩余映射平行。常规自旋结构相对于周期结构的符号线记为 \(F_\sigma\)，其中 \(2\sigma=0\)。由于平坦规范和乐彼此交换，每个表示可把其内部扭转分解为味丛 \(V\) 乘以平坦角色。源文的非自扭曲引理适用于光滑不可约秩二味丛及其非零第二陈数。它给出 \(V\otimes F_\theta\) 与 \(V\otimes F_\eta\) 之间存在非零平行块当且仅当 \(\theta=\eta\)。所以实际场丛的等变性要求各表示的平坦角色多重集在加上 \(\sigma\) 后由 \(g^*\) 保持。 [非自扭曲及完整 Clifford 交织 §§1–2][lift]

其中 \(D,U,L,E_{\rm SM}\) 都少于五维。非固定角色的轨道长度为五，因此这些多重集中的每一条总角色都固定。又有 \(U=D\otimes(\det W)^{-1}\)。从一条 \(D\) 角色及其 \(U\) 伴侣的总角色取差，得到 \(E_{\rm SM}\) 的规范角色固定。\(E_{\rm SM}\) 的总角色已经固定，故 \(\sigma\) 固定。固定角色群为五阶，符号线为二阶挠元，所以 \(\sigma=0\)。此时 \(D=C^\vee\) 与 \(L=W^\vee\) 的全部角色固定。\(D\oplus L\) 忠实，故 \(\rho\circ g_*=\rho\)。反过来，当 \(\sigma=0\) 且 \(\rho\circ g_*=\rho\)，普适覆盖上的 \((x,u)\mapsto(gx,u)\) 与平坦规范丛的甲板识别相容，给同一个五阶主丛提升。将它与周期 Spin 及原味提升合用，即得全部五个完整算子的等变性。 [一般平坦背景的角色判据 §4][lift]

因此所有合格的总规范和乐都由 \(H=\rho(v_i)\) 确定，满足 \(H^5=1\)。有基点的和乐在换框后被同时共轭，保联络规范等价类正是 \(G_6\) 内的 \(H\) 共轭类。即便先允许 \(g\) 作用后只要求规范等价，结论仍为 \(\rho\circ g_*=\rho\)。因为在忠实的 \(D,L\) 上，共轭会保存角色多重集，少于五维又迫使它们逐条固定。常值规范变换可以改变选定提升在纤维上的作用，相应闭路和乐仍按共轭变换。这里在整个环面上取 KK 谱，五循环作为对称作用。 [平坦线的归一提升和背景判据 §§2–4][lift]

## 2. 无质量矢量与中心五类

四维无质量规范矢量的内部波函数处于伴随协变 Laplace 算子的核。紧性和 \(\langle f,\nabla^*\nabla f\rangle=\|\nabla f\|^2\) 给它们恰为伴随平行截面，即和乐固定的李代数元素。若全部色和弱生成元都固定，则和乐在定义色、弱空间上分别与 \(\mathfrak{su}(3)\)、\(\mathfrak{su}(2)\) 交换，故两块都是标量。超荷生成元总被固定。这证明保持完整李代数等价于 \(\rho\) 取值于 \(Z(G_6)\)。这一中心判据对任意平坦和乐成立。

若中心元写成 \(\operatorname{diag}(aI_3,bI_2)\)，则 \(a^3 b^2=1\)。取 \(h=ab\) 得 \(h^{-2}=a\)、\(h^3=b\)。反向参数化满足行列式条件且由 \(ab\) 唯一反演，所以

\[
 Z(G_6)=\{\operatorname{diag}(h^{-2}I_3,h^3 I_2):h\in U(1)\}\simeq U(1).
\]

尤其 \(H^5=1\) 意味着 \(h^5=1\)。令 \(\zeta=e^{2\pi i/5}\)，取 \(h=\zeta^j\) 时，\(H=\zeta^{3j} I_5\) 也是 \(SU(5)\) 的中心元。各条回路上的中心参数给 \(P_j\)。不同 \(j\) 的中心和乐共轭类严格不同，且每个 \(j\) 可取附加中心角色 \((j,j,j,j)/5-\ell_d\) 实现。若附加平坦和乐自身也要求五循环保联络提升，则两个固定总和乐的商要求原短线固定。短线圆与固定角色群只在零点相交，故须 \(d=0\bmod1\)。任意 \(d\) 下实现 \(P_j\) 的构造通过附加和乐补偿了原短线分量。 [原短线与附加和乐 §4][lift]

## 3. 三重手征核与两个正谱组

沿用原物理取向。平坦规范和自旋扭转都没有曲率，味自对偶曲率在负手征上不贡献 Clifford 曲率项。因此负手征平方为 \(\nabla^*\nabla\)。平坦标量扭转 \(V\otimes F_\theta\) 的平行味向量会给 \(V\) 的和乐不变直线，与不可约性矛盾。任意 \(\theta\) 的负手征核遂为空。指标定理中平坦线的有理陈特征为一，指标仍为正三，因此每个平坦角色分量都有恰好三个正手征零模。在中心背景对每种完整 SM 表示读作三份四维 Weyl 场。非中心背景也可逐角色计三重核，四维场按剩余规范群表示计。所有正负手征正谱按 Dirac 互相配对，正质量阈值以负手征复重数计满一层。原 SM 边界已含三代净手征场。 [原物理取向、核与层计数 §§1、6][threshold] · [碰撞谱证书][spectrum]

\(SU(2)\) 的平行交替式给复线性保联络同构 \(V^\vee\simeq V\)。在中心和乐下，表示 \(r\) 的扭转为 \(P_{q_rj}\)。核对

\[
 (q_Q,q_U,q_D,q_L,q_E)=(1,-4,2,-3,6),\qquad
 (q_Q,q_U,q_E)=(1,1,1)\bmod5,\quad(q_D,q_L)=(2,2)\bmod5 .
\]

因此 \(Q,U,E_{\rm SM}\) 在 \(P_j\) 下逐层同质量、同内部重数，\(D,L\) 在 \(P_{2j}\) 下也逐层相同。二者分别是 \(\Lambda^2(C\oplus W)|_{G_6}\) 与 \((C\oplus W)^\vee|_{G_6}\) 的完整分解。每组的重数按 Dirac 层计，外部色弱维数进入群迹。还可用味丛的平行反线性四元数结构与平坦线的复共轭，在协变 Laplace 谱上得到 \(P_k\) 与 \(P_{-k}\) 等谱。故 \(j\) 和 \(-j\) 给相同的两组正谱，\(j\mapsto 2j\) 交换两组正谱。区分两种和乐依靠闭路平行输运，等谱本身不识别规范等价类。 [五塔场表与平行对偶识别][threshold]

## 4. 逐组抵消与能量极值

逆耦合依次取 GUT 归一的超荷、弱、色，\(A_i=4\pi/g_i^2\)，\(g_1=\sqrt{5/3}\,g_Y\)。一个四维 Dirac 层给 \(b_i^r=4T_i(r)/3\)。其中 \(T_1=(3/5)(q_r/6)^2d_3d_2\)，其余两项在基本及对偶基本表示上为 \(1/2\) 乘旁观群维数，在单态上为零。 [原群迹约定 §1][threshold]

| 表示 | \(b_1^r\) | \(b_2^r\) | \(b_3^r\) |
| --- | ---: | ---: | ---: |
| \(Q\) | \(2/15\) | \(2\) | \(4/3\) |
| \(U\) | \(16/15\) | \(0\) | \(2/3\) |
| \(D\) | \(4/15\) | \(0\) | \(2/3\) |
| \(L\) | \(2/5\) | \(2/3\) | \(0\) |
| \(E_{\rm SM}\) | \(4/5\) | \(0\) | \(0\) |
| \(\mathbf{10}\) 小计 | \(2\) | \(2\) | \(2\) |
| \(\bar{\mathbf5}\) 小计 | \(2/3\) | \(2/3\) | \(2/3\) |

令 \(\mu_0=10^3\,\mathrm{GeV}\)。原物理固有时窗以单层 \(W(m)=\tfrac12\int_{\mu^{-2}}^{\mu_0^{-2}}e^{-u m^2}du/u\) 给 \(\delta A_i^r=-b_i^r W(m)/(2\pi)\)。对两组分别求正谱曝光量 \(W_{10},W_{\bar5}\)。于是塔的总贡献为

\[
 \delta A=-\frac{2 W_{10}+(2/3) W_{\bar5}}{2\pi}\,(1,1,1).
\]

这项恒等式允许两组各自取任意正质量谱和重数，同一组内对整个 Dirac 层及三支使用相同的标量权。任意有限的共同截取逐层成立。无穷塔若要定义单支绝对耦合，须有有限的曝光量或共同减除。差值可先在每组每层形成，此时被积函数逐点为零。光滑紧环面的实际谱在任意有限物理窗都给有限热迹积分。证明对任意共同正 KK 标尺成立，差值不需要定量谱隙、低质量层数界或微扰正性。 [原有限物理窗与共同匹配][boundary] · [共同固有时权与减除 §§1、6][threshold]

令 \(t=\log(\mu/\mu_0)\)，\(a_i=4\pi/g_i(\mu_0)^2\) 及 \(b^{\rm SM}=(41/10,-19/6,-7)\)。定义 \(B=b^{\rm SM}_1-b^{\rm SM}_2=109/15\)，\(C_0=b^{\rm SM}_2-b^{\rm SM}_3=23/6\)，\(S=B+C_0=111/10\)。既有一圈边界给 \(A_i=a_i-b_i^{\rm SM}t/(2\pi)+\delta A_i\)。于是

\[
 J=C_0(A_1-A_2)-B(A_2-A_3)=J_0=C_0(a_1-a_2)-B(a_2-a_3).
\]

取 \(g(\mu_0)=(0.467453,0.63811,1.0583)\)，得到 \(-40.58190070120<J_0<-40.58190070118\)。三支相等要求 \(J=0\)。 [原 1 TeV 边界][boundary] · [数据来源表 2][input] · [有理数与区间复算][replay]

对仿射平面 \(J=J_0\) 上任意 \(A\in\mathbb R^3\)，令 \(M=\max_iA_i\)、\(m=\min_iA_i\)。有

\[
 -J_0=C_0(A_2-A_1)+B(A_2-A_3)\le S(M-m).
\]

两权严格为正，所以等号当且仅当 \(A_2=M\)、\(A_1=A_3=m\)。全部等号点为 \(A=c(1,1,1)+(0,-J_0/S,0)\)，\(c\in\mathbb R\)。取 \(c>0\) 也给正三元组，故只给仿射约束和正性的最优常数仍为 \(-J_0/S\)。

实际跑动中三组差正是 SM 差。记 \(t_{ik}=2\pi(a_i-a_k)/(b_i^{\rm SM}-b_k^{\rm SM})\)（\(i<k\)）。\(J_0<0\) 等价于 \(t_{12}<t_{23}\)，而 \(t_{13}=(B t_{12}+C_0 t_{23})/S\) 居中。在 \(t\le t_{13}\) 处第 3 支最低，极差为 \(\max(A_1-A_3,A_2-A_3)\)，严格递减。在 \(t\ge t_{13}\) 处第 1 支最低，极差为 \(\max(A_2-A_1,A_3-A_1)\)，严格递增。因此在原物理能窗 \(10^{13}\le\mu/\mathrm{GeV}\le10^{17}\) 中，模型差值的唯一极小点和精确值为

\[
 \mu_{\min}=\mu_0\exp\!\left(\frac{2\pi(a_1-a_3)}{111/10}\right),\qquad
 \Delta_{\min}=-\frac{J_0}{111/10}.
\]

区间复算给 \(239515599630000<\mu_{\min}/\mathrm{GeV}<239515599640000\)，及 \(3.65602709019<\Delta_{\min}<3.65602709021\)。同法在原独立边际矩形的八个角点检验 \(-J_0/S\in(3.609,3.703)\) 和 \(\log_{10}(\mu_{\min}/\mathrm{GeV})\in(14.361,14.397)\)。两被界定量分别是 \(g_i^{-2}\) 的仿射函数，故整盒都满足。 [原高能窗][high-window] · [边际矩形][boundary] · [区间复算][replay]

若进一步把能量域限制为三支绝对逆耦合均正，则 \(\mu_{\min}\) 可取的充要条件是

\[
 \frac{2W_{10}(\mu_{\min})+(2/3)W_{\bar5}(\mu_{\min})}{2\pi}
 <
 a_1-\frac{b_1^{\rm SM}t_{13}}{2\pi}\in(40.41110081092,40.41110081095).
\]

右侧为极小点处最小的 SM 逆耦合，区间用中心边界。给定任意实际光滑背景，固定谱的正质量部分整体随 \(M_{\rm KK}\) 放大。在这个有限窗内，任取一个已有的正标尺，其热迹积分支配更大标尺的积分。支配收敛给 \(W_{10},W_{\bar5}\to0\)，故在允许任意正标尺时存在正逆耦合的锐界见证。若预设 KK 上限，或指定一个过大的普适阈值，正性须用该谱的曝光量判定。原固有时处方的共同曝光量对 \(t\) 非减且凸，因为每层导数为 \(e^{-m^2/\mu^2}\) 并随 \(t\) 增加。三支绝对 \(A_i\) 都凹，\(t=0\) 处均正，因此全正部分是从基点开始的区间。若其上端早于或等于 \(t_{13}\)，且与原能窗相交，极差的下确界在该上端的极限取得，具体上端取决于共同曝光。上述仿射排除在整个原窗仍成立。 [原有限窗及正性约定][boundary] · [区间复算][replay]

## 5. 非中心五阶和乐的剩余规范群

将 \(H\) 在两个定义块内对角化。设 \(m_k,n_k\) 分别为 \(\zeta^k\) 的色、弱重数，则 \(\sum m_k=3,\ \sum n_k=2,\ \sum k(m_k+n_k)=0\bmod5\)。这些带标签重数完全决定共轭类。任意分块酉共轭元可以乘一个与 \(H\) 交换的标量来校正总行列式，故与 \(G_6\) 的共轭类一致。剩余群及其实维为

\[
 Z_{G_6}(H)
 =S\!\left(\prod_{m_k>0}U(m_k)\times\prod_{n_k>0}U(n_k)\right),
 \qquad
 \dim_{\mathbb R}Z_{G_6}(H)=\sum_k m_k^2+\sum_k n_k^2-1 .
\]

\(S\) 表示行列式之积为一。该核连通，因为行列式积在任一非空酉块上有一个圆的截面，并且其余特殊酉部分连通。两个定义块属于 \(G_6\) 的固定分块，即使某个本征值在色、弱中相同，也各自计算重数。每种剩余群的秩为四。 [源群及忠实表示 §4][lift] · [共轭类复算][replay]

| 色重数分拆 | 弱重数分拆 | 剩余群 | 实维 | \(G_6\) 共轭类数 |
| --- | --- | --- | ---: | ---: |
| \(3\) | \(2\) | \(S(U(3)\times U(2))\) | 12 | 5 |
| \(3\) | \(1+1\) | \(S(U(3)\times U(1)^2)\) | 10 | 10 |
| \(2+1\) | \(2\) | \(S(U(2)\times U(1)\times U(2))\) | 8 | 20 |
| \(2+1\) | \(1+1\) | \(S(U(2)\times U(1)^3)\) | 6 | 40 |
| \(1+1+1\) | \(2\) | \(S(U(1)^3\times U(2))\) | 6 | 10 |
| \(1+1+1\) | \(1+1\) | \(U(1)^4\) | 4 | 20 |

计数可在模五内完成。色重数三种分拆各有 \(5,20,10\) 种有标签的指数多重集。弱重数两种各有 \(5,10\) 种。统一平移弱指数 \(k\mapsto k+s\) 保弱分拆，将弱行列式指数加 \(2s\)，所以五个行列式值各占 \(1/5\)。对每种色多重集，行列式条件分别留下 \(1,2\) 种弱多重集。总计 105 类，其中 100 类非中心。非中心最大实维 10，见证为 \(\operatorname{diag}(I_3,\zeta,\zeta^{-1})\)。它保留全色及弱 Cartan，失去两个弱无质量生成元。其它非中心情形也至少失去一组色或弱根矢量。剩余群的匹配须使用其自身无质量规范场和允许的阿贝尔动能矩阵。用破缺前的三个 SM 耦合代入原交汇方程缺少对应的三个无质量规范因子。因此在**完整**等变平坦 \(G_6\) 类内，同时具备原三支规范输入、三个净手征家族和一圈交点的集合为空。

## 6. 仅要求味等变时的交点

若只要求 \(SU(2)\) 味联络的五阶提升，平坦中心线仍可完整保留四维规范群，三重手征核的指标论证也仍适用。原短线的低谱证书给出 \(\sigma=(0,0,1/2,1/2)\)、\(d=1/2\) 所在的必要角窗。取已有相邻步对 Serre 族在这个角上的例子，附加 Wilson 线为单位。此时总中心规范角色为 \(\ell_{1/2}\)，自旋和规范相加后，\(Q,L\) 的角色为零，\(U,D,E_{\rm SM}\) 的角色为 \(\sigma\)。后一角色的 \(C_5\) 轨道有五项。旋转改变了总中心和乐的闭路读数，故拉回背景属于另一个规范等价类。 [原生低谱证书 e93a258ff §§2–4][low-spectrum] · [相邻步对的角色分组][adjacent]

两组一圈系数和为

\[
 B_{\rm odd}=(8/15,8/3,4/3),\qquad B_{\rm even}=(32/15,0,4/3).
\]

记 \(P=(5,3,-8)\)、\(j_A=(23/6,-111/10,109/15)\)。二者线性独立，都消去普适方向，且 \(P\cdot B_{\rm odd}=0\)、\(P\cdot b^{\rm SM}=67\)、\(j_A\cdot b^{\rm SM}=0\)、\(j_A\cdot B_{\rm odd}=-268/15\)。因此在该角和自旋下，三支相等恰要求

\[
 t_*=\frac{2\pi P\cdot a}{67},\qquad
 W_{\rm odd}-W_{\rm even}=-\frac{2\pi J_0}{268/15}.
\]

中心边界给 \(\log_{10}(\mu_*/\mathrm{GeV})\in(14.8260380051,14.8260380053)\)，曝光量差在 \((14.2714702735,14.2714702737)\)。相邻步对证书在固定 \(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\) 的替代族内，以谱收敛和介值定理给出一个光滑内点，公共逆耦合在 \((38,39)\)。该证书用 e93a258ff 的两条标量线 Gram 估计给偶塔谱隙，并给出实际零点对任意固定正容差的交点逼近。精确算术命中仍开放。这里的存在性用的是相邻步对几何及其端点，原单步 Serre 族的交点仍需该族自己的证据。 [相邻步对固定标尺证书 §§3–6][adjacent] · [Gram 估计 §§2–3][low-spectrum] · [另一平凡端点的条件性证明][trivial-boundary] · [一圈方程复算][replay]

以上固定原五塔和原 SM 轻场边界。若另规定基线希格斯必须是同一 Wilson 线下周期的味单态体标量，它的 \(q_H=3\) 使 \(j\ne0\) 时平坦动量零模消失。这个要求涉及另外的轻场实现。原五塔模型中的阈值排除和极差界不依赖于该标量的体谱。原第 39 章的规范及电弱阈值、相互作用手征格点三代、味及质子选择定则、洛伦兹引力及真空尺度四问仍开放，按同一主联络且无事后拟合的验收为 \(0/4\)。 [体希格斯与原场表的范围][higgs] · [《量子计算的几何直觉》§33.9.4][book] · [《Omega 统一》§15.3][omega]

## 7. 复算

在本 replay 目录运行下面的命令。程序用 SHA-256 固定本地输入，复用已有的五步整矩阵及 \(\pi\) 有理区间证书。它用模五指数及有理数逐类核对表示限制、共轭类数、Dirac 系数、仿射等号点、极值的能窗和仅味等变情形的一圈交点条件。对数区间用 \(2\operatorname{artanh}((x-1)/(x+1))\) 的正项级数及有理尾界。全谱同构、三重核及相邻步对交点的解析部分见上文及其原证书。 [复算程序][replay]

~~~sh
python3 -B ch39-cyclic-unbroken-standard-model-universal-multiplets.py
~~~

本次使用 Python 3.12.13，退出码为 0，标准错误为空。含末尾换行的标准输出为 892 字节，SHA-256 为 `90c321c77b5d0f9bb4beddbf649a21288efd226a426db53ffffa57e65cd8068f`。原扭转丛提升、e93a258ff 低谱及相邻步对三份本地程序也分别退出 0。 [本次复算][replay] · [原提升程序][lift-replay] · [低谱程序][low-replay] · [相邻步对程序][adjacent-replay]

~~~text
5 central classes: Q,U,E -> j; D,L -> 2j (mod 5); spin = 0000
color=(3,), weak=(2,): dim=12, classes=5
color=(3,), weak=(1, 1): dim=10, classes=10
color=(2, 1), weak=(2,): dim=8, classes=20
color=(2, 1), weak=(1, 1): dim=6, classes=40
color=(1, 1, 1), weak=(2,): dim=6, classes=10
color=(1, 1, 1), weak=(1, 1): dim=4, classes=20
Dirac beta sums: 10 -> (2,2,2); bar5 -> (2/3,2/3,2/3)
center J0 in (-40.58190070120,-40.58190070118)
sharp spread in (3.65602709019,3.65602709021)
unique minimum: mu/GeV in (239515599630000,239515599640000)
SM inverse coupling at the outer crossing in (40.41110081092,40.41110081095)
input box: minimum spread in (3.609,3.703); log10(mu/GeV) in (14.361,14.397)
flavor-only at d=1/2, spin=0011: Q,L fixed; U,D,E move
flavor-only crossing needs log10(mu/GeV) in (14.8260380051,14.8260380053)
flavor-only crossing needs W_odd-W_even in (14.2714702735,14.2714702737)
~~~

[lift]: ch39-cyclic-lift-of-full-twisted-fermion-bundles.md
[threshold]: https://github.com/the-omega-institute/trureturing-experiments/blob/8e1619cc2c425fd18a24607a84becfabc6ba4fd1/experiments/ch39-omega-research/replay/ch39-uniform-collision-gauge-window-on-interior.md
[spin-source]: https://github.com/the-omega-institute/trureturing-experiments/commit/0a208a2795dbdffd7fd3f398ce9d45cb706135e7
[high-window]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch04-gauge-crossings-and-monotone-barriers.md#sec-ou-ch04-s01
[short]: https://github.com/the-omega-institute/trureturing-experiments/blob/33d7380518bf00d384d59afd3a896b5348af5751/experiments/ch39-omega-research/replay/ch39-hypercharge-from-native-short-flavor-line.md
[low-spectrum]: https://github.com/the-omega-institute/trureturing-experiments/blob/e93a258ff17c1aafaf03cad655971f3cfa9cd962/experiments/ch39-omega-research/replay/ch39-equivariant-low-spectrum-spin-gauge-obstruction.md
[spectrum]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad85f436e6163e9114f81b4718ff6107db6871c0/experiments/ch39-omega-research/replay/ch39-instantonic-collision-twist-spectrum.md
[boundary]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad85f436e6163e9114f81b4718ff6107db6871c0/experiments/ch39-omega-research/replay/ch39-global-finite-energy-dirac-threshold-window.md
[input]: https://arxiv.org/html/2510.01312v2#Sx1.T2
[adjacent]: ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md
[trivial-boundary]: ch39-trivial-flat-boundary-physical-gauge-intersection.md
[higgs]: ch39-uniform-covariant-levels-positive-hypercharge-higgs.md
[book]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q1-action-and-ew
[replay]: ch39-cyclic-unbroken-standard-model-universal-multiplets.py
[lift-replay]: ch39-cyclic-lift-of-full-twisted-fermion-bundles.py
[low-replay]: ch39-equivariant-low-spectrum-spin-gauge-obstruction.py
[adjacent-replay]: ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.py
