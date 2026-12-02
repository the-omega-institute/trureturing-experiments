# 固定 KK 标尺与固定能量下的实际零点近交汇密度

取原五塔、平坦五步度量、自旋 \(0011\)、1 TeV 中心输入，固定 \(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\) 和 \(\mu_*=6.6994323374144089\ldots\times10^{14}\,\mathrm{GeV}\)。首钟 \(u=x\) 取相邻步 Serre 丛，差钟 \(d=x-y\) 给规范平坦角色。记 \(\Delta=\max_i A_i-\min_i A_i\)，其中 \(A_i\) 是在 \(\mu_*\) 处用有限固有时计算的三支一圈逆耦合。定义 \(E_\varepsilon\) 为稳定相位中三支 \(A_i>0\) 且 \(\Delta<\varepsilon\) 的集合。每个稳定相位的五个表示均有三重同手征核。对每个充分小的固定 \(\varepsilon>0\)，按重数编号的实际正黎曼零点命中 \(E_\varepsilon\) 的自然密度 \(\delta(\varepsilon)\) 存在，并等于归一化 Haar 面积。设 \(m_{\max}\) 为半周线上曝光差残差的最大零阶，则
\[
 \delta(\varepsilon)
 = C\,\varepsilon^{1/2+1/m_{\max}}
   + o\bigl(\varepsilon^{1/2+1/m_{\max}}\bigr),
 \qquad 0<C<\infty .
\]
下文给出 \(C\) 的有限维积分公式。全部半周根都位于稳定区，根数有限，两半周期各至少有一个奇数阶根。根数、最大零阶及 \(C\) 的数值还有待确定。严格交汇子集的自然密度为零。[固定能量的半周刚性][rigid] · [相邻步族的存在性、谱与正性][adjacent] · [实际零点等分布][haar]

## 1. 相邻步族在实际度量上的解析性

设 \(v_1,\ldots,v_4=e_1,\ldots,e_4\)、\(v_5=-\boldsymbol 1\)，令 \(Rv_i=v_{i+1}\) 并置 \(w_i=v_i+v_{i+1}\)。底空间 \(X=\mathbb R^4/\mathbb Z^4\) 及 \(G_0=I-\boldsymbol 1\boldsymbol 1^{\mathsf T}/5\) 固定。把极化 \(f\) 投影到逆物理取向的自对偶子空间，得 \(f_+\)，取 \(\omega=\sqrt2 f_+/|f_+|\)，由 \(G_0(Jv,w)=\omega(v,w)\) 定 \(J\)。这给出与 \(G_0\) 相容且被 \(R\) 保持的固定平坦 Kähler 数据。\(u\) 是实直线 \(u\mapsto uw_i\) 上的坐标。对任何非整数 \(u_0\)，以 \(J\) 的复标量乘法延拓为 \(z\mapsto [zw_i]\)，在 \(u_0\) 附近是五个互异的全纯图。五步差的本原性保证整个实圆上仅整数处有碰撞。[相邻步族 §1][adjacent] · [Kähler 形式的归一化与相容性 §1][serre]

取相邻步构造的 \(L=L_0\otimes\chi\)。在这样的复参数小盘中，取值对偶的 \(C_5\) 不变部分是一条全纯线。全局 \(H^0(K_XL^2)\) 无不变部分，因此该线全部位于 Serre 关系核。取局部非消失生成元，各自由轨道点的留数均非零，得到 \(X\) 与小盘乘积上的全纯向量丛 \(\mathcal E\)，纤维是相邻步扩张 \(0\to L^{-1}\to E_u\to LI_{Z(u)}\to0\)，其中 \(Z(u)=\{[uw_i]\}\)。其相对行列式有等变平凡化。\(u\mapsto E_u\) 因而确实由此全纯族沿实参数限制而来。[相邻步族 §1 的等变取值与局部自由判据][adjacent]

在一个稳定实相位 \(u_0\) 上固定行列式归一的 HYM 度量 \(h_0\)。用有限个局部全纯丛标架逐点把 \(E_{u_0}\) 识别到 \(E_u\)。在 \(X\) 上用与 \(u\) 无关的光滑单位分解加权这些纤维映射。和映射在 \(u_0\) 是恒等，缩小参数盘可处处取逆。按行列式平凡化除以接近 \(1\) 的平方根可保持行列式。局部标架在单位分解的紧支集上可用参数 Cauchy 估计，因此该识别及拉回的 Dolbeault 算子实解析地取值于所需有限阶空间 Hölder 范数。写附近度量 \(h=h_0 e^S\)，其中 \(S\) 为 \(h_0\)-Hermitian 无迹端同态。把 \(i\Lambda_\omega F(\bar\partial_u,h)\) 以 \(e^{S/2}\) 共轭到固定的无迹 Hermitian 空间。Chern 联络公式由空间微分、矩阵乘积、求逆和指数构成，给出 \(C^{k,\eta}\to C^{k-2,\eta}\) 的实解析方程，取 \(k\ge4\)。在 \(S=0,u=u_0\) 的度量线性化是端同态的 Dolbeault Laplacian，采用正号约定。它自伴椭圆，核为全纯端同态的无迹 Hermitian 部分，由稳定性为零。Schauder 理论给可逆性，实解析隐函数定理给 \(S(u)\)。经 \(e^{S(u)/2}\) 识别到固定 Hermitian 丛后，酉联络系数也实解析。HYM 唯一性使这一局部解给出原联络的规范类，并使 \(C_5\) 提升保联络。无迹原始 \((1,1)\) 曲率在复取向下反自对偶，故在物理取向下自对偶。[相邻步族 §§2–3][adjacent] · [同一 Kähler 模型中的 HYM 线性化 §4][heat-law] · [Uhlenbeck–Yau][uy]

## 2. 有限时间全热迹的实解析性

用秩二味丛算子 \(H_c(u,y)=\nabla_{c,y}^*\nabla_{c,y}/(4\pi^2)\)，\(c=\mathrm o,\mathrm e\) 两中心的平坦角色分别为 \(0,e/2\)，\(e=e^3-e^4\)。\(y\) 表示额外加在单位协向量 \(e/\sqrt2\) 上的角色。负手征的两份味算子消去原曝光积分的 \(1/2\) 因子。稳定性排除平行截面，扭转保持指标 \(3\)，所以
\[
 W_c(u,y)=\int_a^b\operatorname{Tr} e^{-\tau H_c(u,y)}\,\frac{d\tau}{\tau},
 \qquad a=(M_{\rm KK}/\mu_*)^2,\quad b=(M_{\rm KK}/10^3\,\mathrm{GeV})^2
\]
计入完整正质量塔。各平坦中心线可固定在同一基准角色丛上，附加扭转只加零阶常系数。以下以任一稳定实参数和任一实角色为中心证明二变量联合实解析。[相邻步族 §3][adjacent] · [半周刚性 §1][rigid]

在上一节的酉识别下，Hilbert 空间固定，闭二次型的公共域为 \(H^1\)，实参数的算子域为 \(H^2\)。联络系数与其共轭在实参数上分别实解析，故型 \(q_{u,y}(\phi,\psi)\) 在公共域上可对两参数作复化，得到有界的全纯型扰动。记基准算子与二次型为 \(H_{\rm ref},q_{\rm ref}\)。小复多圆盘上可取
\[
 |(q_z-q_{\rm ref})[\phi]|
 \le \tfrac12 q_{\rm ref}[\phi]+C_0\|\phi\|^2,\qquad
 \operatorname{Re}q_z[\phi]\ge\tfrac12 q_{\rm ref}[\phi]-C_0\|\phi\|^2 .
\]
确实，度量及主符号固定，扰动项由实解析的有界乘子和至多一阶导数组成。缩小多圆盘，结合 Cauchy–Schwarz 即得上述相对型界。复化的是实解析型的系数，包括原式中共轭系数的各自延拓。

投影到 \(H_{\rm ref}\) 的前 \(N\) 个本征态，得全纯矩阵 \(H_N(z)\)。每个 \(\tau>0\) 的矩阵热迹及其 \([a,b]\) 积分均全纯。用酉 Schur 分解，把每个复本征值实部写成 \(\operatorname{Re}H_N\) 在一个正交基矢上的期望。标量 Jensen 和实部比较给出
\[
 \sum_k e^{-\tau\operatorname{Re}\lambda_{k,N}}
 \le \operatorname{Tr}e^{-\tau\operatorname{Re}H_N}
 \le e^{bC_0}\operatorname{Tr}e^{-(a/2)H_{\rm ref}},
 \qquad a\le\tau\le b.
\]
因 \(a>0\)，基准味算子的热迹受原平坦格和支配，右边有限。这个界允许复矩阵有重根和 Jordan 块。实参数上，基准截断在公共型域稠密，Rayleigh–Ritz 使每个有序截断本征值递减到真实本征值。对热迹及带 \(d\tau/\tau\) 的积分取正项单调极限，得到真实全谱。局部有界的全纯截断序列由 Montel 定理具有局部一致收敛的子列。所有全纯极限都在实参数开矩形上等于真实热迹或真实曝光积分，逐变量恒等定理使这些极限唯一。故每个有限正时间的真实热迹以及 \(W_c\) 联合实解析。这个论证用到完整谱的复热迹包络，允许有序本征值交换。[半周刚性 §5 的有限矩阵热迹估计][rigid] · [相邻步族 §3 的全谱热迹包络][adjacent]

## 3. 整个首钟周期的半周根

令 \(t=d-1/2\) 为半周附近的实局部坐标，定义
\[
 F(u)=W_{\rm o}(u,0)-W_{\rm e}(u,0)-W_*,
 \qquad W_*=14.27147027368415741\ldots .
\]
由上节，\(F\) 在每个稳定开区间实解析。整个 \(0<u<1\) 上，非稳定相位恰为轨道落在 \(\Theta_j=\Theta_0+jT\) 的相位，\(T=(4,3,2,1)/5\)，\(j\in\mathbb Z/5\)。五图互异，任两张不同 theta 平移的交长为二，所以含轨道的平移唯一。其被 \(R\) 保持，故属于这五张平移。全纯直线 \(z\mapsto[zw_1]\) 对过 \(0\) 的三张有横截，其余两张避开 \(0\)。每个拉回除子离散，因而实紧区间 \([0,1]\) 上合计只有有限个命中。\(u+1\) 与 \(u\) 给同一组图，且相对不变扩张类线只以非零标量为选择。\(u=1\) 附近以 \(u-1\) 重写相邻步碰撞的局部族，给出与 \(0\) 相同的平坦双对偶及缺陷循环。[相邻步族 §§1–2][adjacent] · [碰撞定理在另一端的局部提升][heat-law]

Buchdahl–Teleman–Toma 的 Donaldson–Uhlenbeck 连续性在每个有限例外上给定平坦分次双对偶和有限泡点循环。固定序号的扭转协变谱收敛到对应平坦谱，联合角色变化也允许。具体地，避开泡点切断极限本征截面给 min–max 上界。反向用统一 Kato–Sobolev 界保住 \(L^2\) 质量，从泡点外的 Rellich 收敛和能量下半连续性得下界。统一热迹尾界再把逐序号的极限传给整个 \([a,b]\) 积分。故 \(W_c(u,y)\) 与耦合差在这些例外上有连续延拓，包括从光滑侧趋于零的塔层。[相邻步族 §§2–4][adjacent] · [Buchdahl–Teleman–Toma 定理 2.2][btt]

沿 \(t=0\)，每个例外的极限 \(F\) 严格有号。

- \(u\equiv0\bmod 1\) 的碰撞双对偶为 \(P_1\oplus P_{-1}\)，缺陷循环为 \(3[0]\)。在非零 theta 例外且 \(j\ne0\) 时，双对偶亦为非平凡平坦 \(P_j\oplus P_j^{-1}\)。两中心的平方隙均至少 \(3/40\)，两组全塔权各小于 \(10^{-25}\)，故 \(F<-14\)。
- \(j=0\) 的双对偶平坦平凡，含 \(u=1/2\)。四个奇塔极限零层在原秩四热迹中贡献 \(4\log(\mu_*/10^3\,\mathrm{GeV})>108\)。偶塔及奇塔重谱各小于 \(10^{-170}\)。因此极限曝光差大于 \(108\)，\(F>93\)。[相邻步族 §§2–4 与其有限窗口复算][adjacent]

稳定分量的每个端点都由这些有限例外给出，端点邻域内 \(F\) 因连续性保持非零。每个稳定分量上 \(F\) 因而无法恒为零，实解析零点均孤立且为有限阶。由紧致性以及例外处严格非零，整首钟周期上只有有限个根 \(u_j\)。两半周期各有符号改变，故在 \((0,1/2)\) 与 \((1/2,1)\) 各至少有一个奇数阶根。这里分别使用两端的相位提升及整周期稳定判据。

## 4. 耦合投影与二次控制

记剩余向量 \(D=(A_1-A_3,A_2-A_3)\)，用
\[
 \|(p,q)\|_{\Delta}=\max(|p|,|q|,|p-q|)
\]
读出 \(\Delta=\|D\|_\Delta\)。奇塔群迹 \(B_{\rm o}=(8/15,8/3,4/3)\)，偶塔合计 \(B_{\rm e}=(32/15,0,4/3)\)，两者之和与 \((1,1,1)\) 平行。固定能量消元给
\[
 D(u,0)=vF(u),\qquad
 v=\frac1{2\pi}(4/5,-4/3),\qquad c_F=\|v\|_\Delta=\frac{16}{15\pi}.
\]
原投影 \(P=(5,3,-8)\) 等于在 \(D\) 上取 \((5,3)\cdot D\)，在 \(t=0\) 对每个 \(u\) 恒为零，包括连续延拓的例外。五塔实际传入的角色偏移为 \(q_r\sqrt2\,t\)，\(q_r\) 依 \(Q,U,D,L,E\) 为 \(1,-4,2,-3,6\)。平坦中心的实结构与 \(SU(2)\) 味反酉把附加角色翻号，所以每个 \(W_c(u,y)\) 对 \(y\) 偶，\(D\) 对 \(t\) 偶。[相邻步族 §4][adjacent] · [半周刚性 §1][rigid]

对效力范围内的全部光滑背景，刚性证书给 \(\Delta>230000\,t^2\)（\(0<|t|<1/4000\)），且带外 \(\Delta>0.02\)。在 \(\Delta\le0.02\) 的非中心点，证书还给 \(P\cdot A>(6000000/\pi)t^2\)。对当前族，把上两式在 \(t=0\) 的零点取极限。令 \(w_j=\tfrac12\partial_t^2D(u_j,0)\)，则
\[
 (5,3)\cdot w_j\ge6000000/\pi,\qquad
 \|w_j\|_{\Delta}\ge 230000 .
\]
特别地，\(v,w_j\) 线性独立。若 \(\widehat B_r=(B_{r,1}-B_{r,3},B_{r,2}-B_{r,3})\)，该模型的二次系数亦可写成
\[
 w_j=-\frac1{2\pi}\sum_r q_r^2\widehat B_r\,\partial_y^2 W_{c_r}(u_j,0),
\]
其中 \(c_r\) 是各塔中心。稳定族的解析性用于定义并连续比较这些系数，刚性证书的下界逐个背景成立。[半周刚性 §§1、6][rigid]

另有显式局部上界。只要求 \(\Delta(u,0)\le0.02\) 并固定该背景，再让 \(t\) 走在管 \(|t|<1/4000\) 内。原证书在中心给首能量 \(s>9\times10^{-8}\)。式 (6) 的压缩乘积满足
\[
 s^2\le\mathcal D(y^2)\le (s+y^2)^2,\qquad
 0\le \log(\mathcal D(y^2)/s^2)\le 2y^2/s.
\]
合用式 (6)、(7)，可得奇中心总曝光变化小于 \(2.23\times10^7 y^2\)，偶中心小于 \(10^{-18}y^2\)（\(y\ne0\)，各在该塔证书的角域）。群迹权重按 \(q_r^2\) 加权的极差和为奇塔 \(118/15\)、偶塔 \(728/15\)。由 \(\|\cdot\|_\Delta\) 的三角不等式得
\[
 \|D(u,t)-D(u,0)\|_\Delta
 \le M t^2,\qquad M=56\,000\,000 .
\]
所以 \(\Delta(u,t)\le c_F|F(u)|+Mt^2\)。反向有 \(c_F|F(u)|\le(1+M/230000)\Delta(u,t)\) 与 \(t^2\le\Delta(u,t)/230000\)。这给出根附近 \(\Delta(u,t)\asymp |F(u)|+t^2\)。[半周刚性 §§2、4–5][rigid] · [群迹和常数复算][replay]

## 5. 首项系数与指数

半周刚性迫使任何 \(\Delta\to0\) 的稳定相位序列满足 \(t\to0\)。若取首钟的收敛子列，联合连续延拓及 \(\Delta(u,0)=c_F|F(u)|\) 迫使其极限为某个稳定根。故充分小的容差下，整个亚水平集落在有限份互不相交、完全稳定的根邻域。每个根的公共逆耦合在 \((38,39)\)，可令所有邻域保持 \(A_i>0\)。在这些邻域中，相交条件就是 \(\Delta<\varepsilon\)。[相邻步族 §5 的公共逆耦合界][adjacent] · [半周刚性 §6][rigid]

令 \(h=u-u_j\)，\(m_j\ge1\) 为 \(F\) 的零阶，\(a_j=F^{(m_j)}(u_j)/m_j!\ne0\)。Taylor 展开和偶性给
\[
 D(u_j+h,t)=a_j v h^{m_j}+w_j t^2+
 O\bigl(|h|^{m_j+1}+|h|t^2+t^4\bigr).
\]
比较式把局部亚水平集限制在 \(|h|\lesssim\varepsilon^{1/m_j}\)、\(|t|\lesssim\sqrt\varepsilon\) 内。作 \(h=\varepsilon^{1/m_j}X,\ t=\sqrt\varepsilon\,Y\)，则 \(D/\varepsilon\) 在任意固定有界盒上一致趋于 \(a_j vX^{m_j}+w_jY^2\)。极限模型的单位亚水平集包含原点的一个邻域，且由 \(v,w_j\) 线性独立而有界。其边界包含于有限个多项式水平集，对应三个线性差各取 \(\pm1\)，它们在原点均不成立，故各有面积零。支配收敛可在同时含模型与缩放后亚水平集的固定盒上应用。Haar 在这两个实坐标上是 \(du\,dt\)，因此根 \(u_j\) 的局部面积为 \(C_j\varepsilon^{1/2+1/m_j}+o(\varepsilon^{1/2+1/m_j})\)，其中
\[
 C_j=\int_{\mathbb R^2}\mathbf 1
     \{\|a_jvX^{m_j}+w_jY^2\|_\Delta<1\}\,dX\,dY,\qquad
 C=\sum_{m_j=m_{\max}} C_j .
\]
每个 \(C_j\) 严格为正且有限。若要按根系数复算此积分，可取 \(s=X^{m_j}\)、\(r=Y^2\)，在 \(\|a_j v s+w_jr\|_\Delta<1,\ r\ge0\) 的多边形上积分。奇阶的权为 \(|s|^{1/m_j-1}r^{-1/2}/m_j\)，允许 \(s\) 正负。偶阶限制 \(s\ge0\)，把权改为 \(2s^{1/m_j-1}r^{-1/2}/m_j\)。

因而 \(1/2<1/2+1/m_{\max}\le3/2\)，后一个等号等价于全部根简单。单凭刚性，所有 \(0<\varepsilon\le0.02\) 的面积已至多为 \(2\sqrt{\varepsilon/230000}<0.004171\sqrt\varepsilon\)。也有只用局部一阶光滑和差钟偶性的下界。任取一根的稳定小区间，令 \(L=\max(1,\sup|F'|)\)，使其中 \(\Delta(u,0)\le0.02\)。充分小的 \(\varepsilon\) 下，矩形 \(|h|<\varepsilon/(2c_F L),\ |t|<\sqrt{\varepsilon/(2M)}\) 全部命中，故面积至少为 \(2\varepsilon^{3/2}/(c_F L\sqrt{2M})\)。[半周刚性下界][rigid] · [显式常数与局部积分范例][replay]

## 6. 实际编号的自然密度

令 \(\vartheta_D=\arccos(1-D/1734)\)。对按重数编号的全部正非平凡黎曼零点纵坐标 \(\gamma_n\)，用
\[
 (x_n,y_n)=
 \frac{\gamma_n}{2\pi}
  (\vartheta_{724}-\vartheta_{244},\vartheta_{804}-\vartheta_{244})\pmod1,
 \qquad (u_n,d_n)=(x_n,x_n-y_n).
\]
原双钟的每个非平凡 Weyl 字符有非零频率，这是三相位分属不同虚二次域且各为无限阶的结果。Landau 公式和 Ford–Zaharescu 的离线计数估计给每个固定频率的编号平均趋零，并处理末端同高度的重数。整数坐标变换保归一化 Haar 测度。此输入定理无条件，包含临界线外的实际零点。[固定原双钟的逐字符证明][haar] · [Ford–Zaharescu][fz]

固定足够小的 \(\varepsilon>0\)，先用第 5 节的紧致性把闭亚水平集置于所选的连接稳定根邻域内部。边界位于 \(\Delta=\varepsilon\)，包含于 \(A_i-A_k=\pm\varepsilon\) 的有限并。每个差在所在邻域的根处为零，因此每个移位的实解析函数在该连通邻域都非恒零，其零集面积为零。严格和闭容差事件遂同为 Jordan 可测，也有同样的 Haar 面积。由 Weyl 等分布，
\[
 \lim_{N\to\infty}\frac1N
 \#\{1\le n\le N:(u_n,d_n)\in E_\varepsilon\}
 =\operatorname{Haar}(E_\varepsilon).
\]
先固定 \(\varepsilon\) 取 \(N\to\infty\)，再令 \(\varepsilon\downarrow0\)。严格交汇只可能在有限集合 \(\{(u_j,1/2)\}\) 发生，集合本身也是 Haar 零测的 Jordan 集，故实际编号精确交汇的密度为零。是否曾有 \(\gamma_n=(2k+1)\pi/(\vartheta_{804}-\vartheta_{724})\) 且首钟正好等于某个 \(u_j\) 仍开放。[半周刚性的实际零点必要条件][rigid] · [固定原双钟的自然密度][haar]

半周刚性量化适用范围内的任意光滑荷三 \(C_5\) 等变自对偶背景。整周期的泡端判定、首钟实解析性、有限根与密度首项量化的是这里指定的相邻步 Serre 族。对仅给出光滑参数化的任意背景，首钟残差可能有无限阶零点，根数和首钟的亚水平集宽度需要另外控制。本结果使用规范零模、中心低能输入及一圈有限固有时处方。两圈规范与电弱尺度、相互作用格点的手征三代、汤川与质子稳定、引力与暗能量仍是原章的四个开放问题，同一主联络无事后拟合的判据仍为 \(0/4\)。[《量子计算的几何直觉》§33.9][book] · [《Omega 统一》§15.3][omega]

## 7. 有限复算

半周刚性的归档版本为 `ab213f6a2ff2aae3d13d4604dbabff40f1ca3252`。任务给出的归档短号 `013963d0d` 在指定本地证书中未能对应到具体文件，复算身份以程序中固定的证书路径和 SHA-256 为准。[半周刚性的归档版本][rigid-release]

在本目录用 Python 3.12.13 与 python-flint 0.9.0 执行下面的命令。程序核对本地固定来源的 SHA-256，直接调用相邻步证书与半周刚性证书，再核对群迹、二次上界和 Haar 上界。局部范例 \(D_m(X,Y)=(3X^m+Y^2,-5X^m+Y^2)\) 的单位亚水平集满足 \(|X^m|<1/8\)。在 \(X^m\) 的非负、负分支上，\(Y^2\) 上界分别为 \(1-3|X^m|\)、\(1-5|X^m|\)。单线程 256 位 Arb 用 4096 等分的单调积分上下和核对面积，并对 \(m=1\) 核对原函数。范例的 \(m\) 和面积是该多项式的有限复算结果，实际 HYM 族的 \(m_j,a_j,w_j\) 由第 1–5 节的解析定义给出。[复算程序][replay]

~~~sh
python3 -B ch39-actual-zero-density-asymptotics-near-half-turn-crossings.py
~~~

实测退出码为 0，标准错误 0 字节，标准输出 2772 字节，SHA-256 为 `05ada300f93b5af5f37b06279368333df577498a40192d9754e49c037297f224`。末三行如下。

~~~text
local model m=1: exponent 3/2, unit sublevel area in (0.43025, 0.43030)
local model m=2: exponent 1, unit sublevel area in (1.31999, 1.32007)
local model m=3: exponent 5/6, unit sublevel area in (1.86277, 1.86292)
~~~

[rigid]: ch39-fixed-energy-half-turn-rigidity-all-smooth-phases.md
[rigid-release]: https://github.com/the-omega-institute/trureturing-experiments/blob/ab213f6a2ff2aae3d13d4604dbabff40f1ca3252/experiments/ch39-omega-research/replay/ch39-fixed-energy-half-turn-rigidity-all-smooth-phases.md
[adjacent]: ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md
[haar]: ch39-actual-zero-native-gauge-threshold-resonance-density.md#haar-面积就是实际编号密度
[serre]: ch39-cyclic-serre-punctual-charge-two.md
[heat-law]: ch39-actual-zero-heat-spectrum-collision-law.md
[uy]: https://doi.org/10.1002/cpa.3160390714
[btt]: https://arxiv.org/abs/1612.09451
[fz]: https://arxiv.org/abs/math/0405459v2
[book]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#153-四座精炼的开放问题路标
[replay]: ch39-actual-zero-density-asymptotics-near-half-turn-crossings.py
