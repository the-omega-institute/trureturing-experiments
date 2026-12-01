# 循环 Serre 荷三族在整周相位的曲率浓缩

固定五步标记四环面的实际度量 \(G_0\)、循环主极化 \(L\) 和原贝伦德首钟。令 \(A_t\) 为五点 Serre 扩张在每个实相位 \(t\notin\mathbb Z\) 给出的 \(SU(2)\) 联络。曲率范数采用基本表示负迹与标准二形式范数。当相位趋于整周时，
\[
 |F_{A_t}|^2\,dV_0\rightharpoonup 24\pi^2\delta_0,\qquad
 \|F_{A_t}\|_\infty\longrightarrow\infty,\qquad
 \int_X|\nabla_{A_t}F_{A_t}|^2\,dV_0\longrightarrow\infty .
\]
原点是唯一的 Uhlenbeck 浓缩位置，失荷为三。每个序列都可抽出子序列，在原点外按规范光滑收敛到同一对互逆五阶酉角色组成的平坦底。结果覆盖每条逼近整周的合格实际零点子序列。重标度后的泡数、相对尺度和轮廓仍待确定。[指定族来源 ff182336f][ff] · [指定族来源 968d192c8][968] · [复算程序][replay]

## 1. 固定数据与实际联络

取 \(X=\mathbb R^4/\mathbb Z^4\)，\(G_0=I_4-\mathbf1\mathbf1^{\mathsf T}/5\)，\(v_j=R^je_1\)（\(0\le j<5\)）。四个基步之后第五步为 \(-\mathbf1\)。令 \(S=\sqrt5*_{\rm phys}\) 作用于常系数二形式，分量依次为 \(12,13,14,23,24,34\)。令 \(f=(0,1,-1,0,1,0)\)，\(f_+=(f-Sf/\sqrt5)/2\)，取 \(\omega=\sqrt2 f_+/|f_+|_{G_0}\) 和 \(G_0(Ju,w)=\omega(u,w)\)。\(J\) 的复取向反于物理取向，\(f^2=\int_{X,J} f\wedge f=2\)。\(L\) 是 \(f\) 类中唯一循环不变的对称线丛，\(\Theta\) 是其唯一 theta 除子。共振源提供标记和度量，首枚零点及全相位证书固定这里的 \(J,L\) 和轨道。[秩五源文 b4268aef][source] · [该源复算][source-py] · [固定实验树 c93ba236][tree] · [首枚五点证书][first] · [全相位证书 §§1–5][phase]

设 \(Z_t=\{t v_j\bmod\mathbb Z^4\}\)。对任意实 \(t\notin\mathbb Z\)，五点互异，任选四点的 \(L^2\) 截面取值是同构。因 \(K_X\simeq\mathcal O_X\)，Serre 扩张空间为五点取值的对偶核，维数一。其非零类在每点的局部分量都非零，给出局部自由层
\[
 0\longrightarrow L^{-1}\longrightarrow E_t\longrightarrow LI_{Z_t}\longrightarrow0 .
\]
在实际 \([\omega]\) 下，任意非零有效除子的面积至少为 \(f\cdot\omega\)，达到最小面积的除子是 \(\Theta\) 的平移。四点取值同构与平方定理排除了此类平移含 \(Z_t\)，从而 \(E_t\) 斜率稳定。固定平凡行列式后的 HYM 联络按酉规范唯一，在复取向下 ASD，在物理取向下 SD。\(\det E_t\simeq\mathcal O_X\)，复取向下 \(c_2(E_t)=5-f^2=3\)，\(c_2(E_t\otimes L)=3+f^2=5\)。物理取向的 \(\int\mathrm{ch}_2(E_t)=3\)，故曲率能量恒为 \(24\pi^2\)。张量 \(L\) 后，由 \(H^0(L^2I_{Z_t})=0\) 得 \(H^0(E_t\otimes L)=\mathbb C\)，生成截面的零概形恰是 \(Z_t\)。[全相位证书 §5][phase] · [小面积除子及稳定性][punctual] · [Serre 构造，Huybrechts–Lehn 第 5.1.1 定理][hl] · [Uhlenbeck–Yau 主定理][uy]

## 2. 五点平坦极限

取趋于零的有号相位 \(u=t-m\)，其中 \(m\in\mathbb Z\)。每个 \(v_j\) 为整向量，故所有点都可用 \(uv_j\) 在原点附近提升。取线性全纯坐标 \((x,y)\)，使 \(R(x,y)=(\zeta x,\zeta^3y)\)，\(\zeta=\exp(2\pi i/5)\)。切权 \(1,3\) 由 \(f(v_j,v_{j+2})=1\) 给出。在五坐标和为零的表示里，\(e_1\) 投到每个非平凡 Fourier 模都有非零系数，因此轨道点精确为 \((a u\zeta^j,b u\zeta^{3j})\)，其中 \(ab\ne0\)。将 \(u\) 复化到小圆盘 \(\Delta\)，五条图的平坦闭包由下列三个关系定义。
\[
 y^2=\frac{b^2}{a}u x,\qquad
 x^3=\frac{a^3}{b}u^2 y,\qquad x^2y=a^2b u^3 .
\]
每次代换都降低 \(x,y\) 的总次数，余下 \(1,x,y,x^2,xy\)。对 \(u\ne0\)，这五列的取值是非零列因子乘五阶 Fourier 矩阵，列权依次为 \(0,1,3,2,4\)。因此基元在 \(\mathbb C[u]\) 上自由，且该商环嵌入一般纤维的五点取值环。限制到 \(\Delta\) 给有限平坦族 \(\mathcal Z\)。特殊纤维满足
\[
 I_{Z_0,0}=(y^2,x^3,x^2y),\qquad
 \operatorname{length}(Z_0)=5,\qquad
 \operatorname{Soc}(\mathcal O_{Z_0})=\langle x^2,xy\rangle_{\mathbb C}.
\]
理想有三个最小生成元，且 socle 维数二，故这个零概形在光滑曲面上无法由两项正则序列切出。[切权计算][punctual] · [有限乘法与 Fourier 复算][replay]

## 3. 光滑极限的概形障碍

若 \(u_n\to0\)、\(u_n\ne0\) 的某子序列在全 \(X\) 按规范光滑收敛，极限 \(A_\infty\) 仍为原取向 SD，荷为三。常系数代表给 \(S\) 是整矩阵且 \(S^2=5I\)。有理二形式若 SD，便满足 \(Sc=\sqrt5c\)，故 \(c=0\)。可约 \(SU(2)\) SD 联络会酉分裂为两条互逆线。线曲率是调和 SD，其整陈类只能为零，遂使荷为零。于是荷三的 \(A_\infty\) 不可约，在同一 \(J\) 上诱导斜率稳定的 \(E_\infty\)。[度量、Hodge 星及斜率界][first] · [Hermitian–Einstein 与多稳定性][uy]

把生成截面 \(s_n\in H^0(E_{t_n}\otimes L)\) 作 \(L^2\) 单位归一。给 \(L\) 固定平移不变曲率的 Hermitian 度量。光滑规范收敛使 \(\bar\partial_n^*\bar\partial_n\) 的椭圆常数和各阶系数界一致。椭圆估计与紧嵌入给进一步子序列 \(s_n\to s_\infty\) 于 \(C^\infty\)，且 \(\|s_\infty\|_2=1\)。在原点附近使用 \(E_\infty\otimes L\) 的全纯框表示光滑规范下的 \(s_n\)，写其分量为 \(q_n\)。移动的方程为 \(\partial_{\bar z_i}q_n=-B_{n,i}q_n\)，其中 \(B_{n,i}\) 及其一阶导数一致有界。

对五个零取离散 Fourier 均值 \(\frac15\sum_j\zeta^{-kj}q_n(a u_n\zeta^j,b u_n\zeta^{3j})=0\)。以下 Taylor 余项对 \(n\) 一致。

- 权 \(k=0\) 消去所有一次项，给 \(q_n(0)=O(|u_n|^2)\)。
- 权 \(1,3\) 的一次项分别只有 \(x,y\) 的全纯导数。除以 \(u_n\) 得 \(\partial_xq_n(0),\partial_yq_n(0)=O(|u_n|)\)。反全纯一次导数由方程给 \(O(|u_n|^2)\)。
- 对方程求一次导数，得到含反全纯变量的所有二阶系数为 \(O(|u_n|)\)。因此在权 \(2,4\) 的和中，含反全纯变量的一次项和二次项总共为 \(O(|u_n|^3)\)。全纯二次项 \(x^2,xy,y^2\) 的权分别为 \(2,4,1\)。分取权 \(2,4\) 并除以 \(u_n^2\)，得 \(\partial_x^2q_n(0),\partial_x\partial_y q_n(0)=O(|u_n|)\)。

因此 \(s_\infty\) 的两个全纯分量在 \(1,x,y,x^2,xy\) 上的系数全为零，等价于两个分量都属于 \(I_{Z_0,0}\)。零概形于是包含整个 \(Z_0\)。若 \(s_\infty\) 有非零除子 \(D\)，其在 \(E_\infty\) 中的饱和子线 \(L^{-1}(D)\) 面积至少为零，和稳定性矛盾。余维二的秩二截面零概形为局部完全交，长度等于 \(c_2(E_\infty\otimes L)=5\)。包含关系和相等长度强制它等于 \(Z_0\)，和第 2 节矛盾。[小面积除子的量词][punctual] · [Serre 截面与第二陈类][hl]

## 4. 延拓扩张类与计算平坦底

在原点取 \(L^2\) 的循环不变全纯框，用全局常系数体积形式辨认 \(K_X L^2\) 与 \(L^2\)。在函数拉回 \(r\mapsto r\circ R\) 的约定下，\(H^0(L^2)\) 的四个权是 \(0,1,2,4\)，相对第 2 节的基缺少 \(y\) 所在的权 \(3\)。所以取 \(y\) 系数的 \(\mathcal O_\Delta\)-线性泛函 \(\lambda\) 湮灭所有全局截面的限制。在 \(u\ne0\) 时它精确为
\[
 \lambda_u(r)=\frac{1}{5bu}\sum_{j=0}^4\zeta^{-3j}r(a u\zeta^j,b u\zeta^{3j}).
\]
在平坦基中 \(\lambda_u(y)=1\)，其余四项为零，故在 \(u=0\) 也有定义。[四个拉回权][phase] · [对偶权的独立计算][punctual]

在 \(X\times\Delta\) 上，\(\mathcal Z\) 为有限平坦、余维二的 Cohen–Macaulay 子空间。令 \(p:X\times\Delta\to\Delta\)。相对 Serre 对偶给
\[
 p_*\mathcal E xt^2(\mathcal O_\mathcal Z,L^{-2})
       \simeq (p_*(K_X L^2|_\mathcal Z))^\vee .
\]
局部也可用 Koszul 计算。将坐标缩放为 \(\xi=x/a,\eta=y/b\)，以 \((\xi^5-u^5,\eta^5-u^5)\) 的完全交包住 \(\mathcal Z\)。其长度二十五的自由商在基 \(\xi^i\eta^j\)（\(0\le i,j<5\)）上以 \([\xi^4\eta^4](gh)\) 给出完美配对。Koszul 换环公式把局部 Ext 模变成从 \(\mathcal O_\mathcal Z\) 到完全交商的模同态，再由该配对得到 \(\mathcal O_\Delta\)-对偶。一般纤维的取系数配对等于对二十五个根用 Jacobian \(25\xi^4\eta^4\) 加权的留数，与逐点 Serre 对偶相容。完全交商和五点商对参数都自由，对偶辨认自然且与取纤维交换，因而一并确定特殊纤维上的扩张类。因 \(H^1(X,L^{-2})=0\)，理想列的 Ext 正合序列把扩张类辨认为取值映射的对偶核。具体地，\(\lambda\) 的障碍在 \(H^2(X,L^{-2})\otimes\mathcal O(\Delta)\) 中，在穿孔盘上由逐点 Serre 对偶为零，故全盘为零。两端均对 \(\Delta\) 平坦，所得中间层 \(\mathcal E\) 也平坦，扩张列逐纤维正合。非零实参数上 \(\lambda_u\) 的五个局部分量全非零，故 \(\mathcal E_u\simeq E_t\)。[Serre 扩张与双对偶][hl] · [有限态射与局部对偶][duality]

令 \(W\) 为原点的长二概形，\(I_{W,0}=(x,y^2)\)。在特殊纤维基中，乘法配对 \((r,s)\mapsto\lambda_0(rs)\) 只在 \((1,y),(y,1)\) 上为一，其零化子为 \(\langle x,x^2,xy\rangle\)。所以 \(\lambda_0\) 来自 \(\mathcal O_W\) 上取 \(y\) 系数的泛函。它在 \(W\) 的 socle 上非零，给出局部自由的 Serre 中间层 \(E_W\)。对偶核的自然性表明 \(\mathcal E_0\) 是 \(E_W\) 的扩张沿 \(L I_{Z_0}\hookrightarrow L I_W\) 的拉回。因此
\[
 \mathcal E_0^{**}=E_W,\qquad
 \operatorname{length}(E_W/\mathcal E_0)=5-2=3,\qquad c_2(E_W)=2-f^2=0 .
\]
商的全部支撑在原点。[长二概形的 Serre 判据][punctual] · [零化子及陈数复算][replay]

设 \(T=(4,3,2,1)/5\bmod\mathbb Z^4\)。两张 \(\Theta_\pm=\Theta\pm T\) 在原点都切于 \(y\) 轴，因而各自包含 \(W\)。由此有 \(P_\pm=L\otimes\mathcal O(-\Theta_\pm)\to LI_W\)。主极化同态把 \(\pm T\) 送到互逆且不同的五阶平坦线。两条映入都提升到 \(E_W\)，因为 \(H^1(L^{-1}\otimes P_\pm^{-1})=0\)。同时，\(E_W\) 对 \([\omega]\) 半稳定。正斜率饱和子线必须映到 \(L I_W\)，从而给出面积严格小于 \(f\cdot\omega\) 的非零有效除子，和面积下界矛盾。若两条提升的楔积为零，共同饱和的线丛面积由半稳定性至多为零，由任一平坦线的非零映入至少为零。非零有效除子面积为正，故两条映入都须为同构，这与 \(P_+\not\simeq P_-\) 矛盾。于是楔积是平凡行列式上的非零常数，给出 \(E_W\simeq P_+\oplus P_-\)。[固定点的 theta 切线及平移][punctual] · [主极化同态][milne]

## 5. 与 Uhlenbeck 极限比较并定位浓缩

任取趋近整周的非整数序列。Uhlenbeck 紧致性、可去奇点与反自对偶正则性给一个子序列及有限集合 \(B\)。它在 \(X\setminus B\) 的紧集上按规范光滑收敛，极限延拓为光滑联络 \(A_\infty\)。每个实际浓缩点携带正整数单位 \(8\pi^2\) 的能量。下面直接将第 4 节的特殊纤维与该解析极限比较，所用的 Bochner 公式和椭圆估计适用于固定的实 Kähler 类。[Uhlenbeck 的局部紧致性][compact] · [可去奇点][removable] · [Donaldson–Kronheimer，第 4 章][dk]

取一条丰沛线 \(H\)。对充分大的固定 \(M\)，\(\mathcal E_0\otimes H^M\) 由全局截面生成且高阶上同调消失。平坦性和上半连续性使高阶上同调在小圆盘消失，截面直像成为局部自由并满足基变换。取该直像的局部框给出有限组全纯截面 \(g_i\)。相对取值映射在中心纤维满射，余核支撑的闭性与 \(X\) 紧致性给出邻近纤维上的满射，因此 \(g_i\) 生成 \(\mathcal E\otimes H^M\)。

在 \(u_n\ne0\) 的纤维用同一个正标量 \(c_n\) 归一，使 \(\sum_i\|c_ng_i(u_n)\|_2^2=1\)。给 \(H^M\) 固定光滑 Hermitian 度量。HYM 方程给 \(i\Lambda_\omega F_{E_{t_n}}=0\)，张量后 Bochner 公式中控制截面模长的零阶系数只来自固定的 \(H^M\)。由标量微分不等式和紧底上的椭圆均值估计，\(\|c_ng_i(u_n)\|_\infty\le C\|c_ng_i(u_n)\|_2\)，其中 \(C\) 与 \(n\) 无关。泡点邻域的截面 \(L^2\) 质量因此一致趋零。再取子序列，规范下的归一截面在泡点外光滑收敛。总 \(L^2\) 质量为一且无点质量损失，所以至少一条极限非零。

在 \(X\setminus(\{0\}\cup B)\) 上选两条在 \(u=0\) 线性无关的 \(g_i\) 作局部框，将其余生成元用全纯系数写在此框中。令 \(u_n\to0\)，这些关系传给归一截面的极限，故极限定义了非零的全纯同态 \(E_W\to E_\infty\) 在该开集上的限制，两个 \(H^M\) 张量因子相消。取 \(E_W,E_\infty\) 在每个删点附近的全纯框，Hartogs 延拓同态的矩阵元，得到全局非零 \(\Phi:E_W\to E_\infty\)。至少有一条平坦直和线非零映入。该映射是 \(E_\infty\otimes P_\pm^{-1}\) 的全纯截面，其平均曲率为零。积分 Bochner 公式使其平行，由酉性与平凡行列式得 \(A_\infty\) 正是 \(P_+\oplus P_-\) 的平坦连接，且 \(\Phi\) 平行。总失荷为三。

若 \(p\in B\) 且 \(p\ne0\)，取小闭球 \(D\) 以 \(p\) 为中心，避开其余泡点和原点。此处 \(\mathcal E\) 在 \(u=0\) 附近局部自由。由于 \(\Phi\) 非零且平行，可选一条全纯局部框向量 \(\sigma\) 使 \(\Phi(\sigma(0))\) 在 \(D\) 上无零。取 \(H^M\) 的局部全纯框 \(\tau\)，将 \(\sigma\otimes\tau\) 写成 \(g_i\) 的全纯线性组合。于是 \(c_n\sigma(u_n)\) 在整个 \(D\) 无零，在边界按 Uhlenbeck 规范光滑趋于无零的 \(\Phi(\sigma(0))\)。把这些向量单位化，配合平行的行列式平凡化补成 \(SU(2)\) 框。各框分别延伸过整个 \(D\)，且联络矩阵在 \(\partial D\) 收敛到平坦底的矩阵。球上的 Chern–Weil 公式把 \(\int_D\operatorname{tr}(F\wedge F)\) 写成边界 Chern–Simons 积分，故该积分趋于平坦底的零值。自对偶使其绝对值为曲率能量，和 \(p\) 带正失荷矛盾。因此 \(B=\{0\}\)。任意原序列都有给出相同底与能量测度的子序列，故测度极限适用于整个相位趋近。[Uhlenbeck 收敛与 Chern–Weil 量子化][dk]

## 6. 导数爆破、标量质量与零点量词

若 \(\int_X|\nabla_{A_{t_n}} F_{A_{t_n}}|^2\,dV_0\) 沿某个趋近序列有界，Kato 不等式与恒定的 \(L^2\) 曲率能量给标量 \(|F|\) 的 \(H^1\) 界。四维 Sobolev 嵌入给 \(\|F\|_{L^4}\le C\)。半径 \(r\) 球的曲率能量至多 \(C^2\operatorname{Vol}(B_r)^{1/2}=O(r^2)\)，一致落入充分小半径的 \(\varepsilon\)-正则范围。覆盖 \(X\) 后得到无浓缩且有全局光滑子序列，与第 3 节和第 5 节矛盾。若 \(\|F\|_\infty\) 沿某序列有界，同样给出所有小球的一致能量小量。这里 \(\nabla_A\) 同时使用 \(G_0\) 的 Levi–Civita 联络和味规范联络。发散速率及其对泡尺度的依赖仍待计算。[局部规范与 \(\varepsilon\)-正则性][compact] · [四维瞬子紧致性][dk]

若 \(h\) 指现有正曲率门户模型的标量基态质量，固定质量单位 \(M_*\)、耦合 \(\kappa\ge0\) 和标量酉平坦角色 \(Q\)。记 \(\lambda_Q=\lambda_1(\nabla_Q^*\nabla_Q)\)。取常模长归一的最低平面波作试探态，得到
\[
 \lambda_Q\ \le\ h_t^2/M_*^2
     =\lambda_1(\nabla_Q^*\nabla_Q+\kappa|F_{A_t}|^2)
 \ \le\ \lambda_Q+\kappa\,24\pi^2/\operatorname{Vol}_{G_0}(X).
\]
再把该平面波在 \(B_r(0)\) 截为零，在 \(B_{2r}(0)\) 外保持原样。对固定 \(r\)，泡外势能趋零。随后令 \(r\to0\)，截断的梯度平方代价为 \(O(r^2)\)，故 \(h_t^2/M_*^2\to\lambda_Q\)。平凡角色的极限为零，每个允许相位的质量有限。若 \(h\) 表示零点高度，从有限高度只有有限多个零点可知，合格编号沿趋整周子序列必趋于无穷，各项高度均有限。[曲率门户的质量定义及 Rayleigh 方法][portal]

实际零点的首钟是 \(t_n=\{\gamma_n(\arccos(1-724/1734)-\arccos(1-244/1734))/(2\pi)\}\)，其中 \(\gamma_n>0\) 按高度及重数编号。单相位 Haar 等分布保证每段正长邻弧内有无穷多个 \(t_n\)。因此可选来自任一侧、趋近整周且始终非整数的实际零点子序列。**每一条**这样的子序列都适用上述极限。等分布容许密度零的编号恰好打中整周，逐枚排除整周等式仍开放。数学结论属于固定味背景的连续荷三族。泡树剖面、相位速率、完整 Dirac 谱及动态物理标定仍待计算。原第 39 章的规范与电弱、相互作用格点手征、味与质子、洛伦兹引力与暗能量四问依然开放。[全相位证书 §5][phase] · [Ford–Zaharescu §1][zeros] · [《量子计算的几何直觉》§33.9][book] · [《Omega 统一》§15.3][omega]

## 7. 有限复算

在同一 replay 目录运行下面的程序。脚本固定来源文件的 SHA-256，复用标准库算术例程，精确核对 \(G_0,S\)、切权、截面角色、平坦基、五阶 Fourier 正交性、特殊纤维的乘法及 socle、Serre 泛函的零化子、长二概形和陈数。全相位证书的已认证非退化区间是输入。椭圆收敛、曲率爆破和泡点定位在第 3–6 节证明。

~~~sh
python3 -B ch39-cyclic-serre-integer-phase-bubbling.py
~~~

Python 3.12.13 实跑退出 0，标准错误为空。含末尾换行的 443 字节标准输出 SHA-256 为 7103102f5e09c9741888e1da0a9966081316a9322b0d8614cc57063045067ca6。另用 python-flint 0.9.0 复跑全相位证书，退出 0，标准错误为空，2179 字节标准输出的 SHA-256 与原证书一致，为 4e7bcb913ff6ea3cbcade79f842bdba32cc1ccb435066da0ab494d3406f8b454。[复算程序][replay] · [全相位证书][phase]

[ff]: https://github.com/the-omega-institute/trureturing-experiments/commit/ff182336f
[968]: https://github.com/the-omega-institute/trureturing-experiments/commit/968d192c8
[source]: https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md
[source-py]: https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py
[tree]: https://github.com/the-omega-institute/trureturing-experiments/tree/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research
[first]: https://github.com/the-omega-institute/trureturing-experiments/blob/5e5fe96ffd5292d280f1565bbd733ba82b82b54f/experiments/ch39-omega-research/replay/ch39-cyclic-serre-explicit-first-zero-theta.md
[phase]: ch39-cyclic-serre-phase-exception-set.md
[punctual]: ch39-cyclic-serre-punctual-charge-two.md
[portal]: ch39-curvature-coupled-ground-higgs-bubble.md
[replay]: ch39-cyclic-serre-integer-phase-bubbling.py
[hl]: https://doi.org/10.1017/CBO9780511711985
[uy]: https://doi.org/10.1002/cpa.3160390714
[duality]: https://stacks.math.columbia.edu/chapter/48
[milne]: https://www.jmilne.org/math/CourseNotes/AV.pdf
[compact]: https://doi.org/10.1007/BF01947060
[removable]: https://doi.org/10.1007/BF01947059
[dk]: https://global.oup.com/academic/product/the-geometry-of-four-manifolds-9780198502692
[zeros]: https://doi.org/10.1515/crll.2005.2005.579.145
[book]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#153-四座精炼的开放问题路标
