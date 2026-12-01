# 首枚实际零点的荷三 Serre 联络有四个实五循环模量

固定标记、度量、平凡行列式及原生五循环 \(g\)。首枚实际正黎曼零点给出的不可约 \(SU(2)\) Serre 联络处，光滑模空间为复十二维、实二十四维。\(g\) 的固定轨迹在该处为复二维、实四维。任意移动轨道起点 \(x\in X\) 的 Serre 构造给出整个固定轨迹的局部坐标。普通迹经典 Yang–Mills 作用在此族上恒等于荷三下界，因而该作用连同原生五循环对称性无法从连续极小值中选出首枚实际零点。

## 1. 固定背景与切空间

取 \(X=\mathbb R^4/\mathbb Z^4\)，度量 \(G_0=I_4-\mathbf 1\mathbf 1^{\mathsf T}/5\)，\(g:e_i\mapsto e_{i+1}\)，其中 \(e_5=-\sum_{i=1}^4e_i\)。使用首零点证书的反向复取向、与度量相容的复结构及五角星主极化 \(f=(0,1,-1,0,1,0)\)，二形式坐标依次为 \((12,13,14,23,24,34)\)。\(L\) 为该类唯一循环不变的对称主极化线。记 \(x_*=t_*e_1\)，其中 \(t_*=\gamma_1(\theta_{724}-\theta_{244})/(2\pi)\bmod 1\) 是原首钟，\(\theta_d=\arccos(1-d/1734)\)。首零点证书给 \(0.92708282782569018223119<t_*<0.92708282782569018223120\)。在 \(Z_*=\{g^j x_*:0\le j<5\}\) 上，\(|L^2|\) 的任四点取值同构。证书由 Kähler 斜率判据推出下式为稳定、局部自由的扩张，并给出实际度量上的不可约 Hermitian–Einstein 联络。[首零点证明][witness] · [首零点证书][witness-replay] · [标记与度量的固定来源][resonance] · [同版复算][resonance-replay] · [早先荷三背景与手征约定][earlier]

\[
0\longrightarrow L^{-1}\longrightarrow E\longrightarrow L I_{Z_*}\longrightarrow0,
\qquad \det E\simeq\mathcal O_X,\qquad \int_X c_2(E)=5-\int_X f^2=3 .
\]

令 \(M\) 为这点附近实际 Kähler 类上的固定行列式稳定丛模空间，在规范侧对应固定底环面度量与行列式联络、按行列式一规范变换取商的瞬子模空间。令 \(V=H^1(X,\operatorname{End}_0 E)\)。稳定使 \(H^0(\operatorname{End}_0 E)=0\)。\(\operatorname{End}_0 E\) 的迹配对给出自对偶，且 \(K_X\) 作为全纯线平凡，故 Serre 对偶使 \(H^2(\operatorname{End}_0 E)=0\)。标量部分 \(\operatorname{Ext}^2(E,E)\cong H^2(\mathcal O_X)\) 留在迹中。固定行列式的 Kuranishi 空间因此光滑，切空间为 \(V=\operatorname{Ext}^1(E,E)_0\)。残余中心 \(\{\pm1\}\) 在变形上作用平凡。复环面的 Todd 类为 \(1\)，而 \(\operatorname{ch}(\operatorname{End}_0 E)=3-4c_2(E)\)，故 \(\chi(X,\operatorname{End}_0 E)=-12\) 且 \(\dim_{\mathbb C}V=12\)。[Huybrechts–Lehn，第 2 版，第 4.5 节][HL] · [Uhlenbeck–Yau 主定理][UY]

## 2. 五阶提升与固定点纤维

令 \(\zeta=e^{2\pi i/5}\) 及 \(\chi(g)=\zeta\)。若提升 \(\Phi_g\) 覆盖 \(g\)，截面作用采用 \((g\sigma)(y)=\Phi_g\sigma(g^{-1}y)\)。所有权指数取模五。在 \(\mathbb R^5/\mathbb R\mathbf 1\) 的表示中，\(g\) 在 Fourier 方向 \(v_k=\sum_j\zeta^{-jk}e_j\) 上的特征值为 \(\zeta^k\)。由 \(G_0(Bu,v)=f(u,v)\) 定义的算子 \(B\) 在该方向的特征值是 \(2i\sin(4\pi k/5)\)。首零点证书的 \(J\) 使 \(f(u,Ju)>0\)，故正弦为正的 \(k=1,3\) 给出 \(T^{1,0}X\) 的权。\(K_X\) 的自然纤维权为 \(-1-3=1\bmod 5\)。在截面约定下全纯 Lefschetz 的分母为 \(D_k=(1-\zeta^{-k})(1-\zeta^{-3k})\)。[五循环家族角色的约定与格计算][characters] · [Atiyah–Bott，全纯 Lefschetz 公式][AB]

设 \(p=(-4,-3,-2,-1)/5\bmod\mathbb Z^4\)。\((g-I)p=e_1\)（取该代表）且 \(\det(g-I)=5\)，所以每个 \(g^k\)（\(1\le k\le4\)）的固定点都是 \(p_j=jp\)，\(0\le j\le4\)。对 \(L\) 初取原点纤维权为零的提升。在度量归一的 Appell–Humbert 框内，对称半角色在四个基向量上均为 \(-1\)。循环要求这些符号和 \(e_5\) 的符号一致，而 \(\sum_{i<l\le4}f(e_i,e_l)=1\) 固定了共同符号。在 \(jp\) 处提升须除以格移 \(je_1\) 的过渡因子，且 \(f(p,e_1)=1/5\)，所以固定纤维特征值是
\[
  (-1)^j e^{\pi i j^2/5}=\zeta^{w_j},\qquad w_j=3j^2\bmod5,\qquad (w_j)=(0,3,2,2,3).
\]
以 \(D_k\) 除 \(\sum_j\zeta^{2kw_j}\)，并用 \(h^0(L^2)=4\) 和高阶消没，得到原点归一的 \(H^0(L^2)=\bigoplus_{m\ne2}\chi^m\)。[家族角色的半角色、过渡因子与 Lefschetz 计算][characters] · [精确复算][character-replay]

记正则表示 \(\mathcal R=\bigoplus_{m=0}^4\chi^m\)。扩张类空间是
\[
   \operatorname{Ext}^1(I_{Z_*},L^{-2})
   =\ker\bigl[\operatorname{Ext}^2(\mathcal O_{Z_*},L^{-2})\longrightarrow H^2(L^{-2})\bigr].
\]
中间五个局部纤维由 \(g\) 自由循环，因而给 \(\mathcal R\)。右边是 \(H^0(K_X L^2)^\vee\)，箭头为五点取值的对偶。四点同构保证满射。\(H^0(L^2)\) 缺权 \(2\)，乘 \(K_X\) 后缺权 \(3\)，对偶后缺权 \(2\)。于是核为 \(\chi^2\)。把 \(L\) 的提升乘 \(\chi^\ell\)，并在 \(L^{-1}\) 取逆提升，扩张类变为权 \(2-2\ell\)，唯一不变选择为 \(\ell=1\bmod5\)。

不变扩张类给出保两端的提升。五次复合在两端恒等，且 \(\operatorname{Hom}(L I_{Z_*},L^{-1})=H^0(L^{-2})=0\)，故五次复合为恒等。子线与商线提升的乘积在 \(Z_*\) 外平凡，行列式平凡化跨这些点延拓。稳定性给固定行列式下 Hermitian–Einstein 度量的唯一性，故规范联络保此提升。任意两种五阶行列式一提升只差一个标量，同时为二次与五次单位根，必为 \(1\)。[家族角色的行列式平凡提升][characters] · [Hermitian–Einstein 联络][UY]

自由轨道避开 \(p_j\)，所以在 \(p_j\) 处 \(E\) 的两个纤维权为 \(\pm u_j\)，其中 \(u_j=1+w_j\) 且 \((u_j)=(1,4,3,3,4)\)。有限群的纤维表示半单，\(\operatorname{End}_0 E\) 的权为 \(0,2u_j,-2u_j\)。在五个固定点相加所得的迹多项式为
\[
   N(z)=5+2z+3z^2+3z^3+2z^4.
\]

## 3. 等变指标与光滑固定轨迹

定义 \(P(z)=\sum_{m=0}^4 n_m z^m\)，其中 \(n_m\) 是 \(V\) 上权 \(m\) 的重数。由第 1 节的两个消没，仅 \(H^1\) 进入等变 Euler 特征，且带负号。对 \(1\le k\le4\)，
\[
    -D_k P(\zeta^k)=N(\zeta^k).
\]
在 \(\mathbb Z[z]/(\Phi_5(z))\) 中，\(N(z)=3+z^2+z^3\)，并且
\[
   -(1-z^{-1})(1-z^{-3})(z+z^3)=3+z^2+z^3 .
\]
因此所有非单位元的切空间迹均等于 \(z+z^3\) 在 \(z=\zeta^k\) 的取值。加上单位元处的维数 \(12\)，傅里叶反演给出
\[
 V\simeq 2\,\mathcal R\oplus\chi\oplus\chi^3,\qquad
 (n_0,n_1,n_2,n_3,n_4)=(2,3,2,3,2).
\]
也可直接平均四个非平凡迹之和 \(-2\)，得到 \(\dim_{\mathbb C}V^{C_5}=(12-2)/5=2\)。

有限群作用在光滑复空间上可于固定点附近全纯线性化。具体而言，可将中心化坐标用 \(g\) 的导数表示作逆搬运后取平均，所得坐标的导数为恒等。故 \(M^{C_5}\) 的局部模型为 \(V^{C_5}\)。稳定固定点的五阶行列式一提升唯一，故它描述保该原生 \(g\) 的形变，局部固定点上的离散纤维角色也随族保持。实切空间的维数为 \(24\)，对称固定实切空间的维数为 \(4\)。

## 4. 轨道起点给出局部坐标

取 \(x\) 在 \(x_*\) 的小复邻域，令 \(Z_x=\{g^j x:0\le j<5\}\)。把五个像点限制在互不相交的坐标球，第一球中的点即 \(x\)。任四点取值同构是开条件。相对 Ext 正合列在局部仍是第 2 节的核。因为 \(H^1(L^{-2})=0\) 且五点取值对偶满射，该核为一条全纯线。缩小到 Stein 邻域后，核线可平凡化，非零生成元给出相对 Serre 扩张 \(E_x\)。改变生成元只改变扩张标架。比较两个生成元给出的丛时，可用标量平方根把诱导的丛同构调成行列式一。四点条件使五个局部扩张坐标均非零，保证局部自由。稳定性也可沿用首零点证书的实斜率论证。其面积界内的非零有效除子只能在 \(f\) 类。若某张 \(\Theta+u\) 含四点，乘上 \(\Theta-u\) 的截面便得到在这四点消失的非零 \(L^2\) 截面，违反取值同构。于是这族沿用第 2 节的同一个提升构造，给出全纯映射 \(\Psi:x\mapsto[E_x]\in M^{C_5}\)。[首零点证书的四点与稳定性论证][witness] · [Hartshorne–Serre 构造][HL]

把扩张张量 \(L\)，得到 \(0\to\mathcal O_X\xrightarrow{s_x} E_x L\to L^2 I_{Z_x}\to0\)。取值单射给 \(H^0(L^2 I_{Z_x})=0\)，所以 \(H^0(E_x L)=\mathbb C s_x\)，该截面权为零。其零概形是 \(Z_x\)。在每个零点，\(s_x\) 的两个分量生成极大理想，故 \(D_y s_x:T_yX\to(E_x L)_y\) 是同构，零点横截。若 \(d\Psi_{x_*}(v)=0\)，沿 \(v\) 的一阶丛形变可在固定行列式下平凡化。此平凡化将一阶截面写为 \(s_{x_*}+\varepsilon c s_{x_*}\)（\(\varepsilon^2=0\)）。乘以这个可逆标量保持整个一阶零概形，尤其在第一坐标球中保持零点，故 \(v=0\)。因此 Kodaira–Spencer 映射单射。两端均复二维，全纯逆函数定理给出 \(\Psi\) 的局部同构。

还可直接从任意邻近的等变丛恢复这条截面。调过提升的 \(H^0(L^2)\) 缺权 \(4\)，故 \(H^1(L^2 I_{Z_*})=\chi^4\)。由 \(E^\vee\simeq E\)、\(L^{-1}\) 的负斜率和稳定性得
\[
 H^2(E L)^\vee=H^0(E^\vee L^{-1} K_X)=0.
\]
于是长正合列中的 \(H^1(L^2 I_{Z_*})\to H^2(\mathcal O_X)\) 为同维满射，且两边权均为 \(4\)。前一项给 \(H^1(E L)\simeq H^1(\mathcal O_X)=\chi\oplus\chi^3\)。因而不变上同调维数是 \((1,0,0)\)。在局部等变形变族中，取不变部与上同调基变换相容。具体可对相对上同调复形取平均投影，高阶不变上同调由半连续性继续为零，Euler 特征不变，故不变截面形成一条全纯线。其简单零点随参数移动，按原来的五循环组成一条轨道。这也给出了起点坐标的逆映射。实际首钟的实一参数曲线 \(x=t e_1\) 只占局部实四维空间里的一个实方向。算术离散取样属于另外指定的候选集合。

## 5. 实模量、双全纯辛形式和标记

规范侧的实切空间是 Coulomb 条件下的内联络扰动
\[
  d_A^* a=0,\qquad P^-_{\rm phys}d_A a=0 .
\]
Kähler 对应把它识别为 \(V\) 的底层实空间。光滑自由部分继承平直四环面自对偶形变的超 Kähler 度量。\(g\) 保持选定的 Kähler 形式与复结构。它在自然 \(K_X\) 截面上的权为 \(1\)，在 \(H^2(\mathcal O_X)\) 上的权为 \(4\)。模空间上的全纯辛配对
\[
   (a,b)\longmapsto \operatorname{tr}(a\smile b)\in H^2(\mathcal O_X)
\]
配对权 \(m\) 与 \(4-m\)，例如权 \(0\) 配权 \(4\)。把 \(H^2(\mathcal O_X)\) 固定识别为 \(\mathbb C\) 后，模空间上由 \((g^{-1})^*\) 诱导的映射拉回此辛形式时乘 \(\zeta^4\)。在 \(X\) 上以拉回写 \(g^*\) 时，\((2,0)\) 形式也乘 \(\zeta^4\)，与第 2 节以逆底映射写的截面作用相容。这个等距变换绕所保持的复结构旋转另外两项超 Kähler 结构。固定轨迹上的辛形式限制为零，且其复维数 \(2\) 小于全空间的一半 \(6\)，所以它是全纯各向同性子流形。实维数 \(4\) 源于这里的等变指标。[Mukai，Invent. Math. 77（1984），101–116][Mukai] · [Donaldson–Kronheimer，反自对偶形变与 Kähler 对应][DK]

在标记环面中，底空间平移作用于联络的拉回，与覆盖恒等的规范变换不同。若去掉标记，在允许平移的等价关系下考察同一荷三模空间，平移的无穷小轨道是 \(\chi\oplus\chi^3\)。其维数确为二。若非零实平移生成元 \(v\) 给零切向，平移的一阶规范类由 \(\iota_v F_A\) 表示，故 \(\iota_v F_A=d_A\phi\)。平坦度量上 \(v\) 平行，由 Yang–Mills 方程有 \(d_A^*(\iota_v F_A)=0\)。积分分部给 \(\iota_v F_A=0\)。四维自对偶二形式被非零 \(v\) 缩并为零时自身为零，逐味分量应用便得 \(F_A=0\)，与荷三矛盾。故平移稳定子有限，平移取商的局部切表示为 \(2\mathcal R\)（有限稳定子在局部模型上还可作有限识别）。取有限群不变部是正合的，且 \(g\) 在平移切空间没有不变向量，四个实 \(C_5\) 模量没有可由连续平移消去的方向。若保留固定的原生旋转作为标记，只有 \(a\in X^g\) 的平移 \(t_a\) 与 \(g\) 交换，属于有限识别。对一般去标记取商，若 \(t_a\) 把一个固定代表变成另一个固定代表，\((g-I)a\) 须属于该联络的有限平移稳定子。因为 \(g-I\) 是有限核的环面满射，这类起点识别仍是有限的。

平坦线扭转 \(E\otimes P\) 的行列式为 \(P^2\)。在固定的平凡行列式联络下，允许的 \(P\) 为二阶平坦酉线，只有 \(2^4=16\) 种。如果还要求 \(P\) 保持原生 \(g\)，因 \(g-I\) 的行列式 \(5\) 在模二可逆，唯一这样的 \(P\) 是平凡线。一般平坦线的连续角色属于放开 \(U(2)\) 行列式或另加外部平坦因子的模型。前一种情形的局部新增切空间为 \(H^1(\mathcal O_X)=\chi\oplus\chi^3\)，复二维而无五循环不变方向。平坦线的底环面和乐也有别于给某条等变线的提升乘 \(\chi^j\) 的有限角色选择。[不变平坦线与提升约定][characters]

## 6. 经典作用与实际零点选择

在固定底空间度量、普通基本表示迹和味耦合 \(g_{\rm YM}\) 下，用物理取向及 \(Q=\int_{\rm phys}\operatorname{ch}_2(E)=3\)，
\[
  S_{\rm YM}=\frac{1}{g_{\rm YM}^2}
     \left(8\pi^2 Q + 2\|F^-_{\rm phys}\|_2^2\right).
\]
每一条光滑自对偶联络饱和 \(24\pi^2/g_{\rm YM}^2\) 的共同下界，并给逐点零的经典欧氏应力。Coulomb 切片上的内势 Hessian 为 \(4\|P^-_{\rm phys}d_A a\|_2^2/g_{\rm YM}^2\)，其核恰为第 5 节的切空间。若在经典积空间紧致化中允许这些联络变形作为外部时空场，混合曲率项给出由内 \(L^2\) 内积诱导的动能。于是固定度量和行列式的味联络扇区有 \(24\) 个实无质量标量方向，施加 \(C_5\) 不变截断后有 \(4\) 个。这里计数的是树级内场涨落，常值背景沿模空间连通移动时内经典势恒定。[普通迹作用、Hessian 与零应力][metric-serre]

上述连续等作用邻域已经排除标准固定荷扇区内靠经典最小化来唯一选首零点。即使把允许的背景预限为由实际零点输入且通过稳定性检验的离散集合，每个可用的荷三自对偶候选仍有同一作用。若集合只余一个候选，唯一性来自外加筛选条件。额外势或其他动力学原则才可能改变比较，例如完整模型中物质谱的量子回馈，其有效势和极值位置需独立计算。固定的秩五阈值来源使用不同的分裂丛、带平坦超荷和乐及 Wilson 加权动能，它的耦合交点不提供此普通迹荷三模型的势。本文的局部结论针对指定的五点背景，也适用于同一 \(L\) 下满足四点条件的自由五循环轨道处。它没有判定每枚实际零点是否都提供该构造。[固定秩五模型的经典作用与适用范围][resonance] · [首零点的适用范围][witness]

第 39 章的四问仍为 \(0/4\)。本计算给出第二问所需的连续三代候选背景在固定经典扇区中的选择障碍。规范阈值和电弱标定、相互作用格点手征测度、统一的汤川谱与质子裁决，以及引力连续统和暗能量仍需由同一主联络无事后拟合地导出。[《量子计算的几何直觉》§33.9.4][qg] · [《Omega 统一》§15.3][ou]

## 7. 复算

在 replay 目录运行。脚本以 SHA-256 核对本地输入，重跑首零点的单线程 256 位 Arb 证书，并复用已发表家族角色程序的格与圆分整数函数。它在 \(\mathbb Z[z]/(\Phi_5)\) 中检验全部四个非单位等变指标等式，在总维十二的 1820 组非负重数中确定唯一解，同时核对辛配对、平移及截面长正合列的权。Kodaira–Spencer 的单射及作用恒定由上文论证。[复算脚本](ch39-cyclic-serre-invariant-moduli-dimension.py)

~~~sh
python3 -B ch39-cyclic-serre-invariant-moduli-dimension.py
~~~

Python 3.12.13、python-flint 0.9.0 上实际退出码为 0，标准错误为空。含末尾换行的 2217 字节标准输出 SHA-256 为 f536ccd88c015405445aee6a97f90a8705983f66d7a21bb0a49eba1ecc33398d。末三项分别给出固定轨迹维数 \(2/4\)（复／实）、辛配对目标权 \(4\) 及 \(H^0(E L)\) 的权零和 \(H^1(E L)\) 的权 \(1,3\)。

[witness]: https://github.com/the-omega-institute/trureturing-experiments/blob/5e5fe96ffd5292d280f1565bbd733ba82b82b54f/experiments/ch39-omega-research/replay/ch39-cyclic-serre-explicit-first-zero-theta.md
[witness-replay]: https://github.com/the-omega-institute/trureturing-experiments/blob/5e5fe96ffd5292d280f1565bbd733ba82b82b54f/experiments/ch39-omega-research/replay/ch39-cyclic-serre-explicit-first-zero-theta.py
[characters]: https://github.com/the-omega-institute/trureturing-experiments/blob/7aff911026e0e166b42fb40425eb4f3a5f622bec/experiments/ch39-omega-research/replay/ch39-cyclic-serre-family-characters-and-ckm.md
[character-replay]: https://github.com/the-omega-institute/trureturing-experiments/blob/7aff911026e0e166b42fb40425eb4f3a5f622bec/experiments/ch39-omega-research/replay/ch39-cyclic-serre-family-characters-and-ckm.py
[resonance]: https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md
[resonance-replay]: https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py
[earlier]: https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-native-nonabelian-instanton-three-modes.md
[metric-serre]: https://github.com/the-omega-institute/trureturing-experiments/blob/0f1564476fa933b56098ee0c4de10c62b9758e5e/experiments/ch39-omega-research/replay/ch39-metric-serre-three-charge-self-dual-bundle.md
[AB]: https://doi.org/10.2307/1970694
[HL]: https://doi.org/10.1017/CBO9780511711985
[UY]: https://doi.org/10.1002/cpa.3160390714
[Mukai]: https://doi.org/10.1007/BF01389137
[DK]: https://doi.org/10.1093/oso/9780198535539.001.0001
[qg]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[ou]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q1-action-and-ew
