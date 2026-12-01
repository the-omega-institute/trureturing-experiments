# 五步五点碰撞的等变 Serre 平坦极限

在原度量 \(G_0\) 和五角星主极化下，令 \(E_t\) 为由 \(Z(t)=\{tv_1,\ldots,tv_5\}\) 构造的等变秩二 Serre 丛。原点处的相对不变扩张类由取 \(y\) 系数的留数给出。延拓族的中心层 \(E_0\) 是 \(P_T\oplus P_{-T}\) 的子层，商在原点长三。这里 \(T=(4,3,2,1)/5\)，\(P_a=t_a^*L\otimes L^{-1}\)，\(t_a\) 表示加 \(a\) 的平移。实际 \(G_0\) 下，Hermitian–Yang–Mills 联络的 Uhlenbeck 极限是这两条平坦线的直和与泡点循环 \(3[0]\)。最后一步使用任意紧 Kähler 曲面的解析比较定理。以下所有长度和第二陈数先按复取向计算。[五点构造][orbit] · [实相位全域证书][phase] · [解析比较，命题 5.3][zhou]

## 1. 碰撞的有限平坦代数

令 \(X=\mathbb R^4/\mathbb Z^4\)，\(v_i=e_i\)（\(1\le i\le4\)），\(v_5=-\sum_{i=1}^4e_i\)，\(g v_i=v_{i+1}\)（下标模五）。固定 \(G_0=I_4-\mathbf1\mathbf1^{\mathsf T}/5\) 和 \(f=(0,1,-1,0,1,0)\)，分量按 \(12,13,14,23,24,34\) 排列。以 \(f\) 的反物理取向自对偶部分定复结构与 Kähler 形式 \(\omega\)。\(L_0\) 是 \(c_1=f\) 的对称 \(C_5\) 不变主线丛，原点纤维权取零。下文 \(L\) 指同一底层线丛，等变提升改乘 \(\chi\)，其中 \(\chi(g)=\zeta=\exp(2\pi i/5)\)。截面作用为 \((g\sigma)(z)=\Phi_g\sigma(g^{-1}z)\)。复切权为 \(1,3\)，所以函数 \(x,y\) 的权为 \(-1,-3\)，自然 \(K_X\) 纤维权为 \(1\)。\(g\) 在参数圆盘 \(\Delta\) 上作用平凡。[秩五源文][source] · [源复算][source-py] · [早先连续荷三对照][native] · [固定度量及实斜率][orbit] · [提升与权约定][characters]

两条复坐标轴上的 \(v_1\) 投影都非零，因为它的循环轨道张成整个实切空间。缩放 \(x,y\) 使第 \(j\) 个分支在小复圆盘内写为 \((t\zeta^j,t\zeta^{3j})\)，\(0\le j<5\)。此处 \(tv_1\) 对复 \(t\) 是在覆盖空间用上述复结构乘标量再投影。沿分支有
\[
 y^2=tx,\qquad x^3=t^2y,\qquad x^2y=t^3 .
\]
三个关系把所有单项式化为 \(1,x,y,x^2,xy\) 的组合，每一步都降低 \(x,y\) 总次数。它们还推出 \(x^5=y^5=t^5\)，由 Weierstrass 除法知解析商在参数环上有限。中心商的五个基元由 Nakayama 引理提升为解析商的生成元。在穿孔圆盘上，这五列取值是五阶 Fourier 矩阵的列分别乘 \(1,t,t,t^2,t^2\)，因而在参数域上独立。这证明商是秩五自由模并嵌入五个分支的取值代数。其定义理想就是五个图像的并所给的平坦闭包。中心层为
\[
 A=\mathcal O_{Z_0}=\mathbb C[x,y]/(y^2,x^3,x^2y).
\]

## 2. 相对 Ext 与中心留数

在原点附近取全纯等变框，\(K_X L^2\) 的框权为 \(1+2=3\)。记 \(\pi:X\times\Delta\to\Delta\)，\(\mathcal L=\operatorname{pr}_X^*L\)，\(\mathcal I=I_{\mathcal Z}\)，
\[
 V=\pi_*\big((K_{X\times\Delta/\Delta}\mathcal L^2)|_{\mathcal Z}\big),\qquad
 V_0:\quad
 \begin{array}{c|ccccc}
 \text{基} & 1 & x & y & x^2 & xy\\ \hline
 \text{权} & 3 & 2 & 0 & 1 & 4 .
 \end{array}
\]
同一组权分解在整个圆盘上成立。对 \(L_0\)，\(H^0(L_0^2)\) 的权为 \(0,1,3,4\)。改用 \(L\) 并张量自然 \(K_X\)，权整体加三，所以
\[
 H^0(X,K_XL^2)=\chi\oplus\chi^2\oplus\chi^3\oplus\chi^4 .
\]
这也给出原来的提升选择。用原点权零的 \(L_0\) 时，自由轨道的 Ext 核权为 \(2\)。将正端线乘 \(\chi^\ell\)、负端线乘 \(\chi^{-\ell}\) 后，核权变为 \(2-2\ell\)。故 \(\ell=1\) 是唯一使自由轨道扩张类不变的选择。[自由轨道的提升][characters] · [首零点相对 Ext 与固定纤维][moduli]

有限平坦映射 \(\mathcal Z\to\Delta\) 的相对对偶给
\[
 \mathcal E\!xt^2_{\pi}(\mathcal O_{\mathcal Z},\mathcal L^{-2})
 =V^\vee .
\]
此处 \(\mathcal E\!xt^i_{\pi}\) 表示相对全局 Ext。具体地，\(\mathcal Z\) 在光滑总空间中为余维二 Cohen–Macaulay 子空间。相对 Serre 对偶把 \(R\pi_*R\mathcal Hom(\mathcal O_{\mathcal Z},\mathcal L^{-2})\) 识别为 \(V^\vee[-2]\)。\(V\) 自由，取纤维时这项识别保持，且留数自然地对商代数取对偶。由 \(H^1(L^{-2})=0\)，把 \(0\to\mathcal I\to\mathcal O\to\mathcal O_{\mathcal Z}\to0\) 送入 Ext 后，扩张类空间是
\[
 \ker\!\left[V^\vee\xrightarrow{\mathrm{ev}^{\vee}}
 H^0(X,K_XL^2)^\vee\otimes\mathcal O_\Delta\right].
\]
箭头是相对取值的对偶，在每个纤维上同样由取值给出。全局取相对 Ext 的截面可在 Stein 圆盘上得到总空间的扩张类。对 \(C_5\) 作平均投影是正合的，且与取纤维交换。因为右端不含权零，不变 Ext 核就是 \((V^\vee)^{C_5}\)，在每个纤维都由 \([y]\) 生成。这证明了不变核的基变换，即使普通 Ext 在中心增维时仍成立。[Serre 对偶及等变正合列][characters] · [相对 Serre 构造的先例][moduli]

若 \(F_j\) 是上述框中 \(K_XL^2\) 局部截面在第 \(j\) 个分支的值，则对 \(t\ne0\)
\[
 \lambda_t(F)=\frac{1}{5t}\sum_{j=0}^4\zeta^{-3j}F_j .
\]
在相对自由基中，\(\lambda\) 始终只是第 \(y\) 个坐标的投影，故 \(\lambda_0(y)=1\)。在每个自由点上，单点留数系数均非零。取此生成元形成
\[
 0\longrightarrow\mathcal L^{-1}\longrightarrow
 \mathcal E\longrightarrow\mathcal L\mathcal I\longrightarrow0 .
\]
理想 \(\mathcal I\) 对 \(\Delta\) 平坦，来自结构层和平坦 \(\mathcal O_{\mathcal Z}\) 的正合列，两端因而平坦并使 \(\mathcal E\) 平坦。非零不变类给保持两端提升的等变结构。保持两端恒等的自同构由 \(\operatorname{Hom}(\mathcal L\mathcal I,\mathcal L^{-1})=0\) 排除，故生成元五次复合为恒等。两端的行列式乘积在 \(\mathcal Z\) 外等变平凡，并跨余维二延拓。把生成元换成全纯单位倍只改扩张标架。已发表的实相位证书给出 \(0<t<1\) 的稳定丛。将五点取值写进全纯局部框后，任一四点子式在 \(t=0\) 的坏点孤立。缩小 \(\Delta\)，穿孔复圆盘上也保持四点取值同构、局部自由和同一实 \(\omega\) 下的稳定性。稳定性用的是面积界内唯一的有效除子类 \(f\)，以及四点取值排除任何 theta 平移含有全部五点。[相位定理及全纯四点行列式][phase] · [对实际 \(\omega\) 的稳定性][orbit]

还可从相位证书核对普通中心取值的秩。未加纤维角色时，沿分支取值的 Fourier 指标 \(m=0,1,2,4\) 分别对应 \(1,x,x^2,xy\)。基中的取值阶为 \(0,1,2,2\)，证书给这四个截面 Fourier 分量的精确阶为 \(0,2,2,2\)。证书的度量归一因子沿五个分支相同、在原点可逆，故切换到全纯框不影响阶数。除以各基的取值阶所对应的 \(t\) 幂后，中心像为 \(\operatorname{span}(1,x^2,xy)\)，普通中心 Ext 核还含 \([x]\)，它的权为 \(-2\)。[端点 Fourier 阶，§2–3][phase]

## 3. 剩余概形和双对偶

局部 Ext 中 \(A\) 对留数的作用是 \((a\lambda_0)(b)=\lambda_0(ab)\)。中心乘法中只有 \(1\cdot y\) 和 \(y\cdot1\) 能产生 \(y\) 项，故
\[
 \operatorname{Ann}_A\lambda_0=\langle x,x^2,xy\rangle,\qquad
 A'=A/\operatorname{Ann}_A\lambda_0=\mathbb C[y]/(y^2),\qquad I_{Z'}=(x,y^2).
\]
这条剩余概形沿 \(y\) 切向，长二且为局部完全交。\(\lambda_0\) 经 \(A'\) 分解，诱导留数 \(\lambda'\) 在 \(A'\) 上给非退化乘法配对。故 \(\lambda'\) 生成 \(A'\) 的对偶模。对 \(Z'\) 的全局取值中，含权零的 \(y\) 不出现，常数方向则由 \(2L\) 在原点无基点得到。因此 \(\lambda'\) 是唯一扩张类直线的生成元。这里的无基点也可用平方定理把两张避开原点的 theta 平移 \(\Theta+2T,\Theta-2T\) 的截面相乘得到。[五张 theta 平移的原点取值][phase] · [平方定理和四点判据][orbit]

自然性把由 \(\lambda'\) 产生的扩张
\[
 0\longrightarrow L^{-1}\longrightarrow B
 \longrightarrow L I_{Z'}\longrightarrow0
\]
沿 \(L I_Z\hookrightarrow L I_{Z'}\) 拉回为中心扩张 \(E_0\)，其中 \(Z=Z_0\)。\(B\) 在 \(Z'\) 外局部自由，局部完全交的生成元判据给在 \(Z'\) 上也局部自由。拉回给 \(E_0\hookrightarrow B\)，商 \(L(I_{Z'}/I_Z)\) 在原点长三，故 \(B=E_0^{**}\)。[Serre 局部自由判据][jet]

为识别 \(B\)，令 \(p=-T\)，\(p_j=jp\)，并给每条 \(P_{kp}\) 取原点权零的提升。\(L_0\) 在 \(p_j\) 的纤维权为 \(w_j=3j^2\)，而 \(H^0(L_0)\) 的唯一权为 \(2\)。平移并将 \(L\otimes P_{kp}\) 的原点纤维恢复为权 \(1\)，得到其唯一截面的权 \(2+1-w_k\)。所以 \(k=\pm1\) 时截面不变，在原点必消失。\(k=0,\pm1\) 对应的三个点正好是光滑属二 theta 曲线的三个 \(g\) 不动点，故 \(k=\pm2\) 的截面在原点非零。光滑性和固定点计数也见实相位证书 §4。[固定纤维与平坦线权][characters] · [光滑 theta 与三个固定点][phase]

取不变非零截面 \(s_\pm\in H^0(LP_{\pm T})\)。它们的除子分别为 \(\Theta\mp T\)。两个局部方程在纤维权 \(1\) 的框中均有函数权 \(-1\)，且曲线光滑，故线性项均为 \(x\) 的非零倍，两张曲线共享 \(y\) 切向。两张平移互异且不可约，交数为 \(f^2=2\)。原点已经贡献至少二，故恰在该点相交且交长为二。图形 \(x=a_\pm y^2+O(y^7)\) 的指数由 \(3d\equiv1\pmod5\) 给出。反演交换两图，给 \(a_-=-a_+\)，交长恰二迫使 \(a_+\ne0\)。两张曲线与 \(y\) 轴的接触阶也恰为二，公共交概形的理想正是 \((x,y^2)\)。Koszul 序列给出
\[
 0\longrightarrow L^{-1}
 \xrightarrow{(s_+,s_-)} P_T\oplus P_{-T}
 \xrightarrow{(-s_-,s_+)} L I_{Z'}\longrightarrow0 .
\]
该序列在 \(Z'\) 上给生成元，因唯一扩张直线可辨认出 \(B\) 的等变同构类型。因此中心层可全局写为
\[
 E_0=\ker\big[P_T\oplus P_{-T}\xrightarrow{(-s_-,s_+)}
                      L(I_{Z'}/I_Z)\big].
\]
在 \(A\) 中两截面的函数部分都为 \(x\) 的非零倍。以原点权零的局部等变框调节常数后，中心层的局部条件成为 \(x(v-u)=0\) 于 \(A\)。乘 \(x\) 的核在局部环中的逆像为 \((x,y)^2\)，于是 \(E_{0,0}\simeq\mathcal O_{X,0}\oplus(x,y)^2\)，缺陷商的权为 \(0,-1,-3\)。这一计算也给出饱和秩一过滤
\[
 0\longrightarrow P_T I_{(x,y)^2}\longrightarrow E_0
 \longrightarrow P_{-T}\longrightarrow0 ,
\]
其中 \(I_{(x,y)^2}\) 是原点第一无穷小邻域的理想，右端箭头是第二投影，在原点也满射。

## 4. 实际度量下的 Uhlenbeck 极限

两平坦线的斜率在实际 \(\omega\) 下均为零。它们的直和是斜率多稳定丛，\(E_0\) 是同斜率的无挠子层，故半稳定。上面的秩一过滤给出
\[
 (\operatorname{Gr}_\omega E_0)^{**}=P_T\oplus P_{-T},
 \qquad C(E_0)=3[0].
\]
其代数循环的重数来自左端 \(P_T I_{(x,y)^2}\) 的双对偶商，长三。用 \(\operatorname{ch}(I_Z)=1-[Z]\) 计算，\(\int_X c_2(E_t)=\int_X c_2(E_0)=5-f^2=3\)，而平坦双对偶的 \(c_2\) 为零。

采用 Zhou 的公开预印本 arXiv:2610.01221v1，命题 5.3。它对固定紧 Kähler 曲面 \((X,\omega)\) 上的无挠斜率半稳定解析平坦族成立。若一列纤维稳定且局部自由，则每个 Uhlenbeck 极限的全纯丛为中心层斜率分次的双对偶，能量循环为该分次的代数循环。这里 \(X\) 紧且 \(\omega\) 固定，圆盘族解析平坦，中心半稳定，穿孔纤维稳定且局部自由，行列式有固定平凡化。穿孔纤维的光滑拓扑类型在路径上相同，DUY 给出这批原度量联络。因此这个比较直接适用于原无理 Kähler 类，并适用于圆盘内任一实数列 \(t\to0\)。所有子列极限相同，给出 Uhlenbeck 意义的极限。实相位 \(t\to1\) 令 \(s=t-1\)，因每个 \(v_i\) 是周期格向量，\(Z(1+s)=Z(s)\)，结论相同。[解析比较定理，命题 5.3][zhou] · [Uhlenbeck–Yau](https://doi.org/10.1002/cpa.3160390714)

环面上 \(\operatorname{Pic}^0(X)\) 的每条全纯线对应唯一的酉平坦和乐。沿标记格向量 \(n=(n_i)\) 取约定 \(\operatorname{Hol}_{P_a}(n)=\exp(2\pi i f(a,n))\)。\(f(p,e_i)=(1,1,-4,1)_i/5\)，故 \(\rho(n)\) 的无序特征值为 \(\zeta^{\pm\sum_i n_i}\)。按 \(P_T,P_{-T}\) 排列时，\(T=-p\) 给对角指数 \(-\sum_i n_i,+\sum_i n_i\)。若用 \(\Theta+T\) 的除子标签命名正支，正支就是这里的 \(P_{-T}\)，和乐两列随之交换。反转复取向回到物理取向，光滑纤维的曲率由反自对偶变为自对偶，\(\int_{\mathrm{phys}}\operatorname{ch}_2(E_t)=+3\)。平坦端的光滑荷为零，取 \(-\operatorname{tr}_{\mathbb C^2}\) 归一时能量测度趋于 \(24\pi^2\delta_0\)。循环记录总重数及支集。[平坦和乐与标记约定][characters] · [经典作用的归一化][moduli] · [早先物理手征与荷约定][native]

最后可核对规范极限的五阶提升。Uhlenbeck 规范下，在原点外的 \(g\)-不变紧集上，提升是覆盖 \(g\) 的平行酉同构。酉界和连接的光滑收敛给出平行映射的光滑子列极限。极限仍为行列式一且五次复合恒等，跨原点由光滑平坦连接延拓。两条和乐互异且各自被 \(g\) 固定，所以极限提升在两条线上分别作用。以 \(P_p\) 为第一条，其在 \(p_j\) 的原点归一纤维权为 \(w_{j+1}-w_j-w_1=j\)。任意另外提升会给两条线乘 \(\chi^a,\chi^{-a}\)。而 \(E_t\) 在五个固定点的纤维权为 \(\pm(1+w_j)\)，源于自由轨道避开固定点。原点外的 \(p_1,p_4\) 都要求无序权对为 \(\{\pm1\}\)。于是 \(a+1\equiv\pm1\) 且 \(a-1\equiv\pm1\)，唯一解为 \(a=0\)。因此平坦端的提升与代数双对偶的提升吻合，原点处其权为 \((0,0)\)。光滑 \(E_t\) 在原点的权为 \(\{\pm1\}\)，而该点正是规范收敛时剔除的泡点。[五个固定纤维的原提升][moduli] · [Appell–Humbert 与原点归一][characters]

## 5. 复算与范围

在 replay 目录执行下列命令。程序读取两份带 SHA-256 的公开 Python 输入，精确重算整数格、循环角色和 Lefschetz 迹。它在五阶分圆整数环上逐列核对留数 Fourier 投影，计算中心乘法配对的秩和湮灭子，复算双对偶缺陷与极限提升的有限角色。解析平坦性、theta 交长以及实度量的规范收敛由上述证明和所引定理给出。[复算程序](ch39-cyclic-serre-flat-double-dual-at-collision.py)

~~~sh
python3 -B ch39-cyclic-serre-flat-double-dual-at-collision.py
~~~

在 Python 3.12.13 上运行，退出码为 \(0\)，标准错误为空。含末尾换行的 573 字节标准输出 SHA-256 为 `9b808f8f7f3de6343cf7ee6f8ce450fcdffd674a203864d52fd493817027fe15`。输出给出中心留数配对秩 \(2\)，缺陷商的三个权 \(0,4,2\)，以及平坦端在原点的两条纤维权 \(0,0\)。

结论覆盖固定 \(G_0\)、固定对称五角星极化和标记直线 \(tv_1\) 的碰撞。本结果把该连续秩二味丛的端点定位为一个可约平坦对及单点总泡荷。原 §33.9 的规范阈值与电弱标度、相互作用格点手征三代、质子稳定性、引力与暗能量四问仍开放。按从同一主联络出发且无事后拟合的原书标准，解决数为 \(0/4\)。[《量子计算的几何直觉》§33.9][book] · [《Omega 统一》§15.3][omega]

[source]: https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md
[source-py]: https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py
[native]: https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-native-nonabelian-instanton-three-modes.md
[orbit]: https://github.com/the-omega-institute/trureturing-experiments/blob/61933acbd859d5edd5fb3411b8776de20a74ffd0/experiments/ch39-omega-research/replay/ch39-cyclic-five-step-orbit-serre-index.md
[jet]: https://github.com/the-omega-institute/trureturing-experiments/blob/61933acbd859d5edd5fb3411b8776de20a74ffd0/experiments/ch39-omega-research/replay/ch39-four-jet-weierstrass-cyclic-charge-two.md
[phase]: https://github.com/the-omega-institute/trureturing-experiments/blob/ff182336f52e2f977bccc112acb6c185948eb182/experiments/ch39-omega-research/replay/ch39-cyclic-serre-phase-exception-set.md
[moduli]: https://github.com/the-omega-institute/trureturing-experiments/blob/968d192c833de5189a910c37409c3dd5dbfe2924/experiments/ch39-omega-research/replay/ch39-cyclic-serre-invariant-moduli-dimension.md
[characters]: https://github.com/the-omega-institute/trureturing-experiments/blob/7aff911026e0e166b42fb40425eb4f3a5f622bec/experiments/ch39-omega-research/replay/ch39-cyclic-serre-family-characters-and-ckm.md
[zhou]: https://arxiv.org/abs/2610.01221v1
[book]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q1-action-and-ew
