# 普通周期标量交点的一圈非零绕行真空能与半径力

在书库 #5520 的原荷三味联络与自旋 \(0011\) 上，加九份 \(10^9\,\mathrm{GeV}\) 的普通周期 \(10\oplus\overline5\) 复标量家族及八份普通周期复弱双态。取 \(M=M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)。从各塔的覆盖热迹去掉零绕行后，对每个允许的味联络、整个 \(|d|\le 10^{-3}\) 周的短线角带，以及一圈与纯规范两圈重调的两组质量盒，得到
\[
-0.17962<\frac{V_{\ne0}}{M^4}<-0.0205183,\qquad
-0.71845<\frac{\partial_{\log M}V_{\ne0}}{M^4}<-0.0820733.
\]
固定维数标记拉回下的半径增大方向有 \(\partial_{\log R} V_{\ne0}=-\partial_{\log M} V_{\ne0}>0\)。这给出第一问规范匹配点在第四问中的同场谱有限物质贡献及其径向变分。 [书库 #5520][book] · [零角交点][one] · [两圈重调盒][two]

## 正谱与零绕行的定义

内周期坐标取 \(x\in\mathbb R^4/\mathbb Z^4\)，用 \(G_0=I-\mathbf1\mathbf1^{\mathsf T}/5\) 表示固定形状。写 \(q_*(w)=w^{\mathsf T}G_0w\)、\(Q[n]=|n|^2+(\sum n_i)^2\)、\(e=(0,0,1,-1)\)、\(b=de\)、\(h=e/2\equiv(0,0,1/2,1/2)\)。原五塔的超荷整数为 \(q_r=6Y_r=(1,-4,2,-3,6)\)，色弱重数 \(c_r=(6,3,3,2,1)\)。标量家族与双态的角色分别为 \(q_rb\) 和 \(3b\)，原费米子角色为 \(h+q_rb\)。标量谱为 \(m^2+M^2Q[n+\theta]\)，全体 KK 动量 \(n\) 都计入，包括 \(n=0\)。周期双态的两个弱分量各为一个复标量，八份共十六个复分量。 [场表与正谱][one]

每个固定光滑、自对偶、保联络 \(C_5\) 等变的荷三 \(SU(2)\) 味联络 \(A\) 上，原负手征平方为两份秩二味协变 Laplace 算子。若其核有平行截面，非零 \(SU(2)\) 曲率在秩二基本表示中作用可逆的点会使该截面为零。故负手征核为空，而正手征的三个 Weyl 零模由指标给出。每个负手征本征态与另一手征的正本征态配为一个四维 Dirac 模。原半角色的最低平方谱 \(s(h)>0.12\)，且在 \(|d|\le10^{-3}\) 中，全部五塔都满足 \(m_k^2/M^2>(\sqrt{0.12}-6\sqrt2/1000)^2>0.11419\)。这两个谱界用的是原等变 Gram 估计和协变导数的 min–max 比较。 [原热迹与手征配对][energy] · [全角带正谱][gap]

先在普适覆盖上用原丛甲板作用识别端点纤维，在一个基本域积迹，再对每个绕行乘平坦角色。设 \(a_w(A,\tau)\) 是负手征平方在完全未乘角色时的这样一个绕行系数，其中 \(\tau=M^2 t\)，\(t\) 为有量纲固有时。四元数反酉结构给出实性，Kato 支配给 \(|a_w|\le4 k_w\)，
\[
k_w(\tau)=\frac{\pi^2}{\sqrt5\,\tau^2}e^{-\pi^2 q_*(w)/\tau}.
\]
在每个求和中取 \(w\ne0\)，即从压紧热迹删去覆盖空间对角项 \(a_0(A,\tau)\) 或 \(k_0(\tau)\) 的**全固有时**贡献。味联络上的 \(a_0\) 由协变算子决定。自由 \(4k_0\) 只提供上界。这个定义也可从两手征的配对来核对。两手征热迹之差对任意平坦角色都恒为三，故其角色 Fourier 系数在 \(w\ne0\) 全为零。负手征的热迹已经直接计数物理 Dirac 正谱。三代无质量四维 Weyl 模及其他仅作四维输入的 SM 场没有附加的 KK 绕行项。 [原覆盖核和行列式][energy]

一个四维 Dirac 层的实欧氏对数行列式系数是 \(-2\)，一个复标量是 \(+1\)。Schwinger 表示给出负号，外部动量积分给 \((4\pi t)^{-2}\)。换成 \(\tau\) 后，\(dt/t^3=M^4d\tau/\tau^3\)。令 \(s=(m/M)^2\)，单个复分量的周期读数为
\[
J(s)=\frac{1}{16\pi^2}\int_0^\infty \frac{e^{-s\tau}}{\tau^3}\sum_{w\ne0} k_w(\tau)\,d\tau.
\]
带角色时逐项乘 \(\cos(2\pi w\cdot\theta)\)。Dirac 部分的 \(a_w\) 乘 \(2c_r\cos(2\pi w\cdot(h+q_rb))\) 并用同一积分归一化。因此在零角
\[
\frac{V_{\ne0}}{M^4}=C_F(A)-135J(s_S)-16J(s_H),\qquad
|C_F(A)|\le 2\cdot4\cdot 15 J(0)=120J(0).
\]
四来自内负手征的复秩，二来自四维 Dirac 对数行列式。费米子没有另加体质量，\(C_F(A)\) 依赖指定联络。用 \(\sum q_*^{-4}<\infty\) 与支配界可直接证明各绕行积分绝对收敛。

## 半径导数与质量盒

对每个 \(M\)，在同一带标记的坐标、丛和自旋结构上拉回。径向路径只缩放内部度量 \(g_{\rm int}=(2\pi/M)^2G_0\)。固定形状、四维外部度量、无量纲味联络、Wilson 和乐及有量纲标量体质量。自对偶性在四维内空间的常数缩放下保持。费米子的每个平方质量随 \(M^2\) 缩放，重新归一化的热迹及 \(C_F\) 不含 \(M\)。 [物理 KK 单位][units]若随半径重选味联络、和乐、体质量或规范匹配参数，需要对指定路径另求导。

定义 \(D=M^{-4}\partial_{\log M}V_{\ne0}\)，且 \(L=\sum_{w\ne0}q_*^{-3}/(8\sqrt5\,\pi^6)\)。在该固定物理质量路径上，
\[
D(A,0)=4C_F(A)-135\bigl[4J(s_S)-2s_SJ'(s_S)\bigr]
                 -16\bigl[4J(s_H)-2s_HJ'(s_H)\bigr].
\]
在积分内，标量核 \(e^{-x}\) 变为 \((4+2x)e^{-x}\)，其中 \(x=s\tau\)。后一核属于 \([0,4]\)，控制了求导的支配积分。它与 \(4\) 的差至多 \(2x\)，因为该差的导数为 \(2(1+x)e^{-x}\le2\)。同理 \(1-e^{-x}\le x\)。应用 \(\int_0^\infty\tau^{-5}e^{-u/\tau}\,d\tau=6/u^4\) 和 \(\int_0^\infty\tau^{-4}e^{-u/\tau}\,d\tau=2/u^3\)，得到
\[
0\le J(0)-J(s)\le Ls,\qquad
0\le 4J(0)-[4J(s)-2sJ'(s)]\le 2Ls.
\]
在零角，记 \(U=135s_S+16s_H\)，则 \(V_{\ne0}/M^4\le-31J(0)+LU\) 且 \(D\le-124J(0)+2LU\)。用 \(q_*\ge4/5\)、\(\sum q_*^{-5/2}<302\) 及十条最短绕行 \(\pm e_i,\pm\mathbf1\) 的贡献，已得 \(V_{\ne0}/M^4<-0.013376\) 与 \(D<-0.053506\)。两组 \(m_H/\mathrm{GeV}\) 盒为 \((13673.79465,13673.79467)\) 与 \([430290,430335]\)，均由上述最大质量统一控制。固定同一 \(A,d,M\)，从旧质量盒换到重调盒，一圈 \(V_{\ne0}/M^4\) 和 \(D\) 的变动绝对值分别小于 \(1.91\times10^{-23}\) 和 \(3.82\times10^{-23}\)。对各积分核使用其关于平方质量比的导数绝对值界 \(L\) 或 \(2L\) 即得。 [原一圈质量][one] · [纯规范两圈匹配的质量盒][two] · [原格和][winding]

## 短线角的统一排除

费米子参考角色 \(h\) 是二阶点，标量参考角色为零，所以每个余弦相对零角的变动由 \(2\pi^2q_r^2(w\cdot e)^2d^2\) 控制。按复分量单位加总荷平方重数，得到 \(8\cdot120+9\cdot120+16\cdot9=2184\)。在五步的四维零和子空间，绕行壳受五位置换作用，二阶矩为标量矩阵。沿 \(e\) 有 \(Q[e]=2\)，故
\[
\sum_{w\ne0}(w\cdot e)^2 q_*(w)^{-4}
=\tfrac12\sum_{w\ne0}q_*(w)^{-3}.
\]
因此 \(V_{\ne0}/M^4\) 的角变动绝对值至多 \(B d^2\)，其中 \(B=819\sum q_*^{-3}/(\sqrt5\,\pi^6)\)。径向读数 \(D\) 的角变动绝对值至多 \(4B d^2\)，因为各径向核至多为未加质量的核的四倍。同一个支配界适用于每个允许的味联络。 [原短线角能上界][tolerance]

用整数五元组 \((w,0)\) 模共同平移表示绕行。将最小坐标移到零，从首个零坐标枚举全部直径至多 8 的代表。直径 \(j>0\) 壳有 \((j+1)^5-2j^5+(j-1)^5=20j^3+10j\) 项。中心化坐标的平方和即 \(q_*(w)\)，两端点的平方和至少 \(j^2/2\)。又 \(5q_*\) 是十个无序对差平方和，最小非零值为 4。对 \(p=3,4\)，直径 \(>N\) 的尾由
\[
2^p\left(\frac{20N^{4-2p}}{2p-4}+\frac{10N^{2-2p}}{2p-2}\right)
\]
控制。逐项用 Arb 包围有限格和后得到 \(0.00066242624<J(0)<0.00066277326\)、\(L<0.002577143\) 和 \(B<16.885441\)。下界直接用各核绝对值的合计，\(V_{\ne0}/M^4\ge-271J(0)\)、\(D\ge-1084J(0)\)。上界由
\[
\frac{V_{\ne0}(A,de)}{M^4}\le-31J(0)+LU+Bd^2,\qquad
D(A,de)\le-124J(0)+2LU+4Bd^2
\]
给出。两式还覆盖完整闭盒 \(0\le m_S/M,m_H/M\le11/50\)、\(|d|\le10^{-3}\)，此盒上界分别为 \(-0.00168\) 和 \(-0.04440\)。对物理输入，沿 \(R\propto M^{-1}\) 的该项广义力密度为 \(-\partial_R V_{\ne0}=M^4D/R<0\)，指向较小半径。 [有向区间复算][replay]

## 从规范匹配到第四问

在旧一圈尺度 \(5.001786321893156\ldots\times10^{13}\,\mathrm{GeV}\)，\(|d|\le1.55\times10^{-14}\) 的每个稳定首钟给三支逆耦合极差 \(<0.00097712\)，落在上述严格负导数区域。公开的全圆证书还将同参数下所有千分之一达标角限制在 \(|d|<1.60\times10^{-14}\)。控制同时覆盖重调质量的零角两圈交点和保持原质量的两圈偏角交点 \(|d|<5.0691\times10^{-12}\)。两圈证书约束规范流，此处的物质能与半径力取同一个高斯一圈行列式。 [一圈小角容差][tolerance] · [一圈全圆筛选][circle] · [两圈零角重调][two] · [两圈偏角交点][twoshift]

以 OMEGA 数学所引用的冻结 \(\mathrm{RH}\) 定理为临界线输入，已有公开计数给上述一圈规范达标窗内的实际稳定零点编号。比如显式移动窗口证书给每个足够高的中心一个严格正的计重下界。对其每个编号，在各自的味联络上作相同固定拉回，都得到上面的径向障碍。格和与热核估计是书面推导和有向区间复算。 [OMEGA 数学][omega] · [冻结 RH][rh] · [显式移动窗][moving]

若同一固定四维度量下写总能量 \(V_{\rm total}=V_{\ne0}+V_{\rm rest}\)，在上面的物理盒内，驻点至少需要 \(\partial_{\log M}V_{\rm rest}>0.0820733M^4\)。局部反项、裸真空项、经典或量子引力作用的 \(M\) 依赖需要完整作用量给定。Einstein 标架若需随体积 Weyl 缩放，必须将总能量和度量共同转换。把物理体质量设为半径的函数还会引入质量导数。上述界只约束一圈有限非局部物质项，观测 \(\Lambda\) 仍须联合求解全作用的半径驻点、四维引力归一化和真空能。

## 复算

从公开 ZIP 解压，使用 Python 3.12 和 python-flint 0.9.0 运行：
~~~sh
python3 -B ch39-periodic-scalars-nonzero-winding-radial.py
python3 -B -O ch39-periodic-scalars-nonzero-winding-radial.py
~~~

[book]: https://github.com/the-omega-institute/trureturing-books/pull/5520
[one]: ch39-periodic-scalars-zero-wilson-crossing.md
[two]: ch39-periodic-scalars-two-loop-flow.md
[energy]: ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[units]: ch39-instantonic-collision-twist-spectrum.md
[gap]: ch39-small-wilson-angle-excludes-all-common-matching-windows.md
[winding]: ch39-complete-scalar-families-stabilize-the-wilson-crossing.md
[tolerance]: ch39-periodic-scalars-actual-zero-angle-tolerance.md
[circle]: ch39-periodic-scalars-full-circle-exclusion.md
[twoshift]: ch39-periodic-scalars-fixed-mass-two-loop-wilson.md
[moving]: ch39-periodic-scalars-moving-zero-window.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[replay]: ch39-periodic-scalars-nonzero-winding-radial.py
