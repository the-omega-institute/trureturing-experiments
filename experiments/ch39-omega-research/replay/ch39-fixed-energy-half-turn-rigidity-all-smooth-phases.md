# 固定一圈能量与 KK 标尺下的半周刚性

在原五费米子塔模型中，固定五步平坦度量、自旋 \(0011\)、1 TeV 中心输入、\(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\) 和由中心输入确定的同一一圈能量 \(\mu_*=6.6994323374144089\ldots\times10^{14}\,\mathrm{GeV}\)。对每个光滑、物理自对偶的荷三 \(SU(2)\) 联络，若它保联络、保行列式地覆盖原五循环 \(C_5\)，则三支精确交点强制
\[
d=\tfrac12\pmod 1.
\]
记 \(t\in[-1/2,1/2]\) 为 \(d-\tfrac12\) 的最短实提升，\(\Delta\) 为三支逆耦合极差。更具体地，
\[
\begin{array}{ll}
\Delta>230000\,t^2,&0<|t|<1/4000,\\
\Delta>0.02,&1/4000\le |t|\le 1/2 .
\end{array}
\]
第一条覆盖任意小的非零偏移。背景可以随相位变化，证明逐背景使用同一常数。若直接以协变标量 Laplacian 定义原五塔，算子证明适用于任意光滑荷三 \(C_5\) 等变 \(SU(2)\) 联络。对物理 Dirac 塔，自对偶性提供负手征曲率项消失这一前提。具有非零负手征曲率项的情形超出此处的谱判据。[固定能量角带][angular] · [固定尺度与谱约定][mass] · [原场表和精确交点][fixed]

## 1. 固定能量的投影

在 \(X=\mathbb R^4/\mathbb Z^4\) 上取 \(G_0=I-\boldsymbol1\boldsymbol1^{\mathsf T}/5\)，短线方向 \(e=e^3-e^4\)，对偶范数 \(\|e\|_*^2=2\)。设 \(H_0=\nabla^*\nabla/(4\pi^2)\) 为秩二味平方算子，\(H_{1/2}\) 为先加角色 \(e/2\) 的平方算子。以 \(y\) 表示沿单位协向量 \(e/\sqrt2\) 的附加角色参数，从任一中心出发都有
\[
H(y)=H(0)+2yD+y^2 I,\qquad D=-i\nabla_{e^\sharp/\sqrt2}/(2\pi),\qquad
\|Dv\|^2\le \langle v,H(0)v\rangle .
\tag{1}
\]
在半角色中心，\(D\) 使用该中心的联络。荷三排除两个中心及其任意实扭转的平行截面。若有平行截面，曲率湮灭它，无迹反厄米的味曲率遂处处为零。负手征有两份相同的味平方算子，正质量两手征配对后，曝光量可写成味热迹的积分。令
\[
a=(M_{\rm KK}/\mu_*)^2,\qquad b=(M_{\rm KK}/10^3\,\mathrm{GeV})^2,
\qquad \Phi(\lambda)=\int_a^b e^{-\tau\lambda}\frac{d\tau}{\tau}.
\]
记 \(W_{\rm o}(y)=\operatorname{Tr}\Phi(H(y))\) 为从角色 \(0\) 出发的曝光量，\(W_{\rm e}(y)\) 为从角色 \(e/2\) 出发的曝光量，两者均含整个味谱。曝光量原式的因子 \(1/2\) 与两重负手征旋量相消。两中心的平坦线都带有平行实结构，可局部选取实平行标架，味反酉 \(J\) 满足 \(J^2=-1\)，保持中心算子并把 \(D\) 送到 \(-D\)。所以两类曝光量都为偶函数。[谱与重数约定][mass]

五塔按照 \(Q,U,D,L,E\) 排列，超荷整数为 \(1,-4,2,-3,6\)。令 \(y=\sqrt2\,t\)，固定自旋给奇荷以中心 \(0\)，给偶荷以中心 \(e/2\)。投影 \(P=(5,3,-8)\) 在该 \(\mu_*\) 上消去标准模型基线，且与五塔群迹权重的内积依次为 \((-4,0,-4,4,4)\)。原一圈式 \(A=A^{\rm SM}-(2\pi)^{-1}\sum_r B_r W_r\) 因而给
\[
\begin{split}
S(y)&=W_{\rm o}(3y)-W_{\rm o}(y)+W_{\rm e}(6y)-W_{\rm e}(2y),\\
P\cdot A&=-\frac{4}{2\pi}\,S(y),\qquad |P\cdot A|\le8\Delta .
\end{split}
\tag{2}
\]
最后一条来自把三支同时减去最小值，再用 \(P\) 的正、负系数各有绝对和 \(8\)。此处能量由中心输入精确确定，复算用 \(891.21806465<a<891.21806466\) 与 \(b=4\times10^{26}\)。[两个投影][angular] · [固定能量与场表][mass]

## 2. 近交点强制未扭转首能量进入闭界内

以下先取 \(\Delta\le0.02\)。固定能量的两个双重态投影给 \(|t|<1/4000\)。令 \(s\) 为 \(H_0\) 的首本征值。味平方在中心 \(0\) 具有四元数结构，首本征值至少二重，第四味本征值与第三相等。角带证书使用的热支配给 Dirac 热迹 \(\le4\Theta(T)\)，其中
\[
\Theta(T)=\sum_{n\in\mathbb Z^4}e^{-T(|n|^2+(\sum_i n_i)^2)} .
\]
取 \(T=4\)，有 \(2e^{-4(0.17)}>\Theta(4)\)，故第三味本征值大于 \(0.17\)。在偶中心，原 Gram 估计中和、差标量角色的平方隙都为 \(1\)，给首味本征值 \(s_{\rm e}>0.12\)。具体地，若 \(s_{\rm e}\le0.12\)，则该估计要求 \(2\le e^{3s_{\rm e}}\Theta(3)+4s_{\rm e}\le e^{0.36}\Theta(3)+0.48<2\)。[Gram 估计 §§1–3][gram] · [半周谱隙 §§1–2][mass]

对于任意谱序号，实角色的变化令平方根变动至多 \(|y|\)，这是对协变导数用三角不等式和 min–max 的结果。因 \(6\sqrt2/4000<0.002122\)，各偶塔全谱平方隙大于 \(0.118\)，两座奇塔从第三味层起的平方隙大于 \(0.16\)。若某子塔有平方隙 \(g\)，且 \(K_{\rm Dirac}(5)<4.1\)，其曝光量小于
\[
R(g)=\frac{4.1 e^{-(a-5)g}}{2ag}.
\]
于是 \(R(0.118)<10^{-46}\)，\(R(0.16)<10^{-62}\)。原 \(k_Q=(-5,3,2)/8\) 投影给
\[
W_Q=W_*+\tfrac12(W_U+W_E)-2\pi k_Q\cdot A,\qquad
|k_Q\cdot A|\le 5\Delta/8,\qquad W_*=14.27147027368415741\ldots.
\]
代入以上常数，得 \(14.19<W_Q<14.36\)。[质量的 min–max 界和热迹尾][mass] · [\(k_Q\) 投影][angular]

令 \(z_0=\sqrt{s}\)。首两味层在 \(Q\) 扭转中的平方根分别落在 \(z_0\pm\sqrt2\,|t|\) 的区间，且 \(\sqrt2\,|t|<0.000354\)。若 \(z_0\le0.0003\)，则 \(W_Q\ge2\Phi(0.000654^2)>14.36\)。若 \(z_0\ge0.0012\)，则 \(W_Q\le2\Phi(0.000846^2)+R(0.16)<14.19\)。两次比较都使用原积分的有限双端。因此
\[
9\times10^{-8}<s<1.44\times10^{-6}.
\tag{3}
\]
与 \(0.17\) 的第三本征值界合用，中心首能级恰为复二重。实扭转的首两味层与其余层在整个 \(|y|\le3\sqrt2/4000\) 上隔开。偶中心只需要全谱正隙。

## 3. 五循环约束线性劈裂

令 \(\Pi\) 为 \(H_0\) 的首味空间投影。对任一平行实切向量 \(v\)，\(D_v=-i\nabla_v/(2\pi)\)。压缩 \(T(v)=\Pi D_v\Pi\) 为无迹 Hermitian 算子，因为 \(J T(v)J^{-1}=-T(v)\)，且 Hermitian 的迹为实数。用
\[
\mathcal C(v,w)=\tfrac12\operatorname{tr}\!\bigl(T(v)T(w)\bigr)
\]
定义切空间上的实对称半正定型。其秩至多为三，这是复二维无迹 Hermitian 空间的实维数。取正交切标架 \(v_i\) 和首空间正交基 \(\psi_1,\psi_2\)，则
\[
\operatorname{tr}_{TX}\mathcal C=\tfrac12\sum_{i,j}\|\Pi D_{v_i}\psi_j\|^2
\le\tfrac12\sum_{j=1}^2 \langle\psi_j,H_0\psi_j\rangle=s .
\]
保联络五循环酉作用使 \(\mathcal C\) 不变。切表示是频率 \(1,2\) 的两个不等价实旋转平面，各自上的不变对称型为标量。秩至多三，所以至多一面有正系数，该系数至多 \(s/2\)。

五步取值把协向量等距送入 \(\sum_{i=1}^5 \xi_i=0\) 的欧氏子空间。\(e\) 的五步值为 \((0,0,1,-1,0)\)，两个非零分量相邻。单位方向 \(e/\sqrt2\) 在第 \(j=1,2\) 个旋转平面上的平方投影由离散 Fourier 分解给出，为 \(2(1-\cos(2\pi j/5))/5\)，即 \((5-\sqrt5)/10,(5+\sqrt5)/10\)。所以 \(\Pi H(y)\Pi\) 的两本征值可写为
\[
\lambda_\pm^{\rm c}(y)=s+y^2\pm k y,\qquad
k^2=4\mathcal C(e^\sharp/\sqrt2,e^\sharp/\sqrt2)\le 4c s,\qquad
c=\frac{5+\sqrt5}{20}.
\tag{4}
\]
用原角色参数 \(x=y/\sqrt2\) 时，线性劈裂系数的平方至多 \(4cs\|e\|_*^2\)。这一步只需原五步上的保联络提升，无需知道首味空间的具体循环角色。[五步等距及原循环][gram]

## 4. 首两层对曝光量的贡献

记 \(u=y^2\)，先在 \(|y|\le3\sqrt2/4000\) 上比较。压缩本征值的乘积为
\[
\mathcal D(u)=s^2+(2-k^2/s)su+u^2.
\]
由 \(2-4c>0.55\) 和 \(\mathcal D(u)\le(s+u)^2\)，
\[
\frac{d}{du}\log\mathcal D(u)\ge\frac{0.55}{s+u}>200000
\tag{5}
\]
在整个区间成立，包括 \(u=0\)。对真实算子，用 \(\Pi\oplus(1-\Pi)\) 分块。补空间的实扭转二次型下界大于 \((\sqrt{0.17}-|y|)^2>0.16\)，非对角块 \(B\) 的算子范数至多 \(2|y|\sqrt{s}\)。将补块保留 \(0.08 I\)，用另一半界配平方，得到
\[
H(y)\ \ge\
\operatorname{diag}\!\left(\Pi H(y)\Pi-50su\,I,\ 0.08I\right).
\]
两压缩本征值都小于 \(0.08\)。按序号记真实首两味本征值为 \(\mu_\pm(y)\)，压缩本征值也按相同顺序比较。min–max 得 \(0\le\lambda_\pm^{\rm c}-\mu_\pm\le50su\)。由 \(|ky|\le\sqrt c(s+u)\) 有 \(\lambda_\pm^{\rm c}\ge(1-\sqrt c)(s+u)\)，因此真实两层都至少为 \(0.39(s+u)\)。两个真实曝光量之和与压缩曝光量之和的误差小于 \(260u\)，因为
\[
|\Phi'(\lambda)|=\frac{e^{-a\lambda}-e^{-b\lambda}}{\lambda}\le\frac1\lambda .
\]
这给出随 \(u\) 消失的误差，无需求真实层关于角色的解析分支。

保留有限积分的另一端，设 \(F(\lambda)=\Phi(\lambda)+\log\lambda\)。在本段的本征值和 Taylor 插值区间上 \(\lambda>3\times10^{-8}\)，因而
\[
F'(\lambda)=\int_0^a e^{-\tau\lambda}\,d\tau+\frac{e^{-b\lambda}}{\lambda},
\qquad |F'|<893,\qquad |F''|<401000.
\]
在 \(s+u\) 两侧对 \(F(s+u\pm ky)\) 作 Taylor 界，一次项相消，余项的和至多 \(401000 k^2 u\)。把 \(2F(s+u)\) 移回 \(2F(s)\) 再用 \(2\cdot893 u\)。由 (3)–(4)，两项合计小于 \(1800u\)。令 \(L(y)\) 为真实首两味层的曝光量之和，则在 \(y\ne0\) 时
\[
\left| L(y)-L(0)+\log\frac{\mathcal D(u)}{\mathcal D(0)}\right|<2100u .
\tag{6}
\]
式 (6) 中有限双端、谱劈裂和补空间误差共用平方阶。

## 5. 奇荷重谱与偶荷全谱的二次界

令 \(V_{\rm o}=W_{\rm o}-L\)，\(V_{\rm e}=W_{\rm e}\)。对 \(\alpha\in\{\mathrm{o},\mathrm{e}\}\)，下式在 \(0<|y|\le6\sqrt2/4000\) 成立：
\[
|V_\alpha(y)-V_\alpha(0)|<10^{-18} y^2 .
\tag{7}
\]
证明可在两个中心各取由中心算子的完整本征空间组成的递增 Galerkin 截断。每个截断保留 \(J\)，奇中心截断包含首两味层。把 (1) 压缩到截断空间并延拓为复多项式矩阵 \(H_N(\zeta)=H_N(0)+2\zeta D_N+\zeta^2 I\)。在 \(|\zeta|\le r=0.01\) 上，由 (1) 及 \(2|\operatorname{Re}\zeta|\sqrt E\le E/2+2(\operatorname{Re}\zeta)^2\)，有
\[
\operatorname{Re}H_N(\zeta)\ge \tfrac12 H_N(0)-r^2 I .
\tag{8}
\]
这里的 \(\operatorname{Re}\) 取 Hermitian 部分。偶中心的全部本征值实部大于 \(0.12/2-r^2>0.059\)。

在奇中心用 \(|w|=0.1\) 的 Riesz 圆周。算子 \(D_N(H_N(0)-w)^{-1}\) 的范数至多 \(\max_\lambda \sqrt\lambda/|\lambda-w|\)，其中中心谱包含 \(s\) 和 \(\lambda>0.17\)。低谱上的上界用 \(\sqrt{1.44\times10^{-6}}/(0.1-1.44\times10^{-6})\)，高谱上用 \(\sqrt{0.17}/(0.17-0.1)\)，后者利用 \(\sqrt\lambda/(\lambda-0.1)\) 递减。再加上 \(|\zeta|^2\|(H_N(0)-w)^{-1}\|\)，总的 Neumann 扰动范数小于 1。故复圆盘内始终恰有两个带代数重数的本征值在 Riesz 圆内。任一本征值 \(\lambda\) 若 \(\operatorname{Re}\lambda\le0.08\)，对单位右本征矢有 \(E=\langle v,H_N(0)v\rangle\le2(0.08+r^2)\)，并有
\[
-r^2\le\operatorname{Re}\lambda,\qquad
|\operatorname{Im}\lambda|\le 2r\sqrt{2(0.08+r^2)}+r^2 .
\]
两个实界的平方和判据给 \(|\lambda|<0.1\)。所以奇中心的重谱复实部大于 \(0.08\)。在实轴上，min–max 的上界保证圆内两层是首两层。

两个复热迹积分都全纯，奇中心的积分取 Riesz 补投影，偶中心的积分取全空间。三角 Schur 分解给正交基，使每个本征值的实部成为 \(B_N=\operatorname{Re}H_N(\zeta)\) 在对应单位基矢上的期望。对指数用标量 Jensen 不等式并求和，
\[
\sum_\lambda e^{-5\operatorname{Re}\lambda}
\le \operatorname{Tr} e^{-5 B_N}
\le e^{5r^2}\operatorname{Tr} e^{-(5/2)H_N(0)}
\le 2e^{5r^2}\Theta(5/2)<10.
\]
第二个比较由 (8) 和 min–max 给出。以上求和按代数重数，包含有 Jordan 块的情形。对所取谱组，记 \(g=0.059\)，在 \(\tau\ge a>891\) 上，其复热迹绝对值至多 \(10e^{-(\tau-5)g}\)。因此复曝光量在 \(|\zeta|\le r\) 的一致上界为
\[
M=\frac{10 e^{-(891-5)g}}{891g}.
\]
实轴上 \(J\) 将 \(y\) 送到 \(-y\)，对奇中心也保持谱组的序号，所以积分的全纯延拓为偶函数。由 Cauchy 系数估计，变化量至多 \(My^2/(r^2-y^2)<10^{-18}y^2\)。最后在实轴上增大截断，中心谱截断在 \(H(y)\) 的二次型域内稠密，因为协变导数只加有界乘子。Rayleigh–Ritz 使每一序号的截断本征值递减到真实本征值，\(\Phi\) 单调下降，因此可用正项单调收敛收取曝光量，包括从第三味序号起的尾部。这样把与截断尺寸无关的 Cauchy 界传给真实算子。[热支配与原格和余项][mass]

## 6. 严格符号及实际零点的剩余条件

对 \(\Delta\le0.02\) 且 \(y\ne0\)，将 (5) 在 \([y^2,9y^2]\) 积分。式 (6) 的两端误差为 \(2100(9+1)y^2\)。式 (7) 给奇重谱与偶全谱的误差和至多 \(10^{-18}(9+1+36+4)y^2\)。所以
\[
S(y)<\bigl[-8(200000)+10(2100)+50\cdot10^{-18}\bigr]y^2
<-1500000\,y^2=-3000000\,t^2 .
\]
代入 (2) 得 \(P\cdot A>0\) 及 \(\Delta>230000\,t^2\)。在窄带中，若 \(\Delta>0.02\)，由于 \(230000/4000^2<0.02\)，同一下界成立。带外使用已固定的角带排除。由此精确交点必在 \(d=1/2\)。在半周还须满足曝光差 \(W_{\rm o}(0)-W_{\rm e}(0)=W_*\)。符合该式时两投影均为零，三支重合且为正，因圆心偶塔的曝光量小于 \(10^{-46}\)，对固定半周基线 \(38.5285\ldots\) 只产生共同的微小减量。已知相邻步族的连续半周交点提供模型内存在性。[半周曝光差与轻质量][mass] · [相邻步族的存在性][fixed]

若把 \(d\) 限定为实际正黎曼零点的原差钟，必要条件是某个零点纵坐标恰等于
\[
\frac{(2m+1)\pi}{\vartheta_{804}-\vartheta_{724}},\qquad
m\in\mathbb Z_{\ge0},\qquad \vartheta_D=\arccos(1-D/1734).
\]
这个等差数列是否与实际零点纵坐标相交，以及命中时首钟对应背景是否满足曝光差，都留待判定。等分布只给精确半周候选编号自然密度零，RH 只限制实部，两者各自都允许稀疏命中。本证明量化整条实差钟圆与全部适用背景。既有的两编号或有限前缀证书仍按各自范围解读。原章四问在同一主联络无事后拟合的标准下仍为 \(0/4\)。[原双钟的等分布][haar] · [前缀证书][angular] · [《量子计算的几何直觉》§33.9][book] · [《Omega 统一》§15.3][omega]

## 7. 实际复算

在本目录运行下列命令。程序以 SHA-256 固定本地来源，复用场表、原角带证书的解析常数部分、Gram 角色和格和余项。它用单线程 256 位 Arb 核对首能量管、复谱分隔、Cauchy 常数、有限双端以及最终二次余量。第 3–5 节给出的算子论证负责从常数到任意背景的推导。[复算程序][replay]

~~~sh
python3 -B ch39-fixed-energy-half-turn-rigidity-all-smooth-phases.py
~~~

实测 Python 3.12.13 与 python-flint 0.9.0。退出码 0，标准错误为空，标准输出 896 字节，SHA-256 为 `b4386266fff44d96f75fb578247455ce0a50082a1bcc94ffb01b1a69e1b54d7c`。末三行如下。

~~~text
each heavy or even exposure variation < 1e-18 y^2 for 0 < |y| <= 6 sqrt(2)/4000
d log(det)/d(y^2) > 200000, light exposure error < 2100 y^2
balance < -3000000 t^2 at near crossings, spread > 230000 t^2 in the punctured tube
~~~

[angular]: https://github.com/the-omega-institute/trureturing-experiments/blob/f4e490e08abe62285cc28a2a021232b84d60dbff/experiments/ch39-omega-research/replay/ch39-fixed-energy-two-doublet-projections.md
[mass]: ch39-fixed-scale-crossing-predicts-four-light-dirac-masses.md
[fixed]: https://github.com/the-omega-institute/trureturing-experiments/blob/4a0fd49b801d95db84805d4a145287d4cba1ca04/experiments/ch39-omega-research/replay/ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md
[gram]: https://github.com/the-omega-institute/trureturing-experiments/blob/e93a258ff17c1aafaf03cad655971f3cfa9cd962/experiments/ch39-omega-research/replay/ch39-equivariant-low-spectrum-spin-gauge-obstruction.md
[haar]: ch39-actual-zero-native-gauge-threshold-resonance-density.md#haar-面积就是实际编号密度
[book]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#153-四座精炼的开放问题路标
[replay]: ch39-fixed-energy-half-turn-rigidity-all-smooth-phases.py
