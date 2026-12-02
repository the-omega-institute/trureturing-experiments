# 固定尺度的半周近交点服从统一二次下界

在书库 #5520 的原五塔一圈模型中，固定 \(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)、自旋 \(0011\)、\(1\,\mathrm{TeV}\) 的中心耦合和由其精确定义的匹配能量 \(\mu_*\)。味联络 \(A\) 取原五步平坦度量上的任意光滑荷三 \(SU(2)\) 联络，要求物理自对偶，且五循环 \(C_5\) 提升保持联络、酉度量和行列式。令 \(\delta\) 为差钟 \(d-1/2\) 的最短实提升，\(\Delta=\max_i A_i-\min_i A_i\) 为逆耦合极差，\(F=5(A_1-A_2)+8(A_2-A_3)\)。若 \(|\delta|\le10^{-8}\) 周且 \(\Delta\le10^{-4}\)，则
\[
F\ge 1.1\times10^7\delta^2,\qquad
\Delta\ge1.375\times10^6\delta^2.
\]
第二条在整个角窗内成立，因为 \(\Delta>10^{-4}\) 时右端至多 \(1.375\times10^{-10}\)。证明逐联络固定 \(A\) 后作角导数，常数对所有合格联络统一，故允许在每个 \(d\) 任意选取合格 \(A\)。这是书面证明。已有全圆证书在较宽的半周邻域给出 \(\Delta>230000\delta^2\)，本节加强小角窗中的常数，并给出独立的热迹推导。[原书库合入 #5520][book-pr] · [原有限窗与存在性][fixed] · [既有全圆刚性][global]

## 1. 任意联络在半周的精确消去

记 \(G_0=I-\boldsymbol1\boldsymbol1^{\mathsf T}/5\)、\(e=(0,0,1,-1)\)、\(h=e/2\)。角协向量用 \(G_0^{-1}\) 范数，\(\|e\|_*^2=2\)。按 \(Q,U,D,L,E\) 排列的电荷为 \(q=(1,-4,2,-3,6)\)，角色为 \(\theta_r=h+q_r d e\bmod\mathbb Z^4\)。负手征平方除以 \(4\pi^2\) 是两份秩二味算子 \(L_\theta=\nabla_\theta^*\nabla_\theta/(4\pi^2)\)。荷三使曲率在某点有可逆的无迹反厄米分量，排除任何平行味截面。每个正谱态计作一个 Dirac 层，三个正手征零模由指标给出，计在标准模型基线。记含两份自旋的热迹为 \(K_\theta\)，一层和整塔的有限窗权分别为
\[
w(s)=\tfrac12\int_a^b e^{-\tau s}\frac{d\tau}{\tau},\qquad
W_\theta=\tfrac12\int_a^b K_\theta(\tau)\frac{d\tau}{\tau},\qquad
a=(M_{\rm KK}/\mu_*)^2,\quad b=4\times10^{26}.
\]
每塔按群迹权 \(B_r\) 向逆耦合贡献 \(-B_r W_{\theta_r}/(2\pi)\)。[五塔场表与自旋计数][table] · [固定能标和谱约定][mass]

令 \(P=(5,3,-8)\)，\(j=(23/6,-111/10,109/15)\)，\(A_i^0=4\pi/g_i(1\,\mathrm{TeV})^2\)。将有限小数 \(g_i=(0.467453,0.63811,1.0583)\) 作为精确输入。由于 \(P\cdot b^{\rm SM}=67\)、\(j\cdot b^{\rm SM}=0\)，定义
\[
\log(\mu_*/1\,\mathrm{TeV})=\frac{2\pi P\cdot A^0}{67},\qquad
W_*=-\frac{2\pi j\cdot A^0}{268/15}.
\]
这使 \(P\) 投影的标准模型项恒等于零。五个 \(P\cdot B_r\) 依次为 \((-4,0,-4,4,4)\)。半周时奇荷角色为 \(0\)，偶荷为 \(h\)，两组权分别和为零，故 \(F(A,1/2)=0\) 对每个合格 \(A\) 恒成立。半周谱可以远离交点。平行四元数反酉把 \(\theta\) 送到 \(-\theta\)，而 \(0,h\) 都是二阶以下的角色，所以每座塔沿 \(\delta\) 是偶函数。截断和剩余固有时积分分别有这两项性质。

场表的 \(A_2-A_3\) 权重依次为 \((2/3,-2/3,-2/3,2/3,0)\)。由 \((0,1,-1)=23P/402-5j/67\) 得到任意角的另一差值
\[
D_{23}=\frac{2}{3\pi}(W_*-S),\qquad S=\tfrac12(W_Q+W_L-W_U-W_D).
\]
把三支逆耦合同时减去其中的最小值，即得 \(|F|\le8\Delta\)。[两个精确投影][mass]

## 2. 近交点的谱带筛选

半群支配给统一界 \(K_\theta(\tau)\le4\Theta_0(\tau)\)，其中 \(\Theta_0(\tau)=\sum_{n\in\mathbb Z^4}\exp(-\tau (|n|^2+(\sum_i n_i)^2))\)。复算给 \(K_\theta(5)<4.1\)。在角色 \(0\)，四元数偶重与两份自旋给 \(s_1=\cdots=s_4=s\)。用 \(\tau=4\) 时的前八层热迹下界给 \(s_5>0.17\)。在角色 \(h\)，把一个秩二最低态旋转两步后，两态的内积与外积各落在标量平方隙为 1 的扭转线。逐点 Gram 恒等式和共同点态范数上界 \(B_0\) 给两积联合范数平方至少 \(B_0^2(2-B_0^2)\)，归一化联合导数能量至多 \(4B_0^2 s_1(h)\)。Kato 支配给 \(B_0^2\le e^{3s_1(h)}\Theta_0(3)\)，故 \(2\le e^{3s_1(h)}\Theta_0(3)+4s_1(h)\)。复算在 \(0.12\) 给右侧严格小于 2，因此 \(s_1(h)>0.12\)。这两条初始谱隙不依赖交点方程。[Gram 估计][gram] · [统一谱隙][mass]

在一个共用定义域上，改变角色给归一化协变导数加常系数乘子，奇异值 min–max 使每个 \(\sqrt{s_k}\) 的位移至多 \(|q_r|\sqrt2|\delta|\)。在本角窗内，奇塔轻层的位移小于 \(4.25\times10^{-8}\)，奇塔第五层起及各偶塔的全谱平方隙大于 \(0.119\)。凡子塔平方隙大于 \(g\)，其曝光量小于 \(4.1e^{-(a-5)g}/(2ag)\)。对这四座参与 \(S\) 的塔分别使用该界，得 \(S\) 与两奇塔各四层曝光量的半和相差小于 \(10^{-40}\)。

若 \(s\le5.01\times10^{-7}\)，八个偏移后的轻层平方值均小于 \(5.01061\times10^{-7}\)。若 \(s\ge5.02\times10^{-7}\)，它们均大于 \(5.01939\times10^{-7}\)。\(4w(s)\) 严格下降，\(4w(s)=W_*\) 的根在 \((5.01785,5.01786)\times10^{-7}\)，且在该比较带 \(|(4w)'|>3.98\times10^6\)。两侧均给 \(|S-W_*|>6\times10^{-4}-10^{-40}\)，大于 \(\Delta\le10^{-4}\) 所容许的 \((3\pi/2)10^{-4}\)。所以
\[
5.01\times10^{-7}<s<5.02\times10^{-7}.
\]
把这条上界代入 \(\tau=7\) 的 \(e^{-7s}+e^{-7s_5}\le\Theta_0(7)\)，得 \(s_5>1.54\)。这也证明周期中心的秩二味最低空间恰好为复二维。[源谱证书及其统一前提][mass]

## 3. 压缩电流与中心曲率

令 \(v\) 为单位协向量，\(v^\sharp=G_0^{-1}v\) 为对应切向量。以 \(y\) 表示沿 \(v\) 的附加角色，则 \(L_{\theta+yv}=L_\theta+yT_v+y^2I\)，其中 \(T_v=-i\nabla_{\theta,v^\sharp}/\pi\)，采用 \(\nabla_{\theta+yv}=\nabla_\theta+2\pi i yv\) 的约定。若 \(\psi\) 是平方本征值 \(s\) 的单位味截面，任一对偶正交标架 \((v_\alpha)_{\alpha=1}^4\) 都给
\[
\sum_\alpha\|T_{v_\alpha}\psi\|^2=4s .
\]
特别地，对一个单位方向有 \(\|T_v\psi\|^2\le4s\)。

在周期中心，令 \(\Pi\) 投影到复二维的最低味空间。四元数反酉 \(J^2=-1\) 保持这个空间并反转电流，故 Hermitian 矩阵 \(\Pi T_v\Pi\) 无迹。保行列式提升与 \(J\) 对易。记 \(\zeta=e^{2\pi i/5}\)，该空间的权为 \(\zeta^{j_0},\zeta^{-j_0}\)（\(j_0\) 可为零）。共轭作用下，二维无迹 Hermitian 空间的对角部分是平凡实线，非对角部分由权 \(\pm2j_0\) 给出一个实平面。当 \(j_0=0\)，三维目标全为平凡表示。电流映射是实线性的 \(C_5\) 等变映射。源由无平凡分量的两个实 Fourier 平面组成，故至多一个平面有非零电流。每个平面上的不变实对称二次型是标量，故在有电流的平面上 \(\|\Pi T_v\Pi\|_{\rm op}^2\) 与 \(\|v\|_*^2\) 成正比。由于无迹 Hermitian 二阶矩阵的平方等于其范数平方乘恒等，在该平面取两个正交单位向量并用上式，即得
\[
\|\Pi T_v\Pi\|_{\rm op}^2\le 2s\,\|\operatorname{proj}(v)\|_*^2 .
\]
在空间 \(\sum_{k=1}^5 v(v_k)=0\) 的五步值坐标中，对偶范数是欧氏范数，循环作用是坐标轮换。原短线单位方向 \(e/\sqrt2\) 的步值为 \((0,0,1,-1,0)/\sqrt2\)。两平面投影平方分别为 \(2(1-\cos(2\pi k/5))/5\)，\(k=1,2\)，即 \((5\pm\sqrt5)/10<0.724\)。在热迹中，最低块的 \(\operatorname{Tr}|T_v|^2\) 压缩贡献是 \(4\|\Pi T_v\Pi\|_{\rm op}^2\)，其中矩阵迹给 2，两份自旋再给 2。[五步度量与循环作用][metric] · [较宽角窗的另一种压缩证明][global]

Duhamel 公式对沿单位 \(v\) 的二阶导数给
\[
K''=-2\tau K+\tau^2\int_0^1
\operatorname{Tr}(T_v e^{-(1-r)\tau L} T_v e^{-r\tau L})\,dr .
\]
这里 \(L,T_v\) 作用在两份味算子的直和上。可先用取评估点完整本征空间的 Galerkin 截断推导。对复 \(y\) 的任一固定小圆盘，二次型有 \(\operatorname{Re}L(y)\ge L(0)/2-CI\)，因为一阶项由能量平方根控制。Schur 三角化与指数的 Jensen 不等式将截断复热迹界为 \(e^{\tau C}\operatorname{Tr}e^{-\tau L(0)/2}\)。实轴上由变分原理和二次型稠密性逐层收敛，正项热迹收敛由同一热界控制。全纯函数的局部有界收敛定理给导数收敛，谱展开中的正项可取极限。在所用的有限闭固有时区间，界对 \(\tau\) 一致，因此也可对积分求导。

令 \(I_j=\int_a^b\tau^j e^{-\tau s}\,d\tau\)。周期中心在原单位短线的曝光曲率中，四轻层的 \(-2\tau K\) 项是 \(-4I_0\)，压缩电流项至多 \(4(0.724)sI_1\)。轻重交叉包含两个顺序，其指数积分为 \((e^{-\tau s}-e^{-\tau\lambda})/(\tau(\lambda-s))\)；乘 \(\tau^2/(2\tau)\) 之后，两个顺序合给上界 \(16sI_0/(1.54-s)\)。

对平方谱不低于 \(g\) 的子块，只取其中本征项和块内电流项。指数凸性给 \(e^{-\tau((1-r)\lambda_i+r\lambda_j)}\le(1-r)e^{-\tau\lambda_i}+r e^{-\tau\lambda_j}\)。结合 \(\|T_v\psi_i\|^2\le4\lambda_i\)，从 \(U\) 到 \(b\) 的曝光二阶项绝对值至多
\[
4.1 e^{-(U-5)g}\bigl[g^{-1}+2(U+g^{-1})\bigr],
\qquad U-5\ge g^{-1}.
\]
这里用 \(K(5)<4.1\) 计基准迹，并用 \(\lambda e^{-(\tau-5)\lambda}\) 在 \(\lambda\ge g\) 上递减，再把正项延伸到无穷。取 \(U=a\)、\(g=0.12\)，周期重块及半角色全块各小于 \(10^{-42}\)。

记 \(W_0''\)、\(W_h''\) 是上述单位 \(v=e/\sqrt2\) 的曝光曲率。塔 \(r\) 的附加参数为 \(y=q_r\sqrt2\delta\)。奇组的 \(\sum_r (P\cdot B_r)q_r^2=32\)，偶组为 128。再乘 \(2/(2\pi)\) 与匹配的负号，得到
\[
F''(A,1/2)=-\frac{32}{\pi}(W_0''+4W_h'').
\]
有限窗的显式指数积分给 \(I_0>1.99\times10^6\)，且 \(sI_1/I_0\le1+as<1.000448\)，因为上端截断只降低从 \(a\) 开始的指数均值。将上述误差界和有理数端点直接代入，得 \(F''(A,1/2)>2.2355\times10^7\)。

## 4. 有限偏角

取 \(T=10^8\)。源相对势证明在覆盖空间使用绕行展开 \(K_\theta=\sum_w a_w e^{2\pi i w\cdot\theta}\)，其系数满足 \(|a_w|\le4k_w(\tau)\)，其中 \(k_w(\tau)=\pi^2 e^{-\pi^2q_*(w)/\tau}/(\sqrt5\,\tau^2)\)，\(q_*(w)=w^{\mathsf T}G_0 w\)。Cauchy–Schwarz 给 \((w\cdot e)^2\le2q_*(w)\)。置 \(x=\pi^2q_*(w)/\tau\)，用 \(x^2e^{-x/2}\le8\) 且注意 \(k_w(\tau)\) 与 \(k_w(2\tau)\) 的前因子相差 4。于是
\[
|\partial_e^4 K_\theta|\le 8192\tau^2\Theta_0(2\tau)<8400\tau^2
\quad (\tau\ge a).
\]
沿原周数逐塔求导有四次权重 \(\sum_r|P\cdot B_r|q_r^4=5576\)。积分 \(d\tau/(2\tau)\) 并乘匹配因子 \(1/(2\pi)\)，给截断投影的四次导数界 \(|F_{\le T}^{(4)}|<2\times10^{22}\)。[绕行系数与热迹归一化][winding]

谱筛选及平方根位移让整个角窗内五塔的每层平方谱都大于 \(4.9\times10^{-7}\)。用上一节全块界于 \(U=T\)、\(g=4.9\times10^{-7}\)，再乘单位 \(v\) 到 \(d\) 的权与匹配系数 \(200/\pi\)，得 \(|F_{>T}''|<10^{-10}\)。两段均在中心为零且为偶函数。对截断段作四次余项 Taylor 界，对剩余段用二次界，并在恢复中心全曲率时再计一次剩余段误差。因此
\[
F(A,1/2+\delta)\ \ge\
\tfrac12 F''(A,1/2)\delta^2
-\tfrac{1}{24}\sup |F_{\le T}^{(4)}|\,\delta^4
-10^{-10}\delta^2 .
\]
复算用四次常数的未舍入有理上界得到 \(F/\delta^2>1.109\times10^7\)（\(0<|\delta|\le10^{-8}\)、\(\Delta\le10^{-4}\)）。结合 \(|F|\le8\Delta\) 即得本文下界。此处曲率属于有限窗的规范差投影。同一光滑背景全固有时的费米子相对势及其四维 Hessian 使用另一组权和积分。[四维相对势 Hessian][hessian]

## 5. 当且仅当及算术输入

在指定角窗内，固定尺度精确交点当且仅当
\[
d=1/2\pmod1,\qquad W_0-W_h=W_*.
\]
必要性由二次下界及 \(D_{23}=0\) 给出。充分性由 \(F=D_{23}=0\) 给出，所得共同逆耦合在 \((38,39)\)。已有相邻步族在连续角上给出至少一个此类光滑见证。允许选匹配能量或共同固有时窗时，精确消去所用的基线不同。9ccb78954 在离整周至多 \(1/1000\) 的低角带处理了那类自由尺度，给极差 \(>3.63\)。[连续见证][fixed] · [低角的全尺度排除][low]

对正黎曼零点纵坐标 \(\gamma_n\)，令 \(\vartheta_D=\arccos(1-D/1734)\)。原差钟为 \(\gamma_n(\vartheta_{724}-\vartheta_{804})/(2\pi)\bmod1\)。精确半周要求某个 \(\gamma_n\) 等于 \((2m+1)\pi/(\vartheta_{804}-\vartheta_{724})\)，\(m\ge0\)，且首钟选出的味谱必须给上面同一个曝光差。两项都需要独立凭证。对落在本角窗的候选编号，任何认证的 \(|\delta_n|\ge\ell>0\) 都给 \(\Delta_n\ge1.375\times10^6\ell^2\)，并排除该编号的固定尺度精确交点。反过来，极差至多 \(\varepsilon\) 要求 \(|\delta_n|\le\sqrt{\varepsilon/(1.375\times10^6)}\)。这些筛选与 RH 无关。RH 下已有趋近交点的定量计数，确切命中仍要求上述零点等式和味谱等式。原模型从同一主联络选择真空、给出额外物理匹配，以及原章四问仍开放。[RH 下的近交点计数][rh] · [有限高度排除][ordinal] · [《Omega 统一》四问][omega]

## 6. 复算

在公开复算包解压目录运行下列两种模式。程序以 SHA-256 绑定九份来源，以单线程 256 位 Arb 检验有限窗、热迹和指数界。曲率中心与角余项的最后比较使用有理数。算子推导见上文。

~~~sh
python3 -B ch39-fixed-scale-half-turn-local-quadratic-rigidity.py
python3 -B -O ch39-fixed-scale-half-turn-local-quadratic-rigidity.py
~~~

[replay]: ch39-fixed-scale-half-turn-local-quadratic-rigidity.py
[book-pr]: https://github.com/the-omega-institute/trureturing-books/pull/5520
[fixed]: https://github.com/the-omega-institute/trureturing-experiments/blob/4a0fd49b801d95db84805d4a145287d4cba1ca04/experiments/ch39-omega-research/replay/ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md
[table]: ch39-uniform-collision-gauge-window-on-interior.md
[mass]: https://github.com/the-omega-institute/trureturing-experiments/blob/7a09d7d46f49a319378f27a5b498c11fb7bd0f89/experiments/ch39-omega-research/replay/ch39-fixed-scale-crossing-predicts-four-light-dirac-masses.md
[gram]: https://github.com/the-omega-institute/trureturing-experiments/blob/e93a258ff17c1aafaf03cad655971f3cfa9cd962/experiments/ch39-omega-research/replay/ch39-equivariant-low-spectrum-spin-gauge-obstruction.md
[metric]: ch39-cyclic-five-step-orbit-serre-index.md
[winding]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[hessian]: https://github.com/the-omega-institute/trureturing-experiments/blob/c2846db9e/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-hessian-on-flat-holonomy-torus.md
[global]: https://github.com/the-omega-institute/trureturing-experiments/blob/ab213f6a2ff2aae3d13d4604dbabff40f1ca3252/experiments/ch39-omega-research/replay/ch39-fixed-energy-half-turn-rigidity-all-smooth-phases.md
[low]: https://github.com/the-omega-institute/trureturing-experiments/blob/9ccb78954024199c7b4e956121781e8f6d2e4617/experiments/ch39-omega-research/replay/ch39-small-wilson-angle-excludes-all-common-matching-windows.md
[rh]: ch39-rh-shrinking-tolerance-fixed-scale-actual-crossings.md
[ordinal]: ch39-sparse-half-turn-height-lattice-finite-zero-exclusion.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#153-四座精炼的开放问题路标
