# 两档固定体质量的零角一圈绕行势没有有限半径极小

沿用 655776a7 的两档普通周期复标量、dd3e074 的原五座 Dirac 塔与自旋 \(0011\)。取五步环面的参考形状 \(G_0=I_4-\mathbf 1\mathbf 1^{\mathsf T}/5\)，用 \(R=1/M_{\rm KK}\) 表示缩放标尺并记 \(M=M_{\rm KK}\)。在周期一坐标上，使用除以 \(4\pi^2\) 的归一化 Laplace 算子配 \(R^2G_0\)，等价于在物理度量 \((2\pi R)^2G_0\) 上使用未归一化的算子。固定外部四维度量、零 Wilson 角 \(b=0\)、未破缺且标量 VEV 为零，并保持味联络 \(A\) 的坐标分量、全部内部无量纲数据和物理体质量固定。对每个允许的光滑、自对偶、保联络 \(C_5\) 等变的荷三 \(SU(2)\) 味联络，在 \(0<R<\infty\) 上只保留一圈非零绕行。径向势严格递增，或仅有一个驻点且为严格极大。原匹配标尺 \(M=2\times10^{16}\,\mathrm{GeV}\) 处势严格递增。以下是这一有效模型切片的书面证明和有向区间复算。[公开两档谱][spectrum] · [原费米子相对势][fermion] · [#5520][book]

## 分量数和行列式归一化

每份 \(Q,U,D,L,E\) 的色弱复维数依次是 \(6,3,3,2,1\)。零体质量的 \(2Q+U\) 给 \(2\cdot6+3=15\) 个复分量。\(m=10^9\,\mathrm{GeV}\) 档的九份完整家族和 \(Q+6L\) 给 \(9\cdot15+6+6\cdot2=153\) 个复分量。每个复分量在外部高斯积分中给 \(-1/(16\pi^2)\) 的固有时系数。每个四维 Dirac 层给 \(+1/(8\pi^2)\)。原五塔的负手征热核有两份秩二味 Laplace 迹，正谱与另一手征配对后每个负手征正本征态只产生一个 Dirac 层。三个手征零模由整座塔的指数给出。非零绕行直接用负手征热迹，平直四维无质量 Weyl 模在维数减除下没有质量尺度。[场表与系数][periodic] · [手征计数与绕行支配][fermion]

定义 \(Q[n]=|n|^2+(\sum_i n_i)^2\)、\(q_*(w)=|w|^2-(\sum_i w_i)^2/5\) 和 \(s=(mR)^2\)。零角色、每个复标量分量的非零绕行贡献是 \(-M^4 C(s)\)，其中
\[
 C(s)=\frac1{16\sqrt5}\int_0^\infty e^{-s\tau}\,
 \tau^{-5}\sum_{w\in\mathbb Z^4\setminus\{0\}}
 e^{-\pi^2q_*(w)/\tau}\,d\tau .
\]
这里 \(\tau=M^2t\) 是无量纲固有时。系数来自 \(k_w(\tau)=\pi^2 e^{-\pi^2q_*/\tau}/(\sqrt5\,\tau^2)\)、外部四维动量高斯积分和复标量符号。在零 Wilson 角所有新增标量角色均为零。原无质量 Dirac 的归一化贡献记作 \(F_A\)。联络与标记固定时，重标度提取唯一的总体因子 \(M^4\)。由覆盖热核逐绕行界 \(|a_w|\le4k_w\) 和半角色模长一，逐塔绝对值界为 \(2\cdot4\) 个标量单位乘各塔的色弱维数，故
\[
 |F_A|\le 120 C(0),\qquad
 V/M^4=F_A-15C(0)-153C(s).
\]
角无关的零绕行从所定义的 \(V\) 中剔除。相对势的符号与支配估计可用于取得 \(F_A\) 的绝对值上界。相对势本身只确定角差。[原五塔热核][fermion]

## 全半径分类

对非零 \(w\)，令 \(j\) 为五元组 \((w_1,w_2,w_3,w_4,0)\) 的最大值与最小值之差。\(q_*(w)\) 是这五个整数到其平均数的平方距离和。仅取两个端点便得 \(q_*\ge j^2/2\)。整体平移至最小值为零后，直径 \(j\) 的五元组数为 \((j+1)^5-2j^5+(j-1)^5=20j^3+10j\)。固定最后坐标为零选取同一平移类的唯一代表。于是 \(Z_{q_*}(p)=\sum_{w\ne0}q_*(w)^{-p}\) 对 \(p>2\) 收敛。把 \(\int_0^\infty\tau^{-5}e^{-\pi^2q_*/\tau}\,d\tau\) 逐项计算，由 Tonelli 得到有限的 \(C(0)\)。加一因子 \(\tau\) 同样可积。写 \(B(s)=-C'(s)\)，则
\[
 C(0)=\frac{3 Z_{q_*}(4)}{8\sqrt5\,\pi^8},\qquad
 B(0)=\frac{Z_{q_*}(3)}{8\sqrt5\,\pi^6}.
\]
\(B(0)\) 指右导数的负值。任意紧的正 \(s\) 区间上，所需的 \(\tau^k e^{-s\tau}\) 有统一上界，可以用 \(s=0\) 的可积核支配各次导数。正核给出 \(B>0\) 和 \(B'<0\)（\(s>0\)）。由支配收敛，\(C(s)\) 在 \(s\downarrow0\) 时趋于 \(C(0)\)，在 \(s\to\infty\) 时趋于零。\(s B(s)\) 在两端都趋于零，因为 \(s\tau e^{-s\tau}\) 逐点趋零且至多 \(1/e\)。分类只用 \(s>0\) 的二次微分。在 \(s=0\)，Poisson 求和给出 \(\sum_{w
e0}e^{-\pi^2q_*(w)/	au}\sim\sqrt5\,	au^2/\pi^2\)（\(	au	o\infty\)），故 \(C\) 的二阶矩对数发散。

令 \(\Pi=-R\partial_R V\)、\(P=\Pi/M^4\)。链式求导给出
\[
 P(s)=4\bigl(F_A-15C(0)-153C(s)\bigr)-306sB(s),\qquad
 P'(s)=306(B(s)-sB'(s))>0 .
\]
两端是 \(4(F_A-168C(0))<0\) 和 \(4(F_A-15C(0))\)。若 \(F_A\le15C(0)\)，则每个有限半径的 \(P<0\)，故 \(V'(R)>0\)，包括等号情形。若 \(F_A>15C(0)\)，则 \(P\) 有且仅有一零点，从负跨到正。因为 \(V'=-R^{-5}P\)，势先增后减。在驻点 \(R_*\)，有 \(V''(R_*)=-R_*^{-5}(dP/dR)(R_*)<0\)。给定的热核界允许两类，具体 \(A\) 落在哪一类由其 \(F_A\) 决定。

同一证明覆盖任意有限份正质量零角周期玻色塔。若它们的非零绕行是 \(-n_jM^4 C_j(s_j)\)，其中 \(n_j>0\)、\(s_j=m_j^2R^2\)，每个 \(C_j\) 都由满足上面端点和可积条件的正热核作 Laplace 变换，则允许任意固定物理质量和质量比。把一切无质量绕行纳入常数 \(U_0\)，取 \(B_j=-C_j'\)，得到
\[
 \begin{aligned}
 P(R)&=4U_0-\sum_j n_j[4C_j(s_j)+2s_jB_j(s_j)],\\
 \frac{dP}{d\log R}&=4\sum_j n_j s_j[B_j(s_j)-s_jB_j'(s_j)]>0.
 \end{aligned}
\]
有正质量项时，端点 \(P_0=4(U_0-\sum_j n_j C_j(0))\)、\(P_\infty=4U_0\) 给出全部情形。若 \(P_\infty\le0\)，势严格递增。若 \(P_0\ge0\)，势严格递减。若 \(P_0<0<P_\infty\)，唯一驻点是严格极大。纯无质量时 \(V=U_0/R^4\)，符号给出单调方向，\(U_0=0\) 时势恒平，任意半径等能。先前九家族加八双态的 \(135+16\) 个正质量复分量也属于上述条件，已有固定标尺证书在短线角带内覆盖一圈与纯规范两圈重调的两组质量盒。这里的分类涵盖任意固定质量比在精确零角的全半径变化。[九家族与八双态的固定尺度力界][older-force]

有正质量费米子时，正号绕行项会给相反的导数贡献。一个直接反例是 \(V/M^4=-C(0)+aC(m^2R^2)\)，\(a>1\)。这可取一份无质量周期复标量及具有正权 \(a\) 的自由周期费米塔。此时 \(P\) 严格递减，两端为 \(4(a-1)C(0)>0\) 与 \(-4C(0)<0\)，故存在唯一严格径向极小。以相同正质量、相同周期角色、相同核成对出现时，先合并带符号重数即可应用净负权的情形。一般费米背景需要自身的绕行核和体质量。[Dirac 与标量的符号][fermion]

## 原标尺的区间证书

用对偶、动量两格分别做按平方型归并的整数计数，利用 Poisson 在 Mellin 积分的低端加速。设 \(T_*(t)=\sum_w e^{-tq_*(w)}\)、\(T(t)=\sum_n e^{-tQ[n]}\)，则 \(T_*(t)=\sqrt5(\pi/t)^2 T(\pi^2/t)\)。对 \(p=3,4\) 在 \(t=\pi\) 切分，令 \(E_k(x)=\int_1^\infty e^{-xu}u^{-k}du\)，得到
\[
 \Gamma(p)Z_{q_*}(p)=
 \sum_{w\ne0}\frac{\Gamma(p,\pi q_*(w))}{q_*(w)^p}
 +\pi^p\left[
 \sqrt5\left(\frac1{p-2}+\sum_{n\ne0}E_{p-1}(\pi Q[n])\right)-\frac1p
 \right].
\]
两边用 \(\|\cdot\|_\infty\le6\) 的整数盒。对盒外第 \(j\) 壳有 \(64j^3+16j\le80j^3\) 项，\(q_*\ge j^2/2\)、\(Q\ge j^2\)。当 \(x\ge\pi 7^2/2>p\) 时，\(\int_1^\infty e^{-xu}u^{p-1}du\le e^{-x}/(x-p+1)<e^{-x}\)，由 \(\log u\le u-1\) 得到。\(E_{p-1}(x)\le e^{-x}/x\)。因此两支尾均由 \(j^3e^{-\pi j^2/2}\) 的同一递减比几何和控制，Arb 复核总误差小于 \(10^{-25}\)。

在 \(m/M=5\times10^{-8}\) 处，用 \(0\le x-(1-e^{-x})\le x^{3/2}\) 和 \(0\le1-e^{-x}\le\sqrt{x}\) 约束积分。令
\[
 H=\frac{\Gamma(5/2)}{16\sqrt5\,\pi^5}\,2^{5/2}
      [20\zeta(2)+10\zeta(4)] .
\]
由直径壳界，\(H\) 上界化了 \(s=0\) 核的 \(3/2\) 阶矩。于是 \(0\le C(s)-[C(0)-s B(0)]\le s^{3/2}H\)，\(B(0)-\sqrt{s}H\le B(s)\le B(0)\)。固定标尺的外向区间如下。

| 量 | Arb 包围 |
| --- | --- |
| \(Z_{q_*}(3)\) | \((43.53313183338,\ 43.53313183340)\) |
| \(Z_{q_*}(4)\) | \((37.48421840245,\ 37.48421840247)\) |
| \(C(0)\) | \((0.00066251504281377532554,\ 0.00066251504281377532556)\) |
| \(C(s)\), \(s=2.5\times10^{-15}\) | \((0.00066251504281376899726,\ 0.00066251504281376899728)\) |
| \(B(s)\) | \((0.00253131054941,\ 0.00253131205093)\) |

由 \(F_A\le120C(0)\)，得 \(V/M^4<-0.0318007220\)、\(\Pi/M^4<-0.1272028882\)，故 \(V'(R)>0.1272028882 M^5\)。这些界对全部合格的固定 \(A\) 成立。655776a7 在同一标尺证明了零角的严格全环面角势极小及固定两档谱的规范容差 \(\Delta<0.001\)。在该尺度与零角，即使角方向稳定，减小 \(R\) 仍是同一个一圈非零绕行势的降能方向。[规范与角势证书][spectrum] · [Arb 脚本][replay]

## 第四问与算术输入

全半径定理评估的是连续伸缩切片。其他 Wilson 角会让标量绕行带余弦因子。零体质量的四维标量零模还需要标量动力学来判定实际 VEV。联络随半径变动的候选真空，以及 \(\mu\) 的规范匹配窗和高阶阈值，也各有自己的方程。固定同一 \(A\) 做纯半径变分已足以排除上述零角点作为该截断势的联合局部极小。

零绕行在 Wilson 差中抵消，但在半径变化时，局部作用项可以贡献径向力。在本乘积度量上，八维宇宙学项按 \(R^4\) 伸缩，内部二次 Yang–Mills 按 \(R^0\) 伸缩，非零的四次曲率积分按 \(R^{-4}\) 伸缩。完整零绕行的热系数还可能给出尺度对数，其系数须在实际联络和算子上计算。固定有限四次曲率系数只移动分类中的无质量常数。尺度对数和其他幂次可以改变径向分类，其有限局部系数须由同一作用量给出。若指定标准八维 Einstein 项，常半径切片上 \(g_E=(R/R_0)^4g_J\)，\(V_E=(R/R_0)^{-8}V_J\)。对单独的绕行势，这把幂律 \(R^{-4}\) 换为 \(R^{-12}\)，对应单塔的压力导数因子从 \(2B_j-2s_jB_j'\) 换成 \(10B_j-2s_jB_j'\)，仍为正。完整势中的局部项也须按同一变换纳入，物理质量和规范边界输入须使用约定框架的单位。在原乘积框架、原标尺和零角，总势驻定至少要求其余项满足 \(\partial_{\log M}V_{\rm rest}>0.1272028882,M^4\)。观测 \(\Lambda\) 需要完整重整化的真空能、四维引力归一化及其场方程。[局部尺度对数与 Weyl 变换的已有例子][anomaly] · [第四问][fourth]

Omega Math 引用的冻结 RH 声明固定了经典 \(\zeta\) 非平凡零点的临界线位置。两档谱的已有 RH 盒计数给出在原标尺上逼近零角且满足规范容差的实际零点子集。本页的正核证明对每个固定 \(A\) 有效，其结论使用连续半径与精确零角。在零点处同时变动算术角和联络时，需要新的变分输入。两项证据合起来仍缺从同一作用量导出场表、物理体质量、半径和局部真空项的机制。这里的径向分类是模型内书面证明，数值由 Arb 封闭。[Omega Math 的 RH 证据边界][omega] · [已钉冻结声明][rh] · [两档谱的 RH 相位盒][spectrum]

## 复算

在实验复算目录或 ZIP 解包目录内用 Python 3.12 与 python-flint 0.9.0。两种模式均核对输入摘要、分量数、Epstein 尾界以及原标尺区间。[Arb 脚本][replay]

~~~sh
python3 -B ch39-two-fixed-mass-radial-classification.py
python3 -B -O ch39-two-fixed-mass-radial-classification.py
~~~

[spectrum]: ch39-two-fixed-mass-periodic-scalars.md
[fermion]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[periodic]: ch39-periodic-scalars-zero-wilson-crossing.md
[older-force]: ch39-periodic-scalars-nonzero-winding-radial.md
[anomaly]: ch39-rank-five-radion-scale-anomaly.md
[book]: https://github.com/the-omega-institute/trureturing-books/pull/5520
[fourth]: https://github.com/the-omega-institute/trureturing-books/blob/268bda810e83a7ebea8c4aecd516c4a473396364/books/omega-unification/zh/ch11-04-gravity-balance-sheet.md#prob-ou-ch11-noncircular-gravity
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/268bda810e83a7ebea8c4aecd516c4a473396364/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[replay]: ch39-two-fixed-mass-radial-classification.py
