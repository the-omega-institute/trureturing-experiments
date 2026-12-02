# 正的六次规范曲率项何时稳定紧化半径

在原五步四环面的未翘曲 \(4+4\) 维截断上，固定形状、同一个味联络、短线 Wilson 角和所有八维体质量。沿唯一的呼吸模变化半径。取正的固定八维 Einstein–Hilbert 系数，并沿用原五个无额外体质量费米塔及普通周期味单态标量的高斯一圈非零绕行势。从已合并的半周规范交点到实际真空，仍要比较允许变分的能量。这里给出全短线圆的径向排除，以及在指定半径和指定真空能时的局部修补阈值。推导的物理结论以这套截断为条件，格和输入来自公开有理证书。[合并 #5520][book] · [原费米子相对势][fermion] · [全圆证书][prefix]

## 1. 一条恒等式与全圆严格符号

设 \(M\propto R^{-1}\)，\(D=\partial_{\log M}\)，\(M_0>0\) 是参考尺度，且 \(x=M/M_0\)。四维 Einstein 度量是 \(g_E=f g_J\)，其中 \(f=\operatorname{Vol}_4(R)/\operatorname{Vol}_4(R_0)=x^{-4}\)。势乘 \(f^{-2}=x^8\)。一个局部真空密度积分给 \(M^4\)，通常的正内部 Yang–Mills 项给 \(M^8\)，固定系数的局部四次规范曲率项给 \(M^{12}\)。写
\[
 V=aM^4+cM^{12}+W,\qquad
 W=\sum_{4<p<12}C_pM^p+U,\qquad
 U=\kappa M^{12}\Big[C_F(A,d)-\sum_iN_i J(s_i,q_i d)\Big],
 \qquad s_i=\frac{m_i^2}{M^2}.
\]
有限和中 \(C_p\ge0\)，\(C_8\) 可含 Yang–Mills 的 \(b\ge0\)。\(a,c\) 可取实数，参考归一化下 \(\kappa=M_0^{-8}>0\)。\(C_F\) 与无质量标量项在固定切片恒定，\(N_i>0\) 是复分量权。令 \(\mathcal L=(D-4)(D-12)\)，则 \(\mathcal L(aM^4+cM^{12})=0\)，驻点满足
\[
 D^2V+48V=\mathcal L V,\qquad
 \mathcal L(C_p M^p)=-(p-4)(12-p)C_pM^p .
\]
对固定正质量标量，设 \(q_*(w)=w^{\mathsf T}(I-\mathbf1\mathbf1^{\mathsf T}/5)w\)，\(L=\pi^2q_*(w)\)，\(\ell=w_3-w_4\)，\(I_j(s,L)=\int_0^\infty\tau^{j-5}e^{-s\tau-L/\tau}\,d\tau\)。\(\mathcal L\) 在 \(M^{12}\) 因子之内作用成 \(D^2+8D=4s^2\partial_s^2-12s\partial_s\)。由于 \(\partial_s J\) 的核是 \(-I_1\)，该标量给 \(-\kappa M^{12}N_i/(16\sqrt5)\) 乘以下格和。
\[
 \sum_{w\ne0}\cos(2\pi\ell q_i d)\big[12sI_1(s,L)+4s^2 I_2(s,L)\big],
 \qquad
 12sI_1+4s^2 I_2=sL^{-3}\Psi(sL).
\]
这里 \(f_j(z)=\int_0^\infty v^{j-5}e^{-zv-1/v}dv\)，
\[
 \Psi(z)=12f_1(z)+4zf_2(z)>0,\qquad
 \Psi'(z)=-8f_2(z)-4zf_3(z)<0\quad(z>0),\qquad \Psi(0)=24.
\]
逐项求导在 \(s>0\) 可由局部一致收敛支持。正权 \(\Psi(z)\to0\) 由 \((12+4zv)e^{-zv}\le12\) 和支配收敛得到。原证书给每个完整非空长度壳前缀
\(\sum q_*^{-3}\cos(2\pi\ell q_i d)>1/2\)。对壳升序作 Abel 求和，正权差之和等于第一壳权。于是
\[
 \sum_{w\ne0}q_*(w)^{-3}\cos(2\pi\ell q_i d)\Psi(s\pi^2q_*(w))
 > \tfrac12\Psi(4\pi^2s/5)>0 .
\]
无质量标量连同 \(C_F\) 由 \(D-12\) 直接消去。故 \(P(M):=-\mathcal L W=P_{\rm loc}(M)+P_{\rm sc}(M)\ge0\)，其中 \(P_{\rm loc}=\sum_{4<p<12}(p-4)(12-p)C_pM^p\)，而 \(P_{\rm sc}=-\mathcal L U\) 有正质量时严格为正。所有半径、所有短线角及每个允许的固定联络都适用。[原完整壳界与热积分约定][prefix]

没有额外幂次时，dS 驻点的径向曲率严格为负。Minkowski 驻点只要 \(P>0\) 也严格不稳。若 \(P=0\)，所有中间项和正质量标量均缺席，\(V\) 退为两幂。在 \(V=DV=0\) 时两项系数均为零，整个径向势平坦。该排除允许任意端点局部系数。原全圆证书在仅有非零绕行势时还给出负能量驻点的分类。[原两标架分类][prefix]

八维 Einstein–Hilbert 降维给四维动能 \(-M_{\rm Pl}^2 12(\partial\log R)^2/2\)，其中 \(12=n(n+2)/2\) 且 \(n=4\)，\(M_{\rm Pl}\) 是四维约化 Planck 质量。未混合的规范呼吸模可取 \(\phi=\sqrt{12}M_{\rm Pl}\log(R/R_0)\)，故 \(m_{\rm rad}^2=D^2V/(12M_{\rm Pl}^2)\)。dS 驻点上 \(V=3M_{\rm Pl}^2H^2\)，只取 \(bM^8\) 作为中间项时，有正质量即得
\[
 m_{\rm rad}^2<-12H^2-\frac{4bM^8}{3M_{\rm Pl}^2}.
\]
若 Q2 的手征热选择在局部能量中给固定正 \(M^8\) 项，它落在同一负号项内。其选择的荷 \(+3\) 只确定了味背景的类别。[荷三的手征热系数条件][chiral]

## 2. 标准正通量与正张力

固定内部 \(j\) 形式磁通的周期积分和形式代表，\(j=0,\ldots,4\)。升 \(j\) 个指标给 \(R^{-2j}\)，内部体积给 \(R^4\)，四维 Weyl 换算给 \(R^{-8}\)。标准正通量能是 \(M^{4+2j}\) 的非负倍数。充满外部四维并包裹 \(r\) 个内部方向的正张力源，包裹体积给 \(R^r\)，Weyl 换算给 \(R^{-8}\)，故幂次是 \(8-r\)，其中 \(r=0,\ldots,4\)。这里固定包裹形状、张力和源的拉回，并把源能评价在未翘曲切片。

| 来源 | Einstein 势的幂次 | \(\mathcal L\) 乘数 |
| --- | --- | --- |
| \(j=0,1,2,3,4\) 的内部磁通 | \(4,6,8,10,12\) | \(0,-12,-16,-12,0\) |
| \(r=0,1,2,3,4\) 的包裹正张力 | \(8,7,6,5,4\) | \(-16,-15,-12,-7,0\) |

同一正 \(M^8\) 能量只计一次。因而任意有限份这些正通量和正张力仍不能稳定 dS 的径向。端点项可并入 \(a,c\)。在其余项固定的截断里，正单项要给正曲率贡献，指数必须在 \([4,12]\) 外。

## 3. 指定尺度的系数解与锐阈值

加一项 \(T x^{16}\)，令 \(T\) 为这项在 \(M_0\) 的能量密度，取目标 \(V(M_0)=\epsilon>0\)、\(DV(M_0)=0\)。给定 \(T,W\)，唯一的端点局部系数为
\[
 \begin{aligned}
 aM_0^4&=\big(12\epsilon-12W_0+(DW)_0+4T\big)/8,\\
 cM_0^{12}&=\big(-4\epsilon+4W_0-(DW)_0-12T\big)/8 .
 \end{aligned}
\]
因为 \((16-4)(16-12)=48\)，曲率为
\[
 D^2V(M_0)=48(T-\epsilon)-P(M_0),\qquad
 m_{\rm rad}^2=\frac{4}{M_{\rm Pl}^2}\left(T-\epsilon-\frac{P(M_0)}{48}\right).
\]
因此严格正的径向质量平方当且仅当 \(T>\epsilon+P(M_0)/48\)。若要求 \(D^2V(M_0)=k>0\)，精确取 \(T=\epsilon+(P(M_0)+k)/48\)。低于阈值出现负径向质量平方，等号对应零质量。若等号处需要判定局部极值，其三阶导为 \(768\epsilon+16P_0-(DP)_0\)。仅有标准局部正幂时这严格为正。含正质量标量时可用高阶导；若三阶也为零，四阶导为 \(16(DP)_0-(D^2P)_0\)。

等号处确实有可能是高阶极小。取 \(d=0\)、一个正质量标量和 \(P_{\rm loc}=0\)。\(h(M)=P(M)/M^{16}\) 正且实解析，在 \(M\to0,\infty\) 两端均趋零。解析性由 \(s>0\) 邻域的热积分一致收敛给出。小 \(M\) 端可用 \(\Psi(z)\le192 e^{-\sqrt z}\)，由 \((12+4zv)e^{-zv/2}\le12\) 和 \(zv/2+1/(2v)\ge\sqrt z\) 得到。取 \(h\) 任一最大点，实解析性给首个非零变分为偶数阶的负项。在其左侧足够近处 \(Dh>0\) 且 \(16Dh+D^2h<0\)。指定该处为 \(M_0\)，取 \(\epsilon=M_0^{16}(Dh)_0/768>0\) 和阈值 \(T\)，则三阶导为零，四阶导为 \(-M_0^{16}(16Dh+D^2h)_0>0\)。因此严格正质量判据也把可能的零质量极小留给高阶变分。

可直接用质量表构造正曲率见证。直径 \(j\) 的五元组代表数为 \(20j^3+10j\)，且 \(q_*\ge j^2/2\)。积分比较给 \(\sum q_*^{-3}\le8[20(1+1/2)+10(1+1/4)]=340\)。结合 \(\Psi\le24\)、\(\pi>3\)、\(\sqrt5>2\)，得
\[
 0\le P_{\rm sc}(M_0)\le B_{\rm sc}
      :=\frac{85}{243}\kappa M_0^{12}\sum_i N_i s_i(M_0).
\]
左端在有正质量时严格，右端在同一情形也为严格。任取能量密度 \(\delta>0\)，以 \(T=\epsilon+(P_{\rm loc}(M_0)+B_{\rm sc})/48+\delta\) 代入端点解，就有 \(m_{\rm rad}^2\ge4\delta/M_{\rm Pl}^2\)。例如仅保留可消去的无质量能量时，把该能量吸收到 \(c\)，取 \(T=2\epsilon\)，得到 \(V/\epsilon=(5/2)x^4-(7/2)x^{12}+2x^{16}\)，其 \(D^2V(M_0)=48\epsilon\)。[精确有理复算][replay]

## 4. 一个正的八维局部算符

取反 Hermitian \(SU(2)\) 味曲率及正内度量，\(X=-\operatorname{tr}(F_{ab}F^{ab})\ge0\)。在八维 Lorentz 作用加入 \(-\lambda\sqrt{|g_8|}\,X^3\)，\(\lambda>0\)，在纯内部磁背景给正势。固定标记上的联络，逆内度量给 \(X=x^4 X_0\)，体积给 \(x^{-4}\)，Weyl 因子给 \(x^8\)。总项正好是 \(T x^{16}\)，其中
\[
 T=\lambda\,\mathcal I_6,\qquad
 \mathcal I_6=\int_X X_0^3\,d\operatorname{vol}_0>0
\]
对每个非平坦联络成立。此项为六次曲率的多迹收缩。在原荷 \(+3\) 自对偶归一化下，\(X_0=2|F|^2\)，\(\int X_0\,d\operatorname{vol}_0=48\pi^2\)。凸性给
\(\mathcal I_6\ge (48\pi^2)^3/\operatorname{Vol}_4(R_0)^2\)。因此可按 \(T/\mathcal I_6\) 解出 \(\lambda\)，或用这个下界选取保证 \(T\) 超过阈值的 \(\lambda\)，再用实际 \(T\) 解端点。平坦联络使该构造消失。若另允许对数、不同幂、半径依赖质量或曲率修正的动能，上述截断需要重算。[原荷与迹范数约定][chiral]

## 5. 半周角和实际零点

在相同 \(M,A\) 上，纯味曲率 \(X^3\) 与共同局部端点项对平坦超荷角恒定。原相对势给出的半周与零角能量差因此保留。这里的正质量是固定切片的径向结果。完整真空还要求同一组固定系数所给的联络与度量方程、联合 Hessian 和整体能量比较。对给定 \(\epsilon>0\) 的本截断，\(M\to0\) 时各项趋零，见证至多给局部 dS 真空。以实际零点逼近规范匹配的角窗可用已有有限容差证书。OMEGA 数学引用的冻结 RH 保证相应零点在临界线上，此处的径向判据也覆盖这些角。物理作用给出半周或某一实际编号的选择，以及固定系数的来源，仍是独立输入。[原半周相对势][fermion] · [固定尺度零点计数][hits] · [OMEGA 数学的 RH 证据][omega] · [冻结 RH 接口][rh]

## 复算

在本目录或公开复算包解压根目录运行以下命令。第一份程序重放全圆前缀的有理证书，第二份用有理数检验每族源的幂次和消元系数、端点系数解、阈值两侧与退化边界、以及见证所用的角无关界。

~~~sh
python3 -B ch39-periodic-scalars-all-angle-radial.py
python3 -B ch39-positive-sixth-curvature-radial.py
~~~

[book]: https://github.com/the-omega-institute/trureturing-books/pull/5520
[fermion]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[prefix]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[chiral]: ch39-local-chiral-heat-selects-charge-three.md
[hits]: ch39-fixed-scale-wilson-zero-hits.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[replay]: ch39-positive-sixth-curvature-radial.py
