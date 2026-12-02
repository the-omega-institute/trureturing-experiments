# 周期标量的一圈非零绕行势在整个短线圆上排除半径极小

固定五步四环面的形状、无量纲味联络 \(A\)、自旋 \(0011\) 和短线 Wilson 角 \(d\)。保留原五座无额外体质量的费米塔，并允许任意有限份普通周期、味单态实或复标量分量。每份标量的高斯谱有一个固定、有限、非负的八维物理体质量，至少一个质量严格为正。沿同一内部标记改变半径 \(R>0\)。在平直四维乘积标架和固定八维 Einstein–Hilbert 系数所给的四维 Einstein 标架，非零绕行的一圈物质势至多有一个有限半径驻点，若有则是严格极大。对 \(d\in\mathbb R/\mathbb Z\) 逐点成立，因而该势也没有联合的半径与角局部极小，只要固定其余变量的半径变分是允许方向。这是模型内的书面推导，壳层符号由精确有理证书检验。[原匹配背景][book] · [原费米子相对势][fermion] · [原径向力界][prior] · [零角两档分类][zero]

## 1. 行列式符号与四维度量

令 \(e=(0,0,1,-1)\)，\(M=M_{\rm KK}\propto R^{-1}\)，\(G_0=I_4-\mathbf1\mathbf1^{\mathsf T}/5\)。内度量是 \((2\pi/M)^2G_0\)。在周期一坐标上，动量平方型是 \(Q[n]=|n|^2+(\sum_i n_i)^2\)，绕行平方型是 \(q_*(w)=w^{\mathsf T}G_0w\)。第 \(i\) 个普通周期标量的额外角色是 \(x_i e\)，其中 \(x_i=q_i d\)，\(q_i\) 是超荷整数。它的质量平方为 \(m_i^2+M^2 Q[n+x_i e]\)。以一个复分量为单位，重数 \(N_i>0\)，实分量取 \(1/2\) 权重。标量背景取零且二次算子为该自由扭转 Laplace 算子加体质量，不含半径依赖的质量、曲率耦合或额外味荷。[谱表与系数][prior]

从覆盖热迹移去各塔的全固有时零绕行。外部四维高斯积分和 Schwinger 表示使一个复标量给 \(-M^4 J(s_i,x_i)\)，一个四维 Dirac 层的系数相对为 \(-2\)。取 \(s_i=(m_i/M)^2\)、\(L=\pi^2 q_*(w)\)，则
\[
 J(s,x)=\frac1{16\sqrt5}\sum_{w\ne0}
       \cos(2\pi(w_3-w_4)x)\,I_0(s,L),\qquad
 I_j(s,L)=\int_0^\infty \tau^{j-5}e^{-s\tau-L/\tau}\,d\tau .
\]
原五塔的负手征热迹只计物理 Dirac 正谱，三个正手征零模由指标给出。固定标记与联络时，原质量平方随 \(M^2\) 缩放，归一化热迹和角色不随 \(R\) 变。其覆盖核绝对值由四倍自由核支配，所以物质非零绕行积分绝对收敛，费米部分为 \(M^4 C_F(A,d)\)。计算径向导数要用这一定义的 \(C_F\)，同一 \(M\) 的角势差只给它的角差。[手征配对与 \(C_F\) 的定义][prior] · [覆盖核及相对势][fermion]

记乘积标架的四维外度量为 \(g_J\)。在常 \(R\) 的乘积切片，固定八维 Einstein–Hilbert 系数给四维曲率项 \(\sqrt{|g_J|}\,M_{4,0}^2 f(R)\mathcal R(g_J)/2\)，其中 \(f(R)=\operatorname{Vol}_4(R)/\operatorname{Vol}_4(R_0)=(R/R_0)^4\)。取 \(g_E=f g_J\)，则 \(\sqrt{|g_J|}=f^{-2}\sqrt{|g_E|}\)，且常 \(R\) 时 \(\mathcal R(g_J)=f\mathcal R(g_E)\)。四维曲率系数固定，势变为 \(V_E=f^{-2}V_J\)。\(M\) 仍用内度量定义。换算到四维 Einstein 单位时，标量体质量和 KK 尺度都乘 \(f^{-1/2}\)，所以 \(s_i\) 不变。两种势可统一写成
\[
 V_p=\kappa M^p\left[C_F(A,d)-\sum_i N_i J(s_i,x_i)\right],
 \qquad (p,\kappa)=(4,1)\ \text{或}\ (12,M_0^{-8}),\quad M_0=M(R_0).
\]
用四维 Einstein 单位的 KK 尺度作自变量时，\(M_E=(M/M_0)^2 M\)，故 \(\partial_{\log M_E}=\tfrac13\partial_{\log M}\)。半径依赖的 Weyl 因子已经计入 \(V_{12}\)。它不能只乘在原径向导数上。[零角 Weyl 换算][zero]

## 2. 全圆格和的精确符号

对每个实数 \(x\) 和每个包含至少一个完整平方长度壳的截止 \(b\)，有
\[
 S_b(x)=\sum_{0<q_*(w)\le b}q_*(w)^{-3}
                 \cos(2\pi(w_3-w_4)x)>0 .
\]
用五元组 \((w_1,w_2,w_3,w_4,0)\) 模共同整数平移表示一条绕行。把最小坐标移到零，按第一个零所在的位置枚举直径至多 12 的全部代表。新代表的最后坐标可以非零。把它重新移到零就还原原绕行。平方长度的五倍等于五个坐标的十个无序对差平方和，\(\ell=w_3-w_4\) 也与共同平移无关。直径 \(j>0\) 一层有 \((j+1)^5-2j^5+(j-1)^5=20j^3+10j\) 项。仅取两个端点相对平均数的平方偏差即得 \(q_*\ge j^2/2\)。因此 \(5q_*<5\cdot13^2/2\) 的 126 个非空平方长度壳全部落在枚举内。

令 \(t=(1+\cos(2\pi x))/2\)。每个壳前缀是 \(T_{|\ell|}(2t-1)\) 的有理加权和，次数至多 12。由 Chebyshev 递推取幂基，按 \(t^j=\sum_{k=j}^{12}\binom{k}{j}\binom{12}{j}^{-1}B_k^{12}(t)\) 转为 Bernstein 基。每个区间的最小 Bernstein 系数是多项式下界，因为基非负且和为一。用 de Casteljau 中点细分得 32 段。全部有限前缀的下界中最小值在 \(5q_*=14\)，为 \(0.54478795486\) 以上。到最后完整壳 \(5q_*=420\) 的下界大于 \(1.19040518469\)。

对任何后续完整前缀，加入项的绝对值之和至多为盒内剩余项的 \(q_*^{-3}\) 和再加盒外尾。由递减函数的积分比较，盒外部分至多为
\[
 8\sum_{j>12}(20j^{-3}+10j^{-5})
 <8\left(\frac{10}{12^2}+\frac{5}{2\cdot12^4}\right).
\]
合计小于 \(0.60253435276\)，扣除后严格余量大于 \(0.58787083193\)。证书只用整数与 Python 标准库的有理数，没有对角度或半径抽样。下节的解析步骤把这些完整壳前缀界传给所有正半径上的热核。[精确复算][replay]

## 3. 从完整壳到驻点曲率

定义 \(D_p=(\kappa M^p)^{-1}\partial_{\log M}V_p\)，\(F_p(s,x)=pJ(s,x)-2sJ_s(s,x)\)。因为 \(s_i\) 对 \(\log M\) 的导数为 \(-2s_i\)，
\[
 D_p=pC_F-\sum_i N_i F_p(s_i,x_i),\qquad
 F_p(s,x)=\frac1{16\sqrt5}\sum_{w\ne0}\cos(2\pi\ell x)
                                      [pI_0(s,L)+2sI_1(s,L)].
\]
\((p+2s\tau)e^{-s\tau}\le p\) 对 \(p\ge4\) 成立。由于 \(I_0(0,L)=6L^{-4}\) 且 \(\sum q_*^{-4}<\infty\)，支配收敛给出 \(F_p(0,x)=pJ(0,x)\) 与 \(\lim_{s\to\infty}F_p(s,x)=0\)。\(s>0\) 时可逐项微分，在 \(s=0\) 可用 \(I_1(0,L)=2L^{-3}\) 给一阶右导数。具体地，微分括号所得是负号乘下述 \(K\)，且 \(K(s,L)\le 2(p-2)L^{-3}\)。
\[
 \begin{aligned}
 K(s,L)&=(p-2)I_1(s,L)+2sI_2(s,L)=L^{-3}\Phi_p(sL),\\
 \Phi_p(z)&=(p-2)f_1(z)+2z f_2(z),\qquad
 f_j(z)=\int_0^\infty v^{j-5}e^{-zv-1/v}\,dv,\\
 \Phi_p'(z)&=-(p-4)f_2(z)-2z f_3(z).
 \end{aligned}
\]
因此 \(\Phi_p>0\)，对 \(z>0\) 严格递减，且 \(\Phi_p(0)=2(p-2)\)。\(z\to\infty\) 时趋零，由 \((p-2+2zv)e^{-zv}\) 的一致有界性和 \(v^{-4}e^{-1/v}\) 的可积性得到。对固定 \(s>0\)，按升序 \(q_*=b_k\) 取壳，令 \(g_k=\pi^{-6}\Phi_p(s\pi^2 b_k)\)。Abel 分部把有限加权和写成 \(g_n S_{b_n}+\sum_{k<n}(g_k-g_{k+1})S_{b_k}\)。各项非负，且第一项差分 \( (g_1-g_2)S_{b_1}>0\) 保留下来。绝对收敛使这个严格下界传到无限和。对 \(s=0\)，权重 \(g_k\) 为正的常数，上一节给极限前缀一个严格正下界。由此对任意 \(x\) 有
\[
 \partial_s F_p(s,x)=-\frac1{16\sqrt5}\sum_{w\ne0}\cos(2\pi\ell x)\,K(s,L)<0 .
\]
这也给出 \(J(0,x)>0\)，因为 \(F_p\) 严格下降到零。对每个含正质量的场表，
\[
 \partial_{\log M}D_p=2\sum_{m_i>0}N_i s_i\,\partial_s F_p(s_i,x_i)<0 .
\]
实际的 \( \partial_{\log M}V_p\) 带有正的、随半径变化的乘数 \(\kappa M^p\)。在驻点，乘数的导数项为零，故 \(\partial_{\log R}^2 V_p=\kappa M^p\,\partial_{\log M}D_p<0\)。这一曲率符号在标准 Einstein 标架下用正动能的规范化径向场重参数化后仍为负。

具体的力方向由两个端点决定。令 \(C=C_F-\sum_{m_i=0}N_i J(0,x_i)\)，\(U=\sum_{m_i>0}N_i J(0,x_i)>0\)。\(D_p\) 随 \(R\) 严格上升，从 \(p(C-U)\) 到 \(pC\)。若 \(C\le0\)，势随 \(R\) 严格上升。若 \(C\ge U\)，势严格下降。若 \(0<C<U\)，势唯一的驻点是严格全局极大。全圆前缀证书适用于三种分类，具体 \(A,d\) 的力方向还要知道 \(C\)。若所有质量为零，势是 \(\kappa C M^p\)，在 \(C=0\) 时恒为零。

## 4. 固定匹配盒、算术候选与完整作用

在 92a00e91 的两组固定体质量盒、\(M=2\times10^{16}\,\mathrm{GeV}\) 和 \(|d|\le10^{-3}\) 上，原证书给 \(D_4<-0.0820733\) 及 \(V_4/M^4<-0.0205183\)。于是同一点 \(D_{12}=D_4+8V_4/M^4<-0.2462197\)。在各标架总势驻定，剩余势项的 \((\kappa M^p)^{-1}\partial_{\log M}\) 至少须严格超过相应的正数下界。由单调性，这两个负导数界也覆盖同一数据下更小的半径。较大半径的力方向依赖端点 \(C\)。[原物理质量盒与径向证书][prior]

在固定谱近零角的有限普查中，第 151487 和 275144 枚正零点分别是高度 \(10^6\) 内最近和次近的实际候选。它们的差钟距约为 \(1.289\times10^{-7}\) 和 \(9.830\times10^{-7}\) 周，均落在径向符号带内，但均远在 \(1.60\times10^{-14}\) 的一圈达标外界之外。原五塔近半周的第 12、1090 枚是另一项有限筛选中的候选，已有规范极差下界。全圆径向结论在这些角也适用，条件是各自的联络和新增普通周期场确实满足本文的场表与固定拉回假设。原五塔无新增正质量标量时回到纯 \(M^p\) 情形。[近零角实际编号][nearest] · [一圈达标外界][circle] · [原近半周编号][half]

两套固定尺度的两圈算术候选带分别围绕 \(\pm5.06873\times10^{-12}\) 周（纯规范）与 \(\pm5.17585\times10^{-12}\) 周（含顶流）。它们分别认证固定尺度上的绝对逆耦合极差小于 \(0.000440\) 和 \(0.000502\)，也落在上一段的径向符号带内。OMEGA 数学所引用的经典 RH 冻结定理给出零点的临界线位置。依赖该输入的公开书面计数为每条带给出高处实际零点存在区间。它提供有限容差的算术输入。精确命中连续角根、单个编号的真空选择和从作用导出物理质量仍需要独立证据。[固定尺度条带与实际零点计数][hits] · [OMEGA 数学][omega] · [冻结 RH][rh]

零绕行、裸真空能、局部曲率与规范反项及其尺度对数属于完整作用的独立输入。它们随 \(R\) 变化，并须和非零绕行项一起做 Weyl 变换。真实引力还需要度量方程、径向动能与完整真空归一化。质量、形状、味联络或 Wilson 角若被约束为 \(R\) 的函数，就要把其导数纳入同一允许变分。带正体质量的费米子、相互作用、相位依赖局部背景或一般四维和乐方向也需要各自的算子及符号分析。在原固定切片上，若完整作用在某处驻定且径向 Hessian 严格为正，令 \(D_{\rm rest}=(\kappa M^p)^{-1}\partial_{\log M}V_{\rm rest}\)，则必须同时满足 \(D_{\rm rest}=-D_p\) 和 \(\partial_{\log M}D_{\rm rest}>-\partial_{\log M}D_p>0\)。观测 \(\Lambda\) 还需在完整真空求解后确定。[零角两档的局部项范围][zero] · [第四问原力账][prior]

## 复算

在 [公开 ZIP][zip] 解包根目录用 Python 3 运行两种模式。

~~~sh
python3 -B ch39-periodic-scalars-all-angle-radial.py
python3 -B -O ch39-periodic-scalars-all-angle-radial.py
~~~

实测 Python 3.12.13。普通与优化模式均退出 0，标准错误均为空。两次标准输出逐字节相同，含末行换行共 511 字节。

- 标准输出 SHA-256 为 `f39ae2c889899b6f7cf703529f6f8dde59a46dc0e73ff2f5c72284257b673da3`。
- 证书源码 SHA-256 为 `737d578ce0ba42bc04afb1a3f16765125751da43a0d2d7e82752a9de4eaa2917`。

[book]: https://github.com/the-omega-institute/trureturing-books/pull/5520
[fermion]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[prior]: https://github.com/the-omega-institute/trureturing-experiments/blob/92a00e9166783878e502aa26335901f41e766c8a/experiments/ch39-omega-research/replay/ch39-periodic-scalars-nonzero-winding-radial.md
[zero]: ch39-two-fixed-mass-radial-classification.md
[nearest]: ch39-periodic-scalars-million-height-prefix.md
[circle]: ch39-periodic-scalars-full-circle-exclusion.md
[half]: ch39-two-surviving-ordinals-quaternionic-doublet-splitting.md
[hits]: ch39-fixed-scale-wilson-zero-hits.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[replay]: ch39-periodic-scalars-all-angle-radial.py
[zip]: ../ch39-omega-math-replay.zip
