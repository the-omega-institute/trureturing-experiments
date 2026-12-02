# 三个局部幂次下的全短线角呼吸模曲率界

取原五步平坦四环面、原五座无八维体质量费米塔、自旋 \(0011\) 与任一允许的荷三味联络 \(A\)。增加有限份普通周期味单态标量分量，其背景为零，二次算子为带短线平坦扭转的 Laplace 算子加固定八维体质量 \(m_i^2\ge0\)。每个复分量权重为一，实分量按等价谱取半权重。径向变分固定形状、标记丛上的联络、短线角 \(d\in\mathbb R/\mathbb Z\) 和所有物理体质量。采用固定正八维 Einstein–Hilbert 系数及下述四维两导数截断。若至少一个标量有正质量，任意 \(a,c\in\mathbb R\) 与 \(b\ge0\) 下，整个短线圆上均无有限半径 Minkowski 或 de Sitter 极小。这是带模型前提的书面证明，格和与系数由整数及有理数复算。 [原匹配背景][book] · [原五塔相对势][fermion] · [全圆壳前缀][prefix]

## Weyl 换算与作用截断

令 \(\sigma=\log(R/R_0)\)、\(M=M_0 e^{-\sigma}\)，其中 \(M\) 用内度量定义，\(M_0=M(R_0)\)。取八维线元 \(g_J\oplus e^{2\sigma}\hat g\)，参考内度量 \(\hat g=(2\pi/M_0)^2G_0\)，\(G_0=I_4-\mathbf1\mathbf1^{\mathsf T}/5\)。体积比为 \(f=e^{4\sigma}\)。以 \(g_E=f g_J\) 得到常数 \(M_{\rm Pl}^2=M_8^6\operatorname{Vol}(\hat g)>0\)，且 \(V_E=f^{-2}V_J\)。此处 \(M_{\rm Pl}\) 是约化 Planck 质量。八维标量曲率的径向项是 \(-8\Box_J\sigma-20(\partial\sigma)^2_J\)。在 \(f\sqrt{|g_J|}\) 测度下分部积分后得到 \(+12(\partial\sigma)^2_J\)。换到 \(g_E\) 后，\(f\mathcal R(g_J)\) 的曲率密度再给 \(-24(\partial\sigma)^2_E\)，总系数为 \(-12\)。因此 EH 项给规范呼吸场 \(\phi=\sqrt{12}M_{\rm Pl}\sigma\)。

截断只保留下列 Einstein 势及 EH 给出的两导数径向动能
\[
 V=aM^4+bM^8+cM^{12}+U,\qquad
 U=\kappa M^{12}\left[C_F(A,d)-\sum_i N_i J(s_i,q_i d)\right],
 \quad \kappa=M_0^{-8},\quad s_i=m_i^2/M^2.
\]
对固定系数的八维局部真空项、纯内部 \(F^2\) 与四个内部曲率因子的 \(F^4\) 收缩，Jordan 积分按 \(R^4,R^0,R^{-4}\) 缩放。乘 \(f^{-2}\) 后依次给 \(M^4,M^8,M^{12}\)。正内部 Yang–Mills 项给 \(b\ge0\)。允许两端系数任意取实值，全部局部系数沿径向路径固定。参考内度量平坦，内部 Einstein–Hilbert 曲率势为零。引力方程采用这里指定的 EH 加势截断。带外部曲率的耦合、动能修正、尺度对数、其它径向幂次、翘曲、半径依赖质量和额外塔都需要各自的作用输入。

\(C_F\) 采用覆盖热迹减去全固有时零绕行后的定义。固定标记时，原无八维体质量费米塔的归一化谱及角角色与 \(M\) 无关。所有其余只给 \(M^{12}\) 的无质量项也可吸收到该幂次。Einstein 单位下的 KK 尺度是 \(M_E=f^{-1/2}M\)，体质量同乘 \(f^{-1/2}\)，故 \(s_i\) 不变。以下 \(D=\partial_{\log M}\)，以 \(M_E\) 求导时则有 \(\partial_{\log M_E}=D/3\)。 [绝对绕行归一化与固定拉回][force] · [乘积与 Einstein 标架][prefix]

## 消元与全圆下界

令 \(P=(D-4)(D-12)=D^2-16D+48\)。它消去 \(aM^4,cM^{12}\) 以及 \(M^{12}\) 乘的任何径向常数。对每一阶 \(p\) 直接用 \(PM^p=(p-4)(p-12)M^p\)。因此在任意径向驻点，
\[
 D^2 V+48V=-16 bM^8+PU .
\]
设 \(e=(0,0,1,-1)\)、\(\ell=w_3-w_4\)，\(L=\pi^2q_*(w)\)、\(q_*(w)=w^{\mathsf T}G_0w\)。标量的角角色为 \(x=q_i d\)，且
\[
 J(s,x)=\frac1{16\sqrt5}\sum_{w\ne0}\cos(2\pi\ell x) I_0(s,L),
 \qquad I_j(s,L)=\int_0^\infty \tau^{j-5}e^{-s\tau-L/\tau}\,d\tau .
\]
\(D s=-2s\) 且 \(\partial_s I_j=-I_{j+1}\) 对 \(s>0\) 成立。连续两次径向求导可在绕行积分与和内进行，因为 \((s\tau)^j e^{-s\tau}\) 对 \(j=0,1,2\) 各有一致界，而 \(I_0(0,L)=6L^{-4}\) 与绕行数给出可和支配。\(m_i=0\) 时直接使用该项的精确 \(M^{12}\) 齐次性。作用到 \(M^{12}I_0\) 的结果为 \(M^{12}K(s,L)\)，其中
\[
 \begin{aligned}
 K(s,L)&=12s I_1(s,L)+4s^2 I_2(s,L)
           =s L^{-3}\Psi(sL),\\
 \Psi(z)&=12 f_1(z)+4z f_2(z),\qquad
 f_j(z)=\int_0^\infty v^{j-5}e^{-zv-1/v}\,dv,\\
 \Psi'(z)&=-8f_2(z)-4z f_3(z)<0\quad(z>0).
 \end{aligned}
\]
这里 \(\Psi>0\) 且 \(\Psi(0)=24\)，所以 \(K\) 按 \(L^{-3}\) 绝对可和。标量对 \(PU\) 的贡献带行列式原负号。

按 \(q_*=r_1<r_2<\dots\) 取完整绕行壳，\(r_1=4/5\)。记 \(S_j(x)=\sum_{0<q_*(w)\le r_j} q_*(w)^{-3}\cos(2\pi\ell x)\)。590c3795 的有理证书给 \(S_j(x)>1/2\)，覆盖全部 \(j,x\)。有限盒内所有前缀大于 \(0.54478795486\)，最后一个完整前缀扣去全尾后大于 \(0.58787083193\)。令 \(g_j=s\pi^{-6}\Psi(s\pi^2r_j)\)。有限 Abel 恒等式给
\[
 \sum_{0<q_*(w)\le r_n}\cos(2\pi\ell x)K(s,L)
 =g_nS_n(x)+\sum_{j<n}(g_j-g_{j+1})S_j(x).
\]
对 \(s>0\)，右侧系数非负且相加为 \(g_1>0\)。用证书上两个原下界的较小值可将严格余量保持到无限和。因此
\[
 \mathcal B=-\frac{PU}{\kappa M^{12}}
    >\frac1{32\sqrt5\,\pi^6}
      \sum_{m_i>0}N_i s_i\,\Psi\!\left(\tfrac45\pi^2s_i\right)>0
\]
只要至少一项有正质量。若 \(0<s_i\le1/8\)，则 \(z=(4/5)\pi^2s_i<1\)。在 \(1\le v\le2\) 上有 \(e^{-zv-1/v}>1/27\)，且 \(\int_1^2 v^{-4}\,dv=7/24\)，故 \(\Psi(z)>7/54\)。再用 \(\sqrt5<9/4\) 和 \(\pi^2<10\)，每个这样的分量给 \(\mathcal B\) 的贡献严格超过 \(7N_i s_i/3888000\)。质量较高的分量仍各自严格增加 \(\mathcal B\)。 [全部非空壳前缀及尾证书][prefix] · [本页精确复算][replay]

## 曲率、等号与长程问题

有正质量时，径向驻点满足 \(D^2V+48V=-16bM^8-\kappa M^{12}\mathcal B<0\)，包括 \(b=0\)。因此 \(V\ge0\) 的驻点沿半径严格降能。常场 de Sitter 解上 \(V=3M_{\rm Pl}^2H^2\)。当呼吸场在此截断内未混合时，
\[
 m_{\rm rad}^2
   =-12H^2-\frac{4bM^8}{3M_{\rm Pl}^2}
            -\frac{\kappa M^{12}\mathcal B}{12M_{\rm Pl}^2}
   <-12H^2-\frac{4bM^8}{3M_{\rm Pl}^2}.
\]
若有其它标量且总动能度量正定，同一固定其它场的切向量给质量矩阵广义本征值的 Rayleigh 上界，因而联合极小仍被排除。取 \(H=0\) 得 Minkowski 的同一曲率结论。全部体质量为零时 \(\mathcal B=0\)，若 \(b>0\)，所有 \(V\ge0\) 驻点的径向曲率仍严格为负。若同时 \(b=0\)，令 \(c_{\rm eff}=c+\kappa(C_F-\sum_i N_iJ(0,q_i d))\)。两幂势在驻点满足 \(aM^4=-3c_{\rm eff}M^{12}\) 及 \(D^2V=-48V\)。孤立 de Sitter 驻点是径向极大，Minkowski 驻点要求 \(a=c_{\rm eff}=0\)，此时该径向切片恒平。负 \(V\) 的驻点另由本式的大小比较判定。

590c3795 在零局部项的绕行模型中覆盖所有驻点能量。本页允许两个任意符号的局部端项与正的中项，曲率排除针对非负能量。92a00e91 给两组原匹配质量盒、参考 \(M\) 和 \(|d|\le 10^{-3}\) 上的力补偿下界。在该盒，归一化 Einstein 力需补足 \(0.0820733+8(0.0205183)=0.2462197\) 以上。本页的曲率式只用全圆格和，即使已补足力仍成立。dedd836f 的完整手征热常数作用在它的严格强制与荷 \(+3\) 选择区中给正值。若该常数项以固定正系数进入八维纯内部局部密度，内积分是 \(R^0\)，其四维 Einstein 势进入 \(bM^8\)。其径向效应与正 Yang–Mills 项同号。这个用法需要实际作用提供该选荷权重与局部嵌入。 [无局部项的全圆证书][prefix] · [原匹配盒与径向力][force] · [选荷三的手征热常数][chiral]

此排除逐角成立，同样适用于已有有限带中的实际零点候选。已有固定尺度复算用 OMEGA 数学所引用的冻结 RH 和书面计数给角带内的有限容差命中。本页的消元和格和只依赖上述连续截断。精确编号命中、观测真空能与从统一作用稳定半径仍需独立输入。若添加 \(\Delta V\) 且沿相同径向路径、保持同一 EH 动能，则在总势驻定、能量非负且径向 Hessian 严格为正时，必须有 \(P\Delta V>48(V+\Delta V)+16bM^8+\kappa M^{12}\mathcal B\)。这给待提出的额外势项一个定量检验。 [有限带命中][hits] · [OMEGA 数学与 RH][omega] · [冻结声明][rh]

## 复算

在本目录或公开 ZIP 的解包根目录运行以下命令。脚本只用 Python 标准库，按固定 SHA-256 重放 126 个完整壳与尾界，再核对 Weyl 幂次、呼吸动能、消元与有限 \(s\) 下界的有理系数。解析步骤见上文。

~~~sh
python3 -B ch39-periodic-scalars-eh-three-powers.py
~~~

Python 3.12.13 的标准输出 SHA-256 为 `62c205f602ed6d13e49178c1d2b9c62ddff3b998a4e6250e9f87e0d4710878e7`。

[book]: https://github.com/the-omega-institute/trureturing-books/pull/5520
[fermion]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[prefix]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[force]: https://github.com/the-omega-institute/trureturing-experiments/blob/92a00e9166783878e502aa26335901f41e766c8a/experiments/ch39-omega-research/replay/ch39-periodic-scalars-nonzero-winding-radial.md
[chiral]: https://github.com/the-omega-institute/trureturing-experiments/blob/dedd836fa369734457b681a97216ec48fb1af1a4/experiments/ch39-omega-research/replay/ch39-local-chiral-heat-selects-charge-three.md
[hits]: ch39-fixed-scale-wilson-zero-hits.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[replay]: ch39-periodic-scalars-eh-three-powers.py
