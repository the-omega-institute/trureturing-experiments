# 609 壳真空的 Maxwell 短线质量界

对公开提交 bf4922b2 的有限壳真空，同一个固定联络、相位最优化的短线极小角仍在 \(6.899<10^9|d_*|<6.8995\)。将有限迹的两侧端点包围收窄到这个角盒，得到 \(H''>2.7134\)。在下述单位荷 Maxwell 单坐标模型中，
\[
 f_d^2=\frac{2M_{\rm KK}^2}{g_q^2},\qquad
 m_{d,\rm tree}^2>1.3567\,g_q^2M_{\rm KK}^2 .
\]
取 \(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)，若树级质量至多 \(130\,\mathrm{GeV}\)，则 \(g_q<5.581\times10^{-15}\)，对应的动能必要条件为 \(f_d>5.068\times10^{30}\,\mathrm{GeV}\)。短线涨落的表示是 \((\mathbf 1,\mathbf 1)_0\)。此前的秩五伴随分析给出较广的表示限制，规范诱导门户实验则使用另给的轻 Higgs 双重态。这里新增对指定 609 壳真空的规范归一和质量界。[有限壳真空][baseline] · [伴随表示][adjoint] · [另给双重态的门户模型][portal]

![以单位荷耦合为横轴的短线树级质量下界，标出 125 至 130 GeV 的目标区间](ch39-finite-routed-wilson-maxwell-mass.svg)

## 单坐标作用及单位荷

以 \(y^i\sim y^i+1\) 为内坐标，取物理内度量 \(h_{ij}=(2\pi R)^2(G_0)_{ij}\)，其中 \(G_0=I_4-\mathbf1\mathbf1^{\mathsf T}/5\) 且 \(M_{\rm KK}=1/R\)。这样无扭转的平面波 \(e^{2\pi i n\cdot y}\) 的内部平方动量为 \(M_{\rm KK}^2 n^{\mathsf T}G_0^{-1}n\)。单位荷 Wilson 相位采用 \(\exp(i\oint A)\)，所以 \(Q=6Y\) 的粒子用 \(D_M=\partial_M-iQ A_M\)，短线平坦内分量为 \(A_i=2\pi d e_i\)，\(e=(0,0,1,-1)\)。

取高维 Abelian Maxwell 项 \(-F_{MN}F^{MN}/(4g_8^2)\)。固定体积 \(V_4=\int d^4 y\sqrt{\det h}\)，外部零模的单位荷系数为 \(g_q^{-2}=V_4/g_8^2\)。用同一个零模归一，两个混合指标次序合起来给
\[
 \mathcal L_4\supset -\frac{h^{ij}F_{\mu i}F^\mu{}_j}{2g_q^2}
     =-\frac12\frac{M_{\rm KK}^2}{g_q^2}
         (e^{\mathsf T}G_0^{-1}e)\,\partial_\mu d\,\partial^\mu d .
\]
这里 \(F_{\mu i}=2\pi e_i\partial_\mu d\)。\(G_0^{-1}=I_4+\mathbf1\mathbf1^{\mathsf T}\) 且 \(\mathbf1^{\mathsf T}e=0\)，所以二次型恰等于 2。四维模型以 \(d\) 为唯一标量坐标，给它配上已优化相位的 609 壳势 \(V=M_{\rm KK}^4H\)。在极小点取 \(\varphi=f_d(d-d_*)\)，其树级质量平方为 \(M_{\rm KK}^4H''(d_*)/f_d^2\)。此处树级指给定四维有效势与 Maxwell 动能之后的二次传播。有效势本身含物质环与路由统计项。

## 闭角盒与有理阈值

复算固定母实验源码的 SHA-256，并调用其原物质曲率、609 壳卷积和倾斜方差。设 \(K=\log Z/N\)、\(R(x)=K'(x)\)、\(N=21\cdot609\) 和 \(x=2\sin(\pi|d|)/\lambda\)。对闭盒两侧 \(x_a,x_b\)，记 \(\Delta R=R(x_b)-R(x_a)\)。用母实验的对数凸中心二阶矩上弦与 \(\log Z\) 的两条支撑切线，有
\[
 R'(x)\le
 \left[\max\{R'(x_a),R'(x_b)\}+N(\Delta R)^2/4\right]
 \exp\left(N(x_b-x_a)\Delta R/4\right).
\]
代入 \(H''\ge F''-(2\pi)^2 R'(x)\)。在 \(10^9|d|\in[6.899,6.8995]\) 上，160 位 Arb 给出的下界表达式落在 \(2.713414666004283\pm1.86\times10^{-16}\) 内。程序同时复核两端 \(H'\) 的严格异号。反射在两个有号极小点给出相同的质量界。全圆极小的比较沿用母实验。[原势、凸性估计与全圆比较][baseline] · [收窄复算][replay]

| 输入曲率严格下界 | \(m_{d,\rm tree}\le125\,\mathrm{GeV}\) 所需的 \(g_q\) 上界 | \(m_{d,\rm tree}\le130\,\mathrm{GeV}\) 所需的 \(g_q\) 上界 |
| --- | ---: | ---: |
| 原全宽角盒 \(2.3049\) | \(5.822\times10^{-15}\) | \(6.055\times10^{-15}\) |
| 实际极小角盒 \(2.7134\) | \(5.366\times10^{-15}\) | \(5.581\times10^{-15}\) |

上表向外取整，每格由有理数平方比较保证。一个下界只给必要条件。以 \(130\,\mathrm{GeV}\) 为参照，新的 \(f_d\) 下界由 \(f_d^2>2.7134\,M_{\rm KK}^4/(130\,\mathrm{GeV})^2\) 给出。

## 规范尺度和物理极点

若 \(A\) 来自 SM 超荷且采用同一重整化约定与匹配尺度，规范场取正则归一后 \(g_Y=6g_q\)，标准 \(SU(5)\) 归一的 \(g_1=\sqrt{5/3}\,g_Y=\sqrt{60}\,g_q\)。因而 \(130\,\mathrm{GeV}\) 的收窄界在该匹配尺度要求 \(g_Y<3.349\times10^{-14}\) 或等价地 \(g_1<4.323\times10^{-14}\)。母实验指定 \(g_1(1\,\mathrm{TeV})=0.467453\) 为流初值，计算的规范能窗为 \(10^{13}\) 至 \(10^{15}\,\mathrm{GeV}\)。共同能标 \(3.7558851\times10^{14}\,\mathrm{GeV}\) 的逆耦合极差小于 \(0.000736\)。从低能测量或拟合初值推到用于 Wilson 动能的匹配耦合需要同一方案的运行与阈值；若把 Maxwell 作用匹配在 \(M_{\rm KK}\)，所需结果是 \(g_q(M_{\rm KK})\)。[规范流及其能窗][flow] · [超荷归一][portal]

Abelian 内联络的涨落在伴随作用下中性，内部一形式也不带四维弱荷。SM Higgs 双重态在电弱破缺前为 \((\mathbf1,\mathbf2)_{1/2}\)。因此短线本身不能充当这个双重态。若另加双重态，破缺后的 CP 偶单态可参与混合。独立相位、径向涨落及局域动能也会改变质量本征值。对静态 Hessian \(B\) 和正定动能 \(K_{\rm kin}\)，树级多场质量取广义本征值。若重块 \(C>0\) 且交叉曲率为 \(b\)，零动量消元中的短线曲率为 \(B_{dd}-b^{\mathsf T}C^{-1}b\)。原角盒不确定这些项或动量自能。物理极点需解完整的重整化二点函数，并核对留数及可见耦合。第一问仍缺同一个作用给出的弱双重态、质量和阈值匹配。[原第一问][book]

冻结 RH 在其登记形式库中给临界线位置。有限有理与 Arb 计算给角盒和模型内质量界。实际零点编号的计数、隔离与相位命中需要同一角盒的独立算术证书。固定味联络、相位优化、609 重数与 Maxwell 作用是模型输入。这次质量换算只依赖几何张量和有限势二阶界。[冻结 RH][rh] · [OMEGA MATH 的证据界线][omega] · [有限零点证书的输入示例][zeros]

## 重放

在 [复算包][zip] 解包根目录用 Python 3.12 与 python-flint 0.9.0 运行。图的再生成使用 Matplotlib 3.10.8。完整原全圆验证和共同规范流仍由母实验入口复算。

~~~sh
python3 -B -O ch39-finite-routed-wilson-maxwell-mass.py
python3 -B -O ch39-finite-routed-wilson-maxwell-mass.py --figure ch39-finite-routed-wilson-maxwell-mass.svg
python3 -B -O ch39-finite-routed-wilson-trace.py --only flow
python3 -B -O ch39-finite-routed-wilson-trace.py --only circle
~~~

[baseline]: https://github.com/the-omega-institute/trureturing-experiments/blob/bf4922b2fe6b0678582e2cfc31143713e67ac0ae/experiments/ch39-omega-research/replay/ch39-finite-routed-wilson-trace.md
[adjoint]: ch39-rank-five-higgs-adjoint-representation.md
[portal]: ch39-two-fixed-mass-gauge-induced-higgs-portals.md
[replay]: ch39-finite-routed-wilson-maxwell-mass.py
[flow]: ch39-c5-wall-angle-all-scale.md
[zeros]: ch39-two-fixed-mass-actual-zeros.md
[zip]: ../ch39-omega-math-replay.zip
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[book]: https://github.com/the-omega-institute/trureturing-books/blob/de8d3946cfab91e5d5daf183bd9fee05f9372d5e/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
