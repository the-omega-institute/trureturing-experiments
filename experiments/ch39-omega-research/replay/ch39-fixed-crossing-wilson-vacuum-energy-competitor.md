# 固定交点的 Wilson 角比较给出正的一圈物质势差

取固定标尺 $M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}$、原五塔、共同自旋 $0011$ 和原一圈交点的中心输入。在 $d=1/2$ 达到精确交点的同一个光滑荷三 $C_5$ 等变、自对偶 $SU(2)$ 味联络上，允许超荷平坦 Wilson 角独立变化。对每个这样的味联络，完整费米子一圈实势都满足

$$
0.0392655<
\frac{V_F(1/2)-V_F(0)}{M_{\rm KK}^4}
<0.03934031.
$$

因此 $d=0$ 的费米子一圈能量密度严格更低。若在同一未破缺背景上另纳入周期、味单态的复 Higgs 双重态，其高斯一圈势也增加这个差。以下是模型内的相对势比较与书面推导。[固定标尺交点][fixed] · [精确交点谱证书][mass] · [本次复算][replay]

## 1. 固定联络、改变总角色

五步环面的周期坐标为 $x\in\mathbb R^4/\mathbb Z^4$，度量 $G_0=I_4-\mathbf1\mathbf1^{\mathsf T}/5$。动量和绕行的平方型分别为

$$
Q[n]=|n|^2+\Big(\sum_i n_i\Big)^2,\qquad
q_*(w)=|w|^2-\frac15\Big(\sum_i w_i\Big)^2.
$$

令 $e=(0,0,1,-1)$，$h=e/2$。共同自旋角色 $\sigma=(0,0,1/2,1/2)$ 模整数等于 $h$。整数超荷 $q_r$ 按 $Q,U,D,L,E$ 排列为 $(1,-4,2,-3,6)$，总角色是 $\theta_r=\sigma+q_r d e$。在 $d=0$ 时五塔都是 $h$。在 $d=1/2$ 时仅 $Q,L$ 变成角色 $0$，另外三塔的算子与谱逐项相同。[五步度量][metric] · [场表与角色][fixed]

记 $K_\theta(\tau)$ 为负手征平方的热迹，质量平方 $s_k=\lambda_k/(4\pi^2)$ 以 $M_{\rm KK}^2$ 为单位。自对偶性让负手征的曲率项消失，负手征平方由两份秩二味协变标量 Laplace 算子给出。味基本与对偶经保持联络的交替式酉线性识别。任何负手征零模都必须平行，而荷三的 $SU(2)$ 曲率在某一点有非零无迹反厄米分量，该分量在秩二纤维上可逆。于是每个角色只有指标给出的三个正手征零模。它们在两端给相同的四维无质量 Weyl 场，直接在势差中消去。其他共同且质量相同的无质量场也按同一方式消去。纯标准模型规范场的伴随表示对中心 Wilson 线中性，规范零模不贡献此差。每个负手征正本征态与另一手征配对一次，给一个四维 Dirac 层。特别地，交点处的四层轻模已在 $K_0$ 中计入。色与弱简并另乘 $6+2=8$。[手征核、单位与热核支配][spectrum] · [四重轻层][mass]

一份四维 Dirac 层的实欧氏作用密度为 $-2\int d^4p/(2\pi)^4\log(p^2+m^2)$。Schwinger 的对数差展开再给一个负号。外部四维动量高斯积分给 $(4\pi t)^{-2}$，令 $\tau=M_{\rm KK}^2t$，则

$$
\frac{\Delta V_F}{M_{\rm KK}^4}
=\frac{2(6+2)}{(4\pi)^2}
\int_0^\infty \frac{K_0(\tau)-K_h(\tau)}{\tau^3}\,d\tau
=\frac1{\pi^2}\int_0^\infty \frac{K_0(\tau)-K_h(\tau)}{\tau^3}\,d\tau.
$$

这里的积分覆盖全部固有时。交点匹配的有限固有时窗只用于确定下文的轻谱输入。[Dirac 行列式和外部动量归一化][casimir]

## 2. 绕行展开与短时抵消

以体积概率测度归一化。自由热迹 $\Theta_\theta(\tau)=\sum_{n\in\mathbb Z^4}e^{-\tau Q[n+\theta]}$ 的 Poisson 展开中，每个绕行的自由系数为

$$
k_w(\tau)=\frac{\pi^2}{\sqrt5\,\tau^2}\exp\!\left(-\frac{\pi^2 q_*(w)}{\tau}\right).
$$

在普适覆盖上，把协变热核由 $x$ 到 $x+w$ 的端点纤维用原丛的甲板作用识别，再对迹在基本域积分，得到未含额外平坦角色的系数 $a_w(\tau)$。平坦角色将其乘以 $e^{2\pi i w\cdot\theta}$，取相反的角色约定只会把 $w$ 换成 $-w$。平行四元数反酉 $J$ 与覆盖热核和原丛甲板作用对易，所以味迹与其复共轭相等。两份自旋副本保持这个实性。覆盖上的热核支配给 $|a_w|\le 4k_w$，因子 $4$ 是复秩。令 $\delta_w=4k_w-a_w\ge0$，则

$$
\begin{aligned}
|K_\theta-4\Theta_\theta|&\le\sum_w\delta_w=4\Theta_0-K_0,\\
\Delta_{\rm flat}&=4(\Theta_0-\Theta_h)=8\sum_{w_3-w_4\ {\rm odd}}k_w>0,\\
E&=\Delta_{\rm flat}-(K_0-K_h)=2\sum_{w_3-w_4\ {\rm odd}}\delta_w,\\
0\le E&\le 2(4\Theta_0-K_0),\qquad E\le2\Delta_{\rm flat},
\qquad |K_0-K_h|\le\Delta_{\rm flat}.
\end{aligned}
$$

覆盖热核比较沿用 Hess、Schrader 与 Uhlenbrock 的半群支配。$k_w$ 的系数来自 $\det(G_0)=1/5$ 的四维高斯 Fourier 变换。[Kato 支配][kato] · [五步格和与尾界][window]

两端的 $w=0$ 项完全相同。每个非零绕行满足 $q_*(w)\ge 4/5$，因为 $5q_*$ 是五个整数 $(w_1,w_2,w_3,w_4,0)$ 的全部无序对差平方和。非常数五元组至少有四对不同整数。又由 Cauchy–Schwarz，在 $G_0$ 内积下 $|w_i|^2\le (G_0^{-1})_{ii}q_*(w)=2q_*(w)$。因此短时 $\tau^{-3}|K_0-K_h|$ 受可积的绕行高斯尾控制。相同局部背景和曲率使规范不变的局部反项在相减时抵消。采用同一局部重整化处方，移去调节器所得的一圈差由这个绝对收敛积分确定。第 4 节还给出长时端的显式上界。[协变谱归一化与热迹][spectrum]

## 3. 含全部动量的 Fourier 框架下界

设 $L=\nabla^*\nabla/(4\pi^2)$，取角色 $0$ 的秩二味 Laplace 算子中一个单位最低本征截面 $\psi$，本征值是 $s=s_1(0)$。令 $B^2=\sup_x|\psi(x)|^2$。$\psi,J\psi$ 处处正交，点态等范数，且 $J$ 与 $L$ 对易。对任意味截面 $v$，以 $f_n(x)=e^{2\pi i n\cdot x}$ 写 Parseval 恒等式

$$
\sum_{n\in\mathbb Z^4}
\bigl(|\langle f_n\psi,v\rangle|^2+|\langle f_nJ\psi,v\rangle|^2\bigr)
=\int |\psi(x)|^2 |v(x)|^2\,dx
\le B^2\|v\|_2^2 .
$$

所以这一族的框架算子是乘法算子 $|\psi|^2 I$。两列试探态各有单位范数。对每个 $n$，两列的 $L$ 能量平均为 $s+Q[n]$。这可由乘平面波展开得到，其中线性流项在 $J$ 共轭下反号。将谱测度的 Jensen 不等式用于两列，再用 $x\mapsto e^{-\tau x}$ 的凸性取两列平均，得到

$$
\langle f_n\psi,e^{-\tau L}f_n\psi\rangle
+\langle f_nJ\psi,e^{-\tau L}f_nJ\psi\rangle
\ \ge\ 2e^{-\tau(s+Q[n])}.
$$

对全部 $n$ 求和，以框架算子上界控制左边，再乘两份负手征自旋，得到 $K_0(\tau)\ge 4e^{-s\tau}\Theta_0(\tau)/B^2$。进一步在时间 $T/2$ 对 $\psi$ 用半群支配。平坦热核在概率测度下每行的 $L^2$ 范数平方等于 $\Theta_0(T)$，故 $B^2\le e^{Ts}\Theta_0(T)$。取 $T=10$ 并写 $\bar B^2=e^{10s_+}\Theta_0(10)$，源区间的上端 $s_+$ 在下节给出。由 $e^{-s\tau}\ge 1-s\tau$ 及 $\bar B^2\ge1$，对中段积分可用

$$
E(\tau)\le8\Theta_0(\tau)\bigl(1-e^{-s\tau}/\bar B^2\bigr)
\le8\Theta_0(\tau)\bigl(\bar B^2-1+s_+\tau\bigr).
$$

短时端使用上一节的绕行界。框架算子只用固定联络的一个最低截面，因而所得估计同时适用于满足这些谱界的全部精确交点。[源谱区间与一致谱隙][mass]

## 4. 全积分证书

源证书给 $s\in(s_-,s_+)$，两个端点分别为 $5.01785655107748777295102\times10^{-7}$ 与 $5.01785655107748777295103\times10^{-7}$。周期塔有四层质量平方 $s$，第五层起 $s_k>1.54$。半周期塔全部 $s_k>0.12$。两塔在 $\tau=5$ 的热迹都小于 $4.1$。复算先核对源文件 SHA-256，再直接调用源交点投影、谱隙与质量区间证书。[源质量与热迹复算][mass-script]

平坦参照的精确全积分为正 Epstein 和

$$
\frac{1}{\pi^2}\int_0^\infty\Delta_{\rm flat}(\tau)\,\frac{d\tau}{\tau^3}
=\frac{48}{\pi^8\sqrt5}
\sum_{w_3-w_4\ {\rm odd}}q_*(w)^{-4}.
$$

有限和枚举 $\|w\|_\infty\le20$。最大坐标模恰为 $j$ 的格点数为 $64j^3+16j\le80j^3$。用 $q_*(w)\ge j^2/2$ 和 $\sum_{j>N}j^{-5}<1/(4N^4)$，得未乘系数的尾小于 $320/N^4$。以下上界都已乘 $1/\pi^2$，因而与 $\Delta V_F/M_{\rm KK}^4$ 同单位。[本次区间复算][replay]

| 积分或截断 | 证书读数 |
| --- | ---: |
| 平坦参照全积分 | $(0.03933577,\ 0.03934031)$ |
| 平坦 Epstein 截断尾 | $<4.525\times10^{-6}$ |
| 短时段 $0<\tau\le 11/20$ 的损失 | $<1.577\times10^{-5}$ |
| 短时绕行枚举之外的尾 | $<10^{-310}$ |
| 中段 $11/20\le\tau\le10^4$ 的损失 | $<5.446\times10^{-5}$ |
| 长时段 $\tau\ge10^4$ 的损失 | $<2.027\times10^{-9}$ |
| 长时段 $\tau\ge10^4$ 的实际费米子差绝对值 | $<2.02\times10^{-9}$ |
| 三段损失和 | $<7.023\times10^{-5}$ |

短时用 $E\le2\Delta_{\rm flat}$。对 $A_w=\pi^2q_*(w)$、$a=11/20$，逐项积分给

$$
\int_0^a \tau^{-5}e^{-A_w/\tau}\,d\tau
=A_w^{-4}e^{-z}(z^3+3z^2+6z+6),\qquad z=A_w/a.
$$

$\|w\|_\infty>8$ 时，去掉指数后的因子随 $A_w$ 递减，用 $A_w\ge \pi^2j^2/2$ 后调用源证书的几何级数高斯尾。中段用 $\bar B^2-1<5.060\times10^{-6}$，以倍率 $65/64$ 从 $a$ 分段至 $10$，最后一个区间为 $[10,10^4]$。每段以左端的 $\Theta_0$ 上界乘 $\tau^{-3}$ 和 $\tau^{-2}$ 的精确积分。动量格边长截断为 $\|n\|_\infty\le8$，每次使用的源动量和尾小于 $3.0\times10^{-15}$。这一段的上界只使用周期塔的最低态和 Kato 框架常数。[动量壳与几何级数界][window-replay]

长时令 $R=10^4$。正谱隙给

$$
\begin{aligned}
K_0(R)&\le4e^{-s_-R}+4.1e^{-1.54(R-5)},\\
K_h(R)&\le4.1e^{-0.12(R-5)} .
\end{aligned}
$$

两塔热迹单调，乘积分权 $1/(2R^2)$ 得实际差的尾界。对损失用 $0\le E\le4\Theta_0(10)+K_h(R)$。将平坦参照下界减三段损失，上界用平坦参照本身，即得开头的曲背景区间。整段损失严格小于平坦参照的 $0.18\%$。[谱隙复算][mass-script] · [本次复算][replay]

## 5. 周期 Higgs 和算术相位的适用范围

若另放入周期、味单态、$q_H=3$ 的复弱双重态，其角色在 $d=0$ 是 $0$，在 $d=1/2$ 是 $h$。取两端相同且非负的体质量平方 $m_H^2$，在同一未破缺高斯背景上，四个实分量给

$$
\frac{\Delta V_H}{M_{\rm KK}^4}=
\frac1{8\pi^2}\int_0^\infty
e^{-\tau m_H^2/M_{\rm KK}^2}
(\Theta_0-\Theta_h)\,\frac{d\tau}{\tau^3}>0.
$$

玻色行列式的固有时符号与费米子相反，角色交换方向也相反。零体质量时，这一项是平坦费米子参照的 $1/32$，在 $(0.00122924,\ 0.00122939)$ 内。它是上述背景的附加行列式，原五塔交点的谱输入仍取自原费米子匹配。[周期体标量谱][higgs] · [本次复算][replay]

原相邻步对算术构造以实际零点双钟给 $u=x,\ d=x-y$，其中 $u$ 选择味联络。固定同一个味联络且独立移动 $d$ 是本检验的物理前提。原有实际编号结果给近交点的正下自然密度。原构造还需要精确编号或允许变分的动力学，才能把本比较用于其实际算术真空。本结果只判两个角的相对一圈能量，适用场表是上述二次物质算子。高圈、其他带荷紫外场和电弱真空匹配在此范围之外。总宇宙学常数还要求引力作用、裸真空项和实际物质真空的共同归一化。原章四问的第一性原理闭合仍为 $0/4$。[实际零点逼近][fixed] · [《量子计算的几何直觉》§33.9][book] · [《OMEGA 统一》四问总账][omega]

## 6. 复算

在本目录用 Python 3 和 python-flint 运行。程序以单线程、256 位 Arb 严格区间比较检验表中各界，并核对实际读取的固定谱、五步格和及 Kato 来源文件的 SHA-256。交点存在性、热核支配、绕行表示与框架不等式由引用的论证及上文证明给出。[复算脚本][replay] · [固定尺度源文][mass] · [五步与 Kato 源文][spectrum]

~~~sh
python3 -B ch39-fixed-crossing-wilson-vacuum-energy-competitor.py
~~~

实测 Python 3.12.13 和 python-flint 0.9.0，退出码为 0，标准错误为空。标准输出含末行换行共 1522 字节，其 SHA-256 为 `f615ff60de3e4e14432aeed72fa9964c86c51530d62ddd548b77fc149c4a843f`。

[fixed]: https://github.com/the-omega-institute/trureturing-experiments/blob/4a0fd49b801d95db84805d4a145287d4cba1ca04/experiments/ch39-omega-research/replay/ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md
[mass]: https://github.com/the-omega-institute/trureturing-experiments/blob/7a09d7d46f49a319378f27a5b498c11fb7bd0f89/experiments/ch39-omega-research/replay/ch39-fixed-scale-crossing-predicts-four-light-dirac-masses.md
[mass-script]: ch39-fixed-scale-crossing-predicts-four-light-dirac-masses.py
[metric]: ch39-cyclic-five-step-orbit-serre-index.md
[spectrum]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad85f436e6163e9114f81b4718ff6107db6871c0/experiments/ch39-omega-research/replay/ch39-instantonic-collision-twist-spectrum.md
[window]: ch39-uniform-collision-gauge-window-on-interior.md
[window-replay]: ch39-uniform-collision-gauge-window-on-interior.py
[casimir]: ch39-casimir-stationary-short-line-resonance.md
[kato]: https://doi.org/10.4310/jdg/1214435380
[higgs]: ch39-self-dual-flat-flavor-bulk-higgs-crossing.md
[book]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#153-四座精炼的开放问题路标
[replay]: ch39-fixed-crossing-wilson-vacuum-energy-competitor.py
