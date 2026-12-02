# 原五塔的任意一圈规范交点都输给同联络的零 Wilson 角

取原五步度量、自旋 $0011$ 和已合入书库的相邻步模型。固定任一光滑、保联络 $C_5$ 等变、自对偶的荷三 $SU(2)$ 味联络 $A$。沿用原五座费米子塔及 $1\,\mathrm{TeV}$ 规范中心输入。记 $\Delta$ 为三支一圈逆耦合的极差。对任意匹配能标、任意正的共同 $M_{\rm KK}$、任意可测的共同固有时匹配权重 $0\le H\le1$，如果某个短 Wilson 角 $d$ 给出 $\Delta\le0.0013$，则完整的费米子一圈相对势满足

$$
\frac{V_F(A,d)-V_F(A,0)}{M_{\rm KK}^4}>0.0123.
$$

任一 $\|\tilde d\|_{\mathbb T}\le1/1000$ 在同一 $A$ 上也比该交点或近交点低逾 $0.0120 M_{\rm KK}^4$。因此，允许短角取整圈时，单靠原五塔的一圈费米子势无法在其全局最小值处实现规范精确统一。这里 $H$ 用于匹配规范耦合。势使用积分覆盖全部固有时的相对行列式。下文给出模型内的书面推导与 Arb 复算。[书库合入 #5520][book-pr] · [规范筛选][gauge] · [相对势归一化][vacuum] · [复算脚本][script]

## 1. 任意匹配把角限制在三条弧上

取 $e=(0,0,1,-1)$，$h=e/2$，$\theta_r=h+q_rde\bmod\mathbb Z^4$。按 $Q,U,D,L,E$ 排列，整数超荷 $q_r=(1,-4,2,-3,6)$，色与弱简并 $m_r=(6,3,3,2,1)$。写 $K_\theta(\tau)$ 为负手征平方的热迹，$\tau=M_{\rm KK}^2 t$。负手征平方是两份秩二味协变标量 Laplace 算子，热迹按归一化平方谱 $s_j=\lambda_j/(4\pi^2)$ 计数。荷三 $SU(2)$ 丛上任一额外平行截面都将迫使曲率为零。因此 $K_\theta$ 全部计入正质量 Dirac 层，而每个角色的三个指标 Weyl 零模在相对势中相消。[源场表及手征计数][gauge] · [固定尺度相对势 §1][vacuum]

以 $\alpha_i^{-1}=4\pi/g_i^2$ 按超荷、弱、色排列。原模型的

$$
J=\frac{23}{6}(\alpha_1^{-1}-\alpha_2^{-1})-\frac{109}{15}(\alpha_2^{-1}-\alpha_3^{-1})
$$

消去共同逆耦合位移和一圈能标对数。令 $b=(41/10,-19/6,-7)$。上式满足 $|J|\le(b_1-b_3)\Delta=11.1\Delta$，因为 $J/(b_1-b_3)$ 是第一、三分量的凸组合减第二分量。对原规范中心和任意共同 $H$，源证书证明，若 $Q,L$ 的平方谱底都至少为 $s_*=1/3560$，则 $J<-0.01491$。因此，$J=0$ 或 $\Delta\le0.0013$ 均要求 $Q,L$ 中同一座塔同时满足

$$
s_\theta<s_*,\qquad r=\|1/2+q_rd\|_{\mathbb T}<\rho,\qquad \rho=0.016776.
$$

第二个不等式来自把这座塔的单位最低态旋转两步，比较内积和外积所在的标量线。两条线的平方谱底同为 $4r^2$。源 Gram 界给 $r^2\le s_\theta/(2-B^2)$，其中 Kato 界给 $B^2<1.001810$。用 $q_Q=1$ 和 $q_L=-3$，允许弧的圆心和半宽为 $(1/2,\rho)$、$(1/6,\rho/3)$、$(5/6,\rho/3)$。另外，在固定 $A$ 上将该塔的总角色移到周期角色，协变导数只差一个长度 $2\pi\sqrt2\,r$ 的平坦项。对最低奇异值应用变分三角不等式得到

$$
s_0\le(\sqrt{s_\theta}+\sqrt2\,r)^2<0.00164.
$$

这里 $s_0$ 是周期味算子的平方谱底。它用于估计绕行系数，在三个候选弧上都成立。[共同权重单侧界 §§2–4][gauge] · [平方根谱的角色估计 §1][low]

## 2. 平坦相对势在三条弧上一致为正

令 $w\in\mathbb Z^4$，$k=w_3-w_4$，并记

$$
q_*(w)=|w|^2-\frac{(\sum_i w_i)^2}{5},\quad
k_w(\tau)=\frac{\pi^2}{\sqrt5\,\tau^2}e^{-\pi^2q_*(w)/\tau},\quad
\mathcal A(x)=\sum_r m_r(1-\cos(2\pi q_r x)).
$$

在普适覆盖上取味热核，经原丛甲板作用识别两端纤维，积分其迹并乘两份自旋，记绕行系数为 $a_w(\tau)$。味基本与对偶经 $SU(2)$ 平行交替式识别。四元数反酉结构与热核、甲板作用对易，故 $a_w$ 为实。由热核支配，$|a_w|\le4k_w$。四维 Dirac 行列式的实部为 $-2\int d^4p/(2\pi)^4\log(p^2+m^2)$。对数的固有时展开提供第二个负号，动量积分给 $(4\pi t)^{-2}$。把所有塔的角色差相加，得到

$$
D_A(d):=\frac{V_F(A,d)-V_F(A,0)}{M_{\rm KK}^4}
=\frac1{8\pi^2}\int_0^\infty\sum_w(-1)^{k+1}\mathcal A(kd)\,a_w(\tau)\,\frac{d\tau}{\tau^3}.
$$

符号来自 $e^{2\pi i w\cdot h}=(-1)^k$ 和 $\cos(2\pi q_rkd)-1$。$k=0$ 项均消去。逐项绝对积分由 $0\le\mathcal A\le30$、$|a_w|\le4k_w$ 和下面的格和尾界控制。两端共用同一局部重整化处方，在固定联络上的局部反项相消。[相对势和实绕行系数 §§1–2][vacuum] · [半群支配][kato]

用 $4k_w$ 代替 $a_w$，逐项代换 $v=\pi^2q_*(w)/\tau$ 后得到

$$
D_{\rm flat}(d)
=C\sum_{w\ne0}(-1)^{k+1}\frac{\mathcal A(kd)}{q_*(w)^4},\qquad C=\frac3{\sqrt5\,\pi^8}.
$$

中心弧上的 $\mathcal A(1/2)=16$ 且 $\mathcal A'(1/2)=0$。偶荷对 $\sum m_r q_r^2$ 贡献 $96$，奇荷贡献 $24$。整个中心弧上 $\mathcal A''/(2\pi)^2\ge96\cos(12\pi\rho)-24>0$，故中心弧的最小值为 $16$。两个卫星弧由 $\mathcal A(x)=\mathcal A(1-x)$ 等价。在 $1/6$ 处有 $\mathcal A=16$，三个非零正弦导数项之和为零。全圈满足 $|\mathcal A''|\le480\pi^2$，所以卫星弧上

$$
\mathcal A(d)\ge16-240\pi^2(\rho/3)^2>15.92.
$$

把 $w$ 视作五个整数 $(w_1,w_2,w_3,w_4,0)$ 对共同平移的唯一类，取最小坐标为零的代表。对直径 $j\ge1$，五个坐标必须同时取到 $0,j$，故壳重数为 $(j+1)^5-2j^5+(j-1)^5=20j^3+10j$。$q_*$ 是五个坐标对其均值的平方偏差和。仅取最小和最大两坐标就给 $q_*\ge j^2/2$。复算枚举全部 $j\le12$ 的格点。保留 $|k|=1$ 的正项，丢去其它奇频正项，对所有非零偶频使用 $\mathcal A\le30$。偶频省略尾乘 $C$ 后至多为

$$
16C\left(\frac{20}{4\cdot12^4}+\frac{10}{6\cdot12^6}\right).
$$

得到 $C\sum_{|k|=1}q_*^{-4}>0.00244$ 以及 $C\sum_{k\ne0,\,k\ {\rm even}}q_*^{-4}<0.000104$。三条弧上因此有 $D_{\rm flat}>0.00244\cdot15.92-30\cdot0.000104=0.0357248$。[有向舍入和格点枚举][script]

## 3. 曲联络损失小于平坦正差

令 $\delta_w=4k_w-a_w\ge0$。偶频的曲联络修正提高相对势，只有奇频会降低下界。因此

$$
D_A(d)\ge D_{\rm flat}(d)-
\frac{30}{8\pi^2}\int_0^\infty \sum_{k\ {\rm odd}}\delta_w(\tau)\,\frac{d\tau}{\tau^3}.
$$

短时段分割点取 $a=6/5$，用 $\delta_w\le8k_w$。令 $E_w=\pi^2q_*(w)$，$x=E_w/a$，逐项积分得

$$
\int_0^a\sum_{k\ {\rm odd}}\delta_w(\tau)\,\frac{d\tau}{\tau^3}
\le\frac{8\pi^2}{\sqrt5}
\sum_{k\ {\rm odd}}\frac{e^{-x}(6+6x+3x^2+x^3)}{E_w^4}
<0.02469.
$$

仍枚举 $j\le12$。尾部以每壳 $E_j=\pi^2j^2/2$ 代入，因为去掉指数后四项都是 $E_w$ 的递减负幂。对 $j\ge13$，相邻壳的上界之比至多为 $(14/13)^3\exp[-27\pi^2/(2a)]<1$，用几何级数求和。

长时端用 $\sum_{\rm odd}\delta_w\le\sum_w\delta_w=4\Theta_0-K_0$。这里 $\Theta_0(\tau)=\sum_n e^{-\tau Q[n]}$，$Q[n]=|n|^2+(\sum_i n_i)^2$。取周期算子的单位最低本征截面 $\psi$，点态上界记为 $B_0^2=\sup|\psi|^2$。$\psi$ 与其四元数伴随处处正交。将两列截面分别乘全部平面波，其框架算子为 $|\psi|^2 I$。两列试探态的能量平均为 $s_0+Q[n]$，因为共轭的电流交叉项互消。对热半群取谱测度的 Jensen 下界，再求和并计入两份自旋，得到 $K_0\ge4e^{-s_0\tau}\Theta_0/B_0^2$。Kato 支配及 Cauchy–Schwarz 给 $B_0^2\le e^{Ts_0}\Theta_0(T)$。用 $T=5.1$、$\bar s=0.00164$，有

$$
\epsilon=e^{5.1\bar s}\Theta_0(5.1)-1<0.0092,\qquad
4\Theta_0-K_0\le4\Theta_0(\epsilon+\bar s\,\tau).
$$

在 $a,\,1.5,\,2,\,3,\,5,\,10,\,\infty$ 分段。每段取 $\Theta_0$ 的左端上界。闭式积分为 $\epsilon(l^{-2}-r^{-2})/2+\bar s(l^{-1}-r^{-1})$。动量截断为 $\|n\|_\infty\le8$，尾用 $Q[n]\ge\|n\|_\infty^2$ 及高斯壳。长段损失 $<0.03679$。合计能量损失 $<30(0.02469+0.03679)/(8\pi^2)<0.02336$。和 §2 合并即得 $D_A(d)>0.0123$。[Fourier 框架的推导 §3][vacuum] · [动量壳与尾界][window] · [本次区间复算][script]

## 4. 低角竞争者、实际零点与可变边界

对每个固定的合格联络和任意 $\tilde d$，绕行核的绝对值支配给

$$
|D_A(\tilde d)|\le
240\pi^2 C\|\tilde d\|_{\mathbb T}^{\,2}
\sum_{w\ne0}\frac{k^2}{q_*^4}.
$$

这里 $\sum m_r q_r^2=120$，并用了 $1-\cos x\le x^2/2$。由 $|k|\le j$，后一个和小于 $16(20\cdot1.5+10\cdot1.25)$，其中 $1.5,1.25$ 分别是 $\sum_{j\ge1}j^{-3},\sum_{j\ge1}j^{-5}$ 的积分比较上界。于是 $\|\tilde d\|_{\mathbb T}\le 1/1000$ 时 $|D_A(\tilde d)|<0.00023$，且整条低角带都给出大于 $0.0120 M_{\rm KK}^4$ 的降能量。已发表的独立匹配证书在这条低角带给出 $\Delta>3.63$。[全能标的低角带排除][low] · [低角能量复算][script]

沿原连续双钟，固定首钟 $u=x$ 后，同一联络的正高度形成等差序列。差钟在该序列上作无理旋转，所以序列进入整个低角带的任意开子弧。即使精确零角在原双钟的同一类中不可达，这个连续高度模型仍有可达的降能竞争者。[原双钟的同味规范类及固定首钟序列 §4][fiber]

若高度限定为实际零点，需对给定编号 $n$ 分别核对 $u_n,d_n$ 和所用的一圈匹配。对任一个认证达到 $\Delta\le0.0013$ 的编号，本证书直接在它自身的味联络内给出上面的变分能距。已有 RH 依赖的倍高窗结果提供原固定尺度上 $\Delta=O(1/\log T)$ 的真实零点回访，所以在其结论适用的充分高窗口，回访编号各自都有这项能距。把固定联络的竞争角也实现为实际编号，需要同一首钟等差序列上另一枚零点，且其差钟落进低角带。或者，需要从物理边界条件导出允许独立变分的 Wilson 角。临界线上的冻结定理提供零点位置的实部结论，所需的首钟等式和味谱数据各有独立的验收。若放宽同联络条件并比较不同编号的真空，还需共同作用中的味联络依赖项。当前四问闭合仍需原模型的动力学选择。[RH 依赖的真实零点回访][dyadic] · [冻结 RH 的书库来源][rh] · [Omega Math 的验证清单][omega-math] · [原统一问题][questions]

## 5. 已有结果与复算

Hosotani 在圆形紧致化上计算一圈和乐势并讨论边界条件。Panico 与 Serone 在 $S^1/\mathbb Z_2$ 模型讨论零温与有限温度的 Wilson 势。这里使用已有的绕行正则化和半群支配，将原五塔的一圈规范筛选与四维紧致格的相对势接起来。公开档案已有固定半周的势差、局部曲率、闭子群障碍和低差钟带的全窗口规范排除。两条卫星的局部斜率证书适用于周期平方谱底至多 $10^{-12}$、离弧心至多 $10^{-9}$ 周的背景。本次给出任意共同匹配留下的三条完整候选弧上的能距，涵盖指定容差的近交点与精确交点。[Hosotani (1989)][hosotani] · [Panico、Serone (2005) §2][panico] · [半周能距][vacuum] · [局部曲率][hessian] · [闭子群障碍][subgroups] · [低差钟带][low] · [卫星斜率证书][satellite-force]

在 `replay` 目录使用 Python 3.12.13 和 python-flint 0.9.0。程序以单线程 256 位 Arb 核对数值界，复用原动量壳和规范投影函数，以 SHA-256 固定实际使用的源谱脚本、规范源文及相对势源文。普通和优化模式都执行本证书的严格区间检查。

~~~sh
python3 -B ch39-arbitrary-matching-crossings-lose-to-zero-wilson-angle.py
python3 -B -O ch39-arbitrary-matching-crossings-lose-to-zero-wilson-angle.py
~~~

两种模式均退出 0，标准错误为空。标准输出逐字节一致，含末行换行共 676 字节，SHA-256 为 `fe1d9b526644dd696096e754feb5c96723383729b583a31239fe5810ba5ee937`。

[book-pr]: https://github.com/the-omega-institute/trureturing-books/pull/5520
[gauge]: https://github.com/the-omega-institute/trureturing-experiments/blob/e93a258ff17c1aafaf03cad655971f3cfa9cd962/experiments/ch39-omega-research/replay/ch39-equivariant-low-spectrum-spin-gauge-obstruction.md
[vacuum]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[low]: https://github.com/the-omega-institute/trureturing-experiments/blob/9ccb78954024199c7b4e956121781e8f6d2e4617/experiments/ch39-omega-research/replay/ch39-small-wilson-angle-excludes-all-common-matching-windows.md
[window]: ch39-uniform-collision-gauge-window-on-interior.py
[kato]: https://doi.org/10.4310/jdg/1214435380
[fiber]: ch39-adjacent-pair-gauge-class-wilson-rigidity.md
[dyadic]: ch39-rh-reciprocal-log-dyadic-phase-boxes-fixed-scale.md
[rh]: https://github.com/the-omega-institute/trureturing-books/blob/268bda810e83a7ebea8c4aecd516c4a473396364/books/omega-unification/zh/ch03-riemann-zeros-fejer-and-landau.md#thm-ou-ch03-imported-rh
[omega-math]: https://github.com/the-omega-institute/trureturing-books/blob/268bda810e83a7ebea8c4aecd516c4a473396364/books/omega-math/zh/appendix-a.md#sec-om-appa-audit-checklist
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/268bda810e83a7ebea8c4aecd516c4a473396364/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q1-action-and-ew
[hosotani]: https://doi.org/10.1016/0003-4916(89)90015-8
[panico]: https://arxiv.org/abs/hep-ph/0502255
[hessian]: ch39-fixed-crossing-wilson-hessian-on-flat-holonomy-torus.md
[subgroups]: ch39-fixed-crossing-wilson-closed-subgroup-obstruction.md
[satellite-force]: ch39-sixth-turn-wilson-fermion-force.md
[script]: ch39-arbitrary-matching-crossings-lose-to-zero-wilson-angle.py
