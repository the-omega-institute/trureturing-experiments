# 原生五点 Serre 碰撞穿孔邻域的全标尺规范阈值排除

在实际首钟整数碰撞的两侧，存在同一个正数 \(\varepsilon\) ，使每个满足 \(0<\operatorname{dist}(t,\mathbb Z)<\varepsilon\) 的原生光滑不可约 \(SU(2)\) 味联络 \(A_t\)，在全部 16 种自旋结构、全部原短线超荷角以及任意正的共同 KK 标尺上，五种带荷 Dirac 正谱塔的一圈共同固有时窗修正均满足

\[
 |\Delta J|<9.30132<0.23|J_0|,\qquad J=J_0+\Delta J<-31.28058.
\]

以原 1 TeV 中心输入，三支因而不能交于一点。同一证明也给出独立的背景判据。任意光滑自对偶 \(SU(2)\) 味联络，在本度量、场表与共同匹配下，若五塔的最低归一化平方质量均不小于 \(1/3000\)，则 \(J<-0.99202\)。因此该模型中的交点必有带荷质量小于 \(M_{\rm KK}/\sqrt{3000}\)。两项结论均覆盖共同的可测时间权重 \(0\le w\le1\)，包括任意有限固有时窗以及整条正时间轴上的相对积分。这里的邻域宽度由已有谱收敛证明给出存在性，尚无数值半径。[固定碰撞谱源][collision] · [整数相位端点识别][bubbling] · [共同低能边界][boundary] · [区间复算](ch39-uniform-collision-gauge-window-on-interior.py)

## 1. 几何和量纲

令 \(X=\mathbb R^4/\mathbb Z^4\)，各坐标周期为一。度量 \(G_0=I-\boldsymbol 1\boldsymbol 1^{\mathsf T}/5\)，体积 \(V=1/\sqrt5\)，倒格 \(G_0^{-1}=I+\boldsymbol 1\boldsymbol 1^{\mathsf T}\)。取源文的物理取向和自对偶曲率。平坦底上的负手征 Clifford 曲率项消失。故对基本味表示及其任一平坦酉线扭转，负手征平方为

\[
 H_\theta=D^+D^-=\nabla_\theta^*\nabla_\theta
 \quad\text{作用于复秩 }2\cdot2=4.
\]

第一因子是负手征旋量，第二因子是味基本表示。自旋结构的角色 \(\sigma\in\{0,1/2\}^4\) 可并入 \(\theta\)。基本与对偶味表示借助 \(SU(2)\) 保持的交替张量等同，因而在固定的平坦角色下热迹一致。原短线的五种荷为 \(q=(1,-4,2,-3,6)\)，令 \(e=(0,0,1,-1)\)，各表示使用 \(\theta_a=\sigma+q_a d e\)（模整数）。其中 \(d\) 可在整圆任意选取，实际双钟所给的角属于该圆。不可约联络的负手征平行截面空间为零，故其负手征热迹只计正质量态。每个负手征正模和其正手征伙伴一起构成一个四维 Dirac 多重态。净三代手征核已经计入 SM 基线。在任意背景判据中，正谱隙本身排除负手征零模，手征低能场表仍须满足指定基线。[碰撞谱源第 1–3、6 节][collision] · [Lichnerowicz 公式][spin]

若 \(H_\theta\) 的本征值为 \(\lambda\)，物理质量为 \(m=M\sqrt\lambda\)，其中 \(M_{\rm KK}=2\pi M\)。以物理固有时 \(u\) 定义 \(\tau=uM_{\rm KK}^2\)，则

\[
 K_\theta(\tau)=\operatorname{Tr}e^{-\tau H_\theta/(4\pi^2)}
                  =\sum_k e^{-\tau m_k^2/M_{\rm KK}^2},
 \qquad du/u=d\tau/\tau.
\]

这把任意正标尺下的物理窗送到无量纲时间窗。一次配对计数已经含两重负手征自旋。规范群维数通过群迹指标计入，无须再乘一次自旋或色弱维数。

令 \(A_i=4\pi/g_i^2\)，依次为 GUT 归一超荷、弱、色逆耦合。取 \(b=(41/10,-19/6,-7)\)，有 \(b_{12}=109/15\)、\(b_{23}=23/6\)。投影为

\[
 J=b_{23}(A_1-A_2)-b_{12}(A_2-A_3).
\]

其 SM 一圈变化恒为零，共同等量逆耦合位移也消失。源边界 \(g=(0.467453,0.63811,1.0583)\) 在 1 TeV 给 \(J_0=-40.58190070119\ldots\)。

每个四维 Dirac 层的 \(b_i^a=4T_i(a)/3\)，其中 \(T_1=(3/5)Y^2d_3d_2\)，基本弱、色指标各为 \(1/2\) 再乘旁观群维数。加入时间权重的逆耦合贡献是 \(-b_i^a/(4\pi)\int w K_a\,d\tau/\tau\)。例如共同窗 \([a,b]\) 对单一质量 \(m\) 的曝光量为 \(W=\frac12\int_a^b e^{-\tau m^2/M_{\rm KK}^2}d\tau/\tau\)，故逆耦合贡献为 \(-b_i^a W/(2\pi)\)。这固定了符号及因子，质量为零的有限物理窗给通常的一圈跑动。

| 表示 | \(b_1^a\) | \(b_2^a\) | \(b_3^a\) | \(c_a=b_{23}(b_1^a-b_2^a)-b_{12}(b_2^a-b_3^a)\) |
| --- | ---: | ---: | ---: | ---: |
| \(Q\) | 2/15 | 2 | 4/3 | −12 |
| \(U\) | 16/15 | 0 | 2/3 | 134/15 |
| \(D\) | 4/15 | 0 | 2/3 | 88/15 |
| \(L\) | 2/5 | 2/3 | 0 | −88/15 |
| \(E\) | 4/5 | 0 | 0 | 46/15 |

五行和为 \((8/3,8/3,8/3)\)，中性 singlet 的投影为零。令 \(P=\sum_{c_a>0}c_a=268/15=\sum_{c_a<0}|c_a|\)，则 \(\sum_a c_a=0\)、\(\sum_a|c_a|=2P\)。对上述共同权重，

\[
 F(\tau)=\sum_a c_a K_{\theta_a}(\tau),\qquad
 \Delta J=-\frac1{4\pi}\int_0^\infty w(\tau)F(\tau)\,\frac{d\tau}{\tau}.
\]

关闭和乐后的参考谱在五表示间相同，它的投影为零。下面的积分直接定义为先扣除共同绕数项后的投影积分。各塔单独的紫外积分可能需要减除。有限正端点的物理窗直接代入，绝对可积性允许延拓到零及无穷。任意共同的 SM 跑动项仍被投影消去。[固定边界与曝光量][boundary] · [碰撞谱源第 6 节][collision]

## 2. 任意曲率的绕数估计

把未扭转负手征算子提升至普适覆盖 \(\mathbb R^4\)，使用平坦度量 \(G_0\) 及原联络的提升。记 \(U_m(x)\) 为把纤维从 \(x\) 移到 \(x+m\) 的酉甲板识别，\(\widetilde k(\tau;x,y)\) 为归一化时间的热核。按角色的符号约定，扭转后的对角迹积分为

\[
 K_\theta(\tau)=\sum_{m\in\mathbb Z^4}e^{2\pi i\theta\cdot m} h_m(\tau),\qquad
 h_m(\tau)=\int_X\operatorname{tr}\bigl(\widetilde k(\tau;x,x+m)U_m(x)\bigr)\,dV.
\]

积分在任一基本胞上取值。反号角色约定相当于重标 \(m\mapsto-m\)，以下绝对界一致。热核支配可以在覆盖空间上用 Kato 不等式及标量热核比较取得。其纤维算子范数至多同度量的自由标量高斯核。此处真实协变 Laplace 时间为 \(\tau/(4\pi^2)\)。使用酉识别、复秩四和体积，得到

\[
 |h_m(\tau)|\le
 \frac{4\pi^2}{\sqrt5\,\tau^2}
 \exp\!\left(-\frac{\pi^2m^{\mathsf T}G_0m}{\tau}\right).
\tag{1}
\]

每个固定正时间的甲板级数绝对收敛，核下降由酉等变性及热方程唯一性给出。此估计只用粗 Laplace 结构，曲率可随 \(t\) 无界增长。对共同自旋结构也可先把它包含在 \(h_m\) 中。因为 \(\sum c_a=0\)，任意联络的整个 \(m=0\) 迹严格抵消，包括该项内的全部曲率依赖。其余相位系数绝对值至多 \(2P\)。这给

\[
 |F(\tau)|\le 2P\frac{4\pi^2}{\sqrt5\,\tau^2}
 \sum_{m\ne0}e^{-c_m/\tau},
 \qquad c_m=\pi^2m^{\mathsf T}G_0m.
\tag{2}
\]

取任意分割时间 \(T>0\)，先对正项逐项积分（Tonelli），用换元 \(z=c_m/\tau\) 得

\[
 \int_0^T|F(\tau)|\frac{d\tau}{\tau}\le2P S(T),
 \qquad
 S(T)=\frac{4\pi^2}{\sqrt5}
 \sum_{m\ne0}\frac{(1+c_m/T)e^{-c_m/T}}{c_m^2}.
\tag{3}
\]

因此 \(T=2\) 时正是指定的短时绕数上界。设 \(v=(m_1,m_2,m_3,m_4,0)\)，则

\[
 5m^{\mathsf T}G_0m=\sum_{i<j}(v_i-v_j)^2.
\]

对非零整格向量，五个整数不全相同。取一取值的非空真子群，至少有 \(k(5-k)\ge4\) 对相差非零整数。故最小值为 \(4/5\)，在 \(m=e_1\) 处达到。最小特征值为 \(1/5\) 也给 \(m^{\mathsf T}G_0m\ge|m|^2/5\)。这些界保证 (3) 收敛，并用于下节超立方体的显式尾界。[Kato 型半群支配][hsu]

## 3. 正热迹与长时谱隙

令 \(s>0\) 为每个带荷塔最低归一化平方质量的共同下界。对 \(\tau\ge T\)，每个热迹满足

\[
 0\le K_a(\tau)\le K_a(T)e^{-(\tau-T)s},\qquad
 K_a(T)\le L(T):=4\sum_{n\in\mathbb Z^4}e^{-T n^{\mathsf T}G_0^{-1}n}.
\]

第二个界由环面上的粗 Laplace 热核支配给出，也可逐甲板项使用 (1) 后 Poisson 求和得到。因正、负权重和的绝对值均为 \(P\)，有

\[
 |F(\tau)|\le P L(T)e^{-(\tau-T)s}.
\]

这一步利用每个全热迹非负，故长时只有 \(P\) 系数。以 \(x=Ts\) 得

\[
 \int_T^\infty e^{-(\tau-T)s}\frac{d\tau}{\tau}
 = e^x E_1(x)=\int_0^\infty\frac{e^{-z}}{x+z}\,dz.
\]

分部积分也给此值为 \(\mathbb E\log(1+Z/x)\)，其中 \(Z\) 服从均值为一的指数分布。由对数凹性，Jensen 不等式给 \(e^x E_1(x)\le\log(1+1/x)\)。特别在 \(T=2\) 时，即 \(L(2)\log(1+1/(2s))\) 的单塔积分界。将它与 (3) 合并，得到两个可直接复用的全窗上界

\[
 \boxed{\ |\Delta J|\le B(T,s)=
 \frac{P}{4\pi}\left(2S(T)+L(T)e^{Ts}E_1(Ts)\right)\ }
 \tag{4}
\]

及用 \(\log(1+1/(Ts))\) 换去指数积分因子的 Jensen 版本。由于 \(0\le w\le1\)，证明对任意共同可测权重成立。即使有多个区间或权重依赖相位、标尺，只要在每个背景上共同且逐点有界，仍受 (4) 控制。三支交点要求 \(J=0\)，因此当 \(B(T,s)<-J_0\) 时，排除与所选标尺及窗口无关。

## 4. 有限格和、尾界与有向区间

格和截在 \(\max_i |m_i|\le8\) 或 \(\max_i|n_i|\le8\)，按整数二次型计数。超出立方体，记 \(k=\max_i|m_i|\)，壳重数为 \((2k+1)^4-(2k-1)^4=64k^3+16k\le80k^3\)。令

\[
 U(a)=\frac{80\cdot9^3 e^{-81a}}{1-(10/9)^3e^{-19a}} .
\]

只要分母严格为正，因相邻壳项 \(k^3e^{-ak^2}\) 的比值在 \(k\ge9\) 递减，该式上界 \(\sum_{k\ge9}80k^3e^{-ak^2}\)。对 (3) 用 \(c_0=81\pi^2/5\) 和 \(c_m\ge\pi^2 k^2/5\)，其尾界为

\[
 \frac{4\pi^2}{\sqrt5}\frac{1+c_0/T}{c_0^2}U\!\left(\frac{\pi^2}{5T}\right).
\]

因 \((1+c/T)/c^2\) 随正 \(c\) 递减，该乘子上界所有遗漏项。对 \(L(T)\)，用 \(n^{\mathsf T}G_0^{-1}n=|n|^2+(\sum n_i)^2\ge k^2\)，尾界为 \(4U(T)\)。以下三个分割点的两种尾界均小于 \(10^{-15}\)。有限和及余项在 Arb 192 位区间算术中包围，指数积分使用 Arb 的 \(E_1(x)\) 区间实现。每行给出完整无限格和及所用上界表达式的开区间。

| 分割 \(T\) | 谱隙 \(s\) | \(S(T)\) | \(L(T)\) | 长时因子 | \(\lvert\Delta J\rvert\) 的上界所在区间 | \(J\) 的严格上界 |
| ---: | ---: | --- | --- | --- | --- | ---: |
| 2 | 1/8 | (0.317624, 0.317625) | (5.507009, 5.507010) | Jensen | (13.50472, 13.50474) | −27.07716 |
| 3 | 1/8 | (0.991543, 0.991544) | (4.199041, 4.199042) | \(e^{Ts}E_1(Ts)\) | (9.30131, 9.30132) | −31.28058 |
| 15/4 | 1/3000 | (1.554606, 1.554608) | (4.044283, 4.044284) | \(e^{Ts}E_1(Ts)\) | (39.58987, 39.58988) | −0.99202 |

第一行严格小于消元目标的三分之一，第二行小于 23%。第三行给任何满足模型假设的光滑自对偶背景的必要带荷谱隙条件，分割点按数值试选，最后用区间验证固定分割点；无需假定分割全局最优。

## 5. 在真实穿孔邻域上的一致性

固定源 ad85f436e6163e9114f81b4718ff6107db6871c0 中的碰撞谱报告，第 1、2、4、5 节给出原 Serre 族的端点机制与负手征谱收敛。引用的整数相位起泡证明给出每条趋向整数的序列都有一条在原点之外光滑收敛到同一平坦底的规范子序列。其双对偶为 \(P\oplus P^{-1}\)，逆对的和乐为 \(\pm\boldsymbol 1/5\)，荷三全部集中在原点。谱源用点截断试探空间、Kato–Sobolev 质量紧性及 min–max 得到每个固定谱序号的收敛。对角色的奇异值 Lipschitz 常数为 \(2\pi\)（倒格范数），由有限网格可得角色紧集上的一致收敛。端点角色识别和收敛适用于整个穿孔趋近过程。[固定碰撞谱源][collision] · [端点识别及浓缩][bubbling]

特别，端点最小归一化平方能量对联合参数 \(q_a d e\)、16 种自旋、五种非零荷为 \(7/40\)。可由源复算法精确读出。端点与 \(1/8\) 之间的平方能量裕量为 \(1/20\)。假若不存在共同的穿孔邻域，使所有这些第一特征值大于等于 \(1/8\)，则有趋向整数的非整数序列、五表示之一、自旋结构和角色使第一归一化平方能量小于 \(1/8\)。先取固定自旋和表示的子序列及收敛的短线角色，再用端点收敛的子序列。极限能量至少为 \(7/40\)，矛盾。因此存在 \(\varepsilon>0\) 在两侧同时成立。此推论针对每个曲率实际存在的 \(A_t\)，并不需要其曲率一致有界。逐个内点仍为光滑不可约自对偶联络，正手征指标为三。用 (4) 第二行便得开篇结论。这里的估计不依赖实际零点如何落在该邻域之内，故同时约束该邻域中的每个合格实际零点。

整个 0 到 1 的内相位族在短线角色圆上有某个正隙，源文尚无全族数值下界。第三行可作为该谱测量的一个充分条件，即证明隙至少 \(1/3000\) 将足以完成对整族的这一模型内排除。当前结果只使用可核实的近碰撞 \(1/8\) 下界及任意背景的条件式。

## 6. 适用范围及复算

场表为给定 SM 一圈基线、未破缺规范零模以及同一自对偶味块的五个带荷正谱 Dirac 塔。微扰模型取味恒等规范顶角、指定的共同匹配和热积分权。额外非费米子重塔、各表示单独选择的权重、投影非零的独立有限匹配常数以及不同低能场表需要各自的推导。任意曲率判据要求指定度量及五塔谱隙。原书关于同一主联络给出实际规范耦合、希格斯极点质量、三代与镜像、汤川与质子稳定、引力与真空标定的四问仍开放，原书第一性原理验收为 0/4。[《量子计算的几何直觉》§33.9][book] · [《Omega 统一》四问][omega]

在 replay 目录用 Python 3 和 python-flint 0.9.0 执行以下现有复算入口形式。脚本校验所读源文件 SHA-256，复用源碰撞谱复算中的固定角色和有理格隙函数，按群指标重建投影，枚举立方体内二次型重数并对遗漏壳作上界。区间工作采用单线程、192 位。

~~~sh
python3 -B ch39-uniform-collision-gauge-window-on-interior.py
~~~

实际退出码 0，标准错误为空，输出如下。

~~~text
polarization f(T,e_i)=(-1,-1,4,-1)/5; P gives j=1 up to inverse
Actual endpoint charged gap = 7/40
J0 in (-40.581901, -40.581900)
T=2, gap=1/8, method=Jensen
  short integral bound in (0.317624, 0.317625)
  K(T) bound in (5.507009, 5.507010)
  each omitted tail < 1e-15
  |Delta J| bound in (13.50472, 13.50474)
T=3, gap=1/8, method=E1
  short integral bound in (0.991543, 0.991544)
  K(T) bound in (4.199041, 4.199042)
  each omitted tail < 1e-15
  |Delta J| bound in (9.30131, 9.30132)
T=15/4, gap=1/3000, method=E1
  short integral bound in (1.554606, 1.554608)
  K(T) bound in (4.044283, 4.044284)
  each omitted tail < 1e-15
  |Delta J| bound in (39.58987, 39.58988)
Verified: J < -27.07716 (T=2); J < -31.28058 (T=3); J < -0.99202 (gap=1/3000).
~~~

校验的本地输入字节摘要列于脚本的 SOURCES。分析证明给出曲率一致界和存在性邻域，复算验证其全部数值常数及端点有理谱隙。

[collision]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad85f436e6163e9114f81b4718ff6107db6871c0/experiments/ch39-omega-research/replay/ch39-instantonic-collision-twist-spectrum.md
[bubbling]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad85f436e6163e9114f81b4718ff6107db6871c0/experiments/ch39-omega-research/replay/ch39-cyclic-serre-integer-phase-bubbling.md
[boundary]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad85f436e6163e9114f81b4718ff6107db6871c0/experiments/ch39-omega-research/replay/ch39-global-finite-energy-dirac-threshold-window.md
[spin]: https://press.princeton.edu/books/paperback/9780691085425/spin-geometry
[hsu]: https://doi.org/10.4310/jdg/1214435380 "Hess–Schrader–Uhlenbrock, Kato's inequality and the spectral distribution of Laplacians on compact Riemannian manifolds, JDG 15 (1980), 27–37"
[book]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q1-action-and-ew
