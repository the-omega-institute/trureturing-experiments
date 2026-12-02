# 原双钟的十九点迹最优相位与实际黎曼零点

原双钟取 \(d=\beta\gamma/(2\pi)\bmod1\)，以 \((-1/2,1/2)\) 中的代表表示。设 \(d\ne0\)。完整十九点 \(C_3\) 迹在每个正温度的连续相位最优值，要求所有正权素数都取
\[
z_*(d)=\exp[-i(\pi d+\operatorname{sgn}(d)\pi/2)].
\]
只要正权集合含两个不同素数，实际读数 \(z_p=p^{i\gamma}\) 在任意 \(\gamma>0\) 都无法精确达到这个最优值。所有正 ζ 零点纵坐标都在这一结论的范围内。每个固定正宽度的相位邻域仍可以被实际零点以正自然密度命中。前一结论来自混合整数频率，后一结论用冻结 RH 和联合 Haar 定理。[原十九点模型][c3] · [双钟、素数和实际零点][haar]

## 十九点迹的唯一取等条件

记 \(W=(1-e^{2\pi i d})\sum_p w_p z_p\)，其中 \(w_p>0\)、\(|z_p|=1\)，且 \(K=(WP+\bar W P^\dagger)/2\)。置换 \(P(x,y,z)=(y,z,x)\) 在 \(x^2+y^2+z^2=867\) 的非负整数壳上有一个固定点 \((17,17,17)\) 及六个三循环，故三种特征值 \(1,\omega,\bar\omega\) 的重数为 \(7,6,6\)。

设 \(k=|W|/\tau>0\) 和 \(\psi=\arg(-W)\)。将每个指数权用 \(e^{k\cos\psi}\) 的 Fourier 级数展开，有
\[
\operatorname{tr}e^{-K/\tau}
=19I_0(k)+2\sum_{n\ge1}\bigl(7+12\cos(2\pi n/3)\bigr)I_n(k)\cos(n\psi).
\]
系数中的整数为 \(19\) 或 \(1\)，且 \(I_n(k)>0\)。第一谐波迫使固定 \(k\) 的取等相位为 \(\psi=0\bmod2\pi\)。此时迹是 \(7e^k+12e^{-k/2}\)，对 \(k\ge0\) 严格增加，包含 \(W=0\) 的比较。三角不等式给出 \(|W|\le |1-e^{2\pi i d}|\sum_p w_p\)，且正权下取等要求全部 \(z_p\) 同相。再要求 \(W<0\) 为实数，代入 \(1-e^{2\pi i d}=-2i e^{\pi i d}\sin(\pi d)\) 就得到唯一的 \(z_*(d)\)。固定其他变量时，这也是归一化壳自由能 \(-\tau\log(\operatorname{tr}e^{-K/\tau}/19)\) 的唯一相位极小。给定正权的一枚素数同样适用。\(d=0\bmod1\) 时 \(W=0\)，所有相位等能。[原迹推导][c3] · [壳的整数枚举][shell]

## 两枚素数无法同时精确取等

设 \(\theta_s=\arccos(1-s/1734)\)，\(\alpha=\theta_{724}-\theta_{244}\)，\(\beta=\theta_{724}-\theta_{804}\)。混合整数频率
\[
h\alpha+j\beta+\log R,\qquad R=\prod_p p^{\ell_p}
\]
仅在 \((h,j,\ell)=(0,0,0)\) 时为零。核对这一步时，三个 \(\xi_s=e^{i\theta_s}\) 依次属于虚二次域 \(\mathbb Q(\sqrt{-196664})\)、\(\mathbb Q(\sqrt{-496664})\)、\(\mathbb Q(\sqrt{-535464})\)。每对根号内整数的正数部分乘积均非平方，故三域的符号特征互异。各 \(\xi_s+\xi_s^{-1}\) 是非整数有理数，因而 \(\xi_s\) 均为无限阶。把任一乘积关系的所有 Galois 共轭按其中一个符号特征加权取乘积，特征正交给出相应 \(\xi_s\) 的 \(|G|\) 倍指数次幂等于 \(1\)。故三个指数全零。这证明纯弧情形，因为弧的指数为 \((-h,h+j,-j)\)。若 \(R=1\)，唯一分解先给出 \(\ell=0\)。若 \(R\ne1\)，频率为零会使 \(R^i=\exp(i\log R)=\xi_{244}^{h}\xi_{724}^{-h-j}\xi_{804}^{j}\)。右边代数，左边按 Gelfond–Schneider 定理超越。定理覆盖代数底数 \(R\ne0,1\)、代数无理指数 \(i\) 的任一幂值，故覆盖此处指定的实对数分支。[原弧差证明][arcs] · [混合频率][haar] · [Gelfond–Schneider 定理][gs]

写 \(L_p=2\log p+\beta\) 及 \(d=\beta\gamma/(2\pi)-k\)，其中 \(k\in\mathbb Z\)，\(s=\operatorname{sgn}d\)。精确取等要求
\[
L_p\gamma/\pi=4a+2k-s,\qquad a\in\mathbb Z.
\]
故 \(L_p\gamma/\pi\) 是奇整数，且模 \(4\) 必须等于 \(2k-s\)。设 \(p\ne q\) 同时取等。则存在非零奇整数 \(m,n\) 使 \(mL_p=nL_q\)，相应字符指标 \((0,m-n,2m,-2n)\) 非零，矛盾。实际上任意非零整数的这类比值均被排除，故 \(L_p/L_q\) 无理。奇数条件只用于生成必要候选。单素数仍需逐候选核对 \(d\) 的符号、整数提升、模 \(4\) 和全临界带计数，任意高度是否有精确命中的零点仍开放。三枚未旋转的不同素数若相位相同，则以 \(p,q,r\) 为例，\(\gamma\log(p/q)\) 和 \(\gamma\log(p/r)\) 同为非零整数倍 \(2\pi\)。消去 \(\gamma\) 会给出 \((p/q)^m=(p/r)^n\)，唯一分解迫使 \(m=n=0\)。这一三素数同相排除独立于双钟和 RH。

预选各素数的旋转 \(z_p\mapsto e^{2\pi i r_p}z_p\)，并取 \(d=d_0+\beta\gamma/(2\pi)-k\) 时，取等右端改为 \(4a+2k-s-4r_p-2d_0\)。每个 \(r_p\) 及 \(d_0\) 为有理周数时，右端属于有理数。它若为零，单条等式已因 \(L_p\ne0\) 和 \(\gamma>0\) 不成立。两条右端同为零也属于这一情形，不能通过取比来处理。两条均非零时则由 \(L_p/L_q\) 无理排除。若允许任意实旋转，可以对给定 \(\gamma>0\) 和非零 \(d\) 分别令 \(2\pi r_p=\arg z_*(d)-\gamma\log p\bmod2\pi\)，同时配出取等。\(d=0\bmod1\) 的迹退化是另一情形，在此无需相位约束。半周接缝的两侧代表给出同一 \(z_*=-1\)，也可用任一代表保留取等的整数条件。

## 实际零点的正密度逼近

用 \(\gamma_n\) 按高度和重数计正非平凡 ζ 零点。《OMEGA MATH》所引冻结声明 `riemannHypothesis` 给出其临界线位置。对每个固定非平凡字符，以 \(x=e^{|\lambda|}\) 在 Landau 公式中代入，临界线给出 \(x^\rho/\sqrt{x}=e^{i|\lambda|\gamma_n}\)。主项至多 \(O_x(T)\)，除以 \(N(T)\sim T\log T/(2\pi)\) 后趋零。由上述频率非零和 Weyl 判据，首钟、差钟及任意有限素数相位按乘积 Haar 等分布。[《OMEGA MATH》][omega] · [冻结经典 RH][rh] · [Landau 公式 (1.1)][ford] · [逐字符推导][haar]

取任意正长的固定首钟区间 \(I_u\)，及完全位于一个非零符号支的正长固定差钟区间 \(I_d\)。预先给定 \(0<\varepsilon_p<\pi\)。要求 \((u,d)\in I_u\times I_d\) 且每个 \(z_p\) 与 \(z_*(d)\) 的圆周角距小于 \(\varepsilon_p\)。这一区域的边界 Haar 零测，由各圆弧的条件长度可知，按重数的实际命中自然密度恰为
\[
|I_u|\,|I_d|\prod_p\frac{\varepsilon_p}{\pi}>0 .
\]
因此任何这类固定正容差都有任意高编号的实际零点。这个密度公式给出极限，首个命中高度及闭窗的具体编号仍须有效计数。在给定物理输入且容差严格的局部模型中，连续相位的逼近可与稳定首钟、原角窗同时施加。[原固定背景角与径向构造][radion]

## 高度 \(1000\) 内的有向复算

选 \(p=2,q=3\)，原双钟和零相位旋转。令 \(E_p(\gamma)\) 为 \(z_p\) 与 \(z_*(d)\) 的圆周角距，单位为弧度。由模 \(4\) 残差松弛到奇整数，
\[
E_p(\gamma)\ge\tfrac12\operatorname{dist}(L_p\gamma,\pi+2\pi\mathbb Z).
\]
在 \(0<\gamma\le1000\)，两条斜率均为正。取从首个正奇倍到首个高于 \(1000\) 的候选高度 \(m\pi/L_p\)，分别得到 \(213\)、\(342\) 项，覆盖每个高度可能用到的最近奇倍。枚举交叉间距，唯一最近的奇数对是 \((233,375)\)，间距在 \((0.0010812670978,0.0010812670982)\)，其余各对严格大于 \(0.0109\)。若 \(a,b\) 为相应最近候选，三角不等式给出
\[
|a-b|\le 2\max(E_2,E_3)(1/L_2+1/L_3).
\]
故在该窗口的每个非零角上 \(\max(E_2,E_3)>0.00044369\) 弧度。

全临界带的计重端点为 \(N(1)=0\)、\(N(1000)=649\)。复算使用 649 个候选高度，各向外取到分母 \(2^{64}\) 的二进端点，每盒独立核对 Hardy \(Z\) 两端严格异号，盒两两分离且在 \((1,1000)\) 内。全带计数与这 649 个异号盒逐一对应，给出前 649 个正高度的完整简单零点列表。随后将每个高度盒传播到差钟、正确的符号支及相位角距。该有限过程独立于 RH。以下各界均为严格区间。[Arb 全带计重接口][arb] · [复算程序][script]

| 第 322 枚实际零点 | 区间 |
| --- | --- |
| 高度 \(\gamma_{322}\) | \((573.61461052675812,573.61461052675814)\) |
| \(d\)（周） | \((-0.08291789103009,-0.08291789103007)\) |
| \(E_2\)（弧度） | \((0.07261490180657,0.07261490180658)\) |
| \(E_3\)（弧度） | \((0.03023880220331,0.03023880220332)\) |

其他 648 枚均有 \(\max(E_2,E_3)>0.111\) 弧度，因此第 322 枚唯一取得这个有限样本的最小最大误差。用 Python 3.12.13、python-flint 0.9.0、单线程 192 位 Arb，在复算目录或 ZIP 解包根目录运行下列命令。两次标准错误均为空，标准输出逐字节相同，SHA-256 为 `ef7f313da8892afe143d8f8777a979af8817567fbe20fc2f9cba978be98cc419`。

~~~sh
python3 -B ch39-c3-actual-zero-prime-phase-exclusion.py
python3 -B -O ch39-c3-actual-zero-prime-phase-exclusion.py
~~~

## 适用范围

这项书面论证解决了原固定背景径向构造中两个或更多不同正权素数精确达到十九点连续相位极小的子问题。完整迹、共同置换、两条等幅反号臂、正权、正温和原差钟属于这一模型的输入。实际离散前缀的能量最小者、受约束的其他驻点、完整作用下的真空与严格规范交汇需要各自的判据。注意高度 \(1000\) 只用于有限算术误差，未被用作物理小角窗的命中高度。冻结 RH 负责全局临界线，有限计数负责逐号归属，模型自由能负责相位取等；三者在这里给出的命题各有对应证明。[原径向构造及开放边界][radion] · [统一问题地图][roadmap]

[c3]: ch39-berend-c3-all-temperature.md
[shell]: ch39-nineteen-lattice-shells.py
[arcs]: ch39-six-magnetic-box-frequency.md#闭盒与频率的算术条件
[haar]: ch39-two-clocks-prime-phases.md
[gs]: https://mathworld.wolfram.com/GelfondsTheorem.html
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[ford]: https://arxiv.org/pdf/math/0405459v2
[arb]: https://flintlib.org/doc/arb.html#c.arb_zeta_nzeros
[script]: ch39-c3-actual-zero-prime-phase-exclusion.py
[radion]: ch39-c3-neutral-magnetic-radion.md
[roadmap]: ../README.md#统一问题研究图谱
