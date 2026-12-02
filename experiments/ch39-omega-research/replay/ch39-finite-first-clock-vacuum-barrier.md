# 前 256 周的首钟计数与荷三味联络的绝对能垒

在 \(0<\gamma<256/\alpha\) 内，按重数计的 3375 枚正非平凡 ζ 零点全部避开首钟的整周与半周。离整周不到 \(1/1024\) 周的有八枚。第 2368 枚离整周最近，从下方距第 190 周约 \(0.00004871611617997\) 周。整周两侧的曲率集中使同一味背景族的 \(a_6\) 发散。若共同真空作用含有有效系数一致为正的 \(a_6\) 项，且原作用余项有一致下界，则在任意指定的正紧质量窗内，足够靠近整周的实际背景比任一指定的稳定有限参照能量更高。这个判据仍须给定模型系数和曲率集中界才能逐枚作数值比较。[区间复算][replay] · [整数端曲率][bubble] · [六阶系数][a6]

## 1. 有限计数与两类稳定性

令 \(\theta_s=\arccos(1-s/1734)\)、\(\alpha=(\theta_{724}-\theta_{244})/(2\pi)>0\)、\(u_n=\{\alpha\gamma_n\}\)。高度按整个临界带计重编号。单线程 192 位 Arb 把 \(256/\alpha=3903.09207298188558\ldots\) 严格夹在下表的两个二进有理端点之间。再向两侧各扩一格，四个端点的全带计数 \(N(T)\) 都恰为 3375。扩端严格包住内端，因此内端和真实截点处均无零点纵坐标。[原双钟归一化与有限编号方法][two] · [本次复算][replay]

| 端点 | 分子，公共分母 \(2^{64}\) | \(N(T)\) |
| --- | ---: | ---: |
| 左扩端 | 71999340566421326587889 | 3375 |
| 左端 | 71999340566421326587890 | 3375 |
| 右端 | 71999340566421326587893 | 3375 |
| 右扩端 | 71999340566421326587894 | 3375 |

程序以 \(\mathrm{acb.zeta\_zeros}\) 提议候选，再用分母 \(2^{64}\) 的外向端点构造 3375 个严格正、互不相交且在左端以下的高度盒。每个盒两端的 Hardy \(Z\) 有严格异号，故各盒至少含一枚临界线零点。全带计数与盒数相等，故每盒恰含一枚简单零点且窗口内没有遗漏。该有限推理无须 RH。《OMEGA MATH》的冻结 RH 声明提供全局临界线定位。精确首钟等式需要额外算术输入。[复算][replay] · [《OMEGA MATH》][omega] · [冻结 RH][rh]

各高度盒乘上同一个 \(\alpha\) 区间。程序逐枚认证整数提取以及与该分箱两个端点的严格分离，另逐枚认证与 \(1/2\) 的严格分离。

| \(u_n\) 的箱 | 枚数 | 最外两箱的编号 |
| --- | ---: | --- |
| \([0,1/1024)\) | 5 | 1065, 1199, 1529, 2044, 3050 |
| \([1/1024,1/8)\) | 411 | |
| \([1/8,7/8)\) | 2535 | |
| \([7/8,1023/1024)\) | 421 | |
| \([1023/1024,1)\) | 3 | 1266, 1473, 2368 |

八枚近整周编号按到整数格的距离严格递增为
\[
 2368,\ 2044,\ 1065,\ 1266,\ 3050,\ 1529,\ 1199,\ 1473 .
\]
最小距离严格在 \((0.00004871611617996,0.00004871611618000)\) 周内。第 2316 枚到半整数的距离在 \((0.00041169598279230,0.00041169598279233)\) 周内，严格小于中间箱其余 2534 枚的距离。箱外各枚距半整数至少 \(3/8\) 周。由此 2535 枚远离整周者全部给出稳定味联络，结论也覆盖其余 840 枚。原生单步轨道 \(u v_i\) 的唯一实墙为整周。相邻步轨道 \(u(v_i+v_{i+1})\) 的精确不稳定格为 \(\tfrac12\mathbb Z\)，其中非整半周给严格半稳定的局部自由丛。上述逐枚检查适用于两种轨道。可固定第 2 枚作为有限稳定参照，其 \(u_2\approx0.3788150642867231\) 位于中间箱。[单步判据][single] · [相邻步判据][adjacent] · [复算][replay]

## 2. 绝对能垒及有限比较所需的输入

固定周期一度量 \(G_0=I_4-\boldsymbol1\boldsymbol1^{\mathsf T}/5\) 和原迹归一化。单步轨道在 \(u\to0\bmod1\) 时有
\[
 |F_{A(u)}|^2\,dV_0\rightharpoonup24\pi^2\delta_0 .
\]
相邻步轨道由既有相对扩张和 Donaldson–Uhlenbeck 连续性有同一整周极限。两个复切权的投影同时非零，中心留数与原单步的长二商一致，双对偶为 \(P_1\oplus P_{-1}\)，支在原点的商长度为三。于是以下整周估计覆盖两族各自的每条光滑稳定趋近序列，也覆盖由实际编号给出的序列。[单步集中定理 §§4–6][bubble] · [相邻步规范极限 §2][wall]

记 \(B(u)=\|\nabla_{A(u)}F_{A(u)}\|_2^2\) 和 \(H(u)=a_6(D^+D^-)=B(u)/(1440\pi^2)\)。平坦扭转与自旋标签不改变该值。两手征的正谱配对，三重手征核只改变常数项，所以每个基本或对偶味块的完整两手征 \(a_6=2H\)。对这些最小耦合块取正重数时，各项同号。在共同物理质量算子 \((M/(2\pi))^2D^2\) 上，\(a_6\) 再乘 \((M/(2\pi))^2\)。因此固定正权与 \(M\in I=[M_-,M_+]\subset(0,\infty)\) 给出一致的正因子。对其他作用，下面的 \(\kappa\) 指在同一四维标架与减除处方下，乘无量纲 \(H\) 的有效能量系数。[系数、手征与表示 §§2–3][a6] · [周期一的尺度换算 §3][spectrum]

给任意 \(0<r\le1/5\)，若 \(G_0\) 度量球 \(B_r(0)\) 内能量至少 \(12\pi^2\)，则固定环面上的 Kato–Sobolev 界给
\[
 \int_{B_r(0)}|F|^2dV_0\le4r^2(48\pi^2+\tfrac92 B(u)),
 \qquad
 H(u)\ge \frac{3/r^2-48}{6480}.
\]
由弱收敛开集下界，每个固定 \(r\) 的球能量终将超过 \(12\pi^2\)。先选 \(r\) 再取靠墙首钟，得到 \(H\to+\infty\)。例如对具体有限背景，若 \(B_{1/64}(0)\) 收进至少一半的总曲率能量，则 \(H\ge17/9\)。这个条件可以独立用于八枚中的任一枚。[显式 Sobolev 常数与球能量 §3][heat-law]

在 \(I\) 内比较同一作用的绝对真空能量 \(E(u,d,M)=E_{\rm rest}(u,d,M)+\kappa(u,d,M)H(u)\)。这里 \(d\) 是差钟 Wilson 角。设整周的穿孔邻域内对允许的全部 \(d,M\) 有 \(E_{\rm rest}\ge L\) 和 \(\kappa\ge\kappa_*>0\)。若指定稳定参照的能量为有限 \(E_{\rm ref}\)，取任意裕量 \(b>0\) 与满足下式的 \(r\)：
\[
 \frac{3/r^2-48}{6480}>
 \max\left(0,\frac{E_{\rm ref}+b-L}{\kappa_*}\right),
 \qquad 0<r\le1/5.
\]
同一邻域内，凡球能量已达 \(12\pi^2\) 的背景均有 \(E>E_{\rm ref}+b\)，角和 \(I\) 内标尺可逐枚变化。若每个 \(M\) 都与同一稳定参照背景在同一 \(M\) 上比，可用参照能量在 \(I\) 上的有限上界作 \(E_{\rm ref}\)。结论允许整个原余项非单调。给出有限八枚中的明确能量排序，还需曲率在选定球内的认证下界，或能把该固定 \(r\) 换成可计算首钟距离的集中模。同时需给定 \(L,\kappa_*\) 和参照能量，或原作用统一减除后的可认证直接比较。[球能量判据][heat-law] · [固定两档处方的绝对基线与非零角隙][absolute]

对每个固定能量阈值，可在足够小的整周邻域内选两段 \(0<\operatorname{dist}(u,\mathbb Z)<\delta<1/8\) 的穿孔弧。两族在那里都稳定。若余项下界和系数下界在允许角圆上统一，则两弧上的全部实际编号超过该阈值。有角域限制时，可改取预先允许的正长开角弧 \(J\)，并在其上使用同一估计。原双钟的无条件 Haar 等分布给出双弧乘 \(J\) 的计重自然密度 \(2\delta|J|>0\)。前者相当于 \(|J|=1\)。这给出高能编号集合的正下自然密度，以及严格更高的实际编号序列。有限窗口内的八枚是否超过给定阈值由逐枚曲率和作用数据决定。全体编号的相位精确命中问题仍开放。[公开双钟 Haar][haar] · [已有单步 \(a_6\) 上尾][heat-law]

## 3. 固定正热时与六阶截断

令 \(K_-(u,\sigma,\theta;s)=\operatorname{Tr}e^{-sD^+D^-}\)，其中 \(s>0\) 是周期一算子的热时间，\(\sigma\) 是自旋结构而 \(\theta\) 是独立平坦角色。整数端的两条平坦线分别带 \(\pm\boldsymbol1/5\)。固定序号的负手征本征值收敛到平坦端的移位倒格谱。理由是避点截断给 min–max 上界，统一 Kato–Sobolev 界令低能截面在小球中的 \(L^2\) 质量至多 \(O(r^2)\)，从而点外紧性给下界。自旋和有界变化的平坦角色都可纳入这一比较。半群支配给 \(K_-(s_0/2)\) 的统一界，对 \(s\ge s_0>0\) 可据此统一控制任意高序号尾。于是若 \(\theta\) 同时趋于 \(\theta_*\)，则
\[
 K_-(u,\sigma,\theta;s)\ \longrightarrow\
 2\sum_{\epsilon=\pm1}\sum_{n\in\mathbb Z^4}
 e^{-4\pi^2s\,\|n+\sigma+\theta_*+\epsilon\boldsymbol1/5\|_*^2}.
\]
极限对正热时间的任意紧窗一致。全正 Dirac 平方热迹是 \(2K_-\)。若还计光滑侧的指标零模，则全迹是 \(2K_-+3\)，其极限保留这个加三项。物理短线上的两条平坦线在前两坐标都保有非半整五阶扭转，因而极限塔保持正隙。[谱比较、角色与极限倒格 §§2–4][spectrum] · [相邻步的有限窗 §3][wall]

同理，\(M\in I\) 的正物理热时紧窗对应 \(s>0\) 的共同紧窗，完整热迹和有限窗积分保持有界。固定 \(s>0\) 时，截断中的 \(sH(u)\) 趋于 \(+\infty\)。固定 \(G_0\) 归一化下，其前面两项 \(a_0s^{-2}+a_4\) 有界，\(a_2=0\)。所以精确热迹减去六阶截断后的余量在此极限趋于 \(-\infty\)。数值大的六阶项不能以统一的短时余项估计替代近墙的全迹。把局部 \(a_6\) 以正系数加入作用确实会产生第 2 节的能垒。单独使用完整有限正热时的物质作用则保有有限上界与有限下界。[短时展开与绝对系数 §§3–5][a6] · [完整固有时窗][wall]

公开径向模型的非零绕行物质项也保持有限，尽管其积分涵盖全部正热时。对固定热时，将完整扭转热迹沿整个四维酉角色环面取 Fourier 系数得到各绕行项。逐角色的平坦极限与热迹的统一支配给每个固定绕行系数的极限。扣除零绕行项后，在归一化热时 \(\tau\) 上，每个 \(w\ne0\) 的物质被积项绝对值受 \(C\tau^{-5}\exp[-\pi^2 q_*(w)/\tau]\) 支配，体质量因子至多为一。积分后是 \(6C(\pi^2 q_*(w))^{-4}\)，对四维绕行格可求和。故沿趋近整数且 \(M,d\) 收敛的序列，原非零绕行势有有限端点极限。乘积与 Einstein 标架的 \(M^4,M^{12}\) 因子在 \(I\) 上有界。这也给出该物质项本身的统一下界。零绕行、局部反项与随相位变化的味基线属于共同作用余项，仍需确定其下界及 \(a_6\) 的总符号。全圆径向证书在其给定切片上的结论是非零绕行一圈势的有限半径驻点若存在则为严格极大。引入新的局部正项后，完整作用的径向与角向驻定须另外检验。[全圆径向与非零绕行积分][radial]

## 4. 重放

在本目录运行 Python 3.12.13 与 python-flint 0.9.0。程序输出高度盒的二进分子对摘要。摘要输入为按编号顺序排列的 JSON 数组，每对先左后右，使用紧凑编码和无末尾换行。两种模式均执行严格区间检查。几何集中极限及能量比较由上面的书面推导给出。[Arb 复算程序][replay]

~~~sh
python3 -B ch39-finite-first-clock-vacuum-barrier.py
python3 -B -O ch39-finite-first-clock-vacuum-barrier.py
~~~

高度盒 SHA-256 为 `4ba6611dea33b4dab6bc11e5f89fb1ad6d304e1f5275a0dc1105e9da62931deb`。
两次实际重放均退出 0，标准错误为空，1262 字节的标准输出一致，其 SHA-256 为 `741d15610c55294a8ee9f4207c1bb868d86f6b67af61d67856daa217dbcfe4ad`。

[replay]: ch39-finite-first-clock-vacuum-barrier.py
[two]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[single]: https://github.com/the-omega-institute/trureturing-experiments/blob/d4af2649970d303dd3f77d01b920bafefc036b19/experiments/ch39-omega-research/replay/ch39-cyclic-serre-phase-exception-set.md
[adjacent]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-adjacent-serre-real-phase-separation.md
[wall]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md
[bubble]: https://github.com/the-omega-institute/trureturing-experiments/blob/d4af2649970d303dd3f77d01b920bafefc036b19/experiments/ch39-omega-research/replay/ch39-cyclic-serre-integer-phase-bubbling.md
[a6]: https://github.com/the-omega-institute/trureturing-experiments/blob/d4af2649970d303dd3f77d01b920bafefc036b19/experiments/ch39-omega-research/replay/ch39-selfdual-spectral-heat-sixth-coefficient.md
[spectrum]: https://github.com/the-omega-institute/trureturing-experiments/blob/d4af2649970d303dd3f77d01b920bafefc036b19/experiments/ch39-omega-research/replay/ch39-instantonic-collision-twist-spectrum.md
[heat-law]: https://github.com/the-omega-institute/trureturing-experiments/blob/d4af2649970d303dd3f77d01b920bafefc036b19/experiments/ch39-omega-research/replay/ch39-actual-zero-heat-spectrum-collision-law.md
[absolute]: https://github.com/the-omega-institute/trureturing-experiments/blob/d4af2649970d303dd3f77d01b920bafefc036b19/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-absolute-vacuum-gap.md
[haar]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-actual-zero-native-gauge-threshold-resonance-density.md#haar-面积就是实际编号密度
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
