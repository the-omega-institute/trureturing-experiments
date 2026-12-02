# 两档质量匹配带内实际零点的曲率高尾与能量反序

固定原五步相邻 Serre 族、紧化度量与半径、原五座 Dirac 塔、自旋 \(0011\) 及两档周期标量。对每个有限门槛 \(H\)，联合匹配的实际正 ζ 零点中，满足 \(J(u)>H\) 的编号有正计重自然下密度，其中 \(J(u)=\int_X|F_{A(u)}|^4\,dV\)。可以在同一个稳定紧区间内选到第 \(1665780304\) 枚和一枚曲率矩严格更大的匹配零点。对这样的两枚预先固定背景，若所选基线能量有限，并允许独立的局部 \(F^4,F^6\) 项，则同一正 \(F^6\) 项配合两个不同的 \(F^4\) 系数给出相反的能量差符号。联合匹配沿用固定尺度的有限容差。下文是书面推导与有限复算。[双反射匹配带][band] · [实际编号证书][zeros] · [精确复算][replay]

## 半壁的三个球

写物理内度量为 \(g_X=\ell^2G_0\)，\(G_0=I-\mathbf1\mathbf1^{\mathsf T}/5\)，\(\ell=2\pi/M_{\rm KK}\)。相邻步对 Serre 源文证明，稳定参数趋近 \(u_*=1/2\) 时，HYM 联络的极限余丛平坦，曲率能量测度弱收敛到 \(8\pi^2(\delta_{p_0}+\delta_{p_1}+\delta_{p_{-1}})\)。三点为 \(p_j=j(-4,-3,-2,-1)/5\bmod\mathbb Z^4\)。取 \(|F|^2=-\operatorname{tr}(F_{ab}F^{ab})/2\)。有限格计算给最短非零格向量平方长 \(4/5\)，三个环面距离平方均为 \(2/5\)，两者用 \(G_0\) 计。计算只枚举各坐标在 \([-2,2]\) 的平移。把泡点差坐标折入 \([-2/5,2/5]^4\) 后，漏掉的任何平移有一坐标模至少 \(13/5\)，而 \(G_0\succeq I/5\)。格向量自身对应漏项界 \(9/5\)。[相邻步三泡源证书，第 4 节][bubbles] · [稳定性及 HYM 连续性][family] · [精确复算][replay]

取任意固定 \(0<r<\ell/4\)，三个内蕴球互斥且各为欧氏四球，体积是 \(\pi^2r^4/2\)。球界无极限测度，因此在 \(u\to u_*\) 的稳定参数上，每球能量趋于 \(8\pi^2\)。三次 Cauchy–Schwarz 求和得到
\[
J(u)\ \ge\ \sum_{j=0,1,-1}
 \frac{\bigl(\int_{B_r(p_j)}|F_{A(u)}|^2\,dV\bigr)^2}{\pi^2r^4/2},
\qquad
\liminf_{u\to u_*} J(u)\ \ge\ \frac{384\pi^2}{r^4}.
\]
例如每球保住半单位能量就给 \(J(u)>96\pi^2/r^4\)。先为所需门槛选择 \(r\)，再取充分近的稳定 \(u\)。于是 \(J(u)\to+\infty\)。这里的 \(r^{-4}\) 是测试球的尺度律。把它改写成 \(|u-u_*|\) 的发散速率需要泡端收敛模。固定荷三的 Chern–Weil 恒等式只给 \(E=\int_X|F|^2=24\pi^2\)。它推出 \(J\ge E^2/\operatorname{Vol}X\)，而上式排除了该族内由同一 \(c_2\) 给出的有限上界。再令 \(K_6(u)=\int_X(|F|^2)^3\,dV\)，Cauchy–Schwarz 给 \(K_6(u)\ge J(u)^2/E\)，故任何一枚固定光滑参考也可同时在两阶曲率矩上被严格超过。

## 实际编号的高尾与紧集

令 \(U=\mathbb T\setminus\{0,1/2\}\)，令 \(I=10^{-9}([-93.49,-93.325]\cup[93.325,93.49])\)。公开证书在 \(U\times I\) 上固定 \(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)、\(t=\log(\mu/(1\,\mathrm{TeV}))=26.90320645\) 及原 1 TeV 规范中心。对整个顶初值带 \([0.8573,0.8659]\)，三支逆耦合均大于 \(27.65\)，绝对极差小于 \(0.000465\)，十三项味读数通过千分之一相对容差。这些是同一共同热权截断的结论。[带与物理范围][band]

设 \(\theta_s=\arccos(1-s/1734)\)，两钟频率分子取 \(\alpha=\theta_{724}-\theta_{244}\)、\(\beta=\theta_{724}-\theta_{804}\)；差钟取居中代表。三个 \(e^{i\theta_s}\) 的虚二次根号分别使用 \(196664,496664,535464\)，且三个数及两两乘积均非平方。二倍实部是非整数有理数，故三者均非单位根。按其互异二次角色对任一假设的乘积关系作带号共轭乘积，分别隔离每个相位的非零整数幂，排除关系。因此 \(h\alpha+j\beta\ne0\) 对任意非零整数对成立。《OMEGA MATH》引用的冻结经典 RH 给临界线定位。对固定非零字符应用 Landau 公式和 \(N(T)\sim T\log T/(2\pi)\)，按重数得到 Weyl 等分布。计重高度截断换成编号截断只消去末尾重数块的一部分。给定角盒的命中自然密度等于归一化 Haar 面积。[双钟证明][band] · [OMEGA MATH][omega] · [冻结 RH][rh]

对任意 \(H\)，若要严格超过参考 \(u_0\)，可先把门槛换成 \(\max(H,J(u_0))\)。取 \(r\) 使半质量下界超过门槛，再取足够小的正二进有理数 \(\eta\)，使 \(0<|u-1/2|\le\eta\) 内都超过该门槛。参考第 \(1665780304\) 枚的 \(u_0\) 在 \((0.97213736899854510,0.97213736899854511)\)，差钟严格在负带。整数盒也核对了第 \(2852211511\) 枚在正带。对 \(\eta\le1/32\)，闭区间 \([1/2+\eta/2,1-\eta/2]\subset U\) 同时含参考首钟及右侧闭子带 \([1/2+\eta/2,1/2+\eta]\)。[参考钟盒][zeros] · [整数复算][replay]

| 首钟范围 | 使用的差钟带 | 高尾编号的计重自然下密度 |
| --- | --- | ---: |
| \(0<|u-1/2|\le\eta\) | 两条反射带 | \(6.60\times10^{-10}\eta\) |
| \(\eta/2\le|u-1/2|\le\eta\) | 两条反射带 | \(3.30\times10^{-10}\eta\) |
| \([1/2+\eta/2,1/2+\eta]\) | 参考所在负带 | \(8.25\times10^{-11}\eta\) |

每一行的盒命中有等于表值的自然密度，所以可选任意高的实际编号。最后一行与参考共处同一个连通稳定紧集，甚至可用同一符号的差钟带。固定任意其它稳定匹配参考时，同样可取包含参考的紧集，若它在半壁左侧，则用左侧闭区间实现同一连通分量的选点。用一列趋零的 \(\eta\) 并逐次选更高编号，得到同一差钟带内 \(u_n\to1/2\)、\(J(u_n)\to\infty\) 的实际稳定序列。

门槛每固定一次即可选一个紧集。任意事先固定的稳定紧集上 \(J\) 连续有界。进一步，只计差钟在 \(I\) 的编号，任取 \(0<\delta<1/4\)，门槛超过壁距至少 \(\delta\) 的紧集上的最大 \(J\) 后，高尾计重自然上密度至多 \(4\delta|I|\)。所以全族没有在 \(H\to\infty\) 时仍严格为正的统一下密度。除至多可数个 \(H\) 外，\(J=H\) 的角集合为零测，此时 \(I\) 内高尾的自然密度存在，等于 \(|I|\operatorname{Leb}\{u\in U:J(u)>H\}\)。所用弱收敛与等分布未给出门槛对应的首个新编号或数值起算高度。两枚既有编号之间的 \(J\) 大小仍未测定。

## 固定背景上的作用值

在八维乘积背景，用味规范曲率定义协变实标量 \(S=-\operatorname{tr}(F_{MN}F^{MN})/2\)，指标由八维度量收缩。洛伦兹作用加
\[
-\int d^8x\sqrt{|g_8|}\left(c S^2+\epsilon S^3\right),\qquad \epsilon>0.
\]
以单位荷协变导数中的连接 \(A\) 计量，\([F]=\mathrm{mass}^2\)、\([S]=\mathrm{mass}^4\)，故 \(c\) 无量纲、\([\epsilon]=\mathrm{mass}^{-4}\)。外部及混合味曲率取零，平坦超荷 Wilson 角色曲率也为零。此时 \(S=|F_A|^2\ge0\)。每单位固定外部体积的势增量为 \(cJ+\epsilon K_6\)，具有四维能量密度量纲。若换四维 Einstein 标架，在共同半径上两个候选同乘一个正因子。纯味项在固定 \(A\) 的 Wilson 角变分中恒定。[局部协变项与径向换算][radial6] · [原全圆一圈势输入][radial]

设参考和选出的高曲率匹配点的基线分别为 \(V_{0,a}\) 和 \(V_{0,b}\)，把选定的其它项和共同减除均纳入其中，要求两数有限。令 \(\Delta J=J_b-J_a>0\)，\(\Delta K_6=K_{6,b}-K_{6,a}\)，\(\Delta V_0=V_{0,b}-V_{0,a}\)。先固定一个共同的 \(\epsilon>0\)，再取
\[
 C>\frac{|\Delta V_0+\epsilon\Delta K_6|}{\Delta J}.
\]
两个作用分别用 \(c=+C\) 和 \(c=-C\)，得到严格异号的 \(V_b-V_a\)。每个系数对两枚背景取同一值。对 \(S\ge0\)，恒等式
\[
 cS^2+\epsilon S^3
 = \epsilon S\left(S+\frac{c}{2\epsilon}\right)^2
   -\frac{c^2}{4\epsilon}S
\]
给荷三切片统一下界 \(-c^2 E/(4\epsilon)\)，也可用多项式的有限最小值乘固定体积给纯磁或欧氏切片的下界。若共同基线有下界，两个完整截断也有下界。原固定半径的非零绕行物质势可作这种共同基线。固定质量表下，标量绕行核及热核支配的费米绕行核的绝对积分由常数乘 \(\sum_{w\ne0}q_*(w)^{-4}<\infty\) 统一控制。仅知道任意扩展基线在两点各自有限时，所证的统一下界属于新增项。洛伦兹号差允许含电场的 \(S\) 为负，完整洛伦兹 Hamiltonian 的有界性需要另证。[一圈绕行核及热迹支配][winding]

## 识别范围

原两点的证书隔离了实际零点，并按固定联络的物质二次算子、场表、零标量 VEV 和相同一圈/两圈表示热权推进两圈规范与一圈顶流。上述反序比较沿用这些冻结算子与读数处方。若味 \(SU(2)\) 是独立规范因子、外部标准模型规范扰动与味场分开，则新增项对固定味背景的相对角势恒定，也不直接给可见规范场写入树级二次项。若用含可见曲率的统一迹代替纯味迹，外部场在背景上取零，仍可能在其二次变分中产生混合项。若把味规范场也量子化，新增项会进入其涨落算子和顶角。物理的有质量两圈减除匹配、全相互作用势、八维有效理论的适用曲率范围都需另做计算。冻结 RH 的结论、有限实际编号的计数与角盒、共同热权的物理假设各自承担上述不同输入。\(J\) 是独立选择的局部多迹不变量。具体 Seeley 系数须依赖指定算子及其全部收缩。[实际零点及热权范围][zeros] · [冻结 RH][rh] · [已计算的另一项热系数][heat]

变化味联络时，新增项在规范方程中贡献正比于 \(D_M[(2cS+3\epsilon S^2)F^{MN}]\) 的项。即使原 HYM 联络满足 \(D_MF^{MN}=0\)，空间变化的 \(S\) 仍进入方程。高曲率点的 \(J\) 严格超过参考和恒定 \(S\) 时的最小值，因此该点的 \(S\) 非恒定。存在开集使 \(dS\ne0\) 且 \(2c+6\epsilon S\ne0\)。其中 \(S>0\)，至少一个 Lie 代数分量的非零自对偶二形式与非零 \(dS\) 收缩后仍非零。若共同基线原先在该点对味联络驻定，这个点便失去该驻定性。度量和半径也有各自的变分。两枚背景能否同时驻定、联合 Hessian 是否稳定，以及原微观作用是否允许这些系数及其大小，仍待独立输入。半壁高曲率尾用来选出不同 \(J\) 的冻结背景。将其用在特定有效理论的真空比较还需该理论的曲率控制和共同局部系数。原本固定 \(A\) 的绕行势结论和仅对周期标量的排序有各自的适用范围。[全圆径向界][radial] · [原两档标量的排序][scalar]

## 复算

在公开仓库的复算目录或下载包解压目录运行以下命令。脚本用 Python 标准库重算三个球的有限格距离和体积系数、频率的有限算术前提、两个实际编号的有理角盒、三种密度系数以及反序和下界的有理代数。泡端测度收敛、Arb 零点隔离以及联合匹配采用各自的固定公开证书。[源码][replay]

~~~sh
python3 -B -O ch39-actual-zero-curvature-tail.py
~~~

[replay]: ch39-actual-zero-curvature-tail.py
[bubbles]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-adjacent-step-weierstrass-triple-bubble.md#4-中心商与三点理想极限
[family]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md
[band]: https://github.com/the-omega-institute/trureturing-experiments/blob/54f3906dae3b5b91682c765e925c888fa573b88f/experiments/ch39-omega-research/replay/ch39-extended-stable-compact-density-with-two-physical-zeros.md
[zeros]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[radial6]: https://github.com/the-omega-institute/trureturing-experiments/blob/90d5b7dde836a49a109dc36ae243f27d748f0685/experiments/ch39-omega-research/replay/ch39-positive-sixth-curvature-radial.md
[winding]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[heat]: https://github.com/the-omega-institute/trureturing-experiments/blob/5ed348692fc2ccdc24c483a5b2517d0258cdc26b/experiments/ch39-omega-research/replay/ch39-selfdual-spectral-heat-sixth-coefficient.md
[scalar]: https://github.com/the-omega-institute/trureturing-experiments/blob/68d558e8cad3d8e97b1a40569f488456ced1a68c/experiments/ch39-omega-research/replay/ch39-periodic-scalars-arbitrary-prefix-minimum.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
