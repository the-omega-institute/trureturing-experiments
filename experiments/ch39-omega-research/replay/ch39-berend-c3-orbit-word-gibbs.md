# 十九点壳的反转字空间给出 Gibbs 温比 29/21

在原十九点贝伦德壳上，取七个坐标循环轨道组成的字空间。指定奇反转通道供给耦合，偶反转通道各接受一份完整壳，在微观尺度 \(\tau_0=\lambda^2\) 下计算每源自由能。给每个源总预算 \(\lambda\)，令每个接受端收到相同的荷载。这时整个 Gibbs 势精确化为原十九态势，温比由通道数给出 \(T=29/21\)。恒等式逐点保留带荷矩阵和任意一组实际素数相位。[原十九态作用][c3] · [整数与 Gibbs 复算][replay]

## 壳点与反转计数

设 \(S=\{(x,y,z)\in\mathbb Z_{\ge0}^3:x^2+y^2+z^2=867\}\)，\(C(x,y,z)=(y,z,x)\)，\(X=S/\langle C\rangle\)。六个三循环的代表为 \((1,5,29),(1,29,5),(7,17,23),(7,23,17),(11,11,25),(13,13,23)\)。唯一固定点为 \((17,17,17)\)，所以 \(|X|=7\)。坐标循环在原十九态上的三个特征值 \(1,\omega,\bar\omega\) 的重数为 \((7,6,6)\)。[原壳枚举][shell]

令 \(W=\mathbb R\,e_\varnothing\oplus\mathbb R^{X\times X}\)，选取标准正交字基。反转 \(R\) 固定空字，交换 \(e_{ij}\) 与 \(e_{ji}\)。维数为 50，迹为八，因为空字与七个对角字固定。每个无向非对角对给出 \((e_{ij}+e_{ji})/\sqrt2\) 与 \((e_{ij}-e_{ji})/\sqrt2\) 两条通道，因而偶维数 \(r=1+7+21=29\)，奇维数 \(s=21\)。用 \((I\pm R)/2\) 描述两扇区。预算贴在奇通道的一维投影上，因此重选反对称基向量的符号无效。字空间、空字、奇源和偶接受端的角色均为预定的模型输入。

## 从微观总预算到有效势

记 \(C\) 在十九态上的置换矩阵也为 \(C\)。取固定比例 \(q_p>0\)、\(\sum_p q_p=1\)，定义

\[
B(d,\mathbf z)=(1-e^{2\pi i d})\sum_p q_pz_p,\qquad
H(d,\mathbf z)=\tfrac12(BC+\bar B C^\dagger),\qquad |z_p|=1 .
\]

原单壳哈密顿量为 \(K=\lambda H\)，即原两臂作用的权重为 \(w_p=\lambda q_p\)。每个源 \(b\) 把预算 \(\lambda\) 按非负权 \(P_{ba}\) 分给 \(r\) 个接受端，满足 \(\sum_a P_{ba}=1\)。令列荷载 \(L_a=\sum_b P_{ba}\)。各接受端有独立的十九态因子，在同一个外部 \((d,\mathbf z)\) 下，定义

\[
\mathcal H=\lambda\sum_{a=1}^r L_a H^{(a)},\qquad
Z_H(u)=\tfrac1{19}\operatorname{Tr} e^{-uH}.
\]

各 \(H^{(a)}\) 只作用于自己的张量因子。指数因而分解成张量积，按 \(19^r\) 归一的迹等于这些单壳归一迹的乘积。无需构造该大矩阵。把微观自由能按奇源数 \(s\) 计量，得到

\[
F_{\rm shell}
=-\frac{\lambda^2}{s}\log \operatorname{tr}_{\rm norm} e^{-\mathcal H/\lambda^2}
=-\frac{\lambda^2}{s}\sum_{a=1}^r\log Z_H(L_a/\lambda).
\]

由于 \(\sum_a L_a=s\)，均衡荷载为 \(s/r\)。例如预定 \(P_{ba}=1/r\)。代入即得

\[
F_{\rm shell}=-T\lambda^2\log Z_H(1/(T\lambda)),
\qquad T=r/s.
\]

对于 \(H\) 的完整能谱 \(h_j\)，指数为 \(-s h_j/(r\lambda)\)。等价地，原矩阵 \(K\) 处于有效温度 \(\tau=T\lambda^2\)。全式按 \((d,\mathbf z)\) 逐点相等，包括固定 \(z_p=p^{i\gamma}\) 或先对独立相位取极小。\(d=0\pmod1\) 时两份势均为零。[原温标与相位][c3]

任意有限维 Hermitian \(H\) 下，\(g(u)=\log Z_H(u)\) 的二阶导数是 Gibbs 权下能量的方差。每个有限 \(u\) 的权都严格为正，非标量 \(H\) 因而使 \(g\) 严格凸。Jensen 不等式给出

\[
\frac1r\sum_a g(L_a/\lambda)\ge g(s/(r\lambda)).
\]

对任一个非标量 \(H\)，取等当且仅当所有列荷载为 \(s/r\)。因此对所有 \(H\) 复现等温势时，列和均衡是必要且充分的。列荷载不均时，每源壳自由能在这些方向严格低于均衡值。标量方向单独取等。对这里的 \(C_3\) 壳，\(B\ne0\) 会使三个特征方向的实部能量不全相同。

## 支撑边数和空字检验

简单、正度数的未加权双部双正则图若有源度 \(d_L\) 和接受端度 \(d_R\)，数边得 \(21d_L=29d_R\)。两侧大小互素，而 \(1\le d_L\le29\)、\(1\le d_R\le21\)，故只有 \((29,21)\)，支撑是完整 \(K_{21,29}\) 的 609 条边。每条边给 \(1/29\) 正好均衡荷载。

容许有理权后，在 \([0,s]\) 上用源区间 \([b,b+1]\) 与接受端区间 \([as/r,(a+1)s/r]\)，分别取 \(b=0,\ldots,s-1\) 和 \(a=0,\ldots,r-1\)。定义 \(P_{ba}\) 为两区间的重叠长度。每源和为 1，每列荷载为 \(s/r\)。内部断点互不重合，每个正长度小段对应一条不同支撑边，故共有 \(s+r-1=49\) 条边。任一均衡支撑的连通分量含 \(b'\) 个源和 \(a'\) 个接受端，预算守恒强制 \(rb'=sa'\)。互素性迫使唯一非空分量覆盖全部顶点。因此 49 条边也是有理加权情形的下界。区间交叠仅使用通道编号，额外的几何邻接条件需要独立推导。

删除空字且沿用同一规则时，偶通道为 28，奇通道仍为 21，温比降到 \(4/3\)。这个温比属于公开上限 28 的 483 个候选。原窗口中它和该组其余候选全部失败。逐项复算 \(4/3\) 得绝对角盒 \([8.204012,8.204019]\) 纳周，切时 \(x=6667353/250000\) 给出全顶带、全能窗的 \(\Delta>0.012957287\)。上限 29 的另一个通过温比是 \(29/15\)，本构造未给出对应的奇扇区。[固定窗口的 483 项排除与两条通过支][cap]

## 原势的归一与物理边界

把原物质相对势 \(F_A(d)=[V_A(de)-V_A(0)]/M_{\rm KK}^4\) 也作为每源量。一个实现是在窗内定义总统计背景势为 \(sF_A(d)\)，等价于每源重复一份同样的背景势记账。合计后再除以 \(s\) 给出 \(F_A+F_{\rm shell}\)。若把原物质势总共只记一份后除以 \(s\)，其角曲率会缩为 \(1/s\)，原证书的平衡方程随之改变。

在指定整周平坦壁或充分靠壁的固定稳定味联络上，沿用原五座 Dirac 味塔、七行两档 168 个周期复标量分量、零标量 VEV、自旋 \(0011\)、\(m=10^9\,\mathrm{GeV}\)、\(M_0=2\times10^{16}\,\mathrm{GeV}\)，以及 \(\lambda=m/M_0\)。若壳作为统计环境、原场表与规范流保持匹配，已有证书给出连续相位最优时的绝对角 \(10^9|d_*|\in[6.790266,6.790273]\)，以及共同运行能标 \(\log(\mu/\mathrm{TeV})=26.65036\) 上全顶初值带 \(y_t\in[0.8573,0.8659]\) 的 \(\Delta<0.000385307\)。这里 \(\Delta\) 是三支逆规范耦合的极差。若 29 个接受端或 21 份物质背景被当作实际传播场，须核对它们的表示、质量谱、重数、Wilson 谱及阈值，重新证实原流及边界数据的匹配。径向应用还需要逐半径保持 \(\tau_0(M)=\lambda(M)^2\) 和相同的势归一，并接上原减除、局域项、动能及所需的混合稳定性条件。[原角度、共同能标和径向条件][fixed] · [原全塔规范流][flow]

《OMEGA MATH》引用的冻结 `riemannHypothesis` 给出经典 \(\zeta\) 非平凡零点的临界线定位。联合 Haar 逼近另需双钟与有限素数的混合频率独立性、Landau 公式和 Weyl 判据。原双钟中，任意两枚不同正权素数在非零角的连续相位极小无法同时精确取等。已公开的有限角窗计数使用原差钟及实际零点证书，覆盖固定参考半径上高度 \(110{,}000{,}000\) 内前 \(274{,}477{,}426\) 枚计重零点。这些限制直接适用于本构造复现的壳势。由同一主联络选择字空间、空字、源与接受端、耦合规则和统计温标，匹配动力学阈值并确定实际离散真空，仍是统一问题的输入缺口。[《OMEGA MATH》][omega] · [冻结 RH][rh] · [实际素数的精确限制及 Haar 逼近][phase] · [已证差钟前缀][prefix] · [书中统一问题][book]

## 复算

在复算目录或 ZIP 解包根目录，使用 Python 3.12.13、python-flint 0.9.0。

~~~sh
python3 -B ch39-berend-c3-orbit-word-gibbs.py
~~~

脚本核对原十九点枚举的源码摘要，打印七个轨道和反转计数，以有理数核对预算、双正则度数、稀疏权和两个整数候选总数。用 192 位 Arb 对十九态矩阵指数的归一迹与三特征值公式作独立比较，包括非零角的最优相位和来自同一指定高度的 \(2,3,5\) 素数相位样本。多素数样本以近似高度生成相位，再配测试角，用于验证逐点势恒等式。检验也对故意打破均衡的荷载确认严格 Jensen 差。普通和优化解释器模式下，退出状态均为 0，标准输出 SHA-256 同为 `e4635a52ce8c99967d0da646c2975f37973371d059ca7cae8007ebaedb5d4ed9`。全参数恒等式见上面的张量证明。物理数值复用了上限证书中 \(4/3\) 一项的区间推进，并重跑了 \(29/21\) 的共同能标证书。实际零点结论沿用固定来源的证书。[复算程序][replay] · [下载包][zip] · [4/3 所用复算][cap] · [共同能标复算][fixed]

[replay]: ch39-berend-c3-orbit-word-gibbs.py
[zip]: ../ch39-omega-math-replay.zip
[shell]: ch39-nineteen-lattice-shells.py
[c3]: https://github.com/the-omega-institute/trureturing-experiments/blob/76c281533f4ec7a846c6ea4cba7451985165ab1f/experiments/ch39-omega-research/replay/ch39-berend-c3-all-temperature.md
[cap]: https://github.com/the-omega-institute/trureturing-experiments/blob/bb1c7346640f933f10fadc6e2b84e48ad68ffb8c/experiments/ch39-omega-research/replay/ch39-berend-c3-minimum-count-temperature.md
[fixed]: https://github.com/the-omega-institute/trureturing-experiments/blob/a62b179eb5f4785ec5281399e74491355e9fdb67/experiments/ch39-omega-research/replay/ch39-c3-neutral-magnetic-radion.md
[flow]: https://github.com/the-omega-institute/trureturing-experiments/blob/aa1a44a261a03d7a1f4bc69c641b98c858a51489/experiments/ch39-omega-research/replay/ch39-c5-wall-angle-all-scale.md
[phase]: https://github.com/the-omega-institute/trureturing-experiments/blob/76c281533f4ec7a846c6ea4cba7451985165ab1f/experiments/ch39-omega-research/replay/ch39-c3-actual-zero-prime-phase-exclusion.md
[prefix]: https://github.com/the-omega-institute/trureturing-experiments/blob/9a8f6ce67b6129204c787cf702862a5dc3c51f53/experiments/ch39-omega-research/replay/ch39-signed-wilson-zero-prefix.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[book]: https://github.com/the-omega-institute/trureturing-books/blob/de8d3946cfab91e5d5daf183bd9fee05f9372d5e/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
