# 无正质量隙时，两条 TT 读数能保证多少零质量权？

固定镜面、横向动量和守恒源归一化，在二维横向无迹（TT）源空间上以 \(I\) 表示恒等算子。沿用公开的两探针滤波。令 \(G(w)=\gamma E(-1+\gamma w)\)，\(L\) 为 \(G\) 在 \(\pm3i\) 处的仿射插值，\(H=(G-L)/(w^2+9)\)。假设原转移测度 \(\nu\) 有限、半正定，接触项至多仿射，并且 \(u>0\) 的谱推到 \(x=(1-u)/(\gamma u)\) 后支撑在 \([0,\infty)\)。这是第四问中需要另证的谱支撑条件。扣除接触项和 \(u=0\) 的常数后，\(H(w)=\int d\rho(x)/(x+w)\)。取 \(R_s=\operatorname{Re}[-isH(-is)]\)，\(s=1,2\)。则
\[
K=\rho(\{0\}),\qquad dM(x)=\frac{d\rho(x)}{1+x^2}\quad(x>0),\qquad
Z=M((0,\infty)),\quad R_1=K+Z,\quad
D=R_2-R_1=\int_{(0,\infty)} r(x)dM(x),
\qquad r(x)=\frac{3x^2}{4+x^2}.
\]
[原探针与滤波][filter] · [正质量隙结果][gap]

## 固定正质量权时的最小矩（书面推导）

独立给定一个非负、右连续的非减函数 \(F\)，令 \(F(0+)=0\)。要求对每个 \(t>0\) 有 \(M((0,t])\preceq F(t)I\)。对单位偏振 \(v\)，写 \(\mu=v^*Mv\)、\(z=v^*Zv\)、\(d=v^*Dv\)。由 \(r(x)=\int_0^x r'(t)dt\) 和 Tonelli 定理，
\[
d=\int_0^\infty r'(t)\,[z-\mu((0,t])]dt
 \ \ge\ \Phi(z):=\int_0^\infty r'(t)[z-F(t)]_+\,dt.
\]
记 \(T(q)=\inf\{x>0:F(x)\ge q\}\)，空集的下确界为无穷。在 \(0<q<z\) 上应用同一分层积分，得
\[
\Phi(z)=\int_0^z r(T(q))\,dq.
\]
端点取值不影响积分。若 \(F(A)\ge z\) 对某个有限 \(A\) 成立，分布函数 \(F_z(t)=\min(F(t),z)\) 给出紧支撑的取等测度。因为 \(r'(t)>0\) 对每个 \(t>0\) 成立，取等要求 \(\mu((0,t])=F_z(t)\) 几乎处处。两个分布函数右连续，故对所有 \(t>0\) 相等。任意偏振的取等标量谱可乘以 \(vv^*\) 嵌入矩阵谱。证明逐偏振成立，允许一般谱矩阵互不对易。

有限原转移测度的条件可以直接核对。取 \(u(x)=(1+\gamma x)^{-1}\)，把 \(u(x)(x^2+9)(1+x^2)dM(x)\) 推到 \(u\in(0,1)\)，并在 \(u=1\) 放置 \(9K\)。这是上述滤波关系的逆。每个固定 \(\gamma>0\) 下，正质量因子与 \(1+x^3\) 在 \(x\ge0\) 上上下相差有限正倍数。因此紧支撑的取等测度总能实现。一般地，可实现总权 \(z\) 的充要条件是 \(F_z(\infty)=z\) 且 \(dF_z\) 有限三阶矩。必要性来自任一可行测度的尾部不小于 \(z-F_z(t)\)，对 \(3t^2\) 再用一次分层积分。充分性由取等测度直接给出。这个条件处理 \(z=\lim_{t\to\infty}F(t)\) 时可能出现的无界支撑。

## 双偏振的锐误差阈值（书面推导）

对树级目标 \(G(w)=20I/w\)，两条滤波实读数的目标均为 \(bI\)，其中 \(b=20/9\)。一般取 \(b>0\)，并令 \(F(\infty)\ge b\)。\(\Phi\) 在 \([0,b]\) 上连续，且严格递增，因为 \(F(0+)=0\) 并且 \(r\) 严格递增。定义 \(z_*\in(0,b)\) 和 \(\varepsilon_*\) 为
\[
z_*+\tfrac12\Phi(z_*)=b,\qquad
\varepsilon_*=\tfrac12\Phi(z_*)=b-z_* .
\]
根唯一。若 \(0\le\varepsilon\le\varepsilon_*\)，置 \(z_\varepsilon=\Phi^{-1}(2\varepsilon)\)，逆函数只需取到 \(z_*\)。从两条闭误差盒 \(\|R_s-bI\|_{\rm op}\le\varepsilon\) 得 \(R_1\succeq(b-\varepsilon)I\) 与 \(0\preceq D\preceq2\varepsilon I\)。应用最小矩公式到每个 \(v\) 得到
\[
9K\succeq9(b-\varepsilon-z_\varepsilon)I.
\]
当 \(\varepsilon\ge\varepsilon_*\) 时，锐的统一下界为 \(9K\succeq0\)。所以这两条误差盒强制秩二，当且仅当 \(\varepsilon<\varepsilon_*\)。

取任意秩一正交投影 \(Q\)。把 \(\delta=\min(\varepsilon,\varepsilon_*)\)、\(z=\Phi^{-1}(2\delta)\) 代入，令
\[
dM=dF_z\,Q,\qquad K=b(I-Q)+(b-\delta-z)Q.
\]
取等谱有限，因为 \(z\le z_*<b\le F(\infty)\)。它给出 \(R_1=bI-\delta Q\) 与 \(R_2=bI+\delta Q\)，且 \(9K\) 的最小本征值达到下界。临界点只有 \(I-Q\) 方向保留零质量权。令两个偏振共用这个标量谱，会在同一个临界点得到 \(K=0\)。正质量谱在 \(Q\) 上确实连续延伸到零的例子见下节。若 \(F(\infty)<b\)，仍可直接使用一个精确的临界判法。在 \(0\le\varepsilon<b\) 时，误差盒容许缺少一个零质量偏振，当且仅当 \(z=b-\varepsilon\) 可实现且 \(\Phi(z)\le2\varepsilon\)。必要性由该偏振的总权至少为 \(z\)，以及截断取等分布降低总权和矩得到。充分性在该偏振取 \(dF_z\)、令其零质量权为零，另一偏振保留 \(b\) 即得。若 \(\varepsilon\ge b\)，零谱已落入闭误差盒。

## 幂律与归一化连续见证（精确算式和有理复算）

取 \(F(t)=Ct^p\)，\(C,p>0\)，令 \(a=(z/C)^{1/p}\)。最小矩为
\[
\Phi(z)=Cp\int_0^a r(x)x^{p-1}dx.
\]
当 \(p=1,2\) 时，分别是 \(C[3a-6\arctan(a/2)]\) 与 \(C[3a^2-12\log(1+a^2/4)]\)。在 \(z\downarrow0\) 时，\(\Phi(z)\sim 3p\,C^{-2/p}z^{1+2/p}/[4(p+2)]\)。这给出了小误差下的幂次损失。对包络 \(F(t)=Cr(t)^q\)，\(C,q>0\)，改用 \(y=r(x)\) 即得
\[
\Phi(z)=\frac{q}{q+1}C^{-1/q}z^{1+1/q}
\qquad (0\le z<C3^q).
\]
例如 \(q=1\) 时，\(z_\varepsilon=2\sqrt{C\varepsilon}\)，\(z_*=2(\sqrt{C(C+b)}-C)\)。

以下三例都使用原树级归一化 \(b=20/9\)。对两种 \(x^p\) 包络，在构造前指定临界填充端点为 \(a=1\)，因此 \(C=b/(1+J_p/2)\)，其中 \(J_1=3-6\arctan(1/2)\) 与 \(J_2=3-12\log(5/4)\)。临界绝对误差 \(bJ_p/(2+J_p)\) 分别在 \((0.21851828,0.21851829)\) 和 \((0.30839208,0.30839209)\) 内。对于 \(F=Cr\)，也指定 \(a=1\)，于是 \(C=2000/621\)。得到
\[
 z_*=\frac{400}{207},\qquad \varepsilon_*=\frac{20}{69},\qquad
 R_1|_{\operatorname{ran}Q}=\frac{400}{207},\qquad
 R_2|_{\operatorname{ran}Q}=\frac{520}{207}.
\]
相对读数误差为 \(3/23\)。对同一个 \(F=Cr\)，在 \(a=1/2\) 时有 \(z=2000/3519\)，\(\varepsilon=500/19941\)，且 \(9K\) 最小本征值为 \(97440/6647\)。这些临界或次临界方向的正质量权都有一个对 \(0<x<a\) 严格正的连续密度，即 \(C\)、\(2Cx\) 或 \(Cr'(x)\)，并且没有正质量原子。允许任意复偏振 \(Q=vv^*\)，例如 \(v=(3/5,4i/5)\)。

取原实例的 \(\gamma=3/10\)，在固定横向动量模 \(M_0\) 的平直 Stieltjes 实现中，可用 \(m^2=\gamma M_0^2x\) 标记谱。上列 \(a=1\) 的连续谱覆盖 \(0<m^2\le 3M_0^2/10\)，对应 \(10/13\le u<1\) 的正转移权。固定非零横向动量处的能量可仍满足 \(\mathcal E\ge M_0\)。每个例子的连续原转移权沿活跃偏振至多为 \(20z\)，由 \(u(x)\le1\)、\(x^2+9\le10\) 与 \(1+x^2\le2\) 直接得到。\(C\)、幂次、谱形及参考归一化都是模型输入。 [原平直归一化与频率][finite]

## 阈值原子与已有判法

沿正实 \(w\downarrow0\)，\(wH(w)\to K\)，因为对 \(x>0\)，\(0\le w/(x+w)\le1\) 且逐点趋于零。因而 \(wG(w)\to9K=\nu(\{1\})\)，它给出零质量阈值的原子系数。上述连续谱给 Stieltjes 变换在 \(-a<w<0\) 上非零的上下边界跳跃，跳跃为 \(-2\pi i\) 乘以该点对应的 \(\rho\) 密度。每个零点邻域都包含这样的跃变。即使 \(K\) 满秩，与物理谱变换上下两侧均一致的单值解析延拓，无法在零附近把它写成孤立极点与全邻域解析余项之和。

逐个截点也可用 \(z\le F(t)+d/r(t)\)，因为超过 \(t\) 的质量至少以 \(r(t)\) 计入矩。若 \(F=Cr\) 且 \(0<d<9C/2\)，优化这个单截点界只得到 \(2\sqrt{Cd}\)，分层积分则给出 \(\sqrt{2Cd}\)。

当 \(F\) 在 \(g\) 处从零跳到至少 \(b\) 时，\(\Phi(z)=r(g)z\) 对 \(z\le b\) 成立，恢复正质量隙半径 \(br(g)/(2+r(g))\)。例如 \(g=1\) 时为 \(20/39\)。没有独立包络时，固定任意 \(a>0\)，在一个偏振上取 \((z/a)\,dx\) 支撑于 \((0,a]\)，令 \(\bar r=a^{-1}\int_0^a r(x)dx\) 和 \(z=b/(1+\bar r/2)\)。该偏振没有阈值原子，却有 \(R_1=b-z\bar r/2\)、\(R_2=b+z\bar r/2\)。误差随 \(a\downarrow0\) 趋零，并且每个谱都是无隙连续谱。两个实读数精确饱和时 \(D=0\)，核的严格正性迫使 \(M=0\)，这与包络无关。 [正质量隙与精确饱和][gap]

此前七点反例在相同数据上匹配六个非实探针和一个静态探针，所取数据有 \(D\succ0\)。附录 H 的 Cauchy–Schwarz 锐估计控制非实域函数余项，并配合虚读数表征非实域局部一致收敛。小正质量权集中到零时也能产生这种收敛，故有限精度的阈值原子下界需要额外谱输入。第十章的三半径例用不同的外场 Laplace 读数研究端点权的上界。这里的阈值针对同一对滤波实读数的算子范数误差，取等谱只需满足这两条实约束。 [七点反例][finite] · [非实域余项估计][filter] · [三半径与端点上界][radial]

本结果在固定 TT 源空间判定 \(\nu(\{1\})\) 的秩和最小权。第四问仍需从共同的雷吉–贝伦德球壳作用量建立正转移测度、无负质量谱、独立且随缩放一致的 \(F\) 及足够精确的两条 TT 读数。洛伦兹协变、三引力子顶点、绝对牛顿常数与辐射稳定的暗能量各需进一步推导。 [第四问][q4]

## 复算

用 Python 3 标准库运行。证书从原转移核分别计算 \(\operatorname{Im}G(-is)\) 和扣除项 \(\operatorname{Im}L(-is)\)，检查读数，与分层积分所得最小矩交叉核对，并给出小数值的有理区间。一般结论的证据是上面的书面证明，脚本复核给出的具体实例。 [复算程序][script] · [输出][certificate]

~~~sh
python3 -B ch39-tt-soft-weight-atom.py | diff - ch39-tt-soft-weight-atom.json
~~~

[gap]: https://github.com/the-omega-institute/trureturing-experiments/blob/4b107483009c8f659db6aa77299639f6d3f7505f/experiments/ch39-omega-research/replay/ch39-tt-mass-gap-probes.md
[filter]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/omega-unification/zh/appendix-h-regge-edge-norm.md#ou-regge-tt-nonreal-bound
[finite]: https://github.com/the-omega-institute/trureturing-experiments/blob/3fe22eea6099225a20ea2fc370eff51c66c4ae90/experiments/ch39-omega-research/replay/ch39-seven-frequency-gravity-spectra.md
[radial]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/omega-unification/zh/appendix-a-regge-stability.md#ou-regge-massless-christoffel
[q4]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q4-lorentzian-gravity-and-dark-energy
[script]: ch39-tt-soft-weight-atom.py
[certificate]: ch39-tt-soft-weight-atom.json
