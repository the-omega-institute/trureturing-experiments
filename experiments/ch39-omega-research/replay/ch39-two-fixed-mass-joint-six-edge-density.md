# 固定两档质量下规范与六边十三项味读数的实际 ζ 零点密度

固定自旋 \(0011\)、原五座 Dirac 味塔、短线 \(b=d(0,0,1,-1)\) 与 \(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)。采用两档周期复标量场表。重档 \(10^9\,\mathrm{GeV}\) 的五个表示 \((6Y,\dim r_2,\dim r_3)=(1,2,3),(-4,1,3),(2,1,3),(-3,2,1),(6,1,1)\) 分别取 \(10,9,9,15,9\) 份。零体质量档取前两个表示各 \(2,1\) 份。用未破缺、零标量 VEV 的共同热权流，固定 \(\mu_0=1\,\mathrm{TeV}\) 和 \(g(\mu_0)=(0.467453,0.63811,1.0583)\)。置 \(t=\log(\mu/\mu_0)\)，\(A_i=4\pi/g_i^2\)，\(\Delta=\max_i A_i-\min_i A_i\)。[纯规范与中心顶全塔证书][split] · [两档场表及全顶流][flow]

按解析重数顺序枚举正非平凡 ζ 零点的纵坐标 \(\gamma_n\)。原首钟 \(u_n=\{(\theta_{724}-\theta_{244})\gamma_n/(2\pi)\}\)，原差钟 \(d_n\) 是 \((\theta_{724}-\theta_{804})\gamma_n/(2\pi)\) 在 \([-1/2,1/2)\) 中的代表，\(\theta_s=\arccos(1-s/1734)\)。每枚零点使用自己的 \(u_n,d_n\)。在 \(u_n\in U=(\mathbb R/\mathbb Z)\setminus\{0,1/2\}\) 时取该首钟给定的稳定相邻步味联络 \(A(u_n)\)。[稳定域][stability] · [原双钟与 Omega Math][omega]

## 联合下密度与固定能标

下表每行取所列正 \(s=10^9d\) 闭段及其负反射。每个首钟稳定且差钟落入该行的实际编号，在给定的 \(\mu=\mu_0e^t\) 同时满足三支逆耦合为正、\(\Delta<0.001\)，以及十三个六边味读数分别处于参考值的千分之一相对容差内。含中心顶指 \(y_t(\mu_0)=0.8616\)。全顶带一行对每个 \(y_t(\mu_0)\in[0.8573,0.8659]\) 都成立，固定同一枚零点、同一个联络和同一个尺度。表中密度是该行认证编号集合的计重自然密度，也是该固定尺度联合达标集合的自然下密度下界。[原六个充分角段][split] · [六边十三项证书][flavor] · [全顶带区间复算][replay]

| 规范流 | 正 \(s\) 闭段 | 固定 \(t\) | 正负两段的认证密度 |
| --- | --- | ---: | ---: |
| 纯规范 | \([2.086,2.088]\) | \(26.62827\) | \(4\times10^{-12}\) |
| 纯规范 | \([7.186,7.191]\) | \(26.65750\) | \(1\times10^{-11}\) |
| 纯规范 | \([91.85,91.93]\) | \(26.90535\) | \(1.6\times10^{-10}\) |
| 含中心顶 | \([2.234,2.237]\) | \(26.62457\) | \(6\times10^{-12}\) |
| 含中心顶 | \([6.822,6.828]\) | \(26.65081\) | \(1.2\times10^{-11}\) |
| 含中心顶 | \([93.38,93.45]\) | \(26.90321\) | \(1.4\times10^{-10}\) |
| 全顶带 | \([93.38,93.45]\) | \(26.90320645\) | \(1.4\times10^{-10}\) |

纯规范三行的认证条带两两不相交，故“在三个预设尺度中至少一个联合达标”的自然下密度至少 \(1.74\times10^{-10}\)。含中心顶三行也两两不相交，相应下界为 \(1.58\times10^{-10}\)。对全顶带，存在一个预设尺度 \(\mu\in(482963273787050,482963273787051)\,\mathrm{GeV}\)，使“在这个尺度对整个顶带联合达标”的自然下密度至少 \(1.4\times10^{-10}\)。每行的尺度在选零点前固定。三尺度结论允许不同编号命中不同的预设尺度。全部匹配事件的密度还取决于认证角段以外的行为。

## 实际零点计数

令 \(\alpha=\theta_{724}-\theta_{244}\)，\(\beta=\theta_{724}-\theta_{804}\)。原双钟频率分离给出对 \((h,j)\in\mathbb Z^2\setminus\{(0,0)\}\) 有 \(h\alpha+j\beta\ne0\)。Omega Math 所用的冻结 \(\mathrm{RH}\) 定理 \(\texttt{riemannHypothesis}\) 把每枚非平凡零点放在 \(\rho=1/2+i\gamma\)。对固定 \(x=\exp(|h\alpha+j\beta|)>1\)，兰道公式于是给 \(\sum_{0<\gamma\le T}\exp(i|h\alpha+j\beta|\gamma)=O_x(T)\)，允许素数幂主项。取共轭处理负频率。由 \(N(T)\sim T\log T/(2\pi)\)，所有非平凡字符的计重平均趋零。Weyl 判据给 \((u,d)\) 在单位环面上的 Haar 极限。这里只用固定字符，有限复算中没有以平滑编号替换实际零点。[频率分离][separation] · [固定频率兰道公式][landau] · [冻结 RH][rh]

对表中任意条带并集 \(I\)，令 \(B=U\times I\)。其边界包括有限条首钟坏相位直线和角段端点直线，均为 Haar 零测。写 \(N_B(T)=\#_{\rm mult}\{0<\gamma\le T:(u,d)\in B\}\)，则
\[
N_B(T)=|I|N(T)+o(N(T)).
\]
其中 \(|I|=2\sum(s_+-s_-)\times10^{-9}\) 是以周归一化的准确长度。从 \(N(T)\) 的黎曼–冯·曼戈尔特公式，任一高度的计数跳跃是 \(O(\log T)\)，所以将前缀截断在同高重数块内部也给同一个极限。首钟坏相位有限，因此命中这些相位的实际编号集合密度为零。对每个固定实数 \(b>1\)，前缀作差还给出
\[
\#_{\rm mult}\{T<\gamma\le bT:(u,d)\in B\}
 = |I|\bigl(N(bT)-N(T)\bigr)+o(T\log T).
\]
因此对任意 \(\varepsilon>0\)，每个充分高的这类高度窗都有至少 \((|I|-\varepsilon)(N(bT)-N(T))\) 枚认证编号。起算高度依赖盒、\(b\) 和 \(\varepsilon\)，此推导未数值化它。

规范证书在每条差钟带上对全部稳定首钟联络成立。十三项味证书也对整个 \(|d|\le10^{-7}\) 成立，覆盖表内最大 \(|d|=9.345\times10^{-8}\)。对原双钟认证集合直接取包含关系，证明无需给规范达标事件分配独立概率。六边证书使用原半径平方 \(867\) 的十九站壳和指定闭路平均，九项 \(|V_{ij}|^2\)、三个下型 Yukawa 奇异值和有号 \(J\) 的相对误差组上界分别为 \(0.000885\)、\(0.000000157\)、\(0.000541\)。参照值是编号 \(11661\) 的固定标定。[六边读出与参考矩阵][flavor]

## 同一个全顶带尺度的区间证书

完整正角段 \([93.38,93.45]\times10^{-9}\) 等分为 16 个闭格，每格宽 \(4.375\times10^{-12}\) 周。在 \(t=26.90320645\) 将每格与整个 \(y_t\) 初值带一起作为区间输入。使用 \(32a07d22\) 的三支 \(A_i\)、两个差 \(D_{12},D_{23}\) 和 \(\log(y_t^2)\) 联立流及 \(1/512\) 的有理步长，直接包住 \(\max(|D_{12}|,|D_{23}|,|D_{12}+D_{23}|)\)。16 个角球各自严格满足 \(|d|<9.35\times10^{-8}\)。最大精确端点比原半径少 \(5\times10^{-11}\) 周。零层标量平方质量只含 \(d^2\)，全部余项界对两种符号及每个稳定味联络统一适用。计算在每步核对首次退出时间管，保留省略热层对完整流的偏差。最终三支 \(A_i>27.65\)，整个顶带的 \(\Delta<0.000193\)，包括角格端点。[原流、谱隙与全塔误差][flow] · [本区间复算][replay]

## 物理前提及未定条件

联合命中固定了数值容差、场谱、热权方程及已标定的味读出。算术证明使用冻结 RH 及已发表的兰道公式，有限角段和十三项读数使用 Arb 区间证书。等耦合的两个同时等式在实际编号上仍待判定。同联络的零差钟在原相对一圈势中较低。固定形状、标记与味联络时，同一周期标量场表的非零绕行物质势在整条短线圆上无有限径向极小。由同一作用选出场表、六边闭路、零 VEV、由首钟读取的味联络与 Wilson 角，以及完整相互作用势和径向稳定性，仍是第 39 章的物理问题。[相对一圈势][potential] · [全圆径向证书][radial]

在复算目录或公开 ZIP 解包根运行 Python 3 与 python-flint 0.9.0。

~~~sh
python3 -B -O ch39-two-fixed-mass-joint-six-edge-density.py
python3 -B ch39-six-edge-algebraic-quark-observables.py
python3 -B ch39-periodic-scalars-all-angle-radial.py
~~~

[replay]: ch39-two-fixed-mass-joint-six-edge-density.py
[split]: https://github.com/the-omega-institute/trureturing-experiments/blob/1d468b15d/experiments/ch39-omega-research/replay/ch39-fixed-mass-split-wilson-crossings.md
[flow]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[flavor]: https://github.com/the-omega-institute/trureturing-experiments/blob/3e6d143ca1a6c16c541401e01e04f9b89e07d5f2/experiments/ch39-omega-research/replay/ch39-six-edge-algebraic-quark-observables.md
[stability]: ch39-adjacent-serre-real-phase-separation.md
[separation]: ch39-rh-reciprocal-log-dyadic-phase-boxes-fixed-scale.md
[landau]: ch39-landau-ordinate-density-correction.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[potential]: ch39-two-fixed-mass-periodic-scalars.md
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
