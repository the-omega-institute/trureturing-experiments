# 同一固定能标下覆盖两枚实际 ζ 零点的全顶带联合闭段

沿用 32a07d22 的固定模型。原五座 Dirac 味塔、自旋 \(0011\)、短线 \(b=d(0,0,1,-1)\)、\(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)、1 TeV 规范中心 \(g=(0.467453,0.63811,1.0583)\) 以及两档周期标量质量表均取原值。始终采用零标量 VEV 的共同热权方程。取原固定能标 \(t=\log(\mu/(1\,\mathrm{TeV}))=26.90320645\)，即 \(482963273787050<\mu/\mathrm{GeV}<482963273787051\)。[原固定模型和实际编号证书][fixed]

令 \(s=10^9|d|\)，\(A_i=4\pi/g_i^2\)，\(\Delta=\max_i A_i-\min_i A_i\)。对每一稳定首钟 \(u\in U=(\mathbb R/\mathbb Z)\setminus\{0,1/2\}\) 及每个顶初值 \(y_t(1\,\mathrm{TeV})\in[0.8573,0.8659]\)，下表的严格极差界同时适用。中间闭段沿用 bd48d381/8d7e764a 的已公开证书，另两段各分两个闭格并独立推进全顶带。[原内段和联合密度][joint] · [延伸复算][replay]

| \(s\) 闭段 | 闭格数 | \(\Delta\) 严格上界 |
| --- | ---: | ---: |
| \([93.34,93.38]\) | 2 | 0.000463 |
| \([93.38,93.45]\) | 16（原证书） | 0.000193 |
| \([93.45,93.49]\) | 2 | 0.000465 |

所有端点以精确有理数给出，两个新段分别在 \(93.36\) 和 \(93.47\) 分割。每格通过 Arb 外包，沿用原向量场、谱隙、热迹余项、首次退出时间管和 \(1/512\) 有理步长。最大绝对角 \(93.49\times10^{-9}\) 严格小于原谱隙适用半径 \(9.35\times10^{-8}\)。保留的标量质量平方依赖 \(d^2\)，全塔误差界适用于正负角及全部稳定首钟。四个新增闭格实测的左段最大区间极差上界小于 0.000462851490，右段小于 0.000464422686，新增闭格的三支末态逆耦合下界均大于 27.65624。结合原内段证书，全段三支末态逆耦合均大于 27.65。拼接后整个闭段 \([93.34,93.49]\) 及其负反射均有 \(\Delta<0.000465\)，内段仍有更强界。

## 同段两枚实际编号

原 32a07d22 的有限算术证书以全临界带计数和 Hardy \(Z\) 变号隔离两枚简单临界线零点，再经二分包住各自的首钟与差钟。新复算直接使用这些已认证的严格有理包围端点，核对首钟稳定性及两个差钟绝对值盒都严格位于拼接段内部。

| 编号 \(n\) | 首钟稳定距离严格下界 | \(10^9|d|\) 严格包围 | \(10^9|d|\) 约值 | 所属闭段 |
| ---: | ---: | --- | ---: | --- |
| 1665780304 | 0.0278 | \((93.3795355397,93.3795355399)\) | 93.3795355398359 | 左段 |
| 2852211511 | 0.1608 | \((93.4152325953,93.4152325955)\) | 93.4152325954771 | 内段 |

两枚编号及其更强逐点全顶带极差界（分别为 0.0001421 和 0.0001090）均见原固定点证书。本扩展仅复算四个新增闭格以及有理端点与归属，直接引用原内段证书及零点隔离证书。[实际编号、原场表及流][fixed]

## 十三项味读数及联合密度

取原六边闭路与平均规则，九个 CKM 模方、三个下型 Yukawa 奇异值和有号 \(J\) 的相对误差组上界分别为 0.000885、0.000000157、0.000541。其认证窗口为 \(|d|\le10^{-7}\)，严格覆盖新闭段及负反射。所有读数均相对于编号 11661 的固定标定。[六边十三项证书][flavor]

令 \(I=[93.34,93.49]\times10^{-9}\cup[-93.49,-93.34]\times10^{-9}\)。两正负闭段互不相交，\(U\times I\) 的边界为 Haar 零测，准确测度为
\[
  |I|=2(93.49-93.34)10^{-9}=\frac{3}{10^{10}}.
\]
利用《OMEGA MATH》所引用的冻结 RH 声明、双钟频率分离和兰道公式，原联合密度定理给出按解析重数计的实际编号自然密度 \(3\times10^{-10}\)。因此对上述同一固定能标和整个顶带同时满足规范与十三项味容差的编号集合，自然下密度至少为 \(3\times10^{-10}\)。该推导的起算高度仍未给出数值。[联合密度定理][joint] · [OMEGA MATH][omega] · [冻结 RH][rh]

## 模型范围

这里的有限匹配采用指定的热权方程、体质量表、低能输入及校准味读数。相同联络的零角在原相对一圈势中更低。全圆径向证书还表明在固定形状、味联络和 Wilson 角下，原五塔与此周期标量表的非零绕行一圈物质势无有限半径局部极小。由共同作用选取场表、味联络、Wilson 角、六边闭路与真空，并确定相互作用势和径向稳定性，仍是物理模型的开放问题。两个规范差的严格同时为零也尚待判定。[原固定点势比较][fixed] · [全圆径向排除][radial]

## 重放

在复算目录使用 Python 3、python-flint 0.9.0。程序核对原固定点与内段脚本的 SHA-256，复用原模型依赖，并执行新增四格的严格检查。

~~~sh
python3 -B -O ch39-two-fixed-mass-full-top-extended-joint-box.py
~~~

[replay]: ch39-two-fixed-mass-full-top-extended-joint-box.py
[fixed]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[joint]: https://github.com/the-omega-institute/trureturing-experiments/blob/8d7e764a5c6d53ac3ecbe85289f2e34a033ee967/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-joint-six-edge-density.md
[flavor]: https://github.com/the-omega-institute/trureturing-experiments/blob/3e6d143ca1a6c16c541401e01e04f9b89e07d5f2/experiments/ch39-omega-research/replay/ch39-six-edge-algebraic-quark-observables.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
