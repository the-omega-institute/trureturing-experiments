# 第 2,852,211,511 枚 ζ 零点的精确规范交汇没有原场表的树级 Higgs 四次跳变

在原两档模型的唯一交汇处，沿用一个轻 SM Higgs 双重态、未破缺匹配、零额外标量 VEV 和无重轻二次混合的质量本征基。对原七行周期复标量的全部动量层，积分去正质量标量所产生的树级 \((H^\dagger H)^2\) 系数为零。原五座正质量 Dirac 塔也无纯 Higgs 树图。在 \(V\supset\lambda(H^\dagger H)^2\) 的归一下，原热权跑动所需的向上跳变在 \((0.01839034,0.02377240)\)。加上原场表的树级匹配后，这整个缺口仍在。 [同根四次证书][quartic] · [有限复算][data]

## 同一角和两侧质量界

固定 \(u=0.660822441228651\ldots\)、\(d=+9.3415232595477074\ldots\times10^{-8}\) 周、\(e=(0,0,1,-1)\)、自旋 \(0011\)、\(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\) 及 \(g(1\,\mathrm{TeV})=(0.467453,0.63811,1.0583)\)。仅顶 Yukawa 轨道给出 \(y_t(1\,\mathrm{TeV})\in(0.8621062783,0.8621062787)\)，根尺度在 \([482961602543786,482961602545080]\,\mathrm{GeV}\)。首钟及有号差钟属于同一枚实际计重编号。下列界使用原共同带上端 \(r=93.423\times10^{-9}>|d|\)。 [编号与谱输入][anchor] · [唯一性][unique] · [原场表与热权][portals]

- **周期零动量层。** 对原行的 \(q=6Y\) 与体质量 \(m\)，平方质量为 \(m^2+2(qM_{\rm KK}d)^2\)。用 \(m\le10^9\,\mathrm{GeV}\)、\(|q|\le6\)，全部零层质量严格小于 \(\sqrt{(10^9)^2+2(6M_{\rm KK}r)^2}<1.589\times10^{10}\,\mathrm{GeV}\)。用根尺度下端与放宽前的平方上界比较，得到 \(\mu_*/M_{\rm zero}>30401\)。
- **原五座 Dirac 塔的正质量层。** 原共同半角色 \(h=e/2\) 上的归一化平方谱大于 \(0.12\)。五塔的荷为 \(1,-4,2,-3,6\)，移角色到 \(h+qde\) 后，由协变导数的奇异值 min–max 界，平方根谱最多下移 \(\sqrt2|qd|\)。因此 \(M_{\rm Dirac}>\sqrt{0.11999}M_{\rm KK}>6.927\times10^{15}\,\mathrm{GeV}\)，且 \(M_{\rm Dirac}/\mu_*>14.34\)。轻手征零模留在轻场理论。 [共同半角色谱隙][gap]
- **周期非零动量层。** 令 \(Q[n]=|n|^2+(\sum_i n_i)^2\)。对非零整数 \(n\)，\(Q[n]\) 是正偶整数。反三角不等式和 \(Q[e]=2\) 给出 \(Q[n+qde]\ge(1-\sqrt2|qd|)^2Q[n]>0.99Q[n]\)。故 \(M_{\rm scalar,\,n\ne0}>\sqrt{1.98}M_{\rm KK}\)，且 \(M_{\rm scalar,\,n\ne0}/\mu_*>58.27\)。 [原周期谱][portals]

程序用 \(99/70\) 上包 \(\sqrt2\)，用 \(34641/100000\) 下包 \(\sqrt{0.12}\)，再以有理数平方比较验证这些严格不等式。输入取自固定摘要的编号、精确根四次结果和场表。 [复算程序][code] · [有理证书][data]

## 逐表示的维数三顶角

Higgs 取 \((\mathbf{1},\mathbf{2})_{+1/2}\)，下标是 \(Y\)。\(H^\dagger H\) 和 \(H^\dagger\tau^aH\) 分别为 \((\mathbf{1},\mathbf{1})_0\) 与 \((\mathbf{1},\mathbf{3})_0\)。两个同种 \(H\) 的非零积属于对称平方 \((\mathbf{1},\mathbf{3})_{+1}\)，两个 \(H^\dagger\) 的非零积属于 \((\mathbf{1},\mathbf{3})_{-1}\)。形式上的带荷弱单态为 \(H^\mathsf{T}i\sigma_2H=H_1H_2-H_2H_1=0\)，共轭式同样恒零。故可能有非零线性源的重表示只有色单态的弱单态或弱三重态 \(Y=0\)，以及色单态的弱三重态 \(Y=\pm1\)。 [原七行场表][portals]

| \(q\) | 弱维数 | 色维数 | 副本 | 体质量（GeV） | \(S\) 或 \(S^\dagger\) 乘两个 \(H\) 分量 |
| ---: | ---: | ---: | ---: | ---: | --- |
| 1 | 2 | 3 | 10 | \(10^9\) | 两 Higgs 分量为色单态，色表示不配对 |
| −4 | 1 | 3 | 9 | \(10^9\) | 色表示不配对 |
| 2 | 1 | 3 | 9 | \(10^9\) | 色表示不配对 |
| −3 | 2 | 1 | 15 | \(10^9\) | 两 Higgs 分量的弱积只含单态与三重态，且 \(Y\) 只可取 \(0,\pm1\) |
| 6 | 1 | 1 | 9 | \(10^9\) | \(S^\dagger HH\) 和 \(S H^\dagger H^\dagger\) 的弱单态投影均恒零 |
| 1 | 2 | 3 | 2 | \(0\) | 色表示不配对 |
| −4 | 1 | 3 | 1 | \(0\) | 色表示不配对 |

在零外动量处，若有复重场的二次 Higgs 源 \(J_2(H)\)，将 \(V\supset S^\dagger M^2S+S^\dagger J_2+J_2^\dagger S\) 配平方后得到 \(\Delta V=-J_2^\dagger(M^2)^{-1}J_2\)。这项若存在，会使向上匹配的四次跳变为正。全表 \(J_2=0\)，所以这项精确消失，原表下任何 KK 动量选择都保持零。原 Dirac 场的方程在纯 Higgs 背景下对费米子齐次，重费米子对四个外 Higgs 的连接至少需要一圈。普通四维最小规范耦合产生的矢量电流交换含导数，给零外动量势的四次项为零。

\(q=-3\) 色单双重态允许 \(S^\mathsf{T}i\sigma_2H\) 型二次混合，也允许乘上 \(H^\dagger H\) 的维数四顶角。前者在指定质量本征基中取零。后者作重场线性源时是三次 Higgs，单独树交换始于六次。若用另一质量基或引入额外 VEV、动力学 Wilson 标量或其他规范破缺背景，须给出相应质量矩阵及相互作用后再求匹配。

## 直接门户和有限匹配的范围

原零门户边界设在 \(1\,\mathrm{TeV}\)。规范生成的门户包含两次重场，例如 \((H^\dagger H)(S^\dagger S)\)。这些门户改变 Higgs 背景中的重场二次算子，在重场方程中仍不提供线性源。原热权截断已经把门户平方反馈计入四次跑动，完整热权时其直接 beta 源积分在 \((0.00136576220,0.00136648844)\)。这是连续跑动的一部分。 [精确根门户与四次方程][quartic]

例如，在另行指定的一份正质量、对角四维复标量拉格朗日量 \(m_S^2(H)=M^2+\kappa H^\dagger H\) 中，\(\overline{\rm MS}\) 一圈行列式对低能势的四次系数贡献为 \(\kappa^2\log(M^2/\mu^2)/(32\pi^2)\)。它在该分量自己的质量尺度 \(\mu=M\) 为零，取其他减法尺度时随对数和相应跑动一起变化。原谱的质量分离只定位了物质层的位置。要在共同尺度判定完整的有限跳变，仍需 UV 作用量中的门户动量矩阵、可参与匹配的其他场和顶角、重整化与解耦条件，以及对应圈阶的有限系数。 [已发表的对角门户势与匹配约定][paired]

已有同两档场表的两自由门户计算另选共同初值 \(p_0\in(-0.00007550,-0.00007306)\) 和配对异号量 \(k_0\in(0.0315,0.054)\)。在其固定尺度截断中，改变跑动可使四次耦合到零，并使按各质量尺度求出的有限**二次项**带符号和为零。另一个重标量模型在电弱驻点通过非零异号门户和五个重新求出的截止权拟合曲率。两项结果的边界和匹配处方各自由其作用量输入确定。 [同表两自由门户][paired] · [电弱驻点截断][stationary]

《OMEGA MATH》引用的冻结 RH 确定经典 ζ 非平凡零点在临界线上。具名编号、两钟和交汇区间来自有限证书。热谱、单轻双重态和零门户边界是物理输入。由同一作用量选出 Wilson 角、固定 SM 边界并完成有限量子匹配，仍属第 39 章的统一问题。 [OMEGA MATH][omega] · [冻结 RH][rh] · [书中统一问题][book]

## 复算

从复算目录或解压后的公开包执行。使用 Python 3.12 和 python-flint 0.9.0。新证书的比较均为有理数，读取的原门户程序导入 Arb。第二组命令可独立重放上游精确根四次包围。

~~~sh
python3 -B -O ch39-outer-higgs-tree-threshold.py > tree-threshold-recomputed.json
cmp ch39-outer-higgs-tree-threshold.json tree-threshold-recomputed.json
python3 -B -O ch39-outer-actual-zero-higgs-quartic.py > quartic-recomputed.json
cmp ch39-outer-actual-zero-higgs-quartic.json quartic-recomputed.json
~~~

[anchor]: https://github.com/the-omega-institute/trureturing-experiments/blob/e9285c407b0e4fd8d207f2d6a5920cce64503bfe/experiments/ch39-omega-research/replay/ch39-outer-actual-zero-exact-gauge.md
[unique]: https://github.com/the-omega-institute/trureturing-experiments/blob/e9285c407b0e4fd8d207f2d6a5920cce64503bfe/experiments/ch39-omega-research/replay/ch39-outer-actual-zero-gauge-uniqueness.md
[quartic]: https://github.com/the-omega-institute/trureturing-experiments/blob/e9285c407b0e4fd8d207f2d6a5920cce64503bfe/experiments/ch39-omega-research/replay/ch39-outer-actual-zero-higgs-quartic.md
[portals]: https://github.com/the-omega-institute/trureturing-experiments/blob/e9285c407b0e4fd8d207f2d6a5920cce64503bfe/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-gauge-induced-higgs-portals.md
[gap]: https://github.com/the-omega-institute/trureturing-experiments/blob/e9285c407b0e4fd8d207f2d6a5920cce64503bfe/experiments/ch39-omega-research/replay/ch39-small-wilson-angle-excludes-all-common-matching-windows.md
[code]: ch39-outer-higgs-tree-threshold.py
[data]: ch39-outer-higgs-tree-threshold.json
[paired]: ch39-simultaneous-critical-quartic-and-zero-finite-threshold.md
[stationary]: 两层重标量门户在电弱驻点同时匹配引力与规范.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[book]: https://github.com/the-omega-institute/trureturing-books/blob/main/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
