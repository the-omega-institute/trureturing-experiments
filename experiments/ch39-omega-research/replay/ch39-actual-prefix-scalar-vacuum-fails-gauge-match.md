# 限制为实际 ζ 零点后，前缀标量真空仍错过固定尺度的规范匹配

固定同一张两档周期复标量场表、同一 \(A_4\) 形状和 \(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)。只在 \(0<\gamma_n\le10^8\) 的实际正零点所给 Wilson 角中比较一圈标量真空能。全部 248,008,025 枚计重零点中，**第 138053051 枚唯一最低**。在共同匹配尺度 \(\mu_*=10^3 e^{26.90320645}\,\mathrm{GeV}\) 上，该编号的全塔规范逆耦合极差 \(\Delta>0.46569\)，超过 \(0.001\) 的容差。两枚前缀外的真实编号 1665780304 和 2852211511 在同一尺度各有 \(\Delta<0.000465\)，但各自的标量能严格高于第 138053051 枚，因此两枚都无法成为所有实际编号的标量全局真空。三项规范判定均覆盖 \(y_t(1\,\mathrm{TeV})\in[0.8573,0.8659]\)。[前缀算术证书][prefix] · [两档全塔流][flow] · [复算][replay]

## 实际编号与角盒

取 \(\theta_s=\arccos(1-s/1734)\)，\(u=\{(\theta_{724}-\theta_{244})\gamma/(2\pi)\}\)，\(v=(\theta_{804}-\theta_{724})/(2\pi)\)，\(d=k-v\gamma\)，其中 \(k\) 是最近整周。用 \(b=de\)、\(e=(0,0,1,-1)\) 作为 Wilson 角。表内高度护栏为 \((j/2^{72},(j+3)/2^{72})\)，端点的全临界带计数各为 \(n-1,n\)。重放另查两个端点的 Hardy \(Z\) 异号，因而每盒隔离一枚简单的临界线零点。第一枚的 \(u\) 约为 \(0.47409112161247514\)，离 \(0,1/2\bmod 1\) 均大于 \(0.02\)，落在稳定味联络所需的开域内。[前缀证书及稳定域][prefix] · [复算][replay]

| \(n\) | \(k\) | \(j\) | Hardy \(Z\) 端点符号 | 有号 \(d\)（周，近似） |
| ---: | ---: | ---: | :---: | ---: |
| 138053051 | 511300 | 272484994476216823188820224579 | \((- , +)\) | \(-1.87334035640566\times10^{-9}\) |
| 72129444 | 278400 | 148366560653588811494805945041 | \((+ , -)\) | \(-5.40830732780509\times10^{-9}\) |

规范流输入由第一盒直接计算，落在有理区间 \(d\in(-1.8733403566,-1.8733403563)\times10^{-9}\) 周内。\(\gamma_{138053051}\simeq57700941.98844042091\)。固定修订 7fe79f9f 的穷尽证书覆盖 \(k=0,\ldots,886120\) 的全部闭窗，核对高度截点的全临界带计数，隔离 \(|d|\le5.78\times10^{-8}\) 内全部 17 枚，并严格排序这些角距。由此得到前缀内的唯一最近者，且窗外角距更大。本页代码独立重算截点、表内两盒和角度。完整闭窗枚举使用原证书入口。[完整前缀及原重放][prefix]

## 全前缀的标量势比较

取零标量背景。按 \((q=6Y,\dim r_2,\dim r_3,\text{份数},m/\mathrm{GeV})\) 列出各行
\[
 (1,2,3,10,10^9),\ (-4,1,3,9,10^9),\ (2,1,3,9,10^9),\
 (-3,2,1,15,10^9),\ (6,1,1,9,10^9),\ (1,2,3,2,0),\
 (-4,1,3,1,0).
\]
共 168 个普通周期、味单态复分量。固定这些质量及紧致化尺度时，各编号共用同一标量零角基线 \(V_{\rm sc}(0)\)。标量算子只读差钟 \(d\)，各首钟决定的味联络 \(A(u)\) 不进入该算子。[两档场表][table]

设 \(N_r\) 是第 \(r\) 行的复分量总数，\(s_r=(m_r/M_{\rm KK})^2\)，\(q_*(w)=|w|^2-(\sum_iw_i)^2/5\)，\(\ell(w)=w_3-w_4\)。去除共同的零绕行后，相对势为
\[
 E(d)=\frac{V_{\rm sc}(de)-V_{\rm sc}(0)}{M_{\rm KK}^4}
 =\frac{1}{16\sqrt5}\sum_r N_r\sum_{w\in\mathbb Z^4\setminus\{0\}}
 (1-\cos(2\pi q_r d\,\ell(w)))
 \int_0^\infty \tau^{-5}e^{-s_r\tau-\pi^2q_*(w)/\tau}\,d\tau .
\]
各项非负。取 \(s_r=0\) 放宽积分，得 \(6/(\pi^8 q_*(w)^4)\)。五元整数绕行代表 \((w,0)\) 模共同平移的直径 \(j\) 壳有 \(20j^3+10j\) 项且 \(q_*(w)\ge j^2/2\)，所以绝对和有限。质量为零的行也包含在同一个相对处方内。[全绕行归一化][radial]

- 当 \(0\le |d|\le1/12\) 时，每一行的折叠根角恰为 \(|q_r d|\le1/2\)。单根热迹在这个半周逐热时严格下降。质量因子 \(e^{-s_r\tau}\) 始终为正，玻色有效势以负号积分热迹。故 \(E(d)\) 随 \(|d|\) 严格增加。前缀在这一区间由唯一最近编号胜出，两枚前缀外的匹配对照也在此区间并严格落败。[全半周热迹排序][order] · [四分之一周证明及势的积分][quarter]
- 当 \(1/12\le |d|\le1/2\) 时，只留零裸质量 \(Q\) 的 12 个复分量与 \(w=\pm(0,0,1,0)\)。此对绕行的 \(q_*=4/5\)，且 \(\ell=\pm1\)。得到统一的 \(E(d)\ge 24[6/(16\sqrt5\pi^8)](5/4)^4(1-\cos(\pi/6))>10^{-5}\)。[绕行归一化][radial] · [数值下界复算][replay]
- 对第一枚，用 \(1-\cos t\le t^2/2\) 及 \(\ell(w)^2\le2q_*(w)\)。按直径壳求和，\(\sum_{w\ne0}q_*(w)^{-3}\le160\zeta(3)+80\zeta(5)<284\)。由场表 \(\sum_rN_r q_r^2=1254\)，二次系数至多 \(3\cdot1254\cdot284/(2\sqrt5\pi^6)<1060\)。因此 \(E(d_{138053051})\le1060|d_{138053051}|^2<4\times10^{-15}\)。[两档系数方法][table] · [纯标量系数复算][replay]

## 同一匹配尺度的规范流

取原五座 Dirac 味塔、自旋 \(0011\)、同一两档标量场表和 \(g(1\,\mathrm{TeV})=(0.467453,0.63811,1.0583)\)。运行热权连续阈值的两圈规范流，含 SM 顶汤川一圈跑动与反馈。令 \(A_i=4\pi/g_i^2\)、\(D_{ij}=A_i-A_j\) 和 \(\Delta=\max_{i,j}|D_{ij}|\)。终点 \(t_*=26.90320645\)，即 \(\mu_*\in(482963273787050,482963273787051)\,\mathrm{GeV}\)。统一尾界覆盖完整五塔和标量塔。重放以步长 \(1/1024\) 推进胜出编号，并分别用两枚对照自身的有号角和同一顶带复算。两枚对照的精确高度护栏、计数与首钟盒见其公开来源，并由本页程序重算。[固定尺度全塔设置与两枚对照的零点证书][flow] · [复算][replay]

| 实际编号 | 有号 \(d\)（周，近似） | 固定尺度全顶带判定 |
| ---: | ---: | --- |
| 138053051 | \(-1.87334035640566\times10^{-9}\) | \(D_{12}\in(-.225050,-.224980)\)，\(D_{23}\in(-.240862,-.240712)\)，故 \(\Delta>.46569\) |
| 1665780304 | \(-9.33795355398359\times10^{-8}\) | \(\Delta<.000465\) |
| 2852211511 | \(+9.34152325954771\times10^{-8}\) | \(\Delta<.000465\) |

## 全部实际编号的下确界和模型边界

《OMEGA MATH》引用的冻结经典 RH 给出临界线结论。再用双钟字符和得到的等分布与倒对数盒计数，在稳定中心 \((u,d)=(1/4,0)\) 附近可找到沿实际零点趋近零角的序列。由 \(E(d)\ge0\) 和二次上界，全体实际编号的标量势下确界为 \(V_{\rm sc}(0)\)。无质量 \(Q\) 的同一对非零绕行在每个 \(d\ne0\bmod1\) 上给严格正能差，故取到下确界恰要求某枚真正零点满足 \(d=0\bmod1\)。RH 与等分布都没有决定这个精确等式是否发生。有限前缀的唯一性来自独立的有限算术排序。[《OMEGA MATH》][omega] · [冻结 RH][rh] · [双钟盒计数][boxes] · [前缀证书][prefix]

固定尺度的数据排除前缀标量真空在 \(\mu_*\) 的规范匹配。允许调整 \(\mu\) 时须重新检验规范流。实际总真空还依赖各味联络的费米零角基线、费米角势、标量凝聚、相互作用及半径稳定性。重子机制及同一主作用如何同时给出物质谱、味联络与允许变分，仍需独立的物理输入。[完整势的径向条件][radial] · [全塔模型边界][flow]

## 重放

用 Python 3.12 和 python-flint 0.9.0。解开 32a07d22 固定复算包，以解包根目录作为输入。该 ZIP 的 SHA-256 为 `2789d9e7e8e00b52cd2632c6748c230fbd726c98587af50e4975b8142a5f1892`。程序核对引用代码的摘要，并在普通及优化模式执行同样的严格检查。完整闭窗枚举可用 7fe79f9f 固定包及该页入口复算。[32a07d22 固定复算包][archive] · [7fe79f9f 前缀证书][prefix]

~~~sh
python3 -B ch39-actual-prefix-scalar-vacuum-fails-gauge-match.py --inputs path/to/32a07d22-replay
python3 -B -O ch39-actual-prefix-scalar-vacuum-fails-gauge-match.py --inputs path/to/32a07d22-replay
~~~

[replay]: ch39-actual-prefix-scalar-vacuum-fails-gauge-match.py
[prefix]: https://github.com/the-omega-institute/trureturing-experiments/blob/7fe79f9f661c9a912b0e4032456c2ff514ee2810/experiments/ch39-omega-research/replay/ch39-periodic-scalars-hundred-million-nearest.md
[flow]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[archive]: https://github.com/the-omega-institute/trureturing-experiments/raw/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/ch39-omega-math-replay.zip
[table]: https://github.com/the-omega-institute/trureturing-experiments/blob/655776a7c37061b31e8888fd7f608d39fb069e07/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-periodic-scalars.md
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[order]: https://github.com/the-omega-institute/trureturing-experiments/blob/496cc58972994d7c9662b939b579941be5cdeb30/experiments/ch39-omega-research/replay/ch39-full-half-root-theta-order-for-disjoint-wilson-angles.md
[quarter]: https://github.com/the-omega-institute/trureturing-experiments/blob/9e16ff5f23eb6c7a47513689e9a4dc75b665cdba/experiments/ch39-omega-research/replay/ch39-periodic-scalar-root-theta-order-and-mass-derivative.md
[boxes]: https://github.com/the-omega-institute/trureturing-experiments/blob/655776a7c37061b31e8888fd7f608d39fb069e07/experiments/ch39-omega-research/replay/ch39-rh-reciprocal-log-dyadic-phase-boxes-fixed-scale.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
