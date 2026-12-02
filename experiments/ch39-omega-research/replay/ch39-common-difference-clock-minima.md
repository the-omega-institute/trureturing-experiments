# 共同选中实际差钟的最低谐波次数与角曲率

固定紧化尺度，令 \(\theta=2\pi d\) 为原短线 Wilson 角（弧度）。问一个非恒定的实偶三角多项式 \(V(\theta)\)，其谐波系数不依赖首钟 \(u\)，能否在两枚通过固定尺度含顶全塔检验的实际差钟及其反射处同时取得全圆最低值。这样的势至少需要四次谐波。设 \(M=\|V-\min V\|_\infty=\max V-\min V>0\)。次数至多 4 时，两枚实际角的 \(V''/M\) 均小于 \(3.105\times10^{-43}\)。次数至多 6 时均小于 \(7.956\times10^{-42}\)。若进一步要求四枚实际差钟及其反射全都等深，则至少需要八次谐波。次数 8 时四点的 \(V''/M\) 均小于 \(1.704\times10^{-97}\)。这些是以弧度求导的角坐标曲率界。物理质量还需要动能归一化。[四点算术证书][boxes] · [含顶全塔检验][top] · [有理复算][replay]

## 有限算术输入与两套规范流

源 \(270c4a48\) 用临界带全计重的端点计数和 Hardy \(Z\) 严格异号逐枚隔离零点，随后将原双钟夹在有理区间内。表中端点都是整数，除以 \(10^{18}\) 即得有号差钟 \(d\) 的严格包围。取绝对值以后四个盒仍互斥，且都严格位于 \(0<|d|<1/2\)。含顶对的绝对差钟距离在 \((35697055,35697057)\times10^{-18}\) 周内。冻结 RH 给出经典 ζ 零点全局临界线命题。这四枚的编号、简单性、实际高度和差钟包围使用有限的 Arb 证书。[OMEGA MATH][omega] · [冻结 RH][rh] · [四点认证方法][source]

| 正零点编号 \(n\) | 筛选档 | \(10^{18}d\) 的严格有理盒 |
| ---: | --- | ---: |
| 991831665 | 纯规范 | \((91835922873,91835922874)\) |
| 1939980794 | 纯规范 | \((-91908832979,-91908832978)\) |
| 1665780304 | 含顶 | \((-93379535540,-93379535539)\) |
| 2852211511 | 含顶 | \((93415232595,93415232596)\) |

固定原五塔、自旋 \(0011\)、\(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)、1 TeV 的三支规范中心及两档标量体质量。公开全塔证书在 \(t=\log(\mu/(1\,\mathrm{TeV}))=26.90320645\) 与 \(y_t(1\,\mathrm{TeV})\in[0.8573,0.8659]\) 上，给出两枚含顶样本各自的逆耦合极差严格小于 \(0.0001421\) 和 \(0.0001090\)。另两枚来自纯规范筛选。固定尺度小于 \(0.001\) 是有限容差匹配。四点共同最低值是横跨两套流的额外真空要求，同一含顶场流对四枚的共同匹配尚缺证据。[含顶全塔检验][top] · [原差钟证书][source]

## 最低谐波次数恰为 \(2r\)

给定 \(r\) 个不同的绝对值 \(\alpha_j\in(0,\pi)\)，设 \(S=\{\pm\alpha_1,\ldots,\pm\alpha_r\}\)。实偶三角多项式 \(V(\theta)=a_0+\sum_{k=1}^K a_k\cos(k\theta)\) 可写成 \(P(\cos\theta)\)，其中 \(\cos(k\theta)=T_k(\cos\theta)\)，所以最高谐波次数与多项式次数相同。令 \(m=\min_\theta V(\theta)\)。在 \([-1,1]\) 上 \(P-m\ge0\)，而 \(x_j=\cos\alpha_j\) 是 \(r\) 个互异内点。若 \(\pm\alpha_j\) 同为全局极小，则 \(P(x_j)-m=P'(x_j)=0\)。因此 \(\prod_{j=1}^r(x-x_j)^2\) 整除 \(P(x)-m\)，给出 \(K\ge2r\)。

\[
V_*(\theta)=\prod_{j=1}^r(\cos\theta-\cos\alpha_j)^2
\]
恰有最高谐波 \(2r\)，最低值为零，全部极小点模 \(2\pi\) 恰为 \(S\)。该构造预先输入所要求的角。

## 等深极小的 Hermite 曲率界

以 \((-\pi,\pi)\) 内的实数代表写 \(S=\{\theta_1,\ldots,\theta_{2r}\}\)，并令 \(f=V-m\)。每个节点满足 \(f(\theta_j)=f'(\theta_j)=0\)，所以重节点 Hermite 插值多项式恒为零。对邻近 \(\theta_i\) 且异于任一节点的 \(x\)，实变量余项给
\[
f(x)=\frac{f^{(4r)}(\xi_x)}{(4r)!}
       \prod_{j=1}^{2r}(x-\theta_j)^2
\]
其中 \(\xi_x\) 位于全部节点和 \(x\) 的最小包含区间内。用 \(\|f^{(4r)}\|_\infty\) 控制余项，除以 \((x-\theta_i)^2\)，再让 \(x\to\theta_i\)。泰勒展开给左侧极限 \(f''(\theta_i)/2\)。逐次应用全圆三角多项式的 Bernstein 不等式 \(\|g'\|_\infty\le K\|g\|_\infty\)，得到
\[
0\le \frac{V''(\theta_i)}{M}
\le \frac{2K^{4r}}{(4r)!}\prod_{j\ne i}|\theta_i-\theta_j|^2 .
\]

对差钟盒 \((l_i,h_i)\) 和 \((l_j,h_j)\)，以 \(2(355/113)\max(|l_i-h_j|,|h_i-l_j|)\) 严格上包弧度距离。反射盒取 \((-h_i,-l_i)\)。程序用 Machin 恒等式的交错和有理地核对 \(\pi<355/113\)，再用精确分数组合距离与阶乘。表中数字最后一步按 11 位有效数字向上舍入。偶性使正负反射的二阶导数相等。[有理复算][replay]

| \(r\) | \(K\) | 正零点编号 \(n\) | \(V''(2\pi d_n)/M\) 严格上界 |
| ---: | ---: | ---: | ---: |
| 2 | 4 | 1665780304 | \(3.1018906672\times10^{-43}\) |
| 2 | 4 | 2852211511 | \(3.1042626972\times10^{-43}\) |
| 2 | 6 | 1665780304 | \(7.9498065106\times10^{-42}\) |
| 2 | 6 | 2852211511 | \(7.9558857641\times10^{-42}\) |
| 4 | 8 | 991831665 | \(1.7035191161\times10^{-97}\) |
| 4 | 8 | 1939980794 | \(1.4113631414\times10^{-97}\) |
| 4 | 8 | 1665780304 | \(3.7853292508\times10^{-98}\) |
| 4 | 8 | 2852211511 | \(4.1635041318\times10^{-98}\) |

## 单枚非零驻点的二阶矩抵消

即使只要求一个小的非零局部极小，令 \(\eta\ne0\) 为其角，偶势的驻点条件已经给出
\[
0=\sum_{k=1}^K k^2 a_k\,\frac{\sin(k\eta)}{k\eta}.
\]
由于 \( |\sin z-z|\le |z|^3/6\)，用第 2 阶矩减去该式得到
\[
|V''(0)|=\Big|\sum_{k=1}^K k^2a_k\Big|
 \le \frac{\eta^2}{6}\sum_{k=1}^K k^4|a_k|
 \le \frac{(K\eta)^2}{6}\sum_{k=1}^K k^2|a_k|.
\]
对表中任意一枚的 \(|\eta|\)，当 \(K=2,4,6,8\) 时，带符号的第 2 阶矩相对绝对第 2 阶矩分别小于 \(2.297\times10^{-13}\)、\(9.187\times10^{-13}\)、\(2.068\times10^{-12}\)、\(3.675\times10^{-12}\)。这一限制只用驻点条件，分母也与上节的 \(M\) 不同。[有理复算][replay]

## 与完整作用的关系

上述多点界要求同一个有效角势 \(V\) 在全圆上有共同最低值。如果该势只是总作用中的附加项，应用界时须单独建立该项的共同最低值条件。比如两枚含顶样本的一圈势在各自固定 \(A(u_n)\) 的切片上都比零角高，能差除以 \(M_{\rm KK}^4\) 落在 \((7.13\times10^{-17},9.26\times10^{-12})\)。因此若用附加角势 \(W\) 使这两枚各自成为总势的全局极小，逐枚必须有 \(W(0)-W(2\pi d_n)\) 至少补足对应能差。完整作用若依赖实际不同的 \(u_n\)，或这些角只有不同深度的局部极小，共同极小的 Hermite 界和次数下界均不适用。单点驻点矩界仍可用于满足其假设的偶势切片。[含顶全塔检验与逐切片势差][top]

全圆径向结果另固定形状、联络、角和物理体质量。带正质量的普通周期标量加原五塔的非零绕行一圈物质势，在该半径变分下的有限驻点必为严格极大。要解决 Q1 的角选择与 Q4 的稳定真空问题，仍需从同一作用导出 Wilson 势、半径项及动能，规定可允许的联合变分，并计算实际联络间可比较的共同能量。精确规范等值还需独立于容差的证据。[全圆径向结果][radial]

## 复算

在 replay 目录或公开 ZIP 的解包目录用 Python 3 运行下列命令。新程序只用标准库，读取并以 SHA-256 锁定同目录中 \(270c4a48\) 的四点证书 JSON。以 Python 3.12.13 的普通和优化模式得到相同输出。源算术证书可另用 python-flint 0.9.0 执行其原程序，独立重算严格区间。[算术源程序][arith] · [有理复算][replay]

~~~sh
python3 -B ch39-common-difference-clock-minima.py
python3 -B -O ch39-common-difference-clock-minima.py
~~~

两种模式的标准输出 SHA-256 为 `28774f33aced72639366b9c200e597363f8ef38d8acbd74a25b2b08d4e05e3a5`。

[boxes]: https://github.com/the-omega-institute/trureturing-experiments/blob/270c4a4841633c8d59ce70e96c814b07603055d3/experiments/ch39-omega-research/replay/ch39-difference-clock-event-fft-certify.stdout.json
[source]: https://github.com/the-omega-institute/trureturing-experiments/blob/270c4a4841633c8d59ce70e96c814b07603055d3/experiments/ch39-omega-research/replay/ch39-difference-clock-event-fft.md
[arith]: https://github.com/the-omega-institute/trureturing-experiments/blob/270c4a4841633c8d59ce70e96c814b07603055d3/experiments/ch39-omega-research/replay/ch39-difference-clock-event-fft.py
[top]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[replay]: ch39-common-difference-clock-minima.py
