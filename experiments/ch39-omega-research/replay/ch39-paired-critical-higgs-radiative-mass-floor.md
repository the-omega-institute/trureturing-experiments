# 两档周期标量的配对临界门户与 Higgs 二次项

固定第 39 章第一问中的两档周期标量、原五座 Dirac 塔和自旋 \(0011\)，取 \(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)。在下述门户源项截断中，即使七组门户在 1 TeV 分别无迹，也可以通过一对一的 \(\pm k\) 初值把 Higgs 四次项调至 \(\lambda(t_*)=0\)。同一组初值下，逐质量匹配的七项 Higgs 二次修正之和严格小于 \(-3.4941\times10^{15}\,\mathrm{GeV}^2\)，且与 \(k\) 无关。这里用 \(V\supset +m_H^2 H^\dagger H+\lambda(H^\dagger H)^2\) 记二次项的系数。[第 39 章第一问][chapter] · [固定两档模型和实际零点][zeros] · [区间复算][replay]

## 有限算术输入与临界四次项

令 \(\mu_0=1\,\mathrm{TeV}\)、\(t=\log(\mu/\mu_0)\)，预选 \(t_*=26.90320645\)。规范中心取 \((g_1,g_2,g_3)=(0.467453,0.63811,1.0583)\)。角度沿 \((0,0,1,-1)\)，差钟 \(d\) 以周为单位，使用 \(9.334\times10^{-8}\le |d|\le 9.349\times10^{-8}\)。该窗包含第 \(1665780304\) 和 \(2852211511\) 枚正 ζ 零点各自的有号差钟。编号与角度由公开证书的全临界带计数、Hardy \(Z\) 变号和角度区间给出。该证书在同一预选尺度给出三个逆规范耦合的绝对极差小于 \(0.001\)。冻结 RH 声明给出经典 ζ 零点的全局临界线结论。这里使用的具体编号、角度与耦合差分别由有限证书和模型流给出。[实际编号及预选尺度][zeros] · [OMEGA MATH][omega] · [冻结 RH][rh]

设 \(q=6Y\)，表中 \(n\) 是每个固定表示与体质量组中相同色弱表示的复本数。各复本的零动量质量平方为 \(M_r^2=m_r^2+2(qM_{\rm KK}d)^2\)。在每组的复本中两两分配 \(+k,-k\)，奇数时剩下一份在 1 TeV 取零。对一个固定的弱分量 \(j\)，以 \(N_{rj}=n\,\dim r_3\) 计复分量数，以 \(P_{rj}=(n-(n\bmod 2))\dim r_3\) 计成对分量数。七组共 \(168\) 个复分量，其中 \(156\) 个有伙伴。

取 \(a=g_Y^2=(3/5)g_1^2\)、\(b=g_2^2\)。用 \(+\,\kappa H^\dagger H S^\dagger S\) 记固定 Higgs 背景中给定分量的门户正号。仅保留门户 beta 的规范源项，令
\[
s_{rj}(t)=\int_0^t\frac{w_r(v)B_{rj}(v)}{16\pi^2}\,dv,\qquad
B_{rj}=
\begin{cases}
3Y_r^2a^2 & \dim r_2=1,\\
3Y_r^2a^2+\frac94 b^2\pm3Y_rab & \dim r_2=2 .
\end{cases}
\]
\(w_r\) 是该标量组的正热权，包含零动量主层 \(\exp[-(M_r/\mu)^2]\)。双重态两分量的源项均严格为正，因为 \(B_\pm=3(Y_ra\pm b/2)^2+3b^2/2\)。单态有 \(q\ne0\) 且 \(a>0\)，源项也严格为正。演化后成对门户为 \(s_{rj}\pm k\)，未配对门户为 \(s_{rj}\)。因此
\[
\sum_{\text{复分量}}\kappa^2\big|_{rj} = N_{rj}s_{rj}^2+P_{rj}k^2,\qquad
\sum_{\text{复分量}}\kappa\big|_{rj} = N_{rj}s_{rj}.
\]

在原两圈规范与一圈顶 Yukawa 流上，以 \(z=y_t^2\) 写一圈四次项及上述加项
\[
16\pi^2\lambda'
=24\lambda^2+(12z-9b-3a)\lambda
+\frac38\big[2b^2+(b+a)^2\big]-6z^2
+\sum_{r,j}w_r\big(N_{rj}s_{rj}^2+P_{rj}k^2\big).
\]
关于 \(y_t(1\,\mathrm{TeV})\) 使用整个区间 \([0.8573,0.8659]\)。以纯 SM 的规范与顶流下行至 \(173.34\,\mathrm{GeV}\)，在该处指定运行四次项 \(\lambda\in[0.125,0.128]\)，再沿同一低能规范与顶轨道上行四次项。从 1 TeV 起加入热权和门户。复算以步长至多 \(1/1024\) 的区间管推进，使用公开的七组标量非零动量尾界 \(4\times10^{-737}\) 和五座 Dirac 塔各自的全热权界 \(3.3\times10^{-89}\)。下表覆盖角、顶参数和低能四次项的整个输入盒。[规范与顶流][flow] · [全塔热权界][zeros] · [区间复算][replay]

| \(k\) | \(\lambda(t_*)\) 的外包区间 |
| ---: | ---: |
| 0.030 | \([-18879794010,-2239566793]\times10^{-12}\) |
| 0.055 | \([2803287714,20036091139]\times10^{-12}\) |

固定任意一条输入轨道，规范、顶和 \(s_{rj}\) 均与 \(k\) 无关。两个正 \(k\) 对应的四次解之差满足一阶线性方程，源项为 \((k_2^2-k_1^2)\sum_{r,j}w_rP_{rj}/(16\pi^2)\)。若 \(k_2>k_1\)，从相同初值出发，积分因子公式给出 \(t>0\) 时严格正的差。两条端点解也夹住中间参数的解，保证其有限延拓至 \(t_*\)。再由参数连续依赖性，每条轨道在 \(0.030<k<0.055\) 内有唯一正根。这里逐轨道选择 \(k\)。

## 逐阈值二次项

在每组自己的物理阈值 \(\mu=M_r\) 匹配到较低能有效势，取有限项
\[
\Delta_r m_H^2=-\frac{M_r^2}{16\pi^2}\sum_jN_{rj}s_{rj}(t_r),\qquad t_r=\log(M_r/\mu_0).
\]
对每一对，两个复本的 \(M_r\) 相同，因此 \(\pm k\) 项在这个质量加权的一次和中精确相消。规范再生的各分量均同号。每个零动量组在自己的阈值取一次有限项，再求七项之和。

在 \(0\le t\le\max_r t_r<16.59\) 上，区间管给出 \(A_i=4\pi/g_i^2>10\) 和 \(z<1\)。同一个含标量和 Dirac 热权的规范流中，前两支的额外物质一圈、两圈系数均非负，进入 \(A_i'\) 时带负号。SM 这两支的两圈纯规范项也非正。于是 \(A_1'<0\)，而
\[
A_2'\le \frac{19}{12\pi}+\frac{3}{64\pi^3},\qquad
a\ge a_{\min}=\frac35(0.467453)^2,\qquad
b\ge b_{\min}=\frac{4\pi}{4\pi/(0.63811)^2+[19/(12\pi)+3/(64\pi^3)]\,16.59}
>0.3201793689.
\]
弱双重态的两分量均值消去混合项，故 \(\overline B_r\ge q^2a_{\min}^2/12+\mathbf1_{\dim r_2=2}\,9b_{\min}^2/4\)。色分量只重复计数。置 \(x=(M_r/\mu)^2\)，每组在 \(t=0\) 的 \(x\) 大于 \(20\)，在 \(t_r\) 等于 \(1\)。因此
\[
\int_0^{t_r}w_r(t)\,dt\ \ge\ \frac12\int_1^{20}\frac{e^{-x}}x\,dx\ >\ 0.10964.
\]
末式按步长 \(1/2000\) 用 \(38\,000\) 个右端点求和，该和约为 \(0.10964598988\)。各组取 \(|d|\) 的下端计算 \(M_r^2\)，乘 \(n\dim r_2\dim r_3\) 及 \(0.10964\,\overline B_{r,\min}/(16\pi^2)^2\)。表中显示向下取整到整数的单组下界，合计使用取整前的项。[群论系数][gauge] · [复算][replay]

| \(q\) | \(\dim r_2\) | \(\dim r_3\) | \(n\) | \(m_r/\mathrm{GeV}\) | \(|\Delta_r m_H^2|\) 下界 \((\mathrm{GeV}^2)\) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 2 | 3 | 10 | \(10^9\) | 487967344379577 |
| -4 | 1 | 3 | 9 | \(10^9\) | 306132167945818 |
| 2 | 1 | 3 | 9 | \(10^9\) | 19643398466646 |
| -3 | 2 | 1 | 15 | \(10^9\) | 2047275037508183 |
| 6 | 1 | 1 | 9 | \(10^9\) | 514047343558407 |
| 1 | 2 | 3 | 2 | 0 | 85348188643708 |
| -4 | 1 | 3 | 1 | 0 | 33712381345071 |

同号使七组的绝对值相加，保守和为 \(3494125861847413.343\ldots\,\mathrm{GeV}^2\)。若改用 \(V\supset-m_H^2 H^\dagger H\)，对应参数的修正改取正号。上述和保留各项在各自 \(\mu=M_r\) 的读数。

## 第一问尚需的物理输入

把一圈规范源项跑出的门户代回一圈有限匹配，在圈展开中属于更高阶。这个数是指定截断和减除方案下的逐阈值和。完整两圈匹配还需同一方案的其余两圈项、反项和阈间演化。允许独立的 Higgs 二次反项或更换低能门户迹后，净二次项可改变。极点质量须经完整匹配和电弱真空计算。第一问还需由原圆弧作用量固定 Wilson 真空、标量门户与自相互作用、低能匹配输入及相应的重场贡献。[第 39 章第一问][chapter] · [两档模型的相对角势及输入][zeros]

## 复算

在公开实验仓库的检出根目录运行。固定提交可用 git fetch origin 加下列提交号取得，已取得时可离线运行。脚本核对两份输入的 SHA-256。验证使用 Python 3.12.13、python-flint 0.9.0 和 160 位单线程 Arb。

~~~sh
pin=32a07d2270399ed20447eff0fbadfecd4c3d6b36
replay=experiments/ch39-omega-research/replay
scratch=$(mktemp -d)
for name in ch39-two-fixed-mass-actual-zeros.py ch39-adjacent-fixed-kk-coupled-two-loop-threshold-flow.py
do
    git show "$pin:$replay/$name" > "$scratch/$name" || exit
done
python3 -B "$replay/ch39-paired-critical-higgs-radiative-mass-floor.py" --source-dir "$scratch"
~~~

标准输出含末尾换行的 SHA-256 为 916c5ea54203c6d8cef041058f613539c3e24c5cc2d93b8961beea898cd06a90。

[replay]: ch39-paired-critical-higgs-radiative-mass-floor.py
[chapter]: https://github.com/the-omega-institute/trureturing-books/blob/main/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[zeros]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[flow]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-fixed-body-wilson-top-crossing.md
[gauge]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-adjacent-fixed-kk-coupled-two-loop-threshold-flow.py
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
