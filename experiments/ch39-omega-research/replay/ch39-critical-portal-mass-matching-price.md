# 第 39 章第一问：临界门户的重标量质量匹配代价

在两档体质量、五座 Dirac 塔及同一热权跑动的模型内，固定 \(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\) 和 \(t_\star=26.90320645\)，其中 \(t=\log(\mu/(1\,\mathrm{TeV}))\)。取 \(9.334\times10^{-8}\le |d|\le9.349\times10^{-8}\) 周，覆盖第 \(1665780304\) 与第 \(2852211511\) 枚 ζ 零点的公开差钟包围。全带 \(y_t(1\,\mathrm{TeV})\in[0.8573,0.8659]\) 均纳入复算。若要求 \(\lambda(t_\star)=0\)，则至少一个 1 TeV 本征门户的绝对值大于 \(0.02408\)。这个本征分量在其标量零模质量处的单个有限匹配绝对值大于 \(1.02\times10^{15}\,\mathrm{GeV}^2\)。若所有分量在 1 TeV 共用一个正门户，则所有匹配同号，逐模绝对值相加大于 \(1.35\times10^{18}\,\mathrm{GeV}^2\)。[两枚实际编号与规范流][zeros] · [区间复算](ch39-critical-portal-mass-matching-price.py)

## 同一截断中的门户检验

以 \(x=H^\dagger H\) 及 \(V_H=-m_H^2x+\lambda x^2\) 约定符号。取 SM 顶近似的一圈四次方程及公开的两圈规范、一圈顶流。输入为 \(g(1\,\mathrm{TeV})=(0.467453,0.63811,1.0583)\) 和 \(\lambda(173.34\,\mathrm{GeV})\in[0.125,0.128]\)。后者是本诊断的运行耦合输入。四次方程在 1 TeV 以下取 SM 项，自 1 TeV 起保留下面的加性门户源和一圈门户平方项。标量质量及门户初值是模型参数。门户的乘性跑动、额外 Yukawa、其他直接标量相互作用和高圈修正均设为零。[规范与顶系数][flow]

对复标量固定 Higgs 背景后，令 \(\kappa_{r,j}\) 为 \(x\) 在该分量质量平方中的系数。记 \(u=g_Y^2=(3/5)g_1^2,\ v=g_2^2,\ Y_r=q_r/6\)。本截断取
\[
\frac{d\kappa_{r,j}}{dt}=\frac{w_r(t) B_{r,j}(t)}{16\pi^2},
\qquad
B_{r,\pm}=3Y_r^2u^2+\frac94v^2\pm3Y_ruv .
\]
弱单态只保留 \(B_{r,0}=3Y_r^2u^2\)。把规范玻色子背景质量平方记为 \(\mathcal M_V^2\)。一圈规范源取自 \(3\operatorname{tr}[(\mathcal M_V^2)^2]/(32\pi^2)\) 中的 \(xS^\dagger S\) 项。纯弱项用 \(\{T^a,T^b\}=\delta^{ab}/2\)，混合项用 \(12Y_r uv\,(H^\dagger T^aH)(S^\dagger T^aS)/(16\pi^2)\)。选 \(H^\dagger T^3H=x/2\) 后，弱双态的 \(T^3\) 本征值为 \(\pm1/2\)，给出混合项的两个符号。两个符号的源各自严格为正，因为 \(B_{r,\pm}=3(Y_ru\pm v/2)^2+3v^2/2\)。这里三种弱双态场表行各有两个本征通道，四种弱单态行各有一个，共十个。颜色与场份数进入每条本征通道的重数 \(n_{r,j}=N_r\dim r_3\)。

设 \(z=y_t^2\)，则程序积分的四次方程为
\[
16\pi^2\lambda'=24\lambda^2+(12z-9v-3u)\lambda
+\tfrac38[2v^2+(v+u)^2]-6z^2
+\sum_{r,j} n_{r,j}w_r\kappa_{r,j}^2 .
\]
若所有 \(|\kappa_{r,j}(0)|\le0.02408\)，则每个时间步上用正源积分的外向上界 \(D_{r,j}\) 作 \(|\kappa_{r,j}(t)|\le0.02408+D_{r,j}\)。四次方程按一维 ODE 比较取初值与门户强迫的上包络。在每步起点取上端标量值，再以时间管内的导数积分推进这个上端，覆盖步内所有允许的门户强迫。规范、顶和四次用 Arb 首次退出时间管包住每步，步长至多 \(1/512\)。在整个角盒及顶带，得到 \(\lambda(t_\star)<-0.00069\)。因此 \(0.02408\) 可用于逐本征分量初值的必要条件，实际最小初值还可更高。这个检验使用逐步的 \(B_{r,j}\) 包围直到 \(t_\star\)。

## 截止各自质量的曝光

令 \(a=(M_{\rm KK}/\mu)^2\)。周期标量的 \(w_r(t)\) 是整个动量塔的热迹。零动量层的平方质量为
\[
M_r^2=m_r^2+2(q_rM_{\rm KK}d)^2,\qquad
w_{r,0}(t)=e^{-M_r^2/\mu^2}.
\]
令 \(t_r=\log(M_r/(1\,\mathrm{TeV}))\)。由 \(s=M_r^2/\mu^2\)，
\[
\int_0^{t_r}w_{r,0}(t)\,dt
=\frac12\int_1^{M_r^2/(1\,\mathrm{TeV})^2}e^{-s}\frac{ds}{s}
<\frac{E_1(1)}{2}=0.109691967197\ldots<0.11.
\]

对 \(n\ne0\)，三角不等式给 \(Q[n+q_rde]\ge0.99Q[n]\)，而 \(Q[n]=|n|^2+(\sum_i n_i)^2\ge\sum_i|n_i|\)。设 \(z_a=e^{-0.99a}\)。每行的非零动量总热权由 \((1+2z_a/(1-z_a))^4-1\) 控制。该上界随 \(\mu\) 增加。以最大的 \(t_r<16.59\) 乘终点热权上界，得到各行非零动量曝光小于 \(10^{-670000000000}\)。同一格和界也在 \(t_\star\) 计算，彼处各标量非零动量热权小于 \(4\times10^{-737}\)。原五座 Dirac 塔通过规范流进入计算。复算沿用公开半角色谱隙 \(s(h)>0.12\) 与 \(K_\theta(5)<4.1\)，检查位移后的平方隙大于 \(0.11999\)，因而每座 Dirac 塔在 \(t_\star\) 之前的热权小于 \(3.3\times10^{-89}\)。[半角色谱隙][gap] · [全塔场表与两档质量][zeros]

| \(q_r\) | 体质量（GeV） | 份数 | 弱维数 | 色维数 | \(M_r\) 约值（\(10^9\,\mathrm{GeV}\)） | 至自身质量的 \(B\) 上界 |
| ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 1 | \(10^9\) | 10 | 2 | 3 | 2.823–2.828 | \(0.348108,\ 0.401493\) |
| −4 | \(10^9\) | 9 | 1 | 3 | 10.607–10.625 | \(0.034925\) |
| 2 | \(10^9\) | 9 | 1 | 3 | 5.373–5.383 | \(0.008498\) |
| −3 | \(10^9\) | 15 | 2 | 1 | 7.983–7.996 | \(0.466376,\ 0.306221\) |
| 6 | \(10^9\) | 9 | 1 | 1 | 15.871–15.898 | \(0.080329\) |
| 1 | 0 | 2 | 2 | 3 | 2.640–2.645 | \(0.348108,\ 0.401493\) |
| −4 | 0 | 1 | 1 | 3 | 10.560–10.578 | \(0.034919\) |

双态列按公式中的 \((-,+)\) 排列，保留 \(Y_r\) 的符号。所有 \(B_{r,j}\) 在 \(1\,\mathrm{TeV}\le\mu\le \max_r M_r<1.6\times10^{10}\,\mathrm{GeV}\) 的时间管内均小于 \(0.4664\)。用较松的 \(B<1\) 和两项曝光可得
\[
0\le\kappa_{r,j}(t_r)-\kappa_{r,j}(0)
<\frac{E_1(1)/2+10^{-670000000000}}{16\pi^2}
<0.0007 .
\]
\(B<1\) 在这里用于质量以下的漂移积分。四次端点检验使用直到预选尺度的独立时间管逐步求值。

## \(\overline{\mathrm{MS}}\) 的有限二次项

单个复分量在常数 Higgs 背景中的一圈势贡献是
\[
\Delta V(x)=\frac{(M_r^2+\kappa_{r,j}x)^2}{32\pi^2}
\left[\log\frac{M_r^2+\kappa_{r,j}x}{\mu^2}-\frac32\right].
\]
对 \(x\) 在零处微分，得到势中 \(x\) 的系数
\[
\frac{\kappa_{r,j}(\mu)M_r^2}{16\pi^2}
\left[\log\frac{M_r^2}{\mu^2}-1\right].
\]
因此在 \(\mu=M_r\) 积出该分量时，有限项对 \(m_H^2\) 的匹配为 \(+\kappa_{r,j}(M_r)M_r^2/(16\pi^2)\)，绝对值为 \(|\kappa_{r,j}(M_r)|M_r^2/(16\pi^2)\)。这一步使用单个零模的 \(\overline{\mathrm{MS}}\) 有限系数。热权用于前面的连续跑动。对 \(x^2\) 的一圈项在 \(\mu=M_r\) 只含消失的对数。

最轻零模来自无体质量的 \(q=1\) 行，满足 \(M_{\min}^2>6.96\times10^{18}\,\mathrm{GeV}^2\)。任一 \(|\kappa(1\,\mathrm{TeV})|>0.02408\) 的通道，匹配时都有 \(|\kappa(M_r)|>0.02408-0.0007=0.02338\)。乘最轻平方质量给出所述单复分量下界。若公共初值为正，源使所有分量在匹配时仍大于 \(0.02408\)。精确重数给出 168 个复零模及
\[
\sum_r N_r\dim r_2\dim r_3\,M_r^2
=153\times10^{18}\,\mathrm{GeV}^2+2\cdot1254\,(M_{\rm KK}d)^2 .
\]
用该和乘 \(0.02408/(16\pi^2)\) 得到所述同号绝对值和的下界。各项均在自身的 \(\mu=M_r\) 求值。要得到共同低能尺度的二次参数或极点质量，还需运行各匹配项、给定高能二次参数和其余有限阈值，并确定电弱真空。允许符号不同的门户时，代数和可以有抵消。

冻结 RH 提供经典 ζ 非平凡零点在临界线的全局定理。此处的两个有限角盒源于独立的计数与 Hardy 变号证书。谱、门户截断和低能运行边界属于物理输入。由原作用量导出这些门户、完整有限阈值以及能选择该 Wilson 角的真空动力学，仍属第 39 章第一问。[OMEGA MATH][omega] · [冻结 RH][rh] · [有限算术证书][zeros] · [第一问][book]

## 复算

从实验仓库根目录运行。Python 3.12.13、python-flint 0.9.0、FLINT 3.6.0，Arb 128 位单线程。JSON 的 \(\mathrm{GeV}\) 区间与末尾的匹配界可直接读取。整数键中的 \(\mathrm{e6}\) 代表乘 \(10^6\) 后向外取整的端点。

~~~sh
path=experiments/ch39-omega-research/replay/ch39-critical-portal-mass-matching-price.py
python3 -B "$path" > portal-mass-matching.json
python3 -B -O "$path" | cmp portal-mass-matching.json -
shasum -a 256 portal-mass-matching.json
~~~

含末尾换行的标准输出 SHA-256 为 `15682225de7c7e2928e72866260b9c5614a63982bca2681e73521deeff744682`。

[zeros]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[flow]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-fixed-body-wilson-top-crossing.md
[gap]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-small-wilson-angle-excludes-all-common-matching-windows.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[book]: https://github.com/the-omega-institute/trureturing-books/blob/main/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
