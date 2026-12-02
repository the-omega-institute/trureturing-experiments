# 有限周期格上相互作用正标量的 Wilson 真空障碍

有限周期格上，任意有限份整数荷复标量都可带模长相互作用，包括正或负的 Higgs 门户。若各跳跃因子在零中心扭转处无挫折，非负且具有非负实 Fourier 系数，则标量自由能在零短线角达到全局最小。全部带荷守恒流的投影绕数若生成 \(\mathbb Z\)，零角模一周唯一。对于非恒定的有限 Fourier 模型，最大支持绕数 \(H\le5{,}348{,}165\) 足以排除第 \(1665780304\)、\(2852211511\) 枚实际零点及完整正负规范匹配带上的标量驻点。[实际零点][zeros] · [完整闭窗][window] · [整数复算][replay]

## 正权展开与取等条件

取有限周期格 \(\mathbb Z^a/L\mathbb Z^a\) 或其整标记等价形式。每份复标量写为 \(\phi_{\alpha,s}=r_{\alpha,s}e^{i\theta_{\alpha,s}}\)，荷为 \(q_\alpha\in\mathbb Z\)。模长联合测度 \(d\nu(r)\) 非负、与相位及外部 Wilson 角 \(d\) 无关，吸收极坐标的径向测度、质量项、自耦合和任意仅依赖各点各场模长的相互作用。要求 \(0<Z(0)<\infty\)。例如同一点可有 \(\lambda r_{\alpha,s}^2 r_{\beta,s}^2\)，\(\lambda\) 的任一符号都适用，只要联合权满足上述积分条件。

在每条带标记的有向键 \(e:s\to t\) 上取整数提升步长 \(v_e\)，用 \(\ell\) 表示短线的整协向量。沿键的相位差是 \(\varphi_{\alpha,e}=\theta_{\alpha,t}-\theta_{\alpha,s}+2\pi q_\alpha d\,\ell(v_e)/L\)。每条键取一个参考方向，反向行走记为负电流。允许同一端点间独立的平行键。对给定模长，跳跃因子满足

\[
 K_{\alpha,e}(r;\varphi)
   =\sum_{j\in\mathbb Z} c_{\alpha,e}(r;j)e^{ij\varphi}\ge0,\qquad
 c_{\alpha,e}(r;j)=c_{\alpha,e}(r;-j)\ge0,\qquad
 \sum_j c_{\alpha,e}(r;j)=K_{\alpha,e}(r;0)<\infty .
\]

例如 \(K=e^{2Jr_{\alpha,s}r_{\alpha,t}\cos\varphi}\) 且 \(J\ge0\) 时，\(c_j=I_{|j|}(2Jr_{\alpha,s}r_{\alpha,t})\)。有限例子 \(K=(1+te^{i\varphi})(1+te^{-i\varphi})\) 的 \(c_0=1+t^2,\ c_{\pm1}=t\)，\(t\ge0\)。对几乎每组固定模长，有限条键的乘积展开绝对且一致收敛，故可先做全部相位积分，再由零角的守恒流权重和控制模长积分。

逐个积分归一化的相位测度 \(d\theta/(2\pi)\) 后，每份标量只余整数流 \(j_\alpha\)，其在每站的入流与出流相等。总提升位移 \(\sum_e j_{\alpha,e}v_e\) 属于 \(L\mathbb Z^a\)。例如把整数守恒流拆成有向闭路，每条闭路在有限格上闭合，其提升位移属于周期子格。故

\[
 w_\alpha=L^{-1}\sum_e j_{\alpha,e}v_e\in\mathbb Z^a,\qquad
 m(j)=\sum_\alpha q_\alpha\ell(w_\alpha)\in\mathbb Z,\qquad
 W_m=\int \sum_{\substack{\operatorname{div}j_\alpha=0\ (\forall\alpha)\\m(j)=m}}
             \prod_{\alpha,e}c_{\alpha,e}(r;j_{\alpha,e})\,d\nu .
\]

在固定 \(r\) 处，原级数绝对收敛，零扭转的相位积分等于全部守恒流权重之和。随后对模长用 Tonelli，得到 \(\sum_m W_m=Z(0)<\infty\)。对任意扭转，积分后各守恒流项的模仍由同一可积总和控制。反转全部整数流把 \(m\) 送到 \(-m\)，且保持权重。因此

\[
 Z(d)=\sum_m W_m e^{2\pi i m d},\qquad
 W_m=W_{-m}\ge0,\qquad
 Z(0)-Z(d)=2\sum_{m\ge1}W_m[1-\cos(2\pi m d)] .
\]

取 \(F(d)=-\log Z(d)\)，若 \(Z(d)=0\) 则取 \(F(d)=+\infty\)。自由能密度还可乘以正的归一化常数。等号恰在每个支持绕数都满足 \(md\in\mathbb Z\) 时成立。若有非零支持，令 \(g=\gcd\{|m|:m\ne0,\ W_m>0\}\)。整数线性组合给出等号集 \(d\in g^{-1}\mathbb Z\pmod1\)，即便支持无界也只需有限个生成元。如果仅有零绕数，整个角圆自由能恒定。两份荷 \(3,5\) 的短周期有限例有正支持 \(\{2,3,5,8\}\)，其 gcd 为 \(1\)，故无需 \(W_1>0\) 就可有唯一最小。

若完整标量场表中有一份单位荷场，沿其投影为 \(+1\) 的周期环取单位有向流，其它场和键取零流。只要在同一个正模长测度集上，该环允许的 \(c_{\pm1}\) 与其余键的 \(c_0\) 全严格为正，该配置便给出 \(W_1>0\)。反向环给 \(W_{-1}>0\)。仅有单位荷标签或各键分别存在正支撑，仍需核对这个联合支撑条件。

## 五步周期格的短线环与有限 \(H\) 界

用原周期基 \(E_1,\ldots,E_4\)，第五步 \(E_5=-\sum_{i=1}^4 E_i\)，短线协向量 \(\ell=e^3-e^4\)。五个正向键的投影依次为 \(0,0,1,-1,0\)。沿 \(E_3\) 正走 \(L\) 步得到 \(w=E_3\)，也可走 \(L\) 次两步字 \(E_3,-E_5\)，得到单位投影的根环 \(w=E_3-E_5\)。原短向量 \(E_3-E_4\) 可走 \(L\) 次 \(E_3,-E_4\)，在这一标记下读到 \(\ell(w)=2\)。三条环均允许反向行走。\(L=2\) 时每个点出发的 \(+E_i\) 键以起点和步标记登记。两端相同的无向端点对上有两条正向键，它们的提升不同。\(L=2\) 有 16 个点、80 条键、40 个无向端点对。沿同轴周期一去一回需要这两条独立键。[原短线拉回][short] · [有限五步格与平行键][grid] · [环向复算][replay]

若所有非零权集中于 \(|m|\le H\)，\(H\ge1\)，则在 \(0<d<1/(2H)\) 有

\[
 Z'(d)=-4\pi\sum_{m=1}^H mW_m\sin(2\pi m d)<0,\qquad
 F'(d)=\frac{4\pi}{Z(d)}\sum_{m=1}^H mW_m\sin(2\pi m d)>0.
\]

所有非零正谐波的正弦都严格为正。\(Z\) 在区间内严格递减且处处非负，因此在此开区间内严格为正。由偶性，\(F'\) 在负反射区间严格为负。整段结论是自由能沿 \(|d|\) 严格上升。

对于每个分量每条正向键只用一个 \(|j|\le1\) 的因子，守恒流公式直接给出

\[
 |m|\le \frac{1}{L}\sum_\alpha |q_\alpha|\sum_e|\ell(v_e)|
      = 2L^3\sum_\alpha |q_\alpha|.
\]

用已公开两档场表的七行 \(q=6Y\)，逐行乘弱维数、色维数及重数，再取绝对荷总和得到 \(390\)。因而这一有限跳跃选择有 \(H\le780L^3\)。在所有 \(c_0,c_{\pm1}\) 同时严格为正的模长集具有正测度时，上界可达。在每个方向为每一分量取恒定电流 \(j_{\alpha,e}=\operatorname{sgn}(q_\alpha)\ell(v_e)\)，每站沿该方向的入流、出流抵消，全部带荷投影同号相加。\(L=2\) 给 \(H\le6240\)，\(2\le L\le18\) 给 \(H\le4{,}548{,}960\)。在 \(L=19\) 时这个上界为 \(5{,}350{,}020\)，已超出下面用于全窗的统一充分界。[两档固定场表][zeros] · [五步格规范匹配][grid]

## 实际零点和闭窗的有理比较

公开全顶带的规范匹配窗为 \(93.34\le10^9|d|\le93.49\)。在其上端，纯整数检查给出

\[
 2(5{,}348{,}165)\frac{9349}{10^{11}}
 =\frac{9999998917}{10^{10}}<1
 <2(5{,}348{,}166)\frac{9349}{10^{11}} .
\]

所以对任意 \(1\le H\le5{,}348{,}165\)，包括两端在内的完整正负匹配窗都满足 \(\operatorname{sgn}(d)F'(d)>0\)。较宽的谱隙估计半径 \(9.35\times10^{-8}\) 周对应 \(H\le5{,}347{,}593\)。[全顶带闭窗][window] · [谱隙估计半径][zeros]

| 编号 | \(10^9d\) 的严格有理盒 | 该有限标量扇区的斜率 |
| ---: | ---: | ---: |
| \(1665780304\) | \((-93.3795355399,-93.3795355397)\) | \(F'(d)<0\) |
| \(2852211511\) | \((93.4152325953,93.4152325955)\) | \(F'(d)>0\) |

两个实际编号由原证书用全临界带计数差一与 Hardy \(Z\) 变号分别隔离。这里输入其固定有理角盒，只重算窗归属与斜率条件。《OMEGA MATH》所引冻结 RH 声明给出全局临界线结论。布置有限格、指定场表和跳跃并对其积分，是独立的物理模型取法。[有限编号隔离][zeros] · [OMEGA MATH][omega] · [冻结 RH][rh]

## 带两种门户符号的整数实例

取两站短周期圈，每份场沿圈有两条独立正向键，扭转每键移相 \(\pi qd\)。两份复标量的荷为 \(1,-2\)，各站各模长在 \(\{1,2\}\) 上作计数积分。令键的 \(t=2r_s r_t\)，同一份场在两键上取相同 \(t\)。各站加门户作用 \(\sigma\log 2\,r_{1,s}^2r_{2,s}^2\)，取 \(\sigma=\pm1\)。\(\sigma=+1\) 时把每站权乘以常数 \(2^{16}\)，使两种符号的所有联合模长权均为正整数。这个整体归一化对角力无影响。

相位积分使同一份场的两键取相同 \(j_\alpha\in\{-1,0,1\}\)。\(j_\alpha=0\) 的两键权为 \((1+t^2)^2\)，\(j_\alpha=\pm1\) 的两键权为 \(t^2\)。对两站的模长及两个电流分别求和，按 \(m=j_1-2j_2\) 分箱，得到

| 门户符号 | \(W_0\) | \(W_1\) | \(W_2\) | \(W_3\) |
| ---: | ---: | ---: | ---: | ---: |
| \(+1\) | 10,922,164,330,753 | 1,060,355,584,064 | 991,602,548,800 | 68,753,035,264 |
| \(-1\) | 76,672,993,930,500,676 | 1,179,137,480,985,296 | 1,161,540,932,594,320 | 17,596,548,390,976 |

每行 \(W_{-m}=W_m\)，\(H=3\)，且 \(W_1>0\)。在两条匹配闭段中，利用 \(Z(d)\le Z(0)\)、\(\sin(2\pi|d|)\ge4|d|\) 和 \(\pi>3\)，只留 \(m=1\) 项便得 \(\operatorname{sgn}(d)F'(d)>48 W_1|d|/Z(0)>6.49\times10^{-8}\)。此力界只使用表中的整数和窗的有理端点。作为取等对照，仅留荷 \(-2\) 场时 \(W_0=4828,\ W_{\pm2}=100\)，自由能在零与半周同取最小。[整数复算][replay]

## Bessel 尾和完整作用的缺口

Bessel 跳跃若在单位投影周期环上严格为正，同一环可承载任意整数流，因而绕数支持无界。全局最小与 gcd 公式仍成立。归一化 \(p_m=W_m/Z(0)\)，若 \(\sum_m m^2 p_m<\infty\)，则曲率可由一致收敛逐项计算，

\[
 F''(0)=(2\pi)^2\sum_m m^2p_m .
\]

有非零支持即严格为正，并由连续性给出某个零角邻域内的正曲率。要把这一结论扩展到整个数值窗，需要额外的矩或尾界。例如可分开控制 \(m\le K\) 的正弦与 \(m>K\) 的带权尾。

已有自由周期标量的热迹和行列式工作来自 Gaussian 谱，已有全圆证书约束原自由物质势的径向驻点。原角势恢复力证书还在同一规范窗给过完整一圈模型的角导数。这里的结论通过相位积分覆盖带模长相互作用的正标量扇区，包括非零门户。将带相互作用的这个扇区放进同一作用并维持规范热权匹配仍需证明。原五座味 Dirac 塔的有号绕行、动态规范耦合可能引入的挫折或非正跳跃，以及依赖相位的 Yukawa 项都需各自的符号与角力证明。给定首钟联络后还须由完整作用决定允许的 \(d\) 变分、其它角力、味联络基线及角与半径的联合稳定性。[既有反磁规范阈值][diamagnetic] · [有限 Gaussian 角序][free-grid] · [原一圈角恢复力][force] · [全圆径向排除][radial]

## 复算

在本目录运行下面任一命令。程序只使用 Python 标准库，复算固定有理角盒、两个 \(H\) 上界、五步格的单位根环和平行键、两种门户的整数权及 gcd 取等例。[复算入口][replay]

~~~sh
python3 -B ch39-interacting-positive-currents-and-actual-angle-vacuum.py
python3 -B -O ch39-interacting-positive-currents-and-actual-angle-vacuum.py
~~~

[replay]: ch39-interacting-positive-currents-and-actual-angle-vacuum.py
[zeros]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[window]: https://github.com/the-omega-institute/trureturing-experiments/blob/7f4c9b98acecfca2941363d08aa7847fdd52ad91/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-full-top-extended-joint-box.md
[short]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-hypercharge-from-native-short-flavor-line.md
[grid]: https://github.com/the-omega-institute/trureturing-experiments/blob/1af6cce848cc66de19429c0d2bf88d2547f73453/experiments/ch39-omega-research/replay/ch39-finite-scalar-grid-retains-two-zero-full-top-gauge-window.md
[free-grid]: https://github.com/the-omega-institute/trureturing-experiments/blob/1af6cce848cc66de19429c0d2bf88d2547f73453/experiments/ch39-omega-research/replay/ch39-all-finite-cyclic-a4-grids-scalar-angle-order.md
[diamagnetic]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-diamagnetic-gauge-threshold-floor.py
[force]: https://github.com/the-omega-institute/trureturing-experiments/blob/1af6cce848cc66de19429c0d2bf88d2547f73453/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-short-line-restoring-force.md
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
