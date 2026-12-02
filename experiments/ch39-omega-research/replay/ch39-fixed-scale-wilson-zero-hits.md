# 两圈固定能标的非零 Wilson 角与实际零点命中

取书库 #5520 的原双钟及短线 \(b=de\)，\(e=(0,0,1,-1)\)。使用自旋 \(0011\)、原五座 Dirac 塔、九个完整周期复标量家族和八个周期弱双重态，不加补偿角色。共同 \(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)，家族体质量 \(10^9\,\mathrm{GeV}\)，双重态体质量是原一圈零角匹配定义的同一精确数，落在 \((13673.79465,13673.79467)\,\mathrm{GeV}\)。固定 \(\mu_0=10^3\,\mathrm{GeV}\) 及 \(g(\mu_0)=(0.467453,0.63811,1.0583)\)。[书库 #5520][book] · [纯规范交点][gauge] · [含顶交点][top] · [体质量定义][body]

对每一种处方，使用表中事先给定的十进制 \(t_0=\log(\mu/\mu_0)\) 和正中心 \(d_0\)。共同半径 \(\rho=10^{-14}\) 周。对每个允许的稳定味联络 \(A\)，只要 \(|d-d_0|\le\rho\) 或 \(|d+d_0|\le\rho\)，该处方在同一个固定 \(\mu=\mu_0e^{t_0}\) 上满足下表。含顶行采用整个 \(y_t(\mu_0)\in[0.8573,0.8659]\)，一个角与一个联络同时覆盖这段输入。\(A_i=4\pi/g_i^2\)，\(\Delta=\max A_i-\min A_i\) 为无量纲绝对差。区间证书包含角条带两个端点。[区间复算][replay]

| 处方 | \(t_0\) | \(d_0\)（周） | \(\mu\)（GeV，近似） | 每支 \(A_i\) | \(\Delta\) 严格上界 |
| --- | ---: | ---: | ---: | --- | ---: |
| 两圈纯规范流 | 24.772335 | \(5.06873\times10^{-12}\) | \(5.734405423031087\times10^{13}\) | \((28.1805,28.1830)\) | \(0.000440\) |
| 两圈规范流与一圈 SM 顶流 | 24.772211 | \(5.17585\times10^{-12}\) | \(5.733694400842918\times10^{13}\) | \((28.197,28.204)\) | \(0.000502\) |

三支 \(g_i\) 都在 \((0.6674,0.6680)\)。周期弱双重态的零动量几何质量在纯规范条带为 \(429\) 至 \(432\,\mathrm{TeV}\)，在含顶条带为 \(438\) 至 \(441\,\mathrm{TeV}\)。这是同一个体质量加上各自的角动量位移。家族五种荷的质量也分别位移，体质量保持 \(10^9\,\mathrm{GeV}\)。[区间复算][replay]

## 逐荷全谱与逆耦合差

令 \(t=\log(\mu/\mu_0)\)、\(a=(M_{\rm KK}/\mu)^2\)，\(Q[n]=|n|^2+(\sum_i n_i)^2\)。五个家族成员取 \(q=1,-4,2,-3,6\)，额外弱双重态取 \(q=3\)，零动量热权为
\[
 k_q(t,d)=\exp\!\left[-e^{-2t}\big((m_q/\mu_0)^2+2q^2(M_{\rm KK}/\mu_0)^2d^2\big)\right].
\]
逐表示生成一圈 \(b\) 和两圈 \(B\) 并乘各自热权，Dirac 五塔也逐表示计算。共同热权方程是
\[
 A_i'=-\frac{b_i}{2\pi}-\frac{\sum_j B_{ij}/A_j}{8\pi^2}+\frac{c_i z}{32\pi^3},\qquad
 (\log z)'=\frac{(9/2)z-4\pi\sum_j d_j^t/A_j}{8\pi^2}.
\]
纯规范处方省去 \(z\) 及其反馈。含顶处方取 \(z=y_t^2\)、\(c=(17/10,3/2,2)\)、\(d^t=(17/20,9/4,8)\)。在整段 \([0,t_0]\) 的同一状态中直接积分 \(P=5A_1-3A_2-2A_3\) 和 \(D_{23}=A_2-A_3\)。于是 \(D_{12}=(P-2D_{23})/5\)、\(D_{13}=(P+3D_{23})/5\)。\(P\) 的直接顶项严格消去，联合流经 \(A_i\) 反馈的效应仍在。各列是绝对值的严格上界。[纯规范流与群系数][gauge] · [含顶方程与区间推进][top] · [区间复算][replay]

| 处方 | \(|P|\) | \(|D_{12}|\) | \(|D_{23}|\) | \(|D_{13}|\) |
| --- | ---: | ---: | ---: | ---: |
| 纯规范 | \(3.2\times10^{-5}\) | \(1.83\times10^{-4}\) | \(4.40\times10^{-4}\) | \(2.71\times10^{-4}\) |
| 含顶 | \(4.9\times10^{-5}\) | \(2.11\times10^{-4}\) | \(5.02\times10^{-4}\) | \(3.11\times10^{-4}\) |

给每种处方各自使用完整 \([0,t_0]\) 的热尾。令 \(s_q=\sqrt2|q|(d_0+\rho)\)。对 \(n\ne0\)，有 \(Q[n+qde]\ge(1-s_q)^2Q[n]\) 且 \(Q[n]\ge|n|_1\)。于是标量非零动量的全尾小于等于 \(8x_q(1+x_q^2)/(1-x_q)^4\)，其中 \(x_q=e^{-a(1-s_q)^2}\)。半角色的稳定联络统一平方根谱隙大于 \(\sqrt{0.12}\)。位移的算子范数至多 \(s_q\)，热迹在 \(a=5\) 小于 \(4.1\)，故单座 Dirac 塔的完整权不超过 \(4.1e^{-(a-5)(\sqrt{0.12}-s_q)^2}\)。两种热权都用各处方的 \(a(t_0)\) 向上界定，再逐荷以 \(|b|\) 与 \(|B|\) 的投影系数传入五行。纯规范的标量尾和 Dirac 塔分别小于 \(3.14\times10^{-52828}\) 与 \(2.92\times10^{-6339}\)，含顶分别小于 \(2.48\times10^{-52841}\) 与 \(7.81\times10^{-6341}\)。真流与保留零动量标量的流，在已验证的 \(A_i>10\) 时间管内逐行强迫差小于 \(10^{-100}\)。一圈顶流的 \(\log z\) 行没有直接强迫差。Taylor 步按首次退出及 Lipschitz 界 \(1/4\) 加入全塔误差，单独由热尾造成的整个时间段误差小于 \(10^{-95}\)。标量的动量反演和费米子绕行的实系数给出完整热权的 \(d\mapsto-d\) 对称性。[半角色谱隙][gap] · [原费米子相对势 dd3e074][fermion] · [区间复算][replay]

在每个相同联络 \(A\) 上，用一圈同参考相减的四维 Wilson 势，既有界给出 \(0.0081858d^2<(V_A(de)-V_A(0))/M_{\rm KK}^4<105d^2\)。两条纯规范带的此差严格在 \((2.09\times10^{-25},2.71\times10^{-21})\)，两条含顶带在 \((2.18\times10^{-25},2.83\times10^{-21})\)。这是同一联络内的正角代价。两圈规范跑动的全塔证书针对给定热插值方程。完整有质量两圈阈值、含相互作用的 Wilson 势和跨联络的共同能量基线仍缺。要从作用选出这一小能差所对应的角或整数，还需要控制这些项，或用独立动力学证明角选择。[原相对势][fermion] · [方向势差界][top] · [复算][replay]

## 平移的有限三角权

写 \(\theta_D=\arccos(1-D/1734)\)，\(a_u=(\theta_{724}-\theta_{244})/(2\pi)\)，\(v=(\theta_{804}-\theta_{724})/(2\pi)\)。实纵坐标 \(\gamma\) 产生 \(u=a_u\gamma\bmod1\) 和 \(d=-v\gamma\bmod1\)，第二个取最近整数代表。所有 \(u\not\equiv0,1/2\bmod1\) 给原相邻步对的稳定 Serre 族联络。对四个中心 \(\xi\in\{\pm5.06873\times10^{-12},\pm5.17585\times10^{-12}\}\)，各用一个从 5f3bf1a0 平移来的权
\[
 L=2\times10^{14},\quad r=40/L^2=10^{-27},\qquad
 P_L(x)=\sum_{j\in\mathbb Z}(L-|j|)_+e^{2\pi ijx},\qquad
 H_\xi(u,d)=\sin^2(2\pi u)[r-(1-\cos(2\pi(d-\xi)))]|P_L(d-\xi)|^2 .
\]
\(H_\xi>0\) 强制 \(u\) 稳定且 \(\operatorname{dist}(d,\xi)<\arcsin\sqrt{r/2}/\pi<7.118\times10^{-15}<\rho\)。任意点上 \(H_\xi\le40L^2\)。[原稳定域][stability] · [5f3bf1a0 的零角计数][moving] · [有限常数复算][replay]

写 \(H_\xi=\sum_{j,\ell}c_{j,\ell}^{(\xi)}e^{2\pi i(jd+\ell u)}\)。平移仅将 \(c_{j,\ell}^{(0)}\) 乘 \(e^{-2\pi ij\xi}\)，故零频系数、Fourier 绝对和与频率支撑完全保留。支撑在 \(|j|\le2L,\ \ell=0,\pm2\)。令 \(a_j=(L-|j|)_+\)，则 \(\sum a_j=L^2\)、\(\sum a_j^2=L(2L^2+1)/3\)、\(\sum(a_{j+1}-a_j)^2=2L\)、\(\sum|a_{j-1}-2a_j+a_{j+1}|=4\)。因此 \((1-\cos(2\pi x))P_L(x)\) 的 Fourier 绝对和为 \(2\)，\((1-\cos(2\pi x))|P_L(x)|^2\) 的绝对和至多 \(2L^2\)，常系数为 \(L\)。首钟正弦平方的常系数为 \(1/2\)、绝对和为 \(1\)。这给出
\[
 c_0=\tfrac12[rL(2L^2+1)/3-L]>(77/6)L,\qquad M_H=\sum|c_{j,\ell}^{(\xi)}|\le42L^2.
\]
符号平移无需在极高零点上求相位差。实际字符频率 \(\lambda=2\pi(\ell a_u-jv)\) 满足 \(0.01<|\lambda|<2.3\times10^{13}\)（非零字符）。下界使用 \(2\pi v\in(.055,.056)\) 及 \(2a_u/v\in(14.80,14.81)\)，上界使用 \(2\pi a_u<.413\) 和支撑上限。[5f3bf1a0 的有限系数公式][moving] · [外向区间][replay]

## 每一个显式移动窗

取 \(h=\exp(4\times10^{13})\)、\(W=2\times10^{19}h\)、\(B\ge B_{\min}=\exp(2\times10^{17})\)。对每个实中心 \(B\)，闭窗 \([B-W,B+W]\) **每个符号条带**都有严格多于 \(h\log B/(8L)\) 枚计重的正非平凡零点。每种处方两条带合计严格多于 \(h\log B/(4L)\)，四条带的并集严格多于 \(h\log B/(2L)\)。同一个零点以该编号的实际 \(A(u)\) 达到表中该处方的容差。含顶的编号覆盖全部顶值，无需重新选编号或移动尺度。经典 RH 在这里将 Guinand–Weil 和中的非平凡零点放到临界线实纵坐标。Omega Math 引用的冻结模块给出 `riemannHypothesis` 与 `riemannZeta_eq_zero_re`。移动窗界及物理传递是下述书面证明和区间复算。[Omega Math 第十五章][omega] · [经典 RH 冻结声明][rh] · [显式公式与尾项原估计][moving]

令 \(f(t)=\operatorname{sinc}^2((t-B)/h)\)，\(f(B)=1\)。变换 \(\widehat{f}(s)=\int_{\mathbb R}f(t)e^{-ist}dt\) 为 \(\pi h e^{-iBs}(1-h|s|/2)_+\)。写 \(g_\lambda(t)=f(t)e^{i\lambda t}\)，其变换平移为 \(\widehat f(s-\lambda)\)。对整条频带统一有
\[
 \left|\sum_\gamma g_\lambda(\gamma)
      -\mathbf1_{\lambda=0}\,\frac{h\log B}{2}\right|<20h .
\]
求和按重数含正负纵坐标。核在每个固定水平条带按 \((1+|\Re t|)^{-2}\) 衰减，满足 Guinand–Weil 的应用条件。零频没有素数幂。对非零频率，最多一支素数项进入宽 \(4/h\) 的对数支撑。对应正实 \(n\) 的区间长至多 \(4e^{|\lambda|+2/h}/h<1\)，所以最多一项，含可能的精确共振。用 \(\Lambda(n)/\sqrt n\le2/e\) 得误差小于 \(h\)。两个极点项的模和至多 \(2(h/B)^2e^{1/h+|\lambda|/2}<h\)。Gamma 项抽出 \(\log B\) 后只有零频保留主项。由 digamma 递推和 Euler 求和有 \(|\Re\psi(1/4+it/2)-\log(2+|t|)|<7\)。中心 \(|t-B|\le B/2\) 的 \(|\log((2+|t|)/B)|<2\)，尾部该对数的绝对积分以 \(f\) 加权至多 \(4h^2(\log B+\log 2+1)/B<h\)。因此 Gamma 余量小于 \(6h\)。这些不等式用上面统一的频率界及 \(\log h=4\times10^{13}\)、\(\log B\ge2\times10^{17}\)。[Guinand–Weil 公式及各项推导][moving]

BPT 计数界推出任意实闭单位窗 \([x,x+1]\) 至多 \(100\log(2+|x|)\) 枚，含端点和重数。以离中心至少 \(W+k\) 的单位窗覆盖尾部两侧，用 \(f(t)\le h^2/(t-B)^2\)。置 \(x_k=W+k\)，有 \(3+B+x_k\le3B(x_k/W)\)、\(\sum_k x_k^{-2}\le2/W\)、\(\sum_k x_k^{-2}\log(x_k/W)\le3/W\)。后两式由积分比较，第二式可用 \(\log y\le\sqrt y\) 处理。于是 \(\sum_{|\gamma-B|>W}f(\gamma)<800h^2\log B/W\)。合并字符与尾项，
\[
 \sum_{|\gamma-B|\le W} f(\gamma)H_\xi(u(\gamma),d(\gamma))
   > h\log B\left(\frac{c_0}{2}-\frac{20M_H}{\log B}-\frac{800M_H}{W/h}\right)
   > 5Lh\log B.
\]
最后括号除以 \(L\) 后大于 \(77/12-0.840-0.336>5\)。去掉非正项，再除以每项最大权 \(40L^2\)，得所述计重下界。因 \(B>2W\)，所得纵坐标全为正。首次命中可以放在 \([B_{\min}-W,B_{\min}+W]\)。此界给出有效存在区间，未逐枚隔离其中的零点或给出首枚命中的精确序号。[BPT 的单位窗及绝对尾估计][moving] · [有限常数复算][replay]

## 密度和精确交点的量词

每条认证带的宽为 \(2\rho=2\times10^{-14}\) 周，剔除 \(u=0,1/2\) 不改变 Haar 面积。四条带互不相交。最接近的两个中心相差 \(1.0712\times10^{-13}\) 周，大于 \(2\rho\)。所以每种处方的两带 Haar 面积为 \(4\times10^{-14}\)，四带并集为 \(8\times10^{-14}\)。已有计重纵坐标的双钟 Weyl 等分布定理，差钟是原第二钟减首钟的反号，坐标变换为整数可逆变换。各带边界零测，故这些也是认证集合的自然密度。两处方的认证编号集合交集为空。认证带以外是否还有同时达到两种数值阈值的编号未判定。[双钟 Weyl 等分布][density]

既有连续角根结论的量词是每个固定 \(A\) 和每个允许顶值各有正负见证，\(\mu\) 与 \(d\) 可随输入取值。这里固定质量、两套各自的 \(\mu\) 与中心，统一控制每带内所有角、所有允许 \(A\) 和含顶全带的严格非零容差。关于连续根的唯一性、实际编号恰中等式、完整作用的真空选择均仍待证明。[纯规范交点][gauge] · [含顶交点][top]

## 复算

在源码目录或公开 ZIP 的解包根目录安装 python-flint 0.9.0，分别运行两种模式。程序固定公开源的 SHA-256，并以 256 位 Arb 和精确有理数重新验证体质量括区间、逐荷全谱界、直接积分的差和移动窗常数。[复算源码][replay] · [公开 ZIP][zip]

~~~sh
python3 -B ch39-fixed-scale-wilson-zero-hits.py
python3 -B -O ch39-fixed-scale-wilson-zero-hits.py
~~~

[book]: https://github.com/the-omega-institute/trureturing-books/pull/5520
[fermion]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[gauge]: ch39-periodic-scalars-fixed-mass-two-loop-wilson.md
[top]: ch39-fixed-body-wilson-top-crossing.md
[body]: ch39-periodic-scalars-zero-wilson-crossing.md
[gap]: ch39-small-wilson-angle-excludes-all-common-matching-windows.md
[stability]: ch39-adjacent-serre-real-phase-separation.md
[moving]: ch39-periodic-scalars-moving-zero-window.md
[density]: ch39-dilated-zero-phase-independence.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[replay]: ch39-fixed-scale-wilson-zero-hits.py
[zip]: ../ch39-omega-math-replay.zip
