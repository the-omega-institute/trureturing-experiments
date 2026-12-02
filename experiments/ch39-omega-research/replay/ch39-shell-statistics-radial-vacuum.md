# 壳统计作用下六枚规范候选的角向与径向联合排除

在参考 KK 尺度 \(M_0=2\times10^{16}\,\mathrm{GeV}\) 处，固定原五座 Dirac 味塔、自旋 \(0011\)、七行两档普通周期复标量、零标量 VEV 与各自的稳定味联络。取短线 \(b_{\rm W}=d(0,0,1,-1)\)，\(d\) 以周计。加入下述壳统计项和三个八维局部项后，原六枚通过全顶带规范容差的实际零点均无法成为 Minkowski 或 de Sitter 联合局部极小。低、中四枚若角向驻定，非负能量径向驻点的曲率严格为负。外支两枚有严格向零角的下降方向。结论对每个 \(T>0\)、\(a,c\in\mathbb R\)、\(b\ge0\) 成立，也覆盖固定实际素数相位和固定正权的有限单位酉相位分布。[六枚全顶带匹配][six] · [原外支证书][outer] · [局部项与径向动能][eh] · [复算][replay]

## Einstein 势和半径导数

写 \(\sigma=\log(R/R_0)\)、\(M=M_0 e^{-\sigma}\)、\(\kappa=M_0^{-8}\)。体积比 \(f=e^{4\sigma}\)，\(g_E=f g_J\)，故 \(V_E=f^{-2}V_J\)。八维局部真空、纯内部 \(F^2\) 和 \(F^4\) 的 Jordan 内积分依次按 \(R^4,R^0,R^{-4}\) 缩放。用 \(f^{-2}=(M/M_0)^8\) 换算，三项成为 \(aM^4,bM^8,cM^{12}\)。固定形状、标记丛上的味联络、各物理体质量和其它场。取局部系数与 \(M,d\) 独立，正 Yang–Mills 中项给 \(b\ge0\)。固定正八维 Einstein–Hilbert 系数时，四维两导数动能的呼吸规范场为 \(\phi=\sqrt{12}M_{\rm Pl}\sigma\)。[标架、动能与局部项][eh]

以 \(U\) 表示原物质绕行势，\(W\) 表示新增统计势，总势为 \(V=aM^4+bM^8+cM^{12}+U+W\)。令 \(D=\partial_{\log M}\)、\(P=(D-4)(D-12)=D^2-16D+48\)。\(P\) 对三个局部项的乘数依次是 \(0,-16,0\)。在 \(DV=0\) 处有

\[
D^2V=-48V-16bM^8+\kappa M^{12}\left[-\mathcal B+\frac{PW}{\kappa M^{12}}\right],
\qquad
\mathcal B=-\frac{PU}{\kappa M^{12}}.
\]

即使局部项已补足径向一阶力，只要括号严格为负，\(V\ge0\) 处就有一个负的径向 Hessian 方向。\(D^2V/(12M_{\rm Pl}^2)\) 是该规范方向的曲率。若还保留正定动能的其它场，该方向给广义质量矩阵最小本征值的 Rayleigh 上界。[径向消元][eh]

## 153 个正质量复分量的径向下界

五行重档的内部复分量数为 \(60,27,27,30,9\)，各有固定体质量 \(m=10^9\,\mathrm{GeV}\)，最大绝对六倍超荷为 6。两行零质量标量与无八维体质量费米塔的绕行势按 \(M^{12}\) 缩放，\(P\) 消去这些固定角项。四维外动量高斯积分给 \(M^4/(16\pi^2)\)。在无量纲固有时 \(\tau\) 的积分里，五步环面 \(G_0=I_4-\mathbf1\mathbf1^{\mathsf T}/5\) 的行列式为 \(1/5\)，Poisson 绕行系数为 \(\pi^2 e^{-\ell_{\rm w}/\tau}/(\sqrt5\,\tau^2)\)。其中

\[
q_*(w)=w^{\mathsf T}G_0 w,\qquad
\ell_{\rm w}=\pi^2q_*(w),\qquad \ell=w_3-w_4.
\]

乘上 Weyl 因子得一个复标量的 \(U\) 为 \(-\kappa M^{12}/(16\sqrt5)\) 乘带 \(\cos(2\pi q\ell d)\) 的 \(I_0\) 和。\(q=6Y\)，\(I_j(s_m,\ell_{\rm w})=\int_0^\infty\tau^{j-5}e^{-s_m\tau-\ell_{\rm w}/\tau}\,d\tau\)，\(s_m=m^2/M^2\)。利用 \(Ds_m=-2s_m\) 与 \(\partial_{s_m} I_j=-I_{j+1}\)，

\[
P(M^{12} I_0)=M^{12}(12s_m I_1+4s_m^2 I_2).
\]

这里的 \(I_j(s_m,\ell_{\rm w})\) 是固有时积分。统计相位的 Bessel 函数在下节单独定义。上式在绕行和内求导的支配由原径向证书给出。正质量核 \(K=12s_m I_1+4s_m^2 I_2\) 满足

\[
12s_m I_1(0,\ell_{\rm w})(1-s_m\ell_{\rm w}/2)
\ \le\ K\ \le\ 12s_m I_1(0,\ell_{\rm w}),\qquad
I_1(0,\ell_{\rm w})=2\ell_{\rm w}^{-3}.
\]

下界由 \(e^{-x}\ge1-x\) 和 \(I_2(0,\ell_{\rm w})=\ell_{\rm w}^{-2}\) 得出。上界逐固有时使用 \((12+4x)e^{-x}\le12\)，\(x=s_m\tau\ge0\)。[原复标量归一化][eh] · [完整直径壳算法][shell]

五坐标整数向量按共同平移取代表。直径 \(j=\max w_i-\min w_i\) 的层有 \(20j^3+10j\) 个有向代表，且 \(q_*\ge j^2/2,\ |\ell|\le j\)。第一个不等式由两极值到坐标均值的平方差之和直接给出。直径 \(J=12\) 的完整截断枚举 122460 项，\(S=\sum_{0<j\le J}q_*^{-3}>43.31648126\)，\(q_*\le172.8\)。直径外的绝对和用递减函数的积分包围，

\[
\sum_{j>J}(20j^3+10j)(j^2/2)^{-3}
\ \le\ 80/J^2+20/J^4 .
\]

在 \(|d|\le d_r=93.5\times10^{-9}\) 上，每个有限截断项的余弦至少为 \(1-(2\pi\cdot6Jd_r)^2/2>0\)。记 \(s_0=(m/M_0)^2=2.5\times10^{-15}\)。全部重档逐分量使用同一近壳下界，并从中扣除可能取负号的全尾，

\[
\mathcal B\ \ge\ \frac{12\cdot153s_0}{8\sqrt5\,\pi^6}
\left[
 S\left(1-\tfrac12(2\pi\cdot6Jd_r)^2\right)
 \left(1-\tfrac12s_0\pi^2\cdot172.8\right)
 -\frac{80}{J^2}-\frac{20}{J^4}
\right]>1.14123\times10^{-14}.
\]

复算使用精确有理格和与 192 位 Arb。这里的尾界针对完整直径截断，包含全部成对反向绕行。[格壳与径向证书][shell] · [复算][replay]

## 壳统计项与固定相位修正

指定归一化的十九站壳统计作用。令 \(t=|d|\)、\(h(t)=2\sin(\pi t)\)、\(\lambda(M)=m/M\)、\(s=h(t)/(T\lambda)\)，其中 \(T>0\) 无量纲且沿径向固定。对正权归一分布取 \(L(s)=\log\mathbb E e^{sX}\)，\(X\in[-1,1]\)，

\[
W=-\kappa M^{12}T\lambda^2 L(s).
\]

例如各站独立素数相位在取配分和前已最小化时，每个归一投影可对齐自身两臂差，故 \(X=|\xi|\)；单位振幅给 \(X=1\)。对归一化 Haar 单相位有 \(X=\cos\vartheta\)，\(L=\log I_0^{\rm Bessel}(s)\)。固定概率与振幅是作用输入。取同一 \(m\) 时 \(\lambda(M_0)=5\times10^{-8}\)。以 \(s\) 为参数的对数配分满足 \(L(0)=0\)，\(L_{ss}\) 是倾斜概率下的方差。凸性给 \(L\le sL_s\)，也允许固定相位时 \(L_s\) 有符号。[原两臂作用和 Haar 配分][haar]

固定角时 \(D\lambda=-\lambda\)，\(Ds=s\)，且 \(\kappa M^{12}T\lambda^2\) 正比于 \(M^{10}\)。因此

\[
\frac{PW}{\kappa M^{12}}
=-T\lambda^2(s\partial_s+6)(s\partial_s-2)L
=T\lambda^2(12L-5sL_s-s^2L_{ss})
\le 7T\lambda^2 s L_s .
\]

以 \(F_A(t)\) 表示原物质相对势除以 \(\kappa M_0^{12}=M_0^4\)，在固定 \(A,M_0\) 上它是偶函数，\(F_A'(0)=0\)。当相位已独立对齐或作 Haar 积分，\(L\) 的角依赖只经 \(s\)。对 \(0<t<1/2\)，角驻点条件给

\[
T\lambda^2 sL_s=F_A'(t)\frac{h}{h'}=F_A'(t)\frac{\tan(\pi t)}{\pi}.
\]

对任意固定实际 \(z\)，或固定正权分布的 \(\xi\)（\(|\xi|\le1\)），定义 \(g_\epsilon(t)=-(1-e^{2\pi i\epsilon t})=h(t)e^{i\alpha_\epsilon(t)}\)，其中 \(\epsilon=\operatorname{sgn}(d)\)、\(\alpha_\epsilon'(t)=\epsilon\pi\)。此时 \(X=\Re(\xi e^{i\alpha_\epsilon(t)})\)，\(L=L(s,\alpha_\epsilon(t))\)。取单点 \(\xi=z\) 即恢复该实际相位的两臂作用。以 \(\mathbb E_{s,\alpha}\) 表示指数倾斜后的期望，\(|L_\alpha|=|s\,\mathbb E_{s,\alpha}\partial_\alpha X|\le s\)。固定 \(\alpha\) 的径向计算仍成立。角驻定改为 \(F'_A=T\lambda^2(s_t L_s+\epsilon\pi L_\alpha)\)，于是

\[
\frac{PW}{\kappa M^{12}}\le
7F_A'(t)\frac{\tan(\pi t)}{\pi}
+7\lambda h(t)\tan(\pi t).
\]

第二项在 \(0\le t\le6.90\times10^{-9}\) 严格小于 \(3.29\times10^{-22}\)。负 \(d\) 按上述反向相位计算，原物质项仍为 \(F_A(t)\)。对壳站点或多个酉读数，权重总和为一、各复读数模至多一即可，包括归一酉迹。若把相位再当成自由变量作共同极小化，任何达到该最小值的固定相位切片也必须在联合极小处取得局部极小。取这个切片便可用同一不等式。

## 两段排除与实际编号

原热核曲率证书在 \(0\le t\le93.49\times10^{-9}\) 给 \(4.2566196<F_A''(t)<33.888472\)，从而 \(F_A'(t)\le33.888472\,t\)。对 \(0<t\le6.90\times10^{-9}\)，两个正上界随 \(t\) 增加。代入端点并扣除固定相位修正，\(\mathcal B-PW/(\kappa M^{12})>1.18\times10^{-16}\)。在 \(t=0\)，\(W\) 对所有 \(M\) 恒为零，径向界直接成立。参考尺度下 \(\kappa M_0^{12}=1.6\times10^{65}\,\mathrm{GeV}^4\)，故只要非负能量点的径向和角向一阶力都补平，

\[
D^2V<-48V-16bM_0^8-1.888\times10^{49}\,\mathrm{GeV}^4.
\]

这也覆盖 aa1a44a2 所含全顶带连续中支交点盒 \(6.817\le10^9 |d|\le6.833\) 的整个角段，以及同角域任何达到全顶带容差的连续角。曲率证书用的是固定 \(A\) 的偏导。它可直接排除同时对 \(A\) 取极小的情况。[原曲率推导][curvature] · [中支连续盒][middle] · [复算][replay]

对外支 \(93.34\le 10^9t\le93.49\)，原势向外斜率 \(F_A'(t)>4.2566196t\)。在 Haar 或独立对齐情形，\(|W_t|/(\kappa M_0^{12})\le\lambda |h'|\le2\pi\lambda\)。固定任意正权分布时，直接对 \(\Re(\xi g_\epsilon(t))\) 求导，其绝对值的导数界为 \(|g_\epsilon'(t)|=2\pi\)。负对数配分的导数是相应单态势导数的倾斜平均，故仍有同一个 \(2\pi\lambda\) 界。总势归一化向外斜率严格大于 \(8.31\times10^{-8}\)。局部系数与 \(d\) 独立，所以沿短线向零角移动可严格降能。[外支全顶闭带][outer-band] · [原 Haar 外支排除][haar] · [复算][replay]

| 正零点实际编号 | \(10^9d\) 约值 | 原固定能标全顶带 \(\Delta=\max A_i-\min A_i\) 上界 | 联合排除依据 |
| ---: | ---: | ---: | --- |
| 11261467729 | \(+2.210681619\) | 0.000788444 | 角驻定时径向负曲率 |
| 17407131733 | \(-2.221624330\) | 0.000452556 | 角驻定时径向负曲率 |
| 8533062591 | \(+6.812834032\) | 0.000360069 | 角驻定时径向负曲率 |
| 9246927185 | \(-6.815134002\) | 0.000309079 | 角驻定时径向负曲率 |
| 1665780304 | \(-93.379535540\) | 0.0001421 | 向零角严格降能 |
| 2852211511 | \(+93.415232595\) | 0.0001090 | 向零角严格降能 |

《OMEGA MATH》引用的冻结 RH 给经典 ζ 零点的全局临界线结论。六枚各自的编号、符号角和稳定首钟由有限全临界带计数差一与 Hardy \(Z\) 异号认证。这里的曲率排除来自指定 Einstein 截断、物质场表和新增项的径向标度。统一问题仍需共同作用给出相位分布及温标标度、绝对味联络基线和相互作用阈值，并确定真实真空及两项规范差严格同时为零的条件。表中规范容差沿用原阈值流。[OMEGA MATH][omega] · [冻结 RH][rh] · [有限低中支与阈值][six] · [有限外支与阈值][outer]

## 重放

在复算目录或下载包的解压根目录使用 Python 3.12 和 python-flint 0.9.0。程序校验固定公开依赖的 SHA-256，重算五步格和、曲率界、两个消元核、角窗及势单位，再按原端点重放六枚有限算术证书。规范流的匹配复算入口见两份原报告。[复算脚本][replay] · [低中支流][six] · [外支流][outer]

~~~sh
python3 -B -O ch39-shell-statistics-radial-vacuum.py
~~~

[replay]: ch39-shell-statistics-radial-vacuum.py
[eh]: https://github.com/the-omega-institute/trureturing-experiments/blob/d4af2649970d303dd3f77d01b920bafefc036b19/experiments/ch39-omega-research/replay/ch39-periodic-scalars-eh-three-powers.md
[shell]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.py
[curvature]: https://github.com/the-omega-institute/trureturing-experiments/blob/8c908aef439f7319a6fc5152fc5cf7277eefc414/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-cross-background-angle-cost.md
[six]: https://github.com/the-omega-institute/trureturing-experiments/blob/6ac4813cec63e400aa874f34e0de6048975e8002/experiments/ch39-omega-research/replay/ch39-three-scale-reflected-zero-pairs.md
[outer]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[outer-band]: https://github.com/the-omega-institute/trureturing-experiments/blob/aa1a44a261a03d7a1f4bc69c641b98c858a51489/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-full-top-extended-joint-box.md
[middle]: https://github.com/the-omega-institute/trureturing-experiments/blob/aa1a44a261a03d7a1f4bc69c641b98c858a51489/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-full-top-three-exact-crossings.md
[haar]: https://github.com/the-omega-institute/trureturing-experiments/blob/aa1a44a261a03d7a1f4bc69c641b98c858a51489/experiments/ch39-omega-research/replay/ch39-two-arm-finite-haar-wilson.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
