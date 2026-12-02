# 十九态壳随机路由的完整有限迹与 Wilson 角

在指定整周首钟壁的平坦底，或每个固定且足够靠近该壁的稳定味联络 \(A\) 上，取 \(\lambda=5\times10^{-8}\) 及微温 \(\tau=\lambda^2\)。短线方向为 \(e=(0,0,1,-1)\)，令 \(t=|d|\) 以周计。以 \(M=609\) 运行下述模型后，相位优化势在 \(6.899<10^9t<6.8995\) 内有局部极小。原五座 Dirac 塔、自旋 \(0011\)、两档共 168 个周期复标量、零标量 VEV、\(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\) 和给定 1 TeV 规范中心的两圈含顶流，在该闭角盒的两个符号上均能用同一能标通过 \(0.001\) 规范极差容差。[原场表和规范流][flow] · [Arb 复算][replay]

## 模型与完整有限平均

十九态壳的坐标三循环有一个不动点及六个三循环，故三个本征相位的重数为 \(7,6,6\)。投影得到七个轨道字母。让反转作用于空字和全部 \(7^2\) 个有序二字词。空字与七个对角词是八个不动词，剩余 42 个词交换成 21 对。因此偶、奇维数分别为 \(r=8+21=29\)、\(s=21\)。把奇维赋予源、偶维赋予汇是本模型的选择。每源放 \(M\) 个可分辨标记，每汇放 \(M\) 个独立十九态壳。\(M=sr\) 同时是源数与汇数的倍数。本见证来自考察多种 \(M\) 后的选择。\(M\) 是整数重数，\(\lambda=10^9\,\mathrm{GeV}/M_{\rm KK}\) 的分母是 KK 能标。[轨道词模型][words] · [原十九态谱与曲率][curvature]

沿用已有有限微观配分，所有源共用短线角 \(t\)。设 \(N=sM\)。每个标记独立均匀选择一个汇。[有限制备][routing]给定荷载 \(j_a\) 的固定路由，汇 \(a\) 的 \(M\) 个壳都参加取迹，每个壳接收该汇标记合力的 \(1/M\)。单壳对复幅 \(v e^{i\theta}\) 的归一配分为

\[
 \frac{7e^{v\cos\theta}+6e^{v\cos(\theta+2\pi/3)}+6e^{v\cos(\theta-2\pi/3)}}{19}
 =\sum_{k\in\mathbb Z} I_{|k|}(v)\frac{7+12\cos(2\pi k/3)}{19}e^{ik\theta}.
\]

每个 Fourier 权为 \(1\) 或 \(1/19\)，且 \(I_k(v)\) 在 \(v\ge0\) 上有非负幂级数。故单壳配分在正实相位最大，其最大值随幅值增加。三角不等式给出每个固定路由的汇合力上界。所有标记统一对齐两臂复幅可同时达到各个上界，故也最大化平均路由后的配分。两臂因子在 \(0\le t\le1/2\) 的幅值为 \(2\sin(\pi t)\)。[两臂 Wilson 模型][two-arm]

相位对齐后，单壳实本征值取 \(1,-1/2,-1/2\)。每汇有 \(K_a\sim\operatorname{Bin}(M,7/19)\) 个壳处于实本征值一，各汇独立。给定 \(K_a\) 时，每标记的平均权是下式括号内的均值。反过来，给定荷载 \(j_a\)，汇 \(a\) 的配分为 \([(7e^{j_ax/M}+12e^{-j_ax/(2M)})/19]^M\)。交换两组有限和得

\[
 x=\frac{2\sin(\pi t)}{\lambda},\qquad
 Z(x)=\mathbb E\left[\left(\frac1r\sum_{a=1}^r e^{x(3K_a/M-1)/2}\right)^N\right],\qquad
 H_A(t)=F_A(t)-\frac{\lambda^2}{N}\log Z(x).
\]

\(F_A\) 是以 \(M_{\rm KK}^4\) 归一的原相对物质势。配分的路由平均在对数以内。等荷载子模型 \(j_a=N/r\) 化成原 \(C_3\) 的温比 \(T=r/s=29/21\) 公式。完整有限迹的微温保持 \(\lambda^2\)。在 \(M=609\) 与 \(6.89925\) 纳周，退火响应比等荷载响应大超过 \(0.00095\)。[等荷载构造][words] · [两种响应复算][replay]

## 正系数卷积与端点

令 \(q=N/r\)。多项式形式为

\[
 B(z,x)=\sum_{j=0}^{N}\frac{q^j z^j}{j!}
 \left(\frac{7e^{jx/M}+12e^{-jx/(2M)}}{19}\right)^M,\qquad
 Z(x)=\frac{N!}{N^N}[z^N]B(z,x)^r.
\]

正系数卷积截到 \(z^N\)。取导数时换入相应的 \(B_x\) 或 \(B_{xx}\)。令 \(Y\in[-1/2,1]\) 为路由取迹后的总平均实本征值。全迹响应 \(R=(\log Z)'/N\) 是倾斜概率下的 \(\mathbb E_x Y\)，故 \(R'=N\operatorname{Var}_x(Y)\ge0\)，\(R(0)=1/19\)，且 \(R\le1\)。\(M=1\) 可另用 \(J\sim\operatorname{Bin}(r,7/19)\) 把 \(Z\) 化为 \(r+1\) 项。程序在零角及角盒中点独立比较 \((\log Z)/N,R,R'\)。[正系数和独立复算][replay]

原物质曲率复算核对平坦壁 \(F_A''(0)\) 的包围、靠壁曲率误差 \(10^{-6}\) 及 \(t\le93.49\times10^{-9}\) 的漂移上界 \(2.46\times10^{-8}\)。由 \(F_A'(0)=0\) 积分，同一开盒 \((18.212591575,18.212593635)\) 包围 \(F_A''(t)\) 与 \(F_A'(t)/t\)。代入 \(H_A'=F_A'-2\pi\lambda\cos(\pi t)R(x)\)，Arb 给出下列外向有理范围。[靠壁曲率][curvature] · [小角变差][two-arm] · [端点复算][replay]

| \(10^9t\) | \(H_A'(t)\) 严格下界 | \(H_A'(t)\) 严格上界 |
| --- | --- | --- |
| \(6.899\) | \(-7.4\times10^{-13}\) | \(-7.1\times10^{-13}\) |
| \(6.8995\) | \(6.1\times10^{-13}\) | \(6.5\times10^{-13}\) |

连续势在闭角盒取最小，两端的导数将最小送入内点。

## 固定联络的全圆比较

四个闭盒验证 \([6.85,6.95]\) 纳周上 \(H_A''>2.3049\)。令 \(K=\log Z/N\)，设闭盒端点的倾斜参数为 \(x_a,x_b\)，取 \(c=(R(x_a)+R(x_b))/2\)。把 Gibbs 权乘以 \((Y-c)^2\) 所得分子是对数凸函数。其端点弦给上界，\(\log Z\) 的两条端点切线给分母的对数下界。对数配分的端点弦到两切线最大值的距离不超过 \(N(x_b-x_a)(R(x_b)-R(x_a))/4\)。因此

\[
 R'(x)\le\left[\max(R'(x_a),R'(x_b))+N\frac{(R(x_b)-R(x_a))^2}4\right]
 \exp\left(\frac{N(x_b-x_a)(R(x_b)-R(x_a))}{4}\right).
\]

由 \(x''(t)\le0\)、\(R\ge0\) 得 \(H_A''\ge F_A''-(2\pi)^2R'(x)\)。严格凸性与端点异号给出盒内唯一极小。[全圆复算][replay]

在 \(0\le10^9t\le17.25\) 的其余 16 个闭盒内，用 \(K\) 的弦加正弦插值误差上界估计配分。因 \(0<R\le1\)，\(x\) 的误差小于 \(10^{-14}\) 就保证 \(K\) 的误差也小于 \(10^{-14}\)。原势下界 \(F_A(t)\ge18.212591575\,t^2/2\) 减去配分的仿射上界，在每个闭盒上严格高于 \(6.89925\) 纳周试探点的能量上界。\(17.25\le10^9t\le93.49\) 处的恢复力下界和 \(R\le1\) 保证 \(H_A'>0\)，此后直到 \(4\times10^{-5}\) 周由 \(F_A''>4\) 延续。更远处 \(Z(x)\le e^{Nx}\)，故

\[
 H_A(t)\ge F_A(t)-2\lambda\sin(\pi t)\ge0.0081858\,t^2-2\pi\lambda t>0.
\]

试探点能量严格为负。固定 \(A\) 并优化相位时，短线圆的全局极小绝对角唯一，有号角有一对反射极小。[恢复力与远区界][two-arm] · [闭盒复算][replay]

## 规范流的两个量词

设 \(\Delta\) 为三支逆耦合的极差，\(u=\log(\mu/(1\,\mathrm{TeV}))\)，顶初值为 \(y_t(1\,\mathrm{TeV})\in[0.8573,0.8659]\)。

- **逐顶。** 对原闭角窗 \(10^9|d|\in[6.718,6.90]\) 中的每个角和每个顶初值，都存在自己的 \(\mu\in[10^{13},10^{15}]\,\mathrm{GeV}\) 使 \(\Delta<0.001\)。原证书检查两支差随 \(u\) 严格下降，在 \(D_{13}=0\) 得唯一最优能标。新回放在较窄的 \(M=609\) 闭角盒验证 \(0.0005<\Delta_*<0.00075\)。[原整窗流][flow] · [积分入口][integrate] · [收窄复算][replay]
- **共同。** 固定 \(u=26.65176\)，即 \(\mu\simeq3.7558851272\times10^{14}\,\mathrm{GeV}\)。对 \(M=609\) 的整个收窄闭角盒、两个角符号与全部顶初值，八个闭顶盒给出 \(\Delta<0.000736\)。原积分器在同一 \(u\) 处验证 \(|D_{12}|,|D_{23}|,|D_{12}+D_{23}|\)。共同能标的证书覆盖 \([6.899,6.8995]\) 纳周。[积分入口][integrate] · [共同能标复算][replay]

## 适用范围

冻结 RH 给出经典非平凡零点的临界线位置。有限证书包括壳角色计数、有限路由卷积及区间不等式。把连续相位极小落实到实际编号，还需相应的有限零点计数、隔离与相位包围。本实验的输出是模型角盒与规范能标。[OMEGA MATH][omega] · [冻结 RH][rh] · [有限编号证书示例][zeros]

固定味联络、微温、均匀路由、相位自由度、所选 \(M\)、场表、热阈值处方与 KK 标尺均是给定模型输入。全圆比较覆盖固定联络的单个短线方向。跨联络能量基线、径向与混合扰动、路由壳对阈值的反馈、同一作用导出场表和参数，以及严格规范相等仍待解决。[原统一问题][book]

## 复算

在本目录或复算包解包根目录，用 Python 3.12 与 python-flint 0.9.0 运行。默认回放端点、独立 \(M=1\) 检查和收窄角盒流。可分别选择 trace、flow 或较慢的 circle。正有限 \(M\) 的单点回放输出响应与势导包围。

~~~sh
python3 -B -O ch39-finite-routed-wilson-trace.py
python3 -B -O ch39-finite-routed-wilson-trace.py --only circle
python3 -B -O ch39-finite-routed-wilson-trace.py --marks 1 --angle 0
python3 -B -O ch39-c5-wall-angle-all-scale.py
~~~

[replay]: ch39-finite-routed-wilson-trace.py
[routing]: ch39-free-source-routing.md#有限微观配分
[words]: https://github.com/the-omega-institute/trureturing-experiments/blob/717c4132b0409a9e05c809bc839a7bf48db07de0/experiments/ch39-omega-research/replay/ch39-berend-c3-orbit-word-gibbs.md
[curvature]: ch39-serre-integer-wall-haar-curvature.md
[two-arm]: ch39-two-arm-finite-haar-wilson.md
[flow]: https://github.com/the-omega-institute/trureturing-experiments/blob/aa1a44a261a03d7a1f4bc69c641b98c858a51489/experiments/ch39-omega-research/replay/ch39-c5-wall-angle-all-scale.md
[integrate]: https://github.com/the-omega-institute/trureturing-experiments/blob/bb1c7346640f933f10fadc6e2b84e48ad68ffb8c/experiments/ch39-omega-research/replay/ch39-berend-c3-minimum-count-temperature.py
[zeros]: ch39-two-fixed-mass-actual-zeros.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[book]: https://github.com/the-omega-institute/trureturing-books/blob/de8d3946cfab91e5d5daf183bd9fee05f9372d5e/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
