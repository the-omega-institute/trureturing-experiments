# 固定周期标量模型在零 Wilson 角两侧的排除带

在原 1 TeV 中心输入、固定匹配尺度 \(\mu=5.001786321893156\ldots\times10^{13}\,\mathrm{GeV}\) 和 \(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\) 下，保留自旋 \(0011\)、原五座 Dirac 塔、九份 \(10^9\,\mathrm{GeV}\) 周期复标量家族和八份周期弱双重态。共同双重态质量 \(m_H\) 仍是原零角匹配等式的唯一根。设 \(b=d(0,0,1,-1)\)，\(d\) 为按周写的最短有号差钟，\(\Delta=\max_i A_i-\min_i A_i\)，\(A_i=\alpha_i^{-1}\) 按超荷、弱、色排列。对每个允许的光滑、保联络 \(C_5\) 等变、自对偶荷三 \(SU(2)\) 味联络，都有以下全窗结论。 [固定模型][model] · [原小角容差 fe6c558c][baseline]

| 差钟闭窗（两侧） | 严格界 |
| --- | --- |
| \(\lvert d\rvert\le 1.55\times10^{-14}\) | \(\Delta<0.00097712\) |
| \(1.60\times10^{-14}\le \lvert d\rvert\le10^{-12}\) | \(\Delta\ge A_2-A_3>0.0010408\) |
| \(10^{-12}\le \lvert d\rvert\le2/25\) | \(\Delta\ge A_2-A_3>0.1559\) |

这给出所需的整个 \(1/32\) 闭环带，并越过对五塔同时使用原 Gram 界时的半径 \(\sqrt{0.12}/(6\sqrt2)\)。连续性仍把每一侧从零出发的首次容差边界夹在 \((1.55,1.60)\times10^{-14}\) 周。这段窄缝保留为未判定区间。两侧统一界使用书面不等式和有限个 Arb 端点检查。 [原五塔 Gram 界 §1][gram] · [复算][replay]

## 主格零模与两个重质量折扣

记 \(Q[n]=|n|^2+(\sum_i n_i)^2\)，\(e=(0,0,1,-1)\)，所以 \(Q[e]=2\)。沿用无量纲固有时窗 \([a,c]\)，\(a=(M_{\rm KK}/\mu)^2>159885\)，\(c=4\times10^{26}\)。对质量 \(m\)，设 \(s_m=(m/M_{\rm KK})^2\)。周期标量的主格零模损失是
\[
 L_m(q,d)=\frac12\int_a^c e^{-s_m\tau}
           \bigl(1-e^{-2q^2d^2\tau}\bigr)\frac{d\tau}{\tau}.
\]
它非负，随 \(\lvert d\rvert\) 单调增加。\(1/2\) 来自曝光定义，指数中的 \(2\) 来自 \(Q[e]\)。逆耦合使用一圈系数除以 \(2\pi\)。原模型在零角对每个允许的联络都有 \(A_1(0)=A_2(0)=A_3(0)\)。 [群迹、曝光归一化与匹配等式 §3][model]

每份重标量家族的弱减色指标依次是 \((1/2,-1/2,-1/2,1/2,0)\)，对应荷绝对值 \((1,4,2,3,6)\)。复标量的系数为指标的 \(1/3\)。写 \(F\) 表示重家族共同质量、\(H\) 表示双重态质量。将零角共同项消去后，\(2\pi(A_2-A_3)\) 的主格贡献为
\[
 \frac{8}{6}L_H(3,d)
 -\frac{9}{6}\bigl[
   L_F(4,d)-L_F(3,d)+L_F(2,d)-L_F(1,d)
 \bigr].
\]
色支中的 \(H\) 系数为零。荷六的标量为色弱单态，也从这项差中消去。 [原场表 §1][model]

对 \(q_2>q_1>0\)，令 \(x=s_F+2q_1^2d^2\)、\(y=s_F+2q_2^2d^2\)。延拓非负被积函数到全正半轴，再用 \((e^{-x\tau}-e^{-y\tau})/\tau=\int_x^y e^{-v\tau}\,dv\)，得
\[
 0\le L_F(q_2,d)-L_F(q_1,d)
 \le \frac12\log\frac{s_F+2q_2^2d^2}{s_F+2q_1^2d^2}
 \le \log(q_2/q_1).
\]
带质量的对数比随 \(d^2\) 单调增加。在 \(\lvert d\rvert\le10^{-12}\) 时，于右端计算 \((q_2,q_1)=(4,3),(2,1)\) 两项，并乘 \((9/6)/(2\pi)\)，总折扣小于 \(9.55\times10^{-10}\)。任意半径上用无质量上界，两项合计折扣至多 \((9/6)\log(8/3)/(2\pi)\)。Arb 由原等式的质量夹 \(13673.79465<m_H/\mathrm{GeV}<13673.79467\) 验得 \(L_H(3,1.60\times10^{-14})>0.0049049\)、\(L_H(3,10^{-12})>1.83825\)。计算两端均保留 \(E_1(c\,s)\) 的有限窗减项。 [复算][replay]

## 无穷尾与五塔曝光

写 \(T_s(R)\) 为半径 \(R\) 内每个标量的非零格点总曝光上界。若 \(6\sqrt2 R<1\)，则对 \(n\ne0\)，
\[
 \sqrt{Q[n+qde]}\ge(1-6\sqrt2 R)\sqrt{Q[n]}.
\]
依据 \(Q[n]\ge |n|_1\) 及四维几何级数，取 \(\kappa=(1-6\sqrt2 R)^2\)、\(x=e^{-a\kappa}\)，可用
\[
 T_s(R)=\log(\mu/\mu_0)\frac{8x(1+x^2)}{(1-x)^4}.
\]
体质量因子至多为一。任意两角的此项曝光差绝对值至多 \(T_s(R)\)，因为两项都在 \([0,T_s(R)]\)。任意两支逆耦合差中的标量尾误差绝对值至多 \(T_s(R)/(2\pi)\) 乘两支系数之和。Arb 给出 \(T_s(1/32)<10^{-37492}\) 和 \(T_s(2/25)<10^{-7160}\)。 [原格和上界][model] · [复算][replay]

对绝对荷至多 \(p\) 的塔，原半角色谱隙 \(s(h)>0.12\) 及协变导数奇异值的 Lipschitz 界给出
\[
 g_p(R)=(\sqrt{0.12}-p\sqrt2 R)^2,
 \qquad p\sqrt2 R<\sqrt{0.12}.
\]
借助 \(K_\theta(5)\le4\Theta_0(5)\)，每塔曝光 \(W_r(d)\) 落在 \([0,R_f]\)，其中可取
\[
 R_f=\frac{2\Theta_0(5)}{a\,g_p(R)}e^{-(a-5)g_p(R)} .
\]
系数 \(2\) 由两份秩二味热迹的因子 \(4\) 与曝光的 \(1/2\) 相乘而得。取 \(R=1/32,p=6\)，Arb 验得 \(g_p(R)>0.00660\)、\(R_f<10^{-461}\)。Dirac 群迹每列之和均为 \(8/3\)。零角各支的 Dirac 折扣相同，任意角两支折扣都在 \([0,(8/3)R_f/(2\pi)]\)。连同标量尾，任意两支差的主格近似误差绝对值小于 \(10^{-461}\)。 [原五塔与统一热迹支配 §§1–2][gram] · [复算][replay]

内窗中每支主格正位移随 \(\lvert d\rvert\) 增加，且从零开始。取三支在 \(1.55\times10^{-14}\) 的位移最大值并加任意两支差的误差，即得第一行上界。在 \([1.60\times10^{-14},10^{-12}]\) 内，以左端控制 \(L_H\)、右端控制重质量折扣，再扣除误差，即得第二行。至 \(1/32\) 的较外段用 \(L_H(3,10^{-12})\) 和全半轴重质量折扣，仍得严格下界 \(0.1559\)。 [复算][replay]

## 延伸至 \(2/25\)

Dirac 的角项对 \(A_2-A_3\) 的贡献恰为 \(-\tfrac{2}{3}(W_Q+W_L-W_U-W_D)/(2\pi)\)。直接保留下界 \(-\tfrac{2}{3}(W_Q+W_L)/(2\pi)\)。剩下的两塔绝对荷仅为 1 和 3，故取 \(p=3,R=2/25\)。此时 \(g_p(R)>4.8984\times10^{-5}\)，两塔各自曝光小于 \(0.000107\)。所以在 \(10^{-12}\le\lvert d\rvert\le2/25\) 上，减去该两塔和标量尾误差后，Arb 给出的第三行下界仍严格大于 \(0.1559\)。该延伸使用弱减色投影的符号，不需要对外段其余费米子塔各自给出小曝光上界。 [群迹][model] · [复算][replay]

## 有限实际零点与统一问题

以原双钟公式计算实际零点的 \(d_n\)。若高度 \(0<\gamma_n\le10^6\) 的前缀获得可独立核验的下界，证明其中每个 \(\lvert d_n\rvert\le1/32\) 的编号亦满足 \(\lvert d_n\rvert\ge1.60\times10^{-14}\)，则此前缀在 \(1/32\) 局部窗内的每个允许联络一律失配。这里保留该有限算术前提。Omega Math 引用的经典 RH 冻结声明给出临界线结论，已有倍高窗计数另给充分高处的逼近。该冻结声明和渐近计数均不提供这里要求的有限前缀下界。固定场谱、质量及处方下的排除来自本报告的书面证明与 Arb 复算。统一作用还须导出这些模型输入，并在需要跨联络比较时确定味方向的能量基线。 [原双钟与实际编号][baseline] · [倍高窗计数][rh-boxes] · [Omega Math][omega] · [经典 RH 冻结声明][frozen-rh] · [原相对费米子势 dd3e074][energy]

## 复算

在复算目录或下载包解压根目录使用 Python 3.12 和 python-flint 0.9.0。程序用单线程 256 位 Arb 核对公开输入的 SHA-256、群迹、原质量夹、两个主格零模端点和全窗余项。 [复算程序][replay] · [下载包][archive]

~~~sh
python3 -B ch39-periodic-scalars-local-angle-exclusion.py
python3 -B -O ch39-periodic-scalars-local-angle-exclusion.py
~~~

[model]: ch39-periodic-scalars-zero-wilson-crossing.md
[baseline]: https://github.com/the-omega-institute/trureturing-experiments/blob/fe6c558c9bd889a66b7b9a2ac740f0ed381efc3c/experiments/ch39-omega-research/replay/ch39-periodic-scalars-actual-zero-angle-tolerance.md
[gram]: ch39-small-wilson-angle-excludes-all-common-matching-windows.md
[rh-boxes]: ch39-rh-reciprocal-log-dyadic-phase-boxes-fixed-scale.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[frozen-rh]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[energy]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[replay]: ch39-periodic-scalars-local-angle-exclusion.py
[archive]: ../ch39-omega-math-replay.zip
