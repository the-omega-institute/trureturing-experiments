# 固定一圈质量，用短 Wilson 角恢复纯规范两圈交汇

沿用 15f70e86a 的体质量和自旋。对每个固定的光滑、保联络 \(C_5\) 等变、自对偶荷三 \(SU(2)\) 味联络，纯规范两圈共同热权模型沿原短线在正负两侧各有至少一个交点。两盒的内部满足
\[
5.0684\times10^{-12}<|d|<5.0691\times10^{-12}\quad\text{周},\qquad
24.772333<t<24.772337 .
\]
每个见证的能标 \(\mu\in(5.73439,5.73442)\times10^{13}\,\mathrm{GeV}\)，公共逆耦合 \(A_*\in(28.181544,28.181548)\)。同一模型在 \(|d|\le5.06\times10^{-12}\) 周、\(1\,\mathrm{TeV}\le\mu\le M_{\rm KK}\) 的整个闭窗没有交点。于是每个短线交点与同一味联络的零角真空有严格正的一圈势差下界。[一圈质量与真空](ch39-periodic-scalars-zero-wilson-crossing.md) · [零角两圈质量重调](ch39-periodic-scalars-two-loop-flow.md) · [Arb 复算](ch39-periodic-scalars-fixed-mass-two-loop-wilson.py)

## 逐表示热权

取 \(\mu_0=10^3\,\mathrm{GeV}\)、\(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)、\(t=\log(\mu/\mu_0)\)、\(a=(M_{\rm KK}/\mu)^2\) 和 \(A_i=4\pi/g_i^2\)。初值 \(g_i(\mu_0)=(0.467453,0.63811,1.0583)\) 是给定的精确中心值。五步度量给 \(Q[n]=|n|^2+(\sum n_i)^2\)。沿 \(e=(0,0,1,-1)\) 取 \(b=de\)，自旋 \(0011\) 等价于 \(h=e/2\)。九份完整周期复标量家族的体质量为 \(10^9\,\mathrm{GeV}\)，荷从 \(Q,U,D,L,E\) 依次为 \(1,-4,2,-3,6\)。八份周期复弱双态的荷为 3，体质量 \(m_H\) 是 15f70e86a 的有限一圈热积分方程的唯一解。程序重放对同一个精确根的 \(13673.79465<m_H/\mathrm{GeV}<13673.79467\) 围证。[原场表和有限端点方程](ch39-periodic-scalars-zero-wilson-crossing.md)

对每个标量分量分别使用
\[
K_r^S(a,d)=e^{-a(m_r/M_{\rm KK})^2}
    \sum_{n\in\mathbb Z^4}e^{-aQ[n+q_rde]}.
\]
其 \(n=0\) 层的精确平方质量为 \(m_r^2+2q_r^2M_{\rm KK}^2d^2\)。程序保留五个家族层的不同质量和独立群迹。五座 Dirac 塔分别用 \(K_r^D(a,d)=K_{h+q_rde}(a)\)，三代手征零模沿用标准模型的轻场项。写 \(K_{\rm SM}=1\)，则流方程为
\[
\frac{d A_i}{dt}
=-\sum_r K_r\left[\frac{\beta_{ri}}{2\pi}
 +\frac{1}{8\pi^2}\sum_j\frac{B_{rij}}{A_j}\right].
\]
每个复标量用 \(\beta_{ri}=T_i/3\) 及 \(B_{rij}=4T_i C_j+\delta_{ij}(2/3)C_A(i)T_i\)。每个 Dirac 层用 \(4T_i/3\) 和 \(4T_i C_j+\delta_{ij}(20/3)C_A(i)T_i\)。程序按重数计算分行，再核对合计等于零角基准的场表。基准质量重调到 \(430.290\)–\(430.335\,\mathrm{TeV}\) 提供了角的搜索位置。见证使用上述完整的逐表示流。[两圈群迹及同权插值](ch39-periodic-scalars-two-loop-flow.md)

## 全谱尾与区间积分

对整个 \(|d|\le5.09\times10^{-12}\) 周，由 \(Q[e]=2\) 和反三角不等式，非零标量动量满足 \(Q[n+q_rde]\ge (1-6\sqrt2\,|d|)^2Q[n]>0.99Q[n]\)。等变 Gram 论证给半角色最低平方谱 \(s(h)>0.12\)，协变导数奇异值的 min–max 界给 \(s(h+q_rde)>(\sqrt{0.12}-6\sqrt2\,|d|)^2>0.11999\)。再用 \(K_\theta(5)\le4\Theta_0(5)<4.1\)，其中 \(\Theta_0(a)=\sum_n e^{-aQ[n]}\)。对 \(0\le t\le28\)，在 \(a_{28}=a(28)\) 处统一取尾。令 \(x=e^{-0.99a_{28}}\)，用 \(Q[n]\ge|n|_1\) 给出全非零动量尾 \(8x(1+x^2)/(1-x)^4<5\times10^{-82}\)。每座 Dirac 塔的完整热迹小于 \(4.1e^{-0.11999(a_{28}-5)}<8.2\times10^{-10}\)。这些上界包含全谱，且逐场乘以对应的群迹。[半角色谱隙与绕行支配](ch39-small-wilson-angle-excludes-all-common-matching-windows.md)

程序直接积分 \(A_1,A_2,A_3,p,D_{23}\)，其中 \(D_{ij}=A_i-A_j\)，\(p=5D_{12}+2D_{23}\)。先保留全部标量零动量层，按每个实际积分步验证三支正性与首次出管条件。令 \(h_t\) 为步长。对删尾流 \(f\) 用 \(h_tf+h_t^2f'/2+h_t^3f''(I)/6\) 的 Taylor 公式推进，其中二阶时间导数在整个步管 \(I\) 上围住。两圈耦合项仅依赖前三支。对五行分别验证漏项绝对值小于 \(10^{-8}\)，且删尾场对逆耦合的无穷范数 Lipschitz 常数小于 \(1/4\)。从相同的任意步初值出发，积分不等式给每行全谱误差至多 \(10^{-8}h_t e^{h_t/4}\)。该误差随每步加入球半径。常步长为 \(1/512\)，最后一步用 Arb 包围指定的整段端点范围。[原 Taylor 积分器](ch39-periodic-scalars-two-loop-flow.py) · [逐行余项检查](ch39-periodic-scalars-fixed-mass-two-loop-wilson.py)

## 两个交点盒

取坐标 \((t,r)=(t,|d|)\)。整个闭盒的四条边在下面的有向区间内。符号量级以 \(10^{-5}\) 为单位。

| 整条边 | 分量 | 严格外界（乘 \(10^{-5}\)） |
| --- | --- | --- |
| \(t=24.772333\) | \(p\) | \((0.5,1.5)\) |
| \(t=24.772337\) | \(p\) | \((-1.6,-0.4)\) |
| \(r=5.0684\times10^{-12}\) | \(D_{23}\) | \((-1.7,-0.3)\) |
| \(r=5.0691\times10^{-12}\) | \(D_{23}\) | \((1.4,2.6)\) |

对于固定味联络，热迹随角和 \(t\) 连续，且流在整盒上保持三支正性。因此 Poincaré–Miranda 定理给出一个内部零点。\(D_{23}=p=0\) 蕴含 \(D_{12}=0\)，公共读数用盒内 \(A_3\) 围住。标量格和在 \(d\mapsto-d\) 下由 \(n\mapsto-n\) 保持不变。Dirac 的绕行系数为实，且 \(2h\) 是整格角色，所以 \(\cos(2\pi w\cdot(h+q_rde))\) 在 \(d\) 上为偶函数。相同初值的两支流相同，每个正角根的镜像也是同一味联络的负角根。各联络的根可随联络改变。证书给出存在性。[实绕行系数](ch39-fixed-crossing-wilson-vacuum-energy-competitor.md) · [面值与公共读数](ch39-periodic-scalars-fixed-mass-two-loop-wilson.py)

## 零角邻域在全能标内排除

用下表各个闭角区间覆盖 \(0\le |d|\le5.06\times10^{-12}\)。积分每一步都验证 \(p'<0\)。每行的时间左右端分别给 \(p>0\) 与 \(p<0\)，因此在 \(0\le t\le28\) 内，只有表中的时间段可能令 \(p=0\)。程序验证各段左端 \(D_{23}<0\)，并逐段用首次出管法在整个时间段验证 \(D_{23}'<0\)。

| \(\lvert d\rvert\)（乘 \(10^{-12}\) 周） | 可能的 \(p=0\) 时间段 |
| --- | --- |
| \([0,2]\) | \([24.76,24.80]\) |
| \([2,4]\) | \([24.76,24.80]\) |
| \([4,4.9]\) | \([24.770,24.777]\) |
| \([4.9,5]\) | \([24.771,24.775]\) |
| \([5,5.06]\) | \([24.77220,24.773]\) |

在 \(28\le t\le\log(M_{\rm KK}/\mu_0)\)，标量每个完整热权由 \(\Theta_0(a)\) 支配。这来自自由 Poisson 展开的正绕行系数。Dirac 每塔用 \(4\Theta_0(a)\) 上界，在 \(a\ge5\) 时也用上述移动谱隙。对这两组单调上界取 512 格右端和，分别给曝光小于 \(3.20\) 与 \(7.20\)。舍去会增加 \(A_i\) 的项后，用 \(1/A_j\le1/13\) 控制至首次可能降到 13 的下降量。每一支的实测围证仍严格高于 13，所以三支均正地延续到闭窗上端。

为控制此段 \(p'\)，先按零角共用的权重合并每组投影行。零角的一圈投影只有标准模型的 \(-44/(2\pi)\)。对正热权的两圈项，仅保留可能增加 \(p'\) 的投影列。再从自由 Poisson 公式沿 \(e\) 求二阶导，得到绕行二次矩 \(S_e(a)\le a\Theta_0(a)/\pi^2\)。配合 \(|1-\cos z|\le z^2/2\) 与 Dirac 绕行系数支配，给每个标量的权重变化至多 \(2a\Theta_0(a)q_r^2d^2\)，每个 Dirac 塔至多 \(8a\Theta_0(a)q_r^2d^2\)。用 \(a\le a_{28}\) 和 \(\Theta_0(a)<4.44\) 核对统一扰动上界小于 \(7\times10^{-18}\)，再乘所有分行的绝对群迹界。结果给 \(p(28)<0\) 和后段 \(p'<-1.6\)，覆盖 \(\mu=M_{\rm KK}\)。[格壳尾界](ch39-uniform-collision-gauge-window-on-interior.py) · [全窗复算](ch39-periodic-scalars-fixed-mass-two-loop-wilson.py)

## 一圈角代价与实际编号

原固定体质量模型的一圈物质相对势满足 \((V_A(b)-V_A(0))/M_{\rm KK}^4>0.0040929\,|b|^2\)，其中 \(b\ne0\) 取最近整格立方代表。对短线的最短角提升 \(|d|\le1/2\)，故它大于 \(0.0081858d^2\)。上界沿用二阶绕行矩。在共同复标量单位下，三组的荷平方重数合计 \(8\cdot120+9\cdot120+8\cdot2\cdot3^2=2184\)。每个格壳在五步置换下不变，其沿 \(e\) 的二阶矩按 \(Q[e]/4=1/2\) 取迹。用旧直径壳的 \(20j^3+10j\) 计数和最小平方长度 \(j^2/2\)，得到
\[
\frac{V_A(de)-V_A(0)}{M_{\rm KK}^4}
\le \frac{819\cdot8\,[20\zeta(3)+10\zeta(5)]}{\sqrt5\,\pi^6}\,d^2<105d^2
\quad (0<|d|\le1/2).
\]
因此见证盒内的无量纲角代价落在 \((2.10\times10^{-25},2.699\times10^{-21})\)。原闭能窗内的任何短线交点都需 \(|d|>5.06\times10^{-12}\) 周，因此无量纲代价严格大于 \(2.09\times10^{-25}\)。这两个比较都固定味联络。本次用两条规范匹配方程求角和能标，势能的极小仍在零角。物理作用量如何选出能匹配的角仍是模型问题。[全环面势下界](ch39-periodic-scalars-zero-wilson-crossing.md) · [上界的径向壳推导](ch39-periodic-scalars-actual-zero-angle-tolerance.md#同一编号的角能损失)

在原稳定双钟族内，固定一个稳定中心 \(u_0\)、对应联络 \(A_0\) 及属于它的连续根 \((d_*,\mu_*)\)。稳定丛族的局部光滑联络识别和协变导数 min–max 界给正固有时热迹的局部 Lipschitz 控制。在有限流时间窗上，这些系数的 Lipschitz 界经正性和 Grönwall 不等式传到三支逆耦合。经典 RH 的冻结声明 \(\texttt{riemannHypothesis : RiemannHypothesis}\) 提供临界线输入。公开的倍高窗双钟盒结果给每个充分高的 \((T,2T]\) 至少 \(cT/\log T\) 枚计重实际零点进入以 \((u_0,d_*)\) 为中心的 \(O(1/\log T)\) 双钟盒。因此使用同一个 \(\mu_*\)，这些编号保持正耦合且极差为 \(O(1/\log T)\)。具体首个命中高度和实际编号精确落在两圈根上的问题仍待判定。冻结声明提供数论输入，盒计数使用公开书面推导，两圈证书使用 Arb。[OMEGA MATH 的 RH 证据](https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology) · [冻结表](https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json) · [双钟盒及局部谱界](ch39-rh-reciprocal-log-dyadic-phase-boxes-fixed-scale.md)

## 复算

使用 Python 3.12.13 和 python-flint 0.9.0。正文的闭窗、四条边、谱尾与势差均使用 256 位 Arb 球算术。在源码的 \(\texttt{replay}\) 目录运行第一条命令。在下载包独立解出的目录运行第二条命令。[源码](ch39-periodic-scalars-fixed-mass-two-loop-wilson.py) · [公开下载包](../ch39-omega-math-replay.zip)

~~~sh
python3 -B ch39-periodic-scalars-fixed-mass-two-loop-wilson.py
python3 -B -O ch39-periodic-scalars-fixed-mass-two-loop-wilson.py
~~~
