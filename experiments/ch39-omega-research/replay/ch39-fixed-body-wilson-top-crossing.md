# 两圈规范流与标准模型顶汤川下的固定体质量非零差钟交点

固定 \(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)、自旋 \(0011\)、原五座 Dirac 塔、九份 \(10^9\,\mathrm{GeV}\) 完整周期复标量家族以及八份周期弱双重态。双重态体质量保留 15f70e86a 所定义的一圈精确值，约为 \(13673.794664\,\mathrm{GeV}\)。在原短 Wilson 线 \(b=de\)、\(e=(0,0,1,-1)\) 上，以周数表示差钟 \(d\)。沿用 d56617034 的共同热权两圈规范流与一圈 SM 顶汤川流，固定 1 TeV 表 2 的 \(g_i=(0.467453,0.63811,1.0583)\)。对每个固定允许的稳定味联络 \(A\) 和每个指定的顶输入，下表的正、负角盒各含一个三支正逆耦合相等的交点。 [书稿 #5520][book] · [一圈体质量定义][one] · [含顶流][top] · [表 2][inputs] · [区间复算][replay]

| \(y_t(1\,\mathrm{TeV})\) | 正角盒 \(10^{12}d\) | 负角盒 \(10^{12}d\) | \(t=\log(\mu/(1\,\mathrm{TeV}))\) | 公共逆耦合 |
| --- | --- | --- | --- | --- |
| \(0.8616\) | \([5.173,5.179]\) | \([-5.179,-5.173]\) | \([24.77219,24.77223]\) | \((28.2015,28.2017)\) |
| 每个 \(y_t\in[0.8573,0.8659]\) | \([5.168,5.184]\) | \([-5.184,-5.168]\) | \([24.77215,24.77227]\) | \((28.2008,28.2024)\) |

全带能标在 \((5.7333,5.7341)\times10^{13}\,\mathrm{GeV}\)。对 \(|d|\le10^{-13}\) 周，整个 \([1\,\mathrm{TeV},M_{\rm KK}]\) 排除交点。报告的非零角盒是逐输入的存在性包络，角根唯一性、盒外根数以及各输入是否有共用的角根仍待判定。

## 固定体质量与分量热权

设 \(\mu_0=10^3\,\mathrm{GeV}\)，\(Q[n]=|n|^2+(\sum_i n_i)^2\)，\(a=(M_{\rm KK}/\mu)^2\)。完整周期标量质量平方为 \(m_r^2+M_{\rm KK}^2Q[n+q_rde]\)，其中 \(q_r=6Y_r\)。零动量层权重精确为
\[
 w_r(t,d)=\exp\!\left[-e^{-2t}\left((m_r/\mu_0)^2+2q_r^2(M_{\rm KK}/\mu_0)^2d^2\right)\right].
\]
家族的五个 \(q_r\) 为 \(1,-4,2,-3,6\)，双重态取 \(q_H=3\)。每个分量分别计算热权及一圈和两圈群系数
\[
 b_{r,i}=N_rT_{r,i}/3,\qquad
 B_{r,ij}=N_r\left(4T_{r,i}C_{r,j}+\tfrac23 C_i(G)T_{r,i}\delta_{ij}\right),
\]
其中 \(N_r\) 为份数，\(T_{r,i}\) 含其他群因子的重数。原五座 Dirac 塔的群系数也逐表示分别计算。零角的重调盒 \(m_{H,\mathrm{eff}}\in[438900,439900]\,\mathrm{GeV}\) 给出估计
\[
 |d|=\frac{\sqrt{m_{H,\mathrm{eff}}^2-m_H^2}}{3\sqrt2 M_{\rm KK}}
 \ \simeq\ [5.16998,5.18177]\times10^{-12}\ {\rm 周}.
\]
该换算用来选择角盒。角盒证明积分全部六个标量分量权重，包括家族的微小劈裂，并逐塔控制原费米子与标量的完整高层贡献。 [原场表与群迹][one] · [零角重调的含顶盒][top] · [区间复算][replay]

记 \(A_i=4\pi/g_i^2\)、\(z=y_t^2\)。共同热权乘同一表示的 \(b_{r,i}, B_{r,ij}\)。系数和包括 SM 基线。流方程为
\[
 A_i'=-\frac{b_i(t,d)}{2\pi}
      -\frac{1}{8\pi^2}\sum_j\frac{B_{ij}(t,d)}{A_j}
      +\frac{c_i z}{32\pi^3},\qquad
 (\log z)'=\frac{(9/2)z-4\pi\sum_j d_j^{\,t}/A_j}{8\pi^2},
\]
其中 \(c=(17/10,3/2,2)\)、\(d^{\,t}=(17/20,9/4,8)\) 为 SM 顶的群系数。令 \(p=(5,-3,-2)\cdot A\)、\(D_{23}=A_2-A_3\)，则 \(p=5D_{12}+2D_{23}\)。直接顶项在 \(p'\) 中严格消去，仍经联立的 \(A_i(t)\) 反馈。原自旋的半角色 \(h=e/2\bmod\mathbb Z^4\) 是二阶点，费米子相对热迹的绕行系数为实，故 \(K_{h+qde}=K_{h-qde}\)。标量动量的 \(n\mapsto-n\) 给出同一对称性。正角根因而有同尺度的负角伴根。 [含顶方程][top] · [费米子绕行][energy]

## 全塔误差和角根隔离

当 \(|d|\le5.19\times10^{-12}\) 周，对每个 \(n\ne0\) 有
\[
 \sqrt{Q[n+q_rde]}\ge\sqrt{Q[n]}-\sqrt2\,|q_rd|
   \ge (1-\sqrt2\,|q_rd|)\sqrt{Q[n]},\qquad
 Q[n+q_rde]\ge0.99Q[n].
\]
记 \(F(a)=8e^{-a}(1+e^{-2a})/(1-e^{-a})^4\)，则每个标量省略的非零动量热权至多 \(F(0.99a)\)。半角色的统一平方根谱隙大于 \(\sqrt{0.12}\)。作用在原味丛 Dirac 算子上的平坦位移的算子范数至多 \(\sqrt2\,|q_rd|\)，由原同谱比较得到各移角塔的无量纲平方谱隙严格大于 \(0.11999\)。热核支配给 \(K_\theta(5)<4.1\)，故对 \(a\ge5\)，完整费米子热权至多 \(4.1e^{-0.11999(a-5)}\)。在 \(t\le25\) 时分量热权的两类上界分别小于 \(1.4\times10^{-33170}\) 与 \(3.24\times10^{-4020}\)。对 \(t\le28\) 的低角排除证书，在该上端重新评估两条尾界。用每个群系数的绝对值把尾项传入 \(A_i,p,D_{23}\) 的微分方程，在 \(A_i>10,z<1\) 的时间管内，逐行余量分别小于 \(10^{-100}\) 和 \(10^{-8}\)。 [原半角色谱隙][gap] · [区间复算][replay]

程序沿用 d56617034 的 Arb 二阶 Taylor 推进。各步用首次退出界包住全塔与截断流，时间管上的三阶余量控制截断解，逐行加上 \(\epsilon h_{\rm step}e^{h_{\rm step}/4}\) 以控制同起点的全塔解。这里 \(h_{\rm step}\) 是时间步，\(\epsilon\) 是相应向量场的尾界，\(1/4\) 是截断流的行和 Lipschitz 上界。程序对两个时间面验证 \(p(t_{\rm lo})>0>p(t_{\rm hi})\)，沿每个角度的时间管验证 \(p'<0\)，因而每个固定 \(A,y_t,d\) 有唯一的投影零点 \(t=t(d)\)。流对角连续且这条投影根严格横截，故 \(t(d)\) 连续。再对两个角面验证 \(D_{23}(t,d_{\rm lo})<0<D_{23}(t,d_{\rm hi})\)，符号覆盖整个所报时间区间。沿 \(t(d)\) 用介值定理得到至少一个交点。 [时间推进与原符号检验][top] · [角根程序][replay]

## 低角全窗排除与一圈势差

当 \(|d|\le10^{-13}\) 周，区间推进给 \(p\) 在 \(0\le t\le28\) 严格下降，唯一投影零点位于 \(24.777<t<24.781\)，该时间段内 \(D_{23}<-0.70\)。对 \(28\le t\le\log(M_{\rm KK}/\mu_0)\)，Gaussian 格和及原费米子谱隙给逐分量的标量热权积分小于 \(3.20\)、逐塔 Dirac 热权积分小于 \(7.20\)。正顶项有利于首次退出估计，因此三支保持 \(A_i>13\)。

在同一高能段，沿短线的自由绕行二阶矩满足 \(\sum_w(w\cdot e)^2 k_w(a)\le a\Theta_0(a)/\pi^2\)。这是对零角色处的 Poisson 等式求二阶导所得。用 \(\Theta_0(a)<4.44\)、\(|1-\cos v|\le v^2/2\) 及 \(|a_w|\le4k_w\)，各标量和各 Dirac 热权相对零角的绝对变化分别至多 \(2q_r^2d^2a\Theta_0(a)\) 和 \(8q_r^2d^2a\Theta_0(a)\)。分别乘上投影系数给 \(p'\) 中角变化的总误差小于 \(10^{-15}\)。零角热权在同体质量家族内部、原五座费米子塔内部相同。在共同权下使用群迹合计后得全谱 \(p'<-1.6\)，故高能段 \(p\) 一直为负。 [自由绕行矩][one] · [原高能全谱控制][gauge] · [含顶角证书][replay]

对每个固定 \(A\)，沿短线、以最近整数代表 \(d\) 计算自由一圈势差。原九家族覆盖费米子可能降幅，给出 \(\delta V/M_{\rm KK}^4>0.0081858d^2\)（\(0<|d|\le1/2\)）。上界使用五步度量的置换对称，\(\sum_{w\ne0}(w\cdot e)^2q_*(w)^{-4}=\tfrac12\sum_{w\ne0}q_*(w)^{-3}\)。直径壳计数给后一格和至多 \(8(20\zeta(3)+10\zeta(5))\)，且标量质量只减小各绕行权。计入费米子绝对上界的八倍权，总荷平方矩为 \((8+9)120+8\cdot2\cdot9=2184\)，得
\[
 0.0081858\,d^2 < \frac{V_A(de)-V_A(0)}{M_{\rm KK}^4}
 \le 105\,d^2.
\]
因此短线精确交点排除区包含归一化角代价至多 \(8.1858\times10^{-29}\) 的相位。表中见证的角代价在 \((2.18\times10^{-25},\,2.83\times10^{-21})\)。每个 \(A\) 的理想连续真空仍在零角。这里由两个匹配方程选择 \(d\) 与 \(\mu\)，一圈势给出相对角代价。包含顶相互作用的 Wilson 有效势和同一减除方案的有质量两圈阈值仍需计算。 [原费米子相对势][energy] · [零角全局下界][one] · [方向上界][angle-energy]

## 经典 RH、连续稳定族与实际编号

固定任意稳定中心 \((u_0,A_0=A(u_0))\)、单个表内顶输入，以及此连续模型的一个根 \((d_*,\mu_*)\)。Omega Math 所引用的经典 RH 冻结声明提供临界线前提。公开书面双钟盒计数于是给出每个充分高的 \((T,2T]\) 内至少 \(cT/\log T\) 枚计重实际零点，在周数坐标下满足
\[
 \operatorname{dist}_{\mathbb R/\mathbb Z}(u_n,u_0),\
 \operatorname{dist}_{\mathbb R/\mathbb Z}(d_n,d_*)
 < \frac{C}{2\pi\log T}.
\]
稳定开域内取各编号自身的 \(A(u_n)\)。固定正固有时窗内的稳定族谱连续、热核统一支配及常微分方程的连续依赖给出在同一 \(\mu_*\) 上的正三支和趋零极差。归一化角代价连续趋于该见证的正角代价。此处实际编号依赖所选的连续根与容差。逐输入的存在性无法推出某个编号恰等于该根，或一个编号同时对整个顶输入带精确匹配。给定容差的首个编号需要有效的算术起算高度与谱连续模，或独立的逐编号区间隔离。角根、势差与盒计数为公开书面推导和区间证书。冻结声明用于经典 RH 输入。 [Omega Math 第十五章][omega] · [经典 RH 冻结声明][rh] · [倍高窗双钟盒][count]

## 复算

在复算源码目录或既有 ZIP 的解包根目录，安装 python-flint 0.9.0 后运行两个模式。程序读取固定的公开输入，用严格比较检查质量夹区间、独立群系数、全塔误差、角盒与低角排除。普通模式与优化模式采用同一检查。

~~~sh
python3 -B ch39-fixed-body-wilson-top-crossing.py
python3 -B -O ch39-fixed-body-wilson-top-crossing.py
~~~

[book]: https://github.com/the-omega-institute/trureturing-books/pull/5520
[energy]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[count]: ch39-rh-reciprocal-log-dyadic-phase-boxes-fixed-scale.md
[one]: ch39-periodic-scalars-zero-wilson-crossing.md
[gauge]: ch39-periodic-scalars-two-loop-flow.md
[top]: ch39-periodic-scalars-top-yukawa-flow.md
[angle-energy]: ch39-periodic-scalars-actual-zero-angle-tolerance.md
[gap]: ch39-small-wilson-angle-excludes-all-common-matching-windows.md
[inputs]: https://arxiv.org/html/2510.01312v2#Sx1.T2
[replay]: ch39-fixed-body-wilson-top-crossing.py
