# 零 Wilson 真空中七份周期弱双重态的最优质量上界

在固定普通周期模型中，取三支 \(1\,\mathrm{TeV}\) 输入各自的边际区间，允许七份同型弱双重态有不同体质量。零 Wilson 角处三支逆耦合若精确交汇，**至少六份体质量小于 \(961\,\mathrm{GeV}\)，至少一份小于 \(475\,\mathrm{GeV}\)**。即使把三支输入在整个盒中自由调节，也至多有一份体质量达到 \(1\,\mathrm{TeV}\)。七个排序质量各有一个最优上界，都由同一输入角点决定。[固定普通周期模型][model] · [边际输入盒与离散格点][marginal]

## 有限窗中的精确条件

沿用五步度量、规范零模、自旋 \(0011\)、原五座 Dirac 塔、\(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\) 和九份体质量 \(10^9\,\mathrm{GeV}\) 的完整周期 \(10\oplus\overline5\) 复标量家族。其余七份为普通周期、味单态的色单态复弱双重态，\(Y=1/2\)，在未破缺、零标量 VEV 的一圈高斯模型中采用共同的有限固有时窗。九份家族已足以使每个允许的固定味联络上的零 Wilson 角成为四维角势的唯一全局极小。七份弱双重态逐绕行只增加非负的相对势，对任何非负质量均保留这个结论。[原费米子相对势][energy] · [全角势界][model]

令 \(\mu_0=10^3\,\mathrm{GeV}\)。输入盒为
\[
[g_{1,-},g_{1,+}]\times[g_{2,-},g_{2,+}]\times[g_{3,-},g_{3,+}]
=[0.467426,0.467480]\times[0.63808,0.63814]\times[1.0553,1.0613].
\]
表中 \(g_1=\sqrt{5/3}\,g_Y\)。对 \(A_i=4\pi/g_i^2\)，令 \(X\) 为七份双重态的总曝光。原五塔、九份家族各对三支给同一个折扣。单份双重态的增量为 \((1/10,1/6,0)\)，分别乘其完整 KK 曝光。将差方程乘 \(2\pi\)，得到
\[
0=2\pi(A_1-A_2)-\frac{109}{15}t+\frac{X}{15},\qquad
0=2\pi(A_2-A_3)-\frac{23}{6}t-\frac{X}{6}.
\]
故交汇唯一确定
\[
t=\log(\mu/\mu_0)=\frac{\pi}{22}(5A_1-3A_2-2A_3),\qquad
X=\frac{\pi}{22}(-115A_1+333A_2-218A_3).
\]
整个盒满足 \(24.6114<t<24.6598\) 和 \(171.61<X<176.08\)，包含于原 \(10^{13}\) 至 \(10^{15}\,\mathrm{GeV}\) 交汇窗。色支的公共逆耦合在 \((28.49,28.8)\)，它仅用原五塔和九份家族的共同折扣。既有报告给出了七份可行子域及其余子域内八份的可行性。[边际盒、公共逆耦合与场数][marginal] · [1 TeV 输入 Table 2][inputs]

写 \(a(t)=(M_{\rm KK}/\mu_0)^2e^{-2t}\)、\(c=(M_{\rm KK}/\mu_0)^2\)，以及
\[
\Theta_0(s)=\sum_{n\in\mathbb Z^4}\exp[-s(|n|^2+(\textstyle\sum_i n_i)^2)],\qquad
W_m(t)=\frac12\int_{a(t)}^c e^{-s m^2/M_{\rm KK}^2}\Theta_0(s)\frac{ds}{s}.
\]
令 \(\delta(t)=W_0(t)-t\) 以及 \(D_m(t)=W_0(t)-W_m(t)\)。对固定 \(t\)，\(D_m\) 从零开始随 \(m\ge0\) 连续严格上升，且趋于 \(W_0(t)\)。在整个盒上，\(a>150000\)，由 \(Q[n]\ge |n|_1\) 得 \(0<\delta,\delta'<10^{-65000}\)。此处
\[
\delta'=\Theta_0(a)-1,\qquad
\partial_t D_m=\Theta_0(a)(1-e^{-a m^2/M_{\rm KK}^2}).
\]
七份谱在指定输入精确交汇当且仅当
\[
\sum_{j=1}^7 D_{m_j}(t)=F_7(g),\qquad F_7(g)=7t-X+7\delta(t).
\]
盒上 \(-3.53714569320<7t-X<0.74704124766\)。这些数界仅描述无尾余量，以下比较采用完整 \(F_7\)。[完整曝光与有限窗口][model] · [区间复算][replay]

## 同一输入角点与排序极值

设 \(g_*=(0.467426,0.63814,1.0553)\)。对 \(0\le k\le7\) 和一组固定的非负质量 \(m_1,\ldots,m_k\)，定义
\[
S(g)=F_7(g)-\sum_{j=1}^k D_{m_j}(t(g)),\qquad
R=7\delta'-\sum_{j=1}^k\partial_t D_{m_j}.
\]
由 \(0\le \partial_t D_m\le1+\delta'\)，得 \(-k\le R\le7\delta'\)。直接对三个 \(A_i\) 求导，
\[
\nabla_A S=\frac{\pi}{22}(150+5R,\,-354-3R,\,204-2R).
\]
三项在全盒上的符号严格为 \(+,-,+\)。各 \(A_i\) 随本支 \(g_i\) 严格下降，因此 \(S\) 的唯一最大点是 \(g_*\)，唯一最小点是对角 \(g^\mathrm{opp}=(0.467480,0.63808,1.0613)\)。这个比较把阈值的 \(t(g)\) 依赖保留在同一函数内。特别地，任意固定七份非负质量，可在盒内找到输入使之精确交汇，当且仅当 \(\sum_j D_{m_j}(t(g_*))\le F_7(g_*)\)。充分性来自从 \(g^\mathrm{opp}\) 到 \(g_*\) 的线段及介值定理，因为 \(F_7(g^\mathrm{opp})<0\) 且所有损失非负。

把七份质量按从重到轻排序，记第 \(k\) 项为 \(m_{(k)}\)。在任何精确交汇处，
\[
kD_{m_{(k)}}(t(g))\le \sum_{j=1}^7D_{m_j}(t(g))=F_7(g).
\]
对 \(k\) 份相同的候选质量应用上面的角点比较，得到 \(kD_{m_{(k)}}(t(g_*))\le F_7(g_*)\)。令 \(t_*=t(g_*)\)、\(F_*=F_7(g_*)\)。由于 \(0<F_*<W_0(t_*)\)，对每个 \(k=1,\ldots,7\) 都有唯一有限的 \(M_k>0\) 使 \(kD_{M_k}(t_*)=F_*\)，从而 \(m_{(k)}\le M_k\)。取 \(k\) 份质量 \(M_k\) 和 \(7-k\) 份零体质量即可在 \(g_*\) 精确取等。每个 \(k\) 的取等质量组由这一构造分别给出。

若要求七份质量都严格正，则对 \(k<7\) 取充分小的 \(\epsilon>0\)，令其余 \(7-k\) 份质量为 \(\epsilon\)，前 \(k\) 份共同质量 \(m_\epsilon\) 由
\[
kD_{m_\epsilon}(t_*)=F_*-(7-k)D_\epsilon(t_*)
\]
唯一确定。只要 \(7D_\epsilon(t_*)<F_*\)，便有 \(m_\epsilon>\epsilon\)。当 \(\epsilon\downarrow0\)，\(m_\epsilon\uparrow M_k\)，所以这些严格上界仍是上确界。\(k=7\) 时七份同取正质量 \(M_7\) 即可取等。即使要求输入位于盒的内部，也可让输入从内部趋向角点，并用连续严格单调的曝光方程得到相同上确界。

## 逐质量数值预言

在 \(g_*\)，有 \(t_*=24.6233879777659866\ldots\)、\(\mu_*=4.940848352967021\ldots\times10^{13}\,\mathrm{GeV}\)、\(F_*=0.7470412476579911\ldots\)。下表每行给出 \(M_k\) 的严格双边夹区间。排序质量必须小于相应的**右端点**。

| 从重到轻的名次 \(k\) | \(M_k\) 的下端点（GeV） | \(M_k\) 的上端点（GeV） |
|---:|---:|---:|
| 1 | 1560.252462 | 1560.252463 |
| 2 | 960.657683 | 960.657684 |
| 3 | 754.958001 | 754.958002 |
| 4 | 642.207518 | 642.207519 |
| 5 | 568.469237 | 568.469238 |
| 6 | 515.428457 | 515.428458 |
| 7 | 474.917645 | 474.917646 |

Arb 对每一行验证 \(kD_{\rm lo}<F_*<kD_{\rm hi}\)。正质量的零模曝光用 \(\tfrac12[E_1((m/\mu)^2)-E_1((m/\mu_0)^2)]\)，非零 KK 模的损失用 \([0,10^{-65000}]\) 内的上界包住。程序在同一 \(t_*\) 得到 \(2D_{1000}=0.79659959929705\ldots>F_*\)。因此两份达到 \(1\,\mathrm{TeV}\) 已足以排除精确交汇。六份低于 \(961\,\mathrm{GeV}\) 和一份低于 \(475\,\mathrm{GeV}\) 的更细读数分别来自第 2 和第 7 项。[Arb 区间复算][replay]

这些质量是指定谱在 \(b=0\) 的最低未破缺模式质量。边际盒是公开 Table 2 的三个一维区间的笛卡儿积。赋予联合置信度需要联合似然或后验。表中耦合按标准模型场内容提取。若额外双重态在 \(\mu_0\) 以下参与物理过程，它们会改变低能可观测量到跑动耦合的匹配，须在扩展场表下重新提取 \(g_i(\mu_0)\)。上界因此是对这套固定输入与一圈模型的条件预言。

## 实际零点与复算

质量上界来自有限固有时和盒上单调性的书面证明。Omega Math 所引用的经典 RH 冻结声明提供实际零点的临界线输入。公开倍高窗计数允许在稳定首钟和趋零差钟条件下逼近零角。实际零点精确实现该角仍需证明差钟为整周。已公开的全带前缀核验在 \(0<\gamma\le10^6\) 排除这一等式。由单一作用量选出场表、输入边界和质量仍是独立的动力学问题。[Omega Math 第十五章][omega] · [RH 冻结声明][rh] · [倍高窗计数][boxes] · [百万高度的有限证书][prefix] · [书稿 #5520][book]

在复算目录或完整 ZIP 的解压目录运行以下命令。程序使用 Python 3 和 python-flint，以 SHA-256 固定两个复用源文件，并以有向区间核验盒端点、KK 尾、排序上确界和亚 TeV 排除。

~~~sh
python3 -B ch39-seven-periodic-doublet-mass-bounds.py
python3 -B -O ch39-seven-periodic-doublet-mass-bounds.py
~~~

[model]: ch39-periodic-scalars-zero-wilson-crossing.md
[marginal]: ch39-periodic-scalars-marginal-input-box.md
[replay]: ch39-seven-periodic-doublet-mass-bounds.py
[inputs]: https://arxiv.org/html/2510.01312v2#Sx1.T2
[energy]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[boxes]: ch39-rh-reciprocal-log-dyadic-phase-boxes-fixed-scale.md
[prefix]: ch39-periodic-scalars-million-height-prefix.md
[book]: https://github.com/the-omega-institute/trureturing-books/pull/5520
