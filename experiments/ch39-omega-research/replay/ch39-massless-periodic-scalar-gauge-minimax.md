# 零质量周期复标量在零 Wilson 真空的最佳规范极差

固定 1 TeV 中心输入、五步度量、\(M_{\rm KK}=2\times10^{16}\) GeV、自旋 \(0011\)、原五座 Dirac 塔和九份体质量 \(10^9\) GeV 的完整周期复标量家族。以任意非负整数份的零体质量 \(Q,U,D,L,E\) 周期复标量及其共轭替代 15f70e86ae 的八份调谐双重态。在未破缺、零 VEV 的一圈高斯模型内，对每个允许的荷三、自对偶、保联络 \(C_5\) 等变 \(SU(2)\) 味联络，整个四维 Wilson 环面的唯一角真空仍是 \(b=0\)。在该真空和闭窗 \(10^{13}\le\mu/\mathrm{GeV}\le10^{15}\)，三支逆耦合的最小极差 \(\Delta_*\) 严格介于 \(0.00397838\) 与 \(0.00397840\)，故达不到 \(0.001\)。最少的实现是 \(2Q+3L+E\)，其匹配尺度约 \(3.03936104837482\times10^{14}\) GeV，三支逆耦合均大于 26。零质量、场表和一圈处方都是有效模型输入。[原调谐构造][massive] · [书稿 #5520][book] · [原费米子相对势 dd3e074][energy] · [复算][replay]

## 1. 唯一角真空与两条规范差

沿用 15f70e86ae §2 的归一化。写 \(Q[n]=|n|^2+(\sum_i n_i)^2\)、\(q_*(w)=w^{\mathsf T}(I-\mathbf 1\mathbf 1^{\mathsf T}/5)w\)，并让 \(b\) 取最近整数立方的代表。九份家族和原五塔的完整相对势严格大于 \(0.0040929 M_{\rm KK}^4|b|^2\)（\(b\ne0\)）。每个新增无质量复标量的相对势逐非零绕行含非负因子 \(1-\cos(2\pi q_rw\cdot b)\)。全固有时积分在无质量时仍收敛，因为逐绕行积分 \(\int_0^\infty \tau^{-3}k_w(\tau)\,d\tau\) 为 \(6/(\sqrt5\pi^6q_*(w)^4)\)，直径 \(j\) 壳有 \(20j^3+10j\) 项且 \(q_*(w)\ge j^2/2\)。原严格下界适用于每个固定的味联络。共轭改变 \(q_r\) 符号，对规范指标和角势均等价。零质量标量在 \(b=0\) 有无质量四维模式。这里的比较限于指定零 VEV 高斯背景上的角势。对另外指定的味联络基线 \(B(A)\)，若它取得最小值，联合最小点为 \(\arg\min B\times\{0\}\)。[九份家族的原证明][massive] · [绕行支配][energy]

写 \(A_k=\alpha_k^{-1}\)，\(A_k^0=4\pi/(g_k^0)^2\)，\(g^0=(0.467453,0.63811,1.0583)\)，\(B_{ij}=2\pi(A_i^0-A_j^0)\)。令 \(\mu_0=1\,\mathrm{TeV}\)、\(\ell=\log(\mu/\mu_0)\)、\(a=(M_{\rm KK}/\mu)^2\)、\(c=(M_{\rm KK}/\mu_0)^2=4\times10^{26}\)，并设
\[
 W_0=\frac12\int_a^c\Theta_0(\tau)\,\frac{d\tau}{\tau}=\ell+\delta,\qquad
 \Theta_0(\tau)=\sum_{n\in\mathbb Z^4}e^{-\tau Q[n]}.
\]
原五塔均读共同半角色，\(\sum_r\beta_r^{\rm Dirac}=(8/3,8/3,8/3)\)。九份完整标量家族共用曝光 \(W_s\)，系数为 \((6,6,6)\)。两项在 \(b=0\) 的规范差中精确消去，保留其完整谱与全部有限窗。令 \((i,j)=(30(\beta_1-\beta_2),6(\beta_2-\beta_3))\) 记标准模型加无质量增量的斜率。按色弱重数及 \(T_1=(3/5)Y^2\dim(r_3)\dim(r_2)\)，每个复标量取 \(\beta_k=T_k/3\)。

| 分量 | \(q_r=6Y_r\) | 每份 \(\beta\) | \((i,j)\) 增量 |
| --- | ---: | --- | --- |
| \(Q\) | \(1\) | \((1/30,1/2,1/3)\) | \((-14,1)\) |
| \(U\) | \(-4\) | \((4/15,0,1/6)\) | \((8,-1)\) |
| \(D\) | \(2\) | \((1/15,0,1/6)\) | \((2,-1)\) |
| \(L\) | \(-3\) | \((1/10,1/6,0)\) | \((-2,1)\) |
| \(E\) | \(6\) | \((1/5,0,0)\) | \((6,0)\) |

标准模型 \(\beta^{\rm SM}=(41/10,-19/6,-7)\) 给 \((218,23)\)。起点与全部生成元均满足 \(i+2j\equiv0\bmod6\)。两个有号差为
\[
 \begin{split}
 x=2\pi(A_1-A_2)&=B_{12}-(i/30)W_0+(218/30)\delta,\\
 y=2\pi(A_2-A_3)&=B_{23}-(j/6)W_0+(23/6)\delta.
 \end{split}
\]
因此 \(2\pi\Delta=\max(|x|,|y|,|x+y|)\)。由 \(Q[n]\ge|n|_1\)，取 \(z=e^{-\tau}\) 有 \(\Theta_0(\tau)-1\le8z(1+z^2)/(1-z)^4\)。整个窗口 \(a\ge400\)，所以 \(0<\delta\le\ell(\Theta_0(400)-1)<10^{-170}\)。[原场表与匹配归一化 §§1、3][massive]

## 2. 完整格点筛选和含 KK 的唯一最小尺度

设 \(R=2\pi(0.02776)\)。若某场表在某尺度有 \(\Delta\le0.02776\)，就有 \(|x|,|y|\le R\)。对 \((v,k,p,B)=(i,30,218/30,B_{12})\) 或 \((j,6,23/6,B_{23})\) 分别应用
\[
 \frac{k(B-R)}{12\log 10+10^{-170}}
 \le v
 \le\frac{k(B+R+p10^{-170})}{10\log 10}.
\]
分子为正，分母来自 \(W_0\) 的完整上下界。Arb 给出严格外界 \(181<i<219\)、\(26<j<33\)。这个步骤直接约束净斜率，允许任意大的场重数。矩形内恰有 38 个满足同余的整数对。在这个候选集合上作下界也覆盖非负场表所能达到的点。矩形外所有格点在整个闭窗上均严格大于 \(0.02776\)。

对矩形内的点，令 \(p_1=i/30,\ p_2=j/6\)。暂置 \(\delta=0\)。两差均严格下降。若 \(x+y\ge0\)，则 \(2\pi\Delta=\max(x,y,x+y)\) 严格下降。若 \(x+y\le0\)，则 \(2\pi\Delta=\max(-x,-y,-x-y)\) 严格上升。因而唯一最小点是 \((B_{12}+B_{23})/(p_1+p_2)\) 投影到闭 \(\ell\) 窗。令 \(t=\ell/(8\pi^2)\)、\(r_{ij}=(g_i^0)^{-2}-(g_j^0)^{-2}\)，则无 KK 交点 \(t_*=(r_{12}+r_{23})/(p_1+p_2)\) 和其内点签名 \(r_{12}-p_1t_*\) 都用精确有理数计算。复算逐点核对内点或边界位置、两差与总差的符号，以及极差夹界。此次 38 个 \(A_1=A_3\) 都严格落在窗内。上述单调性同时处理各点在两个窗端的极差。

恢复 KK 后，设 \(u=i/30-218/30,\ v=j/6-23/6\)。由绝对值及最大值的 Lipschitz 界，任一尺度的极差改变量至多
\[
 \frac{\max(|u|,|v|,|u+v|)}{2\pi}\,\delta<10^{-168}.
\]
这也控制取闭窗最小值后的改变量。矩形内最优点唯一为 \((190,28)\)，其余点严格高于 \(0.02775\)。第二名 \((204,30)\) 可由七份 \(L\) 实现，极差严格在 \((0.02775,0.02776)\)。其余 36 点严格高于 \(0.02776\)。复算输出全部 38 行签名。用 \(W_0^{\prime}=\Theta_0(a)\) 验证两差保持严格下降，并用总差的斜率和非零 KK 校正夹出交点位移，逐一验证这 38 个交点仍在窗内，且两差的符号保持。实数比较均用 Arb 有向区间。[有理数及区间复算][replay]

对 \((190,28)\)，精确差总和为 \(x+y=B_{13}-11\ell+\delta/10\)。由 \(W'_0(\ell)=\Theta_0(a)\)，\(x,y,x+y\) 的严格下降均保留。故唯一最小尺度仍由 \(A_1=A_3\) 决定，满足
\[
 \ell_*=\frac{B_{13}}{11}+\frac{\delta(\ell_*)}{110},\qquad
 303936104837480<\frac{\mu_*}{\mathrm{GeV}}<303936104837485.
\]
此处 \(A_1=A_3<A_2\)。无 KK 最优极差约为 \(0.00397838747883450226\)。完整模型的上述区间包含全部非零 KK 层的影响。

## 3. 最少份数和近最佳者的正性

把共轭计入对应总份数。记 \(Q,U,D,L,E\) 的份数为 \((n_Q,n_U,n_D,n_L,n_E)\)。到 \((190,28)\) 的两条丢番图方程等价于
\[
 n_L=5-n_Q+n_U+n_D,\qquad
 n_E=2n_Q-n_U-3.
\]
非负性给 \(n_Q\ge2\)，总份数 \(2n_Q+n_U+2n_D+2\ge6\)。等号强制 \((2,0,0,3,1)\)。最佳斜率的任一实现比这六份多出共同 \(\beta\) 增量 \(k/6\)，其中 \(k=2(n_Q-2)+n_U+n_D\ge0\)。每个整数 \(k\ge0\) 均可用再加 \(k\) 对 \(D+L\) 实现。

把 \(\Delta\le0.004\) 作为近最佳范围。它强制最佳斜率，并由两差夹出 \(26.44005<\ell<26.44011\)。在此区间复核各支绝对值。以 \(s=(10^9/M_{\rm KK})^2\)，九份家族的每份曝光 \(W_s\) 的零模项为 \((E_1(sa)-E_1(sc))/2\)，非零模项介于 0 和 \(10^{-170}\)。原五塔的半角色谱隙大于 \(0.12\)。沿短角 \(b=de\)、\(e=(0,0,1,-1)\)、\(|d|\le 1/1000\)，该谱隙仍大于 \((\sqrt{0.12}-6\sqrt2/1000)^2>0.11419\)。从 \(a>4300\) 和 \(K_\theta(5)\le4\Theta_0(5)\) 得逐塔曝光小于 \(10^{-200}\)。零角的第 \(m\) 支为
\[
 A_m=A_m^0-\frac{\beta_m^{\rm SM}\ell+6W_s+
          (\beta_m^{\,2Q+3L+E}+k/6)W_0+(8/3)W_h(A)}{2\pi}.
\]
六份实现的三支均在 \((26,26.10)\)。\(k=37\) 三支均大于 \(0.14\)，\(k=38\) 三支均为负。由于每步再减共同正数 \(W_0/(12\pi)\)，此近最佳范围中的场表三支为正当且仅当 \(0\le k\le37\)。极差下界本身适用于全部非负整数场表。[半角色谱隙][gap] · [复算][replay]

## 4. 固定六份实现上的真实零点

固定六份实现与上面完整谱的 \(\mu_*\)。对原双钟 \((u,d)=(x,x-y)\)，取首钟稳定域内任一开区间的内部中心 \(u_0\)，令 \(A(u)\) 为对应光滑联络，实际角为 \(b=de\)。下文 \(d\) 用距整数最近的提升。各标量的曝光至多等于同质量的零角曝光，因为自由热核的绕行系数非负。结合上一节逐费米子塔的统一小曝光，在 \(|d|\le1/1000\) 三支逆耦合仍大于 26。

在每个固定 \(A\) 上，\(\Delta(A,0)=\Delta_*\) 与 \(A\) 无关。用原零角构造 §4 的 Poisson 二阶矩
\[
 S_e(\tau)=\sum_w(w\cdot e)^2 k_w(\tau)\le\tau\Theta_0(\tau)/\pi^2
\]
逐荷估计曝光变化。Dirac 塔的绝对改变量至多 \(4q_r^2 d^2\int_a^c\Theta_0\,d\tau\)，复标量至多 \(q_r^2d^2\int_a^c e^{-\tau m_r^2/M_{\rm KK}^2}\Theta_0\,d\tau\)。用 \(\Theta_0(400)\) 控制 \(\Theta_0\)，无质量和费米子用积分长度上界 \(c\)，有质量家族用 \(1/s\)。将各塔乘 \(|\beta_{r,i}-\beta_{r,j}|/(2\pi)\) 后逐对求和，三对的变化系数均小于 \(1.4\times10^{28}\)。极差取三对绝对差之最大，所以
\[
 |\Delta(A,de)-\Delta_*|\le1.4\times10^{28}d^2 .
\]
例如 \(|d|\le10^{-19}\) 时偏差至多 \(1.4\times10^{-10}\)，故该邻域仍高于 \(0.001\)。非零角的定量结论针对这里固定的场表、尺度及所示误差。[零角热迹矩][massive]

同一 \(A\) 上的无量纲势差满足
\[
 0.0081858\,d^2
 \ \le\ \frac{V_A(de)-V_A(0)}{M_{\rm KK}^4}
 \ \le\ 1020\,d^2
 \qquad (|d|\le1/1000).
\]
下界用第 1 节及 \(|e|^2=2\)。上界用 \(1-\cos z\le z^2/2\)、\((w\cdot b)^2\le5q_*(w)|b|^2\)、完整绕行积分及
\(\sum_{w\ne0}q_*(w)^{-3}\le 8(20\cdot3/2+10\cdot5/4)=340\)，其中最后两个分数是 \(\zeta(3),\zeta(5)\) 的积分比较上界。计入原五塔热核支配的八倍权、九份标量和六份增量，色弱重数加权的 \(q_r^2\) 总和为 \(2142\)。上界每 \(|b|^2\) 的系数小于 510。[原相对势][energy] · [区间复算][replay]

经典 RH 的冻结声明 D5/S3/Zeros/GRH.riemannHypothesis 提供临界线输入。公开的倍高窗定理结合 Landau–Gonek 估计与双钟字符分离，以 \((u_0,0)\) 为中心，在每个充分高的 \((T,2T]\) 中给至少 \(c_0T/\log T\) 枚计重实际零点，两钟距中心的周数为 \(O(1/\log T)\)。这些编号都在稳定首钟域，各用自身 \(A(u_n)\)，保有三代手征核。在同一六份表与固定尺度上，其逆耦合极差为 \(\Delta_*+O((\log T)^{-2})\)，其相对各自零角的无量纲势差为 \(O((\log T)^{-2})\)。相位误差可代入上述两个二次界。倍高窗的起算高度仍依赖算术常数，精确满足 \(d_n=0\) 的编号仍待判定。盒计数和规范势使用各自的公开论证。[稳定首钟域][stability] · [倍高窗盒计数][rh-boxes] · [Omega Math 第十五章][omega-math] · [RH 冻结声明][frozen-rh]

## 5. 商群表示的同余

该同余也适用于任何降到标准模型群 \(G=(SU(3)\times SU(2)\times U(1))/\mathbb Z_6\) 的有限维复表示，包括忠实表示。对不可约表示写色、弱维数为 \(d_3,d_2\)，整数超荷为 \(q\)，全表示的色、弱指标为 \(T_3,T_2\)。归一化取基本表示指标 \(1/2\)。置
\[
 C=\operatorname{diag}(1,1,-2)/3,\qquad S=\operatorname{diag}(1,-1)/2,\qquad
 M=C+S+q/6 .
\]
商群的单位回路使 \(\exp(2\pi i M)=1\)。这就是同时取 \(SU(3)\) 中心 \(e^{2\pi i/3}\)、\(SU(2)\) 中心 \(-1\) 和 \(U(1)\) 相位 \(e^{2\pi i/6}\) 的中心关系，故 \(M\) 的各权为整数。色弱生成元无迹，交叉迹消失，因而
\[
 6\operatorname{tr} M^2=d_3d_2 q^2/6+6T_2+8T_3 .
\]
用两个简单余根 \(\operatorname{diag}(1,-1,0)\)、\(\operatorname{diag}(1,-1)\)，逐色弱重数记迹，各自的平方迹为 \(4T_3\)、\(4T_2\)。余根权为整数且和为零。逐权 \(m^2\equiv m\bmod2\)，故平方迹为偶数，\(2T_3,2T_2\in\mathbb Z\)。于是对该表示的复标量一圈增量
\[
 j=2(T_2-T_3)\in\mathbb Z,\qquad
 i+2j=d_3d_2q^2/6-6T_2-4T_3
      =6\operatorname{tr}M^2-12(T_2+T_3)\in6\mathbb Z .
\]
指标对直和相加，故结论逐场累加。这给出同一个零角极差下界，只要新增复标量仍共用 \(W_0\) 且其参考角为普通周期。第 3 节的六份最少性和正性分类针对原五种分量。

## 6. 与已有结果的关系和复算

原五塔在零角的普适消项及纯 SM 最优性已有低角排除证书。带调谐质量的 15f70e86ae 给出同一套九份周期家族下的精确交点，且其尺度落在本闭窗内。随后 [fe6c558c9 的固定质量小角证书](ch39-periodic-scalars-actual-zero-angle-tolerance.md) 给出该调谐谱的实际零点容差。在基线 3aec3c76e 的公开树中，本轮检索未发现等价的全场表证书。新证书给出全零体质量场表的整格约束、含完整 KK 谱的锐极差、最小实现和固定模型的实际零点逼近。要得到达到 \(0.001\) 的零角真空，必须改变本模型至少一项输入。此前的质量调谐给出一种可行改动，统一作用量是否能决定这些输入仍开放。[低角排除][gap] · [原调谐构造][massive] · [公开基线][baseline] · [统一问题][roadmap]

用 Python 3 与 python-flint 在复算目录执行任一命令。程序核对源文件摘要，复用九份家族的绕行界，并输出整数格、Arb 符号、完整谱误差、正性与角变化界。[复算程序][replay]

~~~sh
python3 -B ch39-massless-periodic-scalar-gauge-minimax.py
python3 -B -O ch39-massless-periodic-scalar-gauge-minimax.py
~~~

[book]: https://github.com/the-omega-institute/trureturing-books/pull/5520
[energy]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[massive]: https://github.com/the-omega-institute/trureturing-experiments/blob/15f70e86ae103e96d56d6bdad12117ef0ee4d50b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-zero-wilson-crossing.md
[gap]: https://github.com/the-omega-institute/trureturing-experiments/blob/9ccb78954024199c7b4e956121781e8f6d2e4617/experiments/ch39-omega-research/replay/ch39-small-wilson-angle-excludes-all-common-matching-windows.md
[stability]: https://github.com/the-omega-institute/trureturing-experiments/blob/93fa51bfbe12983f52d356755c733b769fafea2b/experiments/ch39-omega-research/replay/ch39-adjacent-serre-real-phase-separation.md
[rh-boxes]: https://github.com/the-omega-institute/trureturing-experiments/blob/f454a4630a07f7b64acc4226d0e6ccaba0e42f7c/experiments/ch39-omega-research/replay/ch39-rh-reciprocal-log-dyadic-phase-boxes-fixed-scale.md
[omega-math]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[frozen-rh]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[roadmap]: https://github.com/the-omega-institute/trureturing-books/blob/268bda810e83a7ebea8c4aecd516c4a473396364/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md
[baseline]: https://github.com/the-omega-institute/trureturing-experiments/tree/3aec3c76e6df84bd67f8a38bb83fa5db280377d4/experiments/ch39-omega-research
[replay]: ch39-massless-periodic-scalar-gauge-minimax.py
