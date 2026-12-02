# 周期复标量使零 Wilson 角同时成为规范交点和势能唯一极小

固定五步度量、原五座 Dirac 塔、自旋 \(0011\)、原 1 TeV 中心输入和 \(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)。对任意光滑、自对偶、保联络 \(C_5\) 等变的荷三 \(SU(2)\) 味联络 \(A\)，加入九份体质量 \(10^9\,\mathrm{GeV}\) 的完整 \(10\oplus\overline5\) 复标量家族，以及八份共同体质量 \(m_H\) 的色单态弱双重态 \(Y=1/2\)。所有新增场均为周期味单态，外加边界角色恒为零。取下文唯一确定的 \(m_H\in(13673.79465,13673.79467)\,\mathrm{GeV}\)，三支逆耦合在 \(b=0\)、\(\mu=5.001786321893156\ldots\times10^{13}\,\mathrm{GeV}\) 精确相等，公共值大于 \(28.60931\)。对每个固定 \(A\)，完整的一圈物质势在四维 Wilson 环面的 \(b=0\) 有唯一全局极小。结论使用规范零模、正体质量、无标量 VEV、自由高斯行列式和指定匹配窗。这些都是有效模型输入。[书稿 #5520][book] · [原费米子相对势 dd3e074][energy] · [原五塔全窗排除 9ccb78954][exclude]

## 1. 场表与角色

令 \(e=(0,0,1,-1)\)、\(h=e/2\)，用周数写 Wilson 角 \(b\in\mathbb R^4/\mathbb Z^4\)。原自旋角色 \(\sigma=(0,0,1/2,1/2)\equiv h\)，原费米子总角色为 \(\sigma+q_rb\)。新增标量总角色恰为 \(q_rb\)。记 \(G_0=I-\mathbf 1\mathbf 1^{\mathsf T}/5\)，\(Q[n]=n^{\mathsf T}G_0^{-1}n=|n|^2+(\sum_i n_i)^2\)。每个标量分量的完整平方质量谱为 \(m_r^2+M_{\rm KK}^2 Q[n+q_rb]\)，\(n\in\mathbb Z^4\)。原三个手征零模的轻场贡献沿用原基线。新增标量的正体质量与高斯处方给出零 VEV。[原五塔谱与有限匹配][fixed] · [旧半周标量场表][half]

| 新增分量 | \(SU(3)\times SU(2)\) | \(q=6Y\) | 每份色弱重数 | 每份 \((T_1,T_2,T_3)\) | 份数与体质量 |
| --- | --- | ---: | ---: | --- | --- |
| \(Q\) | \((\mathbf3,\mathbf2)\) | 1 | 6 | \((1/10,3/2,1)\) | \(9,\ 10^9\,\mathrm{GeV}\) |
| \(U\) | \((\overline{\mathbf3},\mathbf1)\) | −4 | 3 | \((4/5,0,1/2)\) | \(9,\ 10^9\,\mathrm{GeV}\) |
| \(D\) | \((\overline{\mathbf3},\mathbf1)\) | 2 | 3 | \((1/5,0,1/2)\) | \(9,\ 10^9\,\mathrm{GeV}\) |
| \(L\) | \((\mathbf1,\mathbf2)\) | −3 | 2 | \((3/10,1/2,0)\) | \(9,\ 10^9\,\mathrm{GeV}\) |
| \(E\) | \((\mathbf1,\mathbf1)\) | 6 | 1 | \((3/5,0,0)\) | \(9,\ 10^9\,\mathrm{GeV}\) |
| \(H\) | \((\mathbf1,\mathbf2)\) | 3 | 2 | \((3/10,1/2,0)\) | \(8,\ m_H\) |

同一规范归一化下，\(T_1=(3/5)Y^2\dim(r_3)\dim(r_2)\)。Dirac 层和复标量层分别乘 \(4/3\) 和 \(1/3\)。完整家族每支的指标都是 2。这里用 \(10\oplus\overline5\) 记场表，规范算子沿用未破缺 SM 的规范零模。[群迹与处方][half]

## 2. 整个四维环面上的势能界

用 \(\tau=M_{\rm KK}^2t\) 写固有时。相对势按 \(M_{\rm KK}^4\) 归一化，取完整 \((0,\infty)\) 积分，权重为 \(\tau^{-3}d\tau\)。每个 Dirac 层的热迹系数为 \(+1/(8\pi^2)\)，每个复标量分量的系数为 \(-1/(16\pi^2)\)。角无关的零绕行在 \(V_A(b)-V_A(0)\) 中消去。原负手征平方给两份秩二味 Laplace 谱。令 \(q_*(w)=w^{\mathsf T}G_0w\)，其绕行热迹系数 \(a_w(\tau)\) 实且满足 \(|a_w|\le4k_w\)，其中
\[
 k_w(\tau)=\frac{\pi^2}{\sqrt5\,\tau^2}\exp[-\pi^2 q_*(w)/\tau].
\]
实性来自平行四元数反酉，绝对值界来自覆盖空间热核支配。自旋 \(h\) 是二阶点，故 \(\sin(2\pi w\cdot h)=0\) 逐项成立。写 \(f_q(w,b)=1-\cos(2\pi q\,w\cdot b)\)。原费米子势在每个绕行的可能降幅由 \(8k_w\sum_r\dim(r_3)\dim(r_2)f_{q_r}(w,b)/(16\pi^2)\) 控制。每份无质量周期标量家族恰给 \(k_w\sum_r\dim(r_3)\dim(r_2)f_{q_r}(w,b)/(16\pi^2)\) 的增加。[费米子实绕行与支配][energy] · [八份覆盖的原估计][half]

将九份家族暂取无质量。八份覆盖上界，余下一份只取 \(Q\) 分量及 \(w=\pm e_i\) 的八个绕行。对最近整格立方代表 \(b\)，\(q_*(\pm e_i)=4/5\)，且 \(1-\cos(2\pi b_i)\ge8b_i^2\)。积分给 \(C_0|b|^2\)，其中 \(C_0=36/[\sqrt5\pi^8(4/5)^4]\)。恢复九份的体质量，逐项使用 \(1-e^{-s\tau}\le\sqrt{s\tau}\)、\(s=(10^9/M_{\rm KK})^2\)、\((w\cdot b)^2\le5q_*(w)|b|^2\) 和家族荷平方矩 120。旧证书的整格直径计数给 \(\sum_{w\ne0}q_*(w)^{-5/2}<302\)，质量损失系数小于 \(0.00004951\)，未截断的净系数下界大于 \(0.0040929\)。这里的逐项比较只要求费米子参考角色是二阶点，以及标量参考角色是零。本模型在 \(b=0\) 满足这两个条件。[原直径格和与质量损失 §§1–2][half] · [Arb 复算][replay]

每份 \(H\) 在每个绕行另给 \(2e^{-(m_H/M_{\rm KK})^2\tau}k_w f_3(w,b)/(16\pi^2)\ge0\)。合计得
\[
 \frac{V_A(b)-V_A(0)}{M_{\rm KK}^4}>0.0040929\,|b|^2
 \qquad (b\ne0).
\]
绕行积分为 \(6/(\sqrt5\pi^6 q_*(w)^4)\)，乘二阶导数的至多一次 \(q_*(w)\) 后仍绝对可和，因直径 \(j\) 壳有 \(20j^3+10j\) 项而 \(q_*\ge j^2/2\)。故同一个二阶支配给出与 \(A\) 无关的上界 \(V_A(b)-V_A(0)=O(M_{\rm KK}^4|b|^2)\)，以及 \(D_b^2V_A(0)\succeq 2(0.0040929)M_{\rm KK}^4 I\)。在任意事先固定的味联络基线 \(B(A)\) 上加相对势时，每个允许的 \(A\) 都由同一个角 \(b=0\) 实现其纤维内最小值。若 \(B\) 有最小值，则联合最小点集是 \(\arg\min B\times\{0\}\)。这一步保留基线及其味方向变分作为输入。[旧曲率证书][hessian]

## 3. 精确匹配尺度与唯一质量调谐

在 \(b=0\)，原五塔共享角色 \(h\) 的曝光 \(W_h(A)=\tfrac12\int_a^c K_h(\tau)d\tau/\tau\)，总一圈系数每支 \(8/3\)。完整标量家族共享 \(W_s=W_{10^9\,\mathrm{GeV}}\)，九份总系数每支 6。八份 \(H\) 的总系数向量为 \((4/5,4/3,0)\)。定义 \(\mu_0=1\,\mathrm{TeV}\)、\(\ell=\log(\mu/\mu_0)\)、\(a=(M_{\rm KK}/\mu)^2\)、\(c=(M_{\rm KK}/\mu_0)^2\)。用原给定 \(g_i^0=(0.467453,0.63811,1.0583)\)、\(A_i^0=4\pi/(g_i^0)^2\)、\(D_{ij}^0=A_i^0-A_j^0\) 和 SM 系数 \(\beta^{\rm SM}=(41/10,-19/6,-7)\)。对单份双重态的 \(\beta^H=(1/10,1/6,0)\)，记八份总曝光为 \(X=8W_{m_H}\)。两条差值方程为
\[
 2\pi D_{12}=2\pi D_{12}^0-\frac{109}{15}\ell+\frac{X}{15},
 \qquad
 2\pi D_{23}=2\pi D_{23}^0-\frac{23}{6}\ell-\frac{X}{6}.
\]
取 \(D_{12}+\tfrac25D_{23}\) 消去双重态，零点唯一给出
\[
 \ell_0=\frac{2\pi(D_{12}^0+\tfrac25D_{23}^0)}{44/5}
 =24.635646042949466\ldots,\qquad
 \mu_0e^{\ell_0}=5.001786321893156\ldots\times10^{13}\,\mathrm{GeV}.
\]
由第二式得到 \(X_*=6(2\pi D_{23}^0-\tfrac{23}{6}\ell_0)=173.85245606124337\ldots\)，每份 \(W_*=X_*/8=21.73155700765542\ldots\)。此时 \(a=159885.736635828\ldots,\ c=4\times10^{26}\)。[原边界及跑动][fixed] · [1 TeV 输入表][inputs]

周期复标量的曝光为
\[
 W_m=\frac12\int_a^c \Theta_0(\tau)e^{-\tau m^2/M_{\rm KK}^2}\,\frac{d\tau}{\tau},
 \qquad \Theta_0(\tau)=\sum_{n\in\mathbb Z^4}e^{-\tau Q[n]}.
\]
其在 \(m\ge0\) 连续且严格递减。由 \(Q[n]\ge|n|_1\) 得 \(\Theta_0(a)-1\le 8x(1+x^2)/(1-x)^4\)，\(x=e^{-a}\)。非零 KK 模合计不超过 \(\ell_0(\Theta_0(a)-1)\)，该上界小于 \(10^{-69000}\)。零模对正质量给
\[
 \frac{E_1((m/\mu)^2)-E_1((m/\mu_0)^2)}2 .
\]
这保留了有限窗的 1 TeV 减项，质量为零时零模曝光为 \(\ell_0\)。Arb 验证 \(W_{13600\,\mathrm{GeV}}-W_*>0.0054\)、\(W_{13700\,\mathrm{GeV}}-W_*<-0.0019\)。介值定理给唯一正质量，进一步夹在 \(13673.79465\) 与 \(13673.79467\,\mathrm{GeV}\) 之间。仅允许同型周期复双重态提供非共同规范投影，且其他新增谱全群通用时，即使七份质量各自可调且允许为零，仍有 \(\sum_j W_{m_j}\le7W_0<172.45<X_*\)。故在该类内八份是最小数。完整家族的九份来自充分的势能估计，其最少份数另待判定。[Arb 复算][replay]

色支的纯 SM 逆耦合为 \(38.666178790611\ldots\)。原 \(C_5\) Gram 界给 \(s(h)>0.12\)。由 \(K_h(5)\le4\Theta_0(5)\) 和谱隙，
\[
 W_h(A)\le\frac{2\Theta_0(5)}{0.12\,a}\,e^{-0.12(a-5)}<10^{-8000}.
\]
九份完整家族的共同折扣 \(6W_s/(2\pi)=10.056868105450\ldots\)。色中性的 \(H\) 对色支无贡献。故三支公共逆耦合一致落在 \((28.60931,28.60932)\)，公共值可随 \(A\) 有极小变化。角、尺度和调谐质量均与 \(A\) 无关。[统一半角色谱隙 §1][exclude] · [Arb 复算][replay]

## 4. 实际零点的近似命中

沿书稿的同源双钟 \((u,d)=(x,x-y)\)，取稳定首钟 \(u\) 给出的味联络 \(A(u)\)，以及 \(b=de\)。在共同固定的 \(a,c\) 窗，原费米子与新增标量各绕行的零角一阶变化都为零。适用于所有这些 \(A(u)\) 的显式支配来自
\[
 S_e(\tau)=\sum_w(w\cdot e)^2 k_w(\tau)
 \le \frac{\tau Q[e]}{2\pi^2}\Theta_0(\tau).
\]
该式由自由 Poisson 公式在零角色沿 \(e\) 求二阶导得到。动量侧的导数为 \(-2\tau Q[e]\Theta_0(\tau)\) 加非负项，绕行侧为 \(-4\pi^2 S_e(\tau)\)。每塔的曝光差由 \(|\cos z-1|\le z^2/2\) 及 \(|a_w|\le4k_w\) 控为 \(4\pi^2 q_r^2d^2\int_a^c S_e(\tau)\,d\tau/\tau\)。新增标量用系数 \(\pi^2q_r^2d^2\) 并可保留质量指数。因此固定窗内三支逆耦合极差是 \(O(d^2)\)，常数对 \(A\) 一致。同一 \(A\) 上的无量纲角能损失介于 \(2(0.0040929)\operatorname{dist}(d,\mathbb Z)^2\) 和某个统一常数乘 \(\operatorname{dist}(d,\mathbb Z)^2\) 之间。[原低角绕行估计 §§1–2][exclude]

在 \(\operatorname{dist}(d,\mathbb Z)\le1/1000\) 内还可直接核对三支都大于 27。原五塔统一谱隙 \(s_r>(\sqrt{0.12}-6\sqrt2/1000)^2>0.11419\) 使每塔曝光小于 \(10^{-7900}\)。标量热迹的平坦绕行系数为正，任一角色的热迹都不超过周期热迹，所以各支标量折扣都至多为其零角值。这些估计适用于原连续稳定族的任何首钟，无须逐零点重调质量。[低角统一谱隙][exclude] · [Arb 复算][replay]

同分支的有限零点证书已在前 754 枚中认证第 237、315、483、754 枚的稳定首钟与低角窗成员资格。这四枚满足上述正性条件。在固定的新尺度下评估指定的极差容差，仍可用各自的有理高度夹区间对相位和阈值逐枚复算。[有限低角编号][low-ordinals]

固定任意稳定开区间中的首钟中心 \(u_0\)。用经典 RH 输入的已有倍高窗盒计数，以 \((u_0,0)\) 为中心，每个充分高的 \((T,2T]\) 有至少 \(c_0T/\log T\) 枚计重实际零点，满足 \(\operatorname{dist}(d_n,\mathbb Z)=O(1/\log T)\)。这些编号在同一尺度取得正耦合、逆耦合极差 \(O((\log T)^{-2})\) 及各自味联络上的无量纲角能损失 \(O((\log T)^{-2})\)。起算高度和首个满足指定实际容差的编号需要数值化算术常数或有限零点区间验算。仍未知哪枚真零点精确满足 \(d_n=0\bmod1\)。Omega Math 所引的经典冻结 RH 声明给出临界线输入。盒计数、Wilson 势与规范匹配在这里分别使用公开书面推导和区间计算。[倍高窗算术证书][rh-boxes] · [Omega Math 第十五章][omega-math] · [经典 RH 冻结声明与公理记录][frozen-rh]

## 5. 与既有构造的关系和复算

原费米子势已证明半周交点输给同一联络的零角，且周期 \(Y=1/2\) 标量会加大这项势差。旧九家族构造用角色 \(-qh\) 把标量的周期点移到半周，并沿用原能标。把旧式换成 \(t=b-h\) 后，原奇荷费米子在 \(t=0\) 的总角色仍是零，本构造在零角的原奇荷角色却是 \(h\)，其谱隙与规范差方程也随之改变。原秩五轻谱实验已算得相同的零模消元尺度与质量根。两个 Dirac 双重态的总一圈系数恰等于八个复标量双重态，故秩五轻谱的总曝光 (43.46311401531084ldots) 乘四就是本构造的 (X_*)，其零模质量根也为 (13673.794663892555ldots,mathrm{GeV})。旧实验的两条轻层来自味扭转后的矢量型 Dirac 谱，完整匹配的标尺随零点和标记选择。这里复用该投影和旧绕行估计，在原荷三秩二味背景与固定 \(M_{\rm KK}\) 上同时实现周期零角选择、固定能窗交汇和对 \(A\) 一致的势能下界。在所核对的公开记录中，前述三种构造各自提供部分机制。[原相对势][energy] · [旧带补偿的半周构造][half] · [秩五的两条 Dirac 双重态][rank-five] · [相同尺度及零模根][two-zeros] · [首零点的完整秩五谱][first-zero]

周期边界、场的数目与表示、正质量调谐、自旋及高维有效处方由模型指定。真实粒子内容和一圈处方的物理适用性仍待检验。要由统一作用量确定味联络、场谱和参数，还需独立的动力学选择。用 RH 定位算术编号不会为这些场或质量提供推导。[书里的统一问题][roadmap]

在复算目录用 Python 3 和 python-flint 运行下列命令。程序核对六份输入的 SHA-256，复用旧绕行常数的 Arb 检查，独立重算群指标、有限窗、质量夹区间、最小双重态数和正性。热核支配、介值定理及零点盒计数的适用前提见各节推导。[复算程序][replay]

~~~sh
python3 -B ch39-periodic-scalars-zero-wilson-crossing.py
python3 -B -O ch39-periodic-scalars-zero-wilson-crossing.py
~~~

[book]: https://github.com/the-omega-institute/trureturing-books/pull/5520
[energy]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[exclude]: https://github.com/the-omega-institute/trureturing-experiments/blob/9ccb78954024199c7b4e956121781e8f6d2e4617/experiments/ch39-omega-research/replay/ch39-small-wilson-angle-excludes-all-common-matching-windows.md
[fixed]: https://github.com/the-omega-institute/trureturing-experiments/blob/4a0fd49b801d95db84805d4a145287d4cba1ca04/experiments/ch39-omega-research/replay/ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md
[half]: https://github.com/the-omega-institute/trureturing-experiments/blob/7edb605f579818fb658ce99a8638d7d78b74a259/experiments/ch39-omega-research/replay/ch39-complete-scalar-families-stabilize-the-wilson-crossing.md
[hessian]: https://github.com/the-omega-institute/trureturing-experiments/blob/c2846db9ef876133ae403d3df9fa9fdcabfc6ab9/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-hessian-on-flat-holonomy-torus.md
[inputs]: https://arxiv.org/html/2510.01312v2#Sx1.T2
[rank-five]: https://github.com/the-omega-institute/trureturing-experiments/blob/7edb605f579818fb658ce99a8638d7d78b74a259/experiments/ch39-omega-research/replay/ch39-rank-five-input-box-two-doublets.md
[two-zeros]: https://github.com/the-omega-institute/trureturing-experiments/blob/27910297215c74dc243528c5c6d6a79da0f8caeb/experiments/ch39-omega-research/replay/ch39-two-fixed-zeros-common-winding-resonance.md
[first-zero]: https://github.com/the-omega-institute/trureturing-experiments/blob/1b3e0270eb3f6a1be71e541f719614968c5e8491/experiments/ch39-omega-research/replay/ch39-first-zero-native-minimum-winding.md
[low-ordinals]: https://github.com/the-omega-institute/trureturing-experiments/blob/1c11383be8ba9feb07d17f0279d163b035825bb7/experiments/ch39-omega-research/replay/ch39-zero-angle-ordinals-and-universal-gauge-spread.md
[rh-boxes]: https://github.com/the-omega-institute/trureturing-experiments/blob/f454a4630a07f7b64acc4226d0e6ccaba0e42f7c/experiments/ch39-omega-research/replay/ch39-rh-reciprocal-log-dyadic-phase-boxes-fixed-scale.md
[omega-math]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[frozen-rh]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[roadmap]: https://github.com/the-omega-institute/trureturing-books/blob/268bda810e83a7ebea8c4aecd516c4a473396364/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md
[replay]: ch39-periodic-scalars-zero-wilson-crossing.py
