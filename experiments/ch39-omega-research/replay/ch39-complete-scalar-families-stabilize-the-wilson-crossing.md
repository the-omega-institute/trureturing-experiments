# 九份完整复标量家族使半周成为四维 Wilson 势的严格全局极小

固定原一圈模型的光滑稳定精确交点。取同一个荷三、自对偶、带保联络 \(C_5\) 提升的 \(SU(2)\) 味联络 \(A_*\)，原费米子自旋 \(0011\)，以及 \(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)、\(\mu_*=6.6994323374\ldots\times10^{14}\,\mathrm{GeV}\)。加入九份味单态复标量，每份含完整的 \(10\oplus\overline5\) 标准模型分量，公共体质量 \(m=10^9\,\mathrm{GeV}\)。预先给整数超荷为 \(q\) 的标量边界指定独立的外部平坦角色 \(-qh\)，其中 \(h=(0,0,1/2,-1/2)\)。在原 1 TeV 输入和匹配处方下，三支逆耦合在原 \(\mu_*\) 仍精确相等，公共值大于 \(24.6893\)。在固定 \(A_*\) 的整个四维 Wilson 环面上，每个非零位移 \(t\) 的最近整格立方代表满足
\[
 V(h+t)-V(h)>0.0040929\,M_{\rm KK}^4\,|t|^2 .
\]
这里 \(V\) 是原五座费米子塔和新增高斯标量的相对一圈实势。九份、质量和边界角色都是构造的输入。边界把各标量谱的周期点预先配在 \(h\)，全局估计验证完整物质势确实在那里取极小。[已合并书稿 #5520][book] · [原固定尺度交点][crossing] · [原五塔势差][energy]

## 1. 两种谱权

以共同 Wilson 和乐 \(b\in\mathbb T^4\) 的四个周数为坐标，令 \(G_0=I-\mathbf1\mathbf1^{\mathsf T}/5\)、\(Q[n]=n^{\mathsf T}G_0^{-1}n\)、\(q_*(w)=w^{\mathsf T}G_0w\)。原费米子塔 \(r\) 的角色是 \(\sigma+q_rb\)，其中 \(\sigma\equiv h\bmod\mathbb Z^4\)。其负手征热迹 \(K_\theta\) 计入每个四维 Dirac 正谱层一次，包含两份秩二味谱。光滑荷三自对偶联络排除平行负手征零模。平坦扭转保持指标，三个正手征零模在角差中消去。标量使用味平凡线和标量拉普拉斯谱，每个动量和每个色弱分量只计一个复场。它的角色为 \(q_r(b-h)\)，质量平方为 \(m^2+M_{\rm KK}^2 Q[n+q_r(b-h)]\)。原匹配中的轻场继续由基线计入。新增的场是标准模型规范表示，可用 \(10\oplus\overline5\) 表示内容记账，其动力学采用标准模型规范零模与高斯标量算子。[原 Dirac 计数与反项][energy] · [复标量层与规范迹][higgs]

Hosotani 的连续 Wilson 相机制已把边界条件与一圈和乐势联系起来。已有完整表示实验采用弧壳上的 \(SU(5)\) Wilson 背景和离散轴势。这里的比较使用固定光滑味联络、全四环面绕行和原有限固有时匹配。[连续 Wilson 相][hosotani] · [弧壳阈值][arc-matter] · [弧壳轴势][arc-potential]

| 分量 | \(SU(3)\times SU(2)\) | \(q=6Y\) | 色弱重数 \(m_r\) | 指标 \((T_1,T_2,T_3)\) |
| --- | --- | ---: | ---: | --- |
| \(Q\) | \((\mathbf3,\mathbf2)\) | 1 | 6 | \((1/10,3/2,1)\) |
| \(U\) | \((\overline{\mathbf3},\mathbf1)\) | −4 | 3 | \((4/5,0,1/2)\) |
| \(D\) | \((\overline{\mathbf3},\mathbf1)\) | 2 | 3 | \((1/5,0,1/2)\) |
| \(L\) | \((\mathbf1,\mathbf2)\) | −3 | 2 | \((3/10,1/2,0)\) |
| \(E\) | \((\mathbf1,\mathbf1)\) | 6 | 1 | \((3/5,0,0)\) |

每份共有 15 个复分量，\(\sum_r m_rq_r^2=120\)。相对势用色弱维数计简并。规范匹配用 \(T_1=(3/5)Y^2m_r\)，非阿贝尔基本表示的指标 \(1/2\) 再乘另一因子的维数。两种计数分别进入外部动量行列式与规范二点函数。[原一圈规范场表][higgs]

## 2. 全环面势能间隙

令 \(\tau\) 为以 \(M_{\rm KK}^2\) 缩放的固有时，\(s=(m/M_{\rm KK})^2\)。全固有时势用 \(\tau^{-3}d\tau\)。在共同减去 \(b=h\) 的处方下，每个 Dirac 层的系数为 \(+1/(8\pi^2)\)，每个复标量分量为 \(-1/(16\pi^2)\)。这是实欧氏作用的 \(-2\log(p^2+m^2)\) 与 \(+\log(p^2+m^2)\) 经固有时展开和四维外部动量积分所得。体质量只给标量热迹乘上 \(e^{-s\tau}\)。[圈因子及全积分归一化][energy] · [原四维 Hessian][hessian]

对每个绕行 \(w\)，自由系数和费米子热迹的绕行展开为
\[
 k_w(\tau)=\frac{\pi^2}{\sqrt5\,\tau^2}e^{-\pi^2q_*(w)/\tau},\qquad
 K_\theta(\tau)=\sum_w a_w(\tau)e^{2\pi i w\cdot\theta}.
\]
原味丛的平行四元数反酉给 \(a_w\in\mathbb R\)，自伴性给 \(a_{-w}=a_w\)，热核支配给 \(|a_w|\le4k_w\)。共同的 \(w=0\) 项抵消。设 \(f_j(x)=1-\cos(jx)\)、\(x=2\pi w\cdot t\)。因为每个 \(\sigma+q_rh\) 是二阶角色或平凡角色，其相位的正弦为零。于是费米子势的可能降幅在逐个非零绕行上，最多是 \(8 k_w\sum_r m_r f_{q_r}(x)/(16\pi^2)\)，含 Dirac 与复标量圈因子之比 \(2\) 及热核秩上界 \(4\)。标量在 \(h\) 的角色都为零，每份的势增加恰为 \(e^{-s\tau}k_w\sum_r m_r f_{q_r}(x)/(16\pi^2)\)。两式还要乘共同的积分权 \(\tau^{-3}d\tau\)，给出以 \(M_{\rm KK}^4\) 为单位的能量密度。逐项比较可积分，因 \(\int k_w\tau^{-3}d\tau=6/(\sqrt5\pi^6q_*(w)^4)\)，而该非零格和收敛。[实绕行迹与短时抵消][energy] · [线性字符源判据][torsion]

把九份先当作无质量，八份覆盖费米子的最大降幅。只取余下一份的 \(Q\) 与四对绕行 \(w=\pm e_i\)，这里 \(e_i\) 是标准坐标基。每个 \(q_*(\pm e_i)=4/5\)，且在 \(|t_i|\le1/2\) 时 \(f_1(2\pi t_i)=2\sin^2(\pi t_i)\ge8t_i^2\)。正反各一次，\(Q\) 有六个复分量，按 \(i\) 求和给 \(|t|^2\)。这部分的无量纲增量至少为
\[
 C_0|t|^2,\qquad C_0=\frac{36}{\sqrt5\,\pi^8(4/5)^4}
 =0.0041424623422\ldots .
\]

再扣除全部九份的质量损失。由 \(1-e^{-s\tau}\le\sqrt{s\tau}\)、\(f_q(x)\le(qx)^2/2\) 及 \(G_0\ge I/5\)，有 \((w\cdot t)^2\le5q_*(w)|t|^2\)。代入
\[
 \int_0^\infty k_w(\tau)\tau^{-5/2}\,d\tau
 =\frac{\Gamma(7/2)}{\sqrt5\,\pi^5 q_*(w)^{7/2}}.
\]
用五元组 \((w_1,w_2,w_3,w_4,0)\) 模共同平移表示整格，取最小项为零。直径恰为 \(j\ge1\) 的五元组有 \((j+1)^5-2j^5+(j-1)^5=20j^3+10j\) 个。中心化后两极坐标的差仍为 \(j\)，这两项的平方和至少 \(j^2/2\)，故 \(q_*(w)\ge j^2/2\)。积分比较给 \(\zeta(2)<2\)、\(\zeta(4)<4/3\)，从而
\[
 \sum_{w\ne0} q_*(w)^{-5/2}
 \le 2^{5/2}\bigl(20\zeta(2)+10\zeta(4)\bigr)<302.
\]
因此全部九份的无量纲损失严格小于
\[
 |t|^2\,9\,\frac{600}{8}\frac m{M_{\rm KK}}\,
 \frac{302\,\Gamma(7/2)}{\sqrt5\,\pi^5}
 < 0.00004951\,|t|^2.
\]
净系数下界为 \(0.0040929603630\ldots\)（舍去格和后用 \(302\) 得到）。对全环面的每个 \(t\ne0\) 成立。绝对一致收敛的二阶绕行和也给 \(D_b^2 V(h)\ge 2(0.0040929) M_{\rm KK}^4 I\) 的二次型下界，坐标仍以周数计。比较对满足同一热核支配的各个光滑稳定味联络统一成立。字符 \(q_Q=1\) 读取四个独立和乐，因而同时覆盖十五个二阶竞争点。九份给出充分构造，最少份数仍待确定。[二阶格和与源曲率][hessian] · [十五个二阶竞争点][torsion] · [区间复算][replay]

## 3. 原固定尺度交点

在 \(h\) 全部标量共享周期谱 \(\Theta_0(\tau)=\sum_n e^{-\tau Q[n]}\)。设 \(a=(M_{\rm KK}/\mu_*)^2\)、\(c=(M_{\rm KK}/\mu_0)^2\)、\(\mu_0=1\,\mathrm{TeV}\)。每个表示每层的复标量一圈系数是 \(T_i/3\)，表中指标每支合计为 2。九份的总 \(\Delta\beta_i=6\)。相同谱形与相同体质量使三支共享
\[
 W_s=\frac12\int_a^c e^{-s\tau}\Theta_0(\tau)\,\frac{d\tau}{\tau}.
\]
在 \(h\) 的同一匹配式内，\(\Delta A_i=-6W_s/(2\pi)\)，其中 \(A_i=4\pi/g_i^2\)。每对差值严格保持原值，因此同一个 \(M_{\rm KK}\) 下的原 \(\mu_*\) 仍为精确交点。匹配在 \(\mu_0\) 使用原给定边界。[原两差消元和 \(2\pi\) 归一化][crossing] · [复标量的单层 \(\beta\) 系数][higgs]

由 \(Q[n]\ge |n|_1\) 得 \(\Theta_0(a)\le(1+2/(e^a-1))^4<1.025\)，原交点有 \(800<a<900\)。将积分上端延到无穷大，用 \(as=(m/\mu_*)^2<1\)。在 \(v=1\) 分割 \(E_1(as)=\int_{as}^\infty e^{-v}dv/v\)，得 \(E_1(as)\le-\log(as)+1/e\)。故
\[
 W_s\le\frac{\Theta_0(a)}2 E_1(as)
 <1.025\left(\log(\mu_*/m)+\frac1{2e}\right).
\]
原公共逆耦合大于 \(38\)，而共同减量小于 \(13.3107\)，故新公共逆耦合大于 \(24.6893\)。体质量为正且高于低能匹配尺度。这里保留原有限固有时窗和原低能输入，标量全部动量层都计入。公共阈值结论要求表中五个表示在 \(h\) 共享谱，离开 \(h\) 后各荷角色可分离。[精确能窗与原公共值][crossing] · [区间复算][replay]

## 4. 实际零点能给出的信息

原双钟把实际零点的正纵坐标读成 \((u,d)=(x,x-y)\)，其中 \(u\) 选味联络 \(A(u)\)，\(b=de\)、\(e=(0,0,1,-1)\)。沿该线 \(|t|^2=2\,\operatorname{dist}(d,1/2)^2\)。若同一味联络内的无量纲角能量损失至多 \(\varepsilon>0\)，新势的下界要求
\[
 \operatorname{dist}(d,1/2)<\sqrt{\varepsilon/(2\cdot0.0040929)} .
\]
反向，上文收敛的二阶绕行和统一有界，且在 \(h\) 逐项驻定，故角能量损失也有统一的二次上界。稳定 \(A(u)\) 族上，原有限窗阈值局部 Lipschitz，新增标量贡献对 \(d\) 光滑且在半周驻定。沿用已有倒对数盒计数，在 RH 下每个充分高的倍高窗 \((T,2T]\) 至少有 \(c_1 T/\log T\) 枚实际零点（计重，\(c_1>0\)），同时达到三支正逆耦合极差 \(O((\log T)^{-1})\)，以及相对各自 \(A(u)\) 上半周的无量纲角能量损失 \(O((\log T)^{-2})\)。若比较不同 \(u\) 的总能量，连续的角无关基线 \(B(u)\) 仍进入比较，其 \(u\) 方向变化需要单独受控。已有无条件固定盒等分布也给每组固定正容差的正下自然密度。[原双钟及稳定族][crossing] · [RH 下逐倍高窗盒计数][rh-boxes] · [实际零点的角差连续性][dyadic]

《Omega Math》所引冻结 RH 声明提供临界线输入。势能不等式和匹配是以上模型内的书面推导与区间复算。把半周和这份物质谱从统一作用量本身选出，仍需给出固定边界角色、物质内容及允许变分的动力学。给出有限的首命中编号还需定位 \(u_*\) 并数值化计数常数和谱连续模。实际编号上的精确相等，以及允许味联络和 Wilson 角同时变化时的全局真空，仍是不同的待证条件。[《Omega Math》第十五章][omega-math] · [冻结 RH 声明][frozen-rh]

## 5. 复算

在 `replay/` 下运行 Python 3 和 python-flint。程序核对五份输入文档的 SHA-256，独立重算角色、群指标、原尺度消元、质量损失常数与阈值上界，在单线程 256 位 Arb 中检查严格区间。全时绕行比较和算术盒计数分别依据上文推导和所引公开证书。[复算程序][replay]

~~~sh
python3 -B ch39-complete-scalar-families-stabilize-the-wilson-crossing.py
python3 -B -O ch39-complete-scalar-families-stabilize-the-wilson-crossing.py
~~~

[book]: https://github.com/the-omega-institute/trureturing-books/pull/5520
[crossing]: https://github.com/the-omega-institute/trureturing-experiments/blob/4a0fd49b801d95db84805d4a145287d4cba1ca04/experiments/ch39-omega-research/replay/ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md
[energy]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[hessian]: https://github.com/the-omega-institute/trureturing-experiments/blob/c2846db9ef876133ae403d3df9fa9fdcabfc6ab9/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-hessian-on-flat-holonomy-torus.md
[torsion]: https://github.com/the-omega-institute/trureturing-experiments/blob/78557f201fe765e97ff17129d56d70d046e39f24/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-two-torsion-obstruction.md
[higgs]: https://github.com/the-omega-institute/trureturing-experiments/blob/e53f2fe3be48d5edcc2d761d286034c7574a4171/experiments/ch39-omega-research/replay/ch39-coherent-heat-bound-full-higgs-no-positive-light-crossing.md
[rh-boxes]: https://github.com/the-omega-institute/trureturing-experiments/blob/f454a4630a07f7b64acc4226d0e6ccaba0e42f7c/experiments/ch39-omega-research/replay/ch39-rh-reciprocal-log-dyadic-phase-boxes-fixed-scale.md
[dyadic]: https://github.com/the-omega-institute/trureturing-experiments/blob/8574a471d7300829e58d327b41d08ac34ac1ec11/experiments/ch39-omega-research/replay/ch39-actual-zero-wilson-energy-and-gauge-spread-in-dyadic-windows.md
[omega-math]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[frozen-rh]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[replay]: ch39-complete-scalar-families-stabilize-the-wilson-crossing.py
[arc-matter]: https://github.com/the-omega-institute/trureturing-experiments/blob/8574a471d7300829e58d327b41d08ac34ac1ec11/experiments/ch39-omega-research/replay/ch39-su5-complete-matter.py
[arc-potential]: https://github.com/the-omega-institute/trureturing-experiments/blob/8574a471d7300829e58d327b41d08ac34ac1ec11/experiments/ch39-omega-research/replay/ch39-su5-wilson-vacuum.py
[hosotani]: https://doi.org/10.1016/0003-4916(89)90015-8
