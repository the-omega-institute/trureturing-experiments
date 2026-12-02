# 精确调谐的周期标量模型在短线中央带只有零角交点

沿用 15f70e86ae 模型的自旋 \(0011\)、原五座 Dirac 塔、九份体质量 \(10^9\,\mathrm{GeV}\) 的完整周期复标量家族、八份周期弱双重态和 \(M_{
m KK}=2\times10^{16}\,\mathrm{GeV}\)。匹配尺度 \(\mu\) 用原消元式，双重态质量 \(m_H\) 用原有限曝光方程的唯一正根。令 \(d\) 为短线差钟的最近有号周数。对每个允许的光滑、自对偶、保联络 \(C_5\) 等变的荷三 \(SU(2)\) 味联络，在 \(0<|d|\le1/4000\) 上有
\[
\Delta(d):=\max_i A_i(d)-\min_i A_i(d)\ \ge P(d) > 362000\,d^2 .
\]
零角三支逆耦合精确相等且大于 \(28.60931\)，因此它是此闭带唯一的规范正交点。由原四维势能界，每个固定味联络沿中央短线另有 \((V_A(de)-V_A(0))/M_{\rm KK}^4>0.0081858d^2\)。中央带结论是指定一圈模型内的书面证明，覆盖整个稳定味联络族和任意小的非零 \(d\)。[原书稿 #5520][book] · [原费米子相对势][energy] · [零角势与匹配][crossing]

## 1. 匹配的中心投影

写 \(e=(0,0,1,-1)\)、\(h=e/2\)、\(Q[v]=|v|^2+(\sum_i v_i)^2\)。费米子总角色为 \(h+qde\)，复标量为 \(qde\)。两类均用单塔曝光 \(W=\tfrac12\int_a^c K(\tau)\,d\tau/\tau\)，其中 \(a=(M_{\rm KK}/\mu)^2\)，\(c=(M_{\rm KK}/\mu_0)^2\)，\(\mu_0=1\,\mathrm{TeV}\)。费米子热迹计两份秩二味协变 Laplace 谱，复标量热迹每个颜色弱分量计一份平坦动量谱。颜色与弱重数已含在 \(T_i\) 中，再分别乘 \(4/3\) 和 \(1/3\) 形成一圈 \(\beta_{r,i}\)。它们以 \(-\beta_{r,i}W_r/(2\pi)\) 进入逆耦合。[原谱及一圈式][fixed] · [原周期标量归一化][crossing]

取 \(P=D_{12}+\tfrac25 D_{23}=A_1-\tfrac35 A_2-\tfrac25 A_3\)，其中 \(D_{ij}=A_i-A_j\)。它消去共同平移。逐塔投影系数如下，标量行已计入九份。

| 谱 | \(Q\) | \(U\) | \(D\) | \(L\) | \(E\) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Dirac | \(-8/5\) | \(4/5\) | \(0\) | \(0\) | \(4/5\) |
| 完整复标量家族 | \(-18/5\) | \(9/5\) | \(0\) | \(0\) | \(9/5\) |

八份双重态总系数 \((4/5,4/3,0)\) 的投影为零，故其所有 KK 模在每个 \(d\) 都消去。标准模型系数的投影为 \(44/5\)，因此原精确对数尺度 \(\ell=\log(\mu/\mu_0)=2\pi P(A^0)/(44/5)\) 消去常数加跑动项。零角的 Dirac 五塔共用 \(W^F_h\)，完整复标量家族也共用同一曝光。恰由 \(m_H\) 的有限积分等式消去剩余的 \(D_{23}(0)\)。在这同一尺度上对任意 \(d\) 有
\[
2\pi P(d)=\frac95\big(2W_Q^S-W_U^S-W_E^S\big)
           +\frac45\big(2W_Q^F-W_U^F-W_E^F\big).
\]
由于 \(P=A_1-(3A_2+2A_3)/5\)，有 \(|P|\le\Delta\)。[原有限积分和精确消元][crossing] · [原群迹表][fixed]

## 2. 周期标量的零动量差

令 \(s=(10^9/M_{\rm KK})^2\)，\(F_q(d)=\frac12\int_a^c e^{-\tau(s+2q^2d^2)}\,d\tau/\tau\)。在整个中央带可以直接用 \(n=0\) 的 Fourier 子空间。\(Q[e]=2\)，且 \(F_1\ge F_4\ge F_6\)。由 \(1-e^{-x}\ge xe^{-x}\) 和 \(2a<c\) 得
\[
 F_1-F_4\ \ge\ 15d^2\int_a^{2a}e^{-\tau(s+32d^2)}\,d\tau
 \ \ge\ 15a e^{-2a(s+32/4000^2)}d^2 .
\]
故 \(2F_1-F_4-F_6\) 至少同样大。Arb 以 \(159885<a<159886\) 包住精确窗，用端点单独界定前因子和指数，所得系数大于 \(1265169\)。[复算程序][replay]

## 3. 非交换热迹的二阶余项

对固定味联络把扭转实现为同一光滑厄米丛上的平坦协变导数平移。以 \(d\) 为参数，取 \(D_d=(\nabla_h+2\pi i d\,v)/(2\pi)\)、\(v=qe\)、\(H(d)=D_d^*D_d\)。Dirac 正谱热迹用两个副本，原负手征核为空。标量改用周期丛，在 \(H(d)\) 上加 \(sI\)，并限制到固定的 \(n\ne0\) Fourier 子空间。该子空间在整个参数带约化 \(H(d)\)、\(H'(d)\)。在这两个设置中 \(H(d)\) 非负、自伴，有紧预解，共同算子域为 \(H^2\)，共同形式域为 \(H^1\)。标量限制时取相应闭子空间内的 Sobolev 域。对平直度量和恒定 \(v\)，\(B=H'\) 是沿 \(v^\sharp\) 的归一化协变导数乘 \(-2i\)，\(H''=2Q[v]I\)。在 \(H^1\) 上有
\[
 \|Bf\|^2\le 4Q[v]\|D_df\|^2 .
\]
这是 \(B^*B\le4Q[v]H\) 的形式意义。无需 \(B\) 与 \(H\) 对易。[归一化与反酉结构][energy]

记 \(K_\tau(d)=\operatorname{Tr}e^{-\tau H(d)}\)。以下 Duhamel 公式取固定 \(\tau>0\)。热半群把 \(L^2\) 映入各阶 Sobolev 域，并由上式给出 \(\|Be^{-tH}\|=O(t^{-1/2})\)。在 \(d\) 的紧邻域，对右端的轻微移参也有同阶估计，因为 \(H'(d+\eta)-B=2\eta Q[v]I\)。正时间热因子是迹类，其迹范数在闭的正时间区间和该参数邻域有界，可由热核支配或标量格和直接得到。

为在迹范数中展开，按 \(H(d+\eta)=H(d)+\eta B+\eta^2Q[v]I\) 迭代 Duhamel 至二阶。每次在公共域上由 \(\partial_t(e^{-(\tau-t)H(d)}e^{-tH(d+\eta)})\) 积分，端点由强连续和 \(t^{-1/2}\) 界控制。在时间有序单纯形中，每个 \(B\) 与其右侧热因子配对，给可积的 \(t_j^{-1/2}\) 奇性。最长热间隔至少为 \(\tau/(n+1)\)，取其中一半作迹类因子，另一半仍能承担与 \(B\) 的配对。含至少三次 \(\eta B+\eta^2Q[v]I\) 的余项因而为 \(O(|\eta|^3)\) 迹范数，给出二阶迹展开。相同的时间分割允许在一阶迹公式内再对参数求导，插入的一阶算子仍分别由右侧热因子平滑，标量项来自 (H'')。由此可在迹下求二阶导。循环性作用于这些平滑化的迹类乘积。在二阶项中，沿同一时间间隔 \(u\) 的积分长度为 \(\tau-u\)，被积迹关于 \(u=\tau/2\) 对称，故
\[
 K_\tau''=-\tau\operatorname{Tr}(H''e^{-\tau H})
       +\tau\int_0^\tau\operatorname{Tr}(Be^{-uH}Be^{-(\tau-u)H})\,du .
\]
将最后的迹在 \(H\) 的正交本征基展开。对 \(0<u<\tau\)，它等于非负和 \(\sum_{i,j}|B_{ij}|^2e^{-u\lambda_i-(\tau-u)\lambda_j}\)。指数的凸性给
\[
 e^{-u\lambda_i-(\tau-u)\lambda_j}
 \le \frac u\tau e^{-\tau\lambda_i}
     +\left(1-\frac u\tau\right)e^{-\tau\lambda_j}.
\]
由 \(B\) 的对称性与形式界，两项加权和至多 \(4Q[v]\operatorname{Tr}(H e^{-\tau H})\)。使用 \(x e^{-x/2}\le2/\mathrm e\)，得到
\[
 |K_\tau''|\le 2\tau Q[v]K_\tau+4\tau^2Q[v]\operatorname{Tr}(H e^{-\tau H})
 \le (2+8/\mathrm e)\,\tau Q[v]K_{\tau/2}.
\]

平行四元数反酉把 \(h+qde\) 变为 \(-h-qde\)。因 \(2h\) 是整格，平坦规范识别将后者变为 \(h-qde\)，故费米子迹关于零角为偶函数。标量剩余迹的偶性来自 \(n\mapsto-n\) 保持 \(n\ne0\)。两类的 \(K_\tau'(0)=0\)。

原 \(C_5\) Gram 估计给 \(s(h)>0.12\)，由协变导数平移和平方根本征值的 min–max 界，在中央带统一有 \(\lambda>g_F=0.11419\)。标量 \(n\ne0\) 由 \(Q[n]\ge1\) 及反三角不等式得到 \(\lambda>g_S=0.98\)，非负体质量还可抬高该界。热核支配与自由格和给两类剩余迹 \(K_5\le4.1\)。因此 \(K_{\tau/2}\le4.1e^{-(\tau/2-5)g}\) 对 \(\tau\ge a\) 成立。将泰勒公式的 \(d^2/2\) 与曝光的 \(1/2\) 合并，积分上端放宽到无穷，得到每塔
\[
 \big|W_{\rm rem}(d)-W_{\rm rem}(0)\big|
 \le \frac{(2+8/\mathrm e)\,4.1}{g}\,
             e^{-(a/2-5)g}q^2d^2.
\]
这是随 \(d^2\) 消失的误差界，估计常数只依赖谱隙与时间 5 的迹界，对味联络一致。两组投影在 \(d=0\) 的剩余曝光各自抵消。用表中绝对权重加总，\(2\pi P\) 中的误差小于 \(10^{-3950}d^2\)。结合零动量下界，Arb 给出 \(P/d^2>362000\)。[Gram 谱隙与短时迹界][gap] · [复算程序][replay]

## 4. 全环筛选与实际零点

全环上仍可用同一个 \(P\) 筛选。记 \(r_q=\|qd\|_{\mathbb R/\mathbb Z}\)，\(F(r)=\tfrac12\int_a^c e^{-\tau(s+2r^2)}d\tau/\tau\)。逐荷选最近有号提升。因 \(Q[n]\) 是偶整数，\(n\ne0\) 的 \(Q[n]\ge2\)，从而移后的非零动量平方至少为 \((\sqrt2-\sqrt2/2)^2=1/2\)。标量余曝光各在 \([0,R_S]\)，其中 \(R_S=1.025\, e^{-(a-5)/2}/a\) 来自 \(K_5\le\Theta_0(5)<1.025\)。费米子设
\[
 g_q=\max(0,\sqrt{0.12}-\sqrt2\,r_q)^2.
\]
取 \(R_q=4.1\ell\)，当 \(g_q>0\) 时可将它收紧为与 \(4.1e^{-(a-5)g_q}/(2ag_q)\) 的最小值。则 \(0\le W_q^F\le R_q\)。交点全环上必须满足
\[
 -2R_S-\tfrac89 R_1\ \le\ 2F(r_1)-F(r_4)-F(r_6)\
 \le\ 2R_S+\tfrac49(R_4+R_6).
\]
若已认证的差钟相位区间整体违反上面的必要条件，就能排除对应的实际编号而无需计算完整味谱。独立公开证书 2637811a6 对同一模型在整个短线圆上给出 \(\Delta\le0.001\Rightarrow |d|<1.60\times10^{-14}\)。这个必要半径严格小于 \(1/4000\)，故结合中央带严格界，零角是整个短线圆的唯一规范正交点。全环推论使用该证书的已公开外区结果。[原平方根位移估计][gap] · [独立公开的全圆容差界][outer]

中央带内，容差 \(\Delta\le\varepsilon\) 与 \(d\ne0\) 要求 \(|d|<\sqrt{\varepsilon/362000}\)。例如 \(\varepsilon=0.001\) 时要求 \(|d|<5.256\times10^{-5}\)。高度不超过 \(10^6\) 的完整公开普查给出最小差钟距离大于 \(1.2888\times10^{-7}\) 周，故这段前缀在 \(|d|\le2/25\) 的稳定编号均严格失配。原倍高窗计数使用经典 RH 冻结声明提供的临界线输入，与周期标量的上界结合后给出 \(\Delta=O((\log T)^{-2})\) 的实际零点近似命中。要判定百万高度以上有无精确零角，需要检验正零点纵坐标是否落在 \(2\pi\mathbb Z/|\vartheta_{724}-\vartheta_{804}|\)。物理统一还需要主作用选择味联络、场谱、质量和匹配处方。中央带不等式本身只用谱与模型数据。[百万高度普查][prefix] · [倍高窗盒计数][boxes] · [Omega Math 第十五章][omega-math] · [经典 RH 冻结声明][rh]

## 5. 显示小数与复算

单独将 \(\mu=50017863218931.56\,\mathrm{GeV}\) 和 \(m_H=13673.794663892555\,\mathrm{GeV}\) 当作精确有限小数。Arb 保留有限窗两端和非零 KK 余项，得零角 \(P\in(6.68567,6.68569)\times10^{-17}\)，\(D_{23}\in(3.51348,3.51350)\times10^{-17}\)，\(\Delta<9\times10^{-17}\)。这两个有限小数让零角的精确等耦合丢失。它们仍给 \(159885<a<159886\)，中央带二阶估计对 \(P(d)-P(0)\) 保持成立，加上 \(P(0)>0\) 即知该小带没有精确交点。书稿采用原精确调谐，显示位数造成的残差只用于核对舍入敏感性。[原精确参数定义][crossing] · [复算程序][replay]

在复算目录以 Python 3.12 和 python-flint 0.9.0 运行。脚本核对原报告和复算输入的 SHA-256，使用有理数和单线程 256 位 Arb 检查场表、投影、窗、质量夹区间、谱界、导数余项及两小数的中心残差。算子论证见 §3。

~~~sh
python3 -B ch39-periodic-scalars-central-gauge-uniqueness.py
python3 -B -O ch39-periodic-scalars-central-gauge-uniqueness.py
~~~

两种模式均退出 0，标准错误为空。标准输出逐字节相同，共 830 字节，SHA-256 为 `5bac03ce5d128d60533ccb83d814311d25a2e3bfdb682858da28c62ee674ed56`。

[book]: https://github.com/the-omega-institute/trureturing-books/pull/5520
[energy]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[crossing]: https://github.com/the-omega-institute/trureturing-experiments/blob/15f70e86ae103e96d56d6bdad12117ef0ee4d50b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-zero-wilson-crossing.md
[fixed]: ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md
[gap]: https://github.com/the-omega-institute/trureturing-experiments/blob/9ccb78954024199c7b4e956121781e8f6d2e4617/experiments/ch39-omega-research/replay/ch39-small-wilson-angle-excludes-all-common-matching-windows.md
[outer]: https://github.com/the-omega-institute/trureturing-experiments/blob/2637811a61f1d545bde2f28b9656c115d80c7a76/experiments/ch39-omega-research/replay/ch39-periodic-scalars-full-circle-exclusion.md
[prefix]: ch39-periodic-scalars-million-height-prefix.md
[boxes]: ch39-rh-reciprocal-log-dyadic-phase-boxes-fixed-scale.md
[omega-math]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[replay]: ch39-periodic-scalars-central-gauge-uniqueness.py
