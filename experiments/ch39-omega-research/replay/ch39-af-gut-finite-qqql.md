# 同一实际零点壳的标量读数容许不同的 \(QQQL\) 响应

**手工推导，附精确有限复算。** 在第 39 章主联络定义容许的有限时间配对下，取两份作用，分别令 \(c_6=0,1\)。沿用同一实际零点、十九站球壳、联络、二次算子和四扇区有效读法。两份作用的无费米源权重逐背景相等。因此全部归一化标量壳关联和原真空能读数相等。同一个规范单态四费米关联则分别为 \(0\) 和 \(288i\)，采用下文的无量纲格点归一。[固定书稿的主联络及四问](https://github.com/the-omega-institute/trureturing-books/blob/544460107002790d42b65a2ec64fbfea8485be33/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#def-ch39-af-gut-master-connection) · [实际零点上的四扇区读出](https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-shared-zero-four-sector-readout.md)

## 共同输入与构造

可固定共同反射模型的参考正零点 \(n=2\,852\,211\,511\)，并取其实际双钟和素数二相位。十九个非负整数站满足 \(x^2+y^2+z^2=867\)。平方弦长不超过 \(804\) 的 \(135\) 条边沿用源处方。一旦指定读法，实际零点与壳确定钟、边相位及相应有限矩阵读数。完整单代账本在 \(Q_{\rm em}=T_3+Y\) 约定下给出 \((\operatorname{Tr}Y^2,\operatorname{Tr}T_3^2,\operatorname{Tr}(T_c^a)^2)=(10/3,2,2)\)。第 4 款因此给出 \(g_3^2=g_2^2=\tfrac53g_Y^2\) 和 \(\sin^2\theta_W(\mu_{\rm arc})=3/8\)。耦合的共同大小取决于 \(\kappa_{\rm arc}\)，将 \(\mu_{\rm arc}\) 换算为物理能标还需要匹配。四扇区笔记的交汇、各表示的三个正手征零模、十三项夸克味和半径极小值分别使用给定的场表与顶初值选择、荷三味丛与重叠核、参考标定的 Yukawa 系数，以及给定反射势和径向系数。[参考编号、反射势及规范交点](https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-reflected-shared-radius.md) · [十九站与边输运](https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-arc-relative-determinant.py) · [夸克味读法及证书](https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-six-edge-algebraic-quark-observables.md)

记 \(b\) 为共同背景，\(W(b)\) 为给定的无费米源权重，保留其绝对归一。允许任意有限背景截取，或逐个固定 \(b\) 后再求和。把给定的协变二次形记为 \(\bar\psi_0D(b)\psi_0\)。对比较复形各顶点上的同一 Weyl 变量取两个有限时间槽 \(0,1\)，以单位时间链配对，第二槽取零对角块。时间槽是同一 Weyl 表示的两个时刻。这是本构造选择的时间边界规则。两个模型在 \(\Phi_{\rm Higgs\text{-}Zitter}\) 中都采用下式，在同一个空间顶点的槽 \(0\) 加接触项，十九站壳继续作为共同的内部数据。令 \(t=c_6\) 为以共同普朗克单位书写的格点系数，对应连续记号 \(c_6/M_P^2\)。
\[
S_t(b)=\bar\psi_0D(b)\psi_0+\bar\psi_0\psi_1+\bar\psi_1\psi_0+
 t(O_0+O_0^\dagger),\qquad
O=\epsilon_{abc}\epsilon_{ij}\epsilon_{kl}\epsilon_{\alpha\beta}\epsilon_{\gamma\delta}
Q^{ai\alpha}Q^{bj\beta}Q^{ck\gamma}L^{l\delta}.
\]
取 \(\epsilon_{123}=\epsilon_{01}=1\)。\(Q,L\) 为同一代的左手双重态，颜色指标为 \(a,b,c\)，弱指标为 \(i,j,k,l\)，二分量旋量指标为 \(\alpha,\beta,\gamma,\delta\)。颜色和弱行列式张量、旋量交错张量及 \(3(1/6)-1/2=0\) 保证局部规范与旋量单态。算符的 \(B,L\) 都为 \(1\)，其共轭为 \(-1\)。例如 \(Q^{1,0,0}Q^{2,1,1}Q^{3,0,0}L^{1,1}\) 在所写顺序的系数恰为 \(4\)。

## 逐款核对

1. **水平输运。** 沿用原 \(U_\ell=\exp(i\epsilon_\ell\mathcal A_\ell)\)、乘积群上的保块表示、闭路乘积及曲率。接触项在单站收缩到规范单态，规范场谱仍只有原乘积群的场。单位时间链可取时间规范，边界费米源随同一链平行输运。
2. **垂直折叠。** 沿用同站的 \(D_{\rm int}(\Phi_H)\)、其 \(90^\circ\) 折叠及与 \(U_\ell\) 的协变换位子。新增项的二次费米导数在零费米背景为零，因此二次形 \(D(b)\) 与指定的重叠核、投影及 Yukawa 矩阵读法相同。
3. **胞间相位。** 两个完成式均使用原 \(N\ge5\) 复形、\(\nu_0=c/\ell_P\)、\(N_h\)、\(\delta_h\) 及系数 \(1/(8\pi)\)。接触项进入已有的胞内物质相位，与规范相位和原雷吉角亏同处一个指数。有限费米和采用 Berezin 积分，下面直接核对其归一，包括绝对无源因子。
4. **迹刚度。** 保留同一账本、生成元、\(\mu_{\rm arc}\) 和 \(\kappa_{\rm arc}\)。接触项没有裸规范二次项，其逐背景无源积分也恒定，所以规范背景的有效二次导数相同。对纯规范 \((X,Y)\) 媒介和电弱瞬子本身的选择规则，沿用书稿给出的范围。第 3 问明确将独立的六维接触系数留作开放量。[书稿的选择规则和原始四问](https://github.com/the-omega-institute/trureturing-books/blob/544460107002790d42b65a2ec64fbfea8485be33/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)

## 精确相等与可区分的响应

在 \(e^{iS_t}\) 中，槽 \(1\) 的每个 \(\psi_1\) 只能由 \(\bar\psi_0\psi_1\) 饱和，每个 \(\bar\psi_1\) 只能由 \(\bar\psi_1\psi_0\) 饱和。这些因子已用尽所有槽 \(0\) 变量。\(\bar\psi_0D(b)\psi_0\)、\(O_0\) 和 \(O_0^\dagger\) 的任何正次项都消失。取共同积分符号，使时间配对的顶次数系数积分为 \(1\)。对任何 \(b\)，两个 \(t\) 的无费米源积分恰为 \(1\)。乘回 \(W(b)\)，全部背景标量插入、背景源导数及由绝对权重定义的能量在两份作用中相等。原壳的谱、相位及味读数作为共同背景和指定算子的函数也逐项相等，无需把其中任何数值重新标定。

插入槽 \(1\) 的共轭四场时，对应的四个 \(\bar\psi_1\psi_0\) 因子被替换，留下四个 \(\psi_0\) 空位。恰好匹配的 \(itO_0\) 单项补足空位。二次形与 \(O_0^\dagger\) 仍被已饱和的 \(\bar\psi_0\) 消去。四个缺失配对因子贡献 \(i^{-4}=1\)，将四个共轭场与四个未共轭场交错的符号为 \((-1)^6=1\)。选上述四个分量得到 \(4it\)。以 \(O_1^\dagger\) 作规范单态插入则得到 \(it\sum_I|a_I|^2=288it\)，其中 \(a_I\) 为 \(O\) 的有序单项系数。该比值逐背景成立，所以在无源总权重非零时，归一化后的有限背景求和也保持这个区别。

在 **replay** 目录运行下式。程序用整数展开十六生成元外代数，逐项计算两种二次形下的配分和分量关联，并从完整颜色、弱和旋量收缩复算单态系数。程序也核对壳站数、边数和 Weyl 迹。

~~~sh
python3 -B ch39-af-gut-finite-qqql.py
~~~

此有限见证判定第 3 问中的 \(c_6=0\) 不能从固定的主联络及这些标量读数唯一推出。两槽边界规则是共同假设，所得四费米响应的物理适用范围限于该有限完成式。将它匹配到质子寿命还需有动力学根据的时序及连续统匹配。四问同时闭合仍需给出统一微观规则，从中推出阈值和希格斯标定、物理三代的手征调节、完整味与重子选择律，以及带绝对归一的自旋 \(2\) 连续统。新微观规则可以限制这里使用的时间边界或直接固定接触系数。

此前的单点替身模型用带荷插入区分了相同中性配分的两种相位分布。本构造直接使用单代 Weyl 账本中的规范单态 \(QQQL\)，逐背景给出无源权重的恒等式。[相位平均的有限替身模型](https://github.com/the-omega-institute/trureturing-experiments/blob/5ec1dbd710c728876622b3d078545ae82cc3cbe4/experiments/ch39-omega-research/replay/ch39-proton-averaged-spurion.md)
