# 半周规范交点的共同汤川谱形：一圈轻标准模型跑动仍不足以匹配 1 TeV 数据

在相邻步对 Serre 族的半周交点 \(d=1/2\)、\(\mu_*=6.6994323374\ldots\times10^{14}\,\mathrm{GeV}\)，源实味结构要求树级正则归一的上、下型及带电轻子矩阵具有共同的归一奇异值谱。取公开的全部九个 1 TeV Yukawa 边际区间，允许任意 CKM 及其随尺度变化，在仅含轻 SM Yukawa 顶角的一圈矩阵方程中，**到交点仍有**

\[
 \frac{y_\mu/y_\tau}{y_c/y_t}>15.9632.
\]

此排除对于仅通过一圈规范耦合进入汤川方程的任意正费米子谱阈值成立。证明使用由输入和规范阻尼推出的比较界，包含全部九味。若把跑动结果在高能端匹配到三支等形的几何矩阵，则轻子与上型的中间/最大比须有相对对数改变量绝对值大于 \(2.77029\)。这是一项指定有效理论的书面证明及精确有理数/Arb 证书。实际重模味匹配仍为开放问题。

## 1. 输入、场表及量词

半周构造取原固定 \(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)、共同自旋 \(0011\)、秩二稳定味丛、整数超荷为三的味单态局域 Higgs、味恒等正则动能和各部门与代无关的系数。在所有符合源构造的光滑半周交点，三支树级矩阵可写成 \(g_u A,g_d\bar A,g_e\bar A\)，因此三个非零矩阵的升序奇异值除以各自最大值后完全相等。本次继续采用源中心输入的固定交点能标。扩大低能规范输入至边际盒是对跑动的额外包围。 [半周实味结构 §§1–3](https://github.com/the-omega-institute/trureturing-experiments/blob/16ba64f514b945411830883fe8f578297e041243/experiments/ch39-omega-research/replay/ch39-half-turn-gauge-crossing-real-flavor-yukawas.md) · [固定能标交点 §4](ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md#4-固定差钟的消元符号与交点)

取 \(\mu_0=1\,\mathrm{TeV}\)，\(\ell=\log(\mu/\mu_0)\)，\(g_1=\sqrt{5/3}\,g_Y\)。Antusch、Hinze、Saad 的 arXiv:2510.01312v2 表 2 给出的 \(\overline{\rm MS}\) 九个 Yukawa 耦合边际区间如下，端点为十进有理数。用独立闭矩形覆盖整个边际盒。

| 味 | 下端 | 上端 |
|---|---:|---:|
| \(u\) | 0.00000601 | 0.00000629 |
| \(c\) | 0.00306 | 0.00316 |
| \(t\) | 0.8573 | 0.8659 |
| \(d\) | 0.0000133 | 0.0000137 |
| \(s\) | 0.000265 | 0.000271 |
| \(b\) | 0.01392 | 0.01410 |
| \(e\) | 0.0000028221 | 0.0000028233 |
| \(\mu\) | 0.00059452 | 0.00059478 |
| \(\tau\) | 0.010099 | 0.010103 |

规范输入用中心 \((0.467453,0.63811,1.0583)\) 及半宽 \((0.000027,0.00003,0.0030)\)。各部门的三个奇异值皆严格正，且低能排序严格。允许任意初始 CKM 酉矩阵。 [原表 2](https://arxiv.org/html/2510.01312v2#Sx1.T2) · [中心输入](ch39-light-yukawa-magnetic-targets.md#输入与适用范围) · [半宽](ch39-published-gauge-inputs.py)

轻场为三代标准模型费米子、一个 SM Higgs 双重态和规范场，忽略中微子汤川顶角。用三代正则归一的矩阵 \(Y_f\)，记 \(H_f=Y_fY_f^\dagger\)。夸克左端在共同 \(Q\) 味空间中。所检验的一圈方程为

\[
\begin{aligned}
16\pi^2 Y_u'&=\left[\tfrac32(H_u-H_d)+(T-G_u)I\right]Y_u,\\
16\pi^2 Y_d'&=\left[\tfrac32(H_d-H_u)+(T-G_d)I\right]Y_d,\\
16\pi^2 Y_e'&=\left[\tfrac32 H_e+(T-G_e)I\right]Y_e,\\
T&=3\operatorname{tr}H_u+3\operatorname{tr}H_d+\operatorname{tr}H_e,\\
G_u&=\tfrac{17}{20}g_1^2+\tfrac94g_2^2+8g_3^2,\quad
G_d=\tfrac14 g_1^2+\tfrac94g_2^2+8g_3^2,\quad
G_e=\tfrac94g_1^2+\tfrac94g_2^2 .
\end{aligned}
\]

撇表示 \(\ell\) 导数。第三代无混合时，方程严格退化为源秩五证书的一圈 \(t,b,\tau\) 方程。本次保留完整三部门的迹与味交叉矩阵。新费米子阈值只通过规范 \(g_i(\ell)\) 修改各部门的标量阻尼 \(G_f\)，不引入额外的 Yukawa 顶角、非正则动能或有限味匹配。 [秩五证书的截断方程及出处](ch39-rank-five-top-yukawa-threshold-obstruction.md#截断方程与两个投影) · [九味流的交叉期望包围](ch39-light-yukawa-magnetic-targets.md#流差与闭窗证书) · [Buttazzo 等，JHEP 12 (2013) 089，附录 B.4](https://doi.org/10.1007/JHEP12(2013)089) · [Luo 与 Xiao，Phys. Rev. Lett. 90 (2003) 011601](https://doi.org/10.1103/PhysRevLett.90.011601)

## 2. 任意混合与过谱交叉的对数比不等式

记各部门按升序排列的奇异值平方为 \(x_{f,k}=y_{f,k}^2\)。名字 \(c,t,\mu,\tau,b\) 在整个跑动中表示对应的有序中间或最大奇异值。写 \(Y'=D Y/(16\pi^2)\)，则 \(H'=(DH+HD)/(16\pi^2)\)，其中 \(D\) 为厄米。对简单本征值 \(x_k\) 及归一化本征向量 \(v_k\)，

\[
 (\log y_k)'=\frac{\langle v_k,Dv_k\rangle}{16\pi^2}.
\]

在重复本征值处，导数由压缩到简并本征空间的 \(H'\) 给出，可取将该压缩对角化的正交本征向量。局部绝对连续的有序本征值由厄米矩阵的 Weyl 扰动界得到，因此上述公式几乎处处成立，包含过谱交叉的积分。正初值在系数局部可积且有限的存在区间内保持正值，这是矩阵左乘线性演化的可逆基本解所保证的。第 3 节将给出整个能段的上界及延拓。

令 \(D_j=\langle v_{u,j},H_d v_{u,j}\rangle\)，\(j=c,t\)。因为 \(H_d\succeq0\)，每个期望落于 \([x_d,x_b]\)，无论 CKM 如何变化。定义 \(r_u=y_c/y_t,\ r_e=y_\mu/y_\tau,\ R=r_e/r_u\)，则

\[
 \frac{d\log R}{d\ell}=\frac{3}{32\pi^2}
 \left[(x_t-x_c)-(x_\tau-x_\mu)+D_c-D_t\right]
 \ge-\frac{3}{32\pi^2}(x_\tau+x_b).
\]

上型谱差 \(x_t-x_c\) 非负，且 \(D_c-D_t\ge-(x_b-x_d)\)。所有与代无关的乘法项在每个部门的内部对数比中精确消去。这条不等式也适用于另有任意代普适标量乘法项的连续跑动，积分界中的实际 \(x_\tau,x_b\) 须取该跑动的值。

初值的精确下界为

\[
 R_0\ge R_{\min}:=\frac{0.00059452\,0.8573}{0.010103\,0.00316}
 >15.9647,\qquad \log R_{\min}>2.7703825 .
\]

固定中心规范输入的交点以源投影公式复算。记 \(A_i^0=4\pi/g_i(0)^2\)、\(D_{ij}^0=A_i^0-A_j^0\)、\(b=(41/10,-19/6,-7)\)、\(b_{ij}=b_i-b_j\)，则

\[
 W_*=-\frac{2\pi}{268/15}
 (b_{23}D_{12}^0-b_{12}D_{23}^0),\qquad
 \ell_*=\frac{2\pi D_{23}^0-(4/3)W_*}{b_{23}} .
\]

Arb 得 \(27.23045<\ell_*<27.23046\)，\(\mu_*\in(669943233730000,669943233750000)\,\mathrm{GeV}\)。若在高能端连续达到共同形状，必有 \(R(\ell_*)=1\)，从而

\[
 \int_0^{\ell_*}(y_\tau^2+y_b^2)\,d\ell
 \ge\frac{32\pi^2}{3}\log R_0
 \ge\frac{32\pi^2}{3}\log R_{\min}>291.65.
\]

以固定能段长度平均，右端要求 \(y_\tau^2+y_b^2\) 的平均值大于 \(10.71\)。

## 3. 正费米子谱与一圈规范阻尼比较

源半周模型的五荷 Dirac 塔分两组，正系数（允许零分量）为

\[
 B_o=(8/15,8/3,4/3),\qquad B_e=(32/15,0,4/3).
\]

各正质量层的尖阈值曝光量是 \((\ell-\log(m/\mu_0))_+-(-\log(m/\mu_0))_+\)，在 \(\ell\ge0\) 时非负。源有限固有时曝光量是

\[
 W_s(\ell)=\tfrac12\int_{a_0e^{-2\ell}}^{a_0} e^{-\tau s}\,\frac{d\tau}{\tau},
 \qquad a_0=(M_{\rm KK}/\mu_0)^2.
\]

对 \(s\ge0\) 同样非负且凸，因为 \(W_s'=\exp(-a_0 e^{-2\ell}s)\) 为非减函数。谱权之和继承非负性与凸性。每支 \(A_i(\ell)=4\pi/g_i(\ell)^2\) 在这些处方下由线性轻场基线减去非负的正系数曝光量，故

\[
 0<A_i(\ell)\le A_i^0-\frac{b_i^{\rm SM}}{2\pi}\ell,\qquad
 g_i(\ell)^2\ge
 \left(\frac1{g_i(0)^2}-\frac{b_i^{\rm SM}}{8\pi^2}\ell\right)^{-1}.
\]

这里要求实际规范流在所取区间正且有限。源中心输入下起点与根处公共逆耦合 \((38,39)\) 皆正。由于减去凸曝光量后 \(A_i\) 凹，根前整段至少为两端线性插值，因而正性已得到保证。对于其他任意非负屏蔽阈值，只要流在所讨论区间正且有限，同一比较成立。比较与重谱质量、重数及其相关性无关。 [源曝光量、场表和公共耦合正性 §§3–5](ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md)

低能规范边际盒下端记 \(g_i^-\)。对于 \(0\le\ell\le L\)，取已知单调方向的分量下界

\[
 \underline q_1=(g_1^-)^2,\quad
 \underline q_i(L)=
 \left((g_i^-)^{-2}-b_i^{\rm SM}L/(8\pi^2)\right)^{-1},
 \quad i=2,3.
\]

此处使用较小的三个起点同时比较，轻场基线在 \(0\le\ell\le28\) 的完整规范输入盒内保持正。用第 1 节中的正系数逐项取下界，证书得

\[
\begin{array}{ll}
0\le\ell\le10: &G_u>5.45,\\
0\le\ell\le28: &G_u>3.17,\quad G_d>3.04,\quad G_e>1.12.
\end{array}
\]

因此未知的额外规范屏蔽只会增强本证书使用的下界，且允许三支规范的阈值分别不同。数值界针对一圈规范流或满足同样正性和分量支配的既定规范路径。

## 4. 从九味初值推出全程比较界

先给出一个共享的试验区域并以首达边界论证封闭它。记各味低能上端为 \(U_j\)，令

\[
 x_t\le3/4,\quad y_j\le2U_j\quad(j\ne t),\qquad
 T_{\rm light}=3\sum_{j=u,c,d,s,b}(2U_j)^2+
                   \sum_{j=e,\mu,\tau}(2U_j)^2<0.003.
\]

最后一项是确切有理数 \(72903218498172289/25000000000000000000\)。区域内 \(T\le3x_t+T_{\rm light}\)。对于每个有序夸克奇异值，另一个部门的交叉期望为非负，且在单个奇异值的增长方程中带负号。对轻子没有中微子交叉项。因而在区域中对于全部八种轻味

\[
 16\pi^2(\log y_j)'\le3x_t+T_{\rm light}+\tfrac32(2U_j)^2
 <2.255 .
\]

在最大能段长 28 的积分后，\(\exp(28\cdot 2.255/(16\pi^2))<2\)，所以没有任何轻味能首先达到 \(2U_j\)。

前十个对数单位内，\(x_t(0)<3/4\) 且

\[
 8\pi^2(\log x_t)'\le
 \tfrac92x_t+T_{\rm light}-G_u
 \le \tfrac92\cdot\tfrac34+T_{\rm light}-5.45<0.
\]

顶平方也不能首先达到边界，于是整个区域在这段封闭。由积分得

\[
 x_t(10)\le\tfrac34
  \exp\!\left(\frac{10[(9/2)(3/4)+T_{\rm light}-5.45]}{8\pi^2}\right)
 <0.5770<0.58 .
\]

接着令顶平方上界改为 \(3/5\)。在 \(10\le\ell\le28\) 有

\[
 8\pi^2(\log x_t)'\le
 \tfrac92\cdot\tfrac35+T_{\rm light}-3.17<0 .
\]

八个轻味继续采用前述积分界，其起点仍取 \(\ell=0\)，故首次达到任何边界亦矛盾。由此得到整个能段（若规范流只定义至较早的终止时刻，则取其与能段的交集）的 \(x_t<0.75\) 及 \(y_j<2U_j\)，且第十个对数单位后 \(x_t<0.60\)。矩阵范数有界，规范流在实际区间正且有限，矩阵方程的局部存在性及续延定理给出整段解。分段尖阈值可用绝对连续解连接。初始满秩在有限区间保持满秩，故第 2 节的对数比积分合法。

在已封闭区域进一步考虑底和 \(\tau\)。由全程阻尼分别得到

\[
\begin{aligned}
16\pi^2(\log y_b)'&
 \le 3\cdot\tfrac34+T_{\rm light}+\tfrac32(2U_b)^2-3.04<0,\\
16\pi^2(\log y_\tau)'&
 \le 3\cdot\tfrac34+T_{\rm light}+\tfrac32(2U_\tau)^2-1.12=:C_\tau.
\end{aligned}
\]

证书直接包围 \(U_\tau\exp(28C_\tau/(16\pi^2))\in(0.01235,0.01236)\)。故在全部实际能段

\[
 y_b\le0.01410,\qquad y_\tau<0.0125.
\]

这些不等式是由全部九味输入、正屏蔽及标准模型矩阵方程推出的比较结论。所用试验边界无需先假设耦合小于任意给定的微扰阈。

## 5. 排除、任意 CKM 与阈值的必要改变量

取 \(\ell_*<27.231\) 得

\[
 I:=\int_0^{\ell_*}(y_b^2+y_\tau^2)\,d\ell
 <27.231(0.01410^2+0.0125^2)
 =\frac{483431943}{50000000000}<0.009669.
\]

这比等形必要积分下界 \(291.65\) 小逾三万倍。把该有理上界代入第 2 节不等式得

\[
 \log R(\ell_*)>\log R_{\min}
      -\frac{3}{32\pi^2}\frac{483431943}{50000000000}
 >2.77029,\qquad R(\ell_*)>15.9632 .
\]

上、下、轻子三部门等形要求至少满足 \(R=1\)，故在所述一圈轻场模型中排除整个输入盒。

混合的直接贡献是 \(k\int(D_c-D_t)d\ell\)，其中 \(k=3/(32\pi^2)\)。在任一实际 CKM 轨道上，其绝对值小于 \(k\cdot27.231(0.01410)^2<0.000052\)。任意两条允许轨道的这项直接贡献之差小于 \(0.000104\)。混合也会间接影响 \(x_t,x_c,x_b,x_\tau\)，第 4 节的统一比较已经覆盖这些变化。无需保持 CKM 固定，亦无需把经验混合角作为输入。

若在高端另加有限味匹配，记在跑动的 \(r_f\) 上乘 \(e^{\delta_f}\)，则匹配到几何共同形状必须有

\[
 \delta_e-\delta_u=-\log R(\ell_*),\qquad
 |\delta_e-\delta_u|>2.77029,\qquad
 \max(|\delta_e|,|\delta_u|)>1.385145 .
\]

即至少有一部门的中间/最大比需乘以大于 \(3.995\) 的因子或除以大于这一数值的因子。若匹配方向从几何向低能跑动边界，符号相反，绝对值下界相同。对插入于任意能标的额外有限味匹配，一般积分恒等式为 \(\log R_{\rm final}=\log R_0+\int(\log R)'d\ell+\sum_j(\delta_{e,j}-\delta_{u,j})\)。若仍能将实际轨道的 \(I\) 包在上述上界内，则所有相对对数改变量之和满足同样的绝对值下界。若新增机制放大实际耦合，必须重做其幅值比较。特别地，第 2 节的积分必要条件对任意连续代普适标量乘法项仍成立，数值 \(I<0.009669\) 则使用了第 1 节的确切轻场方程。

## 6. 复算与原四问

在 replay 目录执行

~~~sh
python3 -B ch39-half-turn-flavor-shape-obstruction-after-yukawa-running.py
~~~

程序固定八份输入的 SHA-256，调用源半周证书的边际谱形检查，读取秩五证书的规范阻尼系数与第三代区间。全部十进制输入和试验边界用精确有理数，圆周率、对数、倒数和指数用单线程 192 位 Arb 球算术。证明中的首达边界及逐项谱不等式负责连续区间的认证，程序检查其全部数值前提，无需采样未知 CKM 或谱阈值。 [复算程序](ch39-half-turn-flavor-shape-obstruction-after-yukawa-running.py)

本次本地复算使用 Python 3.12.13、python-flint 0.9.0，退出码 0，stderr 为 0 字节，耗时约 0.073 秒。脚本 SHA-256 为 02b2877f69a5e7e573253f2424e618275e836eb18ef5875aeba965757126d473，含末行换行的 stdout 共 1308 字节，SHA-256 为 38eb1c3550a0ef0286d9fd67823556c633e4e51cad77c55bdb5e5bd5d1eb73c1。末段实际输出为

~~~text
Integral upper bound = 483431943/50000000000; < .009669.
Direct cross-sector CKM log contribution absolute value < .000052; range width < .000104.
At the root: log R > 2.77029, R > 15.9632.
An endpoint matching into equal shapes requires |delta_e-delta_u| > 2.77029.
At least one of |delta_e|,|delta_u| > 1.385145 (factor > 3.995).
Half-turn light-SM Yukawa-running shape obstruction certified.
~~~

该结论揭示几何共同谱形与轻 SM 跑动之间的冲突。实际高尺度理论的重态混合、味依赖重整化匹配、额外 Yukawa 顶角、有效 Higgs 的物理极点与电弱真空、以及超出所取圈级的运行均待独立求解。没有从规范交点或几何标量质量推出物理极点匹配。原四问要求从同一主联络无事后拟合地同时推出规范与电弱尺度、格点三代手征、味谱与重子选择定则、洛伦兹引力与绝对尺度，仍为 0/4。 [《量子计算的几何直觉》§33.9](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [《Omega 统一》第十五章](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md)
