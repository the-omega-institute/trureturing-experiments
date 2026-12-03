# 十九点球壳的四跳投影算符与素数频率障碍

## 精确球壳矩阵

在非负整数格中取平方半径 \(R=867\) 的 19 个站点，保留 \(0<d=\lVert x-y\rVert^2\le804\) 的 135 条无向边。定义 \(W\) 为原零能行列式矩阵非对角部分的负值，沿用原站点编号。从 \(y\) 向 \(x\) 传播的矩阵元素是 \(W_{xy}\)。令 \(p=(17,17,17)\)、\(w=i\sqrt3\)。在 \(x\) 的编号小于 \(y\) 时，\(W_{xy}\) 取下式的单位归一并乘标记钟，反向条目取共轭。
\[
  (-1)^{[d=200]}\left[51(R+p\cdot x+x\cdot y+y\cdot p)-\det(p,x,y)w\right].
\]
两个标记分别是 \(U=e^{i\gamma(\theta_{724}-\theta_{244})}\) 和 \(V=e^{i\gamma(\theta_{804}-\theta_{244})}\)，其中 \(\theta_d=\arccos(1-d/1734)\)。记 \(s=U/V\)。以下矩阵恒等式在任意独立单位模 \(U,V\) 下成立。[原十九站跃迁](https://github.com/the-omega-institute/trureturing-experiments/blob/7ae6603ce787cdae5de1ce94f308bb7e39c05231/experiments/ch39-omega-research/replay/ch39-arc-relative-determinant.py)

以坐标循环 \(c(x,y,z)=(y,z,x)\) 排列三个内站 \(I\) 和两条外轨 \(O_+,O_-\)。首站依次取 \((13,13,23),(1,5,29),(1,29,5)\)。\(I\) 由标记边度数为四唯一识别。

| 外轨首站 | 内站 \(i_0\) 的 \(d\) 与本原分子 | 内站 \(i_1\) | 内站 \(i_2\) |
| --- | --- | --- | --- |
| \(O_+\) | \(244,\ 228-w\) | \(724,\ 30+w\) | \(804,\ 69-2w\) |
| \(O_-\) | \(724,\ 30-w\) | \(244,\ 228+w\) | \(804,\ 69+2w\) |

在内站空间令 \(C e_k=e_{k+1\bmod3}\)，记 \(W_d\) 为仅保留第 \(d\) 类边的 \(W\)，\(L_\pm=P_I W_{804}P_{O_\pm} W_{724}P_I|_I\)。计算 \(W_{804}\) 的内站行、外站列时取共轭。两项本原分子的乘积为 \(129(16\pm w)\)。因此
\[
 C=\begin{pmatrix}0&0&1\\1&0&0\\0&1&0\end{pmatrix},\qquad
 \zeta=\frac{16+w}{\sqrt{259}},\qquad
 L_+=s\zeta C,\quad L_-=s\bar\zeta C^{-1}.
\]
将算符按从右到左的次序作用在列向量上，四跳字在全壳上是
\[
 B=P_I W_{804}P_{O_-} W_{724}P_I W_{724}P_{O_+}W_{804}P_I .
\]
三个非零传播路径按零基站点编号依次为 \(6\to3\to8\to2\to7\)、\(7\to4\to6\to1\to8\) 和 \(8\to0\to7\to5\to6\)。每条路径依次乘 \(V,U^{-1},U,V^{-1}\)，总钟地址为 \((0,0)\)。固定几何相位为 \((253-32w)/259=\bar\zeta^2\)。所以 \(B|_I=L_-L_+^\dagger=\bar\zeta^2 C\)，在 \(I^\perp\) 上为零，作为十九维算符的秩正好为三。乘 \(\zeta^2\) 后，得到 \(I\) 上的 \(C\)，满足 \(C^3=I_3\)、\(\operatorname{tr}C=\operatorname{tr}C^2=0\)、\(\det C=1\)。

同一内站的 \(d=200\) 直接跃迁给出 \(b C+\bar b C^{-1}\)，其中 \(b=(-99+w)/\sqrt{9804}\)。它在 \(C\) 的三个字符 \(1,\omega,\omega^2\) 上的本征值为 \((-198,96,102)/\sqrt{9804}\)，\(\omega=(-1+w)/2\)。给这三个互异本征值分别插值为 \(1,\omega,\omega^2\) 的唯一至多二次多项式也提取出 \(C\)，其输入仍是内站投影矩阵。

保留两个镜像臂时，\(A=L_++L_-=s(\zeta C+\bar\zeta C^{-1})\)。此时
\[
 \frac{\operatorname{tr}A^2}{3}=2s^2,\qquad
 \frac{\operatorname{tr}A^3}{3}
  =\frac{7904}{259\sqrt{259}}s^3,\qquad
 \chi_A(t)=t^3-3s^2t-\frac{7904}{259\sqrt{259}}s^3.
\]
磁钟二次迹为零，乘任意非零标量后仍为零，故 \(A\) 无相似变换可化为磁钟。完整十九站上的坐标循环有特征重数 \((7,6,6)\) 和两项非平凡归一迹 \(1/19\)。若完整十九维空间承载中心交换子为 \(\omega I_{19}\) 的可逆 Weyl 对，取行列式会要求 \(1=\omega^{19}\)。在原十九站总跃迁中，极点以非零幅度连接其余各站，对任意 \(U,V\) 均如此。每个非空真站点子集都有一条极点边穿过边界，故其坐标张成空间均不被 \(W\) 保持。加入对角项也不能消去这些跨界矩阵元素。\(P_I\) 是本构造指定的坐标投影，图的连通性仍允许另行寻找非坐标谱子空间。

固定来源的 80 步极点闭路按原代码顺序取 \(W_{x_j x_{j+1}}\)，本原积为 \(-1+w\)，钟地址为 \((0,0)\)，对应 \(\omega P_p\)。若将同一站点列表读作列向量的传播顺序，逐边取 \(W_{x_{j+1}x_j}\)，则返回 \(\bar\omega P_p\)。两种方向的单路径算符都只支撑在极点，秩均为一。复算以整数核对见证的长度、边、地址和两个方向的相位。[原闭路和最短性证书](https://github.com/the-omega-institute/trureturing-experiments/blob/7ae6603ce787cdae5de1ce94f308bb7e39c05231/experiments/ch39-omega-research/replay/ch39-shell-shortest-flux.py)

## 磁钟和实际黎曼零点

固定通量 \(N=3\)，磁钟是
\[
 D_3(\theta)=e^{-\pi/6}e^{-i\theta/3}
                \operatorname{diag}(1,\omega,\omega^2),\qquad
 D_3^3=e^{-\pi/2} e^{-i\theta} I_3 .
\]
傅里叶矩阵 \(F_{kj}=3^{-1/2}\omega^{-kj}\) 满足 \(CF=F\operatorname{diag}(1,\omega,\omega^2)\)。所以乘上外给的 \(e^{-\pi/6}e^{-i\gamma\log19/3}\) 后，所构造的 \(C\) 给出逐输入的显式运动学交织。三次迹在 \(\theta\bmod2\pi\) 上单值，取三次根时可用实数参数 \(\theta\)。完整原壳跃迁对该三维选择、该素数相位及其高斯幅度仍缺动力学推导。[固定通量的磁能带探针](https://github.com/the-omega-institute/trureturing-experiments/blob/7ae6603ce787cdae5de1ce94f308bb7e39c05231/experiments/ch39-omega-research/replay/ch39-prime-cubic-flux-selector.md)

任意有限原壳跃迁字、其迹和与高度 \(\gamma\) 无关的有限线性组合，只含频率 \(\nu=m(\theta_{724}-\theta_{244})+n(\theta_{804}-\theta_{244})\)，其中 \(m,n\in\mathbb Z\)。每个矩阵元素是两个钟及其逆元的 Laurent 多项式，固定标签投影、反向边和固定边幅保留这一性质。因为
\[
 e^{i\theta_d}=1-\frac d{1734}
         +i\sqrt{1-\left(1-\frac d{1734}\right)^2},
\]
每个 \(e^{i\nu}\) 都是代数数。若 \(\nu\ne0\) 且 \(e^{|\nu|}\) 是代数数，Gelfond–Schneider 定理应用于正实底数 \(e^{|\nu|}>1\) 和代数无理指数 \(i\,\mathrm{sgn}(\nu)\)，推出 \(e^{i\nu}\) 超越，矛盾。特别地，\(\pm\log19\) 及其非零整数倍均不在原频率群。有限指数和的不同频率线性独立，故上述原生有限运算无法精确产生磁钟三次迹函数。这个结论也适用于原壳任意有限多个同类代数弧频率。

在所有非平凡零点位于临界线的前提下，对每个这样的非零 \(\nu\) 取 \(x=e^{|\nu|}\)。Landau 固定 \(x>1\) 公式中，超越的 \(x\) 给出 \(\Lambda(x)=0\)，故 \(\sum_{0<\gamma\le T}e^{i\nu\gamma}=O_\nu(\log T)\)，负频率取共轭，零点按重数计。去掉零频率后，每个上述有限壳读数乘 \(2/T\) 的零点累加趋于零。固定标记的磁钟三次迹在同一归一化下趋于 \(-e^{-\pi/2}\log 19/(\pi\sqrt{19})\)。若壳读数保留非零的常数系数，该项按 \(2N(T)/T\sim\log T/\pi\) 增长。故在该临界线前提下，即使只要求在全部实际正零点上逐点相等，也没有这样的有限壳读数。高度依赖系数、一般无限字重求和及显含 \(19^{i\gamma}\) 的耦合超出此论证的范围。[临界线与 Landau 公式的上游版本](https://github.com/the-omega-institute/trureturing-experiments/blob/fdb8a8885802c8bed006956c2852e89b879b04ae/experiments/ch39-omega-research/replay/ch39-vortex-zeta-holonomy.md)

有限窗用 Arb 复算截至 \(T=2048\) 的全体 1,561 枚正零点，另核对截止两侧和计数。在不补素数相位的情况下有下列严格开区间。每个量都乘以 \(2/T\)。

| 三次归一迹的实部和 | 两端点，以 \(10^{-9}\) 为单位 |
| --- | --- |
| 消去固定几何相位的单臂 \(s C\) | \((1398004,1398005)\) |
| 两臂之和 \(A\) | \((2650976,2650977)\) |
| 磁钟 \(N=1\) | \((-210402,-210401)\) |
| 磁钟 \(N=3\) | \((-44603707,-44603706)\) |

## 第 39 章的适用范围

此结果直接涉及第二问。它给出指定投影下的三阶球壳算符及有限字向磁钟转移的频率障碍。还需从同一作用导出不变且有谱隙的三维空间，以及能产生所需素数频率、符号、幅度和规范反作用的项。三个字符和正通量探针的排序尚未给出四维局域手征测度或跨零、负通量的基态比较。固定正通量比较中，上游另有无凝聚支系数门槛 \(\eta>18/(R_1-R_3)\)。本计算不给出第一问的阈值或希格斯标定、第三问的汤川谱及质子算符、第四问的引力标度及暗能量。证据等级为书面代数推导、整数复算、有限 Arb 区间和带已注明前提的极限推论。[原四问](https://github.com/the-omega-institute/trureturing-books/blob/de8d3946cfab91e5d5daf183bd9fee05f9372d5e/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)

## 复算

在解压的复算目录中使用 Python 3.12.13、python-flint 0.9.0、FLINT 3.6.0。脚本在执行同目录的原跃迁定义前核对其 SHA-256，并将 JSON 写至标准输出。结果与 [归档证书](ch39-shell-oriented-word.json) 逐字节一致。

~~~sh
python3 -B ch39-shell-oriented-word.py
~~~
