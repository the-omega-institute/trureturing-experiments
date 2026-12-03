# 从自指角到可逐帧核对的 64 门地址

在 §30.10 的对称经线上作一个具体的观察定义：将从正极量起的余纬（弧度数）与单位方向的轴向分量相等。对于 $[1:1:t]$，两者分别是 $\phi=\arctan(\sqrt2/t)$ 和 $\cos\phi=t/\sqrt{t^2+2}$。方程 $\phi=\cos\phi$ 在 $(0,\pi/2)$ 的唯一根是 Dottie 数 $\theta_*$，所选斜率为 $t_*=\sqrt2\theta_*/\sqrt{1-\theta_*^2}$。这个角度—轴向读数的配对是本构造的输入。[§30.10 的自指角和物理模型](https://github.com/the-omega-institute/trureturing-books/blob/9b550f0da68fe89fb7ab467451dfb9ffab09ea6f/books/quantum-geometry/en/ch30-s10-octant-berry-path-integral-and-attention-theta-gravity.md)

**对称经线的一步就能决定下一胞。** 正向代表元取 $(1,1,t)$。在交互卡的顶点顺序下，当 $t>2$ 时它在极点角胞（数字 2）内，局部斜率变为 $t-2$；当 $0<t<2$ 时它在中心胞（数字 3）内，局部斜率变为 $2/t-1$。后者直接来自 $(J-I)^{-1}=J/2-I$。逆分支分别为 $T(s)=s+2$ 和 $H(s)=2/(1+s)$。这些有理 Möbius 变换可按 §30.7 的四进制数字逐个作用，三步合成一个 64 门地址。[交互卡的真实顶点顺序](https://github.com/the-omega-institute/trureturing-books/blob/9b550f0da68fe89fb7ab467451dfb9ffab09ea6f/books/quantum-geometry/viz/octant-taiji-sphere-nesting-sandbox/main.js#L549-L565)

**这条地址有无限多个确定的有限前缀，并且不最终周期。** 若 $\theta_*$ 是非零代数数，Hermite–Lindemann 定理给出 $e^{i\theta_*}$ 超越；但它又满足 $z^2-2\theta_*z+1=0$，矛盾。因此 $\theta_*$ 超越，$t_*$ 也超越（若 $t_*$ 代数，归一轴向分量即代数）。可逆有理分式线性变换保持超越性，每步都避开有理边界 $0,2$。

地址能辨别起点还需要一个收缩论证。有限正斜率不能从某步起总作减二，故中心数字出现无穷次。任两次相继的中心选择之间若有 $k$ 个极点选择，逆向复合 $HT^kH$ 的矩阵为
$$
\begin{pmatrix}2&2\\2k+1&2k+3\end{pmatrix}.
$$
它在 $(0,\infty)$ 上的导数至多 $4/9$，像区间直径至多 $4/3$。把中央数字从前往后两两成组，组间的平移保持长度，因此在第 $2h$ 个中心选择处截断（$h\ge1$）的地址区间直径至多 $(4/3)(4/9)^{h-1}$。同一无限地址至多对应一个起点。若从某帧开始周期，则某个非空逆分支词应固定超越斜率。该词把正半轴映入第一个数字的真子区间，不是恒等分式线性变换；其不动点满足一次或二次有理方程，矛盾。逐三位分组后仍非最终周期。这个结论针对同一射线在各局部图中的几何地址；Spectre 的装饰拼法另需保留二维接触关系。

用 320 位及 512 位 Arb 区间分别二分自指根，经过 192 次有严格余量的分支比较，并用整数逆分支矩阵在每一步回接原始斜率。得到 $t_*=1.55167095280140364030\ldots$，前 16 帧标签为 62、47、42、42、42、42、42、42、42、42、58、62、42、42、47、63。前 64 帧中有 67 个中心数字和 125 个极点数字。周期排除来自上述无界证明，有限地址读数用于复算。此处给出自指角在已选几何观察下的可验证后果；引力读数还需独立的动力学或测量对应。


[整数四元数上的严格 OmegaMath 声明](OmegaMeridianAddress.lean) 证明任意有限角胞、中心胞词在等经线输入上的三坐标复合，与两项整数斜率的投影复合相同。在 trureturing 提交 3c2b40898227cb21e1bb59aaa3060dec83c488d8，以严格库编译此模块，使用官方后端的审计器启动[独立空核重放](ReplayMeridianAddress.lean)，只传本模块输出目录和严格库目录组成的搜索路径。一个定理根的传递闭包有 51 项，公理数为零。收缩、超越性及非周期性的论证见上述正文。[区间复算](itinerary.py) 另用三个全局坐标对每个实际子胞作克拉默符号测试，核对全部 192 个数字。这段地址的格指标是 2 的 67 次幂。[对应的有限帧 FRACTRAN 程序](https://github.com/the-omega-institute/trureturing-experiments/blob/a74a19f83fc5fb3fb46b6c730d0c0a2efaf27f3c/experiments/ch39-omega-research/replay/native-axis-order/fractran-frame.py)
