# 原十九站球壳的最短无掩码差钟迹

在原十九站球壳的 135 条边上，令 \(T_s\) 为仅保留平方弦长 \(s\) 的单位平行运输矩阵，沿反向边取共轭。矩阵对角为零，边权包含原来平方弦长 200 的负号及 724、804 两个钟。对
\[
W=(724,804,296,504,224,296)
\]
有整双钟环面上的恒等式
\[
\frac{1}{6}\operatorname{Tr}(T_{724}T_{804}T_{296}T_{504}T_{224}T_{296})
= Rz/w,\qquad R=\frac{9782883}{\sqrt{97878025768341}}.
\]
这里 \(z,w\) 分别是原 \(724,804\) 钟。令 \(\theta_s=\arccos(1-s/1734)\)，在高度 \(\gamma\) 上取 \(z=e^{i(\theta_{724}-\theta_{244})\gamma}\)、\(w=e^{i(\theta_{804}-\theta_{244})\gamma}\)，则 \(z/w=e^{2\pi i d}\)，其中 \(d=k-(\theta_{804}-\theta_{724})\gamma/(2\pi)\)，\(k\) 是最近整周。各因子在顶点重编号或顶点规范变换下同时共轭，迹因此与顶点标签和规范选择无关。[原球壳与运输][shell] · [双钟约定与有限零点证书][zeros]

在固定图和荷一运输中，遍历所有非空有序弦长词，长度至多六。以 \(1/6\) 乘迹，或除以相应的正闭步数，能取得同一复函数 \(Rz/w\) 的词恰为 \(W\) 的六种循环旋转。因此指定**复振幅和相位**的最小长度为六。只要求相位时，三角词 \((32,724,804)\) 已给 \(Az/w\)，且 \(A^2=221952/222481\)。[原三角振幅][prior] · [精确枚举][replay]

## 六条闭路与旧读数

矩阵乘积的每个对角项按中间站展开，恰好求和该起点上按词行进的有向闭步。逐起点枚举得到六条闭路，正是 \((0,7,2,9,18,13,0)\) 的 \(S_3\) 轨道。每条路两钟的指数都是 \((1,-1)\)。极点运输的几何因子是 \((x+i\sqrt3\,y)/\sqrt{x^2+3y^2}\)，其中三条的互素整数对为 \((9782883,851122)\)，另三条为 \((9782883,-851122)\)。虚部消去，留下上述正实振幅 \(R\)。[精确复算][replay]

旧的指定轨道用词 \(W'=(724,804,296,224,504,296)\)。普通迹在原六条闭路之外还收入六条，新增整数对为 \((12459,\pm374)\)，每种三条，指数仍为 \((1,-1)\)。令 \(R'=12459/\sqrt{155646309}\)。此时固定 \(1/6\) 的迹给 \((R+R')z/w\)，按十二条闭步平均则给 \((R+R')z/(2w)\)。同一批公开的交换标量六阶矩也复算出 \(W,W'\) 的这两组闭步数。该矩将同一多重集的色序求和，闭步平均得到 \((2R+R')\cos(2\pi d)/3\)。[旧的指定轨道][prior] · [交换标量六阶矩][commuting]

单闭路的有限零点研究已对两枚含顶编号分别排除五步以内的简单圈。本页比较原弦长矩阵的完整迹，以同一复振幅的函数恒等为判据，允许重复顶点和回走。[单闭路与有限编号][raw]

也可在首对边上施掩码 \(E\)。在每条闭步 \(v_0,v_1,\ldots,v_m=v_0\) 中，仅保留 \(\{v_0,v_2\}\) 也是原图一条边的项。这个操作等价于将 \(T_{s_1}T_{s_2}\) 与原图的零对角邻接矩阵做逐项积，再乘其余因子取迹。把同一掩码施于所有候选的首对边，两种归一化均恰有五个命中。它们是 \(W'\) 与 \(W\) 按上式写法移位 \(0,1,3,5\) 得到的四个词。旧词 \(W'\) 的前两步在原六条路上的跨弦长为 32，新增六条的跨弦长为 1376，故掩码恰好保留原六条。[精确复算][replay]

## 穷举的覆盖范围与精确比较

1. 若一个词的迹含非零 \(z/w\) 系数，它必有一条指数为 \((1,-1)\) 的闭步。这条闭步至少使用一次正向 724 边。旋转闭步，把其中一次这种边移至第一步，再从全部六条正向 724 边延长至最多六步。以弦长词的字典序最小循环旋转去重，长度 \(1,\ldots,6\) 的候选类数依次为 \(0,0,2,20,247,2933\)。掩码只删除闭步，故同一列表也覆盖掩码候选。
2. 对每个候选重新按其逐项弦长从全部 19 站枚举，积累所有指数的系数。无掩码的迹及闭步数随旋转不变。掩码在每个可能的起始位置重新判定。
3. 运输乘法在 \(\mathbb Z[\sqrt{-3}]\) 中进行。每步除以正最大公约数仅去比例。对闭步整数对 \((x,y)\)，分解 \(x^2+3y^2=t^2r\)，其中 \(r\) 无平方因子。实系数按 \(x\sqrt r/(tr)\) 记账，虚系数按 \(y\sqrt r/(tr)\) 记账并统一提出 \(i\sqrt3\)。约分后范数的素因子来自边范数，因为范数是乘法的，约分只去掉素因子。不同平方自由根在有理数域上线性独立，这可对所有出现的素数根作独立符号变换，再按符号特征平均得到。双钟 Laurent 单项式在环面上正交。因此逐指数、逐平方自由根比较有理系数足以判定恒等。

极小性也适用于所有实高度上的函数恒等。三条 \(e^{i\theta_s}\) 的虚部所含的平方自由根分别为 \(\sqrt{49166},\sqrt{2534},\sqrt{14874}\)。这三个数的平方自由被开方数分别是 \(2\cdot13\cdot31\cdot61\)、\(2\cdot7\cdot181\)、\(2\cdot3\cdot37\cdot67\)。在包含这些素数根和 \(i\) 的域中，变换 \(\sqrt7\) 或 \(\sqrt{37}\) 的符号，可分别单独翻转 \(\sin\theta_{724}\) 或 \(\sin\theta_{804}\)。若整数 \(a,b\) 满足 \(a(\theta_{724}-\theta_{244})+b(\theta_{804}-\theta_{244})=0\)，先指数化，再作上述两个变换并与原等式相除，分别得到 \(e^{2ia\theta_{724}}=1\)、\(e^{2ib\theta_{804}}=1\)。这两条单位数均有有理而非整数的 \(2\cos\theta_s\)。若它们是单位根，其与各自共轭的和应为有理代数整数，从而为整数。故 \(a=b=0\)。各 Laurent 指数在实高度上于是具有不同频率，有限指数函数线性独立。指定有限零点上的相等或容差匹配需要单独检验。

## 有限读数与真空条件

新迹的实部与旧轨道平均恒等，故乘以原六面系数 \(A\) 后得到同一个味坐标 \(c(d)=AR\cos(2\pi d)\)。公开的 Arb 证书于是原样适用。在 \(\lvert d\rvert\le 10^{-7}\) 的整段上，九个 CKM 模方、三个下型 Yukawa 奇异值及有号 \(J\)，均在编号 11661 标定读数的千分之一以内。[十三读数区间证书][prior]

《OMEGA MATH》引用的冻结 RH 声明给出经典 ζ 非平凡零点在临界线上的定位。两个指定实际编号的高度盒、稳定首钟和差钟另有总计数及 Hardy 异号证书。这里的迹分类是一项有限代数证书。物理输入包括原壳运输、两个钟进入联络的方式和标定的 Yukawa 矩阵。[OMEGA MATH][omega] · [冻结 RH][rh] · [实际编号证书][zeros]

长期统一问题还需由同一主作用推出这条有序迹及其耦合，并给出能选中所需角和 KK 标尺的稳定真空。固定两档质量的两个规范匹配点相对零角仍有正的一圈角势代价。普通周期标量的现有非零绕行势在整个短线圆上也排除了有限半径局部极小，适用条件为固定内形状与无量纲联络、固定自旋及至少一个正体质量。[角势与共同能标证书][zeros] · [全圆径向排除][radial]

## 重放

在复算目录或公开复算包解压根目录运行。程序仅用 Python 标准库。

~~~sh
python3 -B ch39-unmasked-six-edge-clock-trace.py
python3 -B -O ch39-unmasked-six-edge-clock-trace.py
~~~

[shell]: https://github.com/the-omega-institute/trureturing-experiments/blob/3e6d143ca1a6c16c541401e01e04f9b89e07d5f2/experiments/ch39-omega-research/replay/ch39-arc-relative-determinant.py
[prior]: https://github.com/the-omega-institute/trureturing-experiments/blob/3e6d143ca1a6c16c541401e01e04f9b89e07d5f2/experiments/ch39-omega-research/replay/ch39-six-edge-algebraic-quark-observables.md
[commuting]: https://github.com/the-omega-institute/trureturing-experiments/blob/a2b7ad2266f6f1e183070371dd6be12e2ac2d96a/experiments/ch39-omega-research/replay/ch39-commuting-scalar-sixth-moment.md
[zeros]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[raw]: https://github.com/the-omega-institute/trureturing-experiments/blob/bd48d381a776e633c8ed807cc60a254cd6fec891/experiments/ch39-omega-research/replay/ch39-raw-six-cycle-joint-flavor.md
[replay]: ch39-unmasked-six-edge-clock-trace.py
