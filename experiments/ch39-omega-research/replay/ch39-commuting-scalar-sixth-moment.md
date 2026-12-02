# 交换标量的六阶谱矩不能选出指定六边闭路

在原十九站球壳上，令 \(T_q\) 是只保留平方弦距 \(q\) 的边的厄米输运矩阵，对角为零。两个钟在正向 \(724,804\) 边上分别乘 \(z,w\)，反向取共轭。设 \(s_q\) 是可交换的实标量，取
\[
H=\sum_q s_q T_q,\qquad m=s_{724}s_{804}s_{296}^{2}s_{224}s_{504}.
\]
定义 \(d\) 为以周计的原有号差钟，则 \(z/w=e^{2\pi i d}\)。在边与顶点取单位幅的情形，精确系数为
\[
[m]\operatorname{Tr} H^6=216 M\cos(2\pi d),\qquad
M=\frac{9815251}{793\sqrt{155646309}}=0.99210767551454\ldots.
\]
将每条闭步的和乐替换为 \(1\) 给出归一化分母 \(216\)。先前定向闭路轨道的同一归一化给出 \(R\cos(2\pi d)\)，其中 \(R=0.98883597708920\ldots\)。[原边与极点运输][geometry] · [定向闭路及十三个味读数][ordered] · [整数复算][replay]

## 两种几何相位

用 \(p=(17,17,17)\) 和有向边 \(x\to y\)，原极点运输是正归一化后的整数对 \((a,b)\)，对应 \(a+i\sqrt3\,b\)。在这里出现的边上，
\[
a=51(867+p\cdot x+x\cdot y+y\cdot p),\qquad b=-\det(p,x,y).
\]
乘法为 \((a,b)(c,d)=(ac-3bd,ad+bc)\)，每次约去正的最大公约数。分母一直为正，所以这些约分保留完整相位。时钟单独累加有向指数。

交换单项式有 \(6!/2!=360\) 个不同色序。逐个色序从十九个起点扩张，24 个色序有闭步，其中 12 个各有 6 条，另 12 个各有 12 条。全部 216 条都是简单六环的有向带起点记录。表中的条数是**每个钟指数和每个虚部符号各自**的条数。指数为 \((1,-1)\) 或 \((-1,1)\)，故两种差钟方向各有 108 条。

| 整相及其共轭 | 几何实部 | 每钟向、每虚部符号的条数 | 总条数 |
| --- | --- | ---: | ---: |
| \(\dfrac{9782883\pm851122i\sqrt3}{793\sqrt{155646309}}\) | \(R=0.988835977089195\ldots\) | 36 | 144 |
| \(\dfrac{12459\pm374i\sqrt3}{\sqrt{155646309}}\) | \(S=0.998651072365227\ldots\) | 18 | 72 |

各个钟向的虚部精确相消，给出 \(M=(2R+S)/3\)。已公开的六条定向闭路是站号 \((0,7,2,9,12,13,0)\) 的坐标置换轨道，均在 \(R\) 类。若只指定它的色序 \((724,804,296,224,504,296)\)，会有六条 \(R\) 和六条 \(S\)。原型枚举种子 \((724,804,296,504,224,296)\) 的单独色序有六条，均在 \(R\) 类。两种种子展开交换单项式后得到同一个 360 色序集合。[定向闭路的站序][ordered] · [逐色序证书][replay]

## 站权、边权与味容差

对每站 \(x\) 取正站权 \(b_{[x]}\)，只依赖坐标置换轨道。以 \(B^{1/2}T_q B^{1/2}\) 实现站权，其中 \(B_{xx}=b_{[x]}\)，另给每个颜色一个共同正边倍率 \(a_q\)。每条闭步从相邻两边得到每站的一份权。全部 216 条的站轨多重集均为 \((1,5,29)^2,(13,13,23),(7,17,23)^2,(11,11,25)\)。每个色序的边倍率乘积也相同，为 \(a_{724}a_{804}a_{296}^2a_{224}a_{504}\)。因此全部权重在同一系数的归一化中精确约去，无法改变 \(R\) 和 \(S\) 的 \(2:1\) 比例。逐边区分同色边或逐站区分同轨站会改变这个假设。

在原六面味读数 \(c=A F(d)\) 中，\(A=\sqrt{221952/222481}\)。原六个面在同一钟向的相位整数对为 \((816,\pm23)\)，所以 \(A\) 为实的几何振幅。已有 \(U(c)=|V_{ub}|^2\) 的千分之一容差给出必要归一化读数区间 \((0.98880716,0.98883777)\)。该区间从既有必要角距 \((0.02380213024,0.02383476954)\) 周向外取整，由有理余弦界重放。\(R\) 落在区间内，\(M\) 超过上端逾 \(0.00326990\)。整个 \(|d|\le10^{-7}\) 周内，\(M\cos(2\pi d)\) 仍严格高于上端，因此直接代替上述味读数时，单项 \(U\) 已使联合容差失败。此前以指定闭路轨道为输入的十三项味容差结论见原证书。[味窗与 \(U\) 的全域导数界][flavor] · [原六面与定向闭路][ordered]

## 行列式与对数行列式

对上述零对角矩阵 \(H\)，\(\log\det(I-tH)=-\sum_{j\ge1}t^j\operatorname{Tr}H^j/j\) 在 \(t=0\) 作形式展开。取 \([t^6m]\) 恰得 \(-\tfrac16[m]\operatorname{Tr}H^6\)。

\(\det(I-tH)\) 还须逐一检查非平凡置换圈覆盖。六个活动站可分成 \(6\)、\(4+2\)、\(3+3\) 或 \(2+2+2\)。长为 2 的圈往返同一颜色，故必用掉两份 296，剩余四种颜色各只出现一次。整数枚举没找到使用这四种颜色的四边闭步，也没找到颜色多重集包含于 \(m\) 的三角形。三个 2-圈则要求三对重复颜色。因此这里只有 6-圈。一个 6-圈对应六个不同的迹起点，其行列式符号为负，所以行列式也给出同一个 \(-\tfrac16[m]\operatorname{Tr}H^6\)。两个结论同样适用于固定正对角 \(D\) 的 \(\det(D-tH)/\det D\) 与其形式对数，借由 \(D^{-1/2}H D^{-1/2}\) 把对角项变成站权。要沿用权重不变性，\(D\) 的对角仍须在每个站轨上常数。

这是特定系数及味读出规则的有限算术证书。冻结 RH 给出实际非平凡 ζ 零点的临界线结论，两枚全顶带匹配编号各有独立的计数和异号证书。本处排除覆盖整个小差钟窗口，使用十九站输运、交换耦合和指定归一化，无需依赖零点分布。由同一物理作用产生能选定闭路的耦合及选出半周 Wilson 真空仍开放。其他阶谱项、显式有序耦合、一般对角动力学和完整塔行列式需各自的论证。[OMEGA MATH][omega] · [冻结 RH][rh] · [实际编号与全顶带][zeros] · [周期标量全圆径向证书][radial]

## 复算

用 Python 3.10 或更新版本，在本目录或公开 ZIP 的解包根目录运行。程序只用标准库。输出包含两种整相的有向计数、原定向词与全色序的区别、不连通圈覆盖数及严格十进有理包围。

~~~sh
python3 -B ch39-commuting-scalar-sixth-moment.py
python3 -B -O ch39-commuting-scalar-sixth-moment.py
~~~

[replay]: ch39-commuting-scalar-sixth-moment.py
[ordered]: https://github.com/the-omega-institute/trureturing-experiments/blob/3e6d143ca1a6c16c541401e01e04f9b89e07d5f2/experiments/ch39-omega-research/replay/ch39-six-edge-algebraic-quark-observables.md
[geometry]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-arc-relative-determinant.py
[flavor]: https://github.com/the-omega-institute/trureturing-experiments/blob/94af00fe098389e18a50d5f2740b493ab236384c/experiments/ch39-omega-research/replay/ch39-two-gauge-zeros-minimal-flavor-character.md#单个味读数怎样缩小穷举范围
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[zeros]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c3795/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.py
