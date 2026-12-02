# 有序六边相位的自伴谱矩与热核读数

在十九站球壳上固定无掩码的平方弦长顺序
\(W=(724,804,296,504,224,296)\)。将六种运输放入六层自伴矩阵
\(H_\chi\in\mathbb C^{114\times114}\)。对任意差钟 \(d\in\mathbb R/\mathbb Z\)
及缝相位 \(\chi\in\mathbb R/2\pi\mathbb Z\)，其本征值的六次方和满足

\[
\operatorname{Tr}H_\chi^6=2904+72R\cos(2\pi d+\chi),\qquad
R=\frac{9782883}{\sqrt{97878025768341}}.
\]

同一运输给出一个保留方向的热核读数。任意 \(t_j>0\) 时，

\[
\operatorname{Tr}\left[\prod_{j=0}^{5}\sinh(t_jT_{W_j})\right]
=6R\,e^{2\pi i d}\prod_{j=0}^{5}\frac{\sinh(\lambda_jt_j)}{\lambda_j},
\qquad
\lambda=(\sqrt2,\sqrt2,1,\sqrt3,\sqrt2,1).
\]

乘积从左至右按 \(W\) 排列。两式以原十九站的整数坐标、极点运输和双钟为输入。[球壳源][shell] · [十三味源][flavor] · [独立复算][replay]

## 矩阵、方向与计数

令 \(S=867\)、\(p=(17,17,17)\)。站序首先是 \((1,5,29)\) 的六个坐标置换，再是
\((13,13,23)\) 的三个坐标置换，最后是其余非负整数站 \(\|s\|^2=S\)。各组内按字典序，站号从零开始。
两个站 \(s_i,s_j\) 的边色为 \(q=2(S-s_i\cdot s_j)\)。对 \(i<j\) 且 \(q\le804\)，用

\[
x=S(S+p\cdot s_i+s_i\cdot s_j+s_j\cdot p),\qquad
y=-17\det(p,s_i,s_j)
\]

构造 \(z=(x+i\sqrt3\,y)/\sqrt{x^2+3y^2}\)。色 \(200\) 额外乘 \(-1\)。
令 \(\phi_{724},\phi_{804}\) 为两钟的弧度。只在对应颜色乘 \(e^{i\phi_q}\)，即得
\((T_q)_{ij}\)。反向元取共轭，其余元为零。于是每个 \(T_q\) 自伴，
且 \(\phi_{724}-\phi_{804}\equiv2\pi d\bmod 2\pi\)，与实际零点证书的 \(d=k-v\gamma\)
约定一致。[球壳源][shell] · [实际零点的钟约定][zeros]

六层矩阵的块 \(H_{j,j+1}=T_{W_j}\) 对 \(0\le j<5\) 成立。
缝取 \(H_{5,0}=e^{i\chi}T_{W_5}\)。反向块取伴随，对角块及其余块为零。
在矩阵乘积的迹展开中，读 \(i\to j\) 对应行 \(i\)、列 \(j\)。
六步逐层前进给 \(e^{i\chi}\)，六步逐层后退给 \(e^{-i\chi}\)。六步闭走的绕数只能为 \(0,\pm1\)。

复算程序对每个起始层枚举步号 \(\varepsilon_i=\pm1\)。从层 \(j\) 起步时取
色 \(W_{j+\min(0,\varepsilon_i)}\)，下标模六。然后对每个起始站遍历每步对应颜色的全部邻站，只保留
回到起始站的行走。沿路乘几何因子时更新整数对
\((x,y)(u,v)=(xu-3yv,xv+yu)\)，每次除以正的最大公约数，并加上有号钟指数。
所有分母均由最终整数对的正范数给出。下表记录了全部六步闭走的整数输出。

| 层绕数 | 闭走数 | 几何整数对及重数 | \((\phi_{724},\phi_{804})\) 指数 |
| ---: | ---: | --- | --- |
| \(0\) | \(2904\) | \((1,0)\)，每条 | \((0,0)\) |
| \(+1\) | \(36\) | \((9782883,\pm851122)\)，各 \(18\) | \((1,-1)\) |
| \(-1\) | \(36\) | \((9782883,\pm851122)\)，各 \(18\) | \((-1,1)\) |

正绕数的三十六条来自六条站闭路及六个起始层。以 \(W_0=724\) 开始，其中一条为
\((0,7,2,9,18,13,0)\)，另外五条由坐标置换给出。十三味源原闭路
\((0,7,2,9,12,13,0)\) 将 \(224\) 放在 \(504\) 前。复算分别重建两组六条闭路，
两组均给 \((9782883,\pm851122)\) 各三条，差钟指数均为 \(+1\)。
两种几何相位之和为 \(2R\)，所以两种非零绕数的贡献为
\(36R e^{i(2\pi d+\chi)}\) 及其共轭。零绕数直接给 \(2904\)。
同一枚举给出二阶迹 \(168\) 与四阶迹 \(624\)，奇阶迹由层奇偶性全部消失。[十三味源][flavor] · [逐项复算][replay]

每个块行的绝对行和至多 \(4\)。因此 \(4I-H_\chi\) 半正定，\(\operatorname{Tr}H_\chi^6\)
也是 \(e^{4s}\operatorname{Tr}\exp[-s(4I-H_\chi)]\) 在 \(s=0\) 的六阶导数。
取 \(\chi=0,\pi/2\)，两次六阶读数经减去背景并按 \(72R\) 归一化，分别给
\(\cos(2\pi d)\) 和 \(-\sin(2\pi d)\)。

## 任意正时间的有序热核

单色连通分量都是路径。沿每条路径逐站重定相可把每条边权化为 \(1\)。
色 \(724,804,224\) 各有三条 \(P_3\)，色 \(296\) 有六条 \(P_2\)，
故相应矩阵全局满足 \(T_q^3=\lambda^2T_q\)，其中 \(P_3\) 取 \(\lambda=\sqrt2\)，
\(P_2\) 取 \(\lambda=1\)。这些颜色的任意奇次幂与一阶矩阵成比例。

色 \(504\) 的三条 \(P_5\) 为
\((0,10,18,9,1)\)、\((2,16,12,13,4)\)、\((3,17,11,15,5)\)。
在全部颜色中允许同一连通路径上奇数距离的站对，重新枚举有序闭路；结果仍为原六条。
每条在色 \(504\) 的位置都经过 \(P_5\) 中心与其相邻站，方向可取任一向。
若 \(e\) 是中心的坐标向量，三步走往两个相邻站各有三种，在原运输下分别带相同的净相位，
故 \(T_{504}^3e=3T_{504}e\)。迭代给出
\(T_{504}^{2m+1}e=3^mT_{504}e\)，反向元由伴随得到。
对每个能贡献迹的矩阵元，\(\sinh(t_jT_{W_j})\) 因此将原运输乘以
\(\sinh(\lambda_jt_j)/\lambda_j\)。原六条闭路的运输和为 \(6Re^{2\pi i d}\)，
得到任意正时间的乘积分解。[奇幂支持与中心三步计数][replay]

各色 \(\|T_q\|\le2\)。每个奇部可用两份正时间、半正定生成元的热传播子测得，

\[
\sinh(tT_q)=\tfrac12 e^{2t}\!
\left(e^{-t(2I-T_q)}-e^{-t(2I+T_q)}\right).
\]

该实验按指定次序乘积后取迹。反序取迹给共轭值，乘积分解保留所选方向。

## 九站核对与反酉对称

令 \(B=T_{32}+T_{724}+T_{804}\)。它的九个活跃站是 \(0\) 至 \(8\)。
六个三角形各贡献六条带起点、带方向的闭走。差钟指数 \(+1,-1\) 各有十八条，
每个方向的几何整数对 \((816,\pm23)\) 各九条。因此

\[
\operatorname{Tr}B^3=36A\cos(2\pi d),\qquad
A=\frac{816}{\sqrt{667443}}.
\]

将此谱矩乘以 \(R/36\) 得到十三味源的实坐标
\(c(d)=AR\cos(2\pi d)\)。也可取 \(A(\operatorname{Tr}H_0^6-2904)/72\)。
两种测法都可接入源文已经校准的 Yukawa 矩阵。[十三味源][flavor] · [九站核对][replay]

交换球壳坐标 \(x,y\) 给出站置换 \(P\)。逐边验证 \(P\) 保留两个钟的有号指数并共轭几何运输。
取 \(K\) 为逐站复共轭，则反酉 \(PK\) 将两钟一起变号。原十九站的实对角项和依边色的实权
也受 \(P\) 保持，所以原自伴源的谱无法区分这两个共轭输入。双钟选色构造中的共同钟可由内站重定相去除，
因为只有色 \(724,804\) 接触内站。此处 \(B\) 和 \(H_0\) 因而都有 \(d\leftrightarrow-d\)
的等谱性。把 \(P K\) 逐层作用在 \(H_\chi\) 上时，\((d,\chi)\) 一起取反。
谱的正弦读数利用外加缝相位作为方向参考，热核的方向参考来自固定乘法顺序。

六层、边序和外加相位都是观测构造的指定输入。有限迹恒等式对任意 \(d\) 成立。
将 \(d\) 代入某枚 ζ 零点时，有限算术证书负责实际编号和角盒，冻结 RH 声明负责全局临界线结论。
第 39 章仍需从同一物理作用导出有序耦合及 Wilson 真空选择。给定周期标量和五塔的全圆径向证书
使用各自的物理场表和绕行势。[OMEGA MATH][omega] · [冻结 RH][rh] · [两枚有限算术见证][zeros] · [径向证书][radial]

## 复算

Python 3.12 下载单个脚本即可执行全整数核对。加上 NumPy 可另外对角化 \(114\) 维自伴矩阵，
直接对照六次矩阵乘积的迹、三色三阶谱矩和两组不同正时间的有序热核。

~~~sh
python3 -B ch39-ordered-hexagon-spectrum.py
python3 -B -O ch39-ordered-hexagon-spectrum.py
OPENBLAS_NUM_THREADS=1 python3 -B ch39-ordered-hexagon-spectrum.py --numeric
~~~

在 Python 3.12.13 与 NumPy 2.5.4 上，六次谱矩最大绝对浮点差为
\(5.46\times10^{-12}\)，六次直接矩阵迹为 \(4.55\times10^{-13}\)，
三色谱矩为 \(4.09\times10^{-14}\)，有序奇热迹为 \(4.59\times10^{-15}\)。
精确系数由整数闭走枚举验证。[复算程序][replay]

[replay]: ch39-ordered-hexagon-spectrum.py
[shell]: https://github.com/the-omega-institute/trureturing-experiments/blob/3e6d143ca1a6c16c541401e01e04f9b89e07d5f2/experiments/ch39-omega-research/replay/ch39-arc-relative-determinant.py
[flavor]: https://github.com/the-omega-institute/trureturing-experiments/blob/3e6d143ca1a6c16c541401e01e04f9b89e07d5f2/experiments/ch39-omega-research/replay/ch39-six-edge-algebraic-quark-observables.md
[zeros]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.py
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
