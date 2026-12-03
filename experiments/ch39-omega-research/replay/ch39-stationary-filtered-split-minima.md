# 零内部度量应力把原过滤作用的正三指标最低值提到 1290

固定有向标记四环面、五步度量 \(G_0=I_4-J_4/5\)、原 13 格 Wilson 过滤器和平行谐和五线分裂。行列式联络平凡，连续复 Dirac 指标为 \(+3\)。在 \(G_0\) 处对固定路径作内部度量变分且应力为零时，最低归一作用为 **1290**，原参考达到它。没有施加 Wilson 读数。只固定度量而不要求零应力时，已发表的最低值为 594，其应力非零。以下给出有限穷举证明和精确整数证书。[594 与原应力公式](https://github.com/the-omega-institute/trureturing-experiments/blob/a952a1952d3f984b9db1a193e9c7fc142d2f2c3a/experiments/ch39-omega-research/replay/ch39-released-filtered-split-minima.md) · [原参考的度量与联络驻定](https://github.com/the-omega-institute/trureturing-experiments/blob/72915bf0ecf7429f6e0a08ac22f38b0f62cb8ee4/experiments/ch39-omega-research/replay/ch39-equal-action-opposite-indices.md)

## 通量与作用

记 \(d_i=e_i\)（\(1\le i\le4\)）和 \(d_5=-\sum_{i=1}^4d_i\)。一条线的谐和通量为常值整二形式 \(f\)，按 \(12,13,14,23,24,34\) 写作 \((a,b,c,d,e,h)\)。记 \(D\) 为列向量 \(d_i\) 组成的 \(4\times5\) 矩阵，\(F\) 为 \(f\) 的反对称坐标矩阵。五步上的反对称矩阵 \(A=D^{\mathsf T}FD\) 行和为零，故是 \(K_5\) 上的整环流。反过来任一整环流由第 1 至 4 点间的六条边确定，其余四个上三角值为 \((-a-b-c,a-d-e,b+d-h,c+e+h)\)。行列式条件是 \(\sum_\ell f_\ell=0\)。任意这样的五元组可用局部三角势 \(\sum_{i<j}f_{ij}x_i\,dx_j\) 实现。整数平移 \(n\) 的接合因子为 \(\exp(2\pi i\sum_{i<j}f_{ij}n_i x_j)\)，接合条件只差整数周，五线势的总和与接合因子的乘积分别为零和一。可再加总和为零的恒定平坦势。

\(DD^{\mathsf T}=G_0^{-1}\)，故 \(Q(f)=\sum_{i<j}A_{ij}^2=|f|_{G_0}^2\)。原生方格可缩，和乐根为 \(\exp(2\pi i A_{ij}/169)\)，与平坦势无关。原过滤多项式 \(D_{169}(W)=\sum_{k=0}^{168}W^k/169\) 在这些根的模平方恰是单位根的指示函数。令 \(z(f)=\#\{i<j:169\mid A_{ij}\}\)，则权为 \(b(f)=17+z(f)^2\)。采用普通矩阵迹、单位 Haar 测度与以周计的曲率，\(E_B=\sum_\ell c(f_\ell)\)，其中 \(c(f)=b(f)Q(f)\)。实际体积为 \(1/\sqrt5\)，未除 \(2\pi\) 的曲率与全指标收缩的 \(1/2\) 给出原作用 \(S_F=(2\pi)^2E_B/\sqrt5\)。平坦四环面上 \(\widehat A=1\)，取向 \(dx_1\wedge dx_2\wedge dx_3\wedge dx_4\) 下，指标为 \(\sum_\ell\operatorname{Pf}(f_\ell)\)，其中 \(\operatorname{Pf}(f)=ah-be+cd\)。[原作用归一与固定路径](https://github.com/the-omega-institute/trureturing-experiments/blob/c4dab193e17c1f805f6bed0ed119bd16a869eab7/experiments/ch39-omega-research/replay/ch39-filtered-action-chiral-budget.md)

## 内部应力的整数判据

固定联络、丛与路径时 \(b(f_\ell)\) 在度量变分中固定。全收缩与体积的首变分给出应力，略去共同非零因子后为
\[
T=\sum_\ell b(f_\ell)F_\ell G_0^{-1}F_\ell^{\mathsf T}-\frac{E_B}{2}G_0.
\]
其 \(G_0\)-迹为零，因此固定体积的形状驻定等价于 \(T=0\)。对常值曲率，应力也为常值。因为 \(D\) 满行秩，\(T=0\) 等价于 \(D^{\mathsf T}TD=0\)。利用 \(D^{\mathsf T}G_0D=I_5-J_5/5\)，得
\[
M=\sum_\ell b(f_\ell)A_\ell A_\ell^{\mathsf T}
=\frac{E_B}{2}(I_5-J_5/5).
\]
左侧行和为零且迹为 \(2E_B\)，故十个上三角非对角元相等已足以判定应力为零。每一项都须等于 \(-E_B/10\)，推出普适同余 \(10\mid E_B\)。五个对角元必须等于 \(2E_B/5\)，只用对角相等可以筛选，但最终仍核对全部非对角元。

## 闭截断的穷举

参考是 \((u,v,-u-v,u,-u)\)，其中 \(u=(1,0,0,0,0,0)\)，\(v=(0,1,-1,1,-1,3)\)。逐线 \(Q=(3,15,18,3,3)\)、\(z=(7,3,0,7,7)\)、指标 \((0,0,3,0,0)\)。代价为 \((198,390,306,198,198)\)，应力和为零，给出闭截断 \(E_B\le1290\)。

任一截断内非零线的每个面值绝对值至多 \(\lfloor\sqrt{1290/17}\rfloor=8\)，所以 \(z=10-s\)，其中 \(s\) 是支持边数。非零环流有 \(3\le s\le10\)，且 \(Q\ge s\)。当 \(s=8,9\) 时，支持图是从 \(K_5\) 删去两边或一边所得，必有奇度点。若非零边全为单位流，则每点度数为偶数，故这两种情形有至少一条边的绝对值大于一，给出 \(Q\ge s+3\)。逐一代入得 \(c(f)\ge170\)。这一界由满支持的单位环流达到。零活跃线的指标为零，一条活跃线违反行列式条件，两条活跃线互为相反数并给偶指标。因此只须枚举 \(m=3,4,5\) 条活跃线，单线代价上界依次为 \(950,780,610\)。有界向量由六个独立坐标的整数平方和球枚举，半径平方为 \(\lfloor950/17\rfloor\)，逐向量检查十面代价。

同时置换五个步标记把环流矩阵作行列同置换，保留代价、应力为零及通量和为零。五步构成商格 \(\mathbb Z^5/\mathbb Z(1,1,1,1,1)\) 的标记生成元。置换固定被商去的直线，故其在四维上的行列式是置换符号，指标按此符号变换。搜索同时保留 \(|I|=3\)，选最大代价的一条为锚点，只枚举其标记轨道的字典序最小代表。等代价时只要求余线的代价不大于锚点。对每个通过的配置复原全部标记置换，并逐一核对指标的符号。

余线按代价和字典序非降排列。三线情形枚举一条后以通量负和查补最后一条。四线或五线情形，余线中最小两条的代价和不超过全部四条或五条的两条平均份额，故必在闭界 \(645\) 内。表中有 1,769,005 对，含重复。枚举其余一条或两条，以六个通量分量及九个非对角差值的负和联接。联接以模 \(2^{64}\) 的线性映射定位桶。精确零和必命中，且程序遍历桶中全部条目、逐整数重查通量、代价、完整应力及 Pfaffian，所以碰撞不会改变结论。复算另用五个对角元的四个差值联接，并改用锚点的字典序最大代表。这个较弱筛选也保留每个零应力配置，两种搜索输出逐字节相同。独立 Python 程序从四维余度量和楔积核对每个输出，另算单线目录及对数，并核对固定来源的字节摘要。

| 非零线数 | 单线代价闭界 | 单线候选数 | \(I=+3\) 的零应力曲率多重集 | \(I=-3\) 的零应力曲率多重集 |
| --- | ---: | ---: | ---: | ---: |
| 3 | 950 | 51,762 | 0 | 0 |
| 4 | 780 | 26,560 | 0 | 0 |
| 5 | 610 | 10,956 | 20 | 20 |

表中多重集只统计至 1290。三线或四线若存在合格配置，代价至少为 1300。五线的全部 40 个配置都恰在 1290，通量张成的有理空间秩为 2。正三的 20 个曲率多重集恰为参考的偶置换轨道，参考稳定子为 \(\langle(1\,2\,5)\rangle\)，阶为 3。每组有四个不同曲率，其中一项重数为 2，故固定标记且给线编号时每个符号有 \(20\cdot5!/2!=1200\) 个有序曲率五元组。奇置换把这 20 组一一送到反手征的 20 组。以上计数以曲率为对象，平坦周期自由度没有进入离散计数。

## 对原四问的范围

第二问得到固定度量、指定连续净指标、平行谐和分裂类中的条件性极小选择。固定取向下两种符号的最低作用相同，且已经把净指标作为约束。由原作用导出允许的场类、指标符号、格点手征算子和三代重数仍需独立论证。第四问这里只用了内部度量首变分，连续自旋二传播、牛顿常数与宇宙学常数仍待推导。第一问的阈值与希格斯标定和第三问的味谱、混合及重子算符在本实验中没有读出。有限极小结论的变分背景是原固定标记模型，任意非阿贝尔联络的真空选择需要更广的分析。[原四问](https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)

## 精确复算

从下载包取本证书的 C++、Python 和 JSON 以及 Python 开头登记的三个固定来源文件，在同一目录运行以下命令。苹果 arm64 上两种搜索各需约 7 秒，搜索峰值内存低于 100 MB。[C++ 搜索](ch39-stationary-filtered-split-minima.cpp) · [独立核对](ch39-stationary-filtered-split-minima.py) · [整数证书](ch39-stationary-filtered-split-minima.json) · [下载包](../ch39-omega-math-replay.zip)

~~~sh
c++ -std=c++17 -O3 -Wall -Wextra -Wpedantic ch39-stationary-filtered-split-minima.cpp -o stationary
./stationary > off-diagonal.txt
./stationary --diagonal-join > diagonal.txt
cmp off-diagonal.txt diagonal.txt
python3 -B ch39-stationary-filtered-split-minima.py < off-diagonal.txt > verified.json
diff -u ch39-stationary-filtered-split-minima.json verified.json
~~~
