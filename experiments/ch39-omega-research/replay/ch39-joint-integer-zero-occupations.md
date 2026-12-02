# 两锚共用的最小等权零点占数

固定两枚实际零点锚 \(n_1=9\,246\,927\,185\)、\(n_2=17\,407\,131\,733\)，素数对分别为 \((29,443)\)、\((31,389)\)。两锚在七点窗 \(j=-3,\ldots,3\) 共用同一个整数向量。完整 1 TeV CKM 闭盒内最小总数为 **490**，占数为 \((241,97,79,0,0,0,73)\)。从 1 到 489 逐一排除。十九态壳的乘积若只用作基数预算，最小是三份。\(19^2=361\) 无解，\(19^3=6859\) 恰有 36 个共同占数向量。[连续权重的四维单形][simplex] · [十九态实验][nineteen]

## 正向读出

取 \(C_a=M^{-1}\sum_j m_j e^{+i(\gamma_{n_a+j}-\gamma_{n_a})\log(q_a/p_a)}\)。源行次序为 \((2,1,0)\)，两源的常数项均为 1。各锚取自己的正强度比 \(x_a=\sqrt{K_{pp}^{(a)}/K_{qq}^{(a)}}\)，未引入整体相位。各锚的归一平方质量谱精确为 \((0,\rho,1)\)，其中 \(\rho=1/2500\)。对 \(M=490\)，下表使用二次反演的较小正根。全部角以弧度表示。

| 锚 \(n_a\) | \(x_a\) | \(\theta_{12}\) | \(\theta_{23}\) | \(\theta_{13}\) | \(\delta\) | \(10^5 J\) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 9,246,927,185 | 0.204497127702 | 0.226292384427 | 0.042338273035 | 0.003849960577 | 1.130964313829 | 3.220828437 |
| 17,407,131,733 | 0.201144351073 | 0.226245771619 | 0.043168461584 | 0.003691144333 | 1.158573067065 | 3.187457692 |

按锚的顺序，全部九个 \(|V_{ij}|^2\) 的显示近似值为

\[
\begin{pmatrix}
0.949645829166 & 0.050339348711 & 0.000014822123\\
0.050280251177 & 0.947928316810 & 0.001791432012\\
0.000073919657 & 0.001732334479 & 0.998193745864
\end{pmatrix},\qquad
\begin{pmatrix}
0.949667347669 & 0.050319027846 & 0.000013624485\\
0.050253900581 & 0.947883765993 & 0.001862333425\\
0.000078751750 & 0.001797206160 & 0.998124042090
\end{pmatrix}.
\]

第一锚的 \(\theta_{13}\) 距上端约 \(3.9423\times10^{-8}\) 弧度。\(M=6859\) 的一个见证为 \((3374,1357,1106,0,0,0,1022)\)，强度约为 \((0.204483399547,0.201139131959)\)。证书包含两组见证的全套区间，含 \(C_a\)、\(x_a\)、完整复数核 \(K^{(a)}\)、归一平方质量谱、四角、\(J\) 和全部九个矩阵模平方。第二种谱读出通过已知轻列与一次谱投影复核命中。

## 闭盒外包与整数下界

闭盒沿用 \([0.22622,0.22786]\times[0.04233,0.04317]\times[0.00369,0.00385]\times[1.116,1.162]\)。先在每锚的两个自由角 \(\theta_{23},\theta_{13}\) 的完整闭矩形分割。固定轻列消去 \(\theta_{12},\cos\delta\)，按 \(\delta>0\) 的支重构正核。每个保留的小矩形由 Arb 向外计算 \(C_a\)。两个锚的全盒相容点都由此覆盖。[闭盒重构与实际高度证书][windows]

令 \(V_j=(\Re z_{1j},\Im z_{1j},\Re z_{2j},\Im z_{2j},1)^T\)，其中 \(z_{aj}\) 是上述有向相位。取公开五点单形的齐次列 \(V_{-3},V_{-2},V_{-1},V_{+2},V_{+3}\) 组成矩阵 \(B\)，用 \(B^{-1}\) 的第 4 行定义仿射坐标 \(L\)。它在 \(+2\) 为 1，在单形其余四点为 0，在偏移 0 与 \(+1\) 分别约为 \(1.89985,1.82586\)。因此每个整数见证须满足

\[
0\le \frac{m_{+2}+L(V_0)m_0+L(V_{+1})m_{+1}}{M}
 =L(\Re C_1,\Im C_1,\Re C_2,\Im C_2,1)^T
 <0.000277823 .
\]

该上界由两锚各自的线性投影上界相加得到。再用另一锚的上界为当前锚导出必要下界，只保留可能通过 \(L\ge0\) 的闭格。五个仿射坐标和额外实线性投影在保留格上分别取向外上下界，组成四维外包。

将每个顶点的投影乘 \(10^{18}\) 向外取整。占数非负，所以各格的下、上端点分别给出必要的整数线性不等式。用总和固定 \(m_{+3}\)，逐分支缩小其他整数的闭整数区间。每行对尚未赋值的占数取贡献下界，只有已超过该行上界时才剪去。每个余下整数向量直接从 dyadic 零点高度重算相干项及谱比方程的正根。对两锚均检验四角与有向 \(J\)。在 \(M=361\) 的 \(3\,257\,047\,534\,741\) 个弱合成中，线性剪枝后为空。在 \(M=6859\)，1,143 个线性候选产生 36 个共同命中。证书列出全部命中，以及逐总数连续扫描的范围和计数。

## 模型边界与复算

冻结的 \(\mathrm{RH}\) 声明给出非平凡零点的临界线定位。这里的实际编号、全带计重、相位外包和整数最小性属于有限算术证书。物理输入是两对素数、恒模等权归一、行序、精确谱比和允许分别反演的两锚强度。把 \(19^3\) 个标签按占数映射只利用乘积基数。原壳的等变动力学是否产生这种配对及强度，仍需一个具体作用及其驻定、稳定性和同一规范能标检验。[冻结 RH][rh] · [OMEGA MATH 的证据边界][omega]

在复算目录或下载包解压目录使用 Python 3.12 和 python-flint 0.9.0。证书中的所有实区间先除以 \(10^{18}\) 再解读。程序会复核发布的 dyadic 端点计重和相位外包，并从完整角盒重建排除证书。

~~~sh
python3 -B ch39-joint-integer-zero-occupations.py > joint-recomputed.json
cmp ch39-joint-integer-zero-occupations.json joint-recomputed.json
~~~

[Arb 复算](ch39-joint-integer-zero-occupations.py) · [有向证书](ch39-joint-integer-zero-occupations.json) · [下载复算包](../ch39-omega-math-replay.zip)

[simplex]: https://github.com/the-omega-institute/trureturing-experiments/blob/992176047c030219f220f176e0bac08d75fecb5b/experiments/ch39-omega-research/replay/ch39-common-offset-ckm.md
[nineteen]: https://github.com/the-omega-institute/trureturing-experiments/blob/d2cdddd6ca3d016abec449db756b3a696d93fe98/experiments/ch39-omega-research/replay/ch39-nineteen-state-zero-occupations.md
[windows]: https://github.com/the-omega-institute/trureturing-experiments/blob/73cd2502654e2a61155e2048a3b48f486d18028f/experiments/ch39-omega-research/replay/ch39-adjacent-zero-coherent-kernel.md
[rh]: https://github.com/the-omega-institute/trureturing/blob/23358dcfdaaf2c194b0f816c26833ccb9ee542e5/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/2402fc09e93ec21c87524cf612d4c2296c403411/books/omega-math/en/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
