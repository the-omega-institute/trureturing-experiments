# 两枚实际零点共用源强和权重的最小半径

第 \(9{,}246{,}927{,}185\) 枚与第 \(17{,}407{,}131{,}733\) 枚正零点分别使用素数对 \((29,443)\)、\((31,389)\)。要求两锚共用 \(x=\sqrt{K_{pp}/K_{qq}}>0\) 和同一组整数偏移概率 \(w_j\) 时，完整 1 TeV CKM 闭盒及精确归一平方质量谱 \((0,1/2500,1)\) **首次在中心半径 \(H=4\) 同时可达**。半径 3 的排除覆盖两套完整相容集上的所有共同 \(x\)。[原共同权重构造][prior]

## 从完整闭盒恢复两个强度范围

沿用 PDG 顺序 \((\theta_{12},\theta_{23},\theta_{13},\delta)\) 及弧度闭盒
\[
[0.22622,0.22786]\times[0.04233,0.04317]\times
[0.00369,0.00385]\times[1.116,1.162].
\]
每锚令 \(\alpha=p^{-1/2-i\gamma_n}\)、\(\beta=q^{-1/2-i\gamma_n}\)。源矩阵 \(S\) 的两列分别为 \((\alpha^2,\alpha,1)^T\) 和 \((\beta^2,\beta,1)^T\)，常数项为同一正实相位。令 \(W\) 为 \(S^\dagger\) 的单位核向量，其各分量非零。写 \(U=|W_u|^2\)、\(T=|W_t|^2\)。从两个轻列模平方解析消去
\[
c_{12}=\sqrt{U/\cos^2\theta_{13}},\qquad
\cos\delta=\frac{a^2+b^2-T}{2ab},\quad
a=\sqrt{1-c_{12}^2}\sin\theta_{23},\quad
b=c_{12}\cos\theta_{23}\sin\theta_{13}.
\]
取唯一正 CKM 相位支 \(\delta=\arccos(\cos\delta)\)。轻列的第三个模平方由归一化给出。对角行相位 \(D_{ii}=W_i/V_{id}\)，其中 \(V\) 是标准 CKM 矩阵。在所有相容点，令 \(L=(S^\dagger S)^{-1}S^\dagger\)，则
\[
K=L D V\operatorname{diag}(0,1/2500,1)V^\dagger D^\dagger L^\dagger .
\]
\(S\) 满列秩，\(SL\) 正交投影到 \(W^\perp\)。所以核唯一，且 \(SKS^\dagger=DV\operatorname{diag}(0,1/2500,1)V^\dagger D^\dagger\)。以下记 \(r=K_{pp}/K_{qq}=x^2\)、\(C=K_{pq}/\sqrt{K_{pp}K_{qq}}\)。[原消元与核重构][phase]

| 零点编号 | 所有相容点的 \(x\) 外包 | 原固定见证的 \(x\)（约） | 检查的闭格及未决数 |
| --- | --- | ---: | ---: |
| 9,246,927,185 | \([0.200238334710,0.204645086316]\) | 0.202368540564 | 20,731 格，0 未决 |
| 17,407,131,733 | \([0.201037065355,0.204938461076]\) | 0.204413769366 | 1,149 格，0 未决 |

原两个固定见证满足有向间隙 \(x_2-x_1>0.0020452288\)。整盒的两个实际 \(r\) 像都包含 \([0.041666252605424291,0.041667142974901521]\)。这个重叠由下文两个连续有理截面的端点夹出，给出了同强度的实证可达区间。表中外包来自对整个自由矩形的闭格覆盖。每次二分使用精确有理中点。仅在回推角与角盒不相交时排除一格。其余格严格核对正核、对角比和下一节所用投影。

## 半径 3 的全盒排除

定义 \(z_{ij}=\exp(i(\gamma_{n_i+j}-\gamma_{n_i})\log(q_i/p_i))\) 及
\(V_j=(\Re z_{1j},\Im z_{1j},\Re z_{2j},\Im z_{2j})\)。两个相干项来自同一组非负权且总权为一，恰好要求
\((\Re C_1,\Im C_1,\Re C_2,\Im C_2)=\sum_j w_j V_j\)。用有理法向
\[
u=\frac{(-29040,591666,-409922,-1000000)}{10^6}.
\]
记 \(u_1,u_2\) 为前后两个二元分量，\(c_i=(\Re C_i,\Im C_i)\)。逐格验证两个下界
\[
u_1\cdot c_1+\tfrac{17}{4}r_1>-0.2584,\qquad
u_2\cdot c_2-\tfrac{17}{4}r_2>0.6284 .
\]
只要 \(x_1=x_2\)，两项强度修正相消，目标投影严格大于 \(0.3700\)。半径 3 的七个真实顶点满足
\(\max u\cdot V_j<0.367207923780\)，故凸组合与任意同强度 CKM 目标的有向间隙 \(>0.002792076220\)。所有更小的中心半径都包含在半径 3 的窗口内。

## 半径 4 的精确构造

指定 \(\lambda=K_{pp}/\operatorname{Tr}K=1/25\)，即 \(r=1/24\)、\(x=1/\sqrt{24}\)。这是首锚最小整数核的对角项 \(8/192\) 提供的事后选择。[最小整数核][integer]

首锚固定 \(\theta_{23}=0.042359\)，第二锚固定 \(\theta_{23}=0.043141\)。在各自的 \(\theta_{13}\) 有理区间 \([0.0038353,0.0038354]\) 与 \([0.0038265,0.0038266]\)，完整截面都严格落在 CKM 盒内。解析式连续，且 \(r-1/24\) 在每段的左端严格为负，右端严格为正。各做 48 次精确有理二分后仍保有异号。证书给出夹根的有理端点及端点值的有向二进制界。每个截面至少有一根，以下构造对该小区间中的任意根成立。

按 \((-4,-3,-2,-1,+3)\) 取五个实际偏移。将 \((V_j,1)^T\) 作为列，目标列为 \((\Re C_1,\Im C_1,\Re C_2,\Im C_2,1)^T\)。行列式严格在 \((-0.101185,-0.101184)\)，各 \(w_j\) 精确定义为对应的克拉默行列式比值。末行给出严格的 \(\sum_j w_j=1\)。

| \(j\) | 第一锚实际编号 | 第二锚实际编号 | 共同权重（约） |
| ---: | ---: | ---: | ---: |
| −4 | 9,246,927,181 | 17,407,131,729 | 0.073586157517 |
| −3 | 9,246,927,182 | 17,407,131,730 | 0.494205530170 |
| −2 | 9,246,927,183 | 17,407,131,731 | 0.179240093952 |
| −1 | 9,246,927,184 | 17,407,131,732 | 0.173633356993 |
| +3 | 9,246,927,188 | 17,407,131,736 | 0.079334861369 |

其它权重为零。以 \(u_{ij}=(\sqrt{\lambda},\sqrt{1-\lambda}\,\overline{z_{ij}})^T\) 定义单位向量，则
\[
\frac{K_i}{\operatorname{Tr}K_i}=\sum_j w_j u_{ij}u_{ij}^\dagger .
\]
对角密度完全相同，两个相干项只因实际零点间距及素数对而不同。相位式没有可调相位。按最高平方质量归一时，\(\operatorname{Tr}K_i\) 分别约为 \(1.062043388278\) 和 \(1.224511874417\)，由谱归一确定。其确切归一可由 \(K_{qq}=\sqrt{(1/2500)/(\det(S^\dagger S)\,r(1-|C|^2))}\) 恢复。它给出所需行列式。由截面根的核与该共同权重核同对角比、同相干项、同正行列式，两个核逐项相等，所以归一质量差比严格为 \(1/2500\)。

直接用共同权重组装 \(SKS^\dagger\)，再通过谱投影和有向三边积回读的结果如下。两个 \(J\) 都严格为正。证书另给两套九项模平方、谱和源强。

| 锚 | \(C\)（约） | \(\theta_{12}\) | \(\theta_{23}\) | \(\theta_{13}\) | \(\delta\) | \(J\) |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 第一 | \(-0.153400596253-0.741190144934i\) | 0.226292628415 | 0.042359 | 0.003835341901 | 1.1296827865 | \(3.2082307651\times10^{-5}\) |
| 第二 | \(-0.471726747656-0.619165608585i\) | 0.226243560542 | 0.043141 | 0.003826546505 | 1.1609939378 | \(3.3057383706\times10^{-5}\) |

## 证据来源与复算

冻结 RH 提供非平凡零点的临界线位置。所选实际编号及二进高度区间的有限证据来自两处全临界带计重。源矩阵、CKM 盒、质量差比和相位规则是物理模型输入。按照 OMEGA MATH 的证据边界，共同密度与窗口的结论取决于这些输入。原共同作用能否导出素数对、密度、编号权重及 Wilson 真空选择，仍是开放问题。609 真空的 \(K/\operatorname{Tr}K\) 反代属于另一项动力学检验。[冻结 RH][rh] · [OMEGA MATH 的证据边界][omega] · [有限零点证书][zeros]

在复算目录使用 Python 3.12 和 python-flint 0.9.0。JSON 的普通区间端点均除以 \(10^{18}\)，夹根区间用明确有理数，带 dyadic 标记的界用 \([m,e]\) 表示 \(m2^e\)。

~~~sh
python3 -B ch39-adjacent-zero-coherent-kernel.py > adjacent-recomputed.json
cmp ch39-adjacent-zero-coherent-kernel.json adjacent-recomputed.json
python3 -B ch39-shared-strength-ckm.py > shared-strength-recomputed.json
cmp ch39-shared-strength-ckm.json shared-strength-recomputed.json
~~~

[Arb 复算](ch39-shared-strength-ckm.py) · [有向证书](ch39-shared-strength-ckm.json) · [研究图谱](../README.md#统一问题研究图谱) · [下载复算包](../ch39-omega-math-replay.zip)

[prior]: https://github.com/the-omega-institute/trureturing-experiments/blob/992176047c030219f220f176e0bac08d75fecb5b/experiments/ch39-omega-research/replay/ch39-common-offset-ckm.md
[phase]: ch39-natural-two-source-cp-phase.md
[integer]: ch39-natural-integer-coherent-kernel.md
[zeros]: ch39-adjacent-zero-coherent-kernel.md
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/2402fc09e93ec21c87524cf612d4c2296c403411/books/omega-math/en/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
