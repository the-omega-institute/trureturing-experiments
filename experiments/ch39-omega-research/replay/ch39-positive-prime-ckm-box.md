# 同一实际双素数钟重构全盒 CKM 的六个正振幅

固定实际正零点编号 \(n=8{,}533{,}062{,}591\)、素数顺序 \((2,3)\) 和字符指数 \(e=(0,1,2)\)。对下列闭五维盒中的**每一组**输入，都存在相应的两列逐行严格正振幅 \(A,B\)，使模型在行重相位意义下精确匹配完整 CKM 和指定的下型质量平方差比。每组输入可重选六个振幅。四个角按弧度计，取 1 TeV 边际参考区间的直积，\(\rho\) 是独立给定的模型输入。[原 1 TeV 输入与 CKM 约定][reference] · [中央反演和固定振幅留出][central] · [中央矩阵逐项复核][central-check]

| 参数 | 闭区间 |
| --- | --- |
| \(\theta_{12}\) | [0.22622, 0.22786] |
| \(\theta_{23}\) | [0.04233, 0.04317] |
| \(\theta_{13}\) | [0.00369, 0.00385] |
| \(\delta\) | [1.116, 1.162] |
| \(\rho\) | [0.000396, 0.000404] |

## 从两条相位方程重构矩阵

设 \(p=(\theta_{12},\theta_{23},\theta_{13},\delta,\rho)\)，\(F=(x,y)=(\sqrt\rho\,V_{:s},V_{:b})\)，\(V\) 为标准 PDG 参数化。按 \(u,c,t\) 排列共同字符轴与非简并的上型质量轴。由实际零点高度 \(\gamma\) 固定 \(\eta=\exp(i\gamma\log(3/2))\)。使用中央证书同一酉列变换
\[
(a,b)=\frac{(x-\bar z y,\ y+zx)}{\sqrt{1+|z|^2}},
\qquad
q_j=(y_j+zx_j)(\bar x_j-z\bar y_j).
\]
对 \(i=1,2\)，记 \(C_i=q_i\bar q_0\bar\eta^i\)，\(f=(\operatorname{Im}C_1,\operatorname{Im}C_2)\)。若 \(f=0\)、\(\operatorname{Re}C_i>0\) 且所有 \(A_j=|a_j|, B_j=|b_j|\) 皆正，则 \(r_i=a_i/A_i\) 给出单位行相位，\(\beta=b_0/(r_0B_0)\) 给出单位列相位，并有 \(b_i=\beta r_i B_i\eta^i\)。因此移除共同的素数 2 行钟及行重相位后，两列的 Gram 和等价于
\[
aa^\dagger+bb^\dagger=FF^\dagger=V\operatorname{diag}(0,\rho,1)V^\dagger .
\]
这保留全部 CKM 模及有号 CP。两个相位通道的严格正号选定正确的相位支。

## 32 个闭格的区间证书

四角和 \(\rho\) 分别用各自的精确有理中点二分。五轴端点全包含在 32 个交叠于边界的闭格中。逐格取有理输入中心 \(p_0\)，从 \(0.00274262366-0.13374397195i\) 出发做五步点 Newton，得到精确二进坐标中心 \(m\)。取点矩阵 \(R\) 为中心雅可比逆的 Arb 中点，并检查 \(\det R\ne0\)。复根矩形 \(X\) 的实部、虚部半宽固定为 \(0.005,0.017\)。

对输入闭格 \(P\)，用区间偏导界住均值形式的 \(R(f(m,p)-f(m,p_0))\)，先逐轴乘 \(R\)，再乘 \(P_j-p_{0j}\) 并求和。这样区间包含两个分量中的抵消。\(D_zf\) 用原 \(q_i\) 多项式的实二维雅可比，在 \(X\times P\) 上取区间。固定真实 \(\eta\) 的同一个严格外包同时用于各格、中心和偏导。向外舍入的 Krawczyk 像为
\[
K=m-Rf(m,p_0)
 -\sum_{j=1}^5 [R\partial_{p_j} f(m,P)](P_j-p_{0j})
 + (I-R[D_z f(X,P)])(X-m).
\]
对每个固定 \(p\in P\)，映射 \(z\mapsto z-Rf(z,p)\) 把 \(X\) 映入 \(K\subset\operatorname{int}X\)，并在 \(X\) 上是压缩。故每个输入在该格的 \(X\) 内有一根，且该根在 \(K\) 内。这个逐格结论覆盖整个闭盒。它只给出各局部矩形内的唯一性。角点样本未参与区间判定。

| 对全部闭格取界 | 向外舍入的证书 |
| --- | --- |
| \(\max\sup|K-m|/(X\text{ 的半宽})\)，逐坐标 | (0.730061432347, 0.794334206731) |
| \(\lVert I-R[D_z f]\rVert_\infty\) 上界 | 0.307336533359 |
| \(\Re z\) 外包 | [−0.002112497570, 0.008554185702] |
| \(\Im z\) 外包 | [−0.156455374854, −0.112278991825] |
| \((\Re C_1,\Re C_2)\) 下界 | (0.000000013785, 0.000001816942) |
| \((A_u,A_c,A_t)\) 下界 | (0.003859757547, 0.019509568344, 0.109626504126) |
| \((B_u,B_c,B_t)\) 下界 | (0.004075596996, 0.041899063333, 0.987022475339) |

复算在 \(P\times K\) 上直接检验两个通道的实部和六个振幅。用 Python 3.12 和 python-flint 0.9.0，以 192 位单线程 Arb 复算。程序按输入轴及格号生成上述有理剖分和中心，并打印合并后的外包和下界。[复算程序][code] · [下载包][archive]

~~~sh
python3 -B ch39-positive-prime-ckm-box.py
~~~

## 有限算术证书与模型范围

复算读取原 \(2^{44}\) 分母的端点，复核全临界带计重累计值 \((8{,}533{,}062{,}590,8{,}533{,}062{,}591)\)。48 次严格保号二分后 Hardy \(Z\) 异号 \((-1,+1)\)，因此隔离了唯一简单临界线零点。相对钟约为 \(0.19823917309452+0.98015367685420i\)。冻结 RH 提供全体非平凡零点的临界线结论。此处单个实际编号和相位由上述有限计数、符号和区间算术确定。固定该编号的原光滑联络、自旋 \(0011\)、原五塔和两档 168 个复标量，独立规范流证书采用 \(\log(\mu/(1\,\mathrm{TeV}))=26.6508\)，在顶输入带 \([0.8573,0.8659]\) 给出逆耦合极差 \(<0.000360069\)。[原逐号规范流和端点][zeros] · [《OMEGA MATH》的 RH 证据边界][omega] · [冻结 RH 声明][rh]

整体质量标尺由 \(\Delta_b=m_b^2-m_d^2>0\) 给定。还原下型质量平方矩阵时，将归一矩阵乘 \(\Delta_b\) 并加 \(m_d^2I\)，振幅相应乘 \(\sqrt{\Delta_b}\)。同一编号、同一相位和同一组固定归一振幅决定唯一谱差比 \((m_s^2-m_d^2)/\Delta_b\)。共同乘尺度或加基线都不改这个比值，所以固定振幅无法覆盖独立变化的 \(\rho\) 轴。已公开的留出检验还量化了中央振幅冻结后跨编号失配的幅度。[固定振幅留出][central]

这项模型内存在性使用指定的两个有效秩一投影、共同字符基、谱幅重选和外给质量标尺。统一问题仍须从共同作用和同一真空导出 Yukawa 顶角与六个振幅，联立绝对质量、精确规范匹配及质子衰变系数。[统一问题第三问][book]

[archive]: ../ch39-omega-math-replay.zip
[book]: https://github.com/the-omega-institute/trureturing-books/blob/f2ffbdbc34f6d73c3bc462e7770632d463fc364f/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#L99
[central]: ch39-frozen-prime-amplitude-holdouts.md
[central-check]: ch39-independent-prime-clock-ckm.md
[code]: ch39-positive-prime-ckm-box.py
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[reference]: https://github.com/the-omega-institute/trureturing-experiments/blob/ee6bce472c9cbc3b2944b824da1eb8df24a9e0b1/experiments/ch39-omega-research/replay/ch39-three-character-prime-clock-cp.md
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[zeros]: ch39-three-scale-reflected-zero-pairs.md
