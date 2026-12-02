# 实际零点 CKM 的家族三重性破缺下限

第 \(8{,}533{,}062{,}591\) 枚实际正 ζ 零点的双素数钟构造在中央输入精确复现 CKM。随后发表的证书把存在性扩展到完整的 1 TeV 输入盒，允许逐点重选六个严格正振幅。在同一上型非简并质量基中，要求家族 \(\mathbb Z_3\) 精确保留上型质量平方，会迫使任意非标量生成元在下型至少产生 \(0.006392840324406\,\Delta\) 的算子范数破缺。这里 \(\Delta=m_b^2-m_d^2>0\)。整个盒内最小者都隔离 \(u\) 行。到最近的精确对称下型 Hermitian 矩阵的距离也由隔离 \(u\) 取得，中央值为 \(0.003770908446713\ldots\,\Delta\)。[中央实际零点证书][central] · [全盒实现与参考输入][box]

## 算子范数和保持字符的近似

设 \(G=V\operatorname{diag}(0,\rho,1)V^\dagger\)、\(Q=\operatorname{diag}(\omega^{a_u},\omega^{a_c},\omega^{a_t})\)，其中 \(\omega=e^{2\pi i/3}\)。记 \(B_Q=QGQ^\dagger-G\) 和 \(d_Q=\inf_{H_0=H_0^\dagger,\,[Q,H_0]=0}\|G-H_0\|_{\rm op}\)。上型质量平方非简并，所以它的三个特征线必须分别被 \(Q\) 保持。构造给出物理字符基中的 \(RGR^\dagger\)，其中 \(R\) 是行重相位。\(R\) 与 \(Q\) 对易，两种读数都保留。还原 \(H_d=m_d^2 I+\Delta RGR^\dagger\) 时，两种读数乘 \(\Delta\)。

- 三个标量 \(Q\) 的两个读数均为零。
- \(18\) 个两同一异的 \(Q\) 按孤立行 \(k=u,c,t\) 分为三类，每类六个。记 \(v=(G_{jk})_{j\ne k}\)，则 \(B_Q\) 只含孤立行列到其余两行列的块，非零特征值为 \(\pm\sqrt3\|v\|_2\)。对任意相容的 \(H_0\)，\((G-H_0)e_k\) 在另两轴上的投影就是 \(v\)，给出 \(d_Q\ge\|v\|_2\)。从 \(G\) 删掉跨字符块取得等号。因此
  \[
  \|B_Q\|_{\rm op}=\sqrt{3\,\mathrm{Var}_k},\qquad d_Q=\sqrt{\mathrm{Var}_k},\qquad
  \mathrm{Var}_k=\sum_{i<j}p_i p_j(\lambda_i-\lambda_j)^2 ,
  \]
  其中 \(p_i=|V_{ki}|^2\)，\(\lambda=(0,\rho,1)\)。这是 \((G^2)_{kk}-G_{kk}^2=\sum_{j\ne k}|G_{kj}|^2\) 的非负展开。
- 六个全异 \(Q\) 给出同一范数。循环边上的相位差因子全为 \(\omega-1\)，或全为 \(\omega^2-1\)，其立方分别为 \(+3\sqrt3\,i\) 和 \(-3\sqrt3\,i\)。零对角 Hermitian 矩阵 \(B_Q\) 的特征多项式为 \(x^3-Sx-\det B_Q\)，其中
  \[
  S=3\sum_{i<j}|G_{ij}|^2,\qquad
  |\det B_Q|=6\sqrt3\,|\operatorname{Im}(G_{uc}G_{ct}G_{tu})|.
  \]
  因此范数是 \(x^3-Sx-|\det B_Q|=0\) 在 \(x\ge\sqrt S\) 的根，也至少为 \(\sqrt{3}\max_{i<j}|G_{ij}|\)。此时 \(H_0\) 必为对角矩阵。其误差范数至少为任何一列的非对角二范数，至多为 \(G\) 去掉对角后的最大绝对行和。

若另加 \(\det Q=1\)，两同一异的指数和模三为非零，只有全异类提供非标量阶三生成元。因此行列式一子群的全盒直接破缺下界提升为 \(0.073458359015\,\Delta\)。这项附加条件和前面的全部 \(U(3)\) 阶三作用是两个具体的可检验假设。

## 完整参数盒及可复算证书

采用 PDG 角度约定。闭盒以弧度计，取
\[
[0.22622,0.22786]\times[0.04233,0.04317]\times[0.00369,0.00385]
\times[1.116,1.162]\times[0.000396,0.000404]
\]
对应 \((\theta_{12},\theta_{23},\theta_{13},\delta,\rho)\)。中央点为 \((0.22704,0.04275,0.00377,1.139,1/2500)\)。全盒直接用 192 位 Arb 向外舍入，\(\rho\) 沿用模型设定的独立输入。表中物理单位由 \(\Delta\) 还原。

| 非标量 \(Q\) | \(\|B_Q\|_{\rm op}\) 全盒外包 | 中央 \(\|B_Q\|_{\rm op}\) 约值 | \(d_Q\) 全盒外包 |
| --- | --- | --- | --- |
| 隔离 \(u\) | [0.006249879435, 0.006787934181] | 0.006531405020398 | [0.003608369570, 0.003919015635] |
| 隔离 \(c\) | [0.073164090863, 0.074681077735] | 0.073926539494153 | [0.042241307557, 0.043117140304] |
| 隔离 \(t\) | [0.073344391654, 0.075059727883] | 0.074212665630114 | [0.042345404275, 0.043335754076] |
| 全异 | [0.073458359015, 0.074976960764] | 0.074225676473172 | [0.042345404270, 0.047012854829] |

隔离 \(u\) 的锐极值也可在闭盒上确定。令 \(a=\sin^2\theta_{12}\)、\(b=\sin^2\theta_{13}\)，则
\[
\mathrm{Var}_u=(1-b)a(1-a)\rho^2+b(1-b)(1-\rho a)^2 .
\]
三个偏导在整盒均严格为正，由有向算术直接验证，且 \(u\) 行读数不依赖 \(\theta_{23}\) 和 \(\delta\)。因此极值在 \((\theta_{12},\theta_{13},\rho)\) 同取下端点或同取上端点时达到。最小破缺的盒下端约 \(0.006392840324406\)，盒上端约 \(0.006669969877705\)，两个端点各包在相邻的 \(10^{-15}\) 网格点之间。最小距离相应端点约为 \(0.003690908082182\) 和 \(0.003850908904380\)。全异时令 \(r=\sqrt S\)、\(d=|\det B_Q|\)，则 \(r\le x\le r+d/(2S)\)，并可将有向界代入 \(x=r+d/(x(x+r))\) 交替收紧。

用 Python 3.12 和 python-flint 0.9.0 运行以下命令。程序输出向外舍入的 JSON，并核对正偏导、宽盒阈值和各字符类之间的严格间隔。[复算程序](ch39-ckm-family-triality-distance.py)

~~~sh
python3 -B ch39-ckm-family-triality-distance.py
~~~

## 与质子选择定则共存的条件

上面的破缺量检验的是**左手家族分级**。例如，若要求十九态坐标 \(C_3\) 的三个不同字符原封不动地作用在轻家族上，则要支付全异行的有限下型破缺。十九点坐标循环确有一个固定点和六条三循环。609 模型的汇平移商 \(C_{28}\) 和原汇仿射群 \(\operatorname{AGL}(1,29)\) 的阶为 \(28\) 与 \(812\)。两阶与三互素，所以这两个群均无三阶子群或三阶商，其线性角色也不会给出非平凡的三阶相位。[十九点坐标循环][shell] · [609 模型的平移商和角色][routed]

家族普适的重子三重性可以在同一 \(G\) 上严格成立。使用第九章的单 Higgs 左手 Weyl 约定，取 \(X=2Y-B\pmod3\)。按 \((q,u^c,d^c,\ell,e^c,H)\) 排列，荷为 \((0,-1,1,-1,2,1)\)。所有代间 \(qHu^c\)、\(qH^\dagger d^c\) 和 \((\ell H)^2\) 都中性，所以与上述非简并上型及整个 CKM 盒相容。组合常数超荷转动可保持 Higgs 真空。对超荷为零的色单态局域算符，\(X=-\Delta B\pmod3\)，从而在这个精确对称假设下禁止 \(\Delta B=1\)，例如 \(qqq\ell\)。单独给轻家族指定标量 \(Q\) 只确定该物种在家族指标上的相位。确切选择定则取决于各物种荷和真空对称性。统一作用仍须为这个实际零点给出轻场及紫外媒介的完整荷、混合和顶角，并由此决定独立的 \(c_6\)。[第九章的精确重子三重性][triality] · [紫外背景与辅助源][uv] · [第 39 章统一问题][ch39]

冻结 RH 的声明给出本文引用的全局临界线结论。已有有限计数、Hardy 符号和 Arb 包围确定指定实际零点与钟相位。六个振幅和输入盒属于有效物理模型。本页的矩阵证书在固定非简并上型基中量化的是下型质量平方扰动，质子寿命计算还需要紫外系数和物理衰变矩阵元。[OMEGA MATH 的证据边界][omega] · [冻结 RH][rh]

[central]: https://github.com/the-omega-institute/trureturing-experiments/blob/146a94c865c4976f48228af7f29e95b347d55c03/experiments/ch39-omega-research/replay/ch39-independent-prime-clock-ckm.md
[box]: https://github.com/the-omega-institute/trureturing-experiments/blob/5408b6505e52cedf6ddb60f9a2d3c85d2a0881bf/experiments/ch39-omega-research/replay/ch39-positive-prime-ckm-box.md
[shell]: https://github.com/the-omega-institute/trureturing-books/blob/a29264eed917ff2a43081af3bb1340dfb02caaa2/books/omega-unification/en/ch01-behrend-shell-and-frequencies.md#def-ou-ch01-behrend-shell
[routed]: https://github.com/the-omega-institute/trureturing-experiments/blob/5408b6505e52cedf6ddb60f9a2d3c85d2a0881bf/experiments/ch39-omega-research/replay/ch39-routed-translation-quotient.md
[triality]: https://github.com/the-omega-institute/trureturing-books/blob/a29264eed917ff2a43081af3bb1340dfb02caaa2/books/omega-unification/en/ch09-proton-stability-and-baryon-triality.md#sec-ch09-triality-uv
[uv]: https://github.com/the-omega-institute/trureturing-books/blob/a29264eed917ff2a43081af3bb1340dfb02caaa2/books/omega-unification/en/ch09-proton-stability-and-baryon-triality.md#sec-ou-ch09-nonliftable-b3-and-character-fork
[ch39]: https://github.com/the-omega-institute/trureturing-books/blob/a29264eed917ff2a43081af3bb1340dfb02caaa2/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/a29264eed917ff2a43081af3bb1340dfb02caaa2/books/omega-math/en/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
