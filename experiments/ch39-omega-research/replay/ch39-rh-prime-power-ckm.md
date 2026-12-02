# 临界线素数幂的自然振幅无法复现 1 TeV CKM

原双素数模型在第 8,533,062,591 枚实际正零点上，允许逐输入重选六个正振幅，能够复现整张 CKM。若用同一零点的 Dirichlet 素数幂模长指定振幅，素数 2、3 的连续三幂使任意两行的对角比至多为 9，目标比严格大于 28165.834。允许等步跳幂时，相邻对角比先迫使两素数只能试步长 6，同一对角序列的递推又排除 6。进一步，首尾非对角模排除任意有限素数支持和任意等步长。三个结论都覆盖任意实际非平凡零点，也覆盖任意形式的源相位，只要每个源的三个模长满足同一几何轮廓。[同编号六振幅全盒正例][positive] · [独立的共同轮廓排除][common]

## 模型与基线

取实际非平凡零点 \(s=1/2+i\gamma\)。由冻结 RH 得到实部，由 \(p^{-ks}=p^{-k/2}e^{-ik\gamma\log p}\) 得到 \(|p^{-ks}|^2=p^{-k}\)。对正幂，\(\Lambda(p^k)=\log p\)，这一常数及起始幂的模长可吸收进每个源各自的正权 \(w_p\)。按幂次 \(k_{0,p}+jL\) 排列三行，\(L\) 是共同正整数，\(j=0,1,2\)。共同正幂起点是此式的特例。定义 \(z_p=e^{-i\gamma\log p}\)。去掉每列整体相位后，源向量是 \(\sqrt{w_p}(1,p^{-L/2}z_p^L,p^{-L}z_p^{2L})\)。以正的相反符号定义钟时，需同时按该约定取共轭。跳幂时相位必须同取 \(z_p^L\)，两素数相对钟也同取其 \(L\) 次幂。允许整体相位和共同的行重相位。[冻结 RH 声明][rh] · [《OMEGA MATH》的 RH 证据边界][omega]

令 \(H=d_0I+\Delta B\)，其中 \(B\) 是正权秩一 Gram 和，\(\Delta=\lambda_b-\lambda_d>0\)，\(\lambda_i\) 为下型质量平方。固定上型质量基，PDG 矩阵给出 \(G=V\operatorname{diag}(0,\rho,1)V^\dagger\)，\(\rho=(\lambda_s-\lambda_d)/\Delta\)。目标为 \(B=G+\beta I\)，允许行重相位，\(\beta=(\lambda_d-d_0)/\Delta\)。

- 至多两个源时，\(B\) 的秩至多二。正半定性和目标非简并性迫使 \(\beta=0\) 且 \(d_0=\lambda_d\)。一个源无法给出两个正谱差。
- 任意多个源时，若规定 \(d_0=\lambda_d\)，仍用 \(\beta=0\)。若允许满秩并规定物理基线 \(d_0\ge0\)，则 \(0\le\beta\le\lambda_d/\Delta\)。在表 2 的 Yukawa 边际盒，取同一正质量归一化，严格外包为
  \[
  \frac{\lambda_d}{\Delta}\le
  \frac{(0.0000137)^2}{(0.01392)^2-(0.0000137)^2}
   =\frac{18769}{19376621231}<\frac{9687}{10^{10}}.
  \]
  表 2 自身的 \(\rho\) 区间是 \([7003731/19880981231,7326411/19376622311]\)。它来自 \(y_d\in[0.0000133,0.0000137]\)、\(y_s\in[0.000265,0.000271]\)、\(y_b\in[0.01392,0.01410]\)。校准盒 \(\rho\in[0.000396,0.000404]\) 独立给定。对该校准盒使用上述基线上界须独立施加这一条件。仅凭校准盒的 \(\rho\) 无法推出 \(\beta\) 上界。[1 TeV 表 2][table] · [独立五维校准盒][positive]

## 对角比给出的有限素数门槛

模型对角为 \(m_j=\sum_p w_p p^{-Lj}\)，三个对角严格递减。原参考盒严格满足 \(G_{tt}>G_{cc}>G_{uu}>0\)。统一加 \(\beta\) 保持排序，因此在六种行排列中，只有按幂次递增取 \((t,c,u)\) 才可能。固定正向 \((u,c,t)\) 的既有模型在排序这一步已经失败。

每个 \(m_j/m_{j+1}\) 是 \(p^L\) 的正加权平均。因此，所有素数 \(p\le P\) 时，两个相邻比均至多 \(P^L\)，首尾比至多 \(P^{2L}\)。素数 2、3 且 \(L=1\) 时，首尾比至多 9，与高度及初始幂无关。

下表给出严格有理外包。\(A=(G_{tt}+\beta)/(G_{cc}+\beta)\)，\(C=(G_{cc}+\beta)/(G_{uu}+\beta)\)。在整个四角盒 \([0.22622,0.22786]\times[0.04233,0.04317]\times[0.00369,0.00385]\times[1.116,1.162]\) 上取界。十进制端点均为有理数。

| 输入与基线 | 首尾比 | \(A\) | \(C\) | 连续幂最大素数至少 |
| --- | ---: | ---: | ---: | ---: |
| 校准 \(\rho\)，\(\beta=0\) | (28165.834, 29763.246) | (444.510, 460.888) | (61.116, 66.953) | 449 |
| 校准 \(\rho\)，独立施加表 2 的 \(\beta\) 上界 | (27416.463, 29763.246) | (444.319, 460.888) | (59.517, 66.953) | 449 |
| 表 2 的 \(\rho\) 与 \(\beta\) 上界 | (28448.982, 31851.992) | (449.228, 469.871) | (60.578, 70.868) | 457 |

第一行首尾比的平方根严格大于 167.8。相邻比给出的素数门槛强于仅用首尾比的平方根。正权三矩由 Cauchy–Schwarz 满足 \(m_1^2\le m_0m_2\)，即 \(A\ge C\)。参考盒满足这个方向。

对素数 2、3，\(A>444>3^5=243\) 迫使 \(L\ge6\)，而 \(C<71<2^7=128\) 迫使 \(L\le6\)。在 \(L=6\)，两节点 \(x=1/64,y=1/729\) 给出 \(m_2=(x+y)m_1-xy m_0\)，故
\[
\frac{m_2}{m_1}=\frac{793-A}{46656}<\frac{349}{46656}<\frac1{133}.
\]
这要求 \(C>133\)，与 \(C<71\) 冲突。此递推也允许只有两个节点之一有正权。

## 首尾非对角模排除任意素数支持

每个源的首尾振幅乘积等于中间振幅平方。用实际相位，去掉允许的整体行重相位因子后，
\[
B_{02}=\sum_p w_p p^{-L}\overline{z_p}^{\,2L},
\qquad |B_{02}|\le\sum_p w_p p^{-L}=B_{11}.
\]
三角不等式甚至允许每个源的首尾相位独立。共同基线只移动对角，于是观测必要条件为 \(|G_{tu}|\le G_{cc}+\beta\)。对校准盒，即使施加表 2 上界后让 \(\beta\) 自由变化，也有
\[
|G_{tu}|>\frac{368260}{10^8},\qquad
G_{cc}+\beta<\frac{224642}{10^8}.
\]
表 2 的质量比盒及其基线上界给出下界 \(368286/10^8\) 和上界 \(222187/10^8\)。两组差均严格大于 \(0.0014\)。因此任意等步长 \(L\)、有限个素数、起始幂及其正源权均无法拟合。若满秩但不约束基线，校准盒仍要求 \(\beta>|G_{tu}|_{\rm lower}-(G_{cc})_{\rm upper}>0.00143715\)，与表 2 的非负基线相差三个数量级以上。

## 精确重放与适用范围

在复算目录执行 `python3 -B ch39-rh-prime-power-ckm.py`。程序只用 Python 标准库有理数，不用浮点舍入。正弦单调增加，余弦单调减少。所有输入角在 \((0,6/5)\) 内，首个非恒定项起的泰勒余项由交错上下部分和包住。对角按 \(G_{ii}=\rho|V_{is}|^2+|V_{ib}|^2\) 逐项作有理区间积。首尾模用逆三角界 \(|G_{ut}|\ge |V_{ub}V_{tb}|-\rho|V_{us}V_{ts}|\)。比值随 \(\beta\) 增大向 1 递减。程序核对排序、三组严格界、首个可达素数门槛和两节点递推。普通和优化模式给出相同标准输出。[有理证书][code] · [下载包][archive] · [PDG 参数化][pdg]

本页把 Dirichlet 单项解释为不相干味耦合的独立秩一源。冻结 RH 只用来取得临界线实部。第 8,533,062,591 枚的真实高度和相对相位由已公开的有限计数与 Hardy 异号证书给出。对照一是该相位下独立振幅的全盒存在性。对照二是共用一个不等振幅轮廓时相邻归一相关模相等的独立排除。这里的几何轮廓随素数变化，首尾模约束直接来自等步长。适用范围是这个正 Gram 模型。完整显式公式含相干和、零点项及平滑项。非等步幂、跨源相干项、共同作用选定的 Yukawa 顶角和半周 Wilson 真空仍需各自的动力学输入与检验。[同编号有限相位与六振幅对照][actual] · [共同轮廓排除][common] · [显式公式与证据边界][omega] · [统一问题研究图谱](../README.md#统一问题研究图谱)

[actual]: https://github.com/the-omega-institute/trureturing-experiments/blob/146a94c865c4976f48228af7f29e95b347d55c03/experiments/ch39-omega-research/replay/ch39-independent-prime-clock-ckm.md
[archive]: ../ch39-omega-math-replay.zip
[code]: ch39-rh-prime-power-ckm.py
[common]: https://github.com/the-omega-institute/trureturing-experiments/blob/a7427e61d8b64069f921b8165cbd7aaa4b6ea859/experiments/ch39-omega-research/replay/ch39-common-amplitude-prime-clock.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/2402fc09e93ec21c87524cf612d4c2296c403411/books/omega-math/en/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[pdg]: https://pdg.lbl.gov/2024/reviews/rpp2024-rev-ckm-matrix.pdf#page=1
[positive]: https://github.com/the-omega-institute/trureturing-experiments/blob/5408b6505e52cedf6ddb60f9a2d3c85d2a0881bf/experiments/ch39-omega-research/replay/ch39-positive-prime-ckm-box.md
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[table]: https://arxiv.org/pdf/2510.01312v2#page=14
