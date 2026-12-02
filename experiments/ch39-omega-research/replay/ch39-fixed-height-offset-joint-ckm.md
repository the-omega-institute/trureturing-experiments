# 固定物理高度偏移的双素数味读数

取原第 9,246,927,185 与第 17,407,131,733 枚正零点的素数角色 (29,443)、(31,389)，保留 PDG 行序 (2,1,0)、两源平方强度比 \(x^2=1/24\)。同一组整数高度偏移和严格正的有理概率已经足以在两组原参考相位上通过完整 1 TeV CKM 盒及平方质量差比的 ±1% 窗。这个有限构造可以延伸到同一未来的真实零点编号，两套味读数同时达标具有严格正的计重自然下密度。[原共同强度与权重目标][prior]

## 固定参数与有限证书

概率的共同分母为 \(10^9\)。

| \(\tau\)（高度差） | 概率分子 |
| ---: | ---: |
| −3 | 64449648 |
| −1 | 249124510 |
| 0 | 81285619 |
| 2 | 89579388 |
| 4 | 515560835 |

两组频率 \(L_a=\log(q_a/p_a)\)，目标相干 \(C_a^*=\sum_j w_j e^{iL_a\tau_j}\)。先用公开的两个相干目标构造四维单形，再将权重舍入至上述共同分母。五个顶点 \((\cos L_1\tau_j,\sin L_1\tau_j,\cos L_2\tau_j,\sin L_2\tau_j)\) 的增广行列式约 0.840362，严格非零。舍入后的两个相干与原目标的复距离均严格小于 \(10^{-9}\)。

相位 \(v_a=\{L_a\gamma/(2\pi)\}\) 用周数表示。固定中心分别为 0.935276843575203370 与 0.981410922658814822，各取闭半宽 \(10^{-6}\) 周，原已编号的参考相位均在相应盒的严格内部。证书从公开有向二进高度区间重新计算参考相位。

对新锚 \(\gamma_n\)，令 \(k_j(n)\) 为使 \(|\gamma_k-(\gamma_n+\tau_j)|\) 最小的正零点编号，平局取较小编号。计重排列允许同高重复，其相位相同。定义
\[
 C_a(n)=\sum_j w_j e^{i L_a(\gamma_{k_j(n)}-\gamma_n)},\qquad
 S_a=(\alpha_a^{j},\beta_a^{j})_{j=2,1,0},
 \quad \alpha_a=p_a^{-1/2-i\gamma_n},\quad
 \beta_a=q_a^{-1/2-i\gamma_n}.
\]
两源矩阵与味模型为
\[
 K_a=\begin{pmatrix}1/24 & C_a(n)/\sqrt{24}\\
 \overline{C_a(n)}/\sqrt{24} & 1\end{pmatrix},
 \qquad H_a=S_aK_aS_a^\dagger .
\]
公共相位 \(e^{-i\gamma_n\log p_a}\) 只在三行上引入对角酉变换。因此计算可以使用 \(\alpha_a=1/\sqrt{p_a}\) 与 \(\beta_a=e^{-2\pi i v_a}/\sqrt{q_a}\)。

**给定高度的充分条件。** 两个锚相位都在上述认证盒中。每个目标高度 \(\gamma_n+\tau_j\) 都由两枚连续实际计重零点夹住（相等亦可），间距至多 \(g=10^{-5}\)。也可以直接给出距离每个目标不超过 \(g/2\) 的一个实际零点。目标落在完整覆盖的局部计重零点表中时，可用有向高度端点及两端计数复核这些条件。由于最近采样，\(\tau=0\) 的误差恰为零，且
\[
 |C_a(n)-C_a^*|\le (1-w_0)L_a g/2 .
\]
这里 \(w_0=81285619/10^9\) 是零偏移的概率。该两个误差上界分别小于 \(1.253\times10^{-5}\)、\(1.163\times10^{-5}\)。证书将误差的实、虚部各自独立包围，因此覆盖全部可能的最近零点选择。

令 \(0<\ell<h\) 是 \(H_a\) 的两个正特征值。用 Cauchy–Binet 计算 \(\ell h=\det K_a\det(S_a^\dagger S_a)\)，再由迹计算 \(h\) 和 \(\ell\)。归一轻列模平方与 \((1,|\alpha_a+\beta_a|^2,|\alpha_a\beta_a|^2)\) 成正比。由三个谱投影对角项及有号 Jarlskog 不变量回读 PDG 四角，最后直接计算 \(\rho=\ell/h\)。这一步使用固定核，允许特征值比随实际相位变动。

以下为完整相位及最近零点误差盒上的向外展示区间。四角为弧度。

| 读数 | (29,443) | (31,389) | 通过窗 |
| --- | --- | --- | --- |
| \(\theta_{12}\) | [0.226292487, 0.226292770] | [0.226243510, 0.226243611] | [0.22622,0.22786] |
| \(\theta_{23}\) | [0.042357592,0.042360408] | [0.043139662,0.043142338] | [0.04233,0.04317] |
| \(\theta_{13}\) | [0.003835048,0.003835636] | [0.003826227,0.003826866] | [0.00369,0.00385] |
| \(\delta\) | [1.127805862,1.131560764] | [1.160208661,1.161780002] | [1.116,1.162] |
| \(\rho\) | [0.000399973910,0.000400026093] | [0.000399969403,0.000400030602] | [0.000396,0.000404] |

每个区间严格内含。两个有号 \(J\) 都严格为正。JSON 给出各项左右余量的有向下界（分母 \(10^{18}\)）。理想值在各自原参考相位上的回读也单独核对。这里的有限认证以公开原二进高度护栏为输入，本次程序检查文件摘要和相位重算。[原计重零点护栏][anchors] · [代码][code] · [有向数据][json]

![五个偏移的相干点及完整容差内的区间](ch39-fixed-height-offset-joint-ckm.svg)

## 同一新锚的渐近结论

冻结 RH 定理 `D5.S3.Zeros.GRH.riemannHypothesis` 给出全体非平凡零点的临界线定位。Littlewood 的 RH 蕴含式 \(S(T)=O(\log T/\log\log T)\) 与 Riemann–von Mangoldt 公式给足够高处连续零点最大间距 \(O(1/\log\log T)\)。具体地，取 \(H=C/\log\log T\)，选 \(C\) 足以压过 \(S(T+H)-S(T)\) 的绝对界，则 \(N(T+H)-N(T)>0\)。由此所有固定偏移的最近距离最终不超过 \(g/2\)。这里引用的是间距估计的文献证明，当前复算未数值化起算高度。[Littlewood 估计的现代版本][littlewood] · [冻结 RH][rh]

若 \(m_1L_1+m_2L_2=0\)，则 \((443/29)^{m_1}(389/31)^{m_2}=1\)。四个不同素因子的赋值迫使 \(m_1=m_2=0\)。因此固定高度偏移轨线在二维环面稠密。对实际计重零点，固定非零实频率 \(f\) 由 Landau 公式及冻结 RH 给
\[
 \sum_{0<\gamma\le T}e^{i f\gamma}=O_f(T),\qquad
 N(T)\sim T\log T/(2\pi).
\]
负频率取共轭。由 Weyl 判据，\((v_1,v_2)\) 的计重经验分布趋于二维 Haar。两个固定相位盒的乘积面积 \((2\times10^{-6})^2=4\times10^{-12}\)，边界为零测。最近距离条件最终成立，故两套同时通过的编号集合的自然下密度至少 \(4\times10^{-12}\)。按编号前缀截断同高重数块不影响极限，Riemann–von Mangoldt 计数跳跃为 \(O(\log T)\)。[固定频率 Landau 公式][landau]

加入原双钟频率 \(A=\theta_{724}-\theta_{244}\)、\(B=\theta_{724}-\theta_{804}\)，其中 \(\theta_j=\arccos(1-j/1734)\)。已有证书证明双钟整数频率分离，且 \(e^{iA},e^{iB}\) 属于代数数。如果
\[
 hA+kB+m_1L_1+m_2L_2=0,
\]
记 \(R=(443/29)^{m_1}(389/31)^{m_2}>0\)。若 \(R\ne1\)，则 \(e^{i(hA+kB)}=R^{-i}\) 由 Gelfond–Schneider 定理为超越数，与左端的代数性矛盾。若 \(R=1\)，素因子赋值给 \(m_1=m_2=0\)，原双钟分离再给 \(h=k=0\)。所以同一 Landau–Weyl 论证适用于四维环面。[原双钟分离][separation]

取已认证的首钟域 \([0.005,0.495]\cup[0.505,0.995]\)，差钟取两条正角段 \([2.235,2.236]\)、\([6.824,6.826]\) 纳周及其负反射。原固定角的完整规范流证书用顶初值 \(y\in[0.8573,0.8659]\) 的端点异号，给每个该域角对一个精确三规范交汇，允许 \(y,\mu\) 随编号选择。角域面积为 \(5.88\times10^{-12}\)。四维乘积盒的准确面积为
\[
 4\times10^{-12}\cdot5.88\times10^{-12}=2.352\times10^{-23}.
\]
这也是同一真实编号上两套味容差及上述精确规范交汇的自然下密度下界。有限格的规范部分沿用原充分细格条件。该论证没有给出首次实际命中编号。固定比例高度窗亦由两个前缀作差得到相同渐近比例。[原固定角精确规范交汇][gauge]

权重和偏移经构造选择，双源核、质量平方矩阵读法、物理容差与规范热流均为模型输入。已冻结 RH 与文献数论估计支持算术极限。有限证书只保证给定容差，精确质量差比、从同一微观作用推导权重和偏移、Wilson 真空、径向稳定性及其余原统一问题仍需要独立依据。

## 复算

在本目录或公开 ZIP 解包根运行 Python 3.12 与 python-flint 0.9.0。

~~~sh
python3 -B -O ch39-fixed-height-offset-joint-ckm.py | cmp - ch39-fixed-height-offset-joint-ckm.json
~~~

图使用相同 JSON 的有向区间与五个偏移相干点，由 `ch39-fixed-height-offset-joint-ckm-plot.py` 生成。图形坐标为展示用浮点，判定使用 Arb。

[prior]: https://github.com/the-omega-institute/trureturing-experiments/blob/73d301782c2a28cbf3cddaef8deb51a8be70ff73/experiments/ch39-omega-research/replay/ch39-shared-strength-ckm.md
[anchors]: https://github.com/the-omega-institute/trureturing-experiments/blob/73d301782c2a28cbf3cddaef8deb51a8be70ff73/experiments/ch39-omega-research/replay/ch39-adjacent-zero-coherent-kernel.json
[gauge]: https://github.com/the-omega-institute/trureturing-experiments/blob/09d295045b94a8d01b1042f1caa4a277a28944d9/experiments/ch39-omega-research/replay/ch39-fixed-angle-top-exact-gauge-density.md
[separation]: https://github.com/the-omega-institute/trureturing-experiments/blob/09d295045b94a8d01b1042f1caa4a277a28944d9/experiments/ch39-omega-research/replay/ch39-rh-reciprocal-log-dyadic-phase-boxes-fixed-scale.md
[landau]: https://github.com/the-omega-institute/trureturing-experiments/blob/09d295045b94a8d01b1042f1caa4a277a28944d9/experiments/ch39-omega-research/replay/ch39-landau-ordinate-density-correction.md
[littlewood]: https://arxiv.org/abs/1309.1526
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[code]: ch39-fixed-height-offset-joint-ckm.py
[json]: ch39-fixed-height-offset-joint-ckm.json
