# 素数 2、3 的共用跳幂无法复现 1 TeV CKM

两条不相干秩一源采用任何共用指数序列 \((k_0,k_0+a,k_0+a+b)\)，其中 \(a,b\) 为任意正整数。对所有高度、源相位和正源权，原 1 TeV 四角与校准 \(\rho\) 闭盒都无解。采用表 2 的三条下型 Yukawa 区间独立求出 \(\rho\) 后，排除仍成立。两套输入均由对角比筛去九对间距中的七对，余下两对分别因首尾非对角模过小和过大而排除。[原等步研究][previous] · [表 2][table] · [校准盒][positive]

## 对角比筛选

在 \(s=1/2+i\gamma\) 上，\(|p^{-s}|^2=1/p\)。冻结 RH 给出实际非平凡零点的实部。以下计算也适用于临界线上任意实高度。每一列的起始幂和整体相位可分别吸收进源权及列相位。设 \(B\) 为两条正权源向量的秩一外积和，\(H=d_0 I+\Delta B\)，\(\Delta=\lambda_b-\lambda_d>0\)。用 PDG 参数化计算 \(G=V\operatorname{diag}(0,\rho,1)V^\dagger\)，其中 \(\rho=(\lambda_s-\lambda_d)/\Delta\)。目标 \(B=G+\beta I\) 允许共同的行排列与重相位。质量平方非简并，且 \(B\) 半正定、秩至多二，因此其最小本征值 \(\beta\) 为零。两套输入均严格满足 \(G_{tt}>G_{cc}>G_{uu}\)，与按指数递增的源对角匹配时，行序唯一为 \((t,c,u)\)。[冻结 RH][rh] · [《OMEGA MATH》的证据边界][omega] · [PDG 参数化][pdg]

设第一行两源权为 \(w_2,w_3>0\)，中间一行的素数 2 占比为 \(t=w_2 2^{-a}/M_1\)。对角为
\[
M_0=w_2+w_3,\quad M_1=w_2 2^{-a}+w_3 3^{-a},\quad
M_2=w_2 2^{-a-b}+w_3 3^{-a-b}.
\]
因此 \(A=M_0/M_1=2^a t+3^a(1-t)\)，\(C=M_1/M_2\)，并且
\[
t=\frac{3^a-A}{3^a-2^a},\qquad
\frac1C=\frac{t}{2^b}+\frac{1-t}{3^b}.
\]
严格的 \(2^a<A<3^a\) 和 \(2^b<C<3^b\) 给出所有可能的 \(a=6,7,8\) 与 \(b=4,5,6\)。与原等步研究相同，四角闭盒为 \([0.22622,0.22786]\times[0.04233,0.04317]\times[0.00369,0.00385]\times[1.116,1.162]\)。校准 \(\rho\) 盒为 \([99/250000,101/250000]\)，得到严格外包 \(A\in(444.510,460.888)\)、\(C\in(61.116,66.953)\)。将表 2 的 \(y_d,y_s,y_b\) 边际闭区间代入 \((y_s^2-y_d^2)/(y_b^2-y_d^2)\)，由单调性得 \(\rho\in[7003731/19880981231,7326411/19376622311]\)。独立重复后得到 \(A\in(449.423,469.871)\)、\(C\in(62.269,70.868)\)。两组计算都用 \(\beta=0\)。[表 2][table] · [原有理区间程序][base-code]

下表把 \(A\) 的有理区间代入模型给出 \(C\) 的严格外包。所有比较在取整前以有理数完成。标记为重叠的格子只通过独立区间给出的必要条件。

| \((a,b)\) | 校准 \(\rho\) 下模型 \(C\) | 表 2 \(\rho\) 下模型 \(C\) | 对角筛选 |
| --- | ---: | ---: | --- |
| (6,4) | (29.584, 30.707) | (29.912, 31.359) | 偏低 |
| (6,5) | (63.598, 66.422) | (64.420, 68.080) | 重叠 |
| (6,6) | (133.880, 140.483) | (135.795, 144.389) | 偏高 |
| (7,4) | (18.251, 18.386) | (18.291, 18.460) | 偏低 |
| (7,5) | (36.929, 37.226) | (37.017, 37.391) | 偏低 |
| (7,6) | (74.438, 75.072) | (74.627, 75.424) | 偏高 |
| (8,4) | (16.393, 16.429) | (16.403, 16.448) | 偏低 |
| (8,5) | (32.852, 32.930) | (32.875, 32.972) | 偏低 |
| (8,6) | (65.794, 65.956) | (65.842, 66.044) | 重叠 |

七个对角排除中，最近的一对都是 \((7,6)\)。模型 \(C\) 与目标外包的严格间隔分别大于 \(7.485653\) 和 \(3.759220\)。

## 非对角与有号 CP

令 \(u=t\,2^{(a-b)/2}\)、\(v=(1-t)\,3^{(a-b)/2}\)。它们分别是两条源对首尾元的贡献模长除以 \(B_{11}\)。三角不等式与逆三角不等式给出
\[
|u-v|\le \frac{|B_{02}|}{B_{11}}\le u+v.
\]
以两条对角比同时约束 \(t\) 后，\((6,5)\) 的加权上界排除目标，\((8,6)\) 的下界排除目标。目标界直接由 \(G_{tu}=\rho V_{ts}\overline{V_{us}}+V_{tb}\overline{V_{ub}}\) 的三角与逆三角界除以 \(G_{cc}\) 得出。程序用交错泰勒和包住三角函数，用整数平方根的相邻网格点包住 \(\sqrt 2,\sqrt 3\)。

| 输入 | 目标 \(\lvert G_{tu}\rvert/G_{cc}\) | \((6,5)\) 模型上界 | \((8,6)\) 模型下界 | 严格间隔 \((6,5)\), \((8,6)\) |
| --- | ---: | ---: | ---: | ---: |
| 校准 \(\rho\) | (1.640036, 1.777824) | < 1.603907 | > 1.837519 | > 0.036129, > 0.059696 |
| 表 2 \(\rho\) | (1.658276, 1.812358) | < 1.608201 | > 1.830395 | > 0.050076, > 0.018038 |

这些间隔是取整前的区间所认证的下界。对于 \((t,c,u)\) 行序，有号 CP 读数为 \(\operatorname{Im}(G_{tc}G_{cu}G_{ut})=-J\rho(1-\rho)\)，其中 \(J=c_{12}c_{23}c_{13}^2s_{12}s_{23}s_{13}\sin\delta\) 取 PDG 正号。除以 \(G_{cc}^3\)，校准盒的严格外包为 \((-1.333,-1.070)\)，表 2 盒为 \((-1.322,-0.984)\)。在实际相位模型中，消去素数 2 的行相位后，\(B_{01},B_{12},B_{20}\) 的素数 3 项分别乘以 \(z^a,z^b,z^{-a-b}\)，其中 \(z=e^{i\gamma\log(3/2)}\)。三项乘积的虚部必须达到该有号区间，同时满足首尾模条件。首尾模矛盾已排除整个相位圆，包括任何真实高度对应的 CP 值组合。

## 复算与范围

在复算目录运行 `python3 -B ch39-rh-unequal-prime-power-ckm.py`。程序复用原输入和 CKM 对角区间，用标准库 `Fraction` 比较全部闭区间。输出整数端点按字段标注的分母解读。普通模式与 `-O` 模式输出一致。[有理复算][code] · [下载包][archive]

有限有理证书依赖物理模型指定的正 Gram 和、素数支持 \(\{2,3\}\) 以及共用的相邻幂距。RH 只提供临界线模长。源间独立幂距会改变对角消元关系，跨源相干求和会改变 Gram 项，两种扩展分别需要自己的条件。第 39 章尚缺从同一主联络选出 Yukawa 耦合与半周 Wilson 真空的动力学。[相干双源研究][coherent] · [统一问题研究图谱](../README.md#统一问题研究图谱)

[archive]: ../ch39-omega-math-replay.zip
[base-code]: ch39-rh-prime-power-ckm.py
[code]: ch39-rh-unequal-prime-power-ckm.py
[coherent]: https://github.com/the-omega-institute/trureturing-experiments/blob/482191db9918410331ea856248af6c08d861096d/experiments/ch39-omega-research/replay/ch39-coherent-prime-ckm.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/2402fc09e93ec21c87524cf612d4c2296c403411/books/omega-math/en/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[pdg]: https://pdg.lbl.gov/2024/reviews/rpp2024-rev-ckm-matrix.pdf#page=1
[positive]: https://github.com/the-omega-institute/trureturing-experiments/blob/5408b6505e52cedf6ddb60f9a2d3c85d2a0881bf/experiments/ch39-omega-research/replay/ch39-positive-prime-ckm-box.md
[previous]: https://github.com/the-omega-institute/trureturing-experiments/blob/448eb3738c55ee2056b390635a8eef9ffc9fcedb/experiments/ch39-omega-research/replay/ch39-rh-prime-power-ckm.md
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[table]: https://arxiv.org/html/2510.01312v2#Sx1.T2
