# 自然素数幂味谱需要多强的源间相干

在 1 TeV CKM 四角闭盒上，允许每个素数源单独选择起始幂、正整数步长、初相和正权。任意有限个源若要复现目标归一化下型质量平方矩阵，离正对角源协方差的最小相对算子误差必须超过下表中的数。表内每个有限小数均为严格有理下界。

| 质量差比与基线 | 首尾元下界 | 迹范数见证下界 | 固定 \((t,c,u)\) 行序的不相干弯曲下界 |
| --- | ---: | ---: | ---: |
| 校准 \(\rho\)，\(\beta=0\) | 0.14923 | **0.304** | 1.64003 |
| 校准 \(\rho\)，独立施加表 2 的基线上界 | 0.14789 | **0.296** | 1.63932 |
| 表 2 的 \(\rho\)，\(\beta=0\) | 0.15359 | **0.317** | 1.65827 |
| 表 2 的 \(\rho\) 与基线上界 | 0.15217 | **0.309** | 1.65755 |

两个源的相干强度可直接写成 \(|K_{12}|/\sqrt{K_{11}K_{22}}\)，它等于最优相对算子误差。两源的秩约束迫使 \(\beta=0\)，所以两种质量差比各自要求该强度严格超过 0.304 和 0.317。各下界都是必要条件。实际素数源的耦合、相位及共同 Wilson 真空仍需独立的动力学输入。[原不相干排除][prior] · [有理复算][code]

## 模型与输入

由冻结的经典 RH，实际非平凡零点 \(s\) 有实部 \(1/2\)。对每个有限源 \(a\)，取素数 \(p_a\ge2\)、起点 \(k_{0,a}\) 及步长 \(L_a\ge1\)。同一列的三个模长正比于 \(1,p_a^{-L_a/2},p_a^{-L_a}\)，因为 \(|p_a^{-(k_{0,a}+jL_a)s}|^2=p_a^{-k_{0,a}-jL_a}\)。允许每列吸收起点、整体相位与正权。以下证明只用模长，也允许三个相位任取。记三行振幅为 \(W\)，源协方差 \(K\) 为厄米正半定矩阵，记
\[
H=WKW^\dagger,\qquad T=WDW^\dagger,\qquad
\eta(D)=\|D^{-1/2}KD^{-1/2}-I\|_{\rm op},
\]
其中 \(D\) 取任意正对角，包含任何共同倍数。这里 \(H\) 已扣除选定的公共基线并除以谱宽。每列都有 \(|W_{0a}W_{2a}|=|W_{1a}|^2\) 及 \(|W_{ja}|^2\ge2|W_{j+1,a}|^2\)，故 \(|T_{02}|\le T_{11}\) 以及 \(T_{jj}\ge2T_{j+1,j+1}\)。这些结论容许各列不同的 \(L_a\)。[冻结 RH][rh] · [《OMEGA MATH》的 RH 与有限有理算术边界][omega]

目标 \(H=G+\beta I\) 可作行重相位和行排列，其中 \(G=V\operatorname{diag}(0,\rho,1)V^\dagger\)，\(V\) 用标准 CKM 参数化。这里 \(\rho=(\lambda_s-\lambda_d)/(\lambda_b-\lambda_d)\)，\(\beta=(\lambda_d-d_0)/(\lambda_b-\lambda_d)\)，\(\lambda_i\) 为下型质量平方，\(d_0\) 为公共基线。四角依次采用 \([0.22622,0.22786]\)、\([0.04233,0.04317]\)、\([0.00369,0.00385]\)、\([1.116,1.162]\)，单位为弧度。校准质量盒独立给 \(\rho\in[0.000396,0.000404]\)。表 2 的 Yukawa 边际盒为 \(y_d\in[0.0000133,0.0000137]\)、\(y_s\in[0.000265,0.000271]\)、\(y_b\in[0.01392,0.01410]\)，从中得到
\[
\rho\in[7003731/19880981231,\ 7326411/19376622311],
\qquad 0\le\beta\le18769/19376621231
\]
用于 \(d_0\ge0\) 的模型。对校准盒采用该 \(\beta\) 上界是额外输入。计算覆盖这些角度和质量比区间的全部组合，且允许 \(\beta\) 在给定区间取任意值。两个或更少的源令 \(H\) 秩至多二，结合目标特征值 \(\beta,\rho+\beta,1+\beta\) 和正半定性即得 \(\beta=0\)。[1 TeV 表 2][table] · [校准盒][positive] · [PDG 参数化][pdg]

## 从首尾元到算子范数

由 \(\eta=\eta(D)\)，有 \((1-\eta)T\preceq H\preceq(1+\eta)T\)。如果 \(\eta<1/3\)，则 \((1-\eta)T_{jj}\ge2(1-\eta)T_{j+1,j+1}>(1+\eta)T_{j+1,j+1}\)。因此只有 \((t,c,u)\) 能与盒中严格降序的目标对角相配。如果 \(\eta\ge1/3\)，它已超过表中全部下界。以下取 \((t,c,u)\) 的行序。

由 \(|H_{02}-T_{02}|\le\eta\sqrt{T_{00}T_{22}}\) 和 \(|T_{02}|\le T_{11}\) 得
\[
(1-\eta)|H_{02}|\le H_{11}+\eta\sqrt{H_{00}H_{22}},\qquad
\eta\ge\frac{|H_{02}|-H_{11}}{|H_{02}|+\sqrt{H_{00}H_{22}}}.
\]
右式在正缺口上随首尾模增加，随中项和首尾对角乘积增加而减小。复算取原证书的首尾模下界、中项上界和两个端对角上界，并向外有理舍入平方根。带基线上界的校准盒仍严格超过 \(14789/100000\)。

若共同把三个振幅行乘以正数 \(r_0,r_1,r_2\)，在 \(K\) 为对角且固定 \((t,c,u)\) 行序时，目标必须满足
\[
\frac{r_0r_2}{r_1^2}\ge\frac{|G_{tu}|}{G_{cc}+\beta}.
\]
表的最后一列由分子下界和分母上界给出。行重相位保留此比值。行权可以改变几何约束，控制它的是 \(r_0r_2/r_1^2\)。几何递进的共同权恰保留该约束。允许行权打乱原对角顺序时，此表的弯曲数字仍以指定顺序为前提。

## 更强的迹范数见证

令 \(H_{02}=|H_{02}|e^{i\phi}\)，取厄米矩阵 \(L\) 的非零元为
\[
L_{02}=e^{i\phi}/2,\qquad L_{20}=e^{-i\phi}/2,\qquad L_{11}=-1.
\]
于是 \(\operatorname{tr}(LT)\le0\)，而 \(g=\operatorname{tr}(LH)=|H_{02}|-H_{11}>0\)。可在允许的重相位中采用 PDG 矩阵，因为 \(L\) 随行基同变。由双边 Löwner 界，\(E=(1-\eta^2)T-H\) 落在 \([-\eta H,\eta H]\)。即使 \(H\) 奇异，也可在 \(H\) 的支撑上写成 \(E=H^{1/2}XH^{1/2}\)，其中 \(\|X\|_{\rm op}\le\eta\)。因而
\[
g\le|\operatorname{tr}(LE)|\le\eta\|A\|_1,\qquad A=H^{1/2}LH^{1/2}.
\]
这里 \(\|A\|_1\) 为迹范数。\(L\) 有且仅有一个正方向，故 \(A\) 至多有一个正特征值。由 \(g>0\) 恰有一个，记为 \(\ell\)，于是 \(\|A\|_1=2\ell-g\)。对候选有理下界 \(q\in(0,1/3)\)，置 \(t=(1+1/q)/2\)。只要特征多项式 \(P(tg)>0\)，因另两个特征值均非正，即得 \(\ell<tg\) 和 \(\eta>q\)。

该特征多项式可以通过 \(H\) 和 \(L\) 直接计算。以伴随矩阵表示二阶系数，得到
\[
\frac{P(tg)}{tg}=t(t-1)g^2+e_2-\frac{e_3}{tg},\qquad
e_2=\operatorname{Re}(e^{-i\phi}\operatorname{adj}(H)_{02})
     -\frac{\operatorname{adj}(H)_{11}}4,\qquad
e_3=\frac{\beta(\rho+\beta)(1+\beta)}4.
\]
这里 \(e_2=\operatorname{tr}(\operatorname{adj}(L)\operatorname{adj}(H))\) 由二阶主子式的乘积公式得到，奇异时同样成立。在 PDG 相位下，用 \(x=s_{13}c_{23}c_{13}\)、\(y=s_{12}c_{13}c_{12}s_{23}\)、\(z=s_{12}^2x\) 可把首尾元写成 \(H_{02}=a e^{i\delta}-b\)，其中 \(a=x-\rho z,\ b=\rho y\)。相应的伴随矩阵首尾元为 \(-m e^{i\delta}+n\)，其中 \(m=(\rho+\beta)x-\rho(1+\beta)z,\ n=\rho(1+\beta)y\)。这两式只需 \(\cos\delta\) 即可求 \(|H_{02}|^2=a^2+b^2-2ab\cos\delta\) 及
\[
\operatorname{Re}(e^{-i\phi}\operatorname{adj}(H)_{02})
=\frac{-ma-nb+(mb+na)\cos\delta}{|H_{02}|}.
\]
对 \(\operatorname{adj}(H)\) 的三个本征权重按 \(d,s,b\) 取 \((\rho+\beta)(1+\beta),\ \beta(1+\beta),\ \beta(\rho+\beta)\)。

复算把 \(\theta_{23},\theta_{13},\rho\) 各切成 \(8,8,4\) 个闭子区间，每组输入覆盖 256 格。用有理端点的交错泰勒和从原证书包住正弦、余弦。平方根先乘 \(10^{28}\) 向下取整，再取整数平方根，上界另加一格。每格以下界代入 \(g\) 与 \(e_2\)，以上界代入非负 \(e_3\)，严格认证 \(P(tg)/(tg)>0\)。按表的四行顺序，最小余量分别严格大于
\[
7747684/10^{15},\qquad 18275344/10^{15},\qquad
25525721/10^{15},\qquad 10762147/10^{15}.
\]
在复算目录运行 `python3 -B ch39-rh-prime-power-coherence.py`。程序只用 Python 标准库及同目录的原证书。迹范数比对每个 \(D\) 给出同一个严格高于 \(q\) 的点态下界。其分母正且连续，故在紧的输入盒上有最小值。结合 \(1/3\) 的行序条件，对全部输入及 \(D\) 一起取下确界后仍严格超过 \(q\)。[有理复算][code] · [下载包][archive]

## 两源的精确归一

设 \(K_{11},K_{22}>0\)，令 \(r=|K_{12}|/\sqrt{K_{11}K_{22}}\in[0,1]\)。任取 \(D=\operatorname{diag}(D_1,D_2)>0\)，用 \(x=K_{11}/D_1,\ y=K_{22}/D_2\)，则 \(D^{-1/2}KD^{-1/2}\) 的特征值为 \((x+y\pm\sqrt{(x-y)^2+4r^2xy})/2\)。当 \(r<1\) 时，对固定形状的 \(D\) 再优化共同尺度，使两端关于 1 居中，最小误差为
\[
\frac{\sqrt{(x-y)^2+4r^2xy}}{x+y}\ge r.
\]
平方相减的分子是 \((1-r^2)(x-y)^2\)。\(D=\operatorname{diag}(K_{11},K_{22})\) 取到 \(r\)。若 \(r=1\)，协方差奇异，每个 \(D\) 的误差至少为 1，同一个 \(D\) 取到 1。源强度为零时，正半定性迫使相应交叉项为零，该源可去掉。分别重标两列并作相反的协方差变换，\(r\) 也不变。表中两源门槛因而容许任意两支严格正的原始源强度。

冻结 RH 给出临界线实部。CKM 区间和相干下界是有限算术证书。三行几何振幅、源协方差及基线是模型输入。另有三枚实际零点在固定 \(\rho=1/2500\) 下的精确双源味核见证。其中第 9,246,927,185 与第 17,407,131,733 枚各通过原规范窗口。让相同素数也驱动 609 路由时，后一枚即使驻定，短线曲率仍为负。前一枚在满足指定刚度条件时有短线严格局部极小。尚缺同一物理作用对 \(K\) 和半周 Wilson 真空的共同选择，以及前一枚的实际联络刚度与其他方向的真空证书。[五枚实际零点的味核判定][actual] · [同素数的 609 检验][routing] · [统一问题研究图谱](../README.md#统一问题研究图谱)

[actual]: ch39-natural-coherent-two-prime-five-zeros.md
[archive]: ../ch39-omega-math-replay.zip
[code]: ch39-rh-prime-power-coherence.py
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/2402fc09e93ec21c87524cf612d4c2296c403411/books/omega-math/en/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[pdg]: https://pdg.lbl.gov/2024/reviews/rpp2024-rev-ckm-matrix.pdf#page=1
[positive]: https://github.com/the-omega-institute/trureturing-experiments/blob/5408b6505e52cedf6ddb60f9a2d3c85d2a0881bf/experiments/ch39-omega-research/replay/ch39-positive-prime-ckm-box.md
[prior]: https://github.com/the-omega-institute/trureturing-experiments/blob/448eb3738c55ee2056b390635a8eef9ffc9fcedb/experiments/ch39-omega-research/replay/ch39-rh-prime-power-ckm.md
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[routing]: ch39-flavor-pair-609.md
[table]: https://arxiv.org/pdf/2510.01312v2#page=14
