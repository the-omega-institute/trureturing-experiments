# 同一 ζ 高度的双素数质量层级、CP 与十九态路由自由能

在上型质量平方按壳字符非简并对角、下型由两个正秩一投影组成的模型内，质量平方差比 \(\rho\) 和有号 \(J\) 将相对素数钟限制在一个至多三次的代数方程。例取 \(\rho=1/2500\)、\(J=3/100000\)，得到两个可实现的余弦和四种有号重建。它们在 609 角盒的每源无量纲自由能分别比同角理想相位高逾 \(6.265664082615344\times10^{-18}\) 及 \(3.4124202864596\times10^{-20}\)。此外，同一高度的原差钟与这两支相对相位在 \(0<\gamma\le10^{10}\) 内无交。此处的 \(\rho,J\) 是有理模型输入。[逐项证书][data] · [复算程序][code] · [复算包][archive]

## 谱与有号 CP

把下型非负共同移量记为 \(d_0\)，Wilson 差角记为 \(d\)。设
\[
 H_d=d_0 I+a uu^\dagger+b vv^\dagger,\qquad
 u=(1,1,1)^T/\sqrt3,\quad v=(1,z,z^2)^T/\sqrt3,\quad
 z=z_2\overline z_3=e^{i\gamma\log(2/3)}=e^{i\theta}.
\]
写 \(c=\cos\theta,\ q=(1+2c)/3,\ S=a+b\)。Gram 矩阵
\[
 \begin{pmatrix}a&\sqrt{ab}\,zq\\\sqrt{ab}\,\bar zq&b\end{pmatrix}
\]
与 \(H_d-d_0 I\) 有相同的非零谱，所以三个本征增量为 \(0,\delta_-,\delta_+\)，其中
\[
 D=\sqrt{(a-b)^2+4abq^2},\qquad
 \delta_\pm=(S\pm D)/2,\qquad
 \delta_-\delta_+=ab(1-q^2)=4ab(1-c)(2+c)/9 .
\]
\(a,b>0\) 且 \(c<1\) 保证 \(\delta_->0\)。两枚上增量只在 \(a=b,\ c=-1/2\) 时重合。允许非负系数时，\(ab=0\) 或 \(c=1\) 给出下型重根。\(S=0\) 时所有增量皆零。

按上型字符顺序给矩阵 \(V\) 排行，按下型质量从小到大排列三列，取
\(J=\operatorname{Im}(V_{11}V_{22}\overline{V_{12}V_{21}})\)。闭环乘积为
\[
 H_{12}H_{23}H_{31}=(a+b\bar z)^2(a+bz^2)/27 .
\]
其中 \(a^2b\) 项的虚部为 \(a^2b(\sin2\theta-2\sin\theta)/27\)，\(ab^2\) 项取相反三角因子，因而
\[
 \operatorname{Im}(H_{12}H_{23}H_{31})=
 \frac{ab(a-b)(\sin2\theta-2\sin\theta)}{27}
 = J\delta_-\delta_+ D.
\]
最后一步是上型对角基下的 Jarlskog 恒等式。约去正谱差得到
\[
 J=-\frac{(a-b)\sin\theta}{6(2+c)D}.
\]
交换 \(a,b\) 或共轭 \(z\) 各翻转 \(J\) 的符号。[Jarlskog 恒等式][jarlskog] · [同模型的实际零点与 CKM 证书][ckm]

## 精确消元与全部解

令 \(\rho=\delta_-/\delta_+\in(0,1)\)，\(h=(1-\rho)/(1+\rho)=D/S\)。消去 \(a,b\) 得
\[
 \beta^2=\frac{h^2-q^2}{1-q^2},\qquad
 \beta=\frac{a-b}{S},\qquad
 J^2=\frac{(1+c)\bigl(9h^2-(1+2c)^2\bigr)}
              {144(2+c)^3h^2}.
\]
给定 \(\rho\) 和 \(J\)，先解
\[
 P(c)=(1+c)(9h^2-(1+2c)^2)-144h^2J^2(2+c)^3=0 .
\]
从实根中保留 \(-1\le c<1,\ |1+2c|\le3h\)。这些条件也充分。取任意 \(S>0\)，使用 \(a=S(1+\beta)/2,\ b=S(1-\beta)/2\)，其中 \(\beta=\pm\sqrt{(h^2-q^2)/(1-q^2)}\)。由于 \(h<1\)，总有 \(|\beta|<1\)，所以两权都严格正。再取 \(z=c\pm i\sqrt{1-c^2}\)，并用有号公式筛选。若 \(J\ne0\)，保留严格的 \(c>-1,\ |1+2c|<3h\)。若 \(J=0\)，\(|q|=h\) 或 \(c=-1\) 可给出 CP 守恒且谱非简并的解。绝对质量平方通过 \(S=\delta_++\delta_-\) 及 \(d_0=m_d^2\) 恢复。对给定余弦与符号，连续高度是 \(\gamma=(\pm\arccos c+2\pi n)/\log(2/3)\) 中的正数，符号与 \(\operatorname{Im} z\) 一致。

有理 \(\rho,J\) 给出有限整系数问题。清分母、取本原多项式后，若常数项非零，约分的有理根分子整除常数项，分母整除首项。若常数项为零，先取出根 \(0\) 并除去零因子。对有理 \(c\)，有理归一权还要求 \((h^2-q^2)/(1-q^2)\) 是有理平方。有理复坐标 \(z\) 还要求 \(1-c^2\) 是有理平方。

在此例 \(h=2499/2501\)。程序以分数算出本原整数系数，从常数项到三次项依次为
\[
 (31218750953239352,\ 15581246429859028,\
 -31275008035070486,\ -15637503005845081).
\]
在 \((-2,-3/2),(-1,-3/4),(1/2,1)\) 三个区间中，各自用严格符号异号的有理端点隔离一根。三次次数证明已穷尽。下表中的小数简写对应证书中分母 \(10^{24}\) 的向外隔离区间。第一根小于 \(-1\)，后两根严格低于 \(2498/2501\) 并满足正权条件。模 13 保持三次且没有根，故这组三根均为无理数。

| \(c\) 近似值 | \(\operatorname{Im}z>0\) 时的 \(a/S\) | 同支 \(b/S\) | 相对相位绝对值，周 |
| --- | --- | --- | --- |
| \(-1.998800479808076788\) | 无可行权 | 无可行权 | — |
| \(-0.999999983796756101\) | \(0.00044984257058035\) | \(0.99955015742941965\) | \(0.499971349242112027\) |
| \(0.998800334212031286\) | \(0.49449283890260609\) | \(0.50550716109739391\) | \(0.007796661751385373\) |

因本例取正 \(J\)，两条可行支在 \(\operatorname{Im}z<0\) 时互换各自的 \(a,b\)。这给出四种有号解，外加自由的质量平方总增量和共同移量。[整系数、根盒和重建][data]

## 十九态自由能下界

只给素数 \(2,3\) 各一半权。对任何共同旋转及 \(d\ne0\)，取十九态单相位最优方向 \(z_*(d)\)，并写 \(w=(z_2+z_3)\overline{z_*}/2\)，\(u_{\rm loss}=1-\operatorname{Re}w\)。由 \(|q|\le h\)，
\[
 c\le(3h-1)/2,\qquad 1-c\ge\frac{3\rho}{1+\rho},\qquad
 u_{\rm loss}\ge1-\sqrt{(1+c)/2}\ge1-\sqrt{\frac{2-\rho}{2(1+\rho)}} .
\]
共同旋转能使 \(w=|w|\)，因而第一个相位损失下界可取等。

对固定角 \(d\)、固定物质背景与固定的任一路由，设 \(s=21\)、\(x=2\sin(\pi|d|)/\lambda\)，令各汇倾斜 \(k_a\ge0\) 且 \(\sum_a k_a=sx\)。单壳归一迹是 \(S_{19}(y)=(e^{\Re y}+6\sum_{j=0}^2 e^{\Re(\omega^j y)})/19\)，\(\omega=e^{2\pi i/3}\)。将每个指数按 \(y,\bar y\) 展开，三循环和只留下两项次数差为 3 的倍数的单项。其系数皆非负，所以在 \(|y|\le k_a\) 上该和由 \(y=k_a\) 实现最大值。单独的第十九态便给出
\[
 S_{19}(k_a)-S_{19}(k_aw)\ge e^{k_a}(1-e^{-k_a u_{\rm loss}})/19 .
\]
用 \(S_{19}(k_a)\le e^{k_a}\) 与 \(-\log(1-v)\ge v\)，每壳对数差至少为 \((1-e^{-k_a u_{\rm loss}})/19\)。共同旋转取 \(w=|w|\) 还同时最大化每个汇的完整迹。每汇取 \(M\) 份，利用 \(\sum_a(1-e^{-k_a u})\ge1-e^{-sxu}\)，固定路由配分的实际值至多为理想值乘 \(\exp[-M(1-e^{-sxu_{\rm loss}})/19]\)。同一非负路由权求和保留这个因子。每源归一自由能差满足
\[
 \Delta F\ \ge\frac{\lambda^2}{19\cdot21}\bigl(1-e^{-21x u_{\rm loss}}\bigr).
\]
尺度按 \(M_{\rm KK}^4\) 无量纲化。对 \(\rho>0,d\ne0\) 且 \(0<|d|\le1/2\) 的差角代表，界严格为正。\(d=0\) 时壳相位自由能差为零。对任意实高度，只要给定质量条件成立，比较就在该角点成立。连续全圆最小值若取相同模型和背景，其值至多等于同角理想相位值。[有限路由模型][routed] · [给定实际零点前缀的独立相位差][previous]

取 \(\lambda=5\times10^{-8}\)、\(M=609\) 及 \(10^9|d|\in[6.8990,6.8995]\)。以左端计算严格的统一下界，因为 \(x\) 在此窗递增。JSON 也给出右端下界函数的有向区间，表内各数只界定自由能差的下侧。

| 约束 | \(u_{\rm loss}\) 的严格下界 | 每源 \(\Delta F\) 的严格下界 |
| --- | --- | --- |
| \(\rho=1/2500\) | \(0.000299925\) | \(3.4120072097557\times10^{-20}\) |
| 负余弦可行支 | \(0.999909990989620898\) | \(6.265664082615344\times10^{-18}\) |
| 正余弦可行支 | \(0.000299961435423548\) | \(3.4124202864596\times10^{-20}\) |

原 609 规范窗口使用指定整周平坦壁或各自充分靠壁的固定平滑 \(A\)，原五塔、自旋 0011、两档共 168 个周期复标量、零标量 VEV 与共同规范流。这里在同一角和同一背景作路由相位比较。[609 角盒与规范流证书][routed]

## 同高度的有限算术排除

取 \(\delta=\arccos(1-804/1734)-\arccos(1-724/1734)\)，\(v=\delta/(2\pi)>0\)，原差钟为 \(d=k-v\gamma\)。设 \(A=\log(3/2)/\delta\)。相对钟（取与 \(z\) 反号的相位周数）为
\[
 \alpha=\gamma\log(3/2)/(2\pi)=A(k-d)\pmod1 .
\]
若 \(0<\gamma\le10^{10}\) 且在任一 609 有号角盒内，整数 \(k\) 必在 \(0,\ldots,88612071\)。对每个可行根，令 \(r=\arccos(c)/(2\pi)\)，于是 \(\alpha\equiv \pm r\bmod1\)。把角盒写成有号中心 \(\sigma d_{\rm mid}\) 和半径 \(\epsilon\)，以 Arb 包住 \(r\)。令 \(Q=2^{64}\)。对 \(QA\) 和 \(Q(-\sigma A d_{\rm mid}\mp r_{\rm mid})\) 认证各自唯一的最近整数并取模，得到 \(L,B\)。双钟同时命中便要求 \((Lk+B)\bmod Q\) 的循环距至多
\[
 R=\left\lceil Q\bigl(A\epsilon+\operatorname{rad}(r)+(k_{\max}+1)/(2Q)\bigr)\right\rceil .
\]
最后一项覆盖斜率与截距舍入误差。八个区间组合均用 \(R=77890658\)。

对 \(N=k_{\max}+1\)，写 \(F(B)=\sum_{k=0}^{N-1}\lfloor(Lk+B)/Q\rfloor\)。模残差落在闭带 \([0,R]\cup[Q-R,Q-1]\) 的准确个数为 \(N+F(B+R)-F(B+Q-R-1)\)。两项之差当且仅当残差在中间被排除带时贡献 \(-1\)。整数欧几里得递推将 \(F\) 按格点横行换计，八支的闭带计数全为零。这一步排除整个指定实高度区间内的联合条件，故也排除其中所有实际零点，无需求值 ζ。证书覆盖两个角符号、两个相位符号和两个可实现根。[八支整数证书][data] · [复算程序][code]

冻结经典 RH 确定非平凡零点的实部。既有实际零点前缀证书另外用 Arb 临界线函数值或全临界带的端点计数排除两个绝对相位同时过门。此处的筛排只涉及有限高度的相对钟、Wilson 角和指定有理质量输入。更高编号、改用有出处且同尺度的质量及 CKM 容差盒，或要求同时命中两条绝对相位，都需要各自的联合算术证书。[OMEGA MATH 的 RH 说明][omega] · [冻结经典 RH][rh] · [实际零点前缀][previous]

## 第三问的边界与复算

\((\bar z,-(1+\bar z),1)^T\) 垂直于 \(u,v\)。最轻下型 CKM 列的两端模相等，并且该约束在所有非简并点成立。第三问仍需从同一个规范作用推导允许的汤川耦合及其真空，把绝对质量标尺、全 CKM 和质子衰变算符系数接到同一模型。这里验证了指定有效投影的精确约束。[CKM 等模障碍][ckm] · [第三问][book]

在 replay 目录用 Python 3.12、python-flint 0.9.0 运行以下命令。程序用分数复算系数、根盒和精确整字计数，用单线程 192 位 Arb 认证复数闭环、权重、相位和自由能界。

~~~sh
python3 -B -O ch39-two-prime-mass-cp-routing.py --compare ch39-two-prime-mass-cp-routing.json
~~~

[archive]: ../ch39-omega-math-replay.zip
[code]: ch39-two-prime-mass-cp-routing.py
[data]: ch39-two-prime-mass-cp-routing.json
[ckm]: ch39-three-character-prime-clock-cp.md
[jarlskog]: https://doi.org/10.1103/PhysRevLett.55.1039
[routed]: https://github.com/the-omega-institute/trureturing-experiments/blob/bf4922b2fe6b0678582e2cfc31143713e67ac0ae/experiments/ch39-omega-research/replay/ch39-finite-routed-wilson-trace.md
[previous]: https://github.com/the-omega-institute/trureturing-experiments/blob/91e38a965bd09b636ee3d17376f5f6d8e2864642/experiments/ch39-omega-research/replay/ch39-routed-two-prime-energy-gap.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/23358dcfdaaf2c194b0f816c26833ccb9ee542e5/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[book]: https://github.com/the-omega-institute/trureturing-books/blob/f2ffbdbc34f6d73c3bc462e7770632d463fc364f/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#L99
