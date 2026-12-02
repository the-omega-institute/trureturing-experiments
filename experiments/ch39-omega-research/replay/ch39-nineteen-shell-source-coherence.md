# 十九态贝伦德壳对自然双源相干的限制

第 9,246,927,185 枚的全部四角相容核都在原 $C_3$ 角色三角形外，距离严格大于 $0.0563485$。它是原 609 路由中若驻定便有短线正曲率的唯一自然味规范候选。第 17,407,131,733 枚的全部相容核都在三角形内部，可以用原三角色和正制备权重实现。普通等重十九态在整盒上均无法实现该候选。首枚低编号对照也在三角形外，跨过另一条边。[自然双源枚举][fit] · [全盒相位消元][phase] · [609 条件短线曲率][curvature]

## 从壳的内部角色到源核

取原非负整数壳 $a^2+b^2+c^2=867$。坐标三循环有一个固定点和六个三点轨道，所以三个本征角色 $1,\omega,\omega^2$ 的重数为 $(7,6,6)$，其中 $\omega=e^{2\pi i/3}$。把同一壳的正交态标为 $h=1,\ldots,19$。第 $h$ 态上两列的角色标号为 $r_{ph},r_{qh}\in\mathbb Z/3$，可独立置换。令 $\pi_h\ge0$、$\sum_h\pi_h=1$，以列振幅向量 $A_h$ 生成核 $K=\sum_h\pi_h A_h A_h^\dagger$。[原整数壳][shell] · [原三循环及简并][gibbs]

在恒等次幂行，以 $B_{ih}=S_{0i}A_{ih}$ 表示回到源初项后的振幅。模型要求 $B_{ih}=a_{ih}\omega^{r_{ih}}$，其中 $a_{ih}\ge0$。两列的平方强度 $H_i=\sum_h\pi_h a_{ih}^2=|S_{0i}|^2K_{ii}$ 为正。对 $p<q$ 的完整复相干为

$$
C=\frac{S_{0p}K_{pq}\overline{S_{0q}}}{\sqrt{H_pH_q}}
  =\sum_h b_h\omega^{r_{ph}-r_{qh}},\qquad
b_h=\frac{\pi_h a_{ph}a_{qh}}{\sqrt{H_pH_q}}.
$$

源列换相 $S\mapsto SE$ 伴随 $A_h\mapsto E^\dagger A_h$、$K\mapsto E^\dagger K E$，其中 $E$ 是对角酉矩阵。每个 $B_{ih}$ 原样保留，$C$ 因此保持不变。每个壳基矢换相让同一态的两个振幅乘共同单位相位，也在外积中抵消。两列的模可各取独立正标尺。原自然源 $S_{0p}=S_{0q}=1$。给 $B_{ph}$ 单独乘一个任意连续相位会改变 $C$，对应新增的物理相对相位。

两列各自在全壳等幅时，$b_h=\pi_h$。两列的逐态模可以不同且重叠为正时，Cauchy–Schwarz 给出

$$
0<\sum_h b_h=
\frac{\langle(\sqrt{\pi_h}a_{ph})_h,(\sqrt{\pi_h}a_{qh})_h\rangle}
{\|(\sqrt{\pi_h}a_{ph})_h\|\,\|(\sqrt{\pi_h}a_{qh})_h\|}
\le1.
$$

把各态按相对角色归组，再把余下的质量放在零。由于 $0=(1+\omega+\omega^2)/3$，两种幅度模型均给出同一个必要条件

$$
C\in T_3=\operatorname{conv}\{1,\omega,\omega^2\},
\qquad
x=\Re C\ge-\frac12,\qquad
x+\sqrt3\,|\Im C|\le1.
$$

这个条件适用于允许阵列逐态使用不同角色的模型。如果两列在每个态上采用完全相同的角色，逐态差全为零，归一化相干只能是正实数。一般非对角的壳传输、额外相位作用或有符号权重需要各自的生成律。

## 全盒分离与最小补偿

在 7e56b2ba 的闭盒内固定 $\rho=1/2500$ 和正 $\delta$ 支。沿用 9ed64b50 的轻列消元，以两个精确有理角 $\theta_{23},\theta_{13}$ 为自由坐标。由 $|V_{ud}|^2$ 和 $|V_{td}|^2$ 的固定值回推 $\theta_{12},\cos\delta$，和原轴闭盒严格不交时排除整格。程序覆盖两个自由轴，逐一核对终止格的二进面积权重之和为一。保留格按两列谱因子重算 $K$ 及完整复相干，再与原相位证书和对角界推出的分量外包取交。固定的真实高度重新核对首枚或全带计重、Hardy 异号和二分端点。表中十进端点向外取整。[原闭盒][fit] · [消元及全盒证书][phase]

| 实际编号和素数对 | 全盒 $\Re C$ | 全盒 $\Im C$ | $T_3$ 判定 |
| --- | --- | --- | --- |
| $1$，$(29,431)$ | $[-0.662997,-0.626507]$ | $[-0.256288,-0.223186]$ | 严格越过左边 |
| $9\,246\,927\,185$，$(29,443)$ | $[-0.155335,-0.142712]$ | $[-0.743257,-0.729583]$ | 严格越过右下斜边 |
| $17\,407\,131\,733$，$(31,389)$ | $[-0.473245,-0.466961]$ | $[-0.621529,-0.609205]$ | 严格在内部 |

三条边的外法向量为 $(-1,0)$、$(1/2,\sqrt3/2)$、$(1/2,-\sqrt3/2)$，支撑值均为 $1/2$。对越边点取对应单位法向量 $u$ 和单位切向量 $v$。写 $s=u\cdot C>1/2$、$a=|v\cdot C|$、$r=|C|<1$。正交投影落在边段内，因为 $a^2=r^2-s^2<3/4$，故到三角形的欧氏距离正好为 $s-1/2$。保模转到同边最近点时，切向大小成为 $\sqrt{r^2-1/4}<\sqrt3/2$，也落在边段内。因此最近允许转角的绝对值为

$$
\arctan\!\bigl(2\sqrt{r^2-1/4}\bigr)-\arctan(a/s).
$$

若额外机制只把总归一化相干质量的 $\eta$ 从三角形内重配到单位圆盘内，则 $C=(1-\eta)C_3+\eta D$，其中 $C_3\in T_3$、$|D|\le1$。由同一面的有向投影，$s\le(1-\eta)/2+\eta$，所以 $\eta\ge2(s-1/2)$。下表的最后一列是质量的统一下界。

| 实际编号 | 全盒欧氏距离 | 全盒最小保模转角（弧度） | 非 $C_3$ 相干质量必大于 |
| ---: | ---: | ---: | ---: |
| 1 | $[0.1265079,0.1629970]$ | $[0.3579927,0.4431310]$ | $0.2530158$ |
| 9,246,927,185 | $[0.0563485,0.0704921]$ | $[0.1056285,0.1343084]$ | $0.1126971$ |

固定公开的有理自由坐标，复算给出三个代表相干约为 $-0.645274797900-0.239550636169i$、$-0.145697335730-0.735931353506i$、$-0.471986078113-0.620063351684i$。这些点用于重放对照。上述界逐格对全相容集成立。

## 固定双边角色重数与正权见证

若十九态等重且两列各自在壳内等幅，记 $N_{ab}$ 为角色 $a,b$ 的配对数，行和列和均为 $(7,6,6)$。相对角色计数满足

$$
n_k=\sum_{a=0}^2N_{a,(a-k)\bmod3},\qquad
C=\frac{3n_0-19+i\sqrt3(n_1-n_2)}{38}.
$$

枚举前两行的全部非负整数分拆，第三行由列和唯一决定，取非负者即得到 462 张表和 70 个相干点。放开两侧重数时，全部 210 个十九态角色计数也可直接列出。第 17,407,131,733 枚的实部严格落在 $n_0=0$ 与 $n_0=1$ 的实部之间，因此即使放开两侧重数，全盒 19 态等重精确命中数仍为零。对该号公开见证，任意重数的最近计数为 $(0,3,16)$，距离约 $0.03926972365$。固定 $(7,6,6)$ 双边重数后，最近计数为 $(0,2,17)$，距离约 $0.06953377462$，对应唯一表

$$
\begin{pmatrix}0&6&1\\1&0&5\\6&0&0\end{pmatrix}.
$$

全盒到 70 点集合的距离严格大于 $0.0676876$，到全部 210 点的距离严格大于 $0.0315194$。复算数据同时给出首枚及中支的最近点和正间隔。

对第 17,407,131,733 枚，令 $y=\Im C$。精确重心权为

$$
(w_0,w_1,w_2)=
\left(\frac{1+2x}3,\frac{1-x+\sqrt3\,y}3,\frac{1-x-\sqrt3\,y}3\right).
$$

全盒权重依次在 $[0.0178368,0.0220258]$、$[0.1314688,0.1382203]$、$[0.8409079,0.8497232]$ 内，三者严格为正。取公开有理自由坐标 $(6903/160000,12/3125)$，精确权由上式与重构核给出，数值约为 $(0.018675947925,0.132668283028,0.848655769047)$。取配对表

$$
\begin{pmatrix}3&2&2\\2&2&2\\2&2&2\end{pmatrix}.
$$

它的行和、列和、相对角色计数均为 $(7,6,6)$。第 $k$ 类的各态取制备权 $w_k/n_k$。两列的常模分别选 $\sqrt{H_p},\sqrt{H_q}$，即恢复原两个对角及精确复交叉项。每个相容点各有这样的正权见证。权重随目标核变化。

如果固定普通等重制备并放开逐态模，也能实现每个相容点，甚至可令两列的模分布不成比例。设 $s=0.999$，把第 $k$ 类中每个态的归一化振幅乘积设为 $b_h=[w_k-(1-s)/3]/n_k>0$。这些乘积之和为 $s$，加权角色和仍为 $C$。先令两个实振幅向量的逐态分量均为 $\sqrt{b_h}$。取同一类的两个态，其共同乘积为 $b$。在这两个态上以 $(e^t,e^{-t})$ 缩放第一列，以 $(e^{-t},e^t)$ 缩放第二列，其中 $t>0$ 满足 $2b(\cosh 2t-1)=1-s$。两个向量的平方范数都成为一，乘积保持不变。将分量各乘 $\sqrt{19H_i}$ 并附上原角色，可在等重制备下恢复完整的核。普通等重且每列全壳恒模的离散排除仍适用。

## 锚定单位角色的最小循环阶

允许任意正制备权且把 $1$ 固定为原源初项的相位基准。$C_2$ 只能给实轴相干。$C_4$ 的区域为 $|x|+|y|\le1$，在首枚和 9,246,927,185 枚全盒上，余量分别严格大于 $0.10006$、$0.10140$。它严格排除第 17,407,131,733 枚的全盒，其 $|x|+|y|-1>0.07650$，而该号的原 $C_3$ 已可行。由五条支撑直线逐格检验，三个全盒同时严格落在锚定 $C_5$ 五边形中。因而按单个候选计，最小阶分别为 $4,4,3$。要求同一循环阶、允许各候选有自己的正制备权时，最小阶为 $5$。这些多边形给出相位角色和权重的可实现性，额外循环在原壳或同一物理作用中的来源仍待独立确定。

## 证据范围与复算

冻结声明 `D5.S3.Zeros.GRH.riemannHypothesis` 给出实际非平凡零点的临界线位置。所用三个正编号、对应高度和素数相位来自有限算术证书。自然源、四角与质量比、正壳重叠和角色配对是模型输入。中支排除发生在源核相干层，因此无需先求实际联络刚度。长期统一问题仍缺从同一作用导出的相干生成律、实际联络驻定等式及其余方向的真空检验。[冻结 RH][rh] · [《OMEGA MATH》的证据边界][omega] · [609 条件短线曲率][curvature]

从复算目录或下载包解压根目录运行 Python 3.12 与 python-flint 0.9.0。程序以 192 位 Arb 单线程计算，验证固定输入摘要，终止格无未决。JSON 中全盒、距离和代表值端点统一除以 $10^{18}$。

~~~sh
python3 -B ch39-nineteen-shell-source-coherence.py > recomputed.json
cmp ch39-nineteen-shell-source-coherence.json recomputed.json
~~~

[复算程序](ch39-nineteen-shell-source-coherence.py) · [区间和枚举数据](ch39-nineteen-shell-source-coherence.json) · [下载复算包](../ch39-omega-math-replay.zip)

[fit]: https://github.com/the-omega-institute/trureturing-experiments/blob/7e56b2badcf9f8fb7c4d29e04fce4e6067a36b33/experiments/ch39-omega-research/replay/ch39-natural-coherent-two-prime-five-zeros.md
[phase]: https://github.com/the-omega-institute/trureturing-experiments/blob/9ed64b5042f08634afeca9f28d9a99c6ff783d44/experiments/ch39-omega-research/replay/ch39-natural-two-source-cp-phase.md
[curvature]: https://github.com/the-omega-institute/trureturing-experiments/blob/749b90b8a267d30840280192007973add117e01a/experiments/ch39-omega-research/replay/ch39-ckm-density-609.md
[shell]: https://github.com/the-omega-institute/trureturing-experiments/blob/133a383500a112783a414436dda7578561b03012/experiments/ch39-omega-research/replay/ch39-nineteen-lattice-shells.py
[gibbs]: https://github.com/the-omega-institute/trureturing-experiments/blob/81b5726a5daad81d04571d9bf41670249ab810b2/experiments/ch39-omega-research/replay/ch39-nineteen-shell-gibbs-mirrors.md
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/2402fc09e93ec21c87524cf612d4c2296c403411/books/omega-math/en/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology

