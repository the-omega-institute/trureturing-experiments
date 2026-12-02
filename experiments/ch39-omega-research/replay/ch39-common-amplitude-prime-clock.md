# 共同三字符振幅下任意正素数投影的 CKM 排除

允许三个字符的振幅任意且不等，也允许任意多个独立相位源。只要全部源共用同一振幅轮廓、以正权非相干相加且公共质量平方移量非负，指定的 1 TeV 下型质量与 CKM 窗仍无解。对相位本身放宽到整个单位圆后，此排除依然成立。

## 模型与必要条件

沿用三个正交左手字符线和非简并、在字符基中对角的上型质量平方。下型有效质量平方为

$$
H=d_0 I+D\left(\sum_z a_z v(z)v(z)^\dagger\right)D^\dagger,
\qquad v(z)=(1,z,z^2)^T,
\quad |z|=1,\ a_z>0,\ d_0\ge0.
$$

$D$ 是任意复对角阵，与源无关。相位可来自任意数目的素数或独立连续变量。有限和的论证也覆盖有限总权的正测度积分。目标写成

$$
H=\lambda_1 I+\Delta G,\qquad
G=V\operatorname{diag}(0,\rho,1)V^\dagger,\quad
\Delta=\lambda_3-\lambda_1>0,\quad
\rho=(\lambda_2-\lambda_1)/\Delta.
$$

其中 $V$ 是标准 CKM，列按下型质量升序辨识。令 $\beta=(d_0-\lambda_1)/\Delta$。由于 $G$ 的最小本征值为零，$G-\beta I\succeq0$ 当且仅当 $\beta\le0$。物理条件同时要求 $\beta\ge-\lambda_1/\Delta$。

固定字符顺序 $(i,j,k)$，其中 $j$ 为中间字符。矩核 $\sum_z a_z v(z)v(z)^\dagger$ 是半正定 Toeplitz 阵，其三个对角为公共总权 $s_0=\sum_z a_z>0$。证书验证了整个目标盒中三个非对角矩元均非零。若核为零或任一 $D$ 项为零，相应非对角矩元必为零，故目标排除此情形。拟合时三项 $q_h=G_{hh}-\beta$ 都严格为正，且 $\Delta q_h=s_0|D_h|^2$。

将矩阵按自身对角归一后，两相邻相关模平方必须相等，即

$$
\frac{|G_{ij}|^2}{q_i q_j}
=\frac{|G_{jk}|^2}{q_j q_k}.
$$

定义 $A=|G_{ij}|^2$、$B=|G_{jk}|^2$，便有 $A(G_{kk}-\beta)=B(G_{ii}-\beta)$。在 $A\ne B$ 时，唯一可能的移量为

$$
\beta=\frac{BG_{ii}-AG_{kk}}{B-A}.
$$

交换两端同时交换 $A,B$ 及对应对角，所得 $\beta$ 不变。因此六个排列只需按三个中间指标检验。$A=B$ 的情形需另外满足 $A(G_{kk}-G_{ii})=0$，本证书的盒中 $B-A$ 远离零。

## 1 TeV 输入及区间证书

沿用双素数证书的四项角度边际区间。单位为弧度，采用包含全部端点的笛卡尔积。$\theta_{12}\in[0.22622,0.22786]$，$\theta_{23}\in[0.04233,0.04317]$，$\theta_{13}\in[0.00369,0.00385]$，$\delta\in[1.116,1.162]$。模型原层级 $\rho=1/2500$ 取独立的 ±1% 窗 $[0.000396,0.000404]$。 [双素数原证书](https://github.com/the-omega-institute/trureturing-experiments/blob/ee6bce472/experiments/ch39-omega-research/replay/ch39-three-character-prime-clock-cp.md) · [模型层级与路由](ch39-two-prime-mass-cp-routing.md) · [参考输入表 2](https://arxiv.org/html/2510.01312v2#Sx1.T2) · [标准 CKM 参数化](https://pdg.lbl.gov/2024/reviews/rpp2024-rev-ckm-matrix.pdf#page=1)

直接核对 arXiv:2510.01312v2 的表 2，$1\,\mathrm{TeV}$ 列给出 $y_d=(1.35\pm0.02)10^{-5}$、$y_s=(2.68\pm0.03)10^{-4}$、$y_b=(1.401\pm0.009)10^{-2}$。同尺度质量平方与 Yukawa 平方具有共同正比例因子，故

$$
0<\lambda_1/\Delta
=\frac{y_d^2}{y_b^2-y_d^2}
\le\frac{18769}{19376621231}<9.687\times10^{-7}.
$$

该表还独立给出 $\rho$ 的精确区间。由于 $(y_s^2-y_d^2)/(y_b^2-y_d^2)$ 随 $y_s$ 上升、随 $y_b,y_d$ 下降，两个端点均可由有理数算出。

$$
\rho\in\left[\frac{7003731}{19880981231},\frac{7326411}{19376622311}\right]
\subset(0.00035228,0.00037811).
$$

实测边际质量盒推出的 $\rho$ 与模型 ±1% 盒分离。下列证书分别使用这两个盒。各自取与 CKM 角矩形的直积，包含未知边际相关性的所有可能输入。 [既有质量表复算输入](ch39-six-mass-extremal-shape.py) · [参考输入表 2](https://arxiv.org/html/2510.01312v2#Sx1.T2)

使用 CKM 的第 2、3 列计算 $G=\rho V_s V_s^\dagger+V_b V_b^\dagger$。对每个盒直接验证三条 $G_{hh}>0$、三个 $|G_{hl}|^2>0$。固定两端按 $u,c,t$ 的自然次序，两个 $\rho$ 盒的分母可由同一组严格界包络。

| 中间指标 | $B-A$ |
| --- | --- |
| $u$ | $(1.29\cdot10^{-5},1.54\cdot10^{-5})$ |
| $c$ | $(0.00178,0.00187)$ |
| $t$ | $(0.00176,0.00185)$ |

Python-flint 0.9.0、Arb 192 位单线程计算以下严格区间。原模型全盒一次区间传播已验证原始宽界。再把四项 CKM 参数及 $\rho$ 各等分成四个闭段，覆盖 $4^5=1024$ 个子盒，逐盒认证两种输入。

| 中间指标 | 原模型全盒 $\beta$ | 原模型细分 $\beta$ | 表 2 质量比细分 $\beta$ |
| --- | --- | --- | --- |
| $u$ | $(-0.001648,-0.0004482)$ | $(-0.001238,-0.000783)$ | $(-0.001134,-0.000633)$ |
| $c$ | $(0.00000508,0.00001435)$ | $(0.00000786,0.00001124)$ | $(0.00000716,0.00001097)$ |
| $t$ | $(0.00001324,0.00002191)$ | $(0.0000160,0.00001887)$ | $(0.00001412,0.00001774)$ |

中间 $c,t$ 时 $\beta>0$ 与半正定冲突。中间 $u$ 时，若仅使用模型全盒，$\lambda_1/\Delta\le0.0004482$ 即排除，细分将充分排除条件提高至 $\lambda_1/\Delta\le0.000783$。实际质量表的上界远低于这两个阈值。使用表 2 的自身层级时，$\beta<-0.000633$，同样得到 $d_0/\Delta=\lambda_1/\Delta+\beta<0$。特别地，要求 $d_0=\lambda_1$ 时，两个盒的全部排列均失败。

## 非负矩核的充分性与负移量对照

若在任意目标点计算到 $\beta\le0$ 且三项 $q_h>0$，相邻归一相关模相等，则自由单位圆相位的正原子分解确实存在。证明如下。

按指定顺序令 $S=\operatorname{diag}(\sqrt{q_i},\sqrt{q_j},\sqrt{q_k})$，$C=S^{-1}(G-\beta I)S^{-1}$，其中 $G$ 按该顺序排列。$C$ 半正定，三个对角为一。取对角酉阵 $R$，其首项取一，其余两项分别递归选取，使 $(RCR^\dagger)_{01}$ 与 $(RCR^\dagger)_{12}$ 都成为共同非负实数。具体地，非零时取 $r_{h+1}=r_h C_{h,h+1}/|C_{h,h+1}|$，相邻两项均为零时可取任意相位。由于第二条上对角只有一个元素，$T=RCR^\dagger$ 是半正定 Toeplitz 阵。

设 $r=\operatorname{rank}T$，取 $T$ 的 Gram 分解 $T_{hl}=f_h f_l^\dagger$，其中 $f_0,f_1,f_2$ 是张成 $\mathbb C^r$ 的行向量。Toeplitz 条件给出 $(f_0,f_1)$ 和 $(f_1,f_2)$ 的二阶 Gram 阵相等，故 $f_0\mapsto f_1,f_1\mapsto f_2$ 定义了从前两向量张成空间到后两向量张成空间的良定义线性等距映射。这两空间的正交补维数相同，选取正交归一基将该映射延拓为整个 $\mathbb C^r$ 的酉矩阵 $U$（右作用于行向量）。

于是 $f_h=f_0U^h$，$T_{hl}=f_0U^{h-l}f_0^\dagger$。酉矩阵谱分解给出 $U=\sum_z zP_z$，其中 $|z|=1$，$P_z$ 是互相正交的谱投影。令 $a_z=\|f_0P_z\|^2\ge0$，则

$$
\sum_z a_z=1,\qquad T=\sum_z a_z v(z)v(z)^\dagger.
$$

删去零权后至多有 $r\le3$ 个不同相位。秩对每个秩一项之和给出反向下界，所以有效原子数恰为 $r$。满秩时 $r=3$，前三个 Gram 向量线性独立，酉延拓有一维正交补选择。秩亏时 $r=1$ 或 $2$，两相邻 Gram 向量已张成全空间。理由是若 $f_0,f_1$ 线性相关，单位范数及相同相邻内积使 $f_1,f_2$ 也线性相关，此时 $r=1$。故秩亏时等距映射在全空间上已确定，直接由其谱分解得到一或二原子。这给出了三阶截断三角矩问题的有限线性代数证明。最后取 $D=\sqrt\Delta\,S R^\dagger$，可恢复 $H=d_0 I+D T D^\dagger$，其中 $d_0=\lambda_1+\Delta\beta$。

因而在两种输入盒的中间 $u$ 排列中，允许负 $d_0$ 时，唯一偏置满足 $\beta<0$，矩核满秩，自由选择三个单位圆相位和正权即可精确分解目标；目标质量平方自身仍正定。这个对照揭示了受限模型缺少的自由度。若相位必须来自同一高度的指定实际素数钟，即使允许负偏置，也还需独立证明这些相位与矩权可以在真实算术输入上实现。

## 复算与第三问

在复算目录运行下述命令。脚本的所有输入端点为有理数，三角函数和复数矩元用 Arb 有向外包，分母、符号、覆盖盒数及输出界均由程序核对。普通 Python 与优化模式均执行核验。

~~~sh
python3 -B ch39-common-amplitude-prime-clock.py
~~~

[单文件证书](ch39-common-amplitude-prime-clock.py) · [完整复算包](../ch39-omega-math-replay.zip)

本结果属于第三问的有效味模型有限矩阵证书。冻结 RH 给出零点位置，原双钟、实际零点与有限素数相位之间的已证算术结论见既有复算。将相位放宽到整个单位圆已经排除该味模型，因此任何实际编号及任意有限素数子集也被排除。加入源依赖振幅、跨源非局部相干项或改变上型本征基，都会改变此处的动力学输入。仍需从同一主联络导出 Yukawa 顶角、质量与 CKM、真空和质子选择定则，并核对其共同规范背景。 [冻结 RH 说明](https://github.com/the-omega-institute/trureturing-books/blob/2402fc09e93ec21c87524cf612d4c2296c403411/books/omega-math/en/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology) · [冻结声明](https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json) · [原双钟联合极限](ch39-two-clocks-prime-phases.md) · [第三问与开放研究路线](https://github.com/the-omega-institute/trureturing-books/blob/f2ffbdbc34f6d73c3bc462e7770632d463fc364f/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#L99)
