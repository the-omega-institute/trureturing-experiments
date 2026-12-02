# 七枚实际零点的固定双素数单锚判定

固定素数 $(2,3)$、PDG 行次序 $(u,c,t)$、字符 $(0,1,2)$ 及原相位方向，允许每个编号独立选择六个任意非负实振幅。在七枚指定实际零点中，恰有两枚可满足全部 1 TeV 五维闭盒。第 9,246,927,185 枚的最后一个排除由有向球面三角形给出，其源侧与观测侧的一个余子式不变量异号。[复算程序](ch39-seven-anchor-oriented-triangle.py) · [有向证书](ch39-seven-anchor-oriented-triangle.json)

## 输入和单锚结果

取 $\eta=\exp(i\gamma\log(3/2))=c+is$，其中 $\gamma$ 是指定实际正零点的纵坐标。消去共同逐行相位后设 $S_{i,:}=(a_i,b_i\eta^i)$，$H=SS^\dagger$，$a_i,b_i\ge0$。共同正尺度及质量平方移量不影响五项读数。目标在重谱差归一化、公共质量移量消去后为 $G=V\operatorname{diag}(0,\rho,1)V^\dagger$（允许逐行重相位）。$V$ 采用原 PDG 参数化。

| 1 TeV 输入 | 闭盒 |
| --- | --- |
| $\theta_{12}$ | [0.22622, 0.22786] |
| $\theta_{23}$ | [0.04233, 0.04317] |
| $\theta_{13}$ | [0.00369, 0.00385] |
| $\delta$ | [1.116, 1.162] |
| $\rho=(m_s^2-m_d^2)/(m_b^2-m_d^2)$ | [0.000396, 0.000404] |

前四项为弧度。$\rho$ 为独立选择的模型质量差比输入。[原闭盒与源角色](ch39-integer-prime-clock-ckm.md)

| 实际编号 | 判定 | 证据 |
| ---: | --- | --- |
| 1 | 排除 | 32 等分的三个 $z_i$ 闭区间，无剩余格 |
| 1,665,780,304 | 排除 | 16 等分，无剩余格 |
| 2,852,211,511 | 可行 | $A=(6,57,1293)$、$B=(5,25,232)$ |
| 8,533,062,591 | 可行 | $A=(10,50,342)$、$B=(11,107,2483)$ |
| 9,246,927,185 | 排除 | 定向余子式异号 |
| 11,261,467,729 | 排除 | 8 等分，无剩余格 |
| 17,407,131,733 | 排除 | 16 等分，无剩余格 |

两组严格正整数见证分别在对应编号上独立通过全部五项闭区间，有号 $J$ 分别约为 $3.3319418449143\times10^{-5}$ 和 $3.2863130660585\times10^{-5}$。程序重算五项谱读数及有号 $J$。见证来自早先各自的幅值筛选，原最小最大系数结论见两份专项报告。[第 2,852,211,511 枚](ch39-2852211511-two-prime-ckm.md) · [第 8,533,062,591 枚](ch39-integer-prime-clock-ckm.md)

## 归一化几何与有向余子式

观测盒中 $D_i=G_{ii}>0$ 且 $0<\rho<1$，因此源侧的每个行范数也严格正。将每个源行除以其范数后，可唯一写成 $(\cos(\alpha_i/2),\sin(\alpha_i/2)\eta^i)$，其中 $\alpha_i\in[0,\pi]$，包括一个振幅为零的边界。记 $z_i=\cos\alpha_i$、$u_i=\sin\alpha_i$ 和 Bloch 向量 $n_i=(u_i\cos(i\theta),u_i\sin(i\theta),z_i)$，$e^{i\theta}=\eta$。对归一相关矩阵 $C_{ij}=H_{ij}/\sqrt{H_{ii}H_{jj}}$，令

$$
M_{ij}=1-|C_{ij}|^2,\qquad r_{ij}=n_i\cdot n_j=1-2M_{ij},
\qquad P=\operatorname{Im}(C_{01}C_{12}C_{20}).
$$

投影矩阵 $\Pi_i=(I+n_i\cdot\sigma)/2$ 为对应二分量自旋量的秩一投影。由于 $C_{ij}$ 是行向量乘共轭行向量，闭路 $C_{01}C_{12}C_{20}=\operatorname{tr}(\Pi_0\Pi_2\Pi_1)$。用 Pauli 矩阵乘法即可得到

$$
C_{01}C_{12}C_{20}=\frac{1+r_{01}+r_{02}+r_{12}-i\det(n_0,n_1,n_2)}{4}.
$$

故 $\det(n_0,n_1,n_2)=-4P$。在原两源方向下展开行列式，

$$
\begin{aligned}
r_{ij}&=z_i z_j+u_i u_j\cos((j-i)\theta),\\
4P&=s(2cu_0u_2z_1-u_0u_1z_2-u_1u_2z_0).
\end{aligned}
$$

这些式子保留闭路的符号及主子式。目标侧则由 $\operatorname{adj}(G)=\rho V_{:0}V_{:0}^\dagger$ 和 Jarlskog 恒等式得到

$$
M_{ij}=\frac{\rho|V_{k0}|^2}{D_iD_j},\quad k=3-i-j,\qquad
P=\frac{\rho(1-\rho)J}{D_0D_1D_2},\qquad
J=s_{12}s_{23}s_{13}c_{12}c_{23}c_{13}^2\sin\delta.
$$

五轴各二等分取得三个 $M_{ij}$ 的向外有理包围，用全盒直接区间运算包围 $P$。所得区间（分母 $10^{18}$ 的有向端点见 JSON）分别包含于 $(0.36742,0.43922)$、$(0.56380,0.61357)$、$(0.16795,0.17716)$ 及 $(0.15003,0.19024)$。四枚简单排除把 $[-1,1]$ 等分，以 $u_i=\sqrt{1-z_i^2}$ 的精确端点范围外包每一格，检查三项 $M_{ij}$ 和 $P$ 是否与目标外包相交。只在不相交时排除。上表四枚在对应分割下无格留下，覆盖非负振幅边界。

对仍无法用上述四项筛掉的第 9,246,927,185 枚，考虑逐行重相位不变量

$$
E=s(r_{01}-r_{02}r_{12})-4cP.
$$

在目标侧定义 $Z=-\bar V_{00}V_{10}G_{21}G_{02}$。余子式
$\rho V_{10}\bar V_{00}=G_{12}G_{20}-G_{10}D_2$，直接代入得

$$
\frac{\rho Z}{D_0D_1D_2^2}
=\overline{C_{01}C_{12}C_{20}}-|C_{12}|^2|C_{02}|^2
=\frac{r_{01}-r_{02}r_{12}}{4}-iP,
$$

因此

$$
\operatorname{Im}(\eta Z)=\frac{D_0D_1D_2^2}{4\rho}E.
$$

所有比例因子严格正。该恒等式对秩二三行 Gram 矩阵与任意指定单位相位适用，允许用有向余子式的半平面约束加强三条边长和定向体积筛选。程序另取固定种子下 64 组有理立体投影参数及有理单位相位，直接构造两分量自旋量、Gram 矩阵和 Bloch 行列式，独立核验符号、余子式和下一节的因式分解，数值差的绝对值均小于 $10^{-40}$。恒等式的证明来自上述代数。

## 第 9,246,927,185 枚的严格异号

观测侧将五维闭盒每轴四等分，共 $4^5=1024$ 个闭格。对每格直接计算 $\operatorname{Im}(\eta Z)$ 的 Arb 外包。所有上界严格负，统一上界为 $-62951453850/10^{18}<-6.29\times10^{-8}$。故 $E<0$。

源侧把每个 $\alpha_i\in[0,\pi]$ 等分为 64 个闭格。先以三条 $M_{ij}$ 和 $P$ 筛选全域。仅 20 个格留下，格指标范围分别为 $27\ldots30$、$44\ldots46$、$60\ldots63$（从 0 起计）。这些格中 $1-z_2>0$，故可以使用南极处连续的变量 $q=u_2/(1-z_2)$。在 $0<\alpha_2\le\pi$ 上令 $c_2=2c^2-1$。利用 $1-z_2^2=u_2^2$ 直接展开 $E$，得到

$$
\begin{aligned}
E&=s u_2 F,\\
F&=u_2z_0z_1+u_0u_1c(q-u_2c_2)
   +z_0u_1c(1-z_2)-u_0z_1(z_2c_2+2c^2).
\end{aligned}
$$

全部 20 格上 $F\ge650734801668607140/10^{18}>0.6507$，且该零点的相位有 $s>0$。在 $0<\alpha_2<\pi$ 时 $E>0$。剩余闭域的南极 $\alpha_2=\pi$ 上 $u_2=0$、$q=0$，仍有 $E=0$。北极 $\alpha_2=0$ 已被原四项筛选排除，因式分解在那里无须使用。于是每个可能源 $E\ge0$，与观测侧严格负矛盾。源侧允许六幅的任何非负比例及闭盒边界，故完成七枚单锚的五排除、二可行、零未决判定。

## 有限算术和物理范围

本次相位输入复用两份公开的实际零点隔离证书中的内二进区间、外盒累计全临界带计重和 Hardy 异号记录，核对其文件 SHA-256、计重增量和内外盒包含关系。首零点由 Arb 重算，高编号的计重和 Hardy 符号沿用已验证输出。冻结 RH 给出全局零点位置，具体编号和相位来自这些有限算术护栏。[自然双源五枚的原编号证书](ch39-natural-coherent-two-prime-five-zeros.md) · [六枚实际规范候选的原编号证书](ch39-six-actual-gauge-flavor-closure.md) · [冻结 RH][rh] · [OMEGA MATH 的 RH 证据边界][omega]

上述二可行见证在不同实际编号分别重选幅值。自然 $(29,443)$ 的幂幅与跨源相干核是另一模型。原自然连续幂和 609 真空在第 2,852,211,511 枚的排除仍适用，规范交汇另依赖原五塔背景与顶初值选择。共用同一六幅形状的两锚问题，以及从同一微观作用选定 Wilson 角、尺度和味幅，均需另外的约束或证据。[原规范与真空限制](ch39-2852211511-two-prime-ckm.md)

## 复算

在公开 replay 目录或复算包解压根，以 Python 3 和 python-flint 0.9.0 执行。区间精度 176 bit，JSON 使用分母 $10^{18}$ 的有向整数端点。正常与优化模式输出逐字节一致。

~~~sh
python3 -B ch39-seven-anchor-oriented-triangle.py |
    cmp - ch39-seven-anchor-oriented-triangle.json
python3 -B -O ch39-seven-anchor-oriented-triangle.py |
    cmp - ch39-seven-anchor-oriented-triangle.json
~~~

[可执行证书](ch39-seven-anchor-oriented-triangle.py) · [有向 JSON](ch39-seven-anchor-oriented-triangle.json) · [复算包](../ch39-omega-math-replay.zip)

[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/2402fc09e93ec21c87524cf612d4c2296c403411/books/omega-math/en/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
