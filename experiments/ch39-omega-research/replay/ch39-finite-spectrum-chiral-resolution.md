# 有限曲率能量频谱下，多少条标记格边可锁定连续手征指标？

固定第 39 章第二问的有向标记环面 $X=\mathbb R^4/\mathbb Z^4$、度量 $G=I_4-J_4/5$ 和单位 Haar 测度 $dx$。未知场是光滑 $SU(5)$ 联络，允许没有平行线分裂。参考取五线曲率 $(S,L,-S-L,S,-S)$，其中 $S=dx_1\wedge dx_2$，$L$ 的坐标分量依 $(12,13,14,23,24,34)$ 为 $(0,1,-1,1,-1,3)$。沿用所选参考的平坦扭转及其实际输运。给定归一化加权作用上界 $1290$、曲率能量密度坐标带宽 $B=0,1,2$ 和对齐后的完整边矩阵误差 $1/1000$，由有限格判据得到连续 Dirac 净指标 $+3$。一般曲率范数估计分别需 $9604,58564,262144$ 条标记正向边，计入 $SU(5)$ 迹零可用 $5184,58564,202500$ 条。每档都是所代入充分不等式首次成立的等分数。以下为书面推导与有理数复算。[固定曲率帽与完整格边判据](https://github.com/the-omega-institute/trureturing-experiments/blob/34ce527434e039c3f82de6319c0d80cea1b4ac30/experiments/ch39-omega-research/replay/ch39-curvature-cap-link-index.md) · [原加权作用预算](https://github.com/the-omega-institute/trureturing-experiments/blob/c4dab193e17c1f805f6bed0ed119bd16a869eab7/experiments/ch39-omega-research/replay/ch39-filtered-action-chiral-budget.md)

## 平移平均给出点态界

记反厄米曲率为 $\mathcal F=\nabla^2$，周归一化厄米曲率为 $F=i\mathcal F/(2\pi)$。在任意 $G$-正交标架中设
$$
e(x)=\sum_{a<b}\operatorname{tr}(F_{ab}^\dagger F_{ab})(x)\ge 0,\qquad
E=\int_X e(x)\,dx.
$$
这是曲率的 Hilbert–Schmidt 平方范数。迹为普通矩阵迹。标架旋转和规范共轭均保持 $e$。原作用 $E_B$ 这里写作 $E_{\rm W}$，以区分带宽 $B$。原 Wilson 权矩阵满足 $17I\le W_{\rm weight}\le117I$，故 $17E\le E_{\rm W}\le117E$。实际体积和弧度口径的作用是 $(2\pi)^2 E_{\rm W}/\sqrt5$。[固定 Wilson 权矩阵与两种单位](https://github.com/the-omega-institute/trureturing-experiments/blob/c4dab193e17c1f805f6bed0ed119bd16a869eab7/experiments/ch39-omega-research/replay/ch39-filtered-action-chiral-budget.md#同一作用与同一单位)

对整数 $m\ge1$ 令 $H_m=(m^{-1}\mathbb Z/\mathbb Z)^4$，并记
$$
A_m e(x)=m^{-4}\sum_{h\in H_m}e(x+h).
$$
频率 $k\in\mathbb Z^4$ 的角色在每个坐标的平移和为 $\sum_{j=0}^{m-1}\exp(2\pi i k_i j/m)$，在 $m\mid k_i$ 时为 $m$，其余由几何级数得零。因此平均只保留 $m\mathbb Z^4$ 上的频率。若 $e$ 是各坐标次数至多整数 $B\ge0$ 的 Fourier 多项式，取 $m=B+1$，保留的唯一频率为零，故对**每个偏移**都有
$$
A_{B+1}e(x)=\widehat e(0)=E,\qquad
e(x)\le (B+1)^4 E.
$$
最后一步只用平移和的各项非负以及 $0\in H_m$。对一般非负标量密度，常数是锐的。设 $P_m(s)=m^{-1}|\sum_{j=0}^{m-1}\exp(2\pi i j s)|^2$。它的次数为 $m-1$，积分为一，$P_m(0)=m$，故乘积 $\prod_{i=1}^4 P_m(x_i)$ 的积分为一且在原点取 $m^4$。锐性针对标量类，曲率密度另受联络约束。

更一般地，若已知
$$
\sum_{k\in m\mathbb Z^4\setminus\{0\}}|\widehat e(k)|\le\tau_m,
$$
则 $A_m e(x)=E+\sum_{k\in m\mathbb Z^4\setminus\{0\}}\widehat e(k)\exp(2\pi i k\cdot x)$，从而 $e(x)\le m^4(E+\tau_m)$。光滑周期密度的 Fourier 系数经分部积分按任意幂次衰减，所用级数绝对一致收敛。这个判据允许 $m\le B$ 或无限谱。也可直接把对所有 $x$ 的有限群和 $\sum_{h\in H_m}e(x+h)\le m^4(E+\tau_m)$ 作为输入，等和情形可取 $\tau_m=0$。如此，推出点态界只需非负性和这条群和条件。单一偏移的和只约束该轨道中的取值。

## 度量、弧度和格距

把 $F$ 当作从 $\bigwedge^2 T_xX$ 到厄米矩阵空间的实线性映射，目标用 Hilbert–Schmidt 范数。Cauchy–Schwarz 给出 $\|F(u,v)\|_{\rm HS}\le \sqrt{e(x)}\,|u\wedge v|_G$，而 $\|\cdot\|_{\rm op}\le\|\cdot\|_{\rm HS}$。所以弧度每 $G$-面积的逐点算子余质量上确界满足
$$
K_1\le 2\pi m^2\sqrt{E+\tau_m}\le 2\pi m^2\sqrt{1290/17+\tau_m}.
$$
对于 $SU(5)$，每个 $F(u,v)$ 迹零。若 $\lambda$ 是其绝对值最大的本征值，其余四个本征值和为 $-\lambda$，平方和至少为 $\lambda^2/4$。因此 $(\sqrt{4/5})\|F(u,v)\|_{\rm HS}$ 已控制算子范数，右端可再乘 $\sqrt{4/5}$。

固定参考在 $G$ 下的五个周归一二形式平方范数为 $(3,15,18,3,3)$，平方余质量为 $(3,15,15,3,3)$，故 $K_0=2\pi\sqrt{15}$。$G^{-1}=I_4+J_4$，每个单位坐标面的面积平方为 $3/5$。标记格每轴 $N\ge2$ 等分，含 $N^4$ 个顶点与 $4N^4$ 条正向坐标边。每个顶点指定一个酉识别 $U_v$，每条边 $v\to w$ 都使用这**同一组**识别比较实际平行输运，包括跨周期接缝的边。边矩阵误差是 $\|P_1(v,w)U_v-U_wP_0(v,w)\|_{\rm op}\le\delta$。取 $\eta=2\arcsin(\delta/2)$，所钉有限格判据要求
$$
\sqrt5\,\eta+\frac{3(K_0+K_1)}{4N^2}<\frac{\pi}{2}.
$$
在 $\delta=1/1000$ 时常数 $1-2\sqrt5\,\eta/\pi$ 为正。给定 $m,\tau_m$ 后，只需取最小的 $N\ge2$ 使
$$
N^2>\frac{3\big(\sqrt{15}+m^2\sqrt{\rho(1290/17+\tau_m)}\big)}
                  {1-2\sqrt5\,\eta/\pi},
\qquad
\rho=1\text{ 或 }4/5.
$$
若有更小的可信作用上界，可以替换 $1290$。标量取样的 $m$ 与输运格的 $N$ 各有定义。边数据须为完整矩阵的共同对齐证据。单边的迹或独立找出的共轭不能代入这个矩阵假设。[固定参考精确常数与格边判据](https://github.com/the-omega-institute/trureturing-experiments/blob/34ce527434e039c3f82de6319c0d80cea1b4ac30/experiments/ch39-omega-research/replay/ch39-curvature-cap-link-index.md)

在 $\tau_m=0$ 和 $m=B+1$ 时，复算用有理界双向夹住右端。每行核对 $(N-1)^2$ 严格小于下界且上界严格小于 $N^2$。

| $B$ | 每个偏移的标量项数 | 一般帽最小充分 $N$ | 顶点 | 正向边 | 迹零帽最小充分 $N$ | 顶点 | 正向边 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 1 | 7 | 2401 | 9604 | 6 | 1296 | 5184 |
| 1 | 16 | 11 | 14641 | 58564 | 11 | 14641 | 58564 |
| 2 | 81 | 16 | 65536 | 262144 | 15 | 50625 | 202500 |
| 3 | 256 | 21 | 194481 | 777924 | 20 | 160000 | 640000 |
| 4 | 625 | 26 | 456976 | 1827904 | 25 | 390625 | 1562500 |

平方根用整数开方给出有理间隔。用 $3<\pi<22/7$ 及 $\delta\le\eta\le\delta/(1-\delta^2/4)$ 夹住分母，后一个界来自对 $(1-u^2/4)^{-1/2}$ 在 $0\le u\le\delta$ 上积分。表给出此充分判据的阈值，实际联络或其他判据可能允许更粗的格。

## 行列式和自旋各自的作用

在同一取向下，格拼接判据给出光滑酉丛同构。它允许 $U_v$ 为 $U(5)$ 识别。若还要一个保所选行列式平凡化的丛同构，可在参考的一条线先乘以该同构行列式的逆，再复合同构。这个校正作用在丛同构上，无须取全局五次根。$SU(5)$ 条件同时提供上文的迹零范数改进和 $c_1=0$。固定自旋结构后，耦合 Dirac 指标来自 $\int_X\widehat A(TX)\operatorname{ch}(E_1)=\int_X\operatorname{ch}_2(E_1)$。切丛平凡使 $\widehat A$ 为一，故任一所选自旋结构给出同一指数。这里的自旋丛是旋量因子，曲率预算和五阶矩阵误差均在规范丛上，无需乘自旋维数。参考五线 Pfaffian 为 $(0,0,3,0,0)$，得 $\int_X\operatorname{ch}_2=+3=-\int_X c_2$。这是连续扭曲 Dirac 的净手征数，单个手征核的重数和格 Dirac 算子的指标须另行检验。

## 零指标、等作用与频谱见证

先用已钉逐边细管构造在平凡 $SU(5)$ 丛上复制任一给定有限标记图的全部参考输运。选共同顶点框架的行列式为一。边相位的前四项可各取实提升，第五项取其和的负值，所以复制保持迹零与行列式。薄管的 $E$ 可任意小。在图与管之外选三个互不相交的小开集，分别留给非交换扰动、作用调节和零曲率见证。[细管与等作用原构造](https://github.com/the-omega-institute/trureturing-experiments/blob/c4dab193e17c1f805f6bed0ed119bd16a869eab7/experiments/ch39-omega-research/replay/ch39-filtered-action-chiral-budget.md#积分作用精确相等的离壳反例)

令 $H=\sigma_3$、$J=\sigma_1$，用其左上 $2\times2$ 块嵌入五维厄米迹零矩阵。在第一个开集加联络一形式 $-i\epsilon\chi(y)(H\,dy_1+y_1J\,dy_2)$，其中实截断 $\chi$ 紧支撑且在原点邻域恒为一。此处 $\mathcal F_{12}(0)=-i\epsilon J$，$\nabla_1\mathcal F_{12}(0)=-2\epsilon^2[H,J]$。二者不交换。平行线分裂会使这两个矩阵同时对角，故 $\epsilon\ne0$ 时联络没有平行线分裂。把管做细并取小 $\epsilon$ 后，可使起始 $E_{\rm W}<1290$。在第二个开集加 $-2\pi i t\,\operatorname{diag}(\beta,-\beta,0,0,0)$，其中 $\beta$ 紧支撑且 $d\beta\ne0$。各曲率支撑分离，故 $E(t)=E(0)+2t^2\|d\beta\|_2^2$。对实际 Wilson 输运，常微分方程的参数连续性及一致权界保证 $E_{\rm W}(t)$ 连续。由 $E_{\rm W}(t)\ge17E(t)$ 与介值定理，某 $t>0$ 给出 $E_{\rm W}=1290$。边输运和第一处的非交换条件均保留。平凡丛的指标为零，而 $e$ 在第三个开集上为零且积分为正。有限 Fourier 多项式是实解析的，这样的 $e$ 因而不可能有有限坐标带宽。这个障碍适用于等作用、等完整有限图数据的光滑场。

还可在同一平凡丛上显式得到任意高的**有限**带宽。令 $q\ge1$ 为整数、$t>0$，$K=-i[H,J]/2=\sigma_2$，取全局周期联络
$$
\nabla=d-i\frac{\pi}{2}H\,dx_1-i\frac{t}{q}\sin(2\pi qx_1)J\,dx_2 .
$$
唯一曲率坐标分量为
$$
F_{12}=t\big(\cos(2\pi qx_1)J+(2q)^{-1}\sin(2\pi qx_1)K\big).
$$
在 $x_1=0$，$F_{12}=tJ$ 且 $\nabla_1 F_{12}=2\pi tK$，仍无平行线分裂。$\|dx_1\wedge dx_2\|_G^2=3$，$\operatorname{tr}(J^2)=\operatorname{tr}(K^2)=2$，$\operatorname{tr}(JK)=0$。所以
$$
e(x)=6t^2\big(\cos^2(2\pi qx_1)+(4q^2)^{-1}\sin^2(2\pi qx_1)\big).
$$
实际 Fourier 系数仅为 $\widehat e(0)=3t^2(1+1/(4q^2))$ 和 $\widehat e(\pm 2q,0,0,0)=\frac32 t^2(1-1/(4q^2))$，故最小坐标带宽为 $2q$。例如取 $q=5,t=1$，则零模为 $303/100$，两侧模各为 $297/200$。$m=3$ 的混叠和为零，$m=2$ 的绝对混叠尾为 $297/100$。对任意 $q$，$t=1$ 时 $E_{\rm W}\le117 E<1290$。随 $t$ 增大，实际加权作用连续且趋于无穷，因此也可调到 $1290$，两侧模仍非零。

此路线把独立施加或验得的物理带宽、混叠尾或有限群和条件转成可计算的标记格分辨率。十九点图自身没有提供这样的连续空间条件。第二问的物理应用还需说明主联络为何服从上述输入，以及如何取得共同顶点识别下的全边证据。

## 精确复算

在同目录或 ZIP 解包目录运行下列命令。输出与随包 JSON 逐字节相同。程序用整数和有理数复算固定度量、参考权与指标、各阈值的两端、Fejér 系数和模数滤波、非交换见证及周期例的频率。它调用原边相位公式，在每轴 6 与 7 等分的两档穷举参考接缝、面通量和迹零实提升。连续场结论和等作用的存在性分别由上述推导及介值定理给出。[复算程序](ch39-finite-spectrum-chiral-resolution.py) · [有理数证书](ch39-finite-spectrum-chiral-resolution.json)

~~~sh
python3 -B ch39-finite-spectrum-chiral-resolution.py
~~~
