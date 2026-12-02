# 固定素数 2、3 后，重选幅值能通过多少相位？

对原行字符 $0,1,2$，取 $S_{i,:}=(A_i,B_i\eta^i)$、$H=SS^*$ 和 $\eta=e^{i\gamma\log(3/2)}$。逐相位容许六个非负实幅值，整体正尺度自由。接受域同时要求 1 TeV 四角 $\theta_{12},\theta_{23},\theta_{13},\delta$ 进入 $[0.22622,0.22786]$、$[0.04233,0.04317]$、$[0.00369,0.00385]$、$[1.116,1.162]$，以及质量平方差比 $\rho\in[0.000396,0.000404]$。正谱宽归一后 $H$ 的谱为 $(0,\rho,1)$。[七枚单锚及原闭盒](ch39-seven-anchor-oriented-triangle.md)

交换两列再将第 $i$ 行乘 $\bar\eta^i$，把 $S$ 变成 $(B_i,A_i\bar\eta^i)$。列交换保持 Gram 矩阵，行重相位保持谱和包括有号 $J$ 在内的 PDG 读数。故存在某组幅值的判定可用折叠角 $\theta=\arccos(\operatorname{Re}\eta)\in[0,\pi]$ 表示。下表端点均为精确弧度。

| 状态 | 折叠角区间 |
| --- | --- |
| 任意非负实幅值排除 | $[0,0.746]$、$[1.020,1.112]$、$[2.169,\pi]$ |
| 有严格正实幅值见证 | $[0.758,1.013]$、$[1.120,2.160]$ |
| 未决 | $(0.746,0.758)$、$(1.013,1.020)$、$(1.112,1.120)$、$(2.160,2.169)$ |

证书在右端实际覆盖有理闭区间 $[2.169,3.142]$，整圆接缝从 $\pi$ 反射。整圆上已证可行 $2.590$ 弧度，已证排除 $2\pi-2.662$ 弧度（约 $3.62118530718$），未决 $0.072$ 弧度。七枚已计重实际零点的相位外包全部严格落在与旧判定相符的区间。第 9,246,927,185 枚折叠角约 $1.107383134$，整个 $[1.020,1.112]$ 排除带在它的左右分别延伸超过 $0.08738$ 与 $0.00461$ 弧度。[七枚编号的输入来源和有限计算边界](ch39-seven-anchor-oriented-triangle.md)

## 排除证书

目标矩阵为 $G=V\operatorname{diag}(0,\rho,1)V^*$。写 $D_i=G_{ii}>0$，归一相关矩阵为 $C_{ij}=G_{ij}/\sqrt{D_iD_j}$，令 $M_{ij}=1-|C_{ij}|^2$、$r_{ij}=1-2M_{ij}$，以及 $P=\operatorname{Im}(C_{01}C_{12}C_{20})>0$。目标的三项主子式是 $M_{ij}=\rho |V_{k0}|^2/(D_iD_j)$，其中 $k$ 为剩余一行。有号量 $P=\rho(1-\rho)J/(D_0D_1D_2)$。

源侧每行的归一自旋量写成 $(\cos(\alpha_i/2),\,\sin(\alpha_i/2)\eta^i)$，$0\le\alpha_i\le\pi$。记 $z_i=\cos\alpha_i$、$u_i=\sin\alpha_i$、$c=\cos\theta$、$s=\sin\theta$。由 Bloch 点的内积和定向体积得到

$$
r_{ij}=z_i z_j+u_i u_j\cos((j-i)\theta),\qquad
4P=s(2cu_0u_2z_1-u_0u_1z_2-u_1u_2z_0).
$$

对 $(i,j,k)$ 取 $(0,1,2),(1,2,0),(2,0,1)$，记 $s_{ab}=\sin((b-a)\theta)$、$c_{ab}=\cos((b-a)\theta)$。置 $Z=-\bar V_{i0}V_{j0}G_{kj}G_{ik}$。旧锚的 $E$ 恒等式推广为两个方向 $\epsilon=\pm1$ 的约束

$$
E_{\epsilon}=\epsilon s_{ij}(r_{ij}-r_{ik}r_{jk})-4c_{ij}P
=\frac{4\rho}{D_iD_jD_k^2}\operatorname{Im}\!\left(e^{i\epsilon(j-i)\theta}Z\right).
$$

目标计算来自伴随矩阵 $\operatorname{adj}(G)=\rho V_{:0}V_{:0}^*$。源侧展开同一式得到 $E_{\epsilon}=u_k F_\epsilon$。当 $1-\epsilon z_k>0$ 时，使用在允许极点连续的因子

$$
\begin{aligned}
F_\epsilon={}&\epsilon s_{ij} c_{ij} u_i u_j\frac{u_k}{1-\epsilon z_k}\\
 &+\epsilon s_{ij}(z_i z_j u_k-u_i u_j u_k c_{ik}c_{jk}
               -z_i u_j z_k c_{jk}-z_j u_i z_k c_{ik})\\
 &-c_{ij}(u_i z_j s_{ik}-u_j z_i s_{jk}).
\end{aligned}
$$

所选图内 $u_k\ge0$。若目标侧 $E_\epsilon$ 在整格严格定号，而源侧因子严格反号，则连 $u_k=0$ 的边界也排除。分母外包含零时跳过该方向，其余筛选仍覆盖该极点。

目标五轴各八等分，取得 $8^5=32768$ 个有向闭格，各自计算主子式、$P$ 和三个余子式的辐角。所有余子式的虚部严格负。每个相位闭格宽至多 $0.002$ 弧度，以 $\sin(\epsilon(j-i)\theta+\arg Z)$ 的区间判定目标符号。源侧二分三个极角，各轴最大深度 11。每个叶格都有一项主子式不相交、有号 $P$ 不相交或有向余子式矛盾。三段共 49,502 个排除叶格，其中 805 个以余子式排除。程序用直接构造的 Gram 矩阵独立核对循环排列及两个方向，检验 384 次有向恒等式。[原有向三角恒等式](ch39-seven-anchor-oriented-triangle.md)

## 可行证书

在可行带内选取公开 JSON 的七段参数。每一段固定一个严格在目标盒内的五元组，含原中心点和靠边界的四个内点。对每个 $0.001$ 弧度的闭格，求三个极角，使其 Bloch 点积严格匹配该目标的三个 $r_{ij}$。程序以中点近似解 $a$ 和近似逆雅可比 $B$ 构造 $x\mapsto x-Bf_\theta(x)$。其中 $f_\theta$ 为三个点积减目标的向量。对每个相位格，在同一个以 $a$ 为中心、半径为 $R_i>0$ 的闭盒中，有向验证

$$
 |(Bf_\theta(a))_i|+
 \sum_j |(I-BD_x f_\theta(x))_{ij}|R_j < R_i.
$$

该映射送闭盒入其内部，并在按半径加权的无穷范数下严格收缩。矩阵 $B$ 可逆，故每个相位都有一个可由迭代得到的根，且三个极角严格在 $(0,\pi)$ 内。区间另验 $P>0$。两个归一相关矩阵具有相同的三个边模。由于秩二，三边闭路的实部由这三个模确定。虚部的绝对值由三边积模及其已知实部确定，正号使整个闭路复数与目标一致。三个边非零，逐行单位相位可以对齐两条边，剩下一条由闭路复数对齐。

于是 $A_i=\sqrt{D_i}\cos(\alpha_i/2)$、$B_i=\sqrt{D_i}\sin(\alpha_i/2)$ 给出严格正的见证，由行重相位复现固定目标的五项读数。不同相位格可使用不同根或不同内点，因此两段可行带包含多个局部参数族。七段合计 1,309 个闭格，最小的严格入盒余量大于 $1.33\times10^{-4}$ 弧度。反射到负相位时交换对应两列。

固定幅值的两条额外内弧都以有向一阶导数及格中心读数逐格验证四角、$\rho$、正谱间隙和有号 $J$。程序用二列的二阶子式直接算谱积及零谱投影对角，用有序非零谱的投影对角和 $J$ 回读四角。最后一个角用两个有向半平面判定。表中 $\arg\eta$ 为带符号主相位，使用原来锚点的列次序。

| 固定见证编号 | $A$ | $B$ | 通过的 $\arg\eta$ 内弧 |
| ---: | --- | --- | --- |
| 8,533,062,591 | (10,50,342) | (11,107,2483) | $[1.371235,1.398500]$ |
| 2,852,211,511 | (6,57,1293) | (5,25,232) | $[-1.483950,-1.482400]$ |

## 按实际零点计重的渐近比例

令 $N(T)$ 计 $0<\gamma\le T$ 的全部非平凡零点及其解析重数。对每个正整数 $m$，$x=(3/2)^m$ 非整数，故 $\Lambda(x)=0$。既有 Landau 纵坐标公式使 $\sum_{\gamma\le T}e^{im\gamma\log(3/2)}/N(T)$ 趋于零。负频率取共轭。Weyl 判据给出单位圆 Haar 等分布。既有无条件纵坐标估计足以得到此极限。按冻结 RH 把全部非平凡零点识别为临界线零点时，同一比例适用于临界线序列。每个有限编号继续使用独立计重和 Hardy 护栏。各指定相位弧给出渐近筛选比例与无限多枚编号的存在性，逐号首返仍需有限零点筛。[固定频率、计重和无条件余项](ch39-landau-ordinate-density-correction.md) · [冻结 RH][rh]

逐编号可重选形状时，比例下界为 $2.590/(2\pi)$，上界为 $2.662/(2\pi)$，向外舍入为 $[41.221130\%,42.367046\%]$。任何一组统一固定的幅值，在镜像相位上 $P$ 反号，因此每对镜像最多一侧通过。统一固定形状的比例至多 $2.662/(4\pi)<21.183523\%$。上表固定见证各自的比例至少 $0.4339359\%$、$0.0246690\%$。交换列可给另一套固定形状。每套固定幅值的下界只计它自身的见证弧。

这些界也可写成自然密度界。固定或自由形状的接受相位集合均可表示为半代数集。把 PDG 的正弦、余弦置于单位圆上的指定闭弧，引入行单位相位和正谱宽，写成 Gram 矩阵等式，再投影到 $(\operatorname{Re}\eta,\operatorname{Im}\eta)$。这些闭弧的端点坐标作为实常数。半代数圆子集是有限弧和点的并，故 Weyl 等分布给出密度。这里的严格有向证书给出其长度的上下界。

冻结 RH 给出全局零点位置。Omega Math 口径下，闭格、见证和具名高度护栏是有限证据。1 TeV 输入、两源行模型及允许重选的形状是物理设定。第 2,852,211,511 枚的自然连续幂和 609 自由 Wilson 真空排除仍适用。$(29,443)$ 的自然幂与正定核采用另一组模型输入。统一的微观作用如何选出幅值、半周 Wilson 真空、规范背景与运行尺度，仍是第 39 章的开放问题。[原自然味谱和 609 排除](ch39-six-actual-gauge-flavor-closure.md) · [Omega Math 的 RH 证据边界][omega] · [研究地图](../README.md#统一问题研究图谱)

## 复算

在 replay 目录或复算包解压后，使用 Python 3.12.13、python-flint 0.9.0 和 FLINT 3.6.0。程序固定 176 位精度，检查原单锚输入及其复用程序的 SHA-256。通用 JSON 有向端点以 $10^{18}$ 为分母，区间分子另由各自的相位分母解释。上一批已完成的 30 路并发有独立记录，统计对应固定自然核首返计算。[30 路同工作树记录](ch39-frozen-natural-coherent-kernel-first-return-runners.json)

~~~sh
python3 -B ch39-free-two-prime-phase-circle.py > recomputed.json
cmp ch39-free-two-prime-phase-circle.json recomputed.json
~~~

[有向 JSON](ch39-free-two-prime-phase-circle.json) · [Arb 复算](ch39-free-two-prime-phase-circle.py) · [复算包](../ch39-omega-math-replay.zip)

[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/2402fc09e93ec21c87524cf612d4c2296c403411/books/omega-math/en/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
