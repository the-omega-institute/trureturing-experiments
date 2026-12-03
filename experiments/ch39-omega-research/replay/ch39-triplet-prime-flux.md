# 接地球壳的三个素数能否把真空推到三通量？

把同一个最低磁能带三次探针在素数 \(11,17,19\) 上的读数按块秩各取 \(1/3\)，并使用高度 \(2048\) 内的全部 \(1561\) 个正黎曼零点。在正通量基线 \(F_N=9N+\kappa^2/2\) 和单位探针耦合下，固定相位、放开共同相位及其热平衡都唯一选择一通量。三通量虽然给出最低的带符号探针读数，单位耦合能提供的能量降低差只有约 \(0.046\)，而经典能隙为 \(18\)。[固定校准](ch39-triplet-prime-flux-calibration.json) · [区间证书](ch39-triplet-prime-flux.json)

## 从壳谱到同一个探针

十九点贝伦德壳钉住唯一的坐标置换不动点后，一重底模的本征值为 \(1\)。在 36 个谱比窗中，只有 \(11/1,17/1,19/1\) 含素数幂，三个终点能级各为三重。若 \(E_j\) 是接地算子的 \(j\) 本征空间，正向的每个块 \(\operatorname{Hom}(E_1,E_p)\) 上，虚次幂共轭作用为 \(p^{i\gamma}\) 乘单位算子。对这三个块的直和取归一化迹，权重为 \(m_1m_p/\sum_q m_1m_q=1/3\)。两方向合计时各块秩同时倍增。显式公式的素数项用来解析窗口支撑，所取权重来自该支撑上的普通归一化迹。全局缩放接地图动能不改变谱比。这个算术选择使用指定的极点边界和谱窗。 [36 窗与块秩](https://github.com/the-omega-institute/trureturing-experiments/blob/0f66ffb57accee8b1a209ce261d3259de86f0de1/experiments/ch39-omega-research/replay/ch39-grounded-shell-prime-transitions.md) · [极点参考](https://github.com/the-omega-institute/trureturing-experiments/blob/0f66ffb57accee8b1a209ce261d3259de86f0de1/experiments/ch39-omega-research/replay/ch39-pole-dirichlet-prime.md)

沿用周期自旋、两平方因子和常曲率联络。对正整数 \(N\)，用最低磁能带投影 \(P_N(\theta)\) 和 \(M=e^{2\pi iX}\) 定义 \(D_N=P_N(\theta)MP_N(\theta)\)。\(D_N^3\) 的归一化迹含有限字符和 \(\frac1N\sum_{j=0}^{N-1}e^{2\pi i3j/N}\)，只在 \(N=1,3\) 留下信号。每个素数都取 \(\theta=\gamma\log p+\phi\)，三次探针各自算完后作线性平均。全部素数和零点共用一个相位 \(\phi\)。写 \(S_{p,h}=\sum_{0<\gamma\le T} e^{-ih\gamma\log p}\)，则
\[
 R_N(\phi)=\Re\big(e^{-3i\phi/N} C_N\big),\qquad
 C_N=\frac{2}{T}e^{-3\pi/(2N)}\sum_{p=11,17,19}\frac{S_{p,3/N}}{3}
 \quad (N=1,3).
\]
其余正整数 \(R_N=0\)。\(2/T\)、高斯因子和每个零模空间的 \(1/N\) 迹归一化沿用原单素数模型。这个归一化给出无量纲读数。写入能量时使用同一个实系数 \(\eta\)，本次在零点求和前固定 \(\eta=1\)，单位为 \(4\pi^2/e^2\)。 [三次探针与能量单位](https://github.com/the-omega-institute/trureturing-experiments/blob/7ae6603ce787cdae5de1ce94f308bb7e39c05231/experiments/ch39-omega-research/replay/ch39-prime-cubic-flux-selector.md) · [基线推导](https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-vortex-flux-selection.md)

| \(p\) | \(S_{p,1}\) 近似值 | \(S_{p,3}\) 近似值 |
| --- | --- | --- |
| 11 | \(-234.444929867-0.854933544i\) | \(-5.205221715+10.193859648i\) |
| 17 | \(-221.879892429-0.683087289i\) | \(-6.106711704-0.234922456i\) |
| 19 | \(-219.714682774-0.120145442i\) | \(-23.983573566-40.771453352i\) |

证书在 \(10^{-12}\) 网格上向外包住六个复和的实、虚部。加权后 \(C_1\approx-0.000103212829-0.000090103450i\)，\(C_3\approx-0.045747007132-0.000112206674i\)。一通量的相位弛豫必须在复和之后取 \(|C_1|\)，这样保留了跨素数的相消。 [各和及复系数证书](ch39-triplet-prime-flux.json)

## 固定相位、自由相位与热平衡

在 \(0<\kappa\le6\)、单位四体积和无凝聚区间，经典最小能量是 \(F_N=9N+\kappa^2/2\)。记 \(A_N=|C_N|\)，取 \(\eta\ge0\)。固定 \(\phi=0\) 给能量 \(F_N+\eta\Re C_N\)。允许每个扇区的一个共同 \(\phi\) 达到极小，给 \(F_N-\eta A_N\)。以哈测度对该共同角热积分、各扇区取相同额外统计权重，则自由能是 \(F_N-\beta^{-1}\log I_0(\beta\eta A_N)\)，其中 \(\beta>0\)。积分只留下振幅，因为 \(3/N\) 在活跃扇区为正整数。 [单素数共同相位积分](https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-flux-origin-integral.md)

三种比较里一通量都至多为 \(F_1\)，因而严格压过二通量和所有 \(N\ge4\)。三通量唯一最低的临界值由它与一通量的交点决定。固定相位的交点为 \(18/(\Re C_1-\Re C_3)\)，自由相位极小的交点为 \(18/(A_3-A_1)\)。热平衡令 \(L(t)=\log I_0(t)\)，交点满足
\[
 \eta\int_{A_1}^{A_3}L'(\beta\eta a)\,da=18.
\]
\(L'\) 是均匀圆上 \(\cos\phi\) 在指数倾斜测度下的均值，其导数为严格正的方差。\(L'\) 随 \(t>0\) 从零增至一，所以左边随 \(\eta>0\) 严格增加、无上界，并严格小于 \(\eta(A_3-A_1)\)。由此得到唯一热平衡阈值，且随着 \(\beta\) 趋于无穷降到自由相位极小的阈值。

| 处方 | \(\eta=1\) 时三通量减一通量 | 三通量胜出的临界 \(\eta\) 开区间 |
| --- | ---: | --- |
| 固定 \(\phi=0\) | \(17.954356206\) | \((394.358100039,394.358100040)\) |
| 自由 \(\phi\) 极小 | \(17.954389864\) | \((394.649123166,394.649123167)\) |
| 自由 \(\phi\) 热积分，\(\beta=1\) | \(17.999476873\) | \((446.408152443,446.408152444)\) |

每行在交点上并列，超过交点时三通量唯一最低。单位耦合时，对任意共同 \(\phi\)，三通量减一通量大于 \(17.954115846063\)。即使改变三个非负权重，只要权重和为一，三角不等式仍给 \(A_1+A_3\le (2\cdot1561/2048)(e^{-3\pi/2}+e^{-\pi/2})<0.330588804656\)，所以同一耦合都无法补足能隙 \(18\)。这里的有限截断是原探针的输入，求和覆盖该截断内全部正零点。 [能隙与严格阈值](ch39-triplet-prime-flux.json)

## 证据与四问范围

这是对指定正通量模型的书面推导和有向区间复算。它约束第二问的通量排序。归一化极点迹给出了算术权重，能量系数 \(\eta\)、实际零点取样以及共同相位测度仍是模型输入。在无源均匀常曲率连续统模型中，磁平移的 Ward 恒等式使实谱对常平直角独立。获得这里的三次响应仍需从主联络导出相应空间谐波及其符号、系数和反作用。选定物理真空还须比较零通量、反向通量及相互作用手征测度。原四问中的镜像排除、规范交点与希格斯质量、味层级与质子稳定性、引力传播子与尺度均需各自的同作用推导。 [均匀模型的 Ward 恒等式](https://github.com/the-omega-institute/trureturing-experiments/blob/0f66ffb57accee8b1a209ce261d3259de86f0de1/experiments/ch39-omega-research/replay/ch39-homogeneous-holonomy-ward.md) · [原四问](https://github.com/the-omega-institute/trureturing-experiments/blob/0f66ffb57accee8b1a209ce261d3259de86f0de1/experiments/ch39-omega-research/README.md#统一问题研究图谱)

## 复算

在复算目录中使用 Python 3.12 与 \(\texttt{python-flint}=0.9.0\)。程序核对两份固定上游证书的 SHA-256、独立截断零点计数和第 1562 枚正零点，重放原素数 19 的四个读数区间，并以 Arb 区间判断热交点两端的符号。 [复算源码](ch39-triplet-prime-flux.py)

~~~sh
python3 -B ch39-triplet-prime-flux.py | diff - ch39-triplet-prime-flux.json
~~~
