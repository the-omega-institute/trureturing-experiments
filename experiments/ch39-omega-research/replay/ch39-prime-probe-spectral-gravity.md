# 实际素数探针的两个谱矩给出多大的裸引力曲率？

取第 11431 枚正黎曼零点、素数 19 和十九点贝伦德壳的原双弦钟。将原七权平坦磁通模型的实谐波零模压缩当作有限内谱，接到四维欧氏乘积 Dirac 谱作用上。对任意正热混合 \(f\) 且 \(f(0)=1\)，消去两项局部引力系数中的显式截止幂次后，一权一计的 21 模给出尖锐下确界 \(18\pi/21>2.69\)。恢复原色重数的 45 模给出 \(18\pi/45>1.25\)。两个下界均排除本候选作用以这两项裸系数直接得到 \(G_N\Lambda_{\rm cos}\sim10^{-122}\)。有限相对截止的锐界还依赖实际零点生成的谱。[固定七权实谐波谱][splitting] · [色重数与五个表示][weights]

## 由同一个作用读出两个系数

采用 \(\hbar=c=1\)，记 \(Q>0\) 为有质量量纲的共同截止。取闭四维 Riemann 自旋流形 \(X\)，外部普通复 Dirac 迹含四个自旋分量，内部有限自伴块记为 \(L\)。乘积 Dirac 平方为
\[
\mathcal D^2=D_X^2\otimes 1+1\otimes L^2 .
\]
取无独立裸曲率项和体积项的欧氏谱作用
\[
S_Q=\operatorname{Tr} f(\mathcal D^2/Q^2),\qquad
f(u)=\int_{(0,\infty)}e^{-tu}\,d\nu(t),\qquad
w=\nu((0,\infty))=f(0)>0 ,
\]
其中 \(\nu\) 是有限正测度，\(\int t^{-2}\,d\nu(t)<\infty\)。第一和第二逆时矩均有限。若 \(L\) 的平方本征值为 \(m_i^2\)，设
\[
H_Q(t)=\sum_{i=1}^{d}e^{-t m_i^2/Q^2},\qquad
J_j=\int t^{-j}H_Q(t)\,d\nu(t)\qquad (j=0,1,2).
\]
曲率采用圆球为正的符号。Lichnerowicz 式 \(D_X^2=\nabla^*\nabla+R/4\) 和热核局部系数 \(E+R/6=-R/12\) 给出
\[
S_Q\big|_{1,R}=\int_X dV\,(B-A R),\qquad
A=\frac{Q^2J_1}{48\pi^2},\qquad B=\frac{Q^4J_2}{4\pi^2}.
\]
这里保留外部体积与线性标量曲率两项，内部质量依赖在两项中均完整保留。与 \((16\pi G_N)^{-1}\int_X(-R+2\Lambda_{\rm cos})\,dV\) 匹配，得到
\[
G_N=\frac{3\pi}{Q^2J_1},\qquad
\Lambda_{\rm cos}=6Q^2\frac{J_2}{J_1},\qquad
\boxed{G_N\Lambda_{\rm cos}=18\pi\frac{J_2}{J_1^2}.}
\]
这里的 \(\Lambda_{\rm cos}\) 是作用中与 \(R\) 同量纲的参数，采用未约化普朗克长度 \(\ell_P^2=G_N\)。结果属于经典欧氏谱作用的局部系数。用物质超迹、量子行列式或独立局域项计算时，两项的权重须重新推导。[Vassilevich 热核综述，式 (2.2)、(4.26) 和 (4.27)][heat]

## 对实际谱的锐界

写 \(m_i=s\,\sigma_i\)，其中 \(s>0\) 是把无量纲探针接入作用的共同质量单位。记 \(y=t(s/Q)^2\)、\(Z(y)=\sum_i e^{-y\sigma_i^2}\)。对每一条实际配置，若 \(\nu\) 的支撑满足 \(y\ge y_0\ge0\)，则
\[
J_1^2\le J_0J_2,\qquad J_0\le w Z(y_0),\qquad
\boxed{G_N\Lambda_{\rm cos}\ge \frac{18\pi}{w Z(y_0)}.}
\]
第一式是对正测度 \(H_Q\,d\nu\) 的 Cauchy–Schwarz。等价地，\(J_2/J_1^2\) 为 \(1/J_0\) 乘上 \(1+\operatorname{Var}(t^{-1})/\mathbb E(t^{-1})^2\)，其中期望取归一化测度 \(H_Q\,d\nu/J_0\)。两矩取自同一分布。多热时间混合使方差项严格为正。

实际谱的 \(\sigma_i\) 全为正，故 \(Z\) 严格递减。若 \(y_0>0\) 且允许端点，单原子 \(\nu=w\delta_{y_0(Q/s)^2}\) 达到右端，两步不等式同时取等。若只允许 \(y>y_0\)，由单原子逼近端点得到同一下确界。放开相对截止得到 \(18\pi/(wd)\)，可固定 \(t=1\) 并令 \(Q/s\to\infty\) 逼近。由于实际的 \(\sigma_i>0\)，每个有限 \(Q/s\) 的值都严格高于这个下确界。固定 \(f\) 的形状时，以上仍是下界，达到性还取决于该形状是否为单热原子。

对于实际零点 \(\gamma=\gamma_{11431}\)，令
\[
\phi=\gamma\left(\arccos(1-724/1734)-\arccos(1-244/1734)-\tfrac13\log 19\right).
\]
按原模型每条 \((q,k)\) 权线的三个 \(\sigma_i\) 为
\[
\exp\left(-\frac{2\pi}{3\sqrt{16+k^2}}\right)
\left|\cos(\phi+2\pi j/3)\right|,\qquad j=0,1,2 .
\]
七条权线按原顺序取重数 \((3,3,1,1,3,3,1)\)。夸克双重态 \(Q\) 的两个弱权各三份，轻子双重态 \(L\) 的两个弱权各一份，\(u^c,d^c\) 各三份，\(e^c\) 一份。表中 \(y_0=1\) 指定热时间与两尺度的相对条件，用来核对公式。全域下确界适用于任何 \(s/Q\)。[原谱与相位][splitting] · [权线与重数][weights]

| 内谱普通迹 | \(w=1\) 的全域下确界 | \(w=1,\ y\ge1\) 的锐界开区间 | \(w=1\)，\(y=1,2\) 等权混合的开区间 |
| --- | --- | --- | --- |
| 21 模 | \(6\pi/7\) | \((3.239177040,3.239177041)\) | \((3.871387692,3.871387693)\) |
| 45 模 | \(2\pi/5\) | \((1.507292058,1.507292059)\) | \((1.799888510,1.799888511)\) |

即使把正热混合放宽为一般有界非负谱剖面，仍有一条较弱的尖锐下界。按通常四维谱作用矩，记 \(z_i=m_i^2/Q^2\)、\(F(u)=\sum_i f(u+z_i)\)、\(a=\int_0^\infty F(u)\,du\)、\(b=\int_0^\infty u F(u)\,du\)。用 \(a,b\) 代替 \(J_1,J_2\)。若 \(F\le dw\) 且 \(a>0\)，比较 \(F\) 与 \(dw\,\mathbf 1_{[0,a/(dw)]}\)，两者积分相同，且其差乘以 \(u-a/(dw)\) 非负。积分给 \(b\ge a^2/(2dw)\)，从而 \(G_N\Lambda_{\rm cos}\ge9\pi/(dw)\)。方形截断在无质量时达到，实际有限质量在 \(Q/s\to\infty\) 的极限下逼近。平滑截断可逼近方形截断，故在平滑类里同样是下确界。将同一个 \(\mathcal D^2/Q^2\) 当作谱变量是这些系数的前提。[Chamseddine–Connes 谱作用原文][action]

## 径向缩放、归一化与通量读数

将所有 \(m_i\) 与 \(Q\) 同乘 \(c>0\)，在固定 \(\nu\) 时 \(J_j\) 均不变，\(G_N\) 乘 \(c^{-2}\)，\(\Lambda_{\rm cos}\) 乘 \(c^2\)。只改变 \(Q\) 或紧化半径时，\(m_i/Q\) 一般会变化。如果 \(Q\) 随全谱质量的共同径向单位变化，此路只给形状不变量。原书要求相对规范统一能标的绝对标定，还需从作用导出该两尺度关系。

将整个作用乘以 \(w\) 与径向缩放是两个独立操作。固定归一剖面及谱时，\(G_N\) 与 \(G_N\Lambda_{\rm cos}\) 分别除以 \(w\)，\(\Lambda_{\rm cos}\) 保持原值。用每维平均迹还会把 \(G_N\Lambda_{\rm cos}\) 乘以 \(d\)。原通量探针的平均迹用于比较扇区。若把它用于引力作用，归一化必须明确计入。45 模在自由正归一化下要使裸乘积为 \(10^{-122}\)，必须有 \(w>(2\pi/5)10^{122}\)。取 \(f(u)=w e^{-u}\) 可直接看出双标定的自由度。先由所给目标曲率固定 \(Q^2=\Lambda_{\rm cos}/6\)，再由所给 \(G_N\) 固定 \(w=3\pi/(G_N Q^2Z((s/Q)^2))\)。因此任意小的正目标在任意归一化下都可构造，但该构造使用了目标值。

同一个素数 19 还有高度 2048 下 1561 枚实际零点的三次磁平移实验。其普通谱平方为 \(D_N^\dagger D_N=e^{-\pi/N}I_N\)，对每枚零点的相位都相同，而原实验的 \(\operatorname{Re}\operatorname{tr}D_N^3/N\) 保留相位。若直接用这个复探针的谱平方作内块，\(N=3\) 的 \(Z(y)=3\exp(-y e^{-\pi/3})\)。它在 \(w=1,\ y\ge1\) 的锐界为 \(6\pi\exp(e^{-\pi/3})\in(26.773408164,26.773408165)\)，与算术相位无关。固定素数的带符号读数选中三通量，其相位排序无法由这个谱平方的两项引力矩给出。实谐波压缩保留了相位对非零质量形状的影响。[带符号三次读数与零点计数][cubic]

有限投影的假设决定了统一常数。若改用固定紧四维内部几何的完整 Dirac 热迹，单热原子仍给精确式 \(G_N\Lambda_{\rm cos}=18\pi/(w H_Q(1))\)。当 \(Q\to\infty\)，内热迹按 \(Q^4\) 增长，因此全塔在无相对能标上限时的尖锐下确界为零。此极限让谱中参与读数的态数持续增长。它本身给不出有限物理尺度、统一阈值或稳定的真空能。

## 证据、复算与原四问

结论是书面推导与 Arb 严格区间。第 11431 枚零点由已登记的参考脚本重算，使用包住纵坐标的有理端点做新的区间计算。参考脚本核对这两个端点的全临界带计数恰为 11430 和 11431。高度 2048 的符号排序读取固定公开证书。复算依赖 Python 3.12 与 python-flint 0.9.0。将本脚本与两份已登记输入放在复算目录中执行。

~~~sh
python3 -B ch39-prime-probe-spectral-gravity.py | diff - ch39-prime-probe-spectral-gravity.json
~~~

Q4 获得有限正谱作用的定量排除及其归一化、投影和相对尺度边界。Q2 的带符号通量判据来自另一项探针读数。Q1 的统一阈值和电弱尺度、Q2 的动力学选代与相互作用手征测度、Q3 的味作用与质子算符、Q4 的洛伦兹连续极限与辐射稳定性仍需要同一个底层作用来推导。探针幅度和乘积作用在本次计算中作为候选输入。四问按从同一微观作用无拟合推导的标准仍为 0/4。[书中的四项验收目标][questions] · [复算程序](ch39-prime-probe-spectral-gravity.py) · [区间证书](ch39-prime-probe-spectral-gravity.json)

[splitting]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-prime-holonomy-vortex-zero-mode-splitting.md
[weights]: https://github.com/the-omega-institute/trureturing-experiments/blob/614d6afe9dfdbe86257eed725260e72f272b1b36/experiments/ch39-omega-research/replay/ch39-three-family-flux-proton-remnant-mass-obstruction.md
[cubic]: https://github.com/the-omega-institute/trureturing-experiments/blob/7ae6603ce787cdae5de1ce94f308bb7e39c05231/experiments/ch39-omega-research/replay/ch39-prime-cubic-flux-selector.md
[heat]: https://arxiv.org/abs/hep-th/0306138
[action]: https://doi.org/10.1007/s002200050126
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q1-action-and-ew
