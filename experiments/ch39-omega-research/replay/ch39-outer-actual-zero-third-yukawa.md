# 恢复第三代汤川反馈后的外支三规范交汇

第 2,852,211,511 枚正 ζ 零点仍可给出精确三规范交汇。对 1 TeV 底夸克、τ 汤川输入盒中的每一对，原顶带内恰有一个顶汤川初值使三支逆耦合在共同尺度相等。第 1,665,780,304 枚在相同第三代输入盒与整个物理尺度窗内仍排除精确交汇。两枚均固定 688242e13 的有向 Wilson 角和首钟。[原外支证书][original] · [本次区间输出][certificate]

## 固定模型与 1 TeV 输入

取 $g_1=\sqrt{5/3}\,g_Y$，$g=(0.467453,0.63811,1.0583)$，$M_{\rm KK}=2\times 10^{16}\,\mathrm{GeV}$，自旋 $0011$，零标量 VEV。使用相同五座 Dirac 塔和两档 168 个周期复标量分量。前 153 个分量的体质量为 $10^9\,\mathrm{GeV}$，后 15 个分量的体质量为零。原规范两圈方程逐场沿用相同热权。令 $d$ 为有向差钟，$q$ 为对应场的荷，零层热权是 $\exp[-(m^2+2(qM_{\rm KK}d)^2)/\mu^2]$。第一枚的 $(u,10^9d)\simeq(0.66082244122865,+93.4152325954)$，第二枚的 $(u,10^9d)\simeq(0.97213736899855,-93.3795355398)$。[场表与原热权方程][matter] · [有向角与谱尾][original]

Antusch、Hinze、Saad 表 2 的 1 TeV $\overline{\mathrm{MS}}$ 对称误差列给出 $y_t\in[0.8573,0.8659]$，$y_b=0.01401\pm0.00009$，$y_\tau=0.010101\pm0.000002$。取这些 SM 运行耦合的独立闭盒。文献给的是各参数的 $1\sigma$ 边际范围，闭盒在证书中用作确定性输入域。其余 SM 汤川耦合、CKM 混合、新场汤川顶角及标量 VEV 取零。新物质通过原热权改变规范跑动，SM 汤川方程中的 $g_i(t)$ 取联立跑动的值。两圈规范新物质项采用原热权模型，实际两圈阈值和有限匹配仍待从同一作用推导。[文献表 2][inputs] · [第三代系数校核][coefficients]

令 $A_i=4\pi/g_i^2$，$D_{ij}=A_i-A_j$，$t=\log(\mu/(1\,\mathrm{TeV}))$，$z_f=\log y_f^2$。在原规范热权向量场上加 $C\exp(z)/(32\pi^3)$，其中指数逐坐标求值。联立汤川流为 $\dot z=(S\exp(z)-Gg^2)/(8\pi^2)$。

$$
C=\begin{pmatrix}17/10&1/2&3/2\\3/2&3/2&1/2\\2&2&0\end{pmatrix},
\quad S=\begin{pmatrix}9/2&3/2&1\\3/2&9/2&1\\3&3&5/2\end{pmatrix},
\quad G=\begin{pmatrix}17/20&9/4&8\\1/4&9/4&8\\9/4&9/4&0\end{pmatrix}.
$$

$C$ 的规范行按 $1,2,3$ 排列，汤川行列按 $t,b,\tau$ 排列。其两附加直接差分源为 $32\pi^3\,\delta\dot D_{12}=-y_b^2+y_\tau^2$ 与 $32\pi^3\,\delta\dot D_{23}=(-y_b^2+y_\tau^2)/2$。下表同时计入底、τ 对 $z_t(t)$ 的反馈和三规范耦合全程的变化。[Buttazzo 等，附录 B][buttazzo] · [复算程序][replay]

## 有向区间与位移

在整个 $[10^{13},10^{15}]\,\mathrm{GeV}$ 内，每组输入的 $D_{12}$ 随 $t$ 严格下降并有唯一根 $t_{12}$。下列端点包围各覆盖底夸克与 τ 的整个闭盒。

| 正零点编号 | $y_t(1\,\mathrm{TeV})=0.8573$ 时的 $D_{23}(t_{12})$ | $y_t(1\,\mathrm{TeV})=0.8659$ 时的 $D_{23}(t_{12})$ |
| --- | --- | --- |
| 2,852,211,511 | `[0.000100669089, 0.000101164689]` | `[-0.000081646685, -0.000081150947]` |
| 1,665,780,304 | `[-0.000052598879, -0.000052102516]` | `[-0.000234915279, -0.000234416958]` |

第一枚对全底、τ 盒的解都满足 $y_t(1\,\mathrm{TeV})\in(0.86207,0.86210)$。该断言逐对底、τ 输入选取顶初值。第二枚在整盒内满足 $D_{23}(t_{12})\le -0.000052102516<0$。[区间输出][certificate]

固定底、τ 中心 $0.01401,0.010101$ 时，比较同一零点、同一热权的两种截断。

| 流 | 精确交汇的 $y_t(1\,\mathrm{TeV})$ | $t$ 包围 | $\mu$ 包围（GeV） |
| --- | --- | --- | --- |
| 仅顶 | (0.862100, 0.862113) | [26.9032029315, 26.9032030506] | [482961574525975, 482961631959565] |
| 第三代 | (0.862081, 0.862095) | [26.9032033384, 26.9032034639] | [482961771019387, 482961831598052] |

中央输入相对于仅顶复算的位移满足 $\Delta y_t\in [-0.0000320001, -0.0000049999]$，$\Delta t\in [0.0000002879, 0.0000005323]$，$\Delta\mu\in [139059822, 257072077]\,\mathrm{GeV}$。全底、τ 盒内的匹配顶值也严格低于仅顶根。688242e13 的顶初值包围为 $(0.86198,0.86213)$，表中的仅顶行在原模型上收紧该包围，以判定位移的方向。两行的物理尺度约为 $4.82962\times10^{14}\,\mathrm{GeV}$。[原证书][original] · [位移区间][certificate]

## 证书方法和适用范围

程序重算原二进高度护栏的全临界带计数和 Hardy $Z$ 异号，再恢复两个首钟、整数提升及有向角区间。冻结 RH 给出经典 ζ 的全局临界线定位。实际编号、两钟区间及本页的积分符号来自有限计算。两层证据各按《OMEGA MATH》的对应范围引用。[冻结 RH][rh] · [《OMEGA MATH》的证据分级][omega]

用 160 位 Arb 对五个规范读数和三个对数汤川变量作有向积分。两条差分作为冗余坐标直接积分，保留系数抵消。每小步先检验首次退出管，再以二阶 Taylor 多项式及管内三阶导数余项更新。每步的谱尾误差由 $\varepsilon h e^{h/4}$ 包住。$\varepsilon=10^{-18}+1000\cdot10^{-17}$ 同时涵盖 688242e13 的连续全塔流和逐热权统一偏差至多 $10^{-17}$ 的充分细有限格。遗漏热权独立于初值。在 $A_i>10$ 内，其向量场对 $A_i$ 的导数绝对行和也由 $\varepsilon$ 控制，因为逆耦合的导数因子 $1/A_i^2$ 小于 $1/A_i$。[原尾项及有限格界][original] · [复算程序][replay]

在 $c=26.90320645$ 和根之间，用平均斜率 $p,q$ 表示 $\dot D_{12},\dot D_{23}$。因此 $t_{12}=c-D_{12}(c)/p$，$D_{23}(t_{12})=D_{23}(c)-D_{12}(c)q/p$。同时对初始 $z_t(0)$ 积分变分方程。在完整输入盒及根时间窗，程序逐步验证 $\partial_{z_t(0)}D_{12}>0$ 和

$$
\partial_{z_t(0)}[D_{23}(t_{12})]
=\partial_{z_t(0)}D_{23}
 -\frac{\dot D_{23}}{\dot D_{12}}\,\partial_{z_t(0)}D_{12}<0 .
$$

第一式结合 $\dot D_{12}<0$ 给出根时间随顶初值严格上升，因此中央及仅顶精确根的能标包围可直接用各自两个顶端点的 $t_{12}$ 包围。第二式和端点异号给出唯一交汇。对第二枚，低顶端点的负上界覆盖余下全带。[变分界与端点数据][certificate]

本页的有限尺度结论以供给 Wilson 角、质量、1 TeV 初值和热权模型为条件。688242e13 引用的原自然双素数味核筛与原 609 势降能证书仍适用于这些固定角。共同作用如何同时选取 Wilson 角、味背景、顶输入和径向真空，以及物理阈值和质子稳定性，仍是开放问题。[原味筛与真空数据][closure] · [第 39 章的阈值问题][question]

## 复算

在本目录或下载包解压目录，以 Python 3.12 和 python-flint 0.9.0 运行。JSON 用整数的向外取整端点保存导数、差值、时间和尺度，各刻度分母见顶层字段。

```sh
python3 -B ch39-outer-actual-zero-third-yukawa.py > recomputed.json
cmp ch39-outer-actual-zero-third-yukawa.json recomputed.json
```

[original]: ch39-outer-actual-zero-exact-gauge.md
[matter]: ch39-two-fixed-mass-actual-zeros.md
[coefficients]: ch39-rank-five-top-yukawa-threshold-obstruction.md
[inputs]: https://arxiv.org/html/2510.01312v2#Sx1.T2
[buttazzo]: https://doi.org/10.1007/JHEP12(2013)089
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[closure]: ch39-six-actual-gauge-flavor-closure.md
[question]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[certificate]: ch39-outer-actual-zero-third-yukawa.json
[replay]: ch39-outer-actual-zero-third-yukawa.py
