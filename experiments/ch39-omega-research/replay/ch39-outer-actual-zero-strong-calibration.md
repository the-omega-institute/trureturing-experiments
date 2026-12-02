# 固定顶初值时，两枚实际外支零点各需不同的强耦合

固定 1 TeV 的 $y_t=0.8616$、$g_1=0.467453$、$g_2=0.63811$。在整个 $g_3\in[1.0553,1.0613]$ 和 $\mu\in[10^{13},10^{15}]\,\mathrm{GeV}$ 内，第 2,852,211,511 枚与第 1,665,780,304 枚各有唯一的精确三规范交汇 $(g_3,\mu)$。两枚需要的 $g_3$ 包围不相交，即使允许各自选择不同能标，也无法共用同一强输入。[有向区间][data] · [基线证书][baseline]

| 正零点编号 | 唯一 $g_3$ | 相对 $1.0583$ 的偏移 | 交汇尺度 $\mu/\mathrm{GeV}$ | 中心 $g_3=1.0583$ 时 $D_{23}(t_{12})$ |
| --- | --- | --- | --- | --- |
| 2,852,211,511 | $[1.058299476763, 1.058299479306]$ | $[-0.000000523237, -0.000000520694]$ | $[482959940501178, 482959958771487]$ | $[0.000010714371, 0.000010765032]$ |
| 1,665,780,304 | $[1.058306925797, 1.058306928676]$ | $[+0.000006925797, +0.000006928676]$ | $[483007367936394, 483007387466672]$ | $[-0.000142556935, -0.000142498886]$ |

负角零点所需的强输入比正角零点大 $[0.000007446491, 0.000007451913]$。两枚所需偏移的绝对值均小于原边际半宽的 $0.24\%$。

## 模型与输入

沿用原五座 Dirac 味塔、自旋 $0011$、两档共 168 个周期复标量分量、零标量 VEV 和 $M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}$。规范部门采用共同固有时热权的两圈流并保留顶反馈，顶部门采用一圈 SM 流。每枚零点沿用自己的稳定首钟联络与有向短线角。令 $A_i=4\pi/g_i^2$、$D_{ij}=A_i-A_j$、$t=\log(\mu/(1\,\mathrm{TeV}))$，采用 GUT 归一化 $g_1=\sqrt{5/3}\,g_Y$。[原场表][fixed] · [全窗两圈流与谱尾][flow]

Antusch、Hinze 与 Saad 的 *Updated Running Quark and Lepton Parameters at Various Scales*（arXiv:2510.01312v2）表 2 在 1 TeV 给出 $g_3=1.0583\pm0.0030$、$g_2=0.63811\pm0.00003$、$g_1=0.467453\pm0.000027$、$y_t=0.8616\pm0.0043$。表中是以 2024 PDG 数据为输入、在 $\overline{\mathrm{MS}}$ 中得到的边际 $1\sigma$ 最高后验密度区间。本计算取表列的 $g_3$ 闭带和另外三个中心值。联合后验、相关误差与其他耦合变化属于另一个量词。[原论文表 2][input]

## 全窗唯一性与区间复算

对每枚固定实际零点，先用 688242e13 版算法重验外高度护栏的全临界带计数 $n-1,n$、内护栏的 Hardy $Z$ 异号并重算整数提升。正角点的 $u=0.66082244122865\ldots$、$10^9d=93.4152325954\ldots$。负角点的 $u=0.97213736899855\ldots$、$10^9d=-93.3795355398\ldots$。有向 $d$ 的绝对值区间进入标量零层质量平方。冻结 RH 定理给出非平凡零点的临界线定位。两枚的编号、内护栏及角值由这里的有限证书给出。[原编号与角证书][baseline] · [冻结 RH][rh] · [《OMEGA MATH》的证据分级][omega]

1. 用相接时间管覆盖从 1 TeV 到 $10^{15}\,\mathrm{GeV}$。在每个步管中核对 $A_i>10$、$\ell=\log(y_t^2)<0$ 以及首次退出条件。对保留零层的方程用三阶区间 Taylor 包围，对完整塔与截断流的差使用每步 $\varepsilon h e^{h/4}$，其中 $\varepsilon=10^{-18}+1000\cdot10^{-17}$。这沿用 $1/4$ 的截断流局部 Lipschitz 界。整段物理窗口上 $\partial_tD_{12}<0$。直接认证每个 $g_3$ 的两张时间面异号，故 $t_{12}(g_3)$ 存在且唯一。
2. 令 $x=(A_1,A_2,A_3,D_{12},D_{23},\ell)$，$s=\partial x/\partial A_3(0)$。初值为 $(0,0,1,0,-1,0)$。变分满足 $s'=D_x f\,s$。热权随固定背景、角及 $t$ 变化。规范行写作 $f_i=-\sum_r w_r(t)(b_{ir}+\sum_j M_{ijr}/A_j)+c_i e^\ell$，遗漏热权在第 $j$ 个规范 Jacobian 列中的幅度至多 $\sum_r|\delta w_r||M_{ijr}|/A_j^2$。原谱隙重验至 $|d|\le93.45$ 纳周，逐 Dirac 塔尾小于 $1.1\times10^{-20}$，逐标量行尾小于 $8.4\times10^{-172}$。连同每权至多 $10^{-17}$ 的一致格点误差及复算检查的 $\sum_r(|b_{ir}|+\sum_j|M_{ijr}|/10)<1000$，逐规范列误差小于 $1.01\times10^{-15}$。顶行和对 $\ell$ 的列沿用解析导数。由首次退出条件包住变分管，将 $D_x f\,s$ 的区间按步积分，并取覆盖时间根的变分区间包络。
3. 记 $p=\partial_tD_{12}$、$q=\partial_tD_{23}$，在 $t_{12}$ 处令 $R(g_3)=D_{23}(t_{12}(g_3),g_3)$。隐函数求导给出 $R'(g_3)=(-8\pi/g_3^3)(s_{23}-(q/p)s_{12})$。两枚的全带包围分别为 $[20.036648171, 21.115863064]$ 与 $[20.036645364, 21.115864603]$，均严格为正。用中心残差和全带导数经中值定理认证两个边际端点严格异号，故分别恰有一个根。再在第一次根包围的中点直接复算残差，用同一导数区间收紧。最后在收紧的 $g_3$ 闭盒上重算时间根和物理尺度。[程序][replay] · [完整区间][data]

中心残差和时间根使用时间窗内的割线斜率包围。在中心时间 $c$ 计算 $D_{12}(c),D_{23}(c)$，包住 $c$ 到时间根之间两条规范差的平均导数 $P,Q$。于是 $t_{12}=c-D_{12}(c)/P$，$R=D_{23}(c)-D_{12}(c)Q/P$。JSON 的整数端点按对应刻度向外取整，$\mu$ 的单位为 GeV。相同证明适用于热权在整段积分上满足上述一致误差的充分细格，逐格的根可随格距变化。沿用的热迹一致收敛给出格距门槛的存在，显式格距待定。[有限格量词][prior] · [五步格热迹收敛][grid]

这里对固定零点反求 $g_3$，因此两个数值都是模型校准。原自然双素数味核与 609 路由真空排除由各自证书支持。从共同作用确定低能边界、动力学选择 Wilson 角与真空，以及完整阈值和质子稳定性，属于原统一问题。[味核与真空证书][closure] · [第 39 章原问题][open]

## 复算

在本目录或下载包解压根用 Python 3.12 和 python-flint 0.9.0。脚本用 160 位单线程 Arb，整带和局部时间步分别至多 $1/256$ 与 $1/512$。[下载包][archive]

~~~sh
python3 -B -O ch39-outer-actual-zero-strong-calibration.py > recomputed.json
cmp ch39-outer-actual-zero-strong-calibration.json recomputed.json
~~~

[replay]: ch39-outer-actual-zero-strong-calibration.py
[data]: ch39-outer-actual-zero-strong-calibration.json
[baseline]: https://github.com/the-omega-institute/trureturing-experiments/blob/688242e13c1839bb6661f45864855ebe06b970bf/experiments/ch39-omega-research/replay/ch39-outer-actual-zero-exact-gauge.md
[fixed]: ch39-two-fixed-mass-actual-zeros.md
[flow]: ch39-two-fixed-mass-all-scale-low-angle.md
[input]: https://arxiv.org/html/2510.01312v2#Sx1.T2
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[prior]: ch39-fixed-angle-top-exact-gauge-density.md
[grid]: ch39-uniform-overlap-heat-trace-and-all-finite-gauge-chirality.md
[closure]: ch39-six-actual-gauge-flavor-closure.md
[open]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[archive]: ../ch39-omega-math-replay.zip
