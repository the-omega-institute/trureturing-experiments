# C5 首钟壁候选角的两圈全尺度排除

令 $s=10^9|d|$，$d$ 以周为单位。使用原五座 Dirac 味塔、自旋 $0011$、原 168 个周期复标量的两档场表及零标量真空期望值。规范流保留一圈和两圈共同热权，顶流保留 SM 一圈和两圈规范式中的顶反馈。固定 $M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}$ 与 1 TeV 规范中心 $g=(0.467453,0.63811,1.0583)$。对每个稳定首钟、两个角符号和整个顶初值带 $y_t\in[0.8573,0.8659]$，在 $10^{13}\le\mu/\mathrm{GeV}\le10^{15}$ 上的最优极差 $\Delta_*$ 满足下表。相同证书覆盖整周壁的指定平坦底 $P_+\oplus P_-$ 在相同流处方下的五座正谱塔。[原场表][fields] · [整周壁的平坦底][wall] · [复算][replay]

| $s$ 闭区间 | $D_{12}$ 在最优尺度的严格区间 | $D_{23}$ 与 $\Delta_*$ 在最优尺度的严格区间 |
| --- | --- | --- |
| $[6.59,6.63]$ | $(-0.002102,-0.001665)$ | $(0.001665,0.002102)$ |
| $[6.60,6.62]$，预注册内带 | $(-0.002016,-0.001751)$ | $(0.001751,0.002016)$ |

最优尺度唯一，满足 $D_{13}=0$。外带内的最优对数尺度 $t_* = \log(\mu_*/(1\,\mathrm{TeV}))$ 落在 $(26.6471,26.6491)$，物理窗口内三支逆耦合均大于 $11.09$。固定 $\lambda=5\times10^{-8}$、$\tau=\lambda^2$ 后，母实验把带符号物质 Hessian 给出的候选角送入 $[6.60,6.62]$，并给出 $J=140$ 整数壳曲率界 $18.2104727495<F''(0)<18.214992597$。这里以提供的内带为输入。若该候选角沿用原场表和原流，任取顶初值和能标均失配。壁处泡核的额外自由度或匹配项需要自身的谱及流输入。[完整恢复带的原全尺度证书][restoring] · [复算][replay]

## 与中支达标区的分界

下表对两个角符号和同一首钟范围成立。每个输入可选自己的最优尺度。失败表示 $\Delta_*>0.001$，达标表示 $\Delta_*<0.001$。

| $s$ 闭区间 | 顶初值的结论 |
| --- | --- |
| $[6.59,6.706]$ | 整个实测顶带失败 |
| $[6.7075,6.716]$ | $y_t=0.8573$ 失败，$y_t=0.8659$ 达标 |
| $[6.708,6.715]$ | $[0.8573,0.858]$ 失败，$[0.8652,0.8659]$ 达标 |
| $[6.718,6.90]$ | 整个实测顶带达标 |

沿从小到大进入中支的方向，开始出现达标输入的边界在 $[6.706,6.7075]$，整个顶带达标的边界在 $[6.716,6.718]$。两段窄区内，完整流的逐顶临界曲线仍待细分。中支包含已公开的完整顶带连续精确交点盒 $[6.817,6.833]$，其中精确交点可随首钟和顶初值变动。[原三支精确交点盒][crossings] · [复算][replay]

## 全尺度最优性的两支差

令 $P=D_{13}=D_{12}+D_{23}$、$R=(D_{23}-D_{12})/2$。程序直接推进 $P,R$，在覆盖全物理窗口的每个时间管检查两条差 $D_{12}'<0$、$D_{23}'<0$，并验证 $P$ 在 $[26.644,26.655]$ 两端异号。于是每个固定输入都有唯一的 $P(t_*)=0$。在根处 $D_{12}=-R$、$D_{23}=R$，三支极差为 $|R|$。若 $R(t_*)>0$，根的左边由 $D_{23}$ 给出更大极差下界，右边由 $-D_{12}$ 给出更大下界。若 $R(t_*)<0$，左边改用 $D_{12}$，右边改用 $-D_{23}$。若 $R(t_*)=0$，根的任一侧都有 $|P|>0$。由此比较覆盖三个逆耦合在连续尺度上的所有排序。[复算][replay]

每个参数盒选择一个有理取样时间 $c$，将二阶 Taylor 步精确截到 $c$ 及物理上端。以夹住 $t_*$ 的时间管中 $P',R'$ 的区间包围各自沿 $c$ 至 $t_*$ 的平均导数。积分恒等式给出
$$
 t_* = c-\frac{P(c)}{\overline{P'}},\qquad
 R(t_*)= R(c)-P(c)\frac{\overline{R'}}{\overline{P'}}.
$$
取样时间只影响包围宽度，根存在及其包围由全部区间输入检查。[复算][replay]

## 全塔误差与参数变化

零动量标量权取 $\exp[-e^{-2t}((m_r/\mu_0)^2+2(q_rM_{\rm KK}d/\mu_0)^2)]$，其中 $\mu_0=1\,\mathrm{TeV}$。稳定荷三背景沿用原 $C_5$ 半角色 Gram 谱隙 $0.12$。在指定平坦壁底，两个味角色对每一循环步都取 $\pm1/5$。加自旋角色 $h=(0,0,1,-1)/2$ 后，将 $Q[n+h\pm(1,1,1,1)/5]$ 乘 $100$ 得整数平方和。程序逐项枚举 $[-1,1]^4\cap\mathbb Z^4$ 验证最小值为 $30$。盒外至少一个整数坐标的绝对值大于等于二，该坐标已经贡献至少 $13^2$。因此平坦底的半角色平方谱隙为 $0.30$。两者应用同一个平方根谱位移界 $6\sqrt2\,|d|$，得移角隙大于 $0.11999$。由于 $(M_{\rm KK}/\mu)^2\ge400$，每座 Dirac 塔热权小于 $1.1\times10^{-20}$，每个标量表示高层热权小于 $8.4\times10^{-172}$。投影后全塔强迫量逐坐标小于 $2\times10^{-18}$。程序验证物理域内零层流的最大行和 Lipschitz 界 $1/4$、首次退出包围，及每步三阶 Taylor 余项。[谱隙与热迹上界][gap] · [原全尺度 Arb 流][low] · [复算][replay]

为约束整个角与顶带，复算在 16 个闭角盒上推进零层流的一阶变分 $U'=F_XU+F_p$，分别取 $p=s$ 与 $p=\log(y_t(1\,\mathrm{TeV})^2)$。角方向初值记零，顶方向在最后一个坐标初值为一，其余为零。每步先封闭变分的时间管，再积分速度包围。由隐函数求导，移动根处 $R$ 的参数导数为 $R_p-P_pR_t/P_t$。程序检查零层的两条有符号斜率分别落在 $[-0.012,-0.005]$ 和 $[-0.0047,-0.0043]$，所以矩形的两个对角点给出整个零层根差的上下界。全塔流与零层流从同一初值出发，Gronwall 界给出状态差小于 $4\epsilon(e^{t/4}-1)$，其中 $\epsilon=2\times10^{-18}$。在根管内 $P'<-1$ 且 $|R'|<1$，故根时的 $R$ 移动小于两倍状态界。每次在全塔和零层之间转移使用 $10^{-12}$ 的外向宽余，角点以步长 $1/256$ 复算。由此得到全塔的端点阈值异号和闭区间判定。[复算][replay]

## 算术和物理范围

原双钟把每个实际正零点的高度映到首钟 $u$ 和有号差钟 $d$。两个有号闭带的 Haar 测度分别为 $8\times10^{-11}$ 和 $4\times10^{-11}$。沿用公开的双钟 Haar 等分布与稳定首钟判据，这也是相应稳定编号集合的计重自然密度。若获得某枚实际高度和相位的严格证书，可直接使用本报告的闭带判据。冻结 RH 声明给出经典非平凡零点的全局临界线位置，编号命中需要有限算术证据。给定 Hessian 的候选角、两档场表及共同热权属于模型输入。统一问题仍需同一作用推导场表、壁处谱和阈值、非零角的真空选择，以及相互作用和径向稳定性。[双钟等分布与稳定域][gap] · [OMEGA MATH][omega] · [冻结 RH][rh]

## 复算

在本目录使用 Python 3.12 和 python-flint 0.9.0。程序校验 c8376465 的流及其依赖的 SHA-256，执行完整物理窗口、角盒、顶带与阈值检查。退出零表示全部严格不等式通过，标准输出列出证书范围。

~~~sh
python3 -B -O ch39-c5-wall-angle-all-scale.py
~~~

Python 3.12.13 与 python-flint 0.9.0 实跑退出 0，耗时 65.17 秒。标准输出 SHA-256 为 `213135a66004ef5ffca8483654f82f6facddce99f7c545fb534497a6c300cb40`。

[replay]: ch39-c5-wall-angle-all-scale.py
[low]: https://github.com/the-omega-institute/trureturing-experiments/blob/c837646511f50ffa8ce4a56e71502d0f372b0c4a/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-all-scale-low-angle.md
[fields]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[wall]: https://github.com/the-omega-institute/trureturing-experiments/blob/39ca25cd6c502d4e156cbe7e31329e2cdab91486/experiments/ch39-omega-research/replay/ch39-cyclic-serre-integer-phase-bubbling.md
[restoring]: https://github.com/the-omega-institute/trureturing-experiments/blob/39ca25cd6c502d4e156cbe7e31329e2cdab91486/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-restoring-band-all-scale.md
[gap]: https://github.com/the-omega-institute/trureturing-experiments/blob/c837646511f50ffa8ce4a56e71502d0f372b0c4a/experiments/ch39-omega-research/replay/ch39-small-wilson-angle-excludes-all-common-matching-windows.md
[crossings]: https://github.com/the-omega-institute/trureturing-experiments/blob/c64ab293b1fa8a0c1ddbc50348d750d0a43e0cb4/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-full-top-three-exact-crossings.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
