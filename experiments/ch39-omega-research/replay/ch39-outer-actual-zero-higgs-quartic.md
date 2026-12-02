# 第 2,852,211,511 枚 ζ 零点的精确规范交汇处，Higgs 四次耦合严格为负

固定这枚实际零点给出的 \(u=0.660822441228651\ldots\)、\(d=+9.3415232595477074\ldots\times10^{-8}\)，原五座 Dirac 塔、自旋 \(0011\)、两档 168 个周期复标量分量、零新标量 VEV、\(M_{\mathrm{KK}}=2\times10^{16}\,\mathrm{GeV}\) 和 \(g(1\,\mathrm{TeV})=(0.467453,0.63811,1.0583)\)。沿原两圈规范和一圈顶 Yukawa 方程，这枚零点在原物理窗只有一个 \(A_1=A_2=A_3\) 的交汇点，其中 \(A_i=4\pi/g_i^2\)，\(t=\log(\mu/(1\,\mathrm{TeV}))\)。原存在性证书与后续唯一性证书给出
\[
\begin{aligned}
0.8621062783 &< y_t(1\,\mathrm{TeV}) < 0.8621062787,\\
26.903202989599911 &\le t\le26.903202989602590,\\
482961602543786 &\le\mu/\mathrm{GeV}\le482961602545080 .
\end{aligned}
\]
下述四次界覆盖整个顶初值与根时间闭盒。[原存在性][anchor] · [唯一性及收紧后的根盒][unique]

在原弱尺度窗口 \(\lambda(173.34\,\mathrm{GeV})\in[0.125,0.128]\) 内，即使将生成与反馈都取完整热权，交汇处的四次耦合仍严格为负。下表对同一根给出向外取整的严格区间，末列为使 \(\lambda(\mu^+)=0\) 所需的正匹配跳变。

| 门户与低能边界 | \(\lambda(\mu^-)\) | \(\delta\lambda\) |
| --- | --- | --- |
| 原截断允许的所有热权，整个弱尺度窗口 | \((-0.02377240,-0.01839034)\) | \((0.01839034,0.02377240)\) |
| 两阶段完整热权，整个弱尺度窗口 | \((-0.02247433,-0.01839034)\) | \((0.01839034,0.02247433)\) |
| 两阶段完整热权，取弱尺度窗口中点 \(0.1265\) | \((-0.02047113,-0.02043200)\) | \((0.02043200,0.02047113)\) |

两阶段完整热权时，从 \(1\,\mathrm{TeV}\) 至共尺度的直接门户源积分属于 \((0.00136576220,0.00136648844)\)。表中的终点包围计入这项源进入四次方程后的跑动。[有向区间][data]

## 同一规范轨道上的四次方程

用 \(a=g_Y^2=(3/5)(4\pi/A_1)\)、\(b=g_2^2=4\pi/A_2\)、\(z=\log y_t^2\)。保留一个轻 Higgs 双重态和原先只含顶 Yukawa 的一圈四次 beta。取势 \(V\supset\lambda(H^\dagger H)^2\)，则
\[
16\pi^2\lambda'=24\lambda^2+(12e^z-9b-3a)\lambda+
\tfrac38[2b^2+(a+b)^2]-6e^{2z}
+16\pi^2\Delta\beta_\lambda .
\]
从 \(1\,\mathrm{TeV}\) 的零门户边界出发，每个新增复标量弱权门户的生成源为
\[
16\pi^2\kappa'_{r,m}=w^{\mathrm{gen}}_{r,m} B_m,
\qquad
B_m=3Y_r^2 a^2+\begin{cases}
\frac94 b^2-6Y_r m ab & \text{弱双重态，}m=\pm\frac12,\\
0 & \text{弱单态。}
\end{cases}
\]
原模型允许两阶段权重独立取值，\(0\le w^{\mathrm{gen}}_{r,m},w^{\mathrm{fb}}_{r,m}\le\Theta_r\)，并取 \(0\le16\pi^2\Delta\beta_\lambda\le\sum_{r,m}N_r\dim(r_3)w^{\mathrm{fb}}_{r,m}\kappa_{r,m}^2\)。完整热权一行令两阶段均取相同的全塔热迹 \(\Theta_r\)，反馈取平方和等号。\(1\,\mathrm{TeV}\) 以下保留原先的零门户反馈。规范和顶方程沿用原依赖关系，门户与四次耦合在这个截断中只改变标量流。[场表、门户归一和原截断][portals]

## 区间推进

脚本固定原规范证书和两份公开根盒的 SHA-256，重验二进高度端点上的全临界带计重和 Hardy \(Z\) 异号，并把由高度算出的有号差钟送入七行零动量质量平方。原五座 Dirac 塔与七行标量的其余动量层纳入规范流扰动。在根时间右端仍有热参 \(\tau=(M_{\mathrm{KK}}/\mu)^2>1714\)。移位后逐 Dirac 塔和逐标量行的遗漏热权分别小于 \(3.3\times10^{-89}\) 和 \(4\times10^{-737}\)，门户用零动量热权下界和加尾上界。逐行规范扰动小于 \(10^{-18}\)，覆盖低能段的 \(A_i>8\) 和高能段的 \(A_i>10\) 两个积分管。

规范与顶变量从 \(1\,\mathrm{TeV}\) 反向积分至 \(173.34\,\mathrm{GeV}\)，正向积分至根时间的左端。每格验证首次离开不等式，再用二阶 Taylor 展开、三阶导数余项和全塔扰动界包住格末值。沿正时间顺序推进四次方程。因 \(B_m>0\)，每格门户的始末包围可界定该格内的平方源。四次方程用一维保序比较，逐格以常数源上下界推进，并验证四次变量的首次离开不等式。最后一格覆盖整个根时间闭区间，保存整格轨道的上下界。两套网格都使用 160 位 Arb 并向外取有理刻度。[程序][replay] · [区间输出][data]

## 匹配与统一问题

四次边界取以 \(173.34\,\mathrm{GeV}\) 为参考尺度的运行输入。若要求在共尺度右侧有 \(\lambda(\mu^+)=0\)，沿此跑动所需的单次有限修正为 \(\delta\lambda=-\lambda(\mu^-)>0\)。从 Higgs 极点质量推导弱尺度的 \(\lambda\)，需要在同一重整化和阈值方案下指定电弱真空期望值的输入及有限极点到运行匹配，包括 SM 自能与 tadpole 项以及适用的重场有限阈值。顶极点质量与 \(y_t(1\,\mathrm{TeV})\) 之间同样需要包含 QCD 和电弱修正的匹配。若要从同一作用量获得这些边界，还需确定重标量的相互作用、额外 beta 项与有限匹配系数。[原低能边界][weak] · [原门户截断][portals]

《OMEGA MATH》引用的冻结 RH 声明给出经典 ζ 非平凡零点的全局临界线定位。编号、两钟与交汇盒来自有限证书。场表、边界和 beta 截断是物理模型输入。唯一的顶输入由规范交汇反求，原独立顶中心 \(y_t=0.8616\) 在全物理窗无法实现精确规范交汇。原自然双素数味筛和 609 路由在此角各有独立的排除证书。由同一作用选择顶输入、Wilson 角和径向真空，以及满足质子约束，仍属开放问题。[OMEGA MATH][omega] · [冻结 RH][rh] · [顶初值唯一性][unique] · [味筛与 609 真空][vacuum] · [书中统一问题][book]

## 复算

在复算目录或下载包解压目录使用 Python 3.12 和 python-flint 0.9.0。

~~~sh
python3 -B -O ch39-outer-actual-zero-gauge-uniqueness.py > uniqueness-recomputed.json
cmp ch39-outer-actual-zero-gauge-uniqueness.json uniqueness-recomputed.json
python3 -B -O ch39-outer-actual-zero-higgs-quartic.py > higgs-recomputed.json
cmp ch39-outer-actual-zero-higgs-quartic.json higgs-recomputed.json
python3 -B -O ch39-outer-actual-zero-higgs-quartic.py --steps 16384
~~~

[anchor]: ch39-outer-actual-zero-exact-gauge.md
[unique]: ch39-outer-actual-zero-gauge-uniqueness.md
[portals]: ch39-two-fixed-mass-gauge-induced-higgs-portals.md
[weak]: ch39-two-fixed-mass-higgs-weak-critical-quartic.md
[replay]: ch39-outer-actual-zero-higgs-quartic.py
[data]: ch39-outer-actual-zero-higgs-quartic.json
[vacuum]: ch39-six-actual-gauge-flavor-closure.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[book]: https://github.com/the-omega-institute/trureturing-books/blob/main/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
