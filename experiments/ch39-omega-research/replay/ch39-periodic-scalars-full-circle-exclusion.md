# 固定周期标量模型的短 Wilson 角全圆容差界

固定自旋 $0011$、原五座 Dirac 塔、九份 $10^9\,\mathrm{GeV}$ 的普通周期复标量家族，以及八份由零角等式调谐到 $m_H\simeq13673.79466\,\mathrm{GeV}$ 的周期弱双重态。取原 $1\,\mathrm{TeV}$ 中心耦合、$M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}$ 和固定匹配尺度 $\mu=5.001786321893156\ldots\times10^{13}\,\mathrm{GeV}$。结论对每个光滑、自对偶、保联络 $C_5$ 等变的荷三 $SU(2)$ 味联络成立。写 $e=(0,0,1,-1)$、$b=de$，以周计的最短有号代表为 $d$。若逆耦合极差 $\Delta=\max_i A_i-\min_i A_i$ 至多 $0.001$，则 $|d|<1.60\times10^{-14}$。整个 $|d|\le1.55\times10^{-14}$ 内 $\Delta<0.00097712$。两夹界间的窄带保留未判。全圆指 $b=de$ 的短线角色圆。零角在完整四维环面上的角势唯一极小及其精确三支正交汇沿用原证明。[书库 #5520][book] · [固定谱与零角势界][model] · [内带证书 ed9ebdd8e][local] · [原费米子相对势 dd3e074][energy]

## 谱与有限窗

场标记按 $Q,U,D,L,E$ 排列，整数荷为 $(1,-4,2,-3,6)$，$H$ 的荷为 $3$。记 $A_i^{\rm SM}$ 为固定 $\mu$ 的纯 SM 值，$W_j^{\rm f}$ 与 $W_j^{\rm s}$ 分别为单塔 Dirac 与同分量单份重标量的曝光，$W_H$ 为单份轻双重态的曝光。曝光是完整热迹在 $[a,c]$ 上的 $\tfrac12 d\tau/\tau$ 积分。无量纲窗满足 $159885<a=(M_{\rm KK}/\mu)^2<159886$、$c=4\times10^{26}$，$\tfrac12\log(c/a)=\ell<25$。每项曝光乘相应的一圈系数后，以 $1/(2\pi)$ 扣入 $A_i^{\rm SM}$。原零角等式给 $W_H(0)=W_*=21.73155700765542\ldots$，故 $2\pi(A_2^{\rm SM}-A_3^{\rm SM})=(4/3)W_*$。[固定窗、群迹与质量等式 §3][model]

设 $p\cdot(1,1,1)=0$。对 $A$ 减去其最小分量可得 $|p\cdot A|\le(\sum_{p_i>0}p_i)\Delta$。以下三行列出投影后的系数。表中五元组乘 Dirac 列或重标量列分别给原五塔或九份重家族的曝光系数，$H$ 列已计八份。原零角等式和共同重标量、Dirac 曝光的消元给出最后一列。[群指标 §1][model] · [有理权重复算][replay]

| 投影 | 五元组 | Dirac 系数 | 重标量系数 | $H$ 系数 | 极差除数 | $2\pi p\cdot A^{\rm SM}$ |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| $A_2-A_3$ | $(1,-1,-1,1,0)$ | $2/3$ | $3/2$ | $4/3$ | $1$ | $(4/3)W_*$ |
| $P=A_1-\tfrac35A_2-\tfrac25A_3$ | $(-2,1,0,0,1)$ | $4/5$ | $9/5$ | $0$ | $1$ | $0$ |
| $K=A_1+\tfrac35A_2-\tfrac85A_3$ | $(-1,0,-1,1,1)$ | $4/5$ | $9/5$ | $8/5$ | $8/5$ | $(8/5)W_*$ |

**标量全尾。** 对任一标量荷 $q$，换格点指标把角色写为 $ze$，其中 $z\equiv qd\bmod1$ 且 $|z|=\|qd\|_{\mathbb T}\le1/2$。写 $s=(m/M_{\rm KK})^2$、$Q[n]=|n|^2+(\sum_i n_i)^2$。选定的主格曝光是 $F_a(s+2z^2)$，其中
$$
F_a(x)=\frac12\int_a^c e^{-x\tau}\frac{d\tau}{\tau}
      =\frac{E_1(ax)-E_1(cx)}2.
$$
对 $n\ne0$，$Q[n]\ge2$，因为 $Q[n]$ 是正偶整数。范数反三角不等式给 $\sqrt{Q[n+ze]}\ge\sqrt{Q[n]}-\sqrt2/2\ge\tfrac12\sqrt{Q[n]}$。结合 $Q[n]\ge |n|_1$，非主格曝光落在 $[0,T_s]$，其中
$$
 T_s=25\,\frac{8x(1+x^2)}{(1-x)^4},\qquad x=e^{-159885/4},
 \qquad T_s<10^{-17356}.
$$
在 $|z|=1/2$ 的并列点，同能的另一层也计入尾界。计算曝光上界用 $a\ge159885$，需要主格下界时用 $a\le159886$。二者保留相同的有限上端 $c$。重家族共享质量，$F_a$ 对平方质量递减。[原标量谱与格和 §3][model]

**Dirac 整谱。** 自对偶性使负手征平方化成两份秩二味协变 Laplace 算子。荷三排除平行截面。确实，任一非零平行截面处处非零，荷三要求曲率某处存在非零无迹反厄米二阶矩阵，此矩阵可逆。因而负手征平方的全部本征值都是正的，每个正层与另一手征配对计作一个 Dirac 层。记其除以 $4\pi^2$ 的本征值为 $s_k(\theta)$，重复计数并递增排序。角色为 $\theta=(1/2+qd)e$，包括两重常负手征旋量。Kato 迹支配给 $K_\theta(5)\le4\Theta_0(5)<4.1$，$\Theta_0(t)=\sum_n e^{-tQ[n]}$。因此若全谱下界为 $g>0$，曝光至多 $4.1 e^{5g}F_{159885}(g)$。任意两角色相差 $\delta e$ 时，把协变导数视为同一定义域上的算子，差为范数 $2\pi\sqrt2|\delta|$ 的有界零阶项。对第 $k$ 个最小奇异值使用子空间 min–max 和范数三角不等式，再互换两算子，得
$$
\big|\sqrt{s_k(\theta+\delta e)}-\sqrt{s_k(\theta)}\big|
\le\sqrt2|\delta|
\qquad(k\ge1).
$$
角色提升相差整格时由酉变换识别。[五塔谱与半角色谱隙][fermions] · [Kato 的格和复算][replay]

对任意短线角色 $ze$，令 $R_z=\|z\|_{\mathbb T}$。两步循环将五步值 $(0,0,z,-z,0)$ 送到 $(z,-z,0,0,0)$。两个旋转本征截面的内积和外积均读四个成互反对的步值，故各标量线的最低平方隙为 $4R_z^2$。原联合 Gram 能量界和点态 Kato 界给最低平方谱 $s_1$ 满足
$$
 s_1\ \ge\ R_z^2(2-B^2),\qquad B^2\le e^{6s_1}\Theta_0(6).
$$
若 $R_z\ge R$，$g=(4/5)R^2$ 且 $e^{6g}\Theta_0(6)<6/5$，反设 $s_1\le g$ 即得到 $s_1>(4/5)R^2$，矛盾。$R>0$ 时得 $s_k>g$ 对所有 $k$ 成立。$R=0$ 时直接用正谱。下文对较大的卫星 $Q$ 角色距只需要 $g=1/1000$，同一反证使用 $g<(4/5)R^2$。原动量壳证书界出 $\Theta_0(6)<1.000124$。[旋转 Gram 证明 §§2–3][gram] · [两塔独立间隙 §2][asymmetric]

## 外带的三种投影

变换 $d\mapsto-d$ 对标量相当于反转格点，对 Dirac 由 $SU(2)$ 的平行反酉结构把 $\theta$ 变成 $-\theta$。两式因 $2(e/2)\in\mathbb Z^4$ 有原自旋，故可在 $[0,1/2]$ 核查覆盖。令 $r_0=1/4000$。下面每个带的证明也包含其端点。区间和角色距用有理分段复核。[原热迹的四元数结构][energy] · [整圆分段复算][replay]

1. **距 $(1/6)\mathbb Z$ 至少 $r_0$。** 标量和 Dirac 的 $Q,L$ 角色距分别至少 $r_0,3r_0$。$H$ 与标量 $L$ 有同样角色距。对 $A_2-A_3$，$U,D$ 均以正号贡献曝光，$E$ 系数为零。将 $Q,L,H$ 的上界及纯 SM 项带入，可得
   $$
   \begin{aligned}
   2\pi(A_2-A_3)={} &
   \frac43(W_*-W_H)-\frac32(W_Q^{\rm s}+W_L^{\rm s})
       -\frac23(W_Q^{\rm f}+W_L^{\rm f})\\
       &+\frac32(W_U^{\rm s}+W_D^{\rm s})+\frac23(W_U^{\rm f}+W_D^{\rm f}).
   \end{aligned}
   $$
   第一行除以 $2\pi$ 后严格大于 $2.52677$。特别地，在距 $1/4$ 或 $3/4$ 不超过 $r_0$ 的闭带内，荷 $-4$ 标量读 $|z|\le4r_0$。其轻层单独给 $A_2-A_3$ 增加至少 $\tfrac{3}{4\pi}F_{159886}(s+2(4r_0)^2)>0.1025$，在四分之一周中心是未移位层。背景费米子 $U$ 的贡献也非负。这一带无需对 $U$ 假设重谱。
2. **距 $\pm1/6$ 或 $\pm1/3$ 至多 $r_0$。** 标量和 Dirac 的 $Q$ 角色距至少 $1/6-r_0$，可用 $Q$ Dirac 隙 $1/1000$。标量 $E$ 的角色距至多 $6r_0$，无需控制带正号的 $U,E$ Dirac 热迹和 $U$ 标量热迹。于是
   $$
   2\pi(-P)\ \ge\ \frac95(W_E^{\rm s}-2W_Q^{\rm s})-\frac85 W_Q^{\rm f}.
   $$
   以 $E$ 的主格下界和 $Q$ 的全曝光上界计算，得 $\Delta\ge-P>0.05160$。轻双重态在 $P$ 中恰好消去。
3. **距半周至多 $r_0$。** 写 $d=1/2+r$。Dirac 的 $Q,L$ 可取角色 $re,-3re$，故两者的任一对排序平方根谱相差至多 $4\sqrt2|r|$。以 $R=3|r|$ 应用上段 Gram/Kato 证书，$s_1(L)\ge(4/5)9r^2$。每个 $s_k(L)\ge s_1(L)$，因而在 $r\ne0$ 时同一移位界给出
   $$
     s_k(Q)\le\bigl(\sqrt{s_k(L)}+4\sqrt2|r|\bigr)^2
     \le\left(1+\frac{4\sqrt2}{3\sqrt{4/5}}\right)^2s_k(L)<10s_k(L).
   $$
   $r=0$ 时两塔逐频相同，同样满足所需非严格不等式。逐项指数给 $K_Q(\tau)\ge K_L(10\tau)$。换元后从 $L$ 曝光中减去这个下界，消去重叠时间段，得
   $$
      W_L^{\rm f}-W_Q^{\rm f}
      \ \le\ \frac12\int_a^{10a}K_L(t)\frac{dt}{t}
      \ <\ \frac{4.1}{2}\log 10<4.73 .
   $$
   $E$ Dirac 的总角色从半角色只移 $6re$。原半角色最低平方谱 $>0.12$ 给 $E$ 的全谱严格下界 $(\sqrt{0.12}-6\sqrt2 r_0)^2>0.1185$。$D$ Dirac 曝光带提升 $K$ 的正号。对重家族，$E$ 与 $D$ 的再中心化主格角色距分别为 $6|r|$ 和 $2|r|$，所以 $W_E^{\rm s}-W_D^{\rm s}\le T_s$。$Q,L,H$ 标量皆为奇荷，$L,H$ 的角色距至少 $1/2-3r_0$。故
   $$
   2\pi K\ \ge\ \frac85 (W_*-W_H)
    -\frac45\left(\frac{4.1}{2}\log10+W_E^{\rm f}\right)
    -\frac95(W_L^{\rm s}+T_s).
   $$
   纯 SM 项 $(8/5)W_*>34.77$。对右侧代入有限窗上界后，按表中的 $8/5$ 归一化，得 $\Delta\ge K/(8/5)>3.08305$。

## 全圆拼合与实际编号

距整周至多 $r_0$ 的闭带包含在已公开的内带证书中，该证书实际延至 $2/25$ 周。两侧的 $[1.60\times10^{-14},10^{-12}]$ 闭带有 $A_2-A_3>0.0010408$，$[10^{-12},2/25]$ 有 $A_2-A_3>0.1559$。外带三组闭集在内带之外覆盖全部短线角色。因此整圆上 $\Delta\le0.001$ 的必要半径严格小于 $1.60\times10^{-14}$，充分半径为 $1.55\times10^{-14}$（含端点）。这是同一新场表、尺度和质量下的有限窗结论。[已公开内带证明与复算][local]

对原实际正零点，依高度计重编号，以 $(u_n,d_n)$ 表示已有的同源双钟。相邻步 Serre 族在 $u_n\notin\frac12\mathbb Z$ 给出所需联络。其余首钟对应有限条零测度竖线。用已有的双钟 Haar 等分布定理，稳定且 $\Delta\le0.001$ 的编号集下、上自然密度分别满足
$$
 \underline{\operatorname{dens}}\ \ge 3.10\times10^{-14},
 \qquad \overline{\operatorname{dens}}\ \le 3.20\times10^{-14}.
$$
这里下界来自整个充分带，上界来自整个必要带。两者面积由有理半径精确计算，边界零测。该密度夹界使用无条件等分布。冻结的经典 RH 声明给实际非平凡零点在临界线上的结论，另由已公开的 RH 倍高窗盒计数，在每个充分高的 $(T,2T]$ 有至少 $c_0T/\log T$ 枚计重编号逼近稳定首钟中心及零角至 $O(1/\log T)$。固定新谱内已有二阶响应界，故这些编号的极差为 $O(1/\log^2 T)$。获得首个达标编号仍需可认证的有限高度和相位输入，或可数值化的算术起算高度配合编号认证。冻结 RH、用于谱界的书面证明加区间复算、固定场谱和高斯有限窗的模型前提各自承担上述具体步骤。由统一作用选择场谱、质量、味联络及比较实际编号所需的味方向真空能仍是原统一问题的一部分。[原小角容差与无条件密度][tolerance] · [首钟稳定域][stability] · [倍高窗盒计数][rh-boxes] · [Omega Math][omega] · [冻结 RH][frozen-rh]


已公开的百万高度证书另给出整个 $0<\gamma_n\le10^6$ 前缀的最小角距 $>1.28882894891417\times10^{-7}$ 周，前缀共有 $1{,}747{,}146$ 枚计重零点。把这一下界代入内带与三组外带，每枚有稳定首钟的前缀编号都满足 $\Delta>0.05160$。这项有限推论引用百万高度证书的全临界带计数，因而同样适用于离开 RH 快筛的复算模式。[百万高度前缀证书][million]

## 复算

在公开源码的 replay 目录或 ZIP 解压目录，用 Python 3.12 与 python-flint 0.9.0 执行下列入口。外带程序在单线程 256 位 Arb 中复查七份来源的 SHA-256、精确有理角色距与投影系数、格和尾、有限积分和除数。内带沿用自己的入口。[外带程序][replay] · [内带程序][local-replay] · [公开 ZIP][archive]

~~~sh
python3 -B ch39-periodic-scalars-full-circle-exclusion.py
python3 -B ch39-periodic-scalars-local-angle-exclusion.py
~~~

[book]: https://github.com/the-omega-institute/trureturing-books/pull/5520
[model]: https://github.com/the-omega-institute/trureturing-experiments/blob/15f70e86ae103e96d56d6bdad12117ef0ee4d50b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-zero-wilson-crossing.md
[local]: https://github.com/the-omega-institute/trureturing-experiments/blob/ed9ebdd8ef759b7a6b9ac71fbc2d0c494ef644aa/experiments/ch39-omega-research/replay/ch39-periodic-scalars-local-angle-exclusion.md
[local-replay]: ch39-periodic-scalars-local-angle-exclusion.py
[energy]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[fermions]: ch39-small-wilson-angle-excludes-all-common-matching-windows.md#1-从共同半角色得到全带谱隙
[gram]: ch39-equivariant-low-spectrum-spin-gauge-obstruction.md
[asymmetric]: ch39-asymmetric-three-arc-gauge-exclusion.md#2-分别保留两塔谱隙
[tolerance]: https://github.com/the-omega-institute/trureturing-experiments/blob/fe6c558c9bd889a66b7b9a2ac740f0ed381efc3c/experiments/ch39-omega-research/replay/ch39-periodic-scalars-actual-zero-angle-tolerance.md
[stability]: ch39-adjacent-serre-real-phase-separation.md
[rh-boxes]: ch39-rh-reciprocal-log-dyadic-phase-boxes-fixed-scale.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[frozen-rh]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[replay]: ch39-periodic-scalars-full-circle-exclusion.py
[archive]: ../ch39-omega-math-replay.zip
[million]: https://github.com/the-omega-institute/trureturing-experiments/blob/b2c9a0b5e0f89ecfff24b3815d64a14f48f997de/experiments/ch39-omega-research/replay/ch39-periodic-scalars-million-height-prefix.md
