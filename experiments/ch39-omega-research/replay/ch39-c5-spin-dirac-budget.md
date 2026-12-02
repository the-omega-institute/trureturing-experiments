# 五循环绕行抵消提高短线 Dirac 塔的必要整数门槛

在原五步四环面、五座自旋 $0011$ 的 Dirac 味塔、168 个两档普通周期复标量分量、零标量 VEV 和 $M=M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}$ 上，固定每枚首钟选定的光滑稳定味联络 $A$。沿 $b=d(0,0,1,-1)$ 独立变分，$d$ 以周计。保留原自由一圈行列式、负手征自对偶消失公式和基本味秩。新增有限份塔的六倍超荷为整数 $q$、色弱维数为整数 $D\ge1$，固定体质量非负且与角无关。记 $B=\sum Dq^2$，$F(d)=[V_A(de)-V_A(0)]/M^4$，包括所列新增塔。整个 $|d|\le93.49\times10^{-9}$ 上有以下严格结论。[原整数证书][budget] · [原覆盖核][kernel] · [有理复算][replay]

| 新增塔的假设 | 排除的预算 | 归一化势的曲率下界 | 非零驻点所需 $B$ | 标准模型 $\mathbb Z_6$ 商群 | 完整 $\mathrm{SU}(5)$ 多重态 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 同型基本味塔，任意普通周期或二阶自旋 | $B\le53$ | $F''>0.0053$ | $\ge54$ | $\ge54$ | $\ge60$ |
| 每份同为 $0011$，去掉平坦扭转后的味联络有下述 $C_5$ 协变性 | $B\le61$ | $F''>0.0396$ | $\ge62$ | $\ge66$ | $\ge90$ |

在各自行的排除预算内，若 $0<|d|\le93.49\times10^{-9}$，则 $\operatorname{sgn}(d)F'(d)>c|d|$，其中 $c$ 为该行曲率下界。这一必要条件同时覆盖低、中、外三支的六个实际角盒。达到表中预算后，实际力仍取决于每座塔的带符号绕行核与质量。新增物质也改变规范跑动，原固定场表的交点须用新增谱重验。[三支和六枚零点][six] · [有限外支证书][outer]

## 去掉平坦扭转后的协变性

令 $\Lambda=\mathbb Z^5/\mathbb Z(1,1,1,1,1)$，$V=\mathbb R^5/\mathbb R(1,1,1,1,1)$，用唯一末坐标为零的代表。$q_*(w)$ 是五个坐标相对均值的平方偏差和，在周期坐标即 $w^{\mathsf T}G_0w$，其中 $G_0=I_4-\mathbf1\mathbf1^{\mathsf T}/5$。五循环 $C$ 将五步基 $v_i$ 映到 $v_{i+1}$。它保持 $\Lambda$、$q_*$ 和取向，因为五循环在 $\mathbb R^5$ 的行列式为一，共同平移直线上的作用为恒等。它保持原五角星极化 $f$，因而保持由 $f$、度量与取向确定的反向 Kähler 形式及复结构。原相邻步对的稳定 Serre 扩张带保平凡行列式的全纯提升。固定行列式的 Hermitian–Einstein 度量由稳定性唯一，拉回度量满足同一方程和归一化。所以该提升是幺正的，并且保 Chern 联络。物理取向下联络自对偶。[五步几何及保联络提升 §4][geometry] · [相邻步对构造 §§1–3][serre] · [精确实稳定域][stable]

对任一新增塔，足够的条件是同一度量的 $C$ 作用有一个保持味联络的幺正丛提升，允许不同于原五塔的味联络。弱化为一个覆盖 $C$ 的保联络丛同构也足够，证明只用其迭代。这里 $a_w(\tau)$ 定义为**去掉自旋和平坦超荷角色后**的负手征覆盖核迹。自对偶性把平方算子化为两份基本味协变 Laplace 算子。把味丛拉回 $V$，写 $T_w(x):\widetilde E_x\to \widetilde E_{x+w}$ 为甲板识别，$H_\tau(x+w,x):\widetilde E_x\to\widetilde E_{x+w}$ 为热核。设 $U_x:\widetilde E_x\to\widetilde E_{Cx}$ 是由底空间丛同构诱导的提升。它满足

$$
T_{Cw}(Cx)U_x=U_{x+w}T_w(x),\qquad
H_\tau(Cx+Cw,Cx)=U_{x+w}H_\tau(x+w,x)U_x^{-1}.
$$

第二式由协变 Laplace 算子的幺正共轭及热半群唯一性得到。因此 $T_{Cw}(Cx)^{-1}H_\tau(Cx+Cw,Cx)$ 和 $T_w(x)^{-1}H_\tau(x+w,x)$ 在起点纤维上共轭。迹的被积函数对 $\Lambda$ 周期，换元 $x\mapsto Cx$ 保持体积概率测度，积分得 $a_{Cw}(\tau)=a_w(\tau)$。平行四元数反酉给实系数，自伴性给 $a_{-w}=\overline{a_w}=a_w$，秩四 Kato 支配给 $|a_w|\le4k_w$。自旋 $0011$ 另乘 $(-1)^\ell$，其中 $\ell=w_3-w_4$。其旋转拉回可以改变自旋特征，因此等式用于未扭转的核。若只有底空间的等距作用 或丛的拓扑等变结构，仍需保联络提升或直接证实该迹等式。任意新增联络只用逐绕行上界时，仍须满足原实性、偶性与热核支配的假设。[原负手征覆盖核与实性][kernel] · [已有总角色旋转比较 §5][serre]

## 完整有理绕行和

记 $j=\operatorname{diam}(w)$、$L=5q_*(w)$，$S_J=\sum_{0<j\le J}\ell^2q_*^{-4}$，$S=\lim_J S_J$。非零共同平移类的轨道长为五。若非恒等旋转固定一个类，整数代表会被旋转成自身加常数，迭代五次给常数零，五个坐标遂都相等。对每个五点轨道 $O$，以 $\delta_i=\ell(C^iw)$ 记五次沿同一坐标对的差。写

$$
R_J=\sum_{O:\,j(O)\le J}
\frac{\left|\sum_{i=0}^4(-1)^{\delta_i}\delta_i^2\right|}{q_*(O)^4},
\qquad R=\lim_J R_J.
$$

对某座同旋等变塔在固定 $\tau$ 的零角曲率，五个 $a_{C^iw}(\tau)$ 相等，固定体质量权也相等。若用全体有向代表求和，则在每个代表上用 $\big|\sum_i(-1)^{\delta_i}\delta_i^2\big|/5$ 代替 $\sum_i\delta_i^2/5$。若枚举轨道一次，则直接使用上式。精确有理和由以下整数分壳给出，其中 $N_{j,L}$ 是该壳有向代表数，$P_{j,L}$ 是该壳内各五点轨道的绝对签名分子和。

$$
S_{14}=\frac{125}{2}\sum_{j=1}^{14}\sum_L\frac{N_{j,L}}{L^3},
\qquad
R_{14}=625\sum_{j=1}^{14}\sum_L\frac{P_{j,L}}{L^4}.
$$

十对坐标差平方的和为 $L$，置换平均给第一式。程序对每个 $(j,L)$ 另以直接差平方及轨道无符号求和验证同一矩。接收参数 $--exact$ 时，复算输出全部分壳整数及精确约分后的两个有理和。共有 221550 个非零类、44310 个五点轨道，严格区间为

$$
21.685992048147<S_{14}<21.685992048148,\qquad
18.713479740496<R_{14}<18.713479740497 .
$$

直径 $j$ 的壳计数为 $(j+1)^5-2j^5+(j-1)^5=20j^3+10j$，来自最小坐标置零后要求同时取到 $0,j$。最大和最小两个坐标的平方偏差给 $q_*\ge j^2/2$。置换平均后该壳贡献不超过 $80j^{-3}+40j^{-5}$，严格积分尾给 $S-S_J<T_J=40/J^2+10/J^4$。每个轨道的缺额非负，所以 $S_J-R_J$ 单调，至少保留直径 14 的缺额 $S_{14}-R_{14}>2.972512307650$。于是

$$
\frac{R}{S}=1-\frac{S-R}{S}
<\frac{R_{14}+T_{14}}{S_{14}+T_{14}}
<0.864208910237<0.86422,
\qquad T_{14}=\frac{3925}{19208}.
$$

## 从零角曲率到整数预算

沿用 $k=3/(2\sqrt5\,\pi^6)$ 与 $\beta=10^9/M=5\times10^{-8}$。周期标量在零角的曲率系数为正。对每个绕行，重档固有时积分除以无质量积分的损失至多 $\beta^2\pi^2q_*/3$，由 $v=\pi^2q_*/\tau$ 和 $1-e^{-x}\le x$ 得出。用 $J=1000$，以 $q_*\le5J^2/4$ 控制近壳，外壳按全损失估计。重档乘荷二矩 1194 后的损失，在 $kS$ 单位下严格小于

$$
L_m=1194\left(\frac{T_{1000}}{S_{14}}+
                \frac{\beta^2\pi_+^2(5/4)1000^2}{3}\right)
<0.002214620,
$$

其中 $\pi_+$ 是有理上界。轻档荷二矩为 60。令 $\bar r=(R_{14}+T_{14})/(S_{14}+T_{14})$。原五塔的负零角曲率绝对界为 $960kS\bar r$，新增任意二阶自旋的界为 $8BkS$，同旋等变新增塔的界为 $8BkS\bar r$。因子 8 是四维 Dirac 因子 2 乘负手征覆盖核复秩 4。固定非负体质量使每个热积分因子至多为一。同一塔上，这个质量因子与旋转次数无关。[原质量损失与归一化][budget] · [原四维变差证明][variation]

二阶绝对矩可和，保证全圆 $C^2$。绕行实系数及各自旋角色的实性给偶势与 $F'(0)=0$。对角非零时用逐项近远壳变差界。原有荷矩 $W_2=2214$、$W_4=40518$。新增预算至多 $b$ 时，由 $q\in\mathbb Z$、$D\ge1$ 得 $W_2\le2214+8b$、$W_4\le40518+8b\lfloor\sqrt b\rfloor^2$。取 $K=10^6$，$D_0=93.49\times10^{-9}$，在 $|d|\le D_0$ 上

$$
\frac{|F''(d)-F''(0)|}{k}
\le 8(2\pi)^2D_0^2 W_4[20(1+\log K)+10\zeta(3)]
  +2 W_2 T_K.
$$

近壳用 $1-\cos x\le x^2/2$、$|\ell|\le j$ 和 $q_*\ge j^2/2$，远壳用 $1-\cos x\le2$。除以 $S_{14}$ 后，在 $b=53,61$ 时的有理上界分别小于 $2.415400\times10^{-6},\,2.538717\times10^{-6}$，对应 $(W_2,W_4)$ 上界为 $(2638,61294),(2702,64430)$。将角变差及 $L_m$ 从 $1254-960\bar r-8b r_{\rm add}$ 扣除，$r_{\rm add}=1,\bar r$ 分别给严格 $kS$ 余量 $0.35,2.62$。用有理下界乘 $kS_{14}$ 得表中曲率，再从零角积分。原形状与联络保持固定的方向变分已经足以排除连续驻点。[近远壳推导][variation] · [有理常数的 Machin 与级数界][cross]

对标准模型商群中心生成元 $(\omega_3 I_3,-I_2,e^{i\pi/3})$ 取任一固定超荷块上的行列式。两个色弱行列式是连通半单群的角色，皆恒等于一，因此 $e^{i\pi Dq/3}=1$，即 $6\mid Dq^2$。对完整 $\mathrm{SU}(5)$ 表示，标准超荷生成元 $H=\operatorname{diag}(-2,-2,-2,3,3)$，取 $H_0=\operatorname{diag}(1,-1,0,0,0)$。$H_0$ 的权是整数，和为零，因此平方和为偶数。迹二次型在零迹对角空间上因置换不变而正比于平方和，比例 $I(R)=\operatorname{Tr}_R(H_0^2)/2$ 为整数，从而 $\operatorname{Tr}_R(H^2)=30I(R)$。将 $B$ 上取到相应倍数即得表中的数。每座新增塔各计一个完整全激活四维 Dirac 层时，超荷系数 $\Delta b_1\ge B_{\min}/45$。任意自旋行的三种下界依次为 $6/5,6/5,4/3$，同旋等变行为 $62/45,22/15,2$。在有限尺度上，激活权由实际质量与阈值决定。[原表示整除证明和四维系数][budget]

## 预定两臂作用的连续极小

只在本节令 $F_A$ 为原五塔与原标量的势，不加额外 Dirac 塔。取已有等幅反号作用 $G_A(d,z)=F_A(d)+\lambda\Re[z(1-e^{2\pi i d})]$，$|z|=1$、$\lambda=\beta$，相位和角允许独立变分。消去 $z$ 得 $H_A(d)=F_A(d)-2\lambda|\sin(\pi d)|$，非零角的最优相位为 $z_*=-i\operatorname{sgn}(d)e^{-i\pi d}$。[公开两臂定义与旧极小区间][arms]

这时可直接用绝对缺额。零角下界在 $k$ 单位下为 $294S_{14}+960(S_{14}-R_{14})-1194[T_{1000}+\beta^2\pi_+^2(5/4)1000^2(S_{14}+T_{14})/3]$。上界为 $1254(S_{14}+T_{14})+960(R_{14}+T_{14})$。取原 $W_2,W_4$ 并加减上节变差，得到

$$
6.4398<F_A''(d)<31.8261\quad (|d|\le D_0),\qquad
F_A''(d)>6.4352\quad (|d|\le4\times10^{-5}).
$$

对 $4\times10^{-5}\le|d|\le1/2$，已有全角下界 $F_A(d)\ge0.0081858d^2$ 且 $0.0081858(4\times10^{-5})>2\pi\lambda$，故 $H_A(d)>0$。在正半侧至 $4\times10^{-5}$，$H_A''>0$，$H_A'(0+)=-2\pi\lambda$，$H_A'(D_0)>0$。因此全局最低点恰为 $(\pm d_A,z_*(\pm d_A))$，且 $d_A$ 解 $F_A'(d_A)=2\pi\lambda\cos(\pi d_A)$。积分上述内窗曲率，

$$
\frac{2\pi\lambda\cos(\pi D_0)}{31.8261}<d_A<
 \frac{2\pi\lambda}{6.4398},\qquad
9.87<10^9d_A<48.79 .
$$

之前的绝对角区间为 $(9.27,73.82)\times10^{-9}$ 周。新曲率给 $-7.664\times10^{-15}<H_A(d_A)<-1.5505\times10^{-15}$，下界来自 $6.4398d^2/2-2\pi\lambda|d|$，上界用公共有理试点 $2\pi_-\lambda/31.8261$ 和正弦的三次下包围。[全角二次界][scalars] · [原两臂消元][arms] · [有理复算][replay]

## 六枚实际角与证据范围

表的能隙是 $G_{A(u_n)}(d_n,z_n)-H_{A(u_n)}(d_{A(u_n)})$ 的严格下界，以 $10^{-16}$ 为单位。令 $s_n$ 为整个绝对角盒距 $(9.87,48.79)\times10^{-9}$ 的最短距离。积分 $H_A''>6.4398$ 给至少 $6.4398s_n^2/2$ 的角代价，再加原 Arb 复算给出的有符号相位罚项下界。六点到同首钟最低能均严格高逾 $6.43\times10^{-16}$，乘 $M^4$ 即 $1.0288\times10^{50}\,\mathrm{GeV}^4$。两臂作用对同首钟的比较不需要味基线的值。[已公开相位罚项与计数证书][arms] · [六点原规范流][six] · [外支独立证书][outer]

| 支 | 实际编号 | $10^9d$ 严格开区间 | 原两档全顶带 $\Delta$ 上界 | 两臂同首钟能隙下界 |
| --- | ---: | --- | ---: | ---: |
| 低 | 11261467729 | $(2.210681,2.210682)$ | 0.000788444 | 6.4389 |
| 低 | 17407131733 | $(-2.221625,-2.221624)$ | 0.000452556 | 11.7435 |
| 中 | 8533062591 | $(6.812833,6.812835)$ | 0.000360069 | 16.1309 |
| 中 | 9246927185 | $(-6.815135,-6.815133)$ | 0.000309079 | 42.9904 |
| 外 | 1665780304 | $(-93.3795355399,-93.3795355397)$ | 0.0001421 | 603.5589 |
| 外 | 2852211511 | $(93.4152325953,93.4152325955)$ | 0.0001090 | 561.0114 |

《OMEGA MATH》所引的冻结 RH 声明给经典非平凡零点的全局临界线定位。上述六枚各由全临界带端点计数差一及 Hardy $Z$ 异号独立隔离。原两臂三钟 Haar 分布另用频率分离及兰道公式，允许在稳定首钟邻域用实际编号逼近连续低能值。这个逼近保留原两臂证书所列关于共同味基线的量词。角力和整数预算属于给定一圈物理模型的书面推导和有理证书。共同作用产生味基线、标量 VEV、稳定半径和非零角，新增阈值重验及两项规范差严格为零，仍是第 39 章统一问题的输入或待证结论。[OMEGA MATH][omega] · [冻结 RH][rh] · [原三钟 Haar 推导][arms] · [原径向证书][radial]

限定公开树 $4dc12c81$ 与 $f51a78fb$，已见先例为保联络旋转后的总角色谱比较、逐绕行取绝对值的整数门槛，以及预定两臂的旧极小区间和有限素数相位驻点证书。在这些公开研究索引及所指源码中未见本页的五点签名分壳或据此得到的预算。[旋转先例][serre] · [旧整数门槛][budget] · [旧两臂结果][arms] · [有界绕数证书][primephase]

## 重放

在复算目录或公开 ZIP 解包目录运行。这三种模式只需 Python 3 标准库，使用有理数检查热核估计的数值后果、表示预算及六枚已认证角盒。带 $--exact$ 的模式逐行给出完整有理和的整数输入。

~~~sh
python3 -B ch39-c5-spin-dirac-budget.py
python3 -B -O ch39-c5-spin-dirac-budget.py
python3 -B -O ch39-c5-spin-dirac-budget.py --exact
~~~

实际零点计数、相位和相位罚项可用原证书重放。此命令需要 python-flint 0.9.0。

~~~sh
python3 -B -O ch39-two-fixed-mass-prime-clock-cross-action.py
~~~

[replay]: ch39-c5-spin-dirac-budget.py
[budget]: https://github.com/the-omega-institute/trureturing-experiments/blob/4dc12c81a753ee3ed6ed750f0b58386cda0354ba/experiments/ch39-omega-research/replay/ch39-three-branch-dirac-integer-budget.md
[kernel]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[geometry]: ch39-cyclic-five-step-orbit-serre-index.md
[serre]: https://github.com/the-omega-institute/trureturing-experiments/blob/4a0fd49b801d95db84805d4a145287d4cba1ca04/experiments/ch39-omega-research/replay/ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md
[stable]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-adjacent-serre-real-phase-separation.md
[variation]: https://github.com/the-omega-institute/trureturing-experiments/blob/0b7f81b9708c2c4e371b74ecdcecd0be5b322d49/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-short-line-restoring-force.md
[cross]: https://github.com/the-omega-institute/trureturing-experiments/blob/8c908aef439f7319a6fc5152fc5cf7277eefc414/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-cross-background-angle-cost.md
[scalars]: https://github.com/the-omega-institute/trureturing-experiments/blob/655776a7c37061b31e8888fd7f608d39fb069e07/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-periodic-scalars.md
[six]: https://github.com/the-omega-institute/trureturing-experiments/blob/6ac4813cec63e400aa874f34e0de6048975e8002/experiments/ch39-omega-research/replay/ch39-three-scale-reflected-zero-pairs.md
[outer]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[arms]: https://github.com/the-omega-institute/trureturing-experiments/blob/f51a78fbb423af7291fa48658130768baf4ceb59/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-prime-clock-cross-action.md
[primephase]: https://github.com/the-omega-institute/trureturing-experiments/blob/f51a78fbb423af7291fa48658130768baf4ceb59/experiments/ch39-omega-research/replay/ch39-six-zero-two-arm-stationarity.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
