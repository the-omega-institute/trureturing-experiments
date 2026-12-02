# 有限素数相位何时可从 Wilson 角的真空比较中消去

在第 39 章固定两档体质量模型中加入能量密度 $J(u,Ax+qd)$。$x$ 是有限组互异素数钟，$d$ 是原 Wilson 差钟，整个相位表由整数矩阵 $A$ 和整数列 $q$ 给出。同一个 $J$ 可以直接耦合表中的多行。若 $\operatorname{rank}_{\mathbb Q}A=\operatorname{rank}_{\mathbb Q}[A\mid q]$，对每个首钟 $u$ 最小化素数相位后，$J$ 只给味基线加一项。实际 ζ 零点上的能量下确界等于修正基线的下确界，原规范流的每个达标编号距它仍严格超过 $1.1958949200288\times10^{48}\,\mathrm{GeV}^4$。秩增加时已有两个共用同一只素数钟的相位能产生角势。 [原绝对能隙][gap] · [固定载频的全塔素数残差][residual] · [三支实零点证书][pairs]

## 相位像的精确判据

用周计角，记 $\mathbb T=\mathbb R/\mathbb Z$。设 $A\in\mathbb Z^{m\times k}$，$q\in\mathbb Z^m$。令 $H=A\mathbb T^k\subset\mathbb T^m$。固定 $d$ 时可取的相位集合是 $H+qd$。以下三条等价。

1. 对所有 $d\in\mathbb T$，$H+qd=H$。
2. $\operatorname{rank}_{\mathbb Q}A=\operatorname{rank}_{\mathbb Q}[A\mid q]$。
3. 每个满足 $y^{\mathsf T}A=0$ 的 $y\in\mathbb Z^m$ 都满足 $y^{\mathsf T}q=0$。

由第 1 条，对任一第 3 条中的 $y$，字符 $z\mapsto \exp(2\pi i y^{\mathsf T}z)$ 在 $H$ 上恒为一，在 $H+qd$ 上等于 $\exp(2\pi i y^{\mathsf T}q\,d)$。后者对所有 $d$ 恒为一，故 $y^{\mathsf T}q=0$。有理左零空间的一组基可逐向量清除分母，得到整数向量。第 3 条使 $q$ 与整个有理左零空间正交，故 $q$ 在 $A$ 的有理列空间，得到第 2 条。由第 2 条取 $c\in\mathbb Q^k$ 使 $Ac=q$。固定 $d$ 后选任意实提升 $\widetilde d$，把 $x$ 平移 $c\widetilde d$ 的模一类。该平移把 $\mathbb T^k$ 映到自身，并使 $Ax+qd=A(x+c\widetilde d)$，故第 1 条成立。可取相位集合的结论和 Haar 推前结论同时成立，因为平移保 Haar。

逐个 $d$ 都能吸收，只需要 $q\in A\mathbb Q^k$。存在同一个全局周期整系数平移 $x\mapsto x+cd$，则恰需 $q\in A\mathbb Z^k$。即使允许任意连续周期平移 $t:\mathbb T\to\mathbb T^k$ 满足 $At(d)=qd$，也有相同的整数条件。取 $t$ 在实轴上的连续提升 $\widetilde t$，则 $A\widetilde t(s)-qs$ 是连续的整数向量，故为常量。一个周期的增量 $w=\widetilde t(s+1)-\widetilde t(s)\in\mathbb Z^k$ 满足 $Aw=q$。例如 $2x+d$ 的像始终是全圆，但 $2c=1$ 无整数解。选定提升后可平移 $d/2$，换提升可能换到倍角映射的另一条原像。有限网格也有自己的条件。模 7 时倍乘 2 可逆，模 8 时平移一格把偶数像移到奇数像。

## 实际零点、Haar 极限与真空下确界

用原几何 $\theta_s=\arccos(1-s/1734)$，定义角频率 $\omega_u=\theta_{724}-\theta_{244}$、$\omega_d=-(\theta_{804}-\theta_{724})$。在按重数排序的正高度 $\gamma_n$ 取 $(u_n,d_n)=(\omega_u,\omega_d)\gamma_n/(2\pi)\pmod1$。对固定互异素数 $p_1,\ldots,p_k$，取 $x_{j,n}=\gamma_n\log(p_j)/(2\pi)\pmod1$。联合 Haar 直接采用公开的 $780d5a109$。它从双钟代数频率分离、素数唯一分解与 Gelfond–Schneider 排除零频率，再在冻结经典 RH 下用 Landau 公式和 Weyl 判据处理实际计重编号。因此任意正体积开盒含无穷多实际编号。该文已处理角无关的素数基线及固定素数开窗。这里取全部自由素数相位，允许 $J$ 含显式 Wilson 位移。 [联合 Haar 及原素数开窗结论][haar] · [冻结 RH][rh] · [OMEGA MATH][omega]

固定原五座 Dirac 塔、自旋 $0011$、七行两档普通周期标量、零 VEV 和 $M=2\times10^{16}\,\mathrm{GeV}$。写原角激发为 $M^4F_{A(u)}(d)$，其中 $A(u)$ 是味联络，整数相位矩阵 $A$ 独立于这条联络。稳定域 $U=\mathbb T\setminus\{0,1/2\}$，比较域 $S$ 可取 $U$ 或 $U_\eta=\{u:\operatorname{dist}(u,\{0,1/2\})\ge\eta\}$，$0<\eta<1/4$。设 $B:S\to\mathbb R$ 连续且下有界。取实值 $J$ 在 $S\times(H+q\mathbb T)$ 上联合连续且下有界。以最近整周代表计算 $d$，原势满足全圆 $F_{A(u)}(d)\ge0.0081858d^2$ 和统一小角界 $F_{A(u)}(d)\le17d^2$（$\lvert d\rvert\le d_*=93.49\times10^{-9}$）。增加的能量项按同一减除处方比较。规范达标沿用原固定规范流，能标 $10^{13}\le\mu/\mathrm{GeV}\le10^{15}$、顶输入 $y_t(1\,\mathrm{TeV})\in[0.8573,0.8659]$，在某处 $\Delta\le0.001$。 [模型、统一角界与达标判据][gap] · [径向变化的原一圈证书][radial]

秩相同时定义 $C(u)=\min_{z\in H}J(u,z)$。紧性给出最小值，$J$ 在局部紧首钟窗与 $H$ 的乘积上一致连续，故 $C$ 连续。设 $m=\inf_{u\in S}\bigl(B(u)+C(u)\bigr)$。对任一实际编号的总能量 $E_n=B(u_n)+M^4F_{A(u_n)}(d_n)+J(u_n,Ax_n+qd_n)$，有 $E_n\ge m+M^4F_{A(u_n)}(d_n)$。

反向取任意 $\varepsilon>0$。选使 $B(u)+C(u)<m+\varepsilon/3$ 的 $u$，在 $S$ 的端点可用连续性从内侧取这样的首钟。取 $x_0$ 达到 $J(u,Ax_0)=C(u)$。由 $B,J$ 的连续性，在 $(u,0,x_0)$ 附近可以取一个正体积开盒，首钟弧在 $S$ 内，并且 $B(u')+J(u',Ax'+qd')<m+2\varepsilon/3$。将差钟窗缩到 $17M^4(d')^2<\varepsilon/3$，联合 Haar 给无穷多实际编号进入开盒，于是
$$
\inf_{n:\,u_n\in S}E_n=m=\inf_{u\in S}\left(B(u)+\min_{z\in H}J(u,z)\right).
$$
若实际编号取得下确界，它须同时有 $d_n=0$、$B(u_n)+C(u_n)=m$、$J(u_n,Ax_n)=C(u_n)$。这里的逼近没有给有限截止或零角精确命中。若 $\eta=1/4$，$S$ 仅有两点，开盒论证不适用。

原达标必要条件 $\lvert d\rvert>d_0=1.874\times10^{-9}$ 把 $d$ 分成两段。在 $d_0<\lvert d\rvert\le d_*$ 时原近角曲率证书给 $M^4F_{A(u)}(d)>M^4(4.25661/2)d_0^2=1.1958949200288\times10^{48}\,\mathrm{GeV}^4$。在 $\lvert d\rvert>d_*$ 时全圆下界给 $M^4F_{A(u)}(d)>1.14475205476128\times10^{49}\,\mathrm{GeV}^4$。取较小值 $G$，每个达标编号满足 $E_n-m>G$。任给 $0<r<G$，某个实际编号能做到 $E_n<m+r$，包含它的所有有限前缀的最低能量编号都失配。此处无需限制 $J$ 的角振幅。对固定 $J$，即使秩增加，也可能恰好有与 $d$ 无关的逐首钟最小值。秩判据刻画对任意此类 $J$ 都可消除 Wilson 位移的情形。 [全尺度原证书及有理端点][gap]

只依赖首钟的基线可以直接并入 $B$。若某个纯素数基线也读取耦合使用的同一相位，须把它的读出作为 $q$ 分量为零的行并入 $A$，统一对整个 $J$ 取极小。比如 $J=B_p(x)+K(x+d)$ 的相位列是 $(x,x+d)^{\mathsf T}$。如果改用第二个互异素数的相位并写 $B_p(x_1)+K(x_2+d)$，则 $A=I_2$，此时可消元。$ff37c2765$ 的 $T$ 级素数残差是高度归一的特定探针，和按 $N(T)$ 归一的联合 Haar 相容。两者都不能把共用一个素数相位的两行视作独立。 [固定载频的全塔素数残差][residual]

## 共用一只素数钟的两行反例

取 $A=(1,1)^{\mathsf T}$，$q=(0,1)^{\mathsf T}$，整数左关系 $y=(1,-1)^{\mathsf T}$ 满足 $y^{\mathsf T}q=-1$。两相位之差固定等于 $d$，消去 $x$ 后仍有一个角。对 $a,b>0$，取同号基元 $J_{\mathrm{same}}=-a\cos(2\pi x)-b\cos(2\pi(x+d))$ 和反号基元 $J_{\mathrm{opp}}=-a\cos(2\pi x)+b\cos(2\pi(x+d))$。将每式写成 $-e^{2\pi ix}(a\pm be^{2\pi id})$ 的实部，取 $x$ 使括号转到非负实轴，得
$$
\begin{aligned}
\min_x J_{\mathrm{same}} &=-\sqrt{a^2+b^2+2ab\cos(2\pi d)},\\
\min_x J_{\mathrm{opp}} &=-\sqrt{a^2+b^2-2ab\cos(2\pi d)} .
\end{aligned}
$$
取 $a=b=L>0$，两式分别为 $-2L\lvert\cos(\pi d)\rvert$ 和 $-2L\lvert\sin(\pi d)\rvert$，耦合自身分别选择零周和半周。同号例加上原 $F$ 后仍在零周给出下确界 $\inf_S B-2L$，同样保留 $G$，因为每个角的耦合下界都是 $-2L$ 且零周可达。若只要求同一个连续耦合检测像集变化，可以取 $J(u,z)=\cos(2\pi y^{\mathsf T}z)$。它在每个像集上是常量 $\cos(2\pi y^{\mathsf T}q\,d)$，所以只要有一个非零的阻碍字符，合适的耦合就会留下角依赖。把该字符耦合改为 $L(\cos(2\pi y^{\mathsf T}z)-1)$，则它在零周恒为零。取一个处于统一小角窗内且 $y^{\mathsf T}q\,d\notin\mathbb Z$ 的固定 $d$，再选足够大的 $L$，这项降能便严格超过 $17M^4d^2$。由联合 Haar，实际下确界也严格低于零周基线。这给出对任意 $J$ 保留零周下确界所需的秩条件。

反号例中令 $s=L/M^4$。对 $0<\lvert d\rvert\le d_*$，由 $\lvert\sin(\pi d)\rvert\ge2\lvert d\rvert$，逐角消元后的能量相对 $B(u)$ 至多为 $M^4(17d^2-4s\lvert d\rvert)$。这在足够小的非零角为负。选一个严格满足它的固定 $d$，以联合 Haar 逼近这个差钟、使耦合极小的素数相位，以及任意接近 $\inf_SB$ 的首钟。统一小角上界和 $B,J$ 的连续性给实际编号上的下确界严格低于 $\inf_SB$。取可复算的 $s=10^{-10}$ 与 $d=10^{-11}$ 就已足够。另一方面，$\lvert\sin(\pi d)\rvert\le\pi\lvert d\rvert$。对每个达标角，用 $\pi<22/7$ 后，两段都满足
$$
2s\pi < (4.25661/2)d_0,\qquad
2s\pi < 0.0081858\,d_* .
$$
分别代入近、远两条原角下界，得到每个达标编号 $E_n>B(u_n)\ge\inf_SB$。故该强度下真空下确界已经变了，但达标者仍不能取得它。半周的耦合最小值也需要和原势在半周的代价比较。原微角的选择需要在同一能量和同一相位约束下做全局比较，并核验允许变分方向的稳定性。

另取较强的 $s=10^{-6}$，在 $32a07d22$ 的两枚已达标实际编号上直接用 $p=2$ 的真实相位。Arb 逐枚重查全临界带计数与 Hardy $Z$ 异号。下表为区间的约值，复算保留严格不等式。

| 编号 | $x_2$（周） | $d$（周） | $J_{\mathrm{opp}}/L$ | 逐角自由极小值除以 $L$ |
| --- | ---: | ---: | ---: | ---: |
| 1665780304 | 0.6584865823510723 | $-9.337953553984\times10^{-8}$ | $-4.9237294342244\times10^{-7}$ | $-5.8672092569514\times10^{-7}$ |
| 2852211511 | 0.3781093632206010 | $9.341523259548\times10^{-8}$ | $-4.0684575544110\times10^{-7}$ | $-5.8694521691070\times10^{-7}$ |

两枚的真实相位能量都严格高于各自逐角自由极小值。用 $17d^2$ 加上各枚真实相位的反号项，仍都严格低于各自的零角味基线。这只比较同一首钟的两个能量，并保留了原流的达标标签。它没有给出任一编号为完整真空。 [两枚原匹配证书][actual] · [三组异号编号及模型范围][pairs]

冻结 RH 给全局临界线位置。实际编号有各自的有限计数和变号见证。矩阵判据、真空推论及反例是书面推导，整数、有理数与 Arb 复算核对其中的有限输入。给定的反号项与强度是新增模型输入。第 39 章仍须从共同物理作用确定这些相位耦合、跨味联络基线、径向局部项与稳定性，并复核相互作用改变谱时的规范匹配。 [原全圆径向证书][radial] · [研究图谱][roadmap]

## 重放

使用 Python 3.12 和 python-flint 0.9.0。程序在单线程 192 位 Arb 下检查三列有理秩、模 7 与模 8 的相位像、原能隙的精确有理值、两种耦合的最小值和两枚实际编号的相位能量。 [复算程序][replay]

~~~sh
python3 -B ch39-finite-prime-wilson-affine.py
python3 -B -O ch39-finite-prime-wilson-affine.py
~~~

[replay]: ch39-finite-prime-wilson-affine.py
[roadmap]: ../README.md#统一问题研究图谱
[gap]: https://github.com/the-omega-institute/trureturing-experiments/blob/8347fe7548e0d70d70af8c174a113860206d475c/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-absolute-vacuum-gap.md
[residual]: https://github.com/the-omega-institute/trureturing-experiments/blob/ff37c276518baf473721434c9b15efa2303062a7/experiments/ch39-omega-research/replay/ch39-kk-scalar-prime-power-residual.md
[pairs]: https://github.com/the-omega-institute/trureturing-experiments/blob/6ac4813cec63e400aa874f34e0de6048975e8002/experiments/ch39-omega-research/replay/ch39-three-scale-reflected-zero-pairs.md
[haar]: https://github.com/the-omega-institute/trureturing-experiments/blob/780d5a1096efec76d6c7abdb77d83ea8dbdef8c1/experiments/ch39-omega-research/replay/ch39-two-clocks-prime-phases.md
[actual]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
