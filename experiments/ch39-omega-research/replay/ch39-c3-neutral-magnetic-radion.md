# 中性短磁线与十九点壳的角度、半径联合极小

在指定的整周平坦壁底上，给原五座 Dirac 塔和两档 168 个复标量分量加一座 SM 中性辅助线。固定自旋 $0011$、形状、味联络、辅助磁背景、标量背景零、$M_0=2\cdot10^{16}\,\mathrm{GeV}$、$m=10^9\,\mathrm{GeV}$。取 $\lambda(M)=m/M$ 及 $T=\tau/\lambda^2=29/21$。使用正八维 Einstein–Hilbert 动能对应的四维截断势，在下文给定的局部项预算内，可取两个有限系数使 $M_0$ 上出现平直的严格联合局部极小。每个有号角的绝对值在 $6.790266$ 至 $6.790273$ 纳周之间。短线角、呼吸模及有限个独立素数相位全部参与 Hessian。原全塔规范流在同一个 $\log(\mu/\mathrm{TeV})=26.65036$ 上对整个 $y_t(1\,\mathrm{TeV})\in[0.8573,0.8659]$ 有 $\Delta<0.000385307$，且三支逆耦合均大于 $25.70$。这是给定减除和背景的一圈势构造，辅以原两圈规范流。[原 C3 全圆证书][c3] · [原规范流][flow] · [复算][replay]

## 场表与短磁热谱

原场表沿用 $(6Y,\dim r_2,\dim r_3,N,m_r/\mathrm{GeV})$ 七行 $(1,2,3,10,10^9),(-4,1,3,9,10^9),(2,1,3,9,10^9),(-3,2,1,15,10^9),(6,1,1,9,10^9),(1,2,3,2,0),(-4,1,3,1,0)$。新增一份无体质量的复八维 Dirac 场，SM 和原味群都取平凡表示，单独耦合到一条单位荷磁线，原内部 $q_{\rm SM}=0$，辅助背景随半径只改变度量。取通量 $e^{12}$ 和固定平坦扭转 $\kappa=(1/6)e^3+(1/3)e^4$。这条线的连接及扭转独立于原短线 Wilson 角和素数相位。八维 Dirac 场含两个相反八维手征，抵消该场的手征规范和混合反常。固定背景也可用单份八维 Weyl 热谱定义一份行列式输入。若按原线及其完整共轭各加一份 Weyl，两个正谱相同，局部反常多项式中 $F^5,F^3p_1,Fp_i$ 的奇电荷项抵消。此处数值以一份八维 Dirac 场的两份正谱为准。[原两档质量与阈值][fields] · [短线与其共轭][line] · [正谱倍数及减除][anomaly]

写 $G_0=I-\mathbf1\mathbf1^{\mathsf T}/5$，周期一坐标上的物理内度量为 $(2\pi R)^2G_0$，$M=R^{-1}$。零平面的 Gram 为 $H=\left(\begin{smallmatrix}4&-1\\-1&4\end{smallmatrix}\right)/5$。用 $P_{\rm int}=D_{\rm int}^2/(4\pi^2)$ 表示周期一参考度量上的归一化平方算子。物理 $m_j^2=M^2\lambda_j(P_{\rm int})$。零格合成扭转的两分量同余于 $(1/2\pm1/6,1/2\pm1/3)$，其中两个符号一起取。对归一化能量 $H^{-1}[n+a]=(4x^2+2xy+4y^2)/3\ge x^2+y^2$，枚举 $n\in[-1,1]^2\cap\mathbb Z^2$ 得最小恰为 $2/9$。盒外至少一个残差绝对值不小于 $7/6$。磁激发步长 $2k=\sqrt3/\pi>0$，故没有新增四维无质量模。每一内手征的热迹是 $\Theta_{H,a}(t)\coth(kt)$。Poisson 零频给出 $C\coth(kt)/t$，$C=\pi\sqrt{3/5}$。有限扭转只进入指数小项。一份四维 Dirac 配对计一次的 $t^2$ 系数及谱 ζ 值为
$$
 a_{t^2}=-C k^3/45=-\frac{1}{40\sqrt5\pi^2},\qquad
 \zeta_{P_{\rm int}}(-2)=2a_{t^2}.
$$
四维复 Dirac 行列式每个本征质量贡献 $-m_j^4[\log(m_j^2/\mu_R^2)-3/2]/(16\pi^2)$。取固定 Jordan 减除尺度 $\mu_R$，一份谱的正对数系数 $B_1=1/(320\sqrt5\pi^4)$。一份的有限谱值为 $[\zeta_{P_{\rm int}}^{\prime}(-2)+(3/2)\zeta_{P_{\rm int}}(-2)]/(16\pi^2)$，两份加总再加选定的有限局域项给 $A_s$。所选场表的 $B=2B_1$，其中 $1.434714\cdot10^{-5}<B_1<1.434715\cdot10^{-5}$。[热核与谱 ζ 归一][anomaly]

## 平直条件与 Schur 补

写 $Q(M)=\kappa_E M^{12}$、$\kappa_E=M_0^{-8}$。在原场取绕行减除、固定辅助场取谱 ζ 减除的模型中，总势为
$$
 V=aM^4+bM^8+cM^{12}+U_A+W+V_s,\qquad
 V_s=Q(M)[A_s+B\log(M^2/\mu_R^2)].
$$
$U_A$ 是原场绝对绕行势。$W=-QT\lambda^2 L(s)$ 是素数相位取极小后的统计项，其中 $t=|d|$、$h=2\sin(\pi t)$、$s=h/(T\lambda)$ 及 $L=\log[(7e^s+12e^{-s/2})/19]$。上述 $V_s$ 从 Jordan 势乘 $(M/M_0)^8$ 得到。若改写成 Einstein 单位，减除单位同乘 $(M/M_0)^2$，以保持同一个已匹配作用。[原局部幂次及度量变换][powers] · [统计迹][c3]

取 $eta=bM_0^8/Q(M_0)=B/4$，$D=\partial_{\log M}$，$P=(D-4)(D-12)$。以下 $u=(U_A+W+V_s)/Q$、$v=D(U_A+W+V_s)/Q$ 均取在 $(M_0,d_*)$。把 $V=DV=0$ 作为两个精确的匹配条件，解为
$$
 \frac{aM_0^4}{Q(M_0)}=\frac{v-12u}{8}-\frac{\beta}{2},\qquad
 \frac{cM_0^{12}}{Q(M_0)}=-\frac{v-4u}{8}-\frac{\beta}{2}.
$$
吸收 $u$ 后的 $c$ 归一值为 $-\beta/2-(v-12u)/8$。复算检验 $|v-12u-2B|<10^{-13}$。所以前式给 $B/8$，吸收 $u$ 后的系数给 $-3B/8$，两者误差均小于 $1.25\cdot10^{-14}$。裸有限 $c$ 由上式和固定背景的绝对值决定。$P V_s=16BQ$，$P(bM^8)=-16bM^8$。在平直驻点 $D^2V=PV$。[原消元][radial]

对 $s_m=(m/M)^2$、$L_w=\pi^2 q_*(w)$，沿用 $I_j=\int_0^\infty \tau^{j-5}e^{-s_m\tau-L_w/\tau}\,d\tau$。逐绕行使用 $12s_m I_1+4s_m^2 I_2\le12s_m I_1(0,L_w)$，且 $I_1(0,L_w)=2L_w^{-3}$。共有 153 个正体质量分量。五坐标直径为 $j$ 的壳有 $20j^3+10j$ 项，$q_*\ge j^2/2$、$|\ell|=|w_3-w_4|\le j$，所以
$$
 \sum_{w\ne0}|\ell|q_*^{-3}
 \le160\zeta(2)+80\zeta(4)<500.
$$
同一界包围无权和。用标量归一系数 $1/(16\sqrt5)$，得 $|PU_A|/Q<1.139\cdot10^{-13}$。记 $R_s=L'$、$R_s'=L''$。热项全径向贡献为
$$
 PW/Q=T\lambda^2(12L-5sR_s-s^2R_s'),\qquad |PW|/Q<10^{-13}.
$$
由此径向曲率除以 $Q$ 约为 $12B$。[绝对核与质量导数][radial]

在角驻点，$12\partial_d V$ 消去。$D\partial_d V/Q$ 只剩正质量标量核 $2s_m I_1$ 的角导数及热项。前者再用上面的 $|\ell|$ 绝对和及每个电荷的 $2\pi|q_r|$。在正根，后者为 $\lambda h'(R_s-sR_s')$。C3 响应给 $0<R_s-sR_s'\le R_s\le1$，所以热项绝对值不超过 $2\pi\lambda$。负根有相同绝对界。总混合小于 $3.15\cdot10^{-7}$，且 C3 的解处 $V_{dd}/Q>0.157$。因此消去短线角的径向 Schur 补除以 $Q$ 严格大于 $0.00034433$。其正性与正的呼吸模和 Wilson 角动能相容。[原 C3 曲率][c3] · [Arb 证书][replay]

## 恢复独立素数相位

取有限个互异素数，令 $w_p=\lambda r_p$、$r_p>0$ 及 $\sum_p r_p=1$，径向固定 $r_p$。在任一有号根附近用弧度坐标 $\eta_p$ 表示相位相对各自最优值的偏差，使两臂合成振幅为 $-\lambda h\sum_p r_p e^{i\eta_p}$。该坐标变换在 $d\ne0$ 的邻域可逆。对任意相位速度 $x$，令 $m_1=\sum_p r_p x_p$、$m_2=\sum_p r_p x_p^2$、$p=7e^{3s/2}/(7e^{3s/2}+12)$。由自由能二阶导数的倾斜平均减方差，在 $\eta=0$ 有
$$
 \partial_x^2 W/Q=\lambda h\bigl[R_s m_2-\tfrac34 s(1-p)m_1^2\bigr].
$$
第一项来自壳能的二阶导数，第二项来自两支六重共轭能量的一阶导数方差。由 $m_1^2\le m_2$，复算在整个角盒给出严格下界 $3\cdot10^{-16}m_2$。每个 $d,M$ 的 $\eta=0$ 都是相位驻点，因此该坐标下的相位—短线角及相位—半径混合块都为零。由 Hessian 在驻点按坐标变换作合同变换，原相位坐标也有同样的严格局部极小。该结论要求势的相位变量独立且有正权。若将它们作物理传播模，还需给正定动能。[原 C3 相位最优][c3]

## 辅助规范场及移离平坦壁的条件

若辅助磁线作外加背景，以上场表给出固定背景截断中的极小。可以把所需正 $b$ 取为该外加源的局域 $F^2$ 响应系数，并要求同幂次其余输入的总和落在同一预算内。若将该 $U(1)$ 动力学化，采用 $F=2\pi e^{12}$、单位荷连接和 $F_{ab}F^{ab}/(4g_8^2)$，记 $\rho=2\pi R$，则 $F_{ab}F^{ab}=6(2\pi)^2/\rho^4$，体积为 $\rho^4/\sqrt5$，故
$$
 b_{\rm aux}M_0^8=\frac{6\pi^2}{\sqrt5\,g_8^2},\qquad
 \beta_{\rm aux}=\frac{6\pi^2}{\sqrt5\,g_8^2M_0^4}
 =\frac{3}{8\pi^2g_4^2},\qquad
 g_4^2=\frac{\sqrt5\,g_8^2M_0^4}{(2\pi)^4}.
$$
若辅助线承担全部 $b$ 预算，需 $g_8^2M_0^4\simeq3.691735\cdot10^6$、$g_4^2\simeq5296.586$。若另有非负经典通量能，则预算内所需的 $g_4^2$ 更大。即使放宽到任意能给正径向曲率的 $\beta$，在无负中项且沿用此场表时，复算给出必要条件 $g_4^2>1300$。这远超弱耦合，已算的一圈势无法控制这一动力学版本。沿磁平面的两个平坦扭转在常曲率谱和 Maxwell 项中等谱，给出平坦 Wilson 方向。零平面扭转会改变 $\Theta_{H,a}$。本页的复算严格排除所指定的六阶扭转在自由辅助势中驻定。独立释放该扭转后，半角色证书给出唯一的核面最小总角色 $(1/2,1/2)$。内部曲率应力也进入未求解的形状方程。平直声明限于固定辅助背景、形状、味联络和额外扭转的 EH 加势截断。原规范流额外假定壳统计作用对带荷阈值的反馈可忽略。整数壁的平坦读数是正谱底的边界处方，SM 边界流仍按原实验输入。平坦底自身无法提供平滑荷三丛的手征指标。[自由辅助势的半角色证书][auxangle] · [与形状和度量变分的关系][powers]

对每个充分靠壁的**固定**平滑 $A$，原 $C^2$ 接续给 $|F_A''-F_{\rm flat}''|_\infty<10^{-6}$。复算把这个误差整段计入 $F_A'(t)/t$，也沿用稳定半角色隙，因此同一角盒、规范证书和严格 Hessian 界有效。每个 $A$ 都要在其绝对绕行基线和给定 $b$ 预算上解一次平直方程。同一 $\beta$ 下，两个背景共用 $a,c$ 的充要条件是各自极小处的 $u,v$ 都相等，这是平直方程的可逆性。相对 $C^2$ 接续只约束角差值。原费米子绝对绕行基线在这套减除中也收敛，因为各非零绕行逐项收敛并受可求和的 $q_*^{-4}$ 支配。收敛仍只给系数的极限，具体的 $u,v$ 等式和味方向极小还需验证。原平坦塔的紫外零绕行项没有磁性对数。原标量的零绕行是体积乘固定物理质量的局域真空项，在这条 Einstein 路径上可归入 $aM^4$。平滑味塔若改用保留其绝对局域谱对数的共同八维减除，须重算原塔对数、局域通量与附加径向项，合计后再检查 $16(B-\beta)+ (PU_A+PW)/Q$ 及混合曲率。泡点基线及跨背景的同系数匹配需要独立证据。固定 $M_0$ 与绝对真空能为零是存在性匹配条件。[原壁接续][wall] · [径向减除范围][powers]

## 算术与重放

《OMEGA MATH》引用的冻结 RH 给出非平凡零点的全局临界线位置。原实际双钟与有限素数相位的联合 Haar 定理保证每个正体积开盒有实际编号逼近。因此可逼近充分靠壁的首钟和这里的连续非零角、最优相位，且保留原流的严格容差。靠壁小角的联合相位窗还需逐号的有限计数、Hardy $Z$ 变号及相位盒证书。任意两个不同正权素数在原无旋转双钟上均不能精确同时达到非零角的连续相位最优值，因而此处多素数连续联合极小不能被实际零点精确取得。单素数精确命中仍需检验离散候选的分支、模 4 与实际计数。同一主联络导出场表、阈值与温标及统一问题的无拟合解仍开放。[OMEGA MATH][omega] · [冻结 RH][rh] · [联合 Haar][prime] · [有限编号方法][fields] · [两素数书面证明与有限高度证书](ch39-c3-actual-zero-prime-phase-exclusion.md)

在复算目录或 ZIP 的解包根目录，使用 Python 3.12 和 python-flint 0.9.0。证书以 192 位 Arb 和有理格计算检查角盒、谱隙、热系数、相位及径向 Hessian、经典通量预算。规范流复用固定公开源码的群系数和时间管余项，将整个顶带分为两个相接闭区间，以同一个有理终时推进全角盒并包含重谱余项。

~~~sh
python3 -B -O ch39-c3-neutral-magnetic-radion.py
~~~

[c3]: https://github.com/the-omega-institute/trureturing-experiments/blob/6d4814e869b7395011ccaca60be50df60b40b1fb/experiments/ch39-omega-research/replay/ch39-berend-c3-all-temperature.md
[flow]: https://github.com/the-omega-institute/trureturing-experiments/blob/aa1a44a261a03d7a1f4bc69c641b98c858a51489/experiments/ch39-omega-research/replay/ch39-c5-wall-angle-all-scale.md
[fields]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[line]: https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md
[anomaly]: ch39-rank-five-radion-scale-anomaly.md
[powers]: ch39-periodic-scalars-eh-three-powers.md
[radial]: ch39-shell-statistics-radial-vacuum.md
[wall]: ch39-serre-integer-wall-haar-curvature.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[prime]: ch39-two-clocks-prime-phases.md
[replay]: ch39-c3-neutral-magnetic-radion.py
[auxangle]: https://github.com/the-omega-institute/trureturing-experiments/blob/4be79c4a7b57e6589dad923893f87e4696713c17/experiments/ch39-omega-research/replay/ch39-neutral-short-line-half-character.md
