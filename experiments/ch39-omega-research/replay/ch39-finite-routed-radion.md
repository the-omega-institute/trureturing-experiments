# 完整有限路由下的 Wilson 角、半径与正真空能

在整周平坦壁，沿原短线 \(e=(0,0,1,-1)\)，固定 \(M_{\rm marks}=609\)、\(m=10^9\,\mathrm{GeV}\) 和 \(M_0=2\times10^{16}\,\mathrm{GeV}\)。原五座 Dirac 塔、自旋 \(0011\)、两档 168 个周期复标量及零标量背景沿用原场表。加入一份 SM 与味群中性的八维矢量型 Dirac 场，按两份正谱计，辅助线取固定单位通量。给定形状、局域中项及减除后，在壁上一次标定两个端项 \((a,c)\)。在 \(V_*/Q_0=10^{-8}\) 处，短线角、\(\log M_{\rm KK}\)、任意固定有限组独立正权素数相位及辅助核面两角给出严格联合局部极小。用同一组局域系数，在每个充分邻壁的固定平滑味联络上保留严格局部正能量极小。原两圈规范流在同一 \(\log(\mu/\mathrm{TeV})=26.65176\) 保持全顶带容差。[有限全圆输入][trace] · [中性磁线][magnet] · [正能量 EH 截断][positive] · [复算][replay]

## 角根、热项与呼吸模

\(M_{\rm KK}=1/R_{\rm int}\) 是质量，\(\lambda=m/M_{\rm KK}\)，\(Q=M_0^{-8}M_{\rm KK}^{12}\)，\(D=\partial_{\log M_{\rm KK}}\)，\(P=(D-4)(D-12)\)。取 \(t=|d|\)、\(h=2\sin(\pi t)\)、\(x=h/\lambda\)、\(N=21M_{\rm marks}\)。在最优相位 \(\eta=0\)，路由自由能为 \(W/Q=-\lambda^2L(x)\)，\(L=\log Z/N\)。路由在对数内平均，\(\lambda^2\) 是微温。每个有限路由在对齐坐标下都有平均实读数 \(Y\in[-1/2,1]\)。故 \(R=L'=\mathbb E_xY\)、\(R'=N\operatorname{Var}_xY\ge0\)，且 \(0<R(0)=1/19\le R\le1\)。\(R(0)\) 来自十九态未倾斜的 \(7,6,6\) 重数。

在 \(M_{\rm KK}=M_0\)，正角面 \(10^9t=6.899\) 和 \(6.8995\) 的 \(V_d/Q\) 分别落在 \((-7.4,-7.1)\times10^{-13}\) 与 \((6.1,6.5)\times10^{-13}\)。复算取这两点的 \(L,R,R'\) 及原物质恢复力。用单调性包住 \(L,R\)，用中心二阶矩分子的对数凸性和 \(\log Z\) 的两条切线包住 \(R'\) 的上端。对下端，令 \(Y,Y'\) 独立同倾斜。由 \(R'=N\mathbb E_x(Y-Y')^2/2\)，两份归一倾斜权在盒内相对左端的乘积至少为 \(\exp[-3N(x_b-x_a)]\)。配合 \(F_A''\) 下界及 \(h''\le0\)，根盒内 \(V_{dd}/Q>2.7134\)。固定参考半径和联络、相位优化后的全圆选择仍由原全圆证书覆盖，有号角是一对反射极小。这里使用根盒来证明半径释放后的局部结论。[全圆和卷积][trace]

对热项，在固定 \(d,\eta=0\) 求 \(D\) 时有 \(D\lambda=-\lambda\)、\(Dx=x\)。直接求导给出
\[
  PW/Q=\lambda^2(12L-5xR-x^2R'),\qquad
  (D-12)W_d/Q=\lambda\,(\partial_d h)(R-xR').
\]
混合项在角根处可用 \(D-12\) 计算，因为总 \(V_d=0\)。原无体质量项的径向依赖纯为 \(Q\)。正体质量标量使用 \(s_m=\lambda^2\)、\(L_w=\pi^2 q_*(w)\)、\(I_j=\int_0^\infty \tau^{j-5}e^{-s_m\tau-L_w/\tau}\,d\tau\)。对 \(PU_A\) 使用 \(12s_mI_1+4s_m^2I_2\le12s_mI_1(0,L_w)\)，该不等式逐积分点来自 \((1+y/3)e^{-y}\le1\)。对混合项使用 \(2s_mI_1\) 与 \(2\pi q_r(w_3-w_4)\)。径向标量归一系数为 \(1/(16\sqrt5)\)，非零绕行的带 \(|w_3-w_4|\) 和不带此权的 \(q_*^{-3}\) 绝对和均小于 \(500\)。根盒上的有限热响应满足 \(0.39<R<0.41\)、\(0<R'<0.393\)。Arb 给出 \(0<PW/Q<1.5\times10^{-15}\)、\(|PU_A|/Q<1.139\times10^{-13}\) 和总 \(|DV_d|/Q<1.17\times10^{-7}\)。绝对混合界覆盖两个角符号。[原质量核][magnet] · [根盒复算][replay]

## 一次匹配与 Schur 补

写 \(V=aM_{\rm KK}^4+bM_{\rm KK}^8+cM_{\rm KK}^{12}+\mathcal N\)。\(\mathcal N\) 加入原绝对非零绕行势、完整有限路由项和辅助谱项。辅助谱用固定 Jordan 减除单位 \(\mu_R\)，其在半角色处为 \(Q[C_*+B\log(M_{\rm KK}^2/\mu_R^2)]\)，其中 \(B=2/(320\sqrt5\pi^4)\)。两份正谱的半角色为 \(\xi_*=(1/2,1/2)\)，辅助角 Hessian 除以 \(Q\) 大于 \(0.001319 I_2\)，最低辅助质量平方为 \(M_{\rm KK}^2/2\)。该块与半径、短线角和素数相位解耦。[辅助谱与独立曲率][positive]

令 \(\beta=bM_0^8/Q_0=B/4\)，\(\epsilon=10^{-8}\)。在壁上参考根取 \(U=\mathcal N/Q_0\)、\(J=D\mathcal N/Q_0\)。精确条件 \(V=\epsilon Q_0\)、\(DV=0\) 解出
\[
 \frac{aM_0^4}{Q_0}=\frac{J-12U}{8}-\frac{\beta}{2}+\frac32\epsilon,\qquad
 \frac{cM_0^{12}}{Q_0}=-\frac{J-4U}{8}-\frac{\beta}{2}-\frac12\epsilon.
\]
新热项对 \(J-12U\) 的贡献为 \(\lambda^2(2L-xR)\)。连同原正质量标量，复算给 \(|J-12U-2B|<10^{-13}\)。因此 \(aM_0^4/Q_0\) 与参考点的 \(cM_0^{12}/Q_0+U\) 分别在 \(B/8+3\epsilon/2\)、\(-3B/8-\epsilon/2\) 的 \(1.25\times10^{-14}\) 内。裸 \(c\) 由同一处方下的绝对势决定。

在径向驻点 \(D^2V=PV-48V\)。两端局部项被 \(P\) 消去，中项给 \(-16\beta Q_0\)，辅助谱对数给 \(16BQ_0\)。因此参考点的归一半径 Schur 补严格满足
\[
 \frac{D^2V-(DV_d)^2/V_{dd}}{Q_0}
 > 12B-48\epsilon-1.139\cdot10^{-13}
             -\frac{(1.17\cdot10^{-7})^2}{2.7134}
 >0.00034385 .
\]
呼吸模的正动能来自正八维 EH 项，规范化呼吸场为 \(\sqrt{12}M_{\rm Pl}\log(R_{\rm int}/R_0)\)。角作为传播模时另取正定角动能。严格极小给这一截断的常场 Einstein 方程 \(H^2=V/(3M_{\rm Pl}^2)>0\)。两端匹配、固定通量与 \(B/4\) 中项、整体尺度与真空能都是模型输入。[原 EH 路径][positive]

## 任意有限组正权素数的相位缺口

取独立弧度偏移 \(\eta_p\)，令 \(q_p>0\)、\(\sum q_p=1\)、\(v=\sum_p q_p e^{i\eta_p}\)，\(u=1-\Re v\)。对给定荷载分配，汇 \(a\) 的每个副本接收强度 \(k_a=j_ax/M_{\rm marks}\)，每汇各取一个副本的一层满足 \(\sum_a k_a=21x\)，全迹含 \(M_{m marks}\) 个这样的层。归一单壳迹为六个等重三循环加一个固定单态。对三循环部分，展开 \(e^{k|v|\cos(\theta+\arg v)}\) 的 Bessel 级数，仅留下三的倍数频率，系数非负且随 \(|v|\) 单调，故在 \(v=1\) 取最大。固定单态在对齐及偏移时分别为 \(e^k\) 和 \(e^{k(1-u)}\)。完整对齐迹不超过 \(e^k\)，所以
\[
 \log\frac{\mathrm{tr}_k(1)}{\mathrm{tr}_k(v)}
 \ge -\log\left(1-\frac{1-e^{-ku}}{19}\right)
 \ge \frac{1-e^{-ku}}{19}.
\]
由 \(1-e^{-a}+1-e^{-b}\ge1-e^{-(a+b)}\) 在每层对各汇归并，得到每层下界 \((1-e^{-21xu})/19\)。全迹的固定分配对数比下界再乘 \(M_{m marks}\)。同一个乘性比界经过正权路由平均仍成立，除以 \(N=21M_{m marks}\) 后重数消去。对每个 \(d\ne0\pmod1\) 及正半径有
\[
 \frac{W(d,\eta)-W(d,0)}Q\ge
     \frac{\lambda^2}{19\cdot21}(1-e^{-21xu}).
\]
严格取等于最小能量要求 \(u=0\)，即每个正权相位对齐。沿任意相位速度 \(v_p^{\rm tan}\) 展开，\(u=\frac12\sum q_p(v_p^{\rm tan})^2 s^2+O(s^4)\)。由此相位 Hessian 除以 \(Q\) 至少为 \((\lambda^2 x/19)\sum_p q_p(v_p^{\rm tan})^2\)，参考根盒的系数 \(>1.14\times10^{-16}\)。在共移坐标 \(\eta=0\) 是每个邻近 \(M_{\rm KK},d\) 的相位驻点，故与两者的混合 Hessian 块为零。回到原相位坐标在驻点作合同变换。零角处相位块退化，局部根盒避开零角。这个证明只用有限正配分。[原路由制备][routing]

![参考半径的角导数闭盒和有限路由相位能隙](ch39-finite-routed-radion.png)

## 邻壁延续、规范阈值与算术范围

以共同绝对非零绕行减除定义 \(U_A\)。固定归一固有时的逐绕行趋壁极限，乘上四维积分权重后，有 \(q_*^{-4}\) 主控。直径 \(j\) 的绕行壳有 \(20j^3+10j\) 项，\(q_*\ge j^2/2\)，两次角求导至多乘 \(j^2\)。因此包括绝对值以及两次角、径向或混合导数的主控仍可求和。正质量核的径向导数另带 \((s_m\tau)^i e^{-s_m\tau}\)，在紧半径盒上有界。固定正体质量、固定有限路由、远离零角的坐标盒内，路由及辅助块光滑。于是同一组裸 \(a,b,c\) 的 \(V_A\) 在待优化变量上按 \(C^2\) 趋壁。取围绕任一有号参考根的小凸闭盒，使壁 Hessian 在盒内有正下界。壁势在盒边界与中心有正差且盒内势为正。充分近壁时，保持边界势差、正能量和正 Hessian，唯一盒内极小落在内点，并随 \(A\) 趋壁而趋向壁根。相应归一 Schur 补在足够小邻壁范围内仍 \(>0.0003438\)。此论证把每个 \(A\) 固定，允许极小的 \(M_{\rm KK},d\) 移动。现有趋壁估计未给出数值首钟宽度。[绝对绕行的一致收敛][positive]

原流的零层质量使用 \(M_{\rm KK}|d|\)。复算覆盖 \(|M_{\rm KK}/M_0-1|\le5\times10^{-5}\)、\(10^9(M_{\rm KK}/M_0)|d|\in[6.899,6.8995]\) 和整个 \(y_t(1\,\mathrm{TeV})\in[0.8573,0.8659]\)，两角符号共用能标。实际 \(|d|\) 严格在原 \(6.90\) 纳周上界内，重塔最小热时降为 \(400(1-5\times10^{-5})^2\)，两类重塔余项各可用原上界的两倍。参考根严格在规范盒内部，故邻壁构造可取在盒内。壳统计扇区及辅助场不反馈原带荷阈值，是该规范流的假设。输出是极差 \(\Delta<0.000736\) 的共同达标尺度，严格相等仍需两个独立等式。[原两圈流及有限路由能标][trace] · [移动半径复算][replay]

《OMEGA MATH》所引冻结经典 RH 提供临界线结论。原双钟的频率分离、Landau 固定频率估计和 Weyl 判据给出双钟加任意固定有限素数钟的联合 Haar 极限。若稳定首钟映射在指定壁一侧满足上述趋壁条件，则可先取足够小的去心首钟开区间，再取落在规范与梯度容差内的差钟和相位开盒。固定盒中的实际计重编号命中有正密度。该密度没有给出起算高度或具体编号。有限见证仍需全临界带计数、Hardy \(Z\) 隔离并传播至每个相位。更强地，在原未旋转素数钟、两枚互异正权素数 \(p,q\) 且 \(d\ne0\) 时，精确共同对齐对任何正高度都被排除。原两臂的 \(z_*(d)^2=-e^{-2\pi i d}\) 会给两条 \(\gamma(\beta_{\rm clock}+2\log p)=\pi r_p\) 的奇整数等式。消去 \(\gamma\)，由唯一分解得到非单位正有理数 \(K=p^{2r_q}q^{-2r_p}\)，而 \(K^i=(e^{i\beta_{\rm clock}})^{r_p-r_q}\) 是代数数，与 Gelfond–Schneider 矛盾。该排除只用对齐条件，因而适用于此有限迹。另有独立有限筛验证，高度 \(10^{10}\) 以下、根盒内、等权素数 \(2,3\) 在参考半径的同角能差除以 \(Q_0\) 严格大于 \(1.1257	imes10^{-21}\)。该筛排除双相位门，根盒中具体命中的编号仍需单独认证。单素数、另行独立旋转、精确驻点的其他相位条件，仍需各自证明。[OMEGA MATH][omega] · [冻结 RH][rh] · [算术频率与 Haar][haar] · [原两素数障碍][two-prime] · [有限高度双素数能隙][finite-gap] · [有限零点证书][zeros]

固定项还包括原五步形状、味联络与通量、减除尺度、原物质场表、零 VEV、局域磁能预算、统计微温和路由规则。两个磁平面角色在该辅助谱中等谱。形状应力、额外 Wilson 方向、跨联络的物理绝对基线、泡点附近的局域对数及有限项，以及完整阈值反馈均待求解。若有 \(Q B_A\log(M_{\rm KK}^2/\mu_R^2)\) 的额外局域项，它改变归一径向曲率 \(16B_A\)；调有限 \(c\) 只能匹配常数部分。把单位荷辅助 \(U(1)\) 动力学化并让它承担正中项预算时，给定 \(\beta=B/4\) 需要 \(g_4^2\simeq5296.586\)。即使只要求该场表截断的正径向曲率且其余中项非负，也有 \(g_4^2>1300\)。这超出弱耦合一圈的控制范围。势的延续适用于指定共同减除下的截断，完整局域匹配需要额外证据。[局域热系数和固定背景限制][positive] · [单位荷磁能][magnet]

## 复算

在本目录或下载包解包根目录，用 Python 3.12 及 python-flint 0.9.0 执行。数值证书运行正系数卷积、根盒与 Hessian 不等式、辅助半角色证书，以及原全塔规范流的移动半径误差和八个顶输入盒。在参考半径的全圆比较沿用固定提交，附原复算入口。研究图由证书的两端导数与解析相位下界生成。绘图另需 Matplotlib 和 NumPy。

~~~sh
python3 -B -O ch39-finite-routed-radion.py --plot-data routed-radion-plot.json
python3 -B ch39-finite-routed-radion-plot.py routed-radion-plot.json ch39-finite-routed-radion.png
python3 -B -O ch39-finite-routed-wilson-trace.py --only circle
~~~

[replay]: ch39-finite-routed-radion.py
[trace]: https://github.com/the-omega-institute/trureturing-experiments/blob/bf4922b2fe6b0678582e2cfc31143713e67ac0ae/experiments/ch39-omega-research/replay/ch39-finite-routed-wilson-trace.md
[routing]: https://github.com/the-omega-institute/trureturing-experiments/blob/bf4922b2fe6b0678582e2cfc31143713e67ac0ae/experiments/ch39-omega-research/replay/ch39-free-source-routing.md#有限微观配分
[magnet]: https://github.com/the-omega-institute/trureturing-experiments/blob/a62b179eb5f4785ec5281399e74491355e9fdb67/experiments/ch39-omega-research/replay/ch39-c3-neutral-magnetic-radion.md
[positive]: https://github.com/the-omega-institute/trureturing-experiments/blob/ef674ade329fdce4df556036294e90eb12f80c89/experiments/ch39-omega-research/replay/ch39-positive-winding-vacuum.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[haar]: ch39-two-clocks-prime-phases.md
[zeros]: ch39-two-fixed-mass-actual-zeros.md
[two-prime]: https://github.com/the-omega-institute/trureturing-experiments/blob/5cc5a79d6df1e744e0d3db33cf1bfcf19cd521d0/experiments/ch39-omega-research/replay/ch39-c3-two-prime-open-band.md
[finite-gap]: https://github.com/the-omega-institute/trureturing-experiments/blob/91e38a965bd09b636ee3d17376f5f6d8e2864642/experiments/ch39-omega-research/replay/ch39-routed-two-prime-energy-gap.md
