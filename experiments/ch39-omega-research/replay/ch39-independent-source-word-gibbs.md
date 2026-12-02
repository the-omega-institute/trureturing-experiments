# 21 个独立短线源的十九态 Gibbs 势与符号真空

717c4132 的二字反转计数给出 21 个奇源与 29 个偶接受端。固定相同的每源物质预算、微观温度及原场表，把公共 Wilson 角改为 21 套独立角和有限素数相位后，原连续相位极小可以严格提升为联合极小。固定半径的原全圆模型在未取规范商的有号坐标上恰有 \(2^{21}=2097152\) 个全局极小配置。原正真空能证书还给出各套联合变量与一个公共半径的非退化局部极小。[统一角构造][word] · [原全圆证明][c3] · [径向证书][radion] · [正真空能证书][positive]

## 每源势与公共半径

用 \(s=21,r=29,b=s/r\)，\(P\in\mathbb R_{\ge0}^{s\times r}\)，\(\sum_aP_{ea}=1,\sum_eP_{ea}=b\)。每源的变量 \(x_e=(d_e,\eta_{e,p})\) 独立。取共同半径 \(M\)，微观温度 \(\tau_0(M)>0\)，接受端各自拥有一个完整十九态空间。对共同物质势 \(F\) 和有限维 Hermitian 矩阵 \(H\)，定义

\[
\begin{aligned}
V(\mathbf x,M)&=\frac1s\sum_e F(x_e,M)
-\frac{\tau_0}{s}\sum_a\log\operatorname{tr}_{\rm norm}\exp\left[-\frac{\sum_eP_{ea}H(x_e,M)}{\tau_0}\right],\\
v(x,M)&=F(x,M)-\frac{\tau_0}{b}\log\operatorname{tr}_{\rm norm}\exp[-bH(x,M)/\tau_0].
\end{aligned}
\]

微观张量积的归一化迹严格分解成 29 个接受端迹。在原模型中 \(H=K=\lambda(BC+\overline B C^\dagger)/2\)，\(\lambda=m/M\)，\(B=(1-e^{2\pi i d})\sum_p q_pz_p\)，权 \(q_p>0\) 且和为一，\(\tau_0=\lambda^2\)，故有效温度为 \(\tau_0/b=(29/21)\lambda^2\)。归一势乘正因子 \(Q(M)=M_0^{-8}M^{12}\) 后，以每源计的绝对物质项、局域项及辅助项仍按原绝对势证书加入。共同局域项在每源势中计一次，平均后仍为一份。若释放原半角色 \(\xi\)，可将其作为共同变量或将原独立辅助项按源平均计入。以下共同变量的证明同样适用。相同物质预算是模型输入。

固定 \(M\)，\(\Phi(A)=\log\operatorname{tr}_{\rm norm} e^{-A/\tau_0}\) 凸。对每列以 \(P_{ea}/b\) 加权，得

\[
\Phi\left(\sum_eP_{ea}H_e\right)\le\sum_e(P_{ea}/b)\Phi(bH_e),\qquad
V(\mathbf x,M)\ge\frac1s\sum_e v(x_e,M).
\]

对角 \(x_e=x\) 上逐点取等。对任意有限 Hermitian 矩阵，这跟随 log trace exponential 的凸性。可用 Duhamel 导数验证：令 \(\rho=e^{-A/\tau_0}/\operatorname{Tr}e^{-A/\tau_0}\)，\(B_0=B-\operatorname{Tr}(\rho B)I\)，则

\[
D^2\Phi(A)[B,B]=\tau_0^{-2}\int_0^1\operatorname{Tr}(\rho^t B_0\rho^{1-t}B_0)\,dt.
\]

在 \(\rho\) 的本征基中每一项为严格正的权乘 \(|(B_0)_{ij}|^2\)，所以核恰为标量方向。故每列取等当且仅当正关联的所有源矩阵两两相差标量。对十九态交换模型也可将迹写作 \(\sum_{j=0}^2m_j e^{-h_j/\tau_0}/19\)，\(m=(7,6,6)\)，直接应用加权 Hölder，取等要求三个能量的差为同一常数。三个不同特征方向的能量和恒为零，差为标量即 \(H_i=H_j\)，等价于复振幅 \(\lambda B_i=\lambda B_j\)。空字接受端若连所有源，取等就要求全体振幅相同。

如果 \((x_*,M_*)\) 是单源联合严格局部极小，取以它为中心的小邻域，使该源联合势在其余点严格较大。完整变量离开同步参考点时，至少一个源的 \((x_e,M)\) 离开参考点，所以平均势严格增加，原联合势也严格增加。如果单源联合全局极小，完整联合全局极小同样成立。若取共同正真空能并用 \(Q\) 缩放 Gibbs 项，以上论证直接用于绝对势。

## Hessian 与可复算的关联谱

在任何取等参考配置，设 \(G=V-s^{-1}\sum_e v_e\)。\(G\ge0\)，\(G=0\)，故 \(\nabla G=0,\nabla^2G\succeq0\)。设各源处 \(H_e=H_*\)，\(A_e=\delta H_e\)，\(\mathcal B=D^2\Phi(bH_*)\)。纯角方向的精确增加量为

\[
\nabla^2G[\delta\mathbf x,\delta\mathbf x]
=\frac{\tau_0}{s}\sum_{ij}\bigl(bI-PP^\top\bigr)_{ij}\mathcal B(A_i,A_j).
\]

公共半径与温度变化在此增加量中消去，因为纯公共变化在各源 Hessian 振幅上添加相同量，且 \((bI-PP^\top)\mathbf1=0\)。对含不同源镜像的情形，此处用各源的镜像局部坐标，或直接用全变量非负函数 \(G\) 的 Hessian。任意均衡 \(P\) 都有 \(PP^\top\mathbf1=b\mathbf1\)，且 \(PP^\top\) 非负对称半正定，最大本征值恰为 \(b\)（行和界）。因此 \(bI-PP^\top\succeq0\)。

取七顶点 \(K_7\) 的 21 无向边为源，接受端依次是空字、七顶点和 21 无向边。每源只与空字、自身边、两个端点关联，分别给 \(1/29,21/29,7/58,7/58\)。每行和一，空字列和 \(21/29\)，六条关联边的顶点列和 \(6\cdot7/58=21/29\)，边列和 \(21/29\)。在指定四个正关联角色的限制下每行恰四个非零，共 84 条。若只要求任意均衡有理输运，717c4132 的下界和构造为 49 条。这里采用全顶点置换对称的四关联输入。

记无符号关联矩阵 \(N\in\{0,1\}^{7\times21}\)，\(NN^\top=5I_7+J_7\)，其中 \(J\) 为全一矩阵。有

\[
P=[\mathbf1/29\ \ (7/58)N^\top\ \ (21/29)I_{21}],\qquad
PP^\top=(21/29)^2I+(7/58)^2 N^\top N+J/841.
\]

\(N^\top N\) 在全一方向的本征值为 12，在六维 \(N^\top(\mathbf1_7^\perp)\)上为 5，在十四维 \(\ker N\) 上为 0。代入得 \(PP^\top\) 的完整谱

\[
\frac{21}{29}\ (1),\qquad\frac{2009}{3364}\ (6),\qquad\frac{441}{841}\ (14).
\]

在横向上 \(bI-PP^\top\) 的本征值是 \(427/3364\)（6）与 \(168/841\)（14）。以 Gibbs 协方差范数度量变化，增加量至少为 \(\frac{\tau_0}{s}\frac{427}{3364}\sum_e\mathcal B(A_e-\bar A,A_e-\bar A)\)。它控制可观察振幅差；原单源相位块控制振幅映射的其他方向。此结果以有理矩阵特征多项式独立复核。

## 独立镜像与径向稳定

对原固定背景及正实权，717c4132 所用全温证明给出唯一正绝对角 \(t_*>0\)，每个符号支的唯一最优素数相位是
\[
 z_p^*(d)=\exp[-i\pi(d+\operatorname{sgn}(d)/2)],\qquad |d|=t_*.
\]
在两支都得到 \(B=-2\sin(\pi t_*)\) 为同一个负实数，故 \(H_+=H_-\)。原物质势为偶函数。每个独立源选任一符号并同时选择其最优相位时，Jensen 等式严格成立，所有源都达到原相位优化后的最小值。固定原半径与背景时，若单源只在这两点取全局最小，则联合全局最小只能逐源取其中之一。由此精确计数 \(2^{21}\)，与输运网络细节无关。此计数属于带标记的独立有号坐标，物理规范商仍需给出，符号同步也需要另一个作用。

ef674ade 使用 \(M_0=2\times10^{16}\,\mathrm{GeV}\)，\(m=10^9\,\mathrm{GeV}\)，原五塔、两档 168 个复标量、零 VEV、自旋 0011、指定整周平坦壁、固定形状和单位辅助通量，给出 \(10^9|d_*|\in[6.790266,6.790273]\) 及 \(V_*/Q_0=10^{-8}\) 的正能量联合极小。在相对最优相位坐标，单源 \(V_{dd}/Q_0>0.157\)，相位二次型下界 \(3\times10^{-16}Q_0\sum_pq_p\delta\eta_p^2\)，原辅助角 Hessian 下界 \(0.001319Q_0 I\)，共同径向 Schur 补大于 \(0.00034385Q_0\)。对 21 源平均势，角块为各源单源块除以 \(s\)，径向二阶项仍为原值，径向混合块为各源单源混合块除以 \(s\)。配方消元后，径向 Schur 补恰等于单源 Schur 补（镜像仅改变混合符号）。共同辅助角色若保留原单份势，仍是原独立正块。加上 \(Q\nabla^2G\succeq0\)，整个 Hessian 正定。于是公共半径的 2097152 个带标记局部极小同时存在，径向全局比较仍需额外证书。

原绝对非零绕行势在充分靠壁的固定平滑 Serre 联络上具有局部接续，使用同一组裸局域系数；原证书给 \(M/M_0\in[1-10^{-4},1+10^{-4}]\) 和 \(10^9(M/M_0)|d|\in[6.790266,6.790273]\)。在该范围内保持原每源匹配可用同一终时 \(\log(\mu/\mathrm{TeV})=26.65036\)，全顶带 \(y_t\in[0.8573,0.8659]\) 有 \(\Delta<0.000385307\)，三支逆耦合 \(>25.70\)。这些数值来自固定来源的单源证书。若保持均衡，对 \(P\) 的任意非负变动都保留取等和提升。更一般的小 \(C^2\) 扰动（含源特有小势差或小列和误差）在每一个非退化极小的小坐标盒内保持正定 Hessian 和严格边界能隙，故有内点严格局部极小。有限多个镜像盒可取共同的充分小容差，使它们仍落入严格规范窗的内部。此连续性论证的扰动幅度及首钟窗宽度未量化，扰动后的全局简并与相同能量需要对称性。

规范流按原每源实际场表处理。若每源有独立规范副本，选择可见副本、其动能和引力归一及副本间作用需要物理依据。若所有源共享一个传播 SM 规范场，带荷场重数、Wilson 质量及相互作用阈值须重新计算；从每源势的平均或 Jensen 不等式得不到共享规范流。以上为物质和统计作用的有限尺度构造。形状与味联络动力学、磁通量成本及完整局部热核匹配仍有 ef674ade 所列缺口；给传播角正定动能也是输入。

## 算术限制

《OMEGA MATH》引用的冻结声明 `riemannHypothesis` 给出非平凡 ζ 零点的临界线定位。原双钟配至少两枚不同正权素数时，已证非零角的连续相位最优值在任一正高度不能精确取得。每一源若限定为原实际零点的读数，就不能达到上述连续配置。原双钟与任意固定有限素数相位的 Haar 定理另用混合频率分离、Landau 估计与 Weyl 判据。它给每个有号小角与相位正宽盒的正自然密度。若允许 21 个源独立选零点编号，就可分别从这些盒选不同编号；在 21 元组的独立有限前缀均匀计数中，命中率为各源命中率的乘积并趋于正密度。约束为同一编号或关联编号时需要独立的联合计数。若每个编号还决定源自己的首钟联络，须先用联络接续保证它落在局部模型窗内。已有有限高度排除可以逐源沿用它们的固定输入；这里不产生新的实际编号、有效命中高度或离散真空结论。[冻结 RH][rh] · [OMEGA MATH][omega] · [两素数取等排除和逼近][phase] · [固定高度证书][height]

## 复算

在下载包解包根目录或 replay 目录，用 Python 3、python-flint 0.9.0 运行。

~~~sh
python3 -B -O ch39-independent-source-word-gibbs.py
~~~

有理运算核对 84 个正关联、行列预算、关联 Gram 等式、完整谱及一项非零平衡扰动。256 位 Arb 检查两种有号振幅及混合符号取等，也以 21 套不同角和三个独立相位作严格 Jensen 差对照。两个网络的差分别大于 \(10^{-19}\)，具体输出约 \(1.22562097583\times10^{-19}\) 与 \(1.22587060982\times10^{-19}\)。程序另核对 Gibbs 协方差和横向下界，并核对三个原复算文件的 SHA-256。普通及优化模式均退出 0，标准输出 SHA-256 为 `db8d22d8ec694cd2755e5542588667a73b12a13294718a8f33b068b8fb765f42`。全域不等式、非退化提升和精确符号计数来自上面的解析论证。原角、径向、规范阈值沿用已公布的源证书，本次程序核对来源摘要并复算新增部分。[程序][replay]

[word]: https://github.com/the-omega-institute/trureturing-experiments/blob/717c4132b0409a9e05c809bc839a7bf48db07de0/experiments/ch39-omega-research/replay/ch39-berend-c3-orbit-word-gibbs.md
[c3]: https://github.com/the-omega-institute/trureturing-experiments/blob/76c281533f4ec7a846c6ea4cba7451985165ab1f/experiments/ch39-omega-research/replay/ch39-berend-c3-all-temperature.md
[radion]: https://github.com/the-omega-institute/trureturing-experiments/blob/a62b179eb5f4785ec5281399e74491355e9fdb67/experiments/ch39-omega-research/replay/ch39-c3-neutral-magnetic-radion.md
[positive]: https://github.com/the-omega-institute/trureturing-experiments/blob/ef674ade329fdce4df556036294e90eb12f80c89/experiments/ch39-omega-research/replay/ch39-positive-winding-vacuum.md
[phase]: https://github.com/the-omega-institute/trureturing-experiments/blob/76c281533f4ec7a846c6ea4cba7451985165ab1f/experiments/ch39-omega-research/replay/ch39-c3-actual-zero-prime-phase-exclusion.md
[height]: ch39-two-prime-height-fixed-point.md
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[replay]: ch39-independent-source-word-gibbs.py
