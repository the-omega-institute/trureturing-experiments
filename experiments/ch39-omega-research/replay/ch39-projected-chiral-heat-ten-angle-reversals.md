# 十个短线共振角上的两次有限热时换号

固定原生四环面、自旋 \(0011\)、原五塔及原短线 \(de\)，其中 \(e=(0,0,1,-1)\)。在完整内 Dirac 平方的热迹中，额外取弱双态的正内手征、弱单态的负内手征，并以逐表示超荷平方群迹作权重。任取具有原五处固定纤维类的一份光滑荷 \(-2\) ASD 味联络，可在同一纤维类的平凡坦三点冒泡族取**同一份**光滑荷 \(+3\) SD 味联络，使两个完整热迹之差 \(W_--W_+\) 在十个精确共振角上各至少两次换号。三个见证热时也可在十角之间共用。这是连续欧氏模型的书面证明，角与权重由有理程序复算。 [三点平滑化及其 §6][smoothing] · [同纤维 ASD 见证][opposite] · [复算][replay]

## 1. 先选同一个热时，再选同一份光滑联络

用 \(A_-\) 表示任取的固定 ASD 联络，用 \(A_+(s)\) 表示平滑化证书的小非零参数 SD 族。\(s\) 是丛的平滑参数，热时另记为 \(t>0\)。两份味联络可处于不同的全局丛，五个固定点的等变纤维共轭类均为 \((\pm1,\pm1,\pm2,\pm2,\pm1)\)。在整个标记环面上取热迹。对五塔逐一用本塔的平坦总角色 \(\sigma+qd e\)，其中 \(\sigma=(0,0,1/2,1/2)\)。热迹包括精确零模。 [平滑族 §§4–6][smoothing] · [两荷的物理取向、纤维与核][opposite] · [原谱与短线约定 §§2–3][spectrum]

逐表示权 \(w_r=\dim(r)q_r^2/24\) 来自 \(q=6Y_{\rm hyp}\) 的群迹。沿用全左手记号，\(U^c,D^c,E^c\) 对应物理右手单态。两手征的总权分别为 \(u=1,v=4\)，等同于未归一化的 \(24,96\)。

| 表示 | \(q\) | 色弱维数 | 所取内手征 | \(w_r\) |
| --- | ---: | ---: | ---: | ---: |
| \(Q\) | \(1\) | \(6\) | \(+\) | \(1/4\) |
| \(U^c\) | \(-4\) | \(3\) | \(-\) | \(2\) |
| \(D^c\) | \(2\) | \(3\) | \(-\) | \(1/2\) |
| \(L\) | \(-3\) | \(2\) | \(+\) | \(3/4\) |
| \(E^c\) | \(6\) | \(1\) | \(-\) | \(3/2\) |

记 \(K_A(t,d)\) 为各塔的加权严格正谱迹之和。按每塔各自的扭转，正负内手征的严格正谱由 Dirac 算子酉配对，故任一侧都可用来计算该塔的正谱迹。核维数对所有扭转不变，SD 为 \((3,0)\)，ASD 为 \((0,2)\)。于是
\[
 W_+(s;t,d)=3+K_{A_+(s)}(t,d),\qquad W_-(t,d)=8+K_{A_-}(t,d).
\]
对每份固定光滑联络及每个角，正谱迹在 \(t\to\infty\) 时趋零。因此固定任何光滑 \(s\ne0\) 后，长时差都趋于 \(5\)。局部热系数按 \(a_4^\pm=Y/3\pm k/2\)，其中 \(Y=\mathcal{YM}/(8\pi^2)\) 且 \(Y=|k|\) 对这两类联络成立。秩、体积与平坦切度量相同，两份迹的 \(t^{-2}\) 项抵消，\(t^{-1}\) 项为零。用相同平坦角色比较后，短时差趋于
\[
 \left(-\tfrac13+4\cdot\tfrac53\right)
 -\left(\tfrac52-4\cdot\tfrac12\right)=\tfrac{19}3-\tfrac12=\tfrac{35}6 .
\]
该短时极限对每份已经选定的光滑候选成立。 [手征热系数、正谱配对及同纤维核][local]

三点族的 Uhlenbeck 极限在冒泡点外是平凡坦 \(SU(2)\) 联络，四个周期上的底和乐均为恒等。对任一满足 \(qd=1/2\bmod1\) 的塔，平坦总角色为零。两个常负手征旋量乘两个平行味分量给四维试探空间。在三个球外用同一截断，\(L^2\) Gram 矩阵趋于原常模矩阵，截断梯度的 \(L^2\) 范数为 \(O(r)\)。固定球半径 \(r\)，点外的规范光滑收敛可搬运整个空间，之后让 \(r\downarrow0\)。负内手征平方在 SD 侧是协变 Laplace 算子，min–max 使其第四本征值趋零。光滑族成员不可约，扭转只乘标量和乐，故四个本征值在每个光滑参数上都严格为正。若所取的是正内手征，四个严格正本征值由配对原样计入，另外还有指标给出的三个精确零模。这个论证使用整个环面的 Hilbert 空间。五步等变性约束的是味背景。 [极限和乐与截断证明 §§4、6][smoothing] · [正谱配对与归一化 §2][spectrum]

令 \(H\) 为下表软模贡献下界至少 \(6\) 的十个角。先固定 \(A_-\)，取一个 \(T>0\)，使
\[
 K_{A_-}(T,d)<1/4\qquad(d\in H).
\]
这是有限多个长时条件。随后对 \(H\) 中全部共振的角与塔取共同的充分小光滑 \(s\ne0\)，使每个共振塔的前四个正平方本征值均小于 \(1/(12T)\)。每个这样的模在 \(T\) 处贡献 \(e^{-T\lambda}>11/12\)。于是对十角同时有
\[
 W_-(T,d)-W_+(s;T,d)<5+\tfrac14-6\cdot\tfrac{11}{12}=-\tfrac14 .
\]
固定这份光滑 \(A_+(s)\) 后，用十个短时极限取同一个 \(t_{\rm lo}\in(0,T)\)，用十个长时极限取同一个 \(t_{\rm hi}>T\)，使两端差均为正。热迹在 \(t>0\) 实解析，故每角在 \((t_{\rm lo},T)\) 和 \((T,t_{\rm hi})\) 分别有至少一次带变号的过零。三个见证时间可依赖 \(A_-\) 及所选光滑 \(A_+(s)\)。显式给出它们的数值需要 ASD 侧谱尾和所选光滑参数的本征值界。固定这两份联络及三个时间后，热迹对平坦扭转连续，十角各自附近也保有同样的三点符号。 [正谱连续与一致热迹尾，§§2、6][spectrum]

## 2. 十三角的精确枚举

对每个非零 \(q\)，完整候选为 \(d=(2j+1)/(2|q|)\)，\(0\le j<|q|\)。在所有五塔的候选并集上，逐塔检测 \(qd-1/2\in\mathbb Z\)。一个共振塔贡献四个严格正软模，故下表末列是 \(4\sum_{\rm res}w_r\)。它是正谱热迹在固定热时沿冒泡趋近时的下极限下界。

| \(d\bmod1\) | 共振塔 | 加权软模下界 |
| --- | --- | ---: |
| \(1/12,5/12,7/12,11/12\) | \(E^c\) | \(6\) |
| \(1/8,3/8,5/8,7/8\) | \(U^c\) | \(8\) |
| \(1/4,3/4\) | \(D^c,E^c\) | \(8\) |
| \(1/2\) | \(Q,L\) | \(4\) |
| \(1/6,5/6\) | \(L\) | \(3\) |

前十角超过长时差 \(5\)。余下三角的四模下界给不出 §1 的中间负号，实际比较留待进一步谱界。 [平坦端点的原共振证书 §6][smoothing] · [逐角有理复算][replay]

## 3. 投影来自一个额外的模型条件

写 \(G_6=(SU(3)\times SU(2)\times U(1))/\langle(\omega_3 I_3,-I_2,e^{i\pi/3})\rangle\)。取生成元的三次方，得到 \((I_3,-I_2,-1)\)，故在 \(G_6\) 中弱中心 \([1,-I_2,1]\) 等于 \([1,1,-1]\)。两者在每个规范表示上共同作用为 \(C=(-1)^q\)。它在 \(Q,L\) 上为 \(-1\)，在 \(U^c,D^c,E^c\) 上为 \(+1\)。这是中心作用的谱分解，同表示内的基变换与重数空间的基变换都保留它。 [原短线的商群表示与逐塔荷表][quotient]

令 \(\Gamma_{\rm int}\) 在内正手征上取 \(+1\)。采用的投影为
\[
 P=\tfrac12(1-\Gamma_{\rm int}C).
\]
两个因子是彼此对易的自伴对合。\(C\) 是任意相应关联规范丛上的全局中心自同构，\(\Gamma_{\rm int}\) 是定向内自旋丛的手征算子，所以 \(P\) 全局定义且与规范变换对易。对这里的乘积型内 Dirac 问题，\(P\) 与 \(D_{\rm int}^2\) 对易，\(D_{\rm int}\) 则交换两个 \(P\) 扇区。本文以 \(P\) 加权完整平方算子的热迹作作用比较。

既有五塔场表的八维 Weyl 手征全为正。在原约定下，正八维空间含 \(S_{4,L}\otimes S_{\rm int}^{+}\) 和 \(S_{4,R}\otimes S_{\rm int}^{-}\)，对每个规范表示都含这两项。弱中心在同一个表示的两项上作用相同。因而同一八维 Weyl 条件和中心商容许 \(\Gamma_{\rm int}C\) 的两个本征值。原 \(+3\) 核在全部表示上均为内正手征，对应全左手多重态表，其中三个单态以电荷共轭书写。物理左右的名称给不出这种额外的内手征相关投影。原完整内 Dirac 热迹给同一权重给两内手征，总量 \(u=v\)。原 KK 正谱阈值另按四维 Dirac 重数计数。将 \(P\) 提升为来自原相互作用或格点 Weyl 测度的动力学条件仍待证明。 [原正八维 Weyl 场与完整 Dirac 重数 §§1–2][weyl] · [八维四加四分支与全左手记号][branching] · [原阈值处方 §6][spectrum]

### 局部作用的三规范指标锥

记 \(\lambda_i\ge0\) 为规范归一后每个固定生成元的权。令 \(T_1=(3/5)(q/6)^2\dim(r)\)，\(T_2,T_3\) 是相应基本表示指数 \(1/2\) 乘旁观维数。弱双态组的三指标和为 \((2/5,2,1)\)，弱单态组为 \((8/5,0,1)\)，所以
\[
 u=\tfrac25\lambda_1+2\lambda_2+\lambda_3,\qquad
 v=\tfrac85\lambda_1+\lambda_3.
\]
给局部作用加 \(\eta Y\)，定义三个线性形式
\[
\begin{aligned}
 L_+&=6\eta+\tfrac25\lambda_1+10\lambda_2+4\lambda_3,\\
 L_-&=6\eta+\tfrac{38}5\lambda_1-2\lambda_2+4\lambda_3,\\
 J&=14\lambda_1-34\lambda_2-4\lambda_3-6\eta .
\end{aligned}
\]
\(L_\pm/6\) 是两侧 BPS 斜率。对实 \(\eta\) 和非负 \(\lambda_i\)，严格强制区恰是 \(L_+,L_->0\)。其中 \(J>0\) 独选 \(+3\) SD，\(J<0\) 独选 \(-2\) ASD，\(J=0\) 两类并列。严格强制之外的点由至少一个 \(L_\pm\le0\) 确定。若仅一侧斜率为零且另一侧为正，该侧最近荷的见证达到全局下界零，所有同号 BPS 见证也达到下界。若两斜率都为零，作用恒零。任一斜率为负时，在允许改变全局丛的这类候选中作用无下界。可在任意多组自由五点轨道的互不交叠小球中接入相应符号的单位 BPST 瞬子。每组由保持物理取向的 \(C_5\) 作用搬运一个局部接合，添加荷 \(\pm5\)，保留五个固定点的纤维。在每个小球中，先在径向规范截去原联络，再于更小尺度接入瞬子。原联络在半径 \(r\) 的截断能量为 \(O(r^4)\)，尺度 \(\rho\ll r\) 的标准瞬子在外部奇异规范截断的能量误差为 \(O((\rho/r)^4)\)。对任意有限组可选半径与尺度使总能量误差小于一单位 \(Y\)。因此有 \(k=k_0\pm5N\)、\(Y=5N+O(1)\) 的候选列，沿负斜率作用趋于负无穷。对 \(\eta\ge0\)，独选 \(+3\) 的严格强制锥简化为 \(7\lambda_1>17\lambda_2+2\lambda_3+3\eta\)，因为这条不等式蕴含 \(L_\pm>0\)。 [局部强制区与两份 BPS 见证 §2][local]

若将共同刚度或规范归一后的相等 \(g_i\) 用作三个**固定生成元**的相等权，写作 \(\lambda_i=c>0\)，则 \(J=-24c-6\eta\)。若按各规范因子的**全部**生成元求和且逐生成元权仍为 \(c\)，有效 \(\lambda=(1,3,8)c\)，则 \(J=-120c-6\eta\)。两种计数在 \(\eta\ge0\) 时均在严格强制区选 \(-2\)。超荷平方单独给出的 \((u,v)=(1,4)\) 是 \((\lambda_1,\lambda_2,\lambda_3)=(5/2,0,0)\) 的射线，权值由场表决定。把这条射线用作热作用仍需独立物理输入。 [书中共同刚度公设及逐生成元迹][stiffness] · [原阈值的规范指标归一][spectrum]

## 4. 实际零点与物理范围

《Omega Math》引用的冻结 \(\mathtt{D5.S3.Zeros.GRH.riemannHypothesis}\) 确立实际非平凡零点的临界线位置。令 \(\delta=\theta_{804}-\theta_{724}>0\)，\(\theta_a=\arccos(1-a/1734)\)。在原差钟 \(d=-\delta\gamma/(2\pi)\bmod1\) 上，十个精确角对应高度
\[
 \gamma=\frac{2\pi}{\delta}\left(m-\frac{a}{24}\right)>0,\qquad
 a\in\{2,3,6,9,10,14,15,18,21,22\},\quad m\in\mathbb Z .
\]
实际零点是否命中这些精确高度仍未定。既有双钟 Haar 等分布允许把十点包入任意小总长的开弧，从而推出精确命中集合的自然密度为零。有限两编号证书只认证它各自的实际角与规范差。它们的差钟近零，§1 的 SD 平滑参数也未从原首钟推出。即使实际差钟落在 §1 的开邻域，同一光滑联络仍需由双钟共同选出。 [Omega Math 的 RH 口径][omega] · [冻结 RH][rh] · [双钟等分布 §6][equidistribution] · [两实际编号的独立证书][actual]

这一例比较指定联络和指定 \(d\) 上的有限热时作用，两个过零属于热时变量。Wilson 角的势极小、半径稳定性和原第 39 章第二问的相互作用格点选择各需自身的作用与谱输入。已有的全圆径向排除针对原费米塔与普通周期标量的一圈非零绕行势。 [全圆径向排除][radial] · [原书四问][book]

## 5. 复算

在本目录或公开 ZIP 的解包目录运行下述命令。程序核对固定来源，然后依次执行三点平滑化及局部手征热系数的原有有限证书，最后独立复算弱中心角色、五塔群迹、作用常数、线性形式、十三角与十角的热时余量。光滑族、谱极限与热迹换号的证明见 §1。 Python 3.12.13 实跑退出 0，标准错误为空。标准输出 3221 字节，SHA-256 为 `999076784b65e2afbd1c5e7c681711b50e661eecbdcb9eec3a473757bf92a744`。
~~~sh
python3 -B ch39-projected-chiral-heat-ten-angle-reversals.py
~~~

[replay]: ch39-projected-chiral-heat-ten-angle-reversals.py
[smoothing]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-equivariant-three-point-trivial-flat-smoothing.md
[opposite]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-opposite-chirality-fixed-fiber-action-minimum.md
[local]: https://github.com/the-omega-institute/trureturing-experiments/blob/dedd836fa369734457b681a97216ec48fb1af1a4/experiments/ch39-omega-research/replay/ch39-local-chiral-heat-selects-charge-three.md
[quotient]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-hypercharge-from-native-short-flavor-line.md
[weyl]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-fixed-scale-crossing-eight-dimensional-anomaly-completion.md
[branching]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-native-su5-gut-extension-test.md
[spectrum]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad85f436e6163e9114f81b4718ff6107db6871c0/experiments/ch39-omega-research/replay/ch39-instantonic-collision-twist-spectrum.md
[stiffness]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#def-ch39-af-gut-master-connection
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[equidistribution]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md
[actual]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[book]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
