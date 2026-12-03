# 同一实际 ζ 零点选取无源联络与四素数观测基点的手征混淆

固定原五步四环面、55 个可缩 Wilson 字以及指标 \(+3\) 的参考场。用同一枚实际正零点的首钟选取两支精确无源 Yang–Mills 联络，再用该零点的四素数相位平移全部 55 项观测。允许秩二块和不同拓扑扇区时，对于任意 \(\epsilon>0\)，存在 \(\delta_\epsilon>0\)。在每个固定首钟窗 \(0<t_n<\delta<\delta_\epsilon\)、正有号差钟带 \(10^9 d_n\in[93.405,93.423]\) 及素数二窗 \(x_{n,1}\in[0,1/4]\) 内，计重编号的条件成功比例的下极限至少为 \(99.680512\%\)。成功表示同一编号的两支场对参考的全部 55 项归一化复迹逐项误差均小于 \(\epsilon\)，且两支彼此误差也小于 \(\epsilon\)。两支的连续净 Dirac 指标分别为 0 和 6，能量同为 \(42+6\sqrt5<82\)。相应计重自然下密度至少为 \(4.48562304\times10^{-12}\delta\)。先取编号前缀趋于无穷，再取首钟窗宽趋于零，条件成功比例的下极限和上极限都趋于 1。

首钟阈值是解析存在量。有限证书给出图的距离、体积及密度系数。当前未给出可代入的首钟阈值、已认证的成功编号或联络逐项数值误差。本实验钉住 [精确无源反例][fields]、[四素数基点采样][basepoints] 和 [双钟及素数联合 Haar][haar]。算术使用已冻结 RH，几何和密度推导为书面证明。

## 1. 同编号的三个场

取 \(X=\mathbb R^4/\mathbb Z^4\)，单位 Haar 测度 \(dx\)，物理取向 \(dx^1\wedge dx^2\wedge dx^3\wedge dx^4\)，实际度量 \(G_0=I-\mathbf1\mathbf1^{\mathsf T}/5\)。令 \(\gamma_n>0\) 为全部实际正 ζ 零点的高度，从小到大按解析重数编号。设
\[
 \theta_s=\arccos(1-s/1734),\quad
 \alpha=\theta_{724}-\theta_{244},\quad \beta=\theta_{724}-\theta_{804}.
\]
原首钟 \(t_n=\{\alpha\gamma_n/(2\pi)\}\) 在 \([0,1)\) 中取值，差钟 \(d_n=\beta\gamma_n/(2\pi)\pmod 1\) 在 \([-1/2,1/2)\) 中取值。基点为
\[
 x_n=\bigl(\{\gamma_n\log q/(2\pi)\}\bigr)_{q=2,3,5,7}\in X.
\]

参考场 \(R_n\) 为五条平行线丛的常曲率联络，周归一曲率在 \(12,13,14,23,24,34\) 基下为
\[
(S,L,-S-L,S,-S),\quad S=(1,0,0,0,0,0),\quad L=(0,1,-1,1,-1,3).
\]
容许参考的平坦扭转随原相位 \((t_n,d_n)\) 变化，要求行列式连接带平行平凡化，曲率帧固定。参考能量 42，净指标 3。保留第 2、3、5 条线的完整连接，将第 1、4 条线替为 \(B_n\otimes a_{t_n,\pm}\)。这里 \(B_n\) 是两条短线的共同中心连接，其平方带连接同构于原两线的张量积。因为两条线有相同陈类和相同曲率，它们的差为酉平坦角色。在每个编号可选该角色的平方根，乘到第一条线上，以取得 \(B_n\)。平方根的选择无需随相位连续。\(a_{t,+}=\tau_{-p}^*a_t\)，\(a_{t,-}=(\sigma\circ\tau_{-p})^*a_t\)，其中 \(a_t\) 是源文的荷三 Serre 族，\(p=(1,2,3,4)/11\) 是固定泡点，\(\tau_{-p}(x)=x-p\)，\(\sigma\) 交换前两个坐标。对 \(t\notin\mathbb Z\)，两支都是光滑联络，曲率 SD 或 ASD，荷分别 \(+3,-3\)。替换后的秩五连接记为 \(A_{t_n,\pm}\)，隐含与参考场相同的平坦输入。

行列式因 \(B_n^{\otimes 2}\) 和 \(\det a_{t,\pm}=1\) 与参考完全一致。其秩二块 \(F=F_{B_n}I_2+F_{a_{t,\pm}}\) 满足 \(d_A^*F=0\)，因为中心项调和、无迹项满足 Bianchi 恒等式及自对偶或反自对偶方程，其余三条线同样调和。中心与无迹项点态正交。使用原归一能量 \(E=\sqrt5(4\pi^2)^{-1}\int |F|^2dV_{G_0}\)，两支均为 \(42+6\sqrt5\)。参照平坦环面的指标公式 \(\operatorname{ind}_{\mathbb C}D^+=\int_X\mathrm{ch}_2\)，中心的 \(S^2=0\)，保留线的贡献为 3，因此两支分别为 \(6,0\)。所有这些等式逐编号成立。[无源方程、能量、指标与平坦底][fields] · [指定族的泡外收敛][bubble]

在零基点取 \(P\) 沿 \(e_1/2,e_2/2,e_3/2,e_4/2,-\mathbf1/2\) 依次走，\(Q_{ij}\) 沿 \(e_i/2,e_j/2,-e_i/2,-e_j/2\) 走。令 \(\mathcal W\) 为 \(P^k\) 及 \(P^kQ_{ij}\)，\(k\in\{0,1,2,3,4,-3,-2,-1\}\)，删去空字，共 55 项。各字的覆盖位移为零，故可缩。以 \(x+w\) 表示整个字在基点 \(x\) 的平移。记
\[
 W^A_w(x)=\tfrac15\operatorname{tr}\operatorname{Hol}_A(x+w).
\]
共用中心的三场差严格为
\[
 W^{A_{t_n,\pm}}_w(x)-W^{R_n}_w(x)
  =\frac{b_n(w,x)}5
        \bigl(\operatorname{tr}\operatorname{Hol}_{a_{t_n,\pm}}(x+w)-2\bigr),
\quad |b_n(w,x)|=1.
\]
两个原短线和 \(B_n\) 在每个可缩闭路上的圈和乐相同，任意平坦扭转在该圈上均为 1。其余三线直接相消。常曲率参考的 55 项复迹也与平移无关，由覆盖空间中的 Stokes 公式确定。因而即便参考平坦角色逐编号变化，控制差值只需控制两个 Serre 块的迹，无需额外的相位正则性。该恒等式依赖相同的两钟输入及曲率帧。

## 2. 一致的首钟邻窗

令 \(\Gamma\) 为半格 16 个顶点出发的 80 条正标记半边（含四个坐标方向和一个对角方向）的像之并。反向半边与其中一条几何边的反向相同。全部 55 项字的像在 \(\Gamma\) 中。令
\[
 C=p-\Gamma\subset X,\qquad
 \operatorname{dist}_\infty(x,y)
 =\max_i\min_{m\in\mathbb Z}|x_i-y_i-m|.
\]
\(C\) 是平移图触及泡点的全部例外平移。任取固定 \(r>0\)，\(K_r=\{x:\operatorname{dist}_\infty(x,C)\ge r\}\) 为紧集。对 \(x\in K_r\)，\(x+\Gamma\) 到 \(p\) 的坐标距离至少为 \(r\)，因 \(G_0^{-1}=I+\mathbf1\mathbf1^{\mathsf T}\) 使坐标协向量的对偶范数为 \(\sqrt2\)，实际度量距离至少为 \(r/\sqrt2\)。

在 \(X\setminus\{p\}\) 的紧集 \(K_r+\Gamma\) 及一个避开 \(p\) 的紧邻域上，两支的泡外光滑子序列收敛给出一条统一窗口。具体地，若存在 \(\eta>0\)，使
\[
 \sup_{x\in K_r,\,w\in\mathcal W,\,s\in\{+,-\}}
 \frac{|\operatorname{tr}\operatorname{Hol}_{a_{t,s}}(x+w)-2|}{5}
 <\eta
\]
在任何 \(0<t<\delta\) 上都无法一致成立，则选择 \(t_j\in(0,1/j)\) 的违例、对应 \(x_j,w_j,s_j\)。有限字集与两支允许取固定 \(w,s\) 的子序列，紧致性允许取 \(x_j\to x_*\in K_r\)。泡极限定理进一步给出避开 \(p\) 的上述紧邻域内按规范光滑收敛到可延拓至全 \(X\) 的平坦底。联络在同一极限丛上识别后，平行输运的差由一阶酉线性 ODE 的变常数公式控制，算子范数至多为路径长度乘联络差在该紧集的范数上界。路径均由原半步构成，最长字 24 步，长度不依赖 \(x_j\)。闭路迹在规范共轭下不变。平坦底即使有非平凡基本群角色，在覆盖位移为零的 \(x_j+w\) 上和乐仍为单位矩阵。故上述违例的误差趋于零，矛盾。[原有限字、泡点和底角色][fields] · [任意趋整周序列的子序列收敛][bubble]

因此对每个 \(\eta>0,r>0\)，存在一个正 \(\delta(\eta,r)\le1\)，使所有 \(0<t<\delta(\eta,r)\) 和所有 \(x\in K_r\) 同时满足上述严格界。若 \(K_r\) 为空，此结论真空成立。取 \(\eta=\epsilon/2\)，两支到目标的误差均小于 \(\epsilon/2\)，由三角不等式彼此误差小于 \(\epsilon\)。该结论先在连续参数上证明，再代入同一 \(n\) 的 \(t_n,x_n\)。泡外收敛只提供窗口存在性。

## 3. 例外平移的有理体积上界

对 \(0<r<1/4\)，每个闭半边的坐标 \(r\)-邻域包含于一个易计 Haar 体积的闭盒或其整可逆线性坐标变换的原像。在 \(p-\Gamma\) 中，坐标方向的边有一条坐标跑半周，另三条常数，其邻域在纵坐标的圆弧长至多 \(1/2+2r\)，其它三坐标的圆弧长至多 \(2r\)。对于对角方向的边，使用 \(y_1,y_2-y_1,y_3-y_1,y_4-y_1\)，这为行列式一的整数剪切，保持单位 Haar 体积。第一坐标跑半周，其余三坐标恒定。每个差坐标在原坐标 \(r\)-邻域内至多变化 \(2r\)，故其圆弧长至多 \(4r\)。平移、反向、跨周期边界均由圆弧表述处理。

每个顶点有四条坐标边和一条对角边，共 64 与 16。对各盒求体积之和得
\[
 \begin{aligned}
 H(r)&=64(1/2+2r)(2r)^3+16(1/2+2r)(4r)^3\\
     &=1536(1/2+2r)r^3 .
 \end{aligned}
\]
记这些闭盒的并为 \(D_r\)。其边界包含于有限个坐标或差坐标常值超平面，Haar 零测。它覆盖 \(\operatorname{dist}_\infty(x,C)\le r\)，而单边的开 \(r\)-邻域落在相应盒的内点中。于是 \(J_r=X\setminus\operatorname{int}D_r\subset K_r\)，\(\lambda(J_r)\ge1-H(r)\)，且 \(J_r\) 为边界零测的紧集。这是单位 Haar 体积的直接坐标计算。若采用实际 \(G_0\) 距离半径 \(s\)，其邻域包含在坐标半径 \(\sqrt2 s\) 的邻域内，故也有 \(H(\sqrt2 s)=O(s^3)\) 的上界，适用于 \(\sqrt2 s<1/4\)。

## 4. 同编号密度与双极限

联合 Haar 定理在 \(\mathbb T^2\times X\) 上适用。冻结经典 RH 的声明为 [D5/S3/Zeros/GRH.riemannHypothesis][rh]，即 \(\texttt{riemannHypothesis : RiemannHypothesis}\)。原联合定理用它将 Landau 和化为实际高度的指数和。对任一非平凡字符，频率为 \(h\alpha+j\beta+\log R\)，其中 \(R=2^{m_1}3^{m_2}5^{m_3}7^{m_4}\)。当 \(R=1\) 时由原双弧非零字符证书及素数唯一分解排除零频，当 \(R\ne1\) 时由 \(R^i\) 的 Gelfond–Schneider 超越性及两弧指数的代数性排除零频。Landau 估计按重数的和除以 Riemann–von Mangoldt 的 \(N(T)\sim T\log T/(2\pi)\) 后趋于零，包括纯素数幂主项。高度末端重数块至多 \(O(\log T)\)，所以 Weyl 判据适用于编号前缀。由此固定边界零测子集的计重自然密度为其 Haar 体积。[联合字符、Landau 和与末端重数证明][haar]

设 \(D=[93405,93423]/10^{12}\) 为原正有号差钟带，以周为单位，其长度 \(b=18/10^{12}\)。任取固定正宽素数二窗 \(I\subset\mathbb T\)（区间，可跨零），长度 \(a>0\)，并记 \(P_I=I\times\mathbb T^3\)。定义事件
\[
 B_\delta(n)=\{0<t_n<\delta,\ d_n\in D,\ x_n\in P_I\}
\]
及 \(S_\epsilon(n)\) 为两支到参考及彼此的 55 项逐项复误差均小于 \(\epsilon\) 的事件，限制在 \(t_n\notin\mathbb Z\) 内。对 \(0<\delta<\delta(\epsilon/2,r)\)，\(B_\delta(n)\) 和 \(x_n\in J_r\) 蕴含 \(S_\epsilon(n)\)。两钟窗、素数窗及 \(J_r\) 的边界均 Haar 零测。因 \(P_I\cap J_r\) 的体积至少为 \(a-H(r)\)，对 \(H(r)<a\) 联合 Haar 得到
\[
 \begin{aligned}
 \lim_{N\to\infty}\frac{\#\{n\le N:B_\delta(n)\}}N &=\delta ba,\\
 \liminf_{N\to\infty}
 \frac{\#\{n\le N:B_\delta(n),\,S_\epsilon(n)\}}N
 &\ge\delta b(a-H(r))>0,\\
 \liminf_{N\to\infty}
 \frac{\#\{n\le N:B_\delta(n),\,S_\epsilon(n)\}}
 {\#\{n\le N:B_\delta(n)\}}
 &\ge 1-H(r)/a.
 \end{aligned}
\]
最后一个分母从足够长的前缀起为正。这里使用的是可核验的固定充分集合的自然密度，成功事件本身取下密度即可。由于 \(H(r)\to0\)，任给损失率 \(\zeta>0\)，先取 \(H(r)<\zeta a\)，再令所有 \(0<\delta<\delta(\epsilon/2,r)\)。于是
\[
 \lim_{\delta\downarrow0}\liminf_{N\to\infty}
 \frac{\#\{n\le N:B_\delta(n),S_\epsilon(n)\}}
 {\#\{n\le N:B_\delta(n)\}}=1.
\]
将内层下极限换为上极限同样得 1。每个固定窗先取编号极限，随后缩首钟窗。亦可把 \(D\) 换成任一预先固定的正宽差钟区间，或把 \(P_I\) 换成整个 \(X\)（\(a=1\)）。这些量词保证任意大的实际编号处均有同一零点选场和测量的手征混淆。

取 \(r=1/100\)，\(I=[0,1/4]\)，得到
\[
 H(r)=312/390625=0.00079872,\qquad
 1-H(r)/a=389377/390625=0.99680512.
\]
对每个足够小的固定 \(\delta>0\)，相应自然下密度为至少
\[
 \delta\cdot\frac{3504393}{781250000000000000}
 =4.48562304\times10^{-12}\delta .
\]
以上每个充分编号都有精确能量、精确无源方程，和同位置的三场有限精度手征混淆。该界使用全标记图，实际 55 项只经过其中 19 条正标记边。

## 5. 一个完整的有理素数相位盒

另取固定闭盒 \(Z=[0,1/100]^4\subset X\)，Haar 体积 \(10^{-8}\)，在上述素数二窗内。对每个坐标边, 选择一个静止坐标协向量 \(dx^i\)，对第五步边选择一个坐标差协向量 \(dx^i-dx^j\)。各协向量在原半边上常值模一，常值为 \(0\) 或 \(1/2\)。在固定 \(p\) 处，所有坐标和非零坐标差到 \(\{0,1/2\}\) 的圆距离至少为 \(1/11\)。当平移取 \(Z\) 中任意 \(x\) 时，单坐标或坐标差变化的绝对值至多 \(1/100\)，故相应圆距离仍至少为 \(89/1100=1/11-1/100\)。这些协向量的 \(G_0^{-1}\) 范数为 \(\sqrt2\)，坐标 sup 的对偶范数至少 1 且至多 2。所以全盒满足
\[
 \operatorname{dist}_{G_0}(p,x+\Gamma)\ge\frac{89}{1100\sqrt2}>\frac1{20},
 \qquad
 \operatorname{dist}_\infty(x,C)\ge\frac{89}{2200}>\frac1{100}.
\]
有限程序对 80 条边逐条选择分离协向量，并复核上述界。对所有 \(0<\delta<\delta(\epsilon/2,1/100)\)，整个乘积窗 \((0,\delta)\times D\times Z\) 中的实际编号成功。该充分集合的计重自然密度恰为 \(1.8\times10^{-19}\delta\)。这给出一个无需逐编号测量即可作充分条件的有限有理几何证书。首钟阈值仍为未知正量，所展示的相位盒没有声称任何具名实际零点已经落入全部充分条件。

## 6. 模型范围与复算

正有号差钟带沿用了原外支角数值。原精确规范交汇的逐角证书还要求稳定首钟域 \(U_{0.005}\) 等模型输入。本证明的趋零首钟窗可以完全落在该稳定域之外，替换的味联络也改变了谱输入。因此这里只叠加原数值差钟带，完整三规范交汇、顶值、原热势极小、动力学选场及格点手征仍需各自证据。零误差、固定拓扑扇区、原五条全局平行线分裂、能量精确等于 42 或无界字长均超出此结论的假设。两支的指标和能量来自已公开的连续场解析构造。[原外支双号角带与稳定域][band] · [无源反例的适用条件][fields]

在公开复算 ZIP 解压后的 replay 文件目录运行 Python 3（只需标准库）。程序检查七个固定来源文件的 SHA-256，核对原 55 项的全部 752 次半边步、80 条半边、指标及能量输入，精确计算闭盒体积上界、角带长度、条件密度及 80 条安全盒距离证书。标准输出包含完整 JSON，首钟阈值和具体零点命中留为 null。有限复算不求解 Serre 的非线性椭圆方程，也不提供其相位收敛速率。

~~~sh
python3 -B ch39-same-zero-prime-transport-alias.py > /tmp/ch39-same-zero-prime-transport-alias.json
cmp /tmp/ch39-same-zero-prime-transport-alias.json ch39-same-zero-prime-transport-alias.json
~~~

复算 JSON 的 SHA-256 为 8ac62617a2e756cad998b86b9f7b3554ccd9e7100a44f0b07ecd1d719bf0b1b8，普通和优化模式均一致。[程序](ch39-same-zero-prime-transport-alias.py) · [有限证书](ch39-same-zero-prime-transport-alias.json)

[fields]: https://github.com/the-omega-institute/trureturing-experiments/blob/768d48ac4c41b0403f76c720b05a631c7ef27734/experiments/ch39-omega-research/replay/ch39-source-free-holonomy-indices.md
[basepoints]: https://github.com/the-omega-institute/trureturing-experiments/blob/bd4072f14f6fd51117275c4dbe25102885d89871/experiments/ch39-omega-research/replay/ch39-prime-basepoint-chiral.md
[haar]: https://github.com/the-omega-institute/trureturing-experiments/blob/bd4072f14f6fd51117275c4dbe25102885d89871/experiments/ch39-omega-research/replay/ch39-two-clocks-prime-phases.md
[bubble]: https://github.com/the-omega-institute/trureturing-experiments/blob/d94ab855c99fab8971faa754b5e2d63636e21bea/experiments/ch39-omega-research/replay/ch39-cyclic-serre-integer-phase-bubbling.md
[band]: https://github.com/the-omega-institute/trureturing-experiments/blob/bd4072f14f6fd51117275c4dbe25102885d89871/experiments/ch39-omega-research/replay/ch39-outer-actual-zero-exact-gauge.md
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
