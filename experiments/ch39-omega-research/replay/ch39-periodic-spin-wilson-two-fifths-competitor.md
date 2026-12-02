# 周期自旋的近交汇在同一味联络上有 \(2/5\) 周 Wilson 竞争角

固定原五步四环面、短线超荷角色、五座费米子塔及原 1 TeV 中心耦合。对每条光滑、荷三、自对偶且有保联络 \(C_5\) 提升的 \(SU(2)\) 味联络 \(A\)，取自旋 \(0000\)。对任意 \(M_{\rm KK}>0\)、共同一圈匹配能标 \(\mu>0\)、共同可测固有时权重 \(0\le H\le1\) 及任意短线 Wilson 角 \(d\in\mathbb R/\mathbb Z\)，若三支规范逆耦合的极差 \(\Delta\le 1/1000\)，则在同一 \(A\)、同一 \(M_{\rm KK}\) 上有
\[
 V_F(A,d)-V_F(A,2/5)>0.006\,M_{\rm KK}^4.
\]
其中 \(V_F\) 的差取原五塔的全固有时实费米子一圈势。三支逆耦合在需要时取扣过共同紫外项后的差值定义。量词允许 \(\mu,M_{\rm KK},H\) 独立选取。中央带与两条卫星带的下界分别为 \(0.01740\) 和 \(0.00777\) 个 \(M_{\rm KK}^4\)。原 Gram 证书中除 \(0000,0011\) 外的十四种自旋，在上述规范匹配范围内均有 \(\Delta>1/1000\)。本篇是原模型内的书面推导及 Arb 区间证书。[书库合入 #5520][book-pr] · [原低谱与投影][gram] · [原相对势 dd3e074][potential] · [复算][replay]

## 1. 从规范差筛出三个角带

记 \(A_i=4\pi/g_i^2\)，\(b=(41/10,-19/6,-7)\)，\(b_{ij}=b_i-b_j\)。源投影
\[
 J=b_{23}(A_1-A_2)-b_{12}(A_2-A_3)
\]
消去一圈跑动的对数与公共平移。因 \(J/(b_1-b_3)\) 是 \(A_1,A_3\) 的凸组合减 \(A_2\)，\(|J|\le (111/10)\Delta\)。在近交汇假设下 \(J\ge-0.0111\)。

原五塔的荷为 \(q=(1,-4,2,-3,6)\)，投影权为 \(c=(-12,134/15,88/15,-88/15,46/15)\)。负权的绝对值之和 \(P=268/15\) 等于正权之和。令 \(K_\theta(\tau)\) 为规范化负手征热迹，含两份秩二味协变平方。物理自对偶使其曲率项消失。荷三排除平行截面，因非零无迹反厄米 \(SU(2)\) 曲率分量在秩二纤维上可逆。于是热迹计入所有正层，另有指标固定的手征零层计入低能基线。源投影是
\[
 J=J_0-\frac1{4\pi}\int_0^\infty H(\tau)
       \sum_r c_r K_{\theta_r}(\tau)\,\frac{d\tau}{\tau},
 \qquad J_0=-40.58190070119\ldots .
\]
无量纲固有时 \(\tau=M_{\rm KK}^2t\) 保持权重范围。短时零绕行由 \(\sum c_r=0\) 消去。长时用热迹支配和 \(Q,L\) 各自的最低归一化平方谱 \(s_Q,s_L\)。取 \(T=15/4\) 且 \(s_Q\ge g_Q>0,\ s_L\ge g_L>0\)，得到
\[
 J\le J_0+
 \frac{2P S(T)+L(T)\bigl(12\Phi(g_Q)+(88/15)\Phi(g_L)\bigr)}{4\pi},
 \qquad \Phi(g)=e^{Tg}E_1(Tg).
\]
这里 \(S(T)\) 是源短时绕行和，\(L(T)=4\Theta(T)\)，
\(\Theta(t)=\sum_{n\in\mathbb Z^4}\exp[-t(|n|^2+(\sum_i n_i)^2)]\)。
短时取绝对值，长时只保留两个负权塔。两处都只用 \(0\le H\le1\)。复算重取 \(S(T)<1.554608,\ L(T)<4.044284\)。取 \(g_Q=g_L=1/3560\) 给 \(J<-0.01491\)，故 \(Q,L\) 至少有一塔 \(s<1/3560\)。[单侧投影与格和][window] · [旧 Gram 证书 §§2–4][gram]

保联络旋转一步的 Gram 界要求标量和、差两扭转中至少一个最低平方隙不超过 \(4s/(2-B^2)\)，其中 \(B^2\le e^{6s}\Theta(6)\)。给定 \(s<1/3560\)，该比值小于 \(1/8\)，而十四种自旋的整圆放松间隙已达到 \(1/8\)。对于 \(0000\) 的角色 \(z e\)，其中 \(e=e^3-e^4\)，旋转两步后两组标量角色各有两对互反步值，最短和零提升的平方范数均为 \(4r^2\)，\(r=\|z\|_{\mathbb R/\mathbb Z}\)。因此
\[
 (2-e^{6s}\Theta(6))r^2\le s.
\]
对 \(s<1/3560\) 得 \(r<\rho=0.016776\)。代入 \(z=d\) 或 \(z=-3d\)，近交汇角落在中央带 \(\|d\|<\rho\) 或卫星初筛 \(|d\mp1/3|<\rho/3\) 中。圆上各角带取对应的最近实提升。

记 \(s_0\) 为同一味联络在零角色的最低平方谱。协变导数加平坦角色 \(z e\) 的零阶扰动后，最小奇异值的差至多 \(2\pi\sqrt2\,\|z\|\)，因为五步对偶范数有 \(Q[e]=2\)。于是 \(\sqrt{s_0}\le\sqrt{s}+\sqrt2\,r\)。这给中央带 \(s_0<0.00164\)。

在卫星初筛内 \(r_Q=\|d\|>1/6\)。若 \(s_Q\le0.02\)，两步 Gram 左端严格大于
\((2-e^{6(0.02)}\Theta(6))/36>0.02\)，与 \(s_Q\le0.02\) 冲突。因此 \(s_Q>0.02\)。以 \(g_Q=0.02,\ g_L=8\times10^{-8}\) 代入单侧上界得 \(J<-0.20655\)。所以 \(s_L<8\times10^{-8}\)。再用两步 Gram 得 \(r_L=\|3d\|<0.0003\)，每条卫星带半宽缩至 \(0.0001\)。同一最小奇异值比较给 \(s_0<5.1\times10^{-7}\)。[旋转、标量提升与 Gram 不等式][gram] · [平方根谱比较][lipschitz] · [复算][replay]

## 2. 平坦参照的全绕行势差

令 \(w\in\mathbb Z^4\)、\(k=w_3-w_4\)，\(q_*(w)=|w|^2-(\sum_i w_i)^2/5\)。盖空间上的味热迹绕行系数 \(a_w(\tau)\) 为实，因为四元数反酉结构同时与协变热核及甲板识别对易。其上界来自热核支配，
\[
 |a_w|\le 4k_w,\qquad
 k_w(\tau)=\frac{\pi^2}{\sqrt5\,\tau^2}e^{-\pi^2q_*(w)/\tau},
 \qquad \delta_w=4k_w-a_w\ge0.
\]
固定 \(A\) 后，改变 \(d\) 只把每塔的绕行项乘以 \(\cos(2\pi q_r k d)\)。相减消去零绕行、共同局部反项及相同重数的质量为零的手征层。每个负手征正层配对成一个四维 Dirac 层，其势差系数是 \(2/(4\pi)^2\)，积分权为 \(d\tau/\tau^3\)，五塔乘数 \(m=(6,3,3,2,1)\)。这沿用 \(dd3e074\) 的相对行列式归一化。令 \(F_{\rm flat}\) 为以 \(M_{\rm KK}^4\) 归一的平坦参照，则逐绕行积分给
\[
 F_{\rm flat}(d)-F_{\rm flat}(0)=
 \frac{3}{\sqrt5\pi^8}
 \sum_{w\ne0}q_*(w)^{-4}\sum_{r=1}^5m_r\bigl(\cos(2\pi q_r k d)-1\bigr).
\]
这里 \(\int_0^\infty\tau^{-5}e^{-B/\tau}\,d\tau=6/B^4\)。短时有高斯绕行和支配，长时各热迹有一致常数上界并乘可积权 \(\tau^{-3}\)。故相对势积分与平坦展开均有绝对收敛的控制。[实绕行系数与行列式 §1–2][potential]

把五元组 \((w_1,w_2,w_3,w_4,0)\) 减去最小坐标，以最小值为零的五元组各计一次。直径 \(j\ge1\) 的层有
\((j+1)^5-2j^5+(j-1)^5=20j^3+10j\le30j^3\) 项。两端坐标对五元组均值的平方偏差之和至少 \(j^2/2\)，所以全平方偏差 \(q_*\ge j^2/2\)。有限和枚举直径至 12，略去 \(k=0\) 的零贡献。两角余弦差绝对值至多 \(2\)，\(\sum m_r=15\)。于是平坦势差的截断尾绝对值小于
\[
 \frac{3}{\sqrt5\pi^8}\,\frac{3600}{12^4}<0.000025.
\]
程序按频率合并同项，用 Arb 覆盖每条正半带的 64 个有理闭子区间。由周期与偶性覆盖另一半中央带及另一条卫星带。减去截断尾后，中央带的 \(F_{\rm flat}(d)-F_{\rm flat}(2/5)>0.051\)，两个卫星带均 \(>0.0084\)。[有限和与区间复算][replay]

## 3. 曲联络误差与严格势差

每个绕行的五塔余弦差绝对值至多 \(30\)，且零绕行无贡献。于是归一势差偏离平坦参照的绝对值至多
\[
 \frac{30}{8\pi^2}\int_0^\infty\sum_{w\ne0}\delta_w(\tau)\,\frac{d\tau}{\tau^3}.
\]
短时用 \(0\le\delta_w\le8k_w\)。在 \(0<\tau\le a\) 的积分上界为
\[
 \frac{8\pi^2}{\sqrt5}\sum_{w\ne0}
 \frac{e^{-x_w}(6+6x_w+3x_w^2+x_w^3)}{(\pi^2q_*(w))^4},
 \qquad x_w=\frac{\pi^2q_*(w)}a.
\]
用原 \(\|w\|_\infty\le8\) 的有限壳。外部第 \(j\) 壳至多 \(80j^3\) 项，\(q_*(w)\ge j^2/2\) 来自 \(w_i^2\le(G_0^{-1})_{ii}q_*(w)\)。去掉指数后的四项随 \(q_*\) 递减，取 \(j=9\) 的界。高斯余项用相邻壳上界项的几何比求和。[原壳与高斯余项][window] · [相对势短时积分][potential]

在零角色上，取最低态及其平行四元数像。两列 Fourier 试探态的框架算子是最低态点态模平方乘恒等算子，两列能量平均为 \(s_0+Q[n]\)。源 Fourier 框架及 Jensen 界给
\(K_0(\tau)\ge4e^{-s_0\tau}\Theta(\tau)/(e^{T's_0}\Theta(T'))\)。如 \(s_0<s_+\)，令 \(\epsilon=e^{T's_+}\Theta(T')-1\)。全部亏损之和恰为 \(4\Theta(\tau)-K_0(\tau)\)，所以
\[
 0\le\sum_{w\ne0}\delta_w(\tau)
 \le4\Theta(\tau)(\epsilon+s_+\tau).
\]
右式用 \(1-e^{-s_+\tau}\le s_+\tau\)。在 \(a\) 之后按 \(1,1.2,1.5,2,3,5,10,\infty\) 中严格大于 \(a\) 的点分段。每段取左端 \(\Theta\) 的上界，再精确积 \(\tau^{-3}\) 和 \(\tau^{-2}\)。动量格也截到最大坐标模 8，并对外壳应用 \(Q[n]\ge\|n\|_\infty^2\) 的高斯尾。[同联络 Fourier 框架 §3][potential] · [复算][replay]

| 角带 | \((a,T',s_+)\) | 短时与长时积分上界 | 归一曲联络误差上界 | 归一势差下界 |
| --- | --- | --- | --- | --- |
| 中央 | \((1.05,5.1,0.00164)\) | \(0.032685,\ 0.055436\) | \(0.03360\) | \(0.01740\) |
| 卫星 | \((0.67,10,5.1\times10^{-7})\) | \(0.0014798,\ 0.0001677\) | \(0.00063\) | \(0.00777\) |

所有表界均为严格不等式。这里的比较固定联络、度量、场表和质量标尺，并使用全固有时势差。共同 \(H\) 只进入触发该比较的规范极差条件。此前的周期自旋整圆交汇排除要求指定的 \(10^{13}\) 至 \(10^{17}\,\mathrm{GeV}\) 高能窗。本篇扩大匹配权重和尺度的量词，得到对近交汇背景的条件性能量比较。原书合入 #5520 的固定中心尺度半周谱属于 \(0011\) 的交点问题。公开的全窗口同联络零角证书和后续实际编号比较也取 \(0011\)。[旧周期自旋高能窗][high] · [固定中心尺度与半周刚性][fixed] · [书库合入 #5520][book-pr] · [全窗口零角比较][spin-0011]

## 4. 实际零点能提供的算术筛选

中央与两条卫星带不相交，总圆长为 \(2(0.016776)+4(0.0001)=1061/31250\)。原双钟 \((u,d)=(x,x-y)\) 的计重正零点序列无条件 Haar 等分布。三项代数钟相位经过去分母后的整式检验和不同虚二次域的逐字符消元，随后由 Landau 公式、离轴计数估计及 Weyl 判据得到实际零点平均。取扣去有限坏首钟的原相邻步稳定相位，角带的边界仍是 Haar 零测。由此得到自然密度 \(1-1061/31250=96.6048\%\) 的证书排除子集，其中 \(0000\) 的 \(\Delta>0.001\) 对所有上述匹配尺度和权重成立。[原双钟逐字符平均][haar] · [整周期稳定相位及零测例外][stability]

对固定实际编号 \(n\)，本结论比较 \((A_{u_n},d_n)\) 和 \((A_{u_n},2/5)\)。若要比较由另一枚实际零点直接给出的原模型背景，须核对该编号同时给出的 \(u_m,d_m\)。相邻步族的规范类恢复结果把同味联络要求落实为 \(u_m=u_n\bmod1\)。精确同类的 \(2/5\) 周竞争者因此需要实际纵坐标满足两条钟等式。若允许 \(A_{u_m}\) 变化，可在一个明确的共同作用前提下给出固定开盒。给定任意稳定且满足极差条件的实际编号 \(n\)，固定同一个 \(M_{\rm KK}\)，并令不同首钟的无量纲能量使用同一处方
\[
 E(u,d)=B(u)+\frac{V_F(A_u,d)-V_F(A_u,0)}{M_{\rm KK}^4},
\]
其中 \(B\) 在 \(u_n\) 连续。稳定族上 \(A_u\) 局部光滑依赖 \(u\)。相对势积分在零绕行抵消后，由与 \(u,d\) 无关的可积热核界支配，故相对项联合连续。由于 \(E(u_n,d_n)-E(u_n,2/5)>0.00777\)，可取 \(0<r_n<1/1000\)，使距 \((u_n,2/5)\) 两坐标各至多 \(3r_n\) 的闭盒全在稳定区且 \(|E(u,d)-E(u_n,2/5)|<0.001\)。以 \((u_n+2r_n,2/5)\) 为中心、两坐标半宽均为 \(r_n\) 的开盒此后固定。Haar 等分布给盒中实际编号自然密度 \(4r_n^2>0\)。每枚命中 \(m\) 都以自身的味联络、相同的 KK 标尺给出 \(E(u_n,d_n)-E(u_m,d_m)>0.00677\)。其首钟不同，故在标记环面上味规范类不同。盒内短角位于三条候选带外，因此 \(\Delta_m>0.001\) 对任意上述匹配尺度及权重成立。该开盒用到了给定的连续基线，盒宽与首个命中编号仍待量化。

RH 的冻结声明控制零点实部。它的量词未提供指定纵坐标的精确钟等式。上述固定开盒只使用无条件等分布。在同一主联络的完整统一问题里，仍需由完整作用确定跨味联络基线及允许变分的角方向。[首钟与味规范类][rigidity] · [共同基线处方][cross-ordinal] · [RH 冻结声明][rh] · [《OMEGA MATH》证据层级][omega-math] · [《OMEGA 统一》开放路线][omega]

## 5. 复算

在公开 ZIP 解包目录中用 Python 3.12.13 和 python-flint 0.9.0 运行。程序核对固定来源摘要，复用原场表、投影、Gram 掩码和有限高斯壳，使用单线程 192 位 Arb 检查有理覆盖与严格界。复用的源断言以优化级别 0 编译，两条命令执行相同检查。[复算程序][replay]

~~~sh
python3 -B ch39-periodic-spin-wilson-two-fifths-competitor.py
python3 -B -O ch39-periodic-spin-wilson-two-fifths-competitor.py
~~~

[book-pr]: https://github.com/the-omega-institute/trureturing-books/pull/5520
[gram]: https://github.com/the-omega-institute/trureturing-experiments/blob/e93a258ff17c1aafaf03cad655971f3cfa9cd962/experiments/ch39-omega-research/replay/ch39-equivariant-low-spectrum-spin-gauge-obstruction.md
[window]: ch39-uniform-collision-gauge-window-on-interior.md
[potential]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[lipschitz]: ch39-instantonic-collision-twist-spectrum.md
[high]: ch39-periodic-spin-one-third-high-window-exclusion.md
[fixed]: ch39-fixed-energy-half-turn-rigidity-all-smooth-phases.md
[haar]: https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-six-magnetic-box-frequency.md#逐字符的零点平均
[stability]: ch39-small-wilson-angle-excludes-all-common-matching-windows.md#4-算术筛选与适用范围
[rigidity]: ch39-adjacent-pair-gauge-class-wilson-rigidity.md
[spin-0011]: ch39-arbitrary-matching-crossings-lose-to-zero-wilson-angle.md
[cross-ordinal]: ch39-actual-five-tower-matches-are-not-vacua.md
[rh]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[omega-math]: https://the-omega-institute.github.io/trureturing-books/omega-math/zh/appendix-b.html#sec-om-appb-epistemic-ledger
[omega]: https://the-omega-institute.github.io/trureturing-books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.html
[replay]: ch39-periodic-spin-wilson-two-fifths-competitor.py

两条命令退出码均为 0，标准错误为空。标准输出逐字节一致，SHA-256 为 `306701ad7e5505561c4d9757f5325bef3189903956596817f9ac88a966b0993f`。
