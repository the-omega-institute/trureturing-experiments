# 原五塔的六弧排除与实际零点真空竞争

在原五步度量、短线超荷、1 TeV 规范中心输入和五座 Dirac 塔的一圈模型中，允许每枚实际零点任选十六种共同自旋之一。对每种自旋，任取正的共同 KK 标尺、正的匹配能标和共同可测固有时权重 \(0\le H\le1\)。六条候选弧之外，十六种自旋都给出逆耦合极差 \(\Delta>0.02589413836\)。六弧互不相交，落入某弧的实际编号至多一种自旋可能达到这项容差。按解析重数编号，稳定首钟且差钟在六弧之外的编号自然密度恰为 \(58853/62500=94.1648\%\)。全部被排除的稳定编号下自然密度至少为此值。[原书合入 #5520][book] · [0011 三弧][asymmetric] · [0000 三弧][periodic]

若把 KK 标尺固定在同一个正值，且在一个共同的一圈作用中用连续基线比较不同味联络，则对每一稳定实际匹配背景 \((n,\sigma)\) 和 \(\Delta_n\le0.00235103854\)，有同自旋、不同标记味规范类的实际零点竞争者。每个竞争者的能量低逾 \(0.00677\,M_{\rm KK}^4\)，并且在全部十六种自旋及任意上述匹配参数下超过触发容差。固定竞争盒有正自然密度。在每个充分高的倍高窗内，还能把竞争者限制在半宽 \(O(1/\log T)\) 的移动盒中，仍有至少 \(cT/\log T\) 枚计重编号。[0011 的全绕行势差][all-gap] · [0011 的逐编号比较][actual] · [0000 的固定盒][periodic] · [倒对数盒计数][dyadic]

## 1. 共用窗口上的投影

用 \(\mathbb T=\mathbb R/\mathbb Z\)，\(e=(0,0,1,-1)\)。五塔的超荷依 \(Q,U,D,L,E\) 为 \((1,-4,2,-3,6)\)，总角色是 \(\theta_r=\sigma/2+q_rd e\)，其中 \(\sigma\) 为四位自旋掩码。联络假定光滑、自对偶、有保联络五循环提升，味丛为荷三 \(SU(2)\)。写 \(A_i=4\pi/g_i^2\)、\(b=(41/10,-19/6,-7)\) 和 \(b_{ij}=b_i-b_j\)。一次投影消去一圈跑动与公共平移，

\[
 J=b_{23}(A_1-A_2)-b_{12}(A_2-A_3),\qquad
 |J|\le (111/10)\Delta,\qquad \Delta=\max_i A_i-\min_i A_i.
\]

最后一式来自 \(J/(b_1-b_3)\) 等于 \(A_1,A_3\) 的凸组合减 \(A_2\)。以无量纲固有时 \(\tau=M_{\rm KK}^2t\)，五塔权为 \((-12,134/15,88/15,-88/15,46/15)\)，总和为零，正权和 \(P=268/15\)。令 \(K_{\theta}\) 为负手征的归一化正谱热迹。荷三排除平行截面，故该热迹包含全部正谱，同一指标的手征零层仍在原低能基线内。投影为
\[
J=J_0-\frac{1}{4\pi}\int_0^\infty H(\tau)\sum_r c_rK_{\theta_r}(\tau)\frac{d\tau}{\tau}.
\]
允许 \(H\) 依背景、能标或 KK 标尺变化，每次匹配仍在五塔取同一个 \(H\)。共同零绕行项抵消，因而也覆盖零下端窗口的共同项扣除定义。[场表、热迹和共同权重][asymmetric]

对任意分割 \(t_*>0\)，当 \(s_Q\ge g_Q>0\)、\(s_L\ge g_L>0\) 时，短时用绝对绕行界 \(S(t_*)\)，长时只取两个负权塔，得到
\[
 J\le U(t_*;g_Q,g_L):=J_0+
 \frac{2P S(t_*)+L(t_*)[12\Phi(t_*,g_Q)+(88/15)\Phi(t_*,g_L)]}{4\pi},
 \qquad
 \Phi(t_*,g)=e^{t_*g}E_1(t_*g).
\]
这里 \(L(t_*)=4\sum_{v\in\mathbb Z^4} e^{-t_*Q[v]}\)，\(Q[v]=|v|^2+(\sum_i v_i)^2\)。\(S\) 是原短时绕行和，\(E_1(x)=\int_x^\infty e^{-y}\,dy/y\)。程序复用有限格壳与高斯尾界。[热迹估计][window] · [原 Gram 投影][gram]

以 \(g_*=1/3560\)，原分割 \(t_*=15/4\) 给 \(U<-0.01491\)。所以 \(\Delta\le0.0013\) 时 \(J\ge-0.01443\)，至少一个 \(s_Q,s_L<g_*\)。仅用原舍入界已覆盖 \(\Delta\le497/370000\)。直接围住 \(-U/(111/10)\) 得下表。数值所得阈值表示该分割与谱隙条件给出的投影界。模型实际可达到的最优阈值仍待确定。

| 两塔谱隙下界 | 分割 \(t_*\) | \(-U/(111/10)\) 的严格围证 |
| --- | ---: | --- |
| \(g_*,g_*\) | \(15/4\) | \((0.00134346228667,0.00134346228668)\) |
| \(g_*,g_*\) | \(77317/20000\) | \((0.00235103854,0.00235103855)\) |

## 2. 六弧及更强的纯规范筛选

旋转一步后，最低态和旋转态的内积、外积所见的两条标量线中，至少一条平方谱隙至多 \(4s/(2-e^{6s}\Theta(6))\)，其中 \(\Theta=L/4\)，\(\Theta(6)<1.000124\)。全部十六个掩码的精确有理枚举给出，除 \(0000,0011\) 外，在整条短线取两条标量线较小的平方谱隙，也至少为 \(1/8\)。由于 \(s\le1/3000\) 时 Gram 上界已严格小于 \(1/8\)，其余十四种自旋的 \(Q,L\) 两塔都有 \(s>1/3000\)。代入 \(t_*=15/4\) 的投影界，所得极差严格大于 \(0.08937\)。[Gram 恒等式与全掩码枚举][gram]

余下两种自旋写成 \(\theta_r=(a+q_rd)e\)，\(a=0\) 或 \(1/2\)。令 \(x=\|d-a\|_{\mathbb T}\)，两负权塔角色的圆距离为 \(r_Q=x\)、\(r_L=\|3x\|_{\mathbb T}\)。旋转两步使这两条标量线的平方谱隙都等于 \(4r^2\)，故
\[
 r^2(2-e^{6s}\Theta(6))\le s.
\]
若 \(r\ge r_0\) 且 \(r_0^2(2-e^{6g}\Theta(6))>g>0\)，则该塔 \(s>g\)。对 \(0000\)，中央候选弧以零为心，半宽 \(\rho=0.016776\)。对 \(0011\)，中央弧以半周为心，半宽 \(3/250\)。卫星在各自 \(x=1/3\) 处，半宽 \(10^{-4}\)。下表的两个闭覆盖同时适用，含全部弧端点。[两步 Gram 与五步平衡提升][asymmetric]

| 覆盖 | \(r_Q,r_L\) 的下界 | 可用的 \(g_Q,g_L\) | \(t_*\) | 由投影所得的严格极差下界 |
| --- | --- | --- | --- | ---: |
| 中央弧外至 \(x=1/6\) | \(0.012,0.036\) | \(0.00014385,0.0012858\) | \(193/50\) | \(0.02589413836\) |
| \(x\ge1/6,\ |x-1/3|\ge10^{-4}\) | \(1/6,0.0003\) | \(0.02,8.99\times10^{-8}\) | \(15/4\) | \(0.03845\) |

第一行使用 \(r_L=3x\)，第二行使用 \(r_L=|3x-1|\)。对周期中央弧可用相同的角色距下界，因为 \(\rho>0.012\)。于是公共纯规范阈值可取 \(0.02589413836\)。第 3 节的能差使用第 1 节较低的阈值来保留已证的周期参考谱隙条件。

令 \(\gamma_n\) 为按解析重数排序的实际正非平凡零点纵坐标，
\[
 \vartheta_D=\arccos(1-D/1734),\qquad
 (u_n,d_n)=\frac{\gamma_n}{2\pi}(\vartheta_{724}-\vartheta_{244},\ \vartheta_{724}-\vartheta_{804})\pmod1.
\]
原双钟无条件 Haar 等分布。取原相邻步族，精确不稳定首钟集为 \(S=\{0,1/2\}\)。六条弧的闭包也互不相交，\(0011\) 的三弧总长 \(61/2500\)，\(0000\) 的三弧总长 \(1061/31250\)。弧端点和不稳定首钟的乘积截线均为 Haar 零测。对 \(u_n\notin S\) 且 \(d_n\) 位于六弧之外的指定集合，按编号的极限密度因此恰为 \(1-61/2500-1061/31250=94.1648\%\)。较早的 Gram 证书对十六种自旋的全排除给出 \(88.816\%\) 下界。[原钟 Haar][haar] · [精确实稳定域][stability] · [旧全自旋下界][gram]

## 3. 同尺度一圈作用中的降能编号

固定 \(M_{\rm KK}>0\)，按同一局部重整化处方比较 \(E_\sigma\)。允许不同自旋的参考能量不同，也允许采用共同的零角基线并把周期自旋的 \(2/5\) 相对项加入参考能量。用 \(A(u)\) 表示原稳定相邻步族，定义
\[
 E_\sigma(u,d)=B_\sigma(u)+R_\sigma(u,d),\qquad
 R_\sigma(u,d)=\frac{V_F^\sigma(A(u),d)-V_F^\sigma(A(u),d^\sigma_0)}{M_{\rm KK}^4},
 \qquad d^{0011}_0=0,\quad d^{0000}_0=2/5 .
\]
\(E_\sigma\) 为无量纲能量，\(B_\sigma\) 是这同一作用在参考角处的实连续基线。比较保留候选的自旋，故该自旋基线上的常数相消。能量来自全固有时费米子势，匹配权重 \(H\) 只进入规范极差。[相对势的归一化 dd3e074][potential] · [逐编号能量处方][actual]

对每个稳定可匹配的 \((n,\sigma)\)，取 \(\Delta_n\le0.00235103854\)。第 1 节强制一个 \(Q,L\) 低模 \(s<g_*\)。两步 Gram 给其角色距 \(r<0.016776\)，最小协变导数奇异值的变分三角不等式给同联络周期参考谱底 \(s_0\le(\sqrt{s}+\sqrt2\,r)^2<0.00164\)。

对 \(0011\)，这些谱条件恰是 \(e80690f98\) 用来证明三条原宽弧上 \(R_{0011}>0.0123\) 的条件，本篇更窄的弧在其中。对 \(0000\)，在中央弧直接用 \(s_0<0.00164\)。在卫星弧 \(r_Q>1/6\)，Gram 给 \(s_Q>0.02\)。按 \(7f7a871566\) 的原参数，若 \(s_L\ge8\times10^{-8}\) 则 \(J<-0.20655\)，与本阈值下的 \(J\ge-(111/10)\Delta_n\) 冲突。于是 \(r_L<0.0003\) 且 \(s_0<5.1\times10^{-7}\)。在这组谱底上复用原相对势证书，周期自旋中央弧上的 \(R_{0000}>0.01740\)，两个卫星弧上的 \(R_{0000}>0.00777\)。[0011 的谱归约及能差][all-gap] · [0000 的谱归约及能差][periodic]

### 连续性及竞争者的规范极差

稳定区的 Hermitian–Yang–Mills 方程在无迹 Hermitian 端同态上线性化为椭圆联络 Laplacian，不可约性排除无迹平行核。局部固定光滑丛与行列式，由隐函数定理及椭圆正则性得到光滑联络族。选择局部酉识别和实扭转提升后，协变导数之差为趋零的有界零阶算子。在共同形式域上用 min–max 得到各平方根谱按重数连续。在固定正 \(\tau\)，当参数邻近参考点，平方根谱统一偏移有界，故热迹级数被参考点一个较短正时间的热迹乘常数控制。热迹因此连续。对全扭转变量取 Fourier 系数可得到覆盖热迹的绕行系数 \(a_w(u,\tau)\)，固定 \(\tau\) 时由相同的连续性及统一 Kato 热迹界得到 \(a_w\) 对 \(u\) 连续。[局部 HYM 与热谱比较][dyadic] · [绕行热核][potential]

设 \(q_*(w)=|w|^2-(\sum_i w_i)^2/5\)。势差中零绕行抵消，非零绕行系数绝对值受 \(4\pi^2e^{-\pi^2q_*(w)/\tau}/(\sqrt5\tau^2)\) 支配。五塔的余弦差乘重数至多 \(30\)。将支配与 \(\tau^{-3}\) 相乘逐项积分，得到常数乘 \(q_*(w)^{-4}\)。按五坐标直径 \(j\) 分壳，重数 \(20j^3+10j\)，且 \(q_*(w)\ge j^2/2\)，所以支配总和可积。支配收敛给出 \(R_\sigma\) 联合连续且 \(R_\sigma(u,d^\sigma_0)=0\)。连同 \(B_\sigma\) 的连续性，这使每枚匹配 \(n\) 的参照点 \((u_n,d^\sigma_0)\) 附近有盒，盒内能量与该参照点相差小于 \(0.001\)。[原绕行归一化与格壳][all-gap] · [周期分支连续基线][periodic]

周期参考角 \(2/5\) 的 \(10^{-3}\) 邻域在所有六弧之外，故所有自旋的极差都大于 \(0.02589413836\)。对于 \(0011\) 的零角参考点，零角上同一自旋的五塔角色全相同，因此任一自旋的投影积分都为零，\(J=J_0<-40.581900\)。要把该排除保持到整盒并对任意 \(H\) 一致，设 \(F_\sigma(u,d,\tau)=\sum_r c_r K_{\theta_r}(\tau)\)。短时零绕行消去，绝对绕行和给出邻域统一的 \(d\tau/\tau\) 可积上界。长时在任一固定稳定 \(u_n\) 附近，由连续谱底、平行截面消失及自旋和塔的有限数目，可缩盒取所有谱底共同正下界，进而以某个正时间的 Kato 界乘指数衰减支配。于是对每种自旋，\(\int_0^\infty |F_\sigma|\,d\tau/\tau\) 在 \((u_n,0)\) 趋于零。取十六个邻域的交集并缩盒至积分除 \(4\pi\) 小于 \(1/2\)，得各自旋皆 \(J<-40\) 和 \(\Delta>400/111\)。该邻域可以依赖 \(u_n\)。[零角消项及任意窗口投影][gram] · [0011 的独立低角定量证书][actual]

### 固定及缩小的实际零点盒

给定达标 \((n,\sigma)\)，取 \(0<r_n\le10^{-3}\) 足够小，使距 \((u_n,d^\sigma_0)\) 按首钟至多 \(3r_n\)、按差钟至多 \(r_n\) 的闭盒都稳定，且适用上述势差和规范排除。在 \((u_n+2r_n,d^\sigma_0)\) 取两坐标半宽均为 \(r_n\) 的开盒，两坐标均按周取模。盒中首钟与 \(u_n\) 不同，原规范类恢复定理给 \([A(u_m)]\ne[A(u_n)]\)，其中同构覆盖恒等并保持行列式。任何命中 \(m\) 都保留 \(\sigma\) 并满足
\[
 E_\sigma(u_n,d_n)-E_\sigma(u_m,d_m)>0.00777-0.001=0.00677 .
\]
对 \(0011\) 可用 \(0.0123-0.001=0.0113\)。乘同一个 \(M_{\rm KK}^4\) 即得物理能量密度差。即使稳定编号和自旋同时可变，包含该同自旋竞争盒的真空候选集合也不可能让 \((n,\sigma)\) 取到最低值。逐次缩盒时可取递增编号逼近参照能量，故若允许集合含全部稳定实际编号且下确界有限，达标背景距下确界严格大于 \(0.00777\,M_{\rm KK}^4\)。[标记味规范类恢复][rigidity] · [0011 的固定盒构造][actual]

此固定盒的自然密度恰为 \(4r_n^2>0\)。进一步，若 \(\mathcal N(T)\) 是截至 \(T\) 的计重零点数，则命中前缀为 \(4r_n^2\mathcal N(T)+o(\mathcal N(T))\)。在 \(2T\) 和 \(T\) 对该式作差，由黎曼–冯·曼戈尔特公式，固定盒在 \((T,2T]\) 内的命中数渐近于 \((2r_n^2/\pi)T\log T\)。此处只用固定盒的无条件结论。[原钟 Haar][haar]

若还要求竞争者趋近参照相位，冻结声明 \(\texttt{GRH.riemannHypothesis}\) 提供全体实际非平凡零点实部 \(1/2\)。公开 Landau–Gonek 与 Vaaler 倍高窗结果给一个共同的周数半宽 \(\rho_T=C/\log T\) 和 \(c>0\)，对每个充分高的实 \(T\) 及任意移动盒中心，窗口 \((T,2T]\) 中有至少 \(cT/\log T\) 枚按重数计的命中。取中心 \((u_n+2\rho_T,d^\sigma_0)\)，达到 \(\rho_T\le r_n\) 后，盒内每枚命中均有上述降能量与全自旋排除。随 \(T\) 增大，其能差一致趋近同联络的 \(M_{\rm KK}^4 R_\sigma(u_n,d_n)\)。首钟靠近不稳定集时可用的邻域可能缩小。因此 \(c,C\) 可共用，起算高度可依赖 \(n\)。首钟留在稳定域的固定紧子集时，可用共同连续模、共同正谱底和统一起算高度。这里没有数值化 \(B_\sigma\) 的连续模或起算高度。[RH 冻结声明][rh] · [一致移动中心及半开倍高窗][dyadic] · [Omega Math 证据层级][omega]

## 4. 前 257 枚的精确弧归属

下表由原发布 JSONL 的实际首钟、差钟外向有理围证得到。逐枚核验首钟避开 \(S\)，每条开弧的归属以严格有理比较确认，含绕零接缝。弧内编号记录唯一可能保留的自旋，是否达到容差仍取决于实际谱曝光量。

| 圆心 | 半宽 | 唯一可能自旋 | 数目 | 实际编号 |
| ---: | ---: | --- | ---: | --- |
| \(0\) | \(0.016776\) | \(0000\) | 11 | 34、35、36、93、94、95、161、162、163、236、237 |
| \(1/6\) | \(0.0001\) | \(0011\) | 0 | — |
| \(1/3\) | \(0.0001\) | \(0000\) | 0 | — |
| \(1/2\) | \(3/250\) | \(0011\) | 6 | 12、63、64、127、128、199 |
| \(2/3\) | \(0.0001\) | \(0000\) | 0 | — |
| \(5/6\) | \(0.0001\) | \(0011\) | 0 | — |

其余 240 枚对全部十六种自旋严格超过 \(0.02589413836\)。前缀中 17 枚都在中央弧，四条卫星均为空。[逐号公开源][prefix] · [0011 旧三弧逐号结果][asymmetric]

## 5. 已发布结论与模型范围

\(36618bc20\) 已给出单支 \(0011\) 的三弧和 \(97.56\%\) 指定排除集。\(7f7a871566\) 已给出单支 \(0000\) 在 \(0.001\) 下的三弧、同味联络 \(2/5\) 周竞争者及不同味规范类的正密度固定盒。\(47aba6cdf\) 已给出单支 \(0011\) 的实际零点竞争者及倒对数倍高窗，建立在 \(e80690f98\) 证出的同联络零角能差上。本文复用这些单支证书，增加逐编号任选自旋的六弧共同密度和两档公共阈值，将两个分支的能量结论放进同尺度的一圈作用，并补足周期分支的移动盒、两支固定盒的倍高窗渐近和竞争编号的全自旋规范排除。[0011 三弧][asymmetric] · [0000 相对势][periodic] · [0011 实际编号][actual] · [0011 全窗交点能差][all-gap]

同一公开分支的 60 枚有限覆盖进一步给出在 1-Lipschitz 基线和容差 (0.0013) 下的 (0011) 有限竞争集。本篇使用稳定域上的连续基线，覆盖两个自旋分支及全部充分高倍高窗。含额外周期标量的交汇是另一张场表，其规范匹配与真空势另有证书。[60 枚有限竞争者](ch39-finite-actual-zero-wilson-competitor-cover.md) · [含周期标量的容差](ch39-periodic-scalars-actual-zero-angle-tolerance.md)

结论依赖原五塔、共同匹配权重、固定 KK 标尺、连续共同作用以及包含竞争编号的变分集合。回到长期统一问题，仍需由原作用确定这项跨味联络基线、允许的真空集合，以及额外角依赖项或高圈项在竞争编号之间的差。角筛无法给出弧内编号的精确匹配见证。数学输入中，RH 的临界线结论来自冻结定理，格壳、Gram、连续性和真空比较采用书面推导与区间复算。[原统一问题][questions] · [Omega Math 的证据口径][omega]

## 6. 复算

在 ZIP 解包目录中使用 Python 3.12.13 与 python-flint 0.9.0。先从原入口重放 JSONL，再运行本项目的普通及优化模式。复算核对固定源摘要、十六掩码、Arb 外向界、六弧及其有理长度和每枚实际编号的围证。前 257 行 JSONL 的原公开 SHA-256 为 **8cbfba3003abb65be8acc1796737f40649b1811fc2358e2008507b84166f2739**。

~~~sh
python3 -B ch39-native-first-257-spin-gauge-arc-audit.py --rows > prefix.jsonl
python3 -B ch39-original-five-tower-all-spin-exclusion.py --prefix-rows prefix.jsonl
python3 -B -O ch39-original-five-tower-all-spin-exclusion.py --prefix-rows prefix.jsonl
~~~

两种模式均退出 0，标准错误为空，输出逐字节一致，标准输出 SHA-256 为 **b4e4961ea2049bfc0b7552f2a4598f9039a1ea38579cf63ff4a6a3074ce453df**。两份原能量复算也各自退出 0，标准错误为空，输出摘要与其公开记录一致。[本次 Python][replay] · [复算 ZIP][archive]

[book]: https://github.com/the-omega-institute/trureturing-books/pull/5520
[asymmetric]: https://github.com/the-omega-institute/trureturing-experiments/blob/36618bc20a94a414859584f5f137a75501fe3a71/experiments/ch39-omega-research/replay/ch39-asymmetric-three-arc-gauge-exclusion.md
[periodic]: https://github.com/the-omega-institute/trureturing-experiments/blob/7f7a8715664c07de092f2b05b6b1ceacd38692a7/experiments/ch39-omega-research/replay/ch39-periodic-spin-wilson-two-fifths-competitor.md
[actual]: https://github.com/the-omega-institute/trureturing-experiments/blob/47aba6cdf0c0d234420fc3311d7ab93781c88fbe/experiments/ch39-omega-research/replay/ch39-actual-five-tower-matches-are-not-vacua.md
[all-gap]: https://github.com/the-omega-institute/trureturing-experiments/blob/e80690f984a26b2be14feb30e8d17df1eae92b85/experiments/ch39-omega-research/replay/ch39-arbitrary-matching-crossings-lose-to-zero-wilson-angle.md
[potential]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[stability]: https://github.com/the-omega-institute/trureturing-experiments/blob/93fa51bfbe12983f52d356755c733b769fafea2b/experiments/ch39-omega-research/replay/ch39-adjacent-serre-real-phase-separation.md
[dyadic]: ch39-rh-reciprocal-log-dyadic-phase-boxes-fixed-scale.md
[window]: ch39-uniform-collision-gauge-window-on-interior.md
[gram]: ch39-equivariant-low-spectrum-spin-gauge-obstruction.md
[haar]: ch39-six-magnetic-box-frequency.md#逐字符的零点平均
[rigidity]: ch39-adjacent-pair-gauge-class-wilson-rigidity.md
[prefix]: ch39-native-first-257-spin-gauge-arc-audit.md
[rh]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[omega]: https://the-omega-institute.github.io/trureturing-books/omega-math/zh/appendix-b.html#sec-om-appb-epistemic-ledger
[questions]: https://the-omega-institute.github.io/trureturing-books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.html
[replay]: ch39-original-five-tower-all-spin-exclusion.py
[archive]: ../ch39-omega-math-replay.zip
