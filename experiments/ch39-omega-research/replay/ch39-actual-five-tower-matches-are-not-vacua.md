# 原五塔中每个实际近交汇编号都有更低能的实际编号

取书库 #5520 的原相邻步 Serre 族、五步度量、自旋 0011、1 TeV 规范中心输入和五座 Dirac 质量塔。记 \(\mathbb T=\mathbb R/\mathbb Z\)，全部角以周数计。按解析重数排列实际非平凡黎曼零点的正纵坐标 \(\gamma_n\)，令
\[
\begin{aligned}
\vartheta_D&=\arccos(1-D/1734),\\
(u_n,d_n)&=\frac{\gamma_n}{2\pi}(\vartheta_{724}-\vartheta_{244},\vartheta_{724}-\vartheta_{804})\pmod1.
\end{aligned}
\]
记 \(S\subset\mathbb T\) 为原族的有限不稳定首钟集。对 \(u\notin S\)，\(A(u)\) 是该相位选出的光滑、保联络 \(C_5\) 等变、自对偶荷三 \(SU(2)\) 味联络。固定共同的局部重整化处方、一个正 \(M_{\rm KK}\) 和预先给定的实基线 \(B\)，令
\[
R(u,d)=\frac{V_F(A(u),de)-V_F(A(u),0)}{M_{\rm KK}^4},
\quad e=(0,0,1,-1),\qquad E_n=B(u_n)+R(u_n,d_n).
\]
\(V_F\) 为五塔的全固有时费米子一圈真空能量密度。\(B\) 是稳定首钟上的连续无量纲函数，各编号的能量读数用同一能量单位 \(M_{\rm KK}^4\) 比较。[书库 #5520][book] · [原相邻步族、等分布与稳定性 §§1, 6][adjacent] · [相对势与处方][dd]

**命题。** 对每个稳定的实际编号 \(n\)，若存在匹配能标和共同可测固有时权重 \(0\le H\le1\)，使三支一圈逆耦合极差 \(\Delta_n\le0.001\)，则有以下结论。

- 无条件地，依 \(n\) 选定的某个固定开盒有正自然密度的实际编号 \(m\)。盒中每个 \(m\) 都稳定，使用自身的 \(A(u_m)\)，满足 \(E_n-E_m>0.01\)。它的三支逆耦合极差在任意共同固有时窗口、任意匹配能标及任意正共同 KK 标尺下都严格大于 \(3.65158437\)。
- 由冻结 RH 提供临界线输入，存在共同 \(c,C>0\)。对每个充分高的实数 \(T\)，\((T,2T]\) 内至少有 \(cT/\log T\) 个按重数计的这类 \(m\)。它们落在 \((u_n,0)\) 周围半宽 \(O(1/\log T)\) 的区域，且 \(E_n-E_m\ge R(u_n,d_n)-o_n(1)\)。若 \(B\) 在全圆有统一连续模，则起算高度可对所有可匹配 \(n\) 统一选取。各 \(n\) 对应的竞争编号集合可以不同。
- 在以稳定实际编号为允许集合的共同作用 \(E\) 中，三支达到该容差与实现最低能量互斥。若下确界为实数，每个可匹配编号到下确界的能距严格大于 \(0.0123\)。命题逐编号成立，前提允许精确匹配，也允许仅达到容差。

以下是书面推导。冻结声明负责把全部非平凡零点定位到临界线。倍高窗下界沿用公开的 Landau–Gonek 与 Vaaler 论证。两个谱界来自逐联络的书面推导与 Arb 证书。[冻结声明][rh] · [Omega Math 的 RH 证据说明][omega] · [倒对数盒计数][boxes] · [全谱能差][all-gap] · [低角规范排除][small]

## 1. 一圈能差如何跨实际编号比较

全谱证书的匹配容差为 \(0.0013\)，上面选用的 \(0.001\) 落在其中。该证书覆盖任意正共同 \(M_{\rm KK}\) 和任意匹配能标，故在当前固定的物理归一化下，对每个达标 \(n\) 都有
\[
R(u_n,d_n)>g,\qquad g=0.0123 .
\]
这个界对可匹配相位的三条候选弧全部成立。原固定尺度的公开结果已给出正下自然密度的实际编号达到此处容差，使用的是对连续交点的逼近。书面估计的平坦下界为 \(0.0357248\)，曲联络能量损失上界为 \(0.02336\)。这里采用源文明确声明的严格下界 \(g\)。[全谱证书 §§1–4][all-gap] · [固定尺度实际近交点 §6][adjacent]

每个 \(u\notin S\) 的短角角色为 \(h+q_rde\)，其中 \(h=e/2\)，荷和简并依 \(Q,U,D,L,E\) 排列为 \(q=(1,-4,2,-3,6)\)、\(m=(6,3,3,2,1)\)。覆盖热迹的绕行系数 \(a_w(u,\tau)\) 为实，因为原味联络的平行四元数反酉结构与热核及甲板作用对易。半群支配给出
\[
|a_w(u,\tau)|\le 4k_w(\tau),\qquad
k_w(\tau)=\frac{\pi^2}{\sqrt5\,\tau^2}\exp(-\pi^2 q_*(w)/\tau),
\qquad q_*(w)=|w|^2-(\textstyle\sum_i w_i)^2/5 .
\]
写 \(k=w_3-w_4\)。自旋二阶角色给因子 \((-1)^k\)，取绕行展开的实部后，角差读作 \((-1)^k(\cos(2\pi q_rkd)-1)\)。零绕行项消去，每个非零绕行的积分为 \(\int_0^\infty k_w(\tau)\tau^{-3}d\tau=6/(\sqrt5\,\pi^6q_*(w)^4)\)。Dirac 因子 \(1/(8\pi^2)\) 与 \(|1-\cos x|\le x^2/2\) 给
\[
|R(u,d)|\le
\frac{6\sum_r m_r q_r^2}{\sqrt5\,\pi^6}
\left(\sum_{w\ne0}\frac{k^2}{q_*(w)^4}\right)\|d\|_{\mathbb T}^2
\le 230\,\|d\|_{\mathbb T}^2.
\]
将 \((w,0)\) 按共同平移取最小坐标为零，在直径 \(j\) 的壳上有 \(20j^3+10j\) 项，且 \(|k|\le j\)、\(q_*\ge j^2/2\)。于是括号内的格和小于 \(16(20\cdot 3/2+10\cdot5/4)=680\)，用 \(\sum m_rq_r^2=120\) 得系数严格小于 \(230\)。此估计对所有稳定 \(u\) 同时成立。稳定区上 \(A(u)\) 局部光滑，每个正固有时的热迹连续。\(w=0\) 相消后的绝对可和积分支配允许用支配收敛，故 \(R\) 联合连续且 \(R(u,0)=0\)。[完整绕行归一化][dd] · [旧双盒的连续性 §§1–2][old] · [原壳计数与二阶界][all-gap]

对任何稳定的实际编号 \(m\)，有恒等式
\[
E_n-E_m=R(u_n,d_n)+B(u_n)-B(u_m)-R(u_m,d_m).
\]
因此只要 \(|B(u_n)-B(u_m)|\le0.002\) 且 \(\|d_m\|_{\mathbb T}\le0.001\)，能差就严格大于 \(0.0123-0.002-0.00023=0.01007\)。低角证书对同一带上的每个 \(A(u_m)\) 给出 \(\Delta_m>3.65158437\)，与 \(n\) 的匹配尺度和权重选择无关。其 §2 逐塔界来自全半轴上热迹差的绝对积分，所以给差值插入任一共同 \(0\le H\le1\) 也保留同一投影界。在曝光的共同项发散时，使用源证书的共同项扣除来定义逆耦合差。\(H\) 只用于匹配，费米子能量使用全固有时积分。[低角的绝对积分及消尺度投影 §§2–3][small]

## 2. 固定开盒的无条件密度

给定达标的 \(n\)，选 \(r_n>0\) 且 \(r_n\le10^{-3}\)，使距 \(u_n\) 至多 \(3r_n\) 的闭弧稳定，并有 \(|B(u)-B(u_n)|\le0.002\)。在 \((u_n+2r_n,0)\) 取两坐标半宽均为 \(r_n\) 的开盒，圆周相加取模。该盒避开 \(u=u_n\)，也落在 \((u_n,0)\) 的所需邻域。每个命中都满足上节的能差和极差界。原双钟无条件 Haar 等分布，在 \((u,d)=(x,x-y)\) 下保持 Haar 测度。盒边界零测，因此命中编号的自然密度正好是 \(4r_n^2>0\)。这里的密度属于所选盒。按标记底环面上的规范类计算，源文的首钟单射还给出 \(A(u_m)\) 与 \(A(u_n)\) 的规范类不同。[无条件 Haar §6][adjacent] · [稳定首钟集 §4][small] · [味规范类单射][rigidity]

## 3. 每个高窗的统一盒与基线误差

冻结的 \(\texttt{GRH.riemannHypothesis}\) 给出实际非平凡零点的实部 \(1/2\)。倒对数盒计数的独立书面证明给出 \(C_{\rm rad},c,T_0>0\)，对所有实 \(T\ge T_0\) 以及任意可随 \(T\) 变化的中心，在 \((u,d)\) 的弧度盒内有至少 \(cT/\log T\) 个计重编号。用周数半宽
\[
\rho=\frac{C}{\log T},\qquad C=\frac{C_{\rm rad}}{2\pi}.
\]
对固定 \(n\) 可取中心 \((u_n,0)\) 并在充分高时保持盒内稳定。若还要求 \(u_m\ne u_n\)，可用 \((u_n+2\rho,0)\) 的盒，它包含在以目标为中心、半宽 \(3\rho\) 的盒内。由局部连续性，盒内各 \(m\) 一致有 \(E_n-E_m=R(u_n,d_n)+o_n(1)\)。取 \(\rho\le r_n\) 后，上节的显式余量也适用于这个盒。[冻结 RH][rh] · [所有盒中心与半开窗的计数，式 (15)][boxes]

对统一起算高度，设 \(B\) 在全圆有连续模 \(\omega_B\)，令 \(s=|S|\)。只要 \((2s+2)\rho<1/2\)，从 \(u_n\) 正向选取 \(s+1\) 个候选中心。第 \(j\) 个中心位移为 \(\bigl[j(2+1/(s+1))-1\bigr]\rho\)，其中 \(1\le j\le s+1\)。位移皆在 \((\rho,(2s+2)\rho]\) 内，相邻间距严格大于 \(2\rho\)，且全部位于同一半周内。每个坏首钟至多距一个候选中心不超过 \(\rho\)，所以有中心 \(u'_n\) 距每个坏首钟都严格大于 \(\rho\)。以 \((u'_n,0)\) 为中心取半宽 \(\rho\) 的开盒，其首钟皆稳定且与 \(u_n\) 不同。所有命中满足
\[
\|u_m-u_n\|_{\mathbb T}<(2s+3)\rho,\qquad \|d_m\|_{\mathbb T}<\rho
\]
以及一致估计
\[
E_n-E_m
\ge R(u_n,d_n)-\omega_B\bigl((2s+3)\rho\bigr)-230\rho^2
>g-\omega_B\bigl((2s+3)\rho\bigr)-230\rho^2.
\]
选取统一高度使盒计数适用、上述位移可构造、\(\rho\le10^{-3}\) 且 \(\omega_B((2s+3)\rho)\le0.002\)，便得到对所有可匹配 \(n\) 的统一 \(>0.01\) 能差。计数对任意盒中心的一致性允许逐 \(n\) 选中心。有限坏集在选盒时几何避开，无需从实际零点窗中扣除坏首钟计数。[全周期的有限坏首钟集][small] · [随高度移动的盒中心][boxes]

## 4. 最低值与原统一问题

逐 \(n\) 让 §2 的固定盒逐次缩小，Haar 等分布在每个给定盒内给出任意晚的实际编号。可取严格递增的 \(m\) 使 \(E_m\to B(u_n)\)。因而若下确界为实数，\(E_n-\inf_{m:\,u_m\notin S}E_m\ge R(u_n,d_n)>0.0123\)。即使下确界不取到，严格低能的实际竞争者已经排除达标 \(n\) 成为最低能量编号。这里允许竞争编号来自全体稳定实际编号。若在更大的实际编号集合上也给出能量定义并包含这些竞争者，同一个严格降能比较仍排除达标编号取最小值。若另加约束只允许规范匹配的编号参与最小化，则所构造的竞争者不在该集合中。[实际编号等分布与自然密度][adjacent] · [低角规范排除][small]

旧双盒比较的是预定固定尺度上同一个连续半周交点附近的两个盒。新的能差对每个已达到容差的实际 \(n\) 生效，涵盖三条候选弧及任意共同匹配权重。共同处方的 \(B\) 是模型前提。回到原统一问题，还需由同一主联络的作用确定基线、允许的真空集合和可能依赖角度的额外作用。若加入额外带荷物质、角依赖项或高圈项，必须重新控制它们在实际编号之间的差。Gonek 公式常数及 \(B\) 的连续模尚未数值化，命题给出存在的起算高度，暂无该高度数值或首批竞争编号清单。[旧固定尺度双盒][old] · [Omega 统一的四问][questions]

## 5. 复算

在复算目录使用 Python 3.12.13 和 python-flint 0.9.0。脚本核对固定公开源文与两套谱脚本的字节摘要、退出状态和标准输出摘要，使用 256 位 Arb 检查统一二阶系数，以有理数核对能差预算及含周期接缝的盒位移样例。盒计数的渐近结论和 \(B\) 的连续性由上述书面证明及模型前提提供。

~~~sh
python3 -B ch39-actual-five-tower-matches-are-not-vacua.py
python3 -B -O ch39-actual-five-tower-matches-are-not-vacua.py
~~~

普通和优化两种模式均退出 0，标准错误为空。标准输出逐字节一致，共 510 字节，SHA-256 为 `3bfcff11e84e74be07e7652db4354cc0f88a876f545a88f106eb08794c47505c`。旧固定尺度双盒程序也以普通模式独立复算，退出 0 且标准错误为空，标准输出 SHA-256 为 `1ab9e71314451d1dfca04c328cc9481b133a8c552d82887294258be956c5f58d`。

[复算程序][replay] · [复算包][archive]

[book]: https://github.com/the-omega-institute/trureturing-books/pull/5520
[adjacent]: https://github.com/the-omega-institute/trureturing-experiments/blob/4a0fd49b801d95db84805d4a145287d4cba1ca04/experiments/ch39-omega-research/replay/ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md
[dd]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[rh]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/268bda810e83a7ebea8c4aecd516c4a473396364/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[boxes]: https://github.com/the-omega-institute/trureturing-experiments/blob/f454a4630a07f7b64acc4226d0e6ccaba0e42f7c/experiments/ch39-omega-research/replay/ch39-rh-reciprocal-log-dyadic-phase-boxes-fixed-scale.md
[all-gap]: https://github.com/the-omega-institute/trureturing-experiments/blob/e80690f984a26b2be14feb30e8d17df1eae92b85/experiments/ch39-omega-research/replay/ch39-arbitrary-matching-crossings-lose-to-zero-wilson-angle.md
[small]: https://github.com/the-omega-institute/trureturing-experiments/blob/90b9ac5426bcdad66bb4bedc57610057a8614903/experiments/ch39-omega-research/replay/ch39-small-wilson-angle-excludes-all-common-matching-windows.md
[old]: https://github.com/the-omega-institute/trureturing-experiments/blob/8574a471d7300829e58d327b41d08ac34ac1ec11/experiments/ch39-omega-research/replay/ch39-actual-zero-wilson-energy-and-gauge-spread-in-dyadic-windows.md
[rigidity]: https://github.com/the-omega-institute/trureturing-experiments/blob/e80690f984a26b2be14feb30e8d17df1eae92b85/experiments/ch39-omega-research/replay/ch39-adjacent-pair-gauge-class-wilson-rigidity.md
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/268bda810e83a7ebea8c4aecd516c4a473396364/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q1-action-and-ew
[replay]: ch39-actual-five-tower-matches-are-not-vacua.py
[archive]: ../ch39-omega-math-replay.zip
