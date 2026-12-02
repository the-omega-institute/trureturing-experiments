# 完整手征热迹的局部作用何时选中荷三

在原生平坦四环面上固定物理取向、五步生成元和五个固定点的 \(SU(2)\) 纤维共轭类，允许全局等变丛变化。写 \(Y=\mathcal{YM}/(8\pi^2)\)、\(k=\langle\operatorname{ch}_2(E),[X]_{\rm phys}\rangle\)。包含零模的两个手征热迹满足 \(a_4^\pm=Y/3\pm k/2\)。当 \(S=\eta Y+u a_4^++v a_4^-\) 在两个电荷方向均严格强制时，荷 \(+3\) 的自对偶联络独占绝对极小，当且仅当 \(13v>17u+6\eta\)。\(\eta=0\) 时，严格强制且选荷三恰要求 \(1/5<u/v<13/17\)，非负整数最小对为 \((1,2)\)。这是连续欧氏模型的书面证明，附有限有理复算。 [同纤维的两份见证][opposite] · [复算程序][replay]

## 1. 由标准热系数与指标固定归一化

在 \(G_0=I-\mathbf1\mathbf1^\mathsf T/5\) 上取平行正交标架。\(F\) 采用反 Hermitian 约定，\(\operatorname{tr}_{E}\) 是基本表示的普通复矩阵迹，\(|F|^2=-\sum_{i<j}\operatorname{tr}_E F_{ij}^2\)，\(\mathcal{YM}=\int_X |F|^2\,dV\)。记
\[
 H_+(t)=\operatorname{Tr}_{S^+\otimes E}\exp(-tD^-D^+),\qquad
 H_-(t)=\operatorname{Tr}_{S^-\otimes E}\exp(-tD^+D^-),
\]
迹取整个环面上的复 Hilbert 空间。\(D^+\colon S^+\otimes E\to S^-\otimes E\) 沿用参考解的手征标号。两手征均有复秩四，\(a_0^\pm=4\operatorname{Vol}(X)/(4\pi)^2\)，\(a_2^\pm=0\)。本文的 \(a_4^\pm\) 是包含 \((4\pi)^{-2}\) 的积分系数，对应 \(t^0\)。共同除以 \(4\pi^2\) 等常数缩放重标固有时，保持 \(a_4^\pm\) 的值。 [原取向、迹范数和 Dirac 标号][opposite] · [标准热核公式 (4.26)–(4.28)][heat]

在全 Dirac 丛上写 \(D^2=\nabla^*\nabla+B\)，其中 \(B=\sum_{i<j}c_i c_jF_{ij}\)，\(c_i c_j+c_j c_i=-2\delta_{ij}\)。平直底度量给 \(\Omega_{ij}=I_S\otimes F_{ij}\)。全自旋复秩为四，对 \(i<j,\ k<l\) 有 \(\operatorname{tr}_S(c_i c_j c_k c_l)=-4\,\delta_{ik}\delta_{jl}\)。于是
\[
 \operatorname{tr}_{S\otimes E}\sum_{i,j}\Omega_{ij}\Omega_{ij}=-8|F|^2,
 \qquad \operatorname{tr}_{S\otimes E}B^2=4|F|^2.
\]
热系数只用 \(B\) 的平方，闭环面上总散度的积分为零。式 (4.28) 给
\[
 a_4^++a_4^-=(4\pi)^{-2}\int_X
 \left(-\frac{8|F|^2}{12}+\frac{4|F|^2}{2}\right)dV=\frac{2Y}{3}.
\]
对同一扭转，\(D^+/\sqrt{\lambda}\) 将正手征平方的每个 \(\lambda>0\) 特征空间酉映到负手征一侧，逆为 \(D^-/\sqrt{\lambda}\)。所以 \(H_+(t)-H_-(t)=\operatorname{ind} D^+\) 对所有 \(t>0\) 成立。平直切丛给 \(\widehat A=1\)，在物理取向下
\[
 \operatorname{ind}D^+=k=-\frac1{8\pi^2}\int_X\operatorname{tr}_E(F\wedge F).
\]
故 \(a_4^+-a_4^-=k\)。标准自旋 \(0011\)、其他自旋结构和任意平坦酉 Wilson 线均保留这些局部系数及指标。若另取 \(C_5\) 不变截面上的迹，需要计入群作用的固定点贡献。 [Atiyah–Singer 指标公式][index] · [原生手征热系数报告 §5][sixth]

### Abelian 嵌入核对

沿用原报告的常曲率磁线机制，在单位体积的乘积四环面取可分离整数磁通 \(m,n\ne0\)，用 \(E=L\oplus L^{-1}\) 作 \(SU(2)\) 嵌入。物理正向的两个坐标平面上写 \(F_L=i(b\,dx^{12}+c\,dx^{34})\)，\(b=2\pi m,\ c=2\pi n\)。直接得 \(Y=m^2+n^2,\ k=2mn\)。两个平面的标量磁谱是 \((2j+1)|b|\) 与 \((2j+1)|c|\)，层重数分别为 \(|m|,|n|\)。求和、加入同手征的两个自旋特征值，再加共轭磁线，得到
\[
 H_\pm(t)=\frac{4}{(4\pi t)^2}
   \frac{tb}{\sinh(tb)}\frac{tc}{\sinh(tc)}\cosh(t(b\pm c)).
\]
常数项是 \(\tfrac12(m\pm n)^2-\tfrac16(m^2+n^2)=Y/3\pm mn\)。两条磁线给 \(2|mn|\) 个零态，\(mn>0\) 时位于正手征，\(mn<0\) 时位于负手征。在固定物理取向下取 \((m,n)=(1,1),(1,-1)\)，可逐项检查两种电荷符号和无零模手征的负 \(a_4\)。指定五处纤维的极小分类使用原生度量与下节的非 Abelian 见证。 [原生常曲率磁线的磁平面与手征计数][magnetic]

## 2. 严格强制区中的全部绝对极小

记 \(A=\eta+(u+v)/3,\ B=(u-v)/2\)，使 \(S=AY+Bk\)。区间 \(A>|B|\) 给 \(S\ge(A-|B|)Y\)。原切除论证给 \(k\equiv3\bmod5\)。Bogomolny 不等式给 \(Y\ge |k|\)，正荷取等恰为物理 SD，负荷取等恰为物理 ASD。固定电荷时 \(A>0\)，于是
\[
 S\ \ge\
 \begin{cases}
 (A+B)k & k=3,8,13,\ldots,\\
 (A-B)|k| & k=-2,-7,-12,\ldots .
 \end{cases}
\]
两斜率均正，最小可能值分别是 \(3(A+B)\) 和 \(2(A-B)\)。已有两份见证各自实现其下界，差为
\[
 \Delta_{\rm loc}=S(-2)-S(+3)=\frac{13v-17u-6\eta}{6}.
\]
正差时，全部极小恰为此纤维类的荷 \(+3\) SD 联络。负差时，全部极小恰为荷 \(-2\) ASD 联络。零差时，两类的并集就是全部极小。同一电荷可有多个规范类。 [切除同余、两份见证和标准作用][opposite]

这些极小均不可约。若约化为平行对偶线，两条线的归一化曲率是整 \(c_1\) 的调和代表，必为自对偶或反自对偶。平坦环面上调和形式常系数，\(\sqrt5 *_{\rm phys}\) 在整二形式基上有整数矩阵。非零有理向量不能有无理特征值 \(\pm\sqrt5\)，故两线都平坦，与 \(k\ne0\) 矛盾。Weitzenböck 公式在与曲率相反的手征上退化为协变 Laplacian。平坦自旋与 Wilson 扭转只乘标量和乐，平行截面仍会给出平行味线，故这一侧核为空。指标给另一侧全部核。荷 \(+3\) 为 \((n_+,n_-)=(3,0)\)，荷 \(-2\) 为 \((0,2)\)。 [原生 Hodge 星与不可约性][opposite]

严格强制和正三独占也可合写为
\[
      \frac{6\eta+17u}{13}<v<6\eta+5u .
\]
当 \(\eta=0\) 且 \(u,v\ge0\)，严格强制就是 \(1/5<u/v<5\)，选荷三再把上界收紧到 \(13/17\)。在 \(13/17\) 两类同为极小，\(1/5\) 已离开严格强制区。非负整数解必有 \(u\ge1,\ v\ge2\)。\((1,2)\) 同时达到两项最小，作用分别为 \(3/2\) 与 \(3\)。一般固定 \(\eta\ge0\)，令 \(a=6\eta\)。给定 \(u\) 的最小可试 \(v=\lfloor(a+17u)/13\rfloor+1\) 随 \(u\) 非减。当 \(0\le a\le1\)，\(u=0\) 无解，\((1,2)\) 仍是逐分量最小对。当 \(a>1\)，\((0,\lfloor a/13\rfloor+1)\) 已满足上界 \(v<a\)，故逐分量最小。对任意实 \(\eta\)，从 \(u=0\) 递增，取 \(v=\max(0,\lfloor(a+17u)/13\rfloor+1)\) 首次满足 \(v<a+5u\) 的一对。上界斜率 \(5\) 大于 \(17/13\)，故搜索有限。

\(\eta=0\) 时，等权 \((1,1)\) 和把两个外在重数次序分别当作模型权重 \((7,8),(8,7)\)，给 \(S(+3)-S(-2)\) 依次为 \(2/3,5/2,15/2\)，均选荷 \(-2\)。增加 \(\eta\ge0\) 给每个差值加 \(\eta\)。八维 Weyl 分解约束八维、外四维、内四维三个手征符号的乘积关系。仅有标准模型外手征分量数，无法读出 \(u,v\)。原规范阈值使用逐表示规范群迹，八维反常补全中的旁观者也是味单态。 [八维分支、味表示和场表][external]

## 3. 零模、有限固有时与额外背景

两份原见证的完整常数项和核如下。负数是热展开的常数项，有限 \(t\) 的完整热迹为正。 [原两份见证][opposite]

| 见证 | \(a_4^+\) | \(a_4^-\) | \(n_+\) | \(n_-\) | 各手征仅取正谱的 \(a_4\) |
| --- | ---: | ---: | ---: | ---: | ---: |
| \(+3\) SD | \(5/2\) | \(-1/2\) | \(3\) | \(0\) | \(-1/2\) |
| \(-2\) ASD | \(-1/3\) | \(5/3\) | \(0\) | \(2\) | \(-1/3\) |

同一扭转下，扣除精确零模后两手征严格正谱逐值逐重数配对。两侧常数都成为 \(Y/3-(n_++n_-)/2\)。完整迹中的 \(Bk\) 选择来自零模差。若改取正谱，手征权重只通过 \(u+v\) 进入共同的正谱迹。固定这两份见证时，局部常数作用差 \(S(+3)-S(-2)\) 改为 \(\eta-(u+v)/6\)。不同平坦角色的局部 \(a_4\) 相同，有限 \(t\) 的正谱配对在各自角色内成立。 [正谱和零模扣除的原热约定][sixth]

固定两份光滑见证和扭转，直接比较完整有限时作用 \(S_t=\eta Y+uH_+(t)+vH_-(t)\)。共同 \(t^{-2}\) 项抵消，\(t^{-1}\) 项为零，因此
\[
 S_t(-2)-S_t(+3)=\Delta_{\rm loc}+O(t).
\]
若 \(\Delta_{\rm loc}\ne0\)，存在依赖这两份见证及权重的 \(t_0>0\)，使 \(0<t<t_0\) 的严格次序与局部常数项相同。显式 \(t_0\) 需要两份实际热迹的余项界。整个候选类的共同起点还需要全类一致的余项控制。随 \(t\to\infty\)，两迹各趋于核维数，作用差趋于 \(2v-3u-\eta\)。例如 \((\eta,u,v)=(0,3,4)\) 的短时极限差为 \(1/6\)，长时为 \(-1\)。热迹在 \(t>0\) 连续，因此两固定见证至少有一次有限时交换次序。当 \(\eta=0\)，整个 \(2/3<u/v<13/17\) 都有此性质。 [热系数与小泡端的证据][sixth]

原标准迹范数、荷的物理取向、SD/ASD 与 Dirac 标号彼此相容，第四热系数也与原六阶报告 §5 在 SD 时 \(a_4^-=2(-k/12)\) 的归一一致。以正谱定义的已有阈值应保留其零模扣除。合并的 #5520 与实验 dd3e074 使用固定联络上相对 Wilson 角的阈值或费米子势，其共同局部项在比较中抵消。这里的局部作用对平坦角恒定，单独无法选择半周。 [#5520][book-pr] · [dd3e074 的相对势][wilson] · [原标准迹归一化][sixth]

若固定非平坦酉因子 \(W\) 在同一四环面进入张量积型 Dirac 联络，且无额外零阶项，\(\operatorname{tr}_E F_E=0\) 使交叉曲率二次迹及交叉 \(\operatorname{ch}_2\) 项消失，故
\[
 a_4^\pm(E\otimes W)=\operatorname{rk}(W)a_4^\pm(E)+2a_4^\pm(W).
\]
固定 \(W\) 的加性项对两见证相消，秩则重标 \(u,v\) 相对于 \(\eta\) 的大小。若外场随候选变化、进入不同维数的算子，或引入额外势及耦合，需要实际算子的局部系数和作用。第二问还需要从同一主联络导出有效 \(u,v,\eta\) 的机制、相互作用格点上的手征及去倍增控制，以及纳入 Wilson 角势后的稳定性。 [原第二问][book] · [Omega 统一开放问题][roadmap]

## 4. 实际零点编号上的同一纤维类

首枚实际零点的单步见证已有原区间证书。对另一个公开的相邻步族 \(Z(\tau)=\{\tau(v_i+v_{i+1})\}\)，每个实非整数 \(\tau\) 的轨道都自由，避开五个 \(p_t=[t(-4,-3,-2,-1)/5]\)。相邻步报告直接使用同一个原点权为零的 \(L_0\) 和线性化 \(L=L_0\otimes\chi\)。\(H^0(K_X L^2)\) 的权 \(1,2,3,4\) 没有不变部分，故自由轨道取值对偶的正则表示贡献同一条不变扩张线，五个局部留数均非零。普通取值降秩时亦可采用该扩张。 [等变扩张与稳定区 §1][adjacent] · [相对扩张与逐点权 §§2–3][bubble]

在每个 \(p_t\) 上，扩张两端的权直接为 \(\pm(1+3t^2)\bmod5\)，正合列在有限群表示中分裂。因此逐点表始终是 \((\pm1,\pm1,\pm2,\pm2,\pm1)\)。稳定参数上的固定行列式 Hermitian–Yang–Mills 联络保持该提升，在物理取向下为荷 \(+3\) SD。原荷 \(-2\) 的同一见证仍可与每个稳定成员比较。同一个 \(a_4\)、局部作用差及手征分类适用于每个落入该稳定族的实际编号。 [原首枚与反手征见证][opposite] · [相邻步逐点表][bubble]

实际正零点按纵坐标和重数编号。相邻步族在完整首钟周期只有有限坏相位。把坏相位包进总长任意小的弧，用已公开的首钟 Haar 等分布限制命中密度，即得稳定编号的自然密度一。等分布适用于实际非平凡零点的纵坐标。冻结模块 `D5.S3.Zeros.GRH` 中的声明 `riemannHypothesis` 将这里的 \(\gamma_n\) 识别为临界线上 \(1/2+i\gamma_n\) 的纵坐标。精确实际半周命中与三支精确交点仍需独立算术和谱证书。 [稳定相位及双钟等分布 §§1、6][adjacent] · [冻结 RH 声明][rh]

## 5. 复算

在仓库的 `replay/` 目录或完整 ZIP 的解压根目录运行同一命令。程序只用 Python 标准库，校验本地来源的 SHA-256，重放原见证的纤维、取向和同余算术，再核对有理热系数、36 对有号 Abelian 磁通、严格不等式的有理样例及热时交换的两端差值。热展开、稳定性和连续性由书面推导和已列来源给出。 [复算程序][replay]

~~~sh
python3 -B ch39-local-chiral-heat-selects-charge-three.py
~~~

[opposite]: ch39-opposite-chirality-fixed-fiber-action-minimum.md
[sixth]: ch39-selfdual-spectral-heat-sixth-coefficient.md
[magnetic]: ch39-real-zero-clock-flat-twists-three-chiral-modes.md
[external]: ch39-fixed-scale-crossing-eight-dimensional-anomaly-completion.md
[wilson]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[book-pr]: https://github.com/the-omega-institute/trureturing-books/pull/5520
[adjacent]: ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md
[bubble]: ch39-adjacent-step-weierstrass-triple-bubble.md
[heat]: https://arxiv.org/abs/hep-th/0306138
[index]: https://annals.math.princeton.edu/1968/87-3/p07
[book]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[roadmap]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#153-四座精炼的开放问题路标
[rh]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[replay]: ch39-local-chiral-heat-selects-charge-three.py
