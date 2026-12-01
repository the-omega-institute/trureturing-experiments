# 实际零点逼近 Serre 碰撞时的五表示联合质量下沿

固定五步 Serre 荷三族的 $j=1$ 碰撞端点、自旋 $\sigma=(0,0,1/2,0)$ 和物理荷 $q=(1,-4,2,-3,6)$。同一枚实际黎曼零点给所有表示一个共同短线角 $d$。在平方质量截止 $39/200$ 下，靠近碰撞的实际零点中，恰有 $0,1,2,3,4,5$ 个表示通过的条件频率依次趋于 $(1/10,1/12,8/15,17/60,0,0)$。这里先取零点样本极限，再收紧首钟条带。每个给定 $d$ 的五维端点质量向量也都能由两侧的实际零点子序列逼近。 [端点谱 ad85f436e][endpoint] · [原秩五短线与荷表][rankfive]

## 原双钟、谱块和质量单位

令 $\mathbb T=\mathbb R/\mathbb Z$，令 $\gamma_n$ 是全部正非平凡零点的纵坐标，按非降高度和重数编号。角 $\vartheta_D=\arccos(1-D/1734)$ 以弧度计。原双钟及短线变量为

$$
a=\vartheta_{724}-\vartheta_{244},\qquad b=\vartheta_{804}-\vartheta_{244},\qquad
(x_n,y_n)=\frac{\gamma_n}{2\pi}(a,b)\pmod{\mathbb Z^2},\qquad d_n=x_n-y_n\in\mathbb T .
$$

这里 $x$ 是驱动 Serre 五点轨道的首钟。原秩五模型从短味线读出的平坦角色是 $(x-y)(e^3-e^4)$，沿整周期 $h$ 的和乐为 $\exp(2\pi i\,d(e^3-e^4)(h))$。所以荷 $q=6Y$ 的移位是 $qd\,e$，其中 $e=(0,0,1,-1)$，$d$ 已以周计。五个表示按 $(Q,u^c,d^c,L,e^c)$ 编号，每个表示计一次。Serre 丛的基本与对偶通过平行交替张量等谱，使用同一个超荷角色。研究对象是带这个短线角色的 Serre 块。 [短线拉回、双钟和荷表][short] · [原秩五源文 §线、共轭和原三代][rankfive] · [端点谱 §§1–2][endpoint]

度量 $G_0=I_4-\mathbf1\mathbf1^{\mathsf T}/5$ 的逆给出 $\|v\|_*^2=\sum_i v_i^2+(\sum_i v_i)^2$。$j=1$ 的平坦底含两个互逆角色 $\pm p$，$p=\mathbf1/5$。周期一坐标的协变 Fourier 动量是 $2\pi(n+\sigma+qd e\pm p)$，$n\in\mathbb Z^4$。若源文用 $m=M\sqrt\lambda$，则 $M_{\rm KK}=2\pi M$，故 $m^2/M_{\rm KK}^2=\lambda/(4\pi^2)$。以下每个质量下沿都用这一个共同标尺。 [端点谱 §3 的平面波和单位][endpoint] · [原秩五源文 §完整塔的有理相位盒][rankfive]

## 整条短线的最低正谱

先取 $+p$，设 $b=n+\sigma+p$，$u=b_1$，$v=b_2$，$w=b_3+b_4$。倒格二次型恒等式为

$$
\|b+qd e\|_*^2=
u^2+v^2+\tfrac12 w^2+(u+v+w)^2
+2\left(qd+\tfrac12(b_3-b_4)\right)^2 .
$$

约束 $n_1=n_2=0,\ n_3+n_4=-1$ 给 $(u,v,w)=(1/5,1/5,-1/10)$，前四项之和是 $7/40$，且 $(b_3-b_4)/2=n_3+3/4$。在 $-p$ 线上整体反号可改用 $+p$ 和 $-qd$，因为 $-n-2\sigma$ 仍是整向量。两线的这些试探动量因此给出

$$
f_q(d)=\frac{m_q^2}{M_{\rm KK}^2}
=\frac7{40}+2\operatorname{dist}\!\left(qd,\frac14+\frac12\mathbb Z\right)^2.
$$

右端介于 $7/40$ 与 $3/10$。若 $n_1$ 或 $n_2$ 非零，单个对应平方项至少为 $16/25>3/10$。若 $n_3+n_4\ne-1$，则 $|w|\ge9/10$，$w^2/2\ge81/200>3/10$。同一排除在 $-p$ 线上由反号给出。故只有上述两组试探格可能实现最低值，公式对每个实 $d$ 都是精确的。最低值严格为正，所有平坦动量的自旋重数和等能动量并列都保留同一下沿。 [移位倒格与短线分解][endpoint]

## 五个表示的联合极小值

令 $r_q(d)=|(qd\bmod(1/2))-1/4|$，它等于公式里的距离。五个 $r_q$ 全部有 $1/2$ 周期，且对 $d\mapsto-d$ 不变。可在 $[0,1/4]$ 求极小，再恢复全圆。写 $r_{(k)}$ 为五个距离的第 $k$ 小值，按表示保留并列。$f_{(k)}=7/40+2r_{(k)}^2$。

对 $a=|q|$，$r_q$ 在格点 $j/(4a)$ 之间仿射。合并五组折点后，在每个相邻折点 $L,R$ 之间，把任意两距离之差在两端异号时的交点加入。若差值为 $v_L,v_R$，交点为 $(v_RL-v_LR)/(v_R-v_L)$。差值在端点为零时，端点已在表中。差值恒为零的两表示在整段并列。于是每个细分开段内排序固定，每列的最小值在某个细分端点取得。全部细分端点如下。

$$
\begin{gathered}
0,\ \tfrac1{24},\ \tfrac1{20},\ \tfrac1{18},\ \tfrac1{16},\ \tfrac1{14},\ \tfrac1{12},\ \tfrac1{10},\ \tfrac1{9},\ \tfrac1{8},\\
\tfrac1{7},\ \tfrac3{20},\ \tfrac1{6},\ \tfrac3{16},\ \tfrac1{5},\ \tfrac5{24},\ \tfrac3{14},\ \tfrac2{9},\ \tfrac1{4}.
\end{gathered}
$$

逐点用有理余数代入，得到各列的最小值与指定见证。 [有理数复算][replay]

| $k$ | $\min_{\mathbb T}r_{(k)}$ | $\min_{\mathbb T}f_{(k)}$ | 取到极小的 $d$ |
| ---: | ---: | ---: | ---: |
| 1 | $0$ | $7/40$ | $1/24$ |
| 2 | $0$ | $7/40$ | $1/8$ |
| 3 | $1/20$ | $9/50$ | $1/5$ |
| 4 | $3/28$ | $97/490$ | $3/14$ |
| 5 | $3/20$ | $11/50$ | $1/10$ |

## 闭截止窗及精确周长

取 $c=39/200$，令“通过”表示 $f_q(d)\le c$。等价条件是 $r_q(d)\le1/10$。在 $[0,1]$ 上，对 $a=|q|$ 的所有闭窗口为

$$
\left[\frac{2j+1}{4a}-\frac1{10a},\ \frac{2j+1}{4a}+\frac1{10a}\right],
\qquad j=0,\ldots,2a-1 .
$$

全圆共有 32 个闭窗口，其 64 个端点互异且都在 $(0,1)$。在相邻端点间，取有理中点读取通过数，再把段长加到对应一列。为了展示周长的算式，可用反射和半周平移把 $[0,1/4]$ 上的段长乘四。该四分之一周的分割坐标为

$$
\begin{gathered}
0,\ \tfrac1{40},\ \tfrac3{80},\ \tfrac1{20},\ \tfrac7{120},\ \tfrac3{40},\ \tfrac7{80},\ \tfrac{13}{120},\ \tfrac7{60},\\
\tfrac{17}{120},\ \tfrac3{20},\ \tfrac{13}{80},\ \tfrac7{40},\ \tfrac{23}{120},\ \tfrac{17}{80},\ \tfrac{13}{60},\ \tfrac9{40},\ \tfrac14 .
\end{gathered}
$$

顺次 17 个开段的通过数为 $(0,1,2,3,2,3,2,3,2,1,2,3,2,3,2,3,2)$。逐列求和如下。 [全圆 Fraction 复算][replay]

| 恰通过数 | $0$ | $1$ | $2$ | $3$ | $4$ | $5$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 四分之一周内的长度 | $1/40$ | $1/48$ | $2/15$ | $17/240$ | $0$ | $0$ |
| 全圆归一化长度 | $1/10$ | $1/12$ | $8/15$ | $17/60$ | $0$ | $0$ |

每个窗端点按闭不等式计入。所有端点的测度为零，故开闭选择给同一周长。第四低端点平方质量在全圆满足 $f_{(4)}-c\ge29/9800>0$，因此四窗及五窗的交集为空，边界也在此严格排除内。

## 实际零点的双侧子序列

原双钟 $(x_n,y_n)$ 无条件趋于乘积 Haar 分布。原频率分离证明对每个 $(h_1,h_2)\in\mathbb Z^2\setminus\{(0,0)\}$ 给出 $h_1a+h_2b\ne0$。Hlawka 的零点纵坐标等分布定理应用于 $(h_1a+h_2b)/(2\pi)$，再用二维 Weyl 判据即可。公开逐字符证明也直接覆盖前 $N$ 枚计重编号。剪切 $(x,y)\mapsto(x,x-y)$ 是行列式为 $-1$ 的整环面自同构，逆为 $(x,d)\mapsto(x,x-d)$，保持归一化 Haar。于是 $(x_n,d_n)$ 也是乘积 Haar 等分布。 [原频率分离及计重证明][haar] · [Hlawka 定理，Ford–Zaharescu §1][ford]

任取 $d_*\in\mathbb T$。取 $\eta_j\downarrow0$ 且 $0<\eta_j<1/2$，记 $J_j=\{d:\operatorname{dist}_{\mathbb T}(d,d_*)<\eta_j\}$。每个 $(0,\eta_j)\times J_j$ 和 $(1-\eta_j,1)\times J_j$ 都有正 Haar 面积和零面积边界，因而各含无限多个计重编号。每步选择高度严格超过上一步的零点，可分别构造 $x_{n_j}\to0^+$ 和 $x_{n_j}\to1^-$ 的序列，同时 $d_{n_j}\to d_*$。两侧都位于 $0<x<1$ 的光滑族；第二侧对应整周的负方向。原双钟坐标中的端点为 $(x,y)=(0,-d_*)$，包括上表全部五个见证。

用 $F_q(x,d)$ 表示该光滑族中 $D^+D^-$ 的最低本征值除以 $4\pi^2$。不可约性排除负手征核，且两手征的正谱由 $D^-$ 配对，所以这是内点最低正 Dirac 平方质量除以 $M_{\rm KK}^2$。固定度量上的碰撞定理对任一趋整周的相位序列抽取酉规范子序列，得到原点外同一对 $j=1$ 平坦角色。对每个固定谱序号，源文的谱比较用截断试探空间给出上界，用 Kato–Sobolev 小球质量界和 Rellich 紧性给出下界。若 $d$ 同时变化，先从短线圆紧致性取 $d\to d_*$，再选择收敛的局部实提升。平坦扭转系数随之收敛，谱比较仍成立。 [双侧碰撞解析证明 §§1、5–6][bubble] · [有限序号谱收敛 §§2–3][endpoint]

若两侧的联合收敛失效，可取一条误差始终大于某个正数的相位序列。五个表示有限，可取同一失败表示的子序列，再抽取上述收敛子序列。该表示的最低谱趋于 $f_q(d_*)$，而 $f_q(d)$ 连续，得到矛盾。故

$$
\lim_{\varepsilon\downarrow0}
\sup_{\substack{0<\operatorname{dist}(x,\mathbb Z)<\varepsilon\\d\in\mathbb T}}
\max_q |F_q(x,d)-f_q(d)|=0 .
$$

同一论证也适用于有限多个固定谱序号。特别地，两侧子序列上的五个内点质量下沿共同趋于同一个 $d_*$ 的五个端点下沿。反过来，沿任何趋碰撞的序列，若质量向量有极限，取 $d$ 的收敛子序列可见该极限属于这条端点曲线的像。

## 实际内谱的条件频率

对任一固定平方截止 $c$，设 $A_k(c)=\{d:\#\{q:f_q(d)\le c\}=k\}$。每个非零荷的距离函数分段仿射，且每段斜率非零，所以 $\{d:f_q(d)=c\}$ 有限或为空。令 $B_\delta(c)=\bigcup_q\{d:|f_q(d)-c|\le\delta\}$。两种集合都是有限个区间和点的并，且 $\mu(B_\delta(c))\to0$ 当 $\delta\downarrow0$，其中 $\mu$ 是归一化圆周 Haar 测度。

令 $I_\varepsilon=\{x:0<\operatorname{dist}(x,\mathbb Z)<\varepsilon\}$，$0<\varepsilon<1/2$。记 $P_{N,\varepsilon}(k;c)$ 为前 $N$ 枚零点中，$x_n\in I_\varepsilon$ 的编号里恰有 $k$ 个**实际内点**下沿 $F_q(x_n,d_n)\le c$ 的比例。对任意固定 $\delta>0$，取 $\varepsilon$ 充分小，使联合谱误差严格小于 $\delta$。在 $d_n\notin B_\delta(c)$ 时，五个通过判定逐个相同。因此实际事件的指标与端点事件指标之差的绝对值至多为 $\mathbf1_{B_\delta(c)}(d_n)$。

对每个固定的这种 $\varepsilon$，条带分母除以 $N$ 趋于 $2\varepsilon>0$。上面夹逼中所用的 $I_\varepsilon\times A_k(c)$ 和 $I_\varepsilon\times B_\delta(c)$ 边界皆为零面积，故其前 $N$ 枚频率的极限分别为 $2\varepsilon\mu(A_k(c))$ 和 $2\varepsilon\mu(B_\delta(c))$。除以条带分母，得到

$$
\mu(A_k(c))-\mu(B_\delta(c))
\ \le\ \liminf_{N\to\infty}P_{N,\varepsilon}(k;c)
\ \le\ \limsup_{N\to\infty}P_{N,\varepsilon}(k;c)
\ \le\ \mu(A_k(c))+\mu(B_\delta(c)).
$$

所以 $\varepsilon\downarrow0$ 后，两端的内层下、上极限都收敛到 $\mu(A_k(c))$。同一夹逼适用于只取一侧的条带，分母极限换成 $\varepsilon$。固定 $\varepsilon$ 时的内点水平集无需先证明为零面积。可能正好打中 $x=0$ 的编号由穿孔条件排除。对 $c=39/200$，上表给出六项极限。联合谱误差再取小于 $29/9800$，即可把“至多三个通过”提升为对充分窄穿孔条带内每个内点成立。

## 复算与适用范围

在 replay 目录执行以下命令。程序使用 Python 标准库的 Fraction，验证两条移位倒格的排除界，独立枚举五个见证处的格动量，重建全圆的极小值和闭窗分割。Python 3.12.13 实跑退出 0，标准错误为空。含末行换行的标准输出为 357 字节，SHA-256 为 `b8ce289b8a9c66e691ae6d4d4854df44cef475c2adfa5427c04c36faa8228f84`。 [可移植复算程序][replay]

~~~sh
python3 -B ch39-actual-zero-joint-collision-mass-floors.py
~~~

公开 ad85f436e 的端点谱文与本地输入字节一致，SHA-256 为 **ba5272a7f605d3a4b24fd4f66a6f7e5adf28af8a1f0e8a91ad51b42bf669069f**。同目录的原端点谱复算也实跑退出 0，核对了碰撞角色 $j=1$、自旋表和实例谱层。端点谱文与双侧碰撞证明提供谱收敛的分析输入，Haar 定理提供实际零点的子序列和条件频率。 [原端点谱复算][endpoint-replay]

上述结论适用于固定自旋、共同短线角色和几何 KK 谱。具体有限编号、命中速率、内点全局极小值及自旋的动力学选择仍待求证。第 39 章 §33.9 的规范与电弱、相互作用格点手征、味与质子、洛伦兹引力与暗能量四问仍开放，第一性原理闭合总账为 $0/4$。 [《量子计算的几何直觉》§33.9][book] · [《Omega 统一》§15 的四问][omega]

[endpoint]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad85f436e/experiments/ch39-omega-research/replay/ch39-instantonic-collision-twist-spectrum.md
[endpoint-replay]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad85f436e/experiments/ch39-omega-research/replay/ch39-instantonic-collision-twist-spectrum.py
[bubble]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad85f436e/experiments/ch39-omega-research/replay/ch39-cyclic-serre-integer-phase-bubbling.md
[rankfive]: https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md
[short]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad85f436e/experiments/ch39-omega-research/replay/ch39-hypercharge-from-native-short-flavor-line.md
[haar]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad85f436e/experiments/ch39-omega-research/replay/ch39-actual-zero-native-gauge-threshold-resonance-density.md#haar-面积就是实际编号密度
[ford]: https://doi.org/10.1515/crll.2005.2005.579.145
[book]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q1-action-and-ew
[replay]: ch39-actual-zero-joint-collision-mass-floors.py
