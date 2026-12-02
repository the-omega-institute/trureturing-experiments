# 60 个实际零点足以排除原五塔近交汇编号为最低能量态

取书库 #5520 的原相邻步 Serre 族、五步度量、自旋 $0011$、1 TeV 规范中心输入和五座 Dirac 塔。对所有编号使用同一个正的 $M_{\rm KK}$、同一费米子势归一化和共同的局部重整化处方。令 $\mathbb T=\mathbb R/\mathbb Z$，以周为单位，圆距记为 $\operatorname{dist}(u,v)=\|u-v\|_{\mathbb T}$。实际非平凡零点的正纵坐标 $\gamma_n$ 按解析重数排列。令
$$
\vartheta_D=\arccos(1-D/1734),\qquad
(u_n,d_n)=\frac{\gamma_n}{2\pi}
  (\vartheta_{724}-\vartheta_{244},\vartheta_{724}-\vartheta_{804})\pmod 1.
$$
对稳定首钟 $u$，$A(u)$ 是原族给出的光滑、保联络 $C_5$ 等变、自对偶荷三 $SU(2)$ 味联络。写
$$
R(u,d)=\frac{V_F(A(u),d)-V_F(A(u),0)}{M_{\rm KK}^4},\qquad
R_n=R(u_n,d_n),\qquad E_n=B(u_n)+R_n,
$$
其中 $d$ 沿短线 $(0,0,1,-1)$，$V_F$ 是完整全固有时费米子一圈势。共同基线 $B$ 为预先固定的无量纲函数，表示各首钟的零角能量。以下结果适用于每个对圆距为 1-Lipschitz 的 $B$，也适用于只在稳定首钟上定义而满足同一个两点不等式的 $B$。[书库 #5520][book] · [相对势归一化][dd] · [稳定性和实际近交汇 §§1、6][adjacent]

**有限竞争证书。** 对每个这样的 $B$ 和每个稳定实际编号 $n$，若在某个匹配能标和某个共同可测固有时权重 $0\le H\le1$ 下，三支逆耦合极差 $\Delta_n\le0.0013$，则下表至少有一个编号 $m$ 使 $E_n-E_m>0.001$。这里 $E_m$ 在 $m$ 自身的 $A(u_m)$ 上计算。60 个编号均不超过 5088，全部稳定，且逐个满足 $\Delta_m>1.08486024$，此界对任意匹配能标和共同固有时窗口成立。低角证书的绝对积分界也允许把共同窗口的指示函数换成任意共同 $0\le H\le1$。物理能量差为 $M_{\rm KK}^4(E_n-E_m)$。[近交汇的统一势差][gap] · [低角的消尺度投影和绝对积分界][low]

~~~text
4603, 316, 1240, 4604, 4008, 2852, 1241, 3191, 756, 2853,
571, 2076, 2626, 572, 2077, 1042, 34, 2962, 3194, 4365,
397, 3774, 848, 4723, 398, 4126, 2405, 3539, 3540, 1863,
4127, 661, 850, 1650, 3307, 2185, 4484, 1140, 3890, 5088,
2739, 1441, 1652, 3309, 94, 3892, 4244, 3893, 483, 1969,
1443, 484, 1754, 3079, 4846, 3080, 1239, 753, 946, 2293
~~~

## 1. 小差钟的统一能量界

令 $q_*(w)=|w|^2-(\sum_{i=1}^4 w_i)^2/5$ 和 $k=w_3-w_4$。在普适覆盖上，味四元数结构使绕行系数为实，系数的绝对值由四倍自由核支配。二阶自旋角色令角差具有因子 $(-1)^k(\cos(2\pi q_rkd)-1)$。将 $1-\cos x\le x^2/2$ 代入全固有时相对行列式，并积分自由绕行核，得
$$
|R(u,d)|\le 240\pi^2 C\|d\|_{\mathbb T}^2
     \sum_{w\ne0}\frac{k^2}{q_*(w)^4},
\qquad C=\frac{3}{\sqrt 5\,\pi^8}.
$$
其中五塔的荷平方重数和为 $\sum_r m_rq_r^2=120$。这个界逐背景成立，可同时用于所有光滑 $A(u)$。[实绕行和二阶估计 §4][gap] · [全固有时势][dd]

把每类 $(w,0)$ 按共同整数平移取最小坐标为零。直径为 $j$ 的壳有 $(j+1)^5-2j^5+(j-1)^5=20j^3+10j$ 项。两极端坐标相差 $j$，其相对于平均值的两个平方之和至少为 $j^2/2$，故 $q_*\ge j^2/2$，又有 $|k|\le j$。枚举 $j\le12$ 的五元组，并以精确整数汇总每个 $5q_*$ 对应的 $k^2$。把整个前因子乘入，此段系数为 $7.25389780434657\ldots$。在格和自身的单位，尾部由递减函数的积分比较控制，
$$
\sum_{j>12}\sum_{\operatorname{diam}=j}\frac{k^2}{q_*^4}
\le 16\sum_{j>12}(20j^{-3}+10j^{-5})
\le \frac{160}{12^2}+\frac{40}{12^4}.
$$
有限和与尾界乘以前因子的总上界小于 $7.63$，所以 $|R(u,d)|\le7.63\|d\|_{\mathbb T}^2$。[整数壳计数与 Arb 检查][replay]

## 2. 编号、稳定性与开弧覆盖

程序从公开公式重算每个 $\gamma_m$ 的 Arb 球，在 $\gamma_m\pm2^{-30}$ 两侧核验全带计数分别为 $m-1,m$，并证明球内零点在临界线上。两侧计数点都低于 Platt–Trudgian 验证的有限高度 $3\times10^{12}$。余角降至 $u_m\in(0,1)$ 和 $d_m\in(-1/2,1/2)$，逐点严格验得 $|d_m|<1/40$。相邻步轨道的两两差为本原整向量，$0<u_m<1$ 保证五点互异。以首点 $(u_m,u_m,0,0)$ 减去 $j(4,3,2,1)/5$，用与原证书相同的标记周期矩阵、特征 $(1,1;1,0)$ 和带尾界的 1 级 theta 求和核验五个模长均严格正。每张除子在循环旋转下不变，所以这些检查覆盖全轨道。证书只用逐点认证的稳定性。低精度遴选只提供待核查编号。[有限高度 RH][pt] · [五张 theta 的稳定性检验][ordinals]

对每个 $m$ 定义开弧
$$
I_m=\{u:\operatorname{dist}(u,u_m)<\ell_m\},\qquad
\ell_m=0.0123-0.001-7.63\|d_m\|_{\mathbb T}^2.
$$
程序从外向球得到开弧两端，再在 $10^{-12}$ 周的有理网格上取严格内缩端点。给这些区间加上 $-1,0,1$ 周的整数平移，保留与 $[0,1]$ 相交的区间。按左端递增扫描，以严格重叠延伸右端。扫圈链使用 61 个区间提升，第 2293 号覆盖接缝的两侧，最小重叠或接缝余量为 $2002847/10^{12}$ 周。由此 $[0,1]$ 的两端及内部均落在某个提升开区间中。这一步只用精确整数比较。[逐号端点与覆盖复算][replay]

对稳定近交汇编号 $n$，公开势差给 $R_n>0.0123$。取一个满足 $u_n\in I_m$ 的表内编号。由同一基线的 Lipschitz 条件，
$$
\begin{aligned}
E_n-E_m
&\ge R_n-\operatorname{dist}(u_n,u_m)-7.63\|d_m\|_{\mathbb T}^2\\
&>0.0123-\ell_m-7.63\|d_m\|_{\mathbb T}^2=0.001 .
\end{aligned}
$$
表内每个 $m$ 都使用自己的光滑背景。比较 60 个真实编号已经足够，无需知道 $n$ 的值，也无需两枚零点实现相同首钟。该有限覆盖步骤独立于全高度 RH 和零点等分布。全高度 RH 的冻结声明确定零点实部，较早的倍高窗结论还使用独立的定量相位计数。[全谱势差][gap] · [冻结 RH][rh] · [Omega Math 的验证清单][omega-math] · [早先的实际编号渐近比较][asymptotic]

## 3. 基线的精确作用与原问题的缺口

对给定 $n$ 和这些已知 $R_m$，设 $F$ 为有限表。基线的最坏情形满足精确式
$$
\inf_{B\in\operatorname{Lip}_1}\max_{m\in F}(E_n-E_m)
=R_n-\min_{m\in F}\bigl(R_m+\operatorname{dist}(u_m,u_n)\bigr).
$$
每一项的下界来自 Lipschitz 不等式。取 $B(u)=\operatorname{dist}(u,u_n)$ 同时取到所有这些下界。若共同基线为常数，可以直接采用公开认证的第 237 号，那里 $|d_{237}|<0.001$，所以 $E_n-E_{237}>0.0123-7.63\times10^{-6}$。[第 237 号的计数与稳定性][ordinals]

仅假设连续性无法保证同一份有限表对所有基线都够用。公开的固定尺度近交汇盒给正密度实际编号，经 Haar 等分布，有限条垂线 $u=u_m$ 上的编号密度为零。因此存在稳定近交汇的 $n$ 使 $u_n$ 与全部表内首钟不同。可在有限点上给每个 $u_m$ 指定 $B(u_m)=0$，给 $u_n$ 指定 $B(u_n)<\min_m R_m-R_n$，再按圆周次序作分段线性延拓。所得单个连续 $B$ 使 $E_n<E_m$ 对全表成立。若要求 $m>n$，本表的最大编号只到 5088，覆盖证书没有提供后续竞争者。逐编号的固定盒可给更晚的见证，明确的后续编号上界需要单独的有限算术输入。[固定尺度近交汇盒与等分布][adjacent] · [逐编号的固定开盒][asymptotic]

从原主联络的作用推出能量选择，仍需给出共同归一化下的零角基线及其定量连续模、允许竞争的物理真空集合，并控制额外角依赖项在实际编号间的差。本文是既有模型内的书面推导与有限 Arb 证书，其物理前提由完整作用决定。[原统一问题][questions]

## 4. 复算

在公开包解压后的复算目录中运行下列命令。使用 Python 3.12.13 和 python-flint 0.9.0，单线程 256 位。程序核对所用公开源文和 theta 源码的 SHA-256。两种模式都执行严格区间和有理覆盖检查，所调用的公开 theta 源码在两种模式下都保留内部断言。

~~~sh
python3 -B ch39-finite-actual-zero-wilson-competitor-cover.py
python3 -B -O ch39-finite-actual-zero-wilson-competitor-cover.py
~~~

普通、优化和从 ZIP 解压复算的标准输出逐字节相同，退出 0，标准错误为空。标准输出含末行换行共 12873 字节，SHA-256 为 49c4557a209b946ae382f797445143412c4fc846bcc793c78ab3937457346dc5。[复算源码][replay] · [公开复算包][archive]

[book]: https://github.com/the-omega-institute/trureturing-books/pull/5520
[dd]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[gap]: https://github.com/the-omega-institute/trureturing-experiments/blob/e80690f984a26b2be14feb30e8d17df1eae92b85/experiments/ch39-omega-research/replay/ch39-arbitrary-matching-crossings-lose-to-zero-wilson-angle.md
[low]: https://github.com/the-omega-institute/trureturing-experiments/blob/90b9ac5426bcdad66bb4bedc57610057a8614903/experiments/ch39-omega-research/replay/ch39-small-wilson-angle-excludes-all-common-matching-windows.md
[ordinals]: https://github.com/the-omega-institute/trureturing-experiments/blob/1c11383be8ba9feb07d17f0279d163b035825bb7/experiments/ch39-omega-research/replay/ch39-zero-angle-ordinals-and-universal-gauge-spread.md
[adjacent]: ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md
[asymptotic]: ch39-actual-five-tower-matches-are-not-vacua.md
[pt]: https://arxiv.org/html/2004.09765v1#Thmthm1
[rh]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[omega-math]: https://github.com/the-omega-institute/trureturing-books/blob/268bda810e83a7ebea8c4aecd516c4a473396364/books/omega-math/zh/appendix-a.md#sec-om-appa-audit-checklist
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/268bda810e83a7ebea8c4aecd516c4a473396364/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q1-action-and-ew
[replay]: ch39-finite-actual-zero-wilson-competitor-cover.py
[archive]: ../ch39-omega-math-replay.zip
