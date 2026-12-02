# 从第 138053051 枚起的全物质角激发能前缀排除

在原五座 Dirac 味塔、自旋 $0011$、两档 168 个周期味单态复标量分量、零标量 VEV 和固定 $M=M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}$ 的模型内，取实际正非平凡 $\zeta$ 零点的任意计重前缀 $1\le n\le N$，其中 $N\ge138053051$。在首钟稳定的候选中，按各自联络的零角归一化，极小化完整一圈物质角激发能。**每个极小候选在整个 $\mu\in[10^{13},10^{15}]\,\mathrm{GeV}$ 和 $y_t(1\,\mathrm{TeV})\in[0.8573,0.8659]$ 上都有三支逆耦合极差 $\Delta>0.00118$**。规范流使用共同热权的两圈规范方程及一圈标准模型顶流，三支 1 TeV 初值取 $(0.467453,0.63811,1.0583)$。第 406099704 枚是这两个有效锚之间唯一的新小角命中，并在首次纳入时唯一极小。[场表与原方程][model] · [一亿前缀排序][old-energy] · [全尺度低角界][low-flow]

## 两个锚与闭窗覆盖

令 $\theta_s=\arccos(1-s/1734)$，$\alpha=(\theta_{724}-\theta_{244})/(2\pi)$，$v=(\theta_{804}-\theta_{724})/(2\pi)>0$。在高度 $\gamma_n$ 取首钟 $u_n=\{\alpha\gamma_n\}$ 和短线差钟 $d_n=k_n-v\gamma_n$，其中 $k_n$ 为最近整数。对 $\rho=5.30\times10^{-9}$，条件 $|d|\le\rho$ 等价于高度落在某个闭窗 $I_k=[(k-\rho)/v,(k+\rho)/v]$。由于 $\rho<1/2$，此时整数 $k$ 唯一。冻结声明 $\texttt{GRH.riemannHypothesis}$ 给出全部非平凡零点的临界线定位，用于把临界线上的排除传给全临界带。实际编号与简单性来自下述有限算术。[《OMEGA MATH》][omega] · [冻结声明][rh]

高度 $T=10^8$ 在 $k=886120,886121$ 的两个闭窗之间。此严格间隔对较宽的半径 $5.78\times10^{-8}$ 也成立，故覆盖与旧普查直接拼接。初段的起始窗为 $k=0$ 的正半段，$k=-1$ 的右端低于 0。$N_\zeta(0)=0$，而在 $T-2^{-72},T,T+2^{-72}$ 上全临界带计重数都是 $248008025$。初段固定修订的 886121 个闭窗重放得到 17 枚，第一、第二小角编号分别为 $138053051,72129444$，其余初段编号都有 $|d|>5.408\times10^{-9}$。[初段完整普查][old-census]

在 $T$ 之后重放了 $k=886121,\ldots,1409036$ 的 **522916** 个闭窗。最大中心小于 $160000006$。在 $|s-(1/2+ik/v)|=1/4$ 上，$\Re s\ge1/4$ 且 $|s-1|\ge1/4$。取整数 $L=\lceil k/v\rceil+3$，则 $|s|<L\le160000010$。一次 Euler 求和给有限和、积分项和余项三项模界 $1+(4/3)L^{3/4}$、$4L^{3/4}$、$4|s|L^{-1/4}$，和小于 $12(160000010)^{3/4}$。因此在 $h=\rho/v$ 的高度偏移内，$\zeta(s_0)+ix\zeta'(s_0)$ 的余项模至多 $12(160000010)^{3/4}(4h)^2/(1-4h)$。用 112 位 Arb 先直接包围复值，再用这个含二阶及以上余项的一阶展开。两次包围都含零时，用严格外包闭窗的精确二进端点比较全零点计数。[闭窗算法的初段推导][old-census] · [本段逐块复算][replay]

| 窗的判定方法 | 窗数 |
| --- | ---: |
| Arb 直接排除 | 495743 |
| Cauchy 余项排除 | 27126 |
| 外包端点计数 | 47 |

唯一计数有增量的是 $k=1409036$，外包端点为

$$
\frac{[733312234662234662248349018,\ 733312234662240178863758685]}{2^{62}},
\qquad (N_\zeta(a),N_\zeta(b))=(406099703,406099704).
$$

两个端点的 Hardy $Z$ 符号为 $(+,-)$。异号二分后，整个高度盒严格在原闭窗内部，也严格低于 $k=1409037$ 的闭窗左端。因此该窗恰含第 406099704 枚，单重，测得 $\gamma_{406099704}\simeq159011743.5861995000066$，且 $6.01062861\times10^{-10}<d<6.01062865\times10^{-10}$ 周。其首钟约为 $0.0806560450219853$，先前锚的首钟约为 $0.4740911216124751$。两者同属稳定紧集 $K=\{u\in\mathbb R/\mathbb Z:\operatorname{dist}(u,\tfrac12\mathbb Z)\ge 1/50\}$。因此可在所有原稳定首钟上最小化，也可预先用同一个含两锚的稳定紧集筛选候选。[首钟的精确稳定域][stable] · [第二锚独立护栏][new-energy] · [区块记录][record]

## 三段前缀的书面证明

写 $e=(0,0,1,-1)$、$F_u(d)=[V_{A(u)}(de)-V_{A(u)}(0)]/M^4$。同一场表对所有稳定 $u$ 有 $F_u(0)=F'_u(0)=0$。在 $|d|\le r=93.49\times10^{-9}$ 上可用曲率常数 $\ell=4.25661$、$h_F=33.88854$，给出 $\ell d^2/2\le F_u(d)\le h_Fd^2/2$。全圆另有 $F_u(d)\ge0.0081858d^2$，其中 $d$ 取半周内代表。两个锚分别有 $|d|<a_1=1.874\times10^{-9}$ 和 $|d|<a_2=6.011\times10^{-10}$。对 $i=1,2$，锚的能量严格小于 $h_Fa_i^2/2$，该值小于 $0.0081858r^2$。所以任何纳入该锚的前缀，其极小候选落在近段，而且 $|d_{\min}|<\sqrt{h_F/\ell}\,a_i$。这两项严格小于 $5.30\times10^{-9}$ 和 $1.70\times10^{-9}$。[全圆界及曲率][old-energy] · [第一锚的统一角界][first-angle] · [第二锚的能量比较][new-energy]

1. 若 $138053051\le N\le248008025$，第一锚在全初段稳定候选中唯一极小。其他编号的能量严格超过它的 $1.04603$ 倍，故删去后缀仍由它胜出。
2. 若 $248008025<N<406099704$，第一锚限制所有极小候选至 $|d|<5.30\times10^{-9}$。相邻闭窗普查排除了这段的每枚新编号，因此仍由第一锚唯一胜出。在整个顶输入带上，该编号优化 $\mu$ 后的极差落在 $(0.0088425,0.0089509)$。这条界也覆盖第一段。[逐顶输入的最优尺度证书][old-flow]
3. 若 $N\ge406099704$，第二锚将所有极小候选限制至 $|d|<1.70\times10^{-9}$。在 $N=406099704$ 时，这一角界排除了第一锚，之前的其他编号也均在角界之外，因此第二锚在交接处唯一胜出。更长前缀允许新的极小候选及并列。$|d|\le1.874\times10^{-9}$ 的现有规范流闭窗覆盖其中每个候选，给出全尺度、全顶带的 $\Delta>0.00118$。[低角闭窗的全尺度证书][low-flow]

证明给出了上述起点与唯一交接编号。更早前缀的统一排除起点仍待确定。绝对一圈物质势还含每个背景自己的 $V_{A(u)}(0)$，其跨联络比较需要共同减除下的基线。第 39 章的共同作用还需要决定味联络、场表、相互作用、Wilson 角与径向变分。冻结 RH、有限算术与固定模型中的规范流分别提供这条排除中的临界线、实际编号与物理窗口证据。[绝对势输入][new-energy] · [全圆径向判定][radial]

## 复算

在本目录使用 Python 3.12.13、python-flint 0.9.0 与 FLINT 3.6.0。主命令重新生成本段全部 64 个有序区块及两锚的高度、首钟与差钟区间。区块的范围为左闭右开整数区间。每窗按整数顺序给摘要输入追加一个 ASCII 字节 $D$ 或 $T$，或者追加一行含两个计数的 ASCII 字符串 C。区块摘要和保留的护栏均逐块与独立运行结果一致。进程参数仅分配本地算术区块，程序等待全部计算结束后才输出。[程序][replay] · [确定性区块记录][record]

~~~sh
python3 -B -O ch39-two-fixed-mass-all-prefix-minimum.py --processes 6 > /tmp/ch39-all-prefix.json
cmp /tmp/ch39-all-prefix.json ch39-two-fixed-mass-all-prefix-minimum.json
~~~

初段和物理输入使用各链接固定版本目录中的既有入口。第一条复算完整的初段闭窗，第二条核对两段共用的曲率、全圆界和初段能量排序，后两条重放各自的全尺度规范结论。[初段][old-census] · [能量][old-energy] · [第一锚规范流][old-flow] · [低角规范流][low-flow]

~~~sh
python3 -B -O ch39-periodic-scalars-hundred-million-nearest.py --jobs 1
python3 -B -O ch39-hundred-million-full-matter-angle-minimum.py
python3 -B -O ch39-two-fixed-mass-hundred-million-scale-minimax.py --ordinal 138053051
python3 -B -O ch39-two-fixed-mass-all-scale-low-angle.py
~~~

[replay]: ch39-two-fixed-mass-all-prefix-minimum.py
[record]: ch39-two-fixed-mass-all-prefix-minimum.json
[model]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[stable]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-adjacent-serre-real-phase-separation.md
[old-census]: https://github.com/the-omega-institute/trureturing-experiments/blob/7fe79f9f661c9a912b0e4032456c2ff514ee2810/experiments/ch39-omega-research/replay/ch39-periodic-scalars-hundred-million-nearest.md
[old-energy]: https://github.com/the-omega-institute/trureturing-experiments/blob/d5926150d5ed679d80ecd62dbaf843f1b45b9e6d/experiments/ch39-omega-research/replay/ch39-hundred-million-full-matter-angle-minimum.md
[first-angle]: https://github.com/the-omega-institute/trureturing-experiments/blob/66da8cc6e17acdf5c7e68399cdc69f62dbc3b92d/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-prefix-angle-obstruction.md
[old-flow]: https://github.com/the-omega-institute/trureturing-experiments/blob/0180ce8bf28e16e3db4e33bfe1b39d9a16a88148/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-hundred-million-scale-minimax.md
[low-flow]: https://github.com/the-omega-institute/trureturing-experiments/blob/c837646511f50ffa8ce4a56e71502d0f372b0c4a/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-all-scale-low-angle.md
[new-energy]: https://github.com/the-omega-institute/trureturing-experiments/blob/61428a3130aab833f4d219372b55f739b693ce02/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-all-scale-prefix-minimum.md
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
