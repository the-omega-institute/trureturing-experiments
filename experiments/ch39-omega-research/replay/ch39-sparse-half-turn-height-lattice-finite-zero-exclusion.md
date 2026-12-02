# 半周高度格上的有限零点排除

固定原五塔模型的 KK 标尺与一圈能量，实际正黎曼零点编号 **1–7,230,353** 全部排除三支规范逆耦合的精确交汇。证书覆盖从首个候选起的 32,768 个半周高度，每个高度左右各 $10^{-8}$ 的闭区间都没有非平凡零点。这给实际零点前缀上的统一角距 $h>8.86\times10^{-11}$ 周，以及逆耦合极差 $\Delta>1.805\times10^{-15}$。全临界带结论使用 Platt–Trudgian 的已发表有限验证。[半周刚性 §6][rigidity] · [Platt–Trudgian 定理 1][pt]

## 1. 模型、候选高度与有限验证

沿用五步平坦度量、自旋 $0011$、1 TeV 中心输入和五座完整费米子塔的有限固有时一圈处方。固定 $M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}$ 和由中心输入确定的精确能量 $\mu_*=6.6994323374144089\ldots\times10^{14}\,\mathrm{GeV}$。对每个物理自对偶、荷三且具有保联络和保行列式的原生 $C_5$ 提升的光滑 $SU(2)$ 味联络，半周刚性强制精确交汇时差钟 $d=1/2\pmod1$。若 $h=\|d-1/2\|_{\mathbb T}$，则 $0<h<1/4000$ 时 $\Delta>230000h^2$，而 $h\ge1/4000$ 时 $\Delta>0.02$。第 12 与第 1090 枚实际零点各有更强的既有下界。[半周刚性 §6][rigidity] · [两编号证书 §5][doublet] · [实际 4096 枚编号覆盖 §4][cover] · [实际 257 枚零点前缀][prefix]

记 $g_m$ 为半周高度，记 $\tau_n$ 为按重数编号的第 $n$ 个实际正零点纵坐标。置

$$
\theta_D=\arccos(1-D/1734),\qquad
\delta=\theta_{804}-\theta_{724}>0,\qquad
g_m=\frac{(2m+1)\pi}{\delta}.
$$

原差钟 $d=\{-\delta\tau/(2\pi)\}$ 的半周条件等价于 $\tau=g_m$。首轮计算前登记 $m=0,\ldots,8191$ 和共同高度半径 $\epsilon=10^{-8}$。首轮单线程复算约用 2.54 秒，随后在计算新增点前登记扩展至 $m=32767$，沿用同一半径和点值算法。两个截止分别为 $g_{8191}+\epsilon$ 和 $T=g_{32767}+\epsilon$。扩展复算保留了首块逐行摘要。

Platt–Trudgian 的定理 1 给出精确验证高度 $3\,000\,175\,332\,800$，涵盖最低的 $12\,363\,153\,437\,138$ 个非平凡零点。论文摘要明确给出闭范围 $0<\gamma\le3\times10^{12}$，其中每个零点 $\beta+i\gamma$ 都满足 $\beta=1/2$。脚本采用这一较小上界，本次最高截止不足 $3.70\times10^6$。因此认证闭区间 $I_m=[g_m-\epsilon,g_m+\epsilon]$ 上的 $\zeta(1/2+it)\ne0$，即可排除 $I_m$ 上同高度的全部非平凡零点。[Platt–Trudgian，2021，DOI 10.1112/blms.12460][pt] · [作者存档中的定理 1][arxiv]

## 2. 从点值扩展到闭区间

令 $f(t)=\zeta(1/2+it)$，取 Cauchy 圆半径 $r=1/8$。首块取整数 Euler 截断 $L=10^6$，新增候选取 $L=4\times10^6$。在各自截止以下、从 $g_0-\epsilon$ 起的每个实中心 $t$，其复圆盘上的 $s=1/2+iz$ 满足 $3/8\le\sigma=\operatorname{Re}s\le5/8$、$|s-1|>1$、$|s|<L$。Euler 求和给出

$$
\zeta(s)=\sum_{n=1}^{L}n^{-s}
+\frac{L^{1-s}}{s-1}
-s\int_L^\infty \{x\}\,x^{-s-1}\,dx .
$$

可先在 $\sigma>1$ 对尾和分部积分，再延拓到 $\sigma>0$ 的非极点处。三项的模长依次至多 $\tfrac85 L^{5/8}$、$L^{5/8}$ 和 $\tfrac83 L^{5/8}$。首项用 $1+\int_1^L x^{-3/8}dx$ 控制，末项用 $0\le\{x\}<1$ 和 $|s|<L$。取首块 $B=30000$、新增段 $B=71000$，用整数不等式 $79^8L^5<(15B)^8$ 确认两组的和均小于各自的 $B$。Cauchy 估计给相应实区间上 $|f'|\le B/r$ 和 $|f''|\le2B/r^2$。

若 Arb 给出的 $|f(g_m)|$ 下界已严格超过 $B\epsilon/r$，积分导数即证 $I_m$ 零点为空。否则置 $D_m=[f(g_m+\epsilon)-f(g_m)]/\epsilon$，用复 Arb 包围差商。Taylor 积分余项给出 $|D_m-f'(g_m)|\le B\epsilon/r^2$。对任意 $|u|\le\epsilon$，再用同一余项得到

$$
|f(g_m+u)-f(g_m)|\le \epsilon |D_m|+2B\epsilon^2/r^2.
$$

从 $|f(g_m)|$ 的下界扣除对应的变动上界。正余量认证闭区间的两个端点和内部。高度和解析界用 160 位 Arb，复 ζ 点值用 96 位。FLINT 3.6.0 的 ζ 实现在较大高度切换至 Riemann–Siegel 算法。[FLINT 3.6.0 ζ 实现][flint-zeta] · [Riemann–Siegel 接口][flint-rs]

## 3. 点值与全临界带计数

下表的小数是向外取整至 $10^{-18}$ 网格的有理区间。每一行是确定高度的 ζ 点值证书。

| $m$ | 候选高度 $g_m$ 的区间 | $\lvert f(g_m)\rvert$ 的区间 |
| ---: | --- | --- |
| 0 | [56.425720700606502544, 56.425720700606502545] | [0.048733553769283041, 0.048733553769283042] |
| 21866 | [2467666.043399624175760182, 2467666.043399624175760183] | [0.000016348454346491, 0.000016348454346492] |
| 32767 | [3697859.606114247144226180, 3697859.606114247144226181] | [0.112180127679311340, 0.112180127679311341] |

格索引 $m=21866$ 处的模长是唯一最小值。其上端小于其他点统一下界 $0.000083371597629322$。32,668 个闭区间通过统一一阶界，另外 100 个用差商加二阶余项认证。所有闭区间上的 $|f(t)|$ 统一下界为 $0.000016310035073050$。

FLINT 的全临界带计数 $N(t)$ 按重数统计 $0<\operatorname{Im}\rho\le t$ 的非平凡零点。下表的高度端点是精确整数乘以 $2^{-48}$，按左、右顺序列出。程序严格夹住两个截止，并分别计算表中的两端计数。扩展截止两侧另各隔离一枚实际零点，用逐号定位和计数跳跃共同验证。[FLINT 全临界带计数][flint-count]

| 目标 | 左端分子 $a$ | 右端分子 $b$ | $N(a\,2^{-48})$ | $N(b\,2^{-48})$ |
| --- | ---: | ---: | ---: | ---: |
| 首块截止 $g_{8191}+\epsilon$ | 260201824806258571958 | 260201824806258571959 | 1603539 | 1603539 |
| 最后一枚计入 $\tau_{7230353}$ | 1040854938870108158462 | 1040854938870108158463 | 7230352 | 7230353 |
| 扩展截止 $T$ | 1040854946510286099171 | 1040854946510286099172 | 7230353 | 7230353 |
| 紧接的下一枚 $\tau_{7230354}$ | 1040855019429687897526 | 1040855019429687897527 | 7230353 | 7230354 |

计数差对应左开右闭区间 $(a\,2^{-48},b\,2^{-48}]$。两个截止行由单调性定出精确计数；两条实际零点行各跳一。末三行的高度包围严格依序且互不重叠。前缀按重数由一个全带计数给出，既覆盖第一枚实际零点，又避免对子区间或不同证书重复计数。

## 4. 统一角距与规范极差

对每个 $0<\tau\le T$，最近的半周高度可在已检块内取到。最低正候选 $g_0$ 比对应负候选 $-g_0$ 更近，且 $T$ 严格低于 $g_{32767}$ 和 $g_{32768}$ 的中点。相邻格高度间隔 $2\pi/\delta>2\epsilon$，闭区间互不重叠。对实际零点纵坐标 $\tau$，闭区间零点排除给出

$$
h(\tau)=\frac{\delta}{2\pi}\min_{m\in\mathbb Z}|\tau-g_m|
>\frac{\delta\epsilon}{2\pi}>8.86\times10^{-11}\ \text{周}.
$$

对 $h<1/4000$，半周刚性给 $\Delta>230000(\delta\epsilon/(2\pi))^2>1.805\times10^{-15}$。对 $h\ge1/4000$，刚性定理的 $0.02$ 更大。因此同一正下界适用于上述每个实际编号及每个满足模型前提的联络。更高处的精确半周命中及命中时的首钟曝光差仍待判定。按同一主联络、无事后拟合的验收，原书四问闭合数仍为 **0/4**。[半周刚性 §6][rigidity] · [《量子计算的几何直觉》§33.9][book] · [《Omega 统一》§15.3][omega]

## 5. 复算

在 replay 目录运行以下命令。复算读取并验证四份既有研究材料的 SHA-256。基线标识按派发记录，实际读取的本地字节由脚本中的独立摘要固定。数值复算使用本地 FLINT，无须下载零点数据。[派发基线][base] · [复算程序][replay]

~~~sh
python3 -B ch39-sparse-half-turn-height-lattice-finite-zero-exclusion.py
~~~

实测 Python 3.12.13、python-flint 0.9.0、FLINT 3.6.0，单线程约 9.88 秒，退出 0，标准错误为空。程序只输出一行 JSON。逐格记录按 $m$ 递增，以 $10^{-18}$ 网格向外取整高度、实部、虚部和模长，向下取整闭区间模长下界。每行 ASCII JSON 按键排序、分隔符无空格并含末尾 LF，程序将这些行流式送入 SHA-256。首块摘要与首轮独立运行一致。

| 数据 | 字节数 | SHA-256 |
| --- | ---: | --- |
| 首块 8192 条有向记录 | — | 6e9e237d74b690bee04777e656546978e94e948a5333747346dffe1195428cfc |
| 扩展 32768 条有向记录 | — | f4eca804358efa1a50e69eda4c74e3c14fe2212dd24461e77e17cc517fa07dd4 |
| 扩展运行标准输出，含末尾 LF | 2158 | 114f55fd0d2305df19b2c9c831973a788474a40d4fd648ec5249006f4326a6fc |

[rigidity]: ch39-fixed-energy-half-turn-rigidity-all-smooth-phases.md
[doublet]: ch39-two-surviving-ordinals-quaternionic-doublet-splitting.md
[cover]: ch39-actual-ordinal-cover-of-unknown-fixed-scale-phase.md
[prefix]: ch39-native-first-257-spin-gauge-arc-audit.md
[pt]: https://doi.org/10.1112/blms.12460
[arxiv]: https://arxiv.org/html/2004.09765v1#Thmthm1
[flint-zeta]: https://github.com/flintlib/flint/blob/v3.6.0/src/acb_dirichlet/zeta.c
[flint-rs]: https://flintlib.org/doc/acb_dirichlet.html#c.acb_dirichlet_zeta_rs
[flint-count]: https://flintlib.org/doc/acb_dirichlet.html#c.acb_dirichlet_zeta_nzeros
[base]: https://github.com/the-omega-institute/trureturing-experiments/tree/ab213f6a2ff2aae3d13d4604dbabff40f1ca3252/experiments/ch39-omega-research
[replay]: ch39-sparse-half-turn-height-lattice-finite-zero-exclusion.py
[book]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#153-四座精炼的开放问题路标
