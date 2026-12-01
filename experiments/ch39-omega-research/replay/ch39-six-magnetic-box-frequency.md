# 六个磁净三闭盒的正零点编号频率

固定原十九站双钟和六个闭矩形。令 $\gamma_n$ 为黎曼 $\zeta$ 函数正非平凡零点的纵坐标，按高度递增，每个零点按解析重数计。令 $A(N)$ 计前 $N$ 个编号的钟相位落入六盒并集的个数。则无条件地有
$$
\lim_{N\to\infty}\frac{A(N)}N
=p=\frac{272}{32768^2}=\frac{17}{67108864}
 \simeq 2.5331974\cdot10^{-7}.
$$
有限重放确定了 $1\le N\le3911214$ 上的整个 $A(N)$。最坏绝对频率误差恰为 $32791931/3010033876992$，在 $N=89706$ 取得。物理标签沿用固定参数闭窗内的证书。六盒均有单位荷 Wilson 磁净指数 $+3$，并对任意参考双角排除三支规范共同根。全环面证书还排除了同一模型中的所有联合命中。[全环面联合排除](ch39-newton-remainder-reference.md) 原四问仍开放。[a2fd1f8a 高度普查](https://github.com/the-omega-institute/trureturing-experiments/commit/a2fd1f8ac98eb9a4b2e4a258b984098671676f6c) · [dc2e54ca 首枚的有限素数证书](https://github.com/the-omega-institute/trureturing-experiments/commit/dc2e54cae52c7fa824337fa991c3a794bd0f307f) · [全参考角规范证书](https://github.com/the-omega-institute/trureturing-experiments/blob/fd028f331e69dc0ab5831a7608fc5c91c69105d7/experiments/ch39-omega-research/replay/ch39-magnetic-box-free-gauge.md)

## 闭盒与频率的算术条件

设 $D=32768$。下表端点均以 $1/D$ 周为单位。最窄的第一钟投影间隔为 $249/D$，六个第一钟闭投影因而两两严格分离。所有坐标离开环面接缝。相邻细格的公共边和角点属于闭盒，落在其中只记一次。闭盒并集的边界包含于有限条线段，Haar 测度为零。各盒的极限频率等于自己的格数除以 $D^2$。磁核正谱隙排除了核过零。公开两圈认证在重合质量阈值处合计跳项，并检查整个闭参数窗。[固定磁覆盖](ch39-free-torus-magnetic-cover.md) · [整盒证书](ch39-magnetic-box-free-gauge.md)

| 盒号 | 第一钟端点 | 第二钟端点 | 格数 |
| ---: | ---: | ---: | ---: |
| 0 | $[7677,7683]$ | $[7165,7171]$ | 36 |
| 1 | $[8796,8804]$ | $[24220,24228]$ | 64 |
| 2 | $[9053,9059]$ | $[24861,24867]$ | 36 |
| 3 | $[23709,23715]$ | $[7901,7907]$ | 36 |
| 4 | $[23964,23972]$ | $[8540,8548]$ | 64 |
| 5 | $[25085,25091]$ | $[25597,25603]$ | 36 |

写 $\theta_d=\arccos(1-d/1734)$，$\omega=(\theta_{724}-\theta_{244},\theta_{804}-\theta_{244})$，$(s_1,s_2)=\omega/(2\pi)$。第 $n$ 项为 $(s_1\gamma_n,s_2\gamma_n)\bmod 1$。取 $h\in\mathbb Z^2\setminus\{0\}$。对应 Weyl 频率是 $\lambda=h\cdot\omega$，需要逐个排除 $\lambda=0$。

三个相位 $z_d=e^{i\theta_d}$ 的有理实部是 $745/867,505/867,465/867$。虚部的平方分别为 $196664/867^2,496664/867^2,535464/867^2$。三组两两乘积的整数平方根分别为 $312531,324509,515699$，均未取到平方，因此三虚二次域各异。每个 $z_d+z_d^{-1}$ 都是非整数有理数，所以 $z_d$ 均为无限阶。令 $G$ 为三域的复合域的 Galois 群，$\chi_d$ 为各域的符号特征。若 $\prod_d z_d^{v_d}=1$，对所有 $\sigma\in G$ 施加 $\sigma$，将得到的等式以 $\chi_e(\sigma)$ 为幂相乘。不同特征正交，结果为 $z_e^{|G|v_e}=1$。于是三个 $v_e$ 都为零。在 $\lambda=0$ 时，$v=(-h_1-h_2,h_1,h_2)$ 给出上述乘积关系，矛盾。这个检验只用三种特征彼此不同，允许它们之间有乘法关系。书中的冻结分离定理还给出 $|\lambda|\ge (128\cdot1734^{32\|h\|_\infty})^{-1}$。[公开双钟的算术独立性](ch39-dilated-zero-phase-independence.md#双钟字符频率) · [书中显式频率分离](https://github.com/the-omega-institute/trureturing-books/blob/main/books/omega-unification/zh/ch07-chiral-three-generations.md#thm-ou-ch07-two-clock-frequency-separation)

## 逐字符的零点平均

令 $Z(T)=\#\{\rho:0<\operatorname{Im}\rho\le T\}$，按重数计。负 $\lambda$ 的和由正频率共轭得到。对固定 $\lambda>0$，取 $x=e^\lambda>1$。Landau 公式 (1.1) 给出
$$
\sum_{0<\operatorname{Im}\rho\le T}x^\rho
=-\frac{T}{2\pi}\Lambda(x)+O_x(\log T),
$$
其中 $\Lambda(x)$ 在正整数素幂以外为零。即使保留 $O_x(T)$ 的素幂项，除以 $Z(T)\sim T\log T/(2\pi)$ 也趋于零。在本例，对任何非零 $\lambda$，$e^{|\lambda|}$ 实际上无法等于素幂。若 $e^{|\lambda|}=p_0^k$，则 $e^{i|\lambda|}=(p_0^k)^i$ 由 Gelfond–Schneider 定理为超越数，而它是三个 $z_d$ 的整数幂积，矛盾。这里只用固定频率的精确共振排除，实际有限高频模式仍可能很接近素幂。[Landau 公式见 Ford–Zaharescu 式 (1.1)](https://arxiv.org/pdf/math/0405459v2) · [Gelfond–Schneider 定理](https://mathworld.wolfram.com/GelfondsTheorem.html)

- 公开的规范—汤川正下密度和壳弧积分采用临界线上的 Landau 路径。临界线结论使 $x^{\rho-1/2}=e^{i\lambda\gamma}$，因此这里的固定字符和在该结论下为 $O_h(\log T)$。书库的冻结临界线定理提供了这一前提。那些物理证书另用固定参考塔、指定相位区域等条件，此处只使用其中关于原两钟的算术结论。[规范—汤川密度](ch39-joint-gauge-yukawa-rh-density.md#从环面面积到实际编号) · [原壳弧积分](ch39-零点与标准模型规范群积分.md#同一壳上有二十二个独立频率) · [冻结临界线声明](https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json)
- 无条件路径用 Ford–Zaharescu 引理 2。对 $0\le u\le 1/2$，右偏移至少 $u$ 的零点数至多为 $C T\log T\,e^{-u\log T/4}$。该引理的计数含正负纵坐标，限制为正纵坐标仍是上界。函数方程与共轭将 $\beta+i\gamma$ 映到 $1-\beta+i\gamma$，保持重数。令 $v=|\beta-1/2|$，同高配对使 $x^{\rho-1/2}$ 与 $e^{i\lambda\gamma}$ 的总差至多为 $\sum_\rho(\cosh(\lambda v)-1)$。对尾计数积分，并用 $\lambda\sinh(\lambda u)\le\lambda^2 u e^{\lambda u}$，当 $0<\lambda\le(\log T)/8$ 时总差为 $O(T\lambda^2/\log T)$。每个固定 $\lambda$ 最终满足这一范围，故无条件字符均值也趋零。这里使用引理 2 和反射估计，Ford–Zaharescu 定理 1 对测试函数的绝对连续性条件无需施加于闭盒示性函数。[引理 2、式 (3.8) 与式 (1.6)](https://arxiv.org/pdf/math/0405459v2)
- 公开的倍号独立性定理取 $s=1,r_1=1$ 也直接适用。它按重数取全部正纵坐标。正倍率与倍率两两不同的条件此时自动满足，且 $\lfloor r_1n\rfloor=n$。证明使用同编号平滑高度的均方替换。这里的两个钟共用同一枚零点。Weyl 判据需要所有整数对的混合字符，而边缘各自等分布不足以给出二维面积。[倍号独立性的同编号情形](ch39-dilated-zero-phase-independence.md)

Weyl 判据将这些字符结论转成二维 Haar 等分布。闭盒边界的频率为零，可用连续上、下包络夹住所选闭盒的示性函数。如有某个零点正好落在一条边上，它仍按闭盒定义计。若任意正高度同时使两坐标恰为有理周数，则 $s_2/s_1$ 等于两个非零有理提升之比，与上述频率独立性矛盾。因此轨迹与盒角没有交点。最后，由 Riemann–von Mangoldt 公式，任一高度的重数至多为 $Z(T+1)-Z(T-1)=O(\log T)$。在 $T=\gamma_N$ 处改成恰好前 $N$ 个编号，至多删掉 $O(\log T)$ 项，归一误差为 $O(1/T)$。这一步允许同高简并。

## 矩形误差与有限编号范围

可以给出带隐含常数的渐近界。用 Ford–Zaharescu 引理 1 的一致公式。其最近素幂主项除以 $\sqrt x$ 后的模为 $O(T)$，因为 $|\int_0^T e^{it\log(x/n_x)}dt|\le T$，且最近素幂 $n_x\le2x$，所以 $\Lambda(n_x)/\sqrt x$ 有界。对 $H\le\log T/(128\log1734)$ 与 $0<\|h\|_\infty\le H$，频率分离给 $1/|\lambda|\le128T^{1/4}$。由 $0<\omega_1,\omega_2<\pi$ 还有 $x\le T^{1/4}$。引理 1 的余项除以 $\sqrt x$ 后为 $O(T^{1/4}\log^2T)$。所以临界线结论下，整个截断频带的归一字符和为 $O(1/\log T)$。无条件时加上前节的反射，得到 $O(1/\log T+H^2/(\log T)^2)$。这一频带满足 $|\lambda|\le(\log T)/8$。[一致 Landau 公式，引理 1](https://arxiv.org/pdf/math/0405459v2)

二维 Erdős–Turán–Koksma 界含截断项 $O(1/H)$，字符权为 $1/(\max(1,|h_1|)\max(1,|h_2|))$，其总和为 $O(\log^2(2H))$。任意盒由四个以原点为角的盒作差得到。闭盒端点可从外用半开盒逼近，对有限样本仍适用同一界。对六盒相加，临界线情形取 $H=\lfloor\log T/(128\log1734)\rfloor$，得到 $O((\log\log T)^2/\log T)$。无条件情形取 $H=\lfloor(\log T)^{2/3}\rfloor$，它最终在允许频带内，得到 $O((\log\log T)^2/(\log T)^{2/3})$。将 $\log T$ 换为 $\log N$ 保持这两个阶，因为 $Z(T)\sim T\log T/(2\pi)$。这些渐近估计的常数与起算高度未在这里数值化。

有限误差采用实际零点计数。由整数圈数枚举完整覆盖六盒在三个有限闭高度段的原像。每个候选用双钟斜率的 $2^{-96}$ 有理夹界判别。外区间分离即排除，保留窗的入端上界严格低于出端下界。每窗用四个 $2^{-64}$ 有理护栏 $a<L<b<c<R<d$，Arb 验证 $Z(a)=Z(b)\le Z(c)=Z(d)$，故闭窗计数恰为 $Z(c)-Z(b)$，同时排除窗端上的零点。相邻外护栏严格分离。全局高度切点在两侧 $2^{-64}$ 的计数一致，共享切点既没有零点也没有穿越窗。四个正例另取编号零点球，定位到指定盒与细格的严格内部，并验证 $\zeta'$ 的模有正下界。计数增量都是一，所以四枚都是简单零点。第一公开段与第二钟独立枚举的整数圈数逐条相同，第二公开段的圈数与四护栏逐条等于预登记表。首枚的四个护栏分子与计数也逐项等于 dc2e54ca 的有限素数证书。[第一段计数证书](ch39-complete-height-magnetic-box-census.md) · [固定第二段护栏](https://github.com/the-omega-institute/trureturing-experiments/blob/41e8565f3575e93f26d6d8885fac59150a436d7a/experiments/ch39-omega-research/replay/ch39-magnetic-next-band-forecast.md) · [第二段公开揭示](ch39-magnetic-next-band-reveal.md) · [Arb 计重接口](https://flintlib.org/doc/arb.html#c.arb_zeta_nzeros)

| 高度范围 | 逐号范围（含两端） | 连续闭窗数 | 实际命中 / 编号总数 | 频率减 $p$ |
| --- | --- | ---: | ---: | ---: |
| $[0,60000]$ | 1–77,963 | 7 | $0/77963$ | $-17/67108864$ |
| $[60000,2^{20}]$ | 77,964–1,839,931 | 177 | $4/1761968=1/440492$ | $14905125/7390229430272$ |
| $[2^{20},2^{21}]$ | 1,839,932–3,911,214 | 171 | $0/2071283$ | $-17/67108864$ |
| 两个公开高度段合并 | 77,964–3,911,214 | 348 | $4/3833251$ | $203270189/257245120036864$ |
| 从第 1 枚累计 | 1–3,911,214 | 355 | $4/3911214=2/1955607$ | $100972409/131238564200448$ |

四次累加分别发生在 89,706、897,428、1,117,804、1,558,711，盒号依次为 3、0、3、3。第一公开段的频率是 $p$ 的约 8.962 倍。累计至第 3,911,214 枚时是约 4.037 倍。对每个 $N\le3911214$，精确计算 $A(N)=\#\{k\in\{89706,897428,1117804,1558711\}:k\le N\}$。在每段计数恒定的编号区间，$A(N)/N-p$ 非增，枚举区间首尾便得到从 $-p$ 到 $32791931/3010033876992$ 的锐利范围。单靠这四枚还可推出一个更远的必要条件。若要求对所有 $N\ge N_0$ 都有 $|A(N)/N-p|\le p$，则 $N_0\ge\lceil 2/p\rceil=7895161$。因为从第 1,558,711 枚起已有 $A(N)\ge4$，在更小的 $N<2/p$ 上必有 $A(N)/N>2p$。该下界对未来增加命中也成立，尚无满足这项全尾误差要求的具体 $N_0$ 上界。

## 进入次数与零点编号数

连续轨迹单调穿过每个提升矩形。记一个盒的周数宽高为 $w,h$。从左边入盒时，第一钟到达左边的高度为 $(k+x_0)/s_1$，第二钟在这些高度构成步长 $s_2/s_1$ 的圆周旋转。该比为无理数，用几何级数与 Weyl 判据，第二钟落在长为 $h$ 的入边的比例趋于 $h$。左边的候选高度率为 $s_1$，入盒率为 $s_1h$。底边同理给 $s_2w$。正高度无角点，同一弧只算一次入口，截断高度端点最多改动常数项。故到高度 $T$ 的连通窗数满足
$$
V(T)\sim \nu T,\qquad \nu=40(s_1+s_2)/32768 \simeq 0.00017094636.
$$
实际编号分母满足 $Z(T)\sim T\log T/(2\pi)$，于是 $V(T)/Z(T)\sim 2\pi\nu/\log T$，每窗平均的计重命中数 $A(Z(T))/V(T)\sim p\log T/(2\pi\nu)$。例如第一公开段的 $4/177$ 表示该段有零点的窗占比，该段四个正窗恰各含一枚。这样的数值使用连续轨迹连通分量作分母。

在冻结临界线结论下还可证明，含零点的窗占比最终趋于 $1$。由 Littlewood 界 $S(t)=O(\log t/\log\log t)$，对每个固定 $\delta>0$，足够高处的任意长度 $\delta$ 开区间均有零点。取 $\delta$ 小于所有矩形的两条穿越边长除以相应钟速。一个从左边入盒的窗若短于 $\delta$，其入边相位必落在顶端长 $s_2\delta$ 的一段。底边的对应长度为 $s_1\delta$。仍由两条无理旋转，六盒短窗数除以 $T$ 的上极限至多 $12s_1s_2\delta$。长窗在足够高处必含零点。最后令 $\delta\downarrow0$，则空窗数除以 $V(T)$ 趋零。以上比较均来自同一条确定轨迹及零点计数。[Littlewood 界的显式形式，定理 1](https://arxiv.org/pdf/1503.00955)

## 重放

在公开复算包解压目录运行。使用现有公开磁覆盖标准输出，其 SHA-256 为 538e2d384765cac0486428b6950e0cd8961d8cbf616a11baff6d5c4bb11409be。程序用 Python 3.12.13、python-flint 0.9.0、192 位 Arb 与单线程。输出 JSON 的按高度顺序排列的窗号、护栏及四端计数的紧凑数组摘要为 1d0e71fba1071beb6d65dc37568be535b360576adfc0c690df7e2a6e5518f004。[固定输入的生成入口](ch39-free-torus-magnetic-cover.md#重放) · [本次复算程序](ch39-six-magnetic-box-frequency.py)

~~~sh
python3 -B ch39-six-magnetic-box-frequency.py magnetic-cover.jsonl
~~~
