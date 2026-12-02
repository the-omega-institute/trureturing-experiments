# 实际零点标签的 Gibbs 计数与居中泊松制备

在原双钟两素数的开放规范带内，实际编号的等权 Gibbs 总和在每个正标签温标都发散。采用《OMEGA UNIFICATION》第 3 章的居中泊松制备后，下有界能量给出可归一的分布，并在每个正温标至少有一个最大质量编号。在原五塔与十九点迹的相对势中，第 8,533,062,591 枚是合格见证。取泊松宽度 \(a=1/2\) 与标签温标 \(\Theta=M^4\tau\)，所有最大质量编号的高度都低于 \(17{,}000{,}000{,}000\)。[开放规范带的降能结果][open] · [第 3 章泊松制备][book-poisson] · [复算程序][script]

## 等权计数的极限

将 ζ 的正非平凡零点纵标 \(\gamma_n\) 按高度及解析重数排列。每个编号计一份，即使两个编号对应同一高度。令 \(x_n=(u_n,d_n,z_{2,n},z_{3,n})\) 为原双钟与两枚未旋转素数钟的相位。冻结经典 RH 给出临界线位置。原弧与素数的非零字符频率证明、固定频率 Landau 公式和 Riemann–von Mangoldt 计数给出 \(x_n\) 对四维环面的归一化 Haar 测度 \(\mu\) 的等分布。下文也适用于该等分布证明所覆盖的任意固定有限素数集。[《OMEGA MATH》][omega] · [冻结 RH][rh] · [逐字符与计数证明][haar]

设 \(D\) 为验收域，\(A=\{n:x_n\in D\}\)，\(E_n=E(x_n)\) 为合格编号的有限能量。固定壳统计参数及物理模型，\(\Theta>0\) 是另行指定的标签温标，单位与 \(E_n\) 相同。若 \(D\) 含一个非空开盒 \(Q\) 且 \(E\le U\) 于 \(Q\)，则

$$
Z_N(\Theta)=\sum_{\substack{n\le N\\n\in A}}e^{-E_n/\Theta}
\ge e^{-U/\Theta}\bigl(\mu(Q)N+o(N)\bigr).
$$

开盒边界为 Haar 零测，\(\mu(Q)>0\)，故 \(Z_\infty(\Theta)=+\infty\)。这只用到盒内能量上界。对任一固定编号，其截断概率趋于零，任一有限前缀的概率也趋于零。全体编号上的任何概率测度都至少有一个正质量单点，所以这些截断分布在离散编号空间没有概率弱极限。

若 \(E\) 在 \(D\) 上连续且有界，并且 \(\mu(\partial D)=0\)，将 \(1_D e^{-E/\Theta}\) 在 \(D\) 外取为零。这个函数有界且只可能在 \(\partial D\) 上不连续。因此等分布给出

$$
\lim_{N\to\infty}\frac{Z_N(\Theta)}{N}=\int_D e^{-E(x)/\Theta}\,d\mu(x).
$$

分母 \(N\) 计全部正编号。积分因 \(Q\) 而严格为正。对任意连续相位读出乘以上述被积函数应用同一论证，截断相位分布弱收敛至 Haar 密度 \(1_D e^{-E/\Theta}/\int_D e^{-E/\Theta}\,d\mu\) 对应的概率测度。原规范带的严格余量给出开盒。对整个验收域应用积分公式时，需要另检验其边界零测与能量有界性。[原开盒构造][open]

## 居中制备和有限 MAP 搜索

第三章的带符号归一常数是 \(Z_a(0)=\Re[\xi'(1/2+a)/\xi(1/2+a)]\)。将书中每对正负编号折叠到其正编号上，得到全谱先验

$$
w_n=\frac{2a}{Z_a(0)(a^2+\gamma_n^2)}.
$$

解析重数已由编号计入。同高的多个编号各自获得一份 \(w_n\)。Riemann–von Mangoldt 的 \(N(H)=O(H\log H)\) 给出 \([2^k,2^{k+1})\) 中未归一权重之和 \(O((k+1)2^{-k})\)，故任意固定 \(a>0\) 的全谱权重可求和。在 \(a=1/2\) 时，由 \(\zeta(s)=(s-1)^{-1}+\gamma_{\rm E}+O(s-1)\) 与 \(\psi(1/2)=-\gamma_{\rm E}-2\log2\)，对 \(\xi(s)=s(s-1)\pi^{-s/2}\Gamma(s/2)\zeta(s)/2\) 取对数导数得

$$
Z_{1/2}(0)=\frac{\xi'(1)}{\xi(1)}=1+\frac{\gamma_{\rm E}}2-\frac{\log(4\pi)}2
=\lambda_1,\qquad w_n=\frac{1}{\lambda_1(1/4+\gamma_n^2)}.
$$

这给出第三章所列正负两份合计的概率。若分开保留正负带符号编号，每份取上述质量的一半。[第三章归一式][book-poisson] · [宽度 \(1/2\) 的配对质量][book-half]

设 \(A\ne\varnothing\)，并给出对全部合格编号都成立的下界 \(L\le E_n\)。则 \(0<Z^{\rm P}(\Theta):=\sum_{n\in A}w_n e^{-E_n/\Theta}\le e^{-L/\Theta}\)。取一个合格编号 \(i\)。所有质量至少等于 \(i\) 的编号 \(n\) 满足

$$
\begin{aligned}
\frac{e^{-L/\Theta}}{a^2+\gamma_n^2}
&\ge \frac{e^{-E_n/\Theta}}{a^2+\gamma_n^2}
\ge \frac{e^{-E_i/\Theta}}{a^2+\gamma_i^2},\\
\gamma_n^2&\le (a^2+\gamma_i^2)e^{(E_i-L)/\Theta}-a^2.
\end{aligned}
$$

搜索域因此是有限高度内的全部合格编号，包含 \(i\) 及所有可能并列者。有限域的最高分也是全域最高分，故最大单点质量必达。可用经认证的 \(\gamma_i\) 与 \(E_i\) 上界向外放大截止。实际求出并证明唯一编号仍需判定截止内的验收和最高分比较。

## 低温与对数高度成本

固定同一组能量和任意固定的、逐编号严格为正的可求和制备 \(w_n\)。令 \(m=\inf_{n\in A}E_n>-\infty\)。若 \(m\) 无实际编号取得，则对任一含合格编号的有限前缀，取其中能量最低者 \(j_*\)。存在固定合格编号 \(k\) 使 \(E_k<E_{j_*}\)，所以 \(k\) 位于前缀之外。原开放规范带还给出这样的一组正下密度后继。写 \(s_n=w_ne^{-E_n/\Theta}\)，对前缀内所有合格 \(j\) 都有

$$
\frac{s_j}{s_k}\le
\frac{w_j}{w_k}\exp[-(E_{j_*}-E_k)/\Theta]\longrightarrow0.
$$

因此温标充分小时，所有 MAP 编号都在该前缀之外，该前缀的总质量也趋于零。给定 \(\varepsilon>0\)，取固定 \(k\in A\) 使 \(E_k<m+\varepsilon/2\)。用分母中的 \(k\) 项给出

$$
\Pr_\Theta(E_n\ge m+\varepsilon)
\le \frac{\sum_{n\in A}w_n}{w_k}\exp[-\varepsilon/(2\Theta)]
\longrightarrow0.
$$

能量集中也适用于下确界取得的情形。该证明覆盖任意固定宽度 \(a>0\)。若改变宽度或制备规则使其依赖 \(\Theta\)，需重新控制竞争者的相对权重和上式的前因子。[原开带无最小者][open]

对等权标签另加能量 \(c\log(1+\gamma_n)\)，令 \(s=c/\Theta\)。若原 \(E_n\ge L\)，\([2^k,2^{k+1})\) 内的总权重在 \(s>1\) 时至多 \(C_\Theta(k+1)2^{(1-s)k}\)，故全谱可求和。反向取上述有界能开盒 \(Q\)，其高度累计计数为 \((\mu(Q)+o(1))N(H)\)。因此在每个充分高的倍高段，命中数至少为正的常数乘 \(k2^k\)。盒内原指数权至少为 \(e^{-U/\Theta}\)，段内高度因子 \((1+\gamma_n)^{-s}\) 至少为依赖 \(s\) 的常数乘 \(2^{-sk}\)。所以 \(s\le1\) 时，段贡献至少按 \(k2^{(1-s)k}\) 增长，包含等号处的发散。于是 \(c>\Theta\) 是尖锐阈值。泊松制备在高度尾部对应指数为 2 的幂权。[Haar 密度与 Riemann–von Mangoldt 计数][haar]

## 原相对势的数值截止

固定原五座 Dirac 味塔、自旋 \(0011\)、共 168 个两档普通周期复标量分量、零标量 VEV、\(M=2\times10^{16}\,\mathrm{GeV}\)。将跨联络的共同项指定为 \(B=0\)，沿用各自背景减去零角的原相对势 \(F_A(d)\)。取 \(\lambda=10^9\,\mathrm{GeV}/M\)、\(T=29/21\)、\(\tau=T\lambda^2\)，两枚素数各权 \(\lambda/2\)。十九点置换的 \(1,\omega,\bar\omega\) 重数为 \(7,6,6\)。令 \(W=(1-e^{2\pi i d})(\lambda/2)(z_2+z_3)\)。以归一化迹 \(Z(W)\) 写标签能量 \(E=M^4(F_A(d)-\tau\log Z(W))\)。锁定这个 \(\tau\) 后可以独立改变外层 \(\Theta\)。下列数值以 \(\Theta=M^4\tau=(116/21)10^{50}\,\mathrm{GeV}^4\) 举例。[原十九点迹][trace] · [原场表及全圆势界][global]

令 \(t=|d|\in[0,1/2]\) 按周数计，\(b=2\pi\lambda\)。迹内三项的能量绝对值均不超过 \(|W|\le2\lambda|\sin(\pi d)|\le bt\)，故 \(E/M^4\ge F_A(d)-bt\)。取 \(r_0=93.49\times10^{-9}\)、\(r_1=4\times10^{-5}\)。在 \(0\le t\le r_0\)，\(F_A''\ge k_0=4.2566196\) 且 \(F_A(0)=F_A'(0)=0\)，配方得到 \(F_A(d)-bt\ge-b^2/(2k_0)\)。从 \(r_0\) 到 \(r_1\)，已有 \(F_A''>4\)，而 \(F_A'(r_0)\ge k_0r_0>b\)，故减去 \(bt\) 后仍递增。在 \(t\ge r_1\)，由全圆界 \(F_A(d)\ge0.0081858t^2\) 及 \(0.0081858r_1>b\) 得到正下界。这给出全部稳定首钟、短线全角及任意素数相位共同有效的 \(L=-1.855\times10^{51}\,\mathrm{GeV}^4\)。若加入任意下有界共同基线，须把其全域下界和见证处上界分别加入相应能量界。[统一近角曲率][near] · [中段曲率][middle] · [全圆势界][global]

选 \(i=8{,}533{,}062{,}591\)，沿用原共同能标 \(\log(\mu/(1\,\mathrm{TeV}))=26.6508\)。固定规范流证书给出全顶输入带 \(y_t\in[0.8573,0.8659]\) 上正逆耦合及 \(\sup\Delta<0.000360069<0.001\)。Arb 在已公开的二进端点复算全临界带计数与 Hardy \(Z\) 符号。计数差一把符号变化对应的根确定为所需编号。再将收紧后的同一个高度区间传给首钟、差钟和两枚素数相位。[规范流证书与固定端点][fixed]

| 有限读数 | 认证值 |
| --- | --- |
| 端点全临界带计数 | \(8{,}533{,}062{,}590,\ 8{,}533{,}062{,}591\) |
| Hardy \(Z\) 符号 | \(-,+\) |
| \(\gamma_i\) | \((2832769233.45010478,\ 2832769233.45010480)\) |
| \(u_i\) | \((0.49395425101523,\ 0.49395425101526)\) |
| \(10^9d_i\) | \((6.81283402,\ 6.81283404)\) |
| 归一化迹 \(Z(W_i)\) | \((1.05015006955,\ 1.05015007031)\) |
| \(E_i\) | \((-1.13\times10^{49},\ 9.9\times10^{49})\,\mathrm{GeV}^4\) |

最后一行用 \(4.2566196d_i^2/2\le F_{A(u_i)}(d_i)\le33.888472d_i^2/2\) 和重算的迹区间给出。将 \(a=1/2\) 与 \(E_i\) 的严格上界代入，得 \(\gamma_{\rm MAP}<17{,}000{,}000{,}000\)。该截止的全临界带计重结果为 \(56{,}056{,}954{,}989\)。截止内的逐编号验收及实际最大点仍待求解。[区间复算][script]

在本目录或下载包的解压根目录，以 Python 3.12.13 和 python-flint 0.9.0 运行以下命令。两次退出码均为 0，标准错误为空，标准输出逐字节一致。脚本 SHA-256 为 7322a76c4d0d258117aac8fa26488ab84e9f1bddec7824f73984a06aa41531ab。标准输出 SHA-256 为 c07ccee8f9c4c5896523cdfe54d798978f541e22496f23997237721b5382aeef。程序采用规范流证书的固定输入并检查其所报余量，规范轨线的复算入口见原证书。[下载包][pack] · [原规范流复算][fixed]

~~~sh
python3 -B ch39-c3-poisson-map.py
python3 -B -O ch39-c3-poisson-map.py
~~~

## 统一问题中的适用范围

计数极限在固定 \(\Theta\) 下把每个有限前缀的质量送至零，并在相位环面上给出可归一的极限。泊松制备在每个固定正 \(\Theta\) 下已有可归一的编号分布。对固定能量取低温时，它集中到接近下确界的状态。原非零角开带无实际最低编号，所以降低标签温标会把所有最大质量编号送往越来越大的高度。固定正温时，泊松质量排序也可写成 \(E_n+\Theta\log(a^2+\gamma_n^2)\) 的最小化。该附加项来自抽样权及外层温标。若要赋予它微观作用的地位，须从同一物理作用导出该权及温标，并验证它对角方程、能谱和阈值的影响。跨联络真空基线、完整径向与混合稳定性、同一能标两项规范差同时严格为零仍属统一问题。[原模型与未决条件][open] · [统一问题][parent]

[open]: https://github.com/the-omega-institute/trureturing-experiments/blob/5cc5a79d6df1e744e0d3db33cf1bfcf19cd521d0/experiments/ch39-omega-research/replay/ch39-c3-two-prime-open-band.md
[book-poisson]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/omega-unification/zh/ch03-s04-poisson-preparations-and-clock-readouts.md#L7
[book-half]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/omega-unification/zh/ch03-s04-s07-clocked-rectangles-and-observer-readouts.md#L135
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[haar]: https://github.com/the-omega-institute/trureturing-experiments/blob/780d5a1096efec76d6c7abdb77d83ea8dbdef8c1/experiments/ch39-omega-research/replay/ch39-two-clocks-prime-phases.md
[trace]: https://github.com/the-omega-institute/trureturing-experiments/blob/6d4814e869b7395011ccaca60be50df60b40b1fb/experiments/ch39-omega-research/replay/ch39-berend-c3-all-temperature.md
[global]: https://github.com/the-omega-institute/trureturing-experiments/blob/8347fe7548e0d70d70af8c174a113860206d475c/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-absolute-vacuum-gap.md
[near]: https://github.com/the-omega-institute/trureturing-experiments/blob/8c908aef439f7319a6fc5152fc5cf7277eefc414/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-cross-background-angle-cost.md
[middle]: https://github.com/the-omega-institute/trureturing-experiments/blob/b3844e90a7f2d5ba24aef5c1bb9126ffc20bec45/experiments/ch39-omega-research/replay/ch39-two-arm-finite-haar-wilson.md
[fixed]: https://github.com/the-omega-institute/trureturing-experiments/blob/6ac4813cec63e400aa874f34e0de6048975e8002/experiments/ch39-omega-research/replay/ch39-three-scale-reflected-zero-pairs.md
[parent]: https://github.com/the-omega-institute/trureturing-books/blob/de8d3946cfab91e5d5daf183bd9fee05f9372d5e/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[script]: ch39-c3-poisson-map.py
[pack]: ../ch39-omega-math-replay.zip
