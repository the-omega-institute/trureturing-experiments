# 609 有标号有限路由与三个手征零模的传播兼容性

在原 21 源、29 汇、每源 609 个可分辨标记、每汇 609 份十九态壳的完整有限迹中，若全部有标号配置都成为传播自由度，且循环汇平移为偶对称，通常偶谱三元组积无法保持几何核恰三个同手征零模。要求净指标为 3 时，正、负手征零模分别至少 45、42。[固定源 bf4922b2fe](ch39-finite-routed-wilson-trace.md)

## 字符奇偶与积核

令 \(r=29,M=609,N=21M=12789>0\)。完整配置空间为
\[
 V=(\mathbb C^{29})^{\otimes N}\otimes
       (\mathbb C^{19})^{\otimes29M},\qquad D=\dim V=29^N19^{29M}.
\]
循环生成元同时把每个标记的去向 \(a\mapsto a+1\bmod29\)，并将汇 \(a\) 的全套 \(M\) 个壳搬到汇 \(a+1\)，保留复制序号。非平凡元素一定改变首标记的去向，故作用自由。每条轨道给一个正则表示，每个复字符 \(\chi\) 的重数恰为 \(D/29\)，为奇数。

设 \(\Gamma_i=\Gamma_i^*=\Gamma_i^{-1}\)，\(D_i=D_i^*\)，且 \(\Gamma_iD_i=-D_i\Gamma_i\)。循环群同时与 \(\Gamma_i,D_i\) 对易。在每个字符空间内，\(\Gamma_i\) 将 \(D_i\) 的正负非零谱等重配对。因此
\[
 k_\chi=\dim\ker(D_i|_{V_\chi})\equiv D/29\equiv1\pmod2,
 \qquad k_\chi\ge1.
\]
字符指标 \(i_\chi=\dim V_\chi^+-\dim V_\chi^-\) 也为奇数，且 \(k_\chi\ge |i_\chi|\)。所以 \(\dim\ker D_i\ge29\)。该界在仅有上述假设时可达。在每个字符空间把奇数维分成一条孤立线及若干二维块，二维块取分次 \(\operatorname{diag}(1,-1)\) 和交换矩阵 Dirac，孤立线上 Dirac 为零。给 15 条字符孤立线正分次、14 条负分次，就有 \(i_i=1\) 且核维为 29。这一构造只要求循环群复表示。

几何因子取已有的正手征三核 \(D_g\) 及分次 \(\Gamma_g\)。对通常偶积
\[
 D_{\rm tot}=D_g\otimes1+\Gamma_g\otimes D_i,\qquad
 \Gamma_{\rm tot}=\Gamma_g\otimes\Gamma_i
\]
有 \(D_{\rm tot}^2=D_g^2\otimes1+1\otimes D_i^2\)。两个非负项的共同核恰是 \(\ker D_g\otimes\ker D_i\)。内部核分次维数为 \(p,q\) 时，总核为 \((3p,3q)\)，指标 \(3(p-q)\)。若指标为 3，则 \(p-q=1,p+q\ge29\)，故 \(p\ge15,q\ge14\)。锐下界 \((45,42)\) 包含 42 对额外相反手征零模及三个净正手征零模。该配对计数忘掉循环字符。若 \(C_{29}\) 是可观测荷，最小构造的 15 个字符各有三个正手征、14 个字符各有三个负手征零模，不存在将其全部解释为同荷可获质量镜像对的普遍依据。若内部分次另承载连续规范荷，需逐表示核对。

几何条件可取全平坦扭转下恰三核的自对偶稳定替代，或三柄曲面的 Kähler 代表。整周平坦极限本身未用作稳定侧荷三几何核。[自对偶稳定替代](ch39-rank-five-self-dual-stable-replacement.md) · [三柄曲面](ch39-shell-three-unpaired-zero-modes.md)

## 原统计能量及其开方

原作 \(H_A(t)=F_A(t)-\lambda^2\log Z(x)/N\) 是以 \(M_{\rm KK}^4\) 归一的每标记自由能。取对齐相位，\(t=|d|\in[0,1/2]\)，\(x=2\sin(\pi t)/\lambda\)，\(\lambda=5\times10^{-8}\)，\(\tau=\lambda^2\)。在单壳 \(C_3\) 的正交本征基（每汇相同选取）中，实部本征值为 \(1,-1/2,-1/2\)，重数 \(7,6,6\)。标记配置 \(\omega\) 的各汇荷载为 \(j_a\)（总和 \(N\)），\(K_a\) 个壳处于一的本征空间。写
\[
 Y_\omega=\frac1N\sum_a j_a\frac{3K_a/M-1}{2},\qquad
 e_\omega(t)=F_A(t)-\tau xY_\omega.
\]
对角微观 Hamiltonian \(H_{\rm mic}\) 的本征值为 \(e_\omega\)，故
\[
 e^{-NH_A(t)/\tau}=\frac1D\operatorname{Tr}e^{-NH_{\rm mic}(t)/\tau}
 =e^{-NF_A(t)/\tau}Z(x).
\]
等价地，总微观能量算符为 \(NH_{\rm mic}\)，温标为 \(\tau\)。背景不依赖配置，与最低能相减时消去。恢复能量密度单位需乘 \(M_{\rm KK}^4\)。若算符平方读成质量平方，还需要适配物理量纲的正比例因子。

当 \(t>0\)，\(e_{\min}=F_A(t)-2\lambda\sin(\pi t)\)。定义非负整数
\[
 L(\omega)=\sum_a j_a(M-K_a),\qquad
 e_\omega-e_{\min}=\frac{3\lambda\sin(\pi t)}{NM}L(\omega).
\]
循环作用保留 \(L\)。每个能级重数被 29 整除，每个字符在该能级的重数相同。最低能要求每个使用汇的 \(M\) 壳都在七重高余弦低能态，空汇的壳任意。恰占用 \(k\) 汇的标记路由有 \(\binom{29}{k}k!S(N,k)=(29)_kS(N,k)\) 种，\(S\) 为第二类 Stirling 数。故最低重数为
\[
 g_0=\sum_{k=1}^{\min(29,N)}(29)_k S(N,k)7^{Mk}19^{M(29-k)}.
\]
\(k=1\) 项奇，其余项偶，故 \(g_0/29\) 奇。特别有 \(g_0\ge29\,7^M19^{28M}\)。在零角全部 \(D\) 个配置能量相同，最低重数为 \(D\)。

若要求 \(D_i^2=c(H_{\rm mic}-e_{\min})\)，其中 \(c>0\) 适配单位，则核恰是此巨大最低能空间，积总核为 \(3g_0\)。这是更强的约束。任一正能级的路由及壳高/低余弦分类至少有一个被使用的壳处于低余弦态，分类重数含因子 12。因此每一正能级重数为偶，除以奇数 29 后逐字符重数亦偶。允许自由选择分次时，可以逐能级逐字符用乘上 \(\sqrt{c(e-e_{\min})}\) 的交换矩阵构造自伴奇平方根，并在最低核空间分配分次使净内部指标为一。固定分次、局域性、实结构及物理传播需要另行核对。

## 归一热迹的商空间

在每个自由轨道取归一化均匀叠加，得到 \(V^{C_{29}}\) 的正交基。Hamiltonian 在轨道上常值，因此任意实热参数 \(\beta\) 有
\[
 \frac1{D/29}\operatorname{Tr}_{V^{C_{29}}}e^{-\beta H_{\rm mic}}
 =\frac1D\operatorname{Tr}_{V}e^{-\beta H_{\rm mic}}.
\]
各字符扇区亦有同样归一热迹。该等式对任何仍保持汇循环对称的配置对角相位 Hamiltonian 逐参数成立。投影后的一般奇自伴算符只受一维的奇偶下界约束，允许单核 Dirac。若继续要求用同一微观能量作平方，商空间仍有 \(g_0/29\) 个最低态。若标号代表统计采样、规范冗余，或物理态经过其他投影，归一热迹无法确定物理传播态数。循环破对称移除逐字符保护（总维仍奇），非张量的全 Dirac 则需要新的算符与指标分析。

## 十九点壳正对照

非负整数壳 \(x^2+y^2+z^2=867\) 的 \(S_3\) 排序轨道代表是 \((1,5,29),(7,17,23),(11,11,25),(13,13,23),(17,17,17)\)，大小 \(6,6,3,3,1\)。前两组六点轨道按排名位置匹配，两组三点轨道按唯一大坐标的位置匹配。每对分别取正负分次，中心点取正分次，维数 \((10,9)\)。Dirac 逐对实对称交换，中心点为零。匹配是 \(S_3\) 等变双射，因此此算符自伴、奇，和全部坐标置换对易，核恰中心一维。它与原 \(C_3\) 算子及其 Hermitian 相位 Hamiltonian \(\operatorname{Re}\{zC_3(1-e^{2\pi i d})\}\) 对易，因为与 \(C_3\) 及其伴随均对易。原相位 Hamiltonian 本身一般只保留 \(C_3\) 对称。对齐低能空间是整个七维 \(C_3\) 不变部分，六个非中心不变向量均有交换 Dirac 的非零平方。因此该单核构造不能开方原相位 Hamiltonian 的最低能平移。[原壳相位谱](ch39-berend-s3-prime-gibbs.md)

## 有限复算与适用范围

在本目录用 Python 3 标准库运行

~~~sh
python3 -B -O ch39-routed-shell-chiral-kernel.py
~~~

三种小模型共穷举 88869 个有标号配置，逐配置检查生成元保持整数能量，按首标记位置取轨道代表，比较逐能级计数，再由 Stirling 递推独立复核最低重数。

| \(r,N,M\) 及单壳维数 | 完整维数 | 最低重数 | 最低重数/循环阶 |
|---|---:|---:|---:|
| \(3,1,1;19\) | 20577 | 7581 | 2527 |
| \(3,2,1;19\) | 61731 | 13167 | 4389 |
| \(3,2,2;3\) | 6561 | 297 | 99 |

真实 \(M=609,N=12789\) 的整数递推给 \(D\) 二进制位长 137152，\(g_0\) 位长 112795，\(g_0/29\) 位长 112790，核对两项逐字符重数均奇。另逐点验证原整数壳的五轨道、分次及全部六种置换下的等变交换算符。一般界与锐性来自书面证明。[复算源码](ch39-routed-shell-chiral-kernel.py)

冻结经典 RH 确定非平凡零点的临界线位置。《OMEGA MATH》第 15 章区分经典冻结声明与严格 OmegaMath 端有理壳定理。本证书的奇偶、整数计数与热迹商等式对全部给定对齐角成立，不依赖是否有实际零点命中原 6.899–6.8995 纳周窗。实际编号的有限算术护栏、原物质与规范流输入、路由配置的传播解释，以及从同一主联络选出分次、动能和相互作用的机制各有独立的证据责任；原第二问还要求非微扰四维格点手征实现。当前结论限指定传播模型，原四问完整推出仍为 0/4。[OMEGA MATH](https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology) · [冻结 RH](https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json) · [原统一问题](https://github.com/the-omega-institute/trureturing-books/blob/de8d3946cfab91e5d5daf183bd9fee05f9372d5e/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)
