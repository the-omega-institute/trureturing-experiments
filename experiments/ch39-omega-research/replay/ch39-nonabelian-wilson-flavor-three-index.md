# 最近邻秩二 Wilson 味丛与七权净指标三

在四轴定向环面上，最近邻四带 Wilson–Dirac 矩阵给出秩二占据丛 $E$，满足 $\operatorname{tr}F_E=0$、$\langle\operatorname{ch}_2(E),[T^4]\rangle=3$。零点到谱的最小距离为 $1$，占据带与空带的全域间距为 $2$。将同一个 $E$ 张量到公开七权零 Gram 背景的每条规范权线，得到七个每色或无色净指标 $+3$。任意有限程哈密顿量的隔离谱簇，只要这一四次陈特征数非零，其 Berry 四形式 $\operatorname{tr}(F\wedge F)$ 在固定 Bloch 角基下就有无限 Fourier 支持。[固定七权背景](https://github.com/the-omega-institute/trureturing-experiments/blob/919689689cd449d736063243315d482228aa40d8/experiments/ch39-omega-research/replay/ch39-parallel-em-flavor-seven-weight-image.md)

## 四带、谱隙与有向陈数

取 $k_j\bmod 2\pi$，以 $dk_1\wedge dk_2\wedge dk_3\wedge dk_4$ 定向。用标准 Pauli 矩阵 $X,Y,Z$（$Y_{12}=-i$）定义
$$
(\Gamma_1,\Gamma_2,\Gamma_3,\Gamma_4,\Gamma_5)
=(X\otimes X,\ X\otimes Y,\ X\otimes Z,\ -Y\otimes I_2,\ Z\otimes I_2).
$$
它们厄米，$\{\Gamma_a,\Gamma_b\}=2\delta_{ab}I_4$，顺序乘积为 $+I_4$。令 $s_j=\sin k_j$、$c_j=\cos k_j$、$M=1+\sum c_j$，取
$$
d=(s_1,s_2,s_3,s_4,M),\qquad H=d\cdot\Gamma.
$$
在约定 $x_j=e^{ik_j}$ 下，零位移系数为 $\Gamma_5$，正向 $e_j$ 的系数为 $(\Gamma_5-i\Gamma_j)/2$，反向系数为其伴随。全部系数属于 $\mathbb Q(i)$，唯一非零位移是四根坐标轴的单位步。

Clifford 关系给 $H^2=qI_4$，其中
$$
q=|d|^2
=\sum_j(1-c_j^2)+(1+\sum_j c_j)^2
=5+2\sum_j c_j+2\sum_{a<b}c_ac_b.
$$
最后一式对每个 $c_j$ 单独仿射。在 $[-1,1]^4$ 上它等于 16 个角值的加权平均，角 $v\in\{\pm1\}^4$ 的权重是 $\prod_j(1+v_jc_j)/2$。按负余弦数 $t$ 合并角点如下。

| $t$ | 角点数 | $M=5-2t$ | $q$ | 北极原像的局部度数 |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 1 | 5 | 25 | $+1$ |
| 1 | 4 | 3 | 9 | $-1$ |
| 2 | 6 | 1 | 1 | $+1$ |
| 3 | 4 | $-1$ | 1 | 无 |
| 4 | 1 | $-3$ | 9 | 无 |

因此 $1\le q\le25$，两端都达到。结合 $\operatorname{tr}H=0$，四条带为各二重的 $-\sqrt q,+\sqrt q$。占据投影取 $P=(I_4-\widehat d\cdot\Gamma)/2$。在 $S^4$ 用 $\mathbb R^5$ 的外法向定向，北极的正切坐标依次为前四个分量。在北极原像，$\partial_{k_j}\widehat d_j=c_j/M$，其余交叉偏导为零。北极是正则值且 $\deg\widehat d=1-4+6=3$。

用反厄米曲率 $F_E=(P\,d)^2|_E$，取 $c_1=(i/2\pi)\operatorname{tr}F_E$ 的约定。下文用 $\operatorname{Tr}$ 表示全环境的矩阵迹。由 $P\,dP\,P=0$ 得
$$
\operatorname{tr}F_E=\operatorname{Tr}P(dP)^2=0,\qquad
\operatorname{tr}(F_E^2)=\operatorname{Tr}P(dP)^4
=-\frac18\sum_{abcde}\varepsilon_{abcde}\widehat d_a\,
 d\widehat d_b\wedge d\widehat d_c\wedge d\widehat d_d\wedge d\widehat d_e
=-3\widehat d^*\mathrm{vol}_{S^4}.
$$
二次迹只含消失的反对称二、三矩阵迹。四次迹中只有五个不同指标的项存留，其迹为 $4\varepsilon_{abcde}$。单位 $S^4$ 的面积是 $8\pi^2/3$，所以
$$
\left\langle\operatorname{ch}_2(E),[T^4]\right\rangle
=-\frac{1}{8\pi^2}\int_{T^4}\operatorname{tr}(F_E^2)=3,\qquad
\langle c_2(E),[T^4]\rangle=-3 .
$$
同一定向选择上带会给 $\operatorname{ch}_2[T^4]=-3$。反转环面取向也交换符号。反线性算子 $\mathcal J=\Gamma_2\Gamma_4\,\mathrm{conj}$ 在每个实 $k$ 与 $P(k)$ 交换，且 $\mathcal J^2=-1$。它在固定环境中为常量，给占据空间四元数秩一结构，投影联络保持该结构。其酉结构群约化到 $\mathrm{Sp}(1)=SU(2)$。

**最小秩。** 秩一且 $c_1=0$ 时，$\operatorname{ch}_2=c_1^2/2=0$。若环境复丛平凡，补丛则满足 $c_1=0$ 和 $\operatorname{ch}_2[T^4]=-3$，其秩也至少为二。上下两簇各秩二达到环境最小秩四。若 $E$ 可分解成两条复线，则其陈类为 $b,-b$，$\operatorname{ch}_2[T^4]=\langle b^2,[T^4]\rangle$ 必为偶数。因为 $H^*(T^4;\mathbb Z)$ 是四个一次生成元的外代数，二次整类的平方里，每对互补指标贡献两份相同的交叉项。奇数 $3$ 排除了这种分解。

## 七条规范权线上的指标

沿用 $G=S(U(3)\times U(2))$ 的固定公开约化。原定义丛取 $V=A^{-1}\otimes\mathbb C^3$、$W=(A\otimes R)\oplus(A^2\otimes R^{-1})$，记 $\lambda=c_1(A)$、$\rho=c_1(R)$。取公开三带证书同一个非平凡规范类代表 $\lambda=e_{13}$、$\rho=e_{14}$，其中 $e_{ab}=[dk_a\wedge dk_b/(2\pi)^2]$。两条类自身非零，且 $n=\langle\lambda^2\rangle/2=0$、$m=\langle\rho^2\rangle/2=0$、$h=\langle\lambda\rho\rangle=0$。尖括号在这张带标记环面的基本类上求值。即使电磁荷为零，下面的 $L_+$ 仍有非零规范陈类。[固定七权表](https://github.com/the-omega-institute/trureturing-experiments/blob/919689689cd449d736063243315d482228aa40d8/experiments/ch39-omega-research/replay/ch39-parallel-em-flavor-seven-weight-image.md) · [具有相同规范类的三带味线](https://github.com/the-omega-institute/trureturing-experiments/blob/919689689cd449d736063243315d482228aa40d8/experiments/ch39-omega-research/replay/ch39-minimal-three-mode-berry-flavor-line.md)

给每个规范表示张量同一味丛，规范作用在味指标上取恒等。若权线 $L_i$ 的第一陈类是 $\ell_i$，其乘积联络曲率为 $F_E+f_i I_2$，其中 $f_i$ 是权线曲率。切丛平凡使 $\widehat A(T^4)=1$。在任意自旋结构上，复手征 Dirac 指标定理给
$$
\begin{aligned}
\operatorname{ind}D^+_{E\otimes L_i}
&=\big\langle\operatorname{ch}_2(E)+c_1(E)\ell_i+
                  \tfrac{\operatorname{rk}E}{2}\ell_i^2,[T^4]\big\rangle\\
&=3+2\,\operatorname{ind}D^+_{L_i},\\
\operatorname{tr}(F_{E\otimes L_i}^2)
&=\operatorname{tr}(F_E^2)+2f_i\wedge\operatorname{tr}F_E+2f_i\wedge f_i.
\end{aligned}
$$
味与规范的混合项逐点为零。秩乘数 $2$ 乘的是原权线的指标，规范混合项 $\lambda\rho$ 仍出现在 $\ell_i^2$ 中。双重态用 $E$、单态用 $E^*$ 也给同样的指标，因为对偶反转一次陈类而保持二次陈特征。$H^2(T^4;\mathbb Z)\cong\mathbb Z^6$ 无挠。有限阶平坦和乐、一般平坦线的和乐以及由阶二平坦线造成的自旋结构变化均无曲率贡献，可改变个别核维数。若 Dirac 联络加入保持主符号的光滑挠率项，指标也由椭圆算子的同伦不变性保持。[Atiyah–Singer 指标定理](https://doi.org/10.2307/1970715)

| 权 | $3Q_{\mathrm{em}}$ | $\ell_i$ | 一般 Gram 的每色或无色指数 | 固定 Gram 的每色或无色指数 | 固定 Gram 的全色指数 |
| --- | ---: | --- | --- | ---: | ---: |
| $Q_+$ | 2 | $\rho$ | $3+2m$ | 3 | 9 |
| $Q_-$ | $-1$ | $\lambda-\rho$ | $3+2n+2m-2h$ | 3 | 9 |
| $L_+$ | 0 | $-2\lambda+\rho$ | $3+8n+2m-4h$ | 3 | 3 |
| $L_-$ | $-3$ | $-\lambda-\rho$ | $3+2n+2m+2h$ | 3 | 3 |
| $u^c$ | $-2$ | $-2\lambda$ | $3+8n$ | 3 | 9 |
| $d^c$ | 1 | $\lambda$ | $3+2n$ | 3 | 9 |
| $e^c$ | 3 | $3\lambda$ | $3+18n$ | 3 | 3 |

在固定背景，七条规范线各自的未扭曲指标都为零。取公开证书的常曲率线联络时，$f_i$ 都含公因子 $dk_1$，所以秩乘项 $2f_i\wedge f_i$ 也逐点消失。合并色与两个弱分量，五个完整表示依次给 $(18,6,9,9,3)$。这些整数测量 $\dim_{\mathbb C}\ker D^+-\dim_{\mathbb C}\ker D^-$。指标只约束每权的两核维数取 $(3+b,b)$ 的形式，其中 $b\ge0$，实际轻谱和质量仍需动力学给出。

## 有限程谱簇的四阶 Fourier 障碍

设 $H(x)$ 是有限维 Laurent 矩阵，在实 $T^4$ 上厄米。设有一个全局指定、与补谱处处分离的谱簇，允许簇内发生交叉。$P$ 是周期 Bloch 基平凡联络诱导的正交投影，$F=(P\,d)^2|_{\operatorname{im}P}$。以下证明使用有限 Laurent 支持、谱隔离和固定坐标 $x_j$。

**代数谱框。** 在基域 $K=\mathbb C(x_1,x_2,x_3,x_4)$ 中，取特征多项式 $\chi$ 的无重因子部分 $\chi/\gcd(\chi,\partial_t\chi)$。可在实环面选一点避开其系数的极点和判别式的零点，以及各不可约因子系数的极点。非零 Laurent 多项式在实环面上的限制无法恒为零，这些条件只有有限个。其不同根 $\lambda_a$ 在该点有全纯根芽，由这些根芽生成一个有限可分域扩张 $S/K$。在实邻域，矩阵
$$
P_a=\prod_{b\ne a}\frac{H-\lambda_b I}{\lambda_a-\lambda_b}
$$
投影到对应的整个本征空间。把簇内的 $P_a$ 相加得到 $P\in M_N(S)$。它满足 $P^2=P$。在局部复对数坐标里，对每个变量应用一元恒等定理，实开块上的等式提升到亚纯芽。若实 Berry 四形式是 Laurent 多项式，这个等式也提升到 $S$。

在 $S$ 上选像的列基 $U$ 和对偶行 $V$，满足 $UV=P$、$VU=I_r$。例如取 $r$ 个独立投影列组成 $U$，再在一个非零行子式上解出 $V$。在此框中 $A=V\,dU$，曲率矩阵 $F=dA+A^2$，与实 Berry 曲率在同一实点的表达只相差变框。秩二 Wilson 模型的一个具体选择是 $U=PC$、$V=(C^*PC)^{-1}C^*P$，其中 $C$ 的列是环境的第三、第四标准基向量。$C$ 是 $\Gamma_5$ 的常量负支框，$C^*PC=(1+M/\sqrt q)I_2/2$。该选取在北极邻域成立，并给出二次函数域中的代数框。进一步令 $r=\sqrt q$，把 $\sum_{j=1}^4s_j\Gamma_j$ 在 $\Gamma_5$ 的正负块中记成 $\bigl(\begin{smallmatrix}0&B\\ \widetilde B&0\end{smallmatrix}\bigr)$。将 $U$ 乘上 $2r/(r+M)$，将 $V$ 乘上其倒数，得到等价的图框
$$
U=\begin{pmatrix}-B/(r+M)\\ I_2\end{pmatrix},\qquad
V=\left(-\frac{\widetilde B}{2r},\,\frac{r+M}{2r}I_2\right),\qquad
A=\frac{\widetilde B}{2r}\,d\left(\frac{B}{r+M}\right).
$$
复化时 $B,\widetilde B$ 直接取 Laurent 矩阵的两个块。

**Chern–Simons 原函数。** 在 $\Omega^*_{S/\mathbb C}$ 里，矩阵乘积含外积，分次循环迹给
$$
\operatorname{tr}(F^2)
=d\,\operatorname{tr}\!\left(A\,dA+\tfrac23 A^3\right).
$$
具体地，$\operatorname{tr}A^4=0$，因为把首项移到末尾得到 $(-1)^3$。$\operatorname{tr}(F^2)$ 余下 $\operatorname{tr}((dA)^2)+2\operatorname{tr}(dA\,A^2)$。另一方面，$d\operatorname{tr}(A\,dA)=\operatorname{tr}((dA)^2)$，$d\operatorname{tr}(A^3)=3\operatorname{tr}(dA\,A^2)$。代数框和原函数可在实环面有极点，因此场上的恰当性与非零实周期相容。

**场迹下降。** 写 $\eta_j=dx_j/x_j$、$D_j=x_j\partial_{x_j}$。可分性使四个 $\eta_j$ 在 $S$ 上仍为微分基，每个 $D_j$ 唯一延拓。若 $a$ 的最小多项式为 $p$，则 $D_j a=-(D_jp)(a)/p'(a)$，分子只微分多项式的系数。把 $S$ 的各个 $K$ 嵌入放到正规扩张中，唯一延拓与每个嵌入交换。故归一化场迹 $\tau=[S:K]^{-1}\operatorname{Tr}_{S/K}$ 与所有 $D_j$ 交换，并按 $\eta$ 基逐系数与 $d$ 交换。若 $\operatorname{tr}(F^2)=f(x)\,\eta_1\wedge\cdots\wedge\eta_4$，且 $f\in K$，则 $\tau$ 保留 $f$，而 Chern–Simons 原函数降为有理三形式。将这三形式写作 $\sum_j(-1)^{j-1}b_j\,\eta_1\wedge\cdots\widehat{\eta_j}\cdots\wedge\eta_4$ 得
$$
f=\sum_{j=1}^4 D_j b_j,\qquad b_j\in K.
$$

**四个 Euler 导子的形式留数。** 将 $K$ 嵌入 $\mathbb C((x_1))((x_2))((x_3))((x_4))$。按固定变量顺序展开，定义 $\mathrm{CT}$ 为四指数同时为零的系数。$D_j$ 在该形式级数域按单项式指数逐项作用，与原有理导子一致。因此 $\mathrm{CT}(D_j b_j)=0$ 对四项分别成立。这等价于在对数余标架下取四重形式留数。若 $f$ 是 Laurent 多项式，$\mathrm{CT}(f)$ 就是它的 Fourier 零频。由于 $\eta_j=i\,dk_j$，四个 $i$ 的乘积为 $1$，实环面上的积分恰为 $(2\pi)^4\mathrm{CT}(f)$，所以 $\operatorname{ch}_2[T^4]=0$。取逆否命题即得所需障碍。对一般有理 $f$，形式留数未必等于实环面上的积分。这里的适用对象是指定 Laurent 坐标和周期 Bloch 平凡联络诱导的 Berry 四形式。

## Wilson 曲率的检验与形状

用列顺序 $(\partial_1d,\ldots,\partial_4d,d)$，其行列式为
$$
J=\prod_j c_j+\sum_{j=1}^4\prod_{a\ne j}c_a,\qquad
\widehat d^*\mathrm{vol}_{S^4}
=\frac{J}{q^{5/2}}\,dk_1\wedge\cdots\wedge dk_4 .
$$
对所有 $c_j\ne0$ 可消去对角块 $\operatorname{diag}(c_1,\ldots,c_4)$，行列式得 $M\prod c_j+\sum_j s_j^2\prod_{a\ne j}c_a$。代入 $s_j^2=1-c_j^2$，多项式恒等式也覆盖余弦为零之处。

令 $r=\sqrt q$ 并用实环面上的正根。复化后 $q$ 在 $K$ 中非平方。设 $x_2=x_3=x_4=1$ 得 $q=17+4(x_1+x_1^{-1})$，在 $x_1=0$ 有一阶极点。若 $q$ 原来在 $K$ 中是平方，则平方根整于 Laurent 环，故由 Laurent 环整闭性属于该环，其专化也会给 Laurent 平方。奇数极点阶排除了这种可能。$\operatorname{tr}(F_E^2)$ 的系数 $-3Jr/q^3$ 在二次域共轭 $r\mapsto-r$ 下反号且非零，场迹恰为零，而实占据支的陈特征数为 $+3$。两者分别是两代数根的和和一条实谱支的积分。该例本身也直接排除了四形式系数属于基域。

在 $k=(0,0,0,0)$，$J/q^{5/2}=1/625$。在 $(\pi,0,0,0)$，其值为 $-1/81$。在 $(\pi/2,\pi/2,0,0)$，前两列导数相同，归一化映射的秩恰为三，密度为零。第三、第四列及相同的第一列再加径向 $d$ 线性独立，给出秩三的下界。因此任何处处为正的体积形式下，原 Berry 四形式的密度均有零点并改变符号。该结论是对这一显式联络的几何陈述。若另一谱图只通过两个全局钟角分解，四形式的拉回恒零，在同一环面上也无法给出 Wilson 味丛的陈特征数。

## 与固定公开实验的关系

- 公开的十九站 Weyl 交点实验已在参数 $S^4$ 上给出四态 Clifford 局部模型，并用六层十九维链实现 $c_2=+3$。其取向和占据支对应 $\operatorname{ch}_2[S^4]=-3$。这里复用五矩阵迹的计算，具体增加的是 $T^4$ 最近邻实现、闭式全域隙、七权同味张量及四形式 Fourier 障碍。[原壳线性跃迁链（固定提交）](https://github.com/the-omega-institute/trureturing-experiments/blob/919689689cd449d736063243315d482228aa40d8/experiments/ch39-omega-research/replay/原壳两带交点的线性跃迁链与第二陈数.md)
- 公开三带味线以 $c_1^2/2$ 给出净三，固定 36 带工作则可在有限程中任意逼近该线的调和曲率。此处单独提供 $c_1(E)=0$ 的秩二非阿贝尔机制及四形式精确有限 Fourier 支持的排除。四带最小性依赖迹陈类为零和平凡环境这两个条件。[三带味线（固定提交）](https://github.com/the-omega-institute/trureturing-experiments/blob/919689689cd449d736063243315d482228aa40d8/experiments/ch39-omega-research/replay/ch39-minimal-three-mode-berry-flavor-line.md) · [调和曲率逼近（固定提交）](https://github.com/the-omega-institute/trureturing-experiments/blob/919689689cd449d736063243315d482228aa40d8/experiments/ch39-omega-research/replay/ch39-finite-stencil-harmonic-flavor-residual.md)
- 原十九站、十三格周期五链与质量 $139/40$ 给有限重叠指标。在原第 4,194,321 枚证书上，七权记录为 $(3,0,3,0,0,3,3)$。本构造有四条坐标跃迁，味丛由外加四模给定，连续 Dirac 指标需要把 Bloch 丛连同联络拉回到 Dirac 底空间。此处采用保向恒等识别。若另取映射 $\phi$，应按 $\phi^*E$ 的基本类配对重新计算。单个自由 Bloch 纤维的谱符号迹为零，有限动量抽样的符号迹之和也为零。连续 Berry 家族的陈特征数由整个环面上的投影计算。若把环面用作内空间，还需给出外部四维场与两手征核的耦合及成对零模的质量。原位点的细化、相互作用规范测度、连续极限及三代动力学仍待建立，四问保持开放。[原联合零点（固定提交）](https://github.com/the-omega-institute/trureturing-experiments/blob/919689689cd449d736063243315d482228aa40d8/experiments/ch39-omega-research/replay/ch39-4194321-actual-joint-continuation.md) · [有限格平移与净指标（固定提交）](https://github.com/the-omega-institute/trureturing-experiments/blob/919689689cd449d736063243315d482228aa40d8/experiments/ch39-omega-research/replay/ch39-partial-translation-index-gap.md) · [原第二问](https://github.com/the-omega-institute/trureturing-books/blob/01da22c293acfa3501a8a8265c5588a20232948d/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q2-interacting-chiral-lattice)

## 复算

在本实验的 replay 目录运行 Python 标准库脚本。脚本核对固定公开输入的字节哈希、精确 Clifford 算术、16 角、81 组有理插值点、四维行列式和退化点、七权杯积、27 组一般 Gram、有理分次循环迹、二次域迹样例及四个 Euler 导子的留数。输出为确定性 JSON。一般 Fourier 命题由正文的场上证明给出，连续 Dirac 指标用 Atiyah–Singer 定理，复算覆盖这两项论证所需的模型代数数据及显式例子。[复算源码](ch39-nonabelian-wilson-flavor-three-index.py)

~~~sh
python3 -B ch39-nonabelian-wilson-flavor-three-index.py
~~~

Python 3.12.13 执行退出码为 $0$，标准错误为空。实验输入固定在公开提交 919689689cd449d736063243315d482228aa40d8，书章固定在 01da22c293acfa3501a8a8265c5588a20232948d。实验 README 和两条书章为出处记录，脚本在运行时读取其余七个固定实验文件。标准输出哈希包含终止换行。[实验索引（固定提交）](https://github.com/the-omega-institute/trureturing-experiments/blob/919689689cd449d736063243315d482228aa40d8/experiments/ch39-omega-research/README.md) · [原第 39 章 §33.9](https://github.com/the-omega-institute/trureturing-books/blob/01da22c293acfa3501a8a8265c5588a20232948d/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md)

| 内容 | SHA-256 |
| --- | --- |
| 实验 README 的固定提交对象 | f5c8677d5091d402a96b11b31c725626b719e49e42e890b8ca4a47ecb602cfeb |
| 七权 Gram | 8a2578e35e44f0331d7be33d809cae696c56f3a0e9825eacebeb3ec2d4dc3404 |
| 最小三带味线 | b3ddd82ab753593248e895caf96cfdd8134049da6846a31f6e30e73e66aea64a |
| 有限程调和曲率逼近 | 158502abf13ac84884d0a0e598e6c12b691707770e9bd1c1d3682a6c22789fcb |
| 原壳两带交点的线性跃迁链与第二陈数 | e8e59e1e9c57977c89d83e173ff18862447cb605966b86a789937f312f098331 |
| 原壳第二陈数复算 | d07be6123fb07f34fab334f2f15de9bf3d1e63f81c2b8b2c68f87cce92597476 |
| 第 4,194,321 枚联合零点 | 11fc661d2b1728589f7b96215c68bdb9c49ab0f09cd938027cccd040679346fb |
| 部分平移五链核隙 | 4b7558b4aabdfeb1b3d49e32a84c070c984289211b1bd8bc643c0d1233585b6a |
| 原第 39 章 §33.9 | 5af0140f22b3fabc22336793b8468e7fc6a0044dcc548b8defdee3438e323cc6 |
| 统一结论与四问 | 24f78dc04522563bf126200eea33df116b1a193e2f1eeb0d30aa533c6da21d24 |
| 本次 Python 源码 | 8029e8d0855b5b13ca3d028410553f4a8d39371afacaab9c61fa62f57d487459 |
| 本次标准输出 | d9dbded665e400b1bb2359443608c34ffbad94120f20975748469fdc27d63661 |
