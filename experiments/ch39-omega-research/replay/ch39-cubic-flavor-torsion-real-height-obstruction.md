# 三次味动能的九个扭点与实高度排除

在原五步通量见证上取三次味权 $w_j=|1+2z_j^3|^2$。双钟环面上恰有九个点给零应力，全部满足 $g^3=\operatorname{diag}(1,-1,-1)$。原壳两只钟在任何共同实高度都到不了这些点，逐高度重排三条相位也无法命中。实际正零点按重数计，对固定小容差 $\varepsilon$，残差 $D<\varepsilon$ 的自然密度以 $\varepsilon/(8\pi\sqrt{29})$ 为首项。公开的第 131073–131328 枚真零点中，两种归一约定的最小值都在第 131228 枚取得。

## 原通量与零应力

沿用公开提交 230bdac434e472ee53883b3248662a42b920140e 的有向平直四环面、等权五步度量 $G=I_4-J_4/5$、平凡标准模型联络和指定味线联络。将曲率除去共同因子，味通量为 $(u,v,-u-v)$，其中 $u=e^{12}$、$v=\sqrt5\,\star_G u$。原证书给出 $T(v)=-5T(u)$、$T(-u-v)=-4T(u)$，且 $T(u)\ne0$。保留原平坦修饰，两条零指标线各有指定的四分之一周和乐。味 Dirac 核采用固定联络上的原见证。这里给味动能另设三次响应。 [固定通量与动能](https://github.com/the-omega-institute/trureturing-experiments/blob/230bdac434e472ee53883b3248662a42b920140e/experiments/ch39-omega-research/replay/ch39-native-three-flavor-flux-orbits-kinetic-gap.md) · [原五步应力及 Dirac 见证](https://github.com/the-omega-institute/trureturing-experiments/blob/230bdac434e472ee53883b3248662a42b920140e/experiments/ch39-omega-research/replay/ch39-quartic-zero-clock-flavor-witness.md)

对 $x,y\in\mathbb R/\mathbb Z$，令

$$
g=\mathrm{diag}(z_1,z_2,z_3),\qquad
(z_1,z_2,z_3)=(e^{-2\pi i(x+y)},e^{2\pi i x},e^{2\pi i y}),\qquad
w_j=|1+2z_j^3|^2 .
$$

在基 $\operatorname{diag}(h_1,h_2,-h_1-h_2)$ 上，二次型 $\sum_j w_j h_j^2$ 给

$$
K=\begin{pmatrix}w_1+w_3&w_3\\w_3&w_2+w_3\end{pmatrix},
\qquad D=5K_{22}-K_{11}=5w_2+4w_3-w_1.
$$

味场应力为 $-D\,T(u)$（略去共同正因子）。每个 $w_j=5+4\Re z_j^3\in[1,9]$，所以动能正定，且

$$
D=(9-w_1)+5(w_2-1)+4(w_3-1)\ge0.
$$

等号当且仅当 $(w_1,w_2,w_3)=(9,1,1)$，也就是 $(z_1^3,z_2^3,z_3^3)=(1,-1,-1)$。行列式约束已迫使 $z_1=(z_2z_3)^{-1}$，故所有解为

$$
(x,y)\in\{1/6,1/2,5/6\}^2 .
$$

九点均有 $K=\left(\begin{smallmatrix}10&1\\1&2\end{smallmatrix}\right)$、$\det K=19$。例如 $(1/6,1/6)$ 给 $g_0=\operatorname{diag}(e^{-2\pi i/3},e^{i\pi/3},e^{i\pi/3})$。九点均为原通量上的平行对角截面。以固定通量和度量变分独立场 $g$ 时，记 $h=g^3$、$M=\operatorname{diag}(3,15,18)$。味动能为 $\operatorname{tr}(M(5I+2h+2h^*))$。在九点处 $h=h^*$ 且 $[M,h]=0$。任意切向变分写成 $\delta h=hY$，其中 $Y^*=-Y$，于是 $\delta E=2\operatorname{tr}(M[h,Y])=0$。

在双钟环面上，这九点也恰是固定通量能量的全局极小点。记 $a=6\pi(x-x_0)$、$b=6\pi(y-y_0)$，其中 $(x_0,y_0)=(1/6,1/6)$。以任意实提升计算，能量与最小候选值之差是

$$
E-60=4\{15(1-\cos a)+18(1-\cos b)-3(1-\cos(a+b))\}.
$$

由 $|1-e^{i(a+b)}|\le|1-e^{ia}|+|1-e^{ib}|$ 和加权 Cauchy–Schwarz，

$$
3(1-\cos(a+b))
\le \tfrac{11}{30}\{15(1-\cos a)+18(1-\cos b)\}.
$$

因此 $E=60$ 恰要求 $a,b\in 2\pi\mathbb Z$。这个最小值也适用于独立的整个 $SU(3)_F$ 场。在给定 $h$ 的三相位时，$5I+2h+2h^*$ 的对角元由其本征值经双随机矩阵加权得到。迹的重排不等式把最大权分给最小通量范数 $3$，最小权分给最大范数 $18$。该下界由一个同谱的对角 $g$ 取得，故仍至少为 $60$。在全场取等时，唯一权 $9$ 的本征线须是短通量线 $L_1$，其余两权均为 $1$，从而 $g^3$ 在 $L_1$ 上为 $+1$，在 $L_2\oplus L_3$ 上为 $-I$。若再要求 $D_Ag=0$，原三条线曲率互异，$[F,g]=0$ 迫使 $g$ 对角，故恰回到这九个选项。

## 同一实高度无法取到等号

令

$$
\theta_d=\arccos(1-d/1734),\qquad
\alpha=\theta_{724}-\theta_{244},\quad
\beta=\theta_{804}-\theta_{244},\qquad
(x,y)=\frac{\gamma}{2\pi}(\alpha,\beta)\pmod1 .
$$

这里用原始差频与同一个实高度 $\gamma$。公开的频率独立性给出 $\alpha,\beta$ 在 $\mathbb Q$ 上线性无关。简证是把 $e^{i\theta_d}$ 写成 $(a_d+\sqrt{-D_d})/867$，其中 $a_d=867-d/2$、$D_d=867^2-a_d^2$。三者的虚二次域两两不同，故复合域上对应三个不同的 Galois 符号特征。又因 $2a_d/867$ 是非整数有理数，各 $e^{i\theta_d}$ 均非单位根。若三相位存在乘积幂关系，对该关系施加全部 Galois 自同构，再按某一符号特征取幂相乘，特征正交性使这一底数单独留下，其指数为原指数乘以群阶。于是三个乘积幂指数皆零。若有 $p\alpha+q\beta=0$，指数化便给出 $(-p-q,p,q)$ 的乘积幂关系。 [公开 Galois 证明及双钟 Weyl 判据](https://github.com/the-omega-institute/trureturing-experiments/blob/230bdac434e472ee53883b3248662a42b920140e/experiments/ch39-omega-research/replay/ch39-dilated-zero-phase-independence.md#双钟字符频率)

若某个 $\gamma\ne0$ 命中扭点，则 $\gamma\alpha/(2\pi)$ 和 $\gamma\beta/(2\pi)$ 均为非零有理数，故 $\alpha/\beta$ 为有理数，矛盾。在 $\gamma=0$ 三相位都为 $1$，直接算得 $D=72$。所以每个实高度上 $D>0$，包括所有实际零点的纵坐标。

固定排列和依高度单独选择的排列都可逐点排除。写 $U=e^{i\gamma\alpha}$、$V=e^{i\gamma\beta}$。任意重排 $(U,V,(UV)^{-1})$ 后取到等号都会迫使全部三项是六次单位根。特别地，$U,V$ 仍须都是单位根。更一般地，若两只输出钟独立从这三只钟中重排挑选，保留两个独立的原钟字符，便相当于对 $(x,y)$ 作用一个满秩整矩阵 $M_0$。三行 $(1,0),(0,1),(-1,-1)$ 中任取两行的行列式绝对值为一，交换或反向也保持满秩。若 $M_0(x,y)$ 模一是有理点，则对任一实提升 $M_0(x,y)^{\mathsf T}\in\mathbb Q^2$，经有理逆矩阵得到原点也是有理点，仍矛盾。重排三条原弧并改选共同基准只会给这类满秩整数换基。以上覆盖任何约化到固定味标号或任意重标的六阶等号条件。

若允许两个输出复用同一只钟，所得换基只有秩一。这时取 $\gamma=\pi/(3\alpha)$ 并用 $x=y=\gamma\alpha/(2\pi)=1/6$，便给出确切的 $g_0$。还有一种独立重排是先将 $g$ 分解为 $\operatorname{diag}(U^{-1},U,1)\operatorname{diag}(V^{-1},1,V)$，再分别排列每个因子的三个对角元。共 36 种排列选择，其中 24 种合成相位矩阵满秩，上述有理逆矩阵证明继续适用。其余 12 种秩一合成中，例如将两个因子重排成 $\operatorname{diag}(1,U,U^{-1})$ 和 $\operatorname{diag}(1,V,V^{-1})$。取 $\gamma=\pi/(3(\alpha+\beta))$，合成相位就为 $(1,e^{i\pi/3},e^{-i\pi/3})$，满足三次等号条件。因此这类独立重排的实高度排除以保留两个独立差频为条件。秩一例子的指定实高度是否为真实零点需要额外证据。

秩一的两列各为 $(-1,0,1)$ 的排列且成比例，比例只能是 $\pm1$。它们在同一条味线上为零。只有这条线是短通量线时才可能给 $(z_1^3,z_2^3,z_3^3)=(1,-1,-1)$，共四种排列。在这四种中，全部实高度根由 $\gamma(\alpha\pm\beta)\in\frac{\pi}{3}(2\mathbb Z+1)$ 给出，符号由两列的比例确定。

## 小容差的环面面积与零点自然密度

在任一扭点附近，以周数偏移 $(dx,dy)$ 设置 $a=6\pi\,dx$、$b=6\pi\,dy$。由余弦展开，

$$
\begin{aligned}
D &=4\{1-\cos(a+b)+5(1-\cos a)+4(1-\cos b)\}\\
  &=12a^2+4ab+10b^2+O\bigl((a^2+b^2)^2\bigr).
\end{aligned}
$$

二次型矩阵 $Q=\left(\begin{smallmatrix}12&2\\2&10\end{smallmatrix}\right)$ 正定，$\det Q=116$。环面紧致，九点以外的任意紧集上 $D$ 有正下界。在每个零点邻域，$D\asymp a^2+b^2$，所以小子水平集内余项为 $O(\varepsilon^2)$。从而它的面积可由二次型阈值为 $\varepsilon\pm C\varepsilon^2$ 的椭圆夹住。每个椭圆的弧度面积首项为 $\pi\varepsilon/\sqrt{116}$，周数坐标的雅可比为 $(6\pi)^{-2}$。总归一 Haar 面积为

$$
\mu\{D<\varepsilon\}
=9\frac{\pi\varepsilon}{(6\pi)^2\sqrt{116}}+O(\varepsilon^2)
=\frac{\varepsilon}{8\pi\sqrt{29}}+O(\varepsilon^2).
$$

令 $R=D/(5K_{22}+K_{11})$。分母为 $w_1+5w_2+6w_3\ge12$，在九点均为 $20$，其局部修正始于二次项。因此 $R=\tfrac1{20}(a,b)Q(a,b)^{\mathsf T}+O((a^2+b^2)^2)$，得到

$$
\mu\{R<\varepsilon\}=\frac{5\varepsilon}{2\pi\sqrt{29}}+O(\varepsilon^2).
$$

对连续实高度，原钟每个非平凡整数 Fourier 字符都形如 $e^{i\gamma(m\alpha+n\beta)}$，其在 $[0,H]$ 上的平均趋于零。因此实高度区间中的 Lebesgue 时间比例有上述 Haar 极限。对实际正零点，令 $\gamma_j$ 按高度排序并按重数计。使用固定公开证明在 $s=1,r_1=1$ 的无条件等分布结论。$D$ 与 $R$ 为非恒定实解析函数，各固定水平集的 Haar 面积为零。对 $F=D$ 或 $R$，由等分布立即得到

$$
\lim_{N\to\infty}\frac1N\#\{1\le j\le N:F(x(\gamma_j),y(\gamma_j))<\varepsilon\}
=\mu\{F<\varepsilon\}.
$$

用 $N=N(H)$ 可等价地按高度截止计数。这里先固定 $\varepsilon>0$ 并取 $N\to\infty$，再令 $\varepsilon\downarrow0$。任何固定正容差的命中均有正密度，可在任意高的实际零点之后找到。精确命中则由上一节排除，每个真实纵坐标的残差都严格为正。逐号收缩的容差和首次命中高度需要另有误差界。 [无条件的实际零点等分布](https://github.com/the-omega-institute/trureturing-experiments/blob/230bdac434e472ee53883b3248662a42b920140e/experiments/ch39-omega-research/replay/ch39-dilated-zero-phase-independence.md)

## 正整数振幅比

若两项改为正整数 $A,B$，则 $w_j=|A+Bz_j^3|^2$ 的端点为 $L=(A-B)^2$ 和 $U=(A+B)^2$。在已给出的能量极小处，三权依次取 $(U,L,L)$，因为相位相关部分只乘上正因子 $2AB$。于是极小处零应力等价于 $U=9L$。对 $A,B>0$，

$$
U-9L=4(2B-A)(2A-B).
$$

所以 $A:B$ 只能是 $1:2$ 或 $2:1$。正整数幅度恰为 $(m,2m)$ 或 $(2m,m)$，$m\ge1$，互素时只有 $(1,2)$ 及其交换。任一 $m$ 下权重与 $D$ 同乘 $m^2$，九点、实高度排除及 $R$ 的密度保持相同，原始 $D$ 的密度首项系数除以 $m^2$。如果只要求某个相位点零应力，端点界仅强制 $U\ge9L$，也就是 $\max(A,B)\le2\min(A,B)$。当比例严格在 $1$ 与 $2$ 之间时，$D$ 在单位相位处为正、在上述九点处为负，故环面上存在零应力点。比值恰一时九点的两权为零、动能退化，但沿连接单位相位与扭点的对角线段已有正定零应力点。由此 $1:2$ 的强制性来自在能量极小处消应力，或等价地在端点饱和的非负残差族中取到零。

## 公开 256 枚的区间复算

复用提交 230bdac43 中已公开的真值高度字。对每个编号 $n$，其整数高度码 $k$ 的原证书给 $(2k-1)/2^{41}<\gamma_n<(2k+1)/2^{41}$，两端的全临界带计数依次为 $n-1,n$，且 Hardy $Z$ 异号。复算检查源表 SHA-256 和编号，随后用单线程 192 位 Arb 将整个高度闭格送入原差频公式。由区间严格比较确定最小与次小名次，表中端点以 $10^{-12}$ 向外舍入。 [高度证书](https://github.com/the-omega-institute/trureturing-experiments/blob/230bdac434e472ee53883b3248662a42b920140e/experiments/ch39-omega-research/replay/ch39-raw-mirror-forward-256-reveal.md#真实高度字) · [高度表](https://github.com/the-omega-institute/trureturing-experiments/blob/230bdac434e472ee53883b3248662a42b920140e/experiments/ch39-omega-research/replay/ch39-raw-mirror-forward-256-reveal-truth.json)

| 名次 | 编号 | $D$ | $R$ |
| --- | ---: | --- | --- |
| 1 | 131228 | $[0.722710586026,\ 0.722710586037]$ | $[0.035476567591,\ 0.035476567593]$ |
| 2 | 131166 | $[1.444180858044,\ 1.444180858058]$ | $[0.066145002520,\ 0.066145002521]$ |

| 读数 | 严格阈值 | 段内命中数 | 段内首个编号 |
| --- | ---: | ---: | ---: |
| $D$ | $2$ | 3 | 131119 |
| $D$ | $1$ | 1 | 131228 |
| $D$ | $1/2$ | 0 | — |
| $D$ | $1/10$ | 0 | — |
| $R$ | $1/10$ | 3 | 131119 |
| $R$ | $1/20$ | 1 | 131228 |
| $R$ | $1/40$ | 0 | — |
| $R$ | $1/100$ | 0 | — |

权重、差频和固定编号段均取自指定模型与公开输入，未作数值拟合。表中的有理阈值在初算后选为示例，首次命中仅指段内。原五步公开提交的同段应力表采用另一响应 $|1-z_j|^4$，其结论属于该四次弦长模型。第 39 章原四问仍开放。 [原四次响应的独立复算](https://github.com/the-omega-institute/trureturing-experiments/blob/230bdac434e472ee53883b3248662a42b920140e/experiments/ch39-omega-research/replay/ch39-quartic-clock-stress-on-actual-zeros.md) · [四问总账](https://github.com/the-omega-institute/trureturing-books/blob/main/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md)

在 replay 目录以 Python 3 和 python-flint 0.9.0 运行下面的命令。程序输出九点、二次型、面积系数和两种读数的区间排名与逐阈值计数。 [复算脚本](ch39-cubic-flavor-torsion-real-height-obstruction.py)

~~~sh
python3 -B ch39-cubic-flavor-torsion-real-height-obstruction.py
~~~
