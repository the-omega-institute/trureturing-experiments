# 自然相干双素数源的 CKM 闭盒全相位分类

取两个不同素数 $p<q$，保留连续幂幅 $\alpha=p^{-1/2-i\gamma}$ 和 $\beta=q^{-1/2-i\gamma}$ 及其二次幂。允许一个任意 Hermitian 正定 $2\times2$ 相干核，以上型质量轴为固定基，覆盖六种指数行分配。对原 1 TeV 四角闭盒，恰有 **35 对**素数可达。平方幂、一次幂、常数依次分配给 $u,c,t$。其余五种分配全排，未决为零。固定一对素数和任一允许相位，可实现该相位对应的盒内完整 CKM 及任意有序正质量平方差比。

输入取自公开的 `658fc3317938495c9b0bcda45727d5b64630af40`。精确十进制弧度区间依次为

$$
[0.22622,0.22786],\quad [0.04233,0.04317],\quad
[0.00369,0.00385],\quad [1.116,1.162].
$$

独立的质量平方差比闭区间为 $[0.000396,0.000404]$。程序校验原表源码的 SHA-256 后读取四角及质量比。两者都是 1 TeV 模型校准输入。参数化采用 $V=R_{23}U_{13}(\delta)R_{12}$。[原表与输入边界][box] · [PDG 约定][pdg]

## 轻列与六种行置换

令 $S$ 的两列为 $(1,\alpha,\alpha^2)^T,(1,\beta,\beta^2)^T$。因 $p\ne q$，$|\alpha|\ne|\beta|$，所以 $S$ 满列秩。对任意 $K\succ0$，$SKS^\dagger$ 的轻本征线是 $\ker S^\dagger$。把零点为 $\alpha,\beta$ 的二次多项式系数取共轭，就得到生成元 $(\overline{\alpha\beta},-\overline{\alpha+\beta},1)^T$。因此归一化模是

$$
\frac{(1/\sqrt{pq},|\alpha+\beta|,1)}
{\sqrt{1+|\alpha+\beta|^2+1/(pq)}} .
$$

公共质量平方移量只移动谱。素数列交换可以由核的同一置换吸收。

把 $(1,|\alpha+\beta|,1/\sqrt{pq})$ 对应的轻列行记作 $(i,j,k)$。若 $v_i=|V_{id}|$，则

$$
n=pq=(v_i/v_k)^2,\qquad y=v_j/v_i=|\alpha+\beta|,\qquad
y^2=\frac{p+q}{n}+\frac{2}{\sqrt n}\cos(\gamma\log(q/p)).
$$

反三角界与三角界给出 $|p^{-1/2}-q^{-1/2}|\le y\le p^{-1/2}+q^{-1/2}$。只有 $(2,3),(2,5),(2,7),(2,11),(3,5)$ 的上端大于 1。对 $(2,3)$ 上端约为 1.28446。逐类筛查按实际模比处理，允许中项超过 1，也允许近相消使中项很小。

表中的乘积开窗是严格有理外包，每个十进制端点都是精确有理数。程序另在 $10^{16}$ 分母上输出更紧的外包，并核对这些外包与真实乘积区间内的整数恰好相同。素数对按 $p<q$ 计数。

| $(i,j,k)$ | 分母 $v_i$ | 端项 $v_k$ | 有理乘积窗 $pq$ | 窗内整数 | 素数对 | 可行 |
| --- | --- | --- | --- | --- | ---: | ---: |
| $(u,c,t)$ | $\lvert V_{ud}\rvert$ | $\lvert V_{td}\rvert$ | $(11846.8339,13030.1501)$ | 11847–13030 | 274 | 35 |
| $(u,t,c)$ | $\lvert V_{ud}\rvert$ | $\lvert V_{cd}\rvert$ | $(18.6187,18.9020)$ | 空 | 0 | 0 |
| $(c,u,t)$ | $\lvert V_{cd}\rvert$ | $\lvert V_{td}\rvert$ | $(636.1938,689.4555)$ | 637–689 | 12 | 0 |
| $(c,t,u)$ | $\lvert V_{cd}\rvert$ | $\lvert V_{ud}\rvert$ | $(0.05290,0.05371)$ | 空 | 0 | 0 |
| $(t,u,c)$ | $\lvert V_{td}\rvert$ | $\lvert V_{cd}\rvert$ | $(0.001450,0.001572)$ | 空 | 0 | 0 |
| $(t,c,u)$ | $\lvert V_{td}\rvert$ | $\lvert V_{ud}\rvert$ | $(0.0000767,0.0000845)$ | 空 | 0 | 0 |

在 $(u,t,c)$ 排列，中项是 $|V_{td}|/|V_{ud}|$，约在 $0.00876$ 至 $0.00919$，乘积已经排除。在 $(c,u,t)$ 排列，中项 $|V_{ud}|/|V_{cd}|>4.31$，超出任何双素数的上端。后三种排列求出的乘积低于 1。等素数会使 $S$ 秩降至一，无法实现两条正谱。有限索引列出每个幸存素数对及相位弧。[完整有向索引][catalog]

## 四维闭盒的精确截面

定义 $a=\tan\theta_{12}, b=\tan\theta_{23}, z=\sin\theta_{13}, C=\cos\delta$。对变换后的矩形盒，

$$
\begin{aligned}
 f &= (v_t/v_u)^2=\frac{a^2b^2+z^2-2abzC}{(1+b^2)(1-z^2)},\\
 g &= (v_c/v_u)^2=\frac{a^2+b^2z^2+2abzC}{(1+b^2)(1-z^2)},\\
 f+g &=\frac{a^2+z^2}{1-z^2}.
\end{aligned}
$$

导数按 $(a,b,z,C)$ 排列。$f$ 的符号是 $(+,+,-,-)$，$g$ 是 $(+,-,+,+)$，$h=f/(f+g)$ 是 $(+,+,-,-)$。程序对导数分子的严格符号在整个闭盒作一次 Arb 有向检验。对 $h$，先令 $w=z/a$，用 $h=(b^2+w^2-2bwC)/((1+b^2)(1+w^2))$，其 $w$ 导数符号由 $w(1-b^2)-bC(1-w^2)$ 决定。乘积比是 $1/f,1/g,g/f$ 及其倒数，$g/f=(1-h)/h$。这给出六个乘积窗的全局角点极值。

在 $(u,c,t)$ 排列，设 $t=1/n=f$。用下标 $0,1$ 表示各输入的低、高端。定义

$$
 f_-(a,z)=f(a,b_0,z,C_1),\qquad f_+(a,z)=f(a,b_1,z,C_0).
$$

可行的 $(a,z)$ 恰满足 $f_-(a,z)\le t\le f_+(a,z)$，因为在固定 $(a,z)$ 时其余二轴取遍整个闭区间。这两条边界都严格随 $a$ 上升、随 $z$ 下降。可行的 $z$ 构成闭区间，边界条件为 $f_-(a_0,z)\le t\le f_+(a_1,z)$。每个可行 $z$ 的 $a$ 截面是闭区间，两端是连续、非减的函数，由两个水平集的逆函数与矩形盒截取而来。沿截面中点路径可以连接整个可行集。

$y^2=g=(a^2+z^2)/(1-z^2)-t$ 随 $a,z$ 严格增加。因此极小端取最低可行 $z$ 上最小的 $a$，极大端取最高可行 $z$ 上最大的 $a$。例如若 $t<f_-(a_0,z_0)$，极小端在 $a=a_0$ 上解 $f_-(a_0,z)=t$。若 $t>f_+(a_0,z_0)$，则在 $z=z_0$ 上解 $f_+(a,z_0)=t$。若两界夹住 $t$，直接取下角点。极大端用上角点对称判定。给定 $b,C$，两类方程都是二次式，求根支由导数符号确定。连续性保证两个极值之间的每个 $y^2$ 都可达到。

由该精确闭区间求出余弦闭窗，和 $[-1,1]$ 相交即为完整三角筛。274 对中有 239 对严格不相交，其余 35 对都严格重叠。每对的精确主弧为 $[\arccos C_+,\arccos C_-]$，相位全域还包括其反射及 $2\pi$ 平移。相位除以 $\log(q/p)$ 给出全部可行实高度。端点公式与按素数对排序的索引可逐条重建。图画主弧的有理外端点。[有向索引][catalog] · [研究图][figure]

## 完整 CKM、相干核与谱

固定素数对和可行高度。任取该相位对应的闭盒目标 $V$。按模相等逐行重相位，使 $W=DV$ 的轻列与 $S$ 的轻本征线相同。给定任意 $\mu_b>\mu_s>\mu_d\ge0$ 的质量平方，令

$$
 H=W\operatorname{diag}(0,\mu_s-\mu_d,\mu_b-\mu_d)W^\dagger,\qquad
 L=(S^\dagger S)^{-1}S^\dagger,\qquad K=LHL^\dagger.
$$

$SL$ 是 $\operatorname{im}S$ 的正交投影，因此 $SKS^\dagger=H$。$L^\dagger$ 将非零向量送到 $\operatorname{im}S$ 内的非零向量，而 $H$ 在该空间上正定，故 $K\succ0$。加 $\mu_d I$ 恢复目标谱。$LS=I$ 也证明给定目标矩阵时 $K$ 唯一。行重相位保留全部 CKM 不变量，包括有符号 $J$ 和 $\delta$。每对弧正长度素数都有正实高度见证，取主弧中点除以 $\log(q/p)$ 即可。

固定素数和高度时，Hermitian 核有四个实参数。去掉正尺度后有三个，其中两个是二维补空间内的重本征线（$\mathbb{CP}^1$），一个是独立质量平方差比。轻列三个模归一后给出两项独立约束，重本征线的两个参数是固定轻列时剩余的 CKM 自由度。改变高度可再遍历一个 CKM 自由度，因为在 $\sin(\gamma\log(q/p))\ne0$ 处中项模随高度有非零导数。固定素数对的四角像因固定 $v_k/v_i$ 至多三维，在盒内可行内点处达到三维。加入独立质量平方差比后再多一维。正尺度与公共移量提供绝对谱的两个自由度。

显式见证用 $p=19,q=653$，取 $(\theta_{12},\theta_{23},\theta_{13})=(0.22704,0.04275,0.00377)$。从 $f=1/12407$ 解 $C$，再由 $g$ 算相位主值及高度。Arb 有向区间如下，端点分母均为 $10^{16}$。

| 读数 | 下端分子 | 上端分子 |
| --- | ---: | ---: |
| 实高度 $\gamma$ | 4575835021934567 | 4575835021934568 |
| PDG $\delta$ | 11398501500739588 | 11398501500739589 |
| 正 $J$ | 320755299251 | 320755299252 |
| $\det K$ | 69016489537772 | 69016489537773 |

程序核验两个 Sylvester 主子式严格为正，独立从 $SKS^\dagger$ 的迹、谱投影和有向三边积读回四角及 $\rho=1/2500$。取公共移量为零、谱宽为 1 时，实现质量平方谱 $(0,1/2500,1)$。索引另给完整核、复相位和谱区间。[可执行证书][code] · [有向索引][catalog]

## 实际零点与物理条件

临界线上的自然幅 $p^{-1/2}$ 使用已冻结的经典 RH。给定任意实高度的有限分类只需指定该幅。实际计重零点的无限高存在性另用 Landau 固定频率公式。对每个固定 $x=(q/p)^m>1$ 和正整数 $m$，在 RH 下

$$
 \sum_{0<\gamma_n\le T} e^{im\gamma_n\log(q/p)}
 = -\frac{T\Lambda(x)}{2\pi\sqrt{x}}+O_x(\log T).
$$

负 $m$ 取共轭。除以 $N(T)\sim(T/2\pi)\log T$ 后，每个非零 Fourier 模趋于零。Weyl 判据给出各固定素数对的相对相位等分布。每条正长度允许弧因此含无限多个实际计重零点，各对的自然密度是主弧长度除以 $\pi$。35 对各自的密度有向区间一并输出。这里的渐近推导允许逐高度重选核。五枚给定零点的逐号实验需要各自的有限高度证书。显式见证使用上表的实高度。[冻结 RH][rh] · [OMEGA MATH 的显式公式与证据边界][omega] · [Landau 固定频率原式与重放说明][landau]

正定 $K$ 的自由选择是物理模型假设。由同一作用确定 $K$、素数对与零点编号，并在同一个背景上检验半周 Wilson 真空、规范匹配和质子寿命，仍是长期统一问题的输入缺口。这里的相干核包含跨源项，补充了独立正源权排除和固定编号的六振幅拟合。[正源权排除][independent] · [原整数振幅对照][box] · [统一问题研究图谱](../README.md#统一问题研究图谱)

## 复算

在 `replay/` 或复算包解压目录执行。数值证书用 Python 3.12 和 python-flint 0.9.0，作图选项使用 Matplotlib 3.10.8。JSON 的每对端点都依序向外取整，精确尺度由 `scale` 字段给出。

~~~sh
python3 -B ch39-coherent-prime-ckm.py > /tmp/ch39-coherent-prime-ckm.json
cmp ch39-coherent-prime-ckm.json /tmp/ch39-coherent-prime-ckm.json
python3 -B ch39-coherent-prime-ckm.py --figure /tmp/ch39-coherent-prime-ckm.svg
~~~

[box]: https://github.com/the-omega-institute/trureturing-experiments/blob/658fc3317938495c9b0bcda45727d5b64630af40/experiments/ch39-omega-research/replay/ch39-integer-prime-clock-ckm.md
[pdg]: https://pdg.lbl.gov/2024/reviews/rpp2024-rev-ckm-matrix.pdf#page=1
[catalog]: ch39-coherent-prime-ckm.json
[code]: ch39-coherent-prime-ckm.py
[figure]: ch39-coherent-prime-ckm.svg
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/2402fc09e93ec21c87524cf612d4c2296c403411/books/omega-math/en/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[landau]: ch39-landau-ordinate-density-correction.md
[independent]: ch39-rh-prime-power-ckm.md
