# 同功率中性场在第十枚实际零点的最低味通道

在固定的五链十三格上，两个实中性场都占据同样的 26 个非零 Fourier 模，逐模功率均为一，平移稳定子均有 169 个元素。以纯 $+h$ 希格斯和常数右手弱单态为源、以 $-f$ 最低左手余域为靶，二次相位场 $B_1$ 使全部同站顶角 $H F(B_1)$ 的投影严格为零。零相位场 $B_2$ 的首个非零幂为 $B_2^2$，其空间系数为 $26$。在实际端点的两个常数右手自旋上，对这个左余域求平方和得到 $(57.00080,57.00082)$。这里按实对称和取场振幅，$F(B)=B^2$ 的系数取一。

## 端点与等值纤维判据

设 $X=(\mathbb F_{13})^4$、$\chi_k(x)=\zeta^{k\cdot x}$、$\zeta=e^{2\pi i/13}$。用归一体积平均定义 $\widehat g(k)=|X|^{-1}\sum_x g(x)\chi_{-k}(x)$。原链取第十枚实际正零点的固定联络和 Wilson 参数 $139/40$。以模十三的坐标记
$$
h=(3,9,9,4),\qquad f=(4,5,9,8),\qquad D=-f-h=(6,12,8,1).
$$
纯希格斯场为 $H(x)=\sqrt{\mu}\,\chi_h(x)u_h$，$u_h$ 是归一的最低弱色旋量，$\mu$ 为每站凝聚模方。右手取平凡链的常数空间模，其修正手征投影等于普通 $P_+$。左手共轭场取普通 $P_+=(1+\Gamma)/2$ 的最低平方谱线 $P_{-f}$。对每个单位右手自旋 $r$，在归一的入射和出射空间模之间，投影顶角为
$$
\sqrt{\mu}\,\widehat{F(B)}(D)\,P_{-f}(r\otimes u_h).
$$
$\mu>0$，两个右手自旋的内部重叠平方和 $b=\operatorname{tr}\bigl[P_{-f}(I_{\rm spin}\otimes u_hu_h^*)\bigr]>0$，见端点复算。因此整条指定通道的强度为 $\mu b|\widehat{F(B)}(D)|^2$。对单个事先指定的自旋，还须保留它自己的投影因子。$B$ 是规范单态，乘以 $F(B)$ 保留 $H$ 的规范表示与超荷。模型含局域共轭顶角时，可把它与实或复耦合一同取共轭。局域规范换基同时作用于链、场与两端投影，保持投影强度。

对 $B$ 的每个实取值 $\lambda$，令 $E_\lambda=\{x:B(x)=\lambda\}$，并定义归一字符权重
$$
w_\lambda(D)=\frac1{|X|}\sum_{x\in E_\lambda}\chi_{-D}(x).
$$
于是
$$
\widehat{F(B)}(D)=\sum_{\lambda\in B(X)}F(\lambda)w_\lambda(D).
$$
对一个给定的 $F$，通道关闭当且仅当右侧带权和为零。对所有同站函数 $F$ 都关闭，当且仅当每个 $w_\lambda(D)$ 都为零，因为可以逐个取纤维的指示函数，或者用实系数多项式插值得到同样的值。若 $B$ 有 $r_B$ 个不同值，所有幂关闭当且仅当 $m=0,\ldots,r_B-1$ 全部关闭，Vandermonde 行列式在不同取值上非零。对某一幂 $m$，充要条件是 $\sum_\lambda \lambda^m w_\lambda(D)=0$。由于 $D\ne0$，常数项自动关闭，任何可开启的 $B$ 都有一项 $1\le m\le r_B-1$ 可开启。

这些条件可化成整数等式。记 $n_\lambda(e)=\#\{x\in E_\lambda:D\cdot x=e\}$。对素数 $p$，$\zeta$ 的最小多项式为 $\Phi_p(z)=1+z+\cdots+z^{p-1}$。因此 $w_\lambda(D)=0$ 当且仅当 $n_\lambda(e)$ 对所有 $e$ 相同。这条判据允许任意实值 $B$。当其 Fourier 系数还具有本例的单位根形式时，可对每一幂直接使用动量卷积。取所有有序 $m$ 元组，其动量之和为 $D$，将其系数相位的指数和按模 $p$ 分箱。所得整数向量 $N_m$ 的各分量相同，当且仅当 $\widehat{B^m}(D)=0$。程序另以站点群环值分类纤维，在 $\mathbb Z[C_p]$ 中计算计数，使用减去末项的规范代表实施模 $\Phi_p$ 的精确检验。

## 二维商上的相位对照

取 $a=(1,0,0,0)$，令 $s=a\cdot x$、$t=D\cdot x$。商映射满射，每个 $(s,t)$ 有 $13^2$ 个原像。以下先给任意奇素数 $p$ 的二维公式，独立的 $a,D$ 可嵌入任意维数至少为二的 $\mathbb F_p$ 格。
$$
B_c(s,t)=\sum_{j\in\mathbb F_p}\bigl(\zeta^{s+jt+cj^2}+\zeta^{-s-jt-cj^2}\bigr).
$$
十三格上取 $B_1=B_{-10}$、$B_2=B_0$，下标 $1,2$ 标记两个对照场。两者的支撑均为 $\{\pm(a+jD):j\in\mathbb F_p\}$。每个正支系数是 $\zeta^{cj^2}$，负支取共轭。两支因 $p$ 为奇数而不相交。逐模功率均为一，平移稳定子都是 $a^\perp\cap D^\perp$。完整二点自相关也相同，因为它是同一逐模功率的逆变换。

当 $c\ne0$，配方给出
$$
B_c(s,t)=2\operatorname{Re}\left(G_c\,\zeta^{s-t^2/(4c)}\right),
\qquad G_c=\sum_j\zeta^{cj^2}.
$$
在十三格取 $c=-10$ 时，$-1/(4c)=1$，所以场值只依赖 $s+t^2$。每一个 $s-t^2/(4c)$ 等值层对每个 $t$ 各给一个 $s$。同一场值可合并多个这样的层，合并后每个 $t$ 的站点数仍相等。故所有纤维的 $D$ 权重均为零，实际上所有非零倍 $dD$ 的权重也为零。

这个全阶消失还可直接在整数群环中证明。把一个 $m$ 阶卷积项写成 $m$ 个有序标签 $(\sigma_i,j_i)$，其中 $\sigma_i=\pm 1$。落到目标 $dD$ 要求 $\sum_i\sigma_i=0$、$\sum_i\sigma_i j_i=d$，均在 $\mathbb F_p$ 中。对所有标签同时作 $j_i\mapsto j_i+u$，保持两个动量条件，并将总相位指数移动 $2cud$。对 $c,d\ne0$，随着 $u$ 变化遍历所有指数箱，故各箱计数完全相等。该论证也适用于 $m\ge p$ 发生绕回时。十三格二次卷积的两个计数向量分别是 $(2,2,\ldots,2)$ 与 $(26,0,\ldots,0)$。

零相位场在 $t\ne0$ 时为零，在 $t=0$ 时为 $2p\cos(2\pi s/p)$。二维商上未归一的 $D$ 纤维权重为
$$
w^{\rm sum}_0=-p,\qquad w^{\rm sum}_{2p}=1,\qquad
w^{\rm sum}_{2p\cos(2\pi j/p)}=2\quad(1\le j\le(p-1)/2).
$$
归一权重需除以 $p^2$。所以一般 $F$ 的开通判据是
$$
F(2p)+2\sum_{j=1}^{(p-1)/2}F\bigl(2p\cos(2\pi j/p)\bigr)-pF(0)\ne0.
$$
对任意 $d\ne0$，$\widehat{B_0^0}(dD)=0$，而当 $m\ge1$ 时，
$$
\widehat{B_0^m}(dD)=p^{m-1}\sum_{\substack{0\le l\le m\\m-2l\equiv 0\bmod p}}\binom{m}{l}.
$$
选定 $l$ 个负支后，第二个动量条件在 $m$ 个标签上给一个独立线性约束，恰有 $p^{m-1}$ 个解。这一非负整数在正偶数阶以及 $m\ge p$ 的奇数阶为正。零相位场首次在 $m=2$ 开启，系数为 $2p$。

一般奇素数上可取任意非零二次系数与零系数作对照。如果保留字面系数 $-10$，在 $p=5$ 时两个场重合，可改取别的非零系数。$p=2$ 时正负频支合并，上述结论的构造前提失效。配方给出的层可以更具体地计数。由 $j^2-k^2=(j-k)(j+k)$ 的可逆换元得 $|G_c|^2=p$，并有 $\overline G_c=G_{-c}=\left(\frac{-1}{p}\right)G_c$。因此 $p\equiv1\pmod4$ 时实部展宽给 $(p+1)/2$ 个取值，$p\equiv3\pmod4$ 时正弦在奇数格上单射，给 $p$ 个取值。$B_0$ 始终有 $(p+3)/2$ 个值。十三格的两种场分别有七、八个不同值。奇素数推广是有限群构造，实际五链选态和重叠强度只在此处的十三格端点认证。

把带标签复 Fourier 系数 $\widehat B(k)$ 压成逐模功率 $|\widehat B(k)|^2$，就丢掉了本例所需的相位。平移平均二点自相关和任意只按自由能量加权的功率和也丢掉这项信息。二次卷积对 $\widehat B(a+jD)\overline{\widehat B(a+(j-1)D)}$ 作相干求和。二次相位令各乘积扫过全部十三次根，零相位令它们同相。全套复系数及带字符的等值权保留这项信息。站点值分布也可区分这对场。两个场的四次站点平均分别为 $6p^2$ 与 $6p^3$，来自 $(G_c\zeta^s+\overline G_c\zeta^{-s})^4$ 的等数正负项及 $B_0$ 的 $t=0$ 层。高度、两个原弱钟和端点投影在两次读数中固定。格平移只在 $j$ 上给仿射相位，$cj^2$ 的非零二阶差分排除两场相差一个平移。

## 原谱核查与制备边界

固定公开基准 `9b17ba79a54606b9af5e225d10475dd8d7f4fd91`。此前工作用有理高度盒认证前十枚，第十枚是两种最低动量首次分开的实际编号。本文重放第十枚的端点计数和全动量谱，使用整带 $[10,51]$ 的零点计数 $0,10$ 与十个整数反号盒，六素数 Hardy 证书给第十枚高度盒 $[53444245672,53444245673]/2^{30}$。枚举 14,281 个反号代表覆盖全格。Higgs 最高峰隙 $>0.01163114$，弱重叠算子的胜出对上最小奇异值 $<0.02404$，其余动量的最小奇异值 $>0.09899$。重放时只在加载旧模块时允许其第 35 枚默认参考，随后禁用直接零点坐标入口。使用已发布的长截断 Hardy 符号将第十盒继续细化至宽 $2^{-145}$ 后，按左手余域的四维平方块作谱投影。所选内部线与 $u_h$ 的重叠 $b\in(0.34806012861,0.34806012863)$，$\mu\in(0.24225907728,0.24225907730)$，左余域最低线和次线的平方谱隙 $>2.48718$。这给出 $B_2^2$ 的投影强度 $\mu b\,26^2$。 [第十枚动量证书](https://github.com/the-omega-institute/trureturing-experiments/blob/85bc93e08a17f37dad91def7c8a164a1493882f9/experiments/ch39-omega-research/replay/ch39-first-prime-box-fermion-higgs-mismatch.py) · [六素数高度复算](https://github.com/the-omega-institute/trureturing-experiments/blob/3b35318143490c948a5dd32004fcc4ff3e4881c9/experiments/ch39-omega-research/replay/ch39-six-primes-first-ten-heights.py) · [已公开的左余域投影算法](https://github.com/the-omega-institute/trureturing-experiments/blob/c0816a5396efe6be9bc09c279fc0375b8999cc2b/experiments/ch39-omega-research/replay/ch39-first-nine-gw-yukawa-projection.py)

第十枚的另一条最低动量 $+f$ 对同一个纯 $+h$ 背景要求中性字符 $f-h$，它在 $\operatorname{span}(a,D)$ 外。两种 $B$ 的任意同站函数经纯 $+h$ 顶角都仍封闭这条支路。这里使用固定端点、固定投影和给定经典站场。它给出静态投影矩阵元，动力学跃迁率需要时间作用、场制备及相应观测定义。

公开的剩余平移障碍沿 $d_0=(0,0,1,1)$ 有 $h\cdot d_0=0$、$f\cdot d_0=4$、$D\cdot d_0=9$。原链和原凝聚场保持 $T_{d_0}$。由这些输入经平移等变运算产生的场仍保持它，无法向 $D$ 送出谱重。更强地，原输入保持 $\ker h$，而这两个制备场的整个 Fourier 支撑与 $\mathbb F_{13}h$ 都无交。单 $H$ 同站等变顶角在恒模凝聚场上也只获得常数倍。 [公开的剩余平移证书](https://github.com/the-omega-institute/trureturing-experiments/blob/85bc93e08a17f37dad91def7c8a164a1493882f9/experiments/ch39-omega-research/replay/ch39-residual-translation-yukawa-rule.py) · [公开的单希格斯同站结论](单希格斯同站等变汤川顶角在恒模凝聚场上只留一个倍率.md)

若为新中性场选原五步的自由中性拉普拉斯，最低模是常数，第一非零壳是五个分量中恰有一对 $+1,-1$ 的 20 个动量。两种制备仅有 $\pm a$ 落在此壳，因而都不属于最低非零壳的任意叠加。对该壳的任一个单模 $q$ 及其共轭，即使允许原 Higgs 动量的任意倍，也有 $D\notin\operatorname{span}(h,q)$，所以任何平移等变的线性或非线性运算都无法由这些输入产生 $D$。同时备齐多个壳模则有不同的算术上界。对第一非零壳的动量和作精确枚举，抵达 $D+\mathbb F_{13}h$ 至少需四个壳因子，而恰抵达 $D$ 至少需七个。五分量记法下，$D+3h=(2,0,-4,0,2)$ 可由四个壳因子给出。$D=(6,-1,-5,1,-1)$ 可写为 $(e_1-e_2)+5(e_1-e_3)+(e_4-e_5)$。这些是动量可达性。它们需要另给相干多模制备及具体作用，才能检验所需相位能否由壳内动力学生成。现有固定五链作用和原背景只给原谱，本例把 $B_1,B_2$ 当作外加场。 [实际与平滑背景的二十模对照](第十枚真实与平滑背景在第一非零动量壳上给出不同汤川强度.md)

在固定公开基准的研究地图及复算报告中，已有零点动量分离、残余平移、单希格斯等变与第一非零壳的选源证书。本文的增量是加入同支撑、同逐模功率且同稳定子的实中性场，给出共同指定通道在全阶关闭与二阶开启之间的区别。四个开放问题仍开放，第三问仍需由主联络导出物质内容及三代质量、混合和相应算符。

## 复算

在本目录用 Python 3.10+ 运行整数证书。它对 $p=3,5,7,11,13,17,19$ 比较等值纤维和卷积的两种精确计算，程序逐素数重放 $m=0$ 至 $p+2$，全阶由上面的配方或群环换元覆盖。脚本对两种场均使用未除二的实对称和。如果改用 $\operatorname{Re}\sum_j$，逐模功率改为 $1/4$，二次系数改为 $13/2$，平方强度除以 $16$。

~~~sh
python3 -B ch39-neutral-field-fourier-fibers.py
~~~

实际谱复算使用 `python-flint==0.9.0` 和 NumPy 2.5.4。将固定提交的 `experiments/ch39-omega-research/replay` 从公开实验仓解包至临时目录，传入解包后的复算目录。下例从书库工作树根运行，两个新文件保留在共同工作树中的实验目录。

~~~sh
repo=.cache/ch39-experiments-public
replay=experiments/ch39-omega-research/replay
pin=9b17ba79a54606b9af5e225d10475dd8d7f4fd91
(
  set -e
  set -o pipefail
  scratch=$(mktemp -d .cache/ch39-neutral-replay.XXXXXX)
  trap 'rm -r "$scratch"' EXIT
  git -C "$repo" archive "$pin" "$replay" | tar -xf - -C "$scratch"
  OPENBLAS_NUM_THREADS=1 python3 -B "$repo/$replay/ch39-neutral-field-fourier-fibers.py" --spectrum "$scratch/$replay"
)
shasum -a 256 "$repo/$replay/ch39-neutral-field-fourier-fibers."{md,py}
~~~
