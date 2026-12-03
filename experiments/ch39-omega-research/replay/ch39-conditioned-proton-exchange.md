# 固定算术窗内的质子交换相消与有限读数

取《OMEGA 统一》§9.4.3 的同规范型电流 $J_L=\overline{QL}$ 和 $J_D=QQ$。本文的 $c_6=\ell^\dagger K^{-1}b$ 是无量纲高斯交换读数，吸收了共同的整体归一化。背景使用十九点贝伦德球壳的原双钟 $u,d$ 和固定的有限素数相位 $z_p=p^{i\gamma}$。保留固定五站误差窗、正差钟带与已发表六面味窗的交集 $W$。其中五站为 $0,6,9,11,14$，各真值距参考至多 $2\times10^{-5}$，正带为 $[93.405,93.423]$ 纳周，两个味读数相对误差各小于 $10^{-3}$。参考编号为 $2{,}852{,}211{,}511$。书面论证使用固定提交的算术输入和该窗口的区间面积证书。[第 9.4.3 节][chapter] · [研究基线][baseline] · [联合窗及证书][window] · [联合等分布][haar]

## 正密度迫使分子恒等

把未知条目设为固定系数的 Laurent 多项式，变量为 $x=e^{2\pi iu},y=e^{2\pi id}$ 和 $z_p$。令 $K$ 为 $n\times n$，在允许域 $U$ 上 $|\det K|\ge\delta>0$。当 $U$ 为连通开域时 $c_6$ 在 $U$ 上实解析。环面上的共轭用反转指数及共轭系数精确实现，故

$$
D=\det K,\qquad P=\ell^\dagger\operatorname{adj}(K)b,\qquad c_6=P/D.
$$

源的共轭因此保留有限频谱。$P$ 和 $D$ 作为 Laurent 多项式均在整个相位环面有定义。$D$ 的下界保证所取交换样本定义且避开极点。分子恒等按原相位变量收集同一指数的字贡献。若给出冗余相位坐标，先按原相位关系合并字符。

实际正零点按高度和解析重数编号。对角色 $(h,j,\nu)$，原钟角差为 $\alpha=\theta_{724}-\theta_{244}$ 和 $\beta=\theta_{724}-\theta_{804}$，其中 $\theta_s=\arccos(1-s/1734)$。频率是 $\lambda=h\alpha+j\beta+\log R$，$R=\prod_p p^{\nu_p}$。若 $R=1$，素数唯一分解给出 $\nu=0$，原双钟的整数独立性排除非平凡零频率。若 $R\ne1$，$\lambda=0$ 会使 $R^i$ 等于代数数 $e^{-i(h\alpha+j\beta)}$，与 Gelfond–Schneider 定理矛盾。冻结 RH 将 Landau 固定频率和化成实际高度和。对每个非零频率，该和为 $O_\lambda(T)$，包括素数幂主项。以 $N(T)\sim T\log T/(2\pi)$ 归一化后用 Weyl 判据，得到原双钟与有限素相位的乘积 Haar 极限。按编号截断时，同高度块由 $N(T+1)-N(T-1)=O(\log T)$ 控制。[冻结 RH][rh] · [原频率证明、Landau 公式与编号极限][haar]

取固定条件集 $E$，例如 $W\times(S^1)^r\subset U$。如果 $E$ 的边界 Haar 零测且 $\mu(E)>0$，计重编号密度为 $\mu(E)$。固定闭窗只需将其边界计入零测集。已发表的 $W$ 面积位于 $[2.51639655092433,2.51639655092435]\times10^{-20}$，其边界由五站非常数解析水平集、角带边和味弧边给出。若 $P\not\equiv0$，闭集 $\{P=0\}$ Haar 零测。证明可由变量数归纳。乘上单项式清除负指数，按最后一变量展开。在至少一个非零系数多项式的零集之外，每支切片只有有限个根。系数的例外集经归纳以及 Fubini 给出零测。由等分布和闭集上界，命中的全部编号上密度为零。除以 $E$ 的正密度后，

$$
\lim_{N\to\infty}
\frac{\#\{k\le N:t_k\in E,\ c_6(t_k)=0\}}{\#\{k\le N:t_k\in E\}}
=
\begin{cases}
1 & P\equiv0,\\
0 & P\not\equiv0.
\end{cases}
$$

对这种全局定义的分子，零密度的一侧只需要保留编号集有正下密度。固定窗边界条件用来辨识分母及条件分布。若只给连通开域上的实解析分子，同一论法需要条件经验测度在域内有绝对连续的弱极限，此时非恒等解析函数的相对闭零集为零测。定义域不连通时按连通分支应用。条件落在低维相位关系上时，解析结论只能在有相应绝对连续极限的支撑上应用。随编号收缩的窗、逐编号改系数及密度为零的分母需要其他输入。当前推导给固定窗的极限，无有限高度收敛率。[正密度窗][window] · [实解析零集的零测性](https://arxiv.org/abs/1512.07276)

## 可事先登记的支撑和读数界

设 $S_\ell,S_b,S_K$ 分别为两列源和矩阵所有元素的支撑并集。将 $0S=\{0\}$，将 $jS$ 定义为 $j$ 个 $S$ 的 Minkowski 和。每项伴随子式有 $n-1$ 个矩阵因子，因此

$$
\operatorname{supp}P\subset -S_\ell+(n-1)S_K+S_b,\qquad
\operatorname{supp}D\subset nS_K.
$$

若在字的整数指数上用 $\ell^1$ 半径 $R_\ell,R_K,R_b$，分子字长至多 $R=R_\ell+(n-1)R_K+R_b$，分母字长至多 $nR_K$。逐坐标半宽 $r_{\ell j},r_{Kj},r_{bj}$ 同样相加得到 $r_j$，分子最多有 $\prod_j(2r_j+1)$ 项。若用 Laurent 系数的 $\ell^1$ 范数，设矩阵条目范数上界为 $M$，两源各自逐条目的范数总和为 $L,B$。Leibniz 展开和卷积不等式给出 $\|P\|_1\le LB(n-1)!M^{n-1}$，$\|D\|_1\le n!M^n$。实际支撑允许通过系数合并进一步缩小。

对事先固定的支撑 $S$，记分子系数列为 $a$。在 $m$ 个已编号的样本处取矩阵 $V_{kj}=t_k^{s_j}$。已知 $|D(t_k)|\le D_{\max}$ 及 $\sigma_{\min}(V)\ge s>0$ 时，

$$
\max_k |c_6(t_k)|\ \ge\ \frac{s}{D_{\max}\sqrt m}\|a\|_2 .
$$

这是 $\|Va\|_2\ge s\|a\|_2$ 与 $\|Va\|_2\le D_{\max}\sqrt m\,\max|c_6|$ 的合用。实系数可将同一复读数的实虚部堆叠，$m$ 仍计复读数个数。已知各读数模长至多 $\eta$ 时，同式给出 $\|a\|_2\le D_{\max}\sqrt m\,\eta/s$。精确零读数推出恒等，区间含零的读数给出系数上界。正密度窗内理论上总能逐行补足秩。当前行空间若在支撑列数以下，选其任意非零零空间向量对应一个非零分子。正密度窗中的命中点几乎全避开该分子的零集，因此存在下一行使秩增一。这个论证本身不给首批编号上界。

全环面上也有 $\sup|c_6|\ge\|a\|_2/D_{\max}$，前提是 $c_6$ 全域有定义且 $D_{\max}$ 全域有效。在固定正体积窗里，把 Parseval 的单位矩阵替换为正规化的字符 Gram 矩阵 $G_E=\int_E V(t)^*V(t)\,d\mu(t)/\mu(E)$，其中 $V(t)$ 是一行采样向量。零集论证给 $G_E\succ0$，从而窗内本质上确界至少是 $\sqrt{\lambda_{\min}(G_E)}\|a\|_2/D_{\max}$。对边界零测的固定窗应用等分布，也可在实际编号序列上得到至少这个上确界。这个窗内界依赖支撑和窗，极窄窗会降低某些频率方向的可辨性。

## 独立素相位的近零比例

若固定其余坐标后 $P=A+Bz_p$，$z_p$ 仍为均匀圆相位，且 $|B|\ge b_0>0$、$|D|\le D_{\max}$，令 $r=\varepsilon D_{\max}<b_0$。事件 $|c_6|\le\varepsilon$ 被包含在半径 $r$ 的圆盘截取半径 $|B|$ 的圆所得弧内。半弧角 $\phi$ 小于 $\pi/2$，半弦长 $|B|\sin\phi\le r$，故条件比例的上界为

$$
\frac{1}{\pi}\arcsin\!\left(\frac{\varepsilon D_{\max}}{b_0}\right).
$$

该界在给定其余坐标下成立并可积分。当 $|A|=|B|$ 时，事件 $|P|\le r$ 的比例恰为 $(2/\pi)\arcsin(r/(2|B|))$，适用 $0\le r\le 2|B|$。若 $B$ 没有一致下界，可将 $|B|<b_0$ 的条件概率加入上式。使用原双钟窗时，素数相位的独立性来自乘积 Haar。该概率界控制实际零点的条件上密度。若近零集的边界满足零测则有对应的概率极限。窗若同时筛选测试用的素相位，需要使用筛选后的条件分布。

## 两条路径的区间证书

定 $x=e^{2\pi iu}$、$z=z_2$，取

$$
q=x(a+bz),\qquad
K=\begin{pmatrix}2&-q\\-\bar q&3\end{pmatrix},\qquad
\ell=e_1,\qquad b_{\rm source}=e_2 .
$$

在 $|a|+|b|\le1$ 上，Sylvester 判据给 $K\succ0$，$5\le D=6-|q|^2\le6$，$P=q$ 恰有两项允许支撑。$a,b$ 是固定的两条路径系数。取示例值 $a=1/2,b=1/3$，只用预先发表的两个固定规范尺度见证编号和原味窗。Arb 用精确二进端点重算全临界带计数，在每个计数盒内用更窄的 Hardy $Z$ 异号盒隔离一个简单零点。正带编号是五站记录的参考自身，五站差恰为零。证书逐编号核对有号角带与味弧，并用矩阵直接求逆复核封闭式。负带编号也通过原味窗和已发表的规范容差，作为两行复系数检验的第二个样本。[计数端点和规范流][zeros] · [固定味角色][character] · [区间数据](ch39-conditioned-proton-exchange.json)

| 正零点编号 | 正带五站与味联合窗 | $|c_6|$ 有向端点 |
| ---: | --- | --- |
| $1{,}665{,}780{,}304$ | 差钟为负 | $[0.072861913624,0.072861913625]$ |
| $2{,}852{,}211{,}511$ | 通过 | $[0.059129939757,0.059129939758]$ |

正带单行 $[x,xz]$ 在实系数上有最小奇异值 $\sqrt{1-|\Re z|}\in[0.528407514864,0.528407514865]$。因此这个窗内的单次复读数对任意合格实系数有 $|c_6|\ge0.088067919144\|(a,b)\|_2$。同一个单行在复系数上容许 $a=-bz$。在两枚预选编号上用复系数，最小奇异值为 $\sqrt{2-|z_1+z_2|}\in[0.852630715931,0.852630715932]$，两次读数给 $\max|c_6|\ge0.100483493513\|(a,b)\|_2$。该复系数证书的两个样本跨正负带。两式由二阶 Gram 矩阵得到，其对角为列的平方范数，非对角为两列内积。代码独立检验 Vandermonde 行列式 $|\det V|=|z_2-z_1|$，其中此式的下标指两行。指定非零示例还有全域界 $|c_6|\ge(|a|-|b|)/6=1/36$。若取等振幅 $a=b=1/2$，允许某个相位精确相消，同时独立素相位给出 $arepsilon\le1/6$ 时近零条件上密度至多 $(2/\pi)rcsin(6arepsilon)$。这些系数与编号的选择未使用质子衰变数据。

在复算包中取同目录的程序、结果 JSON 及固定的窗证书 JSON。Python 3.12.13、python-flint 0.9.0，单线程 192 位与 256 位的有向十进制输出逐字节一致。[程序](ch39-conditioned-proton-exchange.py) · [复算包](../ch39-omega-math-replay.zip)

~~~sh
python3 -B ch39-conditioned-proton-exchange.py > recomputed.json
cmp ch39-conditioned-proton-exchange.json recomputed.json
python3 -B -O ch39-conditioned-proton-exchange.py --bits 256 > recomputed.json
cmp ch39-conditioned-proton-exchange.json recomputed.json
~~~

## 交换恒等、全阶选择定则与既有结果

即使两支源可以相互混合，选 $b_{\rm source}=Ke_2$、$\ell=e_1$ 也有 $P=D e_1^\dagger e_2=0$。这个 Laurent 恒等覆盖整个树图，且源的裸重叠 $-q$ 可以非零。同规范型源容许 $b_{\rm source}=Ke_2+\lambda e_1$，此时交叉系数变成 $3\lambda/D$。因此一个只保留 $\lambda^0$ 的截断可恒零，首次保留该扰动就有非零系数。若 $\lambda$ 是微扰参数，分母零阶可逆时，给定阶的交换消去等价于分子同阶系数消去。独立接触项也会改变匹配出的 Wilson 系数。

§9.4.3 已给固定源对全部等变正核的混合 Gram 判据，并给整个电流多重态的 $\operatorname{Hom}_G(R_D,R_L)$ 选择规则。若完整作用、测度、真空和允许插入共同保有无反常对称，且 $\operatorname{Hom}_G(R_D,R_L)=0$，Ward 恒等式排除该跨源 Wilson 项，涵盖各阶交换、接触项与辐射修正。若要禁绝单质子衰变，还必须核查所有相关算符、背景和可用的带荷插入。精确重子三重性可在这些前提下提供选择定则。单独调一个树图分子给出的保护仍限于该交换。

公开索引已含固定 Wilson 因子的全角非恒零、约束面概率下的有限编号检测和联合窗近零界，也含固定高度下对动量读数的有理插值。双钟与素相位的乘积 Haar 和当前正带联合窗面积也已发表。本例的增量是将这些固定输入用于一类**相位依赖的矩阵交换核**。伴随分子给出条件密度二分、有限字长证书及误差界。有限例直接用联合窗中的编号检验实系数的两项支撑，另用同物理谱的负带编号检验复系数支撑。[既有全角证书][all-angle] · [联合窗 Wilson 因子界][window-floor] · [既有动量插值][momentum] · [查重索引][index]

本研究推进原第三问中对质子交换选择定则的检验。证据分别为调用冻结 RH 的书面推导和 Arb 有向区间证书。当前共同主联络仍需导出重辅场的表示、两支源、核及独立接触项，并给出完整非反常对称或全阶匹配。本文用的有限作用和归一化为模型输入。第一、二、四问的无拟合推导仍需各自的物理条件，且必须与第三问由同一作用同时满足。[原四问][four] · [第三问的细化验收][roadmap]

[chapter]: https://github.com/the-omega-institute/trureturing-books/blob/9f1237a75a8d1e4fddbbe1b3dfcc8198fefa1432/books/omega-unification/en/ch09-proton-stability-and-baryon-triality.md#sec-ou-ch09-nonliftable-b3-and-character-fork
[baseline]: https://github.com/the-omega-institute/trureturing-experiments/tree/68467e75fc94a2e7c3ee3ea2068df9ab2b340c6a/experiments/ch39-omega-research
[window]: https://github.com/the-omega-institute/trureturing-experiments/blob/48c626c1936aeedaf0fb8e5e67ac56f4d18789ed/experiments/ch39-omega-research/replay/ch39-gauge-alias-flavor-density.md
[haar]: https://github.com/the-omega-institute/trureturing-experiments/blob/68467e75fc94a2e7c3ee3ea2068df9ab2b340c6a/experiments/ch39-omega-research/replay/ch39-two-clocks-prime-phases.md
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[zeros]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[character]: https://github.com/the-omega-institute/trureturing-experiments/blob/94af00fe098389e18a50d5f2740b493ab236384c/experiments/ch39-omega-research/replay/ch39-two-gauge-zeros-minimal-flavor-character.md
[all-angle]: https://github.com/the-omega-institute/trureturing-experiments/blob/8aa283503fa3f3ad32f6739004b53ebd3734ca21/experiments/ch39-omega-research/replay/ch39-proton-factor-all-orders.py
[window-floor]: https://github.com/the-omega-institute/trureturing-experiments/blob/8aa283503fa3f3ad32f6739004b53ebd3734ca21/experiments/ch39-omega-research/replay/ch39-proton-joint-window-floor.py
[momentum]: https://github.com/the-omega-institute/trureturing-experiments/blob/8aa283503fa3f3ad32f6739004b53ebd3734ca21/experiments/ch39-omega-research/replay/ch39-proton-mixed-samples.md
[index]: https://github.com/the-omega-institute/trureturing-experiments/blob/8aa283503fa3f3ad32f6739004b53ebd3734ca21/experiments/ch39-omega-research/README.md
[four]: https://github.com/the-omega-institute/trureturing-books/blob/9f1237a75a8d1e4fddbbe1b3dfcc8198fefa1432/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[roadmap]: https://github.com/the-omega-institute/trureturing-books/blob/9f1237a75a8d1e4fddbbe1b3dfcc8198fefa1432/books/omega-unification/en/ch15-unified-verdict-and-open-roadmap.md#153-the-four-refined-open-problems
