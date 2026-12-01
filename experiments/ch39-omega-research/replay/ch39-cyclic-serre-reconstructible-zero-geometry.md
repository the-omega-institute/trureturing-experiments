# 从 Serre 联络重建零点时钟的五点几何

固定原五步环面的标记度量 \(G_0\) 及已发布构造的对称主极化 \(L\)。在满足四点 theta 取值判据的时钟相位上，荷三 \(SU(2)\) 联络的标记规范类能重建五点零概形 \(Z_t\)，并唯一确定 \(t\bmod 1\)。若再允许保持原点和 \(L\) 的底空间等距同构，恰好识别 \(t\) 与 \(-t\bmod 1\)。首枚实际零点与预定的平滑中点产生不同的点间距离，在这两种等价关系下都可区分。两者的普通迹 Yang–Mills 作用均为 \(24\pi^2\)。[已发布的首零点构造](https://github.com/the-omega-institute/trureturing-experiments/blob/5e5fe96ffd5292d280f1565bbd733ba82b82b54f/experiments/ch39-omega-research/replay/ch39-cyclic-serre-explicit-first-zero-theta.md) · [配套证书](https://github.com/the-omega-institute/trureturing-experiments/blob/5e5fe96ffd5292d280f1565bbd733ba82b82b54f/experiments/ch39-omega-research/replay/ch39-cyclic-serre-explicit-first-zero-theta.py)

## 固定的度量、极化与时钟

令 \(X=\mathbb R^4/\mathbb Z^4\)，协变 Gram 矩阵 \(G_0=I_4-\mathbf1\mathbf1^{\mathsf T}/5\)，原五步 \(v_i=e_i\)（\(1\le i\le4\)）和 \(v_5=-\sum_{i=1}^4 e_i\)，其中 \(e_i\) 是标记格基。用与物理取向相反的复取向，以及整二形式 \(f=(0,1,-1,0,1,0)\)（按 \(12,13,14,23,24,34\) 排列）的反向自对偶部分，定义发布证书中的正交复结构和 Kähler 类。\(L\) 是 \(c_1(L)=f\) 的唯一五步循环不变的对称主线丛，在发布证书的辛基中其半特征为 \((2\alpha;2\beta)=(1,1;1,0)\)。秩五共振源文提供原度量和同一壳钟。这里的联络是秩二 Serre 构造，使用标准迹作用。秩五共振源文中的 Wilson 权重、附加短线和超荷阈值处方属于该源文的分裂模型。[固定秩五源文 b4268aef](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [同版本复算](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py)

取正高度 \(T\) 的贝伦德弧首钟
\[
\theta_m=\arccos(1-m/1734),\qquad a=\theta_{724}-\theta_{244}>0,\qquad
t=\{aT/(2\pi)\},\qquad Z_t=\{tv_i\bmod\mathbb Z^4\}_{i=1}^5.
\]
称 \(t\) 合格，若 \(t\ne0\bmod1\)，且任意四个轨道点对 \(H^0(X,L^{\otimes2})\) 的取值同构。五步差 \(v_i-v_j\) 本原，故 \(t\ne0\) 时五点互异。任四点取值同构使五点 Cayley–Bacharach，且排除任意一张主 theta 除子的平移含四点，因为与反向平移的截面相乘会给出在该四点消失的 \(L^{\otimes2}\) 非零截面。发布证书对实际 Kähler 类证明，非零有效除子在面积不超过 \(f\cdot\omega\) 时只能取主极化这一陈类。因此它的斜率稳定论证适用于每个合格相位。逐点避开指定的循环不变 theta 除子是首零点证书中另一个结论，稳定性只用这里的四点判据。[首枚证书 §§3–4](ch39-cyclic-serre-explicit-first-zero-theta.md#4-实斜率与扩张) · [一般 Serre 稳定性与局部自由证明](ch39-metric-serre-three-charge-self-dual-bundle.md#3-构造扩张并检查实斜率)

合格条件只排除有限多个相位。对每组四点，取值行列式是沿实解析映射 \(t\mapsto(tv_{i_1},\ldots,tv_{i_4})\) 拉回的行列式线丛截面，换局部平凡化乘以非零因子。首枚实际相位上五个行列式均非零，故每个的零点沿整个实解析参数圆孤立。参数圆紧，零点有限。这个论证给出有限坏相位集和渐近密度，个别编号是否击中坏相位仍需判定。[首枚证书 §§3–4](ch39-cyclic-serre-explicit-first-zero-theta.md#3-外向区间计算)

## 唯一截面与规范等价

对合格 \(t\) 有局部自由扩张
\[
0\longrightarrow L^{-1}\longrightarrow E_t\longrightarrow L\otimes I_{Z_t}\longrightarrow0.
\]
张量 \(L\) 后，任一在 \(Z_t\) 消失的 \(L^{\otimes2}\) 截面也在其中任四点消失，故 \(H^0(X,I_{Z_t}\otimes L^{\otimes2})=0\)。左正合性给出 \(H^0(X,E_t\otimes L)=\mathbb C\)。在每个零点，用参数 \(x,y\) 写极大理想 \((x,y)\) 的 Koszul 扩张，注入 \(\mathcal O\to E_t\otimes L\) 的分量在局部自由基中生成 \((x,y)\)。这是因为 Serre 类在该点的分量非零，局部扩张为 Koszul 生成元的单位倍。点外该注入为子线丛。于是唯一截面的零概形恰为 \(Z_t\)，其理想层和位置可由固定 \(L\) 与 \(E_t\) 重建。[局部扩张的计算](ch39-metric-serre-three-charge-self-dual-bundle.md#3-构造扩张并检查实斜率)

反向也成立。环面的 \(K_X\simeq\mathcal O\)，Kodaira 消没与 Serre 对偶给出 \(H^1(X,L^{-2})=0\)。Ext 正合列和 Serre 对偶把 \(\operatorname{Ext}^1(I_{Z_t}\otimes L^{\otimes2},\mathcal O)\) 认作五点取值映射的对偶之核。一维核的非零元各有五个非零坐标，因为任四点取值同构。任意两个非零扩张类相差标量，可由端项的标量同构吸收，因此同一 \(Z_t\) 给出同一个全纯丛同构类。稳定丛上的 Hermitian–Einstein 联络在酉规范同构意义下唯一，行列式平凡化可用常数标量校正。反之，覆盖恒等的酉规范同构保存联络的 \((0,1)\) 部分，故保存全纯丛，也保存上面恢复的零概形。对固定标记，令 \(A_t\) 表示此自对偶联络，则
\[
[A_t]_{\mathrm{gauge}}=[A_s]_{\mathrm{gauge}}
\quad\Longleftrightarrow\quad E_t\simeq E_s
\quad\Longleftrightarrow\quad Z_t=Z_s
\quad\Longleftrightarrow\quad t=s\bmod1.
\]
最后一步可拿 \(t e_1\) 比较 \(Z_s\) 的五个点。它只可能与 \(s e_1\) 一致，因为其余四个候选各有在第二至第四坐标之一上的非零分量。这个等价判据比较时钟相位。对两个实际零点编号，标记等价的充要条件是 \(a(\gamma_m-\gamma_n)\in2\pi\mathbb Z\)。[Serre 扩张与 HE 联络](ch39-metric-serre-three-charge-self-dual-bundle.md#4-原定向下的联络手征与作用) · [Uhlenbeck–Yau](https://doi.org/10.1002/cpa.3160390714)

如放宽底空间标记，只取保持原点、\(G_0\) 及全纯线丛 \(L\) 的全纯等距同构。对这样的 \(\phi\)，拉回给出
\[
[\phi^*A_s]_{\mathrm{gauge}}=[A_t]_{\mathrm{gauge}}
\quad\Longleftrightarrow\quad \phi(Z_t)=Z_s .
\]
这是重建与扩张唯一性的自然性，且 \(\phi\) 保持求解 HE 方程的 Kähler 度量。以下在本例给出该群。令 \(P\) 为 \(\mathbb R^5\) 到 \(\mathbf1^\perp\) 的正交投影，\(b_i=P\epsilon_i\)（\(\epsilon_i\) 为 \(\mathbb Z^5\) 标准基）。\(v_i\mapsto b_i\) 是等距格同构，因为 \(b_1,\ldots,b_4\) 的 Gram 为 \(G_0\) 且 \(b_5=-\sum_{i=1}^4 b_i\)。格为 \(A_4^*=P\mathbb Z^5\)。对整数代表 \(m\)，
\[
5\|Pm\|^2=\sum_{i<j}(m_i-m_j)^2.
\]
非恒定 \(m\) 可按一个整数截面切为大小分别为 \(r,5-r\) 的两组，至少有 \(r(5-r)\ge4\) 对差的平方大于等于一。等号要求 \(r=1\) 或 \(4\)，每组内部恒定，两组相差一，故最短非零格向量恰是 \(\{\pm b_i\}\)。任何固定原点的平坦环面等距同构由格等距线性映射诱导。它排列这五对最短向量。同号 \(b_i,b_j\)（\(i\ne j\)）内积为 \(-1/5\)，所以所有符号必须一致。保 \(L\) 要求保 \(f\)，而 \(f(v_i,v_j)=1\) 恰在 \(j=i+2\bmod 5\)，因此保 \(f\) 的排列是这条有向五循环的旋转。旋转 \(R\) 和总反号 \(-I\) 确实保 \(G_0,J,L\)，分别由循环不变性和 \(L\) 的对称性给出。所取群恰为 \(\{\pm R^j:0\le j<5\}\)。[原循环与极化特征](ch39-cyclic-serre-explicit-first-zero-theta.md#2-周期矩阵与唯一对称特征)

其中 \(R^j\) 只排列 \(Z_t\)，\(-I\) 把 \(Z_t\) 送到 \(Z_{1-t}\)。故允许这些底空间同构后，等价恰为 \(s=t\) 或 \(s=1-t\bmod1\)，即两者的 \(\tau=\min(t,1-t)\) 相同（取 \(t\in[0,1)\)）。对实际纵坐标可写为 \(a(\gamma_m\pm\gamma_n)\in 2\pi\mathbb Z\)，任一符号成立即可。任意格等距同构都保距离，联络拉回等价的证明还要求保持 \(L\) 和复结构。若考虑平移，主极化的同态 \(x\mapsto T_x^*L\otimes L^{-1}\) 是同构，所以单独保 \(L\) 的平移仅有恒等。[极化同态，Milne §11](https://www.jmilne.org/math/CourseNotes/AV.pdf)

## 最短提升与距离反演

置换五个坐标保持格和度量，故任意一对不同零点的测地距离相同。相位可取 \(\tau\in[0,1/2]\)，因为反号是等距同构。计算 \(\tau(b_1-b_2)=\tau(\epsilon_1-\epsilon_2)\) 到格 \(A_4^*\) 的距离。对任意 \(m\in\mathbb Z^5\) 写 \(k=m_1-m_2\)，提升差的平方为
\[
\|\tau(\epsilon_1-\epsilon_2)-Pm\|^2
=2\tau^2-2\tau k+\|Pm\|^2 .
\]
当 \(k\le0\)，最小仿射部分为零，由 \(m=0\) 达成。当 \(k=1\)，上面的最短格向量证明给 \(\|Pm\|^2\ge4/5\)，且 \(m=\epsilon_1\) 达到等号。当 \(|k|\ge2\)，Cauchy–Schwarz 给出 \(\|Pm\|^2\ge k^2/2\)。对 \(k\ge2\) 有 \(k^2/2-2\tau k\ge k(k-2)/2\ge0\)，负 \(k\) 已被零提升覆盖。因此
\[
d^2=\min(2\tau^2,\ 2\tau^2-2\tau+4/5).
\]
第一支在 \(0\le\tau\le2/5\) 递增到 \(8/25\)。第二支写成 \(3/10+2(1/2-\tau)^2\)，在 \(2/5\le\tau\le1/2\) 递减到 \(3/10\)。

对给定平方距离 \(y\)，全部参数解为
\[
 \tau=\sqrt{y/2}\quad (0\le y\le8/25),\qquad
 \tau=\tfrac12-\sqrt{(y-3/10)/2}\quad(3/10\le y\le8/25).
\]
各支给 \(t=\pm\tau\bmod1\)，实际联络只取合格相位。两支在 \(8/25\) 合并，在 \([3/10,8/25)\) 给出不同的 \(\tau\)。有限坏相位无法消去整个两解区间，所以点间距离能分离某些规范类，却无法给出完整等价判据。例如几何公式在 \(\tau=31/80,39/80\) 都给 \(y=961/3200\)。若使用固定原点，也可取恢复点到原点的距离 \(r_0\)。零提升给 \(\tau\sqrt{4/5}\)，任一非零格提升由三角不等式给至少 \((1-\tau)\sqrt{4/5}\)，故 \(r_0^2=(4/5)\tau^2\) 单独确定 \(\tau\)。[精确格复算](ch39-cyclic-serre-reconstructible-zero-geometry.py)

## 实际零点的分布

以正纵坐标排序、按重数计的非平凡零点 \(\gamma_n\)，代入原一钟 \(t_n=\{a\gamma_n/(2\pi)\}\) 得到 Haar 等分布。对任一非零整数 Weyl 指标 \(m\)，频率 \(|ma|>0\)。固定频率时，Landau 公式的复零点指数和为 \(O_m(T)\)。函数方程把同高实部关于 \(1/2\) 配对，配合 Ford–Zaharescu 的离线计数界，把复零点指数和换成纵坐标指数和的误差为 \(O_m(T/\log T)\)。除以 \(N(T)\sim T\log T/(2\pi)\) 后均值趋零。同高的末尾部分只涉及 \(O(\log T)\) 项，因此按编号取极限也成立。这一论证适用实际零点的全部正纵坐标，无需临界线假设。有限坏相位的编号自然密度为零，故把分母限于合格编号也得到同一分布。[固定公开实验 c93ba236 的逐字符证明](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-six-magnetic-box-frequency.md#逐字符的零点平均) · [Ford–Zaharescu 式 (1.1) 与引理 2](https://arxiv.org/pdf/math/0405459v2)

\(\tau\) 在 \([0,1/2]\) 上的密度为 \(2\)。令 \(Y=d^2\)，用上面的反演算两支上满足 \(Y\le y\) 的 \(\tau\) 区间长度，得编号自然密度
\[
F_Y(y)=
\begin{cases}
0 & y\le0,\\
\sqrt{2y} & 0<y\le 3/10,\\
\sqrt{2y}+\sqrt{2y-3/5} & 3/10<y<8/25,\\
1 & y\ge 8/25 .
\end{cases}
\]
各阈值的原像有限，故严格和非严格阈值的极限相同。无原子。在 \(0<y<8/25\) 的几乎处处密度为
\[
 f_Y(y)=\frac{1}{\sqrt{2y}}
     +\mathbf 1_{(3/10,\,8/25)}(y)\frac{1}{\sqrt{2y-3/5}},
\]
其中第二项只在所标区间内取值，区间外为零。\(y\) 在整个支撑外的密度为零。距离 \(d\) 在 \(r\ge0\) 的分布函数为 \(F_Y(r^2)\)，在 \(0<r<\sqrt{8/25}\) 的密度为 \(\sqrt2\) 加上仅在 \(r>\sqrt{3/10}\) 出现的 \(2r/\sqrt{2r^2-3/5}\)。两个平方距离分支的概率质量分别为 \(4/5,1/5\)。

## 首枚实际零点与预定平滑中点

实际高度使用发布证书的二进有理端点 \((j,j+1)/2^{144}\)，其中 \(j=315214903837090054196991144341761833617343424\)。端点全带计数为 \(0,1\)，Hardy \(Z\) 异号。平滑高度 \(g_1\) 用预定规则 \(1+\vartheta(g_1)/\pi=1/2\) 的上升支，\(\vartheta(u)=\Im\log\Gamma(1/4+iu/2)-(u/2)\log\pi\) 取连续分支。在 \(14,15\) 两端认证变号，并用精确二进二分 120 次。由
\(\Re\psi(a+ib)=-\gamma_{\rm E}+\sum_{k\ge0}[1/(k+1)-(k+a)/((k+a)^2+b^2)]\)（\(a>0\)），每项随 \(b>0\) 严格增加，故 \(\vartheta'\) 递增。在 \(14\) 的 Arb 下界大于 \(2/5\)，认证整个盒上单调和上升支根唯一。[预定的平滑对照和留出设计](ch39-cyclic-serre-zero-holdout-design.md) · [平滑计数的定义](零点相对平滑计数的偏移如何改变规范交点.md)

下表为严格开区间。两个输入均用原壳首钟和同一 \(L,G_0\)。五个取值行列式均复用发布证书的阶二 theta 基、逐行正归一及截断 \(N=8\) 的尾界 \(5.92\times10^{-87}\)。[复算程序](ch39-cyclic-serre-reconstructible-zero-geometry.py)

| 量 | 实际首枚 \(\gamma_1\) | 平滑首枚 \(g_1\) |
| --- | --- | --- |
| 高度 | \((14.13472514173469379045725,\ 14.13472514173469379045726)\) | \((14.51791962826223365054196,\ 14.51791962826223365054197)\) |
| \(t\) | \((0.92708282782569018223119,\ 0.92708282782569018223120)\) | \((0.95221618023367102266357,\ 0.95221618023367102266358)\) |
| \(d^2\) | \((0.01063382799579588391491,\ 0.01063382799579588391492)\) | \((0.00456658686292202376451,\ 0.00456658686292202376452)\) |
| \(d\) | \((0.10312045381880300818925,\ 0.10312045381880300818926)\) | \((0.06757652597553401727041,\ 0.06757652597553401727042)\) |
| \(F_Y(d^2)\) | \((0.14583434434861963553761,\ 0.14583434434861963553762)\) | \((0.09556763953265795467285,\ 0.09556763953265795467286)\) |
| 五个 \(\lvert\det\rvert\) 各自 | \((0.0002443392373747,\ 0.0002443392373749)\) | \((0.00002007837543957,\ 0.00002007837543958)\) |

平方距离之差严格在 \((0.00606724113287386015039,\ 0.00606724113287386015041)\)。表中的分位是以实际零点的极限分布给两项读数定位。有限复算只用 \(n=1\)，第 \(2\) 至 \(257\) 枚仍为预登记留出。[留出设计](ch39-cyclic-serre-zero-holdout-design.md)

## Yang–Mills 读数与动力学范围

在复取向上 \(c_2(E_t)=5-f^2=3\)。换回物理取向后 \(\int_{\mathrm{phys}}\operatorname{ch}_2(E_t)=3\)，零 Einstein 常数使联络曲率自对偶。沿用标准内积 \(-\operatorname{tr}_{\mathbb C^2}\) 及 \(\mathcal{YM}(A)=\|F_A\|_2^2\)，能量恒等式给
\[
\mathcal{YM}(A)=8\pi^2\int_{\mathrm{phys}}\operatorname{ch}_2(E_t)+2\|F_A^-\|_2^2
=24\pi^2 \quad\text{于 } A=A_t .
\]
所有合格相位处同为该荷扇区的绝对极小，且欧氏应力逐点为零。对每一固定联络，基本和对偶味表示各在全部自旋结构及全部平坦酉线扭转下保有连续手征核 \((3,0)\)。正谱有依赖该联络的一致扭转谱隙。作用值、荷与这些核维数均无法分辨上述两份联络。普通 YM 的极小条件在这族上不给出相位选择。[作用、手征与谱隙](ch39-metric-serre-three-charge-self-dual-bundle.md#4-原定向下的联络手征与作用)

实际零点的选择可改变曲率联络的规范类。还可以断言存在区分这两份标记联络的基点 Wilson 环迹。若所有基点闭路的迹相同，在两份 \(SU(2)\) 和乐的联合像的紧闭包中，两份二维酉表示的特征标将相同。紧群的特征标正交性给出固定的酉交织子，乘常数可令行列式为一。用两份平行移动把它延拓到每个底点，闭路的交织性保证路径无关，给出覆盖恒等的规范同构，与距离区间矛盾。这是存在性判定，具体闭路和谱值未参与复算。[紧群特征标，Bröcker–tom Dieck](https://doi.org/10.1007/978-3-662-12918-0)

可重建的距离是固定 \(L\) 的截面零概形在 \(G_0\) 下的测地长度。固定 \(E_t\) 并允许同一极化类的任意代表 \(L\otimes P\)，就能看到线丛选择的作用。由上半连续性，\(h^0(I_{Z_t}\otimes L^{\otimes2}\otimes P)=0\) 在 \(P=\mathcal O\) 的某个邻域内成立。邻域内取非平凡 \(P\in\operatorname{Pic}^0(X)\)，有 \(h^0(P)=0\)，因为零陈类的非零有效除子将有正 Kähler 面积。把扭转后的 Serre 列再张量 \(P\)，两端都无截面，得到 \(h^0(E_t\otimes L\otimes P)=0\)。这里考察极化类的邻近代表，它们可失去对称性。在原构造中，循环不变性和对称性固定了用于重建的 \(L\)。[上半连续性，Stacks Project](https://stacks.math.columbia.edu/tag/0D4I)

整体缩放 \(G_0\mapsto\ell^2G_0\) 时，距离乘 \(\ell\)，四维二形式的 Hodge 星与普通 YM 作用保持原值。把内度量长度换成具体物理质量，需要物质算子、谱和尺度匹配。这里的距离与分布已经定义在合格的经典解族上，尚无从同一主联络推导的动力学项以它们选定相位。原 §33.9 的四问仍开放，包括规范阈值和电弱标度、三代与相互作用手征测度、味与质子选择、引力与暗能量。[第 39 章 §33.9](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [《Omega 统一》第十五章 §15.3](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q1-action-and-ew)

## 复算

在同目录以 Python 3.12.13、python-flint 0.9.0 运行，默认使用单线程 256 位 Arb。程序以 SHA-256 固定已发布证书、其依赖和所用文本。格复算先用零提升把最优剩余距离界在 \(\sqrt2\,\tau\) 内，三角不等式给最优格向量范数至多 \(2\sqrt2\,\tau\le\sqrt2\)。令整数代表 \(m_5=0\)，Cauchy–Schwarz 给 \(|m_i-m_5|\le\sqrt2\|Pm\|\le2\)。在 \([-2,2]^4\) 中精确保留 51 个范数平方至多二的提升。每个距离竞争式减去共同二次项后是关于 \(\tau\) 的仿射式，只需在两段的端点逐个比较。程序同时枚举保 \(f\) 的排列、核对密度分界和两份首钟的外向区间。[复算程序](ch39-cyclic-serre-reconstructible-zero-geometry.py)

复算退出码为 0，标准错误为空。含末尾换行的 1242 字节标准输出的 SHA-256 为 199d944bef74d3e5b1b40bb2174382cefe98b7c503bd1bcf04f38f77936dd1c3。

~~~sh
python3 -B ch39-cyclic-serre-reconstructible-zero-geometry.py
~~~
