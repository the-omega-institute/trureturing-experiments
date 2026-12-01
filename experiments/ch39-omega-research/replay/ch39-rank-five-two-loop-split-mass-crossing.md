# 秩五模型的分裂双重态在扩大 KK 标尺后有唯一纯规范两圈交点

在原秩五磁线模型的连续闭相位盒中，对论文表 2 的每个 \(1\,\mathrm{TeV}\) 边际输入组合，都有唯一一对 \((\mu,M_{\rm KK})\) 使三支逆耦合相等。结论采用原计算的分段纯规范两圈方程，范围为 \(1\,\mathrm{TeV}\le\mu\le10^{15}\,\mathrm{GeV}\)、\(M_{\rm KK}\ge10^{16}\,\mathrm{GeV}\)。每次运行用同一个 \(M_{\rm KK}\) 缩放整个固定粒子谱，按实际两条轻质量分别开启。量词为 \(\forall(g,z)\,\exists!(\mu,M_{\rm KK})\)。[原输入盒和两圈方程](ch39-rank-five-input-box-two-doublets.md#两圈纯规范轻场流) · [固定秩五谱 b4268aef](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md#完整塔的有理相位盒) · [1 TeV 边界 c93ba236](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-relative-dirac-boundary-scheme.md#消尺度方向与边界误差)

| 输入 | 交点 \(\mu\)（GeV） | 每条轻质量（TeV） | 共同 \(a_i\) |
| --- | ---: | ---: | ---: |
| 完整边际盒 | \((4.45554,4.82664)\times10^{13}\) | \((225.833,371.113)\) | \((38.68091,39.11487)\) |
| 中心 | \((4.61424,4.62812)\times10^{13}\) | \((289.193,289.263)\) | \((38.88870,38.89870)\) |

直到交点三支逆耦合都为正。其余每个正谱层的质量均超过交点能量的 \(490\) 倍，尖阈值下全程关闭。质量比满足 \(1\le m_-/m_+<1.00002881\)，且等号 \(m_-=m_+\) 恰在相位盒对角线。原双钟对实际正非平凡零点纵坐标按重数无条件 Haar 等分布，因此连续闭盒的结论适用于其中每个实际零点。该盒的自然密度为 \(4\times10^{-30}\)，除去零面积对角线后密度相同，故有无穷多个严格分裂的实际零点。首个命中编号仍待定位。[实际双钟等分布](ch39-actual-zero-native-gauge-threshold-resonance-density.md#haar-面积就是实际编号密度)

## 固定粒子表与两个投影

取 \(\mu_0=1000\,\mathrm{GeV}\)，\(a_i(0)=A_i=4\pi/g_i^2\)，\(g_1=\sqrt{5/3}\,g_Y\)。边界为 \(g_c=(0.467453,0.63811,1.0583)\) 和逐坐标半宽 \((0.000027,0.00003,0.0030)\)。这三个独立区间使用 SM 提取的 \(\overline{\rm MS}\) 边际量，联合置信水平须由联合拟合确定。场表为未破缺 SM（含一个希格斯双重态）及两个 Dirac \((1,2)_{-1/2}\)。在 \(t=\log(\mu/\mu_0)\) 上，\(n\) 为已经越过的轻阈值数，\(n=0,1,2\)，并在阈值连续匹配。若两质量相等，中间一段时长为零。方程为
\[
 f_n(a)_i=\dot a_i=-\frac{b_i+n b_i^L}{2\pi}
 -\frac{1}{8\pi^2}\sum_j\frac{B_{ij}+n\Delta B_{ij}}{a_j},
\]
\[
 b=(41/10,-19/6,-7),\qquad b^L=(2/5,2/3,0),\qquad
 B=\begin{pmatrix}199/50&27/10&44/5\\9/10&35/6&12\\11/10&9/2&-26\end{pmatrix},
 \quad
 \Delta B=\begin{pmatrix}9/50&9/10&0\\3/10&49/6&0\\0&0&0\end{pmatrix}.
\]
\(\Delta B_{ij}=4T_i^LC_j^L+(20/3)\delta_{ij}C_A(i)T_i^L\)，其中 \(T^L=(3/10,1/2,0)\)、\(C^L=(3/20,3/4,0)\)、\(C_A=(0,2,3)\)。计算采用固定边界，略去 Yukawa、有限两圈阈值匹配及随高维算符进入的幂修正。固定场表和质量时，希格斯自耦合的数值不进入这条纯规范方程。[输入表 2](https://arxiv.org/html/2510.01312v2#Sx1.T2) · [Luo–Xiao 的 SM 两圈系数](https://arxiv.org/abs/hep-ph/0207271) · [Machacek–Vaughn 的物质项](https://doi.org/10.1016/0550-3213(83)90610-7) · [乘积规范群的两圈物质矩阵](ch39-native-dirac-tower-gauge-threshold-projection.md#两圈纯规范物质矩阵)

写 \(M=M_{\rm KK}\)，\(z=(1/3,1/6)+(\delta_x,\delta_y)\)，\(\delta_x,\delta_y\in[499,501]/10^{15}\)。精确质量式为
\[
 c_\pm^2=(m_\pm/M)^2=\tfrac56(\delta_x+\delta_y)^2
                  +\tfrac{k_\pm^2}2(\delta_x-\delta_y)^2,\qquad (k_+,k_-)=(5,7).
\]
取 \(c_{\rm g}=\sqrt{c_+c_-}\)、\(\ell=\log(Mc_{\rm g}/\mu_0)\)、\(d=\log(c_-/c_+)\)。两阈值为 \(\tau_\pm=\ell\mp d/2\)。两个 \(c_\pm\) 的精确范围都是 \([c_{\min},c_{\max}]=\sqrt{10/3}[499,501]/10^{15}\)。比值平方随 \(|\delta_x-\delta_y|/(\delta_x+\delta_y)\) 单调增加，后者最大值为 \(1/500\)，所以
\[
 0\le d\le d_{\max}=\tfrac12\log
 \frac{\tfrac56+\tfrac{49}{2\cdot500^2}}{\tfrac56+\tfrac{25}{2\cdot500^2}} .
\]
谱证书对全部短线动量、长线动量和正磁激发给出 \(m_{\rm heavy}>M/10\)。三代手征零模已计入 SM。只要 \(M\ge10^{16}\,\mathrm{GeV}\)，整个所述能窗都低于这些重阈值，且 \(m_\pm>\mu_0\)。[原相位与全谱界](ch39-three-chiral-vectorlike-resonance-extension.md#完整塔的有理相位盒) · [固定谱复算](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py)

用线性投影 \(T(a)=(\pi/22)(5a_1-3a_2-2a_3)\) 和 \(L(a)=(\pi/176)(155a_1-357a_2+202a_3)\)。两投影独立，共同核为 \(\mathbb R(1,1,1)\)。令 \(q_T,q_L\) 为这两个投影对两圈项的瞬时作用，\(Q_T,Q_L\) 为它们沿实际两圈解的积分。直接积分一圈部分得
\[
 F(t,\ell,d)=T(a(t))=T(A)-t+Q_T,\qquad
 G(t,\ell,d)=L(a(t))=L(A)-t+\tfrac12\bigl[(t-\tau_+)_++(t-\tau_-)_+\bigr]+Q_L.
\]
两阈值都开启时 \(G=L(A)-\ell+Q_L\)。于是验证对象是 \(F=G=0\)。对每个固定输入和相位，\(\ell\) 与 \(\log M\) 只差常数，两者均可作为和 \(t\) 配对的矩形坐标。[原投影恒等式](ch39-rank-five-input-box-two-doublets.md#输入盒的精确极值)

## 区间积分与矩形面

用 192 位 Arb 向外包围。先对任意阈值时间给出 \(0\le t\le28\) 的先验状态盒 \(\mathcal D=[34,58]\times[30,46]\times[11,45]\)。在该盒对每个 \(f_n\) 取逐坐标速度上下界 \(\underline f_i,\overline f_i\)，再核验全部初值加上 \([\min(0,28\underline f_i),\max(0,28\overline f_i)]\) 严格留在盒内。首离时刻若存在，其状态仍由积分公式落在内部，产生矛盾。每段向量场在正状态域光滑，故解可以延拓到 28。用同一盒验证以下界，其中 \(D_a\) 使用最大范数诱导的算子范数。

| 量 | \(f_n\) | \(q_T\) | \(q_L\) |
| --- | ---: | ---: | ---: |
| 函数值 | \(\|f_n\|_\infty<2\) | \(-0.014<q_T<0.004\) | \(|q_L|<0.22\) |
| 对状态的导数范数 | \(<0.003\) | \(<0.0011\) | \(<0.017\) |
| 相邻两段函数值之差 | \(<0.11\) | \(<0.0013\) | \(<0.022\) |

移动一个阈值时间时，变分由该时刻两侧向量场之差驱动，之后经后续流传播。对状态，Gronwall 放大上界为 \(e^{28(0.003)}<1.09\)，故每个已开启阈值有 \(\|\partial_\tau a(t)\|_\infty<0.12\)。对 \(Q_T,Q_L\)，加上积分端的跳差与积分内状态变分。对 \(t\le25\)，分别有
\[
 |\partial_\tau Q_T|<0.0013+25(0.0011)(0.12)<0.005,\qquad
 |\partial_\tau Q_L|<0.022+25(0.017)(0.12)<0.075.
\]
阈值重合时以连续流和单侧极限取界。这也给出移动 \((\ell,d)\) 的有限差界，阈值时间总变动量至多 \(2|\Delta\ell|+|\Delta d|\)。

在每张面上，先按初值单调性取得初值角点。固定 \(t,\ell,d\) 时，\(Q_T,Q_L\) 对任一初值坐标的导数绝对值分别低于 \(25(0.0011)(1.09)<0.03\) 和 \(25(0.017)(1.09)<0.47\)。这两个界小于对应的线性系数绝对值 \(|\partial_{A_i}T|\)、\(|\partial_{A_i}L|\)。因而面上 \(F\) 和 \(G\) 的初值极值分别位于由 \(T\) 和 \(L\) 的系数符号选出的两角。

对每个角在面参数区间的中点，用时长 \(\tau_+\)、\(d\)、\(t-\tau_-\) 分别积分三段，步数为 256、1、512。增广变量 \(y=(a,Q_T,Q_L)\) 满足 \(y'=v_n(y)\)，右端只读前三坐标。一步时长 \(h\) 内，用 \(Y_a+[-2|h|,2|h|]^3\) 作前三坐标的管，验证管内正性和 \(\|f_n\|_\infty<2\)。由首离论证可在该管求二阶 Taylor 余项，得到
\[
 Y_{\rm next}\ \subseteq\ Y+h\,v_n(Y)+\tfrac12 h^2 Dv_n(\mathrm{管})\,v_n(\mathrm{管}).
\]
这里左侧表示一步后实际状态的集合。程序用管上逐列的 \(-f_{n,j}/a_j^2\) 计算右端的二阶项，并先在有理系数上投影两圈矩阵以保留抵消。在中点结果上加入阈值有限差界、末时刻积分变化 \(|\Delta t|\sup|q_X|\)，以及投影中显式线性项的范围。这一步覆盖面上的连续参数，包含独立放宽到 \(0\le d\le d_{\max}\)、\(c_{\min}\le c_{\rm g}\le c_{\max}\) 的情形。

| 输入 | \(t\) 矩形范围 | \(M\) 矩形范围（GeV） | \(F\) 低 \(t\) 面 | \(F\) 高 \(t\) 面 | \(G\) 低 \(M\) 面 | \(G\) 高 \(M\) 面 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 完整边际盒 | \([24.52,24.60]\) | \([2.40,4.20]\times10^{17}\) | \(>0.0097\) | \(<-0.017\) | \(>0.0199\) | \(<-0.0216\) |
| 中心 | \([24.555,24.558]\) | \([3.15,3.19]\times10^{17}\) | \(>0.00130\) | \(<-0.00153\) | \(>0.00340\) | \(<-0.00446\) |

每对相对面严格异号，Poincaré–Miranda 定理给出一个内部共同零点。用 \(e^t\) 和状态变分界读出能量和共同逆耦合。两矩形都满足 \(490\mu < M/10\)。至交点的正性由整个状态盒保证。[区间复算程序](ch39-rank-five-two-loop-split-mass-crossing.py)

## 唯一性和标尺许可区间

在整个能窗，\(\partial_t F=-1+q_T<-0.996\) 在各段成立，跨阈值时 \(F\) 连续。用 \(T(A)\) 的精确输入角界及 \(q_T\) 的全局界，得 \(F(24)>0>F(25)\)。所以每个 \(M\ge10^{16}\,\mathrm{GeV}\) 恰有一个投影零点 \(t_0\in(24,25)\)。

若 \(\ell<23\)，两阈值均低于 \(t_0\)，并且 \(|\partial_\ell t_0|<0.01/0.996<0.011\)。因此沿 \(F=0\)，
\[
 \frac{d}{d\ell}G(t_0,\ell,d)
 \ <\ -1+0.15+0.22(0.011)\ <\ -0.84.
\]
若 \(\ell\ge23\)，两项暴露量之和除以二至多是 \((t_0-23+d_{\max}/2)_+=t_0-23+d_{\max}/2\)。故 \(G\le L(A)-23+d_{\max}/2+25(0.22)<0\)。这排除了把标尺升得足够高、以致一个或两个轻阈值移出交点下方时的额外根。

令 \(M_*(g,z)\) 为唯一根使用的标尺。对任意许可集合 \(I\subset[10^{16}\,\mathrm{GeV},\infty)\)，给定输入与相位有交点当且仅当 \(M_*(g,z)\in I\)。若 \(I\) 是闭区间，覆盖整个连续输入域当且仅当其包含下表两个确切端点之间的闭区间。由于解随输入连续且输入域连通，连续闭盒中每个介于端点间的标尺都对应至少一组输入。实际零点相位在盒中稠密，对它们采用闭许可区间时，覆盖全部的条件相同。固定一个标尺也不能给所有相位一个精确交点。原 \([10^{16},3\times10^{16}]\,\mathrm{GeV}\) 位于所有根的下方。[原窗排除](ch39-rank-five-input-box-two-doublets.md#两圈纯规范轻场流)

| 输入 | 精确最小标尺的包围（\(10^{17}\,\mathrm{GeV}\)） | 精确最大标尺的包围（\(10^{17}\,\mathrm{GeV}\)） |
| --- | ---: | ---: |
| 完整边际盒 | \((2.4690,2.4695)\) | \((4.0726,4.0734)\) |
| 中心 | \((3.1617,3.1623)\) | \((3.1744,3.1750)\) |

端点位置可以严格从单调性推出。沿 \(F=0\) 变动 \(A_i\) 时，\(G\) 的导数与 \(\partial_{A_i}L\) 同号，因为区间界核验了
\[
 0.47+0.22\frac{|\partial_{A_i}T|+0.03}{0.996}<|\partial_{A_i}L|.
\]
再用 \(G\) 对 \(\ell\) 的严格下降，根 \(\ell_*(A,d)\) 对 \(A_i\) 的导数保持同一符号。换回 \(g_i\)，使根最小的角点是 \(g_c+(+,-,+)h\)，使根最大的角点是 \(g_c+(-,+,-)h\)，这里符号逐坐标乘边际半宽 \(h\)。

固定 \(A\) 时，\(|\partial_d t_0|<0.0051\)，故 \(|\partial_d\ell_*|<(0.075+0.22(0.0051))/0.84<0.091\)。对任一相位坐标，两个 \(\log c_\pm\) 的偏导均在同一正区间 \([\lambda_{\rm lo},\lambda_{\rm hi}]\)。其下界取 \(((10/3)\delta_{\min}-49(\delta_{\max}-\delta_{\min}))/(2c_{\max}^2)\)，上界取 \(((10/3)\delta_{\max}+49(\delta_{\max}-\delta_{\min}))/(2c_{\min}^2)\)。复算验证 \(0.091(\lambda_{\rm hi}-\lambda_{\rm lo})<\lambda_{\rm lo}\)。由
\[
 \log(M_*/\mu_0)=\ell_*(A,d)-\tfrac12(\log c_++\log c_-)
\]
可知 \(M_*\) 随每个相位坐标严格递减。连续盒的最小标尺在 \((\delta_{\max},\delta_{\max})\)，最大标尺在 \((\delta_{\min},\delta_{\min})\)，两处均有 \(d=0\)。程序在这两个已证明的端点各用一个更小的矩形夹住根。表列数值是这些确切端点的向外包围。例如，对全输入域，闭区间 \([2.4690,4.0734]\times10^{17}\,\mathrm{GeV}\) 足够，若许可上端至多 \(4.0726\times10^{17}\,\mathrm{GeV}\) 就无法覆盖全域。对两个实际质量，\(\log(m_\pm/\mu_0)=\ell_*(A,d)\mp d/2\) 给出相对同输入 \(d=0\) 的对数变化小于 \(0.591d_{\max}\)，从而得到开头表中的轻质量界。

若用截断径向势允许的标量参数 \(A_{\rm rad}/B_{\rm rad}\) 表示标尺，在固定乘积框架与减除单位 \(\mu_R\) 下，应将上述许可条件通过递减映射 \(A_{\rm rad}/B_{\rm rad}=2\log(\mu_R/M)-1/2\) 换算，闭区间的两端互换。该条件使用独立给定的有限 \(F^4\) 系数。新增带荷标量阈值会改变场表及规范方程，需要另一份区间证书。[半径势与有限归一化](ch39-rank-five-radion-scale-anomaly.md#驻点框架和匹配区间)

## 复算与原四问

在本目录用 Python 3.12 和 python-flint 0.9.0 执行下列命令。程序核对上游本地副本的 SHA-256，重放有理相位及通量检查，并用单线程 192 位 Arb 核验状态盒、导数界、两个矩形的全部面和四个标尺端点。面区间的输出是乘 \(10^{10}\) 后向外取整的整数对。输入文献表 2 的误差范围作为外生参数使用，有限两圈 EFT 匹配和重新拟合观测输入仍待建立。[复算程序](ch39-rank-five-two-loop-split-mass-crossing.py) · [固定边界复算 c93ba236](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-relative-dirac-boundary-scheme.py)

~~~sh
python3 -B ch39-rank-five-two-loop-split-mass-crossing.py
~~~

这项计算使用既定的六阶扭转、秩五味谱及逐输入逐相位可调的共同标尺。原 §33.9 四问仍开放，分别要求从同一主联络推出规范阈值和希格斯标定、非微扰格点手征三代、汤川谱与重子选择定则、洛伦兹引力与绝对尺度。《Omega 统一论》第四章另从磁球壳的质量算子研究规范交点和单调性障碍。[原书 §33.9 四问](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [《Omega 统一论》第四章](https://github.com/the-omega-institute/trureturing-books/blob/main/books/omega-unification/zh/ch04-gauge-crossings-and-monotone-barriers.md)
