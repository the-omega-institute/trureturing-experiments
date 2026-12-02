# 609 完整有限壳的带荷复制阈值

有限路由取迹有 \(29\times609=17\,661\) 个独立汇壳。配置数用于配分求和，新增物种数按独立汇壳计。这里每个汇壳另配一份四维复标量，取正标准动能、共同物理质量 \(m_X\) 和 \(q=6Y=1\)，弱与色均为单态。规范中心 \(g(1\,\mathrm{TeV})=(0.467453,0.63811,1.0583)\)、五座 Dirac 塔、两档 168 个原标量、自旋 \(0011\)、零标量 VEV、顶流及 \(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\) 沿用原实验。\(m_X\) 已含任何用来指定物理质量的位移。本实验在固定真空角盒上考察规范流。[完整有限迹][baseline] · [原全塔规范流][wall]

## 群因子与同能标一圈基准

在 \(g_1^2=5g_Y^2/3\) 归一中，\(T_1=C_1=(3/5)(1/6)^2=1/60\)。复标量一圈系数为 \(T_i/3\)，原两圈标量公式为 \(T_i(4C_j+2C_i(G)\delta_{ij}/3)\)。每份的 \(b_1=1/180\) 和 \(B_{11}=1/900\)，故
\[
 \Delta b_1=\frac{17661}{180}=\frac{5887}{60},\qquad
 \Delta B_{11}=\frac{17661}{900}=\frac{5887}{300}.
\]
其余附加系数为零。原积分的热权为 \(w=e^{-m_X^2/\mu^2}\)，一圈和两圈共乘同一个 \(w\)。令 \(A_i=4\pi/g_i^2\)，\(u=\log(\mu/(1\,\mathrm{TeV}))\)，则超荷方程增加
\[
 -w\left(\frac{\Delta b_1}{2\pi}+\frac{\Delta B_{11}}{8\pi^2 A_1}\right).
\]
\(A_2,A_3\) 和 \(y_t\) 可经原耦合方程间接受影响。完全中性的无门户伴随场有全部 \(T_i=C_i=0\)，故该变体中的附加规范 \(\beta\) 恒为零，恢复原轨道。[群因子][groups] · [原权与投影][integrate] · [Arb 证书][replay]

单独采用尖阈值的一圈附加项时，\(A_1\) 减少 \(S=\Delta b_1 L/(2\pi)\)，其中 \(L=\max(0,\log(\mu/m_X))\)，且 \(D_{23}=A_2-A_3\) 保持给定基准值。给定 \(D_{ij}\) 与容差 \(\epsilon\)，精确可行集由 \(|D_{23}|<\epsilon\) 与
\[
 S\in[0,\infty)\ \cap\
 \bigl(\max(D_{12},D_{13})-\epsilon,\ \min(D_{12},D_{13})+\epsilon\bigr)
\]
给出。若基准已达 \(\epsilon=0.001\)，必要上界为 \(L<4\pi\epsilon/\Delta b_1=0.000128075800384\ldots\)。用旧证书 \(\Delta<0.000736\) 作参考，\(L\le 2\pi(0.001-0.000736)/\Delta b_1=0.0000169060056507\ldots\) 是对这项代数位移的统一充分预算。严格截断原模型到一圈，保留原平滑权时，Arb 在旧共同能标给出 \(0.6285<D_{23}<0.6288\)。纯超荷的一圈项无法配平该差。下表使用原耦合两圈流。[原共同尺度][baseline] · [一圈复算][replay]

## 共同尺度与全物理窗口

令 \(u_0=26.65176\)，即 \(\mu_0^\star\simeq3.7558851272\times10^{14}\,\mathrm{GeV}\)。所有有限质量区间端点包含在内，轻质量下端除外。每项结论同时覆盖 \(10^9|d|\in[6.899,6.8995]\) 的两个角符号、原证书中指定平坦壁及稳定近壁联络，以及 \(y_t(1\,\mathrm{TeV})\in[0.8573,0.8659]\)。表中 \(\Delta=\max(|D_{12}|,|D_{23}|,|D_{13}|)\)，物理窗口为 \(10^{13}\le\mu/\mathrm{GeV}\le10^{15}\)。达标要求为 \(\Delta<0.001\)。[原角盒][baseline] · [闭盒积分][replay]

| 共同物理质量 \(m_X\)（GeV） | 旧共同能标 \(u_0\) | 对物理窗的结论 |
| --- | --- | --- |
| \(0<m_X\le10^9\) | 正耦合的初值轨道无法到达 | 正初值轨道在窗口前失去延拓 |
| \([4.00,4.10]\times10^{14}\) | \(1.25<\Delta<1.38\) | 窗内每个能标均有 \(\Delta>0.15\) |
| \([9.30,9.32]\times10^{14}\) | \(0.00222<\Delta<0.00248\) | 新共同能标 \(u=26.650405\) 有 \(\Delta<0.000586\) |
| \([9.98,10.02]\times10^{14}\) | \(0.00066<\Delta<0.00090\) | 旧共同能标即有见证 |
| \([1.10\times10^{15},\infty)\) | \(\Delta<0.000911\) | 旧共同能标即有见证 |

![旧共同能标和重新取标的认证极差界](ch39-routed-shell-charged-threshold.svg)

轻阈值覆盖 \(q=1\) 的 KK 角标尺 \(\sqrt{2}M_{\rm KK}|d|\in(1.95,1.96)\times10^8\,\mathrm{GeV}\)。在假定正耦合的轨道上，\(z=y_t^2\) 满足 \(z'\le c_t z^2\)，其中 \(c_t=4.5/(8\pi^2)\)。到 \(u=20\) 有 \(z\le (z(0)^{-1}-20c_t)^{-1}\)。在 \([15,20]\) 上取热权的下界 \(w(15;10^9\,\mathrm{GeV})\)，舍去其余屏蔽项，再用这一 \(z\) 上界控制顶贡献，得到 \(A_1(20)<-13\)。这与正轨道假设矛盾。强耦合完成模型仍需另给。[轻质量不等式][replay]

中间三个闭质量盒使用原热权导数和三阶 Taylor 余项推进 \((A_1,A_2,A_3,D_{12},D_{23},\log y_t^2)\)。Arb 检查每步的首次退出界、\(A_i>10\)、原全塔省略项的扰动包围，以及物理窗每步 \(D_{12}',D_{23}'<0\)。第一个中间盒在 \(u=26.40\) 有 \(D_{12}<-0.15\) 和 \(D_{23}>0.15\)。左侧由 \(D_{23}\) 给出极差下界，右侧由 \(-D_{12}\) 给出下界。第二个中间盒在旧尺度失配，并在另一尺度给出整个盒的达标见证。[时间管和切面][replay]

对于高质量，四个反馈坐标 \((A_1,A_2,A_3,\log y_t^2)\) 的非对角偏导非负。提高质量减小附加屏蔽。与已验 \(m_X=10^{15}\,\mathrm{GeV}\) 和原流的同初值轨道比较，较高质量的轨道也留在 \(A_i>10,\log y_t^2<0\) 的计算域。令 \(z_\star=(m_X/\mu_0^\star)^2\)，\(C=\Delta b_1/(2\pi)+\Delta B_{11}/(80\pi^2)\)。在旧能标向前回看时长 \(v\)，\(w\le e^{-z_\star}e^{-2z_\star v}\)。原零层投影行的 Lipschitz 常数小于 \(1/4\)，对全塔扰动用每坐标界 \(\eta\)。Gronwall 给出每条逆耦合差的绝对改变量至多
\[
 \frac{C e^{-z_\star}}{2z_\star-1/4}+8\eta(e^{u_0/4}-1).
\]
在高质量区间内与旧极差上界相加，得到 \(\Delta<0.000911\)。[高质量包围][replay]

## 物理与算术范围

四维带荷伴随场、热阈值处方及固定真空角是模型输入。所用 \(q=1\) 单态可在规范李代数的直积群实现。如果进一步要求标准 \(S(U(3)\times U(2))\) 的全局商，\(\mathbb Z_6\) 生成元在该单态上给出 \(e^{i\pi/3}\)，所以这份表示无法下降到商群。保留该全局商的传播模型需给出允许表示及阈值。表列各区间之间的分界、共同作用导出的场表和角势、更高圈修正、匹配项及三支精确相等仍待检验。[原统一问题][book]

OMEGA MATH 的冻结 RH 提供临界线位置。这里的有限证据来自独立壳计数和规范方程的区间积分。将模型角盒落实到实际零点编号仍需有限隔离与相位证书。[OMEGA MATH][omega] · [冻结声明][rh] · [有限编号示例][zeros]

## 复算

用 Python 3.12 与 python-flint 0.9.0，在本目录或公开复算包的解包根目录运行。回放核对母实验代码及依赖摘要，再验证全部数值包围。

~~~sh
python3 -B -O ch39-finite-routed-wilson-trace.py --only flow
python3 -B -O ch39-routed-shell-charged-threshold.py
~~~

图由同一个带荷证书程序生成。安装 Matplotlib 3.11.2 后，向第二条命令传入 --figure ch39-routed-shell-charged-threshold.svg。

[baseline]: https://github.com/the-omega-institute/trureturing-experiments/blob/bf4922b2fe6b0678582e2cfc31143713e67ac0ae/experiments/ch39-omega-research/replay/ch39-finite-routed-wilson-trace.md
[wall]: ch39-c5-wall-angle-all-scale.md
[groups]: ch39-adjacent-fixed-kk-coupled-two-loop-threshold-flow.py
[integrate]: ch39-two-fixed-mass-all-scale-low-angle.py
[replay]: ch39-routed-shell-charged-threshold.py
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[zeros]: ch39-two-fixed-mass-actual-zeros.md
[book]: https://github.com/the-omega-institute/trureturing-books/blob/de8d3946cfab91e5d5daf183bd9fee05f9372d5e/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
