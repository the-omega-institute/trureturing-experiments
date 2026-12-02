# RH 下固定尺度三代交点在每个短高段内的收缩容差

假设经典黎曼假设（RH）。沿用实验 4a0fd49b8 的相邻步对 Serre 族、周期五步环面、自旋 \(0011\)、1 TeV 中心输入和一圈有限固有时处方。固定 \(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\) 及该实验的精确交点能量 \(\mu_*=\mu_0 e^{L_*}\approx6.6994323374\times10^{14}\,\mathrm{GeV}\)。对该实验证明存在的任一稳定交点 \(c_*=(u_*,1/2)\)，存在局部半径 \(0<\rho\le1/8\) 和有限常数 \(L\)，二者均可依赖 \(c_*\)。对每个预先给定的 \(\nu>0\)，令
\[
 A_\nu=\max(4,2762/\nu),\qquad
 T_0=\exp\exp\big(\max(4,A_\nu/\rho)\big).
\]
每个实数 \(T\ge T_0\) 的开段 \((T,T+(\log T)^\nu)\) 内至少有一个实际正黎曼零点纵坐标 \(\gamma\)。同一 \(\gamma\) 所定的连续内 Dirac 核在源场表各表示中均为 \((3,0)\)。在同一固定 \(M_{\rm KK},\mu_*\) 上，三支逆耦合均为正，且其极差满足
\[
 \max_i A_i(\gamma)-\min_i A_i(\gamma)
 \ \le\ \frac{L A_\nu}{\log\log T}.
\]
算术覆盖和零点计数的常数在下文给出。几何常数 \(\rho,L\) 的数值、交点 \(u_*\) 的数值和恰好零极差的实际编号仍待确定。[固定尺度交点，4a0fd49b8][cross] · [源相位与读数 §§3–6][cross-local]

## 1. 三枚代数相位控制连分数分母

所有对数取自然底，钟角以周计。写
\[
 \theta_D=\arccos(1-D/1734),\quad
 s_1=(\theta_{724}-\theta_{244})/(2\pi),\quad
 s_2=(\theta_{804}-\theta_{244})/(2\pi),\quad r=s_2/s_1.
\]
设 \(\alpha_D=e^{i\theta_D}=(a_D+\sqrt{-b_D})/867\)，平方根取正虚部。三个 \(a_D\) 为 \(745,505,465\)，三个 \(b_D=867^2-a_D^2\) 为 \(196664,496664,535464\)。三个负根号数在 \(\mathbb Q^\times/\mathbb Q^{\times 2}\) 中独立。奇数个的乘积为负，偶数个的非空乘积是两两乘积，复算以整数平方根核对均非平方。因此复合域 \(K\) 的次数为八。各 \(\alpha_D\) 的共轭由二次特征 \(\chi_D\) 决定，满足 \(\sigma\alpha_D=\alpha_D^{\chi_D(\sigma)}\)，模长为一。每枚 \(\alpha_D\) 的有理迹 \(2a_D/867\) 不是整数，故其并非代数整数，因而具有无限阶。若 \(\prod_D\alpha_D^{m_D}=1\)，对每个固定 \(j\) 将八个共轭分别取 \(\chi_j(\sigma)\) 次幂后相乘。二次特征正交使乘积恰为 \(\alpha_j^{8m_j}\)。无限阶迫使各 \(m_j=0\)。该论证沿用原双钟 Weyl 证明的算术部分。[原双钟的逐字符证明][haar] · [算术复算][replay]

对任意整数 \(q\ge1\)、\(q\le p\le2q\)，置
\[
 (m_{244},m_{724},m_{804})=(q-p,p,-q),\quad
 \beta=\alpha_{244}^{q-p}\alpha_{724}^{p}\alpha_{804}^{-q},\quad
 D_0=867^{\sum_D|m_D|}.
\]
因为 \(867\alpha_D^{\pm1}\) 均为代数整数，\(D_0(1-\beta)\) 是非零代数整数。其范数是非零整数，其余七个共轭绝对值至多 \(2D_0\)，所以
\[
 |1-\beta|\ge 2^{-7} D_0^{-8}
              \ge 2^{-7}867^{-32q} > e^{-230q}.
\]
另一方面，相位实提升恰为
\[
 (q-p)\theta_{244}+p\theta_{724}-q\theta_{804}
   =-(\theta_{724}-\theta_{244})(qr-p).
\]
用 \(|1-e^{iv}|\le|v|\) 及复算的 \(0<\theta_{724}-\theta_{244}<1\)，得到 \(|qr-p|>e^{-230q}\)。同一乘积关系说明 \(r\) 无理。复算给 \(1<r<2\) 且 \(1/20<s_j<3/40\)。全部正规连分数渐近分数 \(p_k/q_k\) 落在 \([1,2]\)，因为首项为 1 及其后部分商至少为 1。设 \(\xi=[a_{k+1};a_{k+2},\ldots]>a_{k+1}\)。由 \(r=(p_k\xi+p_{k-1})/(q_k\xi+q_{k-1})\) 及相邻分数的行列式为 \(\pm1\)，有 \(|q_kr-p_k|=1/(q_k\xi+q_{k-1})<1/q_{k+1}\)。于是
\[
 q_{k+1}<e^{230q_k}.
\]
固定盒序号证书已使用有理格覆盖。这里的范数使分母上界随容差变化。[原固定盒序号证书][ordinal] · [连分数渐近分数与误差，Lynn][cf] · [整数范数和连续分母复算][replay]

## 2. 任意初相和中心的连续流覆盖

取 \(0<\delta\le1/8\)，记 \(q\) 为首个严格大于 \(6/\delta\) 的渐近分数分母，\(p\) 为对应分子。因前一个分母至多 \(6/\delta\)，有 \(q<e^{1380/\delta}\)。设 \(h=8\delta\)。从任意起始高度 \(T\) 及任意初相出发，在高度 \(T+h\) 后第一次（含等号）到达目标盒的第一钟中线，记为 \(t_0\)。它属于 \([T+h,T+h+1/s_1)\)。其后 \(q\) 次中线时刻 \(t_j=t_0+j/s_1\)，\(0\le j<q\)，在第二轴给一个圆周旋转。

原坐标 \((x,y)\) 下旋转步长为 \(r\)。源几何坐标由整环面自同构 \((u,d)=(x,x-y)\) 得到，行列式为 \(-1\)，因此保 Haar 测度。在这套坐标直接取第一轴中线，第二轴步长为 \(1-r\)。两种坐标的有理替身分别为 \(p/q\) 与 \((q-p)/q\)。二者既约，且把中线上的 \(q\) 个样本替换为有理旋转时，每个样本的圆距离改变量严格小于 \(1/q\)。有理样本形成等分格的一个平移，故选最近格点，某个 \(t_j\) 的实际第二轴距离严格小于
\[
 1/(2q)+1/q = 3/(2q)<\delta/4.
\]
因此两套坐标可各自以半径 \(\delta\) 指定方盒。相同的 \(q,h\) 适用于两套坐标，因为在差钟中直接使用旋转 \(1-r\)，其近似误差与 \(r\) 相同。[原生双钟的中线旋转][ordinal] · [差钟与 Haar 坐标][cross-local]

任一坐标轴速度的绝对值小于 \(3/40\)。以所选 \(t_j\) 为中心的闭窗 \([a,a+h]=[t_j-h/2,t_j+h/2]\) 中，每轴离中心时刻的相位至多 \(3\delta/10\) 周。因此全窗落在所选盒的严格内部，第二轴的总余量使用 \(1/4+3/10=11/20<1\)。同时 \(a>T\)，右端小于 \(T+q/s_1+3h/2<T+20q+2\)。由于 \(e^{1/\delta}\ge e^8>22\)，有
\[
 [a,a+h]\ \subset\ \bigl(T,T+e^{1381/\delta}\bigr).
\]
中心、起点和初相任意。圆距离及整数中线条件涵盖跨整周期的盒。[连续覆盖及模逆样本][replay]

## 3. RH 使每个完整入盒窗含有实际纵坐标

记 \(N(t)=\#\{n:0<\gamma_n\le t\}\)，按解析重数计。设
\[
 M(t)=\frac{t}{2\pi}\left(\log\frac{t}{2\pi}-1\right)+\frac78,\qquad
 C(t)=\frac{24}{25}\frac{\log t}{\log\log t}+\frac1{150t}.
\]
RH 下 Simonič 的推论 1 给 \(t>2\pi\) 时的 \(S(t)\) 界 \( (24/25)\log t/\log\log t\)。Brent、Platt 与 Trudgian 的引理 2 将 \(N(t)-M(t)\) 和 \(S(t)\) 的差控制在 \(1/(150t)\) 内。先在非零点高度用两式，再从右逼近任意端点，所以 \(|N(t)-M(t)|\le C(t)\) 对右连续计数成立，全部同高零点的重数计入同一次跳跃。[Simonič，推论 1][simonic] · [Brent–Platt–Trudgian，引理 2][brent] · [右极限计数证书][ordinal]

设 \(t\ge e^{32}\)、\(0<b\le1\)，写 \(X=\log t\)、\(\ell=\log X\)。由 \(2\pi<7\) 与 \(\log(2\pi)<2\) 得
\[
 M(t+b)-M(t)>\frac{15}{112}bX.
\]
两侧误差之和严格小于 \(2X/\ell\)。确切地说，\(\log(t+b)<X+1\le(1+1/32)X\)，两个 \(\log\log\) 分母均至少为 \(\ell\)，两个 \(1/(150t)\) 型余项之和小于 \(X/(100\ell)\)。因而误差系数小于 \((24/25)(2+1/32)+1/100<2\)。若 \(b\ge16/\ell\)，则
\[
 N(t+b)-N(t)>\big((15/112)16-2\big)X/\ell=X/(7\ell)>0.
\]
零点位于 \((t,t+b]\)。在上述闭入盒窗取 \(t=a+h/4,\ b=h/2\)，使计数窗连同右端点位于入盒窗内部。[有理系数复算][replay]

现在取 \(\delta=A_\nu/\log\log T\)。当 \(T\ge T_0\) 时，\(\delta\le\rho\le1/8\)，且 \(t\ge T\ge e^{32}\)。因为 \(A_\nu\ge4\)，有 \(b=4\delta\ge16/\log\log T\ge16/\log\log t\)。因为 \(A_\nu\ge2762/\nu\)，入盒窗的右端严格早于
\[
 T+e^{1381/\delta}\le T+(\log T)^{\nu/2}<T+(\log T)^\nu .
\]
这给每个充分高的开高段一个真实零点。RH 在这里控制任意入盒窗的零点存在性。既有的逐号平滑钟误差和固定容差的 Haar 密度各自控制别的量词，本证明也适用于中心未知的收缩盒。[同编号 RH 几何误差][smooth] · [固定尺度正密度][cross-local]

## 4. 从钟角误差到固定能量的三支极差

在稳定的 \(u_*\) 邻域内，源构造给局部自由的全纯 Serre 族。把相邻纤维光滑识别到同一固定行列式光滑丛，在 \(C^{k,\eta}\) 中以无迹 Hermitian 端同态参数化 Hermitian 度量。Hermitian–Yang–Mills 方程对度量的线性化是端同态 Laplacian，取无迹部分。稳定性使全纯端同态仅有标量，线性化因此可逆。椭圆隐函数定理给度量及联络系数对 \(u\) 光滑依赖。用度量的正平方根可在固定 Hermitian 丛上作酉识别。\(d\) 取 \(1/2\) 附近的单一实提升，平坦自旋和超荷连接在该提升下光滑。先在稳定区内选一个闭方盒。不可约性排除负手征平行截面，平坦扭转不改 Dirac 指标 3，故每个盒内点的核为 \((3,0)\)。[源稳定性和手征指标 §§1–3][cross-local] · [同类 Serre 族的椭圆隐函数论证][hym]

设 \(z=(u,d)\)，令 \(s_k(z)\) 为某个源场表表示的归一化负手征 Laplacian 特征值，按重数计。光滑系数在闭方盒内给 \(\|\nabla_z-\nabla_w\|_{L^2\to L^2}\le B\|z-w\|_\infty\)，因为两联络相减是零阶乘法。对每个截面用三角不等式比较两个协变导数范数，再在同一 \(H^1\) 形式域上用 min–max，给
\[
 |\sqrt{s_k(z)}-\sqrt{s_k(w)}|\le B'\|z-w\|_\infty
\]
且常数与 \(k\) 无关。此处 \(B'\) 吸收源归一化的 \(2\pi\)。对 \(v\ge0\)，\(\left|\partial_v e^{-\tau v^2}\right|\le2\sqrt{\tau}\,e^{-\tau v^2/2}\)，故逐层取中值，再求和，得到
\[
 |K_z(\tau)-K_w(\tau)|
 \le 2B'\sqrt{\tau}\,\|z-w\|_\infty
       \big(K_z(\tau/2)+K_w(\tau/2)\big).
\]
用源半群支配的标量格热迹上界，两项在整个有限积分窗 \([a_*,b_*]\) 上一致有界，其中 \(a_*=(M_{\rm KK}/\mu_*)^2>800\)，\(b_*=(M_{\rm KK}/\mu_0)^2=4\times10^{26}\)。乘 \(d\tau/(2\tau)\) 积分给完整塔权的 Lipschitz 界，包含正谱重数和低能减项。各表示用同一固定物理能量、同一 KK 标尺。对有限场表取三组带权逆耦合差的最大 Lipschitz 常数 \(L\)。因每一组差在 \(c_*\) 为零，\(\max_{i,j}|A_i(z)-A_j(z)|\le L\|z-c_*\|_\infty\)。由交点正值 \(A_*\in(38,39)\) 和各支的连续性，可进一步缩小方盒的半径 \(\rho\)，使三支在闭盒内均为正。[源热迹、阈值和尺度 §§3–5][cross-local]

## 5. 前缀上界及适用范围

设 \(E_N\) 为前 \(N\) 枚实际编号中，源稳定相位且三支为正者在同一固定尺度上的最小逆耦合极差，空集取 \(+\infty\)。将短段定理用于 \(T=\gamma_N/2\) 和任意固定 \(\nu>0\)。对充分大 \(N\)，该段上端严格低于 \(\gamma_N\)，所以所得零点的编号在前缀内，即使 \(\gamma_N\) 同高有重数。由 \(N(t)\sim t\log t/(2\pi)\) 得 \(\log\log(\gamma_N/2)=\log\log N+o(1)\)，因而
\[
 E_N\le\frac{L A_\nu}{\log\log(\gamma_N/2)}
       =O_\nu(1/\log\log N).
\]
有限前缀已有独立证书。前 4096 枚在 \((u,d)\) 坐标覆盖整个 \([0,1/2]\times\{1/2\}\) 的最坏最近距离小于 \(0.013928802104749765947579701049857584\) 周，且最近点候选已认证稳定。若该角距上界小于所选 \(\rho\)，可乘 \(L\) 得有限前缀的逆耦合极差上界。有限前缀目前给出的数值是钟角距离。由于 \(\rho,L\) 未定量，不能从该证书读出数值逆耦合极差。[4096 枚前缀覆盖证书][prefix] · [源固定尺度读数][cross-local]

本文处理指定连续模型的一圈有限固有时交点。证明也给任意中心的统一入盒界 \(e^{1381/\delta}\)。多项式入盒界及相应的 \((\log\log T)^\kappa\) 高段尚未在本证书中建立。按同一主联络、无事后拟合的原验收，规范及电弱阈值、非微扰格点手征三代、汤川及质子稳定、引力及暗能量四问均开放，已完成数为 \(0/4\)。[《量子计算的几何直觉》§33.9][book] · [《OMEGA 统一》§15.3][omega]

## 复算

在本目录运行下列命令。程序固定直接引用的本地输入摘要，从旧序号脚本读取原钟弦长和 \(S(t)\) 系数。它用整数验证次数八的平方类和六组渐近分数的范数，用 256 位单线程 Arb 核对钟速、范数界、连分数和有理格漂移。四种半径各取两套坐标、三组初相与中心，共检查 24 个连续流窗口的中线、模逆和端点。RH 的外部定理、几何的局部论证和高段量词由上文证明。[复算程序][replay]

~~~sh
python3 -B ch39-rh-shrinking-tolerance-fixed-scale-actual-crossings.py
~~~

在 Python 3.12.13 与 python-flint 0.9.0 下两次运行均退出 0，标准错误为空。两次标准输出逐字相同，含末尾换行共 747 字节，SHA-256 为 `4964fb7dc328a087117a1e5ca9a91de6de9417cea88c79b4b167dbeb894f14f2`。另行运行原固定尺度和原固定盒序号的复算，两者均退出 0，标准错误为空。[原固定尺度复算](ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.py) · [原固定盒序号复算](ch39-actual-resonance-ordinal-bound.py)

[cross]: https://github.com/the-omega-institute/trureturing-experiments/blob/4a0fd49b801d95db84805d4a145287d4cba1ca04/experiments/ch39-omega-research/replay/ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md
[cross-local]: ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md
[ordinal]: ch39-actual-resonance-ordinal-bound.md
[smooth]: ch39-rh-uniform-smooth-clock-geometry.md
[haar]: ch39-actual-zero-native-gauge-threshold-resonance-density.md#haar-面积就是实际编号密度
[hym]: ch39-actual-zero-heat-spectrum-collision-law.md
[prefix]: ch39-actual-ordinal-cover-of-unknown-fixed-scale-phase.md
[cf]: https://crypto.stanford.edu/pbc/notes/contfrac/converge.html
[simonic]: https://arxiv.org/pdf/2010.13307v2
[brent]: https://arxiv.org/pdf/2009.13791
[book]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#153-四座精炼的开放问题路标
[replay]: ch39-rh-shrinking-tolerance-fixed-scale-actual-crossings.py
