# 原始持久谱律上的注册弧体、联合记忆与原 C19/B2 算子三角

在完整有理单位载体、原高度制备 \(\eta\)、完整带号 Poisson 零点律 \(p\) 和同一持久标签下，固定读数
\(\Phi(q)=4\operatorname{Re}(q)^2-1\) 是整个 \(V=\operatorname{Im}\mathbb H\) 注册边界上的连续函数。
每个完整原生轨道上均严格均值零、方差一。取源允许的 \(w=1\)、任意固定 \(\kappa>0\)，在历元 \(0,2n\) 的相关满足
\[
 C_\Phi(n)=\Theta(L_n),\qquad C_F(n)=\Theta(L_n),\qquad
 L_n=\frac{\log\log n}{\log n},\quad F(q,h)=\Phi(q)J(h).
\]
第二式使用同一 actual19 背景、原十二类场、完整入射能量及固定 \(\epsilon=1/540\)。
全源结论给出正 Pell 下系数与有限全局上界，没有求得全局精确首项。
Pell 条件首项则有实际 Gibbs 加权的精确有限投影公式；\(\epsilon=0\) 的有理数只是控制。
另一个固定 Pell 读数满足极限投影为零，却在完整持久混合下不具任何正的指数衰减率。
这些结果是 **MODEL 内的书面推导和精确有限算术**，不是新的 Lean、冻结或零公理证明，也不结束持续统一目标。

同一模型还保有可检验的指定地址响应

\[
 F_X(z)=R_X\frac{r_z}{1+r_z},\qquad
 r_z=\frac{w(49/50)}{w(9/25)}(49/18)^z,
\]

且在固定 \(\epsilon=1/540\) 下，第 8359 枚的实际源钟使 \(R_X\) 相对零钟边界增加
\(0.0001488106671708162022718576034\)，包围半径小于 \(1.6\times10^{-32}\)。这依赖完整入射能量和接受率。新增对象是一个内点上的有限受限场，源壳、联络及物理标量读数仍按原处方使用。结果限于所定义的模型，尚无物理选态机制或参数拟合依据；所列证明和数值不构成新的 Lean 核验证据。

[唯一复算程序](ch39-active-native-matter.py) · [紧凑生成结果](ch39-active-native-matter.json)。这里给出定义与证明，JSON 给出有外向误差包围的数值、全部十二态入射能量、逆地址表和重建表的摘要。完整地址表及接受表在执行中重建、检查，不存储大矩阵或轨迹。

原十九维复振幅另有下文的算子三角构造：在明示的 Gibbs 制备、地址绑定和量子重置下，
原 \(16\times19\) 消费者 \(B_2\) 的两对指令响应严格下降超过 \(4043/10000>2/5\)。
这是另一项 **MODEL**，没有增加受限 spin-1 仿真。它保留完整时长律及平稳一步地址边缘，
却改变地址和端点历史；前面的记忆定理只用于原辅助过程。

## 源绑定与制备

复算依赖来自 experiments `de401d333eeeb74771af6449fa21daf6f0b5f066`：[弧相对行列式](ch39-arc-relative-determinant.py)、[三射线手征边界](ch39-three-ray-chiral-boundary.py)、[前三轻模观测量](ch39-first-three-mode-observables.py)和[无标签原生联络](ch39-unlabeled-native-connection.py)。这些入口在 experiments `ba0ac9539cdb641744054bf3a0398494f4cba1c8` 中为同一版本；其 SHA-256 记录于 JSON 的 `helper_sha256`。

数学源固定为 books `985457f7086ed841e3f9322d9b5a15517118345d`：第一章（十九点、符号和原弧）、第七章（标量物质）、ch07-s03（六素数地址）、第十二章（逆平方/Gibbs 审计）、第十三章定义 `def-ou-ch13-wilson-winding-action`，以及 Regge 附录。原生与注册定义直接使用
[actual-body-transport](https://github.com/the-omega-institute/trureturing-books/blob/985457f7086ed841e3f9322d9b5a15517118345d/books/omega-unification/zh/appendix-a-actual-body-transport.md#ou-boundary-native-acute-spectral-gap)、
[H.2.1 持久核](https://github.com/the-omega-institute/trureturing-books/blob/985457f7086ed841e3f9322d9b5a15517118345d/books/omega-unification/zh/appendix-h-native-reflection-and-elapsed-time.md#ou-native-persistent-posterior-detail)及
[完整 Poisson 制备](https://github.com/the-omega-institute/trureturing-books/blob/985457f7086ed841e3f9322d9b5a15517118345d/books/omega-unification/zh/ch03-s04-poisson-preparations-and-clock-readouts.md)。
后者实际读取字节的 Git blob 为 `3836feaec8b2e2f696d320c2ab014874ff092f60`，SHA-256 为 `602d4372295b32116bd1e5b9e04b2e4b025f47700006c28db5eeadc459884edd`。
计数输入为同版 ch03 的 §3.2 右连续 \(N(T)\) 与 Riemann–von Mangoldt 公式，文献为 Brent、Platt、Trudgian，
[*Accurate Estimation of Sums over Zeros of the Riemann Zeta-Function*, §2](https://doi.org/10.1090/mcom/3652)。
地址乘法采用 main `7c9317fd489a22e428b0a496163789aac92a991b` 的 `HurwitzEndpointMoment.lean` 中 `unit`、`run` 的约定。
实验输入基线为 experiments `6361cd09223660833000c27aa342bab1a8eaf65b`；四个直接 helper 仍是上述原版本。

只使用两种壳输入。第一种是 \(t=s=0,\delta=0\) 的代数边界控制，不赋予源律样本身份。第二种是正零点出现编号 8359，使用原三窗限制的高度锁定逆平方/Gibbs 审计，取有限截点 \(H=8463\)。具体有限律可写为

\[
 \nu_{H,\beta}(dX)=Z^{-1}\sum_{0<\gamma_o\le H}
 \gamma_o^{-2}e^{-\beta S_w(a\gamma_o,b\gamma_o;\gamma_o)}
 1_{\mathrm{原三窗}}(\gamma_o)\,
 \delta_{(\gamma_o,a\gamma_o,b\gamma_o)}(dX),
 \quad a=\theta_{724}-\theta_{244},\quad b=\theta_{804}-\theta_{244}.
\]

求和保留出现及重数。\(\beta\) 与源绕数权保持符号参数；有限能量的正 Gibbs 因子不删除该支持点。本实验不求 \(Z\)、不估计此律的期望，也不将这个审计律替换成第十三章相位积分律。后者若使用，必须另保留其 \(E_\gamma\)、\(\eta_\gamma\)、\(Z_{\gamma,H}\)；此处没有宣称第 8359 枚的锁定相位属于旗舰 105 圈窄相位窗。

程序调用原程序的单点 `observables(8359)`，其五荷三模断言实际通过，强耦合包围约为 \(0.11841621\pm4.98\times10^{-6}\)，曲率比为 \(0.9993510196096310\pm5.49\times10^{-14}\)，严格位于原 \((.117,.119)\)、\((.998,1.002)\) 窗。高度为
\(8462.069886427542369839374994\pm2.65\times10^{-25}<8463\)。因此它是该制备的实际支持点，非浮点替身或域外控制。源偏移量为 \(1823/60\)，原刚度为

\[
 \delta(\gamma)=\frac{(23/25)2^{-20}}{\gamma^2+1823/60},\qquad
 \delta(\gamma_{8359})=1.22527765722034604\ldots\times10^{-14}.
\]

边上用 \(e^{ia\gamma},e^{ib\gamma}\)，没有省略参考弧 \(\theta_{244}\)，没有改用 \(\gamma-u\)。条件原生数值查询另取 \(\kappa=1,\lambda=\gamma_1\)，与壳高度 8359 分开。完整 \(p_\lambda\) 始终符号保留。有限截点壳律的绝对高度边缘在 \(H\) 以上为零，完整原生 Poisson 谱律在其上有正质量，因此二者不能在保持两边缘时强制相等。

## 实际几何、符号与载体

取 \(R=867\) 的全部非负整数壳点，保留平方弦距至多 804 的边。程序重建 19 点、135 边和 529 面；固定 \(p=(17,17,17)\)、\(r=(13,13,23)\)，\(r\) 的度为 18。三条软边只接极点和指定外轨道，均不接 \(r\)。原节点排序为六个外点、三个内点、其余点，所有时钟边按原方向处理。

记 \(n_i=x_i/\sqrt R\)、\(I=n_p\)、\(G_i=C(i,p)\)，其中

\[
 C(i,j)=\frac{1-n_in_j}{\sqrt{2(1+n_i\cdot n_j)}}.
\]

原极点规范相位 \(z_{ij}\) 的虚部取负行列式方向，平方弦距 200 上还保留负号；非极点边再乘相应钟。保持源联络
\(U_{ij}=G_i\iota_I(g_{ij})G_j^{-1}\) 与全部 \(G_i,I\) 固定。程序逐边独立用四元数 \(G_i^{-1}C(i,j)G_j\) 比较源 `unit`，再比较负边符号。对内边 \((13,13,23)\to(13,23,13)\)，精确整数读数为内积 767、行列式 -1700，故原始相位为 \((99+i\sqrt3)/\sqrt{9804}\)，实际相位取其负。这些固定定义给出所有有基点回路的可交换圆背景及原 529 面作用的逐点相等；没有用 product Haar 替换奇异的壳推前律。

原生字母为 \(L=(1+\ell_1i+\ell_2j+\ell_3k)/2\)、同式的 \(R\)，\(g_aq=Lq\bar R\)。六个正号位按素数 \((2,3,5,7,11,13)\) 的乘积命名，保留全部 64 个地址及其重数。守卫严格为 \(0<u_a=q\cdot g_aq<1\)，实际时长为 \(\tau_a=-\log u_a\)，绝不把负重叠改成正重叠。

完整源准备仍为可数有理单位球上的 \(\eta(q)=h(O_q)^{-6}/Z_\eta\)，其中 \(h(O)\) 是轨道最小正公共分母。每轨道至多 288 点，最小分母为 \(h\) 的轨道数至多 \((2h+1)^4\)，故归一和由常数乘 \(\sum h^{-2}\) 控制。两有限分量只作条件查询，没有重新归一化来冒充全 \(\eta\)。原完整谱准备保留源 Poisson 中心 \(u_0\)、宽度 \(a_0>0\) 和所有带号出现：
\(p_\lambda=Z_{a_0}(u_0)^{-1}\sum_{o:|\gamma_o|=\lambda}a_0/[a_0^2+(u_0-\gamma_o)^2]\)。不假设零点简单，不将出现编号当成不同谱值；\(\lambda,X\) 在整条路径上持久保留。

对 \(G=(H\times H)/\{\pm(1,1)\}\) 的完整 Pell 种子 \((1,0,2,2)/3\) 轨道，精确有理枚举得到 288 态；96 态公共分母为 3，其余 192 态为 6。每态合法重叠直方图如下，原地址没有合并为等概率后继：

| \(u\) | 2/9 | 5/18 | 1/2 | 5/9 | 2/3 | 5/6 | 8/9 | 17/18 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 地址重数 | 8 | 8 | 2 | 4 | 8 | 4 | 2 | 4 |

每态共 40 个合法地址，全部 11,520 条合法记录均检查逆地址、反向重叠和完整轨道闭合。32 个整数子群字母在种子上有 22 个合法地址。整数子群由偶坐标排列和偶符号型组成；逐一保留其唯一带符号标签 \(\epsilon\)，以 \(S(q)=(\epsilon_1,\epsilon_2,\epsilon_3)\) 选扇区，每扇区恰有 12 态。零坐标的符号由标签的偶符号约束确定，不能从非零坐标重读并丢掉它。

独立的 Hurwitz 种子 1 完整轨道有 24 态，分母计数为 8 个整数、16 个半整数；每态 24 条合法地址，均为 \(u=1/2\)。另外仅作预声明的 \(q_\star\) 局部查询，没有增加第三个完整原生分量。288 态按左因子 \(H/Q_8\) 分成三类，每类 96 态；对每个重叠桶逐项验证 \(2\sum f(g_aq)=-c(u)f(q)\)，其中 \(f\) 的类值为 \((2,-1,-1)\)。因此对任意源正权及任意有限 \(z\)，仍有 \(P_zf=-f/2\)。新增场不消去单指令反射障碍。

## 注册标量与全轨道矩

区分注册坐标 \(U_{\rm body}\) 与下文最大重叠 \(U\)。在源的普通边界，
\[
 x=\frac{|q_0|}{\|q\|},\quad y=\frac{|\operatorname{Im}q|}{\|q\|},\quad
 U_{\rm body}=(1+y-x)/2,\quad W=(x+y-1)v/2,
 \qquad x=1+|W|-U_{\rm body}.
\]
因此
\[
 \Phi=4x^2-1=4(1+|W|-U_{\rm body})^2-1.
\]
标量射线在 \((U_{\rm body},W)=(0,0)\) 给出 3；全部纯虚纤维在 \((1,0)\) 给出 -1。
显式式子连续且在塌缩纤维上常值，故下降到整个 \(V=\operatorname{Im}\mathbb H\) 的注册商。
这里实体环境为四维、边界三维；原选定 \(E=\operatorname{span}(1,i,j)\) 的三维纺锤体是另一受限载体。
完整字母可将 \(i\) 送到 \((1+i+j-k)/2\)，不能假定所有路径保持那个平面。
这个静态读数也不保证 \(\rho\) 或 \(\Phi\) 给出 Markov 因子；源的注册后进一步原生词零代价商还会作额外识别，\(\Phi\) 未被宣称下降到那个商。

对任意 \(v\in\mathbb R^4\)，Hurwitz 单位严格满足
\[
 \sum_{h\in H}(h\cdot v)^2=6|v|^2,\qquad
 \sum_{h\in H}(h\cdot v)^4=3|v|^4.
\]
证明可清分母取 \(2H=\{\pm2e_i\}\cup\{\pm1\}^4\)。
二次和为 \(24\sum v_i^2\)；四次和为
\(48\sum v_i^4+96\sum_{i<j}v_i^2v_j^2=48|v|^4\)。
符号配对杀去所有奇指数项。特别地
\(\sum_H h_i^2=6,\ \sum_H h_i^4=3,\ \sum_H h_i^2h_j^2=1\ (i\ne j)\)，
最后一项归一化为 \(1/24\)；展开四次多项式时其二项式系数才为 6。
复算逐项验证全部 10 个二次与 35 个四次单项式。

对任意单位 \(q\)，\(\operatorname{Re}(hq)=\bar h\cdot q\)，共轭置换 \(H\)，
故左乘平均给出 \(\mathbb E_H\operatorname{Re}(hq)^2=1/4\)、
\(\mathbb E_H\operatorname{Re}(hq)^4=1/8\)。
每个完整 \(G\)-轨道对左 \(H\) 不变，均匀轨道律被这 24 个置换保持；
先平均整个轨道再平均 \(H\)，即得每个完整轨道上的同样恒等式。
等价地，576 对 \((L,R)\) 到每个轨道点的原像数均为 \(576/|O|\)，非自由轨道也适用。
这一步把单位群矩扩展到了每个完整轨道，并非只数 \(H\) 就假定结论。
展开 \((4q_0^2-1)^2\) 给出
\[
 \mathbb E_O\Phi=0,\quad \mathbb E_O\Phi^2=16/8-8/4+1=1,
 \qquad \mathbb E_\eta\Phi=0,\quad \mathbb E_\eta\Phi^2=1.
\]
全 \(\eta\) 的可和性及 \(|\Phi|\le3\) 允许混合，故无轨道常数平台。

## 完整 Poisson 尾与原律体记忆

写源宽度 \(a_0>0\)、中心 \(u_0\)，严格保留
\[
 Z_p=Z_{a_0}(u_0)=\sum_{\text{带号出现 }o}
 \frac{a_0}{a_0^2+(u_0-\gamma_o)^2}
 =\operatorname{Re}\frac{\xi'}{\xi}(1/2+a_0+iu_0),\qquad
 p_\lambda=\frac1{Z_p}\sum_{|\gamma_o|=\lambda}
 \frac{a_0}{a_0^2+(u_0-\gamma_o)^2}.
\]
此式使用源章节的配对 Hadamard 对数导数；没有用截断和近似 \(Z_p\)。
令 \(N(T)=\sum_{0<t\le T}m_t\) 按解析重数右连续计数，\(T(R)=\sum_{\lambda>R}p_\lambda\) 为严格开尾。
正负配对的每个正高度权重为
\[
 \frac{a_0m_t}{Z_p}\left[
 \frac1{a_0^2+(u_0-t)^2}+\frac1{a_0^2+(u_0+t)^2}\right]
 =\frac{a_0m_t}{Z_p}\bigl(2t^{-2}+O_{a_0,u_0}(t^{-4})\bigr).
\]
配对消去逆三次项。独立计数输入
\[
 N(T)=\frac{T}{2\pi}\left(\log\frac{T}{2\pi}-1\right)+\frac78+O(\log T)
\]
与 Abel/Stieltjes 求和严格给出
\[
 \sum_{t>R}\frac{m_t}{t^2}
 =-\frac{N(R)}{R^2}+2\int_R^\infty\frac{N(t)}{t^3}\,dt
 =\frac{\log(R/(2\pi))+1}{2\pi R}
   +O\left(\frac{\log R}{R^2}\right).
\]
所以
\[
 T(R)=K_p\,\frac{\log(R/(2\pi))+1}{R}
       +O_{a_0,u_0}\left(\frac{\log R}{R^2}\right),
 \qquad K_p=\frac{a_0}{\pi Z_p}>0.
\]
上述 \(-N(R)/R^2\) 项恰好排除 \(R\) 处的全部重数；不假定零点简单。
冻结的 `D5.S3.Zeros.GRH.riemannHypothesis : RiemannHypothesis` 在此只供应非平凡零点的临界线身份，
计数渐近与 Abel 论证是分别声明的输入及推导。

沿用 \(K_s(q,a)=w(u_a)u_a^s/D_O(s)\)、\(s=\kappa\lambda\) 及其原生算子 \(P_s\)。
所有相关均在同一平稳持久律的历元 \(0,2n\)：
\[
 C_\Phi(n)=\sum_O\eta(O)\sum_\lambda p_\lambda
       \langle\Phi,P_{\kappa\lambda}^{\,2n}\Phi\rangle_O.
\]
先对条件核取幂，再混合；没有刷新标记、平均核取幂、原始物理时间或 Palm 替换。
源的 \(u\ge1/2\) 生成树、\(|O|\le288\)、\(D_O(s)\le64\) 给出 \(w=1\) 时
\[
 \operatorname{gap}P_s\ge c_N2^{-s},\quad
 c_N=\frac1{32\cdot288\cdot287}=\frac1{2644992},\qquad P_s\ge-I/2.
\]
因每轨道中心化且范数一，令 \(a_*=\kappa\log2\)，对所有 \(n\ge1,R>0\) 有
\[
 0\le C_\Phi(n)\le4^{-n}
      +\exp[-2c_Nn e^{-a_*R}]+T(R).
\]
取 \(R=(\log n-2\log\log n)/a_*\) 并用完整尾，得
\(\limsup C_\Phi(n)/L_n\le K_pa_*\)，这是有限全局上界。
这里应用源的一致树界；没有把仅在大标记成立的 minimax 式扩大为有限 \(s\) 的普适公式。

Pell 的 \(U=17/18\) 四地址图有 24 个十二态分量。
它们严格为
\[
 C_r=\{q:r\cdot(6q)=8\},\qquad
 r\in\{\pm e_i\pm e_j:i<j\},
\]
且逐分量有
\(\mathbb E_{C_r}qq^\mathsf T=I/27+(23/54)rr^\mathsf T\)。
其中十二个 \(\Phi\) 均值为 \(23/27\)，另十二个为 \(-23/27\)，故
\(\|\Pi_U\Phi\|^2=529/729\)。
下一重叠 \(B=8/9\) 已连通全部 288 态，\(B,U\) 之间无其他层。
有限维自伴谱投影在 \(s\to\infty\) 趋于 \(\Pi_U\)，慢缺口为正的
\((B/U)^s=(16/17)^s\) 阶；其余模绝对收缩。
这个结论也适用于该有限轨道上任意固定正有限 \(w\)，因为所有八层权重的最小最大比均正。

为明确首项的极限交换，令 \(a_P=\kappa\log(17/16)\)，在
\(R_\pm=(\log n\pm2\log\log n)/a_P\) 分割谱律。
在 \(R_-\) 以下，连通图比较给 \(O(e^{-c(\log n)^2})\)；
在 \(R_+\) 以上，慢模的 \(n\) 次缺口趋零，\(\Phi\) 权重趋于 \(529/729\)；
其余谱统一远离 \(\pm1\)。两侧尾均等价于 \(K_pa_PL_n\)，夹逼得
\[
 C_\Phi^{P}(n)\sim\frac{529}{729}K_pa_PL_n.
\]
偶幂在所有其他轨道上的贡献非负，且原高度质量严格为
\(\eta_P=288\cdot3^{-6}/Z_\eta\)，所以
\[
 \eta_P\frac{529}{729}K_p\kappa\log(17/16)
 \le\liminf\frac{C_\Phi(n)}{L_n}
 \le\limsup\frac{C_\Phi(n)}{L_n}
 \le K_p\kappa\log2.
\]
源计数甚至给 \(Z_\eta\le288\cdot81\sum h^{-2}\le46656\)，
\(\eta_P\ge1/118098\)，正下界可写为
\((529/86093442)K_p\kappa\log(17/16)\)。
这保留了整个原制备，没有轨道筛选或改变观测量；未证明全局首项极限存在。

对一般固定正有限 \(w\)，每轨道仍收敛到常数，\(\Phi\) 中心化，
有界收敛给全源 \(C_\Phi(n)\to0\)，并保有上述 Pell 下边界。
若另有 \(\sup_O\max_{u\in O}w(u)/\min_{u\in O}w(u)=R_*<\infty\)，
树界中 \(c_N\) 换成 \(c_N/R_*\)，同样的全源 \(\Theta(L_n)\) 和渐近上下系数成立。
仅逐点正有限时不宣称该全局速率。

<a id="native-finite-joint-clock"></a>

## 有限联合钟读数与原谱律稳定性 / Finite joint clocks and original-law stability

完整 Pell 轨道的三个时长类别，在一个明示的双路制备模型中给出非负的总体差值
\(J\)。它精确为零当且仅当两路有限绝对速率几乎处处相等。若两边缘都是原完整
四中心谱律 \(\mu\)，则小 \(J\) 控制原速率的截断平均距离；在另列的
\(T_\mu(R)\sim K\log R/R\) 尾输入下，最坏距离恰为
\(\log\log(1/\varepsilon)/\log(1/\varepsilon)\) 阶。
这里的“有限”指有限个精确总体概率，有限样本须另付制备、筛选与误差成本。
这是 **MODEL 内的条件书面定理**，不把一条持久路径变成任意双路制备。

Three duration categories on the complete Pell orbit give a nonnegative
population defect \(J\) in an explicitly supplied two-copy comparison model.
Its exact zero set is equality of the two finite absolute rates almost surely.
With both marginals equal to the original four-center law \(\mu\), a cutoff
bound controls their truncated mean distance. Conditional on the separately
stated tail \(T_\mu(R)\sim K\log R/R\), the worst distance has matching
logarithmic order. A finite list of exact probabilities is a population
observable; a finite sample requires the preparation and error contract below.

### 原律、几何与源码对应 / Original law, geometry and source correspondence

保持原中心先行的四分量制备。以 \(p_j\ge0\)、\(\sum_{j=1}^4p_j=1\)
表示原四个中心概率，\(u_j\in\mathbb R\) 表示原有限中心，公共宽度为
原 \(a=10^{-5}\)。以下推导也适用于任意另行固定的 \(a>0\)，却不替换原参数。
\(o\) 遍历全部带号解析出现，含每个重数副本；定义
\[
 Z_j=\sum_o\frac{a}{a^2+(u_j-\gamma_o)^2},\qquad
 p(j,o)=\frac{p_j}{Z_j}\frac{a}{a^2+(u_j-\gamma_o)^2},\qquad
 p_{\rm occ}(o)=\sum_{j=1}^4p(j,o),\quad
 \mu=(o\mapsto|\gamma_o|)_*p_{\rm occ}.
\]
每个 \(Z_j\) 单独归一，不合并成一个混合归一量。若正高度 \(t\) 的解析重数为
\(m_t\)，原子质量严格为
\[
 \mu\{t\}=m_t\sum_{j=1}^4\frac{p_j a}{Z_j}
 \left[\frac1{a^2+(u_j-t)^2}+\frac1{a^2+(u_j+t)^2}\right].
\]
两个符号都保留；不要求零点简单。原四中心数值表并未在此重新认证，
\((p_j,u_j,Z_j)\) 保持原索引的符号输入，不能从单中心例子或某个概率下界反推它们。

Keep the original center-first mixture with its four individual normalizers,
all signed occurrences and every analytic multiplicity. The formulas define
the original absolute-rate marginal, rather than a history posterior or a
finite shell catalog. The original numerical center/weight tuple and effective
counting constants remain unverified here. Each fixed \(Z_j\) is positive and
finite: positivity is immediate, and the counting input below makes the
paired kernel sum converge. Summing \(p(j,o)\) gives total mass one.

本节的定义对应以下固定源码；这些对象的角色不同。
The immutable definitions used here have the following distinct roles.

| 对象 / Object | 固定来源与适用内容 / Fixed source and use |
| --- | --- |
| \(p_{\rm occ},\mu,Z_j\) | books `dc69d9bd9dd58b15e856cb3268d36bbe4b16c704` 的 [完整带号 Poisson 制备及四中心记号](https://github.com/the-omega-institute/trureturing-books/blob/dc69d9bd9dd58b15e856cb3268d36bbe4b16c704/books/omega-unification/zh/ch03-s04-poisson-preparations-and-clock-readouts.md#ou-poisson-delay-cusp)；原中心/宽度/各归一量保持，不移植其他先验。 |
| \(q,\eta,O_P,D_O,K_z\) | 同版 [H.2.1 原生核与后验](https://github.com/the-omega-institute/trureturing-books/blob/dc69d9bd9dd58b15e856cb3268d36bbe4b16c704/books/omega-unification/zh/appendix-h-native-reflection-and-elapsed-time.md#ou-native-persistent-posterior-detail)，及本报告“实际几何、符号与载体”的完整 Pell 直方图；带号守卫、全部地址重数与高度制备保持。 |
| 原 C19 仪器 / Original instrument | experiments `3caa04c6b714a198de53da763dca0ce12d855a6e` 的 [源能量与算子三角定义](https://github.com/the-omega-institute/trureturing-experiments/blob/3caa04c6b714a198de53da763dca0ce12d855a6e/experiments/ch39-omega-research/replay/ch39-active-native-matter.py)，及本报告下文的有序滤波证明；复用其完整逆对效应，不改写仪器。 |
| 历史识别与稳定性 / History and stability | 上述 books 版的 [原始钟历史](https://github.com/the-omega-institute/trureturing-books/blob/dc69d9bd9dd58b15e856cb3268d36bbe4b16c704/books/omega-unification/zh/appendix-a-hopf-fiber-clocks.md#ou-native-clock-history-identification)与 [固定校准的指数比较](https://github.com/the-omega-institute/trureturing-books/blob/dc69d9bd9dd58b15e856cb3268d36bbe4b16c704/books/omega-unification/zh/appendix-a-actual-normal-frame-dynamics.md#ou-rh-mark-persistence-stability)；复用概率比、无限历史及尾部分割/子质量交换思想，不重复计为新结果。 |

取已定义的 \(O_P=G\cdot(1,0,2,2)/3\)，固定已知 \(\kappa>0\) 及原权函数在
全部八个合法桶上的有限严格正值。沿用前表的 \(n_u\)，写
\[
 A_u=n_uw(u),\qquad W_P=\sum_{\text{全部八桶 }u}A_u,\qquad
 D_P(z)=\sum_{\text{全部八桶 }u}A_uu^z,\quad z=\kappa\lambda.
\]
所有 64 地址槽仍在原严格守卫 \(0<q\cdot g_aq<1\) 下处理；本轨道恰有
40 条合法地址。三个被读类别为
\[
 \begin{array}{c|ccc}
  \text{类别/category}&B&M&L\\\hline
  u&8/9&2/3&1/2\\
  n_u&2&8&2\\
  t_u=-\log u&\log(9/8)&\log(3/2)&\log2
 \end{array}
\]
最大合法重叠仍是 \(U=17/18\)，不属于这三个桶。
原 \(X\)、\(o\)、场类 \(h\)、\(H=L_2(X)\) 与壳截点各有原含义；
\(m_X(h)\)、\(\rho_X\) 的逆温度仍为 \(1/540\)。轨道高度 \(h(O_P)=3\)
不是场标签 \(h\)。原 \(\nu,\eta,p_{\rm occ},m_X,\rho_X\) 及各归一量均保留。

Use the already established complete eight-bucket Pell histogram. The three
categories above share its full denominator \(D_P\); the other five buckets
are still present. In particular \(B\) is not the largest overlap. Fix the
same known gain and positive finite weights throughout both the upper and
lower results. The shell, occurrence, native geometry, classical field and
quantum state retain their original meanings and preparation factors.

### 完整效应与共同制备 / Complete effects and joint preparation

复用下文的 \(M_j,C_\pm,A_\pm\)，其正性使用原
\(0\le H\le36I\)、\(0\le E_r\le72\) 及 \(1/540\) 的共同包围。
保持非对易乘法次序，单位酉因子相邻约去后恰有
\[
 A_+^*A_++A_-^*A_-
 =M_0^{-1/2}(C_++C_-)M_0^{-1/2}=I.
\]
原先以 \(2K_z(q,a)\) 选择无序逆对。正交性给
\(q\cdot g_a^{-1}q=q\cdot g_aq\)，故两向有相同守卫、重叠及时长。
将该桶的全部逆对相加，其输入效应严格为
\[
 F_u(z)=f_u(z)I,\qquad f_u(z)=\frac{A_uu^z}{D_P(z)},\qquad
 \sum_{\text{全部八桶 }u}f_u(z)=1.
\]
这对每个当前场类及每个归一量子输入成立，也逐块适用于相关的 \(h\)/C19 状态。
共轭置换原字母表使完整直方图在 \(O_P\) 上恒定。这里没有断言单个地址的效应为标量。

The existing ordered instrument has a complete inverse-pair effect equal to
the identity. Multiplying by its actual pair-selection probability and summing
all inverse pairs at overlap \(u\) gives precisely \(f_uI\). This is valid
blockwise for correlated field/quantum inputs; scalar effects also remain
scalar after tensoring with any reference. Conditional outputs and addressed
histories may still change. No square roots are commuted in this argument.

双路比较的制备合同如下：供给一个有限正速率对的共同概率律 \(\Pi\)，
以同一个试验标签配对两路记录；条件于速率和初始几何，执行两个原局部完整仪器的
乘积操作。初始 \(q_1,q_2\) 独立取自原 \(\eta\)，并与 \(\Pi\) 独立。
两路各保留原归一的壳与内部制备。即使内部输入相关或纠缠，乘积桶效应仍为
\(f_u(\kappa\lambda_1)f_v(\kappa\lambda_2)I\)，故以下条件概率仍成立。
这种局部乘积操作和非对角 \(\Pi\) 的供给都是额外 **MODEL 前提**；
只给出两个边缘律不能代替联合制备。原同一路径始终持有同一 \(o\)，只提供对角速率比较。

The comparison contract supplies one rate-pair law and the product of the two
complete local instruments, with a shared trial association. Native geometry
draws are independent original \(\eta\) draws, independent of the rate pair.
The scalar tensor-product effect makes conditional bucket probabilities factor
even for correlated or entangled internal inputs. This is an assumption about
the joint operation, beyond specifying two marginal sources. One persistent
source path alone supplies the diagonal case, rather than arbitrary couplings.

只按初始完整射线识别 \(\mathcal H_P=\{q_1,q_2\in O_P\}\)，其实际质量为
\[
 \eta_P=\eta(O_P)=\frac{288\,3^{-6}}{Z_\eta}>0,\qquad
 r_P=\Pr(\mathcal H_P)=\eta_P^2.
\]
该事件在上述合同下与速率对独立，故不重标 \(\Pi\)。每路从历元零切口出发，
只读首条完整已完成指令的原始时长 \(\tau=-\log u\)，无需读出潜在速率或地址。
若用相邻完整射线重建，则 \(u=|q_0\cdot q_1|\) 来自原正守卫，不将负边合法化。
单个终端体坐标或 Hopf 读数尚未提供这个读出合同。Hurwitz 的 \(q=1\) 分量
只有 \(u=1/2\)，不能将本诊断无条件推广到全 \(\eta\)。

The actual geometry herald has mass \(r_P\), not one. Its independence leaves
the rate-pair law unchanged. Record the first complete instruction after each
stipulated epoch-zero cut, using the original raw duration or the full
consecutive-ray record. No latent rate measurement is required. A terminal
body/Hopf observation alone has not been shown to implement this readout.
The original positive Hurwitz mass remains in the source; that single-duration
component does not provide this three-category diagnostic.

### 三个联合格的平方恒等式 / The square from three joint cells

令 \(P_{uv}=\Pr(u\text{ 在左},v\text{ 在右}\mid\mathcal H_P)\)。所有格都来自
上述同一个联合制备，因而
\[
 P_{uv}=\int f_u(\kappa\lambda_1)f_v(\kappa\lambda_2)\,d\Pi,
 \quad b(\lambda)=f_B(\kappa\lambda),\quad
 \alpha_M=\frac{A_M}{A_B}=\frac{4w(2/3)}{w(8/9)},\quad
 \alpha_L=\frac{A_L}{A_B}=\frac{w(1/2)}{w(8/9)},\quad
 c=\kappa\log(4/3)>0.
\]
完整分母只在概率比中约去。由 \(u_M/u_B=3/4\)、\(u_L/u_B=9/16\)，
\(f_M=\alpha_Mbe^{-c\lambda}\)、\(f_L=\alpha_Lbe^{-2c\lambda}\)。直接展开即得
\[
 \boxed{\quad
 J(\Pi):=\frac{P_{LB}+P_{BL}}{2\alpha_L}-\frac{P_{MM}}{\alpha_M^2}
 =\frac12\int b(\lambda_1)b(\lambda_2)
       (e^{-c\lambda_1}-e^{-c\lambda_2})^2\,d\Pi\ge0 .\quad}
\]
两项有向格 \(LB,BL\) 都不可省略；不要求 \(\Pi\) 可交换。
每个有限速率上的 \(b>0\)，且指数严格单调；有界非负被积函数的积分为零
当且仅当它几乎处处为零。所以
\[
 J=0\quad\Longleftrightarrow\quad
 \Pi\{\lambda_1=\lambda_2\}=1.
\]
这一步不要求同边缘；同一原 \(\mu\) 边缘用于后面的稳定性。
已知共同 \(\kappa\) 才把有效标记相等解释为绝对速率相等；未知不同增益时不适用。

Both directed cells and the \(MM\) cell refer to one joint law. Substitution
gives the displayed square without exchangeability or marginal assumptions.
It is bounded and strictly positive off the rate diagonal, proving the exact
zero characterization. The diagonal coupling has \(J=0\); independent original
rates have \(J>0\), since \(\mu\) has more than one rate. Equal absolute rates
still do not identify signs, repeated occurrences or center labels.

虽然 \(P_{BB}=\int b_1b_2\,d\Pi>0\)，除以它会换成
\(d\Pi_{BB}=b_1b_2\,d\Pi/P_{BB}\)，其边缘一般不再是 \(\mu\)。
本节保持未作该归一的 \(J\)。全部合法类别在每个有限速率下都有正概率，
因此有限随机记录或经验 \(\widehat J=0\) 不证明精确总体为零；
既有有限记录不识别与无限历史识别结论仍按其原条件使用。

Dividing by \(P_{BB}\) would introduce a tilted pair law and an additional
small denominator. It preserves the zero set but generally changes both
marginals. The present theorem uses the unnormalized defect. Its population
rigidity supplies no zero-error finite-record certificate and no closure of
the joint field/C19 histories.

### 原边缘的全截止界与误差成本 / Original-marginal bound and error costs

现在要求 \(\Pi\) 的两个边缘严格都是上述原 \(\mu\)。对每个 \(R>0\) 定义
\[
 T_\mu(R)=\mu((R,\infty)),\quad
 D(\Pi)=\int\min(1,|\lambda_1-\lambda_2|)\,d\Pi,\quad
 b_0=\frac{A_B}{W_P}>0,\quad d=\kappa\log(17/16)>0,\quad
 \beta_R=b_0e^{-dR}.
\]
因为 \(D_P(\kappa\lambda)\le W_PU^{\kappa\lambda}\)，当 \(0<\lambda\le R\)
时 \(b(\lambda)\ge\beta_R\)。在两速率均不超过 \(R\) 的事件上，均值定理给
\(|e^{-c\lambda_1}-e^{-c\lambda_2}|\ge ce^{-cR}|\lambda_1-\lambda_2|\)。
将它代入平方恒等式，再用 Cauchy–Schwarz；补事件由原两边缘的并集界控制，得到
\[
 \boxed{\quad
 D(\Pi)\le\min\left\{1,\;2T_\mu(R)
       +\frac{\sqrt{2J(\Pi)}e^{cR}}{c\beta_R}\right\}
 =\min\left\{1,\;2T_\mu(R)
       +\frac{\sqrt{2J(\Pi)}}{b_0c}e^{(d+c)R}\right\}.\quad}
\]
这是所有原边缘耦合、每个有限 \(R>0\) 的界，不需要速率二阶矩。
\(\beta_R\) 使用全部八桶的 \(W_P\)，没有任意正权族上的已知统一正常数。

For every coupling of the fixed original law, the displayed cutoff inequality
follows from a lower bound on the bucket probability and on the exponential
slope inside \((0,R]^2\). The square controls the truncated second moment there;
Cauchy–Schwarz controls its first moment. Outside, the two original marginals
give probability at most \(2T_\mu(R)\). No tail renormalization, history
posterior, global second moment or uniformity over arbitrary weights is used.

若条件格的绝对概率误差分别不超过 \(e_{LB},e_{BL},e_{MM}\)，则
\[
 |\widehat J-J|\le e_J:=\frac{e_{LB}+e_{BL}}{2\alpha_L}
                      +\frac{e_{MM}}{\alpha_M^2}.
\]
在此误差保证下可用 \(J_{\rm up}=\max(0,\widehat J+e_J)\) 代入上界。
若 \(\widehat J+e_J<0\)，则误差保证或模型前提不相容，不能将截零当作通过。
对于包含几何事件的原始格质量 \(Q_{uv}=r_PP_{uv}\)，同一线性式给
\(J_{\rm raw}=r_PJ\)；误差先按原始格传播，再除以真实 \(r_P\)。
仅有认证下界 \(r_->0\) 时，使用
\(J_{\rm up}=\max(0,\widehat J_{\rm raw}+e_{\rm raw})/r_-\)。
若读出的 herald 质量也有误差，\(r_-\) 必须包含该误差。

Absolute cell errors propagate with the displayed inverse coefficients. Raw
herald-inclusive scores estimate \(r_PJ\), so their error must also be divided
by the true herald mass or a certified positive lower bound. Uncertainty in
the coefficients requires its own propagated error bound; positivity alone
does not calibrate them. A negative upper endpoint contradicts the asserted
model/error event rather than certifying a negative square.

统计结论另假设：各次试验是 **iid 完整双路制备**，每次重新供给同一个 \(\Pi\)
及上述独立几何，并有给定的制备、herald、读出和系统误差界。
在 \(N\) 次独立成功 herald 后，单次得分
\[
 Y=\frac{\mathbf1_{LB}+\mathbf1_{BL}}{2\alpha_L}
       -\frac{\mathbf1_{MM}}{\alpha_M^2}
 \in[-\alpha_M^{-2},(2\alpha_L)^{-1}]
\]
的均值为 \(J\)。以概率至少 \(1-\delta_{\rm fail}\)，其样本均值误差至多
\[
 \left[\alpha_M^{-2}+(2\alpha_L)^{-1}\right]
 \sqrt{\frac{\log(2/\delta_{\rm fail})}{2N}}.
\]
获得这 \(N\) 次成功的期望完整尝试数为 \(N/r_P\)，还须加入已给定的系统误差。
同一持久速率对的多次历元不是重新抽取 \(\Pi\) 的 iid 制备。
八桶最小相邻时长间隙为 \(\log(17/16)\)；严格小于其一半的已知绝对时长误差
足以正确按最近类别归桶，否则须把误分概率纳入格误差。
每路首历元时长至多 \(\log(9/2)\)，却没有由此得到实验室时间或准备能量成本。

Under iid complete paired preparations, accepted heralded scores are iid
with the stated bounded range, so the displayed Hoeffding bound applies.
The expected number of full attempts is \(N/r_P\). Repeated epochs at one
persistent latent pair do not meet this sampling premise. Calibrated bucket,
herald and preparation errors must be included; the duration-gap condition
is one sufficient readout contract, not a demonstrated detector performance.
Native duration bounds do not supply a laboratory-time conversion.

例如要保证 \(D\le\delta_D\)，可选具有有效原尾上界的 \(R\)，使
\(2T_\mu(R)\le\delta_D/2\)，并认证
\[
 J_{\rm up}\le\frac{b_0^2c^2\delta_D^2}{8}e^{-2(d+c)R}.
\]
这显示大截止处所需绝对得分精度会指数变小；样本得分误差按 \(N^{-1/2}\) 缩小，
另乘实际 herald 成本。正权、尾渐近或再多样本都不能消除未校准的系统误差底。

The sufficient tolerance above makes the precision cost explicit. To use it
at finite \(R\), one needs an effective upper bound for the original tail,
calibrated coefficients and readout/systematic errors. A symbolic asymptotic
does not provide those numerical inputs, and more samples cannot remove an
uncontrolled systematic floor.

### 原原子边缘下的匹配阶 / Matching order with the original atomic marginals

分别声明正高度计数输入
\(N_+(T)=\sum_{0<t\le T}m_t
=\frac{T}{2\pi}(\log(T/(2\pi))-1)+\frac78+O(\log T)\)。
复用前面的 Abel 推导，对各中心先配对两个符号，得
\[
 \begin{split}
 T_\mu(R)&=\sum_{j=1}^4\frac{p_ja}{Z_j}
   \sum_{t>R}m_t\left[\frac1{a^2+(u_j-t)^2}+\frac1{a^2+(u_j+t)^2}\right]\\
 &=K\frac{\log(R/(2\pi))+1}{R}
       +O_{\rm original}\!\left(\frac{\log R}{R^2}\right),\qquad
 K=\frac a\pi\sum_{j=1}^4\frac{p_j}{Z_j}>0.
 \end{split}
\]
因为每个配对核为 \(2t^{-2}+O_{a,u_j}(t^{-4})\)，只须线性合并原四个归一分量。
边界项仍是 \(-N_+(R)/R^2\)，严格排除 \(R\) 处的全部重数。
RH 输入只给实际零点的临界线身份，计数与 Abel 步骤是另外的输入及推导。
本定理甚至只须单独假设 \(T_\mu(R)\sim K\log R/R\)，不需要有效数值余项。

The right-continuous counting formula is a separate analytic input. Pairing
the two signs at each center and applying the preceding Abel argument gives
the original four-center tail above, with every normalizer retained. Its
strict open endpoint excludes all multiplicity at \(R\). The matching-order
theorem needs only the conditional tail asymptotic with fixed \(K>0\), not
an effective numerical counting constant or a new evaluation of the zeros.

固定 \((\mu,O_P,\kappa,w)\)，定义
\[
 M_\mu(\varepsilon)=
 \sup_{\substack{\Pi\text{ 的两边缘均为 }\mu\\J(\Pi)\le\varepsilon}}D(\Pi).
\]
存在依赖这一固定元组的 \(0<C_1\le C_2<\infty\) 和
\(0<\varepsilon_0<e^{-1}\)，使对每个 \(0<\varepsilon<\varepsilon_0\)，
\[
 C_1\frac{\log\log(1/\varepsilon)}{\log(1/\varepsilon)}
 \le M_\mu(\varepsilon)\le
 C_2\frac{\log\log(1/\varepsilon)}{\log(1/\varepsilon)},\qquad M_\mu(0)=0.
\]
上界令 \(L_\varepsilon=\log(1/\varepsilon)\)、
\(R=L_\varepsilon/[4(d+c)]\)。全截止界的中间项至多
\(\sqrt2\,\varepsilon^{1/4}/(b_0c)\)，原尾为 \(O(\log L_\varepsilon/L_\varepsilon)\)，
故一致控制所有上述耦合。

For the fixed tuple, the displayed two-sided inequality is the precise
matching-order assertion, for every sufficiently small positive epsilon.
The cutoff choice gives the upper bound uniformly over all couplings with
the two original marginals. It asserts neither an optimal leading coefficient
nor constants uniform over changing weights, gains, centers or geometries.

下界必须由一个同时满足原边缘和两项估计的耦合给出。对充分大的 \(R>1\)，置
\[
 I_R=(R,2R],\quad H_R=(3R,4R],\quad
 s_R=\min\{\mu(I_R),\mu(H_R)\},\qquad
 \alpha_R=\frac{s_R}{\mu(I_R)}\mu|_{I_R},\quad
 \beta_R=\frac{s_R}{\mu(H_R)}\mu|_{H_R}.
\]
原尾输入给
\(\mu(I_R)\sim(K/2)\log R/R\)、\(\mu(H_R)\sim(K/12)\log R/R\)，
故 \(s_R\sim(K/12)\log R/R>0\)。记 \(\Delta(t)=(t,t)\)，定义
\[
 \Pi_R=\Delta_*(\mu-\alpha_R-\beta_R)
       +\frac{\alpha_R\otimes\beta_R+\beta_R\otimes\alpha_R}{s_R}.
\]
两子测度支撑不交且均不超过原 \(\mu\)，各质量为 \(s_R\)，所以此式非负、总质量一。
两个乘积项分别恢复每边被移走的子质量；对每个实际高度原子 \(t\)，行质量恰为
\[
 \mu\{t\}-\alpha_R\{t\}-\beta_R\{t\}
  +\alpha_R\{t\}+\beta_R\{t\}=\mu\{t\},
\]
列质量同样。允许分割原子的概率质量，不将不等重原子当作等重的不可分对象交换。
对这个同一个 \(\Pi_R\)，所有非对角点相距大于 \(R>1\)，且两速率都大于 \(R\)，
\(0<b\le1\)，因而
\[
 D(\Pi_R)=2s_R,\qquad J(\Pi_R)\le s_Re^{-2cR}.
\]
对每个充分小的 \(\varepsilon\)，取 \(R=L_\varepsilon/(2c)\) 即有
\(J(\Pi_R)\le\varepsilon\)，同时 \(D(\Pi_R)\) 为所述下界阶。

For the lower bound, scale the restrictions of the actual atomic law on two
separated annuli to equal submass, leave the residual diagonal, and cross-couple
those two submeasures. The displayed row and column calculations preserve
each original atom exactly, including unequal atom masses. This same coupling
has \(D=2s_R\) and \(J\le s_Re^{-2cR}\). The stated choice of \(R\) therefore
gives an admissible lower example for every sufficiently small epsilon,
without simplicity, local spacing estimates or a continuous surrogate law.

若还保留中心、符号与每个出现标签，在每对高度条件下以原
\(p(j,o)/\mu\{|\gamma_o|\}\) 分别提升两侧标签。对耦合的精确原行/列求和，
每侧即恢复原 \(p(j,o)\)。这是概率耦合的数学构造，不是已实现的物理制备。
固定 \(d=\kappa\log(17/16)>0\) 不能被删去；把 \(B\) 当成最大桶、
换成三桶归一或使用 \(BB\) 后验都会改变本题。此处只保留匹配阶，不给最优常数。

Lifting each height using its original conditional center/sign/occurrence
law preserves the full label marginals as well. This is a mathematical
disintegration, with no demonstrated apparatus for preparing it. The actual
Pell value \(d>0\) remains in the upper bound. All estimates concern one fixed
source and complete histogram; no sharp-constant or physical-preparation
claim is added.

### 历元切口的必要性 / Why the epoch cut matters

换成保持分量边缘 \(\mu\) 的平稳随机时刻切口时，固定速率 \(\lambda\) 的
跨切口完整区间被时长偏置：
\[
 \overline t(\lambda)=\sum_{\text{全部八桶 }u}t_uf_u(\kappa\lambda)>0,
 \qquad g_u(\lambda)=\frac{t_uf_u(\kappa\lambda)}{\overline t(\lambda)}.
\]
取对角速率律 \(\Delta_*\mu\) 和条件于速率的独立局部平稳相位。
令 \(\ell=\log(4/3)\)，则 \(t_M=t_B+\ell\)、\(t_L=t_B+2\ell\)。
对这些跨切口类别仍使用原 \(\alpha_L,\alpha_M\) 的同一公式，得到
\[
 J_{\rm straddle}
 =\int\frac{b(\lambda)^2e^{-2c\lambda}}{\overline t(\lambda)^2}
       (t_Lt_B-t_M^2)\,d\mu
 =-\ell^2\int\frac{b(\lambda)^2e^{-2c\lambda}}
                    {\overline t(\lambda)^2}\,d\mu<0.
\]
积分有限，因为固定轨道最小时长 \(\log(18/17)>0\)。这是同原速率边缘的
明确反例：历元恒等式不可直接移植到随机实验室切片。
若没有开始/年龄记录，切口后首完成只报告余时 \(R_0\)，其条件生存律是
\[
 \Pr(R_0>r\mid\lambda)
   =\frac{\sum_u(t_u-r)_+f_u(\kappa\lambda)}{\overline t(\lambda)}
   \quad(r\ge0),
\]
不是离散完整时长律。全局 Palm 制备还把速率边缘改为正比于
\(\mu(d\lambda)\overline t(\lambda)\)，须与保持分量边缘的平稳律分别处理。

At a component-preserving stationary cut, complete straddling intervals have
the length-biased law \(g_u\). Even a diagonal original rate coupling then
gives the strictly negative value above with the unchanged epoch coefficients.
This explicit counterexample blocks automatic transfer to a stationary cut.
Without its start/age record, the first completion reports a residual with
the displayed survival law. A global Palm preparation also tilts the rate
marginal by its mean duration. These are distinct sampling measures.

有限联合钟只比较所列观察下的绝对速率，不决定原量子态、指定地址历史、
壳后验、能量选择、体弧长或实验室钟。同源 \(o\) 与 \(X\) 不因速率相等而相同；
完整场标签 \(h\) 不能由桶读数擦除。下文的非标量地址效应与返回超额保留其全部约束。
冻结的 `D5.S3.Zeros.GRH.riemannHypothesis : RiemannHypothesis` 只用于源零点身份；
一般 C19 正性不是 RH 证明方法。这些书面证明没有新的 Lean 应用、核验证、
冻结、strict 或物理证书。共同作用、制备与物理读出，以及四个物理方向在同一
动力学中的共同实现仍未闭合。

The finite joint clock compares absolute rates under its stated observation.
It does not determine signed occurrences, shell records, full field/quantum
states, addressed histories, energy, body arc length or laboratory time.
The existing non-scalar effects and return excess still obstruct clock-only
closure. The frozen RH input supplies the critical-line identity; generic
C19 positivity is not an RH proof method. No new formal verification, effective
numerical certificate or physical common realization follows. The common
action, preparation, readout and simultaneous four-direction realization
remain open.

<a id="native-same-height-label-bridge"></a>

## 同一实际高度与六标签的条件桥 / Conditional bridge for the same actual height and six labels

本节比较被接受路径上**实际隐藏的正高度**及其生成标签的联合律。有限联合钟的
平方差 \(J\) 和下文 Gibbs/C19 结果保持各自原有范围。这里复用原条件时长律及
概率比识别，另给有限记录的选择、联合误差与完整成本。两种选择有不同量词：
校准逆密度规则服务于固定 \(T\) 精度；平方高度规则保留一般非零的有限 \(T\) 偏差，
只在另述渐近范围中补偿原谱密度。

The comparison retains the actual hidden positive height on the accepted
path, together with labels generated from that path's estimate. It reuses
the established clock identity. Calibrated inverse-density selection can
meet a fixed-cutoff precision target under quantitative calibration and
boundary certificates. Squared-height selection has a residual finite-cutoff
bias; its asymptotic result has a separate range.

### 源、目标与观测合同 / Source, target and observation contract

沿用上文四中心的 \(p_j,u_j,a,Z_j,p_{\rm occ},\mu,N(T),m_t\)，定义简记
\[
 \alpha_j=\frac{p_ja}{Z_j},\quad A=\sum_{j=1}^4\alpha_j>0,\qquad
 r(t)=\sum_j\alpha_j\left[
 \frac1{a^2+(u_j-t)^2}+\frac1{a^2+(u_j+t)^2}\right],\quad
 \mu\{t\}=m_t r(t).
\]
这只是既有折叠密度的简记；每个 \(Z_j\) 仍是完整带号出现和的各自归一量。
本节 \(H=|\gamma_o|\) 是实际持久高度，能量算子仍为 \(H_X=L_2(X)\)。
完整准备保持
\(\nu_{H_{\rm shell},\beta}(dX)p_{\rm occ}(o)\eta(dq)m_X(h)\rho_X\)，
\(\rho_X=e^{-H_X/540}/\operatorname{tr}e^{-H_X/540}\)；壳、出现、几何、场的
所有归一量及原独立关系不变，\(X,o\) 沿路径持久。经典选择不更换 Gibbs 准备
或实际 \(q,h\) 与条件量子态的分支更新。

Fix these source parameters, known \(\kappa>0\), positive finite source
weights \(w\), and finite \(T>0\) with \(N(T)>0\). The notation \(r\)
abbreviates the existing folded density per positive occurrence, without
merging normalizers. Clocks recover neither the original sign nor a
multiplicity copy. The target concerns the actual folded height and makes
no signed-occurrence recovery assertion.

对六素数 \(\mathcal P=(2,3,5,7,11,13)\) 和给定相位 \(\phi_p\)，目标为
\[
 K_\phi(t,s)=2^{-6}\prod_{p\in\mathcal P}
 \left[1+\frac2\pi s_p\cos(t\log p+\phi_p)\right],\qquad
 Q_{T,\phi}\{t,s\}=\frac{m_t}{N(T)}1_{0<t\le T}K_\phi(t,s).
\]
它来自同一个 \(t\) 和六个独立偏移 \(v_p\)，各偏移在 \([0,1)\) 的密度为
\(1+\cos(2\pi v_p)\)，符号为
\(s_p=\operatorname{sgn}_+\cos(t\log p+2\pi v_p+\phi_p)\)。
积分符号函数的一阶谐波给 \(2/\pi\)，故得此核。所有 TV 取概率的半 \(L^1\) 距离。

Select a complete nonexceptional native orbit \(O\) by observing the initial
full projective ray. This measurable herald has original probability
\(g=\eta(O)>0\), independent of the occurrence and shell. Pay for it after
each complete preparation. On a heralded path observe \(n\) actual completed
durations at an epoch cut. No address is forced and no mark is refreshed.
Independent repetitions of the **complete preparation**, and independent
classical randomization, are additional MODEL access. Three independent
slots require three such preparation/acceptance streams.

源对应保持可核查：上文四中心与持久核来源表继续适用。固定 books
`dc69d9bd9dd58b15e856cb3268d36bbe4b16c704` 的
[原始钟历史](https://github.com/the-omega-institute/trureturing-books/blob/dc69d9bd9dd58b15e856cb3268d36bbe4b16c704/books/omega-unification/zh/appendix-a-hopf-fiber-clocks.md#ou-native-clock-history-identification)
提供概率比、有限共同支持和固定轨道饱和界；
[Pell 整数钟族](https://github.com/the-omega-institute/trureturing-books/blob/dc69d9bd9dd58b15e856cb3268d36bbe4b16c704/books/omega-unification/zh/appendix-a-rational-orthogonal-gates.md#ou-native-integral-clock-gap)
提供种子与递推，H.2 的高度准备按**轨道最小分母**赋每点质量。
experiments `3caa04c6b714a198de53da763dca0ce12d855a6e` 的原 C19 完整效应及
本报告有序滤波证明，保证在任意实际内部过去下
\[
 B_t=c_O(t)w(e^{-t}),\quad D_O(z)=\sum_{t\in T_O}B_te^{-zt},\qquad
 \Pr(\tau_{j+1}=t\mid O,o,\mathrm{past})
 =\frac{B_te^{-\kappa Ht}}{D_O(\kappa H)}.
\]
逆对以 \(2K_z\) 选取，同对两个完整量子效应之和为 \(I\)，且两时长相同。
逐次条件概率遂给条件 iid 时长；这不把改变的地址/端点历史恢复成旧辅助链。

The consumer is the same fixed book's
[actual-body TFT readout](https://github.com/the-omega-institute/trureturing-books/blob/dc69d9bd9dd58b15e856cb3268d36bbe4b16c704/books/omega-unification/zh/appendix-a-actual-normal-frame-dynamics.md#ou-body-holonomy-ternary-readout),
with independent slots and the fixed-frequency estimate from
[the ternary bias theorem](https://github.com/the-omega-institute/trureturing-books/blob/dc69d9bd9dd58b15e856cb3268d36bbe4b16c704/books/omega-unification/zh/ch15-s05-projection-bridge-hexagram-gates-and-three-red-lines.md#ou-zero-ternary-cubic-bias).
The counting formula already stated above and the consumer's reproduced
Landau estimate are separate analytical inputs. RH supplies the source's
critical-line identity only. No numerical four-center tuple, effective
counting constant or new formal verification is supplied here.

### 有守卫的双计数推断 / Guarded two-count inference

在 \(O\) 取最短时长 \(t_0\) 和另一时长 \(t_1=t_0+\Delta\)，\(\Delta>0\)。
写 \(B_i=B_{t_i}\)、\(W_O=\sum_{t\in T_O}B_t\)，所有桶均在和中。
给定 \(0<r_0\le1\)，置 \(R=T+r_0\)、\(\delta=r_0/4\)、\(\nu=\kappa\Delta\)，
\[
 p_0=\frac{\min(B_0,B_1)}{W_O}e^{-\kappa R\Delta}>0,\quad
 \varepsilon=\min\left(\frac{p_0}4,\frac{\nu p_0r_0}{64}\right),\quad
 n\ge\left\lceil\frac{\log(4/\beta)}{2\varepsilon^2}\right\rceil.
\]
先述精确校准模型。对 \(n\) 条完整时长的桶频率 \(\widehat f_i\)，只保留
\(\widehat f_0,\widehat f_1\ge p_0/2\) 的记录，输出
\[
 \widehat H=\max\left(0,
 \frac{\log(\widehat f_0B_1/(\widehat f_1B_0))}{\kappa\Delta}\right).
\]
对每个有限实际 \(H\)，两个 Bernoulli Hoeffding 界及并集界给
\(\Pr(\max_i|\widehat f_i-f_i|>\varepsilon\mid H,O)\le\beta\)。
这是**全部支持高度**的条件概率界，未假定紧支撑先验。

The full denominator gives \(f_0\ge B_0/W_O\) and
\(f_1\ge(B_1/W_O)e^{-\kappa H\Delta}\). For \(H\le R\) both are at least
\(p_0\), so the guards pass on the good event. At any height, a guarded
record on that event has \(f_i\ge p_0/4\). The exact source identity is
\(\log(f_0B_1/(f_1B_0))=\nu H\). The logarithm is Lipschitz with constant
\(4/p_0\) between each true and empirical frequency, so the log-ratio
error is at most \(8\varepsilon/p_0\). Projection onto \([0,\infty)\)
cannot increase distance from \(H\). Every guarded good record therefore
has \(|\widehat H-H|\le r_0/8\), even in the unbounded tail. The remaining
\(r_0/8\) can pay for calibrated error.

实际校准须使同一全高度好事件上的总误差不超过 \(\delta\)，并让 \(H\le T\)
记录通过守卫。一个充分条件如下。若报告频率与精确经验频率逐项误差至多
\(\xi_f\)，对数权比与计算误差至多 \(\xi_B+\xi_{\rm num}\)，
增益/时差乘积报告为 \(\widehat\nu>0\)，则要求
\[
 \varepsilon+\xi_f\le p_0/4,\quad
 H_g=\max\left(0,\frac{\log(4B_1/(p_0B_0))}{\nu}\right),\quad
 \frac{8(\varepsilon+\xi_f)/p_0+\xi_B+\xi_{\rm num}
       +H_g|\widehat\nu-\nu|}{\widehat\nu}\le\delta.
\]
守卫及好事件蕴含 \(f_1\ge p_0/4,f_0\le1\)，概率比遂给 \(H\le H_g\)，
所以增益项也未偷用截断先验。校准失败概率加进下文 \(\beta\)；样本数中的
失败预算应相应分配给纯计数。\(p_0\) 可用经认证的较小下界替代。

Raw-clock categories, gain and relative weights require calibration.
A sufficient exact-category timing error is less than one quarter of the
minimum separation of the two durations from each other and all other buckets, with
equally accurate centers; otherwise certify \(\xi_f\) and its failure
probability. On the growing family below this separation is of order
\(1/N\). Relative gain accuracy is typically of order \(r_0/R\), and
log-weight-ratio accuracy of order \(\kappa\Delta r_0\). The gauge change
\(z\mapsto z+c,\ w(u)\mapsto w(u)u^{-c}\) leaves clock probabilities
unchanged, so unknown gain/weights are not inferred for free. Calibration
cost is an explicit, unpriced input.

### 全 Pell 直方图与付费几何 / Full Pell histogram and paid geometry

为给双计数常数一个源支持的增长族，取
\[
 q_k=(1,0,k,k)/h_k,\qquad h_k^2-2k^2=1,\quad N=h_k^2=2k^2+1.
\]
原递推为 \((h_k,k)\mapsto(3h_k+4k,2h_k+3k)\)。首壳为 \((3,2)\)，其后
\(k\ge12\)。直接四元数乘法给
\[
 M_k=N\operatorname{Ad}_{q_k}=
 \begin{pmatrix}1-2k^2&-2k&2k\\2k&1&2k^2\\-2k&2k^2&1\end{pmatrix},\qquad
 u_{\ell b}=\frac{N+\ell^{\mathsf T}M_kb}{4N}.
\]
\(\ell,b\in\{\pm1\}^3\) 对应全部 64 个原文字地址，严格保留 \(0<u<1\)。
下表给完整推导的分组，每行原有 16 地址；“值:重数”均按带号重叠计。
\(\epsilon=b_3/b_2\)、\(\zeta=\ell_3/\ell_2\)。

| \((\epsilon,\zeta)\) | 合法值:重数（\(k\ge12\)） / Legal values:counts | 非法值:重数 / Excluded values:counts |
| --- | --- | --- |
| \((+,+)\) | \((k^2+1)/N:4;\ (2N-1)/(2N):4\) | \(-k^2/N:4;\ -1/(2N):4\) |
| \((+,-)\) | \((2k+1)/(2N):4;\ (k^2+k)/N:4;\ (k^2-k)/N:4\) | \((1-2k)/(2N):4\) |
| \((-,+)\) | \((2k+1)/(2N):4;\ (k^2+k)/N:4;\ (k^2-k)/N:4\) | \((1-2k)/(2N):4\) |
| \((-,-)\) | \((2N-3)/(2N):4;\ (k^2+2k)/N:2;\ (k^2-2k)/N:2;\ (4k+1)/(2N):2\) | \((1-k^2)/N:4;\ (1-4k)/(2N):2\) |

For completeness put \(c=1-2k^2\). In the first row the dot product is
\(cx+2Ny\), where \(x=\ell_1b_1,y=\ell_2b_2\); each sign pair has four
preimages. In the second row it is \(cx+4ky\), with
\(x=\ell_1b_1,y=\ell_2b_1\); the third has \(cx-4ky\), with
\(y=\ell_1b_2\). Each again has four preimages. In the last row put
\(x=\ell_1b_1,y=\ell_2b_2,z=\ell_2b_1\); then
\(\ell_1b_2=xyz\) and the dot product is
\(c(x+2y)+4kz(1-xy)\), with two preimages per triple.
For \(x=y\) the two values have four preimages each; for \(x=-y\) the four
values have two each. Substitution yields every table entry.

合并得到九个合法桶及重数
\[
 \begin{array}{c|rrrrrrrrr}
 u&\frac{2N-1}{2N}&\frac{2N-3}{2N}&\frac{k^2+1}{N}
 &\frac{2k+1}{2N}&\frac{k^2+k}{N}&\frac{k^2-k}{N}
 &\frac{k^2+2k}{N}&\frac{k^2-2k}{N}&\frac{4k+1}{2N}\\\hline
 c_k(u)&4&4&4&8&8&8&2&2&2
 \end{array}
\]
共 42 合法、22 非法地址。\(k\ge12\) 时各合法值严格在 \((0,1)\)，前两值
\(U_1,U_2\) 最大。其余桶不可删除，完整分母为
\(D_k(z)=\sum_{\text{九桶}}c_k(u)w(u)u^z\)。
首壳 \(k=2,N=9\) 使 \((k^2-2k)/N=0\) 的两地址被守卫排除，其余合并
恰为上文 \((2/9,5/18,1/2,5/9,2/3,5/6,8/9,17/18)\) 与重数
\((8,8,2,4,8,4,2,4)\)，共 40；首壳的第二大值为 \(8/9\)，不能误用后壳公式。
Hurwitz 共轭双射全部字母，故整个直方图沿完整轨道恒定，包含分母改变的点。

The orbit and source mass also need proof. The 96 integral actions are the
even coordinate permutations with even sign parity. They act freely on
\((1,0,k,k)\): the distinct 1 and 0 positions are fixed, the only
nonidentity permutation of equal tails is odd, and sign parity fixes the
zero-coordinate sign. To see the remaining actions explicitly, write the
Hurwitz group as \(Q_8\cup tQ_8\cup t^2Q_8\),
\(t=(1+i+j+k)/2\). Equal coset indices on the left and right give the
96 integral actions: for each of three indices there are
\(8\cdot8/2=32\) actions after simultaneous signs are identified.
The six unequal index pairs give \(6\cdot32=192\) actions; multiplying
\(t\) and the coordinate units shows that all their matrix entries are
\(\pm1/2\). These are orthogonal matrices.
Here \(k\) is even and \(h_k\) odd. Their image numerators after multiplying
by 2 are all odd. Orthogonality makes two rows cancel the equal tails,
giving numerators \(\pm1\). Such an image cannot fix the integral seed.
Thus the full orbit has 288 points: 96 have reduced denominator \(h_k\),
and 192 have reduced denominator \(2h_k\). Integral images also contain
\(\pm1\) in their numerators, so the minimum orbit denominator is exactly
\(h_k\).

In the half-integral case the two columns multiplying the equal tails are
orthogonal sign columns: they agree in two rows and disagree in two rows.
The latter rows have doubled numerator \(\pm1\); all four are odd because
\(k\) is even. This proves the denominator and nonstabilization assertions
without assuming a free action from the first shell alone.

因此每点用同一个**最小轨道分母**权重，而非逐点分母权重：
\[
 g_k=\eta(O_k)=\frac{288}{Z_\eta h_k^6}=\frac{288}{Z_\eta N^3}.
\]
射线空间是 144 原子、每个质量 \(2/(Z_\eta N^3)\)。初始完整射线的轨道事件
独立于 \(o\)，不是强制准备 \(q_k\)，也不是免费限制到 96 态子轨道。

For \(k\ge12\), elementary logarithm bounds give
\[
 \frac1N<\Delta_k=\log\frac{U_1}{U_2}\le\frac2N,\quad
 \tau_{\max}=\log\frac{2N}{2k+1},\quad D_k(z)\le42w_{\max}U_1^z.
\]
Let \(R_w=\max_{\rm nine\ buckets}w/\min_{\rm nine\ buckets}w\). The exact
constant needed is
\(\min(4w(U_1),4w(U_2))/\sum c_k(u)w(u)\), not a minimum duration.
Choose before sampling the first Pell \(N\ge\max(289,\kappa R)\).
The recurrence has \(h_{\rm next}<6h\), hence
\(N<36\max(289,\kappa R)\) and \(\kappa R\Delta_k\le2\). Consequently
\[
 p_0\ge\frac{2e^{-2}}{21R_w},\qquad
 n=O\!\left(\frac{R_w^2N^2}{\kappa^2r_0^2}\log\frac4\beta\right)
\]
in the exact calibrated model, with the explicit \(\varepsilon\) formula
covering small parameters. Fixed \(\kappa\), bounded \(R_w\) and
\(R\asymp T\) give the quadratic count budget. Source-verified \(w=1\) is
one MODEL member. Pointwise positivity alone gives no uniform \(p_0\) or
polynomial growing-family cost: the fixed positive finite function
\(w(u)=\exp((1-u)^{-2})\) has
\(w(U_2)/w(U_1)=\exp(-32N^2/9)\), so the second bucket can be exponentially
suppressed. No numerical cost advantage is inferred.

### 固定截止的校准逆密度选择 / Calibrated inverse density at a fixed cutoff

保持守卫及 \(|\widehat H-H|\le\delta\) 好事件，置 \(d=T+r_0/2\)。仅在守卫
通过且 \(\widehat H\le d\) 时，以独立硬币按
\(\min(1,c/\widetilde r(\widehat H))\) 接受。取已知
\[
 0<c\le\inf_{0\le x\le d}r(x),\qquad
 c=2\sum_j\frac{\alpha_j}{a^2+(|u_j|+d)^2}
 \quad\hbox{为一个符号充分选择。}
\]
要求 \(|\log\widetilde r-\log r|\le\chi\) 在 \([0,d]\) 经校准成立，剩余硬币
概率误差界记为 \(\xi_a\)。接受后才生成六个新偏移，使用 \(\widehat H\) 产生符号。

The proof comparator, not an available hidden-height oracle, accepts the
**actual** \(H\) with \(c/r(H)\,1_{H\le T}\) and uses that same \(H\) in
its signs. Each positive occurrence up to \(T\) then has unnormalized mass
exactly \(c\); its acceptance is \(A_F=cN(T)\) and its accepted joint law
is \(Q_{T,\phi}\). Each Lorentzian has logarithmic derivative bounded by
\(1/a\), and a positive mixture inherits the bound. Put
\(v=\delta/a+\chi\), \(\theta=e^v-1\),
\(J_T=N(T+r_0)-N(T)\), with the lower endpoint strictly excluded.
On the good event all \(H\le T\) are eligible, and all \(H>T+r_0\) are
rejected. An atom exactly at \(T\) is included, without a nearest-zero query.

若第 \(p\) 个相位误差至多 \(e_{\phi,p}\)、偏移律 TV 误差至多 \(\zeta_p\)，
共享偏移耦合给
\[
 L_\phi=\min\left(1,\frac2\pi\sum_{p\in\mathcal P}
 (\delta\log p+e_{\phi,p})+\sum_p\zeta_p\right).
\]
相位移动 \(b\) 使符号不同的圆周集合长度至多 \(|b|/\pi\)，偏移密度至多 2；
再用并集界即得。固定 \(H\le T\) 的接受误差至多 \((c/r(H))\theta\)。条带上
接受概率至多 \(ce^v/r(H)\)，故保留其全部重数后，定义
\[
 d_F=A_F\theta+ce^vJ_T+\beta+\xi_a,\qquad
 D_F=d_F+A_F(1+\theta)L_\phi.
\]
共享实际 \(H\)、硬币与偏移，非条带好记录的接受/标签不一致、条带及坏记录
分别被这些项控制。若实际接受概率为 \(\widehat A_F\)，则
\[
 |\widehat A_F-A_F|\le d_F,\qquad
 \operatorname{TV}\bigl(\mathcal L(H,s\mid\mathrm{accept}),Q_{T,\phi}\bigr)
 \le\min\left(1,\frac{2D_F}{A_F-d_F}\right)\quad(d_F<A_F).
\]
条件化界来自两个未归一接受子测度的距离及总质量差；分母不能省去。

This is a conditional fixed-\(T\) precision theorem. Local finiteness makes
\(J_T=0\) for sufficiently small positive \(r_0\), even if \(T\) is a zero
height. An effective bound needs a supplied quantitative boundary/counting
certificate and calibration of the original mixture; none is numerically
supplied here. Under arbitrarily accurate such inputs, shrinking
\(r_0,\chi,\xi_a,L_\phi,\beta/A_F\) gives any prescribed positive TV
accuracy at this fixed \(T\), with finite but possibly huge resources.
An unknown boundary mass stays in the bound, rather than being set to zero.

### 平方高度补偿及有限偏差 / Squared-height compensation and its finite bias

另一规则不用 \(Z_j\) 作为观察者接受程序的输入：守卫通过且
\(\widehat H\le d=T+r_0/2\) 时，以 \((\widehat H/d)^2\) 接受，然后同样用该
路径估计值及新偏移生成标签。证明比较器以 \((H/d)^2 1_{H\le T}\) 接受实际高度。
写
\[
 B_T=\sum_{t\le T}m_t r(t)t^2,\quad A_S=B_T/d^2,\qquad
 Q^S_{T,\phi}\{t,s\}=\frac{m_t r(t)t^2}{B_T}1_{t\le T}K_\phi(t,s).
\]
有限 \(T\) 时它一般不是 \(Q_{T,\phi}\)。源归一量仍在 \(B_T,A_S\)、原准备与
成本中；只从观察者接受规则的输入中消去了它们。

To quantify the residual put \(D_j=a^2+u_j^2\), \(\vartheta_j=\alpha_j/A\) and
\[
 e_j(t)=\frac{t^2}{2}\left[
 \frac1{a^2+(u_j-t)^2}+\frac1{a^2+(u_j+t)^2}\right],\qquad
 e_j(t)-1=
 \frac{(3u_j^2-a^2)t^2-D_j^2}{(t^2+D_j)^2-4u_j^2t^2}.
\]
Combining the fractions gives their half-sum
\((t^2+D_j)/((t^2+D_j)^2-4u_j^2t^2)\), proving the identity and
\(e_j(t)-1=O(t^{-2})\). Separate zero counting implies
\(\sum m_t/t^2<\infty\), hence
\[
 C_{\rm src}=\sum_{t>0}m_t\max_j|e_j(t)-1|<\infty,\quad
 E_T=\sum_{t\le T}m_t\left(\sum_j\vartheta_je_j(t)-1\right),\quad
 |E_T|\le C_{\rm src},\quad B_T=2A(N(T)+E_T).
\]
For a symbolic majorant let \(D_* =\max D_j\),
\(R_* =\max(1,2\sqrt{D_*})\). For \(t\ge R_*\), the denominator is at
least \(t^4/16\), so \(|e_j(t)-1|\le52D_*/t^2\). Consequently
\(C_{\rm src}\le N(R_*)(1+R_*^2/a^2)+52D_*\sum_{t>R_*}m_t/t^2\).
No numerical value of this source-dependent constant is claimed.

有限偏差的精确表达及充分界为
\[
 b_S(T)=\frac12\sum_{t\le T}m_t
 \left|\frac{r(t)t^2}{B_T}-\frac1{N(T)}\right|,\qquad
 b_S(T)\le\min\left(1,\frac{C_{\rm src}}{N(T)-C_{\rm src}}\right)
 \quad(N(T)>C_{\rm src}).
\]
把 \(\sum\vartheta_je_j=1+\epsilon_t\) 代入，分子绝对和至多
\(\sum m_t|\epsilon_t|+|E_T|\le2C_{\rm src}\)。相同条件标签核的 Markov
收缩把高度 TV 界传到联合律。较小 \(T\) 仅保留精确表达或平凡界 1；
增大 \(n\) 不能消除 \(b_S(T)\)。

Let \(b_r=\mu\{T<H\le T+r_0\}\). On a good record with \(H\le T\),
squared acceptance changes by at most \(2\delta/d\); outside that range
only the strict strip can leak. With absolute acceptance-calibration
error \(\xi_a\), set
\[
 d_S=\beta+b_r+2\delta/d+\xi_a,\qquad D_S=d_S+L_\phi.
\]
Coupling at the actual \(H\), shared coin and shared offsets gives
\[
 |\widehat A_S-A_S|\le d_S,\qquad
 \operatorname{TV}\bigl(\mathcal L(H,s\mid\mathrm{accept}),Q_{T,\phi}\bigr)
 \le\min\left(1,b_S(T)+\frac{2D_S}{A_S-d_S}\right)\quad(d_S<A_S).
\]
This conservative bound keeps bad records, strip leakage, calibration,
phase error and the actual acceptance denominator.

对固定源参数，原计数公式与配对尾论证给 \(r(t)\sim2A/t^2\)、
\(A_S\sim(A/\pi)\log T/T\)。当 \(r_0\le1\) 时，\(J_T=O(\log T)\)、
\(b_r=O(\log T/T^2)\)，故 \(b_r/A_S=O(1/T)\)、\(b_S(T)=O(1/N(T))\)。
这些带源常数的渐近界不是任意固定 \(T\) 的有效数值证书。
原固定频率误差 \(e_T=\log^2(3T)/N(T)\) 比这两项大一阶以上；原消费者条件
\(e_T=o(a_T^3\eta_{\rm body}^2)\) 下二者均可忽略。例如取
\(r_0,\beta\) 为 \(\eta_{\rm body}^2/T^3\) 量级，再把校准与偏移误差调到显示
界所需精度，其余联合误差为 \(o(a_T^3\eta_{\rm body}^2)\)。所需有限 \(n\)、
校准和重复准备仍全部支付；平方规则没有替代固定截止定理。

### 精确性边界、完整成本与独立性 / Exactness, full costs and independence

每个支持高度下，每个有限合法原始钟前缀都有正似然。任一正成功率的有限前缀
接受事件在任意更高的支持高度也有正成功率；独立硬币不改变该事实。
几乎必然有限停止也只是可数有限停止前缀的并。因此有限记录不能给非空精确硬
截止或精确高度证书。Hurwitz 分量的原质量 \(24/Z_\eta\) 仍严格为正，所有时长
为 \(\log2\)，任意长记录均盲于高度；本节只用付费初始几何选择排除它。

On the fixed first Pell orbit retain all eight buckets,
\(g=288/(Z_\eta3^6)\), \(\Delta=\log(17/16)\) and the original weights.
The count lower bound \(p_0\) decays as \(e^{-\kappa R\Delta}\), giving a
conservative sufficient epoch budget with factor \(e^{2\kappa R\Delta}\).
The source's shortest-bucket coupling bounds two high-mark path laws by
\(nC_O(e^{-\kappa H\Delta}+e^{-\kappa H'\Delta})\). Fixed records or raw-clock
budgets cannot give uniform nonzero testing advantage over the unbounded
spectrum on that orbit. This does not exclude finite-cutoff approximation
or prove an optimal complexity bound. Growing geometry exchanges this
conditioning for a paid \(N^{-3}\) herald, full-bucket weight conditions and
increasingly precise clock bins.

任一路线取实际接受概率 \(\widehat A\)、对应 \(d_{\rm acc}=d_F\) 或 \(d_S\)，
并用 \(A_{\rm ideal}\) 表示对应 \(A_F\) 或 \(A_S\)。独立完整尝试、先识别几何再
运行钟时，每个接受槽的准确计数与充分上界为
\[
 \begin{array}{c|c|c}
 \text{资源 / resource}&\text{期望 / expectation}&\text{上界 / upper bound}\\\hline
 \text{完整源准备 / complete draws}&1/(g\widehat A)&1/[g(A_{\rm ideal}-d_{\rm acc})]\\
 \text{完成历元 / completed epochs}&n/\widehat A&n/(A_{\rm ideal}-d_{\rm acc})\\
 \text{所有入选几何尝试的原始钟 / all eligible raw time}
 &n\mathbb E_\mu[m_O(\kappa H)]/\widehat A
 &n\tau_{\max}/(A_{\rm ideal}-d_{\rm acc})
 \end{array}
\]
其中 \(m_O(z)=\sum_ttf_{O,z}(t)\)。最后等式来自 iid 尝试的总成本递推，不要求
一次尝试的成本与接受事件独立。**仅接受路径**的原始钟为
\(S_n\in[n\tau_{\min},n\tau_{\max}]\)，其条件均值不能替换成
\(n\mathbb E_\mu m_O(\kappa H)\)。

For three independent accepted slots multiply this vector by three,
retaining accepted reports while preparing the next slot; no cubed
simultaneous-success penalty is needed. Add 18 fresh biased offsets,
acceptance coins on eligible trials, initial-ray recognition, scalar
computation, preparation, C19 control and calibration costs.

固定源参数与增益、\(0<r_0\le1\) 且权比有界时，增长 Pell 有
\(g=\Theta(T^{-3})\)。平方高度规则，或采用上文显示的充分 \(c\) 的逆密度规则，
在 \(d_{\rm acc}/A_{\rm ideal}\le\epsilon_*<1\) 的固定相对误差裕量下有
\(\widehat A=\Theta(\log T/T)\)。选用上文充分 \(n\) 预算，完整准备与历元的
期望成本分别充分为 \(O(Z_\eta T^4/\log T)\) 与
\(O(T^3r_0^{-2}\log(4/\beta)/\log T)\)，保留原源、权重与增益常数；原始钟
上界再乘 \(\tau_{\max}=O(\log T)\)。任意其他准许的 \(c=c_T>0\) 仍有
\(A_F=c_TN(T)\)，应在上表使用实际 \(\widehat A_F\)，没有统一多项式成本保证。
这些是充分的 MODEL 计数，不是数值收益或实验室吞吐量。

At fixed source parameters and gain, \(0<r_0\le1\) and bounded weight
ratios, growing Pell has \(g=\Theta(T^{-3})\). For the squared-height rule,
or inverse density using the displayed sufficient \(c\), a fixed relative
error margin \(d_{\rm acc}/A_{\rm ideal}\le\epsilon_*<1\) gives
\(\widehat A=\Theta(\log T/T)\). Choosing the sufficient \(n\) budget above
gives sufficient expected costs \(O(Z_\eta T^4/\log T)\) for complete draws
and \(O(T^3r_0^{-2}\log(4/\beta)/\log T)\) for epochs, retaining original
source, weight and gain constants. The raw-time upper bound has the extra
factor \(\tau_{\max}=O(\log T)\). For any other admitted \(c=c_T>0\),
\(A_F=c_TN(T)\) still holds: use the actual \(\widehat A_F\) in the table,
with no uniform polynomial-cost guarantee. These are sufficient MODEL
counts, not numeric ROI or laboratory throughput.
A cap of \(K\) complete draws has failure \((1-g\widehat A)^K\) per slot,
to be charged separately.

同一路径的三个时间窗不产生三个目标高度。若保留至少两个不同高度，单路径的
三实际高度恒在对角线，独立目标在该对角线的概率为
\(\sum_{t\le T}(m_t/N(T))^3<1\)，所以 TV 至少为一减此和。
相同单槽边缘不能推出独立乘积律；重复**完整**准备是附加合同。
源测度 \(\eta\)、几何成功率 \(g\)、体尺度 \(\eta_{\rm body}\)、原始时长
\(\sum\tau_j\)、坐标时、固有时和实验室时长都是不同对象，未给互换标定。

### 一次普通 TFT 调用及仍缺的接口 / One ordinary TFT use and the remaining interface

明确已知标签合成的数学对象：对单位四元数 \(q=a+bi+cj+dk\)，令
\[
 U(q)=\begin{pmatrix}a+bi&c+di\\-c+di&a-bi\end{pmatrix},\quad
 L_s=\frac{1+s_2i+s_3j+s_5k}{2},\quad
 R_s=\frac{1+s_7i+s_{11}j+s_{13}k}{2},\quad
 V_s=U(L_s)\otimes\overline{U(R_s)},\quad \Phi_s(B)=V_sBV_s^*.
\]
矩阵中的 \(i\) 是复单位；直接乘法给 \(U(qr)=U(q)U(r)\)、
\(U(\bar q)=U(q)^*\)，从而同一标签的逆是 \(V_s^*\)，不是对平均值的逆。
这采用源 Choi 编码 \(J(Lq\bar R)=(U(L)\otimes\overline{U(R)})J(q)\)。

对每个固定且独立于所有抽样的 \(G\in SO(3)\)，另要求可实际调用登记的左侧
\(S,S^{-1}\)，\(S\sigma(v)S^*=\sigma(Gv)\)，其中 \(\sigma_j\) 依次为
\(iU(i),iU(j),iU(k)\)，并满足
\(\sigma(v)\sigma(w)=(v\cdot w)I+i\sigma(v\times w)\)。
已知六标签须可实际合成上述酉门及逐样本逆。
对抽到的 \(Y\) 用 \(Y^{-1}\)，不能把平均信道求逆。实际调用次序为
\[
 \Phi_X\circ\Phi_{Y^{-1}}\circ
 (\mathcal C_S\otimes\mathrm{id}_R)\circ\Phi_Z\circ
 (\mathcal C_{S^{-1}}\otimes\mathrm{id}_R),\qquad \mathcal C_S(A)=SAS^*,
\]
最右先作用，共轭仅在左子系统。一般 \(G\) 移动支撑到共轭子群，不能强制保持
原 144 标签读出范围。一次普通协议不要求受控未知 \(G\)；多次保留调用、完整过程
律及受控扩展仍各有自己的保留/逆/控制合同。

Under this separately supplied interface, registered probe and Pauli
frames, and independent slots, let \(\epsilon_i\) be the joint TV bounds
(including calibration). The source streams, acceptance coins and offsets
are independent of the supplied target input, probe preparation and finite
ancilla, as well as the fixed \(G\); they are not extracted by measuring
that input. Independent couplings give product-law TV at most
\(\epsilon_3=1-\prod_{i=X,Y,Z}(1-\epsilon_i)\le\sum_i\epsilon_i\).
Mixing the same supplied operations at matching labels gives output
trace-norm error at most \(2\epsilon_3\), uniformly over input states and
finite ancillas. This conservative bound also keeps height registers.
It creates no quantum operation. Classical records independent of unknown
\(G\) alone cannot implement its \(G\)-dependent matrix element.

保留原消费者记号
\[
 a_T=\frac{T}{2\pi N(T)},\quad e_T=\frac{\log^2(3T)}{N(T)},\quad
 \ell_p=-\frac{2\log p}{\pi\sqrt p},\quad
 R_G=\frac{[x]_\times[y]_\times^{\mathsf T}[Gz]_\times}{8}.
\]
固定相位 \(\phi_p=\arccos(c_p/\ell_p)\) 实现左向量 \(x,y,z\) 的坐标
\(|c_p|\le|\ell_p|\)，右侧三相位为 \(\pi/2\)。源固定频率展开及
\(\mathcal D\mathcal K=\mathcal K\mathcal D=0\) 给
\(\mathcal D\otimes\mathcal D+a_T^3(\mathscr L_{R_G}\otimes\mathcal D)+O(e_T)\)，
保持原 \(O(e_T)\) 范围。这里 \(\mathcal D(B)=\operatorname{tr}(B)I_2/2\)，
\(\mathcal K_v(I)=0,\ \mathcal K_v(\sigma(r))=\sigma(v\times r)/2\)，
\(\mathscr L_R(I)=0,\ \mathscr L_R(\sigma(r))=\sigma(Rr)\)。
为核查消费者公式，单标签左 Bloch 旋转为
\(-r/2+s(s\cdot r)/2+(s\times r)/2\)；八符号均匀和为零，
以 \((v\cdot s)/8\) 加权的和为 \([v]_\times/2\)。
源有限频率展开
\(\Pr_T(s)=2^{-6}(1+a_T\sum_{p\in\mathcal P_L}c_ps_p)+R_T(s)\)，
\(\sum_s|R_T(s)|\le Ce_T\)，所以三槽分别为
\(\mathcal D\otimes\mathcal D+a_T\mathcal K_x\otimes\mathcal D+O(e_T)\)、
\(\mathcal D\otimes\mathcal D+a_T\mathcal K_y^\dagger\otimes\mathcal D+O(e_T)\)、
\(\mathcal D\otimes\mathcal D+a_T\mathcal K_{Gz}\otimes\mathcal D+O(e_T)\)。
独立性给平均信道的复合；\(\mathcal D^2=\mathcal D\) 与上述零交叉项给所列
三次块。有限酉信道有符号和的总绝对权控制余项，附加有限辅助系统亦同。
这只是原 \(O(e_T)\) 公式的对应说明，不改进其尺度。
登记单位 \(v,w\)，选单位 \(x_0\perp w\)，编程
\(x=\lambda_{\rm prog}x_0,y=\lambda_{\rm prog}w,z=\lambda_{\rm prog}v\)，
\(0<\lambda_{\rm prog}\le\min|\ell_p|\)，制备左探针轴 \(x_0\times w\)，测 \(\sigma(w)\)，则
\[
 M_{v,w}(G)=-\frac{\lambda_{\rm prog}^3}{8}a_T^3\langle w,Gv\rangle+O(e_T).
\]
这由 \(R_G=-\lambda_{\rm prog}^3w(x_0\times Gv)^{\mathsf T}/8\) 直接得到。
交换 \(v,w\) 的半差读取 \((G-G^{\mathsf T})/2\)。

For each Pauli mean add the systematic bound
\[
 B_{\rm mean}=Ce_T+2\epsilon_3+\sum_{\rm primitives}d_g
              +2b_{\rm probe}+h_{\rm obs}+b_{\rm frame},
\]
where \(d_g\) are full diamond errors of the registered calls,
\(b_{\rm probe}\) is probe trace distance, and \(h_{\rm obs}\) observable
operator-norm error. Phase/offset terms already in \(\epsilon_i\) are not
added twice. Any correlation defect needs its own TV term. Dividing by
\(\lambda_{\rm prog}^3a_T^3/8\) amplifies absolute mean errors accordingly.
For two settings on each of two routes, \(M\ge2u^{-2}\log(8/\rho)\)
independent output trials per mean suffice for simultaneous statistical
error at most \(u\), with failure probability \(\rho\). The route contrast
has error at most \(2u+2B_{\rm mean}\). The four means use \(12M\) accepted
slots: multiply the per-slot preparation/epoch/all-trial raw-time vector
by \(12M\), and offset draws by \(72M\). Calibration failures also enter
the output confidence budget. A full \(m\)-call adaptive transcript needs
its own hybrid error budget, which can grow by \(m\).

原实际体几何在其曲率、定向、理想接合及超静态共同速率合同下，给等长等时的
一次/两次正交路线和非零系数
\(c_{\rm body}=\lambda_{\rm prog}^3X_{\rm geom}M_{\rm geom}Y_{\rm geom}/
(16\|L^{-1}d_{\rm geom}\|)\) 乘 \(s_T=a_T^3\eta_{\rm body}^2\) 的对比；
\(d_{\rm geom}=(M_{\rm geom},-X_{\rm geom},Y_{\rm geom})\)，保持原可行几何。
具体几何输入为源已证明的同起点 \(A\)、终点 \(D\) 两路线输运 \(P_1,P_2\)，
共同短直达线输运 \(P_0\)，以及 \(G_j=P_0^{-1}P_j\)。登记已知可逆曲率算子
\(L\)，取 \(X_{\rm geom}=1,M_{\rm geom}=Y_{\rm geom}=1/10\)，
\(v\times w=L^{-1}d_{\rm geom}/\|L^{-1}d_{\rm geom}\|\)。源有向面积展开给
\(A_{v,w}(G_1)=o(\eta_{\rm body}^2)\)、
\(|A_{v,w}(G_2)|=X_{\rm geom}M_{\rm geom}Y_{\rm geom}
\eta_{\rm body}^2/(2\|L^{-1}d_{\rm geom}\|)+o(\eta_{\rm body}^2)\)，
其中 \(A_{v,w}(G)=\langle w,(G-G^{\mathsf T})v/2\rangle\)；代入两设置半差
便得上述 \(c_{\rm body}s_T+o(s_T)\)。共同长度 \(\ell(\eta_{\rm body})\)
满足 \(\ell/\eta_{\rm body}\to6/5\)，在 \(-c^2dt^2+g_B\)、共同速率
\(0<V<c\) 及理想瞬时接合下，二路线精确同有
\(\Delta t=\ell/V\)、\(\Delta\tau=(\ell/V)\sqrt{1-V^2/c^2}\)。
这些为固定几何来源的输入与复用结论，不是从钟估计推导的几何实现。
要求 **原条件** \(e_T=o(s_T)\)，即计数渐近层面
\(T\eta_{\rm body}^2/(\log T)^4\to\infty\)，并另要求
\(\sum_i\epsilon_i+\sum_gd_g+b_{\rm probe}+h_{\rm obs}+b_{\rm frame}+u=o(s_T)\)。
\(u\) 为信号固定比例时，样本均值预算为
\(O(a_T^{-6}\eta_{\rm body}^{-4}\log(1/\rho))\)；要求小 \(o\) 精度时需再增因子。
没有改变 Landau 余项或宣称更宽尺度范围。

The geometric equal-time statement requires the source's common speed,
ultrastatic product metric and ideal joins, plus equal registered durations
for corresponding spin and arithmetic operations in the complete readout.
Native clocks establish none of those schedules. Report generation,
Pell heralding and C19 Petz reversal implement neither ordinary \(S,S^{-1}\)
nor the full C19/body intertwiner. Full \(V\) amplitude transport, a common
physical action, calibrated energy/reset/retention costs and the simultaneous
four physical directions remain open. This is conditional written
mathematics with no new Lean, freeze, strict or physical realization claim.

## 零极限投影的实际反例

在同一带号 Pell 轨道定义 \(P_U=M_U/4\)，其中 \(M_U\) 为四地址计数算子；
\(\Pi_U\) 为分量平均，二者不同。取固定、与 \(s,\lambda,n\) 无关的
\[
 g=\Phi-\Pi_U\Phi,\qquad f=(I-P_U)g.
\]
精确有 \(\mathbb E f=0,\ \Pi_U f=0,\ \|f\|^2=13/162\)，且 \(f(-q)=f(q)\)。
其值 \(1/2,-1/9,-7/18,1/3,-1/18\) 的态数依次为 \(48,72,48,24,96\)。
复算在每个基向量验证稀疏多项式
\[
 (P_U-I)(P_U-\tfrac12 I)P_U(P_U+\tfrac12 I)=0,
\]
加上分量连通性，保证快空间上 \(I-P_U\) 可逆。
令 \(M_B\) 为 **未归一化** 的二地址 \(8/9\) 计数算子，则
\[
 c=\tfrac14\Pi_U M_Bg=\frac9{46}\Pi_U\Phi,\qquad
 c=\pm1/6,\quad \|c\|^2=1/36.
\]
令 \(\delta=(16/17)^s\)，完整归一化给
\[
 P_s=P_U+\delta D+o(\delta),\quad D=M_B/4-P_U/2.
\]
若 \(E_s\) 是趋于 1 的 24 维谱簇投影，分离谱簇的一阶投影式给
\[
 E_sf=\delta\,\Pi_U D(I-P_U)^{-1}f+o(\delta)
      =\delta c+o(\delta).
\]
可由 \(E_s^2=E_s\)、\(E_sP_s=P_sE_s\) 的非对角块求出此式。
常数模的系数严格为零，其他近一模有正权且趋于 1。
任给 \(r<1\)，完整 \(p\) 的无界正支持包含足够大的有限 \(\lambda\)，
使这一慢簇的非恒定特征值大于 \(r\) 且 \(E_{\kappa\lambda}f\ne0\)。
偶相关遂至少为
\(p_\lambda\|E_{\kappa\lambda}f\|^2r^{2n}\)。
另一方面每个有限标记的链均收敛，有界收敛给 \(C_f(n)\to0\)。
所以 \(\lim C_f(n)^{1/n}=1\)，排除任何 \(O(e^{-cn})\)、\(c>0\) 的混合界。
只用 \(\Pi_U f=0\) 不能得到指数结论；这里不主张新的定量幂律。
将 \(f\) 在其他轨道置零，同一反例仍在原 \(\eta\) 中有正质量。
这是原生读数反例，未宣称它还下降到整个注册尖端纤维。
三类反差 \(g_{\rm cl}\) 的 \(P_sg_{\rm cl}=-g_{\rm cl}/2\) 则独立保持精确的 \(4^{-n}\) 指数控制。

## 十二态场与完整入射能量

新增场定义为 \(\psi_i(h)=\rho_2(G_i)v_+\)（\(i\ne r\)），\(\psi_r(h)=\rho_2(G_rh)v_+\)，其中 \(\rho_2=\operatorname{Sym}^2\)，\(v_+\) 是固定 \(I\) 的归一最高权向量。\(\rho_2(-h)=\rho_2(h)\)，双侧门与中心变号交换，能量、制备及更新均下降到 \(H/\{\pm1\}\) 的 12 类。程序仍独立在带符号的 24 单位上计算全部三维向量与 135 边能量，并把 24 态转移推前后比较 12 态转移。该商只作用于新增 \(h\)，没有商掉原生 \(q\) 的符号或选择器。

总能量与制备为

\[
 E_X(h)=\sum_{\{i,j\}}s_{ij}\|\psi_i(h)-\rho_2(U_{ij})\psi_j(h)\|^2,
 \quad m_X([h])=\frac{e^{-\epsilon E_X(h)}}{\sum_{[k]}e^{-\epsilon E_X(k)}}.
\]

每边至多 4、135 边，故源给出 \(0\le E\le540\)。预先据此固定 \(\epsilon=1/540\)，另列 \(\epsilon=0\) 控制；响应计算没有回拟此参数。写 \(E=E_{\rm rest}+E_r\)，后者只有 18 条单位刚度边，\(0\le E_r\le72\)。\(E_{\rm rest}\) 的共同因子从 \(m_X\) 与每个 Metropolis 比率严格约去，不是近似删边。

若 \(h=(h_0,h_1,h_2,h_3)\)，令

\[
 a(h)=\langle v_+,\rho_2(h)v_+\rangle
 =\left(h_0+i(h_1+h_2+h_3)/\sqrt3\right)^2,
 \quad C_r(X)=\sum_{j\sim r}s_{rj}g_{rj}^2=U+iV.
\]

用 \(g_{rj}\)（反向边必须共轭）可得精确式

\[
 E_r(h)=36-2\operatorname{Re}(\overline{a(h)}C_r),\qquad
 C_r=18-(L_2\mathbf1)_r.
\]

程序以显式 `Sym²` 三维向量逐边求范数，独立比较上式及 \(E_{\rm full}-E_{\rm rest}\)；再用既有距离重建程序比较两输入的全部 361 个荷二矩阵元。在实际高度上，还逐元比较原 `laplacian(2,height,phases)`，保留其原软化。误差比较阈值为 \(10^{-40}\)，精确恒等式的证明来自酉性和最高权公式，不由有限近零检查代替。

全部 12 类能量可紧凑写成下表；JSON 逐类保留 \(h,a,J,E_r\)，任意地址接受表由这张表和源码中的两支置换唯一重建。

| \(a(h)\) | 类数 | \(E_r(h)\) |
| --- | --- | --- |
| 1 | 1 | \(36-2U\) |
| \(-1/3\) | 3 | \(36+2U/3\) |
| \(-1/2\pm i\sqrt3/2\) | 每号 1 | \(36+U\mp\sqrt3 V\) |
| \(1/6\pm i/(2\sqrt3)\) | 每号 3 | \(36-U/3\mp V/\sqrt3\) |

固定 \(r\) 的坐标反射将同弦长的边相位成共轭对，因此

\[
 C_r(t,s)=c_0+c_{724}e^{-2it}+c_{804}e^{-2is},
\quad (c_0,c_{724},c_{804})\approx
 (13.99118662526581,1.98671096345515,1.98994343180390).
\]

系数的精确定义为对应入射边静态 \(g_{rj}^2\) 的有限和；共轭成对后为实代数数（事实上平方相位实部为有理数）。JSON 给出严格包围，后两系数均严格为正，故此为真实源钟响应。全部 \(\delta\)-依赖只在 \(E_{\rm rest}\)，**等 \(t,s\) 时归一场核不直接感知软辐边亏损**。实际输入改变的是两只高度锁定钟。

## 接受率与预声明联合响应

对每个原生地址，新增场等概率提议 \(g_ah\) 与 \(g_a^{-1}h\)，用完整 \(\Delta E=\Delta E_r\) 的
\(\alpha=\min(1,e^{-\epsilon\Delta E})\) 接受，拒绝时只保留场态；原生 \(q\) 仍按其原地址前进。记此核为 \(M_{X,a}\)。正反提议重合时仍按原有两支相加。执行中重建每输入、每 epsilon 的 768 个场行、1,536 个提议分支，逐行检查随机性、逆地址相等性、Gibbs 平衡以及独立 24 态推前控制。

固定 \(q_\star=(3+4j)/5\)，精确乘法确认：

| 地址 | \(L,R\) | 原生后继 | \(u,\tau\) |
| --- | --- | --- | --- |
| 4290 | \((1+i+j+k)/2,(1-i+j+k)/2\) | \((7-i+7j+k)/10\) | \(49/50,\log(50/49)\) |
| 462 | 两者均为 \((1+i+j-k)/2\) | \((3+4i)/5\) | \(9/25,\log(25/9)\) |

条件族固定 \(X,\lambda,q_0=q_\star\)、场初态为物理 \(v_+\)（\([h_0]=[1]\)）、下一原生地址属于 \(\{4290,462\}\)。当 \(X\) 为已认证的第 8359 枚支持点、\(\lambda\) 为完整 \(p_\lambda\) 的谱支持值时，壳律与谱律在这些固定值上有正质量，\(\eta\) 在 \(q_\star\) 上有正质量，场制备在 \([1]\) 上有正质量，两个地址均合法且原权严格为正，故该联合条件事件有正概率。同一条件响应公式作为固定输入下的核恒等式保留；零钟、零亏损输入是制备外的代数控制，不属于这个正概率结论，任意其他 \(X\) 的源律支持身份须另行核查。读数是固定投影泄漏
\(J(h)=1-|a(h)|^2\)。462 的两支都固定 \(h=1\)，读数为零。4290 的两支为
\(b=(1+i+j-k)/2\)、\(c=(1-i+j-k)/2\)，两者 \(J=8/9\)。在固定三个荷权上，\(b\) 的概率为 \((1/9,4/9,4/9)\)；两分量基本表示重叠模方为 \(1/3,2/3\)，取对称平方即得此数。极点—内点边的能量变化为 \(5/3\)，只是一条边的见证。

全部 18 条边给出
\(\Delta E_b=5U/3-V/\sqrt3\)、\(\Delta E_c=5U/3+V/\sqrt3\)。下列小数为展示性舍入，认证包围保存在 JSON：

| 输入，\(\epsilon=1/540\) | \(\Delta E_b\) | \(\Delta E_c\) | \(\alpha_b\) | \(\alpha_c\) | \(R_X\) |
| --- | --- | --- | --- | --- | --- |
| 零钟、零亏损边界 | 29.94640170087477 | 29.94640170087477 | .94605336582323 | .94605336582323 | .8409363251762042 |
| 实际 8359 源输入 | 30.16505877016452 | 29.53682928793599 | .94567036696983 | .94677118867776 | .8410851358433750 |

两支实际减边界的能差分别被包围在
\(0.2186570692897527630946589748\pm4.42\times10^{-29}\) 与
\(-0.4095724129387793716052353374\pm4.50\times10^{-29}\)。相应
\(R_X=(4/9)(\alpha_b+\alpha_c)>0\)，这证明完整接受核的源钟敏感性；不能从单边 \(5/3\) 直接推此结论。在 \(\epsilon=0\) 控制，两输入均精确 \(R_X=8/9\)，源能量差仍在，接受率控制消掉其响应。

原地址条件比为 \(r_z\)，共同 \(D_O(z)\) 约去，故开篇 \(F_X\) 公式成立。保持原任意严格正有限 \(w\) 时，

\[
 \frac{dF_X}{dz}=\frac{R_Xr_z\log(49/18)}{(1+r_z)^2}>0.
\]

这是一项地址与持久标记相关的响应。一个固定、对地址与标记均盲的独立场采样核不能给出该整族条件响应。有限数据仍可能由另行拟合的模型匹配，不声称物理上的唯一解释。数值稀疏检查另明确选取源允许族中的 \(w\equiv1\) 成员和原生 \(z=\gamma_1\)：实际 8359 输入得 \(F_X\approx.8410845369983313\)，导数约 \(5.9971206783\times10^{-7}\)；边界得 \(.8409357264371123\)。这些不是把未指定源 \(w\) 偷换为 1；任意 \(w\) 的结果仍是上述符号公式，也没有计算 \(\sum_\lambda p_\lambda F_X(\kappa\lambda)\) 的截断替身。

## 原律联合平衡与记忆

源任一完整轨道内，合法重叠直方图在 \(G\) 共轭下不变，行和
\(D_O(z)=\sum_a w(u_a)e^{-z\tau_a}>0\) 恒定。逆地址保留 \(u,\tau\)，\(\eta\) 在轨道内等点质量，故源地址详细平衡成立。该推导对任意严格正有限 \(w\) 及有限 \(z\) 成立，不依赖所列数值成员。

场核的对称提议 \(Q_a(h,h')=Q_a(h',h)=Q_{a^{-1}}(h,h')\) 给出

\[
 m_X(h)Q_a(h,h')\min(1,e^{-\epsilon(E(h')-E(h))})
 =\frac{Q_a(h,h')}{\sum_k e^{-\epsilon E(k)}}
 \min(e^{-\epsilon E(h)},e^{-\epsilon E(h')}).
\]

右式对 \(h,h'\) 对称，且 \(M_a=M_{a^{-1}}\)。将其与源地址平衡相乘，得到

\[
 (A_{X,\lambda}f)(q,h)=\sum_{a\ {
m legal}}K_{\kappa\lambda}(q,a)
       \sum_{h'}M_{X,a}(h,h')f(g_aq,h')
\]

在 \(\eta(q)m_X(h)\) 上的逐地址详细平衡。因行和为一，\(A\) 是自伴 Markov 压缩。对 \(f(q,h)=f_0(q)\)，有 \(Af=P_\lambda f_0\)，逐次条件化还保留整个带地址、时长、持久标签的原生路径边缘律。场拒绝不能反过来拒绝原生指令。对条件场归一化求和则严格恢复 \(\nu\)，不在壳制备中插入 \(B_X\) 或额外行列式权。

固定源输入 \(X\)，记 \(I_Xf(q,h)=f(q)\)、
\(I_X^*G(q)=\sum_hm_X(h)G(q,h)\)，则 \(AI_X=I_XP_s\)。
自伴性给 \(I_X^*A=P_sI_X^*\)，故原生子空间是 reducing 子空间。
取同一固定读数 \(F=\Phi J\)，令
\[
 a_X=\mathbb E_{m_X}J,\qquad G_X=\Phi(J-a_X),\qquad
 F=I_X(a_X\Phi)+G_X,\quad I_X^*G_X=0 .
\]
所有 \(n\ge0\) 严格满足
\[
 \langle F,A_{X,s}^{2n}F\rangle
 =a_X^2\langle\Phi,P_s^{2n}\Phi\rangle+\|A_{X,s}^nG_X\|^2.
\]
这里的范数始终用同一 \(\eta m_X\)；无交叉项来自正交 reducing 分解。
将同一持久 \(\lambda,X\) 混合，即得
\[
 C_F(n)=\left(\int a_X^2\,\nu(dX)\right)C_\Phi(n)
       +\int\nu(dX)\sum_\lambda p_\lambda\|A_{X,\kappa\lambda}^nG_X\|^2 .
\]
这正是非负偶历元补项，不是用 \((\int a_X\,d\nu)^2\) 代替平方的期望。
十二类中九类的 \(J=8/9\)，三类为零，所以
\(\mathbb E_{m_X}J^2=(8/9)a_X\)，并在每个完整轨道上中心化 \(F\)。
令 \(r_0=e^{-2/15}\)。完整入射能量界和固定 epsilon 给
\[
 m_X(h)\ge r_0/12,\quad \alpha_X(h,h')\ge r_0,\quad
 a_X\ge(2/3)r_0>0,\quad
 N_F:=\|F\|^2=\int\mathbb E_{m_X}J^2\,d\nu\le64/81.
\]
因此 \(C_F(n)\ge(\int a_X^2d\nu)C_\Phi(n)\ge(4/9)r_0^2C_\Phi(n)\)。
共同 \(E_{\rm rest}\) 因子只在条件 \(m_X\) 的分子分母及接受比中约去；
场自身的归一量、\(\eta,p,\nu\) 的归一量均保留，混合后仍严格恢复原 \(X\) 边缘。

### 三周期谱下界与全有理支持

只知道个别场核的谱下界还不足以推出联合下界。实际每个地址有
\(L^3=R^3=-1\)，所以 \(g_a^3=I\) 在带号 \(q\) 及场上均成立。
非平凡原生周期长为三，固定点的 \(u=1\) 被严格守卫剔除。
正交性使三条周期边与两种逆地址的重叠相等，故要么全合法，要么全不合法。
复算检查全部 256 个矩阵列及两有限轨道全部 12,096 条合法周期记录。

场置换也仅有固定点或三周期。在三周期上把正的未归一质量排成 \(x\le y\le z\)，
等概率正反提议的 Metropolis 核为
\[
 M=\begin{pmatrix}
 0&1/2&1/2\\
 x/(2y)&(y-x)/(2y)&1/2\\
 x/(2z)&y/(2z)&1-(x+y)/(2z)
 \end{pmatrix}.
\]
对实值 \(v_1,v_2,v_3\)，精确恒等式
\[
 \langle v,(M+\tfrac12I)v\rangle_{\mathrm{diag}(x,y,z)}
 =\frac x2(v_1+v_2+v_3)^2
 +(y-x)(v_2^2+v_2v_3+v_3^2)
 +\frac32(z-y)v_3^2\ge0
\]
给 \(M\ge-I/2\)，固定点则 \(M=I\)。归一质量只除以正数，不改此界。
每个合法原生三周期上的逆地址对算子恰为
\((S+S^{-1})/2\otimes M_a\)，第一因子谱为 \(1,-1/2,-1/2\)，
第二因子谱在 \([-1/2,1]\)，张量积仍 \(\ge-I/2\)。
其真实系数 \(2w(u)u^s/D_O(s)\) 沿该周期恒定、与场无关；
在所有逆对和周期上求和后，每个状态的系数和严格为一，因而
\[
 -I/2\le A_{X,s}\le I.
\]
这一步使用真实原生周期与 Gibbs 平衡，不是由场核下界直接类推。

全局联合连通性另需源的生成结论。任一合法字母 \(g\) 可通过两次原生 \(g^{-1}\)、
场支 \(g^{-1},g\) 实现 \((q,h)\to(gq,h)\)；
三次原生 \(g\)、场支 \(g,g,g^{-1}\) 则实现 \((q,h)\to(q,gh)\)。
中间原生边的重叠均相同，场接受率对有限能量严格正。
这两个身份在全部地址、全部十二类上精确检查，不把原生运动也拒绝。
因此可先保持 \(h\) 沿原生强边图移动，再保持 \(q\) 用其合法强字母生成场轨道。

所用源定理对 Hurwitz 正规化子外的种子断言：同一 \(q\) 上 \(u>1/2\) 的地址生成整个双侧 \(G\)。
其实际假设在此成立：原生左右因子是正实部半单位、完整 64 地址及其重数均保留。
源证明在至少六个左因子上分别取得两个不同右 \(H/Q_8\) 标记，左右投影均满，
并排除任何匹配三阶商的真子直积。\(G\) 对 \(H/\{\pm1\}\) 传递。
正规化子的单位四元数是二元八面体群
\[
 H\ \cup\ \{(\pm e_i\pm e_j)/\sqrt2:i<j\}.
\]
这由共轭保持四条无向立方体对角线、因而为八面体旋转得到；其另外 24 个提升都有非零的无理坐标。
有理单位准备的正规化子成员故恰为 \(H\)。
余下 Hurwitz 例外的 \(u=1/2\) 联合图，复算以同一接受分支检查全部 \(24\cdot12=288\) 态连通。
这覆盖每个有理轨道；没有把 Pell 有限连通性当成全轨道定理。

对 \(w=1\)，阈值图上单个接受支的平稳电导至少为
\(r_0^2\,2^{-s}/(128N)\)，\(N=12|O|\le3456\)。
树路径 Cauchy 不等式给出保守但有效的一致界
\[
 \operatorname{gap}A_{X,s}\ge c_J2^{-s},\qquad
 c_J=\frac{r_0^2}{64\cdot3456\cdot3455}
     =\frac{e^{-4/15}}{764190720}.
\]
于是对所有 \(n\ge1,R>0\)
\[
 0\le C_F(n)\le N_F\{4^{-n}+\exp[-2c_Jn e^{-a_*R}]+T(R)\}.
\]
使用前面的同一尾截点，得到
\[
 \eta_P\frac{529}{729}K_pa_P\int a_X^2d\nu
 \le\liminf\frac{C_F(n)}{L_n}
 \le\limsup\frac{C_F(n)}{L_n}
 \le N_FK_p\kappa\log2 .
\]
这给原律 \(w=1\) 的联合 \(\Theta(L_n)\)。
统一轨道权比 \(R_*<\infty\) 时 \(c_J\) 换成 \(c_J/R_*\)，同样适用。
没有统一权比时，正支持仍给每个有限条件链的收敛，有界收敛及 reducing 下界只保证全源零极限与正 Pell 下边界。

还有一个不需全局场连通性的独立较弱上界。令 \(T_s=A_{X,s}^2\)，
\(Q_q\) 在每个固定 \(h\) 上平均完整原生轨道。
上述两次逆地址的返回支接受率乘积严格为
\[
 \alpha(h,g^{-1}h)\alpha(g^{-1}h,h)
 =e^{-\epsilon|E_r(g^{-1}h)-E_r(h)|}\ge r_0.
\]
每条 \(u\ge1/2\) 树边因此在 \(T_s\) 中有 \(q\)-运动而 \(h\) 不动的概率
至少 \(r_0\,2^{-2s}/(4\cdot64^2)\)。
逐 \(h\) 树比较给
\[
 \langle v,(I-T_s)v\rangle
 \ge c_2\,2^{-2s}\|(I-Q_q)v\|^2,\qquad
 c_2=\frac{r_0}{8192\cdot288\cdot287}
     =\frac{e^{-2/15}}{677117952}.
\]
因为 \(Q_qF=0\)，变分逆二次型给
\(\langle F,(I-T_s)^{-1}F\rangle\le c_2^{-1}2^{2s}\|F\|^2\)，
逆只在核的正交补上取。再用 \((1-t)t^n\le1/(n+1)\) 于 \(0\le t\le1\)，得条件相关
\(\le\min(1,c_2^{-1}2^{2s}/(n+1))\|F\|^2\)。
在 \((\log n-2\log\log n)/(2a_*)\) 分割完整 \(p\)，独立得到
\(\limsup C_F/L_n\le2N_FK_p\kappa\log2\)。
这是一项针对固定 \(F\) 的形式比较，没有据此声称任意读数都有同一个联合谱隙。

### Pell 加权联合首项

在 \(U=17/18\) 的接受支图上精确有 48 个 Cartesian 分量
\(C=C_r\times D\)，\(|C_r|=12,|D|=6\)，每分量 72 态。
每个 \(C_r\) 上是两个互补的六类 \(D\)；24 个不同六类集合各出现两次。
全部 13,824 条可能的 \(U\) 拒绝边也留在这些接受支分量内。
加入下一层 \(B=8/9\) 接受边即连通全部 3,456 态。
有限 Gibbs 能量下接受支严格正，故这个支持证书对所有源 \(X\) 与原 epsilon 成立；
不以数值接近零的接受率删边。JSON 以原十二类索引保存全部 48 个分量的根、六类集合与原生均值。

用真实的 \(\pi_X(q,h)=m_X(h)/288\)，所需慢投影是
\[
 K_X=\sum_C\frac{\left(\sum_{(q,h)\in C}\pi_X(q,h)\Phi(q)J(h)\right)^2}
                        {\pi_X(C)}.
\]
每个分母严格正。若 \(M_X(D)=\sum_Dm_X\)、\(A_X(D)=\sum_Dm_XJ\)，则也可写
\[
 K_X=\frac{529/729}{24}\sum_{\text{48 分量 }(r,D)}
          \frac{A_X(D)^2}{M_X(D)}
 \ge\frac{529}{729}a_X^2>0.
\]
每个互补对用 Cauchy 不等式即可得到下界；没有把 \(\pi_X(C)\) 当成均匀 \(1/48\)。
仅在 \(\epsilon=0\)，精确有
\[
 K_0=\frac{59248}{177147}=\frac{529}{729}\frac{112}{243},\quad
 K_{0,\rm native}=\frac{2116}{6561},\quad
 K_0-K_{0,\rm native}=\frac{2116}{177147}>0.
\]
固定原 \(\epsilon=1/540\) 时，两注册输入的认证条件值如下（展示值舍入，完整包围在 JSON）：

| 固定输入 | \(a_X\) | \(K_X\) | \((529/729)a_X^2\) |
| --- | --- | --- | --- |
| 零钟代数边界 | 0.6665005336263739590109486806 | 0.3343203999118378992673318327 | 0.3223510926481805463976384287 |
| 实际 8359 支持点 | 0.6665014531783594268762414239 | 0.3343211523044543540235865909 | 0.3223519821262133088380081735 |

各值的包围半径小于 \(5\times10^{-29}\)。前者是制备外的边界控制，后者是该源律的一个条件点，
两者都不是 \(\nu\) 期望。
最大重叠极限核的特征值一空间恰为这 48 个分量常数。
在其中心慢空间上，\(B\)-地址的加权 Laplacian 因连通而严格正；
完整归一核的慢缺口因此为正的 \((B/U)^s\) 阶，其他谱由上述三周期界远离 \(-1\)，并由有限连通分量远离 1。
所有 \(m_X\) 与接受率在统一正紧集内，故比较和谱簇收敛对 \(X\) 一致。
用同一 \(R_\pm\) 与完整尾夹逼，并保留同一 \(\nu\)，得到
\[
 C_F^{P}(n)\sim K_p\kappa\log(17/16)
            \left(\int K_X\,\nu(dX)\right)L_n.
\]
任意固定正有限轨道权 \(w\) 也保有此 Pell 条件结果。
在完整 \(\eta\) 中，这个 Pell 贡献再乘实际正质量 \(\eta_P\)；
其他轨道仍全部保留。全局联合精确首系数以及 \(\int K_Xd\nu\) 的数值尚未求出。

## 两指令历元的注册反射切口

定义 \(C_s(q)=1_{S(q)=s}\) 于原 96 态集合 \(M\)，在其余完整原生载体上取 \(1/8\)。这是明示的新增随机扇区附着选择。288 态分量内每扇区质量为 \((12+192/8)/288=1/8\)；其他轨道完全在 \(M\) 外，故完整源 \(\eta\) 也给每扇区 \(1/8\)。这没有刷新原生符号或谱标记。

只在两指令历元观察 \(W_j=(q_{2j},[h_{2j}])\)，中间的真实 \((q_1,h_1)\) 处附着一次原归一化 Regge 律
\(R_s(dY)=e^{-S_s(Y)}dY/Z_s\)。其子算子为

\[
 T_s=A D_{C_s}A,\quad \sum_sT_s=A^2,\quad
 \langle g,T_sg\rangle=\|\sqrt{C_s}Ag\|^2\ge0.
\]

有限 replay 对两分量和两输入、两个 epsilon 实际做 48 次稀疏向量传递；
其中 32 次检查原生投影、\(\langle f,A^2f\rangle=\|Af\|^2\)、八个扇区范数之和及一个显式 \(AD_CA\) 配对，
16 次检查固定 \(F\) 的 reducing 分解、场均值为零的补空间和偶配对范数身份。
最大向量仅 3,456 项，没有形成稠密 \(A\) 或 \(A^2\)。这些是有限探针检查；上面的代数平衡与因式分解才是任意参数证明。

设源 Regge 两半带有既有的共同缝 \(b_R\)、反射匹配权 \(w_{s,+}\)。对所声明的正历元未来及正 Regge 半带的有界柱函数，联合配对为

\[
 \int\nu(dX)\sum_\lambda p_\lambda
 \sum_{q,[h],s}\frac{\eta(q)m_X([h])C_s(q)}{Z_s}
 \int db_R\left|\int du\,w_{s,+}(b_R,u)
 \mathbb E[F\mid X,\lambda,(q_1,[h_1])=(q,[h]),b_R,u]\right|^2\ge0.
\]

条件过去与反射未来相同来自详细平衡；两 Regge 半带相同来自源假设。每个 \(Z_s\) 均保留为符号，不能假设相等，也不能使用未归一化扇区权而改动原生边缘。完整 \(p\) 的可和性与有界柱函数允许求和，未作谱截断。这里是**一个注册切口**：未证明多个 Regge 几何之间的 sewing，也没有从静态壳推得该共同几何缝、物理原始时间、raw-time 反射正性或 Lorentzian 场重构。原文区分的历元、component stationary 与 Palm 准备仍须各守其合同。

## 原标量物质边界及开放条件

在固定可约提升中，定义 \((E_+f)_i=\rho_2(G_i)v_+f_i\)。每边最高权作用为 \(g_{ij}^2\)，所以严格有 \(\widehat L E_+=E_+L_2\)；用同一固定三个荷权基可得静态图算子
\(\widehat L\simeq L_2\oplus L_0\oplus L_{-2}\)。相同权和边界下才可作矩形手征边界比较。对正调节量 \(m\)，静态控制恒等式为
\(\det(m+\widehat L)=\det(m+L_2)^2\det(m+L_0)\)，不是新增场的配分函数或原单个 \(d^c\) 行列式。多项式质量比较仍须用源每通道的 \(c=\operatorname{tr}L_0/18\)，不能用扩大后迹重设中心。

原 \(d^c\) 是 \(\mathbb C^{19}\) 的标量荷二通道，物理表示 \((\bar3,1)_{Y=1/3}\)，弱作用平凡，GUT 归一指数为 \((1/5,0,1/2)\)。转移 \(1\to b\) 相对冻结投影泄漏 \(8/9\)，该原标量子空间在新增活动下不封闭。新增场是三维复表示内、一个站上的有限单位向量轨道，其余 18 个场被钉住；既非弱双重态重命名，也非无约束 spin-1 场论。经典正 Markov 权不产生 Weyl/Dirac 数目、费米子负号或标准模型多重态。

原质量、手征、行列式及 gauge/Higgs/vacuum 读数继续是同一 \(X\) 上的原函数，在原 \(\nu\) 下的可积期望也保持。原三窗认证检验的是源律支持身份，新增场的能量与归一化不进入原物理读数。没有场对原 \(K_z\) 的反馈、没有壳钟演化、没有从源作用选择 \(\epsilon\) 的物理机制。导入 RH 只提供实际临界线零点的身份；Metropolis 平衡、商态算术及反射因式分解没有新 RH 步骤。共同动力学的物理选择仍是开放条件。

## 原 C19/B2 的算子三角与量子反馈

本节给原内部振幅一个不同的量子仪器；上述“没有反馈”、reducing 分解、谱隙、
\(\Theta(L_n)\) 及 Regge 切口属于前述辅助过程 \(A\)，没有自动转移到这里的新过程。
新构造不把受限 spin-1 当作原物质，仍使用原 \(\mathbb C^{19}\)、
\(H=L_2(X)\)、原矩形 \(B_2\) 与共同 \(c\)。

本节源固定为 books fcacc3dc26336f5534550a19960da3138fb361a1、
main 82678c5e0b2e1eb033bd90471e45b5191073110d、
experiments 13848163b3236fe2d094433208c37e4797ea1726。
重新核对 books 的 ch01、ch07、完整 7.2.1 原边界合同、ch07-s03、
actual-body 附录、H.2.1 及 ch03-s04，和实验的 laplacian、boundary_sites、
high_squares 及原几何定义。canonical ch07-s02-lattice-weyl-and-taste-matching.md
的 SHA-256 是 630cb255320e565678dd64e3cecdb2af7701a9a3b2bc4726725f94fb65b19fe1。
该章还讨论别的动能加权边界模型；这里严格采用已存在程序的未额外加权
\(B_2=R_TL_2\)，不移植那些模型的质量隙或色制备结果。
所有读取来自拥有仓库的固定 Git 对象，关闭 lazy fetch；未修改输入提交。

### 源边、全地址绑定与制备

原行 \(i\)、列 \(j\) 的元素为 \(-w_{ij}t_{ij}\)，\(t_{ij}=g_{ij}^2\)。令
\[
 P_{ij}=\tfrac12(e_i-\overline{t_{ij}}e_j)(e_i-\overline{t_{ij}}e_j)^*,
 \qquad V_{ij}=I+(\omega-1)P_{ij},\quad \omega=(-1+i\sqrt3)/2 .
\]
直接乘法得 \(P=P^*=P^2\)、\(V^*V=I\)、\(V^3=I\)。
保持原 \(g\) 的方向、钟及 \(d^2=200\) 负号；负号只在当前荷二平方中消掉。
有 \(H=2\sum w_{ij}P_{ij}\) 及
\(\langle f,Hf\rangle=\sum w_{ij}|f_i-t_{ij}f_j|^2\)。
因 \(0<w_{ij}\le1\)、度至多 18，\(0\le H\le36I\)。
十八个入射项每项至多四，故 \(0\le E_r(h)\le72\)；
共同 \(E_{\rm rest}\) 只在归一 \(m_X\) 中约去。

选定 \(\rho_X=e^{-H/540}/\operatorname{tr}e^{-H/540}\)。
地址 4290 的 \(V\) 选为 \(V_{p,r}\)，地址 3 的 \(V\) 为 \(V_{r,y}\)，
\(p=14,r=6,y=7\)。逆地址 \(30030/a\) 使用 \(V_a^*\)。
其余三十个无序逆对以较小标签为正向，均使用 \(V_{p,r}\)。
JSON 保存全部 32 个定向逆对。这是固定于 \(X,a\) 的 **MODEL 绑定**，
不随 \(q,h,o\) 或历元改变；没有声称 64 地址覆盖 135 条不同源边。
原 \(g_aq=Lq\bar R\) 和 \(h\mapsto[g_ah]\) 仍按原符号使用。
全准备为
\[
 \nu_{H,\beta}(dX)\,p_{\rm occ}(o)\,\eta(q)\,m_X(h)\rho_X .
\]
shell 截点 \(H\) 与算子 \(H=L_2\) 由上下文区分；\(\beta\) 与 \(1/540\) 不同。
完整 \(\nu,p_{\rm occ},\eta,m\) 的归一化、带号出现、重数及所有有理轨道均保留；
\(X,o\) 持久且不同。\(\rho\)、绑定、仪器及重置都是新 MODEL 输入，不由 RH 选择。

### 可复用的非对易算子三角引理

**Operator-triangle lemma.** Let positive definite matrices \(M_0,M_1,M_2\)
share one enclosure \(\ell I\le M_j\le uI\), \(\ell>0\), \(R=u/\ell<2\).
Then \(C_\pm=(M_0+M_{1,2}-M_{2,1})/2\) are positive definite,
\(C_++C_-=M_0\), and the ordered filters \(\sqrt{C_\pm}M_0^{-1/2}\)
give a normalized two-outcome Kraus family after left multiplication by unitaries.
Without any commutativity assumption,
\[
 \left\|\sqrt{C_\pm}M_0^{-1/2}-I/\sqrt2\right\|
 \le\frac{R-1}{\sqrt2(1+\sqrt{2-R})}
 =\frac{1-\sqrt{2-R}}{\sqrt2}.
\]
证明：Loewner 界给 \((2\ell-u)I/2\le C_\pm\le(2u-\ell)I/2\)。
记 \(S=\sqrt{C_\pm}\)、\(T=\sqrt{M_0/2}\)、\(D=C_\pm-M_0/2\)，严格按次序有
\[
 S(S-T)+(S-T)T=D,\qquad
 S-T=\int_0^\infty e^{-tS}D e^{-tT}\,dt .
\]
因 \(\|D\|\le(u-\ell)/2\)，积分范数至多
\((u-\ell)/[2(\sqrt{(2\ell-u)/2}+\sqrt{\ell/2})]\)。
再从**右边**乘 \(M_0^{-1/2}\)，范数至多 \(\ell^{-1/2}\)，即得引理。
没有交换非对易平方根。

对固定逆对的正向 \(a\)，设
\[
 M_j=m_X(g_a^jh)V^{-j}\rho_XV^j,\quad j=0,1,2,\qquad
 A_+=V\sqrt{C_+}M_0^{-1/2},\quad A_-=V^*\sqrt{C_-}M_0^{-1/2}.
\]
取 \(\ell=m_{\min}\lambda_{\min}(\rho)\)、\(u=m_{\max}\lambda_{\max}(\rho)\)；
共同归一量不能分开粗估。源界给
\[
 R\le e^{(72+36)/540}=e^{1/5}<11/9,\qquad C_\pm>7\ell I/18 .
\]
严格界由精确交错级数
\(\log(11/9)>\sum_{k=1}^4(-1)^{k+1}(2/9)^k/k=1316/6561>1/5\) 认证。
故 \(\sum_\pm A_\pm^*A_\pm=I\)。
每支 \(\sigma\mapsto A_\pm\sigma A_\pm^*\) 是固定线性 CP 映射，
任意辅助维数的放大仍是共轭正映射；总和 TP。观察结果后才按迹归一条件态。
先以概率 \(2K_z(q,a)\) 选合法无序逆对，再读仪器结果并执行对应的实际地址及 \(h\) 更新，
得到单一归一律。这不是由纯向量采样核推断 CP。

### 平稳量子块、Petz 逆与较小比较器

置 \(N_h=m_X(h)\rho_X\)。因 \(g_a^3=I\) 及平方根的酉协变，
\[
 C_-(g_ah)=V C_+(h)V^*,\quad
 A_+(h)N_hA_+(h)^*=C_-(g_ah),\quad
 A_-(g_ah)=N_h^{1/2}A_+(h)^*N_{g_ah}^{-1/2}.
\]
另一个入流为目标处的 \(C_+\)，两者相加为 \(N_{g_ah}\)。
每对的 \(K\) 沿真实三周期恒定，\(\eta\) 在轨道内等点质量，故逐对成立；
加上全部逆对及未变的 \(\nu,p_{\rm occ}\) 混合，严格保有上述平稳块。
非负迹和由 Tonelli 交换。固定点 \(h\) 亦成立，合法带号 \(q\) 周期仍长三。

最后一式是参考态的逐支 **Petz reversal**。
含 \(\sqrt{2K}\) 的完整块仪器，其 Heisenberg 算子在
\[
 \langle F,G\rangle_{\Omega,\mathrm{KMS}}
 =\sum_{q,h}\operatorname{tr}
 (\Omega_{q,h}^{1/2}F_{q,h}^*\Omega_{q,h}^{1/2}G_{q,h}),
 \quad\Omega_{q,h}=\eta(q)m_X(h)\rho_X
\]
下自伴：交换正反支并用上式及迹的循环性即可验证；完整律再积分 \(\nu p_{\rm occ}\)。
这是 symmetric KMS/Petz 平衡，没有断言 GNS 内积
\(\sum\operatorname{tr}(\Omega F^*G)\) 对称、modular covariance、可逆测量或物理时间反演。
main 固定版的 FiniteStateChannel、finite_kraus_quantum_channel
及 completed_reference_petz_channel 提供先前接口；没有编译新的精确应用。

更小的比较器是
\[
 r_+=(m_0+m_1-m_2)/(2m_0),\quad r_-=(m_0+m_2-m_1)/(2m_0),
 \qquad J_\pm=\sqrt{r_\pm}V^{\pm1}.
\]
因 \(m_{\max}/m_{\min}\le e^{2/15}<2\)，两率正且和为一，
\(m_0r_+(h)=m_1r_-(g_ah)\)，故其平稳块是 \(m_X(h)I_{19}/19\)。
它已能响应振幅，其效果是标量，不能产生量子态到地址的反馈。
采用算子版本的额外理由是指定 Gibbs 平衡及非标量反馈，
不声称它对振幅响应本身必要。比较器只作书面比较，没有新增仿真。

### 实际 Gibbs 制备的一对条件输出 / One-pair Gibbs outputs

固定任一原源背景 \(X\)，只使用实际准备 \(N_h=m_X(h)\rho_X\)、
带号原生态 \(q_0=1\) 和一个无序逆对 \(\{4290,7\}\)。
以下定义对应 experiments `3caa04c6b714a198de53da763dca0ce12d855a6e` 的
[原场能量、源边与仪器定义](https://github.com/the-omega-institute/trureturing-experiments/blob/3caa04c6b714a198de53da763dca0ce12d855a6e/experiments/ch39-omega-research/replay/ch39-active-native-matter.py)
（`energy_case`、`original_c19_source`、`original_c19_certificate`）及
[原删行与拉普拉斯](https://github.com/the-omega-institute/trureturing-experiments/blob/3caa04c6b714a198de53da763dca0ce12d855a6e/experiments/ch39-omega-research/replay/ch39-three-ray-chiral-boundary.py)
（`boundary_sites`、`laplacian`、`high_squares`）。
本项不改用其他量子输入或增加历史。\(h\) 始终遍历原十二个
\(H_{\rm Hurwitz}/\{\pm1\}\) 场类；它的中心商不商掉原生 \(q\) 的符号。

For every admitted source background \(X\), this result concerns the actual
preparation \(N_h=m_X(h)\rho_X\), signed native state \(q_0=1\), and just the
unordered inverse pair \(\{4290,7\}\). The linked immutable source defines the
field energy, oriented edges, rectangular consumer and ordered instrument.
The twelve field classes retain their original law; the native sign is retained.
No alternative input or additional history is assumed.

为区分算子 \(H=L_2(X)\) 和壳截点，把后者在本项记为 \(H_{\rm cut}\)。
完整准备和各归一量为
\[
 \nu_{H_{\rm cut},\beta}(dX)\,p_{\rm occ}(o)\,\eta(q)\,N_h,
 \qquad \rho=\frac{e^{-H/540}}{Z_\rho},\quad
 Z_\rho=\operatorname{tr}e^{-H/540},
\]
\[
 E_X(h)=E_{\rm rest}(X)+E_r(h),\qquad
 Z_m=\sum_k e^{-E_r(k)/540},\quad
 Z_{\rm class}=e^{-E_{\rm rest}/540}Z_m,\quad
 m_X(h)=\frac{e^{-E_X(h)/540}}{Z_{\rm class}}
       =\frac{e^{-E_r(h)/540}}{Z_m}.
\]
\(E_{\rm rest}\) 只在这个归一比值中约去。原
\(\eta(q)=h(O_q)^{-6}/Z_\eta\) 与壳律的 \(Z_\nu\) 均保留；完整持久出现律为
\[
 p_{\rm occ}(o)=\frac{a_0}{Z_p[a_0^2+(u_0-\gamma_o)^2]},\qquad
 Z_p=\sum_{o\ {\rm signed}}
       \frac{a_0}{a_0^2+(u_0-\gamma_o)^2}.
\]
求和计入所有带号出现及其解析重数，不截断为若干高度。\(X,o\) 持久且不同，
\(\beta\) 不等于这里的 \(1/540\)；\(Z_\nu,Z_\eta,Z_p\) 不设为一。

These are the full source normalizers. Only the common rest-energy factor
cancels from the normalized \(m_X\); the quantum partition \(Z_\rho\) remains.
The shell law, height preparation and complete signed occurrence law keep
\(Z_\nu,Z_\eta,Z_p\), including multiplicities. The persistent shell \(X\) is
distinct from occurrence \(o\), and the shell parameter \(\beta\) is distinct
from the fixed inverse temperature \(1/540\).

令 \(g=g_{4290}\)、\(P=P_{pr}\)、\(V=I+(\omega-1)P\)，其中
\(p=14,r=6\)、\(P=(e_p-e_r)(e_p-e_r)^*/2\)、\(\omega=(-1+i\sqrt3)/2\)。
实际双侧门为 \(gq=Lq\bar R\)，
\(L=(1,1,1,1)/2\)、\(R=(1,-1,1,1)/2\)；\(g^3=I,V^3=I\)。
在全部 64 个地址上，\(u_a(1)=1-d/2\)，\(d\) 是左右三符号的 Hamming 距离。
四个重叠 \(1,1/2,0,-1/2\) 的重数分别为 \(8,24,24,8\)。
严格守卫 \(0<u<1\) 只接受 24 个重叠 \(1/2\) 的地址，故对任意原正有限权
\(w\) 和有限 \(z=\kappa|\gamma_o|\)，
\[
 D_O(z)=24w(1/2)2^{-z},\quad K_z(1,a)=\frac1{24},\quad
 \Pr(\{4290,7\}\mid q_0=1,X,o)=2K_z=\frac1{12}.
\]
正结果是字面地址 4290，负结果是 7，分别给
\[
 q_+=\frac{(1,1,1,-1)}2,\qquad
 q_-=\frac{(1,-1,1,-1)}2,\qquad \tau_+=\tau_-=\log2
 \quad\text{（本式的 \(\tau\) 为原生时长）}.
\]
后文 \(\tau_s\) 表示密度态；时长相同不把它们认作相同状态。

All 64 address slots and their multiplicities enter the strict signed guard.
Exactly 24 survive at \(q_0=1\), so the selected pair has probability \(1/12\)
for every \(X,o\), without changing \(w\) or the occurrence law. Literal 4290
is the positive branch despite \(7<4290\). The two distinct signed successors
above both have native elapsed time \(\log2\). Below, \(\tau_s\) denotes a
density state; equality of these durations does not identify the states or a
laboratory clock.

对初始场类 \(h\) 写 \(m_j=m_X(g^jh)\)，保持源的非对易次序：
\[
 M_j=m_jV^{-j}\rho V^j,\quad
 C_+=\frac{M_0+M_1-M_2}{2},\quad
 C_-=\frac{M_0+M_2-M_1}{2},\quad
 A_+=V\sqrt{C_+}M_0^{-1/2},\quad
 A_-=V^*\sqrt{C_-}M_0^{-1/2}.
\]
这里 \(0\le H\le36I\)、\(0\le E_r\le72\)。同一归一量给出
\[
 \ell=m_{\min}\lambda_{\min}(\rho)>0,\quad
 u=m_{\max}\lambda_{\max}(\rho),\quad
 \frac u\ell\le e^{(72+36)/540}=e^{1/5}<\frac{11}{9},\quad
 C_\pm>\frac{7\ell}{18}I.
\]
所以两分支严格正，且 \(C_++C_-=M_0\) 保证 \(\sum_s A_s^*A_s=I\)。
直接相邻约去 \(M_0^{-1/2}N_hM_0^{-1/2}=I\)，得到
\[
 A_+N_hA_+^*=VC_+(h)V^*,\qquad
 A_-N_hA_-^*=V^*C_-(h)V.
\]
没有交换 \(\rho\) 与任何平方根。记
\[
 b_+(h)=\frac{m_0+m_1-m_2}{2},\quad
 b_-(h)=\frac{m_0+m_2-m_1}{2}.
\]
固定初始 \(h\) 的结果概率为 \(b_s(h)/m_0\)，一般不是 \(1/2\)；
相应量子态为上面未归一块除以 \(b_s(h)\)，场更新为 \(gh\) 或 \(g^{-1}h\)。
结果条件下的初始场后验是 \(2b_s(h)\)。必须先求和未归一块再归一，
不能用原 \(m_X\) 去平均已分别归一的分支态。

The source bounds give the displayed common enclosure and strict positivity
at the actual \(1/540\). Ordered adjacent cancellation gives the two output
blocks without commuting any roots. At fixed initial \(h\), the outcome
probabilities are \(b_s(h)/m_0\), generally unequal to \(1/2\); the normalized
state is its output block divided by \(b_s(h)\). The initial-h posterior given
the outcome is \(2b_s(h)\). One must sum unnormalized blocks before conditioning.
Positivity here follows from this source enclosure, not from a commutator
formula asserted for an arbitrary density matrix.

令 \(k\) 为实际最终场类。只条件于选对、尚未按结果归一的块为
\[
 B_+(k)=VC_+(g^{-1}k)V^*=C_-(k),\qquad
 B_-(k)=V^*C_-(gk)V=C_+(k).
\]
因 \(g\) 置换完整十二类，\(\sum_hm_X(g^jh)=1\)，于是
\(\sum_k\operatorname{tr}B_s(k)=1/2\)。保留最终 \(h\) 的归一联合态为
\[
 \Gamma_s=\bigoplus_k\Theta_s(k),\qquad
 \Theta_+(k)=2C_-(k),\quad \Theta_-(k)=2C_+(k),\quad
 \operatorname{tr}\Gamma_s=1.
\]
此处以下各 \(m_j\) 改在最终类 \(k\) 取值，即 \(m_j=m_X(g^jk)\)。
最终场后验和固定 \((k,s)\) 的量子态分别为
\[
 p_+(k)=m_0+m_2-m_1,\qquad p_-(k)=m_0+m_1-m_2,\qquad
 \frac{\Theta_s(k)}{p_s(k)}.
\]
两后验严格正、各和为一。丢弃原生结果记录后，
\((\Gamma_++\Gamma_-)/2=\bigoplus_km_X(k)\rho\)，
并不表示每个结果都保留原 \(h\) 边缘。
完整源上的 \((q_0=1,\{4290,7\},s,k)\) 未归一量子块是
\[
 \nu_{H_{\rm cut},\beta}(dX)\,p_{\rm occ}(o)\,\eta(\{1\})
 \frac{B_s(k)}{12}.
\]
只条件于 \(q_0=1,X,o\) 时，每个结果概率为 \(1/24\)；恢复全源且不筛选
\(X,o\) 时为 \(\eta(\{1\})/24\)。若还筛选壳事件，须再乘相应 \(\nu\) 质量。
一个隐藏 \(h\) 的结果不重标 \(\nu,p_{\rm occ}\)，因为其迹与 \(X,o\) 无关；
进一步记录 \(k\) 则必须把 \(p_s(k;X)\) 放进 Bayes 归一，通常会重标壳律。

At the actual final field label, the pair-conditioned blocks are
\(B_+=C_-\) and \(B_-=C_+\). Each outcome has probability \(1/2\) only after
the true class-law average. The normalized joint states are \(\Gamma_s\),
with the displayed outcome-dependent h posteriors; each also carries its
separate native record \(q_s\). The full source block includes the pair
factor \(1/12\), \(\eta(\{1\})\), \(\nu\) and \(p_{\rm occ}\).
Each h-hidden outcome has total probability \(\eta(\{1\})/24\), or \(1/24\)
conditional on \(q_0=1,X,o\). It leaves the shell and occurrence priors
unchanged. Further h conditioning uses \(p_s(k;X)\) in Bayes normalization
and can change the shell posterior. Averaging the outcomes recovers the joint
equilibrium only after discarding the native outcome record.

隐藏最终 \(h\) 后，令 \(Y_s=\sum_kB_s(k)\)、\(\tau_s=2Y_s\)。精确有
\[
 Y_+=\frac{\rho+V\rho V^*-V^*\rho V}{2},\qquad
 Y_-=\frac{\rho+V^*\rho V-V\rho V^*}{2},\qquad
 \operatorname{tr}Y_s=\frac12,
\]
\[
 \boxed{\tau_+=\rho-i\sqrt3[\rho,P],\qquad
        \tau_-=\rho+i\sqrt3[\rho,P]},\qquad
 \tau_s>0,\quad \operatorname{tr}\tau_s=1,\quad
 \frac{\tau_++\tau_-}{2}=\rho .
\]
这里 \([\rho,P]=\rho P-P\rho\)。展开 \(V=I+(\omega-1)P\) 时，
两个 \(P\rho P\) 项约去，
\(V\rho V^*-V^*\rho V=-i\sqrt3[\rho,P]\)，固定了正负方向。
这些是实际滤波输出，并非单独的 \(V^{\pm1}\rho V^{\mp1}\)。

Summing the unnormalized blocks over the complete field law gives
\(Y_s\) with trace \(1/2\), hence exactly the boxed states \(\tau_s\).
The expansion of \(V\) fixes the signs; the positivity bound above proves
that these particular source outputs are faithful density states. They are
filtered outputs, and their unread quantum marginal is exactly \(\rho\).

### 能量分块与完整 h pinching / Energy blocks and full h pinching

实际未加钟、未软化的 \(p,r,y\) 三角给出
\[
 t_{pr}=t_{py}=1,\quad t_{ry}=\frac{1633+33i\sqrt3}{1634},\quad
 [P,H]_{p,y}=\frac{t_{ry}-1}{2}
            =\frac{-1+33i\sqrt3}{3268}\ne0.
\]
这是保持荷一负号、方向及荷二平方后的源相位。写
\(H=\sum_\lambda\lambda\Pi_\lambda\)、
\(\rho=\sum_\lambda r_\lambda\Pi_\lambda\)，
\(r_\lambda=e^{-\lambda/540}/Z_\rho\)。不同能量的 \(r_\lambda\) 严格不同，且
\[
 \Pi_\lambda[\rho,P]\Pi_\mu
  =(r_\lambda-r_\mu)\Pi_\lambda P\Pi_\mu,\qquad
 \Pi_\lambda[H,\tau_+]\Pi_\mu
  =-i\sqrt3(\lambda-\mu)(r_\lambda-r_\mu)\Pi_\lambda P\Pi_\mu .
\]
非零源交换子保证至少一个 \(\lambda\ne\mu\) 块非零，负支取相反号，故
\([H,\tau_+]\ne0,[H,\tau_-]\ne0\)。另一方面，整个同能量空间上的
\(\Pi_\lambda[\rho,P]\Pi_\lambda=0\)，不要求谱简单。因此
\[
 \Delta_H(T)=\sum_\lambda\Pi_\lambda T\Pi_\lambda,\qquad
 \Delta_H(\tau_s)=\rho,\qquad
 \operatorname{tr}(f(H)\tau_s)=\operatorname{tr}(f(H)\rho)
\]
对每个定义在有限谱上的 \(f\) 成立。隐藏 \(h\) 的条件态保留全部 H 能量概率，
同时具有非零跨能量相干；这不保证各支的 \(B_2^*B_2\) 强度相同。

The exact oriented source phase gives the nonzero commutator above uniformly
in the admitted background. Strict Gibbs monotonicity makes an off-energy
block of each \([H,\tau_s]\) nonzero. Within any degenerate energy eigenspace
\(\rho\) is scalar, so the entire diagonal block of \([\rho,P]\) vanishes.
Thus the h-hidden states have the Gibbs H-energy distribution and all
\(f(H)\) expectations while carrying inter-energy coherence. This does not
equate the individual branches' original \(B_2^*B_2\) intensities.

保留最终 \(k\) 时，必须在每个实际联合块上使用更细的式子。定义
\[
 D_X=\Delta_H(V\rho V^*)=\Delta_H(V^*\rho V).
\]
两式相等是因为二者之差为 \(-i\sqrt3[\rho,P]\)，其 pinching 为零。
对归一联合态的块 \(\Theta_s(k)\)，其中 \(m_j=m_X(g^jk)\)，精确有
\[
 \boxed{\begin{aligned}
 \Delta_H(\Theta_+(k))&=m_0\rho+(m_2-m_1)D_X,\\
 \Delta_H(\Theta_-(k))&=m_0\rho+(m_1-m_2)D_X.
 \end{aligned}}
\]
相应未按结果归一的 \(B_s(k)\) 的 pinching 是上述各式的一半。
它们一般不能写成初始 \(m_0\rho\)，也不能把完整条件态的 pinching
写成“结果条件的 h 后验乘 \(\rho\)”：在给定 \(k\)，后者精确等价于额外条件
\[
 (m_2-m_1)(D_X-\rho)=0.
\]
对全部 \(k\) 求和，\(\sum_k(m_2-m_1)=0\)，才恢复
\(\sum_k\Delta_H(\Theta_s(k))=\rho\)；对正负结果取平均则逐 \(k\) 恢复
\(m_X(k)\rho\)。不能把这两个平均恒等式代替完整 h 分块。

For the full retained h state the boxed block formulas are essential.
The pinching of \(B_s(k)\) is half the corresponding formula. In general
neither the initial product block nor the outcome-posterior-times-\(\rho\)
expression gives the full pinched state. The latter holds at a given \(k\)
exactly when \((m_2-m_1)(D_X-\rho)=0\). Only summation over h yields
the Gibbs pinched quantum marginal; averaging both outcomes instead restores
the initial joint block at every h.

### 条件能量解释与协变性 / Conditional energy interpretation and covariance

把 \(K_S=E_0H\)、\(E_0>0\) 当作物理能量是额外的 **MODEL 解释**。
图拉普拉斯、Gibbs 形式和原生时长都没有选择这一解释。
对该解释，令 \(W_t=e^{-itK_S/\hbar}\)，合并全部辅助装置、时钟和控制为
\(A\)，生成元为 \(K_A\)。假设装置输入 \(\xi_A\) 与任意系统输入 \(\sigma\)
独立、\([\xi_A,K_A]=0\)，固定酉 \(U\) 严格满足
\([U,K_S\otimes I+I\otimes K_A]=0\)，并且每个保留的选对/结果记录效应
\(F_s\) 满足 \([F_s,K_A]=0\)。定义
\[
 \Phi_s(\sigma)=\operatorname{tr}_A\!\left[
 (I\otimes\sqrt{F_s})U(\sigma\otimes\xi_A)U^*
 (I\otimes\sqrt{F_s})\right].
\]
把 \(W_t\otimes e^{-itK_A/\hbar}\) 依次穿过 \(U\)、\(\xi_A\)、\(F_s\)，
并利用辅助偏迹不变性，得对每个输入和每个实数 \(t\)，
\[
 \Phi_s(W_t\sigma W_t^*)=W_t\Phi_s(\sigma)W_t^*.
\]
实际 \([\rho,H]=0\)，故每个正概率的归一条件输出都必须与 \(H\) 对易，
与上述两个 \(\tau_s\) 矛盾。这只排除同时满足全部所列前提的实现。

Declaring \(K_S=E_0H\) is an additional MODEL interpretation, not a physical
selection by the source. The apparatus, including every clock and control,
is assumed invariant and independent of the input; the fixed unitary strictly
conserves additive total energy; every retained pair/outcome pointer effect
is invariant. Commuting the joint translations through this dilation proves
the displayed covariance for every input and time. It forces each conditional
output from invariant \(\rho\) to commute with H, excluding these \(\tau_s\)
within precisely this premise set. This is a conditional mathematical
exclusion, not a universal physical impossibility or an observed device failure.

保留场类时，可另声明联合生成元
\[
 K_{hS}=E_0\bigoplus_k\bigl(H+E_r(k)I\bigr).
\]
初始 \(\bigoplus_km_X(k)\rho\) 与它对易；标量偏移不改变各块的
\(E_0[H,\Theta_s(k)]\)。若每块都对易，求和后的 \(\tau_s\) 也应对易，矛盾。
因此同样的完整独立性、守恒与记录不变性前提也排除这一联合解释下的实际输出。
前述 symmetric KMS/Petz 平衡是加权伴随/平稳恒等式，并没有给出对所有
\(W_t\) 的交织关系，不能代替这里的时间协变证明。

Under the separately declared block generator \(K_{hS}\), the initial joint
state is invariant. Scalar h offsets leave each within-block commutator equal
to \(E_0[H,\Theta_s(k)]\); invariance of every block would contradict the
noninvariant summed marginal. The same full dilation hypotheses therefore
exclude the joint output too. Symmetric KMS/Petz balance is a weighted
equilibrium identity and does not supply time-translation covariance.

另一个已有算子是原矩形强度
\[
 Q=B_2^*B_2=HE_IH,\qquad B_2=R_IH,\quad
 I=\{0,\ldots,18\}\setminus\{6,7,8\},\quad E_I=R_I^*R_I.
\]
源图上所有极点辐边均有正权且相位一。若 \(f^*Hf=0\)，它们迫使
\(f_i=f_p\)；未加钟的 \(r,y\) 边上 \(t_{ry}\ne1\) 又迫使 \(f_p=0\)，故
\(H>0\)。实际 \(H_{pr}=-1\)、\((E_I)_{pp}=1\)、\((E_I)_{rr}=0\)，于是
\[
 [H,E_I]_{pr}=1,\qquad [H,Q]=H[H,E_I]H\ne0,\qquad [\rho,Q]\ne0.
\]
最后一步也可由 \(\log\rho=-H/540-\log Z_\rho I\) 得到。
若另选与 \(Q\) 成比例的能量，实际输入已不满足“不变输入”前提；
上述矛盾不能照搬，也没有据此证明 Q 能量实现存在。
非不变时钟、指针或控制，相关的初始装置，外加驱动或不同生成元，
都明确改变相应前提，须用其自身的生成元、态、守恒和读出合同判断。

The existing intensity operator Q is distinct from H. Positive pole spokes
and the nontrivial unclocked triangle prove \(H>0\); the retained/deleted rows
then give the displayed nonzero commutators, including \([\rho,Q]\ne0\).
With energy proportional to Q the invariant-input step is unavailable.
This establishes neither a Q-energy realization nor a physical choice of Q.
A noninvariant clock, pointer or control, correlated initial apparatus,
external drive or different generator changes an explicit premise and requires
its own implementation analysis.

### 已知态的关系式构造 / Relational construction for the known state

仍固定实际 \(\rho\) 和 \(K_S=E_0H\)。在同一站点基及其共轭参考基上取
\[
 |\Psi_\rho\rangle=\operatorname{vec}\sqrt\rho
   \in\mathbb C^{19}\otimes\mathbb C^{19},\qquad
 K_R=E_0(36I-H^T).
\]
\(K_R\ge0\)，且
\((K_S\otimes I+I\otimes K_R)|\Psi_\rho\rangle=36E_0|\Psi_\rho\rangle\)，
所以联合密度在此生成元下平稳。令 \(Y_s=\tau_s/2\)，使用两个参考记录效应
\[
 F_s=\bigl(\rho^{-1/2}Y_s\rho^{-1/2}\bigr)^T,
 \qquad F_s\ge0,\quad F_++F_-=I.
\]
同一基上的直接偏迹恒等式为
\[
 \operatorname{tr}_R\!\left[(I\otimes F_s)
             |\Psi_\rho\rangle\langle\Psi_\rho|\right]
   =\sqrt\rho F_s^T\sqrt\rho=Y_s.
\]
等价地可在密度两侧放 \(I\otimes\sqrt{F_s}\)。因此此 POVM 以概率 \(1/2\)
制备实际的隐藏 h 条件态 \(\tau_s\)。但匹配的对称性条件精确给出
\[
 [K_R,F_s]=\frac{E_0}{2}
   \bigl(\rho^{-1/2}[H,\tau_s]\rho^{-1/2}\bigr)^T\ne0.
\]
联合纯化的平稳性没有使记录测量不变。在这个构造中，强制
\([K_R,F_s]=0\) 就只能导出 H 不变的系统块，不能得到实际 \(\tau_s\)。
实现所显示的测量必须明示其非不变参考或控制；初始纯化也已含系统与参考的相关。

The actual known \(\rho\) has the displayed stationary purification with its
matched nonnegative reference Hamiltonian. The two positive effects sum to
the identity and the partial-trace identity steers exactly \(Y_s=\tau_s/2\).
Their commutators with that same reference Hamiltonian are nonzero.
An invariant reference effect in this construction would instead steer an
H-invariant block. The successful mathematical POVM thus uses a noninvariant
readout, and its initial purification already contains system/reference
correlations; it does not satisfy the independent symmetric-apparatus premises.

此构造只实现一个已知输入的两个隐藏 h 输出。它没有规定完整
\(\Theta_s(k)\) 的源 h 更新，没有实现任意未知输入上的原线性 CP 仪器、
顺序原生历史、无代价不变测量或可重复使用的有限物理钟。
原生 \(q,h,o\) 载体到物理生成元、参考态、记录 POVM、组合律和实验室时间单位
仍需实际映射。\(\rho\)、地址绑定、仪器与能量解释均保持 MODEL 身份。
RH 输入在原零点出现认作临界线零点时使用；此有限算子推导没有额外 RH 步骤。
RH 的临界线结论及 Omega 的射线关系都不选择物理能量、耦合或读出。
共同作用及四个物理方向的同时实现仍是开放条件。

This is an ensemble identity for one known input and two h-hidden outputs.
It supplies neither the full final-h update nor the original instrument on
every unknown input, sequential native histories, a free invariant measurement
or a reusable finite physical clock. An actual map must still identify the
native \(q,h,o\) carrier with physical generators, reference states, record
effects, composition and laboratory-time units. The preparation, assignment,
instrument and energy interpretation remain MODEL choices. RH identifies the
source occurrences with critical-line zeros; this finite operator argument
uses no additional RH step. Neither that input nor Omega ray relations selects
physical energy or coupling. The common action and simultaneous four-direction
physical realization remain open. These are written finite-dimensional results,
without an additional formal-verification or physical-realization claim.

### 原矩形消费者的两对响应

边界函数给删行 \(\{6,7,8\}\)，保留其余十六行与全部十九列。
由源相位模长和指定三条软边直接数得
\[
 Q=B_2^*B_2,\quad Q_{pp}=(18-3\delta)^2+12+3(1-\delta)^2
 =339-114\delta+12\delta^2,\quad Q_{rr}=Q_{yy}=16,\quad\|B_2\|\le36 .
\]
中性迹仍为 \(270-6\delta\)，共同 \(c=15-\delta/3\)，
源质量多项式仍为 \(D_q=L_q(L_q-cI)\)。
这里只对原映射的输入取密度扩展 \(I(\sigma)=\operatorname{tr}(B_2\sigma B_2^*)\)；
固定 \(X\) 的 high_squares 谱及原质量、规范和真空函数不变。

在历元零重置仅量子输入为 \(D_p=|p\rangle\langle p|\)，保持其余准备，
记录 \(q_0=1\) 及无序逆对 \(\{4290,7\}\)、\(\{3,10010\}\)，两步均不筛除任何量子结果。
这是 CP 重置 \(\sigma\mapsto\operatorname{tr}(\sigma)D_p\)，Kraus 可取 \(|p\rangle\langle j|\)。
它不是从 Gibbs 纯态轨迹抽出 \(D_p\)，也不以 Lüders 条件化悄悄重加权 \(\nu\)。
Hurwitz 轨道每行有 24 个合法地址，全重叠 \(1/2\)，故每个指定逆对概率为 \(1/12\)，
对任意正有限 \(w\) 与有限持久标记都一样。JSON 逐一保存四条真实带号分支。
两对记录概率为 \(1/144\)，全律中的事件质量为 \(\eta(\{1\})/144>0\)；
第二对选择不重加权第一步结果。

为下述扰动比较，另定义辅助均匀滤波仪器
\(A_s^0=V^s/\sqrt2,\ s\in\{+1,-1\}\)，下称均匀滤波控制。
这里固定 \(\rho_X=e^{-H/540}/\operatorname{tr}e^{-H/540}\)，
源上 \([P_{pr},\rho_X]\ne0\)，故仅令场逆温度 \(\epsilon=0\) 并不能得到这些滤波器。
比较 Stinespring 等距映射时保留相同的初始物理 \(m_X\)（\(\epsilon=1/540\)）；
\(\rho_X\) 仍固定如上，响应的量子输入仍是前述明示重置的 \(D_p\)。
源 \(p-r\) 的 \(t=1\)，\(r-y\) 的真实未加钟相位为
\[
 g_{ry}=-(99+i\sqrt3)/\sqrt{9804},\qquad t_{ry}=(1633+33i\sqrt3)/1634 .
\]
精确 \(\mathbb Q(\sqrt{-3})\) 矩阵运算（其余十六坐标恒等）给未读混合
\[
 D_p\longmapsto\tfrac14D_p+\tfrac34D_r
 \longmapsto\tfrac14D_p+\tfrac3{16}D_r+\tfrac9{16}D_y .
\]
两次均无非对角项，控制强度均为 \(Q_{pp}/4+12\le387/4\)；
这些控制没有被当成物理 epsilon 的实际输出。

引理使每对 Stinespring 等距映射距其控制至多
\[
 s\le1-\sqrt{2-R}<1-\sqrt7/3<71/600 ,
\]
最后一步由 \((529/200)^2<7\) 精确认证。
两次顺序作用（含不同 \(h\) 的分支）距控制至多 \(2s\)：
第二仪器作用在保留第一结果的正交直和上，每块都满足同一界，
再用等距范数一及三角不等式。因选对不重加权，这正是记录事件的条件态。
对 \(\epsilon=1/540\)，均匀于所有源 \(X,h\) 及有限标记，
\[
 \sqrt{I(\sigma_2)}\le\sqrt{387/4}+72s
 <197/20+72(71/600)=1837/100 .
\]
源 \(\delta<(23/25)2^{-20}/(1823/60)<1/100\)，且 \(Q_{pp}\) 在此区间递减，故
\[
 I(D_p)>\frac{844653}{2500},\qquad I(\sigma_2)<\frac{3374569}{10000},\qquad
 I(D_p)-I(\sigma_2)>\frac{4043}{10000}>\frac25 .
\]
严格全源界依赖书面扰动证明及精确算术，不依赖数值扫描或矩阵根近似。
平稳 Gibbs 总平均没有漂移；这是明示干预的条件响应。
将差乘记录指标，在完整准备上的平均仍严格大于
\((\eta(\{1\})/144)(4043/10000)>0\)，未删其他轨道或截断 \(p\)。

### 原矩形核的调和延拓与物理滤波逃逸

这里的零读数扇区严格指 \(K_X=\ker B_2\)，其中
\(B_2=R_IH:\mathbb C^{19}\to\mathbb C^{16}\)、\(H=L_2(X)\)、
\(J=\{6,7,8\}\)、\(I=J^c\)，仍保留全部十九列。它不是原质量多项式
\(D_q=L_q(L_q-cI)\)、\(c=15-\delta/3\) 的最低三个正/轻模空间，
也没有被指定为连续体 Dirac 零模或物理三代。以下给出一个实际物理滤波的
**MODEL 内书面逃逸定理**：对每个原源背景 \(X\)，存在明确的单位向量
\(u_X\in K_X\)，使实际逆对 \(\{4290,7\}\) 的两个未归一分支均满足
\[
 \|B_2A_s(h)u_X\|>\frac85,\qquad s=+1,-1,
\]
对全部十二个场类 \(h\) 一致成立。这里保持滤波器内的原
\(\rho_X=e^{-H/540}/\operatorname{tr}e^{-H/540}\) 和
\(m_X(h)=e^{-E_r(h)/540}/\sum_{h'}e^{-E_r(h')/540}\)；完整能量中的
\(E_{\rm rest}\) 只在后一归一比值中约去。将量子输入改为
\(|u_X\rangle\langle u_X|\) 是明示干预，未证明它可由原 Gibbs 准备或已有历史到达。

本项的源码基线为 experiments `0b0a43a9b431986660bb4a49ccfdafae2fabf6e2`：
[原几何](https://github.com/the-omega-institute/trureturing-experiments/blob/0b0a43a9b431986660bb4a49ccfdafae2fabf6e2/experiments/ch39-omega-research/replay/ch39-arc-relative-determinant.py)、
[原删行与拉普拉斯](https://github.com/the-omega-institute/trureturing-experiments/blob/0b0a43a9b431986660bb4a49ccfdafae2fabf6e2/experiments/ch39-omega-research/replay/ch39-three-ray-chiral-boundary.py)和
[原场能量、绑定与仪器](https://github.com/the-omega-institute/trureturing-experiments/blob/0b0a43a9b431986660bb4a49ccfdafae2fabf6e2/experiments/ch39-omega-research/replay/ch39-active-native-matter.py)。
物理问题的比较基线为 books `d5f09e27c356da264bd546a36c06e42191b8e6fb`
的 [7.2.1](https://github.com/the-omega-institute/trureturing-books/blob/d5f09e27c356da264bd546a36c06e42191b8e6fb/books/omega-unification/zh/ch07-s02-lattice-weyl-and-taste-matching.md)及
[第十五章四问](https://github.com/the-omega-institute/trureturing-books/blob/d5f09e27c356da264bd546a36c06e42191b8e6fb/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md)。
7.2.1 另列的动能加权行模型有自己的合同；此处只用原未额外加权的 \(R_IH\)。

**源图与精确核。** 十九个站点、135 条边中，每个 \(J\) 站点均与其余十八点相连，
所以全部 \(16\times3=48\) 条 \(I\)-\(J\) 边的权重恰为一。
仅 \((0,14),(3,14),(4,14)\) 三条 \(I\)-\(I\) 辐边具有权重 \(1-\delta\)。
原式给出
\[
 0<\delta(\gamma)=\frac{(23/25)2^{-20}}{\gamma^2+1823/60}
 <\frac{69}{2389442560}<\frac1{100}.
\]
因此以下论证覆盖每个原源 \(X\)，包括已提交的 8359 支持点；不只是在该点作数值试验。
边相位按原极点规范：令 \(x_i\) 为整数站点，\(x_p=(17,17,17)\)，
\[
 Z_{ij}=867(867+x_p\cdot x_i+x_i\cdot x_j+x_j\cdot x_p)
       -i\sqrt{867}\det(x_p,x_i,x_j).
\]
非辐边的荷一相位为 \(Z_{ij}/|Z_{ij}|\)，在平方弦距 200 处乘负号，
在 724、804 处再乘 \(e^{i\gamma(\theta_d-\theta_{244})}\)；反向取共轭。
辐边相位为一，荷二使用 \(t_{ij}=g_{ij}^2\)，故始终 \(|t_{ij}|=1\)。
距离 200 的符号只在荷二平方后消去。实际有
\(t_{pr}=1\)、\(t_{ry}=(1633+33i\sqrt3)/1634\)，\(p=14,r=6,y=7\)。
4290/7 绑定 \(V_{pr}/V_{pr}^*\)，3/10010 绑定 \(V_{ry}/V_{ry}^*\)；
以下定量结论只需要第一对，不推断第二对的实际滤波逃逸。

按 \(I,J\) 分块，记 \(D=H_{II}\)、\(C=H_{IJ}\)。把 \(v\in\mathbb C^I\)
在 \(J\) 上延为零，磁能量公式直接给
\[
 v^*Dv=3\|v\|^2+\sum_{\{i,j\}\subset I}w_{ij}|v_i-t_{ij}v_j|^2,
 \qquad D\ge3I_{16}.
\]
无需假设整个 \(H\) 可逆。定义调和延拓
\[
 (E_Xb)_J=b,\qquad (E_Xb)_I=-D^{-1}Cb .
\]
由 \(D(-D^{-1}Cb)+Cb=0\)，边界限制与 \(E_X\) 互逆，故
\(K_X=\operatorname{im}E_X\)、\(\dim_{\mathbb C}K_X=3\)。边界坐标的度量是
\(G_X=E_X^*E_X\)，正交投影为 \(P=E_XG_X^{-1}E_X^*\)，不能把边界三坐标
直接当成等距坐标。另有
\[
 B_2B_2^*=D^2+CC^*\ge9I_{16},\qquad
 9(I-P)\le Q=B_2^*B_2\le1296(I-P).
\]
这里上界来自原 \(0\le H\le36I\)；\(Q\) 是强度算子，数值不受概率上界一约束。

取 \(b=(1,0,0)\) 于排序 \((6,7,8)\)，令 \(v_X=E_Xb\)、
\(N_X=\|v_X\|\)、\(u_X=v_X/N_X\)。在达到
\(M=\max_{i\in I}|(v_X)_i|\) 的行，调和方程和相位模长一给
\[
 d_iM\le(d_i-3)M+1,
 \quad M\le\tfrac13,\quad
 1\le N_X^2\le1+\tfrac{16}{9}=\tfrac{25}{9},\quad
 |(u_X)_p-(u_X)_r|\ge\tfrac25 .
\]
\(d_i=H_{ii}\) 为加权度；边界仅 \(r\) 的数据非零，所以上式右端只有一个单位贡献。
这些是精确调和恒等式及模长估计，不以近零数值残差代替核身份。

**从辅助控制到实际滤波。** 令 \(d=e_p-e_r\)，则 \(P_{pr}=dd^*/2\)。
由 \(B_2u_X=0\)、\(|\omega^s-1|=\sqrt3\) 和保留的 \(p\) 行，
\[
 (B_2d)_p=H_{pp}-H_{pr}=19-3\delta,\qquad
 \|B_2V_{pr}^su_X\|
 =\tfrac{\sqrt3}{2}|(u_X)_p-(u_X)_r|\|B_2d\|
 \ge\frac{\sqrt3(19-3\delta)}5 .
\]
这一步仍是另定义的 \(V^s/\sqrt2\) 控制。实际仪器严格保持
\[
 M_j=m_X(g_{4290}^jh)V^{-j}\rho_XV^j,\quad
 C_\pm=(M_0+M_{1,2}-M_{2,1})/2,\quad
 A_s=V^s\sqrt{C_s}M_0^{-1/2}.
\]
令 \(\ell=m_{\min}\lambda_{\min}(\rho_X)\)、
\(u=m_{\max}\lambda_{\max}(\rho_X)\)、\(R=u/\ell\)。原十八条入射能量
\(0\le E_r\le72\) 及 \(0\le H\le36I\) 给
\(R\le e^{1/5}<11/9\)，且 \(\sum_sA_s^*A_s=I\)。为明确非对易步骤，置
\(S=\sqrt{C_s}\)、\(T=\sqrt{M_0/2}\)、\(F=C_s-M_0/2\)，则
\[
 S(S-T)+(S-T)T=F,\qquad
 S-T=\int_0^\infty e^{-tS}F e^{-tT}\,dt .
\]
共同 Loewner 界给 \(\|F\|\le(u-\ell)/2\)、
\(S\ge\sqrt{(2\ell-u)/2}\,I\)、\(T\ge\sqrt{\ell/2}\,I\)。估计积分，
再从右边乘 \(M_0^{-1/2}\)，即得
\[
 \|A_s-V^s/\sqrt2\|\le\frac{1-\sqrt{2-R}}{\sqrt2}
 \le e_*:=\frac{1-\sqrt{2-e^{1/5}}}{\sqrt2}
 <\frac{71}{600\sqrt2}.
\]
没有交换平方根或逆根；仅把场 \(\epsilon\) 改成零也不会使固定 \(\rho_X\) 均匀。
常数可由有理不等式复核：\(\log(11/9)>1316/6561>1/5\)、
\((529/200)^2<7\)，因而 \(1-\sqrt7/3<71/600\)。反三角不等式现在作用于实际分支：
\[
 \begin{split}
 \|B_2A_s(h)u_X\|&\ge
 L_X:=\frac{\sqrt3(19-3\delta)}{5\sqrt2}-36e_*\\
 &>\frac7{10}\left(\frac{173\cdot1897}{50000}-\frac{213}{50}\right)
 =\frac{806267}{500000}>\frac85 .
 \end{split}
\]
最后一行用 \(\sqrt3>173/100\)、\(1/\sqrt2>7/10\)、\(\delta<1/100\)，
括号内为正。这同时保留了较强的显式 \(L_X\) 界与方便使用的有理余量。
故每支未归一输出的 \(Q\) 强度大于 \(64/25\)，不存在用结果符号相消的步骤。

**压缩、逃逸与完整历史。** 令 \(j:K_X\hookrightarrow\mathbb C^{19}\) 是等距包含，
\(T_s=j^*A_sj\)、\(L_s=(I-P)A_sj\)，它们保留实际 \(h\) 与地址的更新。
选中该逆对时精确有
\[
 D_a(h):=\sum_sL_s^*L_s=I_{K_X}-\sum_sT_s^*T_s,\quad0\le D_a(h)\le I_{K_X},
\]
\[
 \Phi_K(\sigma)=\sum_sT_s\sigma T_s^*,\qquad
 \operatorname{tr}\sigma-\operatorname{tr}\Phi_K(\sigma)
 =\operatorname{tr}(D_a(h)\sigma).
\]
这是 CP、迹不增压缩；\(D_a=0\) 当且仅当每支保持整个 \(K_X\)。
\(B_2P=0\) 和 \(\|B_2\|\le36\) 给此见证每支逃逸质量
\(\|L_su_X\|^2>4/2025\)，所以选对后的总逃逸概率严格大于 \(8/2025\)。
只证明 \(D_a\ne0\)，未证明它正定或每个核输入都逃逸。
强度与逃逸之间还精确满足算子界
\(9D_a\le\sum_sj^*A_s^*QA_sj\le1296D_a\)。

在带号 \(q_0=1\) 处，原 24 个合法地址的重叠全为 \(1/2\)，
故该逆对的选择概率为 \(1/12\)，对任意正有限 \(w\)、每个有限持久出现标记及 \(h\)
均相同。乘上这个因子，第一对对完整一步输出的逃逸贡献大于 \(2/6075\)，
对 \(Q\) 均值的贡献大于 \(32/75\)；其他逆对贡献非负。
对原 \(m_X\) 及完整归一 \(p_{\rm occ}\) 平均不改变这些下界。
若只在支持原子 \(X_* =X_{8359}\)、\(q_0=1\) 上明示准备此见证，完整原准备的对应
贡献再乘 \(\nu_{H,\beta}(\{X_*\})\eta(\{1\})>0\)。原 \(X,o\) 仍不同且持久，
带号出现和重数全部保留；这不是原平稳 Gibbs 平均的漂移结论。

单支原输出在 \(K_X\oplus K_X^\perp\) 中是
\[
 \begin{pmatrix}
 T_s\sigma T_s^*&T_s\sigma L_s^*\\
 L_s\sigma T_s^*&L_s\sigma L_s^*
 \end{pmatrix}.
\]
只记录低块与一个经典逃逸标志会丢失低/高交叉相干；作扇区测量（pinching）
是额外仪器。实际下一步可有返回项
\(j^*A_2A_1j=T_2T_1+j^*A_2(I-P)A_1j\)，其中第二步用第一步更新后的场与地址。
单个吸收逃逸标志、向 \(K_X\) 重置，或按存活迹重新归一，均不自动复现原完整输出与历史。
因此这些公式没有制造忠实的 TP 三维闭合动力学。若只求近似，应另指定观测者、
比较范数、步数/时间域与返回及相干控制；当前严格逃逸已经给出固定参数下的一步误差下界。

**连续体与物理范围。** 连续体比较须另给 Hilbert 空间 \(\mathcal H_{\rm cont}\)、
Dirac 零模投影 \(P_0\) 以及（若采用全载体识别）等距映射
\(\mathcal J_X:\mathbb C^{19}\to\mathcal H_{\rm cont}\)，满足
\(P_0\mathcal J_X=\mathcal J_XP\)、规范协变、原读数拉回、实际地址与钟律匹配，
并给 \(\mathcal T_s(h)\mathcal J_X=\mathcal J_XA_s(h)\)。
只有还要求 \(\mathcal T_s\) 保持 \(\ker D_{\rm cont}\) 时，本见证才排除这种精确识别；
允许零/正模混合的连续体模型须匹配逃逸和相干。仅在受限域比较时也须明示该域与相应恒等式。
有限核维数三、另一个连续体核计数三或共享标量钟都不提供上述桥梁；这里没有新的
Serre/荷二、物理选态、噪声精度、能量或物理钟结论。

main `b3c1713c7310fed61f527fb32c6dcb0b8f70e04d` 的模块
`D5.S3.Zeros.GRH` 源码含顶层 `riemannHypothesis : RiemannHypothesis`；
这里只沿用 RH 为真以认定源出现的临界线身份，逃逸推导没有新的 RH 步骤或新检查的全限定名。
固定依赖 Omega `c64650600c048fead65474535c97ea3586d63c28`、
Mathlib `56a005855ea17e0b0958f73ec801ae140b0a1679` 不构成此书面推导的新 Lean 应用证据。
有限整数/有理源核查只支持图、权重与余量；没有新声明、构建、冻结、strict 或零公理认证。
四问仍须在同一对象、作用、准备和历史上同时实现：Q1 规范/Higgs 与绝对尺度选择，
Q2 物理三代及相互作用手征连续极限，Q3 共同味律与质子算符，Q4 Lorentzian 自旋二、
Newton 尺度与辐射稳定暗能量。本项只约束一个精确核识别，持续统一目标仍有效到 2027。

**English exposition.** Fix the original unweighted rectangular consumer
\(B_2=R_IH:\mathbb C^{19}\to\mathbb C^{16}\), \(H=L_2(X)\),
\(J=\{6,7,8\}\), \(I=J^c\), at the immutable sources cited above.
The kernel \(K_X\) is a zero-intensity space for \(Q=B_2^*B_2\).
It is a different object from the positive/light modes of
\(D_q=L_q(L_q-(15-\delta/3)I)\) and from a continuum Dirac kernel.
The original geometry gives 19 sites, 135 edges and exactly 48 unit-weight
interior/boundary edges. Only the three interior spokes (0,14), (3,14), (4,14)
are softened. The original stiffness formula gives
\(0<\delta<69/2389442560<1/100\) for every source background, including X8359.
All directed determinant signs, the distance-200 sign and the 724/804 clocks
relative to \(\theta_{244}\) enter the original charge-two phases. They have
unit modulus; \(t_{pr}=1\) and \(t_{ry}=(1633+33i\sqrt3)/1634\).
The actual bindings are 4290/7 to \(V_{pr}/V_{pr}^*\) and 3/10010 to
\(V_{ry}/V_{ry}^*\). Only the first pair is certified here.

Write \(D=H_{II}\), \(C=H_{IJ}\). The grounded energy identity above gives
\(D=3I+L_I^{\rm mag}\ge3I\). Thus the exact harmonic extension
\(E_Xb=(-D^{-1}Cb,b)\), in I/J block order, identifies \(\mathbb C^3\) with
\(K_X\), without assuming the full H invertible. Its metric is \(G_X=E_X^*E_X\),
so \(P=E_XG_X^{-1}E_X^*\) is the orthogonal projection. Also
\(B_2B_2^*=D^2+CC^*\ge9I\) and \(9(I-P)\le Q\le1296(I-P)\).
Take boundary data \(b=(1,0,0)\) in order (6,7,8), set \(v_X=E_Xb\) and
\(u_X=v_X/\|v_X\|\). At a maximum interior modulus, the harmonic equation is
\(d_iM\le(d_i-3)M+1\). Hence \(M\le1/3\), \(\|v_X\|\le5/3\) and
\(|(u_X)_p-(u_X)_r|\ge2/5\). Kernel membership follows from the exact block
identity, independently of any numerical residual.

With \(d=e_p-e_r\), \(P_{pr}=dd^*/2\) and the retained p row gives
\((B_2d)_p=19-3\delta\). Therefore both signs obey
\(\|B_2V^su_X\|\ge\sqrt3(19-3\delta)/5\). This first estimate concerns the
separately defined comparator \(V^s/\sqrt2\). The actual physical filters are
\(A_s=V^s\sqrt{C_s}M_0^{-1/2}\), with the original
\(M_j=m_X(g_{4290}^jh)V^{-j}\rho_XV^j\) and triangle C matrices above.
The reference \(\rho_X=e^{-H/540}/\operatorname{tr}e^{-H/540}\) stays fixed;
\(m_X\) retains its physical inverse temperature \(1/540\). The common
rest energy cancels only in its normalization.

For a common enclosure \(\ell I\le M_j\le uI\), the source bounds
\(0\le H\le36I\), \(0\le E_r\le72\) give \(R=u/\ell\le e^{1/5}<11/9\).
The correctly ordered Sylvester identity
\(S(S-T)+(S-T)T=C_s-M_0/2\), with \(S=\sqrt{C_s}\),
\(T=\sqrt{M_0/2}\), has the convergent integral solution displayed above.
Its norm bound, followed by multiplication on the right by \(M_0^{-1/2}\),
proves \(\|A_s-V^s/\sqrt2\|\le e_*<71/(600\sqrt2)\).
No noncommuting roots are exchanged. Setting only the field epsilon to zero
does not uniformize the fixed reference density. Reverse triangle inequality
now proves, uniformly in every actual field class h and every source X,
\[
 \|B_2A_s(h)u_X\|\ge L_X
 =\frac{\sqrt3(19-3\delta)}{5\sqrt2}-36e_*
 >\frac{806267}{500000}>\frac85.
\]
The exact rational checks are \(1316/6561>1/5\), \((529/200)^2<7\),
\((173/100)^2<3\), \(2(7/10)^2<1\), and the positive margin above.
Each unnormalized physical branch consequently has Q intensity \(>64/25\).
This is a written analytic derivation, not a Gibbs matrix-root calculation.

For the isometric inclusion j of K, put \(T_s=j^*A_sj\),
\(L_s=(I-P)A_sj\). The exact compression identity is
\[
 \sum_sT_s^*T_s=I_K-D_a(h),\quad D_a(h)=\sum_sL_s^*L_s\ge0,
 \qquad \operatorname{tr}\sigma-\operatorname{tr}\Phi_K(\sigma)
 =\operatorname{tr}(D_a(h)\sigma).
\]
Thus the compression is CP and trace nonincreasing. Each branch on this
witness has escaped mass \(>4/2025\), so the selected pair escapes with
probability \(>8/2025\). This proves a nonzero escape effect, without proving
it positive definite or asserting escape for every K input. The intensity
effect satisfies \(9D_a\le\sum_sj^*A_s^*QA_sj\le1296D_a\).
At signed q0=1 the 24 legal addresses all have overlap 1/2; the pair is
selected with probability 1/12 for every positive finite w and every finite
persistent occurrence. Its one-step contributions are therefore escape
\(>2/6075\) and Q intensity \(>32/75\), uniformly in h. Averaging the
unchanged normalized field and complete occurrence laws preserves these
bounds. A witness intervention only at the positive source atom X8359 and
q0=1 multiplies them by \(\nu_{H,\beta}(\{X8359\})\eta(\{1\})\).
All signed occurrences and multiplicities remain; X and o remain distinct
and persistent. Preparing \(|u_X\rangle\langle u_X|\) is an explicit MODEL
intervention, with no reachability claim from the original Gibbs preparation
and no asserted drift of its stationary mean.

The full output retains the two diagonal blocks and
\(T_s\sigma L_s^*,L_s\sigma T_s^*\) coherences shown above. A sector
measurement/pinching, reset, absorbing classical escape flag or survival
renormalization changes the operation or its conditioning. The exact
two-step amplitude includes the return term
\(j^*A_2(I-P)A_1j\) as well as \(T_2T_1\), with actual branch updates.
An escape effect alone therefore supplies neither a faithful TP closure on
K nor the original full-history instrument. An effective approximation
needs a declared observer, norm, time/step range and return/coherence bounds.

A continuum comparison would need an actual Hilbert-space map, for example
an isometry \(\mathcal J_X\) on the full finite carrier, with
\(P_0\mathcal J_X=\mathcal J_XP\), gauge covariance, original readout
pullback, matching address/clock laws, and
\(\mathcal T_s(h)\mathcal J_X=\mathcal J_XA_s(h)\). A restricted comparison
must specify its domain instead. Requiring the continuum operations also
to preserve their Dirac kernel contradicts this witness; allowing mixing
requires matching its escape and coherences. Equal dimension three or a
shared scalar clock supplies none of these maps. No Serre/charge-two unit,
physical preparation/selection, noise, energy or laboratory-clock result
is added. At the pinned main source, module D5.S3.Zeros.GRH contains the
top-level declaration riemannHypothesis : RiemannHypothesis; RH is retained
as the source input, with no new fully qualified-name verification or new
Lean/build/freeze/strict/zero-axiom claim. The fixed Omega and Mathlib pins
above do not certify this new application. Q1 common action and gauge/Higgs
scales, Q2 physical generations and an interacting chiral continuum limit,
Q3 common flavor/proton dynamics, and Q4 Lorentzian spin two, Newton scale
and stable positive dark energy still require one simultaneous realization.
The sustained unification objective remains open through 2027.

### Equal current B2 means do not determine the next literal address

The current consumer is the single scalar
\(I(\sigma)=\operatorname{tr}(Q\sigma)\), with the same
\(Q=B_2^*B_2\) defined above. Even together with the complete native clock law,
this scalar does not determine the next literal address on the following
explicit two-input **MODEL intervention domain**. Fix a supported source \(X\),
retain the physical \(m_X\) at \(\epsilon=1/540\), and prepare
\(h\sim m_X\) independently of either supplied quantum input, conditional on
\(X\). The inputs are also independent of the initial native state and persistent
occurrence. Throughout the filters, keep
\(\rho=\rho_X=e^{-H/540}/\operatorname{tr}(e^{-H/540})\) fixed: the input
\(\sigma\) is acted on by the instrument and never replaces \(\rho\) in
\(M_j,C_\pm,A_\pm\). Supplying the two inputs conditional on \(X\) leaves the
original \(\nu_{H,\beta},\eta,p_{\rm occ}\) unchanged; their preparation is an
additional MODEL assumption, not a consequence of the Gibbs or \(D_p\) preparation.

For the selected inverse pair \(\{4290,7\}\), let
\(P=P_{pr}\), \(V=V_{pr}\), and \(m_j=m_X(g_{4290}^jh)\).
The positive branch is literal address 4290. From the ordered filters and
\(V^3=I\), its effect is exactly
\[
 E_+(h)=A_+(h)^*A_+(h)
 =\frac I2+\frac1{2m_0}\rho^{-1/2}
   \bigl(m_1V^*\rho V-m_2V\rho V^*\bigr)\rho^{-1/2}.
\]
Both \(h\mapsto g_{4290}h\) and \(h\mapsto g_{4290}^2h\) permute the actual
twelve classes. Consequently \(\sum_hm_0=\sum_hm_1=\sum_hm_2=1\), so the
physical average, without making \(m_X\) uniform, is
\[
 \overline E_+=\sum_hm_X(h)E_+(h)=\frac I2+D,\qquad
 D=\frac12\rho^{-1/2}(V^*\rho V-V\rho V^*)\rho^{-1/2}
  =\frac{i\sqrt3}{2}\rho^{-1/2}[\rho,P]\rho^{-1/2}.
\]
Here \([\rho,P]=\rho P-P\rho\); expanding
\(V=I+(\omega-1)P\) gives
\(V^*\rho V-V\rho V^*=i\sqrt3[\rho,P]\), fixing the orientation and sign.

The source supplies a strict nonzero witness:
\[
 [P,H]_{p,y}=\frac{t_{ry}-1}{2}
 =\frac{-1+33i\sqrt3}{3268}\ne0.
\]
If \(P\) commuted with \(\rho\), it would commute with
\(\log\rho=-H/540-\log(\operatorname{tr}e^{-H/540})I\), contradicting this entry.
For a rank-one projection, the nonzero commutator has, relative to
\(\operatorname{ran}P\oplus\ker P\), the form
\(\left(\begin{smallmatrix}0&-b^*\\b&0\end{smallmatrix}\right)\) with \(b\ne0\),
and hence rank two. Congruence by invertible \(\rho^{-1/2}\) preserves rank.
Thus \(D\) is nonzero Hermitian of rank two, and cyclicity of trace gives
\[
 \operatorname{tr}D=\frac{i\sqrt3}{2}
   \operatorname{tr}(\rho^{-1}[\rho,P])=0.
\]
Since each \(E_+(h)\) is an effect, \(0\le\overline E_+\le I\).
Therefore \(\|D\|_{\rm op}\le1/2\) and, using rank two,
\(\|D\|_{\rm HS}^2=\operatorname{tr}(D^2)\le1/2\).

Center the original consumer and remove its component from this effect:
\[
 Q_c=Q-\frac{\operatorname{tr}Q}{19}I,\qquad
 F=D-\frac{\operatorname{tr}(DQ_c)}{\operatorname{tr}(Q_c^2)}Q_c.
\]
The denominator is positive. Indeed \(Q\ge0\) and \(Q_{rr}=16\) imply
\(\operatorname{tr}Q>0\), while the \(16\times19\) shape of \(B_2\) gives
\(\dim\ker Q\ge3\). On that kernel, \(Q_c\) is the nonzero scalar
\(-\operatorname{tr}Q/19\), so \(\operatorname{rank}Q_c\ge3\).
The projection coefficient is real, and the real Hilbert--Schmidt projection
gives
\[
 F=F^*,\quad \operatorname{tr}F=\operatorname{tr}(Q_cF)
 =\operatorname{tr}(QF)=0,\qquad
 \|F\|_{\rm HS}\le\|D\|_{\rm HS}\le1/\sqrt2.
\]
Moreover \(F\ne0\): otherwise the nonzero rank-two \(D\) would be a scalar
multiple of \(Q_c\), whose rank is at least three. The same orthogonality gives
\(\operatorname{tr}(DF)=\operatorname{tr}(F^2)>0\).

The two supplied inputs can now be chosen explicitly as
\[
 \sigma_\pm=\frac I{19}\ \pm\ \frac F{38}.
\]
They have trace one. Since
\(\|F\|_{\rm op}\le\|F\|_{\rm HS}\le1/\sqrt2<1\), both satisfy
\(\sigma_\pm\ge I/38\), so they are full-rank density matrices. Nevertheless
\[
 I(\sigma_+)=I(\sigma_-)=\frac{\operatorname{tr}Q}{19},\qquad
 \sigma_+-\sigma_-=\frac F{19}.
\]
At \(q_0=1\), the Hurwitz component has 24 legal literal addresses, all with
overlap \(1/2\). Thus the selected inverse pair has probability \(1/12\) for
every positive finite source weight and every finite persistent mark. Applying
the averaged effect to the independent preparations yields the exact gap
\[
 \begin{aligned}
 &\Pr_{\sigma_+}(a_1=4290\mid X,q_0=1)
   -\Pr_{\sigma_-}(a_1=4290\mid X,q_0=1)\\
 &\qquad=\frac1{12}\operatorname{tr}
       \bigl(\overline E_+(\sigma_+-\sigma_-)\bigr)
   =\frac{\operatorname{tr}(DF)}{228}
   =\frac{\operatorname{tr}(F^2)}{228}>0.
 \end{aligned}
\]
This is a literal-address statement; no aggregation over addresses sharing a
native endpoint is used.

The two preparations have the same **whole clock law**. To see this for all
histories, keep a native orbit \(O\) and occurrence \(o\) fixed, with
\(z=\kappa|\gamma_o|\). The complete legal overlap histogram is constant on
\(O\), and the two members of each inverse pair have the same duration.
For any past and any current joint internal state, normalization
\(E_+(h)+E_-(h)=I\) makes the sum of the two outcome probabilities one.
Writing \(c_O(t)\) for the number of literal addresses of duration \(t\) and
\(D_O(z)=\sum_{a\ {\rm legal}}w(u_a)u_a^z\), it follows that
\[
 \Pr(\tau_{\rm next}=t\mid O,o,\mathrm{past})
 =\frac{c_O(t)w(e^{-t})e^{-zt}}{D_O(z)}.
\]
Iteration proves equality of every finite duration-cylinder law. Mixing the
unchanged \(\eta,p_{\rm occ},\nu_{H,\beta}\) and using the same initial clock
cut also preserves the completion-count, age and residual-life laws. This
clock equality does not assert equality of addressed or endpoint histories;
the displayed literal-address gap already separates addressed histories.

Geometrically, one expectation cuts the convex density-state set into affine
fibers. The nonzero direction \(F\) lies within a fiber of the current B2
consumer, while the next-address effect has a nonzero component along it.
The full-rank center \(I/19\) lets both perturbations remain positive.
This is loss of information under a projection; it gives no claim that every
linear operation amplifies error. The equality proved for the current mean
does not establish equality of the full spectral measurement law of \(Q\)
or of the two 2592 route-parent means.

For the product preparation \(m_X(h)\sigma\), adding the single scalar
\(\operatorname{tr}(D\sigma)\) fixes this particular \(h\)-hidden one-step
target. After recorded branches, predictions instead use the actual joint
\(h\)/C19 blocks \(\Gamma_h\), conditioned on the native state, source,
persistent occurrence and available history: the selected-pair positive
probability is \(\sum_h\operatorname{tr}(E_+(h)\Gamma_h)\), with
\(\sum_h\operatorname{tr}\Gamma_h=1\). The blocks need not factor as
\(m_X(h)\) times their quantum marginal. No all-history closure follows from
the extra scalar. Physical preparation and coupling resources remain unproved.

This derivation uses the operator and consumer definitions in experiments
`ee6b81b97e76301318e324b53141b0775ccb2ecd` and is a written proof, separate
from the existing finite certificates in the program and JSON; those
certificates do not certify this supplied input pair. At main
`15f9241f1d11bc53fd34b924389d2147acff4779`, the declarations
`OperationalObservationKernel.OperationalStateQuotient` in
`D5/S3/Quantum/Measurement/OperationalObservationKernel.lean` and
`ContinuationEffectClosure.continuationSpace_closure` in the same directory
supply reusable observation-fiber and branch-closure vocabulary. Their exact
application to these joint blocks has not been compiled; there is no fresh
Lean or freeze claim. The frozen true RH input supplies only the classical
zero-location step in the occurrence source, not this quantum separation theorem.

### Four return ensembles: positive identification at the committed source

The preceding counterexample allows the supplied inputs \(\sigma_\pm\).
A smaller domain has a different answer. Fix exactly the committed
\(X=\gamma_{8359}\), its original clocks and \(\delta\), the physical
\(m_X\), and \(\rho=e^{-H/540}/\operatorname{tr}e^{-H/540}\).
Prepare \(h\sim m_X\) independently of \(\sigma\in\{\rho,D_p\}\),
where \(D_p=|e_{14}\rangle\langle e_{14}|\); the filters always retain
this same \(\rho\). Postselect either literal record
\((4290,7)\), denoted \(+-\), or \((7,4290)\), denoted \(-+\).
The four resulting joint states, in column order, are
\[
 (\rho,+-),\quad(\rho,-+),\quad(D_p,+-),\quad(D_p,-+).
\]
Their explicit classical random mixing is an additional **MODEL** preparation
operation. Mixing the normalized heralded states is distinct from mixing
inputs before postselection. No additional input or history enters this test.

Use the actual field action \(g=g_{4290}\), with
\(L=(1,1,1,1)/2\), \(R=(1,-1,1,1)/2\), \(gq=Lq\bar R\).
Literal 4290 is the positive branch despite \(7<4290\).
The original twelve-class order and the exact permutations \(g,g^{-1}\)
are recorded in JSON. Both have order three. At the intermediate field label,
chronological Kraus multiplication gives
\[
 B_{+-}(h)=A_-(gh)A_+(h),\qquad
 B_{-+}(h)=A_+(g^{-1}h)A_-(h).
\]
Both end at the original \(h\), without resetting its quantum block.
Unitary covariance gives \(C_-(gh)=VC_+(h)V^*\) and its reverse counterpart.
Thus the same products can be checked as the ordered sandwiches
\[
 \begin{aligned}
 B_{+-}(h)&=\sqrt{C_+(h)}M_1(h)^{-1/2}
             \sqrt{C_+(h)}M_0(h)^{-1/2},\\
 B_{-+}(h)&=\sqrt{C_-(h)}M_2(h)^{-1/2}
             \sqrt{C_-(h)}M_0(h)^{-1/2}.
 \end{aligned}
\]
These identities preserve the updated field and the order of noncommuting roots.

For each column \(j=(\sigma,w)\), define all twelve actual joint blocks by
\[
 Y_{j,h}=m_X(h)B_w(h)\sigma B_w(h)^*,\qquad
 z_j=\sum_h\operatorname{tr}Y_{j,h},\qquad
 \Xi_{j,h}=Y_{j,h}/z_j.
\]
Every block is positive by conjugation, and the total trace is exactly one.
The producer reconstructs these 48 matrices of size \(19\times19\), retaining
h/quantum correlations; JSON stores their reconstruction formulas and interval
hashes rather than replacing them by products of marginals. With
\(w_h=e^{-E_r(h)/540}\), the actual normalizers are
\[
 Z_m=\sum_h w_h,\quad
 Z_{\mathrm{class}}=e^{-E_{\rm rest}/540}Z_m,\quad
 Z_\rho=\operatorname{tr}e^{-H/540}.
\]
The common rest energy cancels only from the normalized class law
\(m_X(h)=w_h/Z_m\). JSON retains all three partitions and each \(z_j\).
For orientation, \(Z_\rho\simeq18.50728135349964334\).

At \(q_0=1\), the Hurwitz component has 24 legal addresses, each with
\(u=1/2\), hence each unordered inverse pair has probability \(1/12\).
The full word blocks are \(Y_{j,h}/144\), with word likelihood \(z_j/144\).
These factors cancel only when normalizing the complete history. The computed
centers, with enclosing balls supplied in JSON, are:

| Column | \(z_j\) | \(z_j/144\) | Original \(Q\) mean | Next literal 4290 |
|---|---:|---:|---:|---:|
| \(\rho,+-\) | 0.2503142354327835221 | 0.001738293301616552237 | 171.2789398685676598 | 0.04174426341731474861 |
| \(\rho,-+\) | 0.2503142354327835221 | 0.001738293301616552237 | 171.2841178809602008 | 0.04158906991601858473 |
| \(D_p,+-\) | 0.2503142709912907538 | 0.001738293548550630235 | 338.9681774933062544 | 0.04174428640123358640 |
| \(D_p,-+\) | 0.2503142674517639906 | 0.001738293523970583268 | 339.0262074289223170 | 0.04158904732446090213 |

Coincident printed centers do not assert an additional exact equality.
The uniform operator bound gives
\(E_\pm>(2-R)/(2R)I>(7/22)I\), \(R\le e^{1/5}<11/9\).
Consequently every specified word has probability
\(z_j/144>49/69696\), conditional on \(X,q_0=1\).
Independent repeated preparations have expected attempts less than
\(69696/49\) under these conditions. If sampling the initial source instead,
the event likelihood is
\(\nu_{H,\beta}(\{X\})\eta(\{1\})z_j/144\); neither atom nor any
of the original source normalizers is silently set to one. This is a
heralding bound, with no physical reset, energy or readout accuracy budget.

**Root enclosure.** Computation uses the common rescaling
\[
 \widetilde M_j=w_{g^jh}V^{-j}e^{-H/540}V^j,
 \qquad M_j=\widetilde M_j/(Z_mZ_\rho).
\]
The common factor cancels exactly from each ordered filter. The geometric
edge-projector bounds already proved above imply
\(\ell I\le\widetilde M_j\le I\), \(\ell=e^{-1/5}\), and therefore
\[
 \frac{2\ell-1}{2}I\le\widetilde C_\pm\le\frac{2-\ell}{2}I,
 \qquad \|2\widetilde C_\pm-I\|\le r=2(1-\ell)<0.363.
\]
In particular these matrices are strictly positive. Positive functional
calculus identifies their principal roots with the convergent binomial series
\[
 \sqrt{\widetilde C}
 =\frac1{\sqrt2}\sum_{k=0}^{90}{1/2\choose k}(2\widetilde C-I)^k
   +\mathcal E,\qquad
 \|\mathcal E\|\le\frac{r^{91}}{\sqrt2(1-r)}
 <8.837\times10^{-41}.
\]
Here \(|{1/2\choose k}|\le1\) bounds the omitted series geometrically.
Adding this norm error to both real and imaginary parts of every entry gives
an enclosure; root residuals alone are not the proof of the selected root.
The inverse roots use the exact expression
\[
 \widetilde M_j^{-1/2}
 =w_{g^jh}^{-1/2}V^{-j}e^{H/1080}V^j.
\]
Arb/Acb exponentials and all subsequent products retain source uncertainty.
The finite check reopens the canonical geometry and distance reconstruction,
checks all 135 directed source edges, chirality, the three softened edges,
\(H_{pr}=-1\), the signed charge-one r-y edge and its charge-two square,
the original row deletion and column norms, and all twelve incident energies
against the committed source data. It also checks the locked-phase and delta
formulas by interval overlap. The committed source enclosures remain premises;
no new zero evaluation or spectral eigensolve supplies them here.

**Positive minor and exact factor.** Let \(L\) be the actual \(14\times4\)
column matrix of normalization, all twelve h masses, and
\(\sum_h\operatorname{tr}(Q\Xi_{j,h})\), with the original
\(Q=B_2^*B_2\). Set
\[
 t_j=\frac1{12}\sum_h\operatorname{tr}(E_+(h)\Xi_{j,h}).
\]
The factor \(1/12\) makes this the next literal-address probability.
Let \(S\) select normalization and the three masses at
\(h=(0,0,0,1),(0,0,1,0),(0,1,0,0)\), and put \(M=SL\).
The producer certifies
\[
 \det M=[1.896312939436074268449071828\times10^{-23}
                  \ \pm1.70\times10^{-40}]>0.
\]
As a separate exact rational check, every printed h entry of this minor is
rounded to 22 significant digits and independently widened by \(10^{-22}\).
Column subtraction followed by rational interval determinant expansion gives
\[
 \frac{189630}{10^{28}}<\det M<\frac{189633}{10^{28}}.
\]
JSON records the rational centers, independent radii and exact determinant
endpoints. This proves invertibility without a numerical rank tolerance.
For every real coefficient vector \(c\), and hence every convex mixture,
\[
 c=M^{-1}SLc,\qquad T(c)=tc=tM^{-1}SLc.
\]
This exact source-matrix definition determines the factor. Its four coefficient
enclosures are near
\((-2539.24098092306,25948.6755232273,24147.7444305699,-18972.3609962374)\);
rounded coefficients are not exact definitions. Thus normalization plus three
actual h masses already identifies this fixed hull; including Q in L preserves
injectivity. No distinct equal-readout mixtures exist in this domain.

Both records have the common cut \(q=1\), epoch two and elapsed \(2\log2\).
On this component every future duration is \(\log2\), for every persistent
occurrence. Word likelihoods are independent of that occurrence, so the full
signed \(p_{\rm occ}\), with its multiplicities, is retained after conditioning.
The shell X and native occurrence remain distinct. This is the original
conditional clock law, not an inference from a quantum marginal.

这个正结果与上面的纤维反例有自然的域区别：反例允许明示的额外输入
\(\sigma_\pm\)；本结果只识别物理 \(\rho,D_p\) 的两个指定返回记录的凸包，
而且识别了全部四个混合系数，并非证明了新的非平凡压缩。
同词下 \(\rho,D_p\) 的 h 质量差约 \(10^{-9}\)，小行列式和大的逆系数
没有认证实验噪声、样本数或物理控制精度。本结果只保留一个固定源、四个
后选择联合态及一个下一字面地址；没有给出任意制备、所有历史上的闭合状态，
也没有选择物理生成或耦合。原完整源律、四个物理问题和共同动力学桥梁仍开放。
这是书面分析与有限区间证书，不是新的 Lean 应用、冻结、strict 后端或零公理结果。

### 非标量效果与确实改变的历史

源上 \([P_{pr},H]_{p,y}=(t_{ry}-1)/2=(-1+33i\sqrt3)/3268\ne0\)。
若 \([P,\rho]=0\)，则与 \(\log\rho=-H/540-\mathrm{constant}\,I\) 也对易，矛盾。
若 \(E_+=A_+^*A_+\) 是标量，取迹确定该标量后，\(P/(I-P)\) 交叉块要求
\[
 [m_1(\bar\omega-1)-m_2(\omega-1)]P\rho(I-P)=0 .
\]
系数虚部为 \(-\sqrt3(m_1+m_2)/2\ne0\)，不可能。
于是效果非标量，确实反馈到两个不同原生端点。
若要求每个密度输入仍有原地址概率 \(K\)，就必须 \(E_\pm=I/2\)，与此反馈不相容。

即使平衡历史也改变。对同一逆对选两次，定义
\(\|F\|_N^2=\sum_h\operatorname{tr}(N_h^{1/2}F_h^*N_h^{1/2}F_h)\)。
Petz 恒等式给
\[
 \Pr(+,-\mid\text{同对两次})=\|E_-\|_N^2
 =\tfrac14+\|E_--I/2\|_N^2>\tfrac14 .
\]
因 \(\sum_h\operatorname{tr}(N_hE_-)=1/2\)、\(\sum_h\operatorname{tr}N_h=1\)，
交叉项消掉，忠实 \(N_h\) 使余项严格正。
恢复选对系数 \((2K)^2\) 后，逐地址返回概率严格大于原 \(K^2\)。
精确有理见证 \(q=(83,144,96,72)/205\) 上，4290 的目标只有这一地址到达，
反向也只有地址 7 返回，重叠 \(18361/84050\)。
该点有正 \(\eta\) 质量，故实际端点记录 \((q,q',q)\) 也有差异；
没有据此断言所有未分辨总返回概率都增大。

给定地址字的新似然为
\(\prod_j[2K_z(q_{j-1},a_j)]Q_X(a_1,\ldots,a_n)\)，
\(Q_X\) 是实际 Kraus 复合对初始 \(m_X(h)\rho_X\)（或明示重置）的迹，
依赖 \(X\) 和整个字，与原生出现 \(o\) 无关。
指定独立准备下，标记后验仍正比于
\(p_{\rm occ}(o)e^{-\kappa|\gamma_o|S_n}D_O(\kappa|\gamma_o|)^{-n}\)；
同一绝对高度的符号与重数仍不被分辨。
壳后验要乘 \(Q_X\)，内部条件态要用 Kraus 复合，未来地址预测还需内部态，
不能继续只用原 \((q,n,S_n)\) 闭合。
相关初始输入、依赖出现的仪器或另加测量记录须使用完整新似然。

### 完整时长律、几何与物理钟的界限

每个正交三阶 \(g_a\) 有 \(u_a(q)=u_{a^{-1}}(q)=u_a(g_aq)\)。
Hurwitz 共轭置换全部左右半单位，故完整合法重叠直方图在每个 \(G\) 轨道恒定。
任意完整过去和任意内部量子准备下，一对的两结果概率和恰为一，因此
\[
 \Pr(\tau_{\rm next}=t\mid O,o,\mathrm{past})
 =f_{O,z}(t)=c_O(t)w(e^{-t})e^{-zt}/D_O(z).
\]
这是全有理代数证明，有限分量只用于检查。
逐步乘法给全部有限时长柱事件的原条件 iid 律、\(S_n\) 的卷积律和
\(\mathbb E(e^{-sS_n}\mid O,o)=[D_O(z+s)/D_O(z)]^n\)。
保持原 \(O,o\) 边缘后，完整 \(\eta,p_{\rm occ}\) 混合仍相同；
相同初始切口下的完成计数 \(N(t)\)、年龄、余寿命律亦相同。
每个有限轨道合法时长有正最小值，故几乎必然不爆炸；
没有声称跨全部轨道有统一正最小值。
component stationary、历元及 Palm 准备的平均时长权须分别使用。
平稳时另有 \(\sum_h\operatorname{tr}C_+(h)=1/2\)，故保留一步地址边缘 \(K_z\)，
但地址/端点与时长的联合历史、壳后验及旧记忆定理一般改变。
仅时钟记录不提供新增 \(X\) 信息，前提仍是指定独立准备。

C19 是内部图场，\(B_2\) 不要求原生点访问壳位置 \(n_p,n_r\)；
另要求位置移动或原生/体路径到站点的 intertwiner 时，须另给消费者映射。
绑定也不下降为端点群表示：原生复合 \(g_3g_{4290}\) 的立方恒等，
而 \(W=V_{ry}V_{pr}\) 在三维支撑上的迹为 \(1+(5/4)\omega\)。
其两个非平凡特征值除以 \(\omega\) 后，积一、和 \(5/4\)；
若均为单位根，这个有理和应为整数，矛盾。因此 \(W\) 无限阶。
有内部历史记忆的仪器不是原生端点关系的表示；复振幅也没有自动变成原有理单位/
整数射线或物理 \(d^c\)、色、费米子。

已限定的腰部 lift 可携带所选合法字的实际 Levi-Civita 路径，仍只在其腰部/注册域有效；
没有给出所有 full-\(V\) 历史的物理振幅图，也没有把 Petz 逆变成几何逆。
原生 \(\tau\)、体弧长和实验室时间各有合同。固定非平凡 kick 在 \(\tau\to0\) 时，
若实验室时长正比于 \(\tau\)，有界生成元假设下不能有统一有界控制率；
还需 dilation、物理钟、重置和能量律。这里没有有限能量或统一物理速率结论。

**English scope.** The noncommuting operator triangle gives a CP/TP instrument
with faithful Gibbs stationary blocks and symmetric KMS/Petz balance. A two-pair
intervention drops the original rectangular B2 intensity by more than \(2/5\)
on an event of full-law probability \(\eta(\{1\})/144\). All conditional duration
cylinders and stationary one-step address marginals survive; a strict equilibrium
two-address return excess shows that endpoint histories change. The cheaper scalar
lift already supplies amplitude response. Operator filters add the chosen Gibbs
equilibrium and quantum feedback. Physical selection and realization remain open.

main 的 D5.S3.Zeros.GRH.riemannHypothesis : RiemannHypothesis
（源码终端名 riemannHypothesis）只在原出现认作实际临界线零点时使用。
其冻结记录列 Classical.choice、Quot.sound、propext；
它不选择 Gibbs 态、绑定、滤波或耦合。本节是书面 MODEL 数学和精确/区间证书，
未新编译、冻结、运行 strict backend 或声称零公理，既有精确应用预算没有重开。
Q1 共同作用、规范/Higgs/绝对尺度；Q2 三代、手征相互作用与连续极限；
Q3 共同味/质子选择；Q4 Lorentzian spin-two、Newton 尺度与稳定暗能量均仍开放，
持续目标有效到 2027。

整个统一目标持续有效：完整 57 维行列式的物理作用、带号中心基本表示提升、
529 面作用与概率推前的共同实现、实际 Gauss/64 地址路径与原始钟反射、
四个物理耦合在同一动力学中的同时实现仍是各自未闭合的桥梁。
静态最高权嵌入不证明动态封闭；新增受限 spin-1 不是原 \(d^c\) 或费米子物质。
模型内的记忆定理不提供经验选态。固定 main 中现有 RH 冻结证据不扩展成这些新推导的 Lean、
strict Omega 或零公理证据；本实验没有新的编译、冻结或独立评审结论。

## 复算与资源

复算环境需 Python 至少 3.12 和 python-flint 0.9.0。使用已能导入该版本 `flint` 的解释器（下以 `python3.12` 为命令名，可按环境中的实际命令名替换），从仓库根目录运行：

```sh
python3.12 -B experiments/ch39-omega-research/replay/ch39-active-native-matter.py
```

其余依赖为标准库和随仓库提供的本目录 Python 源码，须保留这些文件的相对位置。程序按自身位置加载依赖，使用 `Fraction` 完成精确原生算术，使用 Arb/Acb 计算源零点、三角函数与指数，认证值保留为包围。

全部断言通过后，程序将生成结果写入并覆盖同目录的 `ch39-active-native-matter.json`，末行标准输出的 `checks` 字段为 `"passed"`，并列出输出文件名、字节数、计时及峰值 RSS。复核数学结果应比较精确结构、断言及认证包围；计时、RSS 和 Python 补丁版本是随环境变化的测量记录。已记录的 RSS 按 macOS 的字节约定报告；其他系统的 RSS 须按其 `resource.getrusage` 单位解释。

原完整入口的资源记录使用 Python 3.14.4、python-flint 0.9.0，退出码 0，壁钟 **10.526848 秒**，
终了峰值 RSS **68,026,368 字节（64.88 MiB）**，单进程、无子进程；JSON 为 **60,524 字节**。
JSON 内的序列化前计时为 10.525719 秒，RSS 为 67,977,216 字节；
终了值来自唯一入口最后的资源输出。调用时设置
PYTHONPATH=/private/tmp/omega-unification-01a2319e/python-deps 和 PYTHONDONTWRITEBYTECODE=1。
两源输入、每源两个 epsilon 控制，共检查 19,968 个原生状态/地址槽（其中合法 12,096 条）、
48 个有符号全图场能量（6,480 个边项），以及每组合的 768 个十二态转移行和 1,536 个有符号控制行。
与 experiments 13848163 的原 JSON 比较，二十个既有数学顶层字段逐字段完全一致；
只新增 original_c19_instrument，运行资源另按本次测量更新，四个直接 helper 的 SHA-256 不变。
新增证书检查两输入各 135 个源边相位、全部十六行的三个列范数及原共同中心，
用精确 \(\mathbb Q(\sqrt{-3})\) 验证两个投影、三阶酉和两级未读密度控制，
保留四条指定两对分支、全部 64 个地址绑定及两项唯一端点地址检查。
原生复合立方用四个基列检查，统一响应常数用 Fraction 及 Arb 交叉检查。
原完整入口没有计算物理 epsilon 的 Gibbs 矩阵或矩阵根；其全源结论来自上述书面算子/Sylvester 证明。
有限记忆证书另检查 45 个矩单项式、256 个三周期矩阵列、256 个双逆列、
768 个两步场返回与 768 个三步场作用、24 个原生分量的 384 个二次张量项、
48 个 Cartesian 分量与 13,824 条拒绝边、288 个稀疏算子多项式列，以及九个 Metropolis 二次型探针。
每个固定源输入、每个 epsilon 的 \(K_X\) 都保留所有加权分母；\(\epsilon=0\) 另以有理数独立求和。
计算范围不含参数扫描、轨迹、巨大零点搜索、稠密谱求解、新 Regge 积分、子验证器或 Lean 构建。
时间与内存分别低于 300 秒和 256 MiB；JSON 加本报告低于 1 MiB。资源数是本进程的实际口径，不代表整机或其他工作进程。

有限返回证书使用同一现有程序的有界入口：

```sh
PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=/private/tmp/omega-unification-01a2319e/python-deps \
  python3.14 -B experiments/ch39-omega-research/replay/ch39-active-native-matter.py --return-certificate
```

此入口从现有 JSON 的 `support` 读取源区间，增加
`return_ensemble_certificate` 并以实际测量更新 `resources`；全部二十一个
既有非资源字段原值保留，不运行原完整入口。规范几何 helper 的无关 `h0`
导入赋值会求零点，因此此入口仅略过该赋值和脚本入口；原边界函数也从定义加载，
避开无关的导入链。所有旧函数体和直接 helper 文件均保持原样。
固定源检查使用包含零及宽度界，容纳已提交输入区间的宽度；它不改变旧 `close`。
24 个正根使用上述级数及解析尾界；48 个实际联合块只在内存中重建。
数学字段和块摘要的重复执行一致性、逐字段保留及函数体保留均可直接核查。
本入口没有新零点求值、原生/Fock 枚举、轨迹、扫描、稠密谱求解或 Lean 构建。

该有限入口在 Python 3.14.4、python-flint 0.9.0 下退出码为 0，标准输出计时
**1.106014 秒**、峰值 RSS **50,020,352 字节**；JSON 内序列化前测量为
1.105539 秒和 49,954,816 字节。外部 `/usr/bin/time -l` 测得壁钟
1.18 秒、峰值 RSS 50,036,736 字节。数据为 **73,729 字节**，
数据与报告合计低于 1 MiB；单次运行低于 300 秒和 256 MiB。
两次完成执行的全部非资源数学字段及 48 块摘要完全一致，二十一个旧字段
与原基线逐字段相同，原四十二个函数体和 156 行纤维证明原文保留。

源码、生成结果及本报告按本仓 [Apache-2.0](../../../LICENSE) 提供，沿用 Copyright 2026 The Omega Institute；复用源码来自相同许可的 experiments，书与 main 的数学定义归属上述固定版本。
