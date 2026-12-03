# 接地十九点壳的家族容量、素数线与弱瞬子条件

在固定的 $SU(5)\times SU(10)$ 锁定物质模型中，单位弱瞬子的混合反常要求轻家族数 $N$ 被三整除。若另外要求每代由同一个非空、逐点置换的 $S_3$ 标量单态空间中的独立方向承载，则其容量为四，因而 $N=3$。实际零点窗口选出的三条 $C_3$ 固定线在该空间中只保留一条。原中性壳的局部标量酉提升仍不能把三条线同时变为单态。这是有限模型内的书面证明和精确算术复算。弱瞬子结论沿用固定源文的指数与低能场内容假设。[锁定物质与反常][locking] · [原零点窗口][windows] · [原自由 overlap][overlap] · [原谱特征标][characters]

## 接地谱与源文中的三条线

取所有满足 $x,y,z\geq 0$、$x^2+y^2+z^2=867$ 的整数点。两点的平方距离不超过 $804$ 时连边。极点 $o=(17,17,17)$ 与另外十八点全部相连。去掉极点的行列，保留原度数，得 $B=I+L_{\rm live}$，其中活站图连通。因此 $1$ 的本征线是全一向量，且为单根。四个活站 $S_3$ 轨道以代表元 $(1,5,29),(13,13,23),(7,17,23),(11,11,25)$ 排列，大小为 $6,3,6,3$。两个六点轨道各裂成两条三点 $C_3$ 轨道，另外两个保持成单条三点轨道。[壳定义][graph]

用轨道指示函数为基，限制矩阵的元素为 $B$ 的相应行和。全 $S_3$ 与 $C_3$ 两种限制的特征多项式分别为

$$
\begin{aligned}
\chi_{S_3}(t)&=(t-1)(t^2-28t+191)(t-19),\\
\chi_{C_3}(t)&=\chi_{S_3}(t)(t-11)(t-17).
\end{aligned}
$$

例如 $S_3$ 的轨道矩阵为

$$
\begin{pmatrix}
9&-3&-4&-1\\
-6&16&-6&-3\\
-4&-3&11&-3\\
-2&-3&-6&12
\end{pmatrix}.
$$

两条六点轨道上的交替符号向量分别是 $e_{11},e_{17}$，延拓到轨道外为零。$e_{19}$ 在上述四轨道上的值为 $(1,-5,1,1)$。复算从十八阶 $B$ 的谱投影提取整向量，与固定自由 overlap 证书逐项对照至整体符号。它也独立验算各三维本征空间上恒等、交换、三循环的迹，依次得到 $(3,-1,0),(3,-1,0),(3,1,0)$。故实际的 $C_3$ 固定线
$P=\mathbb C e_{11}\oplus\mathbb C e_{17}\oplus\mathbb C e_{19}$ 承载 $\mathrm{sgn}\oplus\mathrm{sgn}\oplus\mathbf 1$，且与基态 $e_1$ 正交。这里的“实际”指固定源文用高度 $2^{23}$ 内 17,495,678 枚计重正零点的修正读数筛选 36 窗所得的 11、17、19。复算读回该区间证书并重建壳和谱，零点和的区间求和由固定来源提供。[零点计数及区间方法][windows] · [行向量与窗口端点][overlap-json] · [精确复算](ch39-grounded-family-selection.py)

## 可加到同一载体上的容量条件

锁定真空保留 $F=(A,B_{\rm lock},z^{-1})$，其中 $A$ 在基本表示的弱槽上权为零，$B_{\rm lock}$ 在十维靶的色弱槽上权为一，$z$ 在原物质上权为一。故三个带颜色的夸克弱双重态在 $F$ 下各取荷零，轻子弱双重态取荷二。按单位 $SU(2)$ 瞬子上每个左手基本双重态一个零模，顶点相位为 $\omega^{2N}$，$\omega=e^{2\pi i/3}$。共轭 Jacobian 约定取逆相位，给同一整除条件。这里要求 $F$ 精确，除这 $N$ 个复制家族外无补偿的镜像、异常轻扇区或流入，且重场有保持该对称性的普通质量。固定源文另有 $N=3$ 的高能立方反常抵消与重质量配对的存在性构造，其输入已经取三代。把该构造复制两次也保留这些有限反常与质量检验。[锁定真空与三代重质量构造][locking]

对独立的壳坐标作用，若 $F$ 另乘一个可能因物种而异的家族三循环矩阵，弱顶点多出 $(\det R_Q)^3\det R_L$。本报告各 $C_3$ 固定载体的坐标作用给单位行列式。若 $R_Q,R_L$ 分别确实来自诚实的复线性 $S_3$ 表示，三循环是交换子，行列式也为一。任意只给 $C_3$ 的家族作用须重新核对，例如对 $R_L$ 的一个方向赋予 $\omega$ 可补偿 $N=1$ 的该项弱反常。这个例子只检验单位弱瞬子，其他反常尚需另算。

| 每代使用不同空间方向的假设 | 复容量 | 通过该混合反常的正家族数 |
| --- | ---: | --- |
| 整个接地标量空间 | 18 | 3、6、9、12、15、18 |
| 普通 $C_3$ 固定空间 | 6 | 3、6 |
| 普通 $C_3$ 固定空间，指定 $e_1$ 只作源 | 5 | 3 |
| 普通 $S_3$ 固定空间 | 4 | 3 |
| 普通 $S_3$ 固定空间，指定 $e_1$ 只作源 | 3 | 3 |
| 实际三条 $C_3$ 固定素数线 | 3 | 3 |
| 实际素数线上的普通 $S_3$ 或整体符号扭转单态 | 1 或 2 | 无 |

每个容量都是在先给定复载体、要求每代占一个独立方向时的上界。统计平均对称性允许涨落和带荷模。精确全局 $S_3$ 允许轻场带符号表示。只有物理定义要求单态基本家族坐标时，例如明确将轨道平均施加为单粒子标量 Gauss 投影，才可用四维上界。通常规范理论的 Gauss 律约束物理态，带荷场及经规范补偿的态需要另行描述。若把 $S_3$ 旋转与 $F$ 视为同一操作，还要给出两者在锁定物质上的表示映射，尤其要保留轻子双重态荷二。若同时要求它是未扭转的完全几何单态，几何因子本身无法提供该荷。精确全局 $F$ 若由动态弱规范场的瞬子顶点破坏，就只能使用其实际未破缺部分。背景场的混合反常或允许流入时，低能场的单独相位无需平凡。将 $F$ 规范化则要求所采用规范背景上的完整测度相容性，单位瞬子只给一个必要检验。

## 局部标量酉提升与反幺正提升

在固定站点相位约定下，设任一置换 $\pi$ 提升为 $D_\pi U_\pi$，$D_\pi$ 为逐站单位相位，$U_\pi e_x=e_{\pi x}$。这也包含单独作用的一次正交坐标交换，无须先假定群乘法。$e_{19}$ 在每站非零且 $U_\pi e_{19}=e_{19}$，所以逐点固定 $e_{19}$ 强制 $D_\pi=I$。仅保留该复线也强制 $D_\pi$ 是共同标量。若只要求 $P$ 整体不变，$e_{11}$ 与 $e_{17}$ 的支撑各自只交 $P$ 中的一条线，且任何坐标置换分别保持这两个支撑。提升必须分别保持两条奇线。酉性随即迫使它保持正交的 $e_{19}$ 线。对一次交换，共同相位于是一起乘到 $(-1,-1,+1)$ 上，无法同时得到三个 $+1$，即使允许射影相位。

若要求提升与同一个中性 $B$ 对易，$[D_\pi,B]=0$ 沿每条活站边给出相位相等。连通性使 $D_\pi$ 只能是共同标量。诚实 $S_3$ 的共同标量是平凡或符号字符，故在 $P$ 上分别固定一维或二维。即使暂时丢掉 $B$，仍可直接分类诚实的局部标量酉提升。每个传递轨道的固定点稳定子在该点的纤维上给一维字符，取沿轨道的代表元可把剩余相位吸收进基底。自由的六点轨道只有平凡稳定子，各贡献一条不变截面。三点轨道的稳定子为 $C_2$，平凡字符贡献一条，符号字符贡献零条。故局部提升的 $S_3$ 固定维数为 $2,3$ 或 $4$，其 $C_3$ 固定维数恒为六。固定原 $e_{19}$ 的逐点论证适用于这些提升。若仅要求抽象的复线性群作用，则可在 $C_3$ 固定块中对两条奇素数线和两条非素数偶线 $14\pm\sqrt5$ 都加一个谱符号。把此对合乘到 $U_\pi$ 的交换生成元，仍满足 $S_3$ 关系且与 $B$ 对易，固定空间此时由 $e_1$ 与 $P$ 张成。这一算子需要按谱区分方向，超出逐站标量相位的实现范围。

极点辐边的原输运全为 $1$，故保留这些辐边的规范补偿在极点和十八活站上相同。任意被动换相 $G$ 若同时作用于连接和载体，提升及固定子也由 $G$ 共轭。对原有向带荷输运，奇置换共轭 Berry 因子且保留两条钟余链，固定同一背景的酉补偿还须保留每个星形三角的和乐。平方弦长 $724$ 的一个三角在纯镜像前后的和乐比为 Berry 相位的平方或其逆，它的代数迹为 $598/301$。若该比是单位根，其迹应为有理代数整数。因而任意非零整数荷 $q$ 都保留此障碍，且两钟在比值中消掉。[原镜像与带钟和乐][reflection] · [复算证书](ch39-grounded-family-selection.json)

对中性 $B$，$U_\pi K$（$K$ 为复共轭）给出真正的反幺正反射，且把 $C_3$ 的生成元共轭成逆元。三条复线均可作为不变复子空间，固定实向量可以选 $i e_{11},i e_{17},e_{19}$。这给 $P$ 的一个实形式。整个 $C_3$ 固定空间的相应反射固定实维数是六。反线性作用把固定向量的 $i$ 倍送到负号，所以由此产生的固定集合无法直接充当四维复标量投影。对于原带荷背景，镜像加共轭把钟相位 $(z_{724},z_{804})$ 变为其共轭。固定同一背景的必要条件在两类极点三角上分别为 $z_{724}^{2q}=z_{804}^{2q}=1$，且两条件对原边公式也充分。原零偏移钟取 $z_d=\exp[i\gamma(\theta_d-\theta_{244})]$，$\cos\theta_d=1-d/1734$，其中两个角差之比无理。在 $\gamma>0$ 且 $q\ne0$ 时两式无法同时成立，故覆盖每枚实际正零点。此处用到的无理性可直接由三个 $\xi_d=e^{i\theta_d}$ 证明。它们属于不同的虚二次域，虚部平方的分子为 $196664,496664,535464$，且各自的迹为非整数有理数。复合域上三条二次 Galois 特征不同。若三个 $\xi_d$ 有整数乘幂关系，以某条特征为权将全部共轭等式相乘，便迫使对应的 $\xi_d$ 有限阶或指数为零。所有指数因此为零。允许变换背景、引入额外规范自同构或改变钟偏移时，需要重新判断固定条件。[原双钟频率与独立性][arcs]

## 物理味作用满足反射时的可测下界

设三条素数线真是两个夸克部门共同的左空间。若同一酉交换 $M$ 精确保持两条 Yukawa 映射（允许两个部门的右酉变换各自不同），则 $H_f=Y_fY_f^\dagger$ 与 $M$ 对易。共同单态线 $\mathbb C e_{19}$ 与另外两维分块。对两个非简并质谱，CKM 在适当排列下有一列和一行只含单个单位模元素，并满足 $J=0$。这个条件是对相互作用和真空的要求。中性辅助谱有 $S_3$ 对称性的事实只约束辅助谱。原双钟在三条线上的共同 $C_3$ 作用为恒等，也和单个三维能带内的三个不同 $C_3$ 字符属于不同的载体。[单三维能带的原限制][characters]

记 $E$ 为共同酉反射的一维块，$u$ 为其单位向量，$\Delta_f>0$ 为 $H_f$ 相邻本征值的最小差距。令 $\epsilon_f=\|(I-E)H_f E\|_{\rm op}=\frac12\|[M,H_f]\|_{\rm op}$。对质量本征基的概率 $w_i=|\langle i_f,u\rangle|^2$，有

$$
\epsilon_f^2
=\sum_{i<j}w_iw_j(\lambda_i-\lambda_j)^2
\ge \frac{\Delta_f^2}{2}\left(1-\sum_i w_i^2\right).
$$

若任一部门的最大概率至多 $1/2$，则该部门 $\epsilon_f/\Delta_f\ge1/2$。否则两个部门到最近本征线的角 $\alpha_f$ 都小于 $\pi/4$，且 $\epsilon_f/\Delta_f\ge\sqrt{w_{\max}(1-w_{\max})}=\sin(2\alpha_f)/2$。复射影角满足三角不等式，故 $\alpha_u+\alpha_d\ge\arccos(\max_{ij}|V_{ij}|)$。由此

$$
\max_{f=u,d}\frac{\epsilon_f}{\Delta_f}\ge
\frac12\sqrt{1-\max_{ij}|V_{ij}|^2}.
$$

在固定的 1 TeV 四角参考闭盒上，最大元素为 $|V_{tb}|$。有理 Taylor 界给任意单列在拟议单态行之外的范数严格大于 $0.04247$，以及上式的右端严格大于 $0.021235$。此归一化使用各部门自己的最小质量平方差，不指定哪一部门破缺，也不指定单态应对应哪对质量标签。[1 TeV 参考闭盒][ckm] · [参考表 2](https://arxiv.org/pdf/2510.01312v2#page=14)

若共同约束是反幺正 $\Theta$ 且 $\Theta H_f\Theta^{-1}=H_f$，两个非简并部门的各质量线都可选成 $\Theta$ 固定，CKM 可以取为实正交，允许三代混合，仍要求 $J=0$。这里的 $\Theta$ 作用在味系数和共同左空间，并要求分别保持两个部门。对近似对称定义 $\epsilon_f^A=\|H_f-\Theta H_f\Theta^{-1}\|_{\rm op}/2$。将一个单位本征向量代入共轭矩阵，残差至多 $2\epsilon_f^A$。在其他本征线展开再用 $\Delta_f$，得到每个秩一质量投影 $P_{fi}$ 与其共轭的算子距离至多 $2\epsilon_f^A/\Delta_f$。$J$ 可写成四个交错上下质量投影之积的迹的虚部。该迹在反幺正共轭下变为复共轭。逐因子作差，每个其余三投影的乘积迹范数至多一，得 $2|J|\le4(\epsilon_u^A/\Delta_u+\epsilon_d^A/\Delta_d)$。同一参考盒给 $J>0.0000305$，因此至少一个部门的 $\epsilon_f^A/\Delta_f>0.000007625$。只有把 $\Theta$ 实现为实际背景上两个物理味部门的共同变换时，才适用这项破缺要求。[1 TeV 参考闭盒][ckm]

## 更换家族选择算子后可区分的读数

若另取普通 $S_3$ 单态并把 $e_1$ 留在源端，唯一三维目标是 $14-\sqrt5,14+\sqrt5,19$ 的直和。它和原秩三选择的 $\operatorname{tr}B$ 都是 $47$，而 $\operatorname{tr}B^2$ 从 $771$ 变为 $763$。此替换在固定零点证书的三项 $1\to p$ 窗口中，把 11 和 17 的目标秩降为零，19 保留一维。若只替换原自由算子质量符号 $2P-I$ 中的投影，零动量仍有三份自由 Dirac 模，但线的来源和上述谱读数已变。若保留原素数窗口选择并叠加普通 $S_3$ 投影，正质量号的目标秩则从三降为一，故同一自由核只剩一份轻模。在规定的异常假设下，一份锁定轻家族的弱瞬子相位为 $\omega^2$。这两种具体处理都能由固定谱证书检验。[原自由 overlap][overlap] · [精确复算](ch39-grounded-family-selection.json)

原第二问仍需在同一相互作用作用量中导出家族载体与 $F$ 的联合实现、拓扑指标、镜像排除和规范协变的四维 Weyl 测度。原第三问得到上述条件性的混合约束，仍需同一作用量给出 Yukawa 顶角、质量与混合及质子算符。第一问的规范阈值与电弱尺度、第四问的洛伦兹引力与尺度也仍开放。[原四问][questions]

## 复算

用 Python 3 标准库，将以下三个链接的固定原文件保存到同一个目录 `pins/`，文件名保持不变。脚本校验全部 SHA-256，从坐标重新枚举图和轨道，再对照原证书。角度盒的 Taylor 界全部用有理数。命令从本页三个文件所在目录运行。[原 overlap JSON][overlap-raw] · [原谱特征标 JSON][characters-raw] · [四角盒 Markdown][ckm-raw] · [复算程序](ch39-grounded-family-selection.py) · [输出证书](ch39-grounded-family-selection.json)

~~~sh
python3 -B ch39-grounded-family-selection.py pins | diff - ch39-grounded-family-selection.json
~~~

[locking]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/%CE%A9%E5%A4%8D%E7%AE%97%E8%AF%B4%E6%98%8E.md#三代手征物质与不破坏壳相位的重费米子质量
[graph]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-shell-clock-holonomy.py
[windows]: https://github.com/the-omega-institute/trureturing-experiments/blob/0f66ffb57accee8b1a209ce261d3259de86f0de1/experiments/ch39-omega-research/replay/ch39-grounded-shell-prime-transitions.md
[overlap]: https://github.com/the-omega-institute/trureturing-experiments/blob/c2391d0190a1906d4eb4cbf1a5e62872e6cff580/experiments/ch39-omega-research/replay/ch39-grounded-free-overlap.md
[overlap-json]: https://github.com/the-omega-institute/trureturing-experiments/blob/c2391d0190a1906d4eb4cbf1a5e62872e6cff580/experiments/ch39-omega-research/replay/ch39-grounded-free-overlap.json
[characters]: https://github.com/the-omega-institute/trureturing-experiments/blob/22dfb2e3a1553b338723d3cb5733745eda4dd248/experiments/ch39-omega-research/replay/ch39-grounded-triplet-cp.md
[reflection]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-shell-reflection-flavor-source.md
[arcs]: https://github.com/the-omega-institute/trureturing-experiments/blob/6ac4813cec63e400aa874f34e0de6048975e8002/experiments/ch39-omega-research/replay/ch39-six-magnetic-box-frequency.md#闭盒与频率的算术条件
[ckm]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-positive-prime-ckm-box.md
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/f2ffbdbc34f6d73c3bc462e7770632d463fc364f/books/omega-unification/en/ch15-unified-verdict-and-open-roadmap.md#153-the-four-refined-open-problems
[overlap-raw]: https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments/c2391d0190a1906d4eb4cbf1a5e62872e6cff580/experiments/ch39-omega-research/replay/ch39-grounded-free-overlap.json
[characters-raw]: https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments/22dfb2e3a1553b338723d3cb5733745eda4dd248/experiments/ch39-omega-research/replay/ch39-grounded-triplet-cp.json
[ckm-raw]: https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-positive-prime-ckm-box.md
