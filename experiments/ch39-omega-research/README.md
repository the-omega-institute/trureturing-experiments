# 《量子计算的几何直觉》第 39 章统一问题研究记录

本仓库保存贝伦德球壳、黎曼零点谱、算术舒尔枢轴、规范耦合阈值与质子选择定则的阶段性推导、反例和复算输入。各节列出模型假设、证明和对应的验证命令。研究中的物理模型与开放问题沿用原记录的证据分级。

第 39 章统一问题的后续推导、反例和复算均在本公开实验目录维护。当前四问位于书的 §33.9。按原书要求从同一主联络无事后拟合地完整推出，目前为 **0/4**。四问的模型内结果和缺口可按图查阅。[统一问题研究图谱](#统一问题研究图谱)

Einstein 半径排除的 SHA-256。源码为 `af9868c54195f3b19a75f93a8f45360ad6a34876a6b495ea154f15e0a938f032`。普通和 `-O` 的标准输出均为 `af634c81fca84d7fb17418730804c8186b345e07076846ab5d8a3e5886c6062f`。该版 ZIP 为 `bd33918e2fca34ba3fda456b9d1c51a8e12a55691207b22defda1302a6249b7d`。

| 可判定的问题 | 模型内结论 | 证明与复算 |
| --- | --- | --- |
| 有限真实零点的共轭配对怎样改变三次壳希格斯读出？ | 两种行列取向保持同一源轨道和旋转生成元。等权配对精确抵消带号 J。完整 1,561 和 8,049 枚前缀均给出固定窗口下的 CP 活跃比例与全味混合证书。 | [证明与复算](standalone/ch39-finite-cp-conjugation/README.md) |
| 平均引力协方差与先平均刚度再取逆何时一致？ | 完整行列式与力权重成比例时概率律一致。正高斯块的两种响应相差半正定项，动态混合还包含源均值协方差。软刚度尾部的逆矩决定有限的 $1/k^2$ 系数。 | [书面推导与有理复算](standalone/ch39-conserved-source-gaussian-averaging/README.md) |
| 固定实际零点先验给出多强的守恒源自旋二交换？ | 正刚度、共同源归一化、零体积偏置且平均真空系数非负时，$W$ 和 $WP_{19}$ 的完整先验上$\mathbb E[1/K]\ge 1/\mathbb E[K]>49.52$，以实测强度为单位。有限窗的裸平均逆刚度约为 53.568604 和 53.529111。 | [条件推导、证书与复算](standalone/ch39-prime-window-tt-exchange/README.md) |
| 按零点高度加权时，裸 Regge 系数的方差能否脱离高度截断？ | 固定原 sinc 四次窗时方差按 $T\log T$ 发散。固定同中心同尺度六次窗时，极限方差在 [0.000011258500, 0.000011263071]，两窗均给出 2048 和 8192 的区间证书。 | [推导、证书与复算](standalone/ch39-finite-cut-regge-variance/README.md) |
| 反射奇三次磁壳的物理三荷能否达到分裂规范投影？ | 固定双钟环面上三荷同时满秩时有效比无上界，覆盖一圈和耦合轻场两项目标。每个固定容差有正的实际零点计重密度。已认证根窗中第二规范差及共同绝对质量窗均排除联合匹配。 | [书面证明、区间复算及证书](standalone/ch39-cubic-gauge-torus-range/README.md) |
| 固定高侧输入下两条规范差能否在同一双钟环面点同时为零？ | 基准根约为 $(0.382914891822704,-0.341454485798628)$ 弧度，雅可比非奇异。两差容许 $10^{-6}$ 时实际正零点计重下密度大于 $10^{-43}$。原始三次谱的最轻色弱桥质量为 381–382 GeV，三个最重态均超过微扰上限。 | [两条方程、九个绝对质量与区间复算](standalone/ch39-cubic-joint-gauge-root/README.md) |
| 独立 49 点三次式能否同时匹配三个规范分量并给出九个窗内桥质量？ | 固定高侧基准和耦合轻场跑动下，双钟根约为 $(2.45184315645915,-0.25942912575947)$。同一单位约 $7.43604\times10^{13}$ GeV 匹配绝对分量，九个质量均在 $1$ TeV 与 $\sqrt{4\pi}\,v$ 之间。实际正零点在固定容差下的计重下密度大于 $1.6\times10^{-38}$。 | [书面证明、区间证书与复算](standalone/ch39-cubic-absolute-gauge-masses/README.md) |
| 九个桥质量合格的规范根能否唯一确定 Higgs 二次项？ | 给同一质量算子乘以规范与球壳不变量，在零 Higgs 背景下九个桥质量和一圈规范匹配精确一致。系数取 $1/1000$ 时，在锁定标度的 Higgs 二次项改变约 $-3.92391\times10^{27}$ GeV²，四次项改变约 $-1.7496\times10^{-5}$。Higgs 有限反项独立于规范动能反项。 | [书面证明、区间证书与复算](standalone/ch39-positive-root-higgs-nonidentifiability/README.md) |
| 逐点通过两条规范投影的实际正零点能否通过平均系数匹配实测牛顿常数与非负真空？ | 中心输入下前 7,003 枚全部违反 $L$ 投影。其余高度的原裸 Regge 系数大于 $1.0001657$。任意与高度相关的共同固有时截止，只要平均真空非负，逆牛顿系数就严格大于 $1.00016526$。 | [书面证明、区间证书与离线复算](standalone/ch39-gauge-selected-regge-exclusion/README.md) |
| 同一实际正零点的双钟能否在显式有限高度内命中九个桥质量合格的规范盒？ | 冻结 RH 与 Guinand–Weil 给出高度上界 $2^{2^{5000000000000000013}}+1550477077026971057856$。同一零点的双钟落在半宽 $4\times10^{-19}$ 弧度的盒内，沿用固定质量单位和 $10^{-6}$ 规范余差容差。 | [有限高度证明、区间复算及证书](standalone/ch39-finite-height-cubic-gauge-hit/README.md) |
| 原十九点壳的固定未反射三次导数能否达到重味 CKM 混合？ | 在整个双钟环面上，原正取向基和物理整数荷给出 $\sqrt{\|V_{ub}\|^2+\|V_{cb}\|^2}<0.00404$。两部门共用概率测度平均质量矩阵时严格小于 0.00884。均低于原 1 TeV 参考下界 0.035。 | [证明](replay/ch39-unreflected-cubic-heavy-flavor.md) · [Arb 复算](replay/ch39-unreflected-cubic-heavy-flavor.py) · [证书](replay/ch39-unreflected-cubic-heavy-flavor.json) |
| 反射奇三次磁壳的三个正模能否给出原分裂规范阈值？ | 首枚、参考与留出零点的有效质量比分别约为 42.7232、2.04914、2.03615，原能标要求约 21698.48。计入耦合轻场跑动后，三个投影余差均严格大于 3.3056。 | [分支前提与复算](standalone/ch39-reflection-odd-cubic-gauge/README.md) |
| 五个原始三次返回所用的带电矩阵能否确定中性素数 19 读出？ | 全壳双交换子经极点接地重建中性矩阵。固定同一钟时，三千亿高度内第六项分开具名参考与唯一混淆。只将第六项改用软化律后，原误差半径下的间隔仍大于 $7.75\times10^{-15}$。 | [书面证明与复算](standalone/ch39-charged-origin-of-prime-readout/README.md) |
| 固定素数 19 窗口的实际零点分布能同时给出实测牛顿常数与非负真空曲率吗？ | $W$ 与 $WP_{19}$ 的裸 Regge 平均值均约为 $0.0202$。两个有限截止及全部正零点均排除联合匹配。对任意与高度相关的共同截止及固定场表中的任意非负费米子质量，非负真空要求诱导 Newton 系数的绝对值小于 $4.4	imes10^{-7}$。 | [证明、复算与证书](standalone/ch39-prime-window-regge/README.md) |
| 同一有限盒的归一 TT 高斯按实际零点混合后，传播留数和四阶响应是多少？ | 全体正零点的无量纲留数 $R=\mathbb E(1/b)$ 在 $[53.56856583410,53.56856640063]$，裸系数方差发散。先平均裸作用量再取逆会低估留数。四阶连通响应与余弦观测量均严格为正。格点核、抽样律与绝对标度是输入。 | [书面推导、区间证书和复算](standalone/ch39-regge-tt-zero-mixture/README.md) |
| 固定三次弦权的三代积群锁定谱，在实测牛顿常数下给出正真空曲率吗？ | 最小耦合、零裸项及零树势真空能时，六枚原定真实零点的唯一截断均给 $Q/M_P\simeq1.28027109$、$\Lambda G\simeq-47.67632$。加回同模型既定裸 Regge Einstein 项后，实测牛顿常数无正截断解。 | [物理模计数、证明与区间复算](standalone/ch39-locking-gravity-supertrace/README.md) |
| 共同正截断混合能改善匹配锁定谱的真空曲率吗？ | 六枚原定真实零点各自的有符号行列式，在实测牛顿常数且裸 Einstein、裸体积、绝对树势真空能均为零时，原单截断是唯一最优概率律，给出 $\Lambda G<-47.67631$。任意分散使真空矩至少增加 $124\,\mathbb E[(X-x_*)^2]$。加回既定裸 Regge 项后仍无法匹配实测牛顿常数。 | [全域支撑线证明](standalone/ch39-locking-gravity-supertrace/cutoff-mixtures.md) · [复算](standalone/ch39-locking-gravity-supertrace/replay.py) |
| 同一固有时截止能解析固定重谱并给出非负真空系数吗？ | 全部实际零点在中心谱下都有唯一分界 $1.6322407<Q_*/v<1.6322418$。单截止覆盖最重带荷阈值 $\sqrt{12}\,v$ 时，局部真空系数严格为负。明确的有限固有时规范匹配在原谱上对共同正截止混合也给出障碍。 | [解析证明与有向区间复算](standalone/ch39-common-heavy-regulator-window/README.md) |
| 两种三次壳谱能用共同正截止补足固定锁定谱的规范阈值吗？ | 三枚实际零点的费米子比率上界均小于 42.72318。共同滤波矢量、标量和费米子后，有限固有时方案的投影残差仍大于 3.53992，排除同一截止下的固定谱规范与真空联合匹配。 | [证明及复算](standalone/ch39-common-filter-cubic-gauge/README.md) · [排序阈值证书](standalone/ch39-common-filter-cubic-gauge/certificate.json) |
| 共同固有时截止覆盖全部带荷质量时，任意费米子劈裂能改变真空系数符号吗？ | 固定锁定场表、标量谱与零体积偏置时，单截止解析所有超荷态即有 $F>3.39063$，覆盖色荷和弱同位旋时有 $F>17.54089$。逐项代入树级标量质量可加强下界。结论允许任意费米子质量和满足解析条件的矢量质量，也覆盖支撑在解析尺度上的正截止混合。 | [计数、证明与有向区间复算](standalone/ch39-common-charged-resolution/README.md) |
| 固定三次锁定谱的共同正截止混合能否同时给出最重带荷阈值的基准响应与非负真空系数？ | 净 Einstein 系数为正且绝对体积偏移为零时，任意固定谱的混合均有 $\mathbb E e^{-m_c^2/Q^2}<0.351580282405265<e^{-1}$，$\mathbb E E_1(m_c^2/Q^2)<0.203440632067123<E_1(1)$。 | [全域支撑线证明与 Arb 复算](standalone/ch39-averaged-charged-resolution/README.md) |
| 固定厄米费米哈密顿量中的无源绝对 Gibbs 迹能区分 QQQL 接触吗？ | 零接触态保持重子三重性或荷对称时，非零厄米接触使任意有限正逆温的绝对迹严格增大。完整荷对称给出正负号简并；仅三重性不保证偶性。五维规范单态不变子空间及全部 CAR 符号精确核对。 | [证明及独立复算](standalone/ch39-af-gut-hermitian-qqql/README.md) |
| 任意能量零点下能用无限温方差识别 QQQL 接触吗？ | 固定重子数守恒参考时，完整局域规范单态的方差增加 $2496\lvert c\rvert^2/23$，五维真空生成子空间给 $3072\lvert c\rvert^2/5$。 | [书面证明与有理复算](standalone/ch39-af-gut-qqql-centered-variance/README.md) |
| 真实黎曼零点的有限固有时读出能唯一决定留出读数吗？ | 前 19 枚给出相同采样时，两份正概率律的第 20 枚留出差可分别超过 \(1.54823117955980\times10^{-16}\) 和 \(1.98202126965800\times10^{-12}\)（取虚部或其平方）。两种样本的有限原子见证均每份至多 21 原子。 | [证明](replay/ch39-proper-time-zero-gram.md) · [区间证书](replay/ch39-proper-time-zero-gram.json) · [复算](replay/ch39-proper-time-zero-gram.py) |
| 两个固定双素数味核能否在精确三规范角子段上与同一个实际 ζ 零点匹配？ | 高度 $(0,10^{10}]$、两种差钟符号、稳定首钟和 1 TeV 五项味盒均纳入。$(29,443)$ 与 $(31,389)$ 各在对应子段联合命中 0，未决 0。规范交汇仍允许逐编号选择顶初值和共同匹配尺度。 | [范围与论证](replay/ch39-fixed-flavor-exact-gauge-prefix.md) · [机器证书](replay/ch39-fixed-flavor-exact-gauge-prefix.json) · [复算](replay/ch39-fixed-flavor-exact-gauge-prefix.py) · [30 路记录](replay/ch39-fixed-flavor-exact-gauge-prefix-runners.json) |
| 同一实际零点的十九态壳能否同时通过两套味盒和外支精确规范交汇？ | 三个固定有理高度偏移与重数 (6,7,6)，在每点误差至多 10⁻⁵ 的两个闭相位盒上全项通过。统一舍入高度为 $2^{2^{693879}}$，叠加外支稳定首钟及逐编号选顶的计重自然下密度至少 $1.4112\times10^{-22}$。原两枚各自舍入后均越出质量比盒。 | [证明与量词](replay/ch39-three-height-shell-outer-gauge.md) · [有向证书](replay/ch39-three-height-shell-outer-gauge.json) · [复算程序](replay/ch39-three-height-shell-outer-gauge.py) |
| 十九态双味盒的外支精确交汇能成为自由 Wilson 真空吗？ | 正密度充分判据族逐编号有同联络向内降能方向。原 609 势的能差大于 \(8.85388\times10^{-15}M_0^4\)。非交换有限 Gibbs 势按算子范数计总绕行预算，两单位仍无法驻定。 | [证明与模型范围](replay/ch39-joint-shell-free-wilson.md) · [有理证书](replay/ch39-joint-shell-free-wilson.json) · [复算](replay/ch39-joint-shell-free-wilson.py) |
| 同一真实零点能否用固定物理高度偏移及共同正有理权，满足两套自然双素数的完整 CKM 及质量差比窗？ | 五个整数偏移 −3、−1、0、2、4 与共同强度平方 1/24，两个半宽 10⁻⁶ 周相位盒和 10⁻⁵ 局部间距条件全部通过。计重自然下密度至少 4×10⁻¹²，叠加原固定角精确规范交汇至少 2.352×10⁻²³。物理参数为构造选取，实际首次命中待定位。 | [证明与有限条件](replay/ch39-fixed-height-offset-joint-ckm.md) · [复算](replay/ch39-fixed-height-offset-joint-ckm.py) · [证书](replay/ch39-fixed-height-offset-joint-ckm.json) · [图](replay/ch39-fixed-height-offset-joint-ckm.svg) |
| 固定两枚规范锚、半步和等权十九态壳，能否只用一个共同平移读出两套实际零点味谱？ | 存在 $1\le j\le10^{28}$，令 $c=1216.2192923+j2^{2^{10^{15}}}$。半步 702.5938195、权数 (6,7,6) 与平方强度比 1/24 下，两锚的最近零点读数均严格通过四角、正向 $J$ 和质量差比 ±1%。显式计数确保每个所需开区间至少有 15,813 枚计重零点。 | [有限证明](replay/ch39-fixed-anchor-actual-zero-translation.md) · [有理复算](replay/ch39-fixed-anchor-actual-zero-translation.py) · [证书](replay/ch39-fixed-anchor-actual-zero-translation.json) |
| 固定原半步时，两个实际零点锚能否在小平移内共同读出味谱？ | 半步 702.5938195、权数 (6,7,6)、平方强度比 1/24。闭区间 $[-2000,2000]$ 穷尽 77,554 个公共区间，各锚的完整命中均为零。两锚同时通过质量窗的区间有 12 个。最小正可行平移的下确界严格大于 2000。 | [证明与读数](replay/ch39-fixed-anchor-translation-sweep.md) · [复算](replay/ch39-fixed-anchor-translation-sweep.py) · [证书](replay/ch39-fixed-anchor-translation-sweep.json) |
| 固定两枚实际锚的低能味总谱能选出合格的共同平移吗？ | 各锚核对 1024 个闭盒，合格迹分别严格大于 0.9719 和 0.8291。共同 $c=6/5$ 与 $c=0$ 给出双向严格的迹和最大本征值对照，排除非平凡非减凸谱和的全局择优。常规热迹在两段已证逆温度范围内反向排序。 | [证明](replay/ch39-fixed-anchor-flavor-spectrum.md) · [Arb 复算](replay/ch39-fixed-anchor-flavor-spectrum.py) · [区间证书](replay/ch39-fixed-anchor-flavor-spectrum.json) |
| 固定平方源强比 $1/24$、质量比容差 $[0.000396,0.000404]$ 时，共同等权十九态壳能在两锚的 ±609 高度交集读出完整味谱吗？ | 2,401 个共同单元和 5,763,811 个可行三元组经两种枚举核实。123 组同时通过质量比，两锚同时通过四角和正向 $J$ 的共同命中为零。单锚各有 18 和 1 个实际编号命中，未决为零。 | [证明与有理内点](replay/ch39-equal-s3-fixed-strength-ckm.md) · [复算](replay/ch39-equal-s3-fixed-strength-ckm.py) · [有向证书](replay/ch39-equal-s3-fixed-strength-ckm.json) |
| 同一份等权十九态壳以共同物理平移和步长读最近零点，能同时复现两枚规范锚的 CKM 吗？ | 共同高度域穷举 5,763,811 个可行单元三元组，两个完整相容矩形的共同命中为零。两锚分别有 28 和 2 个单锚命中，强度根两两严格分离。连续相位读出有共同有理见证。 | [证明与见证](replay/ch39-equal-s3-height-ckm.md) · [有向证书](replay/ch39-equal-s3-height-ckm.json) · [Arb 复算](replay/ch39-equal-s3-height-ckm.py) |
| 两枚规范锚共用一份十九点壳与同一个 $S_3$ 符号等变偏移律，能同时复现 CKM 吗？ | 半径 609 内的 185,745 对不同偏移和全部退化情形均排除。固定见证最近的偏移对为 (314,452)，联合距离约 0.301027。完整相容集的联合距离严格大于 0.2852894。 | [证明与模型范围](replay/ch39-shared-s3-zero-shell.md) · [整数复算](replay/ch39-shared-s3-zero-shell.py) · [证书](replay/ch39-shared-s3-zero-shell.json) |
| 原三尺度六枚实际规范候选能同时给出自然味谱和 609 短线真空吗？ | 两枚外支均通过原全顶带容差，完整自然双素数筛均为空。固定正占据及任意相位的 609 路由在 93.49 纳周内仅容许 43.75 纳周以内的驻点。六枚均无规范、自然味三角色及局部真空的共同命中，表列等权模型均排除全局最低。 | [六枚闭合表](replay/ch39-six-actual-gauge-flavor-closure.md) · [有向证书](replay/ch39-six-actual-gauge-flavor-closure.json) · [Arb 复算](replay/ch39-six-actual-gauge-flavor-closure.py) |
| 十九态壳的等权字符在自由相位下能给足自然双源 CKM 相干模吗？ | 第 9,246,927,185 枚与 (29,443) 的全盒模平方严格在 (0.553, 0.576) 内。一壳、二壳半径皆不符，三壳的两种候选皆无相同边缘的运输表。四壳首次可达。第 17,407,131,733 枚与 (31,389) 一壳可达。 | [严格区间与见证](replay/ch39-equal-shell-coherence-modulus.md) · [有向证书](replay/ch39-equal-shell-coherence-modulus.json) · [Arb 复算](replay/ch39-equal-shell-coherence-modulus.py) |
| 原十九态壳能否用五步置换生成两枚自然双源的 CKM 味核？ | 两个有向全盒都排除一壳均匀置换迹。抽象五阶提升分别至少需 13 及 7 份独立块，两者均可与三坐标轮换对易。保留原壳边与弦长标签时根本没有非平凡五阶置换。 | [证明与模型边界](replay/ch39-nineteen-shell-permutation-gram.md) · [有向证书](replay/ch39-nineteen-shell-permutation-gram.json) · [Arb 复算](replay/ch39-nineteen-shell-permutation-gram.py) |
| 用原五步循环等变性提高物质曲率后，哪些实际 Wilson 角还能驻定？ | 所有光滑荷三等变自对偶联络在 93.49 纳周内有 $6.45261<F_A''<31.63857$。纯物质排除原六枚候选。固定真实素数 2、3 等权的完整 609 路由排除第 11,261,467,729 枚与两枚外支。 | [证明和范围](replay/ch39-c5-serre-curvature.md) · [有限有理壳及 Arb 复算](replay/ch39-c5-serre-curvature.py) |
| 热迹正性能够把原五塔的短线曲率下界提高多少？ | 51 点有理 Toeplitz 见证把全窗下界提高到 $7.18118$。逐热时正的放松族可低于 $11.65$。第 9,246,927,185 枚若能认证最短绕行 $\alpha_{v_1}\ge-0.107$，即可排除原 609 路由的角向驻定。 | [证明与模型范围](replay/ch39-c5-winding-toeplitz.md) · [复算](replay/ch39-c5-winding-toeplitz.py) |
| 第 8,533,062,591 枚实际零点能用双素数各自的三正振幅复现整张 1 TeV CKM 吗？ | 四个 1 TeV 参考角及独立质量平方差比 [0.000396, 0.000404] 的 32 个闭格全部严格内含，逐输入重选六振幅可精确重构，统一下界大于 0.00385。同编号原固定能标 26.6508 的全顶带规范极差小于 0.000360069。 | [全盒证书](replay/ch39-positive-prime-ckm-box.md) · [Arb 复算](replay/ch39-positive-prime-ckm-box.py) · [中央矩阵与模型边界](replay/ch39-independent-prime-clock-ckm.md) · [中央 Arb 复算](replay/ch39-independent-prime-clock-ckm.py) |
| 临界线素数幂能直接给出 CKM 的逐行振幅吗？ | 素数 2、3 的连续幂对角比至多 9，校准盒严格大于 28165.834。相邻比为连续幂给出最大素数至少 449（表 2 质量盒为 457），并将双素数跳幂限于步长 6，随后两节点递推排除 6。首尾非对角模排除任意有限素数支持和共同等步长。 | [证明和模型范围](replay/ch39-rh-prime-power-ckm.md) · [有理复算](replay/ch39-rh-prime-power-ckm.py) |
| 各素数各取等步长时，突破不相干味谱排除至少需要多强的跨源相干？ | 对任意正对角比较，完整 1 TeV CKM 角盒上的相对算子误差严格超过 0.296（校准质量比）或 0.309（表 2 质量比），两盒均容许表 2 公共基线窗。双源秩条件迫使零移量，两下界分别升为 0.304 和 0.317，且误差最优值恰等于归一化交叉协方差的模。 | [必要条件与证明](replay/ch39-rh-prime-power-coherence.md) · [有理复算](replay/ch39-rh-prime-power-coherence.py) |
| 素数 2、3 共用任意两个正整数幂距时能复现 1 TeV CKM 吗？ | 两套质量输入均只留下 (6,5)、(8,6) 两个对角区间重叠。首尾非对角模将两对全部排除，归一化的最近严格间隔分别大于 0.036129 和 0.018038。结论覆盖所有高度与正源权。 | [推导和范围](replay/ch39-rh-unequal-prime-power-ckm.md) · [逐格有理复算](replay/ch39-rh-unequal-prime-power-ckm.py) |
| 放开双源的正相干核和所有实高度，自然 Dirichlet 源能否拟合中央 CKM？ | 任意不同整数底均受轻列端点整数比约束。素数轻列锐距离约 3.1172948×10⁻⁶（19、653），整数约 5.3475079×10⁻⁸（16、776）。参考盒内另有自由高度的轻列精确交点。 | [证明与范围](replay/ch39-dirichlet-light-column.md) · [192 位 Arb 复算](replay/ch39-dirichlet-light-column.py) · [有向数据](replay/ch39-dirichlet-light-column.json) |
| 前 961 枚正零点在自然双素数相干模型中有多少 CKM 命中？ | 逐号重选素数对与正核时 444 枚可行，517 枚排除，未决为零。固定 (31,389) 可覆盖 43 枚，归一正核须随高度变化。 | [计数与范围](replay/ch39-natural-coherent-prime-first-961.md) · [逐号证书](replay/ch39-natural-coherent-prime-first-961.json) · [复算](replay/ch39-natural-coherent-prime-first-961.py) |
| 五枚实际零点的自然双素数连续幂，在任意正定相干核下能否复现 1 TeV CKM？ | 全部 9744 素数对与六排列；首枚对照及第 9,246,927,185、17,407,131,733 枚严格可行，第 8,533,062,591、11,261,467,729 枚排除，未决为零。高编号分别用 (29,443)、(31,389)。 | [逐号判定与重构](replay/ch39-natural-coherent-two-prime-five-zeros.md) · [有向证书](replay/ch39-natural-coherent-two-prime-five-zeros.json) · [Arb 复算](replay/ch39-natural-coherent-two-prime-five-zeros.py) |
| 固定两枚高编号自然双源见证，实际相邻零点的正权相位能否给出相干核？ | 两个完整相容盒都首次在中心半径 3 可达。七枚连续编号中，相对编号 (−3,−2,+3) 的三枚逐点取正权即可覆盖整盒。两组固定见证均排除最短窗内的任意两点支撑。 | [构造与范围](replay/ch39-adjacent-zero-coherent-kernel.md) · [有向证书](replay/ch39-adjacent-zero-coherent-kernel.json) · [Arb 复算](replay/ch39-adjacent-zero-coherent-kernel.py) |
| 同一自然双素数模型逐锚从固定编号窗口重建时，还会有正密度 Wilson 与味联合命中吗？ | 完整角盒下任意素数对须有实际高度跨度大于 $13/2000$。两组公开素数对的下界为 $143/5000$ 与 $77/2500$。固定半径时相对密度为零，RH 下只有有限枚锚能通过味盒。 | [谱界、计数与证明](replay/ch39-local-zero-kernel-width.md) · [有理复算](replay/ch39-local-zero-kernel-width.py) · [精确结果](replay/ch39-local-zero-kernel-width.json) |
| 局部编号窗逐锚生成味核时，有限高度段能留下多少命中？ | Cauchy–Binet 与相位弧给出全相位统一跨度下界 $0.0227$。CKM 轻列筛将 9,744 对缩至 54 对，统一下界提高到 $0.1455$。在 $(2^k,2^{k+1}]$、$H=3$，$k\ge 750$ 时计重成功比例小于一半，$k\ge 37383$ 时小于百分之一。固定两组素数对及四个半径的充分指数均可用分数复算。 | [有限证明](replay/ch39-dyadic-local-flavor.md) · [复算代码](replay/ch39-dyadic-local-flavor.py) · [精确结果](replay/ch39-dyadic-local-flavor.json) |
| 局部编号窗逐锚生成味核时，能否给出逐窗排除高度？ | 用冻结 RH 与显式零点计数误差，任意素数对在指数 $k_0=2^{96}$、高度 $2^{k_0}$ 起逐窗排除。固定 (29,443) 与 (31,389) 的指数分别为 $2^{44}$ 与 $2^{39}$。每个门槛均覆盖半径 3、4、9、609，开区间按重数计。 | [逐窗证明](replay/ch39-effective-local-flavor-tail.md) · [有理复算](replay/ch39-effective-local-flavor-tail.py) · [精确结果](replay/ch39-effective-local-flavor-tail.json) |
| 不拟合复相位和制备权，实际相邻零点的等权窗能复现双源 CKM 吗？ | 正相与共轭合计 2,974,360 段，命中 0，未决 0。 正相最近四角闭盒距离为 [0.000394833232, 0.000394833233] 弧度，共轭为 [0.000134209572, 0.000134209573] 弧度。 | [模型与排除余量](replay/ch39-equal-weight-zero-block-ckm.md) · [有向证书](replay/ch39-equal-weight-zero-block-ckm.json) · [Arb 复算](replay/ch39-equal-weight-zero-block-ckm.py) |
| 两枚高编号规范锚能否共用实际零点的相对编号权重？ | 已发表的固定 CKM 点对最小中心半径 4、最小支撑五枚。半径 3 排除固定点对。可从原两个相容闭盒选出一对点共用五枚零点。半径 2 对整直积严格分离。 | [共同权重与范围](replay/ch39-common-offset-ckm.md) · [向外区间](replay/ch39-common-offset-ckm.json) · [Arb 复算](replay/ch39-common-offset-ckm.py) |
| 两锚再共用对角源强比时，多少枚实际零点的中心窗足够？ | 最小半径 4。半径 3 对全部同强度 CKM 点严格分离，间隙大于 0.002792。取共同密度 1/25 和五枚偏移，两个锚均以精确质量差比 1/2500 通过完整闭盒。 | [解析消元与共同权重](replay/ch39-shared-strength-ckm.md) · [有向证书](replay/ch39-shared-strength-ckm.json) · [Arb 复算](replay/ch39-shared-strength-ckm.py) |
| 两枚高位 CKM 锚能否共用连续均匀的有向高度窗？ | 锚前与锚后各有严格通过的共同有理窗。任何可行共同窗总宽均在 (0.939076, 0.949228)，源强比平方根必须满足 $x_2-x_1>0.00287$。任意共同偏移概率律若同时命中，平均绝对偏移须大于 1.6769。 | [见证、排除与模型范围](replay/ch39-directed-height-ckm.md) · [有向证书](replay/ch39-directed-height-ckm.json) · [Arb 复算](replay/ch39-directed-height-ckm.py) |
| 两枚原 CKM 锚能否共用一次十九路径实高度壳？ | 共同源强平方 1/24；有理高度中心 1216.2192923、半宽 702.5938195 严格通过两枚完整盒及质量差比 ±1%。另一闭盒内存在唯一共同实参数根，使两枚质量差比精确为 1/2500。首正瓣精确比的共同源强排除间隙大于 0.0030。两组指定见证的实际最近零点舍入均使两锚失配。 | [构造与边界](replay/ch39-common-three-height-shell.md) · [严格证书](replay/ch39-common-three-height-shell.json) · [Arb 复算](replay/ch39-common-three-height-shell.py) |
| 两组共同十九路径实高度见证舍入到实际最近零点后，还能通过两锚的味谱吗？ | 十二处由全带计重和有向中点确定，精确质量根的整个闭盒给出固定编号。固定强度比 1/24 时四组质量相对偏差约为 −4.21%、+27.99%、−50.78%、+36.96%，四组都违反角盒。分别保留实际相位并重求精确质量比时，两锚的两个正强度根集也严格分离。 | [编号、误差与谱读数](replay/ch39-common-three-height-nearest.md) · [严格证书](replay/ch39-common-three-height-nearest.json) · [Arb 复算](replay/ch39-common-three-height-nearest.py) |
| 十九个等权微态送入七枚实际零点，能否命中两枚锚的 CKM 闭盒？ | 每锚穷举 177,100 个占数。两个锚分别有 3 个和 1 个命中，交集为空。逐一检查总数 1 至 19，首次命中分别在 13 和 19。 | [反演及模型条件](replay/ch39-nineteen-state-zero-occupations.md) · [完整命中和区间](replay/ch39-nineteen-state-zero-occupations.json) · [独立复算](replay/ch39-nineteen-state-zero-occupations.py) |
| 两枚锚共用同一七点占数，最少需要多少等权微态？ | 最小总数为 490，共同占数为 (241,97,79,0,0,0,73)。排除 1 至 489。十九态壳按乘积基数计，361 无解，6859 有 36 个共同占数。 | [证明与读数](replay/ch39-joint-integer-zero-occupations.md) · [有向证书](replay/ch39-joint-integer-zero-occupations.json) · [Arb 复算](replay/ch39-joint-integer-zero-occupations.py) |
| 十九态壳的置换符号律能否用实际零点产生两个高位双源 CKM 核？ | 七态强制留在锚点。两个全相容盒均在锚定圆盘之外，任意编号半径皆排除。半径 3 内即使允许任意反射等权，也严格排除两个盒。 | [证明与模型范围](replay/ch39-s3-sign-zero-coherence.md) · [有理证书](replay/ch39-s3-sign-zero-coherence.json) · [复算](replay/ch39-s3-sign-zero-coherence.py) |
| 极点滤波或全图 Gibbs 制备能否解除十九站的 CKM 相干障碍？ | 极点制备在七个强制锚站的质量至少为 $1/3$，一阶滤波达到。全温 Gibbs 的最小值在 (0.27867253630, 0.27867253633)。两者都严格超过两个实际锚的完整 CKM 盒允许上界。 | [证明与范围](replay/ch39-shell-laplacian-preparation.md) · [区间证书](replay/ch39-shell-laplacian-preparation.json) · [复算源码](replay/ch39-shell-laplacian-preparation.py) · [温度图谱](replay/ch39-shell-laplacian-preparation.svg) |
| 实际相邻零点的序号对称单调窗能否补足自然双源 CKM 相干核？ | 两个锚分别计重核对 1,219 枚正零点。所有半径至 609 的窗，其有向虚部绝对值分别小于 0.128189 和 0.199653。两种指数号都与完整相容核集合严格分离。 | [定向界与距离](replay/ch39-actual-zero-phase-windows.md) · [全前缀证书](replay/ch39-actual-zero-phase-windows.json) · [Arb 复算](replay/ch39-actual-zero-phase-windows.py) |
| 倒数 ζ 留数能否给两枚实际零点锚制备自然双源 CKM 核？ | 两段 2,438 条 ζ 导数复球都排除零。正相位下，对半径至 609 的全部序号对称单调基础包络，两锚距完整相容核集合分别严格大于 0.295937059519、0.007416290796。 | [证明与模型范围](replay/ch39-reciprocal-zeta-residue-ckm.md) · [有向区间](replay/ch39-reciprocal-zeta-residue-ckm.json) · [Arb 复算](replay/ch39-reciprocal-zeta-residue-ckm.py) |
| 显式公式的单零点振幅能把编号对称窗推入自然双源 CKM 相容集吗？ | 两锚各 1,219 枚计重零点。幅模和谱功率使相干量移动均小于 $1.252\times10^{-7}$。匹配分别要求正倍率比严格超过约 3.45957、2.53269。幂律 $|\rho|^{-k}$ 的整数指数绝对值至少分别为 9,918,096、13,959,881。 | [锐界与模型范围](replay/ch39-explicit-zero-amplitude-tilt.md) · [有向证书](replay/ch39-explicit-zero-amplitude-tilt.json) · [有理复算](replay/ch39-explicit-zero-amplitude-tilt.py) |
| 只保留编号镜像、取消单调性后，实际零点能否给出完整 CKM 相干核？ | 第 9,246,927,185 枚在 609 内全排除。第 17,407,131,733 枚在 379 首次命中，至 609 的可达部分由同一条支撑边切出。固定见证最少五枚零点，最大锚权约 0.08232218。 | [闭盒判据与支撑](replay/ch39-index-symmetric-zero-coherence.md) · [有向证书](replay/ch39-index-symmetric-zero-coherence.json) · [复算](replay/ch39-index-symmetric-zero-coherence.py) |
| 两枚规范锚的真实高度正对称窗能否产生完整 CKM？ | 各 1,217 个径向前缀的凸包沿虚轴严格分离，间隔大于 0.1768745、0.3016843。两种连续 Voronoi 裁边约定也分离，间隔大于 0.5320706、0.5745240。 | [证明与极值](replay/ch39-actual-height-ckm-windows.md) · [区间证书](replay/ch39-actual-height-ckm-windows.json) · [Arb 复算](replay/ch39-actual-height-ckm-windows.py) · [图谱](replay/ch39-actual-height-ckm-windows.png) |
| 两枚自然双素数源需要多大的正定整数相干核迹？ | 原 1 TeV 四角及质量平方差比闭盒内，(29,443) 主例最小为 200，(31,389) 对照为 552。两例在 609 内分别有 114、6 个核，单份十九态等权配对均无法精确生成。 | [证明与模型范围](replay/ch39-natural-integer-coherent-kernel.md) · [有向证书](replay/ch39-natural-integer-coherent-kernel.json) · [Arb 复算](replay/ch39-natural-integer-coherent-kernel.py) |
| 两枚最小迹整数相干核最少需要几个高斯整数通道？ | 第 9,246,927,185 枚的 (29,443) 核最少 3 路，最优路径系数 7。第 17,407,131,733 枚的 (31,389) 核最少 2 路，最优路径系数 15。保留同一零点的有号味谱。 | [手算与模型范围](replay/ch39-gaussian-integer-coherent-channels.md) · [整数证书](replay/ch39-gaussian-integer-coherent-channels.json) · [复算](replay/ch39-gaussian-integer-coherent-channels.py) |
| 两源各取等距素数幂，五枚实际零点有共用幂对吗？ | 4,860 个新增幂对含 84 个同底不同幂。新增三个见证，其中一对是 (23,529)。五枚编号合计六个可行幂对，跨编号交集均为空。 | [全域判定](replay/ch39-natural-coherent-prime-powers-five-zeros.md) · [有向证书](replay/ch39-natural-coherent-prime-powers-five-zeros.json) · [Arb 复算](replay/ch39-natural-coherent-prime-powers-five-zeros.py) |
| 第 2,852,211,511 枚实际零点容许独立整数步长的两列 CKM 吗？ | 14,520 对异素数幂及 84 对同素数不同幂的全部排列均排除。唯有 (3³,487) 通过轻列分量筛，其 CP 相位距闭盒至少 0.021662943080727 弧度。 | [严格证明](replay/ch39-outer-zero-prime-power-ckm.md) · [有向证书](replay/ch39-outer-zero-prime-power-ckm.json) · [Arb 复算](replay/ch39-outer-zero-prime-power-ckm.py) |
| 两枚高位自然双素数见证各自固定核以后，完整 1 TeV 味盒允许哪些相位？ | 有号相位 $\phi=-\gamma\log(q/p)$ 全圆各有恰一条闭弧。(29,443) 的弧宽约 0.00675417349367，(31,389) 约 0.00158221275981。四端点均单约束，提供有理内外弧与双向高度容差。原全相位分类逐相位反演核，此处两组核各由实际高度设定一次。 | [整圆证明](replay/ch39-frozen-two-prime-ckm-phase-arcs.md) · [有向证书](replay/ch39-frozen-two-prime-ckm-phase-arcs.json) · [Arb 复算](replay/ch39-frozen-two-prime-ckm-phase-arcs.py) |
| 在两个原规范角闭窗内，固定自然双素数核后，最早哪枚实际零点同时通过质量差比及四项 CKM？ | 中支 (29,443) 的首枚是 9,246,927,185，低支 (31,389) 的首枚是 17,407,131,733。两支更早的同核样本外命中和未决均为零。更早的两个已验规范流对照进入原角窗，五项味读数逐项出窗。 | [首返、范围和复算](replay/ch39-frozen-natural-coherent-kernel-first-return.md) · [逐段证书](replay/ch39-frozen-natural-coherent-kernel-first-return.json) · [30 路核对](replay/ch39-frozen-natural-coherent-kernel-first-return-runners.json) |
| 两个固定自然双素数核在标定后、截至高度 $10^{10}$，还能同时进入原 Wilson 角闭窗与五项味盒吗？ | 中支 (29,443) 和低支 (31,389) 均无样本外联合命中或未决。闭绕数从各自标定绕数起覆盖两种符号，并扫到 88,612,071。同绕数中的较大编号仍在样本中。 | [样本外范围和读数](replay/ch39-frozen-natural-two-prime-post-calibration.md) · [逐段复算](replay/ch39-frozen-natural-two-prime-post-calibration.json) · [30 路核对](replay/ch39-frozen-natural-two-prime-post-calibration-runners.json) |
| 两个固定自然双素数核分别与原 Wilson 角窗同时命中的长期比例是多少？ | 计重正 ζ 零点上，中支约 $8.59968\times10^{-15}$，低支约 $6.04361\times10^{-15}$。两支共享同一差钟时交集为空。给出严格正的有理包围、倒数、稳定首钟门与 $N(10^{10})$ 的 Haar 体积换算。 | [密度证明](replay/ch39-frozen-kernel-wilson-density.md) · [可执行复算](replay/ch39-frozen-kernel-wilson-density.py) · [有理证书](replay/ch39-frozen-kernel-wilson-density.json) |
| 两枚实际零点的自然 CKM 核若直接给出 609 路由占据，还能在自身 Wilson 角驻定吗？ | 全闭盒占据分别包在 [0.03853393, 0.04022508] 与 [0.03883114, 0.04024397]。指定平坦壁两枚皆不驻定。光滑 C5 联络若恰好驻定，第 9,246,927,185 枚的短线曲率严格为正，第 17,407,131,733 枚严格为负。 | [耦合假设、固定见证与闭盒](replay/ch39-ckm-density-609.md) · [有向证书](replay/ch39-ckm-density-609.json) · [Arb 复算](replay/ch39-ckm-density-609.py) |
| 第 9,246,927,185 枚的等权 (29,443) 复钟能选出自由 Wilson 短线的全局真空吗？ | 若候选驻定，自由短线的 +10.5 纳周试探角更低至少 5.537253×10⁻¹⁸，且该试探角在原中支固定尺度的规范极差超过 0.08504126。指定平坦壁的零角也比候选低。 | [证明和范围](replay/ch39-flavor-pair-609-vacuum.md) · [有向证书](replay/ch39-flavor-pair-609-vacuum.json) · [Arb 复算](replay/ch39-flavor-pair-609-vacuum.py) |
| 同一 (29,443) 候选若驻定，能否在整个中支闭环带达到严格最低？ | 在固定联络下，6.718–6.900 纳周的整个绝对角闭带以该候选为唯一最低。负支曲率严格大于 0.72478，正支能差严格大于 1.585065×10⁻¹⁸。固定能标 26.6508 的全顶带通过域含 6.782–6.867 纳周，两侧另有排除。 | [闭环带与固定尺度的区别](replay/ch39-flavor-pair-609-annulus.md) · [有向证书](replay/ch39-flavor-pair-609-annulus.json) · [Arb 复算](replay/ch39-flavor-pair-609-annulus.py) |
| 第 9,246,927,185 枚的实际 CKM 占据能同时给自然味谱和 609 全局最低吗？ | 整个占据闭盒内，若候选驻定，$+1$ 纳周严格更低，向外能差为 [-8.290683, -8.068621] （$10^{-18}M_0^4$）。四枚原规范候选在该耦合下全部排除。 | [闭盒证明](replay/ch39-ckm-density-609-vacuum.md) · [有向证书](replay/ch39-ckm-density-609-vacuum.json) · [Arb 复算](replay/ch39-ckm-density-609-vacuum.py) |
| 同一实际零点的自然味源也用作 609 等权路由时，短线能否形成局部真空？ | 指定整周壁上两枚向外总斜率均为正。原光滑族的刚度带容许两枚的驻定条件。第 9,246,927,185 枚若驻定，短线二阶导数大于 1.41368529。第 17,407,131,733 枚若驻定，短线二阶导数小于 −6.67691043，排除局部真空。 | [同号同素数的条件与原规范读数](replay/ch39-flavor-pair-609.md) · [有向证书](replay/ch39-flavor-pair-609.json) · [Arb 复算](replay/ch39-flavor-pair-609.py) |
| 三只固定自然素数钟能给四枚原规范候选同一味谱吗？ | 任意高度重选核时，中央 CKM 与非简并正谱的最小自然源数为三。固定同一正定核、基线与归一化后，四个源体积互异。零基线下任意两枚都无法同时进入 1 TeV Table 2 下型绝对区间。正基线得到逐对临界值和重标比。 | [推导与边界](replay/ch39-three-fixed-prime-volumes.md) · [有向证书](replay/ch39-three-fixed-prime-volumes.json) · [复算](replay/ch39-three-fixed-prime-volumes.py) |
| 自然双源的三组实际 CKM 见证能否只用算术相位与实相干核？ | 固定两源常数项为正实 1，三个四角闭盒共检查 41,943 格。所有相容点的相位不变量严格小于 −0.22318，未决为零。最低编号对照最接近零，有理内点给出约 −0.223683153。 | [全盒判定](replay/ch39-natural-two-source-cp-phase.md) · [有向数据](replay/ch39-natural-two-source-cp-phase.json) · [Arb 复算](replay/ch39-natural-two-source-cp-phase.py) |
| 共用正整数起点时，同一零点的自然双素数幂能配实正定 CKM 核吗？ | 三组最小起点依次为 267、288、78，首次交叉项均严格为正。完整四角闭盒排除更早起点，609 以内三组命中集合两两不交。 | [证明和范围](replay/ch39-shifted-prime-power-real-ckm.md) · [有向证书](replay/ch39-shifted-prime-power-real-ckm.json) · [Arb 复算](replay/ch39-shifted-prime-power-real-ckm.py) |
| 共同正高度窗的反射不对称至少多大才能复现三个自然双源 CKM 核？ | 完整四角闭盒的最小反射总变差分别严格超过 0.2236383832、0.7300545927、0.6155399606。三个有限高度窗给出各自距下界小于 0.00001 的可行上界。 | [锐界与高度构造](replay/ch39-natural-two-source-reflection-tv.md) · [有向数据](replay/ch39-natural-two-source-reflection-tv.json) · [Arb 复算](replay/ch39-natural-two-source-reflection-tv.py) |
| 原十九态贝伦德壳的三角色能产生两枚规范候选所需的 CKM 相干吗？ | 第 9,246,927,185 枚全盒到原角色三角形的距离大于 0.0563485，排除这条正权生成律。第 17,407,131,733 枚全盒可用三角色正权实现，普通等重恒模的 462 张双边配对表均不命中。 | [源核不变量、全盒界与证明](replay/ch39-nineteen-shell-source-coherence.md) · [逐格区间及整数表计数](replay/ch39-nineteen-shell-source-coherence.json) · [Arb 复算](replay/ch39-nineteen-shell-source-coherence.py) |
| 自然幂幅允许双素数跨源相干时，哪些素数与相位通过完整 CKM 盒？ | 六种指数排列中仅平方幂、一次幂、常数分配给 $u,c,t$ 可行。274 对乘积候选中有 35 对留下正长度闭弧，未决为零。每个可达相位上的正定核由目标 CKM 与独立质量谱反演。RH 与零点相位等分布给出每对的渐近密度。 | [全相位证明](replay/ch39-coherent-prime-ckm.md) · [Arb 复算](replay/ch39-coherent-prime-ckm.py) · [有向索引](replay/ch39-coherent-prime-ckm.json) · [研究图](replay/ch39-coherent-prime-ckm.svg) |
| 固定第 8,533,062,591 枚和原素数角色，六正整数振幅最小可多大？ | 通过同一 1 TeV 五维闭盒的最小最大系数为 2483，见证为 $A=(10,50,342), B=(11,107,2483)$。$K\le609$ 的整数筛无候选。在 $K\le2719$ 的 340,186 组终筛候选中，236 组通过，未决为零。 | [整数证明与范围](replay/ch39-integer-prime-clock-ckm.md) · [Arb 复算](replay/ch39-integer-prime-clock-ckm.py) |
| 固定第 2,852,211,511 枚的两素数相位，放开逐行幅值后可否兼得五项味读数与外支规范交汇？ | 旧整数只有两角过窗且有号 J 为负。固定 (2,3) 与原相位方向，六个正实幅值精确到达中心，闭盒最小最大整数系数为 1293，唯一见证 A=(6,57,1293)、B=(5,25,232)。规范交汇另调顶初值和尺度，同编号原自然连续幂及 609 真空仍排除。 | [单锚证明与范围](replay/ch39-2852211511-two-prime-ckm.md) · [有向证书](replay/ch39-2852211511-two-prime-ckm.json) · [Arb 复算](replay/ch39-2852211511-two-prime-ckm.py) |
| 固定同号 ζ 零点、两素数绝对钟与原 609 路由，高 Wilson 正绕行能选择外支角吗？ | 等权 k≤5 力不足。全部正整数中，等权只剩 4353092–4353095、按该号整数幅值的列平方占据只剩 3–10 通过短线全局真空必要筛。指定平坦壁全排。光滑联络仍需直接认证逐号刚度。 | [论证与复算](replay/ch39-2852211511-609-winding.md) · [数值证书](replay/ch39-2852211511-609-winding.json) |
| 固定素数 (2,3)、原行字符和相位方向，七枚实际编号各自容许任意非负实味幅时，哪些通过完整五维闭盒？ | 恰有两枚可行、五枚排除、零未决。第 9,246,927,185 枚观测侧有向余子式上界小于 −6.29×10⁻⁸，源侧剩余 20 格的因子下界大于 0.6507，含南极边界亦排除。两组整数见证分别由第 2,852,211,511 枚和第 8,533,062,591 枚重算通过。 | [证明与范围](replay/ch39-seven-anchor-oriented-triangle.md) · [Arb 复算](replay/ch39-seven-anchor-oriented-triangle.py) · [有向证书](replay/ch39-seven-anchor-oriented-triangle.json) |
| 固定素数 (2,3) 后，沿整圆重选非负幅值可通过多少相位？ | 完整 CKM 四角和 ρ 闭盒的已证可行弧长为 2.590，排除弧长为 2π−2.662，四处反射边界带共余 0.072 弧度。逐编号重选的渐近比例在 41.221130% 至 42.367046%，任一固定形状至多 21.183523%。 | [证明与范围](replay/ch39-free-two-prime-phase-circle.md) · [有向证书](replay/ch39-free-two-prime-phase-circle.json) · [Arb 复算](replay/ch39-free-two-prime-phase-circle.py) |
| 原 (2,3) 相位和行字符下，共用六个非负实味幅能同时过两枚零点的完整五维盒吗？ | 第 2,852,211,511 枚与其余六枚逐对全排，容许逐锚正谱尺度及公共平移。七枚共 21 对，19 对排除，两对待判。与第 8,533,062,591 枚的有号 CP 余量大于 0.2627145。 | [闭盒推导和逐对表](replay/ch39-shared-two-prime-ckm.md) · [有向证书](replay/ch39-shared-two-prime-ckm.json) · [Arb 复算](replay/ch39-shared-two-prime-ckm.py) |
| 固定最小整数双源，中支规范角和完整 1 TeV 味盒在百亿高度有几枚实际共同零点？ | 覆盖前 32,130,158,315 个计重正编号。原标定 8,533,062,591 通过，其后无独立命中。筛后实际零点 1 枚，未决为零。 | [编号、余量与范围](replay/ch39-integer-prime-wilson-prefix.md) · [有向证书](replay/ch39-integer-prime-wilson-prefix.json) · [复算](replay/ch39-integer-prime-wilson-prefix.py) |
| 双素数质量与 CP 固定后，完整 609 路由选出哪个 Wilson 真空？ | 同一固定联络上，高振幅支全圆根在 6.87357–6.87362 纳周，全顶带共同能标约 3.7558851 × 10¹⁴ GeV，极差小于 0.00077432。低支根在 0.0000817165–0.0000817168 纳周，整个物理窗的极差大于 0.76949898。高支取联合约束最低能。新根盒到高度 10¹⁰ 的八个整数带计数全零。 | [推导与范围](replay/ch39-mass-cp-routed-vacuum.md) · [Arb 复算](replay/ch39-mass-cp-routed-vacuum.py) · [有向证书](replay/ch39-mass-cp-routed-vacuum.json) |
| 任意多个正相位源共用三个不等振幅能否匹配下型质量与 CKM？ | 指定模型层级 0.000396–0.000404 与表 2 自身质量比盒分别认证。中间 c,t 的唯一归一相关移量为正，与半正定冲突。中间 u 的移量分别严格低于 -0.000783、-0.000633，而表 2 最轻平方质量除以谱宽小于 9.687×10⁻⁷，故公共移量非负时六排列皆失败。允许负移量时中间 u 有三个自由正相位原子的精确分解。 | [充分性证明、模型边界及复算](replay/ch39-common-amplitude-prime-clock.md) · [Arb 证书](replay/ch39-common-amplitude-prime-clock.py) |
| 两支质量与 CP 选角在同一实际零点上能满足精确相对相位吗？ | 正、负支采用各自闭窗，高度 \(10^{12}\) 内的 23 个连续候选全部由 Arb 排除。两支的全符号首次连续高度分别约为 \(9.2082\times10^9\)、\(1.7167\times10^{14}\)，均非零点。固定相对相位扰动 \(\pm10^{-6}\) 周时，\(10^{10}\) 内 1,413 个候选盒也全部排除。 | [推导与复算直推](replay/ch39-mass-cp-short-angle-height-screen.md) · [精确证书](replay/ch39-mass-cp-short-angle-height-screen.json) · [定宽证书](replay/ch39-mass-cp-short-angle-height-screen-perturbed.json) |
| 质量差比与有号 CP 均放宽 ±1% 后，两支选角还能在同一实际零点命中吗？ | 给定模型盒，低幅 0.00007–0.000095 纳周、高幅 6.85–6.95 纳周，两角号与两相位号的 29,735 个百亿高度闭盒全部排除。固定 609 背景、允许共同旋转时，两闭窗也包含全模型盒各支的唯一最小绝对角。 | [证明与适用范围](replay/ch39-tolerant-mass-cp-wilson.md) · [百亿证书](replay/ch39-tolerant-mass-cp-wilson.json) · [十亿证书](replay/ch39-tolerant-mass-cp-wilson-billion.json) · [极小证书](replay/ch39-tolerant-mass-cp-wilson-dynamics.json) · [复算](replay/ch39-tolerant-mass-cp-wilson.py) |
| 同一高度的素数 2、3 相对钟怎样同时限制下型层级、CP 与规范角自由能？ | 正双投影消元至三次式。模型输入 $\rho=1/2500$、$J=3/100000$ 恰有两个可行余弦。609 角盒的每源同角自由能差分别大于 $6.265664082615344\times10^{-18}$ 和 $3.4124202864596\times10^{-20}$。高度至 $10^{10}$，八支整字计数排除同高度联合命中。 | [推导和适用范围](replay/ch39-two-prime-mass-cp-routing.md) · [有向证书](replay/ch39-two-prime-mass-cp-routing.json) · [复算](replay/ch39-two-prime-mass-cp-routing.py) |
| 相同十九点壳的三个字符能否用实际双素数相位产生夸克 CP？ | 指定双秩一投影时，第 8,533,062,591 枚给出 $\lvert J\rvert\in(0.04494806,0.04494807)$。$z\ne1$ 时最轻下型列恒有两个等模分量，较 1 TeV 参考窗的最大单项模偏差严格大于 0.107。正温相位最优处最轻下型谱二重简并。 任意多个实权非相干等幅投影使整张 CKM 模矩阵有两条相等行。任意上型行排列后最大单项模偏差严格大于 0.374191310。 | [推导、相对与绝对相位误差及复算](replay/ch39-three-character-prime-clock-cp.md) · [任意相位数、全矩阵区间与破缺阈值](replay/ch39-three-character-antiunitary-ckm.md) |
| 固定编号和中央 CKM 时，正的双素数逐行振幅有几套？ | 第 8,533,062,591 枚、素数 2,3、字符 0,1,2。全域两根只有一根允许严格正振幅，另一根要求中间行反号。三行幅比两两不同，六幅度对五项无量纲输入和谱宽局部可逆。 | [全域证明及幅比](replay/ch39-central-ckm-amplitude-exhaustion.md) · [闭盒树复算](replay/ch39-central-ckm-amplitude-exhaustion.py) |
| 固定同一实际零点反演的六个正振幅后，质量和 CP 能区分其它规范合格编号吗？ | 三个留出质量比偏离中央值约 64.19%、38.11%、14.24%。前两枚有号 CP 为负，第三枚为正且低于 1 TeV 四角盒导出的有号 CP 区间。 全圆质量比严格随相位余弦下降，精确质量与有号 CP 选出一个相位，等距候选高度的真实零点命中另证。 | [两通道证书、留出与范围](replay/ch39-frozen-prime-amplitude-holdouts.md) · [Arb 复算](replay/ch39-frozen-prime-amplitude-holdouts.py) |
| 冻结六振幅后，哪个实际正零点最早同时落入中支 Wilson 角盒和质量比盒？ | 覆盖绕数 0–25,101,755，四个闭窗共 668,564 个候选，唯一命中是第 8,533,062,591 枚标定零点，未决为零。 | [闭盒证书与模型范围](replay/ch39-first-gauge-angle-mass-return.md) · [Arb 复算](replay/ch39-first-gauge-angle-mass-return.py) |
| 若每个素数源的逐行振幅可独立取非负值，预置一处源零点后能否实现下型 CKM？ | 自由相对相位可精确复现 1 TeV 中央矩阵。固定实际钟后，六枚已有规范窗的编号全部排除。第 8,533,062,591 枚距三处零位置的全部支至少 0.03324801095208 周。最接近的第 9,246,927,185 枚仍差逾 0.00140748770807 周。 | [充要条件与区间证书](replay/ch39-two-prime-schur-ckm.md) · [Arb 复算](replay/ch39-two-prime-schur-ckm.py) |
| 完整 609 路由能否与中性磁线稳定同一个半径和 Wilson 角？ | 指定截断中，壁上一次标定 \((a,c)\) 后，在 6.899–6.8995 纳周角盒得正真空能严格联合局部极小，归一半径 Schur 补 \(>0.00034385\)。同系数的充分邻壁固定联络保留正极小。原规范流在移动半径盒的共同能标上全顶带极差 \(<0.000736\)。 | [证明与模型范围](replay/ch39-finite-routed-radion.md) · [Arb 复算](replay/ch39-finite-routed-radion.py) · [研究图](replay/ch39-finite-routed-radion.png) · [下载包](ch39-omega-math-replay.zip) |
| 同一微温下，609 整路由的两个力读数需要多少普通等权态？ | 在角盒左端的 $x$ 和 $x/2$，同一每标记归一 $N=12789$，两力各用闭容差 $0.001$，精确最小维数为 $\lfloor we^{w+1}+w(w+1)^2\rfloor+2$，是首十二位为 133570406332、末十二位为 831058884653 的 421 位整数，约 $1.3357040633\times10^{420}$。两能级达到，谱由两读数选取。 | [完整整数与证明](replay/ch39-two-force-minimum-ordinary-trace.md) · [1690 位 Arb 复算](replay/ch39-two-force-minimum-ordinary-trace.py) · [任意维的一维极值判据](replay/ch39-routed-two-reading-state-bound.md) |
| 同时要求对数迹读数时还有什么维数限制？ | 同一归一的两个对数迹各容许 $0.001$ 时，$\log_{10}D>405.24659$。同点对数迹与力各容许 $0.001$ 时，$\log_{10}D>830.37190$。 | [熵界与适用范围](replay/ch39-finite-routing-dimension-stability.md) · [Arb 复算](replay/ch39-finite-routing-dimension-stability.py) |
| 609 整路由的两力能区分独立十九态壳和配对壳吗？ | 两力各容许 $0.001$，普通等重迹至少需 742 个独立十九态因子。整体固定 609 个位点时，193 个不相交双点块不足，194 个双点块加 221 个单点块达到两个闭窗。双点构造用对角乘积投影。 | [全维极值证明与范围](replay/ch39-nineteen-state-two-force-blocks.md) · [Arb 复算](replay/ch39-nineteen-state-two-force-blocks.py) · [下载包](ch39-omega-math-replay.zip) |
| 609 的两力需要多少独立占据模？ | 等距等重有限阶梯至少 1920 模。1920 个 249 层模达到两窗，每模至多 248 层则 1920 模不足。二层费米占据需 4618 模。普通迹维数和四维轻场物种各按其定义计数。 | [证明及范围](replay/ch39-finite-occupation-two-force.md) · [Arb 复算](replay/ch39-finite-occupation-two-force.py) · [研究图](replay/ch39-finite-occupation-two-force.svg) |
| 有限路由后的完整迹还能由一个十九态温比复现吗？ | 每源预算 $M$ 时，归一化前的整数迹次数为 $21M^2$，正有理输入可精确求力。在任一开区间，十九态单温势都无法复现该力。$M=609$ 匹配一阶后的二阶差为 $1150920/4851240379$。原弧恢复界给出全有限预算的粗极小角盒。 | [整数迹、单温排除与弧角范围](replay/ch39-finite-routing-integer-trace.md) · [有理复算](replay/ch39-finite-routing-integer-trace.py) |
| 十九态的各源预算允许自由分流时，等分能由有限谱推出吗？ | 系数一的路由相对熵与谱宽收缩使任意相位在参考半径的 6.8 纳周带内都有唯一 $P_{ba}=1/29$。有限等概标记与每汇壳复本的配分对所有标记数 $N$ 都有单侧误差界。 | [判据与制备](replay/ch39-free-source-routing.md) · [有理证书与穷举](replay/ch39-free-source-routing.py) |
| 固定联络时，前 32,130,158,315 个计重实际正零点距 609 连续全圆最优至少多远？ | 原差钟、素数 2 和 3 等权、全短线角上，每源无量纲自由能差严格大于 $1.1257436\times10^{-21}$。16 个弦闭盒接上局部曲率与连续远区证书。 | [证明](replay/ch39-609-prefix-circle-gap.md) · [证书](replay/ch39-609-prefix-circle-gap.json) · [复算](replay/ch39-609-prefix-circle-gap.py) · [研究图](replay/ch39-609-prefix-circle-gap.png) |
| 固定六振幅与精确味读数后，任意编号能在中支规范窗形成 609 短线真空吗？ | 在原整周壁与充分邻壁，整个 6.718–6.90 纳周闭窗、所有共同相位和两个角号均有 $K_{\rm req}<16.9$，向外斜率大于 $8.81\times10^{-9}$。减小绝对角降低势。 | [推导与范围](replay/ch39-frozen-prime-609-middle-slope.md) · [有向证书](replay/ch39-frozen-prime-609-middle-slope.json) · [Arb 复算](replay/ch39-frozen-prime-609-middle-slope.py) |
| 在同一实际零点固定素数 2、3 的绝对相位，四枚原规范候选能在自身 Wilson 角驻定吗？ | 固定壁四枚皆无驻点。第 11,261,467,729 枚对所有允许的光滑联络要求负刚度。其余三枚要求约 9.071750935、8.278996895、8.310082427，若实际联络给出所需值，短线二阶导数仍严格为负。第 8,533,062,591 枚有两列全正的实际相位 CKM 中央值见证。 | [力、局部稳定性与 CKM 构造](replay/ch39-actual-phase-609-stiffness.md) · [有向证书](replay/ch39-actual-phase-609-stiffness.json) · [Arb 复算](replay/ch39-actual-phase-609-stiffness.py) |
| 固定壁 609 模型的有限前缀能差能否给出实际编号上界？ | 复核九枚已编号零点的实际双素数绝对相位和完整路由势。第 72,129,444 枚给前 32,130,158,315 枚的能差上界 \(4.93115408\times10^{-17}\)。第 17,407,131,733 枚同时通过固定壁全顶带共同规范容差，并在指定双投影中有非零 CP。 | [推导和适用范围](replay/ch39-routed-actual-zero-trial.md) · [证书](replay/ch39-routed-actual-zero-trial.json) · [复算](replay/ch39-routed-actual-zero-trial.py) |
| 实际零点距十九态最优自由能有多远？ | 高度至 10¹⁰、非零角至 20 纳周，707 个双素数候选盒全部排除，至少一个相位误差严格大于 0.001 周。609 角盒的等权双素数自由能每源差严格大于 1.1257 × 10⁻²¹。有限路由下界与复本数无关。 | [推导与适用范围](replay/ch39-routed-two-prime-energy-gap.md) · [逐盒证书](replay/ch39-routed-two-prime-energy-gap.json) · [复算](replay/ch39-routed-two-prime-energy-gap.py) |
| 全高度的居中 Poisson 制备保留多大的 609 路由相对能差？ | 高度至 $10^{10}$ 的计重正编号在短线全角均有 $G>1.1257\times10^{-21}$。全编号平均严格超过 $1.1256999817905\times10^{-21}$，近最优样本质量小于 $1.617614666\times10^{-8}$。任意外层正温均有严格正界，低温极限为零。 | [推导与标定范围](replay/ch39-routed-poisson-annealing.md) · [有向证书](replay/ch39-routed-poisson-annealing.json) · [复算](replay/ch39-routed-poisson-annealing.py) |
| 汇平移作规范商后，再取中性或二次角色会移走短线真空吗？ | 两种归一配分的相对扰动均小于 $27(19^{609})^{-14}$。两者仍在 6.899–6.8995 纳周取得唯一的最小绝对角，同一共同能标的全顶带极差仍小于 0.000736。二次扇区容许一条与原角作用相容的正手征内部核。 | [证明与模型范围](replay/ch39-routed-affine-vacuum.md) · [整数、全圆及规范流复算](replay/ch39-routed-affine-vacuum.py) |
| 609 路由保留全源普通迹、残余角色和恰三个同手征零模需多少维？ | 固定的 $29^{12788}19^{17660}$ 维族保留 21 源全部普通归一热迹及平移商的 $C_{28}$ 扭迹。对齐线的普通迹已给锐下界。唯一奇块仍是 $J^*$ 的二次字符，可配出一个正手征内部核，标准偶积有三条。若要求热 Hamiltonian 扣掉基线后等于内部 Dirac 的平方，最小迹实现的基态重数下界已有 22,319 位。 | [证明与范围](replay/ch39-routed-translation-quotient.md) · [整数证书](replay/ch39-routed-translation-quotient.json) · [图](replay/ch39-routed-translation-quotient.svg) · [复算包](ch39-omega-math-replay.zip) |
| 完整有限取迹能让十九态壳同时选出短线 Wilson 角和共同规范能标吗？ | 在指定整周平坦壁或充分靠壁的固定联络上，21 源、29 汇、每源每汇重数 609 的退火路由，选出 6.899–6.8995 纳周的唯一全局极小绝对角。原两圈流在该角盒内的逐顶最优极差介于 0.0005 与 0.00075。同一能标约 3.7558851 × 10¹⁴ GeV 在全顶带上给出极差小于 0.000736。609 经多种重数考察后选定。 | [有限配分、全圆与规范流证书](replay/ch39-finite-routed-wilson-trace.md) · [Arb 复算](replay/ch39-finite-routed-wilson-trace.py) |
| 两处热迹力的 \(10^{-3}\) 读数能唯一保留 609 的窄角根吗？ | 不能。观察两点后选的两能级普通等重迹在两处力的绝对误差分别为 0.0008554 与 0.0009545，且只需两能级。此反例的普通迹维数为 \(1+10^{421}\)。代入原物质势后，替代迹在原窄盒 \(6.8990\)–\(6.8995\) 纳周上严格递增，宽窗内唯一的极小绝对角落在 \((6.882575,6.882577)\) 纳周；共同能标在该新盒仍给规范极差小于 0.00076。 | [两力辨识力反例与有限证书](replay/ch39-609-two-force-identifiability.md) · [复算](replay/ch39-609-two-force-identifiability.py) |
| 609 壳真空的短线标量能直接充当希格斯吗？ | 极小角盒上 $H^{\prime\prime}>2.7134$。单位荷 Maxwell 单坐标截断在 $M_{\rm KK}=2\times10^{16}$ GeV 时，要使树级质量不超过 130 GeV，须有 $g_q<5.581\times10^{-15}$。短线内分量是 SM 单态。 | [归一、质量界与复算](replay/ch39-finite-routed-wilson-maxwell-mass.md) · [质量界图](replay/ch39-finite-routed-wilson-maxwell-mass.svg) |
| 609 完整有标号有限路由能否与几何三核共用通常偶传播积？ | 保留汇循环对称及奇自伴内部 Dirac 时，29 个字符各有奇数核维，积核至少 87。净指标为 3 时最小正负核为 45/42。直接开方对齐微观 Hamiltonian 会产生更大的最低态核。循环商保留归一热迹，原十九点壳有单核等变 Dirac 正对照。 | [书面证明与边界](replay/ch39-routed-shell-chiral-kernel.md) · [整数复算](replay/ch39-routed-shell-chiral-kernel.py) |
| 保留普通有标号路由并要求全汇置换等变，内部 Dirac 核最少多大？ | 三个模型参数取 29 汇、21 源和 609 重数时，自由分次的锐核为 22,406,631,069,732,323 维。内部指标 +1 的锐核多 16 维。核若只含正手征，其指标至少为原锐核维数。 | [证明与适用范围](replay/ch39-full-receiver-dirac-kernel.md) · [整数复算](replay/ch39-full-receiver-dirac-kernel.py) · [模 29 图](replay/ch39-full-receiver-dirac-kernel.svg) |
| 609 壳上的带荷四维伴随场与原规范窗兼容吗？ | 每汇壳配一份指定超荷单态时共 17,661 份。质量在 [4.00,4.10] × 10¹⁴ GeV 时整个物理窗的规范极差大于 0.15。在 [9.30,9.32] × 10¹⁴ GeV 时旧尺度失败，另一共同尺度的极差小于 0.000586。质量至少 1.10 × 10¹⁵ GeV 时旧尺度的极差小于 0.000911。 | [模型与包围](replay/ch39-routed-shell-charged-threshold.md) · [研究图](replay/ch39-routed-shell-charged-threshold.svg) · [Arb 复算](replay/ch39-routed-shell-charged-threshold.py) |
| 放开 21 源的独立 Wilson 角与素数相位后，29/21 的有限壳真空是否稳定？ | 均衡输运的 log-trace 凸性给出全域每源下界，镜像振幅相同故固定半径有 2^21 个带标记全局极小配置。K7 四关联网络的 Gram 谱为 21/29、2009/3364（6）、441/841（14）。共同半径非退化局部极小由原证书提升，独立规范副本与共享规范场仍需物理匹配。 | [证明与范围](replay/ch39-independent-source-word-gibbs.md) · [有理及 Arb 复算](replay/ch39-independent-source-word-gibbs.py) |
| 开放规范带怎样对实际零点编号赋予 Gibbs 质量？ | 等权标签配分在每个正温标发散。居中泊松制备下最大质量必达。原相对势取宽度 1/2 和标签温标 $M^4\tau$ 时，最高分搜索限于高度 170 亿以下。低温时所有最大质量编号离开任意固定前缀。 | [书面证明、有限截止和 Arb 复算](replay/ch39-c3-poisson-map.md) |
| 五条方线能补足六场辅助 Wilson 角并消去经典形状应力吗？ | 六种完整赛程均将三角读出从秩 15 提至 20。四维平移商上，每个允许的单位方线末角目标恰有两支整数提升。固定单位磁度数与原自旋 0011 时，每条三角线的锐利重数为 24。六赛程各八支的 20 维角 Hessian 在 24 份时正定，23 份时各有有理下降方向。等权五方线的经典 Maxwell 形状应力为零。 | [锐阈值证明](replay/ch39-square-lines-wilson-threshold.md) · [区间与有理复算](replay/ch39-square-lines-wilson-threshold.py) · [原整数读出](replay/ch39-square-lines-wilson-isolation.md) |
| 六个 $U(1)$ 能否让十条短磁线同时选择半周？ | 固定体积的经典平方和在五步形状唯一取最小值 $30$。十个核面的二十角在参考形状同时半周，读出秩 $15$，最低集是连通九维环面陪集。若整体平移是对称性，商后为五维环面。正 Maxwell 项在参考点的径向消元为 $-16E_8$，原五塔与完整引力方程仍需独立计算。 | [整格、形状与势的证书](replay/ch39-ten-short-curvatures.md) · [有理重放](replay/ch39-ten-short-curvatures.py) · [独立测试](replay/ch39-ten-short-curvatures-test.py) |
| 辅助磁线的一圈对数能否支付 Maxwell 径向代价并保持弱光子极化？ | 有限多份无体质量完整 Dirac、任意非零整荷和任意核面角色。令 $R=BM_0^4/E_0$、$K=\max_i\lvert kq_i\rvert$，覆盖 $2\sqrt K M_0$ 的 Maxwell 归一模型在该能标上有 $\lvert\operatorname{Im}\Pi_1\rvert>13R$。$N=10000$、$k=16$ 的固定扭转例在较低能标已有吸收部大于 16。额外径向项按实际 Hessian 计入。 | [类时切口与径向条件](replay/ch39-auxiliary-photon-absorptive-bound.md) · [有向复算](replay/ch39-auxiliary-photon-absorptive-bound.py) |
| 一次标定能否在平滑邻壁味联络上保留正真空能极小？ | 固定形状、辅助通量和共同非零绕行减除。壁上选一次 \(a,b,c\)，得 \(V_*/Q_0=10^{-8}\)、径向 Schur 补除以 \(Q_0\) 严格大于 \(0.00034385\)。释放的两个辅助核面角色在半/半取严格最小。每个充分邻壁的固定平滑味联络沿用同组系数，在稍移的半径和原短线角上保留正能量极小。原共同能标全顶带极差 \(<0.000385307\)。完整局域匹配及单位荷微扰控制另有缺口。 | [书面论证与复算](replay/ch39-positive-winding-vacuum.md) · [脚本](replay/ch39-positive-winding-vacuum.py) |
| SM 中性短磁线能否稳定十九点壳的角度和半径？ | 固定辅助磁背景、整周平坦壁或充分靠壁的固定味联络，取 $T=29/21$ 并匹配平直与参考半径后，短线角、素数相位和呼吸模有严格联合局部极小。角在 6.790266–6.790273 纳周，同一标尺全顶带的规范极差小于 0.000385307。释放指定辅助零平面扭转会产生非零一阶力。 | [热谱、Schur 补与复算](replay/ch39-c3-neutral-magnetic-radion.md) |
| 原双钟的实际零点会命中指定的 `29/21` Wilson 真空角吗？ | 两个闭窗 ±[6.790266,6.790273] 纳周的逐格复算排除高度一千万内的前 21,136,125 枚计重零点。将已公开的一亿高度宽窗证书与新增高段拼接，前缀增至 274,477,426 枚，截止高度 1.1 亿。只用差钟。 | [闭窗证明与分段复算](replay/ch39-signed-wilson-zero-prefix.md) · [区间结果](replay/ch39-signed-wilson-zero-prefix.json) |
| 独立中性短磁线能动态选择核面 Wilson 角色吗？ | 任意非零整数磁度数，费米一圈势在总角色半/半有唯一核面全局极小。偶绕行损失比严格小于 0.926125，角 Hessian 严格正，最低质量平方为共同 KK 标尺平方的一半，各内手征恰有两倍绝对磁度数个最低态。两磁面角仍需完整对称商或额外势，原规范与引力方程仍独立。 | [全角证明与有理复算](replay/ch39-neutral-short-line-half-character.md) · [脚本](replay/ch39-neutral-short-line-half-character.py) |
| 荷三五阶壁的完整手征热项可否在近中支修复径向曲率？ | 原自旋 0011、三指标零模，全部正热时及 6.9 纳周以内的原五荷，联合归一量严格小于 -25.64。局部选荷三区间和固定正紧热窗趋壁同样成立。 | [全热时证明、联合曲率与 Arb 复算](replay/ch39-charge-three-wall-heat-radial-obstruction.md) |
| 贝伦德十九点的 (S_3) 坐标置换能否给出可复算的 Wilson 真空窗？ | 整周五阶壁的三类极小窗为 17.247–17.252、16.891–16.897、14.768–14.777 纳周。半周平凡壁为 10.773–10.777、9.385–9.395、2.166–2.169 纳周。原流全尺度、全顶带极差前五窗大于 0.0035，最后一窗大于 0.00114。六枚实际零点在三类上的固定相位罚项均大于 (3.19	imes10^{-17}M^4)。 | [两壁、实际零点与复算](replay/ch39-berend-s3-prime-gibbs.md) |
| 指定十九壳统计项能否同时稳定六枚规范候选的 Wilson 角和半径？ | 在原参考 KK 尺度，任意正统计温标、任意两端局部系数及非负 Yang–Mills 中项下，低、中四枚若角驻定则非负能量径向驻点具有严格负曲率。外支两枚沿短线向零角降能。固定实际素数相位与归一正权有限壳也适用。 | [作用、六枚有限证书与复算](replay/ch39-shell-statistics-radial-vacuum.md) |
| 十九点壳三循环在六枚真实素数相位上能选出 Wilson 角吗？ | 固定 $\tau=\lambda^2$，三枚有同联络低能镜像，两枚外支不满足固定相位驻定。11261467729 需要平均曲率约 $20.115$。原全塔流与连续相位独立基线下，每枚有正下密度的较晚编号在原定能标保持全顶带容差，能量低逾 $5.10\times10^{48}\,\mathrm{GeV}^4$。 | [镜像区间、密度证明与 Arb 复算](replay/ch39-nineteen-shell-gibbs-mirrors.md) |
| 实际黎曼零点能否同时达到十九点迹的两个最优素数相位？ | 原双钟、非零角和两枚不同正权素数下，所有正高度都排除精确取等。固定正宽相位邻域仍有正自然密度。对 2、3，高度 1000 内的 649 枚实际零点中，第 322 枚的最大相位误差最小，严格大于 0.07261490180657 弧度。 | [书面论证、计数和区间复算](replay/ch39-c3-actual-zero-prime-phase-exclusion.md) |
| 原书的居中 Poisson 制备如何反馈到十九点壳的零点取样？ | 原差钟、未旋转的等权素数 \(2,3\) 和 \(C_3\) 重数 \(7,6,6\) 下，外层热倾斜的归一化控源混合导数约为 \(-0.00512066667\)。有限素数幂复算覆盖全部正高度的期望。有限编号温度和规范过滤后的响应待证。 | [中文推导与范围](replay/ch39-c3-centered-poisson-response.md) · [Arb 复算](replay/ch39-c3-centered-poisson-response.py) |
| 原双钟在有限高度与连续相位最优值相隔多少？ | 原未旋转 2、3 正等权，温比 29/21，绝对角 6.790266–6.790273 纳周且高度至多 $10^{10}$。连续高度上的最小最大短弧距在 $(0.00063297180844681,0.00063297180844683)$ 弧度内，覆盖窗内实际零点。固定同角同背景的 Gibbs 相位代价严格超过 $1.4532\times10^{42}\,\mathrm{GeV}^4$。 | [证明与复算](replay/ch39-two-prime-height-gap.md) · [脚本](replay/ch39-two-prime-height-gap.py) |
| 哪些低误差高度还能是实际 ζ 零点？ | 同一有号角窗和高度上界下，全扫每个符号的 88,612,073 个整数绕数。最大相位误差至多 $10^{-3}$ 弧度的高度只在 20 段内，Arb 与解析界逐段排除。实际零点的相位代价严格超过 $2.5780\times10^{42}\,\mathrm{GeV}^4$。 | [相位端点与零点排除](replay/ch39-two-prime-height-fixed-point.md) · [固定点全扫](replay/ch39-two-prime-height-fixed-point.py) |
| 十九点贝伦德壳取迹后，哪些温比可预选通过原规范容差？ | 每个 \(T=\tau/\lambda^2>0\) 有唯一全圆极小绝对角，随 \(T\) 严格下降。在整周壁平坦底及充分靠壁的稳定首钟上，\([1.377061,1.383547]\) 对整个顶输入带均可逐输入按最优尺度满足 \(\Delta<0.001\)。\(T=1\) 失败。 | [全温证明、温比闭窗与 Arb 复算](replay/ch39-berend-c3-all-temperature.md) |
| 单十九态计数的温比能否通过原规范全能窗？ | 固定 \(C_3=7,6,6\) 和 \(\lambda=5\times10^{-8}\)。整周平坦壁及充分靠壁的稳定首钟上，\(1\le p,q\le19\) 的 239 个不同温比在整个顶输入带与物理能窗均有 \(\Delta>0.001112633\)。\(29/21\) 在已证全顶通过窗内的约分分母最小。 | [计数排除、最小分母与 Arb 复算](replay/ch39-berend-c3-count-temperature.md) |
| 两个互素计数的共同上限至少要多大，十九点壳选出的 Wilson 角才通过原规范窗？ | 最小上限 29。上限 28 的 483 个温比全部排除，上限 29 的 539 个中恰有 29/21 与 29/15 通过。其余温比全顶、全能标极差均大于 0.00103413。两支分别约为 6.79027 和 2.28190 纳周，29/15 在共同运行能标约 3.6534465 × 10¹⁴ GeV 也逐顶通过。 | [整数分类、两支逐顶最优尺度与 Arb 复算](replay/ch39-berend-c3-minimum-count-temperature.md) |
| 固定微观温度时，十九点壳能否构造出 29/21 的有效温比？ | 七个坐标循环轨道的二字反转加空字给出 21 个奇源和 29 个偶接受端。每源预算相同，均衡列荷载时，每源 Gibbs 势逐点等于原十九态势，含实际素数相位。对非标量壳，等势要求列荷载均衡。等权双正则需全连，有理加权最少 49 边。移除空字所得 4/3 落入已证失败集。原规范流需要独立匹配。 | [张量迹、整数证书及物理边界](replay/ch39-berend-c3-orbit-word-gibbs.md) · [复算](replay/ch39-berend-c3-orbit-word-gibbs.py) |
| 21 源的十九点复本能否稀疏接线？精确普通迹需要多大维数？ | 在七轨道标签的 $S_7$ 等变接线中，等列和的行随机解最少每源四条边，且唯一。无偏置线性厄米源的普通归一迹若精确匹配 29 份十九态迹，维数须为 $19^{29}$ 的倍数。 | [证明与适用条件](replay/ch39-sparse-orbit-replica-trace.md) · [精确复算](replay/ch39-sparse-orbit-replica-trace.py) |
| 在十九点壳的坐标子群字语法中，哪些投影通过原规范流？ | 对四类子群、逐字母或对角投影、连续偶长度与可选空字，唯有含空字的逐字母 C3 二字层给出通过温比 29/21。同一运行能标的全顶带极差小于 0.000385307。完整一字层及源汇倒置也已检验。 | [整数分类、原规范全窗证书与范围](replay/ch39-berend-shell-word-grammar.md) · [复算](replay/ch39-berend-shell-word-grammar.py) |
| 高度 $3\times10^9$ 内的实际零点能否进入两支原选角盒？ | 前 9,064,192,826 个计重编号中，$29/21$ 与 $29/15$ 的四个有号闭窗均无命中。接续二十亿高度的固定前缀，新增 32 段排除 35,444,828 个闭高度窗，合计 106,334,486 个。 | [证明与图](replay/ch39-two-gauge-angle-zero-three-billion.md) · [分段证书](replay/ch39-two-gauge-angle-zero-three-billion.json) · [复算](replay/ch39-two-gauge-angle-zero-three-billion.py) · [ZIP](ch39-omega-math-replay.zip) |
| 两温比的原有号窄窗在 \(3\times10^9<\gamma\le4\times10^9\) 内有命中吗？ | 完整目标带的 35,444,828 个闭高度窗均排除，覆盖 3,204,541,703 个按重数计的零点。 | [证明与范围](replay/ch39-two-gauge-angle-zero-three-to-four-billion.md) · [数值证书](replay/ch39-two-gauge-angle-zero-three-to-four-billion.json) · [复算](replay/ch39-two-gauge-angle-zero-three-to-four-billion.py) · [ZIP](ch39-omega-math-replay.zip) |
| 两原温比的四个有号闭窗在 $4\times10^9<\gamma\le5\times10^9$ 内有命中吗？ | 8,861,207 个绕数下的 35,444,828 个闭高度盒全部非零。30 段的该带计重为 3,244,755,629。接续公开的无缺口前缀，五十亿内的 15,513,490,158 个计重编号均未命中。 | [结果与范围](replay/ch39-two-gauge-angle-zero-four-to-five-billion.md) · [分块与并发证书](replay/ch39-two-gauge-angle-zero-four-to-five-billion.json) · [复算](replay/ch39-two-gauge-angle-zero-four-to-five-billion.py) · [ZIP](ch39-omega-math-replay.zip) |
| 两原温比的四个有号闭窗在 $5\times10^9<\gamma\le6\times10^9$ 内有命中吗？ | 8,861,207 个绕数的 35,444,828 个闭盒全排除，带内 3,276,802,292 个计重编号。 29、30 号缺失的 71 块补齐，命中和未决各 0。公开连续前缀至六十亿覆盖 18,790,292,450 个计重编号。 | [结果与范围](replay/ch39-two-gauge-angle-zero-five-to-six-billion.md) · [分块证书](replay/ch39-two-gauge-angle-zero-five-to-six-billion.json) · [复算](replay/ch39-two-gauge-angle-zero-five-to-six-billion.py) · [ZIP](ch39-omega-math-replay.zip) |
| 原四个闭角窗对差钟的校准有多敏感？ | 高度一百万内，向下调约 $1.12346\times10^{-12}$ 或向上调约 $1.73105\times10^{-12}$ 才首次触窗，分别由第 151,487 和 1,478,793 枚实际零点取得。同时要求首钟距整周至多 $1/1024$ 周且双钟共同变速后，最小调慢、调快量增至约 $9.92535\times10^{-10}$、$9.37550\times10^{-10}$。 | [证明与有理见证](replay/ch39-wilson-clock-stability.md) · [逐项复算](replay/ch39-wilson-clock-stability.py) |
| 两枚不同零点能否共用一档校准？ | 高度一百万且绝对改变量至多 $2^{-28}$ 时，13 枚候选的允许钟速跨编号两两分离，最小间隔约为 $3.56576\times10^{-11}$。高度二十亿、改变量至多 $2^{-48}$ 时，整数筛将正绕数从 17,722,414 个缩到 34,616 个。 | [区间与整数筛](replay/ch39-common-clock-repeatability.md) · [跨编号复算](replay/ch39-common-clock-repeatability.py) |
| 同一实际零点的素数相位能把十九态壳降至独立调相极小吗？ | 高度一百万内，13 枚双钟候选的全部 52 个允许区间，在原 2、3、5 素数钟的任意非负归一权上均有自由能差大于 $\tau/40000$。最小有理共同尺度选出第 813,227 枚。 | [能量差与整数证书](replay/ch39-common-clock-prime-gibbs.md) · [复算](replay/ch39-common-clock-prime-gibbs.py) |
| 双钟允许的角能否成为实际三素数壳势的驻点？ | 高度二十亿内 83 个编号的 332 个允许窗，在原曲率界和固定素数相位下，角向导数对全部 2、3、5 非负归一权严格为正。 | [导数排除与范围](replay/ch39-high-zero-simplex-slope.md) · [权重全覆盖](replay/ch39-high-zero-simplex-slope.py) |
| 加入第四个实际素数相位能否同时给出稳定短线角与规范近交汇？ | 在满足原恢复界的固定背景上，取素数 2、3、5、67 和指定正有理权，第 4,931,142,254 枚零点的壳势在 $29/15$ 正窗内有唯一全圆极小，原全顶带在同一能标给出 $\Delta\le0.000995272$。 | [构造与边界](replay/ch39-four-prime-wilson-vacuum.md) · [端点证书](replay/ch39-four-prime-wilson-vacuum.py) · [规范流](replay/ch39-four-prime-gauge-flow.py) |
| RH 的素数计数误差能否限制原短线角的真空选择？ | 对所有 $X\ge10^{27}$ 的等权素数前缀及 $14\le t\le2\times10^9$，Schoenfeld 估计给出相干度小于 0.095284，在原曲率条件下四窗内的归一角导数均大于 0.037。 | [分部求和与力的界](replay/ch39-rh-equal-prime-prefix-force.md) · [常数复算](replay/ch39-rh-equal-prime-prefix-force.py) |
| 等权加入每一枚素数，在一百万以内的哪个截止首次产生窗内极小？ | 全部 78,498 个前缀在 83 个候选零点的原窗内均有严格正角导数。 | [范围与证明](replay/ch39-equal-prefix-million.md) · [证书](replay/ch39-equal-prefix-million.json) |
| 可以产生原角窗内稳定短线极小的最小素数上限是多少？ | 在已认证的二十亿高度双钟校准模型内，18 枚不超过 61 的素数任意混合均被严格正角导数排除；允许 67 时有四素数正权重构造。 | [完整证明与范围](replay/ch39-prime-hull-through-sixty-one.md) · [复算](replay/ch39-prime-hull-through-sixty-one.py) |
| 在最小素数上限 67 处，实际零点与权重受到怎样的限制？ | 83 枚双钟候选中仅余第 4,931,142,254 枚的两个正窗，均要求 67 的相对权超过 99.98%。同一素数幂计数规则可分别实现两温比下的唯一全圆极小。 | [适用域与证明](replay/ch39-critical-prime-share.md) · [332 窗](replay/ch39-critical-prime-share.json) · [计数权](replay/ch39-counted-prime-weights.py) |
| 降权扩大素数支持能否产生原角窗驻点？ | 支持不超过一百万时，任意按素数不增的权重都被排除。如果 $p^{3/2}w_p$ 不增，同一排除对任意有限素数上限成立。 | [权重条件与证明](replay/ch39-monotone-prime-weights.md) · [复算](replay/ch39-monotone-prime-weights.py) |
| RH 能否把调和素数权的角向排除推广到每个有限截止？ | 在 83 枚双钟候选上，Schoenfeld 误差控制中段调和质量和大截止相位。只要 $p w_p$ 不增，全部 332 个窗在任意有限上限下均无角向驻点。 | [分部求和与范围](replay/ch39-rh-harmonic-prime-weights.md) · [逐片证书](replay/ch39-rh-harmonic-prime-weights.py) |
| 改变等权素数钟的截止，能让原双钟窗口出现角向驻点吗？ | 在 RH 下，千万以上的扭曲素数均值模小于 0.402，千万以下由实际相位覆盖。83 个编号的全部前缀都进入十八素数凸包，任意有限支持的非增素数权也被排除。 | [显式公式与全截止证明](replay/ch39-rh-twisted-prime-cutoffs.md) · [分片复算](replay/ch39-rh-twisted-prime-cutoffs.py) |
| 任意给定相位和权重，产生原角窗驻点需要多高的相干性？ | 在原曲率界下，合成相位的模必须超过 0.99999；超过 99.8% 的总权必须落在同一方向弦距 0.1 内。 | [几何与阈值](replay/ch39-phase-coherence-disk.md) · [扇形复算](replay/ch39-phase-coherence-disk.py) |
| 同一共同钟速能否在一个光滑味背景上同时选到该背景与稳定短线角？ | 固定任意有限素数及归一化权、预选一种原温比，双钟与素数相位的联合 Haar 分布及两支角极小的中值论证给出正下密度的实际编号，可逐编号取趋于一的钟速。 | [证明与量词](replay/ch39-coherent-wall-rectangle.md) · [相位盒](replay/ch39-coherent-wall-rectangle.py) |
| 只用两个几何钟给校准位移开列候选，能有正密度的精确驻点吗？ | 在固定光滑壁片上，紧图且每个双钟读数对应至多可数个位移时，命中密度为零。读取合成素数相位后，一条确定的首次到达规则可实现既有正密度构造。 | [可测性、适用域与响应差](replay/ch39-clock-phase-feedback.md) · [复算](replay/ch39-clock-phase-feedback.py) |
| 高于二十亿后，仅用素数 2 能否给出实际编号上的稳定短线角？ | 指定平坦背景上有 18 个不同编号的严格证书，所找到的最小编号为 42,323,868,196；同一校准满足两钟容差。 | [编号与适用条件](replay/ch39-high-single-prime-search.md) · [直接复算](replay/ch39-high-single-prime-search.py) |
| 能否让短线角极小与精确规范交点重合？ | 第一盒中，两素数的一个可调实份额足够。十八枚有限编号有固定背景夹逼；另有正下密度编号能以共同钟速选出光滑背景。 | [同角同能标的证明](replay/ch39-first-crossing-prime-mixing.md) · [复算](replay/ch39-first-crossing-prime-mixing.py) |
| 若素数权重也须由原壳势变分选定，内部混合能稳定吗？ | 不同相位间的权重转移严格凹。即使有限计数，一次转移也能降能，十八组调权见证均失去联合极小性。 | [权重变分与曲率下界](replay/ch39-prime-weight-variational-curvature.md) · [区间复算](replay/ch39-prime-weight-variational-curvature.py) |
| 原作用能否自行选出素数权，RH 对这种选择有何限制？ | 最早单素数编号上截止未到 83 时自动选择 2，从 83 起第一盒均失败。RH 给出高度三千亿以内的统一大截止排除。 | [变分选择与 RH 素数竞争态](replay/ch39-free-prime-vacuum-saturation.md) · [全圆证书](replay/ch39-free-prime-vacuum-saturation.py) |
| 以乘法标签成本取代人为素数截止，第一交点能否成为联合最低点？ | 在最早编号上，107 决定使 2 稳定的临界系数。对所有整数块长的位长成本也成立。RH 另排除低代价下的有界高度。 | [成本与临界竞争者](replay/ch39-prime-choice-cost.md) · [完整比较](replay/ch39-prime-choice-cost.py) |
| 将素数标签计入 Gibbs 热迹后，临界线模长能把极小放入三个规范盒吗？ | 任意有限先验有唯一全圆角极小。RH 下，大截止的临界线模长在三千亿高度内将角压至 0.81 纳周以内。 | [有限热迹与显式角界](replay/ch39-prime-label-thermal-trace.md) · [区间程序](replay/ch39-prime-label-thermal-trace.py) |
| 把临界线权换成整数份数后，原势和标签热迹的角能否进入规范盒？ | 在三千亿以内高度与至少十的十八次方的有限预算下，两者的唯一角极小分别小于 0.150 和 1.966 纳周，覆盖每个正整数块长。 | [平方预算与扭曲素数和](replay/ch39-integer-prime-clock-counts.md) · [复算](replay/ch39-integer-prime-clock-counts.py) |
| 使素数 2 成为角与标签的最低点后，能否用同一相对成本稳定半径？ | 在原第一规范盒与两档物质谱下，任意随半径变化的相对系数都无法改善参考通道的负曲率。给出公共作用项所需的径向二阶导数及浅 AdS 界。 | [联合稳定性与成本零点](replay/ch39-prime-cost-radius.md) · [三十个固定顶带](replay/ch39-prime-cost-radius.json) |
| 任意有限素数先验的角基态能否进入更外规范盒或在原势中稳定半径？ | 对所有 T≥29/21，绝对角小于 6.791 纳周；实际第 412 枚可达 6.789 纳周以上。原 Einstein 势在所有这些角基态的非负能径向驻点有负曲率。 | [全域证明](replay/ch39-universal-prime-angle-radial-gap.md) · [相位覆盖](replay/ch39-universal-prime-angle-radial-gap.json) |
| 所有有限素数先验的全角上界中，二十亿高度内有多少双钟候选？ | 全部 83 组，83 组整盒通过，较既有角窗增加 0 组。 | [完整计重普查](replay/ch39-universal-angle-zero-census.md) · [分片](replay/ch39-universal-angle-zero-census.json) |
| 固定内部通量与正绕包张力能在原角基态补足半径曲率吗？ | 四紧维时全部尺度幂落在 4 至 12，均不能补足。更高正幂的二维 Hessian 条件由混合导数决定。 | [尺度律与 Schur 补](replay/ch39-radius-flux-tension-exponents.md) · [有限次数表](replay/ch39-radius-flux-tension-exponents.json) |
| 高阶磁通项重求和为完整 DBI 行列式后能否稳定原壳半径？ | 对零至四维内部绕包和任意磁通强度，全能量与扣除零场后的增量对径向组合均非正。 | [精确行列式与平方分解](replay/ch39-dbi-flux-radial-concavity.md) · [有理恒等式](replay/ch39-dbi-flux-radial-concavity.json) |
| 新通量有角力，能否在前两个规范角窗得到非负能稳定半径？ | 对整个 21.4 纳周角带，混合热迹的径向项服从单标签上界；固定电荷四形式仍无法补足径向亏额。 | [混合恒等式及尺度检验](replay/ch39-off-stationary-prime-radial-strip.md) · [连续角带证书](replay/ch39-off-stationary-prime-radial-strip.json) |
| 固定电荷角力能否在同一实际零点给出精确规范交汇和两方向非负能稳定？ | 第 2852211511 枚的正外角上，标定正四形式强度及两个局部系数，二维 Hessian 行列式严格为正。 | [模型与正定证明](replay/ch39-outer-four-form-stable-crossing.md) · [逐项区间](replay/ch39-outer-four-form-stable-crossing.json) |
| 外支精确交点允许所有非增素数份额同时变分时还稳定吗？ | 第 2852211511 枚在一个角和半径邻域内唯一选中纯 2，RH 十六谐波界控制任意长前缀。 | [全份额稳定](replay/ch39-outer-four-form-prime-selection.md) · [前缀证书](replay/ch39-outer-four-form-prime-selection.json) |
| 温比改变时，外支实际零点选出哪些素数份额？ | 在 120 个闭逆温区间逐段比较全部前缀，列出严格唯一、切换和未决区间。 | [温区分类](replay/ch39-outer-temperature-prime-envelope.md) · [区间数据](replay/ch39-outer-temperature-prime-envelope.json) |
| 外支规范交点能在所有整数电荷中选出稳定支吗？ | 半整数偏置选中电荷 1，电荷能隙超过 1.7311×10⁻¹⁴，同时保持角与半径正定以及纯素数 2 的选择。 | [全整数电荷](replay/ch39-outer-half-flux-selection.md) · [区间证书](replay/ch39-outer-half-flux-selection.json) |
| 紧致角的整数绕数能保留外支稳定吗？ | 在四角环面，沿短线且无横向力的原始线性耦合给绕数 2，半偏置选出电荷 1，角与半径联合稳定。 | [整绕数与耦合](replay/ch39-outer-unit-winding-charge.md) · [数值界](replay/ch39-outer-unit-winding-charge.json) |
| 能否同时放开四个平坦 Wilson 角和紧化半径？ | 四个整绕数中性四形式经标定，在同一规范交点给出五维正定 Hessian；电荷与非增素数份额在同一邻域内选定。 | [四角与半径](replay/ch39-outer-four-wilson-vacuum.md) · [五维证书](replay/ch39-outer-four-wilson-vacuum.json) |
| 去除素数份额单调性要付出多大标签成本？ | 精确临界指数为 0.24624800199465668…，只由素数 5 决定。二进指数 1/4 保留五维局部稳定。 | [推导](replay/ch39-outer-free-prime-cost.md) · [证书](replay/ch39-outer-free-prime-cost.json) |
| 只用有限余数计数，能否在五维稳定点上选出素数标签？ | 两个均匀余数的相等投影在任意有限份额中选出素数 2，计入原始归一化后径向 Schur 补仍严格为正。 | [有限余数模型](replay/ch39-finite-residue-prime-vacuum.md) · [证书](replay/ch39-finite-residue-prime-vacuum.json) |
| 外支的五维真空能由同一套相位无关系数在正密度零点上精确命中吗？ | 两余数热迹下只有小于 164 的素数可胜出；共同角力的精确驻点落在联合相位 Haar 零测集，实际零点命中密度为零。 | [固定作用的密度限制](replay/ch39-outer-common-action-density.md) · [统一角力差](replay/ch39-outer-common-action-density.json) |
| 共同作用的角驻点只要求有限精度时，多少实际零点能进入？ | 角力容差 10⁻¹⁸ 时，整个外角与首钟盒内的条件上密度小于 0.000728；给出随容差的平方根界。 | [有限精度界](replay/ch39-outer-fixed-force-precision.md) · [十三相位段](replay/ch39-outer-fixed-force-precision.json) |
| 允许强度读取任意有限素数相位，能否正密度命中差钟角？ | 当强度只读取首钟与这些相位时，每一候选支的外带短线曲率大于 3.75678，精确命中密度为零。 | [相位反馈限制](replay/ch39-outer-phase-feedback-density.md) · [有限精度线性界](replay/ch39-outer-phase-feedback-density.json) |
| 明确读取差钟后，角力需要四个拟合强度吗？ | 两个等权反射背景同时抵消四个角力。独立单元保留五维正定；共用符号达到有限临界数会失稳。 | [有限反射与五维真空](replay/ch39-clock-reflected-sign-vacuum.md) · [秩一判据](replay/ch39-clock-reflected-sign-vacuum.json) |
| 两个径向系数只在参考零点标定一次，还能命中其他实际零点吗？ | 若让半径取平衡值并在原带内选顶输入，共同反射规则在一个开相位盒内同时给出精确交汇及五维稳定，实际零点下密度严格为正。 | [共享径向系数](replay/ch39-reflected-shared-radius.md) · [参考余量](replay/ch39-reflected-shared-radius.json) |
| 让半径自行平衡，能否再统一固定顶输入？ | 在共同正体积相位盒内，逐零点选顶输入可精确交汇；任意固定顶输入的精确交汇编号计重自然密度为零。 | [解析切片及密度](replay/ch39-reflected-fixed-top-density.md) · [径向力差](replay/ch39-reflected-fixed-top-density.json) |
| 两弧钟和有限奇素数相位能否共同预测顶输入？ | 参考处平衡对数尺度对素数二相位的响应在 4.39 与 5.58 之间。忽略该输入的连续顶规则在局部盒内精确命中密度为零。 | [尺度响应与必需相位](replay/ch39-reflected-prime-radius-response.md) · [区间证书](replay/ch39-reflected-prime-radius-response.json) |
| 在参考素数相位的 60 纳周段，顶输入最少需多少个可选值？ | 完整规范残差容差 10⁻⁹、10⁻¹²、10⁻¹⁸ 各至少需 6、16、36 位。 | [相位段与表长下界](replay/ch39-prime-phase-top-code.md) · [区间数据](replay/ch39-prime-phase-top-code.json) |
| 共同的有理径向系数能保证一个数值密度吗？ | 以 10⁻²² 为网距，至少一对共同系数给五维稳定精确交汇的计重下密度大于 4.89×10⁻⁴⁹。 | [共同系数的有限表](replay/ch39-common-radial-grid.md) · [严格余量](replay/ch39-common-radial-grid.json) |
| 能否把其中一个径向项明确固定？ | 取 a=3×10⁻¹⁵，仅另一系数从有限有理表中选一次，至少一项给出大于 1.41×10⁻³² 的实际零点下密度。 | [固定体积项](replay/ch39-fixed-volume-coefficient.md) · [128 格证书](replay/ch39-fixed-volume-coefficient.json) |
| 同一批实际零点可同时做到哪四项模型读出？ | 在正密度盒内，给定场表和味标定，三支交汇、五表示手征计数、十三个味容差及五维稳定可共同成立。 | [四部门的共同量词和输入](replay/ch39-shared-zero-four-sector-readout.md) |
| 给顶输入一张可任意选项的有限表够吗？ | 对每个固定表长，即使逐容差重选整张表，能近似交汇的实际零点上密度也随误差收紧一致趋零。每个固定正容差可由充分细的有限表覆盖。 | [有限顶输入的密度界](replay/ch39-finite-top-menu.md) |
| 反射符号能从原贝伦德壳的实际弦计数中读取吗？ | 724、804 两种弦的顺序各有 18 条路径。补上两份极点，38 态可保留各符号内的三循环热迹。 | [壳路径符号](replay/ch39-shell-two-arm-sign-register.md) · [整数枚举](replay/ch39-shell-two-arm-sign-register.json) |
| 单条球壳闭路能读取哪一阶差钟？ | 37 的范数赋值把单路纯差钟限制为偶次，四步实现平方。两条带标签的三角干涉强度恢复一次相位。 | [闭路与干涉](replay/ch39-shell-clock-holonomy.md) · [整数证书](replay/ch39-shell-clock-holonomy.json) |
| 原双钟能在固定极点的单个中性三重态上生成三代 CP 吗？ | 三循环保留 270 条有向边的两钟指数和 Berry 输运。三个素能级各含三条互异特征线，共同左空间内任意协变汤川对的 Gram 交换子为零。 | [书面证明](replay/ch39-grounded-triplet-cp.md) · [整数证书](replay/ch39-grounded-triplet-cp.json) |
| 模 37 的三循环条件能否匹配净指标三的涡旋角色？ | 37 的奇赋值唯一识别六条 804 弦。三个素能级在九维活跃空间留下三条互异特征线，提升后与自由三阶平移下的涡旋指标同角色。同余条件仍是模型假设。 | [证明与复算](replay/ch39-prime37-regular.md) · [整数证书](replay/ch39-prime37-regular.json) |
| 放开极点后，十九站单位磁动能能否直接产生五个数量级的质量层级？ | 对荷 $-4,2$ 的任意颜色钟和等距压缩，采用共同的质量平方标尺时，任意两质量比严格小于 $26.18$。 | [原壳谱界与精确证明](replay/与钟无关的十九站原壳谱宽上界.md#单位边权下的精确谱界与质量比) · [有理数复算](replay/ch39-unit-shell-rational-bandwidth.py) |
| 原壳磁谱能否补足三份积群重费米子的一圈阈值？ | 共用质量单位时，试配荷 $-4,2$ 的几何平均质量比小于 $26.17651$，三次弦权分支要求大于 $21691.97$。实际荷为 $-4,1,6$。允许后两者各自分裂时，消去运行尺度后的有效比仍小于 $7.740$。 | [条件证明](replay/ch39-bridge-magnetic-mass.md) · [有理数与区间复算](replay/ch39-bridge-magnetic-mass.py) |
| 第一枚实际零点的投影谱能否用共同单调函数读出六个夸克质量？ | 三种指定投影均有 $d_1<u_1<u_2<d_2$。采用 1 TeV 的六个精确汤川输入区间，任意共同正非减或非增函数均被排除，即使上下部门可独立正归一。 | [书面证明](replay/ch39-first-zero-monotone-quark-mass.md) · [区间与有理数复算](replay/ch39-first-zero-monotone-quark-mass.py) |
| 同一正单调味读出能否在其他实际零点避开首零点的质量比障碍？ | 荷 −4、2 的 Gram 三源与三射线主压缩在所有实高度均有 $d_1<u_1<u_2<d_2<d_3<u_3$。原生软化全域的 Gram 相邻谱隙严格大于 0.0008589。对 1 TeV 的六个参考汤川区间，共同正非增与非减函数均无法匹配，即使两部门有独立正尺度。 | [证明](standalone/ch39-all-heights-monotone-quark-mass/README.md) · [独立复算](standalone/ch39-all-heights-monotone-quark-mass/replay.py) · [证书](standalone/ch39-all-heights-monotone-quark-mass/replay-output.json) |
| 原十九站壳的两只钟从哪一幂进入四站 Gram 压缩？ | 荷 −4 与 2 的单钟和差钟傅里叶系数都首次在二次幂非零。两枚原定实际零点的条件二次质量谱均缺少夸克层级，三项混合正弦均超出既定 CKM 比较区间。 | [书面证明与独立复算](standalone/ch39-first-clock-power/README.md) |
| 三个素数固定线上的极点星形 Higgs 差分能否给出实测夸克谱？ | 任意实高度下两部门中间奇异质量均大于最重质量的四分之一。两枚原定实际零点上均有三个正而互异的奇异值，共源 CKM 的带符号 J 为负，四项质量比和九项混合模长均超出 1 TeV 比较区间。 | [闭式推导与独立复算](standalone/ch39-arithmetic-higgs-link/README.md) |
| 积去十九站壳的补空间后，诱导动能能否补足夸克质量层级？ | 两枚实际零点的最大最小质量比约为 2.609 与 2.998。两荷的全高度上界为 14 与 27。原家族坐标的恒等电流经归一后严格收缩。 | [推导、区间证书与独立复算](standalone/ch39-family-schur/README.md) |
| 三次弦权桥的轻场两圈跑动能补足多少投影缺口？ | 原匹配尺度的纯规范项使向上运行的逆耦合投影增加 $0.6581468$ 至 $0.6582171$，在低端匹配式中符号相反。计入指定的第三代汤川项后，固定磁壳试配仍缺少绝对值大于 $3.61276$ 的负投影。 | [推导及假设](replay/ch39-cubic-bridge-light-two-loop.md) · [区间复算](replay/ch39-cubic-bridge-light-two-loop.py) |
| 三次弦权桥的轻场耦合两圈流能填补磁壳缺口吗？ | 固定匹配窗内，向上跑动的投影增加 $0.66057874$ 至 $0.66064915$，低端匹配仍需绝对值大于 $3.61752158$ 的负投影。 | [证明与范围](replay/ch39-cubic-bridge-coupled-light-flow.md) · [区间复算](replay/ch39-cubic-bridge-coupled-light-flow.py) |
| 固定三次弦权锁定真空的重矢量给弱双重态多大的一圈质量项？ | 六枚原定实际零点在 Landau 规范、$\overline{\mathrm{MS}}$ 及 $\mu=v$ 下均给 $\Delta_V m_{h,W}^2/v^2\simeq0.436058866171$。重矢量对 $\log\mu$ 的显式斜率为 $-27g_5^4v^2/(10\pi^2)$。 | [群投影、区间复算与匹配范围](standalone/ch39-locking-vector-doublet-threshold/README.md) |
| 固定五项锁定势、基本 Higgs 门户及重矢量共同给弱双重态多大的一圈质量项？ | 六枚实际零点在 Landau 规范、$\overline{\mathrm{MS}}$、$\mu=v$ 下，含色伙伴交叉 Hessian 的标量贡献为 $0.922122276184v^2$，重矢量贡献为 $0.436058866171v^2$，合计 $1.358181142355v^2$。质量项及四次项的显式尺度依赖要求微观重整化边界。 | [书面推导、整数矩阵矩与区间证书](standalone/ch39-locking-bosonic-doublet-threshold/README.md) |
| 固定色弱锁定支给弱双重态多大的一圈硬四次项？ | 六枚实际零点在 Landau 规范与 $\overline{\mathrm{MS}}$ 下除去完整轻矢量行列式后，$\Delta\lambda_{\rm hard}(v)\simeq0.12037069439885$。在孤立二次项的零点 $\mu_*\simeq1.74583v$ 处，硬四次项为 $0.05301343071129$。有限重整化四次系数仍需微观匹配。 | [精确特征多项式、红外扣除与区间证书](standalone/ch39-locking-hard-doublet-quartic/README.md) |
| 固定锁定作用的一圈重场四次项能与同尺度 Higgs 耦合匹配吗？ | 六枚实际零点在 $\mu=v$ 给硬四次项 $+0.12037069439885$，纯 SM 输运给 $[-0.033242,-0.028975]$。在孤立玻色二次项过零处，原匹配全窗仍有大于 $0.080611$ 的四次余差。 | [书面推导、复算和区间证书](standalone/ch39-locking-higgs-quartic-matching/README.md) |
| 原跳跃矩阵的局部矩能区分差钟的方向吗？ | 四种弦符号下，两个镜像站的三次矩之和与差读出余弦和正弦。在所有有限非负谱参数上成立。 | [局部三次矩](replay/ch39-shell-local-cubic-clock.md) · [全部站点](replay/ch39-shell-local-cubic-clock.json) |
| 固定荷 $q=1$ 的原十九点壳三次差，在计重实际零点中呈现什么惯性？ | 完整六维轮换字符的惯性 $(3,3,0)$ 无条件计重自然密度为一。首枚实际零点的行列式严格在 $(-1.094595,-1.094594)\times10^{-6}$ 内。任给固定正阈值，阈值以下的非零谱隙仍有正下密度。 | [证明](replay/ch39-cubic-signature-density.md) · [256 位复算](replay/ch39-cubic-signature-density.py) |
| 实际零点的秩三正谱丛能否仅靠双钟联络给出四维手征指标？ | 光滑拉回的 Berry 曲率平方恒零，首枚零点的局部二形式严格非零。外加双面单位磁通时，指定 Wilson 核在 $3^4$ 上给 $-3$，在 $2^4$ 上给零。 | [证明](replay/ch39-cubic-clock-pullback.md) · [复算](replay/ch39-cubic-clock-pullback.py) · [证书](replay/ch39-cubic-clock-pullback.json) |
| 原连接固定时能否同时恢复两只钟？ | 单位边幅下五个带站点标签的三次矩确定任意两钟，两组反演的行列式在整环面上都远离零。 | [固定连接反演](replay/ch39-shell-untwisted-clock.md) · [全域围证](replay/ch39-shell-untwisted-clock.json) |
| 改变传播尺度后三步还够吗？ | 在无量纲尺度 13，全部十九个三步读数共同丢失恰一对共轭钟值。站点零的四步读数将它们分开。 | [返回阶数与反例](replay/ch39-shell-clock-transfer-map.md) · [区间与矩阵复算](replay/ch39-shell-clock-transfer-map.json) |
| 从实际外支零点的五个返回量能读回多小的差钟？ | 每站绝对误差至多 10⁻¹⁶ 时，反演给 93.41296 至 93.41751 纳周，落在精确规范交汇带内。 | [实际零点的反演](replay/ch39-shell-actual-clock-roundtrip.md) · [误差区间](replay/ch39-shell-actual-clock-roundtrip.json) |
| 在已知正外角带内，差钟至少要提供几位才能普遍补偿短线力？ | 角力容差 10⁻¹⁸ 时，至少 26 位；29 位等分和中点标定足够。 | [有限位数](replay/ch39-outer-angle-readout-bits.md) · [区间证书](replay/ch39-outer-angle-readout-bits.json) |
| 作用强度自身舍入后二进预算怎样分配？ | 在具名外支零点，44 位角与 60 位力读数、72 位强度足以让五个力残差小于 10⁻¹⁸，并保留正定 Hessian。 | [五个有限读数](replay/ch39-finite-four-force-readout.md) · [区间预算](replay/ch39-finite-four-force-readout.json) |
| 放开紧化形状后，原标量场对九个剪切方向各给出什么曲率？ | 同一交点的标量一圈势恰有四负五正；其余扇区须在一个四维子空间逐方向补足 0.18795。 | [形状惯性](replay/ch39-outer-scalar-shape-trace.md) · [有理格和与误差](replay/ch39-outer-scalar-shape-trace.json) |
| 可以用普通内部通量同时稳定形状和半径吗？ | 所有正二次内部形式的形状曲率受同一径向预算限制。计入原五座平坦费米塔后，九维形状迹仍小于 −0.19068。 | [径向预算与形状曲率](replay/ch39-outer-internal-flux-shape-budget.md) · [各度数证书](replay/ch39-outer-internal-flux-shape-budget.json) |
| 自对偶曲率缺陷能否补足形状刚度？ | 固定不可约味联络时九维刚度正定；允许联络随形状沿自对偶解族变形后，该局部四次项沿每个形状方向都为零。 | [推导](replay/ch39-selfdual-shape-relaxation.md) · [证书](replay/ch39-selfdual-shape-relaxation.json) |
| 四次内部动能能否同时固定九个形状方向？ | 十个整三角形通量的等系数形状刚度为 100 与 64。标定正系数可在同一交点构造十四维局部极小，新增 Abel 平坦和乐仍有四十维。 | [三角形通量](replay/ch39-ten-triangle-flux-shapes.md) · [精确格证书](replay/ch39-ten-triangle-flux-shapes.json) |
| 十个中性磁通量的四十个平坦和乐如何随共同平移变化？ | 平移像有四维，三十六个相对角有饱和整基，每个基字符至多使用三条基本 Wilson 环。 | [相对和乐](replay/ch39-relative-triangle-holonomies.md) · [整数格](replay/ch39-relative-triangle-holonomies.json) |
| 加入十个磁通量留下的四十个平坦角如何固定？ | 用原味丛的五点标记读取四个主元环，五环乘积和两个幂和的虚部平方依次消去连续和离散简并。 | [味标记的五十四维构造](replay/ch39-flavor-marked-flat-holonomies.md) · [整数证书](replay/ch39-flavor-marked-flat-holonomies.json) |
| 同一组形状与味刚度能否随实际双钟形成平衡族？ | 共用一个二值反射和一个味刚度，局部锁定首钟和差钟。一次形状标定后，正密度零点族可有 55 个稳定方向及可选顶输入下的精确交汇。 | [共同的味与形状作用](replay/ch39-shared-flavor-shape-family.md) |
| 九个形状是否一定需要分别调节磁通量强度？ | 六个坐标通量的局部 Hodge 平方只用一个共同刚度。基准能量为零，形状自行平衡后仍有实际零点正密度的稳定精确交汇。 | [星算子与共同刚度](replay/ch39-hodge-flux-shapes.md) · [整数矩阵](replay/ch39-hodge-flux-shapes.json) |
| 六通量耦合各项的比例从哪里来？ | 五步的四个相邻换位决定取向扭转算子到一个倍数，平方归一化只留两种取向；不变指标度量给九个形状方向同一曲率 4。 | [置换与 Hodge 比例](replay/ch39-permutation-hodge-coupling.md) · [有理消元](replay/ch39-permutation-hodge-coupling.json) |
| 闭合 Hodge 平方项能否再少用通量？ | 有理星不变通量秩为 2、4、6 时，九个形状中可见秩分别是 5、8、9；六个独立整通量恰为最少。 | [最小秩证明](replay/ch39-minimal-hodge-flux-rank.md) · [有理见证](replay/ch39-minimal-hodge-flux-rank.json) |
| 六个通量只固定交叉数时，哪些标架被曲率能量选中？ | 在参考形状有且仅有 120 个，且在一个明确的形状邻域共同保持最低。 | [分类与间隙](replay/ch39-topological-flux-frames.md) · [整数证书](replay/ch39-topological-flux-frames.json) |
| 120 个最低通量标架能否采用同一组 Wilson 观测？ | 五个基本方向在味标记上的统一环势对每个标架都只有一个平坦零点，固定六线丛的 24 个角。 | [构造与证据](replay/ch39-unlabelled-wilson-frames.md) |
| 已知传播尺度时，有限精度能否判别实际零点的交汇弧带？ | 尺度至少 10、每读数误差达十的负十六次方时，十九站到四阶均可被带外实际零点混淆。 | [全站区间界](replay/ch39-shell-clock-noise-floor.md) |
| 把球壳局部读数增至任意阶，能否在同一精度下识别弧带？ | 传播衰减给每个阶数一致的混淆界，至少一个带内具名零点与正密度带外零点可共享观测。 | [全阶证明](replay/ch39-shell-clock-all-orders.md) |
| 加上素数二相位，能否用同一条连续规则选顶？ | 对任意给定的覆盖损失，一条连续三相位规则可精确匹配局部盒内超过相应比例的实际零点。 | [最小根、连续域与密度证明](replay/ch39-prime-two-continuous-top.md) |
| 两只几何钟何时能恢复素数二相位？ | 十一亿高度窗内，每钟误差至多 1.8 纳周可用模逆解绕。无界高度上 Borel 精确读出与几乎处处连续规则的密度结论不同。 | [有限解码与极限证明](replay/ch39-finite-height-prime-two-clock.md) |
| 传播衰减能否让同一组局部观测容许所有零点？ | 在尺度至少 22、绝对误差十的负十六次方时，单位钟的十九站各阶读数与整个相位环面相容。 | [共同观测与有限证书](replay/ch39-shell-universal-noise.md) |
| 在十一亿高度窗内，哪枚实际零点最像具名交汇零点？ | 首钟与差钟最大圆周距离的最近编号为 2,584,528,770，辨认参考编号的临界每钟误差约 5469.782 纳周。 | [完整零点计数与临界值](replay/ch39-actual-zero-clock-neighbor.md) |
| 能否指认一对全阶观测可混淆的带内与带外实际零点？ | 编号 2,852,211,511 与 2,584,528,770 在尺度至少 17 时，所有站、所有阶差异均小于给定绝对精度。 | [具名证书](replay/ch39-named-pair-all-orders.md) |
| 在尺度零至二十，哪些精确三步读数会丢失有向双钟？ | 恰有两个开区间，各尺度各有唯一共轭歧义对，四个边界均单射。 | [完整区间分类](replay/ch39-shell-cubic-ambiguity-bands.md) |
| 传播尺度也未知时，哪些精确观测能确定全部三个输入？ | 尺度零至二十时，站点零的二步与四步量配合全站三步读数，可同时恢复尺度与两钟。 | [尺度反演与四步证明](replay/ch39-shell-global-quartic.md) |
| 共同径向作用在整个局部相位盒能否唯一选出匹配顶输入？ | 完整规范流在首差根处的第二差对顶初值导数严格为负，参考零点有唯一带内顶根，三相位邻盒连续跟随。 | [变分流与热尾](replay/ch39-prime-two-top-uniqueness.md) |
| 固定参考双弧钟，素数二相位能改变多少而保留带内交汇？ | 在所查局部径向支上，允许相位恰成一区间，宽在 1419.40 至 1810.92 纳周之间。 | [端点与全塔尺度响应](replay/ch39-prime-two-top-endpoints.md) |
| 保留正质量核的符号后，具名双钟允许多宽的素数二相位窗？ | 完整顶带对应的连续相位宽度在 1420.89 至 1429.08 纳周，维持原场表和原标定。 | [有符号径向端点](replay/ch39-signed-prime-two-top-window.md) |
| 素数二相位上顶耦合的匹配斜率能否读出真空能？ | 在两个局部幂的径向模型中，一阶响应给出能量和零能临界斜率；增加八次项后需二阶响应。 | [顶斜率与径向真空能](replay/ch39-top-slope-vacuum-energy.md) |
| 有限相位移动能否分辨参考正能标定与非正能径向模型？ | 前移 200 纳周时，两个局部幂模型的移相顶值相差大于 4.45 乘十的负六次方。 | [有限移相判别与反演](replay/ch39-finite-phase-vacuum-energy.md) |
| 三个径向幂下，两次和三次平衡读数分别确定什么？ | 三个互异尺度唯一确定三个系数。参考点与前移 200 纳周的两次读数允许正能和零能共存，第三个探点将它们分开。 | [三尺度反演与二节点例外](replay/ch39-three-radius-energy-reconstruction.md) |
| 共同参考驻点下，两次移相的顶读数在多大误差时容许零能解？ | 对三个局部径向幂，每项误差的初次混淆阈值在 6.4119 与 6.4804 乘十的负十一次方之间。 | [临界误差与最先相交的零能模型](replay/ch39-radial-energy-top-noise.md) |
| 已知同一实际零点、全壳矩阵及 CKM 模方，能否确定 CP 的方向？ | 实六面势的共轭极小共用这些数据，折叠后的非零 J 取相反符号。 | [共轭分支与符号读数](replay/ch39-same-shell-flavor-conjugation.md) |
| 兼求传播尺度与两只弧钟，至少需要几个连续标量？ | 原十九站矩阵在参考盒内的最少读数为三个，可在两个站点上实现。 | [三项原壳读数及联合误差界](replay/ch39-three-shell-readings.md) |
| 从两端点扩展到整个相位区间，能把真空能符号的容许误差提高多少？ | 在给定的 1420 纳周区间及逐项绝对误差下，所有采样方案至多比端点已保证的容差提高 1.16%。 | [整条顶曲线的共同零能竞争者](replay/ch39-all-phase-radial-energy-noise.md) |
| 十九条简单谱线下，多少个正动量混合样本可判定静态树交换为零？ | 固定两组对角响应和裸交叠后，17 个精确复样本确定静态模长，具名实际零点给出 16 个不足。 | [十六点反例与十七点的留数约束](replay/ch39-proton-mixed-samples.md) |
| 改选实际零点能否消除六面味模型的共轭方向？ | 对整个差钟圆，两支保持相反且一致非零的 J；六面和六边坐标分别给出 5.4956 与 17.780 乘十的负六次方的模长下界。 | [所有实际零点上的共轭分支](replay/ch39-flavor-orientation-all-zeros.md) |
| 恢复原正八次项的预算，前移 200 纳周的顶读数还能容许零能吗？ | 预算为十的负十五次方时，精确读数给出正能下界；每项误差至多 8.8009 乘十的负七次方仍能区分原正能与全体非正能模型。 | [八次项预算与真空能符号](replay/ch39-bounded-yang-mills-energy.md) |
| 不限高度时，哪些实际零点能与参考的五站观测共用误差记录？ | 逐项误差十的负五次方时，混淆编号的自然密度约为 3.1333 乘十的负十二次方，其中逾 99.9997289% 离开原绝对差钟角带。 | [五站混淆密度及其角带条件比例](replay/ch39-raw-return-alias-density.md) |
| 固定最短整数味角色后，正规范角带内的五站混淆零点有多少通过两项味窗？ | 正带约 0.592641%，不设角带约 0.00632323%。负带的联合可行集为空，绝对角带的条件比例约 0.296321%。 | [数学说明](replay/ch39-gauge-alias-flavor-density.md) · [有理面积证书](replay/ch39-gauge-alias-flavor-density.json) · [复算](replay/ch39-gauge-alias-flavor-density.py) |
| 只测混合强度，多少个正动量足以恢复静态交换的模长？ | 十九个简单极点下，十七个强度构成有限多项式反演。给出原零点处十六种补充动量各自的精度代价。 | [强度插值与误差倍数](replay/ch39-proton-intensity-interpolation.md) |
| 在正带五站与味联合窗内，有限字的质子交换能靠相位在正比例零点上精确相消吗？ | 正比例要求伴随分子恒等。两条路径的正定交换在窗内参考编号给出实系数的最小奇异值大于 0.52840751。 | [条件密度、有限支撑及区间复算](replay/ch39-conditioned-proton-exchange.md) |
| 同一作用和完整的规范、希格斯边缘读数能否确定联合响应？ | 在第 11431 枚实际零点和十九点壳的两块相邻四面体上，两种正有理测度给出混合响应 ±1/2。固定计数测度时，保留相同弱场二次型的两种相位作用给出 ±i。 | [有限态和与复算](replay/ch39-common-action-wilson-higgs-response.md) |
| 单形局域权重能否决定混合 Wilson–Higgs 响应？ | 固定公共面时，两类纯边缘律决定响应。对公共顶点原有的 Higgs 场求和后，两组共用计数测度和纯边缘律的局域权重给出相反的混合响应。 | [证明与复算](replay/ch39-simplex-wilson-higgs.md) |
| 对共享顶点的完整 Higgs 定半径轨道积分后，两类纯边缘律能确定混合响应吗？ | 规范旋转不变测度下，动能使原两面因子失去纯规范边缘相等性。只增加右三角因子即可使两类纯边缘律与共同基线完全相同，欧氏混合响应约为 ±0.06687257328。 | [轨道积分、物理假设与复算](replay/ch39-higgs-orbit-response.md) |
| 反射正性能否用完整的规范和 Higgs 边缘律确定混合响应的符号？ | 第 11431 枚实际零点的两片条件欧氏模型有相同的完整纯场边缘律。两种作用的反射传递算子秩均为 3，跨片连通响应约为 ±0.03343628664。 | [有限模型证明与复算](replay/ch39-reflection-positive-wilson-higgs.md) |
| 在原规范角带内，味模型须选取正支到什么程度？ | 六面坐标的正支仍低于标定 68.81%；六边坐标达到千分之一相对容差须使正支比例超过 99.9770052903%。 | [规范角带与味取向偏置](replay/ch39-gauge-band-flavor-branch-bias.md) |
| 保留两条钟路与完整正质量谱时，什么有限读数区分正三和负三指标？ | 半格上每种标记五步闭路的基本表示实迹相差 1/5，四步及以下的可缩闭路均不分辨；去掉标记则两支分布相同。 | [五步取向读数的整数证明](replay/ch39-five-step-orientation-loop.md) |
| 两组五边形实迹能否在一张有限格上读回有向净指标？ | 对常整数分裂通量，奇偶排列的差给出 Pfaffian 及显式余项。原秩五模型四等分已能舍入出正三与负三。 | [五边形的有限格指标公式](replay/ch39-pentagon-pfaffian-readout.md) |
| 在一张格上知道全部带标记 Wilson 环，连续手征指标还可以相差多少？ | 常整数分裂通量下，步长为 1/N 的格确定模 N² 的指标。原秩五背景能复制全部 Wilson 数据的指标恰为 3+N²k。 | [指标余数与所有不可见通量提升](replay/ch39-finite-flux-index-residue.md) |
| 在同一有限格 Wilson 数据中，原正迹 Yang–Mills 二次型能否选出正三指标？ | 对原秩五常曲率分裂模型，最低能量为 42，首次改变指标需达到 42+8N⁴−22N²。 | [通量提升的精确能隙](replay/ch39-yang-mills-flux-lift-gap.md) |
| 允许格边间的光滑曲率时，完整的有限格链和正迹作用还能选定三代吗？ | 平凡丛可用任意小的 Yang–Mills 能量逐边复制正三背景；有限格上的输运完全相同，连续净指标为零。 | [光滑管联络与显式能量界](replay/ch39-smooth-holonomy-small-energy.md) |
| 如何在光滑联络中用七条闭路保证正三指标？ | 半格逐线相位误差至多 0.001 周、能量低于 82 且各线 Maxwell 残量的 L² 范数至多 0.21263 时，连续净指标必为正三。 | [近 Maxwell 条件与临界可积指数](replay/ch39-near-maxwell-chiral-index.md) |
| 不逐线测量时，能否从规范不变迹识别光滑分裂背景的正三指标？ | 在半格上 55 个归一复迹、能量小于 82 及总 Maxwell 残量至多 0.04337 给出有误差的判据。 | [五边形扇区的有限 Fourier 读出](replay/ch39-gauge-invariant-chiral-index.md) |
| 第四问的六个非实频率加一个静态 TT 读数能否辨认无质量极点？ | 共用零接触项的两套正谱在七点严格相同。一套有留数 20 的双偏振无质量极点，另一套只有严格有隙的连续谱。树级目标的精确正谱饱和值仍能强制零质量支撑。 | [证明](replay/ch39-seven-frequency-gravity-spectra.md) · [复算](replay/ch39-seven-frequency-gravity-spectra.py) · [有理数据](replay/ch39-seven-frequency-gravity-spectra.json) |
| 给定独立正质量隙，原两条 TT 滤波实读数须多精确才保证两个无质量偏振？ | 给出全部相容留数矩阵，允许矩阵不对易。无量纲间隙为 1 时，每条读数的绝对算子误差严格小于 $20/39$ 恰能保证秩二，边界可降至秩一或零。 | [证明](replay/ch39-tt-mass-gap-probes.md) · [复算](replay/ch39-tt-mass-gap-probes.py) · [有理数据](replay/ch39-tt-mass-gap-probes.json) |
| 没有正质量隙时，两条 TT 读数能否保住两个零质量偏振？ | 独立的低质量累积权重包络给出最小矩与锐误差半径。归一化例中的半径为 $20/69$，临界点可由连续延伸到零的正质量谱取等。 | [分层积分证明](replay/ch39-tt-soft-weight-atom.md) · [复算](replay/ch39-tt-soft-weight-atom.py) · [证书](replay/ch39-tt-soft-weight-atom.json) |
| 平移平均的 55 项复迹能否在光滑五线分裂上无残量先验地识别正三指标？ | 半格的连续 Haar 均值逐项复数误差至多 $10^{-11}$，且总曲率能量 $E<82$，则净指标必为 $+3$。能量 82 有精确同迹的指标 $-9$ 见证。 | [连续通量与显式整数解码界](replay/ch39-averaged-traces-chiral-index.md) |
| 能否用实际 ζ 零点的四素数基点从固定光滑场读出手征，并给全体场共同截止号？ | 固定场的 55 项经验均值在原弧钟正测度窗内仍趋 Haar。前八枚实际零点的单 Fourier 模式场，55 项最大合并误差小于 2.281 × 10⁻¹²。任意有限前缀都存在一个指标零、任意小能量的共同场精确复制全部目标闭路。 | [书面证明](replay/ch39-prime-basepoint-chiral.md) · [Arb 复算](replay/ch39-prime-basepoint-chiral.py) · [证书](replay/ch39-prime-basepoint-chiral.json) |
| 半格七回路的逐线平移平均能否在低能量下判定净指标 +3？ | 在光滑平行五线模型中，35 项平均同相亏损各至多 $1/44000$，且 $E<82$，即可恢复参考调和通量及净指标 $+3$。原加权作用预算为 $E_B<1394$。固定场的有限随机抽验有显式误接受界。 | [证明与精确复算](replay/ch39-translated-wilson-chiral-index.md) |
| 原秩五 Wilson 作用能否替代正三指标的外加能量上界？ | 周与单位 Haar 归一的参考值为 1290。作用严格低于 1394 即推出无权能量低于 82。在平行五线分裂上，半格 55 项复迹及合并 Maxwell 残量仍须达标。同一作用允许逐边输运与参考相同、积分作用恰为 1290 的零指标离壳场。 | [证明与精确复算](replay/ch39-filtered-action-chiral-budget.md) |
| 原 13 格过滤作用在同一半格 Wilson 观测类中首次改变指标的代价是多少？ | 常曲率五线分裂下最小能量为 1290、指标 +3；首次变指标的精确能量为 1991、指标 −9，比 1394 的充分阈值高 597。原生十三等分观测格的首个竞争能量为 4835366、指标 −504。 | [有限枚举证明](replay/ch39-filtered-flux-lift-gap.md) · [整数证书](replay/ch39-filtered-flux-lift-gap.json) |
| 不预置 Wilson 读数，原过滤作用会在正三指标扇区选中参考吗？ | 固定五步度量、平行五线分裂与平凡行列式。正负三最低 594，正负一最低 550，正负二最低 340，零指标最低 0。正三且五线曲率非零、全异时最低 890，参考为 1290。 | [固定度量的扇区极值](replay/ch39-released-filtered-split-minima.md) · [整数证书](replay/ch39-released-filtered-split-minima.json) |
| 原十三格过滤味作用加实线性指标项能否选中正三？ | 全部行列式一拓扑扇区的锐阈值为 34√5。次临界仅平坦取到极小，临界平坦仍极小，超临界沿所选符号无下界。固定有限格全部输运保留每个光滑扇区的下确界。 | [书面证明与整数复算](replay/ch39-filtered-real-index-tilt.md) |
| 加入零内部度量应力后，原 13 格过滤作用能否选回参考？ | 无 Wilson 读数、行列式一的平行谐和五线内，连续净指标正负三的最低值均为 1290。固定标记时每个符号有 20 个曲率多重集，均由参考的标记置换得到。 | [有限搜索证明](replay/ch39-stationary-filtered-split-minima.md) · [整数证书](replay/ch39-stationary-filtered-split-minima.json) |
| 原 13 格 Wilson 过滤作用的 1290 驻点在同一丛上是否局部极小？ | 行列式一的光滑共闭对角 Fourier 变分给出归一作用 Hessian [-16256.030850, -16256.030849]，固定拓扑及谐和扭转。正负三的各 20 个标记曲率多重集均继承负方向。 | [证明](replay/ch39-filtered-diagonal-hessian.md) · [区间证书](replay/ch39-filtered-diagonal-hessian.json) · [有理复算](replay/ch39-filtered-diagonal-hessian.py) |
| 原秩五过滤驻点的物理负模与费米径向对数有何定量关系？ | 采用已发表的乘积动能，Cartan 块至少有 36 个实负质量标量。共同分支的未重求和高斯虚部大于 194046.93 倍的 \(Ky^3\)。普通迹比较作用在实际零点 99,596 的 80 个实负模给出 无量纲平方和 17.5000906 至 17.5000908。 | [规范约束与定量证明](replay/ch39-filtered-cartan-gaussian.md) · [Arb 复算](replay/ch39-filtered-cartan-gaussian.py) |
| 同一正三五线丛上的原 13 格非线性作用有极小吗？ | 固定度量与谐和扭转时，下确界在 817.738589 至 1216.869877 内，比 714 高出逾 103.738589。原两线负方向有限振幅降至 1241.246585 以下。三线等间隔相移给出更低上界。下确界在库仑规范的 H¹ 完备化中达到。 | [分析证明](replay/ch39-filtered-diagonal-infimum.md) · [有理证书](replay/ch39-filtered-diagonal-infimum.json) · [复算](replay/ch39-filtered-diagonal-infimum.py) |
| 固定有限 Wilson 图上每条原始输运后，原 13 格作用的 1290 驻点还能下降吗？ | 同一分裂丛及原谐和扭转下，逐边输运严格相等，原生有限基点图的 Hessian 小于 −11621。精确同图的下确界等于无图约束的强 Sobolev 下确界，所有平移方格均固定时则不能下降。 | [书面证明](replay/ch39-filtered-exact-graph-descent.md) · [有理复算](replay/ch39-filtered-exact-graph-descent.py) · [证书](replay/ch39-filtered-exact-graph-descent.json) |
| 一般酉联络的完整格边与点态曲率帽能否确定连续净指标？ | 逐顶点酉对齐后用曲率控制三角形输运。原五线参考在每轴五等分、逐边误差至多 0.001 及已知曲率帽下确定连续净指标 +3。 | [有限格的丛同构判据](replay/ch39-curvature-cap-link-index.md) |
| 有限曲率能量频谱和原 Wilson 作用能否锁定一般 $SU(5)$ 的连续手征指标？ | 作用至多 1290，完整边矩阵统一误差至多 0.001。坐标带宽 0、1、2 时，用迹零曲率改进后每轴 6、11、15 等分足以锁定连续净指标 +3。零指标非分裂场可等作用并复制任意指定有限图。 | [证明与见证](replay/ch39-finite-spectrum-chiral-resolution.md) · [有理数复算](replay/ch39-finite-spectrum-chiral-resolution.py) · [证书](replay/ch39-finite-spectrum-chiral-resolution.json) |
| 实际零点的互补小方环配对能否读出一般固定秩五场的连续净指标？ | 每基点六个实混合迹，给出含有序输运、读数和 Haar 求积的显式半整数误差判据。首八枚正零点的四素数基点回放原常曲率 +3 场和非对易 −3 场。 | [证明](replay/ch39-mixed-plaquette-index.md) · [Arb 复算](replay/ch39-mixed-plaquette-index.py) · [证书](replay/ch39-mixed-plaquette-index.json) |
| 能否用有限实际 ζ 零点正权规则统一测量四素数 Haar 矩？ | 首 512 枚内的 89 个基点精确覆盖三值频率立方及四对二倍轴频率；有理权复矩误差小于 4e-14，非恒定混合方环场的总误差小于 0.258171。 | [证明](replay/ch39-positive-zeta-quadrature.md) · [Arb 复算](replay/ch39-positive-zeta-quadrature.py) · [证书](replay/ch39-positive-zeta-quadrature.json) |
| 有限标记格链识别一般酉丛需要多强的积分曲率限制？ | 固定曲率 L^p 预算在 p>3 时给出统一细格判据。p≤3 时，光滑平凡丛可逐边复制 +3 参考，复制曲率范数任意小。 | [临界曲率指数与复算](replay/ch39-critical-curvature-edge-index.md) |
| 55 个可缩 Wilson 迹加精确无源 Yang–Mills 方程，能否识别连续净指标？ | 允许秩二块与不同拓扑扇区时，指标 0 与 6 均可在任意正误差内逼近原 55 项读数，两支能量同为 42+6√5<82。 | [解析反例与逐字证书](replay/ch39-source-free-holonomy-indices.md) |
| 原 Wilson 动能预算能否排除普通 YM 的荷三冒泡反例？ | 泡外光滑趋于参考曲率帧时每单位净点荷至少增加 34√5；指标 0 与 6 的两支下极限至少 1290+102√5>1394。单单位失荷及由原动力学导出参考极限仍开放。 | [缺陷不等式与有限复算](replay/ch39-filtered-action-bubble-defect.md) |
| 同一实际 ζ 零点同时选取无源联络及四素数观测基点，能否混淆手征？ | 原正有号差钟带 93.405–93.423 纳周、素数二四分之一周窗，任给正复迹容差，充分窄固定首钟窗内下极限成功比例至少 99.680512%，计重自然下密度至少首钟窗宽乘 4.48562304×10⁻¹²。先取编号极限再缩窗，条件比例趋 1。两支精确无源、指标 0 与 6、能量同为 42+6√5<82，首钟阈值及具名命中未知。 | [书面证明](replay/ch39-same-zero-prime-transport-alias.md) · [有理复算](replay/ch39-same-zero-prime-transport-alias.py) · [证书](replay/ch39-same-zero-prime-transport-alias.json) |
| 格边输运都精确相同、场方程残量任意小时，能否辨认连续净指标？ | 在格边以外放入局部单位荷，能量低于 82 的光滑 SU(5) 联络可以有从 −5 到 11 的每个整数指标。 | [格外瞬子的构造及能量换算](replay/ch39-off-graph-instanton-derivation.md) |
| 同一实际零点固定链输运后，轴向质量源能读出有号手征吗？ | 连续费米子探针的一次相位比可区分格外泡的 17 个见证指标；只用能量帽时 37 阶相位足够。原十九站核在第 11366 枚零点逐扇区读出 i。 | [固定链的轴向质量源](replay/ch39-fixed-transport-axial-source.md) |
| 顶值穿出允许带的两个端点会不会同时失稳？ | 在所查 2400 纳周全段，四角与半径均局部稳定，能量为正，纯素数二保有严格优势。 | [五维曲率与真空能](replay/ch39-prime-two-stable-window.md) |
| 固定顶输入后，容差缩小如何改变近交汇零点数？ | 对固定的 0.8621，参考邻盒的计重自然密度随小容差一阶缩放，系数由完整残差的素数二相位导数给出。 | [局部密度公式](replay/ch39-fixed-top-small-tolerance.md) |
| 读取素数二的全域带内解析规则能覆盖精确交汇吗？ | 延拓至外侧相位迫使局部精确匹配密度为零，两端残差小于等于十的负九次方至少需要 175632 次三角带宽。 | [解析限制与有限次数](replay/ch39-prime-phase-top-bandwidth.md) |
| 只读一个有效差角能逼近完整交汇顶值到什么程度？ | 参考邻盒上误差小于七乘十的负八十九次方；只读首钟、平衡尺度及有限奇素数的连续顶规则局部精确命中密度为零。 | [有效角与热塔误差](replay/ch39-effective-angle-top-clock.md) |
| 壳上任意长度游走的终点频率能给出具名顶值吗？ | 对十九站的两种等权游走，任意起点与终点子集均避开顶值和顶值平方，有限步整数证书覆盖全部深度。 | [终点事件的有理排除](replay/ch39-terminal-shell-top.md) |
| 让弦截断与回头记忆改变，终点频率能否进入具名顶带？ | 二十三种截断、两种步法与两种权重的九十二种组合全部排除，涵盖每个起点及所有有限深度。 | [全截断计数](replay/ch39-shell-cutoff-terminal-census.md) |
| 若允许读取整条等权路径，哪些成功概率能与起点无关？ | 任意正步数只得到零、二分之一和一。固定相同步数独立重复，首次可共同进入具名顶区间需 37 条路径。 | [整路径计数与共同分母](replay/ch39-shell-common-walk-top.md) |
| 不看站点，只观察末端弦长，最少几步能读出精确公平比特？ | 单弦的三个奇偶条件矛盾且在任意前缀后仍受阻，两条有序弦长有一张共同成功表。 | [两步公平比特](replay/ch39-shell-blind-fair-bit.md) |
| 固定四条路径而让步数不同，可以得到怎样的共同精度？ | 同一张四步数表对所有起点实现任意给定位数的七进制概率。十三位网格已含具名顶值区间内的数。 | [模七提升与显式步数](replay/ch39-shell-seven-adic-walks.md) |
| 坐标置换对称性会排除某些与起点无关的联合路径概率吗？ | 对任意有限正步数表，稳定子轨道和度数类的模三循环保证所有可行共同概率都能由对称事件实现。 | [对称读出的完整分类](replay/ch39-shell-symmetric-path-events.md) |
| 逐位七进制读出实际最少需要几条游走？ | 一位需两条、二至四位需三条、五位起恰需四条；整数周期证书覆盖全部可能正步数。 | [最小条数与全周期证明](replay/ch39-shell-seven-adic-minimum.md) |
| 哪一个最小素数允许游走条数有界而共同读出精度任意提高？ | 最小素数为七。对具名顶带的二进分数，允许不等步数后共同入带恰需十八条游走。 | [最小素数与二进条数](replay/ch39-shell-first-unbounded-prime.md) |
| 用四条游走共同取得具名十三位七进读数，最少要并行走多久？ | 最长路径恰需 16,243,653,086 步，最短并行时间下的最小总步数为 42,454,653,963。 | [步数全局最优性](replay/ch39-shell-shortest-seven-adic-top.md) |
| 只读五个原始返回量，在十一亿高度窗内能否认出交汇零点？ | 辨认参考编号的临界每站绝对误差位于 (0.0000295663639, 0.0000295663694)；最近竞争编号为 1,190,837,029。 | [实际零点计数](replay/ch39-raw-moment-zero-id.md) |
| 五站每项误差一乘十的负五次方，扩大高度窗后能否识别具名交汇零点？ | 十三亿五千万以内仍可识别。新增高度片穷尽 1743 个端点计数窗，更远高度按片检验。 | [观测混淆普查](replay/ch39-shell-zero-alias-census.md) |
| 五站原始返回量每项允许 \(10^{-5}\) 的绝对误差时，111 亿高度内能否辨认参考零点？ | 旧证书接续第 0–39 片，69,812 个计数窗内无混淆命中。在高度 11,100,000,000 内的 35,848,840,207 个计重正零点中，只有参考编号可与其共用容许观测。 | [数学说明](replay/ch39-shell-zero-alias-prefix.md) · [逐片证书](replay/ch39-shell-zero-alias-prefix.json) · [公开归档验证器](replay/ch39-shell-zero-alias-prefix.py) · [ZIP](ch39-omega-math-replay.zip) |
| 五站原始返回量每项允许 \(10^{-5}\) 的绝对误差时，能否辨认参考零点？ | 续接 11 亿首项研究，第 0–88 片的 155,337 个计数窗内混淆命中为零。到高度 23,350,000,000 的 78,175,359,051 个计重正零点中，只有参考编号可与其共用容许观测。 | [数学说明与端点](replay/ch39-shell-zero-alias-prefix-000-088.md) · [89 片机器证书](replay/ch39-shell-zero-alias-prefix-000-088.json) · [复算](replay/ch39-shell-zero-alias-prefix-000-088.py) · [第 0–39 片清单](replay/ch39-shell-zero-alias-prefix.json) · [ZIP](ch39-omega-math-replay.zip) |
| 如何减少五站实际零点混淆普查的端点计数？ | 用已证有理外多边形裁剪绕线。第 0 片从 1,743 窗降到 380 窗，第 812 片从 1,745 窗降到 382 窗。两种方法的完整命中表一致，两片共 0 个混淆编号。 | [证明与复算](replay/ch39-polygon-zero-alias-scan.md) · [证书](replay/ch39-polygon-zero-alias-scan.json) |
| 五站返回量的多边形候选窗能否少做全带零点计数？ | 先对闭计数窗做一次 ζ 区间排除，未决时保留原计数与隔离。约 \(10^{11}\) 高度预选 12 窗，排除 8 窗，端点计数由 24 降至 8，实测 17.606 秒降至 5.936 秒。另在 7.5 亿至 10 亿全片排除 323 窗，余 57 窗普通计数为空。 | [闭端点证明与复算](replay/ch39-closed-polygon-zeta-filter.md) · [逐窗证书](replay/ch39-closed-polygon-zeta-filter.json) |
| 怎样逐片续做五站返回量的混合零点普查？ | 第 0 片的 380 个多边形窗中，闭区间 ζ 排除 313 个，余 67 个以全带计数验证，命中为零。逐窗证书可重放，连续前缀可合并原 box 分片和多边形分片。 | [方法与复算](replay/ch39-hybrid-zero-strip.md) · [第 0 片证书](replay/ch39-hybrid-zero-strip-part-000.json) |
| 五站每项误差 \(10^{-5}\) 时，三千亿高度内哪些实际零点与具名编号混淆？ | 覆盖全部 1,196 片，端点实际计重序号 1,126,299,962,135。续扫确认 1 个额外混淆编号，为 766,838,725,799。 | [范围与复算](replay/ch39-shell-zero-alias-height-300b.md) · [机器证书](replay/ch39-shell-zero-alias-height-300b.json) · [回执 ZIP](replay/ch39-shell-zero-alias-height-300b-receipts.zip) |
| 极点接地后，用一个站点返回能否排除五站原始读数的实际零点混淆？ | 原编号 6 的中性返回概率分别约为 0.80245862、0.98177500。第六项绝对误差至多 0.08965818802599 时，三千亿高度内恢复具名参考零点的唯一辨识。 | [书面模型证明、运行条件与复算](standalone/ch39-grounded-site-return/README.md) · [区间证书](standalone/ch39-grounded-site-return/certificate.json) |
| 原十九点壳的中性站点返回在固定黎曼零点窗中偏向哪一侧？ | 半宽 \(1/32\) 的角频带只含素数 19。高度 2048 的 1,561 枚实际零点给出约 −1.3933 个百分点的返回偏差。至 8192 的 8,049 枚零点在扣除极点与无穷位后距精确素数项小于 \(2.815\times10^{-5}\)。 | [证明与范围](standalone/ch39-grounded-site-prime19-window/README.md) · [区间证书](standalone/ch39-grounded-site-prime19-window/certificate.json) · [复算](standalone/ch39-grounded-site-prime19-window/replay.py) |
| 严格正高度制备在有向立方壳上会留下 CKM 的 CP 奇均值吗？ | 计重实际正零点的无权均值趋零。有限前缀可有两种符号。原素数 19 固定窗在两个已发表截断及全正高度上给负均值。 | [定义域、证明和复算](standalone/ch39-positive-zero-cp-mean/README.md) · [区间证书](standalone/ch39-positive-zero-cp-mean/certificate.json) |
| 素数 19 固定窗中，裸 Regge 平均值与方差是否都有限？ | 四次 sinc 在两种归一化权重下均值有限而方差发散。同尺度六次 sinc 的角频半宽为 3/64，仍只隔离素数 19，且两种权重的方差均有限。 | [书面证明、证书与复算](standalone/ch39-prime19-regge-fluctuations/README.md) |
| 固定中心和宽度的 sinc 双窗何时给出有限裸 Regge 涨落，同时隔离素数 19？ | 实际零点上裸系数的 \(p\) 阶矩当且仅当 \(p<m-1/2\) 有限。调制带只留一个素数幂当且仅当 \(1\le m\le7\)。方差首次有限于 \(m=3\)，改用该窗使高度 8192 的中性返回均值增加约 \(5.961\times10^{-6}\)。 | [证明与范围](standalone/ch39-sinc-regge-moments/README.md) · [证书](standalone/ch39-sinc-regge-moments/certificate.json) · [复算](standalone/ch39-sinc-regge-moments/replay.py) |
| 三千亿高度内，能否用接地壳顶底比 19:1 区分五站返回混淆？ | 原两枚零点的五站误差盒在每项 10⁻⁵ 时相交。素数 19 归一余弦异号，严格差大于 1.70。承接已公开的 1,196 片普查，前五项各保留 10⁻⁵，第六项误差至 109/128 时，参考编号 2,852,211,511 在原高度窗内唯一。 | [证明、Arb 复算与证书](standalone/ch39-prime19-zero-alias/README.md) |
| 同一反射作用在五站几何混淆的真实零点上保留哪些读数？ | 保持原场表及标定。固定紧化尺度和各自钟中心，留出点在全顶带的规范最小极差 >1.0686，五表示各保留 (3,0) 手征模，正向 13 项味读数均在千分之一内。中心纯素数赢家由 2 变为 31，给定半径角盒排除纯 2 及非负能径向驻点（允许有限素数份额变分）。 | [四部门对照、证明及复算](standalone/ch39-four-sector-alias-holdout/README.md) |
| 首钟漂移时，五站三步读数在什么精度下仍能辨认规范角带？ | 传播尺度从零到二十，给出各段保证局部参考差钟在带内的绝对误差阈值。 | [五站差钟分辨率](replay/ch39-shell-local-clock-resolution.md) |
| 五站读数和平衡尺度的误差会传成多大的顶耦合不确定度？ | 在具名零点邻盒上分别给出测量误差与对数尺度误差的系数，并保留完整热塔的绝对余项。 | [观测到顶耦合的误差界](replay/ch39-shell-readout-top-precision.md) |
| 传播衰减需要从数据校准时，如何传递到顶值误差？ | 加入站点零的一次二步观测，对零至二十的尺度段给出其独立误差系数，涵盖零尺度。 | [衰减校准与顶值](replay/ch39-shell-uncertain-scale-readout.md) |
| 十个形状通量能由整格自动选择吗？ | 每个三角模二类的最低代表恰为一对取向，下一平方范数为 11；允许扇区间另行置换会强制共同系数和原形状力为零。 | [整格选择与置换](replay/ch39-triangle-flux-parity-gap.md) · [有限证书](replay/ch39-triangle-flux-parity-gap.json) |
| 经过一个整剪切周期，哪些三角模二类保持最低？ | 穷尽 63 类，8046/8064 个类与闭段对有整段二次式证书。 | [剪切格壁](replay/ch39-integral-shear-parity.md) · [有理数据](replay/ch39-integral-shear-parity.json) |
| 首枚单素数交点在所有整数平方预算下能否保留？ | 对该实际编号、两种原温比和每个整数块长，第一盒命中恰在仅含素数 2 且温比为 29/15 时发生。从 3 起所有有限截止均排除。 | [三谐波与全预算分类](replay/ch39-earliest-square-budget-classification.md) · [区间证书](replay/ch39-earliest-square-budget-classification.json) |
| 84 个指定实际零点在所有整数平方预算上能否进入第一规范盒？ | 逐实际编号连接前三个素数谐波的 RH 上界与有限事件，认证 6 个命中编号。 | [全截止普查](replay/ch39-square-budget-ordinal-census.md) · [逐编号数据](replay/ch39-square-budget-ordinal-census.json) |
| 两枚等权素数能在实际零点上共同给出角真空与精确规范交点吗？ | 素数 2 和 3 各一份，在第 4,677,296,508 枚零点选中负角并通过原两钟容差，允许顶带内有精确三支交点。三枚等权素数亦有实际见证。 | [等权素数与共同能标](replay/ch39-equal-prime-thermal-crossings.md) · [全闭盒证书](replay/ch39-equal-prime-thermal-crossings.json) |
| 两个等权素数真空能否共用一个顶夸克输入精确交汇？ | 两个解包围相隔至少 0.00172。各选能标时，共用顶输入的最佳逆耦合极差在 1.02380 至 1.54094 乘以十的负五次方之间。 | [证明与重放](replay/ch39-equal-prime-shared-top.md) · [三十段闭区间](replay/ch39-equal-prime-shared-top.json) |
| 三支低能规范输入与顶输入都可动时，两个素数壳真空能否共用精确规范交点条件？ | 整个四维输入闭盒内，两枚各选能标时至少一枚的逆耦合极差超过 0.0000114269。 | [四项输入的变分比较](replay/ch39-equal-prime-common-gauge-inputs.md) · [有向残差证书](replay/ch39-equal-prime-common-gauge-inputs.json) |
| 高度二十亿内两种等权处方的双钟命中能否共用低能条件？ | 三个编号各自可以精确交汇，任两枚都不能共用四项输入精确交汇，三枚可以同时通过原容差。 | [完整分类](replay/ch39-equal-prefix-common-input-census.md) · [三个比较](replay/ch39-equal-prefix-common-input-census.json) |
| 第三个低高度双钟命中放开非增素数份额后是否保留？ | 局部曲率超过 1.63165，前两枚等权在全部非增份额上唯一胜出。 | [曲率与全前缀比较](replay/ch39-local-curvature-third-prime-ground.md) · [有限证书](replay/ch39-local-curvature-third-prime-ground.json) |
| 让实际零点编号也变分时，两钟加归一化壳能量会选中三个第一盒真空吗？ | 同一温比与处方下，第 1312004631 枚给出严格更低且通过双钟的角极小，角约为正 4.395 纳周。 | [竞争构型与能隙](replay/ch39-clock-ordinal-energy-competitor.md) · [区间证书](replay/ch39-clock-ordinal-energy-competitor.json) |
| 以能量和两钟误差作单调评分能选出三个第一盒真空吗？ | 同一枚更早零点在三个指标上同时严格优于三个目标。 | [单调评分的反例](replay/ch39-clock-pareto-ordinal-test.md) · [三项改善](replay/ch39-clock-pareto-ordinal-test.json) |
| 同时改善三个目标的编号能否自行选中标签并精确规范交汇？ | 第 3485129958 枚唯一选择素数 2，角约负 4.8823 纳周，每个原顶输入均有强耦合值在 1.05696 与 1.05704 之间给出精确交汇。 | [全域变分与规范交点](replay/ch39-clock-dominating-prime-ground.md) · [闭盒证书](replay/ch39-clock-dominating-prime-ground.json) |
| 三个角真空的两两分离需要多细的素数相位读数？ | 每个坐标取 17 位二进小数，六个整数符号给出三个严格分离的角盒。 | [有理包围](replay/ch39-three-ground-finite-separation.md) · [实际零点格](replay/ch39-three-ground-dyadic-cells.json) |
| 两种预选等权素数热迹在二十亿高度内还有哪些实际双钟角命中？ | 全部绕数、原两钟容差、全第一规范盒与两种角符号的穷举证书。 | [实际编号普查](replay/ch39-equal-label-zero-census.md) · [计重](replay/ch39-equal-label-zero-census.json) |
| 通过双钟的八素数真空能否在原顶带精确交汇？ | 八枚素数的十二份整数标签通过规范容差，第一、第三支相等时另一规范差在全顶带有确定的负号。 | [完整角与规范残差](replay/ch39-square-clock-gauge-flow.md) · [分段流](replay/ch39-square-clock-gauge-flow.json) |
| 连阈值和份额也由标签热迹的能量选择时，能否保持精确交点？ | 在所有按素数大小非增的有限份额中，两枚实际零点分别唯一选中最初两枚、三枚等权素数，保留精确交汇，并有到其他等权前缀的能隙。 | [全前缀变分与稳定性](replay/ch39-monotone-label-energy-selection.md) · [能量区间](replay/ch39-monotone-label-energy-selection.json) |
| 单副本的非增份额在多个副本的素数标签交换下仍被动吗？ | 两枚等权素数到三个副本、三枚等权素数到两个副本即能用一次有限换位降低参考成本；加强被动性有严格的壳能量代价。 | [整数乘积与能隙](replay/ch39-prime-label-finite-passivity.md) · [有限复算](replay/ch39-prime-label-finite-passivity.py) |
| 对所有有限支撑，几个副本足以由标签被动性唯一选中素数 2？ | 允许空素数标签参与交换时，两副本只允许 2、3 上的非增份额，三副本唯一允许素数 2；在两个实际零点重算角与能量。 | [全部有限份额的分类](replay/ch39-three-copy-prime-selection.md) · [逐编号复算](replay/ch39-three-copy-prime-selection.json) |
| 等权交点的素数相位需要读到多少位才能确定角窗？ | 两个实际编号只需各相位坐标二进小数二十位，即可用有理算术确认角力符号；整个角窗通过双钟、顶带交汇检查。 | [有限读数与有理重放](replay/ch39-equal-label-finite-readout.md) · [整数符号](replay/ch39-equal-label-finite-readout.json) |
| 在看到实际素数相位后任意选整数预算与块长，能否使固定顶输入的精确交汇有正密度？ | 在有界提升和光滑恢复闭片上仍为零密度。大预算的一致估计结合 RH 平滑素数和与实际零点上的前缀最大值界。 | [自适应预算与密度](replay/ch39-adaptive-square-budget-density.md) · [有限高度例](replay/ch39-adaptive-square-budget-density.py) |
| 顶初值与素数权全部预选后，可达到哪些规范精度？ | 对每个正容差，正下密度的实际编号能选到光滑背景、精确短线角极小及容差内规范交汇。对全顶带另有三十段有限证书。 | [固定输入的任意精度](replay/ch39-preset-top-gauge-residual.md) · [区间复算](replay/ch39-preset-top-gauge-residual.py) |
| 顶输入和素数权都预选后，有哪些实际编号？ | 已为 5 个顶输入闭段列出固定恢复背景的有限编号见证。 | [证书及适用范围](replay/ch39-preset-ordinal-search.md) · [数据](replay/ch39-preset-ordinal-search.json) |
| 全部输入预选而共用钟允许有界周移时，精确交汇的编号有多常见？ | 精确角驻点与严格三耦合交汇的共同命中密度为零；逐步收紧容差时上密度趋零。 | [正则性与有界校准证明](replay/ch39-bounded-clock-exact-crossing-density.md) |
| 把全部壳权固定给素数 2 后能否在极小角精确交汇？ | 原顶带两个端面在整个绝对角段异号。存在正下密度的光滑自洽编号，各可选带内顶初值。 | [单素数与顶输入带](replay/ch39-single-prime-exact-crossing.md) · [区间证书](replay/ch39-single-prime-exact-crossing.json) |
| 固定单素数 2 的规范可达窄角段，其第一枚两钟编号是多少？ | 第 11,896,671,922 枚，全相位圆、全部较低绕数与实际零点已覆盖。 | [最小性与适用范围](replay/ch39-first-single-prime-crossing-ordinal.md) · [重放](replay/ch39-first-single-prime-crossing-ordinal.py) |
| 三个已知精确交点盒中，哪一对能用统计壳选中？ | 在原两个温比和恢复域，任何有限素数及权重的壳在第二、三对盒都没有驻点。 | [全相位圆盘的排除](replay/ch39-gauge-crossing-shell-disk.md) · [复算](replay/ch39-gauge-crossing-shell-disk.py) |
| 高度二十亿内，双钟的共同校准能否解释两个不同编号？ | 在差钟绝对改变量至多 $2^{-48}$ 的范围，83 个可命中编号的允许区间跨编号两两分离，最小钟速间隔约为 2.158377203e-20。 | [结论与范围](replay/ch39-common-clock-zero-certificate.md) · [计重证书](replay/ch39-common-clock-zero-certificate.json) · [复算](replay/ch39-common-clock-zero-certificate.py) |
| 居中 Poisson 制备命中两支原窄规范角窗的概率有多大？ | 两支并集的单次概率严格小于 $1.449967033424\times10^{-7}$，独立重制备的平均首次命中次数严格大于 6,896,708.52。对 $29/21$ 加 $p=2,3$ 各 $0.001$ 周的门后，高度 $10^{10}$ 内 707 个整盒逐一排除，单次概率严格小于 $1.617614666\times10^{-8}$，平均首次命中次数严格大于 61,819,419.74。 | [推导与范围](replay/ch39-centered-poisson-gauge-windows.md) · [逐盒与逐格证书](replay/ch39-centered-poisson-gauge-windows.json) · [复算](replay/ch39-centered-poisson-gauge-windows.py) |
| 固定等幅两臂的有限 Haar 相位积分能否选中六枚实际 Wilson 角？ | 原 $\lambda=5\times10^{-8}$ 下，低、中四枚各有唯一 $\tau>0$，其实际绝对角是自身固定联络短线圆的唯一极小绝对角。两枚外支对每个 $\tau>0$ 均有向零降能方向。四枚的共同 $\tau$ 尚待确定。 | [条件配分、全圆证明和 Arb 证书](replay/ch39-two-arm-finite-haar-wilson.md) |
| 实际零点与同编号平滑高度给两臂 Wilson 干涉的低能权带来多大差异？ | 在除以 $T$ 的尺度上，严格递减多项式权重在每个固定素数幂载频有严格正的 Poisson 核偏差，混合质因子载频的极限为零。按编号平均后差在 $1/\log T$ 尺度，低能权的有限阶系数可精确复算。 | [逐谐波证明与有理复算](replay/ch39-two-arm-prime-power-energy-bias.md) |
| 六枚实际零点在等幅两臂的自由素数相位上能否驻定？ | 固定 p=2、零偏移和原势独立于素数相位。对 $1\le\lvert\ell\rvert\le2^{53}$ 的全部有号绕数，两种到整数格的距离都严格大于 $12096177\,2^{-80}$ 周。 | [两种驻点条件、24 行整数证书及复算](replay/ch39-six-zero-two-arm-stationarity.md) |
| 三十个整数载频在六枚实际零点的等幅两臂自由相位上能否驻定？ | 对每个 $2\le m\le31$ 和 $1\le\lvert\ell\rvert\le2^{53}$，两个闭窗计数均为零。 相位弧度导数绝对值严格大于 $0.0048\,2^{-72}\lvert\lambda\rvert$。 | [统一有限界与单文件复算](replay/ch39-thirty-carrier-wilson-stationarity.md) |
| 同一素数钟的两条反号路径能否选中已有规范匹配的六枚实际零点？ | 固定两档质量模型并加预设等幅反号交叉作用后，每个稳定联络的连续极小绝对角在 $(9.27,73.82)\times10^{-9}$ 周。六枚的有符号实际能量各高于联合下确界 $8.97\times10^{49}\,\mathrm{GeV}^4$。三钟 Haar 给出实际编号逼近，精确取得仍待确定。 | [作用、曲率、六点能隙与复算](replay/ch39-two-fixed-mass-prime-clock-cross-action.md) |
| 同一等幅素数相位做均匀统计平均后，短线 Wilson 角如何随尺度改变？ | 定义无量纲统计参数 $\tau$。均匀积分在 $\tau\ge1.17\times10^{-14}$ 时唯一选零角，在 $0<\tau\le6\times10^{-20}$ 时所有极小绝对角落在 9.27–73.82 纳周之间。原全尺度规范流排除两段。另有指定有限均匀相位范围的复算。 | [Bessel 估计、闭带边界与复算](replay/ch39-two-fixed-mass-statistical-prime-phase.md) |
| 预设正 $K$ 边形量化素数相位时，零温 Wilson 角能否满足规范容差？ | $K=1,2$ 唯一选零角。所有 $K\ge3$ 的固定背景全局极小满足 $8.0283<10^9\lvert d\rvert<73.805$。新增六个闭盒与原恢复角带在 $9.27\times10^{-9}$ 闭合，在全能标、全顶输入上给 $\Delta>0.0035$。 | [扇区频率、活跃分支证明与全塔复算](replay/ch39-finite-cyclic-wilson-character-minima.md) |
| 任意有限组素数相位能否通过原双钟连续重建，或用作达标真空的基线？ | 实际零点的首钟、Wilson 差钟与有限素数相位联合 Haar。复值重建的最佳一致与均方误差均为 $1$。加固定素数窗和连续下有界基线，原全尺度规范达标点距同域能量下确界仍严格超过 $1.1958949200288\times10^{48}\,\mathrm{GeV}^4$。六枚原有编号中两枚通过 $\Re z_2>0$。 | [逐字符证明、能隙与六编号 Arb 复算](replay/ch39-two-clocks-prime-phases.md) |
| 按自身零角归一，任意含第 138053051 枚的有限正零点前缀能否在全能标、全顶带匹配？ | 原五塔与两档周期标量的全物质角激发能极小点均有规范逆耦合极差 $\Delta>0.00118$。第 138053051 枚保持唯一极小至第 406099703 枚。在第 406099704 枚纳入时，唯一的新小角命中接替极小。 | [三段证明与 522916 个闭窗复算](replay/ch39-two-fixed-mass-all-prefix-minimum.md) |
| 六枚三支实际零点在二元 A4 格上的标量内行列式相差多少？ | 168 个复分量各计全部 16 态。零共同质量平方移量时，相邻支的最小倍率分别大于 $3.57\times10^{69}$ 和 $2.84\times10^{336}$。全序对每个有限非负共同移量成立，倍率随移量升高严格降至一。 | [有理区间、四维积分边界与复算](replay/ch39-finite-binary-a4-six-actual-zero-determinants.md) |
| 两档体质量的三支全顶匹配，各有实际差钟异号零点并能共用有限格距吗？ | 六枚正高度零点分成低、中、外三对，每对共用一个固定能标。在同一充分细的五步格距上，逐背景五荷各有手征核 $(3,0)$，全顶带规范极差小于 0.000788484。低支两点的相对角激发各低于旧外带任一点的 0.4512%。格边长门槛由一致收敛给出。 | [编号、同格推论及跨背景相对角势](replay/ch39-three-scale-reflected-zero-pairs.md) |
| 固定原双钟 Wilson 角，只调顶初值与共同尺度，何时精确规范交汇？ | 对两种角号，绝对角在 [2.235, 2.236] 或 [6.824, 6.826] 纳周时，顶带两端各自在唯一的 D12 根处给出 D23 异号。逐实际零点选择顶初值时，稳定首钟闭集上的计重自然下密度至少为 5.88×10⁻¹²。高度一亿以内两条认证角带无命中。 | [严格端点区间、证明与复算](replay/ch39-fixed-angle-top-exact-gauge-density.md) · [有向证书](replay/ch39-fixed-angle-top-exact-gauge-density.json) |
| 原固定双素数核能否在同一实际零点取得精确规范交汇和完整 1 TeV 味盒？ | 在稳定首钟闭门内，逐编号选择顶初值和公共尺度。中、低支闭窗的计重密度下界分别为 $4.213843584231345\times10^{-15}$、$4.93561284224457\times10^{-16}$。高度一亿内的 248,008,025 个计重编号均未进入新角窗。 | [同编号证明与有限排除](replay/ch39-fixed-kernel-exact-gauge-flavor.md) · [有理证书](replay/ch39-fixed-kernel-exact-gauge-flavor.json) · [复算](replay/ch39-fixed-kernel-exact-gauge-flavor.py) |
| 两枚外支实际零点固定自身 Wilson 角后，能否通过调顶初值精确交汇？ | 第 2,852,211,511 枚在顶带两端的残差严格异号，存在精确三规范交汇。第 1,665,780,304 枚在整个顶带的残差严格为负。绝对角在 [93.405, 93.423] 纳周的两有号闭带均可逐角调顶输入。两枚具名点的自然双素数味筛与 609 真空仍由原证书排除。 | [有向区间、证明与复算](replay/ch39-outer-actual-zero-exact-gauge.md) · [证书](replay/ch39-outer-actual-zero-exact-gauge.json) |
| 恢复底夸克和 τ 汤川反馈后，两枚外支零点的规范结论还成立吗？ | 第 2,852,211,511 枚在整个底、τ 输入盒内逐对可调出唯一交汇，顶初值低于仅顶根。第 1,665,780,304 枚仍全顶带排除。 | [模型、位移与复算](replay/ch39-outer-actual-zero-third-yukawa.md) · [Arb 证书](replay/ch39-outer-actual-zero-third-yukawa.json) |
| 固定整数味幅和外支角窗时，哪些实际零点同时通过？ | 高度至 $10^{10}$，闭绕数 $0\le k\le88{,}612{,}071$ 上的 1,571,247 个候选盒只含标定点第 2,852,211,511 枚，早于标定 0 枚，晚于标定 0 枚，未决 0。闭味弧给出放开高度、逐编号选顶的计重自然下密度至少 $7.056\times10^{-20}$。 | [中文报告](replay/ch39-outer-integer-1293-prefix.md) · [数值证书](replay/ch39-outer-integer-1293-prefix.json) · [复算脚本](replay/ch39-outer-integer-1293-prefix.py) · [30 片归档](replay/ch39-outer-integer-1293-prefix-shards.zip) |
| 固定 1 TeV 顶初值和电弱中心，两枚实际外支能否共用强输入？ | 第 2,852,211,511 枚与第 1,665,780,304 枚在表 2 的整个 $g_3$ 边际带及原物理窗内各有唯一交汇。所需强输入分别约为 1.058299478 与 1.058306927，严格相距超过 0.00000744649，即使两枚各自取不同的交汇尺度也无法共用。 | [全带证明与输入出处](replay/ch39-outer-actual-zero-strong-calibration.md) · [Arb 复算](replay/ch39-outer-actual-zero-strong-calibration.py) · [有向证书](replay/ch39-outer-actual-zero-strong-calibration.json) |
| 两枚实际外支零点允许各自选尺度时，能否共用低能强耦合和顶初值？ | 固定电弱中心，整个 $g_3\in[1.0553,1.0613]$、$y_t\in[0.8573,0.8659]$ 矩形内，各自 $D_{12}=0$ 时前者（第 2,852,211,511 枚）的 $D_{23}$ 严格大于后者（第 1,665,780,304 枚），差距超过 0.0001522029。取共同 $g_3=1.058303$，两枚可各自调顶交汇，存在区间分别为 $(0.8649,0.8652)$ 与 $(0.8576,0.8579)$。 | [证据与适用范围](replay/ch39-outer-zeros-shared-low-energy-inputs.md) · [Arb 源码](replay/ch39-outer-zeros-shared-low-energy-inputs.py) · [有向证书](replay/ch39-outer-zeros-shared-low-energy-inputs.json) |
| 固定同一组低能输入时，实际 ζ 零点在外支角盒有多大精确交汇密度？ | 全矩形逐输入的计重自然密度为零。根时间热尾把任意两次命中的绝对角差压到 1.413×10⁻⁸¹ 纳周以下。固定强耦合 1.058303 后逐锚校准顶初值则覆盖整个稳定角盒，密度为 7.16×10⁻¹¹。 | [证明与模型范围](replay/ch39-fixed-input-outer-zero-density.md) · [Arb 复算](replay/ch39-fixed-input-outer-zero-density.py) · [有理数据](replay/ch39-fixed-input-outer-zero-density.json) |
| 第 2,852,211,511 枚的精确三规范交汇与五表示三手征零模能否在同一个有限格上成立？ | 每个充分细的原五步格用该零点的固定双钟。十二行热权误差至多 $10^{-10}$ 时，移动根处的残差变化小于 $2.899\times10^{-7}$，较窄顶带两端保留异号。逐格选顶初值和时标，任何聚点均为连续交汇。 | [同格证明](replay/ch39-outer-same-grid-gauge-budget.md) · [有理复算](replay/ch39-outer-same-grid-gauge-budget.py) · [误差预算](replay/ch39-outer-same-grid-gauge-budget.json) |
| 固定第 2,852,211,511 枚的 Wilson 角后，原五塔模型的规范交汇是否唯一？ | 完整顶带的约化残差导数在 [−0.021753364495554, −0.020650490002625]。 唯一顶初值在 (0.8621062783, 0.8621062787)，原中心 0.8616 的残差约为 1.074×10⁻⁵。 | [变分与尾项证明](replay/ch39-outer-actual-zero-gauge-uniqueness.md) · [Arb 复算](replay/ch39-outer-actual-zero-gauge-uniqueness.py) · [有向证书](replay/ch39-outer-actual-zero-gauge-uniqueness.json) |
| 在第 2,852,211,511 枚 ζ 零点的唯一精确规范交汇，Higgs 四次耦合能否为零？ | 原弱尺度窗口及原截断允许的所有门户热权下，交汇处的四次耦合严格位于 $(-0.02377240,-0.01839034)$。零边界需要对应正匹配跳变。 完整热权和弱尺度中点给出 $(-0.02047113,-0.02043200)$。 | [同轨道证书](replay/ch39-outer-actual-zero-higgs-quartic.md) · [有向结果](replay/ch39-outer-actual-zero-higgs-quartic.json) |
| 原场表能否在第 2,852,211,511 枚的精确规范交汇补上 Higgs 四次缺口？ | 在单轻双重态、零额外 VEV、对角质量基下，七行标量均无非零维数三源，树级四次跳变为零。根尺度高于周期零层至少 30,401 倍，低于正质量 Dirac 层及非零标量层分别至少 14.34 和 58.27 倍。有限量子匹配需作用量与匹配输入。 | [逐表示证明](replay/ch39-outer-higgs-tree-threshold.md) · [有理复算](replay/ch39-outer-higgs-tree-threshold.py) · [证书](replay/ch39-outer-higgs-tree-threshold.json) |
| 同一外支编号的味读数能否确定规范流的顶初值？ | 第 2,852,211,511 枚的双素数和六边味读数都只使用上型质量轴。独立取表 2 中心 0.8616 时，唯一 D12 根处的 D23 严格为正，全物理窗无精确交汇。规范异号证书给出开区间 (0.86198,0.86213) 内的交汇输入，两案可保有完全相同的味读数。 | [输入审计、证明与复算](replay/ch39-outer-top-input-identifiability.md) · [有向证书](replay/ch39-outer-top-input-identifiability.json) |
| 第 2,852,211,511 枚的十九站单位局域顶角能给出规范交汇所需的顶输入吗？ | 任意复单位剖面下，单步三乘三的严格上界为 0.494832，两步五乘二为 0.670728，均低于 1 TeV 参考根。给出正则乘数的必要和充分筛选条件。 | [证明与复算](replay/ch39-native-local-top-overlap.md) · [区间证书](replay/ch39-native-local-top-overlap.json) |
| 第 2,852,211,511 枚实际零点的单位端点分点顶角，双腿均限原生轻带时最少用几站？ | 单步三乘三任意支撑恰需四站，连通支撑恰需五站；两步五乘二两种情形均恰需两站。几何固定的极点等权探针在单步可过参考值，稀疏双行仍须由动力学选定。 | [证明与范围](replay/ch39-native-light-point-split-yukawa.md) · [区间证书](replay/ch39-native-light-point-split-yukawa.json) · [复算](replay/ch39-native-light-point-split-yukawa.py) |
| 同一闭星等权顶角延伸至十九站后，原荷三基态和固定标记源能给出怎样的味谱？ | 在第 2,852,211,511 和 2,852,211,512 枚实际零点上，两种标量处方均给出满秩三代矩阵。无源基态的混合为精确置换，J=0。固定标记源给出异号的非零 J。四组顶耦合及粲顶层级均失配。 | [固定构造与证明](replay/ch39-native-all-endpoint-yukawa.md) · [区间证书](replay/ch39-native-all-endpoint-yukawa.json) |
| 原十九站单位局域顶角在整个双钟环面上能达到具名全流的顶输入吗？ | 对全部原三辐边亏额和任意实际正零点，荷 1 单步轻态的站点振幅严格小于 0.747488，从而单位局域顶角达不到具名的 1 TeV 参考根。 | [全域证明与复算](replay/ch39-uniform-local-top-vertex.md) · [区间证书](replay/ch39-uniform-local-top-vertex.json) |
| 第 2,852,211,511 枚的原十九站单位顶角达到具名顶输入需要多少重态概率？ | 左腿单独放开至重带时，精确最小重概率约 16.3298900657%，此最小值允许任取右腿与 Higgs。右腿若保持纯轻则无解，两腿混合时重概率之和至少 54.26816514%。双钟全环面内同一具名目标的两腿重概率之和至少 38.63912541%。 | [投影证明、环面和复算](replay/ch39-native-top-heavy-probability.md) · [区间证书](replay/ch39-native-top-heavy-probability.json) |
| 原十九站单位 Higgs 顶角可否只靠弱尺度混合达到具名顶输入？ | 同尺度树级条件下，未破缺重块的最小奇异质量至多 119.760 GeV。容许赝标量分量并保持正标量导数时，至多 138.394 GeV，仍低于顶矩阵质量。给出代数逆构造与允许的矢量型伙伴条件。 | [动力学界与证明](replay/ch39-native-top-higgs-mass.md) · [定向区间](replay/ch39-native-top-higgs-mass.json) · [复算](replay/ch39-native-top-higgs-mass.py) |
| 原十九站顶角的轻重态重叠能否区分相位亏损？ | OmegaMath 内核核对两带 Gram 差及保留跨带子式的有理不等式。具名零点的十九站见证重放核对跨站亏损，原树级质量界沿用其模型前提。 | [证明、区间接口与复算](replay/ch39-top-higgs-complex-gram.md) |
| 具名零点的原算符能否仅用有理矩阵运算认证真实轻带？ | 第 2,852,211,511 枚两种荷各三态，闭段 [8.9,9.1] 无谱。独立条目盒内全站振幅分别小于 0.583811 和 0.578533，单位顶角排除 0.862106。 | [证明与复算](replay/ch39-native-rational-light-projector.md) · [有理证书](replay/ch39-native-rational-light-projector.json) |
| 第 17407131733 与第 9246927185 枚实际零点能否在原两档模型中精确规范交汇？ | 整个物理能窗和顶初值带均排除闭合。各自在唯一的 D12 零点上 D23 严格小于 −0.000450 和严格大于 0.000056。全能窗极差分别大于 0.000220 和 0.000027，充分细的有限五步格继承这两条下界。 | [有号区间积分、全能窗下界与复算](replay/ch39-two-actual-zeros-exclude-exact-gauge-crossing.md) |
| 重周期矢量 Dirac 塔能否使零角失稳并保留六枚实际匹配？ | 80 座 \(q=6\)、\(m=10^{16}\,\mathrm{GeV}\) 的自由平坦味双态塔使三支角带的归一化曲率严格小于 \(-0.013\)。短线全局极小距零角超过 \(10^{-5}\) 周。六枚原全顶带规范极差仍小于 \(0.001\)，任一见证均具有严格向外降能方向。 | [行列式、规范误差与 Arb 复算](replay/ch39-heavy-flat-dirac-wilson-instability.md) |
| 重周期 Dirac 模型的两个宏观候选阱能否满足规范匹配？ | 对所有允许的稳定味联络、闭角窗 \(0.065\le\lvert d\rvert\le0.095\)、全顶带及 \(1\,\mathrm{TeV}\le\mu\le10^{15}\,\mathrm{GeV}\)，连续热阈值流有 \(A_2-A_3>2.13\)，涵盖原 \(q=6\) 半角色抵消。 | [全谱有理界与首次退出复算](replay/ch39-heavy-flat-dirac-macro-well-gauge-gap.md) |
| 在三支非零近匹配角添加同型周期或二阶自旋 Dirac 塔，至少需要多少超荷迹？ | 若新增 $\sum Dq^2\le36$，整个 $0<\lvert d\rvert\le93.49\times10^{-9}$ 短线上的一圈物质势严格向外增加，$F^{\prime\prime}>0.0839$。驻点至少需要 $\sum Dq^2\ge37$。每座新增塔各计一个完整四维 Dirac 层时，必要全激活系数代价 $\Delta b_1\ge37/45$。 | [整数门槛及有理复算](replay/ch39-three-branch-dirac-integer-budget.md) |
| 一亿高度普查的 17 枚小角零点，允许逐顶输入改动尺度时能否达到千分之一？ | 两档固定体质量的全塔流在整个顶参数带上逐枚有唯一最优尺度，均失配。绝对极差最小的是 138053051，其最优尺度在 `(3.673478, 3.673946) × 10^14 GeV` 内，最小极差在 `(0.0088425, 0.0089509)` 内。 | [17 枚结果、唯一最优性与区间复算](replay/ch39-two-fixed-mass-hundred-million-scale-minimax.md) |
| 任意有限正零点前缀上的 168 个周期标量极小点能否在同一尺度匹配？ | 每个包含第 138053051 枚正零点的前缀均有 \(\lvert d_{\min}\rvert<1.874\times10^{-9}\) 周。首钟稳定时，整个闭角段和整个顶输入带在 \(t=26.90320645\) 的全塔极差均严格大于 \(0.248\)。先限制到首钟距半整数格至少 \(0.0259\) 的紧集，也有同一结论。 | [全前缀证明和独立 Arb 复算](replay/ch39-periodic-scalars-arbitrary-prefix-minimum.md) |
| 80 座重塔模型有小编号的实际低势角吗？ | 预定角窗 \(0.073\le\lvert d\rvert\le0.085\) 的首次稳定命中为第 31 枚正 ζ 零点。同自身零角归一的完整一圈物质势 \(W<-0.12207\)。联合 Haar 下，允许的六枚规范达标点距同域真实能量下确界严格超过 \(0.121999999999M^4\)，适用于连续下有界且与角无关的基线。 | [九素数编号、完整绕行和跨背景判据](replay/ch39-heavy-flat-dirac-zero31.md) |
| 80 座重周期 Dirac 塔的任何短线连续全圆真空能否统一规范？ | 任一固定稳定味联络的全局极小均在 $0.065<\lvert d\rvert<0.095$ 周，带外比同联络有理参照高 $0.00444M^4$。该闭带内全部正流、全物理能窗及全顶带均有 $\Delta>1.27$。 | [两段证明与 Arb 复算](replay/ch39-heavy-flat-dirac-vacuum-band.md) |
| 任意有限正零点前缀的纯标量极小点能否通过调节尺度达到千分之一匹配？ | 对原稳定首钟、整个顶输入带与 \(10^{13}\le\mu/\mathrm{GeV}\le10^{15}\)，闭角窗 \(\lvert d\rvert\le1.874\times10^{-9}\) 周内全塔极差严格大于 \(0.00118\)。因此每个包含第 138053051 枚正零点的前缀，其首钟稳定的纯标量最小点均失配。 | [全尺度排除与 Arb 复算](replay/ch39-two-fixed-mass-all-scale-low-angle.md) |
| 未知味基线能否使全能标达标的编号成为绝对真空？ | 原两档模型中，每枚在窗内某个能标和顶输入达标的编号距同域绝对能量下确界严格超过 \(1.1958949200288\times10^{48}\,\mathrm{GeV}^4\)。任意连续、有限且下有界的角无关味基线均适用。每个充分长前缀的绝对最小者失配。近似最小化误差与有界势总振幅的和小于同一门槛时，结论仍成立。 | [全尺度能隙、角势阈值与有理复算](replay/ch39-two-fixed-mass-absolute-vacuum-gap.md) |
| 有限素数钟和 Wilson 差钟耦合时，原达标能隙何时保留？ | 整数相位表 $Ax+qd$ 在有理秩不增加时可逐角消去 $qd$。实际零点的真空下确界等于修正味基线下确界，原 $1.1958949200288\times10^{48}\,\mathrm{GeV}^4$ 严格能隙保留。共用一个素数相位的两行可留下真实角依赖。 | [环面判据、真空证明和有限复算](replay/ch39-finite-prime-wilson-affine.md) |
| 加入原五座 Dirac 塔后，任意实际零点前缀的相对势极小点能否在同一尺度匹配？ | 每个含第 138053051 枚的有限前缀中，稳定首钟各自以零角为基线的完整物质一圈能量极小点均有 \(|d|<5.30\times10^{-9}\) 周。固定 \(t=26.90320645\)，整个顶带的全塔极差严格大于 \(0.1\)。 | [相对势曲率、闭角窗证明与 Arb 复算](replay/ch39-two-fixed-mass-prefix-angle-obstruction.md) |
| 含实际锚点的全物质角极小点在整个物理能标窗能否匹配？ | 对每个含第 406099704 枚正 ζ 零点的有限前缀，以各稳定首钟自身零角归一化，五座 Dirac 塔与 168 个周期复标量的任意角激发能极小点均有 \(|d|<1.70\times10^{-9}\) 周。全部 \(10^{13}\le\mu/\mathrm{GeV}\le10^{15}\) 和整个实测顶闭带上，规范极差 \(>0.00118\)。 | [实际锚点、全尺度短证及复算](replay/ch39-two-fixed-mass-all-scale-prefix-minimum.md) |
| 用有限最近邻周期格替换原标量塔后，两枚实际零点还能通过全顶规范窗吗？ | 对每个整数格边长 L≥2，在原固定尺度和全部顶输入上，整个差角带的极差小于 0.000464424074。保留原五座连续 Dirac 塔，两枚实际编号均通过，十三味联合自然下密度至少为 3×10⁻¹⁰。 | [色散、热权与全轨道复算](replay/ch39-finite-scalar-grid-retains-two-zero-full-top-gauge-window.md) |
| 两枚实际零点的非零匹配角能否使原一圈物质势驻定？ | 固定半径及各自的味联络，在整个匹配带内沿短线向零角移动都降低能量；任一新偶角势要使带内驻定，傅里叶系数的加权绝对和必须超过 0.00041469685。 | [全窗回复力与场表](replay/ch39-two-fixed-mass-short-line-restoring-force.md) |
| 与两枚零点共用的规范窗能否同时给出 Higgs 四次边界和小质量项？ | 从零门户出发的首项规范再生不足。指定两组标量边界可以逐轨道实现四次临界并抵消分别在各自阈值上计算的有限二次项，轻质量尺度仍需边界动力学。 | [临界弱尺度](replay/ch39-two-fixed-mass-higgs-weak-critical-quartic.md) · [规范再生](replay/ch39-two-fixed-mass-gauge-induced-higgs-portals.md) · [门户必要下界](replay/ch39-critical-quartic-requires-a-bare-portal.md) · [反号配对](replay/ch39-paired-critical-higgs-radiative-mass-floor.md) · [同时调节的精度](replay/ch39-simultaneous-critical-quartic-and-zero-finite-threshold.md) |
| 两档固定质量的规范匹配与六边十三味读数有共同的实际零点密度吗？ | 原双钟取各编号自身首钟与差钟。纯规范与中心顶三个预设尺度分别给计重自然下密度至少 \(1.74\times10^{-10}\) 与 \(1.58\times10^{-10}\)。在同一个 \(t=26.90320645\) 对整个顶输入带，密度至少 \(1.4\times10^{-10}\)，全塔极差小于 \(0.000193\)。 | [联合计数、尺度量词与区间复算](replay/ch39-two-fixed-mass-joint-six-edge-density.md) |
| 原十九站壳的原始 Wilson 闭路能同时通过四枚实际零点的味窗吗？ | 同一六步闭路的 U、J 相对误差分别小于 0.000891 和 0.000544。对两枚含顶编号各自穷尽五步以内闭路。六个坐标置换像的平均味坐标在差钟绝对值至多 0.001 周内全段通过味窗。 | [几何、编号、区间复算](replay/ch39-raw-six-cycle-joint-flavor.md) |
| 原十九站球壳的距离矩阵能以最短有序迹精确读出差钟吗？ | 词 \(W=(724,804,296,504,224,296)\) 的无掩码迹除以 6 得 \(R e^{2\pi i d}\)，其中 \(R=9782883/\sqrt{97878025768341}\)。长度至多六的弦长词中恰有其六个循环旋转命中同一复系数与相位。首对边施原邻接掩码时恰有五个命中。 | [精确迹、极小性与复算](replay/ch39-unmasked-six-edge-clock-trace.md) |
| 十九点球壳的六边相位能同时保留多少个已校准夸克味读数？ | 用六个对称闭路平均，在四枚已通过相应规范检验的实际零点上，九个 CKM 模方、三个下型奇异值和有号 J 均达千分之一。整段差角的几何振幅平方为一个精确有理数。 | [整数相位与十三读数](replay/ch39-six-edge-algebraic-quark-observables.md) |
| 交换标量的六阶谱矩能选出指定的六边味闭路吗？ | 指定单项式汇总 216 条有向带起点闭步。归一化振幅约为 0.992107675515，超出千分之一味容差的必要上界 0.98883777。正的坐标置换轨道站权与同色共同边权在归一化中约去。该单项式的行列式无额外圈覆盖。 | [整数相位、权重及圈覆盖证书](replay/ch39-commuting-scalar-sixth-moment.md) |
| 两枚已通过规范容差的实际零点共用一个整数味角色，最短需要多大系数？ | 对固定双钟基下的最大系数范数，两枚各自的六面味读数相对误差均小于千分之一时，最小值为 121565。本原角色的最小值为 121567。整数系数仍由读数选定。 | [六面逆像、整数穷举与两编号复算](replay/ch39-two-gauge-zeros-minimal-flavor-character.md) |
| 固定两枚全顶带编号，只改变原差钟的有界中性函数，最低 Fourier 次数是多少？ | 对整圆 \( |p|\le1\)、\(p(0)=1\) 和固定六面坐标 \(c=A p(2\pi d)\)，两枚的 \(U,J\) 均满足相对千分之一时的最小次数为 254897。交错比较排除所有更低次数，单一余弦在两个完整钟盒上达到。从同一物理作用导出该函数仍是开放问题。 | [锐次数证明与两盒复算](replay/ch39-native-neutral-fourier-degree.md) |
| 原生七权连续 Dirac 塔能改变三支的一圈耦合差吗？ | 平凡 SM 联络使味基本和对偶的两种手征全谱分别相等，完整家族塔的一圈差恒为零。外尔家族的两圈纯规范增量投影秩为二。沿第三坐标圆加 \(1/30\) 周的平坦 SM 中心 Wilson 线保持三个手征零模，并使 \(e^c,L\) 先后在两个独立方向开启。对同源双钟的全正谱固有时行列式，匹配 1 TeV 耦合要求额外 \(L\) 双重态的质量小于 \(1.84\times10^{-19}M_{\rm KK}\)。 | [等谱、精确迹和 Wilson 线见证](replay/ch39-native-dirac-tower-gauge-threshold-projection.md) · [固定七分之一周角色时两枚零点的十一层比较](replay/ch39-native-hypercharge-flat-first-tower-thresholds.md) · [整环面质量界与两个有限见证](replay/ch39-source-clock-gauge-mismatch-light-mode.md) |
| 原壳双钟接入平坦 SM 中心角色后，相对全塔行列式能取哪些规范差？ | 指定一圈 KK 匹配下，两项差有 22 个非原点对数奇点，仅沿四个方向逃向无穷远，每个方向均含仿射半直线。消尺度标量取遍实数，实际零点的采样值稠密。 | [解析行列式、奇点和值域](replay/ch39-source-clock-dirac-threshold-range.md) · [实际零点的正负共振尾与精确衰减指数](replay/ch39-actual-zero-native-gauge-threshold-resonance-density.md) |
| 一份不可约味联络能在七个权上同时留下三重手征核吗？ | 在标记四环面上，以稳定丛构造光滑不可约、自对偶的 $SU(3)$ 味联络。标准迹给逐点零应力。取平凡标准模型联络时，七权在全部 16 种自旋结构上均有核 $(3,0)$。 | [稳定丛、手征消失与整数复算](replay/ch39-native-nonabelian-instanton-three-modes.md) |
| 连续背景的三个手征模，在五步格点离散化后如何计数？ | 在有三个自由锥的调节质量 $139/40$ 下，原三指标味通量给充分细晶格的有号净指标 $-9$。另有标准迹、零应力的 $SU(16)$ 对角通量，其连续核为 $(1,0)$，同一调节器可给净指标绝对值三。 | [五步质量窗与有限盒指标](replay/ch39-native-five-step-species-three-vs-nine.md) · [十三格上四轴参考核的精确三线指标](replay/ch39-thirteen-grid-four-axis-native-flavor-index.md) · [单指标通量与力学约束](replay/ch39-native-one-index-trace-moment-lattice.md) |
| 将规范交点处的同一光滑荷三味联络放上五步格，能得到恰好三个同手征零模吗？ | 取单锥调节质量 $m=1$ 与该联络的有序平行输运，充分细的每个周期格上，物理手征核维数恰为 $(3,0)$。细化门槛对固定背景的所有平坦扭转一致，目前无门槛数值。书中三锥质量 $139/40$ 属于另一个调节窗口。 | [紧性、算子相容性与低谱手征配对](replay/ch39-single-cone-overlap-no-extra-chiral-pairs-smooth-bundle.md) |
| 能在同一五步格距上，把三手征零模与全顶带规范和十三项味读数联立吗？ | 对首钟距整周和半周至少 $1/50$ 的相邻步对 Serre 族，存在共用有限格边长。取 $m=1$，五荷各有物理手征核 $(3,0)$。同一双钟的连续全塔极差小于 $0.000465$，校准的十三项味读数均在千分之一内，联合自然下密度至少 $2.76\times10^{-10}$，含两个已定位编号。门槛数值与有限格规范跑动仍待确定。 | [同格手征、联合密度与两枚实际零点](replay/ch39-fixed-grid-three-chiral-modes-and-joint-zero-density.md) |
| 能从短味线给原生 Dirac 塔接入超荷和乐吗？ | 补边周期拉回短味线后得到 \((x-y)(e^3-e^4)\)，给定原双钟味联络便无须另配 SM 角。每个正高度的七权和 16 种自旋都保有 \((3,0)\)。在第 99596 和 4194321 枚实际零点，\(e^c\) 与 \(Q+d^c\) 的前两步共线，\(L\) 开启给出第二个方向。 | [短味线、商群表示与完整首层区间复算](replay/ch39-hypercharge-from-native-short-flavor-line.md) · [零平面上唯一的最小迹整格拉回](replay/ch39-minimum-integral-null-pullback-hypercharge.md) |
| 两枚实际零点的整座质量塔能把三支逆耦合推到同一交点吗？ | 在同一双钟处比较开启与关闭短线超荷和乐，计入全部正质量谱后，第 99,596 枚的两项一圈差修正为 $(+0.004642,-0.004056)$，第 4,194,321 枚为 $(+0.004337,-0.003558)$。把这些修正作为固定匹配常数代入给定的 1 TeV 中心输入，消去能标后的剩余失配分别约为 $3.65177$ 和 $3.65220$。任取一个共同固有时窗口，两处消尺度修正的绝对值都小于 $0.004323$。 | [零点计数、全谱积分与误差界](replay/ch39-two-actual-native-dirac-determinant-thresholds.md) · [任意共同窗口的上下界](replay/ch39-two-zero-uniform-dirac-heat-window.md) |
| 把塔的质量换算成物理单位并从 1 TeV 逐层解耦，换一个零点能恢复交汇吗？ | 对短线超荷和乐、单份七权塔的一圈有限固有时跑动，取 $10^{13}\le M_{\rm KK}/\mathrm{GeV}\le10^{17}$。整个双钟环面上的消尺度修正 $\Delta J<36.89$，给定 1 TeV 输入误差盒中交汇至少需要 $\Delta J>40.06$。此排除包含额外质量趋零和恰为零的相位。 用类空动量减除的 Dirac 真空极化计算，全部相位上的逆耦合极差仍大于 $0.2403228$。 | [共用物理能标、全环面估计与有向区间](replay/ch39-global-finite-energy-dirac-threshold-window.md) · [有限动量极化与共同边界](replay/ch39-spacelike-vacuum-polarization-dirac-thresholds.md) · [边界误差与减除方案的适用范围](replay/ch39-relative-dirac-boundary-scheme.md) |
| 怎样在保留三个手征家族的同时补齐一圈规范差？ | 在原味丛上加入一对对偶的零指标短磁线和共同的六阶平坦扭转。正面积钟角盒含无穷多个实际零点；对每个这样的零点，可选一个共同的塔质量标尺，使两对轻矢量型双重态补齐两项规范差，三线约在 $5.00\times10^{13}\,\mathrm{GeV}$ 相交。扭转、味动能与标尺的选择属于扩展模型。 | [三代手征核、谱隙和完整塔的一圈交点](replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [同源钟角的整格拉回](replay/ch39-zero-clock-native-twist-crossing.md) · [只留两个轻子双重态的最低扭转阶](replay/ch39-least-torsion-doublet-selectivity.md) |
| 原秩五 Wilson 场方程、精确作用值和全部有限链能否共同决定连续手征符号？ | 每个给定的标记有理格细化都有等作用且零应力的一对完整联络驻点。原生格两例的普通连续指标为 −628456917 和 151382091，原十个固定路径的过滤器及全部标记格边和乐均相同。 | [证明与范围](replay/ch39-equal-action-opposite-indices.md) · [整数证书](replay/ch39-equal-action-opposite-indices.json) · [复算](replay/ch39-equal-action-opposite-indices.py) · [OmegaMath 整系数内核重放](replay/ch39-equal-action-omega.md) |
| 等作用且逐边输运相同的正负连续指标背景，原费米质量能否分辨？ | 连续最小耦合内 Dirac 的首个正质量平方（共同单位）分别在 (3541,3542) 与 (2794,2795)，在固有时不小于 1/100 时后者正质量配对热迹超过前者四倍。原十三格 overlap 核在裸质量偏移绝对值至多 1/4 时两背景共同净指标为 +3。 | [书面推导与有理证书](replay/ch39-equal-action-fermion-gap.md) |
| 十三格逐边相同的等作用反指标背景，连续费米子行列式能否决定偏好？ | 完整热迹仅在固有时 (0.000373,0.000374) 交叉一次，正质量配对热迹则全程由正指标背景较大。扣各自零温势后，同尺低温 T/M_KK≤8 负指标背景自由能较低，高温 T/M_KK≥100 正指标背景较低。两项无权 UV 系数不同，共同有限反项仍可改变零温排序。 | [推导与假设](replay/ch39-equal-action-dirac-thermal.md) · [区间证书](replay/ch39-equal-action-dirac-thermal.json) |
| 同一对高通量等作用背景要把四轴 Wilson 格细化到哪一层？ | 十三格与二十六格逐边相同。五十二格的单个实 Wilson 迹首次分辨。四百一十六格首次完全解开面通量混叠，同基点迹恢复两有号连续指标。独立谱隙和二分传递证明给出每轴 1664 格起的四轴 overlap 指标。 | [整数与有理复算](replay/ch39-fixed-lift-dyadic-wilson.md) |
| 先固定质量标尺，实际零点还能使三线接近到什么程度？ | 固定 $M_{\rm KK}=2\times10^{16}$ GeV。对每个 $0<\varepsilon\le 10^{-3}$，尖阈值在同一能量，有限固有时在逐相位消元得到的能量，均有自然密度大于 $10^{-25}\varepsilon$ 的指定零点条带使逆耦合极差小于 $\varepsilon$。原六阶扭转盒另有基于 RH 的显式命中序号上界。 | [固定标尺的相位弧与密度](replay/ch39-fixed-scale-zero-crossing-density.md) · [原相位盒的有限序号上界](replay/ch39-actual-resonance-ordinal-bound.md) |
| 秩五交点能承受哪些边界与圈级变化？ | 整个 1 TeV 边际输入盒在尖阈值和有限固有时均允许逐输入、逐零点选择统一标尺。使用类空极化及中心输入时，原共振盒内的标尺移至 $(8.4,9.0)\times10^{15}$ GeV。换成分段纯规范两圈轻场方程后，原标尺窗在 $1$ TeV 至 $10^{15}$ GeV 内排除交点。 | [类空交汇与共同紫外归一化](replay/ch39-spacelike-rank-five-relative-crossing.md) · [输入盒、一圈质量区间与两圈排除](replay/ch39-rank-five-input-box-two-doublets.md) |
| 若同一内环面还要给出轻希格斯，秩五模型能同时统一规范耦合吗？ | 取只感受原超荷的味中性体希格斯，令其最低内动量质量至多为 130 GeV。三个短线的轻带电单态与双重态成对接近。在整个 1 TeV 边际输入盒、$M_{\rm KK}\ge10^{16}$ GeV、$1$ TeV 至 $10^{15}$ GeV 的尖阈值一圈跑动下，任一相位的逆耦合极差都大于 1.29646。 | [质量三角不等式、原短线的模三分类与有理证书](replay/ch39-light-bulk-higgs-native-short-gap.md) |
| 把规范场也放入体内，完整塔能在原能窗弥合秩五差值吗？ | 在固定的 1 TeV 输入盒、轻体希格斯 $h\le130$ GeV 下，所有钟角、共同自旋结构及任意正 KK 标尺，在 $10^{13}$ 至 $10^{17}$ GeV 的一圈尖阈值和有限固有时跑动均无交点。保留四份 Wilson 零标量时，逆耦合极差大于 0.677。全部冻结且保留同一非零规范塔时大于 2.305。 | [规范、鬼和标量的全谱计数与区间复算](replay/ch39-native-gauge-bulk-tower-high-window.md) |
| 在原能窗下端，允许增加许多短线能做到什么？ | 在尖阈值模型取 $\mu=10^{13}$ GeV、$M=10^{16}$ GeV，允许逐输入和逐相位选择味扭转。共 5,520,000,000,005 条短线可给正交点及 129.5 至 129.6 GeV 的几何质量。在该能量和 $M\ge10^{16}$ GeV 的配对模型，正交点要求超过 $6.2293\times10^{11}$ 条有带荷曝光量的短线。显式例的圈展开参数约为 $2\times10^{10}$，换有限固有时后失去强支正性。 | [场表、重数下界、全输入盒构造及微扰范围](replay/ch39-positive-high-window-cohort-construction.md) |
| 短线数和阈值处方怎样限制原窗中的交汇？ | 在规范零模、完整磁费米子塔和希格斯塔的尖阈值模型中，对任何 KK 标尺，原窗中的正交点都要求至少 207,644,613,272 条短线且 $\mu/M_{\rm KK}<0.7303$。在另一种有限四维场表中，按类空动量减除，任意有限数目的成组 Dirac 伙伴在质量劈裂至多 130 GeV、弱支为正时，极差均大于 2.2100。 | [整格配对、正性与完整 KK 谱计数](replay/ch39-all-kk-high-window-light-higgs-multiplicity.md) · [有限类空谱、伙伴重数与标量范围](replay/ch39-spacelike-high-window-arbitrary-multiplicity.md) |
| 同一体希格斯与规范交汇至少需要多少条新增短磁线？ | 在原谱、输入盒和轻体希格斯假设下，至多五条新增线在指定能窗内受排除。取三对对偶短线、整数绕数 26 和中心输入，可逐相位选共同标尺，得到约 124.56 GeV 的希格斯几何质量与约 $1.2666\times10^{10}$ GeV 的一圈尖阈值交点。绕数经过选择，几何质量与物理极点质量的匹配仍开放。 | [短线数的界](replay/ch39-light-higgs-minimal-lepton-pair-count.md) · [秩九模型与实际零点盒](replay/ch39-six-short-pairs-bulk-higgs-gauge-witness.md) |
| 秩九例子能否从几何质量导出电弱真空？ | 正几何二次项与正四次项给出零真空期望值，一圈流保持二次项符号。中心输入在交点给出负四次耦合，联合输入盒允许两种符号。 | [电弱破缺与阈值匹配](replay/ch39-rank-nine-quartic-and-electroweak-test.md) |
| 稳定三代块中的轻希格斯能否产生夸克质量层级？ | 在局域、味普适的单平面波模型中，几何质量至多 130 GeV 且同支任一端正谱隙至少 1 TeV 时，同支最轻与最重质量之比大于 0.99151。质量比至多 1/20 要求两端均有低于 131 GeV 的额外夸克。相反位移的两份重叠平方之交换子从五阶起，混合角界还需分代谱隙。 | [两端谱隙与同支质量比](replay/ch39-stable-kernel-light-higgs-yukawa-gap.md) · [五阶项与混合角](replay/ch39-stable-nahm-quantum-metric-ckm.md) |
| 在原秩五标尺窗内，计入已知汤川耦合会恢复交点吗？ | 在分段两圈规范流及一圈汤川流中，只计顶夸克或同时计入顶、底与 $\tau$ 时，原窗均排除交点。 | [输入盒与汤川项的区间积分](replay/ch39-rank-five-top-yukawa-threshold-obstruction.md) |
| 短磁线的一圈势能否选出交汇相位与标尺？ | 固定新增对偶线的绝对味角在半周期，双钟上有自然密度 $1/(3\times10^{15})$ 的实际零点条带，允许逐零点选标尺交汇。放开该角，新增费米子的一圈势在双重态共振中心有两个负曲率方向。半径势的对数斜率由谱确定，极小值的位置仍依赖有限的四次曲率项。 | [半周期零点条带](replay/ch39-stationary-half-period-zero-band.md) · [角方向 Hessian](replay/ch39-casimir-stationary-short-line-resonance.md) · [半径方向与归一化](replay/ch39-rank-five-radion-scale-anomaly.md) |
| 三个手征家族在相同味联络下有哪种质子选择定则？ | 轻场上的非平凡连续味方向有弱混合反常。在独立自旋结构、指定规范群、三枚右手中微子及保留十二阶像的条件下，最先允许的轻场单重子数破坏算符为十维。 | [四维反常、有限余群与最低算符维数](replay/ch39-rank-five-baryon-flavor-anomaly.md) |
| 第一枚实际零点标定的绕数和标尺，能否在下一批零点上复现交汇？ | 两条曲率相反、平坦部分相同的新增线在第一枚零点给出一个尖阈值交点。冻结绕数与标尺后，第 2–257 枚在 $[4.9,5.1]\times10^{13}$ GeV 内全部排除交汇。第 160 枚在上端点取得全样本最小逆耦合极差 $4.2953072573$（近似）。 | [首零点的联络与谱](replay/ch39-first-zero-traceless-flat-completion.md) · [预注册设计](replay/ch39-first-zero-winding-holdout-design.md) · [逐枚留出计分](replay/ch39-first-zero-winding-holdout-score.md) |
| 输入变化或降低绕数成本能否挽回首零点的留出表现？ | 在固定的原生超荷模型与标尺窗内，产生有限固有时交点的最小最大系数恰为 905759。尖阈值留出检验扩到整组低能输入时，冻结标尺的极差仍大于 4.2285；逐输入用第一枚重标定后仍大于 4.27538。 | [有限整数最优性](replay/ch39-first-zero-native-minimum-winding.md) · [有理数计分](replay/ch39-first-zero-holdout-finite-arithmetic.md) · [逐输入重标定](replay/ch39-first-zero-recalibrated-input-box.md) |
| 固定首枚标定后，近交汇在全部实际零点中有多稀少？ | 在原能窗，尖阈值下极差至多 0.01 的编号自然密度在 $(1.30062,1.47132)\times10^{-13}$，严格交汇的密度为零。将后续 256 枚的能窗扩到 $10^3$ 至 $10^{15}$ GeV，最小极差仍大于 3.18818。有限固有时与类空极化分别用首枚重标定后，原能窗内的 256 枚也全部排除。 | [全零点密度](replay/ch39-first-zero-winding-population-density.md) · [十二个数量级](replay/ch39-first-zero-holdout-twelve-decade-window.md) · [有限固有时](replay/ch39-first-zero-holdout-proper-time-smoothing.md) · [类空极化](replay/ch39-first-zero-holdout-spacelike-matching.md) |
| 哪些模型选择决定交点和整数拉回的复杂度？ | 允许提高标尺时，原秩五相位盒在分段纯规范两圈轻场流上有唯一交点。改用同一内环面上的轻体希格斯，原场表的一圈排除同时覆盖尖阈值与有限固有时。固定首枚的原生整数拉回，最小 Hilbert–Schmidt 代价由另一组绕数取得。 | [扩大标尺后的两圈解](replay/ch39-rank-five-two-loop-split-mass-crossing.md) · [轻体希格斯尖阈值界](replay/ch39-rank-five-light-higgs-global-gauge-bound.md) · [有限固有时全塔界](replay/ch39-rank-five-light-higgs-proper-time-bound.md) · [拉回的度量代价](replay/ch39-first-zero-intrinsic-pullback-cost.md) |
| 连续味联络的一圈交点能否直接解释背景稳定性和格点三代？ | 完整 $SU(5)_F$ 联络可波动时，指定 Wilson 味动能的两个非对角根各有负模。原伴随不含弱希格斯双重态。在 $13^4$ 周期格和指定 $e^c$ 表示的四轴 Wilson 核上，全钟角的净手征指标为 $+3$；满秩线的额外镜像对仍待判定。 | [非对角根的质量平方界](replay/ch39-rank-five-dynamical-wilson-boson.md) · [伴随表示与磁平移](replay/ch39-rank-five-higgs-adjoint-representation.md) · [有限格上的净指标](replay/ch39-rank-five-lattice-chiral-three-index.md) |
| 原秩五通量的普通局域 Yang–Mills Hessian 有多少物理负模？ | 六条满秩根恒有 66 个实负方向，三个秩二根使全角指数至少为 76。在实际零点 99,596 上完整实指数为 80。计数适用于普通迹作用。 | [局域根谱与 Morse 指数](replay/ch39-rank-five-local-ym-morse.md) |
| 改用普通杨–米尔斯作用，指定四环面能容纳稳定的三重手征核吗？ | 在原度量和荷三拓扑扇区，用一般极化上的稳定向量丛构造不可约 $SU(5)$ 自对偶绝对极小。对每种自旋结构及每次平坦超荷扭转，基本与对偶表示各有恰好三个同手征零模。原分裂联络的短线超荷读出与规范阈值仍须另行构造。 | [实际度量、不可约性与零模证明](replay/ch39-rank-five-self-dual-stable-replacement.md) |
| 同一度量上怎样构造一个秩二的荷三例子？ | 反向取向后，主极化的自交数为二。取五个一般点构造稳定扩张，回到原取向得到自对偶联络。固定联络后，所有平坦扭转都有三个同手征零模及一致正谱隙。荷由五点输入，隙值待算。 | [五点构造与有理复算](replay/ch39-metric-serre-three-charge-self-dual-bundle.md) |
| 首枚实际零点能确定五点的位置吗？ | 将第一枚正零点高度乘原贝伦德壳弧角差，除以 $2\pi$ 后得到 $t=0.92708282782569018223\ldots$ 周。选定循环不变主极化，沿五个原步取 $tv_i$。五份四点行列式都严格非零，五点给出荷三稳定丛及三个同手征零模。循环规则和极化属于输入。原先另一主极化也有明确的二阶扭点见证。 | [首枚零点的五步轨道及区间证书](replay/ch39-cyclic-serre-explicit-first-zero-theta.md) · [二阶扭点的有限整数检验](replay/ch39-five-torsion-serre-frame-native-metric.md) |
| 零点时钟接近整周时，三单位拓扑荷去了哪里？ | 在固定五角星极化和原生五步轨道上，五点向原点合拢时，曲率能量测度趋于 $24\pi^2\delta_0$。原点外的极限由两条互逆的五阶平坦线组成。实际零点有从两侧逼近整周的子列，每条合格的趋整周子列都有同一极限。 | [相对扩张、曲率集中与有限复算](replay/ch39-cyclic-serre-integer-phase-bubbling.md) |
| 碰撞后能读出哪些谱量？ | 原生极限的两条平坦线在各基周期有相反的五分之一周和乐。对全部自旋结构与原短线角取最小，端点带荷平方质量为 $7M_{\rm KK}^2/40$，中性为 $3M_{\rm KK}^2/10$。沿合格的趋整周零点子列，负手征热迹的六阶积分系数无界增长。 | [紧化与固定纤维](replay/ch39-cyclic-bubble-charge-boundary.md) · [中心层与平坦双对偶](replay/ch39-cyclic-serre-flat-double-dual-at-collision.md) · [逐序号谱收敛与精确格谱](replay/ch39-instantonic-collision-twist-spectrum.md) · [六阶系数与曲率](replay/ch39-selfdual-spectral-heat-sixth-coefficient.md) · [实际零点的热系数分布与不等谱子列](replay/ch39-actual-zero-heat-spectrum-collision-law.md) |
| 前 256 周的首钟有多少枚实际零点，整周起泡会抬高绝对真空能吗？ | 全带 3375 枚逐枚避开整周和半周。离整周不到千零二十四分之一周的有八枚，第 2368 枚最近。固定正质量窗上，若局部六阶热系数以一致正权进入作用且余项有下界，近整周实际背景的绝对能量发散。完整正热时的迹有有限极限。 | [Arb 分箱、最近距离与能垒条件](replay/ch39-finite-first-clock-vacuum-barrier.md) |
| 五种带荷费米子的整座质量塔可以在碰撞附近实现规范统一吗？ | 采用给定的一圈标准模型中心边界、五种表示和共同固有时窗。端点的三支逆耦合极差大于 3.059，整周两侧也存在对短线角、自旋和共同 KK 标尺一致的排除邻域。在任一满足同样假设的光滑自对偶背景，交点都要求至少一个带荷质量小于 $M_{\rm KK}/\sqrt{3000}$。 | [端点及其邻域](replay/ch39-flat-collision-three-gauge-threshold.md) · [曲率背景上的必要质量条件](replay/ch39-uniform-collision-gauge-window-on-interior.md) |
| 逐枚实际零点任选自旋时，原五塔还有多少规范匹配候选？ | 共用尺度和固有时权重任取时，14 种自旋全域排除。余下两种各限于三条开弧，六弧互不相交。弧外全部自旋的逆耦合极差严格大于 $0.02589413836$，指定排除集自然密度恰为 $94.1648\%$。前 257 枚排除 240 枚，余下 17 枚各至多一种候选自旋。 | [六弧、公共阈值及逐号复算](replay/ch39-original-five-tower-all-spin-exclusion.md) · [原 Gram 枚举](replay/ch39-equivariant-low-spectrum-spin-gauge-obstruction.md) |
| 实际零点与自旋均可变时，原五塔的规范近交汇能取到真空最低值吗？ | 在固定 KK 标尺和连续共同基线的一圈作用中，每个极差至多 $0.00235103854$ 的背景都有同自旋、不同味规范类的实际零点竞争者，降能逾 $0.00677 M_{\rm KK}^4$，且竞争者对全部自旋均超过匹配容差。固定竞争盒有正自然密度，冻结 RH 与公开倍高窗估计给缩小盒每窗至少 $cT/\log T$ 枚。 | [同尺度能差、连续性与实际零点计数](replay/ch39-original-five-tower-all-spin-exclusion.md#3-同尺度一圈作用中的降能编号) |
| 原高能窗内哪一种自旋还可能允许交点？ | 将周期自旋的中央角区与三分之一周附近的两段角区合并检验，周期自旋在 $10^{13}$ 至 $10^{17}$ GeV 的整圆上排除交点。用给定的中心边界，16 种自旋只余 $(0,0,1/2,1/2)$，其必要角窗至多占 $699/12500$ 周。若还要求全部带荷 Dirac 丛本身保留五循环，则仅有周期自旋且短线角为零。 | [中央角区与四个轻模](replay/ch39-periodic-spin-common-light-tower-cancellation.md) · [三分之一周附近与全圆结论](replay/ch39-periodic-spin-one-third-high-window-exclusion.md) · [前 257 枚排除 242 枚及余下 15 个编号](replay/ch39-native-first-257-spin-gauge-arc-audit.md) · [自扭曲与完整带荷丛的提升](replay/ch39-cyclic-lift-of-full-twisted-fermion-bundles.md) |
| 原周期自旋近交汇时，哪个固定短线角更低？ | 对任意正共同尺度与共同固有时权重，若原五塔的三支逆耦合极差不超过 $0.001$，固定味联络和 KK 标尺后，改到 $2/5$ 周在中央带降能逾 $0.01740 M_{\rm KK}^4$，两条卫星带均逾 $0.00777 M_{\rm KK}^4$。原双钟给出自然密度 $96.6048\%$ 的规范排除子集。给定连续的跨联络能量基线，每个稳定达标编号都有正密度开盒的实际竞争者。 | [角带、相对势与固定开盒](replay/ch39-periodic-spin-wilson-two-fifths-competitor.md) |
| 原自旋 0011 在任意共同一圈权重和能标下还需检验多少零点？ | 分别保留 $Q,L$ 两塔谱隙，候选圆弧仅余中央半宽 $3/250$ 及两个卫星半宽 $1/10000$。在弧外统一逆耦合极差 $>0.0135$。原双钟下光滑且落入排除区的实际编号自然密度恰为 $2439/2500=97.56\%$。前 257 枚的必要角筛只余 6 个中央弧编号。 | [不对称三弧和全共同权重证书](replay/ch39-asymmetric-three-arc-gauge-exclusion.md) |
| 同一五塔正交点能否同时给出轻希格斯的几何质量？ | 在原绝对固有时窗，光滑荷三味背景的超荷逆耦合为正要求 $M_{\rm KK}>\mu/1704$。再用中心输入和原五循环高能窗的必要角条件，周期、味中性且额外质量平方非负的希格斯质量探针必重于 $3.72\times10^9$ GeV。把整座希格斯塔计入跑动将改变所用自旋条件。 | [256 个试探截面、正性与质量界](replay/ch39-uniform-covariant-levels-positive-hypercharge-higgs.md) |
| 用完整希格斯塔替换基线中的一个双重态，原五步碰撞附近能否恢复交汇？ | 在原高能窗及 1 TeV 中心输入下，若超荷逆耦合为正，三支逆耦合的极差严格大于 2.42。结论覆盖整周端点及其两侧充分近的光滑相位、全部 16 种自旋、任意短线角和正 KK 标尺。 | [完整标量谱、超荷正性与误差界](replay/ch39-native-flat-collision-full-scalar-tower-positive-window.md) |
| 对任意光滑荷三自对偶联络，完整希格斯塔能兼得轻几何质量与高能正交点吗？ | 在完整标量塔替换与五费米子塔的一圈绝对固有时模型中，整个 1 TeV 输入盒、全部自旋和短线角均满足同一界。在 $10^{13}$ 至 $10^{17}$ GeV，若超荷逆耦合为正且几何希格斯质量至多 130 GeV，三支极差大于 1.573。正交点要求几何质量大于 2200 GeV。 | [局部试探截面的全热迹下界及三个相位中心的配对](replay/ch39-coherent-heat-bound-full-higgs-no-positive-light-crossing.md) |
| 让每种场独立选择平坦和乐，能兼得轻希格斯、规范交点与三支平行汤川顶角吗？ | 在同一完整标量塔模型中，三支顶角都取非零平行味普适系数时，高能正交点要求几何希格斯质量大于 2310 GeV。若额外选平凡的希格斯总和乐并容许非平行顶角，则半周可有一个几何零质量双重态和三支一圈交点。 | [和乐约束、规范投影及平凡标量线反例](replay/ch39-general-flat-twists-yukawa-compatible-light-higgs-obstruction.md) |
| 允许任意矩阵值的平行汤川顶角能解除轻希格斯限制吗？ | 四环面上秩二 $SU(2)$ 丛的奇第二陈数排除非平凡平坦线自扭曲。非零平行矩阵只能是平凡角色上的常数倍恒等，因此仍须满足 2310 GeV 的几何质量下界。在周期希格斯的半周反例中，非平行矩阵系数的归一化导数范数大于 $0.70M_{\rm KK}$。 | [二重覆盖、奇陈数和矩阵值谱界](replay/ch39-charge-three-flat-self-twists-and-yukawa-spurion-gap.md) |
| 在相邻步取样中也做整塔替换，会得到多高的交点和多轻的标量？ | 固定 $M_{\rm KK}=2\times10^{16}$ GeV、自旋 0011 与中心输入，五个费米子塔和完整标量塔在光滑荷三相位的一圈正交点约为 $1.01209\times10^{15}$ GeV。最轻的两个标量同重，均为 $M_{\rm KK}/\sqrt2$。实际零点在固定尺度上可逐容差逼近此交点。1 TeV 耦合是外给的边界值。 | [标量计数、全输入盒与零点逼近](replay/ch39-adjacent-fixed-scale-full-higgs-tower-crossing.md) |
| 实际双钟趋近碰撞时，五种带荷表示能同时变得多轻？ | 固定自旋 $(0,0,1/2,0)$。共用短线角时，按五种表示的最低平方质量排序，第三、第四和第五项能达到的最低值分别为 $9/50,97/490,11/50$，单位为 $M_{\rm KK}^2$。以 $39/200$ 为截止，实际零点在趋整周的条件极限中恰有三种通过的比例为 $17/60$，四种同时通过的情形在充分窄的穿孔邻域中被排除。 | [有限有理计算、取等相位与双钟条件频率](replay/ch39-actual-zero-joint-collision-mass-floors.md) |
| 固定质量标尺，同一个荷三联络能同时给三模和三支规范交汇吗？ | 将每一步换成相邻两步之和，取共同自旋 $(0,0,1/2,1/2)$、1 TeV 中心输入及 $M_{\rm KK}=2\times10^{16}$ GeV。存在光滑连续相位使每种表示保有三个同手征零模，且五塔有限固有时一圈交点在 $6.6994323374\times10^{14}$ GeV。每个给定正容差均有正下自然密度的实际黎曼零点在这两个固定尺度逼近交汇。精确相位与命中编号尚待定量。 | [固定尺度的符号、介值与零点密度](replay/ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md) · [允许调标尺时的两种阈值处方](replay/ch39-trivial-flat-boundary-physical-gauge-intersection.md) |
| 将同一热阈值用于两圈纯规范系数后，固定标尺的交点能否保留？ | 在相邻步轨道、1 TeV 中心输入和固定 $M_{\rm KK}=2\times10^{16}$ GeV 下，存在三个同手征零模与三支纯规范两圈交点共存的光滑相位。交点能量在 $(4.14,6.19)\times10^{14}$ GeV，公共逆耦合在 $(38.4,39.1)$。两圈质量阈值采用指定的热插值。 | [两圈系数、全程正性与两个投影的夹逼](replay/ch39-adjacent-fixed-kk-coupled-two-loop-threshold-flow.md) |
| 固定标尺的一圈交点还预言了哪些正质量层？ | 对上述中心输入、精确半周和原五塔处方，夸克双重态与轻子双重态各有四个同质量的额外 Dirac 多重态，几何质量约为 $1.4167366094\times10^{13}$ GeV。每座塔的第五层质量均超过 $1.24M_{\rm KK}$。用实际零点检验这项预测还须估计该相位的首个协变本征值。 | [四重计数、质量区间与逐号检验](replay/ch39-fixed-scale-crossing-predicts-four-light-dirac-masses.md) |
| 若要求周期几何希格斯轻且高能超荷、色耦合同时为正，局域味顶角容许多大质量层级？ | 在五循环等变的光滑自对偶荷三背景、一圈绝对固有时阈值和 1 TeV 边际输入盒内，若最低几何质量至多 130 GeV，则夸克双重态首个正 Dirac 质量大于 2618.46559 GeV。取最低平面波和味普适树级顶角，上、下型质量各自的最轻与最重之比均大于 0.99876。 | [色支预算、四元数热迹与零模重叠](replay/ch39-light-periodic-higgs-positive-color-forces-quark-gap.md) |
| 让所有重费米子和三代零模共同混合，轻夸克质量能分开多少？ | 对一个局域、味普适的八维洛伦兹标量汤川顶角、至多 130 GeV 的几何平面波及同一未破缺规范正性条件，完整树级 KK 质量算符给 $m_1/m_3>0.99876680$，第四个质量超过 2487.61652 GeV。上、下型分别不能直接匹配同尺度的夸克层级。 | [全塔平方算符、伙伴相对号与谱隙](replay/ch39-light-higgs-full-kk-yukawa-singular-mass-gap.md) |
| 在算出精确连续交点之前，能给出一份实际零点候选名单吗？ | 用前 4096 枚零点，在两钟各容许 0.01393 周的角误差时，恰需 23 个编号就能覆盖全部可能的交点位置。最坏间隙在第 2240、3950 枚之间。所列候选均有稳定荷三联络。 | [23 个编号、最优角半径与稳定性复算](replay/ch39-actual-ordinal-cover-of-unknown-fixed-scale-phase.md) |
| 前 4096 枚实际零点能在原五塔的两个固定能标达到 0.0203 的逆耦合极差吗？ | 对指定自旋、中心输入及任一光滑五循环等变的自对偶荷三联络，达到该容差要求差钟距半周小于 0.0000745384 周。前 4096 枚无一在带内。第 12 枚极差大于 0.09，第 1090 枚大于 0.0203。 | [两个规范投影](replay/ch39-fixed-energy-two-doublet-projections.md) · [4096 枚逐号证书](replay/ch39-actual-4096-fixed-scale-gauge-residual-obstruction.md) · [剩余两枚的旋转权与质量劈裂](replay/ch39-two-surviving-ordinals-quaternionic-doublet-splitting.md) |
| 如果精确相交，两个算术钟究竟要差多少？ | 在原五塔、自旋 0011 和同一固定能标处，任一允许的光滑等变荷三背景都要求两钟差恰为半周。若距半周 $0<h<1/4000$ 周，则三支极差大于 $230000h^2$。是否有实际零点恰好落在所需的等差高度数列上，并在首钟给出正确曝光量，仍开放。 | [低谱劈裂、热迹尾与全相位必要条件](replay/ch39-fixed-energy-half-turn-rigidity-all-smooth-phases.md) |
| 可以把已排除的精确命中延伸到哪个实际编号？ | 在最先 32,768 个半周候选高度左右各 $10^{-8}$ 的闭区间上，ζ 函数在临界线上非零。结合已发表的有限高度临界线验证与全带计数，前 7,230,353 枚全部排除原五塔固定尺度的精确交点，三支极差均大于 $1.805\times10^{-15}$。 | [候选高度、零点计数与闭区间证书](replay/ch39-sparse-half-turn-height-lattice-finite-zero-exclusion.md) |
| 半周交点能保留三代并消去八维局部反常吗？ | 加入两份八维手征相反、携带互逆五阶平坦线的标准模型味单态家族。它们消去局部反常且在半周附近有正质量隙，原两个能标上仍有三代与三支规范交点。新增场与平坦线属于模型输入。 | [反常多项式、旁观者谱与固定能标](replay/ch39-fixed-scale-crossing-eight-dimensional-anomaly-completion.md) |
| 若允许 Wilson 角独立变化，半周交点也是物质一圈势的最低点吗？ | 在每个精确交点的同一光滑味联络上，将角从半周改为零会降低完整费米子一圈真空能密度。降幅除以 $M_{\rm KK}^4$ 落在 $(0.0392655,0.03934031)$。此差消去了两端共同的局部真空项。 | [绕行展开、全固有时积分与能量差](replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md) |
| 放开匹配能标与共同固有时窗口后，原五塔还能让规范交点成为短 Wilson 角的真空吗？ | 在自旋 $0011$ 下，任意能标与共同权重 $0\le H\le1$ 的精确交点及逆耦合极差至多 $0.0013$ 的近交点，都比同一味联络的零角高逾 $0.0123 M_{\rm KK}^4$。整条 $1/1000$ 低角带也给出降能。若只允许实际零点编号参与比较，同联络的竞争编号仍需独立认证。 | [三条候选弧、统一势差与逐号适用条件](replay/ch39-arbitrary-matching-crossings-lose-to-zero-wilson-angle.md) · [Arb 复算](replay/ch39-arbitrary-matching-crossings-lose-to-zero-wilson-angle.py) |
| 在原五塔的实际零点编号中，能量最低与三支近交汇能否同时实现？ | 每个稳定且能在某个共同匹配权重与能标下达到极差至多 0.001 的编号，都有使用自身味联络的实际竞争编号。对事先给定且在稳定区连续的共同零角基线，一个固定低角开盒以正自然密度给出降能逾 $0.01M_{\rm KK}^4$ 的编号，其三支极差在任意共同窗口和能标下均大于 3.65158437。冻结 RH 加公开的盒计数给每个充分高的倍高窗至少 $cT/\log T$ 个计重竞争编号。全圆统一连续模允许统一起算高度。 | [逐编号能差、避开不稳定首钟与复算](replay/ch39-actual-five-tower-matches-are-not-vacua.md) |
| 能否预先只用有限个实际零点排除原五塔近交汇真空？ | 在共同归一化和按周计圆距 1-Lipschitz 的零角基线下，任一达到逆耦合极差 $\Delta\le0.0013$ 的稳定编号，都比固定表内至少一枚零点高逾 $0.001M_{\rm KK}^4$。表含 60 枚，编号均不超过 5088，各自在原模型的任意共同窗口及匹配能标下都有 $\Delta>1.08486024$。 | [有限覆盖、基线的精确极值与复算](replay/ch39-finite-actual-zero-wilson-competitor-cover.md) |
| 有多少实际零点无论怎样选一圈能标和共同固有时窗口都不能交汇？ | 原相邻步 Serre 族中，稳定首钟与差钟距整周至多 1/40 的计重编号自然密度恰为 1/20。这批编号的三支逆耦合极差严格大于 1.08486024。逐荷谱隙也将 1/1000 窄带的下界提高到 3.65158437。 | [逐超荷热迹界和实际零点密度](replay/ch39-small-wilson-angle-excludes-all-common-matching-windows.md) |
| 在固定尺度的半周近区，任意合格味联络能否补偿差钟偏移？ | 离半周至多 $10^{-8}$ 周时，逆耦合极差 $\Delta\ge1.375\times10^6\delta^2$。若 $\Delta\le10^{-4}$，有号投影 $5D_{12}+8D_{23}\ge1.1\times10^7\delta^2$。精确交点当且仅当差钟为半周且两中心的曝光差为 $W_*$。RH 下趋近仍需分别验证零点等式和味谱等式。 | [热迹曲率、有限偏角及复算](replay/ch39-fixed-scale-half-turn-local-quadratic-rigidity.md) |
| 原双钟能否让同一个味联络从半周走到精确零角？ | 标记环面上的光滑稳定相邻步 Serre 味规范类唯一确定首钟相位。同一类至多对应一个有限阶差钟，精确半周与精确零角互斥。在原一圈精确交点的同类上，其他连续高度仍可逼近零角并降低费米子势。实际半周命中仍须认证候选高度的零点及奇偶塔曝光差。 | [不变平方截面、全相位区间和双钟条件](replay/ch39-adjacent-pair-gauge-class-wilson-rigidity.md) |
| 半周交点附近，Wilson 角往哪边偏会降低能量？ | 同一味联络上，费米子一圈势沿原短线角在半周取严格局部极小。在四个平坦超荷和乐方向中，二阶变分有三个负方向、一个正方向，故半周是鞍点。十五个非零半周平移的五塔费米子一圈势均比原角低逾 \(0.03919531M_{
| 六分之一周和六分之五周附近的原费米子势是否驻定？ | 在同一光滑味联络上，周期最低平方谱不超过 \(10^{-12}\) 时，两侧各 \(10^{-9}\) 周闭带内的归一化短线导数分别小于 \(-0.01116\) 和大于 \(0.01116\)。原中心边界与固定 KK 标尺下，若带内三支耦合相等，则周期最低平方谱小于 \(1.087\times10^{-14}\)，可固定联络沿短线微移降能。实际零点精确命中仍开放。 | [一阶绕行和、物理匹配与复算](replay/ch39-sixth-turn-wilson-fermion-force.md) |
| 自由 Wilson 子群与可变补偿角能选中半周吗？ | 在固定精确交点的原五塔费米子势上，每个非平凡闭子群都含严格低能点。最小降幅唯一出现在短线三阶子群，归一化差在 \((0.00171878,0.00183421)\)。整数字符选择半周的必要条件为行格等于全整数格；相对标量势允许任意非零子群联合滑移时仍严格降能。 | [闭子群证明与独立复算](replay/ch39-fixed-crossing-wilson-closed-subgroup-obstruction.md) |
m KK}^4\)，故单靠整数字符读取和乐的附加势要选中原角，字符矩阵模二须满秩。 | [绕行二阶矩与四方向惯性](replay/ch39-fixed-crossing-wilson-hessian-on-flat-holonomy-torus.md) · [十五个二阶竞争点与模二秩条件](replay/ch39-fixed-crossing-wilson-two-torsion-obstruction.md) |
| 可否在原固定尺度上让半周既是三支规范交点又是四维 Wilson 势的最低点？ | 在同一光滑味联络上加九份质量 $10^9$ GeV 的完整味单态复标量家族，预置各荷的半周平坦边界。原交点三支公共逆耦合 $>24.6893$，全环面势差 $>0.0040929 M_{\rm KK}^4\lVert t\rVert^2$。家族数、质量与边界是新增输入。 | [全绕行势界、规范群迹及区间复算](replay/ch39-complete-scalar-families-stabilize-the-wilson-crossing.md) |
| 不预置补偿角色，零角能同时选定 Wilson 真空与正规范交点吗？ | 原五塔和自旋 \(0011\) 上加入九份 \(10^9\) GeV 的完整周期复标量家族和八份约 \(13673.79466\) GeV 的周期弱双重态。对每个允许的味联络，零角是整四环面的唯一势能极小，三支在 \(5.0017863\times10^{13}\) GeV 精确交汇，公共逆耦合 \(>28.60931\)。场谱与质量是模型输入。 | [零角全局势界、有限窗调谐和实际零点的二阶容差](replay/ch39-periodic-scalars-zero-wilson-crossing.md) |
| 同一个零角交点与完整周期标量谱能决定树级 \(QQQL\) 吗？ | 固定 \(15f70e\) 的味联络、质量谱及高斯一圈阈值和势，两种 Yukawa 作用给最低标量层 \(C(0)=0\) 或 \(10^{-18}\,\mathrm{GeV}^{-2}\)。全动量消失恰要求每个不同平方质量本征空间内的投影正交。九份同质量时固定一个非零耦合向量，另一个有八个复线性自由度。 | [两作用、全塔和选择律](replay/ch39-periodic-scalar-qqql-exchange.md) · [Grassmann 与阈值复算](replay/ch39-periodic-scalar-qqql-exchange.py) |
| 精确调谐后，任意小而非零的差钟还能交汇吗？ | 对整个稳定味联络族和 $0<\lvert d\rvert\le1/4000$，原精确参数给出 $\Delta>362000d^2$。投影消去八份双重态，热迹偶性和 Hessian 控制有隙谱的二阶余项。与独立公开外区证书合并，零角是整个短线圆的唯一规范交点。 | [中央带证明、有限位数核查与 Arb 复算](replay/ch39-periodic-scalars-central-gauge-uniqueness.md) |
| 固定周期复标量的一圈交点能否通过共同热核的纯规范两圈检验？ | 原尺度给 \(\Delta_{12}\in(0.45660,0.45662)\)、\(\Delta_{23}\in(-0.64999,-0.64997)\)，原质量在 1 TeV 至 \(M_{\rm KK}\) 内无交点。重新调质量时，每个固定允许味联络在 \(m_H\in(430290,430335)\) GeV、\(\mu\in(5.73439,5.73442)\times10^{13}\) GeV 内有交点。 | [全谱尾界、固定质量排除与重调闭盒](replay/ch39-periodic-scalars-two-loop-flow.md) |
| 同一周期标量规范交点的有限真空能能否固定半径？ | 对两组匹配质量盒、所有允许味联络及整段短线角 $\lvert d\rvert\le10^{-3}$，去零绕行的一圈物质能 $V_{\ne0}/M^4<-0.0205183$，固定标记、物理质量和四维度量时 $M^{-4}\partial_{\log M}V_{\ne0}<-0.0820733$。该项没有径向驻点，观测 $\Lambda$ 还需要全引力作用。 | [谱计数、格和尾界与径向复算](replay/ch39-periodic-scalars-nonzero-winding-radial.md) |
| 全圆短线角上，普通周期标量与原五塔的绕行势能否稳定半径？ | 固定形状、联络、角与物理体质量，有至少一个正标量体质量时，任意有限半径驻点都是严格极大。乘积与四维 Einstein 标架均成立。原两组匹配盒在参考半径的归一化导数上界分别为 \(-0.0820733\) 和 \(-0.2462197\)。 | [全圆书面推导与精确有理证书](replay/ch39-periodic-scalars-all-angle-radial.md) |
| 十九态壳相位自由能能否同时稳定原紧化半径？ | 固定两档物理质量、联络和差钟，在 \(M=2\times10^{16}\,\mathrm{GeV}\) 和 \(\lvert d\rvert\le10^{-3}\) 内，任意正温比及固定相位的单份壳项仍留下 \(0.12711729995\) 与 \(0.38135209981\) 以上的负压力绝对值。自由相位包络与 Haar 积分严格加强非零角的负压力。\(T=1\) 在六枚实际角的整个相位圆上同样加强。 | [三阶矩证明、逐枚整数必要条件与 Arb 复算](replay/ch39-nineteen-shell-radial-pressure.md) |
| 若同时保留三个固定局部幂次，还能有非负能量的径向极小吗？ | 在固定正八维 EH 的未翘曲 Einstein 截断里，\(M^4,M^{12}\) 两项可任意取系数。\(M^8\) 系数非负且至少一个周期标量有正质量时，整个短线圆上的 Minkowski 与 de Sitter 驻点均有严格负的径向曲率。 | [Weyl 换算、全圆 Abel 下界与有理复算](replay/ch39-periodic-scalars-eh-three-powers.md) |
| 原生荷三自对偶味联络能否提供正的高阶径向项？ | 固定原度量和荷三丛，\(\int |F|^2|\nabla_A F|^2\) 在全体光滑自对偶联络上达到正下界，固定五循环提升的非空扇区也达到其自身下界。正项给 Einstein 势 \(M^{14}\)。固定两档体质量的实际零点共用尺度上，投影不等式判定严格径向极小，等号的三阶导数在全短线圆为正。 | [正作用、紧性与有限复算](replay/ch39-native-charge-three-positive-curvature-action.md) |
| 固定全部旧一圈质量，用差钟能恢复纯规范两圈交汇吗？ | 每个允许味联络在正负两侧各有至少一处交点。\(\lvert d\rvert\in(5.0684,5.0691)\times10^{-12}\) 周，\(\mu\in(5.73439,5.73442)\times10^{13}\) GeV。整个 \(1\,\mathrm{TeV}\) 至 \(M_{\rm KK}\) 窗内，\(\lvert d\rvert\le5.06\times10^{-12}\) 周排除交汇。沿短线任一交点的一圈相对势超过同一味联络的零角真空 \(2.09\times10^{-25}M_{\rm KK}^4\)。 | [逐表示热权、双盒与全窗排除](replay/ch39-periodic-scalars-fixed-mass-two-loop-wilson.md) · [Arb 复算](replay/ch39-periodic-scalars-fixed-mass-two-loop-wilson.py) |
| 同一周期复标量场表加入实测顶夸克输入后，能否恢复原质量的交点？ | 固定规范中心输入，表 2 的整个顶输入带 \(y_t\in[0.8573,0.8659]\) 下，原一圈质量在 1 TeV 至 \(M_{\rm KK}\) 无交点。重调闭盒为 \(m_H\in[438900,439900]\) GeV，\(\log(\mu/\mathrm{TeV})\in[24.77217,24.77225]\)。 | [两圈规范与一圈顶汤川流、全尺度排除与 Arb 复算](replay/ch39-periodic-scalars-top-yukawa-flow.md) |
| 保留原一圈体质量时，极小的非零差钟能否恢复含顶两圈交点？ | 逐固定稳定味联络与表 2 顶输入，\(10^{12}\lvert d\rvert\in[5.168,5.184]\) 的正负角盒各有交点，\(t\in[24.77215,24.77227]\)。\(\lvert d\rvert\le10^{-13}\) 周的全能窗排除。见证的一圈角代价为正，实际编号按经典 RH 的双钟盒逼近。 | [逐分量热权、全塔尾与区间复算](replay/ch39-fixed-body-wilson-top-crossing.md) |
| 固定两档体质量的全塔两圈流有实际零点见证吗？ | 两套流各证三对正负角交点，各有三个固定能标的有理角子段使极差小于 0.001。实际第 61,929,922 枚的稳定首钟进入纯规范外侧容差段，含顶极差在 0.003 到 0.004 之间。 | [两套全塔区间推进、实际编号与稳定性](replay/ch39-fixed-mass-split-wilson-crossings.md) |
| 固定两档体质量时，每个顶初值都有三个连续匹配尺度吗？ | 对每个稳定首钟和每个顶初值，三个互不相交的正角盒及各自负反射中均有严格三支交点。两个低角盒的全物质角激发比原 93 纳周达标带至少低 99.539% 和 95.72%。双钟 Haar 给任意正容差的实际编号正下密度。 | [全顶带闭盒、热尾、角势与复算](replay/ch39-two-fixed-mass-full-top-three-exact-crossings.md) |
| 固定原两档体质量、能标和公开短线角，实际零点能否达到两圈千分之一匹配？ | 对所有允许味联络，纯规范在 \(t_0=24.772335\)、含顶全带在 \(t_0=24.772211\)。各自的正负角带半径为 \(10^{-14}\) 周，三支正逆耦合极差分别小于 \(0.000440\) 与 \(0.000502\)。达到显式起点后的每个移动窗在四条相斥角带内各有严格计重下界。 | [固定能标、全塔热尾与零点计数](replay/ch39-fixed-scale-wilson-zero-hits.md) |
| 能否在有限事件窗中认证约十分之一微周的实际差钟？ | 两次分块 Riemann–Siegel FFT 筛选后，以严格 Hardy 符号和端点总计数认证了四枚单零点及原双钟。纯规范筛选的两枚满足 \(\lvert d\rvert\in(9.18,9.20)\times10^{-8}\) 周，含顶筛选的两枚满足 \(\lvert d\rvert\in(9.33,9.35)\times10^{-8}\) 周。筛选可以漏报。 | [四点算术证书与可选扫描](replay/ch39-difference-clock-event-fft.md) |
| 同一个偶 Wilson 势能否让两枚固定尺度含顶样本同时成为角真空？ | 若势与首钟无关，且两枚差钟及其反射都是全圆最低点，则最低谐波次数为 4。次数 4 和 6 时，两点以势振幅归一化的弧度曲率分别小于 $3.105\times10^{-43}$ 和 $7.956\times10^{-42}$。横跨两套流的四点共同最低值另需至少八次，八次时四点曲率均小于 $1.704\times10^{-97}$。 | [书面证明、四枚证书输入与有理复算](replay/ch39-common-difference-clock-minima.md) |
| 固定八份周期弱双态的原一圈质量，1 TeV 边际输入能恢复两圈交汇吗？ | 对整个 SM 三维边际盒、所有允许味联络及 1 TeV 至 $M_{\rm KK}$，三支逆耦合极差严格大于 $0.520$。固定 $g_1,g_2$ 中心值后，至少一处交点需要 $g_3\in(1.105,1.115)$，超过边际上端至少 $0.0437$。 | [比较定理、全能标证书与复算](replay/ch39-periodic-scalars-two-loop-marginal-box.md) |
| 若新增周期标量的体质量固定为零，只调场数和尺度能达到 \(0.001\) 吗？ | 固定三支 1 TeV 中心输入、九份 \(10^9\) GeV 家族和自旋 \(0011\)，对全部非负整数份 \(Q,U,D,L,E\) 及共轭，零角仍是唯一角真空。在 \(10^{13}\) 至 \(10^{15}\) GeV 闭窗，完整 KK 谱的最佳逆耦合极差在 \((0.00397838,0.00397840)\)。最少六份 \(2Q+3L+E\) 在约 \(3.039361048\times10^{14}\) GeV 实现，三支为正。固定该模型的真实零点以二次误差逼近这个极差及各自零角真空。 | [精确斜率格、全谱误差和 RH 逼近](replay/ch39-massless-periodic-scalar-gauge-minimax.md) |
| 所有忠实标准模型商群表示的共同周期阈值，能给出哪些斜率？ | 一份复标量归一化的完整整数格为 \(i+2j\equiv0\pmod6\)。抵消指定反常的 Weyl 场落在四倍子格，Dirac 场实现整座四倍子格。零体质量费米子类的最优斜率为 \((186,27)\)，极差 \(0.17439866617\ldots\)。两份普通周期 Dirac 弱双重态若允许共同正质量调谐，则在约 \(5.00\times10^{13}\) GeV 精确匹配。新增周期费米子自身使非平凡和乐降能。 | [商群与反常证明、全时实势、完整有限窗与 RH 容差](replay/ch39-periodic-fermion-threshold-lattice.md) · [Arb 复算](replay/ch39-periodic-fermion-threshold-lattice.py) |
| 维持三支 1 TeV 中心值，只用两档固定体质量能否达到一圈容差？ | 零体质量取 \(2Q+U\)，\(10^9\) GeV 取 \(Q+6L\)。零角仍是唯一角真空，在约 \(5.71105419055\times10^{14}\) GeV 有 \(\Delta\in(0.0001356686961,0.0001356686963)\)，三支均大于 24.7。两档任意有限维周期复标量表示的零角正耦合极差在原闭窗内严格大于 \(7.2\times10^{-8}\)。固定场表在差钟距零至多 \(1.6\times10^{-15}\) 周时仍有 \(\Delta<0.001\)。 | [两档质量、整格排除与实际零点](replay/ch39-two-fixed-mass-periodic-scalars.md) |
| 两档体质量的含顶两圈流是否已有稳定的实际零点见证？ | 正零点 \(1665780304\) 与 \(2852211511\) 取各自首钟与差钟，共用 \(t=26.90320645\)。对每个 \(y_t(1\,\mathrm{TeV})\in[0.8573,0.8659]\)，两枚的全塔逆耦合极差分别严格小于 \(0.0001421\) 和 \(0.0001090\)。相对同一味联络的零角一圈势差为正。 | [ζ 编号隔离、全塔余项与区间复算](replay/ch39-two-fixed-mass-actual-zeros.md) |
| 每个整数循环格距都保留周期标量的半周角序吗？ | 对指定局部余弦色散，任意 \(L\ge2\) 和任意组不相交坐标对，归一热迹对每个折叠角严格递减。两档体质量的 168 个带荷周期复分量在第 2852211511 枚实际 ζ 零点的有限内部对数行列式逐个严格大于第 1665780304 枚。 | [任意格距证明与可复算证书](replay/ch39-all-finite-cyclic-a4-grids-scalar-angle-order.md) |
| 两枚实际匹配零点的完整标量塔给出怎样的相对引力读数？ | 共用四维外背景、固定场表与内尺度时，第二枚减第一枚的 \(\Delta H\in(-9.907278950874,-9.907278950872)\times10^{18}\,\mathrm{GeV}^2\)，\(\Delta V\in(1.0159715924356,1.0159715924360)\times10^{49}\,\mathrm{GeV}^4\)。零绕行逐行消去。另给指定匹配尺度的有限 proper-time 读数。 | [相对行列式及独立 Arb 复算](replay/ch39-two-actual-zeros-uv-finite-newton-and-vacuum-split.md) |
| 七行周期标量全塔能否读出同编号零点相对光滑计数的素数幂残差？ | 固定载频下，真空能差与曲率系数差的 $T$ 级残差及一阶位移和都趋向 $-\Lambda(m)\overline P/(2\pi\sqrt m)$。两项的 Haar 均值严格异号，$m=2$ 的归一极限分别约为 $-0.004194$ 与 $+0.156$。 | [全塔正则性、同编号极限与均值复算](replay/ch39-kk-scalar-prime-power-residual.md) |
| 四维 \(A_4\) 有限网格怎样接到两枚实际角的完整标量塔？ | 固定同一场表和低动量归一，\(\Delta V_L,\Delta H_L\) 对各 \(0<\alpha<2\) 都以 \(O(L^{-\alpha})\) 收敛至完整 Ewald 值。在 \(L=3,4,6,12\) 的严格区间中，真空差高于连续值，Newton 项差低于连续值。 | [细化证明和有限谱复算](replay/ch39-finite-grid-ewald-continuum-limit-relative-vacuum.md) |
| 两档体质量的实际零点全顶流给出怎样的 Higgs 临界弱尺度？ | 固定原两编号、全角带及全顶带，在 \(t_*=26.90320645\) 施加 \(\lambda(\mu_*)=0\)，1 TeV 临界四次值在 \((0.10780,0.11684)\)，173.34 GeV 临界值在 \((0.13571,0.14594)\)。指定弱尺度窗口 \([0.125,0.128]\) 的正向终值在 \((-0.03015,-0.01178)\)。一圈 top-only 标量截断的全塔余项及两种闭网格均经严格复算。 | [临界值、弱尺度全塔余项和独立 RK4](replay/ch39-two-fixed-mass-higgs-weak-critical-quartic.md) |
| 高度一千万以内，宽零角窗是否命中两档体质量的已认证匹配角盒？ | 88,612 个正格窗中只保留实际第 7,372,546 枚，差钟约为 $+5.77104\times10^{-8}$ 周。六组已认证角盒及其负角反射均未命中。该编号在两档谱的纯规范和含顶全带固定能标，极差分别在 $(0.0796663,0.0796665)$ 与 $(0.08271,0.08289)$。 | [闭窗证明与全塔流](replay/ch39-wide-zero-angle-prefix.md) · [Arb 复算](replay/ch39-wide-zero-angle-prefix.py) |
| 两档固定体质量的场表有可直接认证的实际两圈编号吗？ | 纯规范第 61,929,922 枚在 \(A_1=A_3\) 处有 \(0.000103<\Delta<0.000106\)。含中心顶流第 332,714,659 枚有 \(0.000620<\Delta<0.000623\)。两枚均满足首钟稳定及全塔尾界，角势在各自同联络的零角更低。 | [实际零点、稳定性与全塔复算](replay/ch39-two-mass-actual-zeta-matching.md) |
| 原生 Q1+Q3 共用差钟能同时匹配味与规范吗？ | 仅 \(U=\lvert V_{ub}\rvert^2\) 的相对千分之一便要求 \(0.0238021<\lvert d\rvert<0.0238348\) 周。在更宽的 \([0.02379,0.02385]\) 绝对差钟带内，两档体质量谱及八双重态谱从 1 TeV 到 \(M_{
m KK}\) 全程 \(A_i>7\)、\(\Delta>3.2427\)，覆盖纯规范与整个顶输入带。 | [六面味读数和连续时间热迹证书](replay/ch39-native-q1-q3-all-scale-exclusion.md) |
| 两档规范阈值谱也能稳定紧化半径吗？ | 固定外部度量、零角与联络，15 个无质量和 153 个有质量复标量的一圈非零绕行势在全半径上严格递增或仅有一个严格极大。原标尺处 \(\Pi/M^4<-0.1272028882\)。结论推广到任意固定质量比的负号玻色塔，完整真空能另需局部项与引力匹配。 | [全半径证明、原尺度区间与第四问](replay/ch39-two-fixed-mass-radial-classification.md) |
| 固定八维 Einstein 项及两个任意实局部系数时，原匹配半径可有非负能量极小吗？ | 在 \(\lvert d\rvert\le10^{-3}\) 周内，八双态和两档谱的非负能量驻点沿半径均严格极大。原物理质量下，局部极小分别要求 \(V/M_0^4<-0.02051832\) 和 \(V/M_0^4<-0.03177934\)。两档谱的四枚有限零点逐号适用。 | [Weyl 归一化、质量比盒与区间证书](replay/ch39-periodic-scalars-einstein-radial-exclusion.md) |
| 放开 1 TeV 的三个边际输入后，零质量谱能否在零 Wilson 真空精确交汇？ | 固定 \(g_1,g_2\) 的中心及六份 \(2Q+3L+E\)，唯一的 \(g_3\simeq1.05797427326331\) 在 \(\mu\simeq3.0273886786\times10^{14}\) GeV 给出三支相等。全边际盒只有 \((190,28)\) 与 \((204,30)\) 能达到 \(\Delta\le0.001\)，各自在整个电弱输入盒上给出严格交点图。旧同型双态类只在七份零质量图上方最少八份。 | [全盒格点、完整 KK 界与七份质量切面](replay/ch39-periodic-scalars-marginal-input-box.md) |
| 七份普通周期弱双重态逐质量可有多重？ | 在固定零 Wilson 模型的 1 TeV 输入边际盒内，七个排序质量的最优上界都由同一耦合角点给出。精确交汇时至少六份体质量低于 961 GeV，且至少一份低于 475 GeV。 | [角点证明、七个质量夹区间与全谱复算](replay/ch39-seven-periodic-doublet-mass-bounds.md) |
| 固定普通周期谱，实际零点要离零 Wilson 角多近才能使极差至多 $0.001$？ | 固定原 $\mu,m_H,M_{\rm KK}$，$\lvert d\rvert\le10^{-14}$ 周时三支逆耦合皆大于 $28.60931$ 且 $\Delta<0.000408$。$1.55\times10^{-14}$ 周内全窗达标，首次容差边界在 $(1.55,1.60)\times10^{-14}$ 周内。稳定命中的无条件下自然密度至少 $3.10\times10^{-14}$。第 237、315、483、754 枚的极差约为 $3.73873528227,4.50068878755,4.50461555833,4.48020667142$。 | [有限窗证明、实际编号与能差](replay/ch39-periodic-scalars-actual-zero-angle-tolerance.md) · [Arb 复算](replay/ch39-periodic-scalars-actual-zero-angle-tolerance.py) |
| 正零点高度不超过 $10^6$ 时，固定普通周期谱最近零角的实际编号是哪一枚？ | 前 1,747,146 枚的最小差钟距约 $1.2888289489141753×10^{-7}$ 周（编号 151487），次小约 $9.8298848833148732×10^{-7}$ 周（275144）。$2×10^{-6}$ 周内恰六枚。最近编号极差在 $(2.65704639702006,2.65704639702008)$，无量纲同联络角能损失小于 $1.745×10^{-12}$，五个 theta 模严格大于 0.079。前缀中差钟距至多 $2/25$ 的稳定编号极差严格大于 0.1559。 | [完整闭窗普查与固定模型](replay/ch39-periodic-scalars-million-height-prefix.md) · [区间复算](replay/ch39-periodic-scalars-million-height-prefix.py) |
| 固定普通周期谱的千分之一规范匹配能在高度 $10^8$ 内出现吗？ | 886,121 个原差钟零角闭窗均由 Arb 直接排除，覆盖按重数编号的前 248,008,025 枚实际正零点。在该模型适用的每枚编号上，逆耦合极差严格大于 $10^{-3}$。 | [闭窗、截止计数与排除下界](replay/ch39-periodic-scalars-hundred-million-height.md) · [区间复算](replay/ch39-periodic-scalars-hundred-million-height.py) |
| 高度一亿内，哪枚实际零点最接近贝伦德零 Wilson 角及所列两圈候选角？ | 前 248,008,025 枚中，最近编号 138053051，次近 72129444，角距分别约为 $1.8733403564\times10^{-9}$ 与 $5.4083073278\times10^{-9}$ 周，$5.78\times10^{-8}$ 周内恰 17 枚。到两圈正负候选带的距离均大于 $1.86814\times10^{-9}$ 周。固定一圈模型在 $|d|\le2/25$ 内的最小极差也由最近编号取得，约为 1.98318。全圆所有稳定编号的极差大于 0.05160。 | [全窗计数、角距、规范及势差](replay/ch39-periodic-scalars-hundred-million-nearest.md) · [Arb 复算](replay/ch39-periodic-scalars-hundred-million-nearest.py) |
| 实际零点与平滑中点的短差钟会受坐标接缝影响多少？ | 前 72,152 对的最大圆距离约 0.00880665 周（第 34 枚）。全圆有 89 至 162 对的线性读数偏移一整周，半周接缝 123 对，零接缝 131 对。原零角圆窗半径为 $2/25$ 时，236 对改变归属。 | [圆距离、接缝计数与低角窗](replay/ch39-actual-smooth-difference-clock-seams.md) · [Arb 复算](replay/ch39-actual-smooth-difference-clock-seams.py) |
| 固定普通周期谱的小角失配可覆盖多宽？ | 对任意允许的味联络，\(\lvert d\rvert\le1.55\times10^{-14}\) 时 \(\Delta<0.00097712\)。两侧 \(1.60\times10^{-14}\le\lvert d\rvert\le10^{-12}\) 时 \(A_2-A_3>0.0010408\)，\(10^{-12}\le\lvert d\rvert\le2/25\) 时 \(A_2-A_3>0.1559\)。固定原能标和质量。 | [统一不等式与有限算术推论](replay/ch39-periodic-scalars-local-angle-exclusion.md) · [Arb 复算](replay/ch39-periodic-scalars-local-angle-exclusion.py) |
| 固定普通周期谱的整条短 Wilson 圆何处可能达到 \(0.001\)？ | 任意允许的味联络上，\(\lvert d\rvert\le1.55\times10^{-14}\) 时达标，达标必有 \(\lvert d\rvert<1.60\times10^{-14}\) 周。全圆外带用三个有号投影，稳定达标编号的上下自然密度分别夹在 \(3.10\times10^{-14}\) 与 \(3.20\times10^{-14}\) 的界内。结合百万高度证书，该前缀每个稳定编号皆有 \(\Delta>0.05160\)。 | [外带整谱证明与内带拼合](replay/ch39-periodic-scalars-full-circle-exclusion.md) · [Arb 复算](replay/ch39-periodic-scalars-full-circle-exclusion.py) |
| 同编号的真实零点和平滑中点会选中同一个最小角距吗？ | 前 1,747,146 个编号的 $2\times10^{-6}$ 周角窗中，实际 6 枚、平滑 7 枚，编号完全不交。 最近编号分别为 151487 与 21304，固定模型的三支极差约为 2.65705 与 2.74134。 固定角带在两列的极限频率相同，有限候选由实际计数余项移动。 | [同编号围证、计数余项与渐近频率](replay/ch39-periodic-scalars-actual-smooth-prefix.md) · [Arb 复算](replay/ch39-periodic-scalars-actual-smooth-prefix.py) |
| 每次走过零 Wilson 角都能找到相邻的实际零点吗？ | 每个充分晚的零角事件（间隔约 $112.85144$ 高度）都有一整段相邻计重编号，在固定小窗内各给稳定味丛、$\Delta<0.00097712$ 和角能损失至多 $2.522625\times10^{-26}M_{\rm KK}^4$。半宽取 $4/\log\log t_k$ 时，每次至少有 $0.13\log t_k/\log\log t_k$ 枚，两项误差均为 $O((\log\log t_k)^{-2})$。相邻达标编号的最大空档约为 $17.96086\log n$。 | [逐事件计数、空档夹逼与条件真空比较](replay/ch39-periodic-scalars-every-wilson-zero-event.md) · [Arb 复算](replay/ch39-periodic-scalars-every-wilson-zero-event.py) |
| 固定周期谱在每个显式高度窗中能保证多少实际零点？ | 实中心 $B\ge\exp(10^{17})$，取 $h=\exp(2\cdot10^{13})$、半宽 $10^{19}h$。每个闭窗都有严格多于 $h\log B/(8\cdot10^{14})$ 个计重稳定编号，三支逆耦合极差 $<0.00097712$。每个编号在自身联络上的无量纲角能损失 $<2.522625\times10^{-26}$。 | [移动窗证明与有限复算](replay/ch39-periodic-scalars-moving-zero-window.md) |
| RH 能否在每个充分高的短区间给出越来越接近交点的真实零点？ | 取任何预先给定的 $\nu>0$，每个充分高的 $(T,T+(\log T)^\nu)$ 都含实际零点，使指定一圈模型同时有三个同手征零模，固定尺度处的逆耦合极差至多为 $C_\nu/\log\log T$。开始高度与误差常数依赖连续交点附近尚待定量的几何数据。 | [代数钟角、RH 零点计数和光滑谱估计](replay/ch39-rh-shrinking-tolerance-fixed-scale-actual-crossings.md) |
| 如果把搜索窗放宽至 $(T,2T]$，能保证多少个逼近交点的真实编号？ | 在 RH 下，每个充分高的倍高窗至少有 $cT$ 枚零点（按重数计）使三支固定尺度逆耦合的极差为 $O(1/\sqrt{\log T})$，且各表示保有三个同手征零模。起算高度和几何误差常数尚无数值。 | [频率分离、Landau–Gonek 公式与周期卷积](replay/ch39-rh-dyadic-zero-box-logarithmic-gauge-accuracy.md) |
| 在同一个倍高窗可以把规范精度再收紧多少？ | 对每个充分高的 $(T,2T]$，RH 保证至少有 $cT/\log T$ 枚零点（按重数计），各表示有三个同手征零模，固定尺度逆耦合极差为 $O(1/\log T)$。算术计数对任何双钟盒中心成立。 | [按频率求和与区间三角多项式](replay/ch39-rh-reciprocal-log-dyadic-phase-boxes-fixed-scale.md) |
| 每个充分高的倍高窗内，低能零角与近交点半周的实际编号有何区别？ | 在 RH 下两盒各至少有 $cT/\log T$ 枚计重零点，各用自身味联络。任意半周命中相对任意零角命中的无量纲能差最终在 $(0.0392655,0.03934031)$。半周盒的逆耦合极差为 $O(1/\log T)$，低能零角盒的极差为 $4.8456000837245397878581\ldots+O(1/\log^2 T)$。 | [相对势连续性、五塔群权与公开复算](replay/ch39-actual-zero-wilson-energy-and-gauge-spread-in-dyadic-windows.md) |
| 前 754 枚实际正零点中，低角窗命中了哪些编号？ | 闭窗 $\lvert d\rvert\le1/1000$ 恰命中 **237、315、483、754**。四枚都给稳定荷三自对偶联络及 $(3,0)$ 手征核。在原固定尺度和五塔一圈处方下，整窗三支逆耦合极差与纯 SM 极差之差小于 $9.83\times10^{-47}$，且极差大于 $4.8456$。 | [有限编号、全塔误差与复算](replay/ch39-zero-angle-ordinals-and-universal-gauge-spread.md) |
| 相邻步对 Serre 族的首钟在哪些实相位稳定？ | 除整周碰撞、非整数半周严格半稳定外，全部实相位斜率稳定。五张归一化 theta 的最小模在距半整格 $r$ 处介于 $0.992r$ 与 $1.571r$ 之间。前 754 枚实际正零点全通过稳定判据，第 43 枚取得最小模约 $0.00165325$。任意非半整首钟可由有理闭盒认证。 | [全圈 Fourier 证明与有限编号复算](replay/ch39-adjacent-serre-real-phase-separation.md) |
| 精确有理 Wilson 角会落在首钟的坏相位吗？ | 任意正高度上的精确有理差钟都给出无理且稳定的首钟。对 $0<x\le10^8$、差钟既约分母至多 6，首钟距半整格大于 $2.4662112\times10^{-8}$ 周，最小格点在 $d=5/6$。格点是否对应实际零点另由零点纵坐标决定。 | [范数下界、三个高度的最小格点和精确有理复算](replay/ch39-rational-wilson-stability-margin.md) |
| 固定一个小容差时，有多少实际编号能逼近同一个连续模型的交点？ | 命中的自然密度在容差 $\varepsilon$ 趋零时渐近于 $C\varepsilon^{1/2+1/m}$，其中 $m$ 是所有半周根中最大的消失阶数。$m$ 有限，$C>0$；两者的数值尚待计算。 | [稳定族的解析性、潮近半周的面积与等分布](replay/ch39-actual-zero-density-asymptotics-near-half-turn-crossings.md) |
| 在这个半周交点，同一局域希格斯能否给三种不同的质量层级？ | 对任意共同复数希格斯剖面，若局域顶角在味空间是恒等映射、每个部门共用一个代际系数，则上型、下型和带电轻子的树级零模质量按各自最大值归一后逐项相同。直接匹配 1 TeV 输入盒时，至少一支的形状偏差超过 0.02757。 | [实零模、共轭重叠与三支奇异值](replay/ch39-half-turn-gauge-crossing-real-flavor-yukawas.md) |
| 从 1 TeV 的实测质量比向上跑动，能在半周交点恢复共同谱形吗？ | 只取轻标准模型的一圈汤川顶角、任意 CKM 混合，并允许正费米子阈值改变规范耦合。到指定交点时，$(y_\mu/y_\tau)/(y_c/y_t)>15.9632$，而共同谱形要求此比为 1。额外味匹配需要弥合大于 2.77029 的相对对数差。 | [九味比较界、规范阻尼与阈值缺口](replay/ch39-half-turn-flavor-shape-obstruction-after-yukawa-running.md) |
| 让五个完整 Dirac 算子也保持五循环，还能靠平坦和乐统一吗？ | 若全部色、弱无质量规范矢量都保留，总中心和乐只有五类。每类的费米子塔按完整的两个统一群多重态分组，各自只给三支逆耦合相同的位移。中心输入下一圈极差的最小值为 3.65602709。 | [五类和乐、完整场表与锐极差](replay/ch39-cyclic-unbroken-standard-model-universal-multiplets.md) |
| 相邻两步之和从何而来，为什么改变谱？ | 要求半周期落在非零 Weierstrass 点时，原整格的最短步恰为相邻和及其反向，平方长 $6/5$。五点轨道在半周期的平坦极限沿全部周期的和乐为单位元，三个固定点各集中一单位荷。该半周期条件是额外的几何选择。 | [全格最短步与模二分类](replay/ch39-minimum-cyclic-marking-weierstrass-selection.md) · [相邻步轨道的三点起泡](replay/ch39-adjacent-step-weierstrass-triple-bubble.md) · [同一稳定分支的独立平滑化](replay/ch39-equivariant-three-point-trivial-flat-smoothing.md) |
| 自旋与超荷方向能否由同一个标记给出？ | 以极化收缩相邻步得到整协向量，再取它的一半为自旋。若以同一双钟差乘该协向量指定超荷角色，五个旋转标记在同一固定标尺、同一光滑相位给出交点。把原短味闭路的读数放到新方向上仍是一项物理假设。 | [整数收缩、全部半角色的谱隙与原闭路检验](replay/ch39-polarized-adjacent-step-derives-spin-and-charge-line.md) |
| 若让五种表示共同选择全部 16 种自旋，能有四种同时越过低质量截止吗？ | 原生五步碰撞端点上，只有六种自旋允许任一平方质量低于 $3/10$。全体自旋下，第四轻表示的锐下界仍是 $97/490$，故充分接近整周时，五种表示中至多三种能低于 $39/200$。两处读数均以 $M_{\rm KK}^2$ 为单位。 | [全自旋的端点谱、重数与有理枚举](replay/ch39-common-spin-collision-five-mass-bounds.md) |
| 实际零点相对同编号平滑高度的波动会传进几何读数吗？ | 四点行列式的差除以平滑相位处的有向导数和固定钟频，再乘 $\log n/\sqrt{2\log\log n}$，经验分布趋于标准正态。适用范围包括 Korolev 的编号窗和全前缀，按重数计入全临界带零点。这一步无条件成立。 | [离散涨落定理、归一化与逐号复算](replay/ch39-selberg-fluctuations-geometric-readout.md) · [RH 下覆盖每个充分大编号的高度与几何误差界](replay/ch39-rh-uniform-smooth-clock-geometry.md) |
| 书中的五步 Wilson 核能选定荷三和手征吗？ | 在给定三物种质量窗并用五角星极化识别两座环面后，正谱在五个固定点上的纤维权与荷三模型逐点相同。保留这五处共轭类而允许改变全局丛，荷 $-2$ 的反自对偶联络达到普通作用的最小值 $16\pi^2$。固定原荷三丛时最小值为 $24\pi^2$。 | [Wilson 核的局部字符](replay/ch39-native-isotropy-lifts-from-books.md) · [反手征见证与最小作用](replay/ch39-opposite-chirality-fixed-fiber-action-minimum.md) |
| 完整手征热迹的局部作用何时把极小从荷 −2 换到荷 +3？ | 同五点纤维类中，$a_4^\pm=Y/3\pm k/2$。在严格强制区，$13v>17u+6\eta$ 恰选荷 $+3$ SD，核为 $(3,0)$。当 $\eta=0$，最小整数对为 $(1,2)$。相邻步稳定族保留逐点权表。另有 $(3,4)$ 的两固定见证在有限热时交换次序。 | [局部系数、全部极小与双模式复算](replay/ch39-local-chiral-heat-selects-charge-three.md) |
| 固定五荷的超荷平方迹能否选出荷三并保留原三代？ | 弱中心与超荷半周在整个 $G_6$ 相同。以内手征相关投影作为完整热迹插入，$q^2$ 迹给 $1:4$，荷 $+3$ 的局部作用低 $35/6$。共同规范刚度的等权读法选 $-2$。投影若直接作用于物理场，会删去三个弱单态零模组。原 Wilson 行列式若同样按 $q^2$ 加权，固定交点的半周势代价恰乘三。 | [中心格、Dirac 配对、反常、权重锥及复算](replay/ch39-weak-parity-chiral-heat-selection.md) |
| 五步循环还怎样约束三代与耦合？ | 循环不变平坦扭转上的三个核角色互异。另给非平凡的循环不变超荷线及单角色希格斯时，下型质量矩阵的秩至多二。原短线超荷在五循环下保持时只能平凡。 | [核角色、共同超荷与汤川矩阵](replay/ch39-cyclic-serre-family-characters-and-ckm.md) |
| 只激活六站中的一站或两站，可以靠作用极小选中上型质量吗？ | 在第 43 枚实际零点的六站六次迹模型中，任意这样的非零场都允许沿空站改变场值，使完整上型 Wilson 矩阵恒定、作用严格下降。15 种站对均成立，对振幅和实参数 $\mu$ 全域有效。 | [下降方向与区间矩阵证书](replay/ch39-sparse-six-site-all-amplitudes-yukawa.md) · [每站振幅至多一时的斜率界和合成质量例](replay/ch39-sparse-six-site-fixed-yukawa-descent.md) |
| 三个站能否通过同一个空站检验？ | 在全部 20 种三站选择上，每个 Frobenius 范数至多 $2^{-30}$ 的非零上型矩阵都有局部唯一解，三站均非零，所有保留矩阵的空站方向一阶导数为零。一个参考方向上，已占站的驻点方程仍有严格残差。 | [三站逆映射、半径与反例](replay/ch39-three-site-empty-variations-fixed-yukawa.md) |
| 固定完整上型矩阵，三站小场能成为驻点吗？ | 第 43 枚实际零点上，全部 20 种三站选择、任意实参数 $\mu$、场的 Frobenius 范数介于零（不含）与 $1/256$（含）之间时，均存在保持完整上型矩阵的严格下降方向。变分可使用全部六站。 | [六站联合变分与区间证书](replay/ch39-three-site-small-field-full-stationarity.md) |
| 为什么会得到三代？同一循环对称能否容许两代？ | 在固定极化、五循环等变且标记截面的零点互异的秩二 Serre 对中，最小正荷恰为三。原生五步首钟除有限个相位外都给出见证，所以合格实际零点的自然密度为一。若允许四份局部重数集中在一点，同一度量与对称性容许荷二的光滑稳定联络和两个同手征零模，其普通杨–米尔斯作用是荷三例的三分之二。 | [约化零点的最小性](replay/ch39-cyclic-serre-minimal-reduced-equivariant-charge.md) · [零点密度](replay/ch39-cyclic-five-step-orbit-serre-index.md) · [半周期的整数证书](replay/ch39-native-half-step-kummer-serre-witness.md) · [局部分类](replay/ch39-cyclic-serre-punctual-charge-two.md) · [四阶喷射反例](replay/ch39-four-jet-weierstrass-cyclic-charge-two.md) |
| 哪些实相位会使五点退化？ | 对全部 $0<t<1$，五个四点行列式都非零，唯一例外为整周。实际零点序列中合格编号的自然密度为一。逐枚排除钟角恰逢整周仍开放。 | [Fourier 分解、端点六阶零点与全圆区间证书](replay/ch39-cyclic-serre-phase-exception-set.md) |
| 首枚零点确定的联络，会被普通杨–米尔斯作用单独选中吗？ | 固定标记、度量和行列式，首枚零点处的光滑模空间有 24 个实维。保持五步循环后仍有 4 个实维，自由移动五点轨道的起点给出局部坐标，整个族作用相同。另一种极化在原点中心放置五步时会发生取值退化，按第一标记步平移后，前五枚实际零点分别通过检验。 | [首零点的固定轨迹与经典作用](replay/ch39-cyclic-serre-invariant-moduli-dimension.md) · [另一极化上的双钟平移对照](replay/ch39-zero-clock-serre-five-translates.md) |
| 实际与平滑零点时钟在三代构造中给出怎样的差异？ | 第 2–257 枚两侧全数给出三代。固定阈值 $D<2^{-20}$ 两边各有 14 枚，其中 10 枚相同。实际侧离退化最近的是第 200 枚，平滑侧是第 170 枚。$D$ 衡量固定基底下的四点行列式。 | [留出设计](replay/ch39-cyclic-serre-zero-holdout-design.md) · [逐编号复算及交叉表](replay/ch39-cyclic-serre-zero-holdout-score.md) |
| 能从规范联络本身读回时钟吗？ | 固定标记和对称主极化后，唯一到标量倍数的截面恢复五个点及其时钟相位。再允许保持原点与极化的等距同构，相位只辨到正负。首枚实际高度和固定平滑中点分别给无量纲点间距 0.10312045 和 0.06757653，其荷与普通杨–米尔斯作用相同。 | [重建、距离的精确分布和首枚对照](replay/ch39-cyclic-serre-reconstructible-zero-geometry.md) |
| 一个行列式读数能恢复多少时钟信息？ | 除以半周期值后，四点行列式在半周期内严格递增，故每个精确读数唯一确定 $\min(t,1-t)$。实际零点序列的中位读数为 0.15330138。首枚零点由有限素数认证得到的折叠相位约 0.07291717，平滑中点给约 0.04778382。 | [全区间导数证书、逆映射与分位数](replay/ch39-cyclic-theta-readout-phase-inversion.md) |
| 原度量上的正荷能量密度能任意接近均匀吗？ | 在原标记度量上固定正整数荷，光滑自对偶 $SU(2)$ 联络的归一化能量密度与常数的 $L^1$ 距离有严格正的统一下界。给出的保守显式界随荷衰减。 | [椭圆估计、整数 Hodge 格与显式距离界](replay/ch39-su2-constant-density-independent-test.md) |
| 轻标量和重矢量型夸克能否由非均匀标量基态产生一支弱汤川耦合？ | 在荷二自对偶背景上拼接一枚局部瞬子，另给标量正曲率耦合 $\kappa |F|^2$。其真实基态对三代的重叠矩阵可有一枚本征值趋零、两枚保持正值，且可选共同标尺与耦合使标量低于 130 GeV、额外夸克高于 1 TeV。该耦合和泡尺度仍需物理选择。 | [基态谱、泡零模与质量单位](replay/ch39-curvature-coupled-ground-higgs-bubble.md) |
| 五个固定点的数据能选出哪些荷？ | 对任意光滑五循环等变 $SU(2)$ 丛，若固定点的两条纤维权为 $\pm a_j$，则复取向的 $c_2\equiv-\sum_j a_j^2/3\pmod5$。指定首零点构造的五个纤维共轭类后，全部拓扑荷为 $3+5\mathbb Z$，且已有自对偶荷三见证。由原作用选出这些纤维角色仍开放。 | [等变粘合及全部 243 项有限复算](replay/ch39-cyclic-fixed-fiber-charge-congruence.md) |
| 荷三秩二瞬子能产生常规范能量密度吗？ | 平坦四环面上的常正能量密度迫使自对偶 $SU(2)$ 曲率协变平行并分裂为两条对偶线，拓扑荷必为偶数。故荷三构造无法满足普通八维纯规范引力方程所需的常密度条件，原标记度量上任意非零荷均被排除。 | [最大值原理、荷奇偶性与引力方程](replay/ch39-constant-density-su2-instanton-rigidity.md) |
| 单个实标量改变规范动能，能使该平坦四环面支持正外部曲率吗？ | 对指定的指数耦合或在标量值域上严格单调的光滑正规范动能，八维方程迫使翘曲和标量都为常数，外部截面曲率仍为负。荷三秩二场的常密度障碍继续适用。 | [标量方程、平坦四环面刚性及共形范围](replay/ch39-dilaton-selfdual-native-flat-gravity.md) |
| 三个不同的五循环字符能否禁止六维质子算符？ | 每种多重态各有三个不同字符时，$duq\ell$ 有 14 至 19 个允许的有序味组合。首代质子的具体介子与轻子通道还受赋值和混合限制。允许的算符及其系数、寿命需要分别确定。 | [全味计数与首代通道条件](replay/ch39-cyclic-three-characters-proton-operators.md) |
| 十九点壳旋转与共同磁平移能否同时消去六维重子算符？ | 原双钟和乐排除全味联络的三阶空间提升。连续正则磁平移留下 19 个 QQQL 方向，并迫使单 Higgs 的通常 CKM 为带相位的置换。抽象联合提升的全禁分支需要额外的标量轻子角色及相应反常条件。 | [固定和乐、精确字符及反常复算](replay/ch39-shell-magnetic-c3-proton.md) |
| 光滑固有时阈值能否用高重数闭合？ | 轻伙伴劈裂至多 130 GeV 且额外标量曝光量至多 80 时，原能窗内的正交点要求有限四维谱有超过 $\exp(10^{18})$ 个带荷 Dirac 多重态。若全部配对质量低于交汇能量的 $10^9$ 倍，任意有限重数均受排除。 | [固有时配对、指数尾和绝对归一化](replay/ch39-proper-time-high-window-arbitrary-multiplicity.md) |
| 万亿条短线给出的高能尖阈值交点能延拓多远？ | 在原高能窗、轻体希格斯和固定输入盒中，任意有限短线数的正交点上方，弱支一圈逆耦合在不足 1,508 GeV 内到零，交点高侧重数加权圈参数超过 $3.31\times10^9$。若保留至多四份指定的 Wilson 零标量，统一距离界为 4,008 GeV。物理高圈行为仍需单独求解。 | [活跃谱、弱支斜率与原窗上的距离界](replay/ch39-all-crossings-weak-landau-distance.md) |
| 把破缺的统一规范玻色子及彩色 Higgs 放回塔中能弥合差值吗？ | 在另选的体 $SU(5)$ 规范群、三代轻谱、一份基本标量和固定匹配下，当 $h\le130$ GeV、$M\ge\mu/16$ 时，原高能窗的一圈逆耦合极差大于 3.48。两种阈值处方均有此界。其他非普适物质谱需另行计入。 | [Wilson 破缺的规范塔、色三重态及交换条件](replay/ch39-wilson-broken-gut-gauge-higgs-threshold.md) |
| 原生物质能否组成一份统一规范群的十维与反五维表示？ | 当味联络与统一规范群对易时，原秩五分裂背景的味基本与对偶不等价。首零点的秩二丛有平行交错式，可以识别这两种味表示。指定的最小八维手征场表仍有局部规范反常，破缺矢量也允许单重子数变化。 | [分裂背景的曲率检验、秩二提升与反常](replay/ch39-native-su5-gut-extension-test.md) |
| 积分动能很小的希格斯剖面必然给出相近的三代质量吗？ | 在光滑自对偶联络族中，指定的非均匀标量可以避开一个集中的费米子零模。其积分动能趋零、额外夸克仍重，两支树级奇异值均可趋于 $(0,1,1)$。这里的剖面由外部指定。 | [截断剖面、算子压缩及标尺](replay/ch39-localized-higgs-profile-hierarchy-spectral-gap.md) |
| 稳定自对偶块在哪些能量能与轻标量相容？ | 给荷三块添平坦线、取绕数 32 并逐零点选足够大的标尺，可得约 $1.2231\times10^{10}$ GeV 的尖阈值交点和约 97.49 GeV 的几何质量。另在秩五块加四条平坦线的尖阈值模型，轻几何质量和指定 KK 标尺窗排除原高能窗的正交点。分裂短磁线模型在 $M\ge10\mu$ 的原生和乐下另有超过 $2.49149\times10^{12}$ 条短线的必要条件。 | [低能交点与正谱隙所需标尺](replay/ch39-self-dual-flat-flavor-bulk-higgs-crossing.md) · [高能热核计数和弱支正性](replay/ch39-self-dual-full-spectrum-high-window-bound.md) · [短磁线的模三分类与高能重数](replay/ch39-positive-high-window-higgs-multiplicity.md) |
| 自对偶内应力消去后，外部能否平直或加速膨胀？ | 在普通八维 Einstein–Yang–Mills、闭四环面、纯内非零自对偶场和最大对称外时空的假设下，翘曲为常数，内度量平坦，规范能量密度为常正数。外部截面曲率为 $K=-\kappa_8\rho/3<0$。改变标记度量后可构造荷三的分裂反德西特解。 | [场方程、曲率符号与适用范围](replay/ch39-self-dual-torus-warp-einstein-obstruction.md) |
| 荷三四环面加入任意通常标量势后，静态八维 Einstein 补全能否给出正外曲率？ | 加权一形式恒等式排除满足混合零能量条件的正外曲率。平直外部要求常翘曲、平坦内度量与全部混合零向应力为零。首零点固定路径味作用在原平坦度量上还要求补偿应力额外抵消 $5160\pi^2/(g_8^2L^4)$。 | [证明与适用范围](replay/ch39-weighted-hodge-torus-nec.md) · [精确复算](replay/ch39-weighted-hodge-torus-nec.py) |
| 固定荷三四环面改用 Lovelock 引力能否健康地实现正外曲率？ | 正曲率背景仅在负 Gauss–Bonnet 系数和规定裸项下存在。四维引力子的动能为正，内剪切及横向度规矢量的动能均为负。三阶 Lovelock 项不能改变零模动能。 | [书面推导](replay/ch39-flat-t4-lovelock-ghost.md) · [精确复算](replay/ch39-flat-t4-lovelock-ghost.py) |
| 圆四球面上的秩五净指标三能否与正外曲率、正径向质量平方共存？ | 17 种齐性表示中，净指标 +3 唯一对应四正一负零模。在 9 < Λ₈α < 81/8 内存在正外曲率及正径向质量平方，但完整 SU(5) 联络有八个实扰动，质量平方均为 −3/r²。 | [分类、场方程与不稳定模](replay/ch39-round-s4-su5-comparator.md) · [精确复算](replay/ch39-round-s4-su5-comparator.py) |
| 固定通量四环面的均匀半径能维持多久的近真空加速？ | 平直且仅含呼吸模的四维 Einstein 膨胀中，含逆坡起步的 -1 至 -0.9 区间至多 0.350089 或 0.163997 个 e-fold，分别对应正与非正八维宇宙常数。正体积项的晚时吸引支趋于 w=-5/9。原五步度量有标准迹 SU(5) 的零内应力荷三见证。 | [时长锐界、逐点八维方程与复算](replay/ch39-radion-rolling-bounds.md) |
| 原秩五费米对数能否稳定带固定通量的正能半径？ | 驻点曲率由费米对数、正通量和真空能的精确恒等式决定。带权原味作用要求单位荷 Cartan 耦合平方大于 4.91 万，超出弱耦合。独立匹配参数的截断仍容许径向极小。 | [充要条件与复算](replay/ch39-one-loop-radial-curvature.md) |
| 原秩五三代的味耦合与 SM 交汇相差多少才允许正能径向稳定？ | 在完整 Cartan 动能上对三代零模电荷取逆型，有效权重为 347/12。费米对数补偿经典磁能要求该树级耦合平方超过 141096.56，至少为原 SM 交汇值的 433966 倍。原 SM 阈值计算用独立输入。 | [归一化、范围与有理复算](replay/ch39-rank-five-radion-crossing-normalization.md) |
| 任意对偶性的纯内规范曲率能否在闭四环面上支持平直或正外部 Einstein 曲率？ | 任意光滑内度规下，普通杨–米尔斯及原十条固定标记路径的秩五 Wilson 动能均要求 $\Lambda_8<0$ 且外部 Einstein 系数严格为负。荷三给出 Einstein 框架的曲率下界。 | [共形标量曲率证明、实际零点应用及精确复算](replay/ch39-torus-warp-yang-mills-traces.md) |
| 两枚预先指定的零点能共用一组整数绕数吗？ | 针对第 99596 和第 4194321 枚共同选取整数绕数后，固定同一标尺及能量，有限固有时三线极差均约为 $2.623\times10^{-28}$。在认证的尺度盒内，两枚实现严格相交所需的标尺仍有正差。 | [双零点合拟与严格标尺差](replay/ch39-two-fixed-zeros-common-winding-resonance.md) |
| 只读本点曲率的共形味作用能支持原五步环面的 \(003\) 通量吗？ | 系数 \(3362/155\) 的谱修正给出零应力与七权 \((3,0)\)，真空只有 \(C^{1,1}\)。兼具二次齐次与真空 \(C^2\) 时只剩迹 Yang–Mills 与拓扑项，公开七权前提下排除原度量解。引入固定尺度可保留同一通量与正规真空。 | [局域作用量、真空分类与精确复算](replay/ch39-local-conformal-flavor-action-vacuum.md) |
| 原十三塔联络能在三支规范耦合相等处同时读到单位荷净指数 $+3$ 吗？ | 原绕数 $h=1$ 和原参数闭窗内，任意目标、参考双角以及任意反馈强度 $0\le t\le1$ 都无法使两条件同时成立。覆盖包括整环面的共边及角点。 | [连续反馈下的全域排除](replay/ch39-native933-continuous-feedback.md) |
| 若以平滑计数的中点代替实际零点，三支规范还会相交吗？ | 固定第 35 枚参考塔，第 36 枚的交点能标下降 12.92%，第 8359、9931 枚在原高能参数窗内均失去交点。单独平滑参考塔时三者仍各有一个交点。 由不超过 4096 的整数及其素数相位独立认证四个实际高度后，三个目标的唯一根均得重放。 在一千个新编号中，一次有限主和修正使 930 枚高度更准。将修正高度逐枚送入固定物质模型，在 10001–11000 命中 5/6、误报 1，在事先登记的 11001–12000 命中 10/10、误报 0；后一段只用平滑高度则漏 2 枚、误报 2 枚。第 12001–13000 枚全由有限素数相位及端点零点计数认证高度，8 枚有根，992 枚全窗无根。 | [十二组对照与区间分类](replay/零点相对平滑计数的偏移如何改变规范交点.md) |
| 在全部十九点完整整数壳中，素数幂频带能反推出哪三条弦？ | 27 进入第一轴第八带和第二轴第七带后仅余两个候选；第二轴第六带不含 16 唯一选出半径平方 867 和平方弦长 244、724、804，允许整体二倍伸缩。若只保留对角点并让整壳点数变化，最小实现是 19 点，下一实现为 25 点。 | [全整数壳分类与三条记录](replay/用二十七和十六的通带记录识别十九点整数壳与三条弦.md) |
| 哪些完整的素数幂拍频足够在全角环面判定三支交点？ | 一组整数谐波能全域判定，当且仅当其指数行生成整个双钟整数格。27 与 41 的跨轴读数构成一组基。有共同参考时两路各自的干涉强度加两路相干强度也足够，三者任去其一均有反例。秩不足及包括任意奇素数因子的真子格分别有相同读数、不同根数的见证。 | [全相位判定的充要条件](replay/判定全相位环面的规范交点恰需生成整个双钟字符格.md) · [三项相干强度](replay/素数拍频的三个相干强度能判定规范交点.md) |
| 两只壳钟可否压成一个线性角度读数，再判断有没有交点？ | 对任意整数 $a,b$，同一个 $U^aV^b$ 均可对应有根及无根的输入。固定闭窗下，均匀角面积上的等代价最优规则恒报无根，错误率恰为有根面积。正判精度至多 $3/8$，且正判概率每增一份，错误率至少比恒报无根多 $1/4$ 份。 | [有根内盒、64 格无根边界和等读数反例](replay/单一壳钟谐波无法判定整个角环面的高能交点.md) · [闭盒覆盖、Bayes 风险与整数复算](replay/ch39-single-clock-gauge-bayes.md) |
| 物质模型只收到有限的整数相位读数时，能否判断交点？ | 第 12001–13000 枚的参考塔和目标塔各只传两个 24 位格号。允许两座塔在各自格内独立变动，全部一千例的整窗根数都与完整高度判定相同。 | [整数格号与全格证明](replay/每个壳角只传二十四位能否判定三支规范交点.md) |
| 原联络直接给出的电流曲率能补足物质源强吗？ | 沿两条实际壳角的共同高度方向取零频复玻色自由能的二阶变分，五种荷共用非负权时，十一处最优最坏平方谱力误差在参考归一时约 31.556%，允许共同定标时约 18.790%。按表示维数共用任意正质量谱时，两处误差至少一处超过 33/433。各荷独立取正质量谱时，自由定标的十一处最优误差仍在 1.690905%–1.691209%。 | [高斯作用、接触项与连通电流](replay/原十九站高斯物质沿实际双钟的电流曲率与平方谱力.md) · [正质量半轴上的界](replay/原十九站电流曲率的共同质量与正质量谱.md) · [独立质量谱](replay/五种荷各自取正质量谱时十一处平方谱力的逼近限度.md) |
| 高能交点允许两只钟角各自波动多少？ | 第 10594 枚周围两角各自 ±0.008 弧度时全盒有唯一根，第 10593 枚周围各自 ±0.001 弧度时全盒无根。 | [二维相位盒及相反根数的见证](replay/相邻两枚实际零点周围的双钟角与全高能窗根数.md) |
| 舍去底素数小于 47 的原子，两只壳钟还能从带内复读数恢复吗？ | 允许各底素数自选固定相位原点时，素数及其幂最低需 21 阶谐波，只用普通素数最低需 25 阶。每个见证通带取 4096 个均匀延迟，复系数分离的误差放大有显式上界。 | [整数反演与有限采样界](replay/舍去小底素数后双钟反演的最小谐波阶.md) |
| RH 显式公式中的素数幂能补足规范交点的源强吗？ | 固定原壳平滑窗，第 6447 枚在九阶的可达倍率受第九带的 25 决定，第 7975 枚的十三阶需要 101、103 所在频带。选一个共同非负平滑读数补足十一处平方谱力，最低阶为 27，系数由这十一处拟合。 固定后在两个新交点的速度比分别从 0.92147、0.91970 提升至 0.96988、0.93937。 用 27 与 41 的共同拍频可无拟合恢复原双钟并重放规范根。 用高度 22000 以下的 25074 枚正零点及负向镜像可把相位误差传入两处两圈规范交点。只测两轴前九带的功率并作非负延迟叠加，十一处的最优最坏平方谱力误差约 8.983%。 允许同一个素数幂在两轴作正二次相干读数，最优误差约为 1.869%。 | [素数侧、零点侧与留出设计](replay/黎曼显式公式中的素数幂与十一处规范交点.md) |
| 九个素数幂振幅能按壳的坐标三循环进入九个轻态吗？ | 模 13 的一个三次特征把九个通道分成三组三个，同时保留 27、41 的干涉，13 是满足条件的最小模数。接入固定参考壳后，第 5457、6447、7975 枚各自精确实现所需源强倍率都至少需要两次零动量传播，允许每个目标分别选择扇区内接线。 若逐个接入原站点三循环轨道，三个目标分别恰需 6、4、6 次。 用壳坐标有限 Fourier 变换直接固定接线，任意非负非增静态谱权在三处均不足。 允许相同旋转特征的不同素数幂相干后，5457 处的最少相干份额约为 26.385%，放开谱权单调性降至 12.186%。 同一观测高度平滑使三处逐点都可达，十一处共用非增谱权的最优最坏误差约 9.01%，允许三个扇区的任何正二次响应后为 2.5756% 至 2.5778%。 原九站的旋转不变局域密度四次势经共同时间窗平滑，六种接线中的最优最坏误差约 9.659%。 可调的同特征双乘积干涉能用正权同时拟合十一处，但新一千枚中预定五个样本仅 9931 有高能根，冻结修正使速度比由 0.92416 降至 0.8915。 高度 26000 以下的 30324 枚正零点及镜像独立重放了这处的九个算术相位、源强倍率与规范根。 | [分扇区与参考壳传播](replay/黎曼显式公式中的素数幂与十一处规范交点.md#坐标三循环如何约束算术接线) |
| 对每个素数的相位原点独立平移保持不变时，九个振幅需要相乘几次才能拟合十一处源强？ | 同素数积块内允许任意正二次响应，振幅最低七次，强度总次数十四。六次有正的统一误差下界，七次有正权达到。 | [所有等积块的区间证书与三个样本外倍率](replay/等素数积正源精确匹配十一处的最小次数.md) |
| 九站之间的正密度耦合能给出十一处相同的源规则吗？ | 在固定模 13 接线与共同窗下，允许所有 45 个站对，最优的坐标配对仍有约 7.096% 的最坏误差。要低于 8%，平方弦长至少须达到 724。 | [十五个站对轨道与各作用距离的证书](replay/九个原站的站间密度作用与所需弦长.md) |
| 三个内站的静态作用能选出物质质量吗？ | 三个循环模式的响应确定全部十二张对称网格的谱。完整连续弧图的低九层质量比小于 3.803，重轻比大于 128。第 36–43 枚各自的窄窗纯规范两圈匹配恰好选出总共十三座连续弧谱塔。参考谱与当前谱的十四种分配各有唯一解；要求八枚共用参数时，只有全部使用第 35 枚参考谱的分配可行。使用跨高度固定的归一正探针，三个实际高度排除共同非负系数多项式直接给质量，六个实际高度也排除直接给质量平方。两项均覆盖非递减且双对数凸的共同正函数。 | [三站有效作用、反演与质量差的界](replay/三个内站的有效作用与两圈质量分裂.md) |
| 哪些静态壳读数足以选定两只钟？ | 行列式和九个同站响应全等时，两圈能标仍可相差超过 21819 GeV。行列式、三个同站代表和六对固定站间强度在整个相位环面唯一确定输入。同一输入上的十一个加源与关源比值足够。若源强只有倍数已知，十四个比值足以同时标定共同源强和两钟。只读第零与第一站的两个同站响应、彼此的传输强度和行列式，仍有能标相差超过 125831 GeV 的反例。 | [逆像、两圈反例与全环面反演](replay/九站行列式等值面的两圈能标与局域反演.md) |
| 让五种物质各自读取其超荷的圆弧输运，还能同时匹配三支规范耦合吗？ | 保留一座参考塔、十二座当前塔和原质量分裂。第 37–42 枚各有一个窄窗两圈交点，第 36、43 枚在整窗排除。在指定质量参数段和 10¹⁵ 至 10¹⁶ GeV 的整个数量级，第 36–67 枚中只有第 36 枚有解，约为 2.73 × 10¹⁵ GeV；后二十四枚事先固定。加入标准模型轻汤川反馈，第 36 枚仍有解，其余三十一枚整窗排除。更远的十枚近相位候选又有四枚通过纯规范检验。 | [逐表示的弧谱、匹配与同站色交换](replay/关闭右下型标量时弧上动能的比较.md#直接用各表示自身的荷谱驱动规范流) |
| 规范匹配选出的质量参数会在开启模的高斯作用中自行稳定吗？ | 五个高能正例中，第 236、1138、1649 枚在全部非负欧氏动量下均无驻点。第 36 与 1342 枚各可得到局部极小，但所需动量区间分离。保留全部弧内振型、按第 35 枚背景取相对作用后，五枚在匹配尺度以下的正欧氏动量都无驻点。即使允许任取共用的正动量权重，三次及以下的裸势仍无法同时稳定这五处。反求一个有下界的四次势和两点正权重，即可使五处都成为各自的严格局部极小。 | [有限开放谱与完整相对作用](replay/关闭右下型标量时弧上动能的比较.md#完整连续弧相对参考背景的动量作用) |
| 偶超荷物质的全部弧传播能选出高能交点吗？ | 第 36 枚相位的四种符号选择给完全相同的三种偶荷作用。两种有高能解，两种无解。原壳一个三步荷一闭路区分这两类，第二个闭路再区分两个解的尺度。 | [同一偶荷谱的四个相位与最短闭路](replay/ch39-even-charge-lifts.py) |
| 原弧上共用时间动能时，能同时关闭右下型标量并保留四种活跃九层吗？ | 在完整连续弧上，任意共享单弧正动能都使活跃表示的第四质量超过 15.999M。十二张有限网格上即使放开全部跨站耦合，右上型仍须在同一钟链块内具有超过右下型 51.65 倍的动能倍率。 | [连续弧与有限块的动能比较](replay/关闭右下型标量时弧上动能的比较.md) |
| 贝伦德球壳的极小圆弧能否消去实一次质量因子的归一奇点？ | 十九站壳上三条最短弧有同一代数相位，可构成处处有限的复二次分裂。指定的单弧插值中，恰有弦平方 12、32 两种能在八枚正零点全程维持重标量关闭。实系数共同因子的最低次数为三。 | [圆弧、表示插值与实际谱检验](replay/原壳质量几何均值下的三支尖阈值统一.md#用贝伦德球壳的最短圆弧消去质量奇点) |
| 实一次质量规律能否连续连接低能交点？ | 在指定窗口内，第36–43枚、每个网格端的纯规范两圈交点各自唯一。第38、40、41枚的归一因子为负，另外五枚为正，连接异号解需经过有限质量归一的奇点。 | [八个高度的唯一性与符号](replay/原壳质量几何均值下的三支尖阈值统一.md#八个零点上的交点唯一性与实质量因子的奇点) |
| 怎样检验交点处尚未开启的右下型色标量？ | 固定第36枚的壳谱、外站和其余物质时，一个欧氏色读数 R 唯一确定其共同质量倍率。原低能分支及质量继续增大的变形满足 $7.5760R<Q^2C_v<7.5783R$。 | [有限动量读数与树交换](replay/同一九站矩阵的规范交点与色标量质子约束.md#一个欧氏色读数恢复闭合标量的质量) |
| 相同实一次质量因子下，完整标量的两圈交点是否存在？ | 第 36 枚、32 个网格配对的每一端各有一解。右下型标量全部高于交点，其余四种各开九层，匹配尺度介于 3.14 × 10¹³ 与 3.36 × 10¹³ GeV，共同逆耦合在 4.59 与 4.75 之间。同窗共参时，第 36、41 枚的超弱差相差大于 0.0035。 | [参数矩形上的存在证书](replay/原壳质量几何均值下的三支尖阈值统一.md#右下型标量全部高于匹配点时的两圈交点) |
| 放开整体标尺得到的实一次交点能否经受两圈规范运行？ | 第 36–43 枚实际零点的全部 32 个网格配对在原交点均有超荷与弱支逆耦合差大于 1.36。能标在半倍至双倍、分裂参数在 [−0.52,−0.34] 时，任一共同值的最大误差仍大于 0.034。新物质的 Yukawa 取零。 | [全重物质的两圈区间检验](replay/原壳质量几何均值下的三支尖阈值统一.md#实一次交点的两圈检验) |
| 同一个 Higgs–汤川顶角能把五个零点频窗的读数同时交给几个夸克味？ | 三类原生弧等权、等强双点、右手几何在味空间取单位阵时，用一个共同归一至多有一个夸克本征通道能各自命中五窗。允许任意右手正定味留数时，让上下两个弱方向共享一个满秩极点留数所需的最小最坏条件数在 1 TeV 中心为 7661.1671。 | [五种截止的权重范围与夸克味限制](replay/同一希格斯汤川顶角在五个零点窗最多容纳一个夸克味通道.md) · [CKM、共同极点留数与全谱归一化](replay/希格斯双态上下两支共有一个极点留数的最小味条件数.md) · [只读并谱时两个不同味足以覆盖五窗，全部内频可低于 300](replay/低内频时两个夸克味的并谱即可覆盖五个相邻零点窗.md) · [固定一个外站，用两种带电弱流标记区分五个指定的粲顶共振](replay/同一外站的两种带电弱流标记可分辨五窗中的粲顶共振.md) · [冻结粲顶负载后 1024 个留出零点命中 65、中点 54，高频渐近覆盖率 1%](replay/粲顶两味五窗标定的后续一千零二十四枚零点检验.md) · [同一负载引起的欧氏 Wilson 相位二阶变化与全频积分界](replay/冻结五窗物质负载的欧氏弧相位曲率上界.md) · [全部低内频粲顶五窗解都强制相同味序列、百万级结点弹簧及欧氏相位曲率上界](replay/全部低内频粲顶五窗解的统一结点刚度与规范相位响应.md) · [六味任意选峰仍须百万级弹簧，任意增益下的欧氏物质曲率上界](replay/六味并谱任意换味时五窗所需的百万级结点刚度.md) |
| 五个零点窗中的精确峰位和全部外端口留数能唯一决定电磁跑动吗？ | 在相同十二个正整数内频上，两套正概率谱有相同的五组峰位和留数。在下一枚零点处的无量纲实频读数仅差约 $2.44\times10^{-80}$，虚频 3 的读数相差 0.58447，两指定尺度间的电磁逆耦合变化相差 0.00769 至 0.00776。 | [有限逆问题、精确辨识与电磁二点函数](replay/五个共振的峰位和外端口留数全相同仍容许不同的电磁跑动.md) |
| 十九站的费米物质响应能自身提供五窗构造所需的粲顶共同增益与内谱吗？ | 用三射线删行的同站 Higgs 顶角，在六枚实际零点的中心、1 TeV 汤川中心值下，全部非零共同复轮廓的顶／粲归一增益比小于 0.963，归一逆频平方矩之比小于 0.950。 | [费米配分函数的二阶响应与全轮廓证书](replay/十九站手征物质对任意共同复希格斯轮廓的粲顶响应界.md) · [两味各自任选十六站复轮廓、零点闭窗与汤川误差盒后，仍有频带只在粲味可见](replay/同站希格斯响应在两味独立选取全部复轮廓后仍有频带分离.md) |
| 五个零点窗允许的夸克共振塔能补多少逆耦合残差？ | 在同一质量与弹簧、保留解耦振子的参考谱下，用标准表示的一圈相对阈值。允许六味任意供峰、全部重新标定及任意有限归一内谱（内频至多 300），两减法尺度间的残差改变量小于 2.535，书中 3.66403 缺口至少余 1.129。限定粲、顶供峰时小于 0.01408，冻结原单位内频参数后小于 0.001003。 | [任意重新标定的全族证明](replay/五窗全六味与任意有限低内谱的三线阈值上界.md) · [任意有限批频率的乘积界及纯有理数值证书](replay/有限条谱线的乘积界与三线缺口的有理证书.md) · [冻结参数的全谱对数抵消与阈值](replay/冻结夸克负载的全谱对数抵消与三线一圈阈值上界.md) |
| 实际带电一圈极化能闭合五窗夸克塔的三线缺口吗？ | 把整座塔作为额外物质时，任意幺正跨谱带电流都使缺口增大。若减去保留全部解耦振子、带电流保持参考质量的共同基准，允许六味任意供峰及全部重新标定，三线组合最多下降 3.56705，至少余 0.09698。只许粲顶供峰时至少余 3.65993。 | [加入整塔时的符号](replay/六味共用内谱时额外夸克塔的带电一圈极化使三线缺口增大.md) · [减去参考塔后的两传播子全族界](replay/五个零点窗的全部夸克负载在减去参考塔后仍有带电一圈缺口.md) · [加入右手流时所需的强度与双重态方向数](replay/右手带电流改写三线残差所需的轨道强度与秩.md) |
| 固定六味质量谱与三代 CKM 强度后，带电横向极化由它们唯一决定吗？ | 在固定的单 Higgs 左手弱流中，每味选两条结点根，同序与反序配对保持每个轨道的分味强度。在减法尺度 $\Lambda/2$ 与 $2\Lambda$ 间，两方案三线组合相差 0.06245633044 至 0.06245633074，对任一三阶幺正 CKM 都成立。 | [两传播子、Ward 接触项与六味归一的区间复算](replay/固定三代CKM强度后六味跨谱带电阈值的配对区间.md) |
| 原三射线手征重谱能靠任意调整电导与相位实现高能交汇吗？ | 对全部共同非负电导及任意物质相位，强耦合至少 0.1171 时交汇能标低于 $4.804\times10^{12}$ GeV。若能标至少 $10^{13}$ GeV，则强耦合低于 0.089552。固定几何刚度的一圈模型因而排除书中双窗。允许分表示电导后，正系数的三个物质塔中至少一条边须弱于同边中性电导的 68.5%。 | [全电导、全相位排除与独立复算](replay/任意共同电导下三射线手征重谱不能同时进入双窗.md) · [站点测度和 109 站门槛](replay/站点测度与更大球壳逃离双窗排除的必要条件.md) · [按各壳弧长排除参数至 225 的 79 个扩壳候选](replay/按各壳自身弧长排除七十九个扩壳候选.md) · [任意无源内部网络静态消元后仍受十九端点上界](replay/无源内部网络的静态舒尔消元仍排除十九端点双窗.md) |
| 继续增加站点能否恢复单位电导壳的交汇？ | 在含对角极点的非负八分体、原夹角截止和各壳自身角尺度下，所有至少 327 站的壳都需要某条电导超过 3.7974166。对完整整数壳，任取三个不同费米边界站和单个 Higgs 边界站，若保留边的最大正电导与最小正电导之比至多为 41/40，则所有整体倍率都排除双窗。 | [任意边界、所有整数壳与全倍率](replay/完整整数壳的全倍率排除允许任意边界站.md) · [Voronoi 公共边定电导](replay/球面Voronoi几何电导在所有整数壳上排除双窗.md) · [同时用单元面积定站点动能，原倍率仍排除全部整数壳](replay/按球面胞面积归一的几何电导仍排除所有整数壳.md) · [逐模余量、电导密度与球面装填](replay/扩壳双窗所需的电导密度与球面装填界.md) · [所有正整数参数的完整壳在电导 1/4 至 3.7974166 间均排除双窗](replay/所有对角整数壳的中等电导双窗排除.md) |
| 原十九站的 Voronoi 几何电导保留了实际零点的哪种相位读数？ | 正电导的 42 条边均在两组钟边以外，纯几何图对全部高度给出同一重谱。单独重接任一原钟边后，荷一矩形质量块的二阶平方奇异谱矩已随钟相位变化；两种固定单边实验均严格分辨第 11430 至 11432 枚实际零点。允许逐边按目标配重的局部路径混合后，覆盖任意两钟的最短共同步数是 30，第 19 枚实际零点已需要 30 步。 | [全高度交汇读数与重接后的零点谱矩](replay/十九站几何电导消去零点钟与重接单边后的首个谱矩.md) · [路径权尊重坐标置换时，预先固定一套规则的最优最坏误差为 55°](replay/坐标置换对称的局部路径权重建两钟的锐误差.md) · [保留完整复振幅时的全零点密度与百万步的八个具体排除](replay/保留完整振幅时局部路径在实际零点上的排除.md) |
| 若允许把零点钟写回局部图，完整长边输运至少需要几个时变短边？ | 使用固定三步路径，三条极点辐边携带同一相位比即可恢复十二条长边和所有整数荷。至多两条时变边只容许阶为 1、2、3 的相对钟比，八个实际零点相对于零高度均排除。 | [几何修正、三条辐边与全部短路分类](replay/三条局部辐边精确传递十二条长边的零点钟.md) · [所有其余二十八种弧钟的连续读出对两条原钟的渐近命中率](replay/其余二十八种弧钟不能连续预测两条原零点钟.md) · [短边实长度与未取模高度足以重建两钟](replay/四十二条短边长度唯一确定原三维壳的两种钟频.md) |
| 能直接把两种钟频解释为同一标量波的首达时延差吗？ | 在十九站上保留 42 条短边并允许任意补弧，即使共用波速可校准，也必须接齐六个外站到三个内站的十八条直达弧。全部接齐后，单位角速度在每个高度精确给出两钟。 | [全部补边、锐误差与实际零点读数](replay/十九站等速传播产生两钟所需的十八条直达弧.md) · [反向也须取逆时的最佳误差与三个对跖端口](replay/互易首达传播的双向相位与三个对跖端口.md) |
| 正反时延能同时传递原壳的自旋相位并产生零点高度吗？ | 三个对跖端口的反向 Berry 输运留下 10.558548° 的最优静态角误差。沿同一大圆分别走短弧与互补长弧，可对给定高度精确恢复双向单位荷输运；十八条等长环作一次固定酉混合仍不能把前十九枚高度都生成为本征频率。 | [静态六边环、定向传播与频率锐界](replay/对跖返回的自旋环量与定向大圆的本征频率.md) · [中途任意固定酉散射时，全零点最佳覆盖率仍为 min(36ε,1)](replay/中途任意酉散射下定向弧谱对实际零点的覆盖上限.md) · [固定等导纳结点后的小窗系数 16 与三条实际邻号的频差](replay/等导纳结点的十八圈频谱与十六倍小窗律.md) |
| 两条原钟弧能用多短的整数壳步长保持全部相位？ | 归一化平方弦长上限在 $[64800/439,724)$ 内时，最小共同放大倍数恒为 439。原上限 544 下每弧只需一个中继。 | [两弧的精确步长区间与整数枚举](replay/ch39-四元数双时钟与极小圆弧.md#十九点壳的两条钟弧在多大的步长范围内需要-439-倍放大) · [完整图在 37257 倍壳上需 24 个中继，78597 倍首次降至 18 个](replay/ch39-四元数双时钟与极小圆弧.md#完整十九站图上壳半径与中继站数的两种最优取法) · [相邻两个实际零点的四阶谱矩增量差](replay/ch39-四元数双时钟与极小圆弧.md#两个实际零点的四阶谱矩读出两种细分的差别) |
| 贝伦德编码无三项等差，能否据此确定中继站的接线？ | 同一批格点既可按原边细分成 117 条独立闭路，也可按平方弦长截断连接所有点对。后者在两种最优壳上分别给 558 至 600、333 至 534 条独立闭路。 | [无进位证明、最少六个原邻站及全部接线枚举](replay/ch39-四元数双时钟与极小圆弧.md#贝伦德无三项等差性质与中继站的接线) |
| 两条弧在同一壳点相交，就能在那里共用一个场值吗？ | 十九站的 135 弧有十二个有理横交点。在任意非空子集上识别场值，若额外内部作用只接这些共用场值，同频十九站响应必有可辨差异。在单位欧氏频率平方，全部十二处识别会使至少四个正交边界源的响应各增加超过 0.35233，对所有输运相位成立。 | [交点枚举、秩证书与边界响应](replay/ch39-四元数双时钟与极小圆弧.md#有理横交点能否共用弧上的场值) |
| 哪一种壳上作用会迫使两个交叉的弧场值相同？ | 若弧场是同一二维球面场的连续弧迹且壳动能有正权下界，两弧的极限必须一致。平坦联络下维持固定分歧，十二个有理交点每增加一个单位权二分环带，最小能量分别增加分歧平方的 1.78373 或 2.08786 倍。 | [有限环带的锐能量与可衰减权反例](replay/ch39-四元数双时钟与极小圆弧.md#球面动能何时迫使两条相交弧共用场值) · [精确等半径取点的算术障碍与有理二分近似](replay/ch39-四元数双时钟与极小圆弧.md#两条横交弧上的有理点能否离交点一样远) |
| 三代九味的实际端点能否抵消两个壳的规范投影差？ | 使用指定的 1 TeV 九味与 CKM 中心输入，全部 32 对网格在第 36、37 枚零点的端点双差都只有各自抵消所需值的 1.0% 至 1.2%。留出高度计入汤川项后的总投影残差绝对值均大于 $2.16\times10^{-13}$。 | [抵消所需的行列式条件](replay/ch39-四元数双时钟与极小圆弧.md#三代味矩阵抵消规范投影所需的端点差) · [带混合的九味运行与余项证书](replay/ch39-四元数双时钟与极小圆弧.md#用九味与混合中心值运行到两个检验高度) |
| 固定一对网格后，六个有限匹配系数能兼顾七枚相邻零点吗？ | 在九味中心模型中，各对网格独立用第 36 至 41 枚定出六个系数，到第 42 枚全部 32 对都留下绝对值大于 $2.05\times10^{-13}$ 的残差。七枚一同最优拟合，每对的最坏残差仍大于 $1.29\times10^{-14}$。 | [阈值函数与四读数判据](replay/ch39-四元数双时钟与极小圆弧.md#两对网格对共用有限匹配系数的约束) · [七个高度的精确最优误差公式与区间复算](replay/ch39-四元数双时钟与极小圆弧.md#固定一对网格后六个匹配系数能否兼顾七个零点) · [两质量自能图的圈数与密度四次势在极点质量处方下的抵消](replay/ch39-四元数双时钟与极小圆弧.md#两种重质量何时能首次进入同一个规范自能图) · [同站密度势如何改变原质量本征方向](replay/ch39-四元数双时钟与极小圆弧.md#将密度势放回十九站后质量本征方向也会改变) |
| 把有限壳上同站密度势传入九个标量质量后，还能检验剩余差别吗？ | 在固定质量平移为 4 的归一化场模型中，它给出第七个独立响应方向。逐对精确拟合第 36 至 42 枚后，第 43 枚的全部 32 对网格仍给出绝对值大于 $4.34\times10^{-14}$ 的投影残差。 | [低九维谱投影的导数与第八个高度](replay/ch39-四元数双时钟与极小圆弧.md#把同站密度势的质量修正传到九层规范阈值) · [有限正耦合下精确二次核与两个后续高度](replay/ch39-四元数双时钟与极小圆弧.md#积去第二个壳场后用有限耦合重新标定) |
| 两壳在第 35 枚零点标定后，补齐第 36 枚上三支规范的四个阈值读数至少要多少个移动质量块？ | 允许五种原 Dirac 表示、逐块在第 35 枚共锚，在指定质量窗中恰需六块，唯一组成是两个 Q、两个 L、一个 D、一个 E。全部 32 对网格各有正质量解，Q 与 L 的质量允许随网格对改变。 | [投影下界与达到式](replay/两枚实际零点的四个规范阈值读数恰需六个移动质量块.md) · [有理枚举](replay/ch39-six-threshold-count.py) · [64 个区间方程](replay/ch39-six-moving-thresholds.py) · [十二网格内对数阈值变化的秩十一](replay/ch39-grid-log-mass-rank.py) · [同一源端在第 36 至 38 枚全覆盖，第 39 枚大壳全远网格无实根](replay/ch39-common-grid-thresholds.py) · [直接谱乘积的指数分母与平滑残差](replay/ch39-spectral-product-thresholds.py) · [强耦合正性排除任意个窗内 Dirac 块精确匹配九个动量](replay/两枚实际零点的四个规范阈值读数恰需六个移动质量块.md#强耦合保持为正时增加任意多块能否匹配九个动量) |
| 把所有欧氏动量的平滑色响应都匹配后，原尖阈值能否也精确相同？ | 两枚零点全谱唯一确定正逆平方质量上的带号色权。允许连续物质权重时可匹配全平滑剖面，再代回尖阈值，32 对网格的归一化残差全大于 $5.87413\times10^{-14}$。若匹配处也取平滑核，4096 个固定动量已要求至少一端有质量低于 $M/\sqrt{0.695}$ 的带色物质。固定色预算使预定动量序列的某个有限前缀足以区分；精调阈值附近的有限整数块可把连续基准上的全窗误差压至 $1.03\times10^{-142}$ 以下。 | [分布反演、尖阈值残差与有限精度](replay/两枚零点的全动量色响应与尖阈值不能同时匹配.md) · [32 对区间复算](replay/ch39-full-color-profile.py) |
| 十二张网格的完整平滑色响应，需要多少份单位正背景？ | 第 35 枚固定标定时，第 36–51 枚恰需三份固定正背景，允许共同项带号时恰需两份。覆盖完整双钟环面的最少份数在 5 至 227 之间。两条基本三角可以制备共同背景，实际物质端的移动断点与逐模正性另受约束。 | [模型、全部证明与复算入口](replay/完整平滑色响应的最少共同背景谱.md) · [整环面覆盖](replay/ch39-full-phase-color-cover.py) · [壳内局域制备](replay/ch39-fundamental-triangle-color-action.py) · [468 个活动断点](replay/ch39-endpoint-moving-scale-count.py) · [一条量子信道共用整条质量轴](replay/ch39-fixed-quantum-color-channel.py) · [实际两高度的六站信道障碍](replay/ch39-two-height-color-channel-distance.py) · [从反对称满占据态正制备活动端谱](replay/ch39-determinant-state-color-endpoint.py) · [用原壳费米跃迁制备输入态](replay/从原壳费米跃迁制备满占据反对称态.md) · [实际零点上的保对称制备障碍](replay/ch39-shell-hubbard-rotation-crossing.py) · [有限能量箱与二值补偿仪器](replay/ch39-binned-shell-color-preparation.py) · [有限读数对全正动量的误差界](replay/ch39-unbiased-shell-color-readout.py) |
| 原壳输运和局部希格斯能否产生两枚零点的完整平滑色响应？ | 任意边酉输运保留 $[4M,400M]$ 的质量空窗。固定原费米相位时，两个最低质量之间须由较重端补入色权，排除任意半正定质量项及其正混合；平滑色预算下已有 200002 个固定有理动量的有限证书。荷三输运的共同四次势真空还给出低窗与高窗的同塔不相容性。 | [质量空窗、补偿符号与真空条件](replay/原壳质量上的整数色权不能补平两枚零点的规范阈值.md) · [原壳谱](replay/ch39-native-color-masses.py) · [两端最低层与站点源](replay/ch39-local-color-gap-source.py) · [希格斯动能](replay/ch39-gap-higgs-energy.py) · [荷三真空](replay/ch39-charged-higgs-vacuum.py) · [单站混合模的裸质量条件](replay/ch39-mixed-color-gap-source.py) · [九站接触共用裸质量表的确切覆盖数 15575](replay/ch39-bare-mass-cover.py) · [两个质量矩的最少模数、单模重站构造与轻站排除](replay/ch39-whole-tower-trace.py) |
| 一个新增带色模可以匹配多深的整塔质量信息？ | 第 35 枚零点标定后，在第 36 枚保留原塔、每端总色权为一且均分。一个正混合模可在全部 32 对配平质量平方与四次方的矩；加入六次方后每一对都排除单模。两个正模只需其中一个接在同一重站，就能在 32 对上同时配平这三个矩。 | [三矩排除与两模构造](replay/ch39-hybrid-third-moment.py) · [第 36 至 43 枚零点上的平方质量矩变号](replay/ch39-tower-moment-across-zeros.py) · [留出零点上的单源仿射排除与非线性双模两矩检验](replay/ch39-rational-resolvent-moment.py) · [三模规则及独立的四步闭路检验](replay/ch39-three-mass-clock-source.py) · [证明与适用条件](replay/原壳质量上的整数色权不能补平两枚零点的规范阈值.md) |
| 怎样从有限壳的局部钟回路产生较高阶质量矩？ | 保留原塔，给带钟四环与五环配置正定物质块，可以逐高度同时配平质量八次方与十次方相对源端的变化。大壳的 12 条混合五环携带两钟相位差，只用方环会在另一组五枚零点上留下有限残差。 | [闭路构造、五高度检验与假设](replay/四步与五步钟回路的物质质量矩.md) · [复算](replay/ch39-clock-cycle-matter.py) · [五个矩共用一份正谱](replay/ch39-joint-clock-moments.py) |
| 连续调节同站密度耦合，能否同时对齐第 41 与 43 枚零点的九层阈值和？ | 在 $0\le\lambda\le0.01$，32 对网格在每一枚单独都有唯一根，两组根所在区间却互不相交。各对的最优最坏阈值和差均严格大于 $5.97\times10^{-17}$。 | [整个耦合窗的根、最优误差与费米匹配列](replay/ch39-四元数双时钟与极小圆弧.md#一个密度耦合能否同时对齐两枚零点的九层阈值和) · [共同仿射刻度下辨别全部网格的三个读数](replay/ch39-四元数双时钟与极小圆弧.md#耦合刻度的零点和单位未知时怎样辨认网格) · [连续改变耦合时九个阈值的顺序与解析半径](replay/ch39-四元数双时钟与极小圆弧.md#连续改变耦合时九个标量阈值会交换吗) · [完整九味两圈匹配至多留下有限多个候选耦合](replay/ch39-四元数双时钟与极小圆弧.md#六个匹配系数能在一整段耦合上通过留出检验吗) · [两壳取近端时，第43枚出现可拟合耦合而第42枚严格失配](replay/ch39-四元数双时钟与极小圆弧.md#能实际找到一个通过第43枚检验的耦合吗) · [在整个 $0\le\lambda\le0.01$ 上，32 对网格的八行最坏残差均大于 $6.5\times10^{-19}$](replay/ch39-四元数双时钟与极小圆弧.md#整个耦合区间能否通过八个高度) · [同一作用的完整逆协方差产生非对角的二阶修正](replay/ch39-四元数双时钟与极小圆弧.md#把两个场都积分后会产生什么质量修正) · [完整静态二点函数在整段耦合下的矩阵界与九层下降量](replay/ch39-四元数双时钟与极小圆弧.md#完整静态二点函数的有限耦合界) · [第38与43枚的静态阈值修正方向相反，附有限正耦合的余项证书](replay/ch39-四元数双时钟与极小圆弧.md#两枚零点上的相反方向能覆盖多大的正耦合) · [完整静态谱作为阈值时第43枚可通过、第42枚失配](replay/ch39-四元数双时钟与极小圆弧.md#把完整静态谱用作九味阈值后还能通过第43枚吗) · [一个正欧氏动量区分静态质量与单极点](replay/ch39-四元数双时钟与极小圆弧.md#一个正欧氏动量能检验静态质量是否为单极点吗) · [在四维周期格上计算四个非零动量的严格响应](replay/ch39-四元数双时钟与极小圆弧.md#四维周期格的非零动量响应) · [四维任意有限周期格上全部低质量方向的共同动量修正](replay/ch39-四元数双时钟与极小圆弧.md#任意有限周期格上的低能动量修正) · [长波二阶系数与有限体积误差](replay/ch39-四元数双时钟与极小圆弧.md#增大四维周期格时长波系数收敛到哪里) · [连续时间密度作用的精确极点谱权方差](replay/ch39-四元数双时钟与极小圆弧.md#连续时间的密度作用会保留单极点吗) · [最低可见极点的位置、谱权与九个高度的严格排序](replay/ch39-四元数双时钟与极小圆弧.md#九个零点高度的最低可见极点能否分开) · [固定正耦合与任意有限空间体积下的九个极点窗口](replay/ch39-四元数双时钟与极小圆弧.md#固定正耦合时增大空间体积能否保持九高度排序) · [三枚零点排除两座壳的共同最低极点质量倍率](replay/ch39-四元数双时钟与极小圆弧.md#两座壳能共用一个最低极点质量倍率吗) · [开启密度相互作用时最低极点标定差的方向](replay/ch39-四元数双时钟与极小圆弧.md#开启密度相互作用时最低极点是否趋向共同倍率) · [有限正耦合下 57 项靠近、199 项偏离及三高度误差下界](replay/ch39-四元数双时钟与极小圆弧.md#在有限正耦合上多少极点仍比自由情形更接近标定值) · [从同一作用导出空间电流，分开吸收阈值并检验自由极化的电荷配平](replay/ch39-四元数双时钟与极小圆弧.md#从同一密度作用读出空间电流的阈值) · [各边至少 48 点及无限空间格上的两壳极化差下界](replay/ch39-四元数双时钟与极小圆弧.md#增大空间体积以后两场自由极化仍能区分两壳吗) |
| 静态端点输运相同的有限细分能有可区分的首个质量阈值吗？ | 采用原弧长刚度、参考惯性和坐标置换对称的中继选点，第 35、36 个正零点各自把十二种最优网格的最低平方质量全部分开。第 35 个零点的跨壳间距大于 $2.50\times10^{-6}$。 | [有限质量算子与首根证书](replay/ch39-四元数双时钟与极小圆弧.md#用最低平方质量识别两种最优细分) · [两座有限塔全开启时的阈值和之差恒大于 1.7453](replay/ch39-四元数双时钟与极小圆弧.md#整塔同时开启时的规范阈值和) · [共同九层开启区间与非零阈值差](replay/ch39-四元数双时钟与极小圆弧.md#九层开启时的阈值差) · [实际零点标定后的纯规范两圈响应](replay/ch39-四元数双时钟与极小圆弧.md#标定后纯规范两圈项的线性响应) |
| 有限手征壳共振能把三枚相邻零点送进闭环频窗吗？ | 有界光滑的有限被动共振保留背景的渐近零点覆盖率。对十九站平方质量块的统一上界，在放宽内谱的模型中，选一对相距最远的外站，在所接六圈共用同一强度 91.18210003，可同时命中三个半宽 0.005 的窗口并达到共同最小范数。 | [高频比较与单窗门槛](replay/有限壳被动共振的零点覆盖与单窗最小耦合.md) · [三窗共同最优、十五对外站与留出编号](replay/一对最远外站的公共共振同时达到三窗锐门槛.md) · [物质只接触结点场值时，两枚实际零点的整窗排除与全域比例](replay/只耦合站点场值的共振排除两枚零点及全域比例.md) · [接触支路差分的最小比例](replay/共振进入中央零点窗所需的支路差分锐比例.md) · [实际共振模态的结点场值须有多大跳跃](replay/两个实际零点窗要求模态在结点产生可见的场值跳跃.md) · [改用保能振子并要求场值严格连续，五窗全中所需的带内极点数恰为一](replay/结点场值严格连续时五窗全中所需的带内被动极点数.md) · [内部频率来自自由大圆时奇荷整格排除、偶荷恰须两个整数模](replay/大圆Berry频格对连续结点的奇荷排除与两个整数模构造.md) · [保留全部整数模时单点对任意有限截止均排除，最短外内弧上的双点在最小截止达到五窗](replay/完整有限整数频格同时命中五窗所需的最少点接触.md) · [三类原弧等权、双点等强时的全部五种同号截止与反号排除](replay/三类原生弧等权与等强双点负载的全部五窗截止.md) · [全图共用等幅与差分两种响应时三窗锐范数为 286.16628，任意壳内极点和增益均排除两侧相邻窗](replay/两种全图公共端口响应的三窗锐范数与两侧整窗排除.md) · [按站点度数读取支路总和可达四窗，内外站四种独立响应仍最多命中五窗中的四个](replay/内外站分别响应时五个连续零点窗最多命中四个.md) · [五窗全中须有内频高于 11068.1354，共同单极 11087.98 可达，紧邻两窗仍空](replay/五窗命中所需的内部频率下界与一个全图公共单极.md) |
| 用三条辐边恢复长边输运后，换零点能让手征重谱进入规范交汇窗吗？ | 荷一的一个实谱矩确定各荷完整谱，六个按站度定向的三角形之和还可恢复相位方向。固定几何电导、面积测度和原手征边界时，全体零点均给出 $0.10007<\alpha_s(M_Z)<0.10096$，电弱交点在 $3.558$ 至 $3.803$ 乘 $10^{10}$ GeV 之间。 | [谱插值、三角输运及全相位能窗复算](replay/三辐边的完整手征谱与全零点交汇能窗.md) · [相邻读数的全域有限候选性与两组三连窗外反例](replay/相邻零点的三辐边读数能识别多少编号.md) |
| 已知整壳当前弧钟，一个连续规则能以多小的最坏角误差给出下一枚实际零点的相对钟？ | 在全部正零点上，最优最坏角误差为 10.98538569°，固定转过半个首步角达到。若输入只含当前全部手征重谱，预测有向下一钟的最坏角误差为 180°。 | [全编号锐界、首间距证书与连续性条件](replay/从当前壳上弧钟预报下一枚零点的最优角误差.md) |
| 读出所有频率的端点响应，能否确定内部重模对耦合阈值的贡献？ | 一个六环与两个三角形在所有荷、所有频率的端点响应完全相同，四枚实际零点上都给出不同的全场投影。钳住可见端点后，一次内部中性读数即以 $1/90$ 的间隔区分两图。 | [隐藏行列式与端点读数](replay/全频端点读数相同的两种隐藏回路给出不同耦合阈值.md) · [一个有限行列式比确定任意环分拆，固定质量总 Green 迹首次在 60 站重合](replay/一次有限中性行列式比恢复全部隐藏环长.md) |
| 双分拆构造在上型中央与两个邻点之间能否连续维持正交汇？ | 1024 个相接闭区间给出一条四参数连续解支，两引力矩和指定能标上的精确规范交汇全程成立，沿能标运行的逆耦合均大于 1.50866。 | [连续高度的重谱与区间证明](replay/三枚相邻零点之间的连续正交汇解支.md) |
| 只换重谱零点时，能用三种固定变化方向精确读出四个校准坐标吗？ | 在连续五个实际零点上，唯一正交汇参数构成仿射无关的五点。固定方向的线性读出至少需四个方向。最优三维仿射近似的最大坐标误差约为 $2.57\times10^{-9}$。 | [全域唯一根、仿射维数与最佳近似](replay/ch39-five-zero-split-rank.py) |
| 贝伦德壳两种弧相位的一阶谐波能预测相邻重谱的四个交汇坐标吗？ | 用五个连续零点确定全部系数，在两侧留出点的最大坐标误差分别大于 0.00783、0.00616。七点联合重新拟合的最小最大误差也大于 0.00034922。 | [实际零点的外推与最佳一致逼近](replay/ch39-two-arc-phase-holdout.py) |
| 冻结 357 个格点、标尺与交汇能标后，迁到相邻零点要改几个参数？ | 在两份额、两位置的整个单位立方体内，上型中央与左右邻点各有唯一的正交汇解。迁到任一邻点都须改变四个坐标，每项改变量均大于 $4.3\times10^{-7}$。 | [局部存在、全域排除与迁移证书](replay/固定交汇能标下双副本截止的双例外排除.md#冻结格点后四个坐标的全域唯一性) |
| 用同一个相移代替两个零点给出的两钟相移，长边角误差能压到多少？ | 在十九点壳上，平方弦长上限从 372 增至 544 时，最优误差从约 1.46606 降至 0.62834 弧度。改用模型部门荷 −4、2 并保留各自磁背景，两段上的最优误差分别约为 1.37444、0.39646 弧度。 | [全角差公式和两个达到构造](replay/贝伦德十九点壳长边相位误差的两个精确阈值.md) |
| 原壳三个轻态自身的谱作用能否选出夸克零点？ | 同一个有理系数十二次多项式，以六个目标壳能量作校准，在全体实际编号中唯一选出两中央。十一次及以下对任意实系数均排除。把同一校准规则用于上下型各三个相邻编号，九种目标配对都可分别唯一选中。 | [唯一性与有限高度证书](replay/十二次有理谱作用在全体零点中唯一选出两枚夸克编号.md) · [含交叉项且允许并列时只需四次](replay/允许三个轻能量交叉时共同极小的最低总次数.md) · [全域最低次数与连续控制的对照](replay/两个夸克零点共同取得可加谱作用全局最小的最低次数.md) · [平方和的有限适用半径](replay/由三个壳轻态的共同谱作用选择夸克零点.md) |
| 由十九站壳的子图产生十二次作用，能选中原配对吗？ | 63,504 个单一配方即使六根各自扰动 ±0.005，仍被四个竞争编号覆盖。固定十二种配方，只改正有理权重即可在全体编号中分别唯一选出九种邻号配对。独立均匀取子壳时，上型第 24,685 枚击败原目标。 | [原壳子图、根盒排除与正权混合](replay/原壳子图作用的单一配方与正权混合.md) |
| 给定编号后，能否用同一把尺比较其校准所需的轨道身份信息？ | 以必须允许区分轨道的最小混合份额作指标，原配对约 0.01654324%，在两荷各五枚的二十五种配对中唯一最低。预登记后新增的十六组均超过其三倍。两荷共用第 6,636 枚时费用恰为零，且这个编号在各部门的全体零点中唯一取极小。 | [最小概率的原始与对偶证书及留出条件](replay/按轨道身份配重的最小概率与十六组留出检验.md) |
| 同时固定六质量、四项 CKM 窗、复源与标尺，轨道费用能否在全体零点中识别中央？ | 上型第 27,804,036 枚和下型第 964,890 枚的十项最大偏差低于 0.101 个参考半宽，轨道费用低于中央。双钟等分布还给出两荷高度均可任意大的替代。 | [开相位盒与费用的严格余量](replay/冻结夸克十项读出后仍有任意高的低费用编号对.md) |
| 在上下各前后 64 枚零点中，夸克观测能识别哪一对？ | 16,641 个候选里，六个质量加最小混合角已唯一留下中央对。仅给六个完整质量窗时有 97 对，其中 93 对可达六个精确中心。 | [邻域辨识与反例](replay/实际夸克零点对在前后六十四号组合中的唯一性.md) |
| 指定两枚实际零点后，任意共同复源能将夸克十项同时拟合到多准？ | 六质量和三个 CKM 角的最小最大偏差约为各自参考半宽的 5.7434%。此时正 CP 相位也在同一缩窗内。六质量入窗且 CP 相位自由时，如要求壳实源再同时满足两个混合角，三种配对中只有 $\{\theta_{12},\theta_{13}\}$ 可行。[双角配对的全盒判定](replay/六质量条件下壳实源的第二混合角不能与另一个角同窗.md) | [复源全局最优值](replay/两个指定零点上夸克九项与十项的最佳同时拟合精度.md) · [仅用九项允许的完整 CP 相位区间](replay/两个实际零点上六质量三混合角允许的完整CP相位区间.md) · [实源在完整九窗上的排除](replay/六个夸克质量与三个混合角排除任意壳实协方差.md) |
| 两个零点给定后，在壳三循环与极点所定的实标架中，完整夸克十窗需要多少个虚方向？ | 恰为一个。两个按数据选择的实谱方向已可给六质量及两个混合角；若要求全部十项入窗，任意实正协方差均排除。指定虚方向为 $i[H,P]$ 时，恰有四个协方差在固定下型标尺后取得十项全局最优，各自的实部恰需两个实谱方向。 | [全宽区间证明与单虚方向见证](replay/壳三循环与极点所定的全部实源不能同时命中十个夸克观测窗.md) · [四个最优解及最少实谱方向](replay/固定两零点的单交换子壳源达到十项全局最优.md) |
| 在 $L=αP+βH+γH^2$ 的谱上给六个夸克质量选权，至少需要几个算子方向？ | 恰需两个。允许单算子重根内任意复相干仍排除六质量窗；两个独立选择的算子，各取一个正谱函数后相加，可使六项同时入窗。 | [全方向排除与两个方向的构造](replay/三项实壳铅笔满足六质量窗恰需两个谱方向.md) |
| 用壳循环与极点选择源时，六质量能排除哪些规则？ | 两项线性组合的谱源及正混合迹比小于 34，加入有向交换子后仍小于 35。六质量独立参考窗的精确下端约为 75.43570。允许在每个分量独立选择含平方项的算子后，三个单谱线投影已能混合生成任意实正定协方差。 | [谱源排除与六质量构造](replay/六个夸克质量排除全部壳三循环与极点的实厄米铅笔谱源.md) · [正混合的适用范围](replay/哪些正协方差能由壳铅笔的单本征线混合得到.md) · [固定四源的双邻号检验](replay/冻结四个壳源后的实际邻号十项检验.md) |
| 荷五交换中，八站电流何时能相消？ | 在归一外动量移位绝对值至多 0.02 时，前 177 枚中恰有 120、163、177 可逐枚相消。同一对电流至多消去其中一枚。在这三枚上要求两端诱导图能量相等时，全壳传播的实振幅均大于 0.0005，改用诱导图传播则三枚均可相消。 | [有界动量](replay/有界外动量下八站荷五相消的编号与固定电流.md) · [等能量与传播子选择](replay/八站诱导子图的能量约束与传播子选择.md) |
| 第七壳真空目标对已有谱矩见证要求多大改动？ | 在四组已校准见证附近，命中均要求占据总变差大于 0.00633，平方保真度的损失大于 0.000065221776。 | [四组必要下界](replay/第七壳真空命中所需的占据偏移与平方保真度损失.md) |
| 固定十六层重谱、要求总带电与中性质量差为零时，分裂能有多小？ | 抵消中性残差要求至少一层的相对分裂绝对值超过 0.3956。 | [带号残差与区间估计](replay/总带电中性质量差为零时的十六层分裂下界.md) |
| 允许十九站之间任意同谱输运，自第七壳起最多能连续多少壳同时达到引力与弱差目标？ | 恰为六壳。第七至十二壳能同时满足十八式。若七个弱差均至少为 $-0.001$，第十壳的真空项就严格低于 $-10^{-4}$。 | [六壳共同解](replay/跨字符同谱输运在六壳满足十八式.md) · [七壳全族排除](replay/一般同谱输运的七壳真空与弱差误差下界.md) · [七弱差归零所需的八个实际站位](replay/七壳弱差归零所需的最少实际站位.md) · [七个弱差归零所需的站位轨道](replay/七壳零弱差恰须触及六条站位轨道.md) · [封存见证的第十三壳留出](replay/六壳十八式见证的第十三壳读数.md) |
| 从第七壳开始，用同一个站位酉连续消去弱差，何时必须加入第九站？ | 前缀长七至十一时恰需八站；长十二、十三时恰需九站。九站见证在原八站外加入了极点 14，各壳目标共同校准相位。 | [九站十三壳构造](replay/九站共同输运可使十三壳弱差同时归零.md) · [固定整数表的十三壳误差小于 0.00076](replay/一张有理整数表给出十三壳九站弱差见证.md) · [十一壳见证与八站下界](replay/十一壳弱差同时归零仍恰需八个实际站位.md) · [十二壳对所有八站输运的排除](replay/八站共同输运的连续零弱差上限恰为十一壳.md) · [十二壳弱差所要求的极点权降幅](replay/十二壳弱差过门至少移走百分之十八点六九的极点权.md) · [末端口的跨支撑迁移预登记](replay/第三枢轴末端口选站与十一壳迁移预登记.md) · [末端口八站通过迁移检验](replay/末端口八站通过十一壳处方迁移检验.md) |
| 末端口选出的八站能读出五种荷的三个轻态吗？ | 整个双钟相位域、软辐边亏额不超过十的负八次方时，每种荷的三维轻带在八站上的复振幅限制均可逆于其像，最小奇异值超过 0.47828。三个站 $\{0,3,5\}$ 已足以稳定读出轻带。任一三态试探空间的平均能量超额至多 0.01 时，八站限制的最小奇异值超过 0.34897，含八站不可见方向则超额必须大于 0.24。 | [适用谱隙与稳定恢复界](replay/末端口八站在整个双钟相位域读出五荷三维轻带.md) · [三站观测、实际正零点例和条件下密度](replay/三个站位读取五荷轻带的下界与三条原生射线首站的盲点.md) · [五个新零点的逐荷预告与结果](replay/三射线首站五个新零点的逐荷预测结果.md) · [原四站算术源恰须再加一站](replay/原四站算术源的轻态盲点与一个附加站位.md) · [任意共同换基的夸克质量排除](replay/首零点三源的共同换基不能恢复上下夸克质量层级.md) · [任意共同制备背景的全域排除](replay/任意共同制备高度仍排除夸克质量与CKM的两段相邻层级.md) · [独立制备的完整中心解](replay/上下型各用独立制备背景时可达完整夸克中心目标.md) · [任一共同钟的排除与实际零点对](replay/共同724钟的夸克排除与两个实际零点的独立制备.md) · [129×129 个邻号组合中的唯一性](replay/实际夸克零点对在前后六十四号组合中的唯一性.md) · [三源相干与线性组合的谱函数排除](replay/任一单部门的谱函数无法选出实际夸克零点所需的源相关.md) · [二次有理解及必需的交换子](replay/两个夸克实际零点的最低二次Gram多项式.md) · [统一问题十项检验索引](replay/统一问题十项交叉检验.md) · [相对谱与两个混合模长确定 CP 面积](replay/相对奇异谱与两项混合模长辨识夸克CP面积.md) |
| 同一末端口八站怎样约束静态荷五树级交换？ | 无钟、单位边权的静态核上，两个非负归一端点电流的最小交换振幅模为 0.02445238661631…，仅站 9、13 间交换取等。允许相干端点时，相同端点模可给出零或非零。 | [锐界、相对相位与选择定则的适用范围](replay/第三枢轴末端口八站上的质子树级交换.md) |
| 能凭球壳上的一个方向或第五壳单条本征线，事先选出同时消去七壳弱差的最小站集吗？ | 十九站中最少要八站，75,582 个八站集合中恰有 32 个可行。任意非恒定投影、任意锚点平方距离的非恒定加权和，以及实际第五壳的十九条单本征线的站位概率，都选不出其中任何一个，即使阈值处允许并列。 | [支撑分类](replay/七壳弱差归零所需的最少实际站位.md) · [四面体证书与谱权检验](replay/原始端口权对三十二个最小支撑的排序限制.md) · [原生谱线对极点相干的辨识限制](replay/全部原生谱线与两个局部压缩仍留下一项极点相干.md) · [两枚零点五荷全谱的精确秩 121](replay/两枚真实零点的五荷谱线恰可辨识三个字符对角块.md) · [加入末端口后完整算子代数的最小词长 36](replay/一个末端口与一枚零点生成全部十九站矩阵的词长.md) · [11 组严格排序需二次，21 组需三次](replay/七壳最小支撑的多项式排序次数.md) · [32 组原参数的第十四壳留出](replay/七壳校准的三十二个八站见证在第十四壳的读数.md) |
| 七壳弱差解最终只改变八站时，能用多短的边实现？ | 最大平方弦长的最小值为 244。若可借一个最终恢复恒等的中继，降至 216；两个即可达到 152，继续增加中继也不能再降。 | [全部 32 种支撑的分量 Gram 与中继](replay/最小八站支撑上的平方弦长与临时中继.md) |
| 严格保持坐标三循环时，同一个第五壳源输运能否连续六壳匹配牛顿项、真空项和弱差？ | 第七至十二壳的十八个归一化残差中，至少一个绝对值大于 $10^{-6}$。四壳可精确匹配，五壳仍开放，故三项连续匹配的最大壳数为四或五。 | [六壳误差界与适用条件](replay/六壳三式的统一误差下界.md) · [只由球壳几何和零点标量选取输运时的推论](replay/球壳与零点标量的协变选取受六壳误差界约束.md) · [四壳共同解](replay/ch39-four-cyclic-twelve.py) · [五壳所需的谱线换位](replay/五壳共同解要求低能谱线换位.md) · [仅保持七维子空间的六壳必要换线](replay/保持七维子空间的六壳解必须交换两条谱线.md) · [保持七维子空间时，固定补空间谱的逐壳筛选恰余十五种](replay/十二维补空间的逐壳固定谱松弛恰余十五种低线组合.md) · [共用算子后至多十四种](replay/同一个正交补算子排除一组六壳逐壳可达矩.md) |
| 第七壳达到引力双矩的同一复门算子，在第八壳读出什么？ | 在第八壳实际第三枢轴直接读出已共轭一次的原算子，牛顿项在 (−6.379, −6.361)，真空项在 (1.267, 1.273)。 | [第八壳的独立留出](replay/封存的第七壳共同复门在第八壳的引力双矩.md) |
| 在原四轮有序门中重调角度，能保留第七、八壳四式，并加入第九壳的哪一项？ | 两项各自都可精确加入。一组同时命中三壳牛顿项及前两壳真空项，第九壳真空项在 −0.01014 与 −0.01006 之间。另一组命中三壳真空项及前两壳牛顿项，第九壳牛顿项在 0.7960 与 0.7980 之间。 | [两组五式精确根与另项包围](replay/四轮同长共门三壳五式的两组精确校准.md) |
| 同一个十九站算子能同时实现三个壳的两个引力矩吗？ | 在平方弦长 56 以内，共十八条有向边各施一次、同长共门，经三壳目标共同校准后，第七、八、九壳的六个等式有同一精确根。52 是否已足够仍开放。 | [十八条边与六维二阶自映](replay/平方弦长五十六内的同一算子实现三个壳的引力六式.md) · [第十壳的独立留出](replay/三壳引力六式算子的第十壳预登记.md) |
| 三个壳能同时用一个算子读出引力双矩与零弱差吗？ | 允许任意一次酉共轭时，第七、八、九壳各自的第三枢轴同时精确给出牛顿项 1、真空项十的负 122 次方、弱差零。三个壳的第 16 条谱线分别约在 955、896、836 GeV。九个目标共同校准。 | [最近标架的六个引力读数](replay/固定三弱端点的最近标架与六个引力读数.md) · [同一源谱的九个端点](replay/同一荷六源谱算子在三个壳同时实现引力与弱端点.md) · [十二个门的有限有理逼近](replay/十二条短边的九个端点可用有限高斯有理门逼近.md) · [第十壳的三项事前留出](replay/三壳引力与弱差九式算子的第十壳三项结果.md) |
| 若只能在短边上施门，三个壳的弱差能否同时归零？ | 每边可独立选门时，平方弦长上限最小恰为 32。三条最短边即使重复施门也不足，六条不交边各一次即可。若同长共门，六条边仍不足。对平方弦长不超过 52 的十二条边按已公布的四轮次序各施一次，三弱差也不能同时归零。 | [十八种低线组合的排除与六边见证](replay/三壳弱端点同时归零的最小边长上限.md) · [只在四个枢轴站施门时最多连续两壳](replay/仅作用在四个枢轴站的输运最多连续两壳消去弱差.md) · [同长共门的全域排除](replay/六条短边上按长度共门不能实现三壳弱差.md) · [上限 56 的共门布局只容许两种低线组合](replay/三组四站同块酉输运只容许两种低线组合.md) · [同长共门的固定门序锐界 56](replay/同长共门三壳弱差归零的最小平方弦长.md) · [两个弱解盒的引力读取](replay/同长四门三弱根的引力首次比较.md) · [上限 52 的四轮门序排除](replay/四轮同长共门不能同时实现三壳弱端点.md) |
| 原源谱在第九壳实现弱差为零，必须降低哪些截止？ | 第 1、16 条谱线至少一条低于 2241 GeV。加入真空条件后，至少一条低于 1888 GeV。两界均精确到整数 GeV，后一界的见证还精确满足牛顿项。 | [两条谱线的必要条件与整 GeV 锐界](replay/第九壳弱差归零的两条谱线与整GeV界.md) · [单条低线能量与实谱权的整数系数关系](replay/一条低线的截止能量与其算术谱权.md) |
| 同一个站位酉能用多长的耦合同时恢复第七、第八壳各自的牛顿、真空项？ | 每条边仅施一次同长共门时，12、32 各一轮、52 两轮足够。另有 32 匹配边与 52 对称星块的无序构造。最短边 12 已排除。只允许 12 与 32 的一般共门仍开放。 | [每边一次的实际门序与四式根](replay/每条边仅施一次共门时平方弦长五十二足以同时恢复两壳双矩.md) · [12、32 四个无向谱相位的全域排除](replay/平方弦长十二与三十二匹配的四个无向谱相位不能恢复两壳引力四式.md) · [六参数等变门所需的短边混合范围](replay/长度三十二的六参数等变门必须在短边上混合两种交换模.md) · [对称星、四个角与两壳的共同根盒](replay/平方弦长五十二的对称双叶星可在第七与第八壳同时恢复引力双矩.md) · [相同星门在第九壳的两项负读数](replay/第七八壳联合对称星门在第九壳的双矩留出.md)  · [同初态同门序在第九壳可翻转两个引力符号](replay/每边一次的两壳联合算子在第九壳的留出.md) |
| 三条最短边共用同一个复门时，第七、第八壳能同时恢复引力双矩吗？ | 对第五壳原联合认证盒中的每个真根，全部四项的最大绝对残差大于 0.65。只检验第八壳双矩也大于 0.20，只检验两壳的牛顿项则大于 0.40。扩至一般 $U(2)$ 后，第八壳双矩最大绝对残差仍大于 0.01。 | [完整复门球面的区间覆盖](replay/三条最短边共用任意复门都不能同时恢复第七与第八壳引力双矩.md) · [一般二阶酉门的四角全域界](replay/三条最短边共用任意二阶酉门仍不能恢复第八壳引力双矩.md) |
| 每种长度共用一个两站门时，第八壳的引力双矩最少要用到多长的弦？ | 在第五壳联合初态上，最大允许平方弦长的最小值为 32。平方弦长 12 的三条边单独使用时全域排除，再纳入平方弦长 32 的三条边，两个按第八壳目标选定的公共相位即可达标。 | [整数长度与两相位证书](replay/第八壳两项引力矩所需的最小平方弦长.md) |
| 三条几何最短弦上的站位门能否使第五壳完整联合见证在第七壳恢复引力双矩？ | 在实旋转中最少三条。三条边分别旋转可行，任取两条时所有角度均有真空项低于 −0.49。同角旋转的完整周期中至少一项绝对残差大于 0.01022。固定有理弦距门给出牛顿项约 4.1708、真空项约 −1.84767。三条边共用一个复旋转时，可用同一对实参数恢复两个引力目标。按匹配图的对称态与反对称态各选一个相位也可达标，邻接和拉普拉斯各自的一参数演化均被排除。 | [独立角认证与几何固定门](replay/三条最短弦的独立站位旋转能恢复第七壳引力双矩.md) · [单边与双边的全周期排除](replay/恢复第七壳引力双矩恰需三条最短站位边.md) · [共用复旋转的参数盒](replay/三条极小弧共用一个复旋转的第七壳双矩.md) |
| 第五壳同一第四步的完整夸克、五式与全程正动能见证，固定其十九站算子后在另两壳读到什么？ | 第六、第七壳的牛顿项约为 2.28105、5.19899，真空项约为 −1.39847、−3.35093。预登记的 56 万 GeV 色逆耦合均为正，分别约 20.45486、18.34392。欲恢复两项引力目标，同源谱算子须分别改变超过 0.02、0.04（算子范数）。 | [两壳的严格区间与距离下界](replay/第五壳完整联合见证在第六与第七壳的相干留出.md) · [留出协议](replay/第五壳完整联合见证跨壳的留出协议.md) |
| 第五与第七壳的全程正解能把十九个对应层的截止都保持在原值附近吗？ | 至少一个谱层的截止须改变超过 $0.04M_P$。第七壳只用真空条件就足以分离。 | [跨壳迹与热矩的区间界](replay/第五与第七壳的正解必须改变逐层截止.md) · [第六壳保持各层占据数的信道](replay/第五至第七壳的输运必须混合第六壳原生谱层.md) · [恢复引力双矩恰需两次双层旋转的初态](replay/第五壳的一个相干正解在第七壳恰需两次二层旋转恢复引力双矩.md) · [同时恢复弱差的最少旋转数](replay/第五壳相干正解在第七壳同时恢复引力双矩与弱差恰需三次二层旋转.md) |
| 恰用三门达到引力双矩与弱差的这个解，还满足哪些规范条件？ | 匹配点两条其余规范残差均为正，3200 GeV 已失去色和中性正性。从此根到第 2、5、7 层三高的已知全程正解，需要至少 18 个追加二层门，至多 30 个可达。 | [三门根的留出量与追加门数](replay/第七壳三门根的规范与动能及通向五式正解的追加旋转.md) |
| 第七壳有五式与全程正动能的见证吗？ | 实际第三枢轴上，仅第 2、5、7 层取高截止，同一五式精确根使全程色逆耦合大于 2.31401、中性行列式大于 4.71292。预登记的沿程空集预测被推翻。 | [端点、自映与全程界](replay/第七壳第三枢轴的五式解全程保持中性和色动能正定.md) · [最少三层的锐界](replay/第五与第七壳全程正解的最少高截止层数.md) · [两组三高正解的最小输运秩](replay/第五与第七壳两组三高正解之间的最小输运秩.md) |
| 第七壳原生第二枢轴能满足原荷六源谱的端点五式吗？ | 存在同一次酉输运，使三个规范残差、牛顿项和真空项同时匹配，端点色逆耦合在 35.4942 与 35.5373 之间。允许十九个截止同时改动后，每个五式解在三个中间能标中仍至少一处色逆耦合小于 −2.6238。 | [全域排除](replay/第七壳第二枢轴的五式解在三个能标至少一处失去色正性.md) · [五式正例与参数盒](replay/第七壳原生第二枢轴的荷六端点五式正例.md) |
| 在十二个后续目标上，三种规则同时事前登记会得到什么结果？ | 36 个数值区间先公开。沿用源值、单钟、双钟的平均绝对误差分别约为 0.142138、0.350883、0.012186；容差 0.15 下分别命中 9、6、12 个目标。双钟的最大绝对误差不超过 0.0256261。 | [十二对的预测、完整结果与逐项误差](replay/十二对后续零点的三规则共同事前检验.md) |
| 同六个相邻零点目标上，照搬、单钟和双钟各有几项达标？ | 对六个相同目标使用严格 $0.15$ 绝对误差容差，原值照搬、只更新 804、同时更新 724 和 804 的达标数分别是 4/6、4/6、6/6。三种规则的符号命中数分别是 6/6、5/6、6/6。 | [六壳的误差、符号与预测时间](replay/同六个相邻零点目标的三种时钟规则对照.md) |
| 固定起始壳电导和响应，仅更新两种边时钟能否预测后续第二枢轴指标？ | 从第 16、18、20 壳向前一步，三个预登记目标的负号和 0.15 绝对误差标准均命中，最大误差不超过 0.0139745。 | [三个预测和首次完整结果](replay/三个相邻零点对的双时钟首次完整结果.md) · [事前登记](replay/三个相邻零点对的双时钟预测预登记.md) |
| 第十三壳为什么推翻了只更新 804 钟边的符号预测？ | 事后交换第十二、十三壳的两种钟边、响应表和软辐边电导，十六种组合中，指标为负恰在 724 取旧、804 取新时。保留新 804 时，补上新 724 单独即可把指标从 −0.796704 附近翻到 +0.001328 附近。 | [十六种组合与两种钟边的联合效应](replay/第十三壳单804时钟失配的四项交换实验.md) · [冻结响应表的全段误差及端点充分条件](replay/两时钟冻结源响应表的连续高度误差界.md) · [在相同 804 三角相位上完整指标反号](replay/第十三壳804闭路相位相同的两个高度给出相反支撑符号.md) · [原留出记录](replay/三个相邻零点对的804边时钟首次完整结果.md) |
| 第八壳三个有理读数的正、负、正符号能外推到第九壳吗？ | 首次留出为正、负、负，三项命中两项。$t=3/4$ 的第二枢轴支撑指标在 $[-0.9483802,-0.9483798]$，与事前正号预测相反。 | [三个实际读数与失配](replay/第九壳三项勾股读出的首次留出及末项失配.md) · [交换谱权和响应表的四项检验](replay/第八至九壳末项勾股读出失配的谱权与响应交叉检验.md) · [两条闭路通量与真实高度的异号窄窗](replay/第八至九零点间两条Wilson闭路通量与勾股读出翻号.md) |
| 对第八壳同一最短弧物理点，在两种同步参数之间，最远何处还能实现三个规范端点和 56 万 GeV 色值至少为 2？ | 最大可行半角参数在 $[0.736102000001,0.73613585)$。左端有原源谱根盒，右端以源谱允许的最低截止收紧弱差方向，再覆盖右侧全段。 | [实际可行界与支撑临界](replay/第八壳三个规范端点与色逆耦合至少为二的弧参数边界.md) |
| 在三枚原生锚点相接的贝伦德最短弧上移动读出，色动能判据是否稳定？ | 三弧同有 $\kappa=288/289$。同步相干读出时，第二枢轴在弧分数 $[0,0.62]$ 为正、$[0.71,0.80]$ 为负、$[0.84,1]$ 恢复为正。单独沿第二弧移动到 $3/4$ 即可得到负指标。 | [闭区间证书与单边留出](replay/第八壳三条贝伦德最短弧上的枢轴支撑判据.md) · [三个勾股读出与两个唯一零点](replay/第八壳第二枢轴的勾股读出与两个唯一零点.md) |
| 在最短弧四分之三处，第二枢轴的三个规范端点仍迫使固定能标色动能为负吗？ | 只动第二锚、三锚同步两种读出各自都有真实酉输运，使三个端点残差同时为零且 56 万 GeV 的色逆耦合恰为 2。两组见证的引力双矩均偏离目标。 | [两组精确根、主序与引力留出](replay/第八壳最短弧四分之三处的规范三式与固定能标正色见证.md) |
| 第八壳的三个实际枢轴中，哪些允许原源谱的五式端点？ | 恰有第二、第三枢轴。第一枢轴的牛顿项迫使第 17 层平方截止大于 0.06591293，随第 16 层位置必违反弱差或光子端点。第二枢轴有精确端点解，每个端点解都在 56 万 GeV 失去色正性。 | [三个枢轴的端点与全程分类](replay/第八壳三个枢轴的端点与全程分类.md) |
| 第八壳哪些枢轴允许荷六五式与全程正动能？ | 恰有第三枢轴。四组见证分别在第 14、15、18 或 19 层与共同的第 16、17 层取高截止，其余十六层的平方截止均小于 $10^{-6}$。四例全能段的色逆耦合均大于 0.66705，中性行列式均大于 1603.80。 | [四组连续能段证书](replay/第八壳第三枢轴的四组三高截止全程正解.md) |
| 第八壳第三枢轴的荷六五式能在原能标匹配吗？ | 存在精确五式解。此见证在 56 万 GeV 的色逆耦合小于 −32.46324。任意两引力矩解须在第 1、10、16 层中至少一层超过平方截止 0.0006，在第 1、16、17、18、19 层中至少一层超过 $10^{-6}$。 | [五式端点、色读数和引力必要条件](replay/第八壳第三枢轴的五式端点与必须升高的谱层.md) |
| 第八壳实际触发色动能判据的枢轴符合预登记吗？ | 三项预登记符号全部命中。第一、第二枢轴满足三个规范端点时，56 万 GeV 的色项分别小于 −4.44587839、−1.01989535；第三枢轴未触发。 | [事前登记](replay/第八壳三主谱权色动能判据的预登记.md) · [逐项留出结果](replay/第八壳三个谱支撑指标的首次预登记留出结果.md) |
| 三个实际算术源是否张成原壳的三维轻带？ | 整个相位域交维数为零。中央零点五荷、四空间的二十个投影均满秩而最小主角仍大于 65.73°；将轻线等距送入三源空间时，三个实际编号的混合均脱离参考窗。 | [主角和精确秩降](replay/五荷三代轻谱带与四种算术三源空间的主夹角.md) · [等距输运及混合](replay/将原壳三代轻带等距送入共同算术味空间.md) · [只在最低三层取带符号振幅](replay/仅以最低三层传播带符号振幅时的夸克质量与顶底混合.md) |
| 上下型共用的有界有理函数至少需要几次才能重现六个夸克质量？ | 在中心和右邻分别考察，最低恰为四次。两例的混合均偏离参考窗，完整 CKM 所需的最低次数仍开放。 | [两个四次见证的 Gram 行列式与带号 J](replay/两个四次六质量见证的Gram行列式与带号J.md) · [六质量的精确次数与混合检验](replay/自由复味空间中精确匹配六个夸克质量所需的最低有理次数.md) |
| 同一谱振幅与三代空间可在相邻零点间共用到什么程度？ | 中间三壳联合校准恰需两个味空间，五壳恰需三个。一条次数至多 284 的全轴有界实有理函数可在五处同时实现六质量、完整 CKM 与三项引力弱读数。冻结内侧三壳后，两外壳的近邻平均均排除顶质量；十九层共用非增距离核时，弱差为零迫使真空项为负。 | [五壳空间数下界](replay/五枚连续编号精确需要三个四站夸克味空间.md) · [联合构造](replay/五枚实际壳的三种味空间与同一有界谱函数.md) · [三壳联合校准](replay/三枚相邻零点的两种味空间与一个共同有界函数.md) · [顶质量的可达范围](replay/按距离排序的所有非负平均在外侧两枚零点的味谱障碍.md) · [引力与弱差的共同核禁区](replay/共同非增距离核在两枚留出壳上的引力弱禁区.md) · [相邻本征线输运的夸克检验](replay/相邻谱投影输运在四枚外壳上的夸克读数.md) · [同一路径的引力检验](replay/相邻谱投影输运在四枚外壳的荷六引力弱读数.md) |
| 第三步在 N+4 必须混合哪些空间？ | 对已校准的 X、Y，第三步只要保持七维循环不变空间，最优奇夸克汤川耦合约为 0.000276229，高于参考上端 0.000271；十二维补空间与四站三平面均可任选。跨空间转动一对方向 0.0063765 弧度足以达到下、奇、底三个中心。三个上型中心与荷六三项目标分别允许零泄漏。若第三步也按目标校准，完整六质量、CKM 与荷六三项可在 N+2、N+3、N+4 连续三壳同时实现。仅匹配三个下型中心与荷六三项时，一对跨空间旋转 0.008 弧度已足够。预登记的两种谱线配对在此壳一致，按它们平行输运 Y 会同时排除上、粲、下、奇。 | [奇质量的最优下界](replay/第四壳保持七维循环不变空间时的奇夸克最优下界.md) · [有限整数检验](replay/第四壳奇夸克质量下界的有限整数证书.md) · [弱差归零的最小谱线支撑](replay/十九条混合谱线中弱差归零的最小支撑与全部三线分类.md) · [三个荷六读数的最小支撑](replay/三条混合谱线同时实现第四壳的两个热迹与弱差零点.md) · [混合谱基中联合味与荷六至少须四线](replay/第四壳同时实现夸克质量与荷六三项至少需要四条混合谱线.md) · [下型的单对旋转](replay/一对本征线的小角度旋转在第四壳实现三个下型质量中心.md) · [上型构造](replay/第三步只转动七维平凡循环空间即可实现三个上型质量中心.md) · [荷六构造](replay/第四壳荷六三项可以由保持三循环的第三步共同实现.md) · [同一第三步的下型与荷六联合解](replay/第四壳以一次跨空间旋转同时实现三个下型中心与荷六三读数.md) · [三个连续壳的完整联合解](replay/三个连续输出壳同时实现完整夸克数据与荷六三读数.md) · [沿用同一截止与权的规范交汇检验](replay/三壳联合见证在第四壳的两个中性规范残差.md) · [固定末步的第五壳留出](replay/三壳联合见证在第五壳沿用末步生成元的留出.md) · [配对留出](replay/由相邻谱投影平行输运生成元的第三步检验.md) · [分别移动两端的联络检验](replay/在联络两端分别按荷平行输运的第四壳检验.md) · [三源秩一桥的独立留出](replay/三条原生算术源的跨字符秩一桥与第四壳留出.md) · [主对数插值的整段排除](replay/主对数插值的整个第三步在第四壳排除轻上质量.md) · [六层三元流的全部质量窗](replay/六层无原点三元流在第四壳的全部质量判定.md) · [仅依赖前两步的独立换基协变规则](replay/独立换基协变的第三步在第四壳排除轻下与奇质量.md) · [Cayley 坐标的有限外推](replay/由前两步的Cayley坐标外推第三步.md) · [能序配对的六个可调相位](replay/第四壳的能序配对调整六相位即可延续荷六三读数.md) |
| 固定内壳振幅，跨壳联络必须改变什么才能匹配外壳？ | 预登记的谱投影输运在四枚外壳均排除上、奇夸克及引力弱三项目标。一步任意酉输运若要让弱差为零，极点转移概率在左、右侧须分别超过 3.4318%、0.3329%；同时达到三项引力弱目标的具体构造分别低于 12.341912%、4.732188%。右外壳两荷分别选取酉识别可恢复完整夸克中心。在全部四站复三代空间上，所有精确匹配都要求两个酉矩阵的射影算子距离超过 0.000319。即使允许源极点单独改变相位，右壳夸克中心仍排除。荷六单独匹配时，外站固定所需的最小混合块左侧是五站，右侧是三站。右侧固定上型源谱、块外恒等时，所有十站支撑都使轻上夸克超窗，十三站可同时实现三个上型中心，最小站数在十一至十三之间。两份已校准的右侧局部荷六输运取遍立方根后也都使轻上夸克超窗，即使允许十九站全部混合，两个校准中心周围仍各有一片严格排除的邻域。用荷六两条正交反射和同一个四相位根，可保留十九个荷六振幅、实现上型三个中心，同时把某个循环不变态以超过 82.67% 的概率送出七维空间。另一个按目标校准的十九维共同生成元，以三个幂在同一右壳实现六个夸克质量中心、四个中心角给出的完整 CKM（含带号 J）及荷六引力弱三项。同一生成元递推到下一壳，任选四站三平面，六个夸克质量均出窗。仅保留上一壳该见证的十九个上型振幅，允许重新选择任意下一步酉输运，最小轻上型仍高于 0.00000717899。若另选第一步的上型输运，保留 N+2 的整个四站上型目标块，下一壳可在原三平面恢复轻上中心；这个构造的粲、顶仍低于窗口。若保持原 N+2 谱测量读数，向下一壳传递部分非对角相干，轻上刚可入窗的相干保留比例在 52.080% 至 52.090% 之间。上、粲、顶三个精确中心在同一三平面的临界比例为 86.2503% 至 86.2505%。全相干时可为第二步校准另一个酉生成元，使六个中心、完整 CKM 与荷六三项目标在 N+2、N+3 连续精确达成。两个生成元分别按目标选择。到未校准的 N+4，第三步沿用 Y 或取 YX*Y，原三代空间上六个质量与三项引力弱读数逐项出窗。在这两个第三步之间沿主对数连续插值，任选四站三平面都排除上、粲、下、奇；轻上耦合始终超过参考上端的 347 倍。下一步仅在原生成元的本征基上任取十九个相位仍会使轻上质量超窗；沿用原生成元及原三平面，任意相干比例仍使六质量全部出窗。此后不重置谱标签时，任意酉输运的概率平均都无法使上、顶、下、奇四项回窗。此前六质量入窗的生成元即使改变三平面，仍有粲底混合模大于 0.9766。同一个三相位生成元可按荷同时给出上型三质量、底夸克中心与荷六三项。固定本构造的上型反射和荷六高层像，所有额外负号子空间都迫使奇夸克超出参考窗。保持六项匹配仍可实现零至一的跨空间转移，但固定该上型反射，即使任意选择下型非负谱权与三代空间也不能恢复完整夸克中心。 | [极点下界](replay/弱差为零时跨壳识别必须搬动极点态.md) · [三项共同达标的上界](replay/三项引力弱读数匹配时可构造的极点转移概率上界.md) · [第三步两条规则的留出检验](replay/两壳完整见证在第三步延用左增量或固定发生元的留出结果.md) · [两步连续实现完整味与荷六](replay/相邻两壳以两个共同生成元连续实现完整CKM与荷六三读数.md) · [下一壳的共同生成元](replay/下一壳以一个新的共同生成元延续六质量与完整CKM.md) · [两步必须不对易](replay/下一壳恢复轻上质量要求两步生成元不对易.md) · [三个上型中心的共同阈值](replay/下一壳同时恢复上粲顶三个质量中心的相干阈值.md) · [全相干下的完整夸克数据](replay/下一实际壳的全相干输运在同一三平面恢复完整CKM.md) · [固定生成元的所有相干比例](replay/固定完整生成元时中间壳相干不能恢复下一壳六个质量.md) · [保留相干的阈值](replay/部分保留上型相干后下一壳恢复轻上质量的临界比例.md) · [重选第一步上型输运的两壳轻上见证](replay/保留完整CKM的四站目标后在下一壳恢复轻上质量.md) · [七线下界的有限整数复算](replay/下一壳七线最优轻上型质量的有限整数证书.md) · [重选下一步输运的最优轻上界限](replay/冻结完整见证的十九个振幅后任意新输运均排除下一壳轻上型窗.md) · [下一实际壳的留出与后续极值界](replay/冻结完整CKM发生元后在下一实际壳上的夸克留出结果.md) · [同一生成元的完整夸克与荷六联合解](replay/同一发生元在右外壳精确实现六个夸克质量完整CKM与荷六三读数.md) · [同一生成元的六质量中心](replay/固定右壳训练谱的同一发生元精确实现六个夸克质量中心.md) · [两荷的独立酉构造](replay/两荷独立的十九维酉输运在右外壳精确实现六质量与CKM.md) · [共同酉的全域排除](replay/右外壳在全部四站味空间上排除两荷共用十九维酉输运.md) · [同一生成元的七项兼容与奇夸克界](replay/同一生成元在右外壳实现底夸克并排除固定荷六像的奇夸克窗.md) · [上型输运的字符障碍](replay/右外壳保持三个循环字符的上型输运与完整CKM不相容.md) · [三循环转移下界](replay/右外壳夸克中心要求三循环不变空间向外转移过半.md) · [荷六共享本征空间的判据](replay/荷六谱的对称性与共同生成元所需的简并.md) · [仅由两壳荷六投影选取生成元的障碍](replay/两壳荷六谱投影单独选取共同生成元的对称性障碍.md) · [按能量配对的全部相位与单次交换](replay/荷六谱线能序配对的任意相位与单次交换均排除轻夸克双窗.md) · [四相位根的六项正例](replay/右外壳荷六对合的四相位立方根实现三个上型质量.md) · [六质量与荷六三项的同一构造](replay/同一发生元在右外壳同时实现六个夸克质量与荷六三读数.md) · [固定上型反射的禁区](replay/右外壳固定上型反射后任意下型正谱权的CKM禁区.md) · [源极点重相的界](replay/两荷之间仅在源极点重相仍排除右外壳夸克中心.md) · [左壳最小站数](replay/左侧荷六三项匹配所需的最少站位.md) · [右壳最小站数](replay/右侧荷六三项匹配所需的最少站位.md) · [十站覆盖](replay/ch39-up-ten-site-cover.py) · [十三站构造](replay/右外壳十三个活动站位足以实现三个上型质量.md) · [荷六立方根的味谱界](replay/两个右侧局部荷六见证的全部立方根排除轻上夸克.md) · [十九维邻域](replay/两份局部荷六校准在十九维空间中到轻上窗口的距离.md) · [一条荷六源像的奇夸克约束](replay/七项见证中一条荷六高源像射线对奇夸克的限制.md) · [十一至十三站的轨道条件](replay/十站核心外按轨道分散的十一至十三站仍排除轻上夸克.md) |
| 第六壳能否事先选对容许荷六五式的枢轴？ | 由前两壳预测可行标签恰为第三枚，预登记后在第六壳命中。前两枚对任意新酉均排除，第三枚有精确五式解。酉矩阵仍按本壳目标校准。另行预登记的连续复用第四步给出四轻排除、顶底分别可达，六个单窗判定全部命中。射影半径 0.0169 内顶底仍分别可达，共用三代平面时不能兼得。六层联合迹给出独立的必要条件，单是恢复上夸克窗就要求末步位移超过 0.0700。 | [六条上型谱线的联合迹](replay/第六壳六条上型谱线的联合迹与轻夸克窗.md) · [共同三代压缩的 CP 行列式锐幅](replay/共同三代压缩的有符号CP交换子与全平面锐幅.md) · [重新校准第五步的完整夸克与荷六联合解](replay/第六壳同一第五步与共同三代平面实现完整夸克和第三枢轴五式.md) · [实际 CP 交换子锐幅与中心标量目标](replay/第六壳实际四站的CP交换子锐幅与中心目标.md) · [固定末步的顶底可达三角形与窗顶锐界](replay/第六壳固定共同第四步的顶底可达三角形与窗顶锐界.md) · [共同平面及顶底混合的位移界](replay/第六壳共同三代平面与顶底混合加强轻窗位移下界.md) · [六个夸克窗与有限整数扰动界](replay/第六壳冻结共同第四步的六个夸克窗与射影位移下界.md) · [登记与三项判定](replay/第六壳预登记的唯一荷六枢轴命中.md) |
| 第四壳校准的共同生成元在第五壳原样复用时保留哪些目标？ | 公开预登记后，第五壳的上、粲、下、奇四个质量窗对任意三平面均排除，顶、底各自覆盖全窗。任意新第四步若恢复粲质量窗，与已校准第三步的射影算子距离必大于 0.0474。[四个轻窗的有理扰动界](replay/第五壳轻夸克入窗迫使第四步离开已校准生成元.md) 实际第三枢轴的牛顿项、真空项、弱差及两项规范残差均严格失配。允许自由重选第四步时，实际第一、第二枢轴仍排除荷六五式，在第三枢轴上，可以校准同一个第四步和同一三代空间，达到六个夸克中心、完整带号 CKM 与荷六五式。[第五壳的联合解](replay/第五壳同一第四步酉生成元的完整夸克与第三枢轴荷六解.md)。[三枚枢轴的全域分类](replay/第五壳任意新酉输运的三个实际枢轴与荷六五式.md) | [预登记与留出结果](replay/第五壳重复共同生成元的预登记留出结果.md) |
| 给定第五壳味与荷六输出列，能否精确判定它们来自同一第四步？ | 两型各十三列、荷六两列给出一个六维补空间系统。既有联合味见证满足两个满秩条件，给定两型有序输出列后，第四步可线性唯一恢复。 | [有限幂 Gram 延拓、降维与实际秩证书](replay/第五壳共同第四步的有限幂Gram延拓与六维补空间.md) |
| 从旧完整夸克与五式见证出发，压低正权第 16 层和负权第 18 层能保持指定的下型射线吗？ | 二者的平方截止若都降到 $10^{-6}$ 以下（含等号），一条明确下型射线的输出必须移动超过 0.12470 弧度。保持该射线的原输出时，两层中至少一层超过 0.0015557。 | [两条负层及正负层对的射线角下界](replay/第五壳的六个低强权层迫使旧联合解移动下型射线.md) |
| 第五壳保全五式与全程正动能时，共同第四步至少须离开旧联合见证多远？ | 固定前三步，任意这样的候选与原完整夸克及端点见证的射影算子距离均大于 0.29436。另一完整夸克见证在同一第四步上把十五层荷六截止平方同时压到 10⁻²² 以下，包括第 16、18、19 层。允许共同三代标架移动时，六个强权层的十二个重源投影可同时严格归零或局部独立指定，也可逐层复现原正动能谱的六个截止。 | [六个强权层的共同味见证](replay/第五壳完整夸克见证可独立指定六个强权层的重源投影.md) · [十五层的共同味见证](replay/第五壳同一完整夸克见证可以同时压低十五层荷六截止.md) · [三条强权谱线的距离证书](replay/第五壳全程正动能迫使共同第四步离开原联合味见证.md) |
| 第五壳端点五式与全程正动能能否同时成立？ | 仅实际第三枢轴可行。固定原交汇能标，第 3、4、15 层取高截止，其余十六层取低截止。存在一个共同第四步和同一三代标架，同时达到六个夸克中心、完整带号 CKM 与第三枢轴五式。色逆耦合在全程大于 1.00938，中性行列式大于 8.29830。[完整联合证书](replay/第五壳有同一第四步同时实现完整夸克五式与全程正动能.md) 固定两型四站块及十九个截止的局部实维数为 331，模整体相位为 330。沿等值面，第六壳最低荷六本征线读取同一正算子的振幅可变。[维数与第六壳留出量](replay/第五壳完整联合见证的局部维数与第六壳留出读数.md) 另有共同第四步精确实现完整夸克、引力两矩、两个规范端点与全程正动能，其唯一失配端点为弱差（约 −0.074256577195）。每个五式正解必有负权层低于 4000 GeV，第 17、18、19 层之一低于 30000 GeV。 | [负权低层的能标界](replay/第五壳的弱差与正动能迫使负权层也有低截止.md) · [共同第四步的四式与正动能](replay/第五壳共同第四步同时实现完整夸克四项端点与全程正动能.md) · [弱差归零所需的能量范围](replay/第五壳弱差归零所需的电弱附近截止.md) · [端点与全能段证明](replay/第五壳第三枢轴的五项端点匹配与全程正动能.md) |
| 第五壳能否只靠小权层实现第三枢轴的两个引力矩？ | 在六个大权层都取源最小振幅时，非最小层数最少为三，唯一层号集合为第 3、4、15 层，已有两组酉可达的精确根。 | [两组引力见证与最少层数](replay/第五壳第三枢轴的两个引力矩只需三个小权层.md) |
| 第四壳在原能标的完整端点匹配能否保持全程动能正定？ | 固定原荷六源谱，三枚原生枢轴全部排除。前两枚的端点条件已矛盾；第三枚的两个引力矩迫使至少一个大权层高于阈值，端点规范等式继而强制五个中间能标中至少一处色项或电磁项严格为负。 | [全域证明与复算](replay/第四壳原生第三枢轴五式与全程动能正性的全域排除.md) |
| 第四壳的荷六源能同时给出引力和完整中性规范交汇吗？ | 在原首枢轴上，允许重新选择酉输运，在约 $3.20838\times10^{15}$ GeV 可令两项规范残差归零并精确匹配牛顿项和真空项，此时弱差约为 −0.07425658。若在同一能标要求 $K=1,D(M)=0$，从 $M_Z$ 起的每个有限能标都排除交汇。原能标下第二枢轴也排除。第三枢轴存在一个共同第三步生成元，同时实现六个夸克汤川中心、完整 CKM、牛顿和真空项以及三个中性规范等式；这一联合解达到端点匹配的低截止层数下界三。若要求全程色与中性动能均正定，恰需九层低截止。1 TeV 中性外源的有限截止轻场积分排除了最后一种八层支撑。[九层最小性证明](replay/第三枢轴的三项端点匹配与全程正动能恰需九枚低截止.md)。九层见证的端点活动层全部放开、其余保留锚可独立变化十倍时，仍无法删去一层。[七层全域与八层连续变形排除](replay/七层全域与九层见证的八层连续变形排除.md)。至多五层和恰好六层分别由有限组中间能标的必要正性条件排除。[六层连续覆盖](replay/六枚低截止不足以保持第三枢轴全程正动能.md) · [至多五层的三个探测能标](replay/至多五枚低截止的第三枢轴端点解在三个探测能标间失正.md)。至多四层时，5.6 TeV 的色项或十亿 GeV 的电磁项必为负。[两处能标的联合排除](replay/原生第三枢轴至多四枚低截止时两处动能必有一处失正.md)。若只要求沿程正色动能，至少需四层满足 $Q_i^2/M_P^2<10^{-6}$。至多三层时，端点三条规范等式强制 5.6 TeV 的色逆耦合小于 −1。四层可同时实现这三条等式及 5.59 至 5.61 TeV 的色与中性动能正定，该构造在 1 TeV 的色逆耦合为负。[四层上界构造](replay/四枚低截止使第三枢轴端点三式与五点六TeV正动能相容.md) · 九层低截止的同一荷六输运可以使三条端点规范等式与全能段色、中性动能正定同时成立。[九层全程构造](replay/九枚低截止实现原生第三枢轴的端点三式与全程正动能.md)。[全程正性见证](replay/第四壳第三枢轴三项端点匹配的全程正动能见证.md) · [端点最少层数](replay/第四壳第三枢轴的三项中性匹配恰需三个低截止.md) · [沿程色动能障碍](replay/原生第三枢轴最多三枚低截止时的途中色动能障碍.md)。改用第四壳实际第三枢轴，可由荷六源的酉输运同时给出牛顿、真空与三条中性交汇等式，端点色逆耦合位于 (29.7103,30.2330)，这个解盒在 10 TeV 的色逆耦合及中性行列式都严格为负。另一个第三枢轴五式解从 8 到 12 TeV 保持色及中性动能正性，在 $10^9$ GeV 再次失正。固定三壳解的十九个截止，原能标上完整匹配所需的权总变差超过 307 万，388 对原 Gram 源或主 Schur 残向量均达不到。在原能标任意重选输运与首枢轴嵌入，四个中性及归一条件已需权总变差超过 26.27861，高于首枢轴上限 24.97937。同时重选荷六输运与第二枢轴嵌入时，六权构造给出全部等式，变差小于 34.51。 | [低能窗](replay/第四壳从Z质量到十的十三次方的中性规范界.md) · [中能窗](replay/同时改变能标与十九个荷六截止时的第四壳中性规范界.md) · [高能尾界](replay/第四壳荷六输运在高能半轴的中性规范残差.md) · [首枢轴的四式解](replay/放开截止与能标后两项规范残差可与引力同时归零.md) · [原能标的第二、第三枢轴判定](replay/第四壳原能标的第二与第三枢轴荷六酉输运.md) · [10 TeV 的动能符号](replay/第四壳第三枢轴的五式解在十TeV处失去动能正性.md) · [8 至 12 TeV 全段正定的另一组解](replay/在八至十二TeV上保持正动能的第四壳第三枢轴五式解.md) · [与完整味见证的距离下界](replay/第三枢轴五式输运相对第四壳完整味见证的必要位移下界.md) · [三循环不变的荷六联合解](replay/第四壳第三枢轴的荷六五式可在零泄漏下实现.md) · [指定双反射主根的六质量排除](replay/第三枢轴五式谱的双反射输运主立方根与夸克读数.md) · [同一末步的三个下型中心](replay/同一第三步同时实现第三枢轴荷六五式与三个下型质量中心.md) · [同一生成元的完整味与规范、引力联合解](replay/第四壳的同一生成元同时实现完整夸克数据与第三枢轴荷六五式.md) · [已校准前两步所需的三壳枢轴次序](replay/同一三壳见证所需的实际枢轴次序.md) · [固定截止的变差下界](replay/固定第四壳十九个截止后完整中性匹配所需的最小权总变差.md) · [首枢轴的连续对偶界](replay/自由荷六输运下第一枚原生探针对的连续总变差障碍.md) · [六权正例](replay/同时重选荷六输运与枢轴嵌入的六权中性匹配.md) · [固定三壳解的全能标下界](replay/三壳联合见证在第四壳的两个中性规范残差.md) |
| 十九个谱投影权全部固定时，能序能否同时容纳牛顿、真空与独立弱差？ | 中心破缺模型十五组中恰四组可行，每组恰需三个不同截止位置；所有截止均在 Z 质量以上时恰三组。 | [全域排除](replay/十九层保序谱权的两个引力矩界.md) · [四组精确三段根](replay/固定十九层交叉权的三段保序引力与弱差根.md) · [双对数凸与 Z 质量下限](replay/双对数凸的谱标尺与三个联合条件.md) · [普通正幂混合在普朗克上限内排除](replay/非负系数多项式在荷六与荷负四首枢轴的普朗克上限.md) · [饱和有理函数的解](replay/荷六首枢轴的保序Hill截止同时匹配三项读数.md) · [最低整数指数 5021](replay/荷六首枢轴三项匹配的最小Hill指数.md) · [截止变化所需斜率](replay/荷六首枢轴在相邻高层之间所需的截止斜率.md) · [同一函数在邻点的检验](replay/冻结荷六Hill谱函数的相邻零点留出检验.md) |
| 固定荷六首枢轴三段解，重新计算相邻零点的谱权和场后，能用混合保持匹配吗？ | 两个邻点合计权重为 $η$ 时，三项中最大的绝对误差至少为 $0.000968608η$，因此精确匹配只保留中心。 | [相邻谱与锐混合误差](replay/荷六首枢轴三段解的相邻零点与概率混合.md) |
| 改变共同三代空间后，保持三循环的正算子能实现夸克数据吗？ | 在直接读取平方质量时，同尺度数据要求实法向在固定平面上的长度落入 (0.0096549, 0.0332714)。取 0.02145737，两块独立的四站正定算子即可给出六个中心质量和完整 CKM。 | [必要范围与显式构造](replay/改变四站三维子空间后两条固定射线实现完整夸克数据.md) · [实、复超平面的主角距离](replay/四个算术三源空间到夸克正扩张的主角距离.md) · [全部相对重相](replay/三射线任意相对重相仍排除四个算术三源的正夸克读出.md) · [作用于实际算术源的整数滤波](replay/从算术三源到可行夸克空间的整数循环滤波.md) · [实际零点上的严格正谱振幅](replay/自由四站味空间上的十九站严格正谱振幅.md) · [上型物理谱峰的必要下界](replay/实四站味空间匹配中心夸克数据所需的上型谱峰.md) · [十维输入误差窗](replay/实四站味空间上型谱峰的夸克输入误差窗.md) · [复三代空间的单位区间见证](replay/复四站味空间以小于一的实际壳振幅精确实现夸克中心数据.md) · [固定复标架的邻点可达性](replay/中央复味空间的精确振幅在相邻实际壳上的可达性.md) · [邻点的全共同味基排除](replay/相邻实际壳在中央固定复味空间上排除全部共同味基.md) · [非负权的无上限排除](replay/邻点原壳的任意非负谱权在所有共同味基下均排除夸克中心.md) · [共同平凡块的旋转界](replay/三枚相邻编号的平凡味块特征值比下界.md) · [任意复空间的三点共同矩阵界](replay/三枚相邻编号在任意共同复四站味空间上的中心矩阵禁区.md) · [无上限的三点共同矩阵排除](replay/三个实际编号共享完整夸克矩阵的无上限谱权排除.md) · [从实际源到复味空间的最小条件数](replay/算术三源等变送入复味空间所需的条件数.md) · [三荷共用的全实轴单位区间响应](replay/三荷共用单位区间有理函数的夸克味谱与引力截止.md) · [两枚实际零点的联合匹配与左邻的弱差障碍](replay/两个相邻零点同时匹配夸克与引力及左邻的弱差障碍.md) · [前后两枚零点的留出](replay/固定中央零点的十九个正谱振幅在两个邻点的检验.md) · [三点共享权重的分离证书](replay/三枚相邻编号的固定夸克振幅与共享正谱权.md) · [整数法向与有理读数](replay/一个整数法向与十二个有理增量同时给出十项夸克参考读数.md) · [三荷共用的正有理函数](replay/三荷同一正有理振幅的中央匹配与邻点谱塌缩.md) |
| 三个算术源能从原壳读出完整夸克味谱吗？ | 两步可产生 CP。上下两荷分别任取十九个非负谱值，质量层级与顶底混合仍冲突。允许取负而保持压缩后的质量平方正定，则两荷共用的至多十一次实多项式可实现任意六个正质量与 CKM。 | [两步传播](replay/三个实际算术源压缩原壳两跳产生味CP.md) · [非负谱的禁区](replay/三源任意非负谱权下顶底混合的禁区.md) · [四源任选三个的全域检验](replay/四个实际算术源任选三个的正味谱禁区.md) · [任意保持三循环的正算子](replay/平凡表示内的任意相干正作用仍排除三源夸克参考窗.md) · [匹配所需的负量](replay/匹配顶底混合所需的三源负谱压缩迹.md) · [有符号多项式](replay/同一带符号多项式实现三源空间的六夸克质量与CKM.md) · [跨三枚零点的插值自由度](replay/三枚相邻零点共用三十五次多项式的味矩阵插值.md) · [十五个格的整数秩证书](replay/十五个二进格认证三编号味插值的稳定秩.md) · [固定多项式的留出检验](replay/中心十一阶夸克多项式在相邻零点的留出检验.md) · [先压缩振幅再平方](replay/三源汤川振幅先压缩与先平方的泄漏有多大.md) · [非降读出及扰动](replay/最高壳层排除三算术源的非降味谱响应.md) · [单一质量比的锐次数](replay/三源空间上型最轻最重质量比的最低多项式次数.md) |
| 截止是原壳本征值的非线性函数时，能否同时消去弱差与标定牛顿项？ | 允许独立选择保序函数时十五组均有解。荷二、第二枢轴上，归一非负系数多项式最低十三次；这个枢轴的任意保序函数在牛顿标定后均给负真空项。 | [保序标尺与幂律分类](replay/十九个谱截止按能序同时匹配牛顿与弱差.md) · [锐次数](replay/荷二壳的非负系数截止多项式恰需十三次.md) · [两个引力矩界](replay/十九层保序谱权的两个引力矩界.md) |
| 把枢轴接到实际壳的谱投影，只调一个质量标尺能同时匹配弱差和牛顿项吗？ | 在原壳中第二、三枚枢轴各有五荷单弱差解。联立牛顿项时，规定的 388 个算术配对需要的截止能量跨度大于 $1.3048×10^{13}$，而单一原壳谱在全双钟上小于 32.53。 | [算术源与两项联合的必要跨度](replay/用同一谱标尺匹配弱差与牛顿项所需的能量跨度.md) · [固定谱投影与能序](replay/算术枢轴在原壳谱投影上的负轮廓与弱差.md) · [全子集重排检验](replay/固定壳交叉谱任意重排与八点低截止权.md) |
| 不限于单一壳谱标尺时，三编号引力与中心八式的共同截止能全程保持动能正定吗？ | 十七个位置及同一组实权给出可行构造，中心中性矩阵和色项在整个能标闭区间严格为正。 | [十二约束与全段证书](replay/三编号同一截止的中性与色动能全程正定.md) · [另四枚零点的留出检验](replay/十七位置构造在四枚留出零点的引力读数.md) |
| RH Gram 的原向量及其消元残向量能为谱截止提供足够的负权吗？ | 任意等距嵌入、公共谱投影下，原向量对最多约 0.003536。既定顺序的后两枚枢轴可承载中心八点权重。全部 388 个非正交对的锐上限都低于 3844.10，排除了三编号共同引力目标。 | [有理 Gram 的交叉谱预算](replay/四个算术Gram源的交叉谱能承担多少截止负权.md) · [固定重谱与可用最低能标](replay/算术Gram探针匹配弱差时允许的截止能量.md) |
| 两份算术枢轴的十九站壳谱按乘法组成截止，足以给出牛顿项吗？ | 120 种配方中，荷 2 第三枢轴自身配对唯一最佳。在上型中央重谱上，所有正普朗克有界标尺和两种相干取向的任意凸混合下，最佳牛顿项介于 0.05660 与 0.05678，目标为 1。若允许谱的乘积与算术平均插值，两参数可使荷 −3 的两个枢轴精确匹配中央引力双矩，这个配方即使 361 个节点各自插值，牛顿项与规范交汇也不能并存。 | [实际壳谱与全标尺区间复算](replay/两个算术枢轴壳谱的乘积截止能产生多大的牛顿项.md) |
| 双副本的两个引力矩都匹配且三个规范逆耦合相等时，交点能有何种物理限制？ | 按两谱序号是否相等分配插值时，荷 −4 第一枢轴与荷 2 第三枢轴有精确三方程解，其统一逆耦合约 −2402.61。对上型中央背景的任意归一实截止测度，从 Z 质量起向上交汇要求截止倒数对总变差的积分超过 12,671,470.84。若固定交汇在 $10^{16}$ GeV，单取正权部分的倒数矩也须超过 12,755,720.35。 | [交点的符号与全测度倒数矩界](replay/双副本算术壳谱的形式交汇与上行交汇的截止倒数矩.md) |
| 改变壳编号与重谱编号后，两组能否共用逐线端点份额？ | 固定标尺 0.007，在指定两组算术背景上存在共同的牛顿与真空解。两组各自选交汇能标时，四项规范差中仍至少一项绝对值大于 0.5336。 | [共同引力解与规范差下界](replay/ch39-shared-end-fractions-gauge-gap.py) |
| 五个单位置例外下有必要另行筛选逆耦合正性吗？ | 固定中央背景，若牛顿目标精确且三支在 $10^{16}$ GeV 相等，交点必大于 36.23729，自电弱能标起三支都大于 0.22067。是否存在同时匹配两引力目标的五例外解仍开放。 | [交点与全能区正性的区间复算](replay/ch39-five-lines-crossing-positivity.py) |
| 两个背景共用逐线十二格点的份额，能否同时解释引力和三支规范交汇？ | 标尺 0.007 时，单看规范的四项等式有共同解。两组同时匹配引力后，独立选择能标仍有一项规范差绝对值大于 1.212。若改用各自的精确解，至少一条线的份额总变差距离须大于 0.0072656。 | [五个布局的凸组合、分离界及迁移下界](replay/ch39-shared-twelve-node-gauge-gap.py) |
| 两个实际背景能否用同一标尺和逐线共同分布同时达到两项引力及三支交汇？ | 在全部普朗克有界标尺 $0<c\le1$ 上均无解。$c\le0.0014$ 时中央牛顿项小于 0.985；其余标尺若两处各自达到两引力目标，即使各自选交汇能标，四项逆耦合差也至少一项的绝对值大于 0.05。$0.009\le c\le1$ 时该下界为 0.06354。 | [全标尺证明](replay/固定交汇能标下双副本截止的双例外排除.md#全普朗克有界标尺上的共同分布排除) · [零端](replay/ch39-shared-small-scale-gap.py) · [中段](replay/ch39-shared-continuous-position-gap.py) · [大标尺](replay/ch39-shared-large-scale-gap.py) |
| 要同时解释这两个背景，最少多少条谱线须各用自己的分布？ | 共同标尺下恰需一条。标尺 0.007 时，361 对中恰有 (0,0)、(17,0) 两种选择，其余 359 对即使可任意连续分配、独立选择两处交汇能标也排除。两种见证都在指定能标正交汇。 | [两种精确构造](replay/ch39-one-background-specific-line.py) · [全部 361 种选择的分类](replay/ch39-classify-background-specific-line.py) |
| 已校准的 360 条共同分配能否直接迁到第三背景？ | 按壳编号加一、重谱编号加二取下一组。两份公开布局都无法同时恢复牛顿与真空目标，即使把余下一条线的整个连续分布重新选取。 | [第三组实际零点的引力留出检验](replay/ch39-third-background-one-free.py) |
| 三处重新共同校准，哪条线须随背景改变？ | 固定标尺 0.007，单线选择恰为 0。共同交汇从 10¹⁵ 至 5.852×10¹⁵ GeV 均可全程为正，至多一条线独立时必须低于 6.025×10¹⁵ GeV。在 10¹⁶ GeV，即使所有线可独立选取，第三组的电弱强逆耦合也低于 −0.33179。 | [构造、连续能标范围与排除证书](replay/三组实际零点的共同交汇与全程正性能标.md) |
| 同时解释四组等步长零点背景时，哪一条谱线可以独立分配？ | 共同标尺 0.007 时只可取最低谱对 (0,0)。其余 360 条共用分布，四组可在约 1239.2 万 GeV 的同一能标正交汇，全程逆耦合大于 26.9。 | [构造与四背景连续位置排除](replay/ch39-four-background-crossing.py) |
| 四组都从电弱能标到交点保持正性时，共同交汇能标能有多高？ | 在标尺 0.007、至多一条独立分配线下，最高可行能标的上确界在 $[5.67,5.79]\times10^{15}$ GeV 内。从 1239.2 万 GeV 到 $5.67\times10^{15}$ GeV 的每个能标均可通过联合校准达到。 | [连续分布上界与高能端构造](replay/ch39-four-energy-cap.py) |
| 第五组还能仅靠改变谱线分布达到同样目标吗？ | 保持标尺 0.007，给第五组全部 361 条线各自任选连续分布和比较能标，精确匹配引力仍有一项逆耦合差绝对值大于 0.2359。沿既定编号步长，四组可行，第五组自身已经排除。 | [第五组全线自由的分离证书](replay/ch39-fifth-background-single-line.py) |
| 第五组失效取决于壳谱编号还是重谱编号？ | 固定标尺 0.007，将第四、第五壳编号与五个重谱编号交叉。第四壳五格均可正交汇；第五壳仅配第三个重谱编号时可正交汇，其余四格允许任意选能标仍排除。 | [十个交叉配对的证书](replay/ch39-fourth-fifth-shell-exchange.py) |
| 固定第五壳，旧的分离方向在新重谱上还能判别吗？ | 预登记六个重谱编号，壳矩迁移排除三个，同一方向逐线取界共排除四个。另两个各自在 10¹² GeV 有正交汇，全程逆耦合大于 11.6。 | [六组留出与区间重放](replay/第五壳固定投影对六个新重谱的判定.md) |
| 只保留二阶质量展开能否预先筛掉再往前的重谱？ | 在预登记的六个新编号上，同一方向排除四个，和 48 阶复核一致。其余两格经独立计算分别排除与构造正交汇。 | [二阶余项、预登记与六格结论](replay/ch39-fifth-shell-quadratic-protocol.md) |
| 固定已校准的分布，重谱改变后的真空矩能从质量预报吗？ | 带符号质量平方和的变化预报了十二个留出重谱的全部漂移符号。对所有源牛顿矩已校准的分布，误差小于预报量绝对值的 2.721%；公开源见证小于 0.012045%。目标独自重选整个物理范围内的标尺，仍无法同时修复两个引力矩。允许标尺与第 16 线的一份额共同调整，前后两批共 24 处均能修复，最少改一线。后 12 处预登记的增减方向全中，份额误差小于 0.00437%。源布局四条双支点线都能修复，所需份额绝对值在 24 处均按 16、301、285、323 递增。 | [预登记、推导与区间复算](replay/固定第五壳时重谱质量和对真空矩迁移的预测.md) |
| 源见证四条双支点线中，只改一条且标尺任意，能恢复规范交汇吗？ | 36 个目标乘以四种选线，144 个引力修复根全域唯一。每种组合在任意比较能标均有至少一项逆耦合差绝对值大于 0.01346。结合 16、301 两线构造，五个目标恰需两条。 | [全域根定位及规范下界](replay/ch39-four-single-lines-global-gauge.py) |
| 用标尺和第 16 线的一个份额恢复两个引力矩后，三支规范耦合也会自动交汇吗？ | 在原有 24 处与前向 12 处，两个引力矩全域唯一确定标尺与份额。其余规范差即使自选能标仍分别大于 0.01347 和 0.02479。一阶式预报全部 12 个留出符号。 | [引力解上的规范残差](replay/第十六线引力修复后的规范差与质量矩预报.md) |
| 保留源布局的支点，改变两条线的份额能恢复引力和规范吗？ | 从源重谱 2345698 出发，目标 2345712 的六种原有线对中，三对各有唯一物理解，最高和最低能标相差 55.159 倍。源端响应绝对行列式唯一选中第 16、301 线。在事前选定的 20 个新编号上，遍历全部允许的标尺与两份额，5 个编号各有唯一物理解，其余 15 个无解。5 个正例的一阶能标预报相对误差均小于 0.060%。 | [双线构造与实算能标](replay/两条原有谱线份额同时恢复引力与规范交汇.md) |
| 在同一个重谱上，三个原有份额能实现哪些交汇能标？ | 固定 2345712 及第 16、285、301 线，两端支点沿用源布局。全部可达能标恰为从电弱能标到约 3.095482×10¹⁵ GeV 的闭区间，每个能标由唯一的标尺及三份额实现。最高点第 285 线第二支点份额恰为零。 | [三条原线的连续能区](replay/两条原有谱线份额同时恢复引力与规范交汇.md#固定三条原线时连续可达的能标) |
| 独立给定共同逆耦合后，能够锁定交汇能标吗？ | 在重谱 2345712 的三条固定原线上，共同逆耦合在约 35.574883 至 43.118880 之间唯一确定能标。若移用源重谱的已校准读数，目标能标约为 1.10941×10¹² GeV。另十二个预登记编号中三处本可进入高能窗，固定源端读数后，三处均只留下低于 10¹³ GeV 的唯一解。其余九处即使放开源读数也全域无解。 | [全域灵敏度与反演](replay/两条原有谱线份额同时恢复引力与规范交汇.md#用交点的共同逆耦合确定能标) |
| 已给定单面刚度并要求两面仍精确统一，能确定两面共同绝对值吗？ | 每个指定的有限 Taylor 阶都存在两个正的有限特征标面权，单面数据相同、两面迹比也相同，而两面共同绝对值不同。七阶算例的相对差在 5.22×10⁻⁹ 与 5.23×10⁻⁹ 之间。 | [两面 Haar 拼合与有理反例](replay/两面规范迹比保持时共同刚度的不可辨识性.md) |
| 让实际十九站壳的坐标三循环承载弱三阶扭转，精确保留磁传播要多少态？ | 对已核查的简单谱，容许半整数自旋时最少 31 态，仅整数自旋时最少 43 态。各自的四步谱迹读数在新十二枚重谱中都选出两个低能物理解，漏掉唯一容许高能正交汇的编号。 | [最小扩张与源标定的前向检验](replay/由十九站壳的三循环扭转读取弱刚度.md) |
| 十九站磁传播可否直接嵌入三代外尔场和一个希格斯的规范纤维？ | 纯弱三循环需要十二个非平凡能级，单纤维最多给七个。在 2346228 上，传播的最小算子误差约 0.07206572。放宽为混合规范三循环并增加三个无荷单态，十九个共轭类中恰有十一类可精确嵌入。 | [多重态容量、最小误差和混合三循环](replay/十九站磁传播嵌入三代规范场纤维所需的多重态.md) |
| 换零点后还要求沿用同一嵌入，三代场表需要几个轨道副本？ | 两个实际零点的传播共同生成三个不可约矩阵块，维数为 7、6、6。对完整世代加一个希格斯的场表，世代数与轨道副本数之积至少为七，达到构造适用于全部与三循环交换的高度。三代恰需三个轨道副本，两轨道共同近似的传播误差仍大于 0.00767863。 | [双高度传播代数与固定嵌入](replay/十九站磁传播嵌入三代规范场纤维所需的多重态.md#两个实际零点共用同一个嵌入时恰需三个轨道副本) |
| 轨道副本若来自平移不变的周期格，还能精确保留两个零点的壳传播吗？ | 普通阿贝尔平移的联合重数至多为三，传播误差大于 0.01535726。方形磁格上，三代乘磁通分母至少为七即能达到；九个站点、分母三已足够。 | [普通平移与磁平移的容量](replay/十九站磁传播嵌入三代规范场纤维所需的多重态.md#将轨道副本解释为均匀格点时的磁平移条件) |
| 抽象九站三分之一磁通方格能否直接从原十九站的单边输运取出？ | 枚举全部九站排列后，两枚实际零点共用同一排列的最优最大方胞弦距落在 $[1.61843,1.61845)$。允许逐高度改排仍有严格正的误差。 | [原边上的磁通排除](replay/十九站磁传播嵌入三代规范场纤维所需的多重态.md#原十九站的单边输运与九站磁方格的最小相位误差) |
| 允许走多条原边后，原壳能精确产生九站方格的均匀三分之一磁通吗？ | 在一个非退化高度区间上，每条有效边固定选路且反向共用逆路径，最长有效边最少为 40 步。十二条 40 步边与六条 6 步边对所有高度都达到目标。单条闭路取得三分之一圈最少 80 步，十二分之一圈最少 22 步。 | [周期共享边下界与九站构造](replay/原十九站上三分之一圈磁通的最短闭路.md#九站均匀磁通格的最长有效边最少为-40-步) |
| 把其余十站的传播全部计入，任取九个原站能自动给出均匀磁格的静态响应吗？ | 对第 2345698、2346228 枚零点穷举全部九站排列，同位移归一化响应强度的最优最大倍率分别约为 3.15706、13.58439，均匀值为 1。该读数允许逐站任意复重标。 | [原算子的九站响应与严格倍率界](replay/原十九站上三分之一圈磁通的最短闭路.md#把其余十站的传播全部计入时的九站响应) |
| 允许把全部十九站混合成任意九个轨道，有限次谱探测能辨别磁平移对称吗？ | 在两个实际高度各自，任意四个预先给定的探测参数可由同一编码同时匹配对称性。任意五个不同参数都足以排除所有编码，即使不同轨道共享原能级；五恰为最少。完整谱的最优留数误差为 9/38，半宽 0.1 的十九个共振峰仍各高度分别至少有一个误差大于 0.10536、0.12940。 | [四探测构造、五探测证书与留数误差](replay/任意九个轨道的磁平移与有限谱探测.md) |
| 书中已冻结的一代希格斯狄拉克块，怎样从普通谱迹辨认汤川模长？ | 在可调径向希格斯背景上，马约拉纳质量非零时恰须读到十次；为零时恰须读到十二次。在三代零马约拉纳的矩阵扩展中，普通带权谱恰须到三十六次；插入色二阶元，十二次可分轻子和夸克；插入电磁六阶元，六次可分四场的三代谱，各最高次数均达到下界。 | [原狄拉克块、两个最低阶与有理重放](replay/一代有限狄拉克谱辨认汤川模长所需的最高次数.md) |
| 极点希格斯零模通过同站标量顶角能给出夸克层级吗？ | 六个零点闭窗内，上、下型最小与最大汤川奇异值之比都大于 0.63。按单位标量耦合归一，要达到 1 TeV 中心层级，额外有效顶角的算子范数上型须超过 0.119，下型须超过 0.121。 | [极点希格斯、轻模压缩与所需修正](replay/极点希格斯零模与对齐同站顶角不能产生观测质量层级.md) · [达到下型层级所需的重 Higgs 份额与凝聚能量](replay/夸克层级所需的希格斯重模份额与电弱凝聚的树级代价.md) · [任意共同凸密度势的真空在两个实际闭窗均错过轻夸克层级](replay/共同凸密度势的希格斯真空在两个零点窗排除轻夸克层级.md) · [允许任意十九站复剖面，顶底层级仍要求公共耦合超过 15.55](replay/任意希格斯剖面的三射线顶底层级需要大的公共耦合.md) · [计入三个色，整塔与三轻代的希格斯四次质量迹系数相差超过 18503](replay/轻夸克层级对整座塔希格斯二次和四次质量迹的下界.md) · [动量从裸质量上界的至少三倍起翻倍，非对易夸克四次响应余量大于 56.65](replay/有限动量壳上的非对易费米子四次响应下界.md) · [计入十六个有界门户重双重态与净弱矢量，余量仍大于 56.51](replay/十六个重双重态及轻弱矢量对高动量希格斯四次响应的补偿界.md) · [全背景稳定时，任意非对易的线性质量平方混合也保持这一补偿界](replay/全背景稳定的混合玻色质量仍受同一门户补偿界约束.md) · [第 11431 枚三线校准的物理能窗及十八重双重态的补偿界](replay/第11431枚零点的三线校准将夸克四次响应放入书中大统一能窗.md) · [手征伴侣的精确行列式给出全正动量定号和整个大统一能窗的积分界](replay/三射线手征夸克在每个正动量都有定号的四次响应余量.md) · [四个有限希格斯背景消去可重整化反项，夸克有限差在所有正动量定号](replay/四个希格斯背景的有限差消去可重整化反项.md) |
| 伴侣也能与希格斯耦合时，一圈夸克余量还必定同号吗？ | 一对有规范容许镜像顶角的矢量样重夸克已可在整个阈值开区间翻转四次系数。四个固定背景也给相反的有限差。单个重通道有全动量非负的质量比与相位充要条件。 | [两种读数与完整条件](replay/镜像汤川顶角使重夸克阈值附近的一圈四次响应变号.md) · [第 11431 枚实际零点、两个夸克部门的极点见证](replay/第11431枚零点的极点镜像顶角翻转两个夸克部门的有限背景响应.md) · [整段统一能窗内任意复耦合的正下界](replay/两份真实夸克重谱的极点镜像顶角在整段统一能窗有正的四次余量.md) |
| 任意质量和顶角不能同时对角化时，在哪个能段仍有普适正响应？ | 质量范数与动量之比至多 √2−1 时，实标量给四次响应的普适锐下界。第 11431 枚零点匹配轻顶底盒后，即使两个伴侣顶角矩阵任意，原场表在 2×10¹⁶ 至 10¹⁷ GeV 的一圈余量仍超过 4755.54。 | [锐系数的矩阵证明与高能窗](replay/一般非对易汤川顶角在高动量的锐四次下界与伴侣不敏感的统一能窗.md) |
| 实际谱的低能负贡献能否抹去任意镜像顶角的整窗约束？ | 在第 11431 枚零点，左右重谱分离使上、下型的整窗夸克四次系数各自控制任意原始与镜像矩阵的四次迹。归一剖面匹配轻顶底盒时，含规定玻色项及三轻代扣除后的全窗余量超过 2371.51。 | [十六个手征迹项与整个物理能窗](replay/实际左右重谱的分离使任意镜像夸克顶角在完整统一能窗仍有正余量.md) · [四个有限背景的可重整化反项消去与严格负余量](replay/任意镜像夸克顶角在统一高能子窗的四背景余量严格为负.md) · [稳定三次混合的正门户预算与任意场数的树级散射排除](replay/有限背景标量响应的上界只计希格斯门户的正方向.md) |
| 匹配顶底轻盒所需的大公共汤川是否允许在同一高能窗把整塔当作小修正？ | 第 11431 枚零点下，两个夸克部门的一圈吸收部除以类时动量平方大于 109.92。仅此谱窗对三处欧氏相关函数的二差除以基准动量平方就超过 6.208。 | [整塔二粒子割及质量、波函数减法无关的读数](replay/顶底轻盒匹配使同一高能窗的希格斯夸克割超过裸动能.md) · [三站插值与异高度味谱检验：969 组三站中仅 15 组通过八枚零点的乘积条件](replay/三边界站能低代价插值六味但上型质量乘积在邻窗失配.md) · [加极点后的六种四站选择给出逐高度的双字符面积比](replay/三边界站能低代价插值六味但上型质量乘积在邻窗失配.md#在三循环轨道之外加入极点) |
| 真实的轻子混合容许两个质量部门同时多接近壳三循环？ | 用 NuFIT 6.0 两种质量序、两个大气样本的三标准差投影。按各自平方质量跨度归一，带电与中性部门距同一三循环平均的算子范数之和大于 0.46039，至少一项超过 0.23019。 | [振荡混合、共同旋转与有理误差界](replay/实际轻子混合要求带电或中性部门显著偏离共同三循环.md) |
| 四维边在十九站各选一个色酉矩阵，可以无损搬运全部三代轻态吗？ | 对给定纯色背景，同高度的稳定群是共同对角环面。从 2346312 窗搬到 2346314 窗，至少一个单位轻态进入重空间的概率超过 0.912%。 | [两窗的色输运与九维轻核区间验证](replay/两个零点窗的逐站色输运无法无损搬运全部三代轻态.md) · [连续三十二次投影的轻态概率损失下界](replay/连续三十二步零点输运的三代轻态概率损失.md) · [相干连续扫高与有限中点细分的轻态保护](replay/连续扫过三十三枚真实零点的三色轻态有统一绝热保护界.md) · [任意相干作用逐窗跟踪所需的跨站生成元积分](replay/三十三枚真实零点的轻态跟踪需要非零的跨站生成元积分.md) · [在 51 条原边上精确平行输运的构造](replay/原壳五十一条边足以精确平行输运三色九维轻空间.md) · [局域伴侣作用与极点势的相对相位](replay/原删行块的局域伴侣约束实现平行输运但容许可辨别的极点势.md) · [混合电场高斯方程选出的九维相对相位](replay/原壳混合电场的高斯方程选出三色轻输运的总相位.md) · [填满九个轻态后的自洽色荷反馈](replay/九个轻态占满时的高斯反馈由两条独立色荷密度决定.md) |
| 每色只占一个轻态时，平均色荷产生的电场偏好哪种字符占据？ | 在连续高度与 33 枚零点等权两种取样中，27 个纯字符组合都以 (2,1,1) 为唯一最低者。允许固定混合概率后，唯一极小值位于三份单纯形内部，低于最佳纯字符反馈的 1/21。 | [字符比例与高斯反馈的全局极小值](replay/三色各占一个轻态时固定字符概率的电场反馈极小值.md) |
| 在完整站点空间保留色荷涨落，还选中同一字符吗？ | 平方两个对角色荷后再压缩，33 枚零点等权的纯字符积态最低者变为 (2,1,2)。在每一枚零点允许任意三色纠缠，最低本征值均在 (0.049,0.055)。 | [量子电荷平方与谱界](replay/站点量子色荷平方改变三色轻态的字符排序.md) |
| 加入其余六个色方向的费米交换后，轻空间基态能否一路保持同一字符？ | 八方向量子库仑项在 33 枚实际零点等权下以 (2,2,2) 为最低纯字符积态。全轻空间的基态字符在至少九个相邻零点区间内发生交叉，原三循环对称给出精确跃迁选择定则。 | [根格林函数与九个基态交叉区间](replay/八种量子色荷使实际零点带出现九个受三循环保护的基态交叉区间.md) · [十个区间内已定位 11 个横截交叉，两端字符相同的区间藏有一对相反陈数](replay/一条原电场边打开两枚实际零点之间的基态交叉.md) |
| 原 27 维轻空间已经含有严格的全局色单态吗？ | 沿极点辐边建立共用色标架后，在整条高度带上，任意轻态投影为全局色单态的概率都严格处于 10⁻¹²/6 和 0.998 之间。两种保持三循环的原边输运树均给 27 维单态像，33 枚零点有 20 枚的基态字符依树而变。直达树和绕行树分别有 10、20 对相邻端点强制交叉。 | [三色调和轻核、轨道对称化与区间上下界](replay/极点标架中的全局色单态投影把全部三色轻态送出原轻空间.md) |
| 把原边量子化并逐站施加 Gauss 约束，三静源通量应走哪条路？ | 纯电格点模型中，基态能量为基本表示 Casimir 乘最短连接树的逆电导长度及共同电能系数。三边界源有三个等能的两边树。全部 529 个三角面采用同权弱磁作用时，全物理谱选出唯一平凡字符基态，有显式第一谱隙。 | [所有 1330 个三静源位置的解析公式与重放](replay/逐站高斯约束下三个静色源的最低纯电能由最短连接树决定.md) · [原边三步跃迁隔离三个字符各一份的复合态低带，小磁作用下仍有显式第三谱隙](replay/逐站高斯约束下三个静色源的最低纯电能由最短连接树决定.md#三个可动费米子与物质动能的低带) · [恢复自旋和弱同位旋后的 60 态表示及闭壳弱中心约束](replay/逐站高斯约束下三个静色源的最低纯电能由最短连接树决定.md#恢复自旋和弱同位旋后三个轨道携带哪些表示) · [色弱超荷均逐站量子化后，四种全局规范群共用六态低带，纯电隙分成四值](replay/逐站高斯约束下三个静色源的最低纯电能由最短连接树决定.md#加入量子超荷后四种全局规范群的谱在哪一层分开) · [两个共轭轨道严格等能，磁通量约束劈裂；六态的内部展宽在极弱动能处由七阶搬运决定](replay/逐站高斯约束下三个静色源的最低纯电能由最短连接树决定.md#三个轨道能否给出三个不同的能量) · [相同的完整外尔二次迹和唯一平坦真空：外尔迹磁面的共轭劈裂为八阶，另一正磁面为十一阶](replay/逐站高斯约束下三个静色源的最低纯电能由最短连接树决定.md#在同一外尔二次迹下比较两种完整规范磁面) · [在全局商群上，九个二、四阶局域矩唯一确定整个正外尔迹磁面](replay/一代外尔迹的四阶局域数据唯一确定正角色磁面.md) · [重旋量诱导的几何磁面与共同钟；有限行列式在两个实际高度各自区分全商六种手征候选](replay/重旋量行列式诱导的三角磁面与共同超荷钟.md) |
| 同一原边给物质场的动能增大时，九段交叉如何变化？ | 相对系数从 0 到 1/1000，原九段各保留至少一次基态交叉。系数达到 1/100 后，33 枚零点处的基态全属平凡字符。固定其中任一高度，在两个系数界之间必有一次跨字符基态简并。系数达到 1/2，首末零点之间的整个连续高度带基态唯一，且有统一正谱隙。 | [连续系数区间的证书与模型归一化](replay/原边物质动能改变三十三枚零点处的基态字符.md) |
| 在平坦场上把物质动能校准到指定的任意有限阶，能预言弯曲壳上的基态吗？ | 两种正的局域边作用可满足相同标定。一种保留九段交叉，另一种在整带的第一谱隙大于 1.46。在首枚零点，同一对积态的能差分别小于 0.01389 和大于 13.23。 | [有限阶匹配的构造与有限曲率的鉴别读数](replay/有限阶弱场标定容许弯曲壳上不同的基态交叉.md) |
| 九个轻态何时共用同一个四维传播度量？ | 在两个实际零点闭窗上，固定对角色输运、三射线边界与逐站正动能，四方向的站点权重成比例是轻 Weyl 主符号共享度量的充要条件。只加倍一个站的时间权重就可破坏这一条件，同时保持椭圆同伦类。 | [主符号判据与闭窗检验](replay/九个轻态共用四维Weyl度量的十九站动能判据.md) |
| 全壳同弦长的时间动能可以辨认中性味相位吗？ | 旋转对称使两份 CP 相反的质量模型在所有正动量、全部同弦长源设置下读数相同。标记一个固定站，在六个实际零点闭窗内，三个全壳弦长与六个接触弦长就覆盖全部三味厄米方向。 | [全动量共轭反例和单站标记的区间证书](replay/同弦长动能的全动量共轭反例与单站标记的九个读数方向.md) · [保留同站局部性并对十九站等权求配分和，六窗均区分这对共轭模型](replay/十九站等权的局部配分函数在六个零点窗区分共轭中性质量.md) |
| 六个马约拉纳元都非零时，全部径向质量谱能否确定电子味的轻子数破坏传播？ | 对任意已知互异正汤川斜率，有两支全径向等谱模型。实例中电子有效质量平方相差 9/5 倍，在每一个正欧氏动量的完整电子传播强度都严格不同，轻子 CP 三重积亦不同。 | [等谱开集、电子传播与轻子 CP 的符号复算](replay/全部径向质量谱相同的三代模型有不同的电子轻子数破坏传播.md) · [两处带复相位的味传播足以反演任意马约拉纳块；已知一个总迹时可选一个稳定读数](replay/两处味分辨的轻子数破坏传播精确确定完整马约拉纳矩阵.md) · [单动量、两条相干制备射线的 22 个强度足以重建到公共相位](replay/单个正欧氏动量的二十二个相干强度可辨认三代马约拉纳块.md) · [两端独立选择九种双味态，45 个强度给出直到质量矩阵的误差界](replay/九种双味制备给出三代马约拉纳反演的强度误差界.md) · [十九站轻子闭路可精确给出稳定反演所需的相对相位](replay/十九站闭路提供轻子双味制备所需的四分之一圈相位.md) · [六个实际零点窗上同一组十二条原边足以辨认三射线轻空间的对称传播](replay/三射线轻空间上的十二条原边可稳定辨认对称传播.md) · [独立调节边时间动能时，任一正动量的同一行列式响应就能反演质量](replay/分边时间动能的单动量响应同时给出正规传播与马约拉纳质量.md) · [一个动量同时确定未知满秩 Dirac 块与任意秩 Majorana 块到惰性基](replay/一个正动量的活跃传播同时确定未知的狄拉克与马约拉纳质量.md) |
| 三代非零马约拉纳质量的 CP 性质能否从无标签径向迹辨认？ | 在有序互异的中微子汤川奇异基中，指定一个非对角零元、其余独立元非零且矩阵满秩。任意四处正径向值的完整迹给出两相位到同时共轭，并判定该质量项的 CP。只用三处公共斜率会把中性谱误认作带电。 | [四处径向、复相位与有限反例](replay/一代有限狄拉克谱辨认汤川模长所需的最高次数.md#三代非零马约拉纳块在四个径向背景上的相位读数) |
| 若三项规范迹还须跨高度保持 5/3:1:1，三代最少需要多少轨道副本？ | 在五类外尔场的壳代数表示内，三高度的谱权矩阵可逆，迫使每个扇区独立满足两条迹关系。允许未用的零传播态时最少四个轨道副本，全部外尔态均参与时最少九个，只余两种互换分配。 | [外尔分块计数与前向登记](replay/十九站磁传播嵌入三代规范场纤维所需的多重态.md#完整外尔场同时承担三支刚度时的重数) |
| 增加外尔重数能让普通谱迹达到新二十四枚的高能交汇吗？ | 五个编号允许高能物理解，两个预登记外尔分配均漏掉五个。每个编号的高能共同逆耦合上界还低于三个扇区源标定比的最小值，排除所有非负扇区系数。 | [前向结果与逐点凸组合下界](replay/十九站磁传播嵌入三代规范场纤维所需的多重态.md#二十四枚留出中的五个高能正例排除全部非负扇区普通迹) |
| 每个三循环扇区独立选择非负多项式平方权，拟合十二个高能窗口最低须几次振幅？ | 三枚实际零点给出的三个正定对偶矩阵排除任意多个二次振幅平方之和。每扇区一个三次振幅即可在十二枚上全给唯一高能解。冻结后在新二十四枚的五个正例中命中两个，中点常量命中四个。 | [最低次数、整数系数与留出登记](replay/十二个高能窗口所需的最低壳传播振幅次数.md) |
| 按五种真实超荷传播，再用共同的热谱权归一，能保住色弱裸迹相等吗？ | 连续二十四枚偶号输入均严格有色响应大于弱响应，适用于每个正热时间及其任意非负混合。另一项超荷组合在二十二枚上始终为正，另两枚发生翻号。即使五个场分开重标，任一共同正热时间在两枚高能正例上都无法同时恢复裸迹比。允许两个热时间与独立场重标则可配平两处。冻结后十二枚均失配，前三枚已排除对此混合重新配权。 | [逐场超荷、全热时间证明与有限扭转读数](replay/按超荷传播的外尔场与规范谱迹的严格次序.md) |
| 三个自由 Weyl 锥在弱联络中保持怎样的零集？ | 对指定四面体常联络，强度满足严格三角不等式时每锥有一张陈数二的零模球面，最大强度超过另两项之和时有两张各陈数一的球面。三个分裂阈值同向移动；在 $a=b=1,c=2+8t^2/5$，中心锥已分裂、两个外锥各保留一张。弱双重态共见四张球面，低奇异值动量体积按二次幂缩放。 | [五步核、两种零集与第一陈数](replay/五步重叠核的非中心弱联络与零模球面.md) |
| 可以直接从规范闭路读出每个自由锥有几张零模球面吗？ | 对平移不变、满秩、远离临界等式的弱 $SU(2)$ 联络，十个同基点方环的迹给出有限符号判据。生成元方向若在固定范数球面均匀，一张与两张的比例为 $8/27$ 与 $19/27$。 | [方环判据、相同总作用的反例与方向测度](replay/五步弱联络的方环读数与零模球面分类.md) |
| 原壳的两条钟边怎样改变五步核的零点？ | 第 35 至 58 枚实际零点的钟角，沿两条既有弧的法向作最短旋转，在指定交换子接线上，每个自由锥有两个距离为一阶、直径为二阶的小零模球面。这 24 个背景各自在原钟完全开启时均有光滑二维零模片。接入两个自由右手单态，两桥范数均不超过 0.00009607 时仍有非孤立零点；原格点等幅常数桥取 1/16 或 2 时，24 个背景都各有光滑二维零模片；幅度 2 在单位规范背景给全谱等隙。 | [壳钟、五步接线及 144 个节点的横向修正](replay/五步弱联络的方环读数与零模球面分类.md#把十九站壳的两只零点钟接到五步核上) |
| 在同一原钟背景上，任意连续汤川桥能使全部动量有隙吗？ | 第 39 枚零点、指定五链接线及左手 Wilson 质量 139/40 给出横截第一陈数绝对值一。接两个自由右手单态时，每种连续桥都在同一动量球面上留下零模。允许两个单态各取任意固定阿贝尔相位和 Wilson 质量，十七张预定球面中仍有一张对所有桥成立。 | [横截陈数与右手投影](replay/五步弱联络的方环读数与零模球面分类.md#第-39-枚零点的横截陈数与连续汤川桥) · [原八阶核的区间重放](replay/ch39-wilson-transverse-chern.py) |
| 让右手也取任意两只齐次弱钟，哪些接线允许桥在全部共同有隙动量上消除零模？ | 第 39 枚实际钟背景下，两手均用同一种逆链与逆交换子接法，右手允许任意两只 $SU(2)$ 钟和实 Wilson 质量。可行恰要求右手质量等于 139/40，两只有序钟与左手同时酉共轭。对齐后桥幅度二使全谱等于二。任意周期格上逐站选择电荷线，右手输运在五方向上的平均转换概率仍大于 0.00090958883。 | [七个横截点、三条半迹与唯一性](replay/七个横截点决定右手的两只弱钟与威尔逊质量.md) · [七阶子式的区间证书](replay/ch39-weyl-right-clock-rigidity.py) |
| 右手场在弱规范变换下取单态时，怎样用希格斯场产生所需的镜像输运？ | 一个在零希格斯处连续的两站点酉跃迁，在指定均匀希格斯上精确复现第 39 枚的五条原链。对整个弱群，其与镜像输运的最大范数差必为二。两只实际钟各连走七次时，分别产生约 0.17773 和 0.01415 的合并链差异。用等权五链动能和四次势，在每边至少十点的等边周期格，任意钟角都有一个标量全局极小态，能用同一正则化希格斯标架实现镜像。 | [希格斯诱导的跃迁与全群限制](replay/希格斯场诱导两只镜像弱钟的局域输运.md) |
| 加入希格斯与费米子后，原两弧所定的弱转轴是否被联合极小值选中？ | 第 39 枚、四边等长的任意有限周期格，在指定希格斯诱导的镜像跃迁下，每个背景都有标量极小态同时使归一化费米子行列式的模为一。单位方环刚度时原轴比平行轴的联合每胞作用至少高 0.01226181908，一点周期格取到锐下界；任意非负费米子副本权均成立。 | [三项联合极小与全体边长的锐差](replay/希格斯场诱导两只镜像弱钟的局域输运.md#规范希格斯与费米子行列式共同选择转轴) |
| 原十九站的哪些闭路能选中两弧所定的夹角？ | 在第 39 枚的一点周期格，非负权的四步以内闭路都只给凹作用；保留原自旋符号的五边形与三角形可以调到原角。固定两权后两个其他零点出现反向偏差。同一高度上一点格与每边十三点格所需的每胞斜率相差 0.00012058175，任何与格尺寸无关的光滑取向势都不能使两者同时平衡。 | [最短闭路、力矩与格尺寸](replay/十九站壳的五边取向作用与有限格力矩.md) |
| 完整十九站壳的玻色场能动态稳定原夹角吗？ | 保留原站点势、135 条边和荷一自旋，计算双重态完整行列式。在第 39、87、88 枚的原角处，所有非负质量平方都给负曲率。第 39 枚一点格用三份单位权玻色双重态可调平一阶导数，此时原角仍为严格极大点。放开行列式正负权与全部质量，稳定该点所需的总绝对权下确界约 1452.3076；三高度同时驻定约需 59687.9088。 | [全质量系数、统计权重与有限外部格](replay/十九站壳的五边取向作用与有限格力矩.md#整个十九站传播的高斯行列式) |
| 原十二条钟边的一阶费米场能与十九站玻色场共同选定弧轴吗？ | 一阶边站行列式在原角给正曲率。允许两类场任意非负副本、各自任意质量以及费米子两类钟边独立正电导，跨第 39、87 枚共用这些参数时，至少一个一点周期格的取向斜率残差大于 0.03617023。 | [两高度的同一分离不等式](replay/十九站壳的五边取向作用与有限格力矩.md#用十二条钟边的一阶费米场检验同一平衡条件) |
| 再允许所有 135 条原边上的一阶费米传播，需要多少整数场副本？ | 在含站点势的玻色场、全边与十二钟边的两种一阶费米场中，对第 39、87、88 枚共用参数，一点周期格同时使原角严格局部稳定的最少份数恰为 1204。冻结三种质量后，在第 130 至 200 枚中适用同一极小态公式的六枚上全部失配，原角斜率四正两负。九高度全部重新选质量时，共同驻定所需总权超过 $5.1714\times10^{13}$；有效参数均不超过 1000 时任意份数都不足。 | [整数下界与三高度的精确质量盒](replay/十九站壳的五边取向作用与有限格力矩.md#接回全部原边时三高度稳定所需的最少整数份数) |
| 有没有可以直接点名的零点，使任何非负场数与质量选择都无法共同驻定？ | 第 87、160、169、170 枚中至少一处的原角斜率绝对值超过 0.00028602482153075，即使三类场的质量和总权均无上界。删去其中任意一枚，其余三枚都有正实权的精确驻定解。 | [四高度可达半空间与逐个删点见证](replay/十九站壳的五边取向作用与有限格力矩.md#四枚实际零点排除全部非负质量谱) |
| 选轴的弱双重态怎样进入三支规范迹？二次匹配能确定色表示吗？ | 逐份色三重态方案与用色六维替换的方案分别新添 969396、452396 个复分量，三支平坦二次极化完全相同。对两个已冻结的质量层，再匹配一次单胞色四阶导数，迫使带色分量属于基本或反基本三重态。采用标准模型中心商时，逐层三支二次迹相等还固定了弱双重态与色三重态的绝对超荷为 1/2、1/3，全单态为零。任何改取更大绝对荷的方案至少偏离 3/5。若每个重色多重态只计一份左手 Weyl 场，该层三次色迹的最小绝对值为 6。 | [两种迹补全与四阶色探针](replay/十九站壳的五边取向作用与有限格力矩.md#选轴物质能否同时保持三支规范迹) |
| 外尔平行输运能识别全局规范群吗？哪些额外闭路能在所有零点上辨认中心通量？ | 135 条原边上的同一套外尔矩阵，在直积群中有 $6^{117}$ 种规范不等价提升。若较小商允许最小纯超荷探针，每条定向闭路读一个实数，已知高度选路恰需 117 次；路径提前固定并要求跨全部实际零点有一致误差余量时，恰需 119 次。 | [中心核、两钟下界与固定闭路构造](replay/十九站主联络的中心提升与闭路读数.md) · [两个实际高度的恢复](replay/ch39-center-lift-loop-count.py) · [量子纯电链中，以既有四体分站概率读取三种额外扇区的最低能量与低温系数](replay/十九站主联络的中心提升与闭路读数.md#用原有物质的分站概率读出全局形式) · [一次原探针跃迁的三条吸收线与有限温度下四商的谱权次序](replay/十九站主联络的中心提升与闭路读数.md#一次弱探针跃迁怎样读出带内吸收线) |
| 用 323132 个传播场校准原轴后，同一物质对弱规范作用的反馈有多大？ | 在平坦十六点格的四个非零横向波矢上，物质极化除以原方环二次读数从约 733.7 万降至 55.84 万，轻玻色的常动量贡献解释该规模。用一个局域方环刚度匹配所有四项时，最坏余差大于 338.9 万。第一向改反周期后四项约 149、16、−38、−60。固定选轴谱的大体积长波贡献严格超过 275 个单位方环刚度，边界扭角的影响消失。单份场的小质量平方对数系数为 $1/(24\pi^2\sqrt5)$。 | [同谱的弱规范二阶响应与有限体积来源](replay/十九站壳的五边取向作用与有限格力矩.md#固定选轴物质在弱规范场上的代价) |
| 两支最低动量相交，原希格斯四次势会把它们混合吗？ | 十六点格的交点恰有四态，分属两对相反动量。两支同时占据会付出至少 $0.03627414 AB$ 的额外每胞四次能量，$A,B$ 为两支强度。单支在线性阶不给出混合波矢的链流。允许原第二钟角变分时，两支每胞标量作用的导数相差 1.38578757。外加携带动量差的标量调制可打开二次谱隙。 | [四个动量、锐混合成本与平移选择规则](replay/十九站壳的五边取向作用与有限格力矩.md#交叉处的希格斯场能否自行混合两个动量模) |
| 在十六点格上用固定的解析反馈，能让全部实际高度保住原轴吗？ | 希格斯最低能动量在两个正面积的相位窗换支。任何跨这两窗实解析的附加力矩，都使全部正零点中下相对密度至少 49/16384 的输入失去原角局部极小。涵盖有限条正质量的原链与加长物质链及任意实权。若只要求交叉处的力矩连续，仍有正密度的实际零点残差超过 0.08537371479。第 54382、6448 枚分处两支，跨两点同时平衡需相位 Lipschitz 常数大于 16.049。使用原五链的玻色与边站费米整数副本时，两点同时驻定所需的最少副本数恰为 323132。固定该谱，整数刚度 892 首次使两处都严格局部稳定，转至第 19583、39 枚则残差一正一负。 | [两个相位窗、动量竞争与零点密度](replay/十九站壳的五边取向作用与有限格力矩.md#十六点格的动量换支排除统一的解析力矩) |
| 可以让新增场在每一枚零点的单胞上相消，又在大格补回力矩吗？ | 沿原第一、三格方向连续跳跃，弱字恰为单位，空间位移保留。分别延长第一或第二条链，配对加长链费米与直链玻色，同质量时任意单胞角斜率精确相消。两种配对的正实权可同时保住第 39 枚十三点格并补回十六点的一阶力矩。使两处都严格局部稳定的最小整数刚度为 195，另四个格尺寸的斜率三正一负。 | [三步路径与两格的实权见证](replay/十九站壳的五边取向作用与有限格力矩.md#在单胞相同的链输运可在大格上产生不同反馈) |
| 跨高度固定整个五链传播谱，能否同时保持单胞原轴并修复较大格？ | 单胞核只有一个二重能量。原作用所需的斜率有第二个独立读数，任何固定连续单能量响应的精确驻定零点密度均为零。加上已选轴的三角平方后，若要保住正密度的单胞驻点，则五链玻色与费米质量谱须逐质量抵消，在第 39 枚的十六点格也给零力矩。可含连续质量谱。 | [单胞两读数的满秩、质量谱唯一性与十六点冲突](replay/十九站壳的五边取向作用与有限格力矩.md#单胞的一个谱读数能否决定取向力矩) |
| 使新增物质沿四维格全部五条链传播，能补回十六点格缺少的力矩吗？ | 第 39 枚，任意质量的单份玻色场在十三、十六点格均给负斜率。同核费米场的任意非负质量谱在两格至少一处余差超过 0.08344957。两种统计共用时，12500 份费米与 20000 份玻色配两种正质量使两格严格局部稳定。冻结后，预定的十四、十五、十七、二十点格全部给正斜率。六格同时重新选取两种统计的全部质量与权重，驻定所需的总权下确界在 463256745 与 466974377 之间。 | [全质量谱测度与两种统计的区间根](replay/十九站壳的五边取向作用与有限格力矩.md#让新增物质在整个四维五链格上传播) |
| 一点格的候选作用如何适配格尺寸？ | 取第一只钟在有限周期链上最近邻传播的最高本征值，就能精确补足第 39 枚的一点与十三点格力矩差。刚度 32 在每边 1 至 13 点时全域唯一选中原角，十四点格仍局部稳定，但平行轴的每胞作用已低 0.001724841046。十四点恢复全局唯一的最小整数刚度恰为 53。十六点首次出现一阶失配，十六至二十八点任意正刚度均不能使原角驻定。 | [有限链本征值与十四点的动量间隙](replay/十九站壳的五边取向作用与有限格力矩.md#让首只钟沿有限周期链传播) |
| 原壳上哪一个额外读数能恢复弧轴方向，并与一点格已有作用相容？ | 荷一标量三角 $(0,2,7)$ 给出两钟相位差，联合弱半迹读出有符号的正弦积。按单胞力矩设计的一个非负平方，在整个非退化镜像分支唯一选中原有向弧角。这个处方的最小整数刚度为 32，第 39 枚十三点格仍有斜率差。 | [三角读数、精确能量差与刚度门槛](replay/十九站壳的五边取向作用与有限格力矩.md#一条原壳标量三角可以恢复有向轴) |
| 只通过两只弱钟接收取向信息，能分辨原弧法轴的正反吗？ | 相位反射交换正负取向，分支内对正向的严格偏好至多覆盖半数实际零点（半代数作用）。以原弧内积平方为系数的三次混合迹作用达到半数，几乎每枚都精确选中角度大小。混合迹至多二次且系数为两钟半迹的有理函数时，唯一极小精确选中该大小的密度为零。 | [相位配对与最低三次构造](replay/十九站壳的五边取向作用与有限格力矩.md#两只弱钟能否分辨弧法轴的正反) |
| 跨所有高度固定任意有限份这三类场，原弧角能在多少实际零点驻定？ | 在一点周期格的镜像标量分支，精确驻定的正零点相对密度为零，允许任意固定质量和实权。三类各限一种质量时，存在至多七枚适用零点，使任何重选的三种质量及权重都至少失配一次。 | [有限 Laurent 次数、真实零点计数与有限见证](replay/十九站壳的五边取向作用与有限格力矩.md#固定有限场谱能在多少实际零点选中原角) |
| 能否用一个共同的站点汤川幅度给所有原钟背景打开质量隙？ | 两个自由右手弱单态共用等幅正桥时，每个强度都在七个指明的实际背景中至少留下一个动量零模。36 个有理区间覆盖全部正强度。以 724 钟为本征轴，两幅度可独立变化；在比值从 1/40 到 40 的整个连续区域，13 个背景中总有至少一个保留零模。 | [成对动量平面、实行列式与全强度排除](replay/五步弱联络的方环读数与零模球面分类.md#任何共同的正桥幅度都留下零模) · [两幅度的连续区域](replay/五步弱联络的方环读数与零模球面分类.md#两条正幅度独立变化的连续区域) |
| 同一组零点钟也供规范场和希格斯使用时，原转轴会被选中吗？ | 等刚度 Wilson 作用沿两轴对齐方向严格下降。原壳转轴给 24 高度的希格斯带底均带来正成本，第 43、57 枚用任何共同质量反项都余下超过 0.13915290 个跃迁平方质量单位。 | [原钟角的作用与最低带界](replay/五步弱联络的方环读数与零模球面分类.md#同一联络的规范作用与希格斯动能) |
| 按五种超荷在十九站传播，一整代额外费米子能消去约 3.664 的三线缺口吗？ | 任意钟相位下，原塔的一圈下移至多 0.55720。加一条弱闭路能在单背景过零，24 个背景最佳共同刚度仍余 0.021255 以上。有限四维环面的同一行列式可同时检验绕回权与规范读数。 | [一整代矢量型费米子的一圈极化在全部正减法窗都增大三线缺口](replay/按超荷传播的外尔场与规范谱迹的严格次序.md#五种超荷传播贡献的实际费米子极化将三线缺口推向哪一侧) · [遍及所有钟边相位的单份整塔下降界与剩余缺口](replay/按超荷传播的外尔场与规范谱迹的严格次序.md#任意零点相位能否使一份整塔闭合缺口) · [弱中心反周期闭路的单高度根与二十四高度共用刚度的剩余误差](replay/按超荷传播的外尔场与规范谱迹的严格次序.md#一条弱中心闭路能否同时修复多个高度的缺口) · [弱联络群平均的严格剩余缺口与两个有限中心态](replay/按超荷传播的外尔场与规范谱迹的严格次序.md#对弱联络作群平均会选出所需的质量分裂吗) · [同一费米子行列式加权后的有限中心读数](replay/按超荷传播的外尔场与规范谱迹的严格次序.md#两个中心态的权若由同一费米子质量决定) · [同一有限固有时间作用的制备权和二阶规范响应](replay/按超荷传播的外尔场与规范谱迹的严格次序.md#用同一有限固有时间作用生成绕回权与极化) · [有限四维环面的同一行列式、全部自旋结构及两处非零动量](replay/按超荷传播的外尔场与规范谱迹的严格次序.md#在一个有限四维环面上同时测量零源权与横向电流) |
| 让同一条弱闭路作用在希格斯上，能同时配平规范响应和绝对质量吗？ | 十八条原辐边允许新增项保留一个平行双重态。恢复全壳荷三动能后，即使两枚零点分别配平规范，再加同一质量反项，至少一处仍余大于 0.27077 倍公共平方质量单位的误差。 | [同一闭路配平规范响应所需的希格斯平方质量](replay/按超荷传播的外尔场与规范谱迹的严格次序.md#同一闭路配平规范响应时付出多少希格斯平方质量) · [完整色、弱、超荷中心的希格斯保护条件与质量代价](replay/按超荷传播的外尔场与规范谱迹的严格次序.md#加入色中心与超荷后能否保护希格斯) · [以原十八辐边保留一个希格斯轮廓并检验三线配平](replay/按超荷传播的外尔场与规范谱迹的严格次序.md#在原辐边上保留一个希格斯轮廓) · [全壳动能与共同反项的两高度检验](replay/按超荷传播的外尔场与规范谱迹的严格次序.md#加回全壳协变动能以后最低希格斯模有多轻) · [任意保持平行轮廓的正修正，其 24 高度最佳精度](replay/按超荷传播的外尔场与规范谱迹的严格次序.md#任意正质量修正保留同一平行轮廓时的最佳精度) · [改接一条原辐边时能在 24 高度达到共同质量的 12 种树](replay/按超荷传播的外尔场与规范谱迹的严格次序.md#改接一条原辐边能否恢复跨高度的共同质量) · [十二种树共用规范与希格斯刚度的两高度检验](replay/按超荷传播的外尔场与规范谱迹的严格次序.md#十二种接线能否用同一刚度同时处理规范与希格斯) · [保持三循环的 70 种改接树及两种希格斯候选的联合检验](replay/按超荷传播的外尔场与规范谱迹的严格次序.md#同时改接三条轮换等价的辐边) |
| 五种外尔场若有同一平均热时间，要保住两个高度的裸规范迹比，场的分布必须相差多少？ | 在指定时间窗与 2346276、2346290 上，任意事件的五场概率彼此支配所需最小倍率介于 18.769 与 18.771。冻结达到上界的测度，原批其余 22 枚的两个规范迹差全部严格非零。放开五场的全部热时间分布和总权后，特选四个高度仍排除配平，任意三处均可配平；四处也排除全部非负预解式混合。改用三射线手征算子的十六个重平方质量时，三个指定高度就能排除全部上述场权，任意两个仍可配平。 | [连续下界、正测度与跨高度复算](replay/按超荷传播的外尔场与规范谱迹的严格次序.md#五场平均热时间相同时裸迹配平需要多大的分布差异) · [十六重质量块的三高度分界](replay/三射线十六重平方质量的三高度热迹分离.md) |
| 哪组读数能区别十九站磁拉普拉斯与三射线的重质量谱？ | 同三个实际零点上，等权五场的一圈带号极化随动量平方严格反向变化。容许任意最高 $d$ 次局域项时，最少需要 $d+2$ 个动量。用同一质量源，有限固有时带的牛顿混合响应也给出相反符号。最少十二份等权完整多重态可把导数改作四种有限质量配置的曲率差。 | [十六重质量块的三高度分界](replay/三射线十六重平方质量的三高度热迹分离.md) · [有限高动量的行列式误差界](replay/三射线十六重平方质量的三高度热迹分离.md#有限高动量上的行列式读数和误差) · [四高度的类空真空极化](replay/四个零点的费米子真空极化对类空动量的响应.md) · [有限质量改动的引力读数](replay/ch39-twelve-copy-curvature.py) |
| 原十九站上生成同一质量源，需要多长的路径和怎样的测量精度？ | 在极点取有理权。有限阶相位的最长路径最少 120 步，五路总绝对权为 23/24。允许一般静态代数相位时最少四步，独立闭路误差的最小放大率超过 63 万亿。 | [五条有限阶闭路](replay/ch39-shell-casimir-mass-source.py) · [四步与误差锐界](replay/ch39-four-step-casimir-source.py) |
| 可分割的正概率传播怎样同时生成五场的质量源？ | 十二阶相位群的一步、半正定一步和连续时间对称跳跃，最大倍率分别为 1、1/2 和 0.48935688187…。加入八步原壳相位可达 0.49996260255…，任意圆周对称跳跃均低于 0.499963。若两探针共用一套跳率，只改整数绕数，十二阶群给零倍率，四步原壳相位的一绕与两绕可达 1/20。 | [连续时间最大倍率](replay/ch39-cyclic-casimir-semigroups.py) · [最优连续传播对荷五的留出预测](replay/ch39-cyclic-charge-five.py) · [原壳达到与圆周上界](replay/ch39-shell-angle-casimir-jump.py) · [同一生成元的两种绕数](replay/ch39-one-generator-two-windings.py) |
| 直接沿十九站原边传播，荷一的两绕减一绕最早何时能为负？ | 取一步 $I-L/36$，任意两钟相位在第 3 至 11 步严格为正，第 396 个零点在第 12 步为负。六个已用高度在所有正热时间和所有整数步数上均排除五场目标方向的非负混合。 | [全相位证明与六高度的适用范围](replay/三射线十六重平方质量的三高度热迹分离.md#原十九站逐边传播的最早负读数) · [复算](replay/ch39-native-winding-heat-order.py) |
| 保留原边传播，只改变探针的起点，能读出五场方向吗？ | 第 2346228 个零点上，任意单站的经典概率混合在每个步数和热时间均排除目标。用同一份两站相干制备，一步可精确得到五场方向，倍率上限约 0.00640975926。固定制备跨所有实际零点，能保证的最优倍率降至 $1.43195\times10^{-7}$，静态边已达到。前 44 枚零点给出上界，并迫使固定实制备在静态边含有负的相干项。六个已用高度即使分别调中性原壳的制备时长也全部排除。 | [制备、逐站排除与倍率上下界](replay/三射线十六重平方质量的三高度热迹分离.md#原壳传播如何区别起点概率与两站干涉) · [逐站与相干制备复算](replay/ch39-native-winding-preparation.py) · [跨高度上界](replay/ch39-native-winding-height-invariant.py) · [荷二与荷六需要两类端口；仅按弦长选边的倍率上限](replay/ch39-chord-port-preparation.py) |
| 固定有限份等权两站端口，最少绕几次才能在每个零点都精确读到五场比例？ | 同一份实制备、两个正绕数且原边传播一步时，最大绕数最少为四。二绕与四绕用五种静态边获得有理最优倍率约 $1.53312\times10^{-11}$，精确达到这一倍率的最少等权份数是一个 241 位整数。若单独读取超荷因子并要求在标准模型中心商上有定义，则六绕与十二绕给出最小绕数上限。 | [有限份数的绕数下界与达到](replay/三射线十六重平方质量的三高度热迹分离.md#有限等权制备能精确产生五场比例的最小正绕数上限) · [精确复算](replay/ch39-rational-static-port-counts.py) |
| 用完整规范表示，能否从一条共同归一规则得到五场质量源的相对系数？ | 在 $SU(5)$ 基本五维中给超荷和色背景相同的平方迹 30，归一化角色的二次矩之差就给出五场比例。整数色生成元所需最小频率上限为四，恰三份等权谱型可达。原壳四步闭路给出通用有理读数，两种制备还可由留出的色八重态区分。 | [群论归一、整数达到和八重态留出](replay/三射线十六重平方质量的三高度热迹分离.md#用同一平方迹的超荷与色探针产生群论质量源) · [复算](replay/ch39-equal-index-color-source.py) · [让同一有限协变动能进入曲率与极化](replay/ch39-color-holonomy-gravity.py) · [在原十九站边上直接改变群联络](replay/ch39-native-color-connection.py) · [全部中性电弱流及电磁读数](replay/ch39-native-electroweak-currents.py) · [两侧邻号的检验与色背景混合上限](replay/ch39-native-currents-adjacent.py) · [九个零点的符号、有限面项的频率临界值及全格所需的四阶系数](replay/ch39-quartic-color-selection.py) |
| 在原十五态外尔账本，超荷和整数色背景能匹配到什么阶？ | 同一平方迹归一直接给三维色平方迹 30。若逐阶要求相等，二至十阶的全部偶次迹可同时精确实现，所需最大色频率最少为七。十二阶色迹至少多出 3048192，恰需至少 28600 份等权制备才能取等；此时任意非单位相位的实角色差均严格为正。 | [整格上的分离多项式与有限等权构造](replay/ch39-weyl-color-moments.py) · [同一实角色在原边上的电磁与曲率差异](replay/ch39-weyl-sharp-physical-ranges.py) |
| 在十二阶锐界条件下，怎样用原壳实迹区分电磁预测？ | 同一四步环的五个超荷与色混合实迹均值恰能恢复有号频率直方图，给出左邻组三个实际零点的两种电磁读数。再测五个同次制备的乘积均值，可恢复全部十六种有向谱型的概率。 | [最少观测数、误差与区间复算](replay/四步环的混合实迹与有号色权.md) |
| 哪项不使用零点数据的原则能从十二阶锐界制备中选定方向？ | 极小化十五态物质的混合实迹面作用，单个原四步环、全部 433 个静态三角环、全部 3780 个静态四边环均选出同一唯一有向分布。左邻组两种电磁均为负，曲率则异号。恢复两只原钟后，九个零点中最早在每个带钟环权重约 0.000707231 时改选。用十三个有限钟设置完全平均非零谐波，则零荷留下，左邻组两谱的曲率符号分别反转。 | [唯一制备、假设与九高度前向检验](replay/原壳三角与四边面项选出同一有向色制备.md) |
| 两只钟都只取实际黎曼零点高度时，何时能精确平均全部带钟短环谐波？ | 最高编号最小恰为 275。前 274 枚的任意正混合被同一整数三角多项式排除，前 275 枚中的 169 个正权精确消去全部 84 个复频率。第 275 枚须占约 0.4475% 至 1.5271%；省去它时最小实坐标误差约 0.00054470831。 | [有限编号、正概率与区间证书](replay/从真实零点平均原壳全部短环的带钟谐波.md) |
| 每枚实际零点取相同概率，能否选中同一有向色分布？ | 按零点编号从 1 起等权，全部三角与四边面首次在前 14 枚上共同选中。区间复算覆盖从 156 到 1500 的每个前缀，两种面作用均唯一选中。若容许配权，前两枚按 4:1 即可；只用一个编号时最早是第 32 枚。 | [无逐零点权重拟合的前向实验](replay/ch39-equal-zero-color-preparation.py) |
| 保留十九站的完整传播时，制备是否随物质质量改变？ | 在十五态复标量探针及十二阶锐界类中，前 14 枚实际零点等权的完整行列式在所有正平方质量上唯一选出同一有向分布。前 13 枚只有一个质量临界值，约 18.567102263325。同一边关联矩阵的 Grassmann 积分选中整体色共轭，左邻组两种谱的曲率差分别翻号。 | [带软边的原行列式、唯一性与质量临界证书](replay/十三与十四个等权零点的原物质行列式选择.md) |
| 完整物质作用能否自己选出十二阶色迹锐界？ | 保留二至十阶矩、前 14 枚等权与裸平方质量 1，整张整数色格上的复标量唯一选中锐界。相同边上的 Grassmann 场唯一选中另一组概率，左邻十六重电磁变为正。 | [全格唯一性、精确概率与可区分的符号](replay/取消十二阶色迹预选后的全整数格物质制备.md) |
| 只从裸平方迹 30 出发，原边的费米子作用会选哪种色制备？ | 前 14 枚等权，对任意正裸平方质量，全格唯一解为 (−2,−2,4) 占 46/49，(−9,4,5) 占 3/49。预测整代四阶色迹为 2904，超荷给 2280。 | [两点最优及物理读数](replay/ch39-bare-color-fermion.py) · [全正质量与裸刚度依赖](replay/取消十二阶色迹预选后的全整数格物质制备.md#全部正平方质量给出同一条支撑线段) |
| 前十四枚零点的概率改动多少会改变上述色制备？ | 在共同裸平方质量 1 处，总变差半径恰约 0.01976033。从第二枚向第四枚转移 2 个百分点，整代四阶色迹由 2904 变为 2184。沿线性降权方向则须约 0.23254658 的总变差才改选。 | [最近改选方向与全格唯一性](replay/取消十二阶色迹预选后的全整数格物质制备.md#十四枚零点等权制备能承受多少概率移动) |
| 若前十四枚等权确为平稳分布，原两只钟允许它一步混合多快？ | 在前 2048 枚中，非对角转移概率平方根为 1-Lipschitz 时，最坏总变差一步最多消去 0.84014%；以完整荷一壳算子的范数衡量则为 2.09951%。两界均有显式达到构造。 | [最近内外零点、允许速度及等权态的完整刷新](replay/从真实零点平均原壳全部短环的带钟谐波.md#前十四枚等权的一步混合速度) |
| 十九站壳自身的热平衡能把概率集中在前十四枚吗？ | 各高度等计数，任意非负混合六种荷与所有温度的壳热迹。在至少含前 36 枚的任何有限前缀中，前十四枚总概率最多约 45.281333447%，恰在 36 枚、荷二及唯一热时间达到。与前十四枚等权态的最小总变差距离约 0.57800335，在另一热时间达到。只含 14 至 35 枚时，荷二低温可使第十四枚独占趋近于一的概率。 | [热迹不等式与第 36 枚的分界](replay/从真实零点平均原壳全部短环的带钟谐波.md#壳的热平衡能给前十四枚多少概率) |
| 以同一代十五分量的手征费米子配分函数给高度赋权，会偏向前十四枚吗？ | 在前 36 枚实际零点上，主导低型、零色背景和原边制备两型的前十四枚总占据都随正裸平方质量严格增加，每个有限质量都低于均匀计数的 7/18。主导低型在质量 1 时为 33.6548243%。其色共轭恰在约 119.174 至 330.110 的质量窗超过计数比例，是平方范数最小的例子。 | [四种背景的全正质量证明](replay/从真实零点平均原壳全部短环的带钟谐波.md#用同一代费米子的配分函数给高度赋权) |
| 边点费米子行列式能否只换算共同裸质量，就复现四维的纯色磁通响应？ | 在两球面各穿单位色磁通、Higgs 给夸克质量的探针上，两个固定色型的配分函数模比按 Higgs 振幅的 196 次幂消失。原边点壳的同一色型比在所有正质量与高度上有统一正下界。 | [纯色通量、手征零模与有限壳下界](replay/十三与十四个等权零点的原物质行列式选择.md#纯色通量下的四维手征测度检验) |
| 已知全部壳边输运和闭路读数，可以确定四维手征指标吗？ | 在两个球面的乘积上可保持全部 135 条边，同时让色型 (−9,4,5) 的指标取任意 122 的整数倍。增加两个独立的整数线性面通量足以读出指标，任何单个线性面通量均有反例。 | [相同边输运的四维延拓与 96 单形验证](replay/十三与十四个等权零点的原物质行列式选择.md#保持壳上每条边输运时四维手征指标还有多少自由度) |
| 在两圆球的对角面上用齐次磁单极复现原壳相位，最低 Maxwell 作用选出多少净手征模？ | 长度平方 32 的无钟三角迫使两球通量和等于 1。无论两球面积怎样，最低作用的指标都是 0。等面积时首个非零绝对指标为 2，归一能量从 1 升至 5。 | [原壳相位、整数通量与最低作用](replay/十三与十四个等权零点的原物质行列式选择.md#对角球面上的原壳相位与最低磁场作用) |
| 在双球面 Maxwell 作用中，哪些整数色型能把手征指标 3 选成基态？ | 全格恰有 (−3,1,2) 及其负型的置换，平方迹都是 14。平均平方迹 30 无法使每种占据态都给三。原 46∶3 制备要使均值为三，只在两个面积参数且指定并列态概率 21/46 时可行。 | [整数全格的分类与第一处能量交叉](replay/十三与十四个等权零点的原物质行列式选择.md#从整个整数色格分类基态指标三) · [四种实际制备的全部面积比](replay/十三与十四个等权零点的原物质行列式选择.md#允许两个球面的色通量分别取整) |
| 怎样用四维色磁通检验完整物质的净代数？ | 固定内部丛时，物质与单份色伴随探针的相对指标比为 2N/3。若内部丛随背景改变，净秩 3 与 1 都能给 (360,180)；加入电子单态读数 0 或 16 即精确区分。适用于空间依赖的零阶质量混合。 | [固定内部丛与反常约束](replay/十三与十四个等权零点的原物质行列式选择.md#用同一外场的相对指标测量净代数) · [背景依赖的内部丛及单态修正](replay/十三与十四个等权零点的原物质行列式选择.md#内部物质空间随色背景变化时的净代数) |
| 原三射线的三个轻自由度能承受多大的空间依赖边输运与质量扰动？ | 对任意酉边输运，核丛等于三个边界站点丛的直和，最小非零奇异值至少为 3。范数严格小于 3 的扰动仍无镜像核。存在原图上的符号输运与大小恰为 3 的站点扰动，使左右核由 (3,0) 变为 (4,1)。 | [核丛同构、48 条跨界边与锐谱隙](replay/十三与十四个等权零点的原物质行列式选择.md#原三射线边界在任意酉输运下的核丛与锐谱隙) |
| 原壳动能能自行指出哪三个站该作手征边界吗？ | 十九站动能对角的度数缺额恰在三射线站为零。用正支撑得三个左零模；保留缺额大小会另有一对质量随高度减小的态，在第 2346292 枚零点其平方质量约 4.05×10⁻¹⁶。 | [边界选择、全高度质量界与实际零点](replay/十三与十四个等权零点的原物质行列式选择.md#由原壳对角动能选出三个边界站) |
| 极小圆弧本身能否稳定地区分三个边界站，同时避免高处出现额外轻层？ | 四个满度站中，荷一三角闭路以约 0.00122380 的固定间距选出边界面。用三步读数作右手动能，其余态的平方质量在全部高度均至少为 0.01101422。 | [四个几何面、统一谱隙与三个实际零点](replay/十三与十四个等权零点的原物质行列式选择.md#三步闭路读出可以消去高处的额外轻层) |
| 用产生三个手征零模的同一质量块做色制备，还能选出原 46∶3 吗？ | 一份 (−1,−1,2) 与十二份 (−4,0,4) 在所有正裸平方质量、所有正极点权上得分更高，四维自由动量正平均保留此反例。质量 1 时，整个色权绝对值至多 63 的最优解也被有限尾部见证超过。 | [全正质量与极点权](replay/十三与十四个等权零点的原物质行列式选择.md#极点的三步作用系数取遍正值仍不能恢复旧选色) · [四维动量与质量三差](replay/十三与十四个等权零点的原物质行列式选择.md#改变裸质量或纳入四维自由动量后的小整数反例) · [全截断与尾部见证](replay/十三与十四个等权零点的原物质行列式选择.md#同一个手征质量块进入色制备时的反例) |
| 怎样用原边的电导响应辨认三步手征边界？ | 三条边界内部的电导方向对三步配分函数完全不可见，任何涉及其余边的电导方向均可见。边关联作用能看到全部方向。裸平方质量 1 时，单独加倍边 (6,7) 的电导，两种配分函数比至少相差 0.1；将全部电导一起加倍，两种响应相除超过 2112。 | [任意联合变形的分类与单边复算](replay/十三与十四个等权零点的原物质行列式选择.md#从电导响应辨认三步手征边界) |
| 三步手征作用的全整数色制备会一直把概率推向大色荷吗？ | 质量 1 时全格最大值由有限色型达到。每个最优制备中 (−1,−1,2) 占比至少 262139/262143，其余色型的平方范数至少 1572864 且小于 $2.516\times10^{83}$，整代四阶色迹至少 75497832。最佳高色型尚待定位。 | [实际零点的大整数见证与全格达到性](replay/十三与十四个等权零点的原物质行列式选择.md#三步手征行列式在全整数色格上的达到性) |
| 高色型还未定位，能否先从原极小圆弧联络读出两种制备的差别？ | 全部最优分布在 70 个不依赖两钟的三角面上给负的色 Wilson 实迹，旧 46∶3 制备都给正。选中手征边界的四面上新读数介于 −0.337 与 −0.328，旧读数均大于 0.9105。 | [全相位三角面和三个实际零点的前向读数](replay/十三与十四个等权零点的原物质行列式选择.md#全部最优色制备都在七十个原壳三角面上预测反号) |
| 直接用相同三步手征谱读电磁流，未知高色型会淹没符号吗？ | 对质量 1 制备出的全部最优分布，任意正读出质量和类空动量下，五组响应依次为负、负、负、负、正，较主导色型的相对偏差小于 1/16。 | [全正读出象限与动量单调性](replay/十三与十四个等权零点的原物质行列式选择.md#五组三高度电磁响应在全部正读出质量与动量上的符号) · [单位质量和动量的数值](replay/十三与十四个等权零点的原物质行列式选择.md#用同一手征质量谱预报五组零点的电磁响应) |
| 同一手征行列式会偏好各高度共用的独立色制备吗？ | 即使逐高度固定裸平方迹 30，联合制备也可超过全部独立最优得分至少 0.01249。在特定三色型共同边缘下，左移组达到电磁零读数所需的最小联合总变差约 0.01774861，继续改变相关性即可反号。 | [条件分布、得分交换与临界相关扰动](replay/十三与十四个等权零点的原物质行列式选择.md#色型与高度的相关性会怎样改变同一手征作用的读数) |
| 放开色型与高度的独立性，全格最优制备是否达到？ | 前十四枚等权、全体平均裸平方迹 30 时达到。第 1 枚主导零色型，第 9 枚主导 (−3,−1,4)，第 11、14 枚主导 (−1,0,1)，其余十枚主导 (−1,−1,2)；每处条件概率均超过 99.979%。全部最优制备均可分解为只在一枚高度掺入一个高型的解。 | [最大斜率、整数格排除与全部最优制备的结构](replay/十三与十四个等权零点的原物质行列式选择.md#联合制备的全格达到性与十四枚各自的主导色型) |
| 用物质配分函数代替前十四枚等权，三角面上的翻号还在吗？ | 在前 36 枚上先用零色背景的十五分量物质作用赋权，再用同一手征块做全格选色。任意正的赋权质量下，70 个零绕数面恰在第 1、26、27、33 枚为正，其他 32 枚为负，另 363 面全正。 | [两步物质制备、允许的高度权与全部符号](replay/十三与十四个等权零点的原物质行列式选择.md#用前三十六枚的物质高度权检验同一批三角面) |
| 一个费米子配分函数能同时分配实际高度和色型吗？ | 前 36 枚共用一个由平方迹 30 固定的正则乘子。每种排列轨道计一次时，70 个面仅第 2 枚为负；每个不同排列计一次时，70 面在 36 枚上全负。前十四枚总占据分别为 36.17847% 和 36.32455%。在十五分量的费米空间施加颜色置换投影后，70 面仅在第 27 枚为正；在完整逐站 SU(3) 规范轨道上投影单态后，第 16 枚使这 70 面分成 34 负、36 正。一个无钟原面的精确有理值 1633/817 决定了图稳定子。 | [联合概率、乘子唯一性与两种颜色计数](replay/十三与十四个等权零点的原物质行列式选择.md#由一个配分函数同时给高度和色型赋权) |
| 如果持续加入更多实际零点，原费米子正则作用能保持固定前缀的占据吗？ | 高度先验等计数、色先验跨高度共用时，任取固定个数的高度，其总概率随截止增大趋于零。上界同时覆盖逐站颜色 Gauss 投影和随截止重新选定的色乘子。 | [任意有限截止的占据界与规范不变填充态](replay/十三与十四个等权零点的原物质行列式选择.md#增大高度寄存器时同一费米作用的占据上界) |
| 怎样在全部实际零点上归一化一个由壳物质作用产生的高度权？ | 取三条软辐边恢复电导所增加的两份边关联费米权，固定总平方迹 60。在全部正质量上，最高占据依次由第 3 枚换至第 2 枚、第 1 枚。至少一份探针发生删除时，换位质量约为 1.80268 和 3.56721；两份均发生删除时约为 1.00623 和 1.88434。至少一份删除时，前十四枚的大质量极限占据为 62.3421852361%。 | [全高度众数、RH 归一化与有限质量证书](replay/三条软辐边的行列式差在全部实际零点上制备高度.md) |
| 用一个尺度同时改变整壳电导，能否恢复正确能标的交汇？ | 强耦合入窗时，共同倍率的交点低于 $3.1\times10^{11}$ GeV。最大原边电导若不超过最小硬边的 2.14 倍，交点仍低于 $10^{13}$ GeV。第 11431 枚用 $2/17$ 可复现窗内强耦合，能标仅约 $1.319\times10^{10}$ GeV。 | [共同尺度、电导比与联合窗口](replay/共同电导尺度不能同时满足强耦合和高能交点.md) |
| 任意调整 135 条电导，物质相位还须贡献多少？ | 若强耦合与高能交点同时入窗，五种荷的十六重模总阈值相对同电导无磁参考的响应极差必须超过 6.67。任意电导的平凡物质输运均被排除。 | [五荷响应的必要下界与区间复算](replay/双窗交汇要求五种荷的相位响应分开.md) · [三组三角形在全部双钟上超过 6.838，同一中性谱要求超过 115.45](replay/三组三角形的相位响应可过通用界而双窗仍排除.md) |
| 只知道电导，可以排除哪些双窗候选？ | 中性矢量总有限阈值必须小于 9.688。将十九站分成三组三角形和其余十站，跨组边中至少一条的电导须超过 0.00049215189，组内电导与全部物质相位任取。 | [中性谱上限与跨组割](replay/双窗对任意电导和相位的中性矢量谱上限.md) · [同一输运取荷次幂时，三倍荷逐层比较将中性阈值上限降至 6.498](replay/同一联络的三倍荷约束全部手征奇异值.md) |
| 只改三条软边或同时加强其余原边，能让三射线手征模型的三支耦合交汇吗？ | 几何刚度固定为 $\sqrt8$，三条软边任意非负、132 条硬边均至少为 1 时，一圈交汇所需的强耦合小于 0.07711401567。进入 [0.1171,0.1189] 须有硬边低于 0.26014843452，且 132 条硬边的总亏额大于 8.99922321054，至少削弱十条。九边星形残余候选的整代轻模与电弱交点给出强耦合上界 0.086053。界覆盖全部物质相位与零点。 | [抗磁热迹、有限阈值与硬边必要界](replay/手征三射线阈值的抗磁界迫使原硬边削弱.md) |
| 完全不分辨色型，如何从原两种删除观测判定物理软边是否涨落？ | 固定电导律扫描裸平方质量。至少一份删除的两个首项与两份均删除的首项精确恢复三条边对原值的均方偏离，适用于所有钟相与高度。若逐边均值已知，任取裸平方质量至少 32768，单一绝对计数（恰一份触发计 1、两份计 3）在全体正零点合计达到确定电导的基准值，即可排除全部涨落。 | [三项质量系数与绝对权](replay/两种不分色的响应从质量系数恢复三条电导的均方偏离.md) |
| 三条原软边可以完全断开或满电导时，几种固定色型可在每个受测高度辨识零涨落？ | 在裸平方质量 3/2、给定逐边均值和同一电导律时，七种中恰需三种固定色型覆盖前 36 枚及第 2346312 枚。原来两种色型在第 3、8、10 枚有保留双读数的非零涨落。 | [全电导立方体的最少探针数与例外见证](replay/整个电导立方体上辨识原软边恰需三个固定色型.md) |
| 允许三条物理软边的电导连续地共同涨落，两个色型可以都保持原配分权吗？ | 取裸平方质量 3/2，在前 36 枚与第 2346312 枚零点，半径 $5\times10^{-8}$ 的盒内，两色型的期望同时保持只容许零涨落。 | [两色型的有限振幅检验](replay/三条软辐边的行列式差在全部实际零点上制备高度.md#两种色型对共同连续电导涨落的检验) |
| 两份探针各自的软边响应能决定它们同时触发的概率吗？ | 独立标记与逐分量同边共用标记严格保留单探针边际。若十五个分量共用三个位，任意开关相关性均使单探针的平均行列式乘积严格升高。要求两份均触发时，前十四枚的大质量极限占据分别为 98.1612870480% 与 62.3421871104%。 | [两份联合记录、极限谱和与三枚实际零点的判别读数](replay/三条软辐边的行列式差在全部实际零点上制备高度.md#同样的单探针读数可对应不同的联合高度律) |
| 裸迹色制备的电磁检验是否依赖选定的质量或类空动量？ | 对任意正共同裸平方质量与正类空动量平方，左邻组三点的十九站电磁差为负、十六重为正；中央与右邻组方向相反。左邻一般中性流的改号范围有两条锐界。 | [全正象限与中性流方向](replay/裸迹色制备在全正质量与动量上的中性流检验.md) |
| 同一裸迹色制备的曲率二差能把真空三差定到多窄？ | 九个实际零点的三组背景中，两差在每种谱上符号相反。剥去公共因子后，绝对值之比随裸平方质量严格递增。六种设置的下确界约在 0.980609 至 0.986034 之间，共同上确界约为 0.995017。 | [同带热迹、各组锐界和复算](replay/同一固有时带的真空三差与曲率二差.md#仅固定裸平方迹时真空三差与曲率二差之比) |
| 将三个实际零点同时右移两位、三位，热迹的符号还能外推吗？ | 四项整带预报全部失配。右移两位的十六重谱在固有时约 0.01733834 翻号，真空三差和曲率二差分别在平方质量约 169.80403、170.30221 过零，两者之比出现简单极点。仅用热迹翻号位置和带端点就能把单位步长的零点间距约束在 (0.49719429, 0.49886093)。 | [留出结果与唯一零点](replay/同一固有时带的真空三差与曲率二差.md#右侧留出结果与两个不同的响应零点) · [任意最后步长的锐间距](replay/同一固有时带的真空三差与曲率二差.md#一次热迹翻号怎样决定两响应零点的间距) |
| 破缺希格斯势接入四维有限 Regge 格后，哪个体积系数能归一化？ | 在恒等规范联络、无界尺度和窄形状域的八层格上，净体积系数须严格为正。趋近临界时，剩余曲率耦合非零给出平均体积的二次倒数律，曲率耦合抵消时，净系数与四体积之积趋于形状参数为 12803/4 的单位速率 Gamma 分布。 | [严格阈值、曲率双符号与临界平均体积](replay/破缺希格斯势使有限Regge配分函数出现严格体积阈值.md) · [剩余曲率耦合非零时临界平均体积的精确主项](replay/临界体积系数把Regge曲率涨落放大为精确的平均体积主项.md) · [曲率抵消时的体积分布](replay/曲率与凝聚精确抵消时临界净体积服从Gamma极限.md) |
| Higgs 绕八层变号时，同一体积系数仍处在临界点吗？ | 在指定的平坦反周期联络下，所有仿射场都要付正的平均势能，归一阈值严格下降。原临界值处全部体积矩有限。关闭两项曲率耦合时，在新阈值处各阶体积矩也有限。 | [反周期八点谱隙与势能代价的双边界](replay/反周期规范输运使八层格的希格斯体积阈值严格下降.md) |
| 让一个平坦周期在配分函数中自由取值，会怎样改变临界分布？ | 在剩余曲率抵消、一个周期取归一 Haar 测度时，中心 U(1)、SU(2)、U(2) 的临界体积 Gamma 形状参数分别为 6401/2、3200、3200。Higgs 方向的群轨道维数决定指数。 | [Haar 积分与稳定群](replay/对一个平坦规范周期作Haar积分后的临界四体积分布.md) |
| 场读数只有有限精度时，临界体积分布是否依赖截断顺序？ | 在恒等联络和固定体积上限下，把四个场坐标各自量化到有限网格。在同一列逐步提高的体积上限下，两种同时加密场网格的速率，在同一个有理体积分界上分别给约 2.35% 与 4.39% 的极限概率。有限截断已有显式误差界。 | [有限读数与截断顺序](replay/有限希格斯字母表与有限体积截断的临界读数不交换.md) |
| 固定体积与场格距的四次方配比后，临界概率唯一吗？ | 同一配比下，奇素数连乘与二进分母使渐近概率相差超过 97.64 个百分点。512 站共享一个均匀网格偏移给约 2.35185%，逐站独立偏移给约 4.38880%。用有限偏移时，两种未归一化权之比按 n 的 511 次方增长，稀少的全格同步也能改变体积读数。 | [四平方壳、相对场差与有限截断](replay/临界体积读数取决于希格斯网格的分母与站点相关性.md) · [固定两份总体积消去任意裸体积项后，平衡概率仍相差 4.39 个百分点](replay/临界体积读数取决于希格斯网格的分母与站点相关性.md#固定两份体积之和检验体积项能否补偿取样差异) |
| 真空与曲率能否在两张原谱上给出同一次检验？ | 同一有限固有时带上，真空核对平方质量的导数等于负曲率核。中央和右邻组中，消去任意二次质量反项后，真空差仍在十九站为负、十六重为正，最后一步任取 (0,1] 均成立。左邻组的两种谱各自能随色制备翻号。 | [九个零点、全段符号与绝对真空能的剩余自由度](replay/同一固有时带的真空三差与曲率二差.md) |
| 三个零点的夸克电磁产生阈值能区分哪些手征质量处方？ | 在自由一圈、最小电磁顶角和跨高度固定的非零汤川倍率下，零质量割线及两个无量纲阈值比可区分四种动能与汤川桥处方。在中央与左右邻组分别进行实验，两个比值皆有误差时，三组共同的最坏情形临界误差约 0.00282973。 | [三组实际高度与分辨误差锐界](replay/三个实际零点的夸克电磁阈值对四种手征质量处方的辨识.md) · [有限阶顶角的阈值谱权下界](replay/ch39-threshold-pauli-weight.py) |
| 第 2346180 枚零点的高能交汇要求多大的弱表示？ | 固定原三线和源耦合换算，高能窗对应的共同逆耦合约为 36.15604 至 37.03919。只在原能级分配完整弱表示，允许半整数自旋时总维数最少 33，仅整数时最少 46，各有两种最小分配。 | [全域反演、最小性与跨编号检验设计](replay/由十九站壳的三循环扭转读取弱刚度.md#原能级上高能交汇所需的最少额外态) |
| 能换一条保序标定曲线，让四种最小修正跨零点起效吗？ | 四种冻结的比例标定均错过新十二枚里的两个高能正例。对其中三种表示，任意保持源归一的非递减换算都错过这两例；余下一种以共同仿射式兼容此两例及原校准点。 | [源刚度次序与全域反例](replay/由十九站壳的三循环扭转读取弱刚度.md#四种最小修正的留出结果与保序约束) |
| 余下的 33 维源锚定仿射式在另二十四枚上能预测多少高能正例？ | 冻结后命中全部四例。首个校准区间的中点常量也命中四例，保持源点值的单次阈值读数在全部七个已知正例上同样有效。此高能分类尚不能辨认精细壳读数。 | [二十四枚前向结果与常量对照](replay/由十九站壳的三循环扭转读取弱刚度.md#二十四枚前向命中及常量对照) |
| 七个高能正例和同一源点能把物理能标确定到多少？ | 同一 33 维表示上，一族严格递增的多项式换算保持七例全中与源归一。在 2346228 上，连续可达的两端能标相差超过 7.04 倍。 | [多项式换算的七个连续分支](replay/由十九站壳的三循环扭转读取弱刚度.md#同一源端和七个高能正例仍容许七倍能标差) |
| 通过七个高能正例的 33 维保序换算还能通过新零点吗？ | 2346266 和 2346306 的刚度比从 0.95222 增至 0.99108，全部高能解容许的共同逆耦合却从大于 36.50 降至小于 35.95。连放开源点的非递减换算也被排除。 | [两个留出编号的反序证书](replay/由十九站壳的三循环扭转读取弱刚度.md#第八个比较点打破最后一种保序换算) |
| 固定含实际零点的弱曲率分子，能仅靠通常的总谱权归一化得到高能交汇吗？ | 三枚编号已排除所有固定幂、正幂混合，以及双对数坐标中处处凸或处处凹的除数。二次光滑的共同除数必须同时达到正、负曲率，一般递增除数则可同时容纳七枚。 | [原谱迹与高能窗的曲率证书](replay/由十九站壳的三循环扭转读取弱刚度.md#谱迹的哪种归一化可以同时支持七个高能正例) |
| 同一有限规范扭转可否区分一代外尔场与希格斯的六个分块权重？ | 单一六阶元素的有向迹足够且最小，加入一个无荷外尔单态时需七阶。全部反向平均迹仍混合轻子与希格斯；补一次费米子宇称读数后最小规范元素阶分别为八和十。 | [有限圆弧的秩与精确反演](replay/六阶有向圆弧读出外尔与希格斯的分块权重.md) |
| 只能测实期望时，可否在同一 Wilson 环上分开轻子与希格斯权重？ | 允许用同一环的行列式线作相位参照，六个实相关读数在 $0\le\beta\le0.1$ 满秩；允许以各外尔表示作参照时，角色 Gram 矩阵在每个有限 $\beta$ 均正定。 | [同环相位参照的反演界](replay/六阶有向圆弧读出外尔与希格斯的分块权重.md#同一规范环提供相位参照后的实读数) |
| 固定欧氏四维雷吉作用时，静态牛顿核的首个格距修正有多大方向差？ | 体对角源下，有限项完整范围为 $[31/80,319/720]$，起伏恰为 $1/18$。同一 $48^4$ 格的两个等模静态动量给出约 0.0464339121 的响应差。三种正的一、二步标量位移可复现全部首阶方向修正。 | [静态核的方向系数及有限格验证](replay/体对角静态质量源的雷吉长波方向修正.md) |
| 一个剪切源能用几个动量区分有限程反射偶标量和平直雷吉作用？ | 标量接触项沿动量线的范围为 m 格时，最少 m+2 个非零动量。在最小周期边长 2(m+2) 上，最优标量的最坏相对误差恰为 1/(2m+3)，一步范围给 20%。 | [守恒剪切源、精确传播与最优插值](replay/体对角静态质量源的雷吉长波方向修正.md#用一个剪切源分辨有限程标量接触项) |
| 把同一静态线的七个守恒单边源一起读出，多少个标量极点项能复现整个雷吉响应？ | 零极点留数有五正、一负、一零，另一极点留数秩一。独立固定耦合的带符号单极点标量项恰需七个；用三种原边就能制备精确的负自响应 −3/x。 | [七源两极点矩阵与三边负响应](replay/体对角静态质量源的雷吉长波方向修正.md#七个守恒边源的完整两极点响应) |
| 每面只取一个伯努利标记时，七个原边源在有限动量上留下什么信号？ | 在互补背景的静态线上，所有非零动量的七源虚响应严格正定。掩码 3 单边在最高静态动量的虚读数为 0.3683689663，其原来的 −25 静态极点延续到 −4.7592366108−6.4443835904i，零极点留数为 9/5。在十二周期格取对角时间，掩码 3 的三片反射量在方差系数约 0.000652873 处唯一变号，原伯努利系数下严格为负。允许平移差分源，则每个正系数至 1/250 在三十周期格均给六正六负；二十周期的七个中心已经含负方向。直接读出原三角角亏时，十六周期在物理取用的系数上已有严格负响应。五个格向量的置换将长度和角亏反例传到十个相邻层时间方向，有限份独立标记取平均仍有负方向。长程相关的二余类标记可保留单面方差并让十条纯时间线回到裸核，十二周期上带空间奇偶的固定五片源对任何正方差仍严格违反反射正性。按铰链间整数关系相关可把角亏方差全部限到零动量；任意联合二值标记的齐次短边响应均有严格正方差。若对称模型在非零纯时间线上都还原成裸核，八周期的非度量七边源便由齐次方差给出负反射。 | [从原胞角亏到静态复响应](replay/体对角静态质量源的雷吉长波方向修正.md#有限伯努利铰链使单边静态响应出现复极点) |
| 铰链伙伴的引力路由能直接用原十九站的规范环测出来吗？ | 在纯超荷中心的整代外尔场上，两个原三角环各绕一、二次的四个实迹已唯一恢复整个钟相；在逐环连续读数中缺任一边的二次绕行都会失去辨识。既有二值铰链模型的三阶导数差随即确定，2346312 与 2346314 给 +0.00207857157。 | [整代角色反演、真实圆弧与引力形变](replay/由十九站完整外尔环迹读取铰链三阶响应.md) |
| 第五壳的边站关联能否自然数出三个同手征零模？ | 全十九站保留坐标轮换时，任意原边子集的指标为 3m−19。原带钟的十二边九站已给恰三个同手征零模，三个轮换扇区各一，钟边磁拉普拉斯的全相位锐谱隙约 0.00387475。接回其余十站的原方程仍有三模。只按弦长给质量时三模严格等重，允许所有轮换不变非负边质量时两高编号的锐倍率约 2.739、2.571。即使每条边自由取非负质量，在同一零模空间上，26 枚实际高度均无法同时给出夸克质量窗和顶底混合。加入同一内站三臂相干后，单高度可产生任意正质量矩阵；冻结后两高度的三质量乘积比由几何唯一给定，后续十二枚中最后七枚与源高度的下型质量窗不能同时成立。即使每个高度与部门分别重选质量单位，源 2346312 与 10993 的上、下三质量比例仍分别不相容。另选十个远离失秩线的实际高度，三质量和与几何平均之比至少变化 3.970%，超过两个部门各自的参考窗。选取矩形核尚待物质作用导出。在两个实际高度，原十九站的静态带电弱流交换可区分边费米子接在哪个端点，归一循环虚部能翻号。 | [固定闭路、三扇区与精确零模陈类](replay/第五壳边站关联的三种手征零模.md) |
| 如何把三个手征零模在所有高度传到同一个味空间？ | 原极点经六条不带钟的辐边接收外站反对称振幅。几何确定的固定合束将三个零模各自等距、等半概率地送到两组三通道。给定两套正质量矩阵后，质量与 CKM 可跨全相位保持任意指定值。沿相对钟相走一圈，充分细分后的三个零模共同变号，固定三个有理相位也能读到它，用局域收缩代替理想投影时两臂各需 29 步才首次同时给出负干涉。此输运保留代际相对相位，输出端的质量矩阵仍须由物质作用选定。一次非零相对钟跳变已能从原内站差分激发三个零模。各向同性响应直接作质量时，任意正混合的倍率均小于 273.795。即使内站源为任意固定正定矩阵，四个实际目的高度的质量形状倍率仍至少为 1.11061，排除两种夸克窗。左右传播改用各自的夸克超荷后，十个高度内两侧夹任意固定复汤川核也分别超出上、下型平方质量窗。原荷三拉普拉斯加局域正四次势，在无量纲质量参数 4 至 6.5 内虽凝聚，整个钟环面上的驻点均保持轮换。在四个质量检验高度，6.5 至 100.5 的全局真空在整体相位外唯一，也保持轮换。 | [六路合束与全相位证明](replay/第五壳边站关联的三种手征零模.md#原极点的六路相干合束可在全相位传递同一味空间) |
| 全图的伴随色输运能固定一个三重子局域项的条件匹配系数吗？ | 保持全部伴随联合律时，匹配到三条四步环混合行列式的系数仍可连续变化。读取同基点的完整色和乐，在同一制备中恰需十二步；若只读原三角面，恰需六面。 | [色中心换元、匹配条件与锐界](replay/三条四步环的色中心荷与重子系数的观测门槛.md) · [固定弱瞬子高斯阶的匹配倍率](replay/三条四步环的色中心荷与重子系数的观测门槛.md#固定弱瞬子高斯阶的匹配倍率) |
| 已给出非简并中微子质量时，精确质子选择定则容许哪些最低维数？ | 对通过弱瞬子与 K3 检验的有限线性轻场对称，三种结果为六维、九维和纯重子三重性全阶禁止。九维只来自完整的轻子偶变号群，并与连通 PMNS 支撑不相容。 | [十个有效子群、最小算符与反常完成](replay/ch39-三代轮换与质子选择定则.md#非简并中微子下第一个可写的重子变化一算符在几维) |
| 原十九站如何产生铰链伙伴概率，自然传播到第几步出现它的钟信号？ | 荷一单闭路在所有高度精确给出纯 724 钟的最短长度为 121。与闲置臂相干合束直接生成伙伴概率。纯 804 钟只容许偶数净计数，两次钟相最短四步。放开选路后，两个站的原矩阵三阶返回已分开两钟余弦。取极点与站 9 各两个谱参数的四个返回，可同时辨认两钟的正反方向。若允许经过两钟弦的三角形，单一零能矩阵上预先选定三个实对角加权返回便恢复完整双相位，达到连续实读数的全域下界。伙伴接线仍待引力作用决定。 | [最短原闭路、两端口与三步返回](replay/由十九站完整外尔环迹读取铰链三阶响应.md#一个原闭路怎样直接产生伙伴概率) |
| 去掉相干分束，仅按原十九站热占据抽样，能产生铰链伙伴概率吗？ | 在实际高度 2346312 与 2346314，原矩阵的同温独立站点样本恰需四份。固定两处标定得到的二值通行规则后，随后十二枚全部失配，最小绝对概率误差超过 0.05433。有限温度与固定有限份的站点通行表无法覆盖全高度钟律。 | [全温度下界、四份达到与十二枚跨高度检验](replay/ch39-thermal-site-partner-count.py) |
| 只用一个水平规范交换和原汤川折叠，最低几次质量平方能读出带符号的夸克 CP？ | 在同一二阶交换和完整夸克总迹下，六次以内的任意词均为实数，七次词读出两谱差乘带号 Jarlskog 不变量。原点与相邻零点的归一化读数分别需 84、72 位绝对精度。再允许一个可反转电磁标记，粒子与共轭的总实迹在六次质量平方就能分辨 CP，六阶标记分别需 83、72 位。 | [有向圆弧词与两组制备零点](replay/一次规范交换与七次质量平方读取夸克CP符号.md) |
| 全部无扭转返回读数能否确定两面共同刚度？ | 两种正的有限规范面权卷积等谱，单面任意指定有限阶及单面、两面三力比完全相同。对每个面数 n≥2，规范化弱、色刚度的绝对值都有严格差异。在该自旋 0、1 族中，一次三阶弱扭转即精确恢复绝对弱刚度。 | [全返回值相同的构造](replay/ch39-isospectral-face-stiffness.py) |
| 在重谱与三条可动线都固定后，熵原则选择什么能标？ | 三线总香农熵最大与相对源布局的熵最小各有唯一解，分别给出约 8402.56 GeV 和 1.929495×10⁹ GeV。三条线共用等权态计数作参考时，进入书中高能窗至少需要 6 态；选 19 态时恰有三种正计数入窗。将十九取一规则前向用于 12 枚新重谱，该规则只选中 2 个低能物理正例；同批有 3 枚可用其他份额实现高能交汇。前后两个高能可行输入分别要求共同参考概率低于 0.323、高于 0.330。 后一批三个高能可行输入的计数依次为 {8,9}、{6,7}、{6,7}。 | [两种熵原则的全域比较](replay/同一三线交汇族上两种熵原则选择的不同能标.md) |
| 能从目标自身的十九个壳谱能级读出交汇份额吗？ | 四个已知高能可行输入允许荷六折叠谱用两个共同能带计数，最粗可行二进网格为 1/32。固定该规则前向检验 12 枚新目标，两个确有高能解的编号均被漏选。两处所需参考概率相差超过 0.224，单调滤波凸混合至多给 4/19。共同单峰滤波恰需三个权值，取达到构造前向检验另一批十二枚后，仍漏选唯一可行的高能输入。 | [能带计数、最小段数与前向检验](replay/由目标壳谱的两个能带计数选择三线交汇.md) |
| 冻结源端响应，仅用目标重谱的二阶核系数还能预测交汇吗？ | 在新登记的 24 个重谱中，预报选出 2 个物理正例；全标尺与两份额的区间分类给出这两处各唯一正解、其余 22 处无解。两个正例的能标误差分别约为 0.99% 和 5.24%，都在书中高能窗下方。 | [二阶预报的前向检验](replay/ch39-frozen-source-quadratic-forecast.py) |
| 将单位份额从每条线的几何左端移到右端，最大响应能选出 16、301 吗？ | 已校准布局中该对在 64,980 对里排第 112。在全部标尺 0.0007 至 1 上，任意更换源布局后，该对体积仍至多为五条竞争线中最强线对的 4.547%。 | [端点响应与三向量证书](replay/两条谱线的统一端点响应为何不能选出既有线对.md) |
| 直接计算贝伦德壳上的短闭路，能提前预报真空矩变化方向吗？ | 在事前登记的后续 24 个实际重谱上，长度至多四的闭路迹与真空矩变化方向全部一致。在另 48 枚零点中预选闭路和最接近的五对，三对同号、两对严格反号。在新的 48 枚窗口再次预选五对，三射线五步轻态修正将方向预报从四对命中提高到五对。 | [闭路公式与前向试验](replay/贝伦德壳四步闭路和预报真空矩方向的前向检验.md) |
| 第五壳上三个各自可行的重谱，共同交汇至少要允许几条线改变分配？ | 恰需一条。三者中任意两个完全共用分布均排除；在整个物理共同能标域，361 条候选中仅第 285 与第 323 线有解。任选其一，92 GeV 至 5.1268×10¹⁵ GeV 均可全程正交汇。即使每条线全部独立，最高能标也小于 5.127109×10¹⁵ GeV。 | [共同分布的排除与一条线的构造](replay/第五壳三个可行重谱的共同分配障碍与单线构造.md) |
| 只降低第五组标尺，五组最少需要几条谱线分别分配？ | 前四处取 0.007、第五处取 0.006，恰需两条。64,980 对中恰有四对可行：第 0 线搭配 15、18、285 或 323。每一对都能使五组在 10⁷ GeV 精确交汇，全程逆耦合大于 27.46。 | [五组构造与单线排除](replay/第五组降低标尺后五组共同正交汇恰需两条独立线.md) |
| 谱线权与端点能否预测第六组的搭档及交汇？ | 用绝对线权乘以端点距离，第六组得分前四仍为 323、285、18、15。第六组沿用 0.006 时，达到引力目标后即使 361 条线全自由，仍有一项规范差大于 0.33504（绝对值）。四个搭档的交汇预测全部失配。 | [事前规则、首次留出与反例](replay/谱线加权端点差对第六背景的预登记检验.md) |
| 给第六实际壳重新选标尺能否恢复联合交汇？ | 整个普朗克有界标尺域均排除。标尺不超过 0.00045 时已有引力双矩障碍。其余标尺在双矩精确时，至少一项规范差绝对值大于 0.00728，允许全线独立分布和自选比较能标。 | [显式双矩界与全域证书](replay/第六组实际背景在全部普朗克有界标尺上排除交汇.md) |
| 固定同一重谱，第五与第六壳的端点、谱权各起什么作用？ | 标尺 0.007 下仅第五端点配第五权可行，两种单独替换均排除。在全部普朗克有界标尺中，第五端点搭配两套权均有解，第六端点搭配两套权均无解。固定第五壳权时，单换任一荷扇区的端点谱可在 0.005 恢复正交汇，两扇区同时换取第六壳才全标尺排除。在 0.005，一个由六项组成的共同投影可检出该格；有序谱反例表明两个最低值合起来也不足以判定交汇。 | [两套端点、两套谱权的交叉检验](replay/固定重谱时第五与第六壳端点及谱权的交叉检验.md) |
| 两荷最低值能否预测固定标尺下实际零点端点的交汇？ | 同一预登记规则在首批 26 枚命中 26 枚，扩展 96 枚命中 71 枚。128 枚中 28 枚可行、100 枚排除。相邻两枚 2306888100142、2306888100143 是唯一最近异类对，距离为 0.000893572。 | [预测规则、完整分类及最小间隔](replay/实际零点两荷最低值与固定标尺交汇的窗口检验.md) |
| 完整端点谱能否用少量固定方向预先排除交汇？ | 三个方向在已知 128 枚上覆盖全部 100 个负例。预登记的 64 枚新壳中，直接排除 46 枚，余下 18 枚有 17 个精确正解和一个误报。 | [三方向必要条件及独立预测](replay/实际零点两荷最低值与固定标尺交汇的窗口检验.md#三个方向在新-64-枚中直接排除-46-枚) |
| 允许两个背景独立选标尺时，两个牛顿归一化能否精确消元？ | 对任意逐线共同位置分布，两处各有唯一普朗克有界牛顿标尺，当且仅当各自在标尺 1 处均有 $K\ge1$。这是两个关于共同分布的线性条件。在该域内标尺和比较能标均可消去，余下两项真空等式、两项规范等式与能标、正性约束。 | [牛顿标尺的全域唯一性与消元](replay/两个背景的牛顿归一化唯一确定独立标尺.md) |
| 两处独立选择标尺后，候选 $(0.010,0.00825)$ 附近能否达到联合交汇？ | 在 $[0.0095,0.0105]\times[0.0075,0.0090]$ 的整个闭矩形内，两背景若均精确匹配两项引力矩，四项规范差至少一项的绝对值大于 0.01007。两处各自选能标，每条线仍可任取两个背景共用的连续位置分布。 | [双标尺区间证书](replay/固定交汇能标下双副本截止的双例外排除.md#独立标尺候选附近的二维排除) |
| 两个背景分别用标尺，同时保留逐线分布时，标尺至少须改动多少？ | 若两处都精确达到引力与规范目标，则标尺比的对数绝对值严格大于 0.00008385。 | [标尺差的必要下界](replay/ch39-separate-scale-drift.py) |
| 双副本的单位置谱线最少要有几条能偏离共同插值，才可能达到正交汇？ | 固定 361 个算术实权及上型中央重谱，64,980 种双例外和 7,775,940 种三例外全部排除。匹配牛顿、真空目标后，正交汇至少需要四条例外。四条线取端点可精确匹配两项引力并令强支全程为正，该构造的超荷支为负。全部 695,946,630 种四线选择也不能在预设的 $10^{16}$ GeV 达到三支正交汇，该指定能标目标至少需要五条例外。若让各线独立选位，并允许两条线各自分拆到两个端点，已有全程正解。两邻点各自重定共同标尺及最低线的分拆份额，可唯一恢复两个引力矩，仍无任何能标的三支交汇。 | [双例外、三例外及逐线选位的区间证书](replay/固定交汇能标下双副本截止的双例外排除.md) |
| 若让重双重态分量劈裂，非负轮廓能否消去弱差？ | 在中心实际壳上，单位范数规范不变门户可以令短时弱差密度变正、长时为负，三点构造达到单一匹配。若还要重现真空项，非负归一轮廓的最低截止能量至多约 3.11906 毫电子伏。 | [分量劈裂的反例](replay/单位重门户劈裂使非负固有时轮廓精确抵消弱差.md) · [三个实际谱的真空上限](replay/非负破缺轮廓匹配真空所容许的最高最低截止.md) |
| 若有效固有时轮廓处处非负，完整弱动能可以在高于 $M_Z$ 的端点归零吗？ | 在指定一圈轻谱与重多重态内部简并下，每个固有时的弱差密度都严格为负，任意非负非零轮廓均排除。 | [逐固有时的符号证明](replay/非负固有时轮廓的弱三分量差严格为负.md) · [给定支撑下单一弱差的锐负量](replay/单一弱差匹配的最小负权与唯一最优两点.md) |
| 放开截止位置，中心实际零点可以满足完整中性动能及径向势、引力八式吗？ | 可取八个正位置，其中最低截止为 1.22089 keV。负量小于 23.22419，端点色逆耦合约 38.06785；增加四个位置还可同时匹配左右两枚零点的引力。 | [完整中性匹配](replay/放开截止位置后的完整中性匹配.md) · [最低截止取 Z 质量](replay/最低截止取Z质量的八点中性匹配.md) · [八点沿程正性与十二点反例](replay/八个自由截止的中性动能沿程正性.md) · [十六点中间能标与失正点](replay/三编号联合截止在指定中间能标的正定匹配.md) |
| 同一实际荷上的壳轻谱能以一个共同单位读出三个有序算术枢轴吗？ | 全有效双钟、五荷和指定亏额内，后两个轻谱值之比小于 1.2，而输入 Gram 的后两个逆根枢轴之比大于 9.8。任一钟边外端站可以看到每个不同的轻能量。 | [单站极点与枢轴比](replay/用单外站轻谱极点检验算术枢轴的共同质量标尺.md) |
| 七式交点盒里有几个解？补上纯弱三分量动能后是否仍匹配？ | 整个盒中恰有一个七式解。相同低能输入及零裸径向质量下，完整 $A_{33}-A_{Q3}$ 约为 $-0.07425657719$，所以盒中没有八式解。 | [唯一性与输入灵敏度](replay/七条件交点的局部唯一性与轻耦合灵敏度.md) · [完整第八残差](replay/七条件交点的完整弱三分量残差.md) |
| 改变能标、截止、实际零点与整层重门户，能消去该弱三分量残差吗？ | 各重多重态内部简并时逐层抵消。全能标窗和指定轻场输入下，抵消要求截止绝对逆矩超过 $9.9443061×10^{33}$。原支撑下限下总变差须超过 $3.9777224×10^{19}$。 | [任意归一截止的必要条件](replay/任意截止抵消弱三分量残差的必要代价.md) |
| 让同一重标量双重态的两个分量独立移质，能补足弱响应吗？ | 在原五权上，允许十六层每个分量独立增加绝对值至多一的门户系数，最大正修正小于 $3.095×10^{-25}$。同五位置、总变差至多 25 时，在所给全能标窗内要抵消残差至少需一个附加系数的绝对值超过 $6.48×10^{21}$。 | [双重态分量劈裂的界](replay/重标量双重态的门户劈裂与弱三分量残差.md) · [跨层厄米门户及其可达极值](replay/跨层矩阵门户与弱三分量差的可达极值.md) |
| 固定七式解，把中心实际零点的概率移到相邻两枚，可以保持引力读数吗？ | 邻点总概率 $η>0$ 时，两项引力最大偏差严格大于 $6.6196×10^{-10}η$。在这三个候选编号中，保持两处读数唯一选择中心编号。 | [六项相邻位移和概率最优式](replay/七条件交点的相邻实际零点及混合辨识.md) |
| 让三枚编号共用任意五权、各自任取单位界门户，可在原五个截止位置同时重现两项引力吗？ | 三个牛顿项均精确时，真空项最大误差至少约 $1.85651×10^{-8}$。改为三项真空都精确，则牛顿项最大误差至少约 0.00122900。两界可达。 | [三个编号的锐界及两点门户代价](replay/三枚相邻零点共用五个截止的引力与门户代价.md) |
| 重新选择普朗克界内的截止位置，三枚编号可共用多大的正负权抵消来匹配引力？ | 固定公共门户强度 0.42995401872，五个正位置可精确匹配，见证的负量约 17965972。任意归一有符号截止的负量下确界在 $(1308843.19304049,1308843.19304130)$ 内，当负量至多为 $1308843.19305$ 时，超过 99.93% 的总变差必须落在六个指定符号窗口，离散截止最少恰需六个位置。 | [自由截止的位置与负量](replay/三枚相邻零点在电弱背景共用引力截止的负量.md) · [六个窗口的必要性](replay/三枚相邻零点近最优截止必须占据的六个区间.md) · [五节点构造](replay/五个正截止节点精确匹配三枚零点的七项引力矩.md) · [非负累计轮廓全域排除](replay/三枚相邻破缺谱排除共同非负累计截止轮廓.md) · [分离对门户扰动的稳定性](replay/三枚零点的非负引力轮廓障碍对门户扰动的稳定性.md) |
| 任取三条原边时，有哪些谱限制仍独立于选边？ | 三条最终电导非负时，整双钟上第四值大于 5.6。一个新的三元组排除所有固定二平面的能量判据，改用随电导变化的两态标架可证明其第二陈类为零。 | [压缩谱分类与正权反例](replay/任意三边的紧闭隙层与固定二平面的反例.md) |
| 在同一电弱背景，把混合中性动能也纳入匹配，七个条件能同时成立吗？ | 存在解，能标在 $(1.1763969,1.17639745)×10^{14}$ GeV，公共门户强度在 $(0.42995401871,0.42995401873)$。五权、门户、能标从七式同时解出。 | [七式与存在性证书](replay/同一电弱背景的七条件交点.md) · [独立弱三分量](replay/两个中性动能读数之外的弱三分量系数.md) |
| 保持原边 $(0,2),(5,14)$，第三条边任意选择时，单份壳能得到 $c_2=3$ 吗？ | 133 种第三边与五种荷全部排除。只要三条最终电导非负，任意有隙背景有两个处处独立的轻态截面。坐标轮换共给 399 个不同三边族。 | [全域证明](replay/固定两条原边再增任意第三条时的轻态标架.md) · [665 项阈值](replay/ch39-third-edge-light-frame.tsv) · [随钟二平面的边界](replay/三条原边随钟移动的二平面与一处次序反转.md) |
| 能否将两个中性读数组合，使全部重门户的质量变化精确抵消？ | 可以。$2A_{Q3}-A_{\rm em}+2A_3/3$ 的背景位移只含带电弱规范场及鬼。在全能标窗、原支撑下限及总变差至多 25 时，位移约为 $-1.07795564494$。 | [逐物种相消与取消位移的最小代价](replay/两个中性规范读数精确消去重门户.md) |
| 电磁与弱三分量的横向混合动能怎样随背景改变？ | 在相同减法输入下，对称交点处的 $A_{Q3}-A_3$ 从零降至约 $-1.04490562$。顶的移质精确抵消，带电矢量、鬼与 Goldstone 给出主要位移。 | [混合横向二点](replay/破缺背景的混合中性动能与色耦合.md) |
| 只在同一个电弱背景要求引力、未破缺群和势匹配，六条件能同时成立吗？ | 能。在 $1.45137757×10^{14}±10^5$ GeV 的每个能标都有五个实权和一个公共门户强度的解，$A_{\rm em}$ 约为 101.793，$A_3$ 约为 38.172。 | [同一电弱背景的六式](replay/同一电弱背景下引力电磁色与径向势的六条件解.md) |
| 同一能标，两个引力条件和电磁—色匹配都改在电弱背景时，至少要改多少权？ | 保留五个位置、允许任意单位界门户，五权增量半一范数的最小值在 $(0.062252,0.062254)$，唯一最佳方案保持第二项权。 | [五个折点与最优方案](replay/恢复同一电弱背景的引力与电磁色需要改多少截止权.md) |
| 把交汇时的五个截止权带到电弱驻点，电磁与色仍满足统一归一关系吗？ | 同一低能输入下，$B=A_{\rm em}-(8/3)A_3$ 从零降到约 $-1.01185560247$。顶的移质在此组合中逐角抵消，主要差来自 $W^\pm$。 | [破缺后的两支耦合](replay/破缺背景下的电磁与色耦合交汇残差.md) |
| 放开五节点与三循环符号，让正截止和十六个单位界门户任选，能在两个背景同时匹配吗？ | 保留电弱驻点与曲率，两处真空值相等需要截止权总变差大于 54.02266。若节点均不低于原下限，则需要超过 $2.0766053×10^{21}$；两处电磁—色读数相等也需要超过 $3.5087950×10^{20}$。 | [任意归一截止的下界](replay/两个背景共用真空能和电磁色匹配的截止权下界.md) |
| 三条边跨越增量零轴时，单份壳的四球第二陈数还须满足什么条件？ | 正则闭隙面避开原谱且横截零轴时，要得到 $+3$，正负两组区域的相对次数带号总和必须各为 $+3$。一个一般厄米局部管能实现相应次数；原壳能否实现仍开放。 | [边界标架与相对次数](replay/三条原边穿过增量零轴的谱丛贴合.md) |
| 两条原边独立变权，能给单份十九站壳的四维球面带来第二陈数 3 吗？ | 五种荷、整个双钟及物理亏额内均有 $c_1^2=2c_2$，所以在四球上 $c_2=0$。边 $(0,2),(5,14)$ 在任何闭定向四维背景也给零。 | [跨轴证明](replay/固定增量符号与跨轴的原壳第二陈类.md) · [压缩谱隙](replay/两条原边共同正交补的全域低二平面.md) |
| 三条原边独立变权时，哪些四球填充仍然排除三代陈数？ | 填充只遇正则二重闭隙，且各交点都避开未改原谱及增量零轴时，第二陈数必为偶数；各闭隙分支的剩余本征值同号时该数为零。 | [三边 Schur 补与前五态的证书](replay/三条原边的预解式与四球上的第二陈数.md) |
| 固定在 $10^{16}$ GeV，坚持两项引力及顶背景的曲率，三支逆耦合还能多接近？ | 五位置任意实权、十六层门户绝对值至多一时，最小极差在 $(21.669155,21.669158)$。若保留原交汇五权并加轻弱矢量，驻点曲率仍大于 0.823896。 | [最小极差](replay/匹配顶曲率与两项引力时的规范交汇最小偏差.md) · [固定权的矢量修正](replay/轻弱矢量对固定截止电弱驻点曲率的影响.md) |
| 三循环给十六层分号后，能同时解出一个门户强度和交汇能标吗？ | 在对称原点匹配引力与三支耦合，在电弱背景匹配驻点和曲率。只计轻顶时有解约 $2.271×10^{14}$ GeV，加入轻 $W,Z$ 后有解约 $1.45138×10^{14}$ GeV，门户强度约 0.429954。 | [轻顶](replay/由三循环门户的顶夸克驻点反求交汇能标.md) · [含弱矢量的区间](replay/轻弱矢量加入后三循环单门户的交汇能标.md) |
| 在同一套含轻顶和弱矢量的解上，将引力真空项读在电弱驻点会怎样？ | $W(0)-W(ρ_v)$ 约为 $1.39135134×10^{-67}$。若原点匹配 $10^{-122}$，驻点处的 $W$ 严格为负。 | [两个背景的真空差](replay/轻顶与弱矢量参与时的电弱真空落差.md) |
| 把顶质量从对称原点移到电弱背景，会使高能强耦合改变多少？ | 同一低能减法输入，截止下限 $4×10^{-15}$、总变差至多 25 时，高能逆强耦合增加约 0.1450078655822675。要把这项色移压到 0.01，截止权总变差须超过 $1.3485753452×10^{20}$。 | [有限动量色移与两端节点最优式](replay/顶夸克移质对逆强耦合及带电阈值的影响.md) |
| 在第 2,306,888,100,085 枚正零点上，两种质量标尺同时取正整数时还有哪些解？ | 原曲率窗与两圈强耦合窗共同选出唯一整数对 $(k,d)=(32,724)$。 | [质量标尺](replay/共同整数质量标尺.md) |
| 只测不同正零点之间的作用差，需要多少个连续编号才能辨识 105 个绕数权？ | 固定真空的五条等式后，恰需前 101 枚。用第 6 枚作参考时，每个权的绝对误差至多为单项能差误差的 17.24207 倍。 | [能差辨识](replay/实际零点之间的作用差怎样辨识绕数权.md) |
| 由三类三角面的原生振幅相干选权，能得到合窗的参考味真空吗？ | 任取非负类系数与 $0<ρ<1$，均有同一个相位的归一作用比目标低逾 $1/256$。 | [相干振幅](replay/原壳三类相干振幅.md) |
| 同一整数对也适用于其他实际零点吗？ | 在整个已认证联合角窗内仍只有 $(32,724)$。满足这项唯一性与原能差、味精度的编号集合相对下密度大于 $1.82378\times10^{-13}$。 | [联合角窗的尺度](replay/联合角窗的整数标尺.md) |
| 三类振幅允许任意复相对相位后，能得到合窗参考味的全局真空吗？ | 全部衰减参数与非零复系数共用一个新的竞争点，其作用至少低 $1/4096$。 | [复振幅的竞争点](replay/三类复振幅的竞争点.md) |
| 未知共同能量零位，且有一枚作用读数可以任意出错，需要多少个编号？ | 其余读数精确时，前 103 枚足以定位并纠错，前 102 枚仍有歧义。 | [单点纠错](replay/一枚读数出错时的绕数权辨识.md) |
| 前 101 枚形成 5050 对能差，全部都需要测量吗？ | 固定 123 对就达到全体的最优误差放大因子 8.88918495067 以下。第 79 圈决定这个界。 | [编号名单](replay/123对固定能差.txt) · [误差证明](replay/123项能差达到全对的最优误差.md) |
| 保持同一全局真空，能否让树级质子因子在实际零点精确为零？ | 第 2,306,888,100,085 枚上，一组共用绕数权给十二面正反等分因子 0.03143984，另一组使它精确相消。两组均通过原能差与味窗。 | [相消的构造](replay/同一真空的质子因子相消.md) |
| 第 8359 枚也唯一确定两个整数标尺吗？ | 两个标尺共同取正整数时只余 $(32,724)$，而这枚的 $U=\lvert V_{ub}\rvert^2$ 和 $J$ 各低 40.75% 与 29.32%。 | [第 8359 枚的标尺](replay/第8359枚零点的整数标尺.md) |
| 只用十二张钟差三角选权，按相位虚部正负独立给复系数如何？ | 对全部衰减比，同一个竞争点仍比合窗参考味候选低逾 $1/4096$。 | [两种定向的竞争](replay/定向钟差振幅的竞争点.md) |
| 在自由真空与实际零点上同时压低十二面质子因子，能做到什么精度？ | 两点最大模的最优值介于 $2.41357448\times10^{-8}$ 与 $2.44547983\times10^{-8}$。全角均方根大于 0.01093748149。 | [两点残差](replay/真空与实际零点的质子因子共同残差.md) · [任意绕数与全角均方](replay/十二面因子的全阶非零系数.md) |
| 保持十九个站点的对应关系，能否逐站调相使某个荷一轻态也成为荷二轻态？ | 任意归一荷一轻态对荷二重空间的投影概率均超过 16.87830%，对荷负四则均超过 15.54432%。 | [逐态检验](replay/同一站点下每个轻态的重投影.md) |
| 整个联合角窗都要求压低十二面质子因子时，最差相位至少还剩多少？ | 最佳可达的最大模介于 $7.08889\times10^{-8}$ 与 $7.18683\times10^{-8}$。对每组权，至少 29.3% 的窗面积超过 $5\times10^{-8}$。 | [整窗构造与实际零点密度](replay/整个联合角窗的质子因子.md) |
| 以正零点的逆高度平方作概率，十二面因子在全谱上的均方根可否任意小？ | 前 512 枚已占总权 95.1052%，其贡献给全部合格权的均方根下界 0.005567917381。 | [全谱算术平均](replay/全部实际零点的质子因子均方.md) |
| 逐站滤波允许抛弃部分输出，能否把整个三维轻空间准确送到另一荷？ | 对荷一等权输入，即便只看成功输出，荷二、荷负四的最小重概率仍分别超过 4.609632%、5.181978%。 | [保迹通道与后选择](replay/逐站滤波能否传递三代轻空间.md) |
| 如果把两种单钟三角也加入十二面质子顶点，同一组权能否让自由真空和实际零点同时相消？ | 两处取同一编号的实际高度，固定同一组 15 项绕数权和三个正的类份额，两处的树级因子均可精确为零。在角窗内沿横向微动会恢复非零因子。 | [三类双点相消](replay/三类正反等分的双点相消.md) |
| 三类份额能否直接由原壳面数决定并消去顶点因子？ | 96 个带钟面各自等权时，实际编号处因子实部大于 0.03223178。要相消，十二面钟差类份额必须从 12.5% 提高到 74.5% 以上。 | [原生面数](replay/按壳面计数的质子因子下界.md) · [份额下界](replay/质子相消需要改变多少原生面份额.md) |
| 准许沿原壳的边传递后，荷一整代轻空间可以无损进入荷二或负四吗？ | 对该枚实际零点，两荷的最小图距离均为一跳，三维空间中每个输入的传递成功率恰为 1。 | [一跳通道](replay/原壳一跳的三代等距传递.md) |
| 一跳局部性能确定三代的夸克混合矩阵吗？ | 同一壳谱上，荷一到荷二可一跳无损实现任意三阶酉矩阵。若两扇区的传输算子都与壳的三阶轮换对易，特征标基中只剩对角相位。 | [任意混合的统一证明](replay/一跳局部性与夸克混合的自由度.md) · [轮换特征标](replay/轮换协变的一跳三代传递.md) |
| 要实现参考 CKM 混合，至少需要多大的三阶轮换偏差？ | 取两支轻空间等距，至少一支的轮换交换偏差 Frobenius 范数在整个原参考盒内大于 0.280。 | [允许重新配对时的下界](replay/参考混合要求多大的轮换偏差.md) |
| 上、下两支一跳无损传输分担参考 CKM 混合时，能把较大的轮换偏差降到多低？ | 参考中心的最佳值介于 0.28117247 与 0.28208788。上界在第 2,306,888,100,085 枚零点由两个一跳收缩同时实现。 | [双扇区构造](replay/两个一跳扇区分担参考混合.md) |
| 用单条轻线的酉相位门产生参考 CKM 混合，至少需几个？ | 允许协变重定相和独立改名，整个参考盒均恰需两个。一个门的条目模长对称，距盒内任一目标的 Frobenius 误差大于 0.0024。 | [两个单线相位门](replay/参考混合最少需要两个单线酉相位门.md) |
| 单位权接地 Berry 行列式在哪些双钟相位取得全局最低？ | 对 $|q|=1,2,3,4,6$ 及其正混合，极小点恰为带荷规范零相位。两条参考差角线严格较高。实际正 ζ 零点高度可逼近同一下确界，并且逐枚严格高于它。 | [证明](replay/ch39-global-native-vacuum.md) · [复算](replay/ch39-global-native-vacuum.py) · [区间证书](replay/ch39-global-native-vacuum.json) |
| 原壳的 32 个有向面相位能否通过正谱质量选出指定参考味真空？ | 任意非负面质量的相位矩模平方在第 105 圈分得不到 6.7563%，相邻圈差分分得不到 6.4915%。指定真空需要超过 6.8674%。 | [谱支撑与高圈份额](replay/原壳相位卷积与高圈份额.md) |
| 原 Wilson 味真空能否由衰减正传输产生？ | 第 105 圈归一份额严格大于 6.8674%。单调权和带对数展开因子的正混合在该圈分别至多约 0.9524% 与 0.1819%。原对偶还排除满足显式指数包络的非单调无限尾。 | [证明与适用范围](replay/ch39-positive-transfer-winding-tail.md) · [独立复算](replay/ch39-positive-transfer-winding-tail.py) |
| 原双钟味参考点能否在全阶 Poisson 绕行作用中驻定？ | 对任意衰减率，双钟同转的裸梯度投影大于 $3.5r$，原辐边软化后仍大于 $3.49r$。覆盖正混合与局部相对作用的 Abel 端点。 | [证明与适用范围](replay/ch39-poisson-logdet-stationarity.md) · [区间复算](replay/ch39-poisson-logdet-stationarity.py) |
| 只固定六项算术时间，每枚支撑零点仍过三窗时，十二面质子因子均方能降到多少？ | 七枚实际编号的正概率见证给出均方约 $3.34526218\times10^{-6}$。 | [七枚编号与概率](replay/固定六项算术时间的质子因子均方.md) |
| 同弦距共用系数，用一个多项式能把三个荷一轻态都传到另一荷吗？ | 自环和三种辐边系数自由，其他边共用平方弦距的复多项式时，整代传往荷二或负四实现零重泄漏的最低次数都是 12。 | [构造与十一次下界](replay/弦距相同的边如何传递三代.md) |
| 同弦距系数全为实数时，两目标荷还能实现整代零泄漏吗？ | 允许全部 24 个实系数各自自由，等权三代传往荷二、负四的最小条件重泄漏分别超过 0.00589009% 与 0.01713%。 | [自伴传输的最优范围](replay/自伴弦距传输的最小重泄漏.md) |
| 允许换一个通过三窗的参考味真空，原壳相位矩选权还有机会吗？ | 在全部合格相位上，第 105 圈必须占超过 7.2%。原壳 32 个相位的任意非负质量均达不到。 | [全角域的 12 组有理证书](replay/全合格角域的原生谱选权排除.md) |
| 固定六项算术时间和原三窗，同一套作用权可让均方恰为零吗？ | 可以。七个不同实际钟差各自精确相消，七个正概率重建六项时间，同一套十五项作用权在各高度保持指定真空。 | [七枚编号及证明](replay/七枚实际零点的质子均方精确相消.md) |
| 荷二与负四各用本荷联络并共用相同弦距系数，能否同时实现零重泄漏？ | 共用 24 个复系数时，联合重输出矩阵满秩。两目标等概率使用，合并成功输出后的最小条件重泄漏约为 0.01501528%。 | [双目标共用系数](replay/两种目标荷共用弦距系数.md) |
| 允许把两个同钟类的面相位相除并反复相乘，能否表示任意 105 圈权？ | 固定 213 个由原壳产生的相位，给每点严格正质量，可以精确表示任何目标权。质量随目标改变。等分单位根字典的直接模方与相邻差分锐门槛分别为 210 和 211 点。 | [有限字典构造](replay/等分字典锐门槛与原壳相位字.md) |
| 弦距传输要保留整代且完全零重泄漏，允许整体调相后至少需多少非自伴分量？ | 以全算子 Frobenius 范数为单位，荷二最少约需 0.0657%，荷负四最少约需 0.1178%，分别有秩三见证逼近两端。 | [零泄漏传输的自伴距离](replay/整代零泄漏需要多少非自伴分量.md) |
| 在使用物理窗口前，原壳的度量三角形上能读到 $(32,724)$ 吗？ | 最低度顶点之间恰有三条边。以任一条为底边，逐项最大的三角形边长平方组均为 $(32,724,804)$。选择前两项与质量窗整数对吻合。 | [全部三角形和无权图的交换对称](replay/最低度边的三角形与两个整数标尺.md) |
| 六个时间保持精确，若每枚三窗候选都须有正概率，还能达到零均方吗？ | 下确界为零，每个全支撑解的均方都严格为正。两枚指定编号就提供按其实际概率计算的正下界。 | [两个实际编号与七权修正](replay/全支撑的六项时间与质子均方.md) |
| 从 213 个两面字按字长几何衰减选权，第 105 圈最多占多少？ | 直接矩与相邻差分的最大份额分别约为 1.417645% 与 1.428699%，均低于合格真空的 7.2% 必需份额。 | [整个衰减区间的证明](replay/两面字按字长衰减的高圈上界.md) |
| 只给十九点的位置，可以不指定坐标单位、边表或两钟而读出整数标尺吗？ | 可从点距重建 135 条边。96 个活动三角面的保向轨道数是 32，乘以一个边长平方比 $181/8$ 得 724。 | [完整几何规则](replay/从无标记点集恢复两个质量标尺的候选规则.md) |
| 保持球面、邻接及完整等距群，第二个几何标尺还会改变吗？ | 在一族变形中，轨道数恒为 32，长度比连续改变。在指定近邻段内要求第二标尺为整数，唯一解为原形。 | [球面形变的精确公式](replay/整数标尺对球面形变的响应.md) |
| 若倍率可取任意等距子群的轨道数，分母又可乘原壳任意一对平方弦距之比，还能通过曲率窗吗？ | 四个不同轨道数及全部 30×30 个有序弦距比中，只有保向子群的 32 与比值 724/32 通过必要窗。这一对也通过原联合窗。 | [3600 个候选的精确筛选](replay/曲率窗从全部弦距比中选出哪一对.md) |
| 保持 $(32,724)$ 的球面点集能有多少自由度，是否确定带荷谱？ | 固定 13 站仍有两参数非相似球面片。另一个同标尺构型在联合实际零点上的荷一最低本征值提高约 $1.36966\times10^{-5}$。 | [两参数构造](replay/两个整数标尺容许二维球面变形.md) · [实际高度的谱变化](replay/同整数标尺壳的荷一谱变化.md) |
| 七枚相消点外再加两枚不能同时相消的零点，最多可给这两枚各多少概率？ | 在九枚的六时间多边形中，两枚同时各可占 22.6173768492%，此时仅一枚原有零点退出支撑。 | [九点概率及重放](replay/九枚零点的六时间概率多边形.md) |
| 固定同一有理球面、同一 $(32,724)$ 与同一联合零点，能否改变曲率或三代分界？ | 在正向变形中五荷三轻模与强耦合仍过窗，曲率比升至 1.002513617356。反向时荷三第四层低于荷六第三层，任何共用分界都失效。 | [两个不同方向的实际高度反例](replay/同标尺球壳的强耦合曲率与三代反例.md) |
| 完整非负八分体内恰含十九个整数点的球壳有哪些？ | 半径平方恰为 $867\cdot4^a$ 或 $1083\cdot4^a$。只有第一族含平方弦长比 $181/8$。在有对角点的完整壳中，实现此比最少需要十九点。 | [完整分类与最小性](replay/十九点完整整数球壳的分类.md) |
| 只给点间距离、一个零点高度及原模型处方，还需如何标记磁联络的边？ | 距离恢复两钟边、参考弦层与六条负边；一次手性选择指定三条软辐边。实际零点处逐项重建全部五种荷及其相反荷、零荷的十九阶矩阵。 | [从距离到原生矩阵](replay/从无标记距离重建原生磁联络.md) |
| 固定空间取向与实际两钟，只交换软边手性，哪一阶谱迹首先区分两者？ | 在联合编号处，荷一的三阶迹差约为 $6.69879\times10^{-31}$。第一、二阶相等。 | [三阶迹与三角面求和](replay/固定双钟时三阶迹读出软辐边手性.md) |
| 五种荷的手性迹差按真实零点取样，32 种符号何时首次齐全？ | 恰在前 126 枚齐全。每种组合的自然计数密度至少为 1.1856079%。 | [全部 32 个首枚编号](replay/五荷手性谱迹的全部零点符号模式.md) |
| 第二族十九点整数壳若以手性选三个近锚，能否恢复同一对标尺？ | 两种近锚由反射互换。极值三角给平方边长比 97/25，任何整数轨道数乘以此比都不等于 724。 | [第二族的逐边计算](replay/第二类十九点整数壳的手性近锚.md) |
| 等质量的 213 个两面字要重新分配多少质量，才能让末圈占 7.2%？ | 直接矩模平方的最小总变差介于 0.0018004786 与 0.0018004792；跨过这道必要门槛只需移动约 0.180048% 的质量。 | [质量分布与下界证书](replay/跨过末圈门槛所需的字质量总变差.md) |
| 十九点以外，完整对角整壳何时再次出现平方弦长比 181/8？ | 首次是两种 37 点壳。两类弦没有共同端点。完整壳含原十九点的相似副本当且仅当 17 整除半径参数。 | [两个 37 点壳](replay/平方弦长比在三十七点整壳重现.md) |
| 排除原十九点副本后，长短弦何时首次共端点，又何时首次给出整个相似三角？ | 在奇半径因子不被 17 整除的完整对角壳中，最少点数分别为 49 和 217。 | [精确的最小性与三点坐标](replay/共端点角和完整三角的首次重现.md) |
| 仅在相邻两个实际零点上读取一只原弧差钟，能识别包含原十九点的完整对角整数壳吗？ | 在联合编号及下一枚，精确增量唯一恢复两条弧的有理余弦。724 或 804 钟各自都迫使半径参数被 17 整除。 | [两枚零点与二次最小多项式](replay/一只弧差钟如何识别原壳子集.md) |
| 保持同一标尺时，能否定位五荷共同三轻模分界消失的参数？ | 在联合编号的球面变形中，荷六第三层与荷三第四层在宽度 $1.3\times10^{-13}$ 的参数区间内至少一次相等，层值在 $(9.78116,9.78117)$。 | [分界闭合与曲率读数](replay/五荷共同三轻模分界的闭合点.md) |
| 实际零点处的弧差增量只知道到有限精度，可分辨多大的整数壳？ | 若 $u\le B$，不同的单钟增量角距大于 $2.0337\times10^{-16}/B^8$。无此上限时，两只原钟可被同一不含原壳副本的整壳同时任意逼近。 | [有限分离界及有理逼近](replay/相邻零点单钟的有限精度与非十七倍整壳逼近.md) |
| 只读荷一谱，不直接读取面相位，能从真实零点识别两只弧差钟吗？ | 联合编号起连续八个三阶迹差除以已知亏额，在给定频带的双频模型中唯一确定频率与四个振幅。 | [八项实际读数与 Rolle 证明](replay/八项谱读数识别双钟与整数壳.md) |
| 至多 217 点的完整对角整壳中，排除原壳副本后，双钟误差能降到多少？ | 两钟共参考弦长时，最佳最大角频误差约为 $3.08425\times10^{-7}$。再要求三条弦共站时，误差约为 $3.04390\times10^{-6}$。 | [87 个壳代表的枚举和见证](replay/小整壳字典的双钟分辨率.md) |
| 八枚相邻零点的谱读数有噪声时，能把两频率分开到什么精度？ | 有两组参数的第一角频率相差逾百万分之 1.885，而八项归一化谱差逐项相差均小于 $3.305\times10^{-12}$。 | [实际扰动、局部逆与误差界](replay/八个相邻零点的双钟反演误差.md) |
| 213 个原生两面字要移动多少概率，才能精确得到同一组全高度参考真空权？ | 在共轭字等质量、直接矩模平方和 105 圈截断下，唯一最优分布移动约 0.334347% 的总概率。 | [逐字概率、最优性与全高度复算](replay/实现固定真空权的最小逐字质量改动.md) |
| 原壳的谱与模型中任意双频信号，各需多少个预选高度才能保证唯一识别？ | 联合编号起的八枚中，原壳任取六枚即够，任取五枚均有连续多解。若要求覆盖整个自由振幅模型，最少需八枚。 | [原壳六点](replay/原壳谱恰需六项精确读数.md) · [全模型的七点反例](replay/七个预选高度的双频歧义.md) |
| 保留相邻八项，再增加多少个谱读数能够稳健地区分原双钟？ | 对同一套六参数，最少增加四项才能使原点的最小奇异值达到 0.85。一组实际编号达到 0.85734，在原参数盒内逐点噪声的放大上界为 2.645。 | [四个编号及全盒误差界](replay/四枚分散零点提高双钟反演精度.md) |
| 只要求长字的概率不高于短字，能否选出合格的全高度真空？ | 在 213 字共轭对称、直接矩模型内，单调字概率的末圈最大份额约为 6.37104%，低于必要的 7.2%。 | [唯一最大分布及锐界](replay/逐字概率随字长不增时的末圈锐上界.md) |
| 从空字在原生字链逐步左右移动，何时能跨过末圈门槛？ | 不停步时，第 17 步首次通过。允许同一停步概率且至多走 106 步时，上确界约 0.482469%，由第 38 步决定。即使依路径决定何时停止，也无法生成原指定的十四项权。 | [公平游走、停步与自适应停止](replay/原生字局部游走的末圈门槛.md) |
| 由局部扩散或由随机步数的公平游走选权，能产生共同全局真空吗？ | 所列共用平衡分布的最近邻隐式扩散保留字概率排序。公平游走在 106 步内，即使随机预选步数，同一竞争点仍把归一作用降低逾 1.08713。 | [保序扩散](replay/局部可逆扩散的字概率排序.md) · [共同竞争角](replay/公平两面字游走的共同真空竞争角.md) |
| 允许错误整壳重新拟合四个振幅，十二项谱读数能将哪些近似壳分开？ | 最接近原角频率的 196 点共站壳，最佳最大谱误差从八项的约 $2.97\times10^{-10}$ 增到十二项的约 $2.68\times10^{-4}$。87 壳全部另有严格谱差下界。 | [全字典与两个见证](replay/错误整壳的三阶谱读数分离界.md) |
| 若可从任意单调字概率出发，跨过末圈门槛最少须移动多少总概率？ | 直接矩平方约需 0.003835%。显式过线分布在全部合格角段仍有非零能量梯度。相邻矩差平方的距离下确界为零。 | [两份分布、距离证书与实际零点梯度](replay/从单调字概率到末圈门槛的最短距离.md) |
| 观察每一步后再决定是否停止，精确制备最优字概率要预留多少步？ | 允许随机停止且每个继续步左右公平时，最小最坏预算为 4456 步，平均 3760.86449 步；恰走满的质量至少为 0.439387%。 | [可达到的最小步数](replay/公平停时制备目标字概率恰需4456步.md) · [独立核算](replay/固定步数凸性检验与逐步势差.md) |
| 停止率只读当前字，可以怎样选权？ | 目标概率唯一确定逐站停止率，可用有限轮数保证给定精度。若内部各站共用同一停止率，第 105 圈至多占 1/53。 | [逐站公式与统一停止率上界](replay/逐站固定停止率的有限字游走.md) |
| 在 106 步内随已见路径决定何时停止，还有可能选出某个合格参考味真空吗？ | 对任一这样的终点律，同一竞争角使整个合格角域的归一作用至少降低 0.05248。 | [213 个差值和全角域证书](replay/任意公平停时的全角域真空竞争.md) |
| 十四项真空权保持精确，字概率可以重选时，最少需要多少平均公平步数？ | 非负共轭对称分布的唯一最小平均步数约 3379.595875，四个字的概率为零，这组分布恰能在 3951 步内制备。 | [二阶矩与全部符号的对偶下界](replay/固定十四项真空权的最小平均步数.md) |
| 同一已选真空权能否兼顾树级质子因子在参考角与实际联合编号相消？ | 96 面按类等权时三个类因子都大于 0.03143。逐面赋权时双点相消至少重分 3.54404% 的总面概率，要求参考点跨高度相消则须重分 8.58179% 并清空两个软面轨道。 | [全局最优面概率改动](replay/固定十四项真空权的逐面质子相消.md) |
| 改变十九站图的 135 个共用电导能否直接产生现有模型的中心偶倍率？ | 对每荷输运相位任取，重十六层总质量比都小于 15.163877；实际联合编号的现有两塔要求 30.622623。定心二步质量中还须引入荷依赖结构。 | [有理二次型的界与物理标尺](replay/共同边电导与中心偶质量倍率.md) |
| 允许任意整数两面字分布，若直接矩能生成任一个合格共同真空，公平游走至少要预留多少步？ | 全角域证书要求字指数方差大于 831.05，故确定的最晚停止步数至少为 832。 | [全部角段及整数差的下界](replay/任一共同全局真空所需的两面字方差.md) |
| 在实际零点相位上，荷二相对荷一的逐边电导至少要改变多少才能匹配现有两塔？ | 固定原中性和荷一电导，匹配最高十六层质量和需要的最小反差约 2.978020106；逐层重现至少需要 3.76134591。 | [重层总和的最优解与逐层必要界](replay/两座重质量塔所需的荷依赖电导差.md) |
| 允许更换真空绕数权和所有面概率，仍有哪一部分保证全谱质子因子非零？ | 若十二个钟差面的总份额为 η>0，任一合格 105 圈共同真空的实际零点自然计数均方根都大于 0.0000239η。 | [两个谐波与全谱下界](replay/钟差面正份额对任意合格真空的质子均方下界.md) |
| 固定同一十四项真空权，逐面调节能将全部正零点的自然计数均方根减至多少？ | 最低约 0.01166439；若另要求参考真空跨高度相消和联合编号相消，则升至约 0.01360839。 | [可达分布、唯一性与全谱均方](replay/固定十四项权的全谱质子因子最小均方.md) |
| 若只固定十四项真空权，容许字概率也优化，公平停时最少必须预留多少步？ | 全部 8192 个符号平面共同给出恰好 3924 步，存在 213 个字全有正概率的可达构造。 | [3923 步普遍排除与 3924 步实现](replay/实现固定真空权的最小最坏步数.md) |
| 只取有限个实际零点，能否保证读到非零树级质子因子？ | 固定十四项真空权，任意 96 面概率在前 17 枚上的最大绝对值至少约 0.00145502，前 16 枚可全部相消。跳号时给定十枚也能保证检出。 | [零点编号、有限证书与相消见证](replay/实际零点从何时检出固定真空的质子因子.md) |
| 在实际联合零点能用荷二正电导精确实现现有重谱，并保留三个原轻质量吗？ | 能。保持三循环的 45 组轨道电导有精确解，逐边反差小于 9.889604，十六重层逐项为原值的 32 倍。 | [十九层正向证书](replay/正边电导逐层产生荷二重质量.md) |
| 让荷二、四、六共用新的任意正电导，能否都保持三个轻模并重现相同倍率的原重谱？ | 共同有符号迹迫使倍率小于 4.402903。原模型要求 32，在荷二和六上逐层至少有一项相对误差超过 0.730%。 | [三荷迹障碍及有限误差](replay/三种偶荷共用电导的重谱障碍.md) |
| 任一合格真空和任意 96 面非负概率是否都有正的全谱质子均方界？ | 自然计数均方根严格大于 0.0016054；即使钟差面质量全为零也有 0.0016674 的下界。 | [绕数必要份额及三类面的证书](replay/任意逐面概率的全谱质子均方下界.md) |
| 容许边电导随荷改变，可以在同一实际零点重现全部三种偶荷的十九层吗？ | 可以逐塔精确实现相同的 32 倍重谱并保留原三轻层。对整数荷、共轭对称且保持全部奇荷与中性原权，电导表最小周期恰为 12。 | [三塔区间构造与十二周期整数规则](replay/三种偶荷的正电导共同谱构造.md) |
| 逐荷拟出的基准电导若只随原径向亏额更新，能跨两个实际高度复用吗？ | 联合编号及其下一枚的十九层目标对三个偶荷逐一要求不同的总电导。即使容许三个轻质量浮动，荷六仍有超过 22.5054 的有符号迹缺口。 | [两个实际高度的有限分支排除](replay/两枚实际零点之间重塔要求多少电导变化.md) |
| 能否在一片相邻钟角上，用同一组随背景变化的电导函数同步维持三塔？ | 两钟角各偏移不到 $10^{-9}$ 弧度、径向亏额至多 $10^{-12}$ 时都能精确实现。命中该角盒的实际零点编号密度为 $10^{-18}/\pi^2$。 | [三塔的开盒构造](replay/三座偶荷塔在正密度的实际零点上同时延拓.md) |
| 精确重建三塔，电导最少需要读取几个连续实数？ | 亏额固定时，一座塔就恰需两个。亏额独立改变时，任意两塔或三塔恰需三个。只读一个连续数还会在固定亏额角盒内产生可量化的单层误差。 | [前两谱矩和全部轻根分支](replay/质量塔的电导需要几个连续控制量.md) |
| 前 32 枚实际零点可跳号时，保证检出固定十四项真空的质子因子至少要预选几枚？ | 恰需八枚。选 2、5、10、12、14、21、23、30 时，最坏面概率仍给出约 0.00223110 的最大绝对读数。任何七枚均可同时相消。 | [完整七元覆盖及八枚见证](replay/前三十二枚零点中最少八枚检出固定真空的质子因子.md) |
| 在前 32 枚中只随机读一枚，能保证多大的平均绝对值和均方根？ | 两种指标最好的最坏值均为 0.0108810990718，唯一的最优抽样律给 15 个编号正概率。 | [抽样概率及最优性](replay/随机只读一枚零点的最优质子因子均方根.md) |
| 若真空和逐面概率都未知，哪组实际零点仍能检出树级质子因子？ | 有一份固定的 218 枚名单，对每个合格的 105 圈共同真空和任意 96 面概率，至少一项绝对值超过 0.0001633。增加 27 枚可提高到 0.0003645。 | [实际编号及全体真空的有限检验证明](replay/有限实际零点的统一质子因子下界.md) |
| 能从原壳本身读取三塔电导所需的三个背景坐标吗？ | 已知角窗时，荷一的一、三、四阶谱迹即可还原双钟与亏额，逆误差放大低于 33；改读荷一和荷三的两项三阶迹及一阶迹也够。两种读法的最低最高阶分别为四、三。 | [整盒逆与有限代数方程](replay/从奇荷的原生谱迹恢复双钟与径向亏额.md) |
| 三塔角盒能只用整数明确指定双钟相位吗？ | 共分母半角编码的最小分母恰为 1044988，两分子为 −5469、72843。若规定分母为二的幂，最少要 28 个二进制小数位。 | [有理钟面与最小性排除](replay/联合零点角盒中的最小公分母有理双钟.md) |
| 越过前 32 枚的编号范围，固定十四项真空的质子因子还能进一步少测吗？ | 选第 1308440、2407782、2492462 枚，三项最大绝对值的可达最小值约为 0.00321589。任意两枚的读数都能同时相消，故不限编号也恰需三枚。 | [三枚实际零点](replay/跨编号选三枚实际零点检出固定真空的质子因子.md) · [任意两枚同时相消](replay/任意两个零点同时相消与三枚最小检出.md) |
| 给定全部三轻十六重质量之后，电导还剩多少自由度？ | 在联合编号的正则解附近，每荷若保持三循环等权，局部等谱族恰为 26 维；逐边独立赋权时恰为 116 维，给出了可同时独立改变 116 条边的参数盒。 | [逐边可达构造与切空间](replay/同一重质量谱留下多少电导自由度.md) |
| 合格的真空和面概率都未知时，质子因子超过 0.001 的实际零点有多少？ | 对每种固定选择，编号自然密度都大于 0.178318%。在 245 枚的有限名单中按同一抽样律只读一枚，保证均方根大于 0.00036435。 | [频率支撑、第四矩与有限编号抽样律](replay/未知共同真空时随机零点的质子因子保证.md) |
| 有理钟面给定后，能只用有限代数运算描述指定三塔的电导吗？ | 每个偶荷用 57 条多项式等式和 110 条严格不等式唯一选根；有理钟面示例的系数属于 $\mathbb Q(\sqrt3)$。 | [有理输入、隔离盒和方程生成器](replay/三座保轻重谱塔的有限代数电导律.md) |
| 在联合编号的精确对称解附近，哪些站点读数能辨识 116 个等谱电导方向？ | 各站的返回矩恰需到八阶。七阶微分秩为 110，并有不同电导的精确碰撞；再加同一组选定六站的八阶读数就局部唯一。 | [六个站号、微分秩和精确碰撞](replay/站点返回矩识别等谱电导恰需八阶.md) |
| 允许面有归一化的负或复系数，三枚检出与全谱下界怎样变化？ | 三枚指定编号同时相消的最小负系数总量约为 0.03201775；前 32 枚此时恰需全测。复系数的全谱最小均方根约为 0.01055307。 | [符号扩展与正概率结论的适用范围](replay/放开面概率正性后的质子相消代价.md) |
| 三枚实际编号的整数检出证书，能容许共同真空绕数权变动多少？ | 在原参考角保持全高度共同真空时，允许全部 105 圈变动，固定整数证书的总变差锐半径约 0.00191779。整个已有百维全正真空盒都有 0.00254198 的检出余量。 | [临界权与全高度复算](replay/三枚实际零点检出共同真空权的邻域.md) |
| 在联合编号上，只调两类钟边及全部辐边能形成十六个重层吗？ | 三种荷都不行。即使全图任意换相，每荷仍须至少 7 条既非钟边也非辐边的电导超过 1；固定原相位时三荷依次至少需要 8、8、7 条。 | [谱秩、顶点覆盖与强度界](replay/十六重层要求提高哪些非钟边电导.md) |
| 固定十四项真空权，能从实测因子还原逐面轨道概率吗？ | 带符号读数在前 33 枚中任取 31 枚即可，前 33 枚还可纠正一项任意错误。只给平方时，前 58 枚允许全正碰撞，前 260 枚已能唯一识别 32 项系数。 | [有符号读数与纠错](replay/从质子读数反求面概率需要多少个实际编号.md) · [平方读数的严格界](replay/前58枚平方读数的碰撞与前260枚的唯一性.md) |
| 若有一枚实际零点的读数丢失，固定十四项真空最少预选几枚才能保证检出？ | 恰需四枚。所给名单不论丢失哪枚，余下三项最大绝对值均至少为 0.00198078965814。 | [四个实际编号与逐项遗漏证书](replay/丢失一枚读数时的最少质子检出名单.md) |
| 最小一圈固有时模型容许截止项相减后，同时匹配牛顿常数和微小正曲率的代价是多少？ | 截止不超过普朗克尺度时，联合编号的唯一最优混合使负系数绝对值之和约为 1.46412119952；放开上限则下确界为零。 | [全相位必要界与联合编号的唯一最优混合](replay/有符号固有时截止精确匹配牛顿与真空项.md) |
| 保持同一全局真空，放开绕数权后还能让那三枚实际编号全部读零吗？ | 能。存在面与绕数都全正的 128 维三零族。按原面数均匀取面概率时，任一保持该参考角的合格权至少有一项绝对值超过 0.00733334。 | [三枚的消零构造与均匀面下界](replay/改变共同真空权时三枚质子读数能否全零.md) |
| 若要求固有时有效截止轮廓自身处处非负，同时匹配两项观测需要多大峰值？ | 高度不超过 1 时全部双钟相位仍有 $\Lambda G>0.01180$。联合编号上容许任意峰值时，所需下确界约为 $3.5060174\times10^{125}$，两个正截止可任意逼近。 | [有效截止轮廓与最优峰值](replay/非负有效截止轮廓匹配观测曲率所需的峰值.md) |
| 实际零点经任意正概率加权并关联非负有效截止后能避开引力曲率界吗？ | 局部负牛顿项与加权方差进一步提高下界。精确匹配两观测量所需平均峰值下确界仍约为 $3.506017401406209\times10^{125}$，统一重质量平方比大于 $4.55\times10^{-12}$。 | [联合概率、峰值及三个实际零点复算](replay/ch39-joint-positive-cutoff.md) |
| 接地十九点壳的正 Dirac 谱作用能给出观测真空曲率吗？ | 内部质量保持精确时，18 态、单位总系数的裸 $\Lambda_{\rm cos}G$ 下确界为 $\pi$，正质量时严格超过该值。 | [固有时证明与有理复算](replay/ch39-mass-resummed-positive-vacuum-bound.md) |
| 同一十九点壳质量能否配对消零并保留 Newton 与规范项？ | 两复标量与一矢量型 Dirac 场在每个热时消去自身平直真空。最小耦合给正 Newton 项和正 $U(1)$ 动能。叠加原单位正 Dirac 谱作用时，共同归一热权下仍有 $\Lambda G>4\pi/25$。 | [系数推导与三枚实际零点复算](replay/ch39-paired-matter-common-heat.md) |
| 联合编号拟出的牛顿与真空截止系数能用于相邻正零点吗？ | 单高度的最优三点解在下一枚给 $\Lambda G\simeq2.2767\times10^{-8}$。五个不超过普朗克尺度的共同截止可在相邻两枚上都精确匹配。 | [跨高度复用检验与五截止构造](replay/两个实际零点能否共用引力截止系数.md) |
| 让 RH 双钟在原壳三个轻模之间逐步跳变，能产生量子化手征泵吗？ | 五种荷的十五条轻线逐特征标共用固定参考方向。即使任意跳选零点，同支每步成功概率也大于 49/81；闭合投影链随第二周期参数的相位绕数恒为零。 | [全角盖、任意有限跳钟及四维通量](replay/原壳轻线的任意跳钟与手征泵障碍.md) |
| 两枚实际零点共用引力截止时，至少需要多少负系数？ | 在普朗克尺度以内，负系数绝对值总和的下确界严格介于 337760.30905784 和 337760.30905793 之间。 | [五个原子与连续截止的下界](replay/相邻两枚实际零点共用截止所需的负量下界.md) |
| 再加入联合编号之后的第三枚零点，共同截止精确拟合需要多少负系数？ | 七个正截止可行。负系数总量下确界约 2911897.02372934，是两枚时的 8.62119362649 倍。 | [七点构造与全区间对偶界](replay/三枚相邻实际零点共用截止的负量界.md) |
| 全部实际编号能否共用非负轮廓，精确给出同一牛顿和真空读数？ | 第 2、30 枚在每个正截止上导数严格有序，已排除全高度精确匹配。仅求近似时，两个有理截止和整数权可在整个双钟域将三项相对误差压到 $2\times10^{-126}$ 以下。 | [两编号排除与有限整数构造](replay/两个实际零点排除全高度非负引力截止.md) |
| 两枚实际零点共用处处非负的截止轮廓，最高能标可压到哪里？ | 最高截止平方比的下确界介于 8.39530 和 8.39533 乘十的负九次方之间。峰值下确界严格高于单高度，两者均约为 $3.5060\times10^{125}$。 | [连续分离与共同轮廓](replay/相邻两枚实际零点共用非负截止轮廓的能标.md) |
| 实际零点投影在粗多边形上能读出整数三吗？ | 91、468 个互异赤道零点可分别给主值通量整数 1、3。把同一长面三角化，两例都回到 0。 | [长面的零点清单与剖分](replay/实际零点长多边形的主值通量整数.md) |
| 打破壳的三阶轮换后，轻带能有非交换运输吗？ | 将一条边的电导升到 9/8 就使两条实际回路严格不交换。全五荷闭隙所需的一般厄米扰动最小范数在 (0.806815, 0.8068185) 内。在这一距离内仍有全域标架，第二陈类为零。 | [单边构造、谱隙与全域标架](replay/单边破缺后的非交换轻带和乐与最小闭隙距离.md) |
| 对第 2、30 枚，若要求共同截止精确匹配，有效轮廓最少要翻号几次？ | 恰需一次。五个正截止可以达到，最高能标为普朗克质量的十分之一。 | [五点构造与零次排除](replay/两个真实零点共用截止所需的最少翻号次数.md) |
| 对同两枚，若共同轮廓非负、最高截止为普朗克尺度，最佳近似有多精确？ | 最小最坏相对误差 $E$ 严格为正，$\log_{10}(1/E)$ 约为 $5.8858333291218\times10^{112}$。 | [误差的严格双侧界](replay/第2与30枚共用非负截止的有限精度下限.md) |
| 允许最高截止随指定精度增加时，全双钟域可以共用有限有理输入吗？ | 三个有理截止与有理权足以按任意给定位数逼近牛顿项、真空项和无量纲曲率。两个任意实截止在第 2、30 枚就有正误差底限。 | [三点构造与两点下界](replay/四个有理截止达到任意给定的有限引力精度.md) |
| 前 260 枚平方读数含误差，轨道概率的误差最多会放大多少？ | 逐项最大误差的最优逆常数在 121456 与 43904358 之间。两组严格正概率能在一个轨道相差 0.03，而全部平方读数的最大差约为 $2.47003\times10^{-7}$。 | [全单纯形误差界和两组有理概率](replay/前260枚平方读数的概率误差界.md) |
| 真空能与规范动能共用同一非负固有时轮廓时，重场能闭合一圈规范交汇吗？ | 取真空目标 $10^{-122}$，全双钟相位、任意比较能标上，三支逆精细结构常数的最大差仍大于 3.6166。 | [全域规范残差与单高度重场响应](replay/共同引力截止对重场质量源与规范动能的限制.md) |
| 若轻场和重场也同时使用非负真空截止，有限动量能恢复标准超荷跑动吗？ | 在 1、2、4 TeV 的逆超荷耦合中至少有一项偏离参考一圈对数超过 0.13569。允许任意固定次数的局部动能多项式，用相应的有限动量点仍可检出偏差。 | [三个动量的组合与一般局部项](replay/真空截止也用于轻场时的有限动量超荷跑动.md) |
| 同一截止精确给出微小真空项、牛顿项和三支规范一圈交汇，最少需多少个有符号原子？ | 在联合编号，轻场标准跑动、重场取局域动能阈值时恰需三个，且恰需一次轮廓翻号。四个有理截止可将可行负系数总量降到 1.634 以下。 | [模型方程、构造与最小性](replay/有符号截止同时匹配引力与三规范一圈交汇.md) |
| 在一个零点校准的引力与规范阈值能用于其他夸克候选高度吗？ | 固定原四权时，四个候选背景均失去精确交汇。用 26 个公共节点联合校准，五个背景可精确共用两引力矩、同一交汇能标与统一逆耦合。该解用于基准的下一枚时再次失配。即使任取普朗克有界截止，要使上型中央与替代背景共享引力矩，负权总量也必须超过 18,292.7062。 | [五背景线性方程、冻结与相邻编号检验](replay/五个实际零点共用引力与规范阈值的校准和留出.md) |
| 上下型及其余重场各自选高度时，同一个截止能覆盖多少配置？ | 原四权在两上型、两下型所定的 64 种整部门分配中全部失配。若联合校准，六个部门各选六个高度的 46,656 种配置可共用同一组权，精确保持两引力矩及原规范交汇。至多 96 个有理截止足够。固定测度与五个带荷部门后，能精确交汇的中性零点编号只有有限多个。基准四权恰好留下基准编号，其有限相容集的逆耦合误差门槛约为 $1.6754\times10^{-32}$。 | [核导数、96 行独立性及实际谱复算](replay/六个实际零点按重场部门独立取值时的共同截止.md) · [任意固定截止的中性高度有限性](replay/固定其余重场时任一共同截止只容许有限多个中性零点高度.md) |
| 允许三角面权取负，同时保留全部六荷逐边正电导，三座偶荷塔的一阶迹可匹配吗？ | 每个合法轻根组合都有精确见证。允许重选轻根时，负面系数总量仍须超过 434171113。 | [有限线性对偶与正电导构造](replay/有符号三角面权匹配三支谱迹的负量代价.md) |
| 原壳两条正边电导能产生真实的带交叉吗？ | 沿原高度公式连续转钟，在第 21、22 枚零点之间有三四带 Weyl 交点。绕交点的二维球面上轻带第一陈数为 +1。 | [有向交点与区间求根](replay/两条正边电导的原壳Weyl交点与第一陈数.md) |
| 从这一原壳交点可以构造第二陈数为三的四维球面吗？ | 新增一个复层间跃迁，用六个十九维层组成线性链，包围球面的负谱丛第二陈数为 +3。层数及复跃迁是新增模型输入。 | [有限消元、Clifford 迹与四维指标](replay/原壳两带交点的线性跃迁链与第二陈数.md) |
| 只采第 21、22 枚的两个端面能读到中间交点吗？实际编号有没有正一的读数？ | 两端面任意选取非负双边权、任意闭三角网格均读零；改选第 9、4、16、10 枚及所列权即读 +1。RH 下可用任意大的互异编号细采零软化 Weyl 球。 | [端面排除与连续长盒](replay/真实零点端面能否读出中间的Weyl点.md) · [四枚实测与高编号存在性](replay/用互异实际零点读出原壳Weyl电荷.md) |
| 任意复仿射层间跃迁要给第二陈数三，最少几层？ | 在正负二分复制壳模型中恰需六个十九维层。给层标签加保行列式的三循环，六层全纯仿射模型只容许 0 或 +3。 | [边界行列式绕数与三循环选律](replay/线性层间跃迁的第二陈数与三循环选律.md) |
| 在原壳 Weyl 球面上，三代轻子的质量能处处非零吗？ | 荷负三轻带的第一陈数为一，荷六轻带为零。任何共同 Higgs 线下，带电轻子及 Majorana 行列式各自必在某处为零。增加第四个目标态可全域等距，但有一处一个输入完全进入第四态。 | [整球谱隙与轻子质量限制](replay/原壳Weyl球面对三代轻子质量的限制.md) |
| 全部轻重场在有限动量共用截止，能同时拟合两项引力与三支规范交汇吗？ | 在联合编号，五个有理正截止和一组有符号权给出精确解。在选定 $10^{16}$ GeV 的交汇点，统一逆耦合约 39.12825，从 $M_Z$ 到该点三支均为正。 | [全场有限动量解与带余项角积分](replay/全部轻重场共用有符号截止的有限动量交汇.md) |
| 用同一交点能量圈住第二份完整十九点壳，四维陈数由什么决定？ | 它等于第二种荷在交点能量以下的谱数。荷六、负四给三，荷二、一给四。该张量积模型使用同一原壳双钟与边权，层间另有一个复控制。 | [原生谱计数与稳健区间](replay/用原壳第二种荷和交点能量计数四维陈数.md) |
| 同一组有符号 Wilson 面权可逐层实现三座偶荷塔吗？ | 在联合编号的已发表分支上，三种偶荷各自 19 层可同时精确匹配，六荷所有边均为正。这份反演构造使一条奇荷边的电导达到原来的约 $1.14\times10^{14}$ 倍。 | [135 阶响应、原逆谱盒与三塔构造](replay/有符号Wilson面权逐层实现三座偶荷塔.md) |
| 两个实际零点的十九站矩阵能否支撑四维第二陈数？ | 线性插值并调两条原边时，任意编号下限后可选两个高度，同一有限样本和中心能量给荷六、负四、二、一的陈数 $3,3,4,4$。固定一个高度必为零。 | [两样本协议与最小性](replay/两个实际零点高度足以保住原壳四维陈数.md) |
| 固定第 9、4、16、10 枚，五种荷的四面体通量是否一样？ | 只有荷负三为一，其余四荷为零。两个球面上逐分量作同荷外积，按完整一代弱、色重数给 Dirac 指数二。 | [五荷的三十条边及四维乘积](replay/同四枚实际零点上五种荷的陈数与乘积指标.md) |
| 同一五原子截止能否同时解释电弱尺度、Higgs 自耦与微小真空项？ | 共同门户无法同时匹配质量和四次项。逐层门户可拟合两项，但在绝对值不超过一时，匹配驻点与曲率必使真空读数从对称原点下降约 $1.34078\times10^{-67}$。 | [电弱曲率、最小抵消与真空能差](replay/固定五原子联合截止所给的希格斯两阶阈值.md) |
| 第 36、1 枚实际零点的矩阵弦能给出可按编号复算的四维陈数吗？ | 荷负四在正边权下形成 Weyl 点，其余四荷用作第二个壳时全都给第二陈数 +3。取共同整数半径恰可用 9。 | [交点、谱计数及唯一整数半径](replay/第36与第1枚实际零点矩阵弦的四种三陈数配对.md) |
| 两枚高处实际端点必须挑得很远吗？ | 可使其高度差趋零，两端间至多夹一个不同高度。在荷负三的这列交点，固定半径 $62/7$ 给四荷 3、3、4、4，且七为最小分母。 | [相邻间距定理与矩阵弦的误差](replay/高处相邻实际高度之间的完整壳矩阵弦.md) |
| 偶荷二、四、六匹配目标总迹时，奇荷的原生谱矩能否同时保住？ | 可保荷一和荷三的一、二阶矩。保两者一阶迹即迫使荷五总迹超过原值 8.16269 倍。若只保荷一，可保留其完整算子。 | [全体轻根和 529 个独立面系数的证明](replay/匹配偶荷三迹时能保留哪些奇荷谱矩.md) |
| 把五项拟合条件放在电弱驻点，真空项、引力、三支规范和 Higgs 曲率能否同时匹配？ | 可。只让第 15、16 重标量随背景移质，重新解五个截止权及两层门户，驻点上得 $K=1,W=10^{-122}$、参考曲率及选定能标的交汇。用同一参数回到对称原点，$W$ 增加约 $1.34078\times10^{-67}$。 | [两门户不动点与有限动量复算](replay/两层重标量门户在电弱驻点同时匹配引力与规范.md) |
| 原点两项 Higgs 系数精确匹配后，重标量质量平方能保持非负到多大场幅？ | 在固定五权的十六层线性门户模型，所有实门户中最大的径向场界约 $1.5340548\times10^{15}$ GeV。第 4 层单独取正门户时可达界。 | [十六个单纯形顶点给出的锐界](replay/固定五原子联合截止所给的希格斯两阶阈值.md#重标量质量平方能维持非负的最大场幅) |
| 把第 36、1 枚换成最前面两枚，两条边还能产生 Weyl 点吗？ | 固定同两条边时，第 1、2 枚整条矩阵弦上，五荷在任意非负电导处的三四带隙均超过 $10^{-4}$。 | [全域单调谱隙与其余边的局部界](replay/前两枚实际零点的两边全域谱隙.md) |
| 逐边实现完整三塔的指定电导，物质奇荷必须改变多少？ | 在已发表逆谱盒内，荷一、三总迹比最大值的下确界严格介于 7,729,313.16 与 7,729,313.84 之间。其他同谱电导仍待检验。 | [全体面权的对偶证书和正见证](replay/固定完整三塔电导的奇荷迹代价.md) |
| 原五截止加入顶夸克背景质量后，能维持 Higgs 目标曲率吗？ | 中心顶耦合下，十六层单位界门户在驻点的最小曲率约 0.904568，目标为 0.258。即使只修复曲率，五权的半个一范数改动也须大于 0.77112150。 | [顶夸克对数、驻点曲率和最小改权](replay/固定五原子截止下的顶夸克电弱曲率.md) |
| 只给整数平方距离和四个有理钟面位置，能通过有限代数运算重算四种陈数三吗？ | 半角参数取 0、1/29、−4/17、1/6，给正向荷负四交点。整数半径 9 时其余四荷各有三个态入圈，四种配对的第二陈数均为 +3。 | [代数构造与有限区间证书](replay/四个有理圆点和半径九给出四种第二陈数三.md) |
| 从四个有理钟连续恢复第 36、第 1 枚的实测两钟和软化，整数 9 处的陈数会改变吗？ | 58 个有理区间覆盖的整条矩阵路径有同一正向 Weyl 锥，四个荷都始终给 +3。若独立加入共用复控制的反荷块，总数为零。 | [连续根、统一谱隙和反荷配对](replay/四个有理钟到实际零点的正锥连续延拓.md) |
| 三角面共享非负 Wilson 权能从主联络生成三座目标偶荷塔吗？ | 在联合编号的全部 529 个三角面上，荷六的一阶谱迹增量至少是荷二的 7.23781 倍。允许重选所有轻根时，三支谱迹仍至少有一项偏差超过 366.09612。 | [面积权、三塔谱迹与锐界](replay/三角面共同电导势排除三座偶荷塔.md) |
| 若任一点只改一条原边，任意大电导能给四维非零第二陈数吗？ | 双钟、软辐边和任意单边电导构成的有隙参数族上第二陈类消失。允许各点切换所改边。 | [整系数上同调与 135 条单边的谱隙](replay/任意单边电导的第二陈类与闭隙分支.md) |
| 对第 2 与 30 枚，提高最高能标时，共用非负轮廓的最优误差按多快下降？ | 写 $T=(Q_{\max}/M_P)^2$，最优两矩相对误差渐近于 $c/(2T)$，四个截止足够。只准三个时渐近于 $c/T$，$c$ 约为 $1.6052\times10^{-8}$。 | [两枚实际谱与最优渐近系数](replay/共同引力误差随最高截止的渐近系数.md) |

从公开仓库根目录运行下列命令可复算表中的结果。使用 Python 3.12、python-flint 0.9.0 和 NumPy。完整记录还包括各节列明的其他依赖。第三方 SMDR 源码的授权随源码提供。[完整复算包](ch39-omega-math-replay.zip) · [SMDR 许可](replay/ch39-smdr/LICENSE.txt)

```sh
cd experiments/ch39-omega-research/replay
python3 -B ch39-square-lines-wilson-threshold.py
python3 -B -O ch39-berend-c3-minimum-count-temperature.py
python3 -B ch39-berend-c3-orbit-word-gibbs.py
python3 -B -O ch39-berend-shell-word-grammar.py
python3 ch39-joint-integer-scale-pairs.py
python3 ch39-winding-difference-prefix.py
python3 ch39-coherent-intrinsic-weights.py
python3 ch39-joint-scale-neighborhood.py
python3 ch39-signed-coherent-weights.py
python3 ch39-one-corrupt-zero-reading.py
python3 ch39-optimal-sparse-winding-differences.py
python3 ch39-proton-factor-zero.py
python3 ch39-mixed-proton-double-zero.py
python3 ch39-intrinsic-proton-class-shares.py
python3 ch39-proton-class-share-cost.py
python3 ch39-joint-zero-shell-local-transfer.py
python3 ch39-joint-zero-cyclic-light-transfer.py
python3 ch39-one-hop-flavor-freedom.py
python3 ch39-ckm-cyclic-covariance-cost.py
python3 ch39-two-sector-ckm-transfer.py
python3 ch39-ckm-rank-one-rotations.py
python3 ch39-first-three-window-integer-scales.py
python3 ch39-oriented-difference-coherence.py
python3 ch39-balanced-proton-residual.py
python3 ch39-proton-joint-window-floor.py
python3 ch39-proton-factor-all-orders.py
python3 ch39-joint-zero-individual-light-leakage.py
python3 ch39-joint-zero-diagonal-light-filters.py
python3 ch39-proton-weighted-zero-mean.py
python3 ch39-intrinsic-convolution-weights.py
python3 ch39-six-time-proton-small-mean.py
python3 ch39-joint-zero-distance-class-transfer.py
python3 ch39-hermitian-distance-transfer.py
python3 ch39-all-native-spectral-masses.py
python3 ch39-six-time-proton-exact-zero.py
python3 ch39-joint-zero-shared-target-charge-transfer.py
python3 ch39-cyclic-dictionary-sharing.py
python3 ch39-zero-leakage-hermitian-distance.py
python3 ch39-native-scale-triangle-profile.py
python3 ch39-six-time-positive-support.py
python3 ch39-shell-word-length-law.py
python3 ch39-scale-free-geometric-pair.py
python3 ch39-metric-scale-spherical-deformation.py
python3 ch39-curvature-selects-chord-ratio.py
python3 ch39-metric-pair-flexibility.py
python3 ch39-flex-holonomy-readout.py
python3 ch39-nine-point-proton-probability.py
python3 ch39-flex-two-loop-curvature.py
python3 ch39-nineteen-lattice-shells.py
python3 ch39-unlabeled-native-connection.py
python3 ch39-soft-handed-trace.py
python3 ch39-five-charge-handed-signs.py
python3 ch39-second-shell-chiral-anchors.py
python3 ch39-word-mass-variation.py
python3 ch39-next-lattice-shell-ratio.py
python3 ch39-corner-and-complete-motif.py
python3 ch39-one-clock-shell-identification.py
python3 ch39-three-light-gap-closure.py
python3 ch39-finite-arc-identification.py
python3 ch39-eight-spectral-readings.py
python3 ch39-six-native-spectral-readings.py
python3 ch39-seven-spectral-ambiguity.py
python3 ch39-finite-shell-clock-resolution.py
python3 ch39-trace-inversion-stability.py
python3 ch39-wide-zero-sampling.py
python3 ch39-realized-vacuum-word-masses.py
python3 ch39-word-shape-no-go.py
python3 ch39-local-word-walk.py
python3 ch39-walk-vacuum-competitor.py
python3 ch39-false-shell-spectrum.py
python3 ch39-vacuum-distance-monotone.py
python3 ch39-fair-vacuum-horizon.py
python3 ch39-optimal-stopped-walk.py
python3 ch39-adaptive-walk-vacuum.py
python3 ch39-minimum-variance-fixed-weights.py
python3 ch39-minimum-variance-horizon.py
python3 ch39-fixed-word-proton-faces.py
python3 ch39-scale-dynamics-audit.py
python3 ch39-charge-weight-contrast.py
python3 ch39-common-vacuum-variance.py
python3 ch39-clock-difference-proton-harmonics.py
python3 ch39-proton-all-zero-rms.py
python3 ch39-best-bounded-embedding.py
python3 ch39-proton-detection-prefix.py
python3 ch39-individual-heavy-tower.py
python3 ch39-shared-even-heavy-towers.py
python3 ch39-heavy-two-heights.py
python3 ch39-three-tower-phase-continuation.py
python3 ch39-heavy-clock-control-rank.py
python3 ch39-sparse-proton-detection.py
python3 ch39-random-proton-readout.py
python3 ch39-finite-proton-detection.py
python3 ch39-native-heavy-spectral-controls.py
python3 ch39-finite-clock-trace-equations.py
python3 ch39-rational-joint-clocks.py
python3 ch39-unrestricted-proton-detector.py
python3 ch39-heavy-isospectral-conductances.py
python3 ch39-random-all-vacua-proton-test.py
python3 ch39-algebraic-three-tower-law.py
python3 ch39-two-angle-proton-geometry.py
python3 ch39-isospectral-site-observations.py
python3 ch39-signed-face-proton-readout.py
python3 ch39-three-zero-vacuum-robustness.py
python3 ch39-clock-edge-heavy-locality.py
python3 ch39-proton-face-tomography.py
python3 ch39-proton-rate-tomography.py
python3 ch39-one-erased-proton-detector.py
python3 ch39-signed-cutoff-gravity.py
python3 ch39-three-zero-all-vacuum-collision.py
python3 ch39-positive-effective-cutoff.py
python3 ch39-two-zero-cutoff-gravity.py
python3 ch39-common-cutoff-negative-mass.py
python3 ch39-two-zero-positive-cutoff.py
python3 ch39-two-zero-cutoff-support.py
python3 ch39-long-face-pump.py
python3 ch39-three-zero-cutoff-cost.py
python3 ch39-two-thirty-universal-cutoff.py
python3 ch39-rational-all-zero-gravity.py
python3 ch39-positive-rate-identifiability.py
python3 ch39-square-error.py
python3 ch39-rank-three-gap.py
python3 ch39-rank-three-wilson.py
python3 ch39-two-thirty-one-profile-switch.py
python3 ch39-two-thirty-finite-precision.py
python3 ch39-unbounded-rational-cutoff.py --sites 3 --bits 256
python3 ch39-common-gravity-gauge-projection.py
python3 ch39-common-cutoff-spacelike-running.py
python3 ch39-signed-gravity-unification.py
python3 ch39-signed-wilson-cone.py
python3 ch39-signed-wilson-second.py
python3 ch39-weyl-native-spectator.py
python3 ch39-high-zero-four-sphere.py
python3 ch39-two-index-chord.py
python3 ch39-algebraic-two-clocks.py
python3 ch39-algebraic-clock-zero-rounding.py
python3 ch39-rational-zero-homotopy.py
python3 ch39-wilson-odd-preservation.py
python3 ch39-wilson-full-odd.py
python3 ch39-first-pair-integer-cut.py
python3 ch39-first-pair-edge-gap.py
python3 ch39-top-background-curvature.py
python3 ch39-native-fourth-line.py
python3 ch39-isolated-fourth-region.py
python3 ch39-two-edge-compressed-plane.py
python3 ch39-native-five-low-lines.py
python3 ch39-top-gravity-gauge-cost.py
python3 ch39-light-vector-background.py
python3 ch39-rotation-portal-top-energy.py
python3 ch39-rotation-portal-vector-energy.py
python3 ch39-top-colour-threshold.py
python3 ch39-vector-vacuum-difference.py
python3 ch39-em-colour.py
python3 ch39-two-background-cutoff-bounds.py
python3 ch39-six-broken-conditions.py
python3 ch39-minimal-broken-reweight.py
python3 ch39-mixed-neutral.py
python3 ch39-weak-vector-only-shift.py
python3 ch39-neutral-kinetic-freedom.py
python3 ch39-seven-broken-conditions.py
python3 ch39-seven-identification.py
python3 ch39-neutral-axial-top.py
python3 ch39-neutral-bosonic.py
python3 ch39-neutral-residual-all-cutoffs.py
python3 ch39-neighbour-seven-conditions.py
python3 ch39-three-index-broken-gravity.py
python3 ch39-three-index-free-atoms.py
python3 ch39-two-index-portal-strength.py
python3 ch39-unanchored-plane-obstruction.py
python3 ch39-third-edge-light-frame.py
python3 ch39-third-moving-frame.py
python3 ch39-finite-zero-product-index.py
python3 ch39-fixed-joint-cutoff-higgs.py
python3 ch39-joint-electroweak-background.py
python3 ch39-first-chern-edge.py
python3 ch39-weyl-shell-second-chern.py
python3 ch39-threefold-linear-shell-pencils.py
python3 ch39-two-zero-weyl-sampling.py
python3 ch39-weyl-two-zero-box.py
python3 ch39-actual-zero-weyl-mesh.py
python3 ch39-weyl-light-yukawa-determinant.py
python3 ch39-all-field-signed-crossing.py
python3 ch39-gravity-heavy-thresholds.py
python3 ch39-wilson-conductance-law.py
python3 ch39-one-edge-chern.py
python3 ch39-large-cutoff-error-rate.py
python3 ch39-native-light-projector-pump.py
python3 ch39-three-even-positive-towers.py
python3 ch39-proton-all-vacua-floor.py
```

五点四次势的留出检验预先固定如下。在第 2001–3000 枚正零点中，按两个钟相位相对于第 36 枚的最大弦距离选出最近十枚，使用同一高能矩形及纯规范逐荷匹配。对于其中的每个高能交点，在自身的 $s=(p_E/M_h)^2$ 上沿用五点给出的两个取样值、相对权重和势系数，计算关于 $w$ 的总一阶导数。将每个已认证的非零残差及其符号分别报告；无规范交点的输入单列。 实际十枚中只有第 2183 枚在全矩形有交点。原样使用五点拟合系数后，那里的一阶导数严格落在 $(-0.0026,-0.0014)$。[留出证书](replay/ch39-five-vacuum-held-out.py) 若固定四维欧氏动量球的归一体积权重，六处沿质量方向同时稳定所需的共同多项式势最低为八次。允许三个对数质量分量任意常混合时，六个平方谱力的最优最大相对误差介于 0.127935% 和 0.127945%。它也是弧长一次势同时稳定六处所需的动能变化半径下确界。[原始与对偶证书](replay/ch39-six-kinetic-minimax.py) 逐模高斯 Fisher 动能即使用任意共用正权重，至少一处的平方谱力相对误差仍超过 1.90%。[全谱证书](replay/ch39-six-gaussian-fisher-kinetic.py) 四维独立标量圈的正动能和在六点的最优最大误差约为 39.452%，由右下型第一模取得。[单标量圈与最优谱秩](replay/ch39-six-induced-kinetic.py) 完整相对圈在共同移去动量截止后，外动量响应从正的六阶项开始；六处均无二阶梯度动能。[相对泡图与有限截球](replay/ch39-relative-bubble-momentum.py) 六个根的相对吸收谱在同一类时区间为负；将正参考塔加回约 98.9995% 才能覆盖整个匹配窗的非负性要求。无衰减整塔的高能吸收增长为类时动量平方的 $5/2$ 次幂，限制其作为完整正传播核的延伸。[类时谱证书](replay/ch39-relative-bubble-spectral-cut.py) 从十九站固定振幅沿弧作有限能量延拓可抑制高模，此时六点最优最大误差在 18.453% 与 18.455% 之间。若把一次势在每个高度单独调到驻定，固定场权重的正标量圈和 Fisher 动能仍使六处各自有严格负曲率。[站点制备证书](replay/ch39-kinetic-station-preparations.py) 用同一个十二站正源经上型完整弧的四次静态传播，能够在拟合后使六处都成为严格局部极小，最低传播次数为四。[四次传播证书](replay/ch39-four-resolvent-site-source.py) [六点动量积分与动能度量](replay/ch39-four-ball-six-vacuum.py)

四次传播的外推预先固定如下。沿用上述十二站源、上型物种、全部四个零动量传播子与势斜率一，从第 3001–4000 枚中按两钟相位对第 36 枚的最大弦距选最近十枚。在原高能矩形内分类各枚的全部纯规范交点；在每个交点报告固定源的总作用一阶导数。 十枚中仅第 3539 枚有规范交点，固定源的导数在 $(0.0997514,0.0997515)$。[独立样本证书](replay/ch39-four-resolvent-held-out.py) 重新选择共同源时，保持前六处稳定即可使第七处速度与谱力之比取遍 $[3/4,5/2]$，包括精确驻定。[正源自由度](replay/ch39-four-resolvent-source-freedom.py)

在同一四次传播模型中，每份源可选择不同的站点。精确拟合并稳定六处所需的最少单次相干站数为四。任意三站正混合的最大平方谱力相对误差大于 0.498%，各站独立制备时最优误差介于 97.806% 与 97.808% 之间。[全部三站的排除与四站构造](replay/ch39-four-resolvent-coherence.py) 六处共用的装置总共至少要接入五站。在固定站 $\{0,5,6,13,16\}$ 内每次取四站，这两个下界可以同时达到。[固定五站证书](replay/ch39-four-resolvent-fixed-stations.py) 用第 35 枚参考壳静态谱的任意非负函数作源时，最优误差约 11.3686%，由第一和第八个本征态达到。各高度允许分别选取相同总强度的被动态时，最优误差仍约 66.7455%。[静态谱与被动态的证书](replay/ch39-four-resolvent-spectral-sources.py)

在等权十九站输入上施加当前刚度的同一多项式，再作原四次传播，稳定六处所需的制备次数恰为四。[最小次数证书](replay/ch39-four-resolvent-local-polynomial.py) 四次局域制备的下一次样本外检验固定使用该证书的六个多项式、六个正权与相同所需谱力。对第 4001–5000 枚正零点，按两钟相对第 36 枚的最大弦距选最近十枚；在原质量窗和高能数量级的纯规范矩形内分类全部交点。在每个交点报告固定制备给出的总一阶导数，同时报告无交点的候选。 十枚中仅第 4725 枚有规范交点，固定制备的速度低于所需谱力约 0.0752%。[新样本区间证书](replay/ch39-local-polynomial-held-out.py) 各高度分别归一到同一总强度后，局域制备最低次数也为四。[共同总强度的证明](replay/ch39-local-polynomial-fixed-trace.py) 保持六处精确时，整类四次制备在第 4725 枚的平方速度比均在 (0.99849, 0.99851)，逐高度定迹后也严格低于一。[整类制备的样本外界](replay/ch39-local-polynomial-held-out-band.py) 将第 3539 和 4725 枚都纳入重新拟合时，未经逐高度定迹的共同制备最低次数升为九。[八点次数证书](replay/ch39-eight-local-polynomial-order.py)

在第 36 枚和双钟同时变号的连续相位对照上，任意四次零动量、只读偶荷壳的制备都有至少 5.358% 的两点最大平方谱力误差。两个规范根都要稳定时，单用零动量的任意次数正混合亦被排除；允许正欧氏动量并可选一条原弧本征模时，最短最大传播深度恰为十。[两点的共同源与十次阈值](replay/ch39-even-lift-source-depth.py) 在双钟接近同时变号的第 5457、6447、7975 枚实际交点，固定六点四次源和八点九次源的速度均偏低；只按三角闭路符号作共同修正后最坏平方谱力误差仍超过 3.70%。[三个实际近返回](replay/ch39-negative-clock-return-sources.py) 采用单条荷一闭路的任意正单调倍率修正固定九次源时，全部 529 个三角仍有至少 0.5704% 的最坏误差，一条四步闭路可经拟合容纳十一处。[最短闭路](replay/ch39-odd-loop-monotone-source.py) 在该四步闭路上要求全区间严格正的多项式倍率，最低次数为十，可由反向不变的零至十次绕行干涉实现。[解析源强与绕行数](replay/ch39-four-edge-analytic-source.py) 保留有向复相位时，同一十一点正强度的最少绕行次数差降为五。[方向敏感的干涉制备](replay/ch39-oriented-loop-minimum-windings.py) 若要求两钟同时复共轭下强度不变，最低绕行次数差为十一，在该次数全圆最大倍率必超过 300。[共轭对称的代价](replay/ch39-clock-reflected-loop-gain.py) 在完整复输运也相同的两个连续规范根处，任意单闭路倍率仍有超过 3.135% 的最坏误差。[等输运反例](replay/ch39-fixed-loop-transport-fiber.py)

## 统一问题研究图谱

**Q2–Q3 的自旋反常与粗糙格点测度。** 固定三代轻场及两组重场时，\(SU(5)\times SU(10)\times C_3\) 的局部和全局反常在普通自旋背景上相消，结论拉回至锁定群 \(S(U(3)\times U(2))\times C_3\)，也覆盖无法提升的商群丛。独立靶行列式通量给出阶三异常。指定五步调节器在离散边全取单位的一个粗糙有隙背景上给出稳定子荷 \(144\)，排除覆盖该背景的处处非零等变测度。[书面证明与复算](standalone/ch39-spin-anomaly-quotient-measure/README.md)

**1 TeV 规范输入盒。** 逐点放开源文三支规范耦合的边际区间并固定 Yukawa 中心值。在同一十九点壳三次模型内，精确平均规范匹配要求裸逆牛顿系数的均值大于 1.48025，实测牛顿归一化与非负局域真空曲率要求其小于 1.000025。第 4847 枚实际零点在盒角给出旧中心常数的反例。[输入盒证明、证书与复算](standalone/ch39-signed-gauge-input-box/README.md)

在十九点壳的固定中心输入下，实测牛顿常数和非负局域真空要求至少 21.25% 的零点权重落在高度 8192 以下。若每次取样的九个重质量都通过物理窗，共用三次项归一化时，至少一个带符号的规范平均余差绝对值大于 2.433（单位为 $2\pi\alpha^{-1}$）。若三个扇区各用自己的固定归一化，精确匹配要求 $X$ 的归一化超过 $E,C$ 加权几何平均数的 48.2 倍。[低高度权重](standalone/ch39-gauge-residual-newton-budget/README.md) · [扇区归一化的必要条件](standalone/ch39-sector-normalization-gauge-gravity/README.md)

**Q1 与 Q4 的固定仿射荷归一化。** 在同一物理三次壳、逐样本重质量窗和裸逆牛顿均值上界下，精确匹配要求 $|c_X|/|c_C|>e^{1.9476}$、$|c_X|/|c_E|>e^{1.3527}$。荷 −4、1、6 上的任何复仿射律均被排除。按全临界带计重的前 49,395 枚实际零点用 Arb 核对，更高零点由修正质量的物理窗覆盖。[书面证明与可复算区间证书](standalone/ch39-affine-charge-leading-law/README.md)

**首枚共轭零点的同壳 CKM 符号。** 固定五荷的物理正谱、Berry 取向和实 Higgs 插入，零点共轭交换互补的三维载体，保持规范对数、固定 Regge 与有符号真空项及各带电部门奇异值。反射奇立方的 $J_{\rm CKM}$ 在首对零点分别约为 $-5.76393\times10^{-11}$ 和 $+5.76393\times10^{-11}$。对称系综的有符号均值为零，条件信号需要独立的时向选择。[推导与区间复算](standalone/ch39-zero-conjugation-flavor-sign/README.md)

**Q2 与 Q3 的正频投影。** 给定有向厄米核和能量零点，正谱投影唯一。原接地壳的对数能谱低于首枚实际黎曼零点，自由 Wilson 核的正谱恰为指定的格点 Weyl 投影。前两枚正零点在同一三次味核上给出相反的 CKM 符号，两个反射正的有限传递实例也允许相反符号。[证明与复算](standalone/ch39-positive-frequency-clock/README.md)

**十九点壳的原始超荷与等变跳跃。** 六次势的任意锁定最低点给出同一个本原中心圆。轻场的整数权重为 $2,-3$ 与 $-4,1,6$，重靶场取对偶。在首枚实际零点上，多项式物质跳跃逐边复现原磁算子。在全相位圆、只有锁定标量的条件下，绕数排除穿过对称原点的连续酉 Wilson 延拓。将原 Berry–钟相位升到锁定中心圆仍是另加的作用项。[证明及复算](standalone/ch39-locking-magnetic-cocharacter/README.md)

**Q2–Q3 的单轨道重质量与三份轻物质。** 两个同站锁定顶角若给全部非零重物质质量，一份壳值场在标记轨道上的字符求值迫使每种重表示每字符一份。独立乘积群的立方反常要求两种轻表示各净三份。首枚实际零点的全正谱重方案只有 (72/90) 个配对。残余禁戒与质量许可统一选出字符 (1)，固定直接上下型 Yukawa 各为秩一。[证明、区间证书及复算](standalone/ch39-heavy-gap-forces-three/README.md)

**Q2 的乘积群立方反常。** 固定三份左手源外平方及三份左手靶共轭基本时，独立规范化的两个因子分别要求三份轻多重态。首枚实际零点的全壳九个锥若全取左手，两项反常系数为 `(-6,+6)`。锁定后的对角立方检验和弱瞬子检验均容许九份。[原作用场表、证明及复算](standalone/ch39-product-cubic-anomaly/README.md)

**首枚实际零点的同取向四问对照。** 固定目的行取向与同一质量单位，两个三次式在五个物理荷均给三条正谱方向，并共享完整费米单圈对数阈值（投影质量比约 42.7232）及原三条轻谱线上的有向夸克 Yukawa。在指定固有时模型中，圈真空密度与 Einstein 系数均改变。两种边取向的行列式分别复算，原四问仍为 0/4。[证明、源码与区间证书](standalone/ch39-first-zero-common-cubic/README.md)

**Q2 与 Q3 的几何荷选择。** 在指定锁定真空中，若残余 \(F\) 本身禁止所有轻味的 \(QQQL\) 且上型非零、下型满秩，轻 \(\chi\) 与 \(\bar 5\) 的几何荷都只能为一。首枚真零点的完整十八维磁性三次差有九条正谱方向，每个字符三条。选中的三维字符内，两个固定同站轻 Yukawa 顶角仍各只有秩一。[推导与区间复算](replay/ch39-baryon-selects-character.md)

**Q1–Q4 的三次壳质量反例。** 首枚实际零点上，荷 −4、1、6 的三份质量方向与完整费米单圈对数阈值对全部首一三次式相同。固定尺度和固有时截断后，两组预定系数给出不同的有符号质量平方矩、绝对圈真空密度和诱导 Einstein 系数。[书面证明与区间复算](standalone/ch39-cubic-gauge-gravity-identifiability/README.md)

**跨四问的算术输入。** 固定十九点接地返回窗，前 1,561 与 8,049 枚实际零点的均值均比同编号精确 theta 中点低约 1.393 个百分点，一阶位移项给出约 89.8% 的差值。对物理超荷幅值 1、2、3、4、6，只有第一谐波隔离素数 19。窗口随时间缩放时，第二、第四和第六谐波计入邻近素数幂后，相对仅保留主素数幂、极点和伽马项的读数反号。[书面推导、固定高度和复算](standalone/ch39-grounded-return-smooth-hypercharge/README.md)

**Q3 的十九点壳单轨道立方 Higgs 响应。** 同一局部插入的三种位置相干求和。在五个指定实际零点，原算术三谱线与各荷正谱空间都从三次项起达到满秩。有向响应在原谱线上给零 CKM CP，在正谱空间可非零。四种投影与响应组合的六个部门内质量比和三个 CKM 角均越出 1 TeV 比较窗。[推导、Dirac 约定与 Arb 复算](standalone/ch39-cubic-shell-higgs-yukawa/README.md)

**Q3 的正零点 CP 均值。** 正谱载体上的味简并位于 Haar 零测闭集。无权计重正零点遍历逆元对称的 Haar 测度。有向钟截面及固定正高度窗可留下非零均值。同一作用仍需推出该制备、物理味数据和量子重子选择。[证明与复算](standalone/ch39-positive-zero-cp-mean/README.md)

**Q3 的接地素数族轻子检验。** 用同一极点星、原 Berry 双钟和固定立方锁定尺度，在两枚指定实际零点上，素数权跷跷板的质量平方差比和三个 PMNS 角均越出振荡数据范围，带电轻子质量比亦不符。首枚零点给出同样的排除。[证明与有向区间复算](standalone/ch39-grounded-prime-lepton-seesaw/README.md)

**原四问均开放（0/4）。** 验收要求是由同一微观作用同时推出四问，且不使用事后拟合。图中“给定”标出模型输入，箭头指向由书面推导或精确算术、Arb 区间证书支持的结论。Lean 内核验证的范围以各冻结声明为准。[十九点贝伦德壳与双钟源码][map-shell]

**固定三次壳族。** 以下读数各自保留公开证书中的取向、质量指派与匹配条件。49 点变分另行规定了一个首一三次式的选择原则。

~~~text
Grounded 19-site Behrend shell + two clocks from actual zeta ordinates [1,2]
49-point monic cubic | Original questions open | Same-action closure 0/4
|
+-- Q1 Gauge thresholds and Higgs scale [3,4]
|   At u=1 and a=2.45184315645915346 (rounded), all three gauge components
|   match and nine heavy masses pass the window in the stipulated truncation.
|   Actual-zero tolerance hits have positive lower density. The fixed phase
|   box has least common finite cyclic order 4,779,106,014,302.
|   Open   Action-selected phase and mass unit, higher-order matching in the
|          10^13 to 10^17 GeV window, Higgs quartic and pole mass, and v/M_P.
|
+-- Q2 Nonperturbative 4D chirality and three generations [5]
|   In the single-orbit locking model, full heavy mass rank and separate
|   cubic anomaly cancellation force three net copies per light representation.
|   Open   Interacting Weyl operator and measure, mirror exclusion, and
|          dynamical selection of a unique three-generation index.
|
+-- Q3 Light Yukawas, flavor mixing and proton stability [6]
|   Both Higgs derivatives at the Q1 root give full-rank charged Yukawas.
|   Direct CKM and all nine within-sector mass ratios miss the 1 TeV targets.
|   Open   Matched charged Yukawas, CKM/PMNS, neutrino masses and the
|          all-orders selection rule or coefficient for Planck-scale QQQL.
|
+-- Q4 Lorentzian spin 2, Newton normalization and the vacuum term [7]
    Fixed Regge/one-loop ensemble with all nine heavy masses in the window.
    With measured G_N and a nonnegative local vacuum coefficient,
    the signed mean gauge residual satisfies max_i |E H_i| > 2.433 in 2*pi*alpha^(-1) units.
    Independent fixed cubic normalizations require |a_X|/(|a_E|^(4/9)|a_C|^(5/9)) > 48.2 for exact joint matching.
    Two fitted cutoffs on the three-ordinate construction attain the prescribed local vacuum value Lambda*G = 1e-122 along with measured G and all three mean gauge targets.
    A positive mixture of charge powers, even with up to ten positive quadratic denominator factors per term, cannot close both sectors.
    Open   Covariant massless helicity +/-2, G_N and positive
           Lambda_cos*l_P^2 ~ 1e-122 without a horizon input.
~~~

- [1] 原四问与主联络。Higgs 势的形式、符号与系数仍为附加输入。[原四问](https://github.com/the-omega-institute/trureturing-books/blob/922710c051722190bc2a6c31150f900aed569464/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#L585-L591) · [Higgs 势](https://github.com/the-omega-institute/trureturing-books/blob/922710c051722190bc2a6c31150f900aed569464/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#L356)
- [2] 在指定荷与权重下，49 点精确计算 Haar 变分，唯一选出两个低次系数。[变分前提与证书](https://github.com/the-omega-institute/trureturing-experiments/blob/dd7587830b7c503ea0de44bab3559ddb54503f08/experiments/ch39-omega-research/standalone/ch39-finite-cubic-selector/README.md)
- [3] 在极限双钟环面上用一圈重阈值和耦合轻场跑动求解相位与一个质量单位。实际零点的固定容差命中计重下密度大于 $1.6\times10^{-38}$。此前 $a\approx0.3829$ 的根属于另一分支，其原单项式谱未通过质量窗。[绝对匹配与实际零点证书](https://github.com/the-omega-institute/trureturing-experiments/blob/dddd962e13793d2321c3d68979c9350863ba709d/experiments/ch39-omega-research/standalone/ch39-cubic-absolute-gauge-masses/README.md) · [早期根与质量谱](https://github.com/the-omega-institute/trureturing-experiments/blob/8a755b4f6286576ebefb19c9dafa68983c4b4001/experiments/ch39-omega-research/standalone/ch39-cubic-joint-gauge-root/README.md)
- [4] 有理区间与完备格点枚举给出指定半宽 $4\times10^{-19}$ 弧度方窗内的共同循环阶数及唯一最小阶见证。最小性限于该方窗，实际零点首个通过编号仍待确定。[精确有限枚举](https://github.com/the-omega-institute/trureturing-experiments/blob/21201a356a77a868fd84d41609cae074ea368152/experiments/ch39-omega-research/standalone/ch39-finite-cyclic-gauge-box/README.md)
- [5] 两个同站顶角为指定 $SU(5)\times SU(10)$ 模型的全部非零重物质赋质量，每种重表示只有一个壳值场。单轨道满秩迫使每字符一份，两个因子的立方反常独立相消要求两种轻表示各净三份。纯左手投影还须由作用导出。[条件性族数证明](https://github.com/the-omega-institute/trureturing-experiments/blob/9823a9ce22188a8b8e6553253f76a42c2e070110/experiments/ch39-omega-research/standalone/ch39-heavy-gap-forces-three/README.md)
- [6] 同一极限根、49 点立方与取向下，两种树级 Higgs 导数的直接 CKM 与 Yukawa 读数均未通过 1 TeV 比较。各部门单独作常数重标仍无法改变对应质量比。[同根直接比较](https://github.com/the-omega-institute/trureturing-experiments/blob/bc0f815eae87cc1d43c1e4aeba1cbf345a2b3d78/experiments/ch39-omega-research/standalone/ch39-cubic-passing-root-flavor/README.md)
- [7] 固定中心输入、裸引力归一化和绝对真空项，在同一实际零点概率律下对有效作用系数取平均。九个重质量逐样本满足物理窗时，规范余差允许带符号相消，仍受图中下界约束。[带符号平均排除](https://github.com/the-omega-institute/trureturing-experiments/blob/10fb750b6d1fe1e266a9aa8e19f7406503d8d1c4/experiments/ch39-omega-research/standalone/ch39-gauge-residual-newton-budget/README.md)

**Q1 的素数 19 窗与规范阈值。** 原立方桥采用物理荷 −4、1、6 的分裂磁壳质量与耦合轻场跑动时，在逐高度无规范单点项的标量背景上，以共同正权对实际零点作退火或淬火平均，投影逆耦合缺口仍大于 4.393276315。[推导与高度 2048 的复算](standalone/ch39-prime19-annealed-gauge/README.md)

**Q4 的裸 Regge 整体标量涨落。** 固定素数 19 双窗的四次 sinc 权重及其返回概率倾斜均有有限均值、无限方差。精确尾阶为 $x^{-3/2}\log x$。同尺度六次窗保留单素数频带并使方差有限。物理横向无迹传播与局域曲率响应仍需独立的度规源推导。[书面证明与实际零点复算](standalone/ch39-prime19-regge-fluctuations/README.md)

**Q1 与 Q4 的共同标尺。** 在归一化的固有时 Laplace 混合律下，全部实际零点高度的线性取样唯一确定概率律。平方取样即使覆盖全部实际零点，也存在保持样本完全相同的正密度族，其两项裸热谱矩可局部独立变化。若真实律只有有限个原子，两种完整取样都能识别它。实际素数相位如何从同一作用给出 Laplace 读数仍待推导。[书面证明、首十零点 Arb 复算及全尾界](replay/ch39-full-zeta-cutoff-sampling.md)

**Q2 的定通量费米权重。** 在指定荷一 $3^4$ 裸 Wilson–overlap 上，空间周期、时间反周期时，$(1,1)$ 通量保留三个负手征零模，平直背景无零模。矢量型质量调节的行列式比首项为 $C\mu^3$，$2.4798<C<2.4800$。全周期平直背景有十二个零模，同一比值改为 $\mu^{-9}$ 阶。[证明、Weyl 源饱和与复算](standalone/ch39-grounded-overlap-ap-determinant/README.md)

~~~text
实际黎曼零点高度 × 十九点贝伦德壳上的两条弧差
|
+-- 跨四问检验 [14]   同一指定有效作用和读出规则，代入参考 2,852,211,511 与留出 766,838,725,799
|                 两枚均以第 11,661 枚标定的味字典通过正向 13 项容差。指定荷三 Serre 背景中，
|                 在连续统和充分细的重叠格点上，两枚的各物质权均为 (3,0)
|                 固定紧致化标尺 M0 = 2e16 GeV、各自角中心。参考在 y_t(1 TeV) 取 (0.86198,0.86213)
|                 内某值时于约 4.82961e14 GeV 精确交汇。留出在 y_t = 0.8573 至 0.8659、
|                 跑动能标 1e13 至 1e15 GeV 的整个窗口中，逆耦合极差 > 1.0686
|                 给定反射势及参考能量和驻定标定 -> 参考有正能量半径极小
|                 留出在 |log(M/M0)| <= 1/5、距自身角中心的 H 范数 <= 2e-5 内，
|                 若有限素数份额局部极小且半径驻定，则 V < 0
|                 [15] 五站三次读数（各误差 <= 1e-5）加同钟的极点接地中性站点返回
|                 （绝对误差 <= 0.08965818802599） -> 在高度 <= 3e11 的 1,126,299,962,135 枚
|                 计重正零点中唯一辨识参考编号。作用如何选出该编号仍待推导
|
+-- Q1 规范与希格斯 [9]
|                 给定三次弦权桥的重阈值匹配及磁壳质量试配 -> 联立求解轻规范和汤川流后，
|                 原 [7.59,7.63] * 1e14 GeV 窗内，低端匹配仍需绝对值 > 3.61752 的负逆耦合投影
|                 秩五谱可在高能窗交汇。若体希格斯 ≤ 130 GeV、KK 标尺 ≥ 10^16 GeV，
|                 一圈尖阈值在 1 TeV 至 10^15 GeV 无交点
|                 秩五另加完整规范与希格斯塔时，任意 KK 标尺在原高能窗均无一圈交点（h ≤ 130 GeV）
|                 秩九谱可兼得轻内动量和交汇，所得能量约 1.27 × 10^10 GeV。其正几何质量单独给出 v = 0（正四次项）
|                 若允许万亿条短线及逐相位调扭转，尖阈值可达 10^13 GeV，高圈控制缺失
|                 原生荷三族的五座正费米子塔在碰撞邻域无一圈交点，任一交点要求有带荷质量低于 KK 标尺的 1/√3000
|                 原五步取样：原高能窗仅余一种自旋，中心输入下前 257 枚排除 242 枚，渐近排除下密度至少 94.408%
|                 相邻步取样：固定 KK 标尺为 2 × 10^16 GeV，同一连续相位兼有三个同手征零模与约 6.6994 × 10^14 GeV 的一圈交点
|                              实际零点在两个固定能标可任意逼近该交点，逐容差有正下密度，精确命中编号待定
|                 原五塔正交点：若周期味中性希格斯作质量探针且附加质量平方非负，探针质量大于 3.72 × 10^9 GeV
|                 609 的两处热迹力允许两个能级的等重迹对照。原窄角盒的力根消失，新宽窗极小仍通过共同规范容差
|                 609 壳的 Maxwell 短线是 SM 单态。若要求树级质量 ≤ 130 GeV，须有 g_q < 5.581 × 10^-15
|                 固定两档模型的低、中支角带内可逐编号调顶初值取得精确交汇。
|                 在 U_0.005 上认证计重下密度至少 5.88 × 10^-12，首个命中编号待定
|                 配上两组固定正定味核后，两个对应精确角子段至高度 10^10 的同编号联合命中均为 0
|                 外支第 2,852,211,511 枚固定自身双钟，可调顶初值使三规范精确交汇。第 1,665,780,304 枚全顶带排除
|                 固定顶和电弱中心时，两枚外支均可在原边际带内分别调强输入，各有唯一交点，所需强输入相距逾 7.44649 × 10^-6
|                 原两档物质势的五循环绕行下界为 6.45261。真实等权双素数 609 路由排除低角正支与两枚外支
|                 [5] 原单位磁壳共用质量单位时，物理荷分裂的三份重费米子有效质量比 < 7.740，原立方桥一圈阈值要求 > 21691.97
|                 [6] 同一裸正热迹的共同质量平方平移使平直 Jordan 势严格下降、动态度量的 Einstein 势严格上升，唯一有限极小在对称点
|                 待解　两圈重阈值须使三支在 10^13 至 10^17 GeV 交汇，并给出希格斯极点质量与电弱尺度
+-- Q2 手征与三代 [10]
|                 给定周期 3^4 格点、单位电荷和外加通量 k12 = k34 = 1 -> 两对相互对易的
|                 九阶 Weyl 磁平移要求复载体维数为 81 的倍数。格点坐标承载平移，另与
|                 接地壳因子张量相乘。壳上 11、17、19 各取一条不变线给出秩三质量投影
|                 另在指定荷三的 Serre 模型中，自对偶联络在每个平坦扭转下恰有三个同手征零模
|                 首枚实际零点的贝伦德弧首钟沿五步循环给出五点，稳定秩二丛的荷为 5 − 2 = 3
|                 第 2–257 枚实际零点和平滑中点全都给三代，8 个编号跨过固定的行列式余量阈值
|                 首钟趋整周时，三单位荷集中于原点，短线的带荷端点最低平方质量为 7/40 个 KK 标尺平方
|                 全部 16 种共同自旋与短线角上，第四、第五轻表示的端点平方质量分别至少为 KK 标尺平方的 97/490、11/50
|                 改用相邻步，在半周期三个位置各集中一单位荷。固定非零 Weierstrass 半周期条件时，这是整格最短取样步
|                 五处纤维相同仍容许荷 −2 的反手征场，跨等变丛的普通作用最小值为 16π²
|                 五循环等变且标记截面零点互异时，最小正荷为三。允许点带重数后已构造荷二反例
|                 十三格的指定表示另有净指标 +3
|                 609 壳保留有标号路由且传播对全 S29 等变时，任取内部分次至少留 22,406,631,069,732,323 维核
|                 内部指标 +1 至少多留 16 维且可达。物理分次与局域算子仍待确定
|                 [1] 共同相位热模型在 β = 1、耦合绝对值超过临界值时，三通量在正整数扇区唯一胜出
|                 待解　从作用选定拓扑荷，在相互作用四维格点得到恰三代且排除镜像
+-- Q3 汤川与质子 [11,12]
|                 给定十九站磁壳的高斯核与家族投影 -> 精确消元并计入诱导动能后，线性化铅笔
|                 在所有高度的候选质量比分别为 top/up < 14、bottom/down < 27，
|                 而 1 TeV 参考跑动汤川比各 > 136000、> 1000。物理汤川顶角仍待推导
|                 给定局域厄米 CAR 完成和守恒重子数的参考 -> 46 维局域规范单态空间的
|                 无限温中心方差增加 (2496/23)|c|^2。共同作用尚未选定 QQQL 接触系数 c
|                 在稳定三代块上，轻体希格斯的单平面波顶角与夸克层级要求额外轻谱
|                 秩五轻谱有弱混合反常，保留的味群限制单重子数破坏算符
|                 等权双素数的正双投影把下型质量层级、CP 与 609 角盒的路由自由能差联系起来
|                 第 8,533,062,591 枚两素数钟固定时，整片 1 TeV CKM 四角盒及独立质量差比盒内可逐输入反演六个严格正振幅
|                 临界线自然幂幅的首尾相关模受中间对角限制，任意有限素数正源和共同等步长均与 1 TeV CKM 参考盒不容
|                 各源步长可以不同。对允许的基线，源协方差离正对角的最小相对算子误差必须超过 0.296，两源须超过 0.304
|                 原六枚规范候选的自然双素数连续幂与正定核：9,246,927,185、17,407,131,733 可行，其余四枚排除
|                 允许逐态正权的原十九态三角色生成律排除 9,246,927,185 枚，17,407,131,733 枚有正权见证但无等重恒模配对
|                 十九站整数偏移保持置换符号律时，极点制备和全温图 Gibbs 均被两个 CKM 全盒排除
|                 十九态均匀壳按置换符号翻转整数编号时，两个高位 CKM 盒在任意半径都因七态固定锚点而排除
|                 两锚共用相对编号权重时，固定 CKM 点对最小半径 4 且至少五枚。闭盒内可在半径 3 选取点对
|                 再共用对角源强比时，整盒在半径 3 严格分离。半径 4 用同一密度 1/25 与同一五权命中两套四角及精确质量差比
|                 同一十九点壳作 S3 不变制备，符号等变的共同偏移在半径 609 内排除两锚的全 CKM 相容集对，联合距离 > 0.2852894
|                 允许各源独立的等距幂次后，五枚零点各有味谱见证，新增三对。固定同一幂对时任意两枚不能同时通过
|                 第 2,852,211,511 枚实际零点即使允许独立整数幂距，两列正核模型也无法复现 1 TeV 味盒
|                 自然双素数相干模型的前 961 枚正零点中有 444 枚通过 CKM 闭盒。固定素数对仍须重选归一正核
|                 自然双素数幂幅允许跨源正定相干核时，六种分配只剩一种，35 对素数各有正长度的可行相位弧
|                 固定同一编号和素数角色，六正整数拟合四角及独立质量差比的最小最大系数为 2483
|                 第 2,852,211,511 枚可调顶初值精确规范交汇。原 2,3 相位下重选六正幅值也可达味中心，整数闭盒最小最大系数 1293
|                 原 (2,3) 相位下共用六非负味幅，第 2,852,211,511 枚与另六枚逐对全排。七枚共 19 对排除，两对待判
|                 六振幅冻结后，中支角与质量比的首枚共同零点是原标定编号 8,533,062,591。下一次回归待定
|                 最小整数双源冻结后，百亿高度中支角与完整味盒仅有标定编号，独立回归待定
|                 质量差比与有号 CP 各放宽 ±1% 的预设盒内，低高幅各自闭窗与实际相对相位在高度 10¹⁰ 内无共同零点
|                 两质量/CP 支的完整 609 真空判定择高振幅支，低支在整个物理能标窗失配
|                 一处源零点与独立非负振幅给出唯一相位方程。实际双素数钟排除既有六枚规范候选
|                 两个新短线窗与精确质量/CP 相对钟在高度 10^12 内无实际零点命中
|                 两枚高编号见证在所验有限高度窗排除正对称单调核及连续均匀高度的最近零点核
|                 三通量的完整磁平移禁单次 QQQL。七权常曲率分裂只共享 C3，费米约束后每个手征方向容许 19 个算符
|                 [7] 固定同一实际零点和两槽时间配对时，c₆ = 0、1 的无费米源权重逐背景相同，规范单态 QQQL 关联分别为 0、288i
|                 [2] 共同单三重态保持 C3 协变时 J = 0。首零点指定混合空间与质量矩阵给 J > 0
|                 [3] 单位边权全图保留自由极点，共用质量平方标尺时直接读出的质量比 < 26.18
|                 待解　从作用推出质量层级、混合和 CP、重子数选择定则与质子寿命
+-- Q4 引力与尺度 [13]
|                 给定第 11485 至 11490 枚实际零点各自的锁定有符号谱与实测 G，裸 Einstein 项、
|                 裸体积项、绝对树级真空能均为零 -> 两个热谱矩共用任意正截断混合并匹配 G 时，
|                 Lambda*G < -47.67631
|                 普通八维 Einstein–Yang–Mills 的纯内自对偶四环面只容许负外部曲率
|                 裸正 Dirac 完整热迹沿整体度量缩放严格增加，排除尺度可变的紧致欧氏乘积驻点
|                 静态光滑四环面：混合零能量条件排除正外部曲率。荷三固定路径味场也排除平直外部
|                 纯 SU(2) 荷三在任何平坦四环面均无法满足该方程所需的常能量密度
|                 两对四球的形状权比受同一正质量谱约束
|                 原六枚全顶带规范候选在指定壳统计与三项局部幂次下均无 Minkowski 或 dS 联合极小
|                 固定中性磁线的正谱对数可在指定辅助背景下给角度、素数相位及半径的联合局部极小
|                 指定路由相对熵时，21 源在 6.8 纳周带内唯一均分给 29 汇，有限随机路由有统一值误差界
|                 [8] 配对物质逐热时消去自身平直真空，保留局部 Einstein 和 U(1) 动能。叠加原单位正 Dirac 谱项仍有 ΛG > 4π/25
                  待解　四维无质量自旋二传播子、牛顿常数、不输入哈勃半径的真空能标度
+-- 十九点迹算术   [4] 固定极点后的 36 个谱比窗中，只有 11、17、19 对应的 3 窗含素数幂
                  原非零差角的多素数连续相位最优值无法被实际零点精确同时取得
                  同两力下，742 个独立十九态因子为锐阈值。固定 609 位点时，194 个不相交对为锐阈值
                  等距有限阶梯需 1920 个独立占据模，1920 模每模至多 248 层时不足。二层费米占据的锐阈值为 4618 模
                  高度 3×10^9 内，两支原选角窄盒的四个有号闭窗均无实际零点，覆盖前 9,064,192,826 枚计重编号
                  高度 (3×10^9, 4×10^9] 的两支原选角窄盒四个有号闭窗均无实际零点，排除 35,444,828 个闭高度窗
                  另有更高编号通过较宽规范容差
                  29/21 加两素数 0.001 周门，排除高度 10^10 内的实际零点
                  宽至 20 纳周的两符号双门全部排除，609 角盒有严格每源自由能差
                  609 整路由在 x、x/2 的两力逐处容差 0.001，普通等权迹的精确最小维数是约 1.3357040633 × 10^420 的 421 位整数
                  609 路由在居中 Poisson 制备下有严格全号平均与正温下界，绝对真空基线仍需独立标定
                  固定正宽相位邻域有正自然密度，单素数精确命中仍待检验
                  等权标签配分发散，固定泊松制备有可认证的有限最大质量搜索截止
~~~

十九点壳的坐标三循环在三条定向素数线上给出共同几何荷。指定锁定轮廓的同站重质量满秩，轻场的直接同站 Yukawa 没有代际非对角元，且原单位幅磁跳跃漏出所选三线。[几何重子三重性与局域性证书](replay/ch39-geometric-baryon-triality.md)

原双钟磁输运在六维定向字符上，经坐标镜像复共轭作幂差，一次和二次至多有一、两个正方向。首枚及八枚指定实际黎曼零点的三次差恰有三个正方向。在指定的自由 Wilson–overlap 质量规则下给出三份轻模。[次数证明、实际零点与换相证书](replay/ch39-magnetic-cubic-family-index.md)

固定锁定真空中，单一轨道接触经分腿三循环协变传播和精确高斯消元后仍至多秩一。首枚实际正零点的原单位幅磁跳跃给出跨带条目。[单轨道秩界与磁输运复算](replay/ch39-single-orbit-chiral-rank.md)

接地壳的四维标量单态与弱瞬子条件合并后只允许正家族数三。原零点窗的三条素数固定线中，仅 19 线属于该单态空间。[手征分支的轨道谱、反常容量与 CKM 下界](replay/ch39-grounded-family-selection.md)

[9 轻场耦合流](replay/ch39-cubic-bridge-coupled-light-flow.md) · [10 单位磁通平移](replay/ch39-unit-flux-translation-rank.md) · [11 高斯消元与诱导动能](standalone/ch39-family-schur/README.md) · [12 QQQL 中心方差](standalone/ch39-af-gut-qqql-centered-variance/README.md) · [13 共同正截断混合](standalone/ch39-locking-gravity-supertrace/cutoff-mixtures.md) · [14 四问留出检验](standalone/ch39-four-sector-alias-holdout/README.md) · [15 接地站点返回](standalone/ch39-grounded-site-return/README.md)

- [1] Q2 的常曲率热模型对共同相位取均匀测度。β = 1 时，临界耦合在 (458.0375, 458.0378) 内。耦合与测度由模型指定。[推导][map-flux] · [有理区间证书][map-flux-receipt]
- [2] Q3 的单三重态含三个互异的旋转字符。改取 11、17、19 三个能带的各一条 C3 不变线，在首枚实际零点用指定的两组磁拉普拉斯压缩作质量平方矩阵，得到 J ≈ 4.69026 × 10⁻⁶。[单三重态证明][map-cp] · [首零点推导][map-mix] · [区间证书][map-mix-receipt]
- [3] Q3 的全图上界适用于荷 −4、2 及带钟边的任意酉因子，保留原零钟边的 Berry 输运。共用正标尺令质量平方正比于本征值时，原问要求的 10⁵ 层级超出此范围。[精确谱界与复算输出摘要][map-mass] · [归档复算包][map-archive]
- [4] 算术的 36 → 3 使用半宽 2⁻¹⁵ 的固定窗。三个素数都在窗中心。精确素数算子计入正反跃迁后的秩为 18。[显式公式与尾界][map-windows] · [逐窗证书][map-windows-receipt]
- [5] Q1 的原立方弦权桥采用中心低能输入与指定一圈玻色阈值。保留十九站与单位边权，按物理荷 −4、1、6 作秩三等距压缩，取平方根并共用质量单位。固定零钟边 Berry 输运时，分裂上界对全部双钟相位成立。[尺度消元、精确谱界与 Arb 复算][map-bridge-threshold]
- [6] Q1 与 Q4 共用的裸局域 Dirac 作用取场无关的归一正 Laplace 测度和共同质量平方平移，仅保留常数 Higgs 与线性曲率阶。有限见证用第 35 枚实际零点的十八站接地块。[变分证明及区间与有理复算][map-higgs-frames]
- [7] Q3 的两槽有限完成式固定参考零点 2,852,211,511、主联络及二次读法。四场插入采用无量纲格点归一。质子寿命仍需动力学时序与连续统匹配。[逐背景证明与整数外代数复算][map-finite-qqql]
- [8] Q4 的一圈物质块含两复标量与一矢量型 Dirac 场，取最小耦合、匹配的平直外谱、同一十八模质量谱和归一正热时权。洛伦兹自旋二传播与绝对牛顿尺度仍待从作用推出。[带号热系数与第 1、35、36 枚实际零点证书][map-paired-heat]

原双角磁性三次差的正谱投影在首枚实际零点给出正定的二维角向度量。双角四单形与同一高度曲线的四单形分别有六次和十次体积上界，两种处方均有严格正的有限外在体积见证。[Q4 的度量、证明与复算](replay/ch39-magnetic-cubic-projector-metric.md)

[map-shell]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-shell-clock-holonomy.py
[map-flux]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-flux-origin-integral.md
[map-flux-receipt]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-flux-origin-integral.json
[map-cp]: https://github.com/the-omega-institute/trureturing-experiments/blob/22dfb2e3a1553b338723d3cb5733745eda4dd248/experiments/ch39-omega-research/replay/ch39-grounded-triplet-cp.md
[map-mix]: https://github.com/the-omega-institute/trureturing-experiments/blob/9af2f66a4c4e44ba0744eb4dfc1eabde04c693cb/experiments/ch39-omega-research/replay/ch39-mixed-prime-family-direct-mass.md
[map-mix-receipt]: https://github.com/the-omega-institute/trureturing-experiments/blob/9af2f66a4c4e44ba0744eb4dfc1eabde04c693cb/experiments/ch39-omega-research/replay/ch39-mixed-prime-family-direct-mass.json
[map-mass]: https://github.com/the-omega-institute/trureturing-experiments/blob/8d55834530d485526cdda963bcd9c26ab7b2b307/experiments/ch39-omega-research/replay/%E4%B8%8E%E9%92%9F%E6%97%A0%E5%85%B3%E7%9A%84%E5%8D%81%E4%B9%9D%E7%AB%99%E5%8E%9F%E5%A3%B3%E8%B0%B1%E5%AE%BD%E4%B8%8A%E7%95%8C.md#单位边权下的精确谱界与质量比
[map-archive]: https://github.com/the-omega-institute/trureturing-experiments/blob/8d55834530d485526cdda963bcd9c26ab7b2b307/experiments/ch39-omega-research/ch39-omega-math-replay.zip
[map-windows]: https://github.com/the-omega-institute/trureturing-experiments/blob/0f66ffb57accee8b1a209ce261d3259de86f0de1/experiments/ch39-omega-research/replay/ch39-grounded-shell-prime-transitions.md
[map-windows-receipt]: https://github.com/the-omega-institute/trureturing-experiments/blob/0f66ffb57accee8b1a209ce261d3259de86f0de1/experiments/ch39-omega-research/replay/ch39-grounded-shell-prime-transitions.json
[map-bridge-threshold]: https://github.com/the-omega-institute/trureturing-experiments/blob/595e9ed7cb09718209d1ae8fc0561b05ca8ed9ed/experiments/ch39-omega-research/replay/ch39-bridge-magnetic-mass.md
[map-higgs-frames]: https://github.com/the-omega-institute/trureturing-experiments/blob/e0a5b986dc7583ca10252f26be89f4bcef865da2/experiments/ch39-omega-research/replay/ch39-common-shift-higgs-frames.md
[map-finite-qqql]: https://github.com/the-omega-institute/trureturing-experiments/blob/732944d5ec3068d4f0bb752b648ceb1aff7b1d17/experiments/ch39-omega-research/replay/ch39-af-gut-finite-qqql.md
[map-paired-heat]: https://github.com/the-omega-institute/trureturing-experiments/blob/9538c8744c9a618829e253a92e94681beee0d5fb/experiments/ch39-omega-research/replay/ch39-paired-matter-common-heat.md


[双点维数、精确整数阈值和适用范围](replay/ch39-routed-two-reading-state-bound.md) · [Arb 复算](replay/ch39-routed-two-reading-state-bound.py) · [复算包](ch39-omega-math-replay.zip)

用零中心、宽度 $1/2$ 的 Poisson 制备，原两支窄角的命中率严格小于 $1.449967033424\times10^{-7}$。$29/21$ 再加两素数实际相位门后严格小于 $1.617614666\times10^{-8}$。精确计重尾界覆盖全谱，Haar 开窗给出正质量。[十亿高度的闭窗覆盖图](replay/ch39-two-gauge-angle-zero-billion.md) · [推导与范围](replay/ch39-centered-poisson-gauge-windows.md) · [逐盒与逐格证书](replay/ch39-centered-poisson-gauge-windows.json) · [复算](replay/ch39-centered-poisson-gauge-windows.py)

对高度不超过 56000 的全部 72152 枚实际正零点，在原高能窗逐项核对，562 枚恰有一个三支规范交点，71590 枚无根，首次命中第 36 枚。对 562 个规范根再施加原零动量右手源的汤川强度条件 $J>0.49196$，有 515 枚通过、47 枚低于阈值；联合条件最长连续无命中为 743 枚。[完整的规范与汤川交集](replay/ch39-full-catalog-gauge-yukawa-report.md) 只看规范根时，最长连续命中 2 枚，最早是第 5332–5333 枚。最长连续无根 570 枚，从 2798 到 3367。该编号目录的命中比例为 0.778911%，双钟环面的渐近面积另由等分布分析。把目标塔逐一换成同编号平滑计数中点，保持第 35 枚真实参考塔，命中总数为 560。两侧共同命中 322 枚，仅真实侧命中 240 枚，仅平滑侧命中 238 枚，两侧均无根 71352 枚。首个分歧是第 236 枚，只有真实高度打开规范窗。两份命中名单的并集有 800 枚，其中重合占 40.25%。采用事先固定的有限 Riemann–Siegel 主和作一次割线修正，挽回 431 次、新增 66 次误判，使全表的误判从 478 降到 113。少数过大的割线步使高度的均方根误差由 0.239 升到 2.287。将修正值截在同编号的固定 Gram 区间后，均方根误差降到 0.0733，规范根误判为 108 项；真实高度落在该区间外的有 7738 枚。[固定 Gram 截断的全目录核验](replay/ch39-gram-clipped-secant-gauge-results.md) · [有界 Gram 尺度修正保留高度均方误差的渐近首项](replay/ch39-gram-scale-height-variance.md) · 在原目录之后的连续一千枚零点上，先公开两份名单再求全部真实交点，平滑中点找出六个交点中的四个，有限主和修正找齐六个，两列各有两个误报。[事前预测](replay/ch39-next-thousand-secant-forecast.md) · [逐项验真](replay/ch39-next-thousand-secant-verification.md) · [揭盲后逐动量复核六个实际交点，全数通过原汤川条件](replay/ch39-next-thousand-gauge-yukawa.md) · [八种逐号判定与高度误差](replay/ch39-catalog-prime-secant-gauge-results.md) 当编号上限 $N$ 增加时，对每个固定的 $\varepsilon>0$，两种判断有分歧的编号比例为 $O_{E,\varepsilon}((\log N)^{-1+\varepsilon})$。这个渐近界的隐常数与起算编号尚未标定。[素数和矩估计与有序匹配证明](replay/ch39-actual-smooth-gauge-disagreement-rate.md) · [真实和平滑高度全目录对照](replay/ch39-catalog-smooth-gauge-comparison-results.md) · [完整清单与逐编号复算](replay/ch39-decoded-catalog-gauge-first-hit-counts.md)

在高度块 $[T,2T]$ 上，可以直接用素数校正同编号的平滑中点。将 $\sum_{p\le Y}\sin(g_n\log p)/\sqrt p$ 除以 $\vartheta'(g_n)$，再加到 $g_n$。令 $Q=\log T$、$L=\log Q$ 并取 $Y=T^{1/L^2}$。随高度增大，未修正高度的均方误差首项为 $2L/Q^2$，校正后为 $4\log L/Q^2$。证明对全部非平凡零点的正纵坐标按重数成立，有限编号的物理标签由实际计算检验。[有序匹配与短素数和的书面推导](replay/ch39-prime-sum-height-variance.md) · [校正后的两钟落在规范和汤川窗口边界附近的比例](replay/ch39-prime-sum-corrected-phase-boundary.md) · [共同均匀相位原点下的标签分歧首项](replay/ch39-phase-origin-averaged-disagreement.md)

在第 73153–74152 枚上，三种高度都在读取真实值前分别给出了规范和汤川联合预测。实际有 6 个规范交点，4 个通过汤川条件。平滑中点找出 2 个规范交点、误报 5 个。一次割线找齐 6 个、误报 1 个。对联合条件，割线找出 3 个、漏 1 个、误报 2 个。Gram 截断改变了 165 个估计高度，在本段给出与原割线相同的标签。[事前固定的六份名单](replay/ch39-prospective-joint-second-thousand-forecast.md) · [逐号验真及六张计分表](replay/ch39-prospective-joint-second-thousand-verification.md) · [两条汤川误判路径的唯一阈值穿越](replay/ch39-second-matter-threshold-crossings.md)

用同一高度块确定的素数 2、3、5 校正中点，在有完整真值的旧目录 32,728 枚上，高度均方误差下降 49.43%，规范误判从 220 个降至 155 个。第 74153–75152 枚构成另一次独立的事前检验。真实规范交点有 5 个，全部通过汤川条件。三素数找齐 5 个规范交点，误报 4 个。加入汤川条件后，它漏掉第 74894 枚，误报仍为 4 个。该千枚的高度均方根误差以三素数最小，规范和联合误判数均以一次割线最少。三类高度与两类标签均在揭盲前固定。[旧目录全块比较](replay/ch39-prime-sum-published-height-block.md) · [千枚事前预测](replay/ch39-prime-sum-third-thousand-forecast.md) · [逐号验真与高度误差](replay/ch39-prime-sum-third-thousand-verification.md)

在有理网格上先近似计数、再按绝对编号反演，可以把高度均方根误差界压到与当地平均零点间距同阶。在同一旧块的 32,728 枚上，这个预报的均方根误差是 0.15748，规范误判 161 个。作为对照，同块的三素数单步修正分别给出 0.15871 和 155 个。[有理网格计数反演的误差界](replay/ch39-prime-grid-quantile-height.md) · [整块有理高度和计分](replay/ch39-rational-prime-grid-height-block.md) · [最近格点与计数反演分别造成多少错判](replay/ch39-prime-grid-rounding-vs-count-error.md)

RH 还给出所有同编号高度的保护区间。以 $M(g_n)=n-1/2$ 定平滑中点，对每个固定 $\varepsilon>0$ 和充分大的 $T$，每个 $T\le g_n\le 2T$ 对应的实际零点纵坐标均距 $g_n$ 至多 $(\pi/2+\varepsilon)/\log\log T$，重数逐枚计入。把有理网格预测截在经过认证的内侧有理端点之间，每一枚的高度误差都不会增大。证明用 RH 控制零点计数余项的两个单侧值。第五批的数值评分使用实际高度证书，渐近式的起算高度尚未标定。[逐号包含、有限端点及物理窗判据](replay/ch39-rh-capped-prime-grid.md)

在第 75153–76152 枚的事前比较中，实际规范交点有 9 个，7 个同时通过汤川条件。有理网格找到 7 个规范交点、误报 2 个，联合条件找出 4 个、误报 3 个。两种标签的错判数依次为有理网格 4、6 个，三素数单步 6、7 个，平滑中点 9、11 个。三列的规则与阈值均在读取本段真实高度前公开。[冻结清单](replay/ch39-rational-grid-fourth-thousand-forecast.md) · [逐号高度、六张评分和双入口复算](replay/ch39-rational-grid-fourth-thousand-verification.md)

在随后的第 76153–77152 枚，单独加入素数平方项 $4=2^2$，使高度平均绝对误差从 0.12658 降至 0.12118，均方根误差从 0.15688 降至 0.15121。其中 311 枚高度更准、228 枚更差、461 枚相同。两种网格都找到了六个真实联合命中的三个。唯一改变预测的是第 76290 枚；在其实际高度，汤川强度约为 0.94351，原规范窗中无交点。平方项在此增加一次误报，使本段规范和联合两项的错判数各从 5 增至 6。[事前冻结的两种网格](replay/ch39-prime-square-fifth-thousand-forecast.md) · [实际零点与两种分类的逐项复算](replay/ch39-prime-square-fifth-thousand-verification.md) · [平方项的逐号贡献与唯一窗边穿越](replay/ch39-square-height-gain-decomposition.md)

在高度 $[58850,58854]$ 内，先用连续弧模型定出两个同时通过规范与汤川条件的闭窗，再从素数相位读取窗内零点。用前 1,900 个素数生成有限 Dirichlet 和的各项，给 Euler–Maclaurin 余项加上界，并沿水平线认证连续辐角。十二个有理端点的计数给出第一窗为空，第二窗恰含第 76,291 枚。把截断提高到 3,512 个素数，十二个整数逐项相同。这段有限计数用到了函数方程与伽马因子，可独立于 RH 重放。在同一公式中，水平辐角与拱因子还可分别用整数和有理数包围。两种素数截断和两种拱因子展开交叉配对，四组包围在十二个端点逐一隔离出相同的整数。[素数相位与半平面覆盖](replay/ch39-integer-prime-window-argument.md) · [拱因子的有理包围](replay/ch39-integer-window-theta.md) · [从两组有理区间直接得出编号](replay/ch39-integer-prime-window-count.md) 两个窗都采用固定第 35 枚参考塔的同一规范模型，因此其中每个高度的一倍荷磁核都可逆，净指数均为零。在单位色、共同超荷与对角弱链的五表示嵌入中，第二个闭窗的每个实高度都满足 $F(1)=F(2)=F(3)=0$，相反幂给出相同的谱。因此第 76,291 枚通过上述规范与汤川条件时，$Q,L,u^c,d^c,e^c$ 的逐色或无色指数及完整表示指数均为零。整个第二窗各表示的 Wilson 核谱隙皆严格大于 $1/280987$。[第二闭窗的完整五表示证书](replay/ch39-window76291-five-indices.md) [物理窗的确定](replay/ch39-window-first-zero-count.md) · [从素数相位独立重建端点计数](replay/ch39-prime-only-window-endpoints.md) · [固定参考塔上所有规范根的单位荷指标](replay/ch39-unit-gauge-root-index-range-zero.md) · [共同弱链下各表示的线幂分解](replay/ch39-sm-clock38-representation-indices.md)

同一高度段共有六枚实际零点。允许等距时钟自由选取起点和间距，六枚高度的最佳最大误差仍在 $[0.178019672771,0.178019672772]$。这个唯一最优的时钟把第 76,291 枚放在第二物理窗右端之外，至少偏出 $0.1095149$。若强制六个预测点读对两个闭窗，最大高度误差的下确界约为 $0.35762$；再要求时钟在搜索段两端都报出正确的绝对编号，下确界升到约 $0.45258$。因为第一窗含边界且必须为空，两种下确界都只能逼近。[六个零点与最佳等距预测](replay/ch39-prime-six-zero-minimax.md) · [保持物理窗标签的锐误差](replay/ch39-affine-physical-window-cost.md)

在划定这两个窗的十二个有理端点上，直接对平滑主项取最近整数给出的窗内计数依次为 1、0，有限素数认证的计数依次为 0、1。允许给平滑主项加任意截距和斜率后，十二处绝对计数的最小最大误差仍大于 $0.52029$。它超过半个计数单位，因此任何这样的校正都至少有一处取整错误。[十二端点的最优仿射校正及两窗计数](replay/ch39-prime-window-affine-count-obstruction.md)

若允许事后选择单调多项式，并按最近整数取整（半整数向上），能报对十二处绝对计数的最低次数恰为三。一个有理系数的三次式在所有十二处都读对，但在整个 $[58852.54,58852.65]$ 上把实际计数 76,291 读成 76,293。[最低次数及整段误读区间](replay/ch39-prime-window-monotone-polynomial.md)

若要读对 $[58850,58854]$ 内除零点外的每个实高度，实系数多项式的最低次数恰为九。每次跳跃把多项式在真实零点的值固定为一个半整数。四个有理检验点的差商排除八次及以下，一份分段 Bernstein 正性证书验证九次构造。该构造把六个真实跳点都用作插值输入。[六跳阶梯的整段判据](replay/ch39-six-jump-polynomial-count.md)

若改为询问实际零点落在哪个有理格，端点处认证的零点数就能给出编号。要求格内所有高度的标签都相同，第 76153–77152 枚同时判定规范与汤川所需的最粗固定二进格宽恰为 $1/128$。第 76789 枚的 $1/64$ 格内有两个相反的严格内部见证，其实际占用的 $1/128$ 子格全阴。另一方面，第 76290 枚的平方项预报改变源自 1,310,720 行计数表中唯一一行跨阈值，整条因果链可用整数区间重放。[端点计数与精度最小性](replay/ch39-count-cell-physical-readout.md) · [单行整数见证](replay/ch39-omega-square-count-witness.md) · [冻结表上任意编号的锐位移界为两格](replay/ch39-square-grid-uniform-displacement.md)

七位精度只在指定千枚中足够。对每个固定的整数分母 $D$，在高度趋高时，宽 $1/D$ 的一部分格子会同时容纳规范与联合标签均阳、均阴的两枚实际零点。RH 给出每段的零点计数，双钟相位的离散等分布给出这些格子的正下比例。先升高，再细化格宽，混合比例与 $1/D$ 同阶。[同格异号的实际零点](replay/ch39-fixed-precision-mixed-zero-cells.md)

若每格事后选取最常见的标签，在 RH 下先令高度趋于无穷，再令格宽 $\delta=1/D$ 趋零，最优误判比例满足 $\mathcal E(\delta)=\delta\Phi/4+o(\delta)$。规范、联合和整对标签各有自己的异标界面方向通量 $\Phi$，整对标签在同一界面只计一次。旧目录的 72,152 枚实际零点按单位格划分时，整对标签最少误判 271 枚。[最优误判比例与方向通量](replay/ch39-optimal-cell-label-error.md)

从第一枚读到第 77152 枚，77151 对相邻编号中，规范标签翻转 1084 次，联合标签翻转 994 次。对高度 $[T,2T]$ 中的同一模型，已有的正、负相位盒和实际零点的间隔控制给出翻转次数的线性下界，固定物理窗沿每单位高度的连通段数给出线性上界。因此翻转占相邻对的比例与 $1/\log T$ 同阶。精确的系数还取决于实际零点是否命中仅在边界自身改变标签的曲线。[计重零点的翻转计数](replay/ch39-zero-label-switch-count.md) · [方向通量与边界采样](replay/ch39-label-flux-at-real-zeros.md)

第 75153–77152 枚共用同一张三素数计数表、第 35 枚参考塔和同一个汤川阈值。合并两段事前清单，原网格找出 15 个实际规范交点中的 10 个，另有 4 个误报。进一步要求汤川条件时，原网格找出 13 个实际联合命中的 7 个，另有 5 个误报。两段的替代预报采用不同公式，各自的比较保留在对应区间。[前一千枚的逐号结果](replay/ch39-rational-grid-fourth-thousand-verification.md) · [后一千枚的逐号结果](replay/ch39-prime-square-fifth-thousand-verification.md)

三个连续的事前检验共 3,000 枚，有 17 个真实规范交点。平滑中点找到 10 个、误报 11 个，一次割线找到 16 个、误报 4 个。后两段的汤川联合标签也在揭盲前公开。在这 2,000 枚的 9 个真实联合命中中，平滑中点找到 6 个、误报 5 个，一次割线找到 7 个、误报 3 个。首段的汤川评分是在揭盲后计算。

第一支的 512 格预注册盲测保留全部样本，整格通过 6、排除 505、未判 1，独立均匀抽格下同时 95% 面积区间约为 0.431% 至 2.797%。第二支的表示顺序为 $Q,L,u^c,d^c,e^c$，夸克按每色计，双重态已合计其两个弱分量。在共同超荷与对角弱链的嵌入中，普通光滑四环面要求一至三倍荷指数为 $(n,4n,9n)$；第 38 枚给 $(3,2,0)$。空间方盒与输运角的分配是模型输入。[规范与汤川盲测](replay/ch39-phase-density-audit512-result.md) · [闭合五链净指数](replay/ch39-closed-five-link-three-clock38.md) · [五种物质表示](replay/ch39-sm-clock38-representation-indices.md) · [五表示的连续统充要条件](replay/ch39-sm-five-index-image.md) · [电磁反常与中性轻子连续统指标](replay/ch39-neutral-lepton-continuum-index-obstruction.md) · [两枚实际零点允许的电弱消反常方向](replay/ch39-two-joint-zeros-electroweak-anomalies.md) · [四环面平行色与电磁的七个完整权指标](replay/ch39-parallel-color-em-seven-index-image.md) · [共同及共轭味线下的七权指标与三代靶数](replay/ch39-parallel-em-flavor-seven-weight-image.md) 在约定的零 Gram 背景上，把七条规范权线分别与同一最近邻四带 Wilson 模型的占据丛相乘，每个无色权或每色分量的扭曲手征指标都等于三。该味丛复秩二，全域带隙为二。[四带味丛、七权张量及四阶曲率](replay/ch39-nonabelian-wilson-flavor-three-index.md)  · [三模 Berry 味线](replay/ch39-minimal-three-mode-berry-flavor-line.md) · [同一味线与四环面引力方程](replay/ch39-three-family-torus-einstein-maxwell-source.md) · [四模障碍及九模常曲率构造](replay/ch39-minimum-berry-bands-flat-flavor-gravity.md) 在闭欧氏四环面上，取零宇宙常数，并以平凡四元数二丛中秩一投影的 $SU(2)$ Berry 曲率为唯一应力源。无源 Einstein–Yang–Mills 方程迫使度量平坦、投影映射的微分秩处处至多一，故第二陈数为零。最近邻 Wilson 投影虽给第二陈数三，仍受此障碍约束。[四带投影的场方程与精确应力检验](replay/ch39-quaternionic-four-band-flat-yang-mills-obstruction.md)  · [非零陈周期分量的有限程障碍](replay/ch39-finite-range-berry-curvature-fourier-obstruction.md) 在固定轨道基的 $13^4$ 动量网格上，坐标跃迁程数至多为 6 时，完整矩阵采样唯一确定连续哈密顿量。允许程数 7 后，同一批采样可有四种带隙延拓，最低带扭曲的 Dirac 指数分别为 3、2、0、1。[最小歧义程数与精确谱隙](replay/ch39-thirteen-grid-sharp-range-index-alias.md) 对所有程数至多 7 的厄米矩阵族，完整恢复恰需 16 张扭转网格。沿同一方向依次取扭角即可使反演的二范数条件数为 1。固定的四带单参数族只需第三轴的一次半扭转。[最少扭转网格与指标信息](replay/ch39-shifted-thirteen-grid-tomography.md)   · [有理跃迁与适配平坦度规的精确解](replay/ch39-rational-hopping-adapted-flat-gravity.md) · [有限程跃迁逼近调和曲率的显式误差](replay/ch39-finite-stencil-harmonic-flavor-residual.md) · [原支撑的局域半径](replay/ch39-local-flavor-flux-radius-obstruction.md) · [实际 Wilson 方环的等变五格读出](replay/ch39-local-wilson-observable-flavor-radius.md) · [固定味通量的极小作用与读取半径](replay/ch39-flavor-flux-harmonic-action-radius.md) 允许共同 Spinᶜ 提升时，令行列式类由原规范群的整字符给出。五个完整指数取三倍表示维数，在四环面上对任何字符均不可实现；允许改变闭四流形时恰由奇数次字符实现，所得旋量的中心超荷随之改变。[共同 Spinᶜ 行列式和原规范作用](replay/ch39-spin-c-common-determinant.md) 保留全部原超荷时，行列式幂必须为偶数，每个场的补偿字符都唯一，五指标重新满足普通自旋的奇偶约束。若另外加入代普适连续 $U(1)_X$，且没有额外手征弱荷贡献，消去混合弱反常就使 $QQQL$ 的 $X$ 荷为零。[补偿字符与混合反常](replay/ch39-spin-charge-proton-compatibility.md) 若将时间紧化成定向三维空间的保向映射环面，签名恒为零。五个完整指数达三倍表示维数时，全部原群字符行列式都被排除；若另给独立行列式线，恰在单值映射固定非零有理一次上同调类时可实现。[映射环面上的五指标](replay/ch39-stationary-compactification-three-indices.md) 在全局标准平稳、闭空间截面、完整纯 $\Lambda$ 真空的假设下，空间度规平坦。对六类闭可定向平坦三流形，若独立行列式给出五个三代指标且原规范类 $c_1(W)$ 的自由部分非零，空间须为三环面，时间粘合的空间等距须为平移。[平坦空间的等距单值与五指标](replay/ch39-stationary-vacuum-monodromy-chirality.md) · [第五链的分支次数](replay/ch39-fifth-link-threshold-fifteen-yukawa.md) · [四球相对权重](replay/ch39-regge-independent-shape-ratios.md) · [相邻零点的28胞标定](replay/ch39-adjacent-regge-transfer-calibration.md) · [单族与三族的 QQQL 选择定则](replay/ch39-flavor-remnant-proton-selection.md) · [三代通量与重双态质量障碍](replay/ch39-three-family-flux-proton-remnant-mass-obstruction.md) · [秩二味背景的三代指标与质子算符](replay/ch39-nonabelian-flavor-three-index-symmetry-anomalies.md) 在平凡标准模型规范背景上，对角 $SU(3)_F$ 整通量在适配平坦四环面上给无源欧氏 Einstein–Yang–Mills 解；七个逐色或无色权的手征核维数均为 $(3,0)$。加入右手中微子的共轭场可消去指定味赋号的反常，剩余中心禁戒六维重子数改变一单位的算符。普通味单态 Yukawa 在同一对角背景上给不出物理 CKM 混合。[通量、度量与逐权核](replay/ch39-su3-cartan-exact-three-chiral-gravity.md) 在书中等权五步度量上，行列式的有理平方类为 5，零总应力迫使齐次、对易、无迹的 $SU(3)_F$ 曲率消失。单位立方度量则有 $(0,0,3)$ 的逐线指标分拆，核维数恰为 $(3,0)$。[固定度量下的行列式与通量检验](replay/ch39-three-family-cartan-native-metric-discriminant.md) 若固定这个五步度量，只允许齐次、对易、无迹的味通量作应力源，则基本表示中实现 $(3,0)$ 的最小复秩为五。四维复表示可给净指标三，但无法在同一条件下排空负手征核。[最小秩与五条味线的显式见证](replay/ch39-native-five-link-higher-cartan-three.md)   · [味中心、质子与混合的限制](replay/ch39-su3-center-triplication-yukawa-proton.md) 加入一条非零弱 Cartan 通量后，适配的平坦度量可使弱与味的应力互相抵消，七种权仍各有三个正手征零模。[弱通量、总应力与逐权核](replay/ch39-coupled-weak-cartan-three-chiral-gravity.md) 固定等权五步度量并计入弱场与味场的全部应力，在标记规范约化、齐次整通量和通常 Yukawa 味赋号下，逐权核 $(3,0)$ 强制标准模型规范曲率全为零。仅保留味场时，标准 $SU(3)$ 不变动能仍有障碍，约化 Cartan 上的非对称正定动能则有显式解。[标准模型通量排除与味动能反例](replay/ch39-native-five-link-coupled-seven-weight-obstruction.md) 所有允许的纯味整通量给出线指标 $(0,0,3)$ 的置换。20 个无标号组合同属一个保向对称轨道，动能相对于标准迹的最小条件数约为 6.10。[通量分类与锐下界](replay/ch39-native-three-flavor-flux-orbits-kinetic-gap.md) 若要求三个正手征零模分别落在三条不同的味线上，标准迹动能已有 $SU(15)$ 的整通量见证。其余十二条线在全部自旋结构下有隙；十五是这种分配的秩上界。[三条独立味线的零应力构造](replay/ch39-native-trace-three-distinct-flavor-lines.md) 若将同一味线上的三个核模式解释为四维轻代，普通汤川赋号的四种选择均留下弱混合反常。味中心禁戒六维重子数破坏项，轻场仍允许高维度的相应算符。[投影轻谱的反常与质子选择律](replay/ch39-native-three-mode-light-flavor-anomaly.md) 这组通量还保留一个三阶平移，三个正手征零模在它之下的相位彼此不同。若各汤川通道各用一个希格斯平移字符且保持该对称，上、下夸克的质量平方可同时对角化，物理 Jarlskog 不变量为零。[共同磁平移与夸克混合](replay/ch39-native-three-mode-magnetic-translation-yukawa.md) 若三个味相位共同读取非负谐波平方弦长，条件数至多为 3，因而无一组通量可用这种动能消去应力。[双钟弦长的锐界](replay/ch39-zero-clock-chord-flavor-conditioning.md) 这个上界也适用于任意有限维味表示，只要每组由三循环互换的权共用非负谐波系数。[任意味表示的条件数界](replay/ch39-weyl-orbit-clock-kinetic-bound.md) 改用四次弦长后，一组六阶单位根给出零应力。[四次动能与场变分](replay/ch39-quartic-zero-clock-flavor-witness.md) 若把味相位当作独立动力学变量，且全部角能只由这三条通量的四次弦长贡献，则所有正动能驻点都留下非零应力。[角驻点的全域排除](replay/ch39-dynamical-flavor-clock-stress-stationarity.md) 中心不变的两项响应 $|1+2g^3|^2$ 允许正动能的零应力解。固定通量与度量时，一组六阶味相位在整个辅助场 $g\in SU(3)$ 上取得最小能量。[味场全局最小值](replay/ch39-center-cubic-flavor-energy-minimum.md) 这套三次幂响应的零应力相位在双钟环面上恰有九个，原壳两钟在任何共同实高度都不能准确命中它们。在实际零点序列上，应力差小于给定容差的密度随小容差线性增长。[九个扭点与实高度排除](replay/ch39-cubic-flavor-torsion-real-height-obstruction.md) 另一种有限构造用同一联络沿十个三角形的 Wilson 回路定义正动能。在固定仿射路径和给定二次传递函数下，联络满足完整的一阶变分方程，平坦度量上的应力为零，七个权各有三个正手征零模。[十回路的联络及度量变分](replay/ch39-symmetric-five-step-wilson-induced-kinetic.md) 只用十三格原五步方向的十种基本方格也能构造同联络解。逐线计数和乐为一的方格数为 $(7,3,0)$，取有限传递函数 $1+2C^2$ 得味权 $(99,19,1)$，恰好消除应力。复算逐一核对全部 285610 个有基点方格；七权手征核采用连续 Dirac 算子。[原生方格的有限复算](replay/ch39-native-plaquette-finite-wilson-flavor-kinetic.md) 用原壳双钟规定同一联络的平坦部分，两个钟角共同排除会带来负手征零模的和乐。在这个固定通量模型内，每个正实高度都给出七组 $(3,0)$，覆盖全部 16 种自旋结构和有限阶平坦标准模型权。手征计数因而还不能选定零点编号。[双钟扭转及两枚实际零点的谱隙](replay/ch39-real-zero-clock-flat-twists-three-chiral-modes.md) 若标准模型联络平凡，完整家族的 Dirac 质量塔对三支规范逆耦合的一圈阈值修正相等。加入具有指定平坦和乐的规范线后，手征核可以保留，正质量层能沿两个独立方向改变耦合差。[完整谱塔与规范阈值](replay/ch39-native-dirac-tower-gauge-threshold-projection.md) 在固定五步几何上，把短味线沿其零曲率方向拉回，便从原双钟读出平坦超荷相位 $\chi=(x-y)(e^3-e^4)$。沿用这条规则，两枚实际零点都在轻子双重态开始贡献时给出两个独立的一圈阈值方向，七权的三个正手征零模同时保留。[同一味联络的超荷和乐与阈值](replay/ch39-hypercharge-from-native-short-flavor-line.md) 在十三点格上，单回路有理振幅的精确判别最少用 13 个不同幂。只沿正向时最高绕数至少为 156，允许双向时最大绝对绕数至少为 78，两界都可达到。[割圆滤波的最小代价](replay/ch39-thirteen-plaquette-cyclotomic-cost.md) 把这个四次规则直接作用到固定的连续 256 枚真实零点，绝对归一残差最小的是第 131276 枚，约为 0.002210623。[逐号应力证书](replay/ch39-quartic-clock-stress-on-actual-zeros.md) 在固定三线见证上，非负伴随根谱的对角动能比至多为四，应力抵消要求五。三条基本权都活跃时，所需最小权重比恰为九。原钟、标准模型阈值与有源曲率响应尚未定出三条味权的物理动能。[正谱下界与同谱补全](replay/ch39-native-flavor-positive-spectral-weights.md)    · [平坦扭转下完整重双态算子的障碍](replay/ch39-proton-remnant-heavy-bloch-family-index.md) · [周期扭转处的完整重双态谱隙](replay/ch39-zero-index-heavy-periodic-twist.md) 在同一剩余 $\mathbb Z_3$ 下，取一次局域插入、同代 $uud$ 和三轻子外线、电中性希格斯真空。无轻右手中微子时，首个可非零投影的算符为十一维；有轻右手中微子时，九维已经允许。此判据只确定选择规则。[同代夸克投影与逐项收缩](replay/ch39-first-family-proton-selection.md) 若允许全部三代夸克，固定 $\Delta B=-1$，在同一剩余群下 $\Delta L=-3$ 与 $+3$ 的最小轻场算符维数分别为九与十。两种结果均适用于限制到标准模型外场的代数，也适用于另含轻右手中微子的代数。[场组成、非零见证与最低维数](replay/ch39-remnant-baryon-operator-bound.md) 第 38 枚的原标量五链若对相同权输运给同一读数，守恒的 Yukawa 顶点迫使这种剩余作用平凡。允许物种另带额外荷时，两个消反常模型可共享原联络和三代 Yukawa 矩阵，并对同一个 $QQQL$ 算符给出相反选择。[同一五链的荷关系与可辨识性](replay/ch39-arithmetic-remnant-identifiability.md) 对同奇偶的超荷与弱链整数幂 $(h,s)$，若每个物种给同一模三标量并保持 Yukawa 顶点，则 $h=0$ 或 $|s/h|=1,3,5$ 时六维 $QQQL$ 算符必为中性，其余比率容许三种相位。[所有整数幂比率与重子算符的分类](replay/ch39-all-powers-remnant-identifiability.md)

在三代见证味线的固定常通量上，若再要求相同动能系数、总模长恒定和 Maxwell 方程中的凝聚电流逐点为零，最少需五个荷三标量分量。四分量的法丛第二陈数须同时为零和 324；五分量可由射影浸入构造。在平坦乘积度规与普通径向势下，标量方程和有限阶导数的秩进一步排除任意有限分量的定模联合驻点。[无电流凝聚、构造与证据范围](replay/ch39-five-current-free-condensates.md)

若凝聚与磁场强度可以随位置变化，在同一三代味线的临界耦合阿贝尔 Higgs 作用中，三份荷三标量足以给出处处保留 $\mathbb Z_3$ 的涡旋极小解。单位方形上的存在条件为 $e^2\tau>24\pi$。固定体积与复结构的常 Hermitian 度规中，两因子面积比 $1:3$ 唯一最小化能量下界。[联合场方程、阈值与形状](replay/ch39-three-condensate-vortex-shape.md)

把该涡旋耦合到最小八维 Einstein–Maxwell–Higgs 作用时，任意光滑翘曲的四环面都要求有效势在某点严格为负。若保留原平坦 Kähler 涡旋作为无翘曲直积的物质源，任意常数裸宇宙项都无法抵消外部 Einstein 方程所见的变动曲率密度。[共形标量曲率、Monge–Ampère 刚性与整数复算](replay/ch39-three-condensate-vortex-gravity.md)

圆满搬动规范场和凝聚场后，荷三涡旋的第三空间 Fourier 模随单位荷平直和乐精确绕行三次。单位方形的 Bradlow 归一化斜率为 $e^{-3\pi/2}$。用实际零点高度设定和乐，2048 以下的 1,561 项相位和约为 $-23.98357+40.77145i$。固定频率的渐近主项来自 $19^3$，和乐取样是外部输入。[磁平移、首阶证明与有向零点和](replay/ch39-vortex-zeta-holonomy.md)

在荷三涡旋的标记方形支上，取实际正零点给出的两种和乐方向，以 sinc 四次幂加权。截断高度 131072 的配对谐波和落在 [−102.974263, −63.212448]，省略项绝对值不超过 19.880905025227。显式公式的素数侧仅含 19³。取样和素数选择为外部输入。[书面证明](replay/ch39-vortex-prime19-finite-zero-bias.md) · [区间复算](replay/ch39-vortex-prime19-finite-zero-bias.py) · [证书](replay/ch39-vortex-prime19-finite-zero-bias.json)

将味通量从 $(1,3)$ 放宽到 $(1,N)$ 并让同一恒体积形状族弛豫，各扇区的最低涡旋能量随净指标严格增加且为凹函数。加入任意线性实能量权重仍无法使三代同时严格低于二代与四代。[跨通量能量与有限误差证书](replay/ch39-vortex-flux-selection.md)

对每个正通量使用同一个最低磁能带三次读数，有限字符和仅留下通量一与三。素数 19 与高度 2048 以内的 1561 个真实零点使三通量的读数严格最低。[三次磁平移、实际零点与正通量排序](replay/ch39-prime-cubic-flux-selector.md)

在接地球壳的三个素数窗中，每个正向块的秩都是三。按归一化迹等权代入三次探针，前 1561 枚实际零点使三通量的带符号读数最低。单位耦合下正通量能量仍唯一选一。放开共同角的极小阈值约 394.649，逆温度一的热平衡阈值约 446.408。[书面推导与区间复算](replay/ch39-triplet-prime-flux.md)

十九点壳层在零能的原生跃迁从内三站向外的泄漏秩恒为三。跃迁与轨道投影生成 7、6、6 三个全矩阵块。[内三站的动力学闭合障碍](replay/ch39-shell-inner-invariant.md)

常曲率周期环面的实一圈谱不随非零通量的平直味和乐改变。在五步均匀格点上，无源谐波须满足格周期整除谐波次数与通量的乘积。三次坐标标记读数对应外源插入。[连续与格点 Ward 恒等式](replay/ch39-homogeneous-holonomy-ward.md)

保持素数 19 与固定三次磁平移读数，首个不相交高度窗 (2048, 4096] 的 2012 个实际零点仍使三通量的有向读数严格最低。标记耦合临界值从 (405.466550, 405.466551) 升至 (409.312027, 409.312028)。[留出窗、零点纳入证书与耦合阈值](replay/ch39-prime-cubic-holdout.md)

在纯味线三通量参考上，完整的阶 27 磁平移群排除六维 QQQL 及其共轭。在七权常曲率分裂参考上，共同底空间平移构成 C₃。纳入色、弱、自旋及费米约束后，每个手征方向各有 19 个独立不变量，且有非零同族分量。[书面推导与精确复算](replay/ch39-prime-cubic-qqql-selection.md)

同一绕圈原点参与热平衡时，三通量胜出的临界耦合随逆温度严格下降。在逆温度一，有限有理区间为 (458.0375, 458.0378)。[共同相位与正通量自由能](replay/ch39-flux-origin-integral.md)

极点固定后的十八站中性动能各有三个单、二、三重能级。三重能级为 11、17、19；逐站局域的连通相位群为 U(1)。[精确谱重数与局域对称](replay/ch39-grounded-shell-commutant.md)

任意连通边权下，全图非零谱积与单点固定谱积之比等于 19；按度数计量时，等边球壳以极点为根的比值为 15。[生成树、站点测度与素数钟](replay/ch39-shell-weighted-tree-phase.md)

钉住球壳极点，同一中性动能有一重底模和三重顶模，谱比精确为 19。任意弱化 69 条内部边仍保留这个三重谱比。[极点边界与原生素数相位](replay/ch39-pole-dirichlet-prime.md)

十九点单位边幅的中性动能在四个全邻站的三维对比空间上恰为 19；虚次幂读取真实素数相位，有限有理算法验证弦距小于 2^-54。[中性动能中的素数 19](replay/ch39-native-prime-phase.md)

在相同平滑和高度 8388608 下，真素数输入能使三通量胜出，指定球壳近频在所有非负耦合下都败给二通量。[有限零点谱上的通量排序](replay/ch39-shell-prime-flux-ranking.md)

纳入零通量后，实三次素数探针只选择通量大小，两个手征符号并列。自由形状的零通量下确界不取到，锁定乘积形状则在临界处实际并列。[有符号通量排序、形状与反常](replay/ch39-signed-flux-ranking.md)

常曲率参考上，任意正总热时的三次有序热迹中，同号只留通量一和三，混号只留通量一。实源三阶含两种不同的时间积分权。[闭式、锐极值与有限复算](replay/prime-cubic-dynamics/heat-unequal/replay.md)

临界涡旋的曲率项给出密度乘子。共平移保持整组压缩谱，固定相对和乐后，首枚实际黎曼零点可区分正负三通量的密度迹。[涡旋磁压缩、相对绕数与通量反射](replay/ch39-vortex-magnetic-density.md)

十九点原壳的首个钟角热项来自三步闭路。在高度 2048 的实际零点上，共同钟角平移引起的三步项变化小于正规化热作用总幅度的 0.000518892 倍。[闭路热项与三通量裸能差](replay/ch39-native-cubic-proper-time.md)

闭合有向背景的归一拓扑角为整数通量赋相位。外部时间反射容许独立的内部实能量项，其系数仍未由作用确定。素数 19 的实际零点三次迹虚部可区分正负三。[拓扑角、手征测度与有限实读数](replay/ch39-normalized-topological-angle.md)

只用原壳弧角时，对任意词长和全实轴一致重求和，非零整数倍的 $\log 19$ 都没有 Bohr Fourier 系数。有限零点上可以插值。对固定壳读出，全部实际零点与素数相位联合等分布，给出正的均方误差下界。[一致重求和、局部反例与实际零点复算](replay/ch39-shell-bohr-prime19.md)

在正通量热轨道的零凝聚及中心弱参考上，磁平移让五种费米表示和三份味标量的实谱行列式与味和乐无关，素数三次系数精确为零。固定非均匀弱背景时，绕圈热核给出可计算的系数。[磁平移障碍与复算](replay/ch39-prime-cubic-determinant-obstruction.md)

原十九点球壳双钟的固定连续弧词与素数 19 钟精确相等的正零点具有计重自然密度零。单个单位弧词的相等比例为 $O(1/\log T)$。[联合等分布、原路径与第一枚实际零点复算](replay/ch39-shell-word-prime19.md)

取第 11431 枚零点的素数 19 实谐波有限谱，归一正热谱作用消去显式截止幂次后，含色重数的 45 模仍给出裸乘积下确界 $G_N\Lambda_{\rm cos}=2\pi/5$。[同谱双矩、锐界与归一化](replay/ch39-prime-probe-spectral-gravity.md)

七权共同平移须满足四个和乐同余。平行中性 Yukawa 逐块消去原味扭曲。给定球壳差钟剖面时，近临界涡旋七权的归一化三次迹均大于 0.0020098。[共同平移、荷选择律与有理复算](replay/ch39-seven-weight-yukawa-translation.md)

素数 19 的标记三次探针分别使用高度 [0,2048] 和 (2048,4096] 的全部零点。零源下两窗共用耦合门槛约为 409.312027092。实曲率源在任一取向令大通量能量斜率为负时，正通量排序失效。[两窗、取向共轭与锐阈值](replay/ch39-prime19-signed-curvature-two-windows.md)

原十九点球壳的一条 684 步闭路可在原两段实际零点窗保留严格正通量排序。单位振幅下，保留 Berry 相位的两窗耦合门槛约为 423.960926851，按高度零校正后约为 411.112307225。反向扇区的复读数共轭。[标记路径与区间复算](replay/ch39-native-word-flux-two-windows.md)

十九点球壳上的指定四跳投影消去两道弧钟，给出秩三循环。固定有限壳字的频率群排除磁钟三次迹所需的素数频率。[四跳输运与频率障碍](replay/ch39-shell-oriented-word.md)

在 3573 个实际零点上，即使重选全部线性读出系数，球壳三步返回逼近素数 19 实相位的均方根误差仍大于 0.688398。[有限零点误差与八行证书](replay/ch39-shell-prime-projection.md)

十九点全壳的单位边迹首次容纳近素数 19 地址 (342, -295) 时，保留 Berry 相位的度归一化系数介于 1.34437e-612 和 1.34438e-612。[684 步迹的精确系数和整数证书](replay/ch39-shell-near-prime-amplitude.md)

同一平滑权下，684 步的球壳近频与真正的素数 19 在高度 4096 同号，在高度 8388608 有严格相反的符号。[有限零点高度分辨素数频带](replay/ch39-shell-prime-resolution.md)

接地球壳九能级的 36 个对数比值窗中，只有 11/1、17/1、19/1 含素数幂。双向素数算子秩为 18，扣除极点和伽马项后，高度 2²³ 的逐块误差小于 0.815746。[逐窗证明与复算](replay/ch39-grounded-shell-prime-transitions.md)

在该有限零点筛选的三条目标带内，各取坐标三循环的固定线。把秩三有理投影接入指定的四维自由 Wilson–overlap 算子，在任意周期格上得到平方谱隙 1，只有原点有三份轻模。外加 Weyl 左投影后，每份轻模保留两复维。[模型推导与 (L=4) 复算](replay/ch39-grounded-free-overlap.md)

原带电三辐的软化经接地后，在 \(11,17,19\) 三条固定线上的线性修正秩为一，归一迹为 \(-8(2\delta-\delta^2)/45\)。任意谱函数的压缩差均消去 17 线，平方函数可达秩二。两枚原定零点上的 Higgs 迹质量是条件读数，固定锁定模型的重矢量阈值仍为正。[书面证明与区间复算](standalone/ch39-grounded-soft-spoke-family/README.md)

对 11、17、19 三条能带的九个费米模式施加坐标高斯约束，两粒子扇区在 $C_3$ 下有 12 态，在中性 $S_3$ 下有 4 态。先取单粒子固定空间则分别得 3 态和 0 态。壳能 28 的不变配对给出有限热迹差异。[投影证明、局域链与扭转边界](standalone/ch39-coordinate-gauss-fock/README.md) · [整数复算](standalone/ch39-coordinate-gauss-fock/ch39-coordinate-gauss-fock.py)

在固定算术投影和 Wilson 质量下，给四维周期格施加两平面单位通量。在 $3^4$ 格上，区间验证给出净指数 $-3$、恰三个负手征零模，Wilson 谱隙在 $(0.3455097810,0.3455097812)$；中性真空及同通量的 $2^4$ 格净指数均为零。通量与单位荷表示为输入。[证明](replay/ch39-grounded-overlap-unit-flux.md) · [复算](replay/ch39-grounded-overlap-unit-flux.py) · [证书](replay/ch39-grounded-overlap-unit-flux.json)

固定周期自旋、两平面三单位外加通量、Wilson 参数 $r=1$ 与轻质量 $m=1$，荷一重叠指数在 $3^4$ 上为 0，在指定加密的 $6^4$ 上为 $-9$，与同通量的光滑指标一致。十九点接地壳的三个轻质量副本共给出 27 个负手征零模。十二阶 Weyl 约化后最大区间矩阵维数为 576。[证明、证书与独立复算](standalone/ch39-grounded-overlap-fixed-flux-refinement/README.md)

同一 $3^4$ 单位通量的两对单步协变移位具有九阶中心因子，四个跨平面对易关系使维数必须为 81 的倍数。原外格的 81 维表示取到此界。九态算术活跃空间可承载两对三阶钟，该相位在相同格上对应三单位通量。[维数证明](replay/ch39-unit-flux-translation-rank.md) · [精确复算](replay/ch39-unit-flux-translation-rank.py) · [证书](replay/ch39-unit-flux-translation-rank.json)

在同一 $3^4$ 外加超荷单位通量 $(k_{12},k_{34})=(1,1)$ 上，把实际 $6Y=(1,-4,2,-3,6)$ 逐表示代入。Wilson 质量 $+1$ 的逐分量指标为 $(-1,0,0,0,0)$，质量 $-1$ 全为零。计入接地壳和全部色弱分量后为 $(-18,0,0,0,0)$。对任意平坦扭角，后四种表示在这两个质量下都没有重叠零模，因此该读数排除完整相同世代的零模解释。[证明](replay/ch39-physical-hypercharge-wilson.md) · [复算](replay/ch39-physical-hypercharge-wilson.py) · [证书](replay/ch39-physical-hypercharge-wilson.json)

固定同一 $3^4$ 周期格、接地十九点壳投影与 Wilson 质量 $M=2P-I$，外加两平面单位与三单位通量相对中性场的壳指标分别为 $-3$ 与 $0$。重扇区固定为 $-1$ 时，三单位通量在轻质量 $1,3/2,7/4$ 的壳指标为 $0,-27,+27$。区间证书穷尽两组固定链接的实质量穿越。光滑连续比较固定通量与物理环面后取细格。[证明与适用范围](replay/ch39-grounded-overlap-higher-flux.md) · [复算](replay/ch39-grounded-overlap-higher-flux.py) · [区间证书](replay/ch39-grounded-overlap-higher-flux.json)

三枚负手征零模的等权态在 18 个接地壳点上约化为 $P/3$。把站点标记的占据率分配给四价及六价铰链的总负载时，全部 262,144 个标记与 64 个三循环不变标记的最近占据率同为 $19/30$，每单位总负载的短边变分为 $(19-11\sqrt{3})/10$（省去 $1/(8\pi)$）。任意秩的有理或 CM 域正交投影也不能精确配平，包括作用于自旋、时空格和壳联合空间的测量。背景通量、等权态和铰链分配是比较的输入。[书面证明](replay/ch39-zero-mode-hinge-occupation.md) · [精确复算](replay/ch39-zero-mode-hinge-occupation.py) · [完整计数](replay/ch39-zero-mode-hinge-occupation.json)

以被接地极点的 18 条原壳边构造规范协变 Wilson 质量，并用同一个极点联络输运。精确酉分解给出三个正质量块与十五个负质量块。在指定的 $3^4$ 单位通量上，每份单位荷纤维的指数为 $-3$，两份相同纤维的指数为 $-6$。有理四元数复算覆盖所有 18 个壳点，并检验导致质量部门混合的混合回路。极点联络及其通量仍由外部指定。[书面证明](replay/ch39-pole-star-dressing.md) · [精确复算](replay/ch39-pole-star-dressing.py) · [证书](replay/ch39-pole-star-dressing.json)

首枚黎曼零点的三条素数谱线在直接质量压缩下同时给出非零 $J$ 和约 1.2731、1.3011 的上型、下型最大质量比。任意单位相位的全图压缩质量比至多为 $\sqrt{35}$，该切片上严格小于 $\sqrt{87/7}$。[联合味读数与质量比上界](replay/ch39-mixed-prime-family-direct-mass.md)

在高度 4096 内连续跟踪素数 19 相位至一弧度，十九点球壳的带标记闭路最短 684 步。[闭路构造与最短性](replay/ch39-shell-near-prime-word.md)

在同一三分量涡旋上，对七条规范权逐一控制反手征谱隙。若 $0<e^2\tau-24\pi\le1/10240$，每权每色都有三个正手征零模，反手征核为空，最小反手征奇异值严格大于 $217/80$。[七权共同涡旋谱与有理界](replay/ch39-vortex-seven-chiral-kernels.md)

让七条规范权共用平直味扭曲环面。每权的三个实际正手征零模组成秩三丛，其原始第一陈类与非零第二陈类限制全局味基底。弱双重态无扭转映射须在某处降秩，加入指定基底线后有抽象同构。[共同对偶环面上的族指标](replay/ch39-vortex-families-index.md)

在同一七权涡旋上匹配对偶联络后，平行中性希格斯与每种费米子单一的局域 Yukawa 系数给出三重简并质量。三个正手征零模的归一化重叠具有相同奇异值。[三代质量的对偶配对](replay/ch39-matched-neutral-yukawa.md)

沿用第 11431 枚正黎曼零点，把素数 19 的相位写入味线平直和乐，以十九点贝伦德球壳的差钟给定同一实单谐波。方形常通量参考的七权各有三个互异正奇异值，最小值及相邻间隔均大于 0.0615。若 $0<e^2\tau-24\pi\le1/50000$，七权在涡旋上仍同时分裂。单谐波剖面是探针输入。[磁平移推导与区间复算](replay/ch39-prime-holonomy-vortex-zero-mode-splitting.md)

利用涡旋方程给凝聚密度的方差作界，可把七权各有三个同手征零模的共同区间扩展到 $12<\kappa\le40/3$，其中反手征奇异值严格大于 $1/60$。[凝聚密度、热核与手征谱隙](replay/ch39-vortex-density-gap.md)

取磁平移的一个三维特征空间作为凝聚的三个分量，方形与能量所选面积比 $1:3$ 上的七权谱隙均覆盖整个涡旋存在区间。该结论针对所构造的截面组。[三份 theta 截面与全耦合谱隙](replay/ch39-theta-triple-all-couplings.md)

用同一涡旋的标量密度压缩带电 Yukawa 顶点。零和乐下三个 theta 特征空间保留反演双重简并，其余六个空间在阈值附近同时分裂三个带电扇区。按第一个实际零点的素数 $19$ 相位单独移动味线，中心空间也能分裂。整个涡旋区间内各扇区的质量比仍小于 24。[对称性证明与区间复算](replay/ch39-theta-density-yukawa.md)

固定辅助联络后，第 11431 枚零点的素数 19 扭转改变三条带电权的密度压缩汤川比值。方形和面积比 1:3 上的最大层级分别严格小于 1.004172 和 1.002154。[相对磁平移、精确 Fourier 模与有向区间](replay/ch39-theta-prime-yukawa.md)

固定弱丛的行列式，放开无迹联络，并加入同一度规上的电弱双重态。磁通给出对称相的精确阈值和全局极小解，五种费米表示的手征重数在该解上均可计算。[弱场、希格斯和三代味通量的共同极小解](replay/ch39-central-weak-vortex.md)

弱行列式的奇偶性决定哪个规范丛能支持三个平行弱生成元。中心极小解的三支外部矢量磁和乐质量可显式求出。[弱三重态、通量奇偶与三代零模](replay/ch39-weak-adjoint-holonomy.md)

越过弱磁通阈值，二维变分问题给出四维弱能量的精确极小值。破缺侧的首项由三维最低磁能带的四次型决定，其归一极小方向恰有六条射影射线。[弱场破缺侧的最低能量与六个方向](replay/ch39-weak-quartic-selection.md)

在固定 1:3 度规和指定味涡旋上，越过磁通阈值后，五种完整探针表示的反手征核仍为空，正手征重数为 (18,6,9,9,3)。统一的有理区间同时覆盖临界四次耦合处的共存极小值。在该临界耦合线上，阈值以上的全部弱极小解都是分裂解，谱隙覆盖整个破缺侧。[全局极小解、Chern 范数、谱隙证明与复算](replay/ch39-broken-weak-higgs-five-kernels.md)

中心弱磁通的内部应力逐点破坏指定 Kähler 复结构的相容性，光滑翘曲也受积分障碍约束。沿固定平坦形状穿过弱 Higgs 阈值，四维 Einstein 标架势没有非负径向极小值。[逐点与积分证明、尺度势及精确复算](replay/ch39-weak-geometry-gravity.md)

允许弱行列式联络随 Higgs 场变化，同时约束色丛行列式为弱丛行列式的逆。计入两个规范因子的中心曲率能量后，临界作用的极小能量、稳定对分室与上端点均可精确计算。[动力学行列式下的 Higgs 极小解](replay/ch39-weak-dynamical-determinant.md)

沿六条弱 Higgs 极小射线投影三个带电 Yukawa 顶点。参考联络上各通道有一重较大值和正二重值，最大值与二重值之比在 1.10–1.15。正凝聚时，精确的重叠式给出矩阵，近阈值保持满秩，二重值是否分裂取决于实际重叠。[六条射线的带电质量矩阵](replay/ch39-weak-higgs-six-ray-yukawa.md)

在固定弱行列式的同一作用中，放开全部无迹联络和双重态后可精确区分零希格斯、非平行凝聚与平行凝聚三个区域。高端区域的三代树级质量简并由全局极小条件推出。[两条相界和高端三代质量](replay/ch39-weak-phase-diagram.md)

非平行希格斯相若仍有无质量电磁矢量，中性线必须在每个磁通切片携带一个或两个量子，其度数和耦合给出严格的允许窗口。[光子零模与弱通量窗口](replay/ch39-photon-flux-window.md)

固定奇数磁通的弱凝聚在阈值附近保留五种手征探针核，但无法保留标准无质量光子。唯一趋零的矢量质量平方随凝聚强度线性消失。临界四次耦合的分裂支则保留光子与手征核，带电矢量有磁通尺度的谱隙。[BPS 方程、轻矢量与手征条件](replay/ch39-weak-photon-chiral-bps.md)

固定弱行列式的经典中间相中，带电变分及分裂试探把等耦合的无质量光子候选限制在 $2.887074<g^2v^2/\pi<4.126960$（方形）或 $2.887074<g^2v^2/\pi<4.014642$（$1:3$ 度规）。窗内存在性仍开放。[带电 Hessian、平移平均与有理端点证书](replay/ch39-photon-vortex-exclusion.md)

七权涡旋匹配联络的带电弱根是 $A^3$。普通迹 Yang–Mills 的旋磁因子为 $g=2$。两个零曲率方向的根和乐平凡时，外部矢量的最低质量平方为 $+6\pi$，内部物理圆极化的最低质量平方为 $-6\pi$。两个方向的根和乐均取半周时，此带电块严格正。[精确谱、稳定性与复算](replay/ch39-vortex-charged-weak-vector.md)

原高能闭窗中凡有三支规范交点，同一双角上的严格闭合单位荷磁核在整个质量带 $[3.47364,3.47636]$ 可逆，净手征指数恰为零。第 48067、48068 枚都有唯一规范交点。两处若逐边取同站整数次幂，则在整个自由三锥质量窗内，产生 $+3$ 的最小正整数荷都恰为 16。在原质量 $139/40$ 改将单胞十六个角点的输运相乘，两处都给零。选择物质探针及其空间输运会改变手征预测。[全规范根的闭质量带](replay/ch39-unit-gauge-mass-escape-band.md) · [一味质量 1/4 上原五步全角的统一谱隙与零指数](replay/ch39-single-species-full-torus.md) · [同一第 36 枚、三个绕数和两种调节质量的逐核惯性](replay/ch39-single-species-zero36-index.md) · [原角在 0 至 1/4 的低能四态与最小隙](replay/ch39-native-zero36-small-mass-cluster.md) · [原角自 1/4 至 7/2 的连续零指数](replay/ch39-native-zero36-continuous-mass-band.md) · [单味窗内改变磁绕数所得的净三](replay/ch39-single-flavor-window-net-three.md) · [自由谱隙唯一选出的有限格质量及其磁指数](replay/ch39-free-gap-selected-mass.md) · [整窗最小同站荷](replay/ch39-adjacent-mass-charge-threshold-window.md) · [单胞角点的指标](replay/ch39-cell-determinant-probe-boundary.md) · [有限素数重放](replay/ch39-prime-clock-index-witnesses.md)

两钟怎样成为四维空间的输运，决定普通 Dirac 指标能否读出三。在原壳上有 108 对最短四边形可供选择。将其中一对指定为纵向环，让两钟各沿一个横向周期正绕一周，得到 $+3$。若以真实球面弧长为边阻，从两钟自身选取谐流，只有绕数 $(6,-6)$ 的一条独立整数周期。若纵向周期必须保持原壳三循环，在附加的四环面上非零指标属于 $9\mathbb Z$。允许纵向空间成为映入壳 Jacobian 的闭曲面时，旋转不变同调类实现 $+3$ 的最小亏格恰为 3。上述假设对应不同的空间实现，作用如何选择仍待推导。[四边形与四项扫描](replay/ch39-native-clock-pullback-obstruction.md) · [真实弧长的周期](replay/ch39-true-arc-hodge-period-rank.md) · [固定周期格](replay/ch39-shell-cyclic-invariant-periods.md) · [最小亏格](replay/ch39-cyclic-index-three-minimum-genus.md)

原壳六个外站各有一条 724 钟边和一条 804 钟边。用极点辐条闭合成三角环，再按边长对复 Wilson 相位求平均，两项结果除以各自的零钟值就能恢复完整双钟。724 环相位除以平均后的虚部符号还将六站分成两个三元轨道。在附加的二粒子空间里，取一个轨道可实现净三。要求两点始终互异并保持旋转等变时，最小亏格从三升至四。仅测同调类逐个受旋转固定的环量，则只能确定两只钟的三倍角。同样读数对应九个原相位，原高能窗至多在一支打开。[九个相位分支的全窗证书](replay/ch39-cyclic-wilson-gauge-fibers.md) · [Berry 选站及两粒子无碰撞实现](replay/ch39-shell-oriented-symmetric-square.md)

三柄构造还容许直接数出两个手征核的维数。选取与双钟映射同伦的全纯三重椭圆覆盖，给四维乘积配 Kähler 度量及庞加莱线的 Chern 联络，得到三个同手征零模、零个镜像零模。五个标准模型表示共同采用这条几何线、且规范联络从纵向曲面拉回时，按 $Q,L,u^c,d^c,e^c$ 排列的完整核维数为 $(18,6,9,9,3)$，五个镜像核都为零。保持三循环时，每个旋转字符各有一模。若上下型夸克共用这个左手空间，产生质量的标量也保持旋转，则质量非简并时 CKM 的 Jarlskog 不变量为零。选定这套连续几何的动力学，以及能产生观测混合的破缺机制，仍待给出。[完整两手征核与味选择律](replay/ch39-shell-three-unpaired-zero-modes.md) · [五个标准模型表示与共同几何线](replay/ch39-shell-three-mode-sm-gauge-restriction.md)

同一酉联络能否既产生三个同手征零模，又作为引力场方程的物质源？在固定复曲面上，原来的纯混合线对任何 Kähler 度量都无法满足单场欧氏 Einstein–Maxwell 方程。在线丛加入一个横向通量量子后，可构造剪切的 Kähler 度量，使提供 Maxwell 应力的同一条联络恰有三个同手征零模，镜像核为零。在这族负宇宙常数鞍点中，不预设物质代数时，普通欧氏作用的全局极小给净指标零。在显式三重覆盖上，这两个最低扇区只有两种可能：没有零模，或有一对相反手征的零模；选择平坦联络可以在两者之间切换。[最低作用扇区的完整两手征核](replay/ch39-minimal-saddle-spin-pairs.md) 指定净指标为三后，最低作用选中一个单位的横向通量。若纵向限制线须有平坦代表，其度数为零就使净指标等于三；若还要求实际引力源联络在每个纵切片平坦，分歧点使所有整通量扇区都无法满足。有限图上的 Wilson 环不能单独决定切片度数。与参数原点相比的相对 Wilson 字符在所有通量扇区均服从相乘律。要用这条群律挑出三模，须要求纵向全纯线本身在参数原点平凡；若要求整族线丛严格相乘，横向通量也必须为零。[两钟相乘、标量线与切片和乐](replay/ch39-clock-multiplication-and-flux.md) [同一联络的纵向小环和乐](replay/ch39-saddle-longitudinal-holonomy.md) 对同一闭四维拓扑的任意光滑正定度量，只要 Einstein 方程中的应力无迹且宇宙常数恒定，就必有 $\Lambda<0$。固定三重全纯覆盖时，纵向自旋任选，横向全纯秩 $r$ 丛任选，两个物理手征核维数均为 $(3r,0)$。引力耦合与绝对面积还需另行定标。[任意正定度量的符号障碍](replay/ch39-three-mode-scalar-sign.md) · [只计自由共形物质的几何迹反常时，常标量度量的符号门槛](replay/ch39-three-mode-conformal-anomaly.md) · [固定净三时，归一化标量曲率与零的锐间距](replay/ch39-three-mode-yamabe-action.md) · [两个相干字符与六次势的 CP 破缺见证](replay/ch39-three-mode-charged-higgs-cp.md) · [显式三盖的反射与两个质量相等的条件](replay/ch39-three-cover-flavor-reflection.md) · [完整扭曲核与三个字符](replay/ch39-three-cover-spin-fourier-support.md) ·[单联络的曲率、引力方程和完整零模](replay/ch39-three-mode-kaehler-gravity-obstruction.md) · [经典作用选择哪些通量](replay/ch39-three-mode-flux-saddle-action.md)

在具有三个同手征零模的紧欧氏模型中，固定作用与通量后，分歧点仍可按两个实参数移动。三盖上的味反射与普通 CP 都把单复场送到其共轭，两者的复合因此保持每个单场真空，非简并 CKM 的 $J$ 为零。原十九站的两条镜像三角回路在镜像与复共轭合成的 CP 约定下能读出反射奇、CP 偶的取向。要使带三阶旋转荷的复读数非零，仍需选择破缺旋转的制备。在另一个允许横向三挠平移的通量模型中，三个同手征零模组成不可约三重态，保持该群的质量平方在三重态上为标量。[等作用的连续几何](replay/ch39-three-mode-saddle-moduli.md) · [单复场障碍与双场例](replay/ch39-three-cover-reflection-flavor-cp.md) · [有向壳三角的读数](replay/ch39-shell-reflection-flavor-source.md) · [六外站增加局域吸引时，每个经典极小元自发选出一站](replay/ch39-six-site-flavor-vacuum.md) · [固定粒子数时的旋转选择定则与低带关联](replay/ch39-six-site-boson-flavor-readout.md) · [横向三挠提升](replay/ch39-finite-heisenberg-three-mode.md)

齐次五链的两个背景可以有完全相同的 Wilson 算子、重叠算子和手征算子联合谱。在指定闭窗上，两者对固定同站弱作用都含 452 个基本双重态。进一步取 Wilson 正支后，两者分别含 226 和 0 个。完整闭窗与选支给出不同的物理读数，生成该选支需要独立依据。[闭窗投影和弱双重态的逐项比较](replay/ch39-isospectral-two-link-weak-window.md)

若仅由有限个内部状态逐号驱动，每号走一步并读取当前状态，前 77152 枚的规范与联合两位输出至少需要 76790 个状态；末尾 362 个标签可用较早的一段精确重放。固定窗口的长词数同时受几何边界限制，其移位系统的拓扑熵为零。[最少自治状态与 OmegaMath 回返定理](replay/ch39-autonomous-label-clock-states.md) · [连续词数与尾部变化](replay/ch39-zero-label-word-complexity.md)

在单位通量紧欧氏鞍点中，允许二维环面逐点改变形状并固定面积，完整 Einstein–Maxwell 二次变分有两种横向无迹形变，其算子各为曲面标量拉普拉斯除以 $32\pi G$。三盖分歧点碰撞时，平凡三挠根支在这两种形变中有 6 枚正本征值趋零，八个非平凡根支各有 2 枚。任意正翘曲的平坦洛伦兹二维纤维，在亏格至少二的闭曲面上都违反零向能量条件。更一般地，取该曲面与圆的直积为闭空间截面，任意光滑的全局静态度量都必有一条负的零向 Ricci 收缩。其违反幅度可由指定生成环路的光学长度和时间系数界定。[翘曲情形与环面等号分类](replay/ch39-lorentz-warped-null-energy.md) · [全局静态情形的体积比较](replay/ch39-static-null-volume-growth.md) · [负零向收缩的定量下界](replay/ch39-static-negative-null-bound.md) · [曲面面积界与原亏格三、曲率归一化的锐值](replay/ch39-genus-area-null-bound.md) 在固定两个全局 Killing 生成元、其中一个处处类空的正交分块模型中，两条竖直零方向都满足零能量条件，已足以使整个纤维度量成为同一固定洛伦兹度量的正函数倍。若改用常纤维度量和常联络通量，常负曲率底面局部可满足零能量条件，但闭亏格三底面上的通量周期随即给出闭类时曲线。[非对角纤维的光锥刚性](replay/ch39-lorentz-fiber-cone-rigidity.md) 对两个实平移方向的直积纤维，若时空没有闭类时曲线，时间锥的全局取向与两条零射线的角度提升可由因果条件导出。两支竖直零向 Ricci 非负仍强制纤维光锥固定。[闭类时曲线与光锥刚性](replay/ch39-lorentz-chronological-cone-rigidity.md) · [变通量的零能量条件与周期约束](replay/ch39-lorentz-torus-connection-flux.md) 在具有闭空间截面及全局类空时间切片的标准平稳模型中，空间万有覆盖的体积熵给出零向 Ricci 曲率的定量界。若体积熵为正，至少一个归一化零方向的 Ricci 收缩严格为负。闭高亏格曲面的单位纤维模型给出显含亏格与面积的下界。[标准平稳模型的体积比较](replay/ch39-stationary-null-volume-growth.md) 三维紧无边界空间若容许满足零向 Ricci 非负的这类全局标准平稳度规，拓扑只落在球面、$S^2\times\mathbb R$ 或欧氏空间型的紧商。另加完整纯真空 Einstein 方程，紧截面上的 Killing 恒等式给出 $\Lambda=0$ 并迫使空间平坦。[三维分类、Nil 反例与纯真空约束](replay/ch39-stationary-three-topology-growth.md) · [闭曲面的面积界](replay/ch39-stationary-randers-null-obstruction.md) 四维洛伦兹引力的传播与标定仍是第四问的缺口。[紧欧氏形状算子](replay/ch39-torus-shape-metric-hessian.md) · [小谱首项系数](replay/ch39-three-cover-collision-small-spectrum-coefficients.md)

沿真实高度轨道还可利用两只钟共有一个输入。两条弧差之比无理，因此任意两个不同实高度都不能同时给出相同的两组精确三倍角。九支计数描述整个双角环面。在高度不超过 56000 的全部 72152 枚正零点中，两只三倍钟的每角误差均小于 $3.8581178859\times10^{-5}$ 弧度就足以唯一辨认编号，最近对是第 21102、66463 枚。若只辨认原规范窗有根或无根，锐半径放宽至约 $5.96433881373\times10^{-5}$ 弧度，由第 55972 枚与第 11977 枚决定。按固定零相位分别截断两只钟时，判标签最少共需 25 位，辨编号最少共需 31 位。取两角 17 位和 8 位时，将封存高度整数码分别乘以两个固定整数再移位，即可在所有编号上判标签。两斜率均采用最近二进有理数时，最小公共分母是 $2^{44}$。[无浮点的整数读表](replay/ch39-integer-gauge-clock-readout.md) · [异标签最近对与全部最省位宽](replay/ch39-gauge-label-clock-resolution.md)规范端的参考选择也可单独检验。改用十三份同角目标塔时，第 10593 枚开通而第 48068 枚失去原交点。整环面上，变体的所有规范交点仍只落在原单位荷磁核可逆且净指数为零的区域。在第 38、57、68、71 枚及五等分相位的已认证净三方盒内，即使让第十三塔自由选择参考角也始终无根。[频率独立性](replay/其余二十八种弧钟不能连续预测两条原零点钟.md) · [同角与自由参考塔检验](replay/ch39-self-reference-gauge-index-reference-stability.md) · [同角十三塔全环面结论](replay/ch39-self-reference-global-joint.md) · [三倍钟的锐精度界](replay/ch39-tripled-clock-height-decoding.md)

若用另一枚零点作第十三塔，取号规则会决定能探索哪些相位。按固定倍号取第 $n$、$2n$ 枚，两座塔的四个角联合等分布。固定第 $n$ 枚为参考、第 $2n$ 枚为目标时，前 38,576 对的单位荷净三与闭窗规范根联合命中为零。独立固定参考检验对剩余 174 对逐一排除了规范根。[倍号配对的逐号证书](replay/ch39-doubled-actual-joint-scan.md) 按相邻编号取塔，在 RH 下两个相位随编号升高逐渐靠近。在这个模型的原闭窗中，所有充分高编号的规范交点都只能给出单位荷净指数零。在固定十九站、原单位荷 Wilson 核、十二座同谱目标塔及一座自由参考塔的模型中，**整个目标与参考角环面上均无法同时得到可逆净指数 $+3$ 和原闭窗内的三支规范交点**。这也排除了原双钟所读入的每一枚真实零点。 逐层重建闭格可得更强的必要条件。任意纯规范交点的目标都落在同一片已证净零区域内，原单位荷 Wilson 核处处可逆，净指数必为零。该区域占目标环面的 $225/4096$。[规范根所在的净零区域与统一谱隙](replay/ch39-free-torus-root-index-zero.md) 九味反馈开启后，对全部目标角、参考角及原闭参数窗，在 $0\le t\le 100000/21168579551$ 时任何交点仍要求完整单位荷 Wilson 核可逆且净指数为零。证书把原净零罩外的纯规范物理失配下界与九味反馈的归一化扰动上界合用。[小反馈强度的全角区间证书](replay/ch39-small-feedback-uniform-exclusion.md) [全环面联合排除](replay/ch39-newton-remainder-reference.md) 原完整弧铅笔对全体目标相位保持谱的整数仿射变换，只有恒等与两角同时反号。两者继承同一排除。另改为双绕数会改变真实零点上的重谱与两圈差值，这需要另给物质传播规则。[完整谱的对称与双绕数对照](replay/ch39-functorial-multiple-winding-towers.md) · [三次迹的精确系数和第 36 枚在 75 倍角处改变的轻谱](replay/ch39-native-clock-integer-symmetries.md) · [七枚净三目标在一座目标塔倍绕后仍无全反馈规范汇合](replay/ch39-one-doubled-replica-full-feedback.md) · [十三塔均取二次钟角色时，三枚原磁净三零点有共同根且交汇能区分离](replay/ch39-uniform-square-three-meeting-energies.md) · [第 99,596 枚的全反馈强度整窗唯一性与显式零点密度下界](replay/ch39-uniform-square-gauge-native-magnetic.md) · [原十九站的两条镜像四步路径实现二次钟相位，荷一与荷二的相容性确定等权](replay/ch39-mirror-path-charge-compatibility.md) · [保留镜像端口的原始透射幅度后，三枚中仍有一枚在整窗唯一交汇](replay/ch39-raw-mirror-amplitude-gauge-meetings.md) · [第 99,596 枚原始透射角盒及零点密度](replay/ch39-raw-mirror-gauge-density-at-99596.md) · [目标真实高度相对平滑高度的唯一入窗位置](replay/ch39-raw-mirror-zero-height-entry.md) · [从平滑到真实高度整段保持有隙净三](replay/ch39-99596-whole-height-magnetic-gap.md) · [第 99596 枚入窗后的联合相位带与密度下界](replay/ch39-99596-joint-phase-tube-density.md) · [区分交汇所需的最少四个二进制小数位](replay/ch39-99596-finite-height-word-gauge-separation.md) · [联合磁净三与规范交汇的最小七位精度](replay/ch39-99596-minimum-joint-height-word.md) · [镜像透射损耗使前两枚离开原窗的位置](replay/ch39-mirror-transmission-loss-continuation.md) · [第 99,596 枚目标与第 35 枚参考各自改用平滑高度的完整对照](replay/ch39-raw-mirror-actual-and-smooth-zero-comparison.md) · [有限整数割线的规范交汇与三种磁指数](replay/ch39-raw-mirror-finite-integer-secant.md) · [固定 33 个相邻编号检验实际、平滑及短素数和](replay/ch39-raw-mirror-neighboring-zeros-and-primes.md) · [揭晓前封存的第 131073–131328 枚三组高度预测](replay/ch39-raw-mirror-forward-256-forecast.md) · [256 枚真实高度与三种预报的逐号评分](replay/ch39-raw-mirror-forward-256-height-score.md) · [黎曼–西格尔首项修正的 Gram 盒高度与联合标签](replay/ch39-first-saddle-corrected-gram-heights.md) · [64 枚连续零点的事前排序预测](replay/ch39-ranked-saddle-8388609-forecast.md) · [64 枚预登记逐号评分](replay/ch39-ranked-saddle-8388609-reveal.md) · [高度精度与整胞物理标签](replay/ch39-8388609-height-precision-and-native-labels.md) · [新号池的双目标富集预测](replay/ch39-ranked-saddle-16777217-enriched-forecast.md) · [二十四枚富集与对照的逐号揭晓](replay/ch39-ranked-saddle-16777217-enriched-reveal.md) · [新号池的奇偶预警事前预测](replay/ch39-gram-parity-33554433-frozen.md) 揭晓后，预警组 12 枚的实际秩位移均为奇数，未预警组 12 枚均为零。预测的高度在 $2^{-7}$ 刻度命中 12/24，在 $2^{-40}$ 刻度命中 0/24；该比例仅及预登记的分层样本。[逐号认证与完整评分](replay/ch39-gram-parity-33554433-reveal.md)  · [有限和计数与四枚编号修正](replay/ch39-finite-rank-guards-16777217-enriched.md) · [第 16,802,803 枚的全参考与全强度检验](replay/ch39-heldout-16802803-reference-domain.md) · [80 盒的有限和真值](replay/ch39-finite-dirichlet-8388609-block.md) · [截断分段与两枚联合读数](replay/ch39-saddle-seam-99596-two-joint-zeros.md) · [两次真实规范交汇及三路预测的联合评分](replay/ch39-raw-mirror-forward-256-reveal.md) · [独立 4096 号池的预先分组与规范和磁联合预测](replay/ch39-raw-mirror-enriched-4194305-forecast.md) · [预选的 16 枚中第 4194321 枚同时给出规范交汇和单位荷净三，12 枚对照均无交汇](replay/ch39-raw-mirror-enriched-4194305-actual-labels.json) · [逐号护栏、相位距离与联合证书](replay/ch39-raw-mirror-enriched-4194305-reveal.md) · [两枚实际零点在独立反馈下的交汇能标差](replay/ch39-two-positive-zeros-common-gauge-scale.md) · [两枚零点在交汇点的 585 个轻阈值](replay/ch39-two-joint-zeros-physical-threshold-order.md) · [一圈原窗全参考排除与参考消去](replay/ch39-two-zero-one-loop-reference-cancellation.md) · [在参考闭方形内分离两枚目标的全部交汇能标](replay/ch39-two-zero-energy-varying-reference.md) · [任意共同参考的两圈能标分离](replay/ch39-two-zero-paired-flow-reference-residual.md) · [全参考唯一根](replay/ch39-two-target-reference-existence-domain.md) · [独立与自参考能标](replay/ch39-two-independent-reference-energy-overlap.md) · [固定实际参考与同一强度的精确同标](replay/ch39-fixed-actual-references-exact-common-scale.md) · [实际参考下同时匹配能标和重阈值](replay/ch39-actual-reference-common-scale-and-threshold.md) · [一个自由参考实现三个规范读数同时相等](replay/ch39-two-target-full-gauge-triple-reference-domain.md) 固定第一参考与强度后，此局部三元组的根角在高度十亿以内只留下 13 段候选高度。每段两端的全临界带零点计数相同，排除了这段高度范围内的全部实际第二参考。[十亿高度的整数筛选及零点计数](replay/ch39-billion-height-actual-reference-exclusion.md) 若第二参考取实际零点并逐点调节第二强度，使能标精确相同，单个原周数邻域中阈值误差小于 $a$、逆耦合误差小于 $b$ 的自然密度为 $Cab+o(ab)$，其中 $111.84<C<172.16$。分母为所有正纵坐标，先固定容差再取计数密度。[局部系数的有理区间复算](replay/ch39-local-density-exact-energy-triple.md) 在明确的小矩形 $0<a\le3.7\times10^{-10}$、$0<b\le5.6\times10^{-9}$ 内，单邻域的密度在 $111.848ab$ 与 $169.542ab$ 之间。[有限容差与面积的区间证书](replay/ch39-finite-window-exact-energy-density.md)  在该根的双倍钟相位旁，容差逐项取 $10^{-3},10^{-4},10^{-5}$ 时，首个实际参考分别为第 657482、8950460、191716669 枚零点。各阈值均按全临界带计数排空更早候选。[三个相位窗的首个实际零点](replay/ch39-first-actual-references-near-gauge-triple.md) 对这三枚实际参考分别以物理反馈强度精确配平能标后，阈值差和逆耦合差的绝对值均逐级减小。最窄相位窗的两差约为 $-9.37\times10^{-8}$ 和 $+6.16\times10^{-6}$。[按实际参考重算九味流](replay/ch39-first-phase-hit-actual-gauge-observables.md)  对这三个固定编号，公开带宽规则都选中素数 2、3、5、7。标准修正仅在第一行缩小高度误差；在同一绕行上，即使调节共同倍率也无法同时恢复三个相位窗。[有限素数和与倍率区间](replay/ch39-first-phase-hit-prime-correction.md) 同一三档相位容差下，平滑计数中点的首中编号依次是 62500、19274736、1846611300。逐号互换平滑和真实高度，三档各有漏报与误报。[真实与平滑首中的对照复算](replay/ch39-first-phase-window-actual-smooth-crosscheck.md) 固定这三个真实首中编号，有限黎曼–西格尔主和给出的三个根都落在各自容差之外。保留首项鞍点修正后，按预定 Gram 盒规则选根，三枚都回到各自的双钟窗。这是对已知命中者的回验。[有限和、编号和相位误差](replay/ch39-first-phase-window-finite-dirichlet-roots.md)   若两组反馈强度允许分别调节，阈值、能标、逆耦合中任取两项，在各自局部分支上都能为实际第二参考精确配平；第三项的有号差可由两侧趋零。[三对观测量的强度导数与分支](replay/ch39-actual-reference-paired-observables-at-triple.md) 在两边都预先取满反馈、两座参考塔各自可改变双钟角的模型中，两枚实际靶点的阈值、能标和逆耦合存在同一个精确交点，能标约为 $2.05224\times10^{15}$ GeV。两座参考塔各取实际零点时，三项差能同时任意趋近于零，精确命中的编号仍待确定。[同一满反馈的横截交点](replay/ch39-unity-feedback-common-three-observables.md) 固定用第 $n$、$2n$ 枚零点作两组参考，在横截曲线附近的显式坐标域中，三项差均小于 $\epsilon$ 的命中密度随 $\epsilon$ 的三次方缩小。若取第 $n$、$n+1$ 枚，对于足够小的固定容差，RH 下所有充分大的相邻编号均被排除。[倍号与相邻号的局部密度](replay/ch39-dilated-versus-neighbor-three-observable-density.md) 按同一 $n,2n$ 取实际参考，双倍钟半宽 $1/32$ 的首个起号是 29315，半宽 $1/64$ 时是 278495。缩到 $1/128$，前 1747146 个起号全部排除。[倍号相位窗的最小实际编号与三项读数](replay/ch39-first-dilated-full-feedback-actual-reference-pair.md) 按各自双倍钟周数 $10^{-3}$ 容差取最早实际参考，得到第 115742 与 55676 枚。固定满反馈重算两座塔，第一组减第二组的对数能标差约为 $-0.000176668$，阈值差和逆耦合差也严格非零。[两个实际参考的完整区间复算](replay/ch39-full-feedback-first-actual-reference-pair.md) 在这两个固定窗中从高度 14 起搜索，有限黎曼–西格尔主和加首项鞍点修正后，无需事先输入零点编号，两次均找回实际首命中的相位段。修正模型的首根和实际首高度之差分别约为 $-5.61\times10^{-7}$ 和 $+5.38\times10^{-7}$。[逐高度的模型搜索与实际评分](replay/ch39-first-finite-sum-phase-hits-by-height.md) 精化这个固定局部根后，双钟的实高度轨道首次进入其有理外包矩形约在 $5.07219\times10^{14}$，此前的所有高度均不可能精确命中。[整数绕行和前两次入窗](replay/ch39-first-refined-triple-winding.md)      · [全参考联合零点的正密度](replay/ch39-free-reference-positive-density-joint-zeros.md) · [两个实际零点邻域的联合密度下界](replay/ch39-heldout-two-target-all-reference-density.md) · [等铰链四球的五荷九轻层形状交叉](replay/ch39-two-joint-zeros-regge-shape-crossings.md) · [第 4194321 枚在全部反馈强度下的唯一交汇与完整物质读数](replay/ch39-4194321-actual-joint-continuation.md) · [有限和绝对编号](replay/ch39-two-actual-zeros-finite-dirichlet-count.md) · [三枚有限和编号与两目标读出](replay/ch39-three-index-finite-height-to-joint-readout.md) · [两个实际交点的希格斯临界四次耦合](replay/ch39-two-joint-zeros-higgs-critical-quartic.md) · [三路冻结评分](replay/ch39-raw-mirror-enriched-4194305-scores.json) · [实现二次相位的最短原生路径与单路径限制](replay/ch39-squared-clock-native-path-filter.md) · [三处交汇的完整五表示指数，三枚的上型夸克弱单态均为零](replay/ch39-squared-tower-five-representations.md) · [九种地址中心色均无法补齐两个夸克弱单态，第 99,596 枚的无色弱单态恒为二](replay/ch39-squared-towers-color-singlet-obstruction.md) · [两枚实际目标的 1161 类平坦三挠色联络逐类排除](replay/ch39-squared-towers-flat-color-holonomy.md) · [参考塔取原角时七枚净三零点的全部 91 种塔重数，完整反馈有 16 个交汇组合](replay/ch39-all-doubled-multiplicities-seven-targets.md) · [等权磁方环作用趋于最低值的实际零点最终全在净零相](replay/ch39-magnetic-action-low-energy-density.md) · [全环面六个局部极小、十二个鞍点、六个局部极大，六个极小全部磁净零](replay/ch39-magnetic-action-stationary-phases.md) · [十个方环面的任意非负刚度在三枚真实目标上均无驻点](replay/ch39-plaquette-plane-stiffness-stationarity.md) · [限制到实际高度轨道后的严格极大与共权排除](replay/ch39-plaquette-arithmetic-height-stationarity.md) · [两枚联合零点的方环与矩形变分](replay/ch39-two-joint-zeros-plaquette-rectangle-action.md) · [所有六步以内各向同性非负闭路作用](replay/ch39-two-joint-zeros-short-loop-action-cone.md) · [两枚目标的正谐波作用](replay/ch39-two-targets-plaquette-harmonic-cone.md) · [方环的整数份数检验](replay/ch39-integer-multiplicity-plaquette-action-at-two-zeros.md) · [两枚零点的离散邻号变分及 256 枚对照](replay/ch39-arithmetic-neighbor-action-two-joint-zeros.md) · [整代十五权与十面可调刚度仍无法选出三枚目标为极小](replay/ch39-generation-trace-plane-stiffness.md) · [整代十五权作用的十六个极小与磁净三的一对](replay/ch39-complete-generation-plaquette-stationary-phases.md) · [任意参考相位与反馈强度下净三极小仍有规范差](replay/ch39-magnetic-minima-arbitrary-reference.md) · [固定参考下两种传播处方的相位距离下界](replay/ch39-magnetic-character-minima-gauge-readout.md) · [磁净三在低温下的概率与作用势垒](replay/ch39-magnetic-action-index-gibbs-barrier.md) · [固定非阿贝尔因子的商群绕数同余与两个夸克弱单态同时净三的零点密度](replay/ch39-quotient-compatible-gauge-windings.md) 若用三支逆精细结构常数的最大值减最小值衡量失配，遍历参考角和原闭窗，第 34 枚目标的最小失配在 $(0.075,0.360)$，第 89,706 枚在 $(0.15,0.248)$。加入既定 1 TeV 轻味汤川输入的两圈反馈后，第 34、89,706、897,428、1,117,804、1,558,711 枚仍对全部参考角排除交点。对原六个磁净三闭矩形，可以同时遍历全部目标角、参考角和原参数闭窗，将规范方程中九味轻汤川反馈的强度从零连续调到一，三支规范耦合始终没有共同交点。第 36 枚目标与第 35 枚参考对每个反馈强度都有窗内交点。[六个闭矩形及正对照](replay/ch39-light-yukawa-full-magnetic-rectangles.md) 将第 36 和 35 枚分别扩成两个显式闭矩形后，对其中每对角和每个反馈强度，窗内仍有规范交点，目标 Wilson 核均可逆且净零。固定第 35 枚为参考，满足这一存在性的实际目标编号下自然密度至少为 $9/68719476736$。[全反馈强度的规范交点邻域](replay/ch39-all-strength-gauge-root-neighborhood.md) 在这对角矩形及较小的参数盒内，完整九味方程的压缩系数小于 0.171，规范根唯一且连续。固定两组角后，反馈增强使交汇能标严格下降。[唯一根支与强度割线界](replay/ch39-all-strength-gauge-root-continuation.md) 在全强度反馈下，从整个目标与参考角环面重新计算，规范交点可能落入的目标角总面积至多为 $213/4096$（约 $5.20\%$）。这一上界允许任意参考角并覆盖原闭参数窗。[含反馈的全角分割及未决格](replay/ch39-light-yukawa-global-cover.md) 对前 77,152 枚实际零点，这张规范罩保留 4,062 枚。再用原净零区域和逐号磁核实测，余 287 枚具有净指数三，另 76,865 枚被排除。[全强度反馈的有限磁目录](replay/ch39-full-feedback-magnetic-catalog.md) 固定反馈强度为 1，逐号代入这 287 枚的实际零点高度，三轮区间计算后依次余 41、1、0 枚。因此前 77,152 枚中，没有一枚同时满足三支规范耦合相交与单位荷 Wilson 净指数三。计算覆盖整个参考角环面及原闭参数窗。目录以外的目标角仍有待判定。[有限目录的联合排除与复算](replay/ch39-real-zero-full-feedback.md) · [三轮分割与严格间隙的独立整数核验](replay/ch39-real-zero-full-feedback-leaves.py) 将强度独立放宽到整个 $[0,1]$，从全角、全参数窗重建覆盖后剩余 321 枚；逐号核验得到前 77,152 枚的联合命中数仍为零，未决编号和参数盒均为空。[全强度闭覆盖与逐号复算](replay/ch39-all-strength-feedback-cover.md) · [以四个目标闭格合并的独立排除](replay/ch39-feedback-endpoint-collar.md) 固定完整反馈 $t=1$，逐号排除已延至前 100,000 枚。新增的 22,848 枚中，闭覆盖直接排除 22,816 枚，其余 32 枚分别由完整磁核或参考角上的规范方程排除。[十万枚固定强度证书](replay/ch39-full-feedback-100000-zeros.md) 独立从全强度宽角罩重筛同一批实际高度，得到更强的逐号结论。即使参考角和九味反馈强度可对每一枚自由选取，前 100,000 枚在原闭窗内的规范交点与单位荷净三仍无联合命中。[十万枚全强度证书](replay/ch39-all-strength-100000-zeros.md) 允许强度在 $[0,1]$ 中逐号选取时，联合命中在全体正零点中的上自然密度至多为 $31/8192$。计入带 binary64 点积误差前提的磁子盒后，上界为 $115815/33554432$。[连续角面积和编号密度界](replay/ch39-global-all-strength-joint-torus.md) 在保留的参数窗内重新积分，120 个代表目标格又有 52 个被整格排除。全强度联合命中的上自然密度至多为 $9/4096$，沿用深度三磁盒的舍入前提时降到 $62567/33554432$。[局部反馈包围和剩余的 68 个目标格](replay/ch39-all-strength-refined-joint-cells.md) 将 33 个磁闭叶用独立区间合同复核后，上述不依赖 binary64 点积模型的上界收紧至 $4479/2097152$。 在 $(1/4,1/4)$ 附近的 16 个完整闭格及其同时反号内，所有反馈强度下均无规范交点。对于规范汇合与首角净三的联合条件，原磁罩内余 52 个代表格、179 个闭矩形。加回仍依赖舍入前提的磁叶后，目标面积占比至多 $(46183+9097)/33554432$。是否存在一个这样的角仍待判定。[十六格的闭区间证书](replay/ch39-all-strength-diagonal-sixteen.md) 再排除北侧十二格在原磁罩内的候选部分，余 40 个代表格、164 个闭矩形。全部加回仍依赖舍入前提的叶，目标面积上界为 $(35495+9097)/33554432$。[北侧十二格的闭覆盖](replay/ch39-all-strength-northern-strip.md) 在靠近 $(1/4,3/4)$ 的中间三行，20 格内的候选收至 7 格内的 197 个闭矩形。其两号面积为 $2809/33554432$；把南侧尚待结算的部分与全部未独立认证的旧磁叶加回，整环上界为 $(20480+2809+9097)/33554432$。[中间三行与六个确切相位](replay/ch39-all-strength-crossing-strip.md) 对加回叶从原始规范参数盒出发重验，1,387 个代表叶中又有 454 个可严格排除。加回预算从 $9097/33554432$ 收至 $6327/33554432$。[整子盒规范排除与单侧区间惯性](replay/ch39-deep-leaves-native-gauge.md) 将参考角局部细分至 $1/256$ 周后，中心交叉带余下 7 格中的全部 197 个闭矩形均排除了规范汇合与首角净三的联合条件。南侧 20 格在整个反馈段 $[0,1]$ 排除后，余下目标投影面积至多 $6327/33554432$。其内最后 933 个加回叶在闭段 $[0,1/2]$ 和 $[1/2,1]$ 各自全部排除。两个半段共有中点，有限闭覆盖包括所有共边及角点，故原单位荷净三与三支规范耦合汇合的联合可行集在整个反馈段为空。[两个半段分别重建的闭证书](replay/ch39-native933-continuous-feedback.md) · [自由参考角的七格排除](replay/ch39-seven-cells-reference-envelope.md) · [全强度南条带](replay/ch39-all-strength-southern-strip.md) · [全反馈端点的整环排除](replay/ch39-native933-reference-envelope.md) · [深度三磁格的精确交集与独立核验](replay/ch39-all-strength-precision-independent-mask.md) 前 77,152 枚的双钟点在单位环面上的最大最近距离约为 $0.00616265$ 周。把中心限制在全强度规范根的必要角域，覆盖半径降至约 $0.00557710$ 周。由于这些真实编号都未联合命中，任何完全由联合成功角组成的开方形都受同一严格上端点约束。[实际点列的覆盖半径和空方形见证](replay/ch39-actual-phase-covering-radius.md) 再要求整个方形处于 494 个必要闭矩形的并集中，且避开前 77,152 枚实际双钟点，其最大半宽恰为 $1/256$ 周。这个方形仅是必要罩内的空方形。[整个开方形的边界与尺寸](replay/ch39-joint-window-inradius.md) [物理单位中的失配界](replay/ch39-continuous-gauge-residual-gap.md) · [五枚净三目标的轻汤川反馈](replay/ch39-light-yukawa-magnetic-targets.md) 局部阈值先将规范候选缩到 12,076 个闭格，面积占 $3019/65536$。再对其中的目标角计算完整磁核，扣除净零及净二的闭区域。罩内另有 272 个 $32768^2$ 网格的细格，单位荷净指数均为三。这些细格组成六个完整闭矩形。对每个矩形和任意参考双角，区间牛顿法都排除了三支规范耦合的共同交点。[连续目标角的规范阈值](replay/ch39-continuous-target-gauge-refinement.md) · [磁核的细格证书](replay/ch39-free-torus-magnetic-cover.md) · [六个净三矩形的全参考角排除](replay/ch39-magnetic-box-free-gauge.md) 在高度 $[60000,2^{20}]$，原双钟在这六个矩形中划出 177 个闭窗。四窗各含一枚实际零点，其余 173 窗为空。第 89,706 枚是这组矩形的首枚命中，另三枚编号为 897,428、1,117,804、1,558,711。对首枚的两个内护栏，从有限素数相位和有理余项界分别恢复 89,705、89,706。平滑主项在两护栏间只增加约 0.002373462，剩余约 0.997626538 由辐角差给出。[第 89,706 枚的有限素数证书](replay/ch39-primes-in-index-three-box.md) 四枚均有磁净指数 $+3$，任意参考角都无法同时给出规范交点。用一个共同相位平移平滑计数，即使事后选取最优相位，也至少错三窗。[177 窗完整计数](replay/ch39-complete-height-magnetic-box-census.md) · [首枚见证](replay/ch39-magnetic-box-real-zero.md) · [四枚的规范核验](replay/ch39-four-high-magnetic-targets.md) · [共同相位误差锐界](replay/ch39-magnetic-windows-common-phase.md) 在这些净三矩形划定的下一段高度 $[2^{20},2^{21}]$，两个平滑相位对 171 个闭窗给出逐窗预报。相位 $1/2$ 预报一窗有一枚，相位 $11/32$ 预报全空，后者由前一段选出。[验真前冻结的逐窗清单与评分规则](replay/ch39-magnetic-next-band-forecast.md) 实测 171 窗全空。相位 $1/2$ 误报一窗，$11/32$ 的逐窗绝对误差和为零。这段未出现可用于检验检出能力的正例。[逐窗计数与预报评分](replay/ch39-magnetic-next-band-reveal.md) 在前 3,911,214 枚实际正零点中，落进六盒的恰为上述四枚。按编号计重的长期频率等于六盒面积 $17/67108864$。[有限计数、频率与误差](replay/ch39-six-magnetic-box-frequency.md) 将整张候选罩统一细分到 $1024^2$ 网格，使用每个目标格的谱投影和局部参数盒，可以从原 48,304 个细格中排除 47,586 个。余下 718 个完整闭格，占目标环面的 $359/524288$。在这片区域内直接计算完整磁核，按双精度点积舍入界核验残差，净二与净三的已判面积分别为 $11161/33554432$ 和 $10913/33554432$。余下 $451/16777216$ 的面积尚待判定，36 个原闭格各自含有核奇异点。[磁分区及误差前提](replay/ch39-newton-remainder-magnetic.md) 将已证净三区域按整数格取并，原双钟读入的实际正零点中，单位荷净指数为三的自然密度至少为 $21843/67108864$。[磁区域面积与真实零点频率](replay/ch39-magnetic-area-union.md) 对每个目标格保留原闭参数盒，再用闭块覆盖全部参考角，718 格均被严格排除。另一种参考角分割记录了 18,552 个终端排除，整数核验对每个目标格分别重建了整张参考环面。[逐叶覆盖与复算](replay/ch39-global-joint-reference-partition.md) [全目标环面的区间牛顿证书](replay/ch39-free-torus-newton-cover.md) 在余格 $(256,765)$ 内固定第一钟、连续改变第二钟，完整单位荷 Wilson 核恰在所列线段上简单过零一次，净指数从三变二。四分之一周基点的净指数为二，净三一侧已经由规范方程排除。[同一闭格内的谱流证书](replay/ch39-quarter-turn-wilson-gap.md) 从整个参数窗重新计算，覆盖过零曲线及其两侧的一个正面积方块对任何参考角都没有规范交点。[曲线两侧的局部规范排除](replay/ch39-crossing-joint-gauge.md) 逐号用整数角码和区间算术检验，前 77,152 枚实际零点中有 73,527 枚落在排除区域，剩余 3,625 枚进入逐号规范检验。这 3,625 枚的完整磁核均可逆，净指数从零到四的计数依次为 2,132、107、364、903、119。可以按真实零点编号导出全部 903 枚净三者，再与不同物理输入下的规范候选比较。[完整磁核目录及重放入口](replay/ch39-full-candidate-magnetic-audit.md) 对最早的 64 枚候选做完整磁核惯性认证，48 枚的指数异于 $+3$。其余 16 枚的单位荷净指数均为 $+3$；对每一枚，即使让第十三塔的参考双角任取，三支耦合在原闭窗内仍无共同交点。第 94 枚须把参考环面细分为 $32^2$ 个闭格，第 1,042 枚用一个耦合投影排除整个参数窗。对全体候选另作规范检验，给每种荷的阈值开启时长加上界，在 3,625 枚中又辨出 3,284 枚对任意参考角都无交点。第 34 枚及最后 340 枚另由全参考角区间证书排除。三组互不重叠，$3,284+1+340=3,625$。因此前 **77,152** 枚实际正零点中，同时给出单位荷净指数 $+3$ 和窗内规范交点的有 **0 枚**。作为正对照，取第 48,067 枚为目标、第 35 枚为参考，三支规范耦合确实在窗内相交，该目标的单位荷指数为零。相位面积还给任意逐号选塔规则的上自然密度界。[前 64 枚磁证书](replay/ch39-free-reference-candidate-magnetic-index.md) · [第 34 枚的全参考角规范排除](replay/ch39-real34-free-reference-gauge.md) · [第 94 至 707 枚中的七个净三编号](replay/ch39-first-eight-index-three-gauge.md) · [第 995 至 1,491 枚中的八个净三编号](replay/ch39-next-eight-index-three-gauge.md) · [全目录规范投影筛查](replay/ch39-catalog-free-reference-gauge-filter.md) · [最后 340 枚的全参考角闭窗证书与正对照](replay/ch39-refined-340-gauge.md) · [实际编号与候选清单](replay/ch39-free-reference-real-zero-candidates.md) · [倍号双钟的联合分布](replay/ch39-dilated-zero-phase-independence.md) · [两种联合磁谱见证盒之间的首个转移滞后](replay/ch39-two-joint-zero-box-transition-lags.md) · [邻号取塔与净指数](replay/ch39-nearby-index-reference.md) · [自由参考角的闭格排除](replay/ch39-free-reference-chiral-gauge.md) · [第 34 枚零点的五个表示及完整磁核谱隙](replay/ch39-real34-five-representation-indices.md)

第 34 枚在单位色链上只有上型夸克共轭单态 $u^c$ 缺少三份净手征模。让四个周期方向各独立选择一个三阶色中心元，共有 $3^4=81$ 种平坦色联络。逐个认证二倍荷磁核，$u^c$ 在全部 81 种联络下的逐色净指数均为零。若放宽为任意平坦 $\mathrm{SU}(3)$ 色联络，并要求四条基本环的和乐三次方都为单位，则四个和乐可同时对角化。每个颜色特征线都落在同一组 81 个字符中，因此全部 1,161 个规范等价类的完整 $u^c$ 指数也为零；其中 1,080 类含非中心和乐。$u^c$ 是弱单态，此结论容许弱链独立变化。 [非平凡色和乐与完整磁核惯性](replay/ch39-real34-center-color-holonomy.md) · [三挠色联络的有限分类](replay/ch39-real34-flat-three-torsion-su3.md)

若第一条周期环可取任意 $\mathrm{SU}(3)$ 和乐，其余三环为单位，第 34 枚的 $u^c$ 完整核沿整圈保持净指数零，谱隙严格大于 $1/60$。如果让颜色本身产生曲率，沿同一磁线取三个行列式为一的整幂，且每个幂的绝对值至多为 16，则全部 145 个 Weyl 轨道中，也没有使五个表示逐色或无色同时取净指数三的构型。[连续角的完整谱隙](replay/ch39-real34-continuous-flat-color.md) · [带曲率的色幂与两个共轭单态](replay/ch39-real34-curved-color-powers.md)

在同一枚零点上，沿三条色本征线分别采用整数幂 $(-25,0,25)$ 后，五个完整表示 $Q,L,u^c,d^c,e^c$ 的净指数均为 $+3$。若把各条权线的净指数解释为四维 Weyl 谱，且没有额外场或反常流入，这五个总数给出的超荷线性迹为 6、三次迹为 402，表示内重排也不能消去。标准三代在这五个表示上的总数为 $(18,6,9,9,3)$。在十五条标准权线上，全部线性和三次反常同时消失，恰要求每条线有相同的净重数。[逐权反常与整数复算](replay/ch39-real34-equivariant-anomaly.md) 令色链为单位，仅取超荷与弱链整数幂 $h,s$。在第 34 枚上，对任意 $|h|\le27$ 及任意与之同奇偶的弱幂 $s$，至少一个夸克单态的逐权指数不能达到三。[十五权的有限排除](replay/ch39-color-preserving-fifteen-weights.md) · [两枚真实联合正例的共同超荷绕数排除至 128](replay/ch39-two-joint-zeros-shared-weak-hypercharge.md) 对有效双角 $x=h\theta$，在原 718 个 Newton 闭格和六个净三磁矩形上，以 binary64 点积误差模型复核得到 $F(2x)=0$。单个 $u^c$ 分量即排除任意同奇偶弱幂使十五条权同时达到净指数三。[单态的倍角谱隙与整数幂分类](replay/ch39-color-preserving-singlet-dilation.md) 在前 77,152 枚零点中固定 $h=1,s=5$，十五权同时净三要求同一双角的一至四倍角全都净三。在原 718 格与六盒以外又排除 14,653 枚，其中至少 14,502 枚可直接追溯到逐号或闭盒合同证书。仍有 62,440 枚待判。[同一实际零点的四个倍角](replay/ch39-real-zero-four-dilations.md) 在两个正面积的闭方盒内，首角、二倍角与三倍角的指数分别为 $(3,3,0)$。因此每个固定非零整数 $h$ 下，两个弱夸克单态同时净三的实际正零点编号有自然密度，且至少为 $9/536870912$。[双净三正例与完整核证书](replay/ch39-simultaneous-double-index-torus.md) 只给磁读数取整数绕数、让规范塔保留原角时，两个闭盒内至少 $8/9$ 的编号落在全强度规范必要罩外，这一比例在绕数 $\pm3$ 取到。[整数绕数下的规范与双净三分离](replay/ch39-double-singlet-gauge-separation.md) 固定 $(h,s)=(1,5)$ 时，第 43,001 枚实际正零点的四个倍角依次给出 $(3,3,0,0)$，四个完整核均可逆。[只输入编号的单点复算](replay/ch39-actual-double-singlet-witness.md) 双净三区至少有四个连通分量，四个开象限各有实际零点作证。24 个互不相交的闭盒给出更大的自然密度下界 $35/536870912$，盒内第三单态的指数均为零。[六枚实际零点与三单态面积界](replay/ch39-simultaneous-three-singlets-torus.md) 固定超荷绕数 $h=1$、单位色链、原十三塔和原参数窗，规范交点与双夸克净三在整个目标与参考角环面及全部反馈强度上不能共存。凡规范交点满足首角净三，二倍角完整核就可逆且净指数为零。28 个净零接收盒的双侧整数合同同时覆盖全部加回的深度三叶。[全角与全强度的双单态排除](replay/ch39-global-gauge-double-singlet-obstruction.md) 更粗的整数覆盖也独立推出一个二择结论：每个规范交点要么在二倍角给出可逆净零核，要么首角核可逆且指数属于 $\{0,2\}$。[粗格与两套输入的独立审计](replay/ch39-doubled-net-zero-gauge-audit.md) 若规范目标和磁核各读同一源角的整数倍，保留第 35 枚实际零点作参考，可精确判定两个读数能否同时进入预先固定的规范存在盒和 24 个磁盒。按最大绝对绕数排序，首个正本原对为 $(96,67)$，其闭源盒面积为 $2^{-46}$。其中三支规范在每个反馈强度都有交点，前三个磁指数依次为 $(3,3,0)$。[两组绕数的整数充要条件](replay/ch39-two-winding-signed-overlap.md) 在第 36 枚目标零点和第 35 枚参考零点上，规范端读原角，磁端的最小双净三绝对绕数为 75。逐一以区间合同或净零闭格排除 1 至 74 后，在 75 处联合得到全强度规范根及四个倍角的净指数 $(3,3,0,1)$。若只用此前固定的 24 个磁盒辨认双净三，同一个第 36 枚零点要到绕数 4,192,113 才首次进入。这项最小性由整数筛查和 Arb 端点认证给出。在高度 116 处独立计数得 36，再用以 2 至 23 的九个素数为底的有限 Dirichlet 和及严格余项扫描全部变号。由此从头生成前 36 枚简单临界线零点的 $2^{-36}$ 高度格。把最后两格代入原规范盒及已认证的磁隙，得到同一组四个指数。[从九个素数到四个指数](replay/ch39-first36-nine-primes-to-wilson.md) 一维整数格的 Jacobi theta 计算独立给出同样的 36 个高度格及全部 72 个端点符号。五个壳及高斯尾界认证临界线变号，六壳和七壳的两次轮廓计数均得 36。[整数壳谱的全带计数](replay/ch39-five-theta-shells-to-zeros.md) 四个独立切口的全带计数也给出相同的第 35、36 枚高度格。在源角同样绕 75 周时，把第 36 枚实际高度换成预定平滑中点，四个指数变成 $(3,0,3,0)$。实际目标与参考高度各自允许至少 $3.8\times10^{-8}$ 与 $1.43613\times10^{-4}$ 的闭扰动，并保留原规范汇合及四个实际读数。[四个切口与两个编号](replay/ch39-nine-primes-zero35-zero36.md) · [真实高度与平滑中点的谱隙](replay/ch39-zero36-prime-smooth-winding.md) 将第 36 枚零点连续移向同编号平滑中点，首先闭合的是二倍角磁核的谱隙，在 $(114.3204780,114.3204784)$ 内恰有一个简单特征值从负到正穿越零点，过零高度夹在 $114.3204781910454568547174$ 与 $114.3204781910454568547175$ 之间。四个净指数从 $(3,3,0,1)$ 变为 $(3,2,0,1)$，原参数盒中的规范根在整个过渡段对所有反馈强度都唯一。[四个磁核的高度容差](replay/ch39-zero36-magnetic-height-crossings.md) · [唯一简单过零的区间证书](replay/ch39-zero36-simple-index-crossing.md) · [二维分界的法向、坐标阈值与同一条临界曲线](replay/ch39-zero36-critical-angle-geometry.md) · [坐标磁流逐点相同的真实绕数，以及全磁流恒定时的简单过零](replay/ch39-zero36-compact-flux-and-index.md) · [三代味通量的割口代价](replay/ch39-three-family-flavor-plaquette-cut-cost.md) · [同磁流异指数的两核可任意接近](replay/ch39-crossing-identical-magnetic-currents.md) · [三张实面迹重建双钟及逐坐标面迹相同的反例](replay/ch39-three-real-plaquettes-reconstruct-clock.md) 固定第 35 枚为规范参考，在同一列实际目标零点上单独给磁端施加绕数 75 或 344。两者同时出现各自的四个指数 $(3,3,0,1)$、$(3,3,0,0)$ 且规范根在整个反馈段存在的自然下密度，由八项 Arb 合同给出至少 $2\times10^{-16}$。按公开的 binary64 点积误差模型扩大闭矩形，可得下界 $6.8\times10^{-12}$。[同一批编号的闭盒、谱隙与自然下密度](replay/ch39-winding75-actual-density.md) 对有 $N$ 个编号的目录，真实高度和平滑高度的平均绝对偏移无条件地为 $O(\sqrt{\log\log N}/\log N)$。选定有限个倍角，全目录共用的绕数允许在 $1\le |h|\le H(N)$ 中任取。若 $H(N)=o(\log N/\sqrt{\log\log N})$，两种高度的 Wilson 指数不一致或有核奇异的最坏编号比例趋于零。[按编号的平均高度偏移](replay/ch39-prime-clock-average-height-transport.md) · [可增长的共同绕数](replay/ch39-moving-winding-smooth-zeros.md) · [固定绕数下的异常编号比例、奇异高度计数与闭盒复算](replay/ch39-rh-smoothing-wilson-density.md) · [每个编号独立选绕数时的无条件异常界](replay/ch39-rowwise-winding-crossing-budget.md) · [绕数 75 的全核复算](replay/ch39-zero36-small-magnetic-winding.md) · [固定 24 盒的首次进入](replay/ch39-zero36-first-certified-box-winding.md) 若源角可在第 36 枚所在的整个规范闭盒内变动，24 个磁盒在 $|h|=882$ 首次接到正面积源域，面积为 $1/92809948299264$。从 $|h|=52208$ 起逐个绕数均有正面积源域，远处的面积极限为 $315/36893488147419103232$。[两盒交集](replay/ch39-positive-gauge-double-singlet-winding.md) · [24 盒的精确面积](replay/ch39-magnetic-winding-saturation.md) 对 $Q,d^c$，三份指数都来自幂为零的色线。对 $u^c$，三份都来自幂为 25 的色线。每种夸克的每条色线都带三代的条件仍待满足，选取这组三幂也用到了扫描结果。同一色背景上，沿所有边平行输运的实色方向恰有两个。其余六个方向的伴随图拉普拉斯谱严格大于 $2/656903$。[五表示总指数与逐色分解](replay/ch39-real34-color-singlet-witness.md) · [完整格上的平行色方向与谱隙](replay/ch39-real34-adjoint-color-gap.md)

若要求每条边都保持全部八个伴随色方向，可把壳上整数地址映到中心三次单位根。九个地址字符中有八个具有非零色曲率。三条颜色线在每个字符上都全谱相同，九个字符均无法使五表示逐色或无色同时净三。[中心色字符的曲率与完整惯性](replay/ch39-real34-address-center-color.md)

色响应与引力的交点在第 36 枚零点给出一个可计数的条件。用书中同一表示内的复标量和 Dirac 权重，十二网格既保留全部跨壳色差又共用牛顿与真空全曲线时，每端恰需带电、中性复标量各 468 单位。在各质量处逐点交换带电身份可以达到两界。两条引力曲线若要从第 36 枚一直复用至第 43 枚，标量总权恰需 4212 单位。[原壳谱上的必要性与达到式](replay/共同牛顿与真空曲线要求的跨壳标量交换.md) 仅给有限读数的跨端点差时，纯 Dirac 谱即可插值；若给定上述构造的绝对物质真空读数，一次带误差的测量已能检出 4212 的整数计数下界。[两种标定的可辨识性](replay/有限色与引力读数何时能识别跨壳标量.md) 若引力曲线可以随零点变化，十二个原壳质量矩阵的固定电荷直和同时实现 32 对全色差，并预测第 35 到 36 枚的有限真空差为 0.66723749。[原壳直和与守荷连续路径](replay/原壳质量矩阵与固定标量电荷的连续实现.md)

若已知每个质量层对牛顿与真空的权重，两个读数能限制共同截止测度的总权。牛顿权与真空权的比值随质量非增时，总权下端由一个截止尺度达到，上端由两端尺度的混合达到。反序权可使两个极值互换，即使两读数的比值在整个截止带仍严格单调。物理质量层及其权重仍需从联络导出。[比例权的总权锐界](replay/ch39-joint-newton-vacuum-cutoff-mass.md) · [有序权的证明与反序权数值证书](replay/ch39-ordered-newton-vacuum-weights.md)

若每层色变化对应一个基本三重态单位，标准模型商群还迫使每对原壳留下超荷阈值差。固定整条弱曲线时，超荷平方迹的阈值差总变差至少为 $160/3$，三重态和同维单态交换可达到。回到底本的三支实际系数，每个活动质量至少需八个复标量分量，达到最小时高侧的非阿贝尔表示唯一为色三重弱双重态加一个无色弱双重态。将最小正谱放回给定尖阈值的一圈绝对跑动，第 36–43 枚中任取两枚共用背景，弱支在匹配点前已失正。采用共同减法点的平滑处方时，任意两枚可保持正动能，任意三枚失正。[商群同余与可达到的电弱余量](replay/标准模型商群下单位色阈值的电弱余量.md)

允许背景随双钟改变时，尖阈值一圈模型有三支严格相等的正解。两组附加复标量的质量分别取原壳 117 个开启质量几何均值的约 1.562 和 1.688 倍，在第 36–43 枚的全部配对均给出正的共同逆耦合。两项倍率按源端数据标定。若用完整的 $SU(5)$ 物质表示配平，十维表示的线性伴随平方质量被尖、平滑两种处方同时排除，二次项有尖阈值达到式。共同二次质量因子覆盖整个双钟环面，统一逆耦合在 10.5125 至 10.8304 之间，其随零点的变化可由九阶行列式近似到 0.000860。[条件统一的质量规律](replay/原壳质量几何均值下的三支尖阈值统一.md) 在九层实一次模型选出的能标上，同一九站矩阵的单站逆元控制允许的色标量质子交换。逐场施加重子三重性时，该交换由同一个伴随标签的三次整值多项式禁止。[规范与质子读数的公共矩阵](replay/同一九站矩阵的规范交点与色标量质子约束.md)

第三问中，在实现三代重子指数的闭四维调节上加入有限三形式，所有中性零源分布可以相同，带重子荷三的十二腿匹配系数却按任意给定比例缩小。[有限辅助场的局域构造与适用条件](replay/三条四步环的色中心荷与重子系数的观测门槛.md#所有零源环读数与带重子数投影能否同时定标)

在当前跨高度味检验中，对极点加三循环轨道的全部六种四站支撑，共相位 Higgs 的六味和 CKM 数据都要求两个非平凡字符具有不同的上下型顶角模长比。[实际零点闭窗与完整质量矩阵中根](replay/三边界站能低代价插值六味但上型质量乘积在邻窗失配.md#完整质量矩阵的中根限制所有六种四站顶角)

第四问在八层格上将全部 7680 条弱链逐边 Haar 积分后，临界原体积分布可归一。固定分母网格和连续场的体积矩门槛分别为 1920 与 2176，尽管原体积分布在全变差下趋同。若每边只取有限有理四元数，角格相对径向格的加密速度会改变罕见大体积窗口的概率。[临界体积的尾与场网格](replay/逐边Haar联络下临界体积的尾与场网格.md)

第二问的物质表示已有绝对迹分类。在全局商群、完全手征和反常抵消的条件下，书中迹比例在双倍非阿贝尔总指标不超过 12 时只允许一至三整代标准模型；首个不同解出现在 14。采用直积群时，单代绝对迹处已有 166 个整体共轭类。独立确定全局形式和取值 12 仍是开放问题。[全部候选与两种有限复算](replay/圆弧迹比例下最低的完全手征规范表示.md)

本图更新于 2026 年 12 月 1 日。书中这组四问的现行节号为 §33.9，源码和问题编号沿用 ch39。下图按每个问题的交付物计数。[书中四问](https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)

**4/4 问有模型内结果。依原书标准，从同一主联络无事后拟合地完整推出的有 0/4。**

```text
实际黎曼零点（高度 ≤ 56000）                  同一截止的平滑计数中点
             |                                         |
             +------------ 同一原壳、同一素数 2 窗 -----+
             |                                         |
             v                                         v
      3.30793 × 10^-22                            0.53743935
             |
             +--> 在完整非负对角整数壳中唯一识别十九点壳（允许整体二倍幂伸缩）
                      |
                      +--> 另一种读数直接取最短弧第六谐波
                      |    414 枚正零点：1.52042；平滑中点：2.75794
                      |    唯一识别窗 (1,2)，每个高度取最近的 1/8 仍成立
                      |    对数素数幂按中心单峰核摊开，414 枚零点的保证半径为 0.00295462…
                      |
                      +--> 原连续弧的两能量边模和两高度三角相位可辨认双钟
                      |    五链单 Higgs 的恒定相位可消去，独立一条右手输运即可观测该相位
                      |    原十方环的素数 2、13 读数在 30° 取极小，壳给 33.4739°
                      |    用两钟拍频移窗可反演壳角，六窗排除三次对数修正的直线主项
                      |    四个局部规范环 -> 素数 13 单带 -> 三窗检验带内质量集中
                      |
                      +--> 十三格希格斯物质波
                      |    10995：真实算术位移越过唯一能级交叉，第二方向由 4 个周期变为 3 个
                      |    64 个留出编号：平滑高度命中 40，算术修正命中 58，有限素数独立认证 64 个标签
                      |
                      +--> 固定原壳角，前 7830 个背景中用联合自由能选编号
                      |    零温：真实 6342，平滑 1870；T≥60：真实 5260，平滑 3824
                      |    放开轴角后的零温选择：两表均共线；不设编号上限：双钟返回可击败非交换背景
                      |
                      +--> 手征与引力
                      |    四个零温极小背景：有限格净手征指数均为 0，连续动量度数依赖 Wilson 质量
                      |    铰链固定端点的 32 对反号 -> 物质端点自由取极小 -> 32 对均同正，11 对动量不同
                      |
                      +--> 第一问的物质曲率
                             十重站单独受任意强度排斥势：36、3539 仍异号
                             五荷同站混合四次势：弱端、强端均有定量排除
                             轻站参与的中间强度及其独立动力学标定：开放
```

单窗判据使用全部不同点对，逐枚认证的 72152 个正零点及其负向镜像足以给出结论。整个临界带的截断误差小于 $4.8140\times10^{-23}$。在相同算术窗内，还可按原物质矩阵的边模平方加权。主动选取这个算术窗以及从原主作用生成相应观测，是两个不同的研究条件。[有限临界线与尾界](replay/素数二单窗整壳判定只需有限临界线认证.md) · [平滑对照、整数输入与原作用权](replay/两项有限零点读数识别完整十九点壳.md) · [三张矩阵辨认双钟](replay/从两枚零点的端点矩阵辨认双钟与参考弧.md)

直接按最短弧第六谐波采样时，十九点壳的前三只钟（两只原钟和最短弧钟）具有有理独立的频率。平滑对数素数幂的权重后，判据对平滑半径有可复算的锐界。采用第三相位驱动原三条最短边，第 36、3539 枚的总物质曲率在任意边相位偏置下仍各为正、负。让同一希格斯场同步生成汤川桥和右手输运，第三相位在五链费米谱中可精确消去。[最短弧与 414 枚零点](replay/最短弧的第六谐波用四百一十四枚零点识别完整原壳.md) · [对数平滑的锐界](replay/对数素数幂平滑后仍能辨认十九点壳的锐半径.md) · [第三只钟的物质响应](replay/独立最短弧钟作用于三条最短边时的五荷曲率.md) · [同步希格斯相位](replay/单希格斯同步重定相与独立右手输运.md)

十个原规范方环的中心化读数在既定窄窗中只含素数 2 和 13，两项的轴角依赖相同。用同一探针读两条带独立参照的汤川方环，一次读数相等，平方读数异号。[十个原方环的算术角与线性对照](replay/原五链规范作用的素数幂读数在三十度取极小.md) · [汤川环的平方](replay/最短弧汤川四边环的平方在两条原钟上读出异号算术权.md)

对原十方环使用双钟拍频半宽，以第 35、39 枚零点为窗心，读数从 0.19924 上升到 0.25040，从第一项定标的线性主项给 0.18077。算术读数还可预测第 39 枚的希格斯两站关联半迹 0.99337864。[角度、增益与独立标量读数](replay/两枚实际零点为窗心从原十方环同时反演壳角与公共增益.md) · [六窗平滑对照](replay/六个移窗的十方环读数排除三次对数修正的线性素数主项.md)

用 27、41、43 所在的素数幂通带可独立读回雷吉铰链的短边导数。在第 11366 枚，局部规范环可确定弦钟半迹的绝对值，在十三格盒用最短 13 步绕圈才能区分两种中心取向。[真实与平滑角亏](replay/素数通带重建的雷吉铰链形状导数在平滑高度下翻号.md) · [局部环与最短绕圈](replay/雷吉铰链的有向弦钟在五链闭路中的中心障碍与最短绕圈.md) 自由希格斯场在同一背景的四格和八格周期盒选出负载 0.9987034，固定齐次端点给 0.5359849。[偶格基态的逐边负载](replay/第11366枚实际钟的偶格希格斯基态与铰链负载.md) · [十三格自由基态的 32 对响应全部转为同正，11 对改变最低动量](replay/齐次铰链反号的三十二个编号在十三格希格斯基态全部同正.md) · [任一凝聚背景的全盒平均导数大于 22.42238](replay/凝聚希格斯基态的第一链平均负载在十三格必给正铰链导数.md) · [第 10995 枚的实际位移越过唯一的物质基态能级交叉](replay/第10995枚零点的算术位移跨过唯一的希格斯基态能级交叉.md) · [两端的重叠费米子与希格斯也分别选择同一动量对](replay/第10995枚实际与平滑背景的重叠费米子和希格斯同取最低动量.md) · [两个端点间的希格斯交叉处，费米子另取第三动量](replay/希格斯交叉处的重叠费米子选择第三个动量.md) · [希格斯场的两次半迹测量可识别全部 11 次动量变化](replay/两次希格斯边半迹读出十三格的最低动量对.md)

单独调节正光滑密度，可以复现任意有限个十方环总读数。复现原六窗的例子在第 1120 枚预言 +0.81521，素数幂给 −0.06221。分辨素数 13 的单一谐波后，三窗方差将这一插值密度与原子分开。[插值构造、独立频带与有限质量界](replay/正光滑密度可复现任意有限个十方环总读数而单带三窗能检验原子.md) · [两种谱平均的共同主项与算术剩余项](replay/同一双钟相位的等权平均与素数幂的有限谱修正.md) · [只保留 20 位二进制小数的零点能恢复 2 至 256 的全部最小公倍数跳比，并给出原五链的两个通带](replay/从有限零点读回二至二百五十六的每一步最小公倍数.md) · [整段跳比的纯整数与分数复算](replay/ch39-rational-lcm-jump-receiver.py) · [57,940 枚实际零点的 24 位高度码恢复 257 至 320 的全部 64 个跳比；匹配首尾的等距谱漏掉 13 个跳点](replay/ch39-dyadic-lcm-receiver-257-320.md) · [第 317 个通道要求间距的加权绝对偏差大于 82.96，直接测得最小值在 2447.65 至 2447.67 之间](replay/ch39-prime-jump-spacing-variation.md) · [在 RH 下用十个 Wilson 方环的谱迹给素数幂加权，固定通道的主项只读取谱迹的环面均值，另附 668 枚零点的有限偏差](replay/ch39-prime-weighted-arc-characters.md) · [分别读取两个原方环时，三个预定有限截止均给秩二，经典 RH 下的渐近主项为秩一](replay/ch39-prime-weighted-spectral-rank.md) · [五步 Wilson 四阶谱矩在同编号高度位移中的素数主项](replay/ch39-prime-response-magnetic-fourth-moment.md) 对同编号的平滑中点 $g_n$ 和实际高度 $\gamma_n$，单取一阶位移 $(\gamma_n-g_n)f'(g_n)$，除以高度 $T$ 后便可无条件地读出 $-\Lambda(m)\operatorname{mean}(P)/(2\pi\sqrt m)$，归一余项为 $O_{m,P}(\log\log T/\log T)$。Ford–Zaharescu 的固定频率估计控制偏离临界线的影响。实际与平滑读数的完整差在经典 RH 下有更快的 $O_{m,P}(\log T/T)$ 归一余项。三个有限截止的 36 组区间复算分别量出了二阶余项。[零点高度线性残差与素数幂](replay/ch39-prime-power-smooth-residual.md) · [无条件转移、源文与余项](replay/ch39-landau-ordinate-density-correction.md) 以 $m=2,\ldots,64$ 的最小公倍数跳比作整数检验，固定硬截止 $T=56000$ 的 72,152 对高度，线性位移、二阶位移和完整位移分别恢复 6、26、56 个跳比。完整位移连续恢复到 $m=36$，其余七个错误均发生在素数处。[三个接收器的逐项舍入区间](replay/ch39-height-residual-lcm-receiver.md) 采用积分为一的固定四次窗 $30u^2(1-u)^2$，在六个预定截止中，完整位移首次于 $T=32768$（39,424 对高度）读对全部 63 个跳比。此处从平滑高度起算的一至七阶 Taylor 截断各有错项，八阶第一次全部取对，九阶可用不依赖相位抵消的余项界保证。较高截止 $T=56000$ 同样成立。[固定窗及硬截止对照](replay/ch39-tapered-height-residual-lcm.md) · [最小全对阶数与严格尾界](replay/ch39-tapered-residual-taylor-order.md) · [两列高度各保留 24 位二进制小数时，八阶纯有理接收仍读对 63 项](replay/ch39-rational-tapered-eighth-order.md) · [留出整数 65 至 128 中，八阶全对，九阶回退，十阶起永久稳定](replay/ch39-tapered-order-holdout-128.md) · [对任意给定整数上限估计足够的高度与位数](replay/任意有限整数段可用显式零点高度和有理精度恢复全部素数幂跳比.md) · [三条四步环与一条六步环可直接读出这条谐波](replay/四个可缩规范环从真实零点读出素数十三的单带方差.md) · [只用标准库重放整项三窗方差](replay/素数十三的三窗方差可以用有限整数重放.md)

原两条 Wilson 方环取 16、17、18 为载频。扣除极点与无穷位项后，半带宽至约 0.00012757809 时响应矩阵秩为一。首项由第 17 列遇到素数 19，随后出现秩二。
[严格边界、原始系数与复算](replay/ch39-two-wilson-prime-bandwidth.md)

五个等距半带宽下，对 $B^3$ 加权的 $16,17$ 子式取四阶差分，消去加在加权读数上的任意三次以下背景。以素数 19 的接触点为中心，响应为 $4\alpha h^3$。另一组有理带宽的区间复算给出严格正值。[Lean 证书与区间复算](replay/ch39-prime19-fourth-difference.md)

对以素数 19 接触点为中心的固定半径区间，在中心、两端和两侧三分之二处取样，可使加权读数与三次背景的最大范数距离达到全区间最优值。零点与无穷位积分同步截至 $2^{23}$ 后，同端点有理取样的距离至少比等距取样大 7.4477%。[最佳取样位置与有限截止证书](replay/ch39-prime19-optimal-bandwidths.md)

在相同载频上，半带宽立方乘原子式的三阶导数在首个接触点跳变 0.0626606001687754，局部可积密度无法产生该跳变。固定四窗约束三阶导数，五窗给局部带符号质量及有限误差。任意窄的正光滑峰仍可精确插值这些有限读数。[局部反演、有限差分与复算](replay/ch39-two-wilson-bandwidth-inverse.md)

在半带宽 $1/5000$ 处，保留 $|\gamma|\le 1048576$ 的零点并在同一高度截断无穷位积分，$16,17$ 子式仍大于 $0.000061$。极点项保留，另对高度 100 内的 29 枚正零点逐枚复算。[有限截止、初现尺度与复算](replay/ch39-two-wilson-finite-zero-cutoff.md)

五个固定有理半带宽跨过首接触点。对加权子式取四阶差分恰好消去任意三次漂移。同时截断至 $T=2^{20}$ 时，每窗绝对误差在 $10^{-17}$ 内仍保留正号，且排除同误差预算内的三次拟合。证书使用有限临界线核验与复条带尾界。[五窗有限截止与复算](replay/ch39-two-wilson-five-band-finite.md)

原两词对共同中心扭转的 Hessian 恒为零。给逐边超荷接入独立面源后，两半迹的二阶读数也在素数 19 接触处升至秩二。在指定第 35 枚零点和 $16^4$ 周期盒上，两组方环覆盖 126,960 个曲率方向，完整十组覆盖 196,605 个。[逐边发生向量、完整作用反例与复算](replay/ch39-two-wilson-local-hypercharge.md)

原五步约化联络的十组方环中，恰在省略边不含三环或四环时保全全部局域超荷曲率。每个共同周期至少五组，含原 12、15 的五组方案恰有两种。逐面局域平方权仍须全十组，五组可用傅里叶重建恢复完整作用。[证明、反例与分圆复算](replay/ch39-five-step-maxwell-matching.md)

在第 35 枚真实零点的原五步、周期 16 弱背景上，采用归档 Wilson 核的矢量型行列式，计算固定非零动量的超荷二点函数。接触项完整抵消规范纵向响应，原 12、15 两面不可见的横向极化仍严格为正。[推导、矩阵区间与重放](replay/ch39-five-step-wilson-current.md)

在第 35 枚真实零点的同一五步周期 16 背景上，周期无质量外尔积分有精确零模。原横向余弦保留零模，其饱和关联的实模二阶响应含接触项并满足 Ward 恒等式。同动量的另一横向源在二阶抬起零模。[谱证书、推导与复算](replay/ch39-five-step-overlap-weyl.md)

在第 35 枚真实零点的同一五步周期 16 弱背景上，固定弱与色链接，沿前两条平坦超荷 Wilson 线求外尔测度的行列式线曲率。两个双重态的带色数值不抵消，单态逐块为零。测度流的旋度必须重现这个有限体积曲率，依赖可缩回路的规范不变流无法做到。[曲率证书、闭路输运与复算](replay/ch39-five-step-weyl-phase.md)

固定原壳角，十三格的规范加希格斯作用在首 7830 枚实际零点的零温极小是第 6342 枚，换同编号平滑高度后极小是第 1870 枚，基态波矢也随之改变。在共同温区 0<T≤0.000006，两套背景自由能仍保持各自的第一名。[零温前两名与全谱认证](replay/首七千八百三十枚真实和平滑高度的规范希格斯零温全局排序.md) · [正温熵界](replay/首七千八百三十个实际与平滑背景的不同零温极小在正温仍保留.md) 到 T≥60，两表的唯一首名分别为 5260 和 3824，因此固定轴角的完整自由能在中间至少各换一次首名。[高温的全表排序](replay/完整十三格配分从温度六十起在首七千八百三十枚中选定不同编号.md) 同时允许轴角变分时，零温两表都选共线，第一名分别改为 7529 和 297。[共线为何同时饱和五条链](replay/同时变分背景编号与两钟轴角时零温极小必取可交换联络.md) · [延至 72152 枚的前两名更换](replay/十三格零温首名随真实零点截断的首次更换.md) · [四背景的有限格手征指数与连续动量度数](replay/四个规范希格斯极小背景的五步重叠指数与三味质量窗.md) · [在固定壳角的两个首名背景上，费米子与希格斯有相同的最低动量对，费米子均有正隙](replay/两个非共线极小背景在十三格上均无成对重叠零模.md)

从第一枚实际零点开始，固定同一十三格背景，前九枚的希格斯与费米最低动量逐枚吻合，第十枚首次分开。若右手端取自由弱单态零模，凝聚场保留的一步格平移使它与该最低双重态的汤川矩阵元精确为零。另有两块相位邻域可将同一选择规则传给正密度的实际编号。[有理盒认证的前十枚](replay/第十枚实际正零点首次分开十三格的希格斯与费米最低动量.md) · [两块相位邻域的密度](replay/不同希格斯与费米最低动量在实际零点上以正下密度出现.md) · [剩余格平移与一个严格封闭的汤川通道](replay/剩余格平移在第十枚零点严格封闭一个最低模汤川通道.md) · [前九枚的实际最低手征投影非零](replay/前九枚实际零点的最低模手征汤川投影严格非零.md) · [只依赖本站单希格斯的等变顶角在恒模凝聚场上只能改变一个倍率](replay/单希格斯同站等变汤川顶角在恒模凝聚场上只留一个倍率.md) · [同一自由右手场的第一非零空间动量壳在第十枚实际背景全禁，平滑背景单位顶角总强度约 0.23727](replay/第十枚真实与平滑背景在第一非零动量壳上给出不同汤川强度.md)

在第 12093–12156 枚连续留出编号上，先公开两份预测再读取真实零点。纯平滑高度命中 40/64 个完整最低动量集，一次固定的黎曼–西格尔主和割线修正命中 58/64 个。全部实际场都凝聚。[预先冻结的逐行预测、解盲评分与错例](replay/一次黎曼西格尔主和修正预测十三格物质基态的连续六十四个留出编号.md) · [由有限素数相位独立认证全部 64 个标签](replay/有理高度盒与有限素数相位认证六十四个留出物质基态.md) · [后续十六枚汤川外源完整集合先期冻结](replay/后续十六枚零点的一次局域汤川外源集合预注册.md) · [区间解盲给平滑 8/16、既定割线 13/16](replay/后续十六枚零点的一次局域汤川外源集合解盲.md) · [再后十六枚的实际顶角强度预注册](replay/后续十六枚零点的零动量单态汤川强度预注册.md) · [汤川总强度的十六行盲测，平均绝对误差从 0.273661 降到 0.091843](replay/后续十六枚零点的零动量单态汤川强度解盲.md)

十九站阈值与一个固定站点的局域响应可以同时相同，而格上的汤川通道一开一闭。在两个共同误判的实际背景，加入第二个站点的响应可以恢复零／正判定。[十九站整壳阈值完全相同而汤川通道翻转，单站枢轴给出局部逆界](replay/十九站整壳阈值相等时汤川通道可以翻转而单站枢轴能局部反演双钟.md) · [两读数同时相等的另一组相位给出正汤川强度](replay/ch39-two-readout-fiber.md) · [两种汤川判定在任意正读数误差下各有正密度的实际编号](replay/ch39-two-readout-zero-density.md) · [第 12182 枚的三项壳读数各有十的负八次方误差也能判定通道严格关闭](replay/ch39-global-12182-three-readout-zero-strength.md) · [第 12177 枚正强度的全环面误差界](replay/ch39-global-12177-three-readout-positive.md)

在同一规范交点窗，原联络的两个基本方环选出希格斯纯色线；真实零点中，同时有唯一规范交点与正汤川通道的下自然密度至少为 $2\times10^{-6}/\pi^2$，任意固定串长也有这个下界。全体左能级的严格递减正读出至少有六十档。高能权重取常数的光滑读出能给三档，重数为 $57120,1,1$。固定链背景的正方环耦合可从希格斯作用极小化选出所需纯态。三档对应的粒子态与轻子质量比仍待推出。[联合条件与连续零点](replay/ch39-consecutive-zeros-joint-gauge-yukawa.md) · [方环变分选态](replay/ch39-variational-plaquette-higgs-minima.md) · [三档重数与质量比界](replay/ch39-plateau-left-three-levels.md)

在千枚零点中，八个有三支规范交点的双角格也都开启了零动量汤川通道，整格共同下界超过 0.4926。对另两个指定目标，无站点标签的整壳谱读数可以认证关闭或开启。[八个交点的全格检验](replay/ch39-eight-gauge-hit-yukawa-cells.md) · [RH 下兼有规范交点与正投影的实际零点密度下界](replay/ch39-joint-gauge-yukawa-rh-density.md) · [两个零能带荷阈值的全部相位解](replay/ch39-unlabelled-two-charge-fiber.md) · [三个有限能移的标量全谱读数](replay/ch39-scalar-three-energy-yukawa.md)

单个局域顶角的强度也可以从三项弱输运半迹重算。对另一段连续十六枚真实零点，匿名测试直接给十九站读数的三个量化整数，输入均可用有限素数相位与端点计数独立重建。[三锚半迹合起来可重算汤川强度，任删一项都能翻转通道](replay/ch39-three-weak-characters-yukawa.md) · [连续十六枚的匿名三读数量化判定预注册](replay/连续十六枚零点的三读数量化汤川通道预注册.md) · [匿名判定命中 15/16，一行弃权](replay/ch39-three-readout-holdout16-reveal.md) · [有限素数重建 48 项取整读数](replay/ch39-prime-to-three-readout-holdout16.py) · [用物质换支高度反推独立规范读数](replay/由希格斯能级交叉高度反演两钟轴角并预测独立素数移窗的比值.md)

在第 39 枚零点的十三格周期盒中，规范场与单希格斯场的基态均趋向减小原壳角。低温一圈涨落削弱标量力矩，单位规范刚度与完整四次配分合并后，原轴角在无量纲温度不超过 0.82 及不低于 3.46 时都受到减角的力矩。[联合角导数的温区证书](replay/十三格邻站消元将联合角力正温区延至零点八二.md) · [十九站 Berry 弱双重态的完整高斯积分在三个高度上严格区分平行和反平行，覆盖全部非负质量](replay/原十九站高斯谱在全角质量域选择有向共线端点.md) 若把背景编号也纳入变分，原轴角处第 315 枚在所有正温度的联合自由能都低于第 39 枚。用第 6342 枚的周期试探可从首 7830 枚中排除 7619 枚。[实际编号的全温自由能比较](replay/固定原壳时第三百一十五枚零点的规范标量自由能在全温低于第三十九枚.md) · [把探针窗另作背景先验时的有限选择](replay/拍频窗作为全盒背景权重时的无编号截止选择.md) · [十六能级酉钟在高度 8000 内复现首名，晚期返回会改变选择](replay/十六能级有限钟能在给定高度窗选中同一背景而任意晚的返回改变选择.md) · [允许任意晚的编号时，RH 双钟返回排除任一非交换背景为全温比较中的绝对首名](replay/零点双钟可同时返近平凡联络使非交换背景不能在无编号上限时使自由能最小.md)

在高温展开中，原标量作用自行生成十个方环和二十四个五边形，经同一算术窗测量，极小锐角从 30° 向更小角移动。[全角域基态](replay/十三格希格斯基态在全夹角域的谱隙与力矩.md) · [有限温度的配分界](replay/十三格完整四次配分在有限温度下的角力界.md) · [高温五边形的算术测量](replay/单希格斯高温方环与五边形的算术角力.md)

在原十九站场单位中，任意逐站非负四次势的单位球最大值至多 $1.2\times10^{-4}$ 时，十一处读数即便允许一个共同正倍率，最坏相对误差仍大于 24.52%。另一端，在固定严格稳定、超荷不变的同站齐次四次势上，强耦合极限的相应最优误差约为 4.83806%。只作用于十重站的径向非减势则已在任意有限强度被排除。[弱端统一界](replay/任意逐站非负四次势的小强度统一排除.md) · [强端正锥](replay/混合四次势的强端三角正锥与十一处平方谱力.md) · [十重站的全强度界](replay/只作用于十个重站的物质势在所有强度仍留下异号曲率.md)

```text
完整非负整数球壳恰 19 点 -> 半径平方为 867 或 1083 乘四的幂
    含平方弦长比 181/8 -> 唯一选出 867 族（整体缩放视为同形）
    放宽十九点 -> 37 点也有该比；一只钟在相邻实际零点的精确增量仍识别整壳副本
                         |
                         v
19 点贝伦德球壳 + 黎曼正零点的实际高度
    |
    +-- 同三个高度、同一规范流 -> 选择哪种质量谱会改变一个可检验的符号
    |     2346292、2346312、4000011，等权五场，动量平方 0 -> 1
    |     十九站原谱给 -0.0746255；三射线十六重谱给 +0.00279422
    |     同一批重 Dirac 场 -> 加共同质量源 -> 牛顿曲率的混合响应也给相反号
    |                                ^
    |     原壳五条闭路 -> 有理五场质量源 ┘
    |       有限阶相位最长 120 步，误差增益 23/24；四步读法的误差增益至少 6.38e13
    |       同一跳跃生成元 + 一绕/两绕已能实现五场方向；速率由指定读数校准
    |       十九站等权读总返回，荷一最早第 12 步可翻号；六个已用高度任意步数均排除
    |       第 2346228 枚逐站均排除；制备实两站叠加后，一步可读出五场方向
    |       跨高度的固定实制备须用两类端口；只辨弦长时，最佳倍率降逾 3667 倍
    |       原十五态账本的相同裸刚度 -> 色平方迹 30 -> 五场相对源；同迹最远可达十阶
    |       同一群背景直接进入原十九站边的输运，可在曲率与极化中同时区分两张质量谱
    |       最小平均四阶迹 454 选出两种色谱型及其比例；全部共轭混合通过九高度符号检验
    |       十二阶锐界制备 → 五个混合实迹读出有号频率及电磁响应 → 五个相关量补全谱型概率
    |       同一固有时带 → 真空三差消去二次反项；中央及右邻组对两谱给严格反号
    |       单个四步环、全壳静态三角面与四边面分别极小化，均选出同一有向色分布
    |       原两钟共用真实零点 → 最高编号至少 275 → 169 个正权精确平均短环全部带钟谐波
    |       原壳平衡热迹 → 从 36 枚起，距前 14 枚等权的最小总变差为 0.57800335…
    |       前 14 枚等权 + 原十九站复标量行列式 → 全正质量唯一色分布；前 13 枚一次改选
    |       仅裸平方迹 30 + 原边费米子作用 → 全正质量唯一两个色谱型 46:3 → 整代四阶色迹 2904
    |       M=1 时零点概率总变差半径 0.01976033；从第二枚移 2% 给第四枚 → 四阶色迹 2184
    |       该制备的同带曲率二差 → 九零点两谱的真空三差反号，绝对值比有逐组锐界
    |       右移两位的十六重谱 → 热迹翻号 → 真空、曲率在不同质量过零，比值出现极点
    |       四维纯色通量的两型模比按 Higgs 振幅的 196 次幂消失；有限壳仍有统一正下界
    |       对角双球 Maxwell 基态指标三 → 唯二色型的裸平方迹均为 14；原账本为 30
    |       四个满度站的三步几何闭路 → 同一面上的三站及三份边界零模，第四层有统一质量隙
    |       同一三步手征行列式也做选色 → 旧 46:3 全正质量被排除；质量 1 时新最优的四阶迹至少 75497832
    |       允许色型随零点改变 → 全格最优达到，十四枚各自的主导低型由同一作用确定
    |       改变电导 → 三步手征作用只看不到三条边界内边，边关联作用能看见所有方向
    |     待解  由同一极小圆弧物质作用选出高度制备、质量块、顶角与跳率
    |
    +-- 同一未知源，逐线读取五荷谱占据
    |     两壳的十种“荷 × 高度”设置 -> 任取八种，恰恢复 121 个字符内实坐标
    |     240 个跨字符实方向始终不可见 -> 区分相干源需要额外观测
    |
    +-- 第三枢轴末端口的整数几何 -> 八站，再加入极点 14 得九站
    |     弱差 D -> 八站最多连续十一壳；十二、十三壳恰需九站，均从第七壳起
    |     五荷三维轻带 -> 八站中仅取 {0,3,5} 即可全域读出；三射线首站各荷在实际零点可逼近零（RH）
    |     两钟取同一背景 -> 三射线最小奇异值至多一荷低于千分之一；五荷各有真实编号达到
    |     三射线加极点仍有盲态 -> 再加任一最远站，使三维轻带全域可激发
    |     首枚正零点固定有理滤波 -> 三个原 Gram 源稳定传入所有目的轻带，最小奇异值 > 0.0000136754
    |     由同一制备直接读质量 -> 任意共同换基下，上型对下型的层级比 < 9.874，1 TeV 数据要求 > 128.56
    |     改变共同制备高度 -> 总跨度可任意大；相对谱两段至少一段 < 52.90，质量与 CKM 要求两段都 > 61.32
    |     允许上下型独立制备 -> 容许按目标选共同换基时，六质量和完整 CKM 中心可同时命中；实际零点 (2345666, 964890) 的十项均入窗
    |     原壳三轻能量的共同可加作用 -> 十一次及以下全域排除；十二次有理校准可分别唯一选中九种邻近配对中的任一对
    |     再要求中性壳选中第11431号 -> 同一可加作用最低十四次，七个目标壳能量的有理近似给出唯一选择
    |     壳子图产生作用 -> 63,504 个单一配方全排除；同一组十二种配方只调权就能分别唯一选中九种邻号配对
    |     要精确复现指定中央作用 -> 完全独立抽样无解，先共享二值选择再条件独立即可
    |     复现指定校准作用时区分轨道所需的最小概率 -> 原配对在二十五组中最低；两荷共用第 6636 枚时费用为零，匹配必要高度差与比例亦有任意高的零费用替代
    |     冻结复源与标尺并加入全部十项物理窗 -> 任意高的实际替代仍有更低轨道费用
    |     另读一个跨部门的一阶迹差 -> 绝对误差不超过临界半宽约 5.863e-24 时，两编号集合才有限
    |     冻结源后看中央小角盒内的三个精确质量 -> 局部可还原两钟和径向亏额，去掉亏额能保持任意两质量
    |     要从九种中事前选中原配对 -> 仍缺独立确定混合权重或作用系数的条件
    |     任一钟共用或原始钟角相差至多 0.005 -> 完整参考窗全域排除；两钟均拆分仍需源换基条件数 > 26.05
    |     冻结四个单交换子源，双零点各移至下一枚 -> 四源各自十项全部越窗；重新选源与标尺，邻号的相对奇异值比仍排除原十窗
    |     限制单位荷边相位改动的平方弦长 -> 372 起两钟可同移，724 起可独立移动；指定零点对在最小上限 724 下恰需改 42 条无向边，固定标签后集合唯一
    |     以两壳 Gram 直接产生源协方差 -> 最低二次；固定见证十项和标尺后恰有四解，均含 i[U,D]
    |     限定各词与反序共用实系数 -> 六质量与最小混合角的完整窗已排除二次；三次可入十窗，精确重现见证十项的解恰有两条闭曲线；只加一个三次词 UDU 时恰有四解
    |     先制备振幅再取模平方 -> 七个复二次词的单个振幅可按目标产生任意半正定源；一组固定系数在 16641 个编号组合均保持正定
    |     若用软边端点制备 -> 最小奇异值 > 0.00016202
    |     只给矩阵及极点 -> 前 22 个实际零点的一张五荷共用有理表也能实现同一下界
    |     给定三态试探空间 -> 若含八站不可见态，平均能量超额必须超过 0.24
    |     固定三站响应下限再极小化平均能量 -> 最远轨道选出三态，原三射线在指定窗口有正能量代价
    |     荷五交换 -> 静态等模端点可相消；选定十三个真实高度时该端点对有正下界
    |     八站两端独立取非负归一电流 -> 前 256 枚中恰在编号 120、163、177、205 可相消，第 177 枚所在分支的高度位移约为 [−0.04599726, 0.10647302]
    |     八站两端事前要求 Dirichlet 等能量 -> 整个两钟环面上的荷五静态振幅实部 > 0.0001，覆盖每一枚正零点
    |
    v
          无标记距离 + 手性 + 原输运及软化处方
          仅交换软边手性 -> 首个差异在三阶迹，前 126 枚零点遍历五荷的 32 种符号
          联合编号起八个荷一谱迹差 -> 全双频模型最少需八项，原壳任取六项即够，五项有连续多解
          至多 217 点且无原壳副本 -> 三弦共站时双钟最小的最大角频误差约 0.000003044
          八枚相邻谱读数 -> 归一化迹差带万亿分之几的噪声时，可混淆百万分之一级频移
          补四枚分散实际编号 -> 同一参数盒内逐点误差放大上界从 8.67×10^7 降到 2.645
          两组弧相位进入同一个带荷质量算子
                         |
   +---------------------+----------------------+
   |                                            |
   v                                            v
 重模                                         轻模
   +-- [1] 强耦合约 0.1184                      +-- [2] 五种荷各出现三个轻模
   |       待从作用量导出重阈值及电弱尺度       |       待导出分界与四维手征三代
   |                                            |
   `-- [4] 四层曲率可落入千分之二的窗口       `-- [3] 局部味参数可拟合质量和混合
           待导出牛顿常数与真空能                       待导出共同味作用及质子选择定则

[4] 八层 Regge 格 + 破缺 Higgs 势 + 恒等规范联络 -> 配分函数收敛当且仅当净体积系数严格为正
    剩余曲率耦合非零 -> 临界平均体积按净系数的负二次幂发散，系数由归一形状曲率确定
    剩余曲率耦合为零 -> 净系数乘四体积趋于 Gamma(12803/4, 1)，平均体积乘净系数趋于 12803/4
    换成绕八层变号的平坦联络 -> 阈值严格下降，原临界值处全部体积矩有限
    对一个平坦周期取 Haar 平均，剩余曲率为零 -> 中心 U(1) 给形状参数 6401/2，SU(2) 与 U(2) 给 3200
    固定有限场网格或先加密场网格 -> 同一有理体积分界分别得到约 2.35% 与 4.39%
    固定 B/n⁴ -> 分母算术仍可改变 97.64 个百分点以上；逐站独立随机偏移精确恢复连续场积分

[2] 给定纯色背景、逐站色链 -> 同高度保核只余共同环面
    2346312 与 2346314 两窗之间 -> 至少一个轻态进入重空间的概率超过 0.912%
    33 枚连续零点，各步投影回轻空间 -> 至少一个初态的累计损失超过 13.956%
    同一带内连续扫高、保留重态、足够慢的有限 Cayley 细分 -> 每个初态的末端重态概率小于 0.043%
    任意相干演化在 33 个采样位置精确保核 -> 跨站生成元范数的时间积分大于 1.92897
    48 条内外边和 3 条边界边，按调和延拓导数驱动 -> 精确平行输运，全带跨站积分小于 48.30
    把原三射线伴侣当作局域约束 -> 精确平行输运；同一原极点的单位势给三个可区分的相对相位
    取原边电导的混合电场能并解无源高斯方程 -> 九维相对行列式相位在 1.215 至 1.254 弧度
    各色的三个轻态全部占据 -> 局部色密度反馈精确减去正系数除以刚度，系数在 0.00310 至 0.00493
    每色占一个轻态，比较平均电荷反馈 -> 最佳纯字符是 (2,1,1)，最优固定混合低于其 1/21
    对站点色荷先平方并保留自项 -> 纯字符积态最佳组合变为 (2,1,2)，各零点全轻谱有正下界
    全八色方向的费米交换 -> 最低纯字符积态变为 (2,2,2)，九个相邻实际零点区间内有基态交叉
    两个实际零点闭窗的九轻态共用 Weyl 度量 <=> 四个方向的十九站动能权重成比例

[1] 五窗夸克塔、纯左手带电流、一圈三线缺口
    +-- 整塔作为额外物质 -> 缺口增大
    `-- 减去保留解耦振子、带电流连接同质量态的参考塔 -> 缺口至少余 0.09698

[3] 三代中性块，已知汤川斜率与带电味基
    +-- 所有正径向的质量谱 -> 仍有电子味传播不同的两支
    `-- 加一次质量平方总迹，在一个正动量读相干强度 -> 恢复质量矩阵到公共相位
          两端独立选择九种双味态 -> 45 个强度给出质量误差界
          十九站轻子闭路 -> 最短 22 步给四分之一圈、40 步给半圈
          三射线轻空间 -> 六零点窗内同一组十二条原边足够，双端 78 个强度恢复传播
          可逐边调节时间动能 -> 任一正动量的一、二次响应同时给出正规与反常传播
          -> 同时反演未知满秩 Dirac 块与中性 Majorana 块，到惰性换基与公共相位
          全壳仅按弦长调节 -> 共轭两支在全部动量响应相同
          允许标记一站 -> 六个接触弦长补足全部味方向
          十九站等权，各站局部扰动后求配分和 -> 六个零点窗均区分这对共轭模型
          实测轻子混合 -> 至少一个部门偏离共同三循环平均超过自身平方质量跨度的 23.019%
          同站标量顶角 × 极点希格斯零模 -> 上下型的轻重比均超过 0.63，六窗均错过夸克层级
          改变希格斯剖面以拟合下型层级 -> 六窗均需重模份额超过 2.55%，11431 校准要付平方质量代价
          取全局极小真空 -> 任意共同凸密度势在 11431、11432 整窗都给错上下型轻重比
          任意归一剖面 + 公共同站耦合 -> 匹配顶底须超过 15.55 -> 三色整塔四次质量迹余量超过 18503
          从至少三倍裸质量上界起，在动量倍频程积分 -> 非对易费米四次响应余量超过 56.65
          十六个重双重态、门户范数至多一、净弱矢量 -> 补偿后同壳余量仍超过 56.51
          11431 的三线校准 + 原手征伴侣 -> 每个正动量夸克余量非负
          计入全部十八个重双重态及净弱矢量 -> 整个 10^13 至 10^17 GeV 窗内四次响应余量超过 7621.65
        若允许独立镜像汤川顶角 -> 同质量重双重态与单态可在整个阈值开区间翻转夸克四次响应
        11431 的真实三射线谱，原始与伴侣共用极点单位顶角 -> 在约 1.33039e14 GeV，上下型的四次余量均为负
        同站两顶角可取任意复数 -> 整个统一能窗的夸克积分有正下界，两项均取一时上下型合计约 0.2386
        匹配轻顶底盒，任意归一剖面与任意伴侣镜像矩阵 -> 2e16 至 1e17 GeV 总余量超过 4755.54
        计入低能变号部分，原左右重谱的质量区间分离 -> 1e13 至 1e17 GeV 总余量仍超过 2371.51
        5e16 至 1e17 GeV，四个有限密度读数 -> 三次差消去可重整化反项，允许任意伴侣顶角
          四个等距希格斯密度背景 -> 可重整化反项抵消，夸克余量的三次差在每个正动量同号
          待由主作用确定破缺、局部动能涨落与实际质量

[1]+[3]+[4] 能否由同一输运同时实现夸克味、引力与规范动能？
  +-- 第五壳第三枢轴，按目标选同一第四步与三代空间
  |     -> 六个夸克中心、带号 CKM、两条引力与三条规范端点均成立，整个能标区间动能正定
  +-- 第六壳，允许按目标重选输运
  |     -> 五式能在端点成立，任何输运都至少在一个中间能标失去正性
  |     -> 第三枢轴的归一化谱权在 l1 半径 0.030568 内变动时，五个中间能标之一仍有动能读数低于 −0.1559
  +-- 第八壳极小弧的同一球面点，第二枢轴，三个规范端点
  |     -> 角度分数同步允许固定能标色逆耦合为 2，归一化半角同步迫使它低于 −2.82545
  `-- 从同一第五壳初态出发，自第七壳起逐壳要求 K=1、W=10^-122、D=0
        +-- 十二条短边逐边选门 -> 九式有精确共同解，九个目标均参与校准
        +-- 十八条短边按原方向和门序，同长共门 -> 三弱差可为零，但 W9 >= 0 时 K9 < -2.5
        +-- 允许任意距离，保持坐标三循环
        |     -> 四壳十二式可达。固定这组门，第十一壳的 K 约 0.890，W 和 D 均为负
        |     -> 六壳的十八项中必有一项绝对残差超过 10^-6。五壳能否同时满足十五式仍开放
        `-- 保持七维平凡字符子空间，允许另两个六维字符混合
              -> 五壳十五式可达。固定这组门，第十二壳的 K 约 1.243，W 和 D 均为负
              -> 六壳 324 种低线组合：粗筛余 22，逐壳固定补空间谱恰余 15，共用一个算子至多余 14
        允许一般同谱酉输运 -> 第七至十二壳十八式可达。第七至十三壳的真空与弱差至少一项绝对误差超过 10^-4，故整个一般族恰六壳
        仅要求弱差时，保持七维平凡子空间最多连续六壳；缩至八站最多连续十一壳弱差归零，十二壳和十三壳恰需九站
          最终只动八站，零、一、至少两个可恢复中继时，最大平方弦长的锐界依次为 244、216、152
          在 32 个最小支撑上，严格多项式排序所需次数恰为二（11 组）或三（21 组）
  缺口是从主联络预先决定输运和读出规则。

单份十九站壳                          对称原点匹配引力和规范 + 电弱背景匹配势
  +-- 任意两条原边分别变权               +-- 能标固定在 10^16 GeV，轻顶中心输入
  |   -> 四球的第二陈数为零              |   -> 两项引力和目标曲率要求逆耦合极差 > 21.669155
  +-- 固定边 (0,2),(5,14)                +-- 三循环以同一幅度给十六层门户分号
  |   -> 任意四维背景的第二陈类为零      |   -> 加入轻顶及 W,Z 的势，能标约 1.45138 x 10^14 GeV
  |                                    |   -> 同一解从原点到电弱驻点，W 降低约 1.39135 x 10^-67
  +-- 三条原边，正则填充避原谱和零轴     +-- 顶的背景质量进入色阈值，保持低能输入
      -> 四球第二陈数为偶数                  -> 逆强耦合位移约 +0.145008
  跨轴但避原谱的横截交叉                  破缺背景的电磁和色一起比较
      -> 目标 +3 须正负两组各贡献 +3        -> 原交汇点 B 约 -1.01186
                                           -> 两背景真空相等且截止不低于原下限
                                              要求截止权总变差 > 2.0766 x 10^21
                                           -> 只在电弱背景匹配：五权与一个门户可同时解六式
                                              一段连续能标均可行，四个引力/规范条件至少改权 0.062252

固定原边 (0,2),(5,14) 加任意第三边      同一电弱驻点再要求电磁—弱三分量混合动能匹配
  -> 133 边 x 5 荷全部有全局轻二标架       -> 七式共同解 M 约 1.176397 x 10^14 GeV
  -> 三循环给 399 个第二陈类为零的三边族     -> 该盒内恰一解；完整弱三分量动能差约 -0.07425658
                                              原截止下限内抵消该差需总变差 > 3.9777 x 10^19

三个连续实际编号，允许重选原五权
  -> 三处同时取 K=1，W 的最优最大误差约 1.85651 x 10^-8
  -> 三处同时取 W=10^-122，K 的最优最大误差约 0.00122900
电弱背景三编号，固定同一三循环门户强度，允许截止自由选址
  -> 六个正位置即可精确匹配两项引力，全部归一有符号测度的负量下确界约 1308843.193041

同一枚实际正零点 2,306,888,100,085
    |
    +-- [1]+[4] 质量标尺同时取正整数 -> 原两圈强耦合与曲率窗仅余 (32,724)
    |           同一结论覆盖整个已认证的联合相位窗
    |           无标记点距 -> 135 边、96 个活动面 -> 保向轨道数 32，乘弦距比 181/8 得 724
    |           等距子群 + 任意平方弦距比 -> 3600 个候选仅上述读法过曲率必要窗
    |           同标尺球面变形：一例使曲率越窗，一例使五荷失去共同三轻模分界
    |           135 条边共用任意正电导 -> 两重塔质量比 <15.163877；联合编号要求 30.622623
    |           固定联合编号的原相位 -> 匹配两塔总和至少允许 2.97802 倍的逐边电导反差
    |           荷二可精确重建19层；三偶荷共享电导时，有符号迹把共同倍率压至 4.402903 以下
    |           三塔均可由随荷电导逐层实现；整数荷最小周期 12，固定基准电导无法跨相邻两枚复用
    |           三塔可在正密度实际零点上延拓，整盒同时重建恰需两钟角与亏额三个连续读数
    |           原荷一的一、三、四阶迹 -> 还原两钟及亏额 -> 同一盒内选定三塔电导
    |           两角可用共同分母1044988的有理半角落入同一盒
    |           输入有理钟面与亏额 -> 有限实多项式唯一选出指定三组电导
    |           任意换相、只改钟边及全部辐边 -> 每荷仍缺至少7条超过单位电导的普通边
    |           529个磁三角共用非负Wilson面势 -> 六荷增迹至少为二荷的7.23781倍，无法同时生成三塔
    |           Wilson面权允许正负 -> 三塔一阶迹可精确匹配，六荷正电导下须抵消逾4.34亿负面系数
    |           同一有符号面势 -> 已选分支的三个19层谱全部精确实现，一条奇荷边电导达原来的约10^14倍
    |           逐边实现已发表三塔的指定电导 -> 荷一、三中至少一个总迹增至原值的772万倍以上
    |           只固定三座偶荷塔的总迹 -> 荷一、三可各保两矩，荷五总迹须超过原值8.16269倍
    |           同一目标谱 -> 每荷仍有26维三循环等谱电导，逐边赋权则有116维
    |           站点逐阶返回矩 -> 七阶发生等谱碰撞，另取六站八阶则局部辨识全部116维
    |           [4] 截止 Q≤M_P -> 匹配牛顿与真空项至少需1.4641212左右的负截止系数总量（联合编号）
    |           要求有效截止轮廓处处非负 -> 匹配所需峰值约3.5060×10^125
    |           单编号最优截止 -> 下一枚曲率约2.2767×10^-8；两枚共同拟合至少需约337760.309的负系数总量
    |           共用非负轮廓 -> 所需最高截止约为普朗克质量的0.00009163倍，两处峰值仍约3.5060×10^125
    |           三枚相邻零点共同拟合 -> 最小负系数总量约为两枚时的8.62119倍
    |           第2、30枚 -> 排除全高度共用非负轮廓精确匹配；两个有理截止可全域逼近
    |           第2、30枚共用轮廓 -> 精确匹配恰需一次翻号；非负且限普朗克则有严格正误差底限
    |           有限精度按需提高 -> 全域逼近最少需3个截止，可全取有理数，最高能标随精度上升
    |           [1]+[4] 真空与重规范动能共用非负轮廓 -> 一圈三支逆耦合最大差始终>3.6166
    |           若轻场也用同一非负截止 -> 1、2、4 TeV至少一项逆超荷读数偏离标准一圈对数超过0.13569
    |           轻场标准跑动、重场局域阈值 -> 三个有符号截止恰可同时拟合引力与三支规范交汇
    |           固定双副本算术权，两个线对独立插值 -> 64,980 种选择在双引力目标下全部违反色支正性，其中 62,833 种在 10^16 GeV 连形式交汇也排除
    |           全部轻重场有限动量共用截止 -> 五个有理截止可在所选10^16 GeV处精确拟合
    |           固定五截止再匹配 Higgs 驻点和曲率 -> 单位界门户使真空读数下降约 1.34×10^-67
    |           重选五权和两门户 -> 在电弱驻点同时给出微小真空项、牛顿项、规范交汇和径向曲率
    |           对称原点五权加入顶夸克 -> 门户可得驻点，最小曲率约0.90457，目标0.258
    |           两个数在质量公式中的角色待由动力学导出
    |
    +-- [2] 原壳三条轻线逐一跳选任意实际零点 -> 同支闭链的量子化泵绕数为零
    |           粗面可用468枚互异零点读出3 -> 同一长面三角化，读数回到0
    |       单边电导增加1/8 -> 实际回路已不交换，三维轻带全域仍有三个独立截面
    |       一般厄米扰动关闭三四带隙所需最小算子范数约0.806817
    |       点点至多改一条边，强度任意 -> 有隙四维背景的第二陈类仍为零
    |       两条边独立调权 + 连续高度 -> 第21、22枚之间的 Weyl 点有第一陈数 +1
    |       再接六层、让同一复跃迁出现三次 -> 包围四维球面的第二陈数 +3
    |       实际编号9、4、16、10 -> 四面体主值总通量2π；仅21和22作顶点读零
    |       一般二分仿射层间模型 -> 要第二陈数3，最少6层；三循环使总数被3整除
    |       [2]+[3] 左、右轻子行列式次数不同 -> 球面至少一处带电轻子质量奇异值为零
    |       改以同一交点能量读取第二个完整原壳 -> 荷六读出四维陈数3，荷一读出4
    |       同两枚任意高编号的壳作矩阵插值 -> 上述四荷陈数同时保住；一个高度必为零
    |       第36枚到第1枚的壳矩阵弦 -> 荷负四作锥，整数半径9时其他四荷各读四维陈数+3
    |       整数距离 + 四个有理钟面位置 -> 荷负四正锥与四组陈数三可仅用代数输入复算
    |       有理四钟连续接回第36、1枚 -> 半径9全程保住四组+3；共用复控制的反荷独立加倍给净零
    |       换第1、2枚并固定同两条边 -> 全部非负电导的三四带隙超过0.0001
    |       任意高处有两端仅隔至多一个不同高度的弦，荷负三作锥时可共用半径62/7
    |       第9、4、16、10枚的五荷四面体 -> 仅荷负三为一，按整代同荷外积计指数二
    |       四维外部规范指标及其与主联络的关系仍待导出
    |
    +-- [2]+[3] 保持站点 -> 无法无损传递整个三维轻空间
    |           沿原壳走一条边 -> 可以无损传递；允许任意三阶相对酉混合
    |           边按弦距共享系数 -> 非辐边用十二次复多项式即可零漏传递三代
    |           24 个系数全实 -> 两目标荷都出现不可消除的条件重泄漏
    |           各用目标荷联络，24 个复系数跨荷共用 -> 合并成功输出的重泄漏至少 0.01501528%
    |           再要求顶点保持三阶轮换 -> 各特征标只剩独立相位
    |           右侧相邻壳的同一生成元 X（按目标校准）
    |             +-- X^-2 与 X：同一三代空间，六质量中心、九个 CKM 概率及带号 J
    |             +-- X^3：牛顿项 1、真空项 10^-122、弱差 0
    |             +-- 冻结 X 至下一壳：六质量全部出窗，此后酉平均无法恢复四项
    |             +-- 全相干、下一步用重新校准且不对易的 Y：在两壳连续精确恢复完整味与荷六三项
    |             +-- 开放：由壳算术选出 X、Y 并在新壳预言这些读数
    |           恢复参考 CKM -> 两支一跳映射的最小最大偏差介于 0.28117247 和 0.28208788
    |
    +-- [3] 与真空共用绕数权的树级质子顶点
    |       十二面钟差类 -> 可在单点相消；两指定点的最佳最大模约 2.4 × 10^-8
    |       三类共同参与 -> 同一混合可在两处精确相消，钟差类必须占 74.5% 以上
    |       固定十四项真空权 -> 双点相消须重分 3.54404% 面概率，跨高度须 8.58179%
    |       任意合格真空与任意逐面概率 -> 实际编号自然计数均方根 >0.0016054
    |       固定十四项权 -> 前32枚中预选8枚恰够；随机读一枚的最优保证均方根为0.01088110
    |       固定十四项权、放开编号 -> 恰需3枚，任意2枚均可同时相消
    |       只给平方读数 -> 前58枚有全正碰撞，前260枚足以恢复全部32项概率
    |       允许平方读数误差 -> 某一概率相差0.03，260项读数最大仅差约2.47×10^-7
    |       容许丢失一项 -> 恰需4枚，给定名单的最坏检出值为0.00198079左右
    |       容许归一化带符号系数 -> 三枚同时消零的最小负系数总量为0.03201775左右
    |       同三枚编号及固定整数检出条件 -> 原参考角共同真空权总变差小于0.00191778时均成立
    |       改变共同真空权 -> 原三枚存在128维全正三零族，均匀面时仍保证读出0.00733334以上
    |       任意合格105圈真空 -> 固定218枚中总有一项绝对值超过0.0001633
    |       对每组共同真空与面概率 -> 绝对值超过0.001的实际编号密度大于0.178318%
    |       按壳面数取权 -> 钟差类只占 12.5%，实际点因子实部大于 0.03223178
    |
    `-- 算术检验 -> 按全谱逆高度平方取样，十二面因子的均方根大于 0.005567917381
                 六项时间固定，零点概率和绕数权可选 -> 七枚实际编号的十二面均方精确为零
                 每个三窗编号必须有正概率 -> 均方处处为正，下确界仍为零

[1]+[2]+[4] 由原壳 529 个三角面建立双钟作用，允许各绕行数取非负权
    +-- 19 圈首次出现驻点      -> 第 295872666901 枚，示例为鞍点
    +-- 21 圈首次严格局部取小  -> 第 226358 枚，系数由这个零点拟合
    +-- 27 圈首次允许合窗的全局最低能量 -> 自由双钟，示例权比 100:13
          实际零点能任意逼近；单枚精确取等、权比来源及选权仍待解
          权比改为 8:1 也通过三窗。仅调这两项的比例，J 仍低于参考的 31.362%。
    |
    `-- 再要求参考 |Vub|² 或带符号的 J（两项中任选一项）
          +-- 30 圈以内：每个候选驻点至少有一个方向向下弯曲
          +-- 31 圈：三项正权首次给出严格局部最低点，两项仍不够
          +-- 36 圈：首次可为全局最低点；三项系数随给定高度解得
          +-- 固定同一权与相位跨所有高度：任意合窗且重现参考味的全局最低点，恰需 105 圈
          |       任何合格共同相位均需末圈份额 >7.2%，32 个原生相位的正谱矩选权均被排除
          |       两个同钟面相位之比 -> 213 个原壳相位字可表示任意权，决定质量的动力学仍开放
          |       直接矩精确实现指定 105 圈真空权 -> 唯一最优字概率比均匀分布移动约 0.334347%
          |       若单字概率随字长不增 -> 末圈最多 6.37104%，达不到 7.2% 必要门槛
          |       从单调分布搬移总概率约 0.003835% 可刚过门槛，见证在合格角段的作用梯度仍非零
          |       公平游走 17 步首次过门槛 -> 即使预先随机选步数，仍被同一竞争角排除
          |       可看整个路径、最迟第 106 步停 -> 所有目标角仍有归一能差 >0.05248 的竞争点
          |       任一合格真空 -> 字指数方差 >831.05，公平停时最坏预算至少 832 步
          |       公平步 + 随位置和时间决定停止 -> 精确制备指定最优字概率恰需至多 4456 步
          |       允许重新选字概率来实现相同十四项权 -> 确定的最晚停止预算恰为 3924 步
          |       选定同一真空后，仍有 100 个连续系数可独立改变
          +-- 若权重随圈数只降不升：精确参考味有 >1/4 的能差；十位码就排除全局真空，九位有反例
          `-- 原 100:13 作用：保三窗并恢复参考味，相对同高度真空至少增加 1.3266175

[2] 对全壳每种非平凡二分计算跨界边权平方之和，最小值恰为站点方差分界
    +-- 原三窗的每枚零点 -> 五荷共同间隙包含 [9,10.19]
    +-- 从第一枚逐一筛 -> 新分界首枚 8236，原分界首枚 8359
    +-- 在每站容许正负荷双态投影 -> 全复投影最小值为零；要求电荷共轭后，8359 的荷二只留两模
    `-- 第 148341 枚 -> 分界 9 时荷六只有两模；站点方差分界时五荷各三模，另两窗也通过

在一组可复算的相位窗内，把第二只钟转半周：
  [2] 仍是五荷各三模，[4] 曲率比仍约 1.00072；[1] 强耦合从 0.11844 升到 0.12121。
  [3] 的单背景 |Vub|² 同时从参考值的 0.3472 倍变为 131 倍。
  把 [1] 的奇数荷分开替换，可追踪强耦合为何上升
    +-- 仅把荷 1 换到半周窗 -> 0.12299
    `-- 仅把荷 3 换到半周窗 -> 0.11678
  两行各自拼接两个窗的质量谱，用于辨认两种荷的作用方向。
  取荷 1、2、3 各自的质量平方和，检验这两行能否来自共同背景
    +-- 任取两种荷 -> 三枚实际零点及一组正权可以精确配平
    `-- 三种荷同时 -> 两行均被排除，即使在全部正零点上任选共同概率

对整个双钟角域，[2]+[4] 共同强迫六面味坐标 |c|>0.9404240。
再加 [1] 的两圈强耦合窗与原偶重模脱耦条件，所有候选都落在 c>0.97561882。
两只钟都须距 0 至多 1/32 圈，钟间角距小于 0.215915 弧度。三窗相对上密度小于 0.0229124%。
允许自由选择全部三窗零点的味概率并精确保持平均 |Vub|² 时，
平均 J 的最大相对亏额（上确界）在 16.56788% 与 16.56886% 之间。
再固定平均 |Vcb|² 比参考高 2×10⁻¹²，亏额的下端约为 4.901%，上端约为 9.915%。

把 [1]+[2]+[4] 当作三个筛选窗口，用 [3] 检验通过的零点
  |
  +-- 单枚：第 8359 枚首次过三窗，沿用先前味校准，|Vub| 低 23.026%。
  |
  +-- 八枚：共用算术权，味侧再乘一次中性壳响应。
  |         同时精确给出前五个算术时间、参考味驻点和平均 |Vub|²。
  |         留出检验：平均 J（夸克的 CP 破坏强度）比参考低 6.0833%。
  |         增至十一枚，保持上述条件，平均 J 的亏额可从 5.8282% 到 7.6012%。
  |         再指定第六项时间和平均 |Vcb|²，十一枚上从 6.1691% 到 6.4132%。
  |         十九枚上的区间为 5.5700% 至 7.0152%。再加四枚高零点，二十三枚上达 5.5700% 至 9.3435%。
  |         同六项给出第七时间的外界，宽度仅 2.140×10⁻¹²。更远的第 1343 项，径向松弛宽度首次过 0.01。
  |         第 100 万项：固定谱权的晚期读数趋零，逐项重选七枚实际零点则仍能超过 0.39155545776。
  |         六项时间把平均中性响应夹在 1.0020816770805 与 1.0020816771057 之间。
  |         单枚零点的算术概率小于 39.1568%，中性响应重标后的味概率小于 39.0755%。
  |         超过 99.915% 的算术权集中在三个高度段，依次约占 23.44%、37.4% 和 39.1%。
  |
  +-- 三条高度带占精确六项时间的算术权与中性味权各超过 99.931%。
  |   尺度误差至多 4%、各时间绝对误差至多 2⁻⁵⁰ 时，两种权仍各有超过 99.916% 在三带。
  |   每条边的对数刚度变化率绝对值至多 1 时，固定权的最大绝对响应导数约 0.00208104。
  |   每边刚度至少乘 1+10⁻⁷ 后，在原支撑上重选仍满足六时间的权，平均中性响应下降超过 1.82×10⁻¹⁰。
  |
  `-- 权重从哪里来？
      +-- 两步开路或三步闭路：相位干涉强度的最大倍率不足，已排除。
      +-- 较长闭路：在 22 个编号上可用至多 63 条边的路径插值。
      |             在全部三窗候选上也有有限闭路解，系数由目标校准。
      +-- 若额外选择最接近逆平方先验的谱权，十一枚给出的平均 J 低 6.83812%。
      +-- 改以单次通过率最大化，十一枚上唯一选回原八枚解，平均 J 低 6.08330%。
      +-- 全谱熵权：连续双钟相位不足，原壳的一条中性辐边加六面味坐标已足以表示。
      `-- 待推导：由同一作用量决定选权原则，再用它预测留出的读数。
```

十九点壳的 529 个三角面给出可复算的味检验。两只钟可自由变分，三窗依次检查五荷各三轻模、两圈强耦合和四层曲率。对任意高度 γ≥10¹²，第一与第二十七圈的相对权 r 在 [0.125,0.140] 时，全局真空必过三窗。所有能够过三窗的 r 都在 (0.124,0.141) 内。在整个必要区间，真空的 |Vub|² 只达参考的 26.909% 至 26.922%，有符号的 J 只达 31.337% 至 31.362%。[权比范围与味读数](replay/Ω复算说明.md#第一圈与第二十七圈的相对权可以改变多少)

要求恢复参考味后，局部最低点的最大绕数门槛从 21 提高到 31。第 20000 枚零点提供一个固定径向刚度，三项权按指定相位解出，零相位的能量仍低 1.97854 以上。对原来的归一 100∶13 作用，精确恢复参考味在全环面上的最小能量代价约为 1.25008749932365，另保留三窗时则落在 (1.3266175,1.32661933) 内。[31 圈与单味读数](replay/Ω复算说明.md#同时精确重现参考-ckm-时局部真空至少需要多少圈) · [作用能隙](replay/Ω复算说明.md#恢复参考夸克混合的最小作用代价)

以同一相位同时固定三窗、参考味和全局最低点，逐高度选权的锐阶为 36。若跨所有正零点的径向刚度固定权和相位，十三个绕行项已能在每个有限高度唯一选出同一目标。加入单位辐边极限的全局能量比较后，四条候选相位段已全部排除至 104 圈；十四个绕行项给出达到 105 圈的见证。105 圈时只有负角差且 −0.01280≤x≤−0.00815 的分支可能成立。在指定见证相位达到这个门槛时，第 104 圈权必须超过 0.6589%，第 105 圈必须超过 6.8674%。全局真空和它的这些读数仍允许 100 个连续系数独立变化。固定高度、只扫第一只钟，100 个作用差恰能辨识全部 105 项权，每项的绝对误差放大至多 11.584 倍。直接用前 100 枚实际零点的完整作用也够，误差放大至多 9.849 倍；另选前 250 枚中的 100 枚可降到 2.49 倍。[百维权集合](replay/ch39-fixed-vacuum-weight-dimension.py)系数仍按参考味标定。对局部真空，只记录六面坐标的九位整数码 505，已经足以保住 31 圈下界，八位码 252 有 30 圈反例。[36 圈全局门槛](replay/ch39-reference-flavor-global-winding.py) · [跨高度固定权](replay/ch39-height-independent-flavor-vacuum.py) · [全相位下界](replay/ch39-common-all-phase-global-order.py) · [有限码](replay/ch39-finite-flavor-local-order.py)

**一个真实零点同时命中能量和味的误差窗。** 第 2,306,888,100,085 枚正零点用自身两钟通过三窗。其 105 圈作用高出同高度自由真空 4.857224×10⁻⁸，|Vub|² 的相对偏差为 +1.328335 ppm，有符号的 J 为 +0.811085 ppm。能量、两项味读数和三窗在同一背景上计算。若同时指定六项算术时间，该枚占总算术权必须低于 0.02536541%，实际零点正权可逼近 0.02534550%。[按编号重建](replay/ch39-fixed-vacuum-numbered-zero.py) · [联合开窗及自然下密度](replay/ch39-joint-zero-vacuum-flavor-density.py)

在同一联合见证上，荷 1 的三轻模与荷 2、−4 的三轻模分别比较。即使给十九个站点各任选一个相位来对齐，均匀输入的轻态落入另一荷重空间的概率仍分别超过 38.321% 与 37.290%。即使进一步允许任意重排十九个站点，两者仍分别超过 31.060% 与 31.097%。[轻空间的十种配对](replay/ch39-joint-zero-light-subspaces.py)

同一联合见证允许两种具有不同质子选择规则的相互作用扩张。给六维轻场顶点也使用原来的 105 圈权，在所考察的定向三角平均族内，Wilson 因子在该枚零点的模至少为 0.0314398418770995。取两支辅助电流正交可以保持重子数模三，取平行方向则产生非零的 QQQL 项。两种扩张有相同的壳真空和树级谱，电流方向仍需从物理相互作用导出。另取一组仍选中同一真空的权，十二面正反等分因子可在该枚自身相位精确为零。[共用新权的树级相消](replay/同一真空的质子因子相消.md) [共同联络与质子算符](replay/ch39-fixed-vacuum-proton-currents.py)

对这枚联合见证可分别检验两项质量标定。固定钟弦分母 d=724，中心偶倍率 k 的允许整数只有 32；固定 k=32，d 的允许整数只有 724。两者同时变化时，d=724.19、k≈32.016797784 仍过三窗。原物理窗对组合 k/d² 很敏感，尚需另一条独立尺度关系。[连续尺度窗口与补偿](replay/ch39-joint-vacuum-scale-window.py)

第 37,179,176,867 枚正零点使用自身高度生成的两只钟，均距此固定真空不到 0.00001 弧度，105 圈归一作用高出同高度最低值约 5.790335×10⁻⁸。第 40,166,104,723 枚的六面味坐标更接近参考，|Vub|² 低约 1.314 ppm，有符号的 J 低约 0.802 ppm。两枚均过三窗，精确取等仍开放。沿用实际零点双钟等分布，另有下密度超过 1.82378×10⁻¹³ 的零点同时达到能差小于 10⁻⁷、|Vub|² 误差小于 2 ppm、J 误差小于 1.2 ppm。同时等角推动两钟时味读数精确保持，作用仍有约 1026.3463t² 的二次能量代价。[有编号零点的两种逼近](replay/ch39-fixed-vacuum-numbered-zero.py)

只记录六面坐标的八位码 252，全局真空仍恰需 36 圈；七位已有 34 圈反例。六个整数就能让每枚正零点高度的自由真空通过三窗并给出八位参考码。令第 1、2、30、32、33、36 圈共分 26 份，依次取 1、1、2、1、15、6 份，|Vub|² 与 J 的残差分别约为 +0.4210% 与 +0.2567%。同样六个绕数改分 6899 份，在全部有限高度可将两项误差分别压到 0.47 ppm 与 0.29 ppm 以下。[八位门槛](replay/ch39-finite-flavor-global-order.py) · [跨高度的整数作用](replay/ch39-small-integer-flavor-action.py)

把选权原则限制为“每多绕一圈，权重只降不升”，则一个由原壳两组整数相位确定的竞争点，能量比任何合窗且恢复参考味的相位都低超过 1/4。这条排除适用于任意有限圈数及可求和的全部阶。它允许局部真空，已有一组跨高度固定的单调权在目标相位上给出严格局部极小。四种直接用有钟面的裸相位相干叠加而生成的自相关权虽能随绕数上升，同样有一个竞争点在全衰减参数域低逾 1/256。将这条排除换算成需要重配的总概率，任一成功权列都离全体单调权超过 13/19200；已构造的 36、105 圈权的最近距离分别为 82.9243% 与 82.7174%。[前缀平均、几何级数尾界和局部见证](replay/ch39-monotone-winding-action.py)

在所有非增归一绕数权中，最少十位二进小数就能排除参考味的全局真空。参考整数码为 1011，同一竞争点对整码仍低逾 1/8。只留九位时，已经有通过三窗且共享参考码 505 的全局真空。有限支撑见证有严格的截断上界 10²⁴ 圈，其最小圈数待定。[单调权的十位门槛与九位反例](replay/ch39-monotone-finite-flavor-code.py)

只保留联合近真空开窗内的作用数据时，精确算术下仍存在 100 枚足以辨识权的实际零点。有两组共同真空权相差 2×10⁻⁹，却在整个开窗、全部有限高度只有不足 1.690×10⁻⁷⁵ 的作用读数差。这给只凭近真空数据反推出作用的精度代价一个明确尺度。[有限阶消去与整窗界](replay/ch39-near-vacuum-weight-resolution.py)

两组半周相差的开相位窗分别包含任意高的实际零点，并给出上述跨四问检验。三窗合取后，负味分支的概率为零，对谱权无附加假设。[两圈交点与相位符号的全域排除](replay/Ω复算说明.md#两圈强耦合筛选如何决定六面味坐标的符号) · [半周试验的假设与区间](replay/Ω复算说明.md#同一只壳钟转半周时四个物理分支的读数) · [曲率对全壳味坐标和负支份额的界](replay/Ω复算说明.md#三代与四层曲率如何限制全壳味相位)

若为三个荷分别选择零点概率以配平上述三个平方和，至少一种奇数荷与荷 2 的总变差距离，在仅转荷 1、仅转荷 3 的拼接中分别超过 6.459%、7.254%。[区间证明与各对的零点编号](replay/Ω复算说明.md#三种荷的质量平方和能否来自同一组零点)

同时固定两个混合概率时，两端各有三枚实际零点的正权见证。第二个概率的偏移沿用十一点约束试验的输入。[全谱上下界与六个开窗](replay/Ω复算说明.md#固定两个平均夸克跃迁概率时的全谱-cp-区间)

允许只在任意指定高度以上重配时，可以让每个高度带的算术质量、味质量和两项夸克跃迁均值全部一致，仍使整体 CP 相对亏额相差超过 0.842824 个百分点。[两组有限支撑谱权的构造](replay/Ω复算说明.md#只重配任意远处的零点时两项逐带跃迁读数能否决定-cp)

最小割模型中，两钟角距的上确界在 0.25625369 至 0.256255 弧度之间。按正零点个数的候选上密度小于 0.012050834%，此界也适用于被其包含的原候选集。[角域、密度与合格开窗](replay/Ω复算说明.md#最小割三窗的角距味坐标与零点密度)

对同一份十零点正权表，仅用算术时间辨识，归一已知时恰需 19 项：任取十八项都有另一张实际零点表与之相容。[十九项的最少性与有限精度](replay/Ω复算说明.md#多少个算术时间能辨识一张实际谱权表)

原分界 9 的三窗上，以逆高度平方为先验并用单位荷三角作用作 Gibbs 重标，满足六项算术时间的实逆温度至多有有限个，且全部位于闭区间 [−12158.64,98714.51] 之外。解集是否为空仍开放。[两侧尾端与有限性](replay/Ω复算说明.md#六项算术时间只容许有限多个三角吉布斯逆温度) 在二十三枚名单上，全部实数 β 一并排除。进一步，即使允许两个高度段独立归一，字典里的两份七点端点谱也各有一对内部赔率至少相差 14.0553 倍或 18.8422 倍。[七点谱的两段赔率](replay/ch39-gibbs-two-band-odds.py) [全谱必要温度与有限名单](replay/Ω复算说明.md#单位荷三角作用的吉布斯选权能否给出六个算术时间)

以逆高度平方为先验，六项时间迫使远尾相对低段的赔率放大超过 4.87×10¹⁴。[逐枚非单调及先验依赖](replay/Ω复算说明.md#六项时间怎样改变高低零点的赔率)

六项算术读数各保留 44 位二进制小数，整数运算就能确定第七项的 35 位整数码为 32071996606。43 位时，同七枚真实零点上已有两种输出码，故 44 位最少。[43 位反例](replay/Ω复算说明.md#第七码输入精度的最小值) · [六个输入码与分式证书](replay/Ω复算说明.md#六个有限输入码对第七码的有理数检验)

两种分界在真实零点前缀上可区分。取球壳最小割时，前 8359 枚中只有 8236、8359 通过三窗。再将站点内部可测量的投影扩为一对正负电荷，分界与轻模数会改变。[前缀排除与第 8236 枚](replay/Ω复算说明.md#最小割分界下的首枚三窗零点) · [双态反例](replay/Ω复算说明.md#正负荷双态的站点投影能量)

第 4,224,080,297,279 枚实际零点通过三窗，按 100∶13 计算的作用只高出同高度自由双钟全局最低值约 2.26473×10⁻⁷。[有编号零点的有限复算](replay/Ω复算说明.md#一枚逼近二十七圈自由真空的实际零点)

同一作用量选出的真空通过三窗后，把同一真空用于原夸克味读出，CP 不变量只有参考的 0.31352152718 倍。三条实际软辐边还严格解除了两个镜像真空的能量简并。[正角支的唯一性与三项味读数](replay/Ω复算说明.md#有限高度的软辐边选定真空的符号及夸克留出读数)

在自由双钟环面上把全局最低能量放进三窗，最大绕行数恰需 27。取第 1、27 圈权比 100∶13，有实际合格零点序列逼近同高度的全局最低能量。该权比仍是选择量。[全环面覆盖与 26 圈的排除](replay/Ω复算说明.md#让双钟全局真空通过三窗至少需要多少圈)

局部稳定要求至少允许 21 圈。第 226358 枚实际零点有正定 Hessian 见证，所用三项系数由该点拟合；同一作用在零相位还有更低能量。[到 20 圈的二阶排除与第 21 圈构造](replay/Ω复算说明.md#最小割三窗内首次严格局部极小所需的三角绕行数)

取所有不超过 18 圈的三角 Wilson 作用，允许任意归一非负权，三窗内的双钟梯度范数仍大于 3.00565。放宽到 19 圈首次能得到驻点，所给真实零点上的这组系数产生鞍点。[绕行次数的界与实际见证](replay/Ω复算说明.md#正系数三角作用最早在哪个绕行数允许三窗驻点)

把全部 529 个三角面的单位荷 Wilson 作用相加，每个合窗背景的双角梯度范数都大于 3.00565。在该模型中，驻点无法产生所需背景。[作用量的排除及扰动力下界](replay/Ω复算说明.md#全部三角形的单位荷作用能否选出最小割三窗背景)

原壳用三个三角形的实读数即可在三窗已知角域上还原双钟。只区分新分界的头两枚 8236、8359，单个面 (1,6,8) 的读数误差不超过 2⁻⁶ 就够。[三面反演与全部 529 面的分辨界](replay/Ω复算说明.md#几个原壳实三角能重建两只钟)

以同三个实三角各 26 位的读数作输入，直接从整个双钟环面反解，首两枚的五荷轻模数、两圈强耦合与曲率窗口也逐项通过。[两枚零点的三项有限输入与物理窗口](replay/Ω复算说明.md#三项有限精度实读数能否独立认证两枚零点的物理窗口)

对新分界前两枚 8236、8359，完整二分代价表需要 47 位二进小数首次区分；仅测最小割需要 48 位。在边权固定的独立联络变分中，所有切割代价对回路相位恒定。[可辨识的边权与相位](replay/Ω复算说明.md#完整二分读数能看见多少联络信息)

新分界仅需原球壳的边权。把最小站点方差选作物理分界是模型假设；由主联络选择该量及导出四维手征仍开放。[第 148341 枚实际零点、全域谱计数与重阈值](replay/Ω复算说明.md#中性站点方差给出的三代分界)

第七项在全体原三窗实际零点上的两个端点，各自的数值不确定度小于 2.389×10⁻¹⁸ 与 6.579×10⁻¹⁸；只取原二十三枚时得到更窄的精确可行区间。[两端的七枚支撑与全谱夹逼](replay/Ω复算说明.md#全部合格零点上的第七项能夹到多少位)

固定六项时间后，每一个后续整数序号都有可复算的上下界。允许任取径向坐标时，同两组四节点概率在每个序号同时达到对应一端。[预报范围与宽度公式](replay/Ω复算说明.md#六项时间能预报多远的下一项读数)

允许为每个给定序号重选满足六时间的谱权时，全部实际候选上的上确界在第 100 万项仍约为 0.39155545812。对每个有限序号，两条显式曲线将此上确界夹到 4.715×10⁻¹² 以内。[六枚固定零点与第七枚可移动零点](replay/Ω复算说明.md#已知六项时间任意晚的一项还能有多大)

中性壳的逐边响应、允许尺度与时间误差的三段浓缩，以及检验所用固定源和原候选支撑的条件见专题。[共同算术钟的三项检验](replay/ch39-共同算术钟的三项检验.md)

三个高度段分别为 3.8×10¹⁰ 至 4.5×10¹⁰、7×10¹⁰ 至 10¹¹、以及 10¹² 以上。这是对所有合格选权的必要条件，按高度计的零点枚数另有上密度界。[全谱三段及味读出占比](replay/Ω复算说明.md#六项算术时间将谱权集中在哪些高度)

仅固定两项味概率，单一味坐标所占概率小于 68.6803%。加入六项算术时间，一枚零点的味概率上界降到 39.0755%。[两项味读数的集中度](replay/Ω复算说明.md#两项味读数允许多大的单点权重) · [算术时间对中性响应的约束](replay/Ω复算说明.md#六项算术时间怎样固定平均中性响应)

上述全谱 CP 上界允许自由选权。下界用两个均含任意高实际零点的开窗构造，加上算术时间或选权作用后须另行求极值。[两钟角距与 CP 亏额的上下界](replay/Ω复算说明.md#自由选择三窗零点时平均-cp-亏额能到多少)

对于半周配对等权输入，单次双钟干涉通过后若平均 |Vub|² 精确，平均 J 至少低约 25.7736%。连续通过两次时，下界降至约 0.24849%。[配对模型与区间证明](replay/Ω复算说明.md#半周配对经双钟干涉读出时的-cp-亏额) · [按零点个数计的三窗上密度](replay/Ω复算说明.md#全体黎曼正零点中三窗候选的比例上界)

十一点例中额外指定的两项分别比参考高 1.360900010×10⁻⁸ 和 2×10⁻¹²。较窄区间的每个内部值也可用全谱有限闭路实现。在近最小尺度的任意合格谱权下，平均 |Vub|² 精确时，平均 J 的相对亏额都超过 3.81702×10⁻¹¹。[十一点的完整可行区间](replay/Ω复算说明.md#十一枚三窗零点能把平均-cp-破坏改变多少) · [全壳概率与 CP 不等式](replay/Ω复算说明.md#平均夸克跃迁概率与-cp-亏额的全壳不等式)

把相对逆平方先验的熵极小作为选权原则，十一枚与全部三窗候选各有唯一解。十一点解的两个留出值和全谱相对熵的上下界均有区间复算。[唯一性和数值](replay/Ω复算说明.md#以逆高度平方为先验的唯一熵极小谱权)

全谱熵解逐枚精确赋权时，任意固定二进小数位的辐边亏额配上连续双钟相位都不足。一条原壳精确辐边能恢复所需高度坐标，且径向差最迟在高度逆十二次幂出现。[辐边反演、有限读数与六阶证书](replay/Ω复算说明.md#一条极点辐边对全谱熵选权的作用)

给定全谱熵乘子，辐边与六面坐标分别取 b+154、b+54 位足以把对数权误差压到 2⁻ᵇ。重新选权的有限高度截断也有理论界；全谱 J 的数值尚待求。[坐标精度与截断误差](replay/Ω复算说明.md#全谱熵权的有限坐标精度与截断高度)

把十一枚做成整数票、再按七个读数接受有限序列，可以从多项计数导出接近 6.83812% 的条件 CP 亏额。每个样本分摊约 50.08072 位的接受信息代价。[有限次数例与概率界](replay/Ω复算说明.md#有限公平位抽样对十一点-cp-亏额的条件选择)

对一次通过或拒绝的物理选择器，全谱最优通过率小于 4.42870×10⁻⁵。有一个最优方案至多在七个高度上部分放行。在允许受控双钟闭路和辅助寄存器时，任何严格低于最优值的正通过率都有有限测量实现，全谱最优端点则超出所有有界步数双钟电路。十一枚名单的端点可以达到，预先固定路径叠加时，最优放行恰需 363 次双钟查询。更一般的查询电路需 243 至 363 次，完整标签辨认已有 2150 次的构造。[全谱对偶、有限闭路和通过率界](replay/Ω复算说明.md#受控闭路与单次谱选择的最优通过率) · [最少查询数的证书](replay/Ω复算说明.md#最优放行在固定路径叠加中恰需三百六十三次查询)

全谱闭路解保证上述五项时间、味驻点和平均跃迁概率。63 条边的上界仅对 22 个编号成立；全谱长度上界的具体数值仍待复算。两种闭路结论都属于所指定模型的书面证明。[闭路构造与适用范围](replay/Ω复算说明.md#同一极点的有限闭路可以实现哪些谱权读数) · [短路径的区间证书](replay/ch39-short-arc-born-weights.py)

<details>
<summary>三窗、尺度、谱权倍率与留出读数的逐项数值</summary>

```text
前三项物理窗口取 [1]+[2]+[4]。第 8359 枚首次同时通过。
沿用另一枚的味校准，这枚零点的 |Vub| 比参考值低 23.026%。

再用这批候选检验算术时间和参考夸克混合能否共用谱权
   +-- 完全共用权重 ........... 前四项可精确，第五项被排除
   `-- 味侧乘一次中性壳响应 ... 七枚实际零点精确给出前五项，第六项有正向偏差
       共同尺度必须超过 2899267716.58，整数 2903616618 已有七枚实际零点解
       加入平均 |Vub|²：八枚在 A=2903600000 精确成立，留出的平均 J 低 6.0833%。
       该尺度及以下必须使用编号至少 106969920543671 的零点；逾 23.893% 的权重在高度 1.5×10¹³ 以上。
       在全部三窗候选上，基础概率必先降后升；对数高度上的任一对数凹处方须作超过 259 倍的相对校正。
       高斯行列式选权：中性核 B≥1/128 时排除任意同号幂乘积；B≥10⁶ 时此排除覆盖任意磁边相位。
       若在相同质量与 B≥A 处正负幂配平，逆平方先验要求总正幂超过 3.20571×10²⁷。
       把第 [4] 问的四层净偏振直接代入高斯权，任意核尺度的三点校正小于 3.857，所需倍率大于 259。
       原边两步开路或三步闭路组成的任意同荷相干叠加，Born 效率倍率小于 3.705×10⁸，所需超过 2.28327×10¹⁴。
       再要求平均 |Vcb|² 也精确，共同尺度必须超过 1.37047×10¹²。
```

</details>

图中的耦合值使用选定的两圈阈值处方，曲率比使用已标定的牛顿项。算术时间是零点谱的一组加权读数。保持参考味行列式驻点且读出效率倍率至多 19 时，前五项精确迫使第六项高出参考值至少 1.32318×10⁻⁸。在允许任意倍率至多 19 的味效率时，偏差下确界约为 1.32318575047×10⁻⁸。把函数固定为原球壳的一次中性响应，锐下确界升至 1.33015563912×10⁻⁸；已有七枚实际零点的偏差比它高 0.0430%。即使六项都允许在各自的二进制小数格内移动，36 位同格仍被排除。[模型内证明与复算](replay/Ω复算说明.md#一次中性壳响应后第六项算术时间的偏差) · [七枚零点的编号与独立复算](replay/Ω复算说明.md#七枚有编号的三窗零点与五项时间) · [固定响应的锐界](replay/Ω复算说明.md#固定真实中性球壳读出时第六项的锐下确界) · [最小尺度上下界与强制使用的编号](replay/Ω复算说明.md#一次中性壳响应与五个算术时间所需的共同尺度)

```text
黎曼零点实际高度  +  十九点贝伦德球壳的两组弧角差
                    |
                    v
          两个相位 -> 同一带荷质量算子
                    |
                    +-- 重模质量谱
                    |   |
                    |   +-- [1] 三力交汇与电弱尺度
                    |   |   给定场表和阈值，两圈反推强耦合约 0.1184
                    |   |   待导出重阈值、Higgs 质量和电弱尺度
                    |   |
                    |   +-- [4] 引力与暗能量
                    |       标定牛顿项后，四层一圈项可接近目标至千分之二内
                    |       待导出协变连续极限、牛顿常数及全部真空能
                    |
                    +-- 各种荷的轻模与投影
                        |
                        +-- [2] 三代与手征
                        |   固定分界 9，前 8192 枚中有 67 枚在五种荷上各留三模
                        |   待导出分界、手征边界和四维相互作用格点理论
                        |
                        +-- [3] 质量、混合与质子
                            两枚零点可分别拟合九个带电费米子质量及夸克混合
                            指定镜像三角加可调实旋转，生成参考夸克混合恰需 28 圈
                            单枚零点也可用两个边界站点，经五次校准脉冲重建夸克混合
                            逐边实动能配固定站点势，同时保两枚轻谱时无法混合三代
                            待导出共同味作用律、轻子混合与质子选择定则

同一批零点 -> 算术枢轴：七枚恰能匹配前三项，加入 8359、95478 后恰能匹配前六项。
全部三模零点 -> 可按项数重选尺度、零点和正权，精确复现任意指定的有限前缀。
    |
    +-- 原尺度 a=1：要精确复现前 40 项，超过 87.818% 的权重必须在三模支撑外。
    +-- 只用三模零点：前 41 项逐项绝对误差至多 2^-176 时，必须有 a>588.4188。
    `-- 预设任意有限尺度上限：终有某个有限前缀无法精确复现。
全部实际零点 -> 给前 41 项各留 2^-176 的绝对误差，两种尺度有不同的谱权要求。
    +-- a <= 588.4188：a 距 1 不到 1.01e-16，超过 87.8256% 的权重须在三模集合外。
    `-- a > 588.4188：前 8192 枚的权重加起来小于 9.07e-25。
五荷的轻、重模一起读 -> 在逐荷固定非负效率模型中，完整算术序列恰要求
                        a=1 且每种荷内轻、重效率相等。不同荷之间的效率仍自由。
[2] 的五荷轻模个数 -> 对标准算术权作非负线性调制时，计数项份额必须小于 7.8e-9。
[2] 三模 + [1] 强耦合 + [4] 四层曲率 -> 三项条件首次同现于第 8359 枚。
    +-- [3] 沿用先前味校准，|Vub| 约 0.002873，比目标低 23.026%。
    |       固定这枚的辐边，连续壳上兼顾参考味和三项物理窗至少需转约 0.0276892 弧度。
    `-- 算术前 41 项：a <= 588.4188 时，三项共同候选最多占 3.8541% 的权重。
全部正零点 -> 费米子行列式选中参考 CKM 的唯一尺度 A≈100339.669316594。
    +-- 同一 A 用于算术枢轴：自由正权在所有实际高度上恰能复现前 18 项。
    +-- [2] 再限为五荷各三轻模：恰能复现前 13 项。
    `-- [2]+[1]+[4] 同时通过三模、强耦合与曲率窗：八枚正权恰能复现前 7 项。
算术时间与 [3] 的味行列式进一步共用每枚零点的概率
    +-- 在参考尺度，六枚正零点可精确满足前四项，并让参考夸克混合成为唯一最大点。
    `-- 在任意尺度，只要保持该驻点，前五项的最大绝对误差必超过 2.53705e-10。
    三窗同时限制每一枚零点：四项共用解要求 A>41312660.31094，五枚实现在 A≈41312675.40982。
    五枚解逐枚平均时，等效 |Vub| 低于参考约 8.0003%。
    A=41312680 时改取七枚，同一组正权也可精确满足参考 |Vub|²；留出的 |Vcb|² 高约 5.69e-13。
    七点解中全部九个夸克概率最大绝对误差 < 9.214e-9，逐背景平均的 CP 奇不变量 J 低 1.4093%。
    同一尺度加入两枚候选，可行权重给出的平均 J 亏损覆盖 1.4093% 至 2.1316%。
    第五个算术时间向下读 22 位，任意尺度、零点和非负权重都是 4040282，参考为 4040283。
    四项时间各允 2^-33、味驻点导数允 2^-38 的误差，仍然分开。
    五项同精度时可同时命中 30 位，31 位全域排除。最大绝对误差下确界约 2.5597450743e-10。
    味侧允许不同效率时，五项精确要求最大/最小的下确界为 18.49684338…。
    十九点中性壳的预解式迹可同时实现五项和味最大点；六项至少三个同类因子，四十一项恰需三十三个。
    两个概率同时精确保持，当且仅当所有概率都在参考六面相位；任意正权若也保四个时间和参考驻点，
    在 A≤19528394760 时均被排除。
    给定任意有限味精度，每个充分大的 A 上都存在七枚三窗零点，保住四项时间和平均 |Vub|²，
    并让每个背景的其余指定味读数都进入容差。所需尺度上界和独立选权律待求。
    +-- 任意尺度：首枚 8359 的权重 < 2.635e-9。逆高度平方权乘随高度不增的效率，全部被排除。
    |   将谱权放宽到逆高度的 s 次幂再乘不增效率，s≥1.00001485 仍被全尺度排除。
    |   十倍高度带内有候选相对首枚的逆平方谱效率须超过 1.95557e8；至多 24 个壳热迹因子做不到。
    `-- 若还要逐枚平均保住两个下型质量矩：任意正权都需 A > 19528394760。
[2] 的轻模给 [3] 提供混合空间。[3] 的重模耦合会改变 [1] 的阈值和 [4] 的真空项。
```

以同一组概率同时计算算术时间与参考味行列式，得到四项的正例和五项的排除。两个读数系统共用的权重仍由校准确定。[共用谱权的推导和复算](replay/Ω复算说明.md#算术时间与参考味行列式共用谱权时的四项分界)

三代、强耦合和四层曲率同时筛选时，四项算术时间与参考味行列式可共用五枚实际零点的权重。可行尺度下确界已夹在相距不到 15.10 的两界之间。[尺度证明、五枚编号与留出的混合检验](replay/Ω复算说明.md#三个物理窗口内共用四项算术时间与味行列式的尺度界)

排查到第 22027 枚，恰有四枚通过三窗。若给首枚非零权重，要同时守住四个算术时间和集体味驻点，其他某枚相对逆平方谱的效率必须超过首枚 72282 倍。[谱权的全尺度限制](replay/Ω复算说明.md#四项共同读数强制首枚三窗零点的谱权) · [同时保持质量矩的尺度下界](replay/Ω复算说明.md#同时精确保留两项下型质量矩所需的尺度)

四个算术读数要求超过 29.045% 的概率落在相差十倍的高度带内。计入该带内全部实际零点，可进一步排除幂指数 s≥1.00001485 且选取效率不随高度增加的全部赋权。[幂律排除及有限窗不等式](replay/Ω复算说明.md#四个算术时间对幂律赋权的全尺度排除)

把逆平方谱的可用权重限制到这个十倍高度带，所需效率倍率升至 1.95557 亿以上。五种荷的球壳热迹有全温度上界，允许质量一次与平方时，至多 24 个因子的正乘积仍不足。[球壳证书与谱权倍率](replay/Ω复算说明.md#指定高度带的谱权增益与十九点壳热迹)

七枚三窗候选在整数尺度 41312680 同时满足四项时间、集体参考混合与单项平均夸克跃迁概率。还可对全部三窗候选使用七峰正有理响应，各峰依目标选定。[谱权、质量矩留出检验与有理响应](replay/Ω复算说明.md#七枚三窗零点同时复现算术时间和夸克跃迁概率)

两个底夸克跃迁概率的特定正线性组合在参考六面相位处有严格全局最小值。该曲率给出任意背景混合的精确限制。[两个 CKM 概率的充要条件](replay/Ω复算说明.md#两个夸克跃迁概率同时保持参考值的条件)

对任何给定有限味精度，在每个充分大的共同尺度上，七枚真实零点足以精确保住四项时间、参考集体味相位和平均 |Vub|²，同时任意逼近其余连续味读数。[有限精度构造与所用等分布](replay/Ω复算说明.md#七枚实际零点对任意给定有限味精度的实现)

在同一七点解上，Jarlskog 不变量的平均保留了 1.4093% 的相对亏损。精确保住平均 |Vub|² 与平均 J 也要求所有有权背景都在参考六面相位。[CP 奇读数与全谱投影交叉核验](replay/Ω复算说明.md#七点解的全部夸克概率与-cp-奇不变量)

在同一有限九点名单上，四项算术时间、三窗与平均 |Vub|² 相同的模型可给出不同的平均 J。提高共同尺度后，任意指定的 0 至 12.276863% 之间的相对亏额均可用至多八枚实际零点精确实现。[九点区间与高尺度构造](replay/Ω复算说明.md#同一批算术与规范条件容许的-cp-范围)

精确满足四项算术时间与参考味驻点时，第五项的全域上下界约为 0.963278306636895970 和 0.963278478925447241。两端都可用实际三窗零点任意逼近。[全域锐界与有限精度证书](replay/Ω复算说明.md#任意共同尺度与正谱权下第五个时间的锐界)

允许五项同时在各自二进格内移动，30 位仍有三窗实际零点解。统一提高到 31 位时，第五项至少差 45.57 个格宽。[最小最大误差与同位数证书](replay/Ω复算说明.md#五项算术时间同时读取的最小最大误差与三十一位分界)

算术与味源共用零点，允许读出效率随背景改变时，五项精确所需的最小倍率约 18.49684。十九点中性壳的一条零模与十八条正模给出足够响应；三零模扇区的同类迹不足。[倍率锐界](replay/Ω复算说明.md#味读出相对算术读出所需的最小效率倍率) · [中性壳构造](replay/Ω复算说明.md#十九点中性壳的预解式迹可补足第五项)

五至四十一项的效率界和中性响应最少幂次均已按项判定。前四十一项精确时至少需要约 1.01349×10⁴² 的效率倍率，同一中性响应的 33 次幂足够。[项数、倍率与幂次](replay/Ω复算说明.md#前四十一项算术时间所需的味读出倍率与中性响应因子数)

书库 M.2.5 已引用冻结的 `harmonic_zeta_collision_limit`，给出调和加权的零点碰撞极限。该 Lean 声明接收 RH 和一致的 Gonek 零点和估计。trureturing 随后冻结了有限 Landau 围道的右竖边估计，这是形式化所需一致估计的一步。把这些估计用于两只壳钟，还需控制同一高度窗口内的双相位命中；各项算术权仍需从作用量导出。[书库更新](https://github.com/the-omega-institute/trureturing-books/pull/1347) · [碰撞极限的冻结证明](https://github.com/the-omega-institute/trureturing/pull/34387) · [Landau 围道右竖边](https://github.com/the-omega-institute/trureturing/pull/34412)

按零点编号穷举到 8359，前 8192 枚恰有 67 枚五荷三模，其中 22 枚通过两圈强耦合窗、2 枚通过千分之二曲率窗、0 枚同时通过。沿用同一场表和牛顿标定，第 8359 枚在已认证的交点分支上最先同时通过三项。将第 11661 枚的味校准移到这里，|Vub| 约 0.00287268，比参考值低约 23.026%。[按编号的完整排查与留出的味读数](replay/Ω复算说明.md#按编号首个同时通过三代两圈强耦合与四层曲率窗口的零点)

对同时通过三个物理窗口的全部实际零点，即使自由重赋权，只要共同逆高度因子至多为 588.4188 并在 2⁻¹⁷⁶ 的逐项误差内复现前 41 项，它们合计就不到总权重的 3.8541%。全部权重若只放在共同候选上，则尺度必须超过 598.6724。依标准逆平方赋权时，将所有更高零点计入上界，该集合的总概率仍小于 0.6682%。[共同物理窗口与算术权证书](replay/Ω复算说明.md#三项物理窗口共同候选在算术谱中的权重)

在第 11661 枚校准的中性味模型内，完整 CKM 模方与下型三个汤川奇异值的平方和，都能单独辨认同一个六面相位。第 8359 枚的质量平方和相对参考低约 7.58×10⁻⁷。若在连续壳上恢复全部参考混合，两钟中转角较大的一个至少要转 0.02504690838 弧度。[质量、混合与单模行列式的辨认条件](replay/Ω复算说明.md#由下型质量平方和或完整夸克混合辨认双钟相位)

固定第 8359 枚的辐边减量，在连续相位环面同时恢复完整参考混合、三代、两圈规范窗和千分之二曲率窗，所需最大单钟转角的下确界在 (0.02768915,0.02768920) 弧度。仅以最近相位恢复味时，曲率比为 1.00440638。[连续角距的上下界与逐点见证](replay/Ω复算说明.md#从第-8359-枚同时达到参考味与原物理窗口的连续壳转角)

用实际正零点组成的归一费米子行列式，恰在一个共同尺度 A≈100339.669316594 上以参考六面相位为唯一最大值。每个有限前缀也有合适尺度，其最小值随前缀严格增大。尺度由校准味张量反推。[全谱唯一性、有限乘积和截断收敛率](replay/Ω复算说明.md#正零点费米子行列式的唯一尺度与有限前缀)

将算术时间核与参考味行列式固定在同一尺度 A≈100339.669316594，允许所有实际正零点和自由正权。十九个实际节点可精确复现前 18 项；要求前 19 项时，至少一个绝对误差超过 6.62×10⁻³⁰。[正权构造与下一项的排除](replay/Ω复算说明.md#由参考味行列式确定尺度时算术时间前缀恰为十八项)

在参考味尺度上，若承载算术时间读数的每枚零点还须有五荷三模，可复现的连续前缀恰为 13 项。十四枚的正权给出下界，两个相邻三模候选之间的空隙把 14 项最大绝对误差推到 6.10×10⁻²⁵ 以上。[三模支撑与算术分离](replay/Ω复算说明.md#参考味尺度与五荷三代共用的算术前缀恰为十三项)

沿用相同参考味尺度，每枚算术支撑还须同时通过三代、强耦合和曲率窗口时，恰能精确复现前 7 项。八枚候选各自承担超过 2.13% 的权重；前 8 项的最大绝对误差必超过 2.43×10⁻¹⁸。[完整物理支撑的正例与分离证明](replay/Ω复算说明.md#参考味尺度与三个物理窗口共用的算术前缀恰为七项)

参考味尺度上的任意实际零点混合要在 10⁻⁷ 的误差内复现两个算术读数，超过 20.006% 的概率必须落在六面相位与参考相差超过十亿分之一的背景。两个独立下型质量矩因此无法同时精确保持。[共同高度带与质量矩分离](replay/Ω复算说明.md#两个算术读数与未分辨背景的下型质量矩)

第 28325 枚的同一壳谱给出五荷各三模，在指定重阈值下反推强耦合约 0.11838。沿用第 11661 枚的味校准，得 |Vub| 约 0.0036693。标定牛顿项后，四层一圈曲率约为目标的 0.99941058 倍。[同谱各项读数](replay/Ω复算说明.md#电弱破缺后的热核配平与希格斯真空能)

允许任意实正交味旋转时，原五枚基点的三角回路最少 42 圈。换用第 28325、48067、58214 枚组成的指定三角，最少 28 圈。后两枚各保留五荷三轻模，按原重谱处方，两圈反推强耦合分别约 0.11844 和 0.11833。两组基点都按参考 CKM 选择实旋转，物理回路的选择律仍开放。[镜像候选的范围、上下界与同谱读数](replay/Ω复算说明.md#镜像候选三角的二十八圈与同谱读数)

用荷一轻谱投影选通味平面时，一个固定站点的所有实强度脉冲都给 J=0。用两条边界射线的端点，第 28325 枚的五次脉冲可重建参考 CKM，同一组强度在第 48067、58214 枚分别给 |Vub| 约 0.003799 和 0.003746。在七枚已核对零点上，即使让首尾各任选十九站且扩大两个目标角的窗口，所需首尾强度的大者仍超过小者的 1.0548 倍。这个下界容许中间有任意 13 平面幺正作用。[构造、取向、跨零点读数与强度下界](replay/Ω复算说明.md#从两个边界站点产生夸克混合与首尾强度下界)

若生成元只沿十九站原有边作用且保持轻重分离，任意非零轻生成元都需要一个重空间作用。在 28325、48067、58214 三枚上，最小重块的 Frobenius 范数是轻块的 0.00673 至 0.02161 倍。混合轻代际还必然耦合不同重质量。第 28325 枚的五次脉冲可以逐一局域实现，重空间总酉矩阵距恒等小于 0.006338。[局域实现与重质量对易子](replay/Ω复算说明.md#原壳边上实现三代旋转所需的重谱作用)

若再要求两个实际零点共用同一个十九维酉矩阵，且都严格保持各自三维轻空间，第 28325 枚分别与第 22027、48067、58214 枚的主角都排除了代际混合。固定第一枚的参考 CKM 并允许任意十六维重作用，在第 48067 枚三个轻态等权输入时，最少约有 6.94×10⁻⁹ 的概率进入该背景重空间。谱依赖的统一作用律仍可在不同背景给出不同矩阵。[跨背景固定作用的下界和上界](replay/Ω复算说明.md#同一站点矩阵跨零点时三代混合必有的轻重跃迁)

对固定的十九维矩阵还有精确计数。在 28325、48067、58214、22027、11661 五枚上同时保持轻重分解，沿原壳边作用的共同生成元只能是单位矩阵的标量倍。任何四枚都留有一个局域的非标量候选。放开距离后，再加入 11934 和 12207，所有共同矩阵恰为坐标轮换的二次多项式，七枚同样是最少可能数。[五枚与七枚的最小性证明](replay/Ω复算说明.md#五枚零点固定原边局域生成元七枚固定全站点交换代数)

让边相位随零点改变，而全部站点势及逐边磁动能系数跨背景共用。在 28325、48067 上均严格保持轻空间时，唯一作用族是 aI+bLₙ，Lₙ 为该背景的原磁拉普拉斯。即使每边再加独立有向电流，五枚背景也强制同一结论。两枚和五枚分别是两类系数唯一性的最小可能数。[协变边动力学的刚性与稳定界](replay/Ω复算说明.md#同一组系数乘实际零点边联络的两枚和五枚判据)

在逐边线性类之外，取 T=(3/4)Lₙ(Lₙ−cI) 与有限有理响应 (I+T¹⁶)⁻¹，只从原边和三个边界站点组合出五次酉作用。固定第 28325 枚校准的有理强度，在七枚上都能把理想混合门的轻块逼近到 10⁻¹¹ 内，三个轻态等权入重的概率均小于 1.70×10⁻³⁰。[同一有限公式与适用的七枚零点](replay/Ω复算说明.md#用有限有理壳响应跨七枚零点实现夸克混合)

在算术枢轴的正谱模型里，原七枚壳候选最多复现前三项连续时间读数。单加第 8359 枚增至四项，单加第 95478 枚增至五项，两枚都加时恰为六项。各集合的上界覆盖所有正权和共同尺度。新增的两枚均满足五荷三轻模，按原重谱、牛顿标定分别反推强耦合约 0.11842、0.11844，四层曲率约为目标的 0.999351、0.997846 倍。[九枚正谱支撑、严格上限与共同物理输入](replay/Ω复算说明.md#九枚实际壳候选与算术枢轴前六项读数)

即使只要求前两项，九枚基点上的谱权也须在至少一对相邻高度上上升超过 14.827%。最大相邻倍率的可行下确界在 (1.14827,1.14828)。将标准逆高度平方权限制到九枚，校准首项后第二项低 0.0000363533。[权重增长的全尺度界](replay/Ω复算说明.md#九枚零点命中前两个算术读数所需的权重上升)

在五种荷、所有温度上，三零模加十六重模的单扇区热迹，随相邻背景上升最多小于 1.148%（质量平方热迹）。任意正混合的十二因子乘积也达不到算术首两项要求的 14.827% 上升。用同一壳给算术枢轴赋权，因而还需能区分这些背景的其他结构。[全温度核验与适用的谱权类](replay/Ω复算说明.md#九枚候选的带荷壳热迹能否给出算术谱权)

允许在十九个站点、五种荷上任意非负混合三轻模的对角读数，也无法同时给出前两项时间目标。改在荷六的极点与最近邻之间读出相干项，等强双站点探针以约 0.99901810 的可见度可同时给出前两项。未参与标定的第三项低于目标 4×10⁻⁷ 至 5×10⁻⁷。[相干辐边的最小支持及留出检验](replay/Ω复算说明.md#同一壳轻谱的相干辐边给出两个算术读数)

若先从荷一的轮换不变纯态无误判别这九枚，再按已知概率给算术读数赋权，两份态已可覆盖全部九个标签，但每个标签的最优共同成功率约 2.37133×10⁻²²。对同一制备和读出要求，成功率至少一半的最小副本数为 19458133657。[最小副本数与共同效率](replay/Ω复算说明.md#从壳轻态无误识别九枚候选的有限副本代价)

沿用原高度单位时，完整正零点谱中的五荷三轻模支撑无法单独复现第一个算术时间读数。前 8192 枚有 67 枚通过分界 9，最早为第 200 枚。通过者在完整逆高度平方谱权中的比例介于 0.093642% 和 0.771815% 之间。即使完全自由重赋权，要复现第一项也须给其他实际零点超过 32.092% 的概率。[全谱尾界、首项排除和尺度下界](replay/Ω复算说明.md#五荷三轻模在完整黎曼算术谱中的权重)

关于任意有限算术前缀有一个模型内结论。给定项数 k、曲率容差和充分大的共同逆高度尺度，能选 k+1 枚同时满足五荷三模、两圈规范窗口与四层曲率容差的实际零点，以正权精确匹配前 k 项。预先给尺度任何有限上限，则存在某个有限前缀无法用三模零点复现。前 41 项即使容许每项绝对误差 2⁻¹⁷⁶，也要求尺度超过 588.4188；若保持原单位，要复现前 40 项，至少 87.818% 的概率须落在三模支撑外。存在性允许重选零点与权重，尺度和权重的动力学仍开放。[两个量词命题、有限矩与缺失零点窗口](replay/Ω复算说明.md#任意有限算术前缀与三模壳的共同尺度)

放开到所有实际零点，上限 588.4188 以内，前 41 项要求的两个高度窗口只有第 1、2 枚能同时命中。它们的权重分别约为 21.66304%、9.79365%，前十二枚的权重均严格为正。高于这道尺度，前 8192 枚的总权重必须小于 9.07×10⁻²⁵。保持上述尺度上限并逐渐提高精度和项数，整个权重分布趋于标准逆高度平方分布。三模集合以外的极限总重介于 99.2281% 和 99.9064%。[尺度、逐点权重与有限前缀恢复证明](replay/Ω复算说明.md#四十一项读数对实际零点尺度与逐点谱权的约束)

若把每枚标准逆高度平方权乘以常数背景加五荷轻模数的任意非负线性组合，再归一，则 41 项算术读数要求计数项在总权重中的份额小于 7.8×10⁻⁹。单靠轻模数赋权的模型因此被排除。对任意权重的大尺度分支，还必有某枚的权重超过较低一枚的 4.7×10¹⁴ 倍。[谱权上升与五荷计数排除的推导、文献和复算](replay/Ω复算说明.md#大尺度要求的权重上升与五荷轻模计数的排除)

把极点与最近边界站点的读出推广到任意二阶半正定探针，在所有零点的标准逆高度平方权上作调制。五种荷分别检验，单独使用固定一荷的该辐边读出都无法承担全部算术权。含常数背景时，荷六的读出份额小于 4.16×10⁻¹³，五种荷中最宽的上界为 4.87×10⁻⁸。[双站点模型、逐荷上界与复算](replay/Ω复算说明.md#同一条壳辐边上完整正探针对全谱算术权的限制)

同时按轻模数和重模数计入各荷时，完整算术序列在这个模型内给出充要条件：尺度为一，每一荷的逐轻模与逐重模效率相等。有限精度下，前 41 项把五个效率差的绝对值之和乘 19、再除以平均总响应，限制在 2.212×10⁻⁷ 以下。各荷之间的总效率由其他读数决定。[效率辨认与全谱归一](replay/Ω复算说明.md#同时读出轻重壳模时算术时间序列对效率的辨认)

保留高于 H 的全部零点，以标准逆平方赋权，再按任意固定正平均壳相位窗取样，H/γ 的极限分布为 [0,1] 上均匀分布。即使使用三代、规范与曲率共同达标的固定窗，优化共同尺度后，前两个算术读数的极限最大误差仍约为 3.71810906×10⁻⁶。目前未给出失配出现的显式高度起点。[尾权分布、最小误差与适用窗口](replay/Ω复算说明.md#标准逆平方尾权与固定壳相位窗口的算术时间极限)

两类质量比检验均取三个轻 Higgs 模和三个部门共同的顶角。在第 22027、28325 枚上，七个轨道取任意非负权重，得到的上型夸克／带电轻子比都小于 3.34，1 TeV 参考窗下端为 84.98147。另一构造以均匀站点项和三种单腿单步输运作任意共同复叠加，上／下型和上型／带电轻子两个比值至少一个低于相应参考下限的 2.363%。[七轨道检验](replay/Ω复算说明.md#七个轮换轨道各取非负权重的局域汤川顶角) · [单边输运检验](replay/Ω复算说明.md#同站点项与一条腿沿球壳边平行输运)

把三条腿的邻边输运组合成八项后，能在单枚零点上拟合完整夸克混合与九个带电费米子质量。对任意成功的系数和轻 Higgs 真空，两个重费米子之间的上型汤川块在两枚上的谱范数分别须超过 16.63、16.68。沿该真空线性加入 Higgs 场，既有重阈值的每色费米子质量四次迹，其二次背景系数必超过 3.45×10³⁴ GeV²。这个条件把第三问的味拟合接回第一、四问的重场和真空配平。[八项输运的见证与全域下界](replay/Ω复算说明.md#三条腿各走一步时的质量混合与重费米子耦合)

每条腿独立混合原场和单步输运后，三个场的一个乘积项给联合质量判据小于 0.267，命中参考输入需要至少 1。两枚各有一个由两个乘积项组成的见证，可同时拟合九个汤川值与四项夸克混合。两枚分别校准，交换系数时两次检验均失败。[最少项数、两个见证及交叉检验](replay/Ω复算说明.md#分别拟合两枚零点所需的最少乘积输运项)

进一步让 11661、11934、22027 共用任意八个复系数，同时允许每枚独立改变 Higgs 真空。三个候选的六个总质量比不能同时达到各自参考下限的 98.7%。[三枚候选的共同系数障碍](replay/Ω复算说明.md#三枚候选共用任意八系数的质量比障碍)

用同一个矩形手征质量映射 B 构造有限有理响应，以 Higgs 背景 h² 决定重模衰减。每条费米子腿使用两次该响应，已校准的轻质量与混合得到保留。在第 22027、28325 枚上，h=v 时新费米子顶角带来的一圈真空增量在整个 M_Z 至 M_P 减法尺度内均小于暗能量参考密度的 2.49×10⁻⁹。该响应是新增作用律，三枚共用轻味系数的障碍仍在。[质量映射构造](replay/Ω复算说明.md#用手征质量映射和-higgs-背景压低重模顶角) · [真空增量与适用范围](replay/Ω复算说明.md#重费米子一圈真空增量与两次有理响应)

同一顶角内若允许一个轻 Higgs 双重态的四个实分量独立作自由高斯涨落，Q=1 TeV 时新增费米子势绝对值达到参考密度的单分量标准差，在两枚上分别约为 1.122 和 1.127 TeV。[涨落模型及数值区间](replay/Ω复算说明.md#轻-higgs-单顶角高斯收缩与暗能量参考值)

另一种精确实现把重子三重性在每个原始重模上平移一单位，可同时保留轻味矩阵、禁止含重费米子的普通汤川顶角与低能单质子衰变。三重性可提升到无局域反常的连续规范模型。十九站点的轻投影所有非对角元均非零，该分级作用于谱空间。[荷、手征边界与几何限制](replay/Ω复算说明.md#用同一重子三重性保护质子并排除含重夸克的汤川顶角)

固定轻重模三分级，并给十九个站点各自独立的超荷生成元，T 共轭与对易要求的最小矩阵李代数为 su(19)⁵⊕u(1)，维数 1801。只允许一个站点独立于公共超荷，维数已为 17。两种不破缺实现都不能保留所拟三维质量核。[站点超荷与分级的有限闭包](replay/Ω复算说明.md#固定轻重三重性与站点规范联络的最小闭包)

允许轻重分级随壳谱搬运，22027 与 28325 的对称平均链在每种荷下恰有六个奇异方向需要补足。五枚零点的投影三角闭路本身只给三个相位。给定任意实味旋转后，仅用这些夸克三角提供复相位，重建参考 CKM 恰需 42 圈。41 圈的四元乘积相角至多 1.115814 弧度，参考值为 1.139034 弧度。[有限输运与 CP 相位](replay/Ω复算说明.md#随壳谱搬运三重性的有限链与夸克-cp-相位)

### 各模型的数值与实验约束

```text
真实黎曼零点高度 + 19 点贝伦德球壳的两组弧角差
                    |
                    v
             两个相位 -> 同一质量算子的带荷谱
                    |
                    +-- [1] 三力、电弱尺度   有条件规范交点；Higgs 质量与真空期望值仍是输入
                    +-- [2] 三代与手征       固定分界和手征边界，五种荷各留三个轻模
                    +-- [3] 质量、混合、质子 校准后跨零点计算夸克混合；禁衰变需要紫外对称
                    |       不标定系数，逐站点单 Higgs 耦合：三个轻模任意混合的粲/顶比 >0.0272，参考约 0.00361
                    |       两枚上要给出上下夸克整体质量比，Higgs 真空在十六个重模中的平方份额须超过 99.858%
                    |       若该真空也是 125.25 GeV Higgs 方向，原壳质量平方的厄米改动须超过 2.015 x 10^28 GeV²
                    |       保留轻 Higgs，在右手夸克上作任意共同单调平滑，整体质量比仍小于 1.557
                    |       折叠若覆盖零 Higgs 场，每侧至少 45 维；顶质量若饱和折叠上限，光滑径向顶角为零
                    |       有理 Cayley 质量律配最少顶色六维，同末态的胶子融合/顶伴随产生率比至少是标准值的 2.91467 倍
                    |       四次有理 Newton 更新可在奇异值至多 4/5 时严格酉，质量误差至多 4^-16，
                    |       导数误差小于 2.03 x 10^-8；两枚实零点的夸克混合均保留
                    `-- [4] 引力、暗能量     四层物质一圈项接近目标；全真空及牛顿归一化待导出

[4] 电弱破缺后的真空配平 -> 增加标量伙伴 -> 色荷改变 [1] 的强耦合跑动
    |
    +-- 在五个轻夸克层分配色荷 -> 3125 种中 20 种恢复目标一圈交点
    |                            -> 全部增加直接 Z 宽度 17.59 至 17.75 MeV
    `-- 五个轻层改用电中性的实色伴随，超荷移到 W 质量层
                                 -> 保留一圈交点，关闭该直接 Z 通道
                                 -> 两方案在相同 Z 点边界下均给 alpha_s(10 GeV) 一圈约 0.152
    两方案的纯色两圈跑动也相同，在 10 GeV 均约 0.146
    CLEO 七个连续截面点，相同接收效率下的 chi²：电中性约 6.05；二十种带电分配最低约 13.54
    允许四层真空谱也带色，零新增树级 Z 分宽的分配恰有六种，CLEO 能区的纯色跑动相同
    移动超荷对高能两圈插入的相对贡献，两枚零点均让反推的 alpha_s(M_Z) 上移约 0.00157
    六种都需 80.38 GeV 带电单态；仅规范产生且寿命超过 1 微秒的分支被 OPAL 排除
    以中微子质量矩阵和同一重壳质量构造衰变顶角：正常排序、首枚无质量时
    -> 电子与 μ 子合占 50% 至 50.025%，寿命小于 4.21 x 10^-19 秒
    -> 按两枚有质量 Majorana 中微子重新配平，需 1006 个实标量、174 个 Dirac
    共同顶层 -> 热迹的一阶、二阶条件固定色六维的 Higgs 顶角
             -> 26 种分配的最低阶胶子融合率为标准值的 5.60 至 5.68 倍
             -> 只调轻门户把胶子振幅压到标准值的 1.10 倍内，新增 Higgs 分宽必超 38.25 MeV
             -> 若轻层新增分宽限为 4.1 MeV，原重壳需至少一个质量对 Higgs 的斜率超过 1.07 x 10^10
             -> 把顶色六维质量固定，另加 12 个中性实标量和 3 个 Dirac 可在整个背景邻域配平顶层
             -> 若同时要求精确抵消 Higgs 四次跑动的费米子项，复制关系的对数斜率仍大于 0.23619
```

两分支都需要用低能强相互作用观测量重新提取耦合。书库与 trureturing 最新合入的短窗计数定理给出了足够高、足够宽的高度区间内实际零点数的下界。从零点个数到指定的双钟相位仍需控制相位分布，从相位到物理场内容仍需选择作用律。[低能检验与近似范围](replay/Ω复算说明.md#轻色标量的-z-宽度与低能强耦合) · [书库 #1340](https://github.com/the-omega-institute/trureturing-books/pull/1340) · [Lean 声明与假设](https://github.com/the-omega-institute/trureturing/pull/34310)

trureturing 随后将短窗计数用于两个相反相位弧，给充分大 T、16π/T≤|t|≤b/log T 的实际零点调和加权相位和以定量抵消界。它约束整个截止谱的平均量。要用在十九点壳上，还需连接这项平均量与单枚零点的两只钟。OmegaMath 的构造性 Init 移植则提供了自然数除法、余数和 gcd 等可复用基础，有限有理证书向内核移植时可直接调用。本研究两项新证书目前由 Arb 区间算术重放。[相位和定理](https://github.com/the-omega-institute/trureturing/pull/34340) · [OmegaMath 基础移植](https://github.com/the-omega-institute/trureturing/pull/34264)

书库 #1343 与形式化库 #34357 将调和加权零点谱的相位抵消推进到相邻时间区间。后者在 RH 与显式一致 Landau 型估计两个前提下，覆盖从 b/log T 到 log T 的绝对时间。该定理控制整段谱的加权和。本图中的离散选路还须决定哪几枚零点组成三角，以及如何设置实味旋转。[书库 #1343](https://github.com/the-omega-institute/trureturing-books/pull/1343) · [trureturing #34357](https://github.com/the-omega-institute/trureturing/pull/34357)

对七点截面采用含质量的一阶末态 QCD 修正并计入共同系统误差。基准尺度下，只要新带电事件的共同相对效率至少为 0.34，两枚零点的二十种带电分配均比电中性方案偏离数据更多。各分配的真实探测效率与强子化仍待确定。[CLEO 比较与适用条件](replay/Ω复算说明.md#cleo-七点连续强子截面对两种轻色谱的检验)

六种分类固定逐质量最少补场数与弱单态等假设。两圈插入比较固定两方案共同重阈值，给出一圈交点的相对导数。高能绝对两圈交点仍依赖重矢量动力学。[分类假设、两圈矩阵差与积分](replay/Ω复算说明.md#不产生直接-z-分宽的补场分类与高能交点位移)

在 LEP2 的 206.6 GeV，六种分配共用的带电单态给规范产生 Born 截面 0.15946 pb。OPAL 对相同量子数的长寿命标量给 98.0 GeV 质量下限。若通过反对称双轻子顶角缩短寿命，纯轻子衰变给 B_e+B_μ≥1/2。[寿命条件与短寿命信号](replay/Ω复算说明.md#六种电中性轻色方案共用的-lep2-带电粒子检验)

候选反对称顶角将味问题与四层真空在同一个重质量上关联。中微子矩阵及该顶角的构造是新增输入，完整的短寿命数据检验仍开放。[中微子、带电标量和真空重算](replay/Ω复算说明.md#用中微子质量关联带电标量衰变与四层真空)

共同顶层的胶子检验假定其他重壳质量在 Higgs 方向固定、没有额外局域 hGG 项。分宽界覆盖任意轻标量顶角，使用的是在壳一圈胶子振幅和树级成对产生宽度。[胶子振幅、分宽下界与 ATLAS](replay/Ω复算说明.md#顶层热迹配平与希格斯胶子振幅)

### 各分支的推导与缺口

按同站点、同强度的局域汤川耦合，任意三个站点都无法给出上下型质量乘积比。加入第四个站点可拟合乘积，但在完整十九站点空间中，命中整体范数比也要求真空几乎全在重模上。[任意支持、轻模质量比与重模所需份额](replay/Ω复算说明.md#用局域单-higgs-桥直接检验三代质量层级)

对三代空间中的严格酉折叠，D 次有理式在 2D+1 个有理背景同时保持酉并给出同一非零线性汤川块会导致多项式次数矛盾。一个矩形 Cayley 构造给出可复算的非线性质量与 Higgs 顶角关系。[折叠维数、有限点障碍及构造](replay/Ω复算说明.md#跨-higgs-背景的严格折叠与有限有理检验)

```text
共同目标  从同一极小圆弧主联络，无事后拟合地推出四组物理量
|
+-- 算术与几何输入  RH 给出临界线，计算取实际正零点的高度
|   +-- 一枚零点的高度乘上十九点贝伦德球壳的两组弧角差，给出两道钟相位
|   |   两步质量算子的带荷谱供下面的三代、规范、味与引力计算共用
|   `-- 多枚零点的调和加权相位和另有 Lean 冻结界
|       从这种平均量推出单个球壳的质量或耦合，仍缺比较定理
|
+-- 1  三力交汇、希格斯质量和电弱尺度
|   +-- 在给定重场、二进质量单位和尖阈值后，11431 给出两圈交点
|   `-- 待解  从原配分函数定阈值，并同时算出希格斯质量和电弱尺度
|
+-- 2  恰好三代、正确手征
|   +-- 用两步质量算子检查 1238 枚零点，11 枚各自存在一个分界，能让五种荷各留下三个低模
|   |   将分界统一固定为 9 后还剩 10 枚。选定单侧伴侣边界可得到手征零模
|   `-- 待解  由主联络选出该边界，并完成相互作用的四维格点构造
|
+-- 1 + 2  同一算子能同时给出三代和交点吗？
|   +-- 任意双钟相位、各荷十六对重费米子，共用任意单调质量函数都无法一圈交汇
|   |   尖阈值与有限动量减法均成立，含十九或十六重 Higgs 两种计数
|   +-- 11661 保留三个手征零模，中心偶重场质量乘 8 后两种处方各有交点；
|       十九重 Higgs 的交点约为 5.75 和 5.52 x 10^13 GeV，质量单位分别拟合
|       偶重场即使各自任意加重，能交汇仍要求共同单位低于 2 x 10^13 GeV
|       至少一项偶重质量要提高超过 sqrt(8) 倍，单次极点菱形的长度比不足
|   +-- 两圈  11661 在偶模倍率 23 时，两种重标量计数各有尖阈值交点
|   |         十九重标量给约 2.86 x 10^14 GeV，十六重标量给约 3.66 x 10^14 GeV
|   `-- 固定质量单位 M̄_P/d²，分别试两种钟弦平方长 d 与两种标量计数
|             d=724、十六重标量的两圈分支在十枚中命中 11661、11934
|             11661 给 0.11838；双钟等分布保证有正下密度的更高零点也能命中
|             两个交点的十四个重双重态由规范场再生 Higgs 门户，单独双对数项
|             对轻 Higgs 二次系数的贡献约 +3.63 x 10^24 GeV²；交点以下已开启
|             物质的纯电弱规范两圈有限项合计约 +1.05 x 10^26 GeV²
|             同尺度同常数门户不能兼顾两枚；用质量平方多项式作门户，非负系数
|             的最低次数为四，可拟合两枚的有限质量阈值。窗外首枚 12207 仍给
|             强耦合 0.11837；与 11661 同时抵消时，任意次数的非负系数都被排除
|             允许负的一次系数则有处处为正的二次门户，恰能拟合三枚
|
+-- 3  粒子质量、代际混合和质子选择定则
|   +-- 十一枚候选的五种荷各有三个不同轮换特征标；仅一个特征标的 Higgs 取真空值时，
|   |   保持该对称的有效作用只能给置换型夸克混合。两个特征标已有 CP 破坏例子
|   +-- 新增一个 125.25 GeV 弱双重态、只计其规范耦合后，三枚候选两圈强耦合均超过 0.1251
|   +-- 选电弱单态携带轮换荷，用同时含两只钟的六个短三角形定其相位；
|   |   在 11661 标定的实味系数用于 11934、12207，给出的 |Vub| 分别为 0.00194、0.00401
|   +-- 指定的局部味模型有可检验的质量比上界，紫外保留重子数模三可禁 QQQL
|   `-- 待解  同一折叠算子推出质量、混合和紫外选择定则
|
`-- 4  引力与暗能量
    +-- 给定 Regge 作用后，长波二次理论给出两种自旋 2 螺旋度
    +-- 用三代规范交点的完整重谱作最小一圈诱导引力，十六重标量、中心偶倍率 32 时，
    |   任意双钟相位与固有时截止都有 ΛG > 0.0118（G>0），正牛顿倒数不足观测的 6.69 ppm
    +-- 三枚候选仅增添最小耦合实单态并标定牛顿常数，得到 10^-122 所需最少 311 份；
    |   等质量可拟合，平方质量与截止平方的比从零曲率到目标须移动约 1.20 x 10^-122
    +-- 截止固定在普朗克或约化普朗克质量时，任意个最小耦合实单态都无法兼顾两项；
    |   截止取 M_P/2 或 M_P/sqrt(2) 时，最少数分别是 436、77666
    +-- 三枚共用截止时，至少两个隐单态须沿相反方向改变质量。取 Q=3M_P/7，
    |   311 个中有 309 个可以共用质量 Q/32，余下两个逐枚匹配即足够
    |   匹配后固定各质量再改变截止，牛顿与曲率两个无量纲读数无法同时驻定
    |   对任意这样匹配的隐谱，截止相对上调 7.2 x 10^-117 以前曲率已转负；
    |   上述 311 单态实例首次过零只需相对上调约 4.22 x 10^-120
    +-- 另允许规范单态 Dirac 场，逐质量配平使各截止的真空项都为零，牛顿项仍可标定
    |   四层差分给正真空能。在三个规范候选的重谱中取轻质量 v²/M，四偏振时
    |   最接近 10^-122 的结果来自 11934，约为目标的 0.991359 倍
    +-- 固定四偏振与荷二第十六个质量后，极限双钟相位段跨过曲率目标；
    |   每个正容差均有正下密度的实际零点同时保留三代、两圈强耦合窗口与所需曲率
    +-- 固定两钟的比值，六个三角形保持在 11661 标定的味矩阵，沿同转方向曲率跨过目标
    |   实际第 28325 枚同时给 α_s 约 0.11838、曲率目标的 0.99941058 倍、|Vub| 约 0.0036693
    +-- 上述曲率只计四层一圈项。电弱破缺后逐层重配需 1002 个实标量和 173 个 Dirac；
    |   若对称点势能取零，Higgs 树势再给 −1.345 x 10^-67，仅复制四层作补偿要求引力截止低于 4.18 eV
    +-- 令两个树级真空等深，最小的纯双重态势预言 Higgs 三次接触耦合为标准值的三倍；
    |   一个实单态的可重整化势也可实现等深，在给定微扰范围内额外标量不超过 8.602 TeV
    +-- 若各截止的势值、Higgs 斜率与曲率均抵消，轻费米子层的标量伙伴产生宽度有下界；
    |   按两组底质量输入，纯双重态算例分别给至少 19.53 和 3.71 keV
    +-- 用可重整化中性门户复制带电费米子的质量时，在 1 TeV 匹配点，门户平方迹相对费米子
    |   四次矩的对数斜率大于 0.236，任何有界的纯隐四次势都不能保持这条一圈匹配关系
    +-- 限弱单态、最小绝对超荷与最少分量时，顶层须用复六维色表示才可能消去局部跑动失配；
    |   一组正四次势能做到一点相切，单独加入该色六维后两枚的两圈交点反推 α_s 约 0.0819
    +-- 枚举其余五个夸克层的 3125 种色分配，仅一种组成、二十种带标签分配在
    |   10^13 至 10^17 GeV 内恢复一圈目标；两枚都在约 8.02 x 10^15 GeV 交汇，以下已有十二个中性重层
    `-- 待解  从主联络推出引力作用、牛顿常数和宇宙学常数
```

本轮交叉检验使用正零点 10855 至 12092，强耦合区间 [0.117,0.119]，能窗为 10¹³ 至 10¹⁷ GeV，要求所有新质量高于 Z 玻色子质量。最宽分界来自 11661，约为 (7.495715,10.599350)。[区间证书与轻重场计数](replay/Ω复算说明.md#同一两步质量谱的三代分界与规范交点)

允许任意共同单调重质量后，全相位的三支逆耦合极差在十九重 Higgs 下仍大于 0.7048（尖阈值）和 0.2426（有限减法）。11661 的中心奇偶分档给出一个兼容实例。两种处方所需质量单位相差超过一倍，分档倍率与手征边界仍为额外选择。[全相位排除与中心分档实例](replay/Ω复算说明.md#全相位下的共同单调质量障碍与弱中心分档)

上游的两项进展给算术侧增加了约束。真实零点的调和权重配对矩满足最终界 P₄/P₂² ≤ 4096 log T；在指定倒高度环带，归一相位和的模有显式偏离 1 的下界。两者沿用上游局部 RH 接口。应用到球壳还需证明该加权相位和控制具体的质量或耦合可观测量。[书库 #1338](https://github.com/the-omega-institute/trureturing-books/pull/1338) · [trureturing #34283](https://github.com/the-omega-institute/trureturing/pull/34283)

**原书列出四项开放问题。四项都有可定位的子结果，按原书要求从同一主联络、无事后拟合地完整推出的有 0 项。** 当前算得最深入的是第一项中的三支规范耦合阈值。图中“已算”指能在所列假设下重算的结论，“待解”指该结论与原题之间的缺口。[原书四问及其前提](https://github.com/the-omega-institute/trureturing-books/blob/e33dd73f5629185880dcaddedbee0b9573fafc5f/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)

```text
第 39 章  同一个极小圆弧主联络能推出哪些可测量的量？
|
+-- 1. 三种规范力在哪里交汇？希格斯质量和电弱尺度是多少？
|   +-- 已算  零点高度 + 十九点贝伦德壳 -> 质量谱 -> 阈值 -> 条件交点
|   |         校准一个公共刚度，一圈交点约为 6.36 x 10^15 GeV
|   +-- 已算  部分两圈交点；带荷矢量对加重超荷矢量有 60 种非零通道/复根
|   +-- 障碍  发射重弱或重色矢量时有 8 条在壳级联，零宽度积分发散
|   +-- 排除  原生十二生成元配共用的十九点高模阈值，三支一圈极差 > 2.936
|   +-- 反例  原生群的正面权可匹配任意预定有限阶的微小圆弧展开，两面合并后刚度比仍有分歧
|   |         四维格上三十三阶相同的三个例子，荷六 Wilson 矩形期望落在不相交区间
|   |         在该十八频族中，固定局部展开后，一个非盲零点相位上的独立面权值即可反解
|   +-- 排除  用十九点壳的一代有限行列式生成面权时，11431 的弱刚度低于色刚度，
|   |         超荷刚度高于弱刚度的六十倍。任意共同正谱移都保留这两个严格方向
|   +-- 已算  十九模共用正步数混合面权时，11431 精确满足两条裸迹比当且仅当步数至多二
|   +-- 已算  三模秩面权在四维格上积分一条共享边，单位强度时超荷/弱约 60.3223，
|   |         色/弱约 0.993112；按此边界配最小一圈跑动，强耦合落在 (0.07194, 0.07195)
|   +-- 已算  完整十九模两步输运的同一共享边积分，11431 给强耦合约 0.0707895；
|   |         相位全平坦给 0.0708250，差值已超出积分误差
|   +-- 排除  完整壳的纯一步和纯两步面权在任意物质边相位下，单边匹配的一圈强耦合
|   |         分别低于 0.07105 和 0.07464，适用于当前时钟处方的全部正零点
|   +-- 排除  零、一、两步的所有非负混合也有 α_s(M_Z)<0.076；同时覆盖任意内部
|   |         边相位和一组电弱输入区间。达到 0.1180 尚差超过 4.6833 个强逆耦合单位
|   +-- 排除  配回十六层同标尺重 Dirac 对后，11431 的尖阈值一圈强耦合 <0.07627；
|   |         任意物质边相位及规定的共同平滑暴露下也有 <0.09284
|   +-- 已算  11431 的两步面权允许任意正重层提升时，首次三支交汇需 μ/M_*≈9.660，
|   |         原角弦比约 8.535；选 μ/M_*=10，拟合共同弱单态提升后可在约 5.98 x 10^14 GeV 交汇
|   |         临界提升可由相连四站点正项实现；其精确保留三低模的系数需要外部输运信息
|   |         11431 和 11435 在 925 组四点上内部输运相同而轻态方向不同；
|   |         储存两份低模系数后，另十六组的三角和乐足以切换到相应的重层提升
|   +-- 已算  高模按弱中心奇偶取两种互逆刚度，固定任意物质边相位后可拟合唯一交点
|   |         第 11431 枚给 5.991 x 10^13 GeV；平坦连接重拟合给 6.049 x 10^13 GeV
|   +-- 已算  本原极点的最小分母正方向给刚度比 8；外给轻层时强耦合读数为 0.117935
|   +-- 排除  同图三射线手征边界配单位一阶质量块，任意物质相位均要求强耦合 < 0.08201
|   +-- 比较  加入重子数模三的反常抵消场和两个等质量弱三重态，一圈交点为 1.237 x 10^13 GeV
|   +-- 已算  十九点单位壳的 171 对端口分成 15 种热矩；加倍一条内部边可使前八阶读数相同，
|   |         直流电阻却已改变，第九阶才区分
|   +-- 已算  十九点磁壳的一步边强度与两个端口的两步干涉，可恢复全部正边权与两只零点钟
|   +-- 已算  11431 上，所有物种共用两档质量可在 6.14424 x 10^14 GeV 交汇；
|   |         取 7.70 硬分界，1238 枚中恰有 17 枚给出同一组重层和同一交点
|   +-- 可区分  荷二、荷一十八层平方质量和比在两档交点约 1.125，在奇偶刚度交点约 8.058；
|   |           原生壳任意共用非负非减质量函数都给比值至多 3，且能达到
|   +-- 已算  给重费米子配共轭场后逐档抵消反常；相同尖阈值下，一圈交点为 2.4085 x 10^15 GeV，
|   |         两圈规范与一圈第三代 Yukawa 交点在 (1.38,1.54) x 10^15 GeV
|   +-- 已算  在同一矢量状交点轨迹上，取给定低能 Higgs 与 Yukawa 的最小匹配，
|   |         λ(μ) 落在 (−0.061,−0.056)，二次质量参数与匹配尺度平方之比约 4 x 10^-27
|   +-- 已证  11431 的十八重层若共用单调质量，尖阈值交汇最小对数斜率为 106.75467
|   +-- 已算  用中性高模均值定心的两步输运产生完整带荷重塔，六个阈值下逐段两圈交点
|   |         为 (7.64,7.71) x 10^14 GeV；绝对质量单位仍取自匹配
|   +-- 排除  两步质量的单位或最重粒子固定在约化普朗克质量，任意两钟相位下一圈都不能交汇；
|   |         最重粒子标定时，尖阈值与有限动量减法的三线极差分别大于 2.037 与 3.334
|   +-- 已算  要求单步传递为正收缩，任意相位的最小整数分母为 31，原生双钟族为 23；
|   |         两种范围最小二进分母均为 32。每步除以 32 后取普朗克单位，11431 的尖阈值两圈
|   |         强耦合为 (0.1188844,0.1189006)，直接按有限动量一圈定义匹配给 0.1532183
|   `-- 待解  由原配分函数定刚度与阈值，并同时推出希格斯自耦合和 v/M_P
|
+-- 2. 为什么轻费米子恰有三代，而且只保留所需的手征？
|   +-- 已算  五步格点算子的自由轻锥与谱隙；调节器质量可以改变锥数
|   +-- 有限盒  固定十三格原轴的两个零温首名中，希格斯和费米子最低波矢均成同一对，费米子均有正隙
|   +-- 限制  正权磁拉普拉斯若提供荷一零模，所有整数荷的平行输运均可化为平坦
|   +-- 已算  每类表示在三条最小分母射线的首站缺一侧伴侣，精确留下三个同手征内部零模
|   +-- 已算  五种荷在共同截断 9 下各有三个正低模，循环特征标各一份；
|   |         截断后只按秩给出普适迹比，加入任何正步数的非零权重都会偏离
|   +-- 已算  整张双钟环面（含全部正零点）上第三值 <8.685、第四值 >9.6，
|   |         三个循环特征标各占一模。六次固定有理复合可将两带平方质量提升误差压至 1.26 x 10^-47
|   +-- 已算  唯一三站点覆盖相位边；双钟低模三条线的第一陈数分别为零
|   +-- 已算  另取壳矩阵作四维 Wilson 质量、外部规范输运共用时，小曲率下
|   |         十九点壳的重叠指数恰为单份指数的三倍，重层指数均为零
|   +-- 已构造  零超荷磁通的小曲率电弱背景有三代 Weyl 测度，纯超荷可含非零磁通；
|   |           四维各格独立选择 11431 或 133931 也保有测度与三倍指数
|   +-- 已算  空间两钟可沿不同空间轴各绕一周；限制相邻变化后，四维核全程隙 >0.008
|   +-- 已分类  五荷与全部零点共用一个截断，非平凡模数恰为 1、3、7、15；
|   |           最宽隙给 1，要求三个轮换字符等重仍可给 3 或 15
|   +-- 已算  每组三个时钟边外端可独立读出三轻态，逆放大 <4；三射线内站会漏态
|   `-- 待解  由圆弧几何唯一选出三代，并完成相互作用四维格点上的构造
|
+-- 3. 各代粒子的质量与混合从何而来？质子会不会衰变？
|   +-- 有限盒  自由右手单态常数模投向最低双重态的单位汤川顶角：前九枚实际编号非零，第十枚严格为零
|   |         在完整第一非零空间动量壳，第十枚实际背景仍为零，平滑中点约 0.237274（全壳总平方强度）
|   +-- 已算  指定壳端口和味参数可重现一组夸克读数
|   +-- 已算  壳的三重轮换能使指定电流的树级交换为零
|   +-- 限制  三射线边界与保持三重轮换的 Yukawa 相互作用只给置换型夸克混合
|   +-- 已算  三低模夸克共用局部 Higgs 时，前九个 Higgs 模式给顶底比 <4.104，
|   |         第十个起可消去下型；完整十九模匹配绝对顶底值仍须共同局部系数 >26.869
|   |         站点共用凸密度势时，完整十九模的真空顶底比也小于 1.796
|   +-- 排除  只在一个时钟边外端轨道放共同模长的汤川项，所有零点的顶底比 <4
|   +-- 已分类  11431 上共同 Higgs 剖面要达到 1 TeV 顶底比至少用八站，恰有六组；
|   |           六组都强制粲顶比 >0.559；九站仍有 >0.208，十站仍有 >0.01，另有十二站精确匹配顶、底、粲三项，最小支撑为十一或十二
|   +-- 已构造  11431 任取十四站可拟定顶、底质量与粲顶、奇底比；任取十八站可拟定两张完整矩阵
|   +-- 排除  11431 上任意只依赖各站密度的势，其任一局部真空均有顶底比 <2.690；
|   |         达到实测层级的剖面均有负曲率相位方向；动能改为正扩散步数混合仍有顶底比 <3.923
|   +-- 排除  10855 至 12092 的全部 1238 枚零点，荷三动能加任意密度势的非零局部真空均有顶底比 <30
|   |         1231 枚各用一份局部证书，另外七枚覆盖了剖面两个复读数的全部相对振幅和相位
|   +-- 对照  11431 的十八条树边保留原强度，其余 117 条乘千分之一；只改 Higgs 可调到顶底比 60.80
|   |         各荷共用此边权并以 1/5 截断时仍有三个轻模，任意密度势的非零局部真空顶底比 <3
|   +-- 已算  两档共同边权在全部正零点仍有三低模；若所有回路的相位都为 ±1，上下型质量逐项相等
|   |         11431 两档边权下任意剖面拟合绝对顶、底值，都需裸耦合乘最大站点振幅 >209.92
|   +-- 排除  同一质量层级要满足可微密度势的驻态方程，至少十六站非零，否则空站有严格残差
|   +-- 已算  任意复站点系数可生成两张夸克矩阵；共用系数拟合 1 TeV 顶底层级须跨 172.61 度
|   +-- 已算  九十度酉折叠压缩出三代带电质量时，两侧各至少 42 维；配齐左弱双重态为 48 维
|   +-- 已算  三边界的 QQQL 接触项若对全部轻子消失，两种夸克态重叠至多 0.706762
|   +-- 已算  同一矢量状两档谱的重整化作用保留重子数模三，三轻家族和各重 Dirac 对通过
|   |         指标检验；普朗克尺度 QQQL 的禁戒仍取决于紫外是否保留该对称
|   `-- 待解  同一折叠算子推出夸克和轻子谱、混合及中微子质量，
|             并判定普朗克尺度的重子数破坏系数 c6 是否全阶为零
|
`-- 4. 离散圆弧怎样产生引力？暗能量为何这么小？
    +-- 已算  指定欧氏 Regge 作用后，算出平直胞上的长波二次型与规范零方向
    +-- 已算  一个横向交叉偏振的双步时间传递为正，长波有正留数无质量极点；
    |         在指定时间动量切片，八片周期格的单步半片反射二次型可为 −5/3
    +-- 已算  指定 Regge 作用的全方向长波守恒源核；洛伦兹连续主项有两个正留数螺旋度 ±2
    |         在给定作用与单位源归一下，静态核为 10/|p|²
    +-- 排除  将原式延至四维三角铰链，非零非负有理负载无法使当前平直胞成为驻点；
    |         负载在平直处按面积响应的 r 倍变化时，二次引力系数乘 2r−1
    +-- 已构造  四次实代数振幅的二值铰链能精确达到平直驻点，全实数域的有限 Born 振幅无法达到；
    |           令占据概率随面积变化，独立负载涨落在度量块从四阶起出现
    +-- 已算  四份相同二态的有理投影可精确选出上述占据概率，三份以下无法做到；
    |         在连通面图上用面积平方作有理比较，可逐面选出随几何变化的面积权
    +-- 已算  有限全实振幅电路接入零点双钟，精确平衡该形状力的编号密度为零；
    |         724 钟的一次干涉读数在 1238 枚中最接近平衡的是 11366
    +-- 限制  面积概率配固定标记数时，二次传播子匹配，但带整体放缩腿的三阶顶点差一倍；
    |         匹配该顶点要求平均标记数随面积增长，归一角亏和在平直体积变化上恒为一
    +-- 已构造  有限随机标记可匹配任意指定数量的整体膨胀腿；每胞 2、4、6 名候选
    |           分别匹配 1、3、5 个软腿，下一阶的尺度导数仍可区分
    +-- 已构造  指定面积单位后，三份相同输入的计数变分在整个有限面积窗精确给出面积占据；
    |           要求最低代价与几何无关时，四份足够且最少，裸牛顿系数由该面积单位决定
    +-- 对照  三体计数哈密顿量在有限槽位的基态占据呈台阶，先取几何导数则二阶项趋于 −R″；
    |         相邻整数档的有理混合在千槽位给出同一形变的 0.99920 倍 Regge 响应
    +-- 已构造  整面计入整数负载时，略调两类边长可得对每条边都驻定的弯曲胞；
    |           在这族形状上，平均标量曲率严格为负，最接近平直的一支按 125/N⁴ 衰减
    +-- 排除  若同时计入三体制备能量，存在保体积的形变使这些近平直驻点失效；
    |         任意只依赖四体积的作用在这条形变上均无法抵消制备力
    +-- 已证  三体制备配线性体积项，两个正整数面负载的任一开台阶驻点都是鞍点
    +-- 已算  724 弦钟配四读计数与单位强度，1238 枚零点中可同时满足整数基态和几何驻点的最大
    |         槽位数恰为 5432，由 11366 实现；11431 在所有槽位数均无法按此配比产生非退化几何
    +-- 已算  11366 的 5432 槽驻点在单位强度有严格几何下降方向；强度 927 稳定全部边长，
    |         任何严格选出这两个整数的四读强度都使长波边长响应有界
    +-- 已算  沿零点可实现的 Pell 支，固定占据的交叉偏振在 N|动量|² 远大于一时恢复长波响应
    +-- 已构造  逐面增减一个整数的有限概率链给出完整角亏相位和；极限实作用首项为 Regge，
    |           度量虚部修正从四阶动量起出现，5432 槽的一项实几何 Hessian 为 Regge 的 1.00013 倍
    +-- 已构造  下降时要求两个子槽标签不同，5432 槽有惟一正尺度使平直几何精确驻定；
    |           一个交叉偏振在有限槽位已经无质量，实部形状与尺度仍有一个下降方向
    +-- 排除  上一单面偶数计数在极长波的第二种偏振没有同一零锥
    +-- 已构造  两相邻面的有理标记概率在互补平直尺度精确恢复 Regge 实 Hessian 与两种长波螺旋度；
    |           由 724 弦钟选择伙伴，11366 与 11431 的一项三阶边长响应相差 −0.00550955
    +-- 排除  一次面积更新的两个三阶规范检验分别要求伙伴概率 0.44029、0.76234，互不相容
    +-- 已构造  两次面积更新使三阶二导数顶点回到 Regge；三标记可将实际零点差放入角亏三次项，
    |           任一纯规范腿使该差为零，11366 与 11431 在同一形状变分上仍差 +0.00490155
    +-- 已算  25 个局部角亏可同时恢复 20 个曲率与 5 个非度量分量；两个共线引力波检验排除
    |         非零的逐面角亏立方系数。跨面三标记能实现曲率算子立方迹的洛伦兹标量主项
    +-- 已构造  任意两个完整胞的概率相同时，三胞标记仍可改变曲率立方耦合；
    |           三位全一概率在 1238 枚零点中全部可区分，最小间隔约 4.48 x 10^-13
    +-- 排除  用三代规范交汇谱作最小一圈诱导引力，任意截止的正牛顿倒数不足观测的 1.591 x 10^-11
    +-- 比较  添加中性谱并校准牛顿常数后，从零曲率调到 10^-122 须把平方质量比移动约 1.5 x 10^-99
    `-- 待解  由原配分函数推出该引力作用与源归一，建立相互作用洛伦兹理论并算出牛顿常数，
              并独立给出宇宙学常数的符号和 10^-122 量级
```

在指定的四读计数作用下，第 11366 枚零点给出 2911 与 2521 两个整数基态，对应每条边都驻定的几何。窗口内单位强度最多容许 5432 个槽位。允许在全谱另选编号时，四读在任意大的某些槽位数仍可实现，八读所需的强度至少按槽位数的平方增长。[实零点、最大槽位数与全谱锐界](replay/Ω复算说明.md#从零点弦钟到有限整数面积与占据基态) · [三体作用的鞍点定理](replay/Ω复算说明.md#三体制备与线性体积项的整数驻点均为鞍点)

**零点与算术枢轴在图中的位置。** 实际的黎曼零点高度提供算术数据。一路从这些高度和有限壳产生边相位与模式，进入第 1、2、3 支的模型计算；在指定味作用与反馈归一化下可以选出第 11431 枚。另一路从多个零点的正权读数得到相关矩阵，经舒尔消元产生可复算的数。对后一路已有单独留出的读数检验。还须说明同一条物理作用如何选定权重、刚度和质量单位，才能从算术预测实验量。[选点与全壳真空](replay/ch39-ten-common-triangle-vacuum.py) · [算术枢轴及留出检验](replay/Ω复算说明.md#由同一组正权得到的算术枢轴及留出检验)

把 11431 的两个质量因子各按正单步传递的最小二进分母 32 归一，再取约化普朗克单位，可用电弱输入反算强耦合。尖阈值两圈规范解给 (0.1188844,0.1189006)，两种匹配定义的有限边界转换仍影响解释。[正性界、整数对照与阈值敏感性](replay/Ω复算说明.md#正的单步传递与五位二进分母给出的强耦合读数)

固定约化普朗克质量后，局部两步质量的两种标定都在完整钟相位环面上留下正的一圈逆耦合极差。若直接以它作质量单位，尖阈值电弱交点给强耦合 0.07106579731。[全相位谱带、两种标定与真实零点窗口](replay/Ω复算说明.md#用普朗克尺度独立标定两步质量后的全相位检验)

给重粒子采用两步质量算子 κL(L−cI)，其中 c 取中性正谱的平均值。11431 上有六个重模低于交点，逐档两圈计算给 (7.64,7.71)×10¹⁴ GeV。在此前的十八层模型里，单调质量若还具有对数凸性，则一圈有限减法交汇要求总对数质量跨度超过 82.58。[两步局部质量及交点](replay/Ω复算说明.md#中性谱均值定心的两步质量算子) · [斜率锐界](replay/Ω复算说明.md#共同单调重质量达到交点所需的最小对数斜率)

在同一矢量状规范交点上，若另要求 λ(μ)=0，给定 Yukawa 时所需的低能树级 Higgs 质量在 141.44 至 143.58 GeV。用 125.25 GeV 起跑时，交点 λ 小于 −0.056。[四次边界、电弱尺度与输入约定](replay/Ω复算说明.md#在同一两圈交点轨迹上检验-higgs-四次边界与电弱尺度)

两档阈值若只计单手征重场，低档色三次反常为 9。补齐共轭场后各档可取规范不变的 Dirac 质量，并在尖阈值的两圈规范跑动中得到交点。该最小场谱还给出重子数模三的剩余对称。[反常、两圈区间与单质子选择定则](replay/Ω复算说明.md#两档重费米谱的反常两圈交点与重子数选择定则)

在同一组实测输入和第 11431 枚零点下，按弱中心奇偶分配刚度与所有物种共用两档质量都能产生三线交点。它们要求的两塔平方质量和比分别约为 **8.058** 和 **1.125**。在指定原生壳上，任何共同非减谱读数的这个比值至多为 **3**。真实零点的双钟也可从两个外点的两步跃迁强度恢复。[质量比锐界](replay/Ω复算说明.md#两种重塔的质量和比与共同单调谱函数的锐界) · [两档交点与零点窗口](replay/Ω复算说明.md#同一条两档质量规则产生另一处三线交点) · [有限弦钟读数](replay/Ω复算说明.md#十九点磁壳的边权与双钟可由两步跃迁强度恢复)

书库已合入有限观察窗的相对误差界。把同一组十九枚零点换为局部调和权，有限四阶积分首次越过占据对角的整数半径为 **111532**。trureturing 的两热矩端口定理也已用于十九点单位壳。[上游进展、加权积分与电阻](replay/Ω复算说明.md#有限观察窗调和零点权与十九点壳的端口热矩) · [三胞耦合的可辨范围](replay/Ω复算说明.md#两个完整胞的概率不能确定曲率三次耦合)

用等权的第 11422 至 11440 枚零点，在分辨率 1/1000 下直接积分，整数观察半径首次让四阶矩超过整线占据对角的是 **111521**。带内唯一的额外配对涉及 11427、11431 与 11436。引力分支另得到一个有限整数占据、平均曲率为负的精确驻点族。[有限观察窗与上游冻结定理](replay/Ω复算说明.md#有限观察窗首次辨出第-11431-枚附近的额外配对) · [弯曲驻点、纯相位与面积单位](replay/Ω复算说明.md#整数铰链负载的弯曲驻点与平均曲率)

在这 1238 枚实际零点中，达到顶底比 30 的非零剖面，只改变各站相位就能检出一阶下降或负曲率。即使所选动能再加范数至多 2.5×10⁻¹⁰ 的任意厄米扰动，局部极小仍有顶底比小于 30。[相位下降方向与分区复算](replay/Ω复算说明.md#连续零点窗口全部局部真空的顶底比与下降方向)

trureturing 新冻结的 RH 有理倍频壳能量具有显式整数逆变换。其带核若按坐标从大到小消元，枢轴全为一。任意次序也有精确单坐标界，截止 12093 时最小为 1/25，在 8192 取得。[壳和、逆变换与锐界](replay/Ω复算说明.md#有理倍频壳能量的全部逆序枢轴与单坐标锐界)

书中从两个相邻三角矩恢复闭带计数的公式，在 11422 至 11440 的零点高度上给出 775 个有序四元组，两对高度之和相差至多 0.01。其中 72 个涉及不同无序数对。十九点壳的候选面权另有正谱移全范围排除证书。[闭带复算](replay/ch39-zero-window-closed-band.py) · [面权复算](replay/ch39-shell-induced-face.py)

第 11431 枚零点几乎在第 11427 与 11436 枚高度的中点。两侧各看九枚时，它在第 10000 至 12999 枚中按中点偏差唯一排第一，次小偏差是它的 35.60 倍左右。按绝对高度衡量，更高处有自然密度一的中心能取得更小偏差。十九枚零点在宽度 0.01 的四阶 Fejér 矩中，94.62% 来自同一对高度与自身配对。[区间证书与全谱限制](replay/Ω复算说明.md#第-11431-枚零点的中点偏差与占据对角)

在只容纳 11431 这组额外配对的分辨率下，任意调整十九个零点的非负权重，这组配对最多占整个四阶 Fejér 矩的 23.657017% 左右。闭带等权计数的相应最优占比约为 23.670068%。[取等权重与推导](replay/Ω复算说明.md#第-11431-枚零点在孤立碰撞带中的最大权重贡献)

将规范面权直接写为球壳一步或两步输运的有限行列式，可同时得到原书两条裸迹比和依赖内部相位的有限角读数。完整十九模和截断三模的步数条件均可复算。[步数、迹刚度与三模截断](replay/Ω复算说明.md#球壳走几步仍能精确保持普适迹刚度)

**怎样理解最近的六十个通道。** 它们位于第 1 支的一个比较模型中。原书第 39 章给出的规范代数为标准模型的十二个生成元，明确设定没有额外的轻子夸克规范玻色子。近期计算另外引入十九站点的 SU(5) 规范场、重矢量与物质输运，在这些假设下检验哪些阈值能使三线相交。要用这项计算回答原题，还需从书的自由度推出相应的有效阈值，或直接用书中允许的场得到它。早期希格斯门户计算和第 4 支的 Regge 计算也各有自己的作用量。[全通道积分](replay/ch39-shell-all-charged-cut-integral.py) · [八条共振](replay/ch39-shell-nonabelian-resonances.py) · [希格斯门户研究](https://github.com/the-omega-institute/trureturing-books/issues/922)

| 原书分支 | 可核查的代表推导 |
|---|---|
| 1. 规范与希格斯 | [部分两圈交点](replay/ch39-ten-two-loop-crossing.py) · [相同质量和一圈阈值的两种标量势](replay/ch39-shell-renormalizable-radial-pair.py) |
| 2. 手征三代 | [单锥五步核、三份账本和指数](replay/Ω复算说明.md#单锥五步核与三代重子轻子指数) · [第 38 枚辅助线的最小局部消反常扩充](replay/ch39-flavor-spectator-minimum.md) |
| 3. 味谱与质子 | [三拍制备的夸克读数](replay/ch39-separated-three-tick-pulse.py) · [三代轮换与质子选择定则](replay/ch39-三代轮换与质子选择定则.md) |
| 4. 引力与宇宙学常数 | [欧氏长波动能与牛顿标定](replay/Ω复算说明.md#共同度量上的-regge-长波动能与牛顿标定) · [微观体积系数与视界曲率](replay/Ω复算说明.md#微观体积系数能否直接给出书中的视界曲率) |

## 研究资料

在一次构造中检验圆弧刚度、轻场手征与夸克混合。极点的最小分母正方向给出精确刚度比 8。把 Dirac 重伴侣与局部质量作用写入十九点图，产生三枚手征零模，也把相同刚度下的规范跑动推离观测区间。对保持三重轮换的局部 Yukawa 相互作用还能解析判定混合矩阵。[几何刚度与留出强耦合](replay/Ω复算说明.md#最小分母正方向与强耦合留出检验) · [手征、重谱与混合](replay/Ω复算说明.md#三射线手征边界的完整重层与夸克混合)

2026-11-26 上游核对与本次复算。书库的正 Fejér 核在第 11431 枚附近九个实际零点上给出可逐项核算的碰撞权重。trureturing 新迁移至严格 Ω 的整矩阵恒等式可检验候选传递矩阵。对原生规范代数，现可把拟合交点、平坦相位对照和独立圆弧读数放在同一组低能输入上比较。[上下游逐项记录](replay/Ω复算说明.md#书库的正核与严格-ω-整矩阵判别式) · [任意相位下的条件交点](replay/Ω复算说明.md#弱中心奇偶刚度与任意物质相位下的交点) · [平坦对照与整数圆弧](replay/Ω复算说明.md#平坦相位对照与整数圆弧的必要放大量)

- [第 39 章公开议题与研究成果](replay/ch39-公开议题与研究成果.md)
- [中文研究总记录](replay/Ω复算说明.md)
- [早期复算说明](replay/复算说明.md)
- [规范动能谱迹与阈值](replay/ch39-规范动能谱迹与阈值.md)
- [球壳三代轮换与质子选择定则](replay/ch39-三代轮换与质子选择定则.md)
- [全部专题、脚本与输入数据](replay/)
- [完整复算包](ch39-omega-math-replay.zip)

仅用原书十二生成元、三代 Weyl 族和一个 Higgs 的群指数，在共用边强度、质量标尺及十八高模的一圈阈值处方中，任意物质边相位下三支逆耦合的极差仍大于 2.936。[中文推导](replay/Ω复算说明.md#原生十二生成元与十九点壳的阈值分裂上界)

用书库最新的有理 Gram 判据计算，十九点壳的整数单位边拉普拉斯秩为 18，实现全部内积所需的最小有理坐标数恰为 21。[中文推导](replay/Ω复算说明.md#上游有理-gram-判据在十九点壳上的应用)

在加入弱、色重矢量辐射后，匹配能量以下有八条非零在壳级联，最早在 0.77717182 倍匹配尺度开启。零宽度正切割积分在内区发散。[中文推导](replay/Ω复算说明.md#弱色重矢量辐射的群分解与八条在壳级联)

沿用等耦合站点规范作用，全部带荷对在匹配尺度以下的谱给出可控的欧氏自能。两次减法后，对十八个中性重模，相对范数在整个欧氏窗小于 0.190 倍对角耦合平方与相应群指数之积。[中文推导](replay/Ω复算说明.md#用实际带荷对谱控制中性矢量的欧氏自能)

若双基本边场的取向完全平坦，物理角向零模有 2931 个。可用针对目标壳选取的 216 项可重整路径约束提升全部带荷角向模，留下 18 个规范单态。[中文推导](replay/Ω复算说明.md#可重整边标量的平坦谱与短回路定向势)

等耦合站点模型中，每个复规范根在匹配尺度以下有 172 个运动学开放的带荷矢量对加重超荷矢量通道。三重轮换允许且实际非零的有 60 个。计入全部这些通道的实谱贡献后，$g_D^2\le2$ 时仍有部分两圈正交点。[全通道合计与适用范围](replay/Ω复算说明.md#全部带荷矢量对与重超荷模的通道和交汇容差)

两个可重整破缺势可以具有相同树级质量和一圈规范阈值，同时在同一带荷矢量对加标量通道上分别给出 0 和 12/5 的归一化偏振振幅。[破缺标量势的可辨性](replay/Ω复算说明.md#可重整破缺势中的相同一圈读数与不同两圈产生通道)

在等耦合站点模型中，最轻带荷矢量对与十八个超荷方向中性重模在匹配尺度以下的三粒子谱积分合计满足 $|d|\le0.00793\,g_D^2$，三支修正为 $d(5/2,3/2,1)$。对角规范耦合平方至多为一时，此项保留部分两圈的正交点。[有限能段积分](replay/Ω复算说明.md#最低带荷矢量对与十八个中性模的有限能段积分)

给十九个站点指定等耦合 Yang–Mills 动能后，算出一个中性重矢量向最低带荷矢量对的树级部分宽度。六条通道合计为对角规范耦合平方乘以母粒子质量的 0.00024563 倍。相应的两圈三粒子产生阈值为匹配尺度的 0.71406185 倍，超荷、弱、色三支谱重之比为 5∶3∶2。[站点规范顶点与带荷三粒子阈值](replay/Ω复算说明.md#等耦合站点规范作用中的带荷重矢量产生阈值)

在允许破缺后规范群不变的有效相互作用时，十九点壳相同的树级矢量谱和一圈三支阈值可以对应不同的两圈超荷极化。三个轮换不变的中性重矢量在 $1.26253556\,\mu$ 处有一条可区分这些作用量的三粒子产生阈值。原部分两圈交汇可容许绝对值至多 0.0628 的连续纯超荷修正。按文中的动能归一化，取该顶点系数绝对值至多一，其截止以下的三粒子贡献小于 0.000299。[两圈通道与交汇容差](replay/Ω复算说明.md#同一壳谱下重矢量的两圈超荷阈值)

保留低能中心输入，并用部分两圈读数重新确定一个三角刚度，对所列每一种连续退耦处方都存在正的三支交点。刚度在 17500 至 500000，尺度在 10¹⁵ 至 10¹⁶ GeV，共同逆耦合在 52.0 至 56.1。[部分两圈共同根的区间证书](replay/Ω复算说明.md#重新匹配一种三角刚度时的部分两圈存在区间)

若十维模型的两圈余差全部由单个伴随规范动能算子吸收，按所列迹归一化必须有 c₅v/M < −0.0470。另取最轻带电矢量标定单伴随破缺并用约化普朗克尺度时，需 −150 < c₅ < −28.7。[伴随动能项的匹配代价](replay/Ω复算说明.md#用单一伴随规范动能算子吸收两圈残差的代价)

对固定几何刚度的一圈解加入轻场两圈规范、Yukawa 插入及限定类的十维重费米子退耦后，整个匹配窗内三支逆耦合的极差仍大于 0.3022。重矢量等其余项在指定投影上至少还需约 −0.462 的修正。[两圈投影的全窗下界](replay/Ω复算说明.md#十维几何刚度的一圈交汇在轻场两圈插入下的残差)

把十维模型的刚度假设为零点时钟逆因子除以壳探测动量平方，仅用电弱输入求交点，精确三线相等所需的低能强耦合在 0.117967 与 0.117973 之间。此几何处方是在看到拟合刚度后选取。[固定时钟刚度的检验](replay/Ω复算说明.md#固定零点时钟刚度后的强耦合读数)

十维零裸质量物质采用等权的剩余通量三角作用时，只需一个公共刚度。在 1702000 至 1703300 间存在使唯一全壳真空精确三线相交的刚度；共同逆耦合约 53.9034，交汇以上三支持续趋弱。在指定跨壳归一化与 0 < η ≤ 5.2×10⁻¹⁹ 下，全体正零点中仍唯一选中 11431。[一项刚度的全壳真空与交汇](replay/Ω复算说明.md#一种三角刚度选出十维全壳交汇真空)

允许独立的物质数边输运时，三支正交汇的最低 Dirac 总维数恰为 10。一份零裸质量十维借用原生边输运的逆相位，仅在三条辐边留下约 2.2023×10⁻⁹ 弧度，在约 6.3574×10¹⁵ GeV 得到共同逆耦合 53.9034。交汇以上三支一圈逆耦合均严格增加。[十维最小性与交汇以上的正跑动](replay/Ω复算说明.md#独立物质数连接的最低维数及交汇以上的跑动)

将重物质真空能按相同刚度的全单位输运塔扣除，并以系数 η 反馈给味能量。在 0 < η ≤ 7×10⁻²⁰ 时，全体实际正零点和全部物质数相位仍恰有 11431 上的一对共轭正交汇基态；η ≥ 7.6×10⁻¹³ 时，实际编号 93917305 的试探构形能量严格低于该中心构形。[跨零点反馈及其适用窗口](replay/Ω复算说明.md#物质真空对全体实际正零点的反作用)

在固定的 11431 十九点壳上，零裸质量 75 的一圈作用可以使正交汇构形成为全部 117 个独立物质数相位的全局基态。充分大的有限短回路刚度下恰有一对共轭基态，两支均给出约 17.1596 的共同逆耦合。39 类六边权重由物质流反求。[全局基态分类与能量下界](replay/Ω复算说明.md#全壳一圈势的两支全局基态)

让 135 条边的物质数相位全部变化，零裸质量 75 的正交汇可以成为 117 维规范商上的严格局部极小。在按弦距序列选权的简单 Wilson 回路中，所需最大边数最少为六；39 类正权六边形抵消物质环力，零通量短回路提供补充刚度。[全边稳定与六边最小性](replay/Ω复算说明.md#全部边的物质数相位与最短稳定作用范围)

五类度量三角平衡一阶力后，加入同形状实例均为零通量的极点三角与四边回路，得到全部十八条辐边的严格局部稳定。附加公共刚度的 Hessian 正定临界值严格位于 0.023 与 0.0245 之间。[十八辐边的稳定阈值](replay/Ω复算说明.md#全部十八辐边的局部稳定阈值)

放开同一球壳的全部十八条辐边后，任意只依赖抽象图、并保持其自同构的物质数势都留下一个严格下降方向。按实际平方弦距区分五种三角形，并以自由物质环确定各自系数，可使十八条辐边的一阶力同时为零。[图对称障碍与度量三角](replay/Ω复算说明.md#放开全部辐边后的图对称障碍与度量三角力)

对三条辐边的物质数相位分别作扰动，只加三角 Wilson 势时，零裸质量交汇构形是鞍点。加入全部简单四边回路并与三角等权，在每回路系数约 0.00748643 时，交汇构形成为三个独立相位的严格局部极小。[环路作用与三方向稳定性](replay/Ω复算说明.md#三辐边相位在三角与四边回路作用下的稳定性)

原共用输运下，一份 75 的三支匹配在全尺度窗内唯一确定裸质量平方和能标。若设裸质量为零，任意标准模型规范群保持的共用输运都给出弱逆耦合低于 −43.91。在同样三条辐边为物质单独加入约 0.43546464 弧度的相位，零裸质量可以产生共同逆耦合约 17.1596 的交点；壳的 30 种单弧夹角给出的逆耦合极差都大于 0.05222。自由 Dirac 行列式唯一偏好的相位为 π，该处极差大于 2.51。[质量唯一性与零裸质量相位构造](replay/Ω复算说明.md#单份七十五维的质量唯一性与无裸质量的三辐边相位)

在第 11431 个零点的十九点壳上，采用同一单位刚度和三辐边修正，平滑一圈匹配所需的完整 Dirac 物质最低总维数恰为 **75**，且在该维数上只有一份不可约 75 可行。总维数至多 74 时，允许各份独立选质量，三支逆耦合的极差仍大于 2.6826。对已认证的 75 维交点固定物理质量，沿原方程向上跑动，弱逆耦合最先在交汇尺度的 1.679471 至 1.679481 倍之间降到零。[低维排除与首个零点](replay/Ω复算说明.md#单位刚度下重物质的最低总维数与交汇以上的首个零点)

改用一份七十五维重物质，味、矢量、物质三块可共用全部边刚度以及同一份三辐边修正。两类平滑阈值在约 $1.3681\times10^{16}$ GeV 有正交点，共同逆耦合约 17.2032。原来的全谱选点与指定电流的轮换保护仍成立。裸质量由匹配确定，延续同一破缺群流到两倍能标时三支逆耦合均已为负。[一份七十五维与同一壳作用](replay/Ω复算说明.md#一份七十五维物质与同一份三辐边作用的平滑交汇)

在平滑阈值处方中，只要矢量与十五维物质共享同一正刚度，任意份五、十、十五维物质都不能使三支逆耦合在正值相交。排除覆盖从零到任意大的正刚度、任意公共裸质量和全匹配尺度窗。[共用刚度的全域证明](replay/Ω复算说明.md#平滑阈值下共用任意正刚度的全域排除)

两类重场都用指定平滑阈值时，取矢量与物质非辐边刚度 $10^{-6}$、20 和 156 份十五维，在约 $8.875\times10^{15}$ GeV 存在共同逆耦合约 6.6143 的交点。固定质量继续跑动，到交汇尺度的 1.20 倍时左弱逆耦合已为负。[两种平滑函数与存在性矩形](replay/Ω复算说明.md#两套刚度下的平滑绝对耦合交点)

用平滑的一圈 Dirac 物质阈值重算，1770 份十五维的阶跃交点给出三项负逆耦合。在相同矢量处方和单位十五维刚度下，即使重新选择每份裸质量和份数，仍无法得到正的共同值。[平滑阈值与全质量证书](replay/Ω复算说明.md#平滑物质阈值下对单三重态交点的复核)

允许十五维物质只激活首个弱三重态，单位刚度的十九点模型可在 $1.0372548907\times10^{14}$ GeV 精确匹配三支一圈逆耦合到 82.0534446010。该单模协议最少需要 1770 份，裸质量与壳标尺由匹配确定。沿用破缺群跑动时，左弱一圈极点最迟在交点的 1.12458 倍处。[正值交汇的适用条件与代价](replay/Ω复算说明.md#只激活首个弱三重态时的正逆耦合交汇)

对 11431 的几何截断，任意完全激活的矢量型五、十、十五维物质都无法在正值实现三支一圈匹配，允许每份独立选刚度和公共裸质量。若三支相等，共同逆耦合小于 $-8.5945$。[全参数排除与证书](replay/Ω复算说明.md#完全激活的三类物质无法匹配正的共同逆耦合)

在同一零点与协变质量处方下，能给三支差值 $C$ 正修正的最小不可约 Dirac 表示是对称十五维。每份贡献的上确界约为 0.2908061063，消除该投影至少要 37 份，固定单位刚度时要 63 份。两种份数均有投影精确解，但所给见证的三支形式逆耦合都为负。[表示维数、最小份数与绝对读数](replay/Ω复算说明.md#能使三支残差向零移动的最小不可约物质表示)

在 11431 的同一连接上加入矢量型五重态和十重态，两类物质的一圈阈值都会使三支差值 $C=\alpha_1^{-1}-3\alpha_2^{-1}+2\alpha_3^{-1}$ 更负。二元多项式证明覆盖任意正的非辐边刚度、任意公共裸质量平方以及任意两欧氏动量之间的 Dirac 减法读数。实际第 35 与第 1 枚零点分别给出相反符号。[三组系数证书与证据范围](replay/Ω复算说明.md#第-11431-枚零点上的五重态与十重态物质阈值方向)

保留十八条辐边、统一软化其余 117 条边时，弱减色矢量阈值达到拟合值 3.664 的刚度唯一。把相同刚度代回味块，第 1069 个零点击败 11431。在标准模型一圈跑动下，任意具有原两类矢量指标的阈值都留下三支逆耦合极差大于 3.5361，覆盖 $10^{13}$ 至 $10^{17}$ GeV。[谱拟合与三支排除](replay/Ω复算说明.md#单一矢量方向的三支残差与非辐边软化的代价)

允许三条辐边刚度各自取任意非负数、双时钟取任意相位，在几何激活尺度上，整个十九点静态矢量塔对弱减色逆耦合的阈值都在 $(-0.138,2.295)$。该塔在这一尺度无法单独补齐约 3.664 的一圈缺口。[任意刚度的有限矩阵界](replay/Ω复算说明.md#任意三辐边刚度下的静态矢量阈值上界)

在三条原生辐边上施加同一刚度修正，既保留中性规范零模和指定重子电流的轮换保护，也保持第 11431 个正零点的味全谱唯一基态。固定原味耦合，原生边剖面的迹 5.19 仍不足，5.52 可达。在十九点静态矢量的一圈处方里，此修正在全部正零点、全部激活尺度对弱减色逆耦合差的贡献小于 $3.186\times10^{-9}$。[原生辐边与统一阈值](replay/Ω复算说明.md#保留中性零模的三条辐边与一圈矢量阈值)

若把味源本身也放到三个等价站点，让它们在同一个十六维壳内部块相干传播，则任意共同的两臂制备都无法选中 11431。对 $0<g\le2^{-10}$、规范系数至多 128，三个实际零点 330381、657986、2019542 提供统一的能量反例。[三端口结构和三个有限证书](replay/Ω复算说明.md#三个等价味端口在同一壳内相干传播的反例)

两端共享三循环等变规范势时，固定原味耦合，任何半正定剖面若迹至多 2.60，实际零点 11139064 均击败 11431。取三个等权站点、迹 2.76 则同时实现 11431 全谱唯一基态与重子轮换保护。保持迹一并把味耦合取为原值的 $1/\sqrt3$ 也可同时达到。[共同势的强度界与全谱复算](replay/Ω复算说明.md#保持味选点与重子保护所需的共同规范势)

带双零点时钟的电荷五传播块保持三点轮换。实对角势保持极点至所有轨道和为零电流的全动量抵消，当且仅当每个三点轨道内部等权。在 11431 处，将味端的负对角规范项也放在同一标记点，指定电流的静态交换模为 $4.492055440495586\times10^{-18}$；将总势在三个轮换位置均分即可恢复精确抵消。[对角势判据与十二个有限动量读数](replay/Ω复算说明.md#带零点时钟的重子传播与局部规范项)

在最小路径数 365689129 处，味与重子可以共用一条无时钟壳闭路。重子端正反各绕两圈，味端反绕 493 圈，即同时实现轮换保护与第 11431 个正零点的唯一基态。493 是该协议下味端的最小绝对绕数。若重子端只绕一圈，味端最少须绕 3163 圈。第 4955890、7345613 个实际正零点给出了排除更短绕数的有限证书。[闭路绕数的分类与复算](replay/Ω复算说明.md#两端共用同一条闭路时的最小绕数)

在十九点贝伦德壳上，允许味端与重子端选择两条独立的无时钟闭路，在指定作用量与电流下，两端共用的等权路径数最小值为 **365689129**。七次三角输运让第 11431 个正零点在 $g=2^{-10}$ 时成为唯一基态编号，其余能级至少高出 $3.14\times10^{-16}$ 个壳能量单位。另一条闭路让电荷五电流在三点轮换轨道上的振幅和精确为零。[联合构造与适用条件](replay/Ω复算说明.md#两条独立无时钟闭路共同达到等权路径数下界)

对任意全谱选中 11431 的纯端口，同一两臂权重与相位留下的电荷五电流总和实部大于 0.005，三循环对称性无法普遍保护交换。即使允许重子端用独立的有限几何闭路，5 与 21 的计数仍受二次域阻碍；满足味振幅窗与该算术必要条件至少需要 365689129 条等权路径。[共同端口的阻碍](replay/Ω复算说明.md#同一选点端口能否用轮换对称性保护质子交换) · [等权计数的有理证书](replay/Ω复算说明.md#电荷五闭路的二次域限制与等权路径数)

同一 26 路七圈电流可以把重矢量树图在零动量处的前六个系数调为零。对全部允许分布，三个指定重矢量极点至少有一个非零留数，故无法在全部动量消去交换。在最省反向份额的配置中，每个正欧氏动量上的振幅实部为负、虚部为正。[全动量排除与六阶相消](replay/Ω复算说明.md#三个重矢量极点阻止交换在全部动量处消失)

在 $\mathrm{SU}(5)$ 重矢量对照背景中，让第二电流沿选点所用的七圈闭路输运。只许正向时，无量纲树图交换大于 0.01120；固定 5 与 21 的两臂权重并允许反向时，精确抵消所需的最小反向份额是总电流的 $13.6752189140666\ldots\%$，已有四项正权构造达到。[与质子交换的条件性联系](replay/Ω复算说明.md#选点闭路在质子树图交换中需要多少反向电流才能抵消)

若七圈闭路的正反两种取向都允许，且额外能量相同，第 88083 枚实际零点的反向态在 $0<g\le5/16$ 全段都低于 11431。用原两个端口和标记点构成的有向三角形作一次相位比较，其系数 $1/448$ 足以恢复全谱唯一的正向 11431，$1/512$ 仍被排除。[取向跃迁与五位数竞争编号](replay/Ω复算说明.md#七圈闭路的正反取向同时参与竞争)

固定 26 路七三角端口，对整个 $0<g\le0.3125$，11431 均是唯一基态。到 $g=0.315$，第 1314155354 枚实际正零点的能量已更低。首次失选的耦合由此定界到宽 0.0025。[连续参数证书与明确的高零点反例](replay/Ω复算说明.md#连续耦合段与首次失选的有限零点见证)

用同一组 26 条等权路径和七个不带时钟的球壳三角形，把端口耦合取为 $1/4$，完整十九维模型仍由 11431 唯一取到最低能，谱隙超过 $1.69\times10^{-10}$。把耦合取为一，第 1080815 个实际零点能量比 11431 更低。[两种强度的严格比较](replay/Ω复算说明.md#同一七三角端口在四分之一与单位耦合下的竞争)

在规范项系数一、单端口归一、耦合 $2^{-10}$ 的十九维模型里，等权制备至少需要 26 条路径。5 条与 21 条分组能够同时达到振幅计数下界和六个几何三角形或七个无时钟三角形的次数下界，唯一基态均为 11431。[26 条路径的必要性与实达证书](replay/Ω复算说明.md#归一端口至少需要多少条等权路径)

在单一纯端口模型中，全谱选中 11431 要求两臂振幅比在 $(2.014,2.072)$，相位在 $(0.892,0.920)$ 弧度。以壳三角形回路制备相位，几何平行输运恰需六次；只用不带零点时钟的原生边恰需七次。两种构造在十九维哈密顿量中均有超过 $2.93\times10^{-15}$ 的谱隙。[必要的方向窗口](replay/Ω复算说明.md#单端口需要怎样的相位和振幅) · [两条最短回路制备](replay/Ω复算说明.md#从球壳三角形制备端口相位)

五个实际零点 $147,11432,11491,11559,11763$ 的正权重可同时复制 11431 的规范均值和完整二维舒尔响应实部。对中心能量在 $[-2,0]$ 的十九维模型，所有实端口以及相对相位取反向的复端口，均有这五个编号中的一个给出更低能量。[必要的相位取向与全区间证明](replay/Ω复算说明.md#五个零点排除实端口并固定两路的相位取向)

用一个复有理端口接上原球壳的十八个内部坐标，得到一族十九维厄米哈密顿量。在任何包含 11431 的有限正零点前缀上，完整模型的唯一基态位于 11431，谱隙超过 $2.17\times10^{-15}$ 个壳能量单位。全体编号采用同一端口和同一耦合。[完整哈密顿量与谱隙](replay/Ω复算说明.md#一个复有理端口实现十九维哈密顿量的选点)

给贝伦德球壳无迹舒尔响应的三个坐标取权重 $(2,3,-64)/64$，再减去 $\lambda/(\gamma_n^2+c)$。取 $\lambda=1$，全体正零点中只有 11431 取得最小作用量，分差超过 $6.30\times10^{-10}$。在 $[1,2]$ 中，唯一基态在 $\lambda=1.97066597897975232\ldots$ 由 11431 转为编号 2，交叉点两者并列。此候选作用量的权重来自对已知方向的有理近似。[全谱选点、交叉与弱耦合反例](replay/Ω复算说明.md#小整数球壳作用量在全谱中选出-11431)

只制备和检测原来的三种味基态，读取四个方向的跃迁概率。精确规范均值下，十二个有理时长中至少有一项概率偏差超过 $1.49\times10^{-17}$ 乘非中心占时。已有六编号实例在时长 $3/16$ 的第一味到第二味概率偏差超过 $3.32\times10^{-6}$。[有向跃迁的短时系数、有限精度与实例](replay/Ω复算说明.md#三种原味态的四项有向跃迁概率)

保持原味系数和各段占比，只在六个正总时长制备同一二态、读同一项跃迁概率。规范均值精确时，若其他正零点共占 $w$，至少一项概率与纯 11431 相差超过 $1.50\times10^{-11}w$。已有六段整数反例在总时长 $1/16$ 的概率差超过 0.00007803。中心附近的其他零点也各有自己的支撑方向。[正时长证明与整数表实例](replay/Ω复算说明.md#保留原味耦合的六个正时长概率判据)

由两条球壳弧的二维舒尔响应构造一个实数。其理想一阶读数精确等于纯 11431 时，全部作用时间都属于 11431。再固定归一规范均值，完全避开 11431 所需的读数偏差下确界严格介于 $1.59808\times10^{-8}$ 和 $1.598284\times10^{-8}$ 之间。以相反增益做两次有限读出也有正的排除阈值。这些结论使用为 11431 校准的味控制。[全相位证明](replay/Ω复算说明.md#一个双弧味响应读数识别纯-11431) · [有限分辨率与逼近构造](replay/Ω复算说明.md#味响应和规范均值的有限分辨率)

放开段数上限后，任意有限批单弧交叉块一阶响应与规范均值都容许避开 11431。四枚实际零点 1、28814、97370、1475240 足够。对频率 1 至 m，反例最多需要 6m+4 段。[四个权重与有限切分证明](replay/Ω复算说明.md#没有段数上限时任意有限批单弧投影矩都有反例)

如果一张固定时间表在味系数的开盒上始终复现纯 11431 的完整末态，并精确复现规范均值，则它只能使用 11431。至多含 m 段时，一条贝伦德壳弧的 m 个理想一阶响应已足够辨识。[解析证明与全部较低零点的检验](replay/Ω复算说明.md#固定时间表跨校准复现时能否识别纯零点)

六个异于 11431 的零点可以精确复制其每一尺度的规范均值及总时长一的完整末态幺正矩阵。在整个味系数盒内，每组系数均有对应的六个正时长。将两边的时长减半，矩阵距离超过 0.000491。[精确解与共用整数近似](replay/Ω复算说明.md#六个其他零点精确复制-11431-的末态幺正矩阵)

从 1 TeV 三支规范耦合的书中中心值出发，即使各支允许 620 ppm 相对位移，规定阈值范围内也无法交汇到任何共同实数。给定最大 647.333 ppm 的一组改动，同一组低能输入使纯 11431 和完全避开它的五段整数时钟都通过三支绝对规范和四项味读数。[全尺度排除与两份谱时间表](replay/Ω复算说明.md#不预设零点时三支绝对规范流要求多大的输入改动)

保留四项 CKM 窗口，把规范和端口两项容差同时放宽至 1.75 倍，全部避开 11431 的时间表仍被排除。放宽至 2.04 倍已有五段整数反例，覆盖整个味系数盒。[容差阈值与全谱证书](replay/Ω复算说明.md#规范与端口须放宽多少才可避开-11431)

固定规范与端口校准后，四项 CKM 窗口的十六种取法已全部分类。单独保留第二混合角，或同时保留第一混合角与 CP 相位，就强制 11431 占时超过 6%。其余未包含这两组读数的取法都有完全避开 11431 的整数例子。[分类、证明与两组反例](replay/Ω复算说明.md#哪些-ckm-窗口会强制-11431-出现)

允许全体正零点任意切换时，同时通过规范、端口和四项 CKM 窗口的方案必须给 11431 分配超过 18.5% 的总时长。已有整数时钟用 20% 实现全部读数，两端相距 1.5 个百分点。[第二混合角的全谱下界](replay/Ω复算说明.md#用第二混合角收紧全谱占时下界) · [五段时间表](replay/ch39-one-fifth-center-clock.py)

五个零点依次作用的一亿拍整数时间表，只给 11431 分配五分之一时长，仍在整个味系数盒通过规范、端口与四项 CKM 窗口。[整数时长及六项读数](replay/Ω复算说明.md#五段整数时钟让中心恰占五分之一)

在既定校准盒内，同时通过规范、端口与四项 CKM 读数时，第 11431 个正零点必须占用超过 4.6% 的总作用时间。允许全部正零点、任意多个编号与任意次切换。精确最低占比仍待判定。[推导与区间复算](replay/Ω复算说明.md#任意零点任意切换均需正的-11431-占时)

即使使用任意多个不同零点，避开 11431 且通过规范、端口两项读数的时间表也必须将超过 91.7482% 的时间分给 11431 两侧各八个编号。只要求这两项读数时，占比可逼近 0.91748234159785。[五个邻域的锐下界与复算](replay/Ω复算说明.md#避开-11431-时零点邻域至少占用多少时间)

同一组规范、端口和四项 CKM 读数要求，至多使用三个不同正零点时必须含 11431。三个生成元可以各自任意分段和重复切换。[不同编号数的全谱下界](replay/Ω复算说明.md#三个不同零点任意交错时也必须出现-11431)

只用两个异于 11431 的零点时，即使任意重复、交错施加且切换次数无上限，也无法同时通过规范、端口与四项 CKM 窗口。[相互作用表象的全谱排除](replay/Ω复算说明.md#两个外部零点任意切换仍不可行)

规范、端口与四项味窗已共同强制任何至多三段的有序作用包含 11431，允许任意实数时长和重复编号。因而中心占比至多三分之二时，725,185 拍在自由选择全部正零点的三段整数时钟中也全局最短且唯一。[中心出现的全谱证明](replay/Ω复算说明.md#三段有序作用必须包含-11431)

保留 11431 这个作用段，让其占比在零与三分之二之间自由选择，最短可分辨时钟降至 725,185 拍。实际次序仍为 11410、11431、11432，三段各用 10,985、386,698、327,502 拍。[唯一最短时间表](replay/Ω复算说明.md#让中心占比参与最短时钟选择)

在全部可行三段时钟中，只测第一混合角正弦，绝对误差低于 $2.5673627875\times10^{-6}$ 就足以区分五个首段零点。这是覆盖整个味系数盒和可行时长的锐界。[四种单项读数的分辨半径](replay/Ω复算说明.md#五种首段零点的单项-ckm-辨号半径)

在最短整数时间表上，四项精确 CKM 读数在校准盒内唯一确定四个味系数。现有四项窗口容许全盒，盒内能达到的最小最大偏差为 0.834801 个窗口半宽，由第二个混合角决定。[参数反演与校准精度](replay/Ω复算说明.md#最短三段时钟的四个味系数能否辨识)

最短三段时钟有一组可直接用整数重放的门。每门由四个整数确定，三个高斯有理矩阵精确幺正、固定径向轴，乘积满足全部 CKM 窗口。80 位二进制小数记录足以保留规范与端口的分辨判据。[十二个整数与复算](replay/Ω复算说明.md#最短时钟的高斯有理幺正矩阵)

规范和端口平分归一误差预算时，按 11410、11431、11432 顺序施加 10,985、676,974、327,502 拍即可分辨有序作用与非相干混合。中心占三分之二并允许另外两段取任意正零点时，1,015,461 也是全谱最少总拍数。仅五个首段编号可行。[五种时间表](replay/Ω复算说明.md#最短整数时钟的全谱分类) · [有限时钟与最短性证明](replay/Ω复算说明.md#三段分辨所需的最短整数时钟)

三段依次作用 11410、11431、11432 就能产生合窗的单一 CKM 矩阵。保留一个中心段、中心占比至多三分之二且规范均值精确时，三段的最小端口误差是 $1.0083037361084853\ldots\times10^{-29}$，取等次序唯一。[全谱最优性与连续时长](replay/Ω复算说明.md#三段有序味演化的唯一最小端口误差)

把同六枚零点的权重用作六段味演化的时长，中心占比三分之二、规范均值精确时，端口误差 $1.542271353542189\ldots\times10^{-29}$ 已可实现单一幺正 CKM 矩阵并满足四窗。720 种排列中恰有 240 种合窗，结论覆盖整个味系数盒。[六段作用、顺序判据与端口分辨](replay/Ω复算说明.md#六段有序味演化与非相干均值的端口分辨)

11416 退出后，11405 首先进入最优混合。外部权重达到三分之一且规范均值精确时，端口 6 的最小误差为 $1.5346448518982205\ldots\times10^{-29}$。要求五项味读数同时来自一个幺正 CKM 矩阵，误差必须超过 $1.5432819\times10^{-29}$。[连续换号与两角点间的解](replay/Ω复算说明.md#11416-退出后的五次换号与味系数的连续过渡) · [单一矩阵检验](replay/Ω复算说明.md#三分之二占比的单一-ckm-幺正性检验)

保持 11431 权重恰为三分之二和规范均值精确，另取零点 50、60495，可将单位圆检验的缺口降至 $1.62527448\times10^{-7}$。从端口最优分布到该三点分布有一条连续合窗的路径。[构造与误差](replay/Ω复算说明.md#固定三分之二中心权重时逼近单位圆)

规范均值精确时，11415 从外部权重 27.75327% 起进入最优混合，到 28.09045% 时 11416 的权重降为零。这次转折由谱权重的非负约束触发，三个已经触界的味读数在整段保持不变。[两端与证明](replay/Ω复算说明.md#11415-进入后-11416-何时退出) · [全谱复算](replay/ch39-zero-port-three-lower-edges.py)

11431 的权重至多为 72% 时，规范均值精确的最优端口误差为 $5.868786802144435\ldots\times10^{-30}$。取等混合给 11415 约 0.50328% 的总权重，第一角、第二角与 CP 相位同时在窗口下边。[六项权重与证明](replay/Ω复算说明.md#外部占比-28-时-11415-进入最优混合) · [区间证书](replay/ch39-zero-port-three-lower-edges.py)

规范均值精确时，11431 以外的权重从 21.22227% 增至 27.75327%，11416 从零进入最优混合。第二个混合角与 CP 相位同时保持在窗口下边，直到第一个混合角也触及下边。这一段的最小误差对外部权重严格凸。[取等分布与推导](replay/Ω复算说明.md#11416-从相位触界到第一混合角触界) · [全谱证书](replay/ch39-zero-port-phase-branch.py)

要在整个味系数盒上迫使 11431 占比严格超过四分之三，规范均值精确时，端口 6 允许的绝对误差临界值为 $4.9391879072068031\ldots\times10^{-30}$。首次容许四分之三的混合把其余权重放在 11406、11416、11430、11432。[四分之三边界](replay/Ω复算说明.md#第-11431-枚零点占比超过四分之三的条件) · [全谱证书](replay/ch39-zero-port-flavor-box.py)

规范均值精确时，11431 以外的权重从约 2.7903% 增至 21.2223%，最接近目标读数的混合只用 11406、11430、11431、11432。新加入的 11406 使第二个 CKM 角保持在窗口下边，直到 CP 相位也到下边。整个味系数盒和规范、端口误差的各个分配方向都有同样的第二段。[取等权重与端点](replay/Ω复算说明.md#11406-进入混合与第二段线性边界) · [全谱证书](replay/ch39-zero-port-second-segment.py)

在接近纯 11431 的一段，球壳端口和规范均值的误差容许量随其余谱权总量严格线性变化。整个味系数盒与四项 CKM 窗口下，规范均值精确时，这一直到其余谱权达到 $2.79030333865190\ldots\%$，唯一最接近的混合只含 11430、11431、11432。[线性段与边界](replay/Ω复算说明.md#近纯零点混合的精确线性段) · [证书](replay/ch39-zero-port-near-pure.py)

整个味系数盒和四项 CKM 窗口下，端口 6 精确时，若规范均值的相对误差严格小于 $4.9729539056080\ldots\times10^{-11}$，则 11431 必占严格多数。规范均值精确时，对应的端口绝对误差门槛是 $1.74424814946858\ldots\times10^{-26}$。两种误差同时存在时也有精确边界。[多数边界与取等支撑](replay/Ω复算说明.md#第-11431-枚零点必须占严格多数的误差边界) · [区间证书](replay/ch39-zero-port-flavor-box.py)

四项共用味系数均可在书中的区间内变化时，规范均值与球壳端口任意分配误差的整条分辨边界都由同一味系数上角、同四个邻近候选编号取得。端口精确时首次容许缺失 11431 的规范相对偏移为向下 $1.6730519419292042\ldots$ ppb。[完整边界](replay/Ω复算说明.md#整个味系数盒上的两种误差边界) · [连续参数证书](replay/ch39-zero-port-flavor-box.py)

允许书中四个共用味系数在各自 $2^{-28}$ 半宽盒内任意变化，规范均值精确且四项 CKM 窗口成立时，完全不含 11431 的混合在端口 6 的最小缺口为 $5.8681776934647562\ldots\times10^{-25}$。四个系数同时取上端时唯一取到。[全系数盒锐界](replay/Ω复算说明.md#四个味系数同时不确定时的精确端口缺口) · [导数与全谱证书](replay/ch39-zero-port-flavor-box.py)

四个味系数都允许在书中的 $2^{-28}$ 半宽区间内变化时，四项 CKM 窗口仍强制一个定量限制。例如规范均值相对误差至多十亿分之一、端口 6 的绝对偏差至多 $10^{-25}$，则 11431 的占比至少为 **11.28%**。[联合推导](replay/Ω复算说明.md#味系数可变时的规范与球壳读数) · [曲率证书](replay/ch39-zero-port-gauge-mean.py)

规范均值与端口 6 均允许误差时，四项 CKM 窗口下首次容许 11431 权重为零的整个误差边界均由同四个编号取得。若端口精确，规范均值至少须向下偏移 $1.67305494306248\ldots$ ppb；若规范均值精确，端口至少须向下偏移 $5.86818821984647\ldots\times10^{-25}$。[二维误差边界](replay/Ω复算说明.md#规范均值与球壳端口误差可以如何互换) · [连续参数证书](replay/ch39-zero-port-ckm.py)

同时固定规范均值、书中四项 CKM 窗口和味系数时，不含 11431 的任意非相干正零点混合在端口 6 的时钟 1 实对角读数上至少偏离纯目标 $5.8681882198464679\ldots\times10^{-25}$。四个编号 10762、11432、11831、12105 的同一分布取到该值。[联合锐界](replay/Ω复算说明.md#规范均值四项味窗与单端口的联合锐界) · [全谱复算](replay/ch39-zero-port-ckm.py)

在章节原有规范均值恰等于 11431 参考值时，时钟 1 只测 $(11,11,25)$ 的一个实对角响应，已可排除任意不含 11431 的非相干混合。其最小绝对读数差是 $1.88464296060370337\ldots\times10^{-30}$，左右邻号按规范均值配权时达到。[证明](replay/Ω复算说明.md#给定规范均值后的单个实端口) · [证书](replay/ch39-zero-port-gauge-mean.py)

在同一端口对上各测一次正、反带荷取向时，任意未知的共同参考相位都保留 $1.15827278216746425\ldots\times10^{-20}$ 的全谱混合距离。两次运行的相对相位漂移达到约 $6.18625\times10^{-12}$ 弧度才允许邻号混合精确重合。[取向反转与漂移界](replay/Ω复算说明.md#反转带荷取向以消除共同端口相位) · [区间证书](replay/ch39-zero-edge-mixture.py)

在端口 4 与 6 之间，给目标和替代混合的相位参考引入相对漂移，首次可以精确重现纯 11431 单边读数的角差为 $3.09312498382782\ldots\times10^{-12}$ 弧度。更小的漂移有精确的剩余分辨距离。[相位与加性误差](replay/Ω复算说明.md#带荷边读数容许的相对相位漂移) · [证书](replay/ch39-zero-edge-mixture.py)

固定端口相位参考后，时钟 1 的一个跨端口复读数就达到全部十九点响应矩阵元的混合分辨力。在端口 4 入、6 出或反向读出时，纯 11431 与所有不含它的非相干正零点混合的最小距离为 $1.15827278216746425\ldots\times10^{-20}$。[证明](replay/Ω复算说明.md#带荷边的单项响应与最接近的零点混合) · [区间证书](replay/ch39-zero-edge-mixture.py)

在非实三次单位根时钟上，同一端口的一项复对角读数已能区分纯 11431 与任意不含它的非相干正零点混合。欧氏距离计的最佳端口恰为 $(13,13,23)$ 的三个坐标置换，精确目标到所有替代混合的最小距离约为 $1.3770802869634673\times10^{-37}$。[复读数与取等混合](replay/Ω复算说明.md#非实时钟上单个复读数的混合分辨力) · [全谱区间证书](replay/ch39-zero-complex-port-mixture.py)

允许任意正零点作非相干混合时，时钟 1 的两个对角读数已能确定 11431 权重的最优下界。没有 11431 的混合离目标十九项读数至少相差 $7.10053354736001\ldots\times10^{-38}$（最大逐项绝对差）。端口 4 和 6 足以达到全体十九个端口的分辨力，最接近的混合只用 11430 与 11432。[凸性证明、取等混合与占比](replay/Ω复算说明.md#两个端口检验任意正零点混合中的-11431-占比) · [全谱证书](replay/ch39-zero-port-mixture.py)

在时钟 1 只读一个端口的对角响应，十九个可见点的读数都随正零点高度严格单调。区分 11431 时，以 $(11,11,25)$ 的三个坐标置换点最有分辨力，绝对误差球的临界半径为 $1.9055219324745654\ldots\times10^{-20}$。对角读数允许各端口独立更改相位参考。[有理插值与全谱证明](replay/Ω复算说明.md#单端口辨号的最优位置与误差半径) · [十九点复算](replay/ch39-zero-single-port.py)

直接测十九点响应矩阵时，三个时钟都最先把 11431 与 11432 混淆。时钟 1 的绝对算子范数临界半径约为 $1.802913092538327\times10^{-12}$，两个非实时钟各约为 $1.793639635805592\times10^{-12}$。[全谱排除与区间证明](replay/Ω复算说明.md#原始十九点响应的辨号半径) · [复算](replay/ch39-zero-direct-response-distance.py)

将正零点 $\rho_n$ 的相位 $(\rho_n-1)/\rho_n$ 接入 76 点壳的带荷边，在统一端口相位参考下，任一规定时钟的十九点逆响应都给出相同的编号间算子范数距离。11431 首次与 11432 的误差球相交，公共半径为 $1.79399759096857\ldots\times10^{-12}$。[距离公式与物理假设](replay/Ω复算说明.md#三个时钟上逆响应区分正零点的精确距离) · [零点区间复算](replay/ch39-zero-inverse-response-distance.py)

在每个 $0\le D<216$ 上，使六外点交替和相消的最小截止外逐项改动都是 $1.0829565324623\ldots\times10^{-11}$。当 $D\ge216$ 时，此值为零。前一段的构造只需改对角元及两组轨道之间的 36 项，全部使用有理数。[全截止证明](replay/Ω复算说明.md#从零截止到-216-的统一阈值) · [有理正定性证书](replay/ch39-three-clock-alternating-all-cutoffs.py)

把平方弦距截止收紧到 **200** 时，要让六外点交替和相消，截止外每个传播条目允许改动的幅度至少要到 **$1.0829565324623\ldots\times10^{-11}$**。在十九点壳的原矩阵归一化下，此下界由一个保持三个完整时钟响应的构造取到。[精确误差曲线](replay/Ω复算说明.md#截止-200-时交替方向相消所需的最小改动) · [有理数证书](replay/ch39-three-clock-alternating-leakage.py)

让六个外点按坐标置换奇偶加减后在 Gram 表示中相消，所需的最小平方弦距截止恰为 **216**。更小截止固定了它与内侧六点交替和的非零内积。到 216 时，27 态构造实现精确相消。[书面证明](replay/Ω复算说明.md#六个外点交替和相消的精确截止) · [有理数证书](replay/ch39-three-clock-alternating-outer.py)

当旧传播块允许修改的最大平方弦距满足 $216\le D<224$ 时，精确复现原 76 点壳在十九个可见点上的三个完整时钟响应，最少需要 **26 或 27 个辅助态**。27 态构造保持全坐标置换，114 条指定内积均已用实代数数逐项核验。[书面构造](replay/Ω复算说明.md#截止-216-的二十七态构造) · [精确复算](replay/ch39-three-clock-line-216.py)

在十九点贝伦德壳上，若只允许修改平方弦距 $D<224$ 范围内的旧传播条目，精确复现三个时钟的完整响应至少需要 **26 个辅助态**。即使允许任意复厄米补全，25 态也会迫使点 0 的平方范数为负。[书面证明](replay/Ω复算说明.md#截止低于-224-时的六阶列关系) · [有理数证书](replay/ch39-three-clock-asymmetric-216.py)

任意复厄米补全在平方弦距截止 **292** 都无法用 24 个辅助态。外点 0、2 的内积会严格超过它们相等的平方范数。现在 $224\le D<296$ 的最小辅助态数为 **25 或 26**，首次可用 24 态只余 296、372、392。[证明](replay/Ω复算说明.md#任意复厄米补全在截止-292-也需要至少-25-态) · [全有理数证书](replay/ch39-three-clock-asymmetric-292.py)

调整中点方向的长度，保留同一二维平面，平方弦距截止可降至 **224**，仍只需 26 个辅助态。现在 $224\le D<296$ 的最小辅助态数为 25 或 26。[连续分支与异号证明](replay/Ω复算说明.md#平方弦距截止-224-的连续参数构造) · [区间证书](replay/ch39-three-clock-plane-224.py)

十九点壳在平方弦距截止 **244** 已有保持全部坐标置换的 **26 态**三时钟实现。在 $244\le D<296$，最小辅助态数为 25 或 26。[构造证明](replay/Ω复算说明.md#平方弦距截止-244-的二维平面补全) · [代数与区间证书](replay/ch39-three-clock-plane-completion.py)

十九点贝伦德壳的三时钟响应若要用 24 个辅助态实现，只要求六个外点上的 Gram 块保持三循环，最小平方弦距截止就已是 **392**。内点 4、12、13 的三条边给出排除更小截止的有理多项式证明，覆盖任意复内点坐标。[证明](replay/Ω复算说明.md#三条内点边迫使六个外点破坏循环对称) · [证书](replay/ch39-three-clock-symmetric-cutoff.py)

单靠净电荷一回路的相位，有限有理参考和切比雪夫窗可在全正零点谱上检验 11431。对规定的连续角阻带，99% 排除所需相干正向查询的最小次数为 **1221962754**（参考处全接受）。只要求真实零点上 99% 辨识时，查询下界为 559481890。[单次读数与有限查询](replay/Ω复算说明.md#只读有向壳回路的全谱辨号与有限查询代价) · [有理窗证书](replay/ch39-finite-phase-discrimination.py)

在 76 点贝伦德壳的同一顶点作三步返回，给带荷边加正负四分之一圈参考相位，可直接读取谱平均的有向和乐分量。中心味系数下，若 11431 权重为零但其规范均值与四项 CKM 仍合格，这个分量比纯 11431 至少低 **0.084840603129394…%**；四点分布严格取等。[原壳读法与锐间隔](replay/Ω复算说明.md#用贝伦德壳的三步返回区分规范均值相同的混合) · [复算](replay/ch39-sharp-local-return-mixture.py)

中心味系数下，保持 11431 的规范均值并通过四项 CKM，若相对标准差至多 1%，11431 的最低占比恰为 **51.919761442353835…%**。降至一半需要至少 **1.42466153265335369…%** 的相对标准差。两界各有唯一取等分布。[全谱多数权重与近纯态公式](replay/Ω复算说明.md#规范谱标准差对-11431-多数权重的精确约束) · [区间证书](replay/ch39-gauge-flavor-majority.py)

中心味系数下，令 11431 权重为零，保持其规范均值并通过全部四项 CKM，最低相对标准差恰为 **8.2632856011717353…%**。唯一取等分布支撑为 10762、11432、11831、12105。[精确下界与唯一性](replay/Ω复算说明.md#固定味系数时全谱方差的精确最小值) · [证书](replay/ch39-sharp-gauge-flavor-variance.py)

保持 11431 的规范均值且通过四项 CKM，若 11431 自身权重为零，全谱混合的相对标准差至少为 **8.2462%**。一个四零点分布只需 **8.2704%** 以内。若标准差至多为 1%，11431 必占 48.60% 以上。[书面证明](replay/Ω复算说明.md#给定规范均值与四项味读数时的全谱方差界) · [区间复算](replay/ch39-gauge-flavor-variance.py)

允许整个低能输入盒中的任一制备，若同一单个真实零点同时通过左弱、颜色两项绝对规范匹配及四项既定 CKM 读数，编号只能为 **11431**。两条电流先给出必要编号范围 8952 至 14578，逐个核验其中的 5627 枚时，其余每枚至少一项味误差超过容差的 1.79846 倍。原制备词给出一组可行输入。[联合筛选证明](replay/Ω复算说明.md#整个低能输入盒上的纯态联合筛选) · [区间证书](replay/ch39-joint-pure-gauge-flavor.py)

若允许混合，只要求规范靶值的均值相同，第 1 与 79545 枚零点的双点分布可在每个尺度上精确重现 11431 的规范均值，同时通过四项 CKM 容差。11431 权重为零，规范靶值的方差超过其均值平方的 516689 倍。[均值反例](replay/ch39-gauge-mean-flavor-counterexamples.py)

把全部权重放在单个真实零点上，第 **79545** 与 **97370** 枚各自通过全部四项 CKM 容差。将四个既定味系数各自放宽 $\pm2^{-28}$，两枚的最大误差仍分别低于相应容差的 77.3225% 与 83.1528%。[纯态区间证书](replay/ch39-high-pure-flavor-counterexamples.py)

放开编号窗后，仅用第 6、50 枚真实正零点便可满足同样四项味读数。前 49 枚的任意混合都由一个仿射不等式排除，故首次可行前缀恰为 50。[有限反例与条件等分布推论](replay/Ω复算说明.md#放开编号窗后首个可行的味混合前缀) · [区间证书](replay/ch39-first-flavor-prefix.py)

直接在第 10815 至 12092 枚真实正零点高度上计算解析壳响应，四项混合味读数给出精确最低占比 **46.7541186156712…%**，唯一取等分布仍支撑在 11431、11831、11032、11432。[真实零点上的复算](replay/ch39-sharp-zero-flavor-weight.py)

对同一 1278 组钟码的任意混合，四项 CKM 的闭容差将 11431 最低权重精确确定为 **46.7530670565932…%**。唯一取等分布只用 11431、11831、11032、11432 四个编号。[完整下界与取等证明](replay/Ω复算说明.md#混合味读数的精确最低权重与唯一取等分布) · [符号与区间证书](replay/ch39-sharp-flavor-pivot-weight.py)

在 1278 组给定钟码上允许任意编号混合，用同一有理味操作读四项 CKM，11431 权重必须大于 46.716%。一个权重 47.0383% 的四编号混合已可通过全部容差。[占比下界与反例](replay/Ω复算说明.md#混合编号的四项味读数给出的-11431-最低占比) · [有理证书](replay/ch39-mixed-flavor-pivot-weight.py)

把 33 份端口的分类表也固定为同一张，仅更换 128 字母制备词，两组仍分别得到 11431、23226 次与 11618、23555 次。这给出书中容差下零点编号的输入依赖反例。[同表双词证书](replay/ch39-common-readout-pivots.py)

对两组同样通过书中低能容差的 128 字母输入及其端口分类，在同一物理标尺和一般矩阵动力学下分别选出 **11431、23226 次** 与 **11618、23555 次**，两组均为正取向。原词按 11431 的匹配输入合成。独立确定输入仍开放。[双输入比较](replay/Ω复算说明.md#同一动力学在两组低能输入上选出不同零点) · [复算](replay/ch39-alternate-matrix-pivot.py)

在同一量子模型的顶点规范单态热迹中，固定 11431，错次数或测得非正取向的联合概率小于 $e^{-34000}$。取向通过对量子本征态的空间加权估计控制。[单态投影与取向证明](replay/Ω复算说明.md#规范单态热迹中的量子取向) · [区间证书](replay/ch39-quantum-singlet-orientation.py)

取 $\hbar\Omega=M$，三个中介在原半径窗取 Dirichlet 动能。固定 11431，将全部九个矩阵和三条链内振子同时量子化，原中温窗的错长度热占比小于 $e^{-34000}$。[量子热迹与波包下界](replay/Ω复算说明.md#九个矩阵与链内振子同时量子化时的计次权重) · [复算](replay/ch39-quantum-messenger-lengths.py)

将六条原路径矩阵边也放开，在整个无界边空间上作平坦经典积分。固定 11431，在原中温窗中对全部 72 个实矩阵坐标积分后，错长度或非正取向的总概率小于 $e^{-31000}$。[九矩阵热积分](replay/Ω复算说明.md#六条原路径边也参与热涨落时的占比) · [证书](replay/ch39-full-path-thermal-occupation.py)

固定 11431，对三个中介的 24 个实矩阵坐标作平坦经典热积分，所有正整数长度等权。在原中温窗，错误长度或非正取向的总概率小于 $e^{-33000}$。[模型、能隙与体积界](replay/Ω复算说明.md#二十四个实矩阵坐标的经典热积分与计次占比) · [复算证书](replay/ch39-matrix-endpoint-thermal-occupation.py)

在整个二阶矩阵模长窗内，两条守恒电流（左弱、颜色）的绝对读数已唯一确定 11431。结合一般矩阵的能量对齐与目标的三支可行性，对所有正零点、次数和三条矩阵中介共同极小化，仍唯一选出 **11431、23226、正取向**。[全矩阵窗的零点筛选](replay/Ω复算说明.md#两条守恒电流在整个矩阵窗内唯一确定零点编号) · [两电流证书](replay/ch39-two-conserved-current-pivot.py)

固定第 11431 枚零点，三个中介可取归一 Frobenius 模长不超过二的一般复二阶矩阵。投去无迹部分后，竞争构型每单位无迹平方范数至少降低 $0.48R M^4$ 的能量。最低能因而要求共同酉方向，仍选 23226 次与正取向。[一般矩阵证明](replay/Ω复算说明.md#一般二阶矩阵在固定零点上的严格对齐) · [区间证书](replay/ch39-general-messenger-alignment.py)

对任意方阶复矩阵中介 $B$，在 $0<\mu\le2l$ 时可精确消去两条原路径矩阵边。有效能量是 $2l\mu/(2l+\mu)$ 乘各奇异值到 1 的均方偏差，包含原书全部参数窗。[证明与取等构型](replay/Ω复算说明.md#任意复矩阵中介两侧的原路径边可精确消去) · [符号复算](replay/ch39-matrix-messenger-path.py)

在 11431 扇区的约化径向模型中，三条中介还可各自取一个二阶酉矩阵乘模长。最低能迫使三者仅相差模长和标量相位，共享同一酉方向，仍取 23226 次与正取向。[矩阵相位的能量比较](replay/ch39-unitary-messenger-alignment.py)

进一步放开三个中心复场的全部相对相位和模长，保留同一圈处方及 $k=2$，离散极小值仍唯一为 11431、23226 次、正取向。带荷两中介的相对角比 $2\pi/3$ 小 $2.5807\times10^{-5}$ 至 $3.3665\times10^{-5}$ 弧度。[联合极小与角度界](replay/Ω复算说明.md#三个中心复场的相对相位与模长同时自由) · [复算脚本](replay/ch39-free-complex-messengers.py)

三个中介的模长分别在 $[0,2]$ 变化时，沿用给定的三态费米子模型、中心相位与三支规范输入，取闭合强度 $k=2$，中温窗仍唯一选择 11431、23226 次、正取向。第三模长比另外两者都大逾 $1.5\times10^{-5}$。[三模长书面推导](replay/Ω复算说明.md#三个中介模长独立时的零点次数与径向分裂) · [区间证书](replay/ch39-independent-messenger-radii.py)

## 研究关系与当前攻坚

```text
第 39 章的问题：同一套局部球壳动力学能否同时给出相位、质量和规范耦合？
|
+-- 几何路线 [有限构造]
|   19 点贝伦德壳 -> 25 态九阶扩张 -> 对最近邻弦作两次有序比较
|   -> 12 x 4^2 + 12 x 6^2 = 624 个通道 ------------------+
|                                                          |
+-- 算术与阈值路线 [给定一圈模型]                         |
|   第 11485 至 11490 个正零点 -> 六组候选阈值数据        |
|   算术枢轴：前两项时间读数要求高度比 >= 2.75415；六个候选合计 < 1.00034
|   浮动两圈能标 + 四项窗 -> 可匹配编号的唯一最高权 10875
|   -> 用玻色与费米子阈值反演整数增益 --------------------+
|                                                          |
|   两路相交：对 624 通道模型生成的数据，反演得到 K = 624 <-+
|   算术检验：六枚的标准权重约 2.094 ppm；仅放大它们需 > 7982.0667 倍才跨过三节点中心阈值
|   独立读数：任意重配谱权时，偏移 9707 使六枚的总份额至多为 1.44019%
|
+-- 同图检验：让同一批边既传相位，又参与质量传播
|   +-- 相位：平方弦距 <= 56，同球三分之一格可在九步完成轮换
|   +-- 反演：在 19 点响应上读回六个零点编号，五个有理圆分界的最小视界为 22277
|   +-- 单点：从 (11,11,25) 的三步返回振幅读回正零点高度及原壳质量读数
|   +-- 未标定边权：三个旧点足以恢复高度；两点存在精确错配
|   +-- 选择限制：非负闭路实部评分至 69966 步仍将七个相邻零点按编号排序
|   +-- 整图谱顶：固定任意逐边正权与实对角元，对全部正零点按高度严格递增
|   +-- 三态占据：改变一个三角形倍率，可把六个候选分别选为全部正零点上的唯一最大值
|   +-- 保留坐标置换对称及零对角元：调六条对称边的同一幅度也可实现六种选择
|   +-- 原三次弦权：前三本征值之和随正零点高度严格递增，覆盖全部正零点
|   +-- 两个旧点的两步比值标定径向幂指数；2.99 至 3.01 整段均有相同的严格排序
|   +-- 质量：固定原 19 点传播块，接入中转边会严格提高原壳质量读数
|   `-- 待解：哪条局部作用律能同时给出所需相位和质量？
|
+-- 数学攻坚：增广图在原 19 点上的三个时钟响应要多少辅助态？
|   舒尔消元 -> 距离受限的正半定矩阵补全 -> 最小辅助维数
|   +-- 原传播块固定：恰为 38；允许任意距离修正：恰为 19
|   `-- 只许平方弦距 <= 56 的修正：已证 29 <= 最小维数 <= 33
|       +-- 三个固定子块强制零向量，排除秩 9
|       `-- 十四列 Gram 因子满足 153 个远距条目，有收缩存在证书
|   全频：固定旧块需 9 个时钟，可任意改旧块需 10 个，均恢复 38 条可见中转谱线
|   局部旧块：平方弦距 < 512 的截止需 9 个时钟，自 512 起需 10 个
|
`-- 物理攻坚 [开放]：从球壳作用独立导出阈值匹配，并由独立数据选择零点编号。
```

这里的辅助态用于复现增广图的三个完整响应。收紧辅助态数的范围，解决的是局部传播需要多少内部自由度。质量与规范耦合的匹配仍依赖所列物理前提。[阈值反演](replay/ch39-independent-integer-gain.py) · [球壳计数](replay/ch39-intrinsic-shell-comparisons.py) · [局部路径](replay/ch39-local-shell-return.py) · [同图质量障碍](replay/ch39-refined-mass-obstruction.py) · [局部秩界](replay/ch39-local-memory-rank.py)

## 第 39 章的阶段结论

仍将有限径向质量系数取零，取亚普朗克原边标尺 $25000Q_*$、跃迁比 $4\times10^{-5}$。在包含径向一圈力的模型中，三支绝对规范读数与振子自由能同时选择 11431、23226、正取向，允许所有正整数次数与共同模长连续变化。[同一处方的正例](replay/ch39-unretuned-winding-radius.py)

允许三中介的共同模长参与极小化后，未补偿的重费米子径向力排除 23226 次。用完美对齐时的径向斜率固定一次共同质量系数，则所有竞争配置的模长距一不足 $3.948\times10^{-7}$，在中温窗恢复 11431 与 23226。[径向回馈及共同校准](replay/ch39-radial-fermion-feedback.py)

在同一振子与费米子算例中，无量纲温度升至约 0.952152813523625 时，最低能传输次数首次从 23226 变为 92905。约 1.07339423805030 是长链稳定临界温度，该处长度概率的尾部与 $p^{-3}$ 同阶。[温度边界与有限求和证书](replay/ch39-winding-transition-temperature.py)

以三条原谐振链的实际自由能承担计次。在同一能量单位下，先前 $f_e=1000Q_*$ 的三态参数会让 92905 次胜过 23226；保持费米子谱并取 $f_e=10000Q_*$ 的亚普朗克算例，在原中温窗对所有传输次数仍选择 11431、23226 和正取向。[能标、振子自由能与概率界](replay/ch39-physical-winding-cost.py)

在原三态算例的完整尺度窗，三支绝对规范读数对任意端点相位都只容许第 11431 枚正零点。允许所有正整数传输次数时，每次线性代价除以 $M^4$ 落在约 $2.16786\times10^{-26}$ 与 $4.06658\times10^{-20}$ 之间，恰使 23226 唯一最低；两端分别与 92905、23225 次并列。[全编号与全计数证明](replay/ch39-free-winding-cost.py)

在两个右弱极点、每跳一份标量的单循环模型中，同时读取球壳取向和零点相位，并禁止四次及以下的直接算术读数，最少需要七个矢量型味标签。17 个规范单态的构造达到此数，三支绝对规范残差小于 $1.487\times10^{-7}$。两个极点的一圈系数分别为 $-4/3$ 与零。[下界与达到例](replay/ch39-seven-clock-labels.py)

赋予算术输入电荷一，取阶 23226 的循环群，先用 18 个规范单态生成 3318 次相位，再沿九态费米子环读取七次。所有次数至多六的允许标量算符在理想时钟上均与零点相位无关；在所列纹理和热窗内仍选出 11431，并通过三支绝对规范读数。两个极点的一圈系数为零和 $4/3$。[循环群保护与质量矩](replay/ch39-discrete-clock-charge.py)

若五态环的主质量全来自两条弱中介，原质量比与微扰窗迫使原边标尺超过书中普朗克标尺的 10.675 倍。改用三个矢量型标签的裸质量，在两条带荷 Yukawa 均低于 0.941 的亚普朗克算例上，零点选择与三支绝对规范读数可以同时达标。一个允许的三次标量接触在系数约为裸质量的 2.24% 时即可反转 11431 与 1144 的中心能序。[矢量型三角形与接触检验](replay/ch39-vectorlike-triangle.py)

对第 11431 枚零点的原 128 字母规范输入，加入配平的五份费米子在 1 TeV 减法的一圈欧氏阈值。匹配尺度可在原窗内浮动，质量标尺 $M\le33Q_*$ 全部被排除；$M=42Q_*$ 的三支绝对读数通过原窗，其中 $Q_*$ 是原匹配能标。[三支绝对读数的区间证书](replay/ch39-fermion-absolute-matching.py)

在 Pati–Salam 公共中心商中用五份双双态与颜色六重态补全味环。将两扇区的逐边质量幅度配平时，11431 中心取向在任意两处欧氏尺度之间对三支逆精细结构常数差的一圈额外贡献小于 $1.811\times10^{-11}$。全部阈值开启后，五份新物质给 $5\alpha_1^{-1}-3\alpha_2^{-1}-2\alpha_3^{-1}$ 的两圈额外斜率为 $200(g_2^2+g_3^2)/(32\pi^3)$。[完整表示与规范阈值](replay/ch39-quotient-fermion-thresholds.py)

改用零点自然参考权，1144 的先验约为 11431 的 49 倍。要让目标联合态压过它，任一二元乘法链的无量纲刚度总和必须大于 $1.3790\times10^{18}$。在固定模长的五态费米子模型中，一组明确的有限参数使所有含目标前缀上的错配概率都小于 $10^{-51}$。[必要界与充分证书](replay/ch39-fermion-arithmetic-prior.py)

把第 23226 次相位分解为 22 个规范单态的二进制乘法，在左极点增加一个矢量型双态即可接入费米子循环。固定模长并取相同编号先验，任意有限正刚度下，经典最低能与正温角积分都保留 11431 第一、1144 第二。共同刚度与热能之比为一时，端点第一谐波的传递比已小于 $10^{-30969}$。[角积分证明与复算](replay/ch39-neutral-fermion-phase-register.py)

四份弱双态沿指定的保定向实循环耦合时，把第 23226 次零点相位接入一条跃迁，其有限一圈真空能在全部正零点中唯一选择 11431，第二位是 1144。等幅模型四个质量各有 1 ppm 误差仍足以区分两者及其余候选。改用普通置换并在每跳各接一次相位就会选出第一枚正零点。[行列式、全谱与误差复算](replay/ch39-fermion-cycle-selection.py)

用 23226 份双态将同一输入逐跳实现，保留能量排序。等幅时前两位能差在 $7.95\times10^{-28}M^4$ 与 $3.181\times10^{-27}M^4$ 之间。全部阈值开启后，单个极点的弱耦合小于约 0.066575 才能在一圈下再运行一个数量级。[长环能差和规范跑动](replay/ch39-charged-fermion-winding.py)

在双基本中介连接同一对弱站点、背景为酉矩阵的标量倍时，弱矢量谱只读出两个中介的相对伴随旋转。对齐时有三个零质量矢量，相对旋转非平凡时只余一个。各中介的独立整体相位在质量矩阵中精确相消，所以两种共轭的三次单位根取向给出相同的纯规范一圈有效势。[六阶特征多项式与有理圆复算](replay/ch39-parallel-messenger-spectrum.py)

四维三中介模型的一圈规范涨落会在同一极点的不同原始路径之间产生独立的四次耦合；其纯规范源为 $9g_i^4/(64\pi^2)$。例如起点 $g_i=0.1$ 时，一个自然对数单位内该源的积分约为 $1.424\times10^{-6}$。因此原列的四次系数族在一圈跑动下不能封闭。[跨路径门户与一圈检验](replay/ch39-weak-messenger-gauge-portals.py)

给每条两边路径一份带荷矩阵中介，可把标量势降到最高四次，内部计次仍只用中性场。固定中介约束系数为 8，经典矩阵极小值与链振子热权仍选择 11431 和 23226。此实现若同时要求树级质量比偏差至多 1 ppb 及所列标量接触分波微扰条件，则势的无量纲总耦合必须小于 $1.26\times10^{-17}$。[四次中介模型及代价](replay/ch39-quartic-weak-messengers.py)

取闭环内积为中性链端点，再加入一个非负多项式接触项，整个局部作用在等边真空处光滑。给定非阿贝尔量子窗及十四顶点单态条件，错配概率小于 $e^{-13500}+e^{-790000}$。中性链不增加树级弱矢量质量，在 11431 处的极点差/叶差质量比相对原标量真空变动小于 $2\times10^{-15}$。[多项式接触与量子热迹](replay/ch39-polynomial-singlet-clock.py)

每对相邻路径的矩阵差能可由一条复规范单态链精确实现。其两端按范数平方和及闭环内积作标量谱因子分解。原非阿贝尔单态占据界仍成立，链内部对四维弱矢量树级质量及一圈弱 Dynkin 指数的直接贡献均为零。精确标量边界在等模对齐处有可证明的光滑性障碍。[单态链的谱因子分解](replay/ch39-singlet-clock-factorization.py)

若把内部矩阵逐个提升为四维传播的双基本标量，在等动能、等站点耦合下，两极点差模与叶差模的树级质量比为 373.3001473。全部阈值开启后，两个极点站点的一圈系数各为 $69656/3$；要让所有站点的一圈逆耦合在一个数量级内保持为正，树级匹配的对角耦合必须小于 0.0272。[四维矩阵链的质量与跑动](replay/ch39-four-dimensional-matrix-chain.py)

两份弱双基本场的矩阵模型中，对十五条边和全部内部矩阵同时量子化，并在十四个顶点逐点投影到 $SU(2)$ 单态。规定的频率与势系数窗内，偏离 $(11431,23226)$ 的平衡概率小于 $e^{-14000}+e^{-790000}$，目标扇区的规范不变环取向缺额小于 $3\times10^{-10}$。[非阿贝尔单态热迹](replay/ch39-quantum-matrix-weak-shell.py)

在左右两端独立的 $SU(2)$ 作用下，一份实四元数双基本场的交换代数只有实数。按原逐边势把整条链限制在这份表示内，11432 有一个配置严格优于 11431 的所有链长和尺度。两份等价场允许复中心相位；对两项奇异值都设径向势时，原三次单位根取向恢复为规范不变的矩阵环读数。[交换代数、反例与矩阵构造](replay/ch39-nonabelian-phase-carriers.py)

在完整量子热迹上再施加右弱壳各顶点的阿贝尔零电荷条件，四个独立角方向的投影仍保留目标。对 $2\le\kappa/g\le10000$，偏离 11431 和 23226 次的平衡概率小于 $e^{-1423}+e^{-197407}$。这个投影使用标量链的顶点相位对称。[阿贝尔规范投影的区间证书](replay/ch39-quantum-shell-gauss-projection.py)

把六个端点场与全部链内场同时量子化，在无量纲坐标中取相同动能。原温度窗、$2\le\kappa/g\le10000$ 及原算术先验下，完整热迹仍使 $(11431,23226)$ 以外的平衡概率小于 $e^{-1577}+e^{-197561}$。在 $\kappa/g=2$ 时，目标扇区的归一环取向均值大于 $1-2.48\times10^{-11}$。[完整量子链的热迹界](replay/ch39-quantum-endpoint-chain.py)

只取原径向势与路径闭合势，两种等边取向间连续变形的最小最高能恰为 $2lk/(2l+3k)$，其中 $l=\lambda/g,k=\kappa/g$。保留有限端口相位后，零取向切面的最低能也有闭式；两条主要共振上的连续变形最高能已夹在相对宽度小于 0.057% 的区间。[连续取向势垒](replay/ch39-plaquette-orientation-barrier.py)

在正高度输入下，若已知环取负取向，条件平衡几乎全部落在同一枚 11431 和链长 46453，错配概率小于 $e^{-2160}$。正、负取向平衡概率比的自然对数在 139000 至 341000 之间。两条路径各改一条边并同时折半链长，有一个可逆的集体提议能从负取向条件平衡到达正取向目标。[相反取向及其热赔率](replay/ch39-opposite-plaquette-resonance.py)

对右弱环上六个复边场按平面测度作经典热积分后，第 11431 枚正零点和 23226 次的平衡错配概率仍小于 $e^{-3979}+e^{-199963}$。给定该扇区和正高度输入，环取向偏离正向饱和值至少十亿分之一的概率小于 $e^{-4800}$。相反取向的条件平衡初态却有很慢的局部翻转。[端点热积分、取向与翻转界](replay/ch39-classical-endpoint-ensemble.py)

还可从任意初始尺度只作局部 Metropolis 提议。规范能的尺度导数决定两端是否允许迁移，编号步的尺度平移在固定小区间内随机选取。原 1278 个编号及一格初态上，三亿次提议后的错配概率小于 $5\times10^{-20}$。该模型使用给定的尺度步长、力阈值与温度窗。[局部尺度更新与制备界](replay/ch39-scale-force-local-updates.py)

初始尺度可取整个 $[23,33]$。在每次长度或编号更新前，按当前编号的规范能重新抽取一个连续尺度。对原低能窗任一编号及一格初态，180000 次更新、合计至多五百万次尺度抽样试探的末态失败概率小于 $3\times10^{-23}$。这一制备使用条件热浴、四格局部极小联动与原规范输入。[全尺度条件热浴的制备界](replay/ch39-conditional-scale-resonance.py)

共振长度也可由单格自由能比较现场识别。编号移一枚时，只联结两端互为唯一候选的局部极小长度。原窗口内允许链长同时改变四格即可维持相同制备界，三格会断开首个共振之间的路径。判定局部极小所用的每个读数可容许 $30k_BT$ 绝对误差。[有限邻域的复算](replay/ch39-moving-scale-resonance.py)

在原 1278 个编号内，让尺度随编号一起移动，逐项保持算术规范量及链长相对于首个共振的偏移。沿用原规范和热浴输入，从一格链及经校准的初始尺度出发，五类固定提议在 180000 步后的错配概率小于 $3\times10^{-23}$。如果各编号自由选尺度，则每个长度从 1 到 23000 都存在比同长度全部 11431 配置更低的 11430 配置。[尺度、链长与编号的联合跃迁](replay/ch39-moving-scale-resonance.py)

沿用原低能输入，从一格链和 10815 至 12092 内任一编号出发，每一步等概率提议改变编号或链长，再公平选择方向。180000 步后的配置为第 11431 枚正零点、链长 23226 的失败概率小于 $e^{-2100}$。更新规则在全过程固定。证明允许寄存器延伸出初态窗，依赖原规范交点、温度窗与 Metropolis 接受率。[交错更新的区间证书](replay/ch39-interleaved-winding-updates.py)

在第一、第三支规范量的交叉尺度，先保持一格链更新相邻零点，再保持得到的编号更新长度。可从任意有限前缀内的未知编号出发，以有界失败率准备 11431、23226 次。尺度和切换时刻均可在读取目标答案前规定。[两阶段制备及概率界](replay/ch39-gauge-crossing-short-chain.py)

对保持原有限 Gibbs 权且每次只改变一格长度的动力学，从 $p>34839$ 的条件平衡分布出发，$K$ 步内越界概率小于 $K e^{-95000}$。若已固定 11431 并从一格链开始，公平相邻 Metropolis 提议在 92904 步内到达 23226 的失败率小于 $e^{-11000}+92904e^{-40000}$。[局部动力学与初态](replay/ch39-local-winding-metastability.py)

在所列中温窗，对链内振子热求和并积分连续规范尺度后，取原零点参考态统计权与均匀计次权，任意包含目标的有限前缀中，$(11431,23226)$ 以外的平衡占比小于 $e^{-4000}+e^{-199984}$。端点采用经典最低能。[有限前缀热占据率](replay/ch39-thermal-plaquette-occupation.py)

在链振子的归一温度 $k_BT/(\hbar\Omega)$ 从 $1/4$ 到 $1/2$ 的窗口，原规范端口与链自由能仍选择 11431、23226 次。升至 1.1 时，同编号的 92905 次配置已有更低自由能。[有限温度证书](replay/ch39-thermal-winding-length.py)

将三条局部相位链量子化后，链内谐振子的总基态能可承担计次代价。在共同能量零点及明确的单边频率窗中，联合最小值仍为 11431、23226 次。与同编号的两个长度比较还强制最低链激发能小于相位能单位的 $5.875\times10^{-17}$。[有限链基态能与必要软模](replay/ch39-winding-chain-vacuum-energy.py)

把端口重复展开成每步只接相邻点的复场链，精确有效刚度为 $g/p$。这一衰减下，原规范端口与局部势仍能联合选出 11431、23226 次。均匀时间动能会引入最低频率约为单边质量单位 0.00013526 倍的链内模式。[局部链复算](replay/ch39-local-winding-chain.py)

把既有四端口贝伦德壳规范能接入右弱环，共用零点编号，另给每次端口一份线性成本。在已验证的相对能量和成本窗内，对任意正零点、正整数次数及原连续尺度同时极小化，三种引线接法均唯一选出 11431 与 23226 次。结论依赖原低能输入表与规范跑动模型。[联合选择与参数范围](replay/ch39-unit-lead-plaquette-selection.py)

若零点和端口次数都可改变，11431 的 23226 次见证有更短且更低能的竞争者。保持原手征取向时，579 次的 124 已能胜过它；即使限制到旧低能编号窗，22140 次的 10816 仍然胜出。因此依次数非递减的额外代价不能单独选择原见证。[联合选择反例](replay/ch39-joint-winding-counterexamples.py)

若让右弱壳局部势在所有正零点间选取最低能，单次凯莱端口选第 1 枚。重复同一端口时，首次让 11431 成为唯一最低能编号的正整数是 23226；第二名是 1144。证书以 523 个有限相位带覆盖所有有竞争力的正零点。次数由目标反求，壳上独立的计次机制仍开放。[最少重复次数与全谱比较](replay/ch39-first-arithmetic-plaquette-winding.py)

给右弱壳的三条路径加入同一个零点相位，在给定正耦合窗内，两个相反取向分别为全局与局部极小点。用一个共同叶差模质量和两个取向的双极点差模质量可消去未知端口强度。三项质量各给 $10^{-10}$ 相对误差，能在整个耦合窗从全部正零点读回 11431。[双取向反演](replay/ch39-two-chiral-mass-ratios.py)

保留书中坐标轮换和可区别的双极点，把真实正零点的凯莱相位虚部接入右弱壳四次势，可精确选择同一有向三次单位根真空。选定相对耦合后，两类附加矢量质量的比值随零点高度严格递减。在 11431 参考处，每项质量各取 1 ppb 精度足以识别编号。决定耦合强度和编号的独立机制仍开放。[极点与叶差模质量比](replay/ch39-zero-biased-weak-plaquette.py)

右弱壳的 96 个图自同构中有 48 个互换两个共轭真空。若味耦合尊重所有保标记的图对称，只标一条定向族荷边仍强制味 CP 奇不变量为零。给两条各自可辨的定向边后，105 种边对中有 48 种消去这种广义 CP 对称。[边标记与广义 CP](replay/ch39-plaquette-generalized-cp.py)

14 点右弱贝伦德壳有三个四边环。用三条等长路径的实四次势，可在真空固定一对共轭的三次单位根相位。对实系数味顶点，至多三份链时 CP 不变量为零；四份链即可构造 $\det[H_u,H_d]=\pm120i\sqrt3$。若有效系数自由，任意正质量与 CKM 矩阵都能实现，绝对味数据和真空取向仍待选择。[四边环与味不变量](replay/ch39-shell-plaquette-flavour.py)

对完整三代 Pati–Salam 物质，在原三种中性电荷中，只有族荷能在破缺前作为对易的壳边差规范荷。含右手中微子的 $(1,1,-2)$ 家族分配通过微扰反常检验。双双态在附加群中取中性时，同代及前两代之间的五个 Yukawa 元素直接允许，其余四个各需至少三份单位边链，跨块味系数仍为自由输入。[物质电荷与链插入](replay/ch39-quiver-family-dipole.py)

给附加矢量采用原贝伦德壳颜色层或右弱层的单位边差作用，并让电流只接场值差时，两层最低可见质量在三组标定中分别超过 $4.395M_3,3.986M_3$。这给出了上一节 $2M_3$ 下限的一种局部来源。颜色层删去任一单边仍满足下限；右弱层任一单边保留原刚度的 12.45% 即足够。[贝伦德壳局部谱证书](replay/ch39-shell-vector-gap.py)

两处各七个极化轻子绝对率与两座右弱带荷质量各给 $10^{-11}$ 相对误差、颜色三重态质量给 $10^{-7}$ 时，在规定的极化与任意多个质量至少为 $2M_3$ 的直接正矢量中，三组参考数据都只容许 11431。[有限精度全编号检验](replay/ch39-noisy-direct-vector-gap.py)

在两处精确的完整交换及两座带荷质量、颜色三重态质量下，任意多个质量至少为 $2M_3$ 的普通正矢量均无法让其他正零点伪装成 11431。对下邻 11430，新增矢量的质量下限可以达到 $0.640M_3$，达到 $0.644M_3$ 已不可能。[全部编号的谱隙界](replay/ch39-direct-vector-gap.py)

在两个动量共用超荷时，各处秩至多一的未知直接修正即使改变方向，也不能伪装三组数据的编号。在精确的带荷与三重态质量下，11430 要同时重现两处完整中性交换，恰需三个具有固定电流的普通正矢量。一个达到下界的构造给出质量约为颜色三重态的 0.637、4.62、196 倍。[正矢量的最小数目](replay/ch39-three-direct-vectors.py)

允许一条未知固定电流方向、强度在两个动量任意变化的直接接触时，两处各七个绝对轻子率仍能读回 11431。三组模拟的错误编号在两处要求的右弱／颜色电流坐标比区间，间距均超过 0.0130。证书使用已知轻场与三重态极化，电流率和两座带荷质量各给 $10^{-11}$ 相对误差。[有限精度证书](replay/ch39-noisy-contact-direction.py)

在带荷几何固定时，一项正的有限接触就能让 11430 在减法点精确重现 11431 的全部中性电流交换和原带荷、带色质量。所需电流方向唯一，由两张球壳图在该动量的传播决定。到 $5/3$ 倍平方动量时这个方向已改变，因此同一固定方向不能在两点同时伪装完整矩阵。[完整矩阵与唯一方向](replay/ch39-contact-current-direction.py)

在减法点再测一项带荷左弱散射，可消去共同的左弱三重态交换。在三项弹性率与该带荷率各取 1 ppb 独立误差、共用 20 ppm 标定且剩余左左振幅误差不超过 $10^{-9}$ 时，加两项右弱质量仍可识别 11431。若允许独立的左手单态四轻子接触项，11430 或 11432 只需将左左振幅移动约 $+29$ 或 $-16$ ppb 即可精确重现四率。[带荷校准与局域反例](replay/ch39-left-weak-scattering-match.py)

在减法点作绝对标定后，只用电子与 μ 子的三个极化率和前两座右弱带荷质量，即可从全部正零点读回三组模型数据的生成编号 11431。三率的独立误差为 1 ppb，共同率标定为 20 ppm，两项质量各 $10^{-10}$。任删一率，两个相邻编号均能精确重现其余数据。该结论依赖规定的有限匹配和约化散射率。[单动量反演与反例](replay/Ω复算说明.md#单个减法点上的绝对电子与-μ-子散射率)

在单一中性类空交换与手征分辨假设下，每个动量取七个带电轻子散射率，即可恢复振幅符号及完整交换矩阵。在三组参考数据与指定八通道内，七项是各动量重建的最小共同数目。一项需要左右手 τ 电流相互散射。三个动量各取 $10^{-14},10^{-9},10^{-9}$ 的率相对误差，配合原三项质量，在原有隙混合正谱模型中均只容许生成编号 11431。[约化率与符号证明](replay/Ω复算说明.md#从极化带电轻子的约化散射率读回零点)

模型已有的轻夸克和轻子也能读回中性电流。四个分代轻子读数单独不能确定族流；在其上添加两个夸克通道的 15 种选法中，14 种可重建完整交换矩阵。也可用四个三代平均加两个分代夸克。对后一方案，三处电流读数分别取 $2\times10^{-14},5\times10^{-9},5\times10^{-9}$ 相对误差，另测三项质量，均可在原有隙混合正谱模型中唯一识别三组参考数据的生成编号 11431。实验分离这些手征电流仍开放。[推导与复算](replay/Ω复算说明.md#用模型已有的轻夸克与轻子读回中性电流)

整数源 9、10 的原始荷各自需要至少 9100、12320 维的完整 Pati–Salam 公共中心商表示。若按二次型恒等式重建其交换，全部所需方向都可用六个色单态、电中性权测量，每个来自维数至多 8 的表示。用于重建的原始读数各给 0.5 ppm 足够，另保留减法点形状校准、两处族流与三项质量的原精度。[表示下界与中性源重建](replay/Ω复算说明.md#识别源的完整表示与小表示重建)

在有理动量协议中，令第二处混合电流为 $(1,0,0)+n(3,-1,2)$。对全部非负整数，恰有 $n=9,10$ 能在三组参考数据中唯一识别 11431。其余每个整数均有 11430 的单谱原子反例。[整数分类与正谱反例](replay/Ω复算说明.md#一个颜色源叠加若干希格斯方向时哪些整数可以识别零点)

在共同的有理平方动量上，用第一座右弱带荷质量、两项带色质量、减法点的两个电流比校准几何与超荷。再读两个动量处的族流与第二处一个混合源，在允许重配中性图和任意有隙混合正谱时，三组均从全部正零点中唯一识别 11431。三项质量各给 $10^{-11}$ 相对误差。[校准精度与全部编号证书](replay/Ω复算说明.md#在共同有理动量用带荷与带色谱校准中性图)

允许重配中性参数并加入任意方向的正动能局部矢量。如果最轻联合可见中性质量测至 0.1 ppb、第一处族流测至 20 ppb，且颜色三重态质量落在参考值的 9.36 ppm 内，三组均排除第 11432 枚及以上全部正零点。这里沿用 $2M_3$ 谱隙。[三重态质量的逐项锐界](replay/Ω复算说明.md#三重态质量对全部上方编号的锐界)

若所有新增局部矢量只与族流混合，允许重配两个中性图参数且保留两座原中性质量及其次序，11430 在第一项族流通过 20 ppb 时，第二项必高于参考 100 ppb 以上。两处共振还强制非零混合降低颜色三重态质量。[两点插值与三重态质量界](replay/Ω复算说明.md#重配中性图时只接族流的矢量受到两处共振的插值约束)

放开中性图的两个参数，固定起点超荷及带荷谱后，11432 加入两个动能正定的中性矢量，可在三组中精确重现 11431 的两座带荷质量、两座族流可见中性质量及两个欧氏族流读数。其中一个新增模式对三个原电流都暗，三组的颜色三重态质量另有 33.69 至 33.85 ppm 的上移。[局部暗模构造与精确匹配证书](replay/Ω复算说明.md#重配中性图后上邻零点精确重现四个可见质量和两个族流)

固定图与超荷，在有限个正定局部矢量模型中，11423 至 11430 若通过两处 20 ppb 族流读数，第二个全谱中性正质量必下移超过 10 ppm。新增裸质量至少为颜色三重态质量的 2.437 倍时，三种中性电流联合可见的第二座共振也满足这条界。加入其质量读数后，三组都只容许 11431。[共振位移与暗模条件](replay/Ω复算说明.md#两个族流读数迫使第二座中性共振下移)

对新增中性矢量要求局部二次作用的紫外动能正定。当混合谱从两倍颜色三重态质量起，两次各有 20 ppb 误差的族流测量在三组模拟数据中均恰好留下 **11423 至 11431**。八个较低编号都能用单个矢量精确重现中心值。谱起点若达到 4.712 倍颜色三重态质量，三组都只容许 11431。[动能下界与单矢量构造](replay/Ω复算说明.md#正定局部动能下的九个编号与重矢量质量上限)

固定球壳图与起点超荷，允许从两倍颜色三重态质量起的任意混合正谱。只测两个动量处的族流，各给 20 ppb 误差，三组模拟数据分别容许 **486、486、483** 枚正零点。前两组的完整编号区间是 10946 至 11431，第三组是 10949 至 11431。区间内均可精确匹配中心值。[相容编号证书](replay/ch39-two-current-sharp-labels.py)

放开起点超荷，以四个各有 0.1 ppb 误差的共振质量和一个 1 ppm 的减法点电流比校准。两次族流各测至 20 ppb，在第二处再测一个 20 ppm 的混合电流，三组均唯一恢复生成数据的 11431。[质量与超荷校准证书](replay/ch39-calibrated-mixed-current.py)

固定图与起点超荷、允许任意从质量两倍颜色三重态起的混合正矩阵谱时，两处 20 ppb 的族流与第二处两项 50 ppm 的整数系数混合电流读数合在一起，在三组模拟数据中均唯一识别 11431。全部正零点编号均已覆盖。[两个动量的区间证书](replay/Ω复算说明.md#两个动量和四项标量读数排除任意有隙混合谱)

在两项族流读数各通过 20 ppb 的全部最小指数 46 方案中，新增 Dirac 分量的超荷阈值和必须大于 36。在文献 1 TeV 误差盒、零新增 Yukawa 和标准模型子群两圈规范跑动下，三组在各自原标定尺度的超荷读数与 11430 算术目标至少相差 0.3527。对指数 46 与 60 的两个具体谱，即使在已检验能区自由选择尺度和共同目标，仍有正的交汇残差。[超荷阈值与规范交汇复算](replay/Ω复算说明.md#全部最小指数谱的超荷阈值与规范交汇)

在 Pati–Salam 公共中心商、整数族荷、固定图与超荷及完整矢量型 Dirac 物质的模型中，11430 仿真两项各有 20 ppb 误差的 11431 族流读数所需的最小总 Dynkin 指数恰为 46。三组均有达到下界的表示和质量谱。全部新增场开启后，颜色与右弱的一圈跑动系数不能同时为负。指数 60 已有两项精确匹配的例子。[全表示下界与复算](replay/Ω复算说明.md#公共中心商下仿真相邻零点的最小规范指数)

对完整的矢量型 Dirac 多重态，若各分量质量至少为颜色三重态质量、未加权电荷迹在三个中性源上对角，则要让 11430 在两项 20 ppb 读数上仿真 11431，至少一份多重态的最重与最轻分量质量比须大于 28.8。在单连通 Pati–Salam 模型中，包含全部 80 个分量的低能计算给出三个精确解，所用分裂比分别约为 353.21、353.38、354.09。[分裂界、完整表示与跑动](replay/Ω复算说明.md#完整重多重态内必须有多大的质量分裂)

固定两个带色标量质量、整张树级球壳图和起点超荷，第 11430 枚零点配两种整数荷矢量型 Dirac 场仍能精确复制第 11431 枚的两项一圈族流读数。重选两个费米子质量后，三处族流读数均可进入 12.53 ppb 容差。对这对电荷的全部允许质量，通过两项 20 ppb 族流读数时，超荷流读数必高出参考 0.167% 以上。三组参考值均由模型生成。[电荷、质量区间和全域排除](replay/Ω复算说明.md#固定带色质量和超荷后的双费米子反例)

在三组由第 11431 枚正零点生成的参考数据上，允许重新标定球壳的两个中性参数时，第 11430 枚零点配一个只与右弱中性方向混合的局部矢量，可精确保住两座最低可见中性树级质量。两座带荷树级质量也相同。原超荷标定下，两个欧氏族流振幅比的相对差均小于 49 ppb。若超荷取 $g_Y=0.1$，两项差均小于 17 ppb，故四项质量加两个各有 20 ppb 误差的振幅比仍容许两个编号。六个例子的颜色三重态质量均下降 16.9 至 18.0 ppm。[推导与六组误差界](replay/Ω复算说明.md#重新标定中性参数后保住极点的相邻零点反例)

固定球壳参数，前节的局部矢量使最轻中性树级共振质量下降约 5.95 ppm，第二座下降约 12.2%。三组中，任意单一混合中性矢量都无法既保住这两处原极点、又用 11430 复制 11431 的两项原欧氏读数。[极点方程与全方向排除](replay/Ω复算说明.md#局部矢量混合后的两座共振与保极点约束)

一个额外的中性矢量及其局部动能混合可以实现两处族流振幅的 11430 反例。三组例子的完整二次动能正定，构造采用指定的减法与未混合球壳质量输入。[四通道动能与匹配](replay/Ω复算说明.md#正定局部动能实现两个动量的混合谱反例)

对隐藏族流极化的三个对数形状读数，已计算有谱隙正谱拟合的最小最大相对误差。若谱质量至少为最轻中性质量，在十六个允许的有理平方动量中，560 种三点选择的唯一最优组合为 9/8、7/4、3，误差下确界为 0.3728397291%。[对偶界与有限质量见证](replay/Ω复算说明.md#三点极化形状的最小最大相对误差)

对奇数个精确动量，隐藏重谱能达到的最低质量有锐上确界。仅允许有限质量正谱时，等号处也能排除较小编号。还可证明每个测量动量升高都会提高临界质量；给出最小动量间隔后，最靠近减法点的允许网格最有利于这项精确判别。[奇数情形与网格选择](replay/Ω复算说明.md#奇数个动量的端点与测量位置)

对任意偶数个精确动量的完整电流矩阵，可由一个有限 Hankel 广义本征值算出唯一识别编号所需的锐谱隙。等距有理平方动量的 2、4、8 点方案给出的临界谱质量分别为 1.34864439、0.69923539、0.37034939 倍最轻中性共振质量。到达临界值时已有精确混合正谱反例。[有限矩判据与反例](replay/Ω复算说明.md#有限次矩阵读数可排除隐藏谱的精确质量界)

若在两个动量恢复三种中性电流间的完整交换矩阵，取逆后的族流对角元就能消去未知超荷归一。在指定有限图与一次减法下，任意混合正矩阵谱只要从质量 2M₃ 起，就不能把三组 11431 模拟数据伪装成其他编号。普通矩阵条目反演的已验证充分精度很高。[矩阵反演与精度界](replay/Ω复算说明.md#完整电流矩阵怎样消去超荷与重谱混合)

允许新增重态同时与超荷和族流有谱重叠时，第 11430 枚零点可以精确复制 11431 的两个族流振幅比。三组均只需一个质量为四倍颜色三重态质量的正矩阵谱原子，四个树级质量与起点超荷相同。[解析反例](replay/Ω复算说明.md#一个混合矩阵谱原子可以复制两个动量)

在两个不同欧氏动量读取族流交换，能排除上节的单点反例以及任意只向族流贡献非负谱权、谱起点至少为两倍颜色三重态质量的新增极化。给四个质量各 0.1 ppb、两个归一振幅比各 20 ppb 独立误差，三组模拟数据在指定模型中都只容许第 11431 枚正零点。[谱积分约束与全编号检验](replay/Ω复算说明.md#两个动量能否排除任意正谱的重族流背景)

原模型已有的颜色三重态在阈值下也使单个欧氏振幅比移动 27.45 ppm 左右。计入它的有限动量极化后，固定重谱仍可识别 11431。若另允许一个只带单位族荷的矢量型 Dirac 单态，11430 在同样四个树级质量和同一超荷下能精确复制这个振幅比；三组所需单态质量约为三重态质量的 3.14 倍。[有限质量积分与相邻反例](replay/Ω复算说明.md#阈值下的有限极化和相邻零点的重单态反例)

在最轻中性质量处，其余共振贡献约 9.3% 的树级欧氏族流交换。用整张球壳图保留全部中性树级交换，并在三个电流之间加入轻场的一圈对数极化；在给定匹配与三组模拟数据中，四个质量各有 0.1 ppb 误差、一个欧氏振幅比有 1 ppm 误差且起点超荷耦合不超过一时，仍只容许编号 11431。[全图传播子的推导](replay/Ω复算说明.md#把整座中性塔与三种电流的极化同时计入)

在首个中性阈值与颜色三重态之间，取同一无迹轻子族流在三个能量的归一读数。给定已测四个质量，两个跑动比值可在一圈动能混合模型中恢复绝对站点耦合和超荷耦合。三组模拟数据的每个比值取 0.25 ppm 误差时，都只容许 11431。[能量依赖与复算](replay/Ω复算说明.md#由两个能量间隔的相对族流强度识别零点)

在树级球壳图上，全部可见右弱带荷质量、中性族流极点和两份带色标量质量容许任意正零点编号。两条带荷与两条中性质量确定两种耦合之比，一个中性共振到带电轻子的部分宽度固定绝对耦合。三组模拟数据均恢复 11431，删去第二条中性质量后相邻两枚均有精确解。[推导与反例](replay/Ω复算说明.md#从四个共振质量确定耦合比并分类等谱的零点编号)

在三组重配模型中，第一座带荷共振衰变到夸克的包容部分宽度有约 0.80646% 的一阶 QCD 修正。若直接用树级公式反演，三组模拟数据都会排除生成数据用的第 11431 枚正零点。计入三组共用的辐射因子区间后，在原质量和宽度误差下都可恢复该编号。该检验保留树级极点质量，精度界只覆盖所列一阶模型。[推导与区间](replay/Ω复算说明.md#夸克末态的一阶强相互作用修正)

在同一树级球壳图上，两个可见右弱带荷共振的绝对质量与第一个共振的包容夸克部分宽度比，足以从带荷通道独立识别 11431。再加入最轻中性矢量质量和带电轻子部分宽度比，三组重配数据分别只容许本组顶输入。各质量和宽度比的检验相对半宽分别为十亿分之十和百万分之一。[带荷共振的区间反演](replay/Ω复算说明.md#两个带荷共振的质量与一个夸克部分宽度识别零点)

分别反演右弱阈值延拓后的三组模拟数据。六个动量上的五个归一响应比各有十亿分之一相对误差，带电轻子部分宽度比有百万分之十相对误差时，每组分别选回 11431 和本组的顶输入。六种交叉指派均在全尺度被排除。[三组数据与顶轨道识别](replay/Ω复算说明.md#三组重新匹配的六点读数各自识别哪一种顶轨道)

在延拓到右弱带荷矢量的模型中，允许每种顶输入独立重定两份重质量后，三组各 80 张表都有 11431 匹配基态。三重态分别需在所给见证中提高约 0.79% 至 0.94%。在同一外部动量 $p_E=Q_0$，三组的归一族流读数比旧参考低约 1.28% 至 1.89%。[重新匹配与可区分的读数](replay/Ω复算说明.md#延拓至右弱矢量后的三组重新匹配与可区分读数)

把新增中性跑动从颜色三重态继续到第一座右弱带荷矢量，原六点读数及轻子宽度所允许的 240 张表全部失配。右弱矢量质量约为三重态的 2.082 倍。任何表、任何允许尺度和任何共同数值，三支的最大残差均大于 $8.3708\\times10^{-6}$，超过容差 17 倍。此前的 80 张匹配只在新增中性项截至三重态的截断中成立。更高能段的重矢量匹配仍待计算。[下一带荷阈值与全尺度排除](replay/Ω复算说明.md#从颜色三重态继续跑动到第一座右弱带荷矢量)

在首个中性能段把超荷和族矢量的阿贝尔动能混合计入后，轻场使三项中性电流耦合在到达三重态前增加约 1.13% 至 1.22%。固定中心质量时，全部 80 张高顶表仍通过 11431 的基态匹配；放开六点数据和轻子宽度误差后，其余 160 张仍被排除。[动能混合与联合检验](replay/Ω复算说明.md#第一中性能段的阿贝尔动能混合)

把六个有限动量的观测误差和首个中性能段的味跑动同时计入，所有相容模型中，只要实现规范匹配，黎曼正零点编号必须为 11431，顶 Yukawa 输入必须为 0.86316456。中心读数下八十张表均有匹配见证。参考读数均由模型生成。[联合区间检验](replay/Ω复算说明.md#在整个六点读数误差盒上加入中性味跑动)

在最轻中性矢量与颜色三重态之间，加入中性矢量对 Yukawa 跑动的一圈规范项及其对规范交汇的反馈。固定已匹配的两份重质量，240 张表中仍恰有 80 张选择 11431，全部给出顶输入 0.86316456。结论覆盖任意味基取向，限于这段冻结矢量耦合的截断。[味跑动与全表分类](replay/Ω复算说明.md#第一中性能段的味跑动与全部顶轨道)

在固定球壳图与独立动量单位时，测零动量和五个正动量的族流响应，再测带电轻子部分宽度比，即可在树级模型中同时识别绝对标尺、零点编号与顶轨道。五个归一响应比各有十亿分之一相对误差，宽度比有百万分之十相对误差时，只余 11431，标尺对数误差小于 $3.233\\times10^{-8}$。读数的差商直接排除了任意过大或过小的模型标尺。[六点数据与全域证明](replay/Ω复算说明.md#六个有限动量与一个带电轻子部分宽度)

若动量单位已知、电流绝对幅度未知，可测最轻中性重矢量衰变到全部带电轻子对的部分宽度。该宽度与质量之比的模型参考值约为 0.009002413694，求和消除了未知的轻子味基取向。四个归一形状系数各有十亿分之一相对误差、宽度比有百万分之十相对误差时，仍只容许 11431 与顶输入 0.86316456。[轻子宽度与形状反演](replay/Ω复算说明.md#用带电轻子部分宽度消除电流归一简并)

在已知图、连接质量比和独立动量与电流单位时，族流逆响应的二、三、四阶低动量系数唯一确定未知质量标尺和算术目标。参考系数各有十亿分之十的相对误差仍只容许 11431，再加零阶与一阶可排除另两种顶轨道。若只记录按同一标尺归一的四点，读数各有十亿分之二十误差时，标尺向下偏移百万分之 24.30562 已容许 11432。幅度归一未知时存在重现全部动量的相邻编号反例。[四点标尺容差](replay/Ω复算说明.md#动量标尺误差与四点编号判据) · [独立单位下的反演与反例](replay/Ω复算说明.md#由族流响应的低动量系数恢复未知质量标尺)

以各读数相同的相对半宽放宽四点试验，第一个能与 11431 混淆的编号是 11432，临界值介于 36.19224668 和 36.19224670 ppb。另一侧 11430 要到约 67.19390530 ppb 才能重现允许的数据。两个临界值是指定模型和绝对标尺下整个读数盒的极值。[精度极限的推导与复算](replay/Ω复算说明.md#四个读数首次容许相邻编号的误差)

在已知球壳图、连接质量单位和绝对动量标尺时，同时放开站点耦合和族耦合，四个树级中性族流读数仍可识别算术编号。每点在参考值附近允许 20 ppb 相对误差，只有第 11431 枚正零点与读数相容。任意删去一点，相邻的 11430 和 11432 都有复现其余三个精确读数的正质量解。参考数据由校准模型生成。[四点反演与八个三点见证](replay/Ω复算说明.md#由四个族流读数识别零点编号)

在已知图、站点耦合和绝对动量标尺时，三个欧氏族流读数可独立恢复颜色三重态和八重态的质量，以及族规范耦合。若模型生成的三个读数各允许 20 ppb 相对误差，它们仍能与 11431 的规范匹配一起排除两种较低顶输入。这是对树级交换核的判据。[三点反演与精度证书](replay/Ω复算说明.md#由三个中性族流读数反演带色阈值)

独立允许三重态和八重态的质量对数误差各至多 0.00082，校准尺度对数误差至多 0.001，若匹配 11431 则顶耦合必须为 0.86316456。质量对数半宽达到 0.00096452 时，已有一组质量可让顶耦合 0.85892379 的八十张表全部恢复匹配。[两组精度下界与反例](replay/Ω复算说明.md#用带色阈值区分三种顶轨道需要怎样的质量精度)

对十九步词的 240 张低能味表，固定已重新匹配的两份带色质量时，恰有 80 张匹配，顶轨道唯一，另 160 张对任意共同实数均过不了规范容差。若允许两质量随顶轨道分别改变至多 0.1440% 与 0.0671%，全部 240 张又各有 11431 匹配基态。[味轨道分类与阈值依赖](replay/Ω复算说明.md#固定两份带色质量后有多少张味表仍能交汇)

把最轻中性矢量至第一三重态的完整轻场规范对数纳入后，三重态质量提高 0.16499%，八重态质量降低 0.03241% 以内，即有新的 11431 匹配基态。相应中性矢量和电流均按新质量重新求得，三支试探残差小于 $4.54\times10^{-8}$。[阈值调节与基态复算](replay/Ω复算说明.md#计入首个中性矢量能段后重新匹配基态)

若族耦合等于站点耦合，最轻中性重矢量到第一三重态之间，全部标准模型轻场电流给出的两圈规范对数可逐项计算。固定原带色阈值，把这一项加入原轨迹，即使自由调整匹配尺度和共同目标，最小最大残差仍大于 $8.07\times10^{-7}$，超过原容差。其它两圈项与味阈值有待合计。[最轻矢量的完整轻场电流](replay/Ω复算说明.md#最轻中性矢量的完整轻场电流与规范交汇)

在共用四次系数的模型中，最轻中性矢量承担零动量族流交换的 95.04329% 以上。若额外族耦合等于站点耦合，仅它的纯族费米子两圈首项对数，在允许共同目标移位后仍产生 $2.3152\times10^{-6}$ 的最大偏移。其余重场和味跑动的合计效应仍待确定。[极点留数与两圈首项](replay/Ω复算说明.md#轻中性矢量承担多少味改变电流)

若负责站点破缺、伴随分裂及单态赋质量的四项势共用系数，原来的两份低阈值和完整带荷一圈匹配唯一要求 $\lambda/g^2\simeq0.558886625$。此时任意非零的额外族规范耦合都给出一个质量小于 $0.572893M_3$ 的中性矢量。该质量界使用完整站点图的预解式。[共用系数与中性矢量上界](replay/Ω复算说明.md#共用四次系数时的两份低阈值与中性矢量)

在三层球壳图的公共站点放入破缺 Pati–Salam 的两个凝聚场，可以一次匹配到标准模型。给定树级势后，恰有两组正真空模长使新增带荷矢量和标量的一圈阈值在原试探尺度保留三支规范比例，两者都保持重子数模三。较低的伴随阈值和味输入继续沿用已标定的取值。[全带荷谱、行列式与两根证明](replay/Ω复算说明.md#从球壳积群一次匹配到标准模型)

在十九点贝伦德壳的极点增加一个状态，就能把三种规范群的 $15,16,14$ 个副本布置在置换不变的连通子图上。在各自最短弦距和等权连接条件下，128 种图组合中有六种以最小的质量对数分裂保留一圈匹配比例。共同标量质量为矢量质量单位 $gv$ 的 2.957134 倍。点数由目标指数给定，后续 Pati–Salam 破缺的重场阈值仍待合入。[有限球壳图与一圈阈值](replay/Ω复算说明.md#贝伦德壳上的对角规范群与一圈阈值)

两个等耦合 $SU(21)$ 因子可给出所需树级指数，但若由基本标量把两边颜色破缺至同一个 $SU(4)$，至少一侧的标量指标为 2415 或更高。二次外幂与二次对称幂组成的混合表示恰能达到 2415。由此该侧单圈规范系数至少为 728。这对在匹配处直接开启整套重场的弱耦合解释给出限制。[表示枚举和颜色配对](replay/Ω复算说明.md#双因子最小嵌入中的颜色破缺标量)

在分裂伴随模型的试探交点，若用一个简单紧群经 Pati–Salam 直接作正则树级匹配，且容纳左手弱双重态，则高群的伴随圈参数必超过 1.18226。两个等耦合的 $SU(21)$ 因子可以实现相同的嵌入指数比，使两项圈参数均小于 0.60556。两因子的破缺谱与有限阈值仍待求出。[指数下界、嵌入与证明](replay/Ω复算说明.md#带权规范交汇能否来自一个简单紧群)

在同一个分裂伴随模型的第 11431 枚正零点上，19 步词的十二项文献输入可以与四项同尺度文献 CKM 读数同时成立。原四个味系数只须把最后一个整数分子减七，这是总改变量唯一最小的修订。四项角度在所查 1278 枚中仅该编号通过。三种球壳引线还给出同一组无迹原始族荷 $(1,1,-2)$。把它延拓为提升壳上的守恒生成元，最少要连接相隔四条图边的点。阈值、味读数标定及该荷的规范化为实际相互作用仍是物理输入。[十六项匹配与味改变下界](replay/Ω复算说明.md#在同一分裂阈值基态上加入四项文献味混合读数) · [族荷的精确作用范围](replay/ch39-shell-family-charge-range.py)

在第 11431 枚零点的分裂伴随阈值模型中，可以同时实现重子数模三守恒。给三代 Pati–Salam 多重态附加荷 $(1,1,-2)$，指定凝聚后所有轻场算符满足 $\Delta B\in3\mathbb Z$，且允许完整的味矩阵。仅有 Pati–Salam 规范对称时，相同谱也容许非零的六维 $QQQL$ 算符。额外规范对称、真空和重场解耦是构造输入。[推导与整数证书](replay/Ω复算说明.md#分裂伴随阈值能否与重子数模三共存)

同一条范数五四元数词可以给出全部十二个文献窗内的低能耦合，并在分裂实伴随阈值下产生第 11431 枚零点的匹配基态。单词进入三个规范边际窗最少需 **19 步**。在该最短深度，若九个 Yukawa 与共同参考各用一个占据轨道，最少需 **46 份记录**，可行端口分布与参考轨道各唯一。所给阶段质量和粒子轨道按数据选取。[十二项共同制备、极小性和全尺度证书](replay/Ω复算说明.md#同一条最短词制备十二项文献窗内输入)

若带色三重态属于一个实 $SU(4)$ 伴随标量，连同实颜色八重态作两段阈值跑动，文献输入盒内匹配 11431 必须有 $M_8/M_3>4.09$。取质量比 4.704374 已能得到三种引线下的 11431 匹配基态。独立的零真空期望伴随场可在树级势上实现该质量谱。[阈值分裂、Goldstone 方向与伴随势](replay/Ω复算说明.md#完整颜色伴随标量需要多大的质量分裂)

在文献的 1 TeV 边际区间内，只添加一个复标量 $(\mathbf3,\mathbf1)_{2/3}$ 的质量阈值，在规范两圈、味一圈的阶跃模型里即可产生 11431 匹配基态。九项 Yukawa 与前两支规范取表列中心，第三支只下移 0.22 个表列半宽以内。取标量质量约 $4.18551\times10^{13}$ GeV，匹配尺度约 $4.43174\times10^{14}$ GeV。新场的表示与质量是输入，低能源的物理制备仍待解释。[单标量阈值、全混合界和基态证书](replay/Ω复算说明.md#文献输入盒内的单一带色标量阈值)

在文献所报的 1 TeV 十二项边际区间内，此处未加新阈值的跑动模型无法交汇。遍历全部输入与尺度后，针对任意共同实数的最小最大残差介于 0.0010454 和 0.0011101，固定 11431 时介于 0.0038942 和 0.0039547。四词源的弱规范耦合低于文献中心约 17.44 个表列半宽。先前的四词构造与顶耦合反演遵循书中较宽的输入范围。[原表口径、全盒排除与见证](replay/Ω复算说明.md#用文献的边际输入区间检验规范交汇)

同时撤去顶耦合初值范围和零点编号。固定四词规范源、另八项 Yukawa 输入窗与书中的跑动截断，只要三支规范读数在同一尺度能匹配**任意共同实数**，就有 $0.8562<y_t(0)<0.8581$。这个范围来自规范跑动本身。再要求该匹配出现在算术与球壳模型的基态，零点编号必为 11431；38 份单轨道制备仍只允许一个顶轨道与两个参考。[共同目标自由时的全半轴证明](replay/Ω复算说明.md#不指定共同目标时由三支规范交汇联合反演)

把顶夸克初值放宽到全部 $y_t\ge0$，固定四词源的三个规范输入与第 11431 枚正零点，另八项 Yukawa 可在各自原窗内自由变化。三支同时匹配本身即推出 $0.85594<y_t<0.85811$。在 38 份单轨道模型中仍只有一个顶轨道与两个可行参考。证明用比较方程覆盖整个非负半轴，含跑动可能在有限尺度发散的初值。[全非负顶耦合的必要范围](replay/Ω复算说明.md#撤去顶耦合大小先验后的全半轴排除)

在原低能输入盒中，以另外八项 Yukawa 的容差选出可能的共同参考，再要求第 11431 枚零点处的规范匹配。对这组四词源的 38 份单轨道读数，顶夸克必须对应 $(13,5,2)$，共同参考恰剩 $(17,3,2)$ 与 $(18,6,3)$。两种参考都能产生匹配基态，给出的顶耦合约为 0.85771 和 0.85739。推导使用书中顶耦合原有的 1% 取值范围。[反演范围、两个见证与混合条件](replay/Ω复算说明.md#用八项味输入和三支规范读数反推顶夸克轨道)

同一四词源的九项 Yukawa 可以各由一种占据计数读出，再共用一种参考计数。在保持记录交换与三条虚轴置换对称的这类规则中，最少恰需 **38 份记录**。十种不同计数已经同时通过九项输入窗与第 11431 枚零点的三支规范基态检验，逐次重抽和整批固定均成立。[最小记录数、十个计数与区间复算](replay/Ω复算说明.md#每种费米子只取一个占据计数轨道)

仅凭四条已知词及其批次权重，仍有 1110 个依赖壳图平方条目的确定性选词规则给出完全相同的端口统计。增加一个三值图标记并和标量端口作关联，可辨认所构造的分组，也可区分按弦距选词的机制。两种机制对同一归一观测量的预测分别为 0.0471729462 和 0.0471927393。[识别界限与精确预测](replay/Ω复算说明.md#识别平方条目分组所需的额外观测)

从原壳图的单位边直接计算拉普拉斯矩阵 $L_s$，只读取一个整数 $(L_s^2)_{ab}$，可用图自身的极值将 625 个点对分出 $169,312,138,6$ 的重数。给定这四类，43 种端口分布的全部 $43^4$ 种指派中，两种抽样协议各自只允许同一组四条词。它们同时通过 11431 规范基态和九项 Yukawa 的原容差。使用矩阵多项式的一项读数时，次数二最小。只按沿单位边相遇的最少步数分组时，全部 $43^5$ 种指派都失败。[图拉普拉斯分类、唯一选词与相遇步数的排除](replay/Ω复算说明.md#从单位边拉普拉斯的平方条目读出四个分支)

两份 25 态提升壳只读彼此的平方弦距，按 152、632、1376 分四段选词，即可同时实现第 11431 枚正零点的规范匹配和九项 Yukawa。对原 33 次事件表与盒内至多十七步的词库，任何确定性弦距指派至少需要四种端口分布，即使把不相邻的弦距并为一类也如此。每次重抽和整批共用一条词均达到下界。四态指针可用壳的单位边产生唯一基态，谱隙大于 $43/1875$。分界和词仍是构造输入。[弦距下界、四词构造与局部传播](replay/Ω复算说明.md#仅用两壳之间的弦距制备四个端口分布)

两份球壳各选一个局部旋转、再把两者相乘，无法实现已有的六行短词表。盒内至多十七步的 344 个射影四元数有 117992 个互异的非单位有序左商，强制任何在所有点对上都落入词库的乘积至多依赖一份壳。在六种无序径向类别的模型中，五个批次权重还唯一确定各类对应的端口分布。[整数证书与推导](replay/Ω复算说明.md#双壳短词的局部乘积与径向指派)

每批 33 份记录可共用同一对壳点和同一条十七步词，三支规范与九项 Yukawa 仍通过。对这种条件独立的批次源，已知最多五种隐藏端口时，三次联合概率恰能反推五种端口概率与权重；允许任意隐藏分布时需要四次。两次同端口的概率已可区分固定与重抽协议。[复用双壳与源的可识别性](replay/Ω复算说明.md#同一双壳短词源能用多少次端口联合读数识别)

以等幅的 25 态提升壳决定短词分支，一份壳按四种径向距离选词的全部 $43^4$ 种指派均被排除。两份壳的 625 个等权点对按各点距极点的类别形成六组，给定一张六行词表即可使 11431 的基态和九项 Yukawa 同时通过。分支重数由壳几何给出，词表仍为选定输入。[单壳下界与双壳构造](replay/Ω复算说明.md#从提升壳的等幅态选择短词)

按每份记录独立抽取范数五四元数词，若每条词都须落在低能规范盒，能产生 11431 匹配基态和九项 Yukawa 的最小最大词长恰为 **17**。十六步的全部混合均被排除，一条十六步词与两条十七步词按 $97:279:136$ 混合可行。若只约束平均规范输入，用一个空词和三条一步词也能达到原容差。[短词混合的极小深度与两个见证](replay/Ω复算说明.md#在盒内短四元数词之间混合)

要产生同时匹配三支规范读数的基态，三个低能规范输入中至少一个须相对书中中心移动超过 **647.17 ppm**。把最大位移取为 **647.291 ppm**，已有对全部容许味混合及三种单位引线都成立的见证。九个 Yukawa 输入在下界证明中可各自变化 1%。[最小规范位移及具体输入](replay/Ω复算说明.md#低能规范输入离中心至少要移动多少)

对任意给定的盒内低能源，只需在 11431 扇区检验三项规范容差与一个标量驻点方程，两者同时成立即等价于存在规范匹配的基态。若在某一尺度三项 11431 残差均不超过 $3.18\times10^{-7}$，三种单位引线接法各自的唯一全局极小值都通过原容差。[充要条件与统一误差余量](replay/Ω复算说明.md#单一编号上的规范源判据)

对书中整个低能输入盒，三种单位引线接法均满足同一必要条件。若已分辨的基态编号在同一尺度通过三支规范容差 $2^{-21}$，编号只能是 11431。任何其他可匹配编号都被另一尺度的 11431 试探态以超过 $1.53\times10^{-5}$ 的能量差排除。四项夸克味读数则有一组相同参数可让 11431 与 10762 同时通过。[全盒证明与共同味参数](replay/Ω复算说明.md#在整个低能输入盒中同时满足规范匹配与基态选择)

在书中的低能中心输入下，三种接法的全局基态编号已确定。对每个包含 11431 的有限前缀和全部 $23\le L\le33$，每支用一条单位引线只选中 11431，两条和三条均只选中 10762。三种接法的胜者与任何其他编号的能量间隔分别超过 $2.52,1.50,2.07$ 个百万分之一模型能量单位。[中心输入的全编号复算](replay/Ω复算说明.md#低能中心输入下的全编号基态)

用书中三个低能规范中心和九个 Yukawa 中心替换为 11431 标定的源。即使自由选择原范围内的尺度及任意实数共同目标，三支最大误差的最小值仍介于 0.00285 和 0.00293。每支用两条或三条单位引线时，10762 在各自最优尺度上的能量严格低于 11431；一条引线时这两个编号的次序相反。[中心输入、匹配误差与编号反例](replay/Ω复算说明.md#用低能中心输入检验零点选择的可迁移性)

只给归一化算术参考态、第一正零点校准和原尺度增益，512 次有限编号比较可生成算术端口的对角读数，全尺度绝对误差小于 $1.3\times10^{-16}$。这项误差仍允许三种单位引线壳唯一选择 11431。若把同一协议的一位随机结果直接用作端口电压，则 14840 在每个尺度都胜出与 11431 的比较。[相干读出、有限预算与直接采样反例](replay/Ω复算说明.md#从归一化零点参考态读取算术端口)

允许全部 25 个壳场值自由变化，只用普通单位边将四个外部读数接入原壳。算术源接极点，三支规范源各接一、二或三份最近点提升态，三种接法都在全尺度及每个包含 11431 的有限前缀上唯一选择 11431，三支规范残差均小于 $2.6\times10^{-7}$。[有限端口刚度与全尺度证书](replay/Ω复算说明.md#只用单位边连接外部规范源)

在原 25 态提升壳上，将算术目标接至极点，三支规范逆耦合接至最近的三组提升态，每条边赋予场值差的平方的一半。消去 15 个内部变量后，逐编号平方偏差的系数恰为 $21/8$，另有系数 $315/1592$ 的三支两两差平方。这个局部作用在所有有限前缀 $N\ge11431$ 和整个原尺度范围内只选出 11431，最优尺度唯一。四个边界读数的物理接入与边能单位仍为模型输入。[球壳四端口与仿射源反例](replay/Ω复算说明.md#提升球壳上四个端口的局部规范能量)

把匹配尺度放开到原来的 $23\le L\le33$，在所有编号和尺度上同时取最低能。固定原规范源及短弧单态接触，三支逐编号平方偏差的共同系数只要至少为 $1/2$，每个包含 11431 的有限前缀都给出唯一的 11431 基态和唯一经典尺度，后者距 26.81676714125598 小于 $1.55\times10^{-8}$。系数降到 0.0158 或以下时，第 14840 枚零点在一个显式尺度上的能量低于 11431 在任何尺度的能量。[全尺度证明与弱耦合反例](replay/Ω复算说明.md#同时选择匹配尺度和零点编号)

固定原匹配尺度和已标定的三支规范源，若把每支逆耦合到零点目标的偏差平方以单位系数加入能量，则在每个包含 11431 的有限零点前缀中，短弧自旋单态接触都使原取向的 11431 成为唯一基态。无量纲能隙统一大于 $1.86\times10^{-15}$。若规范读数只约束平均值，2994 与 14840 的混合就能精确复现 11431 的平均目标，裸时钟能量还更低。平方能量项的微观来源仍开放。[模型、反例与能隙界](replay/Ω复算说明.md#从平均规范读数到逐编号的规范能量)

去掉规范能窗后，第 873 和 2994 枚正零点的两拍透射均严格超过 11431。RH 下，超过 11431 至少 0.000002 的零点具有正下密度；对只用两相位的时钟和非负秩一接触，扩大全谱截断时最低能隙可任意小。[窗外反例及其密度](replay/Ω复算说明.md#规范能窗以外的两拍透射反例)

两种端口顺序也作等权叠加时，基态精确选中 11431，两种相反取向各占一半。把入射自旋与较短钟弧端点的自旋作一次反对称比较后，唯一基态同时确定编号、顺序和两份取向。原归一化下的无量纲激发能隙约为 1.412×10⁻⁹。[两重最低能与单态比较](replay/Ω复算说明.md#端口顺序也参与叠加时的精确球壳基态)

让两份传播块独立选择正反取向，在同一算术参考态中四种组合等权。从 724 端口入射、804 端口读出时，两拍完整基态测得 11431 且两块均为原取向的概率超过 99.9983%，反向平均份额低于 2.631×10⁻⁶。保留此前舍入的接触强度和公共相位，四项味读数仍通过，三支规范残差均低于 1.216×10⁻⁷。[取向与编号联合选择](replay/Ω复算说明.md#等权两种取向在同一两拍时钟中的竞争)

两份味传播块若含反向复共轭响应，原四个味读数要求其权重小于 1/72。固定按前两个角得到的原标定，反向权重到 1/512 为止仍全段通过，在 1/256 处 CP 相位越界。[取向偏置与对称性排除](replay/Ω复算说明.md#两份味传播块所需的取向偏置)

在两份径向端口、四支路弧接触模型中，前两个混合角正弦各自在原窗口独立变化时，最小公共接触解始终唯一。第三角正弦始终在 0.003746 至 0.003780 之间，CP 相位始终在 1.1436 至 1.1452 弧度之间。两项的极值均由输入矩形的角点取得。[完整输入窗的区间证明](replay/Ω复算说明.md#两角输入整个容差矩形上的唯一最弱接触与相位范围)

将味端口按九态最近组与全壳等幅态的重叠接入两份独立传播块，增益为 18/25。固定一条直通与三条比较支路，用前两个夸克混合角的中心值确定最小公共接触强度及其相位，得到第三角正弦约 0.0037631、CP 相位约 1.1444 弧度，两项均落入书中原窗。一份传播块已被整个味窗排除，接触最小规则则有另一更强分支的反例。[两角标定与其余两项检验](replay/Ω复算说明.md#用两份径向端口和两个夸克混合角检验另外两项读数)

固定两拍基态及两条弧，四个正味系数可以连续实现整个 CP 相位圆，同时精确保持原窗内任意指定的三个角。若把端口增益限制在 0.95 至 1.05，另外三项任取实数也不能同时通过原四个味窗。后一排除覆盖全部重定相及对数绕数。[全相位构造与单位增益检验](replay/Ω复算说明.md#同一两拍基态可实现的-cp-相位与单位端口增益的排除)

两拍基态的三个混合角与 CP 相位同时命中原窗，但其四个平均模方与平均四重积给出的相位半径平方在 0.99998413 至 0.99998414 之间，单个幺正 CKM 要求恰为一。改在生成元上取基态平均，原四个系数就给出窗内的单个幺正作用；64 段独立制备的有限实现与该作用的钻石范数距离小于 7.67×10⁻¹⁰。[第五项味检验与相干实现](replay/Ω复算说明.md#两拍联合匹配的第五项味检验)

把两个先后到达的振幅从极点相干写入九态和十六态两组，每个输入周期只需沿壳边移动两次。距最近邻组超过一步的六个态给出单次移动的反例。构造使用有限路径模式、点内有理反射和固定路由。[局部编码与最少移动数](replay/Ω复算说明.md#把两个相邻时格写入提升球壳的最短局部编码)

在同一个局部双壳中放开输入、输出波形相同的要求，只在第一拍注入，再按最近邻九态和其余十六态的等幅反射读出两拍。第 11431 枚正零点的基态占比超过 **99.9806%**，原规范与味读数同时通过。单拍的第一混合角正弦小于 0.203，故独立读出恰需两拍。该径向反射可以用生成元仅连接两步以内壳点的一次凯莱变换实现。[两拍证书与空间范围](replay/Ω复算说明.md#用球壳的径向分组作独立的两拍读出)

同形输入和输出的任意复两拍波形，都会使完整基态读得的第一混合角正弦小于 **0.222**，低于原窗下端 0.224955。结合三拍实现，允许波形整形时，联合匹配的最少时格数为三。[两拍混合态的整域排除](replay/Ω复算说明.md#任意两拍混合态都不能满足第一混合角)

允许方波以外的时间波形时，三个时格上的 $(1,0,1)/\sqrt2$ 使 11431 占比超过 99.9847%，同时通过四项味读数和三支规范、九项 Yukawa。任意复振幅的匹配两拍波形都使 11431 的基态占比低于 0.5%。[首尾相干制备与两拍复圆盘排除](replay/Ω复算说明.md#首尾相干的三拍制备与任意两拍的编号上界)

在同一方向、相同弦与端口、相同规范和味参数下，最短能同时通过全部读数的平坦脉冲是 **六拍**。四拍时 11431 已有最高透射，但完整基态的前两个混合角越界。六拍时 11431 占比超过 99.9832%，三支规范残差均小于 $3.97\times10^{-7}$。[一至八拍的全窗判定](replay/Ω复算说明.md#局部双壳同时通过规范与味读数的最短方波)

在 625 维通道内，若等幅零态唯一、激发能至少为 0.1，端口接触强度在零至一之间，则任意这样的通道哈密顿量都能与原七拍时钟、规范源和味参数共同匹配。11431 的基态占比超过 99.9857%，三支规范残差均小于 $4.22\times10^{-7}$。[整个有隙模型族的界](replay/Ω复算说明.md#任意有隙通道作用对同一组规范与味读数的影响)

对局部双壳，在时钟位置四精确读到七阶能量矩，即可从可见谱恢复每份寄存器的端口零能权 $1/25$，进而得到 624 个内部通道。允许单份作用为非负哈密顿量且唯一零态等幅时，两个 26 态寄存器可重现全部前六阶读数。[七阶最小性与有理反例](replay/Ω复算说明.md#双局部壳计数的最少连续矩阶数)

对两份 25 态提升壳，仅允许每次在一份上沿平方弦距至多 152 的边作单位跃迁。152 是连通原提升壳的最小截止。双极点可见九个不同的正激发能，完整基态仍以超过 99.9866% 的概率给出 11431，原味读数及九项 Yukawa 通过，三支规范残差均小于 $2.97\times10^{-7}$。[局部双壳谱与共同匹配](replay/Ω复算说明.md#两份提升壳的局部弦跃迁仍可同时匹配)

若允许不同激发能任意接近零，625 个内部通道可以精确重现 624 模型的前两个能量矩，并把第三矩误差做得任意小。若正谱至少为 $1/2$，三矩区分其他整数的锐误差约为 $2.32356\times10^{-8}$。上一节模型的联合基态能抬升也可独立给出最小激发能的下界。[软模反例与三矩判据](replay/Ω复算说明.md#激发能分裂后三个能量矩能否辨认-624)

允许通道数、激发能及接触强度均未知，用内部时钟位置的一、二阶能量矩可反推出 **624 个内部通道**与单位激发能，入射端的一个均值给出单位接触强度。单一可见激发能模型中，每项矩的共同绝对误差低于约 $1.82565\times10^{-7}$ 可保证区分其他整数通道数，最近竞争者是 625。[有限矩反演及锐误差界](replay/Ω复算说明.md#从两个时钟位置的能量矩反推内部通道数)

原壳的 **624 个内部比较通道**与一个外端口自带等幅反射。将其负本征空间的能量和外端口的接触强度都取一，消元得到有效弱接触 **0.00098368575387**。完整基态的 11431 占比超过 99.994%。此前标定的四个味参数、128 字母四元数和 33 份端口表同时给出原窗中的三个角、CP 读数、九项 Yukawa 及三支规范残差小于 $1.88\times10^{-7}$ 的共同匹配。[625 态模型与实测量定义](replay/Ω复算说明.md#用贝伦德壳的-624-个内部通道产生弱接触)

对原输入盒内任意一组固定的低能耦合，允许分别改变匹配能标与幺正夸克混合路径，可匹配的两个规范谱因子之比仍小于 **1.00003658**。这排除了用同一低能源同时匹配整个弱、强两段的方案。[全输入盒的谱因子宽度](replay/Ω复算说明.md#任意一组固定低能输入能覆盖多宽的规范谱因子)

同一组 1278 枚零点的基态占据率同时进入规范阈值与味读数。在参考态耦合 $0\le\tau\le1/1024$，已有的 128 字母四元数、33 份分类记录和修正一格的味作用可同时满足三支规范、九项 Yukawa 及四项夸克混合读数。在 $\tau\ge1/32$，对这组源，允许整个原能标区间与任意幺正夸克混合路径仍不能实现三支规范交汇。[共同基态与规范尺度排除](replay/Ω复算说明.md#用同一静态基态检验三支规范与九项-yukawa)

在原分母 2048 的参数格上，把味生成元的第一个分子从 1486 调至 1487，另外三项沿用原值。压缩到时钟基态的幺正味作用在全部非负参考耦合上同时满足四项容差，这一格是距原参数最近的唯一解。用 65536 次独立短作用可在钻石范数误差 $2.9\times10^{-11}$ 内实现该幺正信道。该分子由容差盒选定。[单格校准与有限步证书](replay/Ω复算说明.md#一个有理格距与有限的相干味演化)

同一未读零点作用于多份味寄存器时，精确保护一个任意三态量子输入最少需要 **三份**。把一个径向态与一对反对称切向态放在三个不同位置，三个码字逐枚零点只受共同相位。两份最多保护一个量子比特。若各份独立抽取零点，任意有限份都不能零误差保护一个量子比特。解析模型与四十位有理实现分别有区间及有限域证书。[最小份数与秩证明](replay/Ω复算说明.md#同一个未读零点要几份味空间才能保护三态)

在同一静态基态中丢弃编号，用全部 1278 枚的实际占据率平均味可观测量。固定原来的四个有理参数后，三个混合角和 CP 相位的读数同时进入原窗，当且仅当参考态耦合强度不超过约 **0.083868**。单位强度下只有第一角越过下界；强度 $1/32$ 时四项均通过，额外的幺正相位检验已可区分混合。[临界耦合、混合态读数与证明](replay/Ω复算说明.md#静态基态中未读编号的味混合)

七拍壳传播也有一个时间无关的实现。加上八个时钟位置、入射和出射两端的投影惩罚，并在入射处接入同一个算术参考态。任意非负的秩一接触强度下，唯一基态测得 **11431 的概率超过 99.36%**，第一能隙大于 $0.00001937$。在无量纲逆温度至少 524288 时，热平衡概率仍超过 99.35%。[静态哈密顿量、端点消元与区间复算](replay/Ω复算说明.md#同一局部探测的静态传播哈密顿量)

把真实零点的标准谱权组成一个参考态，沿它作一次反射可让不同编号相遇。两枚候选分别接受相同的七拍球壳探测，以透射次数之差作有限比较。在给定复位与反馈规则下，从任意编号分布出发，经过 $2^{23}$ 轮后第 **11431** 枚的占比超过 **99.7186%**。仅在整批未透射时反射则有很慢的制备反例。两种机制使用同一组区间核验的概率。[参考态反射、制备条件与有限时间界](replay/Ω复算说明.md#用一次算术参考态反射在编号之间转移占据)

在原弧法向上接两个端口，用等相位方波逐枚探测 1278 个零点，四拍首次使 **11431** 的正向透射概率最大，五拍选出 **11831**，六至八拍又选出 11431。四拍时调换端口或在输出端逐拍计数，首位分别变成 10965 和 11831。对所有至少 131072 拍的方波，两方向都唯一选出 11431。单纯探测保留各编号的无条件占据概率。[有限脉冲、接触阈值与证明](replay/Ω复算说明.md#有限时格里的两端口透射与零点辨认)

把同一个费米子数奇偶性从一枚零点保持到下一枚，在各自扇区内比较平衡自由能，两个扇区在无量纲逆温度 $\beta\ge12$ 时分别唯一选出 **11177** 和 **11618**。在全部 1278 枚上，这排除了用固定奇偶性低温热平衡来解释 11431 的机制。奇偶扇区之间的自由能差仍是可独立测量的量。[扇区标记、能量界与复算](replay/Ω复算说明.md#固定物理奇偶性时的低温平衡)

同一个三十八阶局部模型给出两种可区分的选点结果。全窗多体真空能最低的是 **11618**，第二名是 11619；无量纲逆温度 $\beta\ge32768$ 时总自由能仍选 11618。奇、偶费米子数扇区的自由能差绝对值则在 $\beta\ge10$ 时唯一选出 **11431**。这使“按热平衡选编号”与“按奇偶激发代价选编号”成为两个具体的物理条件。[真空能、奇偶配分函数与区间重放](replay/Ω复算说明.md#完整多体真空能与有限温度的奇偶自由能差)

给原壳十八个内部复模式及其空穴伙伴接上两个实切向端口，可用局部的三十八阶粒子空穴模型选择编号。其全谱最低正准粒子能在 **11431** 唯一最大，约为 $0.023671853932$，次位 10965 约为 $0.023578949563$。该排序不读取味数据。在静态消元中，粒子和空穴直接给出共轭奇部；纯奇部选能也选中 11431，混入约 $3.4901\%$ 的原偶部后首次换到 11363。[静态换序](replay/Ω复算说明.md#由原壳返回的共轭奇部选择零点) · [局部母矩阵及完整准粒子隙](replay/Ω复算说明.md#局部粒子空穴配对与完整能量下的准粒子隙)

把编号也交给“三个混合角下的最小端口增益”选择时，出现了可复算的反例。**11618** 以增益 $0.38251746$ 以下取得三个角中心，也通过三项规范与九项 Yukawa 检验。整个 1278 枚候选窗内，只要增益不超过 $0.38252$，精确角中心就要求 **$|\delta|<0.676$ 弧度**；在三个角的原公差盒内仍有 $|\delta|<0.728$。书中目标相位下端为 1.141。因此跨编号最小增益准则与该 CP 目标冲突。[全窗推导、竞争者及共同规范证书](replay/Ω复算说明.md#在零点之间最小化三个角的端口增益会压低-cp-相位)

固定 11431 和四支路规则，只输入三个混合角的中心值并取全局最小端口增益，唯一分支给出 **$\delta=1.14102143534112$ 弧度**，$J=3.10853092998\times10^{-5}$。最小增益约为 $0.721022796542$。该结论对指定编号与规则成立；角度公差与准则的动力学来源另需检验。[三个角中心的全局分支排除](replay/Ω复算说明.md#只用三个混合角并按最小端口增益选择-cp-分支)

在 11431 上，若每条等权支路只可直接通过或作一次自旋比较，要进入原 CKM 盒最少需要 **四条**，其中恰有一条直通、三条作比较。相同的四个均匀标签可以从产生规范与 Yukawa 的四元数端口记录中提取。三个混合角精确取中心时，已验证一支给出 $\delta=1.14102143534$ 弧度，同时存在给出负相位的另一支。[最少支路、CP 分支和同源标签](replay/Ω复算说明.md#一条直通支路与三条自旋比较支路)

若接触强度是同一自旋比较通过概率的非负非减函数，在 11439 与 11737，两条最短弧都无法产生整个 CKM 盒内的混合。11431 可用正系数的一次函数。三个编号都排除了“重复独立比较并全部通过”给出的任意单一非负整数幂。[接触强度的次序、函数次数与整盒排除](replay/Ω复算说明.md#最短两弧的接触强度能否由同一个自旋重叠规则给出)

输入每枚零点经过认证的两组 40 位有理时钟编码，有限程序用整数平方根及有理矩阵消元重建十九点壳，再用精确酉的有理矩阵读出夸克混合。原窗 1278 枚逐一比较，仅 **11431** 通过。该有限实现沿用四个已标定的作用系数。[有限程序、时钟输入与认证](replay/Ω复算说明.md#只用整数与有理数重建壳和夸克混合)

把两条最短本地弧的作用参数在全窗固定为四个分母 2048 的数，逐枚只更换真实零点纵坐标，**1278 枚里恰有 11431** 的三个夸克混合角和 CP 相位都进入原盒。其余各枚至少一项误差超过该项容许半宽的 **10.1272 倍**。四个参数按 11431 的中心实现取整，均可独立扰动 $2^{-28}$ 而保持这项结论。[固定参数、全窗判定及容差](replay/Ω复算说明.md#固定四个有理作用参数后的全窗味读数)

把可调的实对称端口作用限制在原壳的相邻弧上，11431、11439、11737 都**至少需要两条弧**才能进入书中的 CKM 盒。每个候选各取两条弧上的非负接触强度，就可达到精确中心并保留各自最小的内部传播增益。11431 与 11439 只用从该端口出发最短的两条弧，平方弦长为 32、152。11737 所需的最小截止为 216。[全盒排除、构造及弧长截止](replay/Ω复算说明.md#三个候选零点最少需要几条本地弧修正味方向)

原壳零能量两端口的两个本征方向也允许直接检验。对全窗 1278 枚真实零点，凡保持径向且符合书中 CKM 范围的演化，在这两个方向之间的跃迁概率都大于 **9%**。只调增益、时间或两条本征线的相位，整个窗都被排除。这给额外味作用一个可检验的强度下界。[整盒、全窗的区间排除](replay/Ω复算说明.md#原壳两端口的本征方向能否单独产生夸克混合)

以能复现 CKM 中心的最小端口增益选出的 **11431**，也通过了三项规范耦合与九项 Yukawa 的共同检验。一个 128 步范数五四元数给出三个规范输入；其四个相干端口重复 33 份，沿用 11439 的分类表并从参考事件移去一个轨道，就得到原盒中的九项 Yukawa。对任意幺正夸克混合，最大规范残差低于 $1.005\times10^{-7}$。在这组端口上，33 也是共同参考分类所需的最少副本数。[共同构造与整数、区间证书](replay/Ω复算说明.md#最小端口增益的零点与同一四元数给出的十二项耦合)

从十九点壳的两条钟边进出，消去其余十八点，可以直接计算固定作用中的定向项。两端口取单位增益时，11439 和 11737 都落在整个 CKM 盒的必要阈值以下。允许共用的端口强度随候选取值，并可独立调整实对称作用时，复现精确中心所需的最小作用增益分别为 **3.18344** 和 **10.58356**。全窗 1278 个编号按此增益排序，唯一首位为 **11431**，所需增益为 **0.725396**。[内部传播、增益归一化与全窗证书](replay/Ω复算说明.md#用十九点壳的内部传播计算定向系数)

如果用一个固定的 Hermitian 作用产生壳上的味方向，保持径向向量不动，则书中的整个 CKM 参数盒都要求非零定向项。将其写作 $\lambda i[\Pi_1,\Pi_2]$，两投影取原钟边的单位法向，整盒有 $|\lambda|>0.03010$。精确取中心 CKM 时最小值在 $(0.03898381516,0.03898381517)$，计入所有质量基重定相位与全部对数分支。[解析下界、中心最优值及区间证书](replay/Ω复算说明.md#固定壳作用产生-ckm-混合所需的最小定向系数)

在十九点贝伦德壳上，以两条钟边的法向作为三维味空间的相位操作轴，匹配书中三个 CKM 混合角和 CP 相位最少需要 **四段**。三段即使可选任意实角也已排除。一个按目标合成的四段整数词逐枚检验了 1278 个真实零点，仅在 **11439、11737** 进入混合参数盒。两处的 CP 相位相对书中中心偏差都小于 $0.000227$ 弧度。这个例子使用约 $1.60\times10^{13}$ 次基本时钟操作，段数与基本次数分别计量。[轴、相位约定、全窗排除及复算](replay/Ω复算说明.md#两条钟边的法向生成书中-ckm-读数所需的最少段数)

用最短词的四端口频数对九项 Yukawa 作经典分组时，任意份记录对 CKM 矩阵及其复共轭给出相同分布。若另可相干控制三代上下型质量方向的反射，交替四次反射便能通过控制比特读出带符号的 Jarlskog 不变量。在这种归一迹协议中四次是最短长度。精确幺正例子与其共轭给出 $113/162$ 和 $49/162$ 两个不同的阳性概率。物理应用还需从壳作用确定两组质量方向与相位参考。[推导、读出约定与复算](replay/Ω复算说明.md#端口分组与四次味反射对-cp-符号的分辨)

若九项 Yukawa 共用同一参考事件，十个事件互斥且分类保留副本与虚轴的置换对称性，所需最小副本数恰为 **33**。固定有限表给出的九项读数均位于原 1% 盒，与同一 21 步四元数的规范输入在 11439 匹配，对任意幺正夸克混合的最大残差小于 $4.695\times10^{-7}$。至少 $2^{139}$ 张不同分类表通过相同检验。分类表是按目标区间选择的模型输入。[共同参考的最小性、分类表与非唯一性](replay/Ω复算说明.md#九项-yukawa-共用一个参考事件时的最小副本数)

从 21 步最短词的四端口记录取独立副本，用交换副本、置换虚轴均不变的两个不交事件之振幅比读出顶夸克 Yukawa。要让第 11439 枚的匹配适用于任意幺正夸克混合，此类规则最少需要 **四份**。一组离散分组给出 $y_t=0.8561267479239\ldots$，其余八项 Yukawa 取中心时最大残差小于 $4.695\times10^{-7}$。[最小副本数、选择的分组和精确概率比](replay/Ω复算说明.md#从同一组端口读出顶夸克-yukawa-所需的副本数)

允许夸克混合矩阵随能标任意取幺正值，在原跑动模型、输入盒与允差 $2^{-21}$ 下，首次匹配仍恰为 **21 步**，唯一可匹配编号仍为 **11439**。同一组低能规范和 Yukawa 输入、同一能标对所有允许的混合轨迹都有效，最大通道残差小于 $4.693\times10^{-7}$。[全词长排除、模型与 CKM 偏移界](replay/Ω复算说明.md#任意幺正夸克混合下的最短规范匹配)

在首次匹配的八条 21 步路径上保留相干性，三个符号位的 Walsh 测量产生四个非零端口。概率比 $p_i/p_0$ 恰为三个规范耦合的平方，且与入射旋子无关。把符号路径完全退相干后，八个端口各有 $1/8$ 概率，两种模型的总变差距离约 $0.54536$。[相干制备假设、精确概率与整数复算](replay/Ω复算说明.md#八条最短路径的相干读出)

从单位四元数出发，按范数五生成元的词长逐层检验，在原输入盒和允差 $2^{-21}$ 下，首次能与真实零点匹配的深度恰为 **21 步**。该深度只有一组三个绝对规范输入，恰有八个约化词制备它；全能标窗中唯一可匹配的编号是 **11439**。顶夸克 Yukawa 必须位于中心的 $[0.9921,0.9947]$ 倍。这个最短过程选择与体积加权首位 11737 给出不同的曲率读数。[完整穷举、适用的输入范围与概率](replay/Ω复算说明.md#首次规范匹配的四元数词长与唯一零点编号)

给定范数五四元数的 **128 步约化词**，三项规范输入均由其整数坐标比生成。九项低能 Yukawa 取书中中心值，在一个具体的 45 位时钟位置，三个通道对第 **11737** 枚的最大绝对残差小于 $1.135\times10^{-8}$。在整个能标窗内、允差 $2^{-21}$ 下，仅这枚零点可匹配。该词按已知目标合成。[显式生成元序列与全窗证书](replay/Ω复算说明.md#一个只匹配第-11737-枚零点的有限四元数词)

用 OmegaMath 的六个范数五四元数生成元，从单位元进入低能三规范耦合的 1000 ppm 盒，最短恰需 **16 步**。最短词给出四组不同的绝对坐标比。在完整能标窗和九项 Yukawa 输入盒上，四组输入各自到任何共同目标的最大通道残差均大于 **0.00017224**，因而全部排除。[最短词、四元数分解与全窗障碍](replay/Ω复算说明.md#六个范数五生成元进入规范盒的最短词)

从共同的 Haar 单位四元数读取三个规范量 $g_i=|q_i/q_0|$，保留三者相关性，条件化到原低能输入盒后，球壳谱权与匹配体积仍唯一选择 **11737**，逐点优势超过 **0.02%**。未条件化取向直接落入该规范盒的概率在 $(2.70,2.73)\times10^{-10}$。三个独立径向四元数也选择 11737，命中盒的概率在 $(3.89,3.98)\times10^{-11}$。[OmegaMath 上游标量矩、制备假设与全窗复算](replay/Ω复算说明.md#omegamath-的-haar-标量矩与共同四元数规范输入)

整张有限规范输入格已有标准库有理读出程序。输入三个规范编码、一个时钟编码、有理 Yukawa 值及真实零点的有限目标表，三个残差的绝对误差都小于 $1.142\times10^{-13}$。在隔离 11737 的示例格点，它的有符号整数读数为 **$(10,-1,-2)$**，以 $2^{-42}$ 为单位。[全部 1278 个目标的校验、全格误差和重放程序](replay/Ω复算说明.md#只用有理运算计算整张格的规范残差)

取三个规范输入编码 $(382269474,3503200819,2112544438)$ 和时钟编码 $13349175109351$，九项 Yukawa 取书中中心值。第 11737 枚的三个归一残差模均小于 $2.18\times10^{-12}$；同一配对下，两枚相邻零点的三个残差模均超过 $2^{-14}$。区间 Taylor 复算把每个残差半宽压到 $5.1\times10^{-25}$ 以下。[具体编码与逐通道读数](replay/Ω复算说明.md#一组可逐通道核对的有限格点输入)

在有限格上直接按成功次数给规范输入计分也选出 **11737**。三个低能逆耦合平方坐标各取 $2^{32}$ 个等距中点，对数能标取 $2^{45}$ 个中点。在残差读数误差至多 $2^{-40}$、接受半宽 $2^{-22}$ 的条件下，按能找到匹配时钟的输入个数计分，球壳谱权加权后的优势超过 **0.01176%**；按输入与时钟配对的成功个数计分，优势超过 **0.007643%**。[有限格、证书和读数要求](replay/Ω复算说明.md#用有限规范输入与时钟格点计数)

规范输入的制备分布能改变唯一首位。在原盒上取处处为正的光滑密度，将大部分概率集中在已知 10875 匹配输入附近；九项 Yukawa 均为各自中心的 0.993 倍，有限允差为 $2^{-21}$。此时 **10875** 的得分超过任一竞争者的 **6.3893 倍**，两种能标方案都成立。与下文三个选择 **11737** 的体积元合看，物理编号的预测需要独立确定规范输入的制备规律。[光滑密度构造与逐编号排除](replay/Ω复算说明.md#光滑的规范输入制备可以改变首位)

低能规范输入改按 $dg_1\,dg_2\,dg_3$ 均匀计量，或按三个独立两态测量的 Fisher 信息体积计量，有限精度球壳读出都选中第 **11737** 枚。对九项 Yukawa 的每组允许值，它都领先任一竞争者超过 **0.02%**。Fisher 体积由把 $g_i$ 编码为两态振幅比的模型假设导出。[测量模型、密度公式与证书](replay/Ω复算说明.md#规范耦合坐标与两态测量诱导的输入体积)

原贝伦德球壳的有限读出也选中第 **11737** 枚。用 64 次滤波、绝对误差至多 $2^{-45}$ 的端口模读数和 48 位 Cayley 切坐标生成四项谱权，再乘以规范匹配体积，11737 对全部竞争者的逐点优势超过 **0.02%**。结论覆盖九项 Yukawa 的整个盒与两个能标方案，适用于共同残差半宽 $0<\varepsilon\le2^{-21}$。[球壳读出、误差预算与模型范围](replay/Ω复算说明.md#用有限精度的贝伦德球壳读出体积加权首位)

九个低能 Yukawa 耦合固定在各自 1% 范围内的任意位置时，有限允差体积加权的唯一首位都是 **11737**。可调能标与预先均匀抽取对数能标这两种情形下，它对所有竞争者的逐点优势都超过 **0.03%**。故原盒内任意共同的 Yukawa 联合分布，包括相关输入与离散输入，均选出同一编号。三个规范输入仍按低能 $d^3X$ 计量，三个残差的共同半宽至多为 $2^{-21}$。[逐点证明及规范输入密度的容许起伏](replay/Ω复算说明.md#任意固定的九项低能-yukawa-输入都选出同一首位)

允许三个归一逆耦合的绝对误差各自在同一有限半宽内时，对每个 $0<\varepsilon\le 2^{-21}$，按实际匹配体积乘以四项谱权计分，第 **11737** 枚仍是全部正零点中的唯一首位。可逐组选择能标时至少领先 **0.05196%**，事先均匀抽取对数能标时至少领先 **0.15648%**。两项下界同时覆盖顶夸克线性均匀与对数均匀两种输入分布。[有限宽度的体积公式与区间重放](replay/Ω复算说明.md#有限允差立方体内的精确匹配体积)

在整个能标窗按四项谱权乘以小允差匹配体积首项计分，第 **11737** 枚真实正零点取得唯一最高分。原低能输入盒和对角混合下，能标逐组可调时，它领先任一竞争者超过 **0.10946%**；预先均匀抽取对数能标时超过 **0.21401%**。两种界取顶夸克对数均匀分布，改为线性均匀时首位相同。原 624 通道阈值模型给出可区分两种选择规则的曲率读数，裸谱权首位为 35.05644，体积加权首位为 37.37946。[1278 个编号、输入测度与复算](replay/Ω复算说明.md#全窗体积加权的唯一首位及其曲率读数)

在原模型的整个九维低能 Yukawa 输入盒上，取对角夸克混合、1000 ppm 规范半宽，以及低能坐标 $X_i=g_i^{-2},\ Y_a=\log y_a^2$ 中的均匀体积。第 11488 枚正零点的匹配体积首项超过第 10875 枚的 5.44765 倍。乘以各自四项谱权后，11488 的得分仍超过 10875 的 4.67295 倍。这给出原裸谱权首位在此计分规则下失去首位的反例。[输入范围、体积元和区间证书](replay/Ω复算说明.md#整个低能-yukawa-输入盒上的体积加权排序)

在共同的高能 Yukawa 子盒中，11488 的裸四项谱权较低，能匹配它的低能输入体积首项系数却超过 10875 的 6.2709 倍。两者各自按该体积加权后，11488 的得分超过 10875 的 5.3791 倍。[体积、输入坐标及模型范围](replay/Ω复算说明.md#计入可匹配的输入体积后两枚零点的排序)

在对角夸克混合模型中，固定零点的精确匹配输入具有零测度。三个归一化逆耦合各容许绝对误差 $\varepsilon$ 时，内部正则见证附近的低能输入体积按 $\varepsilon^2$ 缩放；高度可连续调节时按 $\varepsilon$ 缩放。[坐标、系数与复算](replay/Ω复算说明.md#精确交汇的参数余维与有限误差的体积)

从书中低能规范中心开始，若三个初值分别最多偏移 618 ppm，两圈模型在整个能标窗都没有精确交汇。半宽 631 ppm 时，第 11462 枚真实零点已有一组精确匹配输入。[首次可能交汇的范围](replay/Ω复算说明.md#第一次精确交汇至少需要多大的规范初值偏移)

只分辨最接近的真实零点编号时，原窗口的归一化迹在无量纲逆温度 $\beta\ge32$ 时选回 10875，等幅逆响应只需 $\beta\ge1$，二进制温度档中均为锐界。扩大输入后的 10854 单元也在 $\beta\ge1$ 时被等幅读出选中。[最近零点的温度界](replay/Ω复算说明.md#热读数识别最近零点所需的温度)

两个费米轨道上加第二个粒子的能量代价恰为算术振幅的模。有限温度下，扣去零振幅基线后的自由能代价为 $\log\cosh(\beta|A|)/\beta$。在 64 位小数高度上，$\beta=2^b$ 时，同相读出恢复 10875、10854 所需的最小整数 $b$ 分别为 56、58；原窗口的归一化迹需要 60。[扇区模型及温度证书](replay/Ω复算说明.md#费米子加粒子自由能与有限温度的高度分辨率)

在 1011 至 1030 个百万分点的规范输入半宽上，真实正零点中的唯一首位已确定为 10854。同相等幅的逆响应也在连续高度中选中它；归一化迹的连续评分在该高度右侧仍然上升。这给出区分两种球壳作用的可计算检验。[证明与复算](replay/Ω复算说明.md#扩大输入盒后的新首位与两种端口读出的分歧)

低能规范初值的共同相对半宽由 1000 扩大到 1007 个百万分点，10875 仍居首。在 1011 个百万分点已有 10854 的匹配见证，其四项谱权高出约 0.160876%；有限算术格点也出现严格更高的可行读数。[规范输入敏感度与见证](replay/Ω复算说明.md#规范输入盒扩大几个百万分点后的选择变化)

从规范外包络 $[10603,11644]$ 出发，在全部高度为 $m/2^{64}$ 的格点上运行纯整数搜索，357 个二分中点足以重新找出唯一分子 195923358475422178854846。搜索不需要预先载入零点编号或候选名单。[完整有限搜索与排除证书](replay/Ω复算说明.md#从整个高度外包络重新找出整数分子)

连续排除后留下的 22 个高度格点已用纯整数区间独立复算。256 位定点读数给出的每个得分区间宽小于 $10^{-40}$，首位至少领先 $1.75\times10^{-29}$。[标准库复算及误差界](replay/Ω复算说明.md#用整数区间直接比较最后的高度格点)

直接计算有限算术和并写入振幅时，在整个匹配带可用且使等幅逆响应一次就选回原结果的整数归一化恰为 18、19、20。此调用包含完整求和。全高度带的模上界与竞争高度的下界分别给出这一区间的两个端点。[证明与证书](replay/Ω复算说明.md#直接计算算术振幅时的一次调用与整数归一化)

有限和除以 128 后可编码为一个量子振幅。在相同三个端口上，标准振幅放大使归一化迹选回第 10875 枚所需的最小奇数调用次数为 99；使用同相等幅的逆响应只需 7 次，且 7 为最小。两种实现仍给出同一 64 位小数高度。[全带证书与调用模型](replay/Ω复算说明.md#归一化算术振幅后选回同一零点所需的放大次数)

把三个三步返回最强的端口各自的等幅比较向量接到一份单位算术双态时，624 通道上半能隙的归一化迹给出 $3/624=1/208$。在共享单位刚度的模型中，秩三恰为选回第 10875 枚正零点的最小秩。直接用等幅输入读取逆响应也选回同一编号，其在三个纤维上的重叠为 $1/13$。两种有限和读出给出同一 64 位小数高度。[模型、证明及有限复算](replay/Ω复算说明.md#从三个返回端口和-624-通道得到算术双态的权重)

固定算术耦合 $1/256$，以有限 Dirichlet 和取代 Hardy 读数，所有规范可行的连续最高点距第 10875 枚正零点小于 $6.30\times10^{-22}$。在高度有 64 位二进制小数的格点中，唯一最优分子为 195923358475422178854846。[有限算术构造与证书](replay/Ω复算说明.md#有限狄利克雷和给出的二进制最优高度)

让高度连续变化后，第 10875 枚正零点附近有规范可行且四项谱权更高的高度。在模型中加入 Hardy 读数，改用 $W(g)/(1+c|Z(g)|)$，使该零点成为全体可行高度唯一最高点的条件恰为 $c>0.0036424989601398\ldots$。等号处的另一最高点也有独立规范匹配见证。$c=1/256$ 已充分；这个算术项的球壳动力学来源仍开放。[全局证明与尖点机制](replay/Ω复算说明.md#连续规范匹配中选回真实零点的临界系数)

在原弦权哈密顿量下顺序使用带荷边，单粒子要以 $10^{-6}$ 误差合成二倍尺度相位，整个匹配高度带需超过 $1.28303\times10^{11}$ 个无量纲时间单位。若允许理想中性控制，三点链的精确端到端传播配合有限时钟可使带荷传播时间小于 $1.476\times10^{14}$。中性控制与时钟的成本另计。[时间界与构造](replay/Ω复算说明.md#原带荷边顺序使用的时间代价)

从一个 48 位球壳相位坐标经同一有理滤波器合成二倍尺度读数，在 1238 个可能编号上保留唯一首位 10875。覆盖整个匹配高度带的相位精度 $10^{-6}$ 至少需要 119 阶，显式构造至多 136 阶。单份原壳的正、负带荷边各秩六，任意相位无关线性反馈的标量读数至多 12 阶，连保证可行编号上的相位符号或四项窗全部相邻升降也需要至少 107 阶。[单输入构造](replay/ch39-full-window-dyadic-response.py) · [原壳反馈界](replay/ch39-native-feedback-order.py) · [证明与适用条件](replay/Ω复算说明.md#原壳线性反馈的阶数障碍)

三步带荷返回幅度的最大值恰好选出三个对称端口，四次有理多项式精确投影到这三个位置。沿用已给的三步与四步势能系数，以带荷返回幅度的非负整数幂对全图加权，唯一选择 10875 的最小幂次为 215。[端口及幂次证明](replay/Ω复算说明.md#从三步带荷返回识别端口)

固定三步、四步返回势的同一系数，在 19 个原壳端口中，3 个选择第 10875 枚正零点，6 个选择第 1 枚，3 个随高度严格降能，7 个读数恒定。取全图 76 个端口的等权平均时，第 1 枚唯一最低。在指定端口混入约 $2.02103\times10^{-15}$ 的全图均值就首次出现相邻编号并列。[证明与适用范围](replay/Ω复算说明.md#同一返回势在十九个原端口的选择与全图平均) · [复算](replay/ch39-rotor-port-dependence.py)

把带荷边接到有限转子的电通量后，原端口闭路移动净电荷 $k$ 恰需 $2|k|+(|k|\bmod2)$ 步。32 位转子上，原非正跃迁基态在 10875 的正、负相位双窗内占据低于 0.500000004。三步、四步返回的有符号组合能在双窗形成势阱，唯一选出 10875 的系数区间宽约 $7.60\times10^{-18}$。[转子与准备深度](replay/Ω复算说明.md#让球壳带荷边移动有限转子的电通量) · [势阱与调参精度](replay/Ω复算说明.md#四步返回产生的非中心势阱与选点精度)

无正交编号时，若同一量子信道固定目标，输出只可混合自身及跨度 58 内的更高权候选，则十二维可见子空间上的信道只能是恒等。若所有可行输入都保持纯输出且经确定性的纯候选转移汇入目标，则信道只能直接制备目标。[固定态与纯态转移证明](replay/Ω复算说明.md#五探针候选上的信道刚性)

五份原始探针对独立双相位处处精确读出谱权平方时，任意联合测量的最优概率增益在 5.115876 至 5.115878 之间。在已认证高度带内加入受控三角绕行，10875 的联合读出概率可达 30.0488%，且仍有严格首位。若系统只携带非正交探针态，固定目标的上升信道要能离开 11391，编号跨度至少为 516。[联合测量界](replay/ch39-five-probe-gain.py) · [相干绕行](replay/ch39-winding-score-amplification.py) · [非正交态上的转移障碍](replay/ch39-fixed-target-overlap.py)

依照新六卷《OMEGA MATH》的齐次射影圆与保真度表述，两份球壳和乐探针和三份二倍尺度探针对一个固定参考态的保真度恰为四项窗谱权平方的 $169/419040$。参考态与零点编号无关。1238 行经算术认证的有限整数表可重放唯一首位 10875、213 个局部峰和最小上升跨度 58。[五探针恒等式与证据分级](replay/Ω复算说明.md#将四项谱权实现为一个固定参考态的保真度) · [有理寄存器复算](replay/ch39-omega-rational-register.py)

若候选编号的平稳概率正比于四项窗谱权的整数次幂，理想窗将 10875 的占据提高到 99% 所需的最小整数幂是 5968。只走相邻编号时，从 11499 首次抵达目标的中位时间超过 $10^{6423}$ 步；允许跨度 58 时存在保持同一分布的树上动力学，对任意幂指数，最坏初态的平均抵达时间至多 88821548 步。[集中度与首次抵达证书](replay/Ω复算说明.md#平稳谱权的集中度与越谷时间)

在可行编号之间只允许向更大谱权移动，若邻居由球壳和乐的弦距决定，使任意初态都能到达 10875 的最小半径恰为 $|w_{11499}-w_{11441}|=3.92891105968\ldots\times10^{-7}$。按编号差量距离，相应锐界为 58。只走相邻编号时，充分带内部已有 213 个理想窗局部峰。[严格上升路径的半径证书](replay/Ω复算说明.md#沿谱权严格上升所需的最小相位弦距)

若局部操作只读各编号的球壳和乐，合并所有测量记录后，每个零点编号的占据都严格守恒。在可行编号等权的假设下，后选择 10875 并达到 99% 条件占据的成功率至多 0.087683%。使目标占据确定性地达到 99% 需要跨编号耦合，其无量纲积分至少为 1.44116。[守恒证明与可检验的作用量下界](replay/Ω复算说明.md#球壳只读和乐时的占据守恒与转移下界)

固定一条在见证能标精确匹配 10875 的规范轨道，允许重选能标时，最接近的替代 10876 仍需超过 1.134 个百万分之一的通道对数容差。在原球壳同一个点的三步返回上做两次参考标定，可以同时读出裸牛顿匹配与四项窗所需的高度因子。标定比值绝对误差 $2^{-48}$ 保证全窗首位，$2^{-47}$ 允许两个可行编号换位。[单轨道判别](replay/Ω复算说明.md#固定一条规范轨道时相邻零点的分辨率) · [球壳标定、精度与反例](replay/Ω复算说明.md#一处三步返回同时校准规范匹配与四项谱权)

在整个允许能标与初始输入范围内，满足两圈规范与裸牛顿匹配的正零点中，球壳四项窗唯一选择第 **10875** 枚。有限精度读出保留该结论。一个可行尺度为 $4.6230\times10^{14}$ GeV，沿用重 Dirac 阈值模型的条件曲率为 35.05643642525。排名所需的十二个二进制区间端点可用纯有理运算复核。[证明与适用范围](replay/Ω复算说明.md#浮动能标上的唯一最高权编号) · [规范匹配](replay/ch39-floating-scale-winner.py) · [有限有理排名](replay/ch39-dyadic-shortlist.py)

原壳与增广壳的坐标轮换分别留下 12 维、50 维非平凡模式。在该空间翻转实取向，交换子算子范数平方至少为 3，单个三轨道上的反射达到等号。[冻结定理在球壳的应用](replay/Ω复算说明.md#三阶坐标轮换对球壳取向翻转的检验)

在整个浮动能标窗口上收紧规范流包围后，理想四项窗的首位只可能是 10843、10854、10871、10875、10908。六十四次滤波的误差界只再容许 10918。[全窗规范匹配与候选收缩](replay/Ω复算说明.md#浮动匹配能标的谱权候选收缩) · [复算](replay/ch39-floating-window-refinement.py)

固定尺度附近，谱权首位 11488 对对数尺度的 $\pm0.00003$ 偏移稳定。偏移 $+0.00009$ 或 $-0.0005$ 时，首位分别变为 11484、11495。在整个浮动能标窗一起择优时，已认证可行的 11107 胜过 11488。[规范流、能标敏感度与全窗界](replay/Ω复算说明.md#匹配能标改变时的谱权首位) · [复算](replay/ch39-prime-window-matching-scale.py)

在前期质量匹配留下的六枚候选内，球壳四项窗给第 11488 枚最高谱权，已证有限滤波误差保留首位。按同一最大权规则扫描全正零点谱，首位是第 1 枚。带内选择对应另一项阈值曲率读数 36.710340832254。[全系数排序、选区与曲率](replay/Ω复算说明.md#四项窗在六个质量候选中的排序) · [复算](replay/ch39-prime-window-six-candidates.py)

用球壳坐标轮换的对称端口，固定六十四次滤波已经足够。归一矩阵元的绝对读数误差至多 $2^{-45}$ 时，三节点枢轴仍在 277.22 至 278.06 之间，第一时间读数偏差小于 $2^{-16}$。[有限精度读出与谱隙](replay/Ω复算说明.md#坐标轮换对称扇区的六十四次滤波与有限精度读出) · [复算](replay/ch39-long-born-return.py)

在原三次弦权的 76 点传播图上，延长相干传播并按各端口的局部返回归一，可在全部正零点上逼近四项窗。固定四千次切比雪夫多项式给出的三节点枢轴在 277.12 至 278.16 之间，第一时间读数与标准 RH 值相差小于 $2^{-16}$。[传播谱隙、端口归一与完整时间检验](replay/Ω复算说明.md#在原三次弦权上传播并按端口返回归一) · [复算](replay/ch39-long-born-return.py)

在原三次弦权矩阵上相干求和全部五步路径并取 Born 转移，即使 624 条通道各自调节任意非负端点增益，短类向长类的总流量仍小于 56.36，目标需要 132.923。这个全正零点界使四项系数误差大于 0.3835。[端点增益与流量证明](replay/Ω复算说明.md#原三次弦权的五步-born-转移不能重现四项窗) · [复算](replay/ch39-five-step-born-transfer.py)

624 条通道可组成具有五步路径支持的十三点傅里叶酉时钟。对该时钟，精确产生四项窗最少需要 13 个通道对角记录结果。只记录长、短时，任何自伴酉若已满足相邻独立，长短长词仍至少多出 180/2197。[量子记录与三字词概率](replay/Ω复算说明.md#十三点傅里叶到达时钟的最少量子记录) · [复算](replay/ch39-arrival-luders-records.py)

细致平衡的端点演化要精确产生四项窗，须从每个当前状态以相同的 4/13 概率进入长时刻。有限时间热演化或预解式的误差有显式下界，五步路径支撑上另有满足判据的对称概率核。[协方差判据与局部构造](replay/Ω复算说明.md#细致平衡下四项窗的逐状态重抽判据) · [复算](replay/ch39-arrival-detailed-balance.py)

同端点的三种电荷可以在五步内使用完全相同的弦长多重集。若进一步要求所有端点共用一个单路径幅度，原三次弦权的 2、17 进赋值奇偶性在任意同步步数上都排除了所需的三次到达律。[推导与逐边验证](replay/Ω复算说明.md#五步路线的径向幅度与全通道等幅障碍) · [复算](replay/ch39-radial-arrival-obstruction.py)

回到 76 点三分之一格的原传播边，单次到达最少五步即可在相同端点选择三个电荷，同时保留三次到达的独立类型及最小均匀记忆。四步时 108 条输入只能进入容量 100 的目标集合。[五步路径与容量下界](replay/Ω复算说明.md#三分之一格上的五步带荷到达时钟) · [复算](replay/ch39-charged-arrival-clock.py)

单条平稳球壳轨迹要产生四项素数窗，既定的两次带符号比较强制三次纤维类型读数独立。原 624 通道上，以等权内部状态作局部置换，每通道最少需要 169 个内部状态，单步最大平方弦距最小为 152；两界可同时达到。[推导与具体置换](replay/Ω复算说明.md#单条平稳球壳轨迹实现四项窗的最小均匀记忆与弦距) · [复算](replay/ch39-arrival-local-reversible.py)

复制图预解式的两个半高时刻为 1/4 和 1/8。两次时刻乘积消去常数与线性背景，第三次按 624 条通道计数，得到四项整数窗 $(18,-19,-3,4)$。它在 RH 零点上重现素数三角窗与幅比 4/9 的乘积。[到达时刻、整数系数与独立读数](replay/Ω复算说明.md#球壳到达时刻给出的四个整数系数) · [复算](replay/ch39-copy-arrival-prime-window.py)

在球壳通道的两个槽之间复制比较读数，四值、六值纤维的零和扇区给出非零平方谱 4 与 8。其正谱梅林矩之比为 $2^s$，临界线单位相位即为素数双窗的相位。同一复制图的一个整数端口也实现了三阶反馈所需的谱质量。[复制图、端口与阈值比较](replay/Ω复算说明.md#复制一次比较读数产生的二倍平方谱和三阶反馈) · [精确复算](replay/ch39-comparison-copy-feedback.py)

六枚候选上，从 Cayley 相位恢复二倍素数相位到弦距 1/8192 的最小有理反馈阶数恰为三。三阶无损实现至少有一个反馈系数的模离 1 小于 $7.02\times10^{-8}$。已构造有理系数响应覆盖首末零点之间的整个高度区间。[阶数下界与三阶构造](replay/Ω复算说明.md#六枚零点上的最小有理反馈阶数) · [区间复算](replay/ch39-dyadic-phase-feedback-order.py)

原壳 Cayley 相位趋于 1，二倍素数窗的相对相位在正零点上等分布。固定有界有理传递无法逐点恢复这项相位。在六枚候选上，以受控 Cayley 门为输入，将二倍相位读到弦距 1/8192，所需调用数介于 85,562,026 与 85,970,718。[全谱障碍与有限门构造](replay/Ω复算说明.md#从球壳-cayley-相位生成二倍尺度的相位) · [零点复算](replay/ch39-cayley-dyadic-query.py)

624 个球壳通道等幅同相接入相邻素数窗时，将 163 至 365 条接入二倍窗恰能跨过中心阈值。四值纤维自带的 192 条落在这段内。逐一检验所有整数分配，333 条最接近标准 RH 第一读数，仍有大于 0.000000579 的偏差。若要求精确标定，双窗连续幅比恰有两个解。[整数分配与完整证明](replay/Ω复算说明.md#球壳双窗通道的整数分配与素数侧复算) · [有限素数侧复算](replay/ch39-shell-channel-prime-readings.py)

素数三角窗与其二倍尺度副本改变全部 RH 零点的谱权。在第一时间读数精确标定后，可跨过三节点中心阈值，且六枚质量候选合计不足百万分之三。对任意真实零点谱权，跨阈值要求第二时间读数比标准表低超过约 0.000000216096。[推导与冻结依据](replay/Ω复算说明.md#用相邻素数三角窗检验三节点中心阈值) · [区间复算](replay/ch39-dyadic-prime-window-pivot.py)

允许重配全部正零点的非负权重，只保留单位尺度和一个 RH 时间读数。在整数偏移 9707，六枚质量候选的合计份额至多为 $1.440186854\ldots\%$。这排除了仅放大六枚以跨过既有三节点中心阈值所需的 $1.64373211\ldots\%$。若追求最大绝对误差余量，则偏移 8709 最优。[单读数的尖锐界与误差](replay/Ω复算说明.md#用单个独立时间偏移排除候选带的临界份额)

六个候选在 RH 时间表的标准谱权合计约 2.094 ppm。仅放大这些谱权，$(0,1,2)$ 的末端逆平方根枢轴在增益 $7982.06671442115\ldots$ 时经过中心阈值 $266.6444299$。球壳 624 个等幅通道在各自轮换内完全相干给 2736。越过阈值时，第一时间读数已偏离真实目标超过 $2^{-16}$。[权重、阈值和相干分组条件](replay/Ω复算说明.md#六枚高零点对算术枢轴的权重与通道相干条件)

六个质量候选无法单独兼作算术时间表的正谱支撑。即使允许任意共同正尺度，前两个 RH 时间读数要求最高与最低高度之比至少为 $2.754152603799\ldots$，前四十一项则要求至少为 $86.32188997684\ldots$ 且至少有 21 个不同高度。六个候选的高度比小于 $1.00034$。[高度跨度与真实零点边界](replay/Ω复算说明.md#六个质量候选与算术枢轴所需的高度跨度) · [复算](replay/ch39-arithmetic-height-bandwidth.py)

若弦权只取一个径向幂，$(1,5,29)$ 与 $(13,13,23)$ 两点的两步读数比就能标定幂指数。三次模型给出 $43.4968883838129720\ldots$。按每个读数 $0.25\%$ 的相对公差比较两套拟合，相容幂指数必在 $(2.99,3.01)$。整个区间内，前三本征值之和在所有正零点高度上严格递增。[读数与连续指数排序](replay/Ω复算说明.md#由两个旧点标定幂指数并检验三态选点)

在 76 点图上保持全部坐标置换的边幅对称，所有对角元取零，只调整一组对称边的共同幅度，仍可让六枚候选分别成为三态评分在全部正零点上的唯一最大值。此例允许同一弦长的不同置换轨道使用不同边幅。[十五点分块、严格凹性与六个边幅](replay/Ω复算说明.md#保留全部坐标置换对称与零对角元的三态选点)

若旧块只允许局部修正，恢复任意频率响应的最少单位根时钟数在平方弦距截止 512 处由九变十。恰在此处，$(7,17,23)$ 的六个排列点可支撑一个隐去新内部态的旧块修正。在原截止 56 下，七个时钟已需要全部 57 个辅助态，九个确定完整响应。[局部唯一性与七时钟下界](replay/Ω复算说明.md#九时钟恢复全频的精确弦距门槛) · [有理证书](replay/ch39-nine-clock-local-uniqueness.py)

原壳的十九个端口能看到 57 个中转态的全部谱，38 个不同谱点中十九个单重、十九个二重。要从单位根网格确定任意频率处的完整响应，固定旧传播块时恰需九个时钟，放开旧传播块时恰需十个。[最小维数表与反例](replay/Ω复算说明.md#时钟数全部可见中转谱与恢复完整响应的门槛) · [有理矩阵证书](replay/ch39-clock-grid-spectrum.py)

采用原三次弦权，76 点传播谱的前三本征值之和 $F$ 在全部正零点高度上严格递增。写 $s=1/(4\gamma^2)$，整个 $0\le s\le1/784$ 都有 $-7.5\times10^{-7}<F'(s)<-7.2\times10^{-7}$。五个有理输入的全谱与统一插值余项覆盖整个区间。[证明与边权范围](replay/Ω复算说明.md#原三次弦权的三个占据态在全部正零点高度上严格排序) · [复算](replay/ch39-cubic-shell-three-level-order.py)

若取最大的三个本征值之和，用同一张图上的两条带荷三角回路可实现六种选点结果。只调整其中一个三角形的共同正整数倍率，六个候选分别成为全部正零点上的唯一最大值。此构造区分了两个坐标轮换相关的三角形。[三态评分、全部零点证明与分差](replay/Ω复算说明.md#三个占据态的极值可以逐个选中六枚候选零点)

76 点球壳的六条带荷边取零点相位时，对每条边独立指定固定正权、每个顶点独立指定固定实对角元，最大传播本征值均随正零点高度严格递增。因此极大化这一整图谱量会偏好更高零点。证明来自简单环的行列式展开和简单路径的余子式展开，覆盖全部正零点高度。[证明与数值精度](replay/Ω复算说明.md#全部正零点高度上的最大本征值排序) · [复算脚本](replay/ch39-magnetic-top-zero-order.py)

三类边各有未知正倍率、旧点与新点各有未知对角偏移时，至多三步的对角返回振幅需要且只需三个合适的旧点才能确定零点高度。与两个已标识的费米子阈值配对，在给定标定例和误差下，六组模拟数据的 30 种跨编号错配都无法给出整数通道数。若用非负闭路实部评分来选零点，长度至多 69966 时，第 11485 至 11491 个零点始终按编号排序，非零绕数有正权时严格递增。[三点反演与阈值检验](replay/ch39-uncalibrated-return-thresholds.py) · [闭路长度的尖锐界](replay/ch39-positive-loop-zero-order.py) · [推导](replay/Ω复算说明.md#边权未标定时三个旧点的返回振幅与费米子阈值)

只在原壳点 $(11,11,25)$ 读取同一张 76 点图的返回振幅，三步即可区分六个候选。一、二步的返回振幅对所有顶点均与相位无关。三步时经过该点的四个带相位三角形共同给出正系数，使读数与 $\operatorname{Re}w$ 成仿射关系。将读数代入原壳的有理质量函数，六个结果与直接质量迹逐一吻合。[最短长度与读数误差](replay/Ω复算说明.md#一个旧球壳点的最短返回振幅同时确定正零点高度与原壳质量读数) · [复算](replay/ch39-three-step-zero-readout.py)

在已知传播矩阵构造的 76 点贝伦德球壳上，取时钟 1，从十九点完整响应的逆矩阵读出一条边的模平方。这个量对各端口分别改变相位保持不变，可用五个精确有理阈值区分第 11485 至 11490 枚正零点。取书中有限射影圆作有序分界，所需的最小整对视界恰为 22277。六个候选的独立物理选择条件仍开放。[推导、精度与上游依据](replay/Ω复算说明.md#有理圆分界与球壳响应中的零点编号) · [复算](replay/ch39-cayley-port-readout.py)

2026 年 11 月 21 日，Lean FRO 与 Mathlib Initiative 联合确认了 Alpöge 的黎曼猜想形式化命题与证明。本仓库取具体正零点的高度包围区间做有限算术检验；物理作用与匹配条件在各节单列。[Lean 与 Mathlib 联合声明](https://leanprover-community.github.io/blog/posts/riemann-hypothesis/)

十九点贝伦德球壳的两个外层共有十五个点，一次坐标对换只固定其中一个。将壳反射与弱中心作奇投影给出系数 $t=1/15$。在指定的统一群面作用中，它固定三个裸逆耦合的比值为 $24/25:16/15:1$。给定能标和共同标定后，允许三个低端规范输入各浮动 $0.07\%$ 即能达到一组两圈高端目标。固定输入中心时，每个回路至少一支逆耦合仍相差 $0.0287$ 以上。[壳投影与输入范围](replay/ch39-gauge-input-cover.py)

对未放大的正面权，从第一个实际零点起，完整四维格点测度中的有界局部场强相关已经指数衰减。这给出了高精度局部匹配与长程 Maxwell 动力学之间的定量障碍。把乘数放入微观作用会改变测度，在完整统一群上加三面圆盘便能测出大于 $0.09222$ 的刚度增量。[连通相关](replay/ch39-haar-correlation-length.py) · [微观放大后的圆盘检验](replay/ch39-amplified-haar-disk.py)

在共轭不变的外部权下，两种有限阶转角的读数可区分前 3200 个实际零点。若只有独立的未放大边界样本，两种相邻候选都要求至少 95% 判对率时，样本数须超过 $10^{22}$。所有结论均附模型假设、书面论证与复算代码。统一能标与绝对标定的来源、长程规范动力学以及引力的定量闭合仍是开放问题。[有限读数](replay/ch39-finite-center-pair-readout.py) · [样本下界](replay/ch39-haar-sample-readout.py)

四维格点的各次常数通量共用有理欧氏度量 $g=I-J/5$。在这一度量上加入 Regge 作用，其长波二次项给出 Fierz–Pauli 动能。取逆格距等于选定的匹配能标、规范与引力共用微观系数，并输入书中的普朗克标尺时，相容的实际正零点恰为第 11485 至 11490 个。这是关于裸作用与给定输入的条件分类。[几何与引力归一](replay/ch39-regge-gauge-scale.py) · [高零点复算](replay/ch39-high-zero-planck-window.py)

在同一度量上，五步 Wilson 核在 $(25-5\sqrt5)/4<m<7/2$ 内恰有三个同定向自由 Weyl 物种。重叠核的统一谱隙等于 $m$ 到最近窗口端点的距离，在边长为三十的倍数时取到。三个物种的平移特征只容许交换共轭的一对，十九点壳上的三阶轮换需要额外的味结构。核与质量窗口的选择、相互作用下的手征测度和质量谱仍待解释。[自由物种复算](replay/ch39-simplex-overlap.py)

在三个轻物种上，允许独立的复五周期系数时，单步 Yukawa 顶点能实现任意投影味矩阵；若要求严格有限程的裸顶点同时解耦另外两个中心动量，两步恰好足够。上下部门只用同一点的同一复背景及其共轭，则质量比被锁定为逐代相同。两支独立复背景已有显式非零 CP 不变量。[味矩阵复算](replay/ch39-period-five-flavor.py)

对 $m=139/40$ 的五步核，显式带两面整数磁通的 $SU(5)$ 周期背景有大于 $1/100$ 的核谱隙。采用未放大的 RH 零点三角面权并独立积分负对角链时，任何正阈值在足够大的有限盒里都以任意给定高置信度被最小奇异值突破。显式概率界保留了面权引起的全部边关联。[磁通与小奇异值的复算](replay/ch39-plaquette-overlap-gap.py)

把费米子的负对角步强制设为四条坐标链的逆积，仍可用两个二维反射实现零模。在未放大的零点面权中，任意固定近零窗口的期望本征值数有正的、正比于可容纳小盒数的下界。对独立负对角链还得到整个厄米核可能能区的逐点覆盖。[闭合链与低谱计数](replay/ch39-closed-link-spectrum.py)

在 $5^4$ 周期盒的一组显式闭合 $SU(5)$ 链上，共轭基本与外平方的重叠指数分别为 $2,7$，中心在左手行列式线上的荷为 $-2+2\cdot7=2\pmod5$。该反例在零点面权的一个正概率开集上稳定，阻碍这个指定模型在全部粗糙背景上选取规范等变的 Weyl 测度。[手征指数反例](replay/ch39-rough-overlap-index.py)

即使对 $\bar{\mathbf5}$ 和 $\mathbf{10}$ 独立选择 Wilson 质量，三个显式背景也覆盖了整个三物种窗口的质量对。每一对质量都遇到一个具有正概率、中心在 Weyl 行列式线上作用非平凡的开集。[全窗口证书](replay/ch39-uniform-center-obstruction.py)

在带行列式圆相位的扩展中，标准轻场超荷给通常和翻转两种赋值。翻转赋值使对角中心逐场平凡，但固定规范链、让单位二向量扫过一个显式圆盘，仍能从边界绕数检出连续手征测度障碍。翻转嵌入在原两圈输入盒所需 $38.20<G_X/G_3<39.00$。[二向量、超荷与动能检验](replay/ch39-plucker-weyl-measure.py)

在 $5^4$ 盒上沿通常电磁方向施加两面有限磁通，虽然五阶中心荷恰好消去，弱同位旋生成元仍在 Weyl 行列式线上留下 $-100$ 的荷。两种 Wilson 质量可在三物种窗口内独立选择。对角磁通的 625 种有序赋值中，460 种具有非平凡 Cartan 荷。[电磁磁通复算](replay/ch39-magnetic-weyl-index.py)

对任意有限阿贝尔链场，若两种物质表示的某个一维荷分量有非零指数，而且允许所有成对对角赋值，则至少一种赋值在同一个弱生成元上留下非零手征行列式荷。在尚未发生模合并的有限整数荷范围内，这项检验恰好要求共同的二次指数律 $I(k)=ck^2$。[有限求和证明与复算](replay/ch39-finite-abelian-weyl.py)

对严格闭合的五步核，若有限周期盒上的单位荷方格主转数全都至多 $2^{-29}$，则 $m=139/40$ 时手征指数精确等于 $-3\operatorname{Pf}(C)$，其中 $C$ 为六个整数磁通组成的交替矩阵。两面单位磁通例给 $I_{\bar5}=-6,\ I_{10}=-18$。在满足同一光滑界的对角场中，各 Cartan 行列式荷全部消去。[光滑磁通指数](replay/ch39-smooth-flux-index.py)

在六个规范与牛顿标定相容的零点上，将共同系数放入完整 $SU(5)$ 微观面权，一个坐标方格距单位不超过 $0.15$ 的条件概率仍小于 $0.184$，满足 $2^{-26}$ 小球检验的概率小于 $2^{-560}$。同格大量方格的计数由单边条件界控制。[零点标定与光滑域的概率](replay/ch39-amplified-smoothness.py)

若要求归一面权既是群上的正定型又严格支撑于 $2^{-26}$ 小球，色裸刚度必须大于 $2^{51}-1/4$，六个牛顿匹配高度的实际值小于一。分段代数面权可以保持裸刚度、保留非零磁通并得到全支撑的核谱隙；四个有理群元素可检出其正定型失败。[紧支撑面权检验](replay/ch39-positive-type-admissibility.py)

在色圆上，第 11485 至 11490 个零点的两个 Fourier 读数要求独立、反向对称微步中某一步的支撑弦半径大于 $0.258$。加入一个共同二值变量后，可在所有步都小于 $2^{-26}$ 时同时匹配这两个读数。[色圆双谐波检验](replay/ch39-coarse-color-harmonics.py)

给定共享状态后独立的 $2^{-26}$ 光滑小转角若同时复现前四个色圆谐波，七个已标定零点的最小状态数都是三。三个不相交的取值区给出下界，三态构造以区间算术认证。[四个谐波的状态数](replay/ch39-color-moment-rank.py)

对均匀十九点贝伦德球壳，六个牛顿匹配高度的四个色圆谐波均排除条件第一谐波在全部三点轨道上相同。只区分一个三点轨道就足够，重数可取 $1,2,15,1$。第 $3200$ 高度的同一检验用四个完整壳层 $1,6,9,3$ 即可通过。[实际球壳权重复算](replay/ch39-shell-moment-weights.py)

同时匹配第五个色圆谐波时，六个牛顿匹配零点均要求一个正概率小于 $1/54$ 的条件值区间。十九点均匀壳上任意赋值都不够，每点附加同样多的等概率标签时，最小数恰为三。三标签构造给出五十七个联合状态。[第五谐波与贝伦德壳扩充](replay/ch39-fifth-shell-harmonic.py)

六个牛顿匹配高度的前五个色圆谐波，任意均匀共享标签空间的精确最小数为 56。将十九点壳等重扩成三张时，57 状态构造可在每张壳内保持所有坐标置换及原十五点外层。[等权极值与三壳分配](replay/ch39-equal-fifth-cardinality.py)

固定牛顿标定的实幂色圆面权在第 $30484478$ 个 Fourier 谐波首次变负，任何给定共享背景后独立、反向对称且弦半径至多 $2^{-26}$ 的有限微步过程都给正值。选相邻整数微观幂并微调能标，可恢复单面正定型、保留相同六个零点及精确牛顿匹配。[完整色圆与整数微观标定](replay/ch39-full-color-obstruction.py)

四维单纯形格上恰有十种无向原始时间切片使每胞只跨相邻两层。对保持其反射的非负玻色局部权，两层法向转移精确分解为 $AA^\dagger$，包括相应的紧支撑或非整数零点面权。[切片与传递正性](replay/ch39-simplex-reflection-slices.py)

未放大的零点规范测度在反射时间上的完整非真空转移谱满足 $\lambda_j/\lambda_0\le q^2$，其中 $q$ 为单边条件影响界。取六个规范与牛顿匹配高度但只用单份面权时，所有有限切片均有 $a\Delta E>20.39$。[有限截面的完整传递谱隙](replay/ch39-transfer-gap.py)

在 $4^4$ 周期格上采用平方边长 Lebesgue 测度时，固定任意正四体积与任一非零实 Regge 系数，显式有限截断积分可超过任意给定界。六个零点的固定规范面权和任意窄的正宽度局部体积带均保留这个障碍。平直背景上，四步周期的全部 255 个非零动量各有一正、十负、四零方向。[固定体积的证书](replay/ch39-regge-fixed-volume.py) · [逐动量的证书](replay/ch39-regge-conformal-mode.py)

用局部无量纲形状界和正的宇宙学系数，可构造能归一且时间反射为正的有限格 Regge 测度，并唯一调到任意给定平均四体积。若精确锁定总体积，两个半区的体积涨落给负反射期望。四构型计数例的精确值是 $-1$，指定软体积权给 $-1/3$。[体积与反射复算](replay/ch39-regge-volume-reflection.py)

对上述带局部形状界的连续长度模型，只以总体积改变权时，时间反射正性精确要求正宇宙学系数的非负指数混合。同一平均体积下，单一系数给出最小方差；曲率系数为零时相对方差至少 $1/1920$。在 256 条二值边上另有只需有限有理计数的尖锐涨落界。[体积权与涨落复算](replay/ch39-volume-fluctuations.py)

在六个零点共用的规范与牛顿标定下，给 256 条短边各取三个代数长度，精确锁定原总体积。一对体积改变量相抵的边，其曲率权变化超过 $14400$ 比特。在等重计数模型中，正号作用下出现任何变边的概率小于 $2^{-14383}$，负号作用下有边保持原值的概率小于 $2^{-14386}$。[有限边长与共同系数](replay/ch39-calibrated-length-switches.py)

让全部平方边长都连续变化，施加局部形状界并固定平直总体积，六个匹配零点共用的系数使每胞有符号 Regge 作用低于或等于 $1/400$（整转面积单位）的概率小于 $2^{-410000n}$，$n$ 为胞数。证明给出几何开集和一致于格尺寸的测度界，也覆盖按体积加权的平均体积模型。[全体边长的曲率界](replay/ch39-calibrated-curvature.py)

在形状受控的连续长度模型中，要求平均四体积等于平直参考体积时，宇宙学体积系数与六零点共同曲率系数之比严格介于 $1/50$ 与 $600$。恢复正号曲率支的单位得 $\Lambda_{\rm bare}\ell_{\rm P}^2>2.6\times10^{-11}$，从而排除把这个裸系数直接等同于书中 $10^{-122}$ 视界曲率的方案。[微观体积系数复算](replay/ch39-cosmological-volume-scale.py)

把带符号的 Regge 曲率逐块求和，再按物理体积平均，其迹曲率在共同标定下仍满足 $\xi\ell_{\rm P}^2\langle R/4\rangle_{\rm vol}>2.6\times10^{-11}$。固定平直总体积时还得到同时适用于全部分块的高曲率体积分数下界。[分块曲率复算](replay/ch39-block-curvature.py)

在用于曲率下界的正、负两个周期几何上，任意偶边长块的仿射标量边界条件都精确给出平直粗度量。其体积密度与实际体积密度之比分别约为 $1.005585$ 与 $1.019587$。[标量边界响应与粗度量](replay/ch39-scalar-block-metric.py)

在单坐标边长变形中，原等面零点规范刚度与标量度量恰在平直参数 $u=0$ 相容。按实际几何构造 Whitney 规范动能后，还有唯一非零相容点 $u=9-\sqrt{73}$，全部六个通量方向的二次型成比例。[标量与规范动能复算](replay/ch39-maxwell-block-metric.py)

五个短步的完整置换对称使标量与规范的平均二次响应共享标准共形度量。要求各方向等重、分别复现六个匹配高度中所选高度的前五个色圆谐波时，最小等权联合标签数是 280。十九点贝伦德壳每点等重扩充时恰需 15 个标签，共 285 态。[几何方向与贝伦德壳](replay/ch39-shell-metric-orientations.py)

只要求五方向总平均匹配五个色圆谐波时，最小等权标签数为 60，十九点壳每点只需五个标签、共 95 态。任何达到上述数目的构造，至少四个方向各有一个谐波偏离目标超过 $1.33\times10^{-7}$。[总平均与方向分辨检验](replay/ch39-pooled-shell-orientations.py)

在五种等重的 $u=1/3$ 几何方向上，标量边界能量与色圆谐波的协方差精确恢复各方向的偏差。95 态壳的稀有方向留下绝对值超过 $1.30\times10^{-8}$ 的混合读数。即使逐方向容许 $10^{-12}$ 误差，均匀十九点壳仍至少需要 285 个联合态。[标量与色圆的联合读数](replay/ch39-mixed-direction-readout.py)

六个零点的前五个色圆谐波已有纯整数微步复算。每个非停留概率保留 42 个二进小数位即可在逐方向的 285 态壳上达到 $10^{-12}$ 误差，95 态壳的总平均构造用 41 位。数值目标的 30 个输入区间也可独立重算。[有限二进色圆证书](replay/ch39-dyadic-color.py)

每步弦半径至多 $2^{-26}$ 时，六个零点各自所需的最少微步数落在约 $5.77\times10^{15}$ 的 325000 步宽整数区间内。限二次幂步数时精确最小值为 $2^{53}$，并与逐方向 285 态或总平均 95 态贝伦德壳同时可达。[极小圆弧步数证书](replay/ch39-arc-step-count.py)

四面体的三种两两配对组成一个递移经典轨道，轨道不变的标量条件律无法供给所需的稀有谐波权重。改用无定向和两种定向的两个轨道即可实现 285 态最小构造；在原配对基上取秩一、二的有理不变投影也精确实现相同读数。[四面体几何标签复算](replay/ch39-geometric-shell-labels.py)

若用四面体三个配对作为味基，几何对称性在每方向 57 个壳与定向状态中强制九个三味 CP 行列式为零，其余 48 个可用同一组高斯有理协变质量矩阵同时取非零值。实际 CKM 参数仍开放。[味稳定子与 CP 复算](replay/ch39-matching-flavor-stabilizers.py)

不增加格点场分量，沿选定方向的五点组可以在三个 Wilson 轻中心上精确实现全部配对置换。但裸动能在四面体固定的余动量射线上以二、三阶项区分三个中心，阻碍将这些操作提升为全动量的局域动力学对称。[五点胞与三味色散](replay/ch39-taste-pentamers.py)

对整个三物种质量窗，用单步虚部的严格递增五次多项式可配平三个轻锥的全部二、三阶色散并保留自由谱隙。五次在该类中最小；固定原 Wilson 项时，四阶的两个独立动量不变量给出不可消去的差。[三味色散改进](replay/ch39-weyl-dispersion-improvement.py)

同时改进动能与 Wilson 标量时，对任意指定有限阶 $K$，至多 $8K-3$ 步可以配平三个轻锥的展开并保留至少半个原自由谱隙。对给定的有限程 Clifford 核类型，保持邻近重中心又要求 $32r\ge K+1$，其中 $r$ 是最远路径长度。[任意有限阶的构造与范围下界](replay/ch39-finite-taste-jets.py)

任意上述有限阶轻锥改进都继承足够光滑单位磁通上的指数 $-3$。沿一个素数阶对角族同时避开两种核的全部奇点，有限求和迫使规范中心在某个正概率开集上具有非平凡手征行列式荷。[素数阶中心障碍](replay/ch39-prime-center-obstruction.py)

在 $SU(3)\times SU(2)$ 链上，一参数对角族就强制出现核可逆而弱中心给负号的粗糙开集。加入协变平行的单位基本希格斯且采用共同调节器时，$SU(4)$ 的共轭配对与实型外平方给出全约化可逆域的手征测度线截面。[弱中心与希格斯约化](replay/ch39-electroweak-stabilizers.py)

在共同调节器下，$\sqrt3 C\eta<g(U)$ 且 $\eta<1$ 给出可构造手征测度的近似平行希格斯开域。非平凡中心背景上的单位希格斯球有全域截面障碍，由此得到任意两支逐点正交希格斯场的输运偏差下界。[书面推导](replay/Ω复算说明.md#有隙手征测度允许多大的希格斯输运偏差) · [代数复算](replay/ch39-higgs-measure-domain.py)

在指数为 $(2,7)$ 的 $5^4$ 背景上，逐点单位希格斯场的每格点最小动能介于 $1.82679944$ 与 $1.82679945$，最低动量唯一。中心荷还给任意有限盒上的第二基本协变拉普拉斯本征值一个依赖费米子谱隙与标量电阻的下界。[推导与能量定义](replay/Ω复算说明.md#中心带荷背景上的希格斯最低动能) · [有限谱证书](replay/ch39-higgs-laplacian.py)

在同一个 $5^4$ 背景上把目标改为每条边平方偏差都小于 $0.50898379$。逐点共同归一的基本表示最少恰需三份，三份场的最优最大代价落在宽度 $2\times10^{-11}$ 的严格区间内。[秩下界与构造](replay/Ω复算说明.md#每条边都满足同一希格斯偏差上限需要几份基本表示) · [复算程序](replay/ch39-higgs-maximum-edge.py)

逐边平方偏差的全副本最优值由六个有限代数方程唯一隔离在指定盒内。三份即可精确达到，全部最优场由正交三标架参数化。在该带荷链的整个规范轨道上，三份场的列行列式给出手征相位；增至四份及以上，仅在最优场上就出现拓扑障碍。[取等分类与等变相位](replay/Ω复算说明.md#三份基本场的精确最优值与手征相位) · [精确最优值证书](replay/ch39-higgs-exact-optimum.py)

在距粗糙参考规范轨道小于 $2\cdot10^{-12}$ 的整块开集上，三份场的近最优域可用四条和乐构造非零等变手征测度。四份及以上在每条扰动链上仍遇到相位障碍。六种匹配的零点规范权都给该开集正概率。[开域构造](replay/Ω复算说明.md#把三份场的手征相位推广到正概率粗糙开集) · [和乐间隙证书](replay/ch39-higgs-rough-open-set.py)

将三副本取为四面体三配对空间后，行列式单位相位的四次幂同时满足配对置换与规范中心荷。每方向 57 个贝伦德壳状态全部允许此相位，56 个能协变选取最优密度，48 个能协变选取有序最优场。[球壳与手征相位](replay/Ω复算说明.md#贝伦德球壳上的配对置换手征相位与三份场的选取) · [有限枚举](replay/ch39-shell-higgs-phase.py)

固定三模最优输运概率，前五项零点色圆谐波要求的稀有质量迫使独立均匀标签最少为四。四标签和直接采用十九点贝伦德壳的两项构造，对第 11485–11490 个零点全部通过 $2^{53}$ 个有界微步的精确匹配认证。[算术—输运联合构造](replay/Ω复算说明.md#用同一组三模权重匹配六个零点的极小圆弧谐波) · [区间复算](replay/ch39-higgs-arc-weights.py)

第六个零点色圆谐波排除原四标签方案及其全部重新调参。固定最优三模权重时，三个有理多项式共同给出至少五个均匀标签，五标签和十九点贝伦德壳的六节点构造分别达到六项精确匹配。[第六项与最小数证明](replay/Ω复算说明.md#第六项零点谐波要求第五个均匀标签) · [复算程序](replay/ch39-higgs-sixth-harmonic.py)

对六个匹配零点，前六项谐波恰需 76 个等权状态，允许 $10^{-12}$ 的逐项误差仍排除 75 态。十九点贝伦德壳乘四维内部空间可精确达到。五方向分别匹配需 380 态；仅匹配总平均时，一般标签需 80 态、均匀壳需 95 态。[六谐波最小壳计数](replay/Ω复算说明.md#六项极小圆弧谐波恰需七十六个等权状态) · [有限证书](replay/ch39-sixth-shell-cardinality.py)

从零点色圆面权直接取最近邻接受率，可在 $2^{29}$ 点有限环上同时逼近前 $30484478$ 项谐波，保留首次负号。另一个按剩余圆周质量停住的有理过程在最短 $2^{28}$ 步得到同一有限分布。[有限圆环构造](replay/Ω复算说明.md#用当前位置决定极小圆弧的跳转概率) · [弦长与误差证书](replay/ch39-local-color-dynamics.py)

在固定有限 $SU(5)$ 子群内，所有距单位小于 $1/2$ 的生成元产生阿贝尔子群。放宽为有限代数路径后，25 个最少等权 Weyl 端点可精确实现 Haar 一次共轭及两端点的交换子均值 $24/25$；每个非恒等端点恰需 168662972 步。[非交换极小圆弧](replay/Ω复算说明.md#非交换色方向的有限矩阵群障碍与二十五个端点) · [有限相位证书](replay/ch39-finite-nonabelian-arcs.py)

十个二维转动和正的代数节点给出任意指定次数的 $SU(5)$ Haar 求积。在六个匹配零点的放大面权下，至多百万面的有限格上，单边次数至多四且模至多一的多项式期望可统一逼近到 $10^{-20}$。[有限格求积与尺度](replay/Ω复算说明.md#完整非交换面权的有限代数求积) · [四阶 Haar 核与误差证书](replay/ch39-su5-weighted-cubature.py)

利用完整外代数行列式与精确特征标卷积，实际算出六个零点在放大 $SU(5)$ 单面上的实迹均值，从 $1.540434462$ 递减至 $1.538878040$，相邻差均大于 $0.00019506$。单样本方差在 $9.55$ 与 $9.57$ 之间。[六行结果与公式](replay/Ω复算说明.md#六个零点在完整放大单面上的平均实迹) · [整数卷积证书](replay/ch39-amplified-su5-trace.py)

六个匹配高度的放大 $SU(5)$ 面两两粘合并平均边界标架，得到 $0.08561<H<0.08580$ 的方向刚度。将此两面因子乘入裸色边界读数后，对同一目标 $I_3\ge35$ 的公共标定至少有一项误差大于 $1.4608$。[两面边界曲率](replay/Ω复算说明.md#两张放大面粘合后的边界刚度) · [Casimir 卷积](replay/ch39-glued-face-stiffness.py)

六个匹配高度的真实三角三面圆盘都增加正的各向同性边界刚度，裸面与装饰面的共同标定误差至少为 $0.0445$。单面卷积最慢的非平凡模式均在弱双重态，其他非基本块范数小于 $0.0448$；任意面数的基本 Wilson 迹有显式双指数式。[三面圆盘与卷积](replay/Ω复算说明.md#三面圆盘的统一阈值与面卷积的最慢模式) · [全表示谱界证书](replay/ch39-triangular-disk-threshold.py)

把每个粗面剖成三个独立内辐条三角后，完整四维共享粗边格的总条件影响小于 $0.245$。四次和五次卷积面权下，简单中心带荷 Wilson 回路分别有底数 $0.74$ 和 $0.043$ 的最小模五填充面积上界。[四维边界影响与面积律](replay/Ω复算说明.md#三角细分后完整四维粗格上的边界影响与-wilson-面积界) · [有理常数](replay/ch39-refined-four-dimensional-mixing.py)

实际三面剖分的完整四维粗格上，非零中心荷的坐标矩形 Wilson 迹满足 $|\mathbb E W(R,T)|\le0.147^{RT}$。加入原有 $\kappa\le1/8$ 的粗边弱平面伴随输运后，底数可取 $0.171$。[薄层中心变换与面积律](replay/Ω复算说明.md#三面细分四维格的矩形-wilson-面积律) · [有限条带复算](replay/ch39-three-face-rectangle-area.py)

协变平行的基本希格斯落在弱平面时，放大面权约化为 $SU(4)$ 类函数。算出六个高度的基本与外平方输运率；在四次、五次卷积四维格上，完整基本 Wilson 迹距单态值 $1/5$ 分别按 $0.572^{RT}$、$0.033^{RT}$ 控制。[约化与单态余量](replay/Ω复算说明.md#平行希格斯约化下的-wilson-读数与单态余量) · [四行特征标复算](replay/ch39-higgs-reduced-wilson.py)

对完整 $SU(5)$ Haar 边增加有限希格斯动能后，球冠概率与 $SU(4)$ 条件纤维给出 Wilson 期望距平行约化的显式误差。在所列百万量级有限格计数和 $\kappa=2^{115}$ 下误差小于 $10^{-7}$。[有限动能比较](replay/Ω复算说明.md#有限希格斯动能系数如何逼近平行约化) · [常数证书](replay/ch39-finite-higgs-pinning.py)

在 $5^4$ 周期格上，有限希格斯动能使手征测度截面有了显式概率界。取 $\kappa=2^{115}$ 时，核谱隙超过 $1/100$ 的截面域概率大于 $2^{-1564585}$；取所列更大有限系数后，有隙截面域的概率超过 $99.9\%$。[谱隙与概率证明](replay/Ω复算说明.md#有限动能下手征测度截面的概率) · [整数证书](replay/ch39-higgs-gap-probability.py)

对任意有限 $\kappa\ge0$，用四列希格斯标架和一条独立对角边的复读数，可以在满玻色概率开域上构造光滑等变手征测度截面。有隙区域内额外剔除集的实余维至少二。[构造与例外集](replay/Ω复算说明.md#一条对角边确定满概率域上的手征测度相位) · [Wronskian 复算](replay/ch39-spectator-measure-phase.py)

在每个顶点读取同一方向对角边的两个复坐标，可将满概率手征相位选取得与全部格点平移相容，额外缺陷仍有至少二的实余维。[平移等变相位](replay/Ω复算说明.md#与格点平移相容的手征测度相位) · [插值与概率复算](replay/ch39-translation-measure-phase.py)

在共同谱隙至少为 $\delta$ 的近似平行希格斯邻域，原五步核的极分解测度截面具有体积无关的局域性界。距边变分支撑 $D$ 的背景改动对测度流的影响至多 $2^{45}\delta^{-4}(1+\delta^2/2^{18})^{-2D}$。[测度流的距离估计](replay/Ω复算说明.md#有隙希格斯邻域中测度流的距离衰减) · [有限矩阵复算](replay/ch39-local-measure-current.py)

给定任意正谱窗口和置信度，存在显式有限盒，使 $\bar5,10$ 两核同时出现近零模。概率界对所有基本希格斯动能系数一致，严格平行 $SU(4)$ 约化也适用。[大盒近零谱](replay/Ω复算说明.md#任意希格斯动能强度下的大盒近零谱) · [常数复算](replay/ch39-higgs-uniform-low-spectrum.py)

在有序正交基本希格斯模型中，三份场留下的 $SU(2)$ 已足以让两个核在大盒同时出现近零模。四份场要以固定置信度维持 $1/100$ 的共同谱隙，有限动能系数随盒边长的增长阶恰为对数。[正交场数与固定谱隙](replay/Ω复算说明.md#维持固定核谱隙需要几份正交希格斯) · [双重态代数证书](replay/ch39-higgs-rank-gap.py)

四份正交基本场强约束规范边时，简单 $P$ 步 Wilson 回路的归一实迹亏量首项为 $9P/(5\kappa)$。在 $\kappa=2^{115}$，三角读数乘以 $\kappa$ 后的亏量距 $27/5$ 小于 $1/2500$，对六种算术面权和任意该型盒一致。[四标架 Wilson 涨落](replay/Ω复算说明.md#四份基本场保护谱隙时的局部-wilson-涨落) · [矩与误差证书](replay/ch39-rank-four-wilson.py)

在 $\kappa=2^{115}$ 的四标架模型中，只更换一张三角面的零点编号，其基本 Wilson 实迹的期望即可区分全部六个高度。五个相邻差乘 $\kappa^2$ 后均大于 $0.00268976$。[六个高度的三角响应](replay/Ω复算说明.md#强希格斯动能下六个零点的三角读数差) · [协方差与零点区间](replay/ch39-pinned-height-contrast.py)

在完整周期格上同时更换所有三角面的零点高度，任一基本三角 Wilson 实迹的平均仍严格区分六个高度。对两种 Kuhn 三角类型，五次相邻更换的读数差乘 $\kappa^2$ 后均分别大于 $0.01075$、$0.01254$（$\kappa=2^{115}$）。[全格同高度响应](replay/Ω复算说明.md#全格同时更换零点高度时的三角响应) · [面型与影响界证书](replay/ch39-homogeneous-height-response.py)

若六个同高度格模型中的每一个都要求至少 $95\%$ 判对率，则顶点数乘独立构型数必须大于 $6700\kappa^2$。达到 $180000\kappa^2$ 后，全格平均面读数足够分类（$\kappa=2^{115}$）。[高度识别的数据量](replay/Ω复算说明.md#用有限次抽样识别全格的零点编号) · [信息界与分类常数](replay/ch39-height-information.py)

十九点贝伦德壳的重子三重相位在任一规范边上的破缺由两端弱平面的两个主角精确决定。四标架模型中两表示的平均破缺乘 $\kappa$ 后分别近于 27、81；最近弱平面输运可在指定有隙域恢复选择定则。[壳相位与规范输运](replay/Ω复算说明.md#贝伦德壳的重子三重相位在规范边上破缺多少) · [主角证书](replay/ch39-shell-triality-leakage.py)

贝伦德壳的三重相位可保持每条弱平面输运而在费米子测度上带荷。$5^4$ 电磁磁通给 $J=100$；已有一份平行弱基本向量时，第二个独立平行方向使所有有隙背景的三重 Jacobian 恒为一。[三重 Jacobian 检验](replay/Ω复算说明.md#贝伦德壳三重选择定则的费米子测度检验) · [625 个磁通赋值](replay/ch39-shell-triality-jacobian.py)

若把贝伦德壳三重作用提升为逐点离散规范作用，连续 $U(2)$ 行列式边与三次根边会共同进入测度荷。$5^4$ 盒的 25 个磁块给出 $I(S)=16,\ J=32$，产生非平凡三重相位。[混合磁通反例](replay/Ω复算说明.md#将壳的三重作用提升为逐点规范作用会出现什么) · [区间惯性证书](replay/ch39-local-triality-mixed-flux.py)

在 $U(2)\times\mathbb Z_3$ 有隙模型中保留原物种，允许任意整数行列式荷的 $SU(2)$ 单态补场。四种有限磁通证明至少要加四个，共轭配对恰好达到。[最少补场](replay/Ω复算说明.md#局域三重模型的最少行列式特征标补场) · [四背景荷表](replay/ch39-triality-mirror-minimum.py)

若保持残余规范对称的质量仍保留全部原轻物种，则轻补场的行列式荷平方和至少为四，等号时带荷补场谱唯一。每个连续统轻副本给标准归一残余阿贝尔一圈系数至少增加 $8/9$。[质量配对与跑动](replay/Ω复算说明.md#保留轻手征账本时补场留下的跑动阈值) · [阈值复算](replay/ch39-light-spectator-threshold.py)

按贝伦德壳的同一超荷函数为新增物种赋三重荷，纯超荷单态无法修复局域测度。两套共轭磁通证明，在完整 $SU(5)$ 多重态中唯一最小补全是 $\mathbf5\oplus\overline{\mathbf{10}}$，新增复维数十五。[统一多重态与阈值](replay/Ω复算说明.md#将补场提升到弱色群及完整统一多重态) · [两探针权表](replay/ch39-triality-unified-multiplets.py)

局域三重边场若平坦但绕周期一周有非平凡相位，$5^4$ 粗糙背景仍给 $I(DS)=19,\ I(DS^{-1})=18$。给出只涉及行列式方格平滑性或谱隙与盒长的充分条件，在全部平坦扇区恢复截面。[平坦和乐反例与充分条件](replay/Ω复算说明.md#平坦的三重边场是否足以避开混合障碍) · [五十个厄米块](replay/ch39-flat-triality-holonomy.py)

沿用 $1$ TeV 起点的一圈规范跑动，一份完整镜像代任意分裂仍留中心输入最小偏差 $0.08719933\ldots$。两份、三份实现三支精确相交的最小质量比约为 $1.578\times10^6$、$13552.33$。[镜像阈值的下界与达到式](replay/Ω复算说明.md#镜像阈值能否使三支一圈耦合精确相交) · [一圈区间证书](replay/ch39-mirror-threshold-hierarchy.py)

沿用一份镜像代，改用两圈规范及一圈 Yukawa 跑动后，$Q,L$ 共同阈值取 $7.39$ 至 $9.49$ TeV 范围内的适当值可使三支恰相交。交点位于 $(4.676,4.827)\times10^{14}$ GeV。[两圈交汇与假设](replay/Ω复算说明.md#一份镜像代在两圈方程中的交汇) · [区间积分](replay/ch39-two-loop-mirror-crossing.py)

用一对矢量型完整多重态及一个对角伴随期望值，可用全实参数产生 $Q,L$ 轻、$u,d,e$ 重的质量关系。沿该受限阈值族认证两圈三支交点在 $(5.27,5.81)\times10^{14}$ GeV。[规范不变质量与交汇](replay/Ω复算说明.md#由伴随标量产生的矢量型阈值与两圈交汇) · [区间证书](replay/ch39-vectorlike-adjoint-threshold.py)

要求完整 $SU(5)$ 顶点与贝伦德壳的逐物种三重相位同时闭合时，十五维物质空间上最小紧实代数为 $\mathfrak{su}(5)\oplus\mathfrak{su}(10)$。十维块中一条重根可被相位投影拆出单独矩阵单位。[重生成元与代数闭合](replay/Ω复算说明.md#完整规范顶点在壳三重相位下生成的李代数) · [有限矩阵单位证书](replay/ch39-triality-gauge-closure.py)

两份带不同离散荷的矩阵标量可留下标准模型规范群与贝伦德壳三重相位。对指定互补投影真空，六次势可选出色三平面，所有四次势都使一个不等价的星形构型同能。[真空与势的次数](replay/Ω复算说明.md#保留壳三重相位的色弱真空与六次势) · [整数收缩证书](replay/ch39-triality-locking-vacuum.py)

在规范化标量动能下，三重相位真空给出全部 111 个有质量的规范方向。在 $\mu_V=\sqrt{2}\,v g_{\rm low}$ 处，三支的重矢量一圈对数匹配相等。[重矢量谱与匹配尺度](replay/Ω复算说明.md#保留三重相位的真空中的重规范玻色子) · [生成元与权迹证书](replay/ch39-locking-vector-spectrum.py)

保持壳对称性的弱瞬子要求轻家族数是三的倍数。三代时可显式抵消两个高能规范因子的立方反常，使额外物质全部有质量，同时留下 45 个轻手征分量。[三代与重质量构造](replay/Ω复算说明.md#三代手征物质与不破坏壳相位的重费米子质量) · [配对与反常证书](replay/ch39-three-family-locking-masses.py)

选定六次势的五个系数后，四百个实标量分量给出 111 个规范轨道零方向、一个单态相位和 288 个有质量方向。最小正质量平方为 $(5-\sqrt{13})v^2$。[全谱与三支阈值指数](replay/Ω复算说明.md#六次势的物理标量全谱) · [整数质量矩阵](replay/ch39-locking-scalar-spectrum.py)

同一个三代模型计入全部带荷标量、重矢量与重费米子后，在一圈匹配下可重现三支输入。含有限项的一例给 $v\in(7.5628,7.5630)\times10^{14}$ GeV，六个重 Yukawa 的几何平均比约为 $4.61\times10^{-5}$。[耦合匹配与层级条件](replay/Ω复算说明.md#用同一组色弱真空质量匹配三支低能耦合) · [区间证书](replay/ch39-locking-coupling-match.py)

把重质量比取作单零点强度时，指定低能中心值和两支高能 $\alpha\le1/4$ 只准许第 52 个零点。一个独立的有限候选是十九点壳最短弧的四次交替抽样，概率精确为 $6/19^4$，同样允许三支耦合匹配。[零点编号、敏感性和最短弧](replay/Ω复算说明.md#由一圈质量层级检验零点强度与十九点壳的最短弧) · [区间与整数证书](replay/ch39-shell-zero-mass-hierarchy.py)

在十九点壳的三态有限传播中，重质量比窗口唯一选出三条最短弧，精确返回为 $361/7840980$。加入任意下一层等权边，即使每条边独立选择相位，返回也超过窗口。[最短弧与连接相位](replay/Ω复算说明.md#三态有限传播对最短弧的选择与相位障碍) · [有限矩阵证书](replay/ch39-shortest-arc-transfer.py)

在十九点壳首个含环截断上，边权取 $(12/d)^p$ 并将 RH 相位写入三角环时，三次是满足重质量匹配的最小非负整数幂。六个高零点留下严格递增、约 $10^{-23}$ 的相邻分裂。[含环壳与长度衰减](replay/Ω复算说明.md#首个含环球壳截断中的零点相位与衰减次数) · [有理函数和区间证书](replay/ch39-weighted-arc-zero-phase.py)

用同一零点提供球壳环相位与规范面权，并取格距 $1/v$、树级色刚度 $1/g_{\rm low}^2$ 时，固定中心输入只有第 7003 个零点给出书中五位数字的裸普朗克标度。改变弱耦合约万分之 0.71 即可使原六个高零点分别精确对中。[联合标度与输入灵敏度](replay/Ω复算说明.md#同一零点下重新联立球壳质量与裸牛顿标度) · [相邻零点区间证书](replay/ch39-common-shell-planck-scale.py)

联合规范与裸牛顿标度的匹配对输入分辨率敏感。允许三支低能耦合相对中心各改变百万分之一时，共有 182 个正零点能精确对中同一标度，完整范围是第 6913–7094 个。[输入窗的完整计数](replay/Ω复算说明.md#百万分之一输入窗能容纳多少个正零点) · [端点证书](replay/ch39-zero-input-resolution.py)

即使独立离散边场取单位，三代手征物质在一个完全有隙的粗糙连续环面背景上仍带测度荷 144。任何在该真空具有普通对称质量的重场都无法修复这个反例。其一般条件是线场指数满足平行四边形恒等式。[二次指数律与有限格反例](replay/Ω复算说明.md#无离散边场时连续稳定子强制的指数平行四边形律) · [环面权证书](replay/ch39-diagonal-index-quadraticity.py)

三代在所构造磁通上的整数超荷测度荷是 $-288$，障碍延伸到非对角 $H$ 链的正 Haar 测度开集。允许五维和十维分别改用有限路径核时，非零平滑指数仍足以推出某处的开集反例。[超荷与开集](replay/Ω复算说明.md#超荷中心在非对角开集上的测度障碍) · [有限检验](replay/ch39-hypercharge-open-obstruction.py)

对任意满足方格小转数界的对角连续链及平坦三重边场，在其整个规范轨道的某个开放邻域内存在光滑等变测度。例子具有非零指数，并在保持壳对称性的作用量下排除 $\Delta B=1$ 局域项。[非零磁通轨道与测度](replay/Ω复算说明.md#非零平滑磁通轨道附近的手征测度与重子选择定则) · [Pfaffian 权证书](replay/ch39-smooth-flux-measure-orbits.py)

固定生成树后，可在一整族任意有隙色链、足够小的弱和乐及 81 种平坦三重周期扇区上，用同一有限矩阵公式选择规范等变测度。该域包含非交换色链和非零磁通。[全域配对与误差界](replay/Ω复算说明.md#在整个有隙色链族上选择手征测度) · [权与扰动预算](replay/ch39-global-color-measure.py)

电弱希格斯的壳荷为一时，保持其方向的群为 $U(3)\times\mathbb Z_3$。每代七个带荷分量与其共轭精确配对，因而即使离散边有粗糙磁通，也能在有隙的约化背景上构造测度并禁止 $\Delta B=1$ 局域项。[电弱希格斯与重子三重性](replay/Ω复算说明.md#电弱希格斯留下的重子三重性与粗糙边上的测度) · [精确权配对](replay/ch39-higgs-baryon-triality-measure.py)

加入每代一个中性右手分量后，可写出即使希格斯为零也有定义的局域 Wilson–Yukawa 多项式。自由破缺背景只有一个轻动量锥，希格斯恒零时十六个角点全部恢复。[有限作用量与镜像谱](replay/Ω复算说明.md#希格斯为零时仍有定义的-wilsonyukawa-有限调节器) · [协变性与角点证书](replay/ch39-polynomial-wilson-yukawa.py)

壳三重性允许的轻场重子数破坏算符最低为维数 15，同时保持 $B-L$ 时最低为 18。只含守恒双线性的四步 Wilson–Yukawa 模型有过强的连续重子数对称性，无法直接产生三代弱瞬子顶点。[最低维数与瞬子检验](replay/Ω复算说明.md#重子三重性允许的最小重子数破坏算符) · [Grassmann 证书](replay/ch39-baryon-triality-operator-floor.py) · [饱和维数、导数范围与精确复算](standalone/ch39-baryon-triality-exterior-census/README.md)

五步调节器取质量 $1/16$ 时每个显式家族只有一个自由锥。对平滑对角背景，三份账本的重子及轻子指数均为弱丛第二陈数的三倍，并有有限盒上恰等于三的例子。[单锥与三代指数](replay/Ω复算说明.md#单锥五步核与三代重子轻子指数) · [磁通权证书](replay/ch39-one-cone-baryon-index.py)

在 $2^4$ 格的显式混合磁通上，三代十二费米子局域插入确实饱和全部零模。固定背景未归一化的积分模至少为 $8(0.99)^{720}/16^5$。[十六格零模与非零插入](replay/Ω复算说明.md#十六个格点上的十二费米子零模饱和) · [有理框架与球算术证书](replay/ch39-saturated-twelve-weyl.py)

在 $2^4$ 格上构造纯 $SU(2)$ 的奇指数弱链。十二份双重态的实配对使三代 $QQQL$ 乘积的费米子积分处处同号，故对任意严格正的可积弱规范权，完成规范链积分后仍有非零的 $\Delta B=\Delta L=3$ 顶点。[纯弱积分与定号证明](replay/Ω复算说明.md#纯弱规范场积分后的非零三代顶点) · [128 阶谱证书](replay/ch39-pure-weak-integrated-vertex.py)

在十六格纯弱模型中，逐面代入先前六个 RH 高度，三代重子数顶点的归一化期望均大于 $2^{-9472}$。任意更换全部面上的这六个编号，相对变化小于 $2.576\times10^{-7}$。[零点面权下的有限下界](replay/Ω复算说明.md#rh-面权下三代重子数顶点的有限下界) · [区间与体积证书](replay/ch39-rh-weighted-weak-vertex.py)

在全部纯弱链的有隙部分之上，为色场及超荷打开显式的正体积邻域。选用给定的条件 Haar 权后，RH 面权下全 $H$ 链积分的三代顶点模仍大于 $2^{-9474}$。[色、弱、超荷波动与相位误差](replay/Ω复算说明.md#加入色场与超荷波动后的有限顶点) · [行列式连续界](replay/ch39-full-gauge-vertex-neighborhood.py)

所有 $L\ge2^{22}$ 的周期盒都有显式的纯弱奇指数链。其每个方格距单位至多 $360464/L^2$，Wilson 作用的上界与体积无关。[平滑纯弱构造](replay/Ω复算说明.md#任意足够大盒上的平滑纯弱奇指数与一致作用界) · [截面与压缩误差证书](replay/ch39-smooth-pure-weak-index.py)

平坦规范匹配允许两个独立的标量曲率耦合。第 7003 个零点精确对中裸普朗克中心值所需的最小最大耦合为 $40.31438\ldots$，并强制标量交换产生至少 $944$ 的 $R^2$ 系数。[曲率耦合与可辨识性](replay/Ω复算说明.md#平坦规范数据对标量曲率耦合的辨识界限) · [曲率响应证书](replay/ch39-curvature-higgs-identifiability.py)

在含全部桥接费米子及矩阵标量的积群模型中，两圈规范跑动使 $SU(5)$ 在一圈匹配点的初始导数变正，$SU(10)$ 仍为负。符号界容许高能耦合比和六个重 Yukawa 在指定条件下变化。[积群两圈系数与符号界](replay/Ω复算说明.md#含全部重场的积群两圈规范跑动方向) · [有理群系数证书](replay/ch39-two-loop-product-beta.py)

取两支初始规范耦合相等和家族简并的桥接 Yukawa，两圈规范、一圈 Yukawa 的整个有限跑动显示，普朗克标度处 $\alpha_5$ 在 $(0.243,0.244)$，到约 $1.43\times10^{19}$ GeV 才穿过 $1/4$。[到普朗克能标的耦合流](replay/Ω复算说明.md#从含环零点匹配点到普朗克能标的耦合流) · [Taylor 区间积分](replay/ch39-bridge-flow-planck.py)

在保持同一色弱真空及壳三重性的前提下，只用四次势选出色三平面所需的最少新增标量实维数恰为 24。一份实伴随场达到下界，并改变重矢量对数的共同匹配尺度。[四次势与最小新增表示](replay/Ω复算说明.md#只用四次势选择色三平面的最少新增标量) · [Weyl 维数证书](replay/ch39-quartic-adjoint-lock.py)

等真空尺度的四次势有 312 个有质量实方向。在指定一圈中心输入下，四次均匀抽取的可行事件基数为七，单零点强度与宽耦合上界则选出第 47、48 个零点。

四次势的三支带荷阈值对尺度比只依赖四个多项式。取伴随尺度比 11/25 或 2，原六个最短弧事件及六个含环零点读数均通过严格耦合窗。

联立书中的裸普朗克标度后，第 11485–11490 个零点各有两个正尺度比根，其中小根通过重 Yukawa 界。一个共同的尺度比在五位舍入窗内至多兼容两个编号。

四次势的小尺度分支上，家族等幅的两圈规范与一圈 Yukawa 流不能全程保持两支均小于等于 1/4。取高能耦合比 33/20，全程两支都小于 0.31。

保持三支一圈匹配的质量乘积，允许两个重家族取较大 Yukawa 后，六个高零点的小分支各有一条全程规范耦合都低于 1/4 的显式两圈轨迹。

含基本五维场门户的标量两体接触散射给共同四次系数上界约 0.09728548。取 1/12 可通过全部接触通道的树级检验，并对中六个候选零点的裸普朗克标度。

只调整伴随自势一项后，家族等幅即可同时通过匹配点的标量接触界、裸普朗克标度匹配及全程规范与 Yukawa 界。第 11485 个舍入解可取有理尺度比 76/471。

任意生成的标量四次张量下，最小手征谱的实伴随平均满足严格的一圈增长不等式。原势产生独立双迹项，从正势出发的完全渐近自由受阻。

对六个中心解和一个有理舍入解，一圈标量跑动使 X 的二体单态至迟在 1.826 倍匹配能标超过树级接触界。规范与 Yukawa 的单独上界可以延伸到更高能标。

允许任意高能规范耦合比、任意 X 家族分配及非负 Y 径向平均，只要匹配点三份 Y Yukawa 都不超过千分之一，微扰界就无法在指定模型中维持至 79.131 倍匹配能标。

在新增 SU(5) 基本 Dirac 费米子的指定一圈类中，至少四份才可在新规范与 Yukawa 趋零时反转伴随平均的初始斜率。实际色三平面方向的初始斜率仍为正。

若要求每个纯伴随方向的初始四次导数均负，且新增矢量 SU(5) 费米子的一圈规范与 Yukawa 子系统趋零，带荷表示唯一为一个基本加一个外平方。可选质量使三支新增阈值相消。

混合新增表示的三支实阈值相消强制外平方裸质量带相对复相位。若将外平方的质量乘积相位认同为 RH 相位，其可行编号恰为第 2–23 个；另要求色弱行列式相位相同则集合为空。

在原贝伦德壳含环图中，同一高零点能以多次绕行产生所需质量相位。第 11485、11486 个至少需 263 边，其余四个至少需 264 边；三态读出分别为 265 和 268 边。

用六个代数根合计一切长度后，原三次弦权传播中能实现质量相位的闭路绝对权重约为 2.79×10⁻⁸⁴⁵ 或 1.01×10⁻⁸⁵¹，取决于主零点所在组。

保持同一高零点相位和三态质量读数时，首个含环图上的任意非负边权都将相容绕行的总绝对权重限制在 9.79×10⁻²⁸⁷ 以下。等权重新标定也给出了显式例子。

为单位三角输运接一个内部状态的酉端口，六个高零点可同时适用的最小整数相位增益为 132。用 1/19 作正交矩阵参数，得到有理端口及增益 361。

十九点壳的两个完整寄存器给等权反射增益 361；不同置换轨道的点对去掉极点最近邻恰余 132 对，达到共同整数增益下界。

在六个指定候选和小尺度分支中，固定模型输入、要求色弱相位相同并容许书中五位舍入时，唯一组合为第 11490 个零点和增益 624。共同调整新增 Yukawa 比值不到 0.067% 即可让六个编号各自在精确中心满足同一端口。

对第 11490 个零点、624 通道的舍入解计入完整的新增费米子后，标量接触界在不到两倍匹配尺度时已越界；规范两圈单独外推也在普朗克标度前超过四分之一。

行列式角的衰变常数为 v/√5，其靶数对两个简单规范因子均无连续混合反常。624 通道解中，新增色、弱重费米子的公共行列式相位在实 Yukawa 基底约为 −0.196124 弧度。

对于第 39 章的经典锁定真空，已求出有限环带及均匀边环在指定行列式绕数下的准确最小能量。三家族重质量行列式在任意标量背景上都分为三个十阶因子。边界单位绕行使三个因子各须在圆盘内退化一次或多次，可以在半径恰为一半的三个不同点各实现一个简单零点。

允许的裸质量可以把原本分离的三个重质量零点全部移除。在第 11490 个零点、624 通道的算例上，调整两支桥接 Yukawa 使两块的一圈质量对数各自精确恢复，整个填充圆盘的三十个重质量处处大于 $3.2688\times10^9$ GeV。等混合轻态在均匀有限环上读到靶中心相位的一半。

若还固定每代的贝伦德壳质量比，在单一轻重裸质量项下恢复两块一圈阈值，就迫使两代的桥接 Yukawa 相差约 2.17 万倍。在 $|x_a|\le\sqrt{4\pi}$ 下混合质量的准确最小值约为 $6.63895\times10^{13}$ GeV。混合轻家族所读的单位绕行相位小于 $1.336\times10^{-6}$ 弧度。

将非零混合、逐家族壳比与两块一圈阈值同时匹配后，三支比例的一圈导数必有正有负。初始斜率的标准差至少是平均斜率绝对值的 2.0412 倍。一组严格内点在 $(8.35,8.37)\times10^{14}$ GeV 首次出现桥接 Yukawa 平方达到 $4\pi$。

在二维球面乘三阶透镜空间的具体自旋背景上，靶数磁通 $m$ 与外部三重平坦线 $k$ 的手征费米子相位为 $\exp(-2\pi i m k^2/3)$（按文中取向与相对相位约定）。忠实单位通量与覆盖圆的单位通量都检出阶三混合反常。

只要两份矩阵标量保持单位靶数，重新分配三个原家族的连续荷也无法消去已发现的阶三混合相位。在只增添带行列式荷与外部三重荷的 Weyl 规范单态时，四场恰好足够，三场以内均不够。四个混合自旋配边生成元逐项相消。

四单态补偿谱可完全分类。用原锁定标量给这四个场满秩质量，最低可达维十三，取两条外部带荷线的忠实行列式荷为 $1,-2$ 即可。若另选单位系数和普朗克抑制标尺，该例给出的质量约为 $8.83\times10^{-25}$ GeV。

行列式绕行 $k$ 圈在弦上留下 $k\bmod3$ 的离散反常流入。九元循环群是可平凡化这类三上链的最小有限扩张。若要求以带标签的壳点作忠实置换并投回原坐标轮换，十九点贝伦德壳最少要扩为 25 个状态。

两份各有 25 态的最小扩张壳寄存器，以全极点对为外端口，恰给 624 个内部通道。它们分为 85 个三循环与 41 个九循环；沿原有向三角形输运可复现第 11490 个零点的条件匹配，一个独立的三步差分测量能辨认九阶标签。

在完整内部回程满足镜像互易条件时，固定的等权单端口只能返回单位相位。采用两个镜像端口，偶态转为奇态的概率则保留零点高度信息。在增益 624 下，第 11490 个零点给 $0.00313342288284$，与其余五个候选的最小间距超过 $2.5995\times10^{-7}$。

在包含新增 $5+10$ Dirac 场的统一模型里，所有满足逐家族壳比的 624 通道质量匹配都受同一个能标上界约束。允许三代自由分裂，在既定规范与标量边界值下，规范、Yukawa 和标量接触微扰判据至迟在 $1.219\times10^{16}$ GeV 以前无法同时维持。

允许全部八个 Yukawa 任意选择，甚至放开球壳质量比与标量势初值，扩展模型的规范与 Yukawa 子系统仍有普遍能标上界。在 624 通道规范边界值处，$\alpha_i\le1/4$ 及全部 Yukawa 平方 $\le4\pi$ 无法同时维持到 $1.072\times10^{18}$ GeV。

已校订两矩阵标量的 $SU(10)$ 物质指数及所有相关跑动。624 通道等幅点的标量分波上界为 $1.127\times10^{15}$ GeV，单独外推的 $\alpha_5=1/4$ 交点约为 $6.13\times10^{16}$ GeV。

修正系数后的规范两圈与 Yukawa 一圈方程在十个非负平方坐标中有一个高斯点和 256 个带家族标签的非高斯点。每个固定点的 $SU(10)$ 耦合都为零。显式二次函数沿任何非定常轨迹严格增加。

从 624 通道的规范边界出发，允许全部八个 Yukawa 任意取有限初值，修正后的多项式跑动方程也必在有限对数尺度内越过任意给定的有限耦合界。显式有理不等式给出最大正规对数区间长度小于 42。

若新增 $5+10$ 的三支阈值只须相等，允许共同非零，则第 11485–11490 个零点全部可在增益 624 下精确匹配裸普朗克中心值。两支新增 Yukawa 比与每代壳比保持先前给定值，三代原桥接 Yukawa 的共同幅度只需改变不到 $0.015\%$。

相等的零动量阈值仍允许新增 $5+10$ 的类空真空极化区分候选。两个带荷质量矩给出无量纲组合 $1+\sqrt{1+4(\gamma/K)^2}$。在 $K=624$ 的六个高零点上，预测读数的最小间距大于 $0.0014825$。

取三支规范流的 $(5,3,-8)$ 组合，所有桥接重质量在一圈真空极化中逐块消去。由剩余重费米子的前三个负质量矩，只需知道两支新增 Yukawa 的大小顺序就能恢复 $\gamma/K$ 及其平方比。

在同一背景场一圈匹配处方中加入全部重标量和矢量，六个中心解的 $M_2/M_1^2$ 从 $5.366470948$ 单调降到 $5.366469163$。弱三重态带来最大的背景，新增重费米子在前两个矩中的相对大小约为 $2.75\times10^{-5}$ 和 $1.47\times10^{-9}$。

只让伴随自势系数相对改变至多 25 个百万分点，并逐编号重新对中裸标度，六个候选都能给出相同的完整重场矩比 $M_2/M_1^2=5.36647005$。这六组解的 $M_3/M_1^3$ 仍有超过 $4\times10^{-8}$ 的相邻间距。

固定共同势系数时，同时读取二阶与三阶极化矩，可在伴随自势的整个 ±25 ppm 窗口区分六个候选。再允许共同势系数相对改变不足 118 ppm，六个编号各有唯一一组参数能命中同一对指定读数。此时四阶归一矩依次增加，相邻差超过 $4.31\times10^{-12}$。[有限区间证书](replay/ch39-joint-moment-separation.py)

若局域反项的动量平方次数有已知上界，在其上方精确读取 52 个连续的完整重场极化矩，即可消去标量势参数，从四支重费米子质量比恢复有效零点高度。矢量即使与费米子等质量，其斜率权仍可按模 12 分开。该上界对应固定场内容与电流归一。[有限矩反演](replay/ch39-finite-moment-height.py)

在全部重场产生阈值之上，任意 52 个相异能点的精确吸收部就能唯一确定有效零点高度，任意实系数局域多项式均不影响此读数。若已识别最轻和最重的费米子阈值，两处阈值位置各精确到 3.42 ppm 足以分辨编号 11485–11490。[吸收部与阈值分辨率](replay/ch39-absorptive-zero-height.py)

在给定的一圈中心分支上，允许吸收部每点有 $5\times10^{-5}$ 的绝对误差、阈值共同比例有 100 ppm 偏差。两个能段各扫描四轮，最多 88 次读数便能分辨六个候选。边界上的 48 组带噪模拟全部复现了编号。[带噪吸收谱扫描](replay/ch39-noisy-threshold-grid.py)

壳镜像概率与一对已标识费米子阈值的比值满足纯有理关系。放开基本 Dirac 场的 Yukawa 系数时，六个零点各能在保留原匹配的同时，使原电流组合中的费米子信号在所有动量上相消，球壳的奇态读数仍为正。[壳镜像与阈值恒等式](replay/ch39-shell-threshold-identity.py)

第二组电流 $(5,-3,-2)/3$ 在与球壳对应的三支外平方费米子上保留模三可识别的阈值。三代桥接等幅时，即使新增基本 Yukawa 任取正值，固定能区中的 132 个精确吸收部读数也唯一决定六个候选中的编号。[第二组电流与有限采样](replay/ch39-complementary-current.py)

三代桥接质量各自分裂时，第二组电流仍可从 72 个连续精确矩给出阈值乘积 $\epsilon_n^{-6}$。其中各阈值允许重合，只须保留桥接质量乘积的壳匹配条件。六个候选的最小相对间距约 $9.655\times10^{-19}$。[完整电流中的球壳乘积](replay/ch39-split-shell-product.py)

固定裸普朗克中心，三个标量阈值和一个重矢量阈值给出与两项势系数无关的有理读数。四个位置各有 1 ppm 相对误差仍能分辨六个候选。只给五位舍入标尺时，恰有三对能产生第二组电流中完全相同的玻色谱。[四阈值判别与舍入反例](replay/ch39-boson-shell-invariant.py)

联合玻色阈值、三代费米子阈值乘积和一对已标识外平方阈值，可以独立反推绝对零点高度与整数端口增益。对六个 624 通道预测，书中五位普朗克标尺和每个阈值 1 ppm 的误差给出的连续增益估计均在 $(623.91,624.09)$ 内。[高度与增益反演](replay/ch39-independent-integer-gain.py)

有效增益 624 的实有理无损单端口最少需要四个内部通道。要求内部有忠实九阶置换且端口固定时最少十二个；要求投影到十九点壳时，一份 25 态扩张壳赋两类权 6、4 已能实现原响应。[最小有理通道与单壳反射](replay/ch39-rational-port-dimension.py)

用壳极点的三条最近邻弦作正反向比较，十二个提升态各有四种不同整数读数，另十二态各有六种。每态取两次有序读数得到 624 个通道。在这一构造与两份寄存器构造中，三步返回同一内部态的概率分别为 $10/13$ 与 $85/208$。[贝伦德壳的有向弦比较](replay/ch39-intrinsic-shell-comparisons.py)

要求 624 个比较通道每步沿弦长平方至多 56 的边回程时，原整数壳上有 216 个通道被困在独立单边。允许球面上的三分之一格中转后，九步可统一完成提升轮换和一次指定三角相位，公分母与公共步数均取到下界。[局部球壳回程](replay/ch39-local-shell-return.py)

三分之一格上的反射可用四跳汇合及四跳逆送实现，连同九步内部回程得到十七拍反馈周期。4489 个有限入射时格在第 76304 拍给六个不同的镜像概率。[局部反射与有限时格](replay/ch39-local-port-latency.py)

将同一批中转边接入质量传播时，只要固定旧传播块，任何收缩厄米扩张的旧点读数都严格增加。保留九步输运的 $12\le d^2\le56$ 三分之一格使六个读数均增加超过 $3.163\times10^{-5}$；六个候选所需的全边重标定互不相同。[同图质量传播的凸性障碍](replay/ch39-refined-mass-obstruction.py)

在非实三态时钟上，极点舒尔枢轴的虚部增量直接检出中转耦合。要准确复现 76 点图在原十九点上的三个完整时钟响应，固定原传播块时最少需要 38 个辅助态；允许作一个秩十九的正定修正时最少需要 19 个。两种极小构造共用有限有理矩阵。[三态时钟的最小辅助维数](replay/ch39-three-clock-minimal-memory.py)

在十九个可见点上精确重现三时钟响应，若旧传播块允许在平方弦距不超过 $D$ 时修正，最小辅助维数在 $392\le D<544$ 为 **24**，在 $544\le D<1152$ 为 **23**。中心到六个外点的固定内积恰好在 544 处解除。[书面证明](replay/Ω复算说明.md#六个外点与三时钟的两个精确辅助维数) · [外点证书](replay/ch39-three-clock-outer-pairs.py) · [九环证书](replay/ch39-three-clock-nine-cycle.py)

单个交叉块的排除给出较早的下界。联合列关系把两个下界推进到 $D<296$ 至少 25 态、$D<224$ 至少 26 态。[指定交叉块的有理排除](replay/ch39-three-clock-forced-entries.py)

若要求补全保持壳的三坐标循环置换，首次可用 24 态的平方弦距截止恰为 **392**。因此在 296、372 寻找更早的 24 态构造，必须容许补全破坏三循环。[全参数多项式排除](replay/ch39-three-clock-symmetric-cutoff.py) · [392 处的对称实现](replay/ch39-three-clock-nine-cycle.py)

限制原十九点传播修正的平方弦距时，在截止 1152、1376、1568 处准确复现三时钟响应最少分别需要 21、20、19 个辅助态。截止 56 时已证范围是 29 至 33。[弦距与辅助态数](replay/ch39-local-memory-rank.py) · [秩九障碍](replay/ch39-local-memory-null-vectors.py) · [十四列 Gram 因子](replay/ch39-local-gram-certificate.py)

在 `replay/` 或复算包解压目录中运行各节给出的命令。部分整数证书只依赖 Python 标准库。使用 Arb 的证书需要 `python-flint`。例如，以下命令分别核验超荷相位构造与第九个时间节点的舒尔枢轴比较。

```sh
cd replay
python3 ch39-native-hypercharge-filter.py
python3 ch39-heldout-schur-threshold.py
```

<!-- ch39-common-shift-higgs-frames -->

## 同一四维正热迹的 Higgs 与引力变分

在共同质量平方平移 $Q(s)=Q_0+sI$ 下，任意归一正 Laplace 法给出严格下降的固定平直 Jordan 势和严格增加的 Einstein 势。动态度量的唯一有限 Higgs 极小为对称点。独立场无关 EH 常数至多引入径向最大值。第 35 枚实际零点的十八站内部块在两种质量平方约定下均有有限区间及精确有理 Hankel 证书。结论限于裸局域作用的常数标量与线性曲率阶。[书面推导与复算](replay/ch39-common-shift-higgs-frames.md)

固定联络、内部质量与正固有时混合时，完整 Dirac 热迹沿整体度量缩放严格增加。非零外部模式即给严格正导数，故裸作用没有允许整体缩放的紧致欧氏驻点。第 35 枚实际 ζ 零点的十九点壳在圆四球上有两种质量约定的全尾区间证书。[精确尺度证明](replay/ch39-exact-heat-metric-dilation.md) · [有理及 Arb 复算](replay/ch39-exact-heat-metric-dilation.py)


<!-- ch39-nonuniform-einstein-minimum -->

同一归一正热迹的线性曲率截断中，手选非均匀正 Yukawa 耦合与两点热时律给出 Einstein 势非零径向严格局部极小。有理数证书在极小点给出 $45<Rt_{\max}<47$ 及 $862\pi<\Lambda G<904\pi$。四问的共同原生作用仍待推导。[书面证明](replay/ch39-nonuniform-einstein-minimum.md) · [有理复算](replay/ch39-nonuniform-einstein-minimum.py)


新增一枚严格正、归一、带限 Schwartz 探针。它由平方平移的 dyadic sinc 无穷积构成，
载频仍只命中十九，实际零点加权回放在 2048 与 8192 高度分别为约 `0.881122869636` 与 `0.881122953858`。所有 `b` 多项式矩均有限，正向矩母函数对任意正参数发散。
该构造不提供抽样密度或参数无关的唯一选择，也没有解决四个统一问题。[正带限十九探针与复算](replay/ch39-positive-bandlimited-prime19.md)
