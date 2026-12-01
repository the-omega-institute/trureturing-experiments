# Wilson 线破缺的体 SU(5) 规范与 Higgs 塔仍不能在原能窗交汇

取周期平坦四环面、八维背景场 Feynman 规范、三代手征低模和一份周期复 $\mathbf5_H$。固定 $1\,\mathrm{TeV}$ 输入盒并把附加有限匹配设为零。若双重态的最低几何质量 $h\le130\,\mathrm{GeV}$，则在 $10^{13}\le\mu/\mathrm{GeV}\le10^{17}$、$M\ge\mu/16$ 内，尖阈值和共同有限固有时的一圈三支逆耦合极差均严格大于 **3.48**。此范围含 $M\ge10\mu$ 和 $M\approx\mu$，也含 $X/Y$、色三重态及多层 KK 态已开启的区域。上述结论采用下文的轻场有效谱，或允许额外等谱完整多重态。三代以外的非普适味谱及有限匹配另有明确的适用条件。该假设扩展了原书的规范群。原 §33.9 四问仍开放。[三代秩五源 b4268aef](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [固定输入与类空证书 c93ba236](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-spacelike-vacuum-polarization-dirac-thresholds.md) · [原书 §33.9](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)

## 1. Wilson 质量与模三分类

内度量为 $G_0=I_4-\mathbf1\mathbf1^{\mathsf T}/5$，倒格为 $G_4=I_4+\mathbf1\mathbf1^{\mathsf T}$。用 $M$ 吸收周期的 $2\pi$ 和质量换算，取 $v=(0,0,1,-1)$，在这两个周期上给出 $\chi=dv$ 与和乐生成元 $6Y=\operatorname{diag}(-2,-2,-2,3,3)$。记 $m_n(s)=M\|n+sv\|_{G_4}$，$n\in\mathbb Z^4$。规范未破缺块、$X/Y$、Higgs 双重态及色三重态依次用相位 $0,\pm5d,3d,-2d$。$n\mapsto-n$ 使两个反号谱相同，色三重态在配对时可用 $+2d$。对任一 $s$，各坐标距整格的下界可在 $n_1=n_2=0$、$n_3=-n_4$ 上同时取到，此时坐标和为零。因此最低质量恰为 $\sqrt2 M\,\operatorname{dist}(s,\mathbb Z)$。

设 $3d=k+\varepsilon$，$k$ 为最近整数，则 $h=\sqrt2 M|\varepsilon|$。在本文排除域内 $M\ge6.25\times10^{11}\,\mathrm{GeV}$，所以 $|\varepsilon|<1.5\times10^{-10}$，$k$ 唯一。两种谱如下。

| 同余类 | 最轻 $X/Y$ | 最轻色三重态 |
| --- | --- | --- |
| $3\mid k$ | $5h/3\le216.67\,\mathrm{GeV}$ | $2h/3\le86.67\,\mathrm{GeV}$ |
| $3\nmid k$ | $\lvert m_X-\sqrt2 M/3\rvert\le5h/3$ | $\lvert m_T-\sqrt2 M/3\rvert\le2h/3$ |

两质量还满足 $|m_X-m_T|\le h$，因为相位 $5d$ 与 $2d$ 相差 $3d$，利用整数平移后只差 $\varepsilon v$。当 $M\ge10\mu$，第一类的两个基态在 $1\,\mathrm{TeV}$ 以下，其余带移位态在窗上方。第二类连最低质量都至少是 $4.714\,\mu-217\,\mathrm{GeV}$，尖阈值无 $X/Y$ 或色三重态。第一类 $h=0$ 时和乐平凡，规范群增强为 $SU(5)_{\mathrm{GUT}}$。第一类 $0<h\le130\,\mathrm{GeV}$ 已改变 $1\,\mathrm{TeV}$ 以下的场表，因此把原 SM 拟合盒用作固定的形式边界。物理比较需要在新场表上重新提取低能耦合。

第二类在 $M=\mu$ 时两塔的基态约为 $0.471405M$，次态约为 $0.942809M$。具体在 $\varepsilon=0$，$|s|=1/3$。若 $n_1,n_2$ 有非零整数，或 $n_3+n_4\ne0$，平方范数严格大于 1。其余 $n=jv$ 有平方范数 $2(j+s)^2$，故恰有两个有符号动量低于 $M$。极小的 $\varepsilon$ 保持这个计数。尖阈值每塔的曝光在 $\varepsilon=0$ 恰为 $\log(9/4)$。重相位还要求 $m_X/h\ge\sqrt2 M/(3h)-5/3$，$m_T/h\ge\sqrt2 M/(3h)-2/3$。例如 $M=\mu=10^{15}\,\mathrm{GeV}$、$h\le130\,\mathrm{GeV}$ 给出两个比值均大于 $3.62\times10^{12}$，且三重态与 $X/Y$ 的相对质量差小于 $2.76\times10^{-13}$。在无裸质量抵消的几何读法下，$3d$ 需离整数不超过 $9.20\times10^{-14}$ 周。原秩五交点的共振盒在 $d\simeq1/6$，相应周期 $\mathbf5_H$ 的 $h\simeq M/\sqrt2$，远在轻 Higgs 条件之外。[源共振相位盒](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md#完整塔的有理相位盒)

## 2. 完整场表和绝对耦合

以 $g_1=\sqrt{5/3}g_Y$、$A_i=4\pi/g_i^2$ 和 $dA_i/d\log\mu=-b_i/(2\pi)$ 为约定。规范外腿为不随内坐标变化的未破缺规范背景。取 $\bar F_{ab}=\bar F_{\mu a}=0$。矢量的背景场 Feynman 算子为 $-\bar D^2\delta_{MN}-2\operatorname{ad}\bar F_{MN}$，复 FP 鬼用 $-\bar D^2$。平坦四维外部的局部热系数取迹 $\Omega^2/12+E^2/2$。按每一带荷实标量的迹系数记为 1，外部四分量给 $4-24=-20$，复鬼给 $-2$，四个内部伴随分量给 $+4$。因此完整规范层净系数为 $-3T_i$。对内协变动量非零的态，四个内分量中一个是 Goldstone 模，其余三个是物理实标量。四矢量、鬼与 Goldstone 合为 $-7T_i/2$。有符号格点已计入未移位实场的正余弦重数。对破缺块，可在每个格点对一份复 $(3,2)_{-5/6}$ 用两倍实迹指标 $(5,3,2)$，其共轭由场的实性对应到反号动量；这个指标已经包含两根块，避免再次倍乘。[平坦 SM 规范塔的热系数推导](ch39-native-gauge-bulk-tower-high-window.md#局部八维作用与规范模计数) · [Vassilevich，§4.1](https://arxiv.org/abs/hep-th/0306138)

写 $\mathcal S_s=\sum_n W(m_n(s))$，$\mathcal S_X=\mathcal S_{5d}$、$\mathcal S_T=\mathcal S_{2d}$、$\mathcal S_D=\mathcal S_{3d}$。下表每行给出同一权重所乘的 $b$，以及两个有符号投影 $p=(5,-9,4)$ 和 $q=(95,-273,178)$。三代是 $(\overline{\mathbf5}\oplus\mathbf{10})$ 对 SM 表示的三份限制，在本计算中取无质量的给定低模。

| 场或修正 | 曝光 | $b=(b_1,b_2,b_3)$ | $p\cdot b$ | $q\cdot b$ |
| --- | --- | --- | ---: | ---: |
| 未破缺伴随全塔 $G$ | $\mathcal S_0$ | $(0,-6,-9)$ | $18$ | $36$ |
| 破缺伴随全塔 $X$ | $\mathcal S_X$ | $(-15,-9,-6)$ | $-18$ | $-36$ |
| 复 Higgs 双重态 $D$ | $\mathcal S_D$ | $(1/10,1/6,0)$ | $-1$ | $-36$ |
| 复 Higgs 色三重态 $T$ | $\mathcal S_T$ | $(1/15,0,1/6)$ | $1$ | $36$ |
| 四份未破缺 Wilson 零标量 $Z$ | 已在 $\mathcal S_0$ 内 | $(0,4/3,2)$ | $-4$ | $-8$ |
| 三代手征零模 $F$ | $t$ | $(4,4,4)$ | $0$ | $0$ |

$Z$ 来自内协变动量为零的四个物理内分量。常数小规范变换的内导数为零，且平坦经典背景无相应二次势。保留 $Z$ 时，同一行 $G$ 对所有格点成立。把这四份未破缺零标量冻结为背景时，只减去 $b_Z t$。$h=0,\,3\mid k$ 增强点还出现破缺块的内协变零动量，完整 $SU(5)$ 伴随零标量的共同冻结只改变普适项。量子势或弱、色零标量独立劈裂时，绝对耦合用各态的实际曝光。本报告的冻结样例均取 $h>0$。

令 $\mu_0=10^3\,\mathrm{GeV}$，$t=\log(\mu/\mu_0)$，采用固定盒
$$
(g_1,g_2,g_3)=(0.467453\pm0.000027,\;0.63811\pm0.00003,\;1.0583\pm0.0030).
$$

两种曝光分别为
$$
W_{\rm sh}(m)=[\log(\mu/\max\{m,\mu_0\})]_+,\qquad
W_{\rm pt}(m)=\int_{\mu_0}^{\mu}e^{-m^2/u^2}\,\frac{du}{u}.
$$

所有谱在 $\mu=\mu_0$ 时的增量均为零，且 $W(0)=t$。令 $f=0$ 为保留 $Z$，$f=1$ 为冻结上述四份未破缺零标量。逐支绝对读数为
$$
A(\mu)=A^0-\frac{b_Ft+b_G\mathcal S_0+b_X\mathcal S_X+b_D\mathcal S_D+
                        b_T\mathcal S_T-fb_Zt}{2\pi},\qquad
g_i(\mu)=\sqrt{4\pi/A_i(\mu)}\quad(A_i>0).
$$

例如只保留未破缺四维规范零模、三代和一个轻双重态时，$b_F+b_G-b_Z+b_D=(41/10,-19/6,-7)$。合并未移位和反向移位的完整多重态时，$b_G+b_X=(-15,-15,-15)$，$b_D+b_T=(1/6,1/6,1/6)$。定义绝对读数时采用原输入盒和零附加有限项，三个输入没有用高能交点调整。在共同 $SU(5)$ 归一化确实适用的局部八维规范作用中，公共动能反项会改共同部分，也会从两个投影消去。破缺后的有限匹配、真实低能提取、量子 Wilson 势与截止效应仍须由作用量或实验匹配决定。八维耦合 $g_8$ 的质量维数为 $-2$，将此一圈数值解释为物理预测还需要高于所用能标的有效截止和可控圈展开。共同有限固有时结果使用上式背景热核，类空动量减除需要另外计算规范与标量的有限核。[固定输入表 2](https://arxiv.org/html/2510.01312v2#Sx1.T2) · [类空边界与相对减除 c93ba236](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-relative-dirac-boundary-scheme.md)

## 3. 同时消去两对公共谱的投影

$q$ 垂直于 $(1,1,1)$ 和 $b_G+b_D$，所以也垂直于 $b_X+b_T$。它对应 $95(A_1-A_2)-178(A_2-A_3)$。闭合的必要条件是 $q\cdot A=0$。表中的符号给出恒等式
$$
2\pi\,q\cdot A=2\pi\,q\cdot A^0
-36\big[(\mathcal S_0-\mathcal S_D)-(\mathcal S_X-\mathcal S_T)\big]-8ft.
$$

第一对用相差 $\varepsilon v$ 的 $0,3d$ 重标格点。第二对利用 $5d-2d=3d$ 做相同重标。每对的逐态质量差至多 $h$，包括最低模。完全等谱的 $\mathbf{10}$、$\overline{\mathbf5}$ 或其他完整 $SU(5)$ 多重态对 $q\cdot A$ 贡献为零，在上述绝对耦合式中仍需加其共同项。盒内 $q\cdot A^0$ 的最大值在 $g=(0.467426,0.63814,1.0553)$ 取得，为 $-951.939643547\ldots$。当 $h=0$ 且保留零标量，两对逐态相等，投影恒等于边界值，即使很多重态开启。

以下界覆盖连续的相位和能标。两种核在 $m>0$ 的导数绝对值至多 $1/\mu_0$，且至多 $e\,e^{-m^2/\mu^2}/m$。尖阈值只在 $\mu_0<m<\mu$ 有非零导数。固有时导数为 $(e^{-m^2/\mu_0^2}-e^{-m^2/\mu^2})/m$，其绝对值也被 $\min(1/m,m/\mu_0^2)$ 控制。每对先把基准相位移到 $s\in[-1/2,1/2]$，以 $n=0$ 为一个最低模，贡献差至多 $h/\mu_0$。其余 $a=m_n(s)\ge M/2$，因为 $G_4\succeq I$，任一非零整数坐标在平移后绝对值仍至少 $1/2$。两质量之间任一点至少为 $M/3$ 和 $a/2$，积分给出差的上界 $(3eh/M)e^{-a^2/(4\mu^2)}$。

令 $x=\mu/M$。一维移位高斯和由 Poisson 求和在零移位取最大值，随后用两侧积分给出 $1+2\sqrt\pi x$。四维乘积含全部整数格，故每个谱差的绝对值至多 $h/\mu_0+(3eh/M)(1+4x)^4$。在 $x\le16$ 的整个域，两对的总误差严格小于 $0.32056$，从而
$$
q\cdot A
\ \le\ \max(q\cdot A^0)
 +\frac{36}{2\pi}\,2\left[\frac{130}{1000}+
 \frac{3e\cdot130\cdot16}{10^{13}}(1+4\cdot16)^4\right]
 < -950.1029 .
$$

冻结项只会使右侧更负。$q$ 的正权和为 273，故 $|q\cdot A|\le273(\max_i A_i-\min_i A_i)$，证毕。这里采用 $x\le16$ 作为有证书的域。比较无需先假设 $A_i$ 为正，也覆盖对称相位及有并列最近格点的情况。单看 $p$ 投影时，规范和 Higgs 的未移位净权为 17，移位净权为 $-17$，所以 $X/Y$ 与色三重态开启可改变该投影。$q$ 给出第二条独立差的障碍。

## 4. 两种处方的绝对复算

用中心输入、$\mu=10^{15}\,\mathrm{GeV}$、$h=120\,\mathrm{GeV}$，取 $\varepsilon>0$，分别放在 $k=0,1$ 相位附近。下表的每组三数都是 $(A_1,A_2,A_3)$，在样例中均为正。保留和冻结两列的差恒为 $b_Z t/(2\pi)$。

| $\mu/M$ | $k\bmod3$ | 处方 | 保留零标量 | 冻结零标量 |
| ---: | ---: | --- | --- | --- |
| 0.1 | 0 | 尖阈值 | $(105.149568,78.502437,58.860799)$ | $(105.149568,84.365922,67.656026)$ |
| 0.1 | 0 | 有限固有时 | $(105.102443,78.474263,58.841974)$ | $(105.102443,84.337748,67.637201)$ |
| 0.1 | 1 | 尖阈值 | $(39.478539,38.923915,33.208053)$ | $(39.478539,44.787399,42.003280)$ |
| 0.1 | 1 | 有限固有时 | $(39.478653,38.924105,33.208053)$ | $(39.478653,44.787590,42.003280)$ |
| 1 | 0 | 尖阈值 | $(105.149568,78.502437,58.860799)$ | $(105.149568,84.365922,67.656026)$ |
| 1 | 0 | 有限固有时 | $(106.419515,79.791335,60.159046)$ | $(106.419515,85.654819,68.954273)$ |
| 1 | 1 | 尖阈值 | $(41.405888,40.085487,33.960924)$ | $(41.405888,45.948971,42.756151)$ |
| 1 | 1 | 有限固有时 | $(42.405564,41.211392,35.153968)$ | $(42.405564,47.074877,43.949195)$ |

在重相位、$\mu=M$ 样例中，尖阈值两移位塔的曝光均约 $0.8109302162$，固有时均约 $1.235230695$。固有时还计入未开启的未移位正谱并给 $\mathcal S_0\simeq28.18891344$，尖阈值为 $t\simeq27.63102112$。样例按 $(\|n\|^2_{G_4},n_3-n_4)$ 合并相同格点，枚举 $|n_i|\le R=6$。尖阈值遗漏的状态均高于 $\mu$。固有时取 $W_{\rm pt}\le t\,e^{-\|n+sv\|^2/x^2}$ 并用四坐标并集界，尾和不超过
$$
8t\,
\frac{e^{-(R+1/2)^2/x^2}}{1-e^{-(2R+2)/x^2}}\,
(1+\sqrt\pi x)^3 .
$$

其中一维尾项用 $|s|\le1/2$ 的最不利移位，连续指数项的平方差至少为 $2R+2$。程序把尾和作为区间加入每座塔。样例给绝对耦合的可复算读数，连续域排除由上一节的解析估计给出。

## 5. 质子交换与味丛条件

若低模来自通常的 $\mathbf{10}\oplus\overline{\mathbf5}$ 局部顶角，积分掉质量较大的 $X/Y$ 可产生维六重子数破坏算符。系数取决于两端的带荷零模波函数重叠。对于单个有效算符、给定手征归一和 $m_X\gg m_p$，用
$$
\Gamma(p\to e^+\pi^0)=\frac{m_p}{32\pi}
\left(1-\frac{m_\pi^2}{m_p^2}\right)^2|W_0 A_R C|^2 .
$$

$W_0$ 为强子矩阵元，$A_R$ 为运行及匹配因子。超级神冈给部分寿命下界 $2.4\times10^{34}$ 年（90% 置信度）；取基准 $|W_0|=0.10\,\mathrm{GeV}^2$ 得 $|A_R C|<9.854\times10^{-32}\,\mathrm{GeV}^{-2}$，可按 $0.10\,\mathrm{GeV}^2/|W_0|$ 重标。若单个最轻态以 $C=g_4^2\mathcal I/(2m_X^2)$ 主导并取 $g_4=0.6$，单位 $|A_R\mathcal I|$ 要求 $m_X\gtrsim1.35\times10^{15}\,\mathrm{GeV}$。在重相位 $M=\mu=10^{15}\,\mathrm{GeV}$，该基准要求 $|A_R\mathcal I|<0.122$。在第一类的质量上限 $216.67\,\mathrm{GeV}$，同一基准要求 $|A_R\mathcal I|<2.57\times10^{-26}$，适用于接触展开有效的质量。多态交换需加上带相位和重叠的塔和，再连同有限匹配与色三重态 Yukawa 项评估。轻场谱未指定这些矩阵元或选择律，故质子实验给出的是上述条件式约束。质量投影排除不依赖质子衰变假设。[Super-Kamiokande 部分寿命](https://doi.org/10.1103/PhysRevD.102.112011) · [格点强子矩阵元](https://doi.org/10.1103/PhysRevD.96.014506) · [《Omega 统一论》第九章](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch09-proton-stability-and-baryon-triality.md)

源文的 $SU(5)_F$ 是味秩五，本文新增的 $SU(5)_{\mathrm{GUT}}$ 作用于规范表示。原味分配 $Q,L$ 用 $E$，$u^c,d^c,e^c$ 用 $E^\vee$。在普通乘积群构造中，$\mathbf{10}$ 内的 $Q,u^c,e^c$ 要共享同一个味丛，$\overline{\mathbf5}$ 内的 $d^c,L$ 也一样，因为两组各自被破缺生成元连接。原秩五分配缺少所需的平行丛同构。一个可能的经典连续分支是给两个完整 GUT 多重态都配上不可约自对偶味 $SU(2)$ 双重态丛 $E_2$。其基本表示有不变辛形式，提供平行 $E_2\simeq E_2^\vee$，且伪实反线性结构的平方为 $-1$。配合内四维手征旋量的伪实结构，张量积的实结构平方为 $+1$，不强制核为偶数维。已有荷三稳定丛见证。在该物理取向，每一平坦超荷扭转都保留自对偶与不可约和乐，Weitzenböck 公式排除反手征平行截面，指标仍给正手征维数三。此分支给出兼容的连续零模表示，正谱的大小、各态重叠和八维量子反常条件仍需单独建立。[不可约秩二块、荷三与平坦扭转](ch39-native-nonabelian-instanton-three-modes.md#5-独立的可约-su2-块见证) · [原味表示分配](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md#线共轭和原三代)

尖阈值的有效谱假设是其余非普适味激发在所检窗上方。有限固有时在完整 UV 谱中仍计入窗外尾项，本复算的绝对值使用仅含明确场表的有效谱和零附加有限项。若给定任意附加味谱 $a$，继续排除的充分条件是在窗内
$$
\frac{1}{2\pi}\sum_a|q\cdot b_a|\,W(m_a)+|q\cdot\delta A|<950.10 .
$$

这里 $\delta A$ 收集前文未加入的非普适有限项。固有时可用 $W(m_a)\le E_1((m_a/10^{17}\,\mathrm{GeV})^2)/2$ 验证这个条件。只知质量大于窗口上端而无重数或热迹上界，不能认证完整味谱的条件。尤其 $M\approx\mu$ 时，原味 Dirac 激发与同一几何单位关联，把它们整体放到窗上方需要独立谱隙证据或额外尺度。若真的加入原分裂味谱，必须重新核对其 GUT 表示、移位分裂和有符号投影。多重态等谱时消去投影的结论不要求这一质量假设。以上结论限定在一圈与规定场表，未给出原书要求的同源标定、手征格点测度、味与重子选择律或洛伦兹引力。[《Omega 统一论》§15.3 四项开放问题](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md)

## 6. 复算

在本目录运行笔记的 Python 程序，依赖 python-flint 0.9.0。程序查验固定源脚本的 SHA-256，调用既有相位和边界证书，使用有理数核对迹指标，再用单线程 192 位 Arb 核对输入盒、连续域误差、两种核的塔和及质子交换基准。本次重放退出 0，投影上界区间的中心为 $-950.102988713$。[复算程序](ch39-wilson-broken-gut-gauge-higgs-threshold.py) · [b4268aef 源相位证书](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py) · [c93ba236 固定边界证书](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-spacelike-vacuum-polarization-dirac-thresholds.py)

~~~sh
python3 -B ch39-wilson-broken-gut-gauge-higgs-threshold.py
~~~
