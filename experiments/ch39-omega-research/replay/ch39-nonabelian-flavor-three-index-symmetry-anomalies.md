# 同一个四环面上的秩二味丛、净三代指标与 \(QQQL\)

在定向自旋 \(T^4\) 上，给五种标准模型外尔表示统一张量同一个 \(SU(2)_F\) 基本丛 \(E\)，取 \(\langle\operatorname{ch}_2(E),[T^4]\rangle=3\)。七条逐权指标在平凡规范线和原规范线平方零条件下都等于 \(+3\)。把味群规范化是另一个模型假设。四维紫外谱 \(\mathbf{15}_{\rm SM}\otimes\mathbf2_F\) 的微扰反常相消，但有奇数个味双重态。加一个标准模型单态的味双重态可消去通常的味 Witten 反常，而该场本身的味不变 Majorana 双线性恒为零。无论是否加入此场，\(QQQL\) 都有一个保留物理反对称性的味单态收缩。

## 七条权线的共同指标

沿用原七权模型的全平行色及指定电磁方向。用 \(A,R\) 写规范丛 \(V=A^{-1}\otimes\mathbb C^3\) 和 \(W=(A\otimes R)\oplus(A^2\otimes R^{-1})\)。取 \(\lambda=c_1(A),\ r=c_1(R)\)，记 \(\langle u v\rangle=\langle u\smile v,[T^4]\rangle\)，令 \(x=\langle\lambda^2\rangle,\ y=\langle\lambda r\rangle,\ z=\langle r^2\rangle\)。原味线记 \(B\)，其陈类以下另记 \(b=c_1(B)\)。用原文 \(D^+\) 定向。四环面切丛平凡，\(E\) 的 \(c_1=0\) 且复秩为二，故任意规范权线 \(C\) 的指数是
\[
 I(E\otimes C)=\langle\widehat A(TT^4)\operatorname{ch}(E)e^{c_1(C)},[T^4]\rangle
              =3+\langle c_1(C)^2\rangle.
\]
不存在含 \(c_1(E)c_1(C)\) 的贡献。\(E^\vee\simeq E\) 由味 \(\epsilon\) 实现，所以原共轭味分配在这里给出相同的扭曲。[固定七权和丛分解](https://github.com/the-omega-institute/trureturing-experiments/blob/614d6afe9dfdbe86257eed725260e72f272b1b36/experiments/ch39-omega-research/replay/ch39-parallel-em-flavor-seven-weight-image.md)

| 权线 | \(c_1(C)\) | 指标减 \(3\) | 平凡规范线 | 原规范平方零条件 |
| --- | --- | ---: | ---: | ---: |
| \(Q_+\) 每色 | \(r\) | \(z\) | 3 | 3 |
| \(Q_-\) 每色 | \(\lambda-r\) | \(x-2y+z\) | 3 | 3 |
| \(L_+\) | \(r-2\lambda\) | \(4x-4y+z\) | 3 | 3 |
| \(L_-\) | \(-\lambda-r\) | \(x+2y+z\) | 3 | 3 |
| \(u^c\) 每色 | \(-2\lambda\) | \(4x\) | 3 | 3 |
| \(d^c\) 每色 | \(\lambda\) | \(x\) | 3 | 3 |
| \(e^c\) | \(3\lambda\) | \(9x\) | 3 | 3 |

平凡线取 \(\lambda=r=0\)。原规范平方零条件只需 \(x=y=z=0\)。这三个 Gram 条目也是七权全三的必要条件，分别从 \(d^c\)、两项 \(I_{L_-}-I_{Q_-}=4y\) 及 \(Q_+\) 读出。原味线模型另有 \(\langle\lambda b\rangle=\langle rb\rangle=0\)，本模型不再包含这条线。一个保留两项独立非零规范通量类的例子是 \(\lambda=2e_{13}, r=e_{14}\)，其中 \(e_{ij}=e_i\smile e_j\)，\(e_1e_2e_3e_4\) 正向。若要求中性 Higgs 平行，可另取 \(R=A^2\) 并匹配联络，此时 \(r=2\lambda\) 同样可用。五个完整表示按 \(Q,L,u^c,d^c,e^c\) 合计为 \((18,6,9,9,3)\)。原无味丛的七权模型在相同零 Gram 条件下的七个指数全零。[固定无味丛公式](https://github.com/the-omega-institute/trureturing-experiments/blob/614d6afe9dfdbe86257eed725260e72f272b1b36/experiments/ch39-omega-research/replay/ch39-parallel-color-em-seven-index-image.md)

在这个定向下 \(\langle c_2(E),[T^4]\rangle=-3\)。可将 \(S^4\) 上 \(c_2\) 数为 \(+1\) 的 \(SU(2)\) 丛沿一个次数 \(-3\) 的光滑映射拉回。这样的映射可从三个互不相交的四球内分别构造局部次数 \(-1\)，在其余部分取共同基点，再作光滑逼近。取任意光滑的保行列式联络即可计算上述净指标。若 \(E\) 能约化到最大圆群，则 \(E=M\oplus M^\vee\) 且 \(\langle\operatorname{ch}_2(E)\rangle=\langle c_1(M)^2\rangle\) 必为偶数，因为 \(T^4\) 的交配对是偶的。故这里的奇数 \(3\) 排除了这种分裂。尤其用原 \(\langle b^2\rangle=6\) 的 \(B\oplus B^\vee\) 会给 \(6\) 而非 \(3\)。

## 四维紫外反常与一枚中性味双重态

用普通自旋四维时空，先取 \(SU(3)_C\times SU(2)_W\times U(1)_{q}\times SU(2)_F\)，\(q=6Y\)。全左手的五个多重态各是一份 \(\mathbf2_F\)。固定 \(2T(\mathrm{fund})=1\)，色基本的三次反常系数为 \(+1\)，色反基本为 \(-1\)。按非参与规范因子的维数计重数，得到以下常规迹。

| 场及标准模型表示 | \(C^3\) | \(C^2 q\) | \(W^2 q\) | \(F^2 q\) | \(q^3\) | \({\rm grav}^2q\) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| \(Q:(\mathbf3,\mathbf2)_1\) | 4 | 4 | 6 | 6 | 12 | 12 |
| \(L:(\mathbf1,\mathbf2)_{-3}\) | 0 | 0 | −6 | −6 | −108 | −12 |
| \(u^c:(\bar{\mathbf3},\mathbf1)_{-4}\) | −2 | −8 | 0 | −12 | −384 | −24 |
| \(d^c:(\bar{\mathbf3},\mathbf1)_2\) | −2 | 4 | 0 | 6 | 48 | 12 |
| \(e^c:(\mathbf1,\mathbf1)_6\) | 0 | 0 | 0 | 6 | 432 | 12 |
| 合计 | 0 | 0 | 0 | 0 | 0 | 0 |

特别地，味平方混合超荷系数是 \(6-6-12+6+6=0\)。只含一个简单因子生成元的交叉迹和混合引力迹因无迹而消失。两种 \(SU(2)\) 都没有三次对称迹，因此所有常规微扰规范反常为零。四维也无纯微扰引力反常。加入 \(N:(\mathbf1,\mathbf1)_0\otimes\mathbf2_F\) 时整行系数为零。[反常多项式与混合引力项](https://arxiv.org/abs/0802.0634)

通常自旋 Witten 检验取对应 \(SU(2)\) 的 \(\pi_4\) 生成元，令其他群背景平凡。每份基本 Weyl 双重态给一个负号。未加 \(N\) 的弱双重态数是 \((3+1)\cdot 2=8\)，味双重态数是 \(6+2+3+3+1=15\)。因此弱符号为 \(+1\)，味符号为 \(-1\)。只把 \(E\) 当外部背景时，后一符号表示味对称的全局背景反常。将它规范化且无其他消反常机制时，奇数谱不能独立定义一致的四维规范理论。补一份 \(N\) 得 \(\mathbf{16}_{\rm SM}\otimes\mathbf2_F\)，弱、味计数变成 \((8,16)\)，两项 Witten 检验都为偶。这里的 \(\mathbf{16}_{\rm SM}\) 指十五个标准模型分量加一个中性单态。[Witten 的 \(SU(2)\) 反常](https://doi.org/10.1016/0370-2693(82)90728-6)

原 SM 权线也定义在 \(G=S(U(3)\times U(2))\simeq (SU(3)\times SU(2)\times U(1)_q)/\mathbb Z_6\)。覆盖核生成元 \((e^{2\pi i/3}I_3,-I_2,e^{\pi i/3})\) 对上表每行和 \(N\) 都作用平凡，味因子独立取直积。微扰迹和沿弱、味 \(SU(2)\) 子群的两项通常检验仍成立。具体 \(T^4\) 规范丛若还要求提升到 SM 直积群，需要 \(\det W=A^3\) 有六次根，等价于 \(\lambda\) 为偶类。上节的两个非平凡例子满足这项条件。这里的全局检验范围限于普通自旋及上述两个通常 Witten 变换，未求商群全部背景的反常分类。[固定覆盖与提升条件](https://github.com/the-omega-institute/trureturing-experiments/blob/614d6afe9dfdbe86257eed725260e72f272b1b36/experiments/ch39-omega-research/replay/ch39-parallel-em-flavor-seven-weight-image.md#全部七权为三及商群希格斯条件)

唯一可能的味单态左手质量收缩正比于
\[
 \epsilon_{\alpha\beta}\epsilon_{AB}N^{\alpha A}N^{\beta B}.
\]
交换两个复合指标 \((\alpha,A)\leftrightarrow(\beta,B)\) 时，两个 \(\epsilon\) 各反号，张量整体对称，而 Grassmann 乘积反号，所以该收缩为零。等价地，Lorentz 收缩后的味指标对称，只在味三重态。若有两份独立 \(N\)，可以再乘一个场种上反对称的矩阵，使双线性非零。固定谱补入的一份 \(N\) 无法通过这种保持完整 \(SU(2)_F\) 的 Majorana 质量独自脱离紫外谱。若同一个 \(E\) 也扭曲 \(N\)，它的标准模型权线平凡，另有 \(I_N=+3\)。

紫外迹和 Witten 符号按基本外尔场计数。\(T^4\) 指标给每条权的核与余核之差，准许额外成对零模。若 \(T^4\) 是内部指标空间且约化确实重组成三份完整 SM 表示，则四维有效谱的弱双重态数是 \(3(3+1)=12\)，微扰 SM 迹仍相消。此时应从实际和乐不变群及其零模表示另算有效味反常。净重数三没有指定三份味基本表示，也无需把这些模式加进紫外的 \((8,15)\) 或 \((8,16)\) 账本。

## 物理反对称化后的 \(QQQL\)

令四个槽按 \(Q,Q,Q,L\) 排列。四个同手征旋量、四个弱基本和四个味基本分别用各自的 \(\epsilon_{01}=+1\) 收缩。这里把弱对偶表示等价改写为基本表示。对任一组双重态指标，记
\[
 P=\epsilon_{12}\epsilon_{34},\quad
 Q_{\rm pair}=\epsilon_{13}\epsilon_{24},\quad
 R_{\rm pair}=\epsilon_{14}\epsilon_{23},\qquad
 P-Q_{\rm pair}+R_{\rm pair}=0 .
\]
单组内这三项张成二维单态空间。这可由 \(\mathbf2\otimes\mathbf2=\mathbf1\oplus\mathbf3\) 得到。三枚夸克必须由 \(\epsilon_{abc}\) 收色。在同一有序 Grassmann 单项中，交换两个 \(Q\) 带来的颜色张量符号与费米重排符号相消，故应投影到三个 \(Q\) 槽的旋量、弱、味复合指标的全对称部分。

每个二维单态空间在置换前三槽的 \(S_3\) 上的特征标为 \((2,0,-1)\)，对应恒等、换位、三循环。例如换位 \((12)\) 发送 \(P\mapsto -P,\ Q_{\rm pair}\mapsto R_{\rm pair}\)，三循环 \((123)\) 发送 \(P\mapsto R_{\rm pair},\ Q_{\rm pair}\mapsto -P\)。三组指标共同投影后的单态维数是 \((2^3+3\cdot0^3+2\cdot(-1)^3)/6=1\)。三组都取同一配对时，交换该配对中的两个 \(Q\) 让三组 \(\epsilon\) 同时反号，投影为零。三组用全不同的配对也为零。复算将三组可取的 27 个配对乘积逐一展开，恰有 18 个存活，彼此只差符号。固定旋量和弱配对为 \(P\) 时，味取 \(Q_{\rm pair}\) 或 \(R_{\rm pair}\) 得到同一个非零张量。

具体取旋量 \(P\)、弱 \(P\)、味 \(Q_{\rm pair}\)，下标 \(a,b,c\) 为色，\(i,j,k,l\) 为弱，\(A,B,C,D\) 为味，\(\alpha,\beta,\gamma,\delta\) 为左手旋量分量。收缩写成
\[
 \mathcal O=
 \epsilon_{abc}\,
 \epsilon_{\alpha\beta}\epsilon_{\gamma\delta}\,
 \epsilon_{ij}\epsilon_{kl}\,
 \epsilon_{AC}\epsilon_{BD}\,
 Q^{a\,\alpha i A}Q^{b\,\beta j B}Q^{c\,\gamma k C}L^{\delta l D}.
\]
以 \(\epsilon_{012}=+1\) 固定颜色方向。按色 \(0,1,2\) 的顺序，再接 \(L\)，为四个字段分别取 \((\text{旋量},\text{弱},\text{味})=(0,0,0),(0,0,0),(1,1,1),(1,1,1)\)。只有将前三个颜色按 \((2,0,1)\) 或 \((2,1,0)\) 放进槽位的两项有贡献。每项在展开后为 \(-1\)，有序单项系数为 \(-2\)。总超荷 \(3q_Q+q_L=0\)，色、弱、味和 Lorentz 都为单态。这个全群不变量对联络的任意味和乐及其子群也不变，包括中心 \(-1\) 与任意嵌入的三阶元素。在味最大圆群下，基本表示的两个相位互逆，见证单项对每个相位各取两次。因此同一 \(E\) 保障净指标，却无法通过自身味规范选择定则禁掉这个六维局域方向。实际轻模投影、Wilson 系数及强子矩阵元需要另算，本复算不定质子寿命。[原书的无味 \(QQQL\) 对照](https://github.com/the-omega-institute/trureturing-books/blob/01da22c293acfa3501a8a8265c5588a20232948d/books/omega-unification/zh/ch09-proton-stability-and-baryon-triality.md#sec-ch09-qqql-and-exactness)

## 与公开阿贝尔模型的比较

- **同一通量上的质量与选择律。** 原 \(X=3B_{\rm baryon}+L_{\rm lepton}\) 模型中，味线满足 \(\langle b^2\rangle=6\)，凝聚场 \(S_3,S_{12}\) 的共同零点交数为 \(216\)。在固定三轻代、重弱双重态由费米子相消混合反常且标准模型单态配对的假设下，重块味质量行列式线的 \(c_1=12b\)，不能处处满秩。模三中性的背景插入保持剩余选择律，单个 \(QQQL\) 荷为 \(4\equiv1\bmod 3\)。这里 \(SU(2)_F\) 的微扰障碍消失，需补的是模二味反常，而四个基本场已经能收成味单态。[三代通量与质量证书](https://github.com/the-omega-institute/trureturing-experiments/blob/614d6afe9dfdbe86257eed725260e72f272b1b36/experiments/ch39-omega-research/replay/ch39-three-family-flux-proton-remnant-mass-obstruction.md) · [原剩余选择律](https://github.com/the-omega-institute/trureturing-experiments/blob/614d6afe9dfdbe86257eed725260e72f272b1b36/experiments/ch39-omega-research/replay/ch39-flavor-remnant-proton-selection.md)
- **对 \(QQQL\) 中性的离散剩余。** 公开对照在相同 SM 联络、Yukawa 矩阵及单态凝聚荷下另选 \(X_C=2Y-(B_{\rm baryon}-L_{\rm lepton})\)。它的剩余 \(\mathbb Z_3\) 在某些规范单态上仍作用非平凡，但 \(X_C(Q)=X_C(L)=0\)，故 \(QQQL\) 中性。保护支赋予 \(QQQL\) 非平凡的剩余荷，中性支的剩余荷为零。秩二味丛容许上式的全 \(SU(2)_F\) 单态。[两套连续荷与同一联络的对照](https://github.com/the-omega-institute/trureturing-experiments/blob/614d6afe9dfdbe86257eed725260e72f272b1b36/experiments/ch39-omega-research/replay/ch39-arithmetic-remnant-identifiability.md)

这个构造把共同的非阿贝尔陈数与逐权净三联系起来。给定的 \(E\) 及其联络是模型输入。从原极小圆弧主联络导出它、证明原格点到光滑指标的对应，以及给出物理轻谱和质子选择律所需的动力学，均属原四问的开放内容。[固定研究图谱](https://github.com/the-omega-institute/trureturing-experiments/blob/614d6afe9dfdbe86257eed725260e72f272b1b36/experiments/ch39-omega-research/README.md#统一问题研究图谱) · [书中 §33.9 四问](https://github.com/the-omega-institute/trureturing-books/blob/01da22c293acfa3501a8a8265c5588a20232948d/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)

## 复算与固定来源

在 replay 目录运行以下命令。Python 3.12.13 标准库实跑两次，退出码均为 \(0\)，标准错误均为空。更换 Python 散列种子后，两份 1782 字节的 JSON 标准输出相同，摘要包含末尾换行。计算覆盖整杯积、权线二次式、紫外局部迹、双重态计数、质量双线性和所有 4096 个候选分量单项上的三组配对。指标定理、常规 Witten 判据与局域张量解释由上述推导给出。[复算脚本](ch39-nonabelian-flavor-three-index-symmetry-anomalies.py)

~~~sh
python3 -B ch39-nonabelian-flavor-three-index-symmetry-anomalies.py
~~~

公开实验输入取提交 614d6afe9dfdbe86257eed725260e72f272b1b36 的 Git 原字节。两份书目上下文取当前书库固定提交 01da22c293acfa3501a8a8265c5588a20232948d。

| 对象 | SHA-256 |
| --- | --- |
| 固定研究 README.md | b025cdec443eb02fe3a3b7e79fcadf86a64c811267213bcf5ed750ac284f4636 |
| ch39-parallel-color-em-seven-index-image.md | 36b0eda9e361b1234d3f3794e9903ea6267622c1510938859104e2ddbadf27cc |
| ch39-parallel-em-flavor-seven-weight-image.md | 8a2578e35e44f0331d7be33d809cae696c56f3a0e9825eacebeb3ec2d4dc3404 |
| ch39-three-family-flux-proton-remnant-mass-obstruction.md | 9a666d3e1b655105b3edf1cdd48fd3d464634f2b8d84a7db5e70a56a8af74571 |
| ch39-flavor-remnant-proton-selection.md | 09aee0a0774f8b0676426d8b1048ee5a6802d7c1e96648df3c08cd855460b1fc |
| ch39-arithmetic-remnant-identifiability.md | f7eda3cccf1e629f95a6c633bab22391ea9162432bc18d2f532fa361612ed2fd |
| 量子几何书 ch39-s11-af-gut-arc-field-grand-unification.md | 5af0140f22b3fabc22336793b8468e7fc6a0044dcc548b8defdee3438e323cc6 |
| 统一书 ch09-proton-stability-and-baryon-triality.md | 482fa38344c0a1a06d68ffd74f486ad3238025bfb606de91f30283b61013877f |
| 本次 Python 源码 | 76d335157a53e8f56752adac3b1818e8e74a8a1e722506d86b2cc4462187d1ae |
| 本次标准输出 | 9a84514af37b165f6d4bb331d1960ac435cedf6a59fca6a621d837cc0c5b12cc |
