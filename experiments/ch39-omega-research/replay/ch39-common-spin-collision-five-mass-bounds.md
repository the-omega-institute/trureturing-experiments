# 原生五步碰撞中，共同自旋下五表示的质量隙

固定原生 \(j=1\) 碰撞逆对。让五个带荷表示用同一个自旋结构 \(\sigma\) 和同一个短线角 \(d\)。每个表示取最低负手征平方质量，以 \(M_{\rm KK}^2\) 为单位。把五个读数从小到大排列，第 \(k\) 个在 \((\sigma,d)\) 上的锐下界依次是
\[
 \left(\frac7{40},\ \frac7{40},\ \frac9{50},\ \frac{97}{490},\ \frac{11}{50}\right).
\]
因此每个 \((\sigma,d)\) 都有至少一个带荷表示达到或超过 \(11/50\)，至少两个达到或超过 \(97/490\)。这些读数是五个表示各自的谱底，表示间相等时仍分别计入。

## 端点谱与场表

在原生五步 Serre 族中，整数相位的平坦底由两条角色 \(\pm\mathbf1/5\) 给出，泡荷三在原点。以原标记基和谱约定，\(\sigma=b/2\)，其中 \(b\in\{0,1\}^4\)。令 \(e=(0,0,1,-1)\)，\(x=qd\) 且 \(d\in\mathbb R/\mathbb Z\) 以周计。在原双钟上 \(d\) 是两角之差。负手征 \(D^+D^-\) 的端点平方本征值除以 \(4\pi^2\) 为
\[
 \left\|n+\frac b2+\epsilon\frac{\mathbf1}5+xe\right\|_*^2,
 \quad \|a\|_*^2=\sum_i a_i^2+\left(\sum_i a_i\right)^2,\quad
 n\in\mathbb Z^4,\quad \epsilon=\pm1 .
\]
每个 \((n,\epsilon)\) 有两重负手征自旋。周期一约定给 \(M_{\rm KK}=2\pi M\)，其中 \(m=M\sqrt{\lambda(D^+D^-)}\)。[固定谱源 ad85f436e，§1–4][spectrum] · [整数相位起泡][bubble]

原中心嵌入为 \(h\mapsto\operatorname{diag}(h^{-2}I_3,h^3 I_2)\)。色、弱基本丛记作 \(V,W\)。对 \(Q,u^c,d^c,L,e^c,N^c\) 依次取 \(V\otimes W,\wedge^2 V,V^*,W^*,\det W,\mathbf1\)，故 \(q=6Y\) 依次为 \(1,-4,2,-3,6,0\)。基本与对偶味号依次为 \(+,-,-,+,-,-\)。秩二 \(SU(2)\) 味丛用行列式交替配对与对偶等谱。每个表示的色弱权共享这个角色，以下重数按每一权给出。光滑内点的三重正手征指标核是另外的轻场。[原短线角色与场表][short] · [固定场表脚本][fields] · [正、负手征及味对偶][spectrum]

## 两个奇偶格给出整圆的精确谱底

置 \(a=n+b/2+\epsilon\mathbf1/5\)，\(u=a_1,\ v=a_2,\ w=a_3+a_4,\ m=n_3+n_4\)。令 \(C=u^2+v^2+w^2/2+(u+v+w)^2\)。配方给
\[
 \|a+xe\|_*^2=C+2\left(x+n_3-\frac m2+\frac{b_3-b_4}{4}\right)^2 .
\]
固定 \(m\bmod2=j_0\) 后，末项对 \(n_3\) 取最小等于 \(2\,\operatorname{dist}(x,j_0/2-(b_3-b_4)/4+\mathbb Z)^2\)。投影格 \(u,v,w\) 的步长为 \(1,1,2\)，平移为 \((b_1/2+\epsilon/5,b_2/2+\epsilon/5,(b_3+b_4)/2+2\epsilon/5+j_0)\)。用每坐标离零最近的格点作试探，得到 \(B=C(u_0,v_0,w_0)\)。所有可能的最小点必满足 \(u^2,v^2\le B,\ w^2\le 2B\)，含等号。这是逐自旋、逐符号和逐奇偶类的有限有理枚举。

设 \(h=b_1+b_2,\ s=b_3+b_4\)。表列 \(\epsilon=+1\) 时各奇偶类的 \(40\min C\)，括号为达到最小值的投影三元组数量。交换第一、二位保留表。整个动量取负对应 \(n\mapsto -n-b\)，把符号反转、\(m\) 送到 \(-m-s\)。故在 \(\epsilon=-1\) 的表中，\(s=1\) 时交换两奇偶列，\(s\) 为偶数时保留两列。独立枚举两符号后，按奇偶类再取最小得到固定谱源 §4 的 \(j=1\) 自旋表。[原自旋最小值][spectrum] · [本篇复算][replay]

| \(h\) | \(s\) | \(m\) 偶 | \(m\) 奇 |
| ---: | ---: | ---: | ---: |
| 0 | 0 | 32 (3) | 12 (1) |
| 0 | 1 | 47 (3) | 7 (1) |
| 0 | 2 | 12 (1) | 32 (3) |
| 1 | 0 | 12 (1) | 32 (2) |
| 1 | 1 | 47 (3) | 7 (1) |
| 1 | 2 | 32 (2) | 12 (1) |
| 2 | 0 | 12 (1) | 32 (2) |
| 2 | 1 | 27 (1) | 27 (3) |
| 2 | 2 | 32 (2) | 12 (1) |

记 \(\Delta(x)=\operatorname{dist}(x,1/4+(1/2)\mathbb Z)\)，\(\delta_\alpha(x)=\operatorname{dist}(x,\alpha+\mathbb Z)\)。下表覆盖全部 16 种自旋，同时适用于 \(q=0\)（取 \(x=0\)）。前两行在每个奇偶类对两符号取最小后，两类基值相等，距离中心在 \(1/4,3/4\) 周。后两行的较高分支基值为 \(4/5\)，只在较低分支的反点 \(x\equiv\alpha+1/2\pmod1\) 追平。

| \(b\) | \(m_{\min}^2/M_{\rm KK}^2\) | 最低内模重数 |
| --- | --- | --- |
| 0001、0010、0101、0110、1001、1010 | \(7/40+2\Delta(x)^2\) | 通常 2，\(x\in(1/2)\mathbb Z\) 时 4 |
| 1101、1110 | \(27/40+2\Delta(x)^2\) | 通常 8，\(x\in(1/2)\mathbb Z\) 时 16 |
| 0011、0100、1000、1100 | \(3/10+2\delta_0(x)^2\) | 通常 4，\(x\equiv1/2\pmod1\) 时 20（0011）或 16（其余） |
| 0000、0111、1011、1111 | \(3/10+2\delta_{1/2}(x)^2\) | 通常 4，\(x\equiv0\pmod1\) 时 20（0000）或 16（其余） |

重数计入每个极小投影三元组的两个旋量。末项距离在格距一的反点有两个最近 \(n_3\)，等距的符号与奇偶分支相加。只有第一行的六种自旋能在带荷圆上低于 \(3/10\)。中性平方隙恒为 \(3/10\)（\(b\) 恰有一位或两位为 1）或 \(4/5\)（其余），与源表一致。对所有自旋和荷，前两个动量分量中的 \(\pm1/5\) 均排除了零动量。[源谱重数及中性表][spectrum]

## 五个表示的同时阈值

对混合末两位的自旋，取 \(z=2d\bmod1\)，并用反演取 \(z\in[0,1/2]\)。令 \(\delta(y)=\operatorname{dist}(y,1/2+\mathbb Z)\)。平方隙为该自旋的基值加 \(\delta(qz)^2/2\)。五个绝对荷组成 \(\mathcal Q=\{1,2,3,4,6\}\)。令 \(r_k(z)\) 为五个距离 \(\delta(qz)\) 的第 \(k\) 小值。各距离的折点满足 \(2qz\in\mathbb Z\)，两距离相等当且仅当 \((q-p)z\) 或 \((q+p)z\) 为整数。因此 \(r_k\) 在下列 \(\Omega\) 的连续两点之间为斜率非零的仿射函数，极小值及所有取等相位可在分点求得：
\[
 \Omega=\left\{\frac{n}{m}:0\le 2n\le m,\ n\in\mathbb Z,\
 m\in\{1,2,3,4,5,6,7,8,9,10,12\}\right\}.
\]
分母来自 \(2q,q-p,q+p\)（\(q>p\)）。去重后共 19 点，以下为逐列取最小的有理数结果。表中 \(z\) 通过 \(2d\bmod1\) 及反演还原为共同相位。

| \(k\) | \(\min r_k\) | 全部取等 \(z\in[0,1/2]\) | 六种低隙自旋的平方隙下界 |
| ---: | ---: | --- | ---: |
| 1 | \(0\) | \(1/12,1/8,1/6,1/4,3/8,5/12,1/2\) | \(7/40\) |
| 2 | \(0\) | \(1/4,1/2\) | \(7/40\) |
| 3 | \(1/10\) | \(2/5\) | \(9/50\) |
| 4 | \(3/14\) | \(3/7\) | \(97/490\) |
| 5 | \(3/10\) | \(1/5,2/5\) | \(11/50\) |

其余两种混合自旋沿同一张相位表把每个平方隙提高 \(1/2\)。同末两位的自旋在 \(z=d\bmod1\) 下用同一个 \(\Omega\)。中心 \(\alpha=0\) 时，五项在 \(d=0\) 同时取到 \(3/10\)。中心 \(\alpha=1/2\) 时有序的锐下界依次为 \(3/10,3/10,8/25,96/245,12/25\)，来自上表的 \(3/10+2(\min r_k)^2\)。所有这些自旋的带荷平方隙至少为 \(3/10\)，因此全 16 种的联合锐值都来自表中的六种低隙自旋。

同一自旋的两个表示按 \(d\) 比较时，恰在 \((q-p)d\) 或 \((q+p)d\) 属于 \(\ell\mathbb Z\) 时同隙，其中混合末两位取 \(\ell=1/2\)，同末两位取 \(\ell=1\)。可代入 \(p=0\) 比较可选中性态。取 \(z=d/\ell\bmod1\) 并用反演折到半圆。\(z=0\) 时六项同隙。其余三项或更多同隙出现在 \(z=1/5,2/5\) 的 \(Q,u^c,e^c\)，\(z=1/3\) 的 \(Q,u^c,d^c\) 和 \(N^c,L,e^c\) 两组，以及 \(z=1/2\) 的 \(N^c,u^c,d^c,e^c\)。因此带荷表示在非零折叠角至多三个同隙。取平方截止 \(39/200\) 时，只有六种低隙自旋可有表示严格低于截止，其条件是 \(\Delta(qd)<1/10\)。例如在 \(b=0010\) 取 \(d=0,1/36,1/8,1/5\) 时，分别有 \(0,1,2,3\) 个低于截止。

## 近碰撞的统一排除

固定谱源 §2、§5 给出沿整数碰撞的第一归一化平方本征值一致收敛，覆盖紧短线圆和 16 种自旋。两端由原生联络的整数相位起泡结论识别。给定平方截止 \(c\in[39/200,97/490)\)，设裕量 \(\eta=97/490-c>0\)。存在共同的穿孔整数相位邻域，使所有自旋、共同短线角和五个表示各自的平方谱底与端点值相差小于 \(\eta/2\)。于是至少两个表示的整个负手征塔严格高于 \(c\)，每个相位至多三个表示可有塔模在截止以内。取 \(c=39/200\) 时裕量为 \(29/9800\)。所有合格实际零点只要其首钟相位进入该邻域，就满足这个条件，和第二钟的取值无关。这里的锐值是端点共同相位圆上的锐值。收敛定理给出邻域的存在性，宽度和逐零点物理质量误差仍待定量估计。[固定源的谱收敛与单位][spectrum] · [实际零点的适用条件][bubble]

## 复算

在 replay 目录以启用断言的 Python 3 执行。独立脚本只用标准库的有理数和整数，核对极化角色、场表、自旋格两符号的双奇偶最小值、代表角直接四维格枚举、最低重数和 \(\Omega\) 上的排序。固定源的现有格谱脚本也复跑通过。[本篇复算][replay] · [源复算][spectrum-py]

~~~sh
python3 -B ch39-common-spin-collision-five-mass-bounds.py
~~~

Python 3.12.13 实跑退出 0，标准错误 0 字节。标准输出含末尾换行共 1322 字节，SHA-256 为 `ea4c9f96ffc6b639dd900c1ccadb8892679ec08839db83194abc6693e6ee9f2d`。本项属指定谱模型的有限算术。按同一主联络无事后拟合的标准，原四问仍开放（\(0/4\)）。[《量子计算的几何直觉》§33.9][book] · [《Omega 统一》第十五章][omega]

本地谱源正文和脚本的 SHA-256 分别为 `ba5272a7f605d3a4b24fd4f66a6f7e5adf28af8a1f0e8a91ad51b42bf669069f` 与 `bb4d3b5bbe69069643aa52f867a647919edae99a1e028051265355424b25c739`，与已有近碰撞证书的固定输入一致。[固定输入登记](ch39-uniform-collision-gauge-window-on-interior.py)

[spectrum]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad85f436e6163e9114f81b4718ff6107db6871c0/experiments/ch39-omega-research/replay/ch39-instantonic-collision-twist-spectrum.md
[spectrum-py]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad85f436e6163e9114f81b4718ff6107db6871c0/experiments/ch39-omega-research/replay/ch39-instantonic-collision-twist-spectrum.py
[bubble]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad85f436e6163e9114f81b4718ff6107db6871c0/experiments/ch39-omega-research/replay/ch39-cyclic-serre-integer-phase-bubbling.md
[short]: ch39-hypercharge-from-native-short-flavor-line.md#商群表示与实际三重核
[fields]: https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py#L33-L35
[replay]: ch39-common-spin-collision-five-mass-bounds.py
[book]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q1-action-and-ew
