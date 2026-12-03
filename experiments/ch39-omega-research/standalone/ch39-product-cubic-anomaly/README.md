# 固定重场时的乘积群立方反常与全壳九代

独立规范化 \(SU(5)\times SU(10)\)，按源模型只保留指定的左手重场和两种左手轻表示。两项四维微扰立方规范反常同时消失，当且仅当 \(N_\psi=N_\chi=3\)。在第一枚实际正黎曼零点，全接地壳的正谱给两种表示各九个自由 Dirac 锥。若将这十八个锥都按源约束投成左手 Weyl 场并保留原重场，锁定前的两个反常系数是 \((-6,+6)\)。该九代谱在对角群下通过同一立方检验。证据是有限模型中的书面证明、整数多项式复算与第一枚零点的外向区间证书。[几何场表][triality] · [全壳证书及复算][baryon] · [反常复算](replay.py)

## 原作用与场数

原书主联络把边的规范输运定义在 \(U(1)_Y\times SU(2)_L\times SU(3)_C\)，并规定希格斯折叠桥与雷吉负载。这里检验的高能乘积群属于另一个明确的锁定模型。源文从完整 \(SU(5)\) 顶角与三重相位要求推出李代数闭合，再选择把两个因子都规范化，并引入标量锁定场与重费米子。原书主联络本身没有规定这份乘积群场表。[原书主联络与四问][master] · [锁定模型的顶角闭合][closure]

取 \(V=\mathbb C^5=C\oplus W\)，\(E=\wedge^2 V\)，\(\rho(g)=\wedge^2g\)，并写靶群基本为 \(10_{\rm t}\)。固定源模型中全部费米子使用左手约定。

| 场 | 左手费米子表示 | 份数 |
| --- | --- | ---: |
| \(\psi\) | \((\bar 5,1)\) | \(N_\psi\) |
| \(\chi\) | \((1,10_{\rm t})\) | \(N_\chi\) |
| \(S_a\) | \((E,1)\) | 3 |
| \(T_b\) | \((1,\overline{10}_{\rm t})\) | 3 |

这里沿用固定源码的 \(S_a,T_b\) 记号，\(a,b=0,1,2\)。壳实现各给 \(S,T\) 一个壳值场，并以 \(2Q_{19}-I\) 为 Wilson 质量。中性 \(E_{19}\) 在三个旋转字符中各有一条线，两场分别施加左手约束。标量 \(X,Y\) 变换为 \(bX\rho(g)^{-1},bY\rho(g)^{-1}\)，\(h\) 是源基本标量。它们不贡献 Weyl 反常。源锁定项是 \(T_{-a-1}XS_a,\ T_{-a}YS_a\) 及其厄米共轭。共轭项用原 Grassmann 变量，场表中没有因该共轭项而增列的独立右手费米子。[源重场作用][heavy] · [壳质量、标量轮廓和手征约束][triality]

设 \(P\) 投到 \(\wedge^2 C\)，固定背景 \(X=vP,\ Y=v(I-P)\)。在这一背景下，\(X\) 的家族矩阵在 \(CC\) 上重复三次，\(Y\) 的矩阵在 \(CW,WW\) 上重复七次。指定轮廓的未归一矩阵行列式分别为 \(-675\) 与 \(81000\)。当 \(v>0\) 且两项的公共耦合均非零时，交叉质量的秩为 \(3\cdot3+7\cdot3=30\)。在实际锁定群 \(H=S(U(3)\times U(2))\) 上，\(S,T\) 变成共轭表示而形成 30 个 Dirac 分量。每个锁定前的单独场依然必须按原乘积群和左手约定计入反常。[固定重质量的复算][triality]

## 两个独立的立方条件

归一化每个 \(SU(n)\) 左手基本的立方系数为 \(1\)。将 \(F_5,F_{10}\) 视为独立曲率并略去两项公用的反常多项式归一常数。若 \(x_i\) 是任意无迹对角源生成元的五个本征值，则
\[
 \sum_{i<j}(x_i+x_j)^3
 =4\sum_i x_i^3+3\sum_{i\ne j}x_i^2x_j
 =\sum_i x_i^3.
\]
第二步用 \(\sum_{j\ne i}x_j=-x_i\)。对角化和极化把此等式推广到完整不变对称三线性迹。共轭表示的立方迹取负，右手场也相对左手取负。四种费米子各只对一个因子带荷。两个简单群的生成元迹均为零，因而也没有跨两个因子的交叉立方项。总六形式的纯规范部分为
\[
 I_6^{\rm gauge}\ \propto\
 (3-N_\psi)\operatorname{tr}_5 F_5^3
 +(N_\chi-3)\operatorname{tr}_{10}F_{10}^3 .
\]

可在任一因子单独取生成元 \(\operatorname{diag}(1,1,-2,0,\ldots,0)\)，其基本立方迹为 \(-6\)。令另一因子曲率为零即分别测得两个系数。若两群都是独立四维规范冗余，且使用具有通常单物种连续反常的手征实现、无额外带反常费米子或补偿扇区、无流入，则局部立方反常相消等价于 \(N_\psi=N_\chi=3\)。若允许两类费米子含两种手征，等式约束的是左减右的有号重数。固定重场本身是输入。若另外允许 \(S,T\) 各取 \(m\) 份，等式就容许 \(N_\psi=N_\chi=m\)。只用源的两种保持残余对称的重顶角并要求两块都满秩时，逐荷重数还满足 \(n_a=m_{-a-1}=m_{-a}\)，因此可以取任意个完整重荷三重组。取一组是该构造的最小正选择。[源重场与两块配对条件][heavy] · [整数复算](certificate.json)

## 实际零点全壳与锁定后的检验

固定首枚正零点、单位钟荷和边幅、目的行约定、极点接地及原反幺正比较。三个 \(R=\omega^r\) 块均为六维，反幺正对称交换正负，复算在覆盖该实际零点的高度区间上分别排除零行列式。每块惯性 \((3,3,0)\)，故 \(P_+\) 的全壳秩是 \(9\)。给 \(\psi,\chi\) 使用同一个 \(M=2P_+-I\) 时，单位链与 \(r_{\rm Wilson}=1\) 下每个正质量方向给一条自由 Dirac 锥。若这些锥全部施加左手约束并实现通常的单物种手征连续极限，则 \(N_\psi=N_\chi=9\)。乘积群系数为 \((-6,+6)\)，两个独立见证的立方迹分别为 \(36,-36\)。只把一种表示改回三份时，另一因子的反常仍非零。未施加 Weyl 约束的自由 Dirac 锥包含左右两种手征，这些轻场本身是矢量状，对立方反常的贡献为零。若只取消轻场的 Weyl 约束，三个左手重多重态各自的贡献仍在，总系数变为 `(+3,-3)`。[全壳区间][baryon] · [自由 Wilson–overlap 作用][free]

在共同壳对角的四维酉链上，负质量 Wilson 块可写成 \(I+W+K\)，其中 Wilson 拉普拉斯项 \(W\ge0\)，\(K^\dagger=-K\)。路径 \(I+t(W+K)\) 的 Hermite 部始终 \(\ge I\)。这是保持规范协变及核谱隙的变形，在 \(t=0\) 给出与规范链无关的 Weyl 投影，故这批负质量壳方向不提供相反的微扰规范反常类。这个论证适用于指定壳分块。正质量块仍须在给定规范场域证明局域性、谱隙与测度。[固定壳对角链与负质量变形][triality]

对外平方嵌入的对角群，\(\operatorname{tr}_{10}(\rho_*F_5)^3=\operatorname{tr}_5F_5^3\)，故反常拉回的系数是 \(N_\chi-N_\psi\)。在实际锁定群 \(H\) 内，\(6Y=\operatorname{diag}(-2,-2,-2,3,3)\) 的源基本立方迹为 \(30\)，所以该检验恰要求两类轻重数相等。九份完整家族也通过此检验。残余三重性的单位弱瞬子试验对统一荷一的完整家族只给 \(3\mid N\)。全壳各保留三个 \(r=0,1,2\) 时，轻场的瞬子总相位指数是 \(-4\sum_r r\,3\equiv0\pmod3\)。两组测试均容许九代。全壳荷集合却不能令 \(F\) 单独禁止所有轻味的 \(QQQL\)。[弱瞬子与锁定稳定子][triality] · [任意轻味的算符检验][baryon]

固定重场在真空中的满秩配对证明了这 30 个 Dirac 分量可在 \(H\) 下变重。保持一个规范群的普通不变质量配对总移除净反常为零的组合，因此无法靠这种镜像质量改变独立高能因子的系数。标量凝聚也无法修复在可取零标量背景的整个高能乘积群上的反常。若只定义锁定后的理论，则只需在其定义的规范群和背景域检验。若保留高能乘积群并另加补偿扇区、改变场手征或改变拓扑实现，就须重新计算反常及镜像去耦。仅靠局部立方相消仍缺少完整的相互作用 Weyl 测度、全局及离散反常检验、镜像排除，以及产生这些场及其质量选择的作用推导。[源粗糙背景与约化链测度][triality]

## 与原四问的关系

- **第一问。** 本检验约束参与阈值计算的场数。投影规范差在整个钟环面可达所需比值，并在给定容差内有正密度实际零点。固定证书的根窗仍排除另一条规范差及给定质量窗的联合匹配。无量纲比值消去了公共质量单位。固定物理尺度、精确编号、同时匹配的两条差及 Higgs 参数仍需从一个作用求出。[投影规范比、窗口和质量尺度][torus]
- **第二问。** 在固定重场下排除了首枚零点的全壳同手征九代方案。立方迹只读净重数，无法选三条线或指定 \(R=\omega\)、正谱符号及手征。19 点壳的取向、荷一完整字符、单枚实际零点与 Wilson 指派是四个不同的输入。49 点规则通过另给的 Haar 目标定出首一三次多项式的两个低次系数。它提供钟环面上的可复算选择规则，从原作用得到目标函数、取向和 Wilson 指派，仍需另证。[全壳取向与自由核][baryon] · [49 点变分与证书][selector]
- **第三问。** 固定 \(F\) 且要求全味 \(QQQL\) 禁戒、上型非零和下型满秩时，源荷规则要求 \(\psi,\chi\) 均取 \(r=1\)。同一个模型的两个直接同站顶角在该正谱空间各只有秩一。仍待从共同作用得到可行的跨壳有效顶角、实际夸克和轻子谱及混合、量子测度与全阶重子选择。[算符、荷与秩一证书][baryon]
- **第四问。** 固定 45 个轻 Weyl 分量及 30 个重 Dirac 分量时，指定真空与共同固有时核下有平均带荷分辨率上界。这里的反常账本与该场数相容，无法从中定出绝对体积项、Newton 系数或洛伦兹自旋二传播。四问从同一原作用闭合的数目仍为 \(0/4\)。[带荷响应与真空条件][vacuum] · [固定研究图谱][map]

## 复算

在实验仓库根目录使用 Python 3.12、python-flint 0.9.0 和 SymPy 1.14.0。下列命令按提交读取原输入，先分别重放首枚实际零点及固定重场的证书，再用只依赖 Python 标准库的程序展开两组独立 Weyl 立方迹。三次展开对无迹 Cartan 的全部多项式系数核对，给出独立因子、对角拉回与单位弱瞬子三项账本。[反常输出](certificate.json)

~~~sh
set -eu
pinned=$(mktemp -d)
prefix=experiments/ch39-omega-research/replay
result=experiments/ch39-omega-research/standalone/ch39-product-cubic-anomaly
baryon=98a499eb0be7564f441624e8eb1f9238c3939a89
triality=7badc8183762647835a77b384e02cd71df8c2822
for file in ch39-baryon-selects-character.py ch39-baryon-selects-character.json; do
    git show "$baryon:$prefix/$file" > "$pinned/$file"
done
for file in ch39-geometric-baryon-triality.py ch39-geometric-baryon-triality.json \
            ch39-shell-clock-holonomy.py ch39-grounded-free-overlap.json; do
    git show "$triality:$prefix/$file" > "$pinned/$file"
done
for name in ch39-baryon-selects-character ch39-geometric-baryon-triality; do
    python3 -B "$pinned/$name.py" > "$pinned/$name.output"
    diff -u "$pinned/$name.json" "$pinned/$name.output"
done
python3 -B "$result/replay.py" "$pinned" > "$pinned/anomaly.output"
diff -u "$result/certificate.json" "$pinned/anomaly.output"
~~~

[master]: https://github.com/the-omega-institute/trureturing-books/blob/e33dd73f5629185880dcaddedbee0b9573fafc5f/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#def-ch39-af-gut-master-connection
[closure]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/%CE%A9%E5%A4%8D%E7%AE%97%E8%AF%B4%E6%98%8E.md#完整规范顶点在壳三重相位下生成的李代数
[heavy]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/%CE%A9%E5%A4%8D%E7%AE%97%E8%AF%B4%E6%98%8E.md#三代手征物质与不破坏壳相位的重费米子质量
[triality]: https://github.com/the-omega-institute/trureturing-experiments/blob/7badc8183762647835a77b384e02cd71df8c2822/experiments/ch39-omega-research/replay/ch39-geometric-baryon-triality.md
[baryon]: https://github.com/the-omega-institute/trureturing-experiments/blob/98a499eb0be7564f441624e8eb1f9238c3939a89/experiments/ch39-omega-research/replay/ch39-baryon-selects-character.md
[free]: https://github.com/the-omega-institute/trureturing-experiments/blob/c2391d0190a1906d4eb4cbf1a5e62872e6cff580/experiments/ch39-omega-research/replay/ch39-grounded-free-overlap.md
[torus]: https://github.com/the-omega-institute/trureturing-experiments/blob/92e141aff5941111555f8fe5cd93dcdc6185bedf/experiments/ch39-omega-research/standalone/ch39-cubic-gauge-torus-range/README.md
[selector]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd7587830b7c503ea0de44bab3559ddb54503f08/experiments/ch39-omega-research/standalone/ch39-finite-cubic-selector/README.md
[vacuum]: https://github.com/the-omega-institute/trureturing-experiments/blob/6be7e2c2b92400e8076ec07e8982b434d77cad57/experiments/ch39-omega-research/standalone/ch39-averaged-charged-resolution/README.md
[map]: https://github.com/the-omega-institute/trureturing-experiments/blob/f9087066838fd56fcd20b39b6480deb740e7d658/experiments/ch39-omega-research/README.md#统一问题研究图谱
