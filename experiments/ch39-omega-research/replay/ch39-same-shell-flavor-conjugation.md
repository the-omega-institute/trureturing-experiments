# 同一实际零点上的味共轭反例

**结论。** 固定第 2,852,211,511 枚实际正零点、原十九站壳矩阵与 #11661 标定的同一组实 Yukawa 系数。在六面单态势允许的两支共轭极小上，三步、四步以及任意阶壳返回量逐站完全一致。两支经 §8.3 的四步有理折叠给出相反的非零 Jarlskog 不变量。返回量给两支的共同数据。若把 §8.4.1 的正支选择当作已知规则，零能五站三步返回足以恢复双钟并计算该规则指定的 J。

## 精确推导

写 U、V 为 724、804 两类弦的原钟因子，d = arg(U/V)/(2π) 取最近整周代表。六个实和乐平均给出 c = √(221952/222481) cos(2πd)。印出的正支是 S₊ = exp(i arccos(c)/3)。其共轭 S₋ 满足同一个实六次势条件。具体地，(|S|²−1)² + (Re S³−c)² 是实现给定模长及角条件的显式非负六次势，S₊、S₋ 均取零值。它说明角条件允许两支。此处采用书中注明的电弱单态和实 Yukawa 字典。六次势的这一显式写法用于复算极小点。[六面模型公式与正支](https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/omega-unification/zh/ch08-flavor-hierarchy-and-ckm.md#sec-ch08-ckm-reconstructions)

在质量递增的上型基中，Y 的对角元为实数。每个非对角元是 (S,S̄²) 或 (S̄,S²) 的实线性组合，故 Y(S̄)=overline{Y(S)}。令 X₀=I，Xⱼ₊₁=[Xⱼ+(I−Y†Y)Xⱼ⁻¹]/2，K=Y(I+X₄)⁻¹，F=2K(I+K†K)⁻¹。实系数的加法、乘法、伴随和求逆都同逐元共轭交换，所以 F(S̄)=overline{F(S)}。上型基的质量标签相同。取 H=FF†，依递增顺序记其本征值为 λ₀、λ₁、λ₂。原 J 公式为 Im(H₀₁H₁₂H₂₀)/[(λ₁−λ₀)(λ₂−λ₀)(λ₂−λ₁)]。共轭保持质量、谱投影的对角和九个 CKM 模方，反转循环虚部。相同的 γ、U、V 给出同一 M(0)，所以每个 (M(0)ᵏ)ₚₚ、实加权组合及所有仅依赖该壳矩阵的量都严格相等。此等式来自两支使用同一矩阵，证书中的 Arb 误差仅用于非零值和输入的包围。[四步折叠的原复算式][newton] · [原壳矩阵式][shell] · [J 的循环公式](https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/omega-unification/zh/appendix-a-native-ckm-clock-harmonics.md)

四步折叠还严格保留左奇异谱投影。对每个原奇异值 0 ≤ y ≤ 4/5，正迭代 xⱼ(a) 取 a=1−y²。由 x₀=1 得 xⱼ≥√a，且 xⱼ₊₁′(a)=[(1−a/xⱼ²)xⱼ′(a)+1/xⱼ]/2>0。于是 k=y/(1+x₄) 随 y 严格递增且 0≤k<1，2k/(1+k²) 随 k 严格递增。两支折叠的谱顺序和左右奇异向量不发生交换。此性质也适用于同一收缩条件下的实对角上型折叠。[四步折叠的收缩窗][newton]

## 有限证书

外高度护栏 (1001884150.15625,1001884150.1875) 的全临界带计数为 2852211510、2852211511。内高度护栏精确端点为 310068126055256540103252196749042973·2⁻⁸⁸ 和 2480545008442052320826017573992343785·2⁻⁹¹。两端 Hardy Z 分别为负和正。复算使用 256 位 Arb，重验计数、内护栏异号及其落入共享缓存的 2⁻⁴⁰ 格高度护栏。正差钟为 93.415232595477075… 纳周。#11661 的校准高度独立由序号求得并核对原书给出的有理端点。反例两支均使用这一枚高零点的原相位，有限隔离无须全局 RH 推断。[具名零点证书][height] · [零点、标定输入和几何系数][probe]

| 味坐标 | 折叠后的 J₊ 严格区间 | 折叠后的 J₋ |
| --- | --- | --- |
| 原六面 | (9.72173072196, 9.72173072197)×10⁻⁶ | −J₊ |
| §15.3 的六边平均 | (3.11530924783, 3.11530924784)×10⁻⁵ | −J₊ |

第二行另把六边平均的精确系数 √(7080623907788318976/7258667016988758007) 代入同一实字典。计算用整数坐标逐边验证该系数，沿用同一高度、双钟和标定。该行所处具名零点也是已发表两档规范交汇见证，交汇依赖另给的五座 Dirac 塔、两档标量、自旋及顶输入带。这里检验两个固定背景的味读数，完整场作用量、味反馈及质子寿命仍由第三问的独立约束决定。[六边系数和味读数][probe] · [规范流的场表及范围][height]

在解压后的复算目录运行 `python3 -B ch39-same-shell-flavor-conjugation.py`。程序读取公开包内的壳矩阵、味字典与高度护栏，重算零点计数、Hardy 符号及两支的折叠矩阵。[区间证书](ch39-same-shell-flavor-conjugation.json)

## 第三问所缺的输入

设 ω=e^(2πi/3)。字典满足 Y(ωS)=D Y(S)D†，D=diag(1,ω,ω²)，所以同一 Z₃ 轨道是同一个带符号 CKM 读数。两个共轭轨道的标签可以取 Im(S³)=±√(1−c²)。在 S、S̄ 的实值多项式中，同时要求 Z₃ 不变和共轭奇性时，次数低于三的候选只有常数与 |S|²，二者共轭偶。Im(S³) 因而是这个有限模型内最低次数的单态取向读数。任选相同壳数据的 J 估计，其两支中至少一支的绝对误差达到 |J₊|。若有限配分函数在固定壳上以共轭对称测度对两支求平均，J 的期望为零。选择非零物理符号需要从共同作用中导出区别两支的耦合，或给出选支的边界条件。印出的正支约定与 #11661 的 CKM 相位标定已提供味输入。[书中三步双钟反演](https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/omega-unification/zh/ch01-behrend-shell-and-frequencies.md#sec-ou-1-2) · [第三问原文](https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q3-unified-flavor-and-proton)

[newton]: https://github.com/the-omega-institute/trureturing-experiments/blob/6f369c4b7e68b31aaf869d79a7b2bd7db7a8f9f8/experiments/ch39-omega-research/replay/ch39-finite-rational-fold-accuracy.py#L23-L47
[shell]: https://github.com/the-omega-institute/trureturing-experiments/blob/6f369c4b7e68b31aaf869d79a7b2bd7db7a8f9f8/experiments/ch39-omega-research/replay/ch39-arc-relative-determinant.py#L6-L48
[probe]: https://github.com/the-omega-institute/trureturing-experiments/blob/6f369c4b7e68b31aaf869d79a7b2bd7db7a8f9f8/experiments/ch39-omega-research/replay/ch39-six-edge-algebraic-quark-observables.md
[height]: https://github.com/the-omega-institute/trureturing-experiments/blob/6f369c4b7e68b31aaf869d79a7b2bd7db7a8f9f8/experiments/ch39-omega-research/replay/ch39-outer-actual-zero-exact-gauge.md
