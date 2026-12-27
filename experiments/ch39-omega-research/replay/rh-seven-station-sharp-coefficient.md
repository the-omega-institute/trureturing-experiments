# 七站固定直达读数的尖锐系数：Λ₇ = t

七个点 x₀=0, x₁,…,x₆ ∈ ℝ³ 满足 ‖x₆‖²=6。每一对的平方距离 ‖x_j−x_i‖² 与目标 j−i 之差叫作误差。记

Λ₇ = min max_{0≤i<j≤6} |‖x_j−x_i‖² − (j−i)|，

min 取遍所有这样的七点。本文证明 Λ₇ = t，其中 t ≈ 0.3159635192 是一个六次整系数多项式的根，并证明最优的平方距离表只有一张。这个问题来自书稿《OMEGA 统一》附录 A“原生路线时钟的周期控制”里的“七站网格的精确直达读数”一节，下文的“书中”都指那一节。

**证据标注。**

- 〔推导〕：书面推导，步骤写在文中。
- 〔精确，程序名〕：有理数、整数或严格区间（arb 球、有理端点区间）运算。
- 〔严格浮点，程序名〕：双精度计算，加上写明的误差界。
- 〔浮点〕：没有误差界，只作旁证。
- 〔未核〕：没有检查。

程序与数据在子目录 `rh-seven-station-sharp-coefficient/`，下文只写其中的文件名；`review/` 开头的是第二位读者的程序。注明“程序没有归档”的计算都不进入证明。

本文由一位作者写成。第二位读者以找错为目的重推了证明，并另写程序核对，见第 8 节。复核指出的表述问题已在本文改正。

## 0 结论

1. **Λ₇ = t。** 这里 t ≈ 0.3159635192 是 20t⁶+60t⁵−167t⁴−576t³−375t²+54t+40 在 (0.3159635192, 0.3159635193) 中的根。书中的上界构型（第 2 节）就是最优构型，最小值取得到。
   证据：〔推导〕＋〔精确，`local_exact.py`、`local_lemma.py`、`cert_exact.py`、`polytrack.py`〕。
   这是计算机辅助证明。证明里的判定都用精确有理数、整数或严格区间（arb 球）运算（python-flint）。浮点只用来挑选切面、截面、基底、乘子方向和几个界的候选值，挑完逐项精确核验。
2. **最优平方距离表唯一。** 任何最大误差 ≤ t 的三维构型，其 20 个误差恰好等于书中构型的误差。这张表在反射 i↦6−i 下不变，所以“不计反射唯一”就是“唯一”。构型本身在保持原点的正交变换（含镜像）下唯一。〔推导＋精确，同上〕
3. **局部。** 书中构型（模去转动）是严格局部极小。一阶检验通过：16 个带符号梯度在 14 维切空间上张满，并有一组全正的系数 μ_k，使 Σμ_ks_kδ_k 在切空间上恒为零。所以最大误差沿任何非转动方向一阶增长。〔精确，`local_exact.py`；推导见第 3 节〕
4. **没有找到更好的构型。** 6 类起点、共 15000 次局部优化，最好值都是 t（相差小于 10⁻¹⁰），次优局部极小 0.337769。〔浮点，程序没有归档〕这与 1、2 一致，本身不是证明。
5. **对照都按预期失败。** 去掉截面时证书失败；τ 略大于 t 时出现第二个实现；只用到“秩 ≤4”的证书在 τ ≥ 0.188272 时必然失败。见第 6 节。
6. **限制。** 证明依赖 FLINT 的精确运算和本目录的程序。第二位读者用自己写的程序重算了情形 A 的证书、情形 B 的常数和书中构型的精确数据，他的证书与常数程序不用 FLINT，见第 8 节。没有 Lean 形式化。

```
x₀=0、‖x₆‖²=6 的七点，20 个误差都在 [−t,t] 里
     │  第 1 节：K(ε) = I + Σ ε_m K_m 半正定，秩 ≤ 3
     ▼
截面：φ̃·ε ≤ c̃ ？
     │
     ├─ 是（情形 A）→ ε 在多面体 P 里
     │      P 的每个顶点上 L₃(K) 正定（第 4.5、4.8 节，cert_exact.py）
     │      → K 的三个最小特征值之和 > 0 → 与“半正定且秩 ≤ 3”矛盾
     │
     └─ 否（情形 B）→ 截面引理：‖ε−ε*‖₁ < X_cap
            X_cap < ρ_loc → 局部引理：ε = ε*（第 4.6 节，local_lemma.py）
     ▼
最大误差 ≤ t 的构型都有误差表 ε*；书中构型的最大误差恰为 t（第 2 节）
     → Λ₇ = t
```

## 1 问题与化归

- 点 x₀=0, x₁,…,x₆ ∈ ℝ³，‖x₆‖²=6。误差 ε_ij = ‖x_j−x_i‖² − (j−i)。(0,6) 的误差恒为 0，余下 20 对是自由坐标。
- 增量 y_k = x_k − x_{k−1}（k=1,…,6），K = (y_a·y_b) 是 6×6 Gram 矩阵。因为 x_j−x_i = Σ_{k=i+1}^{j} y_k，所以 ‖x_j−x_i‖² 是 K 在下标块 (i,j]×(i,j] 上的元素和。〔推导〕
- 这给出 Sym₆（21 维）到 21 个读数的线性双射。K=I 对应全零误差。反过来 K(ε) = I + Σ_m ε_m K_m，其中 K_m = −½(r_i r_jᵀ + r_j r_iᵀ)，r_i 是 6×7 差分矩阵的第 i 列，2K_m 是整数矩阵。〔推导〕程序逐项核对：I+K_m 的 21 个误差恰为单位向量 e_m。〔精确，`cert_exact.py` 自检 (i)〕
- 三维实现 ⇔ K(ε) ⪰ 0 且秩 ≤ 3（Gram 矩阵的标准事实）。最大误差 ≤ τ ⇔ ε ∈ [−τ,τ]²⁰。〔推导〕

**哪一步用 RH。** 等式 Λ₇ = t 是欧氏几何的陈述，第 1 至 7 节的证明不用 RH。〔推导，逐节看过〕书中还有一句话：最大绝对对数重叠误差的首项是 Λ₇A_h。这句话在书中以“假设 RH”起头，用到 RH 之下目标重叠的展开式 G_ij = 1 − A_h(j−i) + o(A_h)（i<j），还用到书中六站的紧致性与提升论证（端点平方距离改为 6）。本文只定出其中的常数 Λ₇，没有核对那个展开式〔未核〕。

## 2 书中构型 ε*

令 w = 2+t，e = √(3/2+t)，c = (1+t)/e，a = (1−t)/(2c)，b = √(5/6−t−a²)，d = √(w−w²/6−c²)，根号都取正。七个点依次是

(0,0,0)，(a,−b,1/√6)，(c,−d,w/√6)，(e,0,3/√6)，(c,d,(6−w)/√6)，(a,b,5/√6)，(0,0,√6)。

ε* 是这个构型的误差向量。以下〔精确，`local_exact.py`〕：

- 上面的六次多项式在 ℚ 上不可约。t 用精确有理区间包住，符号用 arb 球严格判定，零用约化多项式精确判定。
- 各被开方的量为正，bd = (1+5t)/6，‖x₆‖² = 6。
- 16 对误差恰为 ±t：
  - +t：(0,2) (0,3) (1,4) (2,5) (3,6) (4,6)
  - −t：(0,1) (0,4) (0,5) (1,2) (1,6) (2,3) (2,6) (3,4) (4,5) (5,6)
- 另四对严格小于 t：(1,3)=(3,5)≈0.177438t，(1,5)≈0.776954t，(2,4)≈0.587011t。在 ℚ(t) 中：
  - E(1,3) = E(3,5) = −t⁵ − 2t⁴ + (207/20)t³ + (369/20)t² + (13/10)t − 5/2 ≈ 0.0560640
  - E(1,5) = (28/5)t⁵ + (46/5)t⁴ − (1499/25)t³ − (4031/50)t² + (188/25)t + 77/10 ≈ 0.2454890
  - E(2,4) = −(10/7)t⁵ − (15/7)t⁴ + (106/7)t³ + (129/7)t² − (34/7)t − 4/7 ≈ 0.1854741
- K\* = K(ε\*) 半正定（各平方根下的量为正，所以它是实向量的 Gram 矩阵），秩恰为 3。特征值约 0, 0, 0, 1.0156, 1.3052, 1.7834〔浮点〕。
- 误差表在反射 (i,j)↦(6−j,6−i) 下不变。

## 3 局部

记号：N 是 ker K\* 的一组基（6×3），B_m = NᵀK_mN，L(δ) = Σ_m δ_m B_m（ℝ²⁰ → Sym₃）。实现流形在 ε\* 处的切空间是 T = ker L。

〔精确，`local_exact.py`〕
- L 的秩为 6，所以 dim T = 14。构型空间（x₁…x₅，x₆ 在半径 √6 的球面上，除去转动）也是 15+2−3 = 14 维。
- 4 个非活动的 B_m 线性无关。
- 乘子空间 {S ∈ Sym₃ : 对非活动 m，tr(SB_m)=0} 是 2 维。取其中一个 S，使 μ_k = s_k·tr(SB_k) 对 16 个活动对全为正（s_k 是 ε\*_k 的符号），并且 −S ≻ 0。
- 恒等式：对所有 δ ∈ ℝ²⁰，tr(S·L(δ)) = Σ_活动 μ_k s_k δ_k。

〔推导〕一阶增长：
- δ ∈ T 时 L(δ)=0，所以 Σ μ_k s_k δ_k = 0。
- 若所有活动 k 都有 s_kδ_k ≤ 0，则全部为 0，δ 的活动分量为零。于是 Σ_非活动 δ_i B_i = 0，由线性无关得 δ = 0。
- 所以 T 中非零 δ 都有 max_k s_kδ_k > 0。T 的单位球面是紧的，故 max_k s_kδ_k ≥ c‖δ‖，c > 0。
- 在秩 3 处，Gram 映射的微分 Ẏ ↦ ẎYᵀ+YẎᵀ 的核恰是无穷小转动，所以构型的非转动方向一一对应 T 中的方向。
- 结论：（模去转动）严格局部极小，最大误差沿任何非转动方向一阶增长。没有退化，不需要二阶检验。

这只是局部结论。下面的局部引理把它定量化，供全局证明使用。

## 4 全局证明

### 4.1 定理与证明结构

**定理。** 若 ε ∈ [−t,t]²⁰，K(ε) ⪰ 0，秩 ≤ 3，则 ε = ε\*。

推论：不存在最大误差 < t 的三维构型，所以 Λ₇ ≥ t。书中构型给出 Λ₇ ≤ t。故 Λ₇ = t，且最优误差表唯一。

证明分五步：
1. 取 t₁ = 493693/1562500。精确核验 t < t₁，且 t₁ − t ≈ 7.8×10⁻¹⁰。〔精确，`cert_exact.py`〕
2. **切面。** K ⪰ 0 推出 qᵀK(ε)q ≥ 0。取 10 个整数向量 q（`cuts.json`，分量的绝对值 ≤ 1000），每个给出 ε 的一个线性不等式。
3. **截面。** 超平面 φ̃·ε = c̃。φ̃ 是乘子泛函 φ_m = tr(SB_m) 保留五位小数的近似，10⁵φ̃ 是整数向量；`cap.json` 里存的是 10⁵φ̃ 与 10⁵c̃。ε\* 严格在 φ̃·ε > c̃ 一侧。〔精确，`local_lemma.py`〕
4. 多面体 P = [−t₁,t₁]²⁰ ∩ {10 个切面} ∩ {φ̃·ε ≤ c̃}。**证书：L₃(K(ε)) 在 P 上正定。**〔精确，`cert_exact.py`〕
5. 情形 A：φ̃·ε ≤ c̃。则 ε ∈ P（[−t,t]²⁰ ⊂ [−t₁,t₁]²⁰，切面由 K ⪰ 0 保证）。L₃ ≻ 0 表示 K 的三个最小特征值之和 > 0。但 K ⪰ 0 且秩 ≤ 3 时这三个特征值都是 0。矛盾。
   情形 B：φ̃·ε > c̃。由截面引理 (CAP)，‖ε−ε\*‖₁ < X_cap ≈ 0.0861。由局部引理 (LL)，ε = ε\*。∎

### 4.2 切面为什么成立

qᵀK(ε)q ≥ 0 对一切半正定 K 成立，与 q 怎么选无关。展开得 −Σ_m ε_m·qᵀ(2K_m)q ≤ 2qᵀq，是整数系数的线性不等式。〔推导〕
q 的挑法（浮点）：在当前坏顶点处取 K 的负特征向量，取整到分量的绝对值 ≤ 1000。挑错只会让证书通不过，不会让它出错。十个里有一个是多余的，见第 4.9 节。

### 4.3 凸性：为什么只验证顶点

- L₃(K) 是 ∧³ℝ⁶ 上的加法复合：把 e_a∧e_b∧e_c 映到 Ke_a∧e_b∧e_c + e_a∧Ke_b∧e_c + e_a∧e_b∧Ke_c。它对 K 线性，K(ε) 对 ε 仿射，所以 L₃(K(ε)) 对 ε 仿射。〔推导〕
- 特征值：K = UΛUᵀ 时 L₃(K) = (∧³U)·L₃(Λ)·(∧³U)ᵀ，L₃(Λ) 是对角阵，元素为 λ_a+λ_b+λ_c（a<b<c）。所以 L₃(K) ≻ 0 ⇔ 三个最小特征值之和 > 0。〔推导〕
- 程序里的 L₃ 构造另做精确核对：在 Sym₆ 的 21 个基矩阵上等于三阶乘法复合（3×3 子式矩阵）C₃(I+sX) 在 s=0 的导数，两边都对 X 线性，故处处相等。〔精确，`cert_exact.py` 自检 (ii)〕
- 正定矩阵构成凸锥，仿射映射下的原像是凸集。P 有界，是顶点的凸包。所以顶点处正定 ⇒ P 上正定。〔推导〕

### 4.4 正定的精确判定

- ε 有理，乘公分母后 L₃ 是对称整数矩阵。用 FLINT 精确算特征多项式。
- 判据：特征多项式系数严格正负交替 ⇔ 所有特征值 > 0。理由：对称阵的根全是实数。根全正时，x^i 的系数是 (−1)^{n−i}·e_{n−i}(λ)，严格交替。反之，系数严格交替时，把 x = −y（y ≥ 0）代入特征多项式，各项同号且常数项非零，没有非正根。〔推导〕
- 自检：I 判为正定，−I 和 diag(0,1,…,1) 判为非正定。〔精确，`cert_exact.py` 自检 (iii)〕

### 4.5 顶点枚举：坏顶点追踪

“坏顶点”指 L₃ 不正定的顶点，其余的叫好顶点。P₀ 是立方体，P_j = P_{j−1} ∩ H_j，逐个加入 11 个半空间（截面在前，10 个切面在后）。程序只维护一张表：当前多面体的全部坏顶点，每个连同它的紧约束集（取等的约束）。加入一个半空间时，程序对表里的每个坏顶点（包括将被切掉的）枚举它的边，求边与新超平面的交点，精确判定交点的好坏，再更新这张表。

正确性〔推导〕：

- (F1) P_j 的顶点或者是 P_{j−1} 落在 H_j 中的顶点，或者是 P_{j−1} 的一条边与新超平面的交点，且这条边两端严格分居两侧。理由：P_j 的顶点处紧约束的秩为 20。去掉新约束后秩若仍为 20，它就是 P_{j−1} 的顶点。否则秩为 19，这些紧约束确定 P_{j−1} 的一条边（P₀ 有界，边是线段），点在边的相对内部（若在端点上，它就是 P_{j−1} 的顶点）。新约束的法向不在那些法向的张成里（否则总秩不到 20），所以新约束沿边不是常数；它在内部某点取等，两端就严格异号。
- (F2) 两端都好的边上的交点也好（凸性，第 4.3 节）。所以坏的新顶点只可能出现在“至少一端是坏顶点”的边上。
- (F3) **归纳命题：表里恰是 P_j 的全部坏顶点；每个坏顶点恰有 20 个紧约束，它们线性无关，表里记的就是全部紧约束。** 这样的顶点叫单纯顶点。立方体 P₀ 满足。设 P_{j−1} 满足，x 是 P_j 的坏顶点。
  - x 是 P_{j−1} 的旧顶点时，它在表里。程序断言它不在新超平面上，所以紧约束不变。
  - x 是新顶点时，由 (F1)(F2)，它在 P_{j−1} 的一条边 [u,w] 的内部，且 u 是坏顶点。单纯顶点的边恰由逐个放松一个紧约束得到，所以 u 的 20 个紧约束里有 19 个在整条边上取等，被放松的那个只在 u 处取等。
  - 别的约束在这条开边内都严格成立。每个约束的余量沿边是仿射函数，在边上 ≥ 0。被放松的约束在 u 处余量为 0，沿边不恒为 0，所以离开 u 以后为正。u 处不紧的约束在 u 处余量为正，在 w 处 ≥ 0，所以在开边内为正。
  - 于是 x 在 P_{j−1} 的约束里恰有那 19 个取等。新约束沿边不是常数，它的法向不在那 19 个法向的张成里。所以 x 恰有 20 个紧约束，线性无关，而且都记录在表里。
  - 程序枚举 u 的全部 20 条边，用精确比值测试求出另一端，所以 x 一定被找到。反过来，程序放进表里的点在开边内、满足全部约束、有 20 个线性无关的紧约束，又被精确判为坏，所以是 P_j 的坏顶点。
- **边的另一端退化时不必报错。** 比值测试出现并列，说明另一端 w 有多于 20 个紧约束，由归纳命题 w 不是坏顶点。程序只用到 w 的位置，最小比值仍然正确。w 恰在新超平面上时，开边内没有交点；这时 w 若是坏顶点，它在表里，断言会让程序停下来。
- **坏顶点退化时程序会停。** 坏顶点恰在新超平面上、比值为 0、矩阵奇异，程序都会报错停止，不会继续。按本文的次序（截面，q₀，…，q₉）一次也没有出现。〔精确，`cert_exact.py`〕

是否退化与次序有关。先按 q₉,q₈,…,q₀ 的次序加入切面、最后加入截面时，加完 q₃ 以后有坏顶点恰在 q₂ 的超平面上，本文的追踪程序和第二位读者的追踪程序都停止。〔精确，`review/extra.py`、`review/cert.py`〕这时把每个半空间的常数加大一点即可（相对量不到 10⁻¹²）：多面体变大，所以“放宽以后没有坏顶点”仍然推出 L₃ 在原来的多面体上正定〔推导〕。放宽以后，这个次序检查 23851 个交点，没有坏顶点剩下。〔精确，`review/cert.py`〕

算术：顶点、方向、比值全用有理数。同一个交点从边的两端各得一次时，两次记下的都是它的全部紧约束，所以相同；程序用紧约束集去重。〔推导〕

实现的行为测试〔精确，`test_polytrack.py`〕：随机小例子（n=3,4，2–4 个随机切面，好坏由一个 3×3 仿射矩阵族的正定性决定），与暴力枚举（所有 n 元约束组求交、判可行）比对。375 个非退化例子全部一致（共 5917 个顶点，其中 3225 个坏顶点）；25 个退化例子跳过。变异对照：不枚举被切掉的坏顶点的边，有 179/375 个例子出错，说明测试能发现这类错误。

### 4.6 截面引理 (CAP) 与局部引理 (LL)

记 δ = ε − ε\*，X = ‖δ‖₁。取 [M N] 可逆，M 张成 N 的正交补（两组基都做成近似正交的精确基）。分块 A = MᵀKM，F = MᵀKN，C = NᵀKN。因为 K\*N = 0，C = Σ_m δ_m B_m，F = Σ_m δ_m MᵀK_mN。

〔推导〕公共的步骤：
- ε ∈ [−t,t]²⁰ 时，活动对满足 s_mδ_m = −|δ_m|（ε\*_m = s_m t 已在边界上）。所以 tr(SC) = Σ_m δ_m tr(SB_m) = −Σ_活动 μ_m|δ_m|。
- K ⪰ 0 推出 C ⪰ 0。−S ≻ 0，所以 λ_min(−S)·trC ≤ Σ_活动 μ_m|δ_m| ≤ λ_max(−S)·trC。
- 非活动部分：令 G 为 4 个非活动 B_m 的 Frobenius Gram 矩阵，g₀ ≤ λ_min(G)。则 ‖Σ c_iB_i‖_F ≥ √g₀‖c‖₂ ≥ (√g₀/2)‖c‖₁ = κ‖c‖₁。又 ‖C‖_F ≤ trC，所以 κ‖δ_非活动‖₁ ≤ trC + b_max‖δ_活动‖₁，b_max ≥ max‖B_m‖_F。

条件 ε ∈ [−t,t]²⁰ 只用在第一条，而两条引理都要用第一条。〔推导〕

**(LL)**〔推导〕ε ∈ [−t,t]²⁰，K ⪰ 0，秩 ≤ 3，0 < X < ρ_loc 不可能。
- ρ_loc 是下面第四条里的数，ρ_loc < λ₀/γ。‖A−A\*‖ ≤ γX，所以 λ_min(A) ≥ λ₀ − γX > 0。
- [M N]ᵀK[M N] 半正定、秩 ≤ 3，且 A ≻ 0（秩 3）。秩 = 3 + rank(C − FᵀA⁻¹F)，所以 Schur 补为零：C = FᵀA⁻¹F，trC ≤ ‖F‖_F²/λ_min(A) ≤ β²X²/(λ₀−γX)。
- 由公共步骤，X ≤ Γ·trC，Γ = λ_max(−S)/μ_min + 1/κ + b_max·λ_max(−S)/(κμ_min)。
- 合起来 X ≤ Γβ²X²/(λ₀−γX)。X > 0 时得 X ≥ λ₀/(γ+Γβ²) = ρ_loc。

**(CAP)**〔推导〕ε ∈ [−t,t]²⁰，K ⪰ 0，φ̃·ε > c̃ ⇒ X < X_cap。
- 记 gap = φ̃·ε\* − c̃ > 0，e_∞ = max|φ̃_m − φ_m|（非活动对上两者都是 0）。
- φ̃·δ > −gap，而 φ̃·δ ≤ −Σμ_m|δ_m| + e_∞‖δ_活动‖₁，所以 ‖δ_活动‖₁ < gap/(μ_min−e_∞) = ρ_a。
- trC ≤ Σμ_m|δ_m|/λ_min(−S) < (gap + e_∞ρ_a)/λ_min(−S) = V。
- ‖δ_非活动‖₁ ≤ (trC + b_max‖δ_活动‖₁)/κ < (V + b_max ρ_a)/κ。X_cap = ρ_a + (V + b_max ρ_a)/κ。

常数〔精确，`local_lemma.py`；特征值界用“平移后精确正定”证明，范数界用 arb 球的有理上界，最后的不等式用精确有理数比较〕：

下表是程序里实际使用的严格界（都是精确有理数，这里四舍五入显示）。乘子 S 在 `local_lemma.py` 中另选了方向（仍在同一个 2 维乘子空间里，从 7200 个方向中按一个浮点评分挑出），同样精确核验了 μ_k > 0、−S ≻ 0 和恒等式。

| 量 | 严格界（显示值） |
|---|---|
| λ₀，λ_min(A\*) 的下界 | 1.015 |
| β，max‖MᵀK_mN‖_F 的上界 | 0.52946 |
| γ，max‖MᵀK_mM‖_F 的上界 | 0.40400 |
| b_max，max‖B_m‖_F 的上界 | 1.43103 |
| κ 的下界 | 0.35042 |
| μ_min 的下界 | 2.06178 |
| 谱(−S) 所在区间 | [9.85128, 14.45986] |
| ρ_loc | 0.0906367 |
| gap 的上界 | 0.03125 |
| e_∞ 的上界 | 4.70×10⁻⁶ |
| X_cap | 0.0861049，精确比较得 X_cap < ρ_loc |

对照：把截面再加深 0.1（φ 单位），X_cap 变成 0.3616 > ρ_loc，包含关系失败。〔精确，`local_lemma.py`〕

### 4.7 为什么要截面，为什么用 t₁

- ε\* 满足所有切面（K\* ⪰ 0），且 L₃(K\*) 奇异。所以任何包含 ε\* 的多面体上 L₃ 都不可能处处正定。必须挖掉 ε\* 的一个邻域，再用局部引理处理。
- 切面也是必需的：只用立方体时，L₃ 在全部顶点正定只到 τ ≈ 0.27148〔浮点，程序没有归档〕。τ = t₁ 时立方体有 1390 个坏顶点〔精确，`cert_exact.py`〕。
- 立方体 [−t,t]²⁰ 的顶点坐标在 ℚ(t) 里，算起来贵。t₁ 是有理数且只大 7.8×10⁻¹⁰，[−t,t]²⁰ ⊂ [−t₁,t₁]²⁰，于是全部计算都是有理的。局部引理只在 [−t,t]²⁰ 上用。

### 4.8 计算结果

阶段 1：立方体全部 2²⁰ = 1048576 个顶点，按反射分成 525312 个轨道逐个精确判定。坏顶点 1390 个。〔精确，`cert_exact.py`〕

阶段 2：逐个加入半空间〔精确，`cert_exact.py`〕：

| 半空间 | 切掉的坏顶点 | 留下的坏顶点 | 检查的交点 | 新坏顶点 | 当前坏顶点 |
|---|---|---|---|---|---|
| 截面 | 7 | 1383 | 116 | 110 | 1493 |
| q₀ | 1293 | 200 | 3553 | 901 | 1101 |
| q₁ | 751 | 350 | 1161 | 236 | 586 |
| q₂ | 276 | 310 | 422 | 147 | 457 |
| q₃ | 276 | 181 | 412 | 147 | 328 |
| q₄ | 146 | 182 | 229 | 101 | 283 |
| q₅ | 194 | 89 | 210 | 69 | 158 |
| q₆ | 71 | 87 | 90 | 0 | 87 |
| q₇ | 71 | 16 | 58 | 0 | 16 |
| q₈ | 16 | 0 | 20 | 16 | 16 |
| q₉ | 16 | 0 | 48 | 0 | 0 |

共检查 6319 个交点，最后没有坏顶点。按这个次序没有出现退化。

浮点交叉检验（换一种方法）：f（三个最小特征值之和）是凹函数，在 P 上的最小值取在顶点。用逐次线性规划从 3000 个随机顶点出发做局部极小。找到的最小值是 0.00137 > 0，位置在截面上（截面取等），离 ε\* 的 ℓ₁ 距离 0.061。第二位读者换了一种算法：最后才加入截面时，新产生的交点有 32 个，其中最小的 f 也是 0.00137，ℓ₁ 距离 0.0608。〔浮点，程序没有归档〕这与精确证书一致，但不是证明。

### 4.9 余量从哪里来，q₁ 可以去掉

第 4.6 节的表给出 X_cap/ρ_loc ≈ 0.95。这 5% 的余量不是问题本身的紧张，是程序的选择：`local_lemma.py` 把截面的深度取成引理允许值的 0.95 倍。〔精确，`local_lemma.py`〕由 (CAP) 的公式，常数固定时 X_cap 与 gap 成正比，所以按那张表的常数，gap 不超过 0.03289 就有 X_cap < ρ_loc。gap 越小，P 越大，情形 A 要证的就越多。〔推导〕

**q₁ 是多余的。** 去掉 q₁，截面不变，只用九个切面，证书仍然通过：检查 11510 个交点，没有坏顶点剩下。这次用的是放宽的常数（第 4.5 节）；用原来的常数时，加 q₃ 时遇到退化，程序停止。〔精确，`review/cert.py`〕

**一组更宽裕的参数。** 第二位读者取 gap = 0.015，并去掉 q₁：
- X_cap ≤ 0.04131，ρ_loc ≥ 0.09081，余量约 2.2 倍。〔精确，`review/local.py`、`review/extra.py`〕
- 情形 A 用追踪证书：九个切面，放宽的常数，检查 11591 个交点，没有坏顶点剩下。〔精确，`review/extra.py`〕
- 情形 A 用分支定界（第 8.2 节）：495 个小盒全部通过。〔严格浮点，`review/bnb/verify_tree.py`〕

这组参数只有第二位读者一人算过。本文的证明不用它，仍用十个切面和 gap ≈ 0.03125 的截面。

## 5 找更好的构型

〔浮点，程序没有归档〕固定 x₆ = (0,0,√6)，用 SLSQP 解极小极大（松弛变量 s，约束 −s ≤ ε_m ≤ s）。起点族：

| 起点族 | 做法 | 起点数 | 到达 t | 次优值 | 最好构型误差与 ε\* 之差 |
|---|---|---|---|---|---|
| line | 直线 x_i=(i/6)x₆ 加高斯噪声，σ∈[0.05,1.5] | 3000 | 118 | 0.337769 | 1.6×10⁻¹⁵ |
| ball | 半径 2.5 的球内均匀随机点 | 3000 | 141 | 0.337769 | 2.5×10⁻¹⁵ |
| helix | 随机螺线加小噪声 | 3000 | 735 | 0.337769 | 1.6×10⁻¹⁵ |
| sym | 反射对称起点（x_{6−i} 由 x_i 绕过 x₆/2 的垂直轴转 180° 得到） | 3000 | 655 | 0.337769 | 1.6×10⁻¹⁵ |
| incr | 换成增量参数化，‖Σy_k‖²=6 作等式约束 | 1500 | 56 | 0.337769 | 1.6×10⁻¹⁵ |
| pnorm | 先用 L-BFGS 极小化 16-范数光滑替代，再做极小极大 | 1500 | 238 | 0.337769 | 1.1×10⁻¹⁵ |

- 合计 15000 次，1943 次到达 t，没有一次低于 t。最好值比 t 大 1.7×10⁻¹⁶，是浮点舍入。
- 到达 t 的最好构型，误差向量与 ε\* 一致到 10⁻¹⁵，也是唯一性的浮点旁证。
- 少数起点没有收敛（最大误差 > 1 的占 0–0.7%）。

最好值都是 t，次优 0.337769。没有找到最大误差小于 t 的候选。全局证明（第 4 节）说明这样的构型确实不存在。

第二位读者另写了搜索，从 5000 个起点得到同样的最好值和次优值。〔浮点，程序没有归档〕

## 6 对照

- **去掉截面（τ = t₁ > t）**：证书必须失败，因为 ε\* 在多面体里且 L₃(K\*) 奇异。实际结果：10 个切面后剩 2 个坏顶点，离 ε\* 的 ℓ₁ 距离约 0.032、0.033，f（三个最小特征值之和）约 −6.4×10⁻⁴、−6.3×10⁻⁴。〔精确，`cert_exact.py nocap`；距离与 f 为浮点〕
- **τ 略大于 t**：把 x₃ 沿 x 方向移动 h，得到真正的三维构型，最大误差比 t 大 2.7×10⁻⁴（h=10⁻⁴）、2.7×10⁻⁵（h=10⁻⁵）、2.7×10⁻¹⁰（h=10⁻¹⁰，小于 t₁−t）。它们都满足 φ̃·ε > c̃，且 0 < ‖δ‖₁ < ρ_loc。〔精确（arb 球），`controls.py`〕所以局部引理对任何 τ > t 都不成立，不能把 [−t,t]²⁰ 放宽到 [−τ,τ]²⁰：h > 0 足够小时，这个构型的最大误差大于 t 而不超过 τ，‖δ‖₁ 不为 0 而小于 ρ_loc〔推导：(0,3) 的误差是 t + 2eh + h²，其余的量随 h 连续〕。证明在两条引理共同的第一步用到 ε ∈ [−t,t]²⁰，即活动对满足 s_mδ_m = −|δ_m|。
- **只用到“秩 ≤4”的证书**：ℝ⁴ 中的有理构型（x₆ = (1,1,2,0)，‖x₆‖² = 6），20 个误差的最大绝对值为 0.18827198…。它的 K 半正定、秩恰为 4，所以两个最小特征值都是 0。只用到“秩 ≤4”的证书（对 6×6 的 K 用 ∧²，要求两个最小特征值之和为正）会把这个构型也排除，所以 τ ≥ 0.188272 时必然失败，连 Λ₇ > 7/25 都给不出。〔精确，`controls.py`、`review/controls_wit.py`、`r4_witness.json`〕作者与第二位读者各自的数值优化，在 ℝ⁴ 里得到的最好值都是 0.1882701。〔浮点，程序没有归档〕对六个站点的子网格则不同：那里的增量 Gram 矩阵是 5×5 的，秩 ≤3 时已有两个零特征值，所以 ∧² 排除的是秩 ≤3。〔推导〕
- **符号错的乘子**：把 (0,1) 的符号取反，在 7200 个方向中找不到全正的乘子（最好的最小乘子为 −0.2015）。〔浮点，`local_exact.py`〕对 16 个活动对逐个取反并精确判定：14 对取反以后没有全正的乘子；取反 (0,2) 或 (4,6) 以后仍然有。〔精确，`review/signflip.py`〕
- **追踪算法的变异**：见第 4.5 节。〔精确，`test_polytrack.py`〕

## 7 唯一性

由第 4 节的定理：最大误差 ≤ t 的三维构型只有 ε\* 一种误差表。所以：
- 最优平方距离表唯一：‖x_j−x_i‖² = (j−i) + ε\*_ij。
- 它在反射 i↦6−i 下不变〔精确，`local_exact.py`〕。“不计反射”不需要额外说明。
- 增量 Gram 矩阵 K\* 唯一，所以构型在保持原点的正交变换（含镜像）下唯一。这个构型张成 ℝ³，所以只用转动时，它不能变到自己的镜像。把站点次序反过来（i↦6−i，再平移到原点）得到的构型也以 K\* 为增量 Gram 矩阵，它与原构型差一个正交变换。〔推导〕

## 8 独立复核

第二位读者先读了本文的前一稿，再重推第 1、3、4、7 节的推导，并写了自己的程序，在子目录 `review/`。据复核记录，他的证书程序写完并跑通以后，才打开作者的程序。从作者那里取用的只有数据：`cuts.json` 的十个向量、`cap.json` 的截面、`r4_witness.json` 的构型。K_m、正定判据、追踪、ℚ(t) 与区间运算都是他自己写的，只用 Python 的整数和分数，不用 FLINT；第 8.2 节的核验另用 numpy 与 C++。`review/compare_sets.py` 与 `review/extra.py` 为了比较而调用作者的追踪程序，`review/signflip.py` 另外检验作者程序里的两个取整函数。复核没有发现影响定理的错误。

### 8.1 核了什么

| 内容 | 第二位读者的做法与结果 | 证据 |
|---|---|---|
| 推导（第 1、3、4、7 节） | 逐步重推，结论相同。补出 (F3) 里省略的一步，改正几处过宽或不准的说法 | 〔推导〕 |
| K(ε) | 从平方距离表用极化恒等式得到；在 50 组随机有理点集上等于增量的 Gram 矩阵；21 个方向矩阵的秩是 21 | 〔精确，`review/core.py`、`review/test_core.py`〕 |
| 正定判据 | 不建 20×20 矩阵，用 6×6 矩阵的幂和判定 20 个三元和全为正（推导写在程序开头）；与他另写的 20×20 消元判据在 4000 个整数矩阵上一致 | 〔精确，`review/core.py`、`review/test_core.py`〕 |
| 立方体的 2²⁰ 个顶点 | 逐个判定，不用反射减半：坏顶点恰有 1390 个，与作者的那一组逐个相同（比较的命令见第 9.3 节） | 〔精确，`review/scan_cube.py`〕 |
| 情形 A 的追踪证书 | 同样的次序：6319 个交点，没有坏顶点剩下，第 4.8 节表中每一行都相同 | 〔精确，`review/track.py`、`review/cert.py`〕 |
| 两套追踪程序的逐步比较 | 按两种次序（截面在前、截面在后），每加一个半空间以后，坏顶点的集合（紧约束集与坐标）逐个相同 | 〔精确，`review/compare_sets.py`〕 |
| 加入的次序 | 常数放宽后跑 24 次，共 23 种次序，最后都没有坏顶点剩下；同一批半空间由不同次序到达时，坏顶点集合每次都相同（比较 92 次） | 〔精确，`review/orders.py`〕 |
| 追踪程序本身 | 与他自己的暴力枚举在 645 个随机例子（n=3,4,5）上一致；两种故意改错都被发现 | 〔精确，`review/test_track.py`〕 |
| 情形 A 的另一张证书 | 分支定界，完全不用顶点枚举，见第 8.2 节 | 〔推导＋严格浮点，`review/bnb/verify_tree.py`〕 |
| 情形 B 的常数 | 换用真正的标准正交基另算，见第 8.3 节 | 〔精确，`review/local.py`〕 |
| 书中构型 | 在 ℚ(t) 里重算：六次多项式不可约、16 个 ±t、第 2 节的四个多项式与书中的公式、反射不变、K\* 的秩为 3、第 3 节的各个秩与维数 | 〔精确，`review/field.py`、`review/local.py`、`review/local_tables.py`〕 |
| 对照 | 重算 ℝ⁴ 构型与 τ 略大于 t 的三个构型；对 16 个活动对逐个取反（第 6 节） | 〔精确，`review/controls_wit.py`、`review/signflip.py`〕 |

### 8.2 不用顶点枚举的证书

**论证。**〔推导〕记 f(ε) 为 K(ε) 的三个最小特征值之和。它就是 L₃(K(ε)) 的最小特征值，是 ε 的凹函数。把立方体 [−t₁,t₁]²⁰ 逐次二分成小盒。对每个小盒 Q 给出乘子 ν_j ≥ 0，使

f(w) + s(w) > 0，s(w) = Σ_j ν_j(a_j·w − b_j)，

在 Q 的 2²⁰ 个顶点 w 上都成立，其中 a_j·ε ≤ b_j 是截面与十个切面。左边是凹函数加仿射函数，所以在整个 Q 上为正。在 Q∩P 上 s ≤ 0，所以 f > 0。这里不出现 P 的顶点和边，第 4.5 节一句也用不到。

**结果。** `review/bnb/tree_main.json` 给出 216 个小盒，体积之和恰等于立方体（精确分数）。226492416 个顶点全部通过，最小主元 2.1×10⁻⁴。〔严格浮点，`review/bnb/verify_tree.py`、`review/bnb/verify.cpp`〕每个小盒另抽 20 个顶点用精确判据核对，4320 个都为正。〔精确，`review/bnb/verify_tree.py`〕小盒与乘子由搜索得到，搜索程序没有归档；证书对不对，只看核验。`review/bnb/control_tamper.py` 把乘子、切面、容差或小盒的划分改坏，核验程序都拒绝。

**误差账。**〔推导〕程序在每个顶点上对 20×20 矩阵 L₃(K(w)) + (s(w)−10⁻⁸)I 做双精度 LDLᵀ 分解，要求 20 个主元全正。记 u = 2⁻⁵³。
- 顶点坐标的相对误差不超过约 2u。K 的每个元素是一个常数加至多四个坐标的倍数，误差 < 2×10⁻¹⁵。
- 程序断言 s(w) 各项的绝对值之和 < 100。每一项至多经过 22 次舍入，所以 s(w) 的误差 < 4×10⁻¹³。
- 两者合计，矩阵的误差（谱范数）< 10⁻¹²。
- 主元全正时，分解的后向误差不超过约 25u 乘以矩阵的迹。迹 < 130，所以这一项 < 4×10⁻¹³。
- 减去的 10⁻⁸ 比全部误差大几千倍。所以主元全正推出 f(w) + s(w) > 0 对精确值成立。

编译时不用 `-ffast-math`。编译器把一次乘法和一次加法合成一次舍入时，舍入只会更少，这份账仍然成立。这张证书依赖双精度算术与编译器按标准执行；第 4 节的证明不依赖它。

### 8.3 情形 B 的常数

第二位读者的 M、N 是真正的标准正交基（用有理端点的区间包住），S 由 `cap.json` 里的整数向量拟合以后再精确核验。界都向外舍入到所写的位数，末位可能与程序的显示差 1。〔精确，`review/local.py`〕

| 量 | 第二位读者的界 | 第 4.6 节的界 |
|---|---|---|
| λ_min(A\*) | ≥ 1.0156421 | 1.015 |
| β | ≤ 0.5294590 | 0.52946 |
| γ | ≤ 0.4040013 | 0.40400 |
| b_max | ≤ 1.4310284 | 1.43103 |
| κ | ≥ 0.3506003 | 0.35042 |
| μ_min | ≥ 2.0617844 | 2.06178 |
| 谱(−S) | ⊂ [9.8611444, 14.4454155] | [9.85128, 14.45986] |
| e_∞ | ≤ 5.59×10⁻⁶ | 4.70×10⁻⁶ |
| gap | ≤ 0.0312500 | 0.03125 |
| ρ_loc | ≥ 0.0908107 | 0.0906367 |
| X_cap | ≤ 0.0860604 | 0.0861049 |

两组界都给出 X_cap < ρ_loc。

### 8.4 仍只有一人核过的部分

- 第 4.9 节那组更宽裕的参数，只有第二位读者算过。
- 第 8.2 节的分支定界证书由第二位读者一人写成。归档时重跑了核验程序，重推了误差账，没有另写一套实现。
- 第 5 节作者的 15000 次搜索，第二位读者没有重跑，只用自己的 5000 个起点作了对照。
- 书中由 RH 得到重叠展开式的那一步，作者与第二位读者都没有核对〔未核〕。书中紧致性与提升的论证，第二位读者照写法重走过一遍，没有发现问题〔推导〕。

## 9 文件与重放

程序在子目录 `rh-seven-station-sharp-coefficient/`。需要 Python 3、python-flint 和 numpy；第 8.2 节的核验另需 g++（带 OpenMP）与 x86-64 机器。重跑时用的是 Python 3.13、python-flint 0.9.0、numpy 2.5.3、g++ 13.3。

### 9.1 作者的程序与数据

| 文件 | 内容 |
|---|---|
| `qt.py` | ℚ(t) 的精确运算：零由约化多项式判定，符号由 arb 球判定 |
| `seven_data.py` | 整数矩阵 2K_m 与书中构型的精确数据 |
| `l3.py` | L₃ 的构造与正定判据（第 4.3、4.4 节） |
| `polytrack.py` | 坏顶点追踪（第 4.5 节） |
| `cert_exact.py` | 情形 A 的证书（第 4.8 节）；参数 `nocap` 是去掉截面的对照（第 6 节） |
| `local_lemma.py` | 两条引理的常数（第 4.6 节），并写出 `cap.json` |
| `local_exact.py` | 书中构型与局部检验（第 2、3 节），反射不变（第 7 节） |
| `controls.py` | τ 略大于 t 与 ℝ⁴ 两个对照（第 6 节） |
| `test_polytrack.py` | 追踪程序与暴力枚举比对（第 4.5 节） |
| `cuts.json`（361 字节） | 十个切面向量 q₀,…,q₉ |
| `cap.json`（295 字节） | 截面：10⁵φ̃ 与 10⁵c̃ |
| `r4_witness.json`（251 字节） | ℝ⁴ 中的有理构型 |

### 9.2 第二位读者的程序与数据

| 文件（在 `review/` 下） | 内容 |
|---|---|
| `core.py` | K(ε)、两种正定判据 |
| `scan_cube.py` | 立方体 2²⁰ 个顶点逐个判定 |
| `track.py`、`cert.py` | 另写的追踪程序与情形 A 的证书 |
| `compare_sets.py` | 两套追踪程序逐步比较坏顶点集合 |
| `orders.py` | 换加入的次序 |
| `extra.py` | 作者的追踪程序按 q₉,…,q₀ 的次序停止；更宽裕的参数（第 4.9 节） |
| `field.py`、`local.py`、`local_tables.py` | ℚ(t)、有理端点区间、书中构型与两条引理的常数 |
| `controls_wit.py`、`signflip.py` | 重算第 6 节的对照 |
| `test_core.py`、`test_track.py` | 判据与追踪程序的检验 |
| `bnb/verify_tree.py`、`bnb/verify.cpp`、`bnb/build.sh` | 分支定界证书的核验（第 8.2 节） |
| `bnb/control_tamper.py` | 改坏证书的对照 |
| `bnb/tree_main.json`（41774 字节） | 216 个小盒与乘子：十个切面，截面用 `cap.json` |
| `bnb/tree_wide.json`（89877 字节） | 495 个小盒与乘子：不用 q₁，gap = 0.015 |

### 9.3 命令

从仓库根目录运行。用时是归档前重跑时的 CPU 时间，机器是 2.1 GHz 的四核 x86-64，当时负载很高；机器空闲时，单进程程序的实际用时与它相近或更短。

作者的程序：

```
python3 -B experiments/ch39-omega-research/replay/rh-seven-station-sharp-coefficient/local_exact.py      # 不到 1 秒
python3 -B experiments/ch39-omega-research/replay/rh-seven-station-sharp-coefficient/local_lemma.py      # 约 3 秒，重写 cap.json
python3 -B experiments/ch39-omega-research/replay/rh-seven-station-sharp-coefficient/cert_exact.py main  # 约 3.5 分钟
python3 -B experiments/ch39-omega-research/replay/rh-seven-station-sharp-coefficient/cert_exact.py nocap # 约 5 秒
python3 -B experiments/ch39-omega-research/replay/rh-seven-station-sharp-coefficient/controls.py         # 不到 1 秒
python3 -B experiments/ch39-omega-research/replay/rh-seven-station-sharp-coefficient/test_polytrack.py   # 约 4 秒
```

第二位读者的精确程序。`scan_cube.py` 写出的 `bad_cube.json` 供后面几个程序使用，文件名不能改；`local.py` 写出的 `local_values.py` 供 `extra.py` 与 `tree_wide.json` 的核验使用：

```
python3 -B experiments/ch39-omega-research/replay/rh-seven-station-sharp-coefficient/review/test_core.py     # 约 3 秒
python3 -B experiments/ch39-omega-research/replay/rh-seven-station-sharp-coefficient/review/test_track.py    # 约 75 秒
python3 -B experiments/ch39-omega-research/replay/rh-seven-station-sharp-coefficient/review/field.py         # 不到 1 秒
python3 -B experiments/ch39-omega-research/replay/rh-seven-station-sharp-coefficient/review/local.py         # 不到 1 秒
python3 -B experiments/ch39-omega-research/replay/rh-seven-station-sharp-coefficient/review/controls_wit.py  # 不到 1 秒
python3 -B experiments/ch39-omega-research/replay/rh-seven-station-sharp-coefficient/review/signflip.py      # 约 7 秒
python3 -B experiments/ch39-omega-research/replay/rh-seven-station-sharp-coefficient/review/scan_cube.py 493693 1562500 experiments/ch39-omega-research/replay/rh-seven-station-sharp-coefficient/review/bad_cube.json 3  # 约 3.4 分钟，3 个进程
python3 -B experiments/ch39-omega-research/replay/rh-seven-station-sharp-coefficient/review/cert.py experiments/ch39-omega-research/replay/rh-seven-station-sharp-coefficient/review/bad_cube.json book             # 约 4 秒
python3 -B experiments/ch39-omega-research/replay/rh-seven-station-sharp-coefficient/review/cert.py experiments/ch39-omega-research/replay/rh-seven-station-sharp-coefficient/review/bad_cube.json cutsfirst        # 约 3 秒
python3 -B experiments/ch39-omega-research/replay/rh-seven-station-sharp-coefficient/review/cert.py experiments/ch39-omega-research/replay/rh-seven-station-sharp-coefficient/review/bad_cube.json cutsfirst nocap  # 约 3 秒，应剩 2 个
python3 -B experiments/ch39-omega-research/replay/rh-seven-station-sharp-coefficient/review/cert.py experiments/ch39-omega-research/replay/rh-seven-station-sharp-coefficient/review/bad_cube.json rev              # 约 15 秒，应报错停止
python3 -B experiments/ch39-omega-research/replay/rh-seven-station-sharp-coefficient/review/cert.py experiments/ch39-omega-research/replay/rh-seven-station-sharp-coefficient/review/bad_cube.json rev relax        # 约 20 秒
python3 -B experiments/ch39-omega-research/replay/rh-seven-station-sharp-coefficient/review/cert.py experiments/ch39-omega-research/replay/rh-seven-station-sharp-coefficient/review/bad_cube.json cap,c0,c2,c3,c4,c5,c6,c7,c8,c9        # 约 3 秒，应报错停止
python3 -B experiments/ch39-omega-research/replay/rh-seven-station-sharp-coefficient/review/cert.py experiments/ch39-omega-research/replay/rh-seven-station-sharp-coefficient/review/bad_cube.json cap,c0,c2,c3,c4,c5,c6,c7,c8,c9 relax  # 约 8 秒
python3 -B experiments/ch39-omega-research/replay/rh-seven-station-sharp-coefficient/review/compare_sets.py  # 约 20 秒
python3 -B experiments/ch39-omega-research/replay/rh-seven-station-sharp-coefficient/review/extra.py         # 约 40 秒
python3 -B experiments/ch39-omega-research/replay/rh-seven-station-sharp-coefficient/review/orders.py 10     # 约 3.4 分钟
```

分支定界的核验。先编译，再运行；第二个参数是线程数：

```
sh experiments/ch39-omega-research/replay/rh-seven-station-sharp-coefficient/review/bnb/build.sh
python3 -B experiments/ch39-omega-research/replay/rh-seven-station-sharp-coefficient/review/bnb/verify_tree.py experiments/ch39-omega-research/replay/rh-seven-station-sharp-coefficient/review/bnb/tree_main.json 2  # 约 60 秒
python3 -B experiments/ch39-omega-research/replay/rh-seven-station-sharp-coefficient/review/bnb/verify_tree.py experiments/ch39-omega-research/replay/rh-seven-station-sharp-coefficient/review/bnb/tree_wide.json 2  # 约 2.3 分钟
python3 -B experiments/ch39-omega-research/replay/rh-seven-station-sharp-coefficient/review/bnb/control_tamper.py                               # 约 2 秒
```

`build.sh` 的编译命令是 `g++ -O3 -march=native -mprefer-vector-width=512 -fopenmp -shared -fPIC -o verify.so verify.cpp`。

比较作者与第二位读者各自得到的坏顶点表（先运行 `cert_exact.py main` 与 `scan_cube.py`），应输出 `1390 True`：

```
python3 -c 'import json; d="experiments/ch39-omega-research/replay/rh-seven-station-sharp-coefficient/"; a=json.load(open(d+"box_bad_t1.json"))["bad"]; b=json.load(open(d+"review/bad_cube.json"))["bad"]; print(len(a), a==b)'
```

### 9.4 怎样算通过

- 要看 `RESULT` 行，不能只看退出码：结论不成立时，程序可能只改 `RESULT` 行而退出码仍是 0。
- 除下面几条外，退出码 0 且 `RESULT` 行是 `RESULT: as stated` 表示通过。`signflip.py` 在这一行之后还有两行输出。
- `cert.py` 的末行写剩下的坏顶点数，应为 `RESULT: 0 bad vertices remain`；`nocap` 是对照，应为 2。
- `cert.py` 用 `rev` 而不加 `relax`，或去掉 q₁ 而不加 `relax`，应以退出码 1 停止，报 `Degenerate: bad vertex on the new hyperplane`（第 4.5、4.9 节）。
- `control_tamper.py` 没有总的 `RESULT` 行。(a) 是没有改动的一个小盒，顶点全部通过，只因体积不满而显示 FAIL；(b)(c)(d) 应显示 FAIL；(e1)(e2) 应显示 refused。

### 9.5 生成物

重跑会写出下列文件，都可以重新生成，不要提交：`box_bad_t1.json`（`cert_exact.py` 的缓存）、`review/bad_cube.json`、`review/local_bounds.json`、`review/local_values.py`、`review/bnb/verify.so`。`local_lemma.py` 会重写 `cap.json`；重跑时内容逐字节不变。证书检查的是 `cap.json` 里的数，所以换机器后内容若有变化，要按上面的次序重跑 `cert_exact.py main`。

## 10 没有解决与没有核对的部分

- 没有 Lean 形式化。这是计算机辅助的书面证明；若要作为 Lean 结论使用，需要另行形式化。
- 第 4 节的程序依赖 python-flint（FLINT）的有理数、整数矩阵的特征多项式、有理矩阵求逆和 arb 球运算是正确的。第二位读者的证书与常数不用 FLINT，结论相同；FLINT 本身没有核对。
- 第 8.2 节的证书依赖双精度算术与编译器按标准执行。
- 只有一人核过的部分列在第 8.4 节。
- 书中“首项是 Λ₇A_h”那句话还用到 RH 与目标重叠的展开式，见第 1 节；展开式没有核对〔未核〕。
