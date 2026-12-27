# 把类型塔加长：沿可达层记号的理论与零公理 Lean

条件元定理说：若规范句子在两座类型塔的经典理论 $\mathcal T$ 中可证，则不加公理的 Lean 4 中有类型为 `∀ m, Rψ m = true` 的闭项。它的证明见同目录的 [`rh-sentence-zero-axiom-interpretation.md`](rh-sentence-zero-axiom-interpretation.md)，下称**解释说明**。本文把 $\mathcal T$ 的塔加长。层号换成自然数编码的记号；只要不加公理的 Lean 能证明这套记号可达，同样的结论就成立。本文还给出一个以 `Type` 中的小集合为对象的集合论版本。

本文不处理选择公理。同目录的 [`rh-sentence-choice-elimination.md`](rh-sentence-choice-elimination.md) 只对 $\mathcal T$ 消去选择，没有推广到加长的塔。加长的塔上的选择消去另见同目录的 [`rh-sentence-long-tower-choice-elimination.md`](rh-sentence-long-tower-choice-elimination.md)，它用到本文的定义，并以本文的定理 A 为前提得到带选择的推论；本文不依赖它。

写作环境没有 Lean。下文所有 Lean 代码都**未编译**，也没有运行 `#print axioms`。用到的 Lean 内核规则都凭记忆写下，第 12.2 节逐条写明记错时影响哪一步。

证据标注：
- 〔推导〕：步骤全部写出，可以逐行核对。
- 〔推导，概要〕：只有路线和每一步用到的引理。
- 〔程序核对〕：证明项完整写出，由两个小类型检查器先后通过。第一个是 `kernel.py`，与证明出自同一位作者。第二个是 `rc.rs`，由独立复核者另写，读入第一个检查器导出的证明项。定义等式只有 β、δ、ι、函数的 η 和定义的证明无关性，两者都没有公理入口。两者都不是 Lean 内核。它们可信到什么程度，见第 12.3 节。只有第 7 节末关于 $\Phi_{\mathrm{ar}}$ 的一段例外：那里由程序逐行检查的是 $T_{\mathfrak N}$ 中的推导，不是 L0 的证明项。
- 〔精确〕：有限的整数或符号计算，写明程序。
- 〔只凭记忆〕：关于 Lean 内核、核心库或文献的事实，没有核对源码或原文。
- 〔未证〕：没有证明。

程序都在目录 [`rh-sentence-tower-generalization-check/`](rh-sentence-tower-generalization-check/)，下文只写文件名。重跑方法见第 11.5 节。

## 0. 结论

L0 指不加任何公理的 Lean 4：没有 `propext`、`Quot.sound`、`Classical.choice`，也没有自定义公理。

**主定理（定理 A，第 11 节）**〔推导，程序核对〕。设 $\mathfrak N$ 是一个用自然数编码的层记号系统：合法性、次序、类别（底层、后继、极限）和前驱四个函数都是 L0 闭项，并且 L0 证明每个记号对次序可达（`Acc`）。设 $T_{\mathfrak N}$ 是沿 $\mathfrak N$ 的塔的经典理论：层 0 是自然数，后继层是下一层对象的全体集合，极限层是全部较低层的带标签并；公理是概括、外延、对任意公式的归纳，以及沿记号的超限归纳。若 $T_{\mathfrak N}\vdash\Phi$，则 L0 中有类型为 `∀ m, Rψ m = true` 的闭项。

程序核对的是内部形式：公式和推导写成 L0 中的归纳类型，检查器对任意 $\mathfrak N$ 通过了闭项 `Pf (AxT 𝔑 Ar) ⌜Φ⌝ → ∀ m, Rψ m = true`，又对序型为 $\omega$、$\varepsilon_0$、$\varepsilon_{\varepsilon_0}$、$\Gamma_{\varepsilon_0}$ 的四个具体系统各通过一次，不留假设。定理 B 有同样形式的闭项，也同样通过。从带名字的推导过渡到这种代码的一步只有书面证明（引理 5.3）。

```
 T_𝔑 ⊢ Φ（带名字的推导）              记号系统 𝔑：ix lt kd pd，满足 (N0)–(N3)
      │                                     │
      │ 引理 5.3：换成代码                   │ (N1) 可达：沿记号递归出各层（第 3 节）
      │ 〔书面证明〕                         │ 〔程序核对〕
      ▼                                     ▼
 Pf (AxT 𝔑 Ar) ⌜Φ⌝  ── 定理 S：逻辑与公理可靠（第 5、6 节）── 论域 D、等词、属于（第 4 节）
                            │ 〔程序核对〕
                            ▼
                    Φ 的译式在 L0 中有证明
                            │ 可表示性（第 7 节）〔程序核对〕
                            ▼
                    ∀ m, Rψ m = true
```

对哪些长度成立：

| 范围 | 结论 | 证据 |
| --- | --- | --- |
| $2\le\alpha\le\varepsilon_0$，含 $\omega\cdot n$、$\omega^2$、$\omega^\omega$、$\varepsilon_0$ | 成立 | 〔推导，程序核对〕，记号系统见第 2 节 |
| $\Gamma_0$、$\Gamma_{\varepsilon_0}$、$\Gamma_{\Gamma_{\varepsilon_0}}$ 等等及其以下 | 成立 | 〔推导，程序核对〕，第 2.7 节 |
| 任何 L0 能证明可达的层记号系统 | 成立 | 〔推导，程序核对〕，对任意 $\mathfrak N$ 一次证明 |
| 只知道“确实是良序”的记号 | 可以失败，序型 $\omega$ 就有反例 | 〔推导〕，命题 11.2 |
| 以 `Type` 中的小集合为对象、论域在 `Type 1` | 解释 Zermelo 集合论加 $\in$-归纳、对显式项的替换与递归（定理 B） | 〔推导，程序核对〕，第 9.2 节 |
| 替换公理模式、收集模式 | 本方法得不到 | 〔推导，概要〕，第 9.3 节；L0 是否完全不能证明，未知 |

前两行的长度指第 2 节写出的那些具体系统。它们还满足相容条件 (N4)（第 1.1 节）：有紧邻前元的记号才算后继，其余非零记号算极限。所以它们的塔就是通常说的长为 $\alpha$ 的塔。定理 A 本身不要求 (N4)；只有按长度说话时才要加上它。

**几个要点。**

1. **$\varepsilon_0$ 不是界限。** 长度只受一件事限制：L0 能不能证明记号可达。其余证明对一切记号系统一次写完。
2. **宇宙不升高。** 沿任何长度的记号，每一层和整个论域都在 `Type` 中。`Type 1` 只出现在递归的动机里（第 3.2 节）。
3. **关键的新办法。** 把一层的类型、对象谓词、等词和等词的四条性质捆成一个结构 `SEL : Type 1`，对“幂”与“可数和”封闭。沿记号递归得到的就是带性质的层，论域本身是最后一次求和。所以等词的性质不必按层重证。`Acc.rec` 的展开只在证明一条方程 `lay_eq` 时用一步，以后各层只通过这条命题等式使用。
4. **不用可判定记号会坏在哪里。** 用树序数 `lim (f : Nat → O)` 作指标时，断掉的是等词与属于的**稳定性**的证明，因为指标相等不再可判定，通常的证明没有 `funext` 就走不通；自环搬运和层的唯一性都不坏。换成集合体关系加明写的来回搬运可以修好（第 9.1 节）。
5. **替换为什么得不到。** 收集模式的译式要求从一族 `¬¬∃` 得到一个小类型和一个取见证的函数。缺的是从 `Prop` 到 `Type` 的取出、双重否定移位、见证的秩的界三样东西。能给出显式界的收集都成立。

相对解释说明，沿用的是逻辑部分（引理 A–D、定理 S）、自然数部分和可表示性；重写的是层的构造、属于、标签和极限层公理。逻辑部分另外写成了 L0 内部的形式，由此还得到：对每个 $\mathfrak N$，L0 证明 $T_{\mathfrak N}$ 相容（第 5.2 节）。逐条对照见第 8 节，证据分布见第 11.4 节，没有做的部分见第 12 节。

## 1. 理论 $T_{\mathfrak N}$

### 1.1 层记号系统

**定义（层记号系统）。** 四个 L0 闭项
```lean
ix : Nat → Bool          -- 这个数是不是合法的层记号
lt : Nat → Nat → Bool    -- 层记号的序
kd : Nat → Nat           -- 类别：0 底层，1 后继层，2 极限层
pd : Nat → Nat           -- 后继记号的前驱
```
组成一个**层记号系统** $\mathfrak N$，如果 L0 有下列命题的闭证明：

- (N0) `ix 0 = true`，`kd 0 = 0`；
- (N1) `∀ p, Acc (fun q p => lt q p = true) p`；
- (N2) `∀ p, ix p = true → kd p = 1 → lt (pd p) p = true`；
- (N3) `ix 1 = true`，`kd 1 = 1`，`pd 1 = 0`。

(N3) 只为写 $\Phi$ 用：层 1 的记号约定为数 1。(N1) 是可达性，即 $\prec$ 的良基性在 L0 中的强形式。主定理不要求 $\prec$ 是线序。它是线序时，用 $|\mathfrak N|$ 表示 $\prec$ 在合法记号上的序型。类别不是 0、1、2 的合法记号对应空层。

**按长度说话要多一个条件。** 合法记号 $p$ 的**紧邻前元**指合法的 $q\prec p$，并且没有合法的 $r$ 使 $q\prec r\prec p$。

- (N4)（类别与次序相容）对每个合法的 $p$：`kd p = 1` 当且仅当 $p$ 有紧邻前元，这时 `pd p` 就是它的紧邻前元；`kd p = 2` 当且仅当 $p$ 既不是最小元，也没有紧邻前元。

(N0)–(N3) 推不出 (N4)。取系统 $\mathfrak S$：`ix ≡ true`，`lt` 是自然数的 `<`，`kd 0 = 0`，`kd 1 = 1`，`kd (n+2) = 2`，`pd ≡ 0`。它满足 (N0)–(N3)，长度是 $\omega$，但只有层 1 是幂集层，其余都是带标签并。它的对象是有限次标签套在一个自然数或一个自然数集合上。把这样的对象写成“标签列与底数的编码，一个集合”这样的一对，$T_{\mathfrak S}$（$\mathrm{Ar}$ 取第 1.2 节的标准取法）就在二阶算术中得到解释：概括只用在层 1，归纳是二阶算术的归纳〔推导〕。而自然的 $\omega$ 系统（`kd (n+1) = 1`、`pd (n+1) = n`）每一步都取幂集。两个系统一样长，两座塔完全不同。

$\prec$ 是线序并且 (N4) 成立时，由 `kd 0 = 0`，0 没有紧邻前元，所以必是最小元（否则 `kd 0 = 2`）；其余合法记号的类别和前驱都由次序决定。所以标准模型里的塔只由 $|\mathfrak N|$ 决定，就是通常说的长为 $|\mathfrak N|$ 的塔。本文写 $T_\alpha$ 时，指某个满足这两条并且 $|\mathfrak N|=\alpha$ 的 $T_{\mathfrak N}$，记号系统由上下文给定。理论 $T_{\mathfrak N}$ 能证明什么还与记号的写法有关（命题 11.2），所以记号总要指明。

(N4) 只在按长度说 $T_\alpha$ 时和第 10 节使用。定理 A、定理 B 都不需要它。第 2 节的系统都满足它，证明写在那里。

**截段。** 若 $p_0$ 是合法记号，$1\prec p_0$，则 `ix' p := band (ix p) (lt p p₀)`、`lt' q p := band (lt q p) (lt p p₀)`、同样的 `kd`、`pd` 仍是层记号系统，条件是 $0\prec p_0$〔推导，程序核对：`trunc.py`〕。(N0)(N3) 由 $0,1\prec p_0$。(N1) 由子关系的可达性得到：`Acc r p` 且 `r' ⊆ r` 推出 `Acc r' p`（对 `Acc` 归纳）。(N2)：`ix' p = true` 已含 `lt p p₀ = true`，所以 `lt' (pd p) p = lt (pd p) p = true`。$\prec$ 传递时，$q\prec p\prec p_0$ 推出 $q$ 也在截段中，所以在标准模型里，截段的每一层与原来的同一层相同。（在 L0 中，两个记号系统各自递归出的极限层只是逐点相同；要说它们是同一个 `SEL` 需要 `funext`。定理对截段单独使用，不需要这一点。）

$\prec$ 传递时截段也保持 (N4)〔推导〕：设 $p\prec p_0$ 合法。若 $q\prec p$ 或 $q\prec r\prec p$，则 $q$、$r$ 都 $\prec p_0$，仍在截段中。所以 $p$ 是不是最小元、有没有紧邻前元、前元是哪一个，在截段里与原来相同；`kd`、`pd` 没有改。所以只要对一个大的 $\alpha$ 给出记号系统，一切更小的 $\alpha\ge2$ 都同时得到。

### 1.2 语言

单类一阶语言，带等词。逻辑与演算就是解释说明第 1.2 节的希尔伯特演算（经典一阶逻辑，(E2) 对任意公式）。非逻辑符号：

- 二元关系 $\in$、$\mathrm{Lv}$。$\mathrm{Lv}(x,k)$ 读作“$x$ 在记号为 $k$ 的层”。
- 常元 $0$，一元 $S$，二元 $+$、$\cdot$、$\iota$。$\iota(l,x)$ 是“$x$ 在极限层 $l$ 中的标签”。
- 设 $\mathcal F$ 是一族 L0 闭项 `f : Nat → … → Nat`，至少包含 `ix`、`lt`（布尔值改写成 $0,1$）、`kd`、`pd`。对每个 $f\in\mathcal F$ 有一个函数符号 $\hat f$。

缩写：
- $\mathrm{Nat}(x):\equiv\mathrm{Lv}(x,0)$，$\forall^{\mathrm n}x\,A:\equiv\forall x\,(\mathrm{Nat}(x)\to A)$，$\exists^{\mathrm n}x\,A:\equiv\exists x\,(\mathrm{Nat}(x)\wedge A)$；
- $1:\equiv S0$，$2:\equiv SS0$。它们是缩写，不是另外的常元；第 5.2 节的代码也这样写；
- $\mathrm{Ix}(k):\equiv\hat{\mathrm{ix}}(k)=1$，$q\prec p:\equiv\hat{\mathrm{lt}}(q,p)=1$；
- $\mathrm{Suc}(k):\equiv\mathrm{Ix}(k)\wedge\hat{\mathrm{kd}}(k)=1$，$\mathrm{Lim}(k):\equiv\mathrm{Ix}(k)\wedge\hat{\mathrm{kd}}(k)=2$，$k^-:\equiv\hat{\mathrm{pd}}(k)$。

**算术部分 $\mathrm{Ar}$。** 记 $\mathcal L_{\mathrm{ar}}$ 为只用 $0,S,+,\cdot,\hat f,=$、量词全部相对化到 $\mathrm{Nat}$ 的公式。$\mathrm{Ar}$ 是任意一组 $\mathcal L_{\mathrm{ar}}$ 句子，唯一的要求是每条的译式（第 5 节）在 L0 中可证。标准取法：$\mathcal F$ 取全部原始递归函数的定义式，$\mathrm{Ar}$ 取它们的递归方程，再加上关于 $\mathfrak N$ 的初等事实（(N0)、(N2)、(N3)；对第 2 节的系统，还有线序、(N4)、0 是唯一类别为 0 的合法记号等）。递归方程的译式由 `rfl` 成立。对第 2 节的系统，这些初等事实都能用 (T7) 从递归方程推出，单独列出只为方便〔推导，概要〕。原始递归函数可以在 $T$ 中用层 1 的概括定义出来，所以在标准取法下添加 $\hat f$ 是定义性扩张〔推导，概要〕。

### 1.3 非逻辑公理

各条取全称闭包。

- (T0) $\mathrm{Lv}(x,k)\to\mathrm{Nat}(k)\wedge\mathrm{Ix}(k)$。
- (T1a) $\exists^{\mathrm n}k\,\mathrm{Lv}(x,k)$。(T1b) $\mathrm{Lv}(x,k)\wedge\mathrm{Lv}(x,k')\to k=k'$。
- (T2a–c) 同解释说明第 1.3 节；另对每个 $\hat f$：$\mathrm{Nat}(\bar n)\to\mathrm{Nat}(\hat f(\bar n))$。
- (Ar) $\mathrm{Ar}$ 的全部句子。
- (T3) $x\in X\to\exists^{\mathrm n}k\,\big(\mathrm{Suc}(k)\wedge\mathrm{Lv}(X,k)\wedge\mathrm{Lv}(x,k^-)\big)$。
- (T4a) $\mathrm{Lim}(l)\wedge\mathrm{Nat}(l)\wedge\mathrm{Lv}(x,k)\wedge k\prec l\to\mathrm{Lv}(\iota(l,x),l)$。
- (T4b) $\mathrm{Lim}(l)\wedge\mathrm{Lv}(y,l)\to\exists^{\mathrm n}k\,\exists x\,(k\prec l\wedge\mathrm{Lv}(x,k)\wedge y=\iota(l,x))$。
- (T4c) $\mathrm{Lim}(l)\wedge\mathrm{Nat}(l)\wedge\mathrm{Lv}(x,k)\wedge k\prec l\wedge\mathrm{Lv}(x',k')\wedge k'\prec l\wedge\iota(l,x)=\iota(l,x')\to x=x'$。
- (T5) 对每个公式 $\varphi$，$X$ 不在 $\varphi$ 中自由出现：
  $$\forall^{\mathrm n}l\,\forall\bar p\,\Big(\mathrm{Suc}(l)\to\exists X\,\big(\mathrm{Lv}(X,l)\wedge\forall x\,(x\in X\leftrightarrow\mathrm{Lv}(x,l^-)\wedge\varphi)\big)\Big).$$
  $\varphi$ 可以含任意参数、对全部对象的量词、自由变元 $l$。
- (T6) $\mathrm{Suc}(l)\wedge\mathrm{Lv}(X,l)\wedge\mathrm{Lv}(Y,l)\wedge\forall x\,(x\in X\leftrightarrow x\in Y)\to X=Y$。
- (T7) 对每个公式 $\varphi$：$\varphi(0)\wedge\forall^{\mathrm n}n\,(\varphi(n)\to\varphi(Sn))\to\forall^{\mathrm n}n\,\varphi(n)$。
- (T8) 对每个公式 $\varphi$：$\forall^{\mathrm n}p\,\big(\forall^{\mathrm n}q\,(q\prec p\to\varphi(q))\to\varphi(p)\big)\to\forall^{\mathrm n}p\,\varphi(p)$。

读法：层 0 是自然数；后继层 $l$ 的对象是层 $l^-$ 对象的全体集合；极限层 $l$ 是一切 $k\prec l$ 的层的带标签不交并。没有选择公理。解释说明第 1.4 节指出的两处必要限制（(T5) 的 $X$ 不自由出现，(T7) 相对化到自然数）在这里照样需要。

### 1.4 极限层的两种写法

| | （全）取全部较低层 | （列）只取一条基本列 |
| --- | --- | --- |
| 层 $\lambda$ 的对象 | $\iota(\lambda,x)$，$x$ 在某层 $k\prec\lambda$ | $\iota(\lambda,n,x)$，$n$ 是自然数，$x$ 在层 $\lambda[n]$ |
| 要额外给出的数据 | 没有 | 基本列 $(\lambda,n)\mapsto\lambda[n]$ |
| 较低层对象怎样进入 $\lambda$ | 一次加标签 | 不在基本列上的层要先经单元素集或中间的标签绕进某个 $\lambda[n]$ |
| L0 中的递归 | 沿 $\prec$ 的全值递归，用 `Acc.rec` 到 `Type 1` | $\varepsilon_0$ 以下可以对记号作纯结构递归（第 3.6 节），不用 `Acc` |
| 极限层的等词 | 就是论域等词 `eqv` 限制到较低层 | 先比 $n$ 再比 $E$ |
| 适用范围 | 一切满足 (N0)–(N3) 的系统 | 还要给出基本列，并对每种记号单独设计结构递归 |

**本文采用（全）。** 理由有三条。第一，理论只依赖 $(\mathrm{ix},\prec,\mathrm{kd},\mathrm{pd})$，不依赖基本列的选择。第二，在 L0 中极限层就是“论域限制到 $\prec\lambda$ 的部分”，(T4a–c) 的证明与引理 L9 都归结为一条引理（第 3.5 节 J1–J3）。第三，证明对一切可证可达的记号一次完成，不必逐个 $\alpha$ 重做。

$\lambda=\omega$、$\lambda[n]=n$ 时两种写法相同，所以对 $\alpha=\omega\cdot2$ 它们都给出解释说明中的极限层。一般情形下两者的标准模型都在 $V_{\omega+\alpha}$ 里（第 10 节）。主定理对（全）是〔推导，程序核对〕；对（列）只有〔推导，概要〕（第 3.6 节末）。两种理论之间的互相解释本文没有逐条证明〔未证〕，也没有用到。

### 1.5 要不要加沿记号的超限归纳

**加，写成 (T8)。** 理由：
1. **在 L0 一侧不花代价。** (T8) 的译式就是 (N1) 的 `Acc.rec` 到 `Prop`（第 6.8 节），对任意公式成立，不用引理 A、B。
2. **对 $\varepsilon_0$，(T8) 是多余的。** 见下面的命题 1.5 与推论。加它不会改变 $T_{\varepsilon_0}$ 的定理。第 2.6、2.7 节的记号同样如此〔推导，概要〕：那里的可达性证明也只对 $\mathrm{Acc}$ 和自然数归纳，没有对谓词作量词。
3. **对 L0 能证可达、而 $T$ 自己证不出良序的记号，(T8) 使理论变强。** 前提越强，定理越有用，所以应当加。

**命题 1.5**〔推导〕。记 $T^-_{\mathfrak N}$ 为去掉 (T8) 的理论，$\mathrm{Prog}(X):\equiv\forall^{\mathrm n}p\,(\forall^{\mathrm n}q\,(q\prec p\to q\in X)\to p\in X)$，
$$\mathrm{WO}:\equiv\forall X\,\big(\mathrm{Lv}(X,1)\wedge\mathrm{Prog}(X)\to\forall^{\mathrm n}p\,p\in X\big).$$
若 $T^-_{\mathfrak N}\vdash\mathrm{WO}$，则 $T^-_{\mathfrak N}$ 证明 (T8) 的每个实例。

证明。给定 $\varphi$（参数固定）。在 (T5) 中取 $l:=1$。由 (N3) 的译式（放在 $\mathrm{Ar}$ 中），$\mathrm{Suc}(1)$，$1^-=0$，得到层 1 的集合 $X$，使 $x\in X\leftrightarrow\mathrm{Nat}(x)\wedge\varphi(x)$。$\varphi$ 含任意高层的量词也可以，因为 (T5) 是非直谓的。(T8) 的前件就是 $\mathrm{Prog}(X)$，由 $\mathrm{WO}$ 得 $\forall^{\mathrm n}p\,p\in X$，即 $\forall^{\mathrm n}p\,\varphi(p)$。∎

**推论**〔推导〕。对第 2 节的 $\varepsilon_0$ 记号，$T^-_{\mathfrak N}\vdash\mathrm{WO}$，所以 (T8) 多余。把第 2.3 节的可达性证明搬进 $T^-_{\mathfrak N}$：$\mathrm{Acc}(p)$ 定义为 $\forall X\,(\mathrm{Lv}(X,1)\wedge\mathrm{Prog}(X)\to p\in X)$。那份证明用到 $\mathrm{Acc}$ 的三件事：
- *前驱都可达则自己可达。* 若一切 $q\prec p$ 都有 $\mathrm{Acc}(q)$，而 $X$ 满足 $\mathrm{Prog}(X)$，则一切 $q\prec p$ 在 $X$ 中，所以 $p\in X$。
- *对前驱封闭。* 由 (T5) 取层 1 集合 $X=\{p:\forall^{\mathrm n}q\,(q\prec p\to\mathrm{Acc}(q))\}$。由上一条，$\mathrm{Prog}(X)$ 成立，所以 $\mathrm{Acc}(p)$ 推出 $p\in X$。
- *对 $\mathrm{Acc}$ 归纳，公式任意。* 对公式 $\varphi$，由 (T5) 取 $X=\{p:\mathrm{Acc}(p)\to\varphi(p)\}$，归纳步骤和上一条给出 $\mathrm{Prog}(X)$。

其余是对记号（即自然数）的归纳 (T7) 和 $\mathrm{Ar}$ 中的初等事实。

### 1.6 与原来的 $\mathcal T$ 的关系

取第 2 节的 $\varepsilon_0$ 记号截到 $\omega\cdot2$，$\mathrm{Ar}$ 含有限序数与 $\omega+k$ 的编码函数 $\hat n(k)$、$\hat w(k)$ 的递归方程和初等事实（$\hat n(0)=0$，$\hat n(1)=1$，$\hat n$、$\hat w$ 单射，$\mathrm{Suc}(\hat n(Sk))$、$\hat n(Sk)^-=\hat n(k)$，$\hat w(0)$ 是极限记号且 $k'\prec\hat w(0)\leftrightarrow\exists^{\mathrm n}k\,k'=\hat n(k)$，等等）。翻译
$$\mathrm{Lv}_0(x,k)\mapsto\mathrm{Nat}(k)\wedge\mathrm{Lv}(x,\hat n(k)),\quad\mathrm{Lv}_1(x,k)\mapsto\mathrm{Nat}(k)\wedge\mathrm{Lv}(x,\hat w(k)),\quad\iota(k,x)\mapsto\iota(\hat w(0),x)$$
把 $\mathcal T$ 的每条公理变成 $T_{\omega\cdot2}$ 的定理〔推导〕：(T1a) 用“每个 $\prec\omega\cdot2$ 的记号是某个 $\hat n(k)$ 或 $\hat w(k)$”；(T4c) 的 $k=k'$ 用 (T1b) 与 $\hat n$ 单射；(T5$_i$) 用 $\mathrm{Suc}(\hat n(Sk))$ 与 $\mathrm{Suc}(\hat w(Sk))$；其余逐条对应。$\Phi$ 的译式就是把 $\mathrm{Lv}_0(X,1)$ 换成 $\mathrm{Lv}(X,\hat n(1))=\mathrm{Lv}(X,1)$。所以 $\mathcal T\vdash\Phi$ 推出 $T_{\omega\cdot2}\vdash\Phi$，本文的主定理包含解释说明的定理 M2。

## 2. 记号系统及其可达性

第 2.1–2.5 节在 L0 中给出一个序型 $\varepsilon_0$ 的层记号系统，并完整证明 (N0)–(N3)。$\omega\cdot n$、$\omega^2$、$\omega^\omega$ 是它的截段（第 1.1 节）。第 2.6、2.7 节给出两个可以反复使用的构造，把序型 $\beta$ 的记号变成 $\varepsilon_\beta$ 与 $\Gamma_\beta$ 的记号。每个系统还单独说明它满足相容条件 (N4)；(N4) 没有写成 L0 中的证明项。

**长度为 $\omega$ 的最自然的系统。** `ix ≡ true`，`lt` 是自然数的 `<`，`kd 0 = 0`，`kd (n+1) = 1`，`pd (n+1) = n`。(N0)(N3) 是计算，(N2) 是 $n<n+1$，(N1) 就是下文的 (C4)〔推导，程序核对：`omega.py`〕，(N4) 显然。第 3.3 节用它说明层方程为什么要对变元陈述。

### 2.1 记号、比较、范式

```lean
-- 未编译。全部是结构递归或对归纳类型的分情形。
inductive C : Type | o : C | w : C → Nat → C → C      -- w e n r 表示 ω^e·(n+1) + r
inductive Cp : Type | lt | eq | gt
def thn : Cp → Cp → Cp | Cp.eq, y => y | Cp.lt, _ => Cp.lt | Cp.gt, _ => Cp.gt
def cmpN : Nat → Nat → Cp
  | 0, 0 => Cp.eq | 0, Nat.succ _ => Cp.lt | Nat.succ _, 0 => Cp.gt | Nat.succ a, Nat.succ b => cmpN a b
def cmp : C → C → Cp                                   -- 对第一个参数结构递归
  | C.o, C.o => Cp.eq | C.o, C.w _ _ _ => Cp.lt | C.w _ _ _, C.o => Cp.gt
  | C.w e n r, C.w e' n' r' => thn (cmp e e') (thn (cmpN n n') (cmp r r'))
def isLt : Cp → Bool | Cp.lt => true | _ => false
def hd : C → C → Bool | C.o, _ => true | C.w e' _ _, e => isLt (cmp e' e)   -- r 的首指数 ≺ e
def nf : C → Bool | C.o => true | C.w e _ r => band (nf e) (band (nf r) (hd r e))
def R (a b : C) : Prop := nf a = true ∧ nf b = true ∧ cmp a b = Cp.lt
```

### 2.2 四条引理

都对归纳类型作归纳，只用 `cases`、`congrArg` 和 `Cp`、`Bool` 的构造子互异（用到 `Prop` 的判别函数证明，同 L1）。

- **(C1)** `cmpN a b = eq → a = b`；`cmpN a a = eq`；`cmpN a (succ a) = lt`；以及

  (tl) `cmpN m n = lt → cmpN n (succ N) = lt → cmpN m N = lt`。

  〔推导，程序核对〕前三条对 `a` 归纳、对 `b` 分情形。(tl) 对 `m` 归纳，对 `n`、`N` 分情形。`n = 0` 时第一个前提矛盾。`n = succ n'`、`N = 0` 时第二个前提是 `cmpN n' 0 = lt`，矛盾。`n = succ n'`、`N = succ N'` 时，若 `m = 0`，结论按定义成立；若 `m = succ m'`，三个比较各去掉一个 `succ`，就是归纳假设。
- **(C2)** `cmp a b = eq → a = b`；`cmp a a = eq`。〔推导，程序核对〕对 `a` 归纳、对 `b` 分情形。`w`–`w` 情形：`thn x y = eq` 推出 `x = eq` 且 `y = eq`（对 `x` 分情形），用两次，再由归纳假设和 (C1) 得 `e = e'`、`n = n'`、`r = r'`。
- **(C3)** `C` 的相等可判定：`∀ a b : C, a = b ∨ ¬ a = b`。〔推导，程序核对〕由 (C2)，对 `cmp a b` 的三个值分情形：值为 `eq` 时相等；值为 `lt` 或 `gt` 时，若 `a = b` 则 `cmp a a = eq` 与之矛盾。
- **(C4)** `∀ n : Nat, Acc (fun a b => cmpN a b = lt) n`。〔推导，程序核对〕先对 `b` 归纳，证明 `∀ n, cmpN n b = lt → Acc _ n`。`b = 0` 时前提不成立。`b = succ b'` 时用 `Acc.intro`：任取 `m` 满足 `cmpN m n = lt`，由 (tl) 得 `cmpN m b' = lt`，用归纳假设。最后取 `b := succ n`，用 `cmpN n (succ n) = lt`。

### 2.3 可达性

**定理 2.3**〔推导，程序核对〕。L0 证明 `∀ a : C, Acc R a`。

证明。

*第 0 步。* `R y a` 蕴含 `nf a = true`。所以 `nf a = false` 的 `a` 没有前驱，`Acc.intro a (fun y h => 矛盾)`。以下只看范式。

*第 1 步，`Acc R o`。* `R y o` 要求 `cmp y o = lt`；`y = o` 时值是 `eq`，`y = w …` 时值是 `gt`，都矛盾。

*第 2 步，引理 A1：* 若 `Acc R e` 且 `nf e = true`，则对一切 `n r`，`nf (w e n r) = true → Acc R (w e n r)`。

对 `Acc R e` 归纳。归纳假设 (IHe)：对每个 `e'` 满足 `R e' e` 且 `nf e' = true`，对一切 `n r`，`nf (w e' n r) = true → Acc R (w e' n r)`。

再对 `n` 的可达性 (C4) 归纳。归纳假设 (IHn)：对每个满足 `cmpN n₁ n = lt` 的 `n₁`，对一切 `r`，`nf (w e n₁ r) = true → Acc R (w e n₁ r)`。取 `r` 使 `nf (w e n r) = true`。于是 `nf r = true`，`hd r e = true`。

- *先证 `Acc R r`。* `r = o` 时是第 1 步。`r = w e' n' r'` 时，`hd r e = true` 给出 `cmp e' e = lt`，`nf r = true` 给出 `nf e' = true`，所以 `R e' e`，由 (IHe) 得 `Acc R r`。
- *再对 `Acc R r` 归纳，证明 `nf (w e n r) = true → Acc R (w e n r)`。* 归纳假设 (IHr)：`R s r` 且 `nf (w e n s) = true` 时 `Acc R (w e n s)`。由 `Acc.intro`，任取 `y` 满足 `R y (w e n r)`。
  - `y = o`：第 1 步。
  - `y = w e₁ n₁ r₁`：`nf y = true`，且 `thn (cmp e₁ e) (thn (cmpN n₁ n) (cmp r₁ r)) = lt`。对 `cmp e₁ e` 分情形。
    - `lt`：`R e₁ e`（`nf e₁` 来自 `nf y`），由 (IHe) 得 `Acc R y`。
    - `gt`：`thn` 的值是 `gt`，矛盾。
    - `eq`：由 (C2)，`e₁ = e`，代换。剩下 `thn (cmpN n₁ n) (cmp r₁ r) = lt`。对 `cmpN n₁ n` 分情形。`lt`：由 (IHn) 得 `Acc R y`。`gt`：矛盾。`eq`：由 (C1) `n₁ = n`，代换，剩下 `cmp r₁ r = lt`；`nf r₁` 来自 `nf y`，所以 `R r₁ r`，由 (IHr) 得 `Acc R y`。

*第 3 步。* 对 `a` 作结构归纳，证明 `nf a = true → Acc R a`。`a = o` 是第 1 步。`a = w e n r` 时 `nf e = true`，由归纳假设 `Acc R e`，由 A1 得 `Acc R a`。∎

证明用到的构造：`Acc.intro`、`Acc.rec` 到 `Prop`、`C.rec` 到 `Prop`、`Nat.rec` 到 `Prop`、分情形。没有公理。归纳命题里只有对 `C`、`Nat` 的量词，没有对谓词作量词。

### 2.4 类别与前驱

```lean
-- 未编译
def kdC : C → Nat                        -- 看最后一项
  | C.o => 0
  | C.w C.o _ C.o => 1 | C.w (C.w _ _ _) _ C.o => 2 | C.w _ _ (C.w e n r) => kdC (C.w e n r)
def pdC : C → C
  | C.o => C.o
  | C.w C.o 0 C.o => C.o | C.w C.o (Nat.succ m) C.o => C.w C.o m C.o
  | C.w (C.w _ _ _) _ C.o => C.o         -- 垃圾值，类别不是 1
  | C.w e n (C.w e' n' r') => C.w e n (pdC (C.w e' n' r'))
```

**引理 2.4**〔推导，程序核对〕。若 `nf a = true` 且 `kdC a = 1`，则 `R (pdC a) a`。

证明。对 `a` 作结构归纳，同时证明附加结论：`pdC a = o`，或者 `pdC a` 与 `a` 的首指数相同。
- `a = o`：`kdC a = 0`，矛盾。
- `a = w e n o`：由 `kdC a = 1` 得 `e = o`。`n = 0` 时 `pdC a = o`，`cmp o a = lt`。`n = succ m` 时 `pdC a = w o m o`，它是范式，比较值是 `thn eq (thn (cmpN m (succ m)) _) = lt`，首指数都是 `o`。
- `a = w e n r`，`r = w e' n' r'`：`nf r = true`，`kdC r = kdC a = 1`。由归纳假设 `R (pdC r) r`。于是 `cmp (pdC a) a = thn eq (thn eq (cmp (pdC r) r)) = lt`，用 (C1)(C2) 的自反式。`pdC a = w e n (pdC r)` 是范式：`nf (pdC r)` 由归纳假设；`hd (pdC r) e = true`，因为 `pdC r = o` 时平凡，否则它与 `r` 的首指数相同而 `hd r e = true`。首指数都是 `e`。∎

### 2.5 编码成自然数

配对函数用沿对角线的计数。它的反函数按定义就是数到第几步，所以不需要平方根和减法。

```lean
-- 未编译
def tri : Nat → Nat | 0 => 0 | Nat.succ s => Nat.succ (tri s + s)       -- 0 + 1 + ⋯ + s
def cpair (a b : Nat) : Nat := tri (a + b) + b
inductive PP : Type | mk (fst snd : Nat)
def nxt : PP → PP | PP.mk 0 b => PP.mk (Nat.succ b) 0 | PP.mk (Nat.succ a) b => PP.mk a (Nat.succ b)
def unp : Nat → PP | 0 => PP.mk 0 0 | Nat.succ n => nxt (unp n)
def cd : C → Nat | C.o => 0 | C.w e n r => Nat.succ (cpair (cd e) (cpair n (cd r)))
def dcF : Nat → Nat → C                                                 -- 第一个参数是燃料
  | 0, _ => C.o | Nat.succ _, 0 => C.o
  | Nat.succ k, Nat.succ m =>
      C.w (dcF k (unp m).fst) (unp (unp m).snd).fst (dcF k (unp (unp m).snd).snd)
def dc (n : Nat) : C := dcF n n
def ixE (n : Nat) : Bool := band (eqb (cd (dc n)) n) (nf (dc n))
def ltE (m n : Nat) : Bool := band (ixE m) (band (ixE n) (isLt (cmp (dc m) (dc n))))
def kdE (n : Nat) : Nat := kdC (dc n)
def pdE (n : Nat) : Nat := cd (pdC (dc n))
```

**引理 2.5**〔推导，程序核对〕。下面 `a ≤ b` 指 `∃ d, a + d = b`。
1. `unp (cpair a b) = PP.mk a b`。先设 `unp (tri s) = PP.mk s 0`，对 `b` 归纳证明：`a + b = s` 时 `unp (tri s + b) = PP.mk a b`。`b = 0` 时 `a = s`。对 `succ b`，`succ a + b = s`，归纳假设给出 `unp (tri s + b) = PP.mk (succ a) b`，再作一次 `nxt`。再对 `s` 归纳证明 `unp (tri s) = PP.mk s 0`：在上一条中取 `b = s`、`a = 0`，得 `unp (tri s + s) = PP.mk 0 s`，再作一次 `nxt` 就是 `unp (tri (succ s)) = PP.mk (succ s) 0`。
2. `a ≤ cpair a b`，`b ≤ cpair a b`。因为 `a ≤ a + b ≤ tri (a + b) ≤ cpair a b`，其中 `s ≤ tri s` 对 `s` 分情形。
3. 若 `cd a ≤ k`，则 `dcF k (cd a) = a`。对 `a` 归纳。`a = o` 时 `cd a = 0`，两种燃料都给出 `o`。`a = w e n r` 时 `cd a = succ M`，`M = cpair (cd e) (cpair n (cd r))`，所以 `k = succ k'` 且 `M ≤ k'`；由 1，`dcF k (cd a) = w (dcF k' (cd e)) n (dcF k' (cd r))`；由 2，`cd e ≤ M ≤ k'`，`cd r ≤ M ≤ k'`，用归纳假设。
4. 所以 `dc (cd a) = a`，`cd` 是单射；`nf a = true` 时 `ixE (cd a) = true`。

**定理 2.5**〔推导，程序核对〕。$\mathfrak N_{\varepsilon_0}:=$ `(ixE, ltE, kdE, pdE)` 是层记号系统。

证明。
- (N0)(N3) 是闭项的计算：`dc 0 = o`，`dc 1 = w o 0 o`，`cd (w o 0 o) = succ (cpair 0 (cpair 0 0)) = 1`，`pdC (w o 0 o) = o`。
- (N1)：`ltE q p = true` 蕴含 `R (dc q) (dc p)`。由定理 2.3，`Acc R (dc p)`。命题“`∀ a, Acc R a → ∀ p, dc p = a → Acc (ltE · · = true) p`”对 `Acc R a` 归纳得到：给定 `ltE q p = true`，`R (dc q) a`，对 `dc q` 用归纳假设。
- (N2)：设 `ixE p = true`，`kdE p = 1`。令 `a := dc p`，`nf a = true`，`kdC a = 1`。由引理 2.4，`R (pdC a) a`。由引理 2.5，`dc (pdE p) = pdC a`，`ixE (pdE p) = true`，所以 `ltE (pdE p) p = true`。∎

$\prec$ 在合法记号上是序型 $\varepsilon_0$ 的线序，这是 Cantor 范式的标准事实〔只凭记忆〕，主定理的证明不用它。

**这个系统满足 (N4)**〔推导〕。先看比较函数：`cmp b a` 总是 `cmp a b` 的反面（对结构归纳），所以任意两个记号可比，$a\prec b$ 与 $b\prec a$ 不同时成立。再定义“加 1”：
```lean
def scC : C → C
  | C.o => C.w C.o 0 C.o | C.w C.o n C.o => C.w C.o (Nat.succ n) C.o
  | C.w e n C.o => C.w e n (C.w C.o 0 C.o) | C.w e n (C.w e' n' r') => C.w e n (scC (C.w e' n' r'))
```
设 `q` 是范式。对 `q` 作结构归纳得到：
1. `scC q` 是范式，`kdC (scC q) = 1`，`pdC (scC q) = q`，`cmp q (scC q) = lt`；
2. 对任何范式 `s`，$s\prec$ `scC q` 推出 $s\preceq q$。

第 2 条中 `s = o` 是显然的，其余分三种情形。`q = o`：比 1 小的只有 `o`。`q = w o n o`：`s ≠ o` 时首指数只能是 `o`，范式的余项首指数 $\prec$ `o` 不可能，所以余项是 `o`，系数不超过 `n`。其余情形 `scC q = w e n (scC r)`（`r = o` 时读作 `scC o`）：`s` 的首指数 $\prec$ `e` 或系数小于 `n` 时 $s\prec q$；两者都相同时余项 $\prec$ `scC r`，由归纳假设不超过 `r`。

又由结构归纳，类别 1 的范式 `p` 满足 `scC (pdC p) = p`（第 3.6 节也要用这一条）。现在证 (N4)。
- `kd p = 1` 时，`p` 是 `pdC p` 的“加 1”，由第 2 条，`pd p` 是紧邻前元。
- 反过来设 $q$ 是 $p$ 的紧邻前元。若 $p\prec$ `scC q`，由第 2 条 $p\preceq q$，矛盾；若 `scC q` $\prec p$，它夹在中间，矛盾。所以 $p=$ `scC q`，类别是 1。
- 类别只取 0、1、2，取 0 的只有 `o`，即最小元。所以类别 2 恰是不为最小元、又没有紧邻前元的记号。∎

(N0)–(N3) 的全部证明项由 `eps0.py`、`eps0b.py` 核对，没有剩下的假设。另有 `check_cnf.py` 直接运行这些函数〔精确〕：387 个范式两两比较，是严格全序；其中类别 1 的 258 个，前驱都紧邻；类别 2 的记号与更小的记号共 24768 对，“加 1”都夹在中间；4000 以下的 2894 个合法编码满足 (N0)(N2)(N3)。这只检查定义写得对不对，不替代证明。

### 2.6 更大的记号系统

主定理的条件只是 (N0)–(N3)，其中只有 (N1) 可能困难。本节给出一个可以反复使用的构造：输入序型 $\beta$ 的记号，输出序型 $\varepsilon_\beta$ 的记号。

**输入。** 类型 `X : Type` 和闭项 `cmpX : X → X → Cp`、`nfX : X → Bool`、`cdX : X → Nat`、`dcX : Nat → X`。记 `R_X x y := nfX x = true ∧ nfX y = true ∧ cmpX x y = Cp.lt`。要求四条性质：
- (X1) `cmpX x y = eq → x = y`；(X2) `cmpX x x = eq`；(X3) `dcX (cdX x) = x`；(X4) `∀ x, Acc R_X x`。

第 2.1–2.5 节的 `C` 连同 `cmp`、`nf`、`cd`、`dc` 满足这四条：(C2)、引理 2.5 第 4 条、定理 2.3。

**构造。**
```lean
-- 未编译
inductive CX : Type | o : CX | w : CX → Nat → CX → CX | a : X → CX      -- a x 表示 ε_x
def f1 : Cp → Cp | Cp.lt => Cp.lt | _ => Cp.gt                           -- w e n r 与 a y：看 e 与 a y
def f2 : Cp → Cp | Cp.gt => Cp.gt | _ => Cp.lt                           -- a x 与 w e n r：看 a x 与 e
def cmpA (x : X) : CX → Cp                                               -- a x 与第二个参数比
  | CX.o => Cp.gt | CX.w e _ _ => f2 (cmpA x e) | CX.a y => cmpX x y
def cmp : CX → CX → Cp                                                   -- 对第一个参数结构递归
  | CX.o, CX.o => Cp.eq | CX.o, _ => Cp.lt | CX.w _ _ _, CX.o => Cp.gt
  | CX.w e n r, CX.w e' n' r' => thn (cmp e e') (thn (cmpN n n') (cmp r r'))
  | CX.w e _ _, CX.a y => f1 (cmp e (CX.a y)) | CX.a x, b => cmpA x b
def hd : CX → CX → Bool
  | CX.o, _ => true | CX.w e' _ _, e => isLt (cmp e' e) | CX.a x, e => isLt (cmp (CX.a x) e)
def ok : CX → Nat → CX → Bool | CX.a _, 0, CX.o => false | _, _, _ => true   -- 排除 w (a x) 0 o
def nf : CX → Bool
  | CX.o => true | CX.a x => nfX x
  | CX.w e n r => band (nf e) (band (nf r) (band (hd r e) (ok e n r)))
def kdC : CX → Nat
  | CX.o => 0 | CX.a _ => 2 | CX.w _ _ (CX.a _) => 2 | CX.w _ _ (CX.w e n r) => kdC (CX.w e n r)
  | CX.w CX.o _ CX.o => 1 | CX.w _ _ CX.o => 2
def wN : CX → Nat → CX → CX | CX.a x, 0, CX.o => CX.a x | e, n, r => CX.w e n r
def pdC : CX → CX
  | CX.w CX.o 0 CX.o => CX.o | CX.w CX.o (Nat.succ m) CX.o => CX.w CX.o m CX.o
  | CX.w e n (CX.w e' n' r') => wN e n (pdC (CX.w e' n' r')) | _ => CX.o   -- 末条是垃圾值
```
`w (a x) 0 o` 会表示 $\omega^{\varepsilon_x}=\varepsilon_x$，与 `a x` 重复，所以范式排除它。前驱也因此要用 `wN`：$\varepsilon_x+1$ 记作 `w (a x) 0 (w o 0 o)`，它的前驱是 `a x`，不是 `w (a x) 0 o`。

编码加标签：`cd (w e n r) = succ (cpair 0 (cpair (cd e) (cpair n (cd r))))`，`cd (a x) = succ (cpair 1 (cdX x))`。`dc` 用燃料，先读标签再分两种情形。`ix`、`lt`、`kd`、`pd` 照第 2.5 节的公式写。

**命题 2.6**〔推导，程序核对〕。$(\mathrm{CX},\mathrm{cmp},\mathrm{nf},\mathrm{cd},\mathrm{dc})$ 仍满足 (X1)–(X4)，并且 `(ix, lt, kd, pd)` 是层记号系统。

证明。
- *(X1)(X2)。* 同 (C2)。多出的情形：`f1`、`f2` 的值从不是 `eq`，所以 `w` 与 `a` 从不判为相等；`a x` 与 `a y` 用 `cmpX` 的 (X1)(X2)。
- *(X4)，引理 A1 的两处新情形。* “先证 `Acc R r`”时，`r = a x'` 由 `hd r e = true` 得 `R (a x') e`，所以可达。对 `y` 分情形时多出 `y = a x'`：`cmp (a x') (w e n r) = f2 (cmp (a x') e) = lt`，所以 `cmp (a x') e` 是 `lt` 或 `eq`；前者给出 `R (a x') e`，后者由 (X1) 给出 `a x' = e`；两种情形下 `Acc R (a x')` 都由 `Acc R e` 得到。
- *(X4)，`Acc R (a x)`。* 对 `Acc R_X x` 归纳。由 `Acc.intro` 任取 `y` 满足 `R y (a x)`，对 `y` 作结构归纳。`y = o`：第 1 步。`y = a x'`：`R (a x') (a x)` 展开就是 `R_X x' x`，用对 `x` 的归纳假设。`y = w e n r`：`f1 (cmp e (a x)) = lt`，所以 `cmp e (a x) = lt`，`R e (a x)`；由对 `y` 的归纳假设 `Acc R e`，由 A1 得 `Acc R y`。最后对记号作结构归纳，同定理 2.3 第 3 步。
- *引理 2.4 的对应。* 归纳命题是：`nf a = true` 且 `kdC a = 1` 时，`nf (pdC a) = true`，`cmp (pdC a) a = lt`，并且 `hd a e' = true` 蕴含 `hd (pdC a) e' = true`。`a = a x` 的类别是 2，前提不成立。递归情形归结为：若 `nf e`、`nf r'`、`hd r' e` 都是 `true`，`cmp r' r = lt`，则 `p := wN e n r'` 对 `w e n r` 满足这三条。`p = w e n r'` 时同引理 2.4，此时 `ok e n r' = true`。`p = a x`（即 `e = a x`、`n = 0`、`r' = o`）时，`nf p` 就是 `nf e`；`cmp (a x) (w (a x) 0 r) = f2 (cmpX x x) = f2 eq = lt`，用 (X2)；首指数条件对 `w (a x) 0 r` 和 `a x` 是同一个比较。
- *(X3)。* 同引理 2.5，多一个标签；`a x` 的情形用输入的 (X3)。
- *(N0)–(N3)。* 同定理 2.5。∎

**它满足 (N4)**〔推导〕，条件是输入的 `cmpX` 也反对称（`cmpX y x` 是 `cmpX x y` 的反面）。证明与第 2.5 节相同，只多出原子。`cmp` 仍然反对称，因为 `f1`、`f2` 互为反面。“加 1”另取 `scC (a x) = w (a x) 0 (w o 0 o)`；`w e n (a x)` 的“加 1”是 `w e n (scC (a x))`。第 2 条多出三种情形：
- `s = a y`，`q = w e n r`：与 `q`、与 `scC q` 的比较都只看 `a y` 与 `e`，结果相同。`q = o` 时 `a y` 不小于 1。
- `s = a y`，`q = a x`：$s\prec$ `scC (a x)` 说明 `cmpX y x` 不是 `gt`，即 $s\preceq$ `a x`。
- `s = w e m r`，`q = a x`：或者 $e\prec$ `a x`，这时 $s\prec$ `a x`；或者 `e = a x`、`m = 0`、`r = o`，这不是范式。

所以 $\varepsilon_x$ 的紧邻后继是 $\varepsilon_x+1$，类别是 1；`a x` 本身类别 2，确实没有紧邻前元。`check_cnf.py` 另取原子 $\varepsilon_0,\varepsilon_1,\varepsilon_2$ 的 257 个合法记号核对了同样的内容〔精确〕：类别 1 的 54 个前驱紧邻，类别 2 的共 28021 对。

因为输出满足的四条与输入的四条是同一形式，构造可以反复使用。取 `nfX := fun _ => false`，没有合法的 `a x`，得到 $\varepsilon_0$。取 $X$ 为第 2.1 节的 $\varepsilon_0$ 记号，得到 $\varepsilon_{\varepsilon_0}$；再用一次得到 $\varepsilon_{\varepsilon_{\varepsilon_0}}$，依此类推。序型的这些说法是标准事实〔只凭记忆〕，证明不用它们。

所以 L0 能证可达的序数对 $\beta\mapsto\varepsilon_\beta$ 封闭。`epsx.py`、`epsx2.py` 对任意 $X$ 核对了命题 2.6，检查时关掉了证明无关性；`run.py` 的目标 `eps1`、`logic1` 再把 $X$ 具体取成 $\varepsilon_0$ 记号，把得到的 $\varepsilon_{\varepsilon_0}$ 系统代入第 3–7 节，没有剩下的假设。

### 2.7 再大一步：$\Gamma_\beta$

输入仍是第 2.6 节的 $X$ 与 (X1)–(X4)，输出是 $\Gamma_\beta$ 的记号，$\beta$ 是 $X$ 的序型，$\Gamma_x$ 是第 $x$ 个（从 0 数起）大于 0 且对加法与 Veblen 函数 $\varphi$ 封闭的序数。

```lean
-- 未编译。f1、f2、thn、cmpN 同前
inductive G : Type | o : G | v : G → G → Nat → G → G | a : X → G     -- v a b n r 表示 φ_a(b)·(n+1) + r，a x 表示 Γ_x
def pr (a b : G) : G := G.v a b 0 G.o                                -- 主项 φ_a(b)
def c3 : Cp → Cp → Cp → Cp → Cp                                      -- φ_a(b) 与 φ_c(d)：先看 a 与 c
  | Cp.lt, u, _, _ => f1 u | Cp.eq, _, v, _ => v | Cp.gt, _, _, w => f2 w
def f3 : Cp → Cp → Cp | Cp.lt, y => f1 y | _, _ => Cp.gt              -- 两个都小才小
def f4 : Cp → Cp → Cp | Cp.gt, y => f2 y | _, _ => Cp.lt              -- 两个都大才大
def cmpF : Nat → G → G → Cp                                          -- 第一个参数是燃料
  | 0, _, _ => Cp.gt
  | k+1, G.o, G.o => Cp.eq | k+1, G.o, _ => Cp.lt | k+1, _, G.o => Cp.gt
  | k+1, G.v a b n r, G.v c d m s =>
      thn (c3 (cmpF k a c) (cmpF k b (pr c d)) (cmpF k b d) (cmpF k (pr a b) d)) (thn (cmpN n m) (cmpF k r s))
  | k+1, G.v a b _ _, G.a y => f3 (cmpF k a (G.a y)) (cmpF k b (G.a y))
  | k+1, G.a x, G.v c d _ _ => f4 (cmpF k (G.a x) c) (cmpF k (G.a x) d)
  | k+1, G.a x, G.a y => cmpX x y
def sz : G → Nat | G.o => 1 | G.a _ => 1 | G.v a b _ r => (sz a + sz b + sz r) + 1
def cmp (x y : G) : Cp := cmpF (sz x + sz y) x y
def hd : G → G → G → Bool                                            -- r 的首项 ≺ φ_a(b)
  | G.o, _, _ => true | G.v c d _ _, a, b => isLt (cmp (pr c d) (pr a b)) | G.a x, a, b => isLt (cmp (G.a x) (pr a b))
def nf : G → Bool
  | G.o => true | G.a x => nfX x | G.v a b _ r => band (nf a) (band (nf b) (band (nf r) (hd r a b)))
def kdC : G → Nat                                                    -- 只看最后一项
  | G.o => 0 | G.a _ => 2 | G.v _ _ _ (G.a _) => 2 | G.v _ _ _ (G.v a b n r) => kdC (G.v a b n r)
  | G.v G.o G.o _ G.o => 1 | G.v G.o (G.a _) _ G.o => 1 | G.v _ _ _ G.o => 2
def pdC : G → G                                                      -- 末项 φ_0(0)、φ_0(Γ_x) 的一份换成 0、Γ_x
  | G.v G.o G.o 0 G.o => G.o | G.v G.o G.o (Nat.succ m) G.o => G.v G.o G.o m G.o
  | G.v G.o (G.a x) 0 G.o => G.a x | G.v G.o (G.a x) (Nat.succ m) G.o => G.v G.o (G.a x) m (G.a x)
  | G.v a b n (G.v a' b' n' r') => G.v a b n (pdC (G.v a' b' n' r')) | _ => G.o      -- 末条是垃圾值
-- 编码 cd、dc 同第 2.6 节，v 的标签是 0，a 的标签是 1；ix、lt、pd 照第 2.5 节的公式写。kd 多一道检查：
def gk : Nat → Nat | 0 => 0 | 1 => 3 | n => n                        -- 把 1 改成 3，其余不变
def kd (n : Nat) : Nat := cond (lt (pd n) n) (kdC (dc n)) (gk (kdC (dc n)))
```
这里的 $\varphi$ 是跳过不动点的写法：$\varphi_a(b)$ 总大于 $a$ 和 $b$。所以不同的合法记号表示不同的序数，不用像第 2.6 节那样排除重复。比较不是对某一个参数的结构递归，因此用燃料。

类别有两处要说明。第一，$\varphi_0(\Gamma_x)$ 算后继，前驱是 $\Gamma_x$。跳过不动点以后，$\varphi_0(\Gamma_x)$ 按通常的读法是 $\omega^{\Gamma_x+1}$，看上去是极限；但是夹在 $\Gamma_x$ 与它之间的序数都没有记号，所以在记号的次序里它紧接着 $\Gamma_x$。最小的例子是编码 2（$\Gamma_0$）和编码 55（$\varphi_0(\Gamma_0)$）。第二，`kd` 的定义里带着检查 `lt (pd n) n`，检查不成立时类别取 3，对应空层。这样 (N2) 由定义成立，不需要归纳；下文证明这道检查在合法记号上从不失败。

**命题 2.7**〔推导，程序核对〕。$(G,\mathrm{cmp},\mathrm{nf},\mathrm{cd},\mathrm{dc})$ 仍满足 (X1)–(X4)，并且 `(ix, lt, kd, pd)` 是层记号系统。

证明。
- *(X1)。* 对燃料 `k` 归纳证明 `cmpF k x y = eq → x = y`。`f1`、`f2`、`f3`、`f4` 的值从不是 `eq`；`c3 x u v w = eq` 推出 `x = eq` 且 `v = eq`。
- *(X2)。* 对 `x` 归纳证明 `sz x ≤ k → cmpF k x x = eq`。
- *(X4)。* 用更大的关系 `x ≺ y := nf x ∧ nf y ∧ ∃ k, cmpF k x y = lt`（`nf` 都取 `true`），这样不需要“燃料足够”的引理。燃料是 0 时值为 `gt`，所以 `k` 总是后继，可以展开一步。展开 `v c d n₁ r₁ ≺ v a b n r` 得到两种情形之一：(i) $\varphi_c(d)\prec\varphi_a(b)$；(ii) $c=a$，$d=b$，并且 `n₁` 小于 `n`，或者 `n₁ = n` 而 `r₁ ≺ r`。
  - *引理 G1：* 若 $\varphi_a(b)$ 可达，`a`、`b` 是范式，则一切范式 `v a b n r` 可达。照定理 2.3 的 A1，把指数 `e` 换成主项 $\varphi_a(b)$：依次对 $\varphi_a(b)$、`n`、`r` 的可达性归纳。`r` 可达，因为它的首项 $\prec\varphi_a(b)$。对 `y ≺ v a b n r`：`y = a x` 时，`y` 与 `v a b n r` 的比较和 `y` 与 $\varphi_a(b)$ 的比较是同一个表达式；`y = v …` 时用 (i)、(ii)。
  - *引理 G2：* 若 `a`、`b` 可达且是范式，则 $\varphi_a(b)$ 可达。对 `a`、再对 `b` 的可达性归纳。任取 $y\prec\varphi_a(b)$，对 `y` 作结构归纳。`y = a x`：比较值说明 `a x` 不超过 `a` 或不超过 `b`。`y = v c d n r`：由 G1，只要 $\varphi_c(d)$ 可达。情形 (ii) 不出现，因为 $\varphi_a(b)$ 的系数是 0、余项是 `o`。情形 (i) 由 `c3` 分三种：
    - $c\prec a$ 且 $d\prec\varphi_a(b)$：由对 `y` 的归纳假设 `d` 可达，由对 `a` 的归纳假设 $\varphi_c(d)$ 可达；
    - $c=a$ 且 $d\prec b$：由对 `b` 的归纳假设；
    - $c\succ a$ 且 $\varphi_c(d)$ 不超过 `b`：由 `b` 可达。
  - *`a x` 可达：* 对 `Acc R_X x` 归纳，对 $y\prec$ `a x` 结构归纳。`y = a x'` 时 $x'\prec x$。`y = v c d n r` 时 `c`、`d` 都 $\prec$ `a x`，由归纳假设可达，用 G2、G1。
  - 最后对记号作结构归纳。
- *(N2)。* 若 `lt (pd n) n = false`，则 `kd n` 是 `gk` 的值，不等于 1。所以 `kd n = 1` 推出 `lt (pd n) n = true`。
- *(X3)、(N0)(N1)(N3)。* 同引理 2.5 与定理 2.5。∎

**它满足 (N4)**〔推导〕。这一条用到 $\prec$ 在合法记号上是线序（见下面的“序型”），没有形式化。

*第 1 步，归结为一项。* 非零的合法记号写成 $p=p'+P$，$P$ 是末项的一份（末项的系数减 1；系数已是 0 时去掉末项）。比较是逐项的字典序，所以合法的 $q\prec p$ 或者 $q\prec p'$，或者 $q=p'+s$，其中 $s$ 合法，$s\prec P$；反过来这样的 $p'+s$ 都合法。于是 $p$ 有紧邻前元，当且仅当 $\{s\prec P\}$ 有最大元 $s^*$，这时前元是 $p'+s^*$。

*第 2 步，两条不等式。* 对合法的 $s$ 总有 $s\prec\varphi_0(s)$。原子由 `f4` 直接算出。$s$ 的首项是 $\varphi_c(d)$ 时，若 $c=0$，由归纳假设 $d\prec\varphi_0(d)\preceq s$，按第二参数比较；若 $c\succ0$，比较的是 $\varphi_c(d)$ 与 $s$，而 $\varphi_c(d)\preceq s$。又由 `c3`、`f3` 的定义，$a\prec\Gamma_x$ 且 $b\prec\Gamma_x$ 等价于 $\varphi_a(b)\prec\Gamma_x$，这时以 $\varphi_a(b)$ 为首项的记号都 $\prec\Gamma_x$。

*第 3 步，对 $P$ 分情形。*
- $P=1$，即 $\varphi_0(0)$：$\{s\prec P\}=\{0\}$，$s^*=0$。类别 1，正确。
- $P=\Gamma_x$，或 $P=\varphi_a(b)$ 而 $a\succ0$：$s\prec P$ 推出 $s\prec\varphi_0(s)\prec P$，没有最大元。类别 2，正确。
- $P=\varphi_0(b)$，$b\ne0$，$b$ 不是原子。$s=0$ 时 $1$ 更大。$s=\Gamma_y\prec P$ 说明 $\Gamma_y\preceq b$，$b$ 不是原子，所以 $\Gamma_y\prec b$，于是 $\Gamma_y\prec\varphi_0(\Gamma_y)\prec P$。$s$ 的首项是 $l=\varphi_c(d)$ 时 $l\prec P$，把 $l$ 的系数加 1、去掉余项，得到的记号大于 $s$，仍 $\prec P$。没有最大元。类别 2，正确。
- $P=\varphi_0(\Gamma_x)$：$\Gamma_x\prec P$，并且它是最大的。$s=\Gamma_y\prec P$ 说明 $\Gamma_y\preceq\Gamma_x$。$s$ 的首项是 $l=\varphi_c(d)\prec P$ 时，若 $c=0$ 则 $d\prec\Gamma_x$，若 $c\succ0$ 则 $l\preceq\Gamma_x$；两种情形都有 $l\prec\Gamma_x$，所以 $s\prec\Gamma_x$。类别 1，前元是 $p'+\Gamma_x$，正是 `pdC p`。

所以 `kdC` 给出 1 时，`pdC p` 都是紧邻前元，当然 $\prec p$，`kd` 里的检查从不失败，`kd` 就等于 `kdC`。∎

**序型**〔推导，概要；Veblen 函数的标准性质只凭记忆〕。序型是 $\Gamma_\beta$。不超过：设 $b=b_0+n$，$b_0$ 是 0 或极限；若 $\varphi_a(b_0)$ 等于 $b_0$ 或 $a$，把记号 $\varphi_a(b)$ 读成通常的 $\varphi_a(b+1)$，否则读成通常的 $\varphi_a(b)$。这样把合法记号保序地映进 $\Gamma_\beta$，但不是满的：例如 $\Gamma_x+1$ 没有记号。不小于：合法记号中有一部分本身就是通常的范式，即 $b$ 不是 $\varphi_a$ 的不动点，而且 `v (a x) o n r` 只在 `n`、`r` 不全为零并且 `r` 不是 `a x` 时使用，读成 $\Gamma_x\cdot(n+1)+r$。这部分已经表示了小于 $\Gamma_\beta$ 的一切序数，次序也相同。主定理的证明不用这一段。

`check_gam.py` 在三组合法记号上作有限核对〔精确〕：400 个不含原子，649 个与 171 个的原子取自 $\Gamma_0$、$\Gamma_1$、$\Gamma_\omega$。
- 比较函数与两种读法逐对一致。第一种读法共 610442 对；第二种取其中的通常范式，共 215227 对。
- 条件 (N4) 按次序核对，不看读出的序数。类别 1 的记号，前驱都紧邻，其中 10 个的末项是 $\varphi_0(\Gamma_x)$。类别 2 的记号与更小的记号共 239733 对，对每一对都按第 3 步写出了夹在中间的合法记号。
- 编码往返；6000 以下的 161 个合法编码满足 (N0)(N2)(N3)，类别里的检查从不失败。
- 对照：若把末项为 $\varphi_0(\Gamma_x)$ 的记号算作类别 2，第二项必须失败，也确实失败。只核对“读出的序数是不是后继”发现不了这种错误，因为那样看不出中间的序数没有记号。

取 $X$ 为第 2.1 节的 $\varepsilon_0$ 记号，得到 $\Gamma_{\varepsilon_0}$ 的系统。它在 $\Gamma_0$ 处的截段给出 $\Gamma_0$。输出与输入形式相同，所以还得到 $\Gamma_{\Gamma_{\varepsilon_0}}$ 等等。L0 能证可达的序数对 $\beta\mapsto\Gamma_\beta$ 封闭，第 2.6 节的 $\varepsilon_\beta$ 都在这个范围之内。`gam.py`、`gam2.py`、`gam3.py`、`gam4.py` 对任意 $X$ 核对了命题 2.7，检查时关掉了证明无关性；`run.py` 的目标 `gam0`、`logicg`、`ztg` 把 $\Gamma_{\varepsilon_0}$ 代入后面各节，没有剩下的假设。

**闭项的值**〔精确〕。`values.py` 用另写的序数计算得出 `ix`、`lt`、`kd`、`pd` 在小编码上的值，写成等式交给 `rc.rs` 用归约验证。$\varepsilon_0$ 取 1000 以下的 751 个合法编码，共 7645 条等式；$\varepsilon_{\varepsilon_0}$ 取 1500 以下的 75 个，共 7190 条；$\Gamma_{\varepsilon_0}$ 取 3000 以下的合法编码和另取的一个较大编码，共 119 个，其中 3 个的末项是 $\varphi_0(\Gamma_x)$，共 8235 条。全部接受。把这三个的类别预测改成 2 时，`rc.rs` 恰好拒绝那三条。

还可以继续。例如把 $X$ 与 (X1)–(X4) 捆成 `Type 1` 中的一个结构，在 L0 中对 $n$ 迭代 $X\mapsto G$，再对 $n$ 取和，就越过一切有限次迭代〔推导，概要〕。Bachmann–Howard 序数的记号同样只要在 L0 中证出 (N1)，主定理就适用；这个证明本文没有写〔未证〕。

## 3. L0 中的层

### 3.1 带等词的层及四个运算

解释说明对每一层分别证明等词的自反、对称、传递与稳定（那里的 L4）。层数变长以后，更省事的办法是把这四条性质和类型捆在一起，再证明它们对“幂”与“求和”封闭。

```lean
-- 未编译。stab_of_em、natEM 是解释说明的 L1。
structure SEL : Type 1 where
  C : Type
  S : C → Prop                                            -- 哪些元素算作对象
  E : C → C → Prop                                        -- 等词
  refl  : ∀ x, E x x
  symm  : ∀ x y, E x y → E y x
  trans : ∀ x y z, E x y → E y z → E x z
  stab  : ∀ x y, S x → S y → ¬¬ E x y → E x y

def natL : SEL where                                      -- 层 0
  C := Nat;  S := fun _ => True;  E := fun x y => x = y
  refl := fun _ => rfl;  symm := fun _ _ h => h.symm;  trans := fun _ _ _ h k => h.trans k
  stab := fun x y _ _ nn => stab_of_em (natEM x y) nn

def emptyL : SEL where                                    -- 非法记号对应的空层
  C := Empty;  S := fun _ => False;  E := fun _ _ => True
  refl := fun _ => trivial;  symm := fun _ _ _ => trivial;  trans := fun _ _ _ _ _ => trivial
  stab := fun _ _ _ _ _ => trivial

def powL (A : SEL) : SEL where                            -- 后继层：A 的对象的全体集合
  C := A.C → Prop
  S := fun X => (∀ x, X x → A.S x)
              ∧ (∀ x, A.S x → ¬¬ X x → X x)
              ∧ (∀ x y, A.S x → A.S y → A.E x y → X x → X y)
  E := fun X Y => ∀ x, A.S x → (X x ↔ Y x)
  refl := fun _ _ _ => Iff.rfl
  symm := fun _ _ e x sx => (e x sx).symm
  trans := fun _ _ _ e e' x sx => (e x sx).trans (e' x sx)
  stab := fun X Y sX sY nn x sx =>
    ⟨fun hx => sY.2.1 x sx (fun ny => nn (fun e => ny ((e x sx).1 hx))),
     fun hy => sX.2.1 x sx (fun nx => nn (fun e => nx ((e x sx).2 hy)))⟩

-- 沿 Nat 等式的搬运，对任意一族层
def trF (f : Nat → SEL) {m n : Nat} (h : m = n) (x : (f m).C) : (f n).C :=
  @Eq.rec Nat m (fun k _ => (f k).C) x n h
theorem trF_self (f : Nat → SEL) {n : Nat} (h : n = n) (x : (f n).C) : trF f h x = x   -- L3，用 Hedberg 论证

def sumN (f : Nat → SEL) : SEL where                      -- 极限层：一族层的带标签不交并
  C := (n : Nat) × (f n).C
  S := fun a => (f a.1).S a.2
  E := fun a b => ∃ h : a.1 = b.1, (f b.1).E (trF f h a.2) b.2
  refl := …;  symm := …;  trans := …;  stab := …           -- 见引理 3.1
```

**引理 3.1**〔推导，程序核对〕。`sumN f` 的四条性质由各 `f n` 的四条性质推出。

证明。先 `cases a`、`cases b`、`cases c`，使下标成为变量。
- 自反：`⟨rfl, (f n).refl v⟩`，因为 `trF f rfl v ≡ v`。
- 对称：给定 `⟨h, e⟩`，`h : m = n`，`cases h`，得 `⟨rfl, (f m).symm _ _ e⟩`。
- 传递：同样 `cases` 两个等式，用 `(f m).trans`。
- 稳定：给定 `sa sb` 与 `nn : ¬¬ E a b`。对 `natEM m n` 分情形。`m ≠ n`：`nn (fun ⟨h, _⟩ => ne h)`，矛盾。`m = n`：`cases h`，取 `⟨rfl, (f m).stab v w sa sb (fun ne => nn (fun ⟨h', e⟩ => ne (trF_self f h' v ▸ e)))⟩`。∎

对照：`natL`、`powL` 的四条就是解释说明 L4 的 `k = 0` 与后继情形，`sumN` 的四条就是 L4 的 `EM0_*` 与 L5 的 `eqv_*`。后继层的性质不用下层的性质；极限层的性质要用各较低层的性质，所以必须随递归一起携带，这正是捆绑的原因。

### 3.2 宇宙

| 对象 | 宇宙 | 理由 |
| --- | --- | --- |
| `(powL A).C = A.C → Prop` | `Type` | `A.C : Type`、`Prop : Type`，函数类型在 `Type (max 0 0)` |
| `(sumN f).C = Σ n : Nat, (f n).C` | `Type` | `Nat : Type`，每个 `(f n).C : Type` |
| `Σ j : J, (f j).C`，`J : Type` 任意 | `Type` | 同上。所以极限层的指标可以是任何小类型，包括不可数的 `J` |
| `Σ j : J, (f j).C`，`J : Type 1` | `Type 1` | 例如 `J := SEL`，“全部小层的并”离开了 `Type` |
| `SEL` | `Type 1` | 有一个字段取值在 `Type` |
| 递归 `Nat → SEL` 的动机 | `Type 2` 中的 `Type 1` | `fun _ => SEL : Nat → Type 1`，大消去到 `Type 1` |

所以沿任何长度的记号，层始终在 `Type` 中，论域 `D` 也在 `Type` 中；`Type 1` 只出现在递归的动机里。

### 3.3 递归

记 `Rn (q p : Nat) : Prop := lt q p = true`，`wf : ∀ p, Acc Rn p` 是 (N1)。

```lean
-- 未编译
def ext (p : Nat) (ih : (q : Nat) → Rn q p → SEL) (q : Nat) : SEL :=     -- 把只在 q ≺ p 上有定义的族补成全的
  Bool.rec (motive := fun b => lt q p = b → SEL) (fun _ => emptyL) (fun h => ih q h) (lt q p) rfl
def pick : Nat → SEL → SEL → SEL → SEL                                    -- 按类别选
  | 0, a, _, _ => a | 1, _, b, _ => b | 2, _, _, c => c | _, _, _, _ => emptyL
def step (p : Nat) (ih : (q : Nat) → Rn q p → SEL) : SEL :=
  Bool.rec (motive := fun _ => SEL) emptyL
    (pick (kd p) natL (powL (ext p ih (pd p))) (sumN (ext p ih))) (ix p)
noncomputable def layA (p : Nat) (h : Acc Rn p) : SEL :=
  Acc.rec (motive := fun _ _ => SEL) (fun p _ ih => step p ih) h
noncomputable def lay (p : Nat) : SEL := layA p (wf p)

theorem lay_eqg (wf : ∀ p, Acc Rn p) (p : Nat) (h : Acc Rn p) :           -- wf 在这里是变元
    layA p h = step p (fun q _ => layA q (wf q)) := by
  cases h with | intro _ h' => rfl
theorem lay_eq (p : Nat) : lay p = step p (fun q _ => lay q) := lay_eqg wf p (wf p)
```

**层方程为什么成立**〔推导，程序核对〕。`cases h` 之后左边是 `layA p (Acc.intro p h')`，由 `Acc.rec` 的 ι 归约等于 `step p (fun q hq => layA q (h' q hq))`。右边是 `step p (fun q _ => layA q (wf q))`。`h' q hq` 与 `wf q` 是同一命题 `Acc Rn q` 的两个证明，由定义的证明无关性相同。所以两边定义相等。`lay_eq` 是把 (N1) 的证明代进去。这里用到两条内核规则〔只凭记忆〕：`Acc` 可以大消去到任意 `Sort`（它只有一个构造子，非命题的参数都是指标），以及定义的证明无关性。两条都不是公理。核心库的 `WellFounded.fix` 与 `WellFounded.fix_eq` 是同一构造〔只凭记忆〕。

**为什么要对变元 `wf` 陈述。** 若先代入具体的记号系统，再直接用 `rfl` 证明 `lay_eq`，内核可能拒绝。

- *机制。* 比较 `layA q (h' q hq)` 与 `layA q (wf q)` 时，内核会把右边 `Acc.rec` 的主前提 `wf q` 化到弱首范式。按记忆，Lean 内核在这里会展开定理〔只凭记忆〕。若 (N1) 的证明对**变元** `q` 就能化成 `Acc.intro …`，右边便多走一步，变成 `step q …`；左边的 `h' q hq` 是变元，走不动。两边从此形状不同，证明无关性没有机会用上。
- *例子*〔精确：`direct.py`〕。第 2 节长度为 $\omega$ 的系统，可达性证明正是这种形状。对它直接用 `rfl` 证明 `lay_eq`：`rc.rs` 在“归约时展开定理”的方式下拒绝这一条，在不展开时接受；`kernel.py` 不展开定理，也接受。对变元陈述再代入的写法，在所有方式下都通过。
- *影响。* 第 2.5–2.7 节的系统不触发它，它们的可达性证明先对合法性分情形，对变元卡住。若 Lean 内核其实不展开定理，直接的写法也可以。

`lay_eq` 是 `SEL` 上的命题等式，不当作定义等式使用。`Acc.rec` 的 ι 归约只在证明 `lay_eqg` 时用一步；下文只通过 `lay_eq` 的四个推论使用 `lay`，内核不必再展开 `Acc.rec`。

### 3.4 层族 `Ly` 与展开等式

让层 0 在定义上就是 `natL`，自然数部分的一切定义等式便原样保留。

```lean
-- 未编译
noncomputable def Ly : Nat → SEL | 0 => natL | Nat.succ n => lay (Nat.succ n)
```

**引理 3.4（展开等式）**〔推导，程序核对〕。记 `Sc p := (ix p = true ∧ kd p = 1)`，`Lm p := (ix p = true ∧ kd p = 2)`，`blw p := ext p (fun q _ => lay q)`。
- (U0) `Ly 0 ≡ natL`（定义等式）。
- (U*) `Ly p = lay p` 对一切 `p`。
- (U1) `Sc p → Ly p = powL (Ly (pd p))`。
- (U2) `Lm p → Ly p = sumN (blw p)`；`lt q p = true → blw p q = Ly q`；`lt q p = false → blw p q = emptyL`。
- (U3) `ix p = false → Ly p = emptyL`。`ix p = true` 且 `kd p` 不是 0、1、2 时也有 `Ly p = emptyL`。

证明。
- `ext`：对一般的布尔值 `b` 与 `e : lt q p = b` 证明：`b = true` 时 `Bool.rec … b e = ih q _`，`b = false` 时 `= emptyL`；对 `b` 分情形后是 `rfl`（两个等式证明由证明无关性相同）。再取 `b := lt q p`、`e := rfl`。
- (U*)：`p = 0` 时由 `lay_eq`、(N0)，`lay 0 = step 0 _ = natL`；`p = succ n` 时是 `rfl`。
- (U1)：由 (U*)、`lay_eq`，把 `ix p`、`kd p` 用假设改写，`Ly p = powL (ext p _ (pd p))`。由 (N2)，`lt (pd p) p = true`，所以 `ext p _ (pd p) = lay (pd p) = Ly (pd p)`；用 `congrArg powL`。
- (U2)(U3)：同样改写，`pick` 与 `Bool.rec` 归约。∎

**关于函数外延性。** (U2) 只断言 `blw p` 逐点等于 `Ly` 或 `emptyL`，不断言两个函数相等，所以不需要 `funext`。

### 3.5 沿展开等式的搬运，论域

展开等式是 `SEL` 之间的等式。沿它搬运元素只要一条通用定义和四条通用引理；引理对**变量** `A B : SEL` 陈述，`cases h` 合法，之后都是 `rfl` 或 `Iff.rfl`。

```lean
-- 未编译
def cst {A B : SEL} (h : A = B) (x : A.C) : B.C := @Eq.rec SEL A (fun X _ => X.C) x B h
theorem cst_S {A B : SEL} (h : A = B) (x : A.C) : A.S x ↔ B.S (cst h x) := by cases h; exact Iff.rfl
theorem cst_E {A B : SEL} (h : A = B) (x y : A.C) : A.E x y ↔ B.E (cst h x) (cst h y) := by
  cases h; exact Iff.rfl
theorem cst_inv  {A B : SEL} (h : A = B) (x : A.C) : cst h.symm (cst h x) = x := by cases h; rfl
theorem cst_inv' {A B : SEL} (h : A = B) (y : B.C) : cst h (cst h.symm y) = y := by cases h; rfl

noncomputable def DL : SEL := sumN Ly
def D : Type := DL.C                         -- ≡ (p : Nat) × (Ly p).C
def SD : D → Prop := DL.S                    -- SD a ≡ (Ly a.1).S a.2
def eqv : D → D → Prop := DL.E               -- eqv a b ≡ ∃ h : a.1 = b.1, (Ly b.1).E (trF Ly h a.2) b.2
```

论域就是全部层的带标签不交并，与极限层是同一个运算 `sumN`。所以 `eqv` 的自反、对称、传递，以及在 `SD` 上的稳定，直接是 `DL.refl`、`DL.symm`、`DL.trans`、`DL.stab`（引理 3.1），解释说明的 L5 不必重证。

**后继层的读写。** 设 `hp : Sc p`。
```lean
def dn (p) (hp : Sc p) : (Ly p).C → ((Ly (pd p)).C → Prop) := cst (U1 p hp)
def up (p) (hp : Sc p) : ((Ly (pd p)).C → Prop) → (Ly p).C := cst (U1 p hp).symm
```
**引理 3.5a**〔推导，程序核对〕。
- (K1) `(Ly p).S X ↔ (powL (Ly (pd p))).S (dn p hp X)`，右边展开就是关于 `dn p hp X` 的三个子句。
- (K2) `(Ly p).E X Y ↔ ∀ x, (Ly (pd p)).S x → (dn p hp X x ↔ dn p hp Y x)`。
- (K3) `dn p hp (up p hp P) = P`。

(K1)(K2) 是 `cst_S`、`cst_E`，(K3) 是 `cst_inv'`。(K3) 是函数之间的 Lean 等式，但它来自两次搬运抵消，不用 `funext`。

**极限层的读写。** 设 `hp : Lm p`，`hq : lt q p = true`，`v : (Ly q).C`。
```lean
def inj (p) (hp : Lm p) (q) (hq : lt q p = true) (v : (Ly q).C) : (Ly p).C :=
  cst (U2 p hp).symm ⟨q, cst (blw_pos hq).symm v⟩          -- blw_pos hq : blw p q = Ly q
```
**引理 3.5b**〔推导，程序核对〕。
- (J1) 每个 `y : (Ly p).C` 都形如 `inj p hp q hq v`（对某个 `q hq v`，`Prop` 中的存在）。
- (J2) `(Ly p).S (inj p hp q hq v) ↔ (Ly q).S v`。
- (J3) `(Ly p).E (inj p hp q hq v) (inj p hp q' hq' v') ↔ eqv ⟨q, v⟩ ⟨q', v'⟩`。

证明。
- (J1)：令 `⟨q, u⟩ := cst (U2 p hp) y`，`u : (blw p q).C`。对 `lt q p` 的值分情形（保留等式）。`false`：`blw p q = emptyL`，把 `u` 沿它搬运得到 `Empty` 的元素，矛盾。`true`：取 `v := cst (blw_pos hq) u`。由 `cst_inv`，`cst (blw_pos hq).symm v = u`，再由 `cst_inv`，`cst (U2 p hp).symm (cst (U2 p hp) y) = y`。
- (J2)：由 `cst_S`，左边等价于 `(sumN (blw p)).S ⟨q, cst _ v⟩ ≡ (blw p q).S (cst _ v)`，再由 `cst_S` 等价于 `(Ly q).S v`。
- (J3)：由 `cst_E`，左边等价于 `∃ h : q = q', (blw p q').E (trF (blw p) h (cst _ v)) (cst _ v')`。右边是 `∃ h : q = q', (Ly q').E (trF Ly h v) v'`。两个方向都先拆开 `h`，`q'` 是变量，`cases h`；`hq`、`hq'` 成为同一命题的证明，两个 `cst` 沿同一等式，由 `cst_E` 得到等价。∎

(J3) 说：极限层的等词就是论域等词限制到较低层。这是选“取全部较低层的并”的主要好处。

**证明无关性用在哪里。** `cst (U1 p hp)` 依赖 `hp`，`inj` 依赖 `hp hq`。不同的证明给出的值由定义的证明无关性相同。若不愿用这条内核规则：`hp`、`hq` 是 `Nat`、`Bool` 上的等式（或其合取），由 Hedberg 论证（第 4 节 L3）任意两个证明相等，再用 `congrArg`，照样成立〔推导，概要〕。但第 3.3 节的 `lay_eqg` 用到 `Acc` 证明的无关性，没有这样的替代；不用证明无关性的写法见第 3.6 节。

两个检查器都逐条记录了哪些声明的检查用到这条规则。定理 A 里只有十条：`ext` 的正情形、`lay_eqg`、(U2)、(K3)、(J1)、(J3)，以及第 4 节的 (M0)、`mem_stab` 和 (I1) 的两种情形。引理 3.1（含 `trF_self`）、(U1)、(U3)、(J2)、全部公理的译式、逻辑和可表示性都不用它。定理 B 另外只有一条，即 (Z7) 的方程（第 9.2 节）；第 9.1 节的树序数另有五条。

### 3.6 另一种写法：沿基本列的纯结构递归

对 $\varepsilon_0$ 以下，“列”的写法可以不用 `Acc`，只用 `Nat.rec` 与 `C.rec` 到 `Type 1`。困难在于 $\omega^e$ 步的迭代要对指数 $e$ 递归，而 $e$ 本身又可以是极限。办法是把递归提高到有限类型的泛函上。

```lean
-- 未编译
def iter {α : Type 1} (f : α → α) : Nat → α → α | 0, x => x | Nat.succ n, x => f (iter f n x)
def Fun : Nat → Type 1 | 0 => SEL | Nat.succ k => (Fun k → Fun k)
def Lim : (k : Nat) → (Nat → Fun k) → Fun k
  | 0, g => sumN g | Nat.succ k, g => fun x => Lim k (fun n => g n x)
def Sk : (k : Nat) → Fun (Nat.succ k)                     -- 第 k 级上的“加 1”
  | 0 => powL | Nat.succ k => fun f x => Lim k (fun n => iter f n x)
def J : C → (k : Nat) → Fun k → Fun k                     -- J a k x：在第 k 级上从 x 出发走 a 步
  | C.o, _, x => x
  | C.w e n r, k, x => J r k (iter (J e (Nat.succ k) (Sk k)) (Nat.succ n) x)
def layS (a : C) : SEL := J a 0 natL
```

- **递归的形状。** `J` 对记号结构递归，动机是 `fun _ => (k : Nat) → Fun k → Fun k`，在 `Type 1` 中（`Nat : Type`，`Fun k : Type 1`）。`Fun` 是到 `Type 2` 中元素 `Type 1` 的大消去。没有用 `Acc`，也没有用证明无关性。
- **读法。** `J e (k+1) (Sk k)` 是第 $k$ 级上“走 $\omega^e$ 步”的算子：$\omega^0$ 步是 `Sk k`；把指数加 1，就是把算子换成它的 $\omega$ 次迭代的极限，也就是 `Sk (k+1)`。指数的指数由下一级处理，所以记号的嵌套深度变成类型级别，对一切 $\varepsilon_0$ 以下的记号一次定义完成。
- **特例。** $\omega^2$ 以下只用到级别 0、1：层 $\omega\cdot i+k$ 是 `iter powL k (iter (Sk 1 powL) i natL)`，`Sk 1 powL X = sumN (fun n => iter powL n X)`。$\omega^\omega$ 以下用到级别 2：“走 $\omega^j$ 步”是 `iter (Sk 1) j powL`。

**引理 3.6**〔推导，程序核对〕。`scC a` 是 $a+1$ 的记号：`scC o = w o 0 o`，`scC (w o n o) = w o (succ n) o`，`scC (w e n o) = w e n (w o 0 o)`（`e ≠ o`），`scC (w e n r) = w e n (scC r)`（`r ≠ o`）。基本列 `a[m]` 的定义是：
- `(w e n r)[m] = w e n (r[m])`（`r ≠ o`），`(w e 0 o)[m] = B e m`，`(w e (succ n) o)[m] = w e n (B e m)`；
- `B e m` 是 $\omega^e$ 的第 $m$ 项。`e` 是后继时 `B e 0 = o`，`B e (succ m) = w (pdC e) m o`，即 $\omega^{e^-}\cdot m$。`e` 是极限时 `B e m = w (e[m]) 0 o`，即 $\omega^{e[m]}$。

则对一切 `k : Nat`、`x : Fun k`：
1. `J (scC a) k x = Sk k (J a k x)`；
2. 若 `nf a = true` 且 `kdC a = 2`，则存在 `g : Nat → Fun k`，使 `J a k x = Lim k g`，并且对每个 `m`，`g m = J (a[m]) k x`。

取 `k = 0`、`x = natL`，得到：`layS (scC a) = powL (layS a)`；对极限记号 `a`，存在 `g` 使 `layS a = sumN g`，且 `g m = layS (a[m])`。

证明。
- *第 1 条。* 对 `a` 结构归纳。`a = o` 时两边都是 `Sk k x`。`a = w e n o` 时，`e = o` 则 `iter` 多走一次，`e ≠ o` 则末尾多出 `w o 0 o` 的一步，两种情形都按定义成立。`a = w e n r`、`r ≠ o` 时，用 `r` 的归纳假设，起点取 `iter (J e (succ k) (Sk k)) (succ n) x`。
- *第 2 条的准备。* `nf a = true` 且 `kdC a = 1` 时 `scC (pdC a) = a`，对 `a` 结构归纳。`r ≠ o` 而 `pdC r = o` 时，要用范式条件 `hd r e = true` 排除 `e = o`。
- *第 2 条。* 对 `a` 结构归纳。`r ≠ o` 时用 `r` 的归纳假设。`r = o` 时，最后一步是 `J e (succ k) (Sk k) y`，其中 `y := iter (J e (succ k) (Sk k)) n x`；`kdC a = 2` 说明 `e ≠ o`，所以 `e` 是后继或极限。
  - `e` 是后继：`e = scC (pdC e)`，由第 1 条在级别 `succ k` 上，`J e (succ k) (Sk k) = Sk (succ k) (J (pdC e) (succ k) (Sk k))`。在 `y` 处展开，就是 `Lim k g`，`g m := iter (J (pdC e) (succ k) (Sk k)) m y`，按定义等于 `J (B e m) k y`。
  - `e` 是极限：对 `e` 的归纳假设在级别 `succ k`、起点 `Sk k` 处给出 `g₂`。令 `g m := g₂ m y`。`Lim (succ k) g₂` 在 `y` 处的值按定义就是 `Lim k g`，`g₂ m = J (e[m]) (succ k) (Sk k)` 在 `y` 处给出 `g m = J (B e m) k y`。
  - 两种情形都有 `J (B e m) k y = J (a[m]) k x`，按 `a[m]` 的定义。∎

第 2 条只断言逐点相等，因为 `g` 与 `fun m => J (a[m]) k x` 作为函数相等一般要用 `funext`。`jrec.py` 核对了整条引理，检查时关掉了证明无关性，这些证明也不用 `Acc`。

`check_fs.py` 把层当成符号树，对 $\omega^{\omega^{\omega+1}}$ 以下的 17 个记号核对了 `layS` 沿标准基本列展开（深度 6，每个极限取前 3 支）〔精确〕；这只检查定义写得对不对，不替代证明。

**“列”写法的主定理**〔推导，概要；没有逐条写出，也没有程序核对〕。把 (T4a–c) 换成关于 $\iota(l,n,x)$ 的版本，论域取 `Σ a : C, (layS a).C`，指标相等的可判定性用 (C3)，本文第 4–7 节的证明照样进行：它们只通过展开等式使用层族，引理 3.6 提供这些等式，(J1)–(J3) 换成 `sumN g` 上的同名引理，其中搬运沿 `g n = layS (λ[n])`。所以对 $\alpha\le\varepsilon_0$，“列”版的结论不需要 `Acc` 的大消去，也不需要定义的证明无关性。

## 4. 原子层引理（L1–L9 的新版本）

以下各条都〔推导，程序核对〕，Lean 草图未编译。编号沿用解释说明第 3 节。证明项在 `layers.py`、`tower.py`、`atoms.py` 中，对任意满足 (N0)–(N3) 的系统写出，这四条只作为假设出现。

### L1 可判定性与 L3 自环搬运

记号已编码成自然数，论域的指标是 `Nat`，所以指标相等的可判定性就是原来的 `natEM`，不需要新引理。若直接用树记号 `C` 作指标，用 (C3)。

Hedberg 论证对任意类型写一次即可：
```lean
theorem uip_of_em {α : Type} (em : ∀ a b : α, a = b ∨ ¬ a = b) {p q : α} (h1 h2 : p = q) : h1 = h2
```
证明是解释说明 L3 第二段的 `hf`、`hf_const`、`symm_trans_self`、`hedberg_aux`、`idx_uip`，把 `Idx` 换成 `α`，`idxEM` 换成 `em`，逐字成立：那五条只用到 `em p p`、`em p q` 和 J 规则。取 `α := Nat, Bool, C, Bool × Nat` 分别得到各处要用的唯一性。`trF_self` 由它得到；核对的就是这条路线，没有用证明无关性。

### L2 搬运与 S

`S_tr : (h : m = n) → (Ly m).S x → (Ly n).S (trF Ly h x)`，`cases h` 后是恒等。原来的 `trTy_mk` 不再需要，因为只剩一族层 `Ly`，不再有 `N`、`M`、`Ty` 之分。

### L4、L5

由引理 3.1 与 `DL := sumN Ly` 直接得到（第 3.5 节）。另记 `eqv_fst : eqv a b → a.1 = b.1`。

### L8 自然数

```lean
def toNatTy : (p : Nat) → (Ly p).C → Nat | 0, n => n | Nat.succ _, _ => 0      -- Ly 0 ≡ natL，(Ly 0).C ≡ Nat
def toNat (a : D) : Nat := toNatTy a.1 a.2
def natD (n : Nat) : D := ⟨0, n⟩
def zeroD : D := natD 0
def succD (a : D) : D := natD (Nat.succ (toNat a))          -- addD、mulD 同解释说明
def fD (f : Nat → Nat) (a : D) : D := natD (f (toNat a))    -- 多元的 f̂ 同样
def IsNat (a : D) : Prop := a.1 = 0
```
解释说明的定义等式 DF5、DF6、DF10 原样成立：`toNat (natD n) ≡ n`，`(natD n).1 ≡ 0`，`SD (natD n) ≡ True`，`toNat (succD a) ≡ succ (toNat a)`，`toNat (fD f a) ≡ f (toNat a)`。`toNat_cong`、`nat_norm`、`eqv_nat_iff` 的证明逐字相同：对指标分 `0` 与 `succ _` 两种情形，前者 `E` 就是 Lean 的 `=`，后者两边的 `toNat` 都归约到 `0`。

### 布尔条件的译式

由 `eqv_nat_iff` 与 `toNat (fD …)` 的定义等式，对任意 `k l q p : D`：
- (R1) `(Ix k)* ↔ ix (toNat k) = true`；
- (R2) `(q ≺ p)* ↔ lt (toNat q) (toNat p) = true`；
- (R3) `(Suc k)* ↔ Sc (toNat k)`，`(Lim k)* ↔ Lm (toNat k)`；`toNat (k⁻) ≡ pd (toNat k)`。

`k` 不是自然数时 `toNat k = 0`，由 (N0)，`Sc 0`、`Lm 0` 都不成立，两边都假。

### L7 层谓词

```lean
def Lv (a k : D) : Prop := IsNat k ∧ a.1 = toNat k
```
它是两个 `Nat` 等式的合取，由 `natEM` 稳定。替换：`eqv a a'`、`eqv k k'` 时 `k'.1 = k.1 = 0`，`a'.1 = a.1 = toNat k = toNat k'`（`toNat_cong`）。

### L6 属于

```lean
def mem (a b : D) : Prop := ∃ hp : Sc b.1, ∃ h : a.1 = pd b.1, dn b.1 hp b.2 (trF Ly h a.2)
```
容器在后继层 $p$，元素在层 $p^-$，再把容器读成谓词。容器不在后继层时 `mem` 为假。

- **(M0)** 对 `hp : Sc p`：`mem ⟨pd p, v⟩ ⟨p, X⟩ ↔ dn p hp X v`。证明：左到右拆出 `hp' h x`，`h : pd p = pd p`，用 `trF_self`；`hp'` 与 `hp` 是同一命题的证明。右到左取 `⟨hp, rfl, _⟩`。
- **稳定** `mem_stab`：设 `SD a`、`SD b`、`nn : ¬¬ mem a b`。`Sc b.1` 与 `a.1 = pd b.1` 由 `boolEM`、`natEM` 可判定；任一为假时 `mem a b` 为假，与 `nn` 矛盾。都为真时取其证明 `hp`、`h`，令 `x := trF Ly h a.2`。由 L2，`(Ly (pd b.1)).S x`。由 (K1) 与 `SD b`，`dn b.1 hp b.2` 满足子句 2，所以只要 `¬¬ dn b.1 hp b.2 x`；它由 `nn` 得到：`fun nx => nn (fun ⟨_, _, m⟩ => nx m)`，其中证明 `hp' h'` 与 `hp h` 属同一命题，类型相同。
- **右侧替换** `mem_right`：设 `SD a`、`mem a b`、`eqv b b'`。`cases b`、`cases b'`，拆出 `h : p = p'`，`cases h`，得 `e : (Ly p).E X X'`。由 (K2)，对 `S` 中的 `x`，`dn p hp X x ↔ dn p hp X' x`。取 `x := trF Ly h1 a.2`，`S` 由 L2。
- **左侧替换** `mem_left`：设 `SD a`、`SD a'`、`SD b`、`mem a b`、`eqv a a'`。`cases a`、`cases a'`，拆出 `h : q = q'`，`cases h`，得 `e : (Ly q).E v v'`。拆开 `mem a b` 得 `h1 : q = pd b.1`；`q` 是变量，`cases h1`。由 (K1)，`dn b.1 hp b.2` 满足子句 3：`S v → S v' → E v v' → … v → … v'`。结果是 `⟨hp, rfl, _⟩`。

### L9 项

$S,+,\cdot,\hat f$ 的译式都形如 `natD _`，所以恒在 `SD` 中；同余由 `toNat_cong` 与 `congrArg`。

标签函数先看条件是否成立，不成立时取垃圾值 `zeroD`：
```lean
def cndI (n q : Nat) : Bool := band (ix n) (band (eqb (kd n) 2) (lt q n))   -- = true ↔ Lm n ∧ lt q n = true
def iot (n : Nat) (a : D) : D :=
  Bool.rec (motive := fun b => cndI n a.1 = b → D) (fun _ => zeroD)
    (fun h => ⟨n, inj n (cndI_1 h) a.1 (cndI_2 h) a.2⟩) (cndI n a.1) rfl
def iotaD (l a : D) : D := iot (toNat l) a
```
（检查器里用只对 2 取 `true` 的判别函数代替 `eqb · 2`，两者等价。）

- **(I1)** `hp : Lm n`、`hq : lt q n = true` 时 `iot n ⟨q, v⟩ = ⟨n, inj n hp q hq v⟩`。`cndI n q = false` 时 `iot n ⟨q, v⟩ = zeroD`。证明同引理 3.4 的 `ext`：对一般的布尔值与等式证明陈述，分情形后 `rfl`。
- **`SD_iotaD`**：`SD a → SD (iotaD l a)`。对 `cndI` 分情形；真时由 (I1)(J2)，假时 `SD zeroD`。
- **`iotaD_cong`**：`eqv l l' → eqv a a' → eqv (iotaD l a) (iotaD l' a')`。由 `toNat_cong` 把 `toNat l'` 改写成 `n := toNat l`。`cases a`、`cases a'`，拆出 `h : q = q'`，`cases h`，得 `e : (Ly q).E v v'`。对 `cndI n q` 分情形。真：由 (I1)，要证 `eqv ⟨n, inj … v⟩ ⟨n, inj … v'⟩`，取 `⟨rfl, (J3).2 ⟨rfl, e⟩⟩`。假：两边都是 `zeroD`。

解释说明的 $\iota$ 不看第一个参数；这里要看，因为同一个 $x$ 在每个极限层 $l\succ k$ 中各有一个标签。同余因此多一步 `toNat l = toNat l'`。

## 5. 翻译与逻辑

### 5.1 翻译

翻译 $\varphi\mapsto\varphi^*$ 与解释说明第 4 节相同：$\in\mapsto$ `mem`，$=\mapsto$ `eqv`，$\mathrm{Lv}\mapsto$ `Lv`，$\bot,\wedge,\to$ 不变，$A\vee B\mapsto\neg(\neg A^*\wedge\neg B^*)$，$\forall x\,A\mapsto$ `∀ x : D, SD x → A*`，$\exists x\,A\mapsto$ `¬ ∀ x : D, SD x → ¬A*`。项：$\iota(t,u)\mapsto$ `iotaD ⟦t⟧ ⟦u⟧`，$\hat f(\bar t)\mapsto$ `natD (f (toNat ⟦t₁⟧) …)`。

解释说明第 5、6 节的引理 A（稳定）、B（替换）、C（代换）、D（项）与定理 S（逻辑可靠性）只通过原子的稳定与替换、项的 `TermOK` 使用解释，所以对新的塔照样成立〔推导〕。唯一的改动是 `termOK_iota` 用两个参数的同余 `iotaD_cong`，并对每个 $\hat f$ 加一条与 `termOK_add` 同形的组合子。

那里的引理是“对每条公式各写一份证明”，对公式的归纳在 L0 之外进行，没有机械化。所以本文把整个逻辑再写一遍，放进 L0 内部：公式、代入、推导都是归纳类型，归纳在 L0 之内进行。这样还得到更强的结论：**一个**闭项处理全部推导。

### 5.2 内部写法

```lean
-- 未编译。变元用 de Bruijn 编号，环境是 ρ : Nat → D
inductive Tm | var (n : Nat) | cn (n : Nat) | f1 (f : Nat → Nat) (t : Tm)
  | f2 (f : Nat → Nat → Nat) (t u : Tm) | io (t u : Tm)
inductive Fm | bot | eq (t u : Tm) | mem (t u : Tm) | lv (t u : Tm)
  | and (a b : Fm) | or (a b : Fm) | imp (a b : Fm) | all (a : Fm) | ex (a : Fm)
def val (ρ : Nat → D) : Tm → D
  | .var n => ρ n | .cn n => natD n | .f1 f t => natD (f (toNat (val ρ t)))
  | .f2 f t u => natD (f (toNat (val ρ t)) (toNat (val ρ u))) | .io t u => iotaD (val ρ t) (val ρ u)
def cons (x : D) (ρ : Nat → D) : Nat → D | 0 => x | n+1 => ρ n
def Sat : Fm → (Nat → D) → Prop
  | .bot, _ => False
  | .eq t u, ρ => eqv (val ρ t) (val ρ u) | .mem t u, ρ => mem (val ρ t) (val ρ u) | .lv t u, ρ => Lv (val ρ t) (val ρ u)
  | .and a b, ρ => Sat a ρ ∧ Sat b ρ | .imp a b, ρ => Sat a ρ → Sat b ρ
  | .or a b, ρ => ¬ (¬ Sat a ρ ∧ ¬ Sat b ρ)
  | .all a, ρ => ∀ x, SD x → Sat a (cons x ρ) | .ex a, ρ => ¬ ∀ x, SD x → ¬ Sat a (cons x ρ)
def Tm.sub (σ : Nat → Tm) : Tm → Tm            -- 逐个构造子，.var n => σ n
def up (σ : Nat → Tm) : Nat → Tm | 0 => .var 0 | n+1 => (σ n).sub (fun k => .var (k+1))
def Fm.sub : Fm → (Nat → Tm) → Fm              -- .all a, σ => .all (a.sub (up σ))，.ex 相同，其余逐个构造子
```
`Sat` 是对公式的结构递归，值在 `(Nat → D) → Prop : Type`。语法里每个数都有一个常元 `.cn n`，理论只用 `.cn 0`：$0$ 的代码是 `.cn 0`，$St$ 的代码是 `.f1 Nat.succ t`，所以缩写 $1$、$2$ 的代码就是 `S0`、`SS0` 的代码。函数符号直接取 L0 的函数，所以一套语法同时覆盖一切 $\mathcal F$。元数大于 2 的 $\hat f$ 经配对化为二元：$\hat f(s,t,u)$ 写成 `f2 g (f2 pair s t) u`，`g (pair a b) c = f a b c` 在 L0 中可证。`A[t]` 记把变元 0 换成 `t`、其余编号减 1，`A↑` 记全部编号加 1。

记 `OK ρ := ∀ n, SD (ρ n)`，`ρ ~ ρ' := ∀ n, eqv (ρ n) (ρ' n)`，`Sound a := ∀ ρ, OK ρ → Sat a ρ`。

**引理 5.2**〔推导，程序核对：`logic.py`〕。
- (D) `OK ρ → SD (val ρ t)`；`ρ ~ ρ' → eqv (val ρ t) (val ρ' t)`。
- (A) `OK ρ → ¬¬ Sat a ρ → Sat a ρ`。
- (B) `OK ρ → OK ρ' → ρ ~ ρ' → Sat a ρ → Sat a ρ'`。
- (C) `OK ρ → (Sat (a.sub σ) ρ ↔ Sat a (fun n => val ρ (σ n)))`。

证明。(D) 对 `t` 归纳，用 `SD_iotaD`、`iotaD_cong`、`toNat_cong`。(A)(B) 对 `a` 归纳，原子用第 4 节的稳定与替换；`or`、`ex` 的译式是否定，稳定是自动的；(B) 的 `imp` 要把 `ρ ~ ρ'` 反过来用一次。(C) 对 `a` 归纳。项的部分是 Lean 等式。量词的部分要比较环境 `fun n => val (cons x ρ) (up σ n)` 与 `cons x (fun n => val ρ (σ n))`。它们只是逐点相等，不用 `funext` 就不能说它们相等；但逐点的 `eqv` 已经够用引理 B。∎

**演算。** 归纳谓词 `Pf (Ax : Fm → Prop) : Fm → Prop`，构造子就是第 1.2 节的 (A1)–(A10)、(Q1)(Q2)、(E1)(E2)、(MP)、(G∀)、(G∃) 和“`Ax a → Pf Ax a`”。带变元条件的几条写成
$$\forall A\to A[t],\quad A[t]\to\exists A,\quad s=t\to(A[s]\to A[t]),\qquad\frac{B{\uparrow}\to A}{B\to\forall A},\qquad\frac{A\to B{\uparrow}}{\exists A\to B}.$$
“$x$ 不在 $B$ 中自由出现”就是“前提里出现的是 `B↑`”。

**定理 S（内部形式）**〔推导，程序核对：`logic2.py`〕。若 `∀ a, Ax a → Sound a`，则 `Pf Ax a → Sound a`。

证明。对推导归纳。(A8)(A10)(G∃) 用引理 A；(Q1)(Q2)(E2)(G∀)(G∃) 用引理 C，其中 (E2) 再用引理 B，环境取 `cons (val ρ s) ρ ~ cons (val ρ t) ρ`。其余是命题逻辑。∎

**公理。** 归纳谓词 `AxT 𝔑 Ar : Fm → Prop` 列出第 1.3 节的 (T0)–(T8)、“$\hat f$ 把自然数送到自然数”（对一切 `f`）和 `Ar a → AxT 𝔑 Ar a`，`Ar : Fm → Prop` 是参数。模式 (T5)(T7)(T8) 对每个 `a : Fm` 各一条，参数是 `a` 的其余自由变元。(T5) 中的 $\varphi$ 是 `a.sub s5`，`s5` 把变元 $x,l,\bar p$ 送到上下文 $x,X,l,\bar p$ 中的同名变元，跳过 $X$，所以“$X$ 不在 $\varphi$ 中自由出现”自动成立。

**代码与第 1 节的写法逐条相同**〔精确：`statements.py`〕。这个程序由独立复核者另写：它照第 1.2、1.3 节的正文写出带名字的公理与规则，用自己的编码器转成代码，再与 `AxT`、`Pf` 的构造子比较。11 条闭公理和 $\Phi$ 全部相同；(T5)(T7)(T8) 各取 400 个随机公式，(Q1)(Q2)(E2)(G∀)(G∃) 各取 500 组随机实例，没有一处不同。四种故意写错的写法都被发现，其中一种是把数字写成独立的常元；那样写为什么会使引理 5.3 失效，见第 12.4 节。

**定理 A（内部形式）**〔推导，程序核对：`logic3.py`〕。对每个层记号系统 $\mathfrak N$，L0 证明：对一切 `Ar`，若 `∀ a, Ar a → Sound a`，则
```lean
∀ a, Pf (AxT 𝔑 Ar) a → Sound a          -- 每条定理的译式成立
¬ Pf (AxT 𝔑 Ar) .bot                    -- T_𝔑 相容
```
证明。公理的可靠性就是第 6 节。译式由 `Sat` 展开得到，与第 6 节的陈述定义相等；模式的三条再用引理 A、B 提供 `F` 的稳定与替换，用引理 C 处理 `a.sub s5` 等代入。∎

### 5.3 从带名字的推导到 `Pf`

第 1 节的理论用带名字的变元写。两种写法之间的过渡没有程序核对，证明如下〔推导〕。

设 $\sigma$ 把每个名字送到一个 `Tm`。令 $x^\sigma=\sigma(x)$，$(\forall x\,A)^\sigma=$ `.all` $(A^{\sigma[x]})$，其中 $\sigma[x](x)=$ `.var 0`，$\sigma[x](y)=\sigma(y){\uparrow}$（$y\ne x$）；$\exists$ 相同，其余逐个构造子。

**引理 5.3。** 若 $T_{\mathfrak N}\vdash\varphi$（第 1.2 节的演算），则对每个 $\sigma$，可以写出 `Pf (AxT 𝔑 Ar)` $(\varphi^\sigma)$ 的闭证明。

证明。先证两条恒等式：
(i) 若 $x$ 不在 $B$ 中自由出现，则 $B^{\sigma[x]}=(B^\sigma){\uparrow}$。
(ii) 若 $t$ 对 $A$ 中的 $x$ 可代入，则 $(A[t/x])^\sigma=(A^{\sigma[x]})[t^\sigma]$。

对 `s : Nat → Tm`，令 $(\sigma;s)(y):=$ `(σ y).sub s`。对 $A$ 归纳得 `(A^σ).sub s` $=A^{\sigma;s}$：量词情形要比较 $\sigma[x];$ `up s` 与 $(\sigma;s)[x]$，在 $x$ 处都是 `.var 0`，在 $y\ne x$ 处都是 `(σ y).sub s` 的移位，因为项里没有绑定变元。又 $A^\sigma$ 只依赖 $\sigma$ 在 $A$ 的自由变元上的值。所以 (i)：$\sigma[x]$ 与 $\sigma;{\uparrow}$ 在 $y\ne x$ 处相同。(ii)：对 $A$ 归纳，左边是 $A^{\sigma(x:=t^\sigma)}$（经过量词 $\forall y$ 时，可代入保证 $y$ 不在 $t$ 中，用 (i) 的项的情形）；右边是 $A^{\sigma[x];[t^\sigma]}$，两个赋值在每个名字上相同。

对推导的长度归纳，命题对一切 $\sigma$ 同时成立。
- (A1)–(A10)、(E1)、(MP) 直接用同名构造子。(Q1)(Q2)(E2) 用 (ii)。
- (G∀)。对前提 $B\to A$ 用归纳假设，赋值取 $\sigma[x]$，由 (i) 得 $(B^\sigma){\uparrow}\to A^{\sigma[x]}$ 的推导，再用构造子。(G∃) 相同。
- 非逻辑公理是全称闭包。先对开公式用 `AxT` 的构造子，自由变元按 $x,l,\bar p$ 的次序编号。这里要求第 1.3 节的公理与构造子的代码是同一个公式，连 $1$、$2$ 的写法也相同；第 5.2 节的比较核对的就是这一点。再逐个加全称量词：由 `Pf A` 与 (A1) 得 $\top\to A$，$\top:=\bot\to\bot$，$\top{\uparrow}=\top$；由 (G∀) 得 $\top\to\forall A$；由 (A9) 与 (MP) 得 $\forall A$。闭公式的代码不依赖 $\sigma$。(T5) 的代码已经把 $l$ 约束在公式里，只留参数 $\bar p$ 自由，所以这样得到的次序是 $\forall\bar p\,\forall^{\mathrm n}l$；第 1.3 节写的是 $\forall^{\mathrm n}l\,\forall\bar p$，两者由 (Q1) 与 (G∀) 互推。

一个推导只用到 $\mathrm{Ar}$ 的有限多条 $A_1,\dots,A_k$。取 `Ar a := a = ⌜A₁⌝ ∨ … ∨ a = ⌜A_k⌝`，它的可靠性由各条译式的闭证明和分情形得到。∎

## 6. 非逻辑公理的译式

全部〔推导，程序核对〕，Lean 草图未编译。记 $n:=$ `toNat l`。`axioms.py` 对任意满足 (N0)–(N3) 的系统写出了 (T0)–(T4c) 和 (T6) 的译式，以及 (T5)、(T7)、(T8) 对任意谓词 `F : D → Prop` 的形式，全部通过。(T5) 另要 `F` 稳定并满足替换，这两条由引理 A、B 提供。`logic3.py` 再把这些陈述与第 5.2 节的公式代码对上：`Sat ⌜公理⌝ ρ` 展开后与它们定义相等。

### 6.1 (T0)(T1)

- **(T0)** 设 `h : Lv x k`。`Nat(k)*` 是 `⟨rfl, h.1⟩`。`Ix(k)*`：由 (R1) 要证 `ix (toNat k) = true`。由 `boolEM`，若它是 `false`，因为 `x.1 = toNat k`，由 (U3) `Ly x.1 = emptyL`，把 `x.2` 沿它搬运得到 `Empty` 的元素，矛盾。
- **(T1a)** 取 `k := natD x.1`，`Lv x k` 是 `⟨rfl, rfl⟩`。
- **(T1b)** `toNat k = x.1 = toNat k'`，由 `eqv_nat_iff` 得 `eqv k k'`。

解释说明的 (T1c)（两座塔不相交）不再需要：现在只有一族层，它是 (T1b) 的特例。

### 6.2 (T2) 与 (Ar)

(T2a–c) 的证明与解释说明第 7.3 节相同，因为自然数部分的定义等式没有变。$\mathrm{Nat}(\hat f(\bar n))$ 是 `⟨rfl, rfl⟩`。(Ar) 的译式按 $\mathrm{Ar}$ 的规定在 L0 中可证。若 $\mathrm{Ar}$ 含 $\hat f$ 的递归方程，而 `f` 就是用同一递归定义的，则两边的译式定义相等，用 `eqv_refl _`。

### 6.3 (T3)

设 `mem x X`，拆出 `⟨hp, h, _⟩`，`hp : Sc X.1`，`h : x.1 = pd X.1`。取 `k := natD X.1`。
- `(Suc k)*`：由 (R3)，`toNat k ≡ X.1`，即 `hp`。
- `Lv X k`：`⟨rfl, rfl⟩`。
- `Lv x (k⁻)`：`toNat (k⁻) ≡ pd X.1`，所以是 `⟨rfl, h⟩`。

### 6.4 (T4)

- **(T4a)** 前提给出 `hp : Lm n`（R3）、`IsNat l`、`x.1 = toNat k`、`lt (toNat k) n = true`。`cases x`，`x = ⟨q, v⟩`，`q = toNat k`，所以 `hq : lt q n = true`。由 (I1)，`iotaD l x = ⟨n, inj n hp q hq v⟩`，`Lv` 是 `⟨hl, rfl⟩`。
- **(T4b)** 前提给出 `hp : Lm n`、`y = ⟨p, z⟩`、`p = n`；`p` 是变量，代换。由 (J1)，`z = inj n hp q hq v`，代换（(J1) 的存在在 `Prop` 中，目标也在 `Prop` 中，可以消去）。取 `k := natD q`，`x := ⟨q, v⟩`。`SD x`：由 (J2) 与 `SD y`。`k ≺ l`：(R2) 与 `hq`。`Lv x k`：`⟨rfl, rfl⟩`。`y = ι(l,x)`：由 (I1) 改写后 `eqv_refl _`。
- **(T4c)** 前提给出 `hp : Lm n`，`x = ⟨q, v⟩`、`x' = ⟨q', v'⟩`，`hq`、`hq'`，以及 `e : eqv (iotaD l x) (iotaD l x')`。由 (I1) 改写，`e : eqv ⟨n, inj n hp q hq v⟩ ⟨n, inj n hp q' hq' v'⟩`。拆出 `⟨h0, e0⟩`，`h0 : n = n`，用 `trF_self` 去掉搬运，得 `(Ly n).E (inj … v) (inj … v')`。由 (J3) 得 `eqv ⟨q, v⟩ ⟨q', v'⟩`，即所求。

### 6.5 (T5) 概括

```lean
noncomputable def compD (p : Nat) (hp : Sc p) (F : D → Prop) : D :=
  ⟨p, up p hp (fun v => (Ly (pd p)).S v ∧ F ⟨pd p, v⟩)⟩
theorem compD_SD (p hp) (F : D → Prop) (hst : ∀ a, SD a → ¬¬ F a → F a)
    (hrep : ∀ a b, SD a → SD b → eqv a b → F a → F b) : SD (compD p hp F)
theorem compD_mem (p hp F) (a : D) : mem a (compD p hp F) ↔ a.1 = pd p ∧ SD a ∧ F a
```
- **类型。** `F ⟨pd p, v⟩` 是 `Prop`，里面可以有对整个 `D` 的量词，包括比 `p` 更高的一切层。`Prop` 非直谓保证它良类型。这与塔的长度无关。
- **`compD_SD`。** 由 (K1) 与 (K3)，要证 `P := fun v => (Ly (pd p)).S v ∧ F ⟨pd p, v⟩` 满足三个子句。子句 1 取第一分量。子句 2 用 `hst`。子句 3 用 `hrep`，其中 `eqv ⟨pd p, v⟩ ⟨pd p, w⟩` 是 `⟨rfl, e⟩`。论证与解释说明第 7.6 节相同。
- **`compD_mem`。** `cases a`。左到右：拆出 `h : q = pd p`，代换，由 (M0) 与 (K3) 得 `P v`。右到左相反。
- **(T5)。** 由前提得 `hp : Sc n`。见证是 `compD n hp (fun a => φ*(x ↦ a, l ↦ l, p̄))`，`hst`、`hrep` 是引理 A、B 的实例。`Lv (compD …) l` 是 `⟨hl, rfl⟩`。`mem x X ↔ Lv x (l⁻) ∧ φ*`：由 `compD_mem`，`toNat (l⁻) ≡ pd n`，`SD x` 已知。

### 6.6 (T6) 外延

前提给出 `hp : Sc n`，`X = ⟨p, F⟩`、`Y = ⟨p', G⟩`，`p = n`、`p' = n`，代换。取 `⟨rfl, _⟩`，由 (K2) 要证：对 `S` 中的 `v : (Ly (pd n)).C`，`dn n hp F v ↔ dn n hp G v`。令 `z := ⟨pd n, v⟩`，`SD z` 就是 `S v`。由 (M0)，两边分别等价于 `mem z X`、`mem z Y`，由假设等价。结论是 `eqv`，不是 Lean 的 `F = G`，所以不用 `funext`、`propext`。

### 6.7 (T7)

与解释说明第 7.8 节相同（动机 `fun m => P (natD m)`，最后沿 `nat_norm` 改写）。

### 6.8 (T8) 沿记号的超限归纳

```lean
theorem T8 (P : D → Prop)
    (hs : ∀ p, SD p → Lv p zeroD → (∀ q, SD q → Lv q zeroD → PrecStar q p → P q) → P p) :
    ∀ p, SD p → Lv p zeroD → P p := by
  have key : ∀ m : Nat, Acc Rn m → P (natD m) := fun m hm =>
    Acc.rec (motive := fun m _ => P (natD m))
      (fun m _ ih => hs (natD m) trivial ⟨rfl, rfl⟩ (fun q _ hq hlt => ?_)) hm
  intro p _ hp; exact (nat_norm p hp.2).symm ▸ key (toNat p) (wf _)
```
占位 `?_` 要 `P q`。`PrecStar` 是 $q\prec p$ 的译式。由 (R2)，`lt (toNat q) m = true`，所以 `ih (toNat q) _ : P (natD (toNat q))`，沿 `nat_norm q` 改写成 `P q`。这里的 `Acc.rec` 消去到 `Prop`，不是大消去。`P` 任意，不要求稳定或替换。

### 6.9 小结

**定理 6**〔推导，程序核对〕。对每个层记号系统 $\mathfrak N$ 与每个满足第 1.2 节要求的 $\mathrm{Ar}$，$T_{\mathfrak N}$ 的每条公理的译式（带上下文 `v̄ : D`、`SD v̄`）在 L0 中有闭证明。因此（定理 S）$T_{\mathfrak N}$ 的每条定理的译式在 L0 中有闭证明。

**推论（相容性）。** $\bot^*=$ `False`。所以若 L0 相容（没有 `False` 的闭项），则 $T_{\mathfrak N}$ 相容。按第 5.2 节的内部形式，结论更强：L0 自己证明 `¬ Pf (AxT 𝔑 Ar) .bot`〔推导，程序核对〕。

## 7. 末步与可表示性

$\Phi$ 取解释说明第 9.1 节的写法，只把 $\mathrm{Set}_1(X):\equiv\mathrm{Lv}_0(X,1)$ 改成 $\mathrm{Set}_1(X):\equiv\mathrm{Lv}(X,1)$。由 (N3)，层 1 是自然数集合的层。$\Phi$ 不用更高的层，也不用 $\hat f$。

解释说明第 9 节与塔有关的只有三处：

1. **层 1 的特殊对象 `X0 G`。** 改成概括见证的特例：
   ```lean
   noncomputable def X0 (G : Nat → Nat) : D := compD 1 hp1 (fun a => ¬¬ ∃ u, toNat a = pr u (G u))
   ```
   `hp1 : Sc 1` 来自 (N3)。`hst` 是 $\neg\neg\neg\neg Q\to\neg\neg Q$，`hrep` 由 `toNat_cong`，所以 `X0_SD` 由 `compD_SD` 得到。`mem_X0 : mem (natD c) (X0 G) ↔ ¬¬ ∃ u, c = pr u (G u)` 由 `compD_mem`、`(natD c).1 ≡ 0`、`pd 1 = 0`、`toNat (natD c) ≡ c` 得到。
2. **`Lv0 X (succD zeroD)`** 改成 `Lv X (succD zeroD)`。`Lv (X0 G) (succD zeroD)` 是 `⟨rfl, rfl⟩`。
3. **`Lv0 k zeroD`** 改成 `Lv k zeroD`，它与 `IsNat k` 互推。

那里的其余部分（第 9.3–9.7 节的 `Nat` 引理表、`le_repr`、`dvd_repr`、通用模板、五个实例、`cm_repr`、`R_fwd`、`R_bwd`）只涉及自然数和对层 1 对象的 `mem`，通过 `mem_X0` 与 `Step*` 的展开使用它们，论证不变。同目录的 [`rh-sentence-zero-axiom-interpretation-review.md`](rh-sentence-zero-axiom-interpretation-review.md) 第 2.6、3.3 节补写的归纳动机也同样适用。末步 `final` 不变：由 `hΦ : Φ*` 得 `∀ m, Rψ m = true`。

这些内容对新的塔全部重写成了证明项，并与第 5.2 节的公式代码接上。“`Rψ` 与书中谓词的对应”（解释说明第 9.2 节）不属于 L0 中的证明，本文没有重做。令 `PHI : Fm` 是 $\Phi$ 的代码，`ρ₀ := fun _ => zeroD`。

**定理 7**〔推导，程序核对〕。对每个层记号系统，L0 证明
```lean
Sat PHI ρ₀ ↔ ∀ m : Nat, Rψ m = true
```
从左到右是可表示性的正方向 `R_fwd` 加末步。从右到左是 `R_bwd`；主定理不用它，它说明代码 `PHI` 没有写得过强。

**前提也可以写成 $\Phi_{\mathrm{ar}}$**〔推导，另由程序核对〕。$\Phi_{\mathrm{ar}}$ 是只用 $0,S,+,\cdot$ 和自然数量词的写法。同目录的 [`rh-sentence-arithmetic-interface.md`](rh-sentence-arithmetic-interface.md) 证明 $\mathcal T\vdash\Phi\leftrightarrow\Phi_{\mathrm{ar}}^{\mathrm{Nat}}$。用 $T_{\mathfrak N}$ 自己的公理重做，两个方向要求不同：

- **从 $\Phi_{\mathrm{ar}}^{\mathrm{Nat}}$ 推出 $\Phi$** 只用 (T2) 与 (T7)，不用概括，也不用 (N3)。$\Phi$ 里的 $\mathrm{Gr}$ 说“每个含初值、对步骤封闭的层 1 集合都含 $(k,y)$”；手里有用自然数编码的有限序列，沿它归纳即可。所以对每个层记号系统 $\mathfrak N$ 和每个允许的 $\mathrm{Ar}$，定理 A 的前提都可以换成 $T_{\mathfrak N}\vdash\Phi_{\mathrm{ar}}^{\mathrm{Nat}}$。
- **反方向**另用 (T5) 在 $l:=1$ 处的实例，它需要 $\mathrm{Suc}(1)$ 与 $1^-=0$。$\mathrm{Ar}$ 含 (N3) 时，$T_{\mathfrak N}\vdash\Phi\leftrightarrow\Phi_{\mathrm{ar}}^{\mathrm{Nat}}$。定理 A 不用这个方向。

核对用的程序由独立复核者写出，公式与引理取自上面那份说明的检查目录〔精确〕。`oneway.py` 在 $T_{\mathfrak N}$ 的自然演绎里检查两条推导：前一个方向 2611 个结点，其中没有 (T5)，没有 (N3)；等价式用到 (T5) 五次，层号都是 $S0$。`hil_T.py` 把它们展开成第 1.2 节的演算，分别是 67569 行和 623070 行，末行就是所要的闭公式；另写的逐行检查没有发现不符。`neg.py` 的六种误用全部被拒绝。`cmp_code.py` 核对这里的 $\Phi$ 与代码 `PHI` 逐结点相同。余下的手工步骤只有引理 5.3，与前提写成 $\Phi$ 时一样。

程序的分工：`rpsi.py` 照解释说明第 9.1 节写出 `Rψ`，并用检查器的归约算了 124 个小值，与直接计算一致〔精确〕；`arith.py` 是自然数引理和配对单射 P1；`phi.py` 用同一份写法同时生成 `PHI` 和它的译式，两者定义相等由检查器判定，并证明五个实例的正方向；`phi2.py` 是 `R_fwd`、末步和端到端的主定理；`phi3.py` 是反方向和定理 7。

## 8. 逐条对照表

“照搬”指论证不改，只改名（`Lv0` → `Lv` 等），不指文字逐字相同。属于 L0 的部分都为新的塔重写成证明项并核对过。

| 解释说明的部分 | 处理 | 位置 |
| --- | --- | --- |
| §1.2 演算 | 照搬 | 第 1.2 节 |
| §1.3 公理 | (T1c) 去掉；(T3)(T4)(T5)(T6) 改写；加 (T8)、(Ar) | 第 1.3 节 |
| §2 层 `N`、`M`、`Ty` | **换成** `SEL` 的运算与一次 `Acc` 递归 | 第 3.1–3.4 节，新证 |
| DF1–DF4、DF7–DF9（层的定义等式） | **改成命题等式** (U1)–(U3)、(K1)–(K3)、(J1)–(J3)、(I1) | 第 3.4、3.5、4 节，新证 |
| DF5、DF6、DF10（自然数的定义等式） | 照搬 | 第 4 节 L8 |
| L1 可判定相等 | `natEM`、`boolEM` 照搬；`idxEM` 不再需要；树记号用 (C3)，新证 | 第 2.2、4 节 |
| L2 搬运 | `S_tr` 照搬；`trTy_mk` 不再需要 | 第 4 节 |
| L3 自环搬运 | 照搬，Hedberg 写成对任意类型的一条 | 第 4 节 |
| L4 各层的 `E` | **改成** 对 `powL`、`sumN` 的封闭 | 引理 3.1，新证 |
| L5 `eqv` | 是 `sumN Ly` 的特例 | 第 3.5 节 |
| L6 `mem` 的稳定与替换 | **要改**：先看容器是否在后继层，再经 `dn` 读出 | 第 4 节，新证 |
| L7 `Lv` | 照搬（一个谓词代替两个） | 第 4 节 |
| L8 自然数 | 照搬 | 第 4 节 |
| L9 项 | $S,+,\cdot$ 照搬；$\iota$ **要改** | 第 4 节，新证 |
| §4 翻译，§5 引理 A–D，§6 定理 S | 照搬（`termOK_iota` 用两个参数的同余）；另写成 L0 内部的形式，新证 | 第 5 节 |
| T0 | 加 $\mathrm{Ix}(k)$，用空层 | 第 6.1 节，新证 |
| T1a、T1b | 照搬 | 第 6.1 节 |
| T2a–c | 照搬 | 第 6.2 节 |
| T3 | 要改，更短 | 第 6.3 节，新证 |
| T4a–c | **要改**，归结为 (J1)–(J3) | 第 6.4 节，新证 |
| T5、T6 | 结构相同，经 `up`、`dn` | 第 6.5、6.6 节，新证 |
| T7 | 照搬 | 第 6.7 节 |
| T8 | 新增 | 第 6.8 节，新证 |
| §8 末步 | 照搬 | 第 7 节 |
| §9 可表示性 | 只改 `X0`、`X0_SD`、`mem_X0`；其余照搬，并重写成证明项核对 | 第 7 节 |
| §10 元理论（变换原始递归、PRA 可证） | 照搬；多一个固定的 (N0)–(N3) 证明作为常量 | — |

**哪些地方要靠内核判断定义等式。** 层的展开只通过命题等式 `lay_eq` 使用，`Acc.rec` 的 ι 归约只在证明 `lay_eqg` 时用一步（第 3.3 节）。其余要内核判断的是自然数部分、`SEL` 各运算的投影，以及 `cases` 之后的 `rfl`。这些定义等式在两个检查器里都通过；在 Lean 中是否同样通过，要实际编译才能确定。

## 9. 超过 $\varepsilon_0$

$\varepsilon_0$ 本身不是界限：主定理对一切满足 (N0)–(N3) 的记号系统成立，命题 2.6、2.7 已经给出超过 $\varepsilon_0$ 的例子。本节处理三个更进一步的问题：不用可判定的记号、用更高的宇宙、加替换公理。

### 9.1 用树序数作指标

```lean
inductive O : Type | z : O | s (o : O) : O | lim (f : Nat → O) : O
noncomputable def layO : O → SEL
  | O.z => natL | O.s o => powL (layO o) | O.lim f => sumN (fun n => layO (f n))
```
这是对 `O` 的结构递归（动机 `fun _ => SEL`，在 `Type 1`），展开等式都是定义等式。`O : Type`，所以 `Σ o : O, (layO o).C : Type`。

#### 证明在哪里断掉

先看每一层：每个 `layO o` 都是 `SEL`，四条性质齐全，因为极限层的指标仍是 `Nat`。**层本身没有问题，问题只在论域。** 论域是以 `O` 为指标的和；引理 3.1 的四条里，自反、对称、传递只用 `cases`，对任何指标类型都成立；**稳定**一条要从 `¬¬ (o = o')` 得到 `o = o'`。

| 位置 | 证明还在不在 | 原因 |
| --- | --- | --- |
| `eqv` 的稳定（引理 A 的 $=$ 情形） | **证明断掉** | 要 `¬¬ (o = o') → o = o'` |
| `mem` 的稳定（引理 A 的 $\in$ 情形） | **证明断掉** | 同上，元素的指标与 $p^-$ 比较 |
| `Lv` 的稳定 | **证明断掉** | 同上 |
| 自环搬运 `trF_self` | 还在 | 由定义的证明无关性成立；Hedberg 路线不可用，因为它要可判定或稳定的相等 |
| 层的唯一性 (T1b) | 还在 | `x.1 = o`、`x.1 = o'` 直接给出 `o = o'` |
| 引理 B、T3–T8 | 还在 | 不用指标的可判定性 |

**为什么证不出 `O` 上的 Lean 等式稳定**〔推导〕。下面两条说明通常的证明断在哪里，以及更强的可判定性会推出什么。它们没有证明 L0 中绝对得不到稳定性〔未证〕。
- **只有极限情形有困难。** `¬¬ (lim f = lim g)` 给出对每个 `n`，`¬¬ (f n = g n)`，由归纳假设 `f n = g n`；但由逐点相等得到 `f = g` 就是 `funext`，L0 没有它。加上 `funext`，对 `o` 归纳就证明 `O` 的相等稳定，这时全部证明成立（`sumN` 的稳定只需要指标相等稳定，不需要可判定）。`funext` 在 Lean 4 中由 `Quot.sound` 推出〔只凭记忆〕，不在 L0 中。
- **可判定更强。** 设 `funext` 与 `∀ o o' : O, o = o' ∨ ¬ o = o'`。对 `f : Nat → Bool` 比较 `lim (fun n => cond (f n) (s z) z)` 与 `lim (fun _ => z)`，就得到 `(∀ n, f n = false) ∨ ¬ (∀ n, f n = false)`。这是有限全知原理的弱形式，构造性系统不证明它〔只凭记忆〕。

#### 修复：把指标的相等换成集合体关系

```lean
def eqO : O → O → Prop                                    -- 对第一个参数结构递归
  | O.z, O.z => True | O.s o, O.s o' => eqO o o' | O.lim f, O.lim g => ∀ n, eqO (f n) (g n) | _, _ => False
```
`eqO` 自反、对称、传递、稳定，都对第一个参数归纳得到（`False` 稳定，稳定命题的全称稳定），不用公理。困难转到搬运：`eqO o o'` 时 `(layO o).C` 与 `(layO o').C` 不再是同一类型，要明写来回的映射。

```lean
def T : (o o' : O) → eqO o o' → ((layO o).C → (layO o').C) × ((layO o').C → (layO o).C)
  | O.z, O.z, _ => (id, id)
  | O.s o, O.s o', h => (fun X y => (layO o').S y ∧ X ((T o o' h).2 y),
                         fun Y x => (layO o).S x ∧ Y ((T o o' h).1 x))
  | O.lim f, O.lim g, h => (fun a => ⟨a.1, (T (f a.1) (g a.1) (h a.1)).1 a.2⟩,
                            fun b => ⟨b.1, (T (f b.1) (g b.1) (h b.1)).2 b.2⟩)
  | _, _, h => False.elim h                                -- 其余情形 h : False
```
记 $u=(T\,o\,o'\,h).1$，$v=(T\,o\,o'\,h).2$。

**引理 9.1**〔推导，程序核对〕。对一切 `o o' o''`：
1. `S x → S (u x)`，`S y → S (v y)`；
2. 在 `S` 上 $u$、$v$ 保持 `E`；
3. `S x → E (v (u x)) x`，`S y → E (u (v y)) y`；
4. `S x → E (u_{oo''} x) (u_{o'o''} (u_{oo'} x))`，`S y → E (v_{oo''} y) (v_{oo'} (v_{o'o''} y))`；
5. `S x → E (u_{oo} x) x`，`S y → E (v_{oo} y) y`；
6. `S y → E (v_{oo'} y) (u_{o'o} y)`。

证明。1–3 对 `o` 同时归纳。`z`：平凡。极限：逐个分量用归纳假设。后继：设 $(u,v)$ 是下一层的映射，`X` 满足三个子句。
- 1：`U X := fun y => S y ∧ X (v y)`。子句 1 取第一分量。子句 2：`S y` 时 `¬¬ X (v y)`，由归纳假设 `S (v y)`，用 `X` 的子句 2。子句 3：`S y`、`S y'`、`E y y'` 时由归纳假设 `E (v y) (v y')`，用 `X` 的子句 3。
- 2：`E X X'` 指对 `S` 中的 `x`，`X x ↔ X' x`；取 `x := v y`。
- 3：`V (U X) x` 是 `S x ∧ S (u x) ∧ X (v (u x))`；`S x` 时，由归纳假设 `E (v (u x)) x` 与 `X` 的子句 3，它等价于 `X x`。

4、5 同样对 `o` 归纳，两句同时证：后继情形的前一句要下一层的后一句，反之亦然。6：令 `x := v_{oo'} y`；由 3，`E (u_{oo'} x) y`；由 2，`E (u_{o'o} (u_{oo'} x)) (u_{o'o} y)`；由 4、5，左边与 `x` 等同。∎

于是定义
```lean
def eqv' (a b : Σ o : O, (layO o).C) : Prop := ∃ h : eqO a.1 b.1, (layO b.1).E ((T a.1 b.1 h).1 a.2) b.2
-- mem' a ⟨O.s o, X⟩ := ∃ h : eqO a.1 o, X ((T a.1 o h).1 a.2)；其余容器为 False
```
**定理 9.1**〔推导；`eqv'`、`mem'` 的各条程序核对〕。在 `SD` 上，`eqv'` 自反（5）、对称（2、3、6）、传递（2、4）、稳定（`eqO` 稳定，`E` 在 `S` 上稳定，1）。`mem'` 稳定（同理，加上子句 2），对左侧替换（2、4 与子句 3）和右侧替换（1、3、4 与子句 3）封闭。所以引理 A、B 与定理 S 照样成立；只是 `eqv'` 的自反、对称、传递现在要求元素在 `SD` 中，而引理 B 与 (E1) 用到它们的地方都有 `SD`。

右侧替换写出来是：设 `a` 属于 `⟨s o, X⟩`，即 `X (u_{ao} a.2)`；`⟨s o, X⟩` 与 `⟨s o', X'⟩` 相等指对 `S` 中的 `y`，`X' y ↔ X (v_{oo'} y)`。取 `y := u_{ao'} a.2`；由 4，`E y (u_{oo'} (u_{ao} a.2))`；由 2、3，`E (v_{oo'} y) (u_{ao} a.2)`；由子句 3 得 `X (v_{oo'} y)`，即 `X' y`。证明项在 `trees.py`、`trees2.py` 中，没有任何假设；其中五条用到证明无关性。

#### 得到什么理论，换来什么

把 `O` 的元素也放进论域（论域取 `O ⊕ Σ o : O, (layO o).C`，`O` 上的等词是 `eqO`），得到理论 $T_{\mathcal O}$：指标是另一类对象，有 $z$、$s(o)$、极限指标的分量 $l[n]$；公理有：每个指标恰是 $z$、后继、极限之一；分量相同的极限指标相等；对任意公式沿指标的归纳；以及按“列”写法的层公理。其译式都由上面的引理得到〔推导，概要〕。

它比 $T_{\mathfrak N}$ 多的，是可以对全部树指标一次作量词。它**没有**的，是“对每个可定义的指标序列 $n\mapsto o_n$ 存在极限指标”：这要从 $\forall n\,\neg\neg\exists o$ 取出函数 `Nat → O`，障碍与第 9.3 节的替换公理相同。所以在理论内能断言存在的极限指标，只有由显式的 L0 项给出的那些。每个层记号系统 $\mathfrak N$ 都给出这样的项（沿 (N1) 递归得到 `Nat → O`）。因此树指标带来的是表述上的统一；它能否证明更多的 $\Pi^0_1$ 句子，本文没有答案〔未证〕。

### 9.2 用更高的宇宙：小集合的类放在 `Type 1`

把“以 `Type` 中的对象为底层”做到底，就是取全体小的良基树：
```lean
inductive V : Type 1 | mk (A : Type) (f : A → V) : V
def dom : V → Type | V.mk A _ => A
def elt : (x : V) → dom x → V | V.mk _ f => f
```
`V` 的元素读作集合 $\{f(a):a\in A\}$。这是 Aczel 对构造性集合论的解释〔只凭记忆：来源〕，这里配上否定翻译与非直谓的 `Prop`。

#### 等词与属于

```lean
def eqV : V → V → Prop                                  -- 对第一个参数结构递归，对第二个分情形
  | V.mk A f, V.mk B g => (∀ a, ¬¬ ∃ b, eqV (f a) (g b)) ∧ (∀ b, ¬¬ ∃ a, eqV (f a) (g b))
def memV (z x : V) : Prop := ¬¬ ∃ i : dom x, eqV z (elt x i)
```
**引理 9.2**〔推导，程序核对〕。
1. `eqV` 自反、对称、传递、稳定；
2. `memV` 稳定，对 `eqV` 两侧可替换；
3. （外延）若对一切 `z`，`memV z x ↔ memV z y`，则 `eqV x y`。

证明。自反：对 `x` 归纳，取 `b := a`。对称：对 `x` 归纳；要对每个 `b` 证 `¬¬ ∃ a, eqV (g b) (f a)`，由第二分量加归纳假设。传递：对第一个参数归纳，把两个 `¬¬∃` 依次拆开（目标是否定，可以拆），用对 `f a` 的归纳假设。稳定：它是 `∀ …, ¬¬ …` 的合取。`memV` 的替换由传递与对称；右侧替换是 `eqV y y'` 的定义加传递。外延：对 `x = mk A f` 与 `a`，自反给出 `memV (f a) x`，所以 `memV (f a) y`，就是第一分量；第二分量对称。∎

所以 `(V, True, eqV)` 满足 `SEL` 的四条性质，只是在 `Type 1` 中。每个元素都算对象，不再需要 `SD`。

#### 理论 $\mathrm{ZT}_{\mathfrak N}$

语言有 $\in,=$ 与**类项**。项与公式同时归纳定义，$t(x)$ 可以含其他自由变元：
$$x,\quad\omega,\quad\{s,t\},\quad\textstyle\bigcup t,\quad\mathcal P(t),\quad\{x\in s:\varphi\},\quad\{t(x):x\in s\},\quad\mathrm{Rec}_t(s),\quad\hat f(s_1,\dots,s_k),\quad\mathrm{Rec}^{\mathfrak N}_t(s).$$
记 $0:=\{x\in\omega:\bot\}$，$Sx:=\bigcup\{x,\{x,x\}\}$。非逻辑公理（全称闭包，$\varphi,t$ 任意）：
- (Z1) 外延。
- (Z2) 各类项的成员条件：$z\in\{s,t\}\leftrightarrow z=s\vee z=t$；$z\in\bigcup s\leftrightarrow\exists y\in s\,(z\in y)$；$z\in\mathcal P(s)\leftrightarrow\forall w\in z\,(w\in s)$；$z\in\{x\in s:\varphi(x)\}\leftrightarrow z\in s\wedge\varphi(z)$；$z\in\{t(x):x\in s\}\leftrightarrow\exists x\in s\,(z=t(x))$。
- (Z3) $0\in\omega$，$x\in\omega\to Sx\in\omega$，$x\in\omega\to x=0\vee\exists y\in\omega\,(x=Sy)$。
- (Z4) 对任意公式：$\forall x\,(\forall y\in x\,\varphi(y)\to\varphi(x))\to\forall x\,\varphi(x)$。
- (Z5) $\mathrm{Rec}_t(s)=t(\{\mathrm{Rec}_t(x):x\in s\},s)$，这里 $t=t(y,x)$。
- (Z6) $\hat f$（$f\in\mathcal F$，$\mathcal F$ 含加法与乘法）把 $\omega$ 中的数送到 $\omega$ 中的数；另加第 1.2 节的 $\mathrm{Ar}$（量词限制在 $\omega$）。
- (Z7) 对 $p\in\omega$：$\mathrm{Rec}^{\mathfrak N}_t(p)=t\big(\{\langle q,\mathrm{Rec}^{\mathfrak N}_t(q)\rangle:q\in\{q\in\omega:\hat{\mathrm{lt}}(q,p)=1\}\},p\big)$，其中 $\langle a,b\rangle=\{\{a,a\},\{a,b\}\}$。

这是经典的 Zermelo 集合论（分离对任意公式），加上对任意公式的 $\in$-归纳、**对显式项的替换**、对显式项的 $\in$-递归和沿 $\mathfrak N$ 的递归。没有选择公理，也没有替换公理模式。它证明对每个序数 $\alpha$，$V_\alpha$ 存在（$\mathrm{Rec}$ 作用于 $t(y,x):=\bigcup\{\mathcal P(w):w\in y\}$）。

**定理 B**〔推导，程序核对〕。设 $\mathfrak N$ 是层记号系统，$\Phi^{\mathrm{set}}$ 是把 $\Phi$ 的数量词限制到 $\omega$、层 1 量词限制到 $\mathcal P(\omega)$ 所得的句子，$S,+,\cdot$ 按上面的项读。若 $\mathrm{ZT}_{\mathfrak N}\vdash\Phi^{\mathrm{set}}$，则 L0 中有类型为 `∀ m, Rψ m = true` 的闭项。

证明。

*项的解释。* 每个类项解释成 `V` 中的显式构造：
```lean
def pairV (x y : V) : V := V.mk Bool (fun b => Bool.rec y x b)
def unV (x : V) : V := V.mk ((i : dom x) × dom (elt x i)) (fun p => elt (elt x p.1) p.2)
def powV (x : V) : V := V.mk (dom x → Prop) (fun Q => V.mk {i // Q i} (fun i => elt x i.1))
def sepV (x : V) (P : V → Prop) : V := V.mk {i : dom x // P (elt x i)} (fun i => elt x i.1)
def imV (x : V) (F : V → V) : V := V.mk (dom x) (fun i => F (elt x i))
def recV (G : V → V → V) : V → V | V.mk A f => G (V.mk A (fun a => recV G (f a))) (V.mk A f)
def num : Nat → V | 0 => V.mk Empty (fun e => nomatch e) | Nat.succ n => unV (pairV (num n) (pairV (num n) (num n)))
def omV : V := V.mk Nat num
def lift (g : Nat → V) (x : V) : V := unV (V.mk {n // eqV x (num n)} (fun n => g n.1))
```
底类型都在 `Type` 中：`dom x → Prop : Type`，子类型与小指标的 `Σ` 也在 `Type` 中。`P` 可以含对整个 `V` 的量词，这是 `Prop` 的非直谓性。`recV` 是到 `Type 1` 的结构递归。`lift g` 把只在数上定义的函数延到 `V` 上：不能从 `¬¬ ∃ n, eqV x (num n)` 取出 $n$，但可以对一切这样的 $n$ 取并；`x` 与 `num m` 相等时，这样的 $n$ 只有 $m$，并就是 `g m`。$\hat f$ 用 `lift (fun n => num (f n))`（多元同样）；$\mathrm{Rec}^{\mathfrak N}_t$ 用 `lift F`，`F : Nat → V` 由 `Acc` 递归定义，满足 `F p = t (V.mk {q // lt q p = true} (fun q => ⟨num q, F q⟩)) (num p)`，下称 `F_eq`。`F_eq` 的证法与 `lay_eq` 相同，要注意的也相同：先对变元形式的可达性证明陈述（`F_eqg`），再把 (N1) 的证明代进去；代入具体系统之后直接用 `rfl`，内核可能拒绝（第 3.3 节）。

*成员条件。* 设 `P`、`F` 对 `eqV` 不变（`P` 还稳定）。则〔推导，程序核对〕
- `memV z (pairV x y) ↔ ¬(¬ eqV z x ∧ ¬ eqV z y)`；`memV z (unV x) ↔ ¬¬ ∃ y, memV y x ∧ memV z y`；
- `memV z (sepV x P) ↔ memV z x ∧ P z`；`memV z (imV x F) ↔ ¬¬ ∃ y, memV y x ∧ eqV z (F y)`；
- `memV z (powV x) ↔ ∀ w, memV w z → memV w x`。

前四条展开定义即得。最后一条从右到左：给定 `z` 是 `x` 的子集，取 `Q := fun i => memV (elt x i) z`。集合 `V.mk {i // Q i} _` 的成员恰是 `x` 中属于 `z` 的元素，所以由外延它与 `z` 相等。这里直接写出了见证，没有从 `¬¬∃` 取东西。

*引理 A、B*〔推导，程序核对〕。对项与公式同时归纳：$\varphi^*$ 稳定且对 `eqV` 不变，$[\![t]\!]$ 对 `eqV` 是同余。公式部分同第 5 节。对集、并、幂、分离、像的同余由成员条件与外延（引理 9.2 第 3 条）得到，`lift g` 对 `x` 的同余由传递性得到。两个递归各有两件事要证：
- $s$ 换成相等的集合。$\mathrm{Rec}_t(s)$ 对 $s$ 归纳；$\mathrm{Rec}^{\mathfrak N}_t(s)$ 就是 `lift` 的同余。
- $t$ 的参数换成相等的值，即 `G` 换成逐点相等的 `G'`。对 `x` 归纳证明 `eqV (recV G x) (recV G' x)`，用像的同余；沿 (N1) 归纳证明 `eqV (F p) (F' p)`，再过 `lift`。

*公理*〔推导，程序核对〕。
- (Z1) 是引理 9.2 第 3 条，(Z2) 是成员条件。
- (Z4)：对 `V` 结构归纳，成员关系的 `¬¬∃` 由 $\varphi^*$ 稳定消去。
- (Z5)：对 `⟦s⟧` 分情形后，`recV G x = G (imV x (recV G)) x` 是定义等式。
- (Z3)：`memV x omV ↔ ¬¬ ∃ n, eqV x (num n)`，对 `n` 分情形。
- 数的单射性：`eqV (num m) (num n) → m = n`。先对 `n` 归纳证明 $k<n$ 时 `memV (num k) (num n)`。再由 (Z4) 证明 `¬ memV x x`。对 $m<n$、$m=n$、$m>n$ 分情形：若 $m<n$，则 `memV (num m) (num n)`，由右侧替换 `memV (num m) (num m)`，矛盾；$m>n$ 相同。
- (Z6)：由单射性，`lift g (num m)` 与 `g m` 有相同的成员，所以 `eqV (lift g (num m)) (g m)`。取 `g n := num (f n)`；二元函数用两层 `lift`。
- (Z7)：用 `F_eq`。设 `eqV x (num p)`。由 (Z6)，$\{\langle q,\mathrm{Rec}^{\mathfrak N}_t(q)\rangle:q\in\omega,q\prec x\}$ 的成员恰是满足 `lt q p = true` 的各个有序对，两个分量是 `num q` 与 `F q`，由外延和 `t` 的同余得到方程。`x ∈ ω` 只给出 `¬¬ ∃ p`，但方程是 `eqV` 式，稳定，可以消去。

*末步*〔推导；下表四条与 $\chi=\Phi$ 的情形程序核对〕。对稳定的 `P : Nat → Prop`，令 `setOf P := V.mk {k // P k} (fun k => num k.1)`，在塔中令 `setD P := compD 1 hp1 (fun a => P (toNat a))`。两边各有同样的四条事实，其中 `A`、`B` 是稳定且可替换的谓词：

| | $\mathrm{ZT}_{\mathfrak N}$ 一侧 | $T_{\mathfrak N}$ 一侧 |
| --- | --- | --- |
| 数的相等 | `eqV (num m) (num n) ↔ m = n` | `eqv (natD m) (natD n) ↔ m = n` |
| 属于 | `memV (num k) (setOf P) ↔ P k` | `mem (natD k) (setD P) ↔ P k` |
| 数量词 | `(∀ x, memV x omV → A x) ↔ ∀ n, A (num n)` | `(∀ x, SD x → Nat(x)* → A x) ↔ ∀ n, A (natD n)` |
| 集合量词 | `(∀ x, memV x (powV omV) → B x) ↔ ∀ P 稳定, B (setOf P)` | `(∀ X, SD X → Lv X 1 → B X) ↔ ∀ P 稳定, B (setD P)` |

数量词一条：`¬¬ ∃ n` 因 `A` 稳定而消去。集合量词一条从右到左：给定 `x`，取 `P k := memV (num k) x`，由外延 `eqV (setOf P) x`；塔中同样用 (T6)。项的值在两边都落在数上：`⟦f̂⟧ (num m) = num (f m)`（在 `eqV` 意义下），`fD f (natD m) ≡ natD (f m)`。

所以对二阶算术公式 $\chi$ 归纳，两边的译式都等价于同一条命题：$\chi$ 在 `Nat` 与稳定谓词 `Nat → Prop` 上的否定翻译。取 $\chi:=\Phi$，由 $\Phi^{\mathrm{set}}$ 的译式得 $\Phi^*$，再用 `final`。∎

由同一张表，$\mathrm{Ar}$ 的句子（只有数量词）在两边的译式也等价，所以第 1.2 节对 $\mathrm{Ar}$ 的要求在这里够用。

#### 内部形式与核对范围

同第 5.2 节，把语法和推导都写成 L0 中的归纳类型。类项里有公式，公式里有类项，所以两者放进同一个归纳类型：
```lean
-- 未编译。de Bruijn 编号；括号中的数是各参数下新绑定的变元个数
inductive Sy | var (n : Nat) | om | pair (s t) | un (s) | pow (s) | sep (s; a : 1) | im (s; t : 1)
  | rec (t : 2; s) | recN (t : 2; s) | f1 (f : Nat → Nat) (s) | f2 (f : Nat → Nat → Nat) (s t)
  | bot | eq (s t) | mem (s t) | and (a b) | or (a b) | imp (a b) | all (a : 1) | ex (a : 1)
def sem : Sy → (Nat → V) → V × Prop      -- 类项读第一分量，公式读第二分量；另一分量是垃圾值
```
有些代码既不是类项也不是公式，它们也有值，不影响可靠性。唯一要加的条件在 (Q1)(Q2)(E2)：代入的 `t` 必须满足 `isTm t = true`，即最外层是类项的构造子。没有这个条件，代换引理对变元位置放进公式的情形不成立。

令 `SoundZ a := ∀ ρ, (sem a ρ).2`。两个检查器对任意 $\mathfrak N$（(N0)–(N3) 作假设）通过了下面三项，又对序型为 $\omega$、$\varepsilon_0$、$\varepsilon_{\varepsilon_0}$、$\Gamma_{\varepsilon_0}$ 的四个系统各通过一次，不留假设：
```lean
ThmB  : ∀ Ar, (∀ a, Ar a → SoundZ a) → ∀ a, PfZ (AxZ 𝔑 Ar) a → SoundZ a          -- 每条定理的译式成立
ConZ  : ∀ Ar, (∀ a, Ar a → SoundZ a) → ¬ PfZ (AxZ 𝔑 Ar) .bot                      -- L0 证明 ZT_𝔑 相容
MAINZ : ∀ Ar, (∀ a, Ar a → SoundZ a) → PfZ (AxZ 𝔑 Ar) PHIz → ∀ m, Rψ m = true     -- PHIz 是 Φ^set 的代码
```
还有同推论 A2 的一条 `ThmB2`：在同样的条件下，`PfZ (AxZ 𝔑 Ar) ⌜∀x∈ω, f̂(x) = 1⌝ → ∀ m, f m = 1`。

| 文件 | 内容 |
| --- | --- |
| `vsets.py`、`vsets2.py`、`vsets3.py` | `V` 上的构造、成员条件、同余、(Z3)–(Z7) 的语义部分、末步表格左列；假设只有任意的 `lt` 和 (N1) |
| `reduce.py` | 末步表格右列 |
| `zsyn.py`、`zsyn2.py`、`zsyn3.py` | 语法 `Sy`，引理 A、B，改名与代换引理 |
| `zcalc.py`、`zax.py` | 演算与定理 S；公理 `AxZ` 及其可靠性；`ThmB`、`ConZ` |
| `zmain.py` | 代码 `PHIz`，$\Phi^{\mathrm{set}}$ 的译式与 $\Phi^*$ 等价，`MAINZ` |

代码与上面的 (Z1)–(Z7) 逐条相同〔精确：`statements.py`，做法同第 5.2 节〕：7 条闭公理与 $\Phi^{\mathrm{set}}$ 全部相同；分离、像、(Z4)(Z5)(Z7) 各取 250 个随机实例，(Q1)(Q2)(E2)(G∀)(G∃) 各取 300 组，连同 (Z6)，没有一处不同。这里的数字是类项，本来就写成 $0$、$S0$、$SS0$。

末步对一般 $\chi$ 的归纳只有上面的书面证明；程序核对的是沿 $\Phi$ 的结构展开后的那一个证明项，定理只用到它。

*从带名字的推导到代码*〔推导〕。引理 5.3 的证明有两处要补。第一，类项里有绑定变元，所以 `(A^σ).sub s` $=A^{\sigma;s}$ 要对类项与公式同时归纳；量词情形用到 `(u↑).sub (up s) = (u.sub s)↑`，对 `u` 归纳，命题对 `up` 的任意次迭代同时成立。第二，$\sigma$ 只取类项的代码作值，于是 $t^\sigma$ 满足 `isTm`。其余不变。

#### 评价

- **得到什么，代价是什么。** `Type 1` 中的这一层解释经典理论 $\mathrm{ZT}_{\mathfrak N}$。证明比第 3–6 节更短：没有依赖类型的搬运，没有 `SD`，等词只定义一次。代价是论域 `V` 在 `Type 1` 中。
- **$\mathrm{ZT}_{\mathfrak N}$ 解释 $T_{\mathfrak N}$**〔推导，概要〕。用 $\mathrm{Rec}^{\mathfrak N}$ 定义 $L(0)=\omega$，$L(p)=\mathcal P(L(p^-))$（后继），$L(p)=\{\langle q,x\rangle:q\prec p,x\in L(q)\}$（极限）；$T_{\mathfrak N}$ 的对象取 $\langle p,x\rangle$，$x\in L(p)$。(T5) 用分离。(T8) 用 $\in$-归纳：令 $h(p):=\{h(q):q\prec p\}$，它由 $\mathrm{Rec}^{\mathfrak N}$ 与第二投影（可以写成类项）给出；$q\prec p$ 推出 $h(q)\in h(p)$，对“一切满足 $h(p)=x$ 的 $p$ 都有 $\varphi(p)$”作 $\in$-归纳即可。照这条路线，定理 A 可以由定理 B 得到；第 3–6 节的直接证明不依赖它。两种写法的强度在第 10 节比较。
- **再往上。** 以 `V` 为底层在 `Type 1` 中起塔：令 `SEL₁` 为底类型在 `Type 1` 的 `SEL`，第 3 节的 `powL`、`sumN` 与 `Acc` 递归对它照样成立（动机在 `Type 2`），底层取 `(V, True, eqV)`。得到的理论是 $\mathrm{ZT}_{\mathfrak N}$（分离与 $\in$-归纳对含高层量词的公式成立）加上 $\mathfrak N$ 层类：层 1 是全体类 `V → Prop`，等等〔推导，概要〕。在 `Type 2` 中重复 `V` 的构造得到 $V^{(1)}$，其中 $u_0:=$ `mk V lift` 是一个传递集，对幂集封闭，也对参数在 $u_0$ 中的显式项封闭；如此可以得到任意有限多个嵌套的宇宙 $u_0\in u_1\in\cdots$〔推导，概要〕。这一段没有写成证明项，也没有人核对过。
- **升宇宙不是强度的主要来源。** 若 $\lambda$ 对第 9.3 节的秩函数封闭，则 $V_\lambda$ 是 $\mathrm{ZT}_{\mathfrak N}$ 的模型，$u_i$ 可以取同类的更小的 $V_{\lambda_i}$。这样的 $\lambda$ 可以取可数序数。所以 $\mathrm{ZT}_{\mathfrak N}$ 加有限多个宇宙的标准模型仍是某个 $V_\lambda$，$\lambda$ 可数；只要 $\lambda$ 有 L0 可证可达的记号，更长的 $T_{\alpha}$ 就证明它相容〔推导，概要〕。高宇宙真正的作用在另一处：它能帮助 L0 证明更长的记号系统可达，从而直接放宽主定理的 $\mathfrak N$〔推断〕。

### 9.3 为什么得不到替换公理与收集模式

#### 译式

收集模式（$\varphi$ 任意，$b$ 不自由出现）：
$$\mathrm{Coll}_\varphi:\quad\forall a\,\big(\forall x\in a\,\exists y\,\varphi(x,y)\to\exists b\,\forall x\in a\,\exists y\in b\,\varphi(x,y)\big).$$
它在 `V` 中的否定翻译是
```lean
∀ a, (∀ x, memV x a → ¬ ∀ y, ¬ φ* x y) →
     ¬ ∀ b, ¬ ∀ x, memV x a → ¬ ∀ y, ¬ (memV y b ∧ φ* x y)
```
替换模式多一个唯一性前提：`φ* x y → φ* x y' → eqV y y'`。

**命题 9.3a**〔推导，程序核对〕。$\mathrm{Coll}_\varphi^*$ 在 L0 中等价于下面的**小界原理**：对每个 `A : Type` 与 `f : A → V`，
$$(\mathrm{BND}_\varphi)\quad\big(\forall i:A,\ \neg\neg\exists y:V,\ \varphi^*(f\,i,y)\big)\ \to\ \neg\neg\,\exists(B:\mathrm{Type})(g:B\to V),\ \forall i:A,\ \neg\neg\exists j:B,\ \varphi^*(f\,i,g\,j).$$
证明。每个 `a` 形如 `V.mk A f`，每个 `b` 形如 `V.mk B g`。`memV x (V.mk A f)` 是 `¬¬ ∃ i, eqV x (f i)`。目标都是否定，`¬¬` 可以拆；$\varphi^*$ 对 `eqV` 不变，所以对 `x ∈ a` 的全称等价于对 `i : A` 的全称，对 `y ∈ b` 的存在（带 `¬¬`）等价于对 `j : B` 的存在。其余是 `¬ ∀ ¬` 与 `¬¬ ∃` 的互换。∎ 证明只用到 $\varphi^*$ 的不变性，不用它稳定；`coll.py` 对任意不变的关系写出了证明项。

#### L0 要拿出什么

$\mathrm{BND}$ 的结论在 `¬¬` 之下，但里面要构造一个**类型** `B` 和一个**函数** `g : B → V`。前提给出的只是一族命题的证明。中间缺三样东西，L0 一样都没有：

1. **从 `Prop` 到 `Type` 的取出。** `∃ y, …` 在 `Prop` 中，不能大消去：不能对它的证明作递归得到 `y : V`。唯一性也不帮忙，`∃!` 同样在 `Prop` 中。加一个描述算子
   `desc : (P : V → Prop) → (¬¬ ∃ y, P y) → (∀ y y', P y → P y' → eqV y y') → V`，满足 `P (desc P _ _)`，替换的译式立刻成立（取 `B := A`，`g i := desc (φ* (f i)) _ _`）〔推导，程序核对〕；收集要不带唯一性的版本，即 `Classical.choice` 的形状。这正是 L0 去掉的公理。
2. **把 `¬¬` 移过 `∀`。** 即使只要命题层面的“`¬¬ ∀ i, ∃ y`”，也要双重否定移位 `(∀ i, ¬¬ P i) → ¬¬ ∀ i, P i`。对无限的 `A`（例如 `Nat`）它不是直觉主义逻辑的定理〔只凭记忆〕。
3. **大小的界。** 就算只求一个够大的 `B`、不求逐个见证，也要一个小类型，它的秩超过全部 `i : A` 的见证的秩。`V` 的秩由 `Type` 中的显式构造产生；`φ*` 可以对整个 `V` 作量词，它的见证没有任何显式的界。

**能得到的部分**〔推导〕：
- 对显式项的替换，(Z2) 的 $\{t(x):x\in s\}$：函数 `F` 就是 L0 项，取 `B := dom s`。
- 有显式界的收集：若 $\varphi(x,y)\to y\in t(x)$，则取 $b:=\bigcup\{t(x):x\in a\}$〔程序核对〕。特别地，见证总在某个 $V_{\rho(x)}$ 中、$\rho$ 是显式项时，收集成立。

所以分界线是：**见证的秩有没有显式的界**，不是公式的复杂度。

#### 理论一级的反模型

**命题 9.3b**〔推导，概要〕。设 $\mathrm{Ar}$ 取第 1.2 节的标准取法；更一般地，设 $\mathrm{Ar}$ 递归可枚举，并且下面的 $\mathrm{ZF}_{\mathfrak N}$ 证明“$\mathrm{Ar}$ 的句子都为真”。若 $\mathrm{ZT}_{\mathfrak N}$ 相容，则它不能证明替换模式的全部实例。

对 $\mathrm{Ar}$ 的条件不能省略：证明要用 $\mathrm{ZF}_{\mathfrak N}\vdash\mathrm{Con}(\mathrm{ZT}_{\mathfrak N})$ 和哥德尔第二不完备定理。$\mathrm{Ar}$ 若取一切 L0 可证的算术句子，前一条就没有依据。

证明。记 $\mathrm{ZF}_{\mathfrak N}$ 为 $\mathrm{ZT}_{\mathfrak N}$ 加替换模式。在 $\mathrm{ZF}_{\mathfrak N}$ 中对类项 $t$ 递归定义秩函数 $\rho_t$，使 $t$ 的值的秩不超过 $\rho_t(\beta)$，$\beta$ 是参数秩的上界：
$\rho_\omega=\omega$；对集 $+1$；并与分离不增加秩（不论分离用的公式是什么）；幂集 $+1$；像 $\{t(x):x\in s\}$ 用 $\rho_t$ 在 $\max(\rho_s(\beta),\beta)$ 处的值 $+1$；$\mathrm{Rec}_t$ 用沿秩的超限递归 $r(\alpha)=\rho_t(\max(\sup_{\gamma<\alpha}(r(\gamma)+1),\alpha,\beta))$；$\mathrm{Rec}^{\mathfrak N}_t$ 用沿 $\prec$ 的递归再取上确界。令 $\lambda_0:=\omega+|\mathfrak N|$，$\lambda_{n+1}:=\sup_t(\rho_t(\lambda_n)+1)$（对全部类项，可数多个，用替换），$\lambda:=\sup_n\lambda_n$。这里 $\rho_t$ 的值是序数上的类函数，所以 $(t,\beta)\mapsto\rho_t(\beta)$ 要统一地定义：$\rho_t(\beta)=\gamma$ 指存在一个集合大小的部分函数，定义域含 $(t,\beta)$，对上述子句的依赖封闭，处处满足子句，并在 $(t,\beta)$ 处取值 $\gamma$。对（编码的）$t$ 归纳，证明这样的值存在且唯一。于是 $V_\lambda$ 对全部类项封闭，$V_\lambda\models\mathrm{ZT}_{\mathfrak N}$：外延、幂集、分离因为 $V_\lambda$ 传递且对子集封闭，$\in$-归纳因为 $\in$ 良基，$\mathrm{Ar}$ 由所设的条件（它的量词只跑遍 $\omega$）。沿 $\prec$ 的递归有意义，因为 (Z7) 与 $\in$-归纳已经推出 $\prec$ 良基（取 $h(p)=\{h(q):q\prec p\}$，见第 9.2 节末）。所以 $\mathrm{ZF}_{\mathfrak N}\vdash\mathrm{Con}(\mathrm{ZT}_{\mathfrak N})$。若 $\mathrm{ZT}_{\mathfrak N}$ 证明全部替换实例，则它证明自己的相容性，与哥德尔第二不完备定理矛盾。∎

$V_\lambda$ 就是具体的反模型：$n\mapsto\lambda_n$ 在 $V_\lambda$ 上可定义，每个 $\lambda_n\in V_\lambda$，但没有 $b\in V_\lambda$ 含有全部 $\lambda_n$〔推导，概要：可定义性要用“存在秩函数的有限段逼近”来写〕。直观地说，本方法能解释的理论都在共尾性为 $\omega$ 的 $V_\lambda$ 中成立，而替换在那里失败。

对 $T_\alpha$（$\alpha$ 是极限）同样：“$\forall^{\mathrm n}n\,\exists x\,\varphi(n,x)$ 推出这些 $x$ 所在的层有共同的上界”在标准模型中失败，只要 $\alpha$ 有可定义的共尾 $\omega$ 列。$\alpha$ 是可数极限序数时总有共尾 $\omega$ 列；$\alpha=\omega$、$\omega\cdot2$、$\varepsilon_0$ 时它是算术可定义的〔推导〕。

#### L0 一级：$\mathrm{Coll}^*$ 本身是否不可证

命题 9.3b 只说明**这种方法**到不了替换。L0 会不会用别的办法证明 $\mathrm{Coll}^*$，要另外回答：

- **条件性的障碍**〔推导〕。把 $\mathrm{BND}$ 写成一条对谓词全称的命题：对一切稳定、对 `eqV` 不变的 `P : V → V → Prop`，$\mathrm{BND}_P$ 成立。若 L0 证明它，则 L0 以统一的方式证明 ZF 每条公理的译式，所以 $\mathrm{PRA}\vdash\mathrm{Con}(\mathrm{L0})\to\mathrm{Con}(\mathrm{ZF})$。因此只要 $\mathrm{ZF}\vdash\mathrm{Con}(\mathrm{L0})$ 而 ZF 相容，L0 就不证明它（否则 ZF 证明自己相容）。逐条证明 $\mathrm{Coll}_\varphi^*$ 的情形相同，只要 PRA 能验证这一族证明。
- **一个宇宙的片段**〔只凭记忆，没有查原文〕。Rathjen 证明过：带幂集公理的构造性集合论 CZF、幂集版 Kripke–Platek 集合论 $\mathrm{KP}(\mathcal P)$、带一个宇宙的构造演算（其中有 Aczel 的 `V`）强度相同，都相当于 Zermelo 集合论加上“对每个小于 Bachmann–Howard 序数的 $\tau$，$V_\tau$ 存在”。这远弱于 ZF。若此结果适用于这里用到的片段（`Prop`、一个 `Type`、`Type 1` 中的 `V`），则 $\mathrm{Coll}^*$ 在该片段中不可证。
- **全体宇宙。** 本文不知道 $\mathrm{ZF}\vdash\mathrm{Con}(\mathrm{L0})$ 是否成立，所以不断言 L0 不能证明 $\mathrm{Coll}^*$〔未证〕。
- **反模型思路**〔未证〕。集合论模型不行：若把 `Type` 解释成 $V_\kappa$，一切函数 `A → Type` 都算数，则 `Σ` 封闭迫使 $\kappa$ 正则，$\mathrm{Coll}^*$ 反而成立。要让它失败，就必须限制族。取 $m$ 足够大，$\kappa$ 是最小的使 $V_\kappa\prec_{\Sigma_m}V$ 的序数，它的共尾性是 $\omega$；`Type` 解释成 $V_\kappa$ 中的集合，族 `A → Type` 与函数 `A → V` 只取由 $V_\kappa$ 中参数以 $\Sigma_{m-1}$ 公式定义的那些。由初等性，这样的族在集合 $A$ 上有界，所以 `Σ`、`Π`、`mk` 封闭；`Prop` 解释成经典真值。共尾列 $n\mapsto\kappa_n$ 在 $V_\kappa$ 上可定义但复杂度更高，于是 $\mathrm{BND}$ 对它失败。没有做的是逐条验证类型论规则，特别是对命题参数一致的族、`Acc` 的大消去，以及 `Type → Type` 这类高阶变元所在的第二个宇宙。

#### 绕过去的办法

替换的某些片段可以间接处理。若上面引的 Rathjen 结果包含 $\Pi^0_1$ 保守性〔只凭记忆〕，则 $\mathrm{KP}(\mathcal P)\vdash\Phi$ 推出某个 $\tau$ 小于 Bachmann–Howard 序数，使 Zermelo 集合论加“$V_\tau$ 存在”证明 $\Phi$；由第 10.4 节的解释，这个证明可以搬进一座长度超过 $\tau$、长度是极限的极限的塔；再由主定理（若 L0 证明这座塔的记号可达）得到闭项。这样，前提可以放宽到含 $\Delta_0^{\mathcal P}$ 收集的理论。这条路线用序数分析消去收集，不是翻译收集；两处依赖都没有在本文证明〔推断〕。

## 10. 经典强度对照

本节的 $T_\alpha$ 按第 1.1 节的约定读：某个给定的记号系统 $\mathfrak N$，$\prec$ 是线序，(N4) 成立，$|\mathfrak N|=\alpha$；$\mathrm{Ar}$ 取标准的，即原始递归函数的定义式与关于 $\mathfrak N$ 的初等事实。两个条件都要紧：

- $\mathrm{Ar}$ 若取“一切 L0 可证的算术句子”，定理 A 照样成立，但 $T_{\mathfrak N}$ 的强度就由 L0 决定，比较没有意义。
- 没有 (N4)，长度不决定塔。第 1.1 节的系统 $\mathfrak S$ 长度是 $\omega$，它的理论却能在二阶算术中解释；而自然的 $\omega$ 系统含三阶算术（层 0 到 2），证明 $\mathrm{Con}(\mathrm Z_2)$。

有了 (N4)，$\alpha$ 决定的是标准模型里的塔。理论能证明什么还与记号怎样写有关。例如在命题 11.2 的系统中，把坏数改成“自然的 $T_\omega$ 中矛盾证明的代码”（$\mathcal F$ 有限）。由第 10.5 节末，L0 证明没有坏数，所以它是层记号系统，满足 (N4)，长度是 $\omega$；它的理论用 (T8) 证明 $\mathrm{Con}(T_\omega)$，自然的 $T_\omega$ 相容时不证明这一句〔推导，概要〕。所以下表各行指第 2 节的系统及其截段；对别的记号，表里的比较不能照搬。

$V_\beta$ 是累积层次。$\mathrm Z$ 是 Zermelo 集合论：外延、对集、并、幂集、无穷、对任意公式的分离，没有替换，没有选择。表里有三种说法，不能混用：

- **互相解释**：两个理论可以互相解释，解释保持算术句子。
- **算术句子相同**：两边证明的算术句子一样。这里不说它们能不能互相解释。
- **弱于**：左边可以在右边的理论中解释，解释保持算术句子；右边还证明一个左边不证明的算术句子。“左边不证明”以同一格里列出的片段（各 $\mathrm Z_n$，或各 $T_{\lambda+m}$）相容为前提。

### 10.1 标准模型

令 $L(0)=\omega$，$L(p)=\mathcal P(L(p^-))$（后继），$L(p)=\{\langle q,x\rangle:q\prec p,\ x\in L(q)\}$（极限）。$|p|$ 指 $p$ 在合法记号中的序数位置。对 $\prec$ 归纳得 $L(p)\subseteq V_{\omega+|p|}$〔推导〕，两步都用 (N4)：
- 后继：$p^-$ 是紧邻前元，所以 $|p|=|p^-|+1$，$L(p)\subseteq\mathcal P(V_{\omega+|p^-|})=V_{\omega+|p|}$。
- 极限：$|p|$ 是极限序数。$x\in V_{\omega+|q|}$ 时 $\langle q,x\rangle\in V_{\omega+|q|+2}$，而 $\omega+|q|+2<\omega+|p|$。

没有 (N4) 时这个包含关系会失败：在系统 $\mathfrak S$ 中，$\langle1,\omega\rangle\in L(2)$，它的秩是 $\omega+2$，不在 $V_{\omega+2}$ 中。

论域 $\{\langle p,x\rangle:x\in L(p)\}$ 在 $\alpha$ 是极限时含于 $V_{\omega+\alpha}$，$\mathrm{Lv},\in,\iota$ 照字面解释，(T8) 由 $\prec$ 良基成立。所以 $T_\alpha$ 是关于 $V_{\omega+\alpha}$ 的理论，$\alpha\ge\omega^2$ 时 $\omega+\alpha=\alpha$，就是关于 $V_\alpha$ 的理论。

### 10.2 对照表

| 理论（(N4) 成立，$\mathrm{Ar}$ 标准） | 对照 | 标准模型的论域 | 标注 |
| --- | --- | --- | --- |
| $T_2$（层 0、1） | 与二阶算术 $\mathrm Z_2$（完全概括，完全归纳）互相解释 | $\omega$ 与 $\mathcal P(\omega)$ | 〔推导〕，见 10.3 |
| $T_{n+1}$（层 0 到 $n$），$n\ge1$ | 与 $n+1$ 阶算术 $\mathrm Z_{n+1}$ 互相解释 | $\omega,\mathcal P(\omega),\dots,\mathcal P^n(\omega)$ | 〔推导〕，见 10.3 |
| $T_\omega$ | 算术句子与有限阶算术 $\bigcup_n\mathrm Z_n$ 相同；弱于 $\mathrm Z$ | $V_{\omega+\omega}$ | 〔推导，概要〕，见 10.4 |
| $T_{\omega\cdot2}$，即 $\mathcal T$ | 算术句子与全体 $T_{\omega+m}$ 合起来相同；证明 $\mathrm{Con}(\mathrm Z)$；弱于 $\mathrm Z$ 加“函数 $n\mapsto\mathcal P^n(\omega)$ 存在” | $V_{\omega\cdot3}$ | 〔推导，概要〕，见 10.4 |
| $T_{\omega\cdot n}$，$n\ge2$ | 算术句子与全体 $T_{\omega\cdot(n-1)+m}$ 合起来相同；弱于 $\mathrm Z$ 加“长为 $\omega\cdot k$ 的层序列存在”，$k<n$ | $V_{\omega\cdot(n+1)}$ | 〔推导，概要〕，见 10.4 |
| $T_\alpha$，$\alpha=\lambda+\omega$，$\lambda$ 是极限（上两行是实例） | 算术句子与全体 $T_{\lambda+m}$ 合起来相同；弱于 $\mathrm Z$ 加“层序列 $(L(q))_{q\preceq\lambda}$ 存在”，加沿 $\prec$ 的归纳 | $V_{\omega+\alpha}$ | 〔推导，概要〕，见 10.4 |
| $T_\alpha$，$\alpha$ 是极限的极限（$\alpha=\omega^2\cdot\beta$） | 与 $\mathrm Z$ 加“对每个 $p\prec\alpha$，层序列 $(L(q))_{q\preceq p}$ 存在”，加沿 $\prec$ 的归纳，互相解释 | $V_{\omega+\alpha}$ | 〔推导，概要〕，见 10.4 |
| $T_{\omega^2}$、$T_{\omega^\omega}$、$T_{\varepsilon_0}$ | 上一行的实例 | $V_{\omega^2}$、$V_{\omega^\omega}$、$V_{\varepsilon_0}$ | 〔推导，概要〕 |
| 全体 $T_\alpha$，$\alpha$ 小于 Bachmann–Howard 序数 | $\mathrm{KP}(\mathcal P)$、$\mathrm{CZF}$ 加幂集（算术句子） | $V_\tau$，$\tau$ 是该序数 | 〔只凭记忆〕，归于 Rathjen，没有查原文 |
| $\mathrm{ZT}_{\mathfrak N}$（第 9.2 节） | $\mathrm Z$ 加对显式项的替换与递归；可在更长的 $T_\beta$ 中解释 | $V_\lambda$，$\lambda$ 对秩函数封闭 | 上界〔推导，概要〕，精确值〔未证〕 |

作为参照：Mac Lane 集合论（分离只对有界公式）与带无穷公理的简单类型论强度相同，弱于 $\mathrm Z$〔只凭记忆〕。就算术句子说，$T_\omega$ 对应的是这一类，不是 $\mathrm Z$。$T_\omega$ 的概括允许量词跑遍全部有限层，但它没有统一的升层，这种量词不增加算术定理（第 10.4 节）。

### 10.3 有限 $\alpha$

$T_{n+1}$ 的论域只有 $n+1$ 层；由 (N4)，除底层外都是后继层。对全部对象的量词等于对各层量词的有限合取，所以单类公式化为 $n+1$ 类公式；(T5) 化为每一层上对任意公式的完全概括，(T6) 是外延，(T7) 是对任意公式的归纳。这就是 $n+1$ 阶算术（多出的原始递归函数是定义性扩张）。反方向把第 $i$ 类对象解释成层 $i$ 的对象。(T8) 在有限长的 $\prec$ 上由有限次分情形得到〔推导〕。

### 10.4 $\alpha=\omega$ 与极限 $\alpha$

*$T_\omega$ 在 $\mathrm Z$ 中的解释*〔推导〕。由 (N4)，非零记号都是后继，记号 $p$ 换成它的位置 $n$。$\mathrm Z$ 对 $n$ 归纳（归纳由 $\omega$ 上的分离得到）证明：对每个 $n$，存在唯一的有限序列 $(s_0,\dots,s_n)$，$s_0=\omega$，$s_{i+1}=\mathcal P(s_i)$。令层 $n$ 的对象为 $\langle n,x\rangle$，$x\in s_n$。(T5) 是对任意公式的分离，(T6) 是外延，(T7)(T8) 是 $\omega$ 上的归纳。

*$T_\omega$ 弱于 $\mathrm Z$*〔推导，概要〕。设各 $\mathrm Z_n$ 相容。
1. $\mathrm Z$ 证明“对每个 $n$，$\mathrm Z_n$ 相容”。由上一段，对每个 $n$ 有集合模型 $(s_0,\dots,s_n)$；$\mathrm Z$ 对集合结构能定义满足关系。
2. $T_\omega$ 证明的每个算术句子，已在某个 $\mathrm Z_n$ 中可证。这是同目录 [`rh-sentence-choice-elimination.md`](rh-sentence-choice-elimination.md) 的推论 1.5 第 3 条，办法是折叠层号。那里的系统只有一座塔，没有 $\iota$、$\hat f$ 和 (T8)。这三样不增加算术定理：没有极限层，$\iota$ 恒取 $0$ 即可；$\hat f$ 在自然数上可以定义，在别处取 $0$；$\prec$ 与自然数的 $<$ 可证同构，(T8) 由 (T7) 推出。
3. 若 $T_\omega$ 也证明第 1 条的句子，则由第 2 条，某个 $\mathrm Z_m$ 证明它，从而证明自己相容。这与哥德尔第二不完备定理矛盾。

把 $\mathrm Z$ 的集合解释成某个有限层上的良基外延关系，在 $T_\omega$ 中卡在对集：层 $n$ 与层 $m$ 的两个对象要先升到同一层，$m-n$ 是变元，而 $T_\omega$ 没有这样统一的升层（同一文件第 7.3、7.5 节）。

*$\alpha=\lambda+\omega$，$\lambda$ 是极限*〔推导，概要〕。办法同上，$\lambda$ 以下的全部层代替自然数的位置。
- 右边的理论解释 $T_\alpha$：从 $L(\lambda)$ 出发对 $m$ 归纳，得到 $L(\lambda+1),\dots,L(\lambda+m)$。这同时给出 $T_{\lambda+m}$ 的集合模型，其中 (T8) 由沿 $\prec$ 的归纳成立。所以右边证明“对每个 $m$，$T_{\lambda+m}$ 相容”。
- $T_\alpha$ 证明的每个算术句子，已在某个 $T_{\lambda+m}$ 中可证：$\lambda$ 以下各层保持不动，只折叠 $\lambda$ 以后的层号。所以各 $T_{\lambda+m}$ 相容时，$T_\alpha$ 不证明上面那一句。$\lambda=\omega$ 时，这两点就是推论 1.5 第 1、2 条。
- $T_\alpha$ 证明 $\mathrm{Con}(\mathrm Z)$：$\iota(\omega,\cdot)$ 把有限层全部放进层 $\omega$，在它后面固定的几层上可以写出有限层之间统一的升层。于是有限层上的良基外延关系组成 $\mathrm Z$ 的一个集合模型，它的满足关系也落在固定的层上。

*$\alpha$ 是极限的极限*〔推导，概要〕。这时两个方向都有解释。
- $T_\alpha$ 在右边的理论中的解释同上，层序列 $(L(q))_{q\preceq p}$ 的存在正是右边多加的公理。
- 反过来，集合解释成某一层上的良基外延关系，带一个指定的顶点；相等解释成顶点以下部分同构，属于解释成与一个直接前驱的顶点以下部分同构。任意两层之上都有公共的极限层 $l\prec\alpha$，$\iota(l,\cdot)$ 就是统一的升层，所以同构、对集与并都在 $l$ 后面固定的几层写出。幂集用后继层，无穷由层 0 给出，对任意公式的分离由 (T5) 给出，沿 $\prec$ 的归纳就是 (T8)。层序列由极限层的带标签并给出，重复的集合取最低层的那一个。

$\alpha=\lambda+\omega$ 时，$\lambda$ 与它以后的层之上没有公共的极限层，后一个解释用不上。

### 10.5 强度随 $\alpha$ 严格增加

**命题 10.5**。设 $\mathfrak N'$ 是层记号系统，$\prec$ 是线序，(N4) 成立，$\mathrm{Ar}$ 取标准的；$\mathfrak N$ 是它在 $p_0$ 处的截段，长度为极限序数 $\alpha$。
1. 〔推导〕$\mathrm Z$ 加“论域 $\{\langle p,x\rangle:p\prec p_0,\ x\in L(p)\}$ 是集合”，加“$\prec$ 对 $\omega$ 的子集满足归纳”，证明 $\mathrm{Con}(T_{\mathfrak N})$。理由：$\mathrm Z$ 对集合结构能定义满足关系；(T5) 由幂集，(T8) 由子集归纳。
2. 〔推导，概要〕有一个与 $\mathfrak N$ 无关的有限数 $m$，只要 $\mathfrak N'$ 从 $p_0$ 起还有 $m$ 层，则 $T_{\mathfrak N'}\vdash\mathrm{Con}(T_{\mathfrak N})$。理由：由 (N4)，$p_0$ 没有紧邻前元，所以是极限层，它就是 $T_{\mathfrak N}$ 的论域；它后面的 $m-1$ 层都是后继层，即依次取幂集，足够放下对这个论域的有限赋值和满足关系。

所以在 (N4) 之下，$\alpha$ 每增加有限个 $m$ 层，前提 $T_\alpha\vdash\Phi$ 就严格放宽（就相容性强度而言）。

**第 2 条不能去掉 (N4)**〔推导〕。取长度为极限的 $\mathfrak N$，在它后面接任意有限的 $m$ 层，类别全标成 2。得到的 $\mathfrak N'$ 仍满足 (N0)–(N3)：多出的记号在一切旧记号之后，可达性由旧记号的可达性再走有限步。新层的对象都是若干个标签套在 $T_{\mathfrak N}$ 的一个对象上，标签列的长度不超过 $m$。把这样的对象译成“标签列的编码，原对象”这样的一对，$T_{\mathfrak N'}$ 就在 $T_{\mathfrak N}$ 中得到解释：后继层没有增加，所以概括没有增加；算术句子不变。若 $T_{\mathfrak N'}$ 证明 $\mathrm{Con}(T_{\mathfrak N})$，则 $T_{\mathfrak N}$ 证明自己相容；$T_{\mathfrak N}$ 相容时，这与哥德尔第二不完备定理矛盾。

**L0 自己更强。** 由定理 A 的内部形式（第 5.2 节），对每个 $\mathfrak N$，L0 证明 `¬ Pf (AxT 𝔑 Ar) .bot`〔推导，程序核对〕；对 $\mathrm{ZT}_{\mathfrak N}$ 也一样（第 9.2 节的 `ConZ`）。算术化的 $\mathrm{Con}(T_{\mathfrak N})$ 由此得到：$\mathcal F$ 有限时，对推导的代码递归，把它译成 `Pf` 的证明〔推导，概要〕。由哥德尔第二不完备定理，$T_{\mathfrak N}$ 相容时不证明 $\mathrm{Con}(T_{\mathfrak N})$。所以没有哪个 $T_{\mathfrak N}$ 用尽 L0 的 $\Pi^0_1$ 定理，推论 A2 的逆命题对每个单独的 $\mathfrak N$ 都不成立。

### 10.6 长度的上确界

令 $|\mathrm{L0}|:=\sup\{|\mathfrak N|:\mathfrak N\text{ 是层记号系统，}\prec\text{ 是线序}\}$。若 L0 证明的 (N1) 都为真，则 $|\mathrm{L0}|$ 是递归序数，即小于 $\omega_1^{\mathrm{CK}}$〔推导，概要〕：层记号系统的全体是递归可枚举的，每一个都是递归良基关系，由 $\Sigma^1_1$ 有界性，它们的长度有共同的递归上界。它的具体值本文不知道〔未证〕。由第 2.6、2.7 节，它对 $\alpha\mapsto\varepsilon_\alpha$ 与 $\alpha\mapsto\Gamma_\alpha$ 封闭，所以大于 $\Gamma_0$。

用不可数的指标类型也绕不过这个界。极限层可以对任意 `J : Type` 取和（第 3.2 节），但理论 $T$ 中的公式只能谈到有名字的指标，要让 $T$ 知道这些指标的良基性，仍须在 L0 中证明可达性。经典意义上的良序（每个稳定谓词满足归纳）也不够：由 $\neg\neg$ 形式的归纳得不到 `Acc`，中间又缺双重否定移位〔推断〕。

## 11. 主定理

### 11.1 陈述

**定理 A**〔推导，程序核对；从带名字的推导到代码的一步是引理 5.3，〔推导〕；Lean 草图未编译〕。设 $\mathfrak N=(\mathrm{ix},\mathrm{lt},\mathrm{kd},\mathrm{pd})$ 是层记号系统：四个 L0 闭项，并且 (N0)–(N3) 在 L0 中有闭证明。设 $\mathcal F$ 是一族 L0 闭项 `Nat → … → Nat`，含 $\mathfrak N$ 的四个函数；$\mathrm{Ar}$ 是一组算术句子，每条的译式在 L0 中有闭证明。设 $T_{\mathfrak N}$ 是第 1 节的经典一阶理论，$\Phi$ 是第 7 节的句子。

若 $T_{\mathfrak N}\vdash\Phi$，则 L0 中有类型为 `∀ m, Rψ m = true` 的闭项。

更一般地，对一切 $T_{\mathfrak N}\vdash\varphi$，译式 $\varphi^*$ 在 L0 中有闭证明。前提也可以写成 $T_{\mathfrak N}\vdash\Phi_{\mathrm{ar}}^{\mathrm{Nat}}$，对每个 $\mathfrak N$ 和每个允许的 $\mathrm{Ar}$ 都行（第 7 节末）〔推导，另由程序核对〕。

**内部形式**〔推导，程序核对：`phi2.py` 的 `MAIN`〕。对每个 $\mathfrak N$，L0 中有一个固定的闭项
```lean
MAIN : ∀ Ar : Fm → Prop, (∀ a, Ar a → Sound a) → Pf (AxT 𝔑 Ar) PHI → ∀ m, Rψ m = true
```
$T_{\mathfrak N}\vdash\Phi$ 的推导经引理 5.3 变成 `Pf (AxT 𝔑 Ar) PHI` 的闭证明 `d`，所求闭项就是 `MAIN Ar hAr d`。两个检查器对任意满足 (N0)–(N3) 的 $\mathfrak N$ 核对了 `MAIN`，又对第 2 节序型为 $\omega$、$\varepsilon_0$、$\varepsilon_{\varepsilon_0}$、$\Gamma_{\varepsilon_0}$ 的四个系统各核对一次。后四次不留任何假设。`Ar` 取空时，前提中关于 `Ar` 的一条自动成立，得到
```lean
MAIN0 : Pf (AxT 𝔑 (fun _ => False)) PHI → ∀ m, Rψ m = true
```

**推论 A1（序数形式）。** 对下列 $\alpha$，存在序型为 $\alpha$、满足相容条件 (N4) 的层记号系统，所以“$T_\alpha\vdash\Phi$ 推出 L0 中有闭项”对写出的这个系统成立：
1. 一切 $2\le\alpha\le\varepsilon_0$，包括 $\omega\cdot n$、$\omega^2$、$\omega^\omega$、$\varepsilon_0$：第 2.5 节的系统及其截段；
2. $\Gamma_0$、$\Gamma_{\varepsilon_0}$、$\Gamma_{\Gamma_{\varepsilon_0}}$ 等等，以及它们以下的一切 $\alpha\ge2$：第 2.7 节的系统及其截段，其中 $\varphi_0(\Gamma_x)$ 的类别是后继，前驱是 $\Gamma_x$；
3. 任何由 L0 证明可达、并且满足 (N4) 的线序记号系统的长度。

证据分开写：(N0)–(N3) 与由此得到的闭项是〔推导，程序核对〕；(N4) 是〔推导〕，另在有限范围内〔精确〕核对（第 2.5–2.7 节）；序型是哪个序数，用到 Cantor 范式与 Veblen 函数的标准事实〔只凭记忆〕。去掉 (N4)，定理 A 仍对该系统成立，只是不能再把它的理论叫作 $T_\alpha$。

第 3 条是本文方法的精确边界。对 $\alpha\le\varepsilon_0$ 还有不用 `Acc` 大消去、不用证明无关性的写法，极限层改用基本列；它的主定理只有概要，没有写成证明项（第 3.6 节，〔推导，概要〕）。

**推论 A2（一切 $\Pi^0_1$ 句子）**〔推导，程序核对：`logic3.py` 的 `ThmA2`〕。设 $f\in\mathcal F$ 是一元的。若 $T_{\mathfrak N}\vdash\forall^{\mathrm n}m\,\hat f(m)=1$，则 L0 中有类型为 `∀ m, f m = 1` 的闭项。

证明。译式在 `natD m` 处的值是 `eqv (natD (f m)) (succD zeroD)`，用 `eqv_nat_iff`。∎

A2 给出一条捷径。`Rψ` 只用结构递归定义，是原始递归函数。把它（值改写成 $0,1$）放进 $\mathcal F$，把前提写成 $T_{\mathfrak N}\vdash\forall^{\mathrm n}m\,\hat R_\psi(m)=1$，末步就只有一行，不需要可表示性引理。代价是前提里的句子不再是用 $0,S,+,\cdot,\in$ 写出的初等句子，要由提供前提的人在 $T_{\mathfrak N}$ 中从 `Rψ` 的递归方程推出它。两种写法在标准取法的 $T_{\mathfrak N}$ 中等价〔推导，概要〕。

**定理 B**（第 9.2 节，〔推导，程序核对〕）是并列的结果：把 $T_{\mathfrak N}$ 换成集合论 $\mathrm{ZT}_{\mathfrak N}$，把 $\Phi$ 换成 $\Phi^{\mathrm{set}}$。它的内部形式是 `MAINZ`，核对方式与 `MAIN` 相同。

### 11.2 条件必须落在记号上

定理 A 的假设是“L0 证明 (N1)”，不是“$\alpha$ 够小”，也不是“$\prec$ 确实是良序”。后两种写法都会使定理失效。

**命题 11.2**〔推导〕。设 L0 相容。存在四个可计算函数，满足 (N0)(N2)(N3)（L0 可证），$\prec$ 确实是序型 $\omega$ 的良序，但相应的理论 $T$（$\mathrm{Ar}$ 只取这四个函数和 `bad` 的递归方程与 (N0)(N2)(N3)）证明一个 L0 不能证明的 $\Pi^0_1$ 句子。

证明。取可判定谓词 `bad k`：“$k$ 是 L0 中 `False` 的证明的代码”（$0,1$ 不是）。令 $q\prec p$ 当且仅当下面之一成立：
- 没有坏数 $\le\max(p,q)$，且 $q<p$；
- 最小坏数 $k_0\le\max(p,q)$，且要么 $q<p$ 而 $q<k_0$，要么 $q>p\ge k_0$。

即在第一个坏数之前照常，从它开始把次序倒过来。令 $\mathrm{ix}\equiv1$，$\mathrm{pd}(k+1)=k$，$\mathrm{kd}(0)=0$，$\mathrm{kd}(k+1)=1$ 当 $k\prec k+1$，否则取 3。(N0)(N2)(N3) 由定义成立。L0 相容时没有坏数，$\prec$ 就是 $<$，序型 $\omega$。

在 $T$ 中设有坏数，$k_0$ 是最小的。对公式 $\varphi(p):\equiv p<k_0$ 用 (T8)：若一切 $q\prec p$ 有 $q<k_0$，则 $p<k_0$，因为 $p\ge k_0$ 时 $p+1\prec p$ 而 $p+1\ge k_0$。所以 $\forall^{\mathrm n}p\,(p<k_0)$，取 $p:=k_0$ 得矛盾。于是 $T\vdash$“没有坏数”，即 $\mathrm{Con}(\mathrm{L0})$。由哥德尔第二不完备定理，L0 不证明它。∎

这也说明 L0 不证明这个 $\prec$ 的 (N1)。这个系统还满足 (N4)：没有坏数时，$k$ 就是 $k+1$ 的紧邻前元。所以单靠长度和 (N4) 也不能决定理论的强度，谈“$T_\alpha$”时必须指明记号。

### 11.3 能不能再往上

- **自然的上限。** 若某个 $T$ 证明 $\mathrm{Con}(\mathrm{L0})$，则“$T\vdash\pi$ 推出 $\mathrm{L0}\vdash\pi$”不可能对一切 $\Pi^0_1$ 句子 $\pi$ 成立（L0 相容时）〔推导〕。所以 A2 形式的定理不能对任意强的 $T$ 成立。$\Phi$ 是一条特定的句子，这个论证不说明 $\Phi$ 本身的情况。
- **对本方法的上限。** 就是第 10.6 节的 $|\mathrm{L0}|$。要推高它，只需要在 L0 中证明更长记号的可达性，定理 A 的其余部分不变。
- **替换与收集。** 不在这条路上（第 9.3 节）。

### 11.4 依赖清单与证据分布

| 部分 | 来源 | 证据 |
| --- | --- | --- |
| 记号系统、截段（第 1.1、2 节） | 新证 | (N0)–(N3)〔推导，程序核对〕；(N4)〔推导〕，有限范围〔精确〕 |
| `SEL` 的四个运算，`Acc` 递归，(U1)–(U3)、(K1)–(K3)、(J1)–(J3)（第 3 节） | 新证 | 〔推导，程序核对〕 |
| 等词、属于、层、标签（第 4 节，对应 L4–L7、L9） | 新证 | 〔推导，程序核对〕 |
| L1 的 `natEM`、`boolEM`，L3 的 Hedberg 论证，L8 | 照搬 | 〔推导，程序核对〕 |
| (T0)、(T1a)、(T3)–(T6)、(T8) 的译式（第 6 节） | 新证 | 〔推导，程序核对〕 |
| (T1b)、(T2)、(T7) 的译式 | 照搬 | 〔推导，程序核对〕 |
| 演算，引理 A–D，定理 S | 内容照搬；写成 L0 内部的形式是新的（第 5.2 节） | 〔推导，程序核对〕 |
| 公理与规则的代码等于正文的写法 | 另写的编码器 | 闭公理〔精确〕；公理模式与规则只在随机实例上〔精确〕 |
| 带名字的推导到代码（引理 5.3，第 9.2 节末的补充） | 新证 | 〔推导〕，没有写成证明项 |
| 定理 B：`V` 上的构造、语法、定理 S、公理、末步（第 9.2 节） | 新证 | 〔推导，程序核对〕 |
| $\Phi$ 的写法，`Rψ`，可表示性，末步（第 7 节） | 照搬，只改 `X0`、`X0_SD`、`mem_X0`；重写成证明项 | 〔推导，程序核对〕 |
| 前提写成 $\Phi_{\mathrm{ar}}$（第 7 节末） | 内容出自 [`rh-sentence-arithmetic-interface.md`](rh-sentence-arithmetic-interface.md)；用 $T_{\mathfrak N}$ 的公理重做 | 〔推导，另由程序核对〕，核对的是 $T_{\mathfrak N}$ 中的推导 |
| $\mathrm{Ar}$ 的可靠性 | 是定理的假设；取空时没有这一条 | — |
| `Rψ` 与书中谓词的对应 | 解释说明第 9.2 节 | 那里的〔推导〕，不属于 L0 中的证明 |
| 变换原始递归、PRA 可证 | 解释说明第 10 节 | 那里的说明，本文没有重做 |

“照搬”的部分在解释说明中有完整证明，另有一份[独立复核](rh-sentence-zero-axiom-interpretation-review.md)用第三个检查器核对过原来的塔。

本文其余的新结果：树序数指标的失效位置与修复（第 9.1 节），定理 B（第 9.2 节），收集模式的分析（第 9.3 节），推论 A2、命题 11.2，第 10 节的强度比较。强度比较中 $T_\omega$ 与 $T_{\lambda+\omega}$ 的情形依赖 [`rh-sentence-choice-elimination.md`](rh-sentence-choice-elimination.md) 的推论 1.5；主定理不依赖它。

**比解释说明多用的内核规则**〔只凭记忆〕。`Acc` 到 `Type 1` 的大消去，和定义的证明无关性。两者都不是公理。解释说明只用 `Nat.rec` 的大消去，证明无关性可以绕开。检查定理 A 的证明项时，只有十条声明用到证明无关性，名单见第 3.5 节末；定理 B 另有一条 `F_eqg`；第 9.1 节另有五条。第 3.6 节的写法可以不用它，也不用 `Acc` 的大消去，但它的主定理只有概要。

### 11.5 程序与重跑

目录 [`rh-sentence-tower-generalization-check/`](rh-sentence-tower-generalization-check/) 只含源码。Python 部分只用标准库，在 Python 3.13 下运行过。`rc.rs` 只用 Rust 标准库，用 rustc 1.97 编译过；没有 `rustc` 时脚本会报出，并只跑 Python 部分。

```
sh run_all.sh                 # 全部五部分，约 7–9 分钟
sh run_all.sh core            # 自测、陈述比较、数值核对、故意改坏的对照，约 4 分钟
sh run_all.sh premise         # 第 7 节末：前提写成 Φ_ar，约 1.5 分钟
sh run_all.sh tower           # 第 2–7 节、第 9.1 节：先 kernel.py，再 rc.rs，约 1 分钟
sh run_all.sh sets            # 第 9.2、9.3 节，同上，约 1.5 分钟
sh run_all.sh values          # 三个记号系统的闭项求值，与另写的序数算术比较，约 1 分钟
```
每个程序末行是 `RESULT: as stated` 或 `RESULT: FAILED`；脚本末行汇总。时间在一台 4 核机器上测得，同时有别的任务在跑，只供估计；五部分可以分开跑。`premise` 要用同级目录 `rh-sentence-arithmetic-interface-check/` 里的三个文件，缺了就报出并以失败结束。

| 文件 | 内容 |
| --- | --- |
| `kernel.py`、`lib.py` | 第一个检查器；常用的归纳类型与组合子 |
| `rc.rs`、`export.py` | 第二个检查器（独立复核者所写）；把证明项写成它的输入 |
| `run.py` | 选一组引理从头检查，并核对留下的假设恰是所列的 |
| `omega.py`、`eps0.py`、`eps0b.py`、`epsx.py`、`epsx2.py`、`gam.py`–`gam4.py`、`trunc.py` | 第 2 节的记号系统；第 1.1 节的截段 |
| `layers.py`、`tower.py`、`atoms.py`、`axioms.py`、`direct.py` | 第 3、4、6 节；层方程的直接写法（对照） |
| `logic.py`、`logic2.py`、`logic3.py` | 第 5.2 节的语法、演算、定理 S 与公理的代码 |
| `rpsi.py`、`arith.py`、`phi.py`、`phi2.py`、`phi3.py`、`reduce.py` | 第 7 节；第 9.2 节末步表格的右列 |
| `oneway.py`、`hil_T.py`、`neg.py`、`cmp_code.py` | 第 7 节末（独立复核者所写）：$T_{\mathfrak N}$ 中的推导；展开成第 1.2 节的演算；误用的对照；与 `PHI` 的比较 |
| `fol.py` | 自然演绎检查器，由复核者从同级目录 `rh-sentence-arithmetic-interface-check/` 的同名文件改成，公理换成 $T_{\mathfrak N}$ 的 |
| `jrec.py`、`trees.py`、`trees2.py`、`coll.py` | 第 3.6、9.1、9.3 节 |
| `vsets.py`–`vsets3.py`、`zsyn.py`–`zsyn3.py`、`zcalc.py`、`zax.py`、`zmain.py` | 第 9.2 节 |
| `statements.py` | 公理、规则与 $\Phi$ 的代码同正文写法比较 |
| `check_cnf.py`、`check_gam.py`、`check_fs.py`、`values.py` | 记号系统的有限核对 |
| `selftest.py`、`mutate.py` | 检查器的自测；故意改坏的对照 |

**必须失败的对照**〔精确〕。它们用来确认检查有分辨力：
- `mutate.py` 每次在副本里改坏一处，共 66 处（证明 41 处，检查器 23 处，公理的写法 2 处），全部被发现；
- `selftest.py` 有 67 个应拒绝、13 个应接受的样例，结果全部相符；
- `neg.py` 有六种误用，包括去掉 $1^-=0$，必须全部被拒绝；
- `check_gam.py wrong` 把 $\varphi_0(\Gamma_x)$ 标成极限，必须报出“类别 2 却有紧邻前元”；`values.py … wrong` 写出的三条错误类别必须被 `rc.rs` 拒绝，并且只拒绝这三条；
- `direct.py` 的直接写法在“归约时展开定理”的方式下必须被 `rc.rs` 拒绝，并且只拒绝这一条。

## 12. 没做成的部分与限制

### 12.1 没有做的

1. **没有编译。** 写作环境没有 Lean，全部 Lean 代码是草图，其中的 `match`、策略和 `▸` 没有检查过；检查过的是程序里带显式动机的证明项。编译时风险最高的地方是 `lay_eqg` 中 `cases h` 之后的 `rfl`，以及 `sumN`、`ext`、`iot` 中带等式参数的 `Bool.rec`。
2. **`noncomputable`。** `lay`、`Ly`、`iot` 等用 `Acc.rec` 直接写时要加 `noncomputable`〔只凭记忆：编译器不为 `Acc.rec` 生成代码〕。它不影响公理审计。
3. **引理 5.3 没有写成证明项。** 从带名字的推导到代码的这一步（以及第 9.2 节末的补充）只有书面证明。程序只核对了它的出发点：公理的代码与正文写法相同，规则在随机实例上相同。前提写成 $\Phi_{\mathrm{ar}}$ 时，这一步同样是手工的（第 7 节末）。
4. **Bachmann–Howard 序数及以上的可达性没有写**〔未证〕。写出来的是对 $\beta\mapsto\Gamma_\beta$ 的封闭（第 2.7 节）。定理 A 要用于更大的记号，唯一的缺口是 (N1)。各记号系统的序型用到 Cantor 范式与 Veblen 函数的标准事实，这些只凭记忆；定理 A 的证明不用它们。
5. **(N4) 没有写成 L0 命题。** 第 2 节各系统满足 (N4) 的证明只有书面推导和有限核对。定理 A、定理 B 不用它。
6. **“列”写法的主定理**只到〔推导，概要〕。引理 3.6 已经完整证明并核对；(J1)–(J3) 的“列”版本和标签含 $n$ 的 (T4a–c) 没有逐条写出。两种极限层写法的理论之间的互相解释也没有证明〔未证〕。
7. **树指标理论 $T_{\mathcal O}$** 的公理只列了内容，译式只到〔推导，概要〕。它是否比全体 $T_{\mathfrak N}$ 证明更多的 $\Pi^0_1$ 句子，不知道〔未证〕。
8. **没有证明收集模式在完整的 L0 中不可证。** 得到的是方法一级的不可能性（命题 9.3b，〔推导，概要〕），以及条件性的结论：若 $\mathrm{ZF}\vdash\mathrm{Con}(\mathrm{L0})$，则不可证。关于一个宇宙的片段的精确强度只凭记忆。
9. **第 10 节**的互相解释与算术句子的比较只写了路线。$T_\omega$ 与 $T_{\lambda+\omega}$ 的两种情形靠折叠层号，见 [`rh-sentence-choice-elimination.md`](rh-sentence-choice-elimination.md) 第 1 节：那里对 $\mathcal T$ 写了完整证明；对只有有限层的塔给了概要，推导补在它的[复核](rh-sentence-choice-elimination-review.md)第 8 节；对一般的 $\lambda$ 没有写。$|\mathrm{L0}|$ 与 $\mathrm{ZT}_{\mathfrak N}$ 的精确长度不知道。
10. **定理只搬运证明。** 前提 $T_{\mathfrak N}\vdash\Phi$ 的推导，对任何 $\mathfrak N$ 都还没有人给出。黎曼猜想已有的 Lean 证明用到 `propext`、`Quot.sound`、`Classical.choice`，不是 $T_{\mathfrak N}$ 中的推导。把塔加长只是放宽了前提：一个证明若只用到 $V_{\omega+\alpha}$ 以内的对象（$\alpha$ 是第 2 节那样写出的记号系统的长度），不用选择、不用替换，就可以搬进一座足够长的塔〔推导，概要〕：$\alpha$ 是极限的极限时长为 $\alpha$ 的塔就够，否则加长到下一个极限的极限（第 10.2 节）。
11. **选择公理。** $T_{\mathfrak N}$ 与 $\mathrm{ZT}_{\mathfrak N}$ 都不含选择。加长的塔上能不能消去选择，本文没有做；见同目录的 [`rh-sentence-long-tower-choice-elimination.md`](rh-sentence-long-tower-choice-elimination.md)。

### 12.2 凭记忆的内核规则，记错时影响哪一步

| 规则 | 用在哪里 | 若记错 |
| --- | --- | --- |
| `Acc` 可以消去到 `Type 1` | `layA`（第 3.3 节）；第 9.2 节的 $\mathrm{Rec}^{\mathfrak N}$ | 第 3.3 节以后与定理 A 都要改。$\varepsilon_0$ 以下可以换成第 3.6 节的写法，但它的主定理只有概要。定理 B 只失去 (Z7) |
| 定义的证明无关性 | 第 3.5 节末的十条声明，`F_eqg`，第 9.1 节的五条 | `lay_eqg`、`F_eqg` 没有替代写法；其余可以用 Hedberg 论证改写 |
| 内核归约时展开定理 | 第 3.3 节的警告 | 若不展开，对具体系统直接用 `rfl` 也可以；`lay_eqg` 再代入的写法两种情形都通过 |
| `Eq` 可以消去到 `Type` | 搬运 `cst`（第 3.5 节） | 第 3.5 节以后要改 |
| `Prop` 非直谓；`A → Prop : Type` | `powL`、(T5)、分离与幂集 | 概括不成立 |
| 归纳类型的宇宙规则 | `SEL`、`V` 在 `Type 1`，`D` 在 `Type` | 论域要换宇宙 |
| 严格正性 | `Acc`、`Fm`、`Sy`、`V`、`Pf`、`AxT` | 语法与推导类型要重写 |
| 函数的 η | 定理 A 一侧不用，第 9.2 节用三次 | 影响很小 |

### 12.3 两个检查器可信到什么程度

〔程序核对〕的意思是：证明项在 `kernel.py` 和 `rc.rs` 中都通过。它不能代替 Lean 内核。

**规则。** 两者的宇宙都没有累积性，与 Lean 相同；都不实现 `Nat` 字面量、结构的 η 和商类型，本文的证明项不用这些。`rc.rs` 有三个开关：按记忆中 Lean 的次序比较、归约时展开定理、K 式归约。每个目标都用两种方式查过；序型 $\omega$ 的系统上端到端的两个目标（`logicn`、`ztn`）用全部八种组合查过。除去故意设的对照，没有一处拒绝。

**`kernel.py` 与证明出自同一位作者。** 它有过错误，都已改正，并放进自测：
- 比较两个函数时，代进去的新变元可能与另一边的自由变元重名，于是把 `fun y => y` 与 `fun y => x` 判为相等。这是一个可靠性错误。
- 实现上有八处宽松：
  1. 归纳类型能否大消去由人填写，不核对；
  2. 类型先缓存后检查，第一次报错之后再引用就通过；
  3. 接受负的宇宙层级；
  4. `assume` 可以覆盖已有的名字；
  5. 正性检查写成 `assert`，在 `python -O` 下失效；
  6. 不核对参数个数是否超过类型的自变量个数，超过时归约错位一格；
  7. 指标个数只按第一次用到的层级计算，类型的指标个数随层级变化时，别的层级归约取错位置；
  8. 带层级参数的类型登记时只查层级 1，别的层级上的构造子可以提到更晚登记的类型，藏起一对互相递归、不严格正的类型。

  在没有改正的版本里，第一、二、三、六、八处能造出 `False` 的闭证明；第七处会接受一条按正确规则是 $0=1$ 的等式，但没有由它造出 `False`。现在大消去由程序计算；检查通过才登记；指标个数按层级分别计算；归纳类型与它的构造子只许提到比自己先登记的常量，构造子还可以提到自己；其余情形一律拒绝。

改正前后，证明项都没有用到这些漏洞。`rc.rs` 自己判定正性、宇宙与大消去，结果相同。对后三处另有三条理由：`rc.rs` 没有这三处漏洞，把三个样例导出给它，全部被拒绝（导出没有收在这里），而本文的全部导出它都接受；证明里带层级参数的归纳类型只有 `Exists`、`Eq`、`Sigma`、`Acc`，写法对层级一致；补好以后全部重跑，结果不变。

自测有 67 个应拒绝的样例和 13 个应接受的对照（`selftest.py`）；另有 66 处故意改坏全部被发现，其中 23 处改的是检查器本身（`mutate.py`）。

**`rc.rs` 由独立复核者另写**，与 `kernel.py` 没有共用代码，比较次序同样凭记忆。复核者还对它作过两项检查，程序没有收在这里：6000 对随机项的定义相等判断与标准答案一致；在导出的证明里随机改动一个应用项，516 次全部被拒绝。

**两者共用的只有导出程序 `export.py`。** 若它写错了项，`rc.rs` 查的就是写错后的项。所以脚本让 `rc.rs` 印出 `MAIN0`、`MAIN`、`ThmA`、`Con`、`ThmA2`、`MAINZ0`、`MAINZ`、`ThmB`、`ConZ`、`ThmB2` 的类型，可以与第 9.2、11.1 节直接对照；并审计它们没有未证的假设，从 `Prop` 到更高宇宙的消去只有 `Eq` 与 `Acc`。

### 12.4 走过的错路

写在这里，免得重走。
- **数字写成独立的常元。** 语法里每个数都有常元 `.cn n`，把公理中的 $1$、$2$ 写成 `.cn 1`、`.cn 2` 看起来无害，但没有公理说 `.cn 2` 等于 `SS0`。反例：在标准模型中把 `.cn 2` 解释成 7，$\iota$ 恒取 0，则这样写的公理全真，而第 1.3 节的 (T4a) 为假。引理 5.3 对那样的代码不成立。
- **对具体系统直接用 `rfl` 证明层方程。** 可达性证明若对变元就能化成 `Acc.intro …`，会被展开定理的检查器拒绝（第 3.3 节）。
- **按读出的序数值核对类别。** $\varphi_0(\Gamma_x)$ 曾被标成极限。单看它的值不会发现问题；要按次序找紧邻前元，才看出它是 $\Gamma_x$ 的后继（第 2.7 节）。
- **以为长度决定强度。** (N0)–(N3) 不管类别与次序是否相容，所以才需要 (N4)（第 1.1、10.5 节）。
- **用树序数作指标，等词仍取 Lean 的等式。** 稳定性证不出来，要换成集合体关系（第 9.1 节）。
