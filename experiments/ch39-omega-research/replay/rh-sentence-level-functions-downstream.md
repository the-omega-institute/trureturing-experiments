# 连续性引理的下游：每一族的公共层数界

让类型层判据的级依赖变元以后，冻结的 RH 与 GRH 证明里的连续性引理 `IsCohomContinuous.of_atlas` 在骨架上通过，条件是：凡把“连续性”用在一族相对仿射的函子上，这一族的见证要有对全族公共的层数界（`rh-sentence-level-functions.md` 第 5.4 节）。那篇说明第 6 节把下游留作没有核对的一项。本文把源码里用到连续性的地方找全，逐处写出那一族、相对仿射的出处与公共的界。

**结论见第 0 节。** 本文只读源码，没有运行 Lean，没有打开 Mathlib 或任何文献。正文的清单是手工读出来的；第二位读者另用程序重找了调用点，并把其中一条引理写进玩具检查器的骨架（`rh-sentence-level-functions-downstream-review.md`，程序在 `rh-sentence-level-functions-downstream-check/`）。

**依据**，都只读：
- **级函数说明**：`rh-sentence-level-functions.md`，下文写“说明第几节”。
- **证明源码**：上游仓库提交 `5b9c2464e7a1cfcb9c92fb569ba213d67bc074ff`，目录 `D5/S3/Zeros/GRH/Lib/`。下文只写文件名与行号。文件名的缩写：
  `CA` = `Cohomology/Etale/ContinuityAtlas.lean`，`AT` = `Cohomology/Etale/AcyclicTests.lean`，`CC` = `Cohomology/Etale/ConnectedComponents.lean`，`PF` = `Cohomology/Etale/ProperFunctors.lean`，`VD` = `Cohomology/ProperBaseChange/ValuativeDensity.lean`，`PB` = `Cohomology/ProperBaseChange/ProperBaseChange.lean`，`FE` = `Cohomology/ProperBaseChange/FieldExtension.lean`，`NP` = `Cohomology/ProjectiveLine/NormalizationPullback.lean`，`CR` = `PadicComparison/CrystallineFrobenius/CrystallineCohomology.lean`。

**证据标注。**〔读源码〕：读了上面那个提交的文本，写出的是源码里有的东西。〔推导〕：自己推导，步骤写出。〔凭记忆〕：Lean 或 Mathlib 的事实，没有查库，集中列在第 6 节。〔精确：骨架〕：第二位读者的程序 `u3_skeleton.py` 在玩具检查器上的运行，只说明骨架，不是对真实源码的检查。〔未核〕：没有检查。

本文由一位作者写成。第二位读者以找错为目的逐条重查：调用点的清单是全的，十处都有公共的界，没有找到无界的族；要改的是第 4 节的几张清单与一条公式，另有十几处措辞、标注与行号。这些都已改进正文，改了什么列在第 8 节。复核保留读者的原话，其中的行号指改正以前的稿子。

---

## 0. 结论

```
用到连续性的地方（文本搜索，共 4 条声明、10 个调用点）
   │ 每处：一族相对仿射的函子，见证的层数要有公共的界
   ▼
这十处里，相对仿射的出处只有三种
   ├─ 零点与单位的轨迹（AT 45）──────▶ 见证是点所在的环的局部化再取商：代价是常数 c0
   ├─ 环映射 B → C 给出的 h_C → h_B ──▶ 见证是 a ⊗_B C：代价 rk C 加常数；全族的 C 都是同一个环 T 的子代数
   └─ 调用者的假设 ──────────────────▶ 假设改成带公共的界；它的调用者给的都是第一种
   ▼
十处的每一族都有公共的界：常数 c0，或 rk T 加常数（T 是语境里一个层数有限的环）
```

1. **调用点找全了（在文本搜索的意义上）。** 不分大小写搜 `CohomContinuous`，它出现在 6 个文件里（分大小写时 `IsCohomContinuous` 只在 3 个文件里，另外 3 个里是引理名 `isCohomContinuous`）。把连续性当假设用的声明有 4 条：`of_isRelAffine`、`isFilteredColimit_antitoneFamily`、`isFilteredColimit_adjoin`（都在 `CA`）与 `Components.isCohomEquiv_of_connected`（`CC`）。它们一共被调用 10 次（第 3 节）。第二位读者换三种办法重找（把声明切成陈述与证明分开查名字；查定义展开后的形状；查带标签的引理与语境里的假设），结果相同。〔读源码〕
2. **第 3.2 节的十处里，每一处的族都有公共的界。** 界只有两种：一个与族、与点都无关的常数 $c_0$；或者 $\mathrm{rk}\,T$ 加常数，$T$ 是语境里一个层数有限的环，族里的环都是 $T$ 的子代数。没有一处的族是无界的。其中第 1、2 号是单个态射，不是族。第 3.3 节的代价 $w$ 另计：`PF` 94、65 是 $\mathrm{rk}\,T$ 加常数（见证不是 $T$ 的子代数），`VD` 563 是 $\mathrm{rk}\bigl(\prod_iB_i\bigr)$ 加常数。〔读源码〕〔推导〕〔凭记忆：库里各构造的代价〕
3. **产生相对仿射的声明各有确定的代价**（第 2 节）：4 条是常数 $c_0$，2 条保持代价不变，1 条相加，1 条是 $\mathrm{rk}\,T$ 加常数；库里的 3 条引理分别是 $0$、$\mathrm{rk}\,C$ 加常数、以及“对角线的代价加 $\mathrm{rk}\,T$ 加 $c_\otimes$”。〔读源码：见证〕〔推导〕〔凭记忆：代价是常数〕
4. **要带上代价的声明**（第 4 节）：2 条定义、14 条引理的陈述要改；另有 6 条引理陈述不变、证明里要给出具体的界；1 条引理（`PF` 40）不用给界，但拆开见证的两行要跟着新定义改写；库里 7 组引理要有带界的版本，其中 `map` 与 `of_diag` 要用写明的张量积重证，不能只添标注。这比说明第 5.4.2 节点名的两条（`IsRelAffine.comp` 与 `map`）多，那里说的是“至少”。〔读源码：用在哪里〕〔凭记忆：库里怎样写〕
5. **与摸底的复核的关系。** `rh-sentence-frozen-proof-level-survey-review.md` 第 3.6 节已经有一张下游用法的表，判定“都套得进去”。本文写的时候没有读那一节，是独立的第二遍，判定相同；多出来的东西见第 5 节。
6. **限度。** 这是读源码得到的，不是机器结果。“常数”“加常数”都依赖库里局部化、商环、张量积、子代数、乘积的构造方式，这些只凭记忆。文本搜索看不见策略自动补上的引用（第 1.3 节）。骨架上的运行只说明骨架。

---

## 1. 要查的是什么，怎样找

### 1.1 代价

照说明第 5.4.2 节：态射 $f:X\to Y$ 相对仿射、**代价不超过 $v$**，是说对站点里每个环 $a$ 与每个 $g:h_a\to Y$，纤维积 $h_a\times_YX$ 由一个环 $b$ 表示，并且 $\mathrm{rk}\,b\le\mathrm{rk}\,a+v$。源码的 `IsRelAffine`（`AT` 33）没有这个界。

连续性（`CA` 53–55）量在一切滤过的逆系统 $D:J^{\mathrm{op}}\to\mathrm{Over}\,X$ 上，假设是每个 $(D_j).\mathrm{hom}$ 相对仿射。带级以后它量在“有公共代价 $v$ 的系统”上，$v$ 是任意的自然数（说明第 5.4.2 节），或者写成选择定义的层函数（说明第 5.4.3 节）。两种写法对下游的要求相同：**把连续性用在一个系统上的人，要说出这个系统的一个公共的 $v$。** $v$ 可以是语境里的层函数，例如 $\mathrm{rk}\,T+3$，只要它不依赖 $j$。指标范畴 $J$ 自己的层数也要有限；十处都满足：指标是理想的集合的子集、`aicSubrings γ` 的子集、`Finset M`、`Finset T`。〔读源码〕〔推导〕

所以要查两件事：谁把连续性用在系统上；那个系统里各个 $(D_j).\mathrm{hom}$ 的相对仿射是从哪条声明来的，那条声明的代价是什么。

### 1.2 找法

在固定提交的目录 `D5/S3/Zeros/GRH/` 下做文本搜索，不分大小写找 `CohomContinuous`：6 个文件，`CA` 11 行、`PB` 3 行、`FE` 2 行、`PF` 2 行、`CR` 1 行、`CC` 1 行。〔读源码〕

- 类型里写着 `IsCohomContinuous` 的声明：`CA` 的定义与 4 条引理（`of_isRelAffine` 63，`isFilteredColimit_antitoneFamily` 71，`isFilteredColimit_adjoin` 91，`of_atlas` 106），`CC` 187 的 `Components.isCohomEquiv_of_connected`，`PF` 94 的 `IsProperOver.isCohomContinuous`。结论是连续性的有三条：`of_atlas`、`isCohomContinuous` 与 `of_isRelAffine`。把连续性当假设的有 4 条：`of_isRelAffine`（它两边都占）、`isFilteredColimit_antitoneFamily`、`isFilteredColimit_adjoin`、`Components.isCohomEquiv_of_connected`。
- 再按名字搜这 4 条与 `of_atlas`、`isCohomContinuous` 的调用，得到第 3 节的表。
- `IsRelAffine` 这个词出现在 5 个文件里（`AT`、`CC`、`CA`、`PF`、`VD`）。带点记号的用法（`.preimage`、`.baseChange`、`.comp`、`.map uliftCoyoneda`、`.of_isIso`、`.of_diag`、`id_mem`）不含这个词，另按这些名字搜过。

### 1.3 文本搜索看不见的

- `IsCohomContinuous` 是一条定义，不是类型类，所以类型类查找不会自动用它。
- 策略（`tauto`、`aesop`、`simp`、`grind`）可以用语境里的假设。类型是连续性的假设只出现在上面 4 条引理里，这 4 条的证明我逐行读过：连续性都是写明了用的（`CA` 64 的 `hY (c := …)`、75 与 96 的 `h (…)`，`CC` 204–205）。别的声明的语境里没有这种假设，只有一处例外：`of_atlas` 自己的归纳假设 `ih`（`CA` 108、125），那是低一级的连续性，写成展开的形状，说明第 5.4 节已经处理。`CA` 77 用 `by tauto` 从假设 `ht` 得到“每个成员相对仿射”，那是相对仿射的假设，带级以后公共的界随 `ht` 一起传过去。
- 没有编译后的依赖闭包，所以“没有别的用法”只到文本为止。〔未核〕第二位读者把这一项收窄了（程序 `hidden.py`）：与连续性、相对仿射有关的 18 条声明都不带标签，目录里 970 条 `attribute` 语句没有一条提到它们；产生连续性的项在证明里共 9 行，都直接写在项里，没有用 `have` 或 `let` 放进语境；直接或间接导入 `CA` 的模块只有 94 个。`simp`、`aesop`、`grind`、`tauto` 只用带标签的引理、写出名字的引理与语境里的假设〔凭记忆〕，所以别处不会悄悄用上连续性〔推导〕。

---

## 2. 产生相对仿射的声明，各自的代价

记 $c_{\mathrm{loc}}$、$c_{\mathrm{quo}}$、$c_\otimes$、$c_{\mathrm{sub}}$、$c_\Pi$ 为库里局部化、商环、张量积（推出）、子代数、有限乘积的层数代价：结果的层数不超过输入的层数的最大值加这个数；乘积的输入包括指标类型。它们是常数这件事只凭记忆（第 6 节）。$c_0:=c_{\mathrm{loc}}+c_{\mathrm{quo}}$。

| 号 | 声明 | 位置 | 见证 | 代价 | 证据 |
| --- | --- | --- | --- | --- | --- |
| P1 | `isRelAffine_of_zero_unit_locus` | `AT` 45–54 | 点 $y\in Y(R)$ 处：`Localization (.closure N)` 再对 `span (algebraMap '' A)` 取商，$R$ 是点所在的环 | $c_0$，与 $U$、$y$、$A$、$N$ 无关 | 〔读源码〕见证；〔凭记忆〕代价 |
| P1a | `isRelAffine_zeroPoints` | `AT` 56–57 | P1，$N=\varnothing$ | $c_0$ | 〔读源码〕见证；〔凭记忆〕代价，同 P1 |
| P1b | `ResiduePlace.isRelAffine_killingPlaces` | `VD` 181–183 | P1，$N=\varnothing$ | $c_0$ | 〔读源码〕见证；〔凭记忆〕代价，同 P1 |
| P1c | `ResiduePlace.isRelAffine_placesFiniteOn` | `VD` 197–201 | P1 | $c_0$ | 〔读源码〕见证；〔凭记忆〕代价，同 P1 |
| P1d | 当场写的两处 | `FE` 99；`NP` 325–327 | P1（`FE`：$A=\varnothing$；`NP`：$N=\varnothing$） | $c_0$ | 〔读源码〕见证；〔凭记忆〕代价，同 P1 |
| P2 | `IsRelAffine.baseChange` | `AT` 35–36 | 与原来的同一个环 | 不变 | 〔推导〕见下 |
| P3 | `IsRelAffine.preimage` | `CC` 147–149 | 由 P2 | 不变 | 〔读源码〕见证；〔推导〕代价，同 P2 |
| P4 | `IsRelAffine.comp` | `AT` 38–39 | 先后两次取见证 | 相加 | 说明第 5.4.2 节 |
| P5 | 库的 `map`（`.map uliftCoyoneda _`） | 用在 `CA` 99、134，`VD` 564 | 环映射 $B\to C$，点 $B\to a$：$a\otimes_BC$ | $\mathrm{rk}\,C+c_\otimes$ | 〔凭记忆〕 |
| P6 | 库的 `of_isIso`、`id_mem` | 用在 `CA` 133、134，`VD` 545 | $a$ 自己 | $0$ | 〔凭记忆〕 |
| P7 | `IsProperOver.isRelAffine_pointMap` | `PF` 32–36 | 见下 | $\mathrm{rk}\,T+c_\otimes+c_0$ | 〔读源码〕〔推导〕〔凭记忆〕 |

P1 的见证里，子集 $A$、$N$ 只决定一个理想与一个子幺半群，它们的大小不进入层数。第二位读者在骨架上核对了 P1、P5、P7 三条的代价：级取 $\mathrm{rk}\,R$、$\mathrm{rk}\,a+\mathrm{rk}\,C$、$\mathrm{rk}\,a+\mathrm{rk}\,T$ 时通过，后两条写成常数时拒绝。〔精确：骨架〕

**P2。** $q:V\to W$ 是 $p:X\to Y$ 沿 $u:W\to Y$ 的拉回。对 $g:h_a\to W$，$h_a\times_WV$ 就是 $h_a\times_YX$（沿 $u\circ g$），两个拉回方块拼起来。所以 $p$ 在点 $u\circ g$ 处的见证也是 $q$ 在点 $g$ 处的见证，层数的界不变。源码引用库的 `of_isPullback`；带级的版本要照这个理由重证。〔推导〕

**P5。** $h_C\to h_B$ 沿 $h_a\to h_B$ 的拉回由推出 $a\otimes_BC$ 表示。张量积是 $a\times C$ 的有限列表的商〔凭记忆〕，层数不超过 $\max(\mathrm{rk}\,a,\mathrm{rk}\,C)+c_\otimes\le\mathrm{rk}\,a+\mathrm{rk}\,C+c_\otimes$，与 $B$ 无关。所以它的代价不是常数，是 $\mathrm{rk}\,C$ 加常数；说明第 5.4.2 节已经指出固定代价时它为假。

**P7。** $Z$ 在 $D$ 上真（`IsProperOver`），$y\in Z(T)$。源码：`.of_diag`，套在 P1 的一次拉回上（P1 用的是真性的第一个分量：两个点相等的轨迹是一个理想的零点）。即对角线 $Z\to Z\times Z$ 相对仿射、代价 $c_0$；$h_T\to Z$ 沿 $h_a\to Z$ 的拉回是对角线沿 $h_T\times h_a\to Z\times Z$ 的拉回，$h_T\times h_a$ 由 $T\otimes_{\mathbb Z}a$ 表示。所以见证是 $T\otimes a$ 的局部化的商，层数不超过 $\max(\mathrm{rk}\,T,\mathrm{rk}\,a)+c_\otimes+c_0$。`.of_diag` 怎样证只凭记忆；$T$ 是语境里的变元，层数有限。造出真性（也就是造出这个 $T$）的那些引理自己标不标得出级，本文没有核，见第 7 节。

---

## 3. 调用点，逐处

### 3.1 把连续性当假设的四条声明

| 号 | 声明 | 位置 | 系统 | 带级以后 |
| --- | --- | --- | --- | --- |
| U1 | `IsCohomContinuous.of_isRelAffine` | `CA` 63–64 | 原来的系统逐个与 $q$ 复合（`(map q).mapCone c`，相对仿射由 `.comp h`） | 原来的界是 $v$、$q$ 的代价是 $u$ 时，新系统的界是 $v+u$（P4）。$u$ 写进假设 `h` |
| U2 | `isFilteredColimit_antitoneFamily` | `CA` 71–77 | 一族递减的子函子 $V_{D(j)}$ 的含入 | 假设 `ht : ∀ j, IsRelAffine (V j).ι` 要改成对全体 $j$ 公共的 $v$ |
| U3 | `isFilteredColimit_adjoin` | `CA` 91–99 | $t$ 跑遍 $T$ 的有限子集，$S'=$ `adjoin S t`，系统是 $X\times_{h_R}h_{S'}\to X$ | 陈述不变。相对仿射由 P5 再拉回（P2），代价 $\mathrm{rk}\,S'+c_\otimes$；$S'$ 是 $T$ 的子代数，所以公共的界是 $\mathrm{rk}\,T+c_{\mathrm{sub}}+c_\otimes$ |
| U4 | `Components.isCohomEquiv_of_connected` | `CC` 187–205 | $U_a$，$a$ 跑遍 $R$ 的理想；204 行对 $Y$ 用 U2，205 行对 $X$ 用 U2（$U_a$ 的原像，P3） | 假设 `r : ∀ a, IsRelAffine (U a).ι` 要改成公共的 $v$；原像的界相同 |

U3 里的 $T$：引理的参数，带 `[CommRing T] [Algebra S T]`，`S.mkUnder (adjoin S ·)` 把它的子代数放进 `Under S`，所以 $T$ 与站点的环在同一个宇宙，带级以后层数有限。〔读源码：类型〕〔推导：层数有限〕

U3 的界里 $\mathrm{rk}\,T$ 去不掉。骨架上界取 $\mathrm{rk}\,T$ 或 $\mathrm{rk}\,T+3$ 时通过，不依赖 $T$ 的常数 0、1、2、3、5、9、20 全部拒绝〔精确：骨架〕。这不只是检查器的脾气：取 $X=h_R$，$R$ 是素域，$S=T=K$ 是任意大的域，$t=\varnothing$，$a=R$，表示环同构于 $K$；层数不超过 $\mathrm{rk}\,R$ 加常数的环元素个数有上界，$K$ 可以更大。所以与 $S$、$T$ 都无关的常数真的不行。换成 $\mathrm{rk}\,S$ 加常数则要换见证（`adjoin S t` 在 $S$ 上有限生成，可以写成多项式环的商），那是改证明，不是添标注。〔推导〕〔凭记忆：多项式环的代价是常数〕（这一段出自第二位读者。）

### 3.2 十个调用点

| 号 | 位置 | 调用 | 族 | 相对仿射的出处 | 公共的界 |
| --- | --- | --- | --- | --- | --- |
| 1 | `PB` 53–54 | U1 | $q$ 是 `zeroPoints` 的原像的含入 | P1a、P3 | $u=c_0$ |
| 2 | `PB` 115–116 | U1 | $q$ 是 `killingPlaces` 的含入 | P1b | $u=c_0$ |
| 3 | `CC` 204 | U2 | $U_a$，$a$ 在一条理想的链里 | U4 的假设 | 由 U4 的调用者给出 |
| 4 | `CC` 205 | U2 | $U_a$ 沿 $u$ 的原像 | U4 的假设、P3 | 同上 |
| 5 | `PB` 115–117 | U2 | `placesFiniteOn z J B`，$B$ 跑遍 `aicSubrings γ` | P1c | $c_0$ |
| 6 | `FE` 98–99 | U2 | `unitPoints q I`，$I$ 是有限子集的像 | P1d | $c_0$ |
| 7 | `FE` 58 | U3 | $T$ 是 $S$ 上的代数闭域，`φ : S ⟶ T` 的靶 | P5、P2 | $\mathrm{rk}\,T+c_{\mathrm{sub}}+c_\otimes$ |
| 8 | `CR` 89 | U3 | $T=\Omega$，`AlgebraicClosure ℚ`（`ClassField/Places/GaloisDefs.lean` 29） | P5、P2 | $\mathrm{rk}\,\Omega+c_{\mathrm{sub}}+c_\otimes$，一个固定的数〔凭记忆：代数闭包的层数有限〕 |
| 9 | `PB` 52–54 | U4 | $U_a=$ `killingPlaces z a` | P1b | $c_0$ |
| 10 | `VD` 542–545 | U4 | $U_a=$ `zeroPoints (𝟙 (reprBy A)) a` | P1a | $c_0$ |

第 3、4 号的界来自 U4 的假设，U4 只在第 9、10 号被调用，两处给的都是 $c_0$。所以**十处都有公共的界**。第 1、2 号没有族，是单个态射：那里“公共的界”说的是新系统的界 $v+u$ 里的 $u$ 与 $j$ 无关。U1 自己的证明（`CA` 64）把 `hY` 用在复合以后的系统上，界是 $v+u$，已列在第 3.1 节。〔读源码〕〔凭记忆：界的常数部分〕

第 5 号在 `proper_base_change`（`PB` 37–140）的证明里，那里先用 U1（第 2 号）得到 `killingPlaces` 上的连续性，再用 U2。第 6 号的指标函子是 `(monotone_image.comp Finset.coeEmb.monotone).functor`，族仍是 `unitPoints q` 在各个 $I$ 上的值。

### 3.3 结论是连续性的声明

结论是连续性的有三条。`of_isRelAffine` 同时把连续性当假设，已在第 3.1 节。另两条（`of_atlas` 与 `isCohomContinuous`）不消耗一族，但 `of_atlas` 的假设 `r` 自己要带代价 $w$（说明第 5.4.2 节的表）。

| 位置 | `r` 是什么 | $w$ |
| --- | --- | --- |
| `PF` 94–96，`IsProperOver.isCohomContinuous` | `h.isRelAffine_pointMap a`，$a\in Z(T)$，$T$ 由真性的第二个分量给出 | P7：$\mathrm{rk}\,T+c_\otimes+c_0$。$T$ 是从存在量词取出的变元，层数有限；结论里不出现 $w$ |
| `VD` 542 | `(hp.baseChange g).baseChange …` | `hp` 的代价（P2 两次） |
| `VD` 545 | `IsRelAffine.id_mem _` | $0$（P6） |

`VD` 536–554 的 `IsRelAffine.hasCohomDenseImage_of_lifts` 因此要在假设 `hp` 里带代价 $w$。它被调用三次：
- `PF` 65 与 95：`hp` 是 `isRelAffine_pointMap _`，P7。
- `VD` 563–564（`IsCohomDense.of_affine_cover` 的证明）：`hp` 是 P5，环映射是 $A\to\prod_iB_i$，$B_i$ 是 $V_i$ 在点 $y\in Y(A)$ 处的见证，$i$ 跑遍有限类型 $J$ 的一个子类型。这里的 $A$ 在用 `hasCohomDenseImage_of_lifts` 之前已经取定（`VD` 562 的 `fun A y ↦`），不是代价定义里被量的环，所以代价可以依赖它。
  - 不展开：$w=\mathrm{rk}\bigl(\prod_iB_i\bigr)+c_\otimes$。这就是 P5，$C$ 取乘积环，公式里不出现 $J$。
  - 展开：$V_i$ 有公共的代价 $v$ 时 $\mathrm{rk}\,B_i\le\mathrm{rk}\,A+v$，乘积的层数还要算上指标类型，$w=\mathrm{rk}\,A+\mathrm{rk}\,J+v+c_\Pi+c_\otimes$。`J` 是任意一个满足 `Finite` 的类型；“有限”只说元素有多少，不说这个类型在哪一层，所以 $\mathrm{rk}\,J$ 不能省。把 `J` 换成 `Fin n` 可以去掉这一项，但那是换见证、改证明。
  - $w$ 只出现在 `of_affine_cover` 的证明里；它的陈述只要公共的 $v$。
  - 归档的级函数骨架查过的是：指标写成 `Nat` 时乘积回到站点。$w$ 是第二位读者补查的：上面两种写法都通过；漏掉 $\mathrm{rk}\,J$ 时，常数取 0、1、2、3、5、9、20 全部拒绝。〔读源码〕〔推导〕〔精确：骨架〕

`VD` 559 的 `IsCohomDense.of_affine_cover` 的假设 `r : ∀ i, IsRelAffine (ι (V i))` 也就要带公共的 $v$（指标有限，取最大值也行，但三处调用给的本来就是常数）：
- `PB` 56：两个成员，`killingPlaces`，P1b，$c_0$。
- `PB` 121：两个成员，`placesFiniteOn` 的原像，P1c、P3，$c_0$。
- `NP` 325–327（`IsProperOver.isCohomDense_of_coincidences`）：指标是 `J → Set J`，$J$ 有限；每个成员当场用 P1，$c_0$。

---

## 4. 要带上代价的声明

用说明第 5.4.2 节的写法（给 `IsRelAffine` 添可擦去的层参数）。用第 5.4.3 节的写法时，擦去标注以后陈述的文字不变（源码的 `IsRelAffine` 是一条定义，这种写法也要在陈述里展开它，或者给它添一个可擦去的层参数）；下面各条仍是标注要落到的地方，各条的证明里仍要给出同样的界。

**定义，2 条：** `IsRelAffine`（`AT` 33，现在是库概念的缩写，要换成自己的带界定义）；`IsCohomContinuous`（`CA` 53）。

**陈述要改的引理，14 条：**

| 声明 | 位置 | 改成 |
| --- | --- | --- |
| `IsRelAffine.baseChange` | `AT` 35 | 代价不变 |
| `IsRelAffine.comp` | `AT` 38 | $u,v\mapsto u+v$ |
| `isRelAffine_of_zero_unit_locus` | `AT` 45 | 代价 $c_0$ |
| `isRelAffine_zeroPoints` | `AT` 56 | $c_0$ |
| `IsRelAffine.preimage` | `CC` 147 | 代价不变 |
| `ResiduePlace.isRelAffine_killingPlaces` | `VD` 181 | $c_0$ |
| `ResiduePlace.isRelAffine_placesFiniteOn` | `VD` 197 | $c_0$ |
| `IsProperOver.isRelAffine_pointMap` | `PF` 32 | $\mathrm{rk}\,T+c_\otimes+c_0$ |
| `IsCohomContinuous.of_isRelAffine` | `CA` 63 | `h` 带 $u$ |
| `isFilteredColimit_antitoneFamily` | `CA` 71 | `ht` 带公共的 $v$ |
| `IsCohomContinuous.of_atlas` | `CA` 106 | `r` 带 $w$ |
| `Components.isCohomEquiv_of_connected` | `CC` 187 | `r` 带公共的 $v$ |
| `IsRelAffine.hasCohomDenseImage_of_lifts` | `VD` 536 | `hp` 带 $w$ |
| `IsCohomDense.of_affine_cover` | `VD` 559 | `r` 带公共的 $v$ |

陈述里带 `IsRelAffine` 的引理恰好是这 14 条（第二位读者用程序 `blocks.py` 核对）。

**陈述不变、证明里要给出界的引理，6 条：** `isFilteredColimit_adjoin`（`CA` 91）；`IsProperOver.isCohomContinuous`（`PF` 94）；`IsProperOver.hasCohomDenseImage_of_surjective`（`PF` 63）；`IsProperOver.isCohomDense_of_coincidences`（`NP` 322）；`IsProperOver.proper_base_change`（`PB` 37）；`IsProperOver.isOpen_zero_set_and_eq_zero`（`FE` 74）。

`IsProperOver.isCohomEquiv_field_extension`（`FE` 50）与 `ellAdicCohom.continuous_galoisAction`（`CR` 78）不用给界。它们用到连续性的只有一行（`FE` 58、`CR` 89），引用的两条引理（`PF` 94、`CA` 91）陈述都不变，界在那两条引理自己的证明里给。`CR` 78 只要 $\Omega$ 的层数有限。〔读源码〕〔推导〕〔精确：骨架，这两处一处级也不写就通过〕

**陈述不变、不用给界、但要跟着新定义改写的引理，1 条：** `IsProperOver.of_isPullback`（`PF` 40–51）。44 行 `have ⟨_, ⟨g⟩, G⟩ := hb.isRelAffine_pointMap …` 把 P7 的见证拆开，47 行把见证环当作新的真性里的 $T$。见证环在站点里就够了，所以不用给界；但 `IsRelAffine` 换成带界的定义以后，44、45 两行的拆法要与新定义的形状对上。〔读源码〕〔推导〕〔精确：骨架，不写界就通过〕

改定义以后，直接碰到 `IsRelAffine` 内部、要逐行改写的地方〔读源码〕：

| 行 | 做什么 |
| --- | --- |
| `AT` 45–54 | 造见证 |
| `CA` 109–111 | 取 `isPullback`，再用 `liftFunctorCompIso` 选出 $B_j$ |
| `PF` 44–45 | 拆开见证 |
| `VD` 538 | 拆开见证 |
| `VD` 562–564 | 取 `isPullback` 与 `snd` |

**库里要有带界版本的引理，7 组：**

| 组 | 用在哪里〔读源码〕 | 要做什么〔凭记忆：库里怎样写〕 |
| --- | --- | --- |
| `of_isPullback` | `AT` 35 的证明 | 照第 2 节 P2 的理由重证，界不变 |
| `comp_mem` | `AT` 38 的证明 | “对复合封闭”的实例在固定代价时为假，要写成单独的引理，界相加 |
| `map` | `CA` 99、134，`VD` 564 | 库里的见证是按“有拉回”选出的对象，看不出层数的界；要用写明的张量积重证 |
| `of_diag` | `PF` 33 | 同上，乘积是选出的；要用写明的张量积重证 |
| `of_isIso` 连同 `id_mem` | `CA` 133、134，`VD` 545 | 界是 $0$ |
| `isPullback`、`snd`，连同它们依赖的 `pullback`、`fst` | `CA` 111，`VD` 562、564 | 从带界的存在式里选出见证环；$B_i$、$B_j$ 的层数从这里来 |
| `liftFunctorCompIso` | `CA` 110 | 给每个 $D_j$ 选出一个环 $B_j$；选出的一族要带公共的界 |

库里这些引理的确切陈述与证明都只凭记忆，动手前先对照库的源码。`of_isPullback`、`comp_mem`、`id_mem` 是一般态射性质的引理，靠类型类实例用上〔凭记忆〕。

**下游。** 结论是连续性、稠密性、双射的那几条，下游不受影响：这些结论不带代价。结论就是 `IsRelAffine` 的有 8 条（`AT` 35、38、45、56，`CC` 147，`VD` 181、197，`PF` 32），它们的结论带代价；第二位读者逐条查了它们的调用者，都在上面的清单里，另加 `PF` 40。〔读源码〕

---

## 5. 与已有材料的关系

- 说明第 6 节的表说这些表示环“都是 $A\times A$ 的子商，或 $A\otimes S'$ 的子商，$S'\subseteq T$”，“应当有公共的 $v$”，标着未核。本文逐处核对了：第一种是 P1（点所在的环的局部化的商；真性那一处是 $T\otimes a$ 的局部化的商，P7），第二种是 U3。
- 说明第 5.4.2 节的骨架查过三种用法：一族子函子用同一个 $v$（U2），与 $q$ 复合时相加（U1），有公共 $v$ 的一族见证的乘积回到站点（`VD` 559–572）。U3 原先没有写进骨架：界是语境里的环 $T$ 的层函数 $\mathrm{rk}\,T+$ 常数，不是常数。第二位读者把它写成了骨架（`rh-sentence-level-functions-downstream-check/u3_skeleton.py`，借用归档的检查器，没有改动检查器）：68 项核对，0 条与期望不符。U3 自己、从真性取出 $T$ 再到 `FE` 58、`CR` 89 与 `PF` 44 的一串、`VD` 563 的 $w$、第 5.4.3 节的写法、P1、P5、P7 的代价都在里面；对照是任意一族环：常数全部拒绝，标成有界族才通过。〔精确：骨架〕
- 摸底的复核第 3.6 节有一张七行的表，列了 `of_atlas` 的直接用法与经一般引理传下去的用法，各给了共同上界（$A\times A$ 的子商，或 $A\otimes S'$ 的子商），判定“都套得进去”。本文与它独立，判定相同。本文多出的是：按“谁把连续性当假设”重新组织的十处；P7（`isRelAffine_pointMap`）的代价是 $\mathrm{rk}\,T$ 加常数而不是常数；`hasCohomDenseImage_of_lifts` 与 `of_affine_cover` 的各个调用点（含 `NP` 325）；每条产生者的代价表；第 4 节的几张清单。
- 说明第 6 节另一项“环范畴有一切小余极限的实例在极限级处为假”不在本文范围。

---

## 6. 凭记忆的事实

下面各项没有查库。记错时影响的是“代价是不是常数”，不影响第 3 节的调用点清单。
- `Localization`、商环 `R ⧸ I`、张量积与环的推出、`Subalgebra` 的载体、有限个环的乘积：构造的结果层数不超过输入的层数的最大值加一个常数，常数与输入无关；乘积的输入包括指标类型。局部化是 $R\times S$ 的商，张量积是有限列表的商。
- 库的相对可表态射：`relativelyRepresentable` 的定义由“存在表示拉回的对象”给出；`of_isPullback`、`comp_mem`、`map`、`of_isIso`、`of_diag` 的陈述与证明的大意（`map` 的见证同构于推出，但库里不是写明的张量积，是按“有拉回”选出的对象；`of_diag` 把到 $Z$ 的态射的拉回化成对角线的拉回，乘积 $h_T\times h_a$ 由余积 $T\otimes_{\mathbb Z}a$ 表示，库里的乘积也是选出的）。`isPullback`、`snd`、`liftFunctorCompIso` 从“存在见证”里选出见证环。
- `AlgebraicClosure ℚ` 是一个具体的类型，层数有限。
- Lean 的类型类查找不会把一条非类的定义当实例用。`simp`、`aesop`、`grind`、`tauto` 只用带标签的引理、写出名字的引理与语境里的假设。
- 多项式环的层数代价是常数。

---

## 7. 没有做的

- 没有运行 Lean，没有库的源码。正文的清单是文本搜索加逐行阅读；第二位读者的程序是文本处理，不是 Lean 的解析。
- 各个常数的数值没有算，只说了它们是常数。
- 骨架与真实源码之间的差别：`of_atlas` 只取了陈述；库的各个构造照记忆写；打包的结构、宇宙、范畴论的包装都没有进骨架。
- 编译后的依赖闭包没有核。第 1.3 节收窄了这一项，没有消掉它。
- 真性的产生者没有核。结论是真性的引理有五条（`VD` 233、`PF` 40、`PF` 55、`General/Geometry/ProperSchemes.lean` 50、`Cohomology/ProperBaseChange/PointwiseTests.lean` 26），另在 `PointwiseTests.lean` 70 当场造了一次。它们造出的 $T$ 自己标不标得出级，不在本文范围。
- 没有重读 `of_atlas` 自己的证明，也没有重审归纳那一步的界（说明第 5.4 节与它的复核已经做过）。那段证明里用到的 `liftFunctorCompIso` 与 `isPullback` 已列进第 4 节库的清单。
- 四处热点以外的代码没有看。本文只回答“连续性的下游有没有公共的界”，不回答整条证明能不能通过判据。

---

## 8. 归档时按复核改了什么

复核里的编号是 E1 到 E17，行号指改正以前的稿子。

| 号 | 原稿 | 改成 | 在哪里 |
| --- | --- | --- | --- |
| E1 | `VD` 563 的 $w=\mathrm{rk}\,A+v+c_\Pi+c_\otimes$ | 漏了指标类型的层数；改成 $\mathrm{rk}(\prod_iB_i)+c_\otimes$，或展开式里加 $\mathrm{rk}\,J$ | 第 3.3 节，连带第 2、6 节 |
| E2 | 陈述不变、要给界的引理 8 条 | 6 条；`FE` 50 与 `CR` 78 不用给界 | 第 4 节，第 0 节 |
| E3 | “下游不受影响” | 对结论是 `IsRelAffine` 的 8 条不成立；补上 `PF` 40 | 第 4 节 |
| E4 | 库的引理 5 条，要“带代价的副本” | 7 组；`map` 与 `of_diag` 要重证 | 第 4 节，第 6 节 |
| E5 | 结论是连续性的两条 | 三条，`of_isRelAffine` 两边都占 | 第 1.2、3.3 节 |
| E6 | “每一处的族都有公共的界，界只有两种” | 限定在第 3.2 节的十处；第 3.3 节的 $w$ 另计 | 第 0 节 |
| E7 | `of_diag` 的代价 | 补上 $\mathrm{rk}\,T$ | 第 0 节 |
| E8 | 几处只标〔读源码〕 | 见证与代价分开标 | 第 0、2、3 节 |
| E9 | “陈述的文字不变” | “擦去标注以后不变” | 第 4 节 |
| E10 | “骨架查过这一种用法” | 查过的是指标为 `Nat` 时乘积回到站点；$w$ 另行补查 | 第 3.3 节 |
| E11 | “点所在的环”两个意思 | 写明 `VD` 562 的 $A$ 是先取定的 | 第 3.3 节 |
| E12 | `VD` 536–557 | 536–554 | 第 3.3 节 |
| E13 | 自由阿贝尔群的商 | 有限列表的商 | 第 2 节 |
| E14 | 没提 `of_atlas` 的归纳假设 | 补上 | 第 1.3 节 |
| E15 | “出现在 6 个文件里” | 加“不分大小写” | 第 0 节 |
| E16 | 没说指标范畴的层数 | 补一句 | 第 1.1 节 |
| E17 | 没说真性的产生者 | 列进没有做的 | 第 2、7 节 |

另按复核的建议，把两条引理写成全名 `ResiduePlace.isRelAffine_killingPlaces` 与 `ResiduePlace.isRelAffine_placesFiniteOn`。第 0 节第 5 条与第 5 节关于摸底的复核的一条，是作者归档时自己加的。
