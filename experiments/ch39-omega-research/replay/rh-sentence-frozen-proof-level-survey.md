# 对着片段判据，只读摸底冻结的黎曼猜想 Lean 证明

日期 2026-12-26（UTC）。第二位读者以找错为目的复核了三处热点的层数手算，记录在 [`rh-sentence-frozen-proof-level-survey-review.md`](rh-sentence-frozen-proof-level-survey-review.md)，下文称“复核说明”。复核没有推翻三条总结论，补了四处；它们在下文原处用〔复核补充〕标出。

| 材料 | 版本 |
| --- | --- |
| 证明源码 | 上游固定提交 `5b9c2464e7a1cfcb9c92fb569ba213d67bc074ff`，目录 `D5/S3/Zeros/GRH/` 的 812 个 `.lean`，加终端文件 `D5/S3/Zeros/GRH.lean`。共 813 个文件、8,241,652 字节、128,194 行 |
| 对照表 | 片段判据说明 [`rh-sentence-lean-fragment-criterion.md`](rh-sentence-lean-fragment-criterion.md) 第 2、3、7、8、11、12 节，读的是归档前的一稿（sha256 `e79b0d889c72…`）；归档版各节标题相同，正文在第 7.3 节等处有补充。长塔说明 [`rh-sentence-long-tower-choice-elimination.md`](rh-sentence-long-tower-choice-elimination.md)（sha256 `d9dd06945e66…`，与归档版相同）第 11 节 |
| 没有的 | Mathlib 源码、Lean。凡是只在 Mathlib 里定义的东西，都标〔凭记忆〕 |

**证据标注。** 〔精确〕：程序在固定提交上数出，或逐字读到。〔推导〕：照判据第 3 节的层数规则手算，没有机器核对。〔凭记忆〕：Mathlib 的定义，没有读源码。

**用语。**
- **级**：判据把每处 `Type u` 换成 `Type⟨γ⟩`，γ 取 1、2、3……或 ω、ω+1……。`t ◁ e` 读作“t 的层数不超过 e”。
- **代价**：一个构造把级抬高多少。取幂、全体理想、全体函数各抬高 1；商、有限和、张量积是 0。
- **圈**：从一处 `Type` 出发，经过几步构造又要回到同一处。对变元 n 归纳最容易造出圈。圈的代价为正时，这处 `Type` 只能取 ω。
- **站点**：源码里当定义域用的大范畴，例如 `TestRing`、`PadicTest`。
- **卡点形状**：判据 8.6 拒绝条件里，这份源码会遇到的那一种。同一处 `Type` 在代价为正的圈上（只能取 ω），又要装下“没有共同上界的一族类型”的和或积（不能取 ω）。
- 路径都省去前缀 `D5/S3/Zeros/GRH/`。

---

## 0. 结论

**这不是判据的一次运行，没有“通过”或“不通过”。下面只说哪里值得先看。**

1. **热点很集中。** 813 个文件里，700 个没有任何箭头，`New/` 的 232 个全在其中。剩下 113 个分两份。〔精确〕
   - 72 个有函子箭头、对范畴的量化或本库的站点：`Lib/Cohomology` 39 个，`Lib/PadicComparison` 23 个，`Lib/General` 8 个，`Lib/Shimura` 2 个。
   - 41 个只有态射箭头。其中 38 个带概形字样；另外 3 个（`ProperFunctors`、`ProperBaseChange`、`DiagonalClass`）也在站点上工作。
2. **最值得先看的三处是源码自己的写法，不是 Mathlib 的。** 按手算，照原样标注时三处都落在卡点形状里。〔推导〕
   - 连续性引理 `IsCohomContinuous.of_atlas`（`Lib/Cohomology/Etale/ContinuityAtlas.lean:106`）。
   - 极大关系引理 `exists_maximal_tensorPush_ne_zero`（`Lib/PadicComparison/Descent/VDescent.lean:138`）。
   - 测试环 `PadicTest` 的胞腔族（`Lib/PadicComparison/Descent/ReductionModP.lean:99`）。
   - 〔复核补充〕第四处同类的地方：`TestOver` 的覆盖实例（`Lib/Cohomology/Kunneth/LerayHirschBasis.lean:93–97`）。本文第 4.8 节原先把它列为“取 ω 就行”，照原样不成立；见复核说明第 7.1 节。
3. **三处都在终端定理的引用链上。** 从 `riemannHypothesis` 出发，14 到 17 步引用就到。每一步都看过原文那一行。〔精确；词面引用，不是编译后的依赖〕
4. **加长塔对这三处没有用，要改写。** 改法都是局部的，源码里真实用到的族都有共同上界。改法没有写成 Lean。〔推导〕
5. **第四处是 Mathlib 的概形，判断不了。** 源码自己对概形的纤维积做归纳（`Lib/Shimura/IntegralModel/UniversalPoints.lean:291`），所以最先要查的是库里纤维积的代价。要读 Mathlib 源码，或对几条声明跑一次层数指定。〔位置精确；库定义凭记忆〕
6. **判据 11.6 点名要先查的三类，直接出现得很少。** 良序 8 行，指标集是有限集，或数域的全体有限素点（可数）。不可数基数的等式只在 2 个文件。取值为类型的递归有 2 处，另有 1 处只分情形，每步代价都是 0；其中一处被套了三层，但全是有限类型。〔精确；代价是推导〕
7. **证明真的要用第二座塔。** 照源码的写法，上同调与 p 进比较这一段的站点只能取 ω。判据 11.1 说，停留在 ℝ、ℂ、L 函数、测度、算子的证明完全用不到第二座塔。这份证明不属于那一类。〔推导〕
8. **没有发现因为塔不够长而卡住的写法。** 这句只对读过的部分成立（第 5.1 节）。

---

## 1. 写法清单

### 1.1 重跑命令

程序在 [`rh-sentence-frozen-proof-level-survey-check/`](rh-sentence-frozen-proof-level-survey-check/)。一条命令重跑全部计数，并把十五份输出的摘要与 `expected.sha256` 比较：

```sh
sh experiments/ch39-omega-research/replay/rh-sentence-frozen-proof-level-survey-check/run_all.sh <上游仓库的检出目录>
```

计数脚本把源码副本、去注释副本与清单写在自己所在的目录里，所以 `run_all.sh` 先把它们抄到临时目录再运行，结束时删掉。分开运行时也先把目录抄到别处，把环境变量 `T` 设为上游仓库的检出目录，再照下面的次序。每条命令连跑两次，输出逐字节相同；在一个空目录里从固定提交重新抄出源码、整套重跑一遍，结果也相同。

```sh
sh scan.sh > scan.tsv                               # 全部计数（约 25–45 秒，单进程）
sh sample.sh C02 20                                 # 对某一类等距抽样，供人工看误报
sh dist.sh > dist.tsv                               # 大范畴写法按目录的分布
sh part.sh > part.txt                               # 按箭头与站点把文件分成三份
sh induct.sh > induct.txt                           # 有箭头的文件里，归纳与递归的逐行清单
sh imports.sh "$(cat imports_args.txt)" > imports.txt   # 模块一级的导入闭包
sh closure.sh > closure.tsv                         # 只在导入闭包上重数一遍
sh chain.sh "$(cat chain_args.txt)" > chain.txt     # 从终端定理到各候选的引用链
python3 -I typedefs.py > typedefs.txt               # 结果类型写明为类型或打包对象的定义
python3 -I structfields.py > structfields.txt       # 结构体里存放类型的字段
python3 -I selfrec.py f_arrow.txt > selfrec.txt     # 有箭头的文件里，自己引用自己的声明
python3 -I selfrec.py files.txt > selfrec_all.txt   # 同上，全部 813 个文件
python3 -I polydata.py > polydata.txt               # 定义与结构体里，对“带结构的任意类型”的量化
python3 -I typeind.py > typeind.txt                 # 每一步可能更换类型的归纳，全部 813 个文件
python3 -I padictest.py > padictest.txt             # 源码里在哪里造 p 进测试环
python3 -I cmdlines.py > cmdlines.tsv               # 换一种实现重数，并数出只在 open、attribute 里的行
```

`scan.sh` 先用 `git archive` 从固定提交抄出文件，并逐个核对 blob 编号，再去掉注释、字符串内容与 `import` 行后计数。表里的数是“去注释后的 文件/行/次”。原文的数在 `scan.tsv` 第三列。

### 1.2 大范畴写法在哪里 〔精确〕

| 目录 | 文件 | 有函子、范畴量化或站点 | 有箭头（`⥤`、`⟶`、`≫`） | 有 `CategoryTheory` |
| --- | ---: | ---: | ---: | ---: |
| `Lib/Cohomology` | 45 | 39 | 43 | 43 |
| `Lib/PadicComparison` | 24 | 23 | 24 | 24 |
| `Lib/General` | 82 | 8 | 18 | 19 |
| `Lib/Shimura` | 52 | 2 | 28 | 29 |
| `New/`（全部子目录） | 232 | 0 | 0 | 0 |
| `Lib` 其余 12 个目录 | 376 | 0 | 0 | 0 |
| `Statements.lean`、终端文件 | 2 | 0 | 0 | 0 |
| **合计** | **813** | **72** | **113** | **115** |

- **三份划分**（`part.txt`）。甲 72 个：有 `⥤`、`[Category …]` 或站点名。乙 41 个：只有 `⟶`、`≫`。丙 700 个：没有任何箭头。概形字样（`Scheme`、`Spec`、`Over`、`Under`）在甲 15 个、乙 38 个、丙 1 个文件里。
- **丙里有两个小例外。** `Lib/Shimura/Uniformisation/AppellHumbert.lean:29` 有一行 `open`；`Lib/Cohomology/ProperBaseChange/KummerLine.lean:87` 借用了一次站点上的函子 `locConstSpec`。
- **`CategoryTheory` 一词说明不了什么。** 219 行里有 205 行只是 `open`、`attribute` 一类命令（`cmdlines.tsv`）。
- **只打开命名空间的有 2 个文件**：`Lib/General/LinearAlgebra/Base.lean`、`Lib/Shimura/Uniformisation/AppellHumbert.lean`。它们有 `CategoryTheory` 一词，没有箭头。
- **没有箭头的 700 个文件里，打包对象仍出现二十多行**，只当类型用，没有态射。例如 `Lib/Weil/GaussSum/LocalHomUnit.lean:129`（`ℕ → ModuleCat ℂ`）、`Lib/PadicHodge/Comparison/CrystallineLimit.lean:236`（`AlgCat ℤ_[p]`）、`Lib/LocalGL/Iwahori/IwahoriInjective.lean:99`（`Rep ℂ G`）。

### 1.3 计数与代表行 〔精确〕

**层参数。**

| 写法 | 文件/行/次 | 代表行 |
| --- | --- | --- |
| `universe` 声明 | 2/2/2 | `Lib/Cohomology/Etale/TestRings.lean:25`；`New/Data/InertCyclotomicFrobenius.lean:17`（不在终端文件的导入闭包里） |
| 显式层参数 `.{…}` | 82/150/171 | 只含 0 的 68/119/137；含正数字的 18/26/28；含名字的 6/7/7 |
| 带层参数的声明 | 4 条 | `LongExactSeq.{u}`（`Lib/General/Algebra/CechDescent.lean:28`）；`entrywise.{u}`（`Lib/General/Groups/ValuationPair.lean:51`）；`Lift.AdicBasis.{u}`（`Lib/PadicHodge/PeriodRings/AmaxStructure.lean:70`）；`eq_one_of_prod_quotient.{u, v}`（`Lib/Adelic/Cartan/ProjectiveModules.lean:127`） |
| `Type u` 一类 | 6/10/11 | `Lib/Cohomology/Etale/TestRings.lean:26,81` |
| `Type*` | 98/183/208 | `Lib/Adelic/Adeles/AdeleIdempotent.lean:25` |
| `Type _` | 44/98/114 | `Lib/Adelic/Adeles/AdeleSelfDual.lean:25` |
| `Type 1`、`Type 2` 等 | 25/32/34 | `Lib/Cohomology/Etale/Defs.lean:47` |
| `Sort`（一切写法） | 1/1/1 | `Lib/Weil/Fock/FockHarmonicCoeff.lean:29` |
| `Type` 一词 | 393/877/1030 | |
| 层数的 `max` | 2/3/3 | `Lib/Adelic/Cartan/ProjectiveModules.lean:127,128`；`Lib/Weil/Construction/ThetaFunctional.lean:47`。另有 `Lib/GaloisRep/Hilbert90/UnitaryHilbert90.lean:44` 写成 `Type max u_1 u_2` |
| 层数的 `+n`、`imax` | 0 | |

层多态比字面多。源码大量用不写类型的绑定（例如 `Lib/General/Algebra/DisjointUnions.lean:23` 的 `{C} [Category C] {ι}`），层参数由 Lean 自动补上。字面计数低估多态。

真的用到宇宙 1 和 2 的地方：`PointFunctor := CommRingCat.{0} ⥤ Type 1`（`Lib/Cohomology/Etale/TestCohomology.lean:46`），`AbFunctor C := C ⥤ AddCommGrpCat.{1}`（`Lib/Cohomology/Etale/Defs.lean:41`），`HasExt.{2} (AbFunctor C)`（同文件 :45）。

**升降。**

| 写法 | 文件/行/次 | 代表行 |
| --- | --- | --- |
| `ULift` | 40/62/63 | `Lib/Cohomology/Etale/AcyclicTests.lean:59,93` |
| 名字里含 ulift | 48/106/108 | `uliftCoyoneda.{1}`（`Lib/Cohomology/Etale/Defs.lean:83`） |
| `PLift` | 2/2/2 | `Lib/Cohomology/ProperBaseChange/SubringSplitting.lean:68`；`New/Curve/DepthPairs.lean:75` |
| `SmallCategory` | 3/4/4 | `Lib/Cohomology/Etale/ContinuityAtlas.lean:53,71` |
| `Small`、`Shrink`、`UnivLE`、`EssentiallySmall`、`LocallySmall` | 0 | 原文里唯一的 `Small` 是注释里的英文词 |

**基数、序数、维数。**

| 写法 | 文件/行/次 | 代表行 |
| --- | --- | --- |
| `Cardinal` 一词 | 16/17/17 | `Lib/Adelic/Reduction/Defs.lean:144` |
| `#…` | 48/97/108 | 绝大多数是有限集的元素个数。抽 20 行只有 1 行是基数（`Lib/General/LinearAlgebra/CommonEigenvectors.lean:53`） |
| `Module.rank`（取值为基数） | 3/4/6 | `Lib/PadicComparison/Completion/RootSystems.lean:75,191`；`Lib/PadicHodge/BlochKato/BlochKato.lean:39`；`Lib/PadicHodge/PeriodRings/AmaxStructure.lean:113`。都是与 `< ℵ₀` 或加法有关 |
| `finrank`（取值为自然数） | 165/561/685 | `Lib/Adelic/Adeles/IdeleHilbert90.lean:47` |
| `aleph0`、`ℵ₀` | 11/16/18 | 除它以外的 `aleph`、`beth` 是 0 |
| `Ordinal` | 0 | |
| 超越基 | 2 个文件 | `Lib/General/LinearAlgebra/CommonEigenvectors.lean:57,59,60`；`Lib/Shimura/ThetaNormality/NormalGeneration.lean:47`。`transcendental` 一词共 12 行，其余是元素的超越性 |
| 不可数基数 | 3/5/5 | `Lib/General/Geometry/Lefschetz.lean:114`；`CommonEigenvectors.lean:59,68`；`Lib/PadicHodge/PeriodRings/Ainf.lean:31,76` |
| 良序 | 7/8/9 | 逐行见 4.5 |

**范畴论。**

| 写法 | 文件/行/次 | 写法 | 文件/行/次 |
| --- | --- | --- | --- |
| `CategoryTheory` | 115/219/284（其中 `open` 一类 113/130/130） | `[Category …]` | 42/78/112 |
| `⥤` | 52/163/182 | `⥤ Type` | 24/33/34 |
| `⟶` | 98/545/626 | `≫` | 98/727/980 |
| 极限与余极限的名字 | 10/30/39 | 层、预层 | 6/12/12 |
| 覆盖、预拓扑 | 2/3/5 | `Ext` | 35/101/166 |
| 导出范畴、分解 | 0 | `IsGrothendieckAbelian`、`Injective.ι` | 2/3/3 |
| `ModuleCat` | 27/44/47 | `CommRingCat` | 53/95/97 |
| `CommAlgCat`、`CommAlg` | 42/149/159 | `AddCommGrpCat`、`Ab` | 29/59/61 |
| `Scheme`、`Spec`、`Over`、`Under` | 54/311/399 | `FullSubcategory`、`ObjectProperty` | 15/26/29 |
| 可表函子 | 15/25/25 | 伴随 | 7/8/8 |
| 本库的站点名 | 60/344/404 | `Rep`、`Action` | 36/68/72 |
| 范畴里的纤维积 | 17/33/36 | 开覆盖、粘合 | 5/10/17 |

- `Rep`、`Action` 的 68 行里，21 行是 Mathlib 的 `Rep`，1 行是实例名，46 行是本库自己的结构体 `Heisenberg.Rep`（`Lib/General/Groups/ValuationPair.lean:328`），与范畴无关。
- 层共 12 行：4 行是 `open`，6 行是概形的结构层，2 行用“fpqc 覆盖下可表函子是层”（`Lib/General/Geometry/ConstantFunctions.lean:59,60`，在 `exists_hom_of_rel` 里）。没有层化。
- 站点一览：`TestRing`（`Lib/Cohomology/Etale/TestCohomology.lean:38`）、`CommAlg k`（`Lib/General/Geometry/LocalTerms.lean:37`）、`TestOver`（`Lib/Cohomology/Duality/Contraction.lean:301`）、`PerfectAlg`（`Lib/Cohomology/ProperBaseChange/ValuativeDensity.lean:390`）、`CrysTest`（`Lib/PadicComparison/Crystalline/CrystallineTests.lean:50`）、`PadicTest`（`Lib/PadicComparison/Descent/ReductionModP.lean:97,116`）、`HodgeTest`（`Lib/General/Geometry/OpenSubfunctors.lean:32`）、`HodgeTatePair`（`Lib/PadicComparison/HodgeTate/HodgeTatePairs.lean:55`）。

**商。**

| 写法 | 文件/行/次 | 说明 |
| --- | --- | --- |
| `Quot` | 68/95/95 | 抽 20 行：18 行是证明里的 `Quot.ind` 等，1 行打开命名空间，1 行真的定义商类型（`Lib/LocalGL/Green/MackeyFormula.lean:35`） |
| `Quotient` | 147/251/258 | 抽 20 行：5 行打开命名空间，14 行引理名，1 行是类型 |
| `Setoid` | 4/4/4 | `Lib/Cohomology/ProjectiveLine/LineChernClass.lean:164` 等 |
| `Quot.sound` 一类 | 7/7/7 | |

**公理与求值。** `sorry`、`admit`、`axiom`、`native_decide`、`opaque`、`unsafe`、`partial`、`implemented_by`、`extern`、`reduceBool`、`trustCompiler`：去注释后都是 0。`decide` 策略 20/28/28。

### 1.4 取值为类型的定义、递归、归纳类型 〔精确〕

| 写法 | 数量 | 位置 |
| --- | --- | --- |
| `→ Type` | 22/25/26 | |
| `ℕ → Type` | 4/5/6 | `New/Seesaw/NamesAtSplitLevel.lean:275`；`Lib/Weil/GaussSum/LocalHomUnit.lean:123`；`New/Exchange/TriangleNorms.lean:25`；`Lib/General/Algebra/CechDescent.lean:55,162` |
| `: Type :=` | 3 处 | `Lib/General/NumberTheory/StableLattice.lean:52`；`Lib/Adelic/CuspForms/BaseLevel.lean:39`；`Lib/Adelic/CuspForms/LevelForms.lean:88` |
| **取值为类型的递归** | **2 处，另 1 处只分情形** | `BlockIndex`（`New/Seesaw/IndexTypes.lean:245`，每步 `⊕ T`）；`TensorChain`（`Lib/Weil/GaussSum/LocalHomUnit.lean:129`，每步 `S j ⊗`）；只分情形的是 `RowBlockIndex`（`New/Selmer/BlocksAndCocycles.lean:55`） |
| 从一个递归的结果出发再递归 | 1 处 | `GridIndex`（`New/Exchange/GridParameters.lean:32`）把 `BlockIndex` 套了三层，起点与每步加的都是有限类型 |
| 看着像、其实不是 | 1 处 | `gridSpace`（`New/Seesaw/PairTensorData.lean:82`）是递归，但它的值是空间的矩阵数据，不是类型 |
| `Σ`、`Sigma` | 75/115/127 | 取大类型族的有：`Lib/Cohomology/Etale/TestEnvelope.lean:72`、`Lib/Cohomology/Etale/Defs.lean:59`、`Lib/Cohomology/Etale/ContinuityAtlas.lean:109`、`Lib/Cohomology/Hodge/HodgeSite.lean:130` |
| `structure`、`class`、`inductive` 声明 | 152/252/252 | |
| **归纳类型** | **5 个** | `Side`（`New/Filling/BesselSystem.lean:94`）；**`SolutionName`**（`Lib/Cohomology/Etale/TestEnvelope.lean:35`）；`HasProjEmbedding : Prop`（`Lib/General/Geometry/ProjectiveSpace.lean:312`）；`ThetaFamily.IsPointOf : Prop`（`Lib/Shimura/IntegralModel/UniversalPoints.lean:177`）；`LatticeForm.sizes : Set _`（`Lib/Shimura/GoodReduction/ThetaOrthogonality.lean:51`） |
| 无限分支、取值在 `Type` 的归纳类型 | 1 个 | `SolutionName`，每个节点可数无限多个分支 |
| 互归纳、余归纳、嵌套归纳 | 0 | |

**把类型存进结构体。** 共 243 条 `structure`、`class` 声明。`structfields.txt` 分三段列出命中的字段，逐条看过。

| 存的是什么 | 在哪里 |
| --- | --- |
| **一族类型** | `PadicTest.Cell : Index → _`（`Lib/PadicComparison/Descent/ReductionModP.lean:99`）。间接的一处：`Filling.besselSys`（`New/Filling/Setup.lean:40`），每个 `BesselSystem` 自带一个类型 `I`（`New/Filling/BesselSystem.lean:117`） |
| **一族打包对象** | `Model` 的 `W`（概形）与 `Δ`（有限群）（`Lib/Shimura/Uniformisation/RiemannFormAdelic.lean:70,76`）；`LongExactSeq` 的 `A B C : ℕ → Ab`（`Lib/General/Algebra/CechDescent.lean:29`） |
| 单个类型 | `HodgeTest` 的有限指标集（`Lib/General/Geometry/OpenSubfunctors.lean:32`）、`ComparedTheory`（`Lib/PadicComparison/Duality/IntegrationOverLine.lean:81`）、`DiscreteModule`（`Lib/ClassField/GaloisCohomology/DiscreteUnits.lean:59`）、`PadicRep`（`Lib/PadicHodge/Limit/LimitDefs.lean:40`）、`GalLattice`（`Lib/PadicHodge/Herr/GaloisLattices.lean:34`）、`Coeffs`（`Lib/PadicHodge/WachGamma/KisinModuleDefs.lean:189`）、`GroupOverGp`（`Lib/PadicHodge/Crystalline/Defs.lean:35`）、`TameLocalChar`（`Lib/General/Topology/LocalDefs.lean:83`）、`LevelPlaces`（`Lib/Adelic/CuspForms/LevelForms.lean:38`）等 |
| 单个打包对象 | `ReducedClosure`（`Lib/General/Geometry/Lefschetz.lean:38`）、`EtaleChart`（`OpenSubfunctors.lean:91`）、`ThetaFamily`（`Lib/Shimura/AbelianScheme/ThetaFamily.lean:150`）等 |
| 一个范畴或函子 | `LineStage`（`IntegrationOverLine.lean:90`）、`Comparison`（`Lib/Cohomology/Etale/Defs.lean:120`）、`TorsionCoeff`（`Lib/Cohomology/Duality/Contraction.lean:322`） |

**既存一族类型、自己又是站点对象的，只有 `PadicTest`。** 另外三个存族的结构体都不在代价为正的圈上。〔用法精确；代价是推导〕

- `Model`：只逐项用（`∀ i`、`∀ᶠ i`、对每个 i `choose`），没有对指标取和或取积（`Lib/Cohomology/PointClass/GaloisRep.lean:245–253`、`Lib/Shimura/HeckeTower/WildType.lean:183–207`、`Lib/Shimura/IntegralModel/ModelExistence.lean:44–82`）。
- `Filling`：**真的对这族类型取了积**，`BesselCoord := ∀ v, (S.besselSys v).I`（`New/Filling/Setup.lean:109`）。指标是无穷位点，`I` 是有限类型。它只造一次（`New/Filling/FillingData.lean:141`），不迭代。所以 `I` 取一个固定的有限级就行。
- `LongExactSeq`：它的态射是对 n 的一族映射（`Lib/General/Algebra/CechDescent.lean:39–40`）。实例是上同调群，在 ω 以上的一个后继级里，族自动有共同上界。

### 1.5 选择 〔精确〕

| 写法 | 文件/行/次 | 代表行与说明 |
| --- | --- | --- |
| `Classical` | 112/116/116 | |
| `epsilon`（含打开命名空间后直接写的） | 18/25/25 | `Lib/Cohomology/Etale/TestEnvelope.lean:50`：给每个方程选一个解；`Lib/ClassField/Places/LocalDefs.lean:81,92,106,110` |
| `Classical.choice` | 0 | 直接写 `choice` 的有 1 行：`New/Filling/BoxPartition.lean:538` |
| `skolem` | 35/47/47 | `Lib/Adelic/Adeles/RationalPoints.lean:58` |
| `ofNonempty`、`indefiniteDescription` | 33/41/43 | `Lib/Adelic/CuspForms/BaseLevel.lean:131` |
| `.choose`、`.choose_spec` | 301/616/676 | |
| `choose` 策略 | 362/1129/1143 | |
| 佐恩 | 3/5/5 | 一条引理在给定的偏序上用（`Lib/Cohomology/Etale/ConnectedComponents.lean:168–182`；用在 :203，对固定环的理想；又用在 `Lib/Cohomology/ProperBaseChange/ProperBaseChange.lean:101`，对固定域的子环）；另一处是 `VDescent.lean:140` |
| 极大理想、极小素理想的存在 | 32/38/38 | |
| 线性无关族扩成基 | 12/18/18 | |
| `AlgebraicClosure` | 9/13/13 | `Lib/ClassField/Places/GaloisDefs.lean:29`（ℚ 的代数闭包）；`Lib/Cohomology/Etale/ProperFunctors.lean:74` |
| ℂ 与别的域的环同构或嵌入 | 48/71/72 | `New/Heights/Heights.lean:31`：对每个素数 l 取全体 `ℂ ≃+* PadicAlgCl l` |
| 超滤、芽环 | 6/14/15 | `Lib/PadicComparison/Descent/TestCover.lean:45` |

### 1.6 对“所有类型”“所有环”“所有域”量化，以及看得见的实例

| 陈述 | 位置 | 源码里看得见的实例 |
| --- | --- | --- |
| 平坦基变换 `FP`：对一切环 S、T 与平坦模 M | `Lib/PadicComparison/Descent/ReductionModP.lean:62` | S 取 ℤ_[p]、𝔽_p、O^♭、Amax、Bcris（`PerfectLine.lean:118–138`、`CrystallineClasses.lean:76,95,157`、`PrimitiveComparison.lean:73–119`、`CrystallineCohomology.lean:138`） |
| 赋值判别 `valuative_cover`：对一切代数闭域 K 与它的赋值环 | `Lib/Cohomology/ProperBaseChange/ValuativeDensity.lean:58` | K 取剩余域的代数闭包（`ProperFunctors.lean:74`）、`FractionRing L`（`Lib/Cohomology/Etale/TestRings.lean:88`） |
| 连续性 `IsCohomContinuous`：对一切小滤过系统 | `Lib/Cohomology/Etale/ContinuityAtlas.lean:53` | 固定环的零点轨迹与可逆轨迹、固定环的有限生成子代数（见 4.1） |
| 自然性：对一切范畴 C | `Lib/Cohomology/Duality/Contraction.lean:65`、`Lib/PadicComparison/Duality/MovingKernel.lean:60–66`、`Lib/PadicComparison/Duality/IntegrationOverLine.lean:102` | 站点、站点上的元素范畴 |
| 对一切 `Y : Type (max u v)` | `Lib/Adelic/Cartan/ProjectiveModules.lean:128` | 看不出 |
| 对一切带对合的环 A | `Lib/GaloisRep/Hilbert90/UnitaryHilbert90.lean:44` | 看不出 |

字面计数：`∀ … Type` 18/22/22，`∃ … Type` 9/10/10，`{… : Type…}` 绑定 370/810/950，`[Field …]` 416/878/957，`[CommRing …]` 269/528/619。绝大多数在 `Prop` 里，或是定理的参数，不花代价（判据 8.4、11.2 末行）。

**量化写进数据里的有 3 处。** 定义与结构体里，对“带结构的任意类型”量化的共 14 条（`polydata.txt`），逐条看过，11 条的量词在命题里。〔精确〕另外 3 条：

- `NaturalOp.app`（`Lib/PadicComparison/Duality/IntegrationOverLine.lean:100–104`）：对一切范畴上的理论取值，范畴装在 `LineStage` 里（同文件 :89–93）。`NaturalOp.integrate`（:116）换成点的范畴，代价 0。
- `unfoldStage`（`New/Seesaw/UnfoldingStages.lean:35–38`）：对 k 递归，值是“对一切有限类型 X 的函数”。每步只用在 `gradingY k` 的指标类型上。
- `AllSpecializeTo` 的参数 Q（`Lib/Shimura/AbelianScheme/Specialisation.lean:79`）：对一切域取值的谓词。

三处都只让那个类型本身高出一个固定的级，不在代价为正的圈上。〔推导〕

### 1.7 抽样与误报

| 类别 | 看了多少 | 误报 |
| --- | --- | --- |
| `Type*`、`Type _`、`choose`、`.choose`、`{… : Type}` | 各抽 20 行 | 0 |
| 名字含 ulift | 抽 20 行 | 0（2 行只打开命名空间） |
| `#…` | 抽 20 行 | 19 行不是基数 |
| `Σ` | 抽 20 行 | 3 行不是取类型族 |
| `Quot`、`Quotient` | 各抽 20 行 | 见 1.3，多半是引理名 |
| `Ext` | 抽 20 行 | 14 行是 `open`、`attribute` 一类 |
| 极限 30 行、层 12 行、覆盖 3 行、伴随 8 行、`Scheme` 43 行、纤维积 33 行、`Rep` 68 行 | 全看 | 只是 `open`、`attribute` 一类命令的，依次有 6、4、1、1、13、5、10 行；`Rep` 有 46 行是同名的本库结构体（两者有重叠） |
| 有箭头的 113 个文件里的归纳与递归 | 212 行全看 | 见 4.9 |
| `∀…Type` 22 行、`∃…Type` 10 行、递归子 37 行、`Cardinal` 17 行、良序 8 行、佐恩 5 行、`.{正数}` 26 行、`.{名字}` 7 行、`Type 数字` 32 行 | 全看 | 0 |
| 每一步可能更换类型的归纳（`typeind.txt`） | 没有箭头的文件里 38 条声明全看 | 1 条是同名的自然数（`Lib/GaloisRep/Pseudocharacter/FibreSum.lean:144`） |
| `structure`、`class`、`inductive` | 原文 267 行全看 | 15 行是注释折行，去注释后已排除 |

**换一种实现重数。** `cmdlines.py` 把 `scan.tsv` 的 143 类逐类重数，总行数全部相同。它还数出只在 `open`、`attribute` 一类命令里的行，例如 `Ext` 101 行里 80 行，`CommRingCat` 95 行里 33 行，`Quotient` 251 行里 70 行。

早先的正则有四类系统误报：`𝔠` 是理想的变元名，`≪≫ₗ` 不是范畴里的合成，`SieveSystem` 不是筛，`import` 路径里含 `Limit`。都已在脚本里排除。

### 1.8 导入闭包与引用链 〔精确〕

- **813 个模块里，从终端文件沿 `import` 走得到 797 个，走不到 16 个。** 走不到的模块里没有大范畴写法（名单在 `imports.txt`）。只在 797 个模块上重数，热点类别的数不变（`closure.tsv`）。
- **候选都在引用链上。** `chain.sh` 从五条终端定理出发，沿“正文里写出了引理的名字”找最短链。

| 引理 | 离终端文件的步数 |
| --- | ---: |
| `IsCohomContinuous.of_atlas`、`exists_functorial_test` | 14、15 |
| `isCover_of_points`、`exists_maximal_tensorPush_ne_zero` | 16、17 |
| `devissage_bijective`、`isAcyclicAt_perfectTilt`、`cellPoint` | 15、15、15 |
| `IsProperOver.proper_base_change` | 13 |
| 概形：`fibrePower_spec`；`exists_finiteType_atlas`、`exists_finite_kernel_ring`、`exists_hom_of_rel` | 12；14、14、14 |
| 内射包：`sigma_bijective`；引用它的 `exists_acyclic_cover`、再引用后者的 `pi_bijective` | 17；16、15 |
| `mk_complex_eq_mk_padicAlgCl`、`exists_ringEquiv_extend`（基数等式） | 6、6 |
| 直接用良序的 7 条引理 | 7 到 14 |

例：`riemannHypothesis` ← `New.grh` ← `eventually_primeError_le_rpow` ← `star_inequality` ← `Data.integral_forms_long` ← `exists_isFitFamily` ← `exists_hasRow_auxPair` ← `sphericalCompat_std` ← `sphericalCompat_of_odd` ← `sphericalCompat_of_split` ← `exists_rep_of_cuspidal_type` ← `Model.exists_galois_rep` ← `ellAdicCohom.continuous_galoisAction` ← `isCohomContinuous` ← `IsCohomContinuous.of_atlas`。

这是词面引用，不是编译后的依赖闭包。链上每条边都看过原文那一行，都是真的引用。

---

## 2. 逐类对照

判断都是〔推导〕。“依据”一列写明定义从哪里来。小节号指判据说明。

| 写法 | 判断 | 说明 | 依据 | 小节 |
| --- | --- | --- | --- | --- |
| 层多态、`.{0}`、`.{1}`、`.{2}`、`Type 1`、层数 `max` | 片段内 | 按用到的级各复制一份声明 | 读源码 | 2.3、11.2 |
| `ULift`、`PLift` | 片段内 | 不改变约束 | 读源码 | 11.2 |
| 站点、函子范畴、可表函子、`Over`、`FullSubcategory` | 片段内（单独看） | 对象取 `Type⟨g⟩`，范畴在 g+1 | 读源码；库定义凭记忆 | 11.4 |
| 打包对象 `CommRingCat`、`ModuleCat`、`CommAlgCat`、`AddCommGrpCat`、`Rep` | 片段内 | 级是 g+1 | 凭记忆 | 11.2 |
| 小极限、滤过余极限 | 片段内 | 要 g 是后继；`of_atlas` 里的 `colimit B` 例外，见 4.1。〔复核补充〕站点取 ω 以后，另有四处余极限也要换成有界族或有限图的版本，见复核说明第 7.2 节 | 读源码 | 11.4 |
| **`of_atlas` 配函子化包络** | **要改写** | 见 4.1 | 读源码 | 8.6、12.3 |
| **`exists_maximal_tensorPush_ne_zero`** | **要改写** | 见 4.2 | 读源码 | 8.6、12.3 |
| **`PadicTest.Cell`** | **要改写** | 见 4.3 | 读源码 | 8.6、12.3 |
| 概形 `Scheme` | 判断不了 | 缺 Mathlib 的定义，见 4.4 | 用法读源码；库定义凭记忆 | 11.4、8.6 |
| `Ext`、`HasExt.standard` | 判断不了 | 缺 Mathlib 的定义；猜在片段内 | 凭记忆 | 11.4 |
| 足够内射对象 | 判断不了 | 看库走哪条证明，见 4.7 | 凭记忆 | 11.4 |
| `Cardinal` 与有限数、ℵ₀ 比较；`Module.rank`；`finrank` | 片段内 | | 读源码 | 11.3 |
| 良序的直接用法 | 要改写 | 8 行，都便宜，见 4.5 | 读源码 | 11.3 |
| 不可数基数的等式 | 要改写 | 牵出 κ·κ=κ，见 4.6 | 读源码；库证明凭记忆 | 11.3 |
| 取值为类型的递归 2 处，另 1 处只分情形 | 片段内 | 每步代价 0。套了三层的 `GridIndex` 是判据 11.6 第 3 条点名的形状，但全是有限类型，级不变 | 读源码 | 11.5、11.6 |
| 归纳类型 5 个 | 片段内 | `SolutionName B` 有无限分支，级不超过 max(3, B 的级) | 读源码 | 3.4 |
| 结构体、类 | 片段内 | 只有 `PadicTest` 例外；另外三个存族的结构体不在代价为正的圈上（1.4） | 读源码 | 11.2 |
| 商 | 片段内 | 代价 0 | 读源码 | 3.4、4.4 |
| 良基递归、强归纳，值在固定类型或 `Prop` | 片段内 | 代价 0。每步重造对象的归纳另算，见 4.9 | 读源码 | 11.2 |
| `choose`、`.choose`、`epsilon` | 片段内 | 从 ω 级的大范畴里选出一族对象时，族没有共同上界，见 4.2 | 读源码 | 11.2 |
| 极大理想、线性无关族、超滤、芽环、固定格上的佐恩 | 片段内 | | 读源码 | 11.1 |
| 代数闭包 | 片段内 | 一步构造时在有限级；逐步并时要取 ω | 凭记忆 | 11.5 |
| ℝ、ℂ、测度、拓扑、滤子、可测空间 | 片段内 | 有限级 | 凭记忆 | 11.1 |
| 对一切类型、环、域、范畴量化的命题 | 片段内 | 不花代价 | 读源码 | 8.4、11.2 |
| 对一切有限类型、域、范畴取值的数据（3 处，见 1.6） | 片段内 | 只让那个类型本身高出固定的级，不在圈上 | 读源码 | 3.2 |
| `decide` | 片段内 | 要直接求值的 `Nat` 函数先要有定值句 | 读源码 | 2.4 |
| 要更长的塔 | 没有发现 | 只限读过的部分 | 读源码 | 12.2 |

---

## 3. Mathlib 一侧

**没有读 Mathlib 源码。本节凡是说到定义，全部〔凭记忆〕。** 计数〔精确〕。

**导入。** 整体 `import Mathlib` 只有一处：`Lib/General/LinearAlgebra/Base.lean:11`。它离终端文件 9 步，绝大多数模块经它间接导入整个库。单个模块的导入有 8 个文件 17 行，其中在终端文件导入闭包里的只有 `Statements.lean`、`New/Core/CappedMinorWitness.lean`、`New/Core/MaximalMinors.lean`。

**与层数有关的名字。** a 表示参数的级。

| 名字 | 文件数 | 记忆中的定义与代价 |
| --- | ---: | --- |
| `Set`、`Ideal`、`Submodule`、`IntermediateField` | 406、212、258、22 | 子集带条件，+1 |
| `PrimeSpectrum`、`ValuationSubring`、`Gal(…)` | 25、27、71 | +1 |
| `Filter`、`TopologicalSpace`、`MeasurableSpace`、`Measure` | 155、121、39、101 | 类型本身 +2 |
| `Polynomial` | 143 | 系数环为 a 时是 a（级至少 1） |
| `MvPolynomial σ R` | 103 | 对 σ 是 +2，对 R 是 0 |
| `Finsupp`、`MonoidAlgebra` | 105、39 | 对指标 +1 |
| `DirectSum` | 9 | 对指标 +1 |
| `FreeAbelianGroup`、`FreeCommRing`、`TensorProduct`、`ExteriorAlgebra` | 10、2、108、8 | 有限表的商，0 |
| `Localization`、`FractionRing`、`ResidueField`、`AdjoinRoot`、`PerfectClosure` | 35、12、35、11、13 | 商，0 |
| `AdicCompletion`、`WittVector`、`PreTilt`、`Filter.Germ` | 11、30、20、3 | 可数指标的函数，0（级至少 2） |
| `PowerSeries`、`MvPowerSeries` | 32 | 单变元 0；多变元对变元集 +2 |
| `AlgebraicClosure` | 9 | 若是一步构造，约 +2；若是逐步并，每次要取 ω |
| `ℂ_[p]`、`PadicAlgCl` | 64、59 | 有限级；一致完备化 +2 |
| `Cardinal`、`#…` | 16、48 | `Type u` 的商，级 g+1；证明里的良序走序数代表 |
| `WellOrderingRel`、`embeddingToCardinal`、`exists_wellFoundedLT` | 7 | 经良序定理，库的证明借道一切基数 |
| `CommRingCat`、`ModuleCat`、`CommAlgCat`、`AddCommGrpCat` | 53、27、42、29 | 结构体含字段 `Type u`，级 g+1 |
| `Scheme`、`Spec`、`Over` | 54 | `Spec R` 约 +2；整体截面 0；见 4.4 |
| `HasExt`、`Ext` | 35 | 导出范畴里的态射，经局部化；代价没有把握 |
| `IsGrothendieckAbelian`、`Injective.ι` | 2 | 小对象论证，步骤代价 0，但要一个正则基数的初始序数 |
| `RestrictedProduct`、`AdeleRing` | 6 | 函数空间的子集，有限级 |

---

## 4. 最可能卡住层数指定的地方

### 4.1 连续性引理

**位置。** `Lib/Cohomology/Etale/ContinuityAtlas.lean:106` `IsCohomContinuous.of_atlas`，配 `Lib/Cohomology/Etale/TestEnvelope.lean:70` `exists_functorial_test`。

**源码做了什么。**〔精确〕
1. 命题（:53–55）对任意小滤过系统 D 说话，条件是 D 的各项相对仿射。
2. 证明（:108）对上同调次数 n 归纳，`generalizing D`。
3. :109 取出各项的表示环 B_j。:112 对 `colimit B` 与全部 B_j 造函子 E。
4. :125 把归纳假设用到由 E(B_j) 造出的新系统上。
5. E(S) 的定义（`TestEnvelope.lean:72–74`）：先取 `MvPolynomial (SolutionName (R o)) (R o)`，再对 o、对它的一切合格理想、对 S 到商环的一切同态取乘积。

**为什么卡。**〔推导；多项式环的代价凭记忆〕
- 记 ρ 为 R_o 的级，m = max(3, ρ)。`SolutionName (R o)` 不超过 m，多项式环不超过 μ = m+2，它的理想不超过 μ+1，E(S) 不超过 max(μ+2, S 的级+2)。取 S = R_o，ρ ≥ 3 时每走一步归纳，级抬高 4。
- 代价为正这一点不靠记忆。即使多项式环的代价是 0，E(S) 还要对全部环同态 S → 商环取积，这一步本身抬高 2。
- 归纳假设与结论用同一个站点 `CommRingCat⟨g⟩`。所以 g 只能取 ω。
- g = ω 时，B 是变元，各 B_j 的级没有共同上界。`colimit B` 与对 o 取和都落到 ω 以上，回不到同一站点。
- 两条合起来就是卡点形状。

**改法（首选）。** 给 `IsCohomContinuous` 加一条假设：对每个环 A 与 A 上的点，存在一个固定的类型 K，使各 D_j 的表示环都是 K 的子商。
- 归纳步保持它：E(B_j)、它们的张量积与商，仍是只依赖 K 的固定类型的子商。站点留在 ω。
- 〔复核补充〕这样还少一步。`exists_functorial_test` 的结论是“存在 E”，取出后 E 是变元，新的一族写不出共同上界。要把 E 写成公开的定义，或让引理的结论带上界；见复核说明第 3.5 节。
- **真实用法都满足它。**〔读源码〕零点轨迹与可逆轨迹写成 `Localization (closure N) ⧸ span (…)`（`Lib/Cohomology/Etale/AcyclicTests.lean:45–54`，用在 :56、`ValuativeDensity.lean:181,197`、`FieldExtension.lean:98–101`），是 A×A 的子商。`ProperBaseChange.lean:115–117` 的反单调族就是 `ValuativeDensity.lean:197` 那一种。有限生成子代数（`FieldExtension.lean:58`、`CrystallineCohomology.lean:89`）经基变换后是 `FreeAbelianGroup (T × A)` 的子商。
- 一般引理 `Components.isCohomEquiv_of_connected`（`ConnectedComponents.lean:187–209`）的假设要同样加强。它的两处实例（`ProperBaseChange.lean:52–60`、`ValuativeDensity.lean:542–554`）都满足。

**改法（备选）。** 把 E(S) 换成“带选定的求根与幂等分解运算的约化环”的自由对象，代价 0，站点可取固定的后继级。但 `proper_base_change` 在同一站点上另有代价为正的圈（见 4.8），所以单用这一条不够。

**塔长。** 加长没有用（判据 12.3 第 1 条）。

### 4.2 极大关系引理

**位置。** `Lib/PadicComparison/Descent/VDescent.lean:138` `exists_maximal_tensorPush_ne_zero`，用在 :224 `isCover_of_points`。

**源码做了什么。**〔精确〕
1. :140 用佐恩引理。:141 对链 c 里的每个关系 t，用 `choose` 选一个完全代数 B_t。:142–146 取乘积 `∀ t, (B t).1` 再局部化。
2. `isCover_of_points` 在 :240 对次数 n 强归纳。:241–256 先取极大元 B，再用 :245 造出 B₀。:255 把归纳假设用到 B₀ 上。:257、:258 连用两次极大元。

**为什么卡。**〔推导〕
- 链是 a 上关系的集合，级是 a+1。乘积的级至少是 a+2。
- 单看引理，把 B 放在高两级的地方就行。但归纳假设与 B₀ 要在同一个 `PerfectAlg⟨e⟩` 里，所以 e 只能取 ω。
- e = ω 时，`choose` 给出的族没有共同上界，乘积落到 ω+2，回不到 `PerfectAlg⟨ω⟩`。

**改法。** 引理的陈述不变，只改佐恩那一步。先证一条“切小”引理：
- 设 ψ : a → B 有关系 s = {(f,g) : ψ(f) ∣ ψ(g)}。取 B 里由 ψ(a) 与每对 (f,g) ∈ s 的一个整除见证生成的完全子代数 B′。
- 关系不变：见证在 B′ 里，所以 s 里的整除还成立；反过来 B′ 里的整除在 B 里也成立。
- 非零性不变：z 推到 B 里不为零，所以推到 B′ 里已经不为零。
- B′ 是固定环 R_a 的商。R_a 是 S 上以 a 与 a×a 为变元的完全多项式代数，只依赖 a。
- 于是 `choose` 选的是 R_a 的理想，族有共同上界，e = ω 就够。

**塔长。** 加长没有用。

### 4.3 测试环的胞腔族

**位置。** `Lib/PadicComparison/Descent/ReductionModP.lean:97–103`，`structure PadicTest` 的字段 `Cell : Index → _`（:99）。

**源码做了什么。**〔精确〕
1. `ProdRing := ∀ i, c.Cell i`（:112），`algFunctor : PadicTest ⥤ CommAlg OC`（:137）。
2. 覆盖引理 `exists_padicTest_cover`（`TestCover.lean:73–85`）从环 B 造一个测试环。令 P := `MvPolynomial (SolutionName B) B`，指标是 P 的一部分理想 q，胞腔是 `P ⧸ q`。
3. `devissage_bijective`（`TestCover.lean:106–126`）与 `isAcyclicAt_perfectTilt`（`AlmostAcyclic.lean:53–69`）都对次数归纳，把这个乘积环当成下一步的 B。

**为什么卡。**〔推导〕
- 每一步把级抬高约 4，所以 `PadicTest⟨g⟩` 只能取 g = ω。
- 但对变元 c，`c.Cell i` 的级依赖 i，没有共同上界。`ProdRing c` 落到 ω+2，`algFunctor` 回不到 `CommAlg⟨ω⟩`。

**改法。** 字段换成一个环 R 与一族理想 `I : Index → Ideal R`，胞腔定义为 `R ⧸ I i`。商不抬高级，所以胞腔的级不超过 R 的级，与 i 无关。源码里造测试环的 5 处都套得进去：〔用法精确；套法是推导〕

| 构造 | 怎样套进去 |
| --- | --- |
| `TestCover.lean:82`（调用 `cellPoint`） | R 取 P |
| `VDescent.lean:60`（调用 `cellPoint`） | 指标是 `Unit`，R 取 W，理想取 0 |
| `ConnectedComponents.lean:123`（调用 `cellPoint`） | 原指标的一个子集，R 不变 |
| `ReductionModP.lean:133`（`twist`，直接写尖括号） | 不动胞腔 |
| `Lib/Cohomology/PointClass/ProjectivePointClass.lean:79`（直接写尖括号） | 指标是 `Unit`，唯一的胞腔是 O_C 本身；R 取 O_C，理想取 0 |

`cellPoint`（`ConnectedComponents.lean:75`）自己的参数现在是一族环，要跟着改成一个环加一族理想。

怎么找全的（`padictest.txt`）：沿 `import` 能看见 `PadicTest` 的文件有 98 个，其中 34 个正文提到测试环一类的名字。在这 34 个里列出全部“第一分量像指标、第二分量像胞腔族”的尖括号，共 57 组，逐组看过。

**塔长。** 加长没有用。

### 4.4 概形（判断不了）

**位置。** Mathlib 的 `AlgebraicGeometry.Scheme`。源码里 54 个文件用到 `Scheme`、`Spec`、`Over` 或 `Under`。引用链上的例子：
- `Lib/General/Geometry/ProperSchemes.lean:33–34`（14 步）：在同一个证明里用了 `X.affineCover.finiteSubcover`、`toSpecΓ` 与 `Sigma.desc`。
- `Lib/Shimura/AbelianScheme/KernelRing.lean:155–157`（14 步）：用了 `Scheme.isoSpec` 与一般纤维积。
- `Lib/General/Geometry/ConstantFunctions.lean:50–63`（14 步）：用了“fpqc 覆盖下可表函子是层”。

**源码自己就有一个圈。**〔精确〕`fibrePower_spec`（`Lib/Shimura/IntegralModel/UniversalPoints.lean:280`，12 步）在 :291 对因子个数归纳，每步用概形的纤维积添一个因子。所以只要库里纤维积的代价为正，这里的 `Scheme` 就只能取 ω。〔推导〕

**担心什么。**〔凭记忆〕
- `Spec` 把级抬高约 2，整体截面不降低它。库里若把两者写成 `CommRingCat.{0}` 与 `Scheme.{0}` 之间的伴随，又在同一个 `Scheme.{0}` 里说 `X ≅ Spec Γ(X)`，圈的代价就是正的，只能取 ω。
- 一般纤维积、仿射开覆盖、粘合要对点取和；结构层本身也是存在结构体里的一族类型。这两样在 ω 处没有共同上界。
- 两条若在同一处相遇，就是卡点形状。

**要什么证据才能定。** 读 Mathlib 里 `Scheme`、`Scheme.affineCover`、纤维积的存在、Γ 与 Spec 的伴随、fpqc 层条件这几处；或对这几条声明跑一次层数指定。最先看纤维积的代价：若是 0，上面那个圈不花代价。

**改法（若真的卡住）。** 让概形带两个级：局部是 `CommRingCat⟨g₀⟩` 的 `Spec`，整体在 g，g₀+2 ≤ g。`toSpecΓ` 在 g+2 级陈述，伴随改成跨级的 Hom 双射。

### 4.5 良序的直接用法

7 个文件 8 行，都要改写，都便宜。〔位置精确；库的证明借道一切基数，凭记忆〕

| 位置 | 良序的集合 | 换成什么 |
| --- | --- | --- |
| `Lib/SiegelWeil/RallisInner/SharpData.lean:488,493` | 数域的全体有限素点（可数） | 只要一个线序；可数集上直接造 |
| `New/Columns/JetExponentBound.lean:73` | 全体有限素点 | 同上 |
| `Lib/GaloisRep/BaseChange/WeilDataExtension.lean:121` | 全体有限素点 | 同上 |
| `Lib/GaloisRep/Main/AttachedDeterminant.lean:156` | 全体有限素点 | 同上 |
| `New/Selmer/TrianglePrimes.lean:55` | 有限集 | 用 `Fintype` 的编号 |
| `Lib/Shimura/ThetaModuli/CutOutIdeals.lean:82` | 有限的变元集 | 同上 |
| `Lib/Adelic/Witt/SpaceOperations.lean:84` | 有限集（`embeddingToCardinal`） | 同上 |

一次解决的办法：用佐恩引理直接证良序定理，替换库里那条证明（判据 11.3）。库内部还会间接用到良序，字面上看不见。

### 4.6 不可数基数的等式

- `Lib/PadicHodge/PeriodRings/Ainf.lean:30–32`：`#ℂ = #(PadicAlgCl p)`。
- `Lib/General/LinearAlgebra/CommonEigenvectors.lean:52–70`：由基数相等推出 ℂ 与 L 的环同构可以延拓，用超越基。
- 两条都离终端文件 6 步（`New/Heights/Heights.lean:86,89`）。
- 同一个等式还用来取一个 ℂ ≃ 代数闭包的环同构（`Ainf.lean:74–77`，其中 `cantor` 只说 ℵ₀ < 2^ℵ₀）。
- 牵出无穷基数的 κ·κ=κ。库里这条走序数代表〔凭记忆〕。换掉良序定理的证明后，判据说它通过（11.3）。

### 4.7 足够内射对象

- 实例：`Lib/Cohomology/Etale/Functoriality.lean:41` `IsGrothendieckAbelian.{1} (AbFunctor C)`。
- `Injective.ι` 只在两处用到，都是维数移动：
  - `H.sigma_bijective`（`Lib/General/Algebra/DisjointUnions.lean:23,30`，17 步）；
  - `H.dimension_shift_induction`（`Functoriality.lean:47,50`）。它是 `induction` 自动选用的消去子，例如用在 `Functoriality.lean:58,63,84`。
- 库若走小对象论证，步骤代价是 0，但要用一个正则基数的初始序数，又回到良序。库若用 ∏ℚ/ℤ 一类的内射包，代价为正，同一范畴里又要取小余极限，就成卡点形状。〔凭记忆〕
- **备选改写：两处都改用投射覆盖，代价 0。但它不是现成的。**〔推导〕源码的投射覆盖 `exists_acyclic_cover`（`Lib/Cohomology/Etale/BijectiveComparisons.lean:40–44`）自己就引用了 `sigma_bijective`，要先断开这个依赖：
  1. 直接证 `freeAb (sigma (reprBy (c ·)))` 是投射对象。它到 F 的态射就是各个 `F (c i)` 的积里的一个元素，而满射的积还是满射。单个可表函子的情形源码里已有（`Lib/Cohomology/Hodge/WitnessCocycles.lean:49`）。
  2. 把 `sigma_bijective` 推广到任意一族函子的直和，对次数归纳，每个成员取一个投射覆盖。
  3. 证 `dimension_shift_induction` 时，把 n+1 次类写成 δ(z)，z 是覆盖的核上的 n 次类。n ≥ 1 时对 z 用归纳假设；n = 0 时取推出。

### 4.8 代价为正、但族有共同上界的归纳：取 ω 就行

- `IsProperOver.proper_base_change`（`Lib/Cohomology/ProperBaseChange/ProperBaseChange.lean:37`）：:41 对次数归纳，:42 每步重取 `exists_placeSpace_cover`（`ProperFunctors.lean:72`）。每步把级抬高约 4 到 5。族是一个固定环的剩余域与赋值环，有共同上界。
- 所以这个站点只能取 ω，但不卡。它也说明 4.1 的备选改法单独不够：:53 在同一站点上用了连续性引理。
- 同类：`exists_cell_over`（`TestCover.lean:37`）、`exists_faithfullyFlat_padicTest`（`VDescent.lean:52`）。
- 〔复核补充〕本文原先把 `TestOver` 的覆盖实例（`Lib/Cohomology/Kunneth/LerayHirschBasis.lean:93–97`）也列在这里，这不成立。它调用对任意一族环陈述的 `exists_functorial_test`，同一站点上又有 `devissage_bijective` 的次数归纳，照原样落在卡点形状里；另证一条只有一个环的引理即可。另外，`IsCohomDense.of_affine_cover`（`Lib/Cohomology/ProperBaseChange/ValuativeDensity.lean:559–572`）把有限个环的乘积放回站点，要用判据的“指标有限”规则。见复核说明第 7.1、7.3 节。

### 4.9 被源码排除的担心

| 担心 | 源码里的事实 |
| --- | --- |
| 到处都是大范畴 | 700 个文件没有任何箭头，`New/` 的 232 个全在其中（两个小例外见 1.2） |
| 序数、`aleph`、`beth`、宇宙是不可达基数 | `Ordinal` 0；`aleph0` 以外的 `aleph`、`beth` 0 |
| 同一个 `Cardinal` 上既取幂又取族的上界 | 没有找到。17 行 `Cardinal` 全看过，只和有限数、ℵ₀ 或一次相等有关 |
| 类型值递归套着类型值递归，越抬越高 | 套着写的有 1 处：`GridIndex`（`New/Exchange/GridParameters.lean:32`）。每步只加一个有限类型，代价 0，所以不抬高〔推导〕 |
| 还有别的归纳每步重造对象、抬高级 | 有箭头的 113 个文件里，归纳与递归的写法共 212 行（`induct.txt`），逐行看过。每步抬高级的只有 5 处：4.1、4.2 各一处，4.3 两处，4.8 一处。另有 3 处要看库：两处内射包（4.7），一处概形纤维积（4.4）。其余代价 0〔推导〕 |
| 同样的归纳藏在没有箭头的 700 个文件里 | 没有找到。每一步可能更换类型的归纳共 38 条声明（`typeind.txt`），逐条看过；真的更换的有 20 条。换上的只有四种：有限集；固定代数闭包里的中间域；子空间、固定空间、与固定空间的积或张量积；原环上的多项式环。对被换掉的类型，代价都是 0〔推导；多项式环凭记忆〕。例如 `Lib/ClassField/Global/Avatars.lean:189`、`Lib/General/Analysis/HolomorphicIntegral.lean:48`、`Lib/GLn/SchurModule/SchurMatrix.lean:57` |
| 看不出来的自我递归 | 1581 条有名字的声明里，真的自己引用自己的只有 2 条（`selfrec.txt`）：`Lib/Cohomology/Etale/RelativeChains.lean:84`、`Lib/PadicComparison/HodgeTate/HodgeTatePairs.lean:132`。代价都是 0〔推导〕 |
| 嵌套、互递归、余归纳 | 0 |
| 小性、收缩、宇宙比较 | `Small`、`Shrink`、`UnivLE`、`EssentiallySmall`、`LocallySmall` 都是 0 |
| 层数算术 | `imax`、层数 `+n` 是 0；`max` 只有 4 行 |
| 导出范畴、分解、层化 | 字面 0；`Ext` 直接在函子范畴里取 |
| 对任意大指标取积的系数函子 | `piAbFunctor`（`Lib/Cohomology/Etale/Defs.lean:211`）的指标是小类型；看到的实例是 `Bool` 与固定的小集合（`Lib/PadicComparison/HodgeTate/HodgeTateMap.lean:94–112`、`RootSystems.lean:99`） |
| 站点之间来回造，抬高级 | 站点之间的函子代价都是 0；没有从别的站点反造 `PadicTest` 的函子 |
| 别的站点对象也存一族类型 | 没有，只有 `PadicTest`。另外三个存族的结构体不是站点对象（1.4） |
| 取了上同调，又把上同调群当系数再取上同调 | 没有这种圈。上同调群在宇宙 2（`Lib/Cohomology/Etale/Defs.lean:45,71`），系数函子取值在宇宙 1（同文件 :41）；`Shrink` 是 0，降不回来 |
| 对参数个数 d 归纳时更换范畴 | `IntegrationOverLine.lean:110–120` 每步换成点的范畴，代价 0 |
| 数域的归纳不断取扩域 | 都在同一个固定的代数闭包里（`Lib/GaloisRep/Main/AttachedDeterminant.lean:43`），不抬高 |
| 自定义公理、本机求值 | 0 |

---

## 5. 边界与先后顺序

### 5.1 这次摸底回答不了什么

1. **不知道证明在不在片段里。** 没有机器求解过任何一条层数约束。
2. **字面计数不是依赖闭包。** 导入可达、词面引用链都比真正的依赖粗。
3. **看不见 Lean 自动补上的东西**：隐式层参数、类型类的查找路径、`simp`、`aesop`、`grind` 生成的证明项。这些会带进 Mathlib 的引理，例如良序。
4. **所有 Mathlib 定义的代价都凭记忆。** 记错一条，相应的手算就要重做。
5. **没有通读全部源码。**
   - 通读或大段读过约 45 个文件：`Lib/Cohomology/Etale/` 全部 17 个，加上下降、真基变换、晶体比较的主干。
   - 有箭头的文件里，下面 34 个没有通读，只搜过归纳、递归、和、积、无限多变元、代数闭包、造测试环这几类写法，再读命中处的原文：`Lib/Cohomology/Hodge/{CupProduct,DepthVanishing,DiagonalClass,FixedPointFormula,GrothendieckSymbol,Kunneth,PointClass,WitnessCocycles}`、`Lib/Cohomology/PointClass/{GaloisRep,HomogeneousCoords,LinePointClass,LocusEquations,PointClassProduct,ProjectivePointClass}`、`Lib/Cohomology/ProjectiveLine/{LineChernClass,NormalizationPullback,PerfectLine}`、`Lib/Cohomology/ProperBaseChange/KummerLine`、`Lib/Cohomology/SmoothBaseChange/SmoothBaseChange`、`Lib/Cohomology/WoodsHole/IsolatedCoincidences`、`Lib/General/Geometry/{ChartedSchemes,EtaleCharts,LocalTerms,ProperAtlas}`、`Lib/PadicComparison/Crystalline/PeriodLifting`、`Lib/PadicComparison/CrystallineFrobenius/DenseRelation`、`Lib/PadicComparison/Duality/MovingKernel`、`Lib/PadicComparison/HodgeTate/{GaloisTwist,GaloisWeight,HodgeTateMap,HodgeTateVectors}`、`Lib/PadicComparison/ToricTower/CrystallineLines`、`Lib/Shimura/HeckeTower/WildType`、`Lib/Shimura/IntegralModel/UniversalPoints`。
   - 其余带概形字样的文件（`Lib/Shimura` 的大部分）只看了搜索命中的行。
   - 没有箭头的 700 个文件，除了 1.3 到 1.6 列出的位置与 `typeind.txt` 里的 38 条声明，都没有通读。
6. **改法没有写成 Lean。** 三处热点的层数手算与改法由第二位读者复核过，本文其余部分没有别人复核。

### 5.2 怎样改变“在真实导出文件上跑判据”的先后顺序

最划算的次序：

1. **先只对三个小闭包做层数指定**：`of_atlas` 加 `exists_functorial_test`；`isCover_of_points`；`PadicTest` 加 `devissage_bijective`。〔复核补充〕再加上 `TestOver` 的覆盖实例这一处。它们决定要不要改源码。改源码的周期最长，应当最先知道。只有箭头的 41 个文件里，不带概形字样的 3 个跟这一步走。
2. **同时查 Mathlib 概形的几条声明**（4.4），先看纤维积的代价。这是唯一一处可能要改库的大件。带概形字样的其余 38 个文件跟这一步走。
3. **在整份导出上数谁依赖良序定理。** 把良序定理换成佐恩的直接证明，一次处理 4.5、4.6 与 4.7 的一部分。
4. **再查足够内射对象与 `Ext` 的存在性**（4.7）。
5. **再查凭记忆的单项**：代数闭包、`CommRingCat` 的余极限、一致完备化。
6. **没有箭头的 700 个文件放最后。** 按源码看，对象都在有限级。真有问题，多半来自第 3 步的良序或第 5 步的单项。

原先的顺序若是“整份导出从头跑到尾”，第一次拒绝多半会停在上面 1 到 3 的某一处，而且每次只报一处。先跑小闭包更省。

---

## 6. 证据等级、核对与没有做成的部分

**读了源码得到的。** 第 1 节全部计数与位置；第 4.1、4.2、4.3、4.5、4.8 节“源码做了什么”；第 4.9 节；真实用法都有共同上界这一条。

**手算得到的，没有机器核对。** 全部级与代价；三处落在卡点形状；三处改法成立；站点只能取 ω。其中三处热点的几条，第二位读者另算过一遍，并用约束求解程序与缩小的骨架核过；那些程序检查的是写进去的约束与骨架，不是真实源码。

**凭记忆的。** 第 3 节全部定义；第 4.4、4.7 节；第 4.5、4.6 节里“库的证明借道基数”。

**做过的核对。**

| 核对 | 结果 |
| --- | --- |
| 813 个副本与固定提交的 blob 逐个比较 | 一致 |
| 各脚本连跑两次 | 逐字节相同 |
| 空目录里从固定提交整套重跑 | 十五项输出、六张清单全部相同；源码副本与去注释副本也相同 |
| 用另一种实现重数全部 143 类 | 总行数都与 `scan.tsv` 相同 |
| 有箭头的 113 个文件里，归纳与递归 212 行 | 逐行看过；每步重造对象的都读了原文 |
| 引用链的每条边看原文 | 都是真的引用 |
| 类型值递归用三种办法找（按写法、按结果类型、按自引用） | 一致：2 处真的递归，加 1 处只分情形 |
| 没有箭头的 700 个文件里，每一步可能更换类型的归纳 38 条 | 逐条看过归纳那一步换上的类型 |
| 造 p 进测试环的地方 | 5 处：调用 `cellPoint` 3 处，直接写尖括号 2 处。可能是测试环的尖括号 57 组，逐组看过 |

**没有做成的。**
- 没有判断概形、`Ext`、足够内射对象。缺 Mathlib 源码。
- 没有得到编译后的依赖闭包。缺 Lean。
- 有两个引理没有找到词面链：`exists_padicTest_cover` 是类型类实例，`H.dimension_shift_induction` 是 `induction` 自动选用的消去子。它们的用法是读源码确认的（`TestCover.lean:111`、`AlmostAcyclic.lean:62`；`Functoriality.lean:58`）。
- 5.1 第 5 条列出的文件没有通读。

---

## 7. 文件清单

都在 `rh-sentence-frozen-proof-level-survey-check/`。输出没有归档，`expected.sha256` 记着十五份输出的摘要。

| 文件 | 内容 |
| --- | --- |
| `run_all.sh`、`expected.sha256` | 一条命令重跑全部；十五份输出的摘要 |
| `scan.sh` | 计数，输出 `scan.tsv`；另写文件清单、blob 编号、源码副本与去注释副本 |
| `sample.sh` | 等距抽样 |
| `dist.sh` | 按目录的分布，输出 `dist.tsv`；另写三张文件清单 |
| `part.sh` | 按箭头与站点分成三份，输出 `part.txt` |
| `induct.sh` | 有箭头的文件里，归纳与递归的逐行清单，输出 `induct.txt` |
| `imports.sh`、`imports_args.txt` | 导入闭包，输出 `imports.txt` |
| `closure.sh` | 只在导入闭包上重数，输出 `closure.tsv` |
| `chain.sh`、`chain_args.txt` | 引用链，输出 `chain.txt` |
| `typedefs.py` | 结果类型是类型或打包对象的定义，输出 `typedefs.txt` |
| `structfields.py` | 存放类型的结构体字段，输出 `structfields.txt` |
| `selfrec.py` | 自己引用自己的声明，输出 `selfrec.txt`、`selfrec_all.txt` |
| `polydata.py` | 定义与结构体里对任意类型的量化，输出 `polydata.txt` |
| `typeind.py` | 每一步可能更换类型的归纳，输出 `typeind.txt` |
| `padictest.py` | 源码里在哪里造 p 进测试环，输出 `padictest.txt` |
| `cmdlines.py` | 换一种实现重数；只在 `open`、`attribute` 里的行，输出 `cmdlines.tsv` |
| `levels.py`、`ineq.py`、`ineq_controls.py`、`toys.py`、`toys_core.py`、`toys2.py`、`toys3.py` | 复核的程序，见复核说明第 12 节 |
