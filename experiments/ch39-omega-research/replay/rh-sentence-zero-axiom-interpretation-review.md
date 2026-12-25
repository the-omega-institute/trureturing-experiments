# 规范句子零公理解释的独立复核

复核对象是同目录的 [`rh-sentence-zero-axiom-interpretation.md`](rh-sentence-zero-axiom-interpretation.md)，下称原文。它证明的定理 M2 是：若一阶理论 $\mathcal T$ 证明句子 $\Phi$，则不加公理的 Lean 4 核心（L0）中有类型为 `∀ m, Rψ m = true` 的闭项。文中的 M1 指另一步选择消去，即由 $\mathcal T+\mathrm{AC}\vdash\Phi$ 得 $\mathcal T\vdash\Phi$，本文不审。写作环境里没有 Lean，下文所有 Lean 代码都**未编译**，也没有运行 `#print axioms`。文中提到的 `.mini` 与 `.py` 文件都在目录 [`rh-sentence-zero-axiom-interpretation-check/`](rh-sentence-zero-axiom-interpretation-check/) 里。

证据标注：
- 〔推导〕：步骤全部写出，可以逐行核对。
- 〔推导，概要〕：路线和每一步用到的引理写出，例行细节省略。
- 〔精确〕：整数计算，写明程序。
- 〔程序核对〕：证明项完整写出，并由我自己写的小类型检查器通过（第 7 节）。它不是 Lean 内核，也没有第二个人审过它。
- 〔只凭记忆〕：关于 Lean 内核、核心库、策略实现或文献的事实，没有核对源码或原文。
- 〔未核〕：没有检查。

文中“§x.y”指原文的节号，“DFn”“Ln”“Tn”沿用它的编号。

## 0. 总判定

**没有发现错误。** 重点部分逐行读过，每条都成立〔推导〕。这些部分是：L1、L2、L7、L8、L9，§5.1 的组合子，§7.1–7.5 的 T0–T4 译式，§9.3 的自然数引理与零公理理由。

**程序也核对过一遍**（第 7 节）。我写了一个小类型检查器，定义等式只有 β、δ、ι，不加公理，也不用定义的证明无关性、η 和 K 式归约。原文第 2、3、5.1、7、8 节与第 9.1、9.3–9.7 节的定义、引理和末步 `final` 都写成带显式动机的证明项，全部通过〔程序核对〕。$\Phi$ 与 (T0)–(T7) 的译式由公式语法机械生成，不靠手抄。这不等于通过了 Lean。

找到的是五处没写全或写法有风险的地方，都不是错误，已补写（第 3 节）：

1. **L2 的 `trTy_mk`：成立，理由没写全。** 证明 `cases h; rfl` 要让 `trTy (congrArg (Prod.mk false) rfl) v` 归约成 `v`，这要展开定理 `congrArg`，或者靠 Lean 4 对 `Eq` 的 K 式归约〔只凭记忆〕。展开 `congrArg` 后 `rfl` 确实通过〔程序核对〕。改成 `cases h; exact trTy_self _ v` 就只用 L3，两者都不需要（第 3.2 节）。
2. **§9.3 有三条引理的归纳动机要对第二个变量全称。** O7（三分）、S1、S2 的递归调用落在不同的 `b` 上，原文“对 `a` 归纳、对 `b` 分情形”没有写明这一点。已完整写出 O7、S1（第 3.3 节）。
3. **§9.3 的 O10 和 B1 的 `isZero` 一条：路线对，`0` 支没写明。** 原文对 `f`、`j` 本身分情形，这是对的。`f = 0` 时要由 `1 + d = 0` 推出矛盾，用 N7 加 `succ_ne_zero` 即可。要避免的是直接对等式 `1 + d = j` 作 `cases`：加法对第二个参数递归，`isZero (1 + d)` 会卡住。
4. **零公理理由要再补两条风险**（第 2.3 节）。第一，某个递归定义若没被识别成结构递归，会退回良基递归；`decreasing_by` 的默认策略可能带入 `propext`，定义等式也不再成立〔只凭记忆〕。第二，`cases` 生成的项里可能有 `HEq`、`eq_of_heq`、`noConfusion`。它们都不是公理〔只凭记忆〕，但与 §2.3 表中“不用 `HEq`、`eq_of_heq`”的说法不符。
5. **(T4a)(T4c) 原文只有文字。** 补写了 Lean 草图（第 3.1 节），(T4b) 的草图也一并写出。

**反例尝试**：按预先列出的方向手工试了 14 条，又随机生成 1300 组公式去试引理 A–D、定理 S 的表、(T5) 和 (T7)，都不构成反例（第 4 节）。

**与 M1 的接口**（第 5 节）：写出了 $\Phi_{\mathrm{ar}}$（用哥德尔 β 函数）和 $\mathcal T\vdash\Phi\leftrightarrow\Phi_{\mathrm{ar}}$ 的证明骨架。
- $\mathcal T$ 内的部分〔推导〕已写出，只有“PA 的推导可以相对化进 $\mathcal T$”按标准事实引用。用到 (T2a–c)、(T7)、层 1 的概括（(T5$_0$) 取 $k=0$、$\varphi$ 为算术公式）和 (E1)(E2)。不用选择、(T6)、(T4)。
- PA 内的 β 延长引理只到〔推导，概要〕。带余除法、Bezout、Euclid 三条标准引理没有逐条写出。
- **更短的路线：把 M2 直接用到 $\Phi_{\mathrm{ar}}$ 上**（第 5.7 节）。这时 M1 只需对算术句给出 $\mathcal T\vdash\Phi_{\mathrm{ar}}$，不必再证 $\mathcal T\vdash\Phi\leftrightarrow\Phi_{\mathrm{ar}}$。L0 一侧要的闭项 $\Phi_{\mathrm{ar}}^*\to$ `∀ m, Rψ m = true` 已完整写出〔程序核对〕，只用带余除法和沿码归纳，不要中国剩余定理。

另一位读者独立读完了原文的全部章节，结论也是没有错误。两次阅读互不依赖。

## 1. 逐条判定表

| 位置 | 判定 | 我核对的要点 |
| --- | --- | --- |
| L1 `isSucc`、`succ_ne_zero` | 成立 | `Nat.rec` 的动机 `fun _ => Prop : Nat → Type`，是到 `Prop` 的大消去。`Eq.subst` 的参数次序是 `α motive a b h₁ h₂`，`motive := isSucc`，`a := succ n`，`b := 0`。`isSucc (succ n)` 经 ι 归约得 `True`，所以 `trivial` 类型对。`isSucc 0` 经 ι 归约得 `False`；字面量 `0` 由内核转成 `Nat.zero`〔只凭记忆〕 |
| L1 `succ_inj` | 成立 | `congrArg Nat.pred h : Nat.pred (succ n) = Nat.pred (succ m)`。`Nat.pred` 是对 `0`／`succ` 的 `match`，对变量 `n` 也作 ι 归约得 `n` |
| L1 `isTrue`、`false_ne_true` | 成立 | `h.symm : true = false`，`isTrue true` 经 ι 归约得 `True`，结论类型 `isTrue false` 经 ι 归约得 `False` |
| L1 `natEM`、`boolEM` | 成立 | 四个模式两两不交且穷尽。递归调用 `natEM n m` 落在第一参数的前驱上，是结构递归。两个 `Or.inr` 分支的 `h`、`h.symm` 方向都对 |
| L1 `idxEM` | 成立 | `cases h1`、`cases h2` 的两端都是模式变量 `a b`、`n m`，合法。`congrArg Prod.fst h` 的类型经投影归约是 `a = b`。重叠模式按次序取第一支，不影响类型 |
| L1 `stab_of_em` | 成立 | |
| L2 `S_tr`、`S_tr'` | 成立 | `p q` 是隐式局部变量，`cases h` 就是 J。之后 `trTy rfl x` 经 ι 归约得 `x`（DF4），`id` 的类型对上 |
| L2 `trTy_mk` | 成立；理由没写全，已补 | `cases h` 合法，因为 `j'` 是变量。但目标 `trTy (congrArg (Prod.mk false) rfl) v = v` 的 `rfl`，要求 `congrArg … rfl` 归约成构造子 `Eq.refl`。办法有两种：展开定理 `congrArg` 后作 ι 归约（内核可以展开定理〔只凭记忆〕），或者靠 Lean 4 对 `Eq` 的 K 式归约〔只凭记忆〕。展开后 `rfl` 通过〔程序核对〕。第 3.2 节改用 L3，两者都不需要 |
| L3（顺带核对） | 成立 | 两条路线都对。Hedberg 路线里 `hf_const` 的 `inl` 支由 `Or.casesOn` 的 ι 归约给出。`hedberg_aux` 的 `cases h` 中 `q` 是变量，合法。`idx_uip` 的三段传递链类型逐一对上。另注：Lean 4 有 K 式归约，`h : p = p` 时 `trTy h x` 与 `x` 本来就定义等同〔只凭记忆〕，不影响结论 |
| L7 稳定 | 成立 | `Lv0 a k` 是两个 `Idx` 等式的合取。用 `stab_and (stab_of_em (idxEM _ _)) (stab_of_em (idxEM _ _))`，对一切 `a k` 成立，不需要 `SD` |
| L7 `Lv0_cong` | 成立 | 逐项核对：`(eqv_fst ek).symm.trans hk : k'.1 = (false,0)`。`ha.trans (congrArg (Prod.mk false) (toNat_cong ek)) : a.1 = (false, toNat k')`，再左接 `(eqv_fst ea).symm`。`Lv1` 同理 |
| L8 `toNat_cong` | 成立 | `cases h` 的等式经 whnf 是 `p = q`，两端都是变量。`unifyEq` 先归约再代换〔只凭记忆：策略实现〕；原文已注明可以先 `show`。之后对 `p` 分情形。`(false, 0)` 支：`e : (seN 0).E v w` 定义等于 `v = w`，两边的 `toNat` 都归约到 `v`、`w`。`(false, succ _)` 支与 `(true, _)` 支两边都归约到 `0`。`toNatTy` 的 `true` 支不再对 `Nat` 分情形，所以 `k` 是变量也能归约 |
| L8 `nat_norm` | 成立 | `h : p = (false, 0)`，一端是变量 `p`，且 `p` 不在另一端出现，代换合法。之后两边都归约到 `⟨(false,0), v⟩` |
| L8 `eqv_nat_iff` | 成立 | 反方向先把两边都代换成 `(false,0)`，再用 `⟨rfl, h⟩`。匿名构造子要把 `eqv` 展开成 `Exists`，展开用默认透明度〔只凭记忆：策略实现〕；不行就改写成 `Exists.intro` |
| L8 `IsNat` 的四条 `rfl` | 成立 | `(natD n).1` 归约得 `(false, 0)`，`succD`、`addD`、`mulD` 都先展开成 `natD _` |
| L9 `SD_natD` | 成立 | `(seN 0).S n` 归约得 `True` |
| L9 `SD_iotaD` | 成立 | `false` 支：`SD ⟨(true,0),⟨j,v⟩⟩` 归约得 `(seM 0).S ⟨j,v⟩`，再得 `(seN j).S v`，与原像的 `SD` 相同。`true` 支：值是 `zeroD` |
| L9 `succD_cong`、`addD_cong`、`mulD_cong` | 成立 | `eqv_nat_iff rfl rfl` 的两个 `rfl` 是 `IsNat (succD _)` 等。`toNat (succD a)` 归约得 `succ (toNat a)`。`(· + toNat b) (toNat a)` 经 β 归约就是 `toNat a + toNat b`。隐式参数可能要显式给出，属于写法问题 |
| L9 `iotaD_cong` | 成立 | 不要求 `eqv k k'`，因为 `iotaD` 不看第一参数。`false` 支：外层 `rfl : (true,0) = (true,0)`；内层是 `(seM 0).E ⟨j,v⟩ ⟨j,w⟩`，即 `∃ h' : j = j, …`，取 `h' := rfl` 归结为 `e`。`true` 支两边都是 `zeroD` |
| §5.1 `Stab` 组合子五条 | 成立 | 逐条手工类型推导。`stab_all` 里 `f a sa` 的次序与 `∀ a, SD a → F a` 一致 |
| §5.1 `Rep` 组合子四条 | 成立 | `rep_imp` 对前件反向使用 `hF b a sb sa (eqv_symm e)`，参数次序对 |
| §5.1 `TermOK` 组合子 | 成立 | `termOK_succ` 的 `SD` 分量是 `trivial`，因为 `SD (succD _)` 归约得 `True`。`termOK_iota` 只用 `hu`，不用 `ht` |
| §5.1 `rep_mem` | 成立 | `mem_left` 的参数是 `sa sa' sb hm e`；这里依次传入 `SD (t a)`、`SD (t b)`、`SD (u a)`、`h`、`eqv (t a) (t b)`，得 `mem (t b) (u a)`。再经 `mem_right`，配上 `SD (t b)` 与 `eqv (u a) (u b)`，得 `mem (t b) (u b)` |
| §5.1 `rep_eqv`、`rep_Lv0` | 成立 | `eqv_trans (eqv_symm …) (eqv_trans h …)` 的类型是 `eqv (t b) (u b)` |
| 引理 D（§5.2） | 成立 | 对项归纳；对垃圾值也成立，见第 2.5 节 |
| §7.1 (T0) | 成立 | `Lv0 k zeroD` 定义等于 `((false,0)=(false,0)) ∧ k.1 = (false, 0)`，第二分量就是 `h.1 : IsNat k`。`Lv1` 相同 |
| §7.2 (T1a) | 成立 | 译式的形状与 $(\exists^{\mathrm n}k\,(A\vee B))^*$ 逐层对上。取 `k := natD j`，`Lv0 (natD j) zeroD` 由 `⟨rfl, rfl⟩` 得到。对 `i` 分情形后，`Lv0 ⟨(false,j),v⟩ (natD j)` 归约得 `… ∧ (false,j) = (false,j)`，`Lv1` 支同理。对一切 `x` 成立，不需要 `SD x` |
| §7.2 (T1b) | 成立 | `congrArg Prod.snd (hx.symm.trans hx') : toNat k = toNat k'`。再用 `eqv_nat_iff hk hk'` 的反方向。**等词解释为 `eqv` 时唯一性成立**：两个层号都是自然数，`toNat` 相同 |
| §7.2 (T1c) | 成立 | 由 `congrArg Prod.fst` 得 `false = true` |
| §7.3 (T2a–c) | 成立 | 逐条核对第 2.2 节表中的 DF5、DF6、DF10。`n + 0 = n` 需要 `IsNat n`，因为 `addD n zeroD` 总是自然数，而 `n` 未必是。其余三条两边定义相等。DF10 依赖核心库加法、乘法对第二参数递归〔只凭记忆〕，可改用自定义的 `add`、`mul` |
| §7.4 (T3) | 成立 | 译式形状逐层对上。`l = 0` 支的 `mem` 归约得 `False`。`succ l` 支：`toNat (succD (natD l))` 归约得 `succ l`，`Lv0 x (natD l)` 的第二分量就是 `hm` 拆出的 `h`。对一切 `x X` 成立 |
| §7.5 (T4a) | 成立（原文只有文字，已补草图） | `hx : p = (false, toNat k)`，`p` 是变量，代换合法。`iotaTy (false, toNat k) v` 的 `match` 不对第二分量分情形，所以 `toNat k` 卡住也能归约 |
| §7.5 (T4b) | 成立 | `hy.2` 的右端经 whnf 是 `(true, 0)`，`p` 是变量。`Ty (true,0)` 归约得 `Σ j, N j`，所以可以 `cases w`。`sy` 与原像的 `SD` 定义相等 |
| §7.5 (T4c) | 成立（原文只有文字，已补草图） | `h0 : (true,0) = (true,0)` 两端都是具体项，原文按规定用 L3。`h' : toNat k = toNat k'` 两端都不是变量；原文没有对它 `cases`，而是用 `trTy_mk` 和 `congrArg`，正确。**等词解释为 `eqv` 时单射性成立**：`eqv` 在层 ω 上先比层号再比 `E`，正好还原成原像之间的 `eqv` |
| §9.3 N1–N12 | 成立 | 每条的骨架见第 2.6 节。N1、N8 依赖 DF10〔只凭记忆〕 |
| §9.3 O1–O10 | 成立；O7 要写明动机对 `b` 全称，O10 要写明 `0` 支 | 骨架见第 2.6 节，O7、O9、O10 的完整写法见第 3.3 节 |
| §9.3 P1 | 成立 | 原文已细写。中间一支给出 `a + b = a' + b'`，两端都不是变量，只能改写，不能 `cases`。原文用 N6，正确。不等式链由第 6 节程序核对〔精确〕 |
| §9.3 B1、S1–S6 | 成立；S1、S2 要写明动机对 `b` 全称，B1 的 `isZero` 一条要写明 `0` 支 | 骨架见第 2.6 节，S1、B1 的完整写法见第 3.3 节 |
| §9.3 零公理理由 | 成立，补两条风险 | 见第 2.3 节 |

## 2. 专项检查

### 2.1 每个 `cases`／`subst` 的合法性

一端必须是局部变量，且它不在另一端出现；两端都是具体项时走 L3；两端都不是变量时不能代换，只能改写。

| 位置 | 被消去的等式 | 判定 |
| --- | --- | --- |
| L1 `idxEM` | `a = b`、`n = m`（模式变量） | 合法 |
| L2 `S_tr`、`S_tr'` | `p = q`（隐式变量） | 合法 |
| L2 `trTy_mk` | `j = j'`（隐式变量） | 合法 |
| L3 Hedberg（`symm_trans_self`、`hedberg_aux`） | `p = q`，`q` 是变量；目标里的 `idxEM p q` 随之改写 | 合法 |
| L8 `toNat_cong` | `⟨p,v⟩.1 = ⟨q,w⟩.1`，经 whnf 得 `p = q` | 合法；原文已注明可以先 `show` |
| L8 `nat_norm`、`eqv_nat_iff` | `p = (false, 0)` | 合法 |
| L9 `iotaD_cong` | `p = q` | 合法 |
| §7.5 (T4a) | `p = (false, toNat k)`，`k` 与 `p` 无关 | 合法 |
| §7.5 (T4b) | `p = (true, toNat zeroD)`，右端经 whnf 得 `(true, 0)` | 合法 |
| §7.5 (T4c) | `p = (false, toNat k)`、`p' = (false, toNat k')` | 合法 |
| §7.5 (T4c) | `h0 : (true,0) = (true,0)` | 两端都是具体项，原文用 L3，正确 |
| §7.5 (T4c) | `h' : toNat k = toNat k'` | 两端都不是变量；原文没有代换，用 `trTy_mk` 改写，正确 |
| §9.3 S3、S4 | `l = 0`、`l = succ n`（`l` 是变量） | 合法 |
| §9.3 O8 | `a + d = b`（`b` 是变量） | 合法 |
| §9.3 P1 中间支 | `a + b = a' + b'` | 两端都不是变量，只能改写；原文用 N6，正确 |
| §9.3 B1 `isZero` | `1 + d = j` | 可以对 `j` 代换，但代换后得到 `isZero (1 + d)`，它卡住（加法对第二参数递归）。原文是对 `j` 本身分情形，正确；写法见第 3.3 节 |

顺带核对了另一位读者已逐行读过的部分中的同类位置：L6 的 `cases h0`、`cases h1`，§7.6 `compN_mem` 的 `cases h`，§7.7 的 `cases hp; cases hq`，§9.5 `push` 的 `cases h1; cases h2` 与 `template` 的 `cases hb`。全部合法。`mem_X0`、§7.7 的自环等式都走 L3。

### 2.2 声称的定义等式

重点查两类情形：对变量作后继，以及 `Prod.rec`／`Bool.rec`／`Nat.rec` 作用在变量上卡住。

- **DF1–DF3 对变量 `k` 成立。** `Nat.rec … (Nat.succ k)` 对任意 `k` 都有 ι 归约。`Prod.rec … (false, k)` 的主前提是构造子 `Prod.mk`，归约后得 `Bool.rec … false`，再得 `N k`。`Ty p` 在 `p` 是变量时卡住，原文每一处都先 `cases p`。
- **DF7 对变量 `l` 成立。** `memTy` 的 `match` 编译成 `Prod.casesOn`、`Bool.casesOn`、`Nat.casesOn`，对 `(false, Nat.succ l)` 三层都归约。`memTy` 的第二个参数类型依赖 `q`，`match` 会把它一并推广，这是标准的依赖消去。
- **DF9 对任意 `j` 成立，`j` 卡住也一样。** `iotaTy` 在 `false` 支不对 `j` 分情形。所以在 (T4a) 里，`toNat k` 卡住也能归约。
- **`toNatTy (true, k) v` 归约得 `0`，`k` 是变量也一样。** 原因相同：`true` 支不对 `Nat` 分情形。
- **DF10**〔只凭记忆〕：核心库 `Nat.add`、`Nat.mul` 对第二参数作结构递归。所以 `x + succ y` 归约得 `succ (x + y)`，而 `1 + d` **不**归约得 `succ d`。§9.3 的 O1 已正确地用 N3、N2 处理 `1 + j`；O10 和 B1 对 `f`、`j` 本身分情形，绕开了它，只是没有写出 `0` 支。
- **结构递归函数的方程** 如 `leb (succ a) (succ b)` 与 `leb a b`、`isq (succ k)` 的展开式：对变量参数都是定义等式〔只凭记忆：结构递归编译成 `brecOn`，对 `succ a` 作 ι 归约〕。前提是 Lean 真的选了结构递归，见第 2.3 节第 1 条。
- **(T4b) 的 `sy`** 是 `(seTy (true, toNat zeroD)).S ⟨j, v⟩`。它要先把 `toNat zeroD` 归约成 `0`，才能展开 `seM 0`；这一步可以作，因为 `zeroD` 是闭项。
- **§9.4 中 π 的译式。** `⟦π(u,v)⟧` 对任意 `u v` 都定义等于 `natD (pr (toNat u) (toNat v))`。它展开 `addD`、`mulD` 后正好是 `pr` 的定义体。

没有找到卡住而被当成定义等式的地方。

### 2.3 有没有隐含的公理

在重点部分里逐项找过：`funext`、`propext`、`Quot.sound`、`Classical.*`、排中律、`Decidable` 实例、`simp`、`omega`、`decide`。都没有出现。排中律只用于 `Nat`、`Bool`、`Idx` 的等式，由 L1 手工证明。补两条原文没写的风险：

1. **良基递归回退。** 若某个递归定义（`natEM`、`leb`、`anyUpTo`、`isq`、`bl` 等）没被识别成结构递归，Lean 会改用 `WellFounded.fix`，并用 `decreasing_tactic` 自动证明终止。这一步内部用 `simp_wf`／`omega`，可能带入 `propext`；方程也不再是定义等式，`rfl` 会失败〔只凭记忆〕。这些定义都是对前驱的递归，应当被识别成结构递归。保险的写法有两种：加 `termination_by structural`〔只凭记忆：Lean 4 的语法〕，或者直接写递归子。编译后用 `#print axioms` 检查每一条。
2. **`cases` 生成的项。** 对带非变量指标的等式作 `cases` 时，Lean 4 的 `cases` 会先推广指标，再解方程；项里可能出现 `HEq`、`eq_of_heq`、`Eq.mpr`、`Nat.noConfusion`、`Prod.noConfusion`。这些都是定理或定义，不是公理。`eq_of_heq` 的证明靠 `cast` 对自环等式的归约〔只凭记忆〕。但这与 §2.3 表中“不用 `HEq`、`eq_of_heq`”不符。要么删掉那句话，要么把这些消去手写成带显式动机的 `Eq.rec`。

另有两条不影响公理的写法问题：
- `def isSucc`、`def isTrue` 直接用递归子，可能要加 `noncomputable`〔只凭记忆：代码生成器不支持递归子〕。
- Lean 4 对 `Nat` 的 `induction`／`cases` 用自定义消去器，目标里显示 `n + 1`。它与 `Nat.succ n` 定义等同，消去器也不用公理〔只凭记忆〕。

### 2.4 T1、T3、T4 在“等词 = 遗传外延相等”下的译式

- **(T1) 每个对象恰在一层。** 在模型中层就是指标 `a.1`。存在性 (T1a) 对一切 `a` 成立。唯一性 (T1b) 的结论是 `eqv k k'`：两个层号都是自然数，`toNat` 相同，由 `eqv_nat_iff` 得到。(T1c) 是 `false ≠ true`。三条都不需要 `SD`。
- **(T3) 属于只在相邻层。** `mem x X` 只在 `X.1 = (i, l+1)` 且 `x.1 = (i, l)` 时可能为真，所以层号 $k$ 取 `natD l` 即可。两座塔之间与层 ω 上的 `mem` 都定义等于 `False`。
- **(T4a)** 是定义计算。
- **(T4b)** 的原像是 `⟨(false, j), v⟩`。这里 `eqv` 由 `eqv_refl` 给出，因为 `iotaD (natD j) ⟨(false,j),v⟩` 与 `y` 语法相同（代换以后）。
- **(T4c)** 在模型中是“层 ω 上的 `eqv` 拆成指标相等与 `E_j`”。两端的 `iotaD` 都是 `⟨(true,0), ⟨toNat k, v⟩⟩` 的形状，拆开后得到 `toNat k = toNat k'` 和 `E (trN h' v) v'`。前者给出 `eqv k k'`，后者经 `trTy_mk` 给出 `eqv x x'`。

### 2.5 垃圾值、引理 D 与 L9

模型里的垃圾值是：`succD`、`addD`、`mulD` 对非自然数按 `toNat = 0` 计算；`iotaD k x` 不看 `k`；`x` 在第二座塔时 `iotaD k x = zeroD`。

- **保持 `SD`（引理 D）。** `succD`、`addD`、`mulD` 的值都是 `natD _`，`SD` 恒为 `True`，不看输入。`iotaD k a` 的 `SD` 在 `a` 属于第一座塔时就是 `SD a`，在第二座塔时是 `SD zeroD = True`。所以对**一切** `SD` 输入都保持 `SD`。
- **同余（L9）。** `toNat_cong` 对一切 `eqv a b` 成立，包括非自然数：指标相同但不是 `(false,0)` 时两边都是 `0`。所以 `succD`、`addD`、`mulD` 的同余对一切 `eqv` 输入成立，不需要 `SD`。`iotaD_cong` 对一切 `eqv a a'` 成立，对第一参数不需要任何条件。
- 所以 `TermOK` 的两个分量对一切项成立，(E2) 对含 $S,+,\cdot,\iota$ 的任意公式都由引理 B 给出〔推导〕。

### 2.6 §9.3 每条自然数引理的证明骨架

记号：`le a b := ∃ d, a + d = b`。“定义”指 DF10 或函数本身的定义等式。每条都只用到 `Prop` 的 `Nat.rec`／`cases`、`congrArg`、`Eq.symm`、`Eq.trans`、`succ_inj`、`succ_ne_zero`、`false_ne_true`。

| 编号 | 判定 | 骨架 |
| --- | --- | --- |
| N1 | 成立 | `rfl`（DF10〔只凭记忆〕；或自定义 `add`） |
| N2 `0 + n = n` | 成立 | 对 `n` 归纳。`0 + 0` 归约得 `0`。`0 + succ n` 归约得 `succ (0 + n)`，用 `congrArg succ ih` |
| N3 `succ n + m = succ (n + m)` | 成立 | 对 `m` 归纳。`0` 支两边都归约得 `succ n`。`succ` 支两边分别归约得 `succ (succ n + m)`、`succ (succ (n + m))`，用 `congrArg succ ih` |
| N4 交换 | 成立 | 对 `m` 归纳。`0` 支：`n + 0` 归约得 `n`，用 `(N2 n).symm`。`succ` 支：`n + succ m` 归约得 `succ (n + m)`，由 ih 得 `succ (m + n)`，再由 `(N3 m n).symm` 得 `succ m + n` |
| N5 结合 | 成立 | 对 `k` 归纳。`0` 支用 `rfl`，`succ` 支用 `congrArg succ ih` |
| N6 左消去 | 成立 | 对 `n` 归纳，`m k` 固定。`0` 支：`(N2 m).symm.trans (h.trans (N2 k))`。`succ` 支：`(N3 n m).symm.trans (h.trans (N3 n k))` 给出 `succ (n+m) = succ (n+k)`，用 `succ_inj` 后套 ih |
| N7 | 成立 | 对 `m` 分情形。`0` 支：`h : n = 0`，得 `⟨h, rfl⟩`。`succ` 支：`h : succ (n + m') = 0`（定义），由 `succ_ne_zero` 得矛盾 |
| N8 | 成立 | `rfl`（DF10〔只凭记忆〕） |
| N9 `0 * n = 0` | 成立 | 对 `n` 归纳。`0 * succ n` 归约得 `0 * n + 0`，再得 `0 * n`，用 ih |
| N10 `succ n * m = n * m + m` | 成立 | 对 `m` 归纳。`0` 支两边都归约得 `0`。`succ` 支：左边归约得 `succ (succ n * m + n)`，右边归约得 `succ ((n*m + n) + m)`。中间是 `succ n * m + n = (n*m + m) + n`（ih），再经 N5、N4、N5 得 `(n*m + n) + m` |
| N11 交换 | 成立 | 对 `m` 归纳。`0` 支用 `(N9 n).symm`。`succ` 支：`n * succ m` 归约得 `n*m + n`，由 ih 得 `m*n + n`，再由 `(N10 m n).symm` 得 `succ m * n` |
| N12 分配 | 成立 | 左分配对 `k` 归纳：`n*(m + succ k)` 归约得 `n*(m+k) + n`，由 ih 得 `(n*m + n*k) + n`，由 N5 得 `n*m + (n*k + n)`，它定义等于 `n*m + n*succ k`。右分配由 N11 两次加左分配得到 |
| O1 | 成立 | `⟨0, rfl⟩`、`⟨k, rfl⟩`；`1 ≤ succ j` 取 `⟨j, one_add' j⟩`，其中 `one_add' j : 1 + j = succ j` 由 N3（`n := 0`）接 N2 |
| O2 | 成立 | `⟨d₁ + d₂, (N5 n d₁ d₂).symm.trans ((congrArg (· + d₂) h₁).trans h₂)⟩` |
| O3 | 成立 | `⟨succ d, congrArg succ h⟩`，因为 `n + succ d` 归约得 `succ (n + d)` |
| O4 | 成立 | 对 `d` 分情形。`0` 支：`h : n = succ m`，取右支。`succ d'` 支：`h : succ (n + d') = succ m`，用 `succ_inj` 后取左支 `⟨d', …⟩` |
| O5 | 成立 | N7 |
| O6 | 成立 | `h : succ n + d = n`。由 N3 得 `succ (n + d) = n`；它定义等于 `n + succ d = n + 0`。由 N6 得 `succ d = 0`，与 `succ_ne_zero` 矛盾。原文还列了 N4、N5，其实不需要，列上也无害 |
| O7 三分 | 成立；**动机必须对 `b` 全称** | 见第 3.3 节完整写法 |
| O8 | 成立；除 N12 外还要 N5 | 对 `h : a + d = b` 作 `cases`（`b` 是变量）。余量取 `d*a + (a*d + d*d)`：由左分配、两次右分配与 N5，得 `(a+d)*(a+d) = a*a + (d*a + (a*d + d*d))`。恒等式由第 6 节程序核对〔精确〕 |
| O9 | 成立 | 见第 3.3 节完整写法（`calc` 八步） |
| O10 | 成立；`0` 支没写明 | 对 `f`（`j`）分情形。`0` 支：`h : 1 + d = 0`，由 N7 得 `1 = 0`，与 `succ_ne_zero` 矛盾。`succ f'` 支：取余量 `f' * l`（`q * j'`），由 N4、N10（N4、N8）得到。第 3.3 节另给一种先换成 `succ d` 的写法 |
| P1 | 成立 | 原文已细写；三条不等式由第 6 节程序核对〔精确〕 |
| B1 | 成立；`isZero` 一条的 `0` 支没写明，同 O10 | `cases` 布尔值逐个 `rfl`，或由 `false_ne_true` 得矛盾。`cnd_true` 对 `h : c = true` 作 `cases`（`c` 是变量） |
| S1 `leb ↔ le` | 成立；**动机必须对 `b` 全称** | 见第 3.3 节 |
| S2 `eqb ↔ =` | 成立；同 S1 要对 `b` 全称 | `(0,0)` 两边都真。`(0,succ)`、`(succ,0)` 两边都假：左边由 `false_ne_true`，右边由 `succ_ne_zero`。`(succ,succ)` 用 ih，配 `congrArg succ` 与 `succ_inj` |
| S3 | 成立 | 对 `n` 归纳。`0` 支：正方向取 `⟨0, O1, h⟩`；反方向由 O5 得 `l = 0`，代换。`succ` 支：用 B1 拆 `bor`；正方向两支分别用 ih 加 O3、用 `⟨succ n, O1, h⟩`；反方向由 O4 分成 `l ≤ n`（ih 后 `bor true _` 归约得 `true`）与 `l = succ n`（代换后用 B1） |
| S4 | 成立 | 同 S3，把 `bor` 换成 `band` |
| S5 | 成立 | 由 S3 与 S2。反方向要 `q ≤ l`：由 O10 的第二式得 `q ≤ q * j`，再沿 `q * j = l` 改写 |
| S6 | 成立 | 对 `n` 归纳。`fact (succ n)` 归约得 `fact n * n + fact n`，由 N4 得 `fact n + fact n * n`。由 O1 得 `fact n ≤ …`，再由 O2 接 ih |

**最容易出错的三处**（完整写法见第 3.3 节）：
1. **O7、S1、S2 的动机。** 递归调用是 `trich a b`、`leb_iff a b`，`b` 是外层 `succ b` 的前驱，不是同一个 `b`。必须写成对 `∀ b` 的归纳，或者像下面那样对两个参数一起作结构递归。
2. **O10 与 B1 的 `1 + d`。** 加法对第二参数递归，所以 `1 + d` 不定义等于 `succ d`。直接对等式 `1 + d = f` 作 `cases`，得到的目标 `(1 + d) * l` 与 `isZero (1 + d)` 都卡住。原文对 `f`、`j` 本身分情形，没有这个问题；也可以先用 `one_add'` 换成 `succ d`。
3. **O9 的整理。** 证明要改写六七次（N3、N5 正反两次、`h`、N5、N10 和两处定义等式），漏一步就对不上。第 3.3 节用 `calc` 逐步写出。

## 3. 补写的证明（Lean 草图，未编译）

### 3.1 (T4a)(T4b)(T4c)

```lean
-- 未编译。只用 cases（J）、匿名构造子、Eq.subst，以及 L3、L2、L8 的引理。
theorem T4a (x k : D) : Lv0 x k → Lv1 (iotaD k x) zeroD := by
  cases x with | mk p v =>
  intro ⟨_, hx⟩
  change p = (false, toNat k) at hx          -- 投影归约
  cases hx                                    -- p 是变量：p := (false, toNat k)
  exact ⟨rfl, rfl⟩                            -- (iotaD k ⟨(false, toNat k), v⟩).1 ≡ (true, 0)；toNat zeroD ≡ 0

theorem T4b (y : D) (sy : SD y) (hy : Lv1 y zeroD) :
    ¬ ∀ k, SD k → ¬ (Lv0 k zeroD ∧ ¬ ∀ x, SD x → ¬ (Lv0 x k ∧ eqv y (iotaD k x))) := by
  cases y with | mk p w =>
  cases hy with | intro _ hp =>
  change p = (true, 0) at hp                  -- (true, toNat zeroD) ≡ (true, 0)
  cases hp                                    -- p := (true, 0)；sy 随之改写
  cases w with | mk j v =>                    -- Ty (true, 0) ≡ (j : Nat) × N j
  exact fun f => f (natD j) trivial
    ⟨⟨rfl, rfl⟩, fun g => g ⟨(false, j), v⟩ sy ⟨⟨rfl, rfl⟩, eqv_refl _⟩⟩
    -- sy : SD ⟨(true,0),⟨j,v⟩⟩ ≡ (seN j).S v ≡ SD ⟨(false,j),v⟩

theorem T4c (x x' k k' : D) (h1 : Lv0 x k) (h2 : Lv0 x' k')
    (e : eqv (iotaD k x) (iotaD k' x')) : eqv k k' ∧ eqv x x' := by
  cases x with | mk p v => cases x' with | mk p' v' =>
  cases h1 with | intro hk hx => cases h2 with | intro hk' hx' =>
  change p = (false, toNat k) at hx
  change p' = (false, toNat k') at hx'
  cases hx; cases hx'                         -- p, p' 都是变量
  cases e with | intro h0 e0 =>               -- h0 : (true,0) = (true,0)：两端具体，不 cases
  have e1 : (seM 0).E ⟨toNat k, v⟩ ⟨toNat k', v'⟩ :=
    @Eq.subst _ (fun t => (seM 0).E t ⟨toNat k', v'⟩) _ _ (trTy_self h0 ⟨toNat k, v⟩) e0   -- L3
  cases e1 with | intro h' e' =>              -- h' : toNat k = toNat k'：两端都不是变量，不 cases
  exact ⟨(eqv_nat_iff hk hk').2 h',
         ⟨congrArg (Prod.mk false) h',
          @Eq.subst _ (fun t => (seN (toNat k')).E t v') _ _ (trTy_mk h' v).symm e'⟩⟩
```

核对要点〔推导〕：
- (T4c) 的 `trTy_self h0 ⟨toNat k, v⟩` 要求 `h0 : P = P`。`h0` 的两端是 `(iotaD k ⟨…⟩).1` 与 `(iotaD k' ⟨…⟩).1`，都归约得 `(true, 0)`，所以类型对。
- `e0` 的类型定义等于 `(seM 0).E (trTy h0 ⟨toNat k, v⟩) ⟨toNat k', v'⟩`，因为 `(iotaD k ⟨(false,toNat k),v⟩).2` 归约得 `⟨toNat k, v⟩`。
- 最后一行把 `e' : (seN (toNat k')).E (trN h' v) v'` 改写成 `(seN (toNat k')).E (trTy (congrArg (Prod.mk false) h') v) v'`；后者正是 `eqv ⟨(false,toNat k),v⟩ ⟨(false,toNat k'),v'⟩` 第二分量的类型。用显式 `Eq.subst` 是为了不依赖 `▸` 猜动机。

### 3.2 `trTy_mk` 的稳健写法

```lean
-- 未编译
theorem trTy_mk {j j' : Nat} (h : j = j') (v : N j) :
    trTy (congrArg (Prod.mk false) h) v = trN h v := by
  cases h                        -- j' := j；目标 trTy (congrArg (Prod.mk false) rfl) v = trN rfl v
  exact trTy_self _ v            -- trN rfl v ≡ v（DF4）；左边由 L3，不需要 congrArg … rfl 归约成 Eq.refl
```

在不带定义证明无关性的类型论里，把 `trTy_self` 换成 L3 的 Hedberg 版本 `trTy_self'`，写法相同。

### 3.3 §9.3 中最容易出错的几条

```lean
-- 未编译。le a b := ∃ d, a + d = b。只用对 Nat 的结构递归、Or／Exists 的引入与消去、
-- congrArg、Eq.symm、Eq.trans、calc（Eq 的 Trans 实例就是 Eq.trans）。
def le (a b : Nat) : Prop := ∃ d, a + d = b

theorem zero_add' : ∀ n : Nat, 0 + n = n                                        -- N2
  | 0 => rfl
  | Nat.succ n => congrArg Nat.succ (zero_add' n)
theorem succ_add' (n : Nat) : ∀ m : Nat, Nat.succ n + m = Nat.succ (n + m)      -- N3
  | 0 => rfl
  | Nat.succ m => congrArg Nat.succ (succ_add' n m)
theorem add_assoc' (n m : Nat) : ∀ k : Nat, (n + m) + k = n + (m + k)           -- N5
  | 0 => rfl
  | Nat.succ k => congrArg Nat.succ (add_assoc' n m k)
-- add_comm'（N4）、succ_mul'（N10：succ n * m = n * m + m）按第 2.6 节的骨架写，此处从略

-- 1 + d 不定义等于 succ d（加法对第二参数递归），要证明
theorem one_add' (d : Nat) : 1 + d = Nat.succ d :=
  (succ_add' 0 d).trans (congrArg Nat.succ (zero_add' d))     -- 字面量 1 与 succ 0 定义等同〔只凭记忆〕

-- O7 三分。递归调用 trich a b 落在两个参数的前驱上，动机对 b 全称
theorem trich : ∀ a b : Nat, le (Nat.succ a) b ∨ a = b ∨ le (Nat.succ b) a
  | 0, 0 => Or.inr (Or.inl rfl)
  | 0, Nat.succ b => Or.inl ⟨b, one_add' b⟩                    -- succ 0 + b = succ b
  | Nat.succ a, 0 => Or.inr (Or.inr ⟨a, one_add' a⟩)           -- succ 0 + a = succ a
  | Nat.succ a, Nat.succ b =>
    match trich a b with
    | Or.inl ⟨d, h⟩ =>                                          -- h : succ a + d = b
        Or.inl ⟨d, (succ_add' (Nat.succ a) d).trans (congrArg Nat.succ h)⟩
    | Or.inr (Or.inl h) => Or.inr (Or.inl (congrArg Nat.succ h))
    | Or.inr (Or.inr ⟨d, h⟩) =>                                 -- h : succ b + d = a
        Or.inr (Or.inr ⟨d, (succ_add' (Nat.succ b) d).trans (congrArg Nat.succ h)⟩)

-- S1。leb 0 b ≡ true，leb (succ a) 0 ≡ false，leb (succ a) (succ b) ≡ leb a b（结构递归的定义等式）
theorem leb_iff : ∀ a b : Nat, leb a b = true ↔ le a b
  | 0, b => ⟨fun _ => ⟨b, zero_add' b⟩, fun _ => rfl⟩
  | Nat.succ a, 0 =>
    ⟨fun h => False.elim (false_ne_true h),                     -- h : false = true
     fun ⟨d, h⟩ => False.elim (succ_ne_zero (a + d) ((succ_add' a d).symm.trans h))⟩
  | Nat.succ a, Nat.succ b =>
    ⟨fun h => match (leb_iff a b).1 h with
       | ⟨d, hd⟩ => ⟨d, (succ_add' a d).trans (congrArg Nat.succ hd)⟩,
     fun ⟨d, hd⟩ => (leb_iff a b).2 ⟨d, succ_inj ((succ_add' a d).symm.trans hd)⟩⟩

-- O9：a ≤ s → succ (s*s + a) ≤ succ s * succ s，余量 d + s
theorem O9 {a s : Nat} : le a s → le (Nat.succ (s * s + a)) (Nat.succ s * Nat.succ s)
  | ⟨d, h⟩ => ⟨d + s, calc
      Nat.succ (s * s + a) + (d + s)
          = Nat.succ ((s * s + a) + (d + s)) := succ_add' _ _                              -- N3
      _ = Nat.succ (s * s + (a + (d + s))) := congrArg Nat.succ (add_assoc' _ _ _)          -- N5
      _ = Nat.succ (s * s + ((a + d) + s)) :=
            congrArg (fun t => Nat.succ (s * s + t)) (add_assoc' a d s).symm               -- N5
      _ = Nat.succ (s * s + (s + s)) := congrArg (fun t => Nat.succ (s * s + (t + s))) h   -- a + d = s
      _ = Nat.succ ((s * s + s) + s) := congrArg Nat.succ (add_assoc' _ _ _).symm          -- N5
      _ = (s * s + s) + Nat.succ s := rfl                                                   -- 定义（N1）
      _ = Nat.succ s * s + Nat.succ s := congrArg (· + Nat.succ s) (succ_mul' s s).symm    -- N10
      _ = Nat.succ s * Nat.succ s := rfl⟩                                                   -- 定义（N8）

-- O10 的另一种写法：先由 N3、N2 把 1 ≤ f 换成 f = succ d，再展开乘法。
-- 原文路线（对 f 本身分情形，0 支由 N7 排除）同样成立，见 40_nat.mini 的 O10a、O10b
theorem O10a {f l : Nat} : le 1 f → le l (f * l)
  | ⟨d, h⟩ =>
    have hf : Nat.succ d = f := (one_add' d).symm.trans h
    ⟨d * l, by
      cases hf                                            -- f 是变量：f := succ d
      exact (add_comm' l (d * l)).trans (succ_mul' d l).symm⟩   -- l + d*l = d*l + l = succ d * l
theorem O10b {q j : Nat} : le 1 j → le q (q * j)
  | ⟨d, h⟩ =>
    have hj : Nat.succ d = j := (one_add' d).symm.trans h
    ⟨q * d, by cases hj; exact add_comm' q (q * d)⟩       -- q * succ d ≡ q * d + q

-- B1 的最后一条：对 j 分情形（与原文相同），写出 0 支；不要对 1 + d = j 作 cases（否则得 isZero (1 + d)，卡住）
theorem isZero_of_one_le {j : Nat} : le 1 j → isZero j = false
  | ⟨d, h⟩ => by
    cases j with
    | zero => exact False.elim (succ_ne_zero d ((one_add' d).symm.trans h))
    | succ _ => rfl
```

逐行核对〔推导〕：
- `trich` 的 `succ` 支：`succ_add' (succ a) d : succ (succ a) + d = succ (succ a + d)`，接 `congrArg succ h : succ (succ a + d) = succ b`，类型就是 `le (succ (succ a)) (succ b)` 的见证方程。第三支对称。
- `leb_iff` 的 `(succ a, 0)` 支：`(succ_add' a d).symm.trans h : succ (a + d) = 0`。`(succ a, succ b)` 支两个方向都只用 N3 与 `succ_inj`。
- `O9` 的八步：第一步 N3，第二、三、五步 N5（正、反、反），第四步沿 `h` 改写，第六、八步是加法与乘法的定义等式，第七步 N10。等式由第 6 节程序对 $s\le1000$ 核对〔精确〕。
- `O10a` 用 `cases hf` 前，`hf` 的两端分别是 `succ d` 与变量 `f`。

## 4. 反例尝试记录

M2 的证明是“每条公理和规则的译式在 L0 中可证”。所以反例只能来自某条公理实例的译式不成立，或某条规则不保持可证性。下面 14 条是按预先列出的方向构造的。

| # | 尝试 | 结果 |
| --- | --- | --- |
| 1 | **层号变量。** $\forall^{\mathrm n}k\,\exists X\,\mathrm{Lv}_0(X,Sk)$ 与 $\forall^{\mathrm n}k\,\exists X\,\mathrm{Lv}_1(X,k)$（$k=0$ 用 $\iota(0,0)$，$Sk$ 用 (T5$_1$)） | 模型给出 `compN`、`compM` 与 `iotaD zeroD zeroD`，译式可证 |
| 2 | **自由层号进入概括**，取 $\varphi(x):\equiv\mathrm{Lv}_0(x,k)\wedge\neg\,x=k$ | `T5_0` 里 `F a k` 直接带 `k`，`hst`、`hrep` 是引理 A、B 的实例，译式可证 |
| 3 | **跨塔比较** $\mathrm{Lv}_0(x,k)\wedge\mathrm{Lv}_1(y,k')\to\neg\,x=y$ | `eqv` 先比指标，译式可证 |
| 4 | **跨塔属于** $\mathrm{Lv}_0(X,Sk)\wedge\mathrm{Lv}_1(x,k')\to\neg\,x\in X$ | `memTy` 要求元素指标 `(false, l)`，可证 |
| 5 | **ι 的垃圾值一**：$\iota(k,x)$，其中 $\neg\mathrm{Lv}_0(x,k)$ | 公理不约束；模型取 $\iota(j,x)$（$j$ 是 $x$ 自己的层）。$\mathcal T$ 推不出它与 $\iota(j,x)$ 不等：(T4c) 要两边都有 $\mathrm{Lv}_0$，而 (T1b) 使 $k=j$。无反例 |
| 6 | **ι 的垃圾值二**：$x$ 在第二座塔时 $\iota(k,x)$ | 模型取 `zeroD`，即数 0。$\mathcal T$ 对它的层与值都推不出任何事；(T1a) 只要求它在某层，模型满足。无反例 |
| 7 | **(E2) 对含 ι 的公式**，分别替换 ι 的第一、第二参数 | 前者在模型中两边定义相等，后者由 `iotaD_cong` 得到。引理 B 覆盖 |
| 8 | **极限层的外延**：$\mathrm{Lv}_1(y,0)\wedge\mathrm{Lv}_1(y',0)\wedge\forall z\,(z\in y\leftrightarrow z\in y')\to y=y'$ | $\mathcal T$ 不证它：(T6) 只在后继层。由 (T4a)(T4c) 与 (T2b)，$\mathcal T$ 反而证明它的否定（$\iota(0,0)\ne\iota(0,1)$）。模型中 `eqv` 区分这两者，一致 |
| 9 | **不同层的空集**：层 1 与层 2 的空集 | $\mathcal T$ 由 (T1b) 证明二者不等，模型指标不同，一致 |
| 10 | **$S$ 在非自然数上的单射性** | $\mathcal T$ 只对自然数有 (T2b)；模型中 $S$ 把一切非自然数送到 1，$\mathcal T$ 推不出反面。C4 已处理 |
| 11 | **含集合参数的归纳**：(T7) 取 $\varphi(n):\equiv\pi(n,G n)\in X$ | `T7` 对任意 `P : D → Prop` 成立，最后一步沿 `nat_norm` 作 Lean 等式改写，不需要 `Rep` |
| 12 | **非直谓概括中自指层的量词**：$\varphi(x):\equiv\forall Y\,(\mathrm{Lv}_0(Y,Sk)\to x\in Y\to x\in Y)$ | `Prop` 非直谓，`F` 良类型；修正 C2 保证 $X$ 不自由出现 |
| 13 | **稳定性**：$\neg\neg(t\in u)\to t\in u$，其中 $u$ 是项 $\iota(\cdot,\cdot)$ 或 $S(\cdot)$ | 容器指标是 `(true,0)` 或 `(false,0)`，`mem` 定义等于 `False`；`mem_stab` 的 `zero` 支覆盖 |
| 14 | **自由变元的指派**：推导中出现、末行不出现的变元 | 定理 S 用 `zeroD`；(Q1)(Q2) 中 $x$ 不自由出现时换成 `zeroD` |

**随机搜索**〔程序核对〕。`instances.py` 随机生成公式，变元只取 $x,y,z,u$ 四个，好让约束变元经常遮蔽外层变元；项里大量出现 $\iota$，层数混杂。它按原文第 4 节的表机械翻译，按第 5、6、7 节的表机械生成证明项，再交给检查器。两个种子共 1300 组，最大的公式有 54 个节点。每组都检查下列各条，没有一条失败：
- 引理 A、引理 B、引理 D；
- (A1)–(A10)，以及可代入时的 (Q1)、(Q2)、(E2)。代换后的公式由另一段程序在语法上算出，所以同时检查了引理 C；
- (G∀)、(G∃)，分 $x\in V$ 与 $x\notin V$ 两种；
- (T5$_0$)、(T5$_1$)、(T7) 对这个随机公式的实例。

反面也试了。变元被约束的 (Q1)、允许 $X$ 自由出现的 (T5)、不限于自然数的 (T7)、不带 $\mathrm{Nat}$ 的 $S$ 单射，照样写证明项都被拒。后三条的译式还可以反驳，反驳的闭项在 `51_literal.mini`，这也证实了原文 C2、C5 两处“必要修正”和 C4 的说法。

结论：找不到反例〔推导〕〔程序核对〕。这些尝试覆盖了预先列出的五个方向：层号变量、跨塔比较、ι 的垃圾值、极限层外延、(E2) 对含 ι 的公式。随机搜索不是证明；全称结论仍由第 1、2 节的逐条论证给出。

## 5. 与 M1 的接口：$\mathcal T\vdash\Phi\leftrightarrow\Phi_{\mathrm{ar}}$

### 5.1 $\Phi_{\mathrm{ar}}$ 的写法

缩写（都在 $\mathcal T$ 中，量词都是 $\forall^{\mathrm n},\exists^{\mathrm n}$）：
- $x<y:\equiv Sx\le y$；
- 模数 $\mu(d,i):\equiv S(Si\cdot d)$，即 $1+(i+1)d$；
- $\mathrm{Bt}(c,d,i,w):\equiv w<\mu(d,i)\wedge\exists^{\mathrm n}q\,(q\cdot\mu(d,i)+w=c)$，读作“$\beta(c,d,i)=w$”，$\beta(c,d,i)=c\bmod(1+(i+1)d)$。

对初值 $g_0$ 与步骤关系 $\mathrm{St}(u,w,w')$（算术公式，可以带参数和内层的 $\mathrm{Gr}^{\mathrm{ar}}$）：
$$\mathrm{Gr}^{\mathrm{ar}}(k,y):\equiv\exists^{\mathrm n}c\,\exists^{\mathrm n}d\,\Big(\mathrm{Bt}(c,d,0,g_0)\wedge\mathrm{Bt}(c,d,k,y)\wedge\forall^{\mathrm n}u\,\big(u<k\to\forall^{\mathrm n}w\,\forall^{\mathrm n}w'\,(\mathrm{Bt}(c,d,u,w)\to\mathrm{Bt}(c,d,Su,w')\to\mathrm{St}(u,w,w'))\big)\Big).$$

五个实例的步骤关系，与 §9.1 的 $\mathrm{Step}(X)$ 一一对应：

| 名称 | $g_0$ | $\mathrm{St}(u,w,w')$ |
| --- | --- | --- |
| $\mathrm{pw}(a)$ | $1$ | $w'=w\cdot a$ |
| $\mathrm{fact}$ | $1$ | $w'=w\cdot Su$ |
| $A(e)$ | $1$ | $\exists^{\mathrm n}z\,(\mathrm{Gr}^{\mathrm{ar}}_{\mathrm{pw}}(e,Su,z)\wedge w'=Su\cdot w+z)$ |
| $\mathrm{isq}$ | $0$ | $(Sw\cdot Sw\le Su\to w'=Sw)\wedge(\neg\,Sw\cdot Sw\le Su\to w'=w)$ |
| $\mathrm{bl}$ | $0$ | $\exists^{\mathrm n}z\,\big(\mathrm{Gr}^{\mathrm{ar}}_{\mathrm{pw}}(2,w,z)\wedge(z\le Su\to w'=Sw)\wedge(\neg\,z\le Su\to w'=w)\big)$ |

$R_{\mathrm{ar}}(m)$ 与 $\Phi_{\mathrm{ar}}$：把 §9.1 的 $R(m)$、$\Phi$ 里的五个 $\mathrm{Gr}$ 换成 $\mathrm{Gr}^{\mathrm{ar}}$，其余（$\le$、$\mathrm{CM}$、$\hat e$）不变。$\Phi_{\mathrm{ar}}$ 只用 $0,S,+,\cdot,=$ 与 $\mathrm{Nat}$ 上的量词，是相对化到 $\mathrm{Nat}$ 的算术句。

### 5.2 证明骨架

**(I1) $\mathrm{PA}^{\mathrm{Nat}}\subseteq\mathcal T$**〔推导〕。若 $\mathrm{PA}\vdash\sigma$，则 $\mathcal T\vdash\sigma^{\mathrm{Nat}}$，$\sigma^{\mathrm{Nat}}$ 是量词相对化到 $\mathrm{Nat}$ 的版本。理由如下。
- Q 的公理相对化后就是 (T2b)(T2c)。
- “非零数是后继”由 (T7) 推出。
- PA 的归纳模式相对化后是 (T7) 的实例。
- 逻辑公理与规则的相对化要两件事：$\mathrm{Nat}(0)$，以及 $\mathrm{Nat}$ 对 $S,+,\cdot$ 封闭，都由 (T2a) 给出。这是对 PA 推导的标准归纳。

**(I2) PA 中的算术引理**：
- (P1) 配对单射，同 §9.3；
- (D1) 带余除法存在：$m\ge1\to\exists q\,r\,(c=q\cdot m+r\wedge r<m)$，对 $c$ 归纳；
- (D2) 带余除法唯一，由三分得到；
- (B0) $\mathrm{Bt}(g_0,g_0,0,g_0)$：模数 $\mu(g_0,0)=Sg_0>g_0$，商取 $0$；
- (SE) β 延长引理（第 5.5 节）：
$$\forall c\,d\,k\,w\,\exists c'\,d'\,\Big(\forall i\le k\,\forall v\,\big(\mathrm{Bt}(c,d,i,v)\to\mathrm{Bt}(c',d',i,v)\big)\wedge\mathrm{Bt}(c',d',Sk,w)\Big).$$

**(I3) 对每个实例**（先 pw，再 fact、isq，然后 A、bl），在 $\mathcal T$ 中证明
$$\forall^{\mathrm n}k\,\forall^{\mathrm n}y\,\big(\mathrm{Gr}(k,y)\leftrightarrow\mathrm{Gr}^{\mathrm{ar}}(k,y)\big)$$
（参数 $a$、$e$ 也全称量化）〔推导〕。

- **($\to$) 用概括。** 由 (T5$_0$) 取 $k:=0$、$\varphi(x):\equiv\exists^{\mathrm n}u\,\exists^{\mathrm n}v\,(x=\pi(u,v)\wedge\mathrm{Gr}^{\mathrm{ar}}(u,v))$，得层 1 的集合 $X_{\mathrm{ar}}$。$\varphi$ 是算术公式，$X_{\mathrm{ar}}$ 不在其中出现。检查 $\mathrm{Gr}(k,y)$ 的三个前提：
  1. $\mathrm{Set}_1(X_{\mathrm{ar}})$ 由概括本身给出。
  2. $\pi(0,g_0)\in X_{\mathrm{ar}}$：由 (T2a) 得 $\mathrm{Nat}(\pi(0,g_0))$，由 (B0) 得 $\mathrm{Gr}^{\mathrm{ar}}(0,g_0)$。
  3. $\mathrm{Step}(X_{\mathrm{ar}})$：设 $\pi(u,v)\in X_{\mathrm{ar}}$。由 (P1) 得 $\mathrm{Gr}^{\mathrm{ar}}(u,v)$，取其码 $(c,d)$。由 (SE) 延长出码 $(c',d')$，在 $Su$ 处取新值 $w'$。$w'$ 按步骤取：pw 取 $v\cdot a$，fact 取 $v\cdot Su$；isq 按条件分两支（$\mathcal T$ 是经典的）；A 和 bl 用 $\mathrm{Step}$ 给出的 $z$，并由已证的 pw 等价把 $\mathrm{Gr}_{\mathrm{pw}}(\cdot,\cdot,z)$ 换成 $\mathrm{Gr}^{\mathrm{ar}}_{\mathrm{pw}}$。新码在 $u'<Su$ 处的步骤关系：$u'<u$ 时由旧码的值不变得到，$u'=u$ 时由 $w'$ 的选取得到。所以 $\mathrm{Gr}^{\mathrm{ar}}(Su,w')$，即 $\pi(Su,w')\in X_{\mathrm{ar}}$。

  于是 $\pi(k,y)\in X_{\mathrm{ar}}$，由 (P1) 得 $\mathrm{Gr}^{\mathrm{ar}}(k,y)$。
- **($\leftarrow$) 沿码归纳。** 设码 $(c,d)$ 见证 $\mathrm{Gr}^{\mathrm{ar}}(k,y)$，$X$ 满足 $\mathrm{Set}_1(X)$、$\pi(0,g_0)\in X$、$\mathrm{Step}(X)$。对 $u$ 用 (T7)，归纳公式是
$$\psi(u):\equiv u\le k\to\forall^{\mathrm n}w\,(\mathrm{Bt}(c,d,u,w)\to\pi(u,w)\in X).$$
  它含集合参数 $X$ 和 $\in$；(T7) 对一切公式成立，这里正要用到这一点。
  - 初值：由 (D2)，$w=g_0$。
  - 后继：设 $Su\le k$，则 $u<k$。由 (D1) 取 $w$ 使 $\mathrm{Bt}(c,d,u,w)$；由归纳假设，$\pi(u,w)\in X$。由码的步骤子句得 $\mathrm{St}(u,w,w')$。再由 $\mathrm{Step}(X)$（A、bl 先把 $\mathrm{Gr}^{\mathrm{ar}}_{\mathrm{pw}}$ 换回 $\mathrm{Gr}_{\mathrm{pw}}$）与 (E2)，得 $\pi(Su,w')\in X$。
  - 取 $u=k$：由 $\mathrm{Bt}(c,d,k,y)$ 得 $\pi(k,y)\in X$。

**(I4) 等价替换**〔推导，标准〕。若 $\mathcal T\vdash\forall\bar x\,(A\leftrightarrow B)$，则对任何把 $A$ 作为子公式的 $C$，有 $\mathcal T\vdash C[A]\leftrightarrow C[B]$。证明对 $C$ 归纳。依次用于 $\mathrm{Step}_A$、$\mathrm{Step}_{\mathrm{bl}}$ 内层的 $\mathrm{Gr}_{\mathrm{pw}}$，再用于 $R(m)$ 的五个合取项，得 $\mathcal T\vdash\Phi\leftrightarrow\Phi_{\mathrm{ar}}$。

**用法。** 等价在 $\mathcal T$ 中证明，不用选择，所以 M1 两侧都能用：
1. 由 $\mathcal T+\mathrm{AC}\vdash\Phi$ 得 $\mathcal T+\mathrm{AC}\vdash\Phi_{\mathrm{ar}}$；
2. M1 给出 $\mathcal T\vdash\Phi_{\mathrm{ar}}$；
3. 再得 $\mathcal T\vdash\Phi$；
4. M2 给出 L0 闭项。

### 5.3 每个图像公式“是全函数的图像”在 $\mathcal T$ 中怎么证

**算术图像 $\mathrm{Gr}^{\mathrm{ar}}$**〔推导；(SE) 只到概要〕：
- **全**：对 $k$ 用 (T7)，归纳公式是算术的 $\exists^{\mathrm n}y\,\mathrm{Gr}^{\mathrm{ar}}(k,y)$。初值由 (B0) 给出，后继由 (SE) 给出，构造同 (I3) 的 ($\to$)。
- **函数**：给定 $\mathrm{Gr}^{\mathrm{ar}}(k,y)$ 与 $\mathrm{Gr}^{\mathrm{ar}}(k,y')$ 的两个码，对 $u$ 用 (T7)，归纳公式是“$u\le k$ 时两个码在 $u$ 处的值相同”。
  - 初值两边都是 $g_0$，由 (D2)。
  - 后继要 $\mathrm{St}$ 对 $w'$ 是函数式的：pw、fact 直接成立；isq 两支的条件相同；A、bl 要先有内层 $\mathrm{Gr}^{\mathrm{ar}}_{\mathrm{pw}}$ 的函数性。
  - 不需要中国剩余定理。

**非直谓图像 $\mathrm{Gr}$**〔推导〕：
- **全**：对 $k$ 直接用 (T7)，归纳公式是 $\exists^{\mathrm n}y\,\mathrm{Gr}(k,y)$，它含对层 1 对象的全称量词。初值：$\mathrm{Gr}(0,g_0)$ 正是定义的第二个前提。后继：任给满足前提的 $X$，若 $\pi(k,y)\in X$，由 $\mathrm{Step}(X)$ 得 $\pi(Sk,H)\in X$；isq、bl 分支按条件分情形，A、bl 的 $z$ 由 pw 的全性取得。**这一步不用概括。**
- **函数**：要非直谓概括（(T5$_0$) 取 $k=0$，$\varphi$ 含 $\mathrm{Gr}$）。记
$$U(u,v):\equiv\mathrm{Gr}(u,v)\wedge\forall^{\mathrm n}v'\,(\mathrm{Gr}(u,v')\to v'=v),$$
  取 $X_U:=\{\pi(u,v):U(u,v)\}$。
  1. **初值** $U(0,g_0)$。设 $\mathrm{Gr}(0,v')$。取 $X':=\{\pi(u,v):u=0\to v=g_0\}$（算术概括）。$X'$ 含初值；它对步骤封闭，因为步骤产生的配对第一坐标是 $Su\ne0$。于是 $\pi(0,v')\in X'$，由 (P1) 得 $v'=g_0$。
  2. **步骤** $U(u,v)\to U(Su,H(u,v))$。全性部分同上。唯一性：设 $\mathrm{Gr}(Su,v')$，取
$$Z:=\{\pi(a,b):\mathrm{Gr}(a,b)\wedge(a=Su\to b=H(u,v))\}.$$
     $Z$ 含初值。它对步骤封闭：若 $Sa=Su$，由 (T2b) 得 $a=u$，由 $U(u,v)$ 得 $b=v$，所以新值是 $H(u,v)$。于是 $\pi(Su,v')\in Z$，得 $v'=H(u,v)$。
  3. **结论**：由 $\mathrm{Gr}(k,y)$ 代入 $X_U$，得 $U(k,y)$，即函数性。

  另一条路线：由 (I3) 与 $\mathrm{Gr}^{\mathrm{ar}}$ 的函数性直接得到。原文 §10 第 6 条说“用层 1 的非直谓概括”，指的是这条函数性；全性和 (I3) 都不需要非直谓概括。

### 5.4 用到 $\mathcal T$ 的哪些公理

| 公理 | 用在哪里 |
| --- | --- |
| (T2a) | $\mathrm{Nat}$ 非空且对 $S,+,\cdot$ 封闭：(I1)，以及概括时 $\mathrm{Nat}(\pi(u,v))$ |
| (T2b)(T2c) | Q 的公理：(I1)、(P1)、(D1)(D2)、5.3 的 $Sa=Su\to a=u$ |
| (T7) | PA 的全部归纳（(I1)(I2)），以及 (I3) 的 ($\leftarrow$)：含集合参数 $X$ 与 $\in$ 的归纳。没有 C5 的修正（相对化到 $\mathrm{Nat}$），(T7) 本身就不一致 |
| (T5$_0$)，$k=0$ | (I3) 的 ($\to$) 只要算术概括；5.3 的函数性要非直谓概括 |
| (E1)(E2) | 等词替换，(I4) |
| (T0)(T1)(T3)(T4)(T5$_1$)(T6) | 不用 |
| AC | 不用 |

### 5.5 (SE) 在 PA 中的证明骨架〔推导，概要〕

给定 $c,d,k,w$。旧值 $a_i:=\beta(c,d,i)$（$i\le k$）都 $\le c$，因为余数不超过被除数；新值记 $a_{Sk}:=w$。

1. **(CM) 公倍数。** $\forall n\,\exists D_0\ge1\,\forall j\,(1\le j\le n\to j\mid D_0)$，对 $n$ 归纳，$D_0(n+1):=D_0(n)\cdot(n+1)$。取 $n:=Sk$，令 $D:=D_0\cdot S(c+w)$。于是 $1,\dots,k+1$ 都整除 $D$，且每个 $a_i\le c+w<D<\mu(D,i)$。
2. **(Cop) 模数两两互素。** 设 $i<j\le Sk$，$z\mid\mu(D,i)$，$z\mid\mu(D,j)$。则 $z\mid(j-i)D$。$z$ 与 $D$ 互素：它们的公因子整除 $\mu(D,i)-(i+1)D=1$。由 (Eu) 得 $z\mid j-i$。又 $1\le j-i\le k+1$，所以 $j-i\mid D$，得 $z\mid D$，于是 $z\mid1$。
3. **(Bez)** 若 $P,m$ 互素且 $m\ge1$，则存在 $x$ 使 $x\cdot P=u\cdot m+1$。用最小数原理取集合 $\{g\ge1:\exists x\,u\,(xP=um+g)\}$ 的最小元，由带余除法证明它整除 $P$ 与 $m$，从而等于 1。
   **(Eu)** 若 $z,x$ 互素且 $z\mid xy$，则 $z\mid y$，由 (Bez) 得到。两条都是 PA 的标准引理〔只凭记忆：教科书事实，未查原文〕。
4. **(CRT 步)** 若 $P,m$ 互素且 $r<m$，则 $\exists t\,(\mathrm{rem}(c_0+tP,m)=r)$。取 (Bez) 的 $x$，令 $t:=x\cdot(r+m-\mathrm{rem}(c_0,m))$，在自然数中不出现负数。
5. **(Enc) 逐个编码。** 对 $j\le Sk+1$ 用 (T7)，归纳公式是
$$\exists c_j\,\exists P_j\ge1\,\big(\forall i<j\,(\mu(D,i)\mid P_j\wedge\mathrm{Bt}(c_j,D,i,a_i))\wedge\forall l\,(j\le l\le Sk\to P_j,\mu(D,l)\text{ 互素})\big).$$
   - 初值取 $c_0:=0$，$P_0:=1$。
   - 后继取 $c_{j+1}:=c_j+tP_j$（由 CRT 步）与 $P_{j+1}:=P_j\cdot\mu(D,j)$。前面的余数不变，因为 $\mu(D,i)\mid P_j$。互素性由 (Cop) 与 (Eu) 保持。

   “$a_i$”在公式中写成 $(i\le k\wedge\mathrm{Bt}(c,d,i,a))\vee(i=Sk\wedge a=w)$。
6. 取 $c':=c_{Sk+1}$，$d':=D$。

第 6 节的程序按这一构造（$D=(k+1)!\cdot(\max+1)$、逐个 CRT）核对了：长度 1–4、值 0–4 的全部 780 个序列都能编码；300 次随机延长都成功；五个图像在 $k\le7$ 时的码都满足步骤关系〔精确〕。这只核对构造，不是 PA 中的证明。

### 5.6 接口证明做到哪一步

- **完整**〔推导〕：(I1)、(I3) 两个方向、(I4)、5.3 的全部、(B0)、(Cop) 与 (Enc) 的结构。
- **只到概要**〔推导，概要〕：(D1)(D2)(Bez)(Eu) 在 PA 中的逐步证明，以及 (CRT 步) 的余数计算细节。它们是标准算术，没有写成希尔伯特演算中的推导。
- **没做**：把 (I1) 的“PA 推导相对化”写成对推导的形式归纳；它是标准的。

所以第 5.2 节这条路线的完整证明停在 (SE) 的 PA 子引理上。下一节的路线绕开了它。

### 5.7 更短的路线：把 M2 直接用于 $\Phi_{\mathrm{ar}}$

若 M1 只对算术句陈述，可以不证 $\Phi\leftrightarrow\Phi_{\mathrm{ar}}$，直接要求 $\mathcal T\vdash\Phi_{\mathrm{ar}}$，再把 M2 用于 $\Phi_{\mathrm{ar}}$。原文第 2–8 节不依赖 $\Phi$ 的形状，要改的只有第 9 节的可表示性，而且只要正方向。

**命题**〔推导，程序核对〕。L0 中有类型为 $\Phi_{\mathrm{ar}}^*\to$ `∀ m, Rψ m = true` 的闭项。于是由定理 S：若 $\mathcal T\vdash\Phi_{\mathrm{ar}}$，则 L0 中有类型为 `∀ m, Rψ m = true` 的闭项。

证明全文在 `60_arith.mini`（33 条声明），步骤如下。
1. **带余除法。** 存在：对被除数归纳，用 O4 分“余数加一后仍小于除数”与“恰好进位”两支。唯一：对两个商用 O7 三分；若 $q+1\le q'$，则 $qM+r<qM+M\le q'M\le q'M+r'$，与 $qM+r=q'M+r'$ 矛盾；商相等时用 N6。
2. **β 关系。** 记 `BtN c d i w` 为 $w<\mu(d,i)\wedge\exists q\,(q\mu(d,i)+w=c)$。$\mathrm{Bt}^*$ 推出 `¬¬BtN`；反过来 `BtN` 推出 $\mathrm{Bt}^*$。由第 1 步，每个 $(c,d,i)$ 恰有一个这样的 $w$。
3. **沿码归纳。** 要证的 `toNat y = G k` 可判定，所以可以打开 $\mathrm{Gr}^{\mathrm{ar}}$ 的两个 $\neg\forall\neg$，取得码 $(c,d)$。对 $u$ 归纳证明：$u\le k$ 且 `BtN c d u w` 时 $w=G(u)$。初值由唯一性。后继：由存在性取 $u$ 处的值 $w$，归纳假设给出 $w=G(u)$，步骤关系给出 $w'=H(u,w)=G(u+1)$。
4. **五个实例。** 步骤关系的译式推出 $w'=H(u,w)$：pw、fact 由 `toNat_cong`；$A$、bl 先用已证的 pw 实例取出 $z$；isq、bl 按布尔条件分两支。
5. **末步** 与原文第 9.7、8 节相同。

它不需要中国剩余定理，因为 L0 一侧从不需要构造码。$\Phi_{\mathrm{ar}}$ 的译式由程序从语法生成，与手写的 `PhiArStar` 定义相等。

**$\Phi_{\mathrm{ar}}$ 有没有写成假话。** 上面的命题只管 $\Phi_{\mathrm{ar}}$ 推出目标。若抄错一处使 $\Phi_{\mathrm{ar}}$ 为假，$\mathcal T\vdash\Phi_{\mathrm{ar}}$ 就不可能成立。所以又用 `sem_check.py` 在标准模型里直接对它的语法树求值，图像公式的见证用第 5.5 节的编码造出。$m=1,\dots,8$ 时 $R_{\mathrm{ar}}(m)$ 都为真；把 $i,b,f,r$ 中任一个加 1，都变为假〔精确〕。一般的 $m$ 由第 5.2 节的 $\mathcal T\vdash\Phi\leftrightarrow\Phi_{\mathrm{ar}}$ 保证，它的 (SE) 只到概要。

两条路线的差别在于困难放在哪里：
- 这条路线把 (SE) 留给“$\mathcal T+\mathrm{AC}\vdash\Phi_{\mathrm{ar}}$”的形式化，那里本来就在做经典数学。
- 第 5.2 节的路线把 (SE) 放在 $\mathcal T$ 中，换来 $\Phi$ 与 $\Phi_{\mathrm{ar}}$ 可以互换。

**对 M1 的含义。** M1 只要对算术句成立就够了：由 $\mathcal T+\mathrm{AC}\vdash\Phi_{\mathrm{ar}}$ 得 $\mathcal T\vdash\Phi_{\mathrm{ar}}$，再由上面的命题得到 L0 闭项。

## 6. 有限核对〔精确〕

程序：[`check_arith.py`](rh-sentence-zero-axiom-interpretation-check/check_arith.py)。只用标准库，用 `python3 -I check_arith.py 1000` 运行，0.7 秒。输出：

```
pairing injective on 0..1000 and P1 inequalities: ok
O9 identity on s <= 1000: ok
O8 expansion on a,d <= 1000: ok
beta encode: all 780 sequences of length 1..4 with values 0..4 decode correctly; 300 random extensions ok
graphs via beta codes, k <= 7: ok
```

逐项说明：
- 配对 $\pi(a,b)=(a+b)^2+a$ 在 $0\le a,b\le1000$ 上单射。P1 证明用的三条不等式在同一范围成立：$s<s'$ 时 $(s+1)^2\le s'^2$；$a\le s$ 时 $s^2+a+1\le(s+1)^2$。
- O9：$a+d=s$ 时 $\mathrm{succ}(s^2+a)+(d+s)=(s+1)^2$，$s\le1000$。
- O8 的余量公式：$(a+d)^2=a^2+(da+(ad+d^2))$，$a,d\le1000$。
- β 编码按第 5.5 节的构造实现（公倍数、两两互素的模数、逐个 CRT），覆盖全部 780 个短序列与 300 次随机延长。
- 五个图像（$\mathrm{pw}$ 取底 2、3，$\mathrm{fact}$，$\mathrm{rhsA}$ 取 $e=2$，$\mathrm{isq}$，$\mathrm{bl}$）在 $k\le7$ 时：码满足 $\mathrm{Gr}^{\mathrm{ar}}$ 的三个合取项；把末值加 1 后，步骤关系必在某处失败。

这些只核对有限事实，不替代证明。

## 7. 小检查器核对〔程序核对〕

目录：[`rh-sentence-zero-axiom-interpretation-check/`](rh-sentence-zero-axiom-interpretation-check/)。只用 Python 标准库。在该目录运行 `sh run_all.sh` 重跑全部，输出分七段，每段都以 `exit 0` 结束。

### 7.1 它检查的是哪个理论

- 项：Π、λ、`let`、非直谓的 `Prop`、`Type` 及以上两级。宇宙不累积。
- 归纳类型与递归子：
  - `False`、`True`、`And`、`Or`、`Exists` 只能消去到 `Prop`，其中 `And`、`Exists` 只给非依赖版本。这比 Lean 弱。
  - `Eq` 给到 `Prop` 与 `Type` 的依赖消去（J）。
  - `Σ` 到 `Prop` 与 `Type`；`Nat`、`Bool`、`Prod` 到 `Prop`、`Type`、`Type 1`。
- 定义等式只有 β、δ（定理不展开）、ι。**没有** η、结构体 η、定义的证明无关性、K 式归约、字面量。
- 没有公理。原始常量只有上述归纳类型的构造子与递归子，`grep '^prim' *.mini` 可以列全。

上面每条规则 Lean 4 的类型论都有〔只凭记忆〕，所以这里接受的项应当能逐字译成 Lean 项。这一步没有做。

每条声明先由前端补全隐含参数，再由 `kernel.py` 从头检查一遍。后一遍没有元变量，也没有合一。

### 7.2 核对了什么

| 文件 | 内容 | 声明 |
| --- | --- | --- |
| `00_prelude.mini` | 归纳类型、联结词、J 的几种用法、ι 规则自检 | 45 个构造子与递归子，35 条定义与引理 |
| `10_model.mini` | 原文第 2.1 节的全部定义；DF1–DF10 逐条用 `refl`，$k,l,j,n,m$ 都是自由变量 | 36 个定义，32 条等式 |
| `20_lemmas.mini` | L1–L9。L3 走 Hedberg 路线；L6 的两座塔都写出，补上了原文的 `exact ...` | 80 |
| `30_axioms.mini` | §5.1 组合子，(T0)–(T7) | 54 |
| `40_nat.mini` | §9.1 的函数，§9.3 的 N1–N12、O1–O10、P1、B1、S1–S6 | 74 |
| `50_repr.mini` | §9.4–9.7，§8 的 `final`，以及反方向 `final_conv` | 35 |
| `51_literal.mini` | (T5)(T7) 与 $S$ 单射按字面读法的反驳（原文 C2、C5、C4） | 4 |
| `60_arith.mini` | 本文第 5.7 节 | 33 |
| `42_eval.mini` | §9.1 各函数在小输入上的取值，右边的数由 Python 按数学定义算出 | 252 条等式，3 条应被拒 |
| `21_negative.mini`、`41_negative.mini` | 应当被拒的陈述，如 `False`、`funext`、`propext`、`h = rfl`、`1 + d = succ d` 用 `refl` | 22 条，全部被拒 |
| `instances.py` | 由公式语法机械生成译式：(T0)–(T4)、(T6)、(E1)、$\Phi$、$\Phi_{\mathrm{ar}}$，以及 1300 组随机公式 | 见第 4 节 |
| `mutate.py` | 故意改坏定义或证明，看会不会被发现 | 13 个，全部被发现 |
| `nf_check.py` | 用另一套规范形算法裁决定义等式 | 1000 个实例，两种算法全部一致 |
| `sem_check.py` | 在标准模型里对 $\Phi_{\mathrm{ar}}$ 的语法树求值 | $m\le8$ |

`cases h` 一律写成带显式动机的 J；`match` 写成递归子。所以这里核对的是原文的数学内容和它声称的定义等式，不是 Lean 策略能否接受原文的写法。

### 7.3 由此多知道的几件事

1. **整条链不需要定义的证明无关性。** 原文把它列为 L3 的第一条路线，另给了 Hedberg 路线。这里全程只用后者，L1 到 `final` 都通过，也不用 K 式归约和 η。
2. **$\Phi$ 的译式没有抄错。** 从原文第 9.1 节的公式逐层翻译得到的 $\Phi^*$，与原文手写的 `ΦStar` 定义相等，两个方向都查过。原文第 9.6 节“由 DF6 化简成下面的样子”因此也得到核对。
3. **末步是等价。** `final : Φ* → ∀ m, Rψ m = true` 与反方向 `final_conv` 都有闭项。所以在 L0 中，$\Phi^*$ 与目标命题等价。
4. **`trTy_mk` 的原写法可行。** 把 `congrArg` 当作可展开的定义时，`cases h; rfl` 通过；当作不可展开的定理时被拒。所以它在 Lean 里能否通过，取决于内核是否展开定理或作 K 式归约。

### 7.4 凭什么信它，能信到什么程度

- **会拒绝错的。** 22 条反面陈述全部被拒。另做 13 个变异：分别去掉 `S` 的三个子句、放宽 `E`、改坏 $\iota$、`Lv0`、乘法、`isq`，或在证明里少用一条前提。全部被拒，位置都在用到该条件的引理上，例如去掉子句 3 后拒绝于 `mem_left`。
- **定义等式抽查过。** `nf_check.py` 按原文第 2 节的定义另写了一套规范形算法，不调用检查器的归约。随机生成 1000 个代换实例，两种算法的判定逐例一致：912 个两边都说相等，88 个两边都说不等。变元被约束的 275 个实例里有 187 个仍然相等，原因是模型不看那些位置：$\iota$ 不看第一参数，自然数没有元素，$\mathrm{Lv}$ 只看指标。
- **不能代替 Lean。** 检查器和脚本都是我一个人写的，没有第二个人审过。脚本是手工转写。它没有回答 Lean 的前端是否接受原文的策略写法，也没有回答 `#print axioms` 会列出什么。
- 定理 S 是对一切推导的陈述，归纳本身没有机械化；这里只核对了每条规则在随机公式上的实例。

## 8. 没做成的与限制

1. 没有编译任何 Lean 代码，没有运行 `#print axioms`。写作环境里没有 Lean。第 3 节的草图同样未编译。第 7 节的小检查器不是 Lean 内核。
2. 关于 Lean 内核与策略的几条事实只凭记忆，没有核对源码：K 式归约、内核展开定理、结构递归方程的定义等式、`cases` 生成的项、`decreasing_tactic` 可能带入 `propext`、核心库 `Nat.add`／`Nat.mul` 对第二参数递归、字面量 `1` 与 `succ 0` 定义等同。结论不依赖前两条，其余几条都给了替代写法或检查办法。第 7 节的核对不用其中任何一条，但“那里的规则 Lean 都有”这句话本身只凭记忆。
3. 第 5 节 (SE) 的 PA 子引理（带余除法、Bezout、Euclid、CRT 步）只到概要；“PA 推导可相对化进 $\mathcal T$”没有写成形式归纳。第 5.7 节的路线不需要这些。
4. 另一位读者已逐行读过的部分（L3–L6、§5.2–5.6、§6、§7.6–7.8、§8、§9.4–9.7）没有逐行写评语。其中的引理都已写成证明项并通过小检查器，包括原文 L6 的 `exact ...` 占位。§9.2（`Rψ` 与书中谓词的对应）和 §10（元理论）不在这次复核的范围，没有审。
5. 没有读任何文献原文。β 函数引理与 Bezout 是 PA 的教科书事实〔只凭记忆〕。
