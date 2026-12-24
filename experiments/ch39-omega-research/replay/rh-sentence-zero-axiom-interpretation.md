# 规范句子的零公理解释：否定翻译与可表示性的书面证明

本文是手工推导。写作环境没有 Lean，下文所有 Lean 代码都**未编译**，也没有运行 `#print axioms`。独立复核、补写的几处细节，以及用一个只含 β、δ、ι 归约的小类型检查器对各条引理的核对，见同目录的 [`rh-sentence-zero-axiom-interpretation-review.md`](rh-sentence-zero-axiom-interpretation-review.md)；那个检查器不是 Lean 内核。

条件元定理分两步。M1 是选择消去：由 $\mathcal T+\mathrm{AC}\vdash\Phi$ 得 $\mathcal T\vdash\Phi$，本文不证。M2 是本文的定理：由 $\mathcal T\vdash\Phi$ 得零公理 Lean 中的闭项。文中“先前草稿”指写出本文之前对系统 $\mathcal T$ 的一份文字描述，没有归档；第 1 节把 $\mathcal T$ 完整写出，不依赖它。

证据标注：
- 〔推导〕：步骤全部写出，可以逐行核对。
- 〔推导，概要〕：完整路线和每一步用到的引理都写出，例行的细节（例如一条加法交换律的归纳）只给证明骨架。
- 〔未证〕：没有证明。
- 〔推断〕：有理由相信、但没有给出证明的判断；本文没有任何结论依赖它。
- 〔只凭记忆〕：关于 Lean 内核或文献的事实，没有核对原文或源码；证明不依赖它，或者在依赖处另给了不依赖它的路线。

## 0. 结论

**定理 M2（本文证明的精确形式）。** 设 $\mathcal T$ 是第 1 节写出的一阶理论（两座 $\omega$ 塔上的经典理论 $T_{\omega\cdot2}$，不含选择公理；与先前草稿的差别见第 1.4 节的 C1–C8），演算是第 1.2 节的希尔伯特演算。设 $\Phi$ 是第 9.1 节写出的 $\mathcal T$ 句子，`Rψ : Nat → Bool` 是第 9.1 节的 Lean 定义（只用结构递归，不用公理）。若 $\mathcal T\vdash\Phi$，则 L0 中有类型为 `∀ m, Rψ m = true` 的闭项。L0 指不加任何公理的 Lean 4：项里不出现 `propext`、`Quot.sound`、`Classical.choice`，也不出现自定义公理。

主要结论：
1. **没有找到使 M2 失效的错误**〔推导〕。第 2–8 节给出解释、翻译、两条引理与全部公理的译式，第 9 节补上可表示性引理。
2. **先前草稿的公理要改两处，否则系统不一致。** 第一处，概括 (T5) 必须规定 $X$ 不在 $\varphi$ 中自由出现，否则取 $\varphi:\equiv\neg\,x\in X$ 就得到罗素悖论。第二处，归纳 (T7) 的 $\forall n$ 必须限制在自然数上，否则取 $\varphi(n):\equiv\mathrm{Nat}(n)$，结合 (T1)(T5) 得到矛盾。按字面读法，这两条公理的译式在 L0 中可以反驳，M2 的证明正好断在这里（第 1.4 节）。其余修正（C1、C3、C4、C6–C8）是消歧：把“层号变量跑遍自然数”“在自然数上”写成形式公理，固定演算，并修正先前草稿写的 Lean 对应（$\iota(k,x)\mapsto$ `⟨(1,0), ⟨k, x⟩⟩` 对一般的 $x,k$ 不良类型）。
3. **用到的 Lean 构造**：`Nat.rec` 到 `Type` 的大消去、`Prod`／`Bool` 的 `casesOn` 到 `Type`、`Σ`、`→ Prop`、`Eq.rec`（搬运与 `subst`）、`And`、`Or`、`Not`、`Exists`、`∀`、`Nat.rec` 到 `Prop`。没有一处用 `funext`、`propext`、`Quot.sound`、选择或排中律。只对 `Nat`、`Bool`、`Bool × Nat` 用可判定的排中律，并且是手工证明的（引理 L1）。用到的内核规则（不是公理）有：ι 归约、δ 归约、投影归约、`Nat` 字面量、定义的证明无关性。最后一条只用于引理 L3，并有一条不需要它、已完整写出的替代路线（第 3 节 L3）。
4. **可表示性引理（第 9 节）。** $\Phi$ 中的函数图像在层 1 上用“最小闭集”的非直谓定义写出，不用有限序列编码（不需要中国剩余定理或 β 函数）。配对用多项式 $\pi(a,b)=(a+b)^2+a$。$\operatorname{lcm}$ 写成“存在正的公倍数 $l$ 使不等式成立”，与“最小正公倍数”的写法在初等算术中等价，证明只要两行。一个通用模板加五个实例（幂、阶乘、有限和、平方根取整、位长）给出等价 $\Phi$ 的译式 $\leftrightarrow$ `Rψ` 的取值。需要的 `Nat` 引理列成表，各给证明路线〔推导，概要〕。
5. **元理论。** 由 $\mathcal T$ 的证明得到 L0 项的变换是原始递归的，项的大小是证明大小的多项式。M2 可以在 PRA 中证明〔推导，概要〕，EFA 很可能就够〔推断〕。定理只说闭项存在。现在没有人有 $\mathcal T\vdash\Phi$ 的证明，所以它不产生冻结声明。

## 1. 系统 $\mathcal T$

### 1.1 语言

单类一阶语言，带等词 $=$。非逻辑符号：
- 二元关系 $\in$、$\mathrm{Lv}_0$、$\mathrm{Lv}_1$。$\mathrm{Lv}_0(x,k)$ 读作“$x$ 在层 $k$”，$\mathrm{Lv}_1(x,k)$ 读作“$x$ 在层 $\omega+k$”。
- 常元 $0$；一元函数 $S$；二元函数 $+$、$\cdot$、$\iota$。

联结词取 $\bot,\to,\wedge,\vee,\forall,\exists$。$\neg A:\equiv A\to\bot$，$A\leftrightarrow B:\equiv(A\to B)\wedge(B\to A)$。

缩写：
- $\mathrm{Nat}(x):\equiv\mathrm{Lv}_0(x,0)$；
- $\forall^{\mathrm n}x\,A:\equiv\forall x\,(\mathrm{Nat}(x)\to A)$，$\exists^{\mathrm n}x\,A:\equiv\exists x\,(\mathrm{Nat}(x)\wedge A)$；
- $1:\equiv S0$，$2:\equiv SS0$。

### 1.2 逻辑

经典一阶逻辑的希尔伯特演算。公理（所有代入实例）：

- (A1) $A\to(B\to A)$
- (A2) $(A\to(B\to C))\to((A\to B)\to(A\to C))$
- (A3) $A\wedge B\to A$；(A4) $A\wedge B\to B$；(A5) $A\to(B\to A\wedge B)$
- (A6) $A\to A\vee B$；(A7) $B\to A\vee B$；(A8) $(A\to C)\to((B\to C)\to(A\vee B\to C))$
- (A9) $\bot\to A$
- (A10) $\neg\neg A\to A$
- (Q1) $\forall x\,A\to A[t/x]$；(Q2) $A[t/x]\to\exists x\,A$。$t$ 对 $A$ 中的 $x$ 可代入。
- (E1) $x=x$
- (E2) $s=t\to(A[s/x]\to A[t/x])$，$A$ 是**任意**公式，$s,t$ 对 $A$ 中的 $x$ 可代入。

规则：
- (MP) 由 $A$ 与 $A\to B$ 得 $B$；
- (G∀) 由 $B\to A$ 得 $B\to\forall x\,A$，$x$ 不在 $B$ 中自由出现；
- (G∃) 由 $A\to B$ 得 $\exists x\,A\to B$，$x$ 不在 $B$ 中自由出现。

$\mathcal T\vdash\varphi$ 指存在一列公式，每一条是逻辑公理、第 1.3 节非逻辑公理的全称闭包，或由前面的公式经规则得到，最后一条是 $\varphi$。若 $\mathcal T\vdash\Phi$ 是在别的标准演算（自然演绎、相继式）里给出的，先换成本演算。这种转换是原始递归的，属于标准事实〔只凭记忆〕；本文不用它。第 2–8 节的方法对自然演绎同样适用：每条规则的译式由同一组引理给出。

### 1.3 非逻辑公理

下列各条取全称闭包。$i\in\{0,1\}$。

- (T0) $\mathrm{Lv}_i(x,k)\to\mathrm{Nat}(k)$。
- (T1a) $\exists^{\mathrm n}k\,(\mathrm{Lv}_0(x,k)\vee\mathrm{Lv}_1(x,k))$。
- (T1b) $\mathrm{Lv}_i(x,k)\wedge\mathrm{Lv}_i(x,k')\to k=k'$。
- (T1c) $\neg(\mathrm{Lv}_0(x,k)\wedge\mathrm{Lv}_1(x,k'))$。
- (T2a) $\mathrm{Nat}(0)$；$\mathrm{Nat}(n)\to\mathrm{Nat}(Sn)$；$\mathrm{Nat}(n)\wedge\mathrm{Nat}(m)\to\mathrm{Nat}(n+m)\wedge\mathrm{Nat}(n\cdot m)$。
- (T2b) $\mathrm{Nat}(n)\to\neg\,0=Sn$；$\mathrm{Nat}(n)\wedge\mathrm{Nat}(m)\wedge Sn=Sm\to n=m$。
- (T2c) $\mathrm{Nat}(n)\to n+0=n$；$\mathrm{Nat}(n)\wedge\mathrm{Nat}(m)\to n+Sm=S(n+m)$；$\mathrm{Nat}(n)\to n\cdot0=0$；$\mathrm{Nat}(n)\wedge\mathrm{Nat}(m)\to n\cdot Sm=n\cdot m+n$。
- (T3) $x\in X\to\exists^{\mathrm n}k\,\big((\mathrm{Lv}_0(X,Sk)\wedge\mathrm{Lv}_0(x,k))\vee(\mathrm{Lv}_1(X,Sk)\wedge\mathrm{Lv}_1(x,k))\big)$。
- (T4a) $\mathrm{Lv}_0(x,k)\to\mathrm{Lv}_1(\iota(k,x),0)$。
- (T4b) $\mathrm{Lv}_1(y,0)\to\exists^{\mathrm n}k\,\exists x\,(\mathrm{Lv}_0(x,k)\wedge y=\iota(k,x))$。
- (T4c) $\mathrm{Lv}_0(x,k)\wedge\mathrm{Lv}_0(x',k')\wedge\iota(k,x)=\iota(k',x')\to k=k'\wedge x=x'$。
- (T5$_i$) 对每个公式 $\varphi$，其自由变元在 $x,k,\bar p$ 之中，**且 $X$ 不在 $\varphi$ 中自由出现**：
  $$\forall^{\mathrm n}k\,\forall\bar p\,\exists X\,\big(\mathrm{Lv}_i(X,Sk)\wedge\forall x\,(x\in X\leftrightarrow\mathrm{Lv}_i(x,k)\wedge\varphi)\big).$$
  $\varphi$ 可以含任意层的参数、对全部对象的量词（非直谓）、层号量词 $\forall^{\mathrm n},\exists^{\mathrm n}$、自由层号变量 $k$，以及项 $\iota$。
- (T6$_i$) $\mathrm{Lv}_i(X,Sk)\wedge\mathrm{Lv}_i(Y,Sk)\wedge\forall x\,(x\in X\leftrightarrow x\in Y)\to X=Y$。
- (T7) 对每个公式 $\varphi(n,\bar p)$：$\varphi(0)\wedge\forall^{\mathrm n}n\,(\varphi(n)\to\varphi(Sn))\to\forall^{\mathrm n}n\,\varphi(n)$。

函数符号 $S,+,\cdot,\iota$ 是全函数。公理只约束它们在预期定义域上的值（自然数上的 $S,+,\cdot$；$\mathrm{Lv}_0(x,k)$ 时的 $\iota(k,x)$）。其他值不受约束，解释里取一个固定的“垃圾值”。

### 1.4 与先前草稿的差别

| 编号 | 先前草稿 | 问题 | 修正 | 性质 |
| --- | --- | --- | --- | --- |
| C1 | “层号变量跑遍自然数” | 单类语言没有单独的层号变量，这句话需要写成公理和缩写 | 加 (T0)，层号量词一律写成 $\forall^{\mathrm n},\exists^{\mathrm n}$，“$k+1$”是项 $Sk$ | 消歧 |
| C2 | (T5)“对任意公式 $\varphi$” | 若 $X$ 可以在 $\varphi$ 中自由出现，取 $k=0$、$\varphi:\equiv\neg\,x\in X$，得 $0\in X\leftrightarrow\neg\,0\in X$，矛盾 | 规定 $X$ 不在 $\varphi$ 中自由出现 | **必要**（字面读法不一致） |
| C3 | (T2)“在自然数上取自然数值” | 没说定义域外的值 | 函数是全函数，域外值不受约束 | 消歧 |
| C4 | (T2)“$0\ne Sn$、$S$ 单射以及……递归定义式” | 若不限于自然数：“$S$ 单射”对非自然数在本文模型里不成立（$S$ 把一切非自然数映到 $1$）。不限定的版本本身可以一致（另选垃圾值），但不是先前草稿描述的系统 | 全部写成 (T2a–c)，前件带 $\mathrm{Nat}$ | 消歧 |
| C5 | (T7)“$\varphi(0)\wedge\forall n\,(\varphi(n)\to\varphi(Sn))\to\forall n\,\varphi(n)$” | 若 $n$ 跑遍全部对象：取 $\varphi(n):\equiv\mathrm{Nat}(n)$，前件由 (T2a) 成立，得 $\forall n\,\mathrm{Nat}(n)$；但 (T5) 给出层 1 的对象 $X$，由 (T1) 与 $0\ne S0$，$X$ 不是自然数。矛盾 | 写成 $\forall^{\mathrm n}$ | **必要**（字面读法不一致） |
| C6 | Lean 对应“`Σ p, N' p`，`N' (0,k) = N k`，`N' (1,…)`” | 指标若取 $\mathbb N\times\mathbb N$，$i\ge2$ 的指标会产生不在任何层的对象，违反 (T1)，除非 `N'` 在那里取空类型 | 指标取 `Bool × Nat` | 消歧 |
| C7 | “$\iota(k,x)$ 对应 `⟨(1,0), ⟨k, x⟩⟩`” | $x$ 是论域元素 `⟨p, v⟩`，`v : Ty p`，不是 `N k` 的元素；要写 `⟨k, x⟩` 就得沿只作为假设出现的 $p=(0,k)$ 搬运，定义不良类型 | $\iota(k,\langle(\mathrm{false},j),v\rangle):=\langle(\mathrm{true},0),\langle j,v\rangle\rangle$，不看 $k$；其余取垃圾值（第 2 节 `iotaD`） | 修正 Lean 对应 |
| C8 | “逻辑是带等词的经典一阶逻辑” | 演算没有固定，等词替换的范围没有写 | 第 1.2 节的演算；(E2) 对任意公式 | 消歧 |

逐条核对其余内容：
- **(T1)“每个对象恰在一层”。** 写成 (T1a–c)。在模型里，对象的层就是指标 `a.1`（第 7.2 节）。由 (T1)(T0)，自然数恰是层 0 的对象。
- **(T3) 元素关系只在相邻层之间，且两座塔不交叉。** 与模型一致：`mem a b` 要求 `b.1 = (i, l+1)` 且 `a.1 = (i, l)`。自然数（层 0）与极限层对象（层 $\omega$）都没有元素。
- **(T4) 极限层是有限层的不交并。** 层 $\omega$ 的对象是标签 $\iota(k,x)$，它们对 $\in$ 是原子。先前草稿说的是 $N_\omega=\Sigma_k N_k$。两者一致：在 $\Sigma$ 读法下，层 $\omega+1$ 的集合以 $\langle k,x\rangle$ 为元素，$\langle k,x\rangle$ 本身没有经 $\in$ 可见的元素；要看 $x$ 的元素，用 $y\in'\iota(k,x):\Leftrightarrow y\in x$ 定义即可。没有丢内容。
- **(T5) 概括。** 先前草稿写的是“$\varphi$ 任意，可以含层号量词，也可以含自由层号变量”，与修正后的 (T5) 一致（加上 C2 的惯例）。参数 $\bar p$ 可以取任意层的对象，量词跑遍全部对象（包括层 $Sk$ 本身和更高层），这是非直谓概括。模型用 `Prop` 的非直谓性给出见证（第 7.6 节）。
- **(T6) 外延只在同一后继层。** 层 0 与层 $\omega$ 的对象没有元素。若对它们也要求外延，全部自然数会相等。原文限于后继层，正确。不同层的对象由 (T1) 与 (E2) 自动不相等。
- **(T2) 的递归式**在模型里定义地成立（第 7.3 节）。
- **AC** 不属于 M2，本文不处理。

**结论：** 修正后的公理组没有歧义，与先前草稿的文字描述一致（其中“对全部公式的归纳”指归纳模式对一切公式成立，归纳变元仍是层号即自然数，与 C5 的修正一致），与下面的解释相容〔推导〕。

## 2. L0 中的结构

### 2.1 定义（Lean 草图，未编译）

```lean
-- 未编译。只用下列构造：Nat.rec / Prod.rec / Bool.rec 到 Type 的大消去、Σ、→ Prop、Eq.rec。
-- 写成 noncomputable 只为绕开代码生成器对递归子的限制；noncomputable 不引入公理。

abbrev Idx : Type := Bool × Nat        -- (false, k) 是层 k，(true, k) 是层 ω+k

-- 有限层：N 0 = Nat，N (k+1) = N k → Prop。动机 fun _ => Type : Nat → Type 1。
noncomputable def N (k : Nat) : Type :=
  Nat.rec (motive := fun _ => Type) Nat (fun _ X => X → Prop) k

-- 第二座塔：M 0 = Σ j, N j（极限层 ω），M (k+1) = M k → Prop（层 ω+k+1）。
noncomputable def M (k : Nat) : Type :=
  Nat.rec (motive := fun _ => Type) ((j : Nat) × N j) (fun _ X => X → Prop) k

noncomputable def Ty (p : Idx) : Type :=
  Prod.rec (motive := fun _ => Type)
    (fun b k => Bool.rec (motive := fun _ => Type) (N k) (M k) b) p

def D : Type := (p : Idx) × Ty p        -- 单一论域

-- 遗传稳定 S 与遗传外延相等 E，一次给出一对
structure SE (α : Type) where
  S : α → Prop
  E : α → α → Prop

def succSE {α : Type} (p : SE α) : SE (α → Prop) where
  S := fun X => (∀ x, X x → p.S x)                          -- 子句 1：只含经典元素
              ∧ (∀ x, p.S x → ¬¬ X x → X x)                 -- 子句 2：稳定
              ∧ (∀ x y, p.S x → p.S y → p.E x y → X x → X y) -- 子句 3：对 E 封闭
  E := fun X Y => ∀ x, p.S x → (X x ↔ Y x)

-- 搬运：只用 Eq.rec（动机到 Type）
def trN {j j' : Nat} (h : j = j') (x : N j) : N j' := @Eq.rec Nat j (fun i _ => N i) x j' h
def trTy {p q : Idx} (h : p = q) (x : Ty p) : Ty q := @Eq.rec Idx p (fun r _ => Ty r) x q h

noncomputable def seN (k : Nat) : SE (N k) :=
  Nat.rec (motive := fun k => SE (N k)) ⟨fun _ => True, fun x y => x = y⟩ (fun _ p => succSE p) k

noncomputable def seM (k : Nat) : SE (M k) :=
  Nat.rec (motive := fun k => SE (M k))
    ⟨fun a => (seN a.1).S a.2,
     fun a b => ∃ h : a.1 = b.1, (seN b.1).E (trN h a.2) b.2⟩      -- E_ω：先比层号，再搬运后比 E
    (fun _ p => succSE p) k

noncomputable def seTy (p : Idx) : SE (Ty p) :=
  Prod.rec (motive := fun p => SE (Ty p))
    (fun b k => Bool.rec (motive := fun b => SE (Ty (b, k))) (seN k) (seM k) b) p

def SD (a : D) : Prop := (seTy a.1).S a.2                                  -- 论域谓词
def eqv (a b : D) : Prop := ∃ h : a.1 = b.1, (seTy b.1).E (trTy h a.2) b.2 -- 等词的解释

-- 属于：由容器的指标决定；元素的指标作为 ∃ 里的等式证明出现，再搬运
noncomputable def memTy : (q : Idx) → Ty q → D → Prop
  | (false, 0),          _, _ => False
  | (false, Nat.succ l), X, a => ∃ h : a.1 = (false, l), X (trTy h a.2)
  | (true, 0),           _, _ => False
  | (true, Nat.succ l),  X, a => ∃ h : a.1 = (true, l), X (trTy h a.2)
def mem (a b : D) : Prop := memTy b.1 b.2 a                     -- a ∈ b

def toNatTy : (p : Idx) → Ty p → Nat
  | (false, 0),          n => n
  | (false, Nat.succ _), _ => 0
  | (true, _),           _ => 0
def toNat (a : D) : Nat := toNatTy a.1 a.2

def natD (n : Nat) : D := ⟨(false, 0), n⟩
def zeroD : D := natD 0
def succD (a : D) : D := natD (Nat.succ (toNat a))       -- 非自然数一律当 0 处理
def addD (a b : D) : D := natD (toNat a + toNat b)
def mulD (a b : D) : D := natD (toNat a * toNat b)

-- ι：看元素自己的指标，不看 k（修正 C7），不需要沿 k 的等式搬运
def iotaTy : (p : Idx) → Ty p → D
  | (false, j), v => ⟨(true, 0), ⟨j, v⟩⟩
  | (true, _),  _ => zeroD
def iotaD (_k a : D) : D := iotaTy a.1 a.2

def IsNat (k : D) : Prop := k.1 = (false, 0)
def Lv0 (a k : D) : Prop := IsNat k ∧ a.1 = (false, toNat k)
def Lv1 (a k : D) : Prop := IsNat k ∧ a.1 = (true, toNat k)
```

`memTy`、`toNatTy`、`iotaTy` 的 `match` 编译成 `Prod.casesOn`、`Bool.casesOn`、`Nat.casesOn`，动机分别是 `fun q => Ty q → D → Prop`、`fun p => Ty p → Nat`、`fun p => Ty p → D`，都是到 `Type` 的大消去。

### 2.2 下文要用到的定义等式

下列等式都由 δ、β、ι 与投影归约得到，**对变量 $k,l,j$ 也成立**：

| 编号 | 定义等式 |
| --- | --- |
| DF1 | `N 0 ≡ Nat`，`N (Nat.succ k) ≡ (N k → Prop)`；`M 0 ≡ (j : Nat) × N j`，`M (Nat.succ k) ≡ (M k → Prop)` |
| DF2 | `Ty (false, k) ≡ N k`，`Ty (true, k) ≡ M k`；`seTy (false, k) ≡ seN k`，`seTy (true, k) ≡ seM k` |
| DF3 | `seN 0 ≡ ⟨fun _ => True, fun x y => x = y⟩`，`seN (Nat.succ k) ≡ succSE (seN k)`；`seM` 同理 |
| DF4 | `trTy rfl x ≡ x`，`trN rfl x ≡ x`（`Eq.rec` 对构造子 `rfl` 的 ι 归约） |
| DF5 | `toNat (natD n) ≡ n`；`(natD n).1 ≡ (false, 0)`；`SD (natD n) ≡ True` |
| DF6 | `succD a ≡ natD (Nat.succ (toNat a))`，`addD a b ≡ natD (toNat a + toNat b)`，`mulD a b ≡ natD (toNat a * toNat b)`，对**任意** `a b : D` |
| DF7 | `mem a ⟨(false, Nat.succ l), X⟩ ≡ ∃ h : a.1 = (false, l), X (trTy h a.2)`；`(true, …)` 同理；指标第二分量为 0 时 `≡ False` |
| DF8 | `SD ⟨(false, k), v⟩ ≡ (seN k).S v`；`SD ⟨(false, Nat.succ k), X⟩ ≡` 三个子句的合取（`succSE (seN k)` 展开） |
| DF9 | `iotaD k ⟨(false, j), v⟩ ≡ ⟨(true, 0), ⟨j, v⟩⟩` |
| DF10 | Lean 的 `+`、`*`：`n + 0 ≡ n`，`n + Nat.succ m ≡ Nat.succ (n + m)`，`n * 0 ≡ 0`，`n * Nat.succ m ≡ n * m + n` |

DF10 依赖 Lean 4 核心库 `Nat.add`、`Nat.mul` 对第二个参数结构递归这一事实〔只凭记忆〕。为了不依赖它，可以自己用结构递归定义 `add`、`mul`（按 DF10 的四个等式），全文把 `+`、`*` 换成它们；下文每一步照样成立。

### 2.3 每个定义用到的构造

| 定义 | 用到的 L0 构造 | 不用的 |
| --- | --- | --- |
| `N`、`M` | `Nat.rec` 到 `Type`（大消去，动机在 `Type 1`）；`→ Prop`；`M 0` 用 `Σ` | |
| `Ty`、`seTy` | `Prod.rec`、`Bool.rec` 到 `Type` | |
| `D` | `Σ` | |
| `SE`、`succSE` | 结构体；`∧`、`¬`、`∀`、`↔`（`Iff` 是 `Prop` 中的结构体） | |
| `seN`、`seM` | `Nat.rec`，依赖动机 `fun k => SE (N k)` | |
| `trN`、`trTy` | `Eq.rec` 到 `Type`（`Eq` 无字段，允许大消去） | `cast` 之外的任何等式公理 |
| `SD`、`eqv` | `Exists`，被量化的是 `Prop` 中的等式证明 `h` | `Sigma.ext`、`HEq`、`eq_of_heq` |
| `memTy` | `casesOn` 到 `Type` | |
| `toNatTy`、`iotaTy` | `casesOn` | |
| `natD` 等 | `Nat.succ`、`Nat.add`、`Nat.mul` | |
| 第 7.6 节概括见证 | `λ`、`∧`；被概括的命题可以含对 `D` 的量化（`Prop` 非直谓） | |
| 全部引理 | `Nat.rec` 到 `Prop`、`casesOn`、`subst`／`cases`（即 `Eq.rec`）、`Exists`／`Or`／`And` 消去到 `Prop`、`False.elim`、`congrArg`、`Eq.symm`、`Eq.trans`、`Eq.subst`（`▸`）、定义的证明无关性（只在 L3） | `funext`、`propext`、`Quot.sound`、`Classical.*`、`Decidable` 实例、`simp`、`omega`、`decide`、对 `↔` 的 `rw` |

**没有用到外延性。** 高层对象之间从不比较 Lean 的 `=`：它们的相等一律是 `eqv`，也就是 `E`，而 `E` 是“对下层经典元素逐点 `↔`”。所以不需要 `funext`（函数相等）和 `propext`（命题相等）。Lean 的 `=` 只出现在 `Nat`、`Bool`、`Idx` 和论域 `D` 上；`D` 上的 `=` 只用作 `Eq.subst` 的改写依据（引理 L8），从不需要证明两个函数相等。

### 2.4 依赖类型里的搬运

层号随变量变化时，三种关系的类型这样处理：
- **属于** `mem a b`：对容器 `b` 的指标分情形。`b.1 = (i, l+1)` 时 `b.2 : Ty (i, l+1) ≡ (Ty (i, l) → Prop)`；元素 `a` 的指标不一定是 `(i, l)`，所以写成 `∃ h : a.1 = (i, l), b.2 (trTy h a.2)`。等式 `h` 在 `Prop` 中，搬运是 `Eq.rec`。
- **相等** `eqv a b`：`∃ h : a.1 = b.1, E (trTy h a.2) b.2`，同样只用 `Eq.rec`。
- **ι**：按元素自己的指标 `(false, j)` 取 `⟨(true,0), ⟨j, v⟩⟩`，`v : Ty (false, j) ≡ N j`，定义等式直接给出类型，不需要搬运。

证明里拆开这些 `∃` 时，一律先 `cases` 论域元素，使指标成为局部变量，再对等式 `h : p = q`（一端是变量）做 `subst`。这是 `Eq.rec`（J 规则），不需要 K。唯一的例外是两端都是具体指标的等式（例如 `h : (false, 0) = (false, 0)`），这时用引理 L3。

## 3. 原子层引理

本节每条引理都不对公式归纳；它们是第 5 节两条引理的原子情形。全部〔推导〕。

### L1 可判定性

```lean
-- 未编译
def isSucc (n : Nat) : Prop := Nat.rec (motive := fun _ => Prop) False (fun _ _ => True) n
theorem succ_ne_zero (n : Nat) (h : Nat.succ n = 0) : False := @Eq.subst Nat isSucc _ _ h trivial
theorem succ_inj {n m : Nat} (h : Nat.succ n = Nat.succ m) : n = m := congrArg Nat.pred h

def isTrue (b : Bool) : Prop := Bool.rec (motive := fun _ => Prop) False True b
theorem false_ne_true (h : false = true) : False := @Eq.subst Bool isTrue _ _ h.symm trivial

theorem natEM : ∀ n m : Nat, n = m ∨ ¬ n = m
  | 0, 0 => Or.inl rfl
  | 0, Nat.succ m => Or.inr (fun h => succ_ne_zero m h.symm)
  | Nat.succ n, 0 => Or.inr (fun h => succ_ne_zero n h)
  | Nat.succ n, Nat.succ m =>
    match natEM n m with
    | Or.inl h => Or.inl (congrArg Nat.succ h)
    | Or.inr h => Or.inr (fun h' => h (succ_inj h'))

theorem boolEM : ∀ a b : Bool, a = b ∨ ¬ a = b
  | false, false => Or.inl rfl
  | false, true  => Or.inr false_ne_true
  | true,  false => Or.inr (fun h => false_ne_true h.symm)
  | true,  true  => Or.inl rfl

theorem idxEM : ∀ p q : Idx, p = q ∨ ¬ p = q
  | (a, n), (b, m) =>
    match boolEM a b, natEM n m with
    | Or.inl h1, Or.inl h2 => Or.inl (by cases h1; cases h2; rfl)
    | Or.inr h1, _ => Or.inr (fun h => h1 (congrArg Prod.fst h))
    | _, Or.inr h2 => Or.inr (fun h => h2 (congrArg Prod.snd h))

theorem stab_of_em {P : Prop} : (P ∨ ¬P) → ¬¬P → P
  | Or.inl p, _ => p
  | Or.inr np, nn => False.elim (nn np)
```

判别式 `isSucc`、`isTrue` 是到 `Prop` 的大消去（`Prop : Type`）。`Nat.pred (Nat.succ n) ≡ n`。不用 `Nat.noConfusion` 也可以，用了也不引入公理〔只凭记忆〕。

### L2 搬运与 S

```lean
-- 未编译
theorem S_tr  {p q : Idx} (h : p = q) (x : Ty p) : (seTy p).S x → (seTy q).S (trTy h x) := by
  cases h; exact id
theorem S_tr' {p q : Idx} (h : p = q) (x : Ty p) : (seTy q).S (trTy h x) → (seTy p).S x := by
  cases h; exact id
theorem trTy_mk {j j' : Nat} (h : j = j') (v : N j) :
    trTy (congrArg (Prod.mk false) h) v = trN h v := by
  cases h; rfl
```

`cases h` 在 `p`、`q` 都是变量时就是 `Eq.rec`；之后 `trTy rfl x ≡ x`（DF4）。

### L3 自环搬运是恒等

```lean
-- 未编译
theorem trTy_self {p : Idx} (h : p = p) (x : Ty p) : trTy h x = x :=
  have e : h = rfl := rfl          -- 定义的证明无关性：h 与 rfl 是同一命题 p = p 的证明
  @Eq.rec (p = p) rfl (fun h' _ => trTy h' x = x) rfl h e.symm
theorem trN_self {j : Nat} (h : j = j) (x : N j) : trN h x = x :=
  have e : h = rfl := rfl
  @Eq.rec (j = j) rfl (fun h' _ => trN h' x = x) rfl h e.symm
```

基本情形 `rfl : trTy rfl x = x` 由 DF4 成立。`e : h = rfl` 由定义的证明无关性成立；这是 Lean 内核的定义等式规则，不是公理〔只凭记忆：Lean 4 内核有定义的证明无关性；Carneiro 对 Lean 3 类型论的描述中有这条规则〕。

不用证明无关性的替代路线〔推导〕：`Idx` 的等式可判定（L1 的 `idxEM`），由此证明 `Idx` 上同一等式的任意两个证明相等，只用 J 规则（`Eq.rec`）。这个论证通称 Hedberg 定理〔只凭记忆：名称〕，下面把它完整写出，不依赖记忆。

```lean
-- 未编译。只用 Or 消去到 Prop、cases（即 Eq.rec）、Eq.symm、Eq.trans、congrArg。
def hf {p q : Idx} : (p = q ∨ ¬ p = q) → p = q → p = q    -- 与第二个参数无关的选择
  | Or.inl e, _ => e
  | Or.inr ne, h => False.elim (ne h)
theorem hf_const {p q : Idx} (d : p = q ∨ ¬ p = q) (h1 h2 : p = q) : hf d h1 = hf d h2 := by
  cases d with
  | inl e => rfl                                          -- 两边都 ≡ e
  | inr ne => exact False.elim (ne h1)
theorem symm_trans_self {p q : Idx} (h : p = q) : h.symm.trans h = rfl := by
  cases h; rfl
theorem hedberg_aux {p q : Idx} (h : p = q) :
    h = (hf (idxEM p p) rfl).symm.trans (hf (idxEM p q) h) := by
  cases h; exact (symm_trans_self (hf (idxEM p p) rfl)).symm
theorem idx_uip {p q : Idx} (h1 h2 : p = q) : h1 = h2 :=
  (hedberg_aux h1).trans
    ((congrArg (fun t => (hf (idxEM p p) rfl).symm.trans t) (hf_const (idxEM p q) h1 h2)).trans
      (hedberg_aux h2).symm)
theorem trTy_self' {p : Idx} (h : p = p) (x : Ty p) : trTy h x = x :=
  (idx_uip h rfl).symm ▸ (rfl : trTy rfl x = x)
```

`hedberg_aux` 对 `h` 用 J：`q` 是变量，`cases h` 后目标是 `rfl = k.symm.trans k`（`k := hf (idxEM p p) rfl`），由 `symm_trans_self` 成立；`symm_trans_self` 在 `cases h` 后的目标 `rfl.symm.trans rfl = rfl` 由 `Eq.symm`、`Eq.trans` 对 `rfl` 的 ι 归约成立（在 Lean 中也可以直接由证明无关性成立）。`idx_uip` 把 `h1`、`h2` 都写成 `k.symm.trans (hf d ·)`，中间一步用 `hf_const`。`trN_self` 同理，用 `natEM` 代替 `idxEM`。两条路线都不引入公理；第二条连定义的证明无关性也不用。

### L4 每层的 E

对每一层分情形证明，不需要对层号归纳：第 $k+1$ 层的性质只用第 $k+1$ 层 S 的子句，不用第 $k$ 层的性质。

```lean
-- 未编译
theorem EN_refl : ∀ (k : Nat) (x : N k), (seN k).E x x
  | 0, _ => rfl
  | Nat.succ _, _ => fun _ _ => Iff.rfl
theorem EN_symm : ∀ (k : Nat) (x y : N k), (seN k).E x y → (seN k).E y x
  | 0, _, _, e => e.symm
  | Nat.succ _, _, _, e => fun x sx => (e x sx).symm
theorem EN_trans : ∀ (k : Nat) (x y z : N k), (seN k).E x y → (seN k).E y z → (seN k).E x z
  | 0, _, _, _, e1, e2 => e1.trans e2
  | Nat.succ _, _, _, _, e1, e2 => fun x sx => (e1 x sx).trans (e2 x sx)
theorem EN_stab : ∀ (k : Nat) (x y : N k), (seN k).S x → (seN k).S y →
    ¬¬ (seN k).E x y → (seN k).E x y
  | 0, x, y, _, _, nn => stab_of_em (natEM x y) nn
  | Nat.succ _, X, Y, sX, sY, nn => fun x sx =>
    ⟨fun hx => sY.2.1 x sx (fun ny => nn (fun e => ny ((e x sx).1 hx))),
     fun hy => sX.2.1 x sx (fun nx => nn (fun e => nx ((e x sx).2 hy)))⟩

-- 极限层 M 0 = Σ j, N j
theorem EM0_refl (a : M 0) : (seM 0).E a a := ⟨rfl, EN_refl a.1 a.2⟩
theorem EM0_symm (a b : M 0) : (seM 0).E a b → (seM 0).E b a := by
  cases a with | mk j v => cases b with | mk j' w =>
  intro ⟨h, e⟩; cases h; exact ⟨rfl, EN_symm j v w e⟩
theorem EM0_trans (a b c : M 0) : (seM 0).E a b → (seM 0).E b c → (seM 0).E a c := by
  cases a with | mk j u => cases b with | mk j' v => cases c with | mk j'' w =>
  intro ⟨h1, e1⟩ ⟨h2, e2⟩; cases h1; cases h2; exact ⟨rfl, EN_trans j u v w e1 e2⟩
theorem EM0_stab (a b : M 0) (sa : (seM 0).S a) (sb : (seM 0).S b) :
    ¬¬ (seM 0).E a b → (seM 0).E a b := by
  cases a with | mk j v => cases b with | mk j' w =>
  intro nn
  cases natEM j j' with
  | inr ne => exact False.elim (nn (fun ⟨h, _⟩ => ne h))
  | inl h =>
    cases h
    exact ⟨rfl, EN_stab j v w sa sb (fun ne => nn (fun ⟨h', e⟩ => ne ((trN_self h' v) ▸ e)))⟩
```

`EM_refl`、`EM_symm`、`EM_trans`、`EM_stab` 对 `k` 分情形：`k = 0` 用上面四条，`k = Nat.succ _` 与 `EN` 的后继情形逐字相同（把 `seN` 换成 `seM`）。`ETy_*` 对 `p = (b, k)` 分情形，`b = false` 用 `EN_*`，`b = true` 用 `EM_*`。

注意 `E_refl`、`E_symm`、`E_trans` 对**所有**元素成立，不要求 S。`E_stab` 要求两边都在 S 中：后继层用两边 S 的子句 2。

### L5 等词的解释 `eqv`

```lean
-- 未编译
theorem eqv_refl (a : D) : eqv a a := ⟨rfl, ETy_refl a.1 a.2⟩
theorem eqv_fst {a b : D} : eqv a b → a.1 = b.1 := fun ⟨h, _⟩ => h
theorem eqv_symm {a b : D} : eqv a b → eqv b a := by
  cases a with | mk p v => cases b with | mk q w =>
  intro ⟨h, e⟩; cases h; exact ⟨rfl, ETy_symm p v w e⟩
theorem eqv_trans {a b c : D} : eqv a b → eqv b c → eqv a c := by
  cases a with | mk p u => cases b with | mk q v => cases c with | mk r w =>
  intro ⟨h1, e1⟩ ⟨h2, e2⟩; cases h1; cases h2; exact ⟨rfl, ETy_trans p u v w e1 e2⟩
theorem eqv_stab {a b : D} (sa : SD a) (sb : SD b) : ¬¬ eqv a b → eqv a b := by
  cases a with | mk p v => cases b with | mk q w =>
  intro nn
  cases idxEM p q with
  | inr ne => exact False.elim (nn (fun ⟨h, _⟩ => ne h))
  | inl h =>
    cases h
    exact ⟨rfl, ETy_stab p v w sa sb (fun ne => nn (fun ⟨h', e⟩ => ne ((trTy_self h' v) ▸ e)))⟩
```

所以 `eqv` 是整个 `D` 上的等价关系，在 `SD` 上稳定。若 `cases h` 看不穿投影 `(⟨p,v⟩ : D).1`，先 `show p = q`（定义等式）。

### L6 属于

只写第一座塔（容器指标 `(false, ·)`）；第二座塔把 `false` 换成 `true`、`seN` 换成 `seM`，逐字相同。

```lean
-- 未编译
theorem mem_stab {a b : D} (sa : SD a) (sb : SD b) : ¬¬ mem a b → mem a b := by
  cases b with | mk q X => cases q with | mk i l =>
  cases i with
  | true => exact ...                                              -- 同 false 情形
  | false =>
    cases l with
    | zero => intro nn; exact False.elim (nn id)                   -- mem 是 False
    | succ l =>
      cases a with | mk p v =>
      intro nn
      cases idxEM p (false, l) with
      | inr ne => exact False.elim (nn (fun ⟨h, _⟩ => ne h))
      | inl h0 =>
        cases h0                                                   -- p := (false, l)
        exact ⟨rfl, sb.2.1 v sa (fun nx => nn (fun ⟨h', x⟩ => nx ((trTy_self h' v) ▸ x)))⟩

-- 右侧替换：只要元素在 SD 中
theorem mem_right {a b b' : D} (sa : SD a) : mem a b → eqv b b' → mem a b' := by
  cases b with | mk q X => cases b' with | mk q' Y =>
  intro hm ⟨h, e⟩; cases h                                        -- e : (seTy q).E X Y
  cases q with | mk i l => cases i with
  | true => exact ...                                              -- 同 false 情形
  | false =>
    cases l with
    | zero => exact False.elim hm
    | succ l =>
      cases hm with
      | intro h1 x => exact ⟨h1, (e (trTy h1 a.2) (S_tr h1 a.2 sa)).1 x⟩

-- 左侧替换：用容器 S 的子句 3
theorem mem_left {a a' b : D} (sa : SD a) (sa' : SD a') (sb : SD b) :
    mem a b → eqv a a' → mem a' b := by
  cases a with | mk p v => cases a' with | mk p' v' =>
  intro hm ⟨h, e⟩; cases h                                        -- e : (seTy p).E v v'
  cases b with | mk q X => cases q with | mk i l => cases i with
  | true => exact ...                                              -- 同 false 情形
  | false =>
    cases l with
    | zero => exact False.elim hm
    | succ l =>
      cases hm with
      | intro h1 x =>
        cases h1                                                   -- p := (false, l)
        exact ⟨rfl, sb.2.2 v v' sa sa' e x⟩
```

在 `mem_right` 里，`e : (seN (l+1)).E X Y ≡ ∀ x, (seN l).S x → (X x ↔ Y x)`（DF3），`S_tr h1 a.2 sa : (seN l).S (trTy h1 a.2)`。在 `mem_left` 里，`sb.2.2` 是容器的子句 3：`∀ x y, S x → S y → E x y → X x → X y`。

### L7 层谓词

`Lv0 a k` 是 `Idx` 上两个等式的合取，由 `idxEM` 可判定，所以对所有 `a k` 稳定（`stab_of_em`）。替换：

```lean
-- 未编译
theorem Lv0_cong {a a' k k' : D} (ea : eqv a a') (ek : eqv k k') : Lv0 a k → Lv0 a' k' :=
  fun ⟨hk, ha⟩ => ⟨(eqv_fst ek).symm.trans hk,
    (eqv_fst ea).symm.trans (ha.trans (congrArg (Prod.mk false) (toNat_cong ek)))⟩
```

`Lv1` 同理（把 `false` 换成 `true`）。`toNat_cong` 见 L8。

### L8 自然数

```lean
-- 未编译
theorem toNat_cong {a b : D} : eqv a b → toNat a = toNat b := by
  cases a with | mk p v => cases b with | mk q w =>
  intro ⟨h, e⟩; cases h                                          -- e : (seTy p).E v w
  cases p with | mk i k => cases i with
  | false => cases k with
    | zero => exact e                                            -- (seN 0).E v w ≡ (v = w)
    | succ _ => rfl                                              -- 两边都 ≡ 0
  | true => rfl

theorem nat_norm (a : D) (h : IsNat a) : a = natD (toNat a) := by
  cases a with | mk p v => cases h; rfl                          -- 论域 D 上的 Lean 等式

theorem eqv_nat_iff {a b : D} (ha : IsNat a) (hb : IsNat b) : eqv a b ↔ toNat a = toNat b :=
  ⟨toNat_cong, by
    cases a with | mk p v => cases b with | mk q w =>
    cases ha; cases hb; exact fun h => ⟨rfl, h⟩⟩
```

`toNat_cong` 不要求自然数，也不用 L3。`nat_norm` 给出论域 `D` 上的 Lean 等式，下文用它做 `Eq.subst` 改写，从不需要证明函数相等。

由 DF5、DF6：`IsNat (natD n)`、`IsNat (succD a)`、`IsNat (addD a b)`、`IsNat (mulD a b)` 都由 `rfl` 成立，对任意 `a b`。

### L9 项

```lean
-- 未编译
theorem SD_natD (n : Nat) : SD (natD n) := trivial
theorem SD_iotaD (k a : D) (sa : SD a) : SD (iotaD k a) := by
  cases a with | mk p v => cases p with | mk i j => cases i with
  | false => exact sa            -- SD ⟨(true,0),⟨j,v⟩⟩ ≡ (seN j).S v ≡ SD ⟨(false,j),v⟩
  | true => exact trivial

theorem succD_cong {a b : D} (e : eqv a b) : eqv (succD a) (succD b) :=
  (eqv_nat_iff rfl rfl).2 (congrArg Nat.succ (toNat_cong e))
theorem addD_cong {a a' b b' : D} (e1 : eqv a a') (e2 : eqv b b') : eqv (addD a b) (addD a' b') :=
  (eqv_nat_iff rfl rfl).2
    ((congrArg (· + toNat b) (toNat_cong e1)).trans (congrArg (toNat a' + ·) (toNat_cong e2)))
-- mulD_cong 同理
theorem iotaD_cong {k k' a a' : D} (e : eqv a a') : eqv (iotaD k a) (iotaD k' a') := by
  cases a with | mk p v => cases a' with | mk q w =>
  cases e with | intro h e =>
  cases h
  cases p with | mk i j => cases i with
  | false => exact ⟨rfl, ⟨rfl, e⟩⟩      -- (seM 0).E ⟨j,v⟩ ⟨j,w⟩ 取 h' := rfl，归结为 (seN j).E v w
  | true => exact eqv_refl zeroD
```

`iotaD` 不看第一个参数，所以对它的替换是定义等式。

## 4. 翻译 $\varphi\mapsto\varphi^*$

**项。** 对变元在 $\bar x$ 中的项 $t$，$[\![t]\!]$ 是上下文 `x̄ : D` 中类型为 `D` 的 Lean 项：
$$[\![x]\!]=x,\quad[\![0]\!]=\texttt{zeroD},\quad[\![St]\!]=\texttt{succD}\,[\![t]\!],\quad[\![t+u]\!]=\texttt{addD}\,[\![t]\!]\,[\![u]\!],\quad[\![t\cdot u]\!]=\texttt{mulD}\,[\![t]\!]\,[\![u]\!],\quad[\![\iota(t,u)]\!]=\texttt{iotaD}\,[\![t]\!]\,[\![u]\!].$$

**公式。** $\varphi^*$ 是上下文 `x̄ : D` 中类型为 `Prop` 的 Lean 项：

| $\varphi$ | $\varphi^*$ |
| --- | --- |
| $t\in u$ | `mem ⟦t⟧ ⟦u⟧` |
| $t=u$ | `eqv ⟦t⟧ ⟦u⟧` |
| $\mathrm{Lv}_0(t,u)$、$\mathrm{Lv}_1(t,u)$ | `Lv0 ⟦t⟧ ⟦u⟧`、`Lv1 ⟦t⟧ ⟦u⟧` |
| $\bot$ | `False` |
| $A\wedge B$、$A\to B$ | `A* ∧ B*`、`A* → B*` |
| $A\vee B$ | `¬(¬A* ∧ ¬B*)` |
| $\forall x\,A$ | `∀ x : D, SD x → A*` |
| $\exists x\,A$ | `¬ ∀ x : D, SD x → ¬A*` |

`∀ x : D, …` 是 `Prop`，因为 `Prop` 非直谓。导出形式：$(\neg A)^*=\neg A^*$；$(\forall^{\mathrm n}x\,A)^*=$ `∀ x, SD x → (Lv0 x zeroD → A*)`；$(\exists^{\mathrm n}x\,A)^*=$ `¬ ∀ x, SD x → ¬(Lv0 x zeroD ∧ A*)`。由 DF5，`Lv0 x zeroD ≡ ((false,0) = (false,0)) ∧ x.1 = (false, 0)`，所以 $\mathrm{Nat}(x)^*$ 与 `IsNat x` 互推（取第二分量；反过来配上 `rfl`）。

对自由变元在 $\bar x=(x_1,\dots,x_n)$ 中的 $\varphi$，记
$$[\![\varphi]\!]_{\bar x}:=\texttt{∀ x₁ : D, SD x₁ → … → ∀ xₙ : D, SD xₙ → φ*}.$$

这是 Gödel–Gentzen 否定翻译与解释合成一步：$\vee,\exists$ 换成否定形式，量词相对化到 `SD`。原子不加双重否定，因为它们的译式在 `SD` 上本身稳定（L5–L7）。

## 5. 四条引理

### 5.1 组合子（Lean 草图，未编译）

两条主引理都由下面这些**单条 Lean 定理**组合出来。对每个公式，组合方式由公式的语法唯一决定。

```lean
-- 未编译
def Stab (P : Prop) : Prop := ¬¬P → P
theorem stab_false : Stab False := fun nn => nn id
theorem stab_and {P Q : Prop} (hP : Stab P) (hQ : Stab Q) : Stab (P ∧ Q) :=
  fun nn => ⟨hP (fun np => nn (fun h => np h.1)), hQ (fun nq => nn (fun h => nq h.2))⟩
theorem stab_imp {P Q : Prop} (hQ : Stab Q) : Stab (P → Q) :=
  fun nn p => hQ (fun nq => nn (fun f => nq (f p)))
theorem stab_all {F : D → Prop} (h : ∀ a, SD a → Stab (F a)) : Stab (∀ a, SD a → F a) :=
  fun nn a sa => h a sa (fun nf => nn (fun f => nf (f a sa)))
theorem stab_not {P : Prop} : Stab (¬P) := stab_imp stab_false

-- 对一个变元的替换
def Rep (F : D → Prop) : Prop := ∀ a b, SD a → SD b → eqv a b → F a → F b
theorem rep_const (P : Prop) : Rep (fun _ => P) := fun _ _ _ _ _ p => p
theorem rep_and {F G : D → Prop} (hF : Rep F) (hG : Rep G) : Rep (fun a => F a ∧ G a) :=
  fun a b sa sb e h => ⟨hF a b sa sb e h.1, hG a b sa sb e h.2⟩
theorem rep_imp {F G : D → Prop} (hF : Rep F) (hG : Rep G) : Rep (fun a => F a → G a) :=
  fun a b sa sb e f x => hG a b sa sb e (f (hF b a sb sa (eqv_symm e) x))
theorem rep_all {F : D → D → Prop} (h : ∀ c, SD c → Rep (fun a => F a c)) :
    Rep (fun a => ∀ c, SD c → F a c) :=
  fun a b sa sb e f c sc => h c sc a b sa sb e (f c sc)

-- 项：保持 SD，且对 eqv 是同余
def TermOK (t : D → D) : Prop := (∀ a, SD a → SD (t a)) ∧ (∀ a b, eqv a b → eqv (t a) (t b))
theorem termOK_id : TermOK (fun a => a) := ⟨fun _ s => s, fun _ _ e => e⟩
theorem termOK_const (c : D) (sc : SD c) : TermOK (fun _ => c) := ⟨fun _ _ => sc, fun _ _ _ => eqv_refl c⟩
theorem termOK_succ {t : D → D} (ht : TermOK t) : TermOK (fun a => succD (t a)) :=
  ⟨fun _ _ => trivial, fun a b e => succD_cong (ht.2 a b e)⟩
-- termOK_add、termOK_mul 同理（addD_cong、mulD_cong）
theorem termOK_iota {t u : D → D} (ht : TermOK t) (hu : TermOK u) : TermOK (fun a => iotaD (t a) (u a)) :=
  ⟨fun a sa => SD_iotaD _ _ (hu.1 a sa), fun a b e => iotaD_cong (hu.2 a b e)⟩

theorem rep_mem {t u : D → D} (ht : TermOK t) (hu : TermOK u) : Rep (fun a => mem (t a) (u a)) :=
  fun a b sa sb e h =>
    mem_right (ht.1 b sb) (mem_left (ht.1 a sa) (ht.1 b sb) (hu.1 a sa) h (ht.2 a b e)) (hu.2 a b e)
theorem rep_eqv {t u : D → D} (ht : TermOK t) (hu : TermOK u) : Rep (fun a => eqv (t a) (u a)) :=
  fun a b _ _ e h => eqv_trans (eqv_symm (ht.2 a b e)) (eqv_trans h (hu.2 a b e))
theorem rep_Lv0 {t u : D → D} (ht : TermOK t) (hu : TermOK u) : Rep (fun a => Lv0 (t a) (u a)) :=
  fun a b _ _ e h => Lv0_cong (ht.2 a b e) (hu.2 a b e) h
-- rep_Lv1 同理
```

### 5.2 引理 D（项）

**引理 D。** 设 $t$ 是项，$x$ 是变元，$t$ 的其余变元取 `SD` 中的值。则 `TermOK (fun a => ⟦t⟧[a/x])`。特别地，若 $t$ 的全部变元取 `SD` 中的值，则 `SD ⟦t⟧`。

证明〔推导〕：对 $t$ 归纳。$t=x$：`termOK_id`。$t$ 是别的变元 $y$：`termOK_const y sy`。$t=0$：`termOK_const zeroD trivial`。$S,+,\cdot,\iota$：`termOK_succ`、`termOK_add`、`termOK_mul`、`termOK_iota`。

### 5.3 引理 A（稳定）

**引理 A。** 对每个公式 $\varphi$ 和把 $\varphi$ 的自由变元送进 `SD` 元素的每个指派 $\rho$，`Stab (φ*ρ)`，即 $\neg\neg\varphi^*\rho\to\varphi^*\rho$。

证明〔推导〕：对 $\varphi$ 归纳。
- $t\in u$：`mem_stab`，两边 `SD` 由引理 D。
- $t=u$：`eqv_stab`，两边 `SD` 由引理 D。
- $\mathrm{Lv}_i(t,u)$：L7，对任意参数成立。
- $\bot$：`stab_false`。
- $A\wedge B$：`stab_and`，用两边的归纳假设。
- $A\to B$：`stab_imp`，只用 $B$ 的归纳假设。
- $A\vee B$、$\exists x\,A$：译式是否定，`stab_not`。
- $\forall x\,A$：`stab_all`，对每个 `a` 与 `SD a`，用 $A$ 在 $\rho[x\mapsto a]$ 上的归纳假设。

### 5.4 引理 B（替换）

**引理 B。** 对每个公式 $\varphi$、变元 $x$，以及把其余自由变元送进 `SD` 的每个指派 $\rho$：`Rep (fun a => φ*ρ[x ↦ a])`。也就是：`SD a`、`SD b`、`eqv a b` 时，$\varphi^*\rho[x\mapsto a]\to\varphi^*\rho[x\mapsto b]$。

证明〔推导〕：对 $\varphi$ 归纳。
- 原子：`rep_mem`、`rep_eqv`、`rep_Lv0`、`rep_Lv1`，两个项的 `TermOK` 由引理 D。
- $\bot$：`rep_const`。
- $A\wedge B$：`rep_and`。
- $A\to B$：`rep_imp`。它对前件反向使用 $A$ 的归纳假设，这里用到 `eqv` 对称（L5）。`Rep` 对一切 `a b` 量化，所以归纳假设两个方向都可用。
- $A\vee B$：译式 `(¬A* ∧ ¬B*) → False` 由 `rep_imp`、`rep_and`、`rep_const` 组合。
- $\forall y\,A$：若 $y$ 就是 $x$，$x$ 不自由出现，`rep_const`。否则 `rep_all`，对每个 `c` 与 `SD c` 用 $A$ 在 $\rho[y\mapsto c]$ 上的归纳假设。
- $\exists y\,A$：译式是 `(∀ y, SD y → (A* → False)) → False`，同上组合。

原子情形用到的全部事实：`eqv` 是等价关系（L5）；属于对左侧替换要用容器 `SD` 的子句 3（`mem_left`），对右侧替换要用 `E` 的逐点定义（`mem_right`）；`Lv` 的替换用 `toNat_cong`（L7、L8）；项的同余（L9）。这就是等词公理在解释下的处理：$=$ 解释成 `eqv`，(E2) 对任意公式的替换就是引理 B。

### 5.5 引理 C（代换）

**引理 C。** 若 $t$ 对 $\varphi$ 中的 $x$ 可代入，则 $[\![u[t/x]]\!]$ 与 $[\![u]\!][[\![t]\!]/x]$ 在语法上相同，$(\varphi[t/x])^*$ 与 $\varphi^*[[\![t]\!]/x]$ 在 α 等价意义下相同。

证明〔推导〕：对 $u$、$\varphi$ 归纳。翻译是组合式的，每个子句只把子公式的译式放进固定的外壳。量词情形：$t$ 的变元不被约束（可代入条件），Lean 一侧作 α 换名即可。

### 5.6 项的大小

引理 A、B 的实例对每个联结词与原子只用一个组合子，每个归纳假设作为参数只出现一次，所以实例的大小是 $O(\lvert\varphi\rvert)$。引理 D 的实例是 $O(\lvert t\rvert)$。

## 6. 逻辑的可靠性

**定理 S。** 设 $d$ 是 $\mathcal T$ 中的推导，$V$ 是在 $d$ 中某处自由出现的变元之集（按固定次序排列）。则 $d$ 的每一行 $\psi$ 都有类型为 $[\![\psi]\!]_V$ 的 L0 闭项。对末行 $\varphi$，把 $V$ 中不在 $\varphi$ 里自由出现的变元取成 `zeroD`（`SD zeroD` 由 `trivial`），就得到类型为 $[\![\varphi]\!]_{\mathrm{FV}(\varphi)}$ 的闭项。

证明〔推导〕：沿 $d$ 归纳。在上下文 `v̄ : D`、`sv̄ : SD v̄`（$V$ 的全部变元）中写出每条公理的项和每条规则的项变换。下面 `StabC` 指引理 A 给 $C$ 的实例，`RepA` 指引理 B 给 $A$ 与 $x$ 的实例，`sd t` 指引理 D 给出的 `SD ⟦t⟧`。

| 公理或规则 | 译式的项 |
| --- | --- |
| (A1) | `fun a _ => a` |
| (A2) | `fun f g a => f a (g a)` |
| (A3)(A4)(A5) | `And.left`、`And.right`、`And.intro` |
| (A6)(A7) | `fun a h => h.1 a`、`fun b h => h.2 b` |
| (A8) | `fun f g h => StabC (fun nc => h ⟨fun a => nc (f a), fun b => nc (g b)⟩)` |
| (A9) | `False.elim` |
| (A10) | `StabA` |
| (Q1) | `fun f => f ⟦t⟧ (sd t)`，类型由引理 C 对上 |
| (Q2) | `fun a f => f ⟦t⟧ (sd t) a` |
| (E1) | `eqv_refl x` |
| (E2) | `fun e a => RepA ⟦s⟧ ⟦t⟧ (sd s) (sd t) e a`，类型由引理 C 对上 |
| 非逻辑公理 | 第 7 节的闭项，在上下文中弱化 |
| (MP) | 应用 |
| (G∀) | 由 `p : ∀ v̄, SD v̄ → B* → A*` 得 `fun v̄ sv̄ b x' sx' => p v̄[x ↦ x'] sv̄[x ↦ sx'] b`；$x$ 不在 $B$ 中，`b` 的类型不变 |
| (G∃) | 由 `p : ∀ v̄, SD v̄ → A* → B*` 得 `fun v̄ sv̄ h => StabB (fun nb => h (fun x' sx' a => nb (p v̄[x ↦ x'] sv̄[x ↦ sx'] a)))` |

`v̄[x ↦ x']` 指把 $V$ 中 $x$ 的位置换成 `x'`，其余不变；若 $x$ 不在 $V$ 中，(G∀)(G∃) 的前提与结论里 $x$ 都不自由出现，直接沿用前提的项。(Q1)(Q2) 中若 $x$ 不在 $A$ 中自由出现，$A[t/x]$ 就是 $A$，$t$ 的变元未必在 $V$ 中，这时把 `⟦t⟧` 换成 `zeroD`、`sd t` 换成 `trivial`。用到引理 A 的只有 (A8)、(A10)、(G∃)，用到引理 B 的只有 (E2)。

## 7. 非逻辑公理的译式

全部〔推导〕。Lean 草图未编译。

### 7.1 (T0)

`Lv0 x k → Lv0 k zeroD` 的项是 `fun h => ⟨rfl, h.1⟩`：`h.1 : IsNat k ≡ k.1 = (false, 0)`，而 `Lv0 k zeroD ≡ ((false,0) = (false,0)) ∧ k.1 = (false, 0)`。$\mathrm{Lv}_1$ 相同。

### 7.2 (T1)

```lean
-- 未编译
theorem T1a (x : D) (_ : SD x) : ¬ ∀ k, SD k → ¬ (Lv0 k zeroD ∧ ¬ (¬ Lv0 x k ∧ ¬ Lv1 x k)) := by
  cases x with | mk p v => cases p with | mk i j =>
  intro f
  apply f (natD j) trivial
  refine ⟨⟨rfl, rfl⟩, fun ⟨n0, n1⟩ => ?_⟩
  cases i with
  | false => exact n0 ⟨rfl, rfl⟩     -- Lv0 ⟨(false,j),v⟩ (natD j) ≡ (… = …) ∧ ((false,j) = (false,j))
  | true  => exact n1 ⟨rfl, rfl⟩

theorem T1b {x k k' : D} : Lv0 x k → Lv0 x k' → eqv k k' :=
  fun ⟨hk, hx⟩ ⟨hk', hx'⟩ => (eqv_nat_iff hk hk').2 (congrArg Prod.snd (hx.symm.trans hx'))

theorem T1c {x k k' : D} : ¬ (Lv0 x k ∧ Lv1 x k') :=
  fun ⟨⟨_, h0⟩, ⟨_, h1⟩⟩ => false_ne_true (congrArg Prod.fst (h0.symm.trans h1))
```

(T1b) 的 $\mathrm{Lv}_1$ 情形把 `false` 换成 `true`。

### 7.3 (T2)

- $\mathrm{Nat}(0)^*$、$\mathrm{Nat}(Sn)^*$、$\mathrm{Nat}(n+m)^*$、$\mathrm{Nat}(n\cdot m)^*$：都是 `⟨rfl, rfl⟩`（DF5、DF6）。
- $\neg\,0=Sn$：`fun e => succ_ne_zero (toNat n) (toNat_cong e).symm`。这里 `toNat_cong e : toNat zeroD = toNat (succD n) ≡ 0 = Nat.succ (toNat n)`。
- $S$ 单射：`fun e => (eqv_nat_iff hn hm).2 (succ_inj (toNat_cong e))`，`hn hm` 来自 $\mathrm{Nat}(n)^*$、$\mathrm{Nat}(m)^*$ 的第二分量。
- $n+0=n$：`(eqv_nat_iff rfl hn).2 rfl`，因为 `toNat (addD n zeroD) ≡ toNat n + 0 ≡ toNat n`（DF6、DF10）。
- $n+Sm=S(n+m)$：两边都定义等于 `natD (Nat.succ (toNat n + toNat m))`，项是 `eqv_refl _`。
- $n\cdot0=0$：两边都定义等于 `natD 0`，`eqv_refl _`。
- $n\cdot Sm=n\cdot m+n$：两边都定义等于 `natD (toNat n * toNat m + toNat n)`，`eqv_refl _`。

### 7.4 (T3)

```lean
-- 未编译
theorem T3 (x X : D) (hm : mem x X) :
    ¬ ∀ k, SD k → ¬ (Lv0 k zeroD ∧
        ¬ (¬ (Lv0 X (succD k) ∧ Lv0 x k) ∧ ¬ (Lv1 X (succD k) ∧ Lv1 x k))) := by
  cases X with | mk q F => cases q with | mk i l => cases l with
  | zero => cases i <;> exact False.elim hm
  | succ l =>
    intro f
    apply f (natD l) trivial
    refine ⟨⟨rfl, rfl⟩, fun ⟨n0, n1⟩ => ?_⟩
    cases i with
    | false => cases hm with | intro h _ => exact n0 ⟨⟨rfl, rfl⟩, ⟨rfl, h⟩⟩
    | true  => cases hm with | intro h _ => exact n1 ⟨⟨rfl, rfl⟩, ⟨rfl, h⟩⟩
```

`Lv0 ⟨(false, l+1), F⟩ (succD (natD l)) ≡ (… = …) ∧ ((false, l+1) = (false, l+1))`；`Lv0 x (natD l) ≡ (… = …) ∧ x.1 = (false, l)`，后者就是 `h`。

### 7.5 (T4)

- **(T4a)** 给定 `⟨hk, hx⟩ : Lv0 x k`。`cases x`，再对 `hx : p = (false, toNat k)` 做 `cases`（`p` 是变量）。由 DF9，`iotaD k ⟨(false, toNat k), v⟩ ≡ ⟨(true, 0), ⟨toNat k, v⟩⟩`，所以 `Lv1 (iotaD k x) zeroD` 是 `⟨rfl, rfl⟩`。
- **(T4b)** 给定 `SD y` 与 `hy : Lv1 y zeroD`，即 `y.1 = (true, 0)`。`cases y` 得 `⟨p, w⟩`，对 `hy.2` 做 `cases`（`p := (true, 0)`），再 `cases w` 得 `⟨j, v⟩`。目标是 `¬ ∀ k, SD k → ¬(Lv0 k zeroD ∧ ¬ ∀ x, SD x → ¬(Lv0 x k ∧ eqv y (iotaD k x)))`。取 `k := natD j`、`x := ⟨(false, j), v⟩`：
  ```lean
  -- 未编译
  fun f => f (natD j) trivial ⟨⟨rfl, rfl⟩, fun g => g ⟨(false, j), v⟩ sy ⟨⟨rfl, rfl⟩, eqv_refl _⟩⟩
  ```
  `sy : SD ⟨(true,0), ⟨j, v⟩⟩ ≡ (seM 0).S ⟨j, v⟩ ≡ (seN j).S v ≡ SD ⟨(false, j), v⟩`，所以 `sy` 也是原像的 `SD`。`iotaD (natD j) ⟨(false,j), v⟩ ≡ y`，所以 `eqv_refl`。
- **(T4c)** 给定 `Lv0 x k`、`Lv0 x' k'` 与 `e : eqv (iotaD k x) (iotaD k' x')`。`cases x`、`cases x'`，对两个层等式 `cases`，得 `x = ⟨(false, toNat k), v⟩`、`x' = ⟨(false, toNat k'), v'⟩`。`e` 拆成 `h0 : (true,0) = (true,0)` 与 `(seM 0).E (trTy h0 ⟨toNat k, v⟩) ⟨toNat k', v'⟩`；由 L3 去掉 `trTy h0`，得 `∃ h' : toNat k = toNat k', (seN (toNat k')).E (trN h' v) v'`。于是
  - `eqv k k'` 是 `(eqv_nat_iff hk hk').2 h'`；
  - `eqv x x'` 是 `⟨congrArg (Prod.mk false) h', (trTy_mk h' v).symm ▸ e'⟩`（L2）。

### 7.6 (T5) 概括

```lean
-- 未编译
def compN (n : Nat) (F : D → Prop) : D :=
  ⟨(false, Nat.succ n), fun v => (seN n).S v ∧ F ⟨(false, n), v⟩⟩       -- 类型 N n → Prop ≡ Ty (false, n+1)
def compM (n : Nat) (F : D → Prop) : D :=
  ⟨(true, Nat.succ n), fun v => (seM n).S v ∧ F ⟨(true, n), v⟩⟩

theorem compN_SD (n : Nat) (F : D → Prop)
    (hst : ∀ a, SD a → ¬¬ F a → F a)
    (hrep : ∀ a b, SD a → SD b → eqv a b → F a → F b) : SD (compN n F) :=
  ⟨fun v hv => hv.1,                                                       -- 子句 1
   fun v sv nn => ⟨sv, hst ⟨(false, n), v⟩ sv (fun nf => nn (fun hv => nf hv.2))⟩,  -- 子句 2
   fun v w sv sw e hv => ⟨sw, hrep ⟨(false, n), v⟩ ⟨(false, n), w⟩ sv sw ⟨rfl, e⟩ hv.2⟩⟩  -- 子句 3

theorem compN_mem (n : Nat) (F : D → Prop) (a : D) :
    mem a (compN n F) ↔ (a.1 = (false, n) ∧ SD a ∧ F a) := by
  cases a with | mk p v =>
  exact ⟨fun ⟨h, s, f⟩ => by cases h; exact ⟨rfl, s, f⟩,
         fun ⟨h, s, f⟩ => by cases h; exact ⟨rfl, s, f⟩⟩

theorem T5_0 (F : D → D → Prop)                        -- F a k 是 φ*(x ↦ a, k ↦ k, p̄ 固定)
    (hst : ∀ k, SD k → ∀ a, SD a → ¬¬ F a k → F a k)
    (hrep : ∀ k, SD k → ∀ a b, SD a → SD b → eqv a b → F a k → F b k) :
    ∀ k, SD k → Lv0 k zeroD →
      ¬ ∀ X, SD X → ¬ (Lv0 X (succD k) ∧
          ∀ x, SD x → ((mem x X → Lv0 x k ∧ F x k) ∧ (Lv0 x k ∧ F x k → mem x X))) := by
  intro k sk hk f
  apply f (compN (toNat k) (fun a => F a k)) (compN_SD _ _ (hst k sk) (hrep k sk))
  refine ⟨⟨rfl, rfl⟩, fun x sx => ⟨fun hm => ?_, fun ⟨hl, hf⟩ => ?_⟩⟩
  · cases (compN_mem _ _ x).1 hm with
    | intro h1 hr => exact ⟨⟨hk.2, h1⟩, hr.2⟩
  · exact (compN_mem _ _ x).2 ⟨hl.2, sx, hf⟩
```

逐条说明：
- **见证的类型。** `compN n F` 的第二分量是 `fun v : N n => …`，类型 `N n → Prop`，由 DF1、DF2 等于 `Ty (false, n+1)`。`F ⟨(false, n), v⟩` 是 `Prop`：$\varphi^*$ 里可以有对整个 `D` 的量化（包括 `compN n F` 自己所在的层与更高层），`Prop` 的非直谓性保证它良类型。这就是概括见证不需要任何公理的原因。
- **子句 1** 取第一分量。**子句 2** 用引理 A（`hst`）。**子句 3** 用引理 B（`hrep`），其中 `⟨rfl, e⟩ : eqv ⟨(false,n),v⟩ ⟨(false,n),w⟩` 由 DF4 成立。
- **层。** `Lv0 (compN (toNat k) _) (succD k) ≡ (… = …) ∧ ((false, toNat k + 1) = (false, Nat.succ (toNat k)))`，是 `⟨rfl, rfl⟩`。
- **元素。** `compN_mem` 由 DF7 与 `cases h`（`p` 是变量）得到。`hk.2 : IsNat k`，于是 `Lv0 x k` 的两个分量分别是 `hk.2` 与 `h1`。
- `hst`、`hrep` 是引理 A、B 对 $\varphi$ 的实例：$x\mapsto a$，$k$ 与 $\bar p$ 取给定的 `SD` 元素。$X$ 不在 $\varphi$ 中自由出现（修正 C2），所以 $F$ 不提到正在构造的见证。
- $i=1$ 用 `compM`，证明逐字相同（`seN` 换成 `seM`，`false` 换成 `true`）。

### 7.7 (T6) 外延

```lean
-- 未编译
theorem T6_0 (X Y k : D) (hX : Lv0 X (succD k)) (hY : Lv0 Y (succD k))
    (hm : ∀ x, SD x → (mem x X → mem x Y) ∧ (mem x Y → mem x X)) : eqv X Y := by
  cases X with | mk p F => cases Y with | mk q G =>
  cases hX with | intro _ hp => cases hY with | intro _ hq =>
  cases hp; cases hq                      -- p, q := (false, Nat.succ (toNat k))
  refine ⟨rfl, fun v sv => ?_⟩            -- 目标：(seN (toNat k)).S v → (F v ↔ G v) 的结论部分
  have h := hm ⟨(false, toNat k), v⟩ sv
  exact ⟨fun f => match h.1 ⟨rfl, f⟩ with | ⟨h', g⟩ => (trTy_self h' v) ▸ g,
         fun g => match h.2 ⟨rfl, g⟩ with | ⟨h', f⟩ => (trTy_self h' v) ▸ f⟩
```

`hX.2 : p = (false, toNat (succD k)) ≡ p = (false, Nat.succ (toNat k))`。取 `h := rfl` 后，目标 `(seTy (false, n+1)).E F G` 由 DF3 展开成 `∀ v, (seN n).S v → (F v ↔ G v)`，`n = toNat k`。对每个这样的 `v`，令 `z := ⟨(false, n), v⟩`，`SD z ≡ (seN n).S v`；`mem z X ≡ ∃ h, F (trTy h v)`，所以 `F v ↔ mem z X`（一个方向取 `h := rfl`，另一个方向用 L3）。由假设 `mem z X ↔ mem z Y` 得 `F v ↔ G v`。$i=1$ 同理。

这里结论 `eqv X Y` 是 E 的逐点定义，**不是** Lean 的 `F = G`，所以不需要 `funext` 或 `propext`。

### 7.8 (T7) 归纳

```lean
-- 未编译
theorem T7 (P : D → Prop) (h0 : P zeroD)
    (hs : ∀ n, SD n → Lv0 n zeroD → P n → P (succD n)) :
    ∀ n, SD n → Lv0 n zeroD → P n := by
  have key : ∀ m : Nat, P (natD m) := fun m =>
    Nat.rec (motive := fun m => P (natD m)) h0 (fun m ih => hs (natD m) trivial ⟨rfl, rfl⟩ ih) m
  intro n _ hn
  exact (nat_norm n hn.2).symm ▸ key (toNat n)
```

`P` 是 $\varphi^*$（$n$ 之外的参数固定为 `SD` 元素）。动机 `fun m => P (natD m) : Nat → Prop`，所以这是到 `Prop` 的 `Nat.rec`，$\varphi$ 可以含任意量词。步骤 `hs (natD m) … ih : P (succD (natD m))`，而 `succD (natD m) ≡ natD (Nat.succ m)`（DF5、DF6），正是动机在 `m+1` 的值。最后一步沿 `D` 上的 Lean 等式 `nat_norm` 改写（`Eq.subst`）。

## 8. 末步：由 $\Phi^*$ 得到 `∀ m, Rψ m = true`

设 $d$ 是 $\mathcal T\vdash\Phi$ 的推导。$\Phi$ 是句子，定理 S 给出闭项 `hΦ : Φ*`。按第 9.1 节，
$$\Phi^*=\texttt{∀ m, SD m → Lv0 m zeroD → LeStar (succD zeroD) m → RStar m}.$$
`RStar m` 是 $R(m)^*$，形如 `¬ ∀ i, SD i → ¬(…)`，即 $\neg\neg\exists$ 的形式。

```lean
-- 未编译
theorem final (hΦ : ΦStar) : ∀ m, Rψ m = true
  | 0 => rfl
  | Nat.succ m =>
    R_fwd (Nat.succ m) (hΦ (natD (Nat.succ m)) trivial ⟨rfl, rfl⟩ ((le_repr rfl).2 rfl))
```

- `(le_repr rfl).2 rfl : LeStar (succD zeroD) (natD (m+1))`，因为 `leb (toNat (succD zeroD)) (m+1) ≡ leb 1 (m+1) ≡ leb 0 m ≡ true`（第 9 节 `leb` 的定义等式）。
- `R_fwd : ∀ m, RStar (natD m) → core m = true` 是第 9.7 节的可表示性引理（正方向）。去掉 $\neg\neg$ 靠的是 `core m = true` 可判定（`boolEM`）。
- `Rψ (m+1) ≡ core (m+1)`，`Rψ 0 ≡ true`。

所求闭项是 `final (soundness d)`，其中 `soundness d : ΦStar` 由定理 S 给出〔推导〕。

## 9. 可表示性引理

### 9.1 $\Phi$ 在 $\mathcal T$ 里是哪条公式

**图像的写法：** 函数用**层 1 上的非直谓“最小闭集”定义**写出图像，不用有限序列编码。图像不需要作为对象存在，只用到公式本身。这样做的好处是两个方向都便宜：L0 一侧，正方向只要代入一个具体的层 1 对象，反方向只要对 `Nat` 归纳；不需要中国剩余定理或 β 函数。

**缩写**（$\mathcal T$ 中）：
- $x\le y:\equiv\exists^{\mathrm n}d\,(x+d=y)$；
- $\pi(x,y):\equiv(x+y)\cdot(x+y)+x$（配对）；
- $\mathrm{Set}_1(X):\equiv\mathrm{Lv}_0(X,1)$。

**原始递归图像的模板。** 对初值项 $g_0$ 与步骤公式 $\mathrm{Step}(X)$，
$$\mathrm{Gr}(k,y):\equiv\forall X\,\big(\mathrm{Set}_1(X)\to\pi(0,g_0)\in X\to\mathrm{Step}(X)\to\pi(k,y)\in X\big).$$
五个实例（参数 $a,e$ 是变元或项）：

| 名称 | $g_0$ | $\mathrm{Step}(X)$ | Lean 函数 |
| --- | --- | --- | --- |
| $\mathrm{Gr}_{\mathrm{pw}}(a,k,y)$ | $1$ | $\forall^{\mathrm n}u\,\forall^{\mathrm n}v\,(\pi(u,v)\in X\to\pi(Su,v\cdot a)\in X)$ | `pw a` |
| $\mathrm{Gr}_{\mathrm{fact}}(k,y)$ | $1$ | $\forall^{\mathrm n}u\,\forall^{\mathrm n}v\,(\pi(u,v)\in X\to\pi(Su,v\cdot Su)\in X)$ | `fact` |
| $\mathrm{Gr}_{A}(e,k,y)$ | $1$ | $\forall^{\mathrm n}u\,\forall^{\mathrm n}v\,\forall^{\mathrm n}z\,(\pi(u,v)\in X\to\mathrm{Gr}_{\mathrm{pw}}(e,Su,z)\to\pi(Su,Su\cdot v+z)\in X)$ | `rhsA e` |
| $\mathrm{Gr}_{\mathrm{isq}}(k,y)$ | $0$ | $\forall^{\mathrm n}u\,\forall^{\mathrm n}v\,\big(\pi(u,v)\in X\to(Sv\cdot Sv\le Su\to\pi(Su,Sv)\in X)\wedge(\neg\,Sv\cdot Sv\le Su\to\pi(Su,v)\in X)\big)$ | `isq` |
| $\mathrm{Gr}_{\mathrm{bl}}(k,y)$ | $0$ | $\forall^{\mathrm n}u\,\forall^{\mathrm n}v\,\forall^{\mathrm n}z\,\big(\pi(u,v)\in X\to\mathrm{Gr}_{\mathrm{pw}}(2,v,z)\to(z\le Su\to\pi(Su,Sv)\in X)\wedge(\neg\,z\le Su\to\pi(Su,v)\in X)\big)$ | `bl` |

**公倍数、$R$ 与 $\Phi$：**
$$\mathrm{CM}(m,l):\equiv\forall^{\mathrm n}j\,\big(1\le j\to j\le m\to\exists^{\mathrm n}q\,(q\cdot j=l)\big),$$
$$R(m):\equiv\exists^{\mathrm n}i\,\exists^{\mathrm n}b\,\exists^{\mathrm n}f\,\exists^{\mathrm n}r\,\exists^{\mathrm n}l\,\big(\mathrm{Gr}_{\mathrm{isq}}(m,i)\wedge\mathrm{Gr}_{\mathrm{bl}}(m,b)\wedge\mathrm{Gr}_{\mathrm{fact}}(\hat e+\hat e,f)\wedge\mathrm{Gr}_{A}(\hat e,\hat e+\hat e,r)\wedge1\le l\wedge\mathrm{CM}(m,l)\wedge f\cdot l\le r\big),$$
其中 $\hat e:\equiv m+i\cdot(b\cdot b)$ 是项；
$$\Phi:\equiv\forall^{\mathrm n}m\,(1\le m\to R(m)).$$

$\Phi$ 只用 $0,S,+,\cdot,\in,\mathrm{Lv}_0$。先前草稿说 $R_\psi$ 是“用 $0,S,+,\cdot$ 写成的公式”；这里的 $\Phi$ 还用了层 1 的量词与 $\in$，与纯算术写法的等价见第 10 节第 6 条。先前草稿写的是 $\forall n\,(\mathrm{Lv}_0(n,0)\to R_\psi(n))$，含 $n=0$；这里照书写成 $m\ge1$。两者在 $\mathcal T$ 中等价，因为 $R(0)$ 可证（$E(0)=0$，$l=1$）。

**Lean 一侧**（全部结构递归，未编译）：

```lean
-- 未编译
def cnd : Bool → Nat → Nat → Nat | true, x, _ => x | false, _, y => y
def band : Bool → Bool → Bool | true, b => b | false, _ => false
def bor : Bool → Bool → Bool | true, _ => true | false, b => b
def isZero : Nat → Bool | 0 => true | Nat.succ _ => false
def eqb : Nat → Nat → Bool
  | 0, 0 => true | 0, Nat.succ _ => false | Nat.succ _, 0 => false
  | Nat.succ a, Nat.succ b => eqb a b
def leb : Nat → Nat → Bool
  | 0, _ => true | Nat.succ _, 0 => false | Nat.succ a, Nat.succ b => leb a b
def anyUpTo (P : Nat → Bool) : Nat → Bool          -- ∃ l ≤ n, P l
  | 0 => P 0 | Nat.succ n => bor (anyUpTo P n) (P (Nat.succ n))
def allUpTo (P : Nat → Bool) : Nat → Bool          -- ∀ j ≤ n, P j
  | 0 => P 0 | Nat.succ n => band (allUpTo P n) (P (Nat.succ n))
def dvdb (j l : Nat) : Bool := anyUpTo (fun q => eqb (q * j) l) l

def pr (a b : Nat) : Nat := (a + b) * (a + b) + a
def pw (a : Nat) : Nat → Nat | 0 => 1 | Nat.succ k => pw a k * a
def fact : Nat → Nat | 0 => 1 | Nat.succ k => fact k * Nat.succ k
-- rhsA e n = Σ_{j ≤ n} e^j · n!/j!，不用除法
def rhsA (e : Nat) : Nat → Nat
  | 0 => 1 | Nat.succ n => Nat.succ n * rhsA e n + pw e (Nat.succ n)
def isq : Nat → Nat                                 -- ⌊√k⌋，逐步加一
  | 0 => 0
  | Nat.succ k => cnd (leb (Nat.succ (isq k) * Nat.succ (isq k)) (Nat.succ k)) (Nat.succ (isq k)) (isq k)
def bl : Nat → Nat                                  -- 二进制位数
  | 0 => 0
  | Nat.succ k => cnd (leb (pw 2 (bl k)) (Nat.succ k)) (Nat.succ (bl k)) (bl k)

def core (m : Nat) : Bool :=
  let e := m + isq m * (bl m * bl m)
  let f := fact (e + e)
  let r := rhsA e (e + e)
  anyUpTo (fun l => band (leb 1 l)
            (band (allUpTo (fun j => bor (isZero j) (dvdb j l)) m) (leb (f * l) r))) r

def Rψ : Nat → Bool | 0 => true | Nat.succ m => core (Nat.succ m)
```

每个递归函数的后继方程都是定义等式，例如 `pw a (u+1) ≡ pw a u * a`、`isq (u+1) ≡ cnd (leb ((isq u)+1)*((isq u)+1) (u+1)) …`。下文的模板只用这些方程（作为 `rfl` 证明的假设 `hG`）。

### 9.2 与书中 $R_\psi$ 的对应（初等算术，不属于 M2）

书（附录 C.13.1 第 7–17 行）：对正整数 $m$，$b(m)$ 是二进制位数，$E(m)=m+\lfloor\sqrt m\rfloor\,b(m)^2$，
$$R_\psi(m):\quad(2E)!\cdot\operatorname{lcm}(1,\dots,m)\le\sum_{j=0}^{2E}E^j\frac{(2E)!}{j!}.$$

下列事实都是对自然数的初等论证〔推导〕：
1. **`isq k = ⌊√k⌋`。** 对 $k$ 归纳证明不变式 $s^2\le k<(s+1)^2$，$s=$ `isq k`。$k=0$ 显然。设对 $k$ 成立，则 $(s+1)^2\ge k+1$。若 $(s+1)^2\le k+1$，则 $(s+1)^2=k+1<(s+2)^2$，新值 $s+1$ 满足不变式；否则 $s^2\le k<k+1<(s+1)^2$，新值 $s$ 满足。
2. **`bl k` 是满足 $k<2^t$ 的最小 $t$，即 $k\ge1$ 时的二进制位数。** 不变式：$k<2^t$，且 $t=0$ 或 $2^{t-1}\le k$，$t=$ `bl k`。由 $k<2^t$ 得 $2^t\ge k+1$。若 $2^t\le k+1$，则 $2^t=k+1$，新值 $t+1$ 满足 $k+1<2^{t+1}$ 与 $2^t\le k+1$；否则 $k+1<2^t$，旧值仍满足。$k$ 有 $t$ 位当且仅当 $2^{t-1}\le k<2^t$。
3. **`rhsA e n` $=\sum_{j=0}^{n}e^j\,n!/j!$。** $n=0$ 两边都是 $1$。$\sum_{j\le n+1}e^j\frac{(n+1)!}{j!}=(n+1)\sum_{j\le n}e^j\frac{n!}{j!}+e^{n+1}$。`pw e 0 = 1`，所以 $0^0=1$，与书一致。
4. **公倍数写法。** 把 $\operatorname{lcm}(1,\dots,m)$ 定义为最小的正公倍数 $L$。设 $f=(2E)!\ge1$，$r$ 是右端。若有正公倍数 $l$ 使 $fl\le r$，则 $L\le l$，$fL\le fl\le r$；反过来 $L$ 本身就是正公倍数。所以 $R_\psi(m)$ 等价于“存在正公倍数 $l$ 使 $fl\le r$”。又因 $f\ge1$，这样的 $l$ 满足 $l\le fl\le r$，所以把搜索限在 $l\le r$ 不丢解。若 $\operatorname{lcm}$ 用 $\gcd$ 递推定义，还要用“它是最小正公倍数”这一标准事实。
5. 由 1–4，对每个 $m\ge1$，`Rψ m = true` 当且仅当书中的 $R_\psi(m)$。
6. **量词范围。** 书对正整数 $m$ 量化，Lean 目标 `∀ m` 含 $0$。本文取 `Rψ 0 := true`，所以 `∀ m, Rψ m = true` 恰好等价于对 $m\ge1$ 的陈述。也可以直接取 `Rψ := core`：`core 0 = true` 由 `rfl`（内核求值）成立，因为 `isq 0 = bl 0 = 0`，$e=0$，$f=r=1$，$l=1$ 满足条件（公倍数条件对空范围成立，相当于空的最小公倍数为 $1$；`pw e 0 = 1` 相当于 $0^0=1$）〔推导〕。这时第 8 节 `final` 的 $0$ 情形照样是 `rfl`。

程序核对〔精确〕：`check/check_defs.py` 把第 9.1 节的递归式逐条照抄成 Python（只用标准库），对 $0\le k\le200000$ 核对 `isq k` $=\lfloor\sqrt k\rfloor$、`bl k` 等于 $k$ 的二进制位数，对 $0\le e\le40$、$0\le n\le80$ 核对 `rhsA e n` $=\sum_{j\le n}e^j\,n!/j!$，全部一致；并按定义穷举算得 `core 0 = core 1 = true`（$m=1$ 时 $e=2$，$f=24$，$r=168$）。输出在 `check/check_defs.out`。这只核对定义的取值，不替代第 1–4 条的证明，也不是 L0 中的证明。

这一等价是普通数学里的证明，没有在 L0 中写出。M2 不需要它：它只说明 `Rψ` 确实是书里的谓词。若要换用另一个 Lean 定义 `Rψ'`，有两种办法：在 L0 中证明 `∀ m, Rψ' m = Rψ m`〔未证〕；或者对 `Rψ'` 照第 9.5 节的模板写出对应的 $\Phi'$，这时需要的前提是 $\mathcal T\vdash\Phi'$，可由 $\mathcal T\vdash\Phi$ 与 $\mathcal T\vdash\Phi\leftrightarrow\Phi'$ 得到，后者是 $\mathcal T$ 内的初等算术〔推导，概要〕。

### 9.3 所需的 `Nat` 引理与零公理理由

**为什么不用公理。** 下表每条引理的证明项只由这些成分组成：`Nat.rec`／`Nat.casesOn` 到 `Prop`（归纳与分情形）、`Bool.casesOn`、`Eq.refl`、`congrArg`、`Eq.symm`、`Eq.trans`、`Eq.subst`、`And`／`Or`／`Exists` 的引入与到 `Prop` 的消去、`False.elim`、L1 的判别式 `isSucc`、`isTrue`。其中没有 `propext`、`Quot.sound`、`Classical.choice`，也不用 `funext`（`funext` 在 Lean 4 中由 `Quot.sound` 证明〔只凭记忆〕）。写法上只用 `intro`、`exact`、`apply`、`cases`、`induction`、`subst`、`rfl`、`constructor`、`refine`、`show`，以及以 `Eq` 引理为参数的 `rw` 或 `calc`；不用 `simp`、`omega`、`decide`、`by_cases`、`split`、对 `↔` 的 `rw`。核心库里的同名引理（`Nat.add_comm` 等）的证明可能经过 `simp`、`omega` 而带上 `propext`〔只凭记忆〕，所以就地重证，不直接引用；编译后用 `#print axioms` 检查。

序记号：Lean 一侧 `a ≤ b` 一律指 `∃ d, a + d = b`（自己的定义，不用核心库的 `Nat.le`）。

| 编号 | 陈述 | 证明路线 |
| --- | --- | --- |
| N1 | `n + 0 = n`；`n + succ m = succ (n + m)` | `rfl`（DF10） |
| N2 | `0 + n = n` | 对 `n` 归纳；后继用 `congrArg succ` |
| N3 | `succ n + m = succ (n + m)` | 对 `m` 归纳 |
| N4 | `n + m = m + n` | 对 `m` 归纳，用 N2、N3 |
| N5 | `(n + m) + k = n + (m + k)` | 对 `k` 归纳 |
| N6 | `n + m = n + k → m = k` | 对 `n` 归纳；`0` 用 N2，后继用 N3 与 `succ_inj` |
| N7 | `n + m = 0 → n = 0 ∧ m = 0` | 对 `m` 分情形；后继情形 `succ _ = 0` 由 `succ_ne_zero` 矛盾 |
| N8 | `n * 0 = 0`；`n * succ m = n * m + n` | `rfl`（DF10） |
| N9 | `0 * n = 0` | 对 `n` 归纳 |
| N10 | `succ n * m = n * m + m` | 对 `m` 归纳，用 N3–N5 |
| N11 | `n * m = m * n` | 对 `m` 归纳，用 N9、N10 |
| N12 | `n * (m + k) = n * m + n * k`；`(n + m) * k = n * k + m * k` | 对 `k` 归纳用 N5；第二式由 N11 |
| O1 | `n ≤ n`；`n ≤ n + k`；`1 ≤ succ j` | 取 `d = 0`；取 `d = k`；取 `d = j`，用 N3、N2 |
| O2 | `n ≤ m → m ≤ k → n ≤ k` | N5 |
| O3 | `n ≤ m → n ≤ succ m` | N1 |
| O4 | `n ≤ succ m → n ≤ m ∨ n = succ m` | 对 `d` 分情形，后继用 N1 与 `succ_inj` |
| O5 | `n ≤ 0 → n = 0` | N7 |
| O6 | `¬ succ n ≤ n` | `succ n + d = n` 经 N3、N4、N5 化为 `n + succ d = n + 0`，由 N6 得 `succ d = 0` |
| O7 | `succ a ≤ b ∨ a = b ∨ succ b ≤ a`（三分） | 对 `a` 归纳、对 `b` 分情形；后继情形把归纳假设的三支各套一个 `succ`（N3） |
| O8 | `a ≤ b → a * a ≤ b * b` | `b = a + d`，用 N12 展开 |
| O9 | `a ≤ s → succ (s * s + a) ≤ succ s * succ s` | `succ s * succ s = s*s + s + s + 1`（N8、N10）；`a + d = s` 时取差 `d + s` |
| O10 | `1 ≤ f → l ≤ f * l`；`1 ≤ j → q ≤ q * j` | `f = succ f'` 用 N10、N4；`j = succ j'` 用 N8、N4 |
| P1 | `pr a b = pr a' b' → a = a' ∧ b = b'` | 见下 |
| B1 | `b = true ∨ b = false`；`band x y = true ↔ x = true ∧ y = true`；`bor x y = true ↔ x = true ∨ y = true`；`cnd_true`、`cnd_false`；`1 ≤ j → isZero j = false` | 对 `Bool`／`Nat` 分情形 |
| S1 | `leb a b = true ↔ a ≤ b` | 对 `a` 归纳并对 `b` 分情形；用 N2、N3、`succ_inj`、`succ_ne_zero`、`false_ne_true` |
| S2 | `eqb a b = true ↔ a = b` | 同 S1 |
| S3 | `anyUpTo P n = true ↔ ∃ l, l ≤ n ∧ P l = true` | 对 `n` 归纳；用 B1、O1、O3、O4、O5 |
| S4 | `allUpTo P n = true ↔ ∀ j, j ≤ n → P j = true` | 同 S3 |
| S5 | `1 ≤ j → (dvdb j l = true ↔ ∃ q, q * j = l)` | S3、S2；反方向要 `q ≤ l`，由 O10 |
| S6 | `1 ≤ fact n` | 对 `n` 归纳；`fact (n+1) ≡ fact n * n + fact n`，用 O1、O2、N4 |

**P1 的证明**〔推导〕。设 $s=a+b$，$s'=a'+b'$，$s^2+a=s'^2+a'$。由 O1，$a\le s$、$a'\le s'$。由 O7 三分。若 $s+1\le s'$：由 O8，$(s+1)^2\le s'^2$；由 O1，$s'^2\le s'^2+a'=s^2+a$；由 O9，$s^2+a+1\le(s+1)^2$。由 O2 得 $s^2+a+1\le s^2+a$，与 O6 矛盾。$s'+1\le s$ 对称。所以 $s=s'$。于是 $s^2+a=s^2+a'$，由 N6 得 $a=a'$；再由 $a+b=a+b'$ 与 N6 得 $b=b'$。

### 9.4 L0 中的翻译工具

```lean
-- 未编译
def LeStar (x y : D) : Prop := ¬ ∀ d, SD d → ¬ (Lv0 d zeroD ∧ eqv (addD x d) y)      -- (x ≤ y)*
theorem le_repr {x y : D} (hy : IsNat y) : LeStar x y ↔ leb (toNat x) (toNat y) = true :=
  ⟨fun h => stab_of_em (boolEM _ true) (fun nb => h (fun d _ ⟨_, e⟩ =>
      nb ((S1 _ _).2 ⟨toNat d, (eqv_nat_iff rfl hy).1 e⟩))),
   fun hb f => match (S1 _ _).1 hb with
     | ⟨d, hd⟩ => f (natD d) trivial ⟨⟨rfl, rfl⟩, (eqv_nat_iff rfl hy).2 hd⟩⟩

def DvdStar (j l : D) : Prop := ¬ ∀ q, SD q → ¬ (Lv0 q zeroD ∧ eqv (mulD q j) l)      -- (∃ⁿq q·j = l)*
theorem dvd_repr {j l : D} (hl : IsNat l) (hj : 1 ≤ toNat j) :
    DvdStar j l ↔ dvdb (toNat j) (toNat l) = true :=
  ⟨fun h => stab_of_em (boolEM _ true) (fun nb => h (fun q _ ⟨_, e⟩ =>
      nb ((S5 hj).2 ⟨toNat q, (eqv_nat_iff rfl hl).1 e⟩))),
   fun hb f => match (S5 hj).1 hb with
     | ⟨q, hq⟩ => f (natD q) trivial ⟨⟨rfl, rfl⟩, (eqv_nat_iff rfl hl).2 hq⟩⟩

-- 层 1 的特殊对象：一个函数 G 的图像，套上 ¬¬ 使它自动稳定
def X0 (G : Nat → Nat) : D := ⟨(false, Nat.succ 0), fun c => ¬¬ ∃ u, c = pr u (G u)⟩
theorem X0_SD (G : Nat → Nat) : SD (X0 G) :=
  ⟨fun _ _ => trivial,                                  -- 子句 1：层 0 的 S 是 True
   fun _ _ n4 n => n4 (fun n2 => n2 n),                  -- 子句 2：¬¬¬¬Q → ¬¬Q
   fun x y _ _ (e : x = y) px => e ▸ px⟩                 -- 子句 3：层 0 的 E 是 Lean 的 =
theorem mem_X0 (G : Nat → Nat) (c : Nat) : mem (natD c) (X0 G) ↔ ¬¬ ∃ u, c = pr u (G u) :=
  ⟨fun ⟨h, p⟩ => (trTy_self h c) ▸ p, fun p => ⟨rfl, p⟩⟩
```

`le_repr` 只要求右边是自然数：`addD x d` 总是自然数（DF6）。由 DF6，项 $\pi(u,v)$ 的译式对**任意** `u v : D` 都定义等于 `natD (pr (toNat u) (toNat v))`。

### 9.5 通用模板

```lean
-- 未编译
-- Gr(k, y) 的译式定义等于 GrL g0 Step* (toNat ⟦k⟧) (toNat ⟦y⟧)（DF6）
def GrL (g0 : Nat) (StepF : D → Prop) (a b : Nat) : Prop :=
  ∀ X : D, SD X → Lv0 X (succD zeroD) → mem (natD (pr 0 g0)) X → StepF X → mem (natD (pr a b)) X

theorem template (G : Nat → Nat) (H : Nat → Nat → Nat)
    (hG : ∀ u, G (Nat.succ u) = H u (G u)) (StepF : D → Prop)
    (elim : ∀ X, StepF X → ∀ u v, mem (natD (pr u v)) X → mem (natD (pr (Nat.succ u) (H u v))) X)
    (intro : StepF (X0 G)) :
    ∀ a b, GrL (G 0) StepF a b ↔ b = G a := by
  intro a b
  constructor
  · intro hgr                                            -- 正方向：代入 X0 G
    have p := (mem_X0 G _).1
      (hgr (X0 G) (X0_SD G) ⟨rfl, rfl⟩ ((mem_X0 G _).2 (fun n => n ⟨0, rfl⟩)) intro)
    exact stab_of_em (natEM b (G a)) (fun nb => p (fun ⟨u, e⟩ =>
      match P1 e with | ⟨h1, h2⟩ => nb (h1.symm ▸ h2)))   -- a = u，b = G u
  · intro hb; cases hb                                   -- 反方向：b := G a，对 a 归纳
    intro X _ _ h0 hs
    induction a with
    | zero => exact h0
    | succ u ih => exact (hG u).symm ▸ elim X hs u (G u) ih

theorem push (G : Nat → Nat) (H : Nat → Nat → Nat) (hG : ∀ u, G (Nat.succ u) = H u (G u))
    (u v : Nat) (p : ¬¬ ∃ w, pr u v = pr w (G w)) :
    ¬¬ ∃ w, pr (Nat.succ u) (H u v) = pr w (G w) :=
  fun n => p (fun ⟨w, e⟩ => match P1 e with
    | ⟨h1, h2⟩ => by
        cases h1; cases h2
        exact n ⟨Nat.succ u, congrArg (pr (Nat.succ u)) (hG u).symm⟩)

theorem push_cond (G : Nat → Nat) (c : Nat → Nat → Bool) (A B : Nat → Nat → Nat)
    (hG : ∀ u, G (Nat.succ u) = cnd (c u (G u)) (A u (G u)) (B u (G u)))
    (u v : Nat) (p : ¬¬ ∃ w, pr u v = pr w (G w)) :
    (c u v = true  → ¬¬ ∃ w, pr (Nat.succ u) (A u v) = pr w (G w)) ∧
    (c u v = false → ¬¬ ∃ w, pr (Nat.succ u) (B u v) = pr w (G w)) :=
  ⟨fun hc n => p (fun ⟨w, e⟩ => match P1 e with
     | ⟨h1, h2⟩ => by
         cases h1; cases h2
         exact n ⟨Nat.succ u, congrArg (pr (Nat.succ u)) ((hG u).trans (cnd_true hc)).symm⟩),
   fun hc n => p (fun ⟨w, e⟩ => match P1 e with
     | ⟨h1, h2⟩ => by
         cases h1; cases h2
         exact n ⟨Nat.succ u, congrArg (pr (Nat.succ u)) ((hG u).trans (cnd_false hc)).symm⟩)⟩
```

**正方向为什么成立。** 公式 $\mathrm{Gr}(k,y)$ 说 $\pi(k,y)$ 属于每个含初值、对步骤封闭的层 1 集合。在 L0 里直接给出一个这样的集合 `X0 G`：它的成员恰是 `G` 的图像上的配对（外面套 $\neg\neg$）。`X0 G` 在 `SD` 中：子句 2 是 $\neg\neg$ 的稳定性，子句 3 是 `Eq.subst`。它含初值（`u := 0`），对步骤封闭（`intro`，由 `push` 或 `push_cond` 给出）。于是 $\pi(k,y)$ 在其中，$\neg\neg\exists u\,(\pi(k,y)=\pi(u,G\,u))$；由配对单射 P1 得 $\neg\neg(y=G\,k)$，再由 `natEM` 去掉 $\neg\neg$。这里不需要 $\mathcal T$ 的概括公理：`X0 G` 是 L0 的项。

**反方向为什么成立。** 对任意满足前提的 `X`，对 `k` 归纳（动机在 `Prop`）：初值由前提，后继由 `elim`。

### 9.6 五个实例

记 `u' := toNat u` 等。每个实例的 `StepF` 是对应 $\mathrm{Step}(X)$ 的译式，由 DF6 化简成下面的样子（定义等式）。

**幂** `pw`，参数 `a : D`，`G := pw (toNat a)`，`H u v := v * toNat a`，`hG := fun _ => rfl`：
```lean
-- 未编译
def StepPw (a X : D) : Prop :=
  ∀ u, SD u → Lv0 u zeroD → ∀ v, SD v → Lv0 v zeroD →
    mem (natD (pr (toNat u) (toNat v))) X → mem (natD (pr (Nat.succ (toNat u)) (toNat v * toNat a))) X
theorem pw_repr (a : D) : ∀ k y, GrL 1 (StepPw a) k y ↔ y = pw (toNat a) k :=
  template (pw (toNat a)) (fun _ v => v * toNat a) (fun _ => rfl) (StepPw a)
    (fun X hs u v hm => hs (natD u) trivial ⟨rfl, rfl⟩ (natD v) trivial ⟨rfl, rfl⟩ hm)      -- elim
    (fun u _ _ v _ _ hm => (mem_X0 _ _).2                                                    -- intro
      (push (pw (toNat a)) (fun _ v => v * toNat a) (fun _ => rfl) _ _ ((mem_X0 _ _).1 hm)))
-- GrL 1 与模板里的 GrL (G 0) 定义相等：pw (toNat a) 0 ≡ 1
```

**阶乘** `fact`：`H u v := v * Nat.succ u`，`StepFact X` 把结论换成 `mem (natD (pr (succ u') (v' * succ u'))) X`，elim、intro 与幂相同。

**有限和** `rhsA`，参数 `e : D`，`G := rhsA (toNat e)`，`H u v := succ u * v + pw (toNat e) (succ u)`：
- `StepA e X`：对 `u v z`（都带 `SD`、`Lv0 · zeroD`），`mem (natD (pr u' v')) X → GrL 1 (StepPw e) (succ u') (toNat z) → mem (natD (pr (succ u') (succ u' * v' + toNat z))) X`。
- elim：取 `z := natD (pw (toNat e) (succ u))`，第二个前提由 `(pw_repr e _ _).2 rfl`。
- intro：由第二个前提与 `pw_repr`（正方向）得 `toNat z = pw (toNat e) (succ u')`；对 `push` 的结论沿这个等式改写（`Eq.subst`），再用 `mem_X0`。

**平方根取整** `isq`，`G := isq`，`c u v := leb (succ v * succ v) (succ u)`，`A u v := succ v`，`B u v := v`，`hG := fun _ => rfl`：
- `StepIsq X`：对 `u v`，`mem (natD (pr u' v')) X → (LeStar (mulD (succD v) (succD v)) (succD u) → mem (natD (pr (succ u') (succ v'))) X) ∧ (¬ LeStar … → mem (natD (pr (succ u') v')) X)`。
- `H u v := cnd (c u v) (A u v) (B u v)`。
- elim：对 `c u v` 分情形（B1）。为 `true` 时由 `le_repr` 反方向得 `LeStar …`，取第一支，再用 `cnd_true` 把 `H u v` 改写成 `succ v`；为 `false` 时，`LeStar …` 会由 `le_repr` 推出 `c u v = true`，与 `false_ne_true` 矛盾，所以取第二支，再用 `cnd_false`。
- intro：`push_cond` 的两支；第一支的前提 `c u v = true` 由 `le_repr` 正方向，第二支的前提 `c u v = false` 由 B1 与 `le_repr` 反方向。
- `le_repr` 的右边 `succD u` 是自然数（DF6）。

**位长** `bl`，`G := bl`，`c u v := leb (pw 2 v) (succ u)`，其余同 `isq`：
- `StepBl X`：对 `u v z`，`mem (natD (pr u' v')) X → GrL 1 (StepPw (natD 2)) v' (toNat z) → (LeStar z (succD u) → …(succ v')…) ∧ (¬ LeStar z (succD u) → …v'…)`。项 $2$ 的译式 `succD (succD zeroD) ≡ natD 2`。
- elim：取 `z := natD (pw 2 v)`，图像前提由 `pw_repr` 反方向；条件同 `isq`。
- intro：由 `pw_repr` 正方向得 `toNat z = pw 2 v'`，于是 `LeStar z (succD u) ↔ c u' v' = true`（`le_repr` 加改写），再用 `push_cond`。

每个实例由 `template` 得到 `GrL … a b ↔ b = G a`〔推导〕。

### 9.7 公倍数与 $R$

```lean
-- 未编译
def CMStar (m l : D) : Prop :=        -- CM(m, l) 的译式
  ∀ j, SD j → Lv0 j zeroD → LeStar (succD zeroD) j → LeStar j m → DvdStar j l
def cmb (m l : Nat) : Bool := allUpTo (fun j => bor (isZero j) (dvdb j l)) m
theorem cm_repr (m : Nat) {l : D} (hl : IsNat l) : CMStar (natD m) l ↔ cmb m (toNat l) = true
```

`cm_repr` 的证明〔推导〕：
- 正方向。由 S4 反方向，要对每个 `j ≤ m` 证明 `bor (isZero j) (dvdb j l') = true`，`l' := toNat l`。`j = 0` 时 `isZero 0 ≡ true`，`bor true _ ≡ true`。`j = succ j'` 时 `bor false x ≡ x`，要证 `dvdb (succ j') l' = true`。把 `CMStar` 用在 `natD (succ j')`：`SD`、`Lv0` 平凡；`LeStar (succD zeroD) (natD (succ j'))` 由 `le_repr`，因为 `leb 1 (succ j') ≡ true`；`LeStar (natD (succ j')) (natD m)` 由 `le_repr` 与 S1。得到 `DvdStar`，再由 `dvd_repr`（`1 ≤ succ j'`）。
- 反方向。给定 `j` 满足 `SD`、`Lv0 j zeroD`（于是 `IsNat j`）、`LeStar (succD zeroD) j`、`LeStar j (natD m)`。由 `le_repr` 得 `leb 1 j' = true`、`leb j' m = true`，由 S1 得 `1 ≤ j'`、`j' ≤ m`。由 S4 正方向得 `bor (isZero j') (dvdb j' l') = true`；由 B1，`isZero j' = false`，所以 `dvdb j' l' = true`；由 `dvd_repr` 得 `DvdStar j l`。

**$R$ 的译式。** 记 `ehat m i b := addD m (mulD i (mulD b b))`，它定义等于 `natD (toNat m + toNat i * (toNat b * toNat b))`。

```lean
-- 未编译
def Psi (m i b f r l : D) : Prop :=
  GrL 0 StepIsq (toNat m) (toNat i) ∧ GrL 0 StepBl (toNat m) (toNat b) ∧
  GrL 1 StepFact (toNat (addD (ehat m i b) (ehat m i b))) (toNat f) ∧
  GrL 1 (StepA (ehat m i b)) (toNat (addD (ehat m i b) (ehat m i b))) (toNat r) ∧
  LeStar (succD zeroD) l ∧ CMStar m l ∧ LeStar (mulD f l) r
def RStar (m : D) : Prop :=           -- R(m)*
  ¬ ∀ i, SD i → ¬ (Lv0 i zeroD ∧ ¬ ∀ b, SD b → ¬ (Lv0 b zeroD ∧
  ¬ ∀ f, SD f → ¬ (Lv0 f zeroD ∧ ¬ ∀ r, SD r → ¬ (Lv0 r zeroD ∧
  ¬ ∀ l, SD l → ¬ (Lv0 l zeroD ∧ Psi m i b f r l)))))
def ΦStar : Prop := ∀ m, SD m → Lv0 m zeroD → LeStar (succD zeroD) m → RStar m
theorem R_fwd (m : Nat) : RStar (natD m) → core m = true
theorem R_bwd (m : Nat) : core m = true → RStar (natD m)
```

**存在消去引理**〔推导〕。若 `Q` 稳定，则 `RStar m → (∀ i b f r l，各自 SD 且 Lv0 · zeroD，Psi m i b f r l → Q) → Q`。证明：假设 `¬Q`，逐层证明 `RStar m` 里被否定的全称命题。在最内层，给定 `l` 与 `⟨_, ψ⟩`，由假设得 `Q`，与 `¬Q` 矛盾。于是得到 `¬¬Q`，再由稳定性得 `Q`。存在引入是它的直接对偶：给出五个见证，各层依次应用被否定的全称命题即可。

**`R_fwd` 的证明**〔推导〕。`Q := (core m = true)`，由 `boolEM` 稳定。给定自然数见证 `i b f r l`（`IsNat` 来自 `Lv0 · zeroD`）与 `Psi (natD m) i b f r l`：
1. `isq` 实例：`toNat i = isq m`。`bl` 实例：`toNat b = bl m`。
2. 令 `e := m + isq m * (bl m * bl m)`。由 1 与 `congrArg`，`toNat (ehat (natD m) i b) = e`。
3. `fact` 实例：`toNat f = fact (e + e)`。`rhsA` 实例（参数 `ehat …`，`G := rhsA e`，由 2 改写）：`toNat r = rhsA e (e + e)`。
4. `le_repr`：`leb 1 (toNat l) = true`，以及 `leb (toNat f * toNat l) (toNat r) = true`，由 3 改写成 `leb (fact (e+e) * l') (rhsA e (e+e)) = true`，`l' := toNat l`。
5. `cm_repr`：`cmb m l' = true`。
6. 由 S1、S6、O10、O2：`l' ≤ fact (e+e) * l' ≤ rhsA e (e+e)`。
7. 由 4、5 与 B1：`band (leb 1 l') (band (cmb m l') (leb (fact (e+e) * l') (rhsA e (e+e)))) = true`。
8. 由 6、7 与 S3 反方向：`anyUpTo (…) (rhsA e (e+e)) = true`，它定义等于 `core m`（展开 `let`）。

**`R_bwd` 的证明**〔推导〕。由 S3 正方向得 `l ≤ rhsA e (e+e)` 与布尔合取为真，由 B1 拆成三条。取见证 `natD (isq m)`、`natD (bl m)`、`natD (fact (e+e))`、`natD (rhsA e (e+e))`、`natD l`，各条 `Psi` 分别由五个实例的反方向、`le_repr` 反方向与 `cm_repr` 反方向给出。这里 `ehat (natD m) (natD (isq m)) (natD (bl m))` 定义等于 `natD e`。

**结论：** 在 L0 中，对每个 `m : Nat`，`RStar (natD m) ↔ core m = true`。第 8 节用的是正方向。

## 10. 结论的含义与元理论

1. **只给出存在。** M2 的结论依赖一个具体的推导 $d$：闭项是 `final (soundness d)`。现在没有人有 $\mathcal T\vdash\Phi$ 的推导，所以 M2 不产生任何冻结声明，也不说明 $\Phi$ 为真。由闭项推出“$\Phi$ 在自然数中为真”还要用零公理 Lean 的可靠性。先前草稿说 M2 的项“只用 Π、λ、`Prop`、`Nat`、`Σ`、`Eq`”；本文的项还用到 `Bool`、`Prod`、`And`、`Or`、`Exists`、`Iff`、`True`、`False`、结构体 `SE`（可以换成 `Prod`），以及 `Nat`、`Bool`、`Prod` 到 `Type` 的大消去。这些都是 Lean 的归纳类型，不是公理〔推导〕；它们在 Carneiro 所描述的类型论之内〔只凭记忆〕。
2. **变换是原始递归的。** $d\mapsto$ `soundness d` 对 $d$ 结构递归：每条公理与规则套一个固定模板（第 6、7 节），模板中的可变部分是引理 A、B、D 的实例，由对公式或项的结构递归生成（第 5 节）。用 `let`（或 β 约式）共享对前面各行的引用，每一行只构造一次。实例大小与公式大小成线性（第 5.6 节），所以 `soundness d` 的大小是 $O(\lvert d\rvert^2)$。`final` 与第 9 节的可表示性部分是与 $d$ 无关的固定闭项。变换是多项式时间的，当然是原始递归的〔推导〕。
3. **M2 本身可以在 PRA 中证明**〔推导，概要〕。把 M2 写成：对一切 $d$，若 $d$ 是 $\Phi$ 的推导，则 $D(d)$ 是“`final (soundness d)` 具有类型 `∀ m, Rψ m = true`”的类型推导。$D(d)$ 由 $d$ 原始递归地构造：每一步定义等式检查都可以写成显式的 δ、β、ι、投影与证明无关性步骤的序列，而本文用到的每个定义等式（第 2.2 节的 DF1–DF10 与各处的展开）都只需展开固定个数的定义。于是 M2 是关于原始递归谓词的全称命题，证明是对 $d$ 与对公式的归纳，归纳对象都是原始递归谓词，PRA 就够。所有涉及的函数都有多项式界，EFA（$\mathrm{I}\Delta_0+\exp$）很可能也够〔推断〕。
4. **与 Lean 实际内核的关系。** 上面说的是类型论中的可类型性。Lean 4 内核的定义等式检查算法是否接受这些项，是另一个实际问题〔推断〕：内核的检查对理论中的定义等式不完全〔只凭记忆〕。本文避开了最可能出问题的地方：自环搬运（两端都是具体指标的 `Eq.rec`）不靠定义等式消去，而用 L3 这条显式等式改写。最终要编译确认。
5. **建议的机械化路线。** 用深嵌入：在 L0 中定义 `inductive Form`、`inductive Prov : Form → Prop`（$\mathcal T$ 的推导，概括与归纳作为模式），以及 `interp : Form → (Nat → D) → Prop`（对 `Form` 结构递归，量词跑遍 `D` 并带 `SD`）。引理 A、B、C、D 与定理 S 都变成单条 L0 定理（对 `Form` 或 `Prov` 归纳）。这样 M2 的核心可以一次编译、一次 `#print axioms`，不必逐个推导地检查元层构造。
6. **与 M1 的接口。** $\Phi$ 含层 1 量词（图像公式），不是狭义的算术句。若 M1 只对算术句陈述，需要 $\mathcal T\vdash\Phi\leftrightarrow\Phi_{\mathrm{ar}}$，其中 $\Phi_{\mathrm{ar}}$ 用序列编码写出同一谓词。$\mathcal T$ 能证明每个 $\mathrm{Gr}$ 是函数图像（用层 1 的非直谓概括），并且包含相对化到 $\mathrm{Nat}$ 的 PA，所以这条等价是 $\mathcal T$ 内的初等算术〔推导，概要〕。这一条不影响 M2。

## 11. 问题清单与没做成的部分

**发现的问题**
1. 先前草稿的公理有两处必要修正：(T5) 要排除 $X$ 在 $\varphi$ 中自由出现（C2），(T7) 要相对化到自然数（C5）。字面读法下系统不一致，相应公理的译式在 L0 中可以反驳。例如对 (T7) 取 $\varphi(n):\equiv\mathrm{Nat}(n)$，其译式会推出 `∀ n, SD n → IsNat n`，而 `compN 0 (fun _ => True)` 是 `SD` 中的非自然数。M2 的最接近可证版本就是本文对修正后 $\mathcal T$ 的版本。
2. 先前草稿写的 Lean 对应 $\iota(k,x)\mapsto$ `⟨(1,0), ⟨k, x⟩⟩` 不良类型（C7）；本文的 `iotaD` 不看 $k$，避免了沿 $k$ 的搬运。
3. 其余是消歧（C1、C3、C4、C6、C8），不改变系统的意图。

**没做成或只到概要的**
1. 没有编译任何 Lean 代码，没有运行 `#print axioms`。写作环境没有 Lean。
2. 第 9.3 节的 `Nat` 引理只给证明路线〔推导，概要〕，P1 与几条规格引理写得较细。
3. 第 9.2 节 `Rψ` 与书中 $R_\psi$ 的对应是普通数学证明，没有写成 L0 证明。M2 不需要它。另一个 Lean 定义 `Rψ'` 要配一条 L0 中的 `∀ m, Rψ' m = Rψ m`〔未证〕。
4. 依赖的 Lean 内核规则〔只凭记忆〕：定义的证明无关性（只在 L3，另有已写出的 Hedberg 路线可以代替）、`Nat.rec`／结构递归的 ι 归约对变量后继成立、`Nat` 字面量与 `Nat.succ` 定义等同、核心库 `Nat.add`／`Nat.mul` 对第二个参数递归（DF10，可用自定义的 `add`、`mul` 代替）。
5. 演算转换（自然演绎等换成第 1.2 节的演算）是标准事实〔只凭记忆〕，本文没有证明。
6. 第 10 节第 3 条的 PRA 论证只到概要；EFA 只是推断。
7. 与 M1 的接口（第 10 节第 6 条）只到概要。
