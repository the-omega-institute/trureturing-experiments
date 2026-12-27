# 哪些 Lean 证明能写进两座类型塔加选择：带级演算、解释与可靠性

给一份只用 `propext`、`Quot.sound`、`Classical.choice` 三条公理的 Lean 4 证明，问它能不能改写成两座类型塔加选择 $\mathcal T(\prec)+\mathrm{AC}^+$ 里的推导。本文把这个问题化成一组可以逐条检查的条件，并证明满足条件就能改写。

全文是手工推导，有两位读者：作者，和一位以找错为目的读了三轮的独立复核者（第 13.3 节）。没有形式化，没有运行 Lean，没有打开任何文献原文。关于 Lean 4 核与常用库的事实都凭记忆写出，用到处标 〔只凭记忆〕。**没有任何一份真实的 Lean 证明过了这套检查。**

引用的说明都在同一目录：
- **解释说明**：[零公理解释](rh-sentence-zero-axiom-interpretation.md)。理论 $\mathcal T$ 的公理 (T0)–(T7)、句子 $\Phi$、Lean 定义 `Rψ`、定理 M2。
- **选择说明**：[选择消去](rh-sentence-choice-elimination.md)。$\mathcal T(\prec)+\mathrm{AC}^+$、只留第二座塔前几层的 $\mathcal T_n(\prec)+\mathrm{AC}^+_n$、定理 A、定理 B、定理 M1。
- **选择复核**：[选择消去的独立复核](rh-sentence-choice-elimination-review.md)。攻击 3 的矩形引理、攻击 8。
- **接口说明**：[算术接口](rh-sentence-arithmetic-interface.md)。$\mathcal T\vdash\Phi\leftrightarrow\Phi_{\mathrm{ar}}^{\mathrm{Nat}}$。
- 只有第 12 节用到的两篇。**加长塔说明**：[塔的一般化](rh-sentence-tower-generalization.md)，定理 A；**长塔选择消去**：[长塔的选择消去](rh-sentence-long-tower-choice-elimination.md)，定理 1。

核对程序在 [`rh-sentence-lean-fragment-criterion-check/`](rh-sentence-lean-fragment-criterion-check/)，在该目录运行 `sh run_all.sh`（第 7.3 节）。它们不是证明。

证据标注：〔推导·完整〕步骤全部写出；〔推导·概要〕给出构造与关键步骤，常规验证略去；〔复核补〕推导由独立复核者给出，步骤写在正文里，作者逐步重走过；〔只凭记忆〕；〔未证〕。

## 0. 结论

### 0.1 判据一句话

把环境里每一处 `Type u`（即 `Sort (u+1)`，不管 $u$ 是多少）换成 `Type⟨γ⟩`，$\gamma$ 是两座塔里的一层：$\gamma\in\{1,2,3,\dots\}\cup\{\omega,\omega+1,\omega+2,\dots\}$。`Type⟨γ⟩` 读作“第 $\gamma$ 层”，小类型就是那一层的一个对象。然后重新做一遍类型检查，这次要算层数：

| 构造 | 代价 |
| --- | --- |
| $A\to B$、$\Pi x{:}A,B$（$B$ 不是命题） | $\max(a+1,\,b)$，只有**定义域**加一 |
| `Type⟨γ⟩` 自己 | $\gamma+1$ |
| $\Sigma$、和、结构体、归纳类型（递归参数的分支类型算作定义域）、`Quot`、子类型 | $0$ |
| 对第 $\omega$ 级的族取 $\Sigma$、取 $\Pi$（层数随指标无界） | 落到 $\omega+1$、$\omega+2$ |

**判据：能给每一处 `Type` 选一个级，使带级的环境仍然通过类型检查，并且目标与公理的陈述用到的声明（`Nat`、`Eq`、`Rψ`、`Iff`、`Nonempty` 等）就是一份固定清单上的定义。** 选级是一个差分约束问题：约束图里没有正圈就有解，只有第 $\omega$ 级能吸收有限的代价（$\omega+1$ 以上不能）。标注写出来以后，检查是逐条的、机械的（第 3 节）。

### 0.2 定理

记 $\mathrm L^\sharp$ 为第 3 节的带级演算。环境**通过判据**，指存在有限的带级环境 $E^\sharp$，每条声明是原环境某条声明的带级实例，在 $\mathrm L^\sharp$ 中可推导，并且满足**标准声明条件**（第 2.4 节）：目标用到的 `Nat`、`Bool`、`Eq`、`Nat.add`、`Nat.mul`、`Rψ` 与它的辅助函数，公理与 `Quot` 各常量的陈述用到的 `Eq`、`Iff`、`Nonempty`，以及这些陈述自己，擦去标注后和固定清单逐字相同；要直接求值的其他函数，每个带级副本先要有一条定出它自己的值的定理。

> **定理 S（可靠性）.** 设带级环境 $E^\sharp$ 在 $\mathrm L^\sharp$ 中可推导，满足标准声明条件，且其中有类型为 `∀ m, Rψ m = true` 的闭项。取数字 $n\ge1$，使推导树里全部的级、层数式与各 $g+1$（$g$ 是其中的级）都不超过 $\omega+n$。则 $\mathcal T(\prec)$ 加上“$\prec$ 良序层 $\omega+n$”证明 $\Phi$，用到的层不超过 $\omega+n+5$，所以 $\mathcal T_{n'}(\prec)+\mathrm{AC}^+_{n'}\vdash\Phi$，$n'=n+6$。由此 $\mathcal T(\prec)+\mathrm{AC}^+\vdash\Phi$，$\mathcal T(\prec)+\mathrm{AC}^+\vdash\Phi_{\mathrm{ar}}^{\mathrm{Nat}}$，并且（选择说明定理 A）$\mathcal T\vdash\Phi$。对任意算术句 $\sigma$ 也成立：$E^\sharp$ 中有 $\sigma$（用标准的 `Nat`、`+`、`*`、`=` 与联结词写成的命题）的闭项，则 $\mathcal T(\prec)+\mathrm{AC}^+\vdash\sigma^{\mathrm{Nat}}$。

> **定理 C（强度上不丢东西）.** 若 $\mathcal T(\prec)+\mathrm{AC}^+\vdash\Phi$，则有通过判据的环境，其中有类型为 `∀ m, Rψ m = true` 的闭项，而且不用任何公理。

所以“有通过判据的 Lean 证明”与“$\mathcal T(\prec)+\mathrm{AC}^+$ 证明 $\Phi$”等价，其中由后者到前者就是定理 C，只到概要。判据会误拒个别写法，这不影响强度：$\Phi$ 若在两座塔加选择中可证，就有**某一份**通过判据的证明。那一份可以与被拒绝的证明毫无关系；定理 C 不说被拒绝的证明总能改到通过。

等级：定理 S 〔推导·完整〕，相对于第 2 节写出的核语言描述（描述本身 〔只凭记忆〕）。其中单层嵌套的归纳类型，证明是 〔复核补〕（第 5.4 节）；多层嵌套只到 〔推导·概要〕，证书不用它时不受影响。定理 C 〔推导·概要〕。

### 0.3 图

```text
Lean 环境 E（三条公理）
   │  (P) 预处理：宇宙层级取具体数字；只留目标用到的声明；嵌套归纳类型化成互递归块
   ▼
给每处 Type 选级 γ ──── 约束有正圈，或第 ω 级上对无界的族取积/和又要留在原级 ───▶ 拒绝，
   │ 有解                                                                指出是哪几处 Type
   ▼
带级环境 E♯：在 L♯ 中逐条可推导（第 3 节）；目标与公理用到的声明就是固定清单上的定义（第 2.4 节）
   │  第 1 节：在 𝒯(≺)+AC⁺ 内部，把层 ω+n 做成累积层级 (W, ε)，相当于 V_{ω·2+n}
   │  第 4、5 节：类型 ↦ W 的元素，命题 ↦ ∅ 或 {∅}，选择 ↦ 取 ≺ 最小元
   ▼
⟦∀ m, Rψ m = true⟧ = {∅}
   │  第 6 节：⟦Nat⟧ ≅ 层 0，五个递归函数的图就是 Φ 里的五个图
   ▼
𝒯_{n+6}(≺)+AC⁺_{n+6} ⊢ Φ ──选择说明定理 A──▶ 𝒯 ⊢ Φ ──解释说明 M2──▶ 零公理闭项
```

### 0.4 三个容易想错的地方

1. **“$\forall\alpha:$ `Type` 读作对一切层的集合作量词”行不通。** 第二座塔里层号是变元时，连 $\mathbb N\to\alpha$ 都没有统一的解释（第 8.1 节，命题 8.1）。每处 `Type` 必须带一个固定的级。
2. **不需要区分“一阶大类型”与“二阶大类型”。** 带级以后 `Type⟨γ⟩` 是一个集合，`Type⟨γ⟩ → Type⟨γ'⟩`、大范畴之间的函子、`Set Cardinal` 也都是集合，可以在命题里被量词约束。要拒绝的不是量词，而是“同一处 `Type` 既对幂封闭，又对无界的族封闭”的要求（第 8.4 节）。
3. **从第二座塔出发的取值为类型的递归不必一律拒绝。** $X\mapsto X\times X$、$X\mapsto$ `List X`、$X\mapsto(\mathbb N\to X)$ 代价是 $0$，从第二座塔出发也通过（级取 $\omega+1$ 或 $\omega+2$）；$X\mapsto(X\to\mathrm{Prop})$ 代价是 $1$，必须拒绝（第 8.3 节）。反过来，只盯住“取值为类型的递归”会漏掉真正危险的写法：取值为基数的递归，在命题里归纳、再用选择取出类型，以及一条既没有递归、也看不出封闭性的库引理（第 8.5 节）。

---

## 1. 在 $\mathcal T(\prec)+\mathrm{AC}^+$ 里造一个累积层级

两座塔的层互不相交，元素换层要套单点集，写解释很不方便。本节在 $\mathcal T$ 内部把层 $\omega+n$（$n$ 是固定数字）的一部分做成一个累积结构 $(W,\varepsilon)$，它满足普通集合论里 $V_{\omega\cdot2+n}$ 的性质。以后各节都在 $W$ 里工作，不再提换层。

### 1.1 记号

$L_k$ 是层 $k$ 全体对象（$k$ 可以是变元），$L_{\omega+j}$ 是层 $\omega+j$ 全体对象（$j$ 是数字）。$L_0=\mathbb N$。沿自然数的递归用选择说明引理 2.1：值在一个固定层 $L_{\omega+j}$ 里时，递归函数存在而且唯一。概括 (T5) 对一切公式成立，所以“某固定层的若干对象组成的类”只要有公式就是高一层的对象；下面不再逐次说明。

**底层。** 对自然数写 $b\mathrel Ea$：$a$ 的二进制展开第 $b$ 位是 $1$。初等算术给出〔推导·完整，对数归纳〕：
- (E1) $\forall b\,(b\mathrel Ea\leftrightarrow b\mathrel Ea')\to a=a'$；(E2) $b\mathrel Ea\to b<a$；
- (E3) $L_1$ 的有界集合 $X$ 都有 $a$ 使 $b\in X\leftrightarrow b\mathrel Ea$（对上界归纳，每步加 $0$ 或 $2^m$）。

### 1.2 第一座塔

对每个 $k$ 定义 $j_k:L_k\to L_{k+1}$：
$$j_0(a):=\{b:b\mathrel Ea\},\qquad j_{k+1}(X):=\{j_k(x):x\in X\}.$$
对 $k$ 统一可定义：把 $j_k$ 写成 $L_\omega$ 上的关系 $J(k)=\{\langle\iota(k,x),\iota(k+1,j_k(x))\rangle\}\in L_{\omega+3}$，它由 $J(k-1)$ 用一条公式得到，对 $k$ 递归。

再令 $x\mathrel{\varepsilon_k}y:\Leftrightarrow x\in j_k(y)$（$x,y\in L_k$）。

**引理 1.1.** (1) $j_k$ 是单射。(2) 对 $X\in L_{k+1}$，$z\mathrel{\varepsilon_{k+1}}X\Leftrightarrow\exists x\in X\,(z=j_k(x))$。(3) $z\mathrel{\varepsilon_{k+1}}j_k(y)\Leftrightarrow\exists x\,(x\mathrel{\varepsilon_k}y\wedge z=j_k(x))$；特别地 $j_k(x)\mathrel{\varepsilon_{k+1}}j_k(y)\Leftrightarrow x\mathrel{\varepsilon_k}y$。

证明。(1) $j_0$ 由 (E1)；若 $j_k$ 单射，则 $X=\{x:j_k(x)\in j_{k+1}(X)\}$，所以 $j_{k+1}$ 单射。(2) 是 $j_{k+1}$ 的定义。(3) 在 (2) 中取 $X=j_k(y)$，$x\in j_k(y)$ 就是 $x\mathrel{\varepsilon_k}y$；最后一句用 (1)。∎

读法：把 $x$ 与 $j_k(x)$ 当作同一个集合，则 $X\in L_{k+1}$ 的 $\varepsilon$-元素恰是它真正的元素。

对 $k\le l$ 令 $j_{k,l}:L_k\to L_l$ 是逐次复合（对 $l$ 递归，同样写成 $L_\omega$ 上的关系）。由引理 1.1，它是单射，保持 $\varepsilon$，并且 $j_{k,l}(y)$ 的 $\varepsilon_l$-元素恰是 $y$ 的 $\varepsilon_k$-元素的像。

### 1.3 极限层与第二座塔

在 $L_\omega$ 上令 $\iota(k,x)\sim\iota(l,y)$ 指 $j_{k,m}(x)=j_{l,m}(y)$，$m=\max(k,l)$。由单射性，$m$ 换成更大的数结论不变，所以 $\sim$ 是等价关系。每个等价类中层号最小的元素唯一，令 $U_0\subseteq L_\omega$ 是这些代表元的集合，$c(k,x)\in U_0$ 是 $\iota(k,x)$ 的代表。在 $U_0$ 上令
$$\iota(k,x)\mathrel{\varepsilon}\iota(l,y):\Leftrightarrow j_{k,m}(x)\mathrel{\varepsilon_m}j_{l,m}(y),\quad m=\max(k,l).$$
令 $\mathbf V_k:=\{c(k,x):x\in L_k\}$。$c(k,\cdot):(L_k,\varepsilon_k)\to(\mathbf V_k,\varepsilon)$ 是同构，$\mathbf V_k\subseteq\mathbf V_{k+1}$，$U_0=\bigcup_k\mathbf V_k$。

对数字 $j=0,1,\dots$ 依次令 $U_{j+1}:=\{X\in L_{\omega+j+1}:X\subseteq U_j\}$，
$$i_0(a):=\{b\in U_0:b\mathrel\varepsilon a\},\qquad i_{j+1}(X):=\{i_j(x):x\in X\},\qquad x\mathrel{\varepsilon_{(j)}}y:\Leftrightarrow x\in i_j(y)\ (x,y\in U_j).$$
$i_0$ 是单射：两个元素搬到同一个 $L_m$（$m\ge1$）以后有相同的 $\varepsilon_m$-元素，由引理 1.1 第 2 条它们有相同的真元素，用 (T6)。其余与引理 1.1 逐字相同。

**定义.** 固定数字 $n\ge1$，$W:=U_n$，$\varepsilon:=\varepsilon_{(n)}$。把 $U_0,\dots,U_{n-1}$ 与各 $\mathbf V_k$ 沿 $i$ 搬进 $W$，像仍记 $\mathbf V_k$（$k\in\mathbb N$，可以是变元）与 $\mathbf V_{\omega+j}$（$j\le n$，$\mathbf V_{\omega+n}=W$）。

$\mathbf V_\gamma$ 就是普通集合论的 $V_{\omega+\gamma}$，层号 $\gamma$ 与两座塔的层号一致：$\mathbf V_k$ 是层 $k$ 的副本，$\mathbf V_{\omega+j}$ 是层 $\omega+j$ 的一部分。

> **引理 1.2.** 令 $\gamma,\delta$ 跑遍 $\{0,1,2,\dots\}\cup\{\omega,\dots,\omega+n\}$。
> - (V1) $\gamma\le\delta$ 时 $\mathbf V_\gamma\subseteq\mathbf V_\delta$；$\mathbf V_\omega=\bigcup_k\mathbf V_k$。
> - (V2) $y\in\mathbf V_{\gamma+1}$ 当且仅当 $y\in W$ 的每个 $\varepsilon$-元素都在 $\mathbf V_\gamma$ 中（$\gamma\ne\omega+n$）。每个 $\mathbf V_\gamma$ 是传递的。
> - (V3) **（完整）** 对 $\gamma<\omega+n$，$\mathbf V_\gamma$ 的每个子集 $A$（$L_{\omega+n+1}$ 的任意对象，由任意公式给出）都是某个唯一的 $a\in\mathbf V_{\gamma+1}$ 的全部 $\varepsilon$-元素。$\mathbf V_0$ 的每个有限子集同样来自某个 $a\in\mathbf V_0$，$\mathbf V_0$ 的元素都只有有限个 $\varepsilon$-元素。
> - (V4) **（外延）** $W$ 中 $\varepsilon$-元素相同的两个元素相等。
> - (V5) **（正则）** $W$ 的每个非空子集有 $\varepsilon$-极小元。
> - (V6) **（良序）** $\prec$ 在 $W$ 上是严格线序，$W$ 的每个非空子集有 $\prec$-最小元。

证明。(V1) 由构造。(V2) “$\Rightarrow$”：$y=c(k+1,X)$ 时，由引理 1.1 第 2 条它的 $\varepsilon$-元素是 $c(k,x)$，$x\in X$；$y\in U_{j+1}$ 时同理。“$\Leftarrow$”由 (V3) 与 (V4)。$\mathbf V_0$ 传递，因为 $j_{0,l}(a)$ 的 $\varepsilon$-元素是 $b\mathrel Ea$ 的像；$\mathbf V_\omega$ 是并。(V3)：把 $A$ 拉回 $L_\gamma$ 或 $U_j$，得到高一层的一个对象 $X$，$X$ 的 $\varepsilon$-元素就是 $A$。有限子集用 (E3)。唯一由 (V4)。(V4)：$n\ge1$，$x\mathrel\varepsilon y\Leftrightarrow\exists z\in y\,(x=i_{n-1}(z))$，$i_{n-1}$ 单射，用 (T6)。(V5)：给 $x$ 配上三元数据：最小的 $j$ 使 $x\in\mathbf V_{\omega+j}$；$j=0$ 时最小的 $k$ 使 $x\in\mathbf V_k$；$k=0$ 时 $x$ 对应的自然数。由 (V2)(E2)，$x\mathrel\varepsilon y$ 时数据按字典序严格变小。用 (T7) 取数据最小的元素。(V6)：$W\subseteq L_{\omega+n}$，用 (GWO$_{\omega+n}$)。∎

(V6) 是整个解释**唯一**用到选择的地方，而且只用固定的一层。

〔推导·完整〕：引理 1.1、1.2。

以下在 $W$ 中用普通的集合记号：$x\in y$ 指 $x\mathrel\varepsilon y$，$x\subseteq y$、$\{x:\dots\}$ 照此理解。$\varnothing$、$\{\varnothing\}$、冯·诺依曼数字 $\hat m$ 都在 $\mathbf V_0$ 中（$m\mapsto\hat m$ 用自然数递归定义，是单射），$\hat\omega:=\{\hat m:m\in\mathbb N\}\in\mathbf V_1$。对 $x\in\mathbf V_\omega$，令 $\operatorname{rk}(x)$ 是使 $x\in\mathbf V_k$ 的最小的 $k\ge1$，它是自然数。

### 1.4 平坦配对

库拉托夫斯基对每次升两层，层数会随构造次数增加。改用不升层的配对。对 $a\in W$ 令 $\varphi(a)$ 是把 $a$ 中的每个数字 $\hat m$ 换成 $\widehat{m+1}$、其余元素不动得到的集合，
$$\langle x,y\rangle:=\{\varphi(a):a\in x\}\cup\{\varphi(a)\cup\{\hat0\}:a\in y\}.$$

> **引理 1.3.** (1) $\langle x,y\rangle=\langle x',y'\rangle$ 推出 $x=x'$、$y=y'$。(2) 对每个 $\gamma\in\{0,1,\dots\}\cup\{\omega,\dots,\omega+n\}$：$x,y\in\mathbf V_\gamma\Leftrightarrow\langle x,y\rangle\in\mathbf V_\gamma$。

证明。(1) $\hat0\notin\varphi(a)$，$\varphi$ 是单射。所以 $x$ 由 $\langle x,y\rangle$ 中不含 $\hat0$ 的元素还原，$y$ 由含 $\hat0$ 的元素去掉 $\hat0$ 还原。(2) 先看 $a\in\mathbf V_\delta\Leftrightarrow\varphi(a)\in\mathbf V_\delta\Leftrightarrow\varphi(a)\cup\{\hat0\}\in\mathbf V_\delta$：$\delta=0$ 时都是“$\mathbf V_0$ 的有限子集”；$\delta=\delta'+1$ 时三者的元素除数字外相同，数字都在 $\mathbf V_0\subseteq\mathbf V_{\delta'}$ 中，用 (V2)；$\delta=\omega$ 由各 $k$ 得到。于是 $\gamma=\delta+1$ 时 $x,y\subseteq\mathbf V_\delta$ 等价于 $\langle x,y\rangle\subseteq\mathbf V_\delta$；$\gamma=0$ 用有限性；$\gamma=\omega$ 取并。∎

令 $\langle\rangle:=\varnothing$，$\langle x\rangle:=x$，$\langle x_1,\dots,x_q\rangle:=\langle x_1,\langle x_2,\dots,x_q\rangle\rangle$（$q\ge2$）。$q$ 是固定数字，每个 $\mathbf V_\gamma$ 对取有限组封闭。

长度不同的组可能有相同的编码，而且真的会碰上：$\langle\hat1,\hat m\rangle=\widehat{m+1}$，所以 $\hat2=\langle\hat1,\hat1\rangle$，单独的数字 $\hat2$ 与 $\hat1,\hat1$ 组成的二元组是同一个集合。因此凡是长度要由打头的编号决定的组，一律写成**两层配对**：对 $k\ge1$ 令
$$[k;x_1,\dots,x_q]:=\langle\hat k,\langle x_1,\dots,x_q\rangle\rangle,$$
$q=0$ 时第二个分量是 $\varnothing$。

> **引理 1.3a.** (1) 设长度 $q$ 由 $k$ 决定。则 $[k;\vec x]$ 决定 $k$ 与 $\vec x$。(2) $[k;\vec x]\in\mathbf V_\gamma$ 当且仅当各 $x_i\in\mathbf V_\gamma$。(3) $[k;\vec x]\ne\varnothing$，$[1;]=\hat1$。

证明。(1) 引理 1.3 读出 $\hat k$ 与 $\langle\vec x\rangle$，$m\mapsto\hat m$ 是单射，所以 $k$ 已定，$q$ 也已定；$q\ge2$ 时再用 $q-1$ 次引理 1.3 读出各 $x_i$。(2) $\hat k,\varnothing\in\mathbf V_0\subseteq\mathbf V_\gamma$，用引理 1.3 第 2 条。(3) $\varnothing\in\hat k$，$\varphi(\varnothing)=\varnothing$，所以 $\varnothing\in[k;\vec x]$；$\langle\hat1,\varnothing\rangle=\{\varphi(\varnothing)\}=\hat1$。∎

### 1.5 函数

函数不写成通常的图，而写成（对 $x\in A$，值是集合 $F(x)$）
$$\operatorname{lam}(A,F):=\{\langle x,y\rangle:x\in A,\ y\in F(x)\},\qquad\operatorname{app}(f,x):=\{y:\langle x,y\rangle\in f\}.$$
这样做有两个好处：命题也能当作类型（第 4.1 节），层数也不多升。

**引理 1.4.** (1) $x\in A$ 时 $\operatorname{app}(\operatorname{lam}(A,F),x)=F(x)$。(2) $f\in\mathbf V_\gamma$ 时 $\operatorname{app}(f,x)\in\mathbf V_\gamma$（所以总有定义）。

证明。(1) 由引理 1.3 第 1 条。(2) 由引理 1.3 第 2 条与 (V2)(V3)。∎

对可定义的族 $B$（对 $x\in A$，$B(x)\in W$）令
$$\Pi(A,B):=\{f:f\text{ 的元素都形如 }\langle x,y\rangle,\ x\in A;\ \forall x\in A\ \operatorname{app}(f,x)\in B(x)\}.$$
由定义，$f\in\Pi(A,B)$ 时 $f=\operatorname{lam}(A,x\mapsto\operatorname{app}(f,x))$。

对层号 $b$ 令 $b^\sharp:=\omega+2$（$b\in\{\omega,\omega+1\}$ 时），否则 $b^\sharp:=b$。

> **引理 1.5（乘积的层）.** 设 $A\in\mathbf V_a$，$a\ge1$，$a\ne\omega$；对一切 $x\in A$ 有 $B(x)\in\mathbf V_b$，$b\ge1$。设 $c:=\max(a+1,b^\sharp)\le\omega+n$。则 $\Pi(A,B)\in\mathbf V_c$；若 $F$ 可定义且 $F(x)\in B(x)$（$x\in A$），则 $\operatorname{lam}(A,F)\in\Pi(A,B)$。

证明。$a$ 是后继，记 $a=a^-+1$，$A\subseteq\mathbf V_{a^-}$。
- $b\notin\{1,\omega,\omega+1\}$：$b=d+2$。$F(x)\in B(x)\subseteq\mathbf V_{d+1}$，所以 $F(x)\subseteq\mathbf V_d$。由引理 1.3，$\operatorname{lam}(A,F)\subseteq\mathbf V_m$，$m=\max(a^-,d)$。于是 $\operatorname{lam}(A,F)\in\mathbf V_{m+1}$，$\Pi(A,B)\subseteq\mathbf V_{m+1}$，$\Pi(A,B)\in\mathbf V_{m+2}$，$m+2=\max(a+1,b)$。
- $b=1$：$F(x)\in\mathbf V_0$，$F(x)\subseteq\mathbf V_0$，$m=a^-$，$m+2=a+1$。
- $b\in\{\omega,\omega+1\}$：$B(x)\subseteq\mathbf V_\omega$（$b=\omega$ 时用传递性），$F(x)\in\mathbf V_\omega$，$F(x)\subseteq\mathbf V_\omega$，$m=\max(a^-,\omega)$，$m+2=\max(a+1,\omega+2)$。

$\operatorname{lam}(A,F)$ 与 $\Pi(A,B)$ 作为子集由 (V3) 存在。∎

三种情形都是最省的。例如 $\mathbb N\to X$ 在 $X\in\mathbf V_{\omega+1}$ 时确实要升一层：$X=\mathbf V_\omega$ 时，值的层数无界的函数不在 $\mathbf V_\omega$ 中，所以 $\mathbb N\to X$ 不在 $\mathbf V_{\omega+1}$ 中。

**注意**“$b=\omega$”的意思是：每个 $B(x)$ 都在 $\mathbf V_\omega$ 中，各自的层数有限，但没有公共的有限上界。

〔推导·完整〕：引理 1.3、1.3a、1.4、1.5。

---

## 2. 核语言与预处理

### 2.1 本文采用的 Lean 4 核语言描述 〔只凭记忆〕

- **项**：变元、`Sort u`、常量（带层级参数）、应用、`λ`、`Π`、`let`、自然数字面量、字符串字面量、结构投影 `t.i`（`Prop` 中的结构体只许投影到本身是证明的字段；类型规则见第 3.3 节的 (T-Proj)）。
- **声明**：定义、定理、`opaque`；归纳类型块（可以带参数、指标、互递归、嵌套），连同构造子与递归子；`Quot`、`Quot.mk`、`Quot.lift`、`Quot.ind`；公理。
- **定义等式**：β、δ、ζ；ι（递归子作用在构造子上）；归纳谓词的 K 规则；`Quot.lift f h (Quot.mk r a) ≡ f a`；函数 η；结构 η 与单元类型 η；证明无关；字面量展开；`Nat.add` 等若干运算在字面量上的直接求值；`Lean.reduceBool`、`Lean.reduceNat` 的本机求值。
- **归纳类型的条件**：严格正；`Type u` 中的归纳类型要求每个字段的层级不超过 `u`；`Prop` 中的归纳谓词只能消去到 `Prop`，除非没有构造子，或者只有一个构造子，并且它的每个字段或者是命题的证明，或者原样出现在结果的指标里。

第 3 节把这份描述改写成一个陈述式的演算（逐条推导规则）。**可靠性定理只谈这个演算，不谈核的实际算法。** 核的算法做的每一步若是这些规则的组合，就可以照搬；它是否如此属于核的正确性问题，本文不处理。

### 2.2 预处理 (P)

设目标是闭项 `c : ∀ m, Rψ m = true`。

1. **只留用得到的声明**：从 `c` 出发，沿定义体与类型收集出现的常量。
2. **层级参数取具体数字。** 目标的类型不含层级参数，所以 `c` 的展开中每个常量只以具体的层级出现，这种“常量加具体层级”只有有限个。每一对看成一个单独的声明。于是 `Sort u` 只剩两种：`Prop`，与 `Type u`（$u$ 是数字）。
3. **嵌套归纳类型**改写成互递归块（核自己就这样检查它们）。
4. **公理**只许 `propext`、`Quot.sound`、`Classical.choice`，陈述照第 3.3 节。`Lean.ofReduceBool`、`Lean.trustCompiler`（`native_decide` 用到它们〔只凭记忆〕）、`sorryAx` 与任何自定义公理一律拒绝。
5. **归约**只许第 3.5 节列出的。核里还有别的归约，例如把 `Lean.reduceBool c` 交给编译出来的程序去算；证书遇到就拒绝。只查公理清单挡不住这一条：在有的版本里 `Lean.reduceBool c = true` 只用 `rfl` 就过核，不留下公理〔只凭记忆〕，而它的对错取决于编译器。

### 2.3 带级实例

**级**是 $\Gamma_\ast:=\{1,2,3,\dots\}\cup\{\omega,\omega+1,\omega+2,\dots\}$ 的元素，按通常次序比较。

**带级的项**：把每一处 `Type u` 换成某个 `Type⟨g⟩`，$g\in\Gamma_\ast$；同一个声明可以有多个标注不同的副本；允许在函数位置插入 η 展开（`f` 换成 `fun x => f x`）。擦去标注、把副本合并、去掉插入的 η 展开以后得到原来的项（各处 `Type u` 的 $u$ 也不再区分）。Lean 的层级数字 $u$ 从此不起作用。

> **判据.** 环境 $E$ **通过**，指存在有限个带级声明组成的环境 $E^\sharp$，满足：
> 1. 每条是 $E$ 中某条声明的带级实例，目标 `c` 的一个实例在其中；
> 2. 全体在第 3 节的演算 $\mathrm L^\sharp$ 中可推导；
> 3. 标准声明条件（第 2.4 节）成立。

$E^\sharp$ 连同推导树是**证书**；核对证书是逐条的，不需要搜索。怎样找证书见第 7 节。定理 S 只用第 2、3 条；第 1 条只说明证书与原来的证明有什么关系。

〔归档后补记〕用第 7.2 节的 (X5) 时，证书与原来的证明有三种关系。**纯标注**：只写级与限制类型，擦掉以后与原文逐字相同，第 1 条照旧成立。**添可擦去的层变元**：把层变元连同实参一并擦掉得到原文，但中间陈述的意思变了。**个别声明改陈述或换证明**：擦掉以后不是原来的文字，第 1 条不成立。冻结证明里标不出层数的四处，三处用纯标注就有骨架上的证书；连续性图册那一处，证明文字不改时标不出来，要添层变元或在证明里插一步，而且真实源码里有引理要重证或改陈述（[层函数](rh-sentence-level-functions.md)第 2.9、5.4 节；要改的声明列在[下游](rh-sentence-level-functions-downstream.md)）。所以对那份证明，第 1 条实际要许可的是第三种。定理 S 不用第 1 条，可靠性不受影响；受影响的只是“通过的还是不是那一份冻结的证明”，报告结果时要写明改了哪些声明。

### 2.4 标准声明

“$E^\sharp$ 里有类型为 `∀ m, Rψ m = true` 的闭项”这句话要有意义，类型里的名字必须真的是所说的东西。若环境把 `Rψ` 定义成恒为 `true` 的函数，或者把 `Eq`、`Nat.add` 换成别的，判据的前两条照样可以满足。

公理也一样。`Classical.choice` 的陈述提到 `Nonempty`，`propext` 的陈述提到 `Iff`，`Quot.sound` 的陈述提到 `Quot` 与 `Quot.mk`。环境若把 `Nonempty α` 声明成构造子不带见证的恒真命题，字面相同的 `Classical.choice` 就给出 `Empty` 的元素。若把 `Quot` 另外声明成普通的归纳类型，构造子 `mk (a : α)`，它的递归子就能读出 `a`，字面相同的 `Quot.sound` 就给出 `true = false`。所以要求：

> **标准声明条件.**
> 1. 下面三处出现的常量，连同它们的定义里直接、间接用到的常量，都在下表中，并且擦去级的标注以后与下表逐字相同（约束变元的名字、花括号还是圆括号都不计）：
>    - 目标的类型；
>    - 证书用到的公理与 `Quot` 各常量的陈述；
>    - 证书里的自然数字面量与直接求值：`Nat`、`Nat.add`、`Nat.mul`，以及用到的定值句（见下；被求值的常量自己除外）；
>    - 用第 7.2 节的 (X5) 时〔归档后补〕：层函数里用到的 `Nat`、`Nat.zero`、`Nat.succ`、`Nat.add`，`Nat` 要在 `Type` 中；用一条证明 $\exists d,\ \tau+d=\tau'$ 来比较两个层函数时，还有 `Eq`、`Exists`。用到的每个带级副本都要比对。`Nat`、`Nat.add`、`Eq`、`Exists` 里只要有一个是假的，就能通过一个本该拒绝的环境（[层函数](rh-sentence-level-functions.md)第 2.8 节第 6 条）。
> 2. 用到的公理与 `Quot` 各常量，擦去级的标注以后，陈述与第 3.3、3.4 节逐字相同，`Quot` 的陈述里两处 `S` 还要是同一个级；这七个名字不许另作声明。
> 3. 除 `Nat.add`、`Nat.mul` 以外，被加速的常量第一次直接求值以前，环境里要有它的定值句的闭证明。这一条逐个副本算：要求值的是哪个带级副本，就要有那个副本自己的定值句的证明，别的副本的证明不算。

| 声明 | 内容 | 何时用到 |
| --- | --- | --- |
| `Nat`、`Bool` | 在 `Type` 中（不在 `Prop` 中），没有参数与指标；构造子依次是 `zero`、`succ (n : Nat)`；`false`、`true` | 目标；字面量；定值句 |
| `Eq` | 参数 `α : S`、`a : α`，指标 `b : α`，在 `Prop` 中，唯一的构造子 `refl`，结果指标是 `a` | 目标；定值句；`propext`、`Quot.sound`、`Quot.lift` |
| `Nat.add`、`Nat.mul` | 对第二个参数用 `Nat.rec`：`m + 0 = m`，`m + succ n = succ (m + n)`；`m * 0 = 0`，`m * succ n = m * n + m` | 目标；直接求值 |
| `cnd`、`band`、`bor`、`isZero`、`eqb`、`leb`、`anyUpTo`、`allUpTo`、`dvdb`、`pr`、`pw`、`fact`、`rhsA`、`isq`、`bl`、`core`、`Rψ` | 解释说明第 9.1 节的定义，模式匹配写成递归子 | 目标 |
| `Iff` | 参数 `a b : Prop`，在 `Prop` 中，唯一的构造子 `intro (mp : a → b) (mpr : b → a)` | `propext`；一般的算术句 |
| `Nonempty` | 参数 `α : S`，在 `Prop` 中，唯一的构造子 `intro (val : α)` | `Classical.choice` |
| `True`、`False` | 在 `Prop` 中；一个没有字段的构造子 `intro`；没有构造子 | 一般的算术句；定值句 |
| `And`、`Or` | 参数 `a b : Prop`，在 `Prop` 中；`intro (left : a) (right : b)`；`inl (h : a)`、`inr (h : b)` | 同上 |
| `Not` | `Not a := a → False` | 同上 |
| `Exists` | 参数 `α : S`、`p : α → Prop`，在 `Prop` 中，唯一的构造子 `intro (w : α) (h : p w)` | 同上 |
| `Quot`、`Quot.mk`、`Quot.lift`、`Quot.ind` | 第 3.4 节的四个原始常量，不由环境声明 | `Quot.sound`，或者用到商 |
| `propext`、`Quot.sound`、`Classical.choice` | 第 3.3 节写出的陈述 | 用到这条公理 |

表里的 `S` 是 `Prop` 或某个 `Type⟨g⟩`。归纳类型的构造子与递归子由它的声明决定，算在同一行里。证书检查器自带这份清单，自己比对。

**定值句。** 核用大整数算法直接求 `Nat.add`、`Nat.mul`、`Nat.div`、`Nat.gcd` 等若干个函数在字面量上的值（名单见第 13.2 节〔只凭记忆〕）。除 `Nat.add`、`Nat.mul` 以外，库里的定义多用良基递归，一份定义牵出许多条别的声明；本文没有把它们抄下来，也没有打开过库。所以不比对这些定义，改为要求一条证明。证书检查器给每个这样的常量 $c$ 自带一个命题 $\chi_c$，叫 $c$ 的**定值句**：它只用表里的名字与 $c$ 写成，量词只跑遍 `Nat`，并且 $\mathcal T$ 只用第一座塔就能证明，凡满足 $\chi_c$ 的函数，在每组数字处都取算出的值。例如 `Nat.div` 的可以取
```lean
∀ m n : Nat, (n = 0 → m / n = 0) ∧ (¬ n = 0 → ∃ r k, m = n * (m / n) + r ∧ succ (r + k) = n)
```
这里 `m / n` 是 `Nat.div m n`，后一半说余数 $r<n$。环境怎样定义 `Nat.div` 都可以，定义错了就没有这条证明。同一个常量的几个带级副本类型相同，值却可以不同（第 9 节 A32），所以各证各的。其余的可以这样取，`c` 代表被求值的常量：
```text
Nat.pow         ∀ m n : Nat, c m 0 = 1 ∧ c m (succ n) = c m n * m
Nat.sub         ∀ n k : Nat, c (n + k) n = k ∧ c n (n + k) = 0
Nat.div         ∀ m n : Nat, (n = 0 → c m n = 0) ∧ (¬ (n = 0) → (∃ r k, m = n * c m n + r ∧ succ (r + k) = n))
Nat.mod         ∀ m n : Nat, (n = 0 → c m n = m) ∧ (¬ (n = 0) → (∃ q, m = n * q + c m n) ∧ (∃ k, succ (c m n + k) = n))
Nat.gcd         ∀ m n : Nat, (∃ a, m = c m n * a) ∧ (∃ b, n = c m n * b) ∧ (∀ d : Nat, (∃ a, m = d * a) → (∃ b, n = d * b) → (∃ e, c m n = d * e))
Nat.beq         ∀ m n : Nat, (m = n → c m n = true) ∧ (¬ (m = n) → c m n = false)
Nat.ble         ∀ m k : Nat, c m (m + k) = true ∧ c (succ (m + k)) m = false
Nat.land        ∀ a b : Nat, c (2 * a) (2 * b) = 2 * c a b ∧ c (2 * a) (succ (2 * b)) = 2 * c a b ∧ c (succ (2 * a)) (2 * b) = 2 * c a b ∧ c (succ (2 * a)) (succ (2 * b)) = succ (2 * c a b)
Nat.lor         ∀ a b : Nat, c (2 * a) (2 * b) = 2 * c a b ∧ c (2 * a) (succ (2 * b)) = succ (2 * c a b) ∧ c (succ (2 * a)) (2 * b) = succ (2 * c a b) ∧ c (succ (2 * a)) (succ (2 * b)) = succ (2 * c a b)
Nat.xor         ∀ a b : Nat, c (2 * a) (2 * b) = 2 * c a b ∧ c (2 * a) (succ (2 * b)) = succ (2 * c a b) ∧ c (succ (2 * a)) (2 * b) = succ (2 * c a b) ∧ c (succ (2 * a)) (succ (2 * b)) = 2 * c a b
Nat.shiftLeft   ∀ m n : Nat, c m 0 = m ∧ c m (succ n) = 2 * c m n
Nat.shiftRight  ∀ m n : Nat, c m 0 = m ∧ (c m n = 2 * c m (succ n) ∨ c m n = succ (2 * c m (succ n)))
Nat.log2        ∀ q : Nat, c 0 = 0 ∧ c 1 = 0 ∧ (¬ (q = 0) → c (2 * q) = succ (c q) ∧ c (succ (2 * q)) = succ (c q))
```
各句把函数定死的理由，都只用自然数的归纳：`sub` 分 $m=n+k$ 与 $n=m+k$，`ble` 分 $n=m+k$ 与 $m=n+k+1$；`div`、`mod` 用商与余数唯一；`gcd` 的两个这样的数互相整除，所以相等；`beq` 分相等与不等；`pow`、`shiftLeft`、`shiftRight` 对第二个变元归纳；`land`、`lor`、`xor` 由 $c(0,0)=2c(0,0)$ 得 $c(0,0)=0$，其余的数对是 $(2a+i,2b+j)$，$a+b$ 变小，对和归纳；`log2` 在 $x\ge2$ 时 $x$ 是 $2q$ 或 $2q+1$，$1\le q<x$，对 $x$ 归纳。

**为什么查这些就够。** 演算里点名的规则只有三处：三条公理，`Quot` 的四个常量连同 (R-Q)、(Q)，(Lit)。再加上目标的类型，解释里按通常的意思读名字的地方就是这些（第 4.4、5.3、6 节），条件的第 1 条照它们列。别的规则对一切声明一视同仁，常量的值由它自己的声明算出（第 4.1–4.3 节），`List`、`Acc`、`Decidable`、结构体与它的投影都是这样；它们叫什么名字、怎样声明，都不影响可靠性，所以不受限制。

真实环境里的写法多半与清单不同：`Nat.add`、`Rψ` 等由编译器从模式匹配生成，`+`、`*` 与数字还隔着类型类的实例〔只凭记忆〕。这时先在原环境里添上清单上的定义，证明两种写法逐点相等，把目标搬过去，再取带级实例。添的都是普通的归纳，不产生级的约束。

---

## 3. 带级演算 $\mathrm L^\sharp$

### 3.1 判断

$\Gamma$ 是语境 $x_1{:}A_1,\dots,x_m{:}A_m$。四种判断：
- $\Gamma\vdash T\lhd e$：$T$ 是类型，层数不超过 $e$；
- $\Gamma\vdash t:T$；
- $\Gamma\vdash t\equiv t':T$；
- $\Gamma\vdash T\le T'$：$T$ 的元素都是 $T'$ 的元素。

语境中的类型 $A_i$ 与判断右边的类型 $T$ 都要求有层数；证明这一点的判断也算在推导树里。

**层数式** $e$ 有三种：
- 常数 $k\in\{1,2,\dots\}$；
- $\phi(X)$，$X\subseteq\operatorname{dom}\Gamma$ 是变元的有限集，读作“一个只依赖 $X$ 中变元之值的有限数”；
- 常数 $\omega+j$，$j\ge1$。

次序：$k\le k'$ 照常；$k\le\phi(X)\le\phi(X')$（$X\subseteq X'$）；有限的都 $\le\omega+j$。$\max$ 照此计算（$\max(\phi(X),\phi(X'))=\phi(X\cup X')$，$\max(k,\phi(X))=\phi(X)$）。后继：$k\mapsto k+1$，$\phi(X)\mapsto\phi(X)$，$\omega+j\mapsto\omega+j+1$。

**对变元取上界。** 设 $e$ 是语境 $\Gamma,x{:}A$ 中的层数式。
$$\sup_xe:=\begin{cases}\omega,&e=\phi(X),\ x\in X;\\e,&\text{其余}.\end{cases}$$
结果可以是 $\omega$（族的每一项有限，但没有公共的有限上界）。它只作这种中间结果出现，次序上排在一切 $\phi(X)$ 之后、$\omega+1$ 之前。对一串变元从里到外依次取；$\omega$ 再取上界仍是 $\omega$。

两个修正：
$$e^\sigma:=\begin{cases}\omega+1,&e=\omega\\e&\text{其余}\end{cases}\qquad e^\sharp:=\begin{cases}\omega+2,&e\in\{\omega,\omega+1\}\\e&\text{其余.}\end{cases}$$

### 3.2 层数规则

| 规则 | 前提 | 结论 |
| --- | --- | --- |
| (R-P) | $\Gamma\vdash p:\mathrm{Prop}$ | $p\lhd1$ |
| (R-S) | | $\mathrm{Prop}\lhd1$；$\mathrm{Type}\langle k\rangle\lhd k+1$；$\mathrm{Type}\langle\omega\rangle\lhd\omega+1$；$\mathrm{Type}\langle\omega+j\rangle\lhd\omega+j+1$ |
| (R-E) | $\Gamma\vdash t:\mathrm{Type}\langle g\rangle$，$g\ne\omega$ | $t\lhd g$ |
| (R-E$\omega$) | $\Gamma\vdash t:\mathrm{Type}\langle\omega\rangle$ | $t\lhd\phi(\mathrm{FV}(t))$ |
| (R-Π) | $\Gamma\vdash A\lhd a$；$\Gamma,x{:}A\vdash B\lhd b$ | $\Pi x{:}A,B\lhd\max\big(a+1,\ (\sup_xb)^\sharp\big)$ |
| (R-I) | 见 3.4 | 归纳类型的实例 |
| (R-Q) | $\Gamma\vdash A\lhd a$，$r:A\to A\to\mathrm{Prop}$ | $\mathrm{Quot}\,r\lhd a$ |
| (R-C) | $\Gamma\vdash T\equiv T'$（类型相等），$T'\lhd e$ | $T\lhd e$ |
| (R-W) | $T\lhd e$，$e\le e'$ | $T\lhd e'$ |

**类型判断与层数的关系：**
- (T-S) $\Gamma\vdash T\lhd e$，$e\le g$（$g\ne\omega$）推出 $T:\mathrm{Type}\langle g\rangle$；
- (T-S$\omega$) $\Gamma\vdash T\lhd e$，$e$ 是 $k$ 或 $\phi(X)$，推出 $T:\mathrm{Type}\langle\omega\rangle$。

所以 $\mathrm{Type}\langle\omega\rangle$ 的意思是“层数有限”，不要求有上界。命题 $p$ 由 (R-P)(T-S) 也算作 $\mathrm{Type}\langle1\rangle$ 的元素；Lean 没有这一条，加上它无害。

例。$X:\mathrm{Type}\langle\omega\rangle\vdash(X\to\mathrm{Prop})\lhd\phi(\{X\})$，所以仍在 $\mathrm{Type}\langle\omega\rangle$ 中；$X:\mathrm{Type}\langle\omega+1\rangle\vdash(X\to\mathrm{Prop})\lhd\omega+2$，不在 $\mathrm{Type}\langle\omega+1\rangle$ 中。$F:\mathbb N\to\mathrm{Type}\langle\omega\rangle\vdash\Sigma n,Fn\lhd\omega+1$，因为 $Fn\lhd\phi(\{F,n\})$，对 $n$ 取上界得 $\omega$。

### 3.3 类型规则

- (Var)、(Const)：语境与环境中的类型。
- (Π-P) $A$ 有层数，$\Gamma,x{:}A\vdash B:\mathrm{Prop}$，则 $\Pi x{:}A,B:\mathrm{Prop}$。
- (Lam) $A$、$B$ 有层数，$\Gamma,x{:}A\vdash t:B$，则 $\lambda x{:}A.\,t:\Pi x{:}A,B$。
- (App) $f:\Pi x{:}A,B$，$a:A$，则 $f\,a:B[a/x]$。
- (Let) `let x : A := a; t` 按 $t[a/x]$ 处理。
- (T-Proj) 设 $I$ 是结构体，即单构造子、无指标、无递归字段的归纳类型，$t:I\,\vec a$。$I$ 不在 $\mathrm{Prop}$ 中时 $t.i:Y_i[\vec a][t.1/y_1,\dots,t.(i-1)/y_{i-1}]$。$I$ 在 $\mathrm{Prop}$ 中时类型相同，但只有 $Y_i:\mathrm{Prop}$，并且 $Y_i$ 里出现的每个 $y_j$ 自己也是这样允许投影的字段，才许写 $t.i$。例如 `inductive E : Prop | mk (w : Nat) (h : w ≤ 1)`，`t.1` 不是证明，`t.2` 的类型要提到 `t.1`，两个都不许写（攻击 A16、A23）。核的条件不比这里宽〔只凭记忆〕。
- (Sub) $t:T$，$T\le T'$，则 $t:T'$。
- (Subst) 四种判断都对代入封闭：$\Gamma,x{:}A,\Delta\vdash J$、$\Gamma\vdash a:A$ 推出 $\Gamma,\Delta[a/x]\vdash J[a/x]$，其中 $\phi(X)[a/x]:=\phi(X)$（$x\notin X$），$\phi((X\setminus\{x\})\cup\mathrm{FV}(a))$（$x\in X$）。弱化同样成立。

**包含 $\le$** 由下列规则生成：$T\equiv T'$ 推出 $T\le T'$；$\mathrm{Type}\langle g\rangle\le\mathrm{Type}\langle g'\rangle$（$g\le g'$）；$\Pi x{:}A,B\le\Pi x{:}A,B'$（$\Gamma,x{:}A\vdash B\le B'$，**定义域必须相等**）；传递。

定义域不许放宽：函数带着自己的定义域（第 1.5 节）。需要把 $f:\mathrm{Type}\langle3\rangle\to T$ 用在 $\mathrm{Type}\langle2\rangle\to T$ 的地方时，插入 η 展开 `fun x : Type⟨2⟩ => f x`。

**环境。** 每次加入的名字都是新的，同一常量的不同副本算不同的名字；三条公理与 `Quot` 四个常量的名字留给它们自己（第 2.4 节）。定义、定理、`opaque`：$\vdash t:T$，$T$ 有层数，则加入 $c:T$；定义与定理另加 δ 等式 $c\equiv t$。公理、归纳类型、构造子、递归子、商的各常量也要求类型有层数；层数由上面的规则直接算出，算在推导树里。三条公理各取带级实例加入，陈述是（$S$ 为 $\mathrm{Prop}$ 或某个 $\mathrm{Type}\langle g\rangle$）
```lean
propext          : ∀ {a b : Prop}, (a ↔ b) → a = b
Quot.sound       : ∀ {α : S} {r : α → α → Prop} {a b : α}, r a b → Quot.mk r a = Quot.mk r b
Classical.choice : ∀ {α : S}, Nonempty α → α
```

### 3.4 归纳类型

**一个块**的数据：参数 $\vec p:\vec P$；类型 $I_1,\dots,I_q$，$I_s$ 的指标串 $\vec i:\vec X_s$；构造子 $c=1,\dots,C$。构造子 $c$ 有
- 非递归字段 $y_1:Y_{c,1},\dots,y_r:Y_{c,r}$（后面的类型可以依赖前面的 $y$）；
- 递归字段 $x_j:\Pi\vec z{:}\vec Z_{c,j}(\vec y),\ I_{s_{c,j}}\,\vec p\,\vec u_{c,j}(\vec y,\vec z)$，$j=1,\dots,m_c$；$\vec Z_{c,j}$ 叫**分支类型**，可以为空串；
- 结果 $I_{s_c}\,\vec p\,\vec t_c(\vec y)$。

写法上把非递归字段排在前面，不影响内容。整块的类型或者都在 $\mathrm{Prop}$ 中，或者都在 $\mathrm{Type}\langle g\rangle$ 中。

**前提（两种块都要，由证书检查器自己查）。** $\vec P,\vec X_s,\vec Y_c,\vec Z_{c,j}$ 有层数，$\vec u_{c,j},\vec t_c$ 属于指标类型，这些全部在加入这个块**以前**的环境里可推导，语境只含参数与前面的 $y$，对 $\vec Z,\vec u$ 还有前面的 $z$，对 $\vec X$ 是参数与前面的指标。所以 $I$ 不在它们里面出现，它们也不依赖递归字段 $x_j$：这就是严格正性。核也查严格正性，但可以先归约再查〔只凭记忆〕；证书要把这些类型写成归约好的样子，核更宽的地方只造成误拒。少了这条前提，`inductive Bad : Prop | mk (f : Bad → False)` 就能进来，由它造出 `False` 的闭项（攻击 A24）。

**规则 (R-I)，块不在 $\mathrm{Prop}$ 中。** 对实例 $I_s\,\vec a\,\vec i$（$\Gamma\vdash\vec a:\vec P$），把 $\vec a$ 代入各字段类型以后再算：
- $\ell$：一切 $Y_{c,i}[\vec a]$ 的层数式，对前面的 $y$ 取上界，再与 $1$ 一起取最大；
- $z$：一切分支类型分量的层数式，对前面的 $\vec z,\vec y$ 取上界，再取最大。
$$I_s\,\vec a\,\vec i\ \lhd\ \begin{cases}\ell^\sigma,&\text{所有分支类型都是空串（有限分支）；}\\\max(2,\ z^\sigma+1,\ \ell^\sharp),&\text{否则.}\end{cases}$$
指标的类型 $\vec X_s$ 不计入。形成规则：$I_s:\Pi\vec p\,\vec i,\mathrm{Type}\langle g\rangle$ 合法，当且仅当在语境 $\vec p:\vec P$ 中按上式算出的层数满足 (T-S) 或 (T-S$\omega$) 对 $g$ 的要求。

先代入参数再算，是为了让 `List⟨g⟩ Nat` 的层数是 $1$，而不是 $g$。

**结构体、和、$\Sigma$、子类型**都是没有递归字段的情形，代价是零（$\ell^\sigma$）。例如 $\Sigma x{:}A,B\lhd\max(a,\sup_xb)^\sigma$。

**递归子。** 动机 $C_s:\Pi\vec i\,(t:I_s\,\vec p\,\vec i),S'$，$S'$ 是 $\mathrm{Prop}$ 或任意 $\mathrm{Type}\langle g'\rangle$；小前提
$$m_c:\Pi\vec y\,\Pi\vec x\,\Pi\big(h_j:\Pi\vec z,C_{s_{c,j}}\,\vec u_{c,j}\,(x_j\vec z)\big)_j,\ C_{s_c}\,\vec t_c\,(c\,\vec p\,\vec y\,\vec x);$$
结论 $\mathrm{rec}_s\,\vec p\,\vec C\,\vec m\,\vec i\,t:C_s\,\vec i\,t$。
块在 $\mathrm{Prop}$ 中时 $S'=\mathrm{Prop}$，除非满足**大消去条件**：$q=1$，并且 $C=0$，或者 $C=1$ 且每个非递归字段 $y_i$ 或者 $Y_i:\mathrm{Prop}$，或者 $y_i$ 原样是 $\vec t_c$ 的一个分量。

**商。** 四个原始常量，$S$、$S'$ 各为 $\mathrm{Prop}$ 或某个 $\mathrm{Type}\langle g\rangle$：
```lean
Quot      : ∀ {α : S}, (α → α → Prop) → S
Quot.mk   : ∀ {α : S} (r : α → α → Prop), α → Quot r
Quot.lift : ∀ {α : S} {r : α → α → Prop} {β : S'} (f : α → β), (∀ a b, r a b → f a = f b) → Quot r → β
Quot.ind  : ∀ {α : S} {r : α → α → Prop} {β : Quot r → Prop}, (∀ a, β (Quot.mk r a)) → ∀ q, β q
```
下面简写成 $\mathrm{Quot}\,r$、$\mathrm{mk}\,a$、$\mathrm{lift}\,f\,h\,q$、$\mathrm{ind}$，$r:A\to A\to\mathrm{Prop}$。

### 3.5 等式规则

- 自反、对称、传递；对每种构造的合同（$\Pi$、$\lambda$ 的定义域也要相等）；$t\equiv t':T$ 且 $T\le T'$ 推出 $t\equiv t':T'$。
- (β) $(\lambda x{:}A.\,t)\,a\equiv t[a/x]$；(δ) $c\equiv t$；(ζ)。
- (ι) $\mathrm{rec}\,\vec p\,\vec C\,\vec m\,\vec t_c\,(c\,\vec p\,\vec y\,\vec x)\equiv m_c\,\vec y\,\vec x\,\big(\lambda\vec z.\,\mathrm{rec}\,\vec p\,\vec C\,\vec m\,\vec u_{c,j}\,(x_j\vec z)\big)_j$。
- (Q) $\mathrm{lift}\,f\,h\,(\mathrm{mk}\,a)\equiv f\,a$。
- (η) $f:\Pi x{:}A,B$ 时 $f\equiv\lambda x{:}A.\,f\,x$。
- (Proj) $(\mathrm{mk}\,\vec a\,\vec y).i\equiv y_i$，两边都要由 (T-Proj) 有类型；(η-S) 不在 $\mathrm{Prop}$ 中的结构体的项 $t$ 满足 $t\equiv\mathrm{mk}\,\vec a\,(t.1)\cdots(t.r)$，$r=0$ 时就是单元类型的 η。$\mathrm{Prop}$ 中的结构体用 (PI)。
- (PI) $p:\mathrm{Prop}$，$h,h':p$，则 $h\equiv h'$。
- (Lit) 自然数字面量 $n$ 是 $\mathrm{succ}^n\,\mathrm{zero}$ 的缩写，字符串字面量是它展开成的项（字符的表）的缩写，类型都照展开以后的项算。被加速的常量（`Nat.add`、`Nat.mul`、`Nat.div`、`Nat.gcd` 等若干个〔只凭记忆〕）作用在自然数字面量上，等于算出的字面量或 `true`、`false`，条件见第 2.4 节：`Nat.add`、`Nat.mul` 就是清单上的定义，其余常量的每个副本先要有它自己的定值句的证明。

K 规则不单列：无字段的归纳谓词，$h$ 与构造子由 (PI) 相等，再用 (ι)。**等式规则只有以上这些**，核的其他归约（第 2.2 节第 5 条）不许用。

**$\mathrm{Type}\langle g\rangle\equiv\mathrm{Type}\langle g'\rangle$ 只在 $g=g'$ 时成立。** 所以等式检查必须在带标注的项上做，不能擦掉标注再比较。

### 3.6 与 Lean 的差别

| | Lean | $\mathrm L^\sharp$ |
| --- | --- | --- |
| $\Pi x{:}A,B$ 的层级 | $\max(u,v)$ | $\max(a+1,b)$；$b$ 是极限或刚过极限时另计 |
| `Type u` 对幂 $X\to\mathrm{Prop}$ | 封闭 | 只有 $\mathrm{Type}\langle\omega\rangle$ 封闭 |
| `Type u` 对 $\Sigma n{:}\mathbb N,F\,n$ | 封闭 | 只有 $g\ne\omega$ 时封闭 |
| 累积性 | 无 | $\mathrm{Type}\langle g\rangle\le\mathrm{Type}\langle g'\rangle$，余域协变 |
| 命题内的量词 | 任意类型 | 任意类型，包括 $\mathrm{Type}\langle g\rangle\to\mathrm{Type}\langle g'\rangle$ |

Lean 的每个 `Type u` 同时对幂与无界的和封闭，相当于一个不可达基数。两座塔里没有这样的层。整个判据就是找出证明在哪里真的同时用了这两种封闭性。

---

## 4. 解释

固定一棵推导树 $\mathcal D$（环境 $E^\sharp$ 连同它的全部判断）。其中的级与层数式只有有限个，中间步骤里的也算。取数字 $n\ge1$，使它们以及各 $g+1$（$g$ 是其中的级）都不超过 $\omega+n$。以下在 $\mathcal T(\prec)$ 加 (GWO$_{\omega+n}$) 内部工作，$W=\mathbf V_{\omega+n}$ 如第 1 节。

**约定**：项是元层面的有限对象。$\llbracket t\rrbracket\rho$ 对项 $t$ 在元层面递归定义，$\rho$ 把变元送到 $W$；对每个 $t$，它是 $\mathcal T(\prec)$ 的一个可定义函数。若所写的集合不是 $W$ 的元素，值取 $\varnothing$（对可推导的判断不会发生）。

### 4.1 基本子句

$$\llbracket x\rrbracket\rho=\rho(x),\quad\llbracket\mathrm{Prop}\rrbracket=\{\hat0,\hat1\}=\{\varnothing,\{\varnothing\}\},\quad\llbracket\mathrm{Type}\langle g\rangle\rrbracket=\mathbf V_g,$$
$$\llbracket\Pi x{:}A,B\rrbracket\rho=\Pi(\llbracket A\rrbracket\rho,\,a\mapsto\llbracket B\rrbracket\rho[x{\mapsto}a]),\quad\llbracket\lambda x{:}A.\,t\rrbracket\rho=\operatorname{lam}(\llbracket A\rrbracket\rho,\,a\mapsto\llbracket t\rrbracket\rho[x{\mapsto}a]),$$
$$\llbracket f\,a\rrbracket\rho=\operatorname{app}(\llbracket f\rrbracket\rho,\llbracket a\rrbracket\rho).$$
定义、定理、`opaque` 常量取定义体的值。其余常量见 4.2–4.4。

**引理 4.1.** (1) $\llbracket t[a/x]\rrbracket\rho=\llbracket t\rrbracket\rho[x{\mapsto}\llbracket a\rrbracket\rho]$；$\llbracket t\rrbracket\rho$ 只依赖 $\rho$ 在 $\mathrm{FV}(t)$ 上的值。(2) 若对一切 $a\in A$ 有 $B(a)\in\{\varnothing,\{\varnothing\}\}$，则 $\Pi(A,B)$ 是 $\{\varnothing\}$（当一切 $B(a)=\{\varnothing\}$）或 $\varnothing$（否则）；$\operatorname{lam}(A,a\mapsto\varnothing)=\varnothing$。

证明。(1) 对 $t$ 归纳，子句都是复合式的。(2) $f\in\Pi(A,B)$ 时每个 $\operatorname{app}(f,a)\in B(a)$，所以是 $\varnothing$，$f=\operatorname{lam}(A,a\mapsto\varnothing)=\varnothing$。∎

所以命题的值是真值，证明的值都是 $\varnothing$，到 $\mathrm{Prop}$ 的 $\Pi$（非直谓）与到 $\mathrm{Type}$ 的 $\Pi$ 用同一个子句。这就是第 1.5 节那种函数编码的用处。

### 4.2 归纳类型：不在 $\mathrm{Prop}$ 中的块

固定参数值。下面 $\vec Y_c$、$\vec Z_{c,j}(\vec y)$、$\vec u_{c,j}(\vec y,\vec z)$、$\vec t_c(\vec y)$ 都指解释后的值；$\vec y\in\vec Y_c$ 指 $\vec y$ 逐个属于（依赖的）字段类型。

**路径。** $W$ 中非空集合的有限序列 $(d_0,\dots,d_{l-1})$（$l$ 是变元）编码为 $\{\langle\hat i,x\rangle:i<l,\ x\in d_i\}$，这样的集合叫**路径**。因为 $d_i$ 都非空，路径决定 $l$ 与各 $d_i$。$\epsilon:=\varnothing$ 是空路径，$d\frown p$ 是在路径 $p$ 前面加上 $d$。用到的 $d$ 都是**方向** $[j;\vec z]$，$j\ge1$，$\vec z\in\vec Z_{c,j}(\vec y)$（记号见第 1.4 节）；$\vec z$ 的长度由 $c,j$ 决定，$[j;\vec z]$ 非空。对每个 $\delta$，编码在 $\mathbf V_\delta$ 中，当且仅当各 $d_i\in\mathbf V_\delta$：$\delta$ 是后继时两边都是说各 $d_i$ 的元素在前一层中（引理 1.3 第 2 条，(V2)）；$\delta=0$ 时，元素 $\langle\hat i,x\rangle$ 在 $\mathbf V_0$ 中当且仅当 $x$ 在（引理 1.3 第 2 条），编码是有限个集合的并，它有限当且仅当各 $d_i$ 有限（对 $l$ 归纳）；$\delta=\omega$ 时有限个 $d_i$ 都在同一个 $\mathbf V_k$ 中（对 $l$ 归纳），化到后继的情形。所以方向 $d$ 与路径 $p$ 都在 $\mathbf V_\delta$ 中时，$d\frown p$ 也在。

**树。** 设 $\vec y\in\vec Y_c$。说 $T\in W$ 是 $(c,\vec y)$**-结点**，指
- $\{x:\langle\epsilon,x\rangle\in T\}=[c;\vec y]$（**标签**）；
- $T$ 的其余元素都形如 $\langle[j;\vec z]\frown p,x\rangle$，$1\le j\le m_c$，$\vec z\in\vec Z_{c,j}(\vec y)$，$p$ 是路径。

它的**子树**是 $T/(j,\vec z):=\{\langle p,x\rangle:p\text{ 是路径},\ \langle[j;\vec z]\frown p,x\rangle\in T\}$。

$T$ 决定这一切。标签由 $T$ 读出，$c$ 与 $\vec y$ 由标签读出（引理 1.3a；$\vec y$ 的长度由 $c$ 决定）。$T$ 的每个元素决定它的路径与 $x$（引理 1.3），路径决定它的第一个方向，方向决定 $j$ 与 $\vec z$（引理 1.3a；$\vec z$ 的长度由 $c,j$ 决定）。反过来
$$T=\{\langle\epsilon,x\rangle:x\in[c;\vec y]\}\cup\bigcup_{j,\vec z}\{\langle[j;\vec z]\frown p,x\rangle:\langle p,x\rangle\in T/(j,\vec z)\},$$
所以 $c,\vec y$ 与各子树也决定 $T$。

例。`inductive Tm | var (n : Nat) | bot`。`Nat.zero` 的值是 $\{\langle\epsilon,x\rangle:x\in[1;]\}=\{\langle\varnothing,\varnothing\rangle\}=\hat1$。`var 0` 的标签是 $[1;\hat1]=\langle\hat1,\hat1\rangle=\hat2$，`bot` 的标签是 $[2;]=\langle\hat2,\varnothing\rangle=\{\varnothing,\{\hat1\}\}$，两者不同。假如标签写成平的组 $\langle\hat c,\vec y\rangle$，`bot` 的标签就是 $\hat2$，两个构造子有同一个值，引理 4.2 的唯一性不成立（攻击 A22）。

令 $\mathcal T_I$ 是 $W$ 的满足下面条件的最小子集（一切满足条件的子集之交；它们是层 $\omega+n+1$ 的对象，$W$ 自己满足条件）：

> (G) 若 $T$ 是 $(c,\vec y)$-结点，$\vec y\in\vec Y_c$，并且对一切 $j\le m_c$、$\vec z\in\vec Z_{c,j}(\vec y)$ 有 $[s_{c,j};\vec u_{c,j}(\vec y,\vec z),T/(j,\vec z)]\in\mathcal T_I$，则 $[s_c;\vec t_c(\vec y),T]\in\mathcal T_I$。

$$\llbracket I_s\rrbracket(\vec i):=\{T:[s;\vec i,T]\in\mathcal T_I\}.$$

这里 $\vec i$ 的长度由 $s$ 决定，所以 $[s;\vec i,T]$ 决定 $s,\vec i,T$。

> **引理 4.2.**
> 1. **（反演）** $[s;\vec i,T]\in\mathcal T_I$ 时，有唯一的 $c,\vec y$ 使它由 (G) 得到，并且各子树满足 (G) 的前提。
> 2. **（层数）** 设 $\gamma$ 是 (R-I) 的值（在这组参数处取值）。则 $\llbracket I_s\rrbracket(\vec i)\in\mathbf V_\gamma$。
> 3. **（递归）** 给定动机 $C_s$ 与小前提 $m_c$（取值在各自的类型中），对每个 $[s;\vec i,T]\in\mathcal T_I$ 恰有一个 $v=\operatorname{Rec}_s(\vec i,T)\in C_s(\vec i,T)$，使得对 $(c,\vec y)$-结点 $T$ 有
> $$\operatorname{Rec}_{s_c}(\vec t_c,T)=\operatorname{app}\Big(m_c,\ \vec y,\ \big(\operatorname{lam}_{\vec z}T/(j,\vec z)\big)_j,\ \big(\operatorname{lam}_{\vec z}\operatorname{Rec}_{s_{c,j}}(\vec u_{c,j},T/(j,\vec z))\big)_j\Big).$$

证明。

1. 存在：$\mathcal T_I$ 中由 (G) 的某个实例得到、且该实例的前提在 $\mathcal T_I$ 中成立的元素，组成一个满足 (G) 的子集，所以是全部。唯一：$T$ 决定 $c,\vec y$。

2. 证明 $\{[s;\vec i,T]\in W:T\in\mathbf V_{\gamma^-}\}$ 满足 (G)，其中 $\gamma=\gamma^-+1$（$\gamma$ 总是后继）。于是 $\llbracket I_s\rrbracket(\vec i)\subseteq\mathbf V_{\gamma^-}$，由 (V2) 它在 $\mathbf V_\gamma$ 中。设 $T$ 的子树都在 $\mathbf V_{\gamma^-}$ 中。标签 $[c;\vec y]$ 与方向 $[j;\vec z]$ 在 $\mathbf V_\delta$ 中，当且仅当它们的各个分量都在（引理 1.3a 第 2 条）；下面不再逐次引用。

   *有限分支*，$\gamma=\ell^\sigma$。方向是 $[j;]\in\mathbf V_0$，子树只有 $m_c$ 个。
   - $\gamma=1$：字段都在 $\mathbf V_0$ 中，标签也是。子树在 $\mathbf V_0$ 中，它的元素 $\langle p,x\rangle$ 也在，所以 $p$、$x$ 与 $[j;]\frown p$ 都在。$T$ 是有限个有限集的并，元素在 $\mathbf V_0$ 中，所以 $T\in\mathbf V_0$。
   - $\gamma=\omega+1$（$\ell$ 是 $\omega$ 或 $\omega+1$）：字段都在 $\mathbf V_\omega$ 中，标签也是；子树在 $\mathbf V_\omega$ 中。它们只有固定的有限个，都在某个 $\mathbf V_k$（$k\ge1$）中，所以 $T\in\mathbf V_k\subseteq\mathbf V_\omega$。
   - 其余 $\gamma=\gamma_2+2$：字段在 $\mathbf V_{\gamma_2+1}$ 中，标签也是，所以标签的元素在 $\mathbf V_{\gamma_2}$ 中；子树的元素 $\langle p,x\rangle\in\mathbf V_{\gamma_2}$，所以 $p$、$x$ 与 $[j;]\frown p$ 也在。所以 $T\subseteq\mathbf V_{\gamma_2}$，$T\in\mathbf V_{\gamma_2+1}$。

   *一般分支*，$\gamma=\max(2,z^\sigma+1,\ell^\sharp)$，所以 $\gamma=\gamma_2+2$，$\gamma_2$ 可以是 $\omega$。
   - 分支类型的元素在 $\mathbf V_{z'}$ 中，$z'+1=z^\sigma\le\gamma_2+1$，所以方向 $[j;\vec z]$ 在 $\mathbf V_{\gamma_2}$ 中。
   - 标签的元素：$\ell=1$ 时标签在 $\mathbf V_0$，元素也在 $\mathbf V_0$；$\ell=\lambda+2$ 时标签在 $\mathbf V_{\lambda+1}$，元素在 $\mathbf V_\lambda$，$\lambda\le\gamma_2$；$\ell\in\{\omega,\omega+1\}$ 时标签与元素在 $\mathbf V_\omega$ 中，而 $\gamma_2\ge\omega$。
   - 子树的元素 $\langle p,x\rangle$ 在 $\mathbf V_{\gamma_2}$ 中，所以 $p$、$x$ 与 $[j;\vec z]\frown p$ 也在。所以 $T\subseteq\mathbf V_{\gamma_2}$，$T\in\mathbf V_{\gamma_2+1}=\mathbf V_{\gamma^-}$。

3. 令 $\mathcal R$ 是 $W$ 的最小子集，满足：若 $\vec y\in\vec Y_c$，$T$ 是 $(c,\vec y)$-结点，$V_j\in\Pi(\vec z\in\vec Z_{c,j}(\vec y))\,C_{s_{c,j}}(\vec u_{c,j},T/(j,\vec z))$，并且对一切 $j,\vec z$ 有 $[s_{c,j};\vec u_{c,j},T/(j,\vec z),\operatorname{app}(V_j,\vec z)]\in\mathcal R$，则 $[s_c;\vec t_c(\vec y),T,\operatorname{app}(m_c,\vec y,(\operatorname{lam}_{\vec z}T/(j,\vec z))_j,(V_j)_j)]\in\mathcal R$。与第 1 条同样，$\mathcal R$ 的每个元素都由这条规则得到。
   考虑 $\mathcal T_I$ 中满足“恰有一个 $v$ 使 $[s;\vec i,T,v]\in\mathcal R$，且 $v\in C_s(\vec i,T)$”的元素。它们满足 (G)：设各子树有唯一的值 $v_{j,\vec z}$，令 $V_j:=\operatorname{lam}_{\vec z}v_{j,\vec z}$。$V_j$ 的类型是小前提类型中 $h_j$ 的类型，有层数 $\le\omega+n$，由引理 1.5，$V_j$ 存在且在该类型中。所以值存在，并且在 $C_{s_c}(\vec t_c,T)$ 中。唯一：$T$ 决定 $c,\vec y$ 与各子树，所以另一个值只能来自另一组 $V'_j$；由归纳假设 $\operatorname{app}(V'_j,\vec z)=v_{j,\vec z}$，而 $V'_j=\operatorname{lam}_{\vec z}\operatorname{app}(V'_j,\vec z)=V_j$。∎

常量的值：$\llbracket I_s\rrbracket$ 是对参数、指标取 $\operatorname{lam}$；$\llbracket c\rrbracket$ 把 $\vec p,\vec y,\vec x$ 送到子树为 $\operatorname{app}(x_j,\vec z)$ 的 $(c,\vec y)$-结点 $T$，即上面那个等式右边的集合，其中 $T/(j,\vec z)$ 换成 $\operatorname{app}(x_j,\vec z)$。它存在：第 2 条的计算说明它的元素都在某个 $\mathbf V_\delta$（$\delta<\omega+n$）中，用 (V3)。它的子树真的是 $\operatorname{app}(x_j,\vec z)$，因为 $\mathcal T_I$ 中的树的元素都形如 $\langle p,x\rangle$，$p$ 是路径；由 (G) 它属于 $\llbracket I_{s_c}\rrbracket(\vec t_c)$。$\llbracket\mathrm{rec}_s\rrbracket$ 是对各变元取 $\operatorname{lam}$ 的 $\operatorname{Rec}_s$。不在 $\mathrm{Prop}$ 中的结构体，元素恰是 $\{\langle\epsilon,x\rangle:x\in[1;\vec y]\}$，$\vec y\in\vec Y_1$；第 $i$ 个投影由标签 $[1;\vec y]$ 读出 $y_i$。$\mathrm{Prop}$ 中的结构体，投影的值是 $\varnothing$。

### 4.3 归纳谓词

固定参数值。$\mathcal P\subseteq W$ 是最小的集合，使：$\vec y\in\vec Y_c$，且对一切 $j,\vec z$ 有 $[s_{c,j};\vec u_{c,j}(\vec y,\vec z)]\in\mathcal P$，则 $[s_c;\vec t_c(\vec y)]\in\mathcal P$。令 $\llbracket I_s\rrbracket(\vec i)=\{\varnothing\}$（$[s;\vec i]\in\mathcal P$ 时）或 $\varnothing$（否则）。构造子的值是 $\varnothing$。

由此逐条得到（普通的真值表）：$\llbracket a=b\rrbracket=\{\varnothing\}$ 当且仅当 $\llbracket a\rrbracket=\llbracket b\rrbracket$；`True`、`False`、`And`、`Or`、`Iff`、`Exists`、`Nonempty` 按字面读。这里说的都是第 2.4 节清单上的定义。

**到 $\mathrm{Prop}$ 的递归子**：值是 $\varnothing$。要验证 $[s;\vec i]\in\mathcal P$ 时 $\varnothing\in C_s(\vec i,\varnothing)$：满足它的元素组成的集合对生成规则封闭，因为这时 $\varnothing$ 属于 $x_j$ 与 $h_j$ 的类型，$\operatorname{app}(m_c,\dots)$ 是 $C_{s_c}(\vec t_c,\varnothing)$ 的元素，这个真值就是 $\{\varnothing\}$。

**大消去**（$q=1$，$C\le1$，所以下面的组长度固定，用普通的组就够）：令 $\mathcal R\subseteq W$ 是最小的集合，使：$\vec y\in\vec Y_1$，$V_j\in\Pi(\vec z)\,C(\vec u_j,\varnothing)$，且对一切 $j,\vec z$ 有 $\langle\vec u_j(\vec y,\vec z),\operatorname{app}(V_j,\vec z)\rangle\in\mathcal R$，则 $\langle\vec t_1(\vec y),\operatorname{app}(m_1,\vec y,\vec\varnothing,\vec V)\rangle\in\mathcal R$。对 $[1;\vec i]\in\mathcal P$，$\mathcal R$ 中恰有一个值：由大消去条件，$\vec i=\vec t_1(\vec y)$ 决定 $\vec y$（每个 $y_k$ 或者是证明，值为 $\varnothing$，或者是 $\vec i$ 的一个分量），其余与引理 4.2 第 3 条相同。`Eq.rec`、`Acc.rec`、`And.rec`、`False.rec` 都在此列。

### 4.4 商、选择、另外两条公理

**商。** $A=\llbracket A\rrbracket\rho$。令 $\sim$ 是 $A$ 上包含 $\{(a,b):\llbracket r\,a\,b\rrbracket=\{\varnothing\}\}$ 的最小等价关系，$[a]$ 是 $a$ 的等价类中 $\prec$-最小的元素（(V6)）。$\llbracket\mathrm{Quot}\,r\rrbracket:=\{[a]:a\in A\}\subseteq A$，$\mathrm{mk}\,a\mapsto[a]$，$\mathrm{lift}\,f\,h\,q\mapsto\operatorname{app}(f,q)$，$\mathrm{ind}\mapsto\varnothing$。

- 层数：$A$ 的子集与 $A$ 同层，代价是零。用等价类的集合代替最小代表也可以，但要多一层。
- (Q)：$h$ 的类型非空，所以 $\{(a,b):f(a)=f(b)\}$ 是包含 $r$ 的等价关系，$f([a])=f(a)$。
- $\mathrm{ind}$：每个 $q\in\llbracket\mathrm{Quot}\,r\rrbracket$ 等于 $[q]$。
- $S=\mathrm{Prop}$ 时 $A$ 是 $\varnothing$ 或 $\{\varnothing\}$，所以 $\llbracket\mathrm{Quot}\,r\rrbracket=A$，仍是真值，$\mathrm{mk}\,a$ 的值是 $\varnothing$，以上各条照样成立。

**选择。** $\llbracket\mathrm{choice}\rrbracket:=\operatorname{lam}(A\in\mathbf V_g,\operatorname{lam}(h\in\llbracket\mathrm{Nonempty}\,A\rrbracket,\min{}_\prec A))$。$\llbracket\mathrm{Nonempty}\,A\rrbracket\ne\varnothing$ 时 $A\ne\varnothing$，最小元存在。这是 $S=\mathrm{Type}\langle g\rangle$ 的情形。$S=\mathrm{Prop}$ 时把 $\mathbf V_g$ 换成 $\llbracket\mathrm{Prop}\rrbracket$：$A$ 是 $\varnothing$ 或 $\{\varnothing\}$，最小元只能是 $\varnothing$，两层 $\operatorname{lam}$ 都是空集（引理 4.1 第 2 条），所以值是 $\varnothing$，与它是命题的证明相符。

**`propext`**：$\llbracket a\leftrightarrow b\rrbracket=\{\varnothing\}$ 时两个真值相等。**`Quot.sound`**：$r\,a\,b$ 为真时 $[a]=[b]$。两条公理的值都是 $\varnothing$。`funext` 在 Lean 中由 `Quot.sound` 推出〔只凭记忆〕，这里它直接为真：$f=\operatorname{lam}(A,a\mapsto\operatorname{app}(f,a))$。

〔推导·完整〕：第 4 节（互递归块与指标已包括在内）。嵌套归纳类型见第 5.4 节。

---

## 5. 可靠性

### 5.1 判断的语义

$\rho\models\Gamma$ 指 $\rho(x_i)\in\llbracket A_i\rrbracket\rho$ 对一切 $i$ 成立。
- $\Gamma\models T\lhd k$（或 $\omega+j$）：对一切 $\rho\models\Gamma$，$\llbracket T\rrbracket\rho\in\mathbf V_k$（或 $\mathbf V_{\omega+j}$）。
- $\Gamma\models T\lhd\phi(X)$：对一切 $\rho\models\Gamma$ 有数 $k\ge1$，使每个在 $X$ 上与 $\rho$ 相同的 $\rho'\models\Gamma$ 满足 $\llbracket T\rrbracket\rho'\in\mathbf V_k$。
- $\Gamma\models t:T$：$\llbracket t\rrbracket\rho\in\llbracket T\rrbracket\rho$。
- $\Gamma\models t\equiv t':T$：$\llbracket t\rrbracket\rho=\llbracket t'\rrbracket\rho\in\llbracket T\rrbracket\rho$。
- $\Gamma\models T\le T'$：$\llbracket T\rrbracket\rho\subseteq\llbracket T'\rrbracket\rho$。

> **定理 5.1.** $\mathcal D$ 中每个判断都在上述意义下成立，且这一点（对每个判断一条）是 $\mathcal T(\prec)+(\mathrm{GWO}_{\omega+n})$ 的定理。

对 $\mathcal D$ 在元层面归纳。

### 5.2 层数与类型规则

**引理 5.2（上界）.** 设 $\Gamma,x{:}A\models B\lhd b$，$\hat b=\sup_xb$。对 $\rho\models\Gamma$，一切 $\llbracket B\rrbracket\rho[x{\mapsto}a]$（$a\in\llbracket A\rrbracket\rho$）都在 $\mathbf V_\beta$ 中：$\hat b$ 是 $k,\omega,\omega+j$ 时 $\beta=\hat b$；$\hat b=\phi(X)$ 时 $\beta$ 是一个数，它可以取得对一切在 $X$ 上与 $\rho$ 相同的 $\rho'\models\Gamma$ 同时适用。

证明。只有 $b=\phi(X)$ 要说明。$x\in X$：每个值在某个 $\mathbf V_k$ 中，所以在 $\mathbf V_\omega$ 中。$x\notin X$：若有某个 $\rho'$（在 $X$ 上与 $\rho$ 相同）与 $a'\in\llbracket A\rrbracket\rho'$，对 $\rho'[x{\mapsto}a']$ 用定义得到数 $k$，它对一切在 $X$ 上相同的赋值适用；若没有，陈述是空的。∎

| 规则 | 理由 |
| --- | --- |
| (R-P) | 真值在 $\mathbf V_0\subseteq\mathbf V_1$ 中 |
| (R-S) | $\{\hat0,\hat1\}\in\mathbf V_0$；$\mathbf V_g\subseteq\mathbf V_g$，所以 $\mathbf V_g\in\mathbf V_{g+1}$（(V3)） |
| (R-E) | $\llbracket\mathrm{Type}\langle g\rangle\rrbracket=\mathbf V_g$ |
| (R-E$\omega$) | $\llbracket t\rrbracket\rho\in\mathbf V_\omega=\bigcup_k\mathbf V_k$，且只依赖 $\mathrm{FV}(t)$（引理 4.1） |
| (R-Π) | 引理 5.2 与引理 1.5；$A$ 的层数是 $1,2,\dots,\omega+1,\dots$ 之一，不会是 $\omega$ |
| (R-I) | 引理 4.2 第 2 条；层数式是 $\phi(X)$ 时，各部分取引理 5.2 给出的数 |
| (R-Q) | $\llbracket\mathrm{Quot}\,r\rrbracket\subseteq\llbracket A\rrbracket$ |
| (R-C)(R-W) | 值相等；$\mathbf V_\gamma$ 递增 |
| (T-S)(T-S$\omega$) | $\mathbf V_e\subseteq\mathbf V_g$；有限层数的值在 $\mathbf V_\omega$ 中 |
| (Π-P) | 引理 4.1 第 2 条 |
| (Lam) | 引理 1.5：$A,B$ 有层数，$\Pi$ 的层数 $\le\omega+n$ |
| (App) | $f\in\Pi(A,B)$、$a\in A$ 时 $\operatorname{app}(f,a)\in B(a)$；引理 4.1 第 1 条 |
| (T-Proj) | 不在 $\mathrm{Prop}$ 中：$\llbracket t\rrbracket=\{\langle\epsilon,x\rangle:x\in[1;\vec y]\}$，$\vec y\in\vec Y_1$，$\llbracket t.k\rrbracket=y_k$，所以 $\llbracket t.i\rrbracket$ 在 $Y_i$ 于 $t.1,\dots,t.(i-1)$ 处的值中（引理 4.1 第 1 条）。在 $\mathrm{Prop}$ 中：$\llbracket I\,\vec a\rrbracket\ne\varnothing$ 给出满足各字段的 $\vec y$；$Y_i$ 只提到允许投影的证明字段，它们的值都是 $\varnothing=\llbracket t.j\rrbracket$，所以 $Y_i$ 的值是 $\{\varnothing\}$，含 $\llbracket t.i\rrbracket=\varnothing$ |
| (Sub)、$\le$ | $\mathbf V_g\subseteq\mathbf V_{g'}$；定义域相同时 $\Pi(A,B)\subseteq\Pi(A,B')$ |
| (Subst) | 引理 4.1 第 1 条。$\phi(X)$ 的情形：在 $(X\setminus\{x\})\cup\mathrm{FV}(a)$ 上相同的两个赋值，扩展后在 $X$ 上相同 |
| 归纳类型的形成、构造子、递归子 | 引理 4.2、第 4.3 节；(R-I) 的前提使 $\vec X,\vec Y,\vec Z,\vec u,\vec t$ 在解释 $I$ 以前就有值，而且不依赖递归字段 |
| 商、选择、两条公理 | 第 4.4 节 |

### 5.3 等式规则

| 规则 | 理由 |
| --- | --- |
| 自反、对称、传递、合同 | 值由各部分的值决定（$\Pi,\lambda$ 要求定义域的值相等） |
| β | $\operatorname{app}(\operatorname{lam}(A,F),a)=F(a)$，$a\in A$（引理 1.4）；引理 4.1 |
| δ、ζ | 定义；引理 4.1 |
| η | $f\in\Pi(A,B)$ 时 $f=\operatorname{lam}(A,a\mapsto\operatorname{app}(f,a))$（第 1.5 节） |
| ι | 引理 4.2 第 3 条；$x_j\in\Pi(\vec z)I(\vec u)$，所以 $\operatorname{lam}_{\vec z}T/(j,\vec z)=\operatorname{lam}_{\vec z}\operatorname{app}(x_j,\vec z)=x_j$。大消去的归纳谓词：第 4.3 节 |
| K | 无关证明的值相同，再用 ι |
| (Q) | 第 4.4 节 |
| (Proj) | 不在 $\mathrm{Prop}$ 中：$\mathrm{mk}\,\vec a\,\vec y$ 的标签是 $[1;\vec y]$，读出 $y_i$（引理 1.3a）。在 $\mathrm{Prop}$ 中：两边都是 $\varnothing$ |
| (η-S)、单元 η | 不在 $\mathrm{Prop}$ 中的结构体，元素由标签 $[1;\vec y]$ 决定，$\vec y$ 就是各投影；$r=0$ 时唯一的元素是 $\{\langle\epsilon,x\rangle:x\in[1;]\}$ |
| (PI) | 证明的值都是 $\varnothing$ |
| (Lit) 字面量 | 只是缩写，两边是同一个项 |
| (Lit) 直接求值 | 见下 |

**直接求值。** 设 $c$ 是被加速的常量的一个副本，$\vec m$ 是字面量，$r$ 是算出的结果，要证 $\llbracket c\,\vec m\rrbracket=\llbracket r\rrbracket$。`Nat` 是清单上的定义（第 2.4 节），字面量 $m$ 的值是 $\nu(m)$；$\nu$ 与 $\bar c$ 见第 6.1 节，那里只用第 4 节的值，不用本节（$c$ 取值在 `Bool` 中时，$\bar c$ 的值是真或假）。
- $c$ 是 `Nat.add`、`Nat.mul`：由第 6.1 节，$\overline+$、$\overline\cdot$ 就是层 0 的 $+$、$\cdot$。
- 其余的 $c$：归纳按声明的先后进行。这个副本的定值句 $\chi_c$ 的闭证明在更前面的声明里，那里没有用到 $c$ 的直接求值，所以由归纳假设 $\llbracket\chi_c\rrbracket=\{\varnothing\}$。$\chi_c$ 只用清单上的名字与 $c$ 写成，照第 6.3 节末对算术句的归纳，它说的就是 $\bar c$ 满足 $\chi_c$。由定值句的定义，$\bar c(\vec m)=r$；这一步只用第一座塔，不影响第 5.5 节的层数。

直接求值在推导树里只算一步。自然数字面量展开以后，只多出 $\mathrm{succ}:\mathrm{Nat}\to\mathrm{Nat}$ 一类的判断，层数不超过 $2$。所以第 4 节的 $n$ 从不展开的推导树读出，与字面量的大小无关，检查器不必真的展开它；只用有限级的证明取 $n=1$。字符串字面量照展开以后的项算。

以上逐条完成定理 5.1 的归纳。∎

〔推导·完整〕：定理 5.1。

### 5.4 嵌套归纳类型

设 $I$ 的某个构造子有字段 $\Pi\vec z,J\,\vec D\,\vec t$，$J$ 是先前声明的归纳类型（例如 `List`），参数 $\vec D$ 提到 $I$。核先造互递归块 $B^+=(I,J')$：$J'$ 的构造子是 $J$ 的构造子，以 $\vec D$ 代入参数，再把 $J\,\vec D$ 换成 $J'$；正性在 $B^+$ 上查；递归子仍按原来的 $J$ 陈述〔只凭记忆〕。证书里也这样做：$B^+$ 连同它的常量是推导树的一部分，(R-I) 的前提对 $B^+$ 查，层数按 $B^+$ 算。

**单层嵌套〔复核补〕，以上一段的描述为前提。** 按第 4.2 节解释 $B^+$，得到 $I^*$ 与 $J'^*$。令 $\llbracket I\rrbracket:=I^*$，$S:=\llbracket J\rrbracket(\llbracket\vec D\rrbracket)$。$J$ 的构造子 $c$ 的字段代入 $\vec D$ 以后有三种：
- (a) 不提到 $I$；
- (b) $\Pi\vec z,J\,\vec D\,\vec t$，即 $J$ 的递归字段；
- (c) $\Pi\vec z,I\,\vec t$，来自参数。它在 $S$ 一侧是标签里的字段，在 $J'^*$ 一侧是递归字段。

由 (R-I) 对 $B^+$ 的前提，(a) 类字段的类型、各 $\vec Z$ 与指标都不依赖 (b)(c) 类字段。令 $R$ 是 $S$ 与 $J'^*$ 之间（指标相同）满足下面条件的最小关系：$(c(\vec v),c'(\vec v'))\in R$，只要 (a)(c) 类字段相同，并且 (b) 类字段对一切 $\vec z$ 有 $(\operatorname{app}(v_j,\vec z),\operatorname{app}(v'_j,\vec z))\in R$。
- $S$ 的每个元素恰有一个伙伴：对 $J$ 的树归纳，用引理 4.2 第 1 条的反演。
- $J'^*$ 的每个元素恰有一个伙伴：对 $B^+$ 的树归纳，对 $I$ 的部分取恒真的谓词。

所以 $R$ 是双射 $h:S\to J'^*$ 的图，并且 $h$ 与构造子交换：$h(c(\vec v))=c'(\vec v')$，其中 (b) 类字段是 $v'_j=\operatorname{lam}_{\vec z}h(\operatorname{app}(v_j,\vec z))$，其余字段不变。

常量这样取值。$I$ 的构造子 $k$ 把嵌套字段 $l$ 换成 $\operatorname{lam}_{\vec z}h(\operatorname{app}(l,\vec z))$，再造结点。递归子用 $B^+$ 的 $\operatorname{Rec}$：$J$ 部分的动机取 $C_J\circ h^{-1}$，小前提先用 $h^{-1}$ 把子树换回 $J$ 的写法，$\mathrm{rec}_J(v):=\operatorname{Rec}(h(v))$。以 `List` 为例（$c$ 是 `cons`，$k$ 带一个字段 $l$），ι 规则
$$\mathrm{rec}_I(k\,l)=m_k(l,\mathrm{rec}_J\,l),\qquad\mathrm{rec}_J(c\,a\,l)=m_c(a,l,\mathrm{rec}_I\,a,\mathrm{rec}_J\,l)$$
由 $h$ 与构造子交换得到；一般情形逐个字段相同。

**多层嵌套**（字段是 `List (List I)`，或 $J$ 自己也是嵌套的）：辅助类型有限多个，按“参数的子项在前、先声明的在前”的次序逐个造 $h$。〔推导·概要〕

### 5.5 用了 $\mathcal T$ 的哪些层

第 1、4、5、6 节只用到第一座塔（层号是变元）与第二座塔中固定的几层：

| 对象 | 所在的层 |
| --- | --- |
| $J(k)$、$J_{k,l}$（$L_\omega$ 上的关系，第 1.2 节） | $\omega+3$ |
| 递归函数 $k\mapsto J(k)$、$l\mapsto J_{k,l}$（选择说明引理 2.1：从 $\mathbb N$ 到层 $\nu$ 的函数是层 $\nu+3$ 的对象） | $\omega+6$ |
| $W$，与 $W$ 的子集 $\mathcal T_I$、$\mathcal P$、$\mathcal R$ 等 | $\omega+n+1$ |
| 取值在 $W$ 中的递归函数 $m\mapsto\hat m$，第 6.1 节的 $\nu$ | $\omega+n+3$ |

$n\ge1$，所以都不超过 $\omega+n+5$。(GWO) 只用一层 $\omega+n$。所以：

> **推论 5.3.** 定理 5.1 的每条结论都是 $\mathcal T_{n'}(\prec)+\mathrm{AC}^+_{n'}$ 的定理，$n'=n+6$。

因此从通过的环境出发时，选择说明的**定理 A 可以直接用**，不必经过定理 B（那里的 $n$ 由紧致性给出，没有上界）。这里 $n$ 由推导树读出；要压住的是树里全部的级、层数式与各 $g+1$，不只是声明里写着的级。

---

## 6. 末步：从 `Rψ` 到 $\Phi$

### 6.1 自然数

`Nat` 在 `Type` 中（标准声明条件），是有两个构造子、有限分支的块，$\llbracket\mathrm{Nat}\rrbracket\in\mathbf V_1$。对自然数递归定义 $\nu(0)=\llbracket\mathrm{zero}\rrbracket$，$\nu(m+1)=\operatorname{app}(\llbracket\mathrm{succ}\rrbracket,\nu(m))$。由引理 4.2 第 1 条 $\nu$ 是单射；由最小性它是到 $\llbracket\mathrm{Nat}\rrbracket$ 上的满射。对项 $f:\mathrm{Nat}\to\mathrm{Nat}$ 写 $\bar f:=\nu^{-1}\circ\llbracket f\rrbracket\circ\nu$，多元同理。由 (T2c)(T7) 与 `Nat.add`、`Nat.mul` 的递归等式（标准声明条件，第 2.4 节），$\overline{+}$、$\overline{\cdot}$ 是层 0 的 $+$、$\cdot$。

### 6.2 五个图

设 $f$ 是 `pw a`、`fact`、`rhsA e`、`isq`、`bl` 之一。清单上的定义给出（作为 $\llbracket\cdot\rrbracket$ 中的等式，因为 $\equiv$ 与 `=` 都被保持）
$$\bar f(0)=g_0,\qquad\bar f(u+1)=H(u,\bar f(u)),$$
$H$ 依次是 $v\cdot a$；$v\cdot(u+1)$；$(u+1)v+\overline{\mathtt{pw}}(e,u+1)$；若 $(v+1)^2\le u+1$ 则 $v+1$，否则 $v$；若 $\overline{\mathtt{pw}}(2,v)\le u+1$ 则 $v+1$，否则 $v$。这里用到 $\overline{\mathtt{leb}}(x,y)$ 为真当且仅当 $x\le y$（对 $x$ 归纳、对 $y$ 分情形）。解释说明第 9.1 节的步骤公式 $\mathrm{Step}(X)$ 恰是“$\pi(u,v)\in X$ 推出 $\pi(u+1,H(u,v))\in X$”。

**引理 6.1.** $\mathcal T$ 证明 $\mathrm{Gr}_f(k,y)\leftrightarrow y=\bar f(k)$。

证明。“$\leftarrow$”：设层 1 的 $X$ 含 $\pi(0,g_0)$ 且对步骤封闭。对 $k$ 用 (T7)，$\pi(k,\bar f(k))\in X$。“$\rightarrow$”：由 (T5$_0$) 取 $X:=\{\pi(k,\bar f(k)):k\in\mathbb N\}$，它在层 1。$\pi$ 是单射（初等算术，解释说明的 P1），所以 $\pi(u,v)\in X$ 推出 $v=\bar f(u)$，$X$ 对步骤封闭。于是 $\pi(k,y)\in X$，$y=\bar f(k)$。`rhsA`、`bl` 的步骤里出现 $\mathrm{Gr}_{\mathrm{pw}}$，先对 `pw` 证明。∎

### 6.3 布尔部分与结论

`eqb`、`leb`、`band`、`bor`、`isZero` 按字面；对上界归纳，$\overline{\mathtt{anyUpTo}}\,P\,n$ 为真当且仅当有 $l\le n$ 使 $P\,l$ 为真，`allUpTo` 同理；$\overline{\mathtt{dvdb}}(j,l)$（$j\ge1$）为真当且仅当 $j\mid l$。

设 `c : ∀ m, Rψ m = true`。由定理 5.1，$\llbracket\forall m,R\psi\,m=\mathrm{true}\rrbracket\ne\varnothing$，所以对每个自然数 $m$，$\llbracket R\psi\rrbracket(\nu(m))=\llbracket\mathrm{true}\rrbracket$。设 $m\ge1$，$i=\overline{\mathtt{isq}}(m)$，$b=\overline{\mathtt{bl}}(m)$，$e=m+i\cdot(b\cdot b)$，$f=\overline{\mathtt{fact}}(e+e)$，$r=\overline{\mathtt{rhsA}}(e,e+e)$。`core m` 为真说：有 $l\le r$，$1\le l$，每个 $1\le j\le m$ 整除 $l$，$f\cdot l\le r$。由引理 6.1，$i,b,f,r,l$ 见证了 $R(m)$。所以 $\Phi$ 成立。

> **定理 S.** 设 $E^\sharp$ 在 $\mathrm L^\sharp$ 中可推导，满足标准声明条件，含闭项 `c : ∀ m, Rψ m = true`；$n$ 如第 4 节开头，$n'=n+6$。则 $\mathcal T(\prec)+(\mathrm{GWO}_{\omega+n})\vdash\Phi$，并且 $\mathcal T_{n'}(\prec)+\mathrm{AC}^+_{n'}\vdash\Phi$。所以 $\mathcal T(\prec)+\mathrm{AC}^+\vdash\Phi$；由接口说明，也 $\vdash\Phi_{\mathrm{ar}}^{\mathrm{Nat}}$；由选择说明定理 A 与它的第 6 节，$\mathcal T\vdash\Phi$。

对任意算术句 $\sigma$（用清单上的 `Nat`、`+`、`*`、`=` 与联结词写成的命题）同样成立：对 $\sigma$ 归纳，$\llbracket\sigma\rrbracket=\{\varnothing\}\leftrightarrow\sigma^{\mathrm{Nat}}$，$\nu$ 把两边的量词对上。

〔推导·完整〕：第 6 节，相对于解释说明第 9.1 节的定义。整条链：Lean 证明 $\to$ 证书 $\to$ $\mathcal T_{n'}(\prec)+\mathrm{AC}^+_{n'}$ 的推导，每一步都是对推导树的原始递归变换。

---

## 7. 怎样找证书；还可以怎样放宽

### 7.1 约束是单调的

取一份 Lean 推导作**骨架**：每个常量的每次使用取一个副本（全部展开，有限），每处 `Type` 写成 $\mathrm{Type}\langle\gamma_i\rangle$，$\gamma_i$ 待定。骨架中每一步要求的条件只有三种：
- $\gamma_i=\gamma_j$（等式检查遇到两处 `Type`，或同一常量的两个副本要相等）；
- $\gamma_i\le\gamma_j$（包含）；
- $e_T(\vec\gamma)\le\gamma_j$（要求 $T:\mathrm{Type}\langle\gamma_j\rangle$），$e_T$ 是按第 3.2、3.4 节算出的层数式；$\phi(X)\le\gamma_j$ 指 $\gamma_j\ge\omega$。

> **命题 7.1.** (1) $e_T(\vec\gamma)$ 对 $\vec\gamma$ 单调（次序 $1<2<\cdots<\phi(X)<\omega<\omega+1<\cdots$，$\phi$ 之间按 $X$ 的包含）。(2) 解集对逐分量取最小值封闭；所以有解时有最小解。(3) 对固定骨架，是否有解可判定，最小解可算。

证明。(1) 把 $\gamma_i$ 从 $k$ 提到 $\omega$，(R-E) 的 $k$ 换成 (R-E$\omega$) 的 $\phi$，变大；从 $\omega$ 提到 $\omega+1$ 同样。$\max$、后继、$\sup_x$、$(\cdot)^\sigma$、$(\cdot)^\sharp$ 都单调。(2) 设 $\vec\gamma,\vec\gamma'$ 是解，$\vec\delta$ 是逐分量最小值。若 $\delta_j=\gamma_j$，则 $e_T(\vec\delta)\le e_T(\vec\gamma)\le\gamma_j=\delta_j$；另一情形同理。相等拆成两个 $\le$。(3) 从全部取 $1$ 开始，反复把不满足的 $\gamma_j$ 提到所要求的最小值，得到的始终不超过最小解。当全部 $\gamma$ 有限时，条件都是 $\gamma_j\ge\gamma_i+c$（$c\ge0$）与 $\gamma_j\ge c'$，没有正圈时各值不超过“变元个数乘最大的 $c$ 再加最大的 $c'$”；超过这个界就说明它在正圈上或在正圈下游，任何解在此处都 $\ge\omega$，直接提到 $\omega$。每次这样的跳跃至少使一个变元离开有限部分，所以只跳有限次。$\ge\omega$ 的部分同理：在 $\omega+1$ 以上又遇到正圈，就无解。∎

所以**搜索等于求最小不动点**，拒绝时可以报出那个正圈，即哪几处 `Type` 互相要求对方更高。〔推导·完整〕：命题 7.1，对给定的骨架与约束。骨架由核的哪一份推导给出、等式检查中先比参数还是先展开，会影响结果；对全部骨架的搜索没有处理。

实现时不必真的把每次使用都展开成副本：同一条声明只对不同的级组合各保留一份（定理按类型中各处 `Type` 的级记忆化；定义还要看定义体里的级，例如 A32 的 `Cov⟨1,1⟩` 与 `Cov⟨2,1⟩` 类型都是 `Prop`）。另外，定理 S 只用到 $E^\sharp$ 可推导与标准声明条件，不用它与原环境的关系；所以除清单上的声明以外，改写可以是任意的，不限于加标注。

### 7.2 已知的误拒与安全的放宽

下面的规则可以加进 $\mathrm L^\sharp$：定理 5.1 的证明逐条进行，加一条规则只要验证它自己。(X1)–(X3) 用第 4 节的同一个解释；(X4) 要把商的代表元换一种取法。

- **(X1) 副本的同一。** 同一归纳类型的两个带级副本，代入参数后各字段、分支、结果指标都相等，则实例 $I_s\,\vec a\,\vec i$ 相等，充分作用的构造子与递归子也相等。例如 `List⟨1⟩ Nat ≡ List⟨ω⟩ Nat`。理由：第 4.2 节的 $\mathcal T_I$ 只用到这些值，不用参数类型的级。
- **(X2) 协变的参数。** 非递归字段的类型逐个 $\le$，分支与指标相等时，实例也 $\le$。例如 `List (Type⟨1⟩) ≤ List (Type⟨2⟩)`。理由：标签的集合变大，最小集合变大。
- **(X3) 有限的指标。** 若能推导 `∃ (m : Nat) (f : A → Nat), (∀ x y, f x = f y → x = y) ∧ ∀ x, ∃ k, succ (f x + k) = m`，即 $A$ 单射到某个 $\{0,\dots,m-1\}$，则对 $x{:}A$ 取上界时可以用 $\sup_x\phi(X):=\phi((X\setminus\{x\})\cup\mathrm{FV}(A))$。$A$ 是命题时总能用。这个前提按通常的意思读，所以只用第 2.4 节清单上的名字写，它们也要比对；改用库里的 `Finite`，就得把它与它牵出的定义加进清单。理由：$\llbracket A\rrbracket$ 是有限集，有限个数有最大值（(T7)）。没有这条时，强递归 $V_n=\Sigma_{m<n}(V_m\to\mathrm{Prop})$ 会被误拒；结构递归 $V_{n+1}=(V_n\to\mathrm{Prop})$ 不会。
- **(X4) 商的累积性。** 设 $g\le g'$，$r'$ 是 $\mathrm{Type}\langle g'\rangle$ 上的等价关系（证书里有自反、对称、传递三条命题的证明，它们只用 $\forall$、$\to$ 与 $r'$ 写成），$r$ 是它在 $\mathrm{Type}\langle g\rangle$ 上的限制（对 $x,y:\mathrm{Type}\langle g\rangle$ 有 $r\,x\,y\equiv r'\,x\,y$）。则 $\mathrm{Quot}\,r\le\mathrm{Quot}\,r'$，$\mathrm{mk}$、$\mathrm{lift}$ 相容。所以 $\mathrm{Cardinal}\langle g\rangle\le\mathrm{Cardinal}\langle g'\rangle$，$c<2^c$ 可以读作 $c:\mathrm{Cardinal}\langle g\rangle$、$2^c:\mathrm{Cardinal}\langle g+1\rangle$，不必改写成带 `lift` 的陈述。理由：**在所有的商里**把第 4.4 节的 $\prec$ 换成 $\prec'$，先比元素首次出现的层，再比 $\prec$。$\prec'$ 仍良序 $W$，第 4.4 节的其余论证不变。$\mathbf V_g$ 是 $\prec'$ 的一个前段。设 $a\in\mathbf V_g$，它在 $\mathbf V_{g'}$ 中的等价类的 $\prec'$-最小元不排在 $a$ 后面，所以在 $\mathbf V_g$ 中，两个商选出同一个代表。
  对**载体加关系**的结构体（字段是 $X:\mathrm{Type}\langle g\rangle$、$X$ 上的若干个关系与关于它们的证明；例如良序的类型，它的商是 $\mathrm{Ordinal}\langle g\rangle$）同样成立。关系 $r:X\to X\to\mathrm{Prop}$ 的值是 $\{\langle x,\langle y,\varnothing\rangle\rangle:r\,x\,y\}$，由引理 1.3 它首次出现得不晚于 $X$；所以结构体与它的载体首次出现在同一层。等价类的 $\prec'$-最小元首次出现得不晚于 $a$，于是它的载体在 $\mathbf V_g$ 中，它自己是 $\mathrm{Type}\langle g\rangle$ 那一级的结构体。字段是拓扑一类更高的数据时，结构体可以比载体晚出现，这个论证不成立。

- **(X5) 级依赖变元**〔归档后补〕。许写 `Type⟨ℓ⟩`，$\ell$ 是层函数：若干个线性式的最大值，系数是自然数，线性式里可以有任意 `Nat` 项，值都有限。另许写层数有限的项 $t$ 的层数 `rk t`（一个只出现在级里的 `Nat` 项），以及限制类型 `A↾ℓ`、`A↾ω`（$A$ 中层数不超过 $\ell$、或层数有限的元素）。例如 $N_n:\mathrm{Type}\langle n+1\rangle$；$V_n=\Sigma_{m<n}(V_m\to\mathrm{Prop}):\mathrm{Type}\langle n+1\rangle$ 不用 (X3) 就通过；`(J → Type⟨ω⟩)↾ω` 读作有公共有限界的族。规则与六条附加条件写在[另一份说明](rh-sentence-level-functions.md)的第 2 节，可靠性在它的第 3 节：用第 4 节的同一个解释，定理 S 逐字成立，$n'=n+6$ 不变，没有用到收集或替换。六条附加条件缺一不可：第 2 至 6 条各去掉一条，都有一个本该拒绝的环境通过；去掉第 1 条，解释里就没有 $\mathbf V_{\omega+n}$ 的位置（那份说明第 2.8 节）。第 8.3 至 8.5 节的例子仍然被拒绝。层函数只取有限值，没有 $\omega+\tau$。

等级：(X1)–(X3)、(X4) 对 $\mathrm{Type}\langle g\rangle$ 的情形〔推导·完整〕；(X4) 对载体加关系的情形也〔推导·完整〕；(X5)〔推导〕，相对于定理 5.1 与定理 S，有第二位读者的复核（[复核](rh-sentence-level-functions-review.md)）。

剩下的误拒来自层数里没有记录的信息：
- 有限支撑的函数 $\alpha\to_0M$ 若写成“支撑加函数”的结构体，代价是一。换成有限表的商，代价为零。这是改写，不是规则。
- 归纳族的字段由指标决定，例如 `mk (n : Nat) (x : N n) : Fam n`：规则对字段 $n$ 取上界，得到 $\omega+1$，而每个 `Fam n` 其实只有有限层。把 $n$ 改成参数就通过。
- 代价为正的步骤实际只执行有界次，但界不写在类型里。
- 骨架选得不好（等式检查先比参数、后展开）。

### 7.3 玩具检查器与核对程序

目录 [`rh-sentence-lean-fragment-criterion-check/`](rh-sentence-lean-fragment-criterion-check/) ，只用 Python 标准库，运行 `sh run_all.sh`。**检查器是说明规则用的玩具，不能拿来检查真实的证明；真实的证书检查器要另写**，它要做的事列在本节后面。

- `terms.py`（项、级、层数式），`checker.py`（类型检查，第 3.2 与 3.4 节的层数，(R-I) 的前提，声明的先后，命题 7.1 的迭代），`lib.py`（`Nat`、`Sigma`、`List`、`W`、`Eq`、`Exists`、`Acc`、`Quot`、`choice`、`propext` 等的小库）。例子都写成项，由检查器查类型；库里的公理与例子中的局部假设直接给出类型。
- `tests.py`：105 条应当通过或应当拒绝的例子，全部与预期一致。其中有第 8 节的 (a)、(b)、(c1)–(c5) 与引理 8.2 的定义部分，第 9 节的 A1、A4、A7、A8、A11–A16、A24、A27，第 3 节各条层数规则的边界。
- `broken.py`：把规则改坏十一种（去掉 $\sigma$，$\sharp$ 少升一层，$\sharp$ 漏掉 $\omega+1$，取上界不跳到 $\omega$，定义域不加一，等式检查擦标注，不收集等式引出的约束，不查大消去条件，不查 (R-I) 的前提，不查声明的先后，归约以前不查类型）。每一种都有测试报警。
- `axiom_constants.py`：前两个环境出自独立复核者，第三个是作者补的。三个环境都只重新声明 `Nonempty`、`Iff` 或 `Quot`，公理照字面写，检查器就接受了 `Empty` 或 `False` 的闭项；换回标准的声明，同样的写法被拒绝。**它演示的是：不比对标准声明时，演算的其余规则挡不住这些环境，所以实际的检查器必须比对。** 玩具检查器不比对。
- `variants.py`：出自独立复核者。23 个负出现、自引用与向前引用、没有类型的项的变体全部被拒绝；关掉对应的那一处检查，其中 20 个就被接受。另有 6 个别的错误写法被拒绝，9 个正常的对照被接受。
- `rank_check.py`：随机造闭类型，把检查器算出的层数与另行算出的基数对照。层数是 $c$ 的集合，势不超过 $\lvert\mathbf V_{c^-}\rvert$。两千多个不同的类型没有一个超过；13 个固定的实例（命题 10.2 一类）都恰好取到等号。`broken.py` 的前五种改坏都被查出。随机的一半只看得见算低的层数：把层数降一，能降的 2245 个类型里有 2073 个报警；整体升一，没有一个报警。算高只造成误拒，由固定的实例与 `tests.py` 发现。
- `coding_check.py`：在遗传有限集上按正文的字面定义核对第 1、4 节的编码（配对可还原、$\operatorname{app}(\operatorname{lam})$、函数 η、命题值的 $\Pi$、$[k;\vec x]$ 决定 $k,\vec x$、路径与树的单射性、递归等式、谓词的元素）。对照：把 $[k;\vec x]$ 改回平的组 $\langle\hat k,\vec x\rangle$，程序查出 `var 0` 与 `bot` 同值（第 4.2 节的例），另有随机造出的冲突。
- 第三轮复核者的六个文件，不在 `run_all.sh` 里，各自用 `python3 -B` 运行，共约二十秒，末行都应是 `RESULT: as stated`：`standard_list.py`（第 2.4 节清单里的普通声明与 17 个目标函数写成项，在小范围上与通常的函数对照），`prooflib.py`（几个反例共用的引理），`nat_in_prop.py`（A31），`copies.py`（A32），`value_sentences.py`（十五句定值句，即第 2.4 节的十三句加上 `Nat.add`、`Nat.mul` 的两句：通常的函数满足它，小范围上它把值定死，写成项以后是清单环境里的命题），`quot_two_grades.py`（`Quot` 的陈述里两处 `S` 标成不同的级，层数又照声明的类型读，就得到 `False` 的闭项）。

这些程序只说明规则写得可以执行、所列例子算得与正文一致；它们不是可靠性的证据。

**真实的证书检查器要自己做的六项。** 前五项缺任何一项，“通过”就推不出定理 S；第六项给出 $n'$ 的值。
1. 公理只有那三条，`Quot` 只有那四个常量，陈述与第 3.3、3.4 节逐字相同，这七个名字没有另作声明；等式只用第 3.5 节列出的规则，遇到本机求值就拒绝（第 2.2 节）。
2. 目标用到的声明，公理与 `Quot` 各常量的陈述用到的声明，自然数字面量与直接求值用到的声明，擦去标注后都与固定清单逐字相同；除 `Nat.add`、`Nat.mul` 以外，被加速的常量的每个副本在直接求值以前已有它自己的定值句的证明（第 2.4 节）。
3. 声明的名字不重复，只引用它前面的声明；每个类型都有层数判断，每一步都是第 3.2–3.5 节的某条规则。用 (X5) 时〔归档后补〕另查两件事：层函数的系数是自然数（漏查时，玩具检查器接受过一个本该拒绝的环境）；限制类型里面的项也先查类型、再归约。
4. 归纳类型块满足 (R-I) 的前提，即严格正性与不依赖递归字段；大消去条件（第 3.4 节）；投影满足 (T-Proj)（第 3.3 节）。
5. 等式检查在带标注的项上做；函数类型只许余域放宽，定义域必须相等（第 3.3、3.5 节）。
6. 由推导树算出 $n$，它压住全部的级、层数式与各 $g+1$（第 4 节）；$n'=n+6$。直接求值算一步，自然数字面量不必展开（第 5.3 节）。

**与真实导出格式之间还差：**
1. 读入。导出文件的名字表、层级表、项表与声明的解析，宇宙层级的具体化（每个常量按出现的具体层级复制）都没有写。
2. 没有实现互递归与嵌套归纳类型、投影与结构 η、字面量、`let`、标准声明的比对（第 2.4 节）、(X1)–(X4)。
3. 规模。玩具检查器每轮重新检查整个环境，不记忆等式检查的结果。真实环境的声明可达百万条，需要按声明与级组合记忆化。
4. 等式检查的次序。它先比原项、再弱头归约，没有“同一常量先比参数、失败再展开”的策略；次序影响收集到的约束，真实实现应在无解时换次序再试。
5. 有限部分越界时跳到 $\omega$ 用固定的界 $24$；真实实现应当用命题 7.1 的界，或直接找正圈。

---

## 8. 必须拒绝的部分

### 8.1 为什么 `Type` 不能读作“第二座塔的一切层”

一种自然的设想是把 $\forall\alpha{:}\mathrm{Type}$ 读作“对任意层号 $k$、任意层 $\omega+k$ 上的集合 $\alpha$”。Lean 证明每个无穷类型 $\alpha$ 都有单射 $\mathbb N\to\alpha$（逐个选出不同的元素）。照这个读法，对每个 $k$，层 $\omega+k$ 上就有一个从层 0 来的单射，而且用同一条公式写出。

> **命题 8.1.** 设 $\mathcal T(\prec)+\mathrm{AC}^+$ 相容。没有公式 $\mathrm{App}(f,i,a)$，使它证明：对每个自然数 $k$ 有 $f$，$\mathrm{App}(f,\cdot,\cdot)$ 是从层 $0$ 到层 $\omega+k$ 的单射的图。

证明。这是选择复核第 5 节攻击 3 的第一个推论。论证是：否则在 $\mathcal T(\prec)+\mathrm{AC}^+$ 的一个含非标准数的模型中（函数的垃圾值改为 $0$）取非标准的 $k$ 与相应的 $f$。那里的引理说，层 $0$ 与层 $\omega+k$ 之间带参数可定义的关系是有限个矩形的并。无穷集合上的单射的图不是这种关系。∎

所以 $\alpha\to\beta$、$\alpha\times\beta$ 这些最普通的构造，在两个变元层号之间没有统一的解释（同一处引理的第二个推论）。每处 `Type` 必须带固定的级；需要用在不同的级时，把声明按实例复制。〔推导·完整〕，依赖那条引理。

### 8.2 一条通用的不可能性

令 `Tow` 是下面的数据：类型 $B$，“$b$ 在第 $k$ 层”，关系 $E$；第 $0$ 层与 $\Sigma j,N_j$ 有双射；每个 $b$ 恰在一层；$E$ 只连相邻层；对每个 $k$ 与每个谓词 $p$，第 $k+1$ 层恰有一个 $c$，使第 $k$ 层的 $b$ 满足 $E\,b\,c\leftrightarrow p\,b$。

> **引理 8.2.** 从 `Tow` 的一个元素（$B$ 在任何固定的级）出发，普通的归纳与递归证明算术句 $\mathrm{Con}(\mathcal T)$，这些步骤在 $\mathrm L^\sharp$ 中都通过。所以，若 $\mathcal T$ 相容，则任何可靠、并且接受了一个环境就也接受在它上面再做这些步骤的判据，都必须拒绝每个给出 `Tow` 的闭项的环境。

证明。论域 $(\Sigma k,N_k)\oplus B$，照解释说明解释 $\in$、层、$\iota$。`Form` 是有限分支的归纳类型，满足关系对它递归，取值在 $(\mathbb N\to D)\to\mathrm{Prop}$ 中，级是固定的；对推导归纳得可靠性，$\bot$ 不可推导。若判据可靠，又接受了做完这些步骤的环境，则 $\mathcal T(\prec)+\mathrm{AC}^+\vdash\mathrm{Con}(\mathcal T)$，由定理 M1，$\mathcal T\vdash\mathrm{Con}(\mathcal T)$，与哥德尔第二不完备定理〔只凭记忆〕矛盾。∎ 〔推导·概要：满足关系的定义（论域在级 $1$、$4$、$\omega$、$\omega+1$、$\omega+7$）写成了项，过了玩具检查器；各引理的证明没有写成项〕

**下文说某个环境“必须拒绝”，都是这个意思**：任何可靠、并且接受了一个环境就也接受在它上面再做引理 8.2 那些普通步骤的判据，都拒绝它。第二个条件不能省。在 $\mathrm L^\sharp$ 之外多接受一个只含 `Tow` 的闭项、不含任何算术定理的环境，判据仍然可靠，因为这个环境没有给出任何算术句。

### 8.3 例 (a)：从层 $\omega$ 出发的类型值递归

`M := Nat.rec (motive := fun _ => Type) (Σ j, N j) (fun _ X => X → Prop)`。

- $N$ 自己：$\gamma\ge1$，$\gamma\ge\gamma+1$，最小解 $\gamma=\omega$，通过。$\Sigma j,N_j\lhd\omega+1$。
- $M$：初值要求 $\gamma\ge\omega+1$，步骤要求 $\gamma\ge\gamma+1$。无解，拒绝。
- **必须拒绝**：$B:=\Sigma k,M_k$ 就是 `Tow`。

同一个位置换别的步骤：

| 步骤 | 从 $\Sigma j,N_j$ 出发 | 级 |
| --- | --- | --- |
| $X\mapsto X\times X$，$X\oplus X$，`List X`，`Option X`，商，有限分支的树 | 通过 | $\omega+1$ |
| $X\mapsto(\mathbb N\to X)$，可数分支的树 | 通过 | $\omega+2$ |
| $X\mapsto(E\to X)$，$E\lhd\omega+j$ 固定 | 通过 | $\omega+j+1$ |
| $X\mapsto(X\to\mathrm{Prop})$，$X\mapsto(X\to X)$，$X\mapsto(X\to\mathbb N)$ | 拒绝 | — |

所以要拒绝的是**代价为正**的递归，不是“从第二座塔出发的递归”。

### 8.4 例 (b)：命题里对 `Type → Type` 的量词

**量词本身不必拒绝。** $\mathrm{Type}\langle g\rangle\to\mathrm{Type}\langle g'\rangle$ 是一个集合，层数是 $\max(g+2,(g'+1)^\sharp)$。下面的引理通过：

`iter : ∀ (F : Type → Type) (A : Type), ∃ B : Type, ∀ n, Nonempty (F^[n] A ↪ B)`，取 $B:=\Sigma n,F^{[n]}A$。

$F:\mathrm{Type}\langle\omega+1\rangle\to\mathrm{Type}\langle\omega+1\rangle$ 时 $B:\mathrm{Type}\langle\omega+1\rangle$；$F:\mathrm{Type}\langle\omega\rangle\to\mathrm{Type}\langle\omega\rangle$ 时 $B:\mathrm{Type}\langle\omega+1\rangle$。范畴之间的函子、自然变换、极限的泛性质同理。

**必须拒绝的是两种封闭性合在一处。** 取 `iter` 的实例 $F:=(X\mapsto X\to\mathrm{Prop})$、$A:=\Sigma j,N_j$：前者要求 $g=\omega$，后者要求 $g\ge\omega+1$，拒绝；而它给出 `Tow`（$B$ 含一切 $M_n$）。直接的写法是

> **(CU)** 有 $U$ 与 $\mathrm{El}:U\to\mathrm{Type}$，含 $\mathbb N$ 的代码，对 $X\mapsto(X\to\mathrm{Prop})$ 封闭，并且对 $\mathbb N$ 指标的族的 $\Sigma$ 封闭。

Lean 用 $U:=\mathrm{Type}$、$\mathrm{El}:=\mathrm{id}$ 证明它。带级以后 $U=\mathrm{Type}\langle h\rangle$，前一条封闭性要求 $h=\omega$，后一条要求 $h\ne\omega$，拒绝。必须拒绝：由 (CU) 与选择得到运算 $p:U\to U$、$s:(\mathbb N\to U)\to U$，再用**取值在小类型 $U$ 中**的递归造 $M:\mathbb N\to U$，得到 `Tow`（论域的定义写成了项，过了玩具检查器）。去掉两条封闭性之一就通过。

库中这种写法的代表是“宇宙的基数是不可达基数”（`Cardinal.univ_inaccessible`）〔只凭记忆〕。

### 8.5 例 (c)：看不见类型值递归的写法

只盯住“动机是 `fun _ => Type` 的递归子”会漏掉下面这些。$\mathrm L^\sharp$ 对它们都给出正圈或 $\omega$ 处的冲突，因为它看的是每一处 `Type` 的级，不看语法形状。

**(c1) 命题里归纳，再用选择取出类型。** 令 $T_n$ 是命题“存在类型 $X$ 与其上的层函数、关系，模拟 $M_0,\dots,M_n$ 的不交并”（把 8.2 的 `Tow` 截到第 $n$ 层）。`∀ n, Nonempty (T n)` 对 $n$ 归纳，这是到 $\mathrm{Prop}$ 的归纳，没有类型值递归；归纳步取 $X\oplus(\{x:\text{层}=n\}\to\mathrm{Prop})$。然后 `Classical.choice` 给出 $n\mapsto T_n$，沿唯一的同构粘合得到 `Tow`。
带级以后，命题里的 $\exists X{:}\mathrm{Type}\langle g\rangle$ 在归纳前后是同一个命题，归纳步要求 $g\ge g+1$，初值要求 $g\ge\omega+1$。拒绝。

**(c2) 动机是结构体。** `structure Str where (carrier : Type) (mem : …)`，`Nat.rec (motive := fun _ => Str) …`。动机不是 `Sort`，但字段里有 `Type⟨g⟩`，步骤造新的 `carrier` 时仍要求 $g\ge g+1$。类型类实例、打包的范畴对象、套 `ULift`、`PLift`、`Shrink` 都一样：这些包装的代价是零，不改变任何约束。

**(c3) 取值为基数的递归。** `beth : Ordinal → Cardinal`，$\beth_0=\aleph_0$，$\beth_\alpha=\sup_{\beta<\alpha}2^{\beth_\beta}$（$\alpha>0$）。值在固定的类型 $\mathrm{Cardinal}\langle g\rangle$ 中，递归本身代价为零；若上确界在无界时取默认值 $0$，**定义通过**。被拒绝的是定理：$c<2^c$ 对一切 $c:\mathrm{Cardinal}\langle g\rangle$ 成立要求 $g=\omega$，“$\mathbb N$ 指标的族有上界”要求 $g\ne\omega$，而“`beth` 严格增”两条都要。在解释里取 $g=\omega$，`beth ω` 的值真的是默认值 $0$。**必须拒绝**：由两条封闭性得到 (CU)（代码取基数，$\mathrm{El}$ 取代表类型）。
“`beth` 对一切序数严格增”直接给出 `Tow`：这时上面的上确界处处是真的上确界，$\beth_\omega$ 的代表类型与 $\Sigma j,N_j$ 有双射，$\beth_{\omega+k+1}$ 的代表类型与 $\beth_{\omega+k}$ 的代表类型的幂有双射，$B$ 取这些代表类型对 $k$ 的和。

**(c4) 良序定理的一种证明。** 这是找到的最隐蔽的例子，陈述里没有递归，也没有封闭性。引理：对每个 $\sigma:\mathrm{Type}$ 有单射 $\sigma\hookrightarrow\mathrm{Cardinal}$。证明：否则有满射 $g:\sigma\to\mathrm{Cardinal}$，令 $s=\sum_xg(x)$，取 $x$ 使 $g(x)=2^s$，则 $2^s=g(x)\le s<2^s$。Mathlib 的 `WellOrderingRel` 就是这样把任意类型良序的〔只凭记忆〕。

- 带级：$\sum_xg(x):\mathrm{Cardinal}\langle g\rangle$ 要求 $g\ne\omega$，$2^s$ 在同一个 $\mathrm{Cardinal}\langle g\rangle$ 中（满射的陪域）要求 $g=\omega$。拒绝。
- 必须拒绝。取 $\sigma=\mathbb R$（级 $2$），引理给出不可数多个不同的基数，于是有一个良序类型 $X$（级固定），比它小的不同的无穷基数至少有 $\omega\cdot2$ 个。在 $X$ 上造可构造层级（选择说明第 3 节的做法，级固定）：$X$ 之下的每个基数在其中仍是基数，广义连续统假设在其中成立，所以其中有 $\omega\cdot2$ 层完整的幂集，这是 $\mathcal T$ 的一个集合模型，由引理 8.2 的论证得 $\mathrm{Con}(\mathcal T)$。〔推导·概要；可构造集的标准事实 〔只凭记忆〕〕
  从语义看也一样：在广义连续统假设成立的集合论里，两座塔的标准模型中只有可数多个不同的基数，所以 $\sigma$ 不可数时，无论 $\mathrm{Cardinal}$ 取哪一级，引理在第 4 节的读法下都是假的。
- 改写很容易：用佐恩引理作用在“$\sigma$ 的子集连同其上的良序”上，直接证明良序定理，层数只多固定的几层。

所以一条**结论**完全无害的定理，库里的证明可能需要长得多的塔。这类地方只有把每一处 `Type` 的级算出来才看得见。

**(c5) `Acc.rec` 造出的类型族。** 沿良基关系 $r$ 定义 $F(x):=\mathbb N\oplus\Sigma y{:}\{y:r\,y\,x\},(F(y)\to\mathrm{Prop})$。归纳假设是族 `ih : ∀ y, r y x → Type⟨g⟩`。$g=\omega$ 时 $\mathrm{ih}\,y\lhd\phi(\{\mathrm{ih},y\})$，对 $y$ 取上界得 $\omega$，结果 $\lhd\omega+1$；$g\ne\omega$ 时步骤代价为正。拒绝。对一般的 $r$ 必须拒绝：取 $r$ 为 $\omega\cdot2$ 上的序，$F(\omega)$ 与 $\Sigma j,N_j$ 等势，$F(\omega+k+1)$ 含 $F(\omega+k)$ 上的全部谓词，由此得到 `Tow`。$r$ 是 $\mathbb N$ 上的 $<$ 时是误拒，用 (X3) 或改写成结构递归解决。

### 8.6 分界线

> 对固定的骨架，$\mathrm L^\sharp$ 拒绝，当且仅当有一处 `Type` 同时满足：
> 1. 它在一个**代价为正的圈**上：从它出发，经过若干次幂、函数空间或别的宇宙，又要回到它自己；
> 2. 它的级**被迫高于 $\omega$**：或者初值、上游已经在 $\omega$ 以上（把 $\mathrm{Type}\langle\omega\rangle$ 自己当作其中一个类型使用也算），或者在级 $\omega$ 处有层数无界的族取了 $\Sigma$、$\Pi$、上确界，结果又要回到它。

这是命题 7.1 的证明给出的：有限部分的正圈只把级推到 $\omega$，$\omega$ 吸收有限的代价；只有 $\omega+1$ 以上的正圈使约束无解。换成一句话：两座塔里没有一层同时对幂与 $\mathbb N$ 指标的和封闭，证明在同一处同时用了两者，就拒绝。

---

## 9. 以攻为守：攻击记录

目标是造一个通过判据、却给出下列之一的环境：$\mathcal T$ 的真值定义（`Tow`）；$\forall n\,\mathrm{Con}(\mathcal T_n)$；第二座塔的统一升层；$\bot$。定理 5.1 说不可能，但攻击可以查出证明的漏洞。

| 编号 | 尝试 | 结局 |
| --- | --- | --- |
| A1 | 直接用 `Nat.rec` 造 $M$ | 拒绝（8.3） |
| A2 | 对每个数字 $n$ 单独造 $M_0,\dots,M_n$ | 通过，得到 $\mathrm{Con}(\mathcal T_n)$，每个 $n$ 一份证明。这是对的：$\mathcal T\vdash\mathrm{Con}(\mathcal T_n)$（选择复核第 6 节）。$n$ 是证书的大小，不是变元 |
| A3 | 证明 `∀ X : Type⟨g⟩, S X → S (X → Prop)`，再对 $n$ 归纳用它 | 归纳假设里 $g$ 固定，用一次要求 $g\ge g+1$；$g=\omega$ 时初值放不进去。拒绝 |
| A4 | 多态递归：`Nat.rec (motive := fun _ => Type⟨g⟩ → Type⟨g⟩)`，步骤 `fun f X => f (X → Prop)` | $g=\omega$ 时通过；要用在 $\Sigma j,N_j$ 上时 $g\ge\omega+1$，拒绝 |
| A5 | 把 $\Sigma j,N_j$ 换成等势的、层数有限的类型 | 不存在这样的类型：每个 $N_k$ 单射到其中，由康托尔定理层数大于每个 $k$ |
| A6 | 命题归纳加选择；打包成结构体；`ULift`；`Shrink` | 拒绝（8.5） |
| A7 | 归纳类型当作宇宙的代码：`inductive U : Type → Type 1`，构造子 `nat`、`pow (a : U X) : U (X → Prop)`、`sig (f : ∀ n, U (F n)) : U (Σ n, F n)` | 指标的项 $X\to\mathrm{Prop}$ 与 $\Sigma n,F\,n$ 要在同一个指标类型 $\mathrm{Type}\langle g\rangle$ 中，前者要求 $g=\omega$，后者要求 $g\ne\omega$。拒绝；去掉一个构造子就通过 |
| A8 | 把大字段藏进指标：`inductive Box : Type⟨g⟩ → Type⟨1⟩`，字段 `(α : Type⟨g⟩) (a : α)` | 字段计入层数，$\lhd g+1$，拒绝。放在参数里则 $\alpha$ 的层数计入，通过且无害 |
| A9 | 用商把大类型变小，再当成小类型使用 | 商的层数等于原类型。值是最小代表，不会变低 |
| A10 | 用选择把大类型换成小的：`Shrink`，由 `∃ S : Type⟨g⟩, Nonempty (α ≃ S)` | 通过且可靠：前提为真时 $\mathbf V_g$ 里真有这样的 $S$ |
| A11 | 定义域逆变：把 $\mathrm{Type}\langle2\rangle\to T$ 的函数直接当作 $\mathrm{Type}\langle1\rangle\to T$ 的函数 | **若允许，解释就错了**：函数的值带着定义域。早先的规则草稿没有写明这一点，现在 $\le$ 只许余域协变，定义域靠 η 展开 |
| A12 | 等式检查时擦掉标注，用 `rfl` 证明 $\mathrm{Type}\langle1\rangle=\mathrm{Type}\langle2\rangle$ | 若允许就得到 $\bot$（两者不等势，康托尔）。所以等式检查必须在带标注的项上做（3.5） |
| A13 | 用 $\Pi$ 的层数：$X:\mathrm{Type}\langle\omega+1\rangle\vdash\mathbb N\to X$ 算成 $\omega+1$ | **若允许就不可靠**：$X=\mathbf V_\omega$ 时，函数 $n\mapsto N_n$ 不在 $\mathbf V_\omega$ 中，所以 $\mathbb N\to X$ 不在 $\mathbf V_{\omega+1}$ 中。早先的草稿只对 $\sup=\omega$ 修正，漏了 $b=\omega+1$；现在用 $b^\sharp$ |
| A14 | 有限分支的归纳类型，标签无界：$\Sigma n,N_n$ 的有限表 | $\lhd\omega+1$。值是有限个有限层对象，仍在 $\mathbf V_\omega$ 中，正确 |
| A15 | 可数分支的归纳类型，标签无界 | $\lhd\omega+2$。取 $\omega+1$ 就错（一棵树可以含无界的标签） |
| A16 | 从归纳谓词大消去，取出不在指标里的见证 | 大消去条件不许；若允许，$\vec i$ 不决定 $\vec y$，值不唯一 |
| A17 | 用非直谓 `Prop` 定义“存在任意高的层”，绕开标注 | 命题里的量词也带级，跑遍的是一个固定的 $\mathbf V_g$ |
| A18 | 第一座塔里层号当变元：定义 `rank : Type⟨ω⟩ → Nat`，给族找界 | 语义上存在（$\operatorname{rk}$），$\mathrm L^\sharp$ 没有给出这个函数；加成公理也可靠。它不越过 $\omega$：无界的族没有界 |
| A19 | 证明 $\forall n\,\mathrm{Con}(\mathcal T_n)$：在 $\mathcal T$ 内部对 $n$ 造满结构 $S_n$（选择说明第 1.7 节） | 写成 Lean 是 (c1) 的命题归纳，$\exists X{:}\mathrm{Type}\langle g\rangle$ 要固定级。拒绝。在 $\mathcal T$ 里同一归纳做得到，但得不出相容性，断点是缺统一升层；带级演算在更早的一步就停下 |
| A20 | 统一升层 $\mathbb N\times M_0\to\bigcup_kM_k$ | 陪域要有级，$\bigcup_kM_k$ 没有。写不出来 |
| A21 | 利用 `Quot.lift`、`Acc.rec` 的归约把项变成类型不对的项 | 等式规则都带类型；语义上逐条是真等式 |
| A22 | 让两个构造子的值相同：归纳类型 `Tm` 的构造子是 `var (n : Nat)` 与 `bot`，比较 `var 0` 与 `bot` | **第一稿的解释在这里是错的。** 标签写成平的组 $\langle\hat c,\vec y\rangle$ 时两者的值相同，而演算能证 `var 0 = bot → False`，定理 5.1 不成立。改成两层配对 $[c;\vec y]$ 以后标签决定构造子（引理 1.3a、4.2） |
| A23 | 用投影从 `Prop` 中的结构体取数据：结构体 `E : Prop` 的字段是 `(w : Nat) (h : w ≤ 1)`，写 `t.2` | 第一稿没有写投影的类型规则。现在 (T-Proj) 不许：`t.2` 的类型要提到 `t.1`。若许可 `t.1`，由 (PI) `mk 0 _` 与 `mk 1 _` 相等，就得到 `0 ≡ 1` |
| A24 | 负出现或不严格正的归纳类型；引用自己或后面声明的定义；类型的位置上放没有类型的项 | 规则不许：(R-I) 的前提，声明有先后，层数规则只用于有类型的项。玩具检查器的第一稿三类都收，由第一类与 `def X : False := X` 都能得到 `False` 的闭项；现在都拒绝，并加了例子 |
| A25 | 重新定义 `Rψ`、`Eq` 或 `Nat.add`，使目标变成平凡的命题 | 标准声明条件不许（第 2.4 节）。没有这一条，定理 S 的末步接不上 |
| A26 | 用 `rfl` 加本机求值证明一个假等式 | 第 2.2 节第 5 条不许 |
| A27 | 在 `PSet⟨ω⟩` 上同时要幂集与替换 | 通过，而且是对的：像集 $\{f(x):x\in\langle\alpha,A\rangle\}=\langle\alpha,f\circ A\rangle$ 不改变指标类型 $\alpha$。缺的是并：它的指标类型是 $\Sigma a{:}\alpha,(A\,a).1$，在级 $\omega$ 上跳到 $\omega+1$。第一稿误写成缺替换 |
| A28 | 重新声明 `Iff`、`Nonempty`：构造子不带证明、不带见证。公理的名字与陈述一字不差 | **第二稿的条件挡不住**：它只比对目标用到的名字，由 `Classical.choice` 得到 `Empty` 的元素，由 `propext` 得到 `False`，断在第 4.4 节。现在公理的陈述用到的名字也要比对（第 2.4 节） |
| A29 | 重新声明 `Quot`：普通的归纳类型，构造子 `mk (a : α)`，再照字面写 `Quot.sound` | 递归子读出 `a`，得到 `true = false`。现在 `Quot` 的四个名字留给原始常量（第 2.4、3.3 节） |
| A30 | 把 `Nat.div` 定义成恒为 $0$ 的函数，再由直接求值得到 `6 / 2 ≡ 3` | 第二稿只说“就是库里的标准定义”，没有写出是哪些。现在先要有定值句的证明（第 2.4 节），这样的 `Nat.div` 没有这条证明 |
| A31 | 把 `Nat`、`Bool` 都声明成归纳谓词 `inductive Nat : Prop`、`inductive Bool : Prop`，构造子照抄 | 第三稿的清单没有写明这两个在 `Type` 中，挡不住。`Nat.add`、`Nat.mul` 与目标的辅助函数只对它们递归，取值也在它们里面，大消去条件不起作用，定义照旧成立。`Bool` 的两个元素由 (PI) 相等，`fun m => rfl` 就是目标的证明，`0 = 1` 也由 `rfl` 得到。断在第 6.1 节：$\nu$ 不是单射。现在清单写明在 `Type` 中（第 2.4 节） |
| A32 | 用一个副本的定值句给另一个副本求值。令 `Cov⟨g,h⟩` 是命题“每个 `X : Type⟨g⟩` 是某个 `Y : Type⟨h⟩` 的满射像”，把 `Nat.pow⟨g,h⟩ m n` 定义成：`Cov⟨g,h⟩` 成立时取 $m^n$，否则取 $0$ | 两个副本擦去标注以后一字不差。`Cov⟨1,1⟩` 成立，副本 ⟨1,1⟩ 有定值句的证明；由康托尔定理 `Cov⟨2,1⟩` 不成立，副本 ⟨2,1⟩ 恒为 $0$。若把前者的证明也算给后者，`Nat.pow⟨2,1⟩ 2 1 ≡ 2` 就给出 `False`。现在逐个副本证（第 2.4 节） |

A11、A12、A13 是写作过程中改动了规则的三次。A22–A27 是独立复核的第一轮查出来的：A22 改了归纳类型的编码，A23–A26 给规则与判据补了条件，A24 另修了玩具检查器，A27 改正了一处说明。A28 是第二轮查出来的；A29、A30 是作者随后按第 2.4 节末的原则再查一遍时补的。A31、A32 是第三轮查出来的。改后的判据没有被打穿。〔推导〕

---

## 10. 判据不损失强度；每条层数规则都有取到等号的实例

### 10.1 强度

> **定理 C.** 若 $\mathcal T(\prec)+\mathrm{AC}^+\vdash\Phi$，则有通过判据的环境，含闭项 `c : ∀ m, Rψ m = true`，并且不用任何公理。

证明。由定理 M1，$\mathcal T\vdash\Phi$。$\Phi$ 是低层句子，由选择说明第 1.6 节第 1 条，有数字 $n$ 使 $\mathcal T_n\vdash\Phi$。取解释说明第 2 节的定义，只把 `M` 换成截断的版本：

| 定义 | 级 | 说明 |
| --- | --- | --- |
| `N : Nat → Type⟨ω⟩` | $\omega$ | 步骤 $X\to\mathrm{Prop}\lhd\phi(\{X\})$ |
| `M₀ := (j : Nat) × N j` | $\omega+1$ | 无界的族 |
| `Mᵢ₊₁ := Mᵢ → Prop`，$i<n$ | $\omega+i+2$ | $n$ 条单独的定义，不是递归 |
| `M⁽ⁿ⁾ : Nat → Type⟨ω+n+1⟩` | | 对 $k$ 分 $n+1$ 次情形：$k\mapsto M_k$（$k\le n$），其余取 `Empty` |
| `Ty`、`D := Σ p, Ty p` | $\omega+n+1$ | 累积性把 `N k` 放进 $\mathrm{Type}\langle\omega+n+1\rangle$ |
| `SE α`、`seN`、`seM⁽ⁿ⁾` | $\phi$；$\omega+n+2$ | `seM⁽ⁿ⁾` 也分情形定义 |

其余定义与引理都是到 $\mathrm{Prop}$ 的递归或固定级上的构造，不产生 `Type` 之间的约束。逐处改动：`memTy` 在 `(true, k)` 处按 $k=0,\dots,n$ 分情形；关于每一层 `S`、`E` 的引理，在第二座塔上由对 $k$ 归纳改成 $n+1$ 次使用同一条后继引理；(T5$_1$)、(T6$_1$) 只在数字 $k<n$ 处需要，$M^{(n)}(k+1)\equiv(M^{(n)}k\to\mathrm{Prop})$ 由归约成立；新公理 $\mathrm{Lv}_1(x,k)\to k\le n$ 由 `Empty` 成立。末步不变。∎

〔推导·概要〕：改动后的各引理没有逐条重写；解释说明本身没有编译过。

> **推论 10.1.** 下列各条等价：有通过判据的 Lean 证明；有通过判据且不用公理的 Lean 证明；$\mathcal T(\prec)+\mathrm{AC}^+\vdash\Phi$；$\mathcal T\vdash\Phi$。

由通过判据推出后两条是定理 S〔推导·完整〕；反过来是定理 C〔推导·概要〕。引用这个等价时要带上“概要”。

所以误拒不影响强度：$\Phi$ 若在 $\mathcal T(\prec)+\mathrm{AC}^+$ 中可证，就有**某一份**通过的证明。它是由 $\mathcal T$ 的推导重新造出来的，可以与被拒绝的那一份毫无关系；这里没有说被拒绝的证明稍作改写就能通过。定理 C 的 $n$ 来自紧致性，没有给出上界：这样的证明存在时，逐个搜索总能找到它，但事先不知道要找多久。

### 10.2 层数规则取到等号的实例

> **命题 10.2（在 ZFC 中）.** 对每条层数规则，有实例使结论中的层数一点也不能降低：任何与这个类型等势的集合都不在更低的 $\mathbf V_c$ 中。

这只说规则逐条不能改小，不是说判据对每个环境都最优；第 7.2 节列出了误拒。

证明。$\lvert\mathbf V_k\rvert=\beth_k$，$\lvert\mathbf V_{\omega+j}\rvert=\beth_{\omega+j}$；$\mathbf V_c$ 的元素的势至多 $\lvert\mathbf V_{c^-}\rvert$（$c=c^-+1$），$\mathbf V_\omega$ 的元素的势小于 $\beth_\omega$。
用到柯尼希定理的两个推论〔只凭记忆：标准事实〕：$\beth_\omega^{\aleph_0}>\beth_\omega$，$\prod_n\beth_n>\beth_\omega$。
- $\mathrm{Type}\langle g\rangle\lhd g+1$：$\lvert\mathbf V_g\rvert=\beth_g$，所以 $c^-\ge g$。
- $\Pi$ 的 $a+1$：取 $A=\mathbf V_{a^-}$，$\lvert A\to\mathrm{Prop}\rvert=2^{\lvert\mathbf V_{a^-}\rvert}=\lvert\mathbf V_a\rvert$，所以 $c^-\ge a$。
- $\Pi$ 的 $b$（$b\ge2$，$b\ne\omega+1$；$b=1$ 时由 $a+1$ 决定）：定义域取一个点，$B=\mathbf V_{b^-}$，势是 $\lvert\mathbf V_{b^-}\rvert$，所以 $c^-\ge b^-$。
- $\Pi$ 的 $(\cdot)^\sharp$：$\omega+1$ 处取 $\mathbb N\to\mathbf V_\omega$，势是 $\beth_\omega^{\aleph_0}$；上界 $\omega$ 处取 $\Pi n,N_n$，势是 $\prod_n\beth_n$。两者都大于 $\beth_\omega=\lvert\mathbf V_\omega\rvert$，所以 $c^-\ge\omega+1$。
- (R-I)，有限分支：标签取 $\mathbf V_{\ell^-}$ 时等号成立；$(\cdot)^\sigma$ 取 $\Sigma n,N_n$，势是 $\beth_\omega$，不在 $\mathbf V_\omega$ 中。
- (R-I)，分支的 $z^\sigma+1$：两个叶子，一个以 $\mathbf V_{z^-}$ 分支的构造子，势至少是 $2^{\lvert\mathbf V_{z^-}\rvert}=\lvert\mathbf V_z\rvert$。层数无界时取两个叶子与构造子 `node (n : Nat) (f : N n → T)`：势 $\kappa$ 满足 $\kappa\ge2^{\beth_n}$（一切 $n$），所以 $\kappa\ge\beth_\omega$；又 $\kappa\ge\kappa^{\aleph_0}\ge\beth_\omega^{\aleph_0}>\beth_\omega$，所以 $c^-\ge\omega+1$。
- (R-I)，标签的 $\ell^\sharp$：叶子带 $\mathbf V_\omega$ 中的标签（或带 $\Sigma n,N_n$ 中的标签），另一个构造子以 $\mathbb N$ 分支，势至少是 $\beth_\omega^{\aleph_0}$。
- (R-Q)：取相等关系，商与原类型等势。∎

〔推导·完整〕。$(\cdot)^\sharp$ 一条说明它不是编码方式造成的：第二座塔的第一层在可数乘积下真的不封闭。`rank_check.py` 另算了其中多数实例的势。

---

## 11. 常见库写法清单

库中定义怎样写都 〔只凭记忆〕，没有打开 Mathlib；级的计算是 〔推导〕，以所写的定义为准。四种判断：
- **片段内**：选好级就通过；
- **改写**：按说明改动后通过；
- **更长**：内容本身超出两座塔，把塔加长到某个可数长度就够（第 12 节，概要）；
- **超出**：任何可数长的塔都不够。

$a$ 表示 $\alpha\lhd a$，$a$ 是后继级。

### 11.1 具体数学对象：都在有限级

| 写法 | 判断 | 级 |
| --- | --- | --- |
| `Nat`、`Int`、`Rat`、`Char`、`String`、`List ℕ`、`Fin n`、`Decidable p` | 片段内 | $1$ |
| `Nat` 字面量与 `Nat.add` 等的直接求值 | 片段内 | 不涉及级；`Nat.add`、`Nat.mul` 要核对定义，其余每个先要有定值句的证明（2.4、5.3） |
| `ℝ`：`ℕ → ℚ` 的子类型的商，再套结构体 | 片段内 | $2$；`ℂ`、`ℝ≥0`、`ENNReal`、`ℚ_[p]` 也是 $2$ |
| `Set α`；`Filter α`、`TopologicalSpace α`、`MeasurableSpace α` | 片段内 | $a+1$；$a+2$ |
| `MetricSpace α`、`UniformSpace α` | 片段内 | $a+2$ |
| `MeasureTheory.OuterMeasure α`、`Measure α`（`Set α → ENNReal`） | 片段内 | $a+2$ |
| `Lp`（可测函数的商）、连续线性映射、它们上的拓扑 | 片段内 | 每取一次函数空间或拓扑，加一或二 |
| `Finset`、`Multiset`（`List` 的商） | 片段内 | 代价 $0$ |
| 上确界 `sSup` 在一个固定的完备格里 | 片段内 | 不涉及 `Type` |
| 归纳定义的 σ 代数、Borel 层级（值在固定的 `Set (Set α)` 中的超限递归） | 片段内 | 递归代价 $0$ |

一份停留在 $\mathbb R$、$\mathbb C$、$L$ 函数、测度、算子的证明，全部对象都在有限级；第二座塔完全用不到。

### 11.2 语言机制

| 写法 | 判断 | 说明 |
| --- | --- | --- |
| 结构体、η、投影、类型类层级 | 片段内 | 代价 $0$。`Ring α` 含运算 $\alpha\to\alpha\to\alpha$，级是 $a+1$，比 Lean 的层级高一，标注时结果的 `Type` 单独取级即可 |
| 打包的对象（`RingCat` 等） | 片段内 | 含字段 `Type⟨g⟩`，级 $g+1$ |
| `Decidable` 实例、`Classical.propDecidable`、`Classical.epsilon` | 片段内 | 选择取 $\prec$-最小元 |
| `WellFounded.fix`、`Acc.rec`，值在固定类型或 `Prop` 中 | 片段内 | 代价 $0$ |
| 同上，值是 `Type` | 看步骤 | 代价为零或下标有限时通过；从第二座塔出发、代价为正时属于“更长”；关系是变元时属于“超出”（8.5 c5） |
| 结构递归的编译（`brecOn`、`below`） | 片段内 | 把类型做成乘积，代价 $0$ |
| `ULift`、`PLift`、`Shrink`、`Small`、`UnivLE` | 片段内 | 不改变约束 |
| 嵌套、互递归归纳类型 | 片段内 | 5.4 |
| `opaque`、`partial` 编译出的常量 | 片段内 | 取定义体的值 |
| `native_decide`、自定义公理、`sorry` | 拒绝 | 不在三条公理之内 |
| `Lean.reduceBool`、`Lean.reduceNat` 的本机求值 | 拒绝 | 不在第 3.5 节的等式规则之内；用 `rfl` 过核时公理清单上看不出来（2.2） |
| `t.i`，`t` 是 `Prop` 中的结构体 | 看字段 | `And` 的两个投影可以；`Exists` 的不可以（3.3） |
| 全称量化的命题 `∀ (ι : Type*) …` 作假设用 | 片段内 | 每次使用的级固定；不同的级要复制声明 |

### 11.3 基数、序数、维数

记 $\mathrm{Cardinal}\langle g\rangle$、$\mathrm{Ordinal}\langle g\rangle$，级都是 $g+1$。使用 (X4)。

| 写法 | 判断 | 说明 |
| --- | --- | --- |
| `Cardinal` 的次序、$+$、$\cdot$、$\aleph_0$、`toNat` | 片段内 | 任何 $g$ |
| 幂 $\kappa^\lambda$、$c<2^c$、后继基数 | 片段内 | 每用一次升一级；或者取 $g=\omega$，不升级 |
| 族的和、`bddAbove_range`、族的上确界 | 片段内 | $g\ne\omega$，且 $g$ 不低于指标类型的级 |
| 对**同一个** `Cardinal` 同时要求上两行封闭 | 超出 | 这就是 (CU)；典型例子是 `univ_inaccessible` |
| `Module.rank`、`finrank` | 片段内 | 维数是 $\{s:\mathrm{Set}\,M\mid\text{线性无关}\}$ 上的上确界；指标的级是 $m+1$（$M\lhd m$），`Cardinal` 取 $m+1$ 或更高 |
| 良序定理、`WellOrderingRel`、`Cardinal.ord` 及其下游 | **改写** | 库的证明借道 $\sigma\hookrightarrow\mathrm{Cardinal}$，被拒绝（8.5 c4）。换成佐恩引理的直接证明，层数只多固定的几层 |
| 无穷基数 $\kappa\cdot\kappa=\kappa$ | 改写 | 只因为用了上一行；换掉以后通过 |
| `Ordinal` 的 $+$、$\cdot$、幂、族的上确界、$\varepsilon_0$ | 片段内 | $g\ne\omega$ |
| `ω₁`、$\aleph_1$、$\aleph_n$（$n$ 是数字） | 片段内或改写 | 用良序的类型直接定义，片段内。若库里由“全部序数与全部无穷基数的序同构”给出〔只凭记忆：很可能如此〕，那条路要求同一个 `Cardinal` 既有后继基数、又有族的上确界，须改成直接定义 |
| 固定的可数序数处的 $\aleph_\alpha$、$\beth_\alpha$，$\alpha\ge\omega\cdot2$ | 更长 | $\alpha<\omega\cdot2$ 时片段内（$\aleph_{\omega+n}$、$\beth_{\omega+n}$ 逐个写出） |
| `aleph`、`beth` 对一切序数严格增 | 超出 | 序数有不可数多个，于是有不可数多个不同的无穷基数，理由同 8.5 的 (c4)；`beth` 还直接给出 `Tow`（8.5 的 (c3)） |
| 宇宙是不可达基数（`Cardinal.IsInaccessible` 用在宇宙的基数上） | 超出 | 强极限给出对幂的封闭，正则给出对可数和的封闭，合起来就是 (CU) |

### 11.4 范畴

| 写法 | 判断 | 说明 |
| --- | --- | --- |
| `Type u` 的范畴、`ModuleCat R`、函子范畴、米田引理 | 片段内 | 对象 $\mathrm{Type}\langle g\rangle$，$\mathrm{Hom}$ 的级取 $g+1$（$g=\omega$ 时仍取 $\omega$） |
| 命题里对函子、自然变换作量词 | 片段内 | 8.4 |
| 小极限、小余极限 | 片段内 | $g$ 是后继，指标范畴的级低于 $g$，$g\ne\omega+1$ |
| 自由对象、伴随、反射子范畴 | 片段内或改写 | 自由函子若用 `Finsupp` 实现，代价为正，要同一个 $g$ 就只能取 $\omega$；用有限表的商则代价为零 |
| 同一个大范畴既有一切小极限，又对幂类构造封闭（例如内射包用 $\prod_{M^\ast}\mathbb Q/\mathbb Z$） | 改写 | 换成代价为零的构造，或把两次使用标在不同的级 |
| 层与层化（景的级低于 $g$） | 片段内 | 覆盖是箭头的集合，级是固定的有限增量 |
| 超限的小对象论证 | 片段内 | 步骤是推出与余极限，代价 $0$（$g$ 是足够高的后继） |

### 11.5 类型值的递归

| 写法 | 判断 | 说明 |
| --- | --- | --- |
| 分裂域沿次数的递归（步骤是 $K[X]/(f)$） | 片段内 | 代价 $0$（级至少是 $2$，且不是 $\omega+1$） |
| 代数闭包写成 $\mathbb N$ 步并 | 片段内一次 | 每步的多项式环用 `Finsupp`，代价为正，取 $g=\omega$，结果在 $\omega+1$。若库里已改成一步构造〔只凭记忆：较新的版本可能如此〕，则在有限级 |
| 在上一行的结果上再做一次同样的递归 | 改写，或更长 | 从 $\omega+1$ 出发、代价为正，拒绝。用一步的构造，或代价为零的多项式环；不改写则要有第三个极限层 |
| 从 $\Sigma j,N_j$ 出发、步骤 $X\to\mathrm{Prop}$ 的 `Nat.rec`（例 (a)） | 更长 | 长度取大于 $\omega\cdot2$ 的极限就够（12.2）；改写不掉，因为它给出 $\mathrm{Con}(\mathcal T)$ |
| `PSet`、`ZFSet` | 片段内，但性质要分开 | 对集、分离与替换（像集）对任何 $g$ 都有，因为像集不改变指标类型。幂集只有 $g=\omega$ 时有；并只有 $g\ne\omega$ 时有。**幂集与并**在同一处同时使用则超出：取 $U:=\mathrm{PSet}$、$\mathrm{El}\langle\alpha,A\rangle:=\alpha$ 就是 (CU) |
| $V_\alpha$ 对一切序数 $\alpha$ | 超出 | 定义 $V_\alpha=\bigcup_{\beta<\alpha}\mathcal P(V_\beta)$ 在同一处既要幂集又要并 |

### 11.6 最值得先查的三处

一份实际的证明若只做分析与数论，对象都在有限级，拒绝只会来自辅助性的库引理。按上表，先查：
1. 是否经过 `WellOrderingRel`（对任意指标集取良序或线序时常用到，例如度量空间仿紧性的证明〔只凭记忆〕；基数的序数代表也用到）；
2. 是否在同一个 `Cardinal` 实例上既用幂（或后继基数）又用族的上界；库里的 `aleph` 与 `ω₁` 也要查；
3. 是否有取值为 `Type` 或打包结构的递归，且从另一个这样的递归的结果出发。

---

## 12. 换成更长的塔：哪些限制可以去掉

本节全部是〔推导·概要〕。第 0–11 节说两座塔，不依赖本节。

### 12.1 怎样改判据，结论怎样接上

加长塔说明把塔的层号换成层记号系统 $\mathfrak N$ 的记号，理论叫 $T_{\mathfrak N}$：层 $0$ 是自然数，后继层是下一层对象的全体集合，极限层是全部较低层的带标签的并。长塔选择消去再加一个良序全体对象的谓词 $\sqsubset$，公理叫 $\mathrm{AC}^{\mathrm{gl}}$。以下设 $\mathfrak N$ 满足 (N0)–(N3)，$\prec$ 是合法记号上的线序，类别与次序相容（加长塔说明的 (N4)），并且 $\mathrm{Ar}$ 连同 (T7)(T8) 推出这些事实：(N0)、(N3) 的句子，线序，(N4)，以及证书用到的具体记号的类别、前驱与先后。(N3) 的句子是 $\mathrm{Suc}(1)$、$1^-=0$，即长塔选择消去第 8.0 节的 (B0)；末步靠它知道层 $1$ 的对象就是自然数的集合，线序与 (N4) 推不出它。加长塔说明第 2 节写出的系统，取那里第 1.2 节的标准 $\mathrm{Ar}$，都满足这些条件，包括序型为 $\omega\cdot m$、$\omega^2$、$\varepsilon_0$ 的系统。说塔的**长度**是 $\alpha$，指 $\prec$ 的序型是 $\alpha$，层号是一切 $\gamma<\alpha$。

级取遍 $1\le\gamma<\alpha$，每处都是具体的记号。规则这样改：
- 层数式加上 $\phi_\lambda(X)$（$\lambda$ 极限）：“一个只依赖 $X$ 的、小于 $\lambda$ 的层”。原来的 $\phi$ 是 $\phi_\omega$。
- 次序：$c<\lambda$ 时 $c\le\phi_\lambda(X)$；$X\subseteq X'$ 时 $\phi_\lambda(X)\le\phi_\lambda(X')$；$\phi_\lambda(X)\le\lambda$。其余由传递得到，例如 $\mu<\lambda$ 时 $\phi_\mu(X)\le\mu\le\phi_\lambda(X')$，$c>\lambda$ 时 $\phi_\lambda(X)\le c$。
- $\sup_x\phi_\lambda(X)=\lambda$（$x\in X$）。
- $e^\sigma$、$e^\sharp$ 把每个极限 $\lambda$ 送到 $\lambda+1$、$\lambda+2$，$e^\sharp$ 把 $\lambda+1$ 也送到 $\lambda+2$。
- (R-E$\omega$)、(T-S$\omega$) 对每个极限 $\lambda$ 各有一条：$t:\mathrm{Type}\langle\lambda\rangle$ 推出 $t\lhd\phi_\lambda(\mathrm{FV}(t))$；$T\lhd e$，$e$ 是小于 $\lambda$ 的常数或 $\phi_\mu(X)$（$\mu\le\lambda$），推出 $T:\mathrm{Type}\langle\lambda\rangle$。(R-E)、(T-S) 里的 $g\ne\omega$ 换成“$g$ 不是极限”。

每个极限级都像 $\omega$ 一样，逐点吸收有限的代价。

> **命题 12.1（概要）.** 设 $E^\sharp$ 按改动后的规则可推导，满足标准声明条件，含闭项 `c : ∀ m, Rψ m = true`。设 $\lambda$ 是极限记号，推导树里全部的级、层数式与各 $g+1$ 都不超过 $\lambda+n$，$n\ge1$，并且 $\lambda+1,\dots,\lambda+n+6$ 都是 $\mathfrak N$ 的合法记号。则 $T_{\mathfrak N}(\sqsubset)+\mathrm{AC}^{\mathrm{gl}}\vdash\Phi$。

构造与第 1 节相同，只是极限可以有许多个。对 $p\prec\lambda$ 用 (T8) 沿记号递归，造出累积结构 $(U_p,\varepsilon_p)$ 与 $q\prec p$ 时的嵌入 $j_{q,p}:U_q\to U_p$：后继处照第 1.3 节，极限处取较低各层在嵌入下的极限，选层号最小的代表。这些都写成 $L_\lambda$ 上的关系，在层 $\lambda+3$，递归函数在层 $\lambda+6$。$\lambda$ 以上再接 $n$ 层得到 $W$，第 1.3–1.5 节与第 4–6 节逐条照搬，良序用 $\sqsubset$ 在 $W$ 上的限制。

往下接另外两篇说明：

```text
𝔑 上的带级证书
   │  命题 12.1〔推导·概要〕
   ▼
T_𝔑(⊏)+AC^gl ⊢ Φ
   │  长塔选择消去的定理 1：𝔑′ 是在 𝔑 的全部记号之上加一个极限记号，再加四个后继记号
   ▼
T_𝔑′ ⊢ Φ
   │  加长塔说明的定理 A
   ▼
不加公理的 Lean 4 中有类型为 ∀ m, Rψ m = true 的闭项
```

后两步合起来就是长塔选择消去的推论 6.3。它们要求 $\mathfrak N$ 的 (N0)–(N3) 与 $\mathrm{Ar}$ 各句的译式在不加公理的 Lean 中可证；其中的可达性不能换成“真的是良序”（加长塔说明的命题 11.2）。两篇的证据等级见它们各自的开头，本文没有复核它们的证明。

### 12.2 去掉的限制

1. **从第二座塔出发的、代价为正的类型值递归。** $M$ 的约束 $\gamma\ge\omega+1$、$\gamma\ge\gamma+1$ 在 $\gamma=\omega\cdot2$ 处有解，$\Sigma k,M_k\lhd\omega\cdot2+1$。每再套一次这样的递归，多用一个极限：从 $\mathbb N$ 算起嵌套 $m$ 次（$N$ 是 $m=1$，$M$ 是 $m=2$）需要到 $\omega\cdot m$ 再加固定的有限多层。长度 $\omega^2$ 容纳一切固定的嵌套次数。例 (a)、(c1)、(c2) 在长度是大于 $\omega\cdot2$ 的极限时通过，或者长度是 $\omega\cdot2$ 再加足够多的有限层；代数闭包反复取也通过。长度恰为 $\omega\cdot2+1$ 不够：$\mathrm{Type}\langle\omega\cdot2\rangle\lhd\omega\cdot2+1$，动机的类型 $\mathbb N\to\mathrm{Type}\langle\omega\cdot2\rangle\lhd\omega\cdot2+2$，都没有这样的层。
2. **把层号不同的对象装进一个有限序列。** 类型是 $\mathrm{List}(\Sigma k,M_k)$，级是 $\omega\cdot2+1$（表与 $\Sigma$ 的代价为零）。在两座塔里做不到，是因为第二座塔没有把各层合在一起的层；极限层正好提供它。统一升层、$\forall n\,\mathrm{Con}(\mathcal T_n)$ 也随之可得。
3. **`iter` 引理的实例 $F=(\cdot\to\mathrm{Prop})$** 从任何起点都通过，结果放在下一个极限之上。

**只去掉一半的限制。** 沿一个固定的长良序（一个具体的记号，例如 $\omega^2$ 或 $\varepsilon_0$）作代价为正的递归，或者把第 1 条的递归再对变元 $m$ 迭代：塔够长时，所要的对象在解释里都存在，但 12.1 的层数式会误拒。原因是 $\phi_\lambda(X)$ 只记录“小于 $\lambda$”，不记录增量，取上界就跳到 $\lambda$。要接受它们，得让级依赖变元，例如 $F(x):\mathrm{Type}\langle\omega\cdot o(x)\rangle$，或者加一条“从 $X$ 出发迭代 $k$ 次有限代价的步骤，层数小于 $X$ 之后的下一个极限”的规则。这一扩充没有做〔未证〕。

这里的等级仍是逐个证书固定的：层号是变元的量词“对塔的一切层”还是没有。

〔归档后补记〕对两座塔的判据，让级依赖变元的扩充已另文写出，并有第二位读者的复核：`rh-sentence-level-functions.md`。那里的层函数只取有限值。“从 $X$ 出发迭代有限代价的步骤，层数小于 $X$ 之后的下一个极限”是它的推论 2.1，对有限层的量词是推论 2.2。上面说的 $F(x):\mathrm{Type}\langle\omega\cdot o(x)\rangle$ 这类取值在极限以上的级，在那里只到概要（第 3.6 节），仍没有做。那篇说明的复核另对本文提了三条建议，都还没有改进本文：第 7.2 节添一条规则；第 2.4 节的标准声明条件把 `Nat`、`Nat.add`、`Eq`、`Exists` 列在一处；第 7.3 节点名“层函数的系数是自然数”与“限制类型里面的项先查类型”。

### 12.3 与长度无关、必须保留的限制

1. **同一处 `Type` 同时对幂与 $\mathbb N$ 指标的族封闭（(CU)）。** 对幂封闭要求极限级 $\lambda$；对 $\mathbb N$ 指标的族封闭要求 $\lambda$ 不是可数个较小层的上确界。记号系统的塔是可数的，每个极限都是可数个较小层的上确界，所以无论多长都不行。塔每加长一次，只是把 (CU) 的截断版本推高。
2. **$\mathrm{ZFSet}$ 同时满足幂集与并，$V_\beta$ 对一切序数 $\beta$，宇宙是不可达基数；`aleph`、`beth` 对一切序数，基数论证 (c4)。** 前三项都含 (CU)。后三项给出不可数多个不同的无穷基数，而可数长的塔里（广义连续统假设下）只有可数多个。(c4) 改写以后不需要。
3. **沿任意良基关系（关系本身是变元）的、代价为正的类型值递归。** 秩没有预先的界。
4. **`Type` 读作“塔的一切层”。** 原因同命题 8.1，只涉及层号变元；它在更长的塔上是否仍有同样的证明没有查〔未证〕。
5. **不带标注的等式检查、定义域逆变**（A11、A12）。这是语法层面的要求。
6. **$\mathrm{Type}:\mathrm{Type}$ 与三条以外的公理。**

归纳成一句：加长塔可以把“高度”放宽到任何固定的记号，放不宽的是“同一个宇宙既对幂、又对 $\mathbb N$ 指标的并封闭”。

### 12.4 一张对照表

| 写法 | 两座塔 | 长度 $\omega\cdot3$ | 长度 $\omega^2$ | 任何可数长度 |
| --- | --- | --- | --- | --- |
| $N$（从 $\mathbb N$ 出发取幂 $\omega$ 次） | 通过 | 通过 | 通过 | 不小于 $\omega\cdot2$ 的极限长度通过 |
| $M$（从 $\Sigma N$ 出发取幂 $\omega$ 次） | 拒绝 | 通过 | 通过 | 大于 $\omega\cdot2$ 的极限长度通过 |
| 这种递归从 $\mathbb N$ 起嵌套 $m$ 次，$m$ 是数字 | $m\le1$ | $m\le2$ | 通过 | 大于 $\omega\cdot m$ 的极限长度通过 |
| $m$ 是变元（再对 $m$ 递归） | 拒绝 | 拒绝 | 拒绝 | 大于 $\omega^2$ 的极限长度里对象存在，但要扩充层数式 |
| 沿 $\varepsilon_0$ 的记号递归 | 拒绝 | 拒绝 | 拒绝 | 大于 $\varepsilon_0$ 的极限长度同上 |
| (CU)、`beth`、`aleph` | 拒绝 | 拒绝 | 拒绝 | 拒绝 |

---

## 13. 没做成的部分与检查点

### 13.1 没有做的

- 没有机器检查，没有运行 Lean，没有打开 Mathlib 或任何文献。核语言的描述（第 2.1 节）与库的写法（第 11 节）都凭记忆；记错时影响哪一步见第 13.2 节。
- **没有检查任何一份实际的证明。** 判据是否适用于某份 RH 的 Lean 证明，本文不提供任何证据。
- $\mathrm L^\sharp$ 与核的实际算法之间的关系没有处理：可靠性只对在 $\mathrm L^\sharp$ 中可推导的证书成立；核接受的证明能不能总写成这样的证书，没有答案。
- 多层嵌套的归纳类型、定理 C 的改写、引理 8.2 各引理的证明项、第 12 节，只到概要。
- 从真实导出格式读入、产生证书、检查证书的程序都没有写；归档的检查器是玩具（第 7.3 节）。
- 第 2.4 节的固定清单没有写成可以直接比对的文件：`Rψ` 与辅助函数在解释说明第 9.1 节按模式匹配写出，没有改写成 Lean 的递归子（检查目录的 `standard_list.py` 用玩具检查器的项写了一遍，在小范围上与通常的函数对照过）。第 2.4 节的定值句没有在 Lean 里证过。

### 13.2 凭记忆的事实，记错了影响哪一步

$\mathrm L^\sharp$ 是一份封闭的规则清单，清单里的每条规则都在第 5 节验证过。所以定理 S 本身不依赖下表；下表决定的是真实的 Lean 证明能不能写成 $\mathrm L^\sharp$ 的证书。核若比清单宽，用到宽处的证明写不进来，后果是误拒。

| 凭记忆的事实 | 用在哪里 | 若记错 |
| --- | --- | --- |
| 核的等式规则只有 β、δ、ζ、ι、K、商、函数 η、结构 η、单元 η、证明无关、字面量的展开与加速、本机求值 | 2.1、3.5 | 漏一条：误拒 |
| 投影只用于单构造子的类型；`Prop` 中只许证明字段，并且不依赖前面的数据字段；有的版本允许带指标或递归的类型 | 3.3 的 (T-Proj) | 核更宽：误拒 |
| 大消去的条件；`Sort u` 中的归纳类型按 `u` 是否可能为 0 判断 | 3.4、4.3 | 核更宽：误拒 |
| 严格正性在必要时先归约再查；后面的字段不能依赖递归字段 | 3.4 | 误拒；证书检查器自己查 (R-I) 的前提 |
| 嵌套类型化成互递归块，嵌套处的参数不含局部变元，递归子按原来的 $J$ 陈述 | 5.4 | 第 5.4 节要重做；不含嵌套的证书不受影响 |
| `propext`、`Quot.sound`、`Classical.choice` 的陈述，以及其中 `Eq`、`Iff`、`Nonempty` 的定义 | 2.4、3.3、4.4 | 清单要改正，并对改后的陈述重查第 4.4 节 |
| `Quot.lift` 要求 $f$ 尊重 $r$；`Quot.lift f h (mk a)` 归约成 `f a`；`Quot.ind` 只到 `Prop` | 3.4、3.5 | 同上 |
| 目标的类型不含宇宙变元，声明没有环，所以展开后的实例有限 | 2.2 | 证书可能不存在：误拒 |
| 被加速的函数是 `add sub mul div mod gcd beq ble land lor xor shiftLeft shiftRight pow log2 succ` 一类 | 2.4、3.5 的 (Lit) | 名单长短无所谓，库里怎样定义也无所谓：`succ` 是构造子，`add`、`mul` 要核对定义，其余每个先要有定值句的证明 |
| 字符串字面量展开成字符列表；较新的版本里 `String` 的内部表示可能变了 | 3.5 的 (Lit) | 误拒，或要改 (Lit) 的写法 |
| `opaque` 不展开；`partial`、`unsafe` 的实现不进入定理 | 2.1、11.2 | 误拒 |
| `funext` 由 `Quot.sound` 推出 | 4.4 | 不影响：它在解释里直接为真 |

### 13.3 独立复核

一位没有参与写作的读者以找错为目的读了三轮。没有第三位读者。

**第一轮**读第一稿，重推了第 1–6 节的规则与引理、命题 7.1、第 8 节的论证，并另写程序。定理 S 没有被推翻，但第一稿不能照字面引用。他查出的问题是：
- 错误：归纳类型的标签写成平的组，两个构造子可以同值（A22）；`PSet` 在级 $\omega$ 缺的是并，第一稿写成替换（A27）；第 1.5 节末一处层号写错一层；玩具检查器收下三类不该收的输入（A24）。
- 缺口：投影的类型规则（A23），本机求值（A26），(R-I) 的前提（A24），标准声明条件（A25），$n'$ 的常数，嵌套归纳类型与字面量直接求值的证明。
- 写得过宽的话：“必须拒绝”少了条件（第 8.2 节），“误拒只是写法上的”（第 10.1 节），第 10 节的标题，推论 10.1 没有写明有一半只到概要。

他这一轮的程序没有归档。它们与改后的正文一致：167565 个随机类型的层数都不低于由基数得到的下界；3000 个随机项在有限集的解释里求值，值都在类型里，归约前后相等；定理 C 的定义部分在 $n=1,2,3$ 时写成项并通过玩具检查器；第 11 节的级重算了 177 行。

**第二轮**读第二稿全文，确认第一轮的意见已经落实，重推了第一稿里没有的几段：第 4.2 节改后的证明，(X4) 对载体加关系的情形，命题 12.1 的前提与接口，`beth` 给出 `Tow` 的一段，引理 1.3a，推论 5.3。他从副本重跑全部程序，输出与记录逐字节相同，另造变体试玩具检查器（第 7.3 节）。证明里没有查出错误。查出的问题是：
- 标准声明条件只比对目标用到的名字，漏了公理的陈述用到的 `Iff`、`Nonempty`；照字面，一个没有数学内容的环境也满足定理 S 的前提（A28）。第一轮也漏了这一处。
- 三条公理的陈述没有写出来；命题 12.1 少写了记号 $1$ 是 $0$ 的后继等前提；$n$ 不必从展开以后的推导读出；另有几处笔误。

**第三轮**只读第二轮以后由作者补的几处：第 2.4 节的三条与定值句（A29、A30），第 5.3 节“直接求值”的证明，第 3.3、3.4 节的“名字不重复”、类型要有层数与 `Quot` 四个常量的陈述，第 4.4 节 $S=\mathrm{Prop}$ 的一条，第 7.2 节 (X3)、(X4) 的前提，第 12.1 节的前提与 $\phi_\lambda$ 的次序，`axiom_constants.py` 的第三个环境。证明都成立。查出标准声明条件的两处漏写：清单没有写明 `Nat`、`Bool` 在 `Type` 中（A31），第 3 条没有写明定值句要逐个副本证（A32）。他用程序演示了这两个环境，并给出 `Nat.add`、`Nat.mul` 以外 13 个被加速的函数的定值句（现在列在第 2.4 节），在有限范围上核对它们各把函数定死。另提醒两处写检查器时容易做错的地方，已写进第 2.4 节第 2 条与第 7.1 节末。这一轮的程序在检查目录里（第 7.3 节）。

以上三轮的问题都已改正。改后定理 S 的结论不变，前提写全了，$n'$ 有了明确的值。

**三轮都没有查的**：定理 C 中各引理的改写；多层嵌套；(c4)(c5) 用到的可构造集事实；核语言与库的写法；所引几篇说明的证明。

### 13.4 最可能出错的四处

1. **等式检查与标注（第 3.3、3.5 节，攻击 A11、A12）。** 判据要求在带标注的项上做等式检查，定义域不许放宽。若实现时为了省事擦掉标注再比较，判据立即不可靠。反过来，这也是误拒的主要来源。
2. **级 $\omega$ 处的层数计算（第 3.1、3.2 节，A13、A15）。** $\phi(X)$ 的变元集合、取上界的次序、$b^\sharp$ 对 $\omega+1$ 的修正，少算一处就会接受 (a) 一类的环境。
3. **归纳类型（第 3.4、4.2、4.3、5.4 节）。** 标签必须决定构造子（第一稿就错在这里）；有限分支与一般分支的区别；分支类型与标签的层数；指标不计入层数，但出现在指标里的项要在带级的指标类型中；大消去条件必须保证指标决定数据字段；严格正性要由证书检查器自己查。
4. **标准声明条件（第 2.4 节，A25、A28–A32）。** 它补过三次：先漏了公理的陈述用到的名字，又漏了 `Quot` 自己，再漏了“`Nat`、`Bool` 在 `Type` 中”与“定值句逐个副本证”两句。凡是解释里按通常的意思读的名字，都要在清单上。以后若加进新的规则或公理，先看它的理由里读了哪些名字。
