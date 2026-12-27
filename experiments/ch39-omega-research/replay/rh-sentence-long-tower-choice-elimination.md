# 长类型塔上的选择消去

[`rh-sentence-choice-elimination.md`](rh-sentence-choice-elimination.md)（下称**归档证明**）说：两座类型塔的理论 $\mathcal T$ 加上每一层的良序，证出的算术句子与规范句子，$\mathcal T$ 自己也能证。[`rh-sentence-tower-generalization.md`](rh-sentence-tower-generalization.md)（下称**推广稿**）把 $\mathcal T$ 换成沿任意层记号系统 $\mathfrak N$ 的塔的理论 $T_{\mathfrak N}$，但不含选择。本文把选择消去做到这些加长的塔上：在塔顶再接一个极限层与四个后继层，就不需要选择了；对标准的记号系统，不加层也行。

- 系统 $\mathcal T$、演算与规范句子 $\Phi$ 的写法见 [`rh-sentence-zero-axiom-interpretation.md`](rh-sentence-zero-axiom-interpretation.md)，下称**解释说明**。
- 记号系统与 $T_{\mathfrak N}$ 的定义取自推广稿第 1 节，逐条相同。
- 定理 1–4 与命题 10.2 的证明不用推广稿的任何结果。引用它的结果只有四处：推论 6.3 与第 11 节以它的定理 A 为前提；第 11.2 节引用它的命题 11.2；第 10.1 节的表引用它写出的几个记号系统；第 7 节与归档证明对照时，引用它第 1.6 节的翻译。它第 10 节关于强度的比较，本文没有用到。

全文手工推导。没有 Lean，没有机器检查，没有打开任何文献。以找错为目的的独立复核没有发现推翻定理的错误；它指出的问题都已改正，见第 13.5 节。证据标注：
- 〔推导〕：步骤全部写出，可以逐行核对。
- 〔推导，概要〕：只有路线与每一步用到的引理。
- 〔精确〕：有限的整数或集合计算，写明程序。
- 〔只凭记忆〕：标准事实，没有查原文，集中列在第 12 节。
- 〔未核〕：没有检查。

有限部分的核对程序在目录 [`rh-sentence-long-tower-choice-elimination-check/`](rh-sentence-long-tower-choice-elimination-check/)，下文只写文件名。重跑方法见第 13.2 节。

## 0. 结论

记号：L0 指不加任何公理的 Lean 4，没有 `propext`、`Quot.sound`、`Classical.choice`，也没有自定义公理；$T_{\mathfrak N}$ 是层记号系统 $\mathfrak N$ 上的类型塔理论（第 1.1 节）；$T_{\mathfrak N}(\sqsubset)$ 是把一个二元谓词 $\sqsubset$ 加进语言并允许它出现在一切公式模式里；$\mathrm{AC}^+$ 是“每层良序”，$\mathrm{AC}^{\mathrm{gl}}$ 是它的最强写法：全体对象上一个良序，与极限层的标签相容（第 1.2 节）。$\mathrm{AC}^{\mathrm{gl}}$ 推出 $\mathrm{AC}^+$。

> **定理 1（主定理）.** 设 $\mathfrak N$ 满足 (N0)–(N3)，不要求 $\prec$ 是线序。令 $\mathfrak N'$ 为第 2 节写出的记号系统：在 $\mathfrak N$ 的全部记号之上加一个极限记号 $\Lambda$，再加四个后继记号 $\Lambda+1,\dots,\Lambda+4$。设 $\psi$ 是算术句子（可以含 $\mathcal F$ 的函数符号）或规范句子 $\Phi$。则
> $$T_{\mathfrak N}(\sqsubset)+\mathrm{AC}^{\mathrm{gl}}\vdash\psi\quad\Longrightarrow\quad T_{\mathfrak N'}\vdash\psi .$$
> L0 能证 $\mathfrak N$ 的 (N0)–(N3) 时，也能证 $\mathfrak N'$ 的 (N0)–(N3)。推导的变换逐行进行，是原始递归的。

所以 $\prec$ 是序型 $\alpha$ 的线序时，$\mathfrak N'$ 的序型是 $\alpha+5$：$\omega\cdot k\mapsto\omega\cdot k+5$，$\omega^2\mapsto\omega^2+5$，$\varepsilon_0\mapsto\varepsilon_0+5$。不需要先做 $\omega\cdot k$ 再做 $\omega^2$，证明对一切 $\mathfrak N$ 是同一个。$\mathfrak N$ 有最高层时，$\Lambda$ 紧接在它之后，类别仍是极限；定理不受影响，但这时不能把右边叫作 $T_{\alpha+5}$，见第 2.3 节。

> **定理 4（原地，标准记号系统）.** 设 $\mathfrak N$ 还满足第 8.0 节的初等条件 (B0)–(B4)（记号 1 是 0 的后继，$\prec$ 是合法记号上的线序，后继与极限名副其实），并且 $\mathrm{Ar}$ 认得出它顶端的形状（第 10.1 节的四种之一）。则上式可以取 $\mathfrak N'=\mathfrak N$。

定理 4 由定理 2（极限记号无界，或最大的记号是后继）与定理 3（最后一段序型是 $\omega$）合成。它回答了“是不是一般需要 $\mathfrak N'$ 严格更长”：对标准的记号系统不需要。定理 1 不依赖定理 2–4。

> **命题 10.2（归档证明的第一步为什么不能推广）.** 归档证明先用紧致性把用到的层压到有界范围。这一步的结论在 $\omega^2$ 上是假的：有算术句子在 $T_{\omega^2}$ 中可证，而在每个截到 $\omega\cdot a$ 的理论 $T_{\omega\cdot a}$（$1\le a<\omega$，设它们相容）中都不可证。

```text
T_𝔑(⊏) + AC^gl ⊢ ψ
   │
   │  第 2 节：𝔑′ = 𝔑 上面接 Λ, Λ+1, …, Λ+4。
   │           x ↦ ι(Λ,x) 把 𝔑 各层的对象单射到同一层 Λ，
   │           所以“对象的集合、二元关系、有限序列、满足关系”
   │           都是 Λ+1 … Λ+4 层的对象。
   ▼
在 T_𝔑′ 内部（第 3–4 节）
   从自然数出发，每一步加进“编码最小的、可定义而还没有的对象”。
   各步排成良序。全部这种良序的并仍是这种良序（策梅洛 1904 的论证），
   所以它不能再加长 ⟹ 没有可定义而还没有的对象了。
   它的论域就是内模型 M。
   │
   │  第 5 节：不能再加长 = M 对任意公式的概括成立；
   │           添加的先后次序 = M 上的良序 ⊏
   ▼
T_𝔑′ ⊢ (T_𝔑(⊏)+AC^gl 的每条公理)^M      ⟹  T_𝔑′ ⊢ ψ^M
   │  第 6 节：M 与外面有同样的自然数；ψ 是算术句子或 Φ 时 ψ^M ↔ ψ
   ▼
T_𝔑′ ⊢ ψ  ──（推广稿的定理 A，证明在那里）──▶  零公理 Lean 中的闭项
```

**证明为什么短。** 归档证明造可构造层级以后，用坍缩与凝聚说明概括成立。这里不需要：$\mathfrak N'$ 有一层装得下 $\mathfrak N$ 的全部对象，加对象的过程只能进行“装得下”那么多步，必定在某处停住；停住的地方概括自动成立。凝聚只在原地版本（第 8 节）里用到。

**照搬归档证明的路线会怎样。** 也可以沿一个固定的哈托格斯良序造可构造层级，再用凝聚证明概括。没有发现这条路线有走不通的地方；但它的大部分步骤可以省去，$\Lambda$ 之上的层数从 21 降到 4。逐条对照见第 7 节。

---

## 1. 理论

### 1.1 $T_{\mathfrak N}$

**记号系统。** $\mathfrak N=(\mathrm{ix},\mathrm{lt},\mathrm{kd},\mathrm{pd})$ 是四个 L0 闭项，$\mathrm{ix}:\mathbb N\to\mathrm{Bool}$ 判定合法记号，$\mathrm{lt}$ 是次序，$\mathrm{kd}$ 是类别（0 底层，1 后继，2 极限），$\mathrm{pd}$ 是后继记号的前驱。要求 L0 证明：
- (N0) $\mathrm{ix}\,0=\mathrm{true}$，$\mathrm{kd}\,0=0$；
- (N1) 对一切自然数 $p$，$p$ 对关系 $\mathrm{lt}\,q\,p=\mathrm{true}$ 可达（`Acc`）；
- (N2) $\mathrm{ix}\,p=\mathrm{true}$、$\mathrm{kd}\,p=1$ 推出 $\mathrm{lt}\,(\mathrm{pd}\,p)\,p=\mathrm{true}$；
- (N3) $\mathrm{ix}\,1=\mathrm{true}$，$\mathrm{kd}\,1=1$，$\mathrm{pd}\,1=0$。

不要求 $\prec$ 是线序，也不要求极限记号之下没有最大元。推广稿另有一条可选的相容条件 (N4)，见第 2.3 节。

**约定。** 下文说层号，或者说合法记号、后继记号、极限记号，都指自然数。

**语言。** 单类一阶逻辑带等词。二元关系 $\in$ 与 $\mathrm{Lv}(x,k)$（“$x$ 在层 $k$”）；$0,S,+,\cdot$；二元函数 $\iota(l,x)$（“$x$ 在极限层 $l$ 中的标签”）；一族函数符号 $\hat f$（$\mathcal F$ 是一族 L0 闭项 $f:\mathbb N\to\cdots\to\mathbb N$，至少含 $\mathrm{ix},\mathrm{lt},\mathrm{kd},\mathrm{pd}$，布尔值写成 $0,1$）。缩写：$1:\equiv S0$，$2:\equiv SS0$，$\mathrm{Nat}(x):\equiv\mathrm{Lv}(x,0)$，$\forall^{\mathrm n},\exists^{\mathrm n}$ 是限制到自然数的量词，$\mathrm{Ix}(k):\equiv\widehat{\mathrm{ix}}(k)=1$，$q\prec p:\equiv\widehat{\mathrm{lt}}(q,p)=1$，$\mathrm{Suc}(k):\equiv\mathrm{Ix}(k)\wedge\widehat{\mathrm{kd}}(k)=1$，$\mathrm{Lim}(k):\equiv\mathrm{Ix}(k)\wedge\widehat{\mathrm{kd}}(k)=2$，$k^-:\equiv\widehat{\mathrm{pd}}(k)$。

**公理**（全称闭包），与推广稿第 1.3 节逐条相同：
- (T0) $\mathrm{Lv}(x,k)\to\mathrm{Nat}(k)\wedge\mathrm{Ix}(k)$。
- (T1) (T1a) $\exists^{\mathrm n}k\,\mathrm{Lv}(x,k)$；(T1b) $\mathrm{Lv}(x,k)\wedge\mathrm{Lv}(x,k')\to k=k'$。所以每个对象恰在一层。这一层记作 $\mathrm{ly}(x)$；层 $p$ 的对象的类记作 $L_p$。
- (T2) $0,S,+,\cdot,\hat f$ 在自然数上取自然数值；$0\ne Sn$，$S$ 单射，$+,\cdot$ 的递归式。都只对自然数断言，逐条写法见解释说明第 1.3 节的 (T2a)–(T2c)。
- (Ar) $\mathrm{Ar}$ 的全部句子：只用 $0,S,+,\cdot,\hat f,=$、量词都是 $\forall^{\mathrm n},\exists^{\mathrm n}$，译式在 L0 中可证。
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

函数符号在自然数之外取什么值，公理没有规定。所以 (T4a)(T4c) 中的 $\mathrm{Nat}(l)$ 与 (T5) 中的 $\forall^{\mathrm n}l$ 不能省：省去以后是另一个理论，推论 6.3 就接不上推广稿的定理 A。

**规范句子 $\Phi$** 取解释说明第 9.1 节的写法，层 1 指记号 1。它的形状在第 6.2 节用到时写出。

### 1.2 良序公理

$T_{\mathfrak N}(\sqsubset)$：语言加二元谓词 $\sqsubset$，(T5)(T7)(T8) 的公式都可以含 $\sqsubset$。

**$\mathrm{AC}^+$（每层良序）：**
- (C1) $x\sqsubset y$ 推出 $x,y$ 在同一层。
- (C2) 对一切层号 $k$（变元），$\sqsubset$ 在 $L_k$ 上是严格线序。
- (C3) 模式：对每个公式 $\varphi(x)$（可以含 $\sqsubset$ 与参数）与一切层号 $k$，若 $L_k$ 中有对象满足 $\varphi$，则其中有 $\sqsubset$-最小的一个。

若层 $k$ 有后继记号 $k'$（$\mathrm{Suc}(k')$，$k'^-=k$），由 (T5)，(C3) 在层 $k$ 等价于一条公理：$L_{k'}$ 的每个非空对象有 $\sqsubset$-最小元。没有后继记号的层（$\mathfrak N$ 的最高层）只能写成模式。

**$\mathrm{AC}^{\mathrm{gl}}$（全局良序，与标签相容）：**
- (G1) $\sqsubset$ 是全体对象上的严格线序。
- (G2) 模式：对每个公式 $\varphi(x)$，若有对象满足 $\varphi$，则有 $\sqsubset$-最小的一个。
- (G3) $l$ 是极限记号，$x,x'$ 都在 $\prec l$ 的层时，$\iota(l,x)\sqsubset\iota(l,x')\leftrightarrow x\sqsubset x'$。
- (G4) 自然数排在其他对象之前，在自然数上 $\sqsubset$ 就是 $<$。

**本文的选取：对 $\mathrm{AC}^{\mathrm{gl}}$ 证明定理 1。** 理由：它是这里列出的写法中最强的，对它消去成功，就对一切更弱的写法成功。它也正是把 Lean 的 `Classical.choice` 逐字写进来所需要的：一个谓词给出全部类型上的选择函数 $X\mapsto X$ 的 $\sqsubset$-最小元，层号可以是变元，选择函数可以出现在概括与归纳里。

### 1.3 标准模型里用到什么

取 $N_0=\mathbb N$，后继记号 $p$ 处 $N_p$ 是 $N_{p^-}$ 的幂集，极限记号 $l$ 处 $N_l$ 是一切 $N_k$（$k\prec l$）的带标签不交并。$\prec$ 真的良基时在 ZF 中可以造出。$\prec$ 是序型 $\alpha$ 的线序、$\alpha$ 是极限序数，并且第 2.3 节的 (N4) 成立时，这就是 $V_{\omega+\alpha}$ 的带类型版本。
- (T0)–(T8) 成立，不用选择。(T5) 因为幂集是全的，(T7)(T8) 因为 $\mathbb N$ 与 $\prec$ 真的良基。公式里加进任何谓词 $\sqsubset$ 都不影响这三条。
- 有 $\sqsubset$ 使每个 $N_p$ 真的被良序（于是 $\mathrm{AC}^+$ 成立），当且仅当集合 $\bigcup_pN_p$ 可以良序。必要性：先比层号（作为自然数），再比 $\sqsubset$。充分性：限制到各层。若每个 $p$ 都有后继记号 $p'$（$p'^-=p$），模型满足 $\mathrm{AC}^+$ 就推出每个 $N_p$ 真的被良序，因为 $N_p$ 的每个子集都是 $N_{p'}$ 的元素；有最高层时，(C3) 在最高层只说到可定义的子集。
- 这时 $\mathrm{AC}^{\mathrm{gl}}$ 也有解：每个对象 $x$ 唯一地写成 $\iota(l_0,\iota(l_1,\dots\iota(l_{m-1},b)))$，$b$ 不在极限层。先比较长度 $m$，再按一个把自然数以通常次序排在最前的良序比较 $b$，再逐项比较数列 $(l_0,\dots,l_{m-1})$。加标签 $l$ 使两边的 $m$ 都加 $1$，两边的数列都在最前面添上 $l$，所以 (G3) 成立；自然数的 $m=0$，所以 (G4) 成立。
- 所以用到的只是“集合 $\bigcup_pN_p$ 可以良序”这一条，ZFC 中成立。只假设“每个 $N_p$ 各自可以良序”，在 $\mathfrak N$ 没有最高层时，这个推导还要用一次可数选择。

本文的定理不用标准模型。

### 1.4 其他选取的差别

- **$\sqsubset$ 不进 (T5)(T7)(T8)。** 理论变弱：层数够多时，推不出“有对象 $R$ 编码层 1 的良序”，也推不出层 1 的非空子集有选择函数的集合。例子：在实数集不能良序的 ZF 模型 $V$ 中取标准模型，用力迫把它变成可数的，取一个外部的良序作 $\sqsubset$；不含 $\sqsubset$ 的 (T5) 仍成立，而 $V$ 中没有这样的 $R$〔推导，概要〕。它是上面理论的子理论，定理照样适用。
- **每层有一个良序对象，没有统一的谓词**（$\forall k\,\exists R$）。更弱：由 (T5) 从 $\mathrm{AC}^+$ 推出（层 $k$ 之上还有三层时）。反过来没有明显的推导，因为要同时选出各层的 $R$〔未核〕。
- **极限层不要求良序。** 对统一的谓词没有差别：$\prec$ 是线序时，$L_l$ 上可以先比较原像的层号，再用 $\sqsubset$ 比较原像（原像仍在极限层时继续拆标签，见命题 1.1 的证明）。对“每层一个良序对象”的写法则有差别：$L_l$ 的一个良序同时给出一切较低层的良序。
- **极限层的良序要不要与较低层相容。** 作为前提，不要求相容时理论更弱，所以消去只会更容易，不会更难。下面的命题说明，对标准的记号系统两种写法证明同样的算术句子。

**命题 1.1.**
1. $T_{\mathfrak N}(\sqsubset)+\mathrm{AC}^{\mathrm{gl}}$ 证明：$x\sqsubset_{\mathrm{loc}}y:\Leftrightarrow x\sqsubset y\wedge\mathrm{ly}(x)=\mathrm{ly}(y)$ 满足 $\mathrm{AC}^+$。
2. 设 $T_{\mathfrak N}$ 证明：$\prec$ 在合法记号上是线序，$0$ 最小，每个极限记号之上紧接着至少四个后继记号。则 $T_{\mathfrak N}(\sqsubset)+\mathrm{AC}^+$ 中有公式 $x\sqsubset^{\mathrm g}y$ 满足 $\mathrm{AC}^{\mathrm{gl}}$。所以两种写法证明同样的不含 $\sqsubset$ 的句子。

证明。1 显然。2：**拆标签。** 对象 $x$ 的拆标签序列是 $x_0:=x$；$\mathrm{ly}(x_i)$ 是极限 $l$ 时 $x_i=\iota(l,x_{i+1})$；$\mathrm{ly}(x_m)$ 不是极限时停止。对 $\mathrm{ly}(x)$ 用 (T8)：每个 $x$ 恰有一个这样的有限序列。$\mathrm{ly}(x)=l$ 是极限时，$x_1,\dots,x_m$ 都在 $\prec l$ 的层，用 $\{\langle\iota(l,i),\iota(l,x_i)\rangle\}$ 表示，是层 $l$ 之上第三层的对象。

定义 $x\sqsubset^{\mathrm g}y$：找最小的 $i$ 使 $\mathrm{ly}(x_i)\ne\mathrm{ly}(y_i)$，若存在，要求 $\mathrm{ly}(x_i)\prec\mathrm{ly}(y_i)$；若不存在，两个序列等长（是否停止只看层号），要求 $x_m\sqsubset^*y_m$。这里 $\sqsubset^*$ 在层 0 上是 $<$，在其他层是 $\sqsubset$。
- (G1)：这是字典序。没有差别时 $x_m=y_m$，逐步加回标签得 $x=y$。
- (G3)：$\iota(l,x)$ 的序列是 $(\iota(l,x),x_0,x_1,\dots)$，两边的第 0 项同在层 $l$。(G4)：$0$ 是最小的记号。
- (G2)：先证，对极限 $l$，$L_l$ 的每个非空子集 $Z$（下一层的对象）有 $\sqsubset^{\mathrm g}$-最小元。对 $l$ 用 (T8)。取最小的 $q$ 使 $Z_q:=\{x\in L_q:\iota(l,x)\in Z\}$ 非空。$q=0$ 时由 (T7)，$q$ 是极限时由归纳假设，其余情形由 (C3)，$Z_q$ 有最小元 $x$（类别既不是 1 也不是 2 的非零记号也属于其余情形，它们的层可以有对象）；$\iota(l,x)$ 是 $Z$ 的最小元。对任意非空的可定义类，先取最小的层号，再用刚证的结论、(C3) 或 (T7)。∎

---

## 2. 加长的记号系统

### 2.1 定义

$\Lambda_j:=2+j$（$0\le j\le4$），$\Lambda:=\Lambda_0=2$。原来的记号 $p$ 改名为 $e(p)$：
$$e(0)=0,\quad e(1)=1,\quad e(p)=p+5\ (p\ge2);\qquad d(0)=0,\ d(1)=1,\ d(r)=r-5\ (r\ge7),\ d(2)=\dots=d(6)=0.$$
自然数 $2,\dots,6$ 称为**新**，其余称为**旧**；旧的数恰是 $e(p)$，$d(e(p))=p$。0 与 1 不动，因为 (N0)(N3) 与 $\Phi$ 用到它们。

| | $r$ 旧 | $r=\Lambda_j$ |
| --- | --- | --- |
| $\mathrm{ix}'(r)$ | $\mathrm{ix}(d(r))$ | true |
| $\mathrm{kd}'(r)$ | $\mathrm{kd}(d(r))$ | $2$（$j=0$），$1$（$j\ge1$） |
| $\mathrm{pd}'(r)$ | $e(\mathrm{pd}(d(r)))$ | $0$（$j=0$），$\Lambda_{j-1}$（$j\ge1$） |
| $\mathrm{lt}'(q,r)$，$q$ 旧 | $\mathrm{lt}(d(q),d(r))$ | true |
| $\mathrm{lt}'(q,r)$，$q=\Lambda_i$ | false | true 当且仅当 $i<j$ |

**引理 2.1.** L0 证明 $\mathfrak N$ 的 (N0)–(N3) 时，也证明 $\mathfrak N'$ 的 (N0)–(N3)。

证明。(N0)(N3) 由 $e(0)=0$、$e(1)=1$ 直接计算。(N2)：$r=e(p)$ 时就是 $\mathfrak N$ 的 (N2)；$r=\Lambda_{j}$（$j\ge1$）时 $\Lambda_{j-1}\prec'\Lambda_j$。(N1)：先证 $e(p)$ 可达，对 $p$ 的可达性归纳：设 $r\prec'e(p)$，则 $r$ 是旧的（新的数不在旧的数之前），$r=e(q)$，$\mathrm{lt}(q,p)=\mathrm{true}$，由归纳假设 $e(q)$ 可达。然后依次证 $\Lambda_0,\dots,\Lambda_4$ 可达，每一步前面的数都已证可达。每个数或是旧的或是新的，这是对自然数的有限分情形。∎

所以 $\mathfrak N$ 可证可达时 $\mathfrak N'$ 仍可证可达。

### 2.2 算术部分

$\mathcal F':=\mathcal F\cup\{\mathrm{ix}',\mathrm{lt}',\mathrm{kd}',\mathrm{pd}',e,d\}$。$\mathrm{Ar}':=\mathrm{Ar}$ 加上下列句子，它们的译式在 L0 中由有限分情形可证（$\mathcal F$ 取全部原始递归函数、$\mathrm{Ar}$ 取它们的递归方程时，这些句子本来就可推出）：
- (E1) $e$ 单射，$e(0)=0$，$e(1)=1$。
- (E2) $\mathrm{ix}'(e(p))=\mathrm{ix}(p)$，$\mathrm{kd}'(e(p))=\mathrm{kd}(p)$，$\mathrm{pd}'(e(p))=e(\mathrm{pd}(p))$，$\mathrm{lt}'(e(q),e(p))=\mathrm{lt}(q,p)$。
- (E3) 上表中 $\Lambda_0,\dots,\Lambda_4$ 处的取值。
- (E4) $\mathrm{lt}'(r,\Lambda_0)=1\leftrightarrow\exists^{\mathrm n}p\,r=e(p)$；$\mathrm{lt}'(r,e(p))=1\to\exists^{\mathrm n}q\,r=e(q)$。
- (E5) $\mathrm{kd}(0)=0$，$\mathrm{ix}(0)=1$，以及 (N3) 的句子。

下文 $T':=T_{\mathfrak N'}$。

### 2.3 $\mathfrak N$ 有最高层时，以及与按长度的说法对照

**$\Lambda$ 之下可以有最大的记号。** 若 $\mathfrak N$ 有最高层 $t$，$\Lambda$ 就紧接在 $t$ 之后，类别仍是 2。(N0)–(N3) 与 (T4) 不禁止这样做：$L_\Lambda$ 只是全部较低层的不交并。若希望极限记号之下总没有最大元，先把 $\mathfrak N$ 加长到 $\mathfrak N+\omega$ 再加 $\Lambda$；证明只用到“$\Lambda$ 是极限，$\mathfrak N$ 的记号都在它之前，它之后还有四个后继”。$\mathfrak N$ 有最高层并满足第 8.0 节的条件时，还可以用第 9.1 节的编码，只加六个后继层，不加极限层。

**什么时候可以写 $T_{\alpha+5}$。** 推广稿第 1.1 节有一条可选的相容条件：
- (N4) 对每个合法的 $p$：$\mathrm{kd}\,p=1$ 当且仅当 $p$ 有紧邻前元，这时 $\mathrm{pd}\,p$ 就是它的紧邻前元；$\mathrm{kd}\,p=2$ 当且仅当 $p$ 既不是最小元，也没有紧邻前元。这里 $p$ 的紧邻前元指合法的 $q\prec p$，并且没有合法的 $r$ 使 $q\prec r\prec p$。

那里只对“$\prec$ 是线序，(N4) 成立，序型是 $\alpha$”的系统写 $T_\alpha$，本文照用。定理 1 与推论 6.3 都不需要 (N4)。

$\prec$ 是线序时，$\mathfrak N'$ 满足 (N4)，当且仅当 $\mathfrak N$ 满足 (N4) 并且没有最大的合法记号〔推导；样本上〔精确〕，`check_ext.py`〕。理由：
- 新记号都在旧记号之后，旧记号之间的次序、类别与前驱不变，所以 (N4) 在 $e(p)$ 处与在 $p$ 处是同一句话；
- $j\ge1$ 时，$\Lambda_j$ 的紧邻前元就是 $\Lambda_{j-1}=\mathrm{pd}'(\Lambda_j)$，类别是 1；
- $\Lambda$ 不是最小元，类别是 2；它有紧邻前元，当且仅当 $\mathfrak N$ 有最大的合法记号。

所以对极限序数 $\alpha$，定理 1 把 $T_\alpha$ 加选择化到 $T_{\alpha+5}$。$\alpha$ 是后继序数时，右边是 $T_{\mathfrak N'}$，$\mathfrak N'$ 的序型是 $\alpha+5$，但它不是 $T_{\alpha+5}$。这时若 $\mathrm{Ar}$ 推出第 8.0 节的条件，可以用第 9.1 节的注，只加六个后继记号；(N4) 保持，右边就是 $T_{\alpha+6}$。

---

## 3. 一层装下全部对象时的工具

### 3.1 工作假设 (K)

第 3–5 节在 $T'=T_{\mathfrak N'}$ 内部工作，不用选择，不用 $\sqsubset$。只用下面几条，这样同一个证明以后还能用在别的编码上（第 9 节）。

**(K)** 有公式 $\mathrm{Old}(r)$、数字 $\kappa_0,\dots,\kappa_4$ 与可定义函数 $x\mapsto\hat x$，使 $T'$ 证明：
- (K1) $\mathrm{Old}(r)$ 推出 $r$ 是自然数；$\mathrm{Old}(0)$。
- (K2) 设 $\mathrm{Old}(r)$。$\mathrm{Suc}(r)$ 时 $\mathrm{Old}(r^-)$；$\mathrm{Lim}(r)$、$q$ 合法、$q\prec r$ 时 $\mathrm{Old}(q)$。
- (K3) $\mathrm{Suc}(\kappa_{j+1})$，$\kappa_{j+1}^-=\kappa_j$（$0\le j\le3$）。
- (K4) 令 $\mathrm{Obj}:=\{x:\mathrm{Old}(\mathrm{ly}(x))\}$。$x\mapsto\hat x$ 是 $\mathrm{Obj}$ 到 $L_{\kappa_0}$ 的单射。

$\mathrm{Obj}$ 的元素叫**对象**。由 (T3)(K2)，对象的元素是对象；由 (T0)(T4b)(K2)，$\mathrm{Lim}(l)$、$\mathrm{Old}(l)$ 时 $L_l$ 的每个对象是 $\iota(l,x)$，$x$ 是对象。自然数是对象。

**定理 1 的情形：** $\mathrm{Old}(r):\Leftrightarrow\exists^{\mathrm n}p\,r=e(p)$，$\kappa_j:=\Lambda_j$，$\hat x:=\iota(\Lambda,x)$。(K1)(K2) 由 (E1)(E2)(E4)，(K3) 由 (E3)，(K4) 由 (T4a)(T4c) 与 (E4)。

另固定一个有限的关系表 $\mathcal R=(\rho_1,\dots,\rho_g)$，$\rho_i$ 是 $T'$ 的公式，表示对象之间的 $a_i$ 元关系。第 5 节再说取哪些。

### 3.2 编码

- 对象的可定义类 $K$ 用 $\{\hat x:x\in K\}\in L_{\kappa_1}$ 表示。由 (T5)，**每个可定义的类 $K\subseteq\mathrm{Obj}$ 都是一个集合。**
- $u,v\in L_{\kappa_0}$ 时 $\langle u,v\rangle:=\{\{u\},\{u,v\}\}\in L_{\kappa_2}$，由 (T6) 对 $u,v$ 单射。对象之间的可定义二元关系 $R$ 用 $\{\langle\hat x,\hat y\rangle:x\,R\,y\}\in L_{\kappa_3}$ 表示。
- 对象的**有限序列** $s=(s_0,\dots,s_{m-1})$（$m$ 是任意自然数，变元）用 $\{\langle\hat i,\hat s_i\rangle:i<m\}\in L_{\kappa_3}$ 表示，$\lvert s\rvert:=m$。这里 $i$ 是自然数，也是对象。
- 有限序列的可定义类用它们的集合表示，在 $L_{\kappa_4}$。

下文直接说集合、关系、序列，不再写代码。用到的最高层是 $\kappa_4$；对这些对象的量词是对固定层的量词。

### 3.3 良序

**良序** $R$ 是对象之间的二元关系，$O=\operatorname{fld}R:=\{x:x\,R\,x\}$，$R\subseteq O\times O$ 是自反线序，$O$ 的每个非空子集有最小元。$x<_Ry$ 指 $x\,R\,y$ 且 $x\ne y$。因为 $O$ 的可定义子类都是集合，$O$ 的每个非空可定义子类有最小元，所以沿 $R$ 可以对任意公式归纳。$R{\restriction}a$ 指 $R$ 在 $\{x\in O:x<_Ra\}$ 上的限制，也是良序。

**引理 3.1（字典序）.** 设 $R$ 是良序，$O=\operatorname{fld}R$，$m\in\mathbb N$，$Z$ 是长为 $m$、各项在 $O$ 中的序列的非空可定义类。则 $Z$ 有唯一的字典序最小元（先比第 0 项，用 $<_R$）。

证明。对 $i\le m$ 用 (T7)：有长为 $i$ 的序列 $t$，它是 $Z$ 中某个序列的前段，且没有 $z\in Z$ 使 $z{\restriction}i$ 字典序小于 $t$。$i=0$ 取空序列。从 $i$ 到 $i+1$：令 $b$ 为 $\{z(i):z\in Z,\ z{\restriction}i=t\}$ 的 $<_R$-最小元，取 $t\frown(b)$；若 $z\in Z$ 的长 $i+1$ 前段比它小，则或者 $z{\restriction}i$ 小于 $t$，或者 $z{\restriction}i=t$ 而 $z(i)<_Rb$，都不可能。$i=m$ 时 $t\in Z$。唯一性：等长序列上字典序是线序。∎

### 3.4 满足关系

给定良序 $R$，$O=\operatorname{fld}R$，令结构
$$\mathfrak S_R:=(O;\ =,\ <_R,\ \rho_1{\restriction}O,\dots,\rho_g{\restriction}O).$$

**公式的编码。** 令 $\mathsf J(a,b):=(a+b)\cdot(a+b)+a$。它在自然数对上是单射：$s=a+b$ 满足 $s^2\le\mathsf J(a,b)<(s+1)^2$。并且 $a,b\le\mathsf J(a,b)$，$a\ge1$ 时 $b<\mathsf J(a,b)$。初始符号取 $\neg,\wedge,\exists$ 与上面的关系，变元 $v_0,v_1,\dots$。原子公式编为 $\mathsf J(0,\cdot)$，里面依次是关系的编号与各变元的编号；$\neg e$ 编为 $\mathsf J(1,e)$，$e\wedge e'$ 编为 $\mathsf J(2,\mathsf J(e,e'))$，$\exists v_ie$ 编为 $\mathsf J(3,\mathsf J(i,e))$。所以直接子公式的编码严格小于公式的编码，出现的变元编号不超过公式的编码。不是这些形状的数当作恒假的公式。

**赋值**是 $O$ 中元素的有限序列。$\mathfrak S_R\models e[s]$ 对 $\lvert s\rvert>e$ 的赋值 $s$ 定义。

**引理 3.2.** 恰有一个由序列 $(e)\frown s$（$\lvert s\rvert>e$，$s$ 在 $O$ 中）组成的集合 $\mathrm{Sat}_R$ 满足塔斯基条件：原子公式按 $\mathfrak S_R$ 的关系取值；$\neg,\wedge$ 按真值表；$(\exists v_ie)\frown s\in\mathrm{Sat}_R$ 当且仅当有 $b\in O$ 使 $(e)\frown s[i\mapsto b]\in\mathrm{Sat}_R$；其余的数恒假。

证明。对 $n$ 用 (T7)：恰有一个由 $e<n$ 的上述序列组成的集合 $Z_n$，对一切 $e<n$ 满足这些条件。从 $n$ 到 $n+1$ 由 (T5) 按条件写出，因为条件只涉及更小的编码。取全部 $Z_n$ 的并。∎

**引理 3.3.** 对元层面的每个公式 $\varphi(v_0,\dots,v_k)$（用 $=,<,\rho_1,\dots,\rho_g$ 写成），$T'$ 证明：对足够长的赋值 $s$，$\mathfrak S_R\models\ulcorner\varphi\urcorner[s]\leftrightarrow\varphi^{O}(s_0,\dots,s_k)$，右边是把量词限制到 $O$、$<$ 读作 $<_R$ 的公式。证明：对 $\varphi$ 在元层面归纳。∎

〔推导〕：第 3 节全部引理。

---

## 4. 逐个加进新对象

### 4.1 下一个对象 $\gamma(R)$

**定义算子。** 设 $\mathbb N\subseteq O=\operatorname{fld}R$，$\mathrm{Old}(q)$，$\mathrm{Suc}(q)$，$e\in\mathbb N$，$\bar a$ 是 $O$ 中长为 $m$ 的序列。令
$$\operatorname{def}_R(q,e,\bar a):=\text{层 }q\text{ 中恰以 }\{x\in O:x\in L_{q^-},\ \mathfrak S_R\models e[x,\bar a]\}\text{ 为元素的那个对象}.$$
$[x,\bar a]$ 指赋值 $(x)\frown\bar a$，长度不超过 $e$ 时在后面补 $0$。它存在由 (T5)，唯一由 (T6)。它在层 $q$，所以是对象。

**$\gamma(R)$** 对良序 $R$ 按下列顺序定义，$O=\operatorname{fld}R$：
- ($\gamma$0) 若 $\mathbb N\not\subseteq O$：$\gamma(R)$ 是不在 $O$ 中的最小自然数。
- ($\gamma$1) 否则，若有 $l$ 与 $x\in O$，$\mathrm{Old}(l)$、$\mathrm{Lim}(l)$、$\mathrm{ly}(x)\prec l$、$\iota(l,x)\notin O$：取最小的自然数 $l$，再取 $<_R$-最小的 $x$，$\gamma(R):=\iota(l,x)$。
- ($\gamma$2) 否则，若有 $(q,e,m,\bar a)$，$\mathrm{Old}(q)$、$\mathrm{Suc}(q)$、$\bar a\in O^m$、$\operatorname{def}_R(q,e,\bar a)\notin O$：依次取最小的 $q$、$e$、$m$（作为自然数），再取字典序最小的 $\bar a$（引理 3.1），$\gamma(R):=\operatorname{def}_R(q,e,\bar a)$。
- 否则 $\gamma(R)$ 没有定义，称 $R$ **封闭**。

$\gamma$ 是可定义的部分函数。有定义时 $\gamma(R)$ 是对象且 $\gamma(R)\notin\operatorname{fld}R$。整个定义没有用选择：每一步都取某个已知良序下的最小者。

三条规则各管一件事。($\gamma$0) 排在最前，给出 (G4)。($\gamma$1) 取最小的 $x$，给出 (G3)。($\gamma$2) 取最小只是为了使 $\gamma$ 可定义：换成别的可定义取法，第 4、5 节的结论不变（这一点由独立复核指出，见第 13.5 节）。

### 4.2 好序

**定义。** 良序 $R$ 是**好的**，指对每个 $a\in\operatorname{fld}R$，$\gamma(R{\restriction}a)$ 有定义且等于 $a$。

**引理 4.1（可比较）.** 两个好序 $R,R'$ 中，一个是另一个在前段上的限制。

证明。令 $I:=\{a\in\operatorname{fld}R\cap\operatorname{fld}R':R{\restriction}a=R'{\restriction}a\}$。
- $I$ 是两边的前段，$R,R'$ 在 $I$ 上相同：设 $a\in I$、$b<_Ra$。则 $b\in\operatorname{fld}(R{\restriction}a)=\operatorname{fld}(R'{\restriction}a)$，所以 $b<_{R'}a$，并且 $R{\restriction}b=(R{\restriction}a){\restriction}b=(R'{\restriction}a){\restriction}b=R'{\restriction}b$，即 $b\in I$。对称地对 $R'$。对 $a,b\in I$，$b<_Ra\Leftrightarrow b\in\operatorname{fld}(R{\restriction}a)\Leftrightarrow b<_{R'}a$。
- 设 $I\ne\operatorname{fld}R$ 且 $I\ne\operatorname{fld}R'$。令 $a,a'$ 分别是 $\operatorname{fld}R\setminus I$ 与 $\operatorname{fld}R'\setminus I$ 的最小元。$I$ 是前段，所以 $R{\restriction}a=R{\restriction}I=R'{\restriction}I=R'{\restriction}a'$。于是 $a=\gamma(R{\restriction}a)=\gamma(R'{\restriction}a')=a'$，$a\in I$，矛盾。

所以 $I$ 等于其中一个的论域。∎

**引理 4.2.** 令 $R^\infty$ 是全部好序的并：$x\,R^\infty\,y$ 当且仅当有好序 $R$ 使 $x\,R\,y$。则 $R^\infty$ 是好序，每个好序是它在某个前段上的限制。

证明。$R^\infty$ 由 (T5) 是一个对象，因为好序都是同一层 $L_{\kappa_3}$ 的对象。由引理 4.1 它是自反线序，每个好序是它的前段。良序：设 $Z\subseteq\operatorname{fld}R^\infty$ 非空，取 $z\in Z$ 与含 $z$ 的好序 $R$；$Z\cap\operatorname{fld}R$ 有 $R$-最小元，$\operatorname{fld}R$ 是前段，所以它是 $Z$ 的最小元。好：$a\in\operatorname{fld}R$ 时 $R^\infty{\restriction}a=R{\restriction}a$，所以 $\gamma(R^\infty{\restriction}a)=a$。∎

**引理 4.3（停下来）.** $R^\infty$ 封闭。

证明。否则 $a:=\gamma(R^\infty)\notin\operatorname{fld}R^\infty$。把 $a$ 接在 $R^\infty$ 的最后得到良序 $R$。对 $b\in\operatorname{fld}R^\infty$，$R{\restriction}b=R^\infty{\restriction}b$；$R{\restriction}a=R^\infty$。所以 $R$ 是好序，$a\in\operatorname{fld}R^\infty$，矛盾。∎

这就是策梅洛 1904 年良序定理的论证〔只凭记忆：来源；论证已在上面写全〕，差别只在 $\gamma$ 是可定义的，不需要选择。另有一种不用引理 4.1 的证法，见第 4.4 节。

### 4.3 内模型的论域

令 $\mathbf M:=\operatorname{fld}R^\infty$，$<:=<_{R^\infty}$，$\mathfrak S:=\mathfrak S_{R^\infty}$。$x\in\mathbf M$、$x<y$ 是 $T'$ 的无参数公式。

**引理 4.4.**
1. $\mathbb N\subseteq\mathbf M$；自然数排在 $\mathbf M$ 的其他对象之前，在自然数上 $<$ 就是通常的次序。
2. $x\in\mathbf M$、$\mathrm{Old}(l)$、$\mathrm{Lim}(l)$、$\mathrm{ly}(x)\prec l$ 推出 $\iota(l,x)\in\mathbf M$。
3. $\mathrm{Old}(q)$、$\mathrm{Suc}(q)$ 时，对一切 $e$ 与 $\mathbf M$ 中的有限序列 $\bar a$，$\operatorname{def}_{R^\infty}(q,e,\bar a)\in\mathbf M$。
4. （传递）$X\in\mathbf M$、$x\in X$ 推出 $x\in\mathbf M$ 且 $x<X$。
5. $\mathrm{Lim}(l)$、$\mathrm{ly}(x)\prec l$、$\iota(l,x)\in\mathbf M$ 推出 $x\in\mathbf M$ 且 $x<\iota(l,x)$。
6. $x,x'\in\mathbf M$ 都在 $\prec l$ 的层，$\mathrm{Old}(l)$，$\mathrm{Lim}(l)$，则 $\iota(l,x)<\iota(l,x')\Leftrightarrow x<x'$。

证明。
- 1 的第一句、2、3：$\gamma(R^\infty)$ 没有定义，依次由 ($\gamma$0)、($\gamma$1)、($\gamma$2)。
- 1 的第二句：设 $a\in\mathbf M$ 不是自然数。$a=\gamma(R^\infty{\restriction}a)$ 不来自 ($\gamma$0)，所以 $\mathbb N\subseteq\{b:b<a\}$。对自然数 $n$，$\{b:b<n\}$ 因此只含自然数；$n=\gamma(R^\infty{\restriction}n)$ 来自 ($\gamma$0)，$n$ 是不在其中的最小自然数，所以 $0,\dots,n-1$ 都在 $n$ 之前。由线序，$<$ 在自然数上是通常的次序。
- 4：$X$ 有元素，由 (T3) $X$ 在后继层。自然数在层 0，$\mathrm{kd}(0)=0$；$\iota(l,x)$ 在极限层。所以 $X=\gamma(R^\infty{\restriction}X)$ 来自 ($\gamma$2)，$X=\operatorname{def}_R(q,e,\bar a)$，$R=R^\infty{\restriction}X$，它的元素都在 $\operatorname{fld}R$ 中。
- 5：$y:=\iota(l,x)$ 在极限层，所以 $y=\gamma(R^\infty{\restriction}y)$ 来自 ($\gamma$1)，$y=\iota(l_1,x_1)$，$x_1<y$。由 (T1) $l_1=l$，由 (T4c) $x_1=x$。
- 6：只证 $x<x'$ 推出 $\iota(l,x)<\iota(l,x')$，反方向由线序与 (T4c)。$y':=\iota(l,x')$ 来自 ($\gamma$1)，$R:=R^\infty{\restriction}y'$，$O:=\operatorname{fld}R$ 含 $x'$（第 5 条），所以也含 $x$。若 $\iota(l,x)\notin O$，则 $x$ 是同一个 $l$ 处更小的候选，与 $x'$ 的取法矛盾。所以 $\iota(l,x)\in O$。∎

### 4.4 另一种证法：最小归纳族是链

这一节的证法是独立复核（第 13.5 节）给出的，不是本文原有的。它不比较两个好序，得到的仍是同一个 $R^\infty$，用到的层也相同。

**约定。** 良序 $R$ 是 $R'$ 的**前段**，指 $\operatorname{fld}R$ 是 $R'$ 的前段，并且 $R$ 是 $R'$ 的限制；$R\ne R'$ 时叫真前段。两两可以这样比较的一族良序叫**链**，链的并是良序，理由同引理 4.2。令 $s(R)$ 为在 $R$ 的末尾接上 $\gamma(R)$ 所得的良序；$\gamma(R)$ 没有定义时 $s(R):=R$。

一族良序是 $L_{\kappa_4}$ 的对象。它叫**归纳的**，指它含空序，对 $s$ 封闭，对其中的链取并封闭。全体良序组成归纳族。令 $\mathcal T$ 为全部归纳族的交，由 (T5) 它也是 $L_{\kappa_4}$ 的对象。它是最小的归纳族。

**第一步：$\mathcal T$ 是链。** $E\in\mathcal T$ 叫**极端的**，指 $X\in\mathcal T$ 是 $E$ 的真前段时，$s(X)$ 是 $E$ 的前段。
- *(i) $E$ 极端时，对每个 $X\in\mathcal T$，或者 $X$ 是 $E$ 的前段，或者 $s(E)$ 是 $X$ 的前段。* 只要看出这样的 $X$ 组成归纳族。空序在内。对 $s$ 封闭：$X$ 是 $E$ 的真前段时 $s(X)$ 是 $E$ 的前段；$X=E$ 时 $s(X)=s(E)$；$s(E)$ 是 $X$ 的前段时，也是 $s(X)$ 的前段。对链的并封闭：成员都是 $E$ 的前段时，并也是；否则有成员以 $s(E)$ 为前段，并也以它为前段。
- *(ii) 每个 $E\in\mathcal T$ 都极端。* 只要看出极端者组成归纳族。空序没有真前段。设 $E$ 极端，$X\in\mathcal T$ 是 $s(E)$ 的真前段：由 (i)，$X$ 是 $E$ 的前段，所以 $s(X)$ 是 $E$ 的前段，或者 $s(X)=s(E)$。设 $\mathcal C$ 是极端者的链，$E=\bigcup\mathcal C$，$X\in\mathcal T$ 是 $E$ 的真前段：有 $C\in\mathcal C$ 不是 $X$ 的前段，否则 $E$ 是 $X$ 的前段。对 $C$ 用 (i)：$s(C)$ 不是 $X$ 的前段，否则 $C$ 也是；所以 $X$ 是 $C$ 的前段，而且 $X\ne C$。$C$ 极端，所以 $s(X)$ 是 $C$ 的前段，也是 $E$ 的前段。
- 由 (i)(ii)，$\mathcal T$ 的任意两个成员中，一个是另一个的前段。

**第二步：停下来。** 令 $R^*:=\bigcup\mathcal T$。$\mathcal T$ 归纳，所以 $R^*\in\mathcal T$，$s(R^*)\in\mathcal T$，$s(R^*)$ 是 $R^*$ 的前段，于是 $s(R^*)=R^*$。$\gamma(R^*)$ 有定义时不在 $\operatorname{fld}R^*$ 中，那时 $s(R^*)\ne R^*$。所以 $\gamma(R^*)$ 没有定义，$R^*$ 封闭。

**第三步：$R^*=R^\infty$。** 好的良序组成归纳族：接上 $\gamma(R)$ 时，旧元素之前的部分不变，新元素之前的部分就是 $R$；取并时每个元素之前的部分不变。所以 $R^*$ 是好序，由引理 4.2 它是 $R^\infty$ 的前段。若 $R^*\ne R^\infty$，令 $a$ 为 $\operatorname{fld}R^\infty\setminus\operatorname{fld}R^*$ 的最小元，则 $a=\gamma(R^\infty{\restriction}a)=\gamma(R^*)$，与 $\gamma(R^*)$ 没有定义矛盾。∎

〔推导〕：第 4 节全部引理与第 4.4 节的证法。

---

## 5. 内模型满足带良序的长塔理论

### 5.1 一般形式

**命题 5.1.** 在 (K) 之下，$T'$ 证明：
1. $\mathbf M\subseteq\mathrm{Obj}$ 传递，含全部自然数，对 $\mathrm{Old}$ 极限层的加标签与去标签封闭。
2. **（概括）** 对每个用 $\in,\mathrm{Lv}$ 与 $\mathcal R$ 的关系、$<$ 写成的公式 $\varphi(x,\bar p)$，$\bar p\in\mathbf M$，$\mathrm{Old}(q)$，$\mathrm{Suc}(q)$：层 $q$ 中恰以 $\{x\in\mathbf M:x\in L_{q^-},\ \varphi^{\mathbf M}(x,\bar p)\}$ 为元素的对象属于 $\mathbf M$。这里 $\mathcal R$ 含 $\in$ 与 $\mathrm{Lv}$，$\varphi^{\mathbf M}$ 的量词跑遍整个 $\mathbf M$。
3. $<$ 是 $\mathbf M$ 上的严格线序，$\mathbf M$ 的每个非空可定义子类有 $<$-最小元；自然数排在最前并按通常次序；加标签保持 $<$。

证明。1 与 3 是引理 4.4 与引理 4.2。2：由引理 3.3，$\varphi^{\mathbf M}(x,\bar p)\Leftrightarrow\mathfrak S\models\ulcorner\varphi\urcorner[x,\bar p]$，所以这个对象就是 $\operatorname{def}_{R^\infty}(q,\ulcorner\varphi\urcorner,\bar p)$，由引理 4.4 第 3 条属于 $\mathbf M$。∎

第 2 条没有限制 $\varphi$ 的复杂度，量词跑遍整个 $\mathbf M$，包括层 $q$ 与更高的层。它不用反射，不用凝聚：$\mathbf M$ 是第一个“再也定义不出新对象”的阶段。

### 5.2 定理 1 的内模型

取 $\mathrm{Old},\kappa_j,\hat x$ 如第 3.1 节末。给定 $T_{\mathfrak N}(\sqsubset)+\mathrm{AC}^{\mathrm{gl}}$ 的一个推导，令 $\mathcal F_0\subseteq\mathcal F$ 是其中出现的有限多个函数符号（加上 $\mathrm{ix},\mathrm{lt},\mathrm{kd},\mathrm{pd}$）。

**解释 $\mathfrak M$：**
- 论域 $\mathbf M$；$=$ 与 $\in$ 是真的；$x\sqsubset^{\mathfrak M}y:\Leftrightarrow x<y$。
- $\mathrm{Lv}^{\mathfrak M}(x,p):\Leftrightarrow\mathrm{Nat}(p)\wedge\mathrm{Lv}(x,e(p))$。
- $0,S,+,\cdot,\hat f$（$f\in\mathcal F_0$）在自然数上取原值，参数不全是自然数时取 $0$。
- $\iota^{\mathfrak M}(l,x):=\iota(e(l),x)$，当 $\mathrm{Nat}(l)$、$\mathrm{Lim}(l)$（按 $\mathfrak N$）、$\mathrm{Lv}^{\mathfrak M}(x,k)$、$k\prec l$（按 $\mathfrak N$）；否则取 $0$。

值都在 $\mathbf M$ 中（引理 4.4 第 1、2 条）。$\mathcal R$ 取 $\in$、$\mathrm{Lv}^{\mathfrak M}$、$\mathrm{Lv}$，以及上述每个函数的图。$T_{\mathfrak N}(\sqsubset)$ 的公式 $\varphi$ 拆开嵌套的项以后，$\varphi^{\mathfrak M}$ 就是用 $\mathcal R$ 与 $<$ 写成的公式相对化到 $\mathbf M$。

> **命题 5.2.** $T_{\mathfrak N'}$ 证明 $T_{\mathfrak N}(\sqsubset)+\mathrm{AC}^{\mathrm{gl}}$ 的每条公理（函数符号限于 $\mathcal F_0$）在 $\mathfrak M$ 中成立。

证明。$x\in\mathbf M$ 时 $\mathrm{ly}(x)=e(p)$ 对唯一的 $p$ 成立（$\mathbf M\subseteq\mathrm{Obj}$，(E1)），这个 $p$ 就是 $x$ 在 $\mathfrak M$ 中的层号。由 $e(0)=0$，$\mathfrak M$ 的自然数恰是真的自然数。
- **(T0)(T1)**：由上一句与 (E2)（$\mathrm{ix}'(e(p))=\mathrm{ix}(p)$）。
- **(T2)(Ar)**：自然数与其上的函数不变，$\mathrm{Ar}\subseteq\mathrm{Ar}'$。
- **(T3)**：$x\in X$，$\mathrm{ly}(X)=e(p)$ 是后继记号，所以 $\mathrm{kd}(p)=1$，$\mathrm{ly}(x)=\mathrm{pd}'(e(p))=e(\mathrm{pd}(p))$。
- **(T4a)**：引理 4.4 第 2 条，$k\prec l$ 时 $e(k)\prec'e(l)$。**(T4b)**：$y\in\mathbf M$ 在层 $e(l)$，由 $T'$ 的 (T4b) $y=\iota(e(l),x)$，$\mathrm{ly}(x)\prec'e(l)$，由 (E4) $\mathrm{ly}(x)=e(k)$，$k\prec l$；由引理 4.4 第 5 条 $x\in\mathbf M$。**(T4c)**：$T'$ 的 (T4c)。
- **(T5)**：$\mathrm{Suc}(l)$ 按 $\mathfrak N$ 成立时 $q:=e(l)$ 满足 $\mathrm{Old}(q)$、$\mathrm{Suc}'(q)$、$q^-=e(l^-)$。用命题 5.1 第 2 条。$l$ 与其他参数都在 $\mathbf M$ 中，$\varphi$ 可以含 $\sqsubset$ 与自由层号变元。
- **(T6)**：$X,Y\in\mathbf M$ 同在一个后继层，在 $\mathbf M$ 中有相同的元素。由传递性它们的元素都在 $\mathbf M$ 中，所以 $X=Y$。
- **(T7)**：$\varphi^{\mathfrak M}$ 是 $T'$ 的公式，自然数相同，用 $T'$ 的 (T7)。
- **(T8)**：设 $\varphi^{\mathfrak M}$ 沿 $\prec$ 递进。令 $\varphi'(r):\equiv\forall^{\mathrm n}p\,(r=e(p)\to\varphi^{\mathfrak M}(p))$。它沿 $\prec'$ 递进：设 $\varphi'(r')$ 对一切 $r'\prec'r$ 成立，$r=e(p)$；对 $q\prec p$ 有 $e(q)\prec'e(p)$，所以 $\varphi^{\mathfrak M}(q)$；由递进性 $\varphi^{\mathfrak M}(p)$。由 $T'$ 的 (T8) $\varphi'$ 恒成立，所以 $\varphi^{\mathfrak M}$ 恒成立。
- **(G1)–(G4)**：命题 5.1 第 3 条。(G2) 的公式可以含 $\sqsubset$，因为它的 $\mathfrak M$-解释仍是 $T'$ 的公式。(G3) 中 $x,x'$ 的层号 $\prec l$。∎

$\mathfrak N$ 中类别不是 $1,2$ 的非零记号，它们的层在 $\mathbf M$ 中是空的；公理对这些层没有要求。

〔推导〕：第 5 节全部命题。

---

## 6. 内外相同，定理 1 的证明

### 6.1 算术句子

$\psi$ 是算术句子时，$\psi^{\mathfrak M}$ 与 $\psi$ 的量词都跑自然数，函数在自然数上取原值，所以 $T'\vdash\psi^{\mathfrak M}\leftrightarrow\psi$。

### 6.2 规范句子 $\Phi$

$\Phi$ 的形状（解释说明第 9.1 节）：$\Phi\equiv\forall^{\mathrm n}m(1\le m\to R(m))$，$R(m)$ 由数量词、$0,S,+,\cdot$ 与五个图 $\mathrm{Gr}(k,y)$ 组成。每个图写成“属于每个闭集”：
$$\mathrm{Gr}(k,y):\equiv\forall X\,\big(\mathrm{Lv}(X,1)\wedge\mathsf J(0,g_0)\in X\wedge\mathrm{Step}(X)\to\mathsf J(k,y)\in X\big),$$
$\mathrm{Step}(X)$ 由 (T2) 等价于 $\forall^{\mathrm n}u,v,y\,(\mathsf J(u,v)\in X\wedge\mathrm H(u,v,y)\to\mathsf J(Su,y)\in X)$。五个 $(g_0,\mathrm H)$ 是：幂 $(1,\ y=v\cdot a)$；阶乘 $(1,\ y=v\cdot Su)$；有限和 $(1,\ \exists^{\mathrm n}z(\mathrm{Gr}_{\mathrm{pw}}(e,Su,z)\wedge y=Su\cdot v+z))$；平方根取整 $(0,\ (Sv\cdot Sv\le Su\wedge y=Sv)\vee(\neg Sv\cdot Sv\le Su\wedge y=v))$；位长 $(0,\ \exists^{\mathrm n}z(\mathrm{Gr}_{\mathrm{pw}}(2,v,z)\wedge((z\le Su\wedge y=Sv)\vee(\neg z\le Su\wedge y=v))))$。

**引理 6.1.** 设 $\mathrm{Ar}$ 推出 (N3) 的句子：$\mathrm{Suc}(1)$，$1^-=0$。设 $\mathrm H$ 在自然数上是全函数关系（对一切 $u,v$ 恰有一个 $y$）。则 $T_{\mathfrak N}$ 证明：对每个自然数 $k$ 恰有一个自然数 $y$ 使 $\mathrm{Gr}(k,y)$。

证明。满足 $\mathrm{Lv}(X,1)$、$\mathsf J(0,g_0)\in X$、$\mathrm{Step}(X)$ 的 $X$ 叫闭集。由 (T5)（层 1，(N3)）取 $G:=\{\mathsf J(k,y):\mathrm{Gr}(k,y)\}$，它是最小的闭集。存在性对 $k$ 归纳。唯一性对 $k$ 归纳：$k=0$ 时若 $\mathsf J(0,y)\in G$、$y\ne g_0$，则 $G\setminus\{\mathsf J(0,y)\}$ 仍是闭集，因为 $\mathsf J(Su,y')\ne\mathsf J(0,y)$，矛盾。$Sk$ 处设 $v$ 是 $k$ 处唯一的值，$\mathrm H(k,v,y_0)$，$\mathsf J(Sk,y)\in G$，$y\ne y_0$。$X:=G\setminus\{\mathsf J(Sk,y)\}$ 含 $\mathsf J(0,g_0)$；若 $\mathsf J(u,v')\in X$、$\mathrm H(u,v',y')$ 而 $\mathsf J(Su,y')=\mathsf J(Sk,y)$，则 $u=k$，$y'=y$，$v'=v$，$y'=y_0$，矛盾。所以 $X$ 是更小的闭集，矛盾。∎

(N3) 的前提不能省，例子见第 8.0 节。这条引理用两次。在 $T'$ 中，前提由 (E1)(E2)(E5) 给出；在 $\mathfrak M$ 中（下一条引理），由 (E5) 给出。在第 8、9 节，前提就是 (B0)。

**引理 6.2.** 设 $\mathrm H$ 是全函数关系，且对自然数 $\mathrm H^{\mathfrak M}\Leftrightarrow\mathrm H$。则对自然数 $\mathrm{Gr}^{\mathfrak M}(k,y)\Leftrightarrow\mathrm{Gr}(k,y)$。

证明。$\mathrm{Gr}^{\mathfrak M}$ 的 $X$ 只跑遍 $\mathbf M\cap L_1$（$e(1)=1$），闭集的条件内外相同，所以 $\mathrm{Gr}(k,y)$ 推出 $\mathrm{Gr}^{\mathfrak M}(k,y)$。反过来设 $\mathrm{Gr}^{\mathfrak M}(k,y)$。由引理 6.1 有 $y'$ 使 $\mathrm{Gr}(k,y')$，于是 $\mathrm{Gr}^{\mathfrak M}(k,y')$。由命题 5.2，引理 6.1 在 $\mathfrak M$ 中也成立，所以 $y=y'$。∎

先用于幂、阶乘、平方根取整（$\mathrm H$ 只含数量词），再用于有限和与位长（$\mathrm H$ 中的 $\mathrm{Gr}_{\mathrm{pw}}$ 已知内外相同且是全函数图）。所以 $T'\vdash\Phi^{\mathfrak M}\leftrightarrow\Phi$。

### 6.3 定理 1 的证明

设 $d$ 是 $T_{\mathfrak N}(\sqsubset)+\mathrm{AC}^{\mathrm{gl}}\vdash\psi$ 的推导。把每一行 $\chi(\bar x)$ 换成 $\bar x\in\mathbf M\to\chi^{\mathfrak M}(\bar x)$。逻辑公理的相对化是逻辑定理，用到项的值在 $\mathbf M$ 中；分离规则与量词规则逐条保持，消去的公式若有多余的自由变元，代入 $0\in\mathbf M$；非逻辑公理用命题 5.2。最后一行给出 $T_{\mathfrak N'}\vdash\psi^{\mathfrak M}$。由第 6.1 或 6.2 节，$T_{\mathfrak N'}\vdash\psi$。$\mathfrak N'$ 满足 (N0)–(N3) 是引理 2.1。每一行的替换与每条公理的相对化证明都由模板生成，所以变换是原始递归的〔推导，概要〕。∎

**层数。** 用到 $T_{\mathfrak N'}$ 的层是 $e(p)$、$\Lambda$、$\Lambda+1,\dots,\Lambda+4$：集合在 $\Lambda+1$，有序对在 $\Lambda+2$，二元关系与有限序列在 $\Lambda+3$，满足关系在 $\Lambda+4$。没有追求最小：用同层配对还可以再压低，本文没有做。

**推论 6.3（接到零公理 Lean）.** 设推广稿第 11.1 节的定理 A 成立：对任意层记号系统 $\mathfrak N$，$T_{\mathfrak N}\vdash\Phi$ 推出 L0 中有类型为 `∀ m, Rψ m = true` 的闭项。则对任意层记号系统 $\mathfrak N$，$T_{\mathfrak N}(\sqsubset)+\mathrm{AC}^{\mathrm{gl}}\vdash\Phi$ 也推出 L0 中有这样的闭项。

证明。由定理 1，$T_{\mathfrak N'}\vdash\Phi$。对 $\mathfrak N'$ 用推广稿的定理 A，要核对的有四件：
- $\mathfrak N'$ 是层记号系统：引理 2.1。
- $\mathcal F'$ 的函数都是 L0 闭项，并且含 $\mathfrak N'$ 的四个函数；$\mathrm{Ar}'$ 每条的译式在 L0 中可证：第 2.2 节。
- 两份稿子的 $T_{\mathfrak N'}$ 是同一个理论：第 1.1 节的公理与推广稿第 1.3 节逐条相同。
- $\Phi$ 是同一句：记号 1 没有改名。∎

推广稿的定理 A 在这里是前提。本文没有复核它的证明。

〔推导〕：第 6 节，标〔概要〕处除外；推论 6.3 有上面写明的前提。

---

## 7. 与直接推广归档证明的写法比较

直接推广归档证明的写法是：$\mathfrak N'=\mathfrak N+\Lambda+c$；$U=L_\Lambda$ 装下全部对象；沿一个哈托格斯良序 $W$ 递归造带类型的可构造层级 $J_\beta$，内模型取 $J_W$；用斯科伦壳、带类型坍缩与凝聚证明概括；(T7)(T8) 因自然数与 $\prec$ 是真的而自动成立；最后逐行相对化。

**没有发现这条路线有走不通的步骤。** 但是只要 $U$ 装得下全部对象，就可以把“沿 $W$ 一直造到底，再用凝聚”换成“造到再也加不出新对象为止”。第 3–6 节就是这样写的。逐条对照：

| 问题 | 答复 |
| --- | --- |
| 沿 $W$ 的递归在 $T_{\mathfrak N'}$ 里能不能定义（没有替换） | 能。递归的值都在一个固定层，取全部“近似”的并，用那一层上的概括。本文不需要递归：引理 4.2 直接取全部好序的并。 |
| $c$ 要多大 | 按归档的编码是 21。本文是 4。 |
| 凝聚在带类型、含极限层标签时成不成立 | 成立。坍缩与加标签可交换；阶段 $w$ 的新对象、它们的最小定义都被坍缩保持。第 8.7 节的引理 8.8 对含任意多个极限层的情形写出了完整的凝聚证明。定理 1 不需要它。 |
| 坍缩在较低的层上是不是恒等 | 是，条件是壳含有 $\mathbf M$ 中全部较低层的对象；它们对“取元素”与“去标签”封闭（引理 8.9）。 |
| $M_q$ 的定义引用整个 $J_W$，会不会循环 | 不会。$J_W$ 先作为一个集合造好，$M_q:=J_W\cap L_q$ 是它的子集。公式的量词跑遍 $J_W$ 是普通的非直谓概括。 |
| 良序集的哥德尔配对 | 不需要。归档证明用词的集合编号，本文第 8 节用最短的词编号，两处都只用到“有限序列可以编码”。 |
| 哈托格斯良序占几层 | 定理 1 不需要哈托格斯良序。第 8 节用到的只是“全体良序不能单射到一个小类”，证明见引理 8.7，不造哈托格斯集。 |
| $\mathfrak N$ 有最高层，或最高层是极限层 | 定理 1 照样成立，见第 2.3 节。(N0)–(N3) 允许 $\Lambda$ 紧接在最高层之后。 |
| (T5) 的 $\varphi$ 含层号变元，(T8) 的实例 | 层号是自然数，是 $\mathbf M$ 的元素，作参数处理。(T8) 经 $e$ 搬运，见命题 5.2。 |
| $\sqsubset$ 是不是必须进入概括与归纳 | 不是必须，但进入后理论更强，结论也更强。本文对进入的情形证明。 |
| 极限层良序的相容性要不要 | 不要求也行。本文对要求相容的写法 (G3) 证明；($\gamma$1) 每次取最小的 $x$，正是为了得到 (G3)。 |
| 与 $\omega\cdot2$ 的归档证明有没有矛盾 | 没有，见下。 |

**与 $\omega\cdot2$ 的归档证明对照。** 归档证明说的是两座塔的理论 $\mathcal T$，推广稿第 1.6 节把 $\mathcal T$ 的公理翻译成 $T_{\omega\cdot2}$ 的定理。归档定理说：$\mathcal T$ 加选择以后，不多证算术句子。定理 1 用在 $\mathfrak N=\omega\cdot2$ 时，右边是 $T_{\omega\cdot2+5}$，结论较弱，证明短得多。
- 归档定理 N 说：$\mathcal T$ 相容时，$\mathcal T$ **内部**没有良序第二座塔每一层的传递内模型。这里的内模型在 $T_{\omega\cdot2+5}$ 内部，两者不冲突。
- [归档证明的复核](rh-sentence-choice-elimination-review.md)（下称归档复核）的攻击 3 指出，$\mathcal T$ 加良序公理相容时，其中没有可定义的统一升层。这里 $\iota(\Lambda,\cdot)$ 就是统一的升层，但它属于更强的理论 $T_{\omega\cdot2+5}$。
- $T_{\omega\cdot2+5}$ 证明 $T_{\omega\cdot2}$ 相容（$\mathcal F$ 与 $\mathrm{Ar}$ 有限时；论证同命题 10.2 的前一句）。所以 $T_{\omega\cdot2}$ 相容时，右边确实是更强的理论（哥德尔第二不完备定理）。

**顺带：归档的定理 A 也可以这样缩短。** 在 $\mathcal T$ 中对层 $\le\omega+n$ 的对象用归档的编码 $\ulcorner x\urcorner\in L_{\omega+n+2}$，(K) 成立（$\kappa_0=\omega+n+2$），第 3–5 节直接给出满足 $\mathcal T_n(\prec)+\mathrm{AC}^+_n$ 的内模型，只用到层 $\omega+n+6$，不用词、坍缩与凝聚。归档的写法本身没有错。

〔推导〕：表中各条由所引各节给出。“没有发现走不通的步骤”这一句只作了〔推导，概要〕级的核对，定理 1 不依赖它。

---

## 8. 原地版本之一：最高层是后继，或极限记号无界

本节在 $T:=T_{\mathfrak N}$ **自己**里造内模型，不加长 $\mathfrak N$。难点是没有一层装得下全部对象，“停下来”的论证可能用不上。用两件事补救：对象先用良序中的**位置**代替，造出的结构装得下；若过程永不停止，就用凝聚证明概括。

### 8.0 假设与陈述

$\mathrm{Ar}$ 推出：
- (B0) $\mathrm{Suc}(1)$，$1^-=0$。
- (B1) $\prec$ 在合法记号上传递，任意两个不同的合法记号可比较。
- (B2) $0\preceq p$ 对一切合法的 $p$ 成立；合法的 $p\ne0$ 有 $\mathrm{Suc}(p)$ 或 $\mathrm{Lim}(p)$。
- (B3) $\mathrm{Suc}(p)$ 时 $p^-$ 合法，$p^-\prec p$，没有合法的 $q$ 使 $p^-\prec q\prec p$。
- (B4) $\mathrm{Lim}(l)$ 时，对每个合法的 $k\prec l$ 有合法的 $k'$ 使 $k\prec k'\prec l$。

由 (T8)，合法记号的每个非空可定义类有 $\prec$-最小元。

**(B0) 不能省。** 它就是 (N3) 的句子；层记号系统本来就在 L0 中证明 (N3)，写进 $\mathrm{Ar}$ 没有代价。引理 6.1 与第 9 节都用到它，(B1)–(B4) 推不出它。例子是次序 $0\prec2\prec1\prec3\prec4\prec\cdots$，非零记号全是后继：(N0)–(N2)、(B1)–(B4) 与第 9.0 节的形状 (c) 都成立，而 $1^-=2$〔推导；截断上〔精确〕，`check_ext.py`〕。这时层 1 的对象是层 2 对象的集合，不含自然数；没有闭集，$\mathrm{Gr}(k,y)$ 对一切 $k,y$ 都空真，引理 6.1 不成立。

**(N0) 不必另列。** 后面用到的只是：0 合法，既不是后继也不是极限。由 (T2)(T0)，0 合法。若 $\mathrm{Suc}(0)$，由 (B3)(B2)，$0^-\prec0\preceq0^-$。若 $\mathrm{Lim}(0)$，由 (T4b) $0=\iota(0,x)$，$\mathrm{ly}(x)=k\prec0$，由 (B2) $0\preceq k$。两种情形都由 (B1) 得到合法的 $k\prec k$，与 (T8) 矛盾。

**(B1)–(B4) 与 (N4) 的关系。** $\mathfrak N$ 是层记号系统，$\prec$ 在合法记号上是线序时，(B2)–(B4) 合起来等价于第 2.3 节的 (N4)〔推导；四个记号上〔精确〕，`check_ext.py`〕。
- 设 (N4)。$\mathrm{kd}(0)=0$，所以 0 没有紧邻前元，又必是最小元，否则 $\mathrm{kd}(0)=2$。其余合法记号不是最小元，按有没有紧邻前元分为后继与极限，这是 (B2)。(B3) 是 (N4) 关于类别 1 的一半。极限记号没有紧邻前元，这是 (B4)。
- 设 (B2)–(B4)。类别 1 的 $p$ 以 $p^-$ 为紧邻前元。反过来，有紧邻前元的 $p$ 不是 0，由 (B4) 不是极限，所以类别是 1。类别 2 的 $p$ 不是 0，所以不是最小元，由 (B4) 没有紧邻前元。反过来，不是最小元又没有紧邻前元的 $p$ 不是 0，由 (B3) 不是后继，所以类别是 2。

**引理 8.1.** 合法的 $k$ 若不是最大的合法记号，就有唯一的合法记号 $k^+$，使 $\mathrm{Suc}(k^+)$、$(k^+)^-=k$；它是 $k$ 之后最小的合法记号。$k\prec l$、$\mathrm{Lim}(l)$ 时 $k^+\prec l$。

证明。取 $k$ 之后最小的合法记号 $p$。$p\ne0$。$p$ 不是极限，否则由 (B4) 有 $k\prec k'\prec p$。所以 $\mathrm{Suc}(p)$，$p^-\prec p$。由最小性 $p^-\preceq k$；若 $p^-\prec k\prec p$，与 (B3) 矛盾。所以 $p^-=k$。唯一性：$\mathrm{Suc}(p')$、$p'^-=k$ 时 $k\prec p'$，所以 $p\preceq p'$，由 (B3) $p=p'$。最后一句由 (B4)。∎

**两种形状：**
- **(b) 极限无界**：对每个合法的 $k$ 有极限 $l\succ k$。例如 $\omega^2,\omega^\omega,\varepsilon_0,\Gamma_0$。
- **(a) 最高层是后继**：有数字 $t_0,\dots,t_n$，$n\ge1$，$t_0$ 是 $0$ 或极限记号，$\mathrm{Suc}(t_{j+1})$，$t_{j+1}^-=t_j$，$\top:=t_n$ 是最大的合法记号。例如最高层是 $1$，或最高层是 $\omega+1$。

形状 (b) 中约定“$p\prec\top$”恒真。

> **定理 2.** 设 $\mathfrak N$ 满足 (B0)–(B4)，形状是 (a) 或 (b)。则有 $T_{\mathfrak N}$ 的公式 $\mathbf M(x)$ 与 $x<y$，使 $T_{\mathfrak N}$ 证明：$\mathbf M$ 传递，含全部自然数，对加标签与去标签封闭，并且连同 $\sqsubset:=\,<$ 满足 $T_{\mathfrak N}(\sqsubset)+\mathrm{AC}^{\mathrm{gl}}$。所以对算术句子与 $\Phi$，$T_{\mathfrak N}(\sqsubset)+\mathrm{AC}^{\mathrm{gl}}\vdash\psi$ 推出 $T_{\mathfrak N}\vdash\psi$。

（与定理 1 一样，$\mathbf M$ 依赖推导中出现的有限函数符号表 $\mathcal F_0$。）

### 8.1 点与小类

两种形状用不同的办法“把有限序列与关系放进对象”。下面把需要的性质列成 (Q1)–(Q3)，以后只用这些性质。

**定义。**
- 形状 (b)：**点**是任意对象。对象的一个可定义类 $K$ 叫**小**的，指有合法的 $p$ 使 $K$ 的元素都在 $\preceq p$ 的层。取极限 $m\succ p$，$K$ 由对象 $\{\iota(m,x):x\in K\}\in L_{m^+}$ 编码（连同 $m$）。
- 形状 (a)：令 $B:=L_{t_{n-1}}$。**点**是 $B$ 的元素，点的每个可定义类都是**小**的，由 (T5) 它是 $L_\top$ 的对象。

所以对小类的量词是对编码的量词，可以写进公式。

- **(Q1)** 小类的可定义子类是小类；两个小类的并是小类；有自然数到点的可定义单射 $\nu$，值域小。
- **(Q2)** 点的每个有限序列 $(u_0,\dots,u_{m-1})$（$m$ 是变元）由恰好一个点 $[u_0,\dots,u_{m-1}]$ 表示，不同的序列由不同的点表示，编码与解码可定义；$K$ 小时，各项在 $K$ 中的有限序列的类 $K^{<\omega}$ 小。
- **(Q3)** 有可定义的单射 $c:\{x:\mathrm{ly}(x)\prec\top\}\to\text{点}$，使对每个合法的 $p\prec\top$，$c[\{x:\mathrm{ly}(x)\preceq p\}]$ 小。

**引理 8.2.** 两种形状都满足 (Q1)–(Q3)。

证明，形状 (b)。(Q1)：由 (B1) 两个界可取较大者；子类由 (T5)；$\nu$ 是恒等。(Q2)：有限个对象的层号有上界，由 (T7)。令 $\mu$ 是大于全部 $\mathrm{ly}(u_i)$ 的最小极限（$\mu$ 由序列决定），$[\bar u]:=\{\langle\iota(\mu,i),\iota(\mu,u_i)\rangle:i<\lvert\bar u\rvert\}$，在 $\mu$ 之后第三层。从它的层号读出 $\mu$，再读出各项。$K$ 的界是 $p$ 时，令 $\mu_p$ 为大于 $p$ 的最小极限，$K^{<\omega}$ 的界是 $\mu_p$ 之后第三层。(Q3)：$c$ 是恒等。

形状 (a)。先造**配对** $\mathsf J_j:L_{t_j}\times L_{t_j}\to L_{t_j}$ 与单射 $\nu_j:\mathbb N\to L_{t_j}$，$j\le n-1$。
- $\nu_0(i):=i$（$t_0=0$）或 $\iota(t_0,i)$（$t_0$ 极限）；$\nu_{j+1}(i):=\{\nu_j(i)\}$。
- $\mathsf J_{j+1}(X,Y):=\{\mathsf J_j(\nu_j(0),x):x\in X\}\cup\{\mathsf J_j(\nu_j(1),y):y\in Y\}$。$\mathsf J_j$ 单射推出 $\mathsf J_{j+1}$ 单射。
- $t_0=0$ 时 $\mathsf J_0:=\mathsf J$（第 3.4 节）。
- $t_0=\lambda$ 是极限时，$\mathsf J_0$ 用**统一升层**造出。$\lambda^+=t_1$ 合法，因为 $n\ge1$。

 *升层。* 对 $u=\iota(\lambda,x)$ 令 $\mathrm{Sg}(u):=\iota(\lambda,\{x\})$（引理 8.1，$\mathrm{ly}(x)^+\prec\lambda$）。令 $C_u\subseteq L_\lambda$ 是含 $u$、对 $\mathrm{Sg}$ 封闭的最小集合，它是 $L_{\lambda^+}$ 的对象。设 $\mathrm{ly}(x)=p\preceq m\prec\lambda$，且没有极限 $\mu$ 使 $p\prec\mu\preceq m$。则恰有一个 $z\in L_m$ 使 $\iota(\lambda,z)\in C_u$。存在性对 $m$ 用 (T8)：$m=p$ 时取 $x$；$m\succ p$ 时 $m$ 是后继，$p\preceq m^-$，由归纳假设有 $z^-\in L_{m^-}$，取 $\{z^-\}$。唯一性：$C_u$ 的元素的原像都在 $\succeq p$ 的层，$u$ 以外的元素都形如 $\mathrm{Sg}(v)$，$v\in C_u$（否则去掉它仍封闭）；所以“$C_u$ 中没有另一个同层的元素”对 $u$ 成立，并从 $v$ 传到 $\mathrm{Sg}(v)$。记这个 $z$ 为 $x^{\uparrow m}$。对 $m$ 归纳，$x\mapsto x^{\uparrow m}$ 在 $L_p$ 上单射。
 对一般的 $p\preceq m\prec\lambda$：若有极限 $\mu$ 使 $p\prec\mu\preceq m$，取最大的一个（对 $m$ 用 (T8) 得存在），令 $x^{\uparrow m}:=\iota(\mu,x)^{\uparrow m}$。它对固定的 $p,m$ 仍是 $x\in L_p$ 的单射。
 *配对。* $x\in L_p$，$y\in L_q$，$m:=\max(p,q)$，
 $$\mathsf J_0(\iota(\lambda,x),\iota(\lambda,y)):=\iota\big(\lambda,\ \langle\langle p^{\uparrow m},q^{\uparrow m}\rangle,\langle x^{\uparrow m},y^{\uparrow m}\rangle\rangle\big).$$
 这里 $p,q$ 作为自然数是层 0 的对象。括号内的对象在 $m$ 之后第四层，仍 $\prec\lambda$。由它的层号读出 $m$，再读出 $p,q$，再读出 $x,y$。所以 $\mathsf J_0$ 单射。

令 $\mathsf J_B:=\mathsf J_{n-1}$，$\nu:=\nu_{n-1}$。$B$ 上的函数与关系经 $\mathsf J_B$ 编成 $B$ 的子集，是 $L_\top$ 的对象。
(Q1) 显然。(Q2)：点的有限序列先看作 $B$ 的子集 $\{\mathsf J_B(\nu(i),u_i):i<m\}$，再换成点：$[\,]:=\mathsf J_B(\nu(0),\nu(0))$，$[\bar u\frown(u)]:=\mathsf J_B(\nu(1),\mathsf J_B([\bar u],u))$，对长度用 (T7)；首项 $\nu(0),\nu(1)$ 不同，所以解码唯一。(Q3)：$\mathrm{ly}(x)=t_j$（$j\le n-1$）时 $c(x):=\mathsf J_B(\nu(j),x^{+(n-1-j)})$，$x^{+i}$ 是 $i$ 次单点集；$\mathrm{ly}(x)\prec t_0$ 时 $c(x):=\mathsf J_B(\nu(n),\iota(t_0,x)^{+(n-1)})$。由 (B1)(B3)，$\prec\top$ 的合法记号都属于这些情形。∎

下文把自然数 $i$ 与点 $\nu(i)$ 等同，“有限序列”指表示它的点，“小关系”指由定长序列组成的小类。由 (Q1)(Q2)，小类上的每个可定义关系是小关系。

### 8.2 小良序

$\mathrm{Ord}$ 是全部小良序 $W$：$\operatorname{fld}W$ 是点的小类，$W$ 是其上的自反线序，每个非空子类有最小元（子类都是小类，所以这是一条公式，并且对任意可定义子类成立）。沿 $W$ 可以对任意公式归纳；字典序引理 3.1 照样成立。$W_{<a}$ 是 $W$ 在 $\{x:x<_Wa\}$ 上的限制。

**引理 8.3（比较）.** 1. $W$ 不与自己的真前段同构。2. $W$ 到 $W'$ 至多一个同构。3. $W,W'$ 中一个与另一个的前段同构。

证明。1：设 $f:W\cong W_{<a}$，则 $f(a)<_Wa$；取最小的 $b$ 使 $f(b)<_Wb$，则 $f(f(b))<_Wf(b)$，矛盾。2：取最小的 $a$ 使两个同构 $f(a)\ne g(a)$，不妨 $f(a)<g(a)$；$f(a)=g(b)$ 对某个 $b<_Wa$，$f(b)=g(b)=f(a)$，矛盾。3：令 $I:=\{(a,a'):W_{<a}\cong W'_{<a'}\}$，它是小关系。由 1 它是单射函数；同构可以限制，所以它的定义域与值域都是前段，且保序。若两者都是真前段 $W_{<a}$、$W'_{<a'}$，则 $I$ 是它们的同构，$(a,a')\in I$，矛盾。∎

**$W+1$**：论域 $\{[0,u]:u\in\operatorname{fld}W\}\cup\{[1]\}$，$[1]$ 最大，其余按 $W$。它也在 $\mathrm{Ord}$ 中，$W$ 与它的真前段同构。

### 8.3 位置结构

设 $W\in\mathrm{Ord}$，$F:=\operatorname{fld}W$。$F$ 的元素叫**位置**。$W$ 上的**位置结构** $\mathfrak A$ 由下列小关系组成：
- 层号 $\mathrm{ly}:F\to\mathbb N$；属于 $E\subseteq F\times F$；标签 $I\subseteq\mathbb N\times F\times F$（$(l,a,b)\in I$ 读作“$b$ 是 $a$ 在 $l$ 处的标签”）；
- $\mathrm{num}$：$F$ 的一个前段到 $\mathbb N$ 的一个前段的保序双射，定义域是 $F$ 或值域是 $\mathbb N$。$F$ 无穷时，$F$ 的前 $\omega$ 个位置就代表 $0,1,2,\dots$，下文直接记作自然数。

语言 $\mathcal L$：$=$，$<$，$\mathrm{Lv}(x,y)$（$y$ 是自然数 $\mathrm{ly}(x)$），$E(x,y)$，$\mathrm{Iota}(u,x,y)$（$u$ 是自然数 $l$，$(l,x,y)\in I$），以及 $S,+,\cdot$ 与 $\hat f$（$f\in\mathcal F_0$）在自然数上的图。公式的编码、赋值与满足关系同第 3.4 节，都是小类（赋值是有限序列；这里不能用无穷赋值，它们在形状 (a) 中不是点）。除引理 3.3 外还用到两条：
- **(S1)** 真值只依赖自由变元处的取值，在同构下不变。对公式编码归纳。
- **(S3)** 设 $H\subseteq F$ 非空，对每个 $\exists v_ie$ 与 $H$ 中的赋值 $s$，$\mathfrak A\models\exists v_ie[s]$ 推出有 $b\in H$ 使 $\mathfrak A\models e[s[i\mapsto b]]$。则对一切 $e$ 与 $H$ 中的 $s$，$\mathfrak A{\restriction}H\models e[s]\Leftrightarrow\mathfrak A\models e[s]$。对公式编码归纳。

$F$ 无穷时令 $F^\infty:=\{z\in F:z\text{ 不是自然数}\}\cup\{\infty\}$，$\infty$ 最大。$\mathfrak A_{<z}$ 是 $\mathfrak A$ 在 $F_{<z}:=\{b\in F:b<z\}$ 上的限制，$F_{<\infty}:=F$。

**键**是 $k=(z,t,e,n,\bar a)$：$z\in F^\infty$，$t,e,n\in\mathbb N$，$\bar a\in(F_{<z})^n$，并且
- $\mathrm{Suc}(t)$；这时 $k$ **描述**集合 $D_k:=\{b\in F_{<z}:\mathrm{ly}(b)=t^-,\ \mathfrak A_{<z}\models e[b,\bar a]\}$（赋值不够长时补 $0$）；或者
- $\mathrm{Lim}(t)$，$e=0$，$n=1$，$\mathrm{ly}(a_0)\prec t$；这时 $k$ 描述 $a_0$ 在 $t$ 处的标签。

位置 $y$ **实现** $k$，指 $\mathrm{ly}(y)=t$，并且 $\{b:b\,E\,y\}=D_k$，或相应地 $(t,a_0,y)\in I$。$k$ 是**候选**，指 $F$ 中没有位置实现它。键按 $(z,t,e,n)$ 再按 $\bar a$ 的字典序排列；键的非空可定义类有最小元（引理 3.1）。$F$ 无穷且没有候选时称 $\mathfrak A$ **封闭**；$F$ 有限时没有键，也不称封闭。

**造出的结构。** $W$ 上的位置结构 $\mathfrak A$ 是**造出的**，指对每个 $a\in F$：
- 若 $F_{<a}$ 有限，$a$ 是自然数，$\mathrm{ly}(a)=0$，没有 $b\,E\,a$，没有 $(l,b,a)\in I$；
- 若 $F_{<a}$ 无穷，$\mathfrak A_{<a}$ 有候选，$a$ 实现其中最小的键 $k$，并且没有多余的数据：$\mathrm{Suc}(t)$ 时没有 $(l,b,a)\in I$；$\mathrm{Lim}(t)$ 时没有 $b\,E\,a$，$(t,a_0,a)$ 是唯一的 $(l,b,a)\in I$。这个 $k$ 记作 $\mathrm{key}(a)$，其中 $z=\infty$ 改写成 $z=a$。

所以 $b\,E\,a$ 推出 $b<a$、$\mathrm{ly}(b)=\mathrm{ly}(a)^-$；$(l,b,a)\in I$ 推出 $b<a$、$\mathrm{ly}(a)=l$、$\mathrm{ly}(b)\prec l$。

**引理 8.4.**
1. $W$ 上至多一个造出的结构，记作 $\mathfrak S_W$；它在 $W_{<a}$ 上的限制是 $\mathfrak S_{W_{<a}}$；同构 $W\cong W'$ 把 $\mathfrak S_W$ 变成 $\mathfrak S_{W'}$。
2. 对每个 $W\in\mathrm{Ord}$，或者 $\mathfrak S_W$ 存在，或者有 $a\in\operatorname{fld}W$ 使 $\mathfrak S_{W_{<a}}$ 存在且封闭。
3. $\mathfrak S_W$ 中同层的两个不同位置有不同的数据：层号是后继时 $E$-前驱的集合不同，层号是极限时标签的原像不同。

证明。1：取两个结构的数据不同的最小位置 $a$，它们在 $a$ 之前相同，最小候选相同，$a$ 处的数据也相同，矛盾。其余由定义。2：设没有这样的 $a$。沿 $W$ 归纳证明 $\mathfrak S_{W_{<a}}$ 存在（$a\in F$ 或 $a=\infty$，$W_{<\infty}=W$）。若 $W_{<a}$ 有最后的位置 $b$：$\mathfrak S_{W_{<b}}$ 存在；它有限，或不封闭，都可以按定义给出 $b$ 处的数据。若没有最后的位置：由 1，各 $\mathfrak S_{W_{<b}}$（$b<a$）互相延伸，取并。3：设 $a<a'$ 同层，数据相同。则 $a$ 在 $\mathfrak S_{W_{<a'}}$ 中已经实现 $\mathrm{key}(a')$，它就不是候选，矛盾。∎

### 8.4 从位置到对象

**引理 8.5.** 设 $\mathfrak S_W$ 存在，$F=\operatorname{fld}W$。恰有一个可定义的函数 $\mathrm{val}_W:F\to\text{全体对象}$ 满足：自然数位置取那个自然数；$\mathrm{ly}(a)$ 是后继时 $\mathrm{val}_W(a)=\{\mathrm{val}_W(b):b\,E\,a\}\in L_{\mathrm{ly}(a)}$；$(l,b,a)\in I$ 时 $\mathrm{val}_W(a)=\iota(l,\mathrm{val}_W(b))$。它保持层号，是单射，并且 $b\,E\,a\Leftrightarrow\mathrm{val}_W(b)\in\mathrm{val}_W(a)$，$(l,b,a)\in I\Leftrightarrow\mathrm{val}_W(a)=\iota(l,\mathrm{val}_W(b))$（$\mathrm{Lim}(l)$，$\mathrm{ly}(b)\prec l$）。$f$ 是 $W$ 到 $W'$ 的前段的同构时 $\mathrm{val}_W=\mathrm{val}_{W'}\circ f$。

证明。对合法的 $p\prec\top$ 令 $F^p:=\{a\in F:\mathrm{ly}(a)\preceq p\}$。对 $p$ 用 (T8) 证明 $Q(p)$：恰有一个函数 $g_p:F^p\to\{x:\mathrm{ly}(x)\preceq p\}$ 满足这些条件，它是单射。$g_p$ 经 (Q3) 的 $c$ 写成小关系 $\{[a,c(g_p(a))]\}$，所以 $Q(p)$ 是公式。设 $Q(p')$ 对 $p'\prec p$ 成立。由唯一性各 $g_{p'}$ 互相延伸，它们的并 $g$ 是小关系，定义在 $\{a:\mathrm{ly}(a)\prec p\}$ 上。对 $\mathrm{ly}(a)=p$：$p=0$ 取自然数；$\mathrm{Suc}(p)$ 取 $\{g(b):b\,E\,a\}$，由 (T5) 存在；$\mathrm{Lim}(p)$ 取 $\iota(p,g(b))$，$(p,b,a)\in I$。单射：层号不同的对象不同；同层时由 $g$ 单射、(T6)(T4c) 与引理 8.4 第 3 条。形状 (a) 中 $\mathrm{ly}(a)=\top$ 的位置最后直接定义，$\mathrm{val}_W(a):=\{g_{t_{n-1}}(b):b\,E\,a\}$，不需要把这一段写成小关系。令 $\mathrm{val}_W(a):=g_{\mathrm{ly}(a)}(a)$。其余各条由单射性与 (T3)；最后一句由唯一性。∎

### 8.5 类 $\mathbf M$

$$\mathbf M:=\{\mathrm{val}_W(a):W\in\mathrm{Ord},\ \mathfrak S_W\text{ 存在},\ a\in\operatorname{fld}W\}.$$
由引理 8.3、8.4、8.5，$\mathbf M$ 的任意有限个元素（个数是变元）在同一个 $W$ 中有位置，两个这样的 $W$ 一个是另一个的前段（在唯一的同构之下），$\mathrm{val}$ 相容。$\mathbf M$ 的元素不一定是点，所以**“$\mathbf M$ 中元素的有限序列”一律指某个 $W$ 与其中位置的有限序列**，两个这样的写法在上述同构之下相同时视为同一个。下面的定义都与 $W$ 的取法无关：
- $x<y$：$x=\mathrm{val}_W(a)$，$y=\mathrm{val}_W(b)$，$a<_Wb$。
- $\mathbf M_{<z}:=\{x\in\mathbf M:x<z\}$，$z\in\mathbf M$ 或 $z=\infty$。对 $z\in\mathbf M$，$\mathbf M_{<z}=\mathrm{val}_W[\operatorname{fld}W]$ 对某个 $W\in\mathrm{Ord}$，$\mathfrak S_W$ 存在。
- $z\in\mathbf M$ 时 $\mathbf M_{<z}\models e[s]$：把 $s$ 换成位置，在 $\mathfrak S_W$ 中取值。
- $z\in\mathbf M$ 不是自然数时，$\mathrm{key}(z)$ 是它的位置的键，其中的位置换成 $\mathbf M$ 的元素。$\mathbf M$ 的元素 $y$ 实现键、键描述的对象等说法照此理解：键 $k=(z,t,e,n,\bar a)$ 描述的对象是 $\{x\in\mathbf M_{<z}:\mathrm{ly}(x)=t^-,\mathbf M_{<z}\models e[x,\bar a]\}\in L_t$ 或 $\iota(t,a_0)$，$k$ 在 $\mathbf M$ 中被实现当且仅当这个对象属于 $\mathbf M$（引理 8.5）。

**引理 8.6.**
1. $<$ 是 $\mathbf M$ 上的严格线序，每个非空可定义子类有最小元。
2. $\mathbb N\subseteq\mathbf M$，自然数排在最前，按通常次序。
3. $x\in y\in\mathbf M$ 推出 $x\in\mathbf M$、$x<y$。$\mathrm{Lim}(l)$、$\mathrm{ly}(x)\prec l$、$\iota(l,x)\in\mathbf M$ 推出 $x\in\mathbf M$、$x<\iota(l,x)$。
4. $x,x',\iota(l,x')\in\mathbf M$，$x<x'$，$\mathrm{ly}(x),\mathrm{ly}(x')\prec l$，则 $\iota(l,x)\in\mathbf M$ 且 $\iota(l,x)<\iota(l,x')$。

证明。1：取子类的一个元素 $\mathrm{val}_W(a)$，在 $W$ 中取满足条件的最小位置。2：$\mathbb N$ 的通常次序是小良序，它上面的结构存在。3：由引理 8.5，$\mathrm{val}_W(a)$ 的元素都是 $\mathrm{val}_W(b)$，$b<a$；标签同理，用 (T4c)。4：$y':=\iota(l,x')$ 的键是 $(z,l,0,1,(x'))$，$x'<z$。$(z,l,0,1,(x))$ 也是键，比它小，所以在 $y'$ 处不是候选，已被 $\mathbf M_{<y'}$ 的元素实现，这个元素就是 $\iota(l,x)$。∎

### 8.6 两种情况，与穷尽引理

**情况一：有 $W_0\in\mathrm{Ord}$ 使 $\mathfrak S_{W_0}$ 存在且封闭。** 比 $W_0$ 长的 $W$ 上没有造出的结构，因为位置 $\operatorname{fld}W_0$ 之后的下一个位置没有候选可以实现。所以 $\mathbf M=\mathrm{val}_{W_0}[\operatorname{fld}W_0]$，$\mathrm{val}_{W_0}$ 是 $\mathfrak S_{W_0}$ 到 $\mathbf M$ 的同构。封闭说的就是每个键 $(\infty,t,e,n,\bar a)$ 都已被实现：
- 对加标签封闭：用键 $(\infty,l,0,1,(x))$；
- 概括：$\mathrm{Suc}(l)$，$\varphi$ 是公式，$\bar p\in\mathbf M$。$\{x\in\mathbf M\cap L_{l^-}:\varphi^{\mathbf M}(x,\bar p)\}$ 由键 $(\infty,l,\ulcorner\varphi\urcorner,\lvert\bar p\rvert,\bar p)$ 描述（引理 3.3），所以属于 $\mathbf M$。

这就是第 4 节的论证。

**情况二：没有这样的 $W_0$。** 由引理 8.4 第 2 条，每个 $W\in\mathrm{Ord}$ 上都有 $\mathfrak S_W$。用于 $W+1$：对每个 $W\in\mathrm{Ord}$ 恰有一个 $\beta\in\mathbf M$ 使 $(\mathbf M_{<\beta},<)\cong W$。特别地 $\mathbf M$ 没有最后的元素。第 8.6–8.8 节余下的部分都在情况二中。

**引理 8.7（穷尽）.** 设 $z\in\mathbf M$ 不是自然数，$k=(z,t,e,n,\bar a)$ 是键，$\bar a$ 在 $\mathbf M_{<z}$ 中。则 $k$ 在 $\mathbf M$ 中被实现。

证明。设没有。对 $y\in\mathbf M$，$y\ge z$：$k$ 在 $y$ 处是候选（$z\le y$；$z=y$ 时它就是第一分量为 $\infty$ 的键），所以 $\mathrm{key}(y)\le k$；$y$ 不实现 $k$，所以 $\mathrm{key}(y)<k$，它的第一分量 $\le z$，其余位置分量都 $<z$。映射 $y\mapsto\mathrm{key}(y)$ 在 $\{y\in\mathbf M:y\ge z\}$ 上是单射：若 $y<y'$ 的键相同，则 $y$ 已经实现 $\mathrm{key}(y')$，它在 $y'$ 处就不是候选。

取 $W_1\in\mathrm{Ord}$ 使 $\mathbf M_{<z'}=\mathrm{val}_{W_1}[\operatorname{fld}W_1]$，$z'$ 是 $z$ 的下一个元素。令 $g(y):=[0,\text{$y$ 在 $W_1$ 中的位置}]$（$y<z$），$g(y):=[1]\frown\mathrm{key}(y)$（$y\ge z$，其中的元素换成 $W_1$ 中的位置）。$g$ 是 $\mathbf M$ 到一个小类的可定义单射。所以 $W^*:=\{[g(x),g(y)]:x\le y\}$ 是小良序，$W^*\cong(\mathbf M,<)$。由情况二，$W^*+1$ 与 $\mathbf M$ 的某个 $\mathbf M_{<\beta}$ 同构，即与 $W^*$ 的一个真前段同构；而 $W^*$ 是 $W^*+1$ 的真前段。于是 $W^*$ 与自己的真前段同构，与引理 8.3 第 1 条矛盾。∎

**推论.** 情况二中 $\mathbf M$ 对加标签封闭：$x\in\mathbf M$，$\mathrm{Lim}(l)$，$\mathrm{ly}(x)\prec l$，取不是自然数的 $z>x$，用键 $(z,l,0,1,(x))$。

概括不能直接这样得到，因为 $\{x\in\mathbf M\cap L_{l^-}:\varphi^{\mathbf M}(x,\bar p)\}$ 是在整个 $\mathbf M$ 上定义的，不是在某个 $\mathbf M_{<z}$ 上。这里需要凝聚。

### 8.7 斯科伦壳与凝聚

固定后继记号 $l$、公式 $\varphi(x,\bar p)$ 与 $\bar p=(p_1,\dots,p_r)\in\mathbf M$（$r$ 是元层面的数）。令 $\chi_0,\dots,\chi_N$ 是 $\varphi$ 的全部子公式，$\varphi$ 用 $\mathcal L$ 与 $\neg,\wedge,\exists$ 写成。令 $P:=\{x\in\mathbf M:\mathrm{ly}(x)\prec l\}\cup\{p_1,\dots,p_r\}$。它含全部自然数。

**两种运算**（自变量是 $\mathbf M$ 中元素的有限序列，值在 $\mathbf M$ 中）：
- $\mathbf{F1}(e,i;z,s)$：$z\in\mathbf M$，$s$ 是 $\mathbf M_{<z}$ 中长度 $>\max(e,i)$ 的赋值；值是最小的 $b<z$ 使 $\mathbf M_{<z}\models e[s[i\mapsto b]]$。
- $\mathbf{F2}_j(\bar u)$，$\chi_j=\exists v\,\chi$：值是最小的 $b\in\mathbf M$ 使 $\chi^{\mathbf M}(b,\bar u)$。

没有这样的 $b$，或自变量不合要求时，值是 $0$。

**壳。** 令 $H$ 为含 $P$ 并对两种运算封闭的最小的类。为了说明 $H$ 可定义，并给 $H$ 编号，用词。

*字母*：$[0,c(x)]$（$x\in\mathbf M$，$\mathrm{ly}(x)\prec l$）；$[1,j]$（$1\le j\le r$，代表 $p_j$）；$[2,e,i,m]$（$\mathbf{F1}(e,i;\cdot)$，$m$ 是 $s$ 的长度）；$[3,j,m]$（$\mathbf{F2}_j$，$m$ 是 $\bar u$ 的长度）。$\mathrm{ly}(x)\prec l$ 推出 $\mathrm{ly}(x)\preceq l^-\prec\top$，所以由 (Q1)–(Q3) 字母组成小类 $\Sigma$，**词**（字母的有限序列）组成小类 $\Sigma^{<\omega}$。
*执行*：栈是 $\mathbf M$ 中元素的有限序列，写成某个 $W$（$\mathfrak S_W$ 存在）中位置的有限序列。常数字母把它的值压到栈顶；运算字母从栈顶取走它的自变量，压入值；元素不够时不可执行。$w:\bar s\to\bar s'$ 指从栈 $\bar s$ 起依次执行 $w$ 的字母，步步可执行，得 $\bar s'$；这由各步的栈组成的有限序列见证，取足够长的 $W$ 即可写成一个点。对长度归纳：结果唯一，与 $W$ 的取法无关；$w:\bar s\to\bar s'$ 推出 $w:\bar t\frown\bar s\to\bar t\frown\bar s'$；$w:\bar s\to\bar s'$、$w':\bar s'\to\bar s''$ 推出 $w\frown w':\bar s\to\bar s''$。

$H:=\{v\in\mathbf M:\text{有词 }w\text{ 使 }w:()\to(v)\}$。它含 $P$（单字母词）。它对运算封闭：设 $d_1,\dots,d_m\in H$，对 $i\le m$ 归纳，有词 $w:()\to(d_1,\dots,d_i)$；最后接上运算字母。

*编号*：$\Sigma$ 有可定义的良序：先按首项，$[0,c(x)]$ 按 $x$ 在 $\mathbf M$ 中的次序，其余按自然数的字典序。词先比长度，再按字典序比较。由引理 3.1，词的每个非空可定义类有最小元。对 $v\in H$ 令 $w_v$ 为最小的词 $w:()\to(v)$。$v\mapsto w_v$ 是 $H$ 到小类的单射。所以
$$W_H:=\{[w_v,w_{v'}]:v,v'\in H,\ v\le v'\}\in\mathrm{Ord},\qquad W_H\cong(H,<).$$
由情况二有唯一的 $\beta\in\mathbf M$ 与唯一的保序双射 $\pi:H\to\mathbf M_{<\beta}$，$\pi(v)=\mathrm{val}_{W_H}(w_v)$。$H$ 含全部自然数，它们在两边都是前 $\omega$ 个元素，所以 $\pi(n)=n$，$\beta$ 不是自然数。对 $z\in H$ 记 $H_{<z}:=H\cap\mathbf M_{<z}$；$\pi$ 把 $H_{<z}$ 映满 $\mathbf M_{<\pi(z)}$。

**引理 8.8（凝聚）.** 对每个 $z\in H$，$D(z)$ 成立：
- $\mathrm{ly}(\pi(z))=\mathrm{ly}(z)$；
- 对 $b\in H$、$b<z$：$b\in z\Leftrightarrow\pi(b)\in\pi(z)$；
- 对 $b\in H$、$b<z$ 与极限记号 $l'\succ\mathrm{ly}(b)$：$z=\iota(l',b)\Leftrightarrow\pi(z)=\iota(l',\pi(b))$。

证明。沿 $<$ 归纳。设 $D(z')$ 对一切 $z'\in H$、$z'<z$ 成立。

*第 1 步。* $\pi$ 限制为 $\mathcal L$-结构的同构 $H_{<z}\cong\mathbf M_{<\pi(z)}$（$H_{<z}$ 上取 $\mathbf M$ 的关系），并且对每个 $z'\in H$、$z'<z$ 也有 $H_{<z'}\cong\mathbf M_{<\pi(z')}$。层号、属于、标签由归纳假设（$b\in b'$ 或 $b'=\iota(l',b)$ 时 $b<b'$），次序由 $\pi$ 保序，自然数的图因为 $\pi(n)=n$。
又因为 $H$ 对 $\mathbf{F1}$ 封闭，(S3) 给出：对 $z'\in H$、$z'\le z$，一切 $e$ 与 $H_{<z'}$ 中的 $s$，$H_{<z'}\models e[s]\Leftrightarrow\mathbf M_{<z'}\models e[s]$。合起来：
$$\mathbf M_{<z'}\models e[s]\iff\mathbf M_{<\pi(z')}\models e[\pi(s)]\qquad(z'\in H,\ z'\le z,\ s\text{ 在 }H_{<z'}\text{ 中}).\tag{8.1}$$

*第 2 步（键的各分量在 $H$ 中）。* $z$ 是自然数时 $D(z)$ 成立。设 $z$ 不是自然数，$\mathrm{key}(z)=(z_0,t,e,n,\bar a)$。对给定的数 $t',e',n'$，“以 $v_0$ 为第一分量、$t',e',n'$ 与 $v_1,\dots,v_{n'}$ 为其余分量的键在 $\mathbf M_{<z}$ 中没有被实现”可以写成 $\mathbf M_{<z}$ 上的一个（内部的）公式 $\mathrm{cand}_{t',e',n'}(v_0,v_1,\dots,v_{n'})$，以自然数 $t',t'^-$ 为参数：先把 $e'$ 的变元改名避开 $v_0$，缺的变元代入 $0$，再把 $e'$ 的量词限制到 $\{v:v<v_0\}$，得到的公式在 $\mathbf M_{<z}$ 中与 $\mathbf M_{<v_0}\models e'[\cdot]$ 等价，对 $e'$ 归纳；“合法的键”与“被实现”用 $\mathrm{Lv},E,\mathrm{Iota}$ 与 $\widehat{\mathrm{lt}}$ 的图写出。第一分量是 $\infty$（即 $z$ 本身）的情形写成不带限制的公式 $\mathrm{cand}^\infty_{t',e',n'}(v_1,\dots,v_{n'})$。
- 设 $z_0<z$。$z_0$ 是最小的 $v_0$ 使 $\mathbf M_{<z}\models\exists\bar v\,\mathrm{cand}_{t,e,n}(v_0,\bar v)$：它自己满足，更小的 $v_0$ 会给出更小的候选。所以 $z_0$ 是 $\mathbf{F1}$ 的值，$z_0\in H$。对 $j<n$ 归纳，$a_j$ 是最小的 $b$，使有 $\bar v$ 满足 $\mathrm{cand}_{t,e,n}(z_0,\bar v)$ 且 $\bar v$ 以 $(a_0,\dots,a_{j-1},b)$ 开头，所以 $a_j\in H$。
- 设 $z_0=z$。同样用 $\mathrm{cand}^\infty_{t,e,n}$ 得 $\bar a$ 在 $H$ 中。

两种情形都有 $z_0\in H$，$\bar a$ 在 $H_{<z_0}$ 中。

*第 3 步（键对应键）：* $\mathrm{key}(\pi(z))=(\pi(z_0),t,e,n,\pi(\bar a))$。
由 (8.1)（$z'=z$），右边是 $\pi(z)$ 处的候选。设 $k_1=(z_1,t_1,e_1,n_1,\bar c)$ 是 $\pi(z)$ 处更小的候选。$z_1\le\pi(z)$，$\bar c$ 在 $\mathbf M_{<\pi(z)}$ 中，$\pi$ 把 $H_{<z}$ 映满 $\mathbf M_{<\pi(z)}$，所以 $z_1=\pi(z_1')$，$\bar c=\pi(\bar c')$，$z_1'\in H$，$z_1'\le z$，$\bar c'$ 在 $H_{<z}$ 中（$\bar c'$ 作为有限序列可以由 $\bar c$ 定义）。由 (8.1)，$(z_1',t_1,e_1,n_1,\bar c')$ 是 $z$ 处的候选；$\pi$ 保序，所以它小于 $\mathrm{key}(z)$，矛盾。

*第 4 步。* 所以 $\mathrm{ly}(\pi(z))=t=\mathrm{ly}(z)$。$\mathrm{Suc}(t)$ 时，对 $b\in H_{<z}$，
$$\begin{aligned}b\in z&\iff b<z_0,\ \mathrm{ly}(b)=t^-,\ \mathbf M_{<z_0}\models e[b,\bar a]\\&\iff\pi(b)<\pi(z_0),\ \mathrm{ly}(\pi(b))=t^-,\ \mathbf M_{<\pi(z_0)}\models e[\pi(b),\pi(\bar a)]\iff\pi(b)\in\pi(z),\end{aligned}$$
中间一步用 (8.1)（$z'=z_0\in H$）；这时 $z$ 与 $\pi(z)$ 都不是标签。$\mathrm{Lim}(t)$ 时 $z=\iota(t,a_0)$，$\pi(z)=\iota(t,\pi(a_0))$，两者都没有元素；$z=\iota(l',b)$ 当且仅当 $l'=t$、$b=a_0$，当且仅当 $\pi(z)=\iota(l',\pi(b))$。∎

**引理 8.9（不动部分）.** $x\in\mathbf M$、$\mathrm{ly}(x)\prec l$ 时 $\pi(x)=x$。

证明。对 $p=\mathrm{ly}(x)$ 用 (T8)。$p=0$：$x$ 是自然数。$\mathrm{Suc}(p)$：若 $b\in x$，则 $b\in\mathbf M$，$b<x$，$\mathrm{ly}(b)=p^-\prec l$，所以 $b\in P\subseteq H$，$\pi(b)=b$，由 $D(x)$ 得 $b\in\pi(x)$。若 $c\in\pi(x)$，则 $c\in\mathbf M$，$c<\pi(x)$，所以 $c=\pi(b)$，$b\in H$，$b<x$，由 $D(x)$ 得 $b\in x$，于是 $c=\pi(b)=b\in x$。$x$ 与 $\pi(x)$ 同在层 $p$，由 (T6) 相等。$\mathrm{Lim}(p)$：$x=\iota(p,b)$，$b\in\mathbf M$，$b<x$，$\pi(b)=b$，由 $D(x)$ 得 $\pi(x)=\iota(p,b)=x$。∎

### 8.8 情况二中的概括

令 $A:=\{x\in\mathbf M\cap L_{l^-}:\varphi^{\mathbf M}(x,\bar p)\}$，它是 $L_l$ 的对象。要证 $A\in\mathbf M$。
1. $H$ 对 $\mathbf{F2}$ 封闭，$\{\chi_j\}$ 对子公式封闭，所以对 $H$ 中的 $\bar u$，$\chi_j^{\mathbf M}(\bar u)\Leftrightarrow\chi_j^{H}(\bar u)$。在元层面对子公式归纳。
2. 由引理 8.8（用第 1 步的论证，$z=\infty$），$\pi$ 是同构 $H\cong\mathbf M_{<\beta}$。所以对 $x\in\mathbf M\cap L_{l^-}$，$x\in P\subseteq H$，$\pi(x)=x$，
$$\varphi^{\mathbf M}(x,\bar p)\iff\varphi^{H}(x,\bar p)\iff\varphi^{\mathbf M_{<\beta}}(x,\pi(\bar p))\iff\mathbf M_{<\beta}\models\ulcorner\varphi\urcorner[x,\pi(\bar p)].$$
3. $\mathbf M\cap L_{l^-}\subseteq\mathbf M_{<\beta}$，因为 $x=\pi(x)$。所以 $A$ 就是键 $(\beta,l,\ulcorner\varphi\urcorner,r,\pi(\bar p))$ 描述的对象。由穷尽引理 8.7，$A\in\mathbf M$。∎

### 8.9 定理 2 的证明

(T0)–(T3)、(T4c)、(T7)、(T8)、(Ar) 如命题 5.2（这里 $e$ 是恒等，(T8) 直接用 $T$ 的 (T8)）。(T4a)：第 8.6 节。(T4b)：引理 8.6 第 3 条。(T5)：情况一见第 8.6 节，情况二见第 8.8 节；$\varphi$ 可以含 $\sqsubset=<$ 与层号变元。(T6)：传递性。(G1)(G2)：引理 8.6 第 1 条。(G3)：引理 8.6 第 4 条。(G4)：引理 8.6 第 2 条。$\mathbf M$ 的定义不分情况，所以 $T_{\mathfrak N}$ 证明每条公理的相对化。第 6 节照搬：$\psi^{\mathfrak M}\leftrightarrow\psi$，推导逐行相对化。∎

$T_{\mathfrak N}$ 自己不能证明情况一成立（$\mathcal F$ 与 $\mathrm{Ar}$ 有限、取 $\mathcal F_0=\mathcal F$、$T_{\mathfrak N}$ 相容时）：$\mathfrak S_{W_0}$ 是 $T_{\mathfrak N}(\sqsubset)+\mathrm{AC}^{\mathrm{gl}}$ 的一个有满足关系的模型，情况一推出 $T_{\mathfrak N}$ 相容，与哥德尔第二不完备定理〔只凭记忆〕矛盾。所以情况二不能排除，原地版本需要第 8.7–8.8 节。

**检查点。**
- *位置不是对象。* 造到某一步时，对象的层号可能已经无界，这一步的结构不是“对象的小类”；它是位置的小类，层号只是附在位置上的数。位置到对象的 $\mathrm{val}$ 按层号递归，每一步有界。
- *为什么键带第一分量 $z$。* 若每步只在当前结构上取最小的可定义集合，早先可定义的集合可能永远轮不到。第一分量把“在 $\mathbf M_{<z}$ 上可定义”固定下来，并让较早的 $z$ 先做完，穷尽引理才成立。
- *壳可以在 $\mathbf M$ 中无界。* 没有替换公理，不能说 $H\subseteq\mathbf M_{<z}$ 对某个 $z$ 成立。证明只用到 $H$ 能单射到小类，所以它的序型是某个 $\beta$。

〔推导〕：第 8 节全部引理与定理 2。

---

## 9. 原地版本之二：最后一段的序型是 $\omega$

### 9.0 形状 (c)

$\mathfrak N$ 满足 (B0)–(B4)，并且 $\mathrm{Ar}$ 推出：没有最大的合法记号；有合法的 $p_0$，它之上没有极限记号。例如 $\omega$，$\omega\cdot k$，$\omega^2+\omega$。

在 $T_{\mathfrak N}$ 中令 $\lambda_0$ 为最大的极限记号，没有极限记号时令 $\lambda_0:=0$（存在性对 $m=p_0$ 用引理 8.2 证明中“取最大的极限”的论证）。令 $w(0):=\lambda_0$，$w(k+1):=w(k)^+$（引理 8.1）。

**引理 9.1.**
1. $w$ 是从自然数到合法记号的可定义函数，$i<k$ 推出 $w(i)\prec w(k)$。
2. 每个合法的 $p$ 或者 $\prec\lambda_0$，或者恰等于一个 $w(k)$。
3. $\lambda_0$ 是极限时 $1\prec\lambda_0$；$\lambda_0=0$ 时 $w(1)=1$。

证明。1：$w(k)=p$ 写成“$\mathsf J(k,p)$ 属于每个满足 $\mathsf J(0,\lambda_0)\in X$ 与 $\forall u,v(\mathsf J(u,v)\in X\to\mathsf J(Su,v^+)\in X)$ 的 $X\in L_1$”（$v$ 不合法时令 $v^+:=0$）。引理 6.1 的证明对任意初值与任意全函数关系都有效，所以这是一个函数。递增用 (T7)(B1)。2：唯一性由 1。存在性对 $p$ 用 (T8)：$p\succ\lambda_0$ 时 $p$ 不是极限，所以 $\mathrm{Suc}(p)$，由 (B3) $\lambda_0\preceq p^-$，$p^-=w(k)$，$p=w(k+1)$。3：由 (B0) 与引理 8.1，$1=0^+$。∎

> **定理 3.** 设 $\mathfrak N$ 是形状 (c)，$\psi$ 是算术句子或 $\Phi$。则 $T_{\mathfrak N}(\sqsubset)+\mathrm{AC}^{\mathrm{gl}}\vdash\psi$ 推出 $T_{\mathfrak N}\vdash\psi$。

与定理 1、2 不同，这里的证明用到元层面的紧致性定理，只断言 $T_{\mathfrak N}$ 中的推导存在。

### 9.1 截断的理论，以及少加一个极限层的编码

对元层面的数 $n$，$w(n)$ 也可以写成 $\lambda_0$ 后接 $n$ 次 $^+$，这是只含数量词的定义；两种写法由 (T7) 等价。对 $n\ge1$，$\mathcal S_n$ 是与 $T_{\mathfrak N}(\sqsubset)$ 同一语言的理论：(T1)–(T4)、(T6)–(T8)、(Ar)、(C1)–(C3) 照旧；(T0) 加强为 $\mathrm{Lv}(x,k)\to\mathrm{Nat}(k)\wedge\mathrm{Ix}(k)\wedge k\preceq w(n)$；(T5) 只对 $\mathrm{Suc}(l)$、$l\preceq w(n)$ 断言。

**命题 9.2.** $\psi$ 是算术句子或 $\Phi$，$\mathcal S_n\vdash\psi$，则 $T_{\mathfrak N}\vdash\psi$。推导的变换是原始递归的。

证明。在 $T_{\mathfrak N}$ 中取 $\mathrm{Old}(r):\Leftrightarrow\mathrm{Nat}(r)\wedge\mathrm{Ix}(r)\wedge r\preceq w(n)$，$\kappa_j:=w(n+2+j)$。$x^{+i}$ 是 $i$ 次单点集。自然数 $j$ 在层 $w(n)$ 的代表是 $\underline j:=\iota(\lambda_0,j)^{+n}$（$\lambda_0$ 极限）或 $j^{+n}$（$\lambda_0=0$）。令
$$\hat x:=\begin{cases}\langle\underline j,\ x^{+(n-j)}\rangle,&\mathrm{ly}(x)=w(j),\ j\le n,\\\langle\underline{n+1},\ \iota(\lambda_0,x)^{+n}\rangle,&\mathrm{ly}(x)\prec\lambda_0.\end{cases}$$
两个分量都在层 $w(n)$，所以 $\hat x\in L_{w(n+2)}=L_{\kappa_0}$，$x\mapsto\hat x$ 是单射。(K1)–(K4) 成立：(K1) 由定义中的 $\mathrm{Nat}(r)$，(K2) 用 (B1)(B3)。由命题 5.1 得 $\mathbf M$ 与 $<$。解释 $\mathfrak M$ 同第 5.2 节，$e$ 换成恒等。命题 5.2 的验证照搬：(T0) 因为 $\mathbf M\subseteq\mathrm{Obj}$；(T5) 只对 $\mathrm{Old}$ 的后继记号断言，就是命题 5.1 第 2 条；(T8) 直接用 $T_{\mathfrak N}$ 的 (T8)；$x\sqsubset^{\mathfrak M}y$ 取“$x<y$ 且同层”，(C1)–(C3) 由 (G1)(G2)（命题 1.1 第 1 条）。第 6 节照搬，层 1 由引理 9.1 第 3 条 $\preceq w(n)$。∎

用到的最高层是 $w(n+6)$。同一编码还给出定理 1 的一个变体：

**注（只加六个后继层）.** 设 $\mathfrak N$ 满足 (B0)–(B4)，最大的合法记号是 $w(n)$（$n\ge0$，$w$ 从 $\lambda_0$ 起数）。在它之上只加六个后继记号得 $\mathfrak N+6$，则 $T_{\mathfrak N}(\sqsubset)+\mathrm{AC}^{\mathrm{gl}}\vdash\psi$ 推出 $T_{\mathfrak N+6}\vdash\psi$，变换是原始递归的，不需要新的极限层。$\mathfrak N$ 满足 (N4) 时 $\mathfrak N+6$ 也满足。

### 9.2 层号有界化

这是归档证明第 1 节（定理 B）的推广：那里 $\lambda_0=\omega$。差别是把“第一座塔的全部对象”换成“层 $\preceq\lambda_0$ 的全部对象”，并多了 (T8)。下面写出全部步骤。

**低层句子**：量词只跑自然数与层 1 的对象，函数符号 $0,S,+,\cdot,\hat f$ 只作用在数项上，原子公式只有数项的等式与“数项属于层 1 变元”。算术句子与 $\Phi$ 都是低层句子。

**命题 9.3.** 设 $\mathfrak N$ 是形状 (c)，$\psi$ 是低层句子，$T_{\mathfrak N}(\sqsubset)+\mathrm{AC}^+\vdash\psi$。则有 $n\ge1$ 使 $\mathcal S_n\vdash\psi$。

证明分五步。设结论不成立。由完备性定理，对每个 $n\ge1$ 有 $\mathfrak A_n\models\mathcal S_n+\neg\psi$。

**第一步：起点模型。** *局部公式*由原子公式 $y=y'$、$y\in y'$、$y\sqsubset y'$ 用联结词与量词构成，每个变元 $y$ 带一个标签 $m(y)\in\mathbb Z$。给定基点 $j\in\mathbb N$，标签为 $m$ 的变元跑遍层 $w(j+m)$ 的对象，$j+m<0$ 时按空处理；记作 $\models_j\theta(\bar y)$。对固定的 $\theta$ 它是以 $j,\bar y$ 为自由变元的公式。没有自由变元的叫*局部句子*。全部标签加 $m$ 得 $\theta^{(m)}$，$\models_{j+m}\theta\Leftrightarrow\models_j\theta^{(m)}$（$j,j+m\ge0$）。

**引理 9.4.** 有结构 $\mathfrak A$ 与它的自然数 $K_1,K_2,K$，满足：
1. $\mathfrak A$ 满足 (T1)–(T4)、(T6)–(T8)、(Ar)、(C1)–(C3) 与 $\neg\psi$；$\mathrm{Lv}(x,k)$ 推出 $\mathrm{Ix}(k)$、$k\preceq w(K)$；(T5) 对一切 $\mathrm{Suc}(l)$、$l\preceq w(K)$ 成立。
2. $K_1$、$K_2-K_1$、$K-K_2$ 都大于每个标准自然数。
3. 对每个局部句子 $\theta$，$\mathfrak A\models_{K_1}\theta$ 当且仅当 $\mathfrak A\models_{K_2}\theta$。

证明。加常元 $c_1,c_2,c$ 代替 $K_1,K_2,K$，把 1–3 写成公式集。由紧致性定理，只要每个有限子集有模型。有限子集只涉及有限个标准数（都小于某个 $t\ge1$）与局部句子 $\theta_1,\dots,\theta_s$。取 $n:=t(2^s+2)$，在 $\mathfrak A_n$ 中令 $c:=n$；这时第 1 条就是 $\mathcal S_n+\neg\psi$。考虑 $2^s+1$ 个点 $ti$（$1\le i\le2^s+1$），每个点给出 $(\theta_1,\dots,\theta_s)$ 的一组真假值，所以有 $i<i'$ 使两组相同。令 $c_1:=ti$，$c_2:=ti'$，则 $c_1,c_2-c_1,c-c_2\ge t$。∎

固定 $\mathfrak A$，$\mathbb N$ 指它的自然数。相差标准数的两个自然数称为**相近**，这是等价关系。

**第二步：折叠函数。** $P:=K_2-K_1$。在 $\mathfrak A$ 中可定义
$$h(k):=\begin{cases}k,&k<K_2,\\K_1+((k-K_1)\bmod P),&k\ge K_2.\end{cases}$$
$K_1+aP$（$a\ge1$）叫**接缝**。不同的接缝不相近，标准数不与接缝相近。在元层面定义 $h^*:\mathbb N\to\mathbb N$：$k$ 与接缝 $s$ 相近，$k=s+m$ 时 $h^*(k):=K_1+m$；否则 $h^*(k):=h(k)$。

**引理 9.5.**
1. $h^*(k+1)=h^*(k)+1$；$K-h^*(k)$ 大于每个标准数。
2. $k$ 标准时 $h^*(k)=k$；$k$ 非标准时 $h^*(k)$ 非标准。
3. 对每个局部句子 $\theta$ 与每个 $k$，$\models_{h^*(k)}\theta\Leftrightarrow\models_{h(k)}\theta$。

证明。1：$k,k+1$ 同时与同一个接缝相近或都不与接缝相近；后一情形 $k+1$ 不是接缝，$h(k+1)=h(k)+1$。$h^*(k)$ 或是 $h(k)<K_2$，或是 $K_1+m<K_2$。2 由定义。3：只看 $k=s+m$。$m\ge0$ 时 $h(k)=K_1+m=h^*(k)$。$m<0$ 时 $h(k)=K_2+m$，由引理 9.4 第 3 条，
$$\models_{K_1+m}\theta\iff\models_{K_1}\theta^{(m)}\iff\models_{K_2}\theta^{(m)}\iff\models_{K_2+m}\theta.\ ∎$$

**第三步：折叠模型 $\mathfrak A'$。** **核心**是 $\mathfrak A$ 中层 $\preceq\lambda_0$ 的全部对象。$\mathfrak A'$ 的论域是核心，加上全部的对 $(k,x)$，$k\in\mathbb N$，$k\ge1$，$x$ 是 $\mathfrak A$ 的层 $w(h^*(k))$ 的对象。这些对叫**塔元素**。
- 核心上的 $\mathrm{Lv},\in,\sqsubset$ 与 $\mathfrak A$ 相同。
- $\mathrm{Lv}((k,x),p)$ 当且仅当 $p=w(k)$。
- $u\in(1,X)$ 当且仅当 $u$ 在核心中、$\mathrm{ly}(u)=\lambda_0$、$\mathfrak A\models u\in X$（$h^*(1)=1$）。$(k,x)\in(k+1,X)$ 当且仅当 $\mathfrak A\models x\in X$（$h^*(k+1)=h^*(k)+1$）。
- $(k,x)\sqsubset(k,x')$ 当且仅当 $\mathfrak A\models x\sqsubset x'$。没有别的 $\in$ 与 $\sqsubset$ 关系。
- $S,+,\cdot,\hat f$ 在自然数上与 $\mathfrak A$ 相同；$\mathrm{Lim}(l)$、$\mathrm{ly}(u)\prec l$ 时 $\iota(l,u)$ 与 $\mathfrak A$ 相同（$l\preceq\lambda_0$，值在核心中）；其余取值为 $0$。

所以函数值总在核心中。

**第四步：翻译。** 元组写成 $\bar a=(\bar u;(k_1,x_1),\dots,(k_q,x_q))$，$\bar u$ 在核心中；令 $k_0:=0$。对标准数 $R\ge1$，$\bar k$ 的 **$R$-模式**是 $\{(i,j,d):0\le i,j\le q,\lvert d\rvert\le R,k_j=k_i+d\}$。它把 $\{0,\dots,q\}$ 分成**簇**（由 $i,j$ 有三元组相连生成的等价类）；同簇的差由模式决定，绝对值 $\le qR$。含 $0$ 的簇记 $c_0$，$i\in c_0$ 时 $k_i$ 是由模式决定的标准数。其他簇 $c$ 取最小编号 $i_c$ 作基点。

给定模式 $D$，**$R$-分离公式**是下列两类公式的布尔组合，在 $\mathfrak A$ 中取值：
- (a) $\gamma(\bar u,\bar k,(x_i)_{i\in c_0})$，$\gamma$ 是 $\mathfrak A$ 的语言中的任意公式，可以带参数；
- (b) 对簇 $c\ne c_0$，$\models_\ell\theta((x_i)_{i\in c})$，$\ell=h^*(k_{i_c})$ 由 $\mathrm{ly}(x_{i_c})=w(\ell)$ 读出，$\theta$ 是局部公式，$x_i$ 的标签是 $k_i-k_{i_c}$。

**引理 9.6（翻译）.** 对 $T_{\mathfrak N}(\sqsubset)$ 的每个公式 $\varphi$（变元分为核心变元与塔变元），有标准数 $R$，使对每个 $R$-模式 $D$ 有 $R$-分离公式 $\varphi^D$，对一切模式为 $D$ 的元组，$\mathfrak A'\models\varphi(\bar a)\Leftrightarrow\mathfrak A\models\varphi^D(\bar u,\bar k,\bar x)$。

证明。先使函数符号只以 $f(\bar y)=y'$ 的形式出现，量词拆成对核心与对塔元素两部分，只留存在量词。对 $\varphi$ 归纳。

*(0) 放大 $R$。* $R$ 可用时每个 $R'>R$ 可用。$R$-簇含在 $R'$-簇中。$R$-簇 $c\ne c_0$ 若含在 $R'$-簇 $c'\ne c_0'$ 中，$e:=k_{i_c}-k_{i_{c'}}$ 是由模式决定的标准数，$h^*(k_{i_c})=h^*(k_{i_{c'}})+e$，所以 $\models_{h^*(k_{i_c})}\theta\Leftrightarrow\models_{h^*(k_{i_{c'}})}\theta^{(e)}$。若 $c\subseteq c_0'$，它是 (a) 类。

*(1) 原子公式*，$R=1$。$v_i$ 指 $(k_i,x_i)$，$u$ 指核心变元。$v_i=v_j$、$v_i\sqsubset v_j$ 要求 $k_i=k_j$，$v_i\in v_j$ 要求 $k_j=k_i+1$；这些由模式读出，成立时 $i,j$ 同簇，化为局部公式或 (a) 类公式。$u\in v_j$ 要求 $k_j=1$，这时 $j\in c_0$，(a) 类。$\mathrm{Lv}(v_i,u)$ 就是 $u=w(k_i)$，(a) 类。全是核心变元的原子公式与函数等式是 (a) 类；函数的自变量中有塔元素时值为 $0$。其余恒假。

*(2) 联结词*：用 (0) 取共同的 $R$。

*(3) 对核心变元的存在量词。* 写成 $\bigvee_a(\gamma_a\wedge\bigwedge_{c\ne c_0}\theta_{a,c})$，新变元只在 $\gamma_a$ 中，量词移到 $\gamma_a$ 上。

*(4) 对塔变元的存在量词。* $\varphi=\exists v\,\chi$，$\chi$ 对 $R$ 可用，$v=(k,x)$ 编号 $q+1$。取 $R^+:=2R$，设 $\bar k$ 的 $R^+$-模式是 $D^+$。
- *近*：有 $0\le i\le q$、$\lvert d\rvert\le R$ 使 $k=k_i+d$。有限个 $(i,d)$ 逐个处理，要求 $k_i+d\ge1$（$i\notin c_0^+$ 时 $k_i>R^+$，自动成立）。$k-k_j=e$（$\lvert e\rvert\le R$）等价于 $k_i-k_j=e-d$，$\lvert e-d\rvert\le R^+$，所以 $(\bar k,k)$ 的 $R$-模式由 $D^+$ 与 $(i,d)$ 决定，并且 $q+1$ 的 $R$-相连者都在 $i$ 的 $R^+$-簇中。按“$R^+$-簇，$q+1$ 并入 $i$ 的簇”重新分组，写成 $\bigvee_a(\gamma_a\wedge\bigwedge_c\theta_{a,c})$，$x$ 只在 $i$ 所在的一组。$i\in c_0^+$ 时把 $\exists x$ 移到 $\gamma_a$ 上，成为 $\exists x(\mathrm{Lv}(x,w(k_i+d))\wedge\gamma_a)$，用到 $h^*(k_i+d)=k_i+d$。$i\in c\ne c_0^+$ 时把 $\exists x$ 移到 $\theta_{a,c}$ 上，成为标签 $k_i-k_{i_c}+d$ 的局部量词，用到 $h^*(k_i+d)=h^*(k_i)+d$。
- *远*：对一切 $0\le i\le q$，$\lvert k-k_i\rvert>R$，记作 $\mathrm{Far}(\bar k,k)$。这时 $(\bar k,k)$ 的 $R$-模式只由 $D^+$ 决定，$\{q+1\}$ 自成一簇。$\chi$ 的翻译是 $\bigvee_a(\gamma_a(\bar u,\bar k,k,(x_i)_{i\in c_0})\wedge\bigwedge_c\theta_{a,c}\wedge\models_{h^*(k)}\theta_a(x))$，所以
$$\exists v\text{ 远}:\chi\iff\bigvee_a\Big(\bigwedge_c\theta_{a,c}\wedge\exists^{\mathrm n}k\big(\mathrm{Far}(\bar k,k)\wedge\gamma_a(\bar u,\bar k,k,(x_i)_{i\in c_0})\wedge\models_{h^*(k)}\exists x\,\theta_a(x)\big)\Big).$$
 $\exists x\,\theta_a(x)$ 是局部句子，由引理 9.5 第 3 条 $\models_{h^*(k)}$ 可以换成 $\models_{h(k)}$，$h$ 在 $\mathfrak A$ 中可定义，所以 $\exists^{\mathrm n}k(\cdots)$ 是 (a) 类。再用 (0)。∎

**第五步：引理 9.7.** $\mathfrak A'\models T_{\mathfrak N}(\sqsubset)+\mathrm{AC}^++\neg\psi$。

证明。固定参数时它们的 $\bar k$ 固定，所以模式固定，由引理 9.6，$\mathfrak A'$ 中对核心变元、或对固定 $k$ 的 $(k,x)$ 中的 $x$ 定义的条件，都由带参数的 $\mathfrak A$-公式定义。
- (T0)–(T2)、(Ar)、(T3)、(C1)：由定义。(T4)：极限记号都 $\preceq\lambda_0$，只涉及核心。
- (T5)：$\mathrm{Suc}(l)$。$l\prec\lambda_0$ 时用 $\mathfrak A$ 的 (T5)。$l=w(1)$ 时，对核心中层 $\lambda_0$ 的 $u$ 用 $\mathfrak A$ 的 (T5) 得 $X\in L_{w(1)}$，取 $(1,X)$。$l=w(k+1)$、$k\ge1$ 时，对层 $w(h^*(k))$ 的 $x$ 用 $\mathfrak A$ 的 (T5)（$h^*(k)+1\le K$）得层 $w(h^*(k+1))$ 的 $X$，取 $(k+1,X)$。由引理 9.1 第 2 条没有别的后继记号。
- (T6)：由 $\mathfrak A$ 的 (T6)。(T7)(T8)：归纳的变元是核心变元，自然数与 $\prec$ 和 $\mathfrak A$ 相同，用 $\mathfrak A$ 的 (T7)(T8)。
- (C2)(C3)：层 $w(k)$（$k\ge1$）是 $\mathfrak A$ 的层 $w(h^*(k))$ 的副本，核心的层与 $\mathfrak A$ 相同；用 $\mathfrak A$ 的 (C2)(C3)。
- $\neg\psi$：$\psi$ 只涉及自然数与层 1 的对象。层 1 在核心中，或者 $\lambda_0=0$、层 $1=w(1)$，它的对象是 $(1,X)$，$X$ 跑遍 $\mathfrak A$ 的层 1。所以 $\psi$ 在两边的真假相同。∎

由可靠性定理 $T_{\mathfrak N}(\sqsubset)+\mathrm{AC}^+\nvdash\psi$，与假设矛盾。命题 9.3 证毕。∎

### 9.3 定理 3 的证明

$\mathfrak N$ 没有最大的合法记号，由引理 8.1 每个极限记号之上有四个后继记号，命题 1.1 第 2 条适用。所以 $T_{\mathfrak N}(\sqsubset)+\mathrm{AC}^{\mathrm{gl}}\vdash\psi$ 推出 $T_{\mathfrak N}(\sqsubset)+\mathrm{AC}^+\vdash\psi$。由命题 9.3 有 $n$ 使 $\mathcal S_n\vdash\psi$，由命题 9.2 $T_{\mathfrak N}\vdash\psi$。∎

〔推导〕：第 9 节全部引理与定理 3；用到的元层面事实是完备性、紧致性与可靠性定理。

---

## 10. 合成，以及层号有界化在哪里失效

### 10.1 四种顶端形状

设 $\mathfrak N$ 满足 (B0)–(B4)。实际上恰有一种情形成立；要求 $\mathrm{Ar}$ 推出相应的句子：
- (a) 最大的合法记号是后继（第 8.0 节的写法，$t_0,\dots,t_n$ 是数字）；
- (b) 没有最大的合法记号，极限记号无界；
- (c) 没有最大的合法记号，极限记号有界；
- (d) 有数字 $\top$ 是最大的合法记号，$\mathrm{Lim}(\top)$，并且对 $\prec\top$ 的合法记号 $\mathrm{Ar}$ 推出 (b) 或 (c)。

**定理 4 的证明。** (a)(b) 是定理 2，(c) 是定理 3。

(d)：令 $\mathfrak N_0$ 为从 $\mathfrak N$ 去掉 $\top$ 的系统。它的合法记号写成缩写 $\mathrm{Ix}_0(k):\equiv\mathrm{Ix}(k)\wedge k\ne\top$，不加新的函数符号；次序、类别、前驱与 $\mathrm{Ar}$ 不变。加一个函数符号和它的定义句子是保守的扩张，所以定理 2、3 照样适用于 $T_{\mathfrak N_0}$。$\mathfrak N_0$ 满足 (N0)–(N3) 与 (B0)–(B4)；由 (B4) 它没有最大的合法记号，所以是形状 (b) 或 (c)。
1. *在 $T_{\mathfrak N_0}(\sqsubset)+\mathrm{AC}^{\mathrm{gl}}$ 中解释 $T_{\mathfrak N}(\sqsubset)+\mathrm{AC}^{\mathrm{gl}}$。* 新对象是标记的对 $(x,0)$ 与 $(x,1)$，$x$ 跑遍全体对象；$(x,0)$ 代表 $x$，$(x,1)$ 代表 $\iota(\top,x)$。$\mathrm{Lv}((x,0),p):\Leftrightarrow\mathrm{Lv}(x,p)$，$\mathrm{Lv}((x,1),p):\Leftrightarrow p=\top$。只有 $(x,0)\in(y,0)$ 可能成立，当且仅当 $x\in y$。自然数是 $(n,0)$。$\sqsubset$：先比标记，再比 $x$。
 函数：$S,+,\cdot,\hat f$ 在自然数上取原值。$l$ 是极限记号、$x$ 在 $\prec l$ 的层时，$\iota(l,(x,0)):=(\iota(l,x),0)$（$l\ne\top$），$\iota(\top,(x,0)):=(x,1)$。自变量不合这些要求时，一律取 $(0,0)$。
 $\top$ 不是后继，所以 (T5) 只用到 $\mathfrak N_0$ 的后继层，公式换成对两份拷贝的量词。(T4b) 在 $\top$ 处：合法的 $p\ne\top$ 都 $\prec\top$。(G2)：先在标记 0 的部分取最小，没有再取标记 1 的。(G3)：$l=\top$ 时 $(x,1)\sqsubset(x',1)\Leftrightarrow x\sqsubset x'$。其余公理直接。$\psi$ 的解释与 $\psi$ 等价，因为自然数与层 1 都在标记 0 的部分。
2. 所以 $T_{\mathfrak N_0}(\sqsubset)+\mathrm{AC}^{\mathrm{gl}}\vdash\psi$，由 (b) 或 (c)，$T_{\mathfrak N_0}\vdash\psi$。
3. 在 $T_{\mathfrak N}$ 中限制到层 $\ne\top$ 的对象。函数值落在层 $\top$ 的，例如 $\iota(\top,x)$，改取 $0$；公理规定了值的地方都不受影响。这样 $T_{\mathfrak N_0}$ 的公理都成立，$\psi$ 不变。所以 $T_{\mathfrak N}\vdash\psi$。∎

若 $\mathrm{Ar}$ 只推出有限个形状的析取，把每个形状的句子 $\sigma$（它们是算术句子）分别加进 $\mathrm{Ar}$，得 $T_{\mathfrak N}\vdash\sigma\to\psi$，再合并。定理 2 与定理 3 的证明没有用到“$\mathrm{Ar}$ 的译式在 L0 中可证”，所以可以这样加。

| $\mathfrak N$ | 形状 | 原地 | 所用定理 |
| --- | --- | --- | --- |
| 最高层是有限的 $n\ge1$ | (a) | 可以 | 2 |
| $\omega\cdot k$ | (c) | 可以 | 3 |
| $\omega\cdot k+n$，$n\ge2$ | (a) | 可以 | 2 |
| $\omega\cdot k+1$ | (d) | 可以 | 4 |
| $\omega^2$，$\omega^\omega$，$\varepsilon_0$，$\Gamma_0$ | (b) | 可以 | 2 |
| $\omega^2+\omega$ | (c) | 可以 | 3 |
| 任意 $\mathfrak N$，$\prec$ 不必是线序 | — | 右边加五个记号 | 1 |

表中 $\alpha$ 表示记号恰好数到 $\alpha$（不含 $\alpha$），所以 $\omega\cdot k+1$ 的最高层是极限层 $\omega\cdot k$（$k\ge1$）。各行默认 $\mathrm{Ar}$ 推出 (B0)–(B4) 与形状的初等句子。程序在几个不超过 $\omega^2$ 的样本上核对了它们。$\omega^\omega$、$\varepsilon_0$、$\Gamma_0$ 取推广稿第 2 节写出的记号系统；那里论证了它们的次序是线序并且满足 (N4)，由第 8.0 节就满足 (B1)–(B4)。这些句子在 $T_{\mathfrak N}$ 中可证，那里只到概要；形状 (b) 的句子那里没有写。本文都没有验证〔未核〕。

### 10.2 层号有界化在 $\omega^2$ 上是假的

归档证明的第一步是：两座塔的理论证出的低层句子，在第二座塔截到某个固定高度时已经可证。命题 9.3 把它推广到最后一段是 $\omega$ 的一切记号系统。它不能推广到 $\omega^2$。

设 $\mathcal F$ 与 $\mathrm{Ar}$ 有限。$\omega^2$ 用数对 $(i,j)$ 的标准记号，$\mathrm{Ar}$ 推出数对记号的初等句子：
- 次序是字典序；$(0,0)$ 与 $(0,1)$ 就是记号 0 与 1；
- $i\ge1$ 时 $(i,0)$ 是极限记号；$(i,j+1)$ 是后继记号，前驱是 $(i,j)$。

**截断的理论。** 对 $a\ge1$，$T_{\omega\cdot a}$ 是把 $T_{\omega^2}$ 的 (T0) 与 (T3)–(T6) 中的 $\mathrm{Ix}(p)$（包括 $\mathrm{Suc}$ 与 $\mathrm{Lim}$ 里面的）换成 $\mathrm{Ix}(p)\wedge p\prec(a,0)$ 所得的理论。(T1)(T2)(T7)(T8) 与 $\mathrm{Ar}$ 不动。$\mathrm{Ar}$ 不能跟着换：“每个合法记号之上有极限记号”是 $\omega^2$ 的形状句子，换过以后对记号 $(a-1,0)$ 为假。

$T_{\omega\cdot a}$ 的公理集是 $a$ 的原始递归函数。令 $\chi:=\forall^{\mathrm n}a\ge1\ \mathrm{Con}(T_{\omega\cdot a})$，这是算术句子。

**命题 10.2.** $T_{\omega^2}\vdash\chi$。对每个 $b\ge1$，若 $T_{\omega\cdot b}$ 相容，则 $T_{\omega\cdot b}\nvdash\chi$。

证明。前一句：在 $T_{\omega^2}$ 中，设 $a\ge1$（变元），$l:=(a,0)$。由初等句子，$\mathrm{Lim}(l)$，$(a,1),\dots,(a,4)$ 是 $l$ 之后的四个后继记号。层 $\prec l$ 的全部对象经 $\iota(l,\cdot)$ 单射到 $L_l$。以它们为论域，关系取 $\mathrm{Lv},\in$ 与各函数的图（公理没有规定的自变量处改取 $0$，同第 5.2 节），第 3.4 节的办法在层 $l$ 之后第四层给出满足关系；那里的论证不需要良序，公式对变元 $a$ 是统一的。

$T_{\omega\cdot a}$ 的每条（内部的）公理在这个结构中为真：
- $\mathrm{Ar}$ 只谈自然数，自然数与其上的函数没有变。它的每条在结构中为真，由引理 3.3。
- 其余不是模式的公理只有有限条，也由引理 3.3；它们提到 $a$ 时用的是数字，数字的值由 (T7) 归纳算出。
- (T5)(T7)(T8) 的实例，由 $T_{\omega^2}$ 对“满足关系含有 $(e)\frown s$”这一条公式的 (T5)(T7)(T8)。

对推导的长度归纳，$T_{\omega\cdot a}$ 的定理都为真，所以它不证 $0=1$。

后一句：$T_{\omega\cdot b}\vdash\chi$ 推出 $T_{\omega\cdot b}\vdash\mathrm{Con}(T_{\omega\cdot b})$，由哥德尔第二不完备定理〔只凭记忆〕它不相容。∎

带良序的截断理论也一样。令 $\mathfrak N:=\omega\cdot(b+1)$，即以 $\prec(b+1,0)$ 的数对为合法记号的系统（$b\ge1$）。它的判定函数由 $\omega^2$ 的函数定义出来，$\mathrm{Ar}$ 只多出这条定义，所以 $T_{\mathfrak N}$ 是上面的 $T_{\omega\cdot(b+1)}$ 的定义扩张，不多证旧语言的句子。由初等句子，$\mathfrak N$ 满足 (B0)–(B4) 与形状 (c)，$\lambda_0=(b,0)$，$w(n)=(b,n)$。把层截到 $(b,n)$（$n\ge1$）并带良序的理论，就是第 9.1 节的 $\mathcal S_n$。若它证明 $\chi$，由命题 9.2，$T_{\mathfrak N}\vdash\chi$，所以 $T_{\omega\cdot(b+1)}\vdash\chi$，于是 $T_{\omega\cdot(b+1)}$ 不相容。

所以归档证明的第一步在 $\omega^2$ 上不是“还没有证明”，而是**结论为假**（设各 $T_{\omega\cdot a}$ 相容）。定理 1 与定理 2 不经过这一步。

### 10.3 统一嵌入：障碍的准确位置

- 两层之间“层号差是变元”的统一嵌入，只要这两层有公共的极限上界 $l$ 就存在，就是 $\iota(l,\cdot)$。所以归档定理 N 与复核中的障碍只出现在**最后一段序型为 $\omega$** 的地方，在那之上接一个极限层就消失。
- 定理 1 只用到一个统一嵌入 $\iota(\Lambda,\cdot)$，它在加长的塔里，不是新加的符号。把它加进原来的理论 $T_{\mathfrak N}$ 是另一回事：归档复核（攻击 8）说明，对 $\omega\cdot2$ 那样做得到的理论证明原来的理论证不出的算术句子（条件是各个截断片段相容）。
- 定理 2 的形状 (b) 对每个有界的类各用一个 $\iota(m,\cdot)$；形状 (a) 用同一极限层之下的升层，加上固定多次的单点集。
- 定理 3 没有统一嵌入可用，所以先用紧致性截断。

### 10.4 没有回答的问题

- $\prec$ 不是线序，或后继、极限名不副实的 $\mathfrak N$，能不能原地消去。定理 1 对它们成立，但右边加长。
- 定理 1 的四个后继层、第 9.1 节注的六个后继层能不能更少。
- 定理 3 中 $n$ 的上界。证明用紧致性，不给出上界。

〔推导〕：第 10.1、10.2 节。第 10.3 节是对前文的归纳，其中关于 $\omega\cdot2$ 的两条否定结果引自归档证明与复核。

---

## 11. 对 Lean 片段判据的作用

**片段判据**指一份可以逐条检查的清单：一份用到选择公理的 Lean 证明若通过它，就能写进某个塔理论。本节说明定理 1 使清单上的哪些限制可以去掉，哪些仍要保留。本节是〔推导，概要〕：不给出判据的语法，也没有证明判据可靠。

**链条。** 设一份 Lean 证明可以写进 $T_{\mathfrak N}(\sqsubset)+\mathrm{AC}^{\mathrm{gl}}$，$\mathfrak N$ 是层记号系统（按定义，(N0)–(N3) 在 L0 中可证）。则由定理 1（或定理 4）与推广稿的定理 A，L0 中有相应的闭项。推广稿的定理 A 是这里的前提，本文没有复核。在这个前提下，判据不必限制在两座塔之内，**可以先选 $\mathfrak N$，再检查证明写不写得进 $\mathfrak N$ 的塔**。

**选择公理怎样写进来。** `Classical.choice` 解释为 $X\mapsto X$ 的 $\sqsubset$-最小元。它是一个对一切层统一的可定义函数，可以出现在概括、归纳与超限归纳的公式里，层号可以是变元。`propext` 与 `Quot.sound` 由 (T6) 与“商 = 等价类的集合”解释，与两座塔的情形相同。

### 11.1 可以去掉的限制

1. **从第二座塔的类型出发，对自然数做取值为类型的递归。** 设 $F(0)$ 在层 $p$，每一步按一条固定公式把层号抬高有限层。取极限记号 $l$ 大于全部 $F(n)$ 的层号，把 $(F(0),\dots,F(n))$ 写成 $\iota(l,F(i))$ 的有限序列，由 (T7) 存在唯一，所以 $n\mapsto F(n)$ 可定义；$\sum_nF(n)$ 与 $\prod_nF(n)$ 是层 $l$ 之后有限几层的集合。代价是记号加长 $\omega$。两座塔中这样做需要第二座塔内的统一嵌入，那里没有，所以这种做法在那里用不了。这没有说明每个这样的递归在两座塔中都做不成。
2. **这种递归的嵌套。** 每嵌套一重再加长 $\omega$：$\omega\cdot3$、$\omega\cdot4$，等等。嵌套重数 $j$ 是变元时，$\omega^2$ 够用来定义每个 $F_j$；要把 $\sum_jF_j$ 作为一个对象，还要在 $\omega^2$ 之上再接一个极限层与有限个后继层。更复杂的写法用更长的记号。只要记号系统在 L0 中可证可达就允许。
3. **沿记号的取值为类型的超限递归。** 沿可证可达的记号 $p$ 递归，后继步抬高有限层，极限步取不交并，用 (T8)。次序是线序时记 $\lvert p\rvert$ 为 $p$ 之下的序型，需要的记号在 $\omega\cdot\lvert p\rvert$ 量级，可以取两个次序的字典序乘积，它的可达性由两重归纳得到〔推导，概要〕。本文没有写出这样的记号系统，也没有逐条验证 (N0)–(N3)〔未核〕。
4. **见证的层号无界的选择函数。** 只要各见证的层有公共的极限上界 $l$，$x\mapsto\iota(l,f(x))$ 就是一个集合。归档证明引理 0.1 中“写不成公式”的两种情形只在没有这样的 $l$ 时才出现。
5. **“层 $\prec l$ 的全部类型”作为对象。** $\{\iota(l,X):\mathrm{ly}(X)\prec l\}$ 是层 $l^+$ 的集合。对它作量词、把它放进结构体或函数的定义域都可以。

### 11.2 必须保留的限制

1. **每个类型族要有事先写出的记号上界。** 理论里没有替换与收集：对任意可定义的 $n\mapsto F(n)$，没有公理保证各层号有上界。例如 $\mathfrak N$ 的记号恰是 $\omega$ 时，$F(n):=\varnothing\in L_{n+1}$ 就没有层号上界。Lean 的 `Type u` 对任意 `F : ℕ → Type u` 的 `Σ n, F n` 封闭；第 11.1 节第 5 条的集合没有这种封闭性，因为 $l$ 的共尾序列可以由 $F$ 给出。所以不能把 `Type u` 整个解释成一个这样的集合，对任意 `F` 的定义仍要按具体的 `F` 逐个展开。
2. **记号系统必须在 L0 中可证可达。** 只是真的良序不够。推广稿的命题 11.2 说：设 L0 相容，则**有**这样一个系统，次序真的是序型 $\omega$ 的良序，(N0)(N2)(N3) 在 L0 中可证，而它的塔理论证明一个 L0 不能证明的 $\Pi^0_1$ 句子。所以 (N1) 不能换成“真的良序”。这条命题本文只引用，没有复核。
3. **沿任意良序的取值为类型的递归**，例如 $\beth$ 数、集合论的累积层级、按基数或序数的秩定义的类型。它们的长度不是事先写出的记号，仍须排除，或改写成沿某个记号的递归。
4. **对全体类型的量词**（类型构造子变元、大范畴之间的函子、全体基数）仍只能当作模式逐次实例化，或者先限制到“层 $\prec l$”，再用第 11.1 节第 5 条。
5. **判据必须真的排除一些写法。** 设 $T_{\mathfrak N}(\sqsubset)+\mathrm{AC}^{\mathrm{gl}}$ 相容；$\prec$ 真的良基时，第 1.3 节的标准模型在 ZFC 中给出这一点。带选择公理的完整 Lean 对每个可证可达的 $\mathfrak N$ 证明这个理论相容，这是算术句子。这个理论自己证不出它（哥德尔第二不完备定理）。所以没有一个固定的 $\mathfrak N$ 能容纳全部 Lean 证明。理论若不相容，就什么都证明，这一条也就不成立。

### 11.3 对判据写法的建议

判据可以多输出一项：**所需的记号上界**。逐条检查声明时，给每个类型族记一个记号项（初始层、每重递归加 $\omega$、每次并取上界）。通过的条件从“不超过 $\omega\cdot2$”改成“上界是某个指定的可证可达记号系统中的合法记号”。具体的记号演算本文没有做。

---

## 12. 用到的标准事实（只凭记忆，没有查原文）

| 事实 | 用在哪里 |
| --- | --- |
| 一阶逻辑的完备性、紧致性、可靠性定理 | 第 9.2 节（命题 9.3），所以也用在定理 3 与定理 4 的 (c)、(d) |
| 哥德尔第二不完备定理 | 命题 10.2 的后一句；第 7 节与 $\omega\cdot2$ 的对照；第 8.9 节末关于情况一的说明；第 11.2 节第 5 条 |
| 塔斯基—沃特判别法、坍缩、凝聚的思路 | 只借思路，第 8 节写出了全部证明 |
| 策梅洛 1904 年与 1908 年的两种良序论证 | 只借思路，第 4 节写出了全部证明；第 4.4 节是后一种的写法 |
| ZF 中沿良基关系的递归，ZFC 中集合可以良序 | 第 1.3 节的说明与第 11.2 节第 5 条，不在证明链上 |

定理 1 与定理 2 不用表中的任何一条。

---

## 13. 证据等级、程序核对与没有做成的部分

### 13.1 每一步的证据等级

| 内容 | 等级 | 说明 |
| --- | --- | --- |
| 第 1.3、1.4 节（标准模型，其他选取） | 〔推导〕，标〔概要〕〔未核〕处除外 | 不在证明链上；第 1.3 节的次序在样本上〔精确〕，`misc_check.py` 的 D 组 |
| 命题 1.1（两种良序写法） | 〔推导〕，(G1)(G3)(G4) 在样本上〔精确〕 | 步骤写全；`misc_check.py` 的 D 组 |
| 引理 2.1、(E1)–(E5)（加长的记号系统） | 〔推导〕，样本上〔精确〕 | `check_ext.py` |
| 第 2.3、8.0 节（(N4) 与 (B0)–(B4)） | 〔推导〕，样本上〔精确〕 | `check_ext.py`；不在定理 1 的证明链上 |
| 引理 3.1–3.3（字典序、满足关系） | 〔推导〕 | 步骤写全 |
| 引理 4.1–4.4（逐个添加、停下来） | 〔推导〕，有限玩具上〔精确〕 | `zermelo_toy.py` 只核对引理 4.4；引理 4.1–4.3 另有第 4.4 节的证法 |
| 命题 5.1、5.2（公理在内模型中成立） | 〔推导〕 | 步骤写全 |
| 引理 6.1、6.2（$\Phi$ 内外相同） | 〔推导〕 | 步骤写全 |
| **定理 1** | 〔推导〕 | 变换是原始递归的一句是概要 |
| 推论 6.3（接到零公理 Lean） | 〔推导〕，有条件 | 以推广稿的定理 A 为前提，本文没有复核那份证明 |
| 第 7 节的对照表 | 〔推导，概要〕 | 结论不依赖它 |
| 引理 8.1–8.9、**定理 2** | 〔推导〕，凝聚的有限玩具上〔精确〕 | `condense_toy.py`，`misc_check.py` 的 B 组 |
| 命题 9.2、9.3、**定理 3** | 〔推导〕 | 用到完备性、紧致性、可靠性定理；`misc_check.py` 的 A、C 组 |
| **定理 4** | 〔推导〕 | 由定理 2、3 与第 10.1 节的 (d) |
| 命题 10.2 | 〔推导〕 | 后一句用到哥德尔第二不完备定理 |
| 第 11 节 | 〔推导，概要〕 | 不是判据的可靠性证明 |

没有一步是机器检查的形式证明。

### 13.2 程序核对了什么

程序在目录 [`rh-sentence-long-tower-choice-elimination-check/`](rh-sentence-long-tower-choice-elimination-check/)，只用 Python 标准库，做整数与有限集合的精确计算。它们只核对有限组合部分，不替代证明。

在这个目录里运行 `sh run_all.sh`，依次运行四个程序，约六到七分钟，末行应是 `RESULT: as stated`。每个程序先照原样运行，必须成功；再加参数 `wrong` 运行一次，这时故意弄坏一处，必须失败，并且失败在指定的地方。单独运行其中一个，末行同样是 `RESULT: as stated` 或 `RESULT: FAILED`。随机样本用固定的种子，输出可以逐字节重现。

- **`check_ext.py`**：
  - 九个样本记号系统（$\omega$，$\omega\cdot2$，$\omega\cdot5$，$\omega^2$，$\omega\cdot2+1$，$\omega\cdot3+4$，两个有限系统，一个非线序系统），对小于 220 的数穷举核对 (N0)(N2)(N3) 与 (E1)–(E5)。(E3) 含“每个旧记号都在 $\Lambda,\dots,\Lambda+4$ 之前”。(N1) 只在截断上核对无环。
  - 八个线序样本核对 (B0)–(B4) 与顶端形状，以及第 2.3 节的说法：没有最大记号的四个，加长以后仍满足 (N4)；有最大记号的四个，加长以后恰在 $\Lambda$ 处违反 (N4)，而只加六个后继记号仍满足。
  - 第 2.1 节的表格改坏一格，十五种都被查出。次序 $0\prec2\prec1\prec3\prec\cdots$ 恰好只在 (B0) 上失败。
  - 四个记号上的 98304 个系统中，(N4) 与 (B2)–(B4) 总是同真同假，其中 6 个为真。
- **`zermelo_toy.py`**：第 4 节过程的有限玩具，15 份随机的公式清单，每次都停住。停住后引理 4.4 的各条、(T3)、对清单中公式的概括与好序条件都成立。
  - 改坏的四种各在预期的一条上失败：标签不取最小的 $x$，坏 (G3)；不加标签；只用不带参数的公式；收集元素时不看层，坏 (T3)，并且不会停。
  - 两种改动不影响结论：把 ($\gamma$2) 提到 ($\gamma$1) 之前；($\gamma$2) 改取最后一个候选。所以 (G3) 靠的是“取最小的 $x$”，不是规则的先后。
- **`condense_toy.py`**：第 8.3 节的结构与引理 8.8、8.9 的有限玩具。
  - 360 个壳中 97 个不是前段（坍缩不平凡），$D(z)$ 与 (8.1) 没有违例。
  - 壳有四种闭包条件。去掉其中三种之一，360 个壳中分别出现 84、185、48 个违例。第四种（存在公式的最小见证）在这个玩具里是多余的：单独去掉后壳不变，与另一种一起去掉才出错（110 例）。
  - 小的带类型宇宙里几乎没有“较早的键都已实现”的阶段，壳因此总是前段，检查就是空的。程序在结构封闭时加一个原子来产生这种阶段，这一条是玩具独有的。
- **`misc_check.py`**：
  - 层数：$\Lambda$ 之上 4 层，$w(n)$ 之上 6 层。
  - 引理 8.2 的升层与配对，中间隔零到两个极限，在 125 个带类型对象的全部 15625 个对上单射并可解码。配对去掉层号以后有 4682 次重复。
  - 命题 9.3 中 $R$-模式由 $2R$-模式决定（小范围穷举），换成 $R$ 就失败。
  - 第 1.3 节与命题 1.1 的两个次序在 66 个带标签对象上满足 (G1)(G3)(G4)。对照是两种更简单的次序：“先比底，再比标签个数”违反 (G4)；再把自然数提到最前，就违反 (G3)。

**没有核对的。**
- 穷尽引理 8.7、“停下来”的论证（引理 4.3 与第 4.4 节）与折叠模型的翻译引理 9.6 涉及无穷，有限的程序不能核对。引理 9.6 只查了模式的组合，没有查公式的真假。
- `zermelo_toy.py` 的玩具只有一个极限层。
- 可达性 (N1) 由引理 2.1 证明，程序只查截断上无环。

### 13.3 没有做成的部分

1. $\prec$ 不是线序的 $\mathfrak N$ 是否可以原地消去：没有回答，也没有找到原地失败的例子。
2. 定理 3 没有 $n$ 的上界，推导的变换不是原始递归地写出的；第 9.1 节的注给出右边加长时的原始递归变换。
3. 层数 4 与 6 没有证明是最小的。
4. 第 11 节没有给出 Lean 片段判据，也没有写出记号演算。
5. 推广稿的定理 A 与命题 11.2 只引用，没有复核。

### 13.4 复核时先看哪里

1. 引理 4.2 与 4.3：良序的并仍是好序，且不能再加长。这是定理 1 的核心，只有十几行。
2. 命题 5.2 的 (T5) 与 (T8)：层号变元与 $e$ 的改名。
3. 引理 8.7（穷尽）：$\mathbf M$ 单射进小类为什么矛盾。
4. 引理 8.8 第 2、3 步：键的分量在壳中，较小的候选可以拉回。
5. 引理 9.6 的“远”情形：$h^*$ 换成可定义的 $h$。

### 13.5 独立复核

另一位读者以找错为目的复核过修订前的全文，没有找到推翻定理的错误。

**复核做了什么。**
- 定理 1 用另一种论证重写了一遍，得到同一个内模型，层数也相同。那份论证简述在第 4.4 节。
- 其余的引理与定理逐条重推，并逐条尝试造反例。
- 四个程序重跑，输出逐字节相同；另写了一批程序核对有限部分，并故意改坏本文的程序，看它们能不能查出。

**复核指出并已改正的错误。**
1. 命题 10.2 的截断理论原来把 $\mathrm{Ar}$ 也一起截断，按字面命题为假。现在只截断关于层的公理。
2. 定理 2、3、4 的前提原来漏了 (B0)。
3. (T4a)(T4c)(T5) 原来没有写明层号是自然数，与推广稿不是同一个理论。
4. 命题 9.2 中 $\mathrm{Old}$ 的定义原来漏了 $\mathrm{Nat}(r)$。

另有八条关于措辞、前提与程序的建议，都已采纳。定理 1 的陈述没有变。

**复核没有覆盖的。**
- 修订后的文字。改正四处错误、采纳各条建议时改写的段落，没有再请人复核。
- 推广稿的定理 A 与命题 11.2。
- “变换是原始递归的”与第 7 节的“没有发现走不通的步骤”，只到概要。
- $\omega^\omega$、$\varepsilon_0$、$\Gamma_0$ 的记号系统是否满足第 10.1 节的句子；第 11.1 节第 3 条的记号运算。
- 没有一步经过 Lean 检查。
