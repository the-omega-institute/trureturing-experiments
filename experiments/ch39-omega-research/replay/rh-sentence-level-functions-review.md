# 让级依赖变元：第二位读者的复核

复核对象是《让级依赖变元：规则、可靠性与四处热点的重判》归档前的稿子（改正以后是 `rh-sentence-level-functions.md`）、作者另写的一份结果摘要与程序目录。目的是找错。下文的“note”指那篇说明，行号是归档前稿子的行号；“`result.md`”指那份结果摘要，它没有归档，内容都在说明第 0 节；“判据”“摸底”“复核”依次指 `rh-sentence-lean-fragment-criterion.md`、`rh-sentence-frozen-proof-level-survey.md` 与它的 `-review.md`；本文原样保留，只改了指向文件的写法；归档时的处理在第 10 节。

**标注。**〔自己推导〕步骤写在这里；〔精确，程序名〕我写的或重跑的程序；〔读源码〕读了提交 `5b9c2464…` 的文本；〔凭记忆〕；〔只读了没重算〕；〔没读〕。没有浮点证据，没有运行 Lean，没有打开 Mathlib。

---

## 0. 结论

| 作者的主张 | 判定 | 主要依据 |
| --- | --- | --- |
| 一、扩充后的演算可靠，定理 S 逐字成立 | **成立** | 每条规则重推一遍〔自己推导〕；相对于判据的定理 5.1、定理 S 与凭记忆写出的核语言描述 |
| 二、必须拒绝的例子仍然拒绝；试过的十三种放宽都不可靠 | **成立**，而且可以加强：不必依赖判据那条只写了概要的引理 8.2，也不必用哥德尔定理 | 换了一条只数势的证明，并对每个例子直接指出假的那一句（第 4.1 节）〔自己推导〕 |
| 三、四处热点在骨架上都有解：三处只加标注，热点 1 添一个可擦去的层变元 | **成立，只到骨架**。但“热点 1 没有可用的标法”“还要添层变元”说多了 | 命题 5.2 重推无误〔自己推导〕；不添层变元的另一份证书通过〔精确，level_by_choice〕 |

没有找到写出的规则的漏洞。找到玩具检查器的两处漏洞，作者的结果都没有用到它们。另有两处写错的事实、一处照字面为假的句子和几处措辞，都不改变上面三条。清单在第 7 节。

**两处漏洞。**
1. 层函数的系数可以写成负数。规则第 2.1 节不许，检查器不查。照原样的检查器，`Tow` 的数据可以全部放进 `Type⟨1⟩`。加一句检查就堵上。
2. 限制类型 `A↾e` 里面的 `A` 没有查类型就先归约。没有类型的项因此能混进来。我没有找到用它造出坏东西的办法，理由在第 3.2 节。

两处都补上以后，`new_tests`、`new_broken`、`new_reject`、`hotspots` 的输出与原来逐字节相同。

---

## 1. 任务点名的五件事

### 1.1 (O2) 与 $\equiv$ 的可靠性限制在满足语境的赋值上：成立

担心是这样的：用了 (O2)，$\varepsilon\le\varepsilon'$ 只对满足语境的赋值成立，于是 $\mathrm{Type}\langle\varepsilon\rangle\equiv\mathrm{Type}\langle\varepsilon'\rangle$ 也只对这些赋值成立。有没有哪一步用到“对一切赋值成立”？

没有。逐步看〔自己推导〕：
- **陈述。** 判据第 5.1 节的四个判断都是在 $\rho\models\Gamma$ 之下说的。$t:T$、$\equiv$、$\le$ 三条的文字没有重复这个量词，它在上一行。所以陈述本来就是限制过的。
- **约束下的合同。** $\Pi x{:}A.B\equiv\Pi x{:}A'.B'$ 的前提是 $\Gamma\vdash A\equiv A'$ 与 $\Gamma,x{:}A\vdash B\equiv B'$。两边的值只用到 $a\in\llbracket A\rrbracket\rho$ 处的 $\llbracket B\rrbracket\rho[x{\mapsto}a]$，这时 $\rho[x{\mapsto}a]\models\Gamma,x{:}A$。$\lambda$ 同理。
- **$\beta$。** 前提是 $a:A$，所以 $\llbracket a\rrbracket\rho\in\llbracket A\rrbracket\rho$，图在这一点上有定义。
- **代入。** $\rho\models\Gamma$ 且 $\Gamma\vdash a:A$ 给出 $\rho[x{\mapsto}\llbracket a\rrbracket\rho]\models\Gamma,x{:}A$，再用引理 3.1。
- **$\delta$。** 只涉及闭项。**证明无关**：证明的值都是 $\varnothing$。
- **$h$ 换成证明项以后。** (O2) 对任意项 $h$ 陈述，所以推导照样合法；语义上 $\llbracket h\rrbracket\rho\in\llbracket\exists d,\tau+d=\tau'\rrbracket\rho$ 说明这个命题为真。
- **矛盾的语境。** 没有赋值满足它，一切判断空真。它里面的项只在空的定义域上取值，$\lambda$ 与 $\Pi$ 的值分别是 $\varnothing$ 与 $\{\varnothing\}$，不影响外面。

归档的人在复核期间另行核对了这一条，结论相同。那份核对建议添的两句话，即“各判断都对 $\rho\models\Gamma$ 读”与“(O2) 的证明项不限于变元”，都合适。

检查器只读语境里的变元，比规则窄，只会误拒。例如矛盾语境 $1\le0\vdash\mathrm{Type}\langle2\rangle\le\mathrm{Type}\langle1\rangle$ 规则推得出，检查器拒绝〔精确，atk_inter〕。

### 1.2 `rk` 依赖编码：成立

〔自己推导〕$\operatorname{rk}$ 定义在集合的值上，编码换了，它的值也换。这没有关系：每条规则都是对判据那一套固定的编码验证的，没有规则说同构的类型 `rk` 相同。
- (K-≡)：$t\equiv t'$ 时值相等，所以 $\operatorname{rk}$ 相等。归约是 $\equiv$ 的特例。归约以后自由变元可能变少，于是取上界时不必跳到 $\omega$；这也对，因为 $\bar\varepsilon(\rho)$ 只由值决定。
- 在约束下用、随后取上界：`rk X` 含 $X$，$\sup_X$ 跳到 $\omega$，与 $\operatorname{rk}$ 在 $\mathbf V_\omega$ 上无界相符。
- 证明的值是 $\varnothing$，`rk` 是 $1$。函数、有序对、商的元素都是集合，$\operatorname{rk}$ 对任意集合有定义，只要它在 $\mathbf V_\omega$ 中，这正是 (K-F) 的前提。`Quot.mk a` 的值是等价类里选出的代表，可以比 $a$ 高；note 没有把它放进 (E-Mk)，是对的。
- 第 2.4 节末“`rk` 只写在级里”：可靠性确实不用这一条。它只保证擦去标注以后是原来的证明。

### 1.3 限制类型作定义域：成立，没有藏着逆变

〔自己推导〕$\llbracket A\restriction\varepsilon\rrbracket\rho=\llbracket A\rrbracket\rho\cap\mathbf V_k$。$\lambda$ 与 $\Pi$ 在较小的定义域上照常取图，$\operatorname{app}$ 只看图。规则里只有 (B-S)、(B-E) 这两种方向一致的包含，(R-Π) 的子类型仍要求定义域**相等**。
- $f:A\to B$ 不能直接当 $A\restriction\varepsilon\to B$ 用，要写 `fun x => f x`，这时图真的变小了。反过来，$A\restriction\varepsilon\to B$ 连 η 展开都换不成 $A\to B$。检查器四种情形都判得对〔精确，atk_inter 的 D 组〕。
- (B-S) 第一行：$\llbracket T\rrbracket\subseteq\llbracket U\rrbracket$ 且 $\llbracket T\rrbracket\in\mathbf V_{k+1}$，所以 $\llbracket T\rrbracket\subseteq\mathbf V_k$，于是 $\llbracket T\rrbracket\subseteq\llbracket U\rrbracket\cap\mathbf V_k$。
- 结构体的字段用 (B-S)、(B-≡)：字段的类型换成更大的类型时元素不变；(B-≡) 两边是同一个集合。

### 1.4 (E-Mk) 的“参数不计”：成立

〔自己推导〕$c\,\vec p\,\vec y$ 的值是 $\{\langle\varnothing,x\rangle:x\in[c;\vec y]\}$，参数 $\vec p$ 与指标都不出现在里面（判据第 4.2 节）。所以 `Sum.inl Nat (Σ j, N j) 0` 的 `rk` 是 $1$，虽然第二个参数层数无限。字段在 $\mathbf V_m$ 中时，引理 1.3a 给 $[c;\vec y]\in\mathbf V_m$，$m$ 是后继，它的元素在 $\mathbf V_{m-1}$ 中，配上 $\varnothing$ 仍在 $\mathbf V_{m-1}$ 中，所以值在 $\mathbf V_m$ 中。随机抽查里参数很大、字段很小的项也都对〔精确，fuzz_sem〕。

### 1.5 命题 5.2 的 (乙)：合法；“没有可用的标法”：说多了

**(乙) 合法。**〔自己推导〕归纳步里 $E$ 是消去存在量词得到的变元，语境里关于它只有 `good`，即“$S$ 非空时 $E(S)$ 非空”（`toys_core.py` 88–89 行，我核对过）。定理 V 说可推导的判断在**每个**满足语境的赋值下成立，所以可以把 $E(B)$ 取成那一级里任何非空的集合。这不是“换一个包络”，而是用尽了证明文字手里的全部信息。

**说多了的地方。** 命题证的是：证明的文字一字不改、见证就是 $b\times E(B_j)$ 时，只加标注做不到。它没有证“热点 1 非添层变元不可”。事实上不用层变元也行，证明里多一步恒等就够：

> 令 $P(D,N):=\forall j\,a,\exists b{:}\mathrm{Type}\langle\mathrm{rk}\,a+N\rangle,\mathrm{Rep}(D_j,a,b)$，$L(D):=\epsilon N.\,P(D,N)$，$\epsilon$ 是由 `Classical.choice` 得到的那个选择算子。把假设标成 $\forall j\,a,\exists b{:}\mathrm{Type}\langle\mathrm{rk}\,a+L(D)\rangle,\mathrm{Rep}(D_j,a,b)$。

- $L(D)$ 是 `Nat` 项，对全体 $j$ 是同一个数，只写在级里，所以**陈述**只加了标注，擦掉就是原文。note 第 487 行说“缺的是对 $j$ 公共的界”，$L(D)$ 就是这个界。
- 它与“存在公共的 $v$”是一回事：$P(D,L(D))\leftrightarrow\exists v,P(D,v)$。所以两种标法的陈述互相推出，下游的负担也相同。
- 归纳步照原文造出 $P(D',N')$，$N'$ 写得出来；再插一步 $P(D',N')\to P(D',L(D'))$，然后用归纳假设。插的这一步擦掉标注以后是 $X\to X$。
- 程序核对了短的骨架、照源码写全的骨架（含 `r` 与 Čech 次数 $m$）、下游三种用法，裸类型与打包的环都查，**一个层变元也没有**，全部通过；去掉插的那一步，或者对每个 $j$ 各取一个 $L$，或者漏掉 $m$ 倍的代价，都拒绝；陈述擦掉标注以后与 `atlas_full` 逐字相同，16 条里 16 条〔精确，level_by_choice〕。

有一处不能省：骨架把“相对仿射”当场展开了。源码的 `IsRelAffine` 是一条定义（`AcyclicTests.lean` 33），要写进 $L(D)$，或者在陈述里展开它，或者给定义添一个可擦去的层参数。

建议改成：“证明文字不改时，只加标注做不到。补上公共界有两种办法：添一个可擦去的层变元；或者用选择定义的层函数，这时证明里要插恒等的一步。”

---

## 2. 甲：规则与可靠性，逐条

记 $k=\bar\varepsilon(\rho)\ge1$，$a=a^-+1$ 是后继。“用到”一栏是判据的引理；它们都对变元 $k$ 陈述，引理 1.2、1.3、1.4 明说层号可以是变元，引理 4.2(2) 分 $\gamma=1$、$\gamma=\omega+1$、$\gamma=\gamma_2+2$ 三种情形，盖住了变元 $k$。全部〔自己推导〕。

| 规则 | 我的理由 | 用到 |
| --- | --- | --- |
| (O1) | $\nu$ 是 $\mathbb N$ 到 $\llbracket\mathrm{Nat}\rrbracket$ 的双射，把标准的 `succ`、`Nat.add` 送到加一、加；$\operatorname{rk}\ge1$。系数是自然数这一条不能丢，见第 3.2 节 | 第 6.1 节 |
| (O2) | 第 1.1 节 | 标准声明 |
| (O3)、(O4) | $\operatorname{rk}$ 取最小；非负系数的线性式与 $\max$ 单调 | — |
| (R-Π)、(R-I)、(R-Q) 的层数式含 $[\varepsilon]$ | 固定 $\rho$ 以后 $[\varepsilon]$ 是一个不小于 $1$ 的数。规则里的 $\max$、加一与取值交换，$(\cdot)^\sigma$、$(\cdot)^\sharp$ 不动有限的值，上界跳到 $\omega$ 以后与判据的情形相同 | 引理 1.5、4.2(2)、5.2 |
| $[\varepsilon]\le\phi(X)$ | $\mathrm{FV}(\varepsilon)\subseteq X$ 时 $\bar\varepsilon(\rho)$ 只依赖 $\rho$ 在 $X$ 上的值，它就是 $\phi(X)$ 要的那个数 | 引理 4.1 |
| $\sup_x$ | $x$ 不在里面时 $k$ 不随 $x$ 变；在里面时只知道都在 $\mathbf V_\omega$ 中 | (V1) |
| (V-S) | $\mathbf V_k\subseteq\mathbf V_k$，所以 $\mathbf V_k\in\mathbf V_{k+1}$ | (V3) |
| (V-F/E/T/≤/≡)、(K-F/E/≡) | 定义、(V1)、值相等；$\mathbf V_\omega=\bigcup_k\mathbf V_k$ 与最小数原理 | (V1) |
| (E-App) | $\operatorname{app}(f,x)$ 是由 $f$ 里的二元组 $\langle x,y\rangle$ 的 $y$ 组成的 | 引理 1.4(2) |
| (E-Lam) | $x\in\mathbf V_{a^-}$，$y\in\mathbf V_{\hat b^-}$，图 $\subseteq\mathbf V_{\max(a^-,\hat b^-)}$，所以在 $\mathbf V_{\max(a,\hat b)}$ 中。$\hat b=\omega$ 时 $y\in\mathbf V_\omega$，图在 $\mathbf V_{\max(a,\omega+1)}$ 中，正是 $(\cdot)^\sigma$ | 引理 1.3 |
| (E-Mk) | 第 1.4 节 | 引理 1.3a |
| (E-Proj) | $\operatorname{app}(\llbracket t\rrbracket,\varnothing)=[1;\vec y]$，各 $y_i$ 不超过它 | 引理 1.4、1.3a |
| (E-Elt) 四种情形 | $t\in T\in\mathbf V_{\gamma+1}$ 推出 $t\in\mathbf V_\gamma$；$\phi(X)$ 时用传递性 | (V2) |
| (E-Pf) | 证明的值是 $\varnothing$ | — |
| (B-F)、(B-R) | $\mathbf V_a$ 的元素的子集仍在 $\mathbf V_a$ 中；$\mathbf V_k$ 的子集在 $\mathbf V_{k+1}$ 中；命题的值是 $\varnothing$ 或 $\{\varnothing\}$，都在 $\mathbf V_0$ 的元素之列 | (V2)(V3) |
| (B-I/E/S/≡) | 第 1.3 节；$\mathbf V_{\omega+j}\cap\mathbf V_k=\mathbf V_k$ 等 | (V1)(V2) |

归档的人在复核期间把 (R-I) 与引理 4.2 那一步展开核对过，与上表一致，并建议写明“归纳类型块的级仍取常数”，合适：第 3.2 节末记的程序崩溃就出在块的级写成层函数的时候。

**定理 V 与所在的层。**〔自己推导〕同一份核对把“新子句有没有超出判据第 5.5 节的层数”留作没有核到的一项。逐项看，没有超出。

| 新东西 | 怎样得到 | 所在的层 |
| --- | --- | --- |
| $\mathbf V_k$，$k$ 是变元 | $U_0$ 中层号不超过 $k$ 的元素，搬进 $W$ | 作为 $W$ 的元素在 $\omega+n$，判据第 1.3 节已有 |
| $\bar\varepsilon(\rho)$ | $\nu$ 是判据第 6.1 节那个递归函数；其余是层 $0$ 的加法与取最大，系数是固定的数字 | $\nu$ 在 $\omega+n+3$，值在层 $0$ |
| $\operatorname{rk}(x)$ | $\{k:x\in\mathbf V_k\}$ 由概括得到，取最小元 | 层 $1$ |
| $\llbracket A\rrbracket\cap\mathbf V_e$，(E-Lam) 的图 | (V3)，那里的 $\gamma$ 许可是变元 $k$ | 先作为 $W$ 的子集在 $\omega+n+1$，再是 $W$ 的元素 |
| 含 $\mathrm{Type}\langle\varepsilon\rangle$ 的族、积、归纳类型 | 公式里多了参数 $\nu$；概括对一切公式成立，结果的层数由引理 1.5、4.2 定 | 不变 |
| 良序 $\prec$、收集、替换 | 新子句都不用 | — |

表里最高的是 $\nu$，在 $\omega+n+3$；造 $\mathbf V_k$ 用的递归函数在 $\omega+6$，判据已有。$n\ge1$，所以都不超过原来的 $\omega+n+5$。层函数的值都小于 $\omega$，$n$ 仍只由常数级读出，所以 $n'=n+6$ 不变。note 第 3.4 节的表与此一致。

**(O1) 还要补半句。** 它许可“对一切取值成立的不等式”。可靠性是在 $\mathcal T$ 内部证的，要的是 $\mathcal T$ **证明**这条不等式，不只是它为真。两边是系数为数字的线性式的最大值，所以它是一句普雷斯伯格算术，真的就可证（这套算术完备〔凭记忆〕），没有缺口。若把 (O1) 放宽到含变元乘积的式子，这一步就不再成立：真的多项式不等式未必可证〔凭记忆〕。

**推论 2.1、2.2 与第 3.5 节。** 两条推论逐步核对过，成立〔自己推导〕。“强度没有增加”用到定理 C，那里是概要，note 已注明。

**第 2.8 节的六条附加条件。** 第 2 至 6 条的反例都由 `new_broken` 里的环境给出，我逐个读过构造，并另有直接的理由（第 4.3 节）。第 6 条列的名字是齐的：判据第 13.4 节提醒，加规则时先看它的理由读了哪些名字；(V)、(K)、(O1) 只读 `Nat`、`Nat.zero`、`Nat.succ`、`Nat.add`，(O2) 另读 `Exists`、`Eq`，(E)、(B) 对一切声明一视同仁，不读名字。第 1 条（没有 $\omega+\tau$）没有编进程序，它写的“通过，得到 `Tow`”还缺一条对 $\omega+\tau$ 取上界的规则，note 没有说出来。真正成立的理由是：$n$ 是变元时 $\mathbf V_{\omega+n}$ 不在固定的 $W$ 里，那里没有解释。结论不变。

---

## 3. 乙：找漏洞

### 3.1 对写出的规则

设计了 71 条环境，先照规则手工判，再与检查器比〔精确，atk_inter〕。检查器收下而规则推不出的：$0$ 条。各组与坏环境被拒的理由：

| 组 | 试了什么 | 坏的为什么不行 |
| --- | --- | --- |
| A | `rk` 用在含约束变元的项上，再取上界；`rk N`、`rk (Σ j, N j)`、`rk (fun X => X)` | $\Pi j,\mathrm{Type}\langle\mathrm{rk}(N_j)\rangle$ 只能放 $\omega+2$；无界族与层数无限的项没有 `rk` |
| B | 级里写递归子、写含 `rk` 的递归子；对层变元递归；$U=\Sigma v,\mathrm{Type}\langle v+1\rangle$ | $U$ 在 $\omega+1$。它对幂封闭，对 $\mathbb N$ 指标的和不封闭：要给出一个有限的 $v_0$，而 $F$ 的第一分量无界 |
| C | (O2) 的假设来自归纳假设、存在消去、矛盾语境、两条假设相接 | 由 $m\le m$ 得不到降级；有假设的环境本来就对 |
| D | 限制类型套限制类型，逆变，有界族与无界族互换 | 第 1.3 节 |
| E | 由 `Nat.rec`、`Quot.lift` 给出的族 | 每步取幂的族不是有界族，(B-I) 要求与指标无关的界 |
| F | $\mathrm{Type}\langle\omega+1\rangle$ 里的类型的元素取 `rk`，参数很大的构造子 | 取上界仍跳到 $\omega$ |
| G | 有界的积与和，假设写在另一个约束里 | 见第 3.3 节 |

规则本身由第 2 节的语义论证保证，造不出 `Tow`；这一步是证明，不是抽查。

### 3.2 对检查器：两处漏洞

**漏洞一：负系数。**〔精确，atk_neg〕`level()` 只查各项是 `Nat` 项、常数部分不小于 $1$，不查系数的符号；`terms.py` 里 `L` 的说明还写着“系数是整数”。比较函数 `lin_dom` 把右边多出来的 $-n$ 当作不小于 $0$。于是
```text
∀ n (X : Type⟨2⟩), ∃ Y : Type⟨2 - n⟩, Y = X
```
被接受。取 $n=1$，每步取幂都压回 `Type⟨1⟩`，`N`、`M₀`、`M`、`B` 四样全在 `Type⟨1⟩` 里通过。写成 $\mathrm{Type}\langle3-\mathrm{rk}\,Z\rangle$ 也一样。规则第 2.1 节规定 $c_i,k_{ij}\in\mathbb N$，所以这是检查器没有照规则做。

改法：`level()` 开头加一句，`L` 的说明改成“自然数”。
```python
if any(k < 0 for _, atoms in g[1] for _t, k in atoms):
    raise Reject('%s: 层函数的系数是负数' % self.where)
```
补上以后上面三种都拒绝，$\max(2,n-1)$ 这样常数为负的照旧通过。

**漏洞二：限制类型里面不查类型。**〔精确，atk_checker_gaps〕归档的检查器先查类型再归约（`typed`，判据攻击 A24 就是为它加的），新的 `whnf` 却会直接进到 `Res` 里面归约。所以
```text
((fun x : False => Nat) 0)↾ω
```
被当作类型接受，虽然 `0` 不是 `False` 的证明。我认为它无害：`Res` 的每次使用都先归约，归约以后的类型照常查层数与类型，得到的与直接写 `Nat↾ω` 相同；`Nat → Prop` 用同样办法也进不了 `Type⟨1⟩`〔自己推导〕。但它使“每个子项都有类型”不再成立，真实的检查器不该留着。改法：`typed()` 开头加一句。
```python
if T[0] == 'Res':
    self.typed(ctx, T[1])
```

顺带看到两件小事。递归子写着的级不查形成条件，里面放没有类型的 `Nat` 项也接受；它只限制动机，动机另外查过，所以无害。归纳类型的级写成层函数时程序崩溃（`TypeError`），note 也没有给这种声明的规则。

**对作者的结果有没有影响：没有。** 两处一起补上，重跑四个程序，输出与原来逐字节相同；$72{,}485$ 次层函数检查里负系数 $0$ 次〔精确，with_fix；归档以后这个程序是 `count_fix_hits.py`，见第 10 节〕。

### 3.3 误拒

规则推得出、检查器拒绝的有 7 条，都不影响可靠性：矛盾语境两种；$X:\mathrm{Type}\langle7\rangle\restriction5$ 与 $p:\mathrm{Prop}\restriction\omega$ 当类型用；(O2) 的证明是项 $h\,j$ 而不是变元；$\Pi k\,(h{:}k\le n),G_k$ 与两层 $\Sigma$ 的同一件事。最后两条 note 第 8 节已经说到（“连续的 $\Pi$ 逐个变元取上界”），把两层 $\Sigma$ 写成一个结构体就通过。`atk_checker_gaps` 里另有一条：动机是变元、递归子的级是层函数时，检查器没有把级一起代入，也会误拒。

### 3.4 换一种办法抽查层数

作者的 `new_rank_check` 是新旧两个检查器相比，两边若错在同一处就看不出来。我另写了 `fuzz_sem`：不用任何检查器的层数计算，直接在模型里取样本元素，由编码算出类型与项的真实层数的下界，再与检查器给的层数式比。语境里有自然数、类型变元、有界族、带层函数的族与 (O2) 形的假设。

两个种子共比较 $83{,}767$ 次，检查器给得太低的 $0$ 次，恰好相等的 $70{,}799$ 次。把检查器改松六处（元素低算两层、假设 $a\le b$ 用成 $a+1\le b$、`rk` 的上界减一、`A↾ℓ` 放在 $\ell$、$\Pi$ 的定义域不加一、`Type⟨ℓ⟩` 放在 $\ell$），每一处都被查出来〔精确，fuzz_sem〕。中途有 150 次报警，查明是我给的赋值不满足语境（族无界），改正以后归零。

### 3.5 程序的改动

`terms.py`、`checker.py` 与归档的原检查器的差别逐处读过，“[新]”各处与第 2 节的规则对得上，例外就是第 3.2 节的两处。作者目录里那 19 个归档文件的副本与两个归档目录逐字节相同〔精确，cmp〕。`Nat`、`Eq`、`Exists`、`Nat.add` 检查器不比对，程序说明里写了。

---

## 4. 丙：必须拒绝的例子

### 4.1 命题 4.1 可以不用引理 8.2

note 的证明借用引理 8.2，那条在判据里是概要，再用哥德尔第二不完备定理。推理没有错，但可以换成一条完整的、更短的证明〔自己推导〕：

> **命题 4.1′（在 ZFC 中）.** $\mathrm L^{\sharp\mathrm v}$ 不接受含 `Tow` 的闭项的环境，无论怎样标注。

证明。照判据第 4 节取解释。由第 2 节的逐条验证，闭项 `Tow` 的值是真的 `Tow`。$B$ 的级是常数或闭的层函数，所以 $\llbracket B\rrbracket\in\mathbf V_{\omega+n}$，$n\ge1$ 是某个固定的数，$|B|\le|\mathbf V_{\omega+n-1}|=\beth_{\omega+n-1}$。设 $L_k$ 是第 $k$ 层。$|N_j|=\beth_j$，所以 $|L_0|=|\Sigma j,N_j|=\beth_\omega$。`Tow` 说每个谓词 $p$ 对应 $L_{k+1}$ 里一个 $c_p$，而 $p\,b\leftrightarrow E\,b\,c_p$，所以不同的 $p$ 给出不同的 $c_p$，$|L_{k+1}|\ge2^{|L_k|}$。于是 $|L_k|\ge\beth_{\omega+k}$，$|B|\ge\beth_{\omega+\omega}$，矛盾。∎

它只依赖规则的可靠性，不依赖概要引理、定理 M1 或哥德尔定理，也不必假设 $\mathcal T$ 相容。note 的版本有它自己的用处：它对任何可靠的判据都说得通，不只对 $\mathrm L^{\sharp\mathrm v}$。

判据说 (a)、(b)、(CU)、(c1) 至 (c3)、(c5) 都给出 `Tow`，那些推导我只读了，没有逐条重算。其实不必经过它们：一份标注里的常数级都不超过某个 $\omega+n_0$，层函数只取有限值，所以对每个例子可以直接指出证明里假的那一句〔自己推导〕。

| 例 | 对任何标法都假的一句 |
| --- | --- |
| (a)、(c2) | $M_k$ 的势是 $\beth_{\omega+k}$，$k>n_0$ 时它不在 $\mathbf V_{\omega+n_0}$ 中；起点若标层函数，$M_0$ 就已经不在 $\mathbf V_\omega$ 中 |
| (b) | 每个 $F^{[k]}M_0$ 都嵌进 $B$，所以 $B$ 的势不小于 $\beth_{\omega+\omega}$ |
| (CU) | 从 $\mathbb N$ 的代码出发，用两种封闭性得到的代码，$\mathrm{El}$ 值的势遍及一切 $\beth_{\omega+k}$，不能都在同一个 $\mathbf V_{\omega+n_0}$ 中 |
| (c1) | $T_n$ 的载体的势不小于 $\beth_{\omega+n}$，理由同 (a) |
| (c3) | “`beth` 严格增”。若它成立，$\alpha>0$ 处的值都不是默认值 $0$，上确界都是真的，所以 $\mathtt{beth}(\omega+k)=\beth_{\omega+k}$；$k>n_0$ 时没有势这么大的类型在 $\mathbf V_{\omega+n_0}$ 中 |
| (c4) | 在广义连续统假设成立的模型里，$\mathbf V_{\omega+n}$ 中只有可数多个不同的基数，所以取 $\sigma=\mathbb N$ 就有到 $\mathrm{Card}\langle g\rangle$ 的满射 $f$，它满足证明里的假设。$g$ 是后继时 $s=\sum_xf(x)$ 不小于 $\beth_{g-1}$，$2^s$ 的类型不在 $\mathbf V_g$ 中；$g=\omega$ 时 $s$ 不小于 $\beth_\omega$，它自己的类型不在 $\mathbf V_\omega$ 中 |
| (c5) | 取 $r$ 为 $\omega\cdot2$ 上的序，$F(\omega+k)$ 的势不小于 $\beth_{\omega+k}$ |

(c4) 一行相对于 $\mathrm{Con}(\mathrm{ZFC})$，其余各行在 ZFC 中。可推导的判断在每个模型里都真，所以这些标法都推不出来。

### 4.2 “直接的理由”一栏

逐行核对，没有问题〔自己推导〕。其中 (c3) “代表类型由选择取出，层数没有界”我也查过：同一个基数的等价类里有任意高的有限层的类型，`Quot.out` 取哪一个规则不知道。24 行、657 种标法的程序我重跑过，结果相同〔精确，new_reject〕。

### 4.3 十三种放宽

$N_k\in\mathbf V_{k+1}\setminus\mathbf V_k$：$|N_k|=\beth_k$，而 $\mathbf V_k$（$k\ge1$）的元素的势至多 $\beth_{k-1}$。成立〔自己推导〕。

十三种我都另给了不经过程序的理由〔自己推导〕：

| 放宽 | 为什么假 |
| --- | --- |
| sup-keep | $\Sigma n,N_n\notin\mathbf V_\omega$ |
| rk-any | $M_0\notin\mathbf V_\omega$，没有有限的层数 |
| res-any、res-sub | 函数 $N$ 不在 $\mathbf V_\omega$ 中，虽然每个 $N_n$ 都在 |
| hyp-weak | 取 $m=n$，得 $n<n$；$\mathbf V_2\not\subseteq\mathbf V_1$ |
| elt-off | $T=\mathbf V_{k-1}\in\mathbf V_k$，$t=\mathbf V_{k-2}\in T$，但 $t\notin\mathbf V_{k-2}$ |
| conv-lv | $\mathbf V_1\ne\mathbf V_2$ |
| pi-free | 康托尔定理 |
| proj-any | 只有一个字段 $X$ 的结构体，递归子取 $X\mapsto(X\to\mathrm{Prop})$，值比原来的元素高一层 |
| nat-prop | `Nat` 在 `Prop` 里时证明无关给出 $0\equiv1$ |
| std-Exists、std-Eq、std-Nat.add | 见证可以不带、什么都相等、或加法恒为零时，$1\le0$ 有闭证明，(O2) 就给出 $\mathbf V_2\subseteq\mathbf V_1$ |

十三个环境的构造我都读了，每个都含 `N`、`M₀`、`M`、`B`。重跑结果 0 条不符〔精确，new_broken〕。要注意“规则取到等号”只对试过的这十三种说，不是说每条规则都最优。

---

## 5. 丁：四处热点

### 5.1 命题 5.1

证明对：$\ell(n)\ge\ell(n+1)+2$ 是无穷下降。标题与 `result.md` 说“四处都帮不上”，也说得通，但漏了一句说明：热点 3、4 是一个结构体与一条实例，自己没有归纳，圈合在下游。两条 `HasCoveringPoints` 都由 `IsAffinelyCovered.devissage_bijective`（`TestCover.lean` 106–126）使用，热点 3 另由 `isAcyclicAt_perfectTilt`（`AlmostAcyclic.lean` 53–69）使用，这两处都对次数归纳〔读源码〕。宜补上归纳在哪里。

### 5.2 骨架与源码

我把 `Lib/` 的 579 个文件导出来，对着读了各处引用的行〔读源码〕。`descent` 与 `VDescent.lean` 138–158、224–267 相符，`atlas_full` 与 `ContinuityAtlas.lean` 109–134 相符，`hot4` 与 `LerayHirschBasis.lean` 93–97 相符。第 5.5 节的表另外漏了三处：

| 漏掉的差别 | 有没有影响 |
| --- | --- |
| 热点 3：`TestCover.lean` 73–85 的理想取在**解的多项式环** $P=$ `MvPolynomial (SolutionName B) B` 上，不在 $B$ 上；归档的 `hot3` 也省去了 | 没有。界多一个常数，仍与指标无关。但第 5.2 节的表因此写错了，见第 7 节 E1 |
| 热点 1：源码的包络是**自函子**，带自然变换 $\theta:\mathbb 1\to E$；带层变元的骨架里 $E$ 从低层到高层，没有 $\theta$ | 写成真实的副本时，$\mathbb 1$ 要换成两层之间的包含函子。类型层没有变化 |
| 热点 1：`Rep(D_j,a,b)` 省去了点 $g:h_a\to Y$ | 没有。取定 $g=q$，论证照搬 |

### 5.3 第 5.1 至 5.3 节

- 第 5.1 节的逐行表：核对过，含三张图、赋值环是商的子代数（`VDescent.lean` 163–181）、归纳假设用在 $B_0$（255）、极大元引理用在 $E$ 与 $B$ 两处（257、258）、`hy` 用在造出的 $c$ 上（263–265）。“两层不能省”重推无误〔自己推导〕。库里 `Localization` 等的代价凭记忆，与 note 相同。
- 造测试环的五处：都找到了，都给出有界族〔读源码〕。这是按文字搜的，只靠推断类型的匿名构造子可能漏掉。
- “只标级不行”的三种情形、“不能给两处各用一份不同标注”、第 5.3 节：重推与核对无误。

### 5.4 命题 5.2，逐步

对骨架成立〔自己推导〕。要点：
- **赋值合法。** $C=\mathbf V_g$，$T\in C$，$\mathrm{PF}=\mathcal P(C\times C)\in\mathbf V_{g+2}$。`covRep` 分三种情形：$r=D_F$、$\varnothing\notin e$ 时 $b=F(a)$，$b\times e=(F\times e)(a)$；$\varnothing\in e$ 或 $r$ 不是函数图时右边是 $D_0=C\times C$，恒成立。
- **(甲)。** 设 $E_0(B)\in\mathbf V_k$。它的元素 $G=(o\mapsto q\mapsto f\mapsto f(x))$ 含一切 $\langle\mathrm{some}\,*,\langle q,\langle f,y\rangle\rangle\rangle$，$q$ 跑遍 $B$ 上无限多个谓词，所以 $G$ 无限，$k\ge2$，$q\in\mathbf V_{k-2}$。恒真的 $q$ 也无限，所以 $k\ge3$，$B\subseteq\mathbf V_{k-3}$，$\operatorname{rk}B\le k-2$。用到的 $E_0$ 就是 `toys_core.py` 79–81 行的 `env_set`。
- **(乙)** 见第 1.5 节。**(丙)** 两个方向分别来自 (R-I) 与 (E-Proj)。
- **第 2 条**是无穷下降；**第 1 条**在 $\omega$ 处取 $F_j(T)=\mathbf V_j$，在 $\omega+i$ 处取 $\mathbf V_{\omega+i-1}$，都对。
- **第 3 条的证明对，但概括它的那句话字面为假**，见第 7 节 E3。

第 3 条旁边可以添一条更短的：归纳步第一次就取 $e=\mathbf V_0\ni\varnothing$，$\mathrm{cov}(D_F,e)=D_0$，(1) 直接给出 $H(n+1,F)\Rightarrow\operatorname{rk}F(T)\le\ell(J,n,D_0,*,T)$。右边与 $F$ 无关，所以从次数 $1$ 起，假设就只容得下层数不超过一个固定数的见证，不必造 $F_1,F_2,\dots$ 这条链。note 的说法管高次数，这一条管每个次数，两条互不包含。

note 的〔未核〕说明（真实的包络还有别的性质）对第 1、2 条可以补上〔自己推导，概要〕：把 $E_0(B)$ 换成同构的副本，非零元素都取成恰好需要的那么高，环结构、自然性与延拓性质随同构搬过去。第 3 条的强化版对真实源码只有想法，没有核对。

命题把站点的级 $g$ 固定，与源码相符：$Y,J,T,q,r$ 在归纳之外（`ContinuityAtlas.lean` 106–108，`induction' n generalizing D`）。

### 5.5 第 5.4.2 节

- 逐行的层数表与 $v'=v+(m+1)w+s+3$：核对无误〔自己推导〕。
- `IsRelAffine.comp` 固定 $v$ 时为假：域扩张的反例重推无误〔自己推导〕。
- “`baseChange`、`of_isIso`、`map` 几条固定 $v$ 时仍然为真”：前两条对，**`map` 错**。见第 7 节 E2。

### 5.6 第 6 节的下游

按文字搜索核对〔读源码〕：极大元引理只在 `VDescent.lean` 241 用；`isCover_of_points` 只在 `AlmostAcyclic.lean` 67；包络引理在 `ContinuityAtlas.lean` 112 与 `LerayHirschBasis.lean` 94；连续性在 `ProperFunctors.lean` 94、`ValuativeDensity.lean` 542 与 545 等处。`IsCohomContinuous` 的各个下游能不能给出公共的 $v$，note 标了〔未核〕，我也没有核。

---

## 6. 戊：措辞

| 哪一句 | 问题 | 建议 |
| --- | --- | --- |
| note 第 0 节第 4 条：“热点 1 确实标不出来，但只差一个可擦去的层变元”；`result.md` 第 1 节：“热点 1 还要添一个可擦去的层变元”；第 1.4 节：“没有地方写‘这一族有公共的界’”；第 5.4.1 节：“所以没有可用的标法” | 只对“证明文字不改”成立；公共界有地方写，就是 $L(D)$ | 第 1.5 节末的写法 |
| note 第 0 节的表：“2 连同 `hy` 与测试环，即整个 `isCover_of_points`”，通过 | 读起来像整条引理的源码通过了。实际是骨架，覆盖 138–158、224–267 行，中间的引理与库引理是假设 | 改成“`isCover_of_points` 的骨架” |
| `result.md` 第 1.3 节：对一切标法拒绝，“相对于判据引理 8.2（概要）与哥德尔定理” | 不必 | 换用第 4.1 节的证明，去掉这两个前提 |
| 命题 5.1 的标题与 `result.md`：“四处都帮不上” | 热点 3、4 自己没有归纳，没有说明是哪一处的归纳 | 第 5.1 节 |
| note 第 4.3 节与 `result.md`：“规则取到等号” | 只对十三种放宽说 | 加“就试过的十三种而言” |

**`result.md` 第 5 节的三条建议。**
1. 判据第 7.2 节添 (X5)：合适，连同第 7 节的改正。另有两处要跟着改。判据第 2.4 节标准声明条件的第 1 条要多列一处，即层函数与 (O2) 用到的 `Nat`、`Nat.add`、`Eq`、`Exists`，也就是 note 第 2.8 节第 6 条。判据第 7.3 节列着真实检查器要自己做的六项，其中第 3 项宜点名两件事：层函数的系数要查是自然数；限制类型里面先查类型再归约。
2. 判据第 2.3 节第 1 条另许“添可擦去的层变元”，理由是“热点 1 需要它”：理由要改，而且光添这一条还不够。照 note 自己的说法，`IsRelAffine.comp` 要换证明，擦掉层变元以后不是原来的文字，仍不满足第 1 条。（E2 的 `map` 至少要改陈述。）实际要许可的是“个别引理换一个证明”。判据第 7.1 节末已经说定理 S 不管改写是什么，所以可靠性不受影响；受影响的只是“这还是不是那一份冻结的证明”，应当写明。
3. 更新复核的粗看，`toys_core.py` 的 `hot1` 换成照源码写的骨架：合适。

---

## 7. 错误与歧义清单

E 是写错的，O 是说多了的，P 是程序的，W 是含糊的。没有一条改变三条主张。

| 号 | 位置 | 内容 | 影响 | 改法 |
| --- | --- | --- | --- | --- |
| E1 | note 第 5.2 节的表，第 420 行 | `TestCover.lean` 73–85 的指标写成 $B$ 的理想，胞腔写成 $B/q$，界写成 $\mathrm{rk}\,B$。源码是 $P=$ `MvPolynomial (SolutionName B) B` 的理想与 $P/q$，界是 $\max(3,\mathrm{rk}\,B)+2$（指标 $+3$，乘积环 $+4$）。摸底与复核都写对了，是转抄时错的 | 事实错误；族仍有与指标无关的界，结论不变 | 改这一行，并在第 5.5 节的表里添上 |
| E2 | note 第 5.4.2 节末，第 509 行 | 说 `map` 固定 $v$ 时仍为真。`map` 说 $h_C\to h_B$ 相对仿射（$B\to C$ 是环映射）。取 $B=K$ 是域，沿恒等拉回得 $C$，$C$ 可以任意大，所以固定 $v$ 时为假，要 $v\ge\mathrm{rk}\,C$ 加常数。它就用在热点 1 自己的第 134 行，另见第 99 行与 `ValuativeDensity.lean` 564 | 要重证或改陈述的引理至少两条，不是一条。骨架把这笔代价记在 $\mathrm{rk}\,E(B_j)$ 上，所以“通过”不变；第 0 节的“至少一条”也仍对 | 改成“`baseChange`、`of_isIso` 仍为真；`map` 的代价是 $\mathrm{rk}\,C$ 加常数，也要改陈述” |
| E3 | note 第 5.4.1 节，命题 5.2 第 3 条 | “$J$ 只有一点、$T$ 上见证无限的系统都不满足写下的假设”，字面为假。$D_0$ 就满足；$r=\{\langle a,b\rangle:b\text{ 无限}\}$ 的见证全都无限，也满足。证明用的是见证唯一 | 只是陈述；源码里表示对象在同构下唯一 | 改成“$D_*=D_F$（见证唯一）且 $F(T)$ 无限的系统” |
| O1 | 第 6 节第一行所列各处 | “没有可用的标法”“只差层变元” | 结论的必要性部分 | 第 1.5 节末 |
| P1 | `checker.py` 的 `level`，`terms.py` 的 `L` | 不查系数的符号 | 检查器会接受 `Tow` 的数据；作者的结果没有用到 | 第 3.2 节 |
| P2 | `checker.py` 的 `whnf`、`typed` | `Res` 里面不查类型 | 接受没有类型的项；没有找到害处 | 第 3.2 节 |
| W1 | note 第 2.1 节 | $\varepsilon-1$ 在有 $c_i=0$ 时不是层函数，因为规定了 $c_i\in\mathbb N$。例如 $\max(1,n-1)$，(E-Elt) 会造出它 | 语义没有问题 | 写明：$\max(1,\cdot)$ 里许可 $c_i=-1$，$k_{ij}$ 始终是自然数 |
| W2 | note 第 2.5 节 (E-Mk) | “没有递归字段”没有说嵌套的字段算不算 | 两种读法下结论都真：嵌套字段的值也在同一个 $\mathbf V_m$ 里〔自己推导〕 | 添一句 |
| W3 | note 第 2.8 节第 1 条 | 见第 2 节末 | 只是理由 | 换成语义的理由 |
| W4 | note 第 4.1 节 | 依赖概要引理 | 等级可以提高 | 第 4.1 节 |
| W5 | note 第 5.5 节的表 | 漏三处差别 | 见第 5.2 节 | 添上 |
| W6 | note 第 2.2 节 (O1) | 要的是理论证明那条不等式，只写了“成立” | 没有缺口，见第 2 节 | 添半句：线性，所以真的就可证 |

---

## 8. 读了什么，没读什么，没核对什么

**读全的：** 说明、结果摘要、判据、摸底、复核，任务说明与讨论记录，作者的 `terms.py`、`checker.py`、`vlib.py`、五个新程序与 `run_all.py`、`run_orig.py`，归档的 `lib.py`、`terms.py`、`checker.py`、`toys_core.py`。

**源码读过的部分：** `VDescent.lean` 1–267，`TestCover.lean` 17–135，`ReductionModP.lean` 17–200，`AlmostAcyclic.lean` 17–78，`LerayHirschBasis.lean` 17–108，`TestEnvelope.lean` 17–80，`ContinuityAtlas.lean` 17–140，`ConnectedComponents.lean` 60–135 与 183–209，`AcyclicTests.lean` 20–60，`ProperFunctors.lean` 24–96，`Defs.lean` 20–150，`ProjectivePointClass.lean` 60–84，`ValuativeDensity.lean` 380–580，`OpenSubfunctors.lean` 60–102，`LocalTerms.lean` 28–45。其余只做文字搜索。

**没读：** 两个归档目录里其余 15 个程序（归档的人已重跑整套），作者的运行记录，`HodgeSite.lean`（它的结构体也有 `Index` 字段，与这里无关）。

**没核对：**
- Lean 核与 Mathlib 的事实，全部凭记忆。“规则可靠”是对写出的演算说的。
- 判据的定理 5.1、定理 S、定理 C、定理 M1 本身。前两条这里当作已知，只查新规则接得上。
- `IsCohomContinuous` 的下游能不能给出公共的 $v$。
- 三张图、`exists_cell_over` 的精确代价；更长的塔（第 3.6 节，note 标了概要）。
- 整套 `run_all.py` 我没有重跑，归档的人报告 35 项、0 项不符。我单独重跑了 `new_tests`（93 条）、`new_broken`（13 种）、`new_reject`（24 行）、`new_rank_check`（11 项）、`hotspots`（48 行），都是 0 条不符。

---

## 9. 程序

都在 `rh-sentence-level-functions-check/review/`，只用标准库，不写文件，不联网，一次一个进程。末行 `RESULT: as stated` 或 `RESULT: FAILED`。复核时存下的输出没有归档。

| 程序 | 内容 | 结果 |
| --- | --- | --- |
| `atk_neg.py` | 负系数：原样与补过的检查器各 7 条 | as stated |
| `atk_checker_gaps.py` | `Res` 里面不查类型：原样与补过各 7 条；递归子与归纳类型的级另记 6 条现象 | as stated |
| `atk_inter.py` | 71 条环境，手工判定与检查器相比 | as stated；多收 0，误拒 7 |
| `fuzz_sem.py [条数] [种子]` | 用模型里的集合核对层数；六处改松的对照 | 种子 200、7 都 as stated；共 $83{,}767$ 次，0 次过低 |
| `level_by_choice.py` | 热点 1 不添层变元的证书，与该失败的对照 | 16 项，as stated |
| `with_fix.py [--fix] <程序>`（归档以后是 `count_fix_hits.py <程序>`） | 在补过两处的检查器上重跑作者的程序 | 四个程序输出逐字节相同 |

复核时这些程序用的是作者的程序目录的一份没有改动的副本。

---

## 10. 归档时的处理

**意见逐条怎样处理。** 说明里改过或补上的地方都标了“〔按意见改〕”“〔按意见补〕”。

| 号 | 处理 |
| --- | --- |
| E1 | 说明第 5.2 节的表改了那一行，表前添一句交代，第 5.5 节的表添了一行。归档时对着源码看过：`exists_isSolutionClosed` 给出的同态从 `MvPolynomial (SolutionName B) B` 出发（`TestEnvelope.lean` 48），`TestCover.lean` 75 用的就是它 |
| E2 | 说明第 5.4.2 节末改成两条引理，`map` 另起一句；第 0 节的表同步改成“至少有两条”。归档时看过源码，`.map` 确实用在 `ContinuityAtlas.lean` 99 与 134；反例也重推过：$B=K$ 是域、$a=K$ 时拉回是 $K\otimes_KC=C$ |
| E3 | 命题 5.2 第 3 条与它后面的解释都添了“见证唯一”；意见第 5.4 节那条更短的结论也添在证明里，归档时重推过 |
| O1 | 说明第 0 节的表、表后的一段、第 5.4.1 节末“所以没有可用的标法”都改成“证明文字不改时”；另添第 5.4.3 节写不添层变元的那份证书 |
| P1、P2 | 检查器补上，见下 |
| W1、W2、W6 | 说明第 2.1、2.5、2.2 节各添一句 |
| W3 | 说明第 2.8 节第 1 条换成语义的理由 |
| W4 | 说明第 4.1 节保留原证明，另添只数势的证明；第 0 节同步。归档时重推过这条证明 |
| W5 | 说明第 5.5 节的表添三行 |
| 第 6 节的措辞 | “整个 `isCover_of_points`”改成“`isCover_of_points` 的骨架”；命题 5.1 后面添了热点 3、4 的归纳在哪里；第 4.3 节添“只对试过的十三种说” |
| 第 1.1、2 节的建议 | 说明第 3.2 节添“各判断都只对满足语境的赋值读”，第 2.2 节添“(O2) 的证明项不限于变元”，第 2.4 节添“归纳类型块的级仍取常数” |
| 第 6 节末对判据的三条建议 | 没有在这次归档里做。判据那份说明只在第 12.2 节末添了一段指向本文与说明的补记；三条建议在那次归档里没有改进去（后来已改，见判据说明第 2.3、2.4、7.2、7.3 节标“归档后补”的地方），要改的是：第 7.2 节添一条规则，第 2.4 节标准声明条件多列 `Nat`、`Nat.add`、`Eq`、`Exists` 一处，第 7.3 节点名“层函数的系数是自然数”与“限制类型里面先查类型”，第 2.3 节第 1 条写明许可的是“个别引理换一个证明” |

**归档的人自己核对了什么。** 复核期间：(O2) 与 $\equiv$ 只对满足语境的赋值成立这一条；(R-I) 与判据引理 4.2 在层数式含 $[\varepsilon]$ 时那一步；$\mathbf V_k$（$k$ 是变元）、$\operatorname{rk}$ 与 $\llbracket A\rrbracket\cap\mathbf V_e$ 没有超出判据第 5.5 节的层数。归档时：把说明与本文各读了一遍；用作者没有改动过的检查器重现了漏洞一（`Tow` 的数据在 `Type⟨1⟩` 里被接受），补上以后被拒绝；重推了命题 4.1 的第二种证明、命题 5.2 第 3 条旁边那条更短的结论、`map` 的反例、第 5.4.3 节的四步推理；对着源码看了 E1 与 E2 引用的几行。没有重推的：(E-*)、(B-*) 各条的逐条验证与命题 5.2 的 (甲)(乙)(丙)，这些只有作者与本文作者两个人推过；判据的定理 5.1、定理 S、定理 C、定理 M1 没有人在这里重推。

**程序的改动。**
- 作者的目录里原有一份两个归档目录的副本，共 19 个文件，与归档逐字节相同。归档时不再存这份副本，程序改为直接读 `rh-sentence-lean-fragment-criterion-check/` 与 `rh-sentence-frozen-proof-level-survey-check/`；`lib.py` 也取前一个目录的。`run_all.py` 因此少了“`lib.py` 与归档逐字节相同”那一项，共 34 项。
- 检查器照第 3.2 节补了两处，标“[补]”，各有一个开关，默认打开：`NAT_COEFFICIENTS`（层函数的系数必须是自然数）、`TYPED_INSIDE_RES`（限制类型里面的项先查类型再归约）。
- `atk_neg.py`、`atk_checker_gaps.py` 原来临时换掉检查器的一个方法来演示改法；现在检查器已经补上，这两个程序改为先把开关关掉、重现补之前的行为，再打开。各条环境与预期没有改。
- `with_fix.py` 原来临时补上两处再运行作者的程序；现在改名 `count_fix_hits.py`，只留计数。
- 其余程序只改了找检查器的路径与注释里指向说明的写法。

**归档时的重跑。** 按归档的布局重跑，每次一个进程：`atk_neg.py`、`atk_checker_gaps.py`、`atk_inter.py`（71 条环境）、`level_by_choice.py`（16 项，约 20 秒）、`fuzz_sem.py`（不带参数一次，带参数 `12000 7` 一次，各约两分钟）都以 `RESULT: as stated` 结束，退出码都是 $0$；`fuzz_sem.py` 两次在补过的检查器上核对 $36051$ 与 $47716$ 次，过低的 $0$ 次，恰好相等的 $30598$ 与 $40201$ 次，与第 3.1 节的数相同。作者的五个新程序（`new_tests.py`、`new_reject.py`、`new_broken.py`、`new_rank_check.py`、`hotspots.py`）在补过的检查器上的输出，与在作者没有改动过的检查器上的输出逐字节相同。`count_fix_hits.py` 在其中四个上数到：算层函数 $371$、$31907$、$232$、$39975$ 次，负系数 $0$ 次；查到限制类型 $74$、$78$、$32$、$14958$ 次。`run_all.py` 全部 34 项，0 项与期望不符，约六分钟。机器同时在跑别的任务，时间偏长。运行前后各程序的摘要相同，没有留下缓存目录。

**仍然没有做的。** 没有在 Lean 里试过任何一处；说明第 8 节列的各项照旧。`IsCohomContinuous` 的下游能不能给出公共的界，说明与本文都没有核。
