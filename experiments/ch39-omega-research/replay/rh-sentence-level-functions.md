# 让级依赖变元：规则、可靠性与四处热点的重判

类型层判据给证明里每一处 `Type` 指定一个层。原来的层是写死的：一个数，或 $\omega+j$。本文让层可以是语境中变元的函数，证明这样放宽以后判据仍然可靠，再用它重判冻结的 RH 与 GRH 证明里四处标不出层数的地方。

**依据**，都只读，没有改动：
- **判据**：`rh-sentence-lean-fragment-criterion.md`。记号、规则名、引理号照用，下文写“判据第几节”。
- **摸底**与**复核**：`rh-sentence-frozen-proof-level-survey.md`、`rh-sentence-frozen-proof-level-survey-review.md`。
- **证明源码**：上游仓库提交 `5b9c2464e7a1cfcb9c92fb569ba213d67bc074ff`，目录 `D5/S3/Zeros/GRH/Lib/`。下文只写文件名与行号。

没有运行 Lean，没有打开 Mathlib 或任何文献。

本文由一位作者写成。第二位读者以找错为目的把规则与可靠性逐条重推，另写程序攻击规则与检查器，并对着源码核对了四处热点的骨架。三条主张（规则可靠；必须拒绝的例子仍然拒绝；四处热点在骨架上都有解）都成立，没有找到写出的规则的漏洞。找到的是：玩具检查器的两处漏洞（已补上，本文的结果都没有用到它们）、两处写错的事实、一句照字面为假的话与几处措辞。意见全文与归档时的处理见[复核意见](rh-sentence-level-functions-review.md)，下文写“意见第几节”，以免与上面摸底的那份复核相混；按意见改过或补上的地方用“〔按意见改〕”“〔按意见补〕”标出。

**证据标注。**〔推导〕：自己推导，步骤写出。〔概要〕：只写了构造与关键步骤。〔精确：程序名〕：`rh-sentence-level-functions-check/` 里的程序用整数或符号计算核对。〔读源码〕：读了上面那个提交的文本。〔凭记忆〕：Lean、Mathlib 或标准数学事实，集中列在第 7 节。〔未核〕：没有检查。全文没有浮点计算。

---

## 0. 结论

**1. 规则（第 2 节）。** 加进来三样东西：
- **层函数** `Type⟨ℓ⟩`：$\ell$ 是若干个线性式的最大值，线性式里可以有任意 `Nat` 项。例如 $N_n:\mathrm{Type}\langle n+1\rangle$。
- **层数** `rk t`：层数有限的项 $t$ 自己的层数，是一个 `Nat` 项，只许写在级里。例如 $(X\to\mathrm{Prop}):\mathrm{Type}\langle\mathrm{rk}\,X+1\rangle$。
- **限制类型** `A↾ℓ` 与 `A↾ω`：$A$ 中层数不超过 $\ell$（或层数有限）的元素。`(J → Type⟨ω⟩)↾ω` 读作“有某个公共有限界的族”。

原有的规则一条不动。“从 $X$ 出发迭代有限代价的步骤，层数小于 $X$ 之后的下一个极限”是推论（第 2.7 节），不用另立。

**2. 可靠（第 3 节）。** 定理 S 对扩充后的演算逐字成立，所用的理论、$n'=n+6$、选择的用量都不变。没有用到收集或替换。〔推导〕，相对于判据的定理 5.1 与定理 S；那两条在判据里是完整推导，前提是凭记忆写出的核语言描述。规则有六条附加条件（第 2.8 节）。

**3. 必须拒绝的例子仍然拒绝（第 4 节）。** 判据第 8.3 至 8.5 节的例子 (a)、(b)、(c1) 至 (c5) 对一切标法都被拒绝〔推导；第 4.1 节另有意见给出的只数势的证明，不依赖判据引理 8.2 的概要〕；程序另试了 657 种标法与对照，结果相符〔精确：new_reject〕。把一条新规则或一个附加条件放宽一点，试了十三种，每一种都接受一个造出 `Tow` 的环境〔精确：new_broken〕。`Tow` 是判据第 8.2 节的禁物：在 $\Sigma j,N_j$ 之上再叠一条自然数长的幂的塔，并有一个类型装下全部各层；有了它，普通的归纳就证出 $\mathrm{Con}(\mathcal T)$。

**4. 四处热点（第 5 节）。**“通过”指照源码写的骨架有证书，并且玩具检查器接受；“不行”也是对骨架说的。两者都不是对真实源码的检查。

| 热点 | 只标级（层函数与 `rk`） | 再许写 `A↾e`（仍是纯标注） | 再许添可擦去的层变元 `∀ v` |
| --- | --- | --- | --- |
| 2：`exists_maximal_tensorPush_ne_zero` 配对次数的归纳 | 环写成裸类型时通过；打包的环要用下一列 | 通过 | 通过 |
| 2 连同 `hy` 与测试环，即 `isCover_of_points` 的骨架〔按意见改〕 | 不行，卡在热点 3 | 通过 | 通过 |
| 3：`PadicTest` 与 `TestCover` | 不行（有证明） | 通过 | 通过 |
| 4：`TestOver.hasCoveringPoints` | 不行（有证明） | 通过 | 通过 |
| 1：`IsCohomContinuous.of_atlas` | 不行（有证明） | 证明文字不改时不行（有证明）；陈述只加标注、证明里插恒等的一步时通过，见第 5.4.3 节〔按意见改〕 | 通过；真实源码里至少有两条引理要重证或改陈述〔按意见改〕 |

复核第 6 节末粗看说：热点 2 也许能照原样通过，热点 1、3 不行。热点 2 属实。热点 3 不必改定义，把族标成有界族就行；第四处同理，也不必像复核第 7.1 节说的那样另证一条引理。热点 1 在证明文字不改时确实标不出来。缺的是对 $j$ 公共的界，补上它有两种办法：添一个可擦去的层变元（第 5.4.2 节）；或者用选择定义的层函数，陈述只加标注，证明里插恒等的一步（第 5.4.3 节）〔按意见改〕。

**5. 代价（第 6 节）。** 站点要取在极限级 $\omega$，陈述变成“对每个层数有限的环”。得到的对象高两层，只能交给同样量在 $\omega$ 级的归纳假设。站点对无界的可数族不再封闭，库里“有一切小余极限”的实例要换成有界族的版本。

**一个具体的例子。** 热点 2 的引理从环 $a$ 造出环 $B$，$B$ 比 $a$ 高两层，然后归纳假设用在 $B$ 上。固定层时，要求 $B$ 与 $a$ 同层，约束成环，无解。原来的规则在级 $\omega$ 处也不行：链的上界是乘积 $\prod_tB_t$，规则只知道每个 $B_t$ 层数有限，不知道有公共的界，就把乘积放到 $\omega+2$。现在把引理里的 $B$ 标成 `Type⟨rk a + 2⟩`。这个界与 $t$ 无关，乘积的层数仍不超过 $\mathrm{rk}\,a+2$。归纳假设对一切层数有限的环成立，所以 $B$ 比 $a$ 高两层没有关系。

---

## 1. 现有规则做到哪一步，差在哪里

### 1.1 已经能做到的

判据的 (T-S$\omega$) 说，$T:\mathrm{Type}\langle\omega\rangle$ 当且仅当 $T$ 的层数有限，不要求有公共的界。所以在两座塔里：
- $\forall X{:}\mathrm{Type}\langle\omega\rangle,P\,X$ 已经是“对每个有限层的对象”。
- 从 $X:\mathrm{Type}\langle\omega\rangle$ 出发，动机取 `fun _ => Type⟨ω⟩`，迭代任意有限代价的步骤都通过；每一步都小于极限 $\omega$。
- 解释里 $\mathbf V_k$ 的 $k$ 本来就是变元（判据第 1.3 节），$\phi(X)$ 的语义就是“有一个只依赖 $X$ 的数 $k$，值在 $\mathbf V_k$ 中”（判据第 5.1 节）。

所以 (I) 的那句话，即“层数小于 $X$ 之后的下一个极限”，在两座塔里已经有了。〔推导〕

### 1.2 差的三种信息

| 缺的信息 | 现有规则怎样误拒 | 用什么补 |
| --- | --- | --- |
| 增量：$N_n$ 的层数恰是 $n+1$ | $\phi(\{n\})$ 只说有限，对 $m<n$ 取上界就跳到 $\omega$。$V_n=\Sigma_{m<n}(V_m\to\mathrm{Prop})$ 被误拒（判据第 7.2 节 (X3)） | 层函数 |
| 界与指标无关：每个 $B_t$ 的层数不超过 $\mathrm{rk}\,a+2$ | $B_t\lhd\phi(\{B,t\})$，对 $t$ 取上界得 $\omega$，乘积落到 $\omega+2$ | `rk` |
| 有公共的界，但不说是多少 | $J\to\mathrm{Type}\langle\omega\rangle$ 允许无界的族，$J\to\mathrm{Type}\langle k\rangle$ 把界定死，中间没有写法 | 限制类型 |

热点 2 缺第二种，热点 3、4 缺第三种，热点 1 缺的是陈述里的一个公共界（第 5.4 节）。

### 1.3 更长的塔

判据第 12 节的 $\phi_\lambda(X)$ 同样只记“小于 $\lambda$”，不记增量，也不记公共的界，所以缺的是同样三种信息。两座塔的情形本文写全；更长的塔只写到概要（第 3.6 节）。

---

## 2. 规则

扩充后的演算记为 $\mathrm L^{\sharp\mathrm v}$。它含 $\mathrm L^\sharp$ 的全部规则，只多出本节的规则。$\Gamma$ 是语境。

### 2.1 层函数

$$\varepsilon=\max_{1\le i\le r}\Big(c_i+\sum_jk_{ij}\,\tau_{ij}\Big),\qquad c_i,k_{ij}\in\mathbb N,\quad\Gamma\vdash\tau_{ij}:\mathrm{Nat}.$$

$\tau_{ij}$ 是任意 `Nat` 项，也可以是第 2.4 节的 `rk t`。所以 $\ell(n)=\ell_0+2n$、$2^n$ 都是层函数，只是后者比较起来要靠证明。常数 $k$ 是没有变元的层函数。$\mathrm{FV}(\varepsilon)$ 与 $\varepsilon[a/x]$ 照各 $\tau_{ij}$ 算；项的自由变元包括标注里的变元。$\varepsilon+1$、$\varepsilon-1$ 指各 $c_i$ 加一、减一；$\varepsilon-1$ 只在 $\max(1,\varepsilon-1)$ 里出现；这时个别 $c_i$ 可以是 $-1$，例如 (E-Elt) 造出的 $\max(1,n-1)$，系数 $k_{ij}$ 始终是自然数〔按意见补〕。

**层函数只取有限值。** 没有 $\omega+\tau$ 这种写法。

### 2.2 层函数的次序

$\Gamma\vdash\varepsilon\le\varepsilon'$ 由下面四条生成。
- (O1) **算术**。把各 $\tau$ 当作未知数，按 $\equiv$ 合并相同的，`rk t` 不小于 $1$，其余不小于 $0$；`Nat.zero`、`Nat.succ`、`Nat.add` 读作 $0$、加一、加。对一切取值成立的不等式都算。可靠性在理论内部证，要的是理论证明这条不等式；两边都是系数为数字的线性式的最大值，这样的不等式是普雷斯伯格算术的句子，真的就可证〔凭记忆：这套算术完备〕，所以没有缺口。若许可含变元乘积的式子，这一步不再成立〔按意见补〕。
- (O2) **用证明**。$\Gamma\vdash h:\exists d{:}\mathrm{Nat},\ \mathrm{Nat.add}\ \tau\ d=\tau'$ 推出 $\tau\le\tau'$。$h$ 可以是语境中的变元，所以 $m<n$ 这样的假设能用；$h$ 也可以是别的证明项〔按意见补〕。
- (O3) $t\lhd[\varepsilon]$ 推出 $\mathrm{rk}\,t\le\max(1,\varepsilon)$（$\lhd$ 见第 2.3、2.5 节）。
- (O4) 传递；对 $+$、$\max$、乘以常数单调。

检查器只实现 (O1) 的逐项比较，(O2) 只用语境中的变元。

### 2.3 新的层数式

判据的层数式加上 $[\varepsilon]$，总带着 $\Gamma\vdash1\le\varepsilon$。“有限的层数式”指 $k$、$\phi(X)$、$[\varepsilon]$。
- 次序：$k\le[\varepsilon]$ 当 $k\le\varepsilon$；$[\varepsilon]\le[\varepsilon']$ 当 $\varepsilon\le\varepsilon'$；$[\varepsilon]\le\phi(X)$ 当 $\mathrm{FV}(\varepsilon)\subseteq X$；$[\varepsilon]\le\omega+j$。
- 运算：$[\varepsilon]$ 的后继是 $[\varepsilon+1]$；$\max([\varepsilon],[\varepsilon'])=[\max(\varepsilon,\varepsilon')]$；$\max([\varepsilon],\phi(X))=\phi(\mathrm{FV}(\varepsilon)\cup X)$。$(\cdot)^\sigma$、$(\cdot)^\sharp$ 不改变 $[\varepsilon]$。
- **取上界**：$\sup_x[\varepsilon]:=[\varepsilon]$（$x\notin\mathrm{FV}(\varepsilon)$），否则 $:=\omega$。
- (V-sup) 是一种用法，不是新规则：先用 (R-W) 把 $[\varepsilon]$ 放宽成 $[\varepsilon']$，$\Gamma,x{:}A\vdash\varepsilon\le\varepsilon'$，$x\notin\mathrm{FV}(\varepsilon')$，再取上界，得到 $[\varepsilon']$。要用的假设 $h$ 必须还在语境里，所以要在对 $h$ 取上界以前用。

例。$\Sigma m(h:m<n),N_m$：第三个字段 $N_m\lhd[m+1]$，由 $h$ 得 $m+1\le n$，上界是 $[\max(1,n)]$。没有 $h$ 时跳到 $\omega$，$\Sigma n,N_n\lhd\omega+1$ 照旧。

### 2.4 级依赖变元 (V) 与层数 (K)

| 规则 | 前提 | 结论 |
| --- | --- | --- |
| (V-F) | 各 $\tau_{ij}:\mathrm{Nat}$，$1\le\varepsilon$ | $\mathrm{Type}\langle\varepsilon\rangle$ 是类型 |
| (V-S) | 同上 | $\mathrm{Type}\langle\varepsilon\rangle\lhd[\varepsilon+1]$ |
| (V-E) | $T:\mathrm{Type}\langle\varepsilon\rangle$ | $T\lhd[\varepsilon]$ |
| (V-T) | 类型 $T\lhd e$，$e\le[\varepsilon]$ | $T:\mathrm{Type}\langle\varepsilon\rangle$ |
| (V-≤) | $\varepsilon\le\varepsilon'$，$j\ge0$ | $\mathrm{Type}\langle\varepsilon\rangle\le\mathrm{Type}\langle\varepsilon'\rangle\le\mathrm{Type}\langle\omega+j\rangle$ |
| (V-≡) | $\varepsilon\le\varepsilon'$ 且 $\varepsilon'\le\varepsilon$ | $\mathrm{Type}\langle\varepsilon\rangle\equiv\mathrm{Type}\langle\varepsilon'\rangle$ |
| (K-F) | $t\lhd e$，$e$ 是有限的层数式 | $\mathrm{rk}\,t:\mathrm{Nat}$ |
| (K-E) | 同上 | $t\lhd[\mathrm{rk}\,t]$ |
| (K-≡) | $t\equiv t'$ | $\mathrm{rk}\,t\equiv\mathrm{rk}\,t'$ |

(K-E) 比 (R-E$\omega$) 记得细：$t:\mathrm{Type}\langle\omega\rangle$ 时 $[\mathrm{rk}\,t]\le\phi(\mathrm{FV}(t))$。

`rk` 只写在级里，或写在层变元的实参里（第 2.9 节）。这是为了擦去标注以后得到原来的证明，可靠性不用这一条。

归纳类型与递归子的规则不改。$\mathrm{Type}\langle\varepsilon(n)\rangle$ 的层数有限，所以动机 `fun n => Type⟨ε(n)⟩` 就是一个取值在 $\mathrm{Type}\langle\omega\rangle$ 中的普通的族。公理与 `Quot` 的带级实例仍只取常数级；层数有限的类型都在 $\mathrm{Type}\langle\omega\rangle$ 中，够用。归纳类型块的级也仍取常数，本文没有给“级写成层函数的归纳类型声明”立规则〔按意见补〕。

### 2.5 项的层数 (E)

$\lhd$ 原来只对类型说。现在对任意项 $t$ 说，意思仍是“值在那一层里”。(R-C)、(R-W) 照用。

| 规则 | 前提 | 结论 |
| --- | --- | --- |
| (E-App) | $f\lhd e$ | $f\,a\lhd e$ |
| (E-Lam) | $A\lhd a$；$\Gamma,x{:}A\vdash t\lhd b$ | $\lambda x{:}A.\,t\lhd\max(a,(\sup_xb)^\sigma)$ |
| (E-Mk) | 构造子 $c$ 没有递归字段，不在 $\mathrm{Prop}$ 中；各字段 $y_i\lhd e_i$ | $c\,\vec p\,\vec y\lhd\max(1,e_1,\dots,e_q)$，参数 $\vec p$ 不计 |
| (E-Proj) | $t$ 是不在 $\mathrm{Prop}$ 中的结构体的元素，$t\lhd e$ | $t.i\lhd e$ |
| (E-Elt) | $t:T$ | $T\lhd[\varepsilon]$ 推出 $t\lhd[\max(1,\varepsilon-1)]$；$T\lhd\phi(X)$ 推出 $t\lhd\phi(X)$；$T\lhd\omega+1$ 推出 $t\lhd\phi(\mathrm{FV}(t))$；$T\lhd\omega+j+1$（$j\ge1$）推出 $t\lhd\omega+j$ |
| (E-Pf) | $t$ 是证明 | $t\lhd1$ |

由 (E-Elt)，$T\lhd\omega+1$ 时 $T$ 的元素都可以取 `rk`。例如一切层数有限的环组成的类型在 $\omega+1$，每个环 $b$ 有 $\mathrm{rk}\,b$；由 (E-Proj)，它的载体不超过 $\mathrm{rk}\,b$。

`Quot.mk` 不在 (E-Mk) 里：它的值是等价类的 $\prec$-最小代表，可以比 $a$ 高。它只用 (E-App)、(E-Elt)。

(E-Mk) 的“没有递归字段”没有说嵌套出现算不算。演算不含嵌套归纳类型；两种读法下这条规则都可靠，嵌套字段的值也在同一个 $\mathbf V_m$ 里（意见第 7 节 W2）〔按意见补〕。

### 2.6 限制类型 (B)

$e$ 是层函数 $\varepsilon$（$1\le\varepsilon$）或 $\omega$。$A\restriction e$ 是 $A$ 中层数不超过 $\varepsilon$（或层数有限）的元素。

| 规则 | 前提 | 结论 |
| --- | --- | --- |
| (B-F) | $A$ 有层数 | $A\restriction e$ 是类型；$A:\mathrm{Prop}$ 时 $A\restriction e\equiv A$ |
| (B-R) | $A\lhd a$ | $A\restriction e\lhd a$；另有 $A\restriction\varepsilon\lhd[\varepsilon+1]$，$A\restriction\omega\lhd\omega+1$ |
| (B-I) | $t:A$，$t\lhd e'$；$e'\le[\varepsilon]$，或 $e=\omega$ 而 $e'$ 有限 | $t:A\restriction e$ |
| (B-E) | $t:A\restriction e$ | $t:A$；$t\lhd[\varepsilon]$，或 $t\lhd\phi(\mathrm{FV}(t))$（$e=\omega$） |
| (B-S) | $T\le U$；$T\lhd[\varepsilon+1]$，或 $e=\omega$ 而 $T\lhd\omega+1$ | $T\le U\restriction e$ |
| | $A\le A'$，$e\le e'$ | $A\restriction e\le A'\restriction e'$，$A\restriction e\le A$ |
| (B-≡) | $j\ge0$ | $\mathrm{Type}\langle\omega+j\rangle\restriction\varepsilon\equiv\mathrm{Type}\langle\varepsilon\rangle$；$\mathrm{Type}\langle\omega+j\rangle\restriction\omega\equiv\mathrm{Type}\langle\omega\rangle$；$\mathrm{Type}\langle\varepsilon\rangle\restriction\omega\equiv\mathrm{Type}\langle\varepsilon\rangle$ |

两种常用的写法：
- **有界族** $F:(J\to\mathrm{Type}\langle\omega\rangle)\restriction\omega$。这时 $\mathrm{rk}\,F$ 有意义，(E-App) 给出每个 $F_j\lhd[\mathrm{rk}\,F]$，界与 $j$ 无关，所以 $\Sigma j,F_j$ 与 $\Pi j,F_j$ 的层数仍有限。引入时要证明 $F$ 自己的层数有限；(E-Lam) 要求成员有与 $j$ 无关的界。
- **带界的打包对象** $B:\mathrm{Alg}\restriction\varepsilon$，$\mathrm{Alg}$ 是环的结构体。

### 2.7 迭代规则 (I) 是推论

> **推论 2.1（迭代）.** 设 $X:\mathrm{Type}\langle\omega\rangle$，$c$ 是数字，$\Gamma,m{:}\mathrm{Nat},Y{:}\mathrm{Type}\langle\mathrm{rk}\,X+c\,m\rangle\vdash F:\mathrm{Type}\langle\mathrm{rk}\,X+c\,m+c\rangle$。令 $X_0=X$，$X_{m+1}=F[X_m/Y]$。则 $X_m:\mathrm{Type}\langle\mathrm{rk}\,X+c\,m\rangle$，并且 $\Sigma m,X_m\lhd\omega+1$。

证明。写成 `Nat.rec (motive := fun m => Type⟨rk X + c*m⟩) X (fun m Y => F)`。动机的类型是 $\mathrm{Nat}\to\mathrm{Type}\langle\omega\rangle$，由 (V-S)。起点：$X\lhd[\mathrm{rk}\,X]$，由 (K-E)(V-T)。步骤：$c\,(m+1)=c\,m+c$，由 (O1)。最后 $\sup_m[\mathrm{rk}\,X+c\,m]=\omega$。∎〔推导〕〔精确：new_tests 第五组〕

所以每个 $X_m$ 都小于 $X$ 之后的下一个极限。每步的代价可以随 $m$ 变，把 $c\,m$ 换成相应的 `Nat` 项就行。归纳也不必是对自然数的：$V_x$ 沿任意良基关系递归，只要关系里带着 $\mathrm{ht}\,y<\mathrm{ht}\,x$，就有 $V_x:\mathrm{Type}\langle\mathrm{rk}\,\alpha+\mathrm{ht}\,x+1\rangle$〔精确：new_tests 第四组〕。

> **推论 2.2（对极限层的量词）.** $(\forall k\,\forall X{:}\mathrm{Type}\langle k+1\rangle,P\,X)\leftrightarrow\forall X{:}\mathrm{Type}\langle\omega\rangle,P\,X$。

证明。向右取 $k:=\mathrm{rk}\,X$，用 (K-E)(V-≤)；向左用 (V-≤)。∎〔推导〕〔精确：new_tests 第五组〕

$X:\mathrm{Type}\langle\omega+1\rangle$ 时没有 `rk X`：两座塔里 $\omega+1$ 之后没有下一个极限。这正是例 (a) 要拒绝的地方。

### 2.8 附加条件

| 条件 | 去掉会怎样 |
| --- | --- |
| 1. 层函数只取有限值，没有 $\omega+\tau$ | $n$ 是变元时 $\mathbf V_{\omega+n}$ 不在固定的 $W$ 里，解释里没有它的位置；若再添一条对 $\omega+\tau$ 取上界的规则，$M_n:\mathrm{Type}\langle\omega+n+1\rangle$ 通过，得到 `Tow`〔推导〕〔按意见改〕 |
| 2. `rk` 只给层数有限的项 | 同上，换成 $\mathrm{Type}\langle\mathrm{rk}\,M_0+n\rangle$〔精确：new_broken 的 rk-any〕 |
| 3. 取上界以前要有不含该变元的、已经推出的界 | 接受 `Tow`〔精确：new_broken 的 sup-keep〕 |
| 4. 限制类型的引入要查界 | 接受 `Tow`；这一条就是收集〔精确：new_broken 的 res-any、res-sub〕 |
| 5. 层函数按值比较，等式检查在带标注的项上做 | 接受 `Tow`〔精确：new_broken 的 conv-lv〕 |
| 6. 层函数用到的 `Nat`、`Nat.zero`、`Nat.succ`、`Nat.add` 是判据第 2.4 节清单上的定义，`Nat` 在 `Type` 中；用 (O2) 时 `Eq`、`Exists` 也是。用到的每个带级副本都要比对 | 四个名字只要有一个是假的，就接受 `Tow`：`Nat` 声明在 `Prop` 里；`Nat.add` 恒为零；`Exists` 的构造子不带见证；`Eq` 任何两个都相等〔精确：new_broken 的 nat-prop、std-Nat.add、std-Exists、std-Eq〕 |

不需要的条件：归纳是对自然数的；界是线性的；界是闭的式子。

### 2.9 证书离原来的证明有多远

判据第 2.3 节第 1 条说，$E^\sharp$ 的每条声明是原声明的带级实例。定理 S 不用这一条（判据第 2.3 节末、第 7.1 节末）。现在分两种：
- **纯标注**：把 `Type` 写成 `Type⟨ℓ⟩`，把类型 `A` 写成 `A↾e`。擦掉以后与原文逐字相同。判据允许的带级副本照旧。
- **添层变元**：另许给定义、引理、归纳的动机、结构体添一个 `v : Nat` 与相应的实参，`v` 只出现在级里。把它们一并擦掉，得到原文。

终端定理的陈述里没有层变元，定理 S 要的只是它。第二种改变中间陈述的意思。例如 $\forall v\,\forall J\,\forall D{:}J\to\cdots$ 里，$v$ 对全体 $j$ 是同一个，这比“每个 $j$ 各有一个”要求得多。

---

## 3. 可靠性

### 3.1 陈述

> **定理 V.** 设带级环境 $E^\sharp$ 在 $\mathrm L^{\sharp\mathrm v}$ 中可推导，满足标准声明条件与第 2.8 节第 6 条，且其中有类型为 `∀ m, Rψ m = true` 的闭项。$n$ 照定理 S 由推导树里的常数级、常数层数式与各 $g+1$ 读出。则定理 S 的结论逐字成立：$\mathcal T(\prec)$ 加上“$\prec$ 良序层 $\omega+n$”证明 $\Phi$，$\mathcal T_{n'}(\prec)+\mathrm{AC}^+_{n'}\vdash\Phi$，$n'=n+6$，由此 $\mathcal T\vdash\Phi$。对算术句同样成立。

层函数的值都有限，小于 $\omega$，不影响 $n$。定理 S 自己没有改动。定理 C 也原样成立，因为 $\mathrm L^\sharp\subseteq\mathrm L^{\sharp\mathrm v}$。

证明用判据第 4 节的同一个解释。定理 5.1 是对推导树逐条归纳，“加一条规则只要验证它自己”（判据第 7.2 节）。以下验证新规则。之后判据第 6 节一字不改。

### 3.2 新添的子句

$\nu$ 是 $\mathbb N$ 到 $\llbracket\mathrm{Nat}\rrbracket$ 的双射（判据第 6.1 节）；$x\in\mathbf V_\omega$ 时 $\operatorname{rk}(x)$ 是使 $x\in\mathbf V_k$ 的最小的 $k\ge1$（判据第 1.3 节）。令
$$\bar\varepsilon(\rho):=\max_i\Big(c_i+\sum_jk_{ij}\,\nu^{-1}(\llbracket\tau_{ij}\rrbracket\rho)\Big)\in\mathbb N,\qquad\llbracket\mathrm{Type}\langle\varepsilon\rangle\rrbracket\rho:=\mathbf V_{\bar\varepsilon(\rho)},$$
$$\llbracket\mathrm{rk}\,t\rrbracket\rho:=\nu\big(\operatorname{rk}(\llbracket t\rrbracket\rho)\big),\qquad\llbracket A\restriction\varepsilon\rrbracket\rho:=\llbracket A\rrbracket\rho\cap\mathbf V_{\bar\varepsilon(\rho)},\qquad\llbracket A\restriction\omega\rrbracket\rho:=\llbracket A\rrbracket\rho\cap\mathbf V_\omega.$$
没有定义的地方照判据的约定取默认值（$\nu^{-1}$ 取 $0$，$\llbracket\mathrm{rk}\,t\rrbracket$ 取 $\varnothing$）；可推导的判断碰不到它们。

判断的语义：$\Gamma\models t\lhd[\varepsilon]$ 指对一切 $\rho\models\Gamma$ 有 $\llbracket t\rrbracket\rho\in\mathbf V_{\bar\varepsilon(\rho)}$；$\Gamma\models\varepsilon\le\varepsilon'$ 指 $\bar\varepsilon(\rho)\le\bar\varepsilon'(\rho)$ 对一切 $\rho\models\Gamma$ 成立。其余照判据第 5.1 节，$t\lhd e$ 对任意项同样读。$t:T$、$\equiv$、$\le$ 也都只对满足语境的赋值读。用了 (O2) 以后，$\mathrm{Type}\langle\varepsilon\rangle\equiv\mathrm{Type}\langle\varepsilon'\rangle$ 只在这些赋值下成立；合同、$\beta$、代入各步都只用到这一点，逐步的核对在意见第 1.1 节〔按意见补〕。

**引理 3.1.** 判据的引理 4.1 仍成立：$\llbracket t\rrbracket\rho$ 只依赖 $\rho$ 在 $\mathrm{FV}(t)$ 上的值，并且与代入交换；$\bar\varepsilon$ 也是。

证明。$\varepsilon$ 里的 $\tau_{ij}$ 与 `rk t` 里的 $t$ 都是整个项的真子项，所以对项的递归照旧；新子句都是复合式的。∎

**引理 3.2（上界）.** 判据的引理 5.2 对 $b=[\varepsilon]$ 也成立：$x\notin\mathrm{FV}(\varepsilon)$ 时，一切 $\llbracket B\rrbracket\rho[x{\mapsto}a]$ 都在同一个 $\mathbf V_{\bar\varepsilon(\rho)}$ 中；$x\in\mathrm{FV}(\varepsilon)$ 时它们都在 $\mathbf V_\omega$ 中。

证明。前者由引理 3.1，$\bar\varepsilon(\rho[x{\mapsto}a])=\bar\varepsilon(\rho)$。后者因为 $\mathbf V_k\subseteq\mathbf V_\omega$。∎

于是 (R-Π)、(R-I)、(R-Q) 与 (Lam) 在层数式含 $[\varepsilon]$ 时照旧成立：引理 1.5 与引理 4.2 用在具体的数 $\bar\varepsilon(\rho)\ge1$ 上，和判据对 $\phi(X)$ 的做法相同。

### 3.3 逐条验证

下面 $k$ 指相应的 $\bar\varepsilon(\rho)$，是 $\mathcal T$ 里的变元，不是数字。引理 1.2 本来就对变元 $k$ 陈述。

| 规则 | 理由 |
| --- | --- |
| (O1) | $\nu^{-1}$ 把标准的 `zero`、`succ`、`Nat.add` 送到层 $0$ 的 $0$、加一、$+$（判据第 6.1 节）；$\operatorname{rk}\ge1$；$\equiv$ 的两边值相等。余下是自然数的不等式 |
| (O2) | `Exists`、`Eq` 按字面读（判据第 4.3 节）：有 $d$ 使 $\nu^{-1}\llbracket\tau\rrbracket+d=\nu^{-1}\llbracket\tau'\rrbracket$ |
| (O3) | $\llbracket t\rrbracket\in\mathbf V_k\subseteq\mathbf V_{\max(1,k)}$，$\operatorname{rk}$ 取最小 |
| (O4) | 显然 |
| $[\varepsilon]$ 的次序 | $[\varepsilon]\le\phi(X)$：在 $X$ 上相同的赋值给出同一个 $k$。其余由 (V1) |
| (V-S) | $\mathbf V_k\subseteq\mathbf V_k$，由 (V3) 得 $\mathbf V_k\in\mathbf V_{k+1}$ |
| (V-F)(V-E)(V-T)(V-≤)(V-≡) | 定义与 (V1)；$k\ge1$ |
| (K-F)(K-E)(K-≡) | $\llbracket t\rrbracket\rho\in\mathbf V_\omega=\bigcup_k\mathbf V_k$，最小的 $k$ 存在（最小数原理），$\llbracket t\rrbracket\rho$ 在那一层里；值相等则层数相等 |
| (E-App) | 引理 1.4 第 2 条：$f\in\mathbf V_\gamma$ 推出 $\operatorname{app}(f,a)\in\mathbf V_\gamma$ |
| (E-Lam) | 设 $A\in\mathbf V_a$，$a=a^-+1$；上界 $\hat b\ne\omega$ 时记 $\hat b=\hat b^-+1$。元素 $\langle x,y\rangle$ 有 $x\in\mathbf V_{a^-}$，$y\in\llbracket t\rrbracket\in\mathbf V_{\hat b}$，所以 $y\in\mathbf V_{\hat b^-}$。由引理 1.3，$\operatorname{lam}\subseteq\mathbf V_{\max(a^-,\hat b^-)}$，用 (V3)。$\hat b=\omega$ 时 $y\in\mathbf V_\omega$，$\operatorname{lam}\subseteq\mathbf V_{\max(a^-,\omega)}$，在 $\mathbf V_{\max(a,\omega+1)}$ 中，这就是 $(\cdot)^\sigma$ |
| (E-Mk) | 值是 $\{\langle\varnothing,x\rangle:x\in[c;\vec y]\}$（判据第 4.2 节）。$\vec y\in\mathbf V_m$，$m\ge1$ 是后继时 $[c;\vec y]\in\mathbf V_m$（引理 1.3a），$x$ 与 $\langle\varnothing,x\rangle$ 在 $\mathbf V_{m^-}$ 中，所以值在 $\mathbf V_m$ 中。各 $y_i$ 只知道在 $\mathbf V_\omega$ 中时，有限个 $y_i$ 同在某个 $\mathbf V_k$ 中 |
| (E-Proj) | $[1;\vec y]=\operatorname{app}(\llbracket t\rrbracket,\varnothing)\in\mathbf V_\gamma$（引理 1.4），所以 $y_i\in\mathbf V_\gamma$（引理 1.3a） |
| (E-Elt) | $t\in T\in\mathbf V_k$ 推出 $t\in\mathbf V_{k-1}$（(V2)）；$T\in\mathbf V_{\omega+1}$ 推出 $t\in\mathbf V_\omega$；$T\in\mathbf V_{\omega+j+1}$ 推出 $t\in\mathbf V_{\omega+j}$ |
| (E-Pf) | 证明的值是 $\varnothing\in\mathbf V_0\subseteq\mathbf V_1$ |
| (B-F)(B-R) | $\mathbf V_k$ 的子集在 $\mathbf V_{k+1}$ 中；$\mathbf V_a$ 的元素的子集仍在 $\mathbf V_a$ 中（$a$ 是后继，(V2)(V3)）。命题的值是 $\{\varnothing\}$ 或 $\varnothing$，与 $\mathbf V_e$ 相交不变 |
| (B-I)(B-E) | 定义 |
| (B-S) | $T\in\mathbf V_{k+1}$ 时 $T\subseteq\mathbf V_k$，$T\in\mathbf V_{\omega+1}$ 时 $T\subseteq\mathbf V_\omega$（(V2)）；其余是交集的单调性 |
| (B-≡) | $\mathbf V_{\omega+j}\cap\mathbf V_k=\mathbf V_k$，$\mathbf V_{\omega+j}\cap\mathbf V_\omega=\mathbf V_\omega$，$\mathbf V_k\cap\mathbf V_\omega=\mathbf V_k$ |
| (Subst)、弱化、合同 | 引理 3.1；值由各部分的值决定 |

以上各条在 $e=\phi(X)$ 时，把存在的那个数 $k$ 代进去就行，它只依赖 $X$。∎ 〔推导〕：定理 V，相对于判据的定理 5.1 与定理 S。

### 3.4 用到的集合论原理，对照判据第 5.5 节

| 原理或对象 | 哪些规则用到 | 所在的层 | 判据里是否已有 |
| --- | --- | --- | --- |
| $\mathbf V_k$，$k$ 是变元；它的 (V1)(V2)(V3) | (V)、(E)、(B) | $W=\mathbf V_{\omega+n}$ 之内 | 有，第 1.3 节 |
| 概括：$\llbracket A\rrbracket\cap\mathbf V_e$、$\operatorname{lam}$ 作为子集存在 | (B-F)、(E-Lam) | $\omega+n$ 与 $\omega+n+1$ | 有，(V3) |
| 自然数的最小数原理 (T7) | (K-F)：$\operatorname{rk}$ 的定义 | 层 $0$ | 有，用于 (V5) |
| $\nu$ 与层 $0$ 的加法 | $\bar\varepsilon$、(O1)、(O2) | $\omega+n+3$ | 有，第 6.1 节 |
| $J(k)$ 与递归函数 $k\mapsto J(k)$ | $\mathbf V_k$ 的构造 | $\omega+3$、$\omega+6$ | 有，第 1.2 节 |
| 良序 $\prec$ | 新规则都不用 | — | 只在商与 `choice` 处用，照旧 |
| 收集、替换 | 不用 | — | 不用 |

层数最高仍是 $\omega+n+5$，所以 $n'=n+6$ 不变。〔推导〕

**收集恰好出现在被排除的那一条上。** 若许可“每个 $F_j$ 层数有限，就说 $F$ 是有界族”，那就是对 $\mathbf V_\omega$ 的收集，它是假的：$N$ 是反例。放宽 res-any 就是这一条，程序由它造出 `Tow`。

### 3.5 强度没有增加

对句子 $\Phi$：$\mathrm L^{\sharp\mathrm v}$ 里有闭证明，则（定理 V）$\mathcal T(\prec)+\mathrm{AC}^+\vdash\Phi$，则（定理 C，判据里是概要）$\mathrm L^\sharp$ 里也有闭证明。所以新规则不多证任何一条 $\Phi$，只改变“给定的那一份证明能不能照原样通过”。〔推导，一步用到概要〕

判据的攻击 A18 说过，秩函数 $\mathrm{Type}\langle\omega\rangle\to\mathrm{Nat}$ 在解释里存在，加成公理也可靠。(K) 是同一件事的规则写法。

### 3.6 更长的塔〔概要〕〔未核〕

判据第 12.1 节的塔里，设 $\lambda$ 是固定的极限记号或 $0$，$\lambda+\omega$ 也是合法记号。允许级 $\lambda+\varepsilon$，$\varepsilon$ 是层函数，取上界时跳到 $\lambda+\omega$，`rk` 相对于 $\lambda$ 取。结构 $U_p$ 沿记号递归造出，$\lambda+k$（$k$ 是变元）处也有，所以第 3.3 节的论证应当逐条照搬；推论 2.1 从 $X:\mathrm{Type}\langle\lambda+\omega\rangle$ 出发，$X_m$ 都小于 $\lambda+\omega$。判据第 12.2 节末的 $F(x):\mathrm{Type}\langle\omega\cdot o(x)\rangle$ 要再许可取值为记号的层函数，带一个固定的界。这两步我都没有逐条写，也没有程序。

---

## 4. 必须拒绝的例子，与规则取到等号的地方

### 4.1 总的理由

> **命题 4.1.** 设 $\mathcal T$ 相容。$\mathrm L^{\sharp\mathrm v}$ 不接受任何含 `Tow` 的闭项的环境，无论怎样标注。

证明（第一种，沿用判据的路线）。设接受了这样的环境。`Tow` 里 $B$ 的级若是闭的层函数，由 (V-≤) 换成常数 $\omega$。引理 8.2 的步骤在 $\mathrm L^\sharp$ 中通过，$\mathrm L^\sharp\subseteq\mathrm L^{\sharp\mathrm v}$，所以可以接着做完，得到 $\mathrm{Con}(\mathcal T)$ 的闭证明。由定理 V，$\mathcal T(\prec)+\mathrm{AC}^+\vdash\mathrm{Con}(\mathcal T)$；由定理 M1，$\mathcal T\vdash\mathrm{Con}(\mathcal T)$，与哥德尔第二不完备定理矛盾。∎ 〔推导〕，相对于引理 8.2（判据里是概要）；哥德尔定理〔凭记忆〕。

证明（第二种，意见第 4.1 节，只数势）〔按意见补〕。在 ZFC 里照判据第 4 节取解释。由第 3 节的逐条验证，闭项 `Tow` 的值是真的 `Tow`。$B$ 的级是常数或闭的层函数，所以 $\llbracket B\rrbracket\in\mathbf V_{\omega+n}$，$n\ge1$ 是某个固定的数，$|B|\le|\mathbf V_{\omega+n-1}|=\beth_{\omega+n-1}$。记 $L_k$ 是塔的第 $k$ 层。$|N_j|=\beth_j$，所以 $|L_0|=|\Sigma j,N_j|=\beth_\omega$。`Tow` 说 $L_k$ 上的每个谓词 $p$ 对应 $L_{k+1}$ 里一个 $c_p$，并且 $p\,b\leftrightarrow E\,b\,c_p$，所以不同的 $p$ 给出不同的 $c_p$，$|L_{k+1}|\ge2^{|L_k|}$。于是 $|L_k|\ge\beth_{\omega+k}$，而各层都装在 $B$ 里，$|B|\ge\beth_{\omega+\omega}$，矛盾。∎ 这个证明只依赖规则的可靠性，不用引理 8.2、定理 M1 与哥德尔定理，也不必假设 $\mathcal T$ 相容。第一种证明的用处在于它对任何可靠的判据都说得通。〔推导：第二位读者；归档时重推过〕

判据已经说明 (a)、(b) 的实例、(CU)、(c1)–(c3)、(c5) 都给出 `Tow`，(c4) 给出 $\mathrm{Con}(\mathcal T)$。所以它们对一切标法都被拒绝，包括用层函数、`rk`、限制类型与层变元的标法。也可以不经过 `Tow`：一份标注里的常数级都不超过某个 $\omega+n_0$，层函数只取有限值，所以对每个例子可以直接指出证明里对任何标法都假的那一句。这张表在意见第 4.1 节，其中 (c4) 一行相对于 $\mathrm{Con}(\mathrm{ZFC})$，其余各行在 ZFC 中〔按意见补〕。

### 4.2 逐个看新规则为什么帮不上

程序对每个例子试了一格标法。“$a\,n+c$”指 $\ell(n)=a\,n+c$，$0\le a\le3$，$1\le c\le6$；常数取 $1$ 到 $5$ 与 $\omega$ 到 $\omega+6$ 中的若干个。〔精确：new_reject，24 行，657 种标法〕

| 例 | 直接的理由〔推导〕 | 试过 / 通过 |
| --- | --- | --- |
| (a) $M$，步骤 $X\to\mathrm{Prop}$ | 起点 $M_0=\Sigma j,N_j\notin\mathbf V_\omega$。层函数只取有限值，所以起点处只能标常数 $\omega+j$，步骤又要 $\omega+j+1$。语义上也没有出路：标注里的常数都不超过某个 $\omega+n_0$，而 $M_n$ 的势是 $\beth_{\omega+n}$ | 32 / 0 |
| 动机取限制类型；步骤 $X\to X$；步骤 $X\oplus(X\to\mathrm{Prop})$ | 同上 | 96 / 0 |
| 对照：从 $\mathbb N$ 出发 | 应当通过 | 32 / 20 |
| 对照：从 $M_0$ 出发，步骤 $X\times X$ | 代价为零 | 32 / 6 |
| (b) `iter` 用在 $F=(\cdot\to\mathrm{Prop})$、$A=M_0$ | $A$ 要求 $g\ge\omega+1$，$F$ 要求 $g=\omega$ | 121 / 0 |
| (b) 带层函数的 `iter`，$F:\forall X,\mathrm{Type}\langle\mathrm{rk}\,X+c\rangle$，用在 $M_0$ | $M_0$ 没有 `rk` | 33 / 0 |
| 对照：同一条引理用在 $\mathbb N$ | $B:=\Sigma n,F^{[n]}A$ 在 $\omega+1$ | 33 / 15 |
| (CU) | 对幂封闭要求 $h=\omega$，对 $\mathbb N$ 指标的和封闭要求 $h\ne\omega$ | 11 / 0 |
| (CU)，族只要求有界 | $h=\omega$ 时**通过**。它不是 (CU)：$N$ 不是有界族，造塔的下一步被拒绝 | 11 / 1；造塔 11 / 0 |
| (c1) 命题里归纳再取出，(c2) 动机是结构体 | 级现在可以依赖 $n$，但从 $M_0$ 出发时起点就无限 | 各 32 / 0 |
| 对照：(c1)、(c2) 从 $\mathbb N$ 出发 | 应当通过 | 各 32 / 20 |
| (c3) $\mathrm{Card}\langle g\rangle$ 对 $2^c$ 与族的和封闭 | 同 (CU)。族取有界的也不行：代表类型由选择取出，层数没有界 | 22 / 0 |
| 对照：$c\mapsto2^c$ 从 $\mathrm{Card}\langle v\rangle$ 到 $\mathrm{Card}\langle v+c\rangle$ | $c\ge2$ 时通过，$c=1$ 时拒绝；见下 | 3 / 2 |
| (c4) 良序定理的那种证明 | $2^s$ 要回到同一个 $\mathrm{Card}\langle g\rangle$；有界族、层变元都不改变这一条 | 28 / 0 |
| (c5) `Acc.rec`，一般的关系 $r$ | 要对 $y$ 取上界，$r\,y\,x$ 里没有 $\ell(y)<\ell(x)$ 的证明 | 32 / 0 |
| 对照：$r$ 是 $\mathbb N$ 上的 $<$ | 界由假设 $y<x$ 给出。原来的规则误拒 | 32 / 19 |

$\mathrm{Card}\langle v\rangle$ 那一行里，程序把 `Card v` 写成 `Quot Type⟨v+1⟩`，目标写成 `Quot Type⟨c+v⟩`，所以“$c\ge2$”就是高一层。

### 4.3 规则取到等号

“取到等号”只对下面试过的十三种放宽说，不是说每条规则都最优〔按意见补〕。

先看两个数值。$N_k$ 的势是 $\beth_k$，而 $\mathbf V_k$（$k\ge1$）的元素的势至多 $\beth_{k-1}$，所以 $N_k\in\mathbf V_{k+1}\setminus\mathbf V_k$，标注 `Type⟨k+1⟩` 不能降低，换成等势的类型也不能。热点里每步的抬高也取到等号，见第 5.0 节。〔推导〕〔精确：new_rank_check〕

再看规则。下表每一行把一条规则放宽一点，正确的检查器拒绝那个环境，放宽以后接受，而环境里都有 $N$、$M_0=\Sigma n,N_n$、从 $M_0$ 出发每步取幂的 $M$ 与 $B=\Sigma k,M_k$，也就是 `Tow` 的数据。所以每种放宽都不可靠。最后两行放宽的是标准声明这个附加条件；玩具检查器不比对声明，所以那里直接给它假的声明。〔精确：new_broken〕

| 放宽 | 内容 | 说明哪条取等 |
| --- | --- | --- |
| sup-keep | 对变元取上界时不跳到 $\omega$ | 第 2.3 节的 $\sup_x$ |
| rk-any | `rk` 与 $t:\mathrm{Type}\langle\mathrm{rk}\,t\rangle$ 用在层数无限的类型上 | (K-F) |
| res-any | 有界族的引入不查界 | (B-I) |
| res-sub | 一切族的类型都当作有界族类型的子类型 | (B-S) |
| hyp-weak | 把假设 $m\le n$ 用成 $m<n$ | (O2) |
| elt-off | 元素的层数少算一 | (E-Elt) |
| conv-lv | 层函数不同的 `Type` 当作相等 | (V-≡) |
| pi-free | 幂的代价在层函数上算成零 | $[\varepsilon]$ 的后继 |
| proj-any | 作用到结构体上的递归子都当作投影 | (E-Proj) |
| nat-prop | `Nat` 声明在 `Prop` 里 | 第 2.8 节第 6 条。证明无关使 $Q\,0\equiv Q\,1$，取 $Q\,n=\mathrm{Type}\langle n+1\rangle$ 就能降一层 |
| std-Exists、std-Eq、std-Nat.add | `Exists`、`Eq`、`Nat.add` 之一换成假的声明 | 同上。假的声明给出 $1\le0$ 的闭证明，经 (O2) 从 $\mathrm{Type}\langle2\rangle$ 降到 $\mathrm{Type}\langle1\rangle$ |

### 4.4 原来误拒、现在通过的

$V_n=\Sigma_{m<n}(V_m\to\mathrm{Prop}):\mathrm{Type}\langle n+1\rangle$ 不用 (X3) 就通过，`Type⟨max(1,n)⟩` 被拒绝，把 $m<n$ 换成 $m\le n$ 也被拒绝；这里的拒绝只说明规则算出的界，$V_n$ 本身都是有限类型，不是取等的例子。`iter` 带层函数时从 $\mathbb N$ 出发给出 $B$ 的级。对有界族封闭的宇宙 $\mathrm{Type}\langle\omega\rangle$ 可以写出来。〔精确：new_tests、new_reject〕

---

## 5. 四处热点

### 5.0 骨架，与四处共同的一点

摸底的骨架把环结构、上同调、可表示性写成局部假设，只保留类型层：哪个量词量在哪个 `Type` 上，哪个类型由哪些类型造出，归纳假设用在什么对象上。我另照 Lean 行号写了更全的几份。环有三种写法：裸类型（归档骨架的写法）；打包的结构，带一个运算；固定的环 $S$ 上的代数，再带一个结构映射 $S\to X$。归档的四个骨架，擦掉标注（与层变元）以后和归档文本逐字相同；热点 1 另写的两份，添层变元与只改标注两种标法擦掉以后彼此相同；其余几份是另写的，没有可比的归档文本。〔精确：hotspots，48 行〕

**每步抬高两层，换编码也省不掉。** $B$ 的势是 $\beth_{r-1}$、层数是 $r$ 时，三个构造 $(B\to\mathrm{Prop})\to(B\to B)\to B$（热点 1、4）、$\forall t{:}(B\to B\to\mathrm{Prop}),B$（热点 2 的形状）、$\forall q{:}(B\to\mathrm{Prop}),B$（热点 3）的势都是 $\beth_{r+1}$，任何等势的集合层数至少是 $r+2$。〔推导〕〔精确：new_rank_check，$r=1,\dots,4$〕真实源码里另有多项式环，还要再高几层（复核第 2.3 节算出热点 1、4 用的包络每次高四层）。

> **命题 5.1（让级依赖归纳的次数，帮不上任何一处）.** 设站点在次数 $n$ 处标有限级 $\ell(n)$，归纳步从次数 $n+1$ 的对象造出高两层的对象，再对它用次数 $n$ 的归纳假设。则没有 $\ell:\mathbb N\to\mathbb N$ 满足约束。

证明。约束是 $\ell(n)\ge\ell(n+1)+2$ 对一切 $n$，得到自然数的无穷下降。∎〔推导〕

热点 3、4 是一个结构体与一条实例，自己没有归纳，圈合在下游：两条 `HasCoveringPoints` 都由 `IsAffinelyCovered.devissage_bijective`（`TestCover.lean` 106–126）使用，热点 3 另由 `isAcyclicAt_perfectTilt`（`AlmostAcyclic.lean` 53–69）使用，这两处都对次数归纳〔读源码：第二位读者〕〔按意见补〕。

例如 $\ell(n)=\ell_0+2n$ 的方向正好相反。要让层号随次数往下走，只能把层号自己也量化进去：站点取级 $\omega$，或者动机写成 $\forall v,\forall a{:}\mathrm{Type}\langle v+1\rangle,\dots$。由推论 2.2，两种写法说的是同一件事。以下都取站点在 $\omega$。

### 5.1 热点 2：`VDescent.lean` 138–158、224–267

**证书。** 固定 $S=b.1$，它在整个归纳里不变。
```lean
lemma exists_maximal_tensorPush_ne_zero {a : PerfectAlg⟨ω⟩ S} (hz : z ≠ 0) : ∃ m, Maximal (fun s ↦
  ∃ (B : PerfectAlg⟨ω⟩ S ↾ max (rk a + 2) (rk S)) (ψ : _ →ₐ[S] B.1), … ∧ s = (ψ · ∣ ψ ·)) m
-- isCover_of_points 第 230 行：∀ n (E : PerfectAlg⟨ω⟩ b.1), …
```
陈述与证明的文字不变。逐行的层数，记 $\ell_a=\max(\mathrm{rk}\,a+2,\mathrm{rk}\,S)$：

| 行 | 对象 | 层数 |
| --- | --- | --- |
| 140 | 关系的类型 $a\to a\to\mathrm{Prop}$ | $\mathrm{rk}\,a+1$，载体不超过 $\mathrm{rk}\,a$（(E-Proj)） |
| 141 | 链的成员 `t : c` | $\mathrm{rk}\,a+1$，子类型代价为零 |
| 142–149 | 链的上界，先是乘积 $\prod_tB_t$ | $\max(\mathrm{rk}\,a+2,\ell_a)=\ell_a$；成员的界不含 $t$ |
| 146 | 再取它的局部化 | 不变（子幺半群与商）〔凭记忆〕 |
| 157 | 起点 $B:=a$ | $\mathrm{rk}\,a\le\ell_a$ |
| 244–247 | 三张图 $B_0,B_1,B_2$ | 不超过 $\max(2,\mathrm{rk}\,B,\mathrm{rk}\,S)\le\ell_a$，所以 $B_1,B_2$ 仍在谓词里〔读源码〕〔凭记忆〕 |
| 255 | 归纳假设用在 $B_0$ | 只要层数有限 |
| 258 | 引理第二次用在 $B$ | 得到的环不超过 $\max(\mathrm{rk}\,B+2,\mathrm{rk}\,S)$，有限 |
| 259 | 赋值环 $V$ | 不变（商的子环） |
| 263 | 测试环 $c=(\mathrm{Unit},W)$ 与 $c^\flat$ | $W:\mathrm{Type}\langle\omega\rangle$ 就够；$c^\flat$ 回到站点要用热点 3 的标法 |

链的上界一行，写成推导就是下面这样。$X$ 是 $a$ 的载体，$c$ 是链。
```text
a : PerfectAlg⟨ω⟩ S                    a ◁ [rk a]                          (E-Elt)(K-E)
X                                      ◁ [rk a]                            (E-Proj)
X → X → Prop                           ◁ [rk a + 1]                        (R-Π)
↥c                                     ◁ [rk a + 1]                        子类型
t : ↥c 时 B t : PerfectAlg⟨ω⟩ S ↾ ℓ_a   它的载体 ◁ [ℓ_a]                     (B-E)(E-Proj)
                                       对 t 的上界仍是 [ℓ_a]，因为 ℓ_a 不含 t
∀ t : ↥c, B t                          ◁ [max(rk a + 2, ℓ_a)] = [ℓ_a]       (R-Π)
连同运算与结构映射 S → ∀ t, B t 打包     ◁ [max(ℓ_a, rk S)] = [ℓ_a]           (E-Lam)(E-Mk)
所以它属于 PerfectAlg⟨ω⟩ S ↾ ℓ_a                                             (B-I)
```

**检查。**〔精确：hotspots〕
- 归档骨架加上 `B : Type⟨rk a + 2⟩` 通过，擦掉标注以后与归档逐字相同；标 `rk a + 1` 拒绝；八种常数级全部拒绝。
- 照源码次序写的骨架（佐恩引理、三张图、引理用两次、赋值环）通过，少一层拒绝。
- 接上测试环以后，`Cell : Index → Type⟨ω⟩` 拒绝，`Cell : (Index → Type⟨ω⟩)↾ω` 通过。
- 打包的环连同测试环通过。$S$ 上的代数写到测试环以前，通过；漏掉 $\mathrm{rk}\,S$ 拒绝。
- 不用 `rk`，改添层变元，$a:\mathrm{Type}\langle v+1\rangle$、$B:\mathrm{Type}\langle v+3\rangle$，也通过，每步只加一就拒绝。

**两层不能省（对字面的编码）。** 设 $a$ 的载体无限，层数是 $r$。每条整除关系 $s=(\psi\cdot\mid\psi\cdot)$ 都含一切 $\langle f,\langle0,\varnothing\rangle\rangle$，因为什么都整除 $0$，所以 $s\notin\mathbf V_{r-1}$，链的成员 $t$ 也不在其中。每个 $B_t$ 都不是零环，所以乘积里有在 $t$ 处取非空值的元素，它含 $\langle t,z\rangle$，不在 $\mathbf V_r$ 中，所以乘积不在 $\mathbf V_{r+1}$ 中。〔推导〕源码里的指标是一条链，势可以小，所以这里不对“换成等势的副本”作断言。

**结论。** 上界引理与归纳这一圈照原样通过，复核的粗看属实。整个 `isCover_of_points` 还用到 `PadicTest`，它的通过依赖热点 3 的标法。

**哪些地方要把层数写进陈述。** 定义可以展开，层数由展开后的项算出，所以 `Localization` 一类的定义不必改。存在性引理不能展开，要写进陈述：三张图（`ValuativeDensity.lean` 465–493）、赋值环（`VDescent.lean` 163–166）、极大元引理自己。它们的代价我只从源码的构造读出，没有逐条推导。

### 5.2 热点 3：`ReductionModP.lean` 97–112，`TestCover.lean` 73–126

**证书。**
```lean
structure PadicTest where            -- : Type⟨ω+1⟩
  Index : Type⟨ω⟩
  Cell : (Index → Type⟨ω⟩)↾ω        -- 有某个公共的有限界
  …
```
$\mathrm{ProdRing}\,c=\forall i,\mathrm{Cell}\,i$ 的层数不超过 $\max(\mathrm{rk}\,\mathrm{Index}+1,\mathrm{rk}\,\mathrm{Cell})$，所以在 $\mathrm{Type}\langle\omega\rangle$ 中。源码里造测试环的五处都给出有界族（第一行原稿把理想写在 $B$ 上、界写成 $\mathrm{rk}\,B$，是转抄时的错；理想取在解的多项式环 $P$ 上，界多一个常数，仍与指标无关）：

| 出处〔读源码〕 | 指标 | 胞腔 | 界 |
| --- | --- | --- | --- |
| `TestCover.lean` 73–85 | $\{q:\mathrm{Ideal}\ P\mid\mathrm{IsCell}(P/q)\}$，$P=$ `MvPolynomial (SolutionName B) B` | $P/q$ | $\max(3,\mathrm{rk}\,B)+2$〔按意见改〕 |
| `VDescent.lean` 60 | `Unit` | 常值 $W$ | $\mathrm{rk}\,W$ |
| `ReductionModP.lean` 132–133（`twist`） | 原来的 | 原来的 | 原来的 |
| `ConnectedComponents.lean` 121–128 | 原指标的子类型 | 原来的限制 | 原来的 |
| `ProjectivePointClass.lean` 79 | `Unit` | 常值 | 那一个胞腔的层数 |

归档骨架通过，擦掉 `↾ω` 以后与归档逐字相同；写进五种构造的骨架也通过，裸类型与打包的环都查过。另一种办法是给结构体添一个层的字段，也通过，但那是添东西。〔精确：hotspots〕

**只标级不行。** 设 $\mathrm{Cell}:\Pi i{:}\mathrm{Index},\mathrm{Type}\langle\varepsilon\rangle$，$\varepsilon$ 是 $\mathrm{Index}$、$i$ 的函数或常数级。
- $\varepsilon$ 取有限值：`VDescent.lean` 60 用 $\mathrm{Index}=\mathrm{Unit}$，$W$ 任意，要求一切 $W\in\mathbf V_{\bar\varepsilon(\mathrm{Unit},*)}$；取 $W=\mathbf V_{\bar\varepsilon(\mathrm{Unit},*)}$ 就不成立。对真的环也一样：$V$ 是任意有限层的赋值环，$V/\ker\varphi$ 嵌入 $c^\flat$，$\ker\varphi\subseteq\pi V$，所以剩余域可以任意大，没有固定的界。
- $\varepsilon=\omega$：取 $c=(\mathbb N,i\mapsto\mathbf V_i)$。乘积里有 $i\mapsto\mathbf V_{i-1}$，它不在 $\mathbf V_\omega$ 中，所以 $\mathrm{ProdRing}\,c$ 不在 $\mathrm{Type}\langle\omega\rangle$ 中。
- $\varepsilon=\omega+j$，或站点取有限级 $g$：按层数规则，复核第 2.4 节的 (I3) 要求 $g\ge b+2$，约束成环。

〔推导〕；最后一条是对规则说的，不是对语义说的。程序另试了 17 种 $\varepsilon$，包括 $\mathrm{rk}\,\mathrm{Index}+c$ 与 $2\,\mathrm{rk}\,\mathrm{Index}+c$，全部拒绝〔精确：hotspots〕。

不能给 `VDescent.lean` 60 与 `TestCover.lean` 各用一份不同标注的 `PadicTest`：`AlmostAcyclic.lean` 62 从覆盖的存在取出 $c$，67 把同一个范畴交给 `isCover_of_points`，那里的 `hy` 又用在 60 造出的 $c$ 上（`VDescent.lean` 265）。〔读源码〕

### 5.3 热点 4：`LerayHirschBasis.lean` 93–97，用 `TestEnvelope.lean` 70–76

**证书。** 把包络引理的族标成有界族：
```lean
lemma exists_functorial_test {J : Type⟨ω⟩} (R : (J → CommRingCat⟨ω⟩)↾ω) :
  ∃ E : CommRingCat⟨ω⟩ ⥤ CommRingCat⟨ω⟩, …
```
$E(S)$ 的每个部分只依赖 $J$、$R_o$、$S$，$R_o$ 的层数不超过 $\mathrm{rk}\,R$，所以 $E(S)$ 层数有限，回到同一个站点。`TestOver.hasCoveringPoints` 用在 `![B]` 上，它是有界族；写成递归子时动机取 `CommRingCat⟨ω⟩↾rk B`。归档骨架通过，擦掉标注以后与归档逐字相同；递归子写法、打包的环也通过。添层变元 $R:J\to\mathrm{Type}\langle v+1\rangle$ 也通过。〔精确：hotspots〕

**只标级不行。** 设 $R:\Pi o{:}J,\mathrm{Type}\langle\varepsilon\rangle$，$\varepsilon$ 是 $J$、$o$ 的函数或常数级。引理只看见 $J=\mathrm{Fin}\,1$，而 $B$ 任意，取 $B=\mathbf V_{\bar\varepsilon(\mathrm{Fin}\,1,0)}$ 就不成立。$\varepsilon=\omega$ 时取 $J=\mathbb N$，$R_j=\mathbf V_j$，则 $E(S)\notin\mathbf V_\omega$。$\varepsilon=\omega+j$ 或站点取有限级时，由复核的 (I1)，约束成环。〔推导〕程序另试了 12 种，全部拒绝〔精确：hotspots〕。

### 5.4 热点 1：`ContinuityAtlas.lean` 53–55、106–134

这里的归纳量在函子的系统 $D:J\to(\text{站点上的函子})$ 上，$D_j$ 的层数无限，没有 `rk`。环 $B_j$ 不是量词给的，是从假设 `d`（每个 $D_j$ 相对仿射）取出来的见证（109–111 行），所以“把族标成有界族”没有地方可写。

#### 5.4.1 纯标注做不到

骨架 `atlas` 照源码写：$D:J\to\mathrm{PF}$；假设是 $\forall j\,a\,\exists b{:}\mathrm{Type}\langle\ell\rangle,\mathrm{Rep}(D_j,a,b)$；归纳步取 $B_j:=D_j$ 在 $T$ 上的见证，由包络引理得 $E$，新系统 $D'_j=\mathrm{cov}(D_j,E(B_j))$，它在 $a$ 上的见证是 $b\times E(B_j)$（源码里是张量积）。

> **命题 5.2.** 站点在级 $g$（有限数，或 $\omega+i_0$）。$\mathrm{PF}$ 是站点上的函子的类型，级固定为 $g+2$，不加 `↾`，因为 $D_j$ 可以是站点上的任何函子。见证标成 $\mathrm{Type}\langle\ell\rangle$，$\ell$ 是 $J,n,D,j,a$ 的任意有限值函数，或常数级 $\omega+i$；包络引理的级任意，可以依赖它的参数；见证与包络的类型上还可以写 `↾`。那么
> 1. $\ell=\omega+i$ 时，归纳步不能通过。
> 2. $\ell$ 有限值，不依赖 $D$ 时，归纳步不能通过。
> 3. $\ell$ 有限值，可以依赖 $D$ 时，或者 $g$ 有限时，若归纳步通过，则在下面写出的那个赋值里有数 $K$：次数 $n>K$ 时，$J$ 只有一点、$D_*=D_F$（见证唯一）且 $F(T)$ 无限的系统都不满足写下的假设〔按意见改〕。

第 3 条是说：这样的标法即使通过，写下的假设在高次数上也太强，连“一点、见证唯一且无限”的系统都容不下。原稿没有写“见证唯一”，那样字面为假：$D_0$ 就满足假设；证明用到的正是见证唯一，源码里表示对象在同构下唯一。源码对一切次数 $r$ 陈述，下游也用到变元次数（复核第 10 节），所以证明文字不改时没有可用的标法〔按意见改〕。

证明。由定理 V，可推导的判断在任何满足各局部假设的赋值下成立。取下面的赋值。$C:=\llbracket\text{站点}\rrbracket=\mathbf V_g$，$T\in C$；$\mathrm{PF}$ 取 $C\times C$ 的一切子集；$\mathrm{Rep}(r,a,b):\Leftrightarrow\langle a,b\rangle\in r$；$Q$ 恒真。对 $F:C\to C$，$D_F$ 是它的图；$D_0:=C\times C$。$\mathrm{cov}(D_F,e):=D_{F\times e}$（$\varnothing\notin e$），$:=D_0$（$\varnothing\in e$），$F\times e$ 指 $a\mapsto F(a)\times e$；$r$ 不是函数的图时 $\mathrm{cov}(r,e):=D_0$。骨架的各条局部假设都成立：$\langle a,b\rangle\in D_F$ 时 $b=F(a)$，$b\times e=(F\times e)(a)$；$Q$ 恒真。取 $J=\{*\}$，$D_*=D_F$，则 $B_*=F(T)$。

*(甲) 包络至少高两层。* 设 $B=F(T)$ 无限，$k$ 是 $E(B)$ 所在类型的级。包络引理自己的证明取
$$E_0(S)=\Pi o,(R_o\to\mathrm{Prop})\to(S\to R_o)\to R_o,\qquad R_{\mathrm{some}\,*}=B,$$
所以 $E_0(B)\in\mathbf V_k$。取 $x\in B$，非空的 $c\in B$，$y\in c$，$f$ 是取值 $c$ 的常值函数，$q$ 是 $B$ 上恒真的谓词 $\{\langle x',\varnothing\rangle:x'\in B\}$。$E_0(B)$ 的元素 $o\mapsto q\mapsto f\mapsto f(x)$ 含 $\langle\mathrm{some}\,*,\langle q,\langle f,y\rangle\rangle\rangle$，把 $q$ 换成 $B$ 上别的谓词也含。这样的谓词有无限多个，所以这个元素是无限集，$k\ge2$；由引理 1.3，$q\in\mathbf V_{k-2}$。$q$ 自己无限，所以 $k-2\ge1$，$B\subseteq\mathbf V_{k-3}$，$\operatorname{rk}(B)\le k-2$。即 $k\ge\operatorname{rk}(B)+2$。

*(乙) 这个级里的非空集合都会碰到。* $E$ 在归纳步里是变元，只知道 $S$ 非空时 $E(S)$ 非空。所以任何非空的 $e\in\mathbf V_{\operatorname{rk}(B)+2}$ 都可以是 $E(B)$ 的值：令 $E(S):=e$（$S=B$），否则取 $E_0(S)$。若 $E$ 的类型另写了 `↾`，把 $k$ 换成两个界中较小的一个，(甲)(乙) 不变。

*(丙) 见证的层数。* $b,e$ 非空时 $\operatorname{rk}(b\times e)=\max(\operatorname{rk}b,\operatorname{rk}e)$：$\le$ 是归纳类型的层数规则；$\ge$ 是因为 $b\times e\in\mathbf V_k$ 时，它的元素在 $\mathbf V_{k-1}$ 中，由第 3.3 节 (E-Proj) 的计算，两个分量也在。

令 $H(n,F)$ 是“$D_F$ 在次数 $n$ 满足假设”，即 $F(a)\in\mathbf V_{\ell(J,n,D_F,*,a)}$ 对一切 $a$。由 (乙)，归纳步通过就给出
$$H(n+1,F)\ \Rightarrow\ F(a)\times e\in\mathbf V_{\ell(J,n,\mathrm{cov}(D_F,e),*,a)}\quad\text{对一切 }a\text{ 与上述的 }e.\tag{1}$$

第 2 条：取 $F(a):=\mathbf V_{\ell(J,n+1,a)-1}$，它无限，层数恰是 $\ell(J,n+1,a)$，$H(n+1,F)$ 成立。取 $e=\mathbf V_{\operatorname{rk}(F(T))+1}$，层数是 $\operatorname{rk}(F(T))+2$。(1) 与 (丙) 给出 $\ell(J,n,T)\ge\ell(J,n+1,T)+2$ 对一切 $n$，无穷下降。

第 3 条：设 $F_1(T)$ 无限，$H(n,F_1)$ 成立，$n\ge1$。令 $k_m=\operatorname{rk}(F_m(T))$，$e_m:=\mathbf V_{k_m+1}\setminus\{\varnothing\}$，层数仍是 $k_m+2$，$\varnothing\notin e_m$，$F_{m+1}:=F_m\times e_m$。反复用 (1) 得 $H(n-1,F_2),\dots,H(1,F_n)$，$k_n=k_1+2(n-1)\ge2n-1$。最后一步取 $e=\mathbf V_0\ni\varnothing$，$\mathrm{cov}$ 的值是 $D_0$，(1) 给出 $F_n(T)\times\mathbf V_0\in\mathbf V_L$，$L:=\ell(J,0,D_0,*,T)$ 是固定的数。所以 $2n-1\le L$，取 $K=(L+1)/2$。$g$ 有限时见证都是站点的对象，$H(1,F_n)$ 已经要求 $F_n(T)\in\mathbf V_g$，所以 $2n-1\le g$。

第 3 条旁边还有一条更短的（意见第 5.4 节）〔按意见补〕：归纳步第一次就取 $e=\mathbf V_0\ni\varnothing$，这时 $\mathrm{cov}(D_F,e)=D_0$，(1) 与 (丙) 直接给出 $H(n+1,F)\Rightarrow\operatorname{rk}F(T)\le\ell(J,n,D_0,*,T)$。右边与 $F$ 无关，所以从次数 $1$ 起，假设就只容得下层数不超过一个固定数的见证，不必造 $F_1,F_2,\dots$ 这条链。上面的说法管高次数，这一条管每个次数，两条互不包含。〔推导：第二位读者；归档时重推过〕

第 1 条，$\ell=\omega$：取 $J=\mathbb N$，$F_j(T)=\mathbf V_j$。这时 $R$ 不是有界族。$E_0(S)$ 的元素含到每个 $\mathbf V_j$ 上的谓词，所以 $E_0(S)\notin\mathbf V_\omega$，$E(S)$ 的级至少是 $\omega+1$，$e=\mathbf V_\omega$ 是许可的值，$b\times e\notin\mathbf V_\omega$。$\ell=\omega+i$（$i\ge1$）：取 $J=\{*\}$，$F(T)=\mathbf V_{\omega+i-1}$，(甲) 的论证给出级至少 $\omega+i+2$（超过站点的级时 $E(B)$ 已经放不回站点），$e=\mathbf V_{\omega+i+1}$ 是许可的值，$b\times e\notin\mathbf V_{\omega+i}$。∎ 〔推导〕

说明：
- 论证只用到 $J$ 一点、$a=T$，所以让 $\ell$ 依赖 $j$、把 $a$ 限制在某些环上都没有用。
- 源码的 $r$ 与 Čech 次数 $m$ 不改变结论，在 $m=0$ 处用同一个赋值。
- 程序试了 35 种 $\ell$，包括 $\mathrm{rk}\,a+\mathrm{rk}\,J+\mathrm{rk}\,T+c$ 与带 $n$ 的线性式，全部拒绝〔精确：hotspots〕。
- 这是对骨架说的，标法只能用骨架里写出的性质。真实的包络还有别的性质（是测试环，映射可以延拓），它们在同构下不变，我没有把它们写进赋值〔未核〕。意见第 5.4 节对第 1、2 条给了补法的概要：把 $E_0(B)$ 换成同构的副本，环结构、自然性与延拓性质随同构搬过去；第 3 条对真实源码没有核对〔按意见补〕。
- 把 $E$ 的构造内联进来，或者换一个见证，是改证明，不在命题的范围里。见证换成“选出来的那一个”、级写成它自己的层数，也不够：$J$ 无限时 $B$ 这一族仍可以无界，包络就离开站点。缺的是对 $j$ 公共的界；它可以由层变元给出（第 5.4.2 节），也可以写成选择定义的层函数（第 5.4.3 节）〔按意见补〕。

#### 5.4.2 添一个层变元就通过

```lean
def IsRelAffine⟨v⟩ (f : X ⟶ Y) := ∀ a (g : h_a ⟶ Y), ∃ b : CommRingCat⟨ω⟩↾(rk a + v), (h_b 表示 a ×_Y X)
def IsCohomContinuous Λ X := ∀ v, ∀ J D c, … → (∀ j, IsRelAffine⟨v⟩ (D j).hom) → ∀ r, …
-- of_atlas 第 108 行：induction' n with _ ih generalizing v D
```
$v$ 对全体 $j$ 是同一个。设 $r$（106 行）的见证代价是 $w$，$s=\mathrm{rk}\,J+\mathrm{rk}\,T+v$。逐行：

| 行 | 对象 | 级 |
| --- | --- | --- |
| 109–111 | $B_j$ | $\mathrm{rk}\,T+v\le s+1$ |
| 112 | `Option.rec (colimit B) B` | $\mathrm{Option}\,J\to\mathrm{Type}\langle s+1\rangle$ |
| 112 | $E$ | $\mathrm{Type}\langle s+1\rangle\to\mathrm{Type}\langle\max(\mathrm{rk}(\mathrm{Option}\,J)+1,s+3)\rangle$；真实的包络要把 $3$ 换成更大的常数 |
| 129、134 | 第一次取见证再作张量积 | $\mathrm{rk}\,a+v+w$，与 $E(B_j)$ 的层数取最大 |
| 133 | 对 $m$ 归纳的第 $m$ 个投影 | 再加 $m\,w$ |
| 125 | 归纳假设 | 用在 $v'=v+(m+1)\,w+s+3$，与 $j$ 无关 |

骨架 `atlas` 与写进 $r$、$m$ 的 `atlas_full` 都通过，裸类型与打包的环都查过；漏掉 $m\,w$ 被拒绝；擦掉层变元以后与只改标注的版本逐字相同。下游的三种用法也写进骨架并通过：一族子函子用同一个 $v$（71–77 行），与相对仿射的 $q$ 复合时层变元相加（63–64 行），有公共 $v$ 的一族见证的乘积回到站点（`ValuativeDensity.lean` 559–572）。〔精确：hotspots〕

与复核第 3.5 节的改法相比：不需要“界住整族的类型 $U$”，包络 $E$ 也不必公开。与源码相比至少有两条引理要重证或改陈述〔按意见改〕。第一条：`AcyclicTests.lean` 38–39 的 `IsRelAffine.comp` 引用库里“这类态射对复合封闭”的实例〔读源码〕〔凭记忆〕，固定 $v\ge1$ 时它是假的，要直接证成 $u,v\mapsto u+v$。反例：域扩张 $K\subset B\subset C$，势依次是 $\beth_{r-1}$、$\beth_{r+v-1}$、$\beth_{r+2v-1}$，取 $h_C\to h_B\to h_K$。非零的 $K$-代数 $A$ 含 $K$，$\mathrm{rk}\,A\ge r$，$A\otimes_KB$ 有层数不超过 $\max(\mathrm{rk}\,A,r+v)$ 的副本，所以第一步的代价不超过 $v$，第二步同理；合起来沿恒等拉回得到 $C$，任何副本的层数至少是 $r+2v$〔推导〕。第二条是 `map`（$B\to C$ 是环映射时 $h_C\to h_B$ 相对仿射）：原稿说它固定 $v$ 时仍为真，是错的。取 $B=K$ 是域，沿恒等拉回得到 $C$，$C$ 可以任意大，所以固定 $v$ 时为假；它的代价是 $\mathrm{rk}\,C$ 加常数，要改陈述。它就用在热点 1 自己的第 134 行，另见第 99 行与 `ValuativeDensity.lean` 564。骨架把这笔代价记在 $\mathrm{rk}\,E(B_j)$ 上，所以上面的“通过”不变〔按意见改〕。`baseChange`、`of_isIso` 固定 $v$ 时仍然为真，库里的证明能不能照抄没有查〔未核〕。

#### 5.4.3 不添层变元也行：用选择定义的层函数〔按意见补〕

这份证书是第二位读者给的（意见第 1.5 节）。令
$$P(D,N):=\forall j\,a,\ \exists b{:}\mathrm{Type}\langle\mathrm{rk}\,a+N\rangle,\ \mathrm{Rep}(D_j,a,b),\qquad L(D):=\epsilon N.\,P(D,N),$$
$\epsilon$ 是由 `Classical.choice` 得到的选择算子。把假设标成 $\forall j\,a,\exists b{:}\mathrm{Type}\langle\mathrm{rk}\,a+L(D)\rangle,\mathrm{Rep}(D_j,a,b)$。
- $L(D)$ 是 `Nat` 项，对全体 $j$ 是同一个数，只写在级里。所以陈述只加了标注，擦掉就是原文。
- $P(D,L(D))\leftrightarrow\exists v,P(D,v)$。所以它与“存在公共的 $v$”是一回事，两种标法的陈述互相推出，下游的负担相同。
- 归纳步照原文造出 $P(D',N')$，$N'$ 写得出来；再插一步 $P(D',N')\to P(D',L(D'))$，然后用归纳假设。插的这一步擦掉标注以后是 $X\to X$。证明的文字多了一步，所以它不在命题 5.2 的范围里。
- 骨架把“相对仿射”当场展开了。源码的 `IsRelAffine` 是一条定义（`AcyclicTests.lean` 33），要在陈述里展开它，或者给定义添一个可擦去的层参数。

短的骨架、照源码写全的骨架（含 $r$ 与 Čech 次数 $m$）与下游三种用法都通过，裸类型与打包的环都查过，一个层变元也没有；去掉插的那一步、对每个 $j$ 各取一个 $L$、漏掉 $m$ 倍的代价，都拒绝；陈述擦掉标注以后与 `atlas_full` 逐字相同。〔精确：review/level_by_choice，$16$ 项〕这份证书只有第二位读者一个人写过；归档时把上面四步的推理看过一遍，程序重跑通过。

### 5.5 骨架是否忠实于那几行 Lean

| 骨架 | 与源码的差别〔读源码〕 | 影响 |
| --- | --- | --- |
| 归档 `hot2` | 省去三张图里的 $B_1,B_2$、引理的第二次使用、赋值环、`hy` 与测试环；归纳写成普通归纳，源码是强归纳 | 前几样在 `descent` 里补全了。强归纳的动机在 `Prop` 中，级相同 |
| 归档 `hot1` | 归纳直接量在环的族 $B:J\to\mathrm{Type}$ 上；源码量在函子上，$B$ 是从 `d` 取出的 | **不忠实**。标成有界族就通过，但那不说明源码。`atlas`、`atlas_full` 照源码写 |
| 归档 `hot3`、`testover` | 环写成裸类型 | `PadicTest` 的 `Cell` 本来就是裸类型的族；其余用打包的写法另查了一遍 |
| 三种环的写法 | 环只留一个运算，公理是证明，省去 | 运算 $X\to X\to X$ 的层数不超过载体，其余运算同理 |
| 包络 | 省去 `MvPolynomial`、`SolutionName` 与它们的理想 | 真实的抬高更大，$E(S)$ 仍有限，改变的只是常数 |
| `colimit` | 写成 $\Sigma$ 的商，关系取恒真 | 层数不受影响。真实的环余极限由生成元与关系造出〔凭记忆〕，代价有限，只改变常数 |
| 张量积 | 写成乘积 | 层数都是两者的最大值，至多差常数〔凭记忆〕 |
| 热点 3 的理想〔按意见补〕 | `TestCover.lean` 73–85 的理想取在解的多项式环 $P=$ `MvPolynomial (SolutionName B) B` 上，不在 $B$ 上；归档的 `hot3` 也省去了 | 界多一个常数，仍与指标无关 |
| 热点 1 的包络〔按意见补〕 | 源码的包络是自函子，带自然变换 $\theta:\mathbb 1\to E$；带层变元的骨架里 $E$ 从低层到高层，没有 $\theta$ | 写成真实的副本时，$\mathbb 1$ 要换成两层之间的包含函子；类型层没有变化 |
| 热点 1 的 $\mathrm{Rep}$〔按意见补〕 | $\mathrm{Rep}(D_j,a,b)$ 省去了点 $g:h_a\to Y$ | 取定 $g=q$，论证照搬 |

---

## 6. 代价，与下游能不能接上

**代价付在哪里。** 固定层时约束 $\ell\ge\ell+2$ 无解。现在通过，是因为四样东西变了。
1. 陈述量在极限级上：“对每个层数有限的环”。站点 $\mathrm{PerfectAlg}\langle\omega\rangle$ 自己在 $\omega+1$，它上面的函子在 $\omega+2$ 以上。定理 S 的 $n$ 要压住这些级，用到的层比把一切放在低层时多。
2. 结论里的对象高两层，$B$ 只有 $\mathrm{rk}\,a+2$ 的界。凡是要求 $B$ 与 $a$ 同层的地方都接不上，只能接“对一切有限层”的量词。
3. 站点对**无界的**可数族的和、积、余极限不封闭。
4. 热点 1 的假设变强：见证的代价要对全体 $j$ 有公共的界。

**下游。**〔读源码〕，没有逐行标注：

| 结论 | 谁在用 | 能不能接上 |
| --- | --- | --- |
| 极大元引理 | 只有 `VDescent.lean` 241 | 能，见第 5.1 节的表 |
| `isCover_of_points` | 只有 `AlmostAcyclic.lean` 67 | 能，前提是热点 3 的标法。那里的归纳也量在 $\mathrm{PerfectAlg}\langle\omega\rangle$ 上：62 的覆盖、68 的 Čech 幂（同一个环的有限次推出）、69 的归纳假设都只要层数有限 |
| `PadicTest` 的覆盖 | `TestCover.lean` 116–126 的归纳 | 能；归纳假设用在 $\coprod_{i\le m}c$ 的商上，成员是同一个环，层数有限 |
| 包络引理 | `ContinuityAtlas.lean` 112、`LerayHirschBasis.lean` 94 | 后者能。前者的族要由层变元给出公共的界 |
| `IsCohomContinuous` | `ProperFunctors.lean` 94、`ValuativeDensity.lean` 542 与 545，以及 `FieldExtension`、`ProperBaseChange`、`CrystallineCohomology` 各处 | 复核第 3.6 节说这些表示环都是 $A\times A$ 的子商，或 $A\otimes S'$ 的子商，$S'\subseteq T$。前者不超过 $\mathrm{rk}\,A$ 加常数，后者不超过 $\mathrm{rk}\,A+\mathrm{rk}\,T$ 加常数，所以应当有公共的 $v$。`ConnectedComponents.lean` 204–205 的假设也要添 $v$。我没有逐处验证〔未核〕 |

**库里的实例。** “环范畴有一切小余极限”在 $\mathrm{CommRingCat}\langle\omega\rangle$ 处是假的（$\mathbb N$ 指标、层数无界的族）。复核第 7.2 节列了用到它的地方。用限制类型可以写出真的版本：对有界的图 $F:(J\Rightarrow C)\restriction\omega$ 有余极限。把库的证明改到这个版本要做多少工作，没有查〔未核〕。

没有一处把函子取值的那一级放回站点，这一点复核第 3.1 节查过，本文没有改变它。

---

## 7. 凭记忆的事实

下面各项没有查源码或文献。第一项记错时，定理 S 与定理 V 对写出的演算仍成立，但它与真实 Lean 的联系要重查。最后一项是标准事实，只用在命题 4.1。其余各项记错时，影响的是“骨架是否代表真实源码”，不影响第 2 至 4 节。
- Lean 核的描述，照判据第 2、3 节，那里也标着只凭记忆。
- `CommRingCat`、`CommAlgCat`、`ObjectProperty.FullSubcategory` 是结构体，对象含载体与运算。`PerfectAlg` 与 `CommAlg` 自己的定义读过源码（`ValuativeDensity.lean` 390、`LocalTerms.lean` 37）。
- `Localization`、商环、子环、张量积、`PerfectClosure`、`Polynomial`、`MvPolynomial`、`Finsupp` 的构造与层数代价。
- `zorn_le_nonempty₀`、`Maximal` 的陈述；`Matrix.vecCons`（即 `![_]`）由 `Fin` 上的分情形定义。
- `Functor.relativelyRepresentable` 的定义由“存在表示拉回的对象”给出，它对复合封闭是一个实例；`Functor.essImage`、`liftFunctorCompIso` 的写法。
- 环的余极限由生成元与关系造出；`HasColimitsOfShape` 一类的实例对一切小图成立。
- 哥德尔第二不完备定理。

---

## 8. 没做成的

- 没有在 Lean 里试过任何一处。第 5 节的“通过”都只到骨架；真实源码里的库引理要有相应的带级副本，一份也没有做。
- 没有给四处热点以外的代码标级。整条证明能不能通过判据，本文不下结论。
- `IsCohomContinuous` 的下游没有逐处找出公共的 $v$。〔归档后补记〕已另文逐处找出：`rh-sentence-level-functions-downstream.md`。十处都有公共的界；要带上界的声明比第 5.4.2 节点名的两条多。
- 三张图、赋值环、`exists_cell_over` 的层数代价只从源码的构造读出，没有逐条推导。
- 更长的塔只到概要（第 3.6 节）。
- 检查器只检查写好的层函数，不会找层函数。对常数级变元仍用命题 7.1 的迭代。
- 玩具检查器的已知不足：(X1)–(X4) 照旧没有实现；(O2) 只用语境里的变元；连续的 $\Pi$ 逐个变元取上界，不会先用内层的假设；`rk (R j)` 在 $R$ 是递归子时会归约，丢掉 $R$ 的动机里写的界，这时要改用层变元；没有“$\mathrm{rk}(A\to\mathrm{Prop})\ge\mathrm{rk}\,A+1$”这类下界规则。后几条只造成误拒。意见第 3.2、3.3 节另查出：递归子写着的级不查形成条件（它只限制动机，动机另外查过）；归纳类型的级写成层函数时程序崩溃；动机是变元、递归子的级是层函数时没有把级一起代入，会误拒〔按意见补〕。
- 归档前只有一位读者复核过（见篇首）。判据的定理 5.1、定理 S、定理 C 与定理 M1 本文与意见都当作已知，没有人在这里重推。

---

## 9. 程序

在 `rh-sentence-level-functions-check/` 里运行 `python3 -B run_all.py`。只用标准库，一次一个进程，不写文件，不联网。归档时按归档的布局重跑：`run_all.py` 全部 34 项，0 项与期望不符，约六分钟（四核机器，同时在跑别的任务）；`review/` 里的程序的重跑见意见第 10 节。

- 归档的两个目录原地使用，不另存副本：`rh-sentence-lean-fragment-criterion-check/` 的程序与 `lib.py`，`rh-sentence-frozen-proof-level-survey-check/` 的 `toys*.py`。`run_orig.py` 让归档的程序改用新的检查器。归档的 13 个程序在新旧两个检查器上输出逐字相同，所以原有样例的接受与拒绝都没有变；归档的 16 种改坏的规则在新检查器上仍各自失败，失败里有指定的那一条。
- `terms.py`、`checker.py` 是改过的检查器，改动处标“[新]”，注释里的规则名就是第 2 节的规则名。`vlib.py` 是新样例共用的小库。
- 归档时照意见补了检查器的两处，标“[补]”：层函数的系数必须是自然数；限制类型里面的项先查类型再归约。补之前，前一处使检查器接受把 `Tow` 的数据全部放进 `Type⟨1⟩` 的环境（`review/atk_neg.py`）；后一处没有找到害处。本文的程序没有一次碰到负系数（`review/count_fix_hits.py`），补上以后五个新程序的输出与补之前逐字节相同。
- `new_tests.py`：93 条样例，两侧都有。
- `new_reject.py`：第 4.2 节。`new_broken.py`：第 4.3 节，13 种放宽。
- `new_rank_check.py`：11 项。随机造 1500 个带 $n$、$m$ 的类型，代入 $0$ 到 $3$ 以后用旧检查器重算，24000 次比较，其中 3728 次在 $\omega$ 以上，全部相等；`rk` 与有界族另比较 3584 次，全部相等；有界和与逐个代入相等；第 5.0 节的势。
- `hotspots.py`：第 5 节，48 行。
- `review/` 是第二位读者的程序，说明在意见第 9 节：`atk_neg.py`、`atk_checker_gaps.py`（检查器的两处漏洞，补之前与补之后各跑一遍）、`atk_inter.py`（71 条环境，手工判定与检查器相比）、`fuzz_sem.py`（不借用检查器，在模型里取样本核对层数）、`level_by_choice.py`（第 5.4.3 节）、`count_fix_hits.py`。

这些程序说明规则写得可以执行、例子算得与正文一致。它们不是可靠性的证明。
