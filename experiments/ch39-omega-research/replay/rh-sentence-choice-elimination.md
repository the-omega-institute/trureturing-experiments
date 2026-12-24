# 选择消去：从两座类型塔的理论加选择的推导中消去选择

条件元定理分两步。M1 是选择消去：由 $\mathcal T$ 加选择证明目标句 $\Phi$，得 $\mathcal T\vdash\Phi$；这是本文的定理。M2 由 $\mathcal T\vdash\Phi$ 得零公理 Lean 中的闭项，见同目录的 [`rh-sentence-zero-axiom-interpretation.md`](rh-sentence-zero-axiom-interpretation.md)，下称**解释说明**。

全文手工推导，没有机器检查，没有读任何文献原文。以找错为目的的独立复核见同目录的 [`rh-sentence-choice-elimination-review.md`](rh-sentence-choice-elimination-review.md)，下称**复核**；它没有发现实质错误，指出八处缺步与写法问题，这些已经补进本文，补入处标 〔复核补〕。标 〔只凭记忆〕 处是教科书结果，本文没有核对原文；用到时写明用在哪一步。每节末尾标明等级：〔推导·完整〕步骤全部写出；〔推导·概要〕给出构造与关键步骤，常规验证略去；〔未证〕。

文中“先前草稿”指写出这两篇说明之前对系统 $\mathcal T$ 的一份文字描述，“先前的尝试”指一份留有缺口的选择消去草稿；两者都没有归档，本文不依赖它们。

## 0. 陈述与路线

**结论。** M1 成立：若 $\mathcal T$ 加选择证明目标句 $\Phi$，则 $\mathcal T$ 证明 $\Phi$。

### 0.1 系统

$\mathcal T$ 取解释说明第 1.1–1.3 节的写法，下文引用其公理编号 (T0)–(T7)。它是先前草稿中那个系统（不含选择）的修正版，必要的修正有两处（解释说明第 1.4 节的 C2、C5）：
- 概括 (T5$_i$) 中 $X$ 不在定义公式 $\varphi$ 中自由出现，否则有罗素悖论；
- 归纳 (T7) 的变元只跑自然数，否则取 $\varphi(n):\equiv\mathrm{Nat}(n)$ 得矛盾。

其余六处消歧对 M1 没有影响。

**记号。** 层 $k$ 指 $\mathrm{Lv}_0(\cdot,k)$（第一座塔，有限层），层 $\omega+k$ 指 $\mathrm{Lv}_1(\cdot,k)$（第二座塔）；层号 $k$ 都可以是变元。$N$ 是层 0，即自然数。配对用库拉托夫斯基对 $\langle x,y\rangle:=\{\{x\},\{x,y\}\}$：$x,y$ 同在层 $\nu$ 时它在层 $\nu+2$，公式不含层号。

**有界片段 $\mathcal T_n$**（$n$ 是元层面的数）：同一语言；(T0)–(T4)、(T5$_0$)、(T6$_0$)、(T7) 照旧；(T5$_1$)、(T6$_1$) 只取 $k=0,\dots,n-1$ 的固定实例；另加 $\mathrm{Lv}_1(x,k)\to k\le n$。它的层是 $0,1,2,\dots$（层号是变元）以及 $\omega,\omega+1,\dots,\omega+n$。

### 0.2 选择原理

语言加一个二元谓词 $\prec$。$\mathcal T(\prec)$、$\mathcal T_n(\prec)$ 指概括与归纳的公式允许含 $\prec$。

- ($\prec$-loc)　$x\prec y$ 蕴含 $x,y$ 在同一层。
- (GWO$_\lambda$)　$\prec$ 在层 $\lambda$ 上是严格线序，层 $\lambda+1$ 的每个非空集合有 $\prec$-最小元。

$\mathrm{AC}^+$：($\prec$-loc)，以及两座塔每一层的 (GWO)，层号是变元（$\forall^{\mathrm n}k$ 的一条公理）。
$\mathrm{AC}^+_n$：($\prec$-loc)，每个有限层（层号是变元）以及 $\omega,\dots,\omega+n-1$ 的 (GWO)。

**引理 0.1（$\mathrm{AC}^+$ 推出良序与选择模式）.** $\mathcal T(\prec)+\mathrm{AC}^+$ 证明：
1. (WO)：对两座塔的每一层 $\lambda$（层号是变元），有层 $\lambda+3$ 的 $R$，使 $\langle x,y\rangle\in R$ 是层 $\lambda$ 的良序。
2. (CS)：设 $\varphi$ 任意，每个层 $\alpha$ 的 $x$ 都有层 $\beta$ 的 $y$ 使 $\varphi(x,y)$。下列情形有编码函数 $f$ 的对象 $F$，使每个 $x$ 满足 $\varphi(x,f(x))$：
 (i) $\alpha=\omega+k+a$，$\beta=\omega+k+b$，$a,b$ 是固定数字，$k$ 可以是变元；
 (ii) $\alpha,\beta$ 中至少一个是有限层（层号可以是变元），另一个是有限层或固定的 $\omega+j$。
3. 见证的层号随 $x$ 变化时，$x\mapsto(\text{最低层号},\ \text{该层中}\prec\text{-最小的见证})$ 是可定义的函数，可以用在 (T5)(T7) 的公式里。

证明。
1. 用 (T5) 取 $R:=\{\langle x,y\rangle:x,y\text{ 在层 }\lambda,\ x\prec y\}$，配对的单射性由外延得到。
2. 令 $f(x)$ 为满足 $\varphi(x,y)$ 的层 $\beta$ 对象中 $\prec$-最小的。最小元存在，因为 $\{y:\varphi(x,y)\}$ 是层 $\beta+1$ 的非空集合。
 - (i)：不妨 $a\le b$，$x$ 取 $b-a$ 次单点集升到层 $\omega+k+b$，次数固定。$F$ 是这些对的集合，在层 $\omega+k+b+3$。
 - (ii)：有限层对象 $z$（层 $m$）先换成 $\iota(m,z)$，再取固定次单点集升到 $\omega+j$（两者都是有限层时 $j=0$）。$F$ 在层 $\omega+j+3$。
3. 由 (T7) 有最低层号，再用 (GWO)。∎

说明。
- (a) **与配对的写法无关。** 设 $c(x,y)$ 是任何有公式定义的编码，值在某一层 $\mu$。$\{c(x,y):x\prec y\}$ 与 $\{c(x,f(x))\}$ 都由 (T5) 直接取出，在层 $\mu+1$。先前草稿用同层配对，把良序和 $F$ 写成“高一层的对象”。同层配对在 $\mathcal T$ 中有统一的公式定义（〔复核补〕，构造见复核第 3 节 G1），所以这种写法的实例也由 $\mathrm{AC}^+$ 推出，证明不变。这里用库拉托夫斯基对，是因为它的公式不含层号。
- (b) 有限层之间的升层 $(d,x)\mapsto\{^dx\}$（$d$ 次单点集）可以经 $\iota$ 在层 $\omega$ 上对 $d$ 递归，统一定义，层号与 $d$ 都可以是变元。
- (c) 第二座塔中 $\alpha,\beta$ 的层差是变元时（以及一个是有限层、另一个是 $\omega+k$ 而 $k$ 是变元时），没有统一的升层（推论 7.4）。(CS) 在这些情形要把 $x$ 与 $f(x)$ 编成同一层的一个对象。只要 $\mathcal T(\prec)+\mathrm{AC}^+$ 相容，就没有公式能定义这样的单射编码（〔复核补〕，复核第 5 节攻击 3 的引理），所以这两类实例写不成 $\mathcal T$ 的公式。第 3 条给出的可定义函数是这时能陈述的形式，用起来不弱：它就是选择函数本身，只是不作为对象。

下文说“选择模式”，指 (WO) 与第 2 条列出的 (CS) 情形〔复核补：原稿没有写明范围〕。

### 0.3 定理

**低层句子**：量词只有 $\forall^{\mathrm n},\exists^{\mathrm n}$ 与对层 1 对象的量词 $\forall X(\mathrm{Lv}_0(X,1)\to\cdot)$、$\exists X(\mathrm{Lv}_0(X,1)\wedge\cdot)$，函数符号只用 $0,S,+,\cdot$ 且只作用在数项上；原子公式只有数项的等式，以及数项属于层 1 变元〔复核补〕。算术句是只有前一种量词、不含 $\in$ 的低层句子。解释说明第 9.1 节的 $\Phi$ 是低层句子。

> **定理 M1.** 设 $\psi$ 是算术句，或 $\psi$ 是解释说明的 $\Phi$。若 $\mathcal T(\prec)+\mathrm{AC}^+\vdash\psi$（特别地，若 $\mathcal T$ 加 (WO) 与引理 0.1 第 2 条列出的 (CS) 情形证明 $\psi$），则 $\mathcal T\vdash\psi$。

> **定理 B（层号有界化）.** 设 $\psi$ 是低层句子。若 $\mathcal T(\prec)+\mathrm{AC}^+\vdash\psi$，则有 $n$ 使 $\mathcal T_n(\prec)+\mathrm{AC}^+_n\vdash\psi$。

> **定理 A（有界情形的内模型）.** 对每个 $n$ 有 $\mathcal T$ 的公式 $\mathbf M_n(x)$、$x\prec^{\mathbf M}y$ 与函数解释 $f^{\mathbf M}$，使 $\mathcal T$ 证明 $\mathcal T_n(\prec)+\mathrm{AC}^+_n$ 的每条公理相对化到 $\mathbf M_n$ 的形式。所以 $\mathcal T_n(\prec)+\mathrm{AC}^+_n\vdash\psi$ 推出 $\mathcal T\vdash\psi^{\mathbf M_n}$。$\mathbf M_n$ 是传递的，$\in$ 是真的属于关系，$N\subseteq\mathbf M_n$。

> **定理 N（为什么要有定理 B）.** 设 $\mathcal T$ 相容。$\mathcal T$ 中没有公式 $\mathbf M,\prec^{\mathbf M}$，使 $\mathcal T$ 证明 $\mathbf M$ 是含第二座塔每一层的传递内模型，且 $\prec^{\mathbf M}$ 良序它的每一层（准确陈述见第 7 节）。所以定理 A 的办法不能直接用到整个 $\mathcal T$。

**M1 由 A、B 推出：**

```text
𝒯(≺) + AC⁺ ⊢ ψ                          （含 𝒯 加选择模式 ⊢ ψ，引理 0.1）
   │  定理 B（第 1 节，元层面）：把第二座塔的变元层号折叠到有界范围
   ▼
有 n：𝒯_n(≺) + AC⁺_n ⊢ ψ
   │  定理 A（第 2–5 节，在 𝒯 内部）：逐行相对化到内模型 M_n
   ▼
𝒯 ⊢ ψ^{M_n}
   │  第 6 节（在 𝒯 内部）：ψ 是算术句或 Φ 时，ψ^{M_n} ↔ ψ
   ▼
𝒯 ⊢ ψ  ──── ψ = Φ 时接 M2 ────▶  L0 中类型为 ∀ m, Rψ m = true 的闭项
```

### 0.4 与 M2 的接口

两种接口都可以用，都不要求 $\mathcal T\vdash\Phi\leftrightarrow\Phi_{\mathrm{ar}}$：
- 前提给的是 $\Phi$（解释说明用层 1“最小闭集”写的句子）：M1 直接给出 $\mathcal T\vdash\Phi$，接 M2。第 6.2 节证明 $\Phi^{\mathbf M_n}\leftrightarrow\Phi$。
- 前提给的是纯算术写法 $\Phi_{\mathrm{ar}}$（只含自然数量词）：M1 对一切算术句成立，给出 $\mathcal T\vdash\Phi_{\mathrm{ar}}$。同目录的 [`rh-sentence-arithmetic-interface.md`](rh-sentence-arithmetic-interface.md) 证明 $\mathcal T\vdash\Phi\leftrightarrow\Phi_{\mathrm{ar}}$，所以两种前提其实等价；本文不依赖那份证明。

### 0.5 元理论

- 定理 A 与第 6 节是 $\mathcal T$ 内部的证明，推导之间的变换是对推导逐行进行的语法操作，原始递归。
- 定理 B 在本文中用可数一阶语言的紧致性定理证明，只断言 $n$ 存在，不给出 $n$ 的上界。M1 的结论“若有推导 $d$，则有推导 $d'$”因此只是存在；给定 $d$，$d'$ 可以逐个枚举 $\mathcal T$ 的推导找到。若 $d$ 本来就只用固定的第二座塔层，可以跳过定理 B，直接用定理 A。
- 定理 N 用到 ZFC 中的饱和模型，但它不在 M1 的证明链上。

### 0.6 为什么走这条路

- **参数化的可定义闭包**：需要先有良序作参数，$\mathcal T$ 里没有。
- **解释进已知系统**：已知系统的选择消去同样要造可构造层级；原文没读，不能引用。
- **反射加完备性**：单独用它仍要在模型里造满足选择的内模型。本文只在定理 B 用到元层面的模型，剩下的有界情形用内模型。
- **先前的尝试**：用名字编码 $L$，靠“$V=L$ 的 $\Sigma_1$ 定义”做凝聚，缺口就在这里。本文的层级由带类型的真集合组成，凝聚靠显式封闭的包，两处都不出现。那份尝试对变元层号的推广，在第二座塔上做不成（第 7 节）。

〔推导·完整〕：引理 0.1。

---

## 1. 定理 B：第二座塔的层号可以有界化

想法。第二座塔里，$\in$ 与 $\prec$ 只连同层或相邻层，除此以外各层之间没有关系，只有层号本身受算术约束。所以一个公式只能“看见”变元所在层附近的有限窗口，加上每个层号处窗口的局部理论。取一个第二座塔很长但有界的模型，用鸽巢原理找到两个局部理论相同的层号 $K_1<K_2$，把 $[K_1,K_2)$ 这一段周期地重复下去，就得到第二座塔无界的模型。自然数与有限层一点没动。

### 1.1 局部公式

**局部公式**由原子公式 $y=y'$、$y\in y'$、$y\prec y'$ 用联结词与量词构成，每个变元 $y$ 带一个标签 $m(y)\in\mathbb Z$（元层面的整数）；半径是标签绝对值的最大值。给定基点 $j\in N$，标签为 $m$ 的变元取层 $\omega+(j+m)$ 的对象；$j+m<0$ 或该层不存在时，那一层按空处理，存在量词取假，全称量词取真。记作 $\models_j\theta(\bar y)$。

对固定的 $\theta$，“$\models_j\theta(\bar y)$”是 $\mathcal T(\prec)$ 的语言中以 $j,\bar y$ 为自由变元的公式。没有自由变元的叫**局部句子**。把全部标签加 $m$ 得到 $\theta^{(m)}$，则 $\models_{j+m}\theta\Leftrightarrow\models_j\theta^{(m)}$（只要 $j+m\ge0$）。

### 1.2 起点模型

设定理 B 的结论不成立：对每个 $n$，$\mathcal T_n(\prec)+\mathrm{AC}^+_n\nvdash\psi$。由完备性定理取模型 $\mathfrak A_n\models\mathcal T_n(\prec)+\mathrm{AC}^+_n+\neg\psi$。

**引理 1.1.** 有结构 $\mathfrak A$ 与它的自然数 $K_1,K_2,K$，满足：
1. $\mathfrak A$ 满足 (T0)–(T4)、(T5$_0$)、(T6$_0$)、(T7)（公式可含 $\prec$），满足 $\mathrm{Lv}_1(x,k)\to k\le K$，并且对**每个** $k<K$ 满足 (T5$_1$)、(T6$_1$)；满足 ($\prec$-loc)，一切有限层的 (GWO)，以及一切 $k<K$ 的 (GWO$_{\omega+k}$)；满足 $\neg\psi$。
2. $K_1$、$K_2-K_1$、$K-K_2$ 都大于每个标准自然数。
3. 对每个局部句子 $\theta$，$\mathfrak A\models_{K_1}\theta$ 当且仅当 $\mathfrak A\models_{K_2}\theta$。

证明。加常元 $c_1,c_2,c$，把 1–3 写成一阶公式的集合 $\Sigma$，$K_1,K_2,K$ 换成 $c_1,c_2,c$（第 1 条中“每个 $k<K$”写成 $\forall^{\mathrm n}k<c$；第 2 条是无穷多条 $c_1>\bar m$、$c_2>c_1+\bar m$、$c>c_2+\bar m$）。由紧致性定理，只要每个有限子集有模型。

有限子集只涉及有限个 $m$（都小于某个 $t\ge1$）和有限个局部句子 $\theta_1,\dots,\theta_s$。取 $n:=t(2^s+2)$，在 $\mathfrak A_n$ 中令 $c:=n$。$\mathfrak A_n$ 中小于 $n$ 的自然数恰是 $0,1,\dots,n-1$（由 (T2)(T7)），所以 $\mathcal T_n$ 的固定实例给出“每个 $k<c$”的形式。考虑 $2^s+1$ 个点 $j_i:=ti$，$1\le i\le2^s+1$。每个点给出 $(\theta_1,\dots,\theta_s)$ 的一组真假值，只有 $2^s$ 种，所以有 $i<i'$ 使两组相同。令 $c_1:=j_i$，$c_2:=j_{i'}$，则 $c_1\ge t$，$c_2-c_1\ge t$，$c-c_2\ge t$。∎

以下固定 $\mathfrak A$，$N$ 指 $N^{\mathfrak A}$。$\mathfrak A$ 有非标准自然数。两个自然数相差标准数时说它们**相近**；“相近”是等价关系。

### 1.3 折叠

令 $p:=K_2-K_1$（折叠的周期；第 1.4 节把第二座塔变元的个数记作 $q$〔复核补：原稿两处都用 $p$〕）。在 $\mathfrak A$ 中可定义
$$h(k):=\begin{cases}k,&k<K_2,\\K_1+\big((k-K_1)\bmod p\big),&k\ge K_2.\end{cases}$$
称 $K_1+ap$（$a\ge1$）为**接缝**；$h$ 的值都小于 $K_2$；$h$ 在接缝处从 $K_2-1$ 落回 $K_1$，其余处 $h(k+1)=h(k)+1$。$p$ 与 $K_1$ 都非标准，所以两个不同的接缝不相近，标准数不与接缝相近。

再定义 $h^*:N\to N$（在元层面定义，一般不可在 $\mathfrak A$ 中定义）：若 $k$ 与某个接缝 $s$ 相近，$k=s+m$，令 $h^*(k):=K_1+m$；否则 $h^*(k):=h(k)$。

**引理 1.2.**
1. 对一切 $k$，$h^*(k+1)=h^*(k)+1$，$K-h^*(k)$ 大于每个标准数。
2. $k$ 是标准数时 $h^*(k)=k$；$k$ 非标准时 $h^*(k)$ 非标准。
3. 对每个局部句子 $\theta$ 与每个 $k$，$\models_{h^*(k)}\theta\Leftrightarrow\models_{h(k)}\theta$（在 $\mathfrak A$ 中）。

证明。1、2 由定义：$h^*(k)$ 或是 $h(k)<K_2$，或是 $K_1+m$（$m$ 标准），后者也小于 $K_2$。3：设 $k=s+m$，$s$ 是接缝。$m\ge0$ 时 $h(k)=K_1+m=h^*(k)$。$m<0$ 时 $h^*(k)=K_1+m$，$h(k)=K_2+m$。由引理 1.1 第 3 条，用于 $\theta^{(m)}$：$\models_{K_1+m}\theta\Leftrightarrow\models_{K_1}\theta^{(m)}\Leftrightarrow\models_{K_2}\theta^{(m)}\Leftrightarrow\models_{K_2+m}\theta$。∎

**折叠模型 $\mathfrak A'$。** 论域是 $\mathfrak A$ 的全部有限层对象（称为**核心**），加上全部的对 $(k,x)$，其中 $k\in N$，$x$ 是 $\mathfrak A$ 的层 $\omega+h^*(k)$ 的对象。
- 核心上的 $\mathrm{Lv}_0,\in,\prec$，自然数上的 $0,S,+,\cdot$，都与 $\mathfrak A$ 相同。
- $\mathrm{Lv}_1((k,x),k')$ 当且仅当 $k'=k$。
- $(k,x)\in(k',X)$ 当且仅当 $k'=k+1$ 且 $\mathfrak A\models x\in X$。（$X$ 在层 $\omega+h^*(k+1)=\omega+h^*(k)+1$，所以这有意义。）
- $(k,x)\prec(k',x')$ 当且仅当 $k=k'$ 且 $\mathfrak A\models x\prec x'$。
- $\mathrm{Lv}_0(u,k)$ 时 $\iota(k,u):=(0,\iota^{\mathfrak A}(k,u))$（$h^*(0)=0$）。
- 函数符号的其余取值一律为 $0$（$\mathfrak A$ 的垃圾值丢掉不用，公理不约束它们）；没有别的属于与 $\prec$ 关系。

### 1.4 翻译引理

$\mathfrak A'$ 的元组写成 $\bar a=(\bar u;(k_1,x_1),\dots,(k_q,x_q))$，$\bar u$ 是核心对象。令 $k_0:=0$。

**模式。** 对标准数 $R\ge1$，$\bar k$ 的 $R$-模式是集合 $\{(i,j,d):0\le i,j\le q,\ \lvert d\rvert\le R,\ k_j=k_i+d\}$。$R$-模式只有有限多种，每一种是关于 $\bar k$ 的算术条件。模式把 $\{0,\dots,q\}$ 分成**簇**：$i,j$ 有三元组相连的传递闭包。同一簇内的差 $k_j-k_i$ 由模式决定，绝对值不超过 $qR$。含 $0$ 的簇记 $c_0$；$i\in c_0$ 时 $k_i$ 是由模式决定的标准数。其他簇 $c$ 取最小编号 $i_c$ 作基点。

**分离公式。** 给定 $R$-模式 $D$，$R$-分离公式是下列两类公式的布尔组合，在 $\mathfrak A$ 中取值：
- (a) $\gamma(\bar u,\bar k,(x_i)_{i\in c_0})$，$\gamma$ 是 $\mathfrak A$ 的语言中的**任意**公式，可以带 $\mathfrak A$ 中的参数；
- (b) 对簇 $c\ne c_0$，$\models_{\ell}\theta((x_i)_{i\in c})$，其中 $\ell$ 是 $x_{i_c}$ 所在的层号 $h^*(k_{i_c})$，$\theta$ 是局部公式，$x_i$ 的标签是 $k_i-k_{i_c}$。

类型 (b) 也是关于 $\bar x$ 的 $\mathfrak A$-公式，因为 $\ell$ 由 $x_{i_c}$ 决定（$\mathrm{Lv}_1(x_{i_c},\ell)$）。

**引理 1.3（翻译）.** 对语言 $\{\in,\prec,\mathrm{Lv}_0,\mathrm{Lv}_1,0,S,+,\cdot,\iota,=\}$ 的每个公式 $\varphi$（变元分为核心变元与第二座塔变元），有标准数 $R$，使对每个 $R$-模式 $D$ 有 $R$-分离公式 $\varphi^D$，对一切模式为 $D$ 的元组
$$\mathfrak A'\models\varphi(\bar a)\iff\mathfrak A\models\varphi^D(\bar u,\bar k,\bar x).$$

证明。先把 $\varphi$ 写成函数符号只以 $f(\bar w)=w'$ 的形式出现，并把每个量词拆成“对核心对象”与“对第二座塔对象”两部分；存在量词够用（全称量词用否定表示）。对 $\varphi$ 归纳。

**(0) 放大 $R$。** 设 $R$ 可用，$R'>R$。$R'$-模式决定 $R$-模式，$R$-簇含在 $R'$-簇中。$R$-簇 $c\ne c_0$ 若含在 $R'$-簇 $c'\ne c_0'$ 中，令 $e:=k_{i_c}-k_{i_{c'}}$（由模式决定的标准数），由引理 1.2 第 1 条 $h^*(k_{i_c})=h^*(k_{i_{c'}})+e$，所以 $\models_{h^*(k_{i_c})}\theta\Leftrightarrow\models_{h^*(k_{i_{c'}})}\theta^{(e)}$，仍是 (b) 类。若 $c$ 含在 $c_0'$ 中，它是关于 $(x_i)_{i\in c_0'}$ 的 (a) 类公式。所以 $R'$ 也可用。

**(1) 原子公式**，取 $R=1$。下面 $v_i$ 指 $(k_i,x_i)$。
- $v_i=v_j$、$v_i\prec v_j$：要求 $k_i=k_j$，由模式读出；成立时 $i,j$ 同簇，化为局部公式 $x_i=x_j$、$x_i\prec x_j$（簇是 $c_0$ 时是 (a) 类）。
- $v_i\in v_j$：要求 $k_j=k_i+1$，同上。
- $\mathrm{Lv}_1(v_i,u)$：$u=k_i$，(a) 类。
- 全是核心变元的原子公式：(a) 类。$\iota(u,u')=v_j$：$k_j=0$ 且 $\mathrm{Lv}_0(u',u)$ 且 $\iota(u,u')=x_j$，此时 $j\in c_0$，(a) 类。函数取垃圾值 $0$ 的情形也是 (a) 类。
- 其余情形恒假。

**(2) 联结词。** 用 (0) 取共同的 $R$。

**(3) 对核心变元的存在量词。** 把 $\chi^D$ 写成 $\bigvee_a\big(\gamma_a\wedge\bigwedge_{c\ne c_0}\theta_{a,c}\big)$，新变元 $u$ 只出现在 (a) 类公式 $\gamma_a$ 中，所以 $\exists u$ 移到 $\gamma_a$ 上，得 (a) 类公式。

**(4) 对第二座塔变元的存在量词。** 设 $\varphi=\exists v\,\chi(\bar u,\bar v,v)$，$\chi$ 对 $R$ 成立，$v=(k,x)$ 编号 $q+1$。取 $R^+:=2R$，设 $\bar k$ 的 $R^+$-模式是 $D^+$。分两种情形，$\varphi^{D^+}$ 是它们的析取。

*近。* 有 $0\le i\le q$、$\lvert d\rvert\le R$ 使 $k=k_i+d$。有限个 $(i,d)$ 逐个处理。$i\in c_0^+$ 时 $k_i$ 是已知标准数，只取 $k_i+d\ge0$ 的 $d$；$i\notin c_0^+$ 时 $k_i>R^+$，自动 $k_i+d\ge0$。$(\bar k,k)$ 的 $R$-模式由 $D^+$ 与 $(i,d)$ 决定：$k-k_j=e$、$\lvert e\rvert\le R$ 等价于 $k_i-k_j=e-d$，而 $\lvert e-d\rvert\le R^+$。同 (0)，把 $\chi$ 的翻译按“$\bar k$ 的 $R^+$-簇，$q+1$ 并入 $i$ 的簇”重新分组，写成 $\bigvee_a(\gamma_a\wedge\bigwedge_c\theta_{a,c})$，$x$ 只出现在 $i$ 所在的那一组。
 - $i\in c_0^+$：$\exists x$ 移到 $\gamma_a$ 上，成为 $\exists x(\mathrm{Lv}_1(x,k_i+d)\wedge\gamma_a)$，$k$ 换成 $k_i+d$。这里用到 $h^*(k_i+d)=k_i+d$（标准数）。
 - $i\in c\ne c_0^+$：$\exists x$ 移到 $\theta_{a,c}$ 上，成为标签 $k_i-k_{i_c}+d$ 的局部量词。这里用到 $h^*(k_i+d)=h^*(k_i)+d$。

*远。* 对一切 $0\le i\le q$，$\lvert k-k_i\rvert>R$；记这个算术条件为 $\mathrm{Far}(\bar k,k)$。此时 $(\bar k,k)$ 的 $R$-模式只由 $D^+$ 决定，$\{q+1\}$ 自成一簇。$\chi$ 的翻译是 $\bigvee_a\big(\gamma_a(\bar u,\bar k,k,(x_i)_{i\in c_0})\wedge\bigwedge_c\theta_{a,c}\wedge\models_{h^*(k)}\theta_a(x)\big)$，$x$ 只出现在最后一项，标签 0。于是
$$\exists v\text{ 远}:\chi\iff\bigvee_a\Big(\bigwedge_c\theta_{a,c}\wedge\exists^{\mathrm n}k\,\big(\mathrm{Far}(\bar k,k)\wedge\gamma_a(\bar u,\bar k,k,(x_i)_{i\in c_0})\wedge\models_{h^*(k)}\exists x\,\theta_a(x)\big)\Big).$$
$\exists x\,\theta_a(x)$ 是局部**句子**。由引理 1.2 第 3 条，$\models_{h^*(k)}$ 可以换成 $\models_{h(k)}$，而 $h$ 在 $\mathfrak A$ 中可定义。所以 $\exists^{\mathrm n}k(\cdots)$ 是 (a) 类公式。再用 (0) 把 $\theta_{a,c}$ 改到 $R^+$-簇上。∎

关键在最后一步：远处的量词 $\exists k$ 需要在 $\mathfrak A$ 中定义“折叠模型的层 $\omega+k$ 长什么样”，$h^*$ 不可定义，但只涉及局部句子，可以用可定义的 $h$ 代替。

### 1.5 折叠模型满足 $\mathcal T(\prec)+\mathrm{AC}^+$

**引理 1.4.** $\mathfrak A'\models\mathcal T(\prec)+\mathrm{AC}^+$，并且 $\mathfrak A'\models\neg\psi$。

证明。
- (T0)–(T4)、(T6)、($\prec$-loc)：由定义，与 $\mathfrak A$ 中相应性质（$h^*(k)<K$，引理 1.2 第 1 条）。
- **(T5$_1$)**：给定 $k$、参数 $\bar p$ 与 $\varphi$。$(\bar k,k)$ 固定，所以模式 $D$ 固定。由引理 1.3，对层 $\omega+h^*(k)$ 的 $x$，$\mathfrak A'\models\varphi((k,x),\bar p)$ 当且仅当 $\mathfrak A\models\varphi^D(\dots,x,\dots)$，右边是带参数的 $\mathfrak A$-公式。由 $\mathfrak A$ 在 $h^*(k)<K$ 处的概括，有层 $\omega+h^*(k)+1=\omega+h^*(k+1)$ 的 $X$ 恰以这些 $x$ 为元素。$(k+1,X)$ 就是所求。
- **(T5$_0$)**：同理，用 $\mathfrak A$ 的 (T5$_0$)。
- **(T7)**：归纳变元 $n$ 是核心变元，参数的层号 $\bar k$ 固定，所以 $\{n:\mathfrak A'\models\varphi(n,\bar p)\}$ 由一个 $\mathfrak A$-公式定义，用 $\mathfrak A$ 的 (T7)。
- **(GWO)**：有限层与 $\mathfrak A$ 相同。层 $\omega+k$ 的 $\prec$ 就是 $\mathfrak A$ 的层 $\omega+h^*(k)$ 的 $\prec$；层 $\omega+k+1$ 的非空集合 $(k+1,X)$，由 $\mathfrak A$ 的 (GWO$_{\omega+h^*(k)}$)，$X$ 有最小元。
- $\psi$ 是低层句子，只涉及自然数、层 1 对象与它们的 $\in,0,S,+,\cdot$，这些在 $\mathfrak A$ 与 $\mathfrak A'$ 中相同。∎

**定理 B 的证明。** 引理 1.4 说 $\mathcal T(\prec)+\mathrm{AC}^+$ 有 $\psi$ 不成立的模型，由可靠性 $\mathcal T(\prec)+\mathrm{AC}^+\nvdash\psi$。∎

### 1.6 说明

- 证明没有用到 $\mathrm{AC}^+$ 的特殊性质。去掉 $\prec$ 与 $\mathrm{AC}^+$，同一论证给出：$\mathcal T$ 的每条低层定理已在某个 $\mathcal T_n$ 中可证。
- $\mathfrak A'$ 不是 $\mathfrak A$ 中的内模型：它的论域用了不可定义的 $h^*$。这与定理 N 相容。
- 对只有第一座塔、没有极限层的系统（下称一座塔的系统 $T$），把核心取成自然数，层 $k$ 当作这里的层 $\omega+k$，同样的论证成立〔推导·概要：没有逐条重写；复核补出了推导，见复核第 8 节〕。

### 1.7 对强度的推论，以及一次自查

**推论 1.5.**
1. $\mathcal T$ 的每条低层定理已在某个 $\mathcal T_n$ 中可证（第 1.6 节第 1 条）。
2. 若每个 $\mathcal T_n$ 相容，则 $\mathcal T$ 不证明算术句“对每个 $n$，$\mathcal T_n$ 相容”。证明：否则由 1，某个 $\mathcal T_m$ 证明它，$\mathcal T_m$ 就证明自己相容，由哥德尔第二不完备定理〔只凭记忆：标准事实〕$\mathcal T_m$ 不相容。
3. 对一座塔的系统 $T$（$\in$ 只连相邻层，没有升层符号），同样每条低层定理已在层号 $\le n$ 的片段中可证，而这个片段可以解释进有限类型论 $Z_n$。所以若 $Z_\omega$ 相容，$T$ **不**证明 $\mathrm{Con}(Z_\omega)$。〔推导·概要〕

第 3 条与一种初看可信的推断相反：“$T$ 能对每个 $d$ 统一定义层 $\le d$ 的满足关系，所以能在内部证明 $\mathrm{Con}(Z_\omega)$，强度与 Zermelo 集合论同级。”赋值要把层号不同的对象放进一个有限序列，需要层号为变元的升层，而它不可定义（第 7.3、7.5 节）。另一条推断“$\mathcal T\vdash\mathrm{Con}(T)$”不受影响：$\iota$ 把第一座塔整个放进层 $\omega$，它的满足关系是固定层上的对象（引理 2.2）。

**自查。** 第 2 条初看可疑，因为 $\mathcal T$ 确实可以对 $n$ 归纳证明：有层 $\omega+n+c$ 的对象 $S_n$，编码一个满的结构，层是 $0,1,\dots,\omega,\dots,\omega+n$（把 $S_n$ 的元素各换成单点集，再加上最高层的全部子集，就得到 $S_{n+1}$）。$S_n$ 按**自己的**自然数系满足 $\mathcal T_{n'}$，$n'$ 是它自己数出的最高层号。要由此推出第 2 条中的句子，还要知道 $S_n$ 的自然数系与 $N$ 同构，并且 $n'$ 对应 $n$。这要把层 0 的对象与层 $\omega+n$ 的对象配对，$n$ 是变元，又需要统一的升层。在折叠模型里，这个对应确实失败：层 $\omega+n$ 是 $\mathfrak A$ 的层 $\omega+h^*(n)$ 的副本，$S_n$ 数出的是 $\mathfrak A$ 中 $h^*(n)$ 处的层数。所以没有矛盾。

〔推导·完整〕：引理 1.1–1.4、定理 B。用到的元层面事实只有可数一阶语言的完备性、紧致性与可靠性定理。推论 1.5 不在 M1 的证明链上。

---

## 2. 固定层上的工具

从这里到第 6 节，全部在 $\mathcal T$ 内部工作，不用选择，不用 $\prec$。固定元层面的数 $n$。除了有限层对象（经 $\iota$ 放进层 $\omega$），所有构造都在固定的层 $\omega+j$ 上进行，$j$ 是数字；下面“层 $\nu$”总指这样的固定层。概括 (T5) 对全部公式成立，所以凡是能用公式定义的、由某一固定层对象组成的类，都是高一层的对象。

### 2.1 编码

- **升层。** $x^{+i}$ 是 $x$ 的 $i$ 次单点集，$i$ 是数字；$x$ 在层 $\omega+j$ 时它在层 $\omega+j+i$。
- **自然数。** $i\in N$ 在层 $\omega+j$ 的代表是 $\underline i:=\iota(0,i)^{+j}$（$j$ 由上下文决定）。
- **有限序列。** 层 $\nu$ 对象的有限序列 $s=(s_0,\dots,s_{m-1})$ 是 $\{\langle\underline i,s_i\rangle:i<m\}$，在层 $\nu+3$。长度 $\lvert s\rvert=m$，$m$ 可以是任意自然数（变元）。拼接记 $s\frown t$。
- **函数与关系**是有序对的集合。涉及不同固定层时，先升到其中最高的一层。
- **对象的代码。** 对层 $\le\omega+n$ 的对象 $x$，令
$$\ulcorner x\urcorner:=\begin{cases}\langle\underline j,\ x^{+(n-j)}\rangle,&x\text{ 在层 }\omega+j\ (j\le n),\\\langle\underline{n+1},\ \iota(k,x)^{+n}\rangle,&x\text{ 在有限层 }k.\end{cases}$$
 代码都在层 $\omega+n+2$，由 (T4c) 与配对的单射性，$x\mapsto\ulcorner x\urcorner$ 是单射。所以“一些层 $\le\omega+n$ 的对象组成的集合”（可以混合各层）用层 $\omega+n+3$ 的对象表示。下文直接说对象的集合，不再写代码。

**引理 2.1（对自然数递归）.** 设 $a$ 在层 $\nu$，$G(i,x)$ 是可定义函数，$x$ 与值在层 $\nu$。则恰有一个函数 $f:N\to\text{层 }\nu$ 满足 $f(0)=a$、$f(i+1)=G(i,f(i))$。

证明。对 $m$ 归纳 (T7)：恰有一个定义在 $\{0,\dots,m\}$ 上的函数 $f_m$ 满足这些等式。取 $f:=\{\langle\underline m,f_m(m)\rangle:m\in N\}$。∎

### 2.2 良序

层 $\nu$ 上的**良序**是层 $\nu+3$ 的对象 $R$：令 $\operatorname{fld}R:=\{x:\langle x,x\rangle\in R\}$，$x\le_Ry:\Leftrightarrow\langle x,y\rangle\in R$；要求 $\le_R$ 是 $\operatorname{fld}R$ 上的（自反）线序，$R$ 不含其他对，并且 $\operatorname{fld}R$ 的每个非空子集（层 $\nu+1$ 的对象）有最小元。$R_{<a}$ 是 $R$ 在 $\{x:x<_Ra\}$ 上的限制，也是良序。

- **(W1) 归纳。** 若对每个 $a\in\operatorname{fld}R$，“$\varphi(b)$ 对一切 $b<_Ra$ 成立”推出 $\varphi(a)$，则 $\varphi$ 在 $\operatorname{fld}R$ 上恒成立。证明：否则取 $\{x\in\operatorname{fld}R:\neg\varphi(x)\}$ 的最小元，矛盾。
- **(W2) 递归。** 设 $G(a,u)$ 是可定义函数，$a\in\operatorname{fld}R$，$u$ 是从 $\{x<_Ra\}$ 到固定层 $\mu$ 的函数，值在层 $\mu$。则恰有一个 $f:\operatorname{fld}R\to\text{层 }\mu$，对一切 $a$ 有 $f(a)=G(a,f\restriction\{x<_Ra\})$。〔复核补〕$G$ 要对一切 $u$ 有定义；下文用到时，$u$ 不合要求或所求的值不存在就取空集。

 证明：$a$ 处的尝试是定义在 $\{x\le_Ra\}$ 上、处处满足等式的函数。由 (W1)，$a$ 处至多一个尝试。存在性也用 (W1)：设每个 $b<_Ra$ 处有（唯一的）尝试 $g_b$，由概括 $u:=\{\langle b,g_b(b)\rangle:b<_Ra\}$ 是对象；由唯一性 $u\restriction\{x\le_Rb\}=g_b$；$u\cup\{\langle a,G(a,u)\rangle\}$ 是 $a$ 处的尝试 $g_a$。最后 $f:=\{\langle a,g_a(a)\rangle\}$。∎

- **(W3) 比较。** 设 $R,R'$ 是层 $\nu$ 上的良序。
 1. $R\not\cong R_{<a}$。若 $f$ 是同构，则 $f(a)<_Ra$；取最小的 $b$ 使 $f(b)<_Rb$，则 $f(f(b))<_Rf(b)$，与最小性矛盾。
 2. $R$ 到 $R'$ 至多一个同构。若 $f\ne g$，取最小的 $a$ 使 $f(a)\ne g(a)$，不妨 $f(a)<g(a)$；$f(a)=g(b)$ 对某个 $b<_Ra$ 成立，$f(b)=g(b)=f(a)$，矛盾。
 3. 恰有一种情形成立：$R\cong R'$；$R\cong R'_{<a'}$ 对某个 $a'$；$R_{<a}\cong R'$ 对某个 $a$。证明：令 $I:=\{\langle a,a'\rangle:R_{<a}\cong R'_{<a'}\}$。由 1，$I$ 是单射函数。若 $f:R_{<a}\cong R'_{<a'}$、$b<_Ra$，则 $f$ 限制为 $R_{<b}\cong R'_{<f(b)}$，所以 $I$ 保序，定义域与值域都是前段。若两者都是真前段 $\{x<_Ra\}$、$\{x<_{R'}a'\}$，则 $I$ 本身是 $R_{<a}\cong R'_{<a'}$，$\langle a,a'\rangle\in I$，矛盾。所以至少一种成立；任意两种同时成立都给出一个良序与自己的真前段同构，与 1 矛盾。∎

- **(W4) 序型的集合。** 令 $\lvert R\rvert:=\{R':R'\text{ 是层 }\nu\text{ 上的良序},\ R'\cong R\}$，在层 $\nu+4$；$\mathcal O_\nu$ 是全部 $\lvert R\rvert$ 的集合。$\lvert R\rvert\triangleleft\lvert R'\rvert$ 指 $R\cong R'_{<a'}$ 对某个 $a'$ 成立（与代表无关）。则：
 1. $\triangleleft$ 是 $\mathcal O_\nu$ 上的严格良序；
 2. 对层 $\nu$ 上的每个良序 $R$，$a\mapsto\lvert R_{<a}\rvert$ 是 $R$ 到 $\{y\in\mathcal O_\nu:y\triangleleft\lvert R\rvert\}$ 的同构。

 证明。严格线序由 (W3)。2：满射是 $\triangleleft$ 的定义；$a<_Rb$ 时 $R_{<a}$ 是 $R_{<b}$ 的真前段，所以保序。良基：设 $Z\subseteq\mathcal O_\nu$ 非空，取 $\lvert R\rvert\in Z$。若没有 $a$ 使 $\lvert R_{<a}\rvert\in Z$，由 2，$\lvert R\rvert$ 最小；否则取 $R$-最小的这种 $a$，$\lvert R_{<a}\rvert$ 是 $Z$ 的最小元。∎

$\mathcal O_\nu$ 的元素是同构类，没有选代表。它的序型比层 $\nu$ 上每个良序都长。

### 2.3 满足关系

固定一个有限的关系语言 $\mathcal L$（第 3.1 节给出）。公式按通常方式编为自然数，初始符号取 $=,\neg,\wedge,\exists$，变元 $v_0,v_1,\dots$。结构 $\mathfrak S$ 是固定层对象的一个非空集合 $D$ 连同各关系（有序组的集合）。

**引理 2.2.** 恰有一个由对 $(e,s)$ 组成的集合 $\mathrm{Sat}_{\mathfrak S}$，$e$ 是公式，$s$ 是 $D$ 中元素的有限序列，长度大于 $e$ 中一切变元的编号，满足塔斯基条件：原子公式按 $\mathfrak S$ 的关系取值；$\neg,\wedge$ 按真值表；$(\exists v_ie,s)\in\mathrm{Sat}_{\mathfrak S}$ 当且仅当有 $d\in D$ 使 $(e,s[i\mapsto d])\in\mathrm{Sat}_{\mathfrak S}$。

证明。对 $m$ 用 (T7)：对复杂度 $\le m$ 的公式，恰有一个这样的集合；从 $m$ 到 $m+1$ 由概括按条件写出。取并。∎

记 $\mathfrak S\models e[\bar a]$。对公式复杂度归纳得到下面几条：
- **(S1)** 真值只依赖自由变元处的取值。
- **(S2)** 同构 $f:\mathfrak S\cong\mathfrak S'$ 保持真值：$\mathfrak S\models e[\bar a]\Leftrightarrow\mathfrak S'\models e[f(\bar a)]$。
- **(S3)（塔斯基–沃特）** 设 $\emptyset\ne H\subseteq D$，对每个 $e$ 与 $H$ 中的 $\bar u$，若 $\mathfrak S\models\exists v_0e[\bar u]$ 则有 $b\in H$ 使 $\mathfrak S\models e[b,\bar u]$。则对一切 $e$ 与 $H$ 中的 $\bar u$，$\mathfrak S\restriction H\models e[\bar u]\Leftrightarrow\mathfrak S\models e[\bar u]$。〔复核补〕一般公式里被约束的是任意的 $v_i$，要先换名：设 $g$ 是内部公式，$g'$ 由 $g$ 把 $v_i$ 改成 $v_0$、把 $v_j$（$j\ne i$）改成 $v_{j+1}$ 得到，自由出现与约束出现一起改；对复杂度归纳，$\mathfrak S\models g[s[i\mapsto b]]\Leftrightarrow\mathfrak S\models g'[(b)\frown s]$。把假设用于 $g'$ 与 $\bar u:=s$，得到 $b\in H$。
- **(S4)** 对元层面的每个 $\mathcal L$-公式 $\varphi$，$\mathcal T\vdash\mathfrak S\models\ulcorner\varphi\urcorner[\bar a]\leftrightarrow\varphi^{\mathfrak S}(\bar a)$，右边是把量词限制到 $D$、关系换成 $\mathfrak S$ 的关系。对 $\varphi$ 在元层面归纳。

(S1)–(S3) 中的 $e$ 是 $\mathcal T$ 内部的自然数，对一切内部公式成立。

### 2.4 用词给闭包编号

设 $D$ 是某固定层上的集合，$P\subseteq D$ 由层 $\le\omega+n$ 的对象组成，$F(e,\bar d)$ 是可定义函数，$e\in N$，$\bar d$ 是 $D$ 中元素的有限序列（长度任意），值在 $D$ 中。要得到一个包含 $P$、对 $F$ 封闭的 $H\subseteq D$，并且用**不依赖 $D$ 所在层**的方式给 $H$ 编号。

**字母**：常数字母 $\ulcorner x\urcorner$（$x\in P$），运算字母 $[e,m]:=\langle\underline{n+2},\underline{(e,m)}\rangle$（$e,m\in N$，$(e,m)$ 是数对的自然数编码）。字母都在层 $\omega+n+2$。**词**是字母的有限序列，在层 $\omega+n+5$。

**执行。** 栈是 $D$ 中元素的有限序列。字母作用在栈 $s$ 上：$\ulcorner x\urcorner$ 把 $s$ 变成 $s\frown(x)$；$[e,m]$ 在 $s=t\frown\bar d$、$\lvert\bar d\rvert=m$ 时把 $s$ 变成 $t\frown(F(e,\bar d))$，在 $\lvert s\rvert<m$ 时不可执行。$w:s\to s'$ 指从 $s$ 起依次执行 $w$ 的字母，步步可执行，最后得 $s'$（由各步的栈组成的有限序列见证）。对长度归纳：
1. $w:s\to s'$ 且 $w:s\to s''$ 时 $s'=s''$；
2. $w:s\to s'$ 时 $w:t\frown s\to t\frown s'$（每步只动栈顶）；
3. $w:s\to s'$、$w':s'\to s''$ 时 $w\frown w':s\to s''$。

令 $[v]:=\{w:w:()\to(v)\}$，$H:=\{v\in D:[v]\ne\emptyset\}$。

**引理 2.3.** $P\subseteq H$；$H$ 对 $F$ 封闭，即 $\bar d$ 是 $H$ 中元素的有限序列时 $F(e,\bar d)\in H$；$v\mapsto[v]$ 是从 $H$ 到层 $\nu_0:=\omega+n+6$ 的单射。

证明。$x\in P$ 时单字母词 $\ulcorner x\urcorner\in[x]$。设 $\bar d=(d_1,\dots,d_m)$，$d_i\in H$。对 $i\le m$ 归纳：有词 $w$ 使 $w:()\to(d_1,\dots,d_i)$；$i=0$ 用空词；后继步取 $w'\in[d_{i+1}]$，由第 2、3 条 $w\frown w':()\to(d_1,\dots,d_{i+1})$。这里只用存在性作归纳，没有同时选出各个词。最后接上字母 $[e,m]$ 得 $F(e,\bar d)\in H$。由第 1 条，$v\ne v'$ 时 $[v]\cap[v']=\emptyset$，两者非空，所以 $[v]\ne[v']$。$[v]$ 是层 $\omega+n+5$ 对象的集合，在层 $\omega+n+6$。∎

〔推导·完整〕：第 2 节全部引理。

---

## 3. 带类型的可构造层级

想法。普通的 $L$ 逐步加入可定义的集合，元素没有类型，要用名字编码。这里每一步只对**每个类型层** $\lambda$ 加入“层 $\lambda$ 已有对象的可定义子集”，它是层 $\lambda+1$ 的真集合。所以对象的层不会随步数升高，等式与属于都是真的。步数由一个固定的良序 $Y$ 给出。

### 3.1 指标、语言、定义算子

- **指标。** $\nu_0:=\omega+n+6$，$Y:=\mathcal O_{\nu_0}$（(W4)），序 $\triangleleft$。$Y$ 的元素叫指标，记 $w,z$。另加一个最大的记号 $\infty$，$z\triangleleft\infty$ 对一切 $z\in Y$；$Y^+:=Y\cup\{\infty\}$。
- 指标与层 $\le\omega+n$ 的对象放进同一固定层：指标在层 $\nu_0+4=\omega+n+10$，对象的代码在层 $\omega+n+2$，后者升 8 层，再各配一个标签，得到层 $\omega+n+12$ 的代码。下文“对象”专指层 $\le\omega+n$ 的对象，不包括指标。
- **非顶层**：$\lambda$ 是有限层 $k$（$k$ 是变元）或 $\omega+j$（$j<n$）。这时 $\lambda+1$ 有意义。层编码（对一切层 $\le\omega+n$）：$\omega+j\mapsto j$（$j\le n$），$k\mapsto n+1+k$，是自然数。
- **语言 $\mathcal L$** 的关系：$w\triangleleft z$；$\mathrm{Lv}_0(x,k)$；$\mathrm{Lv}_1(x,k)$；$x\in X$；$x\prec x'$；自然数上 $S,+,\cdot$ 的图；$\mathrm{Iota}(k,x,y):\Leftrightarrow\mathrm{Lv}_0(x,k)\wedge y=\iota(k,x)$；$\mathrm{Born}(x,w)$。除了 $\prec$ 与 $\mathrm{Born}$（第 3.2 节定义），都按真实含义解释；变元不是所要求的那一类时关系取假，所以指标没有层，也不进入 $\in$ 与 $\prec$。
- **定义算子。** 设 $\mathfrak S$ 是以 $D$ 为论域的 $\mathcal L$-结构，$\varphi$ 是带参数个数 $m$ 的公式编码（自由变元在 $v_0,\dots,v_m$ 中），$\bar a\in D^m$，$\lambda$ 是非顶层。令
$$\operatorname{def}_{\mathfrak S}(\varphi,\lambda,\bar a):=\{x:x\text{ 是层 }\lambda\text{ 的对象},\ x\in D,\ \mathfrak S\models\varphi[x,\bar a]\}.$$
 由 (T5) 它存在，是层 $\lambda+1$ 的对象；由 (T6) 唯一。

### 3.2 递归定义

令 $O_\star:=N\cup\{\iota(0,i):i\in N\}$。沿 $Y$ 用 (W2) 同时定义结构 $\mathfrak S_z$，论域 $D_z:=\{w:w\triangleleft z\}\cup O_z$。设 $\mathfrak S_w$ 对 $w\triangleleft z$ 已定义。

- **新对象。** $\mathrm{New}^0(w)$ 是满足下列条件的 $X$ 的集合：$X=\operatorname{def}_{\mathfrak S_w}(\varphi,\lambda,\bar a)$ 对某个 $\varphi$、非顶层 $\lambda$、$D_w$ 中的有限序列 $\bar a$ 成立，且 $X\notin O_w$。
 $\mathrm{New}(w):=\mathrm{New}^0(w)\cup\{\iota(k,X):X\in\mathrm{New}^0(w),\ X\text{ 在有限层 }k\}$。$x\in\mathrm{New}(w)$ 的**底集** $X$ 指 $x=X$ 或 $x=\iota(k,X)$ 中的 $X$。
- $O_z:=O_\star\cup\bigcup_{w\triangleleft z}\mathrm{New}(w)$。$\mathrm{Born}_z(x,w):\Leftrightarrow w\triangleleft z\wedge x\in\mathrm{New}(w)$，$w$ 叫 $x$ 的出生指标。
- **$D_w$ 上的序 $<_w$**：指标在前，按 $\triangleleft$；对象在后，按 $\prec_w$。
- **最小定义。** $X\in\mathrm{New}^0(w)$ 在层 $\lambda+1$ 时，$\operatorname{key}_w(X)$ 是使 $X=\operatorname{def}_{\mathfrak S_w}(\varphi,\lambda,\bar a)$ 的最小的 $(\varphi,\bar a)$：先比较自然数 $\varphi$；$\varphi$ 相同时 $\bar a$ 的长度相同，按 $<_w$ 的字典序比较。
- **序 $\prec_z$**（$O_z$ 上）：
 1. $i\prec\iota(0,i)\prec i+1$；$O_\star$ 的元素在其他对象之前。
 2. $x\in\mathrm{New}(w)$，$x'\in\mathrm{New}(w')$，底集 $X,X'$：$w\triangleleft w'$ 时 $x\prec x'$；$w=w'$ 时按 $(\text{底集所在层的编码},\ \varphi,\ \bar a,\ \text{标记})$ 的字典序，其中 $(\varphi,\bar a)=\operatorname{key}_w(X)$，标记在 $x=X$ 时为 0，在 $x=\iota(k,X)$ 时为 1。

$\mathfrak S_\infty$ 用同样的式子定义，$w$ 跑遍 $Y$：$O_\infty=O_\star\cup\bigcup_{w\in Y}\mathrm{New}(w)$，$D_\infty=Y\cup O_\infty$。

**各对象所在的层**〔复核补〕。(W2) 要求递归的值在一个固定层。把 $\mathfrak S_z$ 写成对 $\langle\text{关系编号},\text{三元以内的序列}\rangle$ 的集合，各对象所在的层是 $\omega+n+q$，$q$ 如下表（由复核的程序 `layers_count.py` 数出）。

| 对象 | $q$ |
| --- | --- |
| 对象的代码、词的字母 | 2 |
| 词 | 5 |
| 词的集合 $[v]$，即层 $\nu_0$ | 6 |
| 层 $\nu_0$ 上的良序 $R$ | 9 |
| 序型 $\lvert R\rvert$，即 $Y$ 的元素 | 10 |
| $Y$；$Y$ 上的序 | 11；13 |
| $D$ 中元素的代码；$D_z$ 与 $H$ | 12；13 |
| 单射 $j$、坍缩 $\pi$、关系中的序列 | 15 |
| $\mathfrak S_z$、满足关系、栈机的执行过程 | 18 |
| 递归函数 $z\mapsto\mathfrak S_z$ | 21 |

按这种编码，全文只用到层 $\le\omega+n+21$，(T5$_1$) 只用到层号 $\le n+20$ 的固定实例；换一种编码会改变这个常数，不影响结论。递归的步骤函数在 $u$ 不合要求、或下面的最小定义不存在时取空集；引理 3.1 第 4 条随后说明最小定义总存在。

**引理 3.1.** 对 $z\in Y^+$：
1. （传递）$X\in O_z$、$x\in X$ 推出 $x\in O_z$。$x$ 在有限层 $k$ 时 $\iota(k,x)\in O_z\Leftrightarrow x\in O_z$。$O_z$ 中层 $\omega$ 的对象都形如 $\iota(k,x)$，$x\in O_z$。
2. 各 $\mathrm{New}(w)$（$w\triangleleft z$）两两不交，且与 $O_\star$ 不交。所以 $O_z\setminus O_\star$ 的每个元素恰有一个出生指标。
3. $w\triangleleft z$ 时 $\mathfrak S_w$ 是 $\mathfrak S_z$ 的子结构。
4. $\prec_z$ 是 $O_z$ 上的严格线序，$O_z$ 的每个非空子集有最小元。$D_z$ 与 $<_z$ 同样。
5. $w\in Y$ 时，$\operatorname{def}_{\mathfrak S_w}(\varphi,\lambda,\bar a)\in O_\infty$，对一切 $\varphi$、非顶层 $\lambda$ 与 $D_w$ 中的 $\bar a$。

证明。
1. $O_\star$ 的对象在层 0 与层 $\omega$，没有元素（(T3)）；$\iota(k,X)$ 也没有元素；$X\in\mathrm{New}^0(w)$ 的元素都在 $O_w\subseteq O_z$ 中。第二句：$k=0$ 时两边都成立。$k>0$ 时，$x\in O_z$ 指 $x\in\mathrm{New}^0(w)$ 对某个 $w\triangleleft z$ 成立，这时 $\iota(k,x)\in\mathrm{New}(w)$；反过来 $\iota(k,x)$ 在层 $\omega$，不是后继层的集合，也不是 $\iota(0,i)$，所以等于某个 $\iota(k',X)$，$X\in\mathrm{New}^0(w)$，由 (T4c) $x=X$。第三句由定义。
2. $\mathrm{New}^0(w)$ 的元素不在 $O_w$ 中；由第 1 条，它们的 $\iota$-像也不在 $O_w$ 中。而 $O_\star\subseteq O_w$，并且 $w'\triangleleft w$ 时 $\mathrm{New}(w')\subseteq O_w$。
3. $\prec$ 与 $\mathrm{Born}$ 由出生指标和在出生处算出的最小定义决定，不依赖 $z$；其余关系是真实关系的限制。
4. 对 $z$ 用 (W1)。不同对象的数据不同，因为 $X=\operatorname{def}_{\mathfrak S_w}(\varphi,\lambda,\bar a)$ 由 $(w,\lambda,\varphi,\bar a)$ 决定。设 $Z\subseteq O_z$ 非空。若 $Z$ 与 $O_\star$ 相交，由 (T7) 有最小元。否则依次取最小的出生指标、层编码、$\varphi$，再取字典序最小的 $\bar a$，再取标记。字典序最小元：设 $A\ne\emptyset$ 是 $D_w$ 中长为 $m$ 的序列的集合。对 $i\le m$ 归纳，恰有一个长为 $i$ 的序列 $t_i$，它是 $A$ 中某个序列的前段，并且每个 $t_i(j)$ 是 $\{a(j):a\in A,\ a\restriction j=t_i\restriction j\}$ 的 $<_w$-最小元（归纳假设：$<_w$ 是良序）。$t_m$ 是 $A$ 的字典序最小元。$<_z$ 先比较指标，再比较对象。
5. 若不在 $O_w$ 中，就在 $\mathrm{New}^0(w)$ 中。∎

下文把 $\prec_z,\mathrm{Born}_z$ 的下标省去。

---

## 4. 包与凝聚

### 4.1 封闭集合

定义 $F:N\times D_\infty^{<\omega}\to D_\infty$。$e$ 编码下列四种运算之一：
- **F1**　$e=(1,\varphi)$，$\bar d=(z)\frown\bar u$，$z\in Y$，$\bar u$ 在 $D_z$ 中：值是 $D_z$ 中 $<_z$-最小的 $b$，使 $\mathfrak S_z\models\varphi[b,\bar u]$。
- **F2**　$e=(2,\varphi)$，$\bar d=\bar u$：值是 $D_\infty$ 中最小的 $b$，使 $\mathfrak S_\infty\models\varphi[b,\bar u]$。
- **F3**　$e=(3,i)$，$\bar d=(x)$，$x\in O_\infty\setminus O_\star$，出生指标 $w$，底集 $X$，$\operatorname{key}_w(X)=(\varphi,\bar a)$：$i=0$ 时值是 $w$，$1\le i\le\lvert\bar a\rvert$ 时值是 $\bar a$ 的第 $i$ 项。
- **F4**　$e=(4,\varphi,\ell)$，$\bar d=(z)\frown\bar a$，$z\in Y$，$\bar a$ 在 $D_z$ 中，$\ell$ 是非顶层 $\lambda$ 的编码：值是 $\operatorname{def}_{\mathfrak S_z}(\varphi,\lambda,\bar a)$（引理 3.1 第 5 条，它在 $O_\infty$ 中）。
- 其余情形（包括所求的 $b$ 不存在）值为 $0$。

$N\subseteq H\subseteq D_\infty$ 且 $H$ 对 $F$ 封闭时，称 $H$ **封闭**。对 $z\in(H\cap Y)\cup\{\infty\}$ 记 $H_z:=H\cap D_z$。

**引理 4.1.** 设 $H$ 封闭。
1. 对 $z\in(H\cap Y)\cup\{\infty\}$、一切 $\varphi$ 与 $H_z$ 中的 $\bar u$：$\mathfrak S_z\restriction H_z\models\varphi[\bar u]\Leftrightarrow\mathfrak S_z\models\varphi[\bar u]$。
2. $x\in O_\infty$ 在有限层 $k$ 时，$\iota(k,x)\in H\Leftrightarrow x\in H$。所以 $O_\star\subseteq H$。
3. $x\in H\cap(O_\infty\setminus O_\star)$ 时，它的出生指标、它的底集、最小定义的各参数都在 $H$ 中。

证明。1：(S3)，见证由 F1（$z\in H$）或 F2（$z=\infty$）给出。2：$k\in N\subseteq H$，对公式 $\mathrm{Iota}(k,x,v_0)$ 与 $\mathrm{Iota}(k,v_0,y)$ 用 F2，满足者唯一。3：F3 与第 2 条。∎

### 4.2 坍缩映射

设 $H$ 封闭，并且有从 $H$ 到层 $\nu_0$ 的单射 $j$。令 $R_H:=\{\langle j(w),j(w')\rangle:w,w'\in H\cap Y,\ w\trianglelefteq w'\}$。它是层 $\nu_0$ 上的良序，$\beta:=\lvert R_H\rvert\in\mathcal O_{\nu_0}=Y$。由 (W4) 第 2 条，有同构
$$\pi:(H\cap Y,\triangleleft)\ \cong\ (\{y\in Y:y\triangleleft\beta\},\triangleleft).$$
**这里是 $\beta$ 落在 $Y$ 之内的唯一理由：** $H$ 用层 $\nu_0$ 的对象编号，而 $Y$ 收下了层 $\nu_0$ 上一切良序的序型。

在 $H$ 的对象上按层递归定义 $\pi$：
- $\pi(i):=i$（$i\in N$）；
- $X$ 在层 $k+1$ 或层 $\omega+j+1$：$\pi(X):=\{\pi(x):x\in X\cap H\}$，在同一层；
- 层 $\omega$：$\pi(\iota(k,x)):=\iota(k,\pi(x))$（引理 4.1 第 2 条，$x\in H$）。

有限层部分对 $k$ 用 (T7)（引理 2.1 的形式，$\pi$ 写成代码对的集合），层 $\omega$ 以上只有 $n$ 步。另约定 $\pi(\infty):=\beta$。$\pi$ 保持每个对象的层。

### 4.3 凝聚定理

> **定理 4.2.** 设 $H$ 封闭且有到层 $\nu_0$ 的单射。对每个 $z\in(H\cap Y)\cup\{\infty\}$，$\pi$ 限制为同构 $\mathfrak S_z\restriction H_z\cong\mathfrak S_{\pi(z)}$。特别地 $\mathfrak S_\infty\restriction H\cong\mathfrak S_\beta$，$\beta\in Y$。

证明。对 $z$ 用 (W1)。记命题为 $C(z)$，设 $C(w)$ 对一切 $w\in H\cap Y$、$w\triangleleft z$ 成立。第 1–3 步固定这样一个 $w$。

**第 1 步（由定义造的集合）.** 设 $\lambda$ 非顶层，$\bar a$ 在 $H_w$ 中，$X:=\operatorname{def}_{\mathfrak S_w}(\varphi,\lambda,\bar a)$。则 $X\in H$，且 $\pi(X)=\operatorname{def}_{\mathfrak S_{\pi(w)}}(\varphi,\lambda,\pi(\bar a))$。

$X\in H$ 由 F4（$w\in H$）。对 $H_w$ 中层 $\lambda$ 的对象 $x$，
$$x\in X\iff\mathfrak S_w\models\varphi[x,\bar a]\iff\mathfrak S_w\restriction H_w\models\varphi[x,\bar a]\iff\mathfrak S_{\pi(w)}\models\varphi[\pi(x),\pi(\bar a)],$$
依次用定义、引理 4.1 第 1 条、$C(w)$ 与 (S2)。$X\subseteq O_w$，所以 $X\cap H\subseteq H_w$。由 $C(w)$，$\pi$ 把 $H_w$ 映满 $D_{\pi(w)}$ 并保持层。所以 $\pi(X)=\{\pi(x):x\in X\cap H\}$ 恰是 $D_{\pi(w)}$ 中满足 $\mathfrak S_{\pi(w)}\models\varphi[y,\pi(\bar a)]$ 的层 $\lambda$ 对象 $y$ 的集合。

**第 2 步（相等被保持与反映）.** 设 $X,X'$ 在层 $\lambda+1$，各自或者属于 $H_w$，或者形如 $\operatorname{def}_{\mathfrak S_w}(\cdot,\lambda,\cdot)$、参数在 $H_w$ 中。则 $X=X'\Leftrightarrow\pi(X)=\pi(X')$。

$X'\in H_w$ 时，由传递性 $X'=\operatorname{def}_{\mathfrak S_w}(v_0\in v_1,\lambda,(X'))$，所以只看 $X=\operatorname{def}_{\mathfrak S_w}(\varphi,\lambda,\bar a)$、$X'=\operatorname{def}_{\mathfrak S_w}(\varphi',\lambda,\bar a')$。$X=X'$ 等价于 $\mathfrak S_w\models\forall v_0\,(v_0\text{ 在层 }\lambda\to(\varphi(v_0,\bar a)\leftrightarrow\varphi'(v_0,\bar a')))$（“在层 $\lambda$”用 $\mathrm{Lv}_i$ 与自然数参数写出）。由引理 4.1 第 1 条与 $C(w)$，它等价于 $\mathfrak S_{\pi(w)}$ 对 $\pi(\bar a),\pi(\bar a')$ 满足同一公式。由第 1 步，这就是 $\pi(X)=\pi(X')$。

**第 3 步（新对象对应新对象）.** $\pi$ 把 $\mathrm{New}^0(w)\cap H$ 双射到 $\mathrm{New}^0(\pi(w))$，并且 $\operatorname{key}_w(X)=(\varphi,\bar a)$ 时 $\operatorname{key}_{\pi(w)}(\pi(X))=(\varphi,\pi(\bar a))$。

设 $X\in\mathrm{New}^0(w)\cap H$ 在层 $\lambda+1$，$\operatorname{key}_w(X)=(\varphi,\bar a)$。由引理 4.1 第 3 条 $\bar a$ 在 $H_w$ 中，由第 1 步 $\pi(X)=\operatorname{def}_{\mathfrak S_{\pi(w)}}(\varphi,\lambda,\pi(\bar a))$。
- *是新的*：若 $\pi(X)\in O_{\pi(w)}$，由 $C(w)$ 有 $X'\in H_w$ 在层 $\lambda+1$ 使 $\pi(X')=\pi(X)$；第 2 步给出 $X=X'\in O_w$，矛盾。
- *最小定义*：设 $(\varphi',\bar b)$ 小于 $(\varphi,\pi(\bar a))$ 且 $\pi(X)=\operatorname{def}_{\mathfrak S_{\pi(w)}}(\varphi',\lambda,\bar b)$。由 $C(w)$，$\bar b=\pi(\bar a')$，$\bar a'$ 在 $H_w$ 中；$\bar a'$ 是一个对象，因为 $\pi:H_w\to D_{\pi(w)}$ 是双射，$\bar a':=\{\langle\underline i,x\rangle:x\in H_w,\ \pi(x)=\bar b_i\}$ 由概括存在且唯一，不需要选择〔复核补〕。令 $X':=\operatorname{def}_{\mathfrak S_w}(\varphi',\lambda,\bar a')$，第 1、2 步给出 $X'=X$。$<_w$ 由 $\triangleleft,\prec$ 定义，$C(w)$ 说 $\pi$ 保持它，所以 $(\varphi',\bar a')$ 小于 $(\varphi,\bar a)$，与最小性矛盾。
- *单射*：第 2 步。
- *满射*：设 $W\in\mathrm{New}^0(\pi(w))$ 在层 $\lambda+1$，$W=\operatorname{def}_{\mathfrak S_{\pi(w)}}(\varphi,\lambda,\pi(\bar a))$，$\bar a$ 在 $H_w$ 中。令 $X:=\operatorname{def}_{\mathfrak S_w}(\varphi,\lambda,\bar a)$，第 1 步给出 $X\in H$、$\pi(X)=W$。若 $X\in O_w$，则 $X\in H_w$，由 $C(w)$ $W\in O_{\pi(w)}$，矛盾。所以 $X\in\mathrm{New}^0(w)$。

由引理 4.1 第 2 条与 $\pi(\iota(k,X))=\iota(k,\pi(X))$，$\pi$ 也把 $\mathrm{New}(w)\cap H$ 双射到 $\mathrm{New}(\pi(w))$，标记不变。

**第 4 步（$C(z)$）.** 由引理 4.1 第 3 条，$H_z$ 的每个不在 $O_\star$ 中的对象，出生指标在 $H$ 中且 $\triangleleft z$。所以
$$H_z=\{w\in H\cap Y:w\triangleleft z\}\cup O_\star\cup\bigcup_{w\in H\cap Y,\ w\triangleleft z}(\mathrm{New}(w)\cap H).$$
$\pi$ 把 $\{w\in H\cap Y:w\triangleleft z\}$ 映满 $\{y:y\triangleleft\pi(z)\}$，在 $O_\star$ 上是恒等。由第 3 步与引理 3.1 第 2 条，$\pi:H_z\to D_{\pi(z)}$ 是双射。各关系：
- $\triangleleft$、层、自然数运算、$\mathrm{Iota}$：由定义与单射性。
- $\mathrm{Born}$：第 3 步。
- $\in$：$x\in X$ 推出 $\pi(x)\in\pi(X)$。反过来，$\pi(x)\in\pi(X)$ 时有 $x'\in X\cap H$ 使 $\pi(x)=\pi(x')$；$x'\in H_z$（传递），由单射性 $x=x'$。
- $\prec$：$O_\star$ 上不变；出生指标的序被保持；出生指标相同（$=w$）时，层编码、$\varphi$、标记不变，参数的字典序由 $C(w)$ 保持。∎

**引理 4.3（不动部分）.** 设 $P\subseteq H$ 是对象的集合，满足：$x\in X\in P$ 推出 $x\in P$；$\iota(k,x)\in P$ 推出 $x\in P$。则 $\pi(x)=x$ 对一切 $x\in P$ 成立。

证明。对层归纳（有限层用 (T7)，然后层 $\omega$，然后有限步）。$\pi(X)=\{\pi(x):x\in X\cap H\}=\{x:x\in X\}=X$，因为 $X\subseteq P\subseteq H$。∎

〔推导·完整〕：第 3、4 节全部引理与定理。

---

## 5. 内模型 $\mathbf M_n$ 与定理 A

### 5.1 定义与相对化

- $\mathbf M_n(x):\Leftrightarrow x\in O_\infty$（第 3.2 节）。这是 $\mathcal T$ 的一条无参数公式，因为 $Y$ 与递归都是可定义的。下文写 $\mathbf M$。
- $x\prec^{\mathbf M}y:\Leftrightarrow x,y$ 在同一层且 $x\prec y$。
- $S^{\mathbf M},+^{\mathbf M},\cdot^{\mathbf M}$ 在自然数上取原值，$\iota^{\mathbf M}(k,x):=\iota(k,x)$（当 $\mathrm{Lv}_0(x,k)$）；其余取值为 $0$。由引理 3.1 第 1 条与 $N\subseteq O_\star$，值都在 $\mathbf M$ 中。
- $\in,\mathrm{Lv}_0,\mathrm{Lv}_1,0$ 按真实含义。

$\varphi^{\mathbf M}$ 是把 $\varphi$ 的量词限制到 $\mathbf M$、符号按上面解释。另把 $\varphi$ 写成 $\mathcal L$-公式 $\varphi^\circ$：函数符号换成图（用 $\mathcal L$ 的自然数运算图、$\mathrm{Iota}$ 与垃圾值 $0$ 写出），$\prec$ 换成“同层且 $\prec$”，量词限制到对象（有层的元素；指标没有层）。由 (S4)，对每条固定的 $\varphi$ 与 $\bar x\in\mathbf M$，
$$\varphi^{\mathbf M}(\bar x)\iff\mathfrak S_\infty\models\varphi^\circ[\bar x].\qquad(5.1)$$

**引理 5.1（小包）.** 设 $N\subseteq P\subseteq O_\infty$，$P$ 是集合。则有封闭的 $H\supseteq P$（第 4.1 节），它有到层 $\nu_0$ 的单射。

证明。引理 2.3，取 $D:=D_\infty$ 与第 4.1 节的 $F$。$P$ 的元素是层 $\le\omega+n$ 的对象，字母用它们的代码。$N\subseteq P$ 给出 $N\subseteq H$。∎

### 5.2 公理在 $\mathbf M$ 中成立

> **定理 5.2.** $\mathcal T$ 证明 $\mathcal T_n(\prec)+\mathrm{AC}^+_n$ 的每条公理的 $\mathbf M$-相对化。

证明。
- **(T0)–(T3)、(T4a)、(T4c)、$\mathrm{Lv}_1(x,k)\to k\le n$**：$N\subseteq\mathbf M$，层、$\in$、自然数运算与 $\iota$ 都是真实的，$\mathbf M$ 的对象在层 $\le\omega+n$。(T4a) 与 (T4b) 用引理 3.1 第 1 条。
- **(T6)**：$X,X'\in\mathbf M$ 同在一个后继层，且有相同的 $\mathbf M$-元素。由传递性，它们的元素都在 $\mathbf M$ 中，所以 $X=X'$。
- **(T7)**：$\mathbf M$ 的自然数就是 $N$，$\varphi^{\mathbf M}$ 是 $\mathcal T$ 的公式，用 $\mathcal T$ 的 (T7)。
- **($\prec$-loc)、(GWO)**：由引理 3.1 第 4 条，$\prec$ 是 $O_\infty$ 上的线序，每个非空子集有最小元。若 $X\in\mathbf M$ 在层 $\lambda+1$ 且非空，则 $X\subseteq\mathbf M$，它的 $\prec$-最小元在 $\mathbf M$ 中。
- **(T5)**：设 $\lambda$ 非顶层（有限层 $k$，$k$ 是变元；或 $\omega+j$，$j<n$），$\varphi(x,\bar p)$ 是公式，$\bar p\in\mathbf M$。要证
$$A:=\{x\in\mathbf M:x\text{ 在层 }\lambda,\ \varphi^{\mathbf M}(x,\bar p)\}\in\mathbf M.$$
 令 $P_\lambda:=\{x\in\mathbf M:x\text{ 的层}\le\lambda\}$（$\lambda=\omega+j$ 时包括一切有限层），$P:=P_\lambda\cup\{\bar p\}$。$N\subseteq P_\lambda$。取引理 5.1 的 $H\supseteq P$，$\pi,\beta$ 如第 4.2 节，$\beta\in Y$。
 1. $P_\lambda$ 满足引理 4.3 的条件（引理 3.1 第 1 条），所以 $\pi$ 在 $P_\lambda$ 上是恒等。
 2. 对层 $\lambda$ 的 $x\in\mathbf M$（这时 $x\in H$，$\pi(x)=x$），
$$\varphi^{\mathbf M}(x,\bar p)\iff\mathfrak S_\infty\models\varphi^\circ[x,\bar p]\iff\mathfrak S_\infty\restriction H\models\varphi^\circ[x,\bar p]\iff\mathfrak S_\beta\models\varphi^\circ[x,\pi(\bar p)],$$
 依次用 (5.1)、引理 4.1 第 1 条（$z=\infty$）、定理 4.2 与 (S2)。
 3. $D_\beta$ 中层 $\lambda$ 的对象恰是 $\mathbf M$ 中层 $\lambda$ 的全部对象：$\pi:H\to D_\beta$ 是满射、保持层，$H$ 中层 $\lambda$ 的对象是 $\mathbf M$ 中层 $\lambda$ 的全部对象，$\pi$ 固定它们。
 4. 所以 $A=\operatorname{def}_{\mathfrak S_\beta}(\ulcorner\varphi^\circ\urcorner,\lambda,\pi(\bar p))$。$\beta\in Y$，由引理 3.1 第 5 条 $A\in O_\infty=\mathbf M$。∎

第 2 步的量词跑遍整个 $\mathbf M$，包括层 $\lambda+1$ 与更高的层。所以这是完整的非直谓概括，不需要反射，也不需要限制 $\varphi$ 的复杂度。

### 5.3 定理 A 的证明

取 $\mathcal T_n(\prec)+\mathrm{AC}^+_n$ 的一个推导（解释说明第 1.2 节的演算）。把每一行 $\chi(\bar x)$ 换成 $\bar x\in\mathbf M\to\chi^{\mathbf M}(\bar x)$。
- 逻辑公理的相对化是逻辑定理；(Q1)、(Q2) 用到项在 $\mathbf M$ 上的值属于 $\mathbf M$。
- (MP)、(G∀)、(G∃) 逐条保持；(MP) 中消去的公式若含多余的自由变元，用 $0\in\mathbf M$ 代入。
- 非逻辑公理用定理 5.2。

最后一行是句子 $\psi$ 时得到 $\mathcal T\vdash\psi^{\mathbf M}$。这个变换对推导逐行进行，每条公理模式的相对化证明由模板生成，所以是原始递归的。∎

证明只用到层 $\le\omega+n+c$；按第 3.2 节末尾的编码，$c=21$〔复核补〕。

---

## 6. 绝对性与 M1 的证明

### 6.1 算术句

$\mathbf M$ 的自然数是 $N$，$0,S,+,\cdot$ 在 $N$ 上取原值，所以对算术句 $\psi$，$\mathcal T\vdash\psi^{\mathbf M}\leftrightarrow\psi$。这里只用到自然数与运算不变。

### 6.2 目标句 $\Phi$

解释说明第 9.1 节用“最小闭集”写函数图：$\pi(x,y):=(x+y)\cdot(x+y)+x$（只在本小节，$\pi$ 指这个配对，与第 4 节的坍缩无关），$\mathrm{Set}_1(X):=\mathrm{Lv}_0(X,1)$，
$$\mathrm{Gr}(k,y):\equiv\forall X\big(\mathrm{Set}_1(X)\to\pi(0,g_0)\in X\to\mathrm{Step}(X)\to\pi(k,y)\in X\big).$$
$\pi$ 在 $N^2$ 上是单射：令 $s=x+y$，则 $s^2\le\pi(x,y)<(s+1)^2$，所以 $s$ 由 $\pi(x,y)$ 决定，$x=\pi(x,y)-s^2$ 也是。

五个步骤公式由 (T2a) 都等价于下面的统一写法。统一写法中的 $y$ 只跑自然数，而 $v\cdot a$、$v\cdot Su$、$Su\cdot v+z$、$Sv$ 都是自然数；(T2a) 在 $\mathbf M_n$ 中也成立，所以相对化以后仍等价〔复核补：原稿写作“在逻辑上”〕。
$$\mathrm{Step}(X):\equiv\forall^{\mathrm n}u,v,y\,\big(\pi(u,v)\in X\wedge\mathrm H(u,v,y)\to\pi(Su,y)\in X\big),$$
其中 $\mathrm H$ 为：

| 图 | $g_0$ | $\mathrm H(u,v,y)$ |
| --- | --- | --- |
| $\mathrm{Gr}_{\mathrm{pw}}(a,\cdot,\cdot)$ | $1$ | $y=v\cdot a$ |
| $\mathrm{Gr}_{\mathrm{fact}}$ | $1$ | $y=v\cdot Su$ |
| $\mathrm{Gr}_A(e,\cdot,\cdot)$ | $1$ | $\exists^{\mathrm n}z(\mathrm{Gr}_{\mathrm{pw}}(e,Su,z)\wedge y=Su\cdot v+z)$ |
| $\mathrm{Gr}_{\mathrm{isq}}$ | $0$ | $(Sv\cdot Sv\le Su\wedge y=Sv)\vee(\neg\,Sv\cdot Sv\le Su\wedge y=v)$ |
| $\mathrm{Gr}_{\mathrm{bl}}$ | $0$ | $\exists^{\mathrm n}z\big(\mathrm{Gr}_{\mathrm{pw}}(2,v,z)\wedge((z\le Su\wedge y=Sv)\vee(\neg\,z\le Su\wedge y=v))\big)$ |

**引理 6.1.** 设 $\mathrm H$ 在自然数上是全函数关系：对一切自然数 $u,v$ 恰有一个自然数 $y$ 使 $\mathrm H(u,v,y)$。则 $\mathcal T$ 与每个 $\mathcal T_n$ 都证明：对一切自然数 $k$ 恰有一个自然数 $y$ 使 $\mathrm{Gr}(k,y)$。（〔复核补〕“自然数”不能省：配对在非自然数上取垃圾值。下面的 $G$ 中 $k,y$ 也只取自然数。）

证明。满足 $\mathrm{Set}_1(X)$、$\pi(0,g_0)\in X$、$\mathrm{Step}(X)$ 的 $X$ 称为闭集。由 (T5$_0$) 取 $G:=\{\pi(k,y):\mathrm{Gr}(k,y)\}$，它是最小的闭集。
- *存在*：对 $k$ 归纳。$\pi(0,g_0)\in G$；$\pi(k,v)\in G$、$\mathrm H(k,v,y)$ 推出 $\pi(Sk,y)\in G$。
- *唯一*：对 $k$ 归纳。$k=0$：设 $\pi(0,y)\in G$、$y\ne g_0$。$G\setminus\{\pi(0,y)\}$ 仍是闭集，因为 $\pi(Su,y')\ne\pi(0,y)$。与最小性矛盾。$Sk$：设 $v$ 是 $k$ 处唯一的值，$\mathrm H(k,v,y_0)$。设 $\pi(Sk,y)\in G$、$y\ne y_0$。$X:=G\setminus\{\pi(Sk,y)\}$ 含 $\pi(0,g_0)$；若 $\pi(u,v')\in X$、$\mathrm H(u,v',y')$，则 $\pi(Su,y')\in G$，它等于 $\pi(Sk,y)$ 只能是 $u=k$、$y'=y$，这时 $v'=v$，$y'=y_0\ne y$，矛盾；所以 $\pi(Su,y')\in X$。$X$ 是更小的闭集，矛盾。∎

**引理 6.2.** 设 $\mathrm H$ 是全函数关系，且对自然数 $\mathrm H^{\mathbf M}\Leftrightarrow\mathrm H$。则对自然数 $\mathrm{Gr}^{\mathbf M}(k,y)\Leftrightarrow\mathrm{Gr}(k,y)$。

证明。$\mathrm{Gr}^{\mathbf M}$ 中的 $X$ 只跑遍 $\mathbf M$ 的层 1 对象；对这样的 $X$，$\mathrm{Step}^{\mathbf M}(X)\Leftrightarrow\mathrm{Step}(X)$。所以 $\mathrm{Gr}(k,y)$ 推出 $\mathrm{Gr}^{\mathbf M}(k,y)$。反过来设 $\mathrm{Gr}^{\mathbf M}(k,y)$。由引理 6.1 有 $y'$ 使 $\mathrm{Gr}(k,y')$，于是 $\mathrm{Gr}^{\mathbf M}(k,y')$。由定理 5.2，引理 6.1 在 $\mathbf M$ 中也成立，所以 $y=y'$。∎

依次用于 $\mathrm{pw}$、$\mathrm{fact}$、$\mathrm{isq}$（$\mathrm H$ 是算术公式），再用于 $A$、$\mathrm{bl}$（$\mathrm H$ 中的 $\mathrm{Gr}_{\mathrm{pw}}$ 已知是全函数图并且内外相同）。$\Phi$ 的其余部分只有数量词与 $0,S,+,\cdot$，所以 $\mathcal T\vdash\Phi^{\mathbf M}\leftrightarrow\Phi$。∎

### 6.3 定理 M1 的证明

设 $\psi$ 是算术句或 $\Phi$，$\mathcal T(\prec)+\mathrm{AC}^+\vdash\psi$。若给的是 $\mathcal T$ 加选择模式的推导，先用引理 0.1 换成这种形式。两种 $\psi$ 都是低层句子，由定理 B 有 $n$ 使 $\mathcal T_n(\prec)+\mathrm{AC}^+_n\vdash\psi$。由定理 A，$\mathcal T\vdash\psi^{\mathbf M_n}$。由第 6.1 或 6.2 节，$\mathcal T\vdash\psi$。∎

〔推导·完整〕：第 5、6 节全部引理与定理。

---

## 7. 定理 N：为什么不能对整个 $\mathcal T$ 直接造内模型

本节不在 M1 的证明链上。它说明第 1 节的归约为什么需要，也说明一种直接的办法（在 $\mathcal T$ 内部沿各层良序造可构造层级，取其并）对变元的第二座塔层号做不成。元理论是 ZFC。

> **定理 N.** 设 $\mathcal T$ 相容。不存在 $\mathcal T$ 的公式 $\mathbf M(x)$ 与 $x\prec^{\mathbf M}y$，使 $\mathcal T$ 同时证明：
> - (N1) 对每个 $k$，有层 $\omega+k$ 的对象满足 $\mathbf M$；
> - (N2) 传递：$X$ 在层 $\omega+k+1$，$\mathbf M(X)$，$x\in X$，则 $\mathbf M(x)$；
> - (N3) 单点封闭：$x$ 在层 $\omega+k$ 且 $\mathbf M(x)$，则 $\mathbf M(\{x\})$；
> - (N4) 对每个 $k$，$\prec^{\mathbf M}$ 是 $\mathbf M\cap(\text{层 }\omega+k)$ 上的线序，层 $\omega+k+1$ 中每个满足 $\mathbf M$ 的非空集合有 $\prec^{\mathbf M}$-最小元。

传递且满足第二座塔概括与 (T4a) 的内模型都满足 (N1)–(N3)：(N3) 对公式 $y=x$ 用概括，再由传递性；(N1) 在层 $\omega$ 用 (T4a)，在层 $\omega+k+1$ 用空集。

### 7.1 垃圾值为零的饱和模型

$\mathcal T^\circ$ 指 $\mathcal T$ 加上：$x$ 不是自然数时 $S(x)=0$；$x,y$ 不全是自然数时 $x+y=x\cdot y=0$；不满足 $\mathrm{Lv}_0(x,k)$ 时 $\iota(k,x)=0$。

**引理 7.1.** $\mathcal T^\circ$ 相容。证明。取 $\mathcal T$ 的模型，把上述函数在预期定义域之外改成 $0$。新函数在旧模型中可定义，所以新结构中每条公式都等价于旧结构的一条公式，(T5) 与 (T7) 保持；其余公理只涉及预期定义域。∎

取 $\mathfrak M\models\mathcal T^\circ$，$\omega_1$-饱和（可数语言的结构对 $\omega$ 上非主超滤的超幂是 $\omega_1$-饱和的〔只凭记忆：标准事实〕）。用到两点：
- **(S1′)** 可数个参数上的一元型，若有限可满足，则在 $\mathfrak M$ 中实现。
- **(S2′)** 可数个参数、可数个变元 $x_0,x_1,\dots$ 上有限可满足的公式集也实现。证明：扩成完全型 $\hat p$；用 (S1′) 实现 $\hat p$ 在 $x_0$ 上的限制，得 $a_0$；已有 $a_0,\dots,a_{m-1}$ 时，对 $\varphi(x_0,\dots,x_m)\in\hat p$，$\exists x_m\varphi\in\hat p$，所以 $\hat p(a_0,\dots,a_{m-1},x_m)$ 有限可满足，再用 (S1′) 得 $a_m$。∎

由 (S1′)，对任给的自然数 $n$，有 $K$ 使 $K>n+m$ 对一切标准 $m$ 成立。

### 7.2 星系与自同构

固定非标准的 $K$。**星系** $G:=\{K+m:m\in\mathbb Z\text{ 标准}\}$ 对 $\pm1$ 封闭，不含标准数。

若 $\sigma\in\mathfrak M$ 是层 $\omega+j$ 全体对象的置换（$\{\langle x,\sigma(x)\rangle\}$ 是 $\mathfrak M$ 的集合），则 $\sigma^+(X):=\{\sigma(x):x\in X\}$ 是层 $\omega+j+1$ 的置换，也在 $\mathfrak M$ 中，且 $\sigma^+(\{x\})=\{\sigma(x)\}$。记 $\sigma^{(m)}$ 为诱导 $m$ 次。**相容族** $(\sigma_j)_{j\in G}$：每个 $\sigma_j\in\mathfrak M$ 是层 $\omega+j$ 的置换，$\sigma_{j+1}=\sigma_j^+$。族本身不必在 $\mathfrak M$ 中。

**引理 7.2.** 设 $(\sigma_j)_{j\in G}$ 是相容族。$x$ 在层 $\omega+j$、$j\in G$ 时令 $\rho(x):=\sigma_j(x)$，其余 $\rho(x):=x$。则 $\rho$ 是 $\mathfrak M$ 的自同构。

证明。$\rho$ 是双射，保持每个对象的层，固定全部自然数、全部有限层对象与层 $\omega$（$0\notin G$）。
- 层谓词：层与自然数不变。
- $\in$：由 (T3) 只连同一座塔的相邻层。第一座塔全部固定。若 $x$ 在层 $\omega+j$、$X$ 在层 $\omega+j+1$，则 $j\in G\Leftrightarrow j+1\in G$；都不在 $G$ 时两者固定；都在 $G$ 时 $x\in X\Leftrightarrow\sigma_j(x)\in\sigma_j^+(X)=\sigma_{j+1}(X)$。
- $0,S,+,\cdot$：参数全是自然数时一切固定；否则值是 $0$，$\rho$ 保持“不是自然数”。
- $\iota(k,x)$：$\mathrm{Lv}_0(x,k)$ 时 $k,x$ 与值都固定；否则值是 $0$，条件被 $\rho$ 保持。∎

**引理 7.3.** 设 $X$ 在层 $\omega+K$，$\theta(x)$ 是带参数的公式。若对每个标准 $m$，有层 $\omega+K-m$ 的置换 $\tau_m\in\mathfrak M$ 使 $\theta(\tau_m^{(m)}(X))$，则有相容族使 $\theta(\sigma_K(X))$。同样，若对每个标准 $m$ 有 $\tau_m\in\mathfrak M$ 使 $\tau_m^{(m)}\ne\mathrm{id}$，则有相容族使 $\sigma_K\ne\mathrm{id}$。

证明。考虑变元 $x_0,x_1,\dots$ 的公式集：“$x_m$ 是层 $\omega+K-m$ 的置换”，“$x_m=x_{m+1}^+$”，“$\theta(x_0(X))$”（或“$x_0\ne\mathrm{id}$”）。有限个公式只涉及 $x_0,\dots,x_m$，取 $x_m:=\tau_m$、$x_{m-1}:=\tau_m^+$、…、$x_0:=\tau_m^{(m)}$ 即满足。由 (S2′) 取实现 $(a_m)$，令 $\sigma_{K-m}:=a_m$，$\sigma_{K+m}:=\sigma_K^{(m)}$。∎

### 7.3 升层不能统一定义

**推论 7.4.** 不存在公式 $\Lambda(k,a,y)$ 使 $\mathcal T$ 证明：对层 $\omega$ 的 $a$，$\Lambda(0,a,y)\leftrightarrow y=a$，且对一切 $k$，$\Lambda(Sk,a,y)\leftrightarrow\exists y'(\Lambda(k,a,y')\wedge y=\{y'\})$。

证明。在 $\mathfrak M$ 中取层 $\omega$ 的 $a$ 与非标准 $K$。由 (T7)，对每个 $k$ 恰有一个 $y$ 满足 $\Lambda(k,a,y)$；设 $y$ 对应 $K$，$y_m$ 对应 $K-m$，则 $y$ 是 $y_m$ 的 $m$ 次单点集。对标准 $m$，取同层的 $z_m\ne y_m$ 与对换 $\tau_m=(y_m\ z_m)$，则 $\tau_m^{(m)}(y)$ 是 $z_m$ 的 $m$ 次单点集，不等于 $y$。由引理 7.3、7.2 得自同构 $\rho$，$\rho(a)=a$、$\rho(K)=K$、$\rho(y)\ne y$。但 $\Lambda(K,a,\rho(y))$ 成立，与唯一性矛盾。∎

**含义。** 第二座塔没有统一的升层，所以凡是要把层 $\omega+k$ 的代码搬到层 $\omega+k'$（$k'-k$ 是变元），或把层号不同的对象放进同一个有限序列的步骤，都没有可用的定义。“嵌入 $e_{j,\ell}$ 对 $\ell-j$ 归纳，得到一个层 $\ell+1$ 的图”就是这样的步骤。〔复核补〕加上 $\prec$ 以后同样没有统一的升层，而且不用饱和性就能证明：见复核第 5 节攻击 3 的引理。第一座塔不同：$\iota$ 把每个有限层放进层 $\omega$，跨有限层的比较可以在固定层上写成一个集合；定理 A 用的就是这一点。

### 7.4 定理 N 的证明

设 $\mathbf M,\prec^{\mathbf M}$ 满足 (N1)–(N4)。它们在 $\mathfrak M$ 中成立。

**第 1 步：$\mathbf M$ 含第二座塔的全部对象。** 设层 $\omega+n$ 的 $b$ 不满足 $\mathbf M$。
1. 对每个 $j\ge n$，层 $\omega+j$ 有对象不满足 $\mathbf M$：对 $j$ 归纳，若 $z$ 不满足，则由 (N2) $\{z\}$ 不满足。
2. 取 $K>n+m$（一切标准 $m$）。由 (N1)(N3)，对每个标准 $m$，$\mathbf M\cap(\text{层 }\omega+K)$ 含某个层 $\omega+K-m$ 对象的 $m$ 次单点集。由 (S1′)，有 $X$ 在层 $\omega+K$、$\mathbf M(X)$，且对一切标准 $m$，$X$ 是某个 $y_m$（层 $\omega+K-m$）的 $m$ 次单点集。
3. 由第 1 条，取层 $\omega+K-m$ 的 $z_m$ 不满足 $\mathbf M$，$\tau_m:=(y_m\ z_m)$。$\tau_m^{(m)}(X)$ 是 $z_m$ 的 $m$ 次单点集，用 $m$ 次 (N2)，它不满足 $\mathbf M$。
4. 由引理 7.3 得相容族，使 $\sigma_K(X)$ 不满足 $\mathbf M$；由引理 7.2 得自同构 $\rho$，$\rho(X)=\sigma_K(X)$。$\mathbf M$ 是无参数公式，$\mathbf M(X)$ 推出 $\mathbf M(\rho(X))$，矛盾。

**第 2 步。** 于是层 $\omega+k+1$ 的每个非空集合都满足 $\mathbf M$，(N4) 说 $\prec^{\mathbf M}$ 良序 $\mathfrak M$ 的每一层 $\omega+k$。

**第 3 步。** 每层 $\omega+j$（$j\ge1$）至少有两个对象：空集与上一层的全体。对标准 $m$，取层 $\omega+K-m$ 的对换 $\tau_m=(y\ z)$，$\tau_m^{(m)}$ 移动 $y$ 的 $m$ 次单点集。由引理 7.3、7.2 得相容族与自同构 $\rho$，$\sigma_K\ne\mathrm{id}$。

**第 4 步。** $\rho$ 保持公式 $\prec^{\mathbf M}$，所以 $\sigma_K$ 与 $\sigma_K^{-1}$ 都保持层 $\omega+K$ 上的 $\prec^{\mathbf M}$。$Y_0:=\{x\text{ 在层 }\omega+K:\sigma_K(x)\ne x\}$ 是 $\mathfrak M$ 的非空集合，取最小元 $x_0$。用 $\sigma:=\sigma_K$ 或 $\sigma_K^{-1}$ 之一有 $\sigma(x_0)\prec^{\mathbf M}x_0$。于是 $\sigma(x_0)\notin Y_0$，即 $\sigma$ 固定 $\sigma(x_0)$；由单射性 $\sigma(x_0)=x_0$，矛盾。∎

### 7.5 范围

- 定理 N 只用 (N1)–(N4)，与 $\mathbf M$ 怎样造出无关。它不排除把 $\in$ 重新解释为代码之间关系的非传递解释。
- 它与 M1 不矛盾：定理 B 的模型 $\mathfrak A'$ 在元层面构造，不是 $\mathcal T$ 中可定义的内模型。
- 一座塔的系统 $T$ 也有同样的障碍：取第一座塔中非标准层的星系，层 0 不在其中，全部论证照搬。

〔推导·完整〕：第 7 节全部引理与定理 N；依赖的标准事实是超幂的 $\omega_1$-饱和性〔只凭记忆〕。

---

## 8. 结论的含义、检查点与状态

### 8.1 对条件元定理的影响

- M1 按原来设想的强度成立，系统取解释说明修正后的公理，条件元定理不用改弱。M1（本文）与 M2（解释说明）两步现在都有写出的手工证明和独立复核，都没有机器检查。
- 条件元定理还剩一个前提，下称前提 P：经典推导能改写进 $\mathcal T$ 加选择。它没有动，本文不提供任何支持或反对它的证据。
- 前提 P 可以放宽一点：改写时可以直接使用 $\mathrm{AC}^+$，即两座塔所有层上统一的良序谓词 $\prec$，层号可以是变元，$\prec$ 可以出现在概括与归纳中。把 `Classical.choice` 读作“层号最低、同层取最小”的选择函数，因此可以逐字写进去（引理 0.1 第 3 条）。
- 对改写 P 的一条提醒：第二座塔里层号为变元的对象不能统一升层，也就不能放进同一个有限序列（推论 7.4）；第一座塔的对象可以，经 $\iota$ 放进层 $\omega$。〔复核补〕这是 M1 的使用边界：若把统一升层当作新符号加进 $\mathcal T$，并允许它进入概括与归纳，新理论就能证明“对一切 $n$，$\mathcal T_n$ 相容”；设各 $\mathcal T_n$ 相容，$\mathcal T$ 证不出这一句（推论 1.5 第 2 条），所以 M1 对新理论不成立（复核第 5 节攻击 8，〔推导·概要〕）。
- 变元的第二座塔层号不增加 $\mathcal T$ 对低层句子的强度（推论 1.5），见第 1.7 节。
- 结论是“推导存在”。若改写后的推导只用固定的第二座塔层，定理 A 直接逐行改写它；若用了变元层号，本文只保证消去选择后的推导存在，没有给出长度或 $n$ 的上界。

### 8.2 三个检查点

1. **内模型是否满足完整概括。** 在 $\mathbf M_n$ 中满足，见第 5.2 节 (T5)。包 $H$ 含层 $\lambda$ 的全部对象，$\varphi$ 的量词跑遍整个 $\mathbf M_n$；坍缩把 $H$ 变成某个阶段 $\mathfrak S_\beta$，$\beta\in Y$，所以要造的集合在下一阶段出现。$\beta\in Y$ 的理由只有一条：$H$ 用层 $\nu_0$ 的词集编号，$Y$ 收下了层 $\nu_0$ 上一切良序的序型。先前尝试的“反射加凝聚”换成了“整个结构的满足关系加凝聚”，因为 $O_\infty$ 是一个集合，它的满足关系是对象。
2. **(CS) 的见证层号随变量变化。** $\mathrm{AC}^+$ 用一个谓词 $\prec$ 统一良序各层。有限层与固定的 $\omega+j$ 由定理 A 给出 $\prec$；第二座塔的变元层号由定理 B 在元层面处理。在 $\mathcal T$ 内部，第二座塔变元层号上统一的可定义良序不能来自传递内模型（定理 N）。
3. **算术句内外相同是否只需自然数与运算不变。** 是（第 6.1 节）。$\Phi$ 含层 1 量词，需要另外的论证：每个图是全函数的图，$\mathcal T$ 与 $\mathbf M_n$ 都能证明这一点（第 6.2 节）。一般的低层句子没有这种不变性，本文不对它们断言 M1。

### 8.3 每一步的状态

| 部分 | 内容 | 等级 |
| --- | --- | --- |
| 0.2 | $\mathrm{AC}^+$ 推出良序与选择模式（库拉托夫斯基配对的写法） | 〔推导·完整〕 |
| 1 | 定理 B，含折叠模型与翻译引理 | 〔推导·完整〕；用到完备性、紧致性、可靠性定理 |
| 1.7 | 推论 1.5（强度），不在 M1 的证明链上 | 第 1、2 条〔推导·完整〕，用到哥德尔第二不完备定理〔只凭记忆〕；第 3 条〔推导·概要〕 |
| 2 | 编码、良序、满足关系、词的编号 | 〔推导·完整〕 |
| 3–4 | 带类型的层级、凝聚 | 〔推导·完整〕 |
| 5 | $\mathbf M_n$ 满足 $\mathcal T_n(\prec)+\mathrm{AC}^+_n$，定理 A | 〔推导·完整〕 |
| 6 | 算术句与 $\Phi$ 的绝对性，定理 M1 | 〔推导·完整〕 |
| 7 | 定理 N | 〔推导·完整〕；用到超幂的 $\omega_1$-饱和性〔只凭记忆〕 |
| 0.5、5.3 | 定理 A 的变换是原始递归的 | 〔推导·概要〕 |
| 1.6 | 对一座塔的系统 $T$ 的版本 | 〔推导·概要〕；复核补出了推导 |
| — | 定理 B 中 $n$ 的显式上界；M1 的原始递归变换 | 〔未证〕，也不影响 M1 |
| — | 前提 P | 〔未证〕，不在本文内 |

### 8.4 复核时先看哪里

错误最可能藏在下面四处；复核对这四处的结论都是成立（复核第 4 节）：
1. 引理 1.3 第 (4) 步“远”的情形：远处量词只通过局部**句子**接触层 $\omega+k$，所以可以把不可定义的 $h^*$ 换成可定义的 $h$。
2. 第 4.2 节 $\beta\in Y$：$\nu_0$ 必须不依赖 $Y$ 所在的层。字母只编码层 $\le\omega+n$ 的对象与自然数，所以 $\nu_0=\omega+n+6$。
3. 定理 4.2 第 3 步：新对象与最小定义被坍缩保持。
4. 第 5.2 节 (T5) 第 3 条：$\mathfrak S_\beta$ 中层 $\lambda$ 的对象恰是 $\mathbf M_n$ 中层 $\lambda$ 的全部对象。

### 8.5 没有做的

- 没有机器检查。
- 没有打开任何文献；证明不引用文献。
- 没有检查前提 P，没有检查冻结证明使用哪些层。
- 没有给出定理 B 的有效版本。
