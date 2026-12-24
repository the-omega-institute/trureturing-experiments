# 条件元定理与纯算术写法的接口：完整书面证明

本文是手工推导。写作环境没有 Lean，文中所有 Lean 代码都**未编译**，也没有运行 `#print axioms`。文中提到的程序都在同目录的 [`rh-sentence-arithmetic-interface-check/`](rh-sentence-arithmetic-interface-check/) 里，下文把这个目录简写成 `check/`；在其中运行 `sh run_all.sh` 重跑全部程序。

引用的两份文件（都在同目录）：
- **原文**：[`rh-sentence-zero-axiom-interpretation.md`](rh-sentence-zero-axiom-interpretation.md)，定理 M2 的书面证明。“原文 §x.y”“DFn”“Ln”“(Tn)”“Nn”“On”“Sn”“(A1)–(A10)”“(Q1)(Q2)”“(E1)(E2)”“(G∀)(G∃)”沿用它的编号。
- **复核**：[`rh-sentence-zero-axiom-interpretation-review.md`](rh-sentence-zero-axiom-interpretation-review.md)；它的证明项在目录 `rh-sentence-zero-axiom-interpretation-check/` 里。“复核 §x.y”“(I1)–(I4)”沿用它的编号。

证据标注：
- 〔推导〕：步骤全部写出，可以逐行核对。
- 〔推导，概要〕：只有路线。
- 〔精确〕：整数或多项式的精确计算，写明程序。
- 〔自检〕：推导或证明项由本目录里自写的小检查器逐步通过。一阶推导用 `check/fol.py`（自然演绎）和 `check/hilbert.py`（原文 §1.2 的希尔伯特演算），L0 的项用 `check/minikernel.py`。它们都不是 Lean，也不能代替编译。
- 〔只凭记忆〕：关于 Lean 内核、核心库或文献的事实，没有核对源码或原文。
- 〔未核〕：没有检查。

## 0. 结论

记号：$\Phi_{\mathrm{ar}}$ 是第 1.3 节写出的 $L_{\mathrm{ar}}=\{0,S,+,\cdot,=\}$ 句子，$\Phi_{\mathrm{ar}}^{\mathrm{Nat}}$ 是它的量词限制到 $\mathrm{Nat}$ 上的版本（复核 §5.1 里的 $\Phi_{\mathrm{ar}}$ 就是后者）。$\Phi$、$\mathcal T$、`Rψ`、L0 同原文。

**定理 A。** $\mathcal T\vdash\Phi\leftrightarrow\Phi_{\mathrm{ar}}^{\mathrm{Nat}}$。〔推导；自检：整条推导由 `check/t_side.py` 造出并通过〕

**定理 B。** 若 $\mathrm{PA}\vdash\Phi_{\mathrm{ar}}$，则 L0 中有类型为 `∀ m, Rψ m = true` 的闭项。〔推导；自检：变换的每条规则、末步的闭项都通过，见第 6.4、8.5 节〕

**定理 B⁺。** 前提换成更弱的 $\mathcal T\vdash\Phi_{\mathrm{ar}}^{\mathrm{Nat}}$，结论不变。〔推导，依赖原文定理 S〕

定理 A 没有前提。定理 B 与 B⁺ 只断言“若有推导，则有闭项”；现在没有人有 $\Phi_{\mathrm{ar}}$ 或 $\Phi$ 的推导，所以这里不产生任何冻结声明。

```
                 第 4 节：逐行相对化               第 5 节：定理 A                原文 M2
  PA ⊢ Φ_ar ─────────────────────► 𝒯 ⊢ Φ_ar^Nat ───────────────► 𝒯 ⊢ Φ ─────────────► ∀ m, Rψ m = true
      │                                  │        （用 β 延长引理）
      │ 第 6 节：直接翻译到 Nat           │ 原文定理 S（模型 D），
      │ （不用集合、不用 𝒯）              │ 再用第 7 节搬运引理
      ▼                                  ▼
  Φ_ar† 的 L0 闭项 ◄─────────────────────┘
      │
      │ 第 8 节：正方向可表示性（带余除法＋沿码归纳，不用中国剩余定理）
      ▼
  ∀ m, Rψ m = true
```

读图：从左上角出发有三条路到同一个类型。最短的一条是“左列向下”，它就是第 9.2 节的最小版本，完全不经过集合层。

各节做了什么：
1. 第 2 节把希尔伯特演算里的演绎定理等导出规则证出来，后面才能按“设……则……”写证明。
2. 第 3 节在 PA 内逐条证明算术引理，直到 β 延长引理 (SE)。每条写明归纳变元与归纳公式，式子都写成加法形式，不出现减法。每条另由程序造出 PA 推导并检查。
3. 第 4 节对 PA 的推导归纳，证明 $\mathrm{PA}\vdash\sigma$ 时 $\mathcal T\vdash\sigma^{\mathrm{Nat}}$（复核的 (I1)）。
4. 第 5 节证明定理 A（复核的 (I3)(I4)）。五个图像用一条统一引理处理。
5. 第 6 节把 PA 的推导直接翻译成 L0 的项，不经过集合。第 7 节说明它与原文译式的关系。第 8 节是正方向可表示性：对复核方 `rh-sentence-zero-axiom-interpretation-check/60_arith.mini` 的逐条审读、一份人能读的证明，以及我自己在 `Nat` 上写的独立版本。
6. 第 9 节合成定理 B，写出最小版本，并说明它与经典保守性结果的关系。
7. 第 10 节是有限核对，第 11 节是限制。

## 1. 系统与公式

### 1.1 PA

语言 $L_{\mathrm{ar}}$：常元 $0$，一元函数 $S$，二元函数 $+$、$\cdot$，等词 $=$。这些符号与 $\mathcal T$ 里的同名符号是同一个符号。演算就是原文 §1.2 的希尔伯特演算，公式只取 $L_{\mathrm{ar}}$ 的公式。非逻辑公理取下列各条的全称闭包：

- (PA1) $\neg\,0=Sn$；(PA2) $Sn=Sm\to n=m$；
- (PA3) $n+0=n$；(PA4) $n+Sm=S(n+m)$；
- (PA5) $n\cdot0=0$；(PA6) $n\cdot Sm=n\cdot m+n$；
- (PA7) 对每个 $L_{\mathrm{ar}}$ 公式 $\varphi(n,\bar p)$：$\varphi(0)\wedge\forall n\,(\varphi(n)\to\varphi(Sn))\to\forall n\,\varphi(n)$。

有的写法另加“非零数是后继”；这里由 (PA7) 推出（引理 a0）。

### 1.2 缩写（$L_{\mathrm{ar}}$ 中）

约束变元总取新的，避免捕获。$1:\equiv S0$，$2:\equiv SS0$，$\neg A:\equiv A\to\bot$，$A\leftrightarrow B:\equiv(A\to B)\wedge(B\to A)$，$A\wedge B\wedge C$ 读作 $A\wedge(B\wedge C)$。

| 缩写 | 展开 | 读法 |
| --- | --- | --- |
| $x\le y$ | $\exists d\,(x+d=y)$ | |
| $x<y$ | $Sx\le y$ | |
| $z\mid x$ | $\exists q\,(q\cdot z=x)$ | |
| $\mathrm{Cp}(x,y)$ | $\forall z\,(z\mid x\to z\mid y\to z=1)$ | 互素 |
| $\mu(d,i)$ | 项 $S(Si\cdot d)$ | $1+(i+1)d$ |
| $\mathrm{Rem}(c,m,w)$ | $w<m\wedge\exists q\,(q\cdot m+w=c)$ | $w$ 是 $c$ 除以 $m$ 的余数 |
| $\mathrm{Bt}(c,d,i,w)$ | $\mathrm{Rem}(c,\mu(d,i),w)$ | $\beta(c,d,i)=w$ |
| $\pi(x,y)$ | 项 $(x+y)\cdot(x+y)+x$ | 配对 |

### 1.3 图像公式与 $\Phi_{\mathrm{ar}}$

设 $g_0$ 是闭项，$\mathrm{St}(u,w,w')$ 是 $L_{\mathrm{ar}}$ 公式（可以带参数）。令
$$\mathrm{Gr}^{\mathrm{ar}}[g_0,\mathrm{St}](k,y):\equiv\exists c\,\exists d\,\Big(\mathrm{Bt}(c,d,0,g_0)\wedge\mathrm{Bt}(c,d,k,y)\wedge\forall u\,\big(u<k\to\forall w\,\forall w'\,(\mathrm{Bt}(c,d,u,w)\to\mathrm{Bt}(c,d,Su,w')\to\mathrm{St}(u,w,w'))\big)\Big).$$

五个实例（与复核 §5.1 的表相同）：

| 名称 | 参数 | $g_0$ | $\mathrm{St}(u,w,w')$ | Lean 函数（原文 §9.1） |
| --- | --- | --- | --- | --- |
| $\mathrm{Gr}^{\mathrm{ar}}_{\mathrm{pw}}(a,k,y)$ | $a$ | $1$ | $w'=w\cdot a$ | `pw a` |
| $\mathrm{Gr}^{\mathrm{ar}}_{\mathrm{fact}}(k,y)$ | | $1$ | $w'=w\cdot Su$ | `fact` |
| $\mathrm{Gr}^{\mathrm{ar}}_{A}(e,k,y)$ | $e$ | $1$ | $\exists z\,(\mathrm{Gr}^{\mathrm{ar}}_{\mathrm{pw}}(e,Su,z)\wedge w'=Su\cdot w+z)$ | `rhsA e` |
| $\mathrm{Gr}^{\mathrm{ar}}_{\mathrm{isq}}(k,y)$ | | $0$ | $(Sw\cdot Sw\le Su\to w'=Sw)\wedge(\neg\,Sw\cdot Sw\le Su\to w'=w)$ | `isq` |
| $\mathrm{Gr}^{\mathrm{ar}}_{\mathrm{bl}}(k,y)$ | | $0$ | $\exists z\,\big(\mathrm{Gr}^{\mathrm{ar}}_{\mathrm{pw}}(2,w,z)\wedge(z\le Su\to w'=Sw)\wedge(\neg\,z\le Su\to w'=w)\big)$ | `bl` |

令 $\mathrm{CM}(m,l):\equiv\forall j\,(1\le j\to j\le m\to\exists q\,(q\cdot j=l))$，$\hat e:\equiv m+i\cdot(b\cdot b)$，
$$R_{\mathrm{ar}}(m):\equiv\exists i\,\exists b\,\exists f\,\exists r\,\exists l\,\big(\mathrm{Gr}^{\mathrm{ar}}_{\mathrm{isq}}(m,i)\wedge\mathrm{Gr}^{\mathrm{ar}}_{\mathrm{bl}}(m,b)\wedge\mathrm{Gr}^{\mathrm{ar}}_{\mathrm{fact}}(\hat e+\hat e,f)\wedge\mathrm{Gr}^{\mathrm{ar}}_{A}(\hat e,\hat e+\hat e,r)\wedge1\le l\wedge\mathrm{CM}(m,l)\wedge f\cdot l\le r\big),$$
$$\Phi_{\mathrm{ar}}:\equiv\forall m\,(1\le m\to R_{\mathrm{ar}}(m)).$$

$\Phi_{\mathrm{ar}}$ 是 $L_{\mathrm{ar}}$ 的句子。

### 1.4 相对化

$\mathrm{Nat}(x)$ 是 $\mathcal T$ 的缩写 $\mathrm{Lv}_0(x,0)$（原文 §1.1）。对 $L_{\mathrm{ar}}$ 公式 $A$，$A^{\mathrm{Nat}}$ 是 $\mathcal T$ 的公式：
- 原子公式与 $\bot$ 不变；$\wedge,\vee,\to$ 逐项相对化；
- $(\forall x\,A)^{\mathrm{Nat}}:\equiv\forall x\,(\mathrm{Nat}(x)\to A^{\mathrm{Nat}})$，$(\exists x\,A)^{\mathrm{Nat}}:\equiv\exists x\,(\mathrm{Nat}(x)\wedge A^{\mathrm{Nat}})$。

也就是把 $\forall,\exists$ 换成原文的 $\forall^{\mathrm n},\exists^{\mathrm n}$。所以：
- $(x\le y)^{\mathrm{Nat}}$、$\mathrm{CM}(m,l)^{\mathrm{Nat}}$ 与原文 §9.1 的 $x\le y$、$\mathrm{CM}(m,l)$ 逐字相同；
- $\Phi_{\mathrm{ar}}^{\mathrm{Nat}}$ 与复核 §5.1 的 $\Phi_{\mathrm{ar}}$ 逐字相同。

## 2. 演算的导出规则

本节对任意一组句子 $\mathrm{Th}$（作为非逻辑公理）成立；下文用于 $\mathrm{Th}=\mathrm{PA}$ 与 $\mathrm{Th}=\mathcal T$。全部〔推导〕。

**记号。** $\Gamma$ 是有限个公式。$\Gamma\vdash A$ 指存在一列以 $A$ 结尾的公式，每一条是逻辑公理、$\mathrm{Th}$ 的公理、$\Gamma$ 的成员，或由前面的公式经 (MP)(G∀)(G∃) 得到，**并且每次使用 (G∀)(G∃) 时，被量化的变元不在 $\Gamma$ 的任何公式中自由出现**。$\Gamma=\varnothing$ 时就是原文 §1.2 的可证性。

### 2.1 四条命题规则

- **(syl)** 由 $P\to Q$、$Q\to R$ 得 $P\to R$。(A1) 与 (MP) 给出 $P\to(Q\to R)$；(A2) 是 $(P\to(Q\to R))\to((P\to Q)\to(P\to R))$；(MP) 两次。
- **(exch)** 由 $A\to(F\to H)$ 得 $F\to(A\to H)$。(A2) 与 (MP) 给出 $(A\to F)\to(A\to H)$；(A1) 是 $F\to(A\to F)$；用 (syl)。
- **(cur)** 由 $A\wedge B\to G$ 得 $A\to(B\to G)$。(A1) 与 (MP) 给出 $B\to(A\wedge B\to G)$；(A2) 与 (MP) 给出 $(B\to A\wedge B)\to(B\to G)$；(A5) 是 $A\to(B\to A\wedge B)$；用 (syl)。
- **(unc)** 由 $A\to(B\to G)$ 得 $A\wedge B\to G$。(A3) 与 (syl) 给出 $A\wedge B\to(B\to G)$；(A4) 是 $A\wedge B\to B$；(A2) 与 (MP) 两次。

### 2.2 演绎定理

**(DT)** 若 $\Gamma,A\vdash C$，则 $\Gamma\vdash A\to C$。

证明：对 $\Gamma,A\vdash C$ 的推导的行归纳，证明每一行 $E$ 都有 $\Gamma\vdash A\to E$。
- $E$ 是公理或 $\Gamma$ 的成员：由 $E$ 与 (A1) 的 $E\to(A\to E)$。
- $E$ 是 $A$：(A2) 的实例 $(A\to((A\to A)\to A))\to((A\to(A\to A))\to(A\to A))$，前两个前件都是 (A1) 的实例，(MP) 两次。
- $E$ 由 $F$ 与 $F\to E$ 经 (MP) 得到：归纳假设给出 $A\to F$ 与 $A\to(F\to E)$，用 (A2) 与 (MP) 两次。
- $E$ 是 $B\to\forall x\,F$，由 $B\to F$ 经 (G∀) 得到：$x$ 不在 $B$、$\Gamma$、$A$ 中自由出现。归纳假设是 $A\to(B\to F)$；(unc) 给出 $A\wedge B\to F$；$x$ 不在 $A\wedge B$ 中自由出现，(G∀) 给出 $A\wedge B\to\forall x\,F$；(cur)。
- $E$ 是 $\exists x\,F\to H$，由 $F\to H$ 经 (G∃) 得到：$x$ 不在 $H$、$\Gamma$、$A$ 中自由出现。归纳假设是 $A\to(F\to H)$；(exch) 给出 $F\to(A\to H)$；$x$ 不在 $A\to H$ 中自由出现，(G∃) 给出 $\exists x\,F\to(A\to H)$；(exch)。

新推导里 (G∀)(G∃) 的变元仍不在 $\Gamma$ 中自由出现。∎

### 2.3 其余规则

- **(Gen)** 若 $\Gamma\vdash A$ 且 $x$ 不在 $\Gamma$ 中自由出现，则 $\Gamma\vdash\forall x\,A$。取闭公式 $B:\equiv\bot\to\bot$，它是 (A9) 的实例。由 $A$ 与 (A1) 得 $B\to A$，(G∀) 得 $B\to\forall x\,A$，再与 $B$ 用 (MP)。
- **(Spec)** 由 $\forall x\,A$ 得 $A[t/x]$：(Q1)。**(∃I)** 由 $A[t/x]$ 得 $\exists x\,A$：(Q2)。
- **(∃E)** 若 $\Gamma\vdash\exists x\,A$，$\Gamma,A\vdash C$，且 $x$ 不在 $\Gamma$、$C$ 中自由出现，则 $\Gamma\vdash C$。由 (DT) 得 $\Gamma\vdash A\to C$，再用 (G∃) 与 (MP)。
- **(∨E)** 若 $\Gamma,A\vdash C$ 且 $\Gamma,B\vdash C$，则 $\Gamma,A\vee B\vdash C$：(DT) 与 (A8)。
- **(RAA)** 若 $\Gamma,\neg A\vdash\bot$，则 $\Gamma\vdash A$：(DT) 给出 $\neg\neg A$，再用 (A10)。
- **(EM)** $\vdash A\vee\neg A$。设 $\neg(A\vee\neg A)$。由 (A6)，$A$ 推出 $\bot$，所以 $\neg A$；由 (A7) 得 $A\vee\neg A$，矛盾。用 (RAA)。
- **(Eq)** 等词的对称、传递与同余。
  - 对称：(E2) 取公式 $x=s$，得 $s=t\to(s=s\to t=s)$；$s=s$ 由 (E1)(Gen)(Spec)。
  - 传递：(E2) 取 $r=x$，得 $s=t\to(r=s\to r=t)$。
  - 同余：(E2) 取 $f(\dots s\dots)=f(\dots x\dots)$，配 (E1)。
- **(Ind)** 在 PA 中，若 $\Gamma\vdash\varphi(0)$，$\Gamma,\varphi(n)\vdash\varphi(Sn)$，且 $n$ 不在 $\Gamma$ 中自由出现，则 $\Gamma\vdash\forall n\,\varphi(n)$。由 (DT)(Gen) 得 $\forall n\,(\varphi(n)\to\varphi(Sn))$，用 (A5) 合取，再对 (PA7) 的实例用 (Spec)（参数取自身）与 (MP)。所以**归纳时可以带不含归纳变元的附加假设**。
- 约束变元换名：$\forall x\,A\vdash\forall y\,A[y/x]$（$y$ 可代入且不在 $\forall x\,A$ 中自由出现）由 (Spec)(Gen) 得到；$\exists$ 的情形由 (∃I)(G∃) 得到。

下文的证明按自然演绎的习惯写（“设”“取”“分情形”“归纳”）。每一步都是上面某条规则的应用，所以都能机械地展开成原文 §1.2 的推导。

## 3. PA 内的算术引理

本节全部在 PA 中工作，全部〔推导〕。每条归纳写明归纳变元与归纳公式；其余字母是参数。式子只用 $0,S,+,\cdot$ 写成加法形式，不出现减法。标 $(e_i)$ 的等式是半环恒等式，由 (SR) 得到，两边展开相同这一点由程序 `check/check_identities.py` 逐条核对〔精确〕。

**程序核对**〔自检〕。本节从 a0 到 (Pair) 的每条陈述（分项和几条辅助重排各算一条，共 71 条）都另写成 PA 的推导，在 `check/pa_lemmas.py`，见证与本节写的相同。`check/fol.py` 只允许自然演绎的规则、等词规则和 (PA1)–(PA7)，它接受全部 71 条，每条都是没有剩余假设、没有自由变元的定理。半环恒等式在那里也逐步展开成推导，不当作已知。(INI)(EXT)(LNP) 对一个任意的公式字母检查，所以覆盖一切公式。推导的步数：(D1) 450，(D2) 778，(Bez) 1589，(Cop) 2609，(CRT) 2222，(SE) 4135，(EXT) 4255。8 条故意写错的推导全部被拒绝。

### 3.1 加法与乘法

| 编号 | 陈述 | 归纳 | 证明 |
| --- | --- | --- | --- |
| a0 | $n=0\vee\exists n'\,(n=Sn')$ | 对 $n$ | $0$：$0=0$。后继：$Sn=Sn$，取 $n':=n$ |
| a1 | $0+n=n$ | 对 $n$ | $0$：(PA3)。后继：$0+Sn=S(0+n)=Sn$，用 (PA4) 与归纳假设 |
| a2 | $Sn+m=S(n+m)$ | 对 $m$ | $0$：两边由 (PA3) 都是 $Sn$。后继：$Sn+Sm=S(Sn+m)=SS(n+m)=S(n+Sm)$ |
| a3 | $n+m=m+n$ | 对 $m$ | $0$：$n+0=n=0+n$（a1）。后继：$n+Sm=S(n+m)=S(m+n)=Sm+n$（a2） |
| a4 | $(n+m)+k=n+(m+k)$ | 对 $k$ | $0$：(PA3) 两次。后继：两边由 (PA4) 化为 $S((n+m)+k)$ 与 $S(n+(m+k))$ |
| a5 | $n+m=n+k\to m=k$ | 对 $n$ | $0$：a1。后继：$Sn+m=Sn+k$ 由 a2 化为 $S(n+m)=S(n+k)$，(PA2) 后用归纳假设 |
| a6 | $n+m=0\to n=0\wedge m=0$ | 无 | 对 $m$ 用 a0。若 $m=Sm'$，则 $n+m=S(n+m')\ne0$，矛盾；所以 $m=0$，$n=n+0=0$ |
| a7 | $0\cdot n=0$ | 对 $n$ | $0$：(PA5)。后继：$0\cdot Sn=0\cdot n+0=0\cdot n=0$ |
| a8 | $Sn\cdot m=n\cdot m+m$ | 对 $m$ | $0$：两边都是 $0$。后继：$Sn\cdot Sm=Sn\cdot m+Sn=(n\cdot m+m)+Sn=S((n\cdot m+m)+n)$，$n\cdot Sm+Sm=(n\cdot m+n)+Sm=S((n\cdot m+n)+m)$，两者由 a3、a4 相等 |
| a9 | $n\cdot m=m\cdot n$ | 对 $m$ | $0$：a7。后继：$n\cdot Sm=n\cdot m+n=m\cdot n+n=Sm\cdot n$（a8） |
| a10 | $n\cdot(m+k)=n\cdot m+n\cdot k$，$(m+k)\cdot n=m\cdot n+k\cdot n$ | 第一式对 $k$ | $0$：(PA3)(PA5)。后继：$n\cdot S(m+k)=n\cdot(m+k)+n=(n\cdot m+n\cdot k)+n=n\cdot m+n\cdot Sk$（a4）。第二式由 a9 |
| a11 | $(n\cdot m)\cdot k=n\cdot(m\cdot k)$ | 对 $k$ | $0$：两边都是 $0$。后继：$(n\cdot m)\cdot k+n\cdot m=n\cdot(m\cdot k)+n\cdot m=n\cdot(m\cdot k+m)$（a10） |
| a12 | $n\cdot1=n$，$1\cdot n=n$ | 无 | $n\cdot S0=n\cdot0+n=0+n=n$；另一式由 a9 |
| a13 | $n+1=Sn$ | 无 | $n+S0=S(n+0)=Sn$ |

**(SR) 半环恒等式。** 单项式是变元的有限多重集。项 $t$ 的展开 $M(t)$ 是单项式的有限多重集：$M(x)=\{x\}$，$M(0)=\varnothing$，$M(St)=M(t)+\{1\}$（$1$ 是空单项式），$M(t+u)=M(t)+M(u)$，$M(t\cdot u)=\{pq:p\in M(t),q\in M(u)\}$。**若 $M(t)=M(u)$，则 $\mathrm{PA}\vdash t=u$。**

证明。固定变元与单项式的全序。单项式 $p=\{x_1\le\dots\le x_r\}$ 写成项 $\hat p:=(\cdots(1\cdot x_1)\cdots)\cdot x_r$，多重集 $M=\{p_1\le\dots\le p_s\}$ 写成项 $\hat M:=(\cdots(0+\hat p_1)+\cdots)+\hat p_s$。由 a3、a4，同一组加数按任何次序、任何括号相加，结果可证相等（相邻对换）；由 a9、a11，乘积也一样。对 $t$ 归纳证明 $\mathrm{PA}\vdash t=\widehat{M(t)}$：
- 变元：a1、a12。$0$：就是 $0$。
- $St$：由 a13，$St=t+1=\widehat{M(t)}+1$，重排加数。
- $t+u$：两个和相接，用 a1、a4 去掉多余的 $0$ 与括号，重排。
- $t\cdot u$：用 a10 两边展开成 $\hat p\cdot\hat q$ 的和（空和用 a7、(PA5)），每个 $\hat p\cdot\hat q$ 由 a9、a11、a12 等于 $\widehat{pq}$，重排。

所以 $t=\widehat{M(t)}=\widehat{M(u)}=u$。∎

### 3.2 序

- **o0** $x<y\leftrightarrow\exists d\,(x+Sd=y)$。因为 $Sx+d=S(x+d)=x+Sd$（a2、(PA4)）。
- **o1** $x\le x$；$x\le x+k$；$0\le x$；$x<Sx$；$1\le Sx$。依次取 $d:=0,k,x,0,x$，后两条用 a1、a2。
- **o2** $x\le y\wedge y\le z\to x\le z$（a4）。所以 $x<y\wedge y\le z\to x<z$。又 $x\le y\wedge y<z\to x<z$：$x+d=y$，$y+Se=z$，则 $x+S(d+e)=z$，用 o0。
- **o3** $x\le y\leftrightarrow Sx\le Sy$（a2、(PA2)）。所以 $x<Sy\leftrightarrow x\le y$。
- **o4** $x\le y\leftrightarrow x<y\vee x=y$。($\to$) $x+d=y$，对 $d$ 用 a0：$d=0$ 时 $x=y$，$d=Sd'$ 时用 o0。($\leftarrow$) o0、o1。合并 o3，得 $x\le Sy\leftrightarrow x\le y\vee x=Sy$。
- **o5** $\neg\,x<x$：否则 $x+Sd=x=x+0$，a5 给出 $Sd=0$，与 (PA1) 矛盾。$\neg\,x<0$：$Sx+d=S(x+d)\ne0$。$x\le0\to x=0$：a6。
- **o6** $x\le y\vee y<x$。对 $x$ 归纳，归纳公式 $x\le y\vee y<x$，$y$ 是参数。$0$：$0\le y$。后继：若 $x\le y$，由 o4，或 $x<y$，即 $Sx\le y$；或 $x=y$，则 $y<Sx$。若 $y<x$，则 $y<x\le Sx$，用 o2。
  推论：$\neg\,x\le y\to y<x$；$x<y\to\neg\,y\le x$（否则 $x<x$）；三分 $x<y\vee x=y\vee y<x$（o4）。
- **o7** $x\le y\to z\cdot x\le z\cdot y$：$z\cdot(x+d)=z\cdot x+z\cdot d$（a10）。
- **o8** $1\le z\to x\le z\cdot x$：$z=1+d$，$(1+d)\cdot x=x+d\cdot x$ $(e_{17})$。所以 $1\le x\wedge1\le y\to1\le x\cdot y$。
- **o9** $1\le n\leftrightarrow\exists n'\,(n=Sn')\leftrightarrow\neg\,n=0$。$1+d=Sd$（a3、a13）给出第一个蕴含；$1\le Sn'$ 由 o1；其余由 a0 与 (PA1)。

### 3.3 最小数原理

**(LNP)** 对每个公式 $\varphi(n)$：$\exists n\,\varphi(n)\to\exists n\,\big(\varphi(n)\wedge\forall m\,(m<n\to\neg\varphi(m))\big)$。

证明。设结论不成立，记作 $(\ast)$。对 $n$ 归纳，归纳公式 $\chi(n):\equiv\forall m\,(m<n\to\neg\varphi(m))$。
- $\chi(0)$：o5。
- $\chi(n)\to\chi(Sn)$：设 $m<Sn$。由 o3、o4，$m<n$ 或 $m=n$。前者用 $\chi(n)$。后者若有 $\varphi(m)$，则 $\varphi(n)\wedge\chi(n)$，与 $(\ast)$ 矛盾，所以 $\neg\varphi(m)$。

于是对任意 $n$，由 $\chi(Sn)$ 与 $n<Sn$ 得 $\neg\varphi(n)$，与 $\exists n\,\varphi(n)$ 矛盾。用 (RAA)。∎

### 3.4 带余除法

**(D1) 存在。** $1\le m\to\exists w\,\mathrm{Rem}(c,m,w)$。

对 $c$ 归纳，归纳公式 $\exists w\,\big(w<m\wedge\exists q\,(q\cdot m+w=c)\big)$，附加假设 $1\le m$。
- $c=0$：$w:=0$，$q:=0$。$0<m$ 就是 $1\le m$；$0\cdot m+0=0$。
- 后继：设 $w<m$，$q\cdot m+w=c$。则 $Sw\le m$，由 o4，$Sw<m$ 或 $Sw=m$。
  - $Sw<m$：取 $w:=Sw$，$q$ 不变，$q\cdot m+Sw=S(q\cdot m+w)=Sc$。
  - $Sw=m$：取 $w:=0$，$q:=Sq$。$Sq\cdot m+0=q\cdot m+m$ $(e_1)$ $=q\cdot m+Sw=Sc$，且 $0<m$。∎

**(D2) 唯一。** $\mathrm{Rem}(c,m,w)\wedge\mathrm{Rem}(c,m,w')\to w=w'$。

设 $q\cdot m+w=c=q'\cdot m+w'$，$w,w'<m$。对 $q,q'$ 用三分。
- $q<q'$：$Sq+e=q'$。由 $(e_2)$，$q'\cdot m+w'=(Sq+e)\cdot m+w'=q\cdot m+(m+(e\cdot m+w'))$。由 a5，$w=m+(e\cdot m+w')$，所以 $m\le w$，与 $w<m$ 合起来得 $w<w$，矛盾（o2、o5）。
- $q'<q$：对称。
- $q=q'$：a5 给出 $w=w'$。∎

**(D3)** $\mathrm{Rem}(c,m,w)\to w\le c$：$w+q\cdot m=c$（a3）。

**(D4)** $\mathrm{Rem}(c,m,w)\wedge m\mid z\to\mathrm{Rem}(c+z,m,w)$：$c=q\cdot m+w$，$z=q'\cdot m$，由 $(e_3)$，$(q+q')\cdot m+w=c+z$。

### 3.5 整除

- **v1** $z\mid0$（$q:=0$），$z\mid z$（$q:=1$），$z\mid q\cdot z$。
- **v2** $z\mid x\to z\mid k\cdot x$，$z\mid x\to z\mid x\cdot k$：$(k\cdot q)\cdot z=k\cdot(q\cdot z)$（a11）；第二式由 a9。
- **v3** $z\mid x\wedge x\mid y\to z\mid y$：v2 的特例。
- **v4** $z\mid x\wedge z\mid x+y\to z\mid y$。设 $q\cdot z=x$，$q'\cdot z=x+y$。由 o6，$q\le q'$ 或 $q'<q$。
  - $q+e=q'$：$x+y=(q+e)\cdot z=x+e\cdot z$，a5 给出 $y=e\cdot z$。
  - $q'+Se=q$（o0）：$x=(q'+Se)\cdot z=(x+y)+Se\cdot z=x+(y+Se\cdot z)$。由 $x=x+0$ 与 a5，$y+Se\cdot z=0$，a6 给出 $y=0$，v1。
- **v5** $z\mid1\to z=1$。设 $q\cdot z=1$。$q,z$ 都不是 $0$（a7、(PA5)、(PA1)），所以 $q=Sq'$，$z=Sz'$，$1=S(q'\cdot Sz'+z')$ $(e_4)$。(PA2) 给出 $q'\cdot Sz'+z'=0$，a6 给出 $z'=0$。
- **v6** $z\mid x\wedge1\le x\to1\le z$。若 $z=0$，则 $x=q\cdot0=0$，与 o9 矛盾；用 a0、o9。
- $\mathrm{Cp}(x,y)\leftrightarrow\mathrm{Cp}(y,x)$：交换两个前件（(exch)）。

### 3.6 公倍数

**(CM)** $\exists D_0\,\big(1\le D_0\wedge\forall j\,(1\le j\to j\le n\to j\mid D_0)\big)$。

对 $n$ 归纳，归纳公式就是陈述本身。
- $n=0$：$D_0:=1$。$j\le0$ 给出 $j=0$（o5），与 $1\le j$ 矛盾（o9），条件空成立。
- 后继：设 $D_0$ 对 $n$ 合用，取 $D_0\cdot Sn$。$1\le D_0\cdot Sn$ 由 o8。设 $1\le j\le Sn$，由 o4，$j\le n$ 时 $j\mid D_0\mid D_0\cdot Sn$（v2）；$j=Sn$ 时 $Sn\mid D_0\cdot Sn$（v1）。∎

### 3.7 Bezout

**(Bez)** $1\le P\wedge1\le m\wedge\mathrm{Cp}(P,m)\to\exists x\,\exists u\,(x\cdot P=u\cdot m+1)$。

证明。由 o9 写 $P=SP'$，$m=Sm'$。令
$$\varphi(g):\equiv1\le g\wedge\exists x\,\exists u\,(x\cdot P=u\cdot m+g).$$
$\varphi(P)$ 成立：$x:=1$，$u:=0$。由 (LNP) 取最小的 $g$，并取 $x,u$ 使 $x\cdot P=u\cdot m+g$。

**(i) $g\mid P$。** 由 (D1) 取 $q,r$ 使 $q\cdot g+r=P$，$r<g$。若 $r=0$，则 $q\cdot g=P$。若 $r\ne0$，则 $1\le r$。令 $x_1:=S(q\cdot(x\cdot m'))$，$u_1:=q\cdot g+q\cdot(m'\cdot u)$，则
$$x_1\cdot P\overset{e_5}{=}P+(q\cdot m')\cdot(x\cdot P)=(q\cdot g+r)+(q\cdot m')\cdot(u\cdot m+g)\overset{e_6}{=}u_1\cdot m+r.$$
所以 $\varphi(r)$，而 $r<g$，与 $g$ 最小矛盾。

**(ii) $g\mid m$。** 由 (D1) 取 $q,r$ 使 $q\cdot g+r=m$，$r<g$。若 $r=0$，则 $q\cdot g=m$。若 $r\ne0$，则 $1\le r$。令 $x_2:=q\cdot(x\cdot m')+m$，$u_2:=(q\cdot(m'\cdot u)+P')+q\cdot g$，则
$$x_2\cdot P\overset{e_7}{=}(q\cdot m')\cdot(x\cdot P)+m\cdot SP'=(q\cdot m')\cdot(u\cdot m+g)+(m\cdot P'+(q\cdot g+r))\overset{e_8}{=}u_2\cdot m+r.$$
中间一步用 (PA6)：$m\cdot SP'=m\cdot P'+m$，再把末尾的 $m$ 换成 $q\cdot g+r$。所以 $\varphi(r)$，矛盾。

由 (i)(ii) 与 $\mathrm{Cp}(P,m)$，$g=1$。∎

$x_1,x_2$ 就是通常的 $1-qx$ 与 $-qx$ 模 $m$ 的非负代表，用 $m'=m-1$ 代替 $-1$；$x_2$ 里多加的 $m$ 是为了不必讨论 $q=0$ 的情形。

### 3.8 Euclid 引理

**(Eu)** $1\le z\wedge1\le x\wedge\mathrm{Cp}(z,x)\wedge z\mid x\cdot y\to z\mid y$。

由 $\mathrm{Cp}(x,z)$ 与 (Bez)（取 $P:=x$，$m:=z$）得 $a,u$ 使 $a\cdot x=u\cdot z+1$。两边乘 $y$：
$$a\cdot(x\cdot y)\overset{e_9}{=}(a\cdot x)\cdot y=(u\cdot z+1)\cdot y\overset{e_{10}}{=}(u\cdot y)\cdot z+y.$$
$z$ 整除左边（v2），也整除 $(u\cdot y)\cdot z$（v1），由 v4 得 $z\mid y$。∎

### 3.9 模数两两互素

**(Cop)** 设 $1\le D$，$\forall j\,(1\le j\to j\le n\to j\mid D)$，$i<j$，$j\le n$。则 $\mathrm{Cp}(\mu(D,i),\mu(D,j))$。

证明。$i<j$ 给出 $e$ 使 $Si+e=j$。令 $s:=Se$，则 $1\le s$，$i+s=j$（a2、(PA4)），$Sj=Si+s$ $(e_{12})$，所以
$$\mu(D,j)=S((Si+s)\cdot D)\overset{e_{11}}{=}\mu(D,i)+s\cdot D.$$
设 $z\mid\mu(D,i)$，$z\mid\mu(D,j)$。
1. 由 v4，$z\mid s\cdot D$，所以 $z\mid D\cdot s$。
2. $\mathrm{Cp}(z,D)$：设 $w\mid z$，$w\mid D$。则 $w\mid\mu(D,i)=Si\cdot D+1$（v3、a13），$w\mid Si\cdot D$（v2），由 v4 得 $w\mid1$，由 v5 得 $w=1$。
3. $1\le z$：v6，因为 $1\le\mu(D,i)$（o1）。
4. 由 1–3 与 (Eu)（取 $x:=D$，$y:=s$），$z\mid s$。
5. $1\le s$，$s\le j$（$s+i=j$），$j\le n$，所以 $s\mid D$。由 v3，$z\mid D$。
6. $z\mid z$，$z\mid D$，由 2 得 $z=1$。∎

### 3.10 中国剩余定理的一步

**(CRT)** $1\le P\wedge\mathrm{Cp}(P,m)\wedge r<m\to\exists t\,\mathrm{Rem}(c_0+t\cdot P,m,r)$。

证明。$r<m$ 给出 $1\le m$（$1\le Sr\le m$）。由 (Bez) 取 $x,u$ 使 $x\cdot P=u\cdot m+1$。由 (D1) 取 $q,r_0$ 使 $q\cdot m+r_0=c_0$，$r_0<m$，并取 $e$ 使 $r_0+e=m$。令 $t:=x\cdot(r+e)$。则
$$c_0+t\cdot P\overset{e_{13}}{=}(q\cdot m+r_0)+(r+e)\cdot(x\cdot P)=(q\cdot m+r_0)+(r+e)\cdot(u\cdot m+1)\overset{e_{14}}{=}\big((q+(r+e)\cdot u)\cdot m+(r_0+e)\big)+r.$$
把 $r_0+e$ 换成 $m$，由 $(e_{15})$ 等于 $S(q+(r+e)\cdot u)\cdot m+r$。又 $r<m$，所以 $\mathrm{Rem}(c_0+t\cdot P,m,r)$。∎

$r+e$ 就是 $r+m-r_0$，是正数，不需要减法。

### 3.11 β 延长引理

**(SE)** $\forall c\,\forall d\,\forall k\,\forall w\,\exists c'\,\exists d'\,\Big(\forall i\,\big(i\le k\to\forall v\,(\mathrm{Bt}(c,d,i,v)\to\mathrm{Bt}(c',d',i,v))\big)\wedge\mathrm{Bt}(c',d',Sk,w)\Big)$。

证明。固定 $c,d,k,w$。令
$$\mathrm{val}(i,v):\equiv(i\le k\wedge\mathrm{Bt}(c,d,i,v))\vee(i=Sk\wedge v=w).$$

**第 1 步：$\mathrm{val}$ 在 $i\le Sk$ 上是有界函数。**
- 存在：$i\le Sk\to\exists v\,\mathrm{val}(i,v)$。由 o4，$i\le k$ 时用 (D1)，因为 $1\le\mu(d,i)$；$i=Sk$ 时取 $v:=w$。
- 唯一：$\mathrm{val}(i,v)\wedge\mathrm{val}(i,v')\to v=v'$。两边都是第一支用 (D2)，都是第二支时 $v=w=v'$；一支 $i\le k$、另一支 $i=Sk$ 时 $k<k$，矛盾。
- 有界：$\mathrm{val}(i,v)\to v\le c+w$。第一支由 (D3)，$v\le c$；第二支 $v=w$。

**第 2 步：取 $D$。** 由 (CM)（取 $n:=Sk$）得 $D_0$。令 $D:=D_0\cdot S(c+w)$。
- $1\le j\le Sk\to j\mid D$（v2）。
- $S(c+w)\le D$（o8），所以 $1\le D$。
- $v\le c+w\to v<\mu(D,i)$，对一切 $i$：$Sv\le S(c+w)\le D\le Si\cdot D\le\mu(D,i)$（o3、o8、o1）。

由 (Cop)，$i<l\le Sk$ 时 $\mathrm{Cp}(\mu(D,i),\mu(D,l))$。

**第 3 步：逐个编码。** 对 $j$ 归纳，归纳公式是
$$\varepsilon(j):\equiv j\le SSk\to\exists C\,\exists P\,\big(1\le P\wedge E_1\wedge E_2\big),$$
$$E_1:\equiv\forall i\,\big(i<j\to\mu(D,i)\mid P\wedge\forall v\,(\mathrm{val}(i,v)\to\mathrm{Rem}(C,\mu(D,i),v))\big),\qquad E_2:\equiv\forall l\,\big(j\le l\to l\le Sk\to\mathrm{Cp}(P,\mu(D,l))\big).$$
参数是 $c,d,k,w,D$。

- $\varepsilon(0)$：$C:=0$，$P:=1$。$E_1$ 空成立（o5）。$E_2$：$z\mid1$ 给出 $z=1$（v5）。
- $\varepsilon(j)\to\varepsilon(Sj)$：设 $Sj\le SSk$，则 $j\le Sk$ 且 $j\le SSk$。取 $\varepsilon(j)$ 的 $C,P$。取 $v_j$ 使 $\mathrm{val}(j,v_j)$，由第 2 步 $v_j<\mu(D,j)$。由 $E_2$（$l:=j$），$\mathrm{Cp}(P,\mu(D,j))$。由 (CRT) 取 $t$ 使 $\mathrm{Rem}(C+t\cdot P,\mu(D,j),v_j)$。令 $C':=C+t\cdot P$，$P':=P\cdot\mu(D,j)$。
  - $1\le P'$：o8。
  - $E_1$。设 $i<Sj$，则 $i<j$ 或 $i=j$。
    - $i<j$：$\mu(D,i)\mid P$，所以 $\mu(D,i)\mid P'$，且 $\mu(D,i)\mid t\cdot P$。$\mathrm{val}(i,v)$ 给出 $\mathrm{Rem}(C,\mu(D,i),v)$，由 (D4) 得 $\mathrm{Rem}(C',\mu(D,i),v)$。
    - $i=j$：$\mu(D,j)\mid P'$（v1）。$\mathrm{val}(j,v)$ 给出 $v=v_j$（唯一），所以 $\mathrm{Rem}(C',\mu(D,j),v)$。
  - $E_2$。设 $Sj\le l\le Sk$，$z\mid P\cdot\mu(D,j)$，$z\mid\mu(D,l)$。先有 $\mathrm{Cp}(z,P)$：若 $w'\mid z$，$w'\mid P$，则 $w'\mid\mu(D,l)$，由旧的 $E_2$（$j\le l$）得 $w'=1$。又 $1\le z$（v6）、$1\le P$，由 (Eu) 得 $z\mid\mu(D,j)$。$j<l\le Sk$，由 (Cop) 得 $z=1$。

**第 4 步。** 由 $\varepsilon(SSk)$ 取 $C$，令 $c':=C$，$d':=D$。
- 设 $i\le k$，$\mathrm{Bt}(c,d,i,v)$。则 $\mathrm{val}(i,v)$ 且 $i<SSk$，由 $E_1$ 得 $\mathrm{Rem}(C,\mu(D,i),v)$，即 $\mathrm{Bt}(c',d',i,v)$。
- $\mathrm{val}(Sk,w)$ 且 $Sk<SSk$，由 $E_1$ 得 $\mathrm{Bt}(c',d',Sk,w)$。∎

### 3.12 图像公式的初值与延长

设 $g_0$ 是闭项，$\mathrm{St}(u,w,w')$ 是任意 $L_{\mathrm{ar}}$ 公式，$\mathrm{Gr}^{\mathrm{ar}}$ 指 $\mathrm{Gr}^{\mathrm{ar}}[g_0,\mathrm{St}]$。

**(INI)** $\mathrm{Gr}^{\mathrm{ar}}(0,g_0)$。

取 $c:=g_0$，$d:=g_0$。$\mu(g_0,0)=S(S0\cdot g_0)=Sg_0$ $(e_{18})$，所以 $g_0<\mu(g_0,0)$，商取 $0$，得 $\mathrm{Bt}(g_0,g_0,0,g_0)$。前两个合取项都是它；第三个合取项由 $\neg\,u<0$ 空成立。∎

**(EXT)** $\mathrm{Gr}^{\mathrm{ar}}(u,v)\to\mathrm{St}(u,v,v')\to\mathrm{Gr}^{\mathrm{ar}}(Su,v')$。

取 $\mathrm{Gr}^{\mathrm{ar}}(u,v)$ 的码 $(c,d)$。对 $(c,d)$、$k:=u$、$w:=v'$ 用 (SE)，得 $(c',d')$。先证：

$(\dagger)$ 若 $i\le u$ 且 $\mathrm{Bt}(c',d',i,x)$，则 $\mathrm{Bt}(c,d,i,x)$。由 (D1) 取 $x_0$ 使 $\mathrm{Bt}(c,d,i,x_0)$，由 (SE) 得 $\mathrm{Bt}(c',d',i,x_0)$，由 (D2) 得 $x=x_0$。

检查 $(c',d')$ 是 $\mathrm{Gr}^{\mathrm{ar}}(Su,v')$ 的码：
1. $\mathrm{Bt}(c',d',0,g_0)$：由 $\mathrm{Bt}(c,d,0,g_0)$ 与 $0\le u$。
2. $\mathrm{Bt}(c',d',Su,v')$：(SE)。
3. 设 $i<Su$，$\mathrm{Bt}(c',d',i,x)$，$\mathrm{Bt}(c',d',Si,x')$，要证 $\mathrm{St}(i,x,x')$。由 o3，$i\le u$；由 $(\dagger)$，$\mathrm{Bt}(c,d,i,x)$。由 o4 分两种情形：
   - $i<u$：$Si\le u$，由 $(\dagger)$，$\mathrm{Bt}(c,d,Si,x')$。旧码的第三个合取项给出 $\mathrm{St}(i,x,x')$。
   - $i=u$：$\mathrm{Bt}(c,d,u,x)$ 与 $\mathrm{Bt}(c,d,u,v)$ 给出 $x=v$（D2）；$\mathrm{Bt}(c',d',Su,x')$ 与 2 给出 $x'=v'$。所以 $\mathrm{St}(i,x,x')$ 就是假设 $\mathrm{St}(u,v,v')$（(E2)）。∎

### 3.13 配对单射

**(Pair)** $\pi(a,b)=\pi(a',b')\to a=a'\wedge b=b'$。

对 $a+b$、$a'+b'$ 用三分。
- $a+b<a'+b'$：$S(a+b)+e=a'+b'$。由 $(e_{16})$，$\pi(a',b')=(S(a+b)+e)\cdot(S(a+b)+e)+a'=\pi(a,b)+S\rho$，其中 $\rho$ 是 $(e_{16})$ 右边的那个项。由 $\pi(a,b)+0=\pi(a,b)+S\rho$ 与 a5 得 $0=S\rho$，与 (PA1) 矛盾。
- $a'+b'<a+b$：对称。
- $a+b=a'+b'$：由 a5，$a=a'$；再由 a5，$b=b'$。∎

## 4. PA 的推导相对化进 $\mathcal T$（复核的 (I1)）

**定理 R。** 设 $d$ 是 PA 的推导，$V$ 是在 $d$ 的某一行里自由出现的变元的（有限）集合。令 $N_V:\equiv\bigwedge_{x\in V}\mathrm{Nat}(x)$（$V=\varnothing$ 时取 $\bot\to\bot$）。则对 $d$ 的每一行 $\psi$，
$$\mathcal T\vdash N_V\to\psi^{\mathrm{Nat}}.$$
推论：若 $\mathrm{PA}\vdash\sigma$，$\sigma$ 的自由变元是 $x_1,\dots,x_n$，则 $\mathcal T\vdash\forall x_1\cdots\forall x_n\,\big(\mathrm{Nat}(x_1)\to\cdots\to\mathrm{Nat}(x_n)\to\sigma^{\mathrm{Nat}}\big)$；$\sigma$ 是句子时 $\mathcal T\vdash\sigma^{\mathrm{Nat}}$。〔推导〕

归纳时必须带前提 $N_V$：不带前提的 $\psi^{\mathrm{Nat}}$ 一般不可证。例如 $n+0=n$ 对非自然数 $n$，$\mathcal T$ 不作断言（原文 §1.3 末段）。

### 4.1 预备

**R1（项封闭）。** 若项 $t$ 的变元都在 $V$ 中，则 $\mathcal T\vdash N_V\to\mathrm{Nat}(t)$。对 $t$ 归纳：变元取合取项；$0$ 用 (T2a) 第一条；$St$ 用 (T2a) 第二条；$t+u$、$t\cdot u$ 用 (T2a) 第三条。

**R2（代换）。** 若 $t$ 对 $A$ 中的 $x$ 可代入，则 $t$ 对 $A^{\mathrm{Nat}}$ 中的 $x$ 也可代入，且 $(A[t/x])^{\mathrm{Nat}}$ 与 $A^{\mathrm{Nat}}[t/x]$ 逐字相同；$A$ 与 $A^{\mathrm{Nat}}$ 的自由变元相同。对 $A$ 归纳。相对化只在每个量词 $\forall y$、$\exists y$ 后面加上 $\mathrm{Nat}(y)$，$y$ 是同一个约束变元，所以没有新的捕获，也没有新的自由变元。

**R3（闭包）。** 若 $\mathcal T\vdash\mathrm{Nat}(x_1)\to\cdots\to\mathrm{Nat}(x_n)\to B$，则 $\mathcal T\vdash\forall x_1(\mathrm{Nat}(x_1)\to\cdots\forall x_n(\mathrm{Nat}(x_n)\to B)\cdots)$。对 $n$ 归纳：以 $\mathrm{Nat}(x_1),\dots,\mathrm{Nat}(x_{n-1})$ 为假设，得 $\mathrm{Nat}(x_n)\to B$；$x_n$ 不在假设中自由出现，用 (Gen)，再用 (DT) 逐个消去假设。

### 4.2 逐行归纳

记 $\Gamma=\{N_V\}$，要证 $\Gamma\vdash\psi^{\mathrm{Nat}}$（与 $\mathcal T\vdash N_V\to\psi^{\mathrm{Nat}}$ 等价，由 (DT)）。

| $\psi$ | 在 $\mathcal T$ 中怎样得到 $\psi^{\mathrm{Nat}}$ |
| --- | --- |
| (A1)–(A10) | 相对化与 $\bot,\to,\wedge,\vee$ 交换，$\neg A$ 就是 $A\to\bot$，所以 $\psi^{\mathrm{Nat}}$ 是同一模式的实例 |
| (Q1) $\forall x\,A\to A[t/x]$ | $\psi^{\mathrm{Nat}}$ 是 $\forall x\,(\mathrm{Nat}(x)\to A^{\mathrm{Nat}})\to A^{\mathrm{Nat}}[t/x]$（R2）。(Q1) 给出 $\forall x\,(\mathrm{Nat}(x)\to A^{\mathrm{Nat}})\to(\mathrm{Nat}(t)\to A^{\mathrm{Nat}}[t/x])$。**若 $x$ 在 $A$ 中自由出现**，$t$ 的变元在 $A[t/x]$ 中自由出现，所以都在 $V$ 中，$\Gamma\vdash\mathrm{Nat}(t)$ 由 R1。**若 $x$ 不在 $A$ 中自由出现**，$t$ 的变元未必在 $V$ 中；这时 $A[t/x]$ 与 $A[0/x]$ 都是 $A$，把 $t$ 换成 $0$，用 $\mathrm{Nat}(0)$ |
| (Q2) $A[t/x]\to\exists x\,A$ | $\psi^{\mathrm{Nat}}$ 是 $A^{\mathrm{Nat}}[t/x]\to\exists x\,(\mathrm{Nat}(x)\wedge A^{\mathrm{Nat}})$。(Q2) 给出 $\mathrm{Nat}(t)\wedge A^{\mathrm{Nat}}[t/x]\to\exists x\,(\mathrm{Nat}(x)\wedge A^{\mathrm{Nat}})$。$\mathrm{Nat}(t)$ 的两种情形同上 |
| (E1) | 原子公式，相对化后不变 |
| (E2) $s=t\to(A[s/x]\to A[t/x])$ | 由 R2，$\psi^{\mathrm{Nat}}$ 是 (E2) 对公式 $A^{\mathrm{Nat}}$ 的实例，不需要 $\mathrm{Nat}(s)$、$\mathrm{Nat}(t)$ |
| (PA1)(PA2) 的闭包 | $\forall n\,(\mathrm{Nat}(n)\to\neg\,0=Sn)$ 就是 (T2b) 第一条；$\forall^{\mathrm n}n\,\forall^{\mathrm n}m\,(Sn=Sm\to n=m)$ 由 (T2b) 第二条、(cur) 与 R3 |
| (PA3)–(PA6) 的闭包 | (T2c) 的四条，用 (cur) 与 R3 |
| (PA7) 的闭包 | $\forall^{\mathrm n}\bar p\,\big(\varphi^{\mathrm{Nat}}(0)\wedge\forall n\,(\mathrm{Nat}(n)\to(\varphi^{\mathrm{Nat}}(n)\to\varphi^{\mathrm{Nat}}(Sn)))\to\forall n\,(\mathrm{Nat}(n)\to\varphi^{\mathrm{Nat}}(n))\big)$，其中 $\varphi(0)^{\mathrm{Nat}}$、$\varphi(Sn)^{\mathrm{Nat}}$ 按 R2 改写。括号内**逐字就是 (T7) 对公式 $\varphi^{\mathrm{Nat}}(n,\bar p)$ 的实例**（$\forall^{\mathrm n}n$ 展开）。由 (T7) 的闭包用 (Spec)，再用 R3 |
| 由 $A$、$A\to B$ 经 (MP) 得 $B$ | $(A\to B)^{\mathrm{Nat}}$ 就是 $A^{\mathrm{Nat}}\to B^{\mathrm{Nat}}$，用 (MP)。$V$ 对整个 $d$ 固定，所以即使 $A$ 里有 $B$ 没有的自由变元也没有问题 |
| 由 $B\to A$ 经 (G∀) 得 $B\to\forall x\,A$ | 见下 |
| 由 $A\to B$ 经 (G∃) 得 $\exists x\,A\to B$ | 见下 |

**(G∀)。** $x$ 不在 $B$ 中自由出现。令 $V':=V\setminus\{x\}$。归纳假设是 $\mathcal T\vdash N_V\to(B^{\mathrm{Nat}}\to A^{\mathrm{Nat}})$。
- 若 $x\in V$，$N_V$ 与 $N_{V'}\wedge\mathrm{Nat}(x)$ 可互推，所以 $\mathcal T\vdash N_{V'}\wedge B^{\mathrm{Nat}}\to(\mathrm{Nat}(x)\to A^{\mathrm{Nat}})$。
- 若 $x\notin V$，则 $V'=V$，由 (A1) 同样得到这一条。

$x$ 不在 $N_{V'}\wedge B^{\mathrm{Nat}}$ 中自由出现（R2），用 (G∀) 得 $N_{V'}\wedge B^{\mathrm{Nat}}\to\forall x\,(\mathrm{Nat}(x)\to A^{\mathrm{Nat}})$。由 $N_V\to N_{V'}$ 与 (cur)，得 $N_V\to(B\to\forall x\,A)^{\mathrm{Nat}}$。**前提 $\mathrm{Nat}(x)$ 正好在这一步被吸收进相对化的量词。**

**(G∃)。** $x$ 不在 $B$ 中自由出现。归纳假设是 $\mathcal T\vdash N_V\to(A^{\mathrm{Nat}}\to B^{\mathrm{Nat}})$。同上分 $x\in V$ 与否，得 $\mathcal T\vdash\mathrm{Nat}(x)\wedge A^{\mathrm{Nat}}\to(N_{V'}\to B^{\mathrm{Nat}})$。$x$ 不在 $N_{V'}\to B^{\mathrm{Nat}}$ 中自由出现，用 (G∃) 得 $\exists x\,(\mathrm{Nat}(x)\wedge A^{\mathrm{Nat}})\to(N_{V'}\to B^{\mathrm{Nat}})$，再用 (exch) 与 $N_V\to N_{V'}$。

### 4.3 收尾与用法

设末行是 $\sigma$，自由变元 $x_1,\dots,x_n$。由 (Gen)，$\mathcal T\vdash\forall V\,(N_V\to\sigma^{\mathrm{Nat}})$。把 $V\setminus\{x_1,\dots,x_n\}$ 中的变元都代成 $0$（(Spec)），$\sigma^{\mathrm{Nat}}$ 不变，$N_V$ 变成 $\mathrm{Nat}(x_i)$ 与若干个 $\mathrm{Nat}(0)$ 的合取，后者由 (T2a) 去掉。再用 (cur) 与 (Gen)。∎

用到的 $\mathcal T$ 公理只有 (T2a)(T2b)(T2c) 和 (T7) 对相对化算术公式的实例。(T2a) 起两个作用：函数符号在 $\mathrm{Nat}$ 上封闭（R1）；相对化的论域非空（$\mathrm{Nat}(0)$）。变换 $d\mapsto d^{\mathrm{Nat}}$ 对 $d$ 原始递归。

**用法。** 第 3 节的每条引理在 PA 中证明了，所以它的相对化在 $\mathcal T$ 中可证。例如 (Pair) 给出 $\mathcal T\vdash\mathrm{Nat}(a)\to\mathrm{Nat}(b)\to\mathrm{Nat}(a')\to\mathrm{Nat}(b')\to(\pi(a,b)=\pi(a',b')\to a=a'\wedge b=b')$。特别地：

**推论 R′。** 若 $\mathrm{PA}\vdash\Phi_{\mathrm{ar}}$，则 $\mathcal T\vdash\Phi_{\mathrm{ar}}^{\mathrm{Nat}}$。

### 4.4 程序核对〔自检〕

两个程序各走一遍本节的证明。推导的变换各写各的，公式的相对化共用一个函数：
1. `check/hilbert.py` 照原文 §1.2 写了希尔伯特演算的检查器，只接受 (A1)–(A10)、(Q1)(Q2)、(E1)(E2)、(MP)(G∀)(G∃) 和公理的全称闭包。它先用第 2 节的规则把自然演绎推导展开成希尔伯特推导，再按第 4.2 节的表**逐行**变换，$V$ 对整个推导固定，最后按第 4.3 节收尾。对第 3 节的 14 条引理运行：推导有 81 到 2951 行，$V$ 最多 33 个变元，表里的 24 种行（17 种逻辑公理与规则，加上七条算术公理）都出现过。结果的末行逐字等于 $\sigma^{\mathrm{Nat}}$，只用到 (T2a)(T2b)(T2c)(T7)。
2. `check/t_side.py` 对自然演绎推导做同一件事，对全部 71 条引理运行，包括 (SE)(INI)(EXT)(Pair)。

这只核对了变换在这些推导上的结果。对一切推导成立，靠的是第 4.2 节的归纳证明。

## 5. 定理 A：$\mathcal T\vdash\Phi\leftrightarrow\Phi_{\mathrm{ar}}^{\mathrm{Nat}}$（复核的 (I3)(I4)）

本节在 $\mathcal T$ 中工作，全部〔推导〕。约定：
- $L_{\mathrm{ar}}$ 公式一律指它的相对化，省略上标 $\mathrm{Nat}$；
- 字母 $u,v,v',w,w',z,k,y,c,d,a,e,i,b,f,r,l,m$ 都带 $\mathrm{Nat}$ 前提，它们的量词是 $\forall^{\mathrm n},\exists^{\mathrm n}$；
- 第 3 节的引理按第 4.3 节的用法引用；由 (T2a)，用 $0,S,+,\cdot$ 写成的项都满足 $\mathrm{Nat}$。

原文 §9.1 的图像公式是
$$\mathrm{Gr}(k,y):\equiv\forall X\,\big(\mathrm{Set}_1(X)\to\pi(0,g_0)\in X\to\mathrm{Step}(X)\to\pi(k,y)\in X\big),\qquad\mathrm{Set}_1(X):\equiv\mathrm{Lv}_0(X,S0).$$

### 5.1 统一引理

设 $g_0$ 是 $L_{\mathrm{ar}}$ 的闭项，$\mathrm{St}(u,w,w')$ 是 $L_{\mathrm{ar}}$ 公式，参数 $\bar p$ 带 $\mathrm{Nat}$ 前提。令
$$\mathrm{Step}'(X):\equiv\forall u\,\forall v\,\forall v'\,\big(\pi(u,v)\in X\to\mathrm{St}(u,v,v')\to\pi(Su,v')\in X\big),$$
$$\mathrm{Gr}'(k,y):\equiv\forall X\,\big(\mathrm{Set}_1(X)\to\pi(0,g_0)\in X\to\mathrm{Step}'(X)\to\pi(k,y)\in X\big).$$

**引理 G。** $\mathcal T\vdash\mathrm{Gr}'(k,y)\leftrightarrow\mathrm{Gr}^{\mathrm{ar}}[g_0,\mathrm{St}](k,y)$（$k,y,\bar p$ 带 $\mathrm{Nat}$ 前提）。

**($\to$)** 对 (T5$_0$) 取 $k:=0$（(T2a) 给出 $\mathrm{Nat}(0)$）与公式
$$\varphi(x):\equiv\exists u\,\exists v\,\big(x=\pi(u,v)\wedge\mathrm{Gr}^{\mathrm{ar}}(u,v)\big),$$
参数是 $\bar p$，$X$ 不在 $\varphi$ 中出现。得到 $X_{\mathrm{ar}}$，满足 $\mathrm{Lv}_0(X_{\mathrm{ar}},S0)$，即 $\mathrm{Set}_1(X_{\mathrm{ar}})$，以及
$$(\ast)\quad\forall x\,\big(x\in X_{\mathrm{ar}}\leftrightarrow\mathrm{Nat}(x)\wedge\varphi(x)\big)\qquad(\mathrm{Lv}_0(x,0)\text{ 就是 }\mathrm{Nat}(x)).$$
由 (Pair) 与 (E2)，对带 $\mathrm{Nat}$ 前提的 $u,v$：
$$(\ast\ast)\quad\pi(u,v)\in X_{\mathrm{ar}}\leftrightarrow\mathrm{Gr}^{\mathrm{ar}}(u,v).$$
（$\to$：$\pi(u,v)=\pi(u_1,v_1)$ 给出 $u=u_1$，$v=v_1$。$\leftarrow$：$\mathrm{Nat}(\pi(u,v))$ 由 (T2a)，见证取 $u,v$ 本身。）
- $\pi(0,g_0)\in X_{\mathrm{ar}}$：(INI) 与 $(\ast\ast)$。
- $\mathrm{Step}'(X_{\mathrm{ar}})$：设 $\pi(u,v)\in X_{\mathrm{ar}}$，$\mathrm{St}(u,v,v')$。由 $(\ast\ast)$，$\mathrm{Gr}^{\mathrm{ar}}(u,v)$；由 (EXT)，$\mathrm{Gr}^{\mathrm{ar}}(Su,v')$；再由 $(\ast\ast)$，$\pi(Su,v')\in X_{\mathrm{ar}}$。

把 $\mathrm{Gr}'(k,y)$ 用于 $X_{\mathrm{ar}}$，得 $\pi(k,y)\in X_{\mathrm{ar}}$，由 $(\ast\ast)$ 得 $\mathrm{Gr}^{\mathrm{ar}}(k,y)$。

**($\leftarrow$)** 取 $\mathrm{Gr}^{\mathrm{ar}}(k,y)$ 的码 $c,d$：
(i) $\mathrm{Bt}(c,d,0,g_0)$；(ii) $\mathrm{Bt}(c,d,k,y)$；(iii) $\forall u\,\big(u<k\to\forall w\,\forall w'\,(\mathrm{Bt}(c,d,u,w)\to\mathrm{Bt}(c,d,Su,w')\to\mathrm{St}(u,w,w'))\big)$。
任取 $X$，设 $\pi(0,g_0)\in X$ 与 $\mathrm{Step}'(X)$（$\mathrm{Set}_1(X)$ 用不到）。对 $u$ 用 (T7)，归纳公式是
$$\psi(u):\equiv u\le k\to\forall w\,\big(\mathrm{Bt}(c,d,u,w)\to\pi(u,w)\in X\big).$$
$\psi$ 含集合参数 $X$ 与符号 $\in$，不是算术公式；(T7) 对 $\mathcal T$ 的一切公式成立，这里要用到这一点。
- $\psi(0)$：由 (i) 与 (D2)，$w=g_0$，所以 $\pi(0,w)\in X$（(E2)）。
- $\psi(u)\to\psi(Su)$：设 $Su\le k$，即 $u<k$，于是 $u\le k$。设 $\mathrm{Bt}(c,d,Su,w')$。由 (D1)（$1\le\mu(d,u)$）取 $w$ 使 $\mathrm{Bt}(c,d,u,w)$。由 $\psi(u)$，$\pi(u,w)\in X$。由 (iii)，$\mathrm{St}(u,w,w')$。由 $\mathrm{Step}'(X)$，$\pi(Su,w')\in X$。

取 $u:=k$，由 $k\le k$ 与 (ii) 得 $\pi(k,y)\in X$。所以 $\mathrm{Gr}'(k,y)$。∎

### 5.2 五个实例：$\mathrm{Step}(X)\leftrightarrow\mathrm{Step}'(X)$

$\mathrm{Step}(X)$ 是原文 §9.1 表里的公式，$\mathrm{Step}'(X)$ 用第 1.3 节表里的 $\mathrm{St}$。对任意对象 $X$：

**pw。** $\mathrm{Step}(X)$ 是 $\forall u\,\forall v\,(\pi(u,v)\in X\to\pi(Su,v\cdot a)\in X)$，$\mathrm{St}$ 是 $v'=v\cdot a$。
- ($\to$) 由 $\pi(Su,v\cdot a)\in X$ 与 $v'=v\cdot a$，用 (E2)。
- ($\leftarrow$) 取 $v':=v\cdot a$，$\mathrm{Nat}(v\cdot a)$ 由 (T2a)，$\mathrm{St}$ 是 $v\cdot a=v\cdot a$。

由引理 G，**(EQ$_{\mathrm{pw}}$)** $\mathrm{Gr}_{\mathrm{pw}}(a,k,y)\leftrightarrow\mathrm{Gr}^{\mathrm{ar}}_{\mathrm{pw}}(a,k,y)$，对一切带 $\mathrm{Nat}$ 前提的 $a,k,y$。

**fact。** 同 pw，把 $v\cdot a$ 换成 $v\cdot Su$。

**isq。** 记 $C:\equiv Sv\cdot Sv\le Su$。$\mathrm{Step}(X)$ 是 $\forall u\,\forall v\,\big(\pi(u,v)\in X\to(C\to\pi(Su,Sv)\in X)\wedge(\neg C\to\pi(Su,v)\in X)\big)$，$\mathrm{St}$ 是 $(C\to v'=Sv)\wedge(\neg C\to v'=v)$。
- ($\to$) 用 (EM) 对 $C$ 分情形。$C$：$v'=Sv$ 且 $\pi(Su,Sv)\in X$。$\neg C$：$v'=v$ 且 $\pi(Su,v)\in X$。都用 (E2)。
- ($\leftarrow$) 设 $\pi(u,v)\in X$。若 $C$，取 $v':=Sv$：$\mathrm{St}$ 的第一支是 $Sv=Sv$，第二支的前件 $\neg C$ 不成立。若 $\neg C$，取 $v':=v$，对称。

**$A$（参数 $e$）。** $\mathrm{Step}(X)$ 是 $\forall u\,\forall v\,\forall z\,(\pi(u,v)\in X\to\mathrm{Gr}_{\mathrm{pw}}(e,Su,z)\to\pi(Su,Su\cdot v+z)\in X)$，$\mathrm{St}$ 是 $\exists z\,(\mathrm{Gr}^{\mathrm{ar}}_{\mathrm{pw}}(e,Su,z)\wedge v'=Su\cdot v+z)$。
- ($\to$) 取 $\mathrm{St}$ 的 $z$，由 (EQ$_{\mathrm{pw}}$)（$a:=e$，$k:=Su$，$y:=z$）得 $\mathrm{Gr}_{\mathrm{pw}}(e,Su,z)$，用 $\mathrm{Step}(X)$ 与 (E2)。
- ($\leftarrow$) 给定 $z$ 与 $\mathrm{Gr}_{\mathrm{pw}}(e,Su,z)$，由 (EQ$_{\mathrm{pw}}$) 换成 $\mathrm{Gr}^{\mathrm{ar}}_{\mathrm{pw}}$，取 $v':=Su\cdot v+z$。

**bl。** 记 $C:\equiv z\le Su$。$\mathrm{Step}(X)$ 是 $\forall u\,\forall v\,\forall z\,\big(\pi(u,v)\in X\to\mathrm{Gr}_{\mathrm{pw}}(2,v,z)\to(C\to\pi(Su,Sv)\in X)\wedge(\neg C\to\pi(Su,v)\in X)\big)$，$\mathrm{St}$ 是 $\exists z\,\big(\mathrm{Gr}^{\mathrm{ar}}_{\mathrm{pw}}(2,v,z)\wedge(C\to v'=Sv)\wedge(\neg C\to v'=v)\big)$。先用 (EQ$_{\mathrm{pw}}$)（$a:=2$，$k:=v$，$y:=z$）换内层图像，其余与 isq 相同。

所以五个实例都有 $\mathrm{Gr}(k,y)\leftrightarrow\mathrm{Gr}'(k,y)\leftrightarrow\mathrm{Gr}^{\mathrm{ar}}(k,y)$，记作 **(EQ)**。

### 5.3 定理 A 的证明

设 $\mathrm{Nat}(m)$。$R(m)$（原文 §9.1）与 $R_{\mathrm{ar}}(m)$ 都以 $\exists i\,\exists b\,\exists f\,\exists r\,\exists l$ 开头，后面七个合取项里只有前四个不同。对带 $\mathrm{Nat}$ 前提的 $i,b,f,r,l$，由 (T2a) 得 $\mathrm{Nat}(\hat e)$、$\mathrm{Nat}(\hat e+\hat e)$，由 (EQ)：
- $\mathrm{Gr}_{\mathrm{isq}}(m,i)\leftrightarrow\mathrm{Gr}^{\mathrm{ar}}_{\mathrm{isq}}(m,i)$，$\mathrm{Gr}_{\mathrm{bl}}(m,b)\leftrightarrow\mathrm{Gr}^{\mathrm{ar}}_{\mathrm{bl}}(m,b)$；
- $\mathrm{Gr}_{\mathrm{fact}}(\hat e+\hat e,f)\leftrightarrow\mathrm{Gr}^{\mathrm{ar}}_{\mathrm{fact}}(\hat e+\hat e,f)$，$\mathrm{Gr}_{A}(\hat e,\hat e+\hat e,r)\leftrightarrow\mathrm{Gr}^{\mathrm{ar}}_{A}(\hat e,\hat e+\hat e,r)$（参数 $e:=\hat e$）。

第五至七项 $1\le l$、$\mathrm{CM}(m,l)$、$f\cdot l\le r$ 逐字相同（第 1.4 节）。所以两个合取式等价，由 (∃E)(∃I) 逐层加上 $\exists^{\mathrm n}$，得 $R(m)\leftrightarrow R_{\mathrm{ar}}(m)$。再由 (Gen)，
$$\mathcal T\vdash\forall^{\mathrm n}m\,(1\le m\to R(m))\leftrightarrow\forall^{\mathrm n}m\,(1\le m\to R_{\mathrm{ar}}(m)),$$
左边是 $\Phi$，右边是 $\Phi_{\mathrm{ar}}^{\mathrm{Nat}}$。∎

复核的 (I4)（一般的等价替换）在这里只需要上面这几层具体的量词，不需要一般形式。

### 5.4 用到的公理

| 公理 | 用在哪里 |
| --- | --- |
| (T2a)(T2b)(T2c) | 定理 R；项的 $\mathrm{Nat}$ 前提 |
| (T7) | 定理 R 中的算术归纳；引理 G ($\leftarrow$) 中的 $\psi$（含集合参数 $X$，不含对集合的量词） |
| (T5$_0$)，$k:=0$ | 引理 G ($\to$)，$\varphi$ 是没有集合参数的算术公式 |
| (E1)(E2) 与经典逻辑 | 处处；isq、bl 对条件 $C$ 用 (EM) |
| (T0)(T1)(T3)(T4)(T5$_1$)(T6)、选择公理 | 不用 |

所以定理 A 只用到自然数与自然数集两层：算术概括，加上带集合参数的归纳。非直谓概括在这里不需要。它对 $\mathcal T+\mathrm{AC}$ 自然也成立。

### 5.5 程序核对〔自检〕

`check/t_side.py` 把 5.1–5.3 的证明写成 $\mathcal T$ 中的推导，每一步由 `check/fol.py` 检查。结果是一条没有剩余假设的定理，结论逐字等于 $\Phi\leftrightarrow\Phi_{\mathrm{ar}}^{\mathrm{Nat}}$，其中 $\Phi$ 按原文 §9.1 的表写成语法树。推导有 20591 个结点（共享的部分只算一次）。`check/audit_T.py` 从推导里取出用到的公理实例：
- 只有 (T2a)(T2b)(T2c)(T5$_0$)(T7)；
- (T5$_0$) 用了 5 次，每个图像一次，$k$ 都是 $0$，公式都只有 $\mathrm{Nat}$ 上的量词，不含 $\in$；
- (T7) 用了 21 次，其中 5 次带一个集合参数，没有一次含对集合的量词。

这与 5.4 的表一致。

**$\Phi$ 有没有抄错**〔精确〕。`check/compare_phi.py` 把这棵语法树按原文第 4 节翻译，与复核方在 `rh-sentence-zero-axiom-interpretation-check/50_repr.mini` 里手写的 `PhiStar` 比较。复核方把 $\pi(u,v)$ 写成 `natD (pr (toNat u) (toNat v))`，所以两边的数项先用 DF5、DF6 化成正规形，公式结构不作整理。结果相同，都是 1174 个结点；把 $1\le m$ 改成 $2\le m$ 的对照不同。

## 6. 最小翻译：从 PA 的推导直接到 L0

本节不用 $\mathcal T$，也不用原文第 2 节的任何定义（`N`、`M`、`Ty`、`D`、`SD`、`eqv`、`toNat`、`natD`）。变元直接解释成 `Nat` 的元素。

### 6.1 翻译 $\varphi\mapsto\varphi^\dagger$

**项。** 对 $L_{\mathrm{ar}}$ 的项 $t$，$\langle t\rangle$ 是上下文 `x̄ : Nat` 中类型为 `Nat` 的 Lean 项：$\langle x\rangle=x$，$\langle0\rangle=$ `0`，$\langle St\rangle=$ `Nat.succ ⟨t⟩`，$+$、$\cdot$ 换成 `Nat` 上的 `+`、`*`。

**公式。** $\varphi^\dagger$ 是上下文 `x̄ : Nat` 中类型为 `Prop` 的 Lean 项：

| $\varphi$ | $\varphi^\dagger$ |
| --- | --- |
| $s=t$ | `⟨s⟩ = ⟨t⟩`（`Nat` 上的 `Eq`） |
| $\bot$ | `False` |
| $A\wedge B$、$A\to B$ | `A† ∧ B†`、`A† → B†` |
| $A\vee B$ | `¬(¬A† ∧ ¬B†)` |
| $\forall x\,A$ | `∀ x : Nat, A†` |
| $\exists x\,A$ | `¬ ∀ x : Nat, ¬A†` |

与原文第 4 节的 $\varphi^*$ 相比只有两处不同：量词直接跑遍 `Nat`，没有 `SD x →`；等词就是 Lean 的 `Eq`，不是 `eqv`。所以下面的证明里没有引理 B（替换）和引理 D（项保持 `SD`）。

### 6.2 两条引理

**引理 A†（稳定）。** 对每个 $L_{\mathrm{ar}}$ 公式 $\varphi$，有闭项 $\mathrm{Stab}_\varphi$ : `∀ x̄ : Nat, ¬¬φ† → φ†`。〔推导〕

对 $\varphi$ 归纳。
- $s=t$：`stab_of_em (natEM ⟨s⟩ ⟨t⟩)`（原文 L1）。
- $\bot$、$A\wedge B$、$A\to B$：原文 §5.1 的 `stab_false`、`stab_and`、`stab_imp`。
- $A\vee B$、$\exists x\,A$：译式是否定，`stab_not`。
- $\forall x\,A$：
```lean
-- 未编译
theorem stab_allN {F : Nat → Prop} (h : ∀ a, Stab (F a)) : Stab (∀ a, F a) :=
  fun nn a => h a (fun nf => nn (fun f => nf (f a)))
```

**引理 C†（代换）。** 若 $t$ 对 $\varphi$ 中的 $x$ 可代入，则 $(\varphi[t/x])^\dagger$ 与 $\varphi^\dagger[\langle t\rangle/x]$ 在 α 等价意义下是同一个项。对 $\varphi$ 归纳，与原文引理 C 相同。〔推导〕

### 6.3 定理 S†

**定理 S†。** 设 $d$ 是 PA 的推导，$V$ 是在 $d$ 的某一行里自由出现的变元之集。则 $d$ 的每一行 $\psi$ 都有类型为 `∀ v̄ : Nat, ψ†` 的 L0 闭项。若末行是句子 $\sigma$，把 $V$ 的变元都取成 `0`，得到闭项 `soundPA d : σ†`。〔推导〕

证明：沿 $d$ 归纳，在上下文 `v̄ : Nat` 中写项。

| 行 | 项 | 说明 |
| --- | --- | --- |
| (A1) | `fun a _ => a` | |
| (A2) | `fun f g a => f a (g a)` | |
| (A3)(A4)(A5) | `And.left`、`And.right`、`And.intro` | |
| (A6)(A7) | `fun a h => h.1 a`、`fun b h => h.2 b` | 译式是 `¬(¬A† ∧ ¬B†)` |
| (A8) | `fun f g h => StabC (fun nc => h ⟨fun a => nc (f a), fun b => nc (g b)⟩)` | 用引理 A† |
| (A9) | `False.elim` | |
| (A10) | `StabA` | 用引理 A† |
| (Q1) | `fun f => f ⟨t⟩` | 类型由引理 C† 对上 |
| (Q2) | `fun a f => f ⟨t⟩ a` | 同上 |
| (E1) | `rfl` | |
| (E2) | `fun e a => Eq.subst (motive := fun x => A†) e a` | 动机是任意 `Nat → Prop`；类型由引理 C† 对上 |
| (PA1) 的闭包 | `fun n e => succ_ne_zero n e.symm` | `e : 0 = succ n` |
| (PA2) 的闭包 | `fun n m e => succ_inj e` | |
| (PA3)–(PA6) 的闭包 | `fun n => rfl`、`fun n m => rfl` 等 | 定义等式 DF10 |
| (PA7) 的闭包 | `fun p̄ h => Nat.rec (motive := fun n => φ†) h.1 h.2` | 动机 `Nat → Prop`；`φ†` 可以含任意量词 |
| (MP) | 应用 | |
| (G∀) | 由 `p : ∀ v̄, B† → A†` 得 `fun v̄ b x' => p v̄[x ↦ x'] b` | $x$ 不在 $B$ 中，`b` 的类型不变 |
| (G∃) | 由 `p : ∀ v̄, A† → B†` 得 `fun v̄ h => StabB (fun nb => h (fun x' a => nb (p v̄[x ↦ x'] a)))` | 用引理 A† |

三点细节：
1. (Q1)(Q2) 中若 $x$ 不在 $A$ 中自由出现，$t$ 的变元未必在 $V$ 中；这时 $A[t/x]$ 就是 $A$，把 `⟨t⟩` 换成 `0`。
2. (G∀)(G∃) 中若 $x\notin V$，前提与结论里 $x$ 都不自由出现，直接沿用前提的项。
3. (PA7) 的类型是 `φ†(0) ∧ (∀ n, φ†(n) → φ†(succ n)) → ∀ n, φ†(n)`，正是 `Nat.rec` 到 `Prop` 的类型。

用到引理 A† 的只有 (A8)(A10)(G∃)。项里只有 `Nat`、`Eq`、`And`、`False` 和 `∀`、`→`，加上 L1 用到的 `Or`、`True`。没有公理。∎

`Nat` 作为论域非空，所以不需要 (T2a)；`Nat` 上的运算本来就取值在 `Nat` 中，所以也不需要“函数符号封闭”这一步。

### 6.4 程序核对〔自检〕

- **逐行的模板。** `check/rows_L0.py` 把表里的 24 行写成对任意命题 `A B C`、任意谓词 `F : Nat → Prop` 的单条定理（需要时带稳定性假设），`check/minikernel.py` 全部接受。
- **整条推导。** `check/sound_L0.py` 实现了变换 $d\mapsto$ `soundPA d`（对自然演绎的规则，译法与上表相同），对第 3 节的 71 条推导运行，得到 71 个闭项，类型检查全部通过。最大的是 (EXT)：4255 步推导变成 20422 个结点的项。五个图像的 (INI)(EXT) 实例也都通过。
- **检查器的理论。** 只有 $\Pi$（`Prop` 非直谓）、λ、应用、β、δ、`Nat` 与 `Bool` 的 ι；没有公理，没有证明无关性、η、K。常量只有 `Nat`、`Bool`、`Eq`、`And`、`Or`、`Exists`、`False`、`True` 的构造子与递归子。这些规则都在 Lean 4 的类型论里〔只凭记忆〕。

## 7. 与原文译式的关系：搬运引理

原文第 4 节的译式 $\ast$ 跑遍 `D`，本文的 $\dagger$ 跑遍 `Nat`。对算术句，两者在 L0 中等价。这一节把图里左右两列连起来；定理 B 与 B⁺ 的证明都不依赖它。

**引理 T。** 对每个 $L_{\mathrm{ar}}$ 公式 $\varphi$，自由变元 $x_1,\dots,x_n$，有类型如下的 L0 闭项：
$$\texttt{∀ n₁ … nₖ : Nat,}\quad(\varphi^{\mathrm{Nat}})^*[\texttt{natD}\,\bar n/\bar x]\ \leftrightarrow\ \varphi^\dagger[\bar n/\bar x].$$
〔推导〕

证明：先看项。由 DF5、DF6，$[\![t]\!][\texttt{natD}\,\bar n/\bar x]\equiv\texttt{natD}\,(\langle t\rangle[\bar n/\bar x])$，对 $t$ 归纳。再对 $\varphi$ 归纳。
- $s=t$：左边是 `eqv (natD a) (natD b)`，由 `eqv_nat_iff rfl rfl` 等价于 `a = b`（原文 L8，`toNat (natD a) ≡ a`）。
- $\bot,\wedge,\to$：逐项等价。$\vee$ 是它们与 `¬` 的组合。
- $\forall x\,A$、$\exists x\,A$：用下面两条。假设 `h` 是归纳假设，`A` 是 $(A^{\mathrm{Nat}})^*$ 作为 $x$ 的函数，`B` 是 $A^\dagger$ 作为 $x$ 的函数。

```lean
-- 未编译
theorem tr_all {A : D → Prop} {B : Nat → Prop} (h : ∀ n, A (natD n) ↔ B n) :
    (∀ x, SD x → Lv0 x zeroD → A x) ↔ (∀ n, B n) :=
  ⟨fun f n => (h n).1 (f (natD n) trivial ⟨rfl, rfl⟩),
   fun g x _ hx => Eq.subst (motive := A) (nat_norm x hx.2).symm ((h (toNat x)).2 (g (toNat x)))⟩
theorem tr_ex {A : D → Prop} {B : Nat → Prop} (h : ∀ n, A (natD n) ↔ B n) :
    (¬ ∀ x, SD x → ¬ (Lv0 x zeroD ∧ A x)) ↔ (¬ ∀ n, ¬ B n) :=
  ⟨fun p q => p (fun x _ hx => q (toNat x) ((h (toNat x)).1
      (Eq.subst (motive := A) (nat_norm x hx.1.2) hx.2))),
   fun p q => p (fun n b => q (natD n) trivial ⟨⟨rfl, rfl⟩, (h n).2 b⟩)⟩
```

`nat_norm x _ : x = natD (toNat x)` 是论域 `D` 上的 Lean 等式（原文 L8），所以可以对任意动机 `A` 改写，不需要引理 B。∎

〔自检〕`check/rows_L0.py` 对任意的 `(D, SD, lv, natD, toNat, eqv)` 检查了 `tr_all`、`tr_ex` 和 $\wedge,\to,\neg$ 的三条组合子，只假设四条性质：`SD (natD n)`；`lv (natD n)`；`lv x → natD (toNat x) = x`；`eqv (natD n) (natD m) ↔ n = m`。这四条就是原文的 DF5、`⟨rfl, rfl⟩`、`nat_norm`、`eqv_nat_iff`。

**推论。** L0 中 $(\Phi_{\mathrm{ar}}^{\mathrm{Nat}})^*\leftrightarrow\Phi_{\mathrm{ar}}^\dagger$。所以由 $\mathcal T\vdash\Phi_{\mathrm{ar}}^{\mathrm{Nat}}$ 也能得到 $\Phi_{\mathrm{ar}}^\dagger$ 的闭项。

## 8. 正方向可表示性：对 `60_arith.mini` 的审读与一份可读的证明

要证的是一条与推导无关的蕴含：由 $\Phi_{\mathrm{ar}}$ 的译式得到 `∀ m, Rψ m = true`。复核方已经把它写成证明项（`rh-sentence-zero-axiom-interpretation-check/60_arith.mini`，129 行，33 条声明，末条是 `final_ar : PhiArStar → ∀ m, Rpsi m = true`）。我读了这个文件和它引用的 `00_prelude`、`10_model`、`40_nat`、`50_repr`、`kernel.py`，没有运行它们。8.1 是审读结论，8.2–8.4 是人能读的证明，8.5 是我自己写的独立版本。

### 8.1 审读结论

**没有找到错误，33 条声明逐条按手工核对都成立。**〔推导〕下面是逐条记录。“N、O、S、B”是原文 §9.3 的编号。

| 声明 | 内容 | 用到 | 核对要点 |
| --- | --- | --- | --- |
| `le_succ`、`le_mulr`、`le_addl` | $a\le b$ 时 $Sa\le Sb$、$aM\le bM$、$n+a\le n+b$ | N3、N12、N5 | 差 $d$ 分别取 $d$、$dM$、$d$ |
| `div_lt` | $qM+r=q'M+r'$，$r<M$，$q<q'$ 矛盾 | O6、O2、N10、O1 | `le (q*M + succ r) (q*M + M)` 当 `le (succ (q*M+r)) _` 用，靠 DF10 |
| `div_uniq` | 余数唯一 | O7、N6 | 第三支把 $(q,r)$、$(q',r')$ 对调，等式用 `symm h`，两个上界也对调 |
| `div_ex` | $c=q\cdot Sm+r$，$r<Sm$ | O4、O1、N9、N10 | 对 $c$ 归纳。初值与进位支都要 `x + 0 ≡ x`（DF10） |
| `mu`、`BtN` | $\mu(d,i)$ 与 $\beta(c,d,i)=w$ | | 与第 1.2 节的 $\mu$、$\mathrm{Bt}$ 一致 |
| `BtN_fun`、`BtN_ex` | $\beta$ 的值唯一、存在 | `div_uniq`、`div_ex` | `mu d i ≡ succ (succ i * d)`，所以 `m := succ i * d` |
| `muD`、`BtStar` | $\mathrm{Bt}$ 的译式 | | `toNat (muD d i) ≡ mu (toNat d) (toNat i)`（DF5、DF6） |
| `Bt_fwd` | 译式推出 `¬¬ BtN` | `le_repr`、S1、`eqv_nat_iff` | 只要求 `IsNat c`，因为 $c$ 在等式右端 |
| `Bt_bwd` | `BtN` 推出译式 | 同上 | 见证 `natD q` |
| `GrAr` | 图像公式的译式 | | 与第 1.3 节逐项对照，见下 |
| `template_ar` | 图像译式推出 `toNat y = G (toNat k)` | `natEM`、`stab_of_em`、`BtN_fun`、`BtN_ex`、O1–O3 | 见 8.3 |
| `oneD`、`StPwA`、`pw_ar` | 常数 1，幂 | `template_ar`、`toNat_cong` | `oneD := succD zeroD`，初值 `natD (pw a 0) ≡ oneD` |
| `StFactA`、`fact_ar` | 阶乘 | 同上 | |
| `StAA`、`rhsA_ar` | 有限和 | 同上，`pw_ar` | 内层图像的参数 $k=Su$ 是自然数，`refl` |
| `StIsqA`、`isq_ar` | 平方根取整 | B1、`le_repr`、`cnd_true`、`cnd_false`、`false_ne_true` | 条件由 `le_repr` 换成布尔值 |
| `StBlA`、`bl_ar` | 位长 | 同上，`pw_ar` | 先得 `toNat z = pw 2 w`，再改写条件 |
| `PsiAr`、`RArStar`、`PhiArStar` | $R_{\mathrm{ar}}$、$\Phi_{\mathrm{ar}}$ 的译式 | | 见下 |
| `PsiAr_core` | 七个合取项推出 `core m = true` | 五个实例、`cm_repr`、S1、S3、S6、O2、O10、B1 | 见 8.4 |
| `R_ar_fwd` | 打开五层 $\neg\forall\neg$ | `boolEM`、`stab_of_em` | `IsNat l`、`IsNat r` 由 `Lv0 · zeroD` 的第二分量 |
| `final_ar` | 末步 | `le_repr` | `m = 0` 用 `refl`；`leb 1 (succ m) ≡ true` |

**几点说明，都不是错误。**
1. **去双重否定的位置。** `Bt_fwd` 只给出 `¬¬ BtN`。它用了两处：`template_ar` 归纳的初值，和最后一步。两处的目标都是 `Nat` 上的等式，由 `natEM` 可判定。中间的归纳步用 `BtN_ex`，它给出不带双重否定的存在。
2. **`IsNat` 前提。** `template_ar` 要 `IsNat k`，因为 $k$ 出现在 $Su\le k$ 的右端；不要求 `IsNat y`。`PsiAr_core` 只要 `l`、`r` 是自然数。`i`、`b`、`f` 的 `Lv0` 前提被丢掉，这是对的：结论只谈 `toNat i` 等。
3. **数字 2 的写法。** `StBlA` 写 `succD oneD`，`50_repr` 写 `natD 2`。两者定义相等。若要混用两个文件的 `pw_ar` 与 `pw_repr`，这里会触发一次定义等式检查，不会失败。
4. **只有正方向。** 文件不证明 `∀ m, Rpsi m = true` 推出 $\Phi_{\mathrm{ar}}$ 的译式。那个方向要在 L0 里构造码，需要 (SE) 的 L0 版本。
5. **它只是末步。** 由 $\mathcal T\vdash\Phi_{\mathrm{ar}}^{\mathrm{Nat}}$ 得到 `PhiArStar` 的闭项，靠的是原文定理 S，不在这个文件里。

**没有读的部分。** 证明项里省略的隐式参数（`{_}`）由复核方的前端程序补全。我没有读那个程序，所以核对的是文本：按普通项语言读，每一步的类型都对得上。“文本展开后的项通过 `kernel.py`”这一条是复核方的结果，我没有重做；代替它的是 8.5 的独立版本。

**`PhiArStar` 是不是写对了**〔精确〕。它是手写的定义。`check/compare_mini.py` 读出它用到的 16 个定义，展开到 `SD`、`Lv0`、`eqv`、`zeroD`、`succD`、`addD`、`mulD`，再与从第 1.3 节的 $\Phi_{\mathrm{ar}}^{\mathrm{Nat}}$ 的语法树按原文第 4 节机械翻译的结果比较：两边都是 1991 个结点，除约束变元换名外完全相同。把 $1\le m$ 改成 $2\le m$ 的对照则不同。

### 8.2 证明的骨架

设 `h : PhiArStar`。目标是对每个 `m : Nat` 有 `Rψ m = true`。

```
 h : Φ_ar 的译式
     │ 代入 natD (m+1)，前提 1 ≤ m+1 由 le_repr
     ▼
 ¬∀i¬ ¬∀b¬ ¬∀f¬ ¬∀r¬ ¬∀l¬ (七个合取项)
     │ 目标 core (m+1) = true 可判定，所以可以打开五层
     ▼
 五个图像译式 ──(8.3 模板)──► i = isq m, b = bl m, f = fact (2e), r = rhsA e (2e)
 三个算术条件 ──(le_repr, cm_repr)──► 1 ≤ l, l 是公倍数, f·l ≤ r 的布尔值都是 true
     │ l ≤ f·l ≤ r，所以 l 在有界搜索的范围内
     ▼
 core (m+1) = true
```

### 8.3 模板：图像译式推出函数值

**命题。** 设 `G : Nat → Nat`，`G (u+1) = H u (G u)`；步骤关系的译式满足：由 `St u w w'` 得 `w' = H u w`。若 `k` 是自然数，$\mathrm{Gr}^{\mathrm{ar}}[G(0),\mathrm{St}](k,y)$ 的译式成立，则 `y = G k`。（`y`、`k` 指它们的 `toNat`。）

证明〔推导〕。
1. `y = G k` 可判定（`natEM`），所以可以反设 `y ≠ G k`，去推 `False`。目标是 `False` 时，$\neg\forall c\,\neg$ 与 $\neg\forall d\,\neg$ 可以依次打开，得到码 $(c,d)$ 和三条：(i) $\mathrm{Bt}(c,d,0,G(0))$；(ii) $\mathrm{Bt}(c,d,k,y)$；(iii) $u<k$ 时，$\mathrm{Bt}(c,d,u,w)$ 与 $\mathrm{Bt}(c,d,u+1,w')$ 推出 $\mathrm{St}(u,w,w')$。都是译式。
2. 主张：对一切 `u ≤ k` 和一切 `w`，若 `BtN c d u w`，则 `w = G u`。对 `u` 归纳。
   - `u = 0`。由 (i) 与 `Bt_fwd`，`¬¬ BtN c d 0 (G 0)`。目标 `w = G 0` 可判定，所以可以用真的 `BtN c d 0 (G 0)`，由余数唯一（`BtN_fun`）得 `w = G 0`。
   - `u + 1 ≤ k`，`BtN c d (u+1) w'`。由带余除法存在（`BtN_ex`），取 `w` 使 `BtN c d u w`。`u ≤ k`（O1–O3），归纳假设给出 `w = G u`。用 `Bt_bwd` 把两个 `BtN` 变回译式，代入 (iii)，得 `St u w w'`，所以 `w' = H u w = H u (G u) = G (u+1)`。
3. 取 `u := k`。由 (ii) 与 `Bt_fwd`，`¬¬ BtN c d k y`，再由主张得 `¬¬ (y = G k)`，与反设矛盾。∎

这里从不构造码：码是假设给的，只需要“每个 $(c,d,u)$ 恰有一个余数”。所以不需要中国剩余定理。

**五个实例。** 要核对的只有“`St u w w'` 推出 `w' = H u w`”和两条 `rfl`：初值 `G 0`，后继方程 `G (u+1) ≡ H u (G u)`。
- **pw（参数 $a$）**：`St` 是 `w' = w * a`，就是结论。**fact**：`w' = w * (u+1)`，就是结论。
- **$A$（参数 $e$）**：`St` 是 $\neg\forall z\,\neg(\mathrm{Gr}_{\mathrm{pw}}(e,u+1,z)\wedge w'=(u+1)w+z)$。结论可判定，打开它；由 pw 实例 `z = pw e (u+1)`，所以 `w' = (u+1) * w + pw e (u+1)`。
- **isq**：`H u w := cnd (leb ((w+1)*(w+1)) (u+1)) (w+1) w`。对布尔值分两支（B1）。为 `true` 时由 `le_repr` 得条件的译式，取 `St` 的第一支，再用 `cnd_true`。为 `false` 时，条件的译式会由 `le_repr` 推出 `false = true`，所以取第二支，再用 `cnd_false`。
- **bl**：先像 $A$ 那样打开 $z$，由 pw 实例 `z = pw 2 w`，条件 `z ≤ u+1` 的布尔值就是 `leb (pw 2 w) (u+1)`。其余同 isq。

### 8.4 末步

**七个合取项推出 `core m = true`**（文件里的 `PsiAr_core`）〔推导〕。给定 `i b f r l` 与七个合取项的译式。
1. isq、bl 实例：`i = isq m`，`b = bl m`。令 `e := m + isq m * (bl m * bl m)`，由 `congrArg` 得 $\hat e$ 的值是 `e`。
2. fact 实例：`f = fact (e + e)`。$A$ 实例（参数 $\hat e$）：`r = rhsA e (e + e)`。都先对 $\hat e$ 成立，再用 1 改写。
3. `le_repr`：`leb 1 l = true`，`leb (f * l) r = true`，后者由 2 改写。`cm_repr`：`cmb m l = true`。
4. 搜索范围：`1 ≤ fact (e + e)`（S6），所以 `l ≤ fact (e+e) * l`（O10）；由 3 与 S1，`fact (e+e) * l ≤ rhsA e (e+e)`；用 O2。
5. 由 S3 的反方向（取见证 `l`）与 B1，`anyUpTo (…) (rhsA e (e+e)) = true`，它按定义就是 `core m = true`。

**打开五层存在**（`R_ar_fwd`）。目标 `core m = true` 可判定（`boolEM`），反设它不成立，对五层 $\neg\forall\neg$ 依次给出函数，最里层用上一段得到矛盾。

**末步**（`final_ar`）。`m = 0`：`Rψ 0 ≡ true`。`m + 1`：前提 $1\le m+1$ 的译式由 `le_repr` 从 `leb 1 (m+1) ≡ true` 得到，`Rψ (m+1) ≡ core (m+1)`。∎

### 8.5 独立版本：全部在 `Nat` 上

`check/l0_check.py` 是我在看到 `60_arith.mini` 之前写的（当时只读过复核 §5.7 的文字说明），针对 $\Phi_{\mathrm{ar}}^\dagger$，用自写的 `check/minikernel.py` 检查。它正是第 9.2 节最小版本的 L0 一侧。与 `60_arith.mini` 的差别：
- 没有模型 `D`，量词直接在 `Nat` 上；
- 余数写成结构递归的函数 `md`，不写成存在命题。于是 $\beta(c,d,i)$ 是一个具体的 `Nat`，归纳假设是一条等式，不带“对一切 `w`”。

关键几条的 Lean 草图如下，其余引理是第 8.1 表里的 N、O、S、B 各条，完整的项在程序里。

```lean
-- 未编译。Le a b := ∃ d, a + d = b；LeD 等是第 6 节的 † 译式
def LeD (x y : Nat) : Prop := ¬ ∀ d, ¬ (x + d = y)
def mu (d i : Nat) : Nat := Nat.succ (Nat.succ i * d)
def BtD (c d i w : Nat) : Prop := LeD (Nat.succ w) (mu d i) ∧ ¬ ∀ q, ¬ (q * mu d i + w = c)
def Steps (St : Nat → Nat → Nat → Prop) (c d k : Nat) : Prop :=
  ∀ u, LeD (Nat.succ u) k → ∀ w w', BtD c d u w → BtD c d (Nat.succ u) w' → St u w w'
def GrArD (g0 : Nat) (St : Nat → Nat → Nat → Prop) (k y : Nat) : Prop :=
  ¬ ∀ c, ¬ ¬ ∀ d, ¬ (BtD c d 0 g0 ∧ BtD c d k y ∧ Steps St c d k)

def md (m : Nat) : Nat → Nat                                  -- c 除以 m 的余数
  | 0 => 0
  | Nat.succ c => cnd (eqb (Nat.succ (md m c)) m) 0 (Nat.succ (md m c))
theorem md_lt {m : Nat} (hm : Le 1 m) : ∀ c, Le (Nat.succ (md m c)) m          -- 对 c 归纳，S2、N3
theorem md_dm (m : Nat) : ∀ c, ∃ q, q * m + md m c = c                         -- 对 c 归纳，S2、N9、N10
theorem rem_unique {q q' m w w' c : Nat} (h : q * m + w = c) (h' : q' * m + w' = c)
    (hw : Le (Nat.succ w) m) (hw' : Le (Nat.succ w') m) : w = w'               -- O7、O6、N6、N12，同 (D2)
def bt (c d i : Nat) : Nat := md (mu d i) c
theorem bt_fwd {c d i w : Nat} (h : BtD c d i w) : w = bt c d i :=
  stab_of_em (natEM _ _) (fun nb => h.1 (fun e he => h.2 (fun q hq =>
    match md_dm (mu d i) c with
    | ⟨q0, hq0⟩ => nb (rem_unique hq hq0 ⟨e, he⟩ (md_lt (one_le_succ _) c)))))
theorem bt_bwd (c d i : Nat) : BtD c d i (bt c d i) :=
  ⟨fun n => match md_lt (one_le_succ _) c with | ⟨e, he⟩ => n e he,
   fun n => match md_dm (mu d i) c with | ⟨q, hq⟩ => n q hq⟩

theorem code_key (G : Nat → Nat) (St : Nat → Nat → Nat → Prop)
    (hst : ∀ u w', St u (G u) w' → w' = G (Nat.succ u)) {c d k : Nat}
    (h0 : BtD c d 0 (G 0)) (hs : Steps St c d k) : ∀ u, Le u k → bt c d u = G u
  | 0, _ => (bt_fwd h0).symm
  | Nat.succ u, hu =>
    have ih : bt c d u = G u := code_key G St hst h0 hs u (le_of_succ_le hu)
    hst u _ (Eq.subst (motive := fun t => St u t (bt c d (Nat.succ u))) ih
      (hs u (leD_bwd (leb_complete hu)) _ _ (bt_bwd c d u) (bt_bwd c d (Nat.succ u))))
theorem ar_template (G : Nat → Nat) (St : Nat → Nat → Nat → Prop)
    (hst : ∀ u w', St u (G u) w' → w' = G (Nat.succ u)) {k y : Nat}
    (h : GrArD (G 0) St k y) : y = G k :=
  stab_of_em (natEM _ _) (fun nb => h (fun c hc => hc (fun d p =>
    nb ((bt_fwd p.2.1).trans (code_key G St hst p.1 p.2.2 k (le_refl k))))))
```

**程序核对**〔自检〕。
- 106 条声明全部通过，末条是 `final_ar : PhiArD → ∀ m, Rpsi m = true`。依赖图显示 106 条都被末条用到，没有多余的（`check/mutate.py`）。
- `PhiArD` 是手写的定义，所以另行核对：`check/sound_L0.py` 从第 1.3 节的语法树按第 6.1 节机械翻译出 $\Phi_{\mathrm{ar}}^\dagger$，类型检查器确认它与 `PhiArD` 定义相等。把 $1\le m$ 改成 $2\le m$ 的对照则不相等。
- `Rψ` 及它用到的函数照原文 §9.1 写成递归子。`check/eval_defs.py` 在检查器里对小参数化简，356 个值都与另写的 Python 函数相同，`Rψ 0`、`Rψ 1` 都化简成 `true`〔精确〕。
- 五条故意写错的声明全部被拒绝。把每条定理的陈述随机改动一处（`0` 换 `1`、`true` 与 `false` 互换、去掉一个 `succ`），共 92 个，原来的证明项全部被拒绝。

### 8.6 抄成 Lean 时每个 `cases` 与定义等式为什么合法

**分情形。** 8.5 与 `60_arith.mini` 里只有三种分情形：
1. 对 `∃`、`∧`、`∨`、`False` 的假设。目标都是命题（等式、`Le`、`∃`、`∨`、`False`），所以只用到 `Prop` 的消去，合法。`Exists` 不能消去到 `Type`，这里也没有这样做：需要数据的地方（余数）用函数 `md`，不从 `∃` 里取。
2. 对 `Nat` 或 `Bool` 类型的变量，或对 `Bool` 值 `b` 用 `B1 : b = true ∨ b = false`。后者先得到等式再改写，不对复合项 `leb … …` 直接 `cases`。
3. **没有对等式用 `cases`。** 等式只经 `Eq.subst`（动机写明）、`congrArg`、`Eq.symm`、`Eq.trans` 使用。所以“等式一端必须是局部变量”这一限制在这里不会遇到。

**定义等式。** 用到的全部列在下面，对变量都成立：

| 等式 | 理由 | 用在 |
| --- | --- | --- |
| `x + 0 ≡ x`，`x + succ y ≡ succ (x + y)` | DF10：加法对第二个参数递归 | 带余除法、O4 |
| `x * succ y ≡ x * y + x` | DF10 | N10、S6 |
| `mu d i ≡ succ (succ i * d)` | δ | `1 ≤ mu d i` |
| `md m 0 ≡ 0`，`md m (succ c) ≡ cnd (eqb (succ (md m c)) m) 0 (succ (md m c))` | 结构递归的 ι | `md_lt`、`md_dm` |
| `G (succ u) ≡ H u (G u)`，五个函数；`pw a 0 ≡ 1`，`fact 0 ≡ 1`，`rhsA e 0 ≡ 1`，`isq 0 ≡ 0`，`bl 0 ≡ 0` | 结构递归的 ι | 五个实例 |
| `leb 0 y ≡ true`，`leb (succ x) (succ y) ≡ leb x y`，所以 `leb 1 (succ m) ≡ true` | ι | S1、末步 |
| `Rψ 0 ≡ true`，`Rψ (succ m) ≡ core (succ m)`，`core m` 展开成 `anyUpTo …` | ι、δ、`let` 的 ζ | 末步 |
| `toNat (natD n) ≡ n`，`toNat (addD a b) ≡ toNat a + toNat b` 等 | DF5、DF6 | 只在 `60_arith.mini` |

**容易抄错的地方。**
- `1 + d` 不定义等于 `succ d`，`0 + b` 不定义等于 `b`，`0 * n` 不定义等于 `0`。`Le 1 (succ m)` 要用引理 `1 + m = succ m`（N3、N2），不能用 `rfl`。
- `Le` 是自己的定义 `∃ d, a + d = b`，不是核心库的 `Nat.le`。不要写成 `≤`，免得引到核心库的引理。
- `cnd (leb …) x y` 在条件是复合项时不会化简，要先用 B1 分情形，再用 `cnd_true`、`cnd_false` 改写。
- `md` 要用结构递归写。若写成良基递归，后继方程不再是定义等式，而且可能带上 `propext`〔只凭记忆〕。

## 9. 定理 B 与最小版本

### 9.1 三条路

**定理 B 的证明（最短的一条）**〔推导〕。设 $d$ 是 $\mathrm{PA}\vdash\Phi_{\mathrm{ar}}$ 的推导（原文 §1.2 的演算）。
1. 定理 S† 给出闭项 `soundPA d : Φ_ar†`。
2. 第 8 节给出与 $d$ 无关的闭项 `final_ar : Φ_ar† → ∀ m, Rψ m = true`。
3. `final_ar (soundPA d)` 就是所求闭项。∎

**定理 B⁺ 的证明**〔推导，依赖原文定理 S〕。设 $d$ 是 $\mathcal T\vdash\Phi_{\mathrm{ar}}^{\mathrm{Nat}}$ 的推导。原文定理 S 给出 `PhiArStar` 的闭项；它就是 $(\Phi_{\mathrm{ar}}^{\mathrm{Nat}})^*$（第 8.1 节末）。再用 `60_arith.mini` 的 `final_ar`。也可以先用引理 T 换成 $\Phi_{\mathrm{ar}}^\dagger$，再用 8.5 的 `final_ar`。∎

| 路线 | 前提 | 经过 | 用不用 (SE) |
| --- | --- | --- | --- |
| 最小 | $\mathrm{PA}\vdash\Phi_{\mathrm{ar}}$ | 定理 S†，第 8 节 | 不用 |
| 直接用 M2 | $\mathcal T\vdash\Phi_{\mathrm{ar}}^{\mathrm{Nat}}$（由推论 R′，$\mathrm{PA}\vdash\Phi_{\mathrm{ar}}$ 也够） | 原文定理 S，第 8 节 | 不用 |
| 经过 $\Phi$ | 同上 | 定理 A，原文 M2 | 用，在 $\mathcal T$ 里 |

所以 (SE) 只在要把 $\Phi$ 与 $\Phi_{\mathrm{ar}}$ 互换时才需要，也就是只服务于定理 A。对“由算术句得到 L0 闭项”，两条短路线都绕开了它。

### 9.2 最小版本的精确陈述

**定理 B₀。** 存在原始递归的变换 `soundPA`，把每个末行是句子 $\sigma$ 的 PA 推导 $d$ 变成类型为 $\sigma^\dagger$ 的 L0 闭项。存在一个固定的 L0 闭项 `final_ar : Φ_ar† → ∀ m, Rψ m = true`。因此，若 $d$ 是 $\Phi_{\mathrm{ar}}$ 的推导，`final_ar (soundPA d)` 的类型是 `∀ m, Rψ m = true`。〔推导；自检见第 6.4、8.5 节〕

**可以完全绕开集合层。** 只用 M2 的逻辑部分和算术部分就够。

**用到原文的哪些引理**（“↓”表示用的是去掉 `SD`、把 `D` 换成 `Nat` 后的简化形式；依赖关系由 `check/mutate.py` 的依赖图核对，声明名与原文编号的对应是手工对的）：

| 原文位置 | 用到的部分 |
| --- | --- |
| §1.2 演算 | (A1)–(A10)、(Q1)(Q2)、(E1)(E2)、(MP)(G∀)(G∃)，只对 $L_{\mathrm{ar}}$ 公式 |
| §2.2 定义等式 | 只有 DF10 |
| §3 L1 | `succ_ne_zero`、`succ_inj`、`false_ne_true`、`natEM`、`boolEM`、`stab_of_em`；不用 `idxEM` |
| §5.1 组合子 | `stab_false`、`stab_and`、`stab_imp`、`stab_not`，`stab_all`↓ |
| §5.3 引理 A、§5.5 引理 C | 都是↓；引理 A 的原子情形只剩 `natEM` |
| §6 定理 S | 逐行表↓；(E1) 变成 `rfl`，(E2) 变成 `Eq.subst` |
| §7.3 (T2b)(T2c)、§7.8 (T7) | ↓：`succ_ne_zero`、`succ_inj`、`rfl`、`Nat.rec` |
| §8 末步 | ↓ |
| §9.1 Lean 定义 | 除 `pr` 外全部 |
| §9.3 表 | N1–N12，O1–O7，O10，B1（分情形、`cnd`、`band` 与 `bor` 的反方向），S1、S2 两个方向，S3、S4、S5 的反方向，S6 |
| §9.4、§9.7 | `le_repr`↓ 两个方向，`dvd_repr`↓ 与 `cm_repr`↓ 的正方向，存在消去引理↓，`R_fwd` 的第 1–8 步↓ |

**没有用到：**
- 第 2 节的全部定义与 DF1–DF9：两座塔 `N`、`M`，`Ty`、`D`，`SE`、`seN`、`seM`，`SD`、`eqv`、`mem`、`toNat`、`natD`、`iotaD`；
- L2–L9：搬运、自环搬运、每层的 `E`、`eqv`、属于、层谓词、自然数在 `D` 中的刻画、项的同余；
- 引理 B（替换）与引理 D（项）；
- (T0)(T1)(T2a)(T3)(T4)(T5)(T6)：层、标签 $\iota$、**概括、外延**都不出现；
- P1、O8、O9，B1 中 `band`、`bor` 的正方向与 `1 ≤ j → isZero j = false`；
- `X0`、`template`、`push`、`push_cond`、§9.6 的五个实例、`cm_repr` 的反方向、`R_bwd`。

**构造上的差别**〔推导〕。最小版本的项只对 `Nat`、`Bool` 用 `Nat.rec.{0}`、`Nat.rec.{1}`（动机的值是命题，或 `Nat`、`Bool`、`Prop` 这样的 `Type` 元素）。原文的塔要 `Nat.rec.{2}`（动机 `fun _ => Type`）、`Σ`、沿指标等式的搬运，以及 L3 对自环搬运的处理。这些在最小版本里都没有，所以原文 §10 第 4 条担心的“内核能否接受自环搬运”在这里不出现。

**大小。** 每一行套一个固定模板，可变部分是 `Stab` 的实例，大小与公式成线性。所以 `soundPA d` 的大小是 $O(\lvert d\rvert^2)$，变换是多项式时间的〔推导，同原文 §10 第 2 条〕。

### 9.3 与经典事实的关系

照实说：**定理 B 没有新的保守性内容。** 它由三件事合成：
1. 哥德尔—根岑否定翻译：$\mathrm{PA}\vdash\sigma$ 时 $\mathrm{HA}\vdash\sigma^{\mathrm N}$。
2. L0 的 `Nat` 满足 HA：直觉主义逻辑是 λ 项，归纳是 `Nat.rec` 到 `Prop`，(PA3)–(PA6) 是定义等式。
3. 可表示性的正方向：由 $\Phi_{\mathrm{ar}}^\dagger$ 得到 `∀ m, Rψ m = true`。

前两步合起来就是定理 S†。比经典事实多出来的只有第 3 步。

它与“PA 对 HA 的 $\Pi^0_2$ 保守性”的关系要说准确：
- **不需要那条定理的全部。** 从否定翻译到 $\Pi^0_2$ 保守性，还要去掉 $\forall x\,\neg\neg\exists y\,P$ 里的双重否定，通常靠 Friedman 的 A-翻译或马尔可夫规则〔只凭记忆〕。这里的结论 `∀ m, Rψ m = true` 每个实例都可判定，见证由函数 `isq`、`bl`、`fact`、`rhsA` 直接算出，所以只用否定翻译这一半，双重否定由 `boolEM` 去掉。
- **不能把它当黑箱套用。** $\Phi_{\mathrm{ar}}$ 按字面不是 $\Pi^0_2$ 句：$\mathrm{Gr}^{\mathrm{ar}}$ 里有 $\forall u<k$ 后面跟无界的 $\forall w\,\forall w'$，$A$ 与 bl 的步骤里还有无界的 $\exists z$。要先在 PA 中把它化成 $\Pi^0_2$ 形式，再翻译，反而多一步。

**可表示性还可以挪进 PA**〔推导，概要〕。给 PA 加上原始递归函数符号和它们的定义方程，归纳对新语言的公式开放，记作 $\mathrm{PA}^+$。定理 S† 照样成立：每个函数符号解释成同名的 Lean 结构递归函数，定义方程由 `rfl`。原子公式在否定翻译下不变。真值用数 $0,1$ 表示，与 `Bool` 版本的对应另要几条容易的归纳。所以只要 $\mathrm{PA}^+\vdash\forall m\,(\mathrm R\psi(m)=1)$，就能得到 L0 闭项，不需要第 8 节。而 $\mathrm{PA}^+\vdash\Phi_{\mathrm{ar}}\to\forall m\,(\mathrm R\psi(m)=1)$ 就是 8.3、8.4 的论证在经典逻辑里做一遍，不用处理双重否定，也不用 (SE)。(SE) 只在反方向，或者要证明 $\mathrm{PA}^+$ 对 PA 保守时才用到。

### 9.4 最小版本不能代替 M2

最小版本的前提是 $\Phi_{\mathrm{ar}}$ 在 **PA** 中可证。M2（以及定理 B⁺）的前提是在带两座类型塔的 $\mathcal T$ 中可证。用到集合、函数空间或积分的分析证明，自然落在后者。它能不能改写成 PA 中的证明是另一个问题，这里没有任何主张〔未核〕。所以对条件元定理的主线，要用的是定理 B⁺：由 $\mathcal T+\mathrm{AC}\vdash\Phi_{\mathrm{ar}}^{\mathrm{Nat}}$ 经 M1（选择消去，见复核 §5.7 末；本文不证明它）得 $\mathcal T\vdash\Phi_{\mathrm{ar}}^{\mathrm{Nat}}$，再由定理 B⁺ 得闭项。这条路不经过 (SE)。

## 10. 有限核对

### 10.1 整数计算〔精确〕

程序 `check/check_interface.py`，输出 `check/check_interface.out`。只用 Python 标准库，单进程，十几秒 CPU 时间。所有构造照第 3 节的证明写，见证取证明里的式子。它只核对“写出的构造确实给出所说的数”，不代替证明。程序是我自己重写的，没有复用复核目录里的程序。

| 对象 | 范围 | 结果 |
| --- | --- | --- |
| (Bez)：按最小数原理的下降写成循环，每步用证明里的 $(x_1,u_1)$ 或 $(x_2,u_2)$ | $P,m\le40$，1600 对 | 每步 $x\cdot P=u\cdot m+g$ 成立，$g$ 严格下降，最后等于最大公因子 |
| (Cop) | $n\le6$，$D$ 取 $n!$ 的 1、2、3、5、7 倍，280 对 | 全部互素。去掉整除条件时不成立：$\mu(1,0)=2$ 与 $\mu(1,2)=4$ 有公因子 2 |
| (CRT)，$t=x\cdot(r+e)$ | $P,m\le15$ 且互素，23614 例 | 余数都等于 $r$，$(e_{13})$–$(e_{15})$ 的合并式也成立 |
| (SE)，照证明取 $D=D_0\cdot S(c+w)$ 并逐个编码 | $c<30$，$d<5$，$k\le2$，$w<5$，2250 例；另有 $k=4,5,6$ 的三例 | 旧值不变，新值是 $w$ |
| 五个图像的码：从 $(g_0,g_0)$ 出发反复延长到 $k=5$ | pw（$a=2,3$）、fact、$A$（$e=2,3$）、isq、bl | 每一步都满足三个合取项；把终值加 1 就不满足 |
| 正方向的语义内容：是码则终值等于 $G(k)$ | 全部 $c<1200$，$d<13$，$k\le4$，七个图像，546000 组 | 找到的码在 $k=1,2,3$ 时有 2346、192、21 个，终值都对。$k=4$ 时这个范围里没有码 |
| 递归 `md` | $1\le m<40$，$c<200$ | 等于余数 |
| `isq`、`bl`、`rhsA` 的递归 | $k\le3000$；$e\le5$，$N\le25$ | 等于平方根取整、二进制位数、$\sum_j e^jN!/j!$ |
| $R(1)$ 的见证 | $i=b=1$，$\hat e=2$，$f=24$，$r=168$，$l=1$ | $f\cdot l\le r$ 成立；不等式对 $m\le40$ 都成立 |

第五行为了减小数字，每编一个数就把 $C$ 换成模 $P$ 的最小代表，这不是证明里的写法；第四行没有这样做。

### 10.2 推导与项的检查〔自检〕

| 程序 | 检查的对象 | 结果 |
| --- | --- | --- |
| `check/pa_lemmas.py` | 第 3 节：71 条 PA 推导 | 全部接受，只用 (PA1)–(PA7) |
| `check/hilbert.py` | 第 2 节与第 4.2 节：14 条推导展开成希尔伯特推导，再逐行相对化 | 全部接受，24 种行都出现；5 种错误用法都被拒绝 |
| `check/t_side.py`、`check/audit_T.py` | 第 4、5 节：71 条的相对化，以及定理 A 的整条推导 | 全部接受，公理实例如第 5.5 节 |
| `check/rows_L0.py` | 第 6.3 节的表 24 行，第 7 节的 5 条组合子 | 全部接受 |
| `check/sound_L0.py` | 第 6 节：71 条推导的 `soundPA`；$\Phi_{\mathrm{ar}}^\dagger$ 与 `PhiArD` | 全部接受；定义相等 |
| `check/l0_check.py`、`check/mutate.py` | 第 8.5 节：106 条声明 | 全部接受；92 个改错的陈述全部被拒绝 |
| `check/compare_mini.py` | `60_arith.mini` 的 `PhiArStar` 与机械翻译 | 除换名外相同 |
| `check/compare_phi.py` | `50_repr.mini` 的 `PhiStar` 与第 5.5 节的 $\Phi$ | 除换名与 DF5、DF6 外相同 |
| `check/eval_defs.py` | `l0_check.py` 里的函数定义在小参数上的值 | 与 Python 函数相同 |

**凭什么信这些检查器。** `fol.py` 与 `hilbert.py` 里能造出定理对象的只有列出的规则与公理函数，其余代码写错只会使检查失败。`minikernel.py` 的可信部分是 `infer`、`conv`、`whnf_core`、`define`。两套检查器是同一个人写的，没有第三方核对；反例试验说明它们会拒绝错的东西，不说明它们没有缺陷。

## 11. 限制与没做成的部分

1. **没有编译任何 Lean 代码**，没有运行 `#print axioms`。文中的 Lean 草图与检查器里的项是分别写的，抄写时可能有语法错误。
2. **依赖原文的部分。** 定理 B⁺ 依赖原文定理 S（全部 $\mathcal T$ 公理的译式）。我读过它，没有重新证明，也没有用程序重做。定理 A 与定理 B 不依赖它。
3. **没有读复核方的前端程序**，也没有重跑 `60_arith.mini`。第 8.1 节的审读针对文本。
4. **演算转换。** 若有人用别的演算给出 PA 或 $\mathcal T$ 的推导，要先换成原文 §1.2 的演算。第 2 节给出了自然演绎的一个方向，`check/hilbert.py` 实现了它；相继式演算没有做。
5. **关于 Lean 内核与核心库的事实只凭记忆**：`Nat.add`、`Nat.mul` 对第二个参数递归（DF10，可以改用自定义函数），结构递归的后继方程是定义等式，良基递归可能带上 `propext`。
6. **文献只凭记忆**：否定翻译、$\Pi^0_2$ 保守性、A-翻译的说法没有查原文。证明不依赖它们。
7. **没有推导就没有闭项。** 现在没有人有 $\Phi_{\mathrm{ar}}$ 在 PA 或 $\mathcal T$ 中的推导。本文不说明 $\Phi_{\mathrm{ar}}$ 为真，不说明它在 PA 中可证，也不产生任何冻结声明。
8. **与书中 $R_\psi$ 的对应**在原文 §9.2，是普通数学证明，本文没有重做，只在小范围核对了三个递归函数。

## 12. 第二读者的核对

另一位读者通读了第 0–11 节，逐步核对了下列各处，没有发现错误：
- (SE) 的四步：有界函数 $\mathrm{val}$、模数 $D$ 的选取、逐个编码的归纳公式 $\varepsilon(j)$ 与两条不变式 $E_1$、$E_2$、收尾；
- (Cop) 与 (EXT) 的两种情形；
- 定理 R 的逐行表，以及 (G∀)(G∃) 两条规则怎样把前提 $\mathrm{Nat}(x)$ 吸收进相对化的量词；
- 引理 G 的两个方向，五个实例里 $\mathrm{Step}$ 与 $\mathrm{Step}'$ 的互推；
- 定理 S† 的逐行表，特别是 (A8)(A10)(G∃) 三处对稳定性的使用；
- 第 8.3 节的模板与第 8.4 节的末步。

这位读者另写了一个程序 `check/second_reader.py`，只照陈述写，没有参照本目录其余程序〔精确〕：
- 模数两两互素：$n\le8$，$D$ 取 $\operatorname{lcm}(1,\dots,n)$ 的 1、2、3、5、7、11 倍，720 对，全部互素；
- β 延长：照证明取 $D=D_0\cdot S(c+w)$ 并逐个编码，随机 4000 例（$c<5000$，$d<30$，$k\le5$，$w<400$），旧值不变，新值是 $w$；
- 五个递归与闭式一致：`isq`、`bl` 到 399，`rhsA` 到 $e\le5$、$N\le15$，阶乘到 19；
- 正方向：$c<700$，$d<11$，$k\le3$，七个图像，共 215600 组，其中 12772 组是码，终值都等于 $G(k)$；
- 反方向：从 $(g_0,g_0)$ 反复延长到 $k=5$，每一步都是码，把终值加 1 就不是；
- $R(m)$ 对 $1\le m\le60$ 成立，$R(1)$ 的见证是 $(i,b,\hat e,f,r)=(1,1,2,24,168)$。

这位读者还把本目录的十三个程序各重跑了一遍，退出码都是 0，输出与文中的数字一致：71 条引理；定理 A 的推导 20591 个结点；(T5$_0$) 用 5 次，(T7) 用 21 次，其中 5 次带集合参数；24 种行；106 条声明；92 个改错的陈述全部被拒绝；正方向 546000 组。

这仍然不是独立的机械验证。三个检查器与本文出自同一位作者，第二读者没有重写检查器；“对一切推导成立”仍靠书面归纳；没有编译 Lean。
