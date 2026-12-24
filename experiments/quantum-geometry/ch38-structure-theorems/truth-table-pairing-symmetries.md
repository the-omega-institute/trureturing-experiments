# Which symmetries of a truth table survive when output negation becomes a separate bit

Chapter 38 of *Geometric Intuition for Quantum Computing* matches the 16 logic gates with two inputs to the 16 pairs (box state, throat bit), where a box state consists of three bits. The match is a bijection of sets, and the book asks whether symmetry can single out one of the $16!$ bijections. This note requires that negating the output of a gate flips the throat bit and changes nothing else. It then determines which permutations of the rows of the truth table can be carried along. A group of row permutations qualifies exactly when each of its elements has a cycle of odd length. A bijection that also preserves XOR exists exactly when some orbit of rows has odd size, and one whose throat bit preserves NAND exists exactly when some row is fixed by the whole group. In general these are three different conditions. For two inputs they agree: 15 of the 30 groups of row permutations qualify, the largest are the four stabilisers of a row, and none of the 15 contains the negation of an input. If the three bits of the box state are labelled by the three nonzero rows and are permuted with them, exactly two bijections preserve XOR and carry all linear changes of the inputs. Exactly one of the two has a throat bit that preserves NAND.

## 1. The question

A gate with $n$ inputs is a function $f$ from the $2^n$ rows of its truth table to $\mathbb F_2=\lbrace0,1\rbrace$. For $n=2$ there are $2^{2^2}=16$ gates, as many as pairs $(b,\tau)$ of a box state $b\in\mathbb F_2^3$ and a bit $\tau$, which the book calls the throat bit. [Section 38.51.2](https://github.com/the-omega-institute/trureturing-books/blob/0a5dcc433a79076bedeed9a59acae2f78b3d1adf/books/quantum-geometry/en/ch38-s51-formula-42-bare-coproduct-code-matter-lock-and-bit42-staircase.md#sec-ch38-51-2) uses the chart

$$
f\longmapsto(b,\tau)=\bigl((f_{00},f_{01},f_{10}),f_{11}\bigr),\qquad f_{uv}=f(u,v), \tag{1}
$$

which is formula (38.51.5) there. The first item of the open problem in [Section 38.51.4](https://github.com/the-omega-institute/trureturing-books/blob/0a5dcc433a79076bedeed9a59acae2f78b3d1adf/books/quantum-geometry/en/ch38-s51-formula-42-bare-coproduct-code-matter-lock-and-bit42-staircase.md#sec-ch38-51-4) asks for equivariant or algebraic axioms that single out one bijection among the $16!$.

Negation of the output, $f\mapsto1+f$, pairs the 16 gates into 8 pairs. So a natural first axiom says that the box state is the pair and the throat bit tells its two members apart: $1+f$ has the same box state as $f$ and the opposite throat bit. The other symmetries of gates permute the rows. Exchanging the two inputs exchanges the rows $01$ and $10$. Negating the first input exchanges $00$ with $10$ and $01$ with $11$. We ask that such a permutation moves only the box state and leaves the throat bit alone.

These demands can contradict each other. Negating the first input turns XOR into XNOR, which is also the output negation of XOR. The first description says that XOR and XNOR have the same throat bit, the second one that their throat bits differ. So no bijection respects both operations.

Four questions arise.

1. Which groups of row permutations are compatible with output negation?
2. What changes if the bijection has to preserve XOR, or if the throat bit has to preserve NAND?
3. How large can such a group be?
4. How many bijections are there for a given group, and do natural conditions leave only one?

Theorem 1 answers the first question, Theorems 2, 4 and 5 the second, Theorem 7 the third, and Theorems 6 and 8 the fourth. Section 4 returns to the book. The note on [field structures compatible with a swap](swap-compatible-field-structures.md) answers a question of the same kind for another table of the chapter. It deals with the exchange of rows and columns of an $8\times8$ table, and none of its statements is used here.

## 2. Definitions

**Tables.** Let $q\ge2$ be an integer, $A=\mathbb Z/q$, and let $X$ be a finite nonempty set, whose elements are called *rows*. A *table* is a function $f:X\to A$, and $A^X$ is the set of all tables. The case of the book is $q=2$ and $X=\mathbb F_2^n$, where tables are gates. For $a\in A$ let $f+a$ be the table with the values $f(x)+a$, and put $c(f)=f+1$. For $q=2$ this is output negation. Constant functions are denoted by their value.

**Row permutations.** $\mathrm{Sym}(X)$ is the group of all permutations of $X$. Let $G\le\mathrm{Sym}(X)$ be a subgroup. It acts on tables by $(gf)(x)=f(g^{-1}x)$. This action commutes with $f\mapsto f+a$ and fixes the constants. A *$G$-set* is a set on which $G$ acts. An isomorphism of $G$-sets is a bijection that commutes with $G$, and $\mathrm{Aut}_G(Y)$ is the group of isomorphisms of $Y$ to itself. The *orbit* of $x$ is $Gx=\lbrace gx:g\in G\rbrace$, and the *stabiliser* $G_x=\lbrace g:gx=x\rbrace$ has $\lvert G\rvert/\lvert Gx\rvert$ elements. We say that $G$ *fixes the row* $x$ if $G=G_x$.

**Pairings.** A *pairing for $G$* consists of a $G$-set $Y$ and a bijection $\Phi:A^X\to Y\times A$ such that $\Phi(f)=(y,t)$ implies

$$
\Phi(gf)=(gy,t)\quad(g\in G),\qquad\Phi(cf)=(y,t+1). \tag{2}
$$

The group $G$ is *admissible* if a pairing for $G$ exists. In the case of the book $y$ is the box state and $t$ the throat bit.

**Cycles and $p$-elements.** The *cycle lengths* of $g$ are those of $g$ as a permutation of $X$, and a fixed row counts as a cycle of length 1. Let $\kappa(g)$ be the number of cycles. For a prime $p$, a *$p$-element* is an element whose order is a power of $p$, including the identity. A *Sylow $p$-subgroup* of a finite group $H$ is a subgroup whose order is the largest power of $p$ that divides $\lvert H\rvert$. Such subgroups exist, they are all conjugate, and every subgroup of $p$-power order lies in one of them. $C_p$ is the cyclic group of order $p$. An action is *faithful* if only the identity fixes all points.

**Affine maps.** For a prime $p$, $\mathrm{AGL}_n(p)$ is the group of all maps $x\mapsto Mx+b$ of $\mathbb F_p^n$ with $M\in\mathrm{GL}_n(p)$. The matrix $M$ is the *linear part*. The maps $x\mapsto x+b$ are the *translations*. For $p=2$ and $X=\mathbb F_2^n$ the translations are the negations of a set of inputs, the permutations of the inputs are linear, and so is the controlled negation $x_1\mapsto x_1+x_2$. A map between $A$-modules is *affine* if it is an $A$-linear map plus a constant. For $q=2$ a bijection between vector spaces over $\mathbb F_2$ is linear exactly if it preserves bitwise XOR.

**Products.** Tables are multiplied and combined by NAND row by row. For bits, $a\mathbin{\mathrm{NAND}}b=1+ab$.

## 3. Results

**Theorem 1 (the pairing as a map of sets).** The following are equivalent.

1. $G$ is admissible.
2. There is a map $t:A^X\to A$ with $t(gf)=t(f)$ and $t(cf)=t(f)+1$ for all $g\in G$ and all tables $f$.
3. If $gf=f+a$ for some $g\in G$, $f\in A^X$ and $a\in A$, then $a=0$.
4. For every $g\in G$ the greatest common divisor of $q$ and all cycle lengths of $g$ is 1.
5. For every prime $p\mid q$ every $p$-element of $G$ fixes a row.

If $q=2$, the map $t$ in (2) can be chosen *monotone*: if $f(x)=1$ implies $f'(x)=1$ for all $x$, then $t(f)=1$ implies $t(f')=1$.

For $q=2$, condition (3) says that no element of $G$ turns a gate into its negation, (4) says that every element of $G$ has a cycle of odd length, and (5) says that every element of $G$ whose order is a power of 2 fixes a row. Subgroups of admissible groups are admissible. If $q$ and $\lvert X\rvert$ have no common prime factor, all subgroups of $\mathrm{Sym}(X)$ are admissible, because the cycle lengths of $g$ add up to $\lvert X\rvert$.

**Theorem 2 (preserving addition).** The following are equivalent.

1. There are an $A$-module $Y$, an affine bijection $e:Y\times A\to A^X$ and arbitrary permutations $\pi_g$ of $Y$ such that $g(e(y,s))=e(\pi_gy,s)$ for all $g\in G$, $y\in Y$, $s\in A$. Nothing is assumed about $c$.
2. There is a pairing for $G$ in which $Y$ is an $A$-module, on which $G$ may act by arbitrary permutations, and $\Phi$ is affine.
3. There is a $G$-invariant $A$-linear map $t:A^X\to A$ with $t(1)=1$.
4. The greatest common divisor of $q$ and the sizes of all $G$-orbits on $X$ is 1.
5. For every prime $p\mid q$ a Sylow $p$-subgroup of $G$ fixes a row.
6. The exact sequence $0\to\lbrace f:\sum_xf(x)=0\rbrace\to A^X\xrightarrow{\Sigma}A\to0$, $\Sigma f=\sum_xf(x)$, has a $G$-equivariant $A$-linear splitting.
7. The exact sequence $0\to A\cdot1\to A^X\to A^X/A\cdot1\to0$ has a $G$-equivariant $A$-linear splitting.

If moreover $X=\mathbb F_p^n$ for a prime $p\mid q$ and $G\le\mathrm{AGL}_n(p)$, these conditions are equivalent to

8. $G$ fixes a row.

If $q$ is a power of a prime $p$, condition (4) says that some orbit has a size prime to $p$. For $q=2$ this is an orbit of odd size. The equivalence of (1) and (2) is one of existence. A given $e$ may satisfy (1) and not come from a pairing. The chart (1) of Section 1 is an example (Section 4).

**Proposition 3 (the obstruction for $q=2$).**

- (a) The number of $G$-orbits $O$ on $\mathbb F_2^X$ with $c(O)=O$ is $\lvert G\rvert^{-1}\sum_g2^{\kappa(g)}$, where $g$ runs over the elements of $G$ all of whose cycles have even length. $G$ is admissible if and only if this number is 0. For the group of all input negations on $X=\mathbb F_2^n$, $n\ge1$, it is $(2^n-1)2^{2^{n-1}-n}$. For $n=2$ the three orbits are $\lbrace u,1+u\rbrace$, $\lbrace v,1+v\rbrace$ and $\lbrace\mathrm{XOR},\mathrm{XNOR}\rbrace$.
- (b) Combining a row permutation with an output negation does not help. Let a pair $(g,a)\in\mathrm{Sym}(X)\times A$, with any $q$, act by $f\mapsto gf+a$. If a map $t:A^X\to A$ satisfies $t(gf+a)=t(f)$ and $t(cf)=t(f)+1$ for all $f$, then $a=0$.

For example, no throat bit that output negation flips stays the same for every gate $f$ and its De Morgan dual $x\mapsto1+f(x+(1,1))$.

**Theorem 4 (preserving products or NAND).**

- (a) There is a map $t$ as in Theorem 1(2) with $t(ff')=t(f)t(f')$ for all $f,f'$ if and only if $G$ fixes a row. All such maps are obtained as follows. For every prime $p\mid q$ let $p^{k_p}$ be the largest power of $p$ that divides $q$, and choose a row $x_p$ fixed by $G$. Then $t(f)$ is the element of $A$ with $t(f)\equiv f(x_p)$ modulo $p^{k_p}$ for all $p$. If $q$ is a prime power, these are exactly the evaluations $t(f)=f(x_0)$ at the rows $x_0$ fixed by $G$.
- (b) For $q=2$ the $G$-invariant maps $t:\mathbb F_2^X\to\mathbb F_2$ with $t(f\mathbin{\mathrm{NAND}}f')=t(f)\mathbin{\mathrm{NAND}}t(f')$ are exactly the evaluations at the rows fixed by $G$. The rule $t(cf)=t(f)+1$ then holds automatically.

So there are three levels. For a prime $p$ let $(S_p)$ be the statement that every $p$-element of $G$ fixes a row, and $(L_p)$ the statement that a Sylow $p$-subgroup of $G$ fixes a row.

| Level | What is preserved | Condition on $G$ |
| --- | --- | --- |
| sets | only equation (2) | $(S_p)$ for all primes $p\mid q$ |
| addition | equation (2), and $\Phi$ is affine | $(L_p)$ for all primes $p\mid q$ |
| product | equation (2), and $t$ preserves products (for $q=2$: NAND) | $G$ fixes a row |

Each condition implies the one above it.

**Theorem 5 (how far apart the levels are).** Let $p$ be a prime.

- (a) If $\lvert X\rvert<p(p+1)$, then $(S_p)$ implies $(L_p)$. The bound is sharp: $C_p\times C_p$ has a faithful action on $p(p+1)$ points that satisfies $(S_p)$ and not $(L_p)$.
- (b) Let $H$ be a finite group. The implication "if every $p$-element of $H$ fixes a point, then a Sylow $p$-subgroup of $H$ fixes a point" holds for all finite $H$-sets if and only if the Sylow $p$-subgroups of $H$ are cyclic.
- (c) Let $n\ge1$. Every subgroup $G\le\mathrm{AGL}_n(p)$ with $(S_p)$ fixes a row if and only if $n\le2$ or $(p,n)=(2,3)$.

Part (c) is known in another language, see Section 11.

For $q=2$ the first two levels differ first at $\lvert X\rvert=6$, and for affine groups on the rows of a gate first at $n=4$ inputs. The second and the third level agree for affine groups by Theorem 2. For other groups they differ: $\mathrm{Sym}(3)$ acting on three rows has an orbit of size 3 and no fixed row. On $2^n\ge8$ rows the group $\mathrm{Sym}(3)\times\mathrm{Sym}(2^n-3)$ is an example.

**Theorem 6 (how many pairings there are).** Let $G$ be admissible.

- (a) There are exactly $q^N$ maps $t$ as in Theorem 1(2), where

$$
N=\frac1{q\lvert G\rvert}\sum_{g\in G}q^{\kappa(g)}. \tag{3}
$$

- (b) In every pairing for $G$ the $G$-set $Y$ is isomorphic to $A^X/A\cdot1$, the set of tables modulo constants. For a fixed $Y$ of this type there are exactly $q^N\lvert\mathrm{Aut}_G(Y)\rvert$ pairings $\Phi$.

**Theorem 7 (the largest admissible groups).** Let $p\mid q$ be a prime.

- (a) If $p$ divides $\lvert X\rvert$, every admissible $G\le\mathrm{Sym}(X)$ has $\lvert G\rvert\le(\lvert X\rvert-1)!$. Equality holds exactly for the stabilisers of a row.
- (b) Let $X=\mathbb F_p^n$ with $n\ge1$ and let $G\le\mathrm{AGL}_n(p)$ be admissible. Then no two elements of $G$ have the same linear part, so $\lvert G\rvert\le\lvert\mathrm{GL}_n(p)\rvert$. Equality holds exactly for the stabilisers of a row in $\mathrm{AGL}_n(p)$, which are the conjugates of $\mathrm{GL}_n(p)$ by translations.

**Theorem 8 (one pairing for each row).** Let $q=2$, $n\ge2$, $V=X=\mathbb F_2^n$ and $G=\mathrm{GL}_n(2)$, which fixes the row 0. Let $Y_0$ be the set of all functions $V\setminus\lbrace0\rbrace\to\mathbb F_2$, on which $G$ acts by permuting the $2^n-1$ nonzero rows, $(gy)(z)=y(g^{-1}z)$.

- (a) Among the pairings $\Phi:\mathbb F_2^V\to Y_0\times\mathbb F_2$ for $G$ exactly two are linear. Both have $y(f)=(f(z)+f(0))_{z\ne0}$. One has $t(f)=f(0)$ and the other $t(f)=\sum_{z\ne0}f(z)$.
- (b) Exactly one of these two has a throat bit $t$ that preserves NAND, namely

$$
\Phi_0(f)=\bigl((f(z)+f(0))_{z\ne0},\ f(0)\bigr). \tag{4}
$$

No pairing with $Y=\mathbb F_2^d$, $d\ge1$, preserves NAND on all $d+1$ bits, for any group.
- (c) For $a\in V$ put $\Phi_a(f)=\bigl((f(a+z)+f(a))_{z\ne0},\ f(a)\bigr)$. This is a pairing for the stabiliser of the row $a$ in $\mathrm{AGL}_n(2)$, which acts on $Y_0$ through its linear part. For $b\in V$ let $\nu_b$ be the negation of the inputs $i$ with $b_i=1$, that is, $(\nu_bf)(x)=f(x+b)$. Then $\Phi_a\circ\nu_b=\Phi_{a+b}$. So the $2^n$ maps $\Phi_a$ are all different, and for any two of them exactly one of the $2^n$ input negations $\nu_b$ carries the first to the second.

**Corollary 9 (two inputs).** Let $q=2$ and $X=\mathbb F_2^2$, so that $\mathrm{Sym}(X)=\mathrm{AGL}_2(2)$ has 24 elements. For $G\le\mathrm{Sym}(X)$ the following are equivalent: $G$ is admissible; $G$ has an orbit of odd size; $G$ has a pairing that preserves XOR; $G$ fixes a row.

- (a) Exactly 15 of the 30 subgroups of $\mathrm{Sym}(X)$ are admissible, namely $1,6,4,4$ of orders $1,2,3,6$. The largest are the four stabilisers of a row, each isomorphic to the symmetric group $S_3$. No admissible group contains an input negation.
- (b) The stabiliser of $(0,0)$ is $\mathrm{GL}_2(2)$. For this group and $Y_0$ there are 16 maps $t$ and 64 pairings $\Phi$. Exactly 2 of the 64 are linear, and exactly one of these two has a throat bit that preserves NAND.

**Corollary 10 ($n$ inputs).** Let $q=2$ and $X=\mathbb F_2^n$ with $n\ge1$.

- (a) $2^d\cdot2=2^{2^n}$ holds if and only if $d=2^n-1$. This number is the dimension of the space of gates modulo constants and the number of nonzero rows.
- (b) $\mathrm{GL}_n(2)$ is admissible, and up to conjugation by translations it is the only admissible subgroup of $\mathrm{AGL}_n(2)$ of largest order. Among all groups of row permutations the largest admissible ones are the stabilisers of a row, of order $(2^n-1)!$.
- (c) A subgroup of $\mathrm{AGL}_n(2)$ has a pairing that preserves XOR if and only if it fixes a row. For $n\le3$ it is admissible if and only if it fixes a row. For every $n\ge4$ there is an admissible subgroup of $\mathrm{AGL}_n(2)$ with four elements that fixes no row.

**Proposition 11 (without the condition on output negation).** There are a $G$-set $Y$ and a bijection $\Phi:A^X\to Y\times A$ that satisfies only $\Phi(gf)=(gy,t)$ for $\Phi(f)=(y,t)$ if and only if for every subgroup $K\le G$ the number of $G$-orbits on $A^X$ whose stabilisers are conjugate to $K$ is divisible by $q$. For $q=2$ and $X=\mathbb F_2^2$ exactly 18 of the 30 subgroups have this property, the 15 of Corollary 9 and the three groups generated by one nonzero translation.

## 4. What this says about Section 38.51

**The chart of the book.** Under the chart (1) the six row permutations that fix the row $(1,1)$ permute the three bits of the box state and leave $\tau=f_{11}$ alone. This throat bit preserves NAND. Output negation, however, sends $(b,\tau)$ to $(b+(1,1,1),\tau+1)$, so the second half of equation (2) fails. The chart

$$
f\longmapsto\bigl((f_{00}+f_{11},\ f_{01}+f_{11},\ f_{10}+f_{11}),\ f_{11}\bigr) \tag{5}
$$

repairs this. It is $\Phi_a$ for $a=(1,1)$, with the coordinates of $Y_0$ in the order $z=11,10,01$. Number the gates by $i=f_{00}+2f_{01}+4f_{10}+8f_{11}$ and the box states by $0,\dots,7$ in the same way. Then in (5) the box state $b$ with $\tau=0$ is the gate $b$, and with $\tau=1$ it is the gate $15-b$. So the eight box states are the eight pairs of a gate and its negation.

**The open problem.** Theorem 8 gives one answer to the first item. Choose a row and label the three bits of the box state by the three other rows. The following four conditions then leave exactly one bijection between the 16 gates and the 16 pairs: output negation is the flip of the throat bit; the bijection preserves XOR; the six row permutations that fix the chosen row leave the throat bit alone and permute the bits of the box state as they permute the other rows; the throat bit preserves NAND. The choice of the row cannot be avoided by asking for more symmetry, because the input negations, which exchange the rows, are incompatible with the first condition. There are four such bijections for two inputs, one for each row, namely the maps $\Phi_a$ of Theorem 8(c). Other axioms are conceivable, and the note does not claim that these are the only natural ones.

**The paragraph on input negations.** Section 38.51 already treats groups $T$ of input negations without the condition on output negation. It shows that a bijection of sets exists if and only if $T$ is not the group of all input negations, and that an affine one exists only for $T=0$. The first statement evaluates the criterion of Proposition 11 for these groups, and the second is a case of Theorem 2, (1)⇔(8). With the condition on output negation only $T=0$ remains also for bijections of sets, because a nonzero translation fixes no row. So the two results are compatible but concern different demands. For two inputs there is a bijection that carries one input negation, and under every such bijection output negation is something else than the flip of the throat bit.

**The number 3.** By Corollary 10(a) the three bits of the box state correspond to the three nonzero rows of a table with two inputs, or to the three independent directions of gates modulo constants. The equation $2^d\cdot2=2^{2^n}$ gives $d=3$ because there are two inputs, and $d=7$ for three.

## 5. Proofs for sets: Theorem 1 and Proposition 3

*Proof of Theorem 1.*

(1)⇒(2). Let $t(f)$ be the second component of $\Phi(f)$.

(2)⇒(1). By repetition $t(f+a)=t(f)+a$ for all $a\in A$. Let $Y=\lbrace f:t(f)=0\rbrace$. This set is mapped to itself by $G$. Put $\Phi(f)=(f-t(f),t(f))$. Since $t(f-t(f))=0$, this is a map to $Y\times A$. The map $(y,s)\mapsto y+s$ is its inverse, because $t(y+s)=s$ for $y\in Y$. Finally $\Phi(gf)=(gf-t(f),t(f))=(g(f-t(f)),t(f))$ and $\Phi(f+1)=(f+1-t(f)-1,t(f)+1)$, which is equation (2).

(2)⇒(3). If $gf=f+a$, then $t(f)=t(gf)=t(f+a)=t(f)+a$, so $a=0$.

(3)⇒(2). The group $A$ acts on the set of $G$-orbits of tables by $Gf\mapsto G(f+a)$. No $a\ne0$ fixes an orbit, since $G(f+a)=Gf$ means $f+a=gf$ for some $g$. Choose one $G$-orbit $O$ in every $A$-orbit of $G$-orbits. Then every table $f$ lies in $O+a$ for exactly one chosen $O$ and exactly one $a$. Put $t(f)=a$. This map is constant on $G$-orbits, and $t(f+1)=t(f)+1$.

(3)⇔(4). Fix $g\in G$ and $a\in A$. The equation $gf=f+a$ says $f(g^{-1}x)=f(x)+a$ for all $x$. Going once around a cycle of length $\ell$ gives $\ell a=0$. Conversely, suppose that $\ell a=0$ for every cycle length $\ell$ of $g$. Choose a row $x_j$ in every cycle and any values $f(x_j)$. Then $f(g^{-k}x_j)=f(x_j)+ka$ is well defined and solves the equation. So

$$
gf=f+a\ \text{ has solutions } f \text{ iff } \ell a=0 \text{ for all cycle lengths } \ell \text{ of } g, \text{ and then it has } q^{\kappa(g)} \text{ of them.} \tag{6}
$$

Let $d$ be the greatest common divisor of $q$ and the cycle lengths. The condition in equation (6) is equivalent to $da=0$ in $\mathbb Z/q$. There is an $a\ne0$ with this property if and only if $d>1$. In that case take $a=q/d$.

(5)⇒(4). Suppose that (4) fails for $g$. Then some prime $p\mid q$ divides all cycle lengths of $g$. Write the order of $g$ as $p^em$ with $p\nmid m$. Then $g^m$ is a $p$-element. A row in a cycle of $g$ of length $\ell$ is fixed by $g^m$ only if $\ell\mid m$, which is impossible because $p\mid\ell$. So $g^m$ fixes no row.

(4)⇒(5). If a $p$-element $h\in G$ with $p\mid q$ fixes no row, all its cycle lengths are positive powers of $p$, so $p$ divides $q$ and all of them.

*Monotone choice for $q=2$.* Identify a table with the set $S\subseteq X$ of rows where it is 1. Then $c$ is the complement $S\mapsto S^c$. Consider the families $\mathcal F$ of subsets of $X$ that are mapped to themselves by $G$, contain with $S$ all larger sets, and never contain both $S$ and $S^c$. The empty family is one of them. Let $\mathcal F$ be a maximal one. Suppose that neither $S$ nor $S^c$ belongs to $\mathcal F$ for some $S$. Exchanging the two we may assume $\lvert S\rvert\ge\lvert X\rvert/2$. Let $\mathcal F'$ be the union of $\mathcal F$ and all sets $R$ that contain $gS$ for some $g\in G$. It is mapped to itself by $G$, is closed under taking larger sets, and is larger than $\mathcal F$. We show that it never contains both $R$ and $R^c$, which contradicts maximality.

- If $R\in\mathcal F$ and $R^c\supseteq gS$, then $g(S^c)=(gS)^c\supseteq R$ belongs to $\mathcal F$, and so does $S^c$, a contradiction.
- If $R\supseteq gS$ and $R^c\supseteq hS$ with $g,h\in G$, then $gS$ and $hS$ are disjoint. Since each has at least $\lvert X\rvert/2$ elements, $gS=(hS)^c=h(S^c)$. So $h^{-1}g$ maps $S$ to $S^c$, which contradicts (3).

Hence $\mathcal F$ contains exactly one of $S$ and $S^c$ for every $S$. The map $t$ with $t(S)=1$ for $S\in\mathcal F$ and $t(S)=0$ otherwise has all required properties. ∎

*Proof of Proposition 3.* (a) Count the pairs $(g,f)$ with $gf=cf$. By equation (6) with $a=1$ an element $g$ occurs in $2^{\kappa(g)}$ pairs if all its cycles have even length, and in none otherwise. For a fixed $f$ the set $\lbrace g:gf=cf\rbrace$ is empty or a coset of the stabiliser $G_f$. It is not empty exactly if the orbit $O$ of $f$ satisfies $c(O)=O$. So every such orbit contributes $\lvert O\rvert\lvert G_f\rvert=\lvert G\rvert$ pairs, and the others contribute none. By Theorem 1(3), $G$ is admissible if and only if there is no such orbit. Every nonzero translation of $\mathbb F_2^n$ has $2^{n-1}$ cycles, all of length 2. This gives $2^{-n}(2^n-1)2^{2^{n-1}}$ orbits for the group of all translations. For $n=2$ these are 3 orbits, and the three listed ones have the property.

(b) Take $f=0$. Then $gf+a=a=0+a$, so $t(0)=t(a)=t(0)+a$ and $a=0$. ∎

## 6. Proofs for addition: Theorem 2

(4)⇒(3). Choose integers $u_O$, one for every orbit $O$, with $\sum_Ou_O\lvert O\rvert\equiv1$ modulo $q$, and put $t(f)=\sum_Ou_O\sum_{x\in O}f(x)$.

(3)⇒(2). The map $t$ satisfies $t(f+1)=t(f)+1$. So the map $\Phi(f)=(f-t(f),t(f))$ from the proof of Theorem 1 is a pairing with $Y=\ker t$, and it is linear.

(2)⇒(1). Take $e=\Phi^{-1}$ and let $\pi_g$ be the action of $g$ on $Y$.

(1)⇒(4). Write $e=L+e_0$ with $L$ linear and bijective. Then $w=e(y,1)-e(y,0)=L(0,1)$ does not depend on $y$, and

$$
gw=g(e(y,1))-g(e(y,0))=e(\pi_gy,1)-e(\pi_gy,0)=w .
$$

Let $s(f)$ be the second component of $e^{-1}(f)$ and $\lambda(f)$ that of $L^{-1}(f)$. Then $s(f)=\lambda(f)+s_0$ with a constant $s_0$, and $\lambda(w)=1$. By assumption $s(gf)=s(f)$, hence $\lambda(gf)=\lambda(f)$. Write $\lambda(f)=\sum_x\lambda_xf(x)$. Invariance means that $x\mapsto\lambda_x$ is constant on orbits, and the same holds for $w$. Let $\lambda_O$ and $w_O$ be the values on the orbit $O$. Then $1=\lambda(w)=\sum_O\lambda_Ow_O\lvert O\rvert$ in $\mathbb Z/q$. So no prime factor of $q$ divides all $\lvert O\rvert$.

(4)⇔(5). Condition (4) says that for every prime $p\mid q$ some orbit $O$ has a size prime to $p$. Let $P$ be a Sylow $p$-subgroup. If $p\nmid\lvert O\rvert$, the orbits of $P$ on $O$ have sizes that are powers of $p$ and add up to $\lvert O\rvert$, so one of them is a single row. Conversely, if $P\le G_x$, then $\lvert Gx\rvert=[G:G_x]$ divides $[G:P]$, which is prime to $p$.

(6)⇔(4). A splitting of $\Sigma$ is a $G$-equivariant linear map $s:A\to A^X$ with $\Sigma s(a)=a$. It is given by $v=s(1)$, and $v$ can be any $G$-invariant table with $\Sigma v=1$. Invariant tables are constant on orbits. So $v$ exists if and only if $\sum_Ov_O\lvert O\rvert=1$ has a solution in $\mathbb Z/q$, that is, if and only if (4) holds.

(7)⇔(3). A splitting is the same as a $G$-invariant linear map $t:A^X\to A$ with $t(a\cdot1)=a$ for all $a$.

(8)⇒(4). A fixed row is an orbit of size 1.

(4)⇒(8) for $G\le\mathrm{AGL}_n(p)$, $p\mid q$. There is an orbit $O$ whose size $m$ is prime to $p$. Let $x_0=m^{-1}\sum_{x\in O}x\in\mathbb F_p^n$ be its centre. If $gx=Mx+b$, then

$$
gx_0=m^{-1}\sum_{x\in O}Mx+b=m^{-1}\sum_{x\in O}(Mx+b)=m^{-1}\sum_{x\in O}gx=x_0,
$$

because $g$ permutes $O$. ∎

## 7. Proofs for products: Theorem 4

(a) Let $G$ fix the rows $x_p$, $p\mid q$. By the Chinese remainder theorem the congruences $t(f)\equiv f(x_p)$ modulo $p^{k_p}$ define a map $t:A^X\to A$. It satisfies $t(gf)=t(f)$ because $(gf)(x_p)=f(g^{-1}x_p)=f(x_p)$. The rules for $f+1$ and $ff'$ hold because they hold for the values in every row.

Conversely let $t$ satisfy Theorem 1(2) and $t(ff')=t(f)t(f')$. For a constant $a$ we have $t(a)=t(0)+a$, and

$$
t(0)=t(0\cdot a)=t(0)t(a)=t(0)^2+at(0).
$$

For $a=0$ this says $t(0)=t(0)^2$. For $a=1$ it then says $t(0)=0$. So $t(a)=a$ for all constants. Fix a prime $p\mid q$, let $R=\mathbb Z/p^{k_p}$, and let $\bar t:A^X\to R$ be $t$ followed by reduction modulo $p^{k_p}$. For $S\subseteq X$ let $\delta_S$ be the table with value 1 on $S$ and 0 elsewhere. Since $\delta_S^2=\delta_S$, the element $r=\bar t(\delta_S)$ satisfies $r(r-1)=0$. One of $r$, $r-1$ is a unit of $R$, so $r\in\lbrace0,1\rbrace$. From $\delta_{X\setminus S}=(-1)\delta_S+1$ we get $\bar t(\delta_{X\setminus S})=1-\bar t(\delta_S)$. The product of the tables $\delta_{X\setminus\lbrace x\rbrace}$ over all $x\in X$ is 0. So $\bar t(\delta_{X\setminus\lbrace x_p\rbrace})=0$ for some row $x_p$, and $\bar t(\delta_{\lbrace x_p\rbrace})=1$. For every table $f$ the product $f\delta_{\lbrace x_p\rbrace}$ equals $f(x_p)\delta_{\lbrace x_p\rbrace}$. Hence

$$
\bar t(f)=\bar t(f)\bar t(\delta_{\lbrace x_p\rbrace})=\bar t\bigl(f(x_p)\cdot\delta_{\lbrace x_p\rbrace}\bigr)=f(x_p)\bmod p^{k_p}.
$$

Since $t$ is $G$-invariant, $f(g^{-1}x_p)\equiv f(x_p)$ modulo $p^{k_p}$ for all $f$. With $f=\delta_{\lbrace x_p\rbrace}$ this gives $g^{-1}x_p=x_p$. So $G$ fixes $x_p$, and $t$ has the stated form.

(b) Evaluations preserve NAND, because NAND is computed row by row. Let $t$ be $G$-invariant and preserve NAND. Since $f\mathbin{\mathrm{NAND}}f=1+f$ for tables and for bits, $t(1+f)=1+t(f)$. Since $ff'=1+(f\mathbin{\mathrm{NAND}}f')$, it follows that $t(ff')=t(f)t(f')$. Now apply (a). ∎

## 8. Proof of Theorem 5

We use two standard facts about a finite group $P$ whose order is a power of $p$. Every subgroup $Q\ne P$ lies in a maximal subgroup, and maximal subgroups are normal of index $p$. If $P$ acts on the set $P/Q$ of cosets and $h\in P$ fixes a point $xQ$, then $h\in xQx^{-1}$.

*(a)* Suppose that $(S_p)$ holds and that a Sylow $p$-subgroup $P$ of $G$ fixes no row. Let the orbits of $P$ be isomorphic to $P/Q_1,\dots,P/Q_r$. Every $Q_i$ is different from $P$, so every orbit has at least $p$ rows. Let $M_i$ be a maximal subgroup that contains $Q_i$. It is normal, so it contains all conjugates of $Q_i$. By $(S_p)$ every element of $P$ fixes a row in some orbit, so $P$ is the union of the $M_i$. Each $M_i$ has $\lvert P\rvert/p$ elements, and all contain the identity, so

$$
\lvert P\rvert-1\le r\bigl(\lvert P\rvert/p-1\bigr).
$$

For $r\le p$ the right side is at most $\lvert P\rvert-p$, which is less than $\lvert P\rvert-1$. So $r\ge p+1$ and $\lvert X\rvert\ge p(p+1)$.

For the example let $P=C_p\times C_p$. It has $p+1$ subgroups $Q_0,\dots,Q_p$ of order $p$. They cover $P$, and any two of them have only the identity in common. Let $P$ act on the disjoint union of the $p+1$ sets $P/Q_i$, which has $p(p+1)$ points. Every element of $P$ lies in some $Q_i$ and fixes the points of $P/Q_i$. An element that fixes all points lies in all $Q_i$, so the action is faithful. No point is fixed by $P$.

*(b)* Let $P$ be a Sylow $p$-subgroup of $H$. If $P$ is generated by $h$, a fixed point of $h$ is a fixed point of $P$. If $P$ is not cyclic, let $H$ act on the disjoint union of the sets $H/C$ for all cyclic subgroups $C\le P$. Every $p$-element of $H$ is conjugate to some $h\in P$, and $h$ fixes the coset $\langle h\rangle$ in $H/\langle h\rangle$. So every $p$-element fixes a point. Each orbit has $[H:C]$ points, which is divisible by $[P:C]$ and hence by $p$. By the argument for (4)⇔(5) in Section 6, $P$ fixes no point.

*(c)* By Theorem 2, (5)⇔(8) with $q=p$, the group $G$ fixes a row if and only if $(L_p)$ holds. If $n\le2$, then $\lvert X\rvert\le p^2<p(p+1)$, and (a) applies.

*The case $p=2$, $n=3$.* Let $G\le\mathrm{AGL}_3(2)$ satisfy $(S_2)$, let $P$ be a Sylow 2-subgroup of $G$, and suppose that $P$ fixes no row. A nonzero translation fixes no row, so $P$ contains none, and mapping an element to its linear part is injective on $P$. So $P$ is isomorphic to a subgroup of $\mathrm{GL}_3(2)$, which has $168=8\cdot21$ elements. $P$ is not cyclic, because a generator would fix a row. Hence $\lvert P\rvert$ is 4 or 8. Every element of $P$ fixes a row, and with this row as origin it is linear. An element of order 2 is then $1+N$ with $N\ne0$ and $N^2=0$. So $N$ has rank 1, and the element fixes 4 rows. An element of order 4 is $1+N$ with $N$ nilpotent and $N^2\ne0$. So $N$ has rank 2, and the element fixes 2 rows.

If $\lvert P\rvert=4$, then $P\cong C_2\times C_2$, and by Burnside's lemma $P$ has $(8+3\cdot4)/4=5$ orbits on the 8 rows. All orbits have at least 2 rows, a contradiction. If $\lvert P\rvert=8$, then $P$ is isomorphic to a Sylow 2-subgroup of $\mathrm{GL}_3(2)$, the group of upper triangular matrices. This is the dihedral group with 5 elements of order 2 and 2 elements of order 4. So $P$ has $(8+5\cdot4+2\cdot2)/8=4$ orbits. All have at least 2 rows, so all have exactly 2. Then the square of every element of $P$ fixes all rows. This contradicts the existence of elements of order 4.

*Counterexample for $p=2$, $n\ge4$.* On $\mathbb F_2^4$ with coordinates $(u_1,u_2,w_1,w_2)$ let

$$
a:(w_1,w_2)\mapsto(w_1+u_1,\ w_2+u_2),\qquad b:(w_1,w_2)\mapsto(w_1+u_2+1,\ w_2), \tag{7}
$$

where $u_1,u_2$ do not change. Both maps have order 2, they commute, and $ab$ maps $(w_1,w_2)$ to $(w_1+u_1+u_2+1,w_2+u_2)$. The rows fixed by $a$ are those with $u_1=u_2=0$, by $b$ those with $u_2=1$, and by $ab$ those with $u_1=1$, $u_2=0$. So each of the four elements of $\lbrace1,a,b,ab\rbrace$ fixes a row, and no row is fixed by all. For $n>4$ let the group act trivially on the other coordinates.

*Counterexample for $p$ odd, $n\ge3$.* On $\mathbb F_p^3$ let

$$
z:(x_1,x_2,x_3)\mapsto(x_1+x_3,\ x_2,\ x_3),\qquad m:(x_1,x_2,x_3)\mapsto(x_1+x_2,\ x_2+x_3+1,\ x_3).
$$

They commute, and by induction

$$
m^j(x)=\Bigl(x_1+jx_2+\tbinom j2(x_3+1),\ x_2+j(x_3+1),\ x_3\Bigr).
$$

Since $p$ is odd, $p$ divides $\binom p2$, so $m^p=1$. Hence $\langle z,m\rangle$ consists of the elements $z^im^j$ with $0\le i,j<p$, and all of them are $p$-elements. The element $z^i$ fixes all rows with $x_3=0$. For $j\ne0$ the element $z^im^j$ fixes the rows with $x_3=-1$ and $x_2=i/j$. A row fixed by all elements would have $x_3=0$ and $x_3=-1$. For $n>3$ let the group act trivially on the other coordinates. ∎

## 9. Proofs of Theorems 6 and 7

*Proof of Theorem 6.* (a) By Burnside's lemma $G$ has $qN$ orbits on $A^X$, because $g$ fixes $q^{\kappa(g)}$ tables. By Theorem 1(3) the group $A$ acts on these orbits without fixed points, so they form $N$ classes of $q$ orbits each. A map $t$ as in Theorem 1(2) is determined by its value on one orbit of each class, and these $N$ values can be chosen arbitrarily.

(b) Let $\Phi=(y,t)$ be a pairing. The map $y:A^X\to Y$ commutes with $G$, is surjective, and is constant on the cosets $f+A$. If $y(f)=y(f')$, put $a=t(f')-t(f)$. Then $\Phi(f+a)=(y(f),t(f)+a)=\Phi(f')$, so $f'=f+a$. Hence $y$ induces an isomorphism $\theta:A^X/A\cdot1\to Y$ of $G$-sets. Conversely, let $\theta$ be any such isomorphism and $t$ any map as in Theorem 1(2). Then $f\mapsto(\theta(f+A),t(f))$ satisfies equation (2), and it is a bijection because $t$ takes every value exactly once on each coset. So the pairings correspond to the pairs $(\theta,t)$. There are $\lvert\mathrm{Aut}_G(Y)\rvert$ choices of $\theta$ and $q^N$ of $t$. ∎

**Lemma 12.** Let $p\mid q$ be a prime and $\lvert X\rvert=p^k$ with $k\ge1$. If $G$ is transitive on $X$, then $G$ is not admissible.

*Proof.* Let $P$ be a Sylow $p$-subgroup of $G$ and $x\in X$. Since $\lvert G_x\rvert=\lvert G\rvert/p^k$, the largest power of $p$ that divides $\lvert G_x\rvert$ is $\lvert P\rvert/p^k$. So $\lvert P_x\rvert\le\lvert P\rvert/p^k$ and $\lvert Px\rvert\ge p^k$. Hence $P$ is transitive on $X$. The stabiliser $P_x\ne P$ lies in a maximal subgroup $M$ of $P$, which is normal. The stabilisers in $P$ of the other rows are conjugate to $P_x$, so they also lie in $M$. An element of $P$ outside $M$ is a $p$-element that fixes no row. ∎

*Proof of Theorem 7(a).* Put $k=\lvert X\rvert$. The stabiliser of a row is admissible by Theorem 4 and has order $(k-1)!$. Let $G$ be admissible.

- $k=2$. Then $p=2$. The transposition fixes no row, so $G=1$. This is the stabiliser of either row.
- $k=3$. Then $p=3$. $G$ contains no 3-cycle, so $\lvert G\rvert\le2$, and the subgroups of order 2 are the stabilisers of the rows.
- $k=4$. Then $p=2$. Since $4<2\cdot3$, Theorem 5(a) and Theorem 2 show that $G$ has an orbit of odd size. It has 1 or 3 rows, and in both cases $G$ fixes a row. So $G$ is contained in the stabiliser of a row, which has $6=3!$ elements.
- $k\ge5$. We show that $\lvert G\rvert\ge(k-1)!$ is possible only if $G$ is the stabiliser of a row. Suppose $\lvert G\rvert\ge(k-1)!$, so that $m=[\mathrm{Sym}(X):G]\le k$. The alternating group $\mathrm{Alt}(X)$ contains a $p$-element that fixes no row. For odd $p$ take a product of $k/p$ disjoint $p$-cycles. For $p=2$ and $4\mid k$ take a product of $k/2$ disjoint transpositions. For $p=2$ and $k\equiv2$ modulo 4 take a 4-cycle times $(k-4)/2$ disjoint transpositions, which is an odd number of them. So $G$ does not contain $\mathrm{Alt}(X)$. The kernel of the action of $\mathrm{Sym}(X)$ on the $m$ cosets of $G$ is a normal subgroup of $\mathrm{Sym}(X)$ contained in $G$. For $k\ge5$ every nontrivial normal subgroup of $\mathrm{Sym}(X)$ contains $\mathrm{Alt}(X)$, so the kernel is trivial. Hence $k!\le m!$ and $m=k$. Identify the $k$ cosets with $X$. This gives an automorphism $\alpha$ of $\mathrm{Sym}(X)$ such that $\alpha(G)$ is the stabiliser of a row. If $\alpha$ is inner, $G$ is the stabiliser of a row. All automorphisms are inner if $k\ne6$. For $k=6$ an automorphism that is not inner exchanges the transpositions with the products of three disjoint transpositions, and the 3-cycles with the products of two disjoint 3-cycles. The group $\alpha(G)$ contains transpositions and 3-cycles, so $G$ would contain products of three disjoint transpositions and products of two disjoint 3-cycles. These fix no row, and $p$ is 2 or 3 because $p\mid6$. So $G$ would not be admissible. ∎

*Proof of Theorem 7(b).* A nonzero translation is a $p$-element that fixes no row, so $G$ contains none. If two elements $g,h\in G$ have the same linear part, $gh^{-1}$ is a translation, so $g=h$. This gives the bound. Stabilisers of a row are admissible and have order $\lvert\mathrm{GL}_n(p)\rvert$.

Now let every element of $\mathrm{GL}_n(p)$ be the linear part of an element of $G$. If $p^n=2$, then $G=1$, which is the stabiliser of either row. Let $p^n>2$. Identify $\mathbb F_p^n$ as a vector space with the field $\mathbb F_{p^n}$, and let $\sigma$ be multiplication by a generator of the cyclic group $\mathbb F_{p^n}^\times$. Let $s\in G$ have the linear part $\sigma$. Since $\sigma-1$ is multiplication by a nonzero element of the field, it is invertible, and $s$ fixes exactly one row $x_0$. With $x_0$ as origin $s$ is $\sigma$, so $\langle s\rangle$ permutes the other $p^n-1$ rows transitively. Hence either $G$ fixes $x_0$ or $G$ is transitive on $X$. The second case is excluded by Lemma 12. In the first case $G$ is contained in the stabiliser of $x_0$, and the two groups have the same order. ∎

Lemma 12 cannot be left out here. For example, $\mathrm{AGL}_3(2)$ has 16 subgroups that contain every linear part exactly once, 8 of which are stabilisers of a row and 8 of which are transitive on the 8 rows. This count is a computation (Section 13) and is not used in the proof.

## 10. Proofs of Theorem 8, the corollaries and Proposition 11

*Proof of Theorem 8.* (a) Let $\Phi=(y,t)$ be a linear pairing. The map $y$ is linear and commutes with $G$, so $y(f)_z=\sum_{x\in V}\mu(z,x)f(x)$ with $\mu(hz,hx)=\mu(z,x)$ for $h\in G$. The group $G$ has exactly three orbits on the pairs $(z,x)$ with $z\ne0$: those with $x=0$, those with $x=z$, and those with $x\notin\lbrace0,z\rbrace$. For the third one note that two different nonzero vectors over $\mathbb F_2$ are linearly independent, and that $G$ permutes the linearly independent pairs transitively. So there are $\alpha,\beta,\gamma\in\mathbb F_2$ with

$$
y(f)_z=\alpha f(0)+\beta f(z)+\gamma\sum_{x\ne0,z}f(x).
$$

By the proof of Theorem 6(b), $\ker y=\lbrace0,1\rbrace$. The sum over $x\ne0,z$ has $2^n-2$ terms, which is an even number. So $y(1)=0$ gives $\alpha=\beta$. If $\alpha=\beta=0$, then $y$ maps the function that is 1 on $V\setminus\lbrace0\rbrace$ and 0 at 0 to 0. This function is not constant, a contradiction. If $\alpha=\beta=\gamma=1$, then $y(f)_z=\sum_xf(x)$ for all $z$, and $\ker y$ has $2^{2^n-1}>2$ elements, a contradiction. So $\alpha=\beta=1$ and $\gamma=0$.

The map $t$ is linear and $G$-invariant. Since $G$ permutes the nonzero rows transitively, $t(f)=\alpha'f(0)+\beta'\sum_{z\ne0}f(z)$ with $\alpha',\beta'\in\mathbb F_2$. From $1=t(1)=\alpha'+(2^n-1)\beta'=\alpha'+\beta'$ exactly one of the two coefficients is 1. Conversely, $y(f)=(f(z)+f(0))_z$ induces an isomorphism from tables modulo constants onto $Y_0$, because every class contains exactly one table with $f(0)=0$. By the proof of Theorem 6(b) it forms a pairing with each of the two maps $t$.

(b) Evaluation at 0 preserves NAND. For $t(f)=\sum_{z\ne0}f(z)$ choose two different nonzero rows $z,z'$. With the tables $\delta_z,\delta_{z'}$ that are 1 only in the row $z$ or $z'$ we have $t(\delta_z\delta_{z'})=t(0)=0$ and $t(\delta_z)t(\delta_{z'})=1$. So $t$ is not multiplicative, and by the proof of Theorem 4(b) it does not preserve NAND. For the last statement let $\Phi=(y,t)$ be a pairing with values in $\mathbb F_2^d\times\mathbb F_2$, $d\ge1$, that preserves NAND on all bits. From $f\mathbin{\mathrm{NAND}}f=cf$ we get $y(cf)=y(f)+(1,\dots,1)$, but equation (2) says $y(cf)=y(f)$.

(c) $\Phi_0(\nu_af)=\bigl((f(z+a)+f(a))_z,f(a)\bigr)=\Phi_a(f)$, and since $\nu_a\nu_b=\nu_{a+b}$, also $\Phi_a\circ\nu_b=\Phi_{a+b}$. The maps $\Phi_a$ differ in their last component $f(a)$. An element $g$ of $\mathrm{AGL}_n(2)$ that fixes $a$ has the form $gx=M(x+a)+a$ with $M\in\mathrm{GL}_n(2)$. Then $(gf)(a)=f(a)$ and $(gf)(a+z)=f(a+M^{-1}z)$. So $g$ acts on $Y_0$ as $M$ and leaves $f(a)$ alone. Adding 1 to $f$ changes only the last component. Finally $\Phi_a$ is a bijection, because $\Phi_0$ and $\nu_a$ are. ∎

For $n=1$ the group $\mathrm{GL}_1(2)$ is trivial. Then $y(f)=f(0)+f(1)$, and both $t(f)=f(0)$ and $t(f)=f(1)$ preserve NAND.

*Proof of Corollary 9.* If $G$ is admissible, then by Theorem 5(a), since $4<2\cdot3$, and by Theorem 2 it has an orbit of odd size. By Theorem 2 this is equivalent to the existence of a pairing that preserves XOR. Here note that the pairing constructed in the proof of (3)⇒(2) is linear. An orbit of odd size has 1 or 3 rows, so $G$ fixes a row. A group that fixes a row is admissible by Theorem 4.

(a) The admissible groups are the subgroups of the four stabilisers $\mathrm{Stab}(x)\cong S_3$. These are the trivial group, the 6 groups generated by a transposition, the 4 groups generated by a 3-cycle, and the 4 stabilisers. An input negation is a nonzero translation and fixes no row.

(b) The matrices in $\mathrm{GL}_2(2)$ fix $(0,0)$, and there are 6 of them. The group has $\sum_g2^{\kappa(g)}=2^4+3\cdot2^3+2\cdot2^2=48$. So $N=48/(2\cdot6)=4$, and there are $2^4=16$ maps $t$. The $G$-set $Y_0=\mathbb F_2^3$ with permuted coordinates has two fixed points and two orbits with three elements. In both orbits the stabilisers have order 2, and such a subgroup of $S_3$ is its own normaliser. So an orbit with three elements has no automorphism except the identity, and there is exactly one isomorphism between the two orbits. An automorphism of $Y_0$ can exchange the two fixed points and can exchange the two larger orbits, so $\lvert\mathrm{Aut}_G(Y_0)\rvert=4$. By Theorem 6(b) there are $16\cdot4=64$ pairings. The rest is Theorem 8. ∎

*Proof of Corollary 10.* (a) The map $k\mapsto2^k$ is injective. (b) Theorem 7. (c) Theorem 2(8), Theorem 5(c) with Theorem 1(5), and the group (7). ∎

*Proof of Proposition 11.* Let $\Phi$ be such a bijection. Since $G$ does not change the second component, $A^X$ is isomorphic to a disjoint union of $q$ copies of $Y$. The orbits with stabilisers conjugate to $K$ form one isomorphism type of transitive $G$-sets, and in $q$ copies of $Y$ their number is divisible by $q$. Conversely, if all these numbers are divisible by $q$, let $Y$ consist of one $q$-th of the orbits of every type. Then $A^X$ and $q$ copies of $Y$ contain every type equally often, so they are isomorphic.

Let $q=2$ and $X=\mathbb F_2^2$. The 15 groups of Corollary 9 have pairings. The other 15 groups are the three groups generated by one nonzero translation, the group $V$ of all translations, three groups generated by two disjoint transpositions, three cyclic groups of order 4, three dihedral groups of order 8, the alternating group and the full symmetric group.

- One nonzero translation: it fixes 4 gates and has 6 orbits of size 2. Both numbers are even.
- Two disjoint transpositions $(12)$ and $(34)$: the stabiliser of a gate is trivial exactly if $f(1)\ne f(2)$ and $f(3)\ne f(4)$. These 4 gates form one orbit.
- $V$: let $W$ be a subgroup of order 2. The gates with stabiliser $W$ are the two nonconstant ones that are invariant under $W$. They form one orbit.
- A cyclic group generated by a 4-cycle: the gates whose stabiliser has order 2 are the two that alternate along the cycle. They form one orbit.
- The dihedral group of the square 1234: the gates that are 1 exactly on one of the two diagonals form one orbit, with a stabiliser of order 4. No other nonconstant gate has a stabiliser of this order.
- The alternating and the symmetric group: the 6 gates with exactly two ones form one orbit. All other orbits have size 1 or 4.

In the last five cases some type occurs exactly once. ∎

**Textbook facts used without proof.** Sylow's theorems; Burnside's lemma, which says that the number of orbits is the average number of fixed points; maximal subgroups of groups of prime power order are normal of index $p$; the group of upper triangular matrices in $\mathrm{GL}_3(2)$ is dihedral of order 8; the multiplicative group of a finite field is cyclic. Theorem 7(a) uses in addition that nontrivial normal subgroups of $\mathrm{Sym}(k)$, $k\ge5$, contain $\mathrm{Alt}(k)$, and Hölder's description of the automorphisms of $\mathrm{Sym}(k)$.

## 11. Literature and what is new

Sources marked † were not consulted. They are named for orientation.

- P. Cameron, D. Ellis and W. Raynaud, *Smallest cyclically covering subspaces of $\mathbb F_q^n$, and lower bounds in Isbell's conjecture*, European J. Combin. 81 (2019), 242–255, [doi:10.1016/j.ejc.2019.06.004](https://doi.org/10.1016/j.ejc.2019.06.004), [arXiv:1810.03485](https://arxiv.org/abs/1810.03485). For $q=2$ a monotone map $t$ as in Theorem 1 is the rule of a game for two alternatives without ties. The set of tables with $t(f)=1$ contains exactly one of every set of rows and its complement. According to Section 1 of this paper J. R. Isbell observed that such a rule with a *transitive* symmetry group on $m$ rows exists if and only if there is a transitive permutation group of degree $m$ without fixed-point-free elements of 2-power order. The same section describes a generalisation to primes $p$ by Cameron, Frankl and Kantor. So Theorem 1 for $q=2$ is close to classical.
- J. R. Isbell, *Homogeneous games*, Math. Student 25 (1957), 123–128,† and *Homogeneous games II*, Proc. Amer. Math. Soc. 11 (1960), 159–161, [doi:10.1090/S0002-9939-1960-0118541-8](https://doi.org/10.1090/S0002-9939-1960-0118541-8).† P. J. Cameron, P. Frankl and W. M. Kantor, *Intersecting families of finite sets and fixed-point-free 2-elements*, European J. Combin. 10 (1989), 149–160, [doi:10.1016/S0195-6698(89)80042-3](https://doi.org/10.1016/S0195-6698%2889%2980042-3).† These are the original papers for the previous item.
- D. Bubboloni and M. Gori, *Symmetric majority rules*, Math. Social Sci. 76 (2015), 73–86, [doi:10.1016/j.mathsocsci.2015.04.002](https://doi.org/10.1016/j.mathsocsci.2015.04.002), consulted as [arXiv:1503.04028](https://arxiv.org/abs/1503.04028). They study voting rules in which every voter submits a ranking of the alternatives and the outcome is a ranking, with a group that permutes the voters and a second one that permutes the alternatives. Read rows as voters and $t$ as the rule, and take for the second group the cyclic permutations of $q$ alternatives. The set of all rankings is then a disjoint union of copies of $A$. In this reading their Theorem 7 corresponds to the equivalence of (2) and (3) in Theorem 1, and their Theorem 12 to that of (3) and (4), for every $q$. The way of counting in Theorem 6(a) is that of their Proposition 6.
- B. Elspas, *Self-complementary symmetry types of Boolean functions*, IRE Trans. Electronic Computers EC-9 (1960), 264–266, [doi:10.1109/TEC.1960.5219832](https://doi.org/10.1109/TEC.1960.5219832),† and N. G. de Bruijn, *Generalization of Pólya's fundamental theorem in enumerative combinatorial analysis*, Indag. Math. 21 (1959), 59–69, [doi:10.1016/S1385-7258(59)50008-6](https://doi.org/10.1016/S1385-7258%2859%2950008-6).† The count in Proposition 3(a) belongs to the enumeration of classes of Boolean functions that contain the negations of their members.
- R. Dvornicich and U. Zannier, *Local-global divisibility of rational points in some commutative algebraic groups*, Bull. Soc. Math. France 129 (2001), 317–338, [doi:10.24033/bsmf.2399](https://doi.org/10.24033/bsmf.2399), and *On the Hasse principle for the division of points in a commutative algebraic group*, [Riv. Mat. Univ. Parma (7) 3\* (2004), 67–81](https://www.rivmat.unipr.it/fulltext/2004-3s/pdf/03.pdf). Theorem 5(c) follows from Section 3 of the first paper, in particular from Remark 3.6. A group $P\le\mathrm{AGL}_n(p)$ without nonzero translations consists of maps $x\mapsto Mx+Z_M$, where $M$ runs over a group of matrices and $M\mapsto Z_M$ is a cocycle. All elements of $P$ fix a row if and only if this cocycle satisfies their local conditions, that is, $Z_M$ lies in the image of $M-1$ for every $M$. $P$ fixes a row if and only if the cocycle is a coboundary. So Theorem 5(c) asks when their group $H^1_{\mathrm{loc}}$ vanishes for all groups of matrices of size $n$ over $\mathbb F_p$. Their section shows this for $n=2$. The remark says that it also vanishes for $n=3$ and $p=2$, that for $n=3$ and odd $p$ there is essentially one exception, and it gives an example for $n=4$ and every $p$. The group (7) is their example for $p=2$ with renamed coordinates, and our group for odd $p$ has the matrices of their exception for $n=3$. The proof in Section 8 is a direct one with orbits.
- That a permutation module splits off the trivial module exactly if some orbit size is prime to $p$, and that a homomorphism from a finite power of the two-element Boolean algebra to this algebra is an evaluation, are standard facts. They are the core of Theorem 2, (4)⇔(6), and of Theorem 4.

What the note adds is the comparison of the three levels with the sharp bound $p(p+1)$ in Theorem 5(a), the largest admissible groups in Theorem 7, the uniqueness statement in Theorem 8, and the application to the gates of the book in Section 4, Corollary 9 and Proposition 11. The individual steps are elementary. We did not find these statements elsewhere, but the search was short, and no priority is claimed.

## 12. What the Lean kernel has checked

Two small parts are checked by the Lean kernel in the [trureturing](https://github.com/the-omega-institute/trureturing) repository.

- [`Formula42Address.gate_round_trips`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Combinatorics/Polycubes/Formula42Address.lean#L137) states that the chart (1) and its inverse are mutually inverse, that the cells $((1,1,1),0)$ and $((0,1,1),0)$ are NAND and XOR, and that $2^d\cdot2=2^{2^2}$ holds for a natural number $d$ if and only if $d=3$. The last clause is the case $n=2$ of Corollary 10(a).
- [`symmetric_tie_impossibility`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/ConceptDynamics/Aggregation/SymmetricTieImpossibility.lean#L27) states that no function of two bits is unchanged when the bits are exchanged and negated when both bits are negated. This is the statement that the group of order 2 on two rows is not admissible for $q=2$, the smallest negative case of Theorem 1.

Everything else in this note rests on the written proofs above.

## 13. Finite checks

The program [truth-table-pairing-symmetries.py](truth-table-pairing-symmetries.py) uses only the Python standard library and integer arithmetic, reads no files and uses no random numbers. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch38-structure-theorems/truth-table-pairing-symmetries.py
```

It prints `ok   <claim>` or `FAIL <claim>: got ..., expected ...` for every check and ends with `97 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 10 seconds.

Whether a map $t$ exists is decided without the theorems. The program chooses one value in every connected component of the set of all tables, propagates it with the two rules of Theorem 1(2), and then tests every equation. Statements about all subgroups are tested on one group of every conjugacy class, because conjugate groups behave alike.

| Statement | Range checked |
| --- | --- |
| Theorem 1 | the decision above against conditions (3), (4), (5) for all subgroups of $\mathrm{Sym}(k)$, $k\le5$ with $q=2,\dots,6$ and $k=6$ with $q=2,3,4$; the pairing itself in every admissible case; the monotone map for $q=2$, $k\le6$ |
| Theorem 2 | (3), (4) and (5) in the same range; (1) and (2) by a search over all affine bijections for $(\lvert X\rvert,q)=(1,2),(1,3),(1,4),(1,6),(2,2),(2,3),(2,4),(3,2)$; (8) for all subgroups of $\mathrm{AGL}_n(p)$ listed under Theorem 5(c) |
| Proposition 3 | (a) for all subgroups of $\mathrm{Sym}(k)$, $k\le6$, and for all input negations with $n\le3$, which gives $1,3,14$ classes; (b) for the De Morgan dual |
| Theorem 4 | (a) the list of the multiplicative maps, without a condition on $G$, among all maps with $t(cf)=t(f)+1$ for $\lvert X\rvert\le2$, $q\le6$ (without $(1,5)$), $\lvert X\rvert=3$, $q=2,3$, $\lvert X\rvert=4$, $q=2$; (b) for all 65536 maps from two-input gates to a bit and all 30 groups |
| Theorem 5(a) | no gap for prime powers $q$ and $\lvert X\rvert<p(p+1)$ in the range of Theorem 1; the example for $p=2,3,5$ |
| Theorem 5(b) | one group $H$ of every conjugacy class of subgroups of $\mathrm{Sym}(k)$, $3\le k\le6$, and every prime divisor of $\lvert H\rvert$, 141 cases, with an exact decision for all $H$-sets |
| Theorem 5(c) | all subgroups of $\mathrm{AGL}_1(p)$, $p\le7$, of $\mathrm{AGL}_2(2)$ and $\mathrm{AGL}_2(3)$, and of a Sylow $p$-subgroup of $\mathrm{AGL}_2(5)$ ($p=5$) and $\mathrm{AGL}_3(2)$ ($p=2$); the group (7) with a pairing of all 65536 gates with four inputs; the groups for $n=3$ and $p=3,5,7$ |
| Theorem 6 | (a) in the range of Theorem 1; (b) by testing all bijections for $(\lvert X\rvert,q)=(1,2),(1,3),(1,4),(2,2),(2,3),(3,2)$, and by an exhaustive search for $\mathrm{GL}_2(2)$ on four rows |
| Theorem 7 | (a) for $\lvert X\rvert\le6$; (b) for $\mathrm{AGL}_1(p)$, $p\le7$, and $\mathrm{AGL}_2(3)$ completely, and for all subgroups of $\mathrm{AGL}_2(2)$, $\mathrm{AGL}_2(3)$, $\mathrm{AGL}_3(2)$ that contain every linear part exactly once, with $4$, $9$ and $16$ groups |
| Theorem 8 | (a) for $n=2,3,4$; (b) for $n=2$ among all 64 pairings; (c) for $n=2,3$ |
| Corollary 9, Section 4 | all statements; among the 16 maps $t$ for $\mathrm{GL}_2(2)$ there are 4 affine ones, 3 monotone ones and 1 that preserves NAND |
| Corollary 10 | (a) for $d\le70$ and $n\le6$ |
| Proposition 11 | the criterion against all bijections for $(\lvert X\rvert,q)=(1,2),(1,3),(2,2),(2,3),(3,2)$; the number 18 |

The following numbers rest on computation alone. No proof uses them. For $q=2$ there are 747 admissible subgroups of $\mathrm{Sym}(6)$ among 1455, and for $q=3$ there are 1046. The admissible subgroups of $\mathrm{Sym}(6)$ for $q=2$ without an orbit of odd size form three conjugacy classes, with 15 groups of order 4, 15 of order 12 and 6 of order 60. $\mathrm{AGL}_2(3)$ has 646 subgroups, 367 of them admissible for $q=3$. A Sylow 2-subgroup of $\mathrm{AGL}_3(2)$ has 225 subgroups, 25 of them admissible for $q=2$.

The program does not prove the statements for all $X$, $q$ or $n$. It does not test Theorem 7(a) beyond 6 rows, Theorem 5(c) for $n=2$ and $p\ge7$, the textbook facts of Section 10, or the statements quoted from the literature.
