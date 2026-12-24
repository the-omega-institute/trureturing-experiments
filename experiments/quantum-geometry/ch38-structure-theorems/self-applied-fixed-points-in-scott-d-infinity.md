# How many elements solve $\psi=\psi(\psi)$ in Scott's domain $D_\infty$

In Scott's domain $D_\infty$ every element is also a function on $D_\infty$, so every element $x$ can be applied to itself. This note describes the set $S$ of all $x$ with $x(x)=x$. There are as many solutions as elements. They form a complete lattice that contains an order copy of the whole domain. They also contain a chain $x_r$, $0\le r\le1$, with the least element at $r=0$, the identity at $r=\frac12$ and the greatest element at $r=1$. For $r < 1$ the $n$-th level of $x_r$ determines the first $n$ binary digits of $r$ and is determined by them, and application on the chain is a median: $x_r(x_s)=x_t$, where $t$ is the middle one of $2r-1$, $s$, $2r$. So a structure of continuum size, in which different elements act differently, can consist of solutions only. Not every element of $D_\infty$ is a solution, because $D_\infty$ contains the element $K$ with $K(x)(y)=x$. But a structure without $K$ can still contain an element that is not a solution.

## 1. The question

[Section 38.1](https://github.com/the-omega-institute/trureturing-books/blob/22b334f264b1183e96ff3a58799ca02dc5283899/books/quantum-geometry/en/ch39-s01-substrate-free-self-reference.md) of *Geometric Intuition for Quantum Computing* reads the formula $\psi\equiv\psi(\psi)$ as an equation in Scott's domain $D_\infty$, where self-application is always defined. It derives two facts. The equation cannot hold for all elements, because $K(K)=K$ would leave only one point. And it is solved by "particular elements": the identity map, and the points of the first level $D_0$, which are the elements $a$ with $a(y)=a$ for all $y$.

Four questions remain.

1. How many solutions are there?
2. How do they lie in the order of $D_\infty$?
3. How large can a set be that is closed under application and consists of solutions only?
4. Is $K$ the only obstacle?

Theorems 1 to 5 answer the first question completely, the second and third in part, and the fourth in the negative. Theorem 6 separates the statements that need only a few rules of application, and hence also hold in Scott's graph model $P\omega$, from those that use the construction of $D_\infty$. Theorem 7 shows that this separation is necessary.

## 2. Definitions

**Lattices and continuity.** A *complete lattice* is a partially ordered set in which every subset has a join $\bigvee$ and a meet $\bigwedge$. Its least and greatest elements are $\bot$ and $\top$. A subset is *directed* if it is nonempty and any two of its elements have an upper bound in it. A map between complete lattices is *Scott-continuous* if it is monotone and preserves joins of directed sets. $[L\to L]$ is the set of Scott-continuous maps $L\to L$ with the pointwise order. A complete lattice is *meet-continuous* if $a\wedge\bigvee D=\bigvee_{d\in D}(a\wedge d)$ for all $a$ and all directed $D$.

Write $u\ll x$ if every directed $D$ with $x\le\bigvee D$ has a member $d\ge u$. A complete lattice is a *continuous lattice* if $x=\bigvee\lbrace u:u\ll x\rbrace$ for all $x$. Every finite lattice is continuous, and so is $[0,1]$. Every continuous lattice is meet-continuous (Lemma A).

**The domain.** Let $D_0$ be a continuous lattice with $\bot_0\ne\top_0$. (The proofs use only that $D_0$ is a meet-continuous complete lattice with $\bot_0\ne\top_0$, so all results hold in that generality.) Put $D_{n+1}=[D_n\to D_n]$ and define maps $i_n:D_n\to D_{n+1}$ and $j_n:D_{n+1}\to D_n$ by

$$
i_0(d)=\mathrm{const}_d,\qquad j_0(f)=f(\bot_0),\qquad i_{n+1}(f)=i_n\circ f\circ j_n,\qquad j_{n+1}(g)=j_n\circ g\circ i_n .
$$

Then

$$
D_\infty=\Bigl\lbrace x=(x_0,x_1,x_2,\dots)\in\prod_nD_n:\ j_n(x_{n+1})=x_n\text{ for all }n\Bigr\rbrace
$$

with the componentwise order, and $\pi_n(x)=x_n$ is the *$n$-th level* of $x$. For $u\in D_n$ let $\varepsilon_n(u)\in D_\infty$ be the element whose level $m$ is $i_{m-1}\cdots i_n(u)$ for $m\ge n$ and $j_m\cdots j_{n-1}(u)$ for $m < n$.

**Application.** For $x,y\in D_\infty$ let

$$
x\cdot y=\bigvee_n\varepsilon_n\bigl(x_{n+1}(y_n)\bigr).
$$

We also write $xy$ or $x(y)$, and $xyz$ means $(xy)z$. By Scott's theorem (Lemma E), $x\mapsto(y\mapsto x\cdot y)$ is an order isomorphism from $D_\infty$ onto $[D_\infty\to D_\infty]$. So for each Scott-continuous $f:D_\infty\to D_\infty$ there is exactly one element $\hat f$ with $\hat f\cdot y=f(y)$ for all $y$, and $x\le x'$ if and only if $xy\le x'y$ for all $y$.

**Special elements.** For $c\in D_\infty$ let $M(c)$, $J(c)$, $I$ and $K$ be the elements given by

$$
M(c)\cdot y=y\wedge c,\qquad J(c)\cdot y=y\vee c,\qquad I\cdot y=y,\qquad K\cdot x\cdot y=x .
$$

They exist by Lemma F. The *points of $D_0$* are the elements $\varepsilon_0(d)$ with $d\in D_0$.

**Solutions.** $S=\lbrace x\in D_\infty: x\cdot x=x\rbrace$.

**Applicative structures.** A *magma* is a set with a binary operation. A subset of $D_\infty$ that is closed under application is a magma. It is *extensional* if two different elements $a,a'$ of it satisfy $ab\ne a'b$ for some $b$ in it. A *structure of solutions* is a subset of $S$ that is closed under application. An element $k$ of a magma $A$ *acts as $K$ on $A$* if $kab=a$ for all $a,b\in A$. Theorem 6 uses the same words for other sets with an application.

**Median.** $\operatorname{med}(a,b,c)$ is the middle one of three real numbers.

## 3. Results

**Theorem 1 (the set of solutions).**

1. $S$ is a complete lattice in the order of $D_\infty$. It contains $\bot$, $\top$ and $I$, and it is closed under joins of directed sets formed in $D_\infty$.
2. $M(c)\in S$ if and only if $M(c)\le c$, and $J(c)\in S$ if and only if $c\le J(c)$. In particular $M(c)\in S$ for all $c\ge I$ and $J(c)\in S$ for all $c\le I$.
3. $M(c)\in S$ if and only if $y\wedge c\le c\cdot y$ for all $y$, and $J(c)\in S$ if and only if $c\cdot y\le y\vee c$ for all $y$.
4. $S$ is closed neither under binary joins, nor under binary meets, nor under application. There are $a,b\in S$ whose join in the lattice $S$ is $\top$, although $a\vee b\ne\top$ in $D_\infty$. There are $a',b'\in S$ whose meet in $S$ is $\bot$, although $a'\wedge b'\ne\bot$ in $D_\infty$.

**Theorem 2 (a copy of the whole domain).** For $p\in D_\infty$ let $\psi_p=M(J(p))$, that is, $\psi_p\cdot y=y\wedge J(p)$.

1. $\psi_p\in S$ and $\psi_p\cdot\top\cdot\bot=p$.
2. The map $p\mapsto\psi_p$ is a Scott-continuous order embedding of $D_\infty$ into $S$, and $s\mapsto s\cdot\top\cdot\bot$ is a Scott-continuous left inverse. So $D_\infty$ is a retract of $S$, and $\lvert S\rvert=\lvert D_\infty\rvert$.
3. Only the order is copied, not the application: $\psi_p\cdot\psi_q=\psi_q$ for all $p,q$. Every map $h:D_\infty\to S$ with $h(xy)=h(x)h(y)$ for all $x,y$ is constant.

**Theorem 3 (a chain of solutions indexed by $[0,1]$).** There is exactly one family $(x_r)_{0\le r\le1}$ in $D_\infty$ with $\pi_0(x_1)=\top_0$, with $\pi_0(x_r)=\bot_0$ for $r < 1$, and with

$$
x_r=M(x_{2r})\quad(r\le\tfrac12),\qquad x_r=J(x_{2r-1})\quad(r\ge\tfrac12).\tag{1}
$$

It has the following properties.

1. $\pi_n(x_r)=b_n(\lfloor2^nr\rfloor)$, where $b_n(0) < b_n(1) < \dots < b_n(2^n)$ is the chain in $D_n$ defined by $b_0(0)=\bot_0$, $b_0(1)=\top_0$ and

$$
b_{n+1}(k)=\begin{cases}u\mapsto u\wedge b_n(k)&(0\le k\le2^n),\\ u\mapsto u\vee b_n(k-2^n)&(2^n\le k\le2^{n+1}).\end{cases}
$$

2. $x_r$ and $x_s$ have the same $n$-th level if and only if $\lfloor2^nr\rfloor=\lfloor2^ns\rfloor$.
3. $x_0=\bot$, $x_{1/2}=I$ and $x_1=\top$.
4. If $r < s$ then $x_r < x_s$.
5. $x_r\cdot x_s=x_{\operatorname{med}(2r-1,s,2r)}$ for all $r,s\in[0,1]$. In particular $x_r\cdot x_r=x_r$.
6. The set $A=\lbrace x_r:0\le r\le1\rbrace$ is closed under application, all its elements are solutions, and it has $2^{\aleph_0}$ elements. Its elements are determined by their values at $\bot$ and at $\top$, so $A$ is extensional. The finite sets $A_n=\lbrace x_{k/2^n}:0\le k\le2^n\rbrace$ are also closed under application and extensional, and $A_n$ has $2^n+1$ elements. The first two are $A_0=\lbrace\bot,\top\rbrace$ and $A_1=\lbrace\bot,I,\top\rbrace$.

**Theorem 4 (completion to a Cantor set).** For $\omega=(\omega_1,\omega_2,\dots)\in\lbrace0,1\rbrace^{\mathbb N}$ let $N_n(\omega)=\sum_{i=1}^n\omega_i2^{n-i}$ be the number with the binary digits $\omega_1\dots\omega_n$, and let $X_\omega=\bigl(b_n(N_n(\omega))\bigr)_{n\ge0}$. Order the sequences lexicographically.

1. $(X_\omega)$ is the only family in $D_\infty$ with $\pi_0(X_\omega)=\bot_0$, $X_{0\omega}=M(X_\omega)$ and $X_{1\omega}=J(X_\omega)$ for all $\omega$. For $0\le r < 1$ we have $x_r=X_\omega$, where $\omega$ is the binary expansion of $r$ that does not end in $111\dots$
2. $\omega\mapsto X_\omega$ is an order embedding. It takes arbitrary joins and nonempty meets of sequences to joins and meets in $D_\infty$. The set $C=\lbrace X_\omega\rbrace\cup\lbrace\top\rbrace$ is a complete sublattice of $D_\infty$, that is, joins and meets in $D_\infty$ of arbitrary subsets of $C$ lie in $C$. It is a chain with the order of the Cantor set and one more point at the top.
3. For $0 < r\le1$ put $x_{r-}=\bigvee_{t < r}x_t$. If $r$ is dyadic, that is, of the form $k/2^m$, then $x_{r-}=X_\omega\ne x_r$, where $\omega$ is the binary expansion of $r$ that ends in $111\dots$ If $r$ is not dyadic, then $x_{r-}=x_r$. For $r < 1$ we have $\bigwedge_{t>r}x_t=x_r$. So $C$ consists of the elements $x_r$ and of the elements $x_{r-}$ for dyadic $r\in(0,1]$.
4. All elements of $C$ are solutions, and $C$ is closed under application:

$$
X_{0\omega}\cdot z=z\wedge X_\omega,\qquad X_{1\omega}\cdot z=z\vee X_\omega,\qquad\top\cdot z=\top .
$$

Every element of $C$ is determined by its values at $\bot$ and at $\top$.

5. $\lvert C\rvert=2^{\aleph_0}$. If $D_0$ is finite, then $\lvert D_\infty\rvert=2^{\aleph_0}$, so $C$ and $A$ have as many elements as $D_\infty$.

**Theorem 5 (what $K$ excludes and what it does not).**

1. Let $k$ act as $K$ on a magma $A$. If $kk=k$, then $A$ has only one element. Hence $K\notin S$ and $S\ne D_\infty$, and a set of at least two solutions that is closed under application contains no element that acts as $K$ on it.
2. The points of $D_0$ form an extensional structure of solutions with $\varepsilon_0(d)\cdot y=\varepsilon_0(d)$ for all $y\in D_\infty$. They are the only elements $a\in D_\infty$ with $a\cdot y=a$ for all $y$.
3. A finite magma with at least two elements has no element that acts as $K$ on it.
4. Let $u=\widehat{\mathrm{const}_I}$, that is, $u\cdot y=I$ for all $y$. The set $\lbrace I,u\rbrace$ is closed under application, it does not contain $K$, and none of its elements acts as $K$ on it. But $u\cdot u=I\ne u$. So a closed set with at least two elements can consist of solutions only if none of its elements acts as $K$ on it, but this condition is not sufficient.

**Theorem 6 (what follows from a few rules).** Let $L$ be a set with a binary operation, two maps $M,J:L\to L$ and an element $I$ such that:

- **(R1)** $L$ is a complete lattice with $\bot\ne\top$.
- **(R2)** The operation is monotone in each argument, $\bot y=\bot$ and $\top y=\top$ for all $y$.
- **(R3)** $M$ and $J$ are monotone, and $M(c)y=y\wedge c$, $J(c)y=y\vee c$, $Iy=y$ and $M(c)\le I\le J(c)$ for all $c,y$.
- **(R4)** $M(\bot)=\bot$, $J(\top)=\top$ and $M(\top)=I=J(\bot)$.

Let $S=\lbrace x\in L:xx=x\rbrace$ and $\psi_p=M(J(p))$. Then:

1. $S$ is a complete lattice in the order of $L$ and contains $\bot,\top,I$.
2. $M(c)\in S$ if and only if $M(c)\le c$, and $J(c)\in S$ if and only if $c\le J(c)$. So $M(c)\in S$ for $c\ge I$ and $J(c)\in S$ for $c\le I$.
3. $\psi_p\in S$, $\psi_p\top\bot=p$ and $\psi_p\psi_q=\psi_q$. The map $p\mapsto\psi_p$ is an order embedding of $L$ into $S$ with the monotone left inverse $s\mapsto s\top\bot$, and $\lvert S\rvert=\lvert L\rvert$.
4. There is exactly one family $(x_r)$, indexed by the dyadic numbers $r=k/2^m$ in $[0,1]$, with $x_0=\bot$, $x_1=\top$ and (1). It is strictly increasing, $x_{1/2}=I$, and $x_rx_s=x_{\operatorname{med}(2r-1,s,2r)}$. Its elements are determined by their values at $\bot$ and at $\top$. So the sets $A_n$ and the set of all dyadic $x_r$ are extensional structures of solutions.
5. If application preserves directed joins in both arguments jointly, then $S$ is closed under directed joins. If $L$ has an element $K$ with $Kxy=x$ for all $x,y$, then $S\ne L$, and every map $h:L\to S$ with $h(xy)=h(x)h(y)$ is constant.

The domain $D_\infty$ and Scott's graph model $P\omega$ satisfy (R1) to (R4) and both conditions in part 5.

**Theorem 7 (limits of the transfer).**

1. The interval $L=[0,1]$ with $x\cdot y=\operatorname{med}(2x-1,y,2x)$, $M(c)=c/2$, $J(c)=(1+c)/2$ and $I=\frac12$ satisfies (R1) to (R4), and all its elements are solutions. So $S\ne L$, the failure of closure in Theorem 1(4) and the last statement of Theorem 2(3) do not follow from (R1) to (R4).
2. In $P\omega$ there is a $c$ with $y\wedge c\le c\cdot y$ for all $y$ and $M(c)\notin S$. So Theorem 1(3) fails in $P\omega$.

## 4. An example: the first levels of the chain

By (1), the binary digits of a dyadic number $r < 1$ tell how $x_r$ is built from $\bot$. A digit 0 stands for $M$ and a digit 1 for $J$, read from the outside to the inside. For example $\frac38$ has the digits $0,1,1,0,0,\dots$ and

$$
x_{3/8}=M(x_{3/4})=M(J(x_{1/2}))=M(J(I)).
$$

So $x_{3/8}$ is the map $y\mapsto y\wedge J(I)$, where $J(I)$ is the map $z\mapsto z\vee I$.

| $r$ | element | value at $y$ | levels 0, 1, 2, 3 |
| ---: | --- | --- | --- |
| $0$ | $\bot$ | $\bot$ | $b_0(0),b_1(0),b_2(0),b_3(0)$ |
| $\frac14$ | $M(I)$ | $y\wedge I$ | $b_0(0),b_1(0),b_2(1),b_3(2)$ |
| $\frac38$ | $M(J(I))$ | $y\wedge J(I)$ | $b_0(0),b_1(0),b_2(1),b_3(3)$ |
| $\frac12$ | $I$ | $y$ | $b_0(0),b_1(1),b_2(2),b_3(4)$ |
| $\frac34$ | $J(I)$ | $y\vee I$ | $b_0(0),b_1(1),b_2(3),b_3(6)$ |
| $1$ | $\top$ | $\top$ | $b_0(1),b_1(2),b_2(4),b_3(8)$ |

Take $D_0=\lbrace\bot_0,\top_0\rbrace$. Then $D_1$ has the three elements $\mathrm{const}_{\bot_0} < \mathrm{id} < \mathrm{const}_{\top_0}$, which are $b_1(0),b_1(1),b_1(2)$. $D_2$ has 10 elements, and five of them form the chain $b_2$. $D_3$ has 120549 elements, and nine of them form the chain $b_3$.

The median law can be read off the table. Applying $x_{1/4}$ to $x_{3/4}$ gives $J(I)\wedge I=I=x_{1/2}$, and the middle one of $-\frac12,\frac34,\frac12$ is $\frac12$. Applying $x_{3/4}$ to $x_{1/4}$ gives $M(I)\vee I=I=x_{1/2}$, and the middle one of $\frac12,\frac14,\frac32$ is $\frac12$. In general the order of the factors matters, and so do the brackets: $x_0x_1=x_0$ but $x_1x_0=x_1$, and $(x_{1/4}x_1)x_0=x_{1/2}x_0=x_0$ but $x_{1/4}(x_1x_0)=x_{1/4}x_1=x_{1/2}$.

Theorems 2 and 3 fit together: $J(x_r)=x_{(1+r)/2}$ and $M(x_{(1+r)/2})=x_{(1+r)/4}$ by (1), so

$$
\psi_{x_r}=x_{(1+r)/4}.
$$

The copy of the chain that Theorem 2 produces is the part between $r=\frac14$ and $r=\frac12$.

## 5. The construction of $D_\infty$

This section proves the known facts about $D_\infty$ that are used below, among them Scott's theorem (Lemma E).

**Lemma A.** Every continuous lattice is meet-continuous.

*Proof.* If $u\ll x$ then $u\le x$ (take $D=\lbrace x\rbrace$), and if $u\ll x\le y$ then $u\ll y$. Let $D$ be directed. Clearly $\bigvee_d(a\wedge d)\le a\wedge\bigvee D$. Let $u\ll a\wedge\bigvee D$. Then $u\le a$ and $u\ll\bigvee D$, so $u\le d$ for some $d\in D$ and $u\le a\wedge d$. The join of all such $u$ is $a\wedge\bigvee D$, hence $a\wedge\bigvee D\le\bigvee_d(a\wedge d)$. ∎

**Lemma B.** Let $L$ be a meet-continuous complete lattice. Then $[L\to L]$ is a meet-continuous complete lattice. All joins and all binary meets in it are pointwise.

*Proof.* Let $(f_i)$ be any family in $[L\to L]$ and $g(x)=\bigvee_if_i(x)$. The map $g$ is monotone, and $g(\bigvee D)=\bigvee_i\bigvee_df_i(d)=\bigvee_dg(d)$ for directed $D$. So $g\in[L\to L]$, and it is the join of the family. A partially ordered set with all joins is a complete lattice.

Let $f,g\in[L\to L]$ and $h(x)=f(x)\wedge g(x)$. The map $h$ is monotone. For directed $D$, meet-continuity used twice gives

$$
h\bigl(\textstyle\bigvee D\bigr)=\bigvee_{d}f(d)\wedge\bigvee_{e}g(e)=\bigvee_{d,e}\bigl(f(d)\wedge g(e)\bigr).
$$

For $d,e\in D$ there is $d'\in D$ above both, and $f(d)\wedge g(e)\le h(d')$. So the right side is $\bigvee_dh(d)$. Hence $h\in[L\to L]$, and it is the meet of $f$ and $g$. Since directed joins and binary meets are pointwise, $[L\to L]$ is meet-continuous. ∎

By induction all $D_n$ are meet-continuous complete lattices, provided the maps $i_n,j_n$ are well defined. This is part of the next lemma.

**Lemma C.** For all $n$ the maps $i_n:D_n\to D_{n+1}$ and $j_n:D_{n+1}\to D_n$ are well defined, and:

1. $j_ni_n=\mathrm{id}$ and $i_nj_n\le\mathrm{id}$;
2. $i_n(u)\le g$ if and only if $u\le j_n(g)$;
3. $i_n$ preserves all joins, and $j_n$ preserves all joins and all meets.

*Proof.* Induction on $n$. For $n=0$ we have $j_0i_0(d)=d$ and $i_0j_0(f)=\mathrm{const}_{f(\bot_0)}\le f$. The map $j_0$ preserves all joins, because joins in $D_1$ are pointwise.

Suppose that $i_n$ and $j_n$ are Scott-continuous and satisfy part 1. Then $i_n\circ f\circ j_n$ and $j_n\circ g\circ i_n$ are Scott-continuous, so $i_{n+1}$ and $j_{n+1}$ are well defined, and they are monotone. Further

$$
j_{n+1}i_{n+1}(f)=j_ni_n\,f\,j_ni_n=f,\qquad i_{n+1}j_{n+1}(g)=i_nj_n\,g\,i_nj_n\le g .
$$

If $j_n$ preserves all joins, then so does $j_{n+1}$, because joins in $D_{n+2}$ and $D_{n+1}$ are pointwise:

$$
j_{n+1}\bigl(\textstyle\bigvee_kg_k\bigr)(u)=j_n\bigl(\textstyle\bigvee_kg_k(i_nu)\bigr)=\textstyle\bigvee_kj_n(g_k(i_nu)).
$$

It remains to derive part 2 and the rest of part 3 from part 1 and monotonicity. If $i_n(u)\le g$ then $u=j_ni_n(u)\le j_n(g)$. If $u\le j_n(g)$ then $i_n(u)\le i_nj_n(g)\le g$. A map with an upper adjoint preserves all joins, and a map with a lower adjoint preserves all meets. In particular $i_n$ and $j_n$ are Scott-continuous, which the induction needs. ∎

**Lemma D.**

1. Joins and meets of arbitrary subsets of $D_\infty$ can be formed componentwise. So $D_\infty$ is a complete lattice. It is meet-continuous, and $\bot\ne\top$.
2. $\varepsilon_n(u)\in D_\infty$, $\pi_n\varepsilon_n=\mathrm{id}$ and $\varepsilon_{n}\circ i_{n-1}=\varepsilon_{n-1}$ for $n\ge1$. The map $\varepsilon_n$ is Scott-continuous, and $\varepsilon_n(\bot_n)=\bot$.
3. The elements $\varepsilon_n(\pi_n(x))$ increase with $n$, and their join is $x$.

*Proof.* (1) The maps $j_n$ preserve joins and meets, so componentwise joins and meets of elements of $D_\infty$ satisfy $j_n(x_{n+1})=x_n$. Meet-continuity can be checked in each component. The levels 0 of $\bot$ and $\top$ are $\bot_0\ne\top_0$.

(2) The first two statements follow from the definition and $j_mi_m=\mathrm{id}$. For $v\in D_{n-1}$, the levels $m\ge n$ of $\varepsilon_n(i_{n-1}v)$ and $\varepsilon_{n-1}(v)$ are the same by definition, and the levels $m\le n-1$ are the same because $j_{n-1}i_{n-1}=\mathrm{id}$. The components of $\varepsilon_n$ are composites of maps $i_k$ or $j_k$, which preserve joins.

(3) By (2), $\varepsilon_n\pi_n=\varepsilon_{n+1}i_nj_n\pi_{n+1}\le\varepsilon_{n+1}\pi_{n+1}$. The level $m$ of $\varepsilon_n(\pi_n(x))$ is $x_m$ for $m\le n$. For $m>n$ it is at most the level $m$ of $\varepsilon_m(\pi_m(x))$, which is $x_m$. ∎

**Lemma E (Scott).** For $x\in D_\infty$ let $F(x)$ be the map $y\mapsto x\cdot y$. Then $F$ is an order isomorphism from $D_\infty$ onto $[D_\infty\to D_\infty]$. For its inverse $f\mapsto\hat f$ we have

$$
\pi_{n+1}(\hat f)=\pi_n\circ f\circ\varepsilon_n,\qquad\pi_0(\hat f)=\pi_0(f(\bot)).\tag{2}
$$

*Proof.* *The terms of $x\cdot y$ increase with $n$.* Since $x_{n+1}=j_{n+1}(x_{n+2})=j_n\circ x_{n+2}\circ i_n$ and $y_n=j_n(y_{n+1})$,

$$
i_n\bigl(x_{n+1}(y_n)\bigr)=i_nj_n\bigl(x_{n+2}(i_nj_n(y_{n+1}))\bigr)\le x_{n+2}(y_{n+1}).
$$

Apply $\varepsilon_{n+1}$ and use $\varepsilon_{n+1}i_n=\varepsilon_n$.

*$F(x)$ is Scott-continuous,* because it is a join of the Scott-continuous maps $\varepsilon_n\circ x_{n+1}\circ\pi_n$. Clearly $F$ is monotone.

*The map $G$.* For $f\in[D_\infty\to D_\infty]$ let $g_n=\pi_n\circ f\circ\varepsilon_n\in D_{n+1}$. For $n\ge1$

$$
j_n(g_n)=j_{n-1}\pi_n\,f\,\varepsilon_ni_{n-1}=\pi_{n-1}\,f\,\varepsilon_{n-1}=g_{n-1},
$$

and $j_0(g_0)=g_0(\bot_0)=\pi_0(f(\bot))$. So $G(f)=(\pi_0(f(\bot)),g_0,g_1,\dots)$ lies in $D_\infty$. The map $G$ is monotone.

*$F(G(f))=f$.* By definition $F(G(f))(y)=\bigvee_n\varepsilon_n\pi_n\bigl(f(\varepsilon_n\pi_n(y))\bigr)$. The expression $\varepsilon_n\pi_n(f(\varepsilon_m\pi_m(y)))$ increases with $n$ and with $m$, so the join over $n=m$ equals the join over all $n,m$. This is $\bigvee_n\varepsilon_n\pi_n(f(y))=f(y)$, by Lemma D(3) and the continuity of $f$ and of $\varepsilon_n\pi_n$.

*$G(F(x))=x$.* Let $u\in D_n$ and $y=\varepsilon_n(u)$. The level $n+1$ of $G(F(x))$ takes the value $\pi_n(x\cdot y)$ at $u$. The terms of $x\cdot y$ increase, so only the terms with $m\ge n$ matter, and $\pi_n$ preserves joins. For $m\ge n$ we have $y_m=i_{m-1}\cdots i_n(u)$, and

$$
\pi_n\varepsilon_m\bigl(x_{m+1}(y_m)\bigr)=j_n\cdots j_{m-1}\bigl(x_{m+1}(i_{m-1}\cdots i_n(u))\bigr)=x_{n+1}(u),
$$

where the last step uses $x_{k+1}=j_k\circ x_{k+2}\circ i_k$ for $k=m-1,\dots,n$. So the level $n+1$ of $G(F(x))$ is $x_{n+1}$. The level 0 agrees as well, because $j_0$ determines it from the level 1.

So $F$ and $G$ are monotone and inverse to each other, and $\hat f=G(f)$. ∎

**Lemma F (rules of application in $D_\infty$).**

1. $x\cdot y$ is monotone in $x$ and in $y$, and $(\bigvee_kx_k)(\bigvee_ky_k)=\bigvee_kx_ky_k$ for every directed family of pairs $(x_k,y_k)$. For all $y$ we have $\bot y=\bot$, $\top y=\top$, $(x\wedge x')y=xy\wedge x'y$ and $(\bigvee X)y=\bigvee_{x\in X}xy$ for every $X\subseteq D_\infty$.
2. The elements $M(c)$, $J(c)$, $I$ and $K$ exist. The maps $M,J:D_\infty\to D_\infty$ are Scott-continuous, and $D_\infty$ satisfies (R1) to (R4).
3. $\pi_{n+1}(M(c))$ is the map $u\mapsto u\wedge\pi_n(c)$, and $\pi_{n+1}(J(c))$ is the map $u\mapsto u\vee\pi_n(c)$. Moreover $\pi_0(M(c))=\bot_0$ and $\pi_0(J(c))=\pi_0(c)$. In particular $\pi_0(I)=\bot_0$.
4. $\varepsilon_0(d)\cdot y=\varepsilon_0(d)$ for all $d\in D_0$ and $y\in D_\infty$.

*Proof.* (1) By Lemma B, applied to the meet-continuous lattice $D_\infty$, joins and binary meets in $[D_\infty\to D_\infty]$ are pointwise, and the order isomorphism $F$ preserves joins and meets. This gives the rules for the first argument. The least and the greatest element of $[D_\infty\to D_\infty]$ are $\mathrm{const}_\bot$ and $\mathrm{const}_\top$. Each $F(x)$ is Scott-continuous. For a directed family of pairs, continuity in each argument separately gives $(\bigvee_kx_k)(\bigvee_ly_l)=\bigvee_{k,l}x_ky_l$. Given $k,l$, there is $m$ with $x_k\le x_m$ and $y_l\le y_m$, so $x_ky_l\le x_my_m$.

(2) The map $y\mapsto y\wedge c$ is Scott-continuous by meet-continuity, and $y\mapsto y\vee c$, the identity and the constant maps are Scott-continuous. So $M(c)$, $J(c)$ and $I$ exist. The maps $c\mapsto(y\mapsto y\wedge c)$, $c\mapsto(y\mapsto y\vee c)$ and $x\mapsto\mathrm{const}_x$ preserve directed joins, again by meet-continuity and because joins are pointwise. The isomorphism $f\mapsto\hat f$ preserves joins. So $M$, $J$ and $x\mapsto\widehat{\mathrm{const}_x}$ are Scott-continuous, and the last map is represented by the element $K$. Rules (R1) and (R2) are Lemma D(1) and part 1. In (R3) the inequalities hold because $y\wedge c\le y\le y\vee c$ for all $y$. For (R4), $y\wedge\bot=\bot$, $y\vee\top=\top$ and $y\wedge\top=y=y\vee\bot$.

(3) Apply (2) of Lemma E. Meets and joins are componentwise and $\pi_n\varepsilon_n=\mathrm{id}$, so $\pi_n(\varepsilon_n(u)\wedge c)=u\wedge\pi_n(c)$, and in the same way for joins. At level 0 we get $\pi_0(\bot\wedge c)=\bot_0$ and $\pi_0(\bot\vee c)=\pi_0(c)$. Finally $I=M(\top)$.

(4) Let $v_n$ be the level $n$ of $\varepsilon_0(d)$. Then $v_{n+1}$ is the constant map with value $v_n$. For $n=0$ this is the definition of $i_0$. If it holds for $n$, then $v_{n+2}=i_n\circ v_{n+1}\circ j_n$ is constant with value $i_n(v_n)=v_{n+1}$. Hence $\varepsilon_0(d)\cdot y=\bigvee_n\varepsilon_n(v_n)=\varepsilon_0(d)$ by Lemma D(3). ∎

## 6. Proof of Theorem 5(1), 5(3) and Theorem 6

**Theorem 5(1), the statement about magmas.** Let $kab=a$ for all $a,b\in A$ and $kk=k$. For every $y\in A$ we get $ky=(kk)y=k$, by the first rule with $a=k$. So every $x\in A$ satisfies $x=(kx)y=ky=k$.

**Theorem 5(3).** Let $k$ act as $K$ on the finite magma $A$. If $ka=ka'$ then $a=kab=ka'b=a'$. So $a\mapsto ka$ is injective, hence bijective, and $k=ka_0$ for some $a_0$. Then $kb=ka_0b=a_0$ for all $b$. So the injective map $a\mapsto ka$ is constant, and $A$ has one element.

**Theorem 6.** (1) The map $x\mapsto xx$ is monotone, because $x\le x'$ implies $xx\le x'x\le x'x'$. Its fixed points form a complete lattice by Tarski's theorem [3]. By (R2) and (R3), $\bot\bot=\bot$, $\top\top=\top$ and $II=I$.

(2) $M(c)M(c)=M(c)\wedge c$, and this equals $M(c)$ if and only if $M(c)\le c$. Dually $J(c)J(c)=J(c)\vee c$. If $c\ge I$, then $M(c)\le I\le c$. If $c\le I$, then $c\le I\le J(c)$.

(3) Since $J(p)\ge I$, part 2 gives $\psi_p\in S$. Next $\psi_p\top=\top\wedge J(p)=J(p)$ and $J(p)\bot=\bot\vee p=p$. The maps $p\mapsto\psi_p$ and $s\mapsto s\top\bot$ are monotone. If $\psi_p\le\psi_q$, then $p=\psi_p\top\bot\le\psi_q\top\bot=q$. So $p\mapsto\psi_p$ is an order embedding, in particular injective. With $S\subseteq L$ this gives $\lvert S\rvert=\lvert L\rvert$. Finally $\psi_q\le I\le J(p)$, so $\psi_p\psi_q=\psi_q\wedge J(p)=\psi_q$.

(4) Let $\Delta_n=\lbrace k/2^n:0\le k\le2^n\rbrace$ and let the *order* of a dyadic number $r$ be the least $n$ with $r\in\Delta_n$.

*Existence and uniqueness.* If $r$ has order $n+1\ge1$, then $2r$ (for $r\le\frac12$) or $2r-1$ (for $r\ge\frac12$) has order $n$. So (1), together with $x_0=\bot$ and $x_1=\top$, determines $x_r$ by recursion on the order. Only $r=\frac12$ falls under both clauses of (1), and both give $M(\top)=I=J(\bot)$. For $r=0$ and $r=1$ the clauses read $\bot=M(\bot)$ and $\top=J(\top)$, which holds by (R4).

*Strict increase.* We show by induction on $n$ that $r\mapsto x_r$ is strictly increasing on $\Delta_n$. For $n=0$ this is $\bot < \top$. The maps $M$ and $J$ are injective, because $M(c)\top=c$ and $J(c)\bot=c$. Let $r < s$ in $\Delta_{n+1}$.

- If $s\le\frac12$, then $x_r=M(x_{2r})\le M(x_{2s})=x_s$, and equality is excluded by the injectivity of $M$ and the induction hypothesis.
- If $r\ge\frac12$, the same argument works with $J$.
- If $r < \frac12 < s$, then $x_r=M(x_{2r})\le I\le J(x_{2s-1})=x_s$. If $x_r=x_s$, then $x_r=I$ and $x_{2r}=x_r\top=\top=x_1$, so $2r=1$ by the induction hypothesis, a contradiction.

*Median law.* The $x_r$ form a chain, so $x_s\wedge x_t=x_{\min(s,t)}$ and $x_s\vee x_t=x_{\max(s,t)}$.

- For $r\le\frac12$ we get $x_rx_s=x_s\wedge x_{2r}=x_{\min(s,2r)}$, and $\min(s,2r)=\operatorname{med}(2r-1,s,2r)$ because $2r-1\le0\le\min(s,2r)$.
- For $r\ge\frac12$ we get $x_rx_s=x_s\vee x_{2r-1}=x_{\max(s,2r-1)}$, and $\max(s,2r-1)=\operatorname{med}(2r-1,s,2r)$ because $\max(s,2r-1)\le1\le2r$.

If $r,s\in\Delta_n$, then $2r$ and $2r-1$ are multiples of $2^{-n}$, so both indices lie in $\Delta_n$. For $s=r$ the median is $r$, because $2r-1\le r\le2r$. So the sets $A_n$ and their union are closed under application and consist of solutions.

*Values at $\bot$ and $\top$.* By the median law $x_r\bot=x_{\max(0,2r-1)}$ and $x_r\top=x_{\min(1,2r)}$. If the second value is not $x_1$, its index is $2r$. Otherwise $r\ge\frac12$, and the index of the first value is $2r-1$. So the two values determine $r$. Both $\bot$ and $\top$ lie in every $A_n$, so $A_n$ is extensional.

(5) Let $(x_k)$ be a directed family in $S$. Joint continuity gives $(\bigvee_kx_k)(\bigvee_kx_k)=\bigvee_kx_kx_k=\bigvee_kx_k$. Now let $K$ be as stated. If $KK=K$, then $L$ would have one element by Theorem 5(1). So $K\notin S$. Let $h:L\to S$ satisfy $h(xy)=h(x)h(y)$. Its image $h(L)$ is a magma, $h(K)h(x)h(y)=h(Kxy)=h(x)$, and $h(K)h(K)=h(K)$ because $h(K)\in S$. By Theorem 5(1) the image has one element.

*$D_\infty$.* It satisfies the conditions by Lemma F.

*$P\omega$.* The graph model [2] is the lattice of all subsets of $\mathbb N$. Let $e_n$ be the finite set of the positions of the ones in the binary expansion of $n$, so that $e_0=\emptyset$, and let $\langle n,m\rangle=\frac12(n+m)(n+m+1)+m$, a bijection $\mathbb N^2\to\mathbb N$. Application is $x\cdot y=\lbrace m:\text{there is }n\text{ with }e_n\subseteq y\text{ and }\langle n,m\rangle\in x\rbrace$. For a Scott-continuous $f:P\omega\to P\omega$ put $\mathrm{graph}(f)=\lbrace\langle n,m\rangle:m\in f(e_n)\rbrace$. Then $\mathrm{graph}(f)\cdot y=\bigcup_{e_n\subseteq y}f(e_n)=f(y)$, and $\mathrm{graph}$ is monotone and preserves directed joins. Let $M(c)=\mathrm{graph}(y\mapsto y\cap c)$, $J(c)=\mathrm{graph}(y\mapsto y\cup c)$ and $I=\mathrm{graph}(\mathrm{id})$. Rules (R1) and (R3) are immediate. For (R2), $\emptyset\cdot y=\emptyset$, and $\mathbb N\cdot y=\mathbb N$ because $e_0=\emptyset\subseteq y$. For (R4), $M(\emptyset)=\mathrm{graph}(\mathrm{const}_\emptyset)=\emptyset$, $J(\mathbb N)=\mathrm{graph}(\mathrm{const}_{\mathbb N})=\mathbb N$ and $M(\mathbb N)=I=J(\emptyset)$. Application preserves directed joins jointly, because $m\in x\cdot y$ depends on one element of $x$ and finitely many elements of $y$. Finally $K=\mathrm{graph}(x\mapsto\mathrm{graph}(\mathrm{const}_x))$ satisfies $K\cdot x\cdot y=x$. ∎

## 7. Proof of Theorems 1 and 2

**Theorem 1(1), 1(2)** are Theorem 6(1), 6(2) and 6(5).

**Theorem 1(3).** By Lemma E, $M(c)\le c$ holds if and only if $M(c)\cdot y\le c\cdot y$ for all $y$, and $M(c)\cdot y=y\wedge c$. The other case is the same.

**Theorem 1(4).** Let $V=D_0\setminus\lbrace\bot_0\rbrace$ and

$$
U=\lbrace z\in D_\infty:\pi_0(z\bot\top)\in V\rbrace,\qquad U'=\lbrace z\in D_\infty:\pi_0(z\top\top)\in V\rbrace .
$$

Call a subset $W$ of $D_\infty$ *open* if it is an upper set and every directed set whose join lies in $W$ has a member in $W$. The set $V$ has these two properties in $D_0$, because a join different from $\bot_0$ needs a member different from $\bot_0$. The maps $z\mapsto\pi_0(z\bot\top)$ and $z\mapsto\pi_0(z\top\top)$ are Scott-continuous, so $U$ and $U'$ are open. For an open set $W$ the maps

$$
\chi_W(z)=\begin{cases}\top&(z\in W)\\ \bot&(z\notin W)\end{cases}\qquad\text{and}\qquad g_W(z)=\begin{cases}z&(z\in W)\\ \bot&(z\notin W)\end{cases}
$$

are Scott-continuous. They are monotone because $W$ is an upper set. If $\bigvee D\in W$, then some $d_0\in D$ lies in $W$, and the members of $D$ above $d_0$ lie in $W$ and have the join $\bigvee D$. If $\bigvee D\notin W$, then no member of $D$ lies in $W$.

*Joins.* Let $a$ be the element with $a\cdot z=z\vee\chi_U(z)$ and let $b=J(I)$. By Theorem 6(2), $b\in S$. We have $\bot\notin U$, because $\bot\bot\top=\bot$. So $a\bot=\bot$ and $a\bot\top=\bot$, hence $a\notin U$ and $aa=a\vee\bot=a$. So $a\in S$.

Let $w=a\vee b$. By Lemma F(1), $wz=z\vee I\vee\chi_U(z)$ for all $z$. So $w\bot=I$ and $w\bot\top=\top$, hence $w\in U$ and $ww=\top$. But $w\ne\top$, because $w\bot=I\ne\top=\top\bot$. (The elements $I$ and $\top$ differ, because $I\bot=\bot$ and $\top\bot=\top$.) So $w\notin S$. If $s\in S$ lies above $a$ and $b$, then $s=ss\ge ww=\top$. So the join of $a$ and $b$ in $S$ is $\top$.

*Application.* Since $I\le J(I)$, we have $J(I)\cdot y=y\vee I\le y\vee J(I)=J(J(I))\cdot y$ for all $y$, so $J(I)\le J(J(I))$. By Theorem 6(2) with $c=J(I)$, $J(J(I))\in S$. But $J(J(I))\cdot a=a\vee J(I)=w\notin S$.

*Meets.* Let $a'$ be the element with $a'\cdot z=g_{U'}(z)$ and let $b'=M(M(I))$. Since $M(I)\le I$ and $M$ is monotone, $M(M(I))\le M(I)$, so $b'\in S$ by Theorem 6(2) with $c=M(I)$. We have $\top\in U'$, because $\top\top\top=\top$. So $a'\top=\top$ and $a'\top\top=\top$, hence $a'\in U'$ and $a'a'=a'$. So $a'\in S$.

Let $w'=a'\wedge b'$. By Lemma F(1), $w'z=g_{U'}(z)\wedge z\wedge M(I)$ for all $z$. So $w'\top=M(I)$ and $w'\top\top=\top\wedge I=I$. Since $\pi_0(I)=\bot_0$, the element $w'$ is not in $U'$. Therefore $w'w'=\bot$. But $w'\ne\bot$, because $w'\top\top=I$, and $I\ne\bot$ because $I\top=\top$ and $\bot\top=\bot$. If $s\in S$ lies below $a'$ and $b'$, then $s=ss\le w'w'=\bot$. So the meet of $a'$ and $b'$ in $S$ is $\bot$. ∎

**Theorem 2.** Parts 1 and 3 are Theorem 6(3) and 6(5). For part 2, $M$ and $J$ are Scott-continuous, so $p\mapsto\psi_p$ is Scott-continuous. By Lemma F(1) the map $s\mapsto s\top\bot$ is Scott-continuous. Directed joins in $S$ are those of $D_\infty$ by Theorem 1(1). ∎

In the same way $p\mapsto J(M(p))$ is an order embedding of $D_\infty$ into $S$, with the left inverse $s\mapsto s\bot\top$.

## 8. Proof of Theorem 3

For $c\in D_n$ let $\mu_c$ and $\nu_c$ be the elements $u\mapsto u\wedge c$ and $u\mapsto u\vee c$ of $D_{n+1}$.

**Lemma G.**

1. $c\mapsto\mu_c$ and $c\mapsto\nu_c$ are order embeddings $D_n\to D_{n+1}$.
2. $\mu_{\bot}=\bot$, $\nu_{\top}=\top$ and $\mu_{\top}=\mathrm{id}=\nu_{\bot}$.
3. $j_{n+1}(\mu_c)=\mu_{j_n(c)}$ and $j_{n+1}(\nu_c)=\nu_{j_n(c)}$ for $c\in D_{n+1}$. For $c\in D_0$ we have $j_0(\mu_c)=\bot_0$ and $j_0(\nu_c)=c$.

*Proof.* (1) Both maps are monotone, and $\mu_c(\top)=c$, $\nu_c(\bot)=c$. (2) is clear. (3) For $v\in D_n$ we have $j_n(i_n(v)\wedge c)=v\wedge j_n(c)$, because $j_n$ preserves meets and $j_ni_n=\mathrm{id}$. In the same way $j_n(i_n(v)\vee c)=v\vee j_n(c)$. The last statement is evaluation at $\bot_0$. ∎

**Lemma H.** Let $b_n(k)$ be defined as in Theorem 3(1), that is, $b_{n+1}(k)=\mu_{b_n(k)}$ for $k\le2^n$ and $b_{n+1}(k)=\nu_{b_n(k-2^n)}$ for $k\ge2^n$.

1. The two clauses agree at $k=2^n$, where both give $\mathrm{id}$. Moreover $b_n(0)=\bot_n$ and $b_n(2^n)=\top_n$.
2. $b_n(0) < b_n(1) < \dots < b_n(2^n)$.
3. $j_n(b_{n+1}(k))=b_n(\lfloor k/2\rfloor)$.
4. $b_{n+1}(k)$ takes the value $b_n(\min(l,k))$ at $b_n(l)$ if $k\le2^n$, and the value $b_n(\max(l,k-2^n))$ if $k\ge2^n$.

*Proof.* (1) By induction, with Lemma G(2). (2) By induction, with Lemma G(1): each half is strictly increasing, and the halves meet at $k=2^n$. (4) follows from (2).

(3) For $n=0$ the three values of $j_0(b_1(k))$ are $j_0(\mu_{\bot_0})=\bot_0$, $j_0(\mathrm{id})=\bot_0$ and $j_0(\nu_{\top_0})=\top_0$, as required. Suppose the statement holds for $n$. For $k\le2^{n+1}$,

$$
j_{n+1}(b_{n+2}(k))=\mu_{j_n(b_{n+1}(k))}=\mu_{b_n(\lfloor k/2\rfloor)}=b_{n+1}(\lfloor k/2\rfloor).
$$

For $k\ge2^{n+1}$ the same computation with $\nu$ applies, because $\lfloor(k-2^{n+1})/2\rfloor=\lfloor k/2\rfloor-2^n$. ∎

*Proof of Theorem 3.* *Existence and part 1.* Since $\lfloor\lfloor2^{n+1}r\rfloor/2\rfloor=\lfloor2^nr\rfloor$, Lemma H(3) shows that $x_r=(b_n(\lfloor2^nr\rfloor))_n$ lies in $D_\infty$. Its level 0 is $b_0(\lfloor r\rfloor)$, which is $\top_0$ for $r=1$ and $\bot_0$ for $r < 1$. We check (1) with Lemma F(3).

- Let $r\le\frac12$. Then $k=\lfloor2^{n+1}r\rfloor\le2^n$ and $\pi_{n+1}(M(x_{2r}))=\mu_{b_n(k)}=b_{n+1}(k)=\pi_{n+1}(x_r)$. The level 0 of both sides is $\bot_0$.
- Let $r\ge\frac12$. Then $\lfloor2^n(2r-1)\rfloor=k-2^n$ with $k=\lfloor2^{n+1}r\rfloor\ge2^n$, and $\pi_{n+1}(J(x_{2r-1}))=\nu_{b_n(k-2^n)}=b_{n+1}(k)=\pi_{n+1}(x_r)$. The level 0 of $J(x_{2r-1})$ is $b_0(\lfloor2r-1\rfloor)$, which is $\top_0$ exactly for $r=1$.

*Uniqueness.* Let $(y_r)$ be a family with the required properties. We show $\pi_n(y_r)=\pi_n(x_r)$ for all $r$ by induction on $n$. For $n=0$ the levels are prescribed. If the statement holds for $n$ and $r\le\frac12$, then $\pi_{n+1}(y_r)=\mu_{\pi_n(y_{2r})}=\mu_{\pi_n(x_{2r})}=\pi_{n+1}(x_r)$. For $r\ge\frac12$ use $\nu$ and $2r-1$.

*Parts 2, 3, 4.* Part 2 holds because $b_n$ is injective. By Lemma H(1), $x_0=\bot$ and $x_1=\top$, and $x_{1/2}=M(x_1)=M(\top)=I$. If $r < s$, then $\lfloor2^nr\rfloor\le\lfloor2^ns\rfloor$ for all $n$, with strict inequality as soon as $2^n(s-r)\ge1$. So $x_r < x_s$.

*Parts 5, 6.* The proofs of the median law and of the statement about values at $\bot$ and $\top$ in Theorem 6(4) use only (1), the fact that the $x_r$ form a chain, and the injectivity of $r\mapsto x_r$. So they apply to all $r,s\in[0,1]$. ∎

*The median law on the levels.* By Lemma F(3), $\pi_n(x_r\cdot x_s)=\pi_{n+1}(x_r)\bigl(\pi_n(x_s)\bigr)$. With Lemma H(4) the median law therefore says that

$$
\lfloor2^n\operatorname{med}(2r-1,s,2r)\rfloor=\begin{cases}\min(\lfloor2^ns\rfloor,\lfloor2^{n+1}r\rfloor)&(r\le\frac12),\\ \max(\lfloor2^ns\rfloor,\lfloor2^{n+1}r\rfloor-2^n)&(r\ge\frac12).\end{cases}
$$

## 9. Proof of Theorem 4

(1) Since $\lfloor N_{n+1}(\omega)/2\rfloor=N_n(\omega)$, Lemma H(3) gives $X_\omega\in D_\infty$. The level 0 is $b_0(0)=\bot_0$. We have $N_n(\omega)\le2^n-1$, $N_{n+1}(0\omega)=N_n(\omega)$ and $N_{n+1}(1\omega)=2^n+N_n(\omega)$. With Lemma F(3) this gives $\pi_{n+1}(M(X_\omega))=\mu_{b_n(N_n(\omega))}=b_{n+1}(N_{n+1}(0\omega))$ and $\pi_{n+1}(J(X_\omega))=\nu_{b_n(N_n(\omega))}=b_{n+1}(N_{n+1}(1\omega))$. At level 0 all elements are $\bot_0$. Uniqueness follows by induction on the level, as in Theorem 3. If $\omega$ is the binary expansion of $r < 1$ that does not end in $111\dots$, then $N_n(\omega)=\lfloor2^nr\rfloor$, so $X_\omega=x_r$.

(2) *Embedding.* If $\omega\le\eta$ in the lexicographic order, then $N_n(\omega)\le N_n(\eta)$ for all $n$. If moreover $\omega\ne\eta$ and $i$ is the first position where they differ, then $N_i(\omega) < N_i(\eta)$. So $\omega\mapsto X_\omega$ is monotone and injective on a chain, and hence an order embedding.

*Joins.* Let $E$ be a nonempty set of sequences and $p_n=\max_{\omega\in E}N_n(\omega)$. The map $t\mapsto\lfloor t/2\rfloor$ is monotone, so $\lfloor p_{n+1}/2\rfloor=p_n$. Hence there is exactly one sequence $\sigma$ with $N_n(\sigma)=p_n$ for all $n$. It is an upper bound of $E$: if $\omega\in E$ and $\omega>\sigma$, then $N_i(\omega)>p_i$ at the first position $i$ where they differ, a contradiction. Every upper bound $\tau$ of $E$ has $N_n(\tau)\ge p_n$ for all $n$, so $\tau\ge\sigma$. So $\sigma$ is the join of $E$. The join of the $X_\omega$ in $D_\infty$ is formed componentwise. Its level $n$ is the join of elements of the finite chain $b_n$, namely $b_n(p_n)$. So it is $X_\sigma$. The empty join corresponds to $000\dots$, and $X_{000\dots}=\bot$.

*Meets.* For nonempty $E$ the same argument with minima applies.

*The set $C$.* Joins and meets in $D_\infty$ of subsets of $\lbrace X_\omega\rbrace$ lie in $C$ by what was shown, where the empty meet is $\top$. If a subset contains $\top$, its join is $\top$, and $\top$ can be omitted when its meet is formed. All $X_\omega$ are different from $\top$, because their level 0 is $\bot_0$. The map $\omega\mapsto\sum_i2\omega_i3^{-i}$ is an order isomorphism from the sequences onto the Cantor set.

(3) The level $n$ of $\bigvee_{t < r}x_t$ is $b_n(m)$ with $m=\max_{t < r}\lfloor2^nt\rfloor=\lceil2^nr\rceil-1$. If $r$ is not dyadic, then $2^nr$ is not an integer and $m=\lfloor2^nr\rfloor$. So $x_{r-}=x_r$.

Let $r=k/2^m$ with $k$ odd, or $r=1$ with $k=1$, $m=0$. The expansion $\omega$ of $r$ that ends in $111\dots$ consists of the $m$ digits of $k-1$ followed by ones. For $n\ge m$ we get $N_n(\omega)=(k-1)2^{n-m}+2^{n-m}-1=2^nr-1$. For $n < m$ we get $N_n(\omega)=\lfloor(k-1)/2^{m-n}\rfloor=\lceil k/2^{m-n}\rceil-1$. In both cases $N_n(\omega)=\lceil2^nr\rceil-1$, so $x_{r-}=X_\omega$. For $n\ge m$ the level $n$ of $x_r$ is $b_n(2^nr)$, so $x_{r-}\ne x_r$.

For $r < 1$ the level $n$ of $\bigwedge_{t>r}x_t$ is $b_n(\min_{t>r}\lfloor2^nt\rfloor)=b_n(\lfloor2^nr\rfloor)$. So this meet is $x_r$. A sequence that does not end in $111\dots$ is the expansion of a number $r\in[0,1)$, and a sequence that ends in $111\dots$ is the expansion of a dyadic $r\in(0,1]$. Together with $x_1=\top$ this gives the description of $C$.

(4) The formulas are part 1 and the definition of $M$ and $J$. For $z\in C$ the elements $z\wedge X_\omega$ and $z\vee X_\omega$ lie in the chain $C$. We have $0\omega\le\omega\le1\omega$: compare $0\omega$ and $\omega$ at the first digit 1 of $\omega$, and $\omega$ and $1\omega$ at the first digit 0 of $\omega$. If there is no such digit, the two sequences are equal. So $X_{0\omega}\cdot X_{0\omega}=X_{0\omega}\wedge X_\omega=X_{0\omega}$ and $X_{1\omega}\cdot X_{1\omega}=X_{1\omega}\vee X_\omega=X_{1\omega}$. The values at $\bot$ and $\top$ are $(\bot,X_\omega)$ for $X_{0\omega}$, $(X_\omega,\top)$ for $X_{1\omega}$ and $(\top,\top)$ for $\top$. These pairs are pairwise different, because $X_\omega\ne\top$ and $\omega\mapsto X_\omega$ is injective.

(5) There are $2^{\aleph_0}$ sequences. If $D_0$ is finite, then all $D_n$ are finite, and $D_\infty\subseteq\prod_nD_n$ has at most $2^{\aleph_0}$ elements. ∎

## 10. Proof of Theorem 5

Parts 1 and 3 were proved in Section 6, where Theorem 6(5) gives $K\notin S$ for $D_\infty$. If all elements of a closed set $A$ are solutions and $k\in A$ acts as $K$ on $A$, then $kk=k$, and $A$ has one element.

(2) By Lemma F(4), $\varepsilon_0(d)\cdot\varepsilon_0(d')=\varepsilon_0(d)$. So the set is closed, all its elements are solutions, and different elements act differently. Conversely, let $a\cdot y=a$ for all $y$. Then $a$ represents the constant map $\mathrm{const}_a$, and by formula (2) in Lemma E its level $n+1$ is the constant map with the value $\pi_n(a)$, for every $n$. So the level 0 of $a$ determines all levels. The element $\varepsilon_0(\pi_0(a))$ has the same property by Lemma F(4), and the same level 0. Hence $a=\varepsilon_0(\pi_0(a))$.

(4) The products are $II=I$, $Iu=u$, $uI=I$ and $uu=I$. We have $u\ne I$, because $u\bot=I\ne\bot=I\bot$. So $uu\ne u$. The element $I$ does not act as $K$, because $IuI=uI=I\ne u$. The element $u$ does not act as $K$, because $uIu=Iu=u\ne I$. Finally $K\bot=\widehat{\mathrm{const}_\bot}=\bot$ and $u\bot=I$, so $K\ne u$. And $KI=u$ and $II=I$, so $K\ne I$. ∎

## 11. Proof of Theorem 7

(1) The interval is a complete chain. The map $\operatorname{med}(2x-1,y,2x)$ is monotone in $x$ and in $y$, it takes values in $[0,1]$ for $x,y\in[0,1]$, and it equals $0$ for $x=0$ and $1$ for $x=1$. Further $\operatorname{med}(c-1,y,c)=\min(y,c)$, $\operatorname{med}(c,y,1+c)=\max(y,c)$ and $\operatorname{med}(0,y,1)=y$, and $c/2\le\frac12\le(1+c)/2$. Rule (R4) is immediate. Every $x\in[0,1]$ lies between $2x-1$ and $2x$, so $x\cdot x=x$ and $S=L$. Then $S$ is closed under all operations, and the identity map is an injective map $h:L\to S$ with $h(xy)=h(x)h(y)$.

(2) Use the notation of Section 6 and let $c=\lbrace\langle n,m\rangle:e_n=\lbrace m\rbrace\rbrace$. Then $c\cdot y=\lbrace m:\lbrace m\rbrace\subseteq y\rbrace=y$ for all $y$, so $y\cap c\subseteq c\cdot y$. Now $M(c)=\lbrace\langle n,m\rangle:m\in e_n\text{ and }m\in c\rbrace$. Since $e_1=\lbrace0\rbrace$, the number $1=\langle1,0\rangle$ lies in $c$. Since $e_3=\lbrace0,1\rbrace$, the number $11=\langle3,1\rangle$ lies in $M(c)$ and not in $c$. So $M(c)\not\le c$, and $M(c)\notin S$ by Theorem 6(2). ∎

The reason is that different elements of $P\omega$ can define the same function. The step from "for all $y$" to an inequality between elements needs Lemma E.

## 12. What this says about Section 38.1

The two statements of the section are correct. The elements it names, the identity and the points of $D_0$, are not all solutions. For $D_0=\lbrace\bot_0,\top_0\rbrace$ they are the three elements $\bot$, $I$ and $\top$, while there are $2^{\aleph_0}$ solutions, as many as there are elements. The section's argument that not every element is a solution uses $K$ alone. Theorem 5 makes this precise: the argument excludes $K$, and structures of continuum size without $K$ can satisfy the equation everywhere, but leaving out $K$ is not enough.

These are statements about the lattice $D_\infty$ with the standard maps $i_0(d)=\mathrm{const}_d$ and $j_0(f)=f(\bot)$. They say nothing about the reading of $\psi$ as a universe or an observer, which is an interpretation.

## 13. Literature and what is new

1. D. S. Scott, *Continuous lattices*, in: Toposes, Algebraic Geometry and Logic, Lecture Notes in Mathematics 274, Springer, 1972, 97–136, [doi:10.1007/BFb0073967](https://doi.org/10.1007/BFb0073967). Continuous lattices, the construction of $D_\infty$, and Theorem 4.4, which is Lemma E for continuous lattices.
2. D. S. Scott, *Data types as lattices*, SIAM J. Comput. 5 (1976), 522–587, [doi:10.1137/0205037](https://doi.org/10.1137/0205037). The graph model $P\omega$. The retracts studied there satisfy $a\circ a=a$, which is a different equation from $a(a)=a$.
3. A. Tarski, *A lattice-theoretical fixpoint theorem and its applications*, Pacific J. Math. 5 (1955), 285–309, [doi:10.2140/pjm.1955.5.285](https://doi.org/10.2140/pjm.1955.5.285). The fixed points of a monotone map on a complete lattice form a complete lattice.
4. H. P. Barendregt, *The Lambda Calculus: Its Syntax and Semantics*, revised edition, Studies in Logic and the Foundations of Mathematics 103, North-Holland, 1984. Chapter 18 constructs $P\omega$ and $D_\infty$.
5. L. W. Ericson, *A Lean 4 formalization of Scott's Continuous Lattices (1972)*, [arXiv:2606.30782](https://arxiv.org/abs/2606.30782), and T. de Jong, *Domain theory in univalent foundations I: Directed complete posets and Scott's $D_\infty$*, [arXiv:2407.06952](https://arxiv.org/abs/2407.06952), with a formalization in Agda. Both contain the construction of $D_\infty$ and the isomorphism with its function space.

Lemmas A to F are standard. They are proved here so that the note can be read on its own and because the proofs need only meet-continuity of $D_0$. That a structure with $K$ and at least two elements is infinite, and that $K$ is not a solution in it, is well known. The second fact is also in Section 38.1, together with the solutions $I$ and $\varepsilon_0(d)$ and the description of the points of $D_0$ in Theorem 5(2). Theorem 1(1) is Tarski's theorem applied to $x\mapsto x(x)$, and Theorems 1(2), 1(3) and 2 follow from it and from Lemma E in a few lines.

We found no earlier statement of the following: the chain $x_r$ with its median law and its completion $C$ (Theorems 3 and 4), the examples that show that $S$ is not a sublattice and not closed under application (Theorem 1(4)), and the separation in Theorems 6 and 7. All proofs are elementary. The search was limited, and no priority is claimed. The results of this note are written proofs. They have not been checked in a proof assistant.

**Not settled here.**

- The order type of $S$. Theorems 1, 2 and 4 show that it is a complete lattice with directed joins as in $D_\infty$, that it is not a sublattice, that it has $D_\infty$ as a retract, and that it contains the complete chain $C$.
- The largest size of an extensional structure of solutions for infinite $D_0$. By Theorems 4 and 5(2) it is at least the larger one of $2^{\aleph_0}$ and $\lvert D_0\rvert$, and it is at most $\lvert D_\infty\rvert$. By Zorn's lemma there are maximal structures of this kind. They are not classified.
- Other reflexive domains, and $D_\infty$ built from another first pair $i_0,j_0$. Theorem 6 applies whenever (R1) to (R4) hold. The completion in Theorem 4 uses the levels of $D_\infty$.

## 14. Finite checks

The proofs above do not use a computer. The program tests the finite statements on which they rest. All arithmetic is exact. The program needs only the Python standard library and reads no files. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch38-structure-theorems/self-applied-fixed-points-in-scott-d-infinity.py
```

It prints one line per check and ends with `278 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 10 seconds of processor time and 100 MB of memory.

A finite lattice is continuous, and the Scott-continuous maps between finite lattices are the monotone maps. So the first levels of $D_\infty$ can be listed.

| Statement | Range checked |
| --- | --- |
| Lemmas B and C | $D_0$ to $D_3$ for the two-element lattice (2, 3, 10 and 120549 elements), $D_0$ to $D_2$ for the three-element chain (3, 10 and 120549), and $D_0$, $D_1$ for three lattices that are not chains: the product $2\times2$ of two two-element chains (`B2` in the output), the pentagon $N_5$ and the diamond $M_3$ with three atoms (with 36, 136 and 178 elements in $D_1$). Joins and meets under $j_n$ for all pairs, and for 20000 fixed random pairs where the source has 120549 elements |
| Lemma E, first step | $i_n(j_{n+1}(x)(j_n(y)))\le x(y)$ for all $x\in D_{n+2}$, $y\in D_{n+1}$ in these towers, up to 1205490 pairs |
| Lemmas F(4), G and H | That the levels of $\varepsilon_0(d)$ are constant maps, for all $d\in D_0$. Lemma G(3) for all elements $c$ of all listed levels, Lemma G(1) for all pairs on the levels below the last. The chains $b_n$ for $n\le4$ (two-element $D_0$), $n\le3$ (three-element chain) and $n\le2$ (the others), with endpoints, middle point, strict increase, compatibility with $j_n$ and the values in Lemma H(4) |
| Theorems 3(6) and 6(4) | The median operation on $\lbrace0,\dots,2^n\rbrace$: $k\cdot k=k$ and separation by the values at the two ends for $n\le12$, closure and the formulas with minimum and maximum for all pairs for $n\le10$, the copy $\psi_{x_r}=x_{(1+r)/4}$ for $2\le n\le8$, and the two examples on order and brackets in Section 4 |
| Theorem 3(5) on the levels | The floor identity at the end of Section 8 for 208152 triples $(r,s,n)$ with rational $r,s$ and $n\le8$ |
| Theorem 4 | The digits of the expansion ending in $111\dots$ for all dyadic $r$ of order at most 8, the inequalities $0\omega\le\omega\le1\omega$ for all words of 12 digits, and joins and meets of 2000 fixed random sets of such words |
| Theorem 5 | All 19683 operations on three elements and all smaller ones for part 3, and the table of $\lbrace I,u\rbrace$ for part 4 |
| Theorem 7 | (R1) to (R4) and $x\cdot x=x$ in the median model on a grid of rational points. In $P\omega$ the equation $c\cdot y=y$ for all subsets $y$ of $\lbrace0,\dots,5\rbrace$, and the number 11 |

Several checks are negative controls. For example, the meet formula fails on the upper half of the chain, one of the two values at $\bot$ and $\top$ alone does not separate the elements, and the compatibility with $j_0$ fails if $j_0(f)=f(\bot)$ is replaced by $f(\top)$.

The checks do not cover $D_\infty$ itself, which is infinite. In particular the uniqueness statements, the examples in Theorem 1(4), the embedding in Theorem 2 and all cardinalities rest on the proofs alone, and so do all statements for infinite $D_0$.
