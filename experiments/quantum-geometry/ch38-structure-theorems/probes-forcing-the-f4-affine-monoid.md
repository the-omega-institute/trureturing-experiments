# Probe pairs that force the affine maps over the field with four elements

A cube of 64 cells has three axes with four positions each. The cell at the positions $x_1,x_2,x_3\in\lbrace0,1,2,3\rbrace$ has the number $x_1+4x_2+16x_3$, so 0, 21, 42 and 63 are the four cells on the main diagonal. Chapter 38 of *Geometric Intuition for Quantum Computing* selects 4096 self-maps of this cube by a rule: on every axis the map is affine over the field with four elements. It then shows that the images of two probe cells, 0 and 21, determine the map. This note reverses the question. Take any set of axis-wise maps that is closed under composition, and suppose that for certain pairs of cells the two images can be prescribed freely and then determine the map. Which pairs leave only the 4096 maps of the book? If all pairs of cells that differ on every axis have this property, the set is the one of the book. No field, no addition, no identity map and no invertible map has to be assumed. Far fewer pairs are enough. For four positions per axis and any number of axes, a simple condition decides which sets of pairs suffice, and it only compares two axes at a time. For the cube, the five pairs (0, 21), (0, 63), (22, 63), (25, 63), (37, 63) suffice, and four pairs never do. For $n\ge3$ axes the least number of pairs exceeds $\log_2n$ by at least 3 and by less than $\frac12\log_2\log_2n+6$. The pair (0, 21) alone is not enough, because arithmetic modulo 4 gives a second closed set of 4096 maps with the same property. Even all six pairs among the four diagonal cells 0, 21, 42, 63 are not enough. For other alphabets the same argument leads to the near-fields of Dickson and Zassenhaus.

## 1. The question

[Section 38.58.1.1](https://github.com/the-omega-institute/trureturing-books/blob/e22ddf536be1e19489a086063aa8823e2acd1623/books/quantum-geometry/en/ch38-s58-closed-4096-transformation-monoid-and-data-operation-homoiconicity.md#sec-ch38-58-1-1) of the book notes that maps which act on each axis separately number $(4^4)^3=2^{24}$. It introduces affine maps over $\mathbb F_4$ on each axis as a selection rule, marked there as a modelling choice. This leaves $16^3=4096$ maps, one for each 12-bit word, and they are closed under composition. [Section 38.58.1.3](https://github.com/the-omega-institute/trureturing-books/blob/e22ddf536be1e19489a086063aa8823e2acd1623/books/quantum-geometry/en/ch38-s58-closed-4096-transformation-monoid-and-data-operation-homoiconicity.md#sec-ch38-58-1-3) shows that a word can be read back from the images of the cells 0 and 21. This is a statement about the family once it has been chosen. Four questions follow.

1. Is the field a separate choice, or does the free choice of two images force it?
2. Is the property of the single pair (0, 21) enough for this?
3. If not, which pairs are enough, and how many are needed?
4. What happens for alphabets with other than four letters?

## 2. Definitions

**Maps and cells.** Let $X$ be a set with at least two elements, finite or infinite, and let $n\ge1$. A *cell* is an element $x=(x_1,\dots,x_n)$ of $X^n$. An *axis-wise map* is a tuple $H=(H_1,\dots,H_n)$ of arbitrary maps $H_i:X\to X$. It acts by $H(x)=(H_1(x_1),\dots,H_n(x_n))$, and $(H\circ G)_i=H_i\circ G_i$. A set $M$ of axis-wise maps is *closed* if $H\circ G\in M$ for all $H,G\in M$. Nothing else is assumed. In particular a closed set need not contain the identity. The set of constant maps $X\to X$ is called $C$.

**Reading.** A pair of cells $(x,y)$ *reads* $M$ if

$$
\mathrm{ev}_{x,y}:M\to X^n\times X^n,\qquad H\mapsto(H(x),H(y))
$$

is a bijection. In words, the images of $x$ and $y$ can be prescribed freely, and they determine the element of $M$. The order of $x$ and $y$ does not matter. If $X$ has $q$ elements and some pair reads $M$, then $M$ has $q^{2n}$ elements.

Two cells are *all-different*, written $x\perp y$, if $x_i\ne y_i$ for every $i$. If $x_i=y_i$ for some $i$, then $H_i(x_i)=H_i(y_i)$ for every $H$, so the pair reads no set at all. For this reason only all-different pairs are considered.

**Forcing.** A set $\Pi$ of all-different pairs *forces* if every closed set that is read by all pairs of $\Pi$ is also read by every other all-different pair. It *forces with the identity* if this holds for the closed sets that contain the identity. For $\lvert X\rvert=3$ and $\lvert X\rvert=4$ there is only one closed set that is read by every all-different pair (Theorems 1 and 3). In these cases forcing means that $\Pi$ leaves only this set.

**Groups and near-fields.** A group $G$ of permutations of $X$ is *sharply 2-transitive* if for all $x\ne y$ and $u\ne v$ in $X$ exactly one $g\in G$ has $g(x)=u$ and $g(y)=v$. A *near-field* is a set $X$ with operations $+$ and $\cdot$ such that $(X,+)$ is an abelian group with zero element $0$, the elements different from $0$ form a group under multiplication, $a\cdot(x+y)=a\cdot x+a\cdot y$, and $0\cdot x=x\cdot0=0$. Every field is a near-field.

**The family of the book.** Let $X=\lbrace0,1,2,3\rbrace$, where the digits $0,1,2,3$ stand for the elements $0,1,\omega,\omega^2$ of $\mathbb F_4$. Addition is then bitwise XOR. Let $n=3$. A cell $x$ is coded by the number $x_1+4x_2+16x_3$ in $\lbrace0,\dots,63\rbrace$. The cells $(k,k,k)$ have the codes $0,21,42,63$. Let $\mathcal M_{4096}$ be the set of all maps $x_i\mapsto a_ix_i+b_i$ with $a,b\in\mathbb F_4^3$.

**Pairs on one axis.** For $n=1$ a pair is a set of two elements of $X$. A set of pairs is a graph with vertex set $X$. For four vertices $a,b,c,d$ the following graphs occur.

```text
  star at d        triangle          4-cycle           paw

  a   b   c        a --- b           a --- b          a --- b
   \  |  /          \   /            |     |           \   /
    \ | /            \ /             |     |            \ /
      d               c     d        d --- c             c --- d
```

A paw consists of the three edges of a triangle and one edge to the fourth point.

## 3. Results

**Theorem 1 (all pairs).** Let $X$ be any set with at least two elements, let $n\ge1$, and let $M$ be a closed set of axis-wise maps of $X^n$. The following are equivalent.

1. Every all-different pair of cells reads $M$.
2. $M=\prod_{i=1}^n(C\cup G_i)$ with sharply 2-transitive groups $G_i$ of permutations of $X$.

The groups are determined by $M$. If $M_i$ is the set of all $i$-th components of elements of $M$, then $G_i=M_i\setminus C$.

**Theorem 2 (one axis).** Let $M$ be a closed set of maps $X\to X$. Every pair of different elements reads $M$ if and only if $M=C\cup G$ for a sharply 2-transitive group $G$.

**Theorem 3 (finite alphabets).** Let $X$ have $q\ge2$ elements and let $s(q)$ be the number of sharply 2-transitive groups of permutations of $X$.

- (a) Let $G$ be such a group. Then $q=p^m$ for a prime $p$. For any two different elements, called $0$ and $1$, there is a near-field structure on $X$ with zero $0$ and unit $1$ such that $G$ consists of the maps $x\mapsto b+a\cdot x$ with $a\ne0$. Then $C\cup G$ consists of all maps $x\mapsto b+a\cdot x$.
- (b) $s(q)\ge1$ if $q$ is a prime power, and $s(q)=0$ otherwise.
- (c) $s(2)=s(3)=s(4)=1$. The groups are the full symmetric groups for $q=2,3$ and the alternating group $A_4$ for $q=4$.
- (d) $s(q)\ge2$ for every prime power $q\ge5$.
- (e) $s(p)=(p-2)!$ for every prime $p$. In particular $s(5)=6$ and $s(7)=120$.

By Theorem 1 there are exactly $s(q)^n$ closed sets of axis-wise maps of $X^n$ that are read by every all-different pair. This number is 1 exactly for $q=2,3,4$.

**Corollary 4 (four letters).** Let $X$ have four elements and let $M$ be a closed set of axis-wise maps of $X^n$ that is read by every all-different pair. Then $M=(A_4\cup C)^n$. For every choice of bijections $\lambda_i:X\to\mathbb F_4$ this is the set of all maps that are affine over $\mathbb F_4$ on each axis. For $n=3$ and the coding of the book, $M=\mathcal M_{4096}$.

So the multiplication table, the 12 invertible maps per axis and the number 4096 are consequences of closure and of the free choice of two images. It also follows that the family does not depend on the labels of the four positions.

**Theorem 5 (pairs through one cell).** Let $X$ have at least three elements, and let $M$ be a closed set that contains the identity. Suppose that for some cell $x_0$ every pair $(x_0,y)$ with $y\perp x_0$ reads $M$. Then every all-different pair reads $M$, so $M$ has the form of Theorem 1.

For the book this means that the 27 pairs $(0,y)$ with $y\in\lbrace1,2,3\rbrace^3$ together with $\mathrm{id}\in M$ leave only $\mathcal M_{4096}$. The identity cannot be omitted. For $\lvert X\rvert=4$ let $W$ be the set of the 16 maps $f$ with $f(1)=f(2)=f(3)$. Then $W\times(A_4\cup C)^{n-1}$ is closed, is read by all these pairs and is not $(A_4\cup C)^n$. Corollary 13 gives much smaller sets of pairs for four letters. Theorem 5 and Corollary 7 also cover other alphabets, including infinite ones.

**Proposition 6 (when the identity is automatic).** Let $\Pi$ be a set of pairs that read a closed set $M$. Suppose that for every axis $i$ and any two different elements $z,w$ of $X$ some $(x,y)\in\Pi$ has $\lbrace x_i,y_i\rbrace=\lbrace z,w\rbrace$. Then $\mathrm{id}\in M$.

**Corollary 7 (no identity assumed).** Let $X$ have at least three elements, let $0\in X$, and let $d_k=(k,\dots,k)$. The pairs $(d_0,y)$ with $y\perp d_0$ and the pairs $(d_k,d_l)$ with $k,l\ne0$ and $k\ne l$ together force.

For four letters these are $3^n+3$ pairs. For the book they are the 27 pairs $(0,y)$ and the three pairs $(21,42)$, $(42,63)$, $(21,63)$.

**Theorem 8 (one axis, complete answer).** Let $n=1$.

- (a) Let $\lvert X\rvert=4$. A set $P$ of pairs forces with the identity if and only if $P$ contains a star. The least number of pairs is 3.
- (b) Let $\lvert X\rvert=4$. A set $P$ of pairs forces if and only if $P$ contains a paw. Equivalently, $P$ has at least five pairs, or it has four pairs and is not a 4-cycle. The least number is 4, and the minimal forcing sets are the 12 paws.
- (c) Let $\lvert X\rvert=3$. Only the set of all three pairs forces. With the identity, any two pairs force and a single pair does not.

**Proposition 9 (arithmetic modulo 4).** The maps $x_i\mapsto a_ix_i+b_i\bmod4$ on three axes form a closed set $Z$ of 4096 maps that contains the identity and differs from $\mathcal M_{4096}$. An all-different pair $(x,y)$ reads $Z$ if and only if $x_i-y_i$ is odd for every $i$. There are 512 such ordered pairs, and $(0,21)$ is one of them. Among the pairs of diagonal cells, $(0,21)$, $(0,63)$, $(21,42)$ and $(42,63)$ read $Z$, and $(0,42)$ and $(21,63)$ do not.

**Proposition 10 (every axis must force).** Let $\lvert X\rvert=4$ and let $\Pi$ be a set of all-different pairs on $X^n$. If $\Pi$ forces, then for every axis $i$ the set of pairs $\lbrace x_i,y_i\rbrace$, $(x,y)\in\Pi$, contains a paw. If $\Pi$ forces with the identity, each of these sets contains a star.

For $n\ge2$ the condition is not sufficient, not even if on every axis all six pairs occur. This is shown by the next theorem. Let $\lvert X\rvert=4$ and let $Q$ be the set of the three partitions of $X$ into two sets of two elements. Every set $e$ of two elements is a block of exactly one element of $Q$, which is called $\mathrm{cls}(e)$. Let $\mathcal E$ be the set of maps $f:X\to X$ for which all nonempty sets $f^{-1}(z)$ have the same size. For $f\in\mathcal E$ define a map $\theta(f)$ of the set $Q\cup\lbrace\ast\rbrace$ into itself by $\theta(f)(\ast)=\ast$ and, for $\lambda\in Q$ with a block $e$,

```math
\theta(f)(\lambda)=\begin{cases}\mathrm{cls}(f(e))&\text{if }f(e)\text{ has two elements},\\ \ast&\text{if }f(e)\text{ has one element}.\end{cases}
```

Section 8 shows that this does not depend on the choice of the block. For a permutation $\tau$ of $Q$, extended by $\tau(\ast)=\ast$, let

$$
M^{(\tau)}=\lbrace(f,g)\in\mathcal E\times\mathcal E:\theta(g)=\tau\theta(f)\tau^{-1}\rbrace. \tag{1}
$$

**Theorem 11 (a family on two axes).** Let $\lvert X\rvert=4$ and let $\tau$ be a permutation of $Q$.

1. $M^{(\tau)}$ is closed and contains the identity. It has 256 elements, namely 96 pairs of permutations, 144 pairs of maps whose images have two elements, and the 16 constant maps. It is not a product of two sets of maps $X\to X$. In particular it is not $(A_4\cup C)^2$.
2. An all-different pair $(x,y)$ of cells of $X^2$ reads $M^{(\tau)}$ if and only if $\mathrm{cls}\lbrace x_2,y_2\rbrace\ne\tau(\mathrm{cls}\lbrace x_1,y_1\rbrace)$.
3. All six pairs of diagonal cells $(k,k)$, $(l,l)$ read $M^{(\tau)}$ if and only if $\tau$ is a 3-cycle. So for a 3-cycle $\sigma$ and $n\ge2$ the set $M^{(\sigma)}\times(A_4\cup C)^{n-2}$ is closed, contains the identity and is read by every pair of different cells $(k,\dots,k)$ and $(l,\dots,l)$, but it is not $(A_4\cup C)^n$.
4. For permutations $p_1,p_2$ of $X$ the set of all $(p_1fp_1^{-1},p_2gp_2^{-1})$ with $(f,g)\in M^{(\tau)}$ is $M^{(\tau')}$ with $\tau'=\pi(p_2)\tau\pi(p_1)^{-1}$. Here $\pi(p)$ is the permutation of $Q$ induced by $p$. So the six sets arise from each other by relabelling the axes.

For $n=3$ part 3 says that the six pairs among $0,21,42,63$ do not force $\mathcal M_{4096}$, even with the identity.

**Theorem 12 (which pairs force).** Let $\Pi$ be a set of all-different pairs on $X^n$. For an axis $i$ let $\Pi_i$ be the set of all $\lbrace x_i,y_i\rbrace$ with $(x,y)\in\Pi$. For $\lvert X\rvert=4$ consider the following condition.

- (T) For every two axes $i\ne j$ and every permutation $\tau$ of $Q$ there is $(x,y)\in\Pi$ with $\mathrm{cls}\lbrace x_j,y_j\rbrace=\tau(\mathrm{cls}\lbrace x_i,y_i\rbrace)$.

Then the following holds.

- (a) Let $\lvert X\rvert=4$. $\Pi$ forces with the identity if and only if every $\Pi_i$ contains a star and (T) holds.
- (b) Let $\lvert X\rvert=4$. $\Pi$ forces if and only if every $\Pi_i$ contains a paw and (T) holds.
- (c) Let $\lvert X\rvert=3$. $\Pi$ forces with the identity if and only if every $\Pi_i$ has at least two elements. $\Pi$ forces if and only if every $\Pi_i$ has all three elements.

For $n=1$ the condition (T) is empty and this is Theorem 8. For $n\ge2$ the criterion concerns only two axes at a time. So a set of pairs forces on $n$ axes if and only if its projections to every two axes force. For three letters two pairs are enough for every $n$ if the identity is assumed, and three pairs if nothing is assumed. For two letters every single all-different pair forces, because a closed set that it reads has $4^n$ elements and there are only $4^n$ axis-wise maps.

For $X=\lbrace0,1,2,3\rbrace$ we number the elements of $Q$ by the letter that they put together with $0$. The class $1$ is $\lbrace\lbrace0,1\rbrace,\lbrace2,3\rbrace\rbrace$, the class $2$ is $\lbrace\lbrace0,2\rbrace,\lbrace1,3\rbrace\rbrace$, and the class $3$ is $\lbrace\lbrace0,3\rbrace,\lbrace1,2\rbrace\rbrace$. Then $\mathrm{cls}\lbrace a,b\rbrace=a\oplus b$, where $\oplus$ is bitwise XOR. So (T) can be read off from the digits of $x\oplus y$ for $(x,y)\in\Pi$.

**Corollary 13 (least numbers for four letters).** Let $\lvert X\rvert=4$. Let $N(n)$ be the least number of pairs of a set that forces with the identity on $n$ axes, and let $N'(n)$ be the least number of pairs of a set that forces. Two maps $r,s:\lbrace1,\dots,K\rbrace\to Q$ are called *compatible* if for every permutation $\tau$ of $Q$ some $k$ has $s(k)=\tau(r(k))$.

- (a) $N(n)$ is the least $K$ for which there are $n$ pairwise compatible maps $\lbrace1,\dots,K\rbrace\to Q$ that are all surjective. Moreover $N'(1)=4$, and $N'(n)=N(n)$ for $n\ge2$.
- (b) $N(1)=3$ and $N(2)=N(3)=N(4)=5$.
- (c) $N(n)\ge2+\log_2(n+1)$ for every $n$, and $N(n)\ge3+\log_2n$ for every $n\ne17$. If $K\ge5$ and $n\le\binom{K-2}{\lfloor(K-1)/2\rfloor-1}$, then $N(n)\le K$. Hence $N(n)\lt\log_2n+\frac12\log_2\log_2n+6$ for $n\ge3$, and $N(n)/\log_2n$ tends to 1.
- (d) Let $n=3$ with the coding of the book. The five pairs $(0,21)$, $(0,63)$, $(22,63)$, $(25,63)$, $(37,63)$ force, so $\mathcal M_{4096}$ is the only closed set that they read. The five pairs $(0,21)$, $(0,42)$, $(0,63)$, $(0,54)$, $(0,57)$ force with the identity.

The following table collects the least numbers of pairs for four letters. The entries marked † use a finite computation (Section 11). The bound $3+\log_2n$ needs it only for $n=17$.

| Number $n$ of axes | Identity assumed | Nothing assumed |
| --- | :---: | :---: |
| 1 | 3 | 4 |
| 2, 3, 4 | 5 | 5 |
| 5, 6 | 6 † | 6 † |
| 7 to 15 | 7 † | 7 † |
| 16 and more | at least 8 †, at least $3+\log_2n$ †, less than $\log_2n+\frac12\log_2\log_2n+6$ | the same number |

## 4. Proof of Theorems 1 and 2

**Lemma 14.** Let $M$ be closed and let $\mathrm{ev}_{x,y}$ be injective on $M$.

- (a) If $G,L,L'\in M$, and $L,L'$ agree at the cells $G(x)$ and $G(y)$, then $L\circ G=L'\circ G$.
- (b) If $E\in M$ has $E(x)=x$ and $E(y)=y$, then $H\circ E=H$ for every $H\in M$. In particular $E\circ E=E$.

*Proof.* In (a) the elements $L\circ G$ and $L'\circ G$ of $M$ agree at $x$ and $y$. In (b) the elements $H\circ E$ and $H$ agree at $x$ and $y$. $\square$

In Lemmas 15 to 17, $M$ is a closed set and every all-different pair reads $M$.

**Lemma 15 (collapse).** Let $H\in M$, let $j$ be an axis and let $a\ne b$ be elements of $X$ with $H_j(a)=H_j(b)=c$. Then $H_j$ is the constant map with value $c$.

*Proof.* Choose $x\perp y$ with $x_j=a$ and $y_j=b$. Put $p=H(x)$ and $r=H(y)$, so $p_j=r_j=c$. Suppose that $t=H_j(z)\ne c$ for some $z\in X$. Define a cell $s$ by $s_j=t$ and, for $i\ne j$, by $s_i=r_i$ if $r_i\ne p_i$ and by any $s_i\ne p_i$ otherwise. Then $p\perp s$. Let $s'$ be the cell that agrees with $s$ except for $s'_j=c$. Since $(p,s)$ reads $M$, there are $L,L'\in M$ with

$$
L(p)=L'(p)=p,\qquad L(s)=s,\qquad L'(s)=s'.
$$

We claim $L(r)=L'(r)$. On an axis $i$ with $r_i=p_i$, which includes $i=j$, both sides are $p_i$. On an axis $i\ne j$ with $r_i\ne p_i$ we have $r_i=s_i$, and both sides are $s_i=s'_i$. So $L$ and $L'$ agree at $p=H(x)$ and at $r=H(y)$, and Lemma 14(a) gives $L\circ H=L'\circ H$. Compare the $j$-th components at $z$. The left side is $L_j(t)=L_j(s_j)=s_j=t$. The right side is $L'_j(t)=L'_j(s_j)=s'_j=c$. This contradicts $t\ne c$. $\square$

So every component of every element of $M$ is injective or constant.

**Lemma 16.**

- (a) $\mathrm{id}\in M$.
- (b) Every constant map of $X^n$ lies in $M$.
- (c) For $x\perp y$ and an axis $i$ there is $P\in M$ such that $P_i=\mathrm{id}$ and $P_j$ is the constant $x_j$ for every $j\ne i$.

*Proof.* Fix $x\perp y$.

(a) Let $E\in M$ with $E(x)=x$ and $E(y)=y$. Every $E_i$ has different values at $x_i$ and $y_i$, so it is injective by Lemma 15. By Lemma 14(b) $E_i(E_i(z))=E_i(z)$ for all $z$, hence $E_i(z)=z$.

(b) For a cell $c$ let $F\in M$ with $F(x)=F(y)=c$. Every $F_i$ has the same value at $x_i\ne y_i$, so it is constant by Lemma 15.

(c) Let $w$ be the cell with $w_i=y_i$ and $w_j=x_j$ for $j\ne i$, and let $P\in M$ with $P(x)=x$ and $P(y)=w$. For $j\ne i$ the component $P_j$ has the value $x_j$ at $x_j$ and at $y_j$, so it is constant. The component $P_i$ fixes $x_i$ and $y_i$, so it is injective. Moreover $P(w)=w$. Hence $P\circ P$ and $P$ agree at $x$ and $y$, so $P\circ P=P$. An injective map $P_i$ with $P_i\circ P_i=P_i$ is the identity. $\square$

**Lemma 17.** Let $H,H'\in M$ and $a\ne b$. If $H_i$ and $H'_i$ agree at $a$ and at $b$, then $H_i=H'_i$.

*Proof.* Choose $x\perp y$ with $x_i=a$ and $y_i=b$, and let $P$ be the map of Lemma 16(c). The element $P\circ H\circ P$ of $M$ has the component $H_i$ on axis $i$ and the constant $x_j$ on every other axis $j$. The same holds for $P\circ H'\circ P$ with $H'_i$. The two elements agree at $x$ and at $y$, so they are equal. $\square$

*Proof of Theorem 2.* Suppose that every pair of different elements reads $M$. Lemmas 15 and 16 with $n=1$ say that $C\subseteq M$, that $\mathrm{id}\in M$, and that every element of $G=M\setminus C$ is injective. Let $x\ne y$. The map $\mathrm{ev}_{x,y}$ takes $C$ bijectively to the pairs $(u,u)$. So it takes $G$ bijectively to the pairs $(u,v)$ with $u\ne v$. This is the condition in the definition of sharp 2-transitivity. It remains to see that $G$ is a group. The composition of two injective maps is injective, hence not constant, so $G$ is closed. Let $g\in G$ and $x\ne y$. Then $g(x)\ne g(y)$, so some $h\in M$ has $h(g(x))=x$ and $h(g(y))=y$. The elements $h\circ g$ and $\mathrm{id}$ agree at $x$ and $y$, so $h\circ g=\mathrm{id}$. Therefore $h$ is not constant, and it is injective and surjective. So $h$ is a bijection in $G$ and $g=h^{-1}$ is a bijection with inverse $h\in G$.

Conversely let $M=C\cup G$ with $G$ sharply 2-transitive. A composition of two elements of $M$ is constant if one of them is constant, and it lies in $G$ otherwise. So $M$ is closed. For $x\ne y$ every pair $(u,u)$ is attained at $(x,y)$ by exactly one constant map and by no element of $G$. Every pair $(u,v)$ with $u\ne v$ is attained by exactly one element of $G$ and by no constant. $\square$

*Proof of Theorem 1.* Assume (1). The set $M_i$ of $i$-th components is closed. Let $a\ne b$. The map $M_i\to X\times X$, $F\mapsto(F(a),F(b))$, is surjective, because some $x\perp y$ with $x_i=a$, $y_i=b$ reads $M$. It is injective by Lemma 17. By Theorem 2 $M_i=C\cup G_i$ with a sharply 2-transitive group $G_i$. Clearly $M\subseteq\prod_iM_i$. Conversely let $F_i\in M_i$ for every $i$, and fix $x\perp y$. Some $H\in M$ has $H(x)=(F_i(x_i))_i$ and $H(y)=(F_i(y_i))_i$. Then $H_i$ and $F_i$ agree at $x_i$ and $y_i$, so $H_i=F_i$ by Lemma 17. Hence $(F_1,\dots,F_n)=H\in M$.

Assume (2). A product of closed sets is closed. For $x\perp y$ the map $\mathrm{ev}_{x,y}$ is the product of the maps for the single axes at $(x_i,y_i)$, and these are bijective by Theorem 2. The groups are determined by $M$, because $M_i=C\cup G_i$ and $G_i$ contains no constant map. $\square$

The proofs do not use that $X$ is finite, and they contain no counting.

## 5. Proof of Theorem 3 and Corollary 4

*Proof of Theorem 3(a).* For ordered pairs of different points the group acts regularly, so $\lvert G\rvert=q(q-1)$. The stabiliser $G_x$ of a point $x$ has $q-1$ elements and acts regularly on $X\setminus\lbrace x\rbrace$. An element different from 1 has at most one fixed point. So the sets $G_x\setminus\lbrace1\rbrace$ are disjoint, and the number of elements without fixed points is

$$
q(q-1)-1-q(q-2)=q-1 .
$$

Let $V$ be the set of these elements together with 1. It has $q$ elements.

*Involutions.* Let $x\ne y$. Exactly one element $t_{xy}$ of $G$ exchanges $x$ and $y$. Its square fixes both, so it is an involution. An involution $t$ that moves $x$ is $t_{x,t(x)}$. Moreover $gt_{xy}g^{-1}=t_{g(x)g(y)}$. So all involutions are conjugate, and either none of them has a fixed point or every one of them has exactly one.

*Case 1: involutions have no fixed point.* Every involution exchanges $q/2$ pairs of points, and every one of the $q(q-1)/2$ pairs is exchanged by exactly one involution. So there are $q-1$ involutions, and they are all the elements without fixed points. Let $s\ne t$ be involutions. If $s\circ t$ fixed a point $x$, then $s$ and $t$ would both exchange $x$ and $t(x)=s(x)\ne x$, so $s=t$. Hence $s\circ t\in V$. So $V$ is a subgroup.

*Case 2: every involution has exactly one fixed point.* Every involution exchanges $(q-1)/2$ pairs, so $q$ is odd and there are $q$ involutions. The order $q-1$ of $G_x$ is even, so $G_x$ contains an involution. There are $q$ points and $q$ involutions, hence every point $x$ is fixed by exactly one involution $t_x$. Let $x\ne y$. The product $t_xt_y$ has no fixed point. Indeed, let $t_xt_y(z)=z$ and $w=t_y(z)$, so $w=t_x(z)$. If $w=z$, then $z=x$ and $z=y$, which is impossible. If $w\ne z$, then $t_x$ and $t_y$ both exchange $z$ and $w$, so $t_x=t_y$, which is impossible. Let $J$ be the set of all involutions. For fixed $x$ the elements $t_xt_y$ are different for different $y$, so $V=t_xJ$. Since $V=V^{-1}$, also $V=Jt_x$. Now let $n_1,n_2\in V$. Write $n_1=st_x$ and $n_2=t_xr$ with $s,r\in J$. Then $n_1n_2=sr$ lies in $sJ=V$. So $V$ is a subgroup.

*Structure of $V$.* In both cases $V$ is normal, because conjugation preserves the property of having no fixed point. No element of $V$ except 1 has a fixed point and $\lvert V\rvert=q$, so $V$ acts regularly on $X$. Let $n,n'\in V$ be different from 1 and fix $x$. Some $g\in G_x$ takes $n(x)$ to $n'(x)$. Then $gng^{-1}\in V$ takes $x$ to $n'(x)$, so $gng^{-1}=n'$. Hence $G_x$ acts transitively on $V\setminus\lbrace1\rbrace$ by conjugation, and all elements of $V\setminus\lbrace1\rbrace$ have the same order. By Cauchy's theorem this order is a prime $p$, and no other prime divides $q=\lvert V\rvert$. So $q=p^m$. The centre of the $p$-group $V$ contains an element different from 1, and it is mapped to itself by conjugation with $G_x$. So it is all of $V$, and $V$ is abelian.

*Near-field.* Fix $0\ne1$ in $X$. Let $n_x$ be the element of $V$ with $n_x(0)=x$, and for $a\ne0$ let $g_a$ be the element of $G_0$ with $g_a(1)=a$. Define

$$
x+y=n_x(y),\qquad a\cdot x=g_a(x)\quad(a\ne0),\qquad 0\cdot x=0 .
$$

From $n_xn_y(0)=x+y$ we get $n_{x+y}=n_xn_y$. So $(X,+)$ is an abelian group isomorphic to $V$ with zero $0$. From $g_ag_b(1)=a\cdot b$ we get $g_{a\cdot b}=g_ag_b$. So $X\setminus\lbrace0\rbrace$ is a group isomorphic to $G_0$, and its unit is $1$ because $g_1=1$. Every $g_a$ fixes $0$, so $a\cdot0=0$. The element $g_an_xg_a^{-1}$ of $V$ takes $0$ to $a\cdot x$, so it is $n_{a\cdot x}$. Therefore

$$
a\cdot(x+y)=g_an_x(y)=n_{a\cdot x}g_a(y)=a\cdot x+a\cdot y .
$$

Let $g\in G$ and $b=g(0)$. Then $n_b^{-1}g\in G_0$, so $g=n_bg_a$ for some $a\ne0$, that is, $g(x)=b+a\cdot x$. There are $q(q-1)=\lvert G\rvert$ such maps, so all of them occur. For $a=0$ the formula gives the constant maps.

*Proof of (b).* The second half is part of (a). For a prime power $q$ take a bijection of $X$ with $\mathbb F_q$. The maps $x\mapsto ax+b$, $a\ne0$, form a group, and for $x\ne y$, $u\ne v$ the only solution is $a=(v-u)/(y-x)$, $b=u-ax$.

*Proof of (c).* For $q=2,3$ we have $q(q-1)=q!$, so $G$ is the full symmetric group. For $q=4$ the group has 12 elements, so it has index 2 in $S_4$ and contains all squares. A 3-cycle $c$ is the square of $c^2$. So $G$ contains the eight 3-cycles, and these generate $A_4$, which has 12 elements. Hence $G=A_4$. By (b) such a group exists.

*Proof of (d).* For $q\ge5$ the only normal subgroups of $S_q$ are $1$, $A_q$ and $S_q$. Since $1\lt q(q-1)\lt q!/2$, a sharply 2-transitive group $G$ is not normal in $S_q$. So some conjugate of $G$ is different from $G$, and it is again sharply 2-transitive.

*Proof of (e).* Let $q=p$. By (a) the group $G$ has a normal subgroup $V$ of order $p$. This is a Sylow $p$-subgroup of $S_p$, and $G$ lies in its normaliser. There are $(p-1)!$ cycles of length $p$, and every subgroup of order $p$ contains $p-1$ of them. So there are $(p-2)!$ subgroups of order $p$. They are conjugate, so each normaliser has $p!/(p-2)!=p(p-1)$ elements. Hence $G$ is equal to the normaliser of $V$. Conversely, identify $X$ with $\mathbb Z/p$ so that a given subgroup of order $p$ is generated by $x\mapsto x+1$. Its normaliser contains the $p(p-1)$ maps $x\mapsto ax+b$ with $a\ne0$, so it consists of them and is sharply 2-transitive. Different subgroups of order $p$ have different normalisers, because a normaliser $G$ determines $V$ as the set consisting of 1 and its elements without fixed points. $\square$

*Proof of Corollary 4.* Theorems 1 and 3(c) give $M=(A_4\cup C)^n$. For a bijection $\lambda:X\to\mathbb F_4$ the maps $x\mapsto\lambda^{-1}(a\lambda(x)+b)$ with $a\ne0$ form a sharply 2-transitive group on $X$. By Theorem 3(c) this group is $A_4$. The maps with $a=0$ are the constants. For $n=3$ and the coding of the book, the product of these sets is the definition of $\mathcal M_{4096}$. $\square$

## 6. Proof of Theorem 5, Proposition 6 and Corollary 7

A *unit* of a closed set $M$ with $\mathrm{id}\in M$ is a bijection $u\in M$ of $X^n$ with $u^{-1}\in M$. Its components are bijections of $X$, because $u\circ u^{-1}=u^{-1}\circ u=\mathrm{id}$ on every axis. So $a\perp b$ if and only if $u(a)\perp u(b)$.

**Lemma 18 (unit criterion).** Let $M$ be closed with $\mathrm{id}\in M$ and let $(x_0,y_0)$ read $M$. For cells $a,b$ let $G_{ab}\in M$ be the element with $G_{ab}(x_0)=a$ and $G_{ab}(y_0)=b$. Then $(a,b)$ reads $M$ if and only if $G_{ab}$ is a unit.

*Proof.* Let $\Phi:M\to M$ be the map $H\mapsto H\circ G_{ab}$. Then $\mathrm{ev}_{a,b}(H)=(H(G_{ab}(x_0)),H(G_{ab}(y_0)))=\mathrm{ev}_{x_0,y_0}(\Phi(H))$. Since $\mathrm{ev}_{x_0,y_0}$ is bijective, $(a,b)$ reads $M$ if and only if $\Phi$ is bijective. If $G_{ab}$ is a unit, composition with its inverse inverts $\Phi$. Now let $\Phi$ be bijective. Some $H\in M$ has $H\circ G_{ab}=\mathrm{id}$. Then $\Phi(G_{ab}\circ H)=G_{ab}\circ H\circ G_{ab}=G_{ab}=\Phi(\mathrm{id})$, so $G_{ab}\circ H=\mathrm{id}$. Hence $G_{ab}$ is a unit with inverse $H$. $\square$

*Proof of Theorem 5.* Let $Y_0$ be the set of all cells $y\perp x_0$, fix $y_0\in Y_0$, and let $U$ be the group of units of $M$. For $y\in Y_0$ both $(x_0,y)$ and $(y,x_0)$ read $M$. By Lemma 18 with the reading pair $(x_0,y_0)$ there are units $\alpha_y,\beta_y$ with

$$
\alpha_y(x_0)=x_0,\quad\alpha_y(y_0)=y,\qquad\beta_y(x_0)=y,\quad\beta_y(y_0)=x_0 .
$$

*Step 1: $U$ is transitive on $X^n$.* Let $O$ be the orbit of $x_0$ under $U$. It contains $\beta_y(x_0)=y$ for every $y\in Y_0$, so $Y_0\subseteq O$. The unit $\beta_y$ takes $Y_0$, the set of cells all-different from $x_0$, onto the set of cells all-different from $y$. So $O$ contains every $z\perp y$ with $y\in Y_0$. Let $z$ be any cell. Since $X$ has at least three elements, there is a cell $y$ such that $y_i$ differs from the $i$-th coordinates of $x_0$ and of $z$ for every $i$. Then $y\in Y_0$ and $z\perp y$, so $z\in O$.

*Step 2.* Let $a\perp b$. By step 1 some $u\in U$ has $u(x_0)=a$. Then $y=u^{-1}(b)$ lies in $Y_0$. The unit $u\circ\alpha_y$ takes $x_0$ to $a$ and $y_0$ to $b$, so it is $G_{ab}$. By Lemma 18 $(a,b)$ reads $M$. So every all-different pair reads $M$, and Theorem 1 applies.

*The identity is needed.* Let $\lvert X\rvert=4$ and $W=\lbrace f:f(1)=f(2)=f(3)\rbrace$. For $f,g\in W$ the map $f\circ g$ has equal values at $1,2,3$, so $W$ is closed. For $y\ne0$ the values $f(0)$ and $f(y)$ can be chosen freely and determine $f$. So $W$ is read by $(0,y)$ on one axis, and $W\times(A_4\cup C)^{n-1}$ is read by all pairs $(d_0,y)$ with $y\perp d_0$. It does not contain the identity. $\square$

*Proof of Proposition 6.* Take $(x,y)\in\Pi$ and $E\in M$ with $E(x)=x$ and $E(y)=y$. By Lemma 14(b) $H\circ E=H$ for all $H\in M$. Suppose $E_i(z)=w\ne z$. Some pair $(a,b)\in\Pi$ has $\lbrace a_i,b_i\rbrace=\lbrace z,w\rbrace$. Since it reads $M$, some $H\in M$ has $H_i(z)\ne H_i(w)$. But $H_i(z)=H_i(E_i(z))=H_i(w)$. So $E=\mathrm{id}$. $\square$

*Proof of Corollary 7.* Let a closed set $M$ be read by all these pairs. On every axis the pairs $(d_0,y)$ give all sets $\lbrace0,z\rbrace$ with $z\ne0$, and the pairs $(d_k,d_l)$ give all sets $\lbrace k,l\rbrace$ with $k,l\ne0$. By Proposition 6 $\mathrm{id}\in M$, and Theorem 5 applies with $x_0=d_0$. $\square$

## 7. Proof of Theorem 8 and Propositions 9 and 10

**Closed sets that are read by few pairs.** Let $X=\lbrace a,b,c,d\rbrace$. Each of the following three sets is closed, has 16 elements and differs from $A_4\cup C$.

- $W_{\mathrm{star}}=\lbrace f:f(a)=f(b)=f(c)\rbrace$ is read by $\lbrace a,d\rbrace$, $\lbrace b,d\rbrace$ and $\lbrace c,d\rbrace$. This was shown in Section 6. It does not contain the identity.
- $W_{\mathrm{tri}}$ consists of maps that fix $d$. Let $Y=\lbrace a,b,c\rbrace$. On $Y$ the map is one of the 6 bijections of $Y$, or one of the 9 maps that send one point $y_0\in Y$ to $d$ and the two others to one point $\gamma\in Y$, or the constant map $d$. *Closed:* let $f,g\in W_{\mathrm{tri}}$ and consider $f\circ g$. If $g$ is bijective on $Y$, then $f\circ g$ has the same type as $f$. If $g$ sends $y_0$ to $d$ and the others to $\gamma$, then $f\circ g$ sends $y_0$ to $d$ and the others to $f(\gamma)$, which is a point of $Y$ or $d$. If $g$ is constant, so is $f\circ g$. *Reading:* let $x,y\in Y$ be different and $z$ the third point. The bijections give $(f(x),f(y))$ all 6 pairs of different points of $Y$. The maps with $y_0=z$ give $(\gamma,\gamma)$, those with $y_0=x$ give $(d,\gamma)$, those with $y_0=y$ give $(\gamma,d)$, and the constant gives $(d,d)$. These are all 16 pairs, each once. So all three pairs in $Y$ read $W_{\mathrm{tri}}$. It contains the identity, and it contains the transposition of $a$ and $b$, which is not in $A_4$.
- $W_{\mathrm{cyc}}$. Number the points $a,b,c,d$ as $0,1,2,3$ and take all maps $x\mapsto\alpha x+\beta\bmod4$. This set is closed and contains the identity. Two elements $x,y$ with $y-x$ odd read it, because $\alpha=(y-x)^{-1}(f(y)-f(x))$ and $\beta=f(x)-\alpha x$. So it is read by the four pairs of the 4-cycle $a,b,c,d$. It contains $x\mapsto x+1$, a cycle of length 4 and hence an odd permutation, which is not in $A_4$.

By relabelling there is such a set for every star, every triangle and every 4-cycle.

**Graphs on four points.** (i) A graph $P$ that contains no star has no vertex of degree 3. Its connected parts are paths and cycles, so it is a triangle or is contained in a 4-cycle. (ii) A graph that contains no paw is contained in a star, a triangle or a 4-cycle. Indeed, a graph with four edges is the complement of two edges. If these two edges share a point, the graph is a paw, and otherwise it is a 4-cycle. A graph with at least five edges contains a paw. A graph with three edges is a star, a triangle or a path, and a path is contained in a 4-cycle. A graph with at most two edges is contained in a path with three edges. This also shows that the two descriptions in Theorem 8(b) agree. The number of paws is $15-3=12$.

*Proof of Theorem 8(a).* If $P$ contains no star, then by (i) all its pairs read a set of the type $W_{\mathrm{tri}}$ or $W_{\mathrm{cyc}}$. These contain the identity, and they are not $A_4\cup C$. If $P$ contains a star, Theorem 5 with $n=1$ and Corollary 4 give $M=A_4\cup C$.

*Proof of Theorem 8(b).* (Theorem 12 contains this statement. For one axis there is a short direct proof.) If $P$ contains no paw, then by (ii) all its pairs read one of the three sets above. Now let $P$ contain the paw $\lbrace a,b\rbrace,\lbrace a,c\rbrace,\lbrace b,c\rbrace,\lbrace c,d\rbrace$, and let the closed set $M$ be read by all pairs of $P$. The paw contains the star at $c$. By (a) it is enough to show $\mathrm{id}\in M$.

Let $E\in M$ with $E(a)=a$ and $E(b)=b$. By Lemma 14(b) $H\circ E=H$ for all $H\in M$. If $E(z)=w\ne z$ and $\lbrace z,w\rbrace\in P$, then some $H\in M$ has $H(z)\ne H(w)=H(E(z))=H(z)$, which is impossible. The point $c$ is joined to all others, so $E(c)=c$. For the same reason $E(d)\ne c$. So $E(d)$ is $d$, $a$ or $b$.

Suppose $E(d)=a$. Let $F\in M$ with $F(a)=d$ and $F(b)=b$. Then $E\circ F$ fixes $a$ and $b$, so $E\circ F=E$. In particular $E(F(c))=c$. Since $c$ is the only point that $E$ sends to $c$, we get $F(c)=c$. So $F$ and $E$ agree at $b$ and at $c$. The pair $\lbrace b,c\rbrace$ reads $M$, hence $F=E$. But $F(a)=d$ and $E(a)=a$, a contradiction.

Suppose $E(d)=b$. Take $F\in M$ with $F(a)=a$ and $F(b)=d$. In the same way $E\circ F=E$ and $F(c)=c$, so $F$ and $E$ agree at $a$ and $c$, and $F=E$. This contradicts $F(b)=d$.

So $E(d)=d$ and $E=\mathrm{id}$.

*Proof of Theorem 8(c).* Let $X=\lbrace a,b,c\rbrace$. All three pairs force by the definition of forcing. Any two pairs share a point, say $\lbrace a,c\rbrace$ and $\lbrace b,c\rbrace$. They read the closed set $\lbrace f:f(a)=f(b)\rbrace$ with 9 elements. It is not read by $\lbrace a,b\rbrace$. With the identity these two pairs force by Theorem 5. A single pair $\lbrace a,b\rbrace$ does not force, even with the identity. The set that consists of the constants and of the six maps $f$ with $f(c)=c$ and $f(a)\ne f(b)$ contains the identity and is read by $\lbrace a,b\rbrace$. It is closed. Indeed, let $f$ and $g$ be two of the six maps. If $f\circ g$ has the same value at $a$ and at $b$, then $f$ has the same value at the two different points $g(a)$ and $g(b)$. One of these points is $c$, because $f(a)\ne f(b)$. So the common value is $c$, and $f\circ g$ is constant. The set is not read by $\lbrace a,c\rbrace$, because no element takes $a$ to $a$ and $c$ to $b$. $\square$

*Proof of Proposition 9.* $Z$ is the product of three copies of $W_{\mathrm{cyc}}$. So it is closed, contains the identity, has $16^3$ elements, and differs from $(A_4\cup C)^3$. On one axis $(x_i,y_i)$ reads $W_{\mathrm{cyc}}$ if $y_i-x_i$ is odd, as shown above. If $y_i-x_i=2$, the maps $0$ and $2x-2x_i$ agree at both points and are different. A pair reads a product if and only if it reads every factor. On one axis there are 8 ordered pairs with odd difference, and $8^3=512$. The digits of $0,21,42,63$ are $0,1,2,3$ on every axis, which gives the last statement. $\square$

*Proof of Proposition 10.* Let $P_i$ be the set of all $\lbrace x_i,y_i\rbrace$ with $(x,y)\in\Pi$. If $P_i$ contains no paw, Theorem 8(b) gives a closed set $W\ne A_4\cup C$ of maps $X\to X$ that is read by all pairs in $P_i$. The set $M$ of axis-wise maps with $i$-th component in $W$ and all other components in $A_4\cup C$ is closed and is read by all pairs of $\Pi$, but it is not $(A_4\cup C)^n$. If $P_i$ contains no star, Theorem 8(a) gives such a $W$ that contains the identity, and then $M$ contains it as well. $\square$

## 8. Proof of Theorem 11

**The set $\mathcal E$.** It consists of the 24 permutations, the 4 constant maps and the set $\mathcal E_2$ of maps with two fibres of size 2. For $f\in\mathcal E_2$ let $\kappa_f\in Q$ be the partition of $X$ into the two fibres, $I_f$ the image, and $\iota_f=\mathrm{cls}(I_f)$. There are 3 partitions, 6 images and 2 bijections between fibres and image points, so $\mathcal E_2$ has 36 elements.

$\mathcal E$ is closed. If one of $f,g\in\mathcal E$ is a permutation or a constant map, this is clear for $f\circ g$. If $f,g\in\mathcal E_2$, then the image $f(I_g)$ has one or two points. In the first case $f\circ g$ is constant. In the second case it has the same fibres as $g$.

**The map $\theta$.** We check that $\theta(f)(\lambda)$ does not depend on the block $e$ of $\lambda$. If $f$ is a permutation, it takes the two blocks of $\lambda$ to the two blocks of a partition. If $f$ is constant, $f(e)$ is always one point. Let $f\in\mathcal E_2$. If $\lambda=\kappa_f$, both blocks go to single points. If $\lambda\ne\kappa_f$, then every block of $\lambda$ meets both blocks of $\kappa_f$, because two different partitions in $Q$ have no block in common. So $f(e)=I_f$ for both blocks. In particular, for $f\in\mathcal E_2$

$$
\theta(f)(\kappa_f)=\ast,\qquad\theta(f)(\lambda)=\iota_f\quad(\lambda\in Q,\lambda\ne\kappa_f). \tag{2}
$$

We have $\theta(f\circ g)=\theta(f)\theta(g)$. Let $e$ be a block of $\lambda$. If $g(e)$ is a point, both sides take $\lambda$ to $\ast$. Otherwise $g(e)$ is a block of $\theta(g)(\lambda)$, and both sides are computed from $f(g(e))$.

On permutations $\theta$ is the homomorphism $\pi$ from $S_4$ to the group of permutations of $Q$. It is surjective, and its kernel is the Klein group $V_4$ of order 4, which consists of the identity and the three products of two disjoint transpositions.

*Proof of part 1.* Since $\theta$ is multiplicative and conjugation by $\tau$ preserves products, $M^{(\tau)}$ is closed. It contains the identity because $\theta(\mathrm{id})$ is the identity. Let $f\in\mathcal E$ and count the $g$ with $\theta(g)=\tau\theta(f)\tau^{-1}$.

- If $f$ is a permutation, then $\theta(g)$ maps $Q$ bijectively to $Q$, so $g$ is a permutation with $\pi(g)=\tau\pi(f)\tau^{-1}$. There are 4 of them. This gives $24\cdot4=96$ pairs.
- If $f\in\mathcal E_2$, then by (2) $\tau\theta(f)\tau^{-1}$ takes $\tau\kappa_f$ to $\ast$ and the two other partitions to $\tau\iota_f$. So $g\in\mathcal E_2$ with $\kappa_g=\tau\kappa_f$ and $\iota_g=\tau\iota_f$. There are 2 choices of the image and 2 bijections between fibres and image points. This gives $36\cdot4=144$ pairs.
- If $f$ is constant, then $\theta(g)$ takes everything to $\ast$, so $g$ is constant. This gives $4\cdot4=16$ pairs.

For later use we note that for $f\in\mathcal E_2$

$$
(f,g)\in M^{(\tau)}\iff g\in\mathcal E_2,\quad\kappa_g=\tau\kappa_f,\quad\iota_g=\tau\iota_f . \tag{3}
$$

The sum is 256. If $M^{(\tau)}$ were a product, it would contain $(f,\mathrm{id})$ for $f\in\mathcal E_2$, because it contains $(f,g)$ for some $g$ and it contains $(\mathrm{id},\mathrm{id})$. But $\tau\theta(f)\tau^{-1}$ is not the identity.

*Proof of part 2.* Let $\alpha=\mathrm{cls}\lbrace x_1,y_1\rbrace$ and $\beta=\mathrm{cls}\lbrace x_2,y_2\rbrace$.

Suppose $\beta=\tau(\alpha)$. Take $f\in\mathcal E_2$ with $\kappa_f=\alpha$, and $g$ with $(f,g)\in M^{(\tau)}$. Then $\kappa_g=\tau\alpha=\beta$. So $f(x_1)=f(y_1)$ and $g(x_2)=g(y_2)$. The constant map with these two values also lies in $M^{(\tau)}$ and agrees with $(f,g)$ at $x$ and $y$. So the pair does not read $M^{(\tau)}$.

Now suppose $\beta\ne\tau(\alpha)$. We prescribe $f(x_1)=u$, $f(y_1)=v$, $g(x_2)=u'$, $g(y_2)=v'$ and show that exactly one element $(f,g)$ of $M^{(\tau)}$ has these values. A permutation takes different points to different points. A map $f\in\mathcal E_2$ takes $x_1$ and $y_1$ to the same point if and only if $\kappa_f=\alpha$, and similarly for $g$ and $\beta$.

*Case $u=v$ and $u'=v'$.* If $(f,g)$ were not constant, then $f,g\in\mathcal E_2$ with $\kappa_f=\alpha$ and $\kappa_g=\beta$, so $\beta=\tau\alpha$ by (3). So $(f,g)$ is the constant map $(u,u')$.

*Case $u=v$ and $u'\ne v'$.* Then $f$ is not a permutation and $g$ is not constant, so $f,g\in\mathcal E_2$, $\kappa_f=\alpha$ and $\kappa_g=\tau\alpha\ne\beta$. Hence $x_2$ and $y_2$ lie in different fibres of $g$, and $g$ is determined by its fibres and the values $u',v'$. By (3) $\iota_f=\tau^{-1}\mathrm{cls}\lbrace u',v'\rbrace$, and $I_f$ is the block of this partition that contains $u$. So $f$ takes the fibre $\lbrace x_1,y_1\rbrace$ to $u$ and the other fibre to the other point of $I_f$. The pair $(f,g)$ defined in this way satisfies (3), so it lies in $M^{(\tau)}$.

*Case $u\ne v$ and $u'=v'$.* This is the previous case with the two axes exchanged. Exchanging the axes takes $M^{(\tau)}$ to $M^{(\tau^{-1})}$, and $\beta\ne\tau\alpha$ means $\alpha\ne\tau^{-1}\beta$.

*Case $u\ne v$ and $u'\ne v'$.* Let $\gamma=\mathrm{cls}\lbrace u,v\rbrace$ and $\delta=\mathrm{cls}\lbrace u',v'\rbrace$.

- *Elements with $f,g\in\mathcal E_2$.* We need $\kappa_f\ne\alpha$ and $\tau\kappa_f=\kappa_g\ne\beta$. Since $\alpha\ne\tau^{-1}\beta$, exactly one partition $\kappa_f$ is left. Then $f$ and $g$ are determined by their fibres and the four values, with $\iota_f=\gamma$ and $\iota_g=\delta$. By (3) the pair lies in $M^{(\tau)}$ if and only if $\delta=\tau\gamma$.
- *Elements with $f,g$ permutations.* Two permutations $f$ have $f(x_1)=u$ and $f(y_1)=v$. Each is obtained from the other by composing with the transposition of the two points of $X\setminus\lbrace u,v\rbrace$, which is not in $V_4$. So their images under $\pi$ are different, and they are the two permutations of $Q$ that take $\alpha$ to $\gamma$. Similarly the two permutations $g$ with $g(x_2)=u'$ and $g(y_2)=v'$ have as images under $\pi$ the two permutations of $Q$ that take $\beta$ to $\delta$. So a given $f$ belongs to an element $(f,g)$ with the prescribed values if and only if $\tau\pi(f)\tau^{-1}$ takes $\beta$ to $\delta$, that is, $\pi(f)(\tau^{-1}\beta)=\tau^{-1}\delta$, and then $g$ is unique. Since $\tau^{-1}\beta\ne\alpha$, the value $\pi(f)(\tau^{-1}\beta)$ is one of the two partitions different from $\gamma$ for one choice of $f$, and the other one for the other choice. So there is no suitable $f$ if $\delta=\tau\gamma$, and exactly one otherwise.

Together exactly one element has the prescribed values in every case.

*Proof of part 3.* For the diagonal cells $(k,k)$ and $(l,l)$ both classes are $\mathrm{cls}\lbrace k,l\rbrace$. Every element of $Q$ occurs as such a class. By part 2 all six pairs read $M^{(\tau)}$ if and only if $\tau(\lambda)\ne\lambda$ for all $\lambda\in Q$. The permutations of three objects without fixed points are the two 3-cycles. For $n\gt2$ note that a pair reads a product if and only if it reads every factor, and that $(k,l)$ with $k\ne l$ reads $A_4\cup C$ on every further axis.

*Proof of part 4.* Let $f'=p_1fp_1^{-1}$ and $g'=p_2gp_2^{-1}$. These lie in $\mathcal E$, and $\theta(f')=\pi(p_1)\theta(f)\pi(p_1)^{-1}$, $\theta(g')=\pi(p_2)\theta(g)\pi(p_2)^{-1}$. So $\theta(g)=\tau\theta(f)\tau^{-1}$ if and only if $\theta(g')=\tau'\theta(f')\tau'^{-1}$ with $\tau'=\pi(p_2)\tau\pi(p_1)^{-1}$. For $p_1=\mathrm{id}$ every permutation $\tau'$ occurs, because $\pi$ is surjective. $\square$

## 9. Proof of Theorem 12

**Different alphabets.** In this section the axes may have different finite alphabets. The cells are the elements of $Y=Y_1\times\dots\times Y_n$, where every $Y_i$ has at least two elements, and an axis-wise map is a tuple of maps $H_i:Y_i\to Y_i$. Closed sets, reading pairs, all-different cells and units are defined as before. Lemma 14 and Lemma 18 hold with the same proofs. For a group $U$ of units, $U_i$ is the group of all $i$-th components $u_i$ of elements $u\in U$. A cell is given by its coordinates. We write $(p;c_l)$ for the cell with coordinate $p$ on a fixed axis $i$ and coordinates $c_l$ on the axes $l\ne i$.

**Lemma 19.** Let $M$ be closed with $\mathrm{id}\in M$. Let $R$ be the set of all ordered pairs of cells that read $M$, and let $U$ be the group of units of $M$. For $(a,b)\in R$ and $u\in U$ also $(u(a),u(b))\in R$. For any two elements $(a,b)$, $(a',b')$ of $R$ there is exactly one $u\in U$ with $u(a)=a'$ and $u(b)=b'$.

*Proof.* The map $H\mapsto H\circ u$ is a bijection of $M$ onto itself. This gives the first statement. Exactly one $G\in M$ has $G(a)=a'$ and $G(b)=b'$, because $(a,b)$ reads $M$. Since $(a',b')$ reads $M$, Lemma 18 with the reading pair $(a,b)$ says that $G$ is a unit. $\square$

If $(a,b)\in R$, then $(b,a)\in R$. So some unit exchanges $a$ and $b$.

**Lemma 20 (axes with three letters).** Let $M$ be closed with $\mathrm{id}\in M$, let some all-different pair read $M$, and let $U$ be the group of units of $M$. Let $B$ be a set of axes such that $\lvert Y_i\rvert=3$ and $U_i$ is the full symmetric group of $Y_i$ for every $i\in B$. Then for any choice of permutations $s_i$ of $Y_i$, $i\in B$, there is $u\in U$ with $u_i=s_i$ for all $i\in B$.

*Proof.* Fix $i\in B$ and a pair $(x,y)$ that reads $M$. Let $g\in U$ exchange $x$ and $y$. For $l\in B$ the permutation $g_l$ exchanges $x_l$ and $y_l$ and fixes the third point of $Y_l$.

*Step 1.* Let $A\in M$ with $A(x)=x$ and $A(y)=(x_i;y_l)$. We claim $A_l=\mathrm{id}$ for all $l\in B$ with $l\ne i$. Let $A'=g\circ A\circ g^{-1}$. Then $A'(y)=g(A(x))=y$ and $A'(x)=g(A(y))=(y_i;x_l)$. So $A'(A(x))=A'(x)$ and $A'(A(y))=A'((x_i;y_l))=(y_i;y_l)=y=A'(y)$. Hence $A'\circ A=A'$. Let $l\in B$, $l\ne i$, and let $o$ be the third point of $Y_l$. The map $A_l$ fixes $x_l$ and $y_l$. If $A_l(o)=x_l$, then $A'_l(o)=g_l(A_l(o))=y_l$, but $A'_l(A_l(o))=A'_l(x_l)=x_l$. This contradicts $A'\circ A=A'$. In the same way $A_l(o)=y_l$ is impossible. So $A_l(o)=o$.

*Step 2.* We construct $D\in M$ such that $D_i$ is constant and $D_l=\mathrm{id}$ for all $l\in B$ with $l\ne i$. The elements $A\circ A$ and $A$ agree at $x$ and at $y$, so $A\circ A=A$. Let $o$ be the third point of $Y_i$. We have $A_i(x_i)=A_i(y_i)=x_i$. The point $A_i(o)$ is fixed by $A_i$, so it is $x_i$ or $o$. In the first case let $D=A$. In the second case choose $u\in U$ such that $u_i$ fixes $x_i$ and exchanges $y_i$ and $o$, and let $A''=u\circ A\circ u^{-1}$. Then $A''_i(x_i)=x_i$ and $A''_i(o)=u_i(A_i(y_i))=x_i$. So $A''_i\circ A_i$ takes $x_i$, $y_i$ and $o$ to $x_i$. For $l\in B$, $l\ne i$, the map $A''_l=u_l\circ u_l^{-1}$ is the identity. Let $D=A''\circ A$.

*Step 3.* Let $G\in M$ with $G(x)=(y_i;x_l)$ and $G(y)=(x_i;y_l)$. Then $D\circ G$ and $D$ agree at $x$ and at $y$, because $D_i$ is constant. So $D\circ G=D$, and $G_l=D_l\circ G_l=D_l=\mathrm{id}$ for $l\in B$, $l\ne i$. Moreover $G\circ G$ fixes $x$ and $y$, so $G\circ G=\mathrm{id}$. So $G$ is a unit, $G_i$ is the transposition of $x_i$ and $y_i$, and $G_l=\mathrm{id}$ for $l\in B$, $l\ne i$. Conjugation with units gives the same for every transposition of $Y_i$, because $U_i$ is the full symmetric group. Products of such units for the different $i\in B$ give the claim. $\square$

*Proof of Theorem 12(c).* Let $\lvert X\rvert=3$. Suppose that $\mathrm{id}\in M$, that $M$ is closed and read by all pairs of $\Pi$, and that every $\Pi_i$ has at least two elements. Let $R$ and $U$ be as in Lemma 19. Fix an axis $i$ and let $S$ be the set of all ordered pairs $(a_i,b_i)$ with $(a,b)\in R$. The group $U_i$ acts transitively on $S$ by Lemma 19, and $S$ contains with $(z,w)$ also $(w,z)$. Two different sets in $\Pi_i$ have a common point $z$, so $S$ contains $(z,w)$ for both points $w\ne z$. All three points are first entries of elements of $S$, and by transitivity every one of them has two second entries. So $S$ contains all 6 ordered pairs of different points, and $U_i$ is the full symmetric group. By Lemma 20 with the set $B$ of all axes, $U$ consists of all tuples of permutations of $X$. So $U$ takes one reading pair to every all-different pair, and by Lemma 19 every all-different pair reads $M$. Hence $\Pi$ forces with the identity. If every $\Pi_i$ has three elements, a closed set that is read by $\Pi$ contains the identity by Proposition 6. So $\Pi$ forces.

Conversely, let some $\Pi_i$ have at most one element, or at most two elements if nothing is assumed about the identity. By Theorem 8(c) there is a closed set $W$ of maps $X\to X$ that is read by all pairs in $\Pi_i$ but not by every pair, and it contains the identity in the first case. With $W$ on axis $i$ and $S_3\cup C$ on all other axes we get a closed set that is read by $\Pi$ but not by every all-different pair. $\square$

**Lemma 21 (paws give the identity).** Let $\lvert X\rvert=4$ and let $\Pi$ be a set of all-different pairs on $X^n$ such that every $\Pi_i$ contains a paw. Then every closed set that is read by all pairs of $\Pi$ contains the identity.

*Proof.* Let $M$ be such a set.

*Step 1: the points that $M$ does not separate.* For $z,w\in X$ write $z\sim_iw$ if $H_i(z)=H_i(w)$ for all $H\in M$. This is an equivalence relation. If $\lbrace z,w\rbrace\in\Pi_i$, then $z\not\sim_iw$, because the pair in $\Pi$ reads $M$. Let $\Pi_i$ contain the paw $\lbrace a,b\rbrace,\lbrace a,c\rbrace,\lbrace b,c\rbrace,\lbrace c,d\rbrace$. Then $\sim_i$ is equality, or its only class with more than one element is $\lbrace a,d\rbrace$ or $\lbrace b,d\rbrace$. Let $B$ be the set of all axes $i$ for which $\sim_i$ is not equality. Let $Y_i$ be the set of classes of $\sim_i$ and $Y=Y_1\times\dots\times Y_n$. For $i\in B$ the set $Y_i$ has three elements, and we write $\ast_i$ for the class with two elements. For $i\notin B$ we have $Y_i=X$. Let $\bar z\in Y_i$ be the class of $z\in X$, and for a cell $x$ let $\bar x\in Y$ be the cell of the classes $\bar x_i$.

Let $(x,y)\in\Pi$ and let $E\in M$ with $E(x)=x$ and $E(y)=y$. By Lemma 14(b) $H_i(E_i(z))=H_i(z)$ for all $H\in M$, so $E_i(z)\sim_iz$ for all $z$. If $B$ is empty, then $E=\mathrm{id}$ and we are done. From now on suppose that $B$ is not empty. We derive a contradiction.

*Step 2: the quotient.* Every $H\in M$ gives an axis-wise map $\bar H$ of $Y$ with $\bar H_i(\bar z)=\overline{H_i(z)}$. This is well defined, because $z\sim_iw$ implies $H_i(z)=H_i(w)$. The set $\bar M$ of all $\bar H$ is closed, and it contains the identity $\bar E$. We claim that $(\bar x,\bar y)$ reads $\bar M$ for every $(x,y)\in\Pi$. These cells are all-different, because $x_i\not\sim_iy_i$. All pairs of cells of $Y$ occur as images, because all pairs of cells of $X^n$ do. Let $\bar H$ and $\bar H'$ agree at $\bar x$ and $\bar y$. Let $E$ be the element of step 1 for $(x,y)$. Each $E_i$ is constant on the classes of $\sim_i$, because $E\in M$. So $E(H(x))=E(H'(x))$ and $E(H(y))=E(H'(y))$, hence $E\circ H=E\circ H'$. Since $E_i(z)\sim_iz$, we get $\bar H=\bar H'$.

*Step 3: units of the quotient.* Let $U$ be the group of units of $\bar M$ and let $i\in B$. The sets $\lbrace\bar x_i,\bar y_i\rbrace$ with $(x,y)\in\Pi$ are all three sets of two elements of $Y_i$. Indeed, $\Pi_i$ contains the triangle $\lbrace a,b\rbrace,\lbrace a,c\rbrace,\lbrace b,c\rbrace$ of its paw. No two of $a,b,c$ are equivalent, so their classes are the three points of $Y_i$. By Lemma 19 the group $U_i$ takes every ordered pair of different points of $Y_i$ to every other one. So $U_i$ is the full symmetric group. By Lemma 20 the components $u_i$, $i\in B$, of an element $u\in U$ can be prescribed freely.

*Step 4: counting.* Let $h\in U$ and $(x,y)\in\Pi$. By step 2 an element $H\in M$ has $\bar H=h$ if and only if $\overline{H(x)}=h(\bar x)$ and $\overline{H(y)}=h(\bar y)$. Since $(x,y)$ reads $M$, the number of these elements is the number of pairs $(v,w)$ of cells of $X^n$ with $\bar v=h(\bar x)$ and $\bar w=h(\bar y)$. The points $h_i(\bar x_i)$ and $h_i(\bar y_i)$ are different, so at most one of them is $\ast_i$. Hence the number is $2^m$, where $m$ is the number of axes $i\in B$ for which $\ast_i$ is one of these two points. For $i\in B$ let $o_i(x,y)$ be the point of $Y_i$ different from $\bar x_i$ and $\bar y_i$. Then

$$
m=\lvert B\rvert-\lvert\lbrace i\in B:h_i(o_i(x,y))=\ast_i\rbrace\rvert .
$$

The number of elements $H$ with $\bar H=h$ does not depend on $(x,y)$. So for every $h\in U$ the number

$$
m'(h;x,y)=\lvert\lbrace i\in B:h_i(o_i(x,y))=\ast_i\rbrace\rvert
$$

is the same for all $(x,y)\in\Pi$. Now fix $i_0\in B$. By step 3 there are $(x,y),(x',y')\in\Pi$ with $o_{i_0}(x,y)\ne o_{i_0}(x',y')$. Choose $h\in U$ as follows. The permutation $h_{i_0}$ takes $o_{i_0}(x,y)$ to $\ast_{i_0}$. For $i\in B$ with $i\ne i_0$ the permutation $h_i$ takes to $\ast_i$ a point of $Y_i$ that is different from $o_i(x,y)$ and from $o_i(x',y')$. Then $m'(h;x,y)=1$ and $m'(h;x',y')=0$, a contradiction. $\square$

*Proof of Theorem 12(a) and (b), necessity.* The conditions on the sets $\Pi_i$ are necessary by Proposition 10. Suppose that (T) fails for the axes $i\ne j$ and the permutation $\tau$. Then by Theorem 11 every pair of $\Pi$ reads the set $M^{(\tau)}$ on the axes $i$ and $j$, in this order. The product of this set with $A_4\cup C$ on the other axes is closed, contains the identity, is read by all pairs of $\Pi$ and is not $(A_4\cup C)^n$. So $\Pi$ does not force, not even with the identity.

*Proof of Theorem 12(a), sufficiency.* Let every $\Pi_i$ contain a star, let (T) hold, and let $M$ be a closed set that contains the identity and is read by all pairs of $\Pi$. Let $R$ and $U$ be as in Lemma 19. We show $M=(A_4\cup C)^n$. Recall that $\pi:S_4\to\mathrm{Sym}(Q)$ has the kernel $V_4$ and that $\mathrm{cls}(g(e))=\pi(g)(\mathrm{cls}(e))$ for a permutation $g$ of $X$.

*Step 1: $A_4\subseteq U_i$.* Let $S$ be the set of all ordered pairs $(a_i,b_i)$ with $(a,b)\in R$. By Lemma 19 $U_i$ acts transitively on $S$, and $S$ contains with $(z,w)$ also $(w,z)$. A star in $\Pi_i$ has a centre $z$ with $(z,w)\in S$ for all $w\ne z$. So all four points are first entries of elements of $S$, and by transitivity every one of them has three second entries. Hence $S$ contains all 12 ordered pairs of different points, and the order of $U_i$ is divisible by 12. So $U_i$ is $S_4$ or has index 2. In the second case it contains all squares, hence all 3-cycles, and it is $A_4$.

*Step 2: two axes.* Let $i\ne j$, and let $U_{ij}$ be the group of all $(u_i,u_j)$ with $u\in U$. We claim $A_4\times A_4\subseteq U_{ij}$. Let $A=\lbrace g:(g,1)\in U_{ij}\rbrace$ and $A'=\lbrace g:(1,g)\in U_{ij}\rbrace$. These are normal subgroups of $U_i$ and $U_j$, and $u_iA\mapsto u_jA'$ defines an isomorphism $U_i/A\to U_j/A'$ (Goursat's lemma). The normal subgroups of $A_4$ and $S_4$ are $1$, $V_4$, $A_4$ and, in $S_4$, the whole group.

Suppose that $A$ contains $A_4$. Then the two quotients have order 1 or 2, so $A'$ contains $A_4$ as well, and the claim holds. The same is true with $A$ and $A'$ exchanged. Otherwise $A$ and $A'$ are $1$ or $V_4$. The quotients have the same order, which is 12 or 24 if the subgroup is $1$ and 3 or 6 if it is $V_4$. So either $A=A'=1$ or $A=A'=V_4$. An isomorphism $U_i\to U_j$ takes $V_4$ to $V_4$, because this is the only normal subgroup of order 4 on both sides. So in both cases $\pi(u_i)\mapsto\pi(u_j)$ is a well-defined isomorphism between $\pi(U_i)$ and $\pi(U_j)$. These groups both have order 3 or both have order 6. Every isomorphism between two subgroups of $\mathrm{Sym}(Q)$ of order 3, or of $\mathrm{Sym}(Q)$ with itself, is the conjugation with an element of $\mathrm{Sym}(Q)$. So there is a permutation $\tau$ of $Q$ with $\pi(u_j)=\tau\pi(u_i)\tau^{-1}$ for all $u\in U$.

Take $(a,b)\in R$ and put $\alpha=\mathrm{cls}\lbrace a_i,b_i\rbrace$ and $\beta=\tau^{-1}(\mathrm{cls}\lbrace a_j,b_j\rbrace)$. By Lemma 19 the elements of $R$ are the pairs $(u(a),u(b))$ with $u\in U$. For such a pair the class on axis $i$ is $\pi(u_i)(\alpha)$ and the class on axis $j$ is $\tau(\pi(u_i)(\beta))$. If $\alpha\ne\beta$, then the class on axis $j$ is never the image under $\tau$ of the class on axis $i$. If $\alpha=\beta$, then it always is. In this case it is never the image under $\tau\sigma$, where $\sigma$ is a 3-cycle in $\mathrm{Sym}(Q)$. Since all pairs of $\Pi$ belong to $R$, both cases contradict (T).

*Step 3: $V_4^n\subseteq U$.* Fix an axis $j$. We show that for every $t\in V_4$ the tuple with $t$ on axis $j$ and the identity on all other axes lies in $U$. For $n=1$ this follows from step 1. Let $n\ge2$ and let $i_1,\dots,i_{n-1}$ be the other axes. For $i\ne j$ let $L_i=\lbrace u\in U:u_i=\mathrm{id}\rbrace$. This is a normal subgroup of $U$, and by step 2 its $j$-th components form a group that contains $A_4$. Let $D_1=L_{i_1}$ and let $D_{m+1}$ be the commutator group $[D_m,L_{i_{m+1}}]$. Then $D_m$ is a normal subgroup of $U$, and it is contained in $L_{i_1}\cap\dots\cap L_{i_m}$. The $j$-th components of $D_m$ form a group that contains $V_4$. This holds for $m=1$, and the step from $m$ to $m+1$ follows from $[V_4,A_4]=V_4$. Indeed, let $c$ be a 3-cycle and let $t\in V_4$ be different from 1. Then $ctc^{-1}$ is one of the two other elements of order 2, and $t\cdot ct^{-1}c^{-1}$ is the third one. For $m=n-1$ the claim follows.

*Step 4.* Let $x$ be a cell and let $i\ne j$. Then some $v\in U$ has $v(x)=x$, $v_i=\mathrm{id}$, and $v_j$ is a 3-cycle. By step 2 there is $u\in U$ with $u_i=\mathrm{id}$ and with a 3-cycle $u_j$ that fixes $x_j$. Since $V_4$ acts transitively on $X$, step 3 gives $t\in U$ with $t_i=t_j=\mathrm{id}$ and $t_l(u_l(x_l))=x_l$ for all other axes $l$. Let $v=t\circ u$.

*Step 5.* Let $(x,y)\in R$, let $i$ be an axis, let $p,q\in X$, and let $H\in M$ be the element with $H(x)=(p;x_l)$ and $H(y)=(q;x_l)$. We claim that $H_j$ is the constant map $x_j$ for every $j\ne i$. Take $v$ from step 4. Since $v_i=\mathrm{id}$ and $v(x)=x$, the unit $v$ fixes the cells $H(x)$ and $H(y)$. So $v\circ H$ and $H$ agree at $x$ and at $y$, and $v\circ H=H$ because $(x,y)$ reads $M$. Hence every value of $H_j$ is a fixed point of the 3-cycle $v_j$. The only fixed point of $v_j$ is $x_j$.

*Step 6.* Fix $(x,y)\in R$ and an axis $i$. Let $M^{(i)}$ be the set of all $H\in M$ such that $H_j$ is the constant map $x_j$ for every $j\ne i$, and let $W$ be the set of all $H_i$ with $H\in M^{(i)}$. Both sets are closed. We claim $W=A_4\cup C$.

Let $y'$ be any cell with $(x,y')\in R$. By step 5 for the pair $(x,y')$ an element $H\in M$ lies in $M^{(i)}$ if and only if $H(x)$ and $H(y')$ have the coordinate $x_l$ on every axis $l\ne i$. So $H\mapsto(H_i(x_i),H_i(y'_i))$ is a bijection from $M^{(i)}$ to $X\times X$. An element of $M^{(i)}$ is determined by its $i$-th component. So $\lbrace x_i,y'_i\rbrace$ reads $W$.

There is $v\in U$ with $v(x)=x$ such that $v_i$ is a 3-cycle. For $n\ge2$ this is step 4 with the roles of the two axes exchanged, and for $n=1$ it follows from step 1. The pairs $(x,v^m(y))$, $m=0,1,2$, belong to $R$, and the points $v_i^m(y_i)$ are the three points different from $x_i$. So the three pairs through $x_i$ read $W$. Let $t\in V_4$. By step 3 the tuple with $t$ on axis $i$ and the identity elsewhere is a unit. Composition with it from the right maps $M^{(i)}$ onto itself, so $W\circ t=W$. Hence $\lbrace t(z),t(w)\rbrace$ reads $W$ whenever $\lbrace z,w\rbrace$ does. Since $V_4$ acts transitively on $X$, all six pairs read $W$. By Theorems 2 and 3(c) $W=A_4\cup C$.

*Step 7: conclusion.* By step 6 the element $P$ with $P_i=\mathrm{id}$ and with the constants $x_j$ for $j\ne i$ lies in $M$. For $H\in M$ the element $P\circ H\circ P$ has the component $H_i$ on axis $i$ and the constant $x_j$ on every other axis. So it lies in $M^{(i)}$, and $H_i\in A_4\cup C$. Hence $M\subseteq(A_4\cup C)^n$. Let $H'\in(A_4\cup C)^n$. Some $H\in M$ agrees with $H'$ at $x$ and at $y$. By Theorem 1 the pair $(x,y)$ reads $(A_4\cup C)^n$, so $H'=H\in M$.

*Proof of Theorem 12(b), sufficiency.* If every $\Pi_i$ contains a paw, then a closed set that is read by $\Pi$ contains the identity by Lemma 21. A paw contains a star. So (a) applies. $\square$

## 10. Proof of Corollary 13

*Proof of (a).* Let $\Pi=\lbrace p_1,\dots,p_K\rbrace$ force with the identity. For $p_k=(x,y)$ put $r_i(k)=\mathrm{cls}\lbrace x_i,y_i\rbrace$. The three pairs of a star belong to three different classes, so every $r_i$ is surjective by Theorem 12(a). By (T) the maps $r_1,\dots,r_n$ are pairwise compatible. Conversely let $n$ such maps be given. Fix a letter $0\in X$. For every class $\alpha\in Q$ exactly one $z\ne0$ has $\mathrm{cls}\lbrace0,z\rbrace=\alpha$. Let $y^{(k)}$ be the cell whose $i$-th coordinate is the $z\ne0$ with $\mathrm{cls}\lbrace0,z\rbrace=r_i(k)$. The pairs $((0,\dots,0),y^{(k)})$ give the star at 0 on every axis, and (T) holds. So these at most $K$ pairs force with the identity.

$N'(1)=4$ is Theorem 8(b). Let $n\ge2$. Clearly $N'(n)\ge N(n)$. For the converse let $K=N(n)$ and let $r_1,\dots,r_n$ be as above. By (b) $K\ge N(2)=5$, since a subset of the maps is again pairwise compatible. So for every $i$ some class $\alpha$ is taken by $r_i$ at two different places $k\ne k'$. Now assign to every $k$ on axis $i$ a set of two letters with class $r_i(k)$. At the place $k'$ take the block of $\alpha$ that does not contain $0$, and at all other places the block that contains $0$. On axis $i$ this gives the star at 0 and one more pair, which is a paw. Order the two letters on each axis in any way. We get at most $K$ all-different pairs of cells that satisfy the conditions of Theorem 12(b). So $N'(n)\le N(n)$.

*Proof of (b).* A surjective map onto $Q$ needs $K\ge3$, and for $n=1$ this is enough. Now let $r,s:\lbrace1,\dots,K\rbrace\to Q$ be surjective with $K\le4$. We show that they are not compatible. Let $D$ be the set of all pairs $(r(k),s(k))$. If $r$ and $s$ are compatible, no permutation $\tau$ of $Q$ has $(\alpha,\tau(\alpha))\notin D$ for all $\alpha$. By Hall's marriage theorem there is a nonempty set $A\subseteq Q$ with $a$ elements such that the elements $\beta$ with $(\alpha,\beta)\notin D$ for at least one $\alpha\in A$ number at most $a-1$. So $D$ contains $A\times A'$ for a set $A'$ of $4-a$ elements. If $a=1$, then $r$ takes the same value at three places, and the remaining place cannot supply both other values. If $a=3$, the same holds for $s$. If $a=2$, all four places are needed for the four elements of $A\times A'$, and $r$ takes only two values. So $N(n)\ge5$ for $n\ge2$.

For $N(4)\le5$ write a map $\lbrace1,\dots,5\rbrace\to Q$ as a word of length 5 in the class numbers 1, 2, 3. Take the four words

```text
  11123     12312     12321     12333
```

They are surjective. The first word is compatible with each other word, because at the first three places the first word has the class 1 and the other word has all three classes. Now take two of the other three words and a permutation $\tau$. If $\tau$ has a fixed point, one of the first three places has the required classes, because both words begin with 123. Otherwise $\tau$ is a 3-cycle. Then $\tau(1)=2$ or $\tau(2)=1$, and also $\tau(1)=3$ or $\tau(2)=3$. The words 12312 and 12321 have the pairs of classes $(1,2)$ and $(2,1)$ at the last two places. The words 12312 and 12333 have the pairs $(1,3)$ and $(2,3)$ there, and so do 12321 and 12333. So all pairs of words are compatible.

The lower bound in (c) rests on the following lemma. Its two parts use the same matrix in two ways.

**Lemma 22.** Let $n\ge1$ and let $r_1,\dots,r_n:\lbrace1,\dots,K\rbrace\to Q$ be surjective and pairwise compatible.

- (a) If $K$ is even, then $3(2n+1)\le2^K$. If $K$ is odd, then $2(2n+1)\le2^K$.
- (b) If $K$ is even, then $3(2n+1)\le2^{K-1}+2\cdot3^{K/2-1}$. If $K$ is odd, then $2(2n+1)\le\frac13(2^K+3^{(K+1)/2}+1)$.

The next table shows what this gives. The last row is the result of a computation (Section 11).

| $K$ | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| largest $n$ allowed by (a) | 1 | 2 | 7 | 10 | 31 | 42 | 127 | 170 |
| largest $n$ allowed by (b) | 1 | 1 | 4 | 7 | 17 | 29 | 62 | 111 |
| largest $n$ that occurs | 1 | 1 | 4 | 6 | 15 | | | |

So (b) is exact for $K=3,4,5$. Part (a) is weaker, but its proof needs only a count of dimensions.

*Proof.* Compatibility refers to all permutations of $Q$. So we may replace $Q$ by the field $\mathbb F_3$ with the elements $0,1,2$.

*The matrix.* For $x,y\in\mathbb F_3$ let $b(x,y)=1$ if $y=x$, let $b(x,y)=0$ if $y=x+1$, and let $b(x,y)=-1$ if $y=x-1$. For maps $f,g:\lbrace1,\dots,K\rbrace\to\mathbb F_3$ let

$$
d(f,g)=\prod_{k=1}^Kb(f(k),g(k)).
$$

So $d(f,g)=0$ if and only if $g(k)=f(k)+1$ for some $k$.

Consider the $6n$ maps $\rho\circ r_i$ with a permutation $\rho$ of $\mathbb F_3$, and the three constant maps. We arrange these $6n+3$ maps in $2n+1$ groups of the form $\lbrace f,f+1,f+2\rbrace$. Every $r_i$ gives two groups, because three of the six permutations of $\mathbb F_3$ are the translations $x\mapsto x+c$ and the other three are the maps $x\mapsto c-x$. We claim that $d(f,g)=0$ if $f$ and $g$ belong to different groups.

- Let $f=\rho\circ r_i$ and $g=\rho'\circ r_j$ with $i\ne j$. The map $\tau(x)=\rho'^{-1}(\rho(x)+1)$ is a permutation. By compatibility some $k$ has $r_j(k)=\tau(r_i(k))$, that is, $g(k)=f(k)+1$.
- Let $f=\rho\circ r_i$ and $g=\rho'\circ r_i$ be in the two different groups of $r_i$. Then $g=\sigma\circ f$ with $\sigma(x)=c-x$ for some $c$. The equation $c-x=x+1$ has the solution $x=1-c$ in $\mathbb F_3$. Since $f$ is surjective, some $k$ has $f(k)=1-c$, and then $g(k)=f(k)+1$.
- Let $f$ be constant with the value $c$ and let $g=\rho\circ r_i$. Since $g$ is surjective, it takes the value $c+1$. Let $f=\rho\circ r_i$ and let $g$ be constant with the value $c$. Then $f$ takes the value $c-1$.

Inside a group $d(f+c,f+c')=b(c,c')^K$ for $c,c'\in\mathbb F_3$, because $b(x+c,x+c')=b(c,c')$. In particular $d(f,f)=1$, so maps from different groups are different. Put $\varepsilon=(-1)^K$. Then the matrix of the numbers $d(f,g)$ for our $6n+3$ maps consists of $2n+1$ diagonal blocks

```math
\Gamma=\begin{pmatrix}1&0&\varepsilon\\ \varepsilon&1&0\\ 0&\varepsilon&1\end{pmatrix},\qquad\det\Gamma=1+\varepsilon^3=1+\varepsilon,
```

and all other entries are 0.

*Proof of (a).* We compute modulo 3. Since $b(x,y)=x+1-y$ in $\mathbb F_3$, the number $d(f,g)$ is modulo 3 the value at $(t_1,\dots,t_K)=(g(1),\dots,g(K))$ of the polynomial

$$
P_f(t_1,\dots,t_K)=\prod_{k=1}^K(f(k)+1-t_k)
$$

over $\mathbb F_3$. The polynomials that have degree at most 1 in every variable $t_k$ form a vector space of dimension $2^K$. The row of $f$ in our matrix is the image of $P_f$ under a linear map, which takes a polynomial to its values at the $6n+3$ maps $g$. So the rank of the matrix over $\mathbb F_3$ is at most $2^K$. If $K$ is even, then $\det\Gamma=2\ne0$, and the rank is $3(2n+1)$. If $K$ is odd, then $\det\Gamma=0$. The first two rows of $\Gamma$ are linearly independent, so the rank is $2(2n+1)$.

*Proof of (b).* Let $\Delta$ be the matrix of all numbers $d(f,g)$, where $f$ and $g$ run through all $3^K$ maps $\lbrace1,\dots,K\rbrace\to\mathbb F_3$. Let $S=\Delta+\Delta^{\mathsf T}$, which is a real symmetric matrix. The entries of $S$ that belong to our $6n+3$ maps form $2n+1$ diagonal blocks $\Gamma+\Gamma^{\mathsf T}$, with 2 on the diagonal and $\varepsilon$ elsewhere. The quadratic form of such a block at $(z_0,z_1,z_2)$ is

$$
z_0^2+z_1^2+z_2^2+(z_0+z_1+z_2)^2\quad(\varepsilon=1),\qquad3(z_0^2+z_1^2+z_2^2)-(z_0+z_1+z_2)^2\quad(\varepsilon=-1).
$$

For $\varepsilon=1$ it is positive for all $(z_0,z_1,z_2)\ne0$. For $\varepsilon=-1$ it is positive for all $(z_0,z_1,z_2)\ne0$ with $z_0+z_1+z_2=0$. So the quadratic form of $S$ is positive on all nonzero vectors of a space of dimension $3(2n+1)$ if $K$ is even, and of dimension $2(2n+1)$ if $K$ is odd. This space meets the span of the eigenvectors of $S$ with eigenvalues $\le0$ only in 0. So its dimension is at most the number $\nu_K$ of positive eigenvalues of $S$, counted with multiplicity. It remains to compute $\nu_K$.

In the rest of this proof $\pi$ is the number $3.14\dots$ and not the homomorphism of Section 8. Let $\zeta=e^{2\pi\mathrm i/3}$. For $a\in\mathbb F_3^K$ let $\chi_a(g)=\zeta^{a_1g(1)+\dots+a_Kg(K)}$. Since $\sum_yb(x,y)\zeta^{cy}=\zeta^{cx}(1-\zeta^{-c})$ and $\sum_yb(y,x)\zeta^{cy}=\zeta^{cx}(1-\zeta^c)$ for $c\in\mathbb F_3$, we get

$$
\sum_gd(f,g)\chi_a(g)=\chi_a(f)\prod_{k=1}^K(1-\zeta^{-a_k}),\qquad\sum_gd(g,f)\chi_a(g)=\chi_a(f)\prod_{k=1}^K(1-\zeta^{a_k}).
$$

The $3^K$ functions $\chi_a$ are linearly independent. So they are a basis of eigenvectors of $S$, and the eigenvalue of $\chi_a$ is twice the real part of $\prod_k(1-\zeta^{a_k})$. It is 0 if some $a_k$ is 0. Otherwise let $j$ be the number of $k$ with $a_k=1$. Since $1-\zeta=\sqrt3\thinspace e^{-\pi\mathrm i/6}$ and $1-\zeta^2=\sqrt3\thinspace e^{\pi\mathrm i/6}$, the eigenvalue is

$$
2\cdot3^{K/2}\cos\frac{\pi(K-2j)}6 .
$$

It is positive if and only if $K-2j\equiv0,\pm1,\pm2$ modulo 12. Hence $\nu_K$ is the sum of $\binom Kj$ over all $j$ with this property.

For an integer $r$ with $r\equiv K$ modulo 2 let $q_r$ be the sum of $\binom Kj$ over all $j$ with $K-2j\equiv r$ modulo 12. For an even number $m$ the sum of $e^{\pi\mathrm ilm/6}$ over $l=0,\dots,5$ is 6 if 12 divides $m$, and 0 otherwise. We apply this to $m=K-2j-r$ and use $\sum_j\binom Kje^{\pi\mathrm il(K-2j)/6}=(2\cos(\pi l/6))^K$. This gives

$$
q_r=\frac16\sum_{l=0}^5\Bigl(2\cos\frac{\pi l}6\Bigr)^K\cos\frac{\pi lr}6 .
$$

For $l=0,\dots,5$ the numbers $2\cos(\pi l/6)$ are $2,\sqrt3,1,0,-1,-\sqrt3$. If $K$ is even, then $\nu_K=q_0+q_2+q_{-2}$. The factors $1+2\cos(\pi l/3)$ are $3,2,0,-1,0,2$, so

$$
\nu_K=\tfrac16(3\cdot2^K+4\cdot3^{K/2})=2^{K-1}+2\cdot3^{K/2-1}.
$$

If $K$ is odd, then $\nu_K=q_1+q_{-1}$. The factors are $2\cos(\pi l/6)$, so

$$
\nu_K=\tfrac16(2^{K+1}+2\cdot3^{(K+1)/2}+2)=\tfrac13(2^K+3^{(K+1)/2}+1). \qquad\square
$$

*Proof of (c), lower bound.* Let $K=N(n)$. By part (a) of the corollary there are $n$ pairwise compatible surjective maps $\lbrace1,\dots,K\rbrace\to Q$, so Lemma 22 applies. Lemma 22(a) gives $2n+1\le2^{K-1}$ for even and for odd $K$. Since $K\ge3$, the right side is even and the left side is odd. So $2n+2\le2^{K-1}$, that is, $K\ge2+\log_2(n+1)$.

Lemma 22(b) says $12n\le2^K+4\cdot3^{K/2-1}-6$ for even $K$ and $12n\le2^K+3^{(K+1)/2}-5$ for odd $K$. In both cases

$$
12n\lt2^K+2\cdot3^{K/2}. \tag{4}
$$

If $K\ge10$, then $(4/3)^{K/2}\ge(4/3)^5\gt4$, so $2\cdot3^{K/2}\lt2^{K-1}$ and $12n\lt\frac32\cdot2^K$. Hence $n\lt2^{K-3}$. For $K=3,\dots,9$ the table after Lemma 22 gives $n\le1,1,4,7,17,29,62$. These numbers are at most $2^{K-3}$ except for $K=7$, where $2^{K-3}=16$. So $K\ge3+\log_2n$ in all cases except possibly $n=17$, $K=7$.

By (4) the lower limit of $N(n)-\log_2n$ for $n\to\infty$ is at least $\log_212=3.58\dots$.

*Proof of (c), upper bound.* Let $K\ge5$, $m=K-1$ and $a=\lfloor m/2\rfloor$. Consider all words $3w$, where $w$ is a word of length $m$ in the digits 1 and 2 that begins with 1 and contains the digit 1 exactly $a$ times. There are $\binom{m-1}{a-1}$ such words, which is the number in the statement. They are surjective, because $1\le a\lt m$. Let $3w$ and $3w'$ be two of them with $w\ne w'$. Both $w$ and $w'$ have the digit 1 at the first place, so the pair $(1,1)$ occurs. The two sets of places with the digit 1 are different and have the same size, so $(1,2)$ and $(2,1)$ occur. The union of the two sets has at most $2a-1\lt m$ elements, so $(2,2)$ occurs. The pair $(3,3)$ occurs at the place before $w$ and $w'$. Let $\tau$ be a permutation of $Q$. If $\tau(3)=3$, the pair $(3,3)$ is the one required for compatibility. Otherwise $\tau(1)$ or $\tau(2)$ is 1 or 2, and one of the other four pairs is the required one. So $N(n)\le K$ for $n\le\binom{m-1}{a-1}$.

To estimate this number we use that for every $l\ge1$

$$
\binom{2l}l\ge\frac{4^l}{2\sqrt l}. \tag{5}
$$

For $l=1$ both sides are 2. From $l$ to $l+1$ the left side is multiplied by $2(2l+1)/(l+1)$ and the right side by $4\sqrt l/\sqrt{l+1}$. The first factor is larger, because $(2l+1)^2\gt4l(l+1)$.

If $m=2l$ is even, then $a=l$, and

$$
\binom{m-1}{a-1}=\binom{2l-1}{l-1}=\frac12\binom{2l}l\ge\frac{4^l}{4\sqrt l}=\frac{2^K}{8\sqrt l}.
$$

If $m=2l+1$ is odd, then $a=l$ and $K=2l+2\ge6$, so $l\ge2$ and

$$
\binom{m-1}{a-1}=\binom{2l}{l-1}=\frac l{l+1}\binom{2l}l\ge\frac23\cdot\frac{4^l}{2\sqrt l}=\frac{2^K}{12\sqrt l}.
$$

In both cases $l\lt K/2$ and $12/\sqrt2\lt9$. So the number of words is at least $2^K/(9\sqrt K)$, and $N(n)\le K$ as soon as $K\ge5$ and $2^K\ge9\sqrt K\thinspace n$.

Let $n\ge3$, $L=\log_2n$ and $s=L+\frac12\log_2L+5$. Let $K$ be the least integer with $K\ge s$. Then $K\ge5$, since $L\gt1$. The function $2^u/\sqrt u$ is increasing for $u\ge1$, so $2^K/\sqrt K\ge2^s/\sqrt s$. We have $2^s=32n\sqrt L$. Moreover $\log_2L\le L$ and $L\gt\frac32$, because $3^2\gt2^3$. So $s\le\frac32L+5\lt5L$ and

$$
\frac{2^s}{\sqrt s}\gt\frac{32n\sqrt L}{\sqrt{5L}}=\frac{32}{\sqrt5}n\gt9n .
$$

Hence $N(n)\le K\lt s+1=\log_2n+\frac12\log_2\log_2n+6$. Together with the lower bound this shows that $N(n)/\log_2n$ tends to 1.

*Proof of (d).* The digits of $22$, $25$, $37$ are $(2,1,1)$, $(1,2,1)$, $(1,1,2)$. The next table lists the set $\lbrace x_i,y_i\rbrace$ and its class.

| Pair | Axis 1 | Axis 2 | Axis 3 |
| --- | :---: | :---: | :---: |
| (0, 63) | $\lbrace0,3\rbrace$, class 3 | $\lbrace0,3\rbrace$, class 3 | $\lbrace0,3\rbrace$, class 3 |
| (0, 21) | $\lbrace0,1\rbrace$, class 1 | $\lbrace0,1\rbrace$, class 1 | $\lbrace0,1\rbrace$, class 1 |
| (22, 63) | $\lbrace2,3\rbrace$, class 1 | $\lbrace1,3\rbrace$, class 2 | $\lbrace1,3\rbrace$, class 2 |
| (25, 63) | $\lbrace1,3\rbrace$, class 2 | $\lbrace2,3\rbrace$, class 1 | $\lbrace1,3\rbrace$, class 2 |
| (37, 63) | $\lbrace1,3\rbrace$, class 2 | $\lbrace1,3\rbrace$, class 2 | $\lbrace2,3\rbrace$, class 1 |

On every axis the sets are $\lbrace0,1\rbrace,\lbrace0,3\rbrace,\lbrace1,3\rbrace$ and $\lbrace2,3\rbrace$, which is a paw. The columns of classes are the words 31122, 31212, 31221 of the previous proof for $K=5$, so (T) holds. By Theorem 12(b) the five pairs force, and by Corollary 4 the only closed set that they read is $\mathcal M_{4096}$.

The digits of $21,42,63,54,57$ are $(1,1,1)$, $(2,2,2)$, $(3,3,3)$, $(2,1,3)$, $(1,2,3)$. The pairs of these cells with the cell $0$ give on each axis the star at 0. The class of $\lbrace0,z\rbrace$ is $z$. So the columns of classes are 12321, 12312, 12333, which are pairwise compatible by the proof of (b). Hence these five pairs force with the identity. $\square$

The second set in (d) needs the identity. The set $W\times(A_4\cup C)^2$ after Theorem 5 is read by all pairs $(0,y)$ with $y\in\lbrace1,2,3\rbrace^3$.

## 11. Results that rest on computation

The statements in this section come from finite computations. The theorems above do not use them.

**More least numbers.** The next table gives the largest number of pairwise compatible surjective maps $\lbrace1,\dots,K\rbrace\to Q$.

| $K$ | 3 | 4 | 5 | 6 | 7 |
| --- | ---: | ---: | ---: | ---: | ---: |
| largest number of maps | 1 | 1 | 4 | 6 | 15 |

By Corollary 13(a) it follows that $N(5)=N(6)=6$, that $N(n)=7$ for $7\le n\le15$, and that $N(n)\ge8$ for $n\ge16$. In particular $N(n)\ge3+\log_2n$ holds for $n=17$ as well, so it holds for every $n$. Lemma 22(b) gives a part of this without a computation, namely $N(n)\ge6$ for $n\ge5$, $N(n)\ge7$ for $n\ge8$ and $N(n)\ge8$ for $n\ge18$.

**How the search for closed sets works.** Fix a list of pairs of cells. The search starts with elements that are known to lie in $M$. It adds all compositions, and it stops a branch as soon as two different elements agree at both cells of a listed pair. If some prescribed pair of images of the first listed pair is not yet attained, it branches over all axis-wise maps that attain it. A closed set that is read by the listed pairs contains exactly one element for every prescribed pair of images. So every such set appears on some branch, and the search finds all of them. The searches in part 8 of the program (Section 14) use two shortcuts. They branch first over the element $E$ that fixes both cells of the first pair (only $E=\mathrm{id}$ if the identity is assumed), and they use $H\circ E=H$ from Lemma 14(b). If $E=\mathrm{id}$, they also use that the elements that take the first listed pair to a listed pair are bijections by Lemma 18. These searches stop as soon as they have found two closed sets for $E=\mathrm{id}$, or one closed set for some $E\ne\mathrm{id}$. This is enough to decide whether the listed pairs force.

**Diagonal pairs on two axes.** The next lemma provides the starting elements.

**Lemma 23.** Let $M$ be a closed set of axis-wise maps of $X^n$ that is read by all pairs of different cells of the form $d_k=(k,\dots,k)$. Then $M$ contains the identity and all constant maps.

*Proof.* The identity lies in $M$ by Proposition 6. Let $k\ne l$ and let $F\in M$ with $F(d_k)=F(d_l)=d_k$. We show that $F$ is constant. Suppose $F_i(z)=t\ne k$. Let $L,L'\in M$ with $L(d_k)=L'(d_k)=d_k$, $L(d_t)=d_t$ and $L'(d_t)=d_k$. By Lemma 14(a) $L\circ F=L'\circ F$. But the $i$-th components at $z$ are $L_i(t)=t$ and $L'_i(t)=k$, a contradiction. So $F$ is the constant map with value $d_k$. For any cell $c$ some $H\in M$ has $H(d_k)=c$, and $H\circ F$ is the constant map with value $c$. $\square$

For four letters and two axes, exactly three closed sets are read by the six pairs of diagonal cells. They are $(A_4\cup C)^2$ and the two sets $M^{(\sigma)}$, $M^{(\sigma^{-1})}$ for a 3-cycle $\sigma$.

**One axis.** The next table counts all closed sets of $q^2$ maps that are read by a given pair and by at least one pair.

| $q$ | read by $\lbrace0,1\rbrace$ | read by at least one pair |
| ---: | ---: | ---: |
| 2 | 1 | 1 |
| 3 | 5 | 10 |
| 4 | 58 | 255 |

For $q=4$, the numbers of sets that are read by exactly 1, 2, 3, 4 and 6 pairs are 192, 45, 8, 9 and 1. The eight sets with three pairs are the relabellings of $W_{\mathrm{star}}$ and $W_{\mathrm{tri}}$. Each 4-cycle is the exact set of reading pairs for three closed sets. They are $W_{\mathrm{cyc}}$, the set of all maps that are constant on both diagonals of the cycle, and the 8 symmetries of the cycle together with 8 maps from the set $\mathcal E_2$ of Section 8. The fibres of these 8 maps are two opposite edges, and the image is a diagonal.

## 12. What remains open

- For $n\ge3$ the difference $N(n)-\log_2n$ is at least 3 (Corollary 13(c), and Section 11 for $n=17$) and less than $\frac12\log_2\log_2n+6$. We do not know whether it is bounded.
- The largest number of pairwise compatible surjective maps $\lbrace1,\dots,K\rbrace\to Q$ is known to us only for $K\le7$. For $K\ge5$ it lies between $2^K/(9\sqrt K)$ and $(2^K+2\cdot3^{K/2})/12$. Whether it is at least a constant multiple of $2^K$ is the first question in another form.
- For $\lvert X\rvert\ge5$ the forcing sets of pairs are not determined, not even on one axis.
- The closed sets on three axes that are read by the six diagonal pairs are not classified. We only know the examples from Theorem 11 and the family of the book.

## 13. Relation to earlier work

- **Sharply 2-transitive groups.** Theorem 3 is classical. H. Zassenhaus (*Über endliche Fastkörper*, Abh. Math. Sem. Univ. Hamburg 11 (1935), 187–220, [doi:10.1007/BF02940723](https://doi.org/10.1007/BF02940723)) determined all finite near-fields. L. E. Dickson had constructed the first examples that are not fields (*On finite algebras*, Nachr. Ges. Wiss. Göttingen (1905), 358–393). The correspondence between near-fields and finite sharply 2-transitive groups is in J. Dixon and B. Mortimer, *Permutation Groups* (Springer, 1996, [doi:10.1007/978-1-4612-0731-3](https://doi.org/10.1007/978-1-4612-0731-3)), Section 7.6. The proof by counting involutions in Section 5 is the usual one. For infinite $X$ the near-field can be missing. E. Rips, Y. Segev and K. Tent (*A sharply 2-transitive group without a non-trivial abelian normal subgroup*, J. Eur. Math. Soc. 19 (2017), 2895–2910, [doi:10.4171/JEMS/730](https://doi.org/10.4171/JEMS/730)) construct such a group, which is infinite. Theorems 1, 2 and 5 also hold for such groups.
- **Algebras in which every two elements form a basis.** Let $A$ be an algebra in the sense of universal algebra in which two elements $x_0,y_0$ form a basis. This means that they generate $A$ and that every map of $\lbrace x_0,y_0\rbrace$ into $A$ extends to an endomorphism. Then the set of endomorphisms is closed, contains the identity and is read by $(x_0,y_0)$. Conversely, let $M$ be a closed set of maps $X\to X$ that contains the identity and is read by $(x_0,y_0)$. Let $H_{uv}\in M$ be the element with $x_0\mapsto u$, $y_0\mapsto v$, and define operations $f_a(u,v)=H_{uv}(a)$ on $X$. Since $F\circ H_{uv}=H_{F(u)F(v)}$, every $F\in M$ is an endomorphism for these operations. The elements $x_0,y_0$ generate, because $f_a(x_0,y_0)=a$, and $M$ is the set of all endomorphisms. Lemma 18 then says that a pair reads $M$ exactly if it is a basis. S. Świerczkowski (*Algebras which are independently generated by every n elements*, Fund. Math. 49 (1960), 93–104, [doi:10.4064/fm-49-1-93-104](https://doi.org/10.4064/fm-49-1-93-104)) proved that the automorphism group of an algebra in which every two elements form a basis is sharply 2-transitive. G. Grätzer (*A theorem on doubly transitive permutation groups with application to universal algebras*, Fund. Math. 53 (1964), 25–41, [doi:10.4064/fm-53-1-25-41](https://doi.org/10.4064/fm-53-1-25-41)) described these algebras by such groups. For sets that contain the identity, Theorem 2 is therefore a reformulation of this known result. That the identity and the constants need not be assumed is a small addition. In this language Theorem 8(a) says the following. If in an algebra with four elements the three pairs through one element are bases, then all pairs are bases.
- **Compatible partitions.** The words in the proof of Corollary 13(c) are a standard construction of pairwise qualitatively independent sets, that is, of sets such that any two of them divide the ground set into four nonempty parts. D. J. Kleitman and J. Spencer (*Families of k-independent sets*, Discrete Math. 6 (1973), 255–262, [doi:10.1016/0012-365X(73)90098-8](https://doi.org/10.1016/0012-365X(73)90098-8)) study such families. The condition for three blocks used here is weaker than the requirement that all nine pairs of blocks meet.
- **The cyclic triangle.** Call a set of maps $\lbrace1,\dots,K\rbrace\to\mathbb F_3$ a *code for the cyclic triangle* if for any two different elements $f,g$, in both orders, some $k$ has $g(k)=f(k)+1$. L. Gargano, J. Körner and U. Vaccaro (*Qualitative independence and Sperner problems for directed graphs*, J. Combin. Theory Ser. A 61 (1992), 173–192, [doi:10.1016/0097-3165(92)90016-N](https://doi.org/10.1016/0097-3165(92)90016-N)) introduced such problems for directed graphs and asked for the growth rate in the case of the cyclic triangle. A. R. Calderbank, P. Frankl, R. L. Graham, W.-C. W. Li and L. A. Shepp (*The Sperner capacity of linear and nonlinear codes for the cyclic triangle*, J. Algebraic Combin. 2 (1993), 31–48, [doi:10.1023/A:1022424630332](https://doi.org/10.1023/A:1022424630332)) proved that a code has at most $2^K$ elements, by the rank of the matrix that is called $\Delta$ in Section 10, up to transposition. By counting the positive eigenvalues of $\Delta+\Delta^{\mathsf T}$ they improved this, up to lower order terms, to $\frac12\cdot2^K$ for even $K$ and $\frac13\cdot2^K$ for odd $K$ (their Theorem 3.3). A. Blokhuis (*On the Sperner capacity of the cyclic triangle*, J. Algebraic Combin. 2 (1993), 123–124, [doi:10.1023/A:1022455407000](https://doi.org/10.1023/A:1022455407000)) gave a short proof of the bound $2^K$ with polynomials. Lemma 22(a) uses the method with polynomials, and Lemma 22(b) uses the count of eigenvalues. The statement is different. For pairwise compatible surjective maps $r_1,\dots,r_n$, the $2n$ maps $\rho\circ r_i$ with the value 0 at the place 1 form a code on the other $K-1$ places. So the theorems just quoted give $n\le2^{K-2}$ directly and, up to lower order terms, $n\le2^K/12$ for even $K$ and $n\le2^K/8$ for odd $K$. Lemma 22 works with all $6n$ maps $\rho\circ r_i$ and the three constant maps. These are not a code, because no $k$ has $f(k)+2=f(k)+1$. The matrix is not triangular but has blocks of size 3. This gives $n\le2^K/12$ up to lower order terms for every $K$, and the exact values for $K=3,4,5$.
- **Systems of distinct representatives.** Section 10 uses the marriage theorem of P. Hall (*On representatives of subsets*, J. London Math. Soc. 10 (1935), 26–30, [doi:10.1112/jlms/s1-10.37.26](https://doi.org/10.1112/jlms/s1-10.37.26)).
- **The book.** Section 38.58 proves that the pair (0, 21) reads the family it has chosen. The corresponding statements [two_probe_reconstruct](https://github.com/the-omega-institute/trureturing/blob/1590d03294793a9d482e37f543c1dd3b0af0b4e4/D5/S3/Quantum/Algebra/AffineWalsh/FiniteAffine.lean#L98) and [eq_iff_two_probes](https://github.com/the-omega-institute/trureturing/blob/1590d03294793a9d482e37f543c1dd3b0af0b4e4/D5/S3/Quantum/Algebra/AffineWalsh/FiniteAffine.lean#L103) are checked by the Lean kernel. They concern this one family. They do not say which other closed sets have the same property.

We found no source for the reduction from several axes to one (Theorem 1), for the forcing sets in Theorems 5, 8 and 12 and Corollaries 7 and 13, or for the sets $M^{(\tau)}$. The search was short, and no priority is claimed. The theorems are written proofs. No machine-checked version of them is cited. The proofs use the following standard facts: the theorems of Cauchy and Sylow, the non-trivial centre of a $p$-group, the normal subgroups of $A_4$, of $S_4$ and of $S_q$ for $q\ge5$, the homomorphism from $S_4$ onto $S_3$, the automorphisms of $S_3$, Goursat's lemma on subgroups of a product of two groups, Hall's theorem, and the diagonalisation of real symmetric matrices.

## 14. Finite checks

The program [probes-forcing-the-f4-affine-monoid.py](probes-forcing-the-f4-affine-monoid.py) uses only the Python standard library, reads no files and uses no random numbers. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch38-structure-theorems/probes-forcing-the-f4-affine-monoid.py
```

It prints `ok   <claim>` or `FAIL <claim>: got ..., expected ...` for every check and ends with `94 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about one minute of processor time.

| Part | What is checked |
| --- | --- |
| 1 | all closed sets of maps on 2, 3 and 4 letters that are read by one pair, with the numbers in Section 11; Theorem 8 for all 63 nonempty sets of pairs on four letters and all 7 on three letters; the sets $W_{\mathrm{star}}$, $W_{\mathrm{tri}}$, $W_{\mathrm{cyc}}$ and the other sets for a 4-cycle |
| 2 | Theorem 2 for $q\le5$ by a search that starts with no element, and for $q=6$ by a search that starts with the identity and the constants; $s(q)$ for $q\le7$ by a separate search over groups, the normalisers in Theorem 3(e) for $p=5,7$, and the near-field laws for all groups found |
| 3 | $\mathcal M_{4096}=(A_4\cup C)^3$ as sets of maps of 64 cells; the 24 labellings; among all 4096 ordered pairs of cells exactly the 1728 all-different ones read the set |
| 4 | Proposition 9, including the 512 ordered pairs |
| 5 | the set $\mathcal E$, the map $\theta$ on all $64^2$ compositions, and Theorem 11 for all six $\tau$: closure on all $256^2$ compositions, the numbers of elements, all reading pairs, all $24^2$ relabellings; the two sets of 4096 maps on three axes that are read by the six pairs among 0, 21, 42, 63 |
| 6 | the 27 and the 30 pairs on three axes with the examples of this note; for two axes, each of the 1091058 sets of at most four unordered all-different pairs is read by one of 284 closed sets that contain the identity and differ from $(A_4\cup C)^2$ |
| 7 | on two axes, by exhaustive search: Theorem 1, Theorem 5, Corollary 7, the diagonal pairs and 25 cases of Theorem 12(c) for three letters; Theorem 5 and the diagonal pairs for four letters |
| 8 | by exhaustive search: Theorem 12(a) on two axes for all 511 nonempty sets of pairs $((0,0),y)$, up to relabelling; Lemma 21 on two axes for 192 sets of four pairs and on three axes for one set of six pairs; both sets in Corollary 13(d) on three axes, the first one with nothing assumed; the table of compatible maps for $K\le7$; the words in the proofs of Corollary 13(b) and, for $K\le10$, of Corollary 13(c) |
| 8, for Lemma 22 and Corollary 13(c) | for $K=3,4,5$, that two surjective maps $r,s$ are compatible if and only if the 36 numbers $d(\rho\circ r,\rho'\circ s)$ are all 0; the block matrix and its rank over $\mathbb F_3$ for one largest family of compatible maps for each $K\le7$ and for the words of Corollary 13(c) for $K\le10$; the number $\nu_K$ by elimination over the rational numbers for $K\le4$ and its closed form for $K\le300$; the table after the lemma, and the comparison of the bounds with $2^{K-2}$ and $2^{K-3}$ for $K\le300$; the code property in Section 13 for the same largest families; the inequality (5) for $l\le500$, the bound $2^K/(9\sqrt K)$ for $K\le1000$, and the upper bound for $N(n)$ for $3\le n\le20000$ and for powers of 2 |

The statements in Section 11 rest on parts 1, 7 and 8. Everywhere else the computation repeats, for small cases, what is proved in the text.

The program does not cover infinite alphabets, more than three axes in the searches, or alphabets with more than seven letters. On two axes it tests Theorem 12(a) only for pairs through one cell, and it tests Lemma 21 only for the sets named in the table. The general statements rest on the written proofs.
