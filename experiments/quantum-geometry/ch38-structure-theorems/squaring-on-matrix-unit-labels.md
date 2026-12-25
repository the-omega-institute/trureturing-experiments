# Squaring in a finite field, read on the labels of matrix units

An element of the field with 16 elements and an entry of a $4\times4$ matrix both carry a label of four bits. Chapter 38 of *Geometric Intuition for Quantum Computing* chooses a linear bijection between the two. This note determines what squaring in the field looks like on the matrix side, for the bijection of the book and for all others. The fourth power is the exchange of row and column for the bijection of the book, and this is a property of the choice. The square is not a permutation of the four bits. It rotates them by one place and then, for half of the elements, complements all four. A bijection for which the square is the pure rotation exists, and it can be chosen without changing any value on the subfield with four elements. For fields with $2^n$ elements the linear bijections that turn squaring into a permutation of the bits are exactly the coordinate maps of normal bases. No bijection at all, linear or not, between the field with 16 elements and the entries of a $4\times4$ matrix makes squaring compatible with matrix multiplication.

## 1. The question

[Section 38.33.2](https://github.com/the-omega-institute/trureturing-books/blob/22b334f264b1183e96ff3a58799ca02dc5283899/books/quantum-geometry/en/ch38-s33-triad-radix-hexadecimal-4096-yilin-superoperator-and-von-staudt-2730.md#sec-ch38-33-2) of the book works with $\mathbb F_{16}=\mathbb F_2[\zeta]/(\zeta^4+\zeta+1)$ and writes $z=b_3\zeta^3+b_2\zeta^2+b_1\zeta+b_0$. It introduces the linear bijection

$$
\mathcal B_4(b_3,b_2,b_1,b_0)=(b_3+b_0,\ b_2+b_0,\ b_2+b_1+b_0,\ b_1+b_0)=(y_3,y_2,y_1,y_0) \tag{1}
$$

and reads the four bits as a pair $q_{\mathrm{out}}=(y_3,y_2)$, $q_{\mathrm{in}}=(y_1,y_0)$, the row and the column of a matrix entry. The property used there is that the subfield $\mathbb F_4$ goes onto the diagonal $q_{\mathrm{out}}=q_{\mathrm{in}}$ and that $1$ goes to $1111$. The book marks this identification of field elements with matrix entries as part of its model, not as a derived result. [Section 38.35.2](https://github.com/the-omega-institute/trureturing-books/blob/22b334f264b1183e96ff3a58799ca02dc5283899/books/quantum-geometry/en/ch38-s35-fourfold-4096-ouroboros-closure-512-trace-and-fractal-klein-chair44-sponge.md#sec-ch38-35-2) then uses the map $z\mapsto z^2$ on the same field, whose fourth iterate is the identity, as a model of a quarter turn.

Three questions arise.

1. How many bijections have the property used in 38.33, and what do $z\mapsto z^2$ and $z\mapsto z^4$ do to the four bits under them?
2. For which linear bijections is $z\mapsto z^2$ a permutation of the four bits?
3. The labels name matrix units, and matrix units can be multiplied. Can $z\mapsto z^2$ be compatible with this multiplication?

Three other notes in this directory treat neighbouring questions. [The note on the Gray code](frobenius-filtration-gray-code.md) finds the linear coordinates in which squaring is the Gray code $w\mapsto w\oplus(w\gg1)$. Here we ask instead for coordinates in which squaring permutes the bits, and we ask what this means for matrix units. [The note on field structures](swap-compatible-field-structures.md) fixes the exchange of rows and columns and finds all multiplications by $\mathbb F_4$ for which the exchange is the map $z\mapsto z^2$. There the exchange has order 2 and is all of the Galois group. Theorem F of [the note on address layouts](address-layout-group.md) treats the same situation of degree 2 for a vector space over any finite field. Here one axis carries a field with $2^n$ elements, the exchange is only the middle of a cycle of length $n$, and the question is about the steps in between. For $n=2$, with one axis, the settings overlap.

## 2. Definitions

**Fields.** Let $n\ge1$ and let $K$ be the field with $2^n$ elements. Put $\varphi(z)=z^2$. This is an $\mathbb F_2$-linear bijection of $K$ and $\varphi^n=1$. The *trace* is $\mathrm{Tr}(z)=z+\varphi(z)+\dots+\varphi^{n-1}(z)\in\mathbb F_2$. An element $\beta$ is *normal* if $\beta,\varphi(\beta),\dots,\varphi^{n-1}(\beta)$ is a basis of $K$ over $\mathbb F_2$. Such a basis is a *normal basis*. Let $\nu(n)$ be the number of normal elements and let $g_h=\lvert GL_h(\mathbb F_2)\rvert$, so $g_1=1$, $g_2=6$, $g_3=168$, $g_4=20160$.

**Words.** Let $\Lambda$ be a set of $n$ *bit positions*. A *word* is a vector $y=(y_l)_{l\in\Lambda}$ in $\mathbb F_2^\Lambda$, with unit vectors $e_l$. The word $\mathbf 1$ has all bits equal to 1. A permutation $\rho$ of $\Lambda$ acts on words by $\rho(e_l)=e_{\rho(l)}$. Such a map is called a *bit permutation*. A word is fixed by $\rho$ if and only if it is constant on the cycles of $\rho$.

**Bridges.** A *bridge* is an $\mathbb F_2$-linear bijection $B:K\to\mathbb F_2^\Lambda$. (The word has another meaning in the note on field structures.) Put $\beta_l=B^{-1}(e_l)$. These elements form a basis of $K$, and $B(z)=y$ means $z=\sum_ly_l\beta_l$. Every basis of $K$ with its elements numbered by $\Lambda$ comes from exactly one bridge.

**Labels of matrix units.** Let $n=2h$ and $X=\mathbb F_2^h$. Take the positions $\Lambda=\lbrace o_1,\dots,o_h,i_1,\dots,i_h\rbrace$ and write a word as a pair $y=(a,b)\in X\times X$, where $a$ has the bits at the $o_j$ and $b$ those at the $i_j$. The pair is the label of the matrix unit $E_{ab}$, the matrix with rows and columns numbered by $X$ and with a single 1 in row $a$ and column $b$. So $E_{ab}E_{bd}=E_{ad}$, and $E_{ab}E_{cd}=0$ for $b\ne c$. In the book $a=q_{\mathrm{out}}$ and $b=q_{\mathrm{in}}$. Put

- $\sigma(a,b)=(b,a)$, the *swap*, which is the bit permutation that exchanges $o_j$ and $i_j$ for every $j$;
- $\Delta=\lbrace(a,a):a\in X\rbrace$, the *diagonal*, which is the set of words fixed by $\sigma$;
- $K'$, the subfield of $K$ with $2^h$ elements, which is the set of elements fixed by $\varphi^h$;
- $t(z)=z+\varphi^h(z)$, the relative trace from $K$ to $K'$.

For $n=4$ and the bits $y_3,y_2,y_1,y_0$ of the book, $o_1,o_2,i_1,i_2$ are the places $3,2,1,0$. Then $\varphi^2(z)=z^4$ and $K'=\mathbb F_4$.

**Three conditions on a bridge.**

- **(D)** $B(K')=\Delta$ and $B(1)=\mathbf 1$.
- **(S)** $B\varphi^h=\sigma B$. The half period of squaring is the swap.
- **(P)** $B\varphi=\pi B$ for some bit permutation $\pi$. This condition makes sense for every $n$, even or odd.

**Compatibility with multiplication.** Let $B:K\to X\times X$ be a bijection, linear or not. Let $T_B$ be the linear map on the complex matrices with rows and columns numbered by $X$ that sends the matrix unit with label $B(z)$ to the one with label $B(z^2)$, for every $z\in K$. A linear map $T$ on these matrices *respects composition* if $T(xy)=T(x)T(y)$ for all $x,y$ (an *automorphism*) or $T(xy)=T(y)T(x)$ for all $x,y$ (an *antiautomorphism*). The transposition $E_{ab}\mapsto E_{ba}$ is an antiautomorphism. It is not an automorphism, because for $a\ne b$ we have $E_{ab}E_{bb}=E_{ab}$ but $E_{ba}E_{bb}=0$. Condition (S) says that $T_B^h$ is the transposition.

For $m$ axes replace $K$ by $K^m$ and $X$ by $X^m$. Labels are pairs in $X^m\times X^m$, and squaring means squaring every component. The book uses $n=4$ and $m=3$, with $16^3=64^2=4096$ labels.

For an integer $j\ne0$ let $v(j)$ be the exponent of 2 in $j$, and let $v(0)=\infty$.

## 3. Results

**Theorem 1 (bit permutations are normal bases).**

- (a) Let $E/F$ be a finite Galois extension of degree $n$ with group $G$, and let $B:E\to F^\Lambda$ be an $F$-linear bijection with $\beta_l=B^{-1}(e_l)$. Every $g\in G$ becomes a permutation of the coordinates, that is, $Bg=\rho(g)B$ with a permutation $\rho(g)$ of $\Lambda$ acting on $F^\Lambda$ by $e_l\mapsto e_{\rho(g)l}$, if and only if $\lbrace\beta_l\rbrace$ is a basis that consists of one orbit of $G$. Then for any two positions there is exactly one $g\in G$ for which $\rho(g)$ takes the first to the second. If $G$ is cyclic, a generator becomes a single $n$-cycle.
- (b) Exactly $(n-1)!\cdot\nu(n)$ bridges satisfy (P), and $\pi$ is always an $n$-cycle. For each $n$-cycle $\pi$ there are exactly $\nu(n)$ bridges with $B\varphi=\pi B$.
- (c) For a fixed $\pi$ the units $u$ of the ring $\mathbb F_2[x]/(x^n-1)$, with $x$ acting on $K$ as $\varphi$, permute these $\nu(n)$ bridges by $B\mapsto Bu^{-1}$, and for any two bridges exactly one unit carries the first to the second. So $\nu(n)$ is the number of units of $\mathbb F_2[x]/(x^n-1)$.
- (d) Every bridge with (P) has $B(1)=\mathbf 1$, and the sum of the bits of $B(z)$ is $\mathrm{Tr}(z)$.

**Theorem 2 (degree a power of 2).** Let $n=2^k$ with $k\ge0$.

- (a) $z$ is normal if and only if $\mathrm{Tr}(z)=1$. So $\nu(n)=2^{n-1}$, and $(n-1)!\cdot2^{n-1}$ bridges satisfy (P).
- (b) There are $2^{n-1-k}$ normal bases. They are the sets of roots of the irreducible polynomials of degree $n$ over $\mathbb F_2$ whose coefficient at $x^{n-1}$ is 1.
- (c) Let $B\varphi=\pi B$ and $0\le j\le k$. Then $\varphi^{2^j}$ becomes $\pi^{2^j}$, and the subfield with $2^{2^j}$ elements goes onto the words that are constant on the cycles of $\pi^{2^j}$. For $k\ge1$ the half period $\varphi^{n/2}$ becomes the exchange of the positions $l$ and $\pi^{n/2}(l)$, which are opposite on the cycle $\pi$, and its fixed field goes onto the words with equal bits at opposite positions. This set of words is the diagonal $\Delta$ if and only if $\pi^{n/2}=\sigma$.
- (d) Let $k\ge1$, let $B\varphi=\pi B$, and fold $\Lambda$ to the set $\Lambda'$ of the $n/2$ pairs $\lbrace l,\pi^{n/2}(l)\rbrace$. For $z$ in the subfield with $2^{n/2}$ elements the word $B(z)$ has equal bits on each pair, so it is a word $B'(z)$ on $\Lambda'$. This $B'$ is a bridge with (P) for the subfield, and its basis element at the pair of $l$ is $\beta_l+\varphi^{n/2}(\beta_l)$. Every normal element of the subfield is $\beta+\varphi^{n/2}(\beta)$ for exactly $2^{n/2}$ elements $\beta\in K$, and all of these are normal.
- (e) Fix fields $K_0\subset K_1\subset K_2\subset\cdots$, where $K_k$ has $2^{2^k}$ elements, and for $K_k$ use the positions $\mathbb Z/2^k$ with the cycle $l\mapsto l+1$. Call a sequence of bridges $B_k$ for $K_k$ *coherent* if each $B_k$ turns squaring into this cycle and $B_k(z)_l=B_{k-1}(z)_{l\bmod 2^{k-1}}$ for all $z\in K_{k-1}$ and all $l$. Coherent sequences exist. The units $u$ of the power series ring $\mathbb F_2[[T]]$, with $T$ acting on each $K_k$ as $\varphi-1$, permute them by $B_k\mapsto B_ku^{-1}$, and for any two sequences exactly one unit carries the first to the second. The fields and the cycles are fixed in this statement. Without that, renaming the positions gives further sequences.

In (c) the choice of $\pi$ matters. For $n=4$ take $\beta=\zeta^3$ and the basis elements $\beta,\beta^2,\beta^4,\beta^8$ at $o_1,i_1,o_2,i_2$. This bridge has (P), but it sends $\mathbb F_4$ onto $\lbrace0,3,12,15\rbrace$, whereas $\Delta=\lbrace0,5,10,15\rbrace$. Two thirds of the bridges with (P) for $n=4$ miss the diagonal in this way.

**Theorem 3 (the swap as half period).** Let $n=2h$.

- (a) $B$ satisfies (S) if and only if $\beta_{i_j}=\varphi^h(\beta_{o_j})$ for all $j$. For given $a_1,\dots,a_h\in K$ a bridge with (S) and $\beta_{o_j}=a_j$ exists if and only if $t(a_1),\dots,t(a_h)$ is a basis of $K'$, and it is unique.
- (b) (S) implies $B(K')=\Delta$. Among the bridges with (S) every nonzero word of $\Delta$ is the image of 1 equally often.
- (c) If $B(K')=\Delta$ and $\varphi^h$ becomes some bit permutation, then this bit permutation is $\sigma$. So (D) and (P) together imply (S).
- (d) (S) and (P) together imply (D).
- (e) The numbers of bridges are

| Conditions | Number of bridges | $n=2$ | $n=4$ | $n=6$ | $n=8$ |
| --- | --- | ---: | ---: | ---: | ---: |
| none | $\lvert GL_n(\mathbb F_2)\rvert$ | 6 | 20160 | 20158709760 | 5348063769211699200 |
| (D) | $2^{h^2}g_h^2/(2^h-1)$ | 2 | 192 | 2064384 | 1775700541440 |
| (S) | $2^{h^2}g_h$ | 2 | 96 | 86016 | 1321205760 |
| (P) | $(n-1)!\cdot\nu(n)$ | 2 | 48 | 2880 | 645120 |
| (D) and (S) | $2^{h^2}g_h/(2^h-1)$ | 2 | 32 | 12288 | 88080384 |
| (D) and (P), or (S) and (P), or all three | $2^{h-1}(h-1)!\cdot\nu(n)$ | 2 | 16 | 192 | 6144 |

For $n=2$ the three conditions are equivalent. For $n=4$ half of the bridges with (D) and (S) satisfy (P), for $n=8$ one in 14336.

- (f) For $n=4$ the 16 bridges with all three conditions are two bridges up to renaming the positions: the 8 permutations of the positions that commute with $\sigma$ divide the 16 into two sets of 8. One set belongs to the normal basis formed by the roots of $x^4+x^3+x^2+x+1$, the other to the roots of $x^4+x^3+1$.

**Theorem 4 (the exact form of squaring for 16 elements).** Let $n=4$ and let $B$ satisfy (D) and (S). Then there is exactly one pair of a bit permutation $\pi$ and a number $\varepsilon\in\lbrace0,1\rbrace$ with

$$
B(z^2)=\pi(B(z))+\varepsilon\cdot\mathrm{Tr}(z)\cdot\mathbf 1\qquad\text{for all }z\in\mathbb F_{16}. \tag{2}
$$

The permutation $\pi$ is a 4-cycle with $\pi^2=\sigma$. There are two such cycles, and each of the four pairs $(\pi,\varepsilon)$ occurs for exactly 8 bridges. All four basis elements $\beta_l$ have trace 1.

- $\varepsilon=0$ if and only if $B$ satisfies (P).
- $\varepsilon=1$ if and only if $\lbrace\beta_{o_1},\beta_{i_1}\rbrace$ and $\lbrace\beta_{o_2},\beta_{i_2}\rbrace$ lie in the two different normal bases of $\mathbb F_{16}$. In this case

$$
B^\circ(z)=B(z)+\lambda(z)\mathbf 1,\qquad\lambda(z)=B(z)_{o_2}+B(z)_{i_2}, \tag{3}
$$

is a bridge with (D), (S), (P) and the same $\pi$. It agrees with $B$ on 8 elements, including all of $\mathbb F_4$. No bridge with (D), (S) and (P) agrees with $B$ on more than 8 elements.

**Corollary 5 (the bridge of section 38.33).** $\mathcal B_4$ satisfies (D) and (S), not (P), and has $\varepsilon=1$. Let $R(y_3,y_2,y_1,y_0)=(y_2,y_1,y_0,y_3)$ be the rotation of a four-bit word by one place. Then for all $z$

$$
\mathcal B_4(z^4)=(q_{\mathrm{in}},q_{\mathrm{out}}),\qquad \mathcal B_4(z^2)=R(\mathcal B_4(z))+b_3\cdot1111,\qquad\mathrm{Tr}(z)=b_3. \tag{4}
$$

The bridge

$$
\mathcal B_4^\circ(b_3,b_2,b_1,b_0)=(b_3+b_2+b_1+b_0,\ b_1+b_0,\ b_0,\ b_2+b_0)=\mathcal B_4+(b_2+b_1)\cdot1111 \tag{5}
$$

satisfies (D), (S) and (P), and $\mathcal B_4^\circ(z^2)=R(\mathcal B_4^\circ(z))$ for all $z$. It takes the same values as $\mathcal B_4$ on $\mathbb F_4$, namely $0,1,6,7\mapsto0,15,5,10$.

| $z$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| $z^2$ | 0 | 1 | 4 | 5 | 3 | 2 | 7 | 6 | 12 | 13 | 8 | 9 | 15 | 14 | 11 | 10 |
| $\mathcal B_4(z)$ | 0 | 15 | 3 | 12 | 6 | 9 | 5 | 10 | 8 | 7 | 11 | 4 | 14 | 1 | 13 | 2 |
| $\mathcal B_4^\circ(z)$ | 0 | 15 | 12 | 3 | 9 | 6 | 5 | 10 | 8 | 7 | 4 | 11 | 1 | 14 | 13 | 2 |

Here $z$ and $z^2$ are given by the numbers $8b_3+4b_2+2b_1+b_0$ and the words by $8y_3+4y_2+2y_1+y_0$. For example, $z=8$ has $z^2=12$. The word $\mathcal B_4(8)=1000$ rotates to $0001$, the trace of $z$ is 1, and the complement $1110$ is $\mathcal B_4(12)=14$.

**Theorem 6 (squaring and the product of matrix units).** Let $n=2h$.

- (a) Let $B:K\to X\times X$ be a bijection, linear or not, with $B\varphi^h=\sigma B$. If $T_B^j$ respects composition, then $v(j)\ge v(h)$. So $T_B$ does not respect composition if $h$ is even. If $n=2^k$ with $k\ge1$, only the powers $T_B^j$ with $j$ divisible by $n/2$ respect composition, that is, the identity and the transposition.
- (b) For every $h$ there is a bridge with (S) and (P) for which $T_B^j$ respects composition for all $j$ with $v(j)\ge v(h)$. So the bound in (a) cannot be improved.
- (c) If $h$ is even, $T_B$ does not respect composition for any bijection $B:K\to X\times X$, linear or not, with or without (S). Hence some bijection makes $T_B$ respect composition if and only if $h$ is odd, and then $T_B$ is an antiautomorphism.
- (d) Let $h$ be even and $m\ge1$. Let $B:K^m\to X^m\times X^m$ be a bijection for which $\varphi^h$, applied to all $m$ components, becomes $(a,b)\mapsto(b,a)$. Then squaring all components does not respect composition of matrices with rows and columns numbered by $X^m$. In particular this holds if a bridge with (S) is used on each of $m$ axes.
- (e) Let $n=2^k$ with $k\ge2$, let $m\ge1$, and let $B:K^m\to X^m\times X^m$ be any $\mathbb F_2$-linear bijection. If $m$ is odd, squaring all components does not respect composition. If $m$ is even, there are linear bijections for which it is an automorphism, and others for which it is an antiautomorphism.
- (f) Linearity cannot be dropped in (e). For $n=4$ and $m=3$ there is a nonlinear bijection for which squaring all components is an antiautomorphism.

**Theorem 7 (bit permutations and the product).** Let $n=2h$.

- (a) The bit permutations of $X\times X$ that respect composition are $(a,b)\mapsto(\alpha a,\alpha b)$ and $(a,b)\mapsto(\alpha b,\alpha a)$, where $\alpha$ is a permutation of the $h$ bits of $X$. They form a group with $2\cdot h!$ elements. It contains an $n$-cycle if and only if $h$ is odd.
- (b) For $h=2$ this group has four elements: the identity, the swap $(o_1\ i_1)(o_2\ i_2)$, the exchange $(o_1\ o_2)(i_1\ i_2)$ and their product. No 4-cycle belongs to it. Every 4-cycle preserves exactly one of the three ways to divide the four positions into two pairs, namely the division into the cycles of its square.

## 4. What this says about Chapter 38

**The bridge is a choice, and so is the meaning of $z^4$.** Section 38.33 uses only (D), which 192 bridges satisfy. For 32 of them $z\mapsto z^4$ is the exchange of input and output. The bridge $\mathcal B_4$ is one of the 32.

**The quarter turn.** Under $\mathcal B_4$ the map $z\mapsto z^2$ takes the words $1000,0100,0010,0001$ to $1110,0111,1011,1101$, so it is not a rearrangement of the four bits. By (4) it is a rotation by one place on the 8 elements of trace 0, and a rotation followed by the complement of all four bits on the 8 elements of trace 1. On three axes it only rotates the three groups of four bits for the $8^3=512$ states with all three traces equal to 0. This is the zero fibre of the trace map $4096\to8$ of section 38.35. Section 38.35 itself does not use $\mathcal B_4$. It reads the four bits as the coefficients $b_3,b_2,b_1,b_0$, and in these coordinates squaring is not a rearrangement of the bits either, because $\zeta^3=1000$ goes to $\zeta^6=1100$. If the quarter turn of that section is meant to be a rotation of the label itself, the bridge (5) provides it and keeps the values that section 38.33 lists for $\mathbb F_4$ and $\mathbb F_2$.

**Composition.** Labels of matrix units can be rotated, but for 16 elements the rotation never respects the product of matrices. The reason does not depend on the bridge: with (S) the double step is the transposition, and the transposition is not the square of any automorphism or antiautomorphism, because such a square is an automorphism. Without (S) the numbers of fixed points rule it out. On the three axes of the book, squaring does not respect composition for any linear bijection, although it does for some nonlinear ones (Theorem 6(f)).

**A tempting argument that fails.** One might reason that a 4-cycle of the positions cannot respect composition because it destroys the pairing of positions on which composition rests. But each 4-cycle does preserve one pairing. For example $o_1\to i_1\to o_2\to i_2\to o_1$ preserves the division into $\lbrace o_1,o_2\rbrace$ and $\lbrace i_1,i_2\rbrace$, and $o_1\to o_2\to i_1\to i_2\to o_1$ preserves the division into $\lbrace o_1,i_1\rbrace$ and $\lbrace o_2,i_2\rbrace$. Composition needs both divisions, and only the four permutations in Theorem 7(b) preserve both.

## 5. Proof of Theorem 1

**(a)** The equation $Bg=\rho(g)B$, evaluated at $\beta_l$, says $g(\beta_l)=\beta_{\rho(g)l}$. So the first condition says exactly that $G$ permutes the basis $\lbrace\beta_l\rbrace$. Assume this. The vectors of $F^\Lambda$ that are fixed by all $\rho(g)$ are the vectors constant on the orbits of $G$ on $\Lambda$. They form a space whose dimension is the number of orbits. $B$ maps the field $F$ of all elements fixed by $G$ isomorphically onto this space, and $F$ has dimension 1. So there is one orbit. Since $\lvert\Lambda\rvert=n=\lvert G\rvert$, for any two positions exactly one $g$ takes the first to the second. Conversely a basis that is an orbit is permuted by $G$. A generator of a cyclic group $G$ then acts as one $n$-cycle.

**(b)** The Galois group of $K$ over $\mathbb F_2$ is cyclic of order $n$ with generator $\varphi$, and $B\varphi=\pi B$ gives $B\varphi^j=\pi^jB$. So (a) applies and $\pi$ is an $n$-cycle. Fix an $n$-cycle $\pi$ and a position $l_0$. If $B\varphi=\pi B$, then $\beta_{\pi^j(l_0)}=\varphi^j(\beta_{l_0})$. So $\beta_{l_0}$ is normal, and it determines $B$. Conversely let $\beta$ be normal. Then $\beta_{\pi^j(l_0)}=\varphi^j(\beta)$ is well defined, because $\pi$ and $\varphi$ have order $n$, and it defines a bridge with $B\varphi=\pi B$. So for each of the $(n-1)!$ cycles there are $\nu(n)$ bridges, and a bridge determines its $\pi$.

**(c)** By the normal basis theorem there is a normal element $\beta$. (For $n=2^k$ this follows directly from Theorem 2(a).) Let $A=\mathbb F_2[x]/(x^n-1)$ act on $K$, with $x$ acting as $\varphi$. Then $K=A\beta$. Both sides have $2^n$ elements, so $u\mapsto u\beta$ is a bijection from $A$ to $K$. Let $B$ and $B'$ be bridges with the same $\pi$ and let $c=B'^{-1}B$, a linear bijection of $K$ that commutes with $\varphi$. Then $c(\beta)=u\beta$ for some $u\in A$. The maps $c$ and $u$ commute with $\varphi$ and agree at $\beta$, so they agree on $A\beta=K$. In the same way $c^{-1}$ is the action of some $u'\in A$, and $uu'=1$. So $B'=Bu^{-1}$ with a unit $u$. The unit is unique because $A$ acts faithfully. Conversely $Bu^{-1}\varphi=B\varphi u^{-1}=\pi Bu^{-1}$ for every unit $u$. With (b), $\nu(n)=\lvert A^\times\rvert$.

**(d)** The basis elements are the conjugates of $\beta_{l_0}$, so $\sum_l\beta_l=\mathrm{Tr}(\beta_{l_0})\in\mathbb F_2$. The sum is not 0 because the $\beta_l$ are independent. So it is 1, which says $B(1)=\mathbf 1$. Conjugate elements have the same trace, so $\mathrm{Tr}(\beta_l)=1$ for all $l$, and $z=\sum_ly_l\beta_l$ gives $\mathrm{Tr}(z)=\sum_ly_l$. ∎

## 6. Proof of Theorem 2

**(a)** Let $N=\varphi+1$ as a linear map of $K$. Since $n$ is a power of 2, $N^n=\varphi^n+1=0$, and in $\mathbb F_2[x]$

$$
1+x+\dots+x^{n-1}=\frac{x^n+1}{x+1}=(x+1)^{n-1},
$$

so $\mathrm{Tr}=N^{n-1}$. Let $\mathrm{Tr}(z)=1$. Suppose $\sum_jc_jN^jz=0$ with $0\le j<n$ and not all $c_j=0$, and let $j_0$ be the least $j$ with $c_j\ne0$. Applying $N^{n-1-j_0}$ gives $N^{n-1}z=0$, a contradiction. So the $n$ elements $z,Nz,\dots,N^{n-1}z$ are independent. They lie in the span of the $n$ conjugates of $z$, which is therefore $K$, and $z$ is normal. If $\mathrm{Tr}(z)=0$, the conjugates of $z$ add up to 0 and are dependent. The trace is given by a polynomial of degree $2^{n-1}<2^n$, so it is a nonzero linear form and takes the value 1 exactly $2^{n-1}$ times. Theorem 1(b) gives the number of bridges.

**(b)** Each normal basis contains $n=2^k$ normal elements, so there are $2^{n-1}/2^k$ of them. If $\mathrm{Tr}(z)=1$, then $z$ has $n$ different conjugates, so its minimal polynomial has degree $n$, and its coefficient at $x^{n-1}$ is $\mathrm{Tr}(z)=1$. Conversely a root of such a polynomial lies in $K$ and has trace 1, and its conjugates are all the roots.

**(c)** $B\varphi^{2^j}=\pi^{2^j}B$. The subfield with $2^{2^j}$ elements consists of the elements fixed by $\varphi^{2^j}$, and it goes onto the words fixed by $\pi^{2^j}$. For $2^j=n/2$ the permutation $\pi^{n/2}$ has order 2 and no fixed position. The set of words fixed by a permutation determines its cycles: two positions lie in the same cycle if and only if every fixed word has equal bits there, since otherwise the indicator of one cycle separates them. So the fixed words of $\pi^{n/2}$ form $\Delta$ if and only if $\pi^{n/2}$ and $\sigma$ have the same cycles. Both have only cycles of length 2, so then they are equal.

**(d)** By (c), $B(z)$ has equal bits at $l$ and $\pi^{n/2}(l)$ for $z$ in the subfield. So $z=\sum_ly_l\beta_l$, summed over one position from each pair, is $\sum y_l(\beta_l+\varphi^{n/2}(\beta_l))$, because $\beta_{\pi^{n/2}(l)}=\varphi^{n/2}(\beta_l)$. So the $n/2$ elements $\beta_l+\varphi^{n/2}(\beta_l)$ of the subfield span it, and they form a basis, because its dimension is $n/2$. This proves the statement on $B'$ and its basis. $B'$ turns squaring into the permutation of the pairs induced by $\pi$, so it satisfies (P). The map $t(z)=z+\varphi^{n/2}(z)$ has values in the subfield, because $\varphi^{n/2}$ fixes $t(z)$. Its kernel is the subfield, which has dimension $n/2$. So its image has dimension $n/2$ and is the whole subfield, and each value is taken $2^{n/2}$ times. The trace from the subfield to $\mathbb F_2$ satisfies

$$
\sum_{i<n/2}\varphi^i\bigl(\beta+\varphi^{n/2}(\beta)\bigr)=\mathrm{Tr}(\beta).
$$

By (a), applied to $K$ and to the subfield, $\beta$ is normal if and only if $t(\beta)$ is.

**(e)** Put $\beta_k=B_k^{-1}(e_0)$. By Theorem 1(b) and by (d), coherent sequences correspond to sequences of normal elements $\beta_k\in K_k$ with $t_k(\beta_k)=\beta_{k-1}$, where $t_k(z)=z+\varphi^{2^{k-1}}(z)$. By (d) such a sequence can be chosen step by step, starting with $\beta_0=1$.

Let $A_k=\mathbb F_2[x]/(x^{2^k}-1)$. For $u\in A_k$ let $\bar u$ be its image in $A_{k-1}$. Then $t_k(uz)=\bar u t_k(z)$, because $\varphi$ commutes with $t_k$ and $\varphi^{2^{k-1}}=1$ on $K_{k-1}$. Let $(\beta_k)$ and $(\beta'_k)$ be two sequences. By Theorem 1(c) there is exactly one unit $u_k\in A_k$ with $\beta'_k=u_k\beta_k$. Applying $t_k$ gives $\beta'_{k-1}=\bar u_k\beta_{k-1}$, so $\bar u_k=u_{k-1}$. Conversely, units with $\bar u_k=u_{k-1}$ for all $k$ carry coherent sequences to coherent sequences. With $T=x-1$ we have $A_k=\mathbb F_2[T]/(T^{2^k})$. A sequence of elements $u_k\in A_k$ with $\bar u_k=u_{k-1}$ is the same as a power series in $T$, and the $u_k$ are units if and only if the constant term is 1, that is, if and only if the power series is a unit. ∎

## 7. Proof of Theorem 3

As in the proof of Theorem 2(d), now for any $n=2h$, the map $t$ is onto $K'$ with kernel $K'$, so each value is taken $2^h$ times.

**(a)** At $\beta_{o_j}$ condition (S) says $\varphi^h(\beta_{o_j})=\beta_{i_j}$. At $\beta_{i_j}$ it then holds because $\varphi^{2h}=1$. Let $a_1,\dots,a_h\in K$, put $a_j'=\varphi^h(a_j)$ and $s_j=t(a_j)=a_j+a_j'$. We have to show that the $2h$ elements $a_j,a_j'$ form a basis of $K$ if and only if the $s_j$ form a basis of $K'$. Let the $s_j$ be independent and $\sum_j(x_ja_j+y_ja_j')=0$. Since $t(a_j')=t(a_j)=s_j$, applying $t$ gives $\sum_j(x_j+y_j)s_j=0$. So $x_j=y_j$ for all $j$, hence $\sum_jx_js_j=0$ and all $x_j=0$. Conversely, if the $a_j,a_j'$ are independent, then so are the $h$ elements $s_j=a_j+a_j'$ of $K'$.

**(b)** $K'$ has the basis $s_j$, and $B(s_j)=e_{o_j}+e_{i_j}$. These words span $\Delta$. Write $1=\sum_jc_js_j$. Then $B(1)=(c,c)$. The ordered bases of $K'$ for which the vector 1 has the coordinates $c\ne0$ correspond to the linear isomorphisms $\mathbb F_2^h\to K'$ that take $c$ to 1. Their number is the same for all $c\ne0$, because $GL_h(\mathbb F_2)$ permutes the nonzero vectors transitively. By (a) each ordered basis $(s_j)$ comes from the same number $(2^h)^h$ of bridges.

**(c)** Let $\rho=B\varphi^hB^{-1}$ be a bit permutation. Its fixed words form $B(K')=\Delta$. As in the proof of Theorem 2(c), $\rho$ has the cycles $\lbrace o_j,i_j\rbrace$, so $\rho=\sigma$. If (D) and (P) hold, then $\rho=\pi^h$ is a bit permutation.

**(d)** This follows from (b) and Theorem 1(d).

**(e)** For (S) there are $g_h$ ordered bases $(s_j)$ and $2^h$ choices of $a_j$ for each $s_j$, which gives $2^{h^2}g_h$. By (b) a fraction $1/(2^h-1)$ of these bridges has $B(1)=\mathbf 1$. For (D), restrict $B$ to an isomorphism $K'\to\Delta$ that takes 1 to $\mathbf 1$. There are $g_h/(2^h-1)$ of them. Given the restriction, choose a basis of a complement of $K'$ in $K$. $B$ is bijective if and only if the images of these $h$ elements form a basis modulo $\Delta$. This gives $g_h$ ordered bases modulo $\Delta$ and $2^h$ words in each class, so $2^{h^2}g_h$ choices.

For (S) and (P) we count the $n$-cycles $\pi$ with $\pi^h=\sigma$. Such a cycle is $l_0\to l_1\to\dots\to l_{2h-1}\to l_0$ with $l_0=o_1$ and $l_{j+h}=\sigma(l_j)$. The positions $l_1,\dots,l_{h-1}$ contain one from each of the other $h-1$ pairs $\lbrace o_j,i_j\rbrace$, in any order. So there are $(2h-2)(2h-4)\cdots2=2^{h-1}(h-1)!$ such cycles, and each belongs to $\nu(n)$ bridges by Theorem 1(b). By (c) and (d) the conditions (D) and (P), and all three conditions, describe the same bridges.

For $n=6$ the ring $\mathbb F_2[x]/(x^6-1)=\mathbb F_2[x]/\bigl((x+1)^2(x^2+x+1)^2\bigr)$ has $2\cdot12=24$ units, so $\nu(6)=24$. For $n=2,4,8$ use $\nu(n)=2^{n-1}$.

**(f)** Let $B$ satisfy (S) and (P), and let $\rho$ commute with $\sigma$. Then $\rho B$ satisfies (S), and it satisfies (P) with $\rho\pi\rho^{-1}$. It has the same set of basis elements as $B$. If $\rho B=B$, then $\rho=1$. The permutations that commute with $\sigma$ form a group of order 8. So they divide the 16 bridges into two sets of 8. The normal basis is the same for all bridges in one set. By Theorem 2(b) there are $2^{4-1-2}=2$ normal bases. Each of them occurs, because any normal basis can be numbered along a cycle $\pi$ with $\pi^2=\sigma$. So each set belongs to one normal basis. The irreducible polynomials of degree 4 over $\mathbb F_2$ are $x^4+x+1$, $x^4+x^3+1$ and $x^4+x^3+x^2+x+1$, and the last two have the coefficient 1 at $x^3$. ∎

## 8. Proof of Theorem 4 and Corollary 5

**Theorem 4.** Let $\mathbb F_4=\lbrace0,1,\omega,\omega^2\rbrace$. By Theorem 3(a) and (b) the bridges with (D) and (S) correspond to the pairs $(a_1,a_2)=(\beta_{o_1},\beta_{o_2})$ for which $s_1=t(a_1)$, $s_2=t(a_2)$ is a basis of $\mathbb F_4$ with $s_1+s_2=1$. This means $\lbrace s_1,s_2\rbrace=\lbrace\omega,\omega^2\rbrace$. The basis is $a_1,a_1^4,a_2,a_2^4$, and $\mathrm{Tr}(a_j)=s_j+s_j^2=1$.

Write $a=a_1$. Then $s_2=s_1+1=s_1^2=t(a^2)$, so $a_2$ lies in $a^2+\mathbb F_4$. Since $a^8=a^2+t(a^2)=a^2+s_2$ and $\mathbb F_4=\lbrace0,1,s_2,s_2+1\rbrace$, this set is $\lbrace a^2,a^8,a^2+1,a^8+1\rbrace$, with four different elements.

*Case I: $a_2\in\lbrace a^2,a^8\rbrace$.* The basis is $a,a^2,a^4,a^8$, and $\varphi$ permutes it in one cycle. So (P) holds. By (S), $\pi^2=\sigma$. This is (2) with $\varepsilon=0$.

*Case II: $a_2\in\lbrace a^2+1,a^8+1\rbrace$.* Let $B^\circ$ be the bridge of the pair $(a_1,a_2+1)$. It has (D) and (S), because $t(a_2+1)=t(a_2)$, and it belongs to Case I. Let $\pi$ be its cycle and $\beta^\circ_l$ its basis. Since $(a_2+1)^4=a_2^4+1$, the bases differ by $\beta_l=\beta^\circ_l+c_l$ with $c_l=0$ at $o_1,i_1$ and $c_l=1$ at $o_2,i_2$. The cycle $\pi$ exchanges these two pairs of positions, because $a$ and $a^4$ stand at the first pair and $a^2$ and $a^8$ at the second. So $c_l+c_{\pi(l)}=1$, and

$$
\varphi(\beta_l)=\beta^\circ_{\pi(l)}+c_l=\beta_{\pi(l)}+c_{\pi(l)}+c_l=\beta_{\pi(l)}+1.
$$

Applying $B$ and using $B(1)=\mathbf 1$ gives $B(\varphi(\beta_l))=e_{\pi(l)}+\mathbf 1$. For $z=\sum_ly_l\beta_l$ this adds up to $B(z^2)=\pi(B(z))+(\sum_ly_l)\mathbf 1$, and $\sum_ly_l=\mathrm{Tr}(z)$ because all $\beta_l$ have trace 1. This is (2) with $\varepsilon=1$. Condition (P) fails, because $B(\varphi(\beta_l))$ has three bits equal to 1.

*Uniqueness and counting.* Put $z=\beta_l$ in (2). The right side is $e_{\pi(l)}$ for $\varepsilon=0$ and $e_{\pi(l)}+\mathbf 1$ for $\varepsilon=1$. These words have one and three bits equal to 1. So $B$ determines $\varepsilon$ and $\pi$. There are 16 bridges with (S) and (P), 8 for each of the two cycles with $\pi^2=\sigma$, by Theorems 1(b), 2(a) and 3(e). These are the bridges of Case I. The map $B\mapsto B^\circ$ is a bijection from Case II to Case I, with inverse $a_2\mapsto a_2+1$, and it keeps $\pi$. So Case II also has 8 bridges for each cycle.

*The two normal bases.* Let $O=\lbrace a,a^2,a^4,a^8\rbrace$. Then $O+1$ is the set of conjugates of $a+1$. So $O+1$ is equal to $O$ or disjoint from it. If $a+1\in O$, then $a+1$ is $a^2$, $a^4$ or $a^8$. The equation $a+1=a^4$ would give $s_1=1$. The equation $a+1=a^2$ implies $a\in\mathbb F_4$, and $a+1=a^8$ gives $a^2+1=a^{16}=a$ after squaring, which is the same equation. But $a\notin\mathbb F_4$ because $t(a)\ne0$. So $O$ and $O+1$ are disjoint. Since $\mathrm{Tr}(1)=0$, all their elements have trace 1. So together they are the 8 elements of trace 1, and by Theorem 2(a) and (b) they are the two normal bases. In Case I both pairs lie in $O$. In Case II, $\beta_{o_1},\beta_{i_1}\in O$ and $\beta_{o_2},\beta_{i_2}\in O+1$.

*The modified bridge.* From $\beta^\circ_l=\beta_l+c_l$ we get $(B^\circ)^{-1}(y)=B^{-1}(y)+y_{o_2}+y_{i_2}$. For $y=B(z)$ this says $B^\circ(z+\lambda(z))=B(z)$. Since $B^\circ(1)=\mathbf 1$, this is $B^\circ(z)=B(z)+\lambda(z)\mathbf 1$, which is (3). The linear form $\lambda$ vanishes on $\mathbb F_4$, because $B(\mathbb F_4)=\Delta$. It is not zero, because $\lambda(a_2)=1$. So $B$ and $B^\circ$ agree exactly on the 8 elements with $\lambda(z)=0$. Any bridge with (P) is different from $B$, and two different linear maps agree on a proper subspace, which has at most 8 elements. ∎

**Corollary 5.** In this field $\zeta^4=\zeta+1$, and further

```math
\begin{aligned}
\zeta^6&=\zeta^3+\zeta^2,&\zeta^7&=\zeta^3+\zeta+1,&\zeta^9&=\zeta^3+\zeta,&\zeta^{11}&=\zeta^3+\zeta^2+\zeta,\\
\zeta^{12}&=\zeta^3+\zeta^2+\zeta+1,&\zeta^{13}&=\zeta^3+\zeta^2+1,&\zeta^{14}&=\zeta^3+1,&\zeta^{15}&=1.
\end{aligned}
```

The inverse of (1) is $b_3=y_3+y_2+y_1+y_0$, $b_2=y_1+y_0$, $b_1=y_2+y_1$, $b_0=y_2+y_1+y_0$. So the basis elements at the places $3,2,1,0$ are $\zeta^3,\zeta^7,\zeta^{12},\zeta^{13}$. Since $(\zeta^3)^4=\zeta^{12}$ and $(\zeta^7)^4=\zeta^{28}=\zeta^{13}$, (S) holds by Theorem 3(a). This is the first equation in (4). Moreover $\mathcal B_4(1)=1111$, so (D) holds by Theorem 3(b).

Squaring the basis elements gives $\zeta^6=\zeta^{13}+1$, $\zeta^{14}=\zeta^3+1$, $\zeta^{24}=\zeta^9=\zeta^7+1$ and $\zeta^{26}=\zeta^{11}=\zeta^{12}+1$. So $\varphi(\beta_3)=\beta_0+1$, $\varphi(\beta_2)=\beta_3+1$, $\varphi(\beta_1)=\beta_2+1$ and $\varphi(\beta_0)=\beta_1+1$ if the $\beta$ are numbered by their places. As $\mathcal B_4(1)=1111$, this is (2) with $\varepsilon=1$ and with the cycle $3\to0\to1\to2\to3$ of the places, which acts on words as $R$. All basis elements have trace 1, so $\mathrm{Tr}(z)=y_3+y_2+y_1+y_0=b_3$. This is the rest of (4).

Here $o_2$ and $i_2$ are the places 2 and 0, so $\lambda(z)=y_2+y_0=b_2+b_1$. Then (3) is (5), and the properties of $\mathcal B_4^\circ$ follow from Theorem 4. Its basis elements at the places $3,2,1,0$ are $\zeta^3,\zeta^9,\zeta^{12},\zeta^6$, the primitive fifth roots of unity. ∎

## 9. Proof of Theorem 6

**Lemma 8.** Let $T$ be the linear map on matrices that is given by a permutation $\theta$ of $X\times X$, that is, $T(E_{ab})=E_{\theta(a,b)}$. Then $T$ is an automorphism if and only if $\theta(a,b)=(\tau a,\tau b)$ for a permutation $\tau$ of $X$, and an antiautomorphism if and only if $\theta(a,b)=(\tau b,\tau a)$ for a permutation $\tau$ of $X$.

*Proof.* Let $T$ be an automorphism. $T(E_{aa})$ is a matrix unit whose square is itself, so it lies on the diagonal. Hence $\theta(a,a)=(\tau a,\tau a)$ with an injective map $\tau$. Applying $T$ to $E_{aa}E_{ab}E_{bb}=E_{ab}$ shows that $\theta(a,b)$ has row $\tau a$ and column $\tau b$. If $T$ is an antiautomorphism, apply this to $T$ followed by the transposition. The converse statements follow from the product rule for matrix units. ∎

**(a)** Suppose that $T_B^j$ respects composition and $v(j)<v(h)$. The greatest common divisor of $j$ and $2h$ divides $h$: this is clear for its odd part, and the exponent of 2 in it is $v(j)<v(h)$. So $jm\equiv h$ modulo $2h$ has a solution $m\ge1$. Then $jm$ is an odd multiple of $h$, so $v(j)+v(m)=v(h)$ and $m$ is even. Since $\varphi^{2h}=1$, $(T_B^j)^m=T_B^h$, and by $B\varphi^h=\sigma B$ this is the transposition. But an even power of an automorphism or antiautomorphism is an automorphism, and the transposition is not. This is a contradiction.

For even $h$ take $j=1$. For $n=2^k$ we have $h=2^{k-1}$, so $v(j)\ge v(h)$ means that $h$ divides $j$.

**(b)** Write $h=2^vh'$ with $h'$ odd. Let $\gamma$ be a normal element of the field with $2^{h'}$ elements, which exists by the normal basis theorem. Let $\delta$ be an element of trace 1 in the field with $2^{2^{v+1}}$ elements, normal by Theorem 2(a). Both fields are subfields of $K$. The $n$ products $\varphi^i(\gamma)\varphi^e(\delta)$ with $i\in\mathbb Z/h'$ and $e\in\mathbb Z/2^{v+1}$ span a subring of $K$ that contains both fields. A finite subring of a field is a field, and its degree is divisible by $h'$ and by $2^{v+1}$, so by $n$. So the products span $K$, and they form a basis.

Number the positions by the pairs $(i,e)$. Squaring takes $(i,e)$ to $(i+1,e+1)$, so (P) holds. Let the positions $(i,e)$ with $0\le e<2^v$ carry the bits of $a$, and let the position paired with $(i,e)$ by the swap be $(i,e+2^v)$. The map $\varphi^h$ takes $(i,e)$ to $(i+h,e+h)=(i,e+2^v)$, because $h'$ divides $h$ and $h=2^vh'\equiv2^v$ modulo $2^{v+1}$. So (S) holds.

The map $\varphi^{2^v}$ takes $(i,e)$ to $(i+2^v,e+2^v)$. It takes the bit of $a$ at $(i,e)$ to the bit of $b$ paired with $(i+2^v,e)$, and it takes the bit of $b$ paired with $(i,e)$ to the bit of $a$ at $(i+2^v,e)$. So on words it is $(a,b)\mapsto(\alpha b,\alpha a)$, where $\alpha$ is the bit permutation $(i,e)\mapsto(i+2^v,e)$ of $X$. By Lemma 8, $T_B^{2^v}$ is an antiautomorphism. If $v(j)\ge v$, then $T_B^j$ is a power of it and respects composition.

**(c)** The map $\varphi^j$ fixes the elements of the largest subfield of $K$ whose degree divides $j$. Their number is $2^{\gcd(j,n)}$. Let $T_B$ respect composition, with $\theta=B\varphi B^{-1}$ as in Lemma 8. If $\theta(a,b)=(\tau a,\tau b)$, then $\theta$ has $f^2$ fixed points, where $f$ is the number of fixed points of $\tau$. But $\varphi$ has 2 fixed points, and 2 is not a square. So $\theta(a,b)=(\tau b,\tau a)$, and $T_B$ is an antiautomorphism.

Now let $h$ be even. Then 4 divides $n$, so $\varphi^2$ has 4 fixed points and $\varphi^4$ has 16. Since $\theta^2(a,b)=(\tau^2a,\tau^2b)$ and $\theta^4(a,b)=(\tau^4a,\tau^4b)$, $\tau^2$ has 2 fixed points and $\tau^4$ has 4. So $\tau^2$ has exactly one cycle of length 2. But a cycle of $\tau$ of odd length $c$ is one cycle of length $c$ in $\tau^2$, and a cycle of even length $c$ splits into two cycles of length $c/2$. So the cycles of length 2 in $\tau^2$ come in pairs from the cycles of length 4 in $\tau$, and their number is even. This is a contradiction. If $h$ is odd, (b) with $v=0$ gives a bridge for which $T_B$ respects composition.

**(d)** The $h$-th power of the map given by squaring is the transposition for the index set $X^m$, and its $2h$-th power is the identity. So the proof of (a) applies with $j=1$.

**(e)** Let $\Phi$ be the squaring of all components on $K^m$. By the proof of Theorem 2(a), $N=\varphi+1$ satisfies $N^n=0$ and $N^{n-1}\ne0$ on $K$, which has dimension $n$. So $\varphi$ is a single Jordan block of size $n$ with eigenvalue 1, and $\Phi$ consists of $m$ such blocks. Suppose that $\theta=B\Phi B^{-1}$ has one of the forms of Lemma 8, with $X^m$ in place of $X$. Since $\theta$ is linear, $\theta(0,0)=(0,0)$ gives $\tau0=0$, and setting $a=0$ or $b=0$ shows that $\tau$ is linear. The space $X^m$ has dimension $hm$. From $\theta^n=1$ with even $n$ we get $\tau^n=1$, so $\tau$ is a sum of Jordan blocks with eigenvalue 1 and sizes $c_1,\dots,c_r\le n$, with $\sum c_i=hm$.

*Automorphism.* Here $\theta$ is the direct sum of two copies of $\tau$ and has $2r$ blocks. So $2r=m$ and $m$ is even.

*Antiautomorphism.* The fixed vectors of $\theta$ are the $(a,\tau a)$ with $\tau^2a=a$. So the kernel of $(\tau+1)^2$ has dimension $m$. This dimension is $\sum_i\min(c_i,2)$. Since $1\le c_i\le n=2h$ and $h\ge2$, we have $\min(c_i,2)\ge c_i/h$, with equality only for $c_i=2h$. The sum of the right sides is $m$. So all $c_i=2h$, and $hm$ is a multiple of $2h$. Again $m$ is even.

Conversely let $m$ be even and let $\tau$ have $m/2$ blocks of size $n=2h$. Then two copies of $\tau$ have $m$ blocks of size $n$. The map $\theta(a,b)=(\tau b,\tau a)$ satisfies $\theta^n=1$, since $n$ is even and $\tau^n=1$. It has $\dim\ker(\tau+1)^2=m$ independent fixed vectors, so it has $m$ blocks, each of size at most $n$, on a space of dimension $nm$. So all have size $n$. In both cases $\theta$ and $\Phi$ have the same Jordan form, and a linear bijection $B$ with $B\Phi=\theta B$ exists.

**(f)** For $n=4$ and $m=3$ the map $\Phi$ on $\mathbb F_{16}^3$ has $2^3=8$ fixed points, $\Phi^2$ has $4^3=64$, and $\Phi^4=1$. So $\Phi$ has 8 cycles of length 1, 28 of length 2 and 1008 of length 4. The set $X^3$ has 64 elements. Let $\tau$ be a permutation of it with 8 fixed points and 14 cycles of length 4, and let $\theta(a,b)=(\tau b,\tau a)$. Its fixed points are the pairs $(a,\tau a)$ with $\tau^2a=a$, and there are 8 of them. $\theta^2(a,b)=(\tau^2a,\tau^2b)$ has $8^2=64$ fixed points, and $\theta^4=1$. So $\theta$ has the same cycle lengths as $\Phi$, and there is a bijection $B$ with $B\Phi=\theta B$. By Lemma 8 it makes squaring an antiautomorphism. ∎

## 10. Proof of Theorem 7

**(a)** Let the bit permutation $\rho$ be an automorphism on matrix units. By Lemma 8, $\rho(a,b)=(\tau a,\tau b)$. Since $\rho$ is linear, $\tau0=0$. So $\rho$ maps $X\times\lbrace0\rbrace$ to itself, and it permutes the positions $o_j$ among themselves, say by $\alpha$. Then $\tau$ is the bit permutation $\alpha$, and $\rho$ permutes the $i_j$ in the same way. If $\rho$ is an antiautomorphism, then $\sigma\rho$ is an automorphism. The converse is Lemma 8. There are $h!$ choices of $\alpha$, and the two kinds are different because the first maps the positions $o_j$ to themselves and the second does not.

A permutation of the first kind is not an $n$-cycle, since it preserves the set of the $o_j$. Let $\rho$ be of the second kind. Its square is $(a,b)\mapsto(\alpha^2a,\alpha^2b)$, and $\rho$ exchanges the set of the $o_j$ with the set of the $i_j$. So $\rho$ is an $n$-cycle if and only if $\alpha^2$ is a single cycle on the $h$ bits. This holds if and only if $\alpha$ is a single cycle and $h$ is odd.

**(b)** The first statement is (a) with $h=2$. Permutations of the four positions permute the three divisions into two pairs, and those that fix all three divisions are the identity and the three products of two disjoint transpositions. A 4-cycle is not one of these, but its square is. So it acts on the three divisions as a permutation of order 2, which fixes exactly one. It maps the cycles of its square to such cycles, so this is the division that it fixes. ∎

## 11. Literature and what is new

Sources marked † were not consulted. They are cited for well-known results as quoted in later papers, or only for their subject.

- **Normal bases.** The normal basis theorem and the number of normal elements as the number of units of $\mathbb F_q[x]/(x^n-1)$ are classical: R. Lidl and H. Niederreiter, *Finite Fields*, second edition, Cambridge University Press, 1997, Theorems 2.35 and 3.73, [doi:10.1017/CBO9780511525926](https://doi.org/10.1017/CBO9780511525926)†. T. Hyde, *Normal elements in finite fields*, [arXiv:1809.02155](https://arxiv.org/abs/1809.02155), gives the history of the count. It cites Ore, who attributed the problem to Eisenstein and the first complete solution to Hensel. For every finite Galois extension his Theorem 2 states that the units of the group algebra act freely and transitively on the normal elements. He credits it to A. O'Desky and J. Rosen. Theorem 1(c) is the case of $K$ over $\mathbb F_2$, read on bridges.
- **Squaring as a rotation.** In a normal basis squaring rotates the coordinates by one place. This is used in hardware for finite fields, for example in J. K. Omura and J. L. Massey, *Computational method and apparatus for finite field arithmetic*, [US patent 4,587,627](https://patents.google.com/patent/US4587627) (1986). The patent also notes that 1 is then represented by the word with all bits equal to 1, which is the first half of Theorem 1(d). Another example is T. Itoh and S. Tsujii, *A fast algorithm for computing multiplicative inverses in $GF(2^m)$ using normal bases*, Inform. and Comput. 78 (1988), 171–177, [doi:10.1016/0890-5401(88)90024-7](https://doi.org/10.1016/0890-5401%2888%2990024-7)†. Theorem 1(a) adds the converse, which follows directly from the definitions.
- **The trace criterion.** Theorem 2(a) is a special case of a criterion for cyclic extensions of degree $p^a$ in characteristic $p$, which Hyde attributes to S. Perlis, *Normal bases of cyclic fields of prime-power degree*, Duke Math. J. 9 (1942), 507–517, Theorem 1, [doi:10.1215/S0012-7094-42-00938-4](https://doi.org/10.1215/S0012-7094-42-00938-4)†. General Galois groups are the subject of C. C. Faith, *Galois extensions in which every element with regular trace is a normal basis element*, Proc. Amer. Math. Soc. 9 (1958), 222–229, [doi:10.1090/S0002-9939-1958-0095859-X](https://doi.org/10.1090/S0002-9939-1958-0095859-X)†. [The note on the Gray code](frobenius-filtration-gray-code.md) derives the criterion for degree $p^a$ from the list of all invariant subspaces. The Lean library [trureturing](https://github.com/the-omega-institute/trureturing) states and proves the trace criterion for every finite Galois extension in characteristic $p$ whose group is a $p$-group: [`linearIndependent_conjugates_iff_trace_ne_zero`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/FiniteGroups/GroupAlgebra/PGroupNormalTrace.lean#L52). For $p=2$ and $K$ over $\mathbb F_2$ this is the first sentence of Theorem 2(a). At the linked commit the library does not list this theorem among its frozen declarations.
- **Towers.** Sequences of elements that are compatible under relative traces in towers of finite fields are studied in A. Scheerhorn, *Trace- and norm-compatible extensions of finite fields*, Appl. Algebra Engrg. Comm. Comput. 3 (1992), 199–209, [doi:10.1007/BF01268660](https://doi.org/10.1007/BF01268660)†. Theorem 2(d) and (e) are routine consequences of the trace criterion.
- **Mathlib** contains the normal basis theorem for finite Galois extensions, [`IsGalois.normalBasis`](https://github.com/leanprover-community/mathlib4/blob/56a005855ea17e0b0958f73ec801ae140b0a1679/Mathlib/FieldTheory/Galois/NormalBasis.lean#L121).

Theorems 3, 4, 6 and 7 and Corollary 5 are elementary. They concern the particular reading of field elements as labels of matrix units. This note adds the counts for (D), (S) and their combinations, the exact correction term $\varepsilon\cdot\mathrm{Tr}(z)\cdot\mathbf 1$ for 16 elements, the analysis of $\mathcal B_4$ and its modification, and the conditions on $h$ and $m$ in Theorem 6. We found no earlier source for them. The search was short, and no priority is claimed. Apart from the clause of Theorem 2(a) named above, nothing in this note is checked in Lean. The theorems rest on the written proofs.

## 12. Finite checks

The program [squaring-on-matrix-unit-labels.py](squaring-on-matrix-unit-labels.py) uses only the Python standard library and exact arithmetic, reads no files and uses no random numbers. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch38-structure-theorems/squaring-on-matrix-unit-labels.py
```

It prints `ok   <claim>` or `FAIL <claim>: got ..., expected ...` for every check and ends with `105 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 3 seconds of processor time on one core.

| Statement | Range checked |
| --- | --- |
| Theorem 1 | all bases that squaring permutes, for $n=2,3,4,5$; the same with cubes over $\mathbb F_3$ for 9 and 27 elements; $\nu(n)$ against the number of units for $n\le10$; the action of the units for $n=3,4,6,8$; (d) for all 48 bridges with $n=4$, and the parity statement for the 128 normal elements with $n=8$ |
| Theorem 2(a) | $n=1,2,4,8,16$, all elements; for $n=3,5,6,7,9,10$ the criterion fails |
| Theorem 2(b) to (e) | $n=8$: the 16 polynomials, the subfields, the folding to 16 elements for all 128 normal elements, the relation $t(uz)=\bar u t(z)$ for all $u$ and $z$; coherent sequences up to 256 elements; (c) for all 48 bridges with $n=4$, with the example after the theorem |
| Theorem 3 | $n=4$: all 20160 bridges, every condition tested from its definition; $n=2,4,6$: all $2^{nh}$ choices of $(a_1,\dots,a_h)$; the number of cycles with $\pi^h=\sigma$ for $n=2,4,6,8$ |
| Theorem 4 | all 32 bridges, with a search over all 24 permutations and both values of $\varepsilon$ |
| Corollary 5 | all 16 elements; the count 512 on three axes |
| Lemma 8 | all permutations of the matrix units of size 2 and 3 |
| Theorem 6(a) | $n=4$: the 96 bridges with (S), and all 720 permutations of the labels that have the cycle lengths of squaring and the swap as their square; the congruence for $h\le40$ |
| Theorem 6(b) | the bridge of the proof for $h\le6$, with the exact set of exponents $j$ |
| Theorem 6(c) | $h\le7$, through the numbers of fixed points of all possible $\tau$ |
| Theorem 6(d) to (f) | three axes with $\mathcal B_4$ and with $\mathcal B_4^\circ$; all Jordan types for $n=4$, $m\le7$ and for $n=8$, $m\le4$; explicit bijections for $n=4$, $m=2$; the cycle lengths for $n=4$, $m=3$ |
| Theorem 7 | all permutations of the positions for $h\le4$ |

In the table of Theorem 3 the first row is the standard formula for $\lvert GL_n(\mathbb F_2)\rvert$, confirmed by enumeration only for $n=2$ and $n=4$. For $n=6$ the entries for (D) and (P) come from the formulas; $\nu(6)=24$ is checked. For $n=8$ all entries come from the formulas; $\nu(8)=128$ and the number 48 of cycles with $\pi^4=\sigma$ are checked. For $n=8$ the one-step map of the bridges with (D) and (S) but not (P) is not classified here, and Theorem 4 makes no statement about it. The computation covers only the listed degrees and numbers of axes. The theorems are proved above for all of them, and no proof uses the computation. The statements about the literature in Section 11 are not checked.
