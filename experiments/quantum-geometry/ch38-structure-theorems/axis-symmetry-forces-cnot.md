# When the symmetry of the axes forces CNOT

An entry of an $8\times8$ table is a pair $(g,p)$ of binary vectors of length 3, one bit of each for every axis. Chapter 38 of *Geometric Intuition for Quantum Computing* applies the gate CNOT, $(g,p)\mapsto(g+p,p)$, on every axis. This moves the diagonal $g=p$ of the table to the row $g=0$ and is undone by applying it again. For three axes there are 168 linear maps with these two properties. This note asks what singles out CNOT. Symmetry under all permutations of the axes does it if the number of axes is odd. For an even number of axes no group of permutations is enough. The main result is a criterion that decides for every group of permutations whether it leaves only CNOT, with exact counts for several families. For three axes only the full group $S_3$ is enough. For seven axes a group with 21 elements suffices. Some conditions work without any symmetry. If the map acts on each axis separately, then CNOT is the only possibility, even if the map is not assumed to be linear.

## 1. The question

[Section 38.27.1](https://github.com/the-omega-institute/trureturing-books/blob/22b334f264b1183e96ff3a58799ca02dc5283899/books/quantum-geometry/en/ch38-s27-quaternary-quantum-spacetime-and-binary-decoherence-definition.md#sec-ch38-27-1) of the book writes the pair of bits on axis $i$ as the base-four digit $q_i=2g_i+p_i$. The diagonal entries $g=p$ of the table are the words with all digits in $\lbrace0,3\rbrace$. The section then replaces $q_i$ by $2(g_i\oplus p_i)+p_i$, which is the map

$$
0\mapsto0,\qquad 3\mapsto1,\qquad 1\mapsto3,\qquad 2\mapsto2
$$

on each digit. It is an involution, that is, it is its own inverse, and it takes the digits $\lbrace0,3\rbrace$ to $\lbrace0,1\rbrace$. The eight diagonal entries become the eight words with digits 0 and 1. The book defines this map and does not discuss alternatives.

Two notes in this directory contain a part of the answer. Theorem G of [the note on address layouts](address-layout-group.md) lists the linear involutions that take the diagonal to the row $g=0$, and finds those that commute with all permutations of the axes. Theorems 2 and 5 of [the note on field structures](swap-compatible-field-structures.md) do this over every commutative ring, and count over finite fields the maps that commute with the full permutation group or with the cyclic shift of the axes. These facts are proved again below in a shorter way, so that this note can be read alone. The present note answers the following questions.

1. Which groups of permutations of the axes leave only CNOT, and how many maps do the others leave?
2. Which conditions single out CNOT without any symmetry?
3. What happens if the map is not assumed to be linear, or not assumed to be an involution?

## 2. Definitions

**The space.** Let $n\ge1$ be the number of axes and $V=\mathbb F_2^n\oplus\mathbb F_2^n$ with elements $(g,p)$, where $g$ and $p$ are column vectors. The digit on axis $i$ is $q_i=2g_i+p_i\in\lbrace0,1,2,3\rbrace$. So $V$ is also the set $\lbrace0,1,2,3\rbrace^n$ of words. Put

- $\Delta=\lbrace(g,g):g\in\mathbb F_2^n\rbrace$, the *diagonal*. As a set of words it is $\lbrace0,3\rbrace^n$;
- $Q=\lbrace(0,p):p\in\mathbb F_2^n\rbrace$, the *zero row*. As a set of words it is $\lbrace0,1\rbrace^n$.

Since $(g,p)=(g,g)+(0,g+p)$, we have $V=\Delta\oplus Q$.

**Bridges.** A *bridge* is a linear map $L:V\to V$ with $L^2=1$ and $L(\Delta)=Q$. The map $\mathrm{CNOT}:(g,p)\mapsto(g+p,p)$ is a bridge. On every digit it is the map of Section 1. (In [the note on squaring](squaring-on-matrix-unit-labels.md) the word bridge has another meaning.) If another field or ring $k$ is used, $V=k^n\oplus k^n$ with the same formulas for $\Delta$ and $Q$, and a bridge is $k$-linear. Linear maps on $V$ are written as $2\times2$ block matrices that act on columns with the entries $g$ and $p$.

**Symmetry.** The symmetric group $S_n$ acts on $V$ by permuting the axes, $\gamma(g,p)=(P_\gamma g,P_\gamma p)$ with the permutation matrix $P_\gamma$. Let $\Gamma\le S_n$. A *$\Gamma$-bridge* is a bridge that commutes with every $\gamma\in\Gamma$. We say that $\Gamma$ *forces CNOT* if CNOT is the only $\Gamma$-bridge over $\mathbb F_2$.

**The ring $R_\Gamma$.** This is the ring of all $n\times n$ matrices $A$ over $\mathbb F_2$ with $AP_\gamma=P_\gamma A$ for all $\gamma\in\Gamma$. The condition says $A_{\gamma x,\gamma y}=A_{x,y}$ for all axes $x,y$ and all $\gamma$. An *orbital* is an orbit $O$ of $\Gamma$ on ordered pairs of axes. Its *orbital matrix* $N_O$ has the entry 1 at $(x,y)\in O$ and 0 elsewhere. So the orbital matrices form a basis of $R_\Gamma$. Let $I$ be the unit matrix and $J$ the matrix with all entries 1. Both lie in $R_\Gamma$, and $J^2=nJ$.

For an axis $x$ and an orbital $O$ with some element $(x,y)$, the set $\lbrace y:(x,y)\in O\rbrace$ is a *suborbit*. It is an orbit of the stabiliser of $x$. It is *nontrivial* if it is not $\lbrace x\rbrace$, and *self-paired* if $(y,x)\in O$ for all $(x,y)\in O$.

A group $\Gamma$ is *2-transitive* if it is transitive on ordered pairs of different axes.

## 3. Results

**Theorem 1 (all bridges).** Let $R$ be a ring, let $V=U\oplus W$ be a direct sum of $R$-modules, and let $\Gamma$ be a group that acts $R$-linearly on $V$ and maps $U$ and $W$ to themselves. Let $\mathcal B$ be the set of all $R$-linear maps $L$ on $V$ that satisfy $L^2=1$, $L(U)=W$ and commute with $\Gamma$.

- (a) $L\mapsto L\vert_U$ is a bijection from $\mathcal B$ onto the set of isomorphisms $T:U\to W$ that commute with $\Gamma$. The inverse map takes $T$ to $L_T(u+w)=T^{-1}w+Tu$.
- (b) $L\mapsto\lbrace v:Lv=v\rbrace$ is a bijection from $\mathcal B$ onto the set of $\Gamma$-stable submodules $F$ with $V=F\oplus U=F\oplus W$.
- (c) Let $\mathcal B$ be nonempty. An automorphism $\theta$ of $W$ that commutes with $\Gamma$ acts on $\mathcal B$ by conjugation with $D_\theta=\mathrm{id}_U\oplus\theta$. For any two elements of $\mathcal B$ exactly one $\theta$ carries the first to the second.
- (d) Let $k$ be a commutative ring and $V=k^n\oplus k^n$, with $\Delta$ and $Q$ as above. The bridges are exactly the maps

```math
L_A=\begin{pmatrix}A&-A\\A-A^{-1}&-A\end{pmatrix},\qquad A\in GL_n(k),
```

and different $A$ give different bridges. For $k=\mathbb F_2$ this is

```math
L_A=\begin{pmatrix}A&A\\A+A^{-1}&A\end{pmatrix},\qquad L_A(g,g)=(0,A^{-1}g),\qquad L_I=\mathrm{CNOT}.
```

  So there are $\lvert GL_n(\mathbb F_2)\rvert=\prod_{i < n}(2^n-2^i)$ bridges, that is, $1,6,168$ for $n=1,2,3$.
- (e) $L_A$ is a $\Gamma$-bridge if and only if $A$ commutes with $\Gamma$. Over $\mathbb F_2$ the $\Gamma$-bridges correspond to the units of $R_\Gamma$.

In words, a bridge over $\mathbb F_2$ is the same thing as a linear way of naming the $2^n$ diagonal entries by the $2^n$ entries of the zero row. By (c) all bridges are conjugate under maps that preserve $\Delta$ and $Q$. So for $n\ge2$ no property expressed only through $V$, $\Delta$ and $Q$ singles out CNOT. For $n=1$ it is the only bridge.

**Theorem 2 (2-transitive groups).** Let $n\ge2$, let $k$ be a commutative ring and let $\Gamma\le S_n$ be 2-transitive, for example $\Gamma=S_n$. The $\Gamma$-bridges over $k$ are the $L_A$ with $A=aI+bJ$, where $a$ and $a+nb$ are units of $k$. Over the field $\mathbb F_q$ of characteristic $\ell$ there are $(q-1)^2$ of them if $\ell\nmid n$ and $q(q-1)$ if $\ell\mid n$. For $n=1$ there are $q-1$. Over $\mathbb F_2$ this means:

- if $n$ is odd, CNOT is the only $\Gamma$-bridge;
- if $n$ is even, there are exactly two, CNOT and $L_{I+J}$. For $n=2$ the matrix $I+J$ exchanges the two axes. For $n\ge4$ it is not a permutation matrix.

**Theorem 3 (which groups force CNOT).** Let $\Gamma\le S_n$, and work over $\mathbb F_2$.

- (a) *Criterion.* $\Gamma$ forces CNOT if and only if $N_O^2=N_O$ and $N_ON_{O'}=N_{O'}N_O$ over $\mathbb F_2$ for all orbitals $O,O'$.
- (b) *Necessary conditions.* If $\Gamma$ forces CNOT, then $n$ is odd, $\Gamma$ is transitive on the axes, and every self-paired nontrivial suborbit has even length. If $n$ is even, then $L_{I+J}$ is a second $\Gamma$-bridge for every $\Gamma$.
- (c) *Groups with an abelian regular part.* Let $N$ be an abelian group of odd order $n$, let the axes be the elements of $N$, let $H\le\mathrm{Aut}(N)$, and let $\Gamma$ consist of the maps $x\mapsto h(x)+m$ with $h\in H$, $m\in N$. The map $x\mapsto2x$ permutes the $H$-orbits on $N$. If this permutation has cycles of lengths $c_1,\dots,c_s$, then the number of $\Gamma$-bridges is

$$
\prod_{j=1}^s(2^{c_j}-1).
$$

  So $\Gamma$ forces CNOT if and only if $2O=O$ for every $H$-orbit $O$. For $N=\mathbb Z/n$ this holds if and only if $2\in H$, where $H$ is viewed as a subgroup of $(\mathbb Z/n)^\times$. Hence for every odd $n$ the group of all maps $x\mapsto2^jx+m$ forces CNOT, and for $n>1$ the cyclic shifts alone do not.
- (d) *Transitivity on unordered pairs.* Let $n\ge3$ and let $\Gamma$ be transitive on unordered pairs of axes but not 2-transitive. Then $n\equiv3\pmod4$. There is exactly one $\Gamma$-bridge if $n\equiv7\pmod8$, and there are exactly three if $n\equiv3\pmod8$.
- (e) *Prime number of axes.* Let $n$ be an odd prime and $\Gamma$ transitive. Then $\Gamma$ forces CNOT if and only if $\Gamma$ is 2-transitive or, for a suitable labelling of the axes by $\mathbb Z/n$, $\Gamma$ consists of all maps $x\mapsto hx+m$ with $h\in H$ and $m\in\mathbb Z/n$, for a subgroup $H$ of $(\mathbb Z/n)^\times$ that contains 2.
- (f) *Three axes.* The number of $\Gamma$-bridges is 168 for the trivial group, 8 for a group generated by one transposition, 3 for the cyclic group of order 3 and 1 for $S_3$. The three bridges that commute with the cyclic shift $C$ are $L_I,L_C,L_{C^2}$.

Some values from (b) to (f) and Theorem 2:

| Axes | Group | Bridges |
| ---: | --- | ---: |
| 3 | cyclic shifts | 3 |
| 3 | $S_3$ | 1 |
| 4 | $S_4$ | 2 |
| 5 | cyclic shifts | 15 |
| 5 | dihedral group, order 10 | 3 |
| 5 | $x\mapsto ax+m$, order 20 | 1 |
| 7 | cyclic shifts | 49 |
| 7 | dihedral group, order 14 | 7 |
| 7 | $x\mapsto2^jx+m$, order 21 | 1 |
| 9 | cyclic shifts | 189 |
| 9 | $x\mapsto2^jx+m$, order 54 | 1 |

**Theorem 4 (conditions without symmetry).** For $n\ge1$ and $A\in GL_n(\mathbb F_2)$ the following are equivalent.

1. $A=I$, that is, $L_A$ is CNOT.
2. $L_A(g,g)=(0,g)$ for all $g$. The diagonal entry number $g$ goes to entry number $g$ of the zero row.
3. $L_A$ does not change the second component $p$.
4. $L_A$ fixes every point $(g,0)$.
5. $L_A$ maps every axis plane $V_i=\lbrace(g,p):g_j=p_j=0\text{ for }j\ne i\rbrace$ into itself.
6. $L_A$ commutes with the maps $(g,p)\mapsto(Pg,Pp)$ for all $P\in GL_n(\mathbb F_2)$.

Let $\lvert x\rvert$ be the number of ones in $x$, and write $(s,r)=L_A(g,p)$. Then $\lvert s\rvert=\lvert g+p\rvert$ holds for all $(g,p)$ if and only if $A$ is a permutation matrix. $L_A$ preserves the symplectic form $\omega((g,p),(g',p'))=g\cdot p'+p\cdot g'$ if and only if $A$ is symmetric.

**Theorem 5 (maps that act axis by axis).** Let $\pi\in S_n$, let $\tau_1,\dots,\tau_n$ be arbitrary maps of $\lbrace0,1,2,3\rbrace$ to itself, and let $\tau$ be the map of $\lbrace0,1,2,3\rbrace^n$ to itself with $\tau(x)_{\pi(i)}=\tau_i(x_i)$. Then $\tau^2=1$ and $\tau(\Delta)=Q$ hold if and only if $\pi^2=1$ and every $\tau_i$ is the map $0\mapsto0$, $1\mapsto3$, $2\mapsto2$, $3\mapsto1$.

If the axes stay in place, $\pi=1$, then CNOT is the only such map, for every $n$. If axes may be exchanged, there are as many maps as solutions of $\pi^2=1$ in $S_n$, for example four for $n=3$. Linearity is not assumed.

**Theorem 6 (what the hypotheses do).**

- (a) Let $\tau(v)=Lv+c$ be an affine map of $V$ with $\tau^2=1$ and $\tau(\Delta)=Q$. Then $c=0$.
- (b) There is a nonlinear map $\tau$ of the set $V$ to itself with $\tau^2=1$, $\tau(\Delta)=Q$ that commutes with $S_n$ if and only if $n\ge2$.
- (c) For $\Gamma\le S_n$ the number of invertible linear maps $L$ on $V$ that commute with $\Gamma$ and satisfy $L(\Delta)=Q$ is $\lvert R_\Gamma^\times\rvert^2\lvert R_\Gamma\rvert$. For $n=3$ and $\Gamma=S_3$ these are the four maps $(g,p)\mapsto(g+p,Dg+(D+I)p)$ with $D\in\lbrace0,I,J,I+J\rbrace$.
- (d) The number of all maps $\tau$ of the set $V$ to itself with $\tau^2=1$ and $\tau(\Delta)=Q$ is $(2^n-1)!\cdot T(4^n-2^{n+1}+1)$, where $T(m)$ is the number of permutations of $m$ objects that are their own inverse. This is 1 for $n=1$ and 15720 for $n=2$.

By (a), affine maps give nothing new. By (b) and (c), symmetry under $S_n$ for odd $n\ge3$ no longer leaves only CNOT if linearity or the condition $L^2=1$ is dropped.

## 4. What this says about section 38.27.1

**The zero test does not depend on the choice.** The first component of $L_A(g,p)$ is $A(g+p)$. It vanishes exactly for $g=p$. So for each of the 168 bridges on three axes the eight diagonal entries are the entries whose image has first component zero, and the test `((w ^ (w >> 1)) & 21) == 0` of the book decides this for the word $w=\sum_i(2g_i+p_i)4^i$.

**The names of the diagonal entries depend on it.** The bridge $L_A$ gives the diagonal entry $g$ the name $A^{-1}g$. The 168 bridges give 168 different namings. CNOT is the one that keeps every name (Theorem 4, condition 2).

**The distance shells depend on it.** The 64 words fall into shells of $8,24,24,8$ words by the number of axes with $g_i\ne p_i$. The first component of the image has this number of ones exactly for the six bridges that belong to permutation matrices.

**What singles out CNOT.** Consider all maps $\tau$ of the 64 words to themselves with $\tau^2=1$ and $\tau(\Delta)=Q$. Each of the following conditions leaves only CNOT.

- The map acts on each axis separately. It need not be assumed linear.
- It is linear and keeps $p$, or it is linear and keeps the names of the diagonal entries.
- It is linear and commutes with all permutations of the three axes.

Symmetry under the cyclic shift of the axes leaves three bridges. The other two rename the diagonal entries by a cyclic shift. On four axes even the full symmetric group leaves two. The first and the second condition work for any number of axes.

On words the bridge of the book is `w -> w ^ ((w & 21) << 1)`, because the bits $p_i$ stand at the even positions and are added to the bits $g_i$ one place higher.

Over a field with more than two elements no group of permutations of the axes leaves a single bridge, since $A=aI$ with $a\ne0$ is always allowed. The uniqueness is special to $\mathbb F_2$.

## 5. Proof of Theorem 1

(a) Let $L\in\mathcal B$. Since $L^2=1$, $L$ is bijective, so $T=L\vert_U:U\to W$ is an isomorphism. It commutes with $\Gamma$. Further $L(W)=L(L(U))=U$. For $w\in W$ we get $Lw\in U$ and $T(Lw)=L^2w=w$, so $Lw=T^{-1}w$. Hence $L=L_T$. Conversely let $T:U\to W$ be an isomorphism that commutes with $\Gamma$. Then $L_T$ is linear, commutes with $\Gamma$, satisfies $L_T(U)=T(U)=W$, and

$$
L_T^2(u+w)=L_T(T^{-1}w+Tu)=T^{-1}(Tu)+T(T^{-1}w)=u+w.
$$

(b) $L_T(u+w)=u+w$ holds if and only if $w=Tu$. So the fixed module of $L_T$ is the graph $F_T=\lbrace u+Tu:u\in U\rbrace$. It is $\Gamma$-stable, and $F_T\cap U=F_T\cap W=0$ because $T$ is injective. $F_T+U$ contains all $Tu$, hence $W$. $F_T+W$ contains all $u$, hence $U$. So $V=F_T\oplus U=F_T\oplus W$.

Conversely let $F$ be a $\Gamma$-stable submodule with $V=F\oplus U=F\oplus W$. Let $a:F\to U$ and $b:F\to W$ be the restrictions of the two projections of $U\oplus W$. The kernel of $a$ is $F\cap W=0$, and the kernel of $b$ is $F\cap U=0$. Every $u\in U$ has the form $u=f+w$ with $f\in F$, $w\in W$, and then $a(f)=u$. So $a$ is onto, and so is $b$ by the same argument. Both commute with $\Gamma$. Then $T=ba^{-1}:U\to W$ is an isomorphism that commutes with $\Gamma$, and $F=F_T$. Moreover $F_T$ determines $T$, since $Tu$ is the only $w\in W$ with $u+w\in F_T$. Now (b) follows from (a).

(c) $D_\theta LD_\theta^{-1}$ commutes with $\Gamma$, its square is 1, it takes $U$ to $\theta(W)=W$, and its restriction to $U$ is $\theta\circ L\vert_U$. So in terms of (a) the action is $T\mapsto\theta T$. For two isomorphisms $T,T'$ the only $\theta$ with $\theta T=T'$ is $T'T^{-1}$.

(d) We have $V=\Delta\oplus Q$ since $(g,p)=(g,g)+(0,p-g)$. Every isomorphism $T:\Delta\to Q$ has the form $T(g,g)=(0,-A^{-1}g)$ with a unique $A\in GL_n(k)$. Then $T^{-1}(0,y)=(-Ay,-Ay)$. By (a),

$$
L_T(g,p)=T^{-1}(0,p-g)+T(g,g)=\bigl(A(g-p),\ A(g-p)-A^{-1}g\bigr),
$$

and this is $L_A$. Over $\mathbb F_2$ signs do not matter, and $L_I(g,p)=(g+p,g+p+g)=(g+p,p)$. The number of invertible matrices over $\mathbb F_2$ is $\prod_{i < n}(2^n-2^i)$, since the $i$-th column (counted from 0) can be any vector outside the span of the previous ones.

(e) $T$ commutes with $(g,p)\mapsto(Pg,Pp)$ if and only if $A^{-1}P=PA^{-1}$, and this is equivalent to $AP=PA$. If an invertible matrix $A$ commutes with $\Gamma$, so does $A^{-1}$. So the invertible matrices in $R_\Gamma$ are the units of $R_\Gamma$. ∎

Under a simultaneous linear change of $g$ and $p$ by $P\in GL_n(k)$ the bridge $L_A$ becomes $L_{PAP^{-1}}$. For $n=3$ and $k=\mathbb F_2$ the 168 bridges fall into classes of sizes $1,21,24,24,42,56$, and CNOT is the class of size 1.

## 6. Proof of Theorem 2

A 2-transitive group has two orbits on ordered pairs of axes, the pairs $(x,x)$ and the pairs of different axes. So the matrices that commute with $\Gamma$ are the matrices $A=aI+bJ$ with $a,b\in k$. If $a$ and $c=a+nb$ are units, then

$$
(aI+bJ)(a^{-1}I-ba^{-1}c^{-1}J)=I+ba^{-1}c^{-1}(c-a-nb)J=I .
$$

Conversely let $A$ be invertible. Its inverse commutes with $\Gamma$, so $A^{-1}=a'I+b'J$, and $AA^{-1}=aa'I+eJ$ for some $e\in k$. This is $I$. Comparing entries outside the diagonal gives $e=0$, and here $n\ge2$ is used. So $aa'=1$. Applying $AA^{-1}=I$ to the vector with all entries 1 gives $(a+nb)(a'+nb')=1$. Hence $a$ and $a+nb$ are units. With Theorem 1(e) this proves the first statement.

Let $k=\mathbb F_q$. If $\ell\nmid n$, then $(a,b)\mapsto(a,a+nb)$ is a bijection of $\mathbb F_q^2$, so there are $(q-1)^2$ admissible pairs. If $\ell\mid n$, the condition is $a\ne0$, so there are $q(q-1)$. Different pairs give different matrices since $n\ge2$. For $n=1$, $A$ is a nonzero scalar. Over $\mathbb F_2$ the admissible matrices are $I$ for odd $n$ and $I$, $I+J$ for even $n$. A row of $I+J$ contains $n-1$ ones, so $I+J$ is a permutation matrix only for $n=2$. ∎

## 7. Proof of Theorem 3(a) and (b)

By Theorem 1(e), $\Gamma$ forces CNOT if and only if $I$ is the only unit of $R_\Gamma$. If $\Gamma\le\Gamma'$, then $R_{\Gamma'}\subseteq R_\Gamma$. So a group that contains a forcing group is forcing.

**Lemma.** A finite ring $R$ has 1 as its only unit if and only if $x^2=x$ for all $x\in R$. Such a ring is commutative, and $2=0$ in it.

*Proof.* Let $x^2=x$ for all $x$. If $u$ is a unit, then $u=u^{-1}u^2=u^{-1}u=1$. Further $2=2^2=4$ gives $2=0$, and $x+y=(x+y)^2=x+y+xy+yx$ gives $xy=-yx=yx$.

Conversely let 1 be the only unit. Then $-1=1$. If $y^2=0$, then $(1+y)(1-y)=1$, so $1+y=1$ and $y=0$. Hence no nonzero element is nilpotent, because $y^m=0\ne y^{m-1}$ with $m\ge2$ would give $(y^{m-1})^2=0$. Let $x\in R$. Since $R$ is finite, some power $e=x^m$ with $m\ge1$ satisfies $e^2=e$. The following elements are polynomials in $x$ and commute with each other. We have $(x(1-e))^m=e(1-e)=0$, so $x=xe$. Put $u=xe+(1-e)$ and $u'=x^{m-1}e+(1-e)$, where $x^0=1$. Then $uu'=x^me+(1-e)=1$. So $u=1$, that is, $xe=e$. Together $x=xe=e$, so $x^2=x$. ∎

*Proof of (a).* By the lemma, $\Gamma$ forces CNOT if and only if $x^2=x$ for all $x\in R_\Gamma$. In this case $R_\Gamma$ is commutative, so the orbital matrices are commuting idempotents. Conversely let the orbital matrices be commuting idempotents. Every element of $R_\Gamma$ is a sum of some of them, and the square of such a sum is the sum of the squares, since the mixed terms occur twice. So every element is idempotent.

The entry of $N_ON_{O'}$ at $(x,y)$ is the parity of the number of axes $z$ with $(x,z)\in O$ and $(z,y)\in O'$. So (a) is a finite list of parity conditions.

*Proof of (b).* The matrix $J$ lies in $R_\Gamma$, and $J^2=nJ$. If $\Gamma$ forces CNOT, then $J^2=J\ne0$, so $n$ is odd. If $n$ is even, then $J^2=0$ and $(I+J)^2=I$, so $I+J\ne I$ is a unit of $R_\Gamma$, and $L_{I+J}$ is a second $\Gamma$-bridge.

Suppose that $X\ne Y$ are two orbits of $\Gamma$ on the axes. The matrix $J_{XY}$ with entry 1 exactly on $X\times Y$ lies in $R_\Gamma$. It is not 0, and its square is 0 because $X\cap Y$ is empty. So $I+J_{XY}\ne I$ is a unit of $R_\Gamma$, and $\Gamma$ does not force CNOT.

Let $\Gamma$ force CNOT and let $O$ be the orbital of a self-paired nontrivial suborbit $\lbrace z:(x,z)\in O\rbrace$. The entry of $N_O^2$ at $(x,x)$ is the parity of the number of $z$ with $(x,z)\in O$ and $(z,x)\in O$. This number is the length of the suborbit. Since $N_O^2=N_O$ and $(x,x)\notin O$, it is even. ∎

## 8. Proof of Theorem 3(c)

**The ring.** A matrix $A$ commutes with all translations if and only if $A_{x,y}=f(y-x)$ for a function $f:N\to\mathbb F_2$. It commutes in addition with $H$ if and only if $f(h(x))=f(x)$ for all $h\in H$. For two such matrices,

$$
(A_fA_{f'})_{x,y}=\sum_{z\in N}f(z-x)f'(y-z)=(f\ast f')(y-x),
$$

where $\ast$ is the product of the group ring $\mathbb F_2[N]$. So $R_\Gamma$ is isomorphic to the ring $S$ of all $H$-invariant elements of $\mathbb F_2[N]$. This ring is commutative. It has the basis $s_O=\sum_{x\in O}[x]$, where $O$ runs over the $H$-orbits on $N$.

**Squaring.** In a commutative ring with $2=0$ the map $F(x)=x^2$ is additive. Since $n$ is odd, $x\mapsto2x$ is a bijection of $N$. Since $2h(x)=h(2x)$, it maps each $H$-orbit $O$ onto an $H$-orbit $2O$. So $O\mapsto2O$ is a permutation of the orbits, and $F(s_O)=\sum_{x\in O}[2x]=s_{2O}$. So $F$ permutes a basis of $S$. In particular $F$ is injective, and $S$ has no nonzero nilpotent elements. A finite commutative ring without nonzero nilpotent elements is a product of finite fields. Indeed, its prime ideals are maximal, so the intersection of its maximal ideals is the set of nilpotent elements, which is 0, and the Chinese remainder theorem applies. Let $S\cong\prod_i\mathbb F_{2^{d_i}}$. Then $S$ has $\prod_i(2^{d_i}-1)$ units. It remains to show that the numbers $d_i$ and the cycle lengths $c_j$ agree, each counted with multiplicity.

**Comparison.** For $m\ge1$ we compute the dimension over $\mathbb F_2$ of $\lbrace x\in S:F^m(x)=x\rbrace$ in two ways. In $\mathbb F_{2^d}$ the solutions of $x^{2^m}=x$ form the field with $2^{\gcd(d,m)}$ elements. So the dimension is $\sum_i\gcd(d_i,m)$. On the other hand $F^m$ permutes a basis, so the dimension is the number of cycles of $F^m$ on the basis. A cycle of $F$ of length $c$ splits into $\gcd(c,m)$ cycles of $F^m$. So the dimension is $\sum_j\gcd(c_j,m)$. Let $\delta_d$ be the number of $i$ with $d_i=d$ minus the number of $j$ with $c_j=d$. With $\gcd(d,m)=\sum_{e\mid\gcd(d,m)}\varphi(e)$, where $\varphi$ is Euler's function, we get

$$
\sum_{e\mid m}\varphi(e)E_e=0\quad\text{for all }m\ge1,\qquad E_e=\sum_{d:\ e\mid d}\delta_d .
$$

Induction on $m$ gives $E_m=0$ for all $m$. If some $\delta_d$ were not 0, then for the largest such $d$ we would have $E_d=\delta_d\ne0$. So all $\delta_d$ are 0.

**When the product is 1.** This holds if and only if all $c_j=1$, that is, $2O=O$ for all $O$. Let $N=\mathbb Z/n$. If $2\in H$, then $2O=O$ for all orbits. Conversely $H$ is the orbit of 1, and $2H=H$ implies $2\in H$. For $H=\lbrace2^j\rbrace$ the group $\Gamma$ is the group of all maps $x\mapsto2^jx+m$. For $H=1$ and $n>1$ we have $2\ne1$ in $\mathbb Z/n$. ∎

**Example.** If $N$ is not cyclic, doubling need not belong to $H$. Let $N=(\mathbb Z/3)^3$ and let $H$ be the group of the 24 rotations of the cube, that is, of the signed permutation matrices of determinant 1, read modulo 3. Doubling is the map $v\mapsto-v$. It has determinant $-1$, so it is not in $H$. Still $-v$ lies in the $H$-orbit of $v$ for every $v$. If the coordinate $v_j$ is 0, the diagonal matrix with entry 1 at place $j$ and entries $-1$ at the two other places has determinant 1 and takes $v$ to $-v$. If $v=(a,b,c)$ has no zero coordinate, the map $(x,y,z)\mapsto(-aby,-abx,-z)$ has determinant 1 and takes $v$ to $-v$, since $a^2=b^2=1$. So $2O=O$ for all orbits, and this group of 648 permutations of 27 axes forces CNOT.

## 9. Proof of Theorem 3(d) to (f)

(d) First, $\Gamma$ is transitive on the axes. Otherwise the axes are a disjoint union of two nonempty invariant sets $X$ and $Y$. Some unordered pair meets both, hence every pair does, so $\lvert X\rvert=\lvert Y\rvert=1$ and $n=2$. Secondly, no element of $\Gamma$ exchanges two different axes $x$ and $y$, since then the ordered pairs of different axes would form one orbit. So these pairs form exactly two orbits, $O$ and $\lbrace(y,x):(x,y)\in O\rbrace$.

Let $N=N_O$, read for the moment as a matrix of integers. Then $N+N^{\mathsf T}=J-I$. Write $x\to y$ if $(x,y)\in O$. For different $x,y$ exactly one of $x\to y$, $y\to x$ holds. Every axis has the same number $m$ of $y$ with $x\to y$, and $nm=n(n-1)/2$, so $m=(n-1)/2$. The number of $y$ with $y\to x$ is $n-1-m=m$ as well. The number $t$ of axes $z$ with $x\to z$ and $y\to z$ is the same for all unordered pairs $\lbrace x,y\rbrace$. Counting the pairs $(z,\lbrace x,y\rbrace)$ with $x\to z$ and $y\to z$ in two ways gives $n\cdot m(m-1)/2=t\cdot n(n-1)/2$. So

$$
t=\frac{m(m-1)}{n-1}=\frac{m-1}2=\frac{n-3}4 ,
$$

and $n=4t+3$, $m=2t+1$. By the definition of $m$ and $t$ we have $NN^{\mathsf T}=mI+t(J-I)$ and $NJ=JN=mJ$. Therefore

$$
N^2=N(J-I-N^{\mathsf T})=mJ-N-mI-t(J-I)=(t+1)(J-I)-N .
$$

Over $\mathbb F_2$ this reads $N^2=N+(t+1)(I+J)$. Since $n$ and $m$ are odd, $J^2=J$ and $NJ=JN=J$. The matrices $I,J,N$ form a basis of $R_\Gamma$, because $N^{\mathsf T}=N+I+J$ over $\mathbb F_2$.

If $t$ is odd, that is, $n\equiv7\pmod8$, then $N^2=N$. So the basis $I,J,N$ of $R_\Gamma$ consists of commuting idempotents. As in the proof of (a), every element of $R_\Gamma$ is then idempotent, and by the lemma of Section 7 there is one $\Gamma$-bridge.

If $t$ is even, that is, $n\equiv3\pmod8$, then $N^2=N+I+J$. The elements $J$ and $f=I+J$ are idempotents with $J+f=I$ and $Jf=0$. So $R_\Gamma$ is the product of the rings $R_\Gamma J$ and $R_\Gamma f$. The first is $\lbrace0,J\rbrace$ because $NJ=J$. The second is spanned by $f$ and $\nu=Nf=N+J$, which are linearly independent, and

$$
\nu^2=N^2f=(N+f)f=\nu+f .
$$

So $R_\Gamma f\cong\mathbb F_2[x]/(x^2+x+1)$ is the field with four elements. Hence $R_\Gamma$ has $1\cdot3=3$ units.

(e) By Burnside's theorem a transitive permutation group of prime degree $n$ is 2-transitive or, after a suitable labelling, contained in the group of all maps $x\mapsto ax+b$ of $\mathbb Z/n$ with $a\ne0$. In the second case $n$ divides $\lvert\Gamma\rvert$, so $\Gamma$ contains an element of order $n$. The elements of order $n$ in this group are the translations by nonzero elements, because $x\mapsto ax+b$ with $a\ne1$ has a fixed point and is therefore conjugate to $x\mapsto ax$, whose order divides $n-1$. So $\Gamma$ contains all translations and consists of all maps $x\mapsto hx+m$ with $h$ in a subgroup $H$ of $(\mathbb Z/n)^\times$ and $m\in\mathbb Z/n$. Now use Theorem 2 and (c).

(f) For the trivial group see Theorem 1(d), for $S_3$ Theorem 2. For the cyclic group use (c) with $N=\mathbb Z/3$ and $H=1$. Doubling has the cycles $\lbrace0\rbrace$ and $\lbrace1,2\rbrace$, so the number is $1\cdot3$. The matrices $I,C,C^2$ are three different units, hence all of them. A matrix that commutes with the transposition of the first two axes has the form

```math
\begin{pmatrix}a&b&c\\b&a&c\\d&d&e\end{pmatrix}.
```

Over $\mathbb F_2$ its determinant is $e(a^2-b^2)-2cd(a-b)=e(a+b)$. So $e=1$, $a+b=1$, and $c,d$ are free. This gives $2\cdot4=8$ matrices. Up to conjugation these are all subgroups of $S_3$. ∎

## 10. Proof of Theorems 4 and 5

**Theorem 4.** The map $(g,p)\mapsto(g+p,p)$ has the properties 2 to 6. For the converse let $A\in GL_n(\mathbb F_2)$.

- 2 implies 1, because $L_A(g,g)=(0,A^{-1}g)$.
- 3 implies 1, because the lower blocks $A+A^{-1}$ and $A$ of $L_A$ must be $0$ and $I$.
- 4 implies 1, because the first component of $L_A(g,0)$ is $Ag$.
- 5 implies 1. For the unit vector $e_i$ we have $L_A(0,e_i)=(Ae_i,Ae_i)$. This lies in $V_i$, so $Ae_i\in\lbrace0,e_i\rbrace$. Since $A$ is invertible, $Ae_i=e_i$.
- 6 implies 1. By Theorem 1(e), $A$ commutes with $GL_n(\mathbb F_2)$. For $n=1$ we have $A=I$ anyway. Let $n\ge2$, $i\ne j$, and let $E_{ij}$ be the matrix with a single 1 at $(i,j)$. Then $A$ commutes with $I+E_{ij}$, hence with $E_{ij}$. The equation $AE_{ij}=E_{ij}A$ says that column $i$ of $A$ is 0 outside the diagonal and that $A_{ii}=A_{jj}$. So $A$ is a scalar matrix, and $A=I$.

*Weights.* The first component is $s=A(g+p)$. So the condition is $\lvert Ax\rvert=\lvert x\rvert$ for all $x$. If it holds, every $Ae_i$ is a unit vector, and different $i$ give different unit vectors since $A$ is invertible. So $A$ is a permutation matrix. The converse is clear.

*Symplectic form.* The form $\omega$ vanishes on pairs of vectors in $\Delta$ and on pairs of vectors in $Q$. The map $L_A$ exchanges $\Delta$ and $Q$, and $V=\Delta\oplus Q$. So $L_A$ preserves $\omega$ if and only if $\omega(L_Au,L_Aw)=\omega(u,w)$ for all $u=(g,g)$ and $w=(0,h)$. The right side is $g\cdot h$. By Section 5, $L_Aw=(Ah,Ah)$, so the left side is $\omega((0,A^{-1}g),(Ah,Ah))=(A^{-1}g)\cdot(Ah)$. Equality for all $g,h$ says $(A^{-1})^{\mathsf T}A=I$, that is, $A=A^{\mathsf T}$. ∎

**Theorem 5.** Let $c$ be the map $0\mapsto0$, $1\mapsto3$, $2\mapsto2$, $3\mapsto1$. It satisfies $c^2=1$ and $c(\lbrace0,3\rbrace)=\lbrace0,1\rbrace$. So if $\pi^2=1$ and all $\tau_i=c$, then $\tau^2=1$ and $\tau(\Delta)=Q$.

Conversely let $\tau^2=1$ and $\tau(\Delta)=Q$. The set $\tau(\lbrace0,3\rbrace^n)$ is the product of the sets $\tau_i(\lbrace0,3\rbrace)$, with the $i$-th set at place $\pi(i)$. It equals $\lbrace0,1\rbrace^n$, so $\tau_i(\lbrace0,3\rbrace)=\lbrace0,1\rbrace$ for every $i$. Further

$$
\tau(\tau(x))_{\pi^2(i)}=\tau_{\pi(i)}(\tau_i(x_i)),
$$

and this equals $x_{\pi^2(i)}$ for all $x$. The right-hand side of the display depends only on $x_i$. So $\pi^2(i)=i$, and $\tau_{\pi(i)}\tau_i$ is the identity. Applying $\tau_{\pi(i)}$ to $\tau_i(\lbrace0,3\rbrace)=\lbrace0,1\rbrace$ gives $\tau_{\pi(i)}(\lbrace0,1\rbrace)=\lbrace0,3\rbrace$. Since $i$ is arbitrary and $\pi$ is a permutation, $\tau_i(\lbrace0,1\rbrace)=\lbrace0,3\rbrace$ for every $i$. So $\tau_i(0)$ lies in $\lbrace0,1\rbrace\cap\lbrace0,3\rbrace$, and $\tau_i(0)=0$. Then $\tau_i(3)=1$ and $\tau_i(1)=3$. As $\tau_i$ is injective, $\tau_i(2)=2$. ∎

## 11. Proof of Theorem 6

Let $\tau$ be any map of the set $V$ to itself with $\tau^2=1$ and $\tau(\Delta)=Q$. Then $\tau(Q)=\Delta$. So $\tau$ maps $\Delta\cap Q=\lbrace0\rbrace$ to itself, and $\tau(0)=0$. This proves (a).

(d) By the last remark, $\tau$ is given by a bijection from $\Delta\setminus\lbrace0\rbrace$ onto $Q\setminus\lbrace0\rbrace$, whose inverse gives $\tau$ on $Q\setminus\lbrace0\rbrace$, and by a self-inverse permutation of the remaining $4^n-(2^{n+1}-1)$ points. All choices are allowed.

(b) For $n=1$ there is only one such $\tau$ by (d), and it is CNOT. Let $n\ge2$ and let $\mathbf1$ be the vector with all entries 1. Define

$$
\tau(g,0)=(g+\mathbf1,0)\ \text{ for }g\notin\lbrace0,\mathbf1\rbrace,\qquad\tau=\mathrm{CNOT}\ \text{ at all other points of }V .
$$

Let $M$ be the set of the points $(g,0)$ with $g\notin\lbrace0,\mathbf1\rbrace$. It is not empty since $n\ge2$. CNOT fixes every point of $M$, so it maps the complement of $M$ to itself. The map $g\mapsto g+\mathbf1$ exchanges the points of $M$ in pairs. So $\tau^2=1$. $M$ does not meet $\Delta$ or $Q$, so $\tau$ agrees with CNOT on $\Delta$ and $Q$, and $\tau(\Delta)=Q$. A permutation of the axes fixes $\mathbf1$ and maps $M$ to itself, so $\tau$ commutes with $S_n$. If $\tau$ were linear, it would be equal to CNOT, because $V=\Delta\oplus Q$. But $\tau(g,0)\ne(g,0)$ on $M$. So $\tau$ is not linear.

(c) A linear map $L$ on $V$ that commutes with $\Gamma$ and satisfies $L(\Delta)\subseteq Q$ is given by three maps that commute with $\Gamma$: $T:\Delta\to Q$, and the two components $S_1:Q\to\Delta$ and $S_2:Q\to Q$ of $L\vert_Q$. $L$ is bijective with $L(\Delta)=Q$ if and only if $T$ and $S_1$ are bijective. As representations of $\Gamma$, $\Delta$ and $Q$ are both isomorphic to $\mathbb F_2^n$. So there are $\lvert R_\Gamma^\times\rvert$ choices for each of $T$ and $S_1$, and $\lvert R_\Gamma\rvert$ choices for $S_2$. For $n=3$ and $\Gamma=S_3$ we have $R_\Gamma=\lbrace0,I,J,I+J\rbrace$ with the only unit $I$, so the number is 4. The four maps in the statement are different, commute with $S_3$ and take $(g,g)$ to $(0,g)$. They are injective, because $g+p=0$ and $Dg+(D+I)p=0$ give $p=g$ and then $g=0$. ∎

## 12. Earlier work

Sources marked † were not consulted. They are cited for well-known results.

- **Common complements.** Theorem 1 is the usual description of the common complements of two complementary submodules as graphs of isomorphisms, applied to involutions.
- **CNOT circuits.** The circuits of CNOT gates on $m$ bits form the group $GL_m(\mathbb F_2)$: M. Bataille, *Quantum circuits of CNOT gates*, [arXiv:2009.13247](https://arxiv.org/abs/2009.13247). So every bridge is a circuit of CNOT gates on $2n$ bits.
- **The ring $R_\Gamma$.** Rings of matrices that commute with a permutation group, their basis of orbital matrices, and the case $aI+bJ$ go back to I. Schur. See H. Wielandt, *Finite Permutation Groups*, Academic Press, 1964, Chapter V, pp. 78–103, [doi:10.1016/B978-0-12-749650-4.50010-2](https://doi.org/10.1016/B978-0-12-749650-4.50010-2)†.
- **Rings with one unit.** The lemma of Section 7 is known. R. Coleman, *Some properties of finite rings*, [arXiv:1302.3192](https://arxiv.org/abs/1302.3192) (2013), Section 4, proves it with the Artin–Wedderburn theorem.
- **Group rings of abelian groups.** For $H=1$ the ring in Section 8 is $\mathbb F_2[N]$, and its decomposition into fields is in S. Perlis and G. L. Walker, *Abelian group algebras of finite order*, Trans. Amer. Math. Soc. 68 (1950), 420–426, [doi:10.1090/S0002-9947-1950-0034758-3](https://doi.org/10.1090/S0002-9947-1950-0034758-3)†. For $N=\mathbb Z/n$ the cycles of doubling are the 2-cyclotomic classes of coding theory.
- **Transitivity on unordered pairs.** W. M. Kantor, *Automorphism groups of designs*, Math. Z. 109 (1969), 246–252, [doi:10.1007/BF01111409](https://doi.org/10.1007/BF01111409), Proposition 3.1, shows that in case (d) the number $n$ is a prime power and, after a suitable labelling, $\Gamma$ consists of maps $x\mapsto ax^\sigma+b$ of the field with $n$ elements, where $\sigma$ is a field automorphism. The proof in Section 9 does not use this. The relation $x\to y$ there is a doubly regular tournament. These correspond to skew Hadamard matrices by K. B. Reid and E. Brown, *Doubly regular tournaments are equivalent to skew Hadamard matrices*, J. Combin. Theory Ser. A 12 (1972), 332–338, [doi:10.1016/0097-3165(72)90098-2](https://doi.org/10.1016/0097-3165(72)90098-2)†. If $n$ is a prime, the distinction modulo 8 is the familiar rule that 2 is a square modulo $n\equiv3\pmod4$ exactly for $n\equiv7\pmod8$. The same rule governs the binary quadratic residue codes, see F. J. MacWilliams and N. J. A. Sloane, *The Theory of Error-Correcting Codes*, North-Holland, 1977, Chapter 16†.
- **Prime degree.** Burnside's theorem is the only result quoted without proof in this note, and it is used only in Theorem 3(e). A short proof is P. Müller, *Permutation groups of prime degree, a quick proof of Burnside's theorem*, Arch. Math. 85 (2005), 15–17, [doi:10.1007/s00013-005-1421-z](https://doi.org/10.1007/s00013-005-1421-z), [arXiv:math/0310200](https://arxiv.org/abs/math/0310200).
- **This repository.** Theorem G of [the note on address layouts](address-layout-group.md) contains Theorem 1(d) for $\mathbb F_2$ and Theorem 2 for $\Gamma=S_n$ over $\mathbb F_2$. [The note on field structures](swap-compatible-field-structures.md) contains Theorem 1(c), (d) and (e) for commutative rings in its Theorems 2(d) and 5(b), where its $G$ is $-A$. Its Theorem 5(c) contains the count in Theorem 2 for $S_n$ over $\mathbb F_q$, the count for the cyclic shifts, which is the case $N=\mathbb Z/n$, $H=1$ of Theorem 3(c), and the uniqueness under conditions 5 and 6 of Theorem 4.

This note adds the forms (a) and (b) of Theorem 1 for arbitrary rings and groups, Theorem 2 for every 2-transitive group and every commutative ring, the criterion and the counts of Theorem 3, conditions 2 to 4 and the last two statements of Theorem 4, and Theorems 5 and 6. The ingredients are classical, and the search for earlier sources was short. We found no source that states the criterion or the counts for bridges, and claim no priority.

All results here are written proofs. No machine-checked version is cited. A keyword search in the Lean library of the [trureturing repository](https://github.com/the-omega-institute/trureturing/tree/1f7922ffe471243ea00053e4265f79940875cd5b) found no declaration that states one of these theorems.

## 13. What remains open

Theorem 3 gives a criterion for every group, but no list of the groups that force CNOT when $n$ is odd and composite. For odd $n$ the proofs settle all groups that are transitive on unordered pairs and all groups with an abelian normal subgroup $N$ that is regular on the axes. Such a group is always of the form in (c): if the axis $x_0$ is taken as the zero element and $m\in N$ is identified with the axis $m(x_0)$, the stabiliser of $x_0$ acts on $N$ by automorphisms.

The criterion contains two conditions, $N_O^2=N_O$ and $N_ON_{O'}=N_{O'}N_O$. We do not know whether the second follows from the first. For an abstract ring it does not. The ring of $2\times2$ matrices over $\mathbb F_2$ has a basis of idempotents, for example

```math
\begin{pmatrix}1&0\\0&0\end{pmatrix},\quad\begin{pmatrix}0&0\\0&1\end{pmatrix},\quad\begin{pmatrix}1&1\\0&0\end{pmatrix},\quad\begin{pmatrix}1&0\\1&0\end{pmatrix},
```

and it is not commutative. For permutation groups the program found no exception among all subgroups of $S_n$ with $n\le5$. The same holds for the following groups on 27 axes. The axes are the elements of the nonabelian group of order 27 in which every element satisfies $x^3=1$, and $\Gamma$ is generated by the left translations and by two automorphisms of this group.

## 14. Finite checks

The program [axis-symmetry-forces-cnot.py](axis-symmetry-forces-cnot.py) uses only the Python standard library and integer arithmetic. It reads no files and uses no random numbers. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch38-structure-theorems/axis-symmetry-forces-cnot.py
```

It prints `ok   <claim>` or `FAIL <claim>: got ..., expected ...` for every check and ends with `69 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 3 seconds of processor time.

The bridges are found by a search over the defining equations and only then compared with the formula for $L_A$. The units of a ring $R_\Gamma$ are found by testing every element.

| Statement | Range checked |
| --- | --- |
| Theorem 1 | all $2n\times2n$ matrices over $\mathbb F_2$ for $n\le2$; all choices of the four blocks for $n=3$, using $L(\Delta)\subseteq Q$ and the first row of $L^2=1$ to separate the blocks; all 1395 subspaces of dimension 3 of $\mathbb F_2^6$ for (b); all $2\times2$ matrices over $\mathbb Z/m$, $2\le m\le9$; the search over the blocks for $\mathbb F_3$, $n=2$; the count in (e) for all subgroups of $S_n$, $n\le3$ |
| Theorem 2 | units $aI+bJ$ over $\mathbb Z/m$ for $m\le9$ and $m=12$, $2\le n\le5$; 22 groups that are 2-transitive on at most 12 axes, over $\mathbb F_2$ |
| Theorem 3(a), (b) | all subgroups of $S_n$ for $n\le5$, up to conjugation; for the trivial group on five axes the units are not counted |
| Theorem 3(c) | $\mathbb Z/n$ for odd $n\le33$: the condition $2\in H$ for all $H$, and the units one by one for the 74 cases with $n\ge3$ and at most 13 orbits; $(\mathbb Z/3)^2$ with all 55 groups $H$; $(\mathbb Z/5)^2$ with two groups; the example $(\mathbb Z/3)^3$; the maps $x\mapsto2^jx+m$ and the shifts for all odd $n < 64$ |
| Theorem 3(d) | the groups $x\mapsto a^2x+b$ on the fields with $3,7,11,19,23,27,31,43,47$ elements |
| Theorem 3(f) | the 168 bridges themselves |
| Theorem 4 | all $A$ for $n\le3$; the symplectic form is kept by $1,4,28$ bridges |
| Theorem 5 | all maps of digits and all $\pi$ for $n\le2$; for $n=3$ all triples of maps that take $\lbrace0,3\rbrace$ to $\lbrace0,1\rbrace$ |
| Theorem 6 | (a) for $n\le2$; the map in (b) for $2\le n\le6$; (c) for five pairs of $n$ and $\Gamma$; (d) for $n\le2$ by counting |
| Section 4 | the word formula, the zero test, the namings and the shells on all 64 words |
| Section 13 | the 566 partitions of the 27 axes that occur as orbits of the groups of automorphisms described there; in 62 of them all orbital matrices are idempotent |

The computation covers only these cases. The theorems are proved above for all $n$, and no proof uses the computation. Theorem 3(e) is not checked separately beyond $n\le5$, and Burnside's theorem and the other literature statements are not checked. For the open question in Section 13 the computation is evidence only.
