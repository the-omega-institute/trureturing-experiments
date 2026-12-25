# When the norm decides a quaternion guard

An instruction of quaternion FRACTRAN is a rational quaternion $q$. It fires on an integral quaternion $x$ when $xq$ is integral again. Its scalar shadow is the fraction $N(q)$, which fires on the integer $N(x)$ when $N(x)N(q)$ is an integer. This note determines exactly when the two tests agree. For the Hurwitz order they agree on every state if and only if the coordinates of $q$ lie in $\mathbb Z[1/2]$. So 2 is the only prime that can occur in the denominators of the coordinates when the norm decides the test. Behind this is a general fact about a maximal order $O$ in a quaternion algebra over $\mathbb Q$. The principal left ideal $Ob$ consists of all elements whose norm is divisible by $N(b)$ exactly when every prime dividing $N(b)$ ramifies. At a split prime even the weaker property fails that membership in $Ob$ depends only on the norm. The note proves this for elements, for ideals and for the guards of fractions. It counts the guards that the norm cannot tell apart, treats the lattice $\mathbb Z^4$ that the book also uses, and carries the main statements over to number fields.

## 1. The question

[Section 38.14](https://github.com/the-omega-institute/trureturing-books/blob/a30b17083510b838393d29c577143d399642d50c/books/quantum-geometry/en/ch38-s14-omega-fractran-observer-rational-isa.md) of *Geometric Intuition for Quantum Computing* introduces a quaternion version of Conway's FRACTRAN under the name Ω-FRACTRAN. Its [formal definition](https://github.com/the-omega-institute/trureturing-books/blob/a30b17083510b838393d29c577143d399642d50c/books/quantum-geometry/en/ch38-s14-omega-fractran-observer-rational-isa.md#sec-ch38-14-4) takes as states the nonzero elements of the lattice $\mathbb Z^4$ of integer quaternions or of the Hurwitz order. A program is a list of rational quaternions. One step multiplies the state on the right by the first quaternion in the list for which the product lies in the lattice again, and the state stays fixed if there is none. When an instruction fires, the squared norm of the state is multiplied by the norm of the instruction. The section calls scalar FRACTRAN "literally the one-dimensional Abelian squared-norm projection", and its comparison table calls it the "1D radial squared-norm shadow". [Section 38.14.2.2](https://github.com/the-omega-institute/trureturing-books/blob/a30b17083510b838393d29c577143d399642d50c/books/quantum-geometry/en/ch38-s14-omega-fractran-observer-rational-isa.md#sec-ch38-14-2-2) says that taking squared norms "projects the radial budget straight back onto Conway's scalar FRACTRAN".

The same subsection shows that the norm forgets something. The states $(1+2i)(1+2j)=1+2i+2j+4k$ and $(1+2j)(1+2i)=1+2i+2j-4k$ both have norm 25, and the table $\bigl((1-2j)/5,\ (1-2i)/5\bigr)$ fires its first instruction on the first state and its second instruction on the second. The theorem [`quaternion_fractran_order_separation`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Quantum/AURICOmega/OmegaBargmannHaarHecke.lean#L84) of the Lean library trureturing states that both norms are 25, that the first instruction sends the first state to $1+2i$, and that it does not fire on the second state in the lattice $\mathbb Z^4$. [Section 38.16](https://github.com/the-omega-institute/trureturing-books/blob/a30b17083510b838393d29c577143d399642d50c/books/quantum-geometry/en/ch38-s16-constant-info-rate-observer-and-rational-cayley-gravity.md) cites the neighbouring statement [`quaternion_fractran_deterministic`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Quantum/AURICOmega/OmegaBargmannHaarHecke.lean#L77), which says that a step has at most one result.

This raises two questions. When is the guard $\lbrace x: xq \text{ integral}\rbrace$ of a single instruction decided by the norm $N(x)$, and when is it the scalar guard $\lbrace x: N(x)N(q)\in\mathbb Z\rbrace$? When does the norm map send every run of a program to the run of the scalar program with the fractions $N(q_i)$? Theorems 4, 5 and 7 answer both questions for the two lattices of the book. Theorems 1, 2, 3 and 8 give the general answer for maximal orders, over $\mathbb Q$ and over number fields.

## 2. Definitions

**Quaternion algebras.** For nonzero rationals $a,b$ the quaternion algebra $B=(a,b)_{\mathbb Q}$ has the basis $1,i,j,k$ with $i^2=a$, $j^2=b$ and $ij=-ji=k$. Every quaternion algebra over $\mathbb Q$ is of this form. (The letter $B$ denotes the algebra here. The book writes $B_i$ for the denominators of instructions.) For $x=x_0+x_1i+x_2j+x_3k$ the *conjugate* is $\bar x=x_0-x_1i-x_2j-x_3k$, the *norm* is

$$
N(x)=x\bar x=x_0^2-ax_1^2-bx_2^2+abx_3^2,
$$

and the *trace* is $\mathrm{tr}(x)=x+\bar x=2x_0$. We use the following identities, which are checked on the basis.

- (E1) $\overline{xy}=\bar y\bar x$, $N(xy)=N(x)N(y)$ and $\bar x=\mathrm{tr}(x)-x$. If $N(x)\ne0$, then $x^{-1}=\bar x/N(x)$.
- (E2) $x^2-\mathrm{tr}(x)x+N(x)=0$.
- (E3) $N(x+y)=N(x)+\mathrm{tr}(x\bar y)+N(y)$.
- (E4) The trace form $(x,y)\mapsto\mathrm{tr}(xy)$ is nondegenerate. In the basis $1,i,j,k$ its matrix is $\mathrm{diag}(2,2a,2b,-2ab)$.
- (E5) For $c\in B$ with $N(c)\ne0$ the $\mathbb Q$-linear map $x\mapsto xc$ has determinant $N(c)^2$. (Over an algebraic closure $B$ becomes $M_2$, where right multiplication by $C$ acts on each of the two rows, so the determinant is $\det(C)^2$.)

The algebra $(-1,-1)_{\mathbb Q}$ is Hamilton's algebra of rational quaternions, with $N(x)=\sum x_m^2$. The algebra $(1,1)_{\mathbb Q}$ is isomorphic to $M_2(\mathbb Q)$ by $i\mapsto E_{11}-E_{22}$ and $j\mapsto E_{12}+E_{21}$, where the $E_{rs}$ are the matrix units. Under this isomorphism $N$ becomes the determinant and $\mathrm{tr}$ the trace.

**Orders.** A *lattice* in $B$ is a finitely generated subgroup that spans $B$ over $\mathbb Q$. An *order* is a subring $O\ni1$ that is a lattice. It is *maximal* if no order contains it properly. Every $x\in O$ has $\mathrm{tr}(x),N(x)\in\mathbb Z$ and $\bar x\in O$. (Since $O$ is a ring that is finitely generated as an abelian group, $x$ is integral over $\mathbb Z$. If $x\notin\mathbb Q$, its minimal polynomial over $\mathbb Q$ is the polynomial of (E2), which then has integer coefficients. If $x\in\mathbb Q$, then $x\in\mathbb Z$.)

For a prime $p$ let $\mathbb Z_{(p)}$ be the rationals whose denominator is prime to $p$, $\mathbb Z_p$ and $\mathbb Q_p$ the $p$-adic integers and numbers, $O_{(p)}=\lbrace x/s:x\in O,\ p\nmid s\rbrace$, $B_p=B\otimes\mathbb Q_p$ and $O_p$ the $\mathbb Z_p$-span of $O$ in $B_p$. Comparing coordinates in a basis of $O$ gives two facts.

- (L1) For every lattice $M$ we have $M=\bigcap_pM_{(p)}$, since $\bigcap_p\mathbb Z_{(p)}=\mathbb Z$. Moreover $B\cap O_p=O_{(p)}$, since $\mathbb Q\cap\mathbb Z_p=\mathbb Z_{(p)}$.
- (L2) The map $O\to O_p/p^mO_p$ is onto for every $m\ge0$.

A prime $p$ *ramifies* in $B$ if $B_p$ is a division algebra. Otherwise it *splits*, and then $B_p\cong M_2(\mathbb Q_p)$ (fact (S2) in section 5).

**Ideals and norm-decided sets.** An *integral left ideal* of $O$ is a lattice $I\subseteq O$ with $OI\subseteq I$. Its *reduced norm* $\mathrm{nrd}(I)$ is the positive generator of the subgroup of $\mathbb Z$ generated by the norms of its elements. So $\mathrm{nrd}(I)$ divides $N(x)$ for every $x\in I$, and $v_p(\mathrm{nrd}(I))=\min_{x\in I}v_p(N(x))$. If $N(b)\ne0$, then $\mathrm{nrd}(Ob)=\lvert N(b)\rvert$, because $N(yb)=N(y)N(b)$ and $N(1)=1$. Right ideals are defined in the same way.

A subset $G\subseteq O$ is *norm-decided* if $G=\lbrace x\in O:N(x)\in T\rbrace$ for some set $T\subseteq\mathbb Z$, that is, if membership in $G$ depends only on the norm. The simplest examples are the sets $\lbrace x\in O:n\mid N(x)\rbrace$. Since every element of $Ob$ has norm divisible by $N(b)$, we always have $Ob\subseteq\lbrace x\in O:N(b)\mid N(x)\rbrace$.

**Guards.** For $q\in B$ with $N(q)\ne0$ the *guard* and the *scalar guard* of $q$ are

$$
I_q=\lbrace x\in O:\ xq\in O\rbrace,\qquad S_q=\lbrace x\in O:\ N(x)N(q)\in\mathbb Z\rbrace .
$$

Write $N(q)=a/d$ in lowest terms with $d>0$. The *denominator* of $q$ is $d(q)=d$. Since $\gcd(a,d)=1$, we have $S_q=\lbrace x\in O:d(q)\mid N(x)\rbrace$. The *right guard* is $\lbrace x\in O:qx\in O\rbrace$.

**The Hurwitz and Lipschitz orders.** In $(-1,-1)_{\mathbb Q}$ let $L$ be the quaternions with integer coordinates (the *Lipschitz order*, the lattice $\mathbb Z^4$ of the book), $\omega=\frac12(1+i+j+k)$, and $H=L\cup(L+\omega)$ the quaternions whose coordinates are all integers or all halves of odd integers (the *Hurwitz order*). Put $H[1/2]=\bigcup_{s\ge0}2^{-s}H$. Because $2H\subseteq L\subseteq H$, it consists of the quaternions with coordinates in $\mathbb Z[1/2]$. A *unit* is an element of $H$ whose inverse lies in $H$. In $L$ the guard and the scalar guard of $q$ are written $J_q=\lbrace x\in L:xq\in L\rbrace$ and $S^L_q=\lbrace x\in L:N(x)N(q)\in\mathbb Z\rbrace$.

**Programs.** Let $\Lambda$ be $H$ or $L$. A *program* is a finite list $Q=(q_1,\dots,q_k)$ of nonzero rational quaternions, its *instructions*. It acts on the states $x\in\Lambda\setminus\lbrace0\rbrace$. If $i$ is the least index with $xq_i\in\Lambda$, then $T_Q(x)=xq_i$ and $\iota_Q(x)=i$. If there is no such index, then $T_Q(x)=x$ and $\iota_Q(x)=\bot$, and the program *halts* at $x$. Since $N(xq_i)=N(x)N(q_i)>0$, the map $T_Q$ sends states to states. A *scalar program* is a list $P=(r_1,\dots,r_k)$ of positive rationals acting on positive integers $n$ in the same way: $T_P(n)=nr_i$ for the least $i$ with $nr_i\in\mathbb Z$, and $\iota_P(n)=i$, or $T_P(n)=n$ and $\iota_P(n)=\bot$ if there is none. For $r_i=a_i/b_i$ in lowest terms the condition $nr_i\in\mathbb Z$ says $b_i\mid n$, which is Conway's rule. We say that $Q$ *projects onto* $P$ if

$$
\iota_Q(x)=\iota_P(N(x))\quad\text{and}\quad N(T_Q(x))=T_P(N(x))\qquad\text{for every state }x .
$$

Then, by induction, the same holds for all iterates. The norms of a run of $Q$ are the run of $P$, the fired indices agree, and both halt at the same step. We write $N(Q)=(N(q_1),\dots,N(q_k))$.

## 3. Results

In this section and in section 7, $O$ is a maximal order in a quaternion algebra $B$ over $\mathbb Q$, unless another order is named.

**Theorem 1 (elements).** Let $b\in O$, $b\ne0$. The following are equivalent.

- (i) Every $x\in O$ with $N(b)\mid N(x)$ lies in $Ob$. Equivalently, $Ob=\lbrace x\in O:N(b)\mid N(x)\rbrace$.
- (i′) $Ob$ is norm-decided.
- (ii) Every prime dividing $N(b)$ ramifies in $B$.
- (iii) For every prime $p$ dividing $N(b)$, every $x\in O$ with $p\mid N(x)$ has $p\mid\mathrm{tr}(x)$.

If $N(b)=0$, all four fail. This can happen only for $B\cong M_2(\mathbb Q)$. If (ii) fails at a split prime $p$, Proposition 11 gives explicit elements that refute (i) and (i′).

**Theorem 2 (ideals).** Let $I$ be an integral left ideal of $O$ and $n=\mathrm{nrd}(I)$. The following are equivalent.

- (a) $I=\lbrace x\in O:n\mid N(x)\rbrace$.
- (b) $I$ is norm-decided.
- (c) Every prime dividing $n$ ramifies in $B$.

In that case $I$ is the only integral left ideal of reduced norm $n$. The same holds for right ideals.

**Theorem 3 (fraction guards).** Let $q\in B$ with $N(q)\ne0$, and $d=d(q)$.

- (a) $I_q$ is an integral left ideal, $I_q\subseteq S_q$ and $d\mid\mathrm{nrd}(I_q)$. For every prime $p$ we have $q\in O_{(p)}$ if and only if $p\nmid\mathrm{nrd}(I_q)$.
- (b) The following are equivalent: (1) $I_q=S_q$; (2) $I_q$ is norm-decided; (3) every prime dividing $\mathrm{nrd}(I_q)$ ramifies; (4) $q\in O_{(p)}$ for every split prime $p$.
- (c) When they hold, $\mathrm{nrd}(I_q)=d$.

The same holds for right guards, which are right ideals.

In $M_2(\mathbb Z)$ no prime ramifies, so by (L1) the guard of $q$ equals its scalar guard only for $q\in M_2(\mathbb Z)$, that is, only when the instruction fires on every state.

**Theorem 4 (Hurwitz guards).** Every nonzero left ideal of $H$ has the form $Hb$, with $b$ unique up to a unit factor on the left and $N(b)=\mathrm{nrd}(Hb)$. Let $q\in(-1,-1)_{\mathbb Q}$, $q\ne0$, and write $I_q=Hb_q$ for the guard in $H$. The following are equivalent.

- (a) $N(b_q)$ is a power of 2.
- (b) $I_q$ is norm-decided.
- (c) $I_q=\lbrace x\in H:N(b_q)\mid N(x)\rbrace$.
- (d) $I_q=S_q$.
- (e) $q\in H[1/2]$, that is, all coordinates of $q$ lie in $\mathbb Z[1/2]$.

When they hold, $I_q=H(1+i)^k$ and $N(b_q)=2^k=d(q)$. Since $Hb$ is the guard of $b^{-1}$, a left ideal $Hb$ is norm-decided if and only if $N(b)$ is a power of 2.

**Theorem 5 (programs over $H$).** Let the states be $H\setminus\lbrace0\rbrace$.

- (a) If every instruction of $Q$ lies in $H[1/2]$, then $Q$ projects onto $N(Q)$.
- (b) For every set $F$ of nonzero rational quaternions the following are equivalent: (α) $F\subseteq H[1/2]$; (β) every program with instructions in $F$ projects onto some scalar program; (γ) for every $q\in F$ the program $(q)$ projects onto some scalar program. If $N(q)\ne1$, the condition on $(q)$ in (γ) may be weakened to: $N(T_{(q)}(x))$ depends only on $N(x)$.
- (c) A single program can project without (α). The program $\bigl(1,(1+2j)^{-1}\bigr)$ projects onto $(1,\frac15)$, although the guard of its second instruction is $H(1+2j)$, of norm 5. The instruction $q=(1+2i)(1+2j)^{-1}=\frac15(1+2i-2j-4k)$ has norm 1, so $N(T_{(q)}(x))=N(x)$ for every state, but $(q)$ projects onto no scalar program. It fires on $1-2i$, giving $1-2j$, and not on $1+2i$, which gives $\frac15(-3+4i+6j-8k)$. It fires on exactly 24 of the 144 states of norm 5.

**Proposition 6 (how much the norm forgets).** Let $n\ge1$ and let $n_{\mathrm{odd}}$ be the largest odd divisor of $n$. The guards in $H$ whose generator has norm $n$ are exactly the left ideals of $H$ of reduced norm $n$, and there are $\sigma(n_{\mathrm{odd}})$ of them, where $\sigma$ is the sum of divisors. $H$ has $24\sigma(n_{\mathrm{odd}})$ elements of norm $n$. If $n=2^k$, exactly one of these guards is norm-decided, namely $H(1+i)^k$. Otherwise none is. For $n=2,3,\dots,14$ the numbers of guards are $1,4,1,6,4,8,1,13,6,12,4,14,8$. For an odd prime $p$ there are $p+1$ guards of norm $p$.

**Theorem 7 (the Lipschitz order).**

1. If $b\in L$ and $N(b)>1$, then $Lb$ is not norm-decided. So (i) of Theorem 1 fails in $L$ for every $b$ that is not a unit.
2. $J_q=S^L_q$ if and only if $q\in L$. Then both equal $L$.
3. $J_\omega=\lbrace x\in L:N(x)\text{ even}\rbrace$. This guard is norm-decided, has index 2 in $L$ and reduced norm 2, and is not principal. But $S^L_\omega=L$, since $N(\omega)=1$.
4. On the states $L\setminus\lbrace0\rbrace$ a program $(q)$ with one instruction projects onto some scalar program if and only if $q\in L$. Such an instruction fires on every state.
5. $L$ satisfies neither $(R_2)$ nor $(S_2)$ of section 6.

**Theorem 8 (number fields).** Let $F$ be a number field with ring of integers $R$, $B$ a quaternion algebra over $F$ with reduced norm $\mathrm{nrd}$ and reduced trace $\mathrm{trd}$, and $O$ a maximal $R$-order. Primes are the nonzero prime ideals $\mathfrak p$ of $R$, and $\mathfrak p$ ramifies if $B\otimes F_{\mathfrak p}$ is a division algebra.

1. For $b\in O$, $b\ne0$, the following are equivalent: (i) every $x\in O$ with $\mathrm{nrd}(x)\in\mathrm{nrd}(b)R$ lies in $Ob$; (i′) $Ob$ is norm-decided; (ii) every prime containing $\mathrm{nrd}(b)$ ramifies; (iii) for every prime $\mathfrak p\ni\mathrm{nrd}(b)$, every $x\in O$ with $\mathrm{nrd}(x)\in\mathfrak p$ has $\mathrm{trd}(x)\in\mathfrak p$. If $\mathrm{nrd}(b)=0$, all four fail.
2. Let $I$ be an integral left ideal and $\mathfrak n$ the ideal of $R$ generated by the reduced norms of its elements. Then $I=\lbrace x\in O:\mathrm{nrd}(x)\in\mathfrak n\rbrace$ if and only if every prime dividing $\mathfrak n$ ramifies, and then $I$ is the only integral left ideal with this norm.
3. Let $q\in B^\times$ and $\mathfrak d=\lbrace c\in R:c\cdot\mathrm{nrd}(q)\in R\rbrace$, the denominator ideal of $\mathrm{nrd}(q)$. For an integral left ideal $I$ let $\mathrm{nrd}(I)$ be the ideal $\mathfrak n$ of part 2. Then $I_q=\lbrace x\in O:xq\in O\rbrace$ is an integral left ideal contained in $S_q=\lbrace x\in O:\mathrm{nrd}(x)\in\mathfrak d\rbrace$. The following are equivalent: $I_q=S_q$; every prime dividing $\mathrm{nrd}(I_q)$ ramifies; $q\in O_{(\mathfrak p)}$ for every split prime $\mathfrak p$. When they hold, $\mathrm{nrd}(I_q)=\mathfrak d$.

The same holds for right ideals and right guards.

## 4. What this says about Section 38.14, and what is open

One direction of the book's picture is right in general. If $xq$ is integral, then $N(x)N(q)=N(xq)$ is an integer, so the quaternion guard lies inside the scalar guard (Theorem 3(a)). Whenever an instruction fires, the norm is multiplied by $N(q)$. What fails is the converse, and with it the claim that the norm projects the program onto scalar FRACTRAN. By Theorem 4 the guard of $q$ in the Hurwitz order is the scalar guard of $N(q)$ exactly when $q\in H[1/2]$. Then the guard is $\lbrace x:2^k\mid N(x)\rbrace$, a pure counter at the prime 2. For every instruction with an odd prime in the denominator, there are two states of the same norm on which the instruction behaves differently. By Theorem 5 a set of instructions projects in every program if and only if it lies in $H[1/2]$. On the lattice $\mathbb Z^4$ it is worse. By Theorem 7 an instruction projects there only if it fires on every state, and even the prime 2 is lost, because $\mathbb Z^4$ is not a maximal order.

The table of section 38.14.2.2 shows both effects. Its instructions $(1-2j)/5=(1+2j)^{-1}$ and $(1-2i)/5=(1+2i)^{-1}$ have the guards $H(1+2j)$ and $H(1+2i)$ of norm 5. The scalar program $(\frac15,\frac15)$ fires its first fraction twice from 25. The quaternion program fires the instructions 1, 2 from $1+2i+2j+4k$ and 2, 1 from $1+2i+2j-4k$, so the fired indices are not a function of the norm. The norms of the run can also differ. The state $1+2k$ has norm 5, and neither instruction fires on it, since $(1+2k)(1-2j)/5=\frac15(1+4i-2j+2k)$ and $(1+2k)(1-2i)/5=\frac15(1-2i-4j+2k)$ are not integral. The scalar program sends 5 to 1. The memory for the order of the factors lives at the split primes, and there the norm cannot see it. By Proposition 6 there are $p+1$ guards of norm $p$ at an odd prime $p$, and the norm identifies all of them.

The results leave some questions open.

- Bilateral guards $\lbrace x:axc\in O\rbrace$ are not treated.
- For a maximal order over $\mathbb Q$, the number of integral left ideals of norm $n$ is $\prod(p^{k+1}-1)/(p-1)$ over the split prime powers $p^k$ exactly dividing $n$. This standard count is not proved here, except for the Hurwitz order (Proposition 6). If the class number is larger than 1, not all of these ideals are principal, and Theorem 2 covers them all.
- Theorem 8 is stated for norm-decided principal ideals only. Whether part (b) of Theorem 2, for ideals that are not principal, carries over to number fields is not treated here.
- The note says when the norm projects a program. It does not say which coarser invariant of a state, beyond the norm, would project the programs over a given finite set of instructions.

## 5. Standard facts used

The general statements rest on the following facts from the literature, cited and not proved here.

- (S1) Let $K$ be a finite extension of $\mathbb Q_p$. Then $z\in K$ is integral over $\mathbb Z_p$ if and only if $N_{K/\mathbb Q_p}(z)\in\mathbb Z_p$. The valuation ring of $K$ is the integral closure of $\mathbb Z_p$, and the unique extension of $\lvert\cdot\rvert_p$ is $\lvert N_{K/\mathbb Q_p}(z)\rvert_p^{1/[K:\mathbb Q_p]}$ (Neukirch, Chapter II, §4). The same holds over completions $F_{\mathfrak p}$ of number fields.
- (S2) A quaternion algebra over $\mathbb Q_p$, or over $F_{\mathfrak p}$, is either a division algebra or isomorphic to the algebra of $2\times2$ matrices, and such an isomorphism carries the norm to the determinant and the trace to the trace (Vignéras, Chapter II; Voight, Chapters 12 and 13). Similarly, a quaternion algebra over a number field $F$ that has zero divisors is isomorphic to $M_2(F)$. This is used for $F=\mathbb Q$ and in Theorem 8.
- (S3) If $B_p$ is a division algebra, its norm takes a value of $p$-adic valuation 1. In fact the norm maps $B_p^\times$ onto $\mathbb Q_p^\times$ (Vignéras, Chapter II; Voight, Chapter 13). The same holds over $F_{\mathfrak p}$. This is used only for part (c) of Theorem 3 and the last sentence of Theorem 8(3).
- (S4) Jacobi's four-square theorem: the number of $(X_0,\dots,X_3)\in\mathbb Z^4$ with $\sum X_m^2=n$ is $r_4(n)=8\sum_{t\mid n,\ 4\nmid t}t$. This is used only for Proposition 6 and for the number 144 in Theorem 5(c), which is taken from it.
- (S5) For Theorem 8, the local-global facts for lattices over a Dedekind domain: a finitely generated $R$-submodule $M$ spanning $B$ satisfies $M=\bigcap_{\mathfrak p}M_{(\mathfrak p)}$, and $O/tO\cong\prod_{\mathfrak q\mid t}O_{\mathfrak q}/tO_{\mathfrak q}$ for $t\ne0$ (Reiner, Chapter 1; Voight, Chapter 9).

The sections on the Hurwitz and Lipschitz orders use none of them, except for these two uses of (S4).

## 6. Three local conditions and the trace trick

In this section $O$ is any order in a quaternion algebra $B$ over $\mathbb Q$, and $p$ is a prime. Consider three conditions.

- $(R_p)$ Every $x\in B$ with $N(x)\in\mathbb Z_{(p)}$ lies in $O_{(p)}$.
- $(S_p)$ Some $\pi\in O$ has $p\mid N(\pi)$ and $p\nmid\mathrm{tr}(\pi)$.
- $(D_p)$ If $y\in O$ and $p\mid\mathrm{tr}(xy)$ for every $x\in O$, then $y\in pO$.

Condition (iii) of Theorem 1 at the prime $p$ says exactly that $(S_p)$ fails.

**Lemma 9 (trace trick).** Let $\pi\in O$ with $p\mid N(\pi)$.

1. $\mathrm{tr}(\pi^k)\equiv\mathrm{tr}(\pi)^k\pmod p$ for every $k\ge1$.
2. Let moreover $p\nmid\mathrm{tr}(\pi)$, let $n\ne0$ be an integer divisible by $p$, and write $n=p^kn'$ with $p\nmid n'$. Then $\Psi_+=n'\pi^k$ and $\Psi_-=n'\bar\pi^k$ lie in $O$, their norms are divisible by $n$, and $\Psi_++\Psi_-=n'\mathrm{tr}(\pi^k)$ is an integer prime to $p$.
3. Hence no additive subgroup of $O$ whose elements all have norm divisible by $p$ contains both $\Psi_+$ and $\Psi_-$. In particular $\lbrace x\in O:n\mid N(x)\rbrace$ is not closed under addition.

*Proof.* (1) Put $t=\mathrm{tr}(\pi)$, $m=N(\pi)$ and $t_j=\mathrm{tr}(\pi^j)$. By (E2), $\pi^{j+2}=t\pi^{j+1}-m\pi^j$, so $t_{j+2}=tt_{j+1}-mt_j$, with $t_0=2$ and $t_1=t$. Modulo $p$ this reads $t_{j+2}\equiv tt_{j+1}$, and $t_j\equiv t^j$ follows for $j\ge1$ by induction.

(2) $\bar\pi\in O$. By (E1), $N(\Psi_\pm)=n'^2m^k=n\cdot n'(m/p)^k$, and $m/p$ is an integer. Moreover $\overline{\pi^k}=\bar\pi^k$, so $\Psi_++\Psi_-=n'(\pi^k+\overline{\pi^k})=n'\mathrm{tr}(\pi^k)$. By (1) this integer is prime to $p$.

(3) The sum of the two elements would lie in the subgroup. Its norm is the square of an integer prime to $p$. ∎

**Lemma 10.** $(R_p)$ and $(S_p)$ do not hold together.

*Proof.* Let $\pi$ be as in $(S_p)$ and $x=\pi^2/p$. Then $N(x)=(N(\pi)/p)^2\in\mathbb Z$. By $(R_p)$, $x\in O_{(p)}$, so $\mathrm{tr}(x)=\mathrm{tr}(\pi^2)/p\in\mathbb Z_{(p)}$. Thus $p\mid\mathrm{tr}(\pi^2)$, and $\mathrm{tr}(\pi^2)\equiv\mathrm{tr}(\pi)^2\pmod p$ by Lemma 9. This contradicts $p\nmid\mathrm{tr}(\pi)$. ∎

**Proposition 11 (principal ideals).** Let $b\in O$, $b\ne0$, and $n=N(b)$.

- (a) If $n\ne0$ and $(R_p)$ holds for every prime $p\mid n$, then $Ob=\lbrace x\in O:n\mid N(x)\rbrace$.
- (b) Let $n\ne0$ and let $(S_p)$ hold for a prime $p\mid n$. Then one of the elements $\Psi_\pm$ of Lemma 9 lies outside $Ob$, although $n\mid N(\Psi_\pm)$. If moreover $(D_p)$ holds, then $Ob$ is not norm-decided. Explicitly: if $b\notin pO$, some $x\in O$ has $p\nmid\mathrm{tr}(xb)$, and $\overline{xb}\notin Ob$ although $N(\overline{xb})=N(xb)$ and $xb\in Ob$. If $b\in pO$, then $\pi^2b/p\in O\setminus Ob$, although it has the same norm as $(N(\pi)/p)b\in Ob$.
- (c) If $n=0$, then some element of norm 0 lies outside $Ob$. So $Ob$ is not norm-decided, and (i) of Theorem 1 fails.

*Proof.* (a) Let $x\in O$ with $n\mid N(x)$, and put $y=xb^{-1}$. Then $N(y)=N(x)/n\in\mathbb Z$. If $p\nmid n$, then $b^{-1}=\bar b/n\in O_{(p)}$ and so $y\in O_{(p)}$. If $p\mid n$, then $y\in O_{(p)}$ by $(R_p)$. By (L1), $y\in O$, and $x=yb\in Ob$.

(b) All elements of $Ob$ have norm divisible by $n$, hence by $p$. Lemma 9(3) with the subgroup $Ob$ gives the first claim. Now let $(D_p)$ hold and suppose $Ob=\lbrace x\in O:N(x)\in T\rbrace$.

Step 1. Let $x\in O$ and $\Psi=xb\in Ob$. Then $\bar\Psi\in O$ and $N(\bar\Psi)=N(\Psi)\in T$, so $\bar\Psi\in Ob$. Hence the integer $\mathrm{tr}(\Psi)=\Psi+\bar\Psi$ lies in $Ob$, and $n$ divides its norm $\mathrm{tr}(\Psi)^2$. So $p\mid\mathrm{tr}(xb)$. As $x$ was arbitrary, $(D_p)$ gives $b\in pO$. Read backwards: if $b\notin pO$, there is an $x$ with $p\nmid\mathrm{tr}(xb)$, and for it $\overline{xb}\notin Ob$.

Step 2. Now $\beta=b/p\in O$. Let $\pi$ be as in $(S_p)$, $\Psi=\pi^2\beta\in O$ and $m=N(\pi)/p\in\mathbb Z$. Then $N(\Psi)=N(\pi)^2n/p^2=N(mb)$, and $mb\in Ob$. Hence $N(\Psi)\in T$ and $\Psi\in Ob$, say $\Psi=yb=yp\beta$ with $y\in O$. Since $N(\beta)=n/p^2\ne0$, we may cancel $\beta$ and get $\pi^2=py$. Then $p\mid\mathrm{tr}(\pi^2)\equiv\mathrm{tr}(\pi)^2\pmod p$, a contradiction. So $\pi^2b/p\notin Ob$.

(c) Since $b\ne0$ and the trace form is nondegenerate (E4), and $O$ spans $B$, some $c\in O$ has $\mathrm{tr}(cb)\ne0$. Put $\Psi=\overline{cb}\in O$. Then $N(\Psi)=0=N(b)$. Every $y=xb\in Ob$ satisfies $y\bar b=xN(b)=0$. But $\Psi\bar b=\overline{bcb}$, and $bcb\ne0$: by (E2), $c(bcb)=(cb)^2=\mathrm{tr}(cb)cb-N(cb)=\mathrm{tr}(cb)cb$, which is not 0 because $cb\ne0$. So $\Psi\notin Ob$, while $b\in Ob$ has the same norm 0. ∎

**Proposition 12 (fraction guards).** Let $q\in B$ with $N(q)\ne0$, and $d=d(q)$.

- (a) $I_q$ is an integral left ideal, $I_q\subseteq S_q$, and $d\mid\mathrm{nrd}(I_q)$.
- (b) If $(R_p)$ holds at every prime $p$ with $q\notin O_{(p)}$, then $I_q=S_q$.
- (c) If $(S_p)$ holds at a prime $p$ with $q\notin O_{(p)}$, then $I_q\ne S_q$. More precisely, if $p\nmid d$, then $d\in S_q\setminus I_q$, and this part does not need $(S_p)$. If $p\mid d$, then $S_q$ is not closed under addition.
- (d) For every prime $p$: $q\in O_{(p)}$ if and only if $p\nmid\mathrm{nrd}(I_q)$.

*Proof.* (a) $I_q$ is a subgroup, and $x\in I_q$, $o\in O$ give $(ox)q=o(xq)\in O$. Choose an integer $m\ge1$ with $mq\in O$, which exists because $q$ has rational coordinates. Then $mO\subseteq I_q\subseteq O$, so $I_q$ is a lattice. If $xq\in O$, then $N(x)N(q)=N(xq)\in\mathbb Z$, so $I_q\subseteq S_q$, and every element of $I_q$ has norm divisible by $d$.

(b) Let $x\in S_q$ and $y=xq$, so $N(y)\in\mathbb Z$. At a prime with $q\in O_{(p)}$ we have $y\in O_{(p)}$. At the other primes $y\in O_{(p)}$ by $(R_p)$. By (L1), $y\in O$.

(c) Let $p\nmid d$. Then $N(d)N(q)=d^2a/d=da\in\mathbb Z$, so $d\in S_q$. If $dq\in O$, then $q=d^{-1}(dq)\in O_{(p)}$, because $d$ is prime to $p$. This is false, so $d\notin I_q$. Let $p\mid d$. Lemma 9 with $n=d$ gives $\Psi_\pm$ with $d\mid N(\Psi_\pm)$, so $\Psi_\pm\in S_q$. Their sum is an integer $c$ prime to $p$, and $N(c)N(q)=c^2a/d$ is not an integer, because $p$ divides $d$ but not $c^2a$. So $S_q$ is not a subgroup, while $I_q$ is one.

(d) If $q=o/s$ with $o\in O$ and $p\nmid s$, then $s\in I_q$ and $N(s)=s^2$ is prime to $p$, so $p\nmid\mathrm{nrd}(I_q)$. Conversely, if $p\nmid\mathrm{nrd}(I_q)$, some $x\in I_q$ has $p\nmid N(x)$. Then $x^{-1}=\bar x/N(x)\in O_{(p)}$ and $q=x^{-1}(xq)\in O_{(p)}$. ∎

## 7. Maximal orders over $\mathbb Q$

**Lemma 13 (maximality is local).** If $O$ is maximal, then for every prime $p$ no $\mathbb Z_p$-order of $B_p$ contains $O_p$ properly. (A $\mathbb Z_p$-order is a subring with 1 that is a finitely generated $\mathbb Z_p$-module spanning $B_p$.)

*Proof.* Let $R'\supsetneq O_p$ be a $\mathbb Z_p$-order. It is finitely generated, so $p^mR'\subseteq O_p$ for some $m$. Let $O'$ be the set of $x\in B$ with $x\in R'$ and $x\in O_{(\ell)}$ for every prime $\ell\ne p$. It is a ring containing $O$. For $x\in O'$ we have $p^mx\in O_p\cap B=O_{(p)}$ and $p^mx\in O_{(\ell)}$ for $\ell\ne p$, so $p^mx\in O$ by (L1). Hence $O'\subseteq p^{-m}O$ is a lattice and an order. Pick $r\in R'\setminus O_p$. By (L2) there is $y\in O$ with $y-p^mr\in p^mO_p$. Put $x=y/p^m$. Then $x\in O_{(\ell)}$ for $\ell\ne p$, and $x-r\in O_p\subseteq R'$, so $x\in R'$ and $x\in O'$. But $x\notin O_p$, since $r\notin O_p$. So $O'\supsetneq O$, which contradicts maximality. ∎

**Lemma 14 (ramified primes).** Let $O$ be maximal and $p$ ramified. Then $O_p=\lbrace z\in B_p:N(z)\in\mathbb Z_p\rbrace$, and $w=v_p\circ N$ satisfies $w(x+y)\ge\min(w(x),w(y))$, with equality if $w(x)\ne w(y)$. Consequently $(R_p)$ holds and $(S_p)$ fails.

*Proof.* Let $R=\lbrace z\in B_p:N(z)\in\mathbb Z_p\rbrace$. For $z\in B_p\setminus\mathbb Q_p$ the algebra $K=\mathbb Q_p[z]$ is a commutative subalgebra of dimension 2 of a division algebra, hence a quadratic field. By (E2) the minimal polynomial of each $u\in K\setminus\mathbb Q_p$ is $X^2-\mathrm{tr}(u)X+N(u)$, so $N$ and $\mathrm{tr}$ restrict to the field norm and trace of $K/\mathbb Q_p$ (for $u\in\mathbb Q_p$ both norms are $u^2$ and both traces are $2u$).

($\alpha$) If $z\in R$, then $\mathrm{tr}(z)\in\mathbb Z_p$. For $z\in\mathbb Q_p$, $z^2\in\mathbb Z_p$ gives $z\in\mathbb Z_p$. Otherwise $z$ is integral over $\mathbb Z_p$ by (S1), and so is its trace, which lies in $\mathbb Q_p$.

($\beta$) $R$ is a ring. It is closed under products by (E1), contains $\mathbb Z_p$, and $N(cz)=c^2N(z)$. For sums let $x,y\in R$ with $y\ne0$ and $w(x)\ge w(y)$, and put $z=xy^{-1}$. Then $N(z)=N(x)/N(y)\in\mathbb Z_p$, so $z\in R$, and by (E3) $N(1+z)=1+\mathrm{tr}(z)+N(z)\in\mathbb Z_p$ by ($\alpha$). So $N(x+y)=N(1+z)N(y)\in\mathbb Z_p$. The same computation gives $w(x+y)\ge w(y)=\min(w(x),w(y))$ for all $x,y\in B_p$ with $y\ne0$ and $w(x)\ge w(y)$, because it uses $N(y)\in\mathbb Z_p$ only in the last step. If $w(x)>w(y)$, then $w(y)=w((x+y)-x)\ge\min(w(x+y),w(x))$ forces $w(x+y)\le w(y)$, hence equality.

($\gamma$) Every $\mathbb Z_p$-order lies in $R$, because its elements are integral over $\mathbb Z_p$, so their minimal polynomials have coefficients in $\mathbb Z_p$. In particular $O_p\subseteq R$.

($\delta$) $R$ is finitely generated. For $x\in R$ and $o\in O_p$ we have $xo\in R$, so $\mathrm{tr}(xo)\in\mathbb Z_p$ by ($\alpha$). Hence $R$ lies in the dual lattice $\lbrace y:\mathrm{tr}(yO_p)\subseteq\mathbb Z_p\rbrace$, which is finitely generated because the trace form is nondegenerate (E4), and $\mathbb Z_p$ is noetherian.

So $R$ is a $\mathbb Z_p$-order containing $O_p$, and $R=O_p$ by Lemma 13. If $x\in B$ has $N(x)\in\mathbb Z_{(p)}$, then $x\in R\cap B=O_{(p)}$ by (L1). This is $(R_p)$, and Lemma 10 excludes $(S_p)$. ∎

**Lemma 15 (split primes).** Let $O$ be maximal and $p$ split. Then $O_p\cong M_2(\mathbb Z_p)$, with the norm and the trace corresponding to the determinant and the trace, and $(S_p)$ and $(D_p)$ hold.

*Proof.* By (S2) there is an isomorphism $\varphi:B_p\to M_2(\mathbb Q_p)$ carrying $N$ to $\det$ and $\mathrm{tr}$ to the trace. Let $\Lambda\subseteq\mathbb Q_p^2$ be the $\mathbb Z_p$-span of all $\varphi(o)v$ with $o\in O_p$ and $v\in\mathbb Z_p^2$. It is finitely generated, contains $\mathbb Z_p^2$ and is torsion free over the principal ideal domain $\mathbb Z_p$, so $\Lambda=g\mathbb Z_p^2$ for some $g\in GL_2(\mathbb Q_p)$. Since $\varphi(O_p)\Lambda\subseteq\Lambda$, we get $\varphi(O_p)\subseteq gM_2(\mathbb Z_p)g^{-1}$. The right side is the image of a $\mathbb Z_p$-order, so equality holds by Lemma 13.

$(S_p)$. Let $\pi_0=\varphi^{-1}(gE_{11}g^{-1})\in O_p$, where $E_{11}$ is the matrix unit. Then $N(\pi_0)=0$ and $\mathrm{tr}(\pi_0)=1$. By (L2) there is $\pi\in O$ with $\pi-\pi_0=p\varepsilon$, $\varepsilon\in O_p$. By (E3), $N(\pi)=N(\pi_0)+p\mathrm{tr}(\pi_0\bar\varepsilon)+p^2N(\varepsilon)\equiv0$ and $\mathrm{tr}(\pi)=1+p\mathrm{tr}(\varepsilon)\equiv1\pmod p$, since norms and traces of elements of $O_p$ lie in $\mathbb Z_p$.

$(D_p)$. Let $y\in O$ with $p\mid\mathrm{tr}(xy)$ for all $x\in O$. By linearity $\mathrm{tr}(xy)\in p\mathbb Z_p$ for all $x\in O_p$. Put $Y=g^{-1}\varphi(y)g\in M_2(\mathbb Z_p)$. Taking $x=\varphi^{-1}(gE_{ij}g^{-1})$ gives $\mathrm{tr}(E_{ij}Y)=Y_{ji}\in p\mathbb Z_p$. So $y/p\in O_p\cap B=O_{(p)}$. Since $y/p\in O_{(\ell)}$ for $\ell\ne p$, (L1) gives $y\in pO$. ∎

*Proof of Theorem 1.* Let $N(b)=0$. Then $b\bar b=0$ with $\bar b\ne0$, so $B$ and every $B_p$ have zero divisors. No prime ramifies, every prime divides 0, and (ii) fails. Lemma 15 gives a $\pi$ as in $(S_p)$ at every prime, so (iii) fails. (i) and (i′) fail by Proposition 11(c). By (S2), $B\cong M_2(\mathbb Q)$.

Let $N(b)\ne0$. (ii) implies (i) by Proposition 11(a) and Lemma 14. (i) implies (i′) with $T=N(b)\mathbb Z$. If (i′) holds and a split prime divided $N(b)$, Lemma 15 would give $(S_p)$ and $(D_p)$, contradicting Proposition 11(b). So (i′) implies (ii). Finally, (iii) says that $(S_p)$ fails at every $p\mid N(b)$. By Lemmas 14 and 15, $(S_p)$ fails exactly at the ramified primes, so (iii) is equivalent to (ii). ∎

*Proof of Theorem 2.* (c) implies (a). Let $x\in O$ with $n\mid N(x)$. We show $x\in I_{(p)}$ for every prime $p$, where $I_{(p)}$ is the $\mathbb Z_{(p)}$-span of $I$. Then $x\in I$ by (L1). If $p\nmid n$, some $z\in I$ has $p\nmid N(z)$. Then $z^{-1}=\bar z/N(z)\in O_{(p)}$, so $1=z^{-1}z\in O_{(p)}I\subseteq I_{(p)}$, hence $I_{(p)}=O_{(p)}\ni x$. If $p\mid n$, then $p$ ramifies. Choose $z\in I$ with $v_p(N(z))=v_p(n)$ and put $y=xz^{-1}$. Then $v_p(N(y))=v_p(N(x))-v_p(n)\ge0$, so $y\in O_{(p)}$ by Lemma 14, and $x=yz\in I_{(p)}$.

(a) implies (b) trivially.

(b) implies (c). Let $I=\lbrace x\in O:N(x)\in T\rbrace$, and suppose that a split prime $p$ divides $n$. Since $I$ contains a nonzero integer, there is a largest $m\ge0$ with $I\subseteq p^mO$. Put $J=p^{-m}I$. It is an integral left ideal with $J\not\subseteq pO$ and $\mathrm{nrd}(I)=p^{2m}\mathrm{nrd}(J)$. It is norm-decided: for $y\in O$ we have $y\in J$ if and only if $p^{2m}N(y)\in T$.

If $p\mid\mathrm{nrd}(J)$, let $x\in J$ and $o\in O$. Then $ox\in J$, and $\overline{ox}\in O$ has the same norm, so $\overline{ox}\in J$. Hence the integer $\mathrm{tr}(ox)$ lies in $J$, its norm $\mathrm{tr}(ox)^2$ is divisible by $\mathrm{nrd}(J)$, and $p\mid\mathrm{tr}(ox)$. By $(D_p)$ (Lemma 15), $x\in pO$. So $J\subseteq pO$, a contradiction.

If $p\nmid\mathrm{nrd}(J)$, then $m\ge1$, because $p\mid n=p^{2m}\mathrm{nrd}(J)$. Choose $j\in J$ with $p\nmid N(j)$ and $\pi$ as in $(S_p)$ (Lemma 15). Put $z=p^m(N(\pi)/p)j\in p^mJ=I$ and $y=p^{m-1}\pi^2j\in O$. Both have norm $p^{2m-2}N(\pi)^2N(j)$. Since $I$ is norm-decided, $y\in I=p^mJ$, so $\pi^2j\in pJ\subseteq pO$. As $j^{-1}=\bar j/N(j)\in O_{(p)}$, we get $\pi^2/p\in O_{(p)}$, hence $p\mid\mathrm{tr}(\pi^2)\equiv\mathrm{tr}(\pi)^2\pmod p$ by Lemma 9. This contradicts $p\nmid\mathrm{tr}(\pi)$.

Uniqueness: every integral left ideal of reduced norm $n$ satisfies (c), hence equals $\lbrace x\in O:n\mid N(x)\rbrace$. For right ideals apply conjugation. It maps left ideals to right ideals, because $\overline{OI}=\bar I\bar O=\bar I O$, and it preserves norms and $O$. ∎

*Proof of Theorem 3.* (a) is Proposition 12(a) and (d).

(b) (1) implies (2), because $S_q$ is norm-decided. (2) implies (3) by Theorem 2. (3) and (4) are equivalent by Proposition 12(d), since a prime divides $\mathrm{nrd}(I_q)$ exactly when $q\notin O_{(p)}$. (4) implies (1) by Proposition 12(b) and Lemma 14, because the primes with $q\notin O_{(p)}$ are then ramified.

(c) By (a), $d\mid\mathrm{nrd}(I_q)$. Let $p\mid\mathrm{nrd}(I_q)$, so $p$ ramifies by (3), and put $e=v_p(d)$. By (S3) there is $\varpi\in B_p$ with $v_p(N(\varpi))=1$, and $\varpi\in O_p$ by Lemma 14. By (L2) there is $x\in O$ with $x-\varpi^e\in p^{e+1}O_p$. In the notation of Lemma 14, $w(\varpi^e)=e$ and $w(x-\varpi^e)\ge2e+2$, so $w(x)=e$. Let $M=\prod_{\ell\mid d,\ \ell\ne p}\ell^{v_\ell(d)}$ and $\Psi=Mx$. Then $d\mid N(\Psi)$, so $\Psi\in S_q=I_q$ and $\mathrm{nrd}(I_q)\mid N(\Psi)$. As $p\nmid M$, this gives $v_p(\mathrm{nrd}(I_q))\le e$. So $v_p(\mathrm{nrd}(I_q))=v_p(d)$ at every prime dividing $\mathrm{nrd}(I_q)$, and $\mathrm{nrd}(I_q)=d$.

Right guards: $\lbrace x\in O:qx\in O\rbrace$ is the conjugate of the left guard of $\bar q$, and $N(\bar q)=N(q)$, $\bar q\in O_{(p)}\iff q\in O_{(p)}$. Apply the left statement and conjugation as in the proof of Theorem 2. ∎

## 8. The Hurwitz order

In sections 8 and 9, $B=(-1,-1)_{\mathbb Q}$. The proofs use none of the facts (S1) to (S3).

**Lemma 16 (the order $H$).**

1. $H$ is an order. Its units are the 24 elements of norm 1, namely $\pm1,\pm i,\pm j,\pm k$ and $\frac12(\pm1\pm i\pm j\pm k)$.
2. Elements of $H\setminus L$ have odd norm. For $x\in L$, $N(x)\equiv\sum_mx_m\pmod2$. So every $x\in H$ of even norm lies in $L$ and has an even coordinate sum.
3. For every $x\in B$ there is $h\in H$ with $N(x-h)<1$. Every nonzero left ideal $I$ of $H$ equals $Hb$ for every $b\in I\setminus\lbrace0\rbrace$ of least norm. The generator is unique up to a unit factor on the left, and $N(b)=\mathrm{nrd}(I)$. The same holds for right ideals.

*Proof.* (1) $H$ is a subgroup because $2\omega\in L$. For $l\in L$ each coordinate of $l\omega$ and of $\omega l$ is $\frac12(\pm l_0\pm l_1\pm l_2\pm l_3)$, and all four are congruent to $\frac12\sum l_m$ modulo $\mathbb Z$. So $l\omega,\omega l\in H$. Also $\omega^2=\omega-1$. Hence $HH\subseteq H$, and $H$ is a lattice containing 1. If $u$ is a unit, $N(u)N(u^{-1})=1$ with both factors positive integers, so $N(u)=1$. Conversely, $N(u)=1$ gives $u^{-1}=\bar u\in H$. Solving $\sum x_m^2=1$ in $H$ gives the 24 elements listed.

(2) Let $x=X/2$ with all $X_m$ odd. Then $X_m^2\equiv1\pmod8$, so $N(x)=\frac14\sum X_m^2$ is odd. For $x\in L$, $x_m^2\equiv x_m\pmod2$.

(3) Round each coordinate of $x$ to an integer. This gives $l\in L$ with $\lvert x_m-l_m\rvert\le\frac12$, so $N(x-l)\le1$. If equality holds, all four differences are $\pm\frac12$, so $x\in H$ and we take $h=x$. Otherwise take $h=l$. Now let $I\ne0$ be a left ideal and $b\in I\setminus\lbrace0\rbrace$ of least norm. For $\Psi\in I$ choose $h$ with $N(\Psi b^{-1}-h)<1$ and put $r=\Psi-hb\in I$. Then $N(r)=N(\Psi b^{-1}-h)N(b) < N(b)$, so $r=0$ and $\Psi=hb$. If $Hb=Hb'$, then $b'=ub$ and $b=u'b'$ with $u,u'\in H$, so $N(u)N(u')=1$ and $u$ is a unit. Finally $\mathrm{nrd}(Hb)=N(b)$ as noted in section 2. For right ideals use $b^{-1}\Psi$ in place of $\Psi b^{-1}$, or conjugation. ∎

**Lemma 17 (the prime 2).** $(1+i)H=H(1+i)=\lbrace x\in H:2\mid N(x)\rbrace$, and $H(1+i)^k=\lbrace x\in H:2^k\mid N(x)\rbrace$ for every $k\ge0$. Moreover $(1+i)^2=2i$, so $H(1+i)^{2k}=2^kH$. Consequently $(R_2)$ holds for $H$, and an element of $H[1/2]$ with integer norm lies in $H$.

*Proof.* Let $x=a+bi+cj+dk\in H$ have even norm. By Lemma 16, $x\in L$ and $a+b+c+d$ is even. We have

$$
x(1-i)=(a+b)+(b-a)i+(c-d)j+(c+d)k,\qquad(1-i)x=(a+b)+(b-a)i+(c+d)j+(d-c)k .
$$

All coordinates in each product have the same parity, because $a+b\equiv b-a$, $c+d\equiv c-d$ and $a+b\equiv c+d\pmod2$. So $x(1-i)/2$ and $(1-i)x/2$ lie in $H$, and since $(1-i)(1+i)=2$, $x\in H(1+i)\cap(1+i)H$. Elements of $H(1+i)$ and $(1+i)H$ have even norm, because $N(1+i)=2$. For the powers use induction: if $2^k\mid N(x)$ with $k\ge1$, write $x=y(1+i)$ with $y\in H$. Then $2^{k-1}\mid N(y)$. The identity $(1+i)^2=1+2i+i^2=2i$ and the fact that $i$ is a unit give $H(1+i)^{2k}=2^kH$.

$(R_2)$: let $x\in B$ with $N(x)\in\mathbb Z_{(2)}$. Choose $a\ge0$ and an odd $s$ with $y=2^asx\in H$. Then $N(y)=4^as^2N(x)$ is an integer with $v_2(N(y))\ge2a$, so $y\in H(1+i)^{2a}=2^aH$. Hence $sx\in H$, and $x\in H_{(2)}$. If $x\in H[1/2]$ and $N(x)\in\mathbb Z$, the same argument works with $s=1$. ∎

**Lemma 18 (odd primes).** For every odd prime $p$ the orders $H$ and $L$ satisfy $(S_p)$ and $(D_p)$.

*Proof.* The sets $\lbrace u^2\bmod p\rbrace$ and $\lbrace-1-v^2\bmod p\rbrace$ each have $(p+1)/2$ elements, so they meet. Thus there are integers $u,v$ with $p\mid1+u^2+v^2$. Then $\pi=1+ui+vj\in L$ has $N(\pi)=1+u^2+v^2$ and $\mathrm{tr}(\pi)=2$, which gives $(S_p)$.

$(D_p)$: let $y$ lie in $H$ (or in $L$) with $p\mid\mathrm{tr}(xy)$ for all $x$ in the order. The elements $x=1,-i,-j,-k$ give $\mathrm{tr}(xy)=2y_0,2y_1,2y_2,2y_3$. If $p$ divides these four integers, write $2y_m=pt_m$. Since $p$ is odd, $t_m\equiv2y_m\pmod2$, so the $t_m$ all have the same parity as the $2y_m$. Hence $y/p=\frac12\sum t_me_m$ lies in $H$, and in $L$ if $y\in L$. ∎

The order $H$ is maximal and $(-1,-1)_{\mathbb Q}$ ramifies exactly at 2, but this is not needed. Lemmas 17 and 18 supply the conditions of section 6 directly.

*Proof of Theorem 4.* By Proposition 12(a), $I_q$ is an integral left ideal, so $I_q=Hb_q$ with $N(b_q)=\mathrm{nrd}(I_q)$ by Lemma 16.

- (a) implies (c) by Proposition 11(a) with $(R_2)$ from Lemma 17.
- (c) implies (b) trivially.
- (b) implies (a): an odd prime dividing $N(b_q)$ gives $(S_p)$ and $(D_p)$ by Lemma 18, which contradicts Proposition 11(b).
- (a) and (e) are equivalent. By Proposition 12(d), $q\in H_{(p)}$ if and only if $p\nmid N(b_q)$. And $q\in H_{(p)}$ for every odd $p$ holds exactly when the coordinates of $q$ in the basis $1,i,j,\omega$ lie in $\bigcap_{p\text{ odd}}\mathbb Z_{(p)}=\mathbb Z[1/2]$, that is, when $q\in H[1/2]$.
- (e) implies (d) by Proposition 12(b): the only prime with $q\notin H_{(p)}$ can be 2, and $(R_2)$ holds.
- (d) implies (b), because $S_q$ is norm-decided.

If (a) holds with $N(b_q)=2^k$, then $b_q\in H(1+i)^k$ by Lemma 17, so $b_q=u(1+i)^k$ with $N(u)=1$, and $I_q=H(1+i)^k$. Moreover $d(q)\mid N(b_q)$ by Proposition 12(a), say $d(q)=2^j$ with $j\le k$. Then $(1+i)^j\in S_q=I_q=H(1+i)^k$, so $2^k\mid2^j$, and $d(q)=2^k$. The last sentence of the theorem holds because $\lbrace x:xb^{-1}\in H\rbrace=Hb$. ∎

*Proof of Theorem 5.* (a) Let $x$ be a state and $r_i=N(q_i)$. By Theorem 4(d), $xq_i\in H$ if and only if $N(x)r_i\in\mathbb Z$. So the least index that fires is the same for $x$ and for $N(x)$. If it is $i$, then $N(T_Q(x))=N(x)r_i=T_P(N(x))$. If there is none, both sides stay fixed.

(b) (α) implies (β) by (a), and (β) implies (γ) trivially. Suppose (γ), let $q\in F$, and let $(q)$ project onto $P=(r_1,\dots)$. For $x\ne0$ we have $x\in I_q$ if and only if $\iota_{(q)}(x)=1$, that is, if and only if $\iota_P(N(x))=1$. So $I_q\setminus\lbrace0\rbrace$ is a union of sets of states of fixed norm. Since 0 is the only element of norm 0 and lies in $I_q$, the guard $I_q$ is norm-decided, and $q\in H[1/2]$ by Theorem 4. For the weaker condition let $N(q)\ne1$, and let $x,x'$ be states of norm $m$. Then $N(T_{(q)}(x))$ is $mN(q)$ or $m$ according to whether $q$ fires on $x$, and these two values differ. If $N(T_{(q)}(x))$ depends only on $N(x)$, then $q$ fires on $x$ if and only if it fires on $x'$. So again $I_q$ is norm-decided.

(c) The first instruction of $\bigl(1,(1+2j)^{-1}\bigr)$ fires on every state and changes nothing, and the same holds for the fraction 1 in $(1,\frac15)$. The guard of $(1+2j)^{-1}$ is $H(1+2j)$ by the last sentence of Theorem 4. For $q=(1+2i)(1+2j)^{-1}$ we have $(1+2j)^{-1}=(1-2j)/5$, hence $q=\frac15(1+2i-2j-4k)$ and $N(q)=25/25=1$. Further $(1-2i)q=5(1+2j)^{-1}=1-2j\in H$, while $(1+2i)q=(1+2i)^2(1-2j)/5=(-3+4i)(1-2j)/5=\frac15(-3+4i+6j-8k)\notin H$. Both states have norm 5, so $\iota_{(q)}$ is not a function of the norm. Since $1-2i\in I_q$ and $1\notin I_q$, the generator of $I_q$ has norm 5, and $I_q=H(1-2i)$. The states of norm 5 in $H(1-2i)$ are the products $u(1-2i)$ with $N(u)=1$, so there are 24 of them. By Proposition 6 there are $24\sigma(5)=144$ states of norm 5. ∎

*Proof of Proposition 6.* First we count the elements of $H$ of norm $n$. If $n$ is even, they lie in $L$ by Lemma 16, so there are $r_4(n)$ of them. By (S4), with $n=2^am$, $a\ge1$ and $m$ odd, the divisors $t$ of $n$ with $4\nmid t$ are $t$ and $2t$ for $t\mid m$, so $r_4(n)=8\cdot3\sigma(m)=24\sigma(n_{\mathrm{odd}})$. If $n$ is odd, there are $r_4(n)=8\sigma(n)$ elements in $L$. The elements of $H\setminus L$ of norm $n$ are the $X/2$ with all $X_m$ odd and $\sum X_m^2=4n$. Since squares are $0$ or $1$ modulo 4 and $4$ divides $4n$, the solutions of $\sum X_m^2=4n$ have all $X_m$ even or all odd. The even ones are $2Y$ with $\sum Y_m^2=n$, and there are $r_4(4n)=8(\sigma(n)+2\sigma(n))=24\sigma(n)$ solutions in all, so $16\sigma(n)$ are odd. The total is $8\sigma(n)+16\sigma(n)=24\sigma(n)$.

By Lemma 16(3) each left ideal of reduced norm $n$ is $Hb$ with $N(b)=n$, and its elements of norm $n$ are exactly its 24 generators $ub$. So there are $24\sigma(n_{\mathrm{odd}})/24=\sigma(n_{\mathrm{odd}})$ ideals. Every guard is such an ideal, and every $Hb$ is the guard of $b^{-1}$. By Theorem 4 the guard $Hb$ is norm-decided if and only if $N(b)$ is a power of 2, and then it is $H(1+i)^k$. The listed numbers are $\sigma$ of $1,3,1,5,3,7,1,9,5,11,3,13,7$, and $\sigma(p)=p+1$. ∎

## 9. The Lipschitz order

**Lemma 19 (parity).** For $y\in L$ we have $\omega y\in L$ if and only if $N(y)$ is even, and $y\omega\in L$ if and only if $N(y)$ is even.

*Proof.* Each coordinate of $(1+i+j+k)y$ and of $y(1+i+j+k)$ has the form $\pm y_0\pm y_1\pm y_2\pm y_3$, so it is congruent to $\sum y_m\equiv N(y)$ modulo 2 (Lemma 16(2)). Thus $\omega y$ has integer coordinates exactly when $N(y)$ is even, and likewise $y\omega$. ∎

*Proof of Theorem 7.* (1) Let $N(b)$ be even. Then $\omega b\in H$ has the even norm $N(b)$, so $\omega b\in L$ by Lemma 16(2). It does not lie in $Lb$, because $\omega b=yb$ forces $y=\omega\notin L$. Since $b\in Lb$ has the same norm, $Lb$ is not norm-decided. Let $N(b)$ be odd and larger than 1. An odd prime divides $N(b)$, and Proposition 11(b) applies to the order $L$ by Lemma 18. The units of $L$ are its elements of norm 1, so the second sentence follows.

(2) If $q\in L$, then $J_q=L$, and $N(q)\in\mathbb Z$ gives $S^L_q=L$. Conversely let $J_q=S^L_q$ and $d=d(q)$. If an odd prime $p$ divides $d$, Lemma 9 in $L$, with $\pi$ from Lemma 18 and $n=d$, gives two elements of $S^L_q$ whose sum is an integer $c$ with $p\nmid c$, and $c\notin S^L_q$ as in the proof of Proposition 12(c). Then $S^L_q$ is not a subgroup, while $J_q$ is. If $d=2^j$ with $j\ge1$, the elements $(1+i)^j\in L$ and $\omega(1+i)^j$ have norm $2^j$, and the second lies in $L$ by Lemma 16(2). Both lie in $S^L_q=J_q$. So $y=(1+i)^jq\in L$ and $\omega y\in L$. But $N(y)=2^jN(q)$ is the numerator of $N(q)$, which is odd because $d$ is even. This contradicts Lemma 19. If $d=1$, then $1\in S^L_q=J_q$, so $q\in L$.

(3) The description of $J_\omega$ is Lemma 19. It is norm-decided. By Lemma 16(2) it is the kernel of $x\mapsto\sum x_m\bmod2$, so its index is 2. All its norms are even and $N(1+i)=2$, so $\mathrm{nrd}(J_\omega)=2$. By (E5), $[L:Lc]=N(c)^2$ for every $c\ne0$, which is never 2. So $J_\omega$ is not principal.

(4) If $q\in L$, every state fires, and $(q)$ projects onto $(N(q))$, a fraction that is an integer. Conversely let $(q)$ project onto $P=(r_1,\dots)$. Choose an integer $D\ge1$ with $Dq\in L$. The state $D$ fires, so $\iota_P(D^2)=1$ and $D^2N(q)=N(Dq)=T_P(D^2)=D^2r_1$. Hence $r_1=N(q)$. For every state $x$, $q$ fires on $x$ if and only if $\iota_P(N(x))=1$, that is, if and only if $N(x)N(q)\in\mathbb Z$. So $J_q=S^L_q$, and $q\in L$ by (2).

(5) $N(\omega)=1$, but $\omega\notin L_{(2)}$, so $(R_2)$ fails. Every $x\in L$ has $\mathrm{tr}(x)=2x_0$, so $(S_2)$ fails. ∎

So in $L$ the prime 2 behaves like a split prime for the guard of $\omega$, and Theorem 7 shows that the lattice $\mathbb Z^4$ admits no norm projection of an instruction that ever blocks.

## 10. Number fields: proof of Theorem 8

We repeat sections 6 and 7 with the following changes. Write $v_{\mathfrak p}$ for the valuation at $\mathfrak p$, $R_{(\mathfrak p)}$ for the localization, $R_{\mathfrak p}$ and $F_{\mathfrak p}$ for the completions, $O_{(\mathfrak p)}=R_{(\mathfrak p)}O$ and $O_{\mathfrak p}=R_{\mathfrak p}\otimes O$. A *lattice* is a finitely generated $R$-submodule spanning $B$. Facts (L1) and (L2) become (S5) together with $B\cap O_{\mathfrak p}=O_{(\mathfrak p)}$. Elements of $O$ have reduced norm and trace in $R$, and $\bar x\in O$. The identities (E1) to (E4) hold with $\mathrm{nrd}$ and $\mathrm{trd}$.

Since $\mathfrak p$ need not be principal, division by $p$ is replaced as follows. Fix $t\in\mathfrak p\setminus\mathfrak p^2$, and by the Chinese remainder theorem an $s\in R$ with $v_{\mathfrak p}(s)=0$ and $v_{\mathfrak q}(s)\ge v_{\mathfrak q}(t)$ for every prime $\mathfrak q\ne\mathfrak p$ dividing $tR$. Then $v_{\mathfrak p}(s/t)=-1$, while $s/t\in R_{(\mathfrak q)}$ for every $\mathfrak q\ne\mathfrak p$, and $t$ generates $\mathfrak pR_{\mathfrak p}$. The conditions read: $(R_{\mathfrak p})$ every $x\in B$ with $\mathrm{nrd}(x)\in R_{(\mathfrak p)}$ lies in $O_{(\mathfrak p)}$; $(S_{\mathfrak p})$ some $\pi\in O$ has $\mathrm{nrd}(\pi)\in\mathfrak p$ and $\mathrm{trd}(\pi)\notin\mathfrak p$; $(D_{\mathfrak p})$ if $y\in O$ and $\mathrm{trd}(xy)\in\mathfrak p$ for all $x\in O$, then $y\in\mathfrak pO$.

- **Lemma 9.** Part 1 holds modulo $\mathfrak p$ with the same recurrence. In part 2 let $\mathfrak n\subseteq\mathfrak p$ be a nonzero ideal and $k=v_{\mathfrak p}(\mathfrak n)$. Choose $c\in R$ with $v_{\mathfrak p}(c)=0$ and $v_{\mathfrak q}(c)\ge v_{\mathfrak q}(\mathfrak n)$ for the other primes $\mathfrak q$ dividing $\mathfrak n$. Then $\Psi_+=c\pi^k$ and $\Psi_-=c\bar\pi^k$ have reduced norms in $\mathfrak n$, and their sum $c\cdot\mathrm{trd}(\pi^k)$ is not in $\mathfrak p$, so its reduced norm is not in $\mathfrak p$.
- **Lemma 10.** Put $x=\pi^2/t$. Then $v_{\mathfrak p}(\mathrm{nrd}(x))=2v_{\mathfrak p}(\mathrm{nrd}(\pi))-2\ge0$, so $x\in O_{(\mathfrak p)}$ by $(R_{\mathfrak p})$, and $\mathrm{trd}(\pi^2)/t\in R_{(\mathfrak p)}$. Hence $\mathrm{trd}(\pi)^2\equiv\mathrm{trd}(\pi^2)\equiv0\pmod{\mathfrak p}$, and $\mathrm{trd}(\pi)\in\mathfrak p$, a contradiction.
- **Proposition 11.** Part (a) is unchanged, with $b^{-1}=\bar b/\mathrm{nrd}(b)\in O_{(\mathfrak p)}$ at primes not containing $\mathrm{nrd}(b)$. In part (b), Step 1 gives $\mathrm{trd}(xb)\in\mathfrak p$ for all $x$, hence $b\in\mathfrak pO$ by $(D_{\mathfrak p})$, and so $b/t\in O_{\mathfrak p}$. In Step 2 put $\Psi=\pi^2(s/t)b$. It lies in $O$: at $\mathfrak p$ because $b/t\in O_{\mathfrak p}$ and $s$ is a unit there, at every other prime because $s/t\in R_{(\mathfrak q)}$. Put $m=\mathrm{nrd}(\pi)s/t$. It lies in $R$, because $v_{\mathfrak p}(\mathrm{nrd}(\pi))\ge1$. Then $\mathrm{nrd}(\Psi)=\mathrm{nrd}(mb)$ with $mb\in Ob$. If $\Psi=yb$, then $y=\pi^2s/t\in O$, so $\mathrm{trd}(\pi^2)s/t\in R$, and $v_{\mathfrak p}(\mathrm{trd}(\pi^2))\ge1$, the same contradiction as in Lemma 10. Part (c) is unchanged, since $O$ spans $B$ over $F$.
- **Proposition 12.** In (a), $d\mid\mathrm{nrd}(I_q)$ becomes $\mathrm{nrd}(I_q)\subseteq\mathfrak d$. In (c), if $\mathfrak p\nmid\mathfrak d$, choose $\delta\in\mathfrak d\setminus\mathfrak p$. Then $\delta\in S_q$, since $\delta^2\in\mathfrak d$, and $\delta\notin I_q$, since $\delta q\in O$ would give $q\in O_{(\mathfrak p)}$. If $\mathfrak p\mid\mathfrak d$, Lemma 9 with $\mathfrak n=\mathfrak d$ shows that $S_q$ is not closed under addition. (b) and (d) are unchanged.
- **Lemma 13.** In the construction, $t^mR'\subseteq O_{\mathfrak p}$, and the element $y\in O$ is chosen by (S5) with $y\equiv t^mr$ modulo $t^mO_{\mathfrak p}$ and $y\in t^mO_{\mathfrak q}$ at the other primes $\mathfrak q$ dividing $t$. Then $x=y/t^m$ lies in $O_{(\mathfrak q)}$ for all $\mathfrak q\ne\mathfrak p$, and the rest is unchanged.
- **Lemmas 14 and 15.** $R_{\mathfrak p}$ is a complete discrete valuation ring, and (S1), (S2) hold over $F_{\mathfrak p}$, so the proofs are unchanged up to $(D_{\mathfrak p})$. There the matrix $Y$ lies in $tM_2(R_{\mathfrak p})$, so $y\in tO_{\mathfrak p}=(\mathfrak pO)_{\mathfrak p}$. At every prime $\mathfrak q\ne\mathfrak p$ we have $(\mathfrak pO)_{(\mathfrak q)}=O_{(\mathfrak q)}\ni y$. By (S5) applied to the lattice $\mathfrak pO$, $y\in\mathfrak pO$.
- **Theorem 1.** (ii) implies (iii): at a ramified $\mathfrak p$, $(S_{\mathfrak p})$ fails by Lemmas 14 and 10. (iii) implies (ii): at a split $\mathfrak p$ the element $\pi$ of Lemma 15 violates (iii). If $\mathrm{nrd}(b)=0$, then $B$ has zero divisors and $B\cong M_2(F)$. No prime ramifies, every prime contains 0, Lemma 15 violates (iii) at every prime, and Proposition 11(c) applies.
- **Theorem 2.** The proof that (c) implies (a) is unchanged, with $z\in I$ chosen so that $v_{\mathfrak p}(\mathrm{nrd}(z))=v_{\mathfrak p}(\mathfrak n)$. For the converse, if a split prime $\mathfrak p$ divided $\mathfrak n$, Lemma 9 would give $\Psi_\pm\in I$ whose sum $c$ lies in $I$ although $\mathrm{nrd}(c)\notin\mathfrak p\supseteq\mathfrak n$.
- **Theorem 3.** By Proposition 12(d) a prime $\mathfrak p$ divides $\mathrm{nrd}(I_q)$ exactly when $q\notin O_{(\mathfrak p)}$, so the second and the third condition of Theorem 8(3) are equivalent. They imply $I_q=S_q$ by Proposition 12(b) and Lemma 14, and they follow from $I_q=S_q$ by Proposition 12(c) and Lemma 15. In part (c) choose $M\in R$ with $v_{\mathfrak p}(M)=0$ and $v_{\mathfrak l}(M)\ge v_{\mathfrak l}(\mathfrak d)$ for the other primes $\mathfrak l$ dividing $\mathfrak d$, and $x\in O$ with $x\equiv\varpi^e$ modulo $\mathfrak p^{e+1}O_{\mathfrak p}$, where $e=v_{\mathfrak p}(\mathfrak d)$. Then $\Psi=Mx\in S_q=I_q$ and $v_{\mathfrak p}(\mathrm{nrd}(I_q))\le e$.

Right ideals and right guards follow by conjugation as before. ∎

## 11. Literature and what is new

- The Hurwitz order: A. Hurwitz, *Über die Zahlentheorie der Quaternionen*, Nachrichten von der Gesellschaft der Wissenschaften zu Göttingen, Mathematisch-Physikalische Klasse, 1896, 313–340, and *Vorlesungen über die Zahlentheorie der Quaternionen*, Springer, 1919, [doi:10.1007/978-3-642-47536-8](https://doi.org/10.1007/978-3-642-47536-8). The Euclidean property, the principal left ideals and the 24 units of Lemma 16 are there. A modern account is J. H. Conway and D. A. Smith, *On Quaternions and Octonions*, A K Peters, 2003, [doi:10.1201/9781439864180](https://doi.org/10.1201/9781439864180).
- The four-square theorem: C. G. J. Jacobi, *Fundamenta nova theoriae functionum ellipticarum*, Königsberg, 1829. Counting Hurwitz elements by $24\sigma(n_{\mathrm{odd}})$ as in Proposition 6 is classical.
- Local structure of maximal orders: M.-F. Vignéras, *Arithmétique des algèbres de quaternions*, Lecture Notes in Mathematics 800, Springer, 1980, [doi:10.1007/BFb0091027](https://doi.org/10.1007/BFb0091027); I. Reiner, *Maximal Orders*, Academic Press, 1975; J. Voight, *Quaternion Algebras*, Graduate Texts in Mathematics 288, Springer, 2021, [doi:10.1007/978-3-030-56694-4](https://doi.org/10.1007/978-3-030-56694-4). Lemmas 13 to 15 are textbook facts. In particular the description $O_p=\lbrace z:N(z)\in\mathbb Z_p\rbrace$ at a ramified prime and $O_p\cong M_2(\mathbb Z_p)$ at a split prime are standard. They are proved here from (S1) and (S2) to keep the note complete.
- Integrality and norms in local fields: J. Neukirch, *Algebraic Number Theory*, Grundlehren der mathematischen Wissenschaften 322, Springer, 1999, Chapter II, §4, [doi:10.1007/978-3-662-03983-0](https://doi.org/10.1007/978-3-662-03983-0).
- FRACTRAN: J. H. Conway, *FRACTRAN: a simple universal programming language for arithmetic*, in Open Problems in Communication and Computation, Springer, 1987, 4–26, [doi:10.1007/978-1-4612-4808-8_2](https://doi.org/10.1007/978-1-4612-4808-8_2).

The local facts are known, and Theorems 1 to 3 follow from them quickly. What is added here is the form in which the norm question is answered: the equivalence of (i), (i′), (ii) and (iii) for elements, the equivalence of norm-decided and divisibility-decided ideals in Theorem 2, the intrinsic criterion for fraction guards in Theorem 3, the trace trick of Lemma 9, which gives explicit pairs of elements of equal norm and needs no counting of ideals, and the consequences for quaternion FRACTRAN in Theorems 4, 5 and 7, with the examples of Theorem 5(c). The companion note [single-prime-quaternion-fractran.md](single-prime-quaternion-fractran.md) studies programs over one prime. Its Lemma 6, that an element of $H[1/2]$ with integer norm lies in $H$, is the last statement of Lemma 17. A short literature search found no statement of these criteria for quaternion guards. The search was limited, and no claim of priority is made. The theorems are written proofs and have not been checked by a proof assistant.

## 12. Finite checks

The program [norm-decided-quaternion-guards.py](norm-decided-quaternion-guards.py) uses only the Python standard library and exact rational arithmetic, and reads no files. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch38-structure-theorems/norm-decided-quaternion-guards.py
```

It prints one line per check and ends with `49 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 8 seconds of processor time. The labels at the start of the lines name the theorems (T), the lemmas (L) and the proposition (P). A guard is computed as a lattice: $I_q$ is the dual of $\mathbb Z^4+\sum_a\mathbb Zc(e_aq)$, where $c$ denotes coordinates in the basis $e_1,\dots,e_4$ of the order. Two sets that are unions of cosets of $mO$, such as a guard, an ideal $Ob$ or a set $\lbrace x:n\mid N(x)\rbrace$, are compared on all $m^4$ cosets, so these comparisons are exact. A statement that a set is not norm-decided is checked by an explicit pair of elements of equal norm, one inside and one outside, built as in the proofs. The samples come from a fixed linear congruential generator, so every run is the same.

| Statement | Range checked |
| --- | --- |
| maximality, ramified primes | six orders: $H$ in $(-1,-1)$, and orders in $(-1,-3)$, $(-2,-5)$, $(-1,3)$, $(-1,-7)$, $(1,1)=M_2(\mathbb Q)$ of discriminants 2, 3, 5, 6, 7, 1, and one of discriminant 11 in $(-1,-11)$; each is closed under products and has $\lvert\det\mathrm{tr}(e_ae_b)\rvert=\mathrm{disc}^2$ |
| Lemmas 14, 15 | in the six orders, an element with $p\mid N(x)$ and $p\nmid\mathrm{tr}(x)$ exists modulo $pO$ exactly at the split primes $p\le13$ |
| Theorem 1 | in each of the six orders all 80 nonzero $b$ with coordinates in $\lbrace-1,0,1\rbrace$: if (ii) holds, (i) on all cosets of $N(b)O$ and (iii) modulo $pO$; if (ii) fails, the explicit elements of Lemma 9 and Proposition 11; the 32 elements of norm 0 in $M_2(\mathbb Z)$ |
| Theorem 2 | in the order of discriminant 11: all left ideals of norm 2, 3, 5, 7, 11, with $p+1$ at the split primes and 1 at 11, which are principal and which are not, the ideal of norm 11 equal to $\lbrace x:11\mid N(x)\rbrace$, ideals of norms 6 and 22, explicit pairs for 46 ideals with a split prime in the norm |
| Theorem 3 | 24 sampled $q$ in each of four orders (discriminants 2, 6, 1, 7), left and right guards, with $\mathrm{lcm}$ of the denominators at most 10 |
| Lemmas 9, 16, 17, 18 | 300 sampled $\pi$ and $k\le8$; the 16 cosets of $2H$; $H(1+i)^k$ for $k\le4$ on all cosets of $2^kH$; $(R_2)$ for quaternions $X/(sD)$ with small $X$; all odd primes below 200 |
| Theorem 4 | 60 sampled $q=AB^{-1}$ in $H$, 40 with a guard of 2-power norm and 20 without |
| Theorem 5 | 25 sampled programs over $H[1/2]$ with 1 to 4 instructions, 10 steps from every fifth state of norm at most 30; for the 20 instructions above outside $H[1/2]$ a pair of states of equal norm with different firing; the two examples of part (c); the table of section 38.14.2.2 and the state $1+2k$ |
| Proposition 6 | element and ideal counts for $n\le40$, the list for $n=2,\dots,14$, norm-decided guards for $n\le24$ |
| Lemma 19, Theorem 7 | the 16 cosets of $2L$; all 4776 elements $b\in L$ with $2\le N(b)\le30$; the guard of $\omega$; 60 sampled $q$ with modulus at most 12 |

The checks do not cover the general case of any statement. They test Theorems 1 to 3 in seven maximal orders with small elements and small denominators, and the Hurwitz and Lipschitz statements up to small norms. Theorem 8 has no numerical test. The program certifies maximality with the discriminant criterion and finds the ramified primes with Hilbert symbols, both standard facts (Voight, Chapters 14 and 15) that the proofs do not use. The reduced norm of a computed ideal is the greatest common divisor of the norm form on a basis, and the program also checks that the index is the square of this number. No proof in this note uses a computed value.
