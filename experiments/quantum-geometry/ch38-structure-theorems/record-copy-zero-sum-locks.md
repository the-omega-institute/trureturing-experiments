# Which record copies cannot be undone

A quantum system can leave copies of a record in its surroundings. Each copy multiplies the off-diagonal entries of the density matrix by an overlap. Some of the copies are then reversed. When does the old matrix come back, and which families of copies prevent this for every choice of the reversed copies, except perhaps for all of them? If all overlaps have modulus one, a family has this property exactly when no nonempty subfamily of its phases has product $1$. So the question becomes a zero-sum problem in a group of phases. For $m$-th roots of unity on a qubit the longest such family has $m-1$ copies, and it consists of one primitive root repeated. For sign records on a $d$-level system the longest one has $d-1$ copies. The number of copies alone decides nothing.

## 1. The question

[Section 38.7](https://github.com/the-omega-institute/trureturing-books/blob/0a5dcc433a79076bedeed9a59acae2f78b3d1adf/books/quantum-geometry/en/ch39-s15-brahman-real-axis-and-orthogonal-dream.md) of *Geometric Intuition for Quantum Computing* uses records of this kind to separate a private dream from a shared waking world. Each observer or piece of environment holds one copy of a record. A coherence that has been suppressed by the copies can be recovered by reversing them. In the model of the section, waking means that at least three copies exist, $M\ge3$, so that the reversal of one's own copy leaves at least two others.

The section already gives the criterion for one entry and one choice of reversed copies. Reversing the copies in $S$ multiplies a nonzero entry $\rho_{ij}$ by $\prod_{l\in S}\lvert c_l\rvert^2\prod_{l\notin S}c_l$, and this is $1$ if and only if all $\lvert c_l\rvert=1$ and the overlaps of the copies that are not reversed multiply to $1$. Special cases are proved in Lean: all copies reversed, all copies but one when the others have overlaps of modulus one, and the failure for a single reversed copy with $\lvert c_l\rvert<1$ ([`joint_coherent_reversal`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/ObserverMemory/JointCoherentReversal.lean#L53), [`surviving_copy_blocks_reversal`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/ObserverMemory/JointCoherentReversal.lean#L107), [`phase_record_recovery_criterion`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/ObserverMemory/CoherentReversal/PhaseRecordRecoveryCriterion.lean#L32)).

This note asks about whole families. Which families of copies block every partial reversal? How long can they be? What does a threshold such as $M\ge3$ mean?

A small example shows what happens. Let every overlap be the quarter turn $c_l=\mathrm i$. With $M$ copies, reversing the set $S$ restores the entry exactly when the number of copies outside $S$ is divisible by $4$.

| number $M$ of quarter-turn copies | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| sets $S$ that restore the entry, out of $2^M$ | 1 | 1 | 1 | 2 | 6 | 16 | 36 | 72 |

Up to three copies only the full reversal works. With four copies the records have already cancelled each other and doing nothing works too. With five copies one may reverse any single one of them. So three copies block and four or five do not. In the other direction, one copy with $c\ne1$ already blocks.

## 2. Definitions and results

**Records.** Let $\rho$ be a complex $d\times d$ matrix, $d\ge1$. It need not be positive or Hermitian. There are $M\ge0$ copies, numbered by $[M]=\lbrace1,\dots,M\rbrace$. Copy $l$ stores a unit vector $e_l(i)\in\mathbb C^{n_l}$ for each level $i$. Its *overlaps* are

$$
C_l(i,j)=\sum_a e_l(i)_a\overline{e_l(j)_a},\qquad \lvert C_l(i,j)\rvert\le1,\qquad C_l(i,i)=1 .
$$

Writing the copy, $\lvert i\rangle\mapsto\lvert i\rangle\otimes e_l(i)$, and tracing it out multiplies $\rho_{ij}$ by $C_l(i,j)$. *Reversing* the copy means applying the same operation with the conjugated vectors $\overline{e_l(i)}$. This multiplies $\rho_{ij}$ by $\overline{C_l(i,j)}$. For $S\subseteq[M]$ let $R_S\rho$ be the result of writing all $M$ copies and then reversing those in $S$. Then

$$
(R_S\rho)_{ij}=f_S(i,j)\,\rho_{ij},\qquad f_S(i,j)=\prod_{l\in S}\lvert C_l(i,j)\rvert^2\prod_{l\notin S}C_l(i,j). \tag{1}
$$

The set $S$ *restores* $\rho$ if $R_S\rho=\rho$. The family of copies is *locked* on $\rho$ if no $S\ne[M]$ restores $\rho$.

**Support graph.** Let $G(\rho)$ be the graph on the levels $1,\dots,d$ with an edge $ij$, $i\ne j$, whenever $\rho_{ij}\ne0$ or $\rho_{ji}\ne0$. Let $\kappa$ be the number of its connected components and $r=d-\kappa$. Choose a root in each component. If all entries of $\rho$ are nonzero, then $r=d-1$. If $\rho$ is diagonal, then $r=0$.

**Sharp copies.** Copy $l$ is *sharp* if $\lvert C_l(i,j)\rvert=1$ on every edge of $G(\rho)$. Its *phase vector* is $x_l=(C_l(i,s_i))_i$, where $i$ runs over the $r$ levels that are not roots and $s_i$ is the root of the component of $i$. By Lemma 1 below $x_l\in U(1)^r$, and it determines the action of the copy on $\rho$. Every vector in $U(1)^r$ is the phase vector of some copy. For a qubit with $\rho_{12}\ne0$ and root $2$ the phase vector is the number $c_l=C_l(1,2)$.

**Zero-sum free families.** Groups are written multiplicatively. A family $x_1,\dots,x_M$ in an abelian group, repetitions allowed, is *zero-sum free* if $\prod_{l\in T}x_l\ne1$ for every nonempty $T\subseteq[M]$. The *Davenport constant* $D(A)$ of a finite abelian group $A$ is the least $\ell$ such that no family of length $\ell$ in $A$ is zero-sum free. Let $C_n$ be the cyclic group of order $n$ and $\mu_n\subset U(1)$ the group of $n$-th roots of unity.

**Theorem 1.** If $\rho_{ij}\ne0$, then $(R_S\rho)_{ij}=\rho_{ij}$ if and only if $\lvert C_l(i,j)\rvert=1$ for every $l\in[M]$ and $\prod_{l\notin S}C_l(i,j)=1$. The set $S$ restores $\rho$ if and only if every copy is sharp and $\prod_{l\notin S}x_l=1$ in $U(1)^r$.

**Theorem 2.**

(a) If all copies are sharp, then $S=[M]$ restores $\rho$, and the family is locked if and only if $(x_l)$ is zero-sum free.

(b) If some copy is not sharp, no set $S$ restores $\rho$, not even $S=[M]$.

(c) If all copies are sharp, the restoring sets are exactly the complements of the sets $T$ with $\prod_{l\in T}x_l=1$. The family of restoring sets is closed under complements if and only if $\prod_{l\in[M]}x_l=1$.

**Theorem 3.** Let all copies be sharp with phase vectors in a finite subgroup $A$ of $U(1)^r$, and let $n$ be the exponent of $A$.

(a) The lengths of locked families with phase vectors in $A$ are exactly $0,1,\dots,D(A)-1$.

(b) For every family of $M$ copies, each value $\prod_{l\notin S}x_l$ that occurs at all occurs for at least $2^{M-D(A)+1}$ of the $2^M$ sets $S$. So at least that many sets restore $\rho$. For every $M\ge D(A)-1$ there is a family with exactly $2^{M-D(A)+1}$ restoring sets.

(c) $D(C_m)=m$. If all $q_i$ are powers of one prime, then $D(C_{q_1}\times\dots\times C_{q_k})=1+\sum(q_i-1)$. If $m\mid m'$, then $D(C_m\times C_{m'})=m+m'-1$. For all $n_1,\dots,n_k$, $D(C_{n_1}\times\dots\times C_{n_k})\ge1+\sum(n_i-1)$.

(d) $D(A)\le n+\lfloor n\ln(\lvert A\rvert/n)\rfloor$.

(e) The lower bound in (c) is not an equality in general, and the excess is unbounded on a system with 6 levels. For every $m\ge1$ the group $C_m\times C_{3m}^3\times C_{6m}$, a subgroup of $U(1)^5$, contains a zero-sum free family of length $17m-5=m+\sum(n_i-1)$. For every odd $q\ge3$ the group $C_2^{2q-2}\times C_{2q}$ contains one of length $4q-2=1+\sum(n_i-1)$.

**Corollary.** For $r=d-\kappa$ let $L(r,m)$ be the greatest length of a locked family whose phases are all $m$-th roots of unity. Then $L(0,m)=0$, $L(1,m)=m-1$ and $L(2,m)=2(m-1)$ for every $m\ge1$. If $m$ is a prime power, $L(r,m)=r(m-1)$ for every $r$. For all $r\ge1$ and $m\ge1$

$$
r(m-1)\le L(r,m)\le m-1+\lfloor(r-1)\,m\ln m\rfloor .
$$

For $r=2$, with $a$-th roots of unity at one level and $b$-th roots at the other, the greatest length is $\gcd(a,b)+\mathrm{lcm}(a,b)-2$.

**Theorem 4.** Let $r=1$ and let $c_1,\dots,c_M$ be the overlaps at the one independent coherence.

(a) A locked family of $m$-th roots of unity, $m\ge1$, has at most $m-1$ members. Those with $m-1$ members are exactly the families consisting of one primitive $m$-th root of unity repeated $m-1$ times. There are $\varphi(m)$ of them.

(b) If $\lvert c_l\rvert=1$ for all $l$ and $M\ge1$, then

$$
\min_{\emptyset\ne T\subseteq[M]}\Bigl\lvert1-\prod_{l\in T}c_l\Bigr\rvert\le2\sin\frac{\pi}{M+1},
$$

with equality if and only if all $c_l$ are equal to one primitive $(M+1)$-th root of unity.

(c) If $\lvert c_l\rvert\le1$ for all $l$, then every $S\subseteq[M]$ leaves a relative error $\lvert1-f_S\rvert\ge1-\prod_l\lvert c_l\rvert$.

The left side of (b) is the smallest relative error $\lvert(R_S\rho)_{ij}-\rho_{ij}\rvert/\lvert\rho_{ij}\rvert$ over all $S\ne[M]$.

**Proposition 5.** Let $r\ge1$, $M\ge1$, let all copies be sharp, and let $N=\lfloor M^{1/r}\rfloor$. Then some $S\ne[M]$ satisfies $\lvert(R_S\rho)_{ij}-\rho_{ij}\rvert\le\frac{4\pi}N\lvert\rho_{ij}\rvert$ for all $i,j$.

**Theorem 6.** Let all copies be sharp and let all entries of the phase vectors be $\pm1$. Read $\lbrace\pm1\rbrace^r$ as $\mathbb F_2^r$. The family is locked if and only if $x_1,\dots,x_M$ are linearly independent over $\mathbb F_2$. So at most $r=d-\kappa$ sign copies can be locked. The locked families of that length are the bases of $\mathbb F_2^r$, and up to order there are $\frac1{r!}\prod_{i=0}^{r-1}(2^r-2^i)$ of them.

**Theorem 7.** Let $X\subseteq U(1)^r$ be the set of allowed phase vectors.

(a) The lengths of locked families with phase vectors in $X$ are bounded if and only if $X$ is finite and all its elements have finite order. In that case they are at most $D(\langle X\rangle)-1$, where $\langle X\rangle$ is the group generated by $X$. Otherwise there is an infinite sequence in $X$ all of whose finite subfamilies are locked.

(b) Multiplicatively independent families are locked. Here independent means that $\prod x_l^{k_l}=1$ with integers $k_l$ forces all $k_l=0$.

(c) For $r\ge1$ and $M\ge1$ the families in $(U(1)^r)^M$ that are not locked form a closed set of measure zero.

(d) For a prime $p\equiv1\pmod4$ write $p=a^2+b^2$ with integers $a,b>0$ and put $u_p=(a+\mathrm ib)/(a-\mathrm ib)$. The numbers $u_p$, one for each such prime, have rational coordinates, modulus $1$ and are multiplicatively independent.

**What this says about the threshold.** For $r\ge1$ a condition such as $M\ge3$ is neither necessary nor sufficient for locking. One sharp copy with $x_1\ne1$ is locked. For every $M\ge2$ there are locked and unlocked families of $M$ sharp copies in which no $x_l$ is $1$. Repeat a phase vector of infinite order, for example one with a coordinate $u_5=(3+4\mathrm i)/5$, or take $x_1\ne1$, $x_2=x_1^{-1}$ and any other vectors different from $1$ for the rest. If the phases come from a finite set of roots of unity, let $A$ be the finite group that the phase vectors generate. Then no family of $D(A)$ or more copies is locked, and more copies do not make restoration rare: by Theorem 3(b) at least the fraction $2^{1-D(A)}$ of all $2^M$ choices of $S$ restores $\rho$, for every $M$. For pure phases the best possible lock becomes weaker as $M$ grows, by Theorem 4(b) and Proposition 5. Only copies with $\lvert C_l(i,j)\rvert<1$, which carry information about the level, give an obstruction that no reversal removes, by Theorem 4(c).

**What remains open here.** The exact value of $L(r,m)$ for $r\ge3$ when $m$ is not a prime power. Equality $L(r,m)=r(m-1)$ is a conjecture of van Emde Boas and Kruyswijk from 1969. No other statement of this note depends on it.

## 3. Restoring sets and locked families

**Lemma 1.** Let copy $l$ be sharp. There is a unique function $\chi_l:\lbrace1,\dots,d\rbrace\to U(1)$ with $\chi_l=1$ at every root and $C_l(i,j)=\chi_l(i)\overline{\chi_l(j)}$ for all $i,j$ in a common component of $G(\rho)$. Every function with values in $U(1)$ that is $1$ at the roots occurs.

*Proof.* Let $ij$ be an edge and $C=C_l(i,j)$, so $\lvert C\rvert=1$. Then

$$
\lVert e_l(i)-Ce_l(j)\rVert^2=1-2\,\mathrm{Re}(\overline C\,C)+\lvert C\rvert^2=0 ,
$$

so $e_l(i)=C e_l(j)$. Along a path from $i$ to the root $s$ of its component this gives $e_l(i)=\chi_l(i)e_l(s)$ with a scalar of modulus $1$. The scalar is unique, and it is $1$ for $i=s$. For $i,j$ in the component of $s$ we get $C_l(i,j)=\chi_l(i)\overline{\chi_l(j)}$. Setting $j=s$ shows that $\chi_l(i)=C_l(i,s)$ is forced. The function $\chi$ is realized by the vectors $e(i)=\chi(i)\in\mathbb C^1$. ∎

So the phase vector $x_l$ lists the values of $\chi_l$ outside the roots.

*Proof of Theorem 1.* By (1) the entry is restored if and only if $f_S=1$. All factors in (1) have modulus at most $1$, and the factor of copy $k$ has modulus $\lvert C_k\rvert$ or $\lvert C_k\rvert^2\le\lvert C_k\rvert$. So $f_S=1$ gives $1=\lvert f_S\rvert\le\lvert C_k\rvert$ for each $k$. Hence all moduli are $1$, the first product in (1) is $1$, and so is the second. The converse is clear.

For the matrix, diagonal entries are always restored and zero entries stay zero. The condition at $(j,i)$ is the complex conjugate of the condition at $(i,j)$. So $S$ restores $\rho$ if and only if every copy is sharp and $\prod_{l\notin S}C_l(i,j)=1$ on every edge. If all copies are sharp, put $F(i)=\prod_{l\notin S}\chi_l(i)$. The condition on an edge is $F(i)=F(j)$. It holds on all edges if and only if $F$ is constant on every component. Since $F=1$ at the roots, this means $F=1$ everywhere, that is, $\prod_{l\notin S}x_l=1$. ∎

The bound $\lvert C_l\rvert\le1$ is needed. The numbers $c=(2,\frac12)$ with $S=\emptyset$ and $c=(2,\frac14)$ with $S=\lbrace1\rbrace$ both give $f_S=1$.

*Proof of Theorem 2.* Part (b) and the first sentence of (c) are Theorem 1. For (a) let $S$ run through the sets different from $[M]$. Their complements $T$ are the nonempty subsets, and $S$ restores $\rho$ if and only if $\prod_Tx_l=1$. The set $S=[M]$ corresponds to $T=\emptyset$.

For the second sentence of (c) let $P=\prod_{l\in[M]}x_l$. If $P=1$, then $\prod_Tx_l=1$ if and only if the complement of $T$ has product $1$, so the family of restoring sets is closed under complements. Conversely $[M]$ restores $\rho$. If the family is closed under complements, then $\emptyset$ restores $\rho$, and this says $P=1$. ∎

For one copy with $c=\mathrm i$ the only set with product $1$ is $T=\emptyset$ and the only restoring set is $S=\lbrace1\rbrace$. So the restoring sets must be described as complements of the sets with product $1$. The two families coincide only if $P=1$, that is, if the records have not changed $\rho$ at all.

## 4. Finite phase alphabets

The Davenport constant exists and $D(A)\le\lvert A\rvert$. Indeed, among the $\lvert A\rvert+1$ partial products $P_0=1,P_1,\dots,P_{\lvert A\rvert}$ of a family of length $\lvert A\rvert$ two agree, $P_a=P_b$ with $a<b$, and then $x_{a+1}\cdots x_b=1$. The finite subgroups of $U(1)^r$ are, up to isomorphism, the finite abelian groups generated by at most $r$ elements: such a subgroup lies in $\mu_n^r$ for its exponent $n$, subgroups of $C_n^r$ are generated by at most $r$ elements, and $C_{n_1}\times\dots\times C_{n_r}\cong\mu_{n_1}\times\dots\times\mu_{n_r}$.

*Proof of Theorem 3(a).* By Theorem 2(a) locked means zero-sum free, and every vector in $A$ is a phase vector. Families of length $D(A)$ or more are not zero-sum free, since each contains a subfamily of length $D(A)$. There is a zero-sum free family of length $D(A)-1$, and its subfamilies are zero-sum free. ∎

*Proof of Theorem 3(b).* For $g\in A$ let $N_g$ be the number of sets $T\subseteq[M]$ with $\prod_Tx_l=g$. First let $g=1$. We show $N_1\ge2^{M-D(A)+1}$ by induction on $M$. For $M\le D(A)-1$ this follows from $T=\emptyset$. Let $M\ge D(A)$. There is a nonempty $T$ with $\prod_Tx_l=1$. Fix $t\in T$.

- The subsets that avoid $t$ are the subsets of a family of length $M-1$. At least $2^{M-D(A)}$ of them have product $1$.
- For the subsets that contain $t$, put $y_l=x_l^{-1}$ for $l\in T\setminus\lbrace t\rbrace$ and $y_l=x_l$ for $l\notin T$. By induction at least $2^{M-D(A)}$ sets $I\subseteq[M]\setminus\lbrace t\rbrace$ satisfy $\prod_Iy_l=1$. Let $J=T\mathbin\triangle I$ be the symmetric difference. It contains $t$, and $\prod_Jx_l=\prod_Tx_l\cdot\prod_{I\cap T}x_l^{-1}\cdot\prod_{I\setminus T}x_l=\prod_Iy_l=1$. The map $I\mapsto J$ is injective.

Together there are at least $2^{M-D(A)+1}$ sets. If $N_g\ge1$, choose $T$ with $\prod_Tx_l=g$ and put $y_l=x_l^{-1}$ on $T$ and $y_l=x_l$ outside $T$. As before $\prod_{T\triangle I}x_l=g\prod_Iy_l$ for all $I\subseteq[M]$, so $N_g(x)=N_1(y)\ge2^{M-D(A)+1}$.

For equality take a zero-sum free family of length $D(A)-1$ and add $M-D(A)+1$ copies with $x_l=1$. A set has product $1$ if and only if it consists of added copies only. ∎

*Proof of Theorem 3(c).* *Lower bound.* Let $e_i$ generate the $i$-th factor and take it $n_i-1$ times. A subfamily has product $\prod e_i^{k_i}$ with $0\le k_i\le n_i-1$. This is $1$ only if all $k_i=0$. So the family is zero-sum free, and its length is $\sum(n_i-1)$.

*Cyclic groups.* $m\le D(C_m)\le\lvert C_m\rvert=m$.

*Groups of prime power order.* Let $q_i=p^{a_i}$ and let $X_i$ generate the $i$-th factor of $A$. In the group ring $\mathbb F_p[A]$ put $y_i=X_i-1$. Then $y_i^{q_i}=X_i^{q_i}-1=0$. Let $J$ be the ideal generated by the $y_i$. For $g=\prod X_i^{b_i}=\prod(1+y_i)^{b_i}$ we have $1-g\in J$. Let $N=1+\sum(q_i-1)$. Every monomial of degree $N$ in the $y_i$ contains some $y_i^{q_i}$, so $J^N=0$. Hence for all $g_1,\dots,g_N\in A$

$$
0=\prod_{l=1}^N(1-g_l)=\sum_{T\subseteq[N]}(-1)^{\lvert T\rvert}\prod_{l\in T}g_l .
$$

The coefficient of the identity element is $1+\sum(-1)^{\lvert T\rvert}$, where the sum runs over the nonempty $T$ with $\prod_Tg_l=1$. It vanishes in $\mathbb F_p$, so such a $T$ exists. Therefore $D(A)\le N$.

*Two cyclic factors.* We need a lemma.

**Lemma 2.** Let $p$ be a prime. Every family of length $3p-2$ in $C_p\times C_p$ has a nonempty subfamily of length at most $p$ with product $1$.

*Proof.* Let $z$ generate a third factor $C_p$ and replace $x_l$ by $(x_l,z)$. By the case just proved $D(C_p^3)=3p-2$, so there is a nonempty $T$ with $\prod_Tx_l=1$ and $z^{\lvert T\rvert}=1$. So $p$ divides $\lvert T\rvert\le3p-2$, and $\lvert T\rvert$ is $p$ or $2p$. In the second case drop one element of $T$. The remaining $2p-1=D(C_p^2)$ elements contain a nonempty $T'$ with product $1$. Then $T'$ and $T\setminus T'$ are nonempty, both have product $1$, and one of them has at most $p$ elements. ∎

We show $D(C_m\times C_{m'})\le m+m'-1$ for $m\mid m'$ by induction on $m$. For $m=1$ the group is cyclic. Let $m>1$ and let $p$ be a prime factor of $m$. Put $A=C_m\times C_{m'}$ and $K=\lbrace a^p:a\in A\rbrace\cong C_{m/p}\times C_{m'/p}$, so $A/K\cong C_p\times C_p$. Let $N=m/p+m'/p-1$. By induction $D(K)\le N$. Take a family of length $m+m'-1$ in $A$. Choose disjoint nonempty blocks of indices whose products lie in $K$ as follows.

- Blocks $1,\dots,N-1$, each of length at most $p$. Before each of these choices at most $(N-2)p=m+m'-3p$ indices are used. At least $3p-1$ remain, and Lemma 2, applied to their images in $A/K$, gives the block.
- Block $N$. At most $(N-1)p=m+m'-2p$ indices are used. At least $2p-1=D(C_p^2)$ remain, and they contain a nonempty block with product in $K$.

The $N\ge D(K)$ block products form a family in $K$, so some nonempty set of blocks has product $1$. The union of these blocks is a nonempty subfamily with product $1$. ∎

*Proof of Theorem 3(d).* Let $s(R,n)$ be the number of steps $R\mapsto R-\lceil R/n\rceil$ that lead from $R$ to $0$. We show first that $D(A)\le s(\lvert A\rvert,n)$.

Let $\widehat A$ be the group of characters of $A$. It has $\lvert A\rvert$ elements, and an element of the group ring $\mathbb C[A]$ on which all characters vanish is $0$. Suppose that $x_1,\dots,x_k$ is zero-sum free with $k=s(\lvert A\rvert,n)$. Put $X_0=\widehat A$. Given $X_{j-1}$, the numbers $\chi(x_j)$ with $\chi\in X_{j-1}$ are $n$-th roots of unity. So some $n$-th root of unity $\zeta_j$ equals $\chi(x_j)$ for at least $\lceil\lvert X_{j-1}\rvert/n\rceil$ of them. Let $X_j$ consist of the others. The map $R\mapsto R-\lceil R/n\rceil=\lfloor R(1-\frac1n)\rfloor$ does not decrease when $R$ increases. Hence $\lvert X_j\rvert$ is at most its $j$-th iterate at $\lvert A\rvert$, and $X_k=\emptyset$. Consider

$$
P=\prod_{j=1}^k(\zeta_j-x_j)\in\mathbb C[A].
$$

Every character $\chi$ is removed at some step $j$, where $\chi(x_j)=\zeta_j$. So $\chi(P)=0$ for all $\chi$, and $P=0$. The coefficient of the identity in $P$ is a sum over the sets $T$ with $\prod_Tx_j=1$. Only $T=\emptyset$ contributes, and the coefficient is $\prod\zeta_j\ne0$. This is a contradiction.

It remains to show $s(\lvert A\rvert,n)\le n+t$ with $t=\lfloor n\ln(\lvert A\rvert/n)\rfloor$. Note that $\lvert A\rvert\ge n$, because $A$ has an element of order $n$. For $n=1$ both sides are $1$. Let $n\ge2$ and let $R_t$ be the iterate after $t$ steps. From $t>n\ln(\lvert A\rvert/n)-1$ we get

$$
R_t\le\lvert A\rvert\Bigl(1-\frac1n\Bigr)^t\le\lvert A\rvert e^{-t/n}<n e^{1/n}<n+2 .
$$

The last step holds because $e^x<1+2x$ for $0<x\le\frac12$. Indeed, $e^x$ is convex and $e^{1/2}<2$. So $R_t\le n+1$. If $R_t\le n$, each further step lowers a positive value by at least $1$, and at most $n$ steps are needed. If $R_t=n+1$, the next step subtracts $2$ and leaves $n-1$. Again at most $n$ steps are needed. ∎

*Proof of Theorem 3(e), first family.* We write the group additively. Let $f_1,\dots,f_5$ generate the factors of $C_m\times C_{3m}\times C_{3m}\times C_{3m}\times C_{6m}$, in this order. Put

$$
g_1=f_1+f_2+2f_3+f_4+5f_5,\quad g_2=f_2+f_5,\quad g_3=f_3+f_5,\quad g_4=f_4,\quad g_5=f_5,
$$

$$
g_6=g_2+g_3+g_4+g_5,\qquad g_7=g_4+g_5 .
$$

Take $g_1,\dots,g_7$ with multiplicities $3m-1$, $3m-1$, $3m-1$, $2m-1$, $2m-1$, $2m$, $2m$. The length is $17m-5$, while $\sum(n_i-1)=(m-1)+3(3m-1)+(6m-1)=16m-5$. Let $c_i$ be integers between $0$ and these multiplicities with $\sum c_ig_i=0$. We show that all $c_i=0$.

By the definition of $g_6$ and $g_7$,

$$
\sum_{i=1}^7c_ig_i=c_1g_1+(c_2+c_6)g_2+(c_3+c_6)g_3+(c_4+c_6+c_7)g_4+(c_5+c_6+c_7)g_5. \tag{2}
$$

All orders are multiples of $m$. Modulo $m$ the five coordinates give in turn $c_1\equiv0$, $c_2+c_6\equiv0$, $c_3+c_6\equiv0$, $c_4+c_6+c_7\equiv0$ and $c_5+c_6+c_7\equiv0$. Put

$$
a_i=\lfloor c_i/m\rfloor\ (i\le5),\qquad a_6=\lceil c_6/m\rceil,\qquad a_7=\lceil(c_6+c_7)/m\rceil-a_6 .
$$

If $x+y$ is an integer, then $\lfloor x\rfloor+\lceil y\rceil=x+y$. Hence $c_1=ma_1$, $c_i+c_6=m(a_i+a_6)$ for $i=2,3$ and $c_i+c_6+c_7=m(a_i+a_6+a_7)$ for $i=4,5$. With (2) this gives $\sum c_ig_i=m\sum a_ig_i$. The multiplicities give $a_1,a_2,a_3,a_6,a_7\in\lbrace0,1,2\rbrace$ and $a_4,a_5\in\lbrace0,1\rbrace$.

In $m\sum a_ig_i=0$ the coordinates of $f_2,f_3,f_4$ can be divided by $m$ and read modulo $3$, and the coordinate of $f_5$ modulo $6$:

$$
a_1+a_2+a_6\equiv0,\qquad 2a_1+a_3+a_6\equiv0,\qquad a_1+a_4+a_6+a_7\equiv0\pmod3, \tag{3}
$$

$$
5a_1+a_2+a_3+a_5+3a_6+a_7\equiv0\pmod6 . \tag{4}
$$

Subtract the first two congruences in (3) from (4) modulo $3$. The result is $2a_1+a_5+a_6+a_7\equiv0\pmod3$. With the third congruence in (3) it gives $a_4-a_5\equiv a_1\pmod3$. Modulo $2$, (4) says that $Q=a_1+a_2+a_3+a_5+a_6+a_7$ is even.

- Let $a_1=1$. Then $a_4=1$ and $a_5=0$. The first congruence gives $a_2+a_6=2$. The other two give $a_3\equiv a_7\equiv1-a_6$, so $a_3=a_7$. Then $Q=3+2a_7$ is odd, a contradiction.
- Let $a_1=2$. Then $a_4=0$ and $a_5=1$. The second congruence gives $a_3+a_6=2$. The other two give $a_2\equiv a_7\equiv1-a_6$, so $a_2=a_7$. Then $Q=5+2a_7$ is odd, a contradiction.
- Let $a_1=0$. Then $a_4=a_5$ and $a_2\equiv a_3\equiv-a_6$, so $a_2=a_3$. The number $a_4+a_6+a_7$ is $0$ or $3$, and $Q=2a_2+(a_4+a_6+a_7)$ is even. So $a_4=a_6=a_7=0$, and then $a_5=a_2=a_3=0$.

So all $a_i$ vanish. Then $c_1=0$, $c_2+c_6=c_3+c_6=0$ and $c_4+c_6+c_7=c_5+c_6+c_7=0$, and all $c_i$ are $0$ because they are not negative.

*Second family.* Let $q\ge3$ be odd and $k=2q-2$. Let $b_1,\dots,b_k$ be the standard basis of $\mathbb F_2^k$ and $b_{k+1}=b_1+\dots+b_k$. The only nontrivial linear relation among $b_1,\dots,b_{k+1}$ is that their sum is $0$. Take the $2(k+1)=4q-2$ elements $(b_i,1)$ and $(b_i,1+q)$ of $\mathbb F_2^k\times\mathbb Z/2q$. Here $\sum(n_i-1)=(2q-2)+(2q-1)=4q-3$. Let $T$ be a subfamily with sum $0$, and let $t_i\in\lbrace0,1,2\rbrace$ be the number of its elements with first component $b_i$. Since $\sum t_ib_i=0$, the $t_i$ are all odd or all even. All second components are $1$ modulo $q$, so $q$ divides $\lvert T\rvert=\sum t_i$.

- If all $t_i$ are odd, then $\lvert T\rvert=k+1=2q-1\equiv-1\pmod q$, which is impossible for $q\ge3$.
- If all $t_i$ are even, let $h$ be the number of $i$ with $t_i=2$. Then $q$ divides $2h$, hence $h$, and $0\le h\le2q-1$ leaves $h\in\lbrace0,q\rbrace$. For $h=q$ the second components add up to $q(2+q)$, which is odd and so not $0$ modulo $2q$. So $h=0$ and $T=\emptyset$. ∎

For $m=1$ the first family has 12 members in $C_3^3\times C_6$. These are 12 locked copies on a 5-level system, three levels with cube roots of unity and one with sixth roots, while the count level by level is $2+2+2+5=11$. For $q=3$ the second family has 10 members in $C_2^4\times C_6$, against a count of $9$.

*Proof of the Corollary.* For $r=0$ every copy has the trivial phase vector, and only the empty family is locked. Let $r\ge1$. By Theorem 3(a), $L(r,m)=D(\mu_m^r)-1$. The group $\mu_m^r\cong C_m^r$ has order $m^r$ and exponent $m$, so the values and bounds follow from (c) and (d). Finally $\mu_a\times\mu_b\cong C_g\times C_h$ with $g=\gcd(a,b)$, $h=\mathrm{lcm}(a,b)$ and $g\mid h$. ∎

## 5. Cyclic phases and the size of the remaining error

*Proof of Theorem 4(a).* $M\le D(C_m)-1=m-1$. Let $M=m-1$. The partial products $P_1,\dots,P_{m-1}$ are different from $1$ and from each other, since $P_a=P_b$ with $a<b$ gives $c_{a+1}\cdots c_b=1$. So they are all $m-1$ elements of $\mu_m\setminus\lbrace1\rbrace$. Let $m\ge3$. Take any two members of the family and order the family so that they come first. Exchanging them changes only $P_1$. The new partial products are again all elements of $\mu_m\setminus\lbrace1\rbrace$, so $P_1$ has not changed, and the two members are equal. So all members equal one $\zeta$, and $\zeta^k\ne1$ for $1\le k\le m-1$. This means that $\zeta$ is primitive. For $m=2$ the only locked family of length $1$ is $(-1)$, and for $m=1$ the only family is empty. Both agree with the statement. Conversely, if $\zeta$ is primitive, the products of nonempty subfamilies are $\zeta^k$ with $1\le k\le m-1$. ∎

*Proof of Theorem 4(b).* The $M+1\ge2$ partial products $P_0=1,P_1,\dots,P_M$ cut the circle into $M+1$ arcs, possibly of length $0$, with total length $2\pi$. So two of the points, $P_a$ and $P_b$ with $a<b$, are at angular distance at most $2\pi/(M+1)\le\pi$. For $T=\lbrace a+1,\dots,b\rbrace$

$$
\Bigl\lvert1-\prod_{l\in T}c_l\Bigr\rvert=\lvert P_a-P_b\rvert\le2\sin\frac\pi{M+1}.
$$

Suppose that the minimum equals $2\sin(\pi/(M+1))$. Then for every order of the family any two of the points $P_0,\dots,P_M$ have at least this distance. So all $M+1$ arcs have length at least $2\pi/(M+1)$, hence exactly this length, and the points are the elements of $\mu_{M+1}$ because $P_0=1$. In particular the first member lies in $\mu_{M+1}$. Any member can be put first, so all members lie in $\mu_{M+1}$. The family is zero-sum free, because the minimum is positive, and it has $M$ members. By (a) with $m=M+1$ it is one primitive root repeated. Conversely, for a primitive $(M+1)$-th root of unity $\zeta$ the products are $\zeta^k$, $1\le k\le M$. These are all elements of $\mu_{M+1}\setminus\lbrace1\rbrace$, and the nearest ones have distance $2\sin(\pi/(M+1))$ from $1$. ∎

*Proof of Theorem 4(c).* $\lvert f_S\rvert=\prod_{l\in S}\lvert c_l\rvert^2\prod_{l\notin S}\lvert c_l\rvert\le\prod_l\lvert c_l\rvert$, and $\lvert1-f_S\rvert\ge1-\lvert f_S\rvert$. ∎

*Proof of Proposition 5.* Write the partial products as $P_a=(e^{2\pi\mathrm i\theta_a(1)},\dots,e^{2\pi\mathrm i\theta_a(r)})$ with $\theta_a\in[0,1)^r$. Cut $[0,1)^r$ into $N^r$ half-open cubes of side $1/N$. There are $M+1>N^r$ points $\theta_0,\dots,\theta_M$, so two of them, with indices $a<b$, lie in one cube. Let $T=\lbrace a+1,\dots,b\rbrace$ and $S=[M]\setminus T$. Then $\prod_{l\in T}\chi_l(i)=e^{2\pi\mathrm i\Delta(i)}$ with $\lvert\Delta(i)\rvert<1/N$, and $\Delta=0$ at the roots. On an edge $ij$ the relative error is

$$
\lvert e^{2\pi\mathrm i(\Delta(i)-\Delta(j))}-1\rvert\le2\pi\lvert\Delta(i)-\Delta(j)\rvert\le\frac{4\pi}N .
$$

All other entries off the diagonal are $0$, and the diagonal is always restored. ∎

## 6. Sign records

*Proof of Theorem 6.* In a linear relation over $\mathbb F_2$ the coefficients are $0$ or $1$. So a nontrivial relation is the same as a nonempty $T$ with $\sum_{l\in T}x_l=0$, and Theorem 2(a) applies. There are $\prod_{i=0}^{r-1}(2^r-2^i)$ ordered bases of $\mathbb F_2^r$, and the members of a basis are different. ∎

If all entries of $\rho$ are nonzero, the bound is $d-1$. It is smaller if $G(\rho)$ is not connected. Let $d=3$ and let $\rho_{12}$ and $\rho_{21}$ be the only nonzero entries off the diagonal. The record with signs $(1,1,-1)$ has a nontrivial sign at level $3$, but it does not change $\rho$ and so locks nothing. Here $\kappa=2$, and only one sign copy can be locked.

Linear independence is special to signs. For a primitive cube root of unity $\zeta$ the family $(\zeta,\zeta)$ is locked, although the two vectors are linearly dependent over $\mathbb F_3$.

## 7. Phase alphabets with arbitrarily long locks

*Proof of Theorem 7(a).* If $X$ is finite and all its elements have finite order, then $\langle X\rangle$ is a finitely generated abelian group generated by elements of finite order. So it is finite, and Theorem 3(a) gives the bound. If some $x\in X$ has infinite order, take the constant sequence $x,x,\dots$. Its nonempty finite products are $x^k\ne1$. If $X$ is infinite, choose $x_1,x_2,\dots$ in $X$ one after another such that $x_{k+1}$ is not in the finite set of all $(\prod_{l\in T}x_l)^{-1}$ with $T\subseteq[k]$. Suppose that a nonempty finite $T$ had product $1$, and let $k+1$ be its largest index. Then $x_{k+1}$ would be the inverse of the product over $T\setminus\lbrace k+1\rbrace$, which was excluded. ∎

*Proof of (b).* A nonempty $T$ with product $1$ is a relation with exponents $0$ and $1$, not all $0$. ∎

*Proof of (c).* The set is the union of the sets $\lbrace(x_l):\prod_Tx_l=1\rbrace$ over the finitely many nonempty $T$. Each of them is closed. For a fixed $t\in T$ the equation determines $x_t$ from the other coordinates. So by Fubini's theorem the set has measure zero. ∎

*Proof of (d).* We have $u_p=(a^2-b^2+2ab\mathrm i)/p$, so the coordinates are rational, and $\lvert u_p\rvert=1$. In $\mathbb Z[\mathrm i]$ put $\pi_p=a+\mathrm ib$. Its norm is the prime $p$, so it is a prime element. It is not associated with $\overline{\pi_p}$: the associates of $a+\mathrm ib$ are $\pm(a+\mathrm ib)$ and $\pm(-b+\mathrm ia)$, and $a-\mathrm ib$ is one of them only if $a=0$, $b=0$ or $a=\pm b$, which is excluded because $p$ is an odd prime. Primes over different $p$ have different norms. Suppose $\prod u_p^{k_p}=1$ for finitely many $p$. Then $\prod\pi_p^{k_p}=\prod\overline{\pi_p}^{ k_p}$. Move the negative powers to the other side. This gives two factorizations of one Gaussian integer into primes that are pairwise not associated, and unique factorization forces all $k_p=0$. ∎

There are infinitely many primes $p\equiv1\pmod4$, so (d) gives locked families of every length with different rational phases.

## 8. Literature and what is new

- The Davenport constant for groups of prime power order and for two cyclic factors is due to J. E. Olson, *A combinatorial problem on finite Abelian groups, I*, Journal of Number Theory 1 (1969), 8–10, [doi:10.1016/0022-314X(69)90021-3](https://doi.org/10.1016/0022-314X(69)90021-3), and *II*, same volume, 195–199, [doi:10.1016/0022-314X(69)90037-7](https://doi.org/10.1016/0022-314X(69)90037-7). The proofs of Theorem 3(c) are the standard ones.
- The upper bound $D(A)\le n(1+\ln(\lvert A\rvert/n))$ of Theorem 3(d) is due to P. van Emde Boas and D. Kruyswijk, *A combinatorial problem on finite Abelian groups III*, Report ZW-1969-008, Mathematisch Centrum, Amsterdam, 1969, and, by another method, to R. Meshulam, *An uncertainty inequality and zero subsums*, Discrete Mathematics 84 (1990), 197–200, [doi:10.1016/0012-365X(90)90375-R](https://doi.org/10.1016/0012-365X(90)90375-R). The conjecture $D(C_m^r)=r(m-1)+1$ is from the same report of 1969.
- The lower bound for the number of subfamilies with any given product, Theorem 3(b), is in G. J. Chang, S.-H. Chen, Y. Qu, G. Wang and H. Zhang, *On the number of subsequences with a given sum in a finite abelian group*, Electronic Journal of Combinatorics 18 (2011), [doi:10.37236/620](https://doi.org/10.37236/620), [arXiv:1101.4492](https://arxiv.org/abs/1101.4492).
- Theorem 3(e). The group $C_2^4\times C_6$, the case $q=3$ of the second family, is the classical example with $D(A)>1+\sum(n_i-1)$. It is due to P. C. Baayen and is in P. van Emde Boas, *A combinatorial problem on finite Abelian groups II*, Report ZW-1969-007, Mathematisch Centrum, Amsterdam, 1969. That the excess of the groups $C_2^{k}\times C_{2q}$ grows with $k$ for fixed odd $q\ge3$ is shown in M. Mazur, *A note on the growth of Davenport's constant*, Manuscripta Mathematica 74 (1992), 229–235, [doi:10.1007/BF02567669](https://doi.org/10.1007/BF02567669). Examples with four cyclic factors, $C_3^3\times C_6$ among them, are in A. Geroldinger and R. Schneider, *On Davenport's constant*, Journal of Combinatorial Theory, Series A 61 (1992), 147–152, [doi:10.1016/0097-3165(92)90061-X](https://doi.org/10.1016/0097-3165(92)90061-X). The first family and its unbounded excess are Theorem 3.6 of G. Wang, *Disproving conjectures on the Davenport and Narkiewicz constants*, preprint, [arXiv:2609.29878v5](https://arxiv.org/abs/2609.29878v5), 2 November 2026. The proof given here for the first family follows that paper. The paper also states the bound $D(A)\le\frac{16}5kn$ for a group of exponent $n$ generated by $k$ elements. This note does not use that bound and has not checked it. What is said here about the reports of 1969 and about the papers of Mazur and of Geroldinger and Schneider follows the account in Wang's paper.
- Theorem 4(a) is classical. For $m\ge3$ it is the case $k=1$ of the theorem of J. D. Bovey, P. Erdős and I. Niven, *Conditions for a zero sum modulo $n$*, Canadian Mathematical Bulletin 18 (1975), 27–29, [doi:10.4153/CMB-1975-004-4](https://doi.org/10.4153/CMB-1975-004-4). S. Savchev and F. Chen, *Long zero-free sequences in finite cyclic groups*, Discrete Mathematics 307 (2007), 2671–2679, [doi:10.1016/j.disc.2007.01.012](https://doi.org/10.1016/j.disc.2007.01.012), [arXiv:math/0602568](https://arxiv.org/abs/math/0602568), describe all zero-sum free families in $\mu_m$ with more than $m/2$ members. They are $\zeta^{k_1},\dots,\zeta^{k_M}$ with $\zeta$ primitive, $k_l\ge1$ and $\sum k_l<m$. No proof in this note uses this.
- The inequality of Theorem 4(b) is Problem B2 of the [William Lowell Putnam Competition of 2006](https://kskedlaya.org/putnam-archive/2006.pdf), stated there for sums of real numbers and their distance to the nearest integer.
- A survey of the field is W. Gao and A. Geroldinger, *Zero-sum problems in finite abelian groups: a survey*, Expositiones Mathematicae 24 (2006), 337–369, [doi:10.1016/j.exmath.2006.07.002](https://doi.org/10.1016/j.exmath.2006.07.002).

The group theory is therefore known. Specific to the question of the book are the translation of partial reversals into zero-sum problems (Theorems 1 and 2), its form for any number of levels and any support of $\rho$ with the parameter $r=d-\kappa$, the treatment of copies that are not sharp, and the consequences for the threshold $M\ge3$. The equality case of Theorem 4(b), Proposition 5 and Theorem 7 are short arguments added here. A short search found no source that states them or the translation. No claim of priority is made. Apart from the special cases linked in section 1, the statements are written proofs and have not been checked by a proof assistant.

## 9. Finite checks

The program [record-copy-zero-sum-locks.py](record-copy-zero-sum-locks.py) uses only the Python standard library and reads no files. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch38-structure-theorems/record-copy-zero-sum-locks.py
```

It prints one line per check and ends with `39 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 9 seconds of processor time.

| Statement | Range checked |
| --- | --- |
| Lemma 1, Theorems 1 and 2 | 720 random matrices and families of records with $d\le4$, $M\le4$ and phases of order at most 6. The channel, its reversal and the partial trace are computed exactly with sums of roots of unity, for all 4464 pairs (family, $S$). In 73 families some copy is not sharp. |
| Theorem 2(c) | all 1270 ordered qubit families of $m$-th roots with $2\le m\le5$ and $M\le4$, of which 296 have total phase $1$ |
| Theorem 3(b) | all 15631 multisets of bounded length in 9 groups of order at most 9 |
| Theorem 3(c), (d) | $D(A)$ by exhaustive search for 22 groups, the largest being $C_6^2$; the formula of the corollary for 18 pairs $a\le b\le6$ with $ab\le24$ |
| Lemma 2 | all families for $p=2$ and $p=3$ |
| Theorem 3(d), last step | $\lvert A\rvert=nk$ with $n\le60$ and $k\le200$ |
| Theorem 3(e) | the first family for $m=1,2,3,4$, with 12, 29, 46 and 63 members; the second for $q=3,5,7$. The construction of the second fails for $q=2,4,6$. |
| Theorem 4(a) | all locked families of length $m-1$ for $m\le14$; the theorem of Savchev and Chen for $m\le12$ |
| Theorem 4(b) | all 11175 families of $m$-th roots with $m\le12$ and $M\le5$ ($M\le4$ for $m\ge11$); the 30 equality cases are the predicted ones. A random sample of 600 families of 1000003-rd roots with $M\le10$ |
| Theorem 4(c), Proposition 5 | random samples of 200 families each |
| Theorem 6 | all multisets of at most $d$ sign vectors for $d\le5$; there are 1, 3, 28 and 840 extremal families for $d=2,3,4,5$ |
| Theorem 7 | exact Gaussian rationals: 1024 different subset products of ten phases $u_p$, powers of $u_5$ up to 300, relations with exponents at most 3 in absolute value among four phases; 60 random alphabets |

The computations are exact except for the logarithms in the two checks of Theorem 3(d). They test finite ranges only. The theorems for all $d$, $M$, $m$ and all groups rest on the proofs above, and the values of $L(r,m)$ left open in section 2 are not settled by the program.
