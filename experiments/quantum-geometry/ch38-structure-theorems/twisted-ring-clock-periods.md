# How long a finite reading can keep time on a twisted ring

Put $M$ letters on a ring and turn the ring by one place at a time. A letter that passes the seam is replaced by its partner under a fixed involution $\kappa$ of the alphabet. An observer who reads $j$ neighbouring letters can use the reading as a clock as long as no reading comes back too early. This note determines all periods such a clock can have, for every alphabet, every involution, every $j$ and every ring length. If $\kappa$ fixes $f\ge1$ of the $q$ letters, the longest clock that is moved by $\kappa$ has exactly $q^j-f^j$ ticks, and it occurs first on the ring of length $(q^j-f^j)/2$. If $\kappa$ fixes no letter, a parity obstruction usually costs two ticks. The number of longest clocks is given in closed form, and the maximum is also determined for a permutation $\kappa$ of any order $n$ that has a cycle of length $n$.

## 1. The question

[Section 38.56](https://github.com/the-omega-institute/trureturing-books/blob/a30b17083510b838393d29c577143d399642d50c/books/quantum-geometry/en/ch38-s56-layerless-timeless-coinductive-ontology-and-finite-window-projections.md) of *Geometric Intuition for Quantum Computing* describes a ring of $M$ shells. Each shell holds one of 64 addresses. One step sends $(s_0,\dots,s_{M-1})$ to $(s_1,\dots,s_{M-1},\kappa_6(s_0))$, where $\kappa_6$ is an involution of the 64 addresses with the 8 fixed addresses 21, 22, 25, 26, 37, 38, 41, 42 (equation (38.56.3) for $M=4$). The state $(0,1,2,43)$ has an orbit of 8 states. Its first shell runs through 0, 1, 2, 43, 63, 61, 62, 40. These eight values are different, so an observer who sees only $s_0$ can use it as a clock and read the neighbour $s_1$ against it (equation (38.56.4)). The section calls this relational time. Its model definition asks for an orbit on which $s_0$ is injective, "or assigns a unique $s_1$ whenever $s_0$ repeats".

Three questions follow. How long can such a clock run if the ring is made longer? Which periods occur on a given ring? What does an observer gain who reads two shells instead of one? For the ring of the book the answers are 56 ticks for one shell and 4032 ticks for two shells, however long the ring is. The quoted clause describes no further orbit (Lemma 1). Section 10 lists the numbers.

## 2. Definitions and results

**The ring.** $A$ is a finite set of $q$ letters and $\kappa$ a permutation of $A$ of order $n$. It acts on words and sequences letter by letter. For $M\ge1$ let

$$
S_M(s_0,\dots,s_{M-1})=(s_1,\dots,s_{M-1},\kappa(s_0))\qquad\text{on }A^M.
$$

A state is the same thing as a two-sided sequence $s=(s_i)_{i\in\mathbb Z}$ with $s_{i+M}=\kappa(s_i)$ for all $i$. In this description $S_M$ is the shift $\sigma$, $(\sigma s)_i=s_{i+1}$, and the defining condition reads $\sigma^Ms=\kappa s$. The period of the orbit of a state is therefore the least period $p$ of its sequence.

**Clocks.** Let $j\ge1$. The $j$-*reading* at phase $i$ is the word $w_i=(s_i,\dots,s_{i+j-1})$. For $j>M$ it is read along the two-sided sequence. An orbit of period $p$ is $j$-*timed* if $w_0,\dots,w_{p-1}$ are pairwise different.

**Involutions.** In Theorems A and B and in Proposition D, $\kappa$ is an involution, $\kappa\ne1$, with fixed set $F$ and $\lvert F\rvert=f$. Then $0\le f < q$ and $r=(q-f)/2\ge1$ is the number of pairs $\lbrace a,\kappa a\rbrace$ with $a\ne\kappa a$. An orbit is *fixed* if $\kappa s=s$, that is, if all its letters lie in $F$. Otherwise it is *moving*. Put

$$
R_j=\begin{cases}(q^j-f^j)/2 & \text{if } f\ge1,\text{ or } j=1,\text{ or } (f=0, j=2, r\text{ odd}),\\ q^j/2-1 & \text{if } f=0\text{ and }(j\ge3\text{ or }(j=2, r\text{ even})).\end{cases}
$$

**Theorem A (all periods).** Let $\kappa$ be an involution as above and $j,M\ge1$.

1. An orbit of $S_M$ is fixed if and only if its period divides $M$. The period of a moving orbit is $2m$ with $m\mid M$ and $M/m$ odd, and $\kappa s=\sigma^ms$.
2. The periods of the moving $j$-timed orbits of $S_M$ are exactly the numbers $2m$ with $m\mid M$, $M/m$ odd and $1\le m\le R_j$. No reading of such an orbit is fixed by $\kappa$.
3. The periods of the fixed $j$-timed orbits of $S_M$ are exactly the divisors $m$ of $M$ with $m\le f^j$.

Consequences for moving $j$-timed orbits:

- If $f\ge1$, the period is at most $q^j-f^j$. This value occurs on the ring of length $M$ if and only if $M$ is an odd multiple of $(q^j-f^j)/2$.
- If $f=0$, the maximum over all $M$ is $q$ for $j=1$, $q^2$ for $j=2$ and $q\equiv2\pmod 4$, and $q^j-2$ in all other cases.
- Let $2^v$ be the largest power of 2 that divides $M$. The ring of length $M$ carries a moving $j$-timed orbit if and only if $2^v\le R_j$, because $2^v$ is the least $m$ allowed in part 2.

**Theorem B (number of longest clocks).** Let $\kappa$ be an involution as above, $f\ge1$ or $j=1$, and let $M$ be an odd multiple of $(q^j-f^j)/2$. The number of moving $j$-timed orbits of $S_M$ of the maximal period $q^j-f^j$ is

$$
\frac{(q!)^{(q^{j-1}-f^{j-1})/2} (2^r r!)^{f^{j-1}}}{q^{j-1}(q-f)}\qquad(\text{with }0^0=1).
$$

In other words, consider the bijections of the $q^j-f^j$ words not fixed by $\kappa$ that commute with $\kappa$ and send every word $w_1\cdots w_j$ to a word of the form $w_2\cdots w_jx$. These are the possible rules "reading $\mapsto$ next reading". If one of them is chosen at random with equal probabilities, it is a single clock with probability exactly $1/(q^{j-1}(q-f))$. If $f=0$, $j=2$ and $q\equiv2\pmod4$, the number of $2$-timed orbits of period $q^2$ is $2(q!)^{q/2}/q^2$ on every ring whose length is an odd multiple of $q^2/2$. In all other cases with $f=0$ and $j\ge2$, that is, for $j\ge3$ and for $j=2$ with $q\equiv0\pmod4$, there is no $j$-timed orbit of period $q^j$.

**Theorem C (permutations of any order).** Let $\kappa$ have order $n\ge2$ and at least one cycle of length $n$. Let $d$ be the greatest common divisor of all cycle lengths of $\kappa$, and let $P_j$ be the number of words in $A^j$ that are fixed by no power $\kappa^i$ with $0 < i < n$. Call an orbit *faithful* if $\kappa^is\ne s$ for $0 < i < n$. Over all ring lengths $M$, the longest period of a faithful $j$-timed orbit is

$$
L=\begin{cases}P_j&\text{if }j=1,\text{ or }d=1,\text{ or }(d=2\text{ and }P_j/n\equiv2\bmod4),\\P_j-n&\text{otherwise,}\end{cases}
$$

and it occurs exactly on the rings $M=tL/n$ with $t\ge1$ and $\gcd(t,n)=1$.

Every permutation of prime power order has a cycle of full length. With the Möbius function $\mu$, $P_j=\sum_{m\mid n}\mu(m)\lvert\mathrm{Fix}(\kappa^{n/m})\rvert^j$. In general the full cycle cannot be dispensed with. If $\kappa$ has the cycle lengths 1, 2, 3, 5 and $j=3$, then $P_3=180$, a letter is fixed by $\kappa$ and $d=1$, but the longest faithful $3$-timed orbit has period 90 (Section 10).

**Proposition D (all states of a one-letter clock).** Let $\kappa$ be an involution as above and $(x)_m=x(x-1)\cdots(x-m+1)$. The number of states in $A^M$ whose orbit is $1$-timed is

$$
\sum_{m\mid M, M/m\text{ odd}}2^m(r)_m+\sum_{m\mid M}(f)_m .
$$

The first sum counts the states on moving orbits, the second those on fixed orbits.

**Lemma 1 (a redundant clause).** Along an orbit the assignment $w_i\mapsto s_{i+j}$, reading $\mapsto$ next letter, is single-valued if and only if the orbit is $j$-timed.

*Proof.* If the readings are different, every assignment is single-valued. Conversely let the assignment be single-valued and $w_i=w_k$. Then $s_{i+j}=s_{k+j}$, so $w_{i+1}=w_{k+1}$. By induction $w_{i+t}=w_{k+t}$ for all $t\ge0$. So $s_{i+t}=s_{k+t}$ for $t\ge0$, and by periodicity for all $t$. Hence $i\equiv k\pmod p$. ∎

For $j=1$ this says: if $s_0$ determines $s_1$ along the orbit, then $s_0$ takes each value only once per period.

## 3. Periods and the upper bound

**Lemma 2.** Let $\kappa$ be an involution and $s$ a state of the ring of length $M$ with least period $p$. If $p\mid M$, then $\kappa s=s$, and conversely. If $p\nmid M$, then $p=2m$ with $m\mid M$, $M/m$ is odd, and $\kappa s=\sigma^ms$.

*Proof.* By definition $\kappa s=\sigma^Ms$, so $\kappa s=s$ if and only if $p\mid M$. Also $\sigma^{2M}s=\kappa^2s=s$, so $p\mid 2M$. Let $p\nmid M$. Every odd prime power dividing $p$ divides $M$, so $p$ must contain one factor 2 more than $M$. Hence $p=2m$ with $m\mid M$, and $M/m=2M/p$ is odd. Since $\sigma^{2m}s=s$, $\sigma^Ms=\sigma^{m\cdot(M/m)}s=\sigma^ms$. ∎

Conversely, let $s$ be a sequence of least period $2m$ with $\sigma^ms=\kappa s$, and let $M/m$ be odd. Then $\sigma^Ms=\kappa^{M/m}s=\kappa s$, so $s$ is a state of the ring of length $M$. This proves Theorem A(1), and it reduces Theorem A(2) to a question without $M$:

> $(\ast)$ For which $m$ is there a sequence $s$ with $\sigma^ms=\kappa s$, $\kappa s\ne s$ and least period $2m$ whose $2m$ readings of length $j$ are different?

*The upper bound.* Let the orbit be moving and $j$-timed. Since $\kappa w_i=w_{i+m}$ and $w_{i+m}\ne w_i$, no reading is fixed by $\kappa$. All $2m$ readings lie in $A^j\setminus F^j$, so $2m\le q^j-f^j$. The readings of a fixed orbit lie in $F^j$, so its period is at most $f^j$. ∎

It remains to construct clocks, and to explain why the bound is missed in some cases with $f=0$.

## 4. From a set of readings to a clock

This section is for a permutation $\kappa$ of any order $n\ge1$. $G$ is the cyclic group generated by $\kappa$. Let $E_j\subset A^j$ be the set of words with trivial stabiliser in $G$. For an involution $E_j=A^j\setminus F^j$, and for $n=1$ $E_j=A^j$. For $w\in A^j$ let $w^-=(w_1,\dots,w_{j-1})$ and $w^+=(w_2,\dots,w_j)$. These are words in $A^{j-1}$, the empty word if $j=1$. For $X\subset E_j$ and $u\in A^{j-1}$ put

$$
\mathrm{In}(u)=\lbrace w\in X:w^+=u\rbrace,\qquad \mathrm{Out}(u)=\lbrace w\in X:w^-=u\rbrace .
$$

- $X$ is *balanced* if $\lvert\mathrm{In}(u)\rvert=\lvert\mathrm{Out}(u)\rvert=:g(u)$ for every $u$. The words $u$ with $g(u)>0$ are the *vertices* of $X$.
- $X$ is *connected* if it is not empty and the equivalence relation on the vertices generated by $w^-\sim w^+$ ($w\in X$) and $u\sim\kappa u$ has a single class.
- Let $X$ be $G$-invariant. A *successor* on $X$ is a bijection $\pi:X\to X$ with $\pi(w)^-=w^+$ and $\pi\kappa=\kappa\pi$. It induces a permutation $\bar\pi$ of the set $X/G$ of $G$-orbits. As $G$ acts freely on $X$, $\lvert X\rvert=n\lvert X/G\rvert$.

So a successor is a rule that gives the next reading for each reading in $X$.

**Lemma 3.** (a) Let $\pi$ be a successor on $X$ that is a single cycle, and let $\kappa=\pi^M$ on $X$ for some $M\ge1$. Fix $w\in X$ and let $s_i$ be the first letter of $\pi^i(w)$. Then the $j$-reading of $s$ at $i$ is $\pi^i(w)$, $s$ has least period $\lvert X\rvert$, its readings at $\lvert X\rvert$ consecutive phases are different, and $\sigma^Ms=\kappa s$.
(b) Conversely let $\sigma^Ms=\kappa s$, let $s$ be $j$-timed with least period $p$, and let $\kappa^is\ne s$ for $0 < i < n$. Then the set $X$ of readings of $s$ is a $G$-invariant, balanced, connected subset of $E_j$ with $p$ elements, and $w_i\mapsto w_{i+1}$ is a successor on $X$ that is a single cycle.

*Proof.* (a) The condition $\pi(w')^-=w'^+$ says that letter $t$ of $w'$ is letter $t-1$ of $\pi(w')$ for $2\le t\le j$. So letter $t$ of $\pi^i(w)$ is the first letter of $\pi^{i+t-1}(w)$, which is $s_{i+t-1}$. Hence the reading at $i$ is $\pi^i(w)$. These words are different for $0\le i < \lvert X\rvert$. A period $p$ of $s$ gives $\pi^p(w)=w$, so $\lvert X\rvert$ divides $p$. The first letter of $\pi^{i+M}(w)=\kappa\pi^i(w)$ is $\kappa(s_i)$.

(b) We have $\kappa^aw_i=w_{i+aM}$. As the readings are different, this equals $w_i$ if and only if $p\mid aM$, that is, $\kappa^as=\sigma^{aM}s=s$, that is, $n\mid a$. So $X\subset E_j$, and $X$ is $G$-invariant. The map $w_i\mapsto w_{i+1}$ is a bijection that commutes with $\kappa$ and maps $\mathrm{In}(u)$ onto $\mathrm{Out}(u)$. This gives balance. Connectedness follows from $w_i^+=w_{i+1}^-$. ∎

**Lemma 4.** Let $X\subset E_j$ be $G$-invariant, balanced and connected, and $\mu=\lvert X\rvert/n$.

(a) There is a successor $\pi$ on $X$ for which $\bar\pi$ is a single cycle, of length $\mu$.
(b) For each such $\pi$ there is a number $k(\pi)\in\mathbb Z/n$, the *twist* of $\pi$, with $\pi^\mu=\kappa^{k(\pi)}$ on $X$.
(c) If $u$ is a vertex of $X$ and $\kappa^cu=u$, then there is another such $\pi'$ with $k(\pi')=k(\pi)+c$.
(d) If $t\ge1$ and $t k(\pi)\equiv1\pmod n$, then $\pi$ is a single cycle and $\kappa=\pi^{t\mu}$ on $X$.

*Proof.* (a) *A successor exists.* Let $u$ be a vertex and $H$ its stabiliser in $G$. $H$ acts on $\mathrm{In}(u)$ and on $\mathrm{Out}(u)$, and freely, because $G$ acts freely on $E_j$. Both sets have $g(u)$ elements, so they have the same number of $H$-orbits, and there is a bijection $\pi_u:\mathrm{In}(u)\to\mathrm{Out}(u)$ that commutes with $H$. Choose one $u$ in each $G$-orbit of vertices and put $\pi(hw)=h\pi_u(w)$ for $w\in\mathrm{In}(u)$, $h\in G$. If $hw=h'w'$ with $w,w'\in\mathrm{In}(u)$, then $h^{-1}h'\in H$, so $\pi$ is well defined. Every word of $X$ lies in exactly one set $\mathrm{In}(\cdot)$ and in exactly one set $\mathrm{Out}(\cdot)$. So $\pi$ is a bijection of $X$, and it is a successor.

*Merging cycles.* The cycles of $\bar\pi$ correspond to the orbits of the group generated by $\pi$ and $\kappa$ on $X$. Suppose that there are at least two. If for every vertex $u$ the set $\mathrm{In}(u)$ lay in one orbit $O(u)$, then $\mathrm{Out}(u)=\pi(\mathrm{In}(u))$ would lie in $O(u)$ as well. This would give $O(w^-)=O(w^+)$ for $w\in X$ and $O(\kappa u)=O(u)$, and by connectedness a single orbit. So there are a vertex $u$ and $e,e'\in\mathrm{In}(u)$ in different orbits. Put $\pi'(he)=h\pi(e')$ and $\pi'(he')=h\pi(e)$ for $h\in G$, and $\pi'=\pi$ elsewhere. This is well defined, because $G$ acts freely and $Ge\ne Ge'$. It is bijective, commutes with $\kappa$, and is a successor, because $he$ and $he'$ have the same suffix $hu$. The permutation $\bar\pi'$ is $\bar\pi$ composed with the transposition of $Ge$ and $Ge'$. These lie in different cycles of $\bar\pi$, so the two cycles become one. After finitely many steps $\bar\pi$ is a single cycle.

(b) Fix $e\in X$. Then $\pi^\mu(e)\in Ge$, say $\pi^\mu(e)=\kappa^ke$. Every element of $X$ has the form $\pi^i\kappa^a(e)$, and $\pi^\mu$ commutes with $\pi$ and $\kappa$. So $\pi^\mu=\kappa^k$ on $X$.

(c) Let $e\in\mathrm{In}(u)$. Put $\pi'(he)=\pi(h\kappa^ce)$ for $h\in G$ and $\pi'=\pi$ elsewhere. The suffix of $h\kappa^ce$ is $h\kappa^cu=hu$, which is the suffix of $he$. So $\pi'$ is a successor and $\bar\pi'=\bar\pi$. The cycle of $\bar\pi$ passes through $Ge$ exactly once, so $\pi'^\mu(e)=\kappa^c\pi^\mu(e)$.

(d) $\pi^{t\mu}=\kappa^{tk(\pi)}=\kappa$. So the $\pi$-orbit of $e$ contains $Ge$, and since $\bar\pi$ is a single cycle it is all of $X$. ∎

**The maximum for $f\ge1$ or $j=1$.** Lemmas 3 and 4 already give a longest clock. Let $\kappa$ be an involution and $X=E_j=A^j\setminus F^j$. This set is balanced: $g(u)=q$ if $u\notin F^{j-1}$, and $g(u)=q-f>0$ if $u\in F^{j-1}$. It is connected: fix $b\notin F$. Starting from any $u=(u_1,\dots,u_{j-1})$, append the letter $b$ again and again. All words of length $j$ that occur contain $b$, so they lie in $X$, and after $j-1$ steps the vertex is $(b,\dots,b)$. If $f\ge1$ or $j=1$, then $F^{j-1}$ is not empty, so there is a vertex fixed by $\kappa$. By Lemma 4(a) and, if necessary, (c) with $c=1$, there is a successor with twist 1. By (d) with $t=1$ and Lemma 3(a) it gives a sequence with $\sigma^\mu s=\kappa s$, $\mu=(q^j-f^j)/2$, and $2\mu$ different readings. So $(\ast)$ holds for $m=(q^j-f^j)/2$.

## 5. Edge sets, blocks and swaps

Now all other periods are needed. Let $\kappa$ be an involution and $j\ge2$, and put $N=j-1$. Let $Q_j$ be the following directed graph, with loops and parallel edges allowed. Its vertices are the classes $[v]=\lbrace v,\kappa v\rbrace$ of words $v\in A^N$. Its edges are the classes $[w]$ of words $w\in E_j$, and $[w]$ goes from the *tail* $[w^-]$ to the *head* $[w^+]$. A vertex $[v]$ is *fixed* if $v\in F^N$ and *free* otherwise. There are $f^N$ fixed vertices and $N_1=(q^N-f^N)/2$ free ones.

$\kappa$-invariant subsets $X\subset E_j$ correspond to sets $Y$ of edges, $\lvert X\rvert=2\lvert Y\rvert$. For a free vertex $[u]$ the set $\mathrm{In}(u)$ corresponds one-to-one to the edges of $Y$ with head $[u]$, for a fixed vertex two-to-one. The same holds for $\mathrm{Out}(u)$ and tails. So $X$ is balanced if and only if in $Y$ every vertex is a head as often as it is a tail. This common number is the *degree* of the vertex in $Y$. And $X$ is connected if and only if $Y$ is connected on the vertices of positive degree. Such edge sets are called balanced and connected as well.

**Blocks.** For $u\in A^{j-2}$ the *block* of $[u]$ consists of the edges $[xuy]$ with $x,y\in A$, as far as $xuy\in E_j$. Replacing $u$ by $\kappa u$ gives the same block. Every edge lies in one block. Every vertex occurs as a tail in exactly one block and as a head in exactly one block.

- *Free block*, $u\notin F^{j-2}$. The tails $[xu]$, $x\in A$, are $q$ different free vertices. So are the heads $[uy]$, $y\in A$. For each pair of a tail and a head there is exactly one edge, namely $[xuy]$.
- *Fixed block*, $u\in F^{j-2}$. Here $[xu]=[\kappa(x)u]$, so there are $r$ free and $f$ fixed tails, and likewise $r$ free and $f$ fixed heads. From a free tail to a free head there are two edges, $[xuy]$ and $[xu\kappa(y)]$. Between a free and a fixed vertex there is one edge, and from a fixed tail to a fixed head there is none.

The *free part* of a block consists of its edges between free vertices.

**(M) Matchings.** Let a bipartite graph have $a$ tails, $a$ heads and $\tau\in\lbrace1,2\rbrace$ parallel edges for each pair, and let $C$ be a set of edges that contains at most one edge at each tail and at each head. Then there are a perfect matching $M_0\supset C$ and $\tau a-1$ further perfect matchings such that all $\tau a$ are pairwise disjoint.

*Proof.* Pair the tails and heads that are not covered by $C$ in any way. This gives $M_0$. Number tails and heads by $\mathbb Z/a$ so that $M_0$ joins $x$ to $x$. Take the matchings $x\mapsto x+i$ with $1\le i < a$, each in all $\tau$ copies, and for $\tau=2$ the matching parallel to $M_0$. ∎

**Lemma 5 (swaps).** Let $Y$ be a balanced set of edges of $Q_j$ in which every free vertex has positive degree. Then there is a balanced connected set $Y'$ of edges in which every vertex has the same degree as in $Y$. In particular $\lvert Y'\rvert=\lvert Y\rvert$.

*Proof.* Among the balanced sets with the degrees of $Y$ let $Y'$ be one with the least number of components, and suppose that there are at least two. Let $e:t\to h$ and $e':t'\to h'$ be edges of $Y'$ in the same block and in different components. Call them *swappable* if the block has an edge $t\to h'$ and an edge $t'\to h$. These edges are not in $Y'$, because they join different components. Replace $e,e'$ by them. No degree changes. In a balanced directed graph every edge lies on a directed cycle, so the two components stay connected when $e$ and $e'$ are removed, and the new edge $t\to h'$ joins them. The number of components has dropped, which is impossible. So no two edges are swappable.

(i) In a free block all pairs of a tail and a head are joined. So all edges of $Y'$ in a free block lie in one component, and with them all tails and heads of positive degree in this block.

(ii) *Case $j\ge3$.* Then $N\ge2$. Fix $b\notin F$ and let $v\in A^N\setminus F^N$. First let one of $v_2,\dots,v_N$ lie outside $F$. Then $[v]$ is a tail of the free block of $(v_2,\dots,v_N)$, and by (i) it lies in the component of the head $[v_2\cdots v_Nb]$. A word $zb$ that ends in $b$ is a tail of the free block of $(z_2,\dots,z_{N-1},b)$, so its class lies in the component of $[z_2\cdots z_{N-1}bb]$. After $N-1$ steps we reach $[b\cdots b]$. Otherwise $v_2,\dots,v_N\in F$ and $v_1\notin F$. Then $[v]$ is a head of the free block of $(v_1,\dots,v_{N-1})$ and lies in the component of the tail $[bv_1\cdots v_{N-1}]$. A word $bz$ that begins with $b$ is a head of the free block of $(b,z_1,\dots,z_{N-2})$, so its class lies in the component of $[bbz_1\cdots z_{N-2}]$. After $N-1$ steps we reach $[b\cdots b]$ again. All vertices on the way are free, so they have positive degree. Hence all free vertices lie in one component. A fixed vertex of positive degree has an edge of $Y'$ going out, and the head of this edge is free. So $Y'$ is connected, a contradiction.

(iii) *Case $j=2$.* There is one block, and it is fixed. The vertices are the classes of letters. Suppose that $Y'$ contains an edge $t\to h$ between free vertices. Every edge $t'\to h'$ of another component is swappable with it, because edges $t\to h'$ and $t'\to h$ exist whenever $t$ and $h$ are free. So there is no such edge. Free vertices have positive degree, so each of them sends an edge to a fixed head. Two edges $t\to h$, $t'\to h'$ with $t,t'$ free and $h,h'$ fixed that lie in different components are swappable. So all edges from free to fixed vertices lie in one component, and it contains all free vertices. A fixed vertex of positive degree is joined to a free one. So $Y'$ is connected, a contradiction. ∎

**Lemma 6 (cycles from the level below).** Let $\pi$ be a successor on a set $X\subset E_N$ for which $\bar\pi$ is a single cycle, and $c=\lvert X\rvert/2$. For $w\in X$ let $\hat w\in A^j$ be $w$ followed by the last letter of $\pi(w)$. Then $C=\lbrace[\hat w]:w\in X\rbrace$ is a set of $c$ edges of $Q_j$. They form a directed cycle through the $c$ different free vertices in $X/\kappa$.

*Proof.* $\hat w^-=w$ and $\hat w^+=\pi(w)$. ∎

So $C$ has at most one edge at each tail and at each head, and only between free vertices. In each block it can play the part of $C$ in (M), applied to the free part. The free part has $a=q$, $\tau=1$ in a free block and $a=r$, $\tau=2$ in a fixed block.

## 6. All periods for $f\ge1$

**Proposition 7.** Let $f\ge1$ and $j\ge1$. Then $(\ast)$ holds for every $m$ with $1\le m\le(q^j-f^j)/2$.

*Proof.* By induction on $j$. For $j=1$ we have $m\le r$. Take letters $a_1,\dots,a_m$ from different free pairs and the sequence with the period $a_1\cdots a_m\kappa(a_1)\cdots\kappa(a_m)$.

Let $j\ge2$, $N=j-1$ and $N_1=(q^N-f^N)/2$. If $m\le N_1$, take a sequence for $N$. Different $N$-readings imply different $j$-readings. Let $m>N_1$. It is enough to find

> a balanced set $Y$ of $m$ edges of $Q_j$ in which all free vertices and at least one fixed vertex have positive degree.

Lemma 5 makes it connected without changing the degrees. The corresponding set $X$ of words has a vertex fixed by $\kappa$, so Lemma 4(a) and (c) give a successor with twist 1, and Lemmas 4(d) and 3(a) give the sequence.

For $0\le c\le N_1$ let $C=\emptyset$ if $c=0$. Otherwise let $C$ be the cycle of Lemma 6 that belongs to a sequence for $N$ with half period $c$, which exists by induction (Lemma 3(b) supplies its successor). In every block let $M_0\supset C$ be as in (M), applied to the free part.

*Family 1.* In every block add to $C$ one perfect matching of the free part that is disjoint from $M_0$. This is possible, because $q-1\ge1$ and $2r-1\ge1$. Every free vertex is a tail in exactly one block and a head in exactly one block, so there are now $N_1+c$ edges, and the set is balanced. Let $x_0\in F$ and $z=[x_0\cdots x_0]$ with $N$ letters. This vertex is a tail and a head of the fixed block of $(x_0,\dots,x_0)$ with $j-2$ letters. Take one edge $t\to h$ of the added matching in this block and replace it by the edges $t\to z$ and $z\to h$. They exist, because $t$ and $h$ are free. The result is balanced with $N_1+c+1$ edges, and $z$ has degree 1. For $0\le c\le N_1$ this gives all $m$ with $N_1+1\le m\le2N_1+1$.

*Family 2.* Let $1\le l\le f$ and $l\le k\le l+2r-1$, so $k\le q-1$. Identify $F$ with $\mathbb Z/f$ and let $\Sigma_l$ be the set of $v\in F^N$ with $v_1+\dots+v_N\in\lbrace0,\dots,l-1\rbrace$. For each $u\in F^{j-2}$ exactly $l$ letters $x\in F$ satisfy $xu\in\Sigma_l$, and exactly $l$ letters $y\in F$ satisfy $uy\in\Sigma_l$. Also $\lvert\Sigma_l\rvert=lf^{N-1}$. Let $Y$ consist of $C$ and the following edges.

- In each free block, $k$ perfect matchings disjoint from $M_0$ and from each other. This is possible, because $k\le q-1$.
- In each fixed block, all edges from tails in $\Sigma_l$ to the $r$ free heads, all edges from the $r$ free tails to heads in $\Sigma_l$, and $k-l$ perfect matchings of the free part disjoint from $M_0$ and from each other. This is possible, because $0\le k-l\le2r-1$.

A free vertex is a tail $k$ times, and once more if $C$ passes through it. The same holds for heads. A vertex in $\Sigma_l$ is a tail $r$ times and a head $r$ times. Other fixed vertices have degree 0. So $Y$ is balanced, all free vertices have positive degree, and so has a fixed one, because $l\ge1$. Counting tails gives

$$
\lvert Y\rvert=\tau(k,l)+c,\qquad \tau(k,l)=kN_1+l r f^{N-1}.
$$

For given $(k,l)$ all sizes from $\tau(k,l)$ to $\tau(k,l)+N_1$ occur.

*Every $m$ is reached.* From $q^N-f^N=2r\sum_{i=0}^{N-1}q^if^{N-1-i}\ge2rf^{N-1}$ we get $rf^{N-1}\le N_1$. Go through the pairs

$$
(1,1),(2,1),(2,2),(3,2),(3,3),\dots,(f,f),(f+1,f),(f+2,f),\dots,(f+2r-1,f)=(q-1,f).
$$

All of them are allowed. In each step $\tau$ grows by $N_1$ or by $rf^{N-1}$, so by at most $N_1$. The intervals of sizes therefore cover everything from $\tau(1,1)=N_1+rf^{N-1}\le2N_1$ to

$$
\tau(q-1,f)+N_1=qN_1+rf^N=\tfrac12\bigl(q^{N+1}-qf^N+(q-f)f^N\bigr)=\tfrac12(q^j-f^j).
$$

Together with Family 1 all $m$ with $N_1 < m\le(q^j-f^j)/2$ occur. ∎

**Theorem 8 (Lempel).** Let $a,j\ge1$. For every $L$ with $1\le L\le a^j$ there is a sequence over $a$ letters with least period $L$ whose $L$ readings of length $j$ are different.

This is Lempel's theorem on closed sequences. The method above also proves it. Use Sections 4 and 5 with the trivial group, that is, $\kappa=1$, $n=1$ and $E_j=A^j$ with $\lvert A\rvert=a$.

*Proof.* For $a=1$ only $L=1$ occurs. Let $a\ge2$ and use induction on $j$. If $L\le a$, take $L$ different letters. If $j\ge2$ and $L\le a^{j-1}$, take a sequence for $j-1$. Otherwise write $L=ka^{j-1}+c$ with $1\le c\le a^{j-1}$ and $1\le k\le a-1$. Vertices are now the words of length $j-1$ themselves, edges are the words of length $j$, and every block has $a$ tails, $a$ heads and one edge for each pair. A sequence for $j-1$ with period $c$ gives a directed cycle $C$ of $c$ edges, as in Lemma 6. Add in every block $k$ perfect matchings that are disjoint from $M_0\supset C$ and from each other. The set is balanced, has $L$ elements, and every vertex has positive degree. As in Lemma 5 swaps make it connected: if no two edges are swappable, all tails and heads of each block lie in one component, so every $v$ lies in the component of $v_2\cdots v_{j-1}b$, and after $j-1$ steps in that of $b\cdots b$. Lemma 4(a) with $n=1$ gives a successor that is a single cycle, and Lemma 3(a) gives the sequence. ∎

*Proof of Theorem A(3).* The upper bound is in Section 3, and by Lemma 2 the period divides $M$. Conversely let $m\mid M$ and $1\le m\le f^j$. Theorem 8 for the alphabet $F$ gives a sequence over $F$ with least period $m$ and different $j$-readings. It satisfies $\kappa s=s=\sigma^Ms$. ∎

Proposition 7 and Section 3 prove Theorem A(2) for $f\ge1$.

## 7. Parity, and all periods for $f=0$

**Lemma 9 (what the twist is modulo $d$).** Let $\kappa$ have order $n$, let $d$ be the greatest common divisor of its cycle lengths, and $j\ge2$. There is a map $\varphi:A\to\mathbb Z/d$ with $\varphi(\kappa a)=\varphi(a)+1$. For $w\in A^j$ put $\delta(w)=\varphi(w_2)-\varphi(w_1)$. This number does not change if $w$ is replaced by $\kappa w$. If $\pi$ is a successor on $X$ and $\bar\pi$ is a single cycle, then

$$
k(\pi)\equiv\sum_{[w]\in X/G}\delta(w)\pmod d .
$$

*Proof.* On each cycle choose a letter $a_0$ and put $\varphi(\kappa^ia_0)=i$. This is well defined, because $d$ divides the length of the cycle. The first letter of $\pi(w)$ is $w_2$, so $\delta(w)=\varphi(\pi(w)_1)-\varphi(w_1)$. Let $\mu=\lvert X\rvert/n$ and $e\in X$. The words $e,\pi(e),\dots,\pi^{\mu-1}(e)$ represent every $G$-orbit once. The sum telescopes to $\varphi(\pi^\mu(e)_1)-\varphi(e_1)$, and this is $k(\pi)$, because $\pi^\mu(e)=\kappa^{k(\pi)}e$. ∎

Let $\kappa$ be an involution with $f=0$, so $q=2r$, $n=d=2$ and $E_j=A^j$. For $j=1$ the first lines of the proof of Proposition 7 give $(\ast)$ for $1\le m\le r$, and $r=R_1$ is the upper bound. Let $j\ge2$. By Lemmas 3, 4 and 9, $(\ast)$ holds for $m$ if and only if there is

> a balanced connected set $Y$ of $m$ edges of $Q_j$ with $\sum_Y\delta$ odd.

Indeed, a successor with twist 1 is a clock, and a successor with twist 0 is not a single cycle. All vertices are free. For $j\ge3$ all blocks are free as well. For $j=2$ there is only one block, and it is fixed, because its middle word is empty.

**The full set.** The set of all edges has $m=q^j/2$ elements and is balanced and connected. For half of all words $\varphi(w_1)\ne\varphi(w_2)$, so $\sum\delta=q^j/4=2^{j-2}r^j$. This is odd if and only if $j=2$ and $r$ is odd. So $m=q^j/2$ is possible exactly in this case, as claimed. It remains to construct clocks for all $m$ with $1\le m < q^j/2$.

**The case $j=2$.** The vertices are the $r$ classes of letters. For each ordered pair of classes there are exactly two edges, one with $\delta=0$ and one with $\delta=1$. *For $1\le m < 2r^2$ there are balanced connected sets of $m$ edges with $\sum\delta$ even and others with $\sum\delta$ odd.* To see this, note that by Theorem 8 for $r$ letters and readings of length 2 there is, for every $m'$ with $1\le m'\le r^2$, a balanced connected set $T$ of $m'$ ordered pairs. If $m\le r^2$, take $T$ with $m$ pairs and one edge over each pair. The values of $\delta$ can be chosen freely. If $r^2 < m < 2r^2$, take $T$ with $m-r^2$ pairs, both edges over each pair in $T$, and one edge over each of the other pairs. There is at least one other pair, so again both parities occur.

**The case $j\ge3$.** Use induction on $j$, starting from $j=2$. Put $N=j-1\ge2$ and $N_1=q^N/2$. Now $\delta(w)$ depends only on $w^-$, so $\sum_Y\delta=\sum_{[v]}g([v])\delta(v)$ depends only on the degrees $g([v])$. Swaps do not change it. Let

$$
D=\sum_{[v]\in A^N/\kappa}\delta(v)=\frac{q^N}4=2^{j-3}r^{j-1}\pmod 2 .
$$

If a set contains $k$ perfect matchings of every block, they contribute $kD$ to $\sum\delta$.

(i) *$m\le N_1-1$.* Take a sequence for $N$, which exists by induction.

(ii) *$m=kN_1+c$ with $1\le k\le q-1$ and $1\le c\le N_1-1$.* There is a cycle $C$ of $c$ edges as in Lemma 6 for which $e=\sum_C\delta$ satisfies $e+kD\equiv1$. If $j\ge4$, then $D$ is even, $e=1$ is needed, and this is $(\ast)$ for $N$ and $c$. If $j=3$, both parities are available for $N=2$ by the case $j=2$. There Lemma 4(a) turns the connected edge set into a successor. In both cases $\delta(\hat w)=\delta(w)$, because $N\ge2$. Let $Y$ consist of $C$ and, in each block, $k$ perfect matchings that are disjoint from $M_0\supset C$ and from each other. It is balanced, has $m$ edges and positive degrees, and $\sum_Y\delta\equiv e+kD$ is odd. Lemma 5 makes it connected.

(iii) *$m=kN_1$ with $1\le k\le q-1$.* If $kD$ is odd, take $k$ disjoint perfect matchings in every block and apply Lemma 5. Let $kD$ be even. Fix a letter $a$ and consider the words of length $j$

$$
\lambda=[a \kappa(a) a \kappa(a)\cdots],\qquad \nu=[a a a\cdots a].
$$

They are loops of $Q_j$, at the vertices $\mathrm{alt}=[a \kappa(a) a\cdots]$ and $\mathrm{con}=[a\cdots a]$ with $N$ letters, and $\delta(\lambda)=1$, $\delta(\nu)=0$. Choose in every block $k$ disjoint perfect matchings so that none of them contains $\lambda$ and one of them contains $\nu$. Then add $\lambda$ and delete $\nu$. The new set $Y$ is balanced, has $m$ edges, and $\sum_Y\delta\equiv kD+1$ is odd. Such matchings exist:

- If $j\ge4$, the blocks of $\lambda$ and $\nu$ are different, because their middle words have at least two letters, one alternating and one constant. Apply (M) in the first block with $C=\lbrace\lambda\rbrace$ and use $k$ of the $q-1$ matchings other than $M_0$. Apply (M) in the second with $C=\lbrace\nu\rbrace$ and use $M_0$ and $k-1$ others.
- If $j=3$ and $q\ge4$, both edges lie in the block of $[a]$. Write its edges as $[xay]$ and identify $A$ with $\mathbb Z/q$ so that $a=0$ and $\kappa(a)=1$. Then $\nu=[000]$ and $\lambda=[\kappa(a) a \kappa(a)]=[101]$. The perfect matchings $x+y=\text{const}$ partition the block. $\nu$ lies in the one with sum 0 and $\lambda$ in the one with sum 2, and $2\ne0$ in $\mathbb Z/q$. Use the matching of $\nu$ and $k-1\le q-2$ others, without that of $\lambda$.
- If $j=3$ and $q=2$, then $k=1$ and $D=1$, so $kD$ is odd and this case does not occur.

If $k\ge2$, all degrees of $Y$ are positive and Lemma 5 applies. If $k=1$, the vertex $\mathrm{con}$ has degree 0 and all others have positive degree. The proof of Lemma 5 still works if part (ii) there is replaced by an argument that all vertices other than $\mathrm{con}$ lie in one component. By part (i) there, $[v]$ and $[v_2\cdots v_Ny]$ lie in one component if neither of them is $\mathrm{con}$, because they are a tail and a head of the same block. Let $[v]\ne\mathrm{con}$ and $x=v_N$. Append $\kappa(x)$, then $x$, then $\kappa(x)$ and so on. All words obtained end in two different letters, so none is constant. After $N-1$ steps we reach the alternating word $\mathrm{alt}_x=x \kappa(x) x\cdots$. Its class is also that of $\mathrm{alt}_{\kappa(x)}$. For $y\notin\lbrace x,\kappa(x)\rbrace$ append $y,\kappa(y),y,\dots$ to $\mathrm{alt}_x$. Again no constant word occurs, and after $N$ steps we reach $\mathrm{alt}_y$. So all vertices other than $\mathrm{con}$ lie in one component.

Cases (i) to (iii) cover all $m$ with $1\le m\le(q-1)N_1+N_1-1=q^j/2-1$. ∎

This completes the proof of Theorem A.

## 8. Counting: Proposition D and Theorem B

*Proof of Proposition D.* A moving $1$-timed orbit has period $2m$ with $m\mid M$ and $M/m$ odd. Its states are the sequences with $\sigma^ms=\kappa s$ for which $s_0,\dots,s_{m-1},\kappa s_0,\dots,\kappa s_{m-1}$ are different. That means that $s_0,\dots,s_{m-1}$ come from different free pairs. There are $(r)_m$ choices for the pairs in order and $2^m$ choices for the letters. Such a sequence has least period $2m$, so it is counted for one $m$ only. The fixed $1$-timed states of period $m\mid M$ are the sequences over $F$ of period $m$ with $s_0,\dots,s_{m-1}$ different. There are $(f)_m$ of them. ∎

*Proof of Theorem B.* Let first $f\ge1$ or $j=1$. Put $N=j-1\ge0$, $N_0=f^N$ (which is 1 for $N=0$) and $N_1=(q^N-f^N)/2$.

*Clocks are single-cycle successors.* A moving $j$-timed orbit of period $q^j-f^j$ has all of $E_j$ as its set of readings. By Lemma 3 it gives a successor on $E_j$ that is a single cycle. Conversely let $\pi$ be a successor on $E_j$ that is a single cycle, and let $m=\lvert E_j\rvert/2$. $\kappa$ commutes with $\pi$, so on $E_j$ it is a power of $\pi$. It has order 2, so $\kappa=\pi^m$. By Lemma 3(a) $\pi$ gives a sequence with $\sigma^ms=\kappa s$, which is a state of the ring of length $M$. So the orbits to be counted correspond one-to-one to the successors on $E_j$ that are single cycles.

*All successors.* A successor is given by the following independent choices. For one $u$ from each free pair of words of length $N$ choose a bijection $\mathrm{In}(u)\to\mathrm{Out}(u)$, which has $q!$ possibilities. For each $u\in F^N$ choose a bijection $\mathrm{In}(u)\to\mathrm{Out}(u)$ that commutes with $\kappa$. Both sets consist of $r$ free $\kappa$-orbits, so there are $2^rr!$ possibilities. The number of successors is $T=(q!)^{N_1}(2^rr!)^{N_0}$.

*Half of the successors with a single class cycle are clocks.* Fix $u\in F^N$ and $e\in\mathrm{In}(u)$. The change $\pi\mapsto\pi'$ in the proof of Lemma 4(c) with $c=1$ is an involution on the set of successors for which $\bar\pi$ is a single cycle, and it changes $k(\pi)\in\mathbb Z/2$. By Lemma 4(d) $\pi$ is a single cycle if $k(\pi)=1$. If $k(\pi)=0$, then $\pi^m=1$, and $\pi$ is not a single cycle.

*The fraction $\theta$ of the successors for which $\bar\pi$ is a single cycle.* The permutation $\bar\pi$ is a choice, at each vertex of $Q_j$, of a bijection from the incoming to the outgoing edges. For $N=0$ the graph $Q_1$ has one vertex and $r$ loops. Every such choice comes from the same number $2^{rN_0}$ of successors. The choices for which all edges form a single cycle are the Eulerian circuits of $Q_j$. By the BEST theorem their number is $t\prod_v(\deg v-1)!$, where $t$ is the number of spanning trees directed towards a root, and $t$ does not depend on the root. There are $\prod_v(\deg v)!$ choices in all. So $\theta=t/\prod_v\deg v$.

Let $P$ be the transition matrix of the random walk on $Q_j$ that leaves each vertex along an outgoing edge chosen with equal probabilities, and $\chi(z)=\det(z-P)$. Write $(1-P)^{(w)}$ for $1-P$ without the row and the column of the vertex $w$. By the matrix-tree theorem for directed graphs $t=\det (1-P)^{(w)}\prod_{v\ne w}\deg v$ for every $w$. Since $\chi'(1)=\sum_w\det(1-P)^{(w)}$,

$$
\chi'(1)=\frac{t\sum_w\deg w}{\prod_v\deg v}=\theta \lvert E_j/\kappa\rvert=\theta \frac{q^j-f^j}2 . \tag{1}
$$

*Computation of $\chi'(1)$.* Identify functions on the vertices with $\kappa$-invariant functions $g$ on $A^N$. Then $(Pg)(v)$ is the mean of $g(v_2\cdots v_Ny)$ over $y\in A$ if $v\notin F^N$, and over $y\in A\setminus F$ if $v\in F^N$. Let $\ell(v)\in\lbrace0,\dots,N\rbrace$ be the length of the longest suffix of $v$ with all letters in $F$, and $\rho=f/q$. Run the walk from $v$. The next letter is uniform on $A$ if $\ell < N$ and uniform on $A\setminus F$ if $\ell=N$. The new value of $\ell$ is $\ell+1$ if the letter is in $F$ and 0 otherwise. So the joint law of the first $N$ new letters depends on $v$ only through $\ell(v)$, and these $N$ letters are the position after $N$ steps. Hence $P^N$ maps every function into the space $W$ of functions of $\ell$. $W$ is invariant under $P$ and has dimension $N+1$, because all values of $\ell$ occur if $f\ge1$ or $N=0$. On the quotient by $W$ the matrix $P$ is nilpotent, so $\chi(z)=z^{N_0+N_1-N-1}\chi_W(z)$. Since $\chi_W(1)=0$, $\chi'(1)=\chi_W'(1)$.

For $h=(h_0,\dots,h_N)$ in $W$,

$$
(Ph)_i=\rho h_{i+1}+(1-\rho)h_0\quad(i < N),\qquad (Ph)_N=h_0 .
$$

This matrix has the first column $c=(1-\rho,\dots,1-\rho,1)$ and the entries $\rho$ just above the diagonal. Expanding $\det(z-P\vert_W)$ along the first column gives

$$
\chi_W(z)=z^{N+1}-\sum_{i=0}^Nc_i\rho^iz^{N-i}.
$$

Since $\sum_ic_i\rho^i=1$,

$$
\chi_W'(1)=N+1-\sum_ic_i\rho^i(N-i)=1+\sum_iic_i\rho^i=1+(1-\rho)\sum_{i=1}^{N-1}i\rho^i+N\rho^N=\sum_{i=0}^N\rho^i=\frac{q^j-f^j}{q^{j-1}(q-f)}.
$$

With (1) this gives $\theta=2/(q^{j-1}(q-f))$. The number of clocks is $\tfrac12\theta T=T/(q^{j-1}(q-f))$.

*The case $f=0$, $j\ge2$.* Now $\ell=0$ for all $v$, so $W$ has dimension 1, $\chi_W(z)=z-1$, $\chi'(1)=1$ and by (1) $\theta=2/q^j$. By Lemma 9 all successors on $E_j$ with a single class cycle have the same twist, and by Section 7 it is 1 if $j=2$ and $r$ is odd and 0 otherwise. So the number of $j$-timed orbits of period $q^j$ is $\theta (q!)^{q^{j-1}/2}$ in the first case, which is $2(q!)^{q/2}/q^2$, and 0 otherwise. ∎

## 9. Permutations of any order: Theorem C

*Necessary conditions.* Let $s$ be faithful and $j$-timed of period $p$ on the ring of length $M$. By Lemma 3(b) its readings form a $G$-invariant subset of $E_j$ with $p$ elements. So $n\mid p$ and $p\le P_j$. On the orbit $\kappa$ acts as $\sigma^M$, and its order is $n=p/\gcd(p,M)$. So $M=tp/n$ with $\gcd(t,n)=1$.

*Sufficient conditions.* Let $X\subset E_j$ be $G$-invariant, balanced and connected, let $t\ge1$ be prime to $n$, and let $X$ have a successor with $\bar\pi$ a single cycle and $t k(\pi)\equiv1\pmod n$. Then Lemmas 4(d) and 3(a) give a faithful $j$-timed orbit of period $\lvert X\rvert$ on the ring of length $t\lvert X\rvert/n$. It remains to see which twists occur.

Let $b$ be a letter from a cycle of length $n$. Its stabiliser is trivial. The set $E_j$ is balanced, because both $\lvert\mathrm{In}(u)\rvert$ and $\lvert\mathrm{Out}(u)\rvert$ are the number of letters $x$ whose stabiliser meets that of $u$ only in 1. It is connected, because appending $b$ again and again leads from every vertex to $(b,\dots,b)$ through words that contain $b$.

*The case $j=1$.* The only vertex is the empty word, and all of $G$ fixes it. By Lemma 4(c) every twist occurs, so $L=P_1$.

*The case $j\ge2$: the twists on $E_j$.* For every letter $a$ the word $(a,\dots,a)$ with $j-1$ letters is a vertex of $E_j$, because appending $b$ gives a word in $E_j$. It is fixed by $\kappa^c$ if and only if $c$ is a multiple of the length of the cycle of $a$. All these lengths divide $n$, and together they generate the subgroup $d\mathbb Z/n\mathbb Z$ of $\mathbb Z/n$. By Lemma 4(c) the twists on $E_j$ include a full coset of this subgroup, and by Lemma 9 they form exactly the coset $k_0+d\mathbb Z$ with $k_0=\sum_{E_j/G}\delta$.

*The value of $k_0$ modulo $d$.* The map $(w_1,w_2,\dots,w_j)\mapsto(\kappa w_1,w_2,\dots,w_j)$ preserves the stabiliser of a word, commutes with $G$ and lowers $\delta$ by 1. So every value in $\mathbb Z/d$ is taken by $\delta$ equally often on $E_j/G$. Hence $d$ divides $P_j/n$ and

$$
k_0\equiv\frac{P_j}{nd}\cdot\frac{d(d-1)}2\pmod d .
$$

If $d$ is odd, $k_0\equiv0$. If $d$ is even, $k_0\equiv d/2$ if $P_j/(nd)$ is odd, and $k_0\equiv0$ otherwise. The coset $k_0+d\mathbb Z$ contains a unit modulo $n$ only if $k_0$ is a unit modulo $d$. For $d=1$ this is always so. For $d=2$ it holds if and only if $P_j/(2n)$ is odd, that is, $P_j/n\equiv2\pmod4$. For odd $d\ge3$ it fails, and for even $d\ge4$ it fails because $\gcd(d/2,d)=d/2>1$. In the cases where it holds, the coset contains every unit modulo $n$: for $d=1$ it is everything, and for $d=2$ the order $n$ is even and all units are odd. So the period $P_j$ is attained for every $t$ prime to $n$ in the cases listed in the theorem, and never otherwise.

*The other cases.* Here $L\le P_j-n$, because $n$ divides the period. Let $t\ge1$ be prime to $n$ and let $t'$ be its inverse modulo $n$. Choose an integer $k'$ with $k'\equiv k_0-t'\pmod d$ and put

$$
w=(b,\kappa^{k'}b,\kappa^{2k'}b,\dots,\kappa^{(j-1)k'}b)\in E_j .
$$

Then $w^+=\kappa^{k'}w^-$ and $\delta(w)\equiv k'\pmod d$. Let $X=E_j\setminus Gw$. It is $G$-invariant. It is balanced, because $\mathrm{In}(u)$ and $\mathrm{Out}(u)$ lose one element each if $u\in Gw^-$, and none otherwise. In $E_j$ the vertex $w^-$ has $g(w^-)=q\ge n\ge2$, so $X$ has the same vertices as $E_j$. The relation $w^+\sim w^-$ holds already because $u\sim\kappa u$, so $X$ is connected. As before, the twists on $X$ form a full coset of $d\mathbb Z/n\mathbb Z$, and by Lemma 9 it is $k_0-k'+d\mathbb Z=t'+d\mathbb Z$. It contains $t'$. So the period $P_j-n$ is attained for every $t$ prime to $n$. ∎

For $n=2$ this agrees with Theorem A: $d=1$ if $f\ge1$, and $d=2$ if $f=0$.

## 10. The full cycle, and the ring of Section 38.56

**The cycle lengths 1, 2, 3, 5.** Let $\kappa$ have these cycle lengths, so $n=30$, and let $j=3$. The order of $\kappa$ on a word is the least common multiple of the cycle lengths of its letters. So a word of three letters has trivial stabiliser if and only if it contains one letter from each of the cycles of length 2, 3 and 5. This gives $P_3=6\cdot30=180$. In a faithful $3$-timed orbit all readings are of this kind. So $s_i,s_{i+1},s_{i+2}$ lie in three different cycles, and $s_{i+3}$ lies in the same cycle as $s_i$. The cyclic order of the three cycles does not change along the orbit, and only 90 of the 180 words can be read. The value 90 is attained for $M=3$ by $s=(a,b,c)$ with letters from the cycles of length 2, 3 and 5. Here $s_{i+3}=\kappa s_i$, and the readings at $i$ and $i+t$ agree if and only if $3\mid t$ and $t/3$ is divisible by 2, 3 and 5. So the maximum is $90 < 180$, although $\kappa$ fixes a letter.

**The ring of the book.** For $\kappa_6$ we have $q=64$, $f=8$ and $r=28$.

- *One shell.* The longest moving clock has 56 ticks and runs exactly on the rings with $M$ an odd multiple of 28. The moving clocks on a ring of $M$ shells have the periods $2m$ with $m\mid M$, $M/m$ odd, $m\le28$. There is none if and only if 32 divides $M$.
- *Two shells.* The longest moving clock has 4032 ticks and runs exactly on the rings with $M$ an odd multiple of 2016. There is no moving clock if and only if 2048 divides $M$.
- *$j$ shells.* The bound is $64^j-8^j$. It does not depend on $M$, so lengthening the ring while the window stays the same cannot make the clock run longer. Since $64^j-8^j>8^j$, it bounds all $j$-timed orbits.
- *The ring $M=4$ of the book.* Every moving timed orbit has period 8, because $m=4$ is the only divisor with $4/m$ odd. The state $(0,1,2,43)$ is one of $2^4\cdot28\cdot27\cdot26\cdot25=7862400$ states on moving one-shell clocks. There are $8+56+1680=1744$ states on fixed ones.
- *Fixed addresses.* On a moving one-shell clock no fixed address such as 42 is ever read. On a moving two-shell clock a fixed address can be one of the two letters of a reading, and on a longest clock all 8 of them occur in this way. A pair of fixed addresses cannot be read.
- *Numbers of longest clocks.* There are $2^{28} 28!/56$ longest one-shell clocks and $(64!)^{28}(2^{28} 28!)^8/3584$ longest two-shell clocks. The second number has 2795 digits.

These are statements about the finite model. They say nothing about time in physical systems.

## 11. Literature and what is new

- A. Lempel, *m-ary closed sequences*, J. Combin. Theory Ser. A 10 (1971), 253–258, [doi:10.1016/0097-3165(71)90029-X](https://doi.org/10.1016/0097-3165(71)90029-X). Theorem 8.
- T. van Aardenne-Ehrenfest and N. G. de Bruijn, *Circuits and trees in oriented linear graphs*, Simon Stevin 28 (1951), 203–217. The BEST theorem on the number of Eulerian circuits, used in Section 8.
- W. T. Tutte, *The dissection of equilateral triangles into equilateral triangles*, Proc. Cambridge Philos. Soc. 44 (1948), 463–482, [doi:10.1017/S030500410002449X](https://doi.org/10.1017/S030500410002449X). The matrix-tree theorem for directed graphs, used in Section 8.
- T. Etzion, *Self-dual sequences*, J. Combin. Theory Ser. A 44 (1987), 288–298, [doi:10.1016/0097-3165(87)90035-5](https://doi.org/10.1016/0097-3165(87)90035-5). For $q=2$, $f=0$ the moving orbits are the classical self-dual binary sequences, whose second half is the complement of the first. The text of this paper was not available to us. The binary case of the parity obstruction and the binary maximum $2^j-2$ may be known.
- T. Etzion, *Binary and Non-Binary Self-Dual Sequences and Maximum Period Single-Track Gray Codes*, [arXiv:2512.09655](https://arxiv.org/abs/2512.09655). Self-duality over larger alphabets is defined there by adding a nonzero constant to every letter. We found no statement about permutations with fixed letters.
- Z. Chang and Q. Wang, *Efficient generation of odd order de Bruijn sequence with the same complement and reverse sequences*, [arXiv:2408.01794](https://arxiv.org/abs/2408.01794). They recall that a binary de Bruijn sequence is not a shift of its complement. For $q=2$ and $j\ge3$ this is the statement that $m=q^j/2$ is impossible. (For $j=2$ the sequence $0011$ is a shift of its complement, which agrees with Theorem A.)
- H. Fredricksen, *A survey of full length nonlinear shift register cycle algorithms*, SIAM Review 24 (1982), 195–221, [doi:10.1137/1024041](https://doi.org/10.1137/1024041). A survey of cycle merging, the technique behind Lemma 4.

Theorem 8, the BEST theorem and the matrix-tree theorem are known results. The method is a combination of known techniques: Eulerian circuits of a quotient graph, merging of cycles, and a twist in a cyclic group. We did not find the following in the literature: the complete list of periods for an involution with an arbitrary number of fixed letters (Theorem A), the closed count and the probability $1/(q^{j-1}(q-f))$ (Theorem B), and the criterion with the greatest common divisor of the cycle lengths (Theorem C). The search was limited, and no priority is claimed.

Not settled here is the maximum for a permutation of order $n$ that has no cycle of length $n$. Then $E_j$ can fall into several components, as in Section 10, and the maximum depends on the sizes of the components and on the twists that occur in each of them.

## 12. Finite checks

The proofs above do not use a computer. The program tests the statements on finite ranges, and it verifies every constructed clock directly from the definition: the shift by $m$ must act as $\kappa$, and all readings in one period must be different. All arithmetic is exact. The program needs only the Python standard library and reads no files. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch38-structure-theorems/twisted-ring-clock-periods.py
```

It prints one line per check and ends with `97 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 4 seconds of processor time.

| Statement | Range checked |
| --- | --- |
| Theorem A, Proposition D, Lemmas 1 and 2 | All states of all rings for $q=2$ ($M\le14$), $q=3$ ($M\le8$), $q=4$ ($M\le7$), $q=5$ ($M\le6$), $q=6$ ($M\le5$), $q=7,8$ ($M\le4$), with every number $f < q$ of fixed letters of the same parity as $q$. Readings up to length 4 for $q=2$, 3 for $q=3,4$, and 2 otherwise |
| Theorem A(2), $f\ge1$, by the construction of Section 6 | A clock for every $m\le R_j$ in 17 cases up to $q=10$, among them $(q,f,j)=(3,1,4)$, $(5,1,3)$, $(6,4,3)$. For $(64,8,2)$ eleven values of $m$ from 1 to 2016 |
| Theorem A(2), $f=0$, by the construction of Section 7 | A clock for every $m < q^j/2$ and the twist of the full set, 13 cases with $q\le10$ and $j\le6$ |
| Theorem 8 | Every length $L\le a^j$ for ten pairs $(a,j)$ |
| Theorem B | All successor rules enumerated in 8 cases with $f\ge1$ and 4 cases with $f=0$. Exact determinants for 19 cases, among them $(64,8,2)$. Longest clocks counted in the 38 cases $(q,f,j,M)$ of the enumeration above that have one |
| Theorem C | Complete enumeration of 66 rings with cycle types up to order 6. Exhaustive search over all twists in 18 cases. Constructed longest clocks for 23 larger cases up to order 12 and every $t$ prime to $n$ with $t < n$ |
| Section 10 | The 180 words, their two components and the clock of period 90. The numbers for $\kappa_6$, with longest clocks of 56 and 4032 ticks built and verified. The conditions on $M$ for $M\le1000$ (one shell) and $M\le7000$ (two shells), evaluated from the formula of Theorem A |

The checks do not cover larger alphabets, longer readings or longer rings. In particular the 2795-digit number of longest two-shell clocks comes from Theorem B. Its determinant is verified, but the clocks themselves are not enumerated.
