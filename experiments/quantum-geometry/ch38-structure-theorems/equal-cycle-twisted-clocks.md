# Twisted clocks when all cycles of the seam are equally long: every length and every holonomy

Put $M$ letters on a ring and turn the ring by one place at a time. A letter that passes the seam is changed by a permutation $\kappa$ of the alphabet. An observer who reads $j$ neighbouring letters can use the reading as a clock as long as no reading comes back within one period. This note treats the permutations that move all letters in the same way: every cycle of $\kappa$ has the same length $n\ge2$. The case $n=2$ is an involution without fixed letters. For these permutations it determines all periods of such clocks on every ring, the number of longest clocks, and the words that a longest clock cannot read. The longest clock over $q$ letters has $q^j-n$ ticks for $j\ge2$, with one exception: it has $q^2$ ticks if $n=j=2$ and $q\equiv2\pmod 4$. The loss of $n$ ticks has one cause. Number the letters of each cycle of $\kappa$ by $0,\dots,n-1$ in the order of $\kappa$, and add up the changes of this number modulo $n$ from each letter to the next, over one $n$-th part of a period. For a clock the sum must be prime to $n$. For a sequence that reads every word the sum is forced: it is $0$ or $n/2$.

For $n=2$ the list of periods is already proved in [How long a finite reading can keep time on a twisted ring](twisted-ring-clock-periods.md). New here are the periods for $n\ge3$, the complete list of lengths and holonomies behind them (Theorem 2), the count and the missed words when the bound $q^j$ is not reached, and a shorter proof. Section 10 gives the comparison in detail.

## 1. The question

[Section 38.56.2](https://github.com/the-omega-institute/trureturing-books/blob/982d5796ec3c73eae6b7b03d9cbbb35c5d4ff9b7/books/quantum-geometry/en/ch38-s56-layerless-timeless-coinductive-ontology-and-finite-window-projections.md) of *Geometric Intuition for Quantum Computing* describes a ring of $M$ shells. Each shell holds one of $q$ letters. One beat sends $(s_0,\dots,s_{M-1})$ to $(s_1,\dots,s_{M-1},\kappa(s_0))$, where $\kappa$ is an involution. The remark "How many beats a clock on a twisted ring can have" states the possible numbers of beats if $\kappa$ fixes $f$ letters and $1\le f < q$. A clock is called *moving* if $\kappa$ changes at least one of its letters. The longest moving clock then has $q^j-f^j$ beats. It cannot have more, because a moving clock never reads a word of fixed letters. For $f=0$ the page says only that "the limit has to be computed separately".

If one puts $f=0$ into the formula, one gets $q^j$. Two letters show that this is wrong. Let $\kappa$ exchange $0$ and $1$, and let $j=3$. A clock with 8 ticks would read all 8 words of three letters, and its second half would be the complement of its first half. There is no such sequence. The best clock is $000111$, on the ring $M=3$. It reads 6 words and misses $010$ and $101$. For $j=2$, however, $0011$ reads all four pairs.

The questions are these. When exactly is $q^j$ missed, and by how much? Which periods occur on a given ring? How many longest clocks are there, and which words do they miss? What changes if the seam needs $n$ passages, not two, to bring a letter back?

## 2. Definitions and results

**The alphabet.** $A$ is a set of $q$ letters and $\kappa$ is a permutation of $A$ all of whose cycles have the same length $n\ge2$. Let $r=q/n$ be the number of cycles. In other words, $\kappa^n=1$, and $\kappa^i$ fixes no letter if $n\nmid i$. $\kappa$ acts on words and sequences letter by letter.

**The ring.** A state of the ring of length $M\ge1$ is a word $(s_0,\dots,s_{M-1})$, and one step sends it to $(s_1,\dots,s_{M-1},\kappa(s_0))$. A state is the same thing as a sequence $s=(s_i)_{i\in\mathbb Z}$ with $s_{i+M}=\kappa(s_i)$ for all $i$, and a step is the shift $\sigma$, $(\sigma s)_i=s_{i+1}$. An *orbit* is such a sequence up to shifts. Its *period* $P$ is the least period of $s$.

**Clocks.** Let $j\ge1$. The *reading* at time $i$ is the word $w_i=(s_i,\dots,s_{i+j-1})$. An orbit of period $P$ is a *clock* for readings of $j$ letters if $w_0,\dots,w_{P-1}$ are pairwise different. It then has $P$ *ticks*.

**Two numbers.** Put

$$
R_j=\begin{cases} r & \text{if } j=1,\\ q^2/2 & \text{if } j=2, n=2\text{ and }r\text{ is odd},\\ q^j/n-1 & \text{otherwise,}\end{cases}
$$

and for $j\ge2$ let $D_j\in\mathbb Z/n$ be $n/2$ if $j=2$, $n$ is even and $r$ is odd, and $D_j=0$ otherwise.

**Theorem 1.** Let $j,M\ge1$.

1. *All periods.* The numbers of ticks of the clocks on the ring of length $M$ are exactly the numbers $nm$ with $m\mid M$, $\gcd(M/m,n)=1$ and $1\le m\le R_j$.
2. *Longest clocks.* No clock has more than $nR_j$ ticks. The ring of length $M$ carries a clock with $nR_j$ ticks if and only if $M=tR_j$ with $\gcd(t,n)=1$.
3. *Their number.* On each ring of part 2 the number of clocks with $nR_j$ ticks is

$$
\begin{aligned}
&(r-1)! n^{r-1} &&\text{if } j=1,\\
&2(q!)^{q/2}/q^2 &&\text{if } j=2, n=2\text{ and }r\text{ is odd},\\
&\frac{(q!)^{q^{j-1}/n}}{q^{j-1}(q-1)} &&\text{otherwise.}
\end{aligned}
$$

4. *What they miss.* In the third case such a clock on the ring $M=tR_j$ reads every word of $A^j$ except the $n$ words $(a,\kappa^ca,\kappa^{2c}a,\dots,\kappa^{(j-1)c}a)$, where $a$ runs through one cycle of $\kappa$ and $c=D_j-t^{-1}$ in $\mathbb Z/n$. Each of the $r$ cycles is missed by equally many clocks.

**The case $f=0$ that the book leaves open.** Let $\kappa$ be an involution without fixed letters, so $n=2$ and $q=2r$. The longest clock has

$$
T(q,j)=\begin{cases}q&\text{if }j=1,\\q^2&\text{if }j=2\text{ and }q\equiv2\pmod4,\\q^j-2&\text{otherwise}\end{cases}
$$

ticks. It exists exactly on the rings whose length is an odd multiple of $T(q,j)/2$. The periods of the clocks on the ring of length $M$ are the numbers $2m$ with $m\mid M$, $M/m$ odd and $m\le T(q,j)/2$. If $T(q,j)=q^j-2$, a longest clock misses one pair of alternating words $a\kappa(a)a\kappa(a)\cdots$ and $\kappa(a)a\kappa(a)a\cdots$, and nothing else.

**The graph behind it.** Theorem 1 follows from a statement about a directed graph $Q_j$ with labels in $\mathbb Z/n$. Section 4 defines it: its vertices are the $\kappa$-classes of words with $j-1$ letters, its edges are the $\kappa$-classes of words with $j$ letters, and the label of an edge says by how much the position in the cycle changes from the first letter to the second. The *holonomy* of a closed trail is the sum of its labels.

**Theorem 2 (lengths and holonomies).** Let $j\ge2$. The graph $Q_j$ has $q^j/n$ edges. A closed trail through all of them has holonomy $D_j$. For every $m$ with $1\le m\le q^j/n-1$ and every $h\in\mathbb Z/n$ there is a closed trail with $m$ edges and holonomy $h$. The only exceptions are $q=2$, $j\ge3$, $h=0$ and $m\in\lbrace2, 2^{j-1}-2\rbrace$, where there is none.

*Where the lost ticks come from.* If $\kappa$ is an involution with a fixed letter $a$, the word $a\cdots a$ gives a vertex fixed by $\kappa$. A sequence that follows a trail can leave this vertex in two ways, which differ by $\kappa$, and changing from one to the other changes the holonomy by a half turn. If no letter is fixed, there is no such vertex, and the holonomy of a trail through all edges is the fixed number $D_j$. A clock needs a holonomy prime to $n$. If $D_j$ is not prime to $n$, one loop has to be left out, and this costs one $\kappa$-class of $n$ readings.

## 3. Periods, and readings of one letter

**Lemma 1.** Let $s_{i+M}=\kappa(s_i)$ for all $i$, with least period $P$. Then $P=nm$ with $m\mid M$, the number $t=M/m$ is prime to $n$, and $\sigma^ms=\kappa^us$, where $u=t^{-1}\in\mathbb Z/n$. Conversely, let $u$ be a unit of $\mathbb Z/n$, let $\sigma^ms=\kappa^us$, and let the readings $w_0,\dots,w_{nm-1}$ be different. Then $s$ is a clock with $nm$ ticks on every ring $M=tm$ with $t\ge1$ and $tu\equiv1\pmod n$.

*Proof.* We have $\sigma^Ms=\kappa s$, and $\sigma$ commutes with $\kappa$. So $\sigma^{iM}s=\kappa^is$. This equals $s$ if and only if $n\mid i$, because $\kappa^i$ moves every letter if $n\nmid i$. Hence $M$ has order $n$ in $\mathbb Z/P$, that is, $P=n\gcd(P,M)$. Put $m=\gcd(P,M)$ and $M=tm$. From $m=\gcd(nm,tm)=m\gcd(n,t)$ we get $\gcd(t,n)=1$. As $nm$ is a period and $ut\equiv1\pmod n$, $\kappa^us=\sigma^{uM}s=\sigma^{utm}s=\sigma^ms$.

Conversely, $\sigma^{nm}s=\kappa^{un}s=s$, so $P\mid nm$. As $nm$ consecutive readings are different, $P=nm$. Finally $\sigma^{tm}s=\kappa^{tu}s=\kappa s$. ∎

So Theorem 1(1) is equivalent to a statement without $M$:

> $(\ast)$ For every unit $u$ of $\mathbb Z/n$ there is a sequence with $\sigma^ms=\kappa^us$ and $nm$ different readings $w_0,\dots,w_{nm-1}$ if and only if $1\le m\le R_j$.

Theorem 1(2) follows from Theorem 1(1), because all $m$ there are at most $R_j$, and $m=R_j$ occurs if and only if $R_j\mid M$ and $\gcd(M/R_j,n)=1$.

**The case $j=1$.** Let $s$ be a sequence as in $(\ast)$. If $s_i$ and $s_k$ with $0\le i,k < m$ lie in the same cycle of $\kappa$, then $s_k=\kappa^{uc}(s_i)=s_{i+cm}$ for some $c$ with $0\le c < n$, because $u$ is a unit. So $k\equiv i+cm\pmod{nm}$ and $k=i$. Hence $s_0,\dots,s_{m-1}$ lie in different cycles, and $m\le r$. Conversely, take $m\le r$ letters from different cycles and extend them by $s_{i+m}=\kappa^u(s_i)$. The $nm$ letters $\kappa^{uc}(s_i)$ with $0\le i < m$, $0\le c < n$ are different. This proves $(\ast)$ for $j=1$.

For $m=r$ there are $r! n^r$ choices of $(s_0,\dots,s_{r-1})$. Each orbit contains $nr$ states. So there are $(r-1)! n^{r-1}$ orbits, as Theorem 1(3) says for $j=1$. From now on $j\ge2$.

## 4. The quotient graph

Write $A=\mathbb Z/n\times\lbrace1,\dots,r\rbrace$ with $\kappa(x,b)=(x+1,b)$, and call $\varphi(x,b)=x$ the *phase* of the letter $(x,b)$. The powers of $\kappa$ act freely on the words of positive length: $\kappa^iw=w$ only if $n\mid i$. Let $[w]$ be the class $\lbrace\kappa^iw\rbrace$ of $w$. It has $n$ elements.

$Q_j$ is the directed graph, with loops and parallel edges allowed, whose vertices are the classes $[v]$ with $v\in A^{j-1}$ and whose edges are the classes $[w]$ with $w\in A^j$. The edge $[w]$ goes from $[w_1\cdots w_{j-1}]$ to $[w_2\cdots w_j]$. Its *label* is $\delta([w])=\varphi(w_2)-\varphi(w_1)\in\mathbb Z/n$. It does not depend on the representative. The *holonomy* of a set or of a trail of edges is the sum of its labels.

$Q_j$ has $V=q^{j-1}/n$ vertices and $q^j/n$ edges. Every vertex $[v]$ has out-degree $q$: the edges $[vx]$ with $x\in A$ are different, because $\kappa^i(vx)=vy$ gives $\kappa^iv=v$ and so $n\mid i$. In the same way every in-degree is $q$. $Q_j$ is connected, because appending the letters of a word $x\in A^{j-1}$ leads from any vertex to $[x]$.

A *closed trail* is a cyclic sequence of different edges in which each edge starts where the preceding one ends. Closed trails that differ by a rotation are the same.

**Lemma 2.** Let $u$ be a unit of $\mathbb Z/n$. The map $s\mapsto([w_0],\dots,[w_{m-1}])$ is a bijection from the shift orbits of the sequences $s$ with $\sigma^ms=\kappa^us$ and different readings $w_0,\dots,w_{nm-1}$ to the closed trails of $Q_j$ with $m$ edges and holonomy $u$.

*Proof.* Let $s$ be given. The edge $[w_{i+1}]$ starts where $[w_i]$ ends, and $[w_{i+m}]=[\kappa^uw_i]=[w_i]$. If $[w_i]=[w_k]$ with $0\le i,k < m$, then $w_k=\kappa^{uc}w_i=w_{i+cm}$ for some $c$ with $0\le c < n$, so $k\equiv i+cm\pmod{nm}$ and $k=i$. So this is a closed trail. Since $\delta([w_i])=\varphi(s_{i+1})-\varphi(s_i)$, its holonomy telescopes to $\varphi(s_m)-\varphi(s_0)=u$. A shift of $s$ rotates the trail.

Conversely let $e_0,\dots,e_{m-1}$ be a closed trail with holonomy $u$, continued to all $i\in\mathbb Z$ with period $m$. Choose $w_0\in e_0$. If $w_i=(x_1,\dots,x_j)\in e_i$ is known, there is exactly one word in $e_{i+1}$ that begins with $x_2\cdots x_j$, because $[x_2\cdots x_j]$ is the start of $e_{i+1}$ and the action on $A^{j-1}$ is free. Call it $w_{i+1}$. In the same way one goes backwards. Let $s_i$ be the first letter of $w_i$. For $k\ge2$ the $k$-th letter of $w_i$ is the $(k-1)$-st letter of $w_{i+1}$, so $w_i=(s_i,\dots,s_{i+j-1})$. As $w_m\in e_0$, we have $w_m=\kappa^cw_0$ for some $c$, and by uniqueness $w_{i+m}=\kappa^cw_i$ for all $i$. The telescoping sum gives $c=u$. So $\sigma^ms=\kappa^us$. The words $w_{i+am}=\kappa^{ua}w_i$ with $0\le i < m$ and $0\le a < n$ are different, because the classes $e_i$ are different, $u$ is a unit and the action is free. Another first word $\kappa^cw_0$ gives the sequence $\kappa^cs=\sigma^{c'm}s$ with $c'\equiv cu^{-1}$, which lies in the same shift orbit. So the trail determines the orbit. ∎

A set $Y$ of edges is *balanced* if every vertex is the end of as many edges of $Y$ as it is the start of. It is *connected* if it is not empty and its edges with their end points form a connected graph, directions ignored. By Euler's theorem the balanced connected sets are exactly the edge sets of closed trails.

**Lemma 3 (the full set).** The set of all edges of $Q_j$ has holonomy $D_j$. This is a unit of $\mathbb Z/n$ if and only if $n=2$, $j=2$ and $r$ is odd.

*Proof.* Among the $q^j$ words each value of $\varphi(w_2)-\varphi(w_1)$ is taken equally often. So each label belongs to $q^j/n^2=r^2q^{j-2}$ edges, and the holonomy is $r^2q^{j-2}\cdot n(n-1)/2$ modulo $n$. If $n$ is odd, $n$ divides $n(n-1)/2$, and the holonomy is 0. If $n$ is even, then $n(n-1)/2\equiv n/2\pmod n$, because $n-1$ is odd. So the holonomy is $n/2$ if $r^2q^{j-2}$ is odd and 0 if it is even. As $q$ is even, $r^2q^{j-2}$ is odd if and only if $j=2$ and $r$ is odd. The element 0 is not a unit, since $n\ge2$. For even $n$ we have $\gcd(n/2,n)=n/2$, so $n/2$ is a unit only for $n=2$. ∎

**Upper bound, and reduction to Theorem 2.** By Lemma 2 a clock with $nm$ ticks gives a closed trail with $m$ edges whose holonomy is a unit. So $m\le q^j/n$, and $m=q^j/n$ is possible only if $D_j$ is a unit. Hence $m\le R_j$. If $D_j$ is a unit, then $n=2$, the only unit is $u=1=D_j$, and an Eulerian circuit of $Q_j$ gives $m=q^j/n=R_j$. The remaining $m$, $1\le m\le q^j/n-1$, are supplied by Theorem 2 with $h=u$. Its exceptions do no harm, because $h=0$ is not a unit. So $(\ast)$, and with it Theorem 1(1) and (2), follows from Theorem 2.

## 5. Edge sets in a line digraph

For a finite directed graph $H$ let $L(H)$ be its *line digraph*. The vertices of $L(H)$ are the edges of $H$, and there is one edge $(e,e')$ from $e$ to $e'$ whenever $e$ ends where $e'$ starts.

**Lemma 4.** For $j\ge3$, $Q_j=L(Q_{j-1})$, and the edge $(e,e')$ has the label $\delta(e)$.

*Proof.* The vertices of $Q_j$ are the edges of $Q_{j-1}$. An edge $[w]$ of $Q_j$ goes from $e=[w_1\cdots w_{j-1}]$ to $e'=[w_2\cdots w_j]$, and in $Q_{j-1}$ the edge $e$ ends at $[w_2\cdots w_{j-1}]$, where $e'$ starts. Conversely let $e=[x]$ end where $e'$ starts. As $j-2\ge1$, $e'$ has exactly one representative $y$ with $y_1\cdots y_{j-2}=x_2\cdots x_{j-1}$. So $[x_1y]$ is the only edge from $e$ to $e'$. As $j-1\ge2$, $\delta([w])=\varphi(w_2)-\varphi(w_1)=\delta(e)$. ∎

In the rest of this section $H$ is a finite connected directed graph with in-degree and out-degree $d\ge2$ at every vertex, with $N$ edges and with labels $\delta(e)\in\mathbb Z/n$. $D$ is the sum of all labels of $H$, and the edge $(e,e')$ of $L(H)$ has the label $\delta(e)$. For a vertex $v$ of $H$ let $\mathrm{In}(v)$ and $\mathrm{Out}(v)$ be the sets of the $d$ edges that end and start at $v$. A loop at $v$ lies in both. The *block* $B_v$ is the set of the $d^2$ edges $(e,e')$ of $L(H)$ with $e\in\mathrm{In}(v)$ and $e'\in\mathrm{Out}(v)$. The blocks partition the edges of $L(H)$. A vertex $e$ of $L(H)$ has all its outgoing edges in the block of the end of $e$, and all its incoming edges in the block of the start of $e$.

**Lemma 5 (prescribed degrees).** Let $g$ be a function from the edges of $H$ to $\lbrace0,1,\dots,d\rbrace$, not identically 0, such that

- (i) for every vertex $v$ there is a set of pairs in $\mathrm{In}(v)\times\mathrm{Out}(v)$ in which every $e\in\mathrm{In}(v)$ occurs $g(e)$ times as first member and every $e'\in\mathrm{Out}(v)$ occurs $g(e')$ times as second member;
- (ii) the edges of $H$ with $g(e)>0$ form a connected graph.

Then $L(H)$ has a balanced connected set of edges in which every vertex $e$ has in-degree and out-degree $g(e)$. It has $\sum_eg(e)$ edges and holonomy $\sum_eg(e)\delta(e)$.

*Proof.* The union of the sets in (i) is a set of edges of $L(H)$ with the prescribed degrees. Among all sets with these degrees let $Y$ be one with the least number of components. Suppose that some block $B_v$ contains edges $(e_1,e_1')$ and $(e_2,e_2')$ of $Y$ from different components $K_1$ and $K_2$. The edges $(e_1,e_2')$ and $(e_2,e_1')$ also belong to $B_v$. They are not in $Y$, because they would join $K_1$ and $K_2$. Replace the first two edges by these two. No degree changes. $K_1$ is balanced and connected, so it has an Eulerian circuit. Without $(e_1,e_1')$ this is a trail from $e_1'$ to $e_1$ through all vertices of $K_1$ (it may consist of one vertex). In the same way $K_2$ without $(e_2,e_2')$ is a trail from $e_2'$ to $e_2$. The two new edges link these trails to one closed trail. So the number of components has dropped, a contradiction.

Hence all edges of $Y$ in one block lie in one component. Let $e$ be an edge of $H$ with $g(e)>0$. If $e$ ends at $v$, its $g(e)$ outgoing edges in $Y$ lie in $B_v$. If $e$ starts at $v$, its $g(e)$ incoming edges in $Y$ lie in $B_v$. So all edges of $H$ with $g>0$ that are incident with $v$ lie, as vertices of $L(H)$, in one component of $Y$. By (ii) $Y$ is connected. The last sentence of the lemma holds because each $e$ starts $g(e)$ edges of $Y$, and these have the label $\delta(e)$. ∎

**Lemma 6 (two patterns for condition (i)).** Let $g$ be balanced, that is, $\sum_{\mathrm{In}(v)}g=\sum_{\mathrm{Out}(v)}g$ for every $v$. Condition (i) holds at $v$ in each of these cases.

- (P1) There is an integer $k$, $0\le k\le d-1$, such that $g$ takes only the values $k$ and $k+1$ on $\mathrm{In}(v)\cup\mathrm{Out}(v)$.
- (P2) $d\ge3$, there is an integer $k$, $1\le k\le d-1$, and there are two loops $\lambda\ne\nu$ at $v$ with $g(\lambda)=k+1$, $g(\nu)=k-1$ and $g=k$ on the other edges in $\mathrm{In}(v)\cup\mathrm{Out}(v)$.

*Proof.* (P1) If $a$ members of $\mathrm{In}(v)$ and $a'$ members of $\mathrm{Out}(v)$ have the value $k+1$, the two sums are $dk+a$ and $dk+a'$, so $a=a'$. Number $\mathrm{In}(v)$ and $\mathrm{Out}(v)$ separately by $\mathbb Z/d$ so that in both sets the members with the value $k+1$ get the numbers $0,\dots,a-1$. Take the pairs $(x,x+i)$ with $x\in\mathbb Z/d$, $1\le i\le k$, and the pairs $(x,x)$ with $0\le x < a$. They are different because $k\le d-1$, and every member occurs as often as required.

(P2) Number $\mathrm{In}(v)$ by $\mathbb Z/d$ so that $\lambda$ gets 0 and $\nu$ gets 1. Number $\mathrm{Out}(v)$ so that $\lambda$ gets 1 and $\nu$ gets 2. Start with the pairs $(x,x+i)$, $x\in\mathbb Z/d$, $0\le i\le k-1$. Every number occurs $k$ times on each side. Replace $(1,k)$ by $(0,k)$. The first pair is present. The second is not, since 0 is paired with $0,\dots,k-1$ and $k\le d-1$. Then replace $(2,2)$ by $(2,1)$. The first pair is present, and the first step did not touch it, because $2\ne0,1$ in $\mathbb Z/d$. The second is not present, because 2 is paired with $2,\dots,k+1$ and $k\le d-1$. Now, as first member, 0 occurs $k+1$ times and 1 occurs $k-1$ times. As second member, 1 occurs $k+1$ times and 2 occurs $k-1$ times. All other numbers occur $k$ times. ∎

**Corollary 7.** Let $1\le k\le d-1$. For a set $T$ of edges let $1_T$ be its indicator function.

- (a) For every balanced set $T$ of edges of $H$, which may be empty and need not be connected, $L(H)$ has a balanced connected set with $kN+\lvert T\rvert$ edges and holonomy $kD+\delta(T)$.
- (b) Let $\lambda\ne\nu$ be loops of $H$, and let $d\ge3$ or let $\lambda$ and $\nu$ sit at different vertices. Then $L(H)$ has a balanced connected set with $kN$ edges and holonomy $kD+\delta(\lambda)-\delta(\nu)$.

*Proof.* (a) Take $g=k+1_T$. It is balanced and positive everywhere, and (P1) applies at every vertex.

(b) Take $g=k+1_{\lbrace\lambda\rbrace}-1_{\lbrace\nu\rbrace}$. It is balanced because a loop counts equally on both sides, and its values lie between 0 and $d$. If the loops sit at the same vertex, use (P2) there. If they sit at different vertices, use (P1) with $k$ at the vertex of $\lambda$ and (P1) with $k-1$ at the vertex of $\nu$. At all other vertices $g=k$. Condition (ii) is clear for $k\ge2$, because then $g$ is positive. For $k=1$ only $\nu$ has the value 0. Taking a loop away does not disconnect $H$, and every vertex keeps an edge, since $d\ge2$. ∎

## 6. Proof of Theorem 2, except for even holonomy over two letters

Section 4 gives the number of edges, and Lemma 3 gives the holonomy of the full set, which is balanced and connected. For $1\le m\le q^j/n-1$ we use induction on $j$. For $j=2$ all $q$ and $h$ are treated. For $j\ge3$ we assume in this section that $q\ge3$ or $h\ne0$. Section 7 treats $q=2$, $h=0$, $j\ge3$.

**The case $j=2$.** The vertices of $Q_2$ are the $r$ cycles of $\kappa$. For every ordered pair of vertices there are $n$ parallel edges, one for each label. Number the vertices by $\mathbb Z/r$.

*For $1\le c\le r^2$ there is a balanced connected set $T_c$ of $c$ ordered pairs of vertices.* For $c\le r$ take a directed cycle through $c$ vertices (a loop if $c=1$). For $c>r$ write $c=k'r+a$ with $1\le k'\le r-1$ and $1\le a\le r$. Take the pairs $(x,x+i)$ with $1\le i\le k'$ and $a$ of the pairs $(x,x)$. The pairs $(x,x+1)$ connect all vertices.

Let $1\le m\le nr^2-1$ and write $m=kr^2+c$ with $0\le k\le n-1$ and $1\le c\le r^2$. Put $\mu=k+1$ on $T_c$ and $\mu=k$ on the other ordered pairs. For every pair $(b,b')$ choose any $\mu(b,b')$ of the $n$ edges from $b$ to $b'$. The chosen set has $m$ edges and is balanced. It is connected, because it lies over $T_c$ if $k=0$ and over all pairs if $k\ge1$.

There is a pair with $0 < \mu < n$. If $k=0$, every pair in $T_c$ has $\mu=1 < n$. If $k\ge1$ and $T_c$ does not contain all pairs, a pair outside $T_c$ has $\mu=k\le n-1$. If $T_c$ contains all pairs, then $c=r^2$, so $k\le n-2$ because $m\le nr^2-1$, and $\mu=k+1\le n-1$. Over this pair any set $S\subset\mathbb Z/n$ of $\mu$ labels can be used. As $\emptyset\ne S\ne\mathbb Z/n$, there is an $x\in S$ with $x+1\notin S$. Replacing $x$ by $x+1$ raises the holonomy by 1. After at most $n-1$ such steps the holonomy is $h$.

**The case $j\ge3$.** Assume the statement for $j-1$. Let $H=Q_{j-1}$, $d=q$, $N=q^{j-1}/n$ and $D=D_{j-1}$. By Section 4 $H$ is connected with all degrees $q$, and $Q_j=L(H)$ by Lemma 4. Let $1\le m\le qN-1$ and $h\in\mathbb Z/n$.

*(1) $m\le N-1$.* By induction $H$ has a closed trail $e_0,\dots,e_{m-1}$ with holonomy $h$. The edges $(e_i,e_{i+1})$, with $e_m=e_0$, form a closed trail of $L(H)$ with $m$ edges and holonomy $\sum\delta(e_i)=h$.

*(2) $m=kN+c$ with $1\le k\le q-1$ and $1\le c\le N-1$.* Use Corollary 7(a) with the edge set $T$ of a closed trail of $H$ with $c$ edges and holonomy $h-kD$. It exists by induction if $q\ge3$. If $q=2$, then $n=2$, $r=1$, $k=1$ and $h=1$. For $j=3$ the case $j=2$ provides every holonomy. For $j\ge4$ we have $D=0$, so holonomy 1 is needed, and it exists by induction.

*(3) $m=kN$ with $1\le k\le q-1$.* If $h=kD$, use Corollary 7(a) with $T=\emptyset$. Otherwise let $c=h-kD\ne0$. Fix a letter $a$ and let

$$
\lambda=[a,\kappa^ca,\kappa^{2c}a,\dots],\qquad \nu=[a,a,a,\dots]\qquad(j-1\text{ letters}).
$$

These are loops of $H$ with labels $c$ and 0. They sit at the vertices $[a,\kappa^ca,\dots]$ and $[a,a,\dots]$ with $j-2$ letters. If $j\ge4$, these vertices are different, since $c\ne0$. If $j=3$, both loops sit at $[a]$, and Corollary 7(b) still applies if $q\ge3$. For $j=3$ and $q=2$ we have $k=1$, $D=D_2=1$ and $h=1=kD$, so this case does not occur. Corollary 7(b) gives $kN$ edges and holonomy $kD+c=h$.

Every $m$ with $1\le m\le qN-1$ is of one of these forms. ∎

*This proves Theorem 1(1) and (2).*

**Remark (no twist).** For $n=1$, $\kappa=1$ and all labels 0 the same argument gives closed trails of every length $1\le m\le q^j$ in the de Bruijn graph with vertices $A^{j-1}$, $q\ge2$. For $j=2$ take the sets $T_c$ with $r=q$. For $j\ge3$ use (1) for $m\le N$ and (2) with $1\le c\le N$. This is Lempel's theorem on closed sequences.

## 7. The binary case with even holonomy

This section completes Theorem 2. Clocks do not need it. Let $q=n=2$, $r=1$ and $j\ge3$. A class $[w]$ is determined by the $j-1$ differences $\varphi(w_{i+1})-\varphi(w_i)$. In these coordinates $Q_j$ is a binary de Bruijn graph: its edges are the binary words of length $j-1$, its vertices the binary words of length $j-2$, and the label of an edge is its first letter. There are $2^{j-1}$ edges, and $D_j=0$.

*The exceptions.* There are no parallel edges, so a balanced set of two edges consists of two loops or of a cycle of length 2. The only loops are $0\cdots0$ and $1\cdots1$. A cycle of length 2 belongs to a sequence of period 2, so its edges are $0101\cdots$ and $1010\cdots$. In both cases the holonomy is $0+1=1$. So $(m,h)=(2,0)$ is impossible. The complement of a balanced set of $2^{j-1}-2$ edges is a balanced set of two edges. So its holonomy is $D_j-1=1$, and $(2^{j-1}-2,0)$ is impossible.

*All other $m$ with $1\le m\le2^{j-1}-1$ occur with $h=0$.* For $j=3$ these are $m=1$ with the edge $00$, and $m=3$ with the edges $01,11,10$. Let $j\ge4$ and assume the statement for $j-1$. Put $H=Q_{j-1}$ and $N=2^{j-2}$. Then $D=D_{j-1}=0$ and $d=2$. For $m\le N-1$ with $m\ne2,N-2$ use step (1) of Section 6. For $m=N$ use Corollary 7(a) with $k=1$ and $T=\emptyset$. For $m=N+c$ with $1\le c\le N-1$ and $c\ne2,N-2$ use it with $k=1$ and a closed trail $T$ of $H$ with $c$ edges and holonomy 0. The value $c=N-2$ gives the excluded $m=2^{j-1}-2$. There remain $m=N-2$ and $m=N+2$. If $j=4$, they are 2 and $6=2^{j-1}-2$, both excluded.

Let $j\ge5$ and $\ell=j-3\ge2$. The edges of $H$ are the words of length $\ell+1$, its vertices those of length $\ell$. Let $\lambda=1^{\ell+1}$ and $\nu=0^{\ell+1}$, and let $\tau,\tau'$ be the two alternating words of length $\ell+1$. Then $\lambda$ and $\nu$ are loops at $1^\ell$ and $0^\ell$, and $\tau,\tau'$ form a cycle through the two alternating words of length $\ell$. As $\ell\ge2$, these four vertices are different. We have $\delta(\lambda)=1$, $\delta(\nu)=0$ and $\delta(\tau)+\delta(\tau')=1$. In the following two functions $g$ write $1_e$ for the indicator function of the edge $e$.

- $m=N+2$: $g=1+1_\tau+1_{\tau'}+1_\lambda-1_\nu$. It is balanced, and (P1) holds at every vertex, with the values 1 and 2 except at $0^\ell$, where they are 0 and 1. Only the loop $\nu$ has the value 0, so (ii) holds. There are $N+2$ edges, and the holonomy is $D+1+1-0=0$.
- $m=N-2$: $g=1-1_\tau-1_{\tau'}-1_\nu+1_\lambda$. It is balanced, and (P1) holds, with the values 1 and 2 at $1^\ell$ and 0 and 1 at the other vertices. There are $N-2$ edges, and the holonomy is $D-1-0+1=0$. For (ii) we show that every vertex $v$ is joined to $1^\ell$ by edges other than $\tau,\tau',\nu$. If $v$ is not an alternating word that ends in 0, append 1 again and again. The first edge $v1$ is not alternating, the later ones end in 11, and none is $0^{\ell+1}$. If $v$ is alternating and ends in 0, first use the edge $v0$. It ends in 00 and contains a 1, so it is none of the three. It leads to a word that ends in 00, and this is covered by the first case.

Lemma 5 gives the required closed trails, and the proof of Theorem 2 is complete. ∎

**Corollary 8 (binary sequences by parity).** Let $k\ge2$. A cyclic binary sequence of length $m$ whose $m$ windows of length $k$ are different exists

- with an even number of ones if and only if $1\le m\le2^k$ and $m\ne2,2^k-2$;
- with an odd number of ones if and only if $1\le m\le2^k-1$.

*Proof.* Put $j=k+1\ge3$. Such a sequence is a closed trail of $Q_j$ in the coordinates above, and the parity of the number of ones is its holonomy. For $m\le2^k-1$ this is Theorem 2. For $m=2^k$ the trail uses all edges, and its holonomy is $D_j=0$. ∎

For example, with $k=3$ there is no such sequence of length 6 with an even number of ones, but $000111$ has length 6 and an odd number.

## 8. The number of longest clocks and the missed words

Let $j\ge2$, $M=tR_j$ with $\gcd(t,n)=1$, and $u=t^{-1}$. By Lemma 1 the clocks with $nR_j$ ticks on this ring are the shift orbits of the sequences with $\sigma^{R_j}s=\kappa^us$ and $nR_j$ different readings. By Lemma 2 they correspond one-to-one to the closed trails of $Q_j$ with $R_j$ edges and holonomy $u$.

**The number of Eulerian circuits of $Q_j$.** Let $B$ be the adjacency matrix of $Q_j$. It has $V=q^{j-1}/n$ rows. A walk with $j-1$ edges from $[v]$ corresponds to a word $x\in A^{j-1}$ of appended letters, and it ends at $[x]$. So there are exactly $n$ such walks from any vertex to any vertex, and $B^{j-1}=nJ$ with the all-one matrix $J$. The eigenvalues of $nJ$ are $nV=q^{j-1}$ once and 0 with multiplicity $V-1$. The all-one vector is an eigenvector of $B$ for $q$. So $B$ has the eigenvalue $q$ once and 0 with multiplicity $V-1$, and $q-B$ has the eigenvalues 0 once and $q$ with multiplicity $V-1$.

By the matrix-tree theorem for directed graphs the principal minor of $q-B$ without the row and column of $v$ is the number of spanning trees directed towards $v$. All row sums and column sums of $q-B$ are 0, so these minors are equal, say to $\theta$. Their sum is the elementary symmetric function of degree $V-1$ of the eigenvalues, so $V\theta=q^{V-1}$. By the BEST theorem the number of Eulerian circuits is

$$
\varepsilon=\theta((q-1)!)^V=\frac{(q!)^V}{qV}=\frac{n(q!)^{q^{j-1}/n}}{q^j}.
$$

**The case $n=2$, $j=2$, $r$ odd.** Here $R_j=q^j/n$ and $u=1=D_j$, so all $\varepsilon=2(q!)^{q/2}/q^2$ Eulerian circuits count.

**The other cases.** Now $R_j=q^j/n-1$. The trail uses all edges but one, say $e$. The full set is balanced, so the rest is balanced if and only if $e$ is a loop. If $[w]$ is a loop, then $(w_2,\dots,w_j)=\kappa^c(w_1,\dots,w_{j-1})$ for exactly one $c\in\mathbb Z/n$, so $w=(a,\kappa^ca,\dots,\kappa^{(j-1)c}a)$ and $\delta([w])=c$. For each $c$ there are exactly $r$ such loops, one for each cycle of $\kappa$. The holonomy of the rest is $D_j-c$, so the condition is $c=D_j-u$. The readings of the clock are all words in the classes of the trail, so it misses exactly the $n$ words of the class $e$.

Conversely let $e$ be one of these $r$ loops. The rest is balanced, and it is connected and contains all vertices, because $e$ is a loop and all degrees are at least $q-1\ge1$. Removing a loop does not change the spanning trees, and it lowers one degree from $q$ to $q-1$. So by the BEST theorem the number of closed trails through exactly these edges is $\theta((q-1)!)^{V-1}(q-2)!=\varepsilon/(q-1)$, the same number for each of the $r$ loops. This proves Theorem 1(4). In total there are

$$
\frac{r\varepsilon}{q-1}=\frac qn\cdot\frac{n(q!)^V}{q^j(q-1)}=\frac{(q!)^{q^{j-1}/n}}{q^{j-1}(q-1)}
$$

longest clocks. This proves Theorem 1(3). ∎

For $q=2$ and $j\ge3$ the number is $2^{2^{j-2}-(j-1)}$, which is the number of binary de Bruijn sequences of order $j-1$. In the coordinates of Section 7 the reason is visible: a longest clock is a binary de Bruijn sequence of order $j-1$ from whose block of $j-1$ ones a single 1 has been removed.

## 9. Examples

- $q=2$, $j=3$: the only longest clock is $000111$, 6 ticks, first on the ring $M=3$. It misses $010$ and $101$.
- $q=4$, $n=2$, $j=2$: the maximum is 14 ticks, first at $M=7$, with 48 clocks. Each misses $a\kappa(a)$ and $\kappa(a)a$ for one pair $\lbrace a,\kappa(a)\rbrace$.
- $q=6$, $n=2$, $j=2$: the maximum is 36 ticks, so all pairs are read, first at $M=18$, with $2(6!)^3/36=20736000$ clocks.
- $q=64$, $n=2$: this is the alphabet of Section 38.56 with an involution that fixes nothing. The maximum is 64 ticks for one shell, first at $M=32$, and 4094 ticks for two shells, first at $M=2047$. The involution $\kappa_6$ of the book fixes 8 letters, and its limits are 56 and 4032 ticks.
- $n\ge3$: the maximum for $j\ge2$ is always $q^j-n$. For $q=n=3$ and $j=2$ it is 6 ticks, first at $M=2$, with one clock on each ring $M=2t$, $3\nmid t$. For $\kappa(x)=x+1$ this clock is $001122$ if $t\equiv1$ and $002211$ if $t\equiv2\pmod 3$. The first one misses $02,10,21$.
- *Rings without a clock.* Let $M_n$ be the product of the powers $p^{v_p(M)}$ over the primes $p$ that divide $n$, where $v_p(M)$ is the exponent of $p$ in $M$. The numbers $m\mid M$ with $\gcd(M/m,n)=1$ are the divisors of $M$ that $M_n$ divides. So the ring of length $M$ carries a clock if and only if $M_n\le R_j$.

**All involutions in one formula.** For an involution with $f\ge1$ fixed letters the longest moving clock has $q^j-f^j$ ticks. This is Theorem A of [the note on clock periods](twisted-ring-clock-periods.md) and is not proved again here. Together with Theorem 1 it says: for every involution $\kappa\ne1$ with $0\le f < q$ fixed letters the longest clock that contains a letter moved by $\kappa$ has

$$
q^j-f^j-2\eta\quad\text{ticks,}
$$

where $\eta=1$ if $f=0$, $j\ge2$ and $(q/2)^2q^{j-2}$ is even, and $\eta=0$ otherwise. This is the limit that Section 38.56.2 leaves to be computed.

These are statements about finite sequences. They say nothing about time in physical systems.

## 10. Literature and what is new

**The neighbouring note.** [twisted-ring-clock-periods.md](twisted-ring-clock-periods.md) proves the following for the permutations treated here.

- Its Theorem A and Section 7 contain Theorem 1(1) and (2) for $n=2$. Section 7 there also proves the part of Theorem 2 with $n=2$ and $h=1$, and the case $n=j=2$ for both values of $h$. The labels and the exchange of the loops $\lambda$ and $\nu$ in Section 6 come from there.
- Its Theorem B contains the counts of Theorem 1(3) for $n=2$ in the cases where all $q^j$ words are read, that is, for $j=1$ and for $j=2$ with $r$ odd.
- Its Theorem C contains Theorem 1(2) for every $n$. It determines the longest clock of every permutation that has a cycle of full length. Its proof contains Lemma 3 and builds a longest clock by leaving out one loop, as in Section 8.

Relative to that note the following is new: all periods for $n\ge3$ (Theorem 1(1)), the complete list of lengths and holonomies for every $n$, with its binary exceptions (Theorem 2 and Corollary 8), and the count and the missed words when the maximum is $q^j-n$ (Theorem 1(3) and (4)). The proof by line digraphs in Sections 5 and 6 replaces a construction with matchings and several cases.

**Classical results used or recovered.**

- T. van Aardenne-Ehrenfest and N. G. de Bruijn, *Circuits and trees in oriented linear graphs*, Simon Stevin 28 (1951), 203–217. The BEST theorem on the number of Eulerian circuits, used in Section 8.
- W. T. Tutte, *The dissection of equilateral triangles into equilateral triangles*, Proc. Cambridge Philos. Soc. 44 (1948), 463–482, [doi:10.1017/S030500410002449X](https://doi.org/10.1017/S030500410002449X). The matrix-tree theorem for directed graphs, used in Section 8.
- R. P. Stanley, *Algebraic Combinatorics*, 2nd ed., Springer 2018, [doi:10.1007/978-3-319-77173-1](https://doi.org/10.1007/978-3-319-77173-1), Chapter 10. The number of de Bruijn sequences from the eigenvalues of a power of the adjacency matrix. Section 8 uses the same argument for $Q_j$.
- A. Lempel, *m-ary closed sequences*, J. Combin. Theory Ser. A 10 (1971), 253–258, [doi:10.1016/0097-3165(71)90029-X](https://doi.org/10.1016/0097-3165(71)90029-X). The case $\kappa=1$, see the remark in Section 6.
- M. Imori, M. Matsumoto and H. Yamada, *The line digraph of a regular and pancircular digraph is also regular and pancircular*, Graphs and Combinatorics 4 (1988), 235–239, [doi:10.1007/BF01864164](https://doi.org/10.1007/BF01864164). A digraph is called pancircular there if it contains circuits of every length up to the number of its edges. This is the step from $Q_{j-1}$ to $Q_j$ in Section 6 without labels. We know the paper only through its title and its summary in zbMATH (Zbl 0658.05032). The holonomy is not part of that statement, and the exceptions of Theorem 2 show that it cannot always be prescribed.
- A. Lempel, *On a homomorphism of the de Bruijn graph and its applications to the design of feedback shift registers*, IEEE Trans. Comput. C-19 (1970), 1204–1209, [doi:10.1109/T-C.1970.222859](https://doi.org/10.1109/T-C.1970.222859). The map to differences used in Section 7. A. Alhakim and M. Akinwande, *De Bruijn graph homomorphisms and recursive De Bruijn sequences*, [arXiv:0812.4012](https://arxiv.org/abs/0812.4012), Fact 2.2, recall that a cycle of length $m$ with an odd number of ones is the image of a self-dual cycle of length $2m$. For $q=n=2$ and $j\ge3$ this turns Theorem 1 into the odd half of Corollary 8, and the binary maximum $2^j-2$ is an easy consequence.
- J. L. Gross, *Voltage graphs*, Discrete Math. 9 (1974), 239–246, [doi:10.1016/0012-365X(74)90006-5](https://doi.org/10.1016/0012-365X(74)90006-5). Labels in a group that describe a covering graph. $Q_j$ with its labels is of this kind, and Lemma 2 is the usual lifting of closed walks.

**Related work.** T. Etzion, *Self-dual sequences*, J. Combin. Theory Ser. A 44 (1987), 288–298, [doi:10.1016/0097-3165(87)90035-5](https://doi.org/10.1016/0097-3165(87)90035-5), treats binary sequences that are a shift of their complement. These are the orbits for $q=n=2$. The text was not available to us, and it may contain the binary maximum or the binary count. T. Etzion, *Binary and non-binary self-dual sequences and maximum period single-track Gray codes*, 2026 IEEE International Symposium on Information Theory, [doi:10.1109/ISIT62367.2026.11654170](https://doi.org/10.1109/ISIT62367.2026.11654170), [arXiv:2512.09655](https://arxiv.org/abs/2512.09655), defines self-dual sequences over larger alphabets by adding a nonzero constant to every letter. Such a map has equal cycles, so these are orbits in the sense of this note. The paper counts and constructs them by period. We found no statement there about sequences with different windows.

We did not find Theorem 2, or Theorem 1 for $n\ge3$, in the literature. The search was limited, and no priority is claimed.

**Not treated here.** Permutations whose cycles have different lengths are outside this note. For those with a cycle of full length the neighbouring note gives the maximum. The full list of periods is proved only in two cases, for involutions there and for equal cycles here. Without a cycle of full length we do not know even the maximum. The number of clocks shorter than the maximum is not determined here for $j\ge2$ either. Nothing in this note is formalized in Lean.

## 11. Finite checks

The proofs do not use a computer. The program tests the statements on finite ranges. In part 1 it uses only the definition of a clock, and the cycles of $\kappa$ are scattered over the alphabet by a fixed shuffle. All arithmetic is exact. The program needs only the Python standard library and reads no files. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch38-structure-theorems/equal-cycle-twisted-clocks.py
```

It prints one line per check and ends with `158 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 7 seconds of processor time.

| Statement | Range checked |
| --- | --- |
| Lemma 1, Theorem 1 | All states of all rings for $(q,n)=(2,2)$ with $M\le16$, $j\le5$; $(4,2)$ with $M\le8$, $j\le3$; $(3,3)$ with $M\le10$, $j\le3$; $(4,4)$ with $M\le9$, $j\le3$; and with $j\le2$ for $(6,2)$, $(6,3)$, $(6,6)$, $(7,7)$ with $M\le6$, $(8,2)$, $(8,4)$ with $M\le5$, $(9,3)$, $(10,5)$ with $M\le4$, $(5,5)$ with $M\le8$. The set of periods, the number of longest clocks on 66 admissible pairs (ring, $j$), and the missed words of every longest clock with $j\ge2$ for the seven alphabets $(2,2)$, $(4,2)$, $(3,3)$, $(4,4)$, $(5,5)$, $(6,6)$ and $(7,7)$ |
| Theorem 2 | Every pair (length, holonomy) by complete search over all edge sets in 14 cases with at most 18 edges, among them $q=2$ with $j\le5$ |
| Theorem 2 and $(\ast)$ by the construction of Sections 5 to 7 | A trail for every length below $q^j/n$ and every holonomy that is not excluded, in 31 cases, among them $(q,n)=(2,2)$ with $j\le8$, $(4,2)$ and $(4,4)$ with $j\le4$, $(6,2)$, $(8,2)$, $(6,3)$, $(5,5)$, $(6,6)$ with $j\le3$. If the holonomy is a unit, the clock is tested from the definition. Nine clocks for $q=64$, $n=2$, $j=2$ with up to 4094 ticks |
| Lemmas 3, 4, 6 and the walks and loops of Section 8 | Eight alphabets with $j\le3$ to 6. The patterns (P1) for $d\le9$ and (P2) for $d\le12$ |
| Theorem 1(3) | Eulerian circuits counted by backtracking in 10 cases, for every unit. Spanning trees by exact determinants in 16 cases up to $(q,n,j)=(64,2,2)$, where the count of longest clocks has 2848 digits |
| Corollary 8 | All cyclic binary sequences with windows of length 2, 3 and 4 |
| Sections 9 and 10 | The quoted examples. The criterion for rings without a clock for $M < 400$ and seven pairs $(q,n)$. Agreement of $nR_j$ with the maximum formula of Theorem C of the neighbouring note for $n,r\le8$, $j\le4$ |

The checks do not cover larger alphabets, longer readings or longer rings, and the clocks behind the large counts are not enumerated. For all of these the statements rest on the proofs. The formula for involutions with fixed letters in Section 9 is quoted and is not checked by this program.
