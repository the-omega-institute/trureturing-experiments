# The cheapest masks that steer a Feistel cell

A 12-bit reversible cell moves through the corners of a cube. Its owner steers it by flipping bits of a private 6-bit word, and every flipped bit costs one unit. This note finds the cheapest way to reach a chosen corner from every state and under every outside field. The mask 42, which the book singles out, is the mask of the three high bits, and these are the only bits that the next tick reads when the cell is at the corner 000. From the rest state, the cost of every corner equals the number of crossed axes only for the earliest possible arrival. If the cell may arrive two ticks after that moment, one flip reaches the far corner. Most statements are proved for a ring of any number $d$ of axes. Three points are not settled: a closed formula for the cost from an arbitrary state with two or more masks, the largest cost for $d\ge5$ and late arrival, and the costs from the rest state for $d\ge4$ (Section 13).

## 1. The question

[Section 38.53](https://github.com/the-omega-institute/trureturing-books/blob/982d5796ec3c73eae6b7b03d9cbbb35c5d4ff9b7/books/quantum-geometry/en/ch38-s53-pure-binary-12bit-feistel-dynamics-3plus3plus6-dof-and-observer-gauge-bills.md) of *Geometric Intuition for Quantum Computing* splits 12 bits into a previous position $p$, a current position $n$ (3 bits each) and a private 6-bit word $u$. One tick is

$$
\Phi_{E,\Delta}(p,n,u)=(n,\ p\oplus F(n,u)\oplus E,\ R(u\oplus\Delta)), \tag{38.53.4}
$$

where $E$ is a field from outside and $\Delta$ is a 6-bit mask that the owner of the cell chooses. A mask has no effect on the position of the same tick. It is seen one tick later.

[Section 38.54](https://github.com/the-omega-institute/trureturing-books/blob/982d5796ec3c73eae6b7b03d9cbbb35c5d4ff9b7/books/quantum-geometry/en/ch38-s54-multi-observer-96bit-reversible-simulation-firewalls-and-throat-drivers.md) considers in item 3 of §38.54.2 the masks that bring the cell to a wanted position two ticks later. It starts from the rest state $(0,0,42)$ with zero fields and enumerates all 64 masks (equation (38.54.6)). Every target $q$ is reached by exactly 8 masks. The least number of 1-bits in such a mask is the number of 1-bits of $q$. For $q=7$ there is one cheapest mask, 42. For other states the section says only that the numbers depend on the state, and gives the example $(0,0,1)$. In §38.54.3 a compiler for general states searches all 64 masks.

This raises the following questions. Why 42? How do the cheapest masks depend on the state and the fields? When is the cost equal to the number of axes on which the target differs from the position that is reached without a mask? What happens if the cell may arrive later than at the second tick?

Short answers for the 12-bit cell.

- After the first tick the axes separate. Each axis of the next position depends on one digit of the mask, and the cheapest masks are read off axis by axis from a small table. No search is needed.
- From position 000 the second tick reads the three high bits of the mask, so the cheapest mask that turns all three axes is $101010_2=42$. From position 111 it reads the low bits, and the answer is $010101_2=21$.
- The cost is the number of axes on which the target differs from the position reached without a mask, for every target, if and only if the position after the first tick is 000 or 111, or the private digit on one particular axis is not 0. Otherwise it is one more for four of the eight targets.
- With one mask the cost is at most 4 and with two or more at most 3, whatever the state, the fields and the target are. Both bounds are attained, the second for every arrival time.
- From the rest state the far corner costs 3, 2, 1, 1, ... flips for arrival at tick 2, 3, 4, 5, ...

A neighbouring note, [What the outside learns about the private word of a Feistel cell](feistel-cell-private-word-observability.md), studies what an observer can infer about $u$. Its Theorem D(1) contains the number of masks per target, which is Theorem A(2) below. The costs, the cheapest masks and everything about later arrival are not in that note. Which permutations of the states can be produced by a free choice of gate words is the subject of [a third note](../ch39-structure-theorems/feistel-cell-groups.md).

## 2. Definitions

**The cell.** $\oplus$ is addition of bits modulo 2, applied bit by bit to words. The sign $+$ between costs is ordinary addition. Let $d\ge1$. The *axes* are the elements $k$ of $\mathbb Z/d$. A *position* is a word $x=(x_k)\in\mathbb F_2^d$. $e_k$ is the position whose only 1 is on axis $k$, and $\mathbf 1=(1,\dots,1)$. A *digit* is a number $m\in\lbrace0,1,2,3\rbrace$ with low bit $m_0$ and high bit $m_1$, $m=m_0+2m_1$. A state is $(p,n,u)$ with positions $p,n$ and a *private word* $u=(u_k)$ of $d$ digits. The *gate* is

$$
g(y,z,m)=0,\ 1,\ y,\ 1\oplus yz\quad\text{for }m=0,1,2,3,\qquad F(n,u)_k=g(n_{k+1},n_{k+2},u_k).
$$

$r$ is the permutation $0\to1\to3\to0$, $2\to2$ of the digits, and $R$ applies $r$ to every digit. For a *field* $E\in\mathbb F_2^d$ and a *mask* $\Delta=(\delta_k)$ of $d$ digits the tick $\Phi_{E,\Delta}$ is (38.53.4). Positions are written as $x_0x_1\dots$, so $100$ is $e_0$. As numbers, a position is $\sum_kx_k2^k$ and a word or mask is $\sum_ku_k4^k$. For $d=3$ this is the cell of the book.

**Runs.** Let $E^1,E^2,\dots$ be the fields and $\Delta^1,\Delta^2,\dots$ the masks of the ticks $1,2,\dots$. The upper index is always the number of a tick and never a power, except in powers of numbers and of $r$ and in $\mathbb F_2^d$. Put $x^{-1}=p$, $x^0=n$, $u^0=u$. Let $x^j$ and $u^j$ be the position and the private word after tick $j$. The *loaded word* of tick $j$ is $w^j=u^{j-1}\oplus\Delta^j$. Since the first component after tick $j$ is $x^{j-1}$, the definition gives $u^j=R(w^j)$ and

$$
x^1=p\oplus F(n,u)\oplus E^1,\qquad x^{j+1}=x^{j-1}\oplus E^{j+1}\oplus F(x^j,R(w^j))\quad(j\ge1). \tag{1}
$$

So $x^1$ depends on no mask, and $\Delta^j$ is first seen in $x^{j+1}$. With $T$ *masks* $\Delta^1,\dots,\Delta^T$ one controls the arrival $x^{T+1}$. The masks of tick $T+1$ and later have no influence on it.

**Cost.** $\mathrm{wt}$ is the number of 1-bits. A 1-bit of a mask is also called a *flip*. The cost of a sequence of masks is $\mathrm{wt}(\Delta^1)+\dots+\mathrm{wt}(\Delta^T)$. For $T\ge1$, a state, fields and a *target* $q$ let $\tau_T(q)$ be the least cost of a sequence of $T$ masks with $x^{T+1}=q$. The quantity $\tau_{\min}(q)$ of the book is $\tau_1(q)$. $M(d,T)$ is the largest value of $\tau_T(q)$ over all states, fields and targets.

**Types of axes.** Let $x$ be a position. Axis $k$ *reads the high bit* at $x$ if $x_{k+1}=0$, it *reads the low bit* if $x_{k+1}=x_{k+2}=1$, and it is *biased* if $(x_{k+1},x_{k+2})=(1,0)$ (the names are explained by Lemma 2). $B(x)$ is the set of biased axes.

## 3. Results

**Theorem A (one mask).** Let the state $(p,n,u)$ and the fields $E^1,E^2$ be arbitrary. Let $z$ be the value of $x^2$ for $\Delta^1=0$, let $c=n\oplus E^2$ and $B=B(x^1)$. For a target $q$ let $t=q\oplus z$.

1. $x^2_k=z_k\oplus\beta_k(\delta_k)$ for every mask $\Delta^1=(\delta_k)$. Here $\beta_k(\delta)$ is the high bit or the low bit of $\delta$ if axis $k$ reads this bit at $x^1$. If $k$ is biased, $\beta_k(\delta)=1$ exactly if one of $u_k$, $u_k\oplus\delta$ is 3 and the other is not. The map $\Delta^1\mapsto x^2$ is affine over $\mathbb F_2$ if and only if $x^1$ is constant ($000\dots$ or $111\dots$).
2. The number of masks with $x^2=q$ is $2^{d-\lvert B\rvert}3^i$, where $i$ is the number of $k\in B$ with $q_k\ne c_k$. In particular every target can be reached.
3. The masks of least cost for $q$ are the masks whose digits are chosen independently on each axis from the following table. Hence $\tau_1(q)=\mathrm{wt}(t)+\lvert\lbrace k\in B:t_k=1,u_k=0\rbrace\rvert$, and the number of cheapest masks is 2 to the power $\lvert\lbrace k\in B:t_k=1,u_k=3\rbrace\rvert$.

| axis $k$ at $x^1$ | digits if $t_k=0$ | digits if $t_k=1$ | cost if $t_k=1$ |
| --- | --- | --- | ---: |
| reads the high bit | 0 | 2 | 1 |
| reads the low bit | 0 | 1 | 1 |
| biased, $u_k=1$ or $u_k=2$ | 0 | $u_k\oplus3$ | 1 |
| biased, $u_k=0$ | 0 | 3 | 2 |
| biased, $u_k=3$ | 0 | 1 or 2 | 1 |

4. $\tau_1(q)$ is the Hamming distance of $q$ and $z$ for all $q$ if and only if $u_k\ne0$ for all $k\in B$. Every $q$ has only one cheapest mask if and only if $u_k\ne3$ for all $k\in B$.

**Corollary 1 (three axes).** Let $d=3$.

* If $x^1=000$, every target is reached by 8 masks and the only cheapest one is $\sum_kt_k2^{2k+1}$. If $x^1=111$, every target is reached by 8 masks and the only cheapest one is $\sum_kt_k4^k$. The cost is $\mathrm{wt}(q\oplus z)$ in both cases.
* If $x^1$ is one of the other six positions, exactly one axis $k$ is biased. The four targets with $q_k=c_k$ are reached by 4 masks each, the other four by 12 masks each. The cost is $\mathrm{wt}(q\oplus z)$ for all $q$ unless $u_k=0$, and then it is one more for the four targets with $q_k\ne z_k$. The cheapest mask is unique for all $q$ unless $u_k=3$, and then there are two for the four targets with $q_k\ne z_k$.
* From the rest state $(0,0,42)$ with zero fields $x^1=z=0$. The cheapest masks for $q=0,\dots,7$ are $0,2,8,10,32,34,40,42$. The eight masks for $q=7$ are $42$ plus any part of $\lbrace1,4,16\rbrace$, of costs $3,4,4,4,5,5,5,6$.
* From $(7,0,42)$ with zero fields $x^1=z=7$, and the only cheapest mask for the opposite corner $q=0$ is $21$.

**Corollary 2 (the list 12, 6, 4, 3).** The book assigns to a flip budget $B_0$ and a mask the rate $\lfloor B_0/(1+\text{cost of the mask})\rfloor$. In (38.54.6) the budget 12 and the costs 0, 1, 2, 3 give the list 12, 6, 4, 3. For $d=3$ and every integer $B_0\ge2$, this rate for the cheapest mask equals $\lfloor B_0/(1+d_H(q,z))\rfloor$ for all $q$, where $d_H$ is the Hamming distance, if and only if $x^1\in\lbrace000,111\rbrace$ or the digit $u_k$ on the biased axis is not 0.

**Theorem B (prescribed path).** Let $T\ge1$, and prescribe $x^2=q^2,\dots,x^{T+1}=q^{T+1}$. Put $q^{-1}=p$, $q^0=n$, $q^1=x^1$. For $1\le j\le T$ let

$$
S^j_k=\lbrace m\in\lbrace0,1,2,3\rbrace:\ g(q^j_{k+1},q^j_{k+2},r(m))=q^{j+1}_k\oplus q^{j-1}_k\oplus E^{j+1}_k\rbrace .
$$

1. The sequences of $T$ masks that produce the path correspond one to one to the choices of loaded digits $w^j_k\in S^j_k$ for all $j$ and $k$. Every $S^j_k$ has 1, 2 or 3 elements. So every path is possible, and the number of mask sequences is $\prod_{j,k}\lvert S^j_k\rvert$.
2. The least cost is $\sum_kV_k$ with

$$
V_k=\min\Bigl\lbrace\mathrm{wt}(u_k\oplus m^1)+\sum_{j=2}^T\mathrm{wt}(r(m^{j-1})\oplus m^j):\ m^j\in S^j_k\Bigr\rbrace .
$$

The cheapest sequences are those that attain every $V_k$. $V_k$ is the length of a shortest path through $T$ layers of at most 3 nodes.

**Proposition 1 (tick by tick is not optimal).** Let $d=3$, take the state $(3,0,32)$ and zero fields, and prescribe $x^2=1$, $x^3=2$. The only cheapest pair of masks is $(56,0)$, of cost 3. If one first takes the cheapest mask for $x^2=1$, which is 24, and then the cheapest mask for $x^3=2$, the cost is 4.

**Theorem C (prescribed state).** Let $(p,n,u)$ and $(p^\ast,n^\ast,u^\ast)$ be states and let the fields be arbitrary. Two ticks lead from the first to the second for some masks if and only if $p^\ast=x^1$. Three ticks always do. The number of triples of masks is $\prod_k\lvert S^1_k\rvert\lvert S^2_k\rvert$, with the sets of Theorem B for $T=2$, $q^2=p^\ast$, $q^3=n^\ast$. The least cost is

$$
\sum_k\min\bigl\lbrace\mathrm{wt}(u_k\oplus m^1)+\mathrm{wt}(r(m^1)\oplus m^2)+\mathrm{wt}(r(m^2)\oplus r^{-1}(u^\ast_k)):\ m^1\in S^1_k,\ m^2\in S^2_k\bigr\rbrace .
$$

**Theorem D (only the arrival is prescribed).**

1. Let $T\ge2$ and fix the state, the fields and $q$. There are functions $v_k$ on triples of words of $T-1$ bits, computed by Theorem B, with $\tau_T(q)=\min_X\sum_{k\in\mathbb Z/d}v_k(X_k,X_{k+1},X_{k+2})$, where $X=(X_k)_{k\in\mathbb Z/d}$ runs through all families of words $X_k\in\mathbb F_2^{T-1}$. This is the least weight of a closed walk of $d$ steps on $4^{T-1}$ nodes. For fixed $T$ the number of operations is linear in $d$.
2. $M(d,1)=d+\lfloor d/2\rfloor$, $M(d,2)=M(d,3)=d$, and $M(d,T+1)\le M(d,T)$ for all $T\ge1$.
3. Let $T=2$ and $s=q\oplus x^1\oplus E^3$. Let $U$ be the set of axes with $(u_k,s_k)=(1,1)$ or $(3,0)$, and $L$ the set of axes with $u_k\in\lbrace0,2\rbrace$. Then $\lvert U\rvert\le\tau_2(q)\le\lvert U\rvert+\lvert L\rvert$. If all digits of $u$ are odd, then $\tau_2(q)=\lvert U\rvert$.
4. If $d\le3$, then $M(d,T)=d$ for every $T\ge2$.

For the 12-bit cell: one mask costs at most 4, two or more masks at most 3, and for every arrival time there are a state, fields and a target that need 3.

**Theorem E (from the rest state).** Let all fields be 0 and start from $(0,0,(2,\dots,2))$.

1. If $d\le3$, then $\tau_T(0)=0$ and $\tau_T(q)=\max(1,\mathrm{wt}(q)+1-T)$ for all $q\ne0$ and all $T\ge1$.
2. If $d\ge4$, this formula is false: $\tau_3(e_0\oplus e_2)=2$ and not 1.
3. For $d=3$ and $q=111$ the only cheapest mask for $T=1$ is 42. For $T=3$ the cheapest sequences are exactly $(2,0,0)$, $(8,0,0)$ and $(32,0,0)$.

**What the results say about the book's formula.** Equation (38.54.6) is the case $T=1$ from the rest state. There the cost is the number of crossed axes, and 42 is the only cheapest mask for the far corner. Both statements belong to the earliest arrival at which a mask can be seen. With arrival at tick 4 the single flip $\Delta^1=2$ is enough. The position then runs through $1,5,7$: the disturbance travels once around the ring. The number 42 appears twice in the example, as the private word of the rest state and as a mask, for different reasons. The word is $(2,2,2)$ because $r$ fixes the digit 2. The mask is $(2,2,2)$ because the digit 2 is the high bit alone.

## 4. Three lemmas

Put $h_{y,z}(m)=g(y,z,r(m))$. This is the output of an axis at the next tick if the digit $m$ is loaded and the neighbour bits are then $y,z$.

**Lemma 1.** For $j\ge1$ and every axis $k$

$$
x^{j+1}_k=x^{j-1}_k\oplus E^{j+1}_k\oplus h_{y,z}(w^j_k)\qquad\text{with }y=x^j_{k+1},\ z=x^j_{k+2}.
$$

*Proof.* This is the $k$-th coordinate of (1). ∎

**Lemma 2.** $h_{y,z}(m)$ is $1\oplus m_1$ if $y=0$, it is $1\oplus m_0$ if $y=z=1$, and it is $1\oplus m_0m_1$ if $(y,z)=(1,0)$. So $h_{1,0}$ is 0 only at $m=3$, and in the other cases $h_{y,z}$ takes both values twice. For all $y,z$ one has $h_{y,z}(0)=1$ and $h_{y,z}(3)=0$.

*Proof.* Since $r$ maps $0,1,2,3$ to $1,3,2,0$, the values of $h_{y,z}$ at $0,1,2,3$ are $1,\ 1\oplus yz,\ y,\ 0$. For $y=0$ they are $1,1,0,0$, for $y=z=1$ they are $1,0,1,0$, and for $(y,z)=(1,0)$ they are $1,1,1,0$. The digits $0,1,2,3$ have $(m_0,m_1)=(0,0),(1,0),(0,1),(1,1)$. ∎

**Lemma 3.** $B(x)$ is empty if and only if $x$ is constant, and $\lvert B(x)\rvert\le\lfloor d/2\rfloor$. For $d=3$ and $x$ not constant, $B(x)$ has exactly one element.

*Proof.* Axis $k$ is biased if and only if $x$ has a 1 on axis $k+1$ and a 0 on axis $k+2$. A constant word has no such pair. If $x$ is not constant, go around the ring from an axis with a 1 to the first axis with a 0. This axis and the one before it form such a pair. Two different pairs of this kind have no axis in common, because a common axis would carry both a 1 and a 0. Hence $2\lvert B(x)\rvert\le d$. For $d=3$ this gives $\lvert B(x)\rvert\le1$. ∎

## 5. Proof of Theorem A

*Part 1.* By Lemma 1 with $j=1$, $x^2_k=c_k\oplus h_k(u_k\oplus\delta_k)$, where $h_k$ stands for $h_{y,z}$ with $y=x^1_{k+1}$, $z=x^1_{k+2}$. For $\delta_k=0$ this is $z_k$. So $\beta_k(\delta)=h_k(u_k\oplus\delta)\oplus h_k(u_k)$. Lemma 2 gives the three cases. For example, if axis $k$ reads the high bit, $\beta_k(\delta)$ is the high bit of $u_k\oplus\delta$ plus that of $u_k$, which is the high bit of $\delta$.

If $x^1$ is constant, no axis is biased, and every coordinate of $x^2$ is a constant plus one bit of the mask. This is affine. If $k\in B$, let only $\delta_k$ vary. With $a,b$ the bits of $u_k$, $x^2_k=c_k\oplus1\oplus(a\oplus\delta_0)(b\oplus\delta_1)$. The sum of this function over the four values of $(\delta_0,\delta_1)$ is 1, because the product is 1 exactly once. The sum of an affine function over $\mathbb F_2^2$ is 0. So the map is not affine.

*Part 2.* By part 1, $x^2=q$ is one condition on each digit $\delta_k$, namely $h_k(u_k\oplus\delta_k)=q_k\oplus c_k$. The map $\delta\mapsto u_k\oplus\delta$ is a bijection of the digits. By Lemma 2 the condition has 2 solutions if $k$ is not biased. If $k$ is biased it has 1 solution for $q_k=c_k$ and 3 for $q_k\ne c_k$. The number of masks is the product.

*Part 3.* The set of masks with $x^2=q$ is the product of the sets $A_k=\lbrace\delta:\beta_k(\delta)=t_k\rbrace$, and the cost is the sum of the costs of the digits. So a mask in the set is cheapest if and only if every digit is a cheapest element of $A_k$. If $t_k=0$, then $0\in A_k$ and this is the only digit of cost 0. If $t_k=1$, then $A_k$ is $\lbrace2,3\rbrace$ for an axis that reads the high bit and $\lbrace1,3\rbrace$ for one that reads the low bit. For a biased axis with $u_k\ne3$ it is $\lbrace u_k\oplus3\rbrace$, whose cost is 2 for $u_k=0$ and 1 for $u_k=1,2$. For a biased axis with $u_k=3$ it is $\lbrace1,2,3\rbrace$. This gives the table and the two formulas.

*Part 4.* The Hamming distance of $q$ and $z$ is $\mathrm{wt}(t)$. If some $k\in B$ has $u_k=0$, the target $q=z\oplus e_k$ has $\mathrm{wt}(t)=1$ and cost 2. If some $k\in B$ has $u_k=3$, the same target has two cheapest masks. The rest is part 3. ∎

**Proof of Corollary 1.** For $x^1=000$ every axis reads the high bit, for $x^1=111$ every axis reads the low bit, and otherwise exactly one axis is biased by Lemma 3. So the first two items are Theorem A for $d=3$. For the third item, all digits of 42 are 2. The digit 2 outputs a neighbour bit, which is 0. So $x^1=0$. Since $r(2)=2$, the word is again 42 after the first tick, and $z=0$. The mask 42 consists of the three high bits. The masks for $q=7$ are obtained from it by adding low bits, which have the values 1, 4, 16. For the last item, $x^1=7\oplus F(0,42)=7$ and $z=0\oplus F(7,42)=7$, so $t=7$ for $q=0$ and the mask is $1+4+16=21$. ∎

**The example of the book.** The state $64=(0,0,1)$ has the digits $u=(1,0,0)$. With zero fields $x^1=F(0,1)=1=100$, so the biased axis is $k=2$, with $u_2=0$, and $c=0$. The loaded word becomes $R(u)=(3,1,1)$, so $z=F(100,(3,1,1))=111$. By Corollary 1 the targets $0,1,2,3$ are reached by 4 masks and $4,5,6,7$ by 12. The mask 42 turns the axes 0 and 1, which read the high bit, and leaves axis 2, because $0\oplus2\ne3$. So it leads to $111\oplus110=001$, the number 4. All this agrees with the numbers in §38.54.2. The target $q=3$ differs from $z=7$ on one axis only. This is the biased axis, so the cost is 2, and the only cheapest mask is $3\cdot4^2=48$.

**Proof of Corollary 2.** If the condition holds, the costs are Hamming distances by Corollary 1. Otherwise there is for each $j\in\lbrace1,2,3\rbrace$ a target with $t_k=1$ on the biased axis and $\mathrm{wt}(t)=j$. Its cost is $j+1$. It is enough to find $j$ with $\lfloor B_0/(j+2)\rfloor\ne\lfloor B_0/(j+1)\rfloor$. For $B_0=3$ take $j=2$: $0\ne1$. For $B_0=2,4,5$ take $j=1$: $0\ne1$, $1\ne2$, $1\ne2$. For $B_0\ge6$ take $j=1$: $B_0/2-B_0/3\ge1$, so the integer parts differ. ∎

For $B_0\in\lbrace0,1\rbrace$ the two rates always agree, because both are $B_0$ for $q=z$ and 0 for all other $q$.

## 6. Proof of Theorem B

*Part 1.* The masks determine the loaded words. Conversely, $\Delta^1=u\oplus w^1$ and $\Delta^j=R(w^{j-1})\oplus w^j$ for $j\ge2$. So the sequences of masks and the sequences of loaded words correspond one to one. We show by induction on $J=1,\dots,T$ that $x^i=q^i$ holds for $2\le i\le J+1$ if and only if $w^j_k\in S^j_k$ for all $j\le J$ and all $k$. Let $x^i=q^i$ for all $i\le J$. For $J=1$ this is the definition of $q^{-1},q^0,q^1$. By Lemma 1, $x^{J+1}_k=q^{J-1}_k\oplus E^{J+1}_k\oplus h_{y,z}(w^J_k)$ with $y=q^J_{k+1}$, $z=q^J_{k+2}$. This is $q^{J+1}_k$ if and only if $w^J_k\in S^J_k$. Together with the induction hypothesis this proves the claim for $J$. By Lemma 2 the sets have 1, 2 or 3 elements.

*Part 2.* The cost is $\mathrm{wt}(u\oplus w^1)+\sum_{j\ge2}\mathrm{wt}(R(w^{j-1})\oplus w^j)$. It is a sum over the axes. The term of axis $k$ depends only on $w^1_k,\dots,w^T_k$, and by part 1 these digits may be chosen independently for different axes. So the minimum is the sum of the minima, and a sequence is cheapest if and only if it is cheapest on each axis. In $V_k$ consecutive digits are linked by the weights $\mathrm{wt}(r(m^{j-1})\oplus m^j)$. This is a shortest path problem with the layers $S^1_k,\dots,S^T_k$. ∎

For $T=1$ this is Theorem A(3) in another form, with $A_k=u_k\oplus S^1_k$.

**Proof of Proposition 1.** The digits of $u$ are $(0,0,2)$. Axis 2 outputs $n_0=0$, so $x^1=3\oplus0=3$. The path is

$$
q^{-1}=110,\quad q^0=000,\quad q^1=110,\quad q^2=100,\quad q^3=010 .
$$

The outputs required in the definition of $S^1_k$ are $q^2\oplus q^0=100$, and those for $S^2_k$ are $q^3\oplus q^1=100$. Lemma 2 gives the following table.

| axis $k$ | $u_k$ | neighbours in $q^1$ | $S^1_k$ | neighbours in $q^2$ | $S^2_k$ | cheapest $(m^1,m^2)$ | $V_k$ |
| ---: | ---: | --- | --- | --- | --- | --- | ---: |
| 0 | 0 | 1, 0 | 0, 1, 2 | 0, 0 | 0, 1 | $(0,1)$ | 0 |
| 1 | 0 | 0, 1 | 2, 3 | 0, 1 | 2, 3 | $(2,2)$ | 1 |
| 2 | 2 | 1, 1 | 1, 3 | 1, 0 | 3 | $(1,3)$ | 2 |

The costs are $\mathrm{wt}(u_k\oplus m^1)+\mathrm{wt}(r(m^1)\oplus m^2)$. On axis 0 the pair $(0,1)$ costs 0 because $r(0)=1$, and every other pair costs at least 1. On axis 1, $m^1=2$ costs $1+\mathrm{wt}(2\oplus m^2)$ and $m^1=3$ costs $2+\mathrm{wt}(0\oplus m^2)\ge3$. On axis 2, $m^1=1$ costs $2+\mathrm{wt}(3\oplus3)=2$ and $m^1=3$ costs $1+\mathrm{wt}(0\oplus3)=3$. So the cheapest loaded words are $w^1=(0,2,1)$ and $w^2=(1,2,3)$ and nothing else. The masks are $\Delta^1=(0,0,2)\oplus(0,2,1)=(0,2,3)$, the number $8+48=56$, and $\Delta^2=R(w^1)\oplus w^2=(1,2,3)\oplus(1,2,3)=0$.

The cheapest mask for the first step alone minimizes $\mathrm{wt}(u_k\oplus m^1)$ over $S^1_k$. This gives $w^1=(0,2,3)$, cost 2 and the mask $(0,2,1)=24$, and it is unique. The next private word is $R(0,2,3)=(1,2,0)$. For the second step Theorem A applies with $x^1$ replaced by $q^2=100$. Its biased axis is 2, with the digit 0. Without a mask the outputs are $h_{0,0}(1)=1$, $h_{0,1}(2)=0$ and $h_{1,0}(0)=1$, so the position would be $110\oplus101=011$. The target $010$ differs from it on axis 2 only. So this step costs 2, and the total is 4. ∎

**Proof of Theorem C.** The state after tick $j$ is $(x^{j-1},x^j,u^j)$. After two ticks the first component is $x^1$, on which no mask has an influence. If $p^\ast=x^1$, choose $w^1$ with $x^2=n^\ast$ by Theorem B and $w^2=R^{-1}(u^\ast)$. After three ticks the state is $(p^\ast,n^\ast,u^\ast)$ if and only if $x^2=p^\ast$, $x^3=n^\ast$ and $w^3=R^{-1}(u^\ast)$. By Theorem B the first two conditions mean $w^1_k\in S^1_k$ and $w^2_k\in S^2_k$. The third fixes $w^3$. So the number of solutions is the stated product, which is at least 1. The cost of $\Delta^3=R(w^2)\oplus w^3$ is $\sum_k\mathrm{wt}(r(w^2_k)\oplus r^{-1}(u^\ast_k))$. The minimum is taken axis by axis as before. ∎

## 7. Proof of Theorem D(1): closed walks

By Theorem B, $\tau_T(q)$ is the minimum of $\sum_kV_k$ over all choices of $q^2,\dots,q^T$, with $q^{T+1}=q$. Let $X_k=(q^2_k,\dots,q^T_k)$ be the history of axis $k$. $V_k$ is determined by $u_k$ and the sets $S^1_k,\dots,S^T_k$. These use the bits $q^j_{k+1}$ and $q^j_{k+2}$ for $1\le j\le T$, and $q^j_k$ for $0\le j\le T+1$. At the times $0$, $1$ and $T+1$ the bits are given. At the times $2,\dots,T$ they are the entries of $X_k,X_{k+1},X_{k+2}$. So $V_k=v_k(X_k,X_{k+1},X_{k+2})$, which is the formula.

Take the pairs $(X,X')$ of words of $T-1$ bits as nodes. In step $k$, for $k=0,\dots,d-1$, allow the move from $(X,X')$ to $(X',X'')$ with weight $v_k(X,X',X'')$. A walk of $d$ steps that returns to its starting node is the same as a family $(X_k)_{k\in\mathbb Z/d}$, and its weight is the sum above. The best closed walk is found by one pass around the ring for each of the $4^{T-1}$ starting nodes. A pass takes $d\cdot8^{T-1}$ additions and comparisons. ∎

## 8. Proof of Theorem D(3): two masks

By Lemma 1 with $j=2$, $x^3_k=x^1_k\oplus E^3_k\oplus h_{y,z}(w^2_k)$ with the neighbour bits $y,z$ of $x^2$. So $x^3=q$ holds if and only if $h_{y,z}(w^2_k)=s_k$ on every axis. The idea is that by Lemma 2 the loaded digits 0 and 3 give the outputs 1 and 0 for all neighbour bits. If one uses only these two digits, $x^2$ does not matter.

*Upper bound.* Let $\delta^1_k=2$ for $k\in U$ and $\delta^1_k=0$ for the other axes. Then $u^1_k=r(u_k\oplus\delta^1_k)$ is as follows.

| $(u_k,s_k)$ | $\delta^1_k$ | $u^1_k$ | loaded digit wanted at tick 2 | $\delta^2_k$ | cost |
| --- | ---: | ---: | ---: | --- | ---: |
| $(1,1)$ | 2 | $r(3)=0$ | 0 | 0 | 1 |
| $(3,0)$ | 2 | $r(1)=3$ | 3 | 0 | 1 |
| $(1,0)$ | 0 | $r(1)=3$ | 3 | 0 | 0 |
| $(3,1)$ | 0 | $r(3)=0$ | 0 | 0 | 0 |
| $u_k\in\lbrace0,2\rbrace$ | 0 | 1 or 2 | 0 or 3 | one bit | 1 |

In the last row $u^1_k$ is 1 or 2, and each of these digits differs from 0 and from 3 in exactly one bit. So the total cost is $\lvert U\rvert+\lvert L\rvert$, and the target is reached.

*Lower bound.* Let $k\in U$ and suppose that $\delta^1_k=\delta^2_k=0$. If $(u_k,s_k)=(1,1)$, then $w^2_k=r(1)=3$ and the output is $0\ne s_k$. If $(u_k,s_k)=(3,0)$, then $w^2_k=r(3)=0$ and the output is $1\ne s_k$. So every pair of masks that reaches $q$ has a 1-bit on each axis of $U$, and $\tau_2(q)\ge\lvert U\rvert$. If all digits of $u$ are odd, $L$ is empty. ∎

The two masks of the upper bound can be written down as soon as $x^1$, $E^3$, $u$ and $q$ are known. The position $x^2$ is not needed.

## 9. The rest frame, and proof of Theorem D(2)

**One mask.** By Theorem A(3), $\tau_1(q)\le\mathrm{wt}(t)+\lvert B\rvert\le d+\lfloor d/2\rfloor$ by Lemma 3. For equality let $x^1$ be the word $1010\dots$, with a 0 on the last axis if $d$ is odd. It contains $\lfloor d/2\rfloor$ disjoint pairs 10, so $\lvert B(x^1)\rvert=\lfloor d/2\rfloor$. Take $u=0$ and choose $p$ so that this $x^1$ occurs. The target $q=z\oplus\mathbf 1$ costs $d+\lfloor d/2\rfloor$.

**Upper bounds.** $U$ and $L$ are disjoint, so $M(d,2)\le d$ by D(3). If one spends the mask $\Delta^1=0$, there remain $T$ masks for the state after tick 1. So $M(d,T+1)\le M(d,T)$, and $M(d,T)\le d$ for all $T\ge2$.

**The rest frame.** For the lower bounds we choose fields that keep an untouched cell at the position 0. Let $s\in\lbrace0,1,3\rbrace$ and start from $(0,0,(s,\dots,s))$. Put $\zeta_j=r^{j-1}(s)$ for $j\ge1$, which runs through the cycle $0\to1\to3\to0$. Let

$$
E^1=F(0,(s,\dots,s)),\qquad E^{j+1}=h_{0,0}(\zeta_j)\mathbf 1\quad(j\ge1),
$$

where $h_{0,0}(\zeta_j)=1,1,0$ for $\zeta_j=0,1,3$. If all masks are 0, then $w^j=(\zeta_j,\dots,\zeta_j)$ and $x^j=0$ for all $j$, by (1) and induction. Call $j$ *critical* if $\zeta_j=1$. For a given $T$ exactly one $s$ makes $T+1$ critical. We use this $s$ and the target $q=\mathbf 1$.

Now let the masks be arbitrary. Put $\varepsilon^j_k=h_{y,z}(w^j_k)\oplus h_{0,0}(\zeta_j)$ with $y=x^j_{k+1}$, $z=x^j_{k+2}$. By Lemma 1

$$
x^{j+1}_k=x^{j-1}_k\oplus\varepsilon^j_k,\qquad x^0=x^1=0 . \tag{2}
$$

Suppose that no mask up to tick $j$ has a 1-bit on axis $k$. Then $w^j_k=\zeta_j$. The values of $h_{y,z}$ at $0,1,3$ are $1,\ 1\oplus yz,\ 0$, so

$$
\varepsilon^j_k=x^j_{k+1}x^j_{k+2}\text{ if }j\text{ is critical},\qquad\varepsilon^j_k=0\text{ otherwise}. \tag{3}
$$

**Two and three masks.** Let $T=2$ or $T=3$ and let axis $k$ never be flipped. $T+1$ is critical and $T$ is not. If $T=2$, then $x^3_k=x^1_k=0$ by (2) and (3). If $T=3$, then $x^4_k=x^2_k=x^0_k\oplus\varepsilon^1_k$, and $j=1$ is critical, so $\varepsilon^1_k=x^1_{k+1}x^1_{k+2}=0$. In both cases $x^{T+1}_k=0\ne q_k$. So a sequence that reaches $q=\mathbf 1$ has a flip on every axis, and $\tau_T(q)\ge d$. With the upper bound, $M(d,2)=M(d,3)=d$. ∎

## 10. Proof of Theorem D(4): three axes at every arrival time

Let $d\le3$ and $T\ge2$. By Section 9 it remains to prove that $\tau_T(\mathbf 1)\ge d$ in the rest frame in which $T+1$ is critical. This follows from the claim below for the critical $j=T+1$.

> **Claim.** If the masks have fewer than $d$ 1-bits in total, then $x^j\ne\mathbf 1$ for every critical $j$.

*The cases $d=1$ and $d=2$.* Some axis $c$ is never flipped, and its second neighbour $c+2$ is $c$ itself. By (3), $\varepsilon^j_c$ is 0 or a multiple of $x^j_c$. By (2) and induction, $x^j_c=0$ for all $j$.

*The case $d=3$ if at most one axis is flipped.* The two other axes $b,c$ are never flipped, and each of them has the other one as a neighbour. By (3), $\varepsilon^j_b$ is 0 or a multiple of $x^j_c$, and vice versa. By induction $x^j_b=x^j_c=0$ for all $j$.

*The case $d=3$ if two axes are flipped.* There are two flips in all, one on each of two axes. Let $c$ be the axis without a flip, and $a=c+1$, $b=c+2$. We prove $x^J_cx^J_b=0$ for every critical $J$. The proof uses only that $c$ is never flipped and that $b$ is flipped exactly once. Axis $a$ may be flipped in any way.

Axis $c$ has the neighbours $(a,b)$, and axis $b$ has the neighbours $(c,a)$. Let $b$ be flipped at tick $i$. Flipping one bit sends the digit 0 to 1 or 2, the digit 1 to 0 or 3, and the digit 3 to 1 or 2. So the loaded digit of $b$ at tick $i$ is $r(\zeta_i)$, $r^{-1}(\zeta_i)$ or 2. As $r$ commutes with its own powers and fixes 2, one of three things holds for all $j\ge i$: type $+$, $w^j_b=r(\zeta_j)$; type $-$, $w^j_b=r^{-1}(\zeta_j)$; type 2, $w^j_b=2$. The values $1,\ 1\oplus yz,\ y,\ 0$ of $h_{y,z}$ with $y=C=x^j_c$ and $z=A=x^j_a$ give $\varepsilon^j_b$:

| type | $\zeta_j=0$ | $\zeta_j=1$ (critical) | $\zeta_j=3$ |
| --- | --- | --- | --- |
| $+$ (digits 1, 3, 0) | $CA$ | 1 | 1 |
| $-$ (digits 3, 0, 1) | 1 | 0 | $1\oplus CA$ |
| 2 | $1\oplus C$ | $1\oplus C$ | $C$ |

Let $J\ge i$ be critical. Then $\zeta_{J+1}=3$, $\zeta_{J+2}=0$, and $J+3$ is critical. Put $\pi=x^J_ax^J_b$. By (2) and (3)

$$
x^{J+1}_c=x^{J+3}_c=x^{J-1}_c\oplus\pi,\qquad x^{J+2}_c=x^J_c . \tag{4}
$$

Applying (2) to axis $b$ at the ticks $J$, $J+1$, $J+2$, and using $x^{J+2}_c=x^J_c$, one gets from the table

| type | $x^{J+2}_b$ | $x^{J+3}_b$ |
| --- | --- | --- |
| $+$ | $x^J_b\oplus1$ | $x^{J-1}_b\oplus1\oplus x^J_cx^{J+2}_a$ |
| $-$ | $x^J_b\oplus1\oplus x^{J+1}_cx^{J+1}_a$ | $x^{J-1}_b\oplus1$ |
| 2 | $x^J_b\oplus x^{J+1}_c$ | $x^{J-1}_b$ |

In the last row the changes at the ticks $J$ and $J+2$ are both $1\oplus x^J_c$ and cancel.

Let $Q=\lbrace(0,0),(1,1)\rbrace$ for the types $+$ and $-$, and $Q=\lbrace(0,1),(1,0)\rbrace$ for type 2. Consider three conditions at a critical tick $J$.

* (A) $(x^{J-1}_c,x^J_c)=(0,0)$ and $(x^{J-1}_b,x^J_b)\in Q$.
* (B) $(x^{J-1}_c,x^J_c)=(0,1)$ and $x^J_b=0$.
* (C) $(x^{J-1}_c,x^J_c)=(1,0)$, and $x^{J-1}_b$ is 1 for the types $+$ and $-$, and 0 for type 2.

In each of them $x^J_cx^J_b=0$. We show that (A) holds at the first critical $J\ge i$, and that one of the three conditions at $J$ implies one of them at $J+3$.

*Start.* For $j\le i$ the axes $b$ and $c$ are unflipped before tick $j$, so $x^j_b=x^j_c=0$ as in the previous case. By (3) also $x^{i+1}_c=0$, because $x^i_b=0$.

* $\zeta_i=1$. Then $J=i$, the type is $+$ or $-$, and both pairs are $(0,0)$.
* $\zeta_i=0$. Then $J=i+1$ and the type is $+$ or 2. As $x^i_c=0$, the table gives $x^{i+1}_b=\varepsilon^i_b=0$ for type $+$ and 1 for type 2. So $(x^i_b,x^{i+1}_b)$ is $(0,0)$ or $(0,1)$.
* $\zeta_i=3$. Then $J=i+2$ and the type is $-$ or 2. The table gives $x^{i+1}_b=\varepsilon^i_b=1$ for type $-$ and 0 for type 2, and $x^{i+2}_b=\varepsilon^{i+1}_b=1$ in both cases, because $x^i_c=x^{i+1}_c=0$. So the pair is $(1,1)$ or $(0,1)$. Tick $i+1$ is not critical, so $x^{i+2}_c=x^i_c=0$.

*From (A).* If $\pi=0$, then $x_c=0$ at the ticks $J,\dots,J+3$ by (4). The last table becomes $(x^J_b\oplus1,x^{J-1}_b\oplus1)$ for the types $+$ and $-$, and $(x^J_b,x^{J-1}_b)$ for type 2. These maps send $Q$ to $Q$, so (A) holds at $J+3$. If $\pi=1$, then $x^J_b=1$, so $x^{J-1}_b$ is 1 for the types $\pm$ and 0 for type 2. By (4) the pair of $c$ becomes $(0,1)$. By the table with $x^J_c=0$, $x^{J+3}_b=0$. This is (B).

*From (B).* Here $\pi=0$. By (4) the pair of $c$ becomes $(1,0)$, and $x^{J+1}_c=0$. By the table $x^{J+2}_b$ is 1 for the types $\pm$ and 0 for type 2. This is (C).

*From (C).* By (4) the pair of $c$ becomes $(0,1\oplus\pi)$ and $x^{J+1}_c=1\oplus\pi$. By the table with $x^J_c=0$, $x^{J+3}_b=0$ for all types. If $\pi=0$, this is (B). If $\pi=1$, then $x^J_b=1$ and $x^{J+1}_c=0$, so $x^{J+2}_b$ is 0 for the types $\pm$ and 1 for type 2. The pair of $b$ is $(0,0)$ or $(1,0)$, which is in $Q$, and the pair of $c$ is $(0,0)$. This is (A).

So $x^J_cx^J_b=0$ at every critical $J\ge i$. For $J<i$ both factors are 0. This proves the claim and Theorem D(4). ∎

## 11. Proof of Theorem E

**Waiting.** With zero field and zero mask the state $(0,0,(2,\dots,2))$ does not change, because $F(0,(2,\dots,2))=0$ and $r(2)=2$. So $\tau_T(0)=0$, and $\tau_T(q)\ge1$ for $q\ne0$. Also $x^1=z=0$. By Theorem A, $\tau_1(q)=\mathrm{wt}(q)$. By waiting first, $\tau_T(q)\le\mathrm{wt}(q)$ for all $T$.

**One flip.** Let the only 1-bit of all masks be on axis $k$ at tick $i$.

| flipped bit | $x^i$ | $x^{i+1}$ | $x^{i+2}$ (if $d\ge2$) | $x^{i+3}$ (if $d\ge3$) |
| --- | --- | --- | --- | --- |
| high | 0 | $e_k$ | $e_k\oplus e_{k-1}$ | $e_k\oplus e_{k-1}\oplus e_{k-2}$ |
| low | 0 | 0 | $e_k$ | $e_k\oplus e_{k-1}$ |

*High bit.* The digit of axis $k$ after tick $i$ is $r(2\oplus2)=1$, then $r(1)=3$ and $r(3)=0$. All other digits stay 2, so these axes output the bit of the next axis.

* $x^{i+1}=x^{i-1}\oplus F(0,u^i)=e_k$.
* $x^{i+2}=x^i\oplus F(e_k,u^{i+1})$. For $d\ge2$ the position $e_k$ has a 0 on axis $k+1$. So axis $k$, with the digit 3, outputs 1. Among the others only axis $k-1$ outputs 1.
* $x^{i+3}=x^{i+1}\oplus F(e_k\oplus e_{k-1},u^{i+2})$. Axis $k$ has the digit 0 and outputs 0. For $d\ge3$ the axes $k-1$ and $k-2$ are different from $k$, and they are the only ones that output 1. So the sum is $e_k\oplus e_{k-1}\oplus e_{k-2}$.

*Low bit.* The digit of axis $k$ after tick $i$ is $r(2\oplus1)=0$, so $x^{i+1}=0$. After tick $i+1$ this digit is 1 and the positions are $x^i=x^{i+1}=0$. This is the state that a high flip produces after tick $i$. So everything happens one tick later.

*Part 1.* Let $q\ne0$. For $T=1$ the formula says $\mathrm{wt}(q)$, which is shown above. Let $T\ge2$. If $q=e_k$, the high flip on axis $k$ at tick $T$ arrives at $q$, so the cost is 1. If $d=2$ and $q=11$, or if $d=3$ and $\mathrm{wt}(q)=2$, then $q=e_k\oplus e_{k-1}$ for some $k$, and the high flip on axis $k$ at tick $T-1$ arrives at $q$. If $d=3$ and $q=111$, the high flip at tick $T-2$ does it for $T\ge3$. In all these cases the formula gives 1.

There remain $d=3$, $T=2$, $q=111$, where the formula gives 2. By the table a single flip at tick 1 or 2 gives $x^3=e_k\oplus e_{k-1}$, $e_k$ or $0$, never $111$. So the cost is at least 2. The masks $\Delta^1=10$, $\Delta^2=0$ reach $111$. After tick 1 the word is $R(0,0,2)=(1,1,2)$. So $x^2=F(0,(1,1,2))=110$, the word becomes $(3,3,2)$, and $x^3=F(110,(3,3,2))=(1\oplus1\cdot0,\ 1\oplus0\cdot1,\ 1)=111$.

*Part 2.* Let $d\ge4$, $T=3$. By the table a single flip at tick 1, 2 or 3 gives one of $e_k\oplus e_{k-1}\oplus e_{k-2}$, $e_k\oplus e_{k-1}$, $e_k$, $0$ for $x^4$. For $d\ge4$ the axes 0 and 2 are not neighbours, so $e_0\oplus e_2$ is not among them. The cost is at least 2, and at most $\mathrm{wt}(e_0\oplus e_2)=2$.

*Part 3.* The case $T=1$ is Corollary 1. For $T=3$ the cost of $111$ is 1. By the table a single flip gives $x^4=111$ only if it is a high flip at tick 1. ∎

## 12. Literature and what is new

- H. Feistel, *Cryptography and computer privacy*, Scientific American 228 (1973), no. 5, 15–23, [doi:10.1038/scientificamerican0573-15](https://doi.org/10.1038/scientificamerican0573-15); T. Toffoli and N. Margolus, *Invertible cellular automata: a review*, Physica D 45 (1990), 229–253, [doi:10.1016/0167-2789(90)90185-R](https://doi.org/10.1016/0167-2789(90)90185-R). The invertible step $(p,n)\mapsto(n,p\oplus F(n))$.
- D. Cheng and H. Qi, *Controllability and observability of Boolean control networks*, Automatica 45 (2009), 1659–1667, [doi:10.1016/j.automatica.2009.03.006](https://doi.org/10.1016/j.automatica.2009.03.006). The cell with its masks is a Boolean control network, and Theorem C is a controllability statement for it.
- D. Laschov and M. Margaliot, *Minimum-time control of Boolean networks*, SIAM J. Control Optim. 51 (2013), 2869–2892, [doi:10.1137/110844660](https://doi.org/10.1137/110844660); F. Li and X. Lu, *Minimum energy control and optimal-satisfactory control of Boolean control network*, Physics Letters A 377 (2013), 3112–3118, [doi:10.1016/j.physleta.2013.10.002](https://doi.org/10.1016/j.physleta.2013.10.002); E. Fornasini and M. E. Valcher, *Optimal control of Boolean control networks*, IEEE Trans. Automat. Control 59 (2014), 1258–1270, [doi:10.1109/TAC.2013.2294821](https://doi.org/10.1109/TAC.2013.2294821); S. Gao, C. Sun, C. Xiang, K. Qin and T. H. Lee, *Finite-horizon optimal control of Boolean control networks: a unified graph-theoretical approach*, IEEE Trans. Neural Netw. Learn. Syst. 33 (2022), 157–171, [doi:10.1109/TNNLS.2020.3027599](https://doi.org/10.1109/TNNLS.2020.3027599). General results and algorithms for fastest and for cheapest control. The last paper turns the problem into a shortest path in a weighted graph of all states. For the cell this graph has $16^d$ nodes per tick. If the path of positions is prescribed, Theorem B replaces it by $d$ separate paths through layers of at most 3 nodes. If only the arrival is prescribed, Theorem D(1) needs a closed walk on $4^{T-1}$ nodes.
- F. J. MacWilliams and N. J. A. Sloane, *The Theory of Error-Correcting Codes*, North-Holland, 1977, Chapter 1. Coset leaders. If $x^1$ is constant, the masks for a target form a coset of a $d$-dimensional coordinate subspace, and the cheapest mask is its coset leader.
- A. J. Viterbi, *Error bounds for convolutional codes and an asymptotically optimum decoding algorithm*, IEEE Trans. Inform. Theory 13 (1967), 260–269, [doi:10.1109/TIT.1967.1054010](https://doi.org/10.1109/TIT.1967.1054010); A. R. Calderbank, G. D. Forney and A. Vardy, *Minimal tail-biting trellises: the Golay code and more*, IEEE Trans. Inform. Theory 45 (1999), 1435–1455, [doi:10.1109/18.771145](https://doi.org/10.1109/18.771145). Dynamic programming through layers, and closed walks through layers arranged in a ring, as in Theorem D(1).

Known are these methods, the multiplicities in Theorem A(2) (from the neighbouring note named in Section 1) and the numbers of the book for the rest state and for the state 64. The following statements about the cell were not found elsewhere: the formula for the cost and the list of all cheapest masks (Theorem A(3)), the criteria in A(4) and Corollary 2, the separation of the axes along a prescribed path (Theorem B), its form for a prescribed state (Theorem C) and Proposition 1, the largest costs (Theorem D(2) to D(4)), and the dependence on the arrival time from the rest state (Theorem E). The search was limited, and no priority is claimed. The proofs use no result from the literature.

The ring is not needed everywhere. Let axis $k$ read any two axes $\kappa(k),\lambda(k)$ in place of $k+1,k+2$, and call it biased at $x$ if $(x_{\kappa(k)},x_{\lambda(k)})=(1,0)$. Then Theorems A, B, C and D(3), the equations $M(d,2)=M(d,3)=d$ and the bound $M(d,T)\le d$ for $T\ge2$ hold with the same proofs. In Theorem A(1) "if and only if $x^1$ is constant" has to be replaced by "if and only if no axis is biased at $x^1$".

## 13. What is not settled

- **A formula for a general state.** For $T\ge2$, Theorem D(1) computes $\tau_T(q)$ exactly and D(3) gives bounds for $T=2$. A closed formula like the one in Theorem A(3) is not known here.
- **The largest cost for four and more axes.** $M(d,T)=d$ is proved for $T=2$ and $T=3$. For $d=4$ the program finds examples of cost 4 for $T\le7$. An exhaustive search for $d=4$ found none for $T=8$. It went through all field words $E^3,\dots,E^{T+1}$ up to rotation of the ring, computed the cost to the target $1111$ for all $65536$ states by dynamic programming, and extended the field words from the last tick backwards. A word was dropped as soon as no state had cost 4, because an additional earlier tick cannot raise the largest cost. $E^1$ and $E^2$ only relabel $p$ and $n$, and other targets only change $E^{T+1}$. For $T\le5$ every field word leaves a state of cost 4. For $T=7$ there remain 926 of the $16^6$ field words, which are 238 up to rotation, and for $T=8$ none. By this computation $M(4,T)\le3$ for all $T\ge8$, and Theorem D(4) does not extend to four axes. The search is too long for the program of this note and is not repeated there. It was done with two compiled programs that were written independently and agree. They are not part of this directory, so the bound rests on a computation that a reader has to redo from the description above. For $d\ge5$ and $T\ge4$ nothing beyond $M(d,T)\le d$ is known here.
- **The rest state for $d\ge4$.** The formula of Theorem E(1) fails there, and no replacement is proved. For $d=4$ the program computes the costs for $T=1,\dots,8$. The target $1010$ costs 2 up to $T=6$ and 1 for $T=7$ and 8.

The cost counts flipped bits. The note makes no statement about the physical reading that the book gives to it.

## 14. Finite checks

The proofs above do not use a computer. The program tests the statements directly on the definition of the cell. It needs only the Python standard library, reads no files and works with integers. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch38-structure-theorems/feistel-cell-cheapest-steering-masks.py
```

It prints one line per check and ends with `69 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 10 seconds of processor time. Inputs called sampled come from a pseudo-random generator with a fixed seed.

| Statement | Range checked |
| --- | --- |
| Lemma 2, Lemma 3 | All 16 cases. All positions for $d\le12$ |
| Theorem A | All masks for: all states and fields with $d=1,2$; all 4096 states with $d=3$, zero fields and one sampled pair of fields each; all $(x^1,u)$ with $d=4$; all $x^1$ and 24 sampled words with $d=5$. The complete sets of cheapest masks are compared. Also all 16 wirings of two axes |
| Corollaries 1 and 2 | All 512 pairs $(x^1,u)$. Budgets $0\le B_0\le60$. The states 64, 2688, 2712, 2714 of the book and $(7,0,42)$ |
| Theorem B | All sequences of masks from sampled states and fields for $(d,T)=(1,5),(2,2),(2,3),(3,2),(3,3),(4,2)$, with number, least cost and number of cheapest sequences for every path |
| Proposition 1 | All 4096 pairs of masks |
| Theorem C | Two ticks: all starts for $d=1,2$, six sampled starts for $d=3$. Three ticks: all triples of masks from sampled starts, $d\le3$ |
| Theorem D(1) | Comparison with a search over all states for 84 sampled cases with $d\le4$, $T\le3$. Agreement with D(3) on 24 axes |
| Theorem D(2), D(3) | All states and targets with zero fields for $d\le4$ and $T\le3$. The two masks of Section 8 for all states and targets, $d\le3$. Cost $d$ in the rest frame for $d\le12$, $T=2,3$ |
| Theorem D(4) | Cost exactly $d$ in the rest frame for $d\le3$ and $T\le80$. All steps of the case analysis in Section 10 |
| Theorem E | All targets for $d\le3$, $T\le12$. The table of single flips for $2\le d\le10$. Part 2 for $4\le d\le8$. All sequences of cost 1 for $T=3$ |

The following results were computed only. They are not proved here.

- For $d=3$ and zero fields the largest cost over all states and targets is 4, 3, 3, 3, 3, 3 for $T=1,\dots,6$ and 2 for $7\le T\le24$. By waiting one tick it can never increase with $T$, so it is at most 2 for all $T\ge7$. So the value 3 at late times in Theorem D(4) needs fields that are not 0.
- For $d=3$, $T=3$ the largest cost over states and targets is 3 for each choice of the fields.
- For $d=4$ and zero fields the largest cost is 6, 4, 4, 4, 4, 4, 3 for $T=1,\dots,7$. For $T=7$, $E^4=1111$ and all other fields 0, the state $(1111,1111,(3,3,3,3))$ needs cost 4 to arrive at $1111$, and it is the only such state.
- For $d=4$ the target $1111$ in the rest frame of Section 9 costs 3 for $4\le T\le21$ and 2 for $22\le T\le30$.
- From the rest state of the 12-bit cell there are nine cheapest pairs of masks for $q=7$ at $T=2$: $(2,8)$, $(6,0)$, $(8,32)$, $(10,0)$, $(24,0)$, $(32,2)$, $(33,0)$, $(34,0)$, $(40,0)$.

The checks do not cover all fields for $d\ge3$, larger numbers of masks in Theorem B, or arrival times beyond those listed. For these the evidence is the written proof. The proofs have not been checked by a proof assistant.
