# Three outcome probabilities from integer amplitudes

Supports §30.12.1 of *Geometric Intuition for Quantum Computing*: the paragraph on preparing the two frame-selection probabilities with one eight-level state (eight basis states always suffice and are sometimes needed, the example $15,16,33$, the denominator $64$, and five amplitudes for dyadic probabilities in an open set).

## Setting

A normalized pure state with integer amplitudes is measured once in a fixed basis, and the basis states are split into three disjoint outcome groups. The probability of a group is the sum of the squares of its amplitudes divided by the total. To realize prescribed positive rational masses, write them as a primitive integer ratio $m_1:m_2:m_3$. We need an integer $t\ge1$ and a representation of each $tm_i$ as a sum of nonzero integer squares; the number of basis states used is the total number of squares. Let $s(n)$ be the least number of nonzero squares with sum $n$: it is $1$ for squares, $2$ for other sums of two squares, $4$ for $n=4^a(8b+7)$ (Legendre) and $3$ otherwise. Call a product $n$ *bad* when $n=4^a(8b+7)$. A positive rational is a sum of three rational squares exactly when its square class has no representative of this form, and a sum of two rational squares exactly when its squarefree part has no prime $\equiv3\pmod4$.

## Proposition 1. Eight basis states always suffice

*Some pair is good.* If all three pairwise products were bad, the $2$-adic valuations of the masses would have pairwise even sums, hence equal parity, and their odd parts $U_i$ would satisfy $U_1U_2\equiv U_1U_3\equiv U_2U_3\equiv7\pmod8$. The first two give $U_2\equiv U_3\pmod8$, so $U_2U_3\equiv U_2^2\equiv1\pmod8$, a contradiction.

*Construction.* Let $m_1m_2$ be good and take $t=m_1$. Then $tm_1=m_1^2$ is one square, $tm_2=m_1m_2$ needs at most three and $tm_3$ at most four, eight in all. $\square$

## Proposition 2. The masses $15:16:33$ need eight

The amplitudes $(3,2,1,1)\mid(4)\mid(5,2,2)$ have square sums $15,16,33$, so eight suffice. Suppose some $t$ and at most seven squares realize $15t,16t,33t$.

The square classes of the pairwise products $15\cdot16$, $16\cdot33$, $15\cdot33$ are $15$, $33$, $55$, each with a prime $\equiv3\pmod4$ to an odd power. If two groups used at most two squares each, the product of their sums would be a sum of two squares by the two-square identity, and dividing by $t^2$ would make the corresponding class a sum of two rational squares. So at most one group uses two or fewer squares, and with at most seven squares in all the sizes are $1,3,3$.

Let the single-square group have mass $u$, so $tu=z^2$, and let $v$ be another mass, whose group uses three squares. Then $tv=(z/u)^2uv$, so $uv$ is a sum of three rational squares. For $u=16$ take $v=15$, for $u=15$ take $v=16$, and for $u=33$ take $v=15$: the classes are $15$, $15$ and $55$, all $\equiv7\pmod8$, so none is a sum of three rational squares. This contradiction shows that seven basis states never suffice. $\square$

## Proposition 3. Smaller dyadic denominators need at most seven

For every primitive triple of positive integers with sum $4$, $8$, $16$ or $32$, the program finds a multiplier $t\le256$ with $\sum_is(tm_i)\le7$. Together with Proposition 2 this shows that $64$ is the least power of two that can force eight basis states. $\square$

## Proposition 4. Five amplitudes for dyadic probabilities in an open set

*Four are not enough.* Among four integers without a common factor at least one is odd. Their square sum is odd with one or three odd entries, $\equiv2\pmod4$ with two, and $\equiv4\pmod8$ with four. So the $2$-adic valuation of the total is at most $2$, and any dyadic group probability has reduced denominator at most $4$; these miss every small enough open set.

*Five are enough.* Let $(p,q,1-p-q)$ be an interior point and $N=2^k$, $k\ge2$, large. Let $a$, $b$ be the largest odd integers below $N\sqrt p$, $N\sqrt q$. Then $a^2+b^2\equiv2\pmod8$ and $N^2\equiv0\pmod8$, so $m=N^2-a^2-b^2\equiv6\pmod8$ is positive and not bad, hence $m=c^2+d^2+e^2$. The groups $(a)\mid(b)\mid(c,d,e)$ give dyadic probabilities within $4/N$, $4/N$ and $8/N$ of the target, since $N^2p-a^2<4N\sqrt p$. So every nonempty open set of the simplex contains such a point. $\square$

## What the program checks

`three-outcome-integer-amplitudes.py` uses only the Python standard library. It checks the example and the obstruction classes, confirms that no multiplier up to $20000$ realizes $15:16:33$ with fewer than eight squares, checks Proposition 1 on all triples with entries up to $40$, searches all primitive dyadic triples with sum at most $32$, checks the valuation bound on all primitive quadruples with entries in $[-9,9]$, and runs the construction of Proposition 4 at $N=2^{12}$ on a grid of targets. It also checks that $(109)\mid(101)\mid(1013,18,1)$ has total $1024^2$.
