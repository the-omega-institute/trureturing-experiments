# Unordered records that still depend on an undecided plateau

Supports §30.12.1 of *Geometric Intuition for Quantum Computing*: the two-frame count after the paragraph on a single undecided least-common-multiple plateau (the criterion that an extreme lies on the plateau, the counts $5+11-3=13$, $8+20-4=24$ and $14$).

## Setting

Fix a layer $[X,2X)$ of sentinel-$1$ addresses, $X=64^t$. Suppose the first-minimum index $J(L_q)$ of the endpoints is known to be $j$ for every $q<A$ and $j+1$ for every $q>B$, and that the integers of the plateau $I=[A,B]$ share one index, not yet decided between $j$ and $j+1$. A finite unordered record allows a set $S$ of addresses; its least and greatest elements $q_-$, $q_+$ come from taking the smaller, respectively larger, digit $8i+j$ or $8j+i$ in every slot, and both are compatible addresses. The *reachable index set* of the record is $\{J(L_q):q\in S\}$.

## Lemma 1. The criterion

The reachable index set depends on the plateau's index exactly when $q_-\in I$ or $q_+\in I$.

*Proof.* If $q_+<A$ or $q_->B$, all of $S$ lies on one side of $I$ and the set is $\{j\}$ or $\{j+1\}$. If $q_-<A$ and $q_+>B$, the two extremes already give $j$ and $j+1$, and the plateau adds nothing new. If $q_-\in I$, every element of $S$ lies in $I$ or to its right; with plateau index $j+1$ the set is $\{j+1\}$, while with index $j$ it contains $j$. If $q_+\in I$, every element lies in $I$ or to its left, and symmetrically index $j$ gives $\{j\}$ while $j+1$ adds $j+1$. $\square$

## Proposition 2. The two-frame counts for $I=[4139,4152]$

Take $t=2$, $X=4096$ and mask the plateau $I=[4139,4152]$. An address $4096+64a+b$ lies in $I$ exactly when $a=0$ and $43\le b\le56$. An extreme has first digit $0$ only for the slot $\{0,0\}$, so the first slot must be $\{0,0\}$. For the second slot $\{i,l\}$ with $i\le l$:

- the least digit $8i+l$ lies in $[43,56]$ for $\{5,5\},\{5,6\},\{5,7\},\{6,6\},\{6,7\}$ (five slots);
- the greatest digit $8l+i$ lies in $[43,56]$ for $\{3,5\},\{4,5\},\{5,5\}$, the seven slots $\{i,6\}$ with $i\le6$, and $\{0,7\}$ (eleven slots);
- both lie there for $\{5,5\},\{5,6\},\{6,6\}$ (three slots).

So $5+11-3=13$ of the $36^2$ equally weighted unordered records are affected. Drawing the $64^2$ ordered histories uniformly and then erasing the orientation weights a diagonal slot by $1$ and the others by $2$, which gives $8+20-4=24$ of $4096$. With the actual orientation the affected addresses are the $B-A+1=14$ integers of $I$, so $14$ of $4096$. $\square$

The count uses only the interval $I$. That the masked index is in fact $0$ comes from the rational endpoint reader of §22.4, and is not used here.

## What the program checks

`lcm-plateau-records.py` uses only the Python standard library. For each of the $1296$ two-frame records it lists all compatible addresses, checks that the reachable index set changes with the plateau index exactly under the criterion of Lemma 1, and recounts the three numbers of Proposition 2.
