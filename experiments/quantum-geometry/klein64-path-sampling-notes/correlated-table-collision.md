# Collisions of two correlated registers with compatible marginals

This note supports two sentences of Appendix J.2 ("One table for three mirrors"): that a rational joint state of rank two reaches $q=0$ at depth three, and that $q_*$ is the infimum over rational separable states and over rational states with positive partial transpose (PPT). Program: [correlated-table-collision.py](correlated-table-collision.py).

## Definitions

Let $n=2^L$ and label the basis by $\mathbb F_2^L$. A *compatible table* is a real symmetric positive semidefinite $n\times n$ matrix $A$ of trace one such that $A_{xy}$ depends only on the unordered triple $\lbrace x,y,x+y\rbrace$. In particular $A_{0x}=A_{xx}$. Let $\tau$ be a state of two registers of size $n$ whose two marginals are compatible. The registers may be correlated. The collision probability is $q(\tau)=\sum_i\tau_{ii,ii}$. For $n=8$ let $q_*$ be the minimum of $q$ over PPT states.

## Theorem 1

*For $n=2,4$ no such state has $q=0$. For every $n\ge8$ there is a rational one of rank two. It is entangled.*

**Proof for $n=2,4$.** Let $s=\sum_ie_i$ and $S=\frac12(|0\rangle\langle s|+|s\rangle\langle0|)$. For a compatible table $\operatorname{tr}(SA)=\sum_xA_{0x}=\sum_xA_{xx}=1$. So $T=S\otimes1+1\otimes S$ has expectation 2. If $q=0$, then $\tau$ is supported on the span of the vectors $|xy\rangle$ with $x\ne y$. Split these into the pairs with exactly one zero and the pairs with none. For $n>2$, the operator $T$ restricted to this span is

$$
\begin{pmatrix}1&R/2\\R^{\mathsf T}/2&0\end{pmatrix},
$$

where $R$ has entries 0 and 1, row sums $n-2$ and column sums 2. By the Cauchy–Schwarz inequality $\lVert R\rVert\le\sqrt{2(n-2)}$. So the largest eigenvalue is at most $\frac12\bigl(1+\sqrt{1+2(n-2)}\bigr)=\frac12(1+\sqrt{2n-3})$. For $n=4$ this is less than 2, a contradiction. For $n=2$ the second group is empty and the restriction is the identity, which also contradicts expectation 2.

**Construction for $n\ge8$.** Let $C_t$ be the $n\times n$ matrix with zero diagonal, entries $t$ at $(0,i)$ and $(i,0)$ for $i\ne0$, and entries 1 at all other places. Read it as a vector $|C_t\rangle=\sum(C_t)_{ij}|ij\rangle$. Take the normalisation of

$$
(n-6)\,|C_1\rangle\langle C_1|+|C_2\rangle\langle C_2| .
$$

It has rank 2 and $q=0$. Each $C_t$ is symmetric, so both marginals are proportional to $(n-6)C_1^2+C_2^2$. The entries of $C_t^2$ are $(n-1)t^2$ at $(0,0)$, $(n-2)t$ at $(0,i)$, $t^2+n-2$ at $(i,i)$, and $t^2+n-3$ at $(i,j)$ for distinct nonzero $i,j$. The difference between the entries at $(0,i)$ and $(i,i)$ is $(n-2)t-t^2-(n-2)$. It is $-1$ for $t=1$ and $n-6$ for $t=2$. With the weights $n-6$ and $1$ it cancels. The entries at distinct nonzero pairs are all equal. So the marginals are compatible. For $n=8$ the normaliser is 210 and the entries are $42/210$ at the origin, $24/210$ at $(0,i)$ and $(i,i)$, and $21/210$ elsewhere.

The partial transpose has diagonal entries $\tau_{00,00}=\tau_{ii,ii}=0$ and the off-diagonal entry $\tau_{0i,i0}>0$ between $|00\rangle$ and $|ii\rangle$. For $n=8$ it is $1/35$. So the partial transpose is not positive and the state is entangled. $\square$

## Theorem 2

*For $n=8$ there are separable states with rational entries and compatible marginals whose collision probability is arbitrarily close to $q_*$. So $q_*$ is the infimum over rational separable states and over rational PPT states.*

The program and proof use one published fact. The [interval certificate for $q_*$](https://github.com/the-omega-institute/trureturing-experiments/tree/20b2b2aa30712a05a4b69bbb8a842ab1dcac6d55/experiments/octarcon-ppt-total-collision) shows that $q_*$ is attained by the following separable state. Choose a nonzero label $j$ uniformly. Let $x$ have the entries $a$ at $0$, $b$ at $j$ and 1 elsewhere, and let $y$ have the entries $c$, $d$ and 1. Prepare the normalised product $x\otimes y$ and exchange the registers with probability $1/2$. The real parameters satisfy

$$
\frac{a(a+b+6)}{a^2+b^2+6}+\frac{c(c+d+6)}{c^2+d^2+6}=2 .
$$

**Proof.** Use rational parameters near these. The state is rational, because the projector on a rational vector is rational. Its two marginals are equal. By the average over $j$, all entries at $(0,i)$ agree, all entries at $(i,i)$ agree, and all entries at distinct nonzero pairs agree. Such a matrix of trace one is compatible exactly if $f=\operatorname{tr}(SA)=\sum_xA_{0x}$ equals 1. Here $2f$ is the left side of the displayed equation, so $f\to1$.

If $f>1$, mix with the state that puts both registers in the same uniformly chosen nonzero label. Its marginals have the same three-valued form and $\operatorname{tr}(SA)=0$. If $f<1$, mix with the state in which both registers are in the ray $(3,1,1,1,1,1,1,1)$. Its marginals also have this form, with $\operatorname{tr}(SA)=3\cdot10/16=30/16$. In both cases exactly one rational weight makes the expectation of $S$ equal to 1, and this weight tends to 0 as $f\to1$. The result is separable, rational and has compatible marginals. Its collision probability tends to $q_*$. Every separable state is PPT, and $q_*$ is the minimum over all PPT states. $\square$

[A further note](irrational-collision-minimum.md) shows that $q_*$ is irrational, so the infimum is not attained by a rational matrix.

## What the program checks

It recomputes the marginals for $n=8,16,32$, the rank and the entry $1/35$. It checks the block form of $T$ for $n=4,8$ and the case $n=2$. For Theorem 2 it rounds the published parameters to 3, 6, 12 and 24 decimals, with and without a small shift, applies the correction exactly and compares the result with the published interval for $q_*$.

First posted as a discussion comment on the book repository.
