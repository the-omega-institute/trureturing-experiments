# A branch with dense rational anchors and no rational table

Supports Appendix J.3.2, proof of `prop-seven-slot-four-cycle-metric`, the paragraph on the independent check with missing edges $12,34$, scale one and the lower right cross entry reversed: at most $112$ triples of square classes, excluded by congruences at $2,3,13,19$ in the numbers $74,32,3,3$. The statement in the book that rational anchors are dense on the feasible arc is not proved here.

## Setting

Notation is that of [rational-four-cycle-tables.md](rational-four-cycle-tables.md) with $(j,r,s)=(2,1,-1)$:
$$a=G_{13},\quad b=G_{14},\quad c=G_{23},\quad d=-G_{24},\quad N=a^2+b^2+c^2+d^2,\quad A=ac+bd,\quad B=ab+cd,\quad C=ad+bc .$$
In a rational table the missing entries $x,y$ are rational with $|x|,|y|<1$, $F(x,y)=0$, all seven lines are rational, and
$$g=\det T=h(\tfrac73)=\tfrac{25}{27}-\tfrac n3-2t>0,\qquad n=x^2+y^2+N,\quad t=Ax+By .$$
Write $D(u,v;X)=1-X^2-u^2-v^2+2uvX$. The products $D(a,c;x)D(b,d;x)$ and $D(a,b;y)D(c,d;y)$ are nonzero rational squares, because $4D(a,c;x)D(b,d;x)$ is the discriminant of $F$ in $y$ and symmetrically. The four factors are Gram determinants of three anchors, so they are positive. Let $b_x,b_y,\delta$ be the positive squarefree representatives of the classes of $D(a,c;x)$, $D(a,b;y)$ and $g$.

**Theorem.** No rational table exists on this branch.

## 1. Primes that can divide $\delta$

Let $p\nmid2\cdot3\cdot7\cdot73$, so $a,b,c,d$ are $p$-integral, and suppose $v_p(g)$ is odd.

*$x$ and $y$ are integral.* If neither is, the term $x^2y^2$ of $F$ has strictly the lowest valuation, and $F\ne0$. If exactly one is not integral, the square of it dominates $g$ and $v_p(g)$ is even. So both are integral and $g\equiv0$.

*The reduced frame operator.* The unit anchor Gram matrix $M$ has characteristic polynomial $z\,h(z)$ with $h(z)=z^3-4z^2+(6-n)z-(4-2n+2t)$, and $4-2n+2t$ is the sum of its principal minors of order three.

1. If $\bar M$ has rank less than three, then $4-2n+2t\equiv0$. Adding $g\equiv0$ gives $4+\frac{25}{27}\equiv\frac73n$, so $n\equiv\frac{19}9$, and all minors of order three vanish.
2. If $\bar M$ has rank three, choose an invertible principal block $Q$ of order three. In the basis of these anchors $Q$ is a unimodular metric, all anchors are integral, and $D=TQ^{-1}$ is integral with $DQ=T$. The eigenvalues $\frac73-\lambda$ of $T$ have first two elementary symmetric functions $3$ and $\frac{11}3-n$, and $\det T=g\equiv0$. The matrix $U=\frac73M-M^2$ has entries $\langle a_i,Ta_k\rangle$ and the same rank modulo $p$ as $T$.
   - If the rank is at most one, then $n\equiv\frac{11}3$ and all $2\times2$ minors of $U$ vanish.
   - If the rank is two, Lemma 4 of [rational-four-cycle-tables.md](rational-four-cycle-tables.md) applies, since $v_p(\det D)=v_p(g)$ is odd. So the characteristic polynomial $z\bigl(z^2-3z+\frac{11}3-n\bigr)$ of $\bar T$ equals $z(z-\lambda)^2$. Then $\lambda=\frac32$ and $n\equiv\frac{11}3-\frac94=\frac{17}{12}$.

A principal block suffices in case 2, because a symmetric matrix of rank three has an invertible principal minor of order three.

*Elimination.* In each case $n\equiv n_0$ with $n_0\in\{\frac{19}9,\frac{11}3,\frac{17}{12}\}$, and $g\equiv0$ gives $Ax+By\equiv\frac{25}{54}-\frac{n_0}6$. Together with $F\equiv0$, and the vanishing minors in the two cases of low rank, this is an overdetermined system. The program computes successive resultants over $\mathbb Q$ and the greatest common divisor of their numerators, for both orders of the coordinates. A prime $p\mid\delta$ outside $\{2,3,7,73\}$ divides this number. The result is $1$ for $n_0=\frac{19}9$ and $\frac{11}3$. For $n_0=\frac{17}{12}$ the primes outside $\{2,3,7,73\}$ are
$$13,\quad491,\quad143886045299105408537844883,\quad190778668678913704309109496821973327257 .$$

## 2. The classes $b_x$ and $b_y$

The descent of Section 1 of [four-cycle-branch-classification.md](four-cycle-branch-classification.md) applies on both axes: a prime divisor of $b_x$ divides the resultant of the two integral quadratics, and $(-b_x,m)_p=1$ for $m=(1-a^2)(1-c^2)$ and $(1-b^2)(1-d^2)$. On the axis of $y$ exchange $b$ and $c$. Each axis leaves the two classes
$$219,\qquad257075373113783111 .$$

If one of these four primes $p$ divides $\delta$, then $(x,y)$ reduces to a common zero over $\mathbb F_p$ of the equations for $n_0=\frac{17}{12}$, and there $b_xD(a,c;x)$, $b_xD(b,d;x)$, $b_yD(a,b;y)$, $b_yD(c,d;y)$ are squares or zero. The program finds the zeros by polynomial factorization over $\mathbb F_p$ ($B$ is a unit at these primes). For $b_x=b_y=219$ only $13$ and $190778668678913704309109496821973327257$ pass. For the other three pairs none passes.

So $\delta$ is a product of a subset of $\{2,3,7,73\}$, or of $\{2,3,7,73,13,190778668678913704309109496821973327257\}$ if $b_x=b_y=219$. This gives at most $3\cdot16+64=112$ triples $(b_x,b_y,\delta)$.

## 3. Congruences

For each triple, a rational table gives a point of $\mathbf P^1(\mathbb Q)\times\mathbf P^1(\mathbb Q)$ with $F=0$ at which $\delta g$, $b_xD(a,c;x)$, $b_xD(b,d;x)$, $b_yD(a,b;y)$ and $b_yD(c,d;y)$ are rational squares. The forms have bidegree $(2,2)$, $(2,0)$ or $(0,2)$, so passing from $x$ to $1/x$ multiplies them by squares. The four charts, with $x$ or $1/x\in p\mathbb Z_p$, and $y$ or $1/y\in p\mathbb Z_p$, cover all $p$-adic points. The program lifts residues from $p^n$ to $p^{n+1}$ and discards a residue only if $F\not\equiv0$ or one of the five values cannot be a square given its residue. An empty list proves that the triple has no $p$-adic point. The conditions depend only on the classes of $b_x,b_y,\delta$ in $\mathbb Q_p^\times/\mathbb Q_p^{\times2}$.

| modulus | $2^3$ | $2^4$ | $2^5$ | $2^6$ | $3^6$ | $13$ | $19^2$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| triples excluded | $8$ | $8$ | $22$ | $36$ | $32$ | $3$ | $3$ |

The primes are tried in the order $2,3,13,19$ and each triple is counted at the first one that excludes it: $74+32+3+3=112$. No triple is left. $\square$

The conclusion has no bound on the height of $x,y$ and does not restrict the field of the completing vectors. The branch is also excluded by the reduction modulo seven in [four-cycle-branch-classification.md](four-cycle-branch-classification.md); the argument here uses neither the common metric nor the prime seven.

## Program

[reversed-square-class-cover.py](reversed-square-class-cover.py) needs python-flint 0.9.0 for resultants, proved factorizations and factorization over $\mathbb F_p$.

```sh
python experiments/quantum-geometry/appendix-j-tight-frames/reversed-square-class-cover.py
```

It takes about a minute at most and ends with `PASS 10 checks`.

First posted as a discussion comment on the book repository.
