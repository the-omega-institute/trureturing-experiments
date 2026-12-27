# No anchor is orthogonal to a completing line

Supports Appendix J.3.2, statement and proof of `prop-seven-slot-four-cycle-rational-table`: in a rational table that keeps the four given readings of one of the three original four-cycles, for any of the four ratios and two signs, the twenty-one pairwise inner products of the seven slots are nonzero, so all $49$ readings of the seven-by-seven table are strictly positive.

## 1. Reduction

The notation is that of [rational-four-cycle-tables.md](rational-four-cycle-tables.md), Section 1. By its Proposition 2, no two anchors and no two completing lines of a rational table are orthogonal. It remains to show that no anchor is orthogonal to a completing line.

By [four-cycle-real-components.md](four-cycle-real-components.md), a rational anchor on the feasible arc exists at most on the ten branches of type A and the three of type C. On the other eleven branches there is no rational table at all.

A *marking* is a branch together with the anchor that is orthogonal to a completing line. As in Section 4 of rational-four-cycle-tables.md, exchange the two missing edges if needed so that the marked anchor lies in the second pair $\{k,l\}$. The program numbers the $96$ markings $k=1,\dots,96$ in the order of the loops over $j=2,3,4$, the four ratios, the signs $+,-$, the exchange flag and the marked anchor. On a marking with the exchange flag set, the scaled Gram matrix is written in the order $(k,l,1,j)$, so the variable of the minors is the entry on edge $kl$. The $52$ markings on the branches of type A and C are kept.

In the coordinates of a marking write $F(x,y)=0$ for the anchor curve, $y$ for the missing entry of the first pair, $D_1(y),D_2(y)$ for the two minors of order three (leading coefficient $-1$), $g=\det T$, and $L=-rf_i$ with $f_i=b_i^{\mathsf T}(T^2-2T+(\det T)I)b_i$. The program checks that $L$ is a quadratic in $y$ with leading coefficient $\tfrac13$.

## 2. Two square classes

By Section 4 of rational-four-cycle-tables.md, a rational line on the cone $K$ orthogonal to $b_i$ exists exactly when $-f_i/(\det q\,\det T)$ is a square, where $\det q=D_1/r$ or $D_2/r$. Since $D_1D_2$ is a square, $D_1$ and $D_2$ have one square class $b$. At a feasible anchor $D_1>0$ and $g=\det T>0$, because $D_1/r$ is a Gram determinant and $T$ is positive definite. So there are positive squarefree integers $b,d$ with
$$bD_1,\quad bD_2,\quad dg,\quad bdL\quad\text{all squares.}\tag{1}$$

## 3. The class $b$

Scale $D_1,D_2$ to integral quadratics $u,w$ with leading coefficient $-1$ by $y\mapsto y/\lambda$, $\lambda=2\operatorname{lcm}$ of the denominators of their coefficients. If $p\nmid R=\operatorname{Res}(u,w)$, then at a non-integral argument both have even valuation, and at an integral argument they are not both divisible by $p$ while their product is a square, so again both valuations are even. So $b\mid\operatorname{rad}R$. Completing the square, $u=M-(y-u_1/2)^2$, and $bu=\square$ requires $(-b,M)_p=1$ at every $p$; likewise for $w$. The program lists the divisors of $\operatorname{rad}R$ that pass these Hilbert symbols at the primes of $2MNR$.

## 4. The class $d$

Let $\Sigma_0$ consist of $2,3,73$, the primes of the ratio $r$ and the primes of the denominators of the coefficients of $F,g,L,D_1,D_2$. Let $p\notin\Sigma_0$ with $v_p(g)$ odd.

*Both coordinates are integral.* If both were non-integral, the term $x^2y^2$ of $F$ would dominate. If exactly one is non-integral, $g=-\tfrac13(x^2+y^2)+(\text{terms of degree at most one})$ has even valuation.

*First divisibility.* If $p\nmid\operatorname{Res}(D_1,D_2)$, both $D_j(y)$ have even valuation as in Section 3, and $LD_1g=\square$ forces $p\mid L(y)$. Also $p\mid g(x,y)$ and $F(x,y)=0$ give $p\mid R_g(y)$ with $R_g=\operatorname{Res}_x(F,g)$. So $p$ divides the numerator of $N_1=\operatorname{Res}(D_1,D_2)\operatorname{Res}_y(L,R_g)$.

*Second divisibility.* Suppose $p\nmid D_1(y)D_2(y)$. In the basis $b_1,b_2,b_i$ the Gram matrix $q$ is unimodular and the residual matrix $D=Tq^{-1}=\tfrac73q^{-1}-\sum_mW_{mm}c_mc_m^{\mathsf T}$ is integral, $c_m$ being the coordinates of $b_m$. Since $p\mid g$, the reduction of $T$ has characteristic polynomial $z(z^2-3z+e_2)$ with $e_2=\tfrac{11}3-n$ (the second elementary function of the eigenvalues $\tfrac73-\alpha$ of $T$, where the $\alpha$ are the roots of $h$). If $e_2(9-4e_2)\not\equiv0$, the reduction has rank two and simple spectrum, so Lemma 4 of rational-four-cycle-tables.md forces $v_p(\det D)=v_p(g)$ to be even. Hence $p\mid D_1D_2(y)$ or $p\mid\operatorname{Res}_x(F,e_2(9-4e_2))(y)$, and in both cases $p$ divides the numerator of $N_2=\operatorname{Res}_y\bigl(R_g,\,D_1D_2\operatorname{Res}_x(F,e_2(9-4e_2))\bigr)$.

So the support of $d$ lies in $\Sigma_0$ together with the primes of $\gcd(N_1,N_2)$, a nonzero integer on each marking.

## 5. Local conditions

From (1), $dLD_1$ and $dLD_2$ are squares, so the quartics $z^2=dLD_j(y)$ have points over every $\mathbb Q_p$. Writing $3L=(y+c)^2-H$, the square $bdL$ gives $3bd\,((y+c)^2-H)=\square$, so $(3bd,H)_p=1$ at every $p$. Parametrise the conic $z^2=bD_j(y)$ by quadratic forms $(X,Y,Z)(s)$; then $bdL$ is a square exactly when $dU(s)$ is, where $U$ is the quartic $bY^2L(X/Y)$ made integral with squarefree content. So $z^2=dU(s)$ is locally soluble everywhere, and if $p\mid d$ while $p\nmid\operatorname{disc}U$, $p$ does not divide the leading coefficient and $U$ has no root modulo $p$, then $v_p(dU(s))$ is odd for every $s$, so $p\nmid d$. Local solubility is decided by the libpari function `hyperell_locally_soluble`, which works on the smooth model of $z^2=U(s)$ in weighted projective space; the program checks that each quartic it is given is squarefree of degree four. Points at infinity correspond to an infinite coordinate and only weaken the test.

The program applies the local solubility tests at the primes up to $97$ and the support primes below $3000$, the Hilbert symbols at the support primes and the primes of $6H$, and the valuation test at the support primes. This leaves $14$ triples $(k,b,d)$.

## 6. A $p$-adic search

For each of the $14$ triples the Python program covers $\mathbf P^1(\mathbb Q_p)^2$ by the four charts $x$ or $1/x\in p\mathbb Z_p$, $y$ or $1/y\in p\mathbb Z_p$, multiplies the equations by $x^2$, $y^2$ in the inverted charts (which keeps square classes), and lifts residue classes modulo $p,p^2,\dots$ that satisfy $F\equiv0$ and keep $dg,bdL,bD_1,bD_2$ possible squares. A value known modulo $p^n$ is a possible square unless its valuation is odd and below $n$, or its unit part is a nonresidue modulo $p$ (modulo $\min(8,2^{n-e})$ for $p=2$). For thirteen triples no class survives at the level listed in the program, at $p=2,5$ or $13$.

The last triple is marking $88$, the branch $(j,r,s)=(4,\tfrac43,-)$ with the exchange flag set, with $(b,d)=(218447095591,237)$. On the same branch the two minors along the other missing edge have one square class $b'$ as well, and $b'$ lies in the list of eight classes computed for marking $86$ by Section 3. Adding the two conditions $b'D_1'(x)=\square$, $b'D_2'(x)=\square$, each of the eight choices of $b'$ is excluded modulo $2^2$ or $3^8$.

So no marking admits a rational table, and every one of the $21$ inner products between the seven slots of a rational table is nonzero.

## Programs

[anchor-completion-orthogonality.gp](anchor-completion-orthogonality.gp) (PARI/GP 2.15.4) writes the $96$ models, the class lists of the $52$ kept markings and the $14$ candidates, $163$ lines in all, ending with `["end", 52]`. [anchor-completion-orthogonality.py](anchor-completion-orthogonality.py) (Python 3 standard library) reads them, checks the list of candidates, runs the searches of Section 6 and ends with `PASS 21 checks`.
```sh
gp -q anchor-completion-orthogonality.gp > models.log
python3 anchor-completion-orthogonality.py models.log
```
Both run in about half a minute. The computation uses exact arithmetic and local tests only, and its result is unconditional.

First posted as a discussion comment on the book repository.
