# Local solubility of the genus-nine anchor covers over the determinant curves

Supports Appendix J.3.2, statement and proof of `prop-seven-slot-four-cycle-metric`: the paragraph on the genus-nine covers $u^2=D_1/b$, $z^2=g/d$. Over the $138$ everywhere locally soluble determinant curves of [four-cycle-determinant-covers.md](four-cycle-determinant-covers.md), exactly $55$ pairs $(b,d)$ give a genus-nine cover with points over $\mathbf R$ and every $\mathbf Q_p$: $48,2,2$ on the three original-scale branches and $2+1$ on $(3,773/507)$ for $b=39,10049$.

## Setting

Notation is that of [four-cycle-determinant-covers.md](four-cycle-determinant-covers.md): on the branch $(j,r)$ the anchor curve $E$ is the curve $F(x,y)=0$ of bidegree $(2,2)$ in $\mathbf P^1\times\mathbf P^1$, $g$ is the residual determinant and $D_1,D_2$ are the principal minors along the missing edge $1j$. A rational table gives a rational point of $E$ at which $D_1$ lies in the class $b$ of Section 1 of that note and $g$ in the class $d$. So it gives a rational point of
$$B_{b,d}:\quad F(x,y)=0,\qquad u^2=D_1(x)/b,\qquad z^2=g(x,y)/d .$$
We speak of its smooth projective model. Since $D_1D_2=w^2$ with $w=(1-x^2)y-B+Cx$ on $E$, the class of $D_2$ equals that of $D_1$ wherever both are nonzero.

The classes are $b=219$ on $(2,1),(3,1),(4,1)$ (on $(3,1)$ the second class $80439$ is excluded in Section 4 of that note) and $b\in\{39,10049\}$ on $(3,773/507)$. The candidate classes $d$ are the $96,2,4,36$ everywhere locally soluble determinant classes of that note. On the last branch the program tests both values of $b$ against all $36$ classes; the survivors lie in the separate lists of $16$ classes for $b=39$ and $28$ for $b=10049$ printed by [four-cycle-determinant-covers.py](four-cycle-determinant-covers.py), so no pair outside those lists is counted.

## 1. Genus nine

The program checks that $D_1D_2$ has degree four and nonzero discriminant, so the two quadratics are separable and coprime. On $E$, which is birational to $w^2=D_1D_2$, all zeros and poles of $D_1$ have even order: the zeros lie over the two roots of $D_1$, where the double cover $x:E\to\mathbf P^1$ ramifies, and the poles lie over $x=\infty$. In $k(x)(\sqrt{D_1D_2})$ the only classes of $k(x)^\times/k(x)^{\times2}$ that become squares are $1$ and $D_1D_2$, and neither $D_1$ nor $D_1/(D_1D_2)=1/D_2$ is a square in $\bar k(x)$, because each has simple roots. So $D_1$ is not a square in $\bar{\mathbf Q}(E)$, and adjoining $u$ gives a geometrically connected unramified double cover $E_b\to E$ of genus one.

The resultant $\operatorname{Res}_y(F,g)$ has degree eight and nonzero discriminant. The coefficient of $x^2$ in $F$ is $y^2-1$ and that of $y^2$ is $x^2-1$, so $E$ meets the lines at infinity in four points, at each of which $x$ or $y$ is a local coordinate with a simple pole; the coefficients of $x^2$ and $y^2$ in $g$ are $-\tfrac13$ and $g$ has no $xy$ term, so $g$ has a double pole at each of these four points and its eight zeros are simple and finite. On $E_b$ the zeros have sixteen simple preimages and the poles remain of even order. Adjoining $z$ gives a double cover of $E_b$ branched at exactly sixteen points, and Riemann–Hurwitz gives $2\cdot9-2=2\cdot0+16$.

## 2. Large primes

Let $S$ be the primes up to $457$, the primes $2,3,7,73$, and the prime divisors of $r$, of the four cross entries and of $A,B,C,N$, of the discriminant of $D_1D_2$, of the leading coefficient of $\operatorname{Res}_y(F,g)$, and of the content of $f-Q^2$, where $f$ is the resultant made monic and $Q$ the monic quartic agreeing with $f$ in its top five coefficients. Let $p\notin S$ with $p\nmid bd$. Then all coefficients are $p$-integral, $E$ is smooth modulo $p$ (a curve of bidegree $(2,2)$ is smooth when its branch quartic $D_1D_2$ is separable), and $D_1,D_2$ are separable and coprime modulo $p$, so the argument of Section 1 shows that $E_b$ is geometrically connected modulo $p$.

The norm of $g$ from $k(E)$ to $k(x)$ is $\operatorname{Res}_y(F,g)/(1-x^2)^2$. If $g$ were a square in $\bar{\mathbf F}_p(E_b)$, it would be a square or $D_1$ times a square in $\bar{\mathbf F}_p(E)$, and its norm would be a square in $\bar{\mathbf F}_p(x)$. Then $f$ would be a square of a monic quartic, necessarily $Q$, and $p$ would divide the content of $f-Q^2$. So the reduction of $B_{b,d}$ is geometrically integral, and its smooth projective model over $\mathbf F_p$ has genus at most nine, since it is branched over $E_b$ at no more than sixteen points.

Hasse–Weil gives at least $p+1-18\sqrt p$ points, which exceeds $64$ for $p\ge461$. Remove the points above the four zeros of $D_1D_2$, the at most eight zeros of $g$ and the four points at infinity of $E$; each has at most four preimages, so at most $64$ points are removed. A remaining point lies above a smooth affine point of $E$ at which $D_1/b$ and $g/d$ are nonzero squares, and Hensel's lemma lifts it to $B_{b,d}(\mathbf Q_p)$.

## 3. Real points

All classes $b,d$ are positive. Each of the four branches has a nonempty feasible real arc (Section 3 of [four-cycle-real-components.md](four-cycle-real-components.md)). On it $D_1>0$, by positivity of the metric of the first three anchors (Section 1 there), and $g>0$, by positivity of the residual (Section 6 of [four-cycle-determinant-covers.md](four-cycle-determinant-covers.md)). So $B_{b,d}(\mathbf R)\ne\emptyset$.

## 4. The remaining primes

For $p\in S$, and for each prime dividing $bd$, the program decides solubility for every pair of $p$-adic square classes of $b$ and $d$ that occurs. It uses three certificates.

1. *A simple ramification point.* If $v_p(d)$ is odd, $v_p(b)$ even, $p>3$ and the coefficients are $p$-integral, a common zero of $F$ and $g$ modulo $p$ with nonzero Jacobian $F_xg_y-F_yg_x$ at which $bD_1$ is a nonzero square lifts by Hensel's lemma to a simple zero of $g$ on $E(\mathbf Q_p)$ with $D_1/b$ a square. It is a smooth point of $B_{b,d}$ with $z=0$.
2. *A point with rational abscissa.* For an integer $x$ with $|x|\le60$ the program tests whether the discriminant of $F(x,y)$ in $y$ and $bD_1(x)$ are nonzero squares in $\mathbf Q_p$ and whether $dg$ is a nonzero square at one of the two roots $y\in\mathbf Q_p$.
3. *Residue balls.* The program covers $\mathbf P^1(\mathbf Q_p)$ by the balls $x\in t+p^n\mathbf Z_p$ and $1/x\in t+p^n\mathbf Z_p$ (with $p\mid t$) and evaluates the bihomogeneous forms on each ball with $p$-adic numbers of absolute precision $n$. The two roots of $F$ in $y$ are written projectively as $(-\beta\pm\sqrt\Delta:2\alpha)$ and $(2\gamma:-\beta\mp\sqrt\Delta)$, where $\alpha,\beta,\gamma$ are the coefficients of $y^2,y,1$; when the square class of $\Delta$ is not determined, $\sqrt\Delta$ is replaced by the $p$-adic zero $O(p^{\lceil e/2\rceil})$, where $e$ is the valuation of the computed $\Delta$, a lower bound for $v_p(\Delta)$ on the ball; it contains $\pm\sqrt\Delta$ whenever $\Delta$ is a square. A square class counts as determined only when the value has relative precision at least one and, for $p=2$ and even valuation, at least three. A ball is discarded when $bD_1$, $bD_2$ or $\Delta$ is a determined nonsquare, or when for each sign some nonzero representative gives a determined nonsquare value of $dg$. It certifies a point when $bD_1$ and $\Delta$ are determined nonzero squares and one representative gives a determined nonzero square value of $dg$. Otherwise it is subdivided. A pair of classes is insoluble when every ball is discarded.

The negative certificates are the $21$ listed in the output: at $p=73$ for the classes $d$ prime to $73$ on $(2,1)$ and $(4,1)$, and on $(3,773/507)$ at $2,13,773$ for $b=39$ and at $3,13,773$ for $b=10049$. All are reached at level five or less. Every other pair of classes has a positive certificate, and the program stops if any pair remains undecided.

The soundness of the ball test rests on the precision tracking of PARI/GP $p$-adic arithmetic: a value computed from inputs known to absolute precision $n$ is correct to its stated precision for every input in the ball.

## 5. The count

Exactly $48,2,2$ pairs survive on $(2,1),(3,1),(4,1)$, and on $(3,773/507)$ exactly two for $b=39$ and one, $d=78$, for $b=10049$, $55$ in all. On the first branch the survivors are exactly the $48$ classes divisible by $73$.

## Program

PARI/GP 2.15.4, run from this directory, since the program reads the candidate lists from [four-cycle-determinant-covers.gp](four-cycle-determinant-covers.gp):

```sh
gp -q anchor-cover-local-solubility.gp
```

It prints one line per decided pair of local classes, the counts per branch and `PASS 20 checks`, and exits with a nonzero status on a failed check or an undecided class. It runs in about two minutes.
