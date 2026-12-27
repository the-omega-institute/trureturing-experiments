# No zero reading in a rational table on a leaf circle

Supports Appendix J.3.2, proof of `prop-seven-slot-leaf-family`, the statement: on the twelve graphs "triangle plus a pendant edge", whatever the parameter height and the sign of the triangle, the seven active slots of any rational probability table have $49$ strictly positive directed readings.

## Setting

With the original sign of the triangle the twelve graphs give the twelve original leaf circles of [leaf_circles.py](leaf_circles.py); with the reversed sign only three of them have a rational leaf ([leaf-family-index.md](leaf-family-index.md), Section 3), the three reversed circles, and the other nine carry no rational table. A rational table at a rational parameter $t$ (including $t=\infty$) has its three completing lines defined over $\mathbb Q$: this is Section 2 of [leaf-height-sieve.md](leaf-height-sieve.md). A directed reading between two of the seven slots is zero exactly when the two lines are orthogonal for the metric $Q$; the seven diagonal readings are positive. Write $M=DQ$, $g=\det M$, $G=z^2g$ and $K=Q-D^{-1}$.

## 1. Anchors with anchors, lines with lines

The six inner products of the four anchors are rational functions of $t$; the program checks on all fifteen circles that their numerators have no rational root and that none vanishes at $t=\infty$.

If $u_5,u_6,u_7$ are $Q$-unit vectors on the completing lines, $D=ZZ^{\mathsf T}$ with $Z=(u_5,u_6,u_7)$, so the nonzero eigenvalues of $DQ$ are those of the Gram matrix $\Gamma=Z^{\mathsf T}QZ$ and $\det(DQ-I)=\det(\Gamma-I)=2xyz$, where $x,y,z$ are the inner products of the three pairs. The program checks that $z^2\det(DQ-I)$ is an irreducible quartic of degree exactly four, so it has no rational zero and does not vanish at infinity. Hence no two completing lines are orthogonal.

## 2. A completing line orthogonal to an anchor

Fix an anchor $a$ and put $n=Qa$. A completing line orthogonal to $a$ is a rational $K$-null line in the plane $n^{\perp}$, so the binary form $K|_{n^\perp}$ must be isotropic over $\mathbb Q$: minus its determinant, which lies in the square class of $-n^{\mathsf T}\operatorname{adj}(K)n$, must be a square. The program checks the identity
$$-n^{\mathsf T}\operatorname{adj}(K)\,n=\frac{X}{g},\qquad X=-\det Q\;a^{\mathsf T}Q\,(M^2-2M+gI)\,a .$$
Let $d$ be the positive squarefree representative of the class of $g(t)$ ($D$ is positive definite, so $g>0$). Then at the parameter $t$ both
$$dG(t)\quad\text{and}\quad dH(t),\qquad H=z^2X,$$
are rational squares. The program checks that $H$ is a quartic, and for the moving anchor that $H$ is a constant multiple of $z^2$, so that $d$ is then the squarefree class of that constant.

**Support of $d$.** Let $p$ not divide $2\cdot3\cdot7\cdot73$, the denominators of $Q$, $z$ and $zA$ ($A$ the matrix of anchors), $\det Q$ and the contents of $G$ and of the discriminant $J$ of the characteristic polynomial of $DQ$ times $z^6$. If $v_p(d)$ is odd, then $v_p(G(t))$ is odd and, by Lemma 5 of [leaf-circle-residues.md](leaf-circle-residues.md) (see Section 1 of [leaf-determinant-twists.md](leaf-determinant-twists.md) for its hypotheses), $t$ must reduce to a common root of the binary forms of $G$ and $zJ$ modulo $p$. As $dH(t)$ is a square, $v_p(H(t))$ is odd too, so unless $p$ divides the content of $H$, $t$ also reduces to a root of $H$. So $d$ is supported on the primes of
$$\text{(the constants above)}\cdot\operatorname{content}(H)\cdot\gcd\bigl(\operatorname{Res}(G,z)\operatorname{Res}(G,J),\ \operatorname{Res}(G,H)\bigr),$$
and the program checks that the two resultants are nonzero.

**Local search.** There are sixty markings (circle, anchor). For each, and each $d$ supported as above, the program searches $\mathbf P^1(\mathbb Q_p)$ (the two charts $t\in\mathbb Z_p$ and $1/t\in p\mathbb Z_p$, refining residue classes) for a $t$ at which $dG(t)$ and $dH(t)$ are both squares in $\mathbb Q_p$, at all primes below $97$ and at the support primes below $5000$. A class is discarded only when the search proves that no such $t$ exists at some prime; when it finds a point or reaches its depth limit it keeps the class. On fifty-nine markings no class survives. On the marking of the original circle with leaf $2$ and centre $4$ and the anchor $4$ (the centre), sixteen classes survive. For each of them either $dG$ or $dH$ takes, at every $t\in\mathbf P^1(\mathbb Q_{137})$ or $\mathbf P^1(\mathbb Q_{1319})$ respectively, a value of odd valuation or a non-residue unit part: every nonzero residue is a non-residue, and at a residue root the derivative vanishes while the value is not divisible by $p^2$, so the valuation is exactly one throughout the residue class. Eight classes are excluded at $137$ and eight at $1319$.

So no completing line is orthogonal to an anchor, and all $49$ readings among the seven active slots are strictly positive, on every circle and at every rational parameter.

## Programs

[leaf-zero-readings.gp](leaf-zero-readings.gp) (PARI/GP 2.15.4) builds the sixty markings, checks the statements of Section 1, the adjugate identity, the shapes of $G$ and $H$ and the resultants, and writes one line per marking ($G$, $H$, the support primes) ending with `["end", 60, 363]`. [leaf-zero-readings.py](leaf-zero-readings.py) (Python 3 standard library) reads them, runs the local search and the final exclusions, and ends with `PASS 20 checks`:
```sh
gp -q leaf-zero-readings.gp > zero.log
python3 leaf-zero-readings.py zero.log
```
Both run in a few seconds. The computation uses exact arithmetic and local tests only; no rank, Selmer group or class group is used.

First posted as a discussion comment on the book repository.
