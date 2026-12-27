# Four-cycle readings and the genus-five determinant curve

Supports Appendix J.3.2, proof of `prop-seven-slot-four-cycle-finiteness`: the anchor curve and its branch points (first paragraph), the genus-five determinant cover and the three resultants (second paragraph), and the approximation and local extension (third paragraph).

## 1. Setting

Notation is that of [rational-four-cycle-tables.md](rational-four-cycle-tables.md). The four anchors have squared length $7884$ in the metric $\operatorname{diag}(1,7,7)$, the retention is $97/195$, and four of the six readings $Y_{ij}=\frac3{4753}g_{ij}^2$ are kept: the two deleted edges $1j$ and $kl$ ($\{j,k,l\}=\{2,3,4\}$, $k<l$) have no common end, so there are three four-cycles. The signed inner products on the deleted edges are $x,y$, and the cross block of the kept edges is $\left(\begin{smallmatrix}a&b\\c&d\end{smallmatrix}\right)$ with $a=g_{1k}$, $b=g_{1l}$, $c=g_{jk}$, $d=sg_{jl}$. Every sign choice of the four kept entries is brought to $s=\pm1$ by reversing columns, so each four-cycle gives two sign groups and there are six in all.

**Odd-degree fields.** Let $L\subset\mathbb R$ have odd degree and suppose a fixed state with coefficients in $L$ realizes the four readings. The row sums and diagonal of the state recover its spectral gap, which has degree at most two over $\mathbb Q$ (Appendix J.3.1), so it is rational, and the readings come from the seven-slot rank-three branch with one of the four scales $r\in\{1,772/675,4/3,773/507\}$: a kept edge has signed unit Gram entry $G_{ij}$ with $G_{ij}^2=r\,g_{ij}^2$. The state has coefficients in $L$, so $G_{ij}\in L$ and $\sqrt r=\pm G_{ij}/g_{ij}\in L$. A rational number that is a square in a field of odd degree is a rational square, and the program checks that the three scales $r\neq1$ are not. So $r=1$, the kept signed entries are $\pm g_{ij}$, and the deleted entries $x,y$ lie in $L$.

With $r=1$ the Gram matrix of the four unit anchors has determinant zero:
$$F=(1-x^2)(1-y^2)-(a^2+b^2+c^2+d^2)+2(Ax+By-Cxy)+(ad-bc)^2=0,$$
where $A=ac+bd$, $B=ab+cd$, $C=ad+bc$. Its discriminant in $y$ is $4D_1D_2$ with
$$D_1=1-x^2-a^2-c^2+2acx,\qquad D_2=1-x^2-b^2-d^2+2bdx .$$
For all six groups the program checks that $D_1D_2$ is a squarefree quartic and that $D_1,D_2$ are irreducible quadratics. The leading coefficient of $D_1D_2$ is $1$, so $w^2=D_1D_2$ has two rational points at infinity, and its smooth projective model $E$ is a curve of genus one, birational to $F=0$ by $w=(1-x^2)y-\tfrac12F_1(x)$, where $F_1$ is the coefficient of $y$ in $F$. $D_1$ is the Gram determinant of the first three anchors.

## 2. The determinant cover and the three resultants

Let $T_A$ be the frame operator of the four anchors and
$$h(z)=\det(zI-T_A)=z^3-4z^2+(6-n)z-(4-2n+2t),\qquad n=x^2+y^2+a^2+b^2+c^2+d^2,\quad t=Ax+By,$$
the characteristic polynomial of its nonzero part (Section 1 of [rational-four-cycle-tables.md](rational-four-cycle-tables.md)). The three remaining columns of a completion have frame operator $T_B=\frac73I-T_A$, so $\det T_B=h(\frac73)$. In the basis of the first three anchors, whose metric $q_3$ has $\det q_3=D_1$, a fixed state with coefficients in $L$ gives the coordinates of the three remaining columns as a matrix $Z$ over $L$, and $T_B=ZZ^{\mathsf T}q_3$ gives
$$D_1\,h(\tfrac73)=(D_1\det Z)^2 .$$

**The cover.** On $E$ the function $D_1$ has even order everywhere: its zeros are the branch points of the projection to $x$, where $x-x_0$ is the square of a local parameter, and it has double poles at the two points over $x=\infty$. The function $h(\frac73)$ has eight simple zeros: the program checks that $\operatorname{Res}_y(F,h(\frac73))$, which is the norm of $h(\frac73)$ to $\mathbb Q(x)$ with the factors $1-x^2$ removed, is irreducible of degree $8$ and prime to $(1-x^2)D_1D_2$, so each of its roots is the $x$-coordinate of exactly one simple zero, away from the branch points and from $x=\pm1$. Its poles are double, at the four points $(\infty,\pm1),(\pm1,\infty)$ where $x$ or $y$ is infinite (Section 4 of [rational-four-cycle-tables.md](rational-four-cycle-tables.md)). So $z^2=D_1h(\frac73)$ is a double cover $H\to E$ branched at exactly eight points; it is geometrically connected, and Riemann–Hurwitz gives $2g(H)-2=2\cdot0+8$, so $g(H)=5$.

**The three resultants.** For all six groups the program checks that
$$\operatorname{Res}_y(F,h(\tfrac73)),\qquad \operatorname{Res}_y(F,h(\tfrac43)),\qquad \operatorname{Res}_y(F,\operatorname{disc}_zh)$$
are irreducible over $\mathbb Q$ of degrees $8,8,24$. An irreducible polynomial of even degree has no root in a field of odd degree. So at an anchor over $L$ the residual operator $T_B$ is invertible, $T_B-I$ is invertible ($h(\frac43)=\det(T_B-I)$), and the spectrum is simple.

**Finiteness.** By Faltings' theorem (G. Faltings, *Endlichkeitssätze für abelsche Varietäten über Zahlkörpern*, Invent. Math. 73 (1983), 349–366, [doi:10.1007/BF01388432](https://doi.org/10.1007/BF01388432)) $H(L)$ is finite, so there are finitely many anchors over $L$. At each of them the hypotheses of `prop-seven-slot-oriented-quartic-cover` hold, so the oriented completions of either determinant sign lie on a curve of genus thirteen, which again has finitely many $L$-points. The four anchors and the anchor coordinates of the remaining columns recover the labelled Gram matrix, hence the state, up to finitely many choices of signs and slots.

## 3. Approximation and local extension

**Rank.** For the original signs ($s=+1$) the original anchor $(x_0,y_0)=(g_{1j},g_{kl})$ lies on $F=0$ and $D_1D_2(x_0)$ is a nonzero rational square (checked), so it gives a finite rational point of $E$. With the two points at infinity, $E(\mathbb Q)$ has at least three elements. Torsion of $E(\mathbb Q)$ injects into $E(\mathbb F_p)$ at every odd prime of good reduction (J. H. Silverman, *The Arithmetic of Elliptic Curves*, 2nd ed., Springer 2009, Proposition VII.3.1, [doi:10.1007/978-0-387-09494-6](https://doi.org/10.1007/978-0-387-09494-6)). For each of the three four-cycles the program counts the points of $w^2=D_1D_2$ over $\mathbb F_p$ at the odd primes $p<400$ where the quartic stays squarefree of degree four and finds greatest common divisor $2$. Since $D_1D_2$ is a product of two rational quadratics, the partition of its roots into those of $D_1$ and those of $D_2$ is a rational point of order two of the Jacobian. So the torsion subgroup has order exactly two, and at least one of the three rational points has infinite order: $E$ has positive rank.

**Approximation.** Let $P_0$ be the original anchor and $Q$ a rational point of infinite order. For a finite set $\Sigma$ of primes, every neighbourhood of $P_0$ in $E(\mathbb Q_p)$ contains a coset of an open subgroup of finite index, so a suitable multiple $mQ$ has all its multiples in prescribed small neighbourhoods of $O$ at every $p\in\Sigma$, and $P_0+k\,mQ$ approaches $P_0$ at every $p\in\Sigma$. The even multiples of $mQ$ are dense in the identity component of $E(\mathbb R)$, so the points $P_0+2k\,mQ$ are dense in the real component of $P_0$. The program checks that at $P_0$ the residual operator is positive definite (all coefficients of $h(\frac73+t)$ are positive, so the three roots of $h$ lie below $\frac73$) and that $C\neq0$ ($h(\frac43)\ne0$). Positivity is an open condition, so the real anchors near $P_0$ have real completions.

**Local extension.** At $P_0$ the four columns have completions over $\mathbb R$ and over every $\mathbb Q_p$ ([fixed-four-column-completion.md](fixed-four-column-completion.md)). Let $Z_0$ be such a completion over a local field $K_v$ of characteristic zero, in the basis of three anchors, with residual matrix $D_0=Z_0Z_0^{\mathsf T}$. As the anchor moves, $D$ moves analytically. The map $Z\mapsto ZZ^{\mathsf T}$ has surjective derivative at the invertible $Z_0$ ($dZ=\frac12S Z_0^{-\mathsf T}$ hits any symmetric $S$), so $D=Z Z^{\mathsf T}$ has an analytic solution $Z$ near $Z_0$. The columns of $Z$ must also be unit vectors. Replace $Z$ by $ZO$ with $O$ orthogonal; this keeps $ZZ^{\mathsf T}$ and changes the Gram matrix $B=Z^{\mathsf T}qZ$ to $O^{\mathsf T}BO$. Its trace is $\operatorname{tr}(qD)=3$ for every anchor, so only two of the three diagonal conditions are independent. At $Z_0$, $B$ has unit diagonal and off-diagonal entries $x,y,z$ with $xyz=C\neq0$. For $O=\exp(\Omega)$ with $\Omega$ skew, entries $\Omega_{12}=\alpha$, $\Omega_{13}=\beta$, $\Omega_{23}=\gamma$, the derivative of the diagonal is
$$-2\,(\alpha z+\beta y,\ -\alpha z+\gamma x,\ -\beta y-\gamma x),$$
where $z=B_{12}$, $y=B_{13}$, $x=B_{23}$. These vectors span the plane of sum zero because $x,y,z$ are nonzero. So the implicit function theorem over $K_v$ gives a completion at every anchor close enough to $P_0$ at $v$.

**The infinite family.** Take the rational anchors $P_0+2k\,mQ$ that are close to $P_0$ at the real place and at every $p\in\Sigma$; their six readings $Y_{ij}$ are rational, keep the four-cycle and have local fixed states at $\infty$ and at $\Sigma$. Suppose such six readings had a fixed state over an odd-degree field $L$. As in Section 1 the scale is one and all six signed entries are in $L$ with rational squares, so they are rational. Then $D_1h(\frac73)$ is a rational number that is a square in $L$, hence a rational square, and the anchor lifts to a rational point of $H$ for one of the six sign groups. Each $H$ has finitely many rational points, and they give finitely many sets of six readings. Removing these from the infinite sequence leaves infinitely many six-edge readings with the stated properties.

## Program

[four-cycle-determinant-curve.py](four-cycle-determinant-curve.py) needs python-flint 0.9.0 for factorization over $\mathbb Q$ and arithmetic in $\mathbb F_p[x]$, and uses [four_cycle.py](four_cycle.py) and [seven_slot.py](seven_slot.py).

```sh
python experiments/quantum-geometry/appendix-j-tight-frames/four-cycle-determinant-curve.py
```

It takes under a second and ends with `PASS 45 checks`.

First posted as a discussion comment on the book repository.
