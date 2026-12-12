# Heisenberg orbit arrangements, cyclic Fermat arrangements and Klein's arrangement: curved logarithmic Hessian metrics

The dual Hesse arrangement \(C_9=(x^3-y^3)(y^3-z^3)(z^3-x^3)\) has a flat logarithmic Hessian metric ([`hesse-nonic-flat-log-hessian`](../hesse-nonic-flat-log-hessian/README.md)). Its nine lines are dual to the nine flexes of the cubics of the Hesse pencil, which form one orbit of the Heisenberg group of level three; they are also the case \(m=3\) of the arrangements \(\prod_{j\bmod m}(x_j^m-x_{j+1}^m)\). This folder tests the arrangements that arise in the same way at the neighbouring levels, and Klein's arrangement of 21 lines.

- **Proposition 1.** Among the Heisenberg orbits of level three with integer origin of height at most four, and among all orbits over the field with 421 elements, the test of flatness is passed only by the four triangles of the Hesse pencil and by the nine flexes.
- **Proposition 2.** At levels four and five the orbits of the points \((a,b,c,b)\) with \(2b^4=ac(a^2+c^2)\) and \((0,a,b,-b,-a)\), which in the classical theory are the points of order dividing \(m\) of the elliptic normal curves of degree \(m\), give curved arrangements of 16 and of 25 hyperplanes for every member whose parameters reduce to a nondegenerate point over the field with 421 elements; at level five these are all members with parameters in a subfield of \(\mathbb Q(\zeta_{420})\).
- **Proposition 3.** The cyclic Fermat arrangements \(\prod_{j\bmod m}(x_j^m-x_{j+1}^m)\) with \(m=4,5,6\) are curved.
- **Proposition 4.** Klein's arrangement of 21 lines is curved.

## Setting

For vectors \(a_1,\dots,a_r\) spanning \(\mathbb C^n\) put
\[
 N(x)=\prod_k\langle a_k,x\rangle,\qquad g=-\partial^2\log N=\sum_k\frac{a_k\otimes a_k}{\langle a_k,x\rangle^2},\qquad T_i=\partial_ig=-2\sum_k\frac{a_{k,i}\,a_k\otimes a_k}{\langle a_k,x\rangle^3},
\]
with the bilinear pairing \(\langle a,x\rangle=\sum_ia_ix_i\). By fact 2 of [`flat-log-hessian-classification`](../flat-log-hessian-classification/README.md), \(g\) is flat if and only if \(T_ig^{-1}T_j=T_jg^{-1}T_i\) for all \(i<j\) at the points with \(N\det g\ne0\). The matrices \(T_i\) and \(g\) are symmetric, so \(T_jg^{-1}T_i\) is the transpose of \(T_ig^{-1}T_j\), and the condition says that every \(T_ig^{-1}T_j\) is a symmetric matrix. Repeating every hyperplane the same number of times multiplies \(T_ig^{-1}T_j\) by a constant.

**Lemma (certificate modulo a prime).** Let \(R\subset\mathbb C\) be a subring that is a local ring with maximal ideal \(\mathfrak P\). Let \(a_k\in R^n\) and \(x\in R^n\) be such that every \(\langle a_k,x\rangle\) and \(\det g(x)\) are units of \(R\). If the reduction of \(T_ig^{-1}T_j\) at \(x\) modulo \(\mathfrak P\) is not symmetric for some \(i<j\), then \(g\) is not flat.

*Proof.* The entries of \(g\), \(g^{-1}\) and \(T_i\) at \(x\) lie in \(R\), and reduction modulo \(\mathfrak P\) is a ring homomorphism. A symmetric matrix reduces to a symmetric matrix. \(\square\)

The program works modulo the primes \(421\) and \(100801\), both congruent to \(1\) modulo \(420\), so that the roots of unity of order 3, 4, 5, 6, 7 lie in the prime field. Let \(K\) be a number field with a prime of residue degree one above \(p=421\); every subfield of \(\mathbb Q(\zeta_{420})\) is of this kind. Every prime of \(K(\zeta_{420})\) above it has residue field \(\mathbb F_p\), a point of a projective space over \(K\) has a reduction over \(\mathbb F_p\), and the Lemma applies with \(R\) the localisation of the ring of integers of \(K(\zeta_{420})\) at such a prime: if the reduced arrangement fails the test at a point of \(\mathbb F_p^n\), the original arrangement is curved.

A verdict "zero" below means that every \(T_ig^{-1}T_j\) is symmetric modulo \(p\) at three sample points with \(N\det g\ne0\). It is not a proof of flatness; each arrangement with this verdict is identified and is flat for a stated reason.

## Heisenberg orbits

Let \(\zeta\) be a primitive \(m\)-th root of unity. The Heisenberg group \(H_m\) of level \(m\) acts on \(\mathbb C^m\), with coordinates \(x_j\), \(j\in\mathbb Z/m\), through the shift \(x_j\mapsto x_{j-1}\) and the map \(x_j\mapsto\zeta^jx_j\). For a point \(O\) of \(\mathbb P^{m-1}\) the arrangement \(\mathcal A(O)\) consists of the hyperplanes \(\langle P,\xi\rangle=0\) of the dual space, \(P\) in the orbit of \(O\); the form \(N_O\) is the product over the \(m^2\) images of \(O\).

### Level three

The cubics \(x_0^3+x_1^3+x_2^3=3\lambda x_0x_1x_2\) are invariant under \(H_3\). Their nine common points, the flexes, are the orbit of \((0,1,-1)\), and \(\mathcal A(0,1,-1)\) is \(C_9\). The members \(\lambda=\infty,1,\omega,\omega^2\) are triangles, whose vertices form the four orbits of \((1,0,0)\), \((1,1,1)\), \((1,1,\omega)\), \((1,1,\omega^2)\) with three points each; there \(N_O\) is the cube of a product of three independent linear forms, which is flat. Every other orbit has nine points.

**Proposition 1.**

1. Of the 289 primitive integer vectors \(O\) with coordinates of absolute value at most 4, up to sign, the 282 vectors other than \((1,0,0)\), \((0,1,0)\), \((0,0,1)\), \((1,1,1)\), \((0,1,-1)\), \((1,-1,0)\), \((1,0,-1)\) have a curved arrangement \(\mathcal A(O)\).
2. The plane over \(\mathbb F_{421}\) has 19743 orbits. The 19738 orbits other than the four triangles and the flexes fail the test. Hence \(\mathcal A(O)\) is curved for every point \(O\) of \(\mathbb P^2(K)\) whose reduction is not a vertex of a triangle or a flex.

The seven excluded vectors of statement 1 are vertices of two of the triangles and three of the flexes. Statement 2 leaves open the points of \(\mathbb P^2(K)\) that reduce to one of the 21 special points without being equal to one.

### Levels four and five

*Level four.* The curve
\[
 E_\lambda:\qquad x_0^2+x_2^2=2\lambda x_1x_3,\qquad x_1^2+x_3^2=2\lambda x_0x_2
\]
is invariant under \(H_4\) and under the involution \(\iota:x_j\mapsto x_{-j}\). A point \(O=(a,b,c,b)\) fixed by \(\iota\), with \(ac\ne0\), lies on \(E_\lambda\) if and only if \(\lambda=b^2/(ac)\) and
\[
 2b^4=ac\,(a^2+c^2).
\]
This plane quartic in \((a:b:c)\) is smooth, hence irreducible, and it parametrises the family; on it \(ac=0\) forces \(b=0\). The parameter points with \(b=0\) or \(\lambda^4=1\) are called degenerate.

*Level five.* For \((a:b)\in\mathbb P^1\) the point \(O=(0,a,b,-b,-a)\), which is anti-invariant under \(\iota\), and its orbit lie on the five quadrics
\[
 ab\,x_i^2+b^2x_{i+1}x_{i-1}-a^2x_{i+2}x_{i-2}=0,\qquad i\in\mathbb Z/5 .
\]

In the classical theory of elliptic normal curves, for general parameters these equations define an elliptic curve of degree \(m=4,5\) on which \(H_m\) acts by translations by the points of order dividing \(m\), \(\iota\) is the inversion with respect to the origin \(O\), and the orbit of \(O\) is the set of the \(m^2\) points at which a hyperplane meets the curve with multiplicity \(m\); for \(m=3\) these are the flexes. This description is recalled from the literature (Bianchi; Klein; Hulek, *Projective geometry of elliptic curves*) without opening a source, and it serves as motivation only. The statements below concern the orbits themselves, and the program checks that every orbit point satisfies the displayed equations.

**Proposition 2.**

1. The quartic \(2b^4=ac(a^2+c^2)\) has 392 points over \(\mathbb F_{421}\), which give 100 orbits. The four orbits of the eight degenerate points have four points each and pass the test; the 96 orbits of the 384 nondegenerate points have 16 points each and fail it. Hence \(\mathcal A(a,b,c,b)\) is curved for every point of the quartic over \(K\) with nondegenerate reduction, and the members with a flat arrangement of 16 hyperplanes form a finite set.
2. For all 422 points \((a:b)\) of \(\mathbb P^1(\mathbb F_{421})\) the orbit of \((0,a,b,-b,-a)\) has 25 points and fails the test. Hence \(\mathcal A(0,a,b,-b,-a)\) is curved for every \((a:b)\in\mathbb P^1(K)\), in particular for all rational \((a:b)\), and the set of \((a:b)\in\mathbb P^1(\mathbb C)\) with a flat arrangement is finite.

*Proof.* The Lemma gives the statements over \(K\). The entries of the matrices \(T_ig^{-1}T_j-T_jg^{-1}T_i\) at a fixed point are rational functions on the parameter curve, which is irreducible, and they do not all vanish identically; their common zeros form a finite set. \(\square\)

At a degenerate point over \(\mathbb F_{421}\) the form \(N_O\) is the fourth power of a product of four independent linear forms.

## Cyclic Fermat arrangements

The orbit of \((1,-1,0,\dots,0)\) under \(H_m\) consists of the points \(e_j-\zeta^ke_{j+1}\), and its arrangement is
\[
 F_m=\prod_{j\in\mathbb Z/m}\bigl(x_j^m-x_{j+1}^m\bigr),
\]
with \(m^2\) hyperplanes in \(\mathbb C^m\). \(F_3=C_9\), and \(F_5\) is the member \((a:b)=(0:1)\) of the family of level five.

**Proposition 3.** \(F_4\), \(F_5\) and \(F_6\) are curved.

| \(m\) | hyperplanes | pairs \((i<j,\ r<c)\) with \((T_ig^{-1}T_j)_{rc}\ne(T_ig^{-1}T_j)_{cr}\) at the first sample point | verdict |
|---|---|---|---|
| 3 | 9 | 0 of 9 | flat (\(C_9\)) |
| 4 | 16 | 36 of 36 | curved |
| 5 | 25 | 70 of 100 | curved |
| 6 | 36 | 111 of 225 | curved |

## Klein's arrangement

Let \(\alpha=\tfrac12(-1+\sqrt{-7})\), a root of \(\alpha^2+\alpha+2=0\). Take the 21 vectors
\[
 e_i,\qquad e_i\pm e_j\ (i<j),\qquad (\alpha,\pm1,\pm1),\ (\pm1,\alpha,\pm1),\ (\pm1,\pm1,\alpha)
\]
and, for each vector \(r\), the line \(\sum_i\bar r_ix_i=0\) and the reflection \(s_r(v)=v-2\frac{(v,r)}{(r,r)}r\) of the Hermitian form \((v,r)=\sum_iv_i\bar r_i\). The program checks in exact arithmetic of \(\mathbb Z[\alpha]\):

- each of the 21 reflections permutes the 21 lines \(\mathbb Cr\), so the 21 lines above are the mirrors of 21 reflections that permute them;
- the arrangement has 28 points on exactly three lines, 21 points on exactly four lines and no other multiple point.

Modulo \(100801\) the 21 reflections generate a group of order 336 whose scalar matrices are \(\pm1\). The group \(G\) generated by the reflections is finite, because it permutes the 21 lines and an element fixing all of them is a scalar matrix of determinant \(\pm1\); its matrices have entries in \(\mathbb Z[\alpha,\tfrac12]\), and reduction modulo an odd unramified prime is injective on a finite matrix group. So \(G\) has order 336 and acts on the plane through a group of order 168. The incidence numbers are those recorded for Klein's arrangement of 21 lines in [Klein's arrangements of lines and conics](https://arxiv.org/abs/2211.15309) and [Bounded negativity and arrangements of lines](https://arxiv.org/abs/1407.2966), where the lines are the fixed lines of the 21 involutions of \(\mathrm{PSL}_2(7)\), a group of order 168. The identification of the 21 lines above with Klein's arrangement rests on these data and on the classification of reflection groups, which was not re-examined here.

**Proposition 4.** The logarithmic Hessian metric of this arrangement, with unit weights, is curved: for both embeddings of \(\alpha\) modulo \(100801\) all nine pairs fail at the first sample point.

Klein's arrangement is invariant under its reflections, so it satisfies the residue condition of Proposition D of [`flat-log-hessian-classification`](../flat-log-hessian-classification/README.md) at every line (Remark 2 there). It joins \(A_3\), \(B_3\), \(H_3\), \(G(4,4,3)\), \(G(6,6,3)\) and the Hesse arrangement as a curved reflection arrangement.

## Relation to the classification problem

The conjecture of [`flat-log-hessian-classification`](../flat-log-hessian-classification/README.md) states that a ternary form with flat logarithmic Hessian metric is of reducible type or a power of \(C_9\), and its Problem 3 asks whether in \(n\ge4\) variables every flat form is a product, in disjoint groups of at most three variables, of powers of linear forms, binary forms and copies of \(C_9\). Propositions 1 and 4 agree with the conjecture. Propositions 2 and 3 show that the two families of arrangements that contain \(C_9\) as their member of level three do not produce a flat arrangement of 16, 25 or 36 hyperplanes at the members tested, so they give no counterexample to Problem 3.

## Scope

- The computations are exact in prime fields and in \(\mathbb Z[\alpha]\). A failed test is a proof that the arrangement is curved, by the Lemma. A passed test is evidence only.
- Not covered: Heisenberg orbits of level three whose origin is not defined over a field \(K\) as above or reduces to a special point; members of the families of level four and five whose parameters are not defined over such a field or, at level four, reduce to a degenerate point (the flat members among them form a finite set); orbits of other points at levels four and five; levels above five; cyclic Fermat arrangements with \(m\ge7\); weights other than equal weights; the arrangement of 45 lines of the reflection group of order 2160.
- The incidence numbers of Klein's arrangement were taken from a web search summary of the two cited papers; the papers were not opened. No literature search was made for the propositions of this folder.

## Replay

The program uses the Python standard library only and takes about 2 s and 20 MB on a laptop. Its assertions cover the counts and tables above and it ends with `all checks passed`.

~~~sh
python3 -B ch32-heisenberg-orbit-arrangements.py
~~~
