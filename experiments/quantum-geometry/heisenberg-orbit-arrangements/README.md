# Heisenberg orbit arrangements, cyclic Fermat arrangements and Klein's arrangement: flatness of the logarithmic Hessian metric

The dual Hesse arrangement \(C_9=(x^3-y^3)(y^3-z^3)(z^3-x^3)\) has a flat logarithmic Hessian metric ([`hesse-nonic-flat-log-hessian`](../hesse-nonic-flat-log-hessian/README.md)). Its nine lines are dual to the nine flexes of the cubics of the Hesse pencil, which form one orbit of the Heisenberg group of level three; they are also the case \(m=3\) of the arrangements \(\prod_{j\bmod m}(x_j^m-x_{j+1}^m)\). This folder classifies the orbits of level three with a flat arrangement, and tests the arrangements that arise in the same way at the neighbouring levels and Klein's arrangement of 21 lines.

- **Proposition 1.** Among the Heisenberg orbits of level three with integer origin of height at most four, and among all orbits over the field with 421 elements, the test of flatness is passed only by the four triangles of the Hesse pencil and by the nine flexes.
- **Theorem 5.** Over the complex numbers the arrangement of a Heisenberg orbit of level three is flat for exactly 93 origins, in 13 orbits: the twelve vertices of the four triangles, the nine flexes, and 72 points on the sides of the triangles whose orbits are again Hesse configurations. Each of the nine flat arrangements of nine lines is \(C_9\) in suitable linear coordinates.
- **Corollary 6.** For \(c\ne0\) the form \((x^3+cy^3)(y^3+cz^3)(z^3+cx^3)\) has a flat logarithmic Hessian metric exactly when \(c^3=-1\).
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

The seven excluded vectors of statement 1 are vertices of two of the triangles and three of the flexes. Statement 2 leaves open the points of \(\mathbb P^2(K)\) that reduce to one of the 21 special points without being equal to one, and the points that are not defined over such a field. Theorem 5 decides all points of \(\mathbb P^2(\mathbb C)\).

### Level three: all complex origins

The residue condition, Proposition D of [`flat-log-hessian-classification`](../flat-log-hessian-classification/README.md), decides every origin. It is used here in the plane of the points \(P\), where it is a statement on centroids.

Let \(\mathcal P\) be a finite set of at least three points of \(\mathbb P^2\) and \(\mathcal A(\mathcal P)\) the arrangement of the lines \(H_P=\{\langle P,\xi\rangle=0\}\), \(P\in\mathcal P\), with unit weights. The lines \(H_{P_1},\dots,H_{P_k}\) pass through one point exactly when \(P_1,\dots,P_k\) lie on one line. For \(Q\in\mathcal P\), the points of \(H_Q\) on other lines of the arrangement correspond in this way to the lines \(m\) through \(Q\) that contain further points of \(\mathcal P\). The *centroid* \(M_m\) of such a line is the centroid of the points of \(\mathcal P\cap m\) other than \(Q\) in an affine chart of \(m\) with \(Q\) at infinity. If \(m\) contains one further point \(R\), then \(M_m=R\); if it contains two, \(M_m\) is the harmonic conjugate of \(Q\) with respect to them.

**Lemma 2.** Let \(Q\in\mathcal P\) and suppose that some line through \(Q\) contains exactly one further point of \(\mathcal P\). Then hypothesis \((G_H)\) of the cited folder holds for \(H=H_Q\). If moreover \(\mathcal A(\mathcal P)\) is flat, the centroids \(M_m\) of all lines \(m\) through \(Q\) that contain further points of \(\mathcal P\) lie on one line, and this line does not pass through \(Q\).

*Proof.* Let \(R\) be the further point, \(\eta\) the point with \(\langle Q,\eta\rangle=\langle R,\eta\rangle=0\), and \(e\) a vector with \(\langle Q,e\rangle=0\), \(\langle R,e\rangle=1\). On the vector space \(H=\ker\langle Q,\cdot\rangle\), with basis \(\eta,e\), the form \(h=\sum_{P\ne Q}\langle P,\cdot\rangle^2/\langle P,X\rangle^2\) at \(X=\eta+se\) has \(h(e,e)=s^{-2}+O(1)\), \(h(\eta,e)=O(1)\) and \(h(\eta,\eta)\to\lvert\mathcal P\rvert-2\) as \(s\to0\), because \(\langle R,\eta\rangle=0\) and \(\langle P,\eta\rangle\ne0\) for \(P\ne Q,R\). Its determinant is \((\lvert\mathcal P\rvert-2)\,s^{-2}+O(s^{-1})\), which is not zero for small \(s\ne0\). This is \((G_H)\).

Fix \(Z\in H\) on no other line of the arrangement. At the point of \(H\) that corresponds to \(m\), the form \(\mu\) of Proposition D is \(\sum_P\langle P,\cdot\rangle/\langle P,Z\rangle=\langle M_m,\cdot\rangle\) with \(M_m=\sum_PP/\langle P,Z\rangle\), the sums over the points \(P\ne Q\) of \(\mathcal P\cap m\). The vectors \(P/\langle P,Z\rangle\) lie in the affine plane \(\langle\cdot,Z\rangle=1\), a chart of the plane in which \(Q\) is at infinity, so \(M_m\) represents the centroid. Proposition D gives a point \(W\) with \(\langle Q,W\rangle\ne0\) and \(\langle M_m,W\rangle=0\) for all \(m\). \(\square\)

**Lemma 3 (polar conic).** Let \(F\) be a ternary cubic form, \(Q\) a point with \(F(Q)=0\), and \(m\) a line through \(Q\) on which \(F\) vanishes at exactly two further points \(A\ne B\). The centroid of \(A\) and \(B\), in a chart of \(m\) with \(Q\) at infinity, is the second point of intersection of \(m\) with the polar conic \(C_Q=\{\sum_iQ_i\,\partial_iF=0\}\). The matrix of \(C_Q\) is \(\tfrac12\partial^2F(Q)\).

*Proof.* Parametrise \(m\) by \(Q+tV\) with \(F(V)\ne0\). Then \(F(Q+tV)=t\,(a+bt+ct^2)\) with \(a=\partial F(Q)V\), \(b=\tfrac12\partial^2F(Q)(V,V)\), \(c=F(V)\), and \(A,B\) are the roots \(t_A,t_B\) of the second factor. By homogeneity \(F((1+\varepsilon)Q+tV)=(1+\varepsilon)^2ta+(1+\varepsilon)t^2b+t^3c\), with derivative \(t\,(2a+bt)\) at \(\varepsilon=0\). So \(C_Q\) meets \(m\) at \(Q\) and at the point with \(1/t=-b/(2a)=\tfrac12(1/t_A+1/t_B)\). For \(\langle Q,Z\rangle=0\) the vector \((Q+tV)/\langle Q+tV,Z\rangle\) equals \((t^{-1}Q+V)/\langle V,Z\rangle\), so \(1/t\) is an affine coordinate of the chart and this point is the centroid. Euler's identity for the linear forms \(\partial_i\partial_jF\) gives \(\sum_kQ_k\,\partial_k\partial_i\partial_jF=\partial_i\partial_jF(Q)\). \(\square\)

**Theorem 5.** Let \(O\in\mathbb P^2(\mathbb C)\). The arrangement \(\mathcal A(O)\) is flat if and only if the orbit of \(O\) has three points or is a Hesse configuration, that is, nine points with twelve collinear triples. This holds for exactly 93 origins, in 13 orbits:

1. the twelve vertices of the four triangles, in four orbits; \(N_O\) is the cube of a product of three independent linear forms;
2. the nine flexes, in one orbit; \(N_O\) is \(C_9\) up to a constant factor;
3. 72 further points, 18 on each triangle, in eight orbits. On the triangle \(x_0x_1x_2=0\) they are the points \((1:a:0)\), \((a:0:1)\), \((0:1:a)\) with \(a^9=-1\), \(a^3\ne-1\). There \(N_O\) is, up to a constant factor, the form \(N_c\) with \(c=a^3\), and
\[
 N_c=(\xi_0^3+c\,\xi_1^3)(\xi_1^3+c\,\xi_2^3)(\xi_2^3+c\,\xi_0^3)=C_9(\xi_0,\beta\xi_1,\gamma\xi_2),\qquad c^3=-1,\quad\beta^3=-c,\quad\gamma^3=c^2 .
\]
The orbit consists of the nine flexes of the cubic \(c^2x_0^3-c\,x_1^3+x_2^3=0\).

For every other origin \(\mathcal A(O)\) is curved.

*Proof.* *The pencil.* Every point of the plane lies on a member of the pencil \(F_\lambda=x_0^3+x_1^3+x_2^3-3\lambda x_0x_1x_2\), and the nine base points lie on all members. At a singular point of a member with finite \(\lambda\), \(x_i^3=\lambda x_0x_1x_2\) for all \(i\), which forces \(\lambda^3=1\); so the members other than the four triangles \(\lambda=\infty,1,\omega,\omega^2\) are smooth. The Hessian
\[
 \det\partial^2F_\lambda=-54\lambda^2(x_0^3+x_1^3+x_2^3)+(216-54\lambda^3)\,x_0x_1x_2
\]
is a member of the pencil, different from \(F_\lambda\) when \(\lambda^3\ne1\). So the flexes of a smooth member \(E\) are the nine base points, and \(\det\partial^2F_\lambda(Q)\ne0\) at every other point \(Q\) of \(E\). The shift \(S\) and the map \(T:x_j\mapsto\omega^jx_j\) generate \(H_3\). Each element of \(H_3\) that is not a scalar has its three fixed points at the vertices of one triangle, and no vertex lies on a smooth member, because a vertex lies on its triangle and is not a base point; so \(H_3\) acts on \(E\) without fixed points. An automorphism of order three of an elliptic curve without fixed points is a translation by a point of order three, and no element other than the scalars fixes \(E\) pointwise. With a flex as origin of the group law, the points of order dividing three are the nine flexes, written \(E[3]\), three distinct points of \(E\) are collinear exactly when their sum is zero, and the orbit of \(Q\in E\) is \(Q+E[3]\).

*Smooth members.* Let \(Q\in E\) not be a flex, with orbit \(\mathcal P=Q+E[3]\). A line through \(Q\) contains at most two further points of \(\mathcal P\), and if it contains two, the three points are its whole intersection with \(E\). The lines through \(Q\) with two further points \(Q+t\), \(Q+t'\) correspond to the pairs with \(t+t'=-3Q\). If \(3Q\notin E[3]\) there is no such pair. The orbit has no collinear triple, the centroids of Lemma 2 are the other eight points of \(\mathcal P\), and these are not collinear because a line meets \(E\) in at most three points. If \(3Q=s\in E[3]\) with \(s\ne0\), the pairs are \(\{t,-s-t\}\) with \(t\ne0,s,-s\). They give three lines \(m_1,m_2,m_3\), the lines to \(Q+s\) and \(Q-s\) contain one further point each, and the orbit has nine collinear triples. By Lemma 3 the centroids of \(m_1,m_2,m_3\) are three distinct points of the conic \(C_Q\), which is irreducible because \(\det\partial^2F_\lambda(Q)\ne0\); they are not collinear. In both cases \(\mathcal A(Q)\) is curved by Lemma 2.

*Triangles.* The matrices \(\Phi=(\omega^{jk})_{j,k\in\mathbb Z/3}\) and \(\Delta=\operatorname{diag}(1,1,\omega)\) satisfy
\[
 \Phi S=T\Phi,\qquad\Phi T=S^{-1}\Phi,\qquad\Delta T=T\Delta,\qquad\Delta S=\omega^2\,TS\Delta .
\]
For \(g=\Phi,\Delta\) the orbit of \(gO\) is therefore the image of the orbit of \(O\), and \(N_{gO}(\xi)=N_O(g^{\mathsf T}\xi)\) up to a constant factor, so \(\mathcal A(gO)\) is flat exactly when \(\mathcal A(O)\) is. The four triangles are the sets of fixed points of \(T\), \(S\), \(TS\), \(T^2S\). \(\Phi\) maps the fixed points of \(S\) to those of \(T\), and \(\Delta\) permutes the fixed-point sets of \(S\), \(TS\), \(T^2S\) cyclically. It suffices to treat the triangle \(x_0x_1x_2=0\) and, after a shift, a point \(O=(1:a:0)\) with \(a\ne0\). Its orbit consists of the points \((1:\omega^ka:0)\), \((\omega^ka:0:1)\), \((0:1:\omega^ka)\), and \(N_O=N_c\) up to a constant factor with \(c=a^3\), because \(\prod_k(u+\omega^kv)=u^3+v^3\). The three orbit points on one side are collinear, two points of one side and a point of another side are not, and points \((1,\omega^ia,0)\), \((\omega^ja,0,1)\), \((0,1,\omega^ka)\) on the three sides have determinant \(-1-\omega^{i+j+k}a^3\).

If \(a^9\ne-1\) this determinant is never zero and the orbit has three collinear triples. The lines from \(Q=O\) to the six orbit points on the other two sides contain one further point each, and these six points are not collinear. By Lemma 2 the arrangement is curved.

If \(a^9=-1\), then \(c^3=-1\) and the orbit has twelve collinear triples. For \(y=(\xi_0,\beta\xi_1,\gamma\xi_2)\) with \(\beta^3=-c\), \(\gamma^3=c^2\),
\[
 y_0^3-y_1^3=\xi_0^3+c\,\xi_1^3,\qquad y_1^3-y_2^3=-c\,(\xi_1^3+c\,\xi_2^3),\qquad y_2^3-y_0^3=c^2(\xi_2^3+c\,\xi_0^3),
\]
and \(-c^3=1\), which is the identity of statement 3; a linear change of coordinates preserves flatness. The points of a diagonal cubic on the coordinate triangle are its flexes, and those of \(c^2x_0^3-c\,x_1^3+x_2^3\) are the orbit. The values \(a^3=-1\) give the flexes of the pencil. Each side carries six points with \(a^9=-1\), \(a^3\ne-1\), each triangle 18, and the four triangles 72.

*Remaining orbits.* The orbits of three points and the orbit of the flexes are flat for the reasons given under *Level three*. An orbit of nine points has 0, 3, 9 or 12 collinear triples, and 12 in exactly the flat cases. \(\square\)

**Corollary 6.** For \(c\in\mathbb C\), \(c\ne0\), the form \(N_c=(x^3+cy^3)(y^3+cz^3)(z^3+cx^3)\) has a flat logarithmic Hessian metric if and only if \(c^3=-1\).

*Proof.* \(N_c\) is the form of the orbit of \((1:a:0)\) with \(a^3=c\). \(\square\)

In the coordinate \(u=-x_1/x_0\) of the side \(x_2=0\) the vertices are \(u=0,\infty\), the flexes are the cube roots of unity, and the points of statement 3 are the primitive ninth roots of unity. On a smooth member the points \(Q\) with \(3Q\in E[3]\), \(3Q\ne0\), which are its points of order nine, give orbits with nine collinear triples; these are curved.

Section F of the program sorts all orbits of the plane over the fields with 109 and 127 elements by their number of collinear triples and by the verdict of the test.

| orbits | \(p=109\) | \(p=127\) | verdict |
|---|---|---|---|
| 3 points | 4 | 4 | zero |
| 9 points, no collinear triple | 1110 | 1560 | curved |
| 9 points, 3 collinear triples | 132 | 156 | curved |
| 9 points, 9 collinear triples | 80 | 80 | curved |
| 9 points, 12 collinear triples | 9 | 9 | zero |

The nine orbits in the last row are the flexes and the orbits of the 72 points of statement 3. The program also checks the four matrix identities, the identity \(N_O=\text{const}\cdot C_9(\xi_0,\beta\xi_1,\gamma\xi_2)\) at sample points for the six values of \(a\), and Lemma 3 on the cubic with \(\lambda=2\) for all lines through the point \((1:2:3)\) with two further points. The field with 421 elements contains no \(a\) with \(a^9=-1\), \(a^3\ne-1\), since 9 does not divide 420; over it statement 2 of Proposition 1 finds the flexes as the only orbit of nine points with verdict zero.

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

The conjecture of [`flat-log-hessian-classification`](../flat-log-hessian-classification/README.md) states that a ternary form with flat logarithmic Hessian metric is of reducible type or a power of \(C_9\), and its Problem 3 asks whether in \(n\ge4\) variables every flat form is a product, in disjoint groups of at most three variables, of powers of linear forms, binary forms and copies of \(C_9\). Theorem 5 and Proposition 4 agree with the conjecture: every flat arrangement of Theorem 5 is a product of three independent linear forms or \(C_9\) in suitable linear coordinates, and Corollary 6 decides a one-parameter family of arrangements of nine lines through \(C_9\). Propositions 2 and 3 show that the two families of arrangements that contain \(C_9\) as their member of level three do not produce a flat arrangement of 16, 25 or 36 hyperplanes at the members tested, so they give no counterexample to Problem 3.

## Scope

- The computations are exact in prime fields and in \(\mathbb Z[\alpha]\). A failed test is a proof that the arrangement is curved, by the Lemma. A passed test is evidence only.
- Theorem 5 is proved from Proposition D of the classification folder, for equal weights. The computations of section F agree with it in every case and are not used in the proof. The facts on the Hesse pencil used in the proof, namely its members, the action of the Heisenberg group on a smooth member by translations and the group law of a cubic, are classical and were recalled without opening a source.
- Not covered: members of the families of level four and five whose parameters are not defined over a field \(K\) as above or, at level four, reduce to a degenerate point (the flat members among them form a finite set); orbits of other points at levels four and five; levels above five; cyclic Fermat arrangements with \(m\ge7\); weights other than equal weights; the arrangement of 45 lines of the reflection group of order 2160.
- The incidence numbers of Klein's arrangement were taken from a web search summary of the two cited papers; the papers were not opened. No literature search was made for the statements of this folder.

## Replay

The program uses the Python standard library only and takes about 2 s and 20 MB on a laptop. Its assertions cover the counts and tables above and it ends with `all checks passed`.

~~~sh
python3 -B ch32-heisenberg-orbit-arrangements.py
~~~
