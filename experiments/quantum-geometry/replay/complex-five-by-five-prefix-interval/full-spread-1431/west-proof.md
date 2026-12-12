# Finite latitude and cubic witnesses at trial 14.31

Assume the top-five sum is at least \(1431/100\) for a Hermitian PSD Gram on \(\mathbb C^5\otimes\mathbb C^5\) with unit complex product cap. As in the pinned portable trial-14.32 proof, use a single fixed least-spread contraction pencil after cap-preserving top-five truncation. Put \(A=69/500\), \(a=3-\tau/5\), and \(B(y)=25((4A)^2-y^2)/24\). R357 uses these comparisons on the 71 panels described in the [joined proof](proof.md). Every schedule row fixes a rational reference mark \(u\) and uses the same Chern crossing argument with positive count reserves. Write \(s=1-A-y\), \(R=s-u+z\), \(W=R-f\), and \(\delta=2-r_1-r_2\), where \(f\) is the smallest unmarked square and \(r_1,r_2\) are the largest two unmarked squares.

The pinned proof gives the marked and first-order secants, quadratic cofactor bounds, and two-harmonic deficit guard. These formulas use \(A\) as an upper bound on \(a\). At the trial in this replay, the reciprocal lemma is evaluated for \(0<v<1/4\) using all six cases for the number of unit entries. The directed choice of \(v\) satisfies \(6v^2>B(y_l)\) on each closed panel \([y_l,y_h]\). The budget after the finite latitude rule uses \(k=1/[9(3+2v)]\). In a cell where the marked terms require a witness, they clip \(z\) to \(z\le Z\). The local lower bound on all perpendicular traces is
\[
T_* = 3-A+(y_l-Z)/4-\sqrt{15Z(2y_h-Z)/16}
\]
when \(Z<y_l\). This follows by subtracting the centered marked entry and the scalar perpendicular compression from the centered marginal norm and applying Cauchy–Schwarz to one direction versus its three companions. When \(T_*>11/4\), testing the marked cost at both \(t=1/4\) and \(t=1/2\) can forbid the entire interval in the perpendicular spectral cube by concavity in \(t\). The trace forces at least three squares above \(1/2\), while \(F\ge1/2>B(y_l)\) forbids a fourth. The inherited panel-wide gap is also accepted for the ordinary quartic witnesses. Cubic comparisons additionally require \(T_*>11/4\).

## Finite moments and retained monomials

In a perpendicular basis beginning with two orthogonal Chern witnesses, let \(x_i\) be the squared side coordinates. The balanced rule has masses \(1/20\) on each of four axes and \(4/5\) on the uniform square vector. The signed-pair rule has masses \(1/20\) on each witness axis, \(1/15\) on \((1/2,1/2,0,0)\), \(5/9\) on \((1/5,1/5,3/10,3/10)\), and \(5/36\) on each of \((1/5,1/5,3/5,0)\) and \((1/5,1/5,0,3/5)\). For both, \(E x_i=1/4\) and \(E x_i x_j=(1+\mathbf 1_{i=j})/20\). Use independent uniform fifth-root phases. At squared latitude \(1/6\) with weight \(24/25\), together with mass \(1/25\) at the marked center, these are the complex five-sphere balanced fourth moments. The lower-degree weights in the minor expansion are \(k,5k,25k\). Distinct holomorphic multiindices are orthogonal since all exponent differences have magnitude below five.

The balanced rule gives \(c_4=(2125/64)k\) for each of the four pure fourth powers and \(c_3=(125/16)k\) for each pure cubic of the two witnesses. The signed-pair rule gives \(c_4=(555/16)k\) and \(c_3=(65/8)k\) for each witness. Here \(c_j=5^j k\,E x_i^j\) for the specified pure powers. Every comparison uses the budget of one rule.

## Cubic witness bound

Write \(M\) for the marked matrix and \(N\) for either perpendicular witness. Take singular coordinates for \(N\), with top diagonal block \(H\) and bottom block \(N_{bb}\). The Chern rank drop gives rank at most one for \(M_{tb}\), so there is a bottom right unit direction \(v\) with \(M_{tb}v=0\). The minimum squared singular value of \(M\) is \(f\), even on a repeated bottom face. Thus \(\|M_{bb}\|_F\ge\|M_{bb}v\|\ge\sqrt f\). The four minors taking the top three rows and columns and one bottom row and column contribute a cubic coefficient in \(M+tN\) equal to the entries of
\[
\det(H)\big(M_{bb}+\operatorname{tr}(H^{-1}M_{tt})N_{bb}\big).
\]
To get degree three, exactly one marked entry and three witness entries occur in the determinant. The block-diagonal witness forces that marked entry to come from the bottom block or from a top diagonal entry. This proves the formula including vanishing bottom witness squares.

Let \(d\) be the top-three deficit, \(p=\det(H)^2\), and \(b=\|N_{bb}\|_F^2=T-3+d\). The marked and witness coefficient directions are orthogonal, so the scalar two-coordinate product cap on a top diagonal entry gives \(|M_{ii}|^2+H_{ii}^2\le1\). For \(d\le d_0<1\), Cauchy–Schwarz and the eigenvalue lower bound \(H_{ii}^2\ge1-d_0\) give
\[
|\operatorname{tr}(H^{-1}M_{tt})|^2\le q_0=\frac{3d_0}{1-d_0},\qquad p\ge1-d_0.
\]
The four pure fourth minors along the witness have squared mass at least \(pb\). Allocate a weight \(\alpha\in(0,c_4]\) of that mass to the cubic comparison and retain the rest for the original four-slice or signed-pair test. On \(d\le d_0\), reverse triangle and minimization over \(\sqrt b\ge0\) give a charge of at least
\[
(1-d_0)\min_{b\ge0}\{\alpha b+c_3[\sqrt f-\sqrt{q_0 b}]_+^2\}
=\frac{(1-d_0)\alpha c_3 f}{\alpha+q_0 c_3}.
\]
For \(d_0\le d\le7/10\), use \(p\ge1-d\) and \(b\ge d-w\), \(w=3-T_*\). When \(w\le d_0\), the product \((1-d)(d-w)\) is concave, so its minimum is at a closed endpoint. When \(w>d_0\), the lower endpoint expression is negative and supplies a trivial lower bound. For \(d\ge7/10\), use \(p\ge1/8\) and \(b\ge7/10-w>0\). Therefore a uniform charge per witness is the minimum of the low-deficit rational bound and the three high-deficit endpoint bounds multiplied by \(\alpha\). Use \(f_l\) in place of \(f\) and maximize this certified lower bound over \(d_0\in\{1/5,3/10,2/5\}\). There are two orthogonal witnesses, so the charge doubles. The test tries \(\alpha/c_4\in\{1,1/2,1/4\}\). A cubic-only comparison uses the rank-drop witnesses and needs no determinant phase floor.

In the mixed comparisons the remaining quartic weight has both of the inherited alternatives. The signed one tests the affine sign before the exact quadratic gap. For a cell, these comparisons cover the clipped part where marked and optional quadratic cofactor terms do not suffice. Every terminal mathematical comparison uses a strict excess above \(1/100000\). Empty boxes follow from the marked bounds or square ordering.


[Inherited 14.32 crossing, secant and cofactor derivations](https://github.com/the-omega-institute/trureturing-experiments/blob/db7e859079aba8953124ce9240ae2872012d6740/experiments/quantum-geometry/replay/complex-five-by-five-prefix-interval/full-spread-1432/proof.md)
