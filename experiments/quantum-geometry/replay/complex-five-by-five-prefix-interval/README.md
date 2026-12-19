# The complex five-mode Gram maximum

Let \(M_{\mathbb C}\) be the maximum of the sum of the five largest raw eigenvalues of a Hermitian PSD Gram \(G\) on \(\mathbb C^5\otimes\mathbb C^5\) subject to \((x\otimes z)^*G(x\otimes z)\le \|x\|^2\|z\|^2\) for all complex products. Then
\[
12\le M_{\mathbb C}<15-\frac{5\sqrt{3/148}}{1+\sqrt{3/148}}
=14.376851465320500769\ldots .
\]
The exact maximum remains open.

## The nonnegative polynomial after trace rounding

Each coordinate-product test bounds a diagonal entry by one. The feasible set is closed and bounded by the PSD trace bound, and the objective is continuous, so the maximum is attained. Top-five spectral truncation preserves the cap by PSD order and makes the objective the trace. Factor the truncation using five vectorized \(5\times5\) modes \(A_i\), padding with zero modes. For \(P(w)=\sum_i w_iA_i\), complex norm duality gives \(\|P(w)\|_{\rm op}\le\|w\|\). Indeed the cap at \(x\otimes\bar y\) is \(\sum_i|x^*A_i y|^2\le \|x\|^2\|y\|^2\). The resulting trilinear tensor has the same cap for each choice of the coefficient index, after conjugating the first input in \(x^*P(w)y\) to use a complex trilinear form.

Let \(\tau=\sum_i\|A_i\|_F^2\), \(m=\tau/5\) and \(a=3-m\). Write \(H_1,H_2,H_3\) for the single-index Gram marginals of this trilinear tensor, each of trace \(\tau\), and \(h_i=\|H_i-mI\|_F^2\). Marginals can be transposed depending on the coefficient convention, which preserves trace and centered Frobenius norm. For a pencil with coefficient index \(i\), put \(X(w)=P(w)^*P(w)\), \(T(w)=\operatorname{tr}X(w)=w^*H_i w\) with the coefficient convention, and \(D(w)=\operatorname{tr}(X(w)-X(w)^2)\) on unit directions. Its two side marginals are \(H_j,H_k\) up to transposition. The Haar fourth-moment pairings give
\[
\mathbb E D=m-\frac{\operatorname{tr}H_j^2+\operatorname{tr}H_k^2}{30}
=a-\frac{a^2}{3}-\frac{h_j+h_k}{30}.
\]
Here \(\mathbb E\bar w_i w_j\bar w_k w_\ell=(\delta_{ij}\delta_{k\ell}+\delta_{i\ell}\delta_{kj})/30\). Phase and permutation invariance reduce the fourth moment to the repeated-index and distinct-index moments. A unit change from \(e_i\) to \((e_i+e_j)/\sqrt{2}\) gives a ratio of two, and \(\mathbb E\|w\|^4=1\) fixes the denominator. The first pairing sums \(\operatorname{tr}(A_\ell^*A_\ell A_p^*A_p)\) and the crossed pairing sums \(\operatorname{tr}(A_\ell^*A_p A_p^*A_\ell)\). The Haar quadratic-form moments also give \(\mathbb E T=m\) and \(\operatorname{Var}(T)=h_i/30\). In particular \(D\ge 0\) implies \(\tau\le 15\).

For a list of numbers in \([0,1]\) having sum \(T\), their sum of squares is maximized with at most one fractional entry. Moving mass from a smaller fractional entry to a larger one proves this statement, with a strict increase whenever both entries are fractional. For \(2\le T\le3\), this gives \(\sum_\ell \lambda_\ell(1-\lambda_\ell)\ge (3-T)(T-2)\). The same inequality applies outside that interval since its right side is then nonpositive. Thus
\[
F(w)=D(w)-(3-T(w))(T(w)-2)\ge0 .
\]
On the unit sphere \(F\) is the restriction of a bidegree-\((2,2)\) polynomial. With \(r=\|w\|^2\), the homogeneous expression is \(rT-\operatorname{tr}(X^2)-(3r-T)(T-2r)\). Expanding the trace term on the sphere gives
\[
\mathbb E F=\frac23 a^2+\frac{h_i-h_j-h_k}{30}.
\]
Choose \(i\) with \(h_i=\min_\ell h_\ell\), and keep that pencil. Then \(25\mathbb E F\le (50/3)a^2-(5/6)h_i\). With \(y=\sqrt{4h_i/5}\), the pointwise estimate \(T(w)\ge m-y\) follows by pairing \(H_i-mI\) with \(ww^*-I/5\) in the Frobenius inner product.

For unit \(w_0\) let \(q_F(t)\) be the mean of \(F(\sqrt t\,w_0+\sqrt{1-t}\,v)\) over unit Haar \(v\in w_0^\perp\). Phase averaging leaves only \(t^2,t(1-t),(1-t)^2\), so \(q_F\) is a nonnegative polynomial of degree at most two. For Haar unit \(w\), \(t=|w_0^*w|^2\) has moments \(1,1/5,1/15\) up to degree two, and removing a common phase gives this conditional form. The exact quadrature yields
\[
25\mathbb E F=F(w_0)+24q_F(1/6).
\]

## A Chern-class crossing at the optimized threshold

It suffices to consider \(0\le a\le 1/8\), since the proposed critical \(a_*=\sqrt{3/148}/(1+\sqrt{3/148})\) satisfies \(a_*<1/8\) by \(3/148<1/49\). Use the threshold
\[
s=\frac{25(1-a)}{74}\in\left(\frac14,\frac12\right).
\]
Suppose there is no direction with eigenvalue \(s\). The count \(b\) of eigenvalues above \(s\) is then constant on the connected unit sphere. Since \(\left|\lambda-\mathbf1_{\lambda>s}\right|\le \lambda(1-\lambda)/\min(s,1-s)\) for \(\lambda\in[0,1]\), we have \(|b-m|\le \mathbb E D/\min(s,1-s)<1/2\), using \(\mathbb E D\le a\le1/8\). As \(m\in[23/8,3]\), the count is three.

The right and left singular subspaces above squared singular value \(s\) define rank-three complex subbundles \(E,E'\) of the trivial rank-five bundle over \(\mathbb{CP}^4\). The gap ensures continuity and the projections are phase invariant. The complex-linear pencil induces \(L\otimes E\simeq E'\), where \(L\) is the tautological line and \(w\otimes v\mapsto P(w)v\). Put \(u=c_1(L)\). For either rank-three subbundle the orthogonal complement has total Chern class \(1+bu+cu^2\) for integers \(b,c\). The inverse has vanishing \(u^4\) coefficient since the bundle has rank three. In \(H^*(\mathbb{CP}^4;\mathbb Z)=\mathbb Z[u]/(u^5)\) this gives \(b^4-3b^2c+c^2=0\), or \((2c-3b^2)^2=5b^4\). Thus \(b=0\) by irrationality of \(\sqrt5\). Both subbundles have first Chern class zero, whereas taking determinants of the pencil isomorphism gives \(c_1(E')-c_1(E)=3u\). A direction \(w_0\) with an eigenvalue equal to \(s\) therefore exists. [Hatcher, Vector Bundles and K-Theory, Chapter 3](https://pi.math.cornell.edu/~hatcher/VBKT/VB.pdf#page=82)

Write \(T_0=T(w_0)\). Apply the same trace-rounding inequality to the four eigenvalues left after removing \(s\). Their sum is \(T_0-s\), so
\[
F(w_0)\ge s(1-s)+(3-T_0+s)(T_0-s-2)-(3-T_0)(T_0-2)
=2s(T_0-2-s).
\]
Together with \(T_0\ge 3-a-y\), quadrature yields
\[
2s(1-a-s)\le \frac{50}{3}a^2+2sy-\frac{25}{24}y^2
\le \frac{50}{3}a^2+\frac{24}{25}s^2.
\]
The last step completes the square in \(y\). The chosen \(s\) maximizes \(2s(1-a)-(74/25)s^2\), so
\[
\frac{25}{74}(1-a)^2\le\frac{50}{3}a^2,\qquad
\frac{a}{1-a}\ge\sqrt{\frac3{148}} .
\]

## Excluding equality

If \(a=a_*\), all inequalities in the last chain are equalities. In particular \(y=24s/25\), \(T_0=3-a-y=2+2s\), and \(q_F(1/6)=0\). By nonnegativity, continuity and full support of Haar measure, \(F=0\) at every direction with \(|w_0^*w|^2=1/6\). At any such direction \(2\le T\le3\), as the trace term is strictly negative outside this interval. Equality in rounding requires at most one fractional eigenvalue, so \(X\), and therefore \(P\), has rank at most three there.

Fix unit \(v\perp w_0\). Each \(4\times4\) minor of \(P(w_0+zv)\) is a holomorphic polynomial in \(z\) that vanishes on \(|z|=\sqrt5\) by homogeneity and the quadrature slice. It vanishes at \(z=0\), so \(P(w_0)\) has rank at most three. Since one squared singular value equals \(s\) and all are at most one, \(T_0\le 2+s\). This contradicts \(T_0=2+2s\) and establishes strictness.

## A feasible Gram attaining 12

Write \(B_{ab}=E_{ab}-E_{ba}\) and use the modes \(B_{23}+B_{45}, B_{12}, B_{13}, B_{14}, B_{15}\). Their product reading at bilinear inputs \((a,p),(b,q)\in\mathbb C\oplus\mathbb C^4\) is \(\|a q-b p\|^2+|p^T Jq|^2\), with \(J=\operatorname{diag}(J_2,J_2)\) and \(J_2\) having rows \((0,1),(-1,0)\). The available deficit equals the squared Hermitian inner product of the two full inputs plus \(\|p\|^2\|q\|^2-|p^*q|^2-|p^TJq|^2\). The latter is nonnegative by Bessel on the orthogonal, equal-length vectors \(p,J^*\bar p\), including \(p=0\). The disjoint supports give Gram spectrum \((4,2,2,2,2,0^{20})\), attaining 12.

For any integer \(N\ge2\), set \(s=(N+1)/(2N)\) and left-multiply all five modes by \(\operatorname{diag}(1,1,1,1,\sqrt s)\). This preserves the full complex cap. Their disjoint supports give Gram rank five and spectrum \((3+s,2,2,2,1+s,0^{20})\), with objective \(11+1/N\).

In the unit pencil direction \((\sqrt t,\sqrt{1-t},0,0,0)\), the \(1,2,3\) block is a skew matrix whose squared singular values are \(1,1,0\), and the \(4,5\) block has squared singular values \(t,st\). Thus \(X\) has spectrum \((1,1,t,st,0)\). It saturates the norm cap and has algebraic rank four for \(t>0\). The rank of the strict \(>1/2\) spectral projection is three immediately below and at \(t_0=N/(N+1)\), and four immediately above. At \(t_0\),
\[
D=\frac14+\frac{N}{(N+1)^2}.
\]
For \(N=999\), \(s=500/999\), \(t_0=999/1000\), and \(D=250999/1000000\). This family approaches the \(1/4\) defect floor at a genuine threshold crossing. The Gram rank, the algebraic rank of the directional pencil, and the rank of its threshold spectral projection measure distinct quantities.



## Exact replay

Run `python3 -IBS replay.py` from this directory. It checks the polynomial certificate and spectrum of the feasible witness, the coordinate product tests on its supporting plane, the Haar moments and quadrature arithmetic, the Chern polynomial identity, and the optimized threshold and strict endpoint comparisons. The continuous cap, bundle construction and rounding arguments are proved above.

The corresponding real problem has exact maximum 19 and a complete maximizer classification. [Real sharp bound](https://github.com/the-omega-institute/trureturing-experiments/blob/97adfd4087bd646b9b84452fdae2eb722a693d3a/experiments/quantum-geometry/replay/flat-product-five-by-five-exact-prefix/README.md) · [Real maximizer orbits](https://github.com/the-omega-institute/trureturing-experiments/blob/1348fb3fe14f873e80b99923fd8a39098aa04fc0/experiments/quantum-geometry/replay/flat-product-five-by-five-maximizer-orbits/README.md)

## Stronger upper bound

Individual pencil-entry caps and the three tensor marginals give the stronger strict bound \(M<28719/2000=14.3595\). [Proof and exact replay](entry-cap.md)

## Bound from two principal minors

Using a common four-dimensional cut in both singular-vector bases gives the stronger strict bound \(M<7177/500=14.354\). [Proof and exact replay](two-principal-minors.md)

## Bound from a variable reciprocal estimate

Keeping the dependence on \(y\) gives \(12\le M<28707/2000=14.3535\).
[Proof and exact replay](y-dependent-reciprocal.md)

## Bound from local fourth-minor weights

Choosing the minor weights separately on five marginal-deviation intervals gives
\(12\le M<14351/1000=14.351\). [Proof and exact replay](local-minor-weights.md)

## Bound from weighted principal-minor residuals

A comparison for the deficit of the two largest crossing modes and a sharper
principal-minor residual bound give \(12\le M<71743/5000=14.3486\).
[Proof and exact replay](weighted-minor-residual.md)

## Quadratic fourth-minor constraint

A quadratic cofactor estimate excludes two scalar configurations allowed by the
linear minor relaxation at the trial value \(14.34\). At threshold \(69/250\),
it excludes all crossings of a hypothetical truncated trace at least \(14.34\)
with smallest squared singular value at most \(1/500000\).
[Proof and exact replay](quadratic-fourth-minor.md)

The exact quadratic adjugate coefficient map and the full latitude budget give the stronger strict bound \(M<143453/10000=14.3453\). For the lower goal \(14.34\), a hypothetical crossing must have \(3/100000<f<2/125\). [Proof and exact replay](adjugate-cutoff.md)

The joint Haar moments of row and column coefficient Grams and of their complements control quadratic cancellation over the previously unresolved range. Together with the higher-spectrum exclusions, they give the strict global upper bound \(M<717/50=14.34\). [Proof and exact replay](complementary-haar.md)

Using the same pencil at two crossing levels and retaining the first-order compatibility term gives the strict bound \(M<179227/12500=14.33816\). [Two-level crossing proof and exact replay](parametric-crossing.md)

## The residual cofactor bound

An exact exclusion at trial \(14337/1000\) sharpens the interval to \(12\le M_{\mathbb C}<14.337\). The proof uses the row and column deficits remaining after the bottom diagonal is charged. The exterior and residual certificates share one final crossing of the same matrix pencil. [Proof and exact replay](residual-cofactor-crossing.md)

The residual row and column Gram constraint further tightens the bound to 14.3357. [Proof and exact replay](residual-gram-crossing.md)

The joint shifted Gram deficits and exact third Haar moment give the strict upper bound 14.335. [Proof and exact replay](residual-gram-crossing-14335.md)

The low- and high-spread exclusions meet at the closed face
$`y=7/20`$ in the same least-spread pencil. Their union gives
$`12\le M_{\mathbb C}<14.332`$.
[Full-spread proof and exact replay](full-spread.md)

Recomputing the whole closed spread range at the lower trial gives
$`12\le M_{\mathbb C}<14.329`$.
[Refined proof and exact replay](trial-14329.md)

The four closed spread bands at the lower trial give
$`12\le M_{\mathbb C}<14.32`$.
[Proof and exact replay](full-spread-1432/README.md)

Six closed bands of one fixed least-spread pencil give the stronger bound
$`12\le M_{\mathbb C}<14.31`$.
[Proof and exact replay](full-spread-1431/README.md)

## Central comparisons at trial 14.29

The [rank-four ceiling](rank-four-latitude-1429/README.md) bounds the product of the four nonzero squared singular values uniformly across the central latitude band.

A [finite-radius phase comparison](marginal-cap-1429/README.md) jointly bounds both leading physical marginal traces. It rules out a further closed central box with two nearly saturated singular squares and with \(x_4,x_5\in[3/25,137/1000]\).

The [exact central replay](central-gram-1429/README.md) gives a closed exclusion in the fourth and fifth squared singular values at a fixed trace. It also gives fourth-square ceilings on nearby boxes by retaining the first derivative of the fourth exterior power.

The [low-eigenvalue localization](low-eigenline-1429/README.md) gives a strict rank-three gap for every trace at least \(1429/500-(1531/2500)y\) when \(149/500\le y\le71/125\). A projective bundle obstruction forces a crossing below that trace in the chart of the unique lowest coefficient eigenline.

The [lower continuation](lower-continuations-1429/README.md) replays closed panels ending at \(507/2000\). The [upper continuation](upper-continuations-1429/README.md) replays the closed chain beginning at \(14340243/40000000\), including independent checks of the two mark-specific seams at the latest join.
