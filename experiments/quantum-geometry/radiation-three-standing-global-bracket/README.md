# Rational Gram certificate for the first three-standing quartic threshold

For the three retained standing radiation modes \(1,2,3\), the first loss of negative ellipticity is confined to the interval
\[
 \boxed{
 \frac{76661949773761}{10^{16}}
        < X_c^{(1,2,3)} <
 \frac{1917}{250000}.}
\]
The endpoints are approximately \(0.0076661949773761\) and \(0.007668\). The proof covers every amplitude direction on the entire initial parameter interval up to its lower endpoint. The earlier mixed witness at \(X=1/125\) and independent physical trace reconstruction supply the coefficient model. [Three-mode trace and obstruction source](https://github.com/the-omega-institute/trureturing-experiments/blob/2d2a16c46f135b28535275d5700e96ffca016407/experiments/quantum-geometry/radiation-three-standing-threshold-obstruction/README.md)

## Global lower bound via Bernstein control quartics

Use the exact three-standing signed Fourier recurrence. Its amplitude coordinates are \(z=(A_1,W_1,A_2,W_2,A_3,W_3)\) as in the threshold obstruction. Put \(X=s^4\) and \(A_n=a_n/s\), \(W_n=w_n\), using \(s>0\). The scaled quartic
\[
 P(s,z)=-F_4(s^4,(a_1/s,w_1,a_2/s,w_2,a_3/s,w_3))
\]
has nonnegative integer powers of \(s\), each at most twelve. Now \(z\) denotes the six scaled real amplitude coordinates. The sign of \(P\) is the sign of the negative physical quartic under an invertible linear rescaling for \(s>0\).

Take \(S=2959/10000\) and define degree-twelve Bernstein polynomials
\[
 B_k(t)=\binom{12}k t^k(1-t)^{12-k},\qquad k=0,\ldots,12 .
\]
The exact coefficient conversion gives
\[
 P(s,z)=\sum_{k=0}^{12}B_k(s/S)P_k(z),\qquad 0\le s\le S .
\]
Indeed the contribution of a power \(p_m(z)s^m\) to control \(k\) is \(S^m p_m(z)\binom{k}{m}/\binom{12}{m}\) for \(k\ge m\), and zero otherwise. This is the ordinary Bernstein monomial identity. All coefficients are rational.

Let \(v(z)\) be the vector of all 21 monomials \(z_i z_j\), \(1\le i\le j\le6\), in lexicographic pair order. For each of the thirteen controls a real symmetric rational \(21\times21\) Gram matrix \(G_k\) is reconstructed from the integer lower- or upper-triangle seed table stored with this replay. The seed matrix \(G_k^{\rm seed}\) has denominator \(10^{10}\). If \(c_{k,\alpha}\) is the coefficient of \(z^\alpha\) in \(P_k\), and
\[
 I_\alpha=\{(i,j):v_i(z)v_j(z)=z^\alpha\},
\]
apply the same rational addition
\[
   \frac{c_{k,\alpha}-\sum_{(i,j)\in I_\alpha}(G_k^{\rm seed})_{ij}}
              {|I_\alpha|}
\]
to every matrix entry in \(I_\alpha\). The sets partition all ordered pairs, and each is invariant under transpose. This corrects the seed exactly to a symmetric matrix satisfying the polynomial identity
\(v(z)^T G_k v(z)=P_k(z)\). The replay checks every coefficient, including the zero coefficients.

It proves positive definiteness of each corrected matrix by exact rational unpivoted \(LDL^T\) elimination. In this elimination the next pivot is the first diagonal of the current Schur complement. Subtract its rank-one contribution from the remaining symmetric entries and continue. Every one of the 273 pivots exceeds \(10^{-8}\) strictly. The smallest pivot of the last control is approximately \(7.1579817\times10^{-7}\). These decimal pivot displays are diagnostics, and all decisions use the exact rational comparisons. Consequently every \(P_k(z)>0\) for \(z\ne0\), since at least one square monomial \(z_i^2\) is nonzero. The Bernstein weights are nonnegative and sum to one. Thus \(P(s,z)>0\) for every nonzero \(z\) and every \(0\le s\le S\), proving negative definiteness of the actual quartic throughout \(0<X\le S^4\). Compactness of the unit sphere at the positive endpoint gives a negative-definite neighborhood extending beyond \(S^4\), so the lower threshold inequality is strict.

## Exact upper witness

At \(X=1917/250000\), use the raw dimensionless amplitude direction
\[
             (1000,76,0,0,-102,573).
\]
The signed Fourier recurrence gives the exact positive quartic value
\[
 \frac{51663221337235608373823}{3000000000000000000}>0 .
\]
Every pure direction is still strictly negative because \(9X<\zeta\), the first pure single-standing discriminant root. The quartic is indefinite at that upper endpoint. By the strict positive value and continuity the first loss of negative ellipticity occurs before it. The rigorous bracket width is \(18050226239/10^{16}\). This establishes the first transition interval and excludes every earlier mixed zero. Projective uniqueness and the critical Hessian require further analysis inside this interval.

## Replay

The standard-library verifier reconstructs the exact quartic from the pinned three-standing trace recurrence and the earlier two-standing Fourier implementation. It constructs every Bernstein control from that polynomial, reads the 13 stored integer seed triangles, corrects their coefficients exactly and verifies the rational matrix pivots and upper witness. The seed table was found by alternating numerical projections on the affine Gram constraints and positive semidefinite cone. The verifier needs only the finite integer seed data and exact rational arithmetic. All thirteen Gram matrices passed. Invoke the script with the named --two and --three source arguments and optional --seeds path when replaying outside their sibling experiment directories.
