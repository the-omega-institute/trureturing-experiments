# First loss of quartic ellipticity for four standing radiation modes

For the actual marked radiation model retaining standing modes \(1,2,3,4\), the first loss of negative quartic ellipticity occurs at
\[
  0.00270242788<X_c^{(1,2,3,4)}<0.00270242789 .
\]
There are exactly two projective null rays at this reading. Both mix the even and odd Fourier sectors, both have negative definite projective Hessian, and the critical cubic is nonzero on both. The frozen critical Hamiltonian consequently has arbitrarily large positive and negative expectations on its test domain.

## Exact Fourier trace

Use \(X=t^2\) in the normalized conformal time, \(u=\sum_{n=1}^4 A_n\cos(nx)\) and \(w=\sum_{n=1}^4 W_n\cos(nx)\). The dimensionless signs are those of the three-standing source. For its regular marked trace \(\Theta=T/\Pi_*\), put \(\Theta_1=Xu''/2\), \(p=w-\Theta_1\), and
\[
 \begin{split}
 C_1&=-\tfrac23 w',&
 C_2&=p u'-\tfrac23\Theta_2',&
 C_3&=-\tfrac23\Theta_3',\\
 R_2&=-X(4u u''+\tfrac72 u'^2),&
 R_3&=X(4u^2u''+7u u'^2),&
 R_4&=-X(\tfrac83u^3u''+7u^2u'^2).
 \end{split}
\]
The recursion uses \(\Theta_j=-B_j/2\), with
\[
 \begin{split}
 B_2&=(p^2-\Theta_1^2)/3-R_2/2+XC_1^2/8,\\
 B_3&=-2\Theta_1\Theta_2/3-R_3/2+X(2C_1C_2-2uC_1^2)/8,\\
 B_4&=-(2\Theta_1\Theta_3+\Theta_2^2)/3-R_4/2\\
 &\quad+X(2C_1C_3+C_2^2-4uC_1C_2+2u^2C_1^2)/8-X^2C_1^4/768 .
 \end{split}
\]
The derivatives here are ordinary spatial derivatives. The replay's signed Fourier representation takes the frequency multiplier and accounts for \(i^2=-1\) in the \(C^2\) and odd-derivative products. It retains all intermediate signed frequencies. The physical cubic and quartic are the mean rows \(F_j=\langle B_j\rangle\), times the positive constant \(M^2a_{\rm rad}^2\mathcal V\) and couplings \(\lambda,\lambda^2\), respectively. At fixed \(t>0\), their real amplitude coordinates are invertible linear functions of the original oscillator quadratures, separately in each mode. [Three-standing trace reduction](https://github.com/the-omega-institute/trureturing-experiments/blob/dab1edcd24c9244edcf59c6c8d5d2a1feecf3411/experiments/quantum-geometry/radiation-three-standing-critical-geometry/README.md)

The identity \(p^2-\Theta_1^2=w^2-2w\Theta_1\) makes \(\Theta_2\) at most linear in \(X\), hence \(\Theta_3\) at most quadratic and \(B_4\) at most cubic. Exact rational interpolation gives 28 cubic amplitude monomials and 134 quartic monomials. The replay verifies their \(X=4\) values against direct recursion, the full restriction to modes \(1,2,3\), and the pure mode rows at \(n^2X\). It separately reconstructs the physical trace jet at sixteen finite data and time choices, checking both \(-2\langle T_3\rangle/\Pi_*\) and \(-2\langle T_4\rangle/\Pi_*\) with the independent ADM pressure graph.

In the order \(A_1,W_1,\ldots,A_4,W_4\), a rational earlier instability witness is
\[
 F_4\big(1/350;(100,3,1,6,-10,0,0,44)\big)
       =\frac{321934410269251}{400075200000}>0 .
\]
Every pure branch remains negative at \(1/350\), since \(16/350<0.109821495\), the exact lower bound for the smallest single-mode threshold. Spatial translation by \(\pi\) changes the signs of the odd modes and fixes the even ones. Write \(D=\operatorname{diag}(-1,-1,+1,+1,-1,-1,+1,+1)\) for its action. Each monomial of either mean row has even total degree in the odd-mode amplitudes.

## Enclosure of both critical rays

Put \(X=s^4\) and \(A_n=a_n/s\). Write \(z=(a_1,w_1,\ldots,a_4,w_4)\), with \(w_n=W_n\), and
\[
   P(s,z)=-F_4(s^4;a_1/s,w_1,\ldots,a_4/s,w_4).
\]
Each amplitude monomial with coefficient \(c_iX^i\) contributes a factor \(s^{4i-\sum_n \deg a_n}\). Exact recurrence verifies that these exponents are nonnegative, so \(P\) extends to \(s=0\) as a polynomial of parameter degree at most 12. The root and gradient equations \(P(s,R)=0\), \(\partial_{z_j}P(s,R)=0\) for \(j=2,\ldots,8\), use the chart \(R_1=1\). Their certified root has
\[
 \begin{split}
 s_c&=0.2280019326928541\ldots,\\
 (A_1,W_1,\ldots,A_4,W_4)&=
 (1,\ 0.0316911621452\ldots,\ 0.0059419221049\ldots,\
 0.0603518184661\ldots,\\
 &\hspace{7em}-0.1001949225829\ldots,\ -0.0023803300921\ldots,\
 0.0029701766807\ldots,\ 0.4378059066054\ldots)
 \end{split}
\]
in the raw amplitude representative \(A_1=1\). The exact solution uses the scaled representative \(R=(1,W_1/s_c,A_2,W_2/s_c,A_3,W_3/s_c,A_4,W_4/s_c)\). Let \(f\) be the eight equations and \(A\) the rational approximate inverse in the seed. On its rational radius \(10^{-23}\) box the interval test gives
\[
 \|1-A\,Df\|_\infty<4.321\cdot 10^{-21},\qquad
 \|A f(\text{center})\|_\infty<5.489\cdot 10^{-42}.
\]
Thus \(z\mapsto z-Af(z)\) contracts the box strictly into itself, and \(A\) is invertible since \(A Df\) is. The missing first amplitude derivative vanishes by Euler's homogeneous identity. Translation symmetry gives the second stationary null ray \(DR\). Both the odd sector and the even sector are nonzero, so \(R\) and \(DR\) are not proportional.

## Exact global sign and the two openings

The proof uses one homogeneous change of coordinates with columns \((2/5)R,e_2,\ldots,e_7,(2/5)DR\), where \(e_i\) are the coordinate vectors in the scaled amplitude chart. Its determinant is nonzero since \(R_1=1\), the last coordinate of \(R\) is positive, and translation has opposite signs in those first and last positions. Write \(q_1,q_2\) for the two axis coordinates, and use indices \(1,8\) for those axes in the verifier.

On \(0\le s\le S=22799/100000\), expand \(P(s,\cdot)\) in degree-12 Bernstein polynomials of \(s/S\). For each quartic coefficient \(p_\ell s^\ell\), its coefficient in control \(k\ge\ell\) is \(p_\ell S^\ell\binom{k}{\ell}/\binom{12}{\ell}\). Represent each of the 13 controls by the 36 quadratic monomials in the new coordinates. For a group of ordered matrix entries with a common product monomial, add the difference between their current sum and the target coefficient, with the sign chosen to reach the target, equally to all entries. This defines the exact Gram matrix algebraically using the fixed rational seed and the true \(R\). The verifier applies the construction to its enclosing intervals. Interval \(LDL^{\mathsf T}\) certifies all matrices positive with least lower pivot exceeding \(1.8145\cdot10^{-7}\). The Bernstein weights are nonnegative and sum to one on this interval, so \(P>0\) on every nonzero direction.

At \(s=s_c\), use only the 34 quadratic monomials obtained by omitting \(q_1^2,q_2^2\). Exactly the quartic monomials containing \(q_i\) to degree at least three are missing from their products. These coefficients vanish by the stationary null equations on both axes. The same exact entry correction on the retained groups gives \(P(s_c,z)=m_{34}^{\mathsf T}G_c m_{34}\). Its least interval pivot exceeds \(8.6201\cdot10^{-5}\). Hence the zero set is precisely the union of those two axes, since the retained monomials include all transverse coordinate squares and \(q_1q_2\). On either axis chart the projective Hessian of \(P\) is twice the principal submatrix belonging to products of that axis coordinate with its seven complement coordinates. Positive definiteness therefore holds along both rays.

For \(S\le s<s_c\), let \(d=s_c-s\) and represent
\[
 D_s(z)=\frac{P(s,z)-P(s_c,z)}{s_c-s}
\]
on all 36 quadratic monomials by equal entry distribution with zero seed. The difference quotient is polynomial, using \(-\sum_{k=0}^{\ell-1}s^k s_c^{\ell-1-k}\) in place of \(s^\ell\). The full Gram matrix is
\[
 \begin{pmatrix}0_{2\times2}&0\\0&G_c\end{pmatrix}
   +d\begin{pmatrix}D_{00}&D_{01}\\D_{10}&D_{11}\end{pmatrix},
\]
placing the two omitted squares first. Verify this over the full interval \([S,\sup B(s_c)]\) using the root enclosure. The lower bound of the symmetric \(D_{00}\) from diagonal minus off-diagonal absolute value exceeds \(0.00743558\). For \(d_{\max}=\sup B(s_c)-S\), interval elimination certifies
\[
 G_c+d_{\max}(D_{11}-D_{10}D_{00}^{-1}D_{01})>0
\]
with least lower pivot exceeding \(8.6092\cdot10^{-5}\). The Schur complement at any allowed \(d\) is the convex combination with weights \(d/d_{\max}\) and \(1-d/d_{\max}\) of this matrix and \(G_c\). Thus the full Gram is positive throughout \(S\le s<s_c\). The diagonal bound at \(s_c\) also verifies \(-\partial_s P>0\) on each null axis there. For \(F_4\), both Hessians are negative and the null value opens positively as \(X\) increases. This is the first transition of the full quartic in the four-mode model.

## Nonzero critical cubic and the frozen quantum consequence

In the displayed raw amplitude representative for the first ray, exact interval evaluation gives
\[
 0.00000277618<F_3(X_c;R_{\rm raw})<0.00000277620 .
\]
The value at \(D R_{\rm raw}\) is the same by translation. Negating the representatives negates the cubic. Thus the property of vanishing of the cubic on the critical quartic null set changes when mode four is included. Here the two axes are also symplectically orthogonal. The odd and even mode subspaces are symplectically orthogonal, and \(\omega(R,DR)=0\) by the skew symmetry on each subspace. This remains true in physical oscillator coordinates, because the amplitude map commutes with \(D\).

At the first critical reading make any fixed real canonical linear change sending one null ray to the positive \(x\)-axis. In this physical chart the quartic is homogeneous and stationary at the axis, so every monomial has at least two factors normal to it. The physical cubic has coefficient \(C_3\ne0\) on \(x^3\) for every fixed nonzero coupling. All Wick-to-Weyl contractions have lower degree. Translate a normalized Schwartz wavepacket by \(x=R\) in this chart. The quartic expectation is \(O(R^2)\), by its normal vanishing and the finite moments of the translated packet. The cubic contributes \(C_3 R^3+O(R^2)\), and the other terms have size at most \(O(R^2)\). Thus the expectation diverges with opposite signs at the two real ends. These packet expectations can also be attained to arbitrary accuracy on the original finite Hermite span by Schwartz convergence of Hermite projections, since the Weyl operator is polynomial. The minimal symmetric operator and every self-adjoint extension therefore have numerical ranges unbounded in both directions.

Moreover an instantaneous norm-resolvent limit from the negative-elliptic precritical side cannot exist. Choose a packet compactly supported in the canonical position \(x\), with a fixed Schwartz transverse factor, and translate it to arbitrarily many disjoint intervals on the end with \(C_3 R^3>0\). Each packet gives arbitrarily large positive expectation for the critical polynomial. Off-diagonal form entries vanish by locality in \(x\). Any fixed finite-dimensional span of these packets retains its strict lower Rayleigh bound for all sufficiently near precritical readings by smooth coefficient convergence. On each compact subinterval of the precritical side, negative ellipticity gives a uniform upper bound. The realizations have compact resolvent and are norm-resolvent continuous by the common weighted oscillator form domain. The minmax principle implies that the number of eigenvalues above each fixed energy diverges at the threshold. Away from energies at which the spectrum crosses that level, the associated finite-rank upper spectral projection is locally norm-continuous, so its rank is locally constant. Consequently every real energy occurs in the spectrum along a precritical sequence approaching the threshold. A norm-resolvent limit would have compact resolvent and a real resolvent point, incompatible with such crossings. This conclusion concerns the frozen family. Time-dependent propagation through this threshold remains a separate problem.

## Replay

The standard-library verifier reconstructs the two exact trace polynomials and the prior pure restrictions. It checks the root box, 13 early Gram matrices, the two-axis critical Gram matrix, the divided-difference Schur complement and the nonzero cubic independently of the numerical procedure that produced the rational seeds. The sources can be supplied as explicit files by the named options. The default paths use the published sibling experiment directories.

```sh
python ch39-radiation-four-standing-threshold.py \
  --two ../radiation-two-standing-drift/ch39-radiation-two-standing-drift.py \
  --three ../radiation-three-standing-threshold-obstruction/ch39-radiation-three-standing-threshold-obstruction.py \
  --jet ../marked-radiation-quartic-jet/ch39-marked-radiation-quartic-jet.py \
  --single ../radiation-single-standing-quartic/ch39-radiation-single-standing-quartic.py \
  --critical ../radiation-three-standing-critical-geometry/ch39-radiation-three-standing-critical-geometry.py
```
