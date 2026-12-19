# Infinitely many frozen quantum boundary channels of the two-standing-mode radiation Hamiltonian

Consider the actual reduced Hamiltonian of the two standing scalar modes with wave numbers one and two. Retain the positive free oscillator, the pure cubic Wick term at real coupling \(\lambda\ne0\), and the pure quartic Wick term at coupling \(\lambda^2\). Freeze the positive conformal reading \(t\) in a sufficiently small strictly postcritical interval after the first homogeneous quartic transition. The minimal symmetric operator is the closure of this polynomial differential expression on the finite product Hermite span.

We construct infinitely many independent square-integrable maximal-domain boundary vectors for each sign of the boundary form at either longitudinal end. They have a quadratic longitudinal phase, transverse harmonic-oscillator eigenvectors and channel-dependent logarithmic phases. The actual cubic interaction requires a first inverse-radius correction. Including that correction makes the full differential residual square integrable. In particular the frozen minimal operator has deficiency indices \((\infty,\infty)\). A weighted space of channel amplitudes embeds continuously into its maximal graph domain. [Two-standing coefficients and first threshold](https://github.com/the-omega-institute/trureturing-experiments/issues/2503) · [Single-standing asymptotic domains](https://github.com/the-omega-institute/trureturing-experiments/issues/2277)

## Canonical chart and homogeneous parts

Use \(X=t^2\), sound speed \(c_s=1/\sqrt3\), free frequency \(\omega_j=c_s j\), and the physical standing amplitudes
\[
 A_j=d_j(\xi_j-2b_jq_j),\qquad W_j=-3d_j(\xi_j-b_jq_j),
 \quad d_j=\alpha\sqrt{\omega_j},\quad b_j=(\omega_jt)^{-1}.
\]
Here \(\alpha=(3Mc_s a_{\rm rad})^{-1}\sqrt{2/\mathcal V}\), \(\mathcal V=(2\pi)^3\), and the canonical brackets are \(\{q_j,\xi_k\}=\delta_{jk}\). Direct differentiation gives
\[
 \{A_j,W_k\}=\gamma\,\delta_{jk},\qquad
 \gamma=3d_j^2b_j=3\alpha^2/t>0.
\]
Thus \(Q_j=A_j/\sqrt\gamma\), \(P_j=W_j/\sqrt\gamma\) are real canonical coordinates. At a fixed reading the change is a linear symplectic map. Its unitary implementation preserves Schwartz space and implements exact covariance of Weyl polynomials. In one oscillator, factor a real determinant-one matrix into dilations, triangular shears and the Fourier transform. Multiplication by a quadratic phase adds a multiple of position to momentum. Its Fourier conjugate implements the other shear. Dilations carry the square-root Jacobian. Each identity follows by conjugating position and momentum and their symmetric products. The two block maps are implemented by the product of these unitaries.

Write the physical Weyl polynomial in these canonical coordinates as \(P_4+P_3+P_2+P_1+P_0\), with \(P_j\) homogeneous of degree \(j\). Put \(U=(Q_1,P_1)\), \(x=Q_2\) and \(\xi=P_2\) in phase-space notation. The quartic, by the actual coefficient table, has the form
\[
 P_4(U,x,\xi)=\kappa\bigl[
       f_X(U)+f_{4X}(x,\xi)+
       \sum_{i,j=0}^2 m_{ij}(X)Q_1^{2-i}P_1^i x^{2-j}\xi^j
                              \bigr],
 \qquad \kappa=\lambda^2 M^2a_{\rm rad}^2\mathcal V\,\gamma^2>0 .
 \tag{1}
\]
Its pure second-mode slope polynomial is \(p(y)=\kappa f_{4X}(1,y)\). The first-threshold and projective Morse calculations give the following properties on a short strictly postcritical interval. The polynomial \(p\) has two distinct simple real roots \(y_o,y_i\) with
\[
 g_o=p'(y_o)>0>g_i=p'(y_i).
\]
The double root at the first threshold is a strict local maximum, whose value opens positively. Its two nearby simple zeros lie on the increasing and decreasing branches. The two-by-two symmetric mixed matrix \(M(X,y)\) is negative definite at the threshold and remains negative definite on both these nearby roots by continuity. Thus the transverse quadratic \(B_y(U)=\kappa U^{\mathsf T} M(X,y)U\) is negative definite there.

The actual cubic consists of six monomials of bidegree \((2,1)\) in the two amplitude blocks. Signed momentum conservation for three standing wave numbers requires two wave-number-one legs and one wave-number-two leg. The cubic and quartic retain this block symmetry through homogeneous linear changes within each block. The pure degree-four Wick term has Weyl polynomial \(e^{-\Delta_{\rm old}/4}P_4^{\rm old}\) in the original normalized curvature quadratures, where \(\Delta_{\rm old}\) is their four-dimensional Euclidean Laplacian. The analogous identity applies to the pure degree-three Wick term. These finite inverse heat expansions produce \(P_2,P_0\) from the quartic and \(P_1\) from the cubic. The free oscillator further contributes degree two, up to a constant convention. The full symbol is even under \(U\mapsto-U\). Its terms of degree two have bidegrees \((2,0)\) or \((0,2)\), and \(P_1\) is purely longitudinal. The first oscillator's parity is consequently preserved by the frozen expression. The cubic breaks the second oscillator's parity.

## Shear, transverse spectrum and logarithmic phase

Fix either real root \(y\), write \(g=p'(y)\ne0\), and conjugate by multiplication by \(e^{iyx^2/2}\) in the longitudinal variable. Under this unitary the longitudinal momentum becomes \(D_x+yx\), where \(D_x=-i\partial_x\). The sheared Weyl symbol in the letter \(\eta\) acting on the remaining amplitude is the exact polynomial
\[
\begin{aligned}
 P_4(U,x,\eta+yx)
   &=g x^3\eta+h_2x^2\eta^2+h_3x\eta^3+h_4\eta^4\\
   &\quad+x^2B(U)+x\eta C(U)+\eta^2D(U)+E_4(U),\\
 P_3(U,x,\eta+yx)&=xT(U)+\eta S(U),\\
 P_2(U,x,\eta+yx)&=c_2x^2+c_{11}x\eta+c_{02}\eta^2+E_2(U),\\
 P_1(U,x,\eta+yx)&=c_1x+d_1\eta,\qquad P_0=c_0 .
\end{aligned}
\tag{2}
\]
All coefficients are real. The forms \(B,C,D,T,S,E_2\) have transverse degree two and \(E_4\) has degree four. The absence of \(x^4\) in the first line is the pure-root equation \(p(y)=0\). For \(j=2,3,4\), \(h_j=p^{(j)}(y)/j!\). The coefficient \(c_2\) includes the longitudinal free quadratic and the quartic Wick correction, and \(c_1\) includes the cubic Wick correction. Both are evaluated after the original Wick-to-Weyl conversion, followed by the canonical chart and the shear.

Define self-adjoint transverse quadratic expressions
\[
 L=B^w+c_2,\qquad R=T^w+c_1 .
\tag{3}
\]
Negative definiteness of \(B\) makes its Weyl quantization unitarily equivalent to a negative harmonic oscillator. This is the two-dimensional positive-definite Williamson congruence applied to \(-B\). The finite real symplectic congruence is available in Lean as D5/S3/QuadraticForms/PositiveDefiniteWilliamson.positive_definite_williamson, with frozen module statement sha256:3deec3a03e13bffc48aab1f5225b317d4a54e8f6f973efbfa289ef46d5edb59b. The unitary implementation here follows separately by the shear and dilation identities above. More explicitly, if \(B=aQ_1^2+2bQ_1P_1+dP_1^2\) with \(d<0\) and \(ad-b^2>0\), complete the square by the momentum shift \(P_1\mapsto P_1-(b/d)Q_1\). Then make the reciprocal dilation \(Q_1\mapsto \ell Q_1,\ P_1\mapsto\ell^{-1}P_1\), where \(\ell^4=d/(a-b^2/d)>0\). The resulting quadratic is \(-\beta(Q_1^2+P_1^2)\) with \(\beta=\sqrt{ad-b^2}>0\). [Pinned Williamson theorem](https://github.com/the-omega-institute/trureturing/blob/4bff05ec915775e3842b2b8a145541060e0571cd/D5/S3/QuadraticForms/PositiveDefiniteWilliamson.lean)

Let \((\phi_n)_{n\ge0}\) be the normalized transverse Hermite eigenbasis obtained by this unitary. Every \(\phi_n\) is Schwartz and
\[
 L\phi_n=\lambda_n\phi_n,\qquad \lambda_n=c_2-\beta(2n+1).
\]
The leading sheared longitudinal term in (2) quantizes to
\[
 g\,{\rm Op}^w(x^3\eta)=g(x^3D_x-\tfrac32 i x^2).
\]
For an amplitude \(x^{-3/2}v(\log x)\) at \(x>0\), its sum with \(x^2L\) is \(x^{1/2}(-ig\,v'+Lv)\). The transverse logarithmic transport equation \(ig v'=Lv\) has the unitary solution \(e^{-iL\log x/g}\) on the transverse Hilbert space. In channel \(n\) the exponent is
\[
 \rho_n=-\tfrac32-i\lambda_n/g .
 \tag{4}
\]
The spacing of its imaginary parts has magnitude \(2\beta/|g|\), which equals the linearized classical logarithmic transverse rotation frequency. The cubic term enters at one lower longitudinal power.

## Corrected references with square-integrable residual

Let \(\chi\) be a smooth cutoff on the positive half-line, zero at \(r\le1\) and one at \(r\ge2\). To select either single spatial end write \(r=|x|\), choose \(\sigma\in\{-1,1\}\), and restrict the following expression to \(\sigma x>0\), extending it by zero elsewhere. Define the transverse correction
\[
 \psi_{n,\sigma}=-\sigma(L-\lambda_n+ig)^{-1}R\phi_n .
 \tag{5}
\]
The inverse is well-defined since \(L\) is self-adjoint and \(g\) is a nonzero real number. In its Hermite basis \(R\) has bandwidth two. Consequently the right side is a finite linear combination of the \(\phi_m\) with \(|m-n|\le2\), and is Schwartz. An explicit tail in the original longitudinal phase is
\[
 u_{y,n,\sigma}(x,Q_1)=
 \chi(r)e^{iyx^2/2}r^{\rho_n}
       \bigl(\phi_n(Q_1)+r^{-1}\psi_{n,\sigma}(Q_1)\bigr).
 \tag{6}
\]
The cutoff selects just one end, even though the full Hamiltonian need not preserve longitudinal reflection.

Both terms in (6) are square integrable. To check the differential residual, first take \(r\ge2\). For any longitudinal polynomial Weyl monomial,
\[
 {\rm Op}^w(x^a\eta^b)=
  \sum_{j=0}^{\min(a,b)}
  \binom{b}{j}(a)_j(-i/2)^j x^{a-j}D_x^{\,b-j},
\]
where \((a)_j=a(a-1)\cdots(a-j+1)\). This follows from the Weyl commutation relation or repeated symmetrization. Each summand applied to \(r^\rho\) at the end \(\sigma\) has a factor \(\sigma^{a+b}r^{\rho+a-b}\), with a scalar polynomial in \(\rho\). The transverse polynomial factor acts on its Schwartz vector separately.

The terms raising the longitudinal exponent by two are exactly \(g\,{\rm Op}^w(x^3\eta)+x^2L\). They annihilate the leading term of (6) by (4). Acting on \(r^{\rho_n-1}\psi_{n,\sigma}\), their coefficient at exponent \(\rho_n+1\) is \((L-\lambda_n+ig)\psi_{n,\sigma}\), since the extra factor \(r^{-1}\) changes the longitudinal differential coefficient by \(ig\). The terms raising the exponent by one are exactly \(xR\). Their coefficient from the leading vector is \(\sigma R\phi_n\). The sum vanishes by (5).

All monomials remaining in (2) raise the longitudinal exponent by at most zero. For example \(x^2\eta^2,\ x\eta C,\ E_4,\ x\eta c_{11},\ E_2\) have increment zero or lower, as do all purely momentum and constant terms. Thus the transverse Hilbert norm of the residual of (6) is \(O(r^{-3/2})\) for each fixed channel. The contributions from differentiating \(\chi\) have compact longitudinal support and Schwartz transverse coefficients. It follows that \(u_{y,n,\sigma}\in L^2(\mathbb R^2)\) and the full real polynomial differential action on it belongs to \(L^2(\mathbb R^2)\). Both the cubic and its Wick correction participate in (5). Omitting the correction would generally leave a nonintegrable residual of amplitude \(r^{-1/2}\).

Let \(H_{\min}\) be the closed symmetric operator specified at the start, and \(H_{\max}=H_{\min}^*\). The finite Hermite span and Schwartz space have the same graph closure. Hermite expansions of Schwartz functions converge in Schwartz topology, while the polynomial differential action is continuous from Schwartz to \(L^2\). The same applies to \(C_c^\infty\), by smooth spatial cutoff approximation in Schwartz topology. The maximal-domain inclusion of (6) follows by testing its distributional action against \(C_c^\infty\), and then using that graph core. Polynomial differential expressions with real Weyl symbols are symmetric on these test spaces.

## Boundary form and deficiency indices

Use the inner product antilinear in the first argument and the sesquilinear boundary form
\[
 {\cal B}(u,v)=\langle u,H_{\max}v\rangle
                         -\langle H_{\max}u,v\rangle .
\tag{7}
\]
It vanishes against any vector in \(D(H_{\min})\), and is continuous in the maximal graph norm. Compute it on (6) by integrating in the transverse coordinate and truncating at the longitudinal ends. All transverse integrations by parts are justified by Schwartz decay. At fixed finite longitudinal truncation this is the ordinary Green identity for a finite sum of polynomial longitudinal differential monomials with transverse Weyl operators. Its volume terms converge by the \(L^2\) residual estimate.

For the chosen cut-off end, the leading longitudinal derivatives in the original, unsheared Weyl expression have the following form for each \(j\le3\):
\[
 D_x^j u_{y,n,\sigma}=(yx)^j e^{iyx^2/2}r^{\rho_n}\phi_n
                      +O_{L^2(Q_1)}(r^{j-5/2}).
\]
This estimate follows by differentiating (6). It remains valid after applying any fixed polynomial transverse differential operator to the transverse vectors. The correction and the differentiated logarithmic power give lower orders. Pure longitudinal quartic terms have the form \(\sum_{j=0}^4 a_j x^{4-j}D_x^j\), up to Weyl reordering corrections. For a monomial of derivative order \(j\ge1\), its leading boundary form at the upper end is
\[
 -i a_j x^{4-j}
       \sum_{h=0}^{j-1}\langle D_x^h u,D_x^{j-1-h}v\rangle_{Q_1}.
\]
The signs follow by integrating the identity for \(D_x=-i\partial_x\) repeatedly. Terms due to derivatives of the coefficient or Weyl reorderings have two fewer longitudinal powers in the boundary expression and vanish in the limit on (6). Terms in the mixed quartic have longitudinal degree at most two, as do the lower Weyl terms and the cubic whose longitudinal degree is one. Their boundary expressions are \(O(r^{-2})\) or smaller by the same derivative estimate. At the negative end the leading longitudinal product has the factor \(x^3=-r^3\), and the reversed orientation of the lower boundary cancels this sign.

For two references at the same longitudinal end, the remaining leading scalar coefficient is therefore \(-i\) times the divided difference
\[
 G(y,z)=\sum_{j=1}^4 a_j\sum_{h=0}^{j-1}y^h z^{j-1-h}.
\tag{8}
\]
If \(y=z\), this is \(p'(y)\). If \(y\ne z\), it is \((p(z)-p(y))/(z-y)=0\). The products of quadratic chirps and logarithmic phases have unit modulus. For the same root the transverse eigenfunctions are orthonormal, so the only nonzero same-root pairing is the equal-channel one. For opposite roots the coefficient in (8) vanishes regardless of the transverse overlap. References supported at opposite ends have zero pairing by locality. All \(O(r^{-1})\) corrections in the pure leading boundary product tend to zero. We obtain the exact identity
\[
 \boxed{\quad
 {\cal B}(u_{y,n,\sigma},u_{z,m,\sigma'})
   =-i\,p'(y)\,\mathbf1_{y=z}\,\mathbf1_{n=m}\,\mathbf1_{\sigma=\sigma'} .
 \quad}
\tag{9}
\]
In particular \(2\,\operatorname{Im}\langle u_{y,n,\sigma},H_{\max}u_{y,n,\sigma}\rangle=-p'(y)\). This fixes the outgoing sign. The root with \(g_o>0\) supplies negative imaginary boundary flux and the root with \(g_i<0\) supplies positive imaginary flux.

Under any fixed linear symplectic change of canonical variables, the implemented unitary maps the minimal and maximal graph domains and preserves (7). The signs and the number of independent channels are consequently independent of the root gauge. For a block-preserving longitudinal change \(x'=a x+b\xi,\ \xi'=c x+d\xi\), \(ad-bc=1\), with \(a+by\ne0\), the slope becomes \(y'=(c+dy)/(a+by)\). Its derivative transforms as \(p_{\rm new}'(y')=p'(y)/(a+by)^2\). The leading quadratic \(B^w+c_2\) along this ray has the same scale factor, up to the transverse unitary. The logarithmic frequencies are therefore unchanged under these block-preserving changes. The end label and amplitude normalization may change with the longitudinal chart. Formula (9) gives the flux in the chart used to define (6).

For a closed densely defined symmetric operator \(S\), the von Neumann decomposition of its adjoint domain is the graph direct sum \(D(S)\dotplus\ker(S^*-i)\dotplus\ker(S^*+i)\). The form \(-i{\cal B}\) on the quotient has positive part \(2\|v_+\|^2\) and negative part \(-2\|v_-\|^2\) in the two respective deficiency components, since the mixed components pair to zero. Thus any strictly positive subspace projects injectively onto the positive deficiency component, and any strictly negative subspace onto the negative one. The references in (9) give both signs of subspaces of arbitrarily large finite dimension. Their images in the quotient are independent by nondegeneracy of their boundary matrices. Therefore
\[
 n_+(H_{\min})=n_-(H_{\min})=\infty .
\tag{10}
\]
The Hilbert space is separable, so these indices are countably infinite. The same conclusion holds in either first-oscillator parity sector by restricting the transverse Hermite index to that parity. The transverse symplectic unitaries preserve parity, as follows from the shear, dilation and Fourier realizations.

## A weighted family of channel vectors

For each fixed root and end the construction extends to a space of infinitely many amplitudes. In the transverse diagonalizing basis \(\lambda_n=O(n+1)\), and Weyl polynomials of degree \(d\le4\) map a single Hermite vector into indices within \(d\) of its index, with Hilbert norm at most \(C(n+1)^{d/2}\), by the oscillator ladder formulas. The correction in (5) has norm \(O(n+1)\), with support within two indices of \(n\), since the inverse bound is at most \(1/|g|\).

A monomial of (2) with \(b\) longitudinal derivatives and transverse degree \(d\) has \(b+d\le4\). Derivatives in the sheared expression applied to the logarithmic power contribute at most \(C(n+1)^b\). The correction contributes one further factor \(n+1\). These estimates also control the compact support of the cutoff derivatives. The exact cancellation above leaves only integrable longitudinal powers. Integration of their squares yields
\[
 \|u_{y,n,\sigma}\|+\|H_{\max}u_{y,n,\sigma}\|\le C(n+1)^5,
\]
where the constant may depend on the fixed root, end, reading and cutoff. Both the vectors and their differential images in the root phase gauge have transverse Hermite support within six indices of \(n\). At each transverse index only a bounded number of summands can contribute. The finite-overlap Cauchy-Schwarz inequality thus gives a graph-norm bound for finite sequences \(a\),
\[
 \left\|\sum_n a_n u_{y,n,\sigma}\right\|_{D(H_{\max})}^2
       \le C'\sum_n (n+1)^{10}|a_n|^2 .
\]
Closedness of \(H_{\max}\) extends this channel map to the indicated weighted \(\ell^2\) space. The boundary form is continuous in this graph norm, so its exact diagonal identity (9) extends to these amplitudes. Nondegeneracy of the flux on this injected space also implies independence modulo the minimal domain.

The construction controls tails with fixed transverse oscillator quantum number and weighted superpositions. Full boundary classification requires estimates uniform as transverse occupation grows on the scale of \(x^2\), where the coupled quartic terms \(E_4\) and \(x^2B\) are of the same leading order. That regime includes the non-pure characteristic directions of the postcritical projective two-sphere. Full trace surjection and a common time-dependent outgoing domain remain open.

## Replay

The accompanying Python script uses mpmath and the pinned two-standing coefficient script from the preceding drift calculation. Supply its path with the named --two argument if the two directories are separate. The script verifies its SHA256 digest. It computes the complete cubic and quartic from the exact Fourier recurrence, uses \(M=a_{\rm rad}=\lambda=1\) and the coordinate torus volume \((2\pi)^3\), and takes \(X=0.02746\). It constructs the physical Wick symbols in the original oscillator quadratures, performs their full finite inverse heat conversion, includes the free oscillator symbols, then transforms back to the canonical amplitude coordinates. The cubic and quartic parts are checked against the direct amplitude scaling. The two real slope roots and their gradients give the two signs of the boundary form.

For each root the script independently diagonalizes the transverse quadratic, with logarithmic spacings approximately \(59.249230121\) and \(58.661898134\) respectively. Channels \(n=0,1,4,9\) are checked at both longitudinal ends. Their norms of the uncorrected degree-one raising coefficient are between \(0.20\) and \(0.31\). The scalar cubic Wick correction \(c_1\) is also nonzero. Applying all Weyl monomials to the leading and corrected amplitudes by the finite Hermite ladder formulas cancels every strictly positive longitudinal increment numerically to better than \(10^{-55}\) relative to the residual coefficients at nonpositive increments, using 85-decimal arithmetic. The divided-difference boundary coefficient in (8) is checked for equal and distinct roots. The analytic proof above establishes square integrability and the deficiency indices for the full operator on the short postcritical interval. This finite calculation checks the corresponding coefficients and asymptotic cancellations at the particular frozen reading.
