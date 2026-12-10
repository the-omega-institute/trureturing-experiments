# Critical-source norm loss and continuity of the moving outgoing references

For the genuine coupled two-standing-mode radiation polynomial, the subcritical evolution has a strong unitary endpoint. For \(s<t_c<t\) the real weak cutoff family satisfies \(V(t,s)=V(t,t_c)U(t_c,s)\). Strictly postcritical source states exhibit forward norm loss, and the adjoint has infinite-rank norm defect at all pairs ending strictly postcritical, including crossing pairs. The following two results identify the additional issue in inferring forward critical-source loss. The usual moving outgoing references become normalized weak-null vectors at the threshold. The abstract contraction, continuity, composition and two defect properties also admit an ordered evolution with exactly unitary precritical approach and no forward critical-source loss.

## Diverging moving-channel phase

Use the increasing analytic time \(\tau\) and fixed physical curvature chart of the moving-channel construction. Let \(h=\tau-\tau_c>0\). At the longitudinal repeated direction \(y_c\), denote
\[
 D=p_{yy}(\tau_c,y_c)<0,\qquad A=p_\tau(\tau_c,y_c)>0.
\]
Here \(p\) is the homogeneous quartic evaluated on the pure second oscillator with position one. The scalar derivative is in the fixed canonical chart. Taylor expansion at the repeated root, or the analytic implicit function theorem after writing \(y=y_c+\sqrt h\,v\), gives
\[
 \alpha=\sqrt{-2A/D}>0,\qquad
 y_o=y_c-\alpha\sqrt h+O(h),\qquad
 g=p_y(\tau,y_o)=-D\alpha\sqrt h+O(h).
\]
All expansions are differentiable in \(\sqrt h\). In particular
\(y_o'=-\alpha/(2\sqrt h)+O(1)\). For a fixed transverse oscillator quantum number \(n\), the moving logarithmic exponent from the corrected outgoing reference is
\[
 \rho_n=-\tfrac32+i\nu_n,\qquad
 \nu_n=-\frac{c_2+y_o'/2-\beta(2n+1)}{g}.
\]
The longitudinal Weyl quadratic \(c_2\) is bounded as \(h\downarrow0\), and the positive transverse Williamson frequency \(\beta\) has a strictly positive finite limit by the projective Hessian. Thus
\[
 \boxed{\displaystyle \nu_n=-\frac1{4D h}+O(h^{-1/2})\longrightarrow+\infty .}
 \tag{1}
\]
The growing nonnegative oscillator index term also has positive sign in \(\nu_n\). It cannot cancel the leading positive divergence.

Fix one longitudinal end, a smooth cutoff \(\chi\) equal to one sufficiently far on that end and zero near the origin, and the fixed channel \(n\). Write \(r=|x|\) and denote its reference by
\[
 u_h(x,U_{\rm pos})=
  \chi(r)e^{iy_o(h)x^2/2}r^{-3/2+i\nu_n(h)}
       \bigl(\phi_n(h,U_{\rm pos})+r^{-1}\psi_n(h,U_{\rm pos})\bigr).
 \tag{2}
\]
The transverse eigenvectors \(\phi_m(h)\) for fixed \(m\) converge strongly on approaching the threshold. This follows from explicit chirp and dilation of the normalized Hermite functions, with positive definite \(-B\) continuing to the endpoint. The correction \(\psi_n(h)\) is a combination of \(\phi_m(h)\) with \(|m-n|\le2\). Its coefficients can diverge as \(g\) vanishes.

Nevertheless the normalized vectors of (2) are weak-null. To check this, set
\[
 I_j=\int \chi(r)^2r^{-3-j}\,dr,\qquad j=0,1,2,
\]
using the positive radial half-line corresponding to the chosen end. The matrix with entries \(I_0,I_1,I_2\) in positions \(11,12,22\) is strictly positive definite by strict Cauchy–Schwarz, since \(1\) and \(1/r\) are linearly independent on the support of the positive weight. It follows directly that
\[
 \|u_h\|^2\ge c_\chi\bigl(\|\phi_n(h)\|^2+\|\psi_n(h)\|^2\bigr).
\]
Therefore all coefficients of the finite transverse expansion of \(u_h/\|u_h\|\) are uniformly bounded, even though the unnormalized correction need not be bounded. Test this vector first against products of compactly supported longitudinal smooth functions and fixed transverse Hilbert vectors. The varying transverse pairings are bounded. The factor \(e^{iy_o(h)x^2/2}\) converges uniformly on the compact longitudinal support, and \(r^{i\nu_n(h)}\) tends weakly to zero there by the Riemann–Lebesgue lemma after the substitution \(\ell=\log r\). The additional fixed factors \(r^{-3/2}\) and \(r^{-5/2}\), times the cutoff, preserve the integrable test amplitude. Thus each such pairing with the normalized vector tends to zero by (1). Density and unit norm extend this to all Hilbert tests. The same weak-null conclusion holds for any normalized reference whose cutoff is supported outside a longitudinal radius tending to infinity, by support escape alone.

This explains the limitation of using fixed-input source continuity of \(V(t,s)\) on the manufactured states from a sequence of postcritical sources. Strong source continuity and the uniform contraction bound do give uniform source convergence on any norm-precompact family of inputs, by finite-net approximation. In particular a norm-precompact sequence of normalized strict-loss witnesses \(\psi_h\), with \(s_h\downarrow t_c\) and a common later target \(t\) at which their squared-norm deficits stay bounded below by a positive constant, would imply critical-source loss. The moving reference family (2) has no such norm-precompactness. A weak-null normalized family can carry nonvanishing defects that escape every fixed finite-input test.

## A contraction evolution with the abstract properties

For the following comparison take \(t_c=0\) and the Hilbert space \(\mathcal H=L^2(0,\infty)\). Let \(S(a)\), \(a\ge0\), be the right translation with zero inflow,
\[
 (S(a)f)(x)=\mathbf1_{x\ge a} f(x-a) .
\]
It is an isometry, \(S(a)S(b)=S(a+b)\), and both \(S(a)\) and its adjoint are strongly continuous in \(a\). Write \(P_s\) for multiplication by the indicator of \([0,s)\).

For \(0\le s\le t\) define
\[
 Q(t,s)=S(t-s)\bigl(e^{-(t-s)}P_s+(1-P_s)\bigr).
 \tag{3}
\]
Before the threshold take \(Q(t,s)=1\) for \(s\le t\le0\), and for \(s<0<t\) take \(Q(t,s)=S(t)\). These formulas have a compatible value at the threshold and give contractions with diagonal identity. Since \(P_r S(r-s)=S(r-s)P_s\) for \(0\le s\le r\), for three nonnegative ordered times
\[
 \begin{split}
 Q(t,r)Q(r,s)
 &=S(t-r) e^{-(t-r)P_r} S(r-s)e^{-(r-s)P_s}\\
 &=S(t-s)e^{-(t-s)P_s}=Q(t,s).
 \end{split}
\]
The same identity holds for crossing triples by the definitions and \(P_0=0\). The projection \(P_s\) is strongly continuous in \(s\) and so is its adjoint. Together with the strong continuity of the translations this proves joint strong continuity of \(Q\) and \(Q^*\) at all ordered pairs, including the threshold.

For \(0\le s<t\) the positive forward defect is exactly
\[
 1-Q(t,s)^*Q(t,s)=(1-e^{-2(t-s)})P_s.
 \tag{4}
\]
In particular it has infinite rank whenever \(s>0\) and is zero at \(s=0\). The adjoint defect is exactly
\[
 1-Q(t,s)Q(t,s)^*
   =P_{t-s}
    +(1-e^{-2(t-s)})(P_t-P_{t-s}) .
 \tag{5}
\]
This is infinite rank for every \(0\le s<t\). For crossing pairs \(s<0<t\) it equals \(P_t\), while (4) has zero counterpart there. The precritical endpoint is the identity and the exact crossing factorization through zero holds. This system therefore has strict forward loss at every strictly positive source, strict adjoint loss across the threshold, and zero forward loss from its critical source. The forward loss on \(L^2(0,s)\) has a positive initial rate \(2\|f\|^2\) for each \(s>0\). Likewise for a fixed positive terminal time \(t\), test the adjoint on functions supported in a compact interior subinterval of \((0,t)\). Equation (5) gives positive backward initial loss rate \(2\|f\|^2\) on such vectors.

Equations (1)–(5) identify the missing reachability estimate. The actual analytic quartic Hamiltonian and its positive drift have further structure, but its two-time continuity and separate forward and reverse defect statements alone do not settle whether the forward critical-source range meets the outgoing loss subspaces at later times.
