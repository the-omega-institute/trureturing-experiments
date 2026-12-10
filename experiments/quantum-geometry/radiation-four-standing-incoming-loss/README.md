# Infinite-dimensional incoming loss at the four-standing critical reading

The actual four-standing radiation Hamiltonian has an infinite orthonormal family of precritical initial states whose exact unitary trajectories tend weakly to zero at its first quartic threshold. Their full norms persist at every strictly precritical reading. The adjoint family has a strong limit and the forward weak limit is a coisometry with infinite-dimensional kernel. The forward evolution has no strong endpoint.

The construction uses one of the two certified mixed critical rays where the cubic is nonzero. It follows the resulting well as its center moves to infinity, and retains every transverse affine and mixed term at the required orders. The threshold geometry and cubic sign are supplied by the four-standing first-threshold calculation. [Exact three-standing comparison and common-domain evolution](https://github.com/the-omega-institute/trureturing-experiments/blob/f44cab55d59c9f25a84877543477f5e5b428a42e/experiments/quantum-geometry/radiation-three-standing-incoming-endpoint/README.md)

## Actual polynomial near the moving center

Let \(t\) be physical conformal time and \(c\) its first four-standing critical value. The proof also applies after any smooth increasing change of clock with positive derivative at \(c\) and an added smooth real scalar. Write \(h=c-t>0\). The full physical Weyl symbol \(H_h=H(c-h)\) is a degree-four polynomial with smoothly varying coefficients. Fix a constant canonical chart along one null ray of its critical quartic. Choose the orientation and the symplectic complement so that the critical quartic has pure \(x^2\eta^2\) coefficient \(-a<0\), mixed \(x^2\eta U\) row zero, and definite negative transverse quadratic \(x^2B(U)\) on \(U\in\mathbb R^6\). The pure critical cubic coefficient \(C\) of \(x^3\) is positive in this orientation. The opening derivative in the forward clock is \(\kappa>0\). In particular the coefficient of \(x^4\) in \(H_h\) is \(-\kappa h+O(h^2)\). All coefficients of \(x^3\eta,x^3U\) vanish at \(h=0\) by quartic stationarity. The fixed choice of chart leaves the exact affine \(x^2\) cubic couplings in the calculation. [Four-standing threshold certificate](https://github.com/the-omega-institute/trureturing-experiments/blob/0de99302c4b011b3be837f3cced384707a6f667a/experiments/quantum-geometry/radiation-four-standing-threshold/README.md) · [Frozen ray charts](https://github.com/the-omega-institute/trureturing-experiments/blob/261357fecc0f0ea40964c1a1ce4d937da0450607/experiments/quantum-geometry/radiation-four-standing-frozen-channels/README.md)

Write \(v= h x\) for the center-scale coordinate. Group the exact polynomial as
\[
 H_h(x,\eta,U)= h^{-3} F(v)+h^{-2}G(v,\eta,U)
                                  +h^{-1}J(v,\eta,U)+R_h(v,\eta,U),
 \qquad F(v)=-\kappa v^4+C v^3 .                                \tag{1}
\]
Here the coefficients of \(R_h\) stay bounded for small positive \(h\), and every displayed term is a polynomial in \(v,\eta,U\) with degree at most four. This grouping follows by Taylor expanding the original \(x^j\) coefficient to order \(j\). In the \(x^4\) row include its \(h,h^2,h^3\) coefficients. For \(x^3\) include its constant, \(h,h^2\) coefficients, for \(x^2\) include its constant and \(h\) coefficients, and for \(x\) include its constant coefficient. The omitted pieces at fixed \(v\) are uniformly bounded by these Taylor remainders. In \(G\) this yields
\[
 \begin{split}
 G(v,\eta,U)=&\ g_0(v)+v^3[b_\eta\eta+b_U(U)]\\
             &+v^2[-a\eta^2+B(U)+\ell_\eta\eta+\ell_U(U)] ,
 \end{split}                                                       \tag{2}
\]
where \(b_\eta,b_U\) come from the derivative with respect to \(h\) of the \(x^3\)-linear quartic row. The \(x^2\)-linear cubic row and \(x^2\) quadratic scalar are included. \(g_0\) collects all scalar terms, including the second-order opening term and the first variation of the pure cubic. \(J\) retains the full \(h^{-1}\) row, including its transverse cubic. Thus (1) applies to the actual polynomial with the free and Wick-to-Weyl terms. In particular it retains the smooth lower coefficients even when their signs or values differ from the principal symbol.

Put \(K=3C/(4\kappa)>0\), so that \(F'(K)=0\) and \(F''(K)=-3CK<0\). Use the moving center \(x_0(t)=K/h\), width \(l(t)=h^{-1/4}\), and the constant longitudinal momentum
\[
       b=\frac{K^3 b_\eta+K^2\ell_\eta-K}{2aK^2}.
\]
Equation (2) makes \(G_\eta(K,b,U)=K\), independently of the transverse letters. On the fixed Hilbert space with longitudinal coordinate \(X\), define the unitary
\[
 (T_tf)(x,U_{\rm pos})=l(t)^{-1/2}e^{ib(x-x_0(t))}
            f((x-x_0(t))/l(t),U_{\rm pos}).
\]
Here \(U_{\rm pos}\) denotes the three transverse position coordinates. Let \(\Pi=D_X=-i\partial_X\) and \(D=(X\Pi+\Pi X)/2\). Direct differentiation gives
\[
 T_t^* H_h^wT_t-iT_t^*\partial_tT_t
  =H_h^w(x_0+lX,b+l^{-1}\Pi,U)
                     -b x_0' - (x_0'/l)\Pi - (l'/l)D,              \tag{3}
\]
where the notation in the first term means the Weyl quantization of the polynomial under that affine symplectic substitution, including the unchanged transverse letters. In particular \(x_0'=K h^{-2}\), \(l'/l=1/(4h)\). The sign of the source motion in (3) follows from \(i\partial_t(T_tf)=H_h^wT_tf\). This choice cancels the full \(h^{-7/4}\) momentum row against \(-(x_0'/l)\Pi\). It includes the changing quartic slope and the cubic derivative.

Set \(\epsilon=h^{1/4}\), so \(v=K+\epsilon^3X\), \(\eta=b+\epsilon\Pi\). The exact co-moving generator is
\[
 \begin{split}
 \widetilde H_t={}&\epsilon^{-12}F(K)+\epsilon^{-8}L+\epsilon^{-6}A
                        +\epsilon^{-5}X M+\epsilon^{-4}(P+d_0D)+R_\epsilon,\\
 L={}&G(K,b,U)^w-bK,\qquad
 A=-aK^2\Pi^2-\tfrac32 CK X^2,\qquad
 M=G_v(K,b,U)^w,\\
 P={}&J(K,b,U)^w,\qquad
 d_0=G_{v\eta}(K,b)-\tfrac14 .                                    \tag{4}
 \end{split}
\]
Here \(L,M,P\) act only on the transverse factors, and \(d_0\) is real scalar by (2). On any fixed finite span of tensor Schwartz vectors, \(R_\epsilon\) has operator bound \(C\epsilon^{-3}\) into \(L^2\). More explicitly the potential row gives powers \(\epsilon^{-12}\), \(\epsilon^{-6}\), \(\epsilon^{-3}\), and \(\epsilon^0\) because its first derivative vanishes. From the \(\epsilon^{-8}\) row \(G\), the pure \(\Pi\) and \(\Pi^2\) terms have powers \(\epsilon^{-7}\) and \(\epsilon^{-6}\), and the \(X\) and symmetrized \(X\Pi\) terms have powers \(\epsilon^{-5}\) and \(\epsilon^{-4}\). Each other \(G\) term has exponent at least \(-3\); \(G\) is at most quadratic in normal letters. The \(\epsilon^{-4}\) row \(J\) contributes only its evaluation at \(v=K,\eta=b\) through that order. Its next momentum term has power \(\epsilon^{-3}\). The bounded-coefficient remainder in (1) remains bounded on the same fixed Schwartz spans after this substitution. These are exact polynomial expansions on the Schwartz core. They include all ordering terms through Weyl covariance and the exact dilation term in (3).

## Corrected oscillator states

The quadratic part of \(L\) is the negative definite \(K^2 B^w\). After a constant transverse displacement and symplectic congruence it is a negative oscillator in three variables plus a real scalar. Fix its simple largest eigenvalue \(\lambda\) with normalized Schwartz eigenvector \(\phi\). The transverse polynomial operators in (4) preserve the span of its product Hermite basis in the sense that they map each finite set of basis vectors into another finite set. In particular, inverse spectral gaps of \(L-\lambda\) are well defined on the finite orthogonal corrections used below.

Fix a normalized eigenstate \(\chi\) of the negative one-dimensional oscillator \(A\), with eigenvalue \(\mu\). Its eigenvalues are simple. Let \(Q_\chi\) be the orthogonal projection onto \(\chi^\perp\), and \(Q_\phi\) the one onto \(\phi^\perp\). All longitudinal and transverse vectors in the construction below have finite oscillator support. Put \(m=\langle\phi,M\phi\rangle\), \(p=\langle\phi,P\phi\rangle\), and
\[
  \chi_1=-(A-\mu)^{-1}Q_\chi\,mX\chi,\qquad
  \Psi_3=- (L-\lambda)^{-1}Q_\phi M\phi\,\otimes X\chi .
\]
The inverse notation means inversion on the corresponding orthogonal complement. In this section tensor products list the transverse factor first. As \(X\) is odd, \(\langle\chi,X\chi\rangle=0\). Define
\[
 \begin{split}
 \delta={}&m\langle\chi,X\chi_1\rangle+p+d_0\langle\chi,D\chi\rangle,\\
 \chi_2={}&-(A-\mu)^{-1}Q_\chi\left[mX\chi_1+(p+d_0D)\chi\right],\\
 \Psi_4={}&-(L-\lambda)^{-1}Q_\phi
                  \left[M\phi\otimes X\chi_1+P\phi\otimes\chi\right].
 \end{split}
\]
Here \(\langle\chi,D\chi\rangle=0\) for the real oscillator eigenstates, and the displayed first expectation in \(\delta\) is real because \(\chi_1\) is obtained with the self-adjoint reduced resolvent and real \(m\). Keeping this term is necessary even when \(p\) has already been put in the scalar phase. The \(\delta\)-dependent \(\chi\) term disappears under \(Q_\chi\).

Let
\[
 \begin{split}
 f_t&=\phi\otimes(\chi+\epsilon\chi_1+\epsilon^2\chi_2)
                        +\epsilon^3\Psi_3+\epsilon^4\Psi_4,\\
 E(t)&=\epsilon^{-12}F(K)+\epsilon^{-8}\lambda+
                               \epsilon^{-6}\mu+\epsilon^{-4}\delta .
 \end{split}
\]
After subtracting \(E(t)\), the first nonzero coefficient to cancel in the action on \(f_t\) is the \(\epsilon^{-5}\) coefficient. Its transverse \(\phi\) component is \((A-\mu)\chi_1+mX\chi=0\). Its orthogonal component is \((L-\lambda)\Psi_3+Q_\phi M\phi\otimes X\chi=0\). At \(\epsilon^{-4}\), the \(\phi\) term is
\[
 (A-\mu)\chi_2+mX\chi_1+(p+d_0D-\delta)\chi=0,
\]
by the definition of \(\delta\) and \(\chi_2\). Its transverse orthogonal term is canceled by \(\Psi_4\). The \(A\) action on \(\epsilon^3\Psi_3\) and the mixed \(XM\) action on \(\epsilon^2\chi_2\) first enter at \(\epsilon^{-3}\). Thus \(\|(\widetilde H_t-E(t))f_t\|\le C_\chi\epsilon^{-3}\). The explicit time derivative of \(f_t\) has the same bound because \(\partial_t\epsilon^j=-(j/4)\epsilon^{j-4}\) and the finite correction vectors are independent of \(t\).

Choose any fixed strict \(t_0<c\) close enough that (1) holds, and put
\[
 v_\chi(t)=T_tf_t\exp\!\left(-i\int_{t_0}^t E(r)\,dr\right).
\]
The phase integral is finite on each strict compact interval. The Hilbert residual bound is
\[
 \|(H_h^w-i\partial_t)v_\chi(t)\|\le C_\chi h^{-3/4},\qquad
 \|v_\chi(t)\|\to1 .                                             \tag{5}
\]
For each \(t<c\) these vectors are Schwartz in the fixed physical coordinates. Their centers \(x_0(t)\) tend to infinity while \(x_0(t)/l(t)=K h^{-3/4}\to\infty\). Their main longitudinal profiles are fixed Schwartz functions and their correction norms tend to zero. Therefore \(v_\chi(t)\rightharpoonup0\), first by testing compact longitudinal support and then by density. Distinct \(\chi\)'s yield \(\langle v_\chi(t),v_{\chi'}(t)\rangle\to0\) by unitarity of \(T_t\), orthogonality of their leading profiles and the vanishing correction norms. The phases do not affect that conclusion.

## Exact unitary trajectories and the endpoint kernel

On every compact strictly precritical interval the actual homogeneous quartic is negative elliptic. The full Weyl polynomial is essentially self-adjoint on the Schwartz core there and has the common operator domain \(D(W^2)\), where \(W=1+\sum_{j=1}^4N_j\). One can use the same polynomial oscillator argument as for three modes. The exact square Weyl symbol has positive elliptic degree-eight principal term. Its inverse-heat anti-Wick symbol differs only by lower terms. Absorb lower terms into the quartic-squared ellipticity bound to obtain \(\|W^2 f\|\le C(\|H_h^w f\|+\|f\|)\) on the core. The radial anti-Wick eighth moment in four oscillators is \(16(N+4)(N+5)(N+6)(N+7)\), from the radial Gamma moment identity. The upper graph bound follows directly from bounded-degree Hermite ladder entries. The elliptic oscillator form realization is self-adjoint on this domain by polynomial elliptic regularity. Equivalently, the shifted elliptic polynomial has a global Weyl parametrix of order \(-4\), with smoothing residual, which places every vector of the maximal graph in \(D(W^2)\). Coefficient smoothness gives continuously differentiable maps \(D(W^2)\to H\) on each compact strictly precritical time interval. The common-domain theorem supplies the unique unitary evolution \(U(t,s)\) there, graph-continuous on the common domain. Local evolutions agree on overlaps by uniqueness. These facts allow Hilbert variation of constants for \(v_\chi\) on every strict interval.

By (5) the strong Cook limit
\[
     f_\chi^*=\lim_{t\uparrow c} U(t_0,t)v_\chi(t)
\]
exists. For \(t<c\) it gives the exact trajectory estimate
\[
 \|U(t,t_0)f_\chi^*-v_\chi(t)\|
      \le\int_t^c C_\chi(c-r)^{-3/4}\,dr
      =4C_\chi(c-t)^{1/4}.                                      \tag{6}
\]
The states \(f_\chi^*\) are orthonormal, since the scalar products of their approximations at time \(t_0\) equal those of the \(v_\chi(t)\)'s. Their exact trajectories have unit norm and tend weakly to zero. This construction establishes the failure of a strong limit on infinitely many fixed initial states. The same conclusion holds at any earlier strictly subcritical source in the interval of existence by applying the intervening unitary to these inputs.

For completeness the full weak limit also exists. For each finite Hermite vector \(g\), differentiation in the source \(t\) gives
\[
  \left\|\tfrac{d}{dt}U(t_0,t)g\right\|=\|H_h^w g\|\le C_g .
\]
The right side stays bounded to \(c\), since \(g\) is fixed and the polynomial coefficients are smooth. Unitarity and density extend the strong Cauchy conclusion to every \(g\). Let \(T=\operatorname{s\!-\!lim}_{t\uparrow c}U(t_0,t)\). Then \(T\) is an isometry, and adjointness gives \(U(t,t_0)\rightharpoonup T^*\) as operators. The endpoint \(T^*\) is a coisometry, with every \(f_\chi^*\) in its kernel. Thus the weak endpoint has infinite-dimensional kernel, even though both strict-time maps are unitary. The proof uses the actual real precritical polynomial and does not require a choice of self-adjoint extension at the critical reading.

## Replay

The diagnostic reconstructs the physical Weyl polynomial using unit mass, radiation scale, and coupling. It uses the midpoint of the pinned exact critical root enclosure and keeps the same symplectic chart while varying time. It verifies the weighted powers in (4) and the \(\epsilon^{-7}\) velocity cancellation with the actual Taylor coefficients. The boosted scaled velocity error divided by \(h\) tends towards \(5.9044\cdot10^5\) on the sampled offsets \(10^{-10},10^{-11},10^{-12}\). The center factor is approximately \(0.01022572812\), and the boost is approximately \(-3049.7471624\) in this normalization. A separate Hermite-matrix fixture checks the cancellation of every residual power below \(\epsilon^{-3}\) on three distinct longitudinal levels, including the order-\(\epsilon^{-4}\) scalar shift. The exact endpoint theorem follows from (5)–(6).

Run with Python and mpmath. The pinned dependencies can be supplied as explicit source files when the published sibling layout is unavailable.

```sh
python ch39-radiation-four-standing-incoming-loss.py \
  --frozen ../radiation-four-standing-frozen-channels/ch39-radiation-four-standing-frozen-channels.py \
  --threshold ../radiation-four-standing-threshold/ch39-radiation-four-standing-threshold.py \
  --root-seed ../radiation-four-standing-threshold/root-seed.json \
  --two ../radiation-two-standing-drift/ch39-radiation-two-standing-drift.py
```
