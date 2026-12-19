# Logarithmic isotropic occupation scale at the critical record endpoint

The earlier isotropic critical exclusion reached occupation of order \(h^{-1}\log\log(1/h)\), with \(h\) the distance from the first critical reading. The large-radius variational equation of the actual critical polynomial has a sharper bound. In the adapted longitudinal and transverse variables, the large transverse frequency appears only in a phase derivative, and an appropriate weight on its variation gives a uniformly bounded tangent equation. We prove singly exponential derivative growth on the actual growing phase-space tubes. Combined with transported nested Weyl cutoffs, this raises the rigorously excluded occupation scale to a fixed positive multiple of \(h^{-1}\log(1/h)\), with arbitrary-order norm bounds.

[Actual critical sign certificate](https://github.com/the-omega-institute/trureturing-experiments/issues/2503) · [Actual strict projective Hessian](https://github.com/the-omega-institute/trureturing-experiments/issues/2506) · [Critical record complement](https://github.com/the-omega-institute/trureturing-experiments/issues/2553) · [Actual critical-scale regular and finite-band estimates](https://github.com/the-omega-institute/trureturing-experiments/issues/2571)

## The bounded-energy growing actual tube

Let \(c\) denote the critical reading in the increasing analytic drift time, and write \(h=t_{\rm terminal}-c\). Use the fixed longitudinal critical shear, and a fixed real linear symplectic normalization of the positive critical transverse quadratic. The reversed critical principal quartic \(p_c\) in the four real canonical letters \(Z=(x,\eta,U)\) is nonnegative, has unique projective zero along the pure \(x\) line and positive projective Hessian there. Thus, writing \(\zeta=(\eta,U)\),
\[
 c_1 |Z|^2|\zeta|^2\le p_c(Z)\le C_1 |Z|^2|\zeta|^2,\qquad
 |\nabla p_c(Z)|\le C_1 |Z|^2|\zeta| .
 \tag{1}
\]
These bounds follow from the exact sign, unique-zero and Hessian certificates, compactness of the unit sphere and the degree-four monomial structure. Each quartic monomial has at least two normal letters, because the value and full gradient vanish on the pure critical line. The derivative bound follows on differentiating these monomials. In particular \(|\nabla p_c|\le C |Z|\sqrt{p_c(Z)}\) even at its zero set.

Choose a fixed compact isotropic initial phase-space support, with a somewhat larger fixed compact neighborhood for cutoffs. Put
\[
 T=\nu\log(1/h),\qquad R=(T/h)^{1/2},\qquad
 \hbar=R^{-2}=h/T .
\]
The constant \(\nu>0\) will be chosen small, independently of \(h\). Scale every physical canonical letter by \(R\), by unitary dilation of both physical position variables. Let \(s=R^2(c+h-t)\in[0,T]\) be increasing reverse scaled time. The actual full scaled symbol is
\[
 P_h(s,Z)=R^{-4}[-A(c+h-\hbar s,RZ)] , \tag{2}
\]
in longitudinal and transverse ordinary semiclassical Weyl quantization at the same parameter \(\hbar\). The positive drift scalar phase and all real lower-order polynomial coefficients are included here. The quartic coefficients differ from those of \(p_c\) by \(O(h)\), the cubic coefficients have size \(O(\sqrt{\hbar})\), and the remaining degrees have coefficients \(O(\hbar), O(\hbar^{3/2}),O(\hbar^2)\). The indicated real coefficient derivatives are bounded uniformly on the interval before these factors are inserted. In particular the vector field difference \(\Delta_h=J\nabla(P_h-p_c)\) satisfies on \(|Z|\le L\)
\[
 |\Delta_h|\le C\left(hL^3+\sqrt{\hbar}L^2+\hbar L+\hbar^{3/2}\right).
 \tag{3}
\]

Take constants \(R_0,C_0>0\) sufficiently large for the following energy bootstrap on the larger fixed initial set, and let \(L_h=4R_0 e^{C_0T}\). Use a real compact extension \(a_h(s,Z)=\rho(Z/L_h)P_h(s,Z)\), with cutoff equal to one on the radius-\(L_h/2\) ball and zero beyond \(L_h\). At the initial slice the critical energy \(E_c=p_c(Z)\) is bounded uniformly by \(E_0\). On a putative first-exit interval assume \(E_c\le E_0+1\) and \(|Z|\le L_h/2\). By (1), (3) and the exact Hamiltonian preservation of \(p_c\) under its own flow,
\[
 |\dot E_c|\le C\sqrt{E_0+1}
      \left(h L_h^4+\sqrt{\hbar}L_h^3+\hbar L_h^2
                                      +\hbar^{3/2}L_h\right).
\]
Choose \(\nu\) small so \(4 C_0\nu<1\) and \(3 C_0\nu<1/2\). The integral of this estimate over \(T\) tends to zero. Also \(|\dot Z|\le C\sqrt{E_0+1}|Z|+o(1)\) there by (1) and (3). With \(C_0,R_0\) sufficiently large this bounds the radius by \(R_0 e^{C_0s}\) strictly below \(L_h/2\). Both bootstrap inequalities are strict, so the actual compactly extended flow lies in the region where the extension equals the complete polynomial, throughout \([0,T]\). Its critical energy and its adapted normal variables described below remain bounded. This argument uses the time-dependent full polynomial, including its cubic and lower coefficients.

## Weighted tangent equation at large longitudinal radius

Work now in the region \(|x|\ge R_*\), for a sufficiently large fixed \(R_*\) determined by the bounded critical energy. Reflect both longitudinal letters when \(x<0\), put \(q=\log |x|\), \(p=x\eta\), and continue writing \(x=e^q>0\) in that chart. The pair \((q,p)\) is canonical, with the transverse physical pair \(U\) unchanged. Equation (1) bounds \(|p|\) and \(|V|\), where \(V=xU\), uniformly on the tube. The exact **full scaled symbol** (2) in these coordinates has the block form
\[
 {\cal H}_h(s,q,p,U)=A_h(s,q,p)+x^2 I_h(s,q,p,U),
\]
\[
 I_h=B_h(s,y;U)+\sqrt{\hbar}\,x^{-1}T_h(s,y;U)
          +x^{-2}E_{4,h}(s;U)+\hbar x^{-2}E_{2,h}(s;U),
 \qquad y=p/x^2 . \tag{4}
\]
Here \(B_h\) is the reversed mixed quadratic, polynomial in \(y\) of degree at most two, \(T_h\) the reversed mixed cubic's transverse quadratic, affine in \(y\), and \(E_{4,h}, E_{2,h}\) pure transverse homogeneous polynomials of degree four and two. The scalar longitudinal part, including all pure longitudinal lower Weyl terms and the scalar constant, is \(A_h\). Formula (4) follows from the exact quartic and cubic block bidegrees and the fact that the Wick-to-Weyl contractions lower the degree by two. The full scaled polynomial remains even in the transverse pair. There is no pure transverse linear term, and \(U=0\) is an invariant subspace. The fixed critical oscillator normalization gives \(B_h(s,0;U)=b_0|U|^2+O(h)|U|^2\), with \(b_0>0\). All real time derivatives of these coefficient rows carry the factor \(\hbar\) when differentiated in \(s\). Their remaining derivatives in the slope have bounded polynomial coefficients.

On the tube \(|p|,|V|\le C\), \(R_*\le x\le L_h\), the scalar longitudinal derivatives of every fixed order needed below are bounded. The critical pure expression in these coordinates is \(a p^2+b x^{-2}p^3+k x^{-4}p^4\). The difference of the actual pure quartic is bounded by \(O(h x^4)\), with the same bounds for its fixed \(q,p\) derivatives. Scalar lower terms have at worst \(O(\sqrt{\hbar}x^3+\hbar x^2+\hbar^{3/2}x+\hbar^2)\) bounds. Our small choice of \(\nu\) makes these uniformly bounded with all required derivatives. The inequalities \(\sqrt{\hbar}x\le1,\ \hbar x^2\le1,\ h x^4\le1\) also hold on the entire tube for sufficiently small \(h\).

Define the positive transverse radial variable \(\rho\) by
\[
 \rho^2=x^2 I_h=B_h(s,y;V)+\sqrt{\hbar}x^{-1}T_h(s,y;V)
                     +x^{-4}E_{4,h}(s;V)+\hbar x^{-2}E_{2,h}(s;V).
 \tag{5}
\]
It is uniformly comparable to \(|V|^2\), by definiteness of \(b_0|V|^2\), \(y=O(x^{-2})\), small \(h\), and sufficiently large \(R_*\). For \(U\ne0\) let \(\theta\) be the ordinary polar angle of \(V\) in the fixed normalized coordinates. The inversion of (5) takes the form \(V=\rho\,\gamma_h(s,q,p,\rho,\theta)e(\theta)\). The positive factor \(\gamma_h\), its reciprocal and all required fixed derivatives are uniformly bounded. Indeed substituting this form and dividing by \(\rho^2\) gives a smooth scalar equation with strictly positive derivative in \(\gamma_h\) on the bounded \(\rho\) interval, from the leading positive radial quadratic. The error terms and their derivatives are uniformly small for \(|V|\) bounded and \(x\ge R_*\). The same inversion extends smoothly as a function of \(\rho,\theta\) at \(\rho=0\). Thus we can compute in the variables \(q,p,\rho,\theta\) off the invariant transverse zero, with uniform estimates as \(\rho\downarrow0\).

Hamilton's equations in these variables have the following precise structure:
\[
 \begin{split}
 q'&=\partial_p A_h+O(x^{-2}\rho^2),\\
 p'&=-\partial_q A_h-2\rho^2+O(x^{-2}\rho^2),\\
 \rho'&=q'\rho+O(x^{-2}\rho),\\
 \theta'&=\Omega_0 x^2+O(1),
 \end{split} \tag{6}
\]
where \(\Omega_0\ne0\) is the signed leading transverse oscillator angular frequency in the fixed polar convention. In (6) the error in the first two lines has the same \(O(x^{-2}\rho^2)\) bound after an angle derivative, and other first derivatives in \(q,p,\rho\) are bounded. The remainder in the third line has \(O(x^{-2}\rho)\) angle derivative, bounded first derivatives, and \(\rho'/\rho\) uniformly bounded. The last line's remainder has all its first derivatives bounded, including the \(q\) derivative; the leading \(q\) derivative of that line is \(2\Omega_0 x^2\). We verify these properties directly.

At fixed \(U\), the exact canonical longitudinal equations are \(q'=\partial_p A_h+x^2\partial_p I_h\) and \(p'=-\partial_q A_h-2\rho^2-x^2\partial_q I_h\). Since \(\partial_p y=x^{-2}\) and \(\partial_q y=-2y=O(x^{-2})\), the mixed derivatives in (4), after multiplication by \(x^2\), cost \(O(x^{-2}\rho^2)\). The explicit cubic inverse-radius coefficient has derivative \(O(\sqrt{\hbar}x^{-1})\) relative to the quadratic, bounded by \(O(x^{-2})\) on this tube. The quartic transverse inverse-radius term and the quadratic lower term are smaller on bounded \(V\). Substituting the smooth radial inversion in (5) gives the same estimates after any fixed angle derivative, as each term has transverse degree at least two. The \(q,p,\rho\) derivatives have their explicit differentiated power bounds. This proves the first two lines and their required derivatives.

For the third line use the exact transverse Poisson cancellation. At fixed \(q,p\), the whole transverse Hamiltonian is \(x^2 I_h\), so its bracket with \(I_h\) vanishes identically. Thus
\[
 (\rho^2)'=2q'\rho^2+x^2\left(\partial_s I_h+
                           \partial_q I_h\,q'+\partial_p I_h\,p'\right).
\]
Here \(x^2\partial_s I_h=O(\hbar\rho^2)=O(x^{-2}\rho^2)\) since the coefficient derivatives contain \(\hbar\). The other terms have the same bound as above. Dividing by \(2\rho\) gives the third line, with smooth remainder proportional to \(\rho\) and the stated angle derivative. In particular no fast transverse term survives in this slow radial equation. The derivative of \(q'\rho\) in angle has size \(O(x^{-2}\rho^3)\), also bounded by \(O(x^{-2}\rho)\) for bounded \(\rho\).

Finally, the angular derivative is the angular component of the physical transverse Hamilton equation divided by \(|U|\). Its leading contribution from \(x^2 b_0|U|^2\) is the constant signed frequency \(\Omega_0 x^2\). The difference \(B_h(s,y)-b_0|\cdot|^2\) has coefficients \(O(h+x^{-2})\), so its angular contribution is \(O(hx^2+1)\). The cubic angular contribution has size \(O(\sqrt{\hbar} x)\), and the transverse-only quartic and quadratic corrections cost \(O(|U|^2+\hbar)\). All are bounded on the tube. Differentiating their coefficient and angle expressions gives the same bound for the first derivatives in \(q,p,\rho,\theta\): the potential large factors \(hx^2\) and \(\sqrt{\hbar}x\) remain bounded after one \(q\) derivative. The angular expressions extend in their polar variables at \(\rho=0\), since all nonconstant radial factors are smooth at that endpoint. This proves the last line with its derivative assertions.

Let a tangent vector in these variables have components \(\delta q,\delta p,\delta\rho,\delta\theta\). Endow it with the weighted Euclidean norm of
\[
 {\mathfrak v}
       =(\delta q,\delta p,\delta\rho,\ x^{-2}\rho\,\delta\theta). \tag{7}
\]
For \(U\ne0\) this is a positive norm of its variations. The linearized differential equation for \({\mathfrak v}\) has coefficients bounded uniformly on the large-radius part of the actual tube. Indeed in the first three rows the \(\delta\theta\) coefficient has size \(O(x^{-2}\rho^2)\) or \(O(x^{-2}\rho)\) as just proved. Replacing \(\delta\theta\) by \(x^2{\mathfrak v}_4/\rho\) makes these coefficients bounded on \(0<\rho\le C\). The other first derivatives are bounded there. In the fourth row, differentiation of \(x^{-2}\rho\) gives relative coefficient \(-2q'+\rho'/\rho\), bounded by (6). Multiplying the leading \(q\) derivative \(2\Omega_0 x^2\) of \(\theta'\) by \(x^{-2}\rho\) gives \(2\Omega_0\rho\), bounded. All the remaining row coefficients are bounded by the last line of (6) and its first derivatives. This proves the two-sided differential bound
\[
 \left|\frac{d}{ds}|{\mathfrak v}|^2\right|\le C |{\mathfrak v}|^2 .
 \tag{8}
\]
It retains the rapid phase variation but weights it so that coupling to the slow variables has bounded size.

The weighted norm in (7) and the original Euclidean variation norm are equivalent up to a factor \(C(1+x)\) in either direction on this tube. To verify it, \(\delta q=\delta x/x\), \(\delta p=x\delta\eta+\eta\delta x\), and \(\delta V=x\delta U+U\delta x\) give the corresponding upper bound for \(\delta q,\delta p,\delta\rho\), using the radial inversion and its bounded derivatives. Also \(\rho|\delta\theta|\le C|\delta V|\) from polar coordinates and \(\rho\asymp|V|\). Conversely differentiate \(V=\rho\gamma e(\theta)\) and \(U=x^{-1}V\); the angular term costs at most \(C x|\mathfrak v_4|\), since \(\partial_\theta V=O(\rho)\). The other terms give at most \(C(1+x)\) times the remaining components. The same factor controls \(\delta x,\delta\eta\). These estimates are uniform as \(\rho\downarrow0\).

In the complementary bounded-\(x\) region the critical energy bound (1) bounds the entire original phase-space vector, so the ordinary Euclidean variational equation of the full actual polynomial has bounded coefficients. Blend the squared norm (7) into the Euclidean squared norm using a fixed smooth cutoff in \(|x|\) supported in the large-radius chart and equal to one sufficiently far in that chart. On its bounded overlap the two norms are uniformly equivalent, and the derivative of the cutoff along the flow is bounded. Consequently the blended squared norm obeys the same form of two-sided differential bound as (8). The polar norm is used only off \(U=0\). The transverse-zero subspace is invariant by the even transverse symmetry and uniqueness, so any trajectory with nonzero transverse initial vector stays off it. Uniform bounds for the flow derivative on \(U=0\) follow by smooth dependence and a limit from these nearby nonzero transverse trajectories, in the same energy bootstrap with a slightly larger initial compact set. This removes the coordinate singularity without any assumed nonzero transverse action.

For the actual tube, throughout any subinterval of \([0,T]\), the Euclidean variational fundamental and its inverse thus have bounds
\[
 C(1+|x(s)|)(1+|x(r)|)e^{C|s-r|}\le C e^{C'T}.
\]
Here we used the actual radius bootstrap preceding (4). More precisely, write the first fundamental bound as \(C e^{A_0T}\), uniform over both orderings of any two times in that interval. There is a fixed \(B_0\) for which all vector-field derivatives of order \(\ell\ge2\) have bound \(C_\ell e^{B_0T}\) along the same tube. Indeed the full actual vector field is a polynomial of degree at most three, and its coefficient functions are uniformly bounded. The compact extension agrees with that polynomial on a neighborhood of the entire tube. Thus \(\ell>3\) gives zero there and a single exponential rate suffices for the remaining orders.

For fixed \(k\), the variational equation of order \(k\ge2\) has the same homogeneous fundamental as its first variation. Its inhomogeneous term is a finite sum of products of a derivative of the vector field of order \(\ell\ge2\) and \(\ell\) lower variations, of orders \(j_1,\ldots,j_\ell\ge1\) with \(\sum j_i=k\). No derivative of the fundamental is used in integrating this equation. If the lower variation estimates have exponent \(A(2j_i-1)T\), their product has exponent \(A(2k-\ell)T\le A(2k-2)T\). The vector-field derivative and the fundamental introduce at most \(e^{(A_0+B_0)T}\), and the integration length is at most \(T\le e^T\) for \(T\ge1\). Choose the common constant \(A\ge A_0+B_0+1\), enlarging it to cover the first derivative if needed. The finitely many partition multiplicities and the derivative constants are absorbed into \(C_k\), not an extra rate depending on \(k\). Induction gives
\[
 \boxed{\displaystyle
 \|D^k\Phi_h(s,r)\|\le C_k e^{A(2k-1)T},\qquad k\ge1, }\tag{9}
\]
with the same \(A\) for every fixed \(k\). The argument holds for either time ordering by using the corresponding first-variation fundamental. Cutoffs may be taken with support in the image of an initial compact set strictly inside the larger region where the energy bootstrap and these variational estimates hold. In particular (9) applies at their support derivatives as well. This estimate is singly exponential in the growing time for the complete actual polynomial, although the unweighted individual fast transverse angular derivatives may grow with its radius.

## Transported nested semiclassical cutoffs at logarithmic time

Use the compact real extension \(a_h\) above and its unitary evolution \(S_h\) with semiclassical parameter \(\hbar=h/T\). Choose finitely many nested initial compact scalar cutoffs \(\theta_\ell(0)\), equal to one on neighborhoods of the preceding supports, beginning outside the fixed support of the initial symbol \(\chi\). Choose all these cutoffs strictly inside the same fixed larger initial region. Transport each \(\theta_\ell\) exactly by the actual Hamilton flow of \(a_h\) over the interval of length \(T\). Their support nesting and their margins are preserved by that diffeomorphism. They all remain within the inner actual tube on which the extension equals the full actual polynomial. From (9) and the ordinary derivative chain rule, their transported symbol derivatives of order \(k\) are bounded by \(C_{\ell,k}e^{2AkT}\), uniformly over the growing time. Set \(\delta=2A\nu\). Thus all these symbols are of the semiclassical derivative class
\[
 |\partial_Z^\alpha \theta_\ell|\le C_{\ell,\alpha}h^{-\delta|\alpha|}.
\]
The constants in the exponential loss do not depend on the number of chosen nesting layers, although the fixed derivative multiplicative constants can. The compact symbol \(a_h\) itself satisfies derivatives bounded by \(C_\alpha h^{-\mu}\), with \(\mu=4C_0\nu\) from \(L_h\). Shrink \(\nu>0\) further so that \(\delta<1/2\) and \(6\delta+\mu<1\). This choice also preserves all earlier small-tube conditions.

For clarity, the Weyl calculus with these derivative losses is the ordinary finite symbol expansion at the reduced parameter \(\hbar h^{-2\delta}\). In fact dilate the phase-space coordinate \(Z=h^\delta Z'\) in the Weyl integral, with the corresponding unitary position dilation. The new parameter is \(\hbar h^{-2\delta}\). Each rescaled derivative of our symbols, after multiplying \(a_h\) by \(h^\mu\), is bounded uniformly. Thus the standard fixed-order Weyl expansion and bounded-derivative operator estimate apply at that reduced parameter. On returning to the original variables, its product remainder after any prescribed order \(K\) is bounded by the corresponding power \((\hbar h^{-2\delta})^K\) times the original symbol amplitudes. This argument is valid for our compact scalar symbols and for identity plus compact ones, with uniform bounded derivative seminorms. The positive exponent \(1-2\delta\) allows arbitrary powers by increasing the fixed expansion order.

Put \(b_\ell=1-\theta_\ell\) and \(B_\ell=b_\ell^w\). Their Heisenberg derivative under \(a_h^w\) has exact cancellation of its leading Poisson bracket because of the Hamilton transport. The first remaining Weyl commutator term is of third differential order, so its divided operator size is bounded by
\[
 h^{-\mu}\hbar^2 h^{-6\delta}
                   =O(h^\gamma),\qquad \gamma=2-\mu-6\delta>1 .
\]
All retained higher derivative terms are supported on the transported transition of \(b_\ell\), since every term contains its positive-order derivative. Their higher powers of the reduced parameter preserve this bound, and the sufficiently high-order remainder is arbitrarily small. The same holds for the derivative of the exact squared observable \(B_\ell^*B_\ell\), using the finite Weyl product with \(b_\ell\). Every retained term there remains on its transition and has size \(O(h^\gamma)\) in operator norm.

Choose a transported scalar cutoff \(\eta_\ell\) equal to one on a neighborhood of that transition and supported where \(b_{\ell-1}=1\). Its derivative bounds are the same. Insert it on both sides of the localized derivative terms, changing them only by an arbitrary-order remainder. Indeed all finite derivative terms of the product correction vanish by the nested symbol supports, and the reduced-parameter remainder just proved is arbitrarily small. Likewise \(\eta_\ell^w=\eta_\ell^w B_{\ell-1}+O(h^M)\) for every fixed \(M\). For an initial input \(w(0)=\chi^w f\) and \(w(s)=S_h(s,0)\chi^w f\), this gives the exact norm derivative estimate
\[
 \left|\partial_s\|B_\ell(s)w(s)\|^2\right|
       \le C_\ell h^\gamma\|B_{\ell-1}(s)w(s)\|^2
                                    +O(h^M)\|f\|^2. \tag{10}
\]
For the first layer use the bounded norm of \(w\) in place of the preceding cutoff. All initial exterior products with \(\chi^w\) are arbitrary-order small since their supports are separated initially. Integrate (10) over the length \(T=\nu\log(1/h)\) and induct on the finite nested cutoff layers. Each layer contributes a factor \(T h^\gamma\), which for small \(h\) is bounded by \(C h^{\gamma/2}\). For any prescribed final power choose finitely many layers and sufficiently high fixed symbol expansions. The final exterior norm is \(O(h^M)\) for arbitrary prescribed \(M\), uniformly over the growing interval.

These bounds also apply in each fixed weighted graph norm needed for the full actual Weyl polynomial. To check it use the semiclassical oscillator \(W_\hbar=1+|Q|^2+|\hbar D_Q|^2\) in the two scaled position variables. Commuting a fixed power \(W_\hbar^m\) with the compact symbol \(a_h^w\) has an exact finite expansion since the first symbol is polynomial. After division by \(\hbar\) the compact commutator terms have at worst fixed polynomial factors in \(L_h\) and \(h^{-1}\), hence a norm bound \(C_m h^{-C_m'}\) with fixed exponent. Variation of constants with the ordinary unitary evolution therefore gives
\[
 \|W_\hbar^m S_h(s,r)v\|\le
       \|W_\hbar^m v\|+C_mT h^{-C_m'}\|v\|.
\]
The graph norm of the initial compact symbol \(\chi^w f\) has such bounds, and the transported exterior cutoffs are bounded on these fixed weighted spaces with fixed powers of \(h^{-1}\). This follows by their finite commutators with the oscillator powers and the derivative semiclassical estimates above. Interpolation between a higher graph moment and the arbitrary-order small exterior norm from (10) now gives arbitrary-order weighted exterior smallness, by first choosing sufficiently many cutoff layers. All these operations are on Schwartz vectors at fixed \(h\), propagated by the compact generator, and extend by their bounded estimates to the localized Hilbert inputs.

## Actual reachability and the logarithmic occupation bound

For the Schwartz path \(w(s)=S_h(s,0)\chi^w f\), the divided residual against the full actual symbol (2) is
\[
 \hbar^{-1}(P_h^w-i\hbar\partial_s)w
       =\hbar^{-1}\operatorname{Op}_\hbar^w((1-\rho(Z/L_h))P_h)w.
\]
It is \(O(h^M)\|f\|\) in Hilbert norm for arbitrary fixed desired \(M\), uniformly over \(s\in[0,T]\), by (10) and its graph estimate. The symbol \(1-\rho(Z/L_h)\) is supported strictly away from the transported inner cutoffs. Its polynomial Weyl operator can be right-composed with the last exterior cutoff, to arbitrary-order weighted error. To verify this without extending the bounded-symbol calculus to an unbounded right factor, subtract the compact operator \(\operatorname{Op}_\hbar^w(ho_hP_h)\) from the full polynomial \(P_h^w\), and apply both to the last transported inside cutoff. The Weyl product with \(P_h\) is finite, and its derivative terms there coincide with those of \(ho_h P_h\) because \(ho_h=1\) on the entire inside cutoff support neighborhood. The compact product remainder is therefore arbitrary-order small. This proves the stated exterior composition. This uses the finite Weyl product remainder in the derivative class as above, with the additional fixed polynomial weights in the unbounded exterior variable. Equivalently one may compose the exterior polynomial action with a sufficiently high inverse oscillator weight to apply the bounded derivative estimate. The cutoff support factors and weights contribute at most fixed powers of \(h^{-1}\), absorbed by the arbitrary-order exterior bounds. Integrating over \(T\) retains arbitrary chosen powers.

Reverse the path parameter to physical forward time and return by the isotropic unitary scaling \(\mathcal S_h^{-1}\), including the fixed physical shear and fixed transverse normalization. The starting physical norm equals the desired terminal norm \(\|\mathcal S_h^{-1}\chi^w f\|\), because the compact reverse propagation is unitary. At fixed \(h\) this path is Schwartz, so its positive-shift residual converges uniformly in Hilbert norm to the physical real residual. The contractive shifted variation formula and weak lower semicontinuity of its boundary give an actual initial test vector \(\psi_h\) with this norm and
\[
 \|V(c+h,c)\psi_h-\mathcal S_h^{-1}\chi^w f\|\le C_{\chi,M}h^M\|f\|
 \quad\text{for every chosen }M .
\]
Apply the elementary approximate reachability inequality to the real contraction \(V(c+h,c)\), and \(Q_c(c+h)\le1-V(c+h,c)V(c+h,c)^*\). We obtain
\[
 \boxed{\displaystyle
 \|Q_c(c+h)^{1/2}\mathcal S_h^{-1}\chi^w\|
               \le C_{\chi,M}h^M
                    \quad\text{for all fixed }M . }\tag{11}
\]
The positive \(\nu\) defining the logarithmic isotropic time and radius is fixed for this cutoff and the actual polynomial. It is independent of the desired order \(M\); choosing more nested cutoffs and higher fixed expansions does not change \(\nu\).

Let \(W=1+N_1+N_2\) be the original physical total oscillator weight. The conjugate \(R^{-2}W\) in the isotropic scaled chart is the semiclassical Weyl operator of a fixed positive quadratic symbol \(w_2(Z)\) plus a scalar \(O(\hbar)\). Its eigenvalues and multiplicities remain those of the scaled physical oscillator. For any fixed \(C>0\), choose a compact symbol \(\chi\) equal to one on a neighborhood of \(\{w_2\le C+1\}\). The projection onto \(W\le C R^2\) is localized by this Weyl cutoff to arbitrary order in \(\hbar\), by the quadratic elliptic spectral parametrix. In detail on the support of \(1-\chi\), \(w_2-e\) is uniformly separated from zero for all its scaled eigenvalues \(e\le C+O(\hbar)\). Dividing \(1-\chi\) by \(w_2-e\) and correcting the finite Weyl product with the quadratic through any fixed order yields the exterior cutoff as a factored polynomial spectral expression plus arbitrary-order bounded remainder. Applied to those eigenstates, the factored term vanishes. The number of states counted with multiplicity is \(O(\hbar^{-2})\) for two oscillators, so summing their uniform exterior norm estimates still gives arbitrary-order projection error. This is the same quadratic spectral localization argument as for the earlier isotropic estimate.

Combining this with (11) at the chosen cutoff and \(R^2=T/h\), we find a fixed \(\nu_*>0\) such that
\[
 \boxed{\displaystyle
 \left\|Q_c(c+h)^{1/2}
 \mathbf1_{\{W\le\nu_* h^{-1}\log(1/h)\}}\right\|
                    \le C_M h^M\quad\text{for all fixed }M . }\tag{12}
\]
The compression of the complementary projection implies the same operator-scale bound for the low occupation part of every transported unit critical complementary direction. Hence any hypothetical entrance must carry its norm well above this logarithmically growing isotropic occupation threshold, as well as avoiding the bounded anisotropic scaled phase-space regions excluded previously. The logarithmic improvement uses the adapted tangent estimate of the full actual polynomial on its growing tube. It leaves larger physical radii and unbounded anisotropic scaled variables for further study.

## Replay

The companion replay reconstructs the actual divided transverse action (4) from the pinned coefficient source, checks the leading exact Hamiltonian and weighted tangent identities, and performs a numerical variational diagnostic along a critical pure longitudinal ray with exponentially growing position. It also checks a finite set of actual nearly pure mixed rays in the adapted normal coordinates. The logarithmic-time choice is tested by rational exponent inequalities for the derivative-loss and tube conditions. The operator bounds (11)–(12) follow from the analytical estimates above.
