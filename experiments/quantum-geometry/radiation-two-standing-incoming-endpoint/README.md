# Unitary approach to the first coupled radiation threshold

Consider the genuine two-standing-scalar-mode reduced ADM radiation Hamiltonian with wave numbers one and two, positive free oscillator, pure cubic Wick interaction at real coupling \(\lambda\ne0\), and pure quartic Wick interaction at coupling \(\lambda^2\). Use the fixed physical curvature oscillator representation \(L^2(\mathbb R^2)\). Its first loss of negative ellipticity occurs at \(t_c=\sqrt{\zeta}/2\), where \(\zeta\) is the first single-mode discriminant root. At this threshold the unique projective zero of its quartic is in the second oscillator, with a strictly negative projective Hessian and a positive transverse parameter derivative.

We establish a strong unitary endpoint for the subcritical nonautonomous propagation, including the actual cubic interaction and the ordering corrections. The real weak total-occupation cutoff family has that same unitary endpoint. Every crossing map from a strictly earlier source factors exactly through this unitary endpoint and the critical-source map. Consequently the forward norm-defect question for precritical sources reduces to the critical-source question.

[Coupled threshold and drift](https://github.com/the-omega-institute/trureturing-experiments/issues/2503) · [Projective Morse certificate](https://github.com/the-omega-institute/trureturing-experiments/issues/2506) · [One-standing unitary endpoint](https://github.com/the-omega-institute/trureturing-experiments/issues/2442)

## The rotating canonical frame

Write the actual physical generator as \(H(t)\). The oscillator quadratures are \(q_j,\xi_j\), with \(D_j=-i\partial_{q_j}\) implementing \(\xi_j\). Its homogeneous real Weyl symbol of degree four is the negative-definite quartic for \(t<t_c\). The coefficients of all its Weyl terms are smooth at the positive endpoint. The cubic is of bidegree \((2,1)\) in the two oscillator blocks. The higher Wick symbols give their Weyl lower-degree terms by the finite inverse heat expansion \(e^{-\Delta/4}\) in the original normalized quadratures. In particular all terms of degree at most two have smooth real coefficients.

Restrict the homogeneous quartic to the unit circle in the second oscillator plane. At \(t_c\) its zero direction is a nondegenerate maximum, and its critical value has strictly positive time derivative by the projective Morse result. Choose a smooth angle for the continuation of this stationary direction by the implicit function theorem. The physical canonical map from the amplitude chart is smooth and invertible at this reading. The signs of the Hessian and of the derivative at the critical zero are unchanged under this map and the normalization to the unit circle, since the quartic and its full gradient vanish at that direction. Thus this continuation is available directly in the physical oscillator plane.

Implement its rotation by \(S(t)=e^{-i\theta(t)\mathcal N_2}\), where \(\mathcal N_2\) is the second number operator and the angle is chosen so that the first position axis in the rotated second plane maps to the stationary direction. The unitary rotates the second position and momentum letters exactly, and therefore implements Weyl polynomial covariance. It commutes with the total number \(\mathcal N\). If \(\psi_{\mathrm{phys}}=S(t)\psi\), the actual generator for \(\psi\) becomes
\[
 H_{\mathrm{rot}}(t)=S(t)^*H(t)S(t)-iS(t)^*S'(t)
                    =S(t)^*H(t)S(t)-\theta'(t)\mathcal N_2 .
\tag{1}
\]
This connection is a smooth quadratic plus a scalar. It and its time derivative are included in the following symbol estimates. The rotation may be chosen analytic near the endpoint, so bounded derivatives of its connection are available.

In the rotated second plane put \(x=q_2\), and let \(Y=(\xi_2,q_1,\xi_1)\in\mathbb R^3\) denote the other three phase-space coordinates. The full homogeneous principal symbol has the form
\[
 P_{4,t}(x,Y)=-\epsilon(t)x^4+x^2B_t(Y)+xC_t(Y)+D_t(Y),
\tag{2}
\]
where \(B_t,C_t,D_t\) are homogeneous of degrees two, three and four in \(Y\). The first block is even, so an \(x^3Y\) term could involve only \(\xi_2\). Its coefficient vanishes by stationarity of the rotated pure quartic on the second plane unit circle. The stationary value is \(-\epsilon(t)\), where \(\epsilon>0\) on a left neighborhood of \(t_c\). The positive derivative of the stationary value at the threshold gives, after shrinking this neighborhood,
\[
 \epsilon(t)\asymp t_c-t,\qquad \epsilon'(t)\le0 .
\tag{3}
\]
The projective Hessian at the endpoint makes \(B_{t_c}\) negative definite as a quadratic on the three-dimensional transverse space. The same strict inequality persists on the left neighborhood.

There are fixed constants \(c,C>0\) on that neighborhood such that
\[
 c\left(\epsilon x^4+x^2|Y|^2+|Y|^4\right)
 \le -P_{4,t}(x,Y)
 \le C\left(\epsilon x^4+x^2|Y|^2+|Y|^4\right).
\tag{4}
\]
To prove the lower bound near the two degenerate unit-sphere points, use \(|Y|\le\eta |x|\) for sufficiently small fixed \(\eta>0\). The negative \(B_t\) supplies a strict uniform multiple of \(x^2|Y|^2\), which absorbs the bounds \(C|x||Y|^3+C|Y|^4\) of the other two terms. Also \(|Y|^4\le\eta^2x^2|Y|^2\) in this region. On the complementary compact portion of the unit sphere, the quartic at \(t_c\) is strictly negative by uniqueness of its projective zero. The strict negative bound persists nearby and implies (4) there by homogeneity and boundedness of \(\epsilon\). The upper bound follows directly from (2). The proof therefore controls all transverse directions, including coupled directions away from the pure second oscillator.

The rotated cubic principal term still has the form \(xT_t(U)+\xi_2S_t(U)\) for homogeneous quadratics in \(U=(q_1,\xi_1)\). For each fixed \(\eta>0\) its absolute value, and that of its coefficient derivative, satisfy the uniform bound
\[
 C(|x|+|Y|)|Y|^2
 \le \eta(x^2|Y|^2+|Y|^4)+C_\eta |Y|^2 .
\tag{5}
\]
The bound follows from the two elementary Young inequalities for \(|x|\) and \(|Y|\) against their squares. It permits absorption of the genuine cubic without needing any control by \(\epsilon x^4\). General quadratic and linear terms, including (1), have magnitude at most \(C(1+x^2+|Y|^2)\), and the same holds for their coefficient derivatives.

## Uniform positive anisotropic energy

Let \(W=1+\mathcal N\), and choose sufficiently large fixed \(L,C_0>0\). Define the energy operator on the Schwartz core in the rotated frame by
\[
 K(t)=-H_{\mathrm{rot}}(t)+Lx^2+C_0\,1.
\]
It will be compared with the nonnegative classical polynomial
\[
 E_{\epsilon}(x,Y)=\epsilon x^4+x^2|Y|^2+|Y|^4+x^2+1 .
\tag{6}
\]
The comparison uses anti-Wick quantization. In two oscillators, normalized coherent state labels are \(z_j=(q_j+i\xi_j)/\sqrt2\), and for a real polynomial \(a\) the anti-Wick form is
\[
 \operatorname{Op}_{\rm AW}(a)
 =\int_{\mathbb C^2} a(q,\xi)|z_1,z_2\rangle\langle z_1,z_2|
                                  \frac{d^2z_1d^2z_2}{\pi^2}.
\tag{7}
\]
The Weyl symbol of (7) is \(e^{\Delta/4}a\), according to the normalized Gaussian coherent state kernel. Thus a Weyl polynomial \(Q\) has exact anti-Wick symbol \(e^{-\Delta/4}Q\). The powers of the heat operator terminate. This is a coefficient identity on polynomials, and (7) preserves pointwise symbol inequalities as quadratic form inequalities on Schwartz states. The distinction between the Wick-to-Weyl conversion in the physical Hamiltonian and this further Weyl-to-anti-Wick conversion matters for the lower coefficients. Both conversions lower degree by two at each nonconstant step.

The anti-Wick symbol of \(K(t)\) is the sum of \(-P_{4,t}\), the negative cubic, \(Lx^2+C_0\), and lower-degree terms. All the lower-degree coefficients are uniformly bounded, apart from their prescribed dependence on the fixed constants \(L,C_0\). The anti-Wick correction to \(Lx^2\) is the constant \(-L/2\). Use (4) to absorb the quartic contribution of (5) with small \(\eta\), and absorb the remaining multiples of \(|Y|^2\) by a small multiple of \(|Y|^4\) and a constant. Then take \(L\) large enough for the \(x^2\) lower bound, and \(C_0\) large enough for the constant lower bound including the \(-L/2\) term. The upper bound follows by the same inequalities. Consequently there are uniform constants \(c_1,C_1>0\) such that
\[
 c_1\langle\psi,\operatorname{Op}_{\rm AW}(E_\epsilon)\psi\rangle
 \le \langle\psi,K(t)\psi\rangle
 \le C_1\langle\psi,\operatorname{Op}_{\rm AW}(E_\epsilon)\psi\rangle .
\tag{8}
\]
In particular \(K(t)\) is positive on the common core. Since \(1+|Y|^4\ge c(1+|Y|^2)\), (6) controls \(1+x^2+|Y|^2\) uniformly. The anti-Wick symbol of the latter is the coherent state integral of \(1+2(|z_1|^2+|z_2|^2)\), whose operator is \(1+2(\mathcal N+2)\). Therefore
\[
 \langle\psi,W\psi\rangle\le C_2\langle\psi,K(t)\psi\rangle .
\tag{9}
\]
For completeness, the diagonal value of \(\operatorname{Op}_{\rm AW}((\sum_j|z_j|^2)^m)\) at occupation \((n_1,n_2)\) is \((n_1+n_2+2)(n_1+n_2+3)\cdots(n_1+n_2+m+1)\). Angular integration makes it diagonal. The two independent radial integrals have Gamma shapes \(n_j+1\). Their sum has Gamma shape \(n_1+n_2+2\), which gives the asserted integer moments.

The derivative of the energy has a uniform upper form bound. Its principal term in the anti-Wick symbol is
\[
 \epsilon'(t)x^4-x^2 B'_t(Y)-x C'_t(Y)-D'_t(Y).
\]
The potentially uncontrolled pure fourth power has nonpositive coefficient by (3). The other three terms are bounded above by \(C(x^2|Y|^2+|Y|^4)\), using \(2|x||Y|^3\le x^2|Y|^2+|Y|^4\). Differentiation preserves the missing \(x^3Y\) term in (2), because the smooth moving frame was chosen stationary at every time. The connection derivative contributes only degree two. The derivative of the Wick and anti-Wick lower corrections also has bounded coefficients of degree at most two. Use (5) and the lower-degree bounds as above. Since \(L,C_0\) are constant, this gives the pointwise anti-Wick upper bound by \(CE_\epsilon\), and hence
\[
 \langle\psi,K'(t)\psi\rangle\le C_3\langle\psi,K(t)\psi\rangle .
\tag{10}
\]

## Integrable commutator estimate

The exact Weyl commutator of the real polynomial \(P_t\) of \(H_{\mathrm{rot}}\) with the quadratic \(x^2\) gives
\[
 i[H_{\mathrm{rot}},x^2]=
       \operatorname{Op}^w(2x\partial_{\xi_2}P_t).
\tag{11}
\]
The sign is fixed by \(D_2=-i\partial_x\) and \(i[D_2,x^2]=2x\). For the quadratic \(x^2\) all higher odd contractions in the Weyl product vanish, so (11) is an exact polynomial identity.

The derivative of the pure power \(-\epsilon x^4\) is zero in (11). From the second term of (2) the largest possibly uncontrolled power is \(x^3\partial_{\xi_2} B_t(Y)\), bounded in magnitude by \(C|x|^3|Y|\). For \(t<t_c\),
\[
 |x|^3|Y|\le \frac{1}{2\sqrt\epsilon}
               \left(\epsilon x^4+x^2|Y|^2\right).
\tag{12}
\]
The derivatives of the last two terms of (2) yield \(x^2|Y|^2\) and \(|x||Y|^3\) bounds, both controlled by (6). The \(xT_t(U)\) cubic term is independent of \(\xi_2\). The \(\xi_2S_t(U)\) term gives \(2xS_t(U)\), controlled by (5). The lower-order terms in (11), including the rotation connection, are bounded by \(C(1+x^2+|Y|^2)\).

Passing to the anti-Wick symbol of (11) adds only bounded lower-degree terms of degree at most two. No singular coefficient is introduced by this conversion since the original polynomial coefficients and their derivatives are bounded. Thus (12) and (6) bound the absolute value of that anti-Wick symbol by \(C(1+\epsilon^{-1/2})E_\epsilon\). By (7) and (8) this implies
\[
 \big|\langle\psi,i[H_{\mathrm{rot}},x^2]\psi\rangle\big|
     \le C_4(1+\epsilon^{-1/2})\langle\psi,K(t)\psi\rangle .
\tag{13}
\]
The coefficient in (13) is integrable up to \(t_c\) by (3).

## Common domain on compact subcritical intervals

The operator-domain facts used in the energy argument can be verified directly with polynomial quantization. Fix any compact strictly subcritical interval. On it the negative homogeneous quartic is elliptic in all four phase-space dimensions. Hence the real polynomial \(-H_{\rm rot}\) is semibounded on the finite product Hermite core by anti-Wick conversion of its symbol and absorption of its lower-degree terms. Add a scalar to obtain a symmetric \(A\ge1\) there.

Every polynomial of degree at most four in the creation and annihilation letters has a fixed finite set of occupation increments. Its matrix entries are bounded by \(C(1+\mathcal N)^2\) at each row or column. Let \(\chi_K\) be the diagonal smooth cutoff of the total occupation, equal to one below \(K\), zero above \(2K\), with differences on the finite increments bounded by \(C/K\). A vector \(u\in\ker(A^*\mp i)\) satisfies the exact finite-test identity
\[
 \langle\chi_Ku,A\chi_Ku\rangle
   =-\tfrac12\langle u,[\chi_K,[\chi_K,A]]u\rangle .
\tag{14}
\]
Indeed the real part of its adjoint equation against \(\chi_K^2u\) vanishes, and expanding the double commutator gives (14). The matrix entries of the double commutator are the original entries multiplied by the squared cutoff differences. They have a uniform bound, are supported at total occupation comparable to \(K\) up to the fixed increments, and have a uniformly bounded number of nonzero terms per row and column. Hence the right side of (14) tends to zero in magnitude, bounded by a constant times the vanishing squared occupation tail of \(u\). As the left side is at least \(\|\chi_Ku\|^2\), the deficiency vector is zero. This proves essential self-adjointness on the finite core.

Its common operator domain is \(D(W^2)\). The finite-increment bound gives \(\|H_{\rm rot}\psi\|\le C\|W^2\psi\|\) on the core. For the reverse graph bound use the real Weyl symbol of \(H_{\rm rot}^2\) on Schwartz states. The finite Weyl polynomial product has principal term \(P_{4,t}^2\) of degree eight. This is strictly positive elliptic, uniformly on the compact subcritical interval, and all other terms have degree at most seven. Its anti-Wick symbol therefore satisfies \(e^{-\Delta/4}\operatorname{symbol}(H_{\rm rot}^2)\ge c(x^2+|Y|^2)^4-C\), by absorption of the bounded lower-degree coefficients. Applying (7) and its radial moment formula gives
\[
 \|H_{\rm rot}\psi\|^2\ge
 16c\langle\psi,(\mathcal N+2)(\mathcal N+3)(\mathcal N+4)(\mathcal N+5)\psi\rangle
                 -C\|\psi\|^2 .
\tag{15}
\]
The right-hand polynomial is bounded below by a positive multiple of \(W^4\) up to the indicated scalar. This is the reverse graph estimate. All identities used in (14)–(15) apply on the finite product Hermite core. The graph norm equivalence there completes its closure to \(D(W^2)\). All bounds are uniform on each fixed compact subcritical interval. The actual physical generator \(H(t)\) satisfies the same domain statement.

The smoothly varying generators are continuously differentiable as maps \(D(W^2)\to L^2\), by the finite-increment bounds on the coefficients and their derivatives. The common-domain evolution theorem for self-adjoint generator families gives a unitary propagator on each compact subcritical interval, preserving the common domain and continuous in its graph norm for initial data there. This is the usual stable skew-adjoint common-domain theorem applied to \(-iH(t)\) or to \(-iH_{\rm rot}(t)\). The propagators on overlapping compact intervals agree by uniqueness. They define the subcritical propagator up to \(t<t_c\). The rotation maps \(D(W^2)\) onto itself, since it commutes with \(W\), and (1) identifies their propagated states.

## Endpoint graph and norm control

The energy and derivative estimates (8)–(13) were proved on Schwartz states by polynomial identities. Their mixed form versions extend to \(D(W^2)\) by graph density. In particular the commutator in (13) means the mixed pairing of \(H_{\rm rot}\psi\) with \(x^2\psi\). Both vectors are Hilbert-valued on this domain. The estimate requires no application of \(H_{\rm rot}\) twice to a graph-domain vector. Likewise the form of \(\operatorname{Op}_{\rm AW}(E_\epsilon)\) extends on that domain by the degree-four polynomial bounds.

Take an initial vector \(\psi_s\in D(W^2)\) at a strictly subcritical time \(s\), and its rotated orbit \(\psi(t)\). On compact strictly subcritical intervals it is graph-continuous and Hilbert-strongly differentiable. For \(J(t)=\langle\psi(t),K(t)\psi(t)\rangle\) these properties give the product rule
\[
 J'(t)=\langle\psi,K'\psi\rangle
          +2\operatorname{Re}\langle-iH_{\rm rot}\psi,K\psi\rangle
       =\langle\psi,K'\psi\rangle+
                    L\langle\psi,i[H_{\rm rot},x^2]\psi\rangle .
\tag{16}
\]
Here and below the inner product is antilinear in its first argument. The derivative in the first term follows from graph-norm continuity and coefficient differentiability. For the vector-increment terms, the difference quotient converges in Hilbert norm to \(-iH_{\rm rot}\psi\) and the complementary factors converge in Hilbert norm by graph continuity. The \(-H_{\rm rot}\) and scalar terms in \(K\) have zero contribution to the real part. Thus (16) only uses mixed forms.

Equations (10) and (13) imply
\[
 J'(t)\le C(1+\epsilon(t)^{-1/2})J(t).
\tag{17}
\]
Start the estimate in the left neighborhood where (3)–(4) hold, using ordinary subcritical propagation to its left endpoint if necessary. Gronwall's inequality and integrability of (17) give \(\sup_{t<t_c}J(t)<\infty\) for each such initial state. By (9),
\[
 \sup_{t\uparrow t_c}\langle\psi(t),W\psi(t)\rangle<\infty.
\tag{18}
\]
The rotation commutes with \(W\), so (18) is also valid for the original physical orbit. The total-occupation projection \(P_R\) onto \(n_1+n_2\le R\) has finite rank. In either frame,
\[
 \|(1-P_R)\psi(t)\|^2
   \le \frac{1}{1+R}\langle\psi(t),W\psi(t)\rangle .
\tag{19}
\]
The bound is uniform near the endpoint for each graph-domain initial state.

Let \(U(t,s)\) denote the physical subcritical unitary propagator. The inverse-endpoint family \(U(s,t)\) converges strongly as \(t\uparrow t_c\). Indeed on a fixed finite Hermite test vector \(\phi\) its source derivative is \(iU(s,t)H(t)\phi\), bounded uniformly near \(t_c\) because all the polynomial coefficients extend there. Integration gives a strong Cauchy limit on this dense set, and the norm-one bound extends strong convergence to every Hilbert vector. Denote this isometric limit by \(T\). For any fixed input, adjointness gives the weak limit \(U(t,s)\psi_s\rightharpoonup T^*\psi_s\). For graph-domain input the finite projections in (19) are relatively compact and their complementary tails vanish uniformly. This gives norm-precompactness of the physical forward orbit. Every norm cluster point equals the unique weak limit \(T^*\psi_s\), so the orbit converges strongly. Density of \(D(W^2)\) and unitarity of all \(U(t,s)\) then give strong convergence on all Hilbert vectors.

The strong limits are inverse to one another since the two products of inverse propagators are the identity and both limiting families have bounded norm. Thus the endpoint \(U(t_c,s)=T^*\) is unitary. It has inverse \(U(s,t_c)=T\).

## Identification with the real weak family and crossing factorization

Use the physical time coordinates for the real weak total-occupation family \(V(t,s)\) of the two-mode drift result. Undoing its analytic increasing time and scalar addition returns precisely the physical Hamiltonian and its real cutoffs. On every compact strictly subcritical interval, the real finite-section propagators converge strongly to the common-domain unitary \(U\). To verify this, start with data in \(D(W^2)\) and use variation of constants between the finite sections \(P_RH(t)P_R\), extended by zero outside the retained space, and the full graph-continuous orbit. The difference is bounded in norm by the time integral of
\[
 \|(P_RH(r)P_R-H(r))\,U(r,s)\psi_s\|.
\]
The compressions converge to \(H(r)\) on \(D(W^2)\), since \(P_R\to1\) in that graph norm and \(H(r)\) is bounded from it to the Hilbert space. The convergence is uniform on the compact graph image of the orbit, using uniform operator bounds and finite-net approximation. The integral tends to zero, and density extends strong convergence to all data. The unique weak family therefore agrees with \(U\) at every strictly subcritical ordered pair.

By its joint weak continuity, the real weak family at the critical endpoint \(V(t_c,s)\) is also \(U(t_c,s)\) for \(s<t_c\), which we have proved unitary.

The weak family has strong source-time continuity on fixed inputs, uniformly over ordered targets. For a finite initial test vector this follows from integrating the original finite-section source derivative \(iV_R(t,r)P_RH(r)P_R\) applied to that test, with a uniform bound by the finite-column image of the smooth polynomial. The uniform contraction bound extends that estimate by dense approximation to any Hilbert input. Passing to the real weak limit preserves the resulting continuity by lower semicontinuity of the Hilbert norm. In particular this continuity includes a source passing through \(t_c\).

The two-mode weak uniqueness theorem also supplies ordered composition for all ordered endpoints at almost every intermediate time. Fix \(s<t_c<t\) in the drift interval and choose good intermediate times \(r_j\in(s,t_c)\) approaching \(t_c\) from below. Then
\[
 V(t,s)=V(t,r_j)V(r_j,s)=V(t,r_j)U(r_j,s).
\]
The fixed-input strong source continuity and the strong unitary endpoint allow passage to the limit in this product. Thus the crossing factorization holds at every such pair,
\[
 \boxed{\quad V(t,s)=V(t,t_c)U(t_c,s),\qquad s<t_c<t .\quad}
\tag{20}
\]
In particular
\[
 1-V(t,s)^*V(t,s)=
 U(t_c,s)^*\bigl(1-V(t,t_c)^*V(t,t_c)\bigr)U(t_c,s).
\tag{21}
\]
This identifies the entire positive forward defect operator for every strictly precritical source, up to the proved unitary equivalence, with the critical-source defect. Its rank and nonzero spectrum are therefore independent of the chosen precritical source for a fixed postcritical target. The forward critical-source question remains the corresponding norm-loss question for any crossing pair. The one-sided unitary approach and the factorization have now been obtained for the genuine coupled polynomial, including its cubic and lower Wick terms.

## Replay

Run the accompanying script with mpmath and the pinned two-standing coefficient and frozen quantum-channel scripts. Their digests are checked. Pass their paths using the named --two and --channels arguments when their directories differ from the standard adjacent experiment layout.

The exact rational portion verifies the quadratic commutator (11) by normal-order coefficients for all fifteen longitudinal Weyl monomials of degree at most four, the two finite heat conversions on all 495 four-variable monomials of degree at most eight, and 180 radial Gamma moment cases including the energy and graph norms in (9) and (15). These computations use rational coefficients, represented by real and imaginary pairs for the commutator.

The actual coefficient diagnostic reconstructs the physical two-oscillator polynomial from the pinned frozen-channel script at the three subcritical readings \(X=0.02745,0.027455,0.02745537\) with \(M=a_{\rm rad}=\lambda=1\). It finds the stationary physical second-mode rotation using 85-digit arithmetic, checks the disappearance of the longitudinal cubic-direction quartic term, and checks the strictly negative transverse coefficient matrix. The stationary deficits \(\epsilon\) decrease from approximately \(2.52\times10^{-10}\) through \(1.75\times10^{-11}\) to \(1.96\times10^{-13}\) in these units. The actual cubic retains its precise block bidegree after rotation. The proof of the endpoint uniform estimate and crossing factorization is the analytic argument above.
