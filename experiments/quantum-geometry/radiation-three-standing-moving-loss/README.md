# Moving boundary channels and strict norm loss for three-standing radiation

The actual three-standing radiation polynomial has moving outgoing references on every compact strictly postcritical interval sufficiently close to the first mixed threshold. Each reference has an exact positive initial squared-norm loss rate for the real weak propagator. Every finite collection of transverse oscillator channels and spatial ends gives the corresponding finite-dimensional flux form. This implies infinite-rank forward and reverse defects at strict pairs.

[Three-standing projective and canonical pole geometry](https://github.com/the-omega-institute/trureturing-experiments/blob/75abb35cf88079d51f1781e61679176d7a3ed3c1/experiments/quantum-geometry/radiation-three-standing-projective-flow/README.md)

## A real moving chart for the lower-shift equation

Use the analytic increasing positive-drift clock and affine scalar addition of the three-standing construction, with physical Weyl generator \(A(t)\). In fixed physical quadratures the analytic lower shift is
\[
 A(t-i\delta)=A(t)-i\delta A'(t)+\delta^2 E_\delta(t)
\]
with \(E_\delta\) a polynomial operator of degree at most four whose coefficients are uniformly bounded on the strict interval. All time derivatives of \(A\) are at fixed physical quadratures.

Choose the smooth real symmetric-pole symplectic chart and chirp by its outgoing slope. Their composition maps the first position axis to the physical normalized outgoing ray, with \(x=1\) in the chart. Let \(M(t)\) be a smooth real metaplectic lift of this composition. The lift exists on the time interval by the metaplectic covering and is a smooth automorphism of the Schwartz space. Its connection
\[
                 K(t)=-iM(t)^*M'(t)
\]
is a real quadratic Weyl generator on the Schwartz space. This follows by differentiating the real symplectic lift, whose Lie algebra consists of real Hamilton matrices. Any additional smooth scalar phase contributes only a real scalar. Use the same real \(M(t)\) for every \(\delta\). The shifted generator in these coordinates is
\[
 H_\delta= M^*A(t-i\delta)M+K
         =H_0-i\delta Q^w+\delta^2\widetilde E_\delta,\qquad
 H_0=M^*A(t)M+K,\quad Q^w=M^*A'(t)M .                             \tag{1}
\]
This equality of actions and combined time derivatives holds on Schwartz paths. Real metaplectic covariance transforms each coefficient polynomial exactly, including the time derivative symbol in \(Q^w\). The coefficients of \(\widetilde E_\delta\) are uniformly bounded. Holomorphy is needed for the original \(A\) and the earlier propagator construction. The manufactured paths use the real time \(t\) and are Schwartz at each positive \(\delta\) in both coordinate systems.

In the real chirped chart write \(\eta=D_x=-i\partial_x\) and \(U\) for the two transverse pairs. The frozen channel calculation enumerates the positive longitudinal increments \(a-b\) of \(x^a\eta^b P(U)\). The connection is quadratic and adds only an \(x^2\) scalar and at most degree-one transverse terms to the two positive-increment coefficients. Thus the exact raising terms of \(H_0\) are
\[
        g(x^3\eta)^w+x^2 L^w+(x^2\eta)^w A_1^w+x R^w .           \tag{2}
\]
Here \(g>0\) is the outgoing quartic slope derivative including the physical time discount, \(L=B+\ell^TU+d_0\) has negative definite quadratic part, \(A_1\) is transverse linear, and \(R\) has degree at most three. Polynomial quantization in the transverse variables is denoted by the superscript \(w\). Fourier translation by half a spatial period reverses both physical odd-mode pairs jointly and fixes the even pair. Thus the cubic is zero on the entirely odd subspace, giving zero pure \(x^3\). The quartic is invariant under reversing just the even pair. The pole chart and chirp preserve that linear splitting, and the quadratic part \(B\) is block diagonal between the remaining odd transverse pair and the even pair. The linear part of \(L\) lies in the even pair. The quartic \(x^4,x^3U\) terms vanish by the characteristic and radial pole equations. All other longitudinal increments are nonpositive.

The coefficient of \(x^4\) in \(Q\) is \(d>0\). This is the outgoing value of the fixed-physical derivative of the principal quartic, divided by \(x^4\) in the chart. The other possible increment greater than two in \(Q\) is \(x^3 Q_1(U)\), with \(Q_1\) transverse affine. The degree-four part of this coefficient is linear in \(U\); a pure cubic term, if present, would be the constant part. Every other monomial of \(Q\) has increment at most two. In particular \(Q_1\) need not vanish even though \(x^3 U\) is absent in \(H_0\). This follows from differentiating the physical symbol at fixed physical quadratures before conjugating. All coefficients used below are smooth on the compact strict interval.

Diagonalize each of the two definite \(2\times2\) quadratic blocks of \(B\) by a transverse canonical shear and positive reciprocal dilation. For a block \(a q^2+2b q\xi+c\xi^2\), \(c<0\), complete its square in \(\xi\); the remaining coefficient \(a-b^2/c<0\) gives the positive real fourth root for the dilation. Translate the even pair to remove the linear term, using the real phase-space displacement. This gives a smooth normalized orthonormal product Hermite basis
\[
 L^w\phi_{\boldsymbol n}=\lambda_{\boldsymbol n}\phi_{\boldsymbol n},\qquad
 \lambda_{\boldsymbol n}=d_*-\beta_1(2n_1+1)-\beta_2(2n_2+1).
\]
The fixed-index functions and their fixed time derivatives are uniformly Schwartz on the strict compact interval. Each transverse polynomial of degree at most three has finite index bandwidth in this basis. The construction permits coincident oscillator frequencies or repeated eigenvalues since the two blocks have fixed parity labels.

## Moving real references and their regulator

Choose an end \(\sigma=\pm1\), let \(r=|x|\), and choose a smooth real cutoff \(\chi_\sigma(x)\), zero on the other end and near zero, one at sufficiently large \(r\) on its end. For one fixed transverse index suppress its subscript, and set
\[
 \rho=-\tfrac32-i\lambda/g,\qquad
 T_\rho= R^w-i(\rho+1)A_1^w,\qquad
 \psi=-\sigma(L^w-\lambda+ig)^{-1}T_\rho\phi .
\]
The inverse acts on a finite ladder span, with denominators of modulus at least \(g\). Put \(v=\chi_\sigma r^\rho(\phi+r^{-1}\psi)\). The Weyl identities
\[
 (x^3\eta)^w=x^3D_x-\tfrac32 ix^2,\qquad
 (x^2\eta)^w=x^2D_x-ix
\]
give the order-two cancellation \((-ig(\rho+3/2)+L^w)\phi=0\). The order-one cancellation is
\((L^w-\lambda+ig)\psi+\sigma T_\rho\phi=0\).
Every other longitudinal increment is nonpositive, and differentiating any time power \(r^\rho\) gives at most a factor \(1+\log r\). Consequently the combined residual \(F=(H_0-i\partial_t)v\) is in \(C(I;L^2)\) and has transverse norm bounded by \(C r^{-3/2}(1+\log r)\) on the tail, with bounded cutoff terms. Both \(v\) and its time derivative are Hilbert-continuous in this chart. The squared norm \(N(t)=\|v(t)\|^2\) is continuously differentiable, by the real part of \(\rho=-3/2-i\lambda/g\) and the same integrable estimates.

Define \(\gamma=d/g>0\), \(G_\delta=\exp(-\delta\gamma x^2/2)\), and
\[
 \theta=-i(L^w-\lambda-ig)^{-1}(\gamma A_1^w-Q_1^w)\phi,\qquad
 v_\delta=G_\delta\chi_\sigma r^\rho
                          (\phi+r^{-1}\psi+\delta x\theta).       \tag{3}
\]
Again \(\theta\) is a smooth fixed finite-ladder combination. The sign in its resolvent differs from that of \(\psi\) because its multiplied power is \(\rho+1\), with the factor \(\sigma\) already in \(x=\sigma r\). For every \(\delta>0\) the real-frame Gaussian makes \(v_\delta\) and its time derivative Schwartz, uniformly in time at each fixed shift. The original physical path is \(u_\delta=Mv_\delta\). It and its time derivative remain Schwartz because \(M'(t)\) acts through its quadratic connection.

To see the necessity and sufficiency of the new correction, conjugate the differential expression by \(G_\delta\). Each \(D_x\) becomes \(D_x+i\delta\gamma x\) and the time derivative gives \(i\delta\gamma' x^2/2\). The increment-four term from \(g x^3 D_x\) is \(i\delta g\gamma x^4\), canceling \(-i\delta d x^4\) identically on the entire corrected amplitude. The remaining increment-three term of first order in \(\delta\) is
\[
                  i\delta x^3(\gamma A_1^w-Q_1^w)
\]
applied to the leading amplitude. Its cancellation is the leading order-two action of (2) on \(\delta x r^\rho\theta\), which gives
\(\delta x^3 r^\rho (L^w-\lambda-ig)\theta\).
The two cancel exactly by (3). It is this increment-three term which would otherwise have a nonvanishing bound in the vanishing-shift \(L^2\) estimate.

Here are the full remainder powers. A normal-ordered term of \(H_0\) of increment \(j\le0\), after replacing \(k\ge1\) longitudinal derivatives by damping factors, produces powers bounded by \(\delta^k r^{j+2k}\) times a fixed Schwartz transverse coefficient. Commutations of \(D_x\) past the new \(x\) factors reduce powers further. For the frozen raising derivative \(x^2D_x A_1^w\) the first new term has just been canceled, and \(x^3D_x\) has only its exactly canceled damping term. For a nonremoved monomial of \(-i\delta Q^w\) the analogous weights are \(\delta^{k+1}r^{j+2k}\) with \(j\le2\), including \(k=0\). For \(\delta^2\widetilde E_\delta\) they are \(\delta^{k+2}r^{j+2k}\), \(j\le4\). Terms left from the increment-three contribution acting on \(r^{-1}\psi\) or on \(\delta x\theta\) are respectively \(\delta r^2\) or \(\delta^2 r^4\). The real generator on \(\delta x\theta\), after its increment-two cancellation, has maximal order \(\delta r^2\) from increment one. The time derivative of this latter amplitude is at most \(\delta r(1+\log r)\), and the derivative of the Gaussian gives \(\delta r^2\) on the original amplitude and \(\delta^2 r^3\) on the added amplitude. All cutoff derivatives act on a bounded interval. More explicitly every additional tail contribution is bounded by
\[
 C\,r^{-3/2}(1+\log r)\,e^{-c\delta r^2}
                               \delta^k r^l,\qquad k\ge1,\ l\le2k ,
                                                                    \tag{4}
\]
for finitely many integers \(k,l\), with \(c>0\). For the effects of the extra \(\delta x\theta\), any product adds one to \(k\) and at most one to \(l\), so preserves this bound. Fixed transverse seminorms suffice for each term. On \(r\ge1\), integration of \(r^{-3}\) times these weighted Gaussians gives \(O(\delta^{1/2}(1+|\log\delta|)^2)\) in \(L^2\), as is seen by splitting at \(r=\delta^{-1/2}\) or substituting \(\sqrt\delta r\). For \(l=2k\ge2\) without a logarithm the bound is \(O(\delta^{1/2})\). The uncorrected weight \(\delta r^3\) would only give \(O(1)\). This verifies all powers including the time derivatives and the shift remainder in (1).

It follows that \(v_\delta\to v\) in \(C(I;L^2)\) and
\[
                    (H_\delta-i\partial_t)v_\delta\longrightarrow F
                         \quad\text{in }C(I;L^2).                 \tag{5}
\]
For the original undamped residual multiplied by the Gaussian, use dominated convergence under the common \(r^{-3/2}(1+\log r)\) bound. All other terms are covered by (4). In the physical frame the combined residuals are \(F_\delta^{\rm phys}=M(H_\delta-i\partial_t)v_\delta\to M F\) in the same norm. This uses only strong continuity of the real metaplectic family on Hilbert space. The unregulated physical function \(Mv\) may have a time derivative only in distributions, since the connection could act on its noncompact tail. Its combined residual and its norm derivative are provided by (5) and \(N(t)=\|Mv(t)\|^2\), respectively.

## Forced propagation and exact initial flux

Use the established variational lower-shift contractions and their pointwise weak real boundary \(V(t,s)\). The regularized paths are Schwartz at fixed positive shift, so the variational Duhamel identity in fixed physical coordinates gives
\[
 u_\delta(t)=U_\delta(t,s)u_\delta(s)
                       +i\int_s^t U_\delta(t,a)F_\delta^{\rm phys}(a)\,da .
\]
Equivalently apply this identity first on finite total occupations and use the uniform strong graph approximation of each fixed shifted Schwartz path. On taking \(\delta\downarrow0\), (5), the contraction bounds and weak convergence of the shifted propagators at each fixed pair yield
\[
 u(t)=V(t,s)u(s)+i\int_s^t V(t,a)F^{\rm phys}(a)\,da,\qquad u=Mv .
                                                                    \tag{6}
\]
The integral is a Hilbert integral by separability, weak continuity and the norm bound. The weak boundary assertion follows from scalar harmonic measure on a local lower half-disk of common shifts: bounded finite-section analytic pairings converge at each real point to the continuous weak real pairing, and inside to the variational pairing. The harmonic measure of the nonlocal boundary tends to zero at the real interior point. Thus the weak limit for each fixed pair holds including the specified source.

For small positive \(h\), weak joint continuity at \(V(s,s)=1\) and contractivity give uniform convergence \(V(s+h,a)F^{\rm phys}(a)\to F^{\rm phys}(s)\) in norm for \(a\in[s,s+h]\). This follows by expanding squared norm with the fixed vector \(F^{\rm phys}(s)\), then using continuity of the residual. Hence
\[
 V(s+h,s)u(s)=u(s+h)-ihF^{\rm phys}(s)+o(h).
\]

Use the antilinear-first inner product. In the moving real chart, integrate \(\langle v,F\rangle\) truncating \(x\) at large modulus and using the full transverse Schwartz integral. The pure leading derivative \(g(x^3\eta)^w\) gives skew boundary \(-ig\) at either end. Indeed \(x^3 r^{-3}\) has sign \(\sigma\), which cancels the sign of that end's orientation. All other derivative-containing terms have strictly smaller longitudinal increment, so the corresponding boundary contributions vanish by differentiating the exact powers and using their transverse Schwartz bounds. Multiplication terms are symmetric. The time part of the combined residual contributes \(-N'(s)\) to twice its imaginary pairing, by dominated differentiation of the squared norm in this chart. Therefore
\[
 2\operatorname{Im}\langle u,F^{\rm phys}\rangle
       =2\operatorname{Im}\langle v,F\rangle=-g-N'(s),
\]
and expansion in (6) shows the exact positive rate
\[
 \boxed{\displaystyle
 \lim_{h\downarrow0}\frac{\|u(s)\|^2-\|V(s+h,s)u(s)\|^2}{h}=g(s). }
\]
No separate Hilbert interpretation of the unregulated physical time derivative is used.

For a finite linear combination of references from this branch, the same identities give rate \(g\sum_{\boldsymbol n,\sigma}|a_{\boldsymbol n,\sigma}|^2\), since the end cutoffs are disjoint and the transverse leading channel vectors are orthonormal. The finite Gram matrix therefore gives a positive defect on the image of that finite-dimensional reference map at every sufficiently short positive separation. Its injectivity follows from the exact positive rate for any nonzero coefficient vector. By density, strict loss at such a separation holds for some finite total-occupation input as well. For any later target in the drift interval, use the known almost-every-intermediate ordered composition and select a sufficiently short good intermediate target. Contractivity then transfers the finite-dimensional lower bound to the original target. Hence the forward positive norm-defect operator has infinite rank at every pair with source in the strict neighborhood and later target in the drift interval.

Time reversal sends the generator to \(-A(-t)\), preserving its positive drift and making the original incoming ray the reverse outgoing ray. The two definite transverse blocks change sign and the same smooth oscillator and ladder construction applies. The exact rate in the original labels is \(|g_i|\). In particular the positive coisometry defect \(1-V(t,s)V(t,s)^*\) has infinite rank for each strict postcritical target in the neighborhood and every earlier source in the drift interval. These rate and rank statements use manufactured fixed-index references. Identifying every outgoing trace and proving saturation require additional estimates.

## Replay

The companion script verifies 261 exact power and leading cancellation assertions, including the signs of the two scalar imaginary resolvent shifts. It reconstructs both actual pole branches and the fixed-physical analytic derivative at three strict readings. At \(X-X_c=10^{-7}\) the Gaussian parameters \(d/g\) are approximately \(15.1150\) and \(13.9657\) for the forward and reverse outgoing references. At every sampled reading and on both branches the mismatch \(\gamma A_1-Q_1\) is nonzero. The largest coefficient magnitudes lie between \(0.0036389\) and \(0.0036583\) in these charts. These numerical diagnostics check the actual shift correction, complementing the proof of uniform residual convergence and exact flux.

Supply the pinned projective flow and upstream coefficient scripts with --flow, --two, --three, --endpoint and --critical-seeds when replaying outside the sibling experiment layout.
