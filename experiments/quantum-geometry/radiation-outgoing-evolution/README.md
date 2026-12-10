# Outgoing evolution and the full composition law for the actual radiation cutoff limit

Consider the inversion-even marked ADM radiation quartic restricted to a single standing scalar mode, with its linear curvature oscillator, pure degree-four Wick interaction and fixed nonzero real coupling. Use the fixed oscillator Hilbert space, and the analytic time change and scalar addition of the complex-shift construction. On a sufficiently short closed time interval crossing the first repeated characteristic direction, the real occupation-Galerkin propagators have a unique joint weak limit \(V(t,s)\). The previous construction also gives the forward contractive variational propagators \(U_\delta(t,s)\) for the horizontally shifted Hamiltonian \(A(t-i\delta)\), with weak boundary value \(V(t,s)\) at every ordered pair of times. [Actual quartic classification](https://github.com/the-omega-institute/trureturing-experiments/blob/7d368e095daf704ab6fdaf58b83363f429dc1967/experiments/quantum-geometry/radiation-single-standing-quartic/README.md) · [Complex-shift uniqueness](https://github.com/the-omega-institute/trureturing-experiments/issues/2476) · [Dissipation measure](https://github.com/the-omega-institute/trureturing-experiments/issues/2478)

We prove that \(U_\delta(t,s)\to V(t,s)\) strongly at every ordered pair, that the real family satisfies the full ordered composition law, and that each forward trajectory is strongly continuous in time. On compact intervals strictly after the first threshold, we construct the limit directly as a contraction evolution with an outgoing characteristic condition. Its generator has a common operator domain after a time-dependent affine slope transformation and a logarithmic phase transformation. The identification with the original complex-shift limit uses an analytic outgoing tail and an inhomogeneous variational estimate in the original oscillator coordinates. Thus no continuation of the metaplectic operators to complex time is required.

## Assumptions and normalization

Write \(D=-i\partial_q\). On \(L^2(\mathbb R,dq)\), the real operator \(A(t)\) is the Weyl differential expression with real polynomial symbol of degrees four, two, and zero,
\[
 P_{4,t}(q,\xi)+P_{2,t}(q,\xi)+g(t).
\]
The coefficients are real analytic in a neighborhood of the real interval \(J\). The parity sectors reduce every expression and every real hard occupation section. Let \({\cal N}\) be the fixed oscillator number operator and \(W=1+{\cal N}\). The previous positive energy-drift result, after the real analytic time change and scalar addition, gives
\[
 A'(t)\ge c W^2,\qquad
 \partial_tP_{4,t}(q,\xi)\ge c_4(q^2+\xi^2)^2
\]
with positive constants on \(J\). Here the first inequality is a form inequality on finite Hermite vectors and the second is the principal-symbol inequality from the same drift calculation. The form domain for the complex shift is \({\cal V}=D(W)\), and the analytic forms act from \({\cal V}\) into \({\cal V}^*\). Uniformly for small \(\delta>0\) their imaginary part obeys
\[
 \operatorname{Im} A(t-i\delta)\le -c'\delta W^2 .
\]
The scalar change of time and the scalar phase can be undone after establishing the composition law. [Positive drift](https://github.com/the-omega-institute/trureturing-experiments/issues/2471)

In the original conformal time the principal quartic is the negative definite standing-mode quartic up to its first threshold \(X_1\simeq 0.109821497\), where it has a single double projective zero. Immediately thereafter it has two real simple projective zero directions and a nonreal conjugate pair, up to the next threshold. By a constant canonical rotation we can assume all real directions under discussion have finite slopes and the coefficient of \(\xi^4\) never vanishes on \(J\), shrinking \(J\) about the first threshold \(t_c\) if needed. This rotation is unitarily implemented, preserves parity and \(W\), and leaves the hard occupation projections invariant. The principal derivative bound is invariant under this rotation. [First repeated direction](https://github.com/the-omega-institute/trureturing-experiments/blob/1f4124a64621ed9daf6dc1c24177843545fdbf56/experiments/quantum-geometry/radiation-standing-critical/README.md)

We first work on any closed subinterval \(I\) of \(J\cap(t_c,\infty)\), strictly separated from the critical time. All constants below may depend on \(I\). The two real roots of \(p(t,y)=P_{4,t}(1,y)\) are uniformly separated, as are the complementary nonreal roots. Denote the real roots by \(y_o(t),y_i(t)\) so that \(p_y(t,y_o)>0>p_y(t,y_i)\). This angular orientation gives positive flux through configuration infinity on the outgoing ray, as verified below.

## Fixing the two real directions

Let \(y_{\rm hi},y_{\rm lo}\) be the ordered real slopes and put
\[
 a(t)^2=\frac{y_{\rm hi}(t)-y_{\rm lo}(t)}{2}>0,\qquad
 b(t)=\frac{y_{\rm hi}(t)+y_{\rm lo}(t)}{2}.
\]
These functions are real analytic on a neighborhood of \(I\). Define the parity-preserving unitary
\[
 (T_t v)(q)=a(t)^{1/2}\exp(ib(t)q^2/2)\,v(a(t)q).
\]
In the transformed position variable, still denoted \(q\), direct differentiation on Schwartz vectors gives
\[
 T_t^*qT_t=q/a,\quad T_t^*DT_t=aD+(b/a)q,\quad
 -iT_t^*T_t'=\frac{b'}{2a^2}q^2+
                 \frac{a'}{a}\frac{qD+Dq}{2}.
\]
Thus the transformed real differential expression
\[
 H_t=T_t^*A(t)T_t-iT_t^*T_t'
\]
is a real Weyl polynomial of the same degrees. Its homogeneous quartic is \(P_{4,t}(q/a,a\xi+bq/a)\), so its slope polynomial is \(\widetilde p(t,y)=a^{-4}p(t,b+a^2y)\). The real roots are fixed at \(\pm1\). Denote the fixed outward root by \(y_*\), so \(b+a^2 y_*=y_o\). The coefficient of \(D^4\) is still nonzero and the nonreal roots remain uniformly separated. Its degree-two symbol satisfies
\[
 \widetilde p_{2}(t,y_*)=a^{-2}
      [P_{2,t}(1,y_o)+y_o'/2],\qquad
 \widetilde p_y(t,y_*)=a^{-2}p_y(t,y_o).
\]
The quadratic connection has been included in the first of these identities. It is essential for the time-dependent boundary phase.

## Uniform graph estimates for the minimal domain

Use the closed minimal and maximal realizations of \(H_t\). The minimal domain is the graph closure of \(C_c^\infty(\mathbb R)\), equivalently that of the Schwartz space or finite Hermite span. These spaces are mutually approximable in Schwartz topology where appropriate by smooth spatial cutoffs and finite Hermite sums. The expression acts continuously from Schwartz space to \(L^2\). The maximal domain consists of \(v\in L^2\) with \(H_tv\in L^2\) distributionally. Its local \(H^4\) regularity and local \(H^4\) graph estimate follow from the regular fourth-order ordinary differential expression with nonzero constant highest-derivative coefficient. The estimates on each fixed compact spatial interval, with a slightly larger interval on the right, are uniform for \(t\in I\).

Here is the weighted tail estimate needed to control the moving domains. On the positive end write \(s=q^2/2\) and use the four scaled jets
\[
 Z_j=q^{3/2-j}D^jv,\qquad 0\le j\le3 .
\]
For \(H_tv=f\), the first-order equation in \(s\) has constant leading matrix \(i\) times the companion matrix of \(\widetilde p(t,\cdot)\), plus coefficients admitting smooth inverse-power expansions starting at \(O(s^{-1})\). Its forcing is in the last row, with modulus at most \(Cq^{-5/2}|f(q)|\). In particular its force \(F\) satisfies
\[
 \|s F\|_{L^2(ds)}\le C\|f\|_{L^2(dq)} .
\]
This follows by substituting \(ds=q\,dq\). The scaled derivatives are chosen so that
\[
 \int_{q>R}|q^{2-j}D^jv|^2\,dq=\int_{s>R^2/2}|Z_j(s)|^2\,ds .
\tag{1}
\]

The uniform simple-root fundamental-column construction for this same differential expression gives
\[
 Z(s)=L_t(s)z(s),\qquad
 z_j'=(i\widetilde y_j(t)+\kappa_j(t)/s)z_j+\widetilde F_j(s).
\tag{2}
\]
Here \(L_t(s)\) and \(L_t(s)^{-1}\) are uniformly bounded on large \(s\) and the compact time interval. Both real-root exponents \(\kappa_j\) are purely imaginary. The fast roots have opposite nonzero real parts in \(i\widetilde y_j\), uniformly separated from zero. The transformed force satisfies the same weighted \(L^2\) bound. For clarity, the column construction in (2) uses distinct companion eigenvectors and simultaneous expansions \(e^{iy_js}s^{\kappa_j}(v_j+\sum_{n\ge1}v_{jn}s^{-n})\). At each order the off-diagonal coefficients use the nonzero differences of the roots, and the diagonal inverse-power coefficients use their nonzero power derivatives. After finitely many terms the exact error equation has an arbitrarily high inverse-power residual. Integrating each decaying component forward and each growing component backward, and the zero-real-part differences backward with the integrable error, is a contraction at sufficiently large fixed \(s\). Exponential factors absorb the fixed polynomial powers in the fast kernels. The two real branches have equal real power zero, so their relative kernels have modulus one. This is the uniform construction in the earlier moving-domain result, applied to the transformed real Weyl coefficients. [Uniform homogeneous columns and forced tails](https://github.com/the-omega-institute/trureturing-experiments/issues/2444)

For a Schwartz vector the two real-root trace coefficients vanish. Removing the corresponding unit-modulus scalar phases from (2) therefore gives
\[
 |z_j(s)|\le\int_s^\infty |\widetilde F_j(r)|\,dr
 \quad (j\text{ real}).
\]
The dual Hardy inequality on a half-line yields
\[
 \left\|\int_s^\infty |\widetilde F_j(r)|\,dr
          \right\|_{L^2(s>S)}
 \le 2\|s\widetilde F_j\|_{L^2(s>S)}.
\tag{3}
\]
For example, integrate the square of the primitive against the derivative of \(s\), first truncating the integrand, and apply Cauchy-Schwarz before taking the truncation limit. The stable fast coordinate is its homogeneous solution from \(S\) plus a forward convolution against a uniformly exponentially bounded kernel. The unstable coordinate is the backward integral against such a kernel, since a Schwartz vector excludes the growing homogeneous term. Young's inequality bounds both forced terms in \(L^2(ds)\) by \(C\|\widetilde F\|_2\). The homogeneous stable term is bounded in \(L^2(ds)\) by its initial value, which is controlled by the local \(H^4\) graph estimate. Combining (1)–(3), and reflecting at the other spatial end, proves
\[
 \sum_{j=0}^3\|\mathbf 1_{|q|>R}|q|^{2-j}D^jv\|_2
       +\|Wv\|_2
 \le C(\|v\|_2+\|H_tv\|_2).
\tag{4}
\]
The oscillator estimate here also uses the local \(H^4\) estimate and the representation of \(W\) by \(q^2+D^2\) and the identity. Equation (4) extends to the minimal closure by graph approximation. All weighted derivative operators in this estimate are interpreted distributionally where needed.

The same proof gives (4) for any maximal-domain vector whose real-root trace coefficients vanish. In fact (2) and the integrable force tail show that each real coordinate after phase removal has a finite limit, and the unstable coefficient vanishes by square integrability of \(v\). If both real coefficients vanish on both ends, (3) applies. Conversely these zero-trace maximal vectors lie in the minimal domain. To see this, multiply such a vector by a smooth spatial cutoff equal to one on \(|q|\le R\) and zero on \(|q|\ge2R\). In its commutator with the quartic, \(d\ge1\) derivatives falling on the cutoff leave at most \(C|q|^{2-j}\) multiplying \(D^jv\) on the transition annulus, with \(j\le3\). Indeed a Weyl monomial of total degree at most four with \(d\) derivatives transferred to the cutoff has coefficient growth at most \(|q|^{4-j-2d}\). By (4) its norm tends to zero as the annulus moves outward. The cut-off vectors converge in the maximal graph norm and are compactly supported \(H^4\) vectors, hence can be approximated there by \(C_c^\infty\). The boundary-coefficient maps are continuous in the maximal graph norm by the same local jet bound and integrable-force representation. They vanish on the minimal domain. Thus the kernel of these maps is precisely the minimal domain.

We now identify a common minimal domain. The leading homogeneous quartic of \(H_t\) factors as
\[
 E_t(q,\xi)L(q,\xi),\qquad L(q,\xi)=\xi^2-q^2,
\]
where \(E_t\) is a uniformly definite real quadratic, of either fixed sign. The other two roots remain nonreal, and compactness ensures uniform definiteness. Weyl multiplication of the two quadratic operators gives
\[
 H_t=E_t^w L^w+R_t^w
\]
on Schwartz space, where \(R_t^w\) is a polynomial of total degree at most two with smooth coefficients, possibly complex. This identity follows from the finite polynomial Weyl product, since each nontrivial contraction lowers the total degree by two. Uniformly on \(I\), the graph norm of the definite elliptic quadratic \(E_t^w\) is equivalent to that of \(W\). In one oscillator this can also be seen by diagonalizing the real quadratic through a rotation and dilation, reducing its absolute sign to a positive multiple of \(q^2+D^2\). The symplectic coefficients and their inverses stay bounded on \(I\). Under their unitary implementation, the graph norm of \(W\) is equivalent to itself by the ladder-operator estimates for all quadratic monomials. Consequently, on Schwartz vectors,
\[
 \begin{split}
 \|H_tv\|&\le C(\|WL^wv\|+\|Wv\|),\\
 \|WL^wv\|&\le C(\|H_tv\|+\|Wv\|).
 \end{split}
\]
Combine with (4) to conclude
\[
 \|v\|+\|H_tv\|\asymp \|Wv\|+\|WL^wv\|
\tag{5}
\]
with uniform constants. Completing the shared core in either equivalent graph norm gives one common minimal domain \(D_{\min}\). It is continuously embedded in \(D(W)\) and satisfies all the weighted jet estimates (4). Moreover \(t\mapsto H_t\) is continuously differentiable as a map from \(D_{\min}\) with the fixed norm (5) to \(L^2\), by the displayed quadratic-factor identity and smooth coefficients. Reflection parity reduces these domains.

## Outgoing extension and logarithmic phase

Choose an even smooth initial cutoff \(\chi(q)\), zero near the origin and one for large \(|q|\). In a fixed parity sector, the outgoing reference with unit real-ray coefficient on the positive end is
\[
 \phi_t(q)=\chi(q)\,(\operatorname{sgn}q)^\varepsilon
        |q|^{-3/2+i\mu(t)}e^{iy_*q^2/2},\qquad
 \mu(t)=-\frac{\widetilde p_2(t,y_*)}{\widetilde p_y(t,y_*)},
\tag{6}
\]
where \(\varepsilon=0,1\) denotes even or odd parity. The leading two scalar powers in \(H_t\phi_t\) vanish. More explicitly, acting on \(q^\gamma e^{iyq^2/2}\), the leading symbol gives \(q^4\widetilde p(t,y)\), and the next term of degree two is
\(\widetilde p_2(t,y)-i\widetilde p_y(t,y)(\gamma+3/2)\).
At \(\gamma=-3/2+i\mu\) the latter is \(\widetilde p_2+\mu\widetilde p_y=0\). The remaining expression on the tail is bounded by \(C|q|^{-3/2}\). The compact cutoff terms are smooth. Both \(\phi_t\) and \(H_t\phi_t\) are smooth into \(L^2\) because the real slopes have been fixed, and time derivatives of the log exponent introduce only powers of \(\log|q|\). The reference for the other real root is defined identically.

By the maximal-domain expansion and the zero-trace characterization above, the two references span the maximal/minimal quotient in one parity. In this normalization the Green identity is
\[
 2\operatorname{Im}\langle v,H_{t,\max}v\rangle
  =-2\sum_{j=o,i}\widetilde p_y(t,y_j^*)\,|c_j(v)|^2,
\tag{7}
\]
where \(y_j^*\) are the fixed real slopes and \(c_j\) their positive-end coefficients. The factor two accounts for the second end of the parity vector. To check the sign and normalization, the boundary term of \(\int(\bar v H_tv-\overline{H_tv}v)\) for a quartic Weyl monomial \(d_m q^{4-m}D^m\), at the positive end, has leading value
\[
 -i\,d_m\sum_{l=0}^{m-1}y^{m-1}|c|^2
     =-i m d_m y^{m-1}|c|^2.
\]
Each derivative contributes the slope times \(q\), and the factor \(q^3\) cancels the squared tail decay. For two distinct slopes the corresponding coefficient is the divided difference of \(\widetilde p\), hence zero. Derivatives of coefficients and quadratic terms are lower by at least two powers and vanish in the limiting Green pairing. Reflection gives the same outward sign on the negative end after subtracting its boundary term. Minimal-domain vectors have zero pairing with every maximal vector. These facts establish (7) on the full maximal domain. The inner product is antilinear in its first variable.

The outgoing extension \(H_{t,o}\) has domain \(D_{\min}\oplus\operatorname{span}\{\phi_t\}\) in this parity. It is closed and densely defined and has nonpositive imaginary expectation by (7). Its adjoint is the incoming extension, by the nondegenerate Green form and the two-dimensional quotient. Both \(H_{t,o}-i\eta\), \(\eta>0\), and the corresponding adjoint lower-half-plane expression are injective with the dissipative norm bound. The first has closed range by this bound and closedness. The adjoint kernel is zero by (7) with its reversed sign, so the range is dense and hence all of \(L^2\). This proves maximal dissipativity in the imaginary-part convention. Equivalently \(-iH_{t,o}\) generates a contraction semigroup.

Fix a reference time \(t_0\in I\). Let \(\ell(q)\) be smooth even and equal to \(\log|q|\) wherever the reference cutoff is nonzero, and choose its smooth bounded extension near the origin. Define the unitary multiplication
\[
 U_t v=e^{i(\mu(t)-\mu(t_0))\ell(q)}v.
\]
Then \(U_t\phi_{t_0}=\phi_t\). It also maps \(D_{\min}\) bijectively onto itself. Indeed \(U_t^*DU_t=D+(\mu(t)-\mu(t_0))\ell'\). The difference \(U_t^*H_tU_t-H_t\) is a differential operator estimated on the core by the right side of (4) and the local \(H^4\) bound. For example every occurrence of one differentiated phase contributes \(1/q\) on the tail and decreases the derivative order by at least one. In a quartic monomial this leaves a coefficient bounded by \(C|q|^{2-j}\) multiplying \(D^j\) with \(j\le3\). Further differentiated phases decrease the powers still more. The same estimates hold for derivatives in time of these coefficients. The multiplier and its inverse preserve Schwartz space, so these graph bounds and closure extend the inverse maps to the common minimal domain.

After both real transformations the evolution has the expression
\[
 B_t=U_t^*H_{t,o}U_t+\mu'(t)\ell(q)
\tag{8}
\]
on the fixed domain
\[
 {\cal D}=D_{\min}\oplus\operatorname{span}\{\phi_{t_0}\}.
\]
The logarithmic connection is \(-iU_t^*U_t'=\mu'(t)\ell\). Equip \({\cal D}\) with the norm consisting of the fixed minimal graph norm and the modulus of the reference coefficient. This is equivalent to the graph norm of \(U_t^*H_{t,o}U_t\), uniformly on \(I\). One implication follows from the bounded maps on the minimal part and the reference. The other follows by reading the trace coefficient with the continuous Green reference from (6), subtracting it, and applying (5) on the minimal part. The compact-parameter graph and trace estimates used in this argument were established above.

Multiplication by \(\ell\) has arbitrarily small relative graph bound on \({\cal D}\), uniformly on \(I\). On a large tail the minimal piece has its \(q^2\)-weighted bound (4), so \(\ell/q^2\) can be made arbitrarily small. The \(L^2\) norm of the tail of \(\ell\phi_{t_0}\) also tends to zero. The trace coefficient is graph bounded. On the compact complement \(\ell\) is bounded. Thus for every \(\epsilon>0\) the logarithmic term obeys
\[
 \|\mu'\ell v\|\le\epsilon\|U_t^*H_{t,o}U_tv\|+C_\epsilon\|v\|.
\]
Its expectation is real. Hence \(B_t\) in (8) has the same nonpositive imaginary expectation as its first term. At \(z=i\eta\) with \(\eta\) large, the relative bound and the resolvent estimate of that first term give a Neumann inverse for \(B_t-z\). Indeed for \(C_t=U_t^*H_{t,o}U_t\),
\(\|(C_t-i\eta)^{-1}\|\le1/\eta\) and
\(\|C_t(C_t-i\eta)^{-1}\|\le2\).
The graph perturbation is closed for relative bound less than one. Thus \(B_t\) is maximal dissipative as well. Its graph norm is uniformly equivalent to \({\cal D}\).

The map \(t\mapsto B_t\) is \(C^1\) from the fixed \({\cal D}\) into \(L^2\). On \(D_{\min}\) this follows from (5), the differentiated phase commutator estimates, and the bounded logarithmic graph term. On the reference, \(H_t\phi_t\) is smooth in \(L^2\) with tail size \(O(|q|^{-3/2})\) and its derivatives gain only powers of \(\log|q|\). Applying the inverse logarithmic phase and differentiating remains \(L^2\). This checks the full time dependence of (8) on its domain.

## Contraction evolution on the common domain

We include a construction using frozen contraction semigroups. Put \(G_t=-iB_t\), which generates a strongly continuous contraction semigroup on the parity Hilbert space. For each \(t\), use the graph norm \(\|(1-G_t)v\|=\|(B_t-i)v\|\), equivalent uniformly to \({\cal D}\). Each frozen semigroup preserves \({\cal D}\) and is contractive in that graph norm, since it commutes with its generator there. For \(r,t\in I\),
\[
 \|(1-G_t)v\|
 \le (1+C|t-r|)\|(1-G_r)v\| .
\]
This follows from the \(C^1({\cal D},L^2)\) bound and the graph norm comparison. For a partition of \(I\) take the chronological product of the frozen semigroups on its cells. Its norm on the Hilbert space is at most one, and its graph bound is at most a fixed multiple of \(\exp(C|I|)\), by multiplying the bounds at adjacent cell times. Duhamel comparison of two such products on a common \({\cal D}\) input gives an error bounded by the sum of their mesh widths times \(C\|v\|_{\cal D}\), uniformly for every ordered source and target in \(I\). This uses the generator difference bounded by the mesh widths from \({\cal D}\) to the Hilbert space and the uniform graph bound on the evolved input. Duhamel's identity first follows on each common subcell by differentiating the two frozen semigroups on \({\cal D}\) and then integrating. Density and contraction extend convergence to all Hilbert inputs. The resulting forward contraction family \(S(t,s)\) obeys the ordered composition law by strong convergence of these products. It is strongly continuous for fixed input in both times.

For \(v_s\in{\cal D}\), the graph bounds pass to \(v(t)=S(t,s)v_s\) by weak compactness in the fixed Hilbert graph domain \({\cal D}\) and the strong Hilbert convergence. The limit has the same uniform \({\cal D}\) bound and belongs to \({\cal D}\) at each time. It is weakly continuous in this graph space, because every weak graph cluster at a fixed converging time sequence has the same strongly continuous Hilbert value. In particular it is strongly measurable in \({\cal D}\), which is separable. The piecewise frozen evolution equation passes to a distributional identity by weak convergence in \(L^2(I;{\cal D})\), the strong \(L^2(I;{\cal D}\to L^2)\) control of the changing generator difference, and the uniform Hilbert convergence. We obtain
\[
 v\in L^\infty({\cal D})\cap W^{1,\infty}(L^2),
 \qquad i v'(t)=B_t v(t)\quad\text{a.e.}
\tag{9}
\]
This suffices for the approximation argument below. Continuous differentiability in the fixed domain norm is unnecessary.

## Identification with the original complex shift

Let \(u(t)=T_tU_tS(t,s)U_s^*T_s^*\psi\) on \(I\). For source inputs in the dense domain \(T_sU_s{\cal D}\), first approximate the fixed-domain path (9) in time. Extend it by its constant endpoint values and convolve in time with a smooth approximate identity. This gives smooth \({\cal D}\)-valued paths \(v_\epsilon\), converging in \(L^1({\cal D})\), uniformly in \(L^2\) and with their time derivatives in \(L^1(L^2)\). For the derivative convergence use the \(W^{1,\infty}(L^2)\) extension and ordinary Bochner convolution. The residual \(B_t v_\epsilon-i v_\epsilon'\) tends to zero in \(L^1(L^2)\).

Split each smooth path into its fixed reference coefficient and its minimal part. The latter and its derivative have compact ranges in the common graph domain over the fixed time interval. Orthogonal projections in the graph inner product of (5) onto increasing finite Hermite spans converge uniformly on these compact ranges. They give smooth finite Hermite paths for the minimal part, while preserving its residual approximation and uniform Hilbert approximation. These projections are used for graph approximation only. They need not coincide with the real occupation sections. Applying the real \(T_tU_t\) to each finite path gives a smooth Schwartz path on this compact interval. For any fixed approximation the residual of the transformed minimal part and reference is exactly
\[
 (A(t)-i\partial_t)T_tU_t v_\epsilon
       =T_tU_t(B_t v_\epsilon-i v_\epsilon')
\tag{10}
\]
as a distribution in the original coordinates, with the corresponding spatial approximation included in \(v_\epsilon\). This identity follows on Schwartz paths from the two connections. On the reference it follows by pointwise differentiation of the explicit tail, where cancellation is now described.

From (6) and the affine slope transformation, the physical outgoing reference is a smooth scalar times the tail
\[
 \varphi_o(t,q)=\chi_1(q)(\operatorname{sgn}q)^\varepsilon
       |q|^{-3/2+i\mu(t)}e^{iy_o(t)q^2/2}
\tag{11}
\]
plus a smooth compactly supported term. Here \(\chi_1\) is a fixed even cutoff, one for large \(|q|\). The scalar from \(T_t\) is \(a^{-1+i\mu(t)}\), and changing \(\chi(aq)\) to \(\chi_1(q)\) changes only a compact smooth path. The exponent in (11) is precisely
\[
 \mu(t)=-\frac{P_{2,t}(1,y_o(t))+y_o'(t)/2}{p_y(t,y_o(t))}.
\tag{12}
\]
Thus the residual in (10) is Hilbert-valued even though separate time and Hamiltonian derivatives of the physical outgoing tail need not be. In particular (10) follows for all the smooth approximating paths. Such a path can be written \(w(t)+c(t)\varphi_o(t)\), with \(w\) smooth Schwartz and \(c\) smooth scalar. Its residual norm integrated in time can be made arbitrarily small, and it approximates \(u(t)\) uniformly in Hilbert norm.

On \(I\), the root \(y_o(t)\) and the exponent (12) extend holomorphically to a common complex neighborhood, by simple-root separation and analyticity of the Weyl coefficients. The principal drift bound fixes the sign of the root derivative:
\[
 y_o'(t)=-\frac{\partial_t p(t,y_o(t))}{p_y(t,y_o(t))}<0.
\tag{13}
\]
It is bounded away from zero on \(I\). Hence uniformly for sufficiently small \(\delta>0\),
\(\operatorname{Im}y_o(t-i\delta)\ge c_I\delta\), by analytic Taylor expansion. Its negative-time imaginary shift damps the outgoing quadratic tail.

In each of the smooth approximating paths replace only \(\varphi_o\) by
\[
 \varphi_{\delta,o}(t,q)
 =\chi_1(q)(\operatorname{sgn}q)^\varepsilon
 |q|^{-3/2+i\mu(t-i\delta)}e^{iy_o(t-i\delta)q^2/2}.
\tag{14}
\]
Keep \(w(t)\) and \(c(t)\) unchanged. For every \(\delta>0\) the resulting path \(u_\delta^{\rm app}=w+c\varphi_{\delta,o}\) is a smooth-in-time Schwartz path, uniformly on \(I\) for fixed \(\delta\). As \(\delta\downarrow0\) it converges to the real approximate path in \(L^2(dq)\) uniformly in \(t\), by dominated convergence and the compact time interval. More explicitly its tail modulus is at most
\[
 C|q|^{-3/2+C_I\delta}e^{-c_I\delta q^2/2}.
\]
The time-dependent residual has a stronger uniform bound than might be expected from the separate terms. Acting with \(A(t-i\delta)\) on (14) gives quartic leading coefficient \(p(t-i\delta,y_o(t-i\delta))=0\). Its next power, after including \(-i\partial_t\), has coefficient
\[
 P_{2,t-i\delta}(1,y_o(t-i\delta))
  +\mu(t-i\delta)p_y(t-i\delta,y_o(t-i\delta))
  +y_o'(t-i\delta)/2=0.
\]
This is an analytic identity by (12). In particular the last term has the plus sign from \(-i\partial_t e^{iy_o q^2/2}\). All remaining terms on the tail have modulus at most
\(C|q|^{-3/2+C_I\delta}(1+\log|q|)\), an \(L^2(dq)\) majorant independent of sufficiently small \(\delta\). Powers of lower degree in the Weyl expression only improve this estimate. On the fixed cutoff region the coefficients and derivatives converge smoothly. We conclude, by dominated convergence and the finite polynomial expression acting on the smooth Schwartz part, that
\[
 (A(t-i\delta)-i\partial_t)u_\delta^{\rm app}
 \longrightarrow (A(t)-i\partial_t)u_0^{\rm app}
       \quad\text{in } L^1(I;L^2(dq)).
\tag{15}
\]

Now compare \(u_\delta^{\rm app}\) with the actual variational solution \(U_\delta(t,s)\psi\) in the original fixed chart. Their difference belongs to the variational Hilbert scale and has the residual (15) as an inhomogeneous force. The exact norm identity there, together with \(\operatorname{Im}A(t-i\delta)\le0\), yields
\[
 \sup_{t\in[s,\sup I]}
 \|U_\delta(t,s)\psi-u_\delta^{\rm app}(t)\|
 \le \|\psi-u_\delta^{\rm app}(s)\|
       +\int_s^{\sup I}\|(A(r-i\delta)-i\partial_r)u_\delta^{\rm app}(r)\|\,dr .
\tag{16}
\]
One can derive this by first differentiating the squared norm in the variational scale and then applying the chain rule to its regularized square root, before sending the regularization to zero. The approximate paths have sufficient regularity by their Gaussian tails. The inhomogeneous identity uses only the established strictly shifted variational equation, not a choice of any real frozen self-adjoint wall.

Take \(\delta\downarrow0\) for each fixed approximate path, using (15), then remove the graph and time approximations. The real residual tends to zero by (10), and the path converges uniformly to the real transformed contraction trajectory. This proves
\[
 \lim_{\delta\downarrow0}U_\delta(t,s)\psi
    =T_tU_tS(t,s)U_s^*T_s^*\psi
\tag{17}
\]
strongly, uniformly in the target for each fixed source in \(I\) and dense-domain input. Contractions extend the claim to every Hilbert input. By the prior weak boundary identification, the right side is \(V(t,s)\psi\). The construction therefore gives the actual weak hard occupation limit on the strictly postcritical interval, and the latter has the outgoing evolution law under the two real transformations.

## Crossing the critical time

The strictly postcritical construction proves ordered composition on every compact interval to the right of \(t_c\). The earlier complex-shift argument also provides uniform norm continuity in the source on fixed inputs, both for \(U_\delta\) independently of small \(\delta\) and for \(V\). For a finite Hermite input the bound follows by integrating the source derivative of the finite shifted propagators and using their contraction bound. A fixed finite input has uniformly bounded image under the analytic finite-band Hamiltonians. Passing to the shifted variational limits, or taking weak lower semicontinuity for the real family, and using density yields the bound \(2\epsilon+C_{\psi_0}|s'-s|\) after approximating each fixed input by a finite vector with error \(\epsilon\). It holds uniformly in every common later target. [Uniform continuity in the source](https://github.com/the-omega-institute/trureturing-experiments/issues/2478)

For \(s=t_c<t\), choose strictly postcritical \(s_n\downarrow s\) with \(s_n<t\). Equation (17) at \(s_n,t\) together with this source continuity gives \(U_\delta(t,s)\psi\to V(t,s)\psi\) strongly, by the triangle inequality and then \(n\to\infty\). The known precritical real evolution is unitary up to and including \(t_c\). The weak lower-shift convergence there is consequently strong, by contractivity and the norm of the unitary limit. [Incoming unitary endpoint](https://github.com/the-omega-institute/trureturing-experiments/blob/bec31f96de6c874623b41b9cb95a4b4a0ce62b81/experiments/quantum-geometry/radiation-unitary-endpoint/README.md)

For \(s<t_c<t\), the exact ordered composition law of the strictly shifted variational evolution gives
\[
 U_\delta(t,s)=U_\delta(t,t_c)U_\delta(t_c,s).
\]
Both factors now have strong limits, so their product converges strongly to \(V(t,t_c)V(t_c,s)\), which equals the established weak limit \(V(t,s)\). The diagonal is the identity. This proves strong convergence at every forward pair in \(J\). For any ordered triple \(s\le r\le t\), apply the same argument to the strictly shifted identity at \(r\). We obtain the full composition law
\[
 V(t,s)=V(t,r)V(r,s).
\]
There is no exceptional intermediate time.

For each source and input, the forward target path is strongly continuous throughout \(J\). On the strictly postcritical intervals this follows from (17) and the real contraction construction. If the source is earlier, factor through any fixed strictly postcritical intermediate time before the target. The precritical path is unitary. At the critical time, use \(V(t,s)=V(t,t_c)V(t_c,s)\) for \(t\ge t_c\) and the strong convergence \(V(t,t_c)\psi\to\psi\) as \(t\downarrow t_c\). The latter follows from joint weak continuity and contractivity at the diagonal. The same diagonal argument gives right continuity at any source time. The real backward family is the adjoint of this forward family by the real finite-cutoff identities. In particular reversing an ordered triple gives the corresponding backward composition law.

For fixed source and input, the squared norm of the forward real trajectory is now continuous and nonincreasing. It agrees at every time with the limiting strictly shifted squared norm. The positive dissipation measure of the earlier result, originally identified almost everywhere, consequently has the exact cumulative formula at all ordered endpoints,
\[
 \mu_{s,\psi}([s,t])=\|\psi\|^2-\|V(t,s)\psi\|^2 .
\]
It has no atoms, by continuity of this cumulative function. At a time where the actual real weak limit has a positive deficit, the unitary real hard sections cannot converge strongly on that input, whereas the contractive lower-shift variational evolutions do converge strongly.

The conclusion is a contraction evolution for the real weak cutoff family. Its fixed-root common-domain construction includes the quadratic connection and the logarithmic connection. In the original physical oscillator coordinates the outgoing reference has moving quadratic phase, so its separate time derivative may lie outside \(L^2\). The construction uses the cancellation of its full Schrödinger residual. In particular the result is compatible with the established obstruction to strong full-domain evolution in instantaneous frozen self-adjoint domains. [Moving-domain obstruction](https://github.com/the-omega-institute/trureturing-experiments/issues/2444)

The proof uses the actual polynomial radiation Hamiltonian, positive analytic drift near its first threshold and its two-simple-real-root geometry on the strict postcritical side. It concerns the chosen single-standing-mode Hamiltonian and its real hard occupation sections. It proves neither norm-preserving unitary propagation there nor exact evolution for the full nonlinear marked ADM Hamiltonian. The boundary coefficient below determines the norm loss in the configuration chart. Identifying the same quadratic flux with unsmoothed occupation-shell amplitudes requires further estimates.


## Configuration boundary flux and absolute continuity of the dissipation measure

On a compact strictly postcritical interval \(I\), take first a source input in \(T_sU_s{\cal D}\) in one parity sector. Write \(v(t)=S(t,s)U_s^*T_s^*\psi\), and let \(c_*(t)\) denote its fixed reference coefficient in the decomposition of \({\cal D}\). This coefficient is continuous because the path is weakly continuous in the graph space and coefficient extraction is a bounded linear functional there. The same coefficient occurs in \(U_tv(t)\) on the fixed real outgoing ray, by (6) and the exact logarithmic conjugation. The real logarithmic connection in (8) does not contribute to its imaginary expectation. Using (9) and (7), with the unitary transformations preserving the norm, gives
\[
 \|\psi\|^2-\|V(t,s)\psi\|^2
       =2\int_s^t \widetilde p_y(r,y_*)|c_*(r)|^2\,dr .
\tag{18}
\]
In the original configuration variable the reference coefficient in (11) is
\(c_o(t)=a(t)^{-1+i\mu(t)}c_*(t)\). Its modulus squared is \(a^{-2}|c_*|^2\), and \(\widetilde p_y(t,y_*)=a^{-2}p_y(t,y_o)\). Thus (18) is equivalently
\[
 \|\psi\|^2-\|V(t,s)\psi\|^2
       =2\int_s^t p_y(r,y_o(r))|c_o(r)|^2\,dr .
\tag{19}
\]
Here the coefficient is that of the dynamic reference (11) in the precise decomposition into its minimal graph part plus this reference. Equation (19) refers to this configuration coefficient. No identification with an occupation recurrence coefficient is used.

The right side of (19), taken up to the end of \(I\), is bounded by \(\|\psi\|^2\). Since the trajectory and trace extraction are linear on the dense domain, the same estimate for differences extends the map \(\psi\mapsto c_o\) uniquely as a bounded linear map on the full Hilbert space into \(L^2(I;2p_y(r,y_o)dr)\), restricting the left endpoint to the source time. Contraction of the evolution permits passing to the limit in (19) at every target. For general input this defines the configuration trace in the weighted time-integrated sense. The identity then holds for every Hilbert input. The direct sum of the two parities gives
\[
 \|\psi\|^2-\|V(t,s)\psi\|^2
       =2\sum_{\varepsilon=0}^1
            \int_s^t p_y(r,y_o(r))\,|c_{o,\varepsilon}(r)|^2\,dr .
\]
The factor two per parity is the contribution of the two configuration ends. It is consistent with unit normalization on the positive half-line used in (6).

For initial data at or before the critical time, factor through any strictly postcritical time \(r_0\) by the full composition law. Applying the previous result with input \(V(r_0,s)\psi\) proves absolute continuity of the dissipation measure on every compact interval strictly postcritical and after the source, with the same local formula. The trace extensions from different later source cuts agree almost everywhere on their common forward time domain. To see this, approximate the input at the earlier cut in its dense graph domain on a compact strictly postcritical interval containing both cuts. Its evolution stays in the corresponding graph domain at the later cut by (9), so the two coefficient functions agree by composition and the graph decomposition. The weighted time-integrated trace bound and Hilbert contraction pass this equality to arbitrary inputs. Thus the local configuration traces can be glued across a countable exhaustion of the postcritical interval. The measure vanishes on the precritical interval by unitarity, and has no atom at the threshold or the source by strong target continuity. A countable union of the strictly postcritical compact intervals covers the remaining open time region. Thus the full forward dissipation measure on the crossing interval is absolutely continuous. Its density is the configuration outgoing flux on each such compact postcritical interval.

## Finite coefficient replay

Run the accompanying script with NumPy and SciPy, passing the frozen-resolvent script explicitly when it is stored in a different directory. The replay verifies the immutable coefficient source digest, then uses its standing-mode quartic rows, wave number one, free frequency \(1/\sqrt3\), and the same time reparameterization constant \(C=600\) as the complex-shift fixture. At physical conformal times \(0.3317\) and \(0.3320\), it computes the real slopes and their derivatives analytically from the polynomial coefficients. It checks the affine transformation to \(\pm1\), including the quadratic connection and the resulting logarithmic exponent. Independent finite Laurent differentiation of the Weyl monomials checks cancellation of the quartic and quadratic tail powers. For lower imaginary shifts \(10^{-7},10^{-8},10^{-9}\), it checks positive outgoing Gaussian damping and cancellation of the complex dynamic quadratic residual including the time derivative of the moving phase. Omitting this connection gives the nonzero residual \(y_o'/2\). The scalar shift affects only the constant residual and is immaterial to these checks.

The numerical fixture tests the signs and coefficients of the actual polynomial. The Hilbert-space convergence follows from the analytic estimates above.
