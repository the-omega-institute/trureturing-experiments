# Critical reverse atom and completion of the physical record space

The actual two-standing-mode radiation model has a unitary incoming endpoint at its first principal transition and a strongly continuous forward contraction evolution across that reading. On compact strictly postcritical intervals, both directions of its physical boundary-record evolution are unitary. We identify the additional positive operator that would be required for full bidirectional record closure from the first critical reading. Its quadratic form is exactly the possible reverse-time dissipation atom at that reading. The complementary Hilbert space of the critical forward record isometry provides a canonical completion of the endpoint record. Whether that space vanishes for the actual polynomial remains open.

## The existing strict and crossing evolutions

Write \(c=t_c\) for the first critical reading in the increasing analytic time. Let \(V(b,a)\) be the real forward contraction evolution for \(a\le b\) on the precritical branch, its endpoint and the first postcritical neighborhood. Its forward lower-shift variational approximation is \(U_\delta(b,a)\). We use the established forward strong convergence and exact composition including \(a=c\), the subcritical incoming unitary \(V(c,a)\) for \(a<c\), and strict postcritical strong convergence of the adjoints \(U_\delta(b,a)^*\). The latter follows by reversal \(A_{\rm rev}(\tau)=-A(t_0-\tau)\) of the positive-drift polynomial and the strict record theorem.

Use the physical moving boundary trace normalization \(B_{j,n,\sigma}/\sqrt{|g_j|}\), where \(g_o>0>g_i\) are the simple outgoing and incoming slope derivatives on \(v>c\). The outgoing and incoming record spaces on \((a,b)\) are
\[
 {\cal R}_j(a,b)=L^2((a,b);\ell^2(\mathbb N_0\times\{-1,1\})),\qquad j=o,i.
\]
For \(a>c\), let \(O_{b,a}\) be the outgoing record of the homogeneous forward path \(V(\cdot,a)\psi\), and let \(I_{a,b}\) be the incoming record of the backward homogeneous path \(V(b,\cdot)^*\eta\). Their exact norm identities are
\[
 \begin{split}
 V(b,a)^*V(b,a)+O_{b,a}^*O_{b,a}&=1,\\
 V(b,a)V(b,a)^*+I_{a,b}^*I_{a,b}&=1.
 \end{split} \tag{1}
\]
Both record maps obey restart on disjoint time intervals. The previous physical record result gives the strict unitary
\[
 {\cal U}(b,a):
 \mathcal H\oplus{\cal R}_i(a,b)
 \longrightarrow\mathcal H\oplus{\cal R}_o(a,b),
 \qquad
 {\cal U}(b,a)=\begin{pmatrix}V(b,a)&I_{a,b}^*\\
 O_{b,a}&{\mathscr S}_{b,a}\end{pmatrix}
 \tag{2}
\]
with exact causal concatenation and the actual physical moving traces. The forward norm loss from source \(c\) is also exactly the integrated outgoing trace intensity on \((c,b)\). There is no atom at its source. Thus \(O_{b,c}\) is available as an ordinary outgoing \(L^2\) record satisfying the first line of (1) at \(a=c\). Its restart holds by the forward composition law and locality of the trace.

[Incoming unitary endpoint and crossing factorization](https://github.com/the-omega-institute/trureturing-experiments/issues/2513) · [Strict angular and radial measures](https://github.com/the-omega-institute/trureturing-experiments/issues/2518) · [Mode-resolved boundary traces](https://github.com/the-omega-institute/trureturing-experiments/issues/2533)

## The reverse-time positive atom operator

Fix a terminal time \(b>c\) in the first strict neighborhood and a terminal vector \(\eta\in\mathcal H\). For the backward strict real path \(z_\eta(a)=V(b,a)^*\eta\), the incoming records satisfy
\[
 I_{a_1,b}\eta|_{(a_2,b)}=I_{a_2,b}\eta
          \quad (c<a_1<a_2<b)
\]
by restart. Their norms are bounded by \(\|\eta\|\) by (1). We therefore glue them to a unique linear bounded map \(I_{c,b}:\mathcal H\to{\cal R}_i(c,b)\) with
\(\|I_{c,b}\|\le1\). The strict norm identity then gives
\[
 \lim_{a\downarrow c}\|V(b,a)^*\eta\|^2
            =\|\eta\|^2-\|I_{c,b}\eta\|^2 .
 \tag{3}
\]
This equality holds for all terminal Hilbert vectors. The limit is a quadratic form of a positive operator. Indeed ordered composition and contractivity make \(V(b,a)V(b,a)^*\) monotone decreasing as \(a\downarrow c\). The bounded positive operators have a strong operator limit whose quadratic form is (3). Denote it by \(L_b=1-I_{c,b}^*I_{c,b}\).

For \(a<c<b\), forward crossing factorization gives
\[
 V(b,a)=V(b,c)V(c,a),\qquad V(c,a)\ \text{unitary}.
\]
Thus the backward Hilbert norm on the precritical portion is constant and equals \(\|V(b,c)^*\eta\|\). For every strict \(r\in(c,b)\), also \(V(b,c)=V(b,r)V(r,c)\) and each factor is contractive. Consequently
\[
 \boxed{\displaystyle
 Q_c(b)=1-I_{c,b}^*I_{c,b}-V(b,c)V(b,c)^*\ge0 .
 }\tag{4}
\]

This operator measures an actual possible reverse-time dissipation atom. For detail take the upper-adjoint shifted path \(z_\delta(a)=U_\delta(b,a)^*\eta\) at the fixed terminal reading \(b\). In original time its variational generator is \(A(a+i\delta)\), and its squared norm derivative is the nonnegative density
\[
 \rho_\delta^{\,\rm rev}(a)
 =2\delta\langle Wz_\delta,W^{-1}D_\delta(a)W^{-1}Wz_\delta\rangle ,
\]
where the positive damping symbol \(D_\delta\) is the same one as for the lower shift. The reverse analytic common-shift theorem gives a strong boundary for almost every target of every fixed source, across an interior of the positive-drift interval. This also follows by applying that theorem to the reversed generator, whose derivative equals \(A'\). Contractivity and dominated convergence imply strong time-integrated Hilbert convergence and hence the distributional convergence of the norm derivatives to
\[
 \mu_{\rm rev}=\partial_a\|V(b,a)^*\eta\|^2
\]
in original time. On \(a>c\) this measure has the incoming trace density by the strict reverse saturation. On \(a<c\) it is zero by the incoming unitary factorization. The a.e. representative has one-sided values at \(c\) determined respectively by (3) and the preceding constant norm. Therefore
\[
 \boxed{\displaystyle
 \mu_{\rm rev}(\{c\})=\langle\eta,Q_c(b)\eta\rangle .
 }\tag{5}
\]
An isolated pointwise norm value at \(c\) does not affect this distributional identity.

If \(Q_c(b)\eta=0\), the two one-sided values coincide with the actual weak-boundary squared norm at \(c\). The positive-shift squared norms are monotone in \(a\). Choose strict and precritical targets approaching \(c\) from either side where the adjoint shifted convergence is strong (almost-everywhere convergence suffices on the precritical side). Their norm limits squeeze the positive-shift norm at \(c\) to \(\|V(b,c)^*\eta\|^2\). Weak boundary convergence at the fixed pair then upgrades to strong convergence at \(c\). In particular \(Q_c(b)=0\) suffices for strong convergence of all adjoints crossing this endpoint, by multiplying by the strongly converging unitary incoming adjoint on each fixed precritical subinterval. This implication does not require assigning a pointwise distributional derivative at \(c\).

For \(c<r<b\) restart also gives the exact propagation law
\[
 Q_c(b)=V(b,r)Q_c(r)V(b,r)^* .
 \tag{6}
\]
For example \(V(b,a)V(b,a)^*=V(b,r)V(r,a)V(r,a)^*V(b,r)^*\) for \(c<a<r\); take the strong limit as \(a\downarrow c\) and subtract the analogous identity at \(a=c\). The bound \(0\le Q_c(r)\le1-V(r,c)V(r,c)^*\) and the forward diagonal strong continuity imply \(Q_c(r)\to0\) strongly as \(r\downarrow c\). Here a contraction converging strongly to the identity also has adjoint strongly converging to it, as seen by expanding the squared difference on a fixed vector. This fixes the quadratic form for any fixed sufficiently low-occupation test but does not in itself control varying terminal states \(V(b,r)^*\eta\) in (6).

## The critical forward record isometry and its complementary space

There is a canonical full forward record isometry from the critical reading, even before setting the defect operator to zero. For \(a>c\) extend the strict unitary (2) to the entire record intervals \((c,b)\) by passing the earlier input record on \((c,a)\) to the earlier output interval by the identity on the coordinate labels. This is a unitary identification of the two earlier \(L^2\) spaces. For a fixed input supported away from the critical reading, that added input is eventually zero. Let the extended operator be \(\widehat{\cal U}_{b,a}\).

To check its strong limit, let the input record vanish on \((c,r)\) for some fixed \(r>c\). On \((a,r)\) its evolution is homogeneous, so the strict concatenation decomposes its output into the earlier record \(O_{r,a}\psi\) and the strict driven operator \({\cal U}(b,r)\) applied to \(V(r,a)\psi\) and the remaining input record. Extend that earlier record by zero before \(a\). Forward source continuity gives \(V(r,a)\psi\to V(r,c)\psi\) strongly. The earlier record also tends strongly to \(O_{r,c}\psi\): by restart the latter has early part \(O_{a,c}\psi\), whose norm tends to zero by forward diagonal norm continuity, and later part \(O_{r,a}V(a,c)\psi\), whose difference from \(O_{r,a}\psi\) tends to zero by contractivity. Hence there is strong convergence on every input supported away from \(c\). Such inputs are dense in the full record space, and all extended operators have norm one. Density gives the strong limit
\[
 {\cal U}_c(b):\mathcal H\oplus{\cal R}_i(c,b)
         \longrightarrow\mathcal H\oplus{\cal R}_o(c,b).
 \tag{7}
\]
It is an isometry. Its limit is independent of the unitaries used for the early-interval identification, since any fixed input has vanishing norm there. It has the actual forward first column \((V(b,c),O_{b,c})\). The construction also gives exact concatenation with every later strict driven evolution.

Denote the orthogonal complementary space of its closed range by
\[
 {\cal K}_b=\ker {\cal U}_c(b)^*
        \subset\mathcal H\oplus{\cal R}_o(c,b) .
\]
Since (7) is a strong limit, its adjoints converge weakly on fixed inputs. On a bulk terminal vector \((\eta,0)\) the extended strict adjoint gives \((V(b,a)^*\eta,I_{a,b}\eta)\) with the earlier record zero. The glued record converges strongly, and the bulk term converges weakly by source continuity of \(V\). Thus
\[
 {\cal U}_c(b)^*(\eta,0)=(V(b,c)^*\eta,I_{c,b}\eta).
\]
Let \(e_{\mathcal H}:\mathcal H\to\mathcal H\oplus{\cal R}_o(c,b)\) be the bulk embedding. Because \({\cal U}_c(b)\) is an isometry, \(1-{\cal U}_c(b){\cal U}_c(b)^*\) is the orthogonal projection onto \({\cal K}_b\). Combining this identity with (4) gives
\[
 \boxed{\displaystyle Q_c(b)=e_{\mathcal H}^* P_{{\cal K}_b} e_{\mathcal H}.}\tag{8}
\]
The possible critical dissipation atom is exactly the bulk compression of the complementary projection. Equivalently \(\langle\eta,Q_c(b)\eta\rangle=\|P_{{\cal K}_b}(\eta,0)\|^2\).

A canonical completion at this endpoint is therefore the unitary
\[
 (\psi,h,k)\longmapsto{\cal U}_c(b)(\psi,h)+k,
 \qquad
 (\mathcal H\oplus{\cal R}_i(c,b))\oplus{\cal K}_b
       \longrightarrow\mathcal H\oplus{\cal R}_o(c,b).
 \tag{9}
\]
The additional domain is the actual complementary Hilbert space defined from the critical evolution; no choice of a basis or of an artificial identification with a particular channel is needed. This completion explains precisely the possible missing critical-time record. It does not yet identify its presence or absence with a specified critical spatial wave.

## Transport of the critical complementary space

Let \(\widetilde{\cal U}(b,r)\) be the strict unitary acting on the intermediate bulk and the later input record, and carrying the earlier outgoing record unchanged. Using the ordered time decompositions of the record spaces, exact concatenation of (7) with (2) gives
\[
 {\cal K}_b=\widetilde{\cal U}(b,r)
                      ({\cal K}_r\oplus 0_{{\cal R}_i(r,b)}),
                    \qquad c<r<b. \tag{10}
\]
Indeed the range of the first-stage isometry, augmented by the unrestricted later input, has complement \({\cal K}_r\oplus0\), and the second-stage map is unitary. Thus the complementary spaces at all later readings are naturally unitarily identified. The inverse of this unitary identification carries an element \(k_b=(\eta_b,h_b)\in{\cal K}_b\) to \(k_r=(\eta_r,h_r)\in{\cal K}_r\), where
\[
 h_r=h_b|_{(c,r)},\qquad \|\eta_r\|^2+\|h_r\|^2=\|k_b\|^2 .
\]
The first assertion holds because \(\widetilde{\cal U}(b,r)\) leaves the earlier record untouched.

An element of the complementary space at a fixed later target can have zero bulk part and reside purely in its outgoing record. In fact \(Q_c(b)=0\) is equivalent by (8) to \({\cal K}_b\subset\{0\}\oplus{\cal R}_o(c,b)\). Thus zero bulk compression at one time by itself need not imply that the critical record map is onto. However the possible disappearance of the defect into outgoing records has a precise temporal restriction. If a fixed nonzero normalized \(k_b\in{\cal K}_b\) exists, its inverse transports satisfy
\[
 \lim_{r\downarrow c}\|\eta_r\|^2=1
\]
because the record tail \(h_b|_{(c,r)}\) has vanishing \(L^2\) norm. The squared norm of the bulk projection of any unit vector in \({\cal K}_r\) is bounded by \(\|Q_c(r)\|\): indeed the norm of \(\pi_{\cal H} P_{{\cal K}_r}\) equals the square root of the norm of its bulk compression (8). Therefore
\[
 {\cal K}_b\ne0\quad\Longrightarrow\quad
             \lim_{r\downarrow c}\|Q_c(r)\|=1. \tag{11}
\]
This is compatible with the strong convergence \(Q_c(r)\to0\) on every fixed vector proved above. In particular a uniform bound strictly below one along any sequence of strict readings approaching \(c\) would rule out the entire complementary space. Zero bulk compression at arbitrarily close readings is a special case. This conclusion controls purely outgoing complementary directions as well as those visible as bulk reverse atoms.

## The remaining critical-scale issue

Here are two aspects of the genuine near-critical geometry relevant to such a bound. In a stationary canonical shear near the critical double root, the leading reversed longitudinal expression has the form \(a x^2\eta^2-\varepsilon x^4\), with \(a>0\) and \(\varepsilon\asymp c_{\rm rev}-\tau\) on the postcritical approach in reverse time, and with a definite transverse mixed Hessian. The subcritical anisotropic endpoint energy used on the other side of the transition does not immediately yield a positive form with an integrable upper commutator on this side. For example adding \(C\varepsilon x^4\) to the reversed generator would restore the missing pure quartic positivity and has a favorable time derivative as \(\varepsilon\downarrow0\), but its commutator contains \(C\varepsilon x^5\eta\). This term is positive along the reversed escaping branch and has no relative bound by that anisotropic energy alone at arbitrarily large \(x\). Also the strict outgoing action estimates use \(g_{\rm rev}\asymp\sqrt\varepsilon\) and a shrinking simple-root cone. Their existing constants are only uniform on compact strict intervals.

One can locate the possible atom exactly in the original normalized phase-space scale. For the reversed positive-shift trajectory let \(v_\delta=\sqrt\delta W z_\delta\). The common-shift Cauchy derivative estimate gives \(W^{-1}A_{\rm rev}W^{-1}v_\delta\to0\) in time-integrated norm on compact interiors after the fixed reversed source. Its proof and the positive phase-space measure construction require only the analytic drift and the strong almost-every-target boundary, so apply on a compact interval across \(c\). Therefore every subsequential positive measure of \(v_\delta\) in \(t,Y=\delta|Z|^2,\Omega=Z/|Z|\) is supported on \(p_{\rm rev}(t,\Omega)=0\), and its time marginal weighted by \(2p_{{\rm rev},\tau}/w(\Omega)^2\) is the reverse dissipation measure. Here \(w(Z)=|Z|^2/2\) denotes the physical oscillator symbol.

The normalized observable identity preceding the strict orientation step in the phase-space dissipation proof also applies across this compact interval. In particular take the Weyl observable with symbol \(m_\delta(Z)=\chi(\delta|Z|^2)\) times a fixed low-phase cutoff. Choose \(\chi\) smooth, \(\chi(0)=0\), strictly positive at every \(Y>0\) and at infinity, with bounded weighted derivatives as in the radial law. Its strong-zero observable and the divided-by-\(\delta\) order-two symbol bounds hold without any simple-root constants. The limiting identity pairs against arbitrary compact time tests the transport term \(\chi'(Y)\{|Z|^2,p_{\rm rev}\}(\Omega)/w(\Omega)^2\) and the damping term \(-2\chi(Y)p_{{\rm rev},\tau}(\Omega)/w(\Omega)^2\). The first is a continuous function on the compactification. At \(c\), the quartic has exactly its two antipodal double pure zero directions, and the full homogeneous gradient vanishes there by the double projective root. Consequently the first term is zero on the support at \(c\), including radial zero and infinity. Isolate a possible time atom by compact smooth time tests decreasing to the indicator of \(\{c\}\). Finiteness of the measure and boundedness of the integrands allow this limit. The strictly positive drift and the sign of \(\chi\) now force all of its measure at that time onto \(Y=0\). Thus the possible atom of (5) is a high-occupation defect with \(\delta|Z|^2\) tending to zero in measure at the critical reading. This excludes an atom at finite positive or infinite values of the ordinary normalized radial scale for the actual polynomial, without strict angular separation.

A leading classical calculation isolates the shrinking scale for a possible atom. For the local comparison \(p_{\rm rev}=a x^2\eta^2-\varepsilon x^4\), normalize \(\varepsilon=c_{\rm rev}-\tau\). Use the canonical position \(\ell=x^{-2}>0\) and momentum \(k\) with \(\eta\,dx=k\,d\ell\). This gives \(p_{\rm rev}=4a\ell^2k^2-\varepsilon/\ell^2\). A ray arriving at infinity exactly when \(\varepsilon=0\) is
\[
 \ell=A\varepsilon^{3/2},\quad
 k=-\frac{3}{16aA}\varepsilon^{-5/2},
 \qquad A^2=32a/3.
\]
Indeed Hamilton's equations are \(\dot\ell=8a\ell^2 k\) and \(\dot k=-8a\ell k^2-2\varepsilon/\ell^3\), and direct substitution gives the displayed relation. In the logarithmic time \(\sigma=-\log\varepsilon\), put \(L=\ell/\varepsilon^{3/2}\), \(P=k\varepsilon^{5/2}\). The autonomous equations become
\[
 L'=3L/2+8aL^2P,\qquad P'=-5P/2-8aLP^2-2/L^3 .
\]
The fixed ray is a saddle: the linearized trace is \(-1\), determinant \(-3\), and eigenvalues \((-1\pm\sqrt{13})/2\). Thus critical-arrival trajectories in this leading classical model form a codimension-one local stable set. This is a comparison diagnosis of the required quantum critical compactness estimate; it is not a proof of (4) vanishing. Combining its escape scale \(x\asymp\varepsilon^{-3/4}\) with the shifted damping \(\delta x^4\) over an interval of length comparable to \(\varepsilon\) identifies the possible critical damping scale \(\varepsilon\asymp\sqrt\delta\), \(x\asymp\delta^{-3/8}\). The ordinary strict radial scaling \(r=\delta x^2\) then tends to zero. Accordingly the absence of radial endpoints in the strict positive measure law cannot alone exclude a critical atom. A uniform critical-layer estimate controlling this scale, or a direct bound of the type excluded by (11), remains necessary to decide whether the actual complementary space is zero.

## Replay

The standard-library replay verifies a finite-dimensional record-completion comparison with one omitted bulk coordinate. A subsequent strict record unitary swaps that coordinate with a prescribed incoming coordinate, leaving the entire complementary direction in the outgoing record. The bulk compression at the later target is zero even though the full complementary projection is nonzero. A family of missing-coordinate projections also verifies its zero action on fixed finite vectors together with its norm-one action on the varying missing vector.

The script separately checks the leading classical comparison exactly with rational arithmetic at \(a=3/32\), so the scaled saddle is \(L=1,P=-2\). Both fixed-point equations, the trace \(-1\), determinant \(-3\), and characteristic discriminant 13 hold exactly. The critical damping exponent in \(\delta\) is zero at the proposed scale, while the ordinary normalized radial exponent is \(1/4\). These are checks of the algebraic comparison and the scaling, with (4)–(11) established for the actual coupled model by the record and evolution identities.
