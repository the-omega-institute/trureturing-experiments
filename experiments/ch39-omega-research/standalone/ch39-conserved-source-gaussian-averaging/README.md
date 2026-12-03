# Gravity response with a common cutoff law

At finite nonzero Euclidean momentum, the connected response of a Gaussian mixture adds the covariance of the conditional source means to the mean conditional covariance. Averaging the stiffness first gives a different response even under the same probability. The two probabilities coincide exactly when their complete unnormalized sector weights are proportional. A soft stiffness tail can preserve a finite leading \(1/k^2\) coefficient, strengthen the singularity, or prevent normalization. The derivations below are written results conditional on the finite positive block and stated measures. The replay checks exact rational examples.

## Normalization and response at nonzero momentum

Let \(x\) label the background, ordinate, cutoff and other sector data, with reference measure \(\mu\). At fixed \(k\ne0\), use \(d\) independent real coordinates \(h\) for the positive block and \(j\) for conserved sources. A conjugate Fourier pair includes both real and imaginary parts in this count. Take the sector factor
\[
 \rho(x)\exp[-h^\top K(x)h/2+b(x)^\top h+j^\top B(x)^\top h]
\]
with \(K>0\). Here \(\rho\ge0\) includes other source-independent weights, \(b\) is a force at zero source, and \(B\) specifies source coupling. Integrated modes, Jacobians, gauge fixing and vacuum terms enter through the actual sector action and measure. Gauge null directions must be treated before using the formula, and the final sector weight must be real and nonnegative. If positive modes outside the block are eliminated, \(K_{11}\) becomes \(K_{11}-K_{12}K_{22}^{-1}K_{21}\), and \(b_1\) becomes \(b_1-K_{12}K_{22}^{-1}b_2\), by completing the square. The eliminated determinant and force exponential also enter. A source on those modes contributes a transformed linear coupling and a direct source term. The two prescriptions must identify the same reduced block and source variables.

Completing the square with \(C=K^{-1}\) gives
\[
 w=\rho(2\pi)^{d/2}(\det K)^{-1/2}e^{b^\top Cb/2},\qquad
 m=B^\top Cb,\qquad D=B^\top CB .
\]
For \(0<Z=\int w\,d\mu<\infty\), the zero-source law is \(d\nu=w\,d\mu/Z\). The normalized source partition is \(\mathbf E_\nu e^{j^\top m+j^\top D j/2}\). Two weights \(w_1,w_2\) with positive finite integrals \(Z_1,Z_2\) give the same law exactly when \(w_2=(Z_2/Z_1)w_1\) \(\mu\)-almost everywhere. This includes agreement of the supports modulo null sets. The original \(\rho\)-law therefore survives the Gaussian integration exactly when the complete Gaussian factor is constant on its support. Sector-by-sector Gaussian normalization removes that factor by prescription. Global normalization removes only factors common to all sectors. A posterior at fixed nonzero \(j\) agrees with the zero-source law exactly when \(e^{j^\top m+j^\top D j/2}\) is constant on its support. Agreement for every \(j\) in a neighborhood requires \(m,D\) constant almost surely, by equating the coefficients on a countable dense set of sources.

The law of total covariance gives the connected response
\[
 \mathcal G=\mathbf E_\nu D+\operatorname{Cov}_\nu(m).
\]
The raw second moment is \(\mathbf E_\nu(D+mm^\top)\), and the mean is \(\mathbf E_\nu m\). Averaging the conditional log source partition gives \(\mathbf E_\nu D\) as its Hessian, since the logarithm is taken before mixing. Pooling the stiffness and then inverting is a third operation. Finite trace of the raw second moment suffices to differentiate the log characteristic function twice at zero, using the first and second absolute moments. A finite covariance can coexist with an infinite real source partition for every nonzero source. For example, with the fixed law \(2a\,da\) on \((0,1)\) and \(D=(ta)^{-1}\), the mean of \(D\) is \(2/t\), while \(\mathbf E_\nu e^{j^2/(2ta)}=\infty\) at every \(j\ne0\). Finiteness of the moment-generating function in an open neighborhood of zero provides exponential domination on a smaller neighborhood. A quadratic direct source factor \(e^{j^\top u+j^\top H j/2}\) adds \(u\) to the sector mean and \(H\) to its quadratic response, when the derivatives under the integral are justified. More generally, for a parameter of the zero-source action \(\Phi=-\log w\), the first two derivatives of the negative log partition are \(\mathbf E_\nu\Phi'\) and \(\mathbf E_\nu\Phi''-\operatorname{Var}_\nu(\Phi')\) under the requisite differentiation bounds. The Gaussian terms in \(\Phi'\) are \(\tfrac12\operatorname{tr}(CK')-b'^\top Cb+\tfrac12 b^\top CK'Cb\). Thus an averaged local action derivative and a derivative of the full log partition can have different curvature responses.

On the common block with \(B=I\), assume \(\mathbf E_\nu K\) and \(\mathbf E_\nu K^{-1}\) finite. Write \(M=\mathbf E_\nu K\). Expanding the square gives
\[
 \mathbf E_\nu K^{-1}-M^{-1}
 =\mathbf E_\nu[(K^{-1}-M^{-1})K(K^{-1}-M^{-1})]\succeq0 .
\]
In a direction \(v\), equality holds exactly when \(K^{-1}v=M^{-1}v\) almost surely. Matrix equality requires \(K\) constant almost surely. A fixed \(B\) tests the corresponding block directions. A sector-dependent \(B\) stays inside the covariance average. Without direct source terms, equality of the full connected response with the inverse of mean stiffness also requires zero source-mean variance in the tested direction. In the replay, equal prior masses and determinants \(1,4\) give probabilities \(2/3,1/3\) because the force exponential is common. The matrix gap is strictly positive and the force adds a rank-one covariance.

## Infrared limit and interchange of operations

Identify the same conserved-source block along a fixed ray. Put \(t=|k|^2>0\), \(K_t=tA_t\), and assume \(A_t\to A>0\) and \(B_t\to B\) almost everywhere. Let \(p_t=w_t/Z_t\) against a common reference and suppose \(p_t\to p\) almost everywhere with \(\int p\,d\mu=1\). A sufficient way to derive this is \(L^1\) convergence of the raw weights, after removal of any common positive scalar, to a weight of positive finite mass. For instance \((2\pi/t)^{d/2}\) cancels at fixed real rank. Diverging or vanishing normalizers and concentration at a sector boundary require separate normalized analysis.

Put \(y_t=\sqrt{t}\,m_t=B_t^\top A_t^{-1}(b_t/\sqrt t)\). Then
\[
 t\mathcal G_t
 =\int p_t B_t^\top A_t^{-1}B_t\,d\mu
  +\int p_t y_t y_t^\top\,d\mu
  -\left(\int p_t y_t\,d\mu\right)\left(\int p_t y_t\,d\mu\right)^\top .
\]
A common shift of \(y_t\) cancels in its covariance. Assume \(y_t\to y\) almost everywhere after any such shift. The first two matrix integrands are positive and their traces control all entries. Their \(L^1\) convergence, along with \(L^1\) convergence of \(p_t\), also controls the first moment since \(p_t\|y_t\|\le(p_t+p_t\|y_t\|^2)/2\). If \(b_t=\sqrt t\,f_t\), the surviving weight factor is \(e^{f_t^\top A_t^{-1}f_t/2}\). A force of order one can promote concentration through an exponential of order \(e^{\mathrm{const}/t}\). Additional contact terms at this order need their own control. Inversion after averaging requires control of \(p_tA_t\) and a positive limiting mean stiffness.

For any measurable integrand \(U_t\) with an almost-everywhere limit, an integrable dominator a.e. for each sufficiently small \(t\) exists exactly when the essential supremum of \(\{\|U_t\|:0<t<t_0\}\) in the order of measurable functions on \(X\) is integrable for some \(t_0>0\). This follows from the least-upper-bound property. For a bound outside one common null set, use the pointwise supremum there, or a measurable upper bound of it. For a sequence it is a countable supremum. With almost-everywhere continuous \(t\)-sections a countable dense subset suffices for the full interval. An essential supremum in Lebesgue measure over \(t\) can miss individual exceptional momenta. The criterion applies separately to the actual weighted response, the force moment, the raw weights if needed, and each difference quotient. For one source direction the corresponding scalar quadratic form suffices.

For positive trace integrands on a probability reference, a finite limit of their integrals equaling the integral of the pointwise limit is equivalent to \(L^1\) convergence, by integration of the pointwise minimum with the limit. By Vitali's theorem, under almost-everywhere convergence the precise condition for \(L^1\) convergence is asymptotic uniform integrability,
\[
 \lim_{L\to\infty}\limsup_{t\downarrow0}
 \int_{\{\|U_t\|>L\}}\|U_t\|\,d\mu=0 .
\]
The condition tests the indicated integrands individually. An integrable supremum is stronger. On atoms \(n\ge1\) with mass \(2^{-n}\), let \(U_n(x)=1+(2^n/n)\mathbf 1_{\{x=n\}}\). It converges in \(L^1\) to 1, yet every tail supremum has infinite integral.

Even \(\mathbf E A^{-1}<\infty\) and uniform \(A_t=A+O(t)\) can fail to control the inverse. On \((0,1)\) with law \(2x\,dx\), let \(A=x\), \(A_t=t^2\) on \(x<t\), and \(A_t=x\) elsewhere. Then \(\mathbf E A^{-1}=2\), while \(\mathbf E A_t^{-1}=3-2t\) tends to 3. The region \(x<t\) carries order-one inverse response at vanishing probability. In contrast, for a fixed law and a fixed source map, \(A_t\succeq c A\) with constant \(c>0\) gives the integrable majorant \(c^{-1}\operatorname{tr}(B^\top A^{-1}B)\) if the limiting trace is integrable. For simultaneous removal of momentum, volume, height or resolution cutoffs, the criterion must hold for the specified joint family or a specified order.

## Soft tail and the pole

In the additive model \(A_t=A+tI\) with fixed law \(\nu\) and \(t\)-independent \(B\), let
\[
 F_v(s)=\int \langle Bv,\mathbf 1_{[0,s]}(A)Bv\rangle\,d\nu .
\]
For \(\mathbf E_\nu\|Bv\|^2<\infty\), Tonelli gives the covariance contribution \(t^{-1}R_v(t)\), with
\[
 R_v(t)=\int_{[0,\infty)}\frac{dF_v(a)}{a+t}
       =\int_0^\infty\frac{F_v(s)}{(s+t)^2}\,ds .
\]
It includes an atom at zero. Monotone convergence gives the exact finite-residue criterion \(\int_0^1 F_v(s)s^{-2}\,ds<\infty\). This also gives the least dominator test in this monotone model. An invisible soft mode need not contribute. A finite positive residue on each nonzero transverse-traceless source direction would give a rank-two leading exchange on that block.

If \(F_v(0)=0\) and \(F_v(s)\sim c s^\alpha\) at zero with \(c,\alpha>0\), then
\[
\begin{array}{c|c}
 0<\alpha<1 & R_v(t)\sim c\,\alpha\pi t^{\alpha-1}/\sin(\pi\alpha)\\
 \alpha=1 & R_v(t)\sim c\log(1/t)\\
 \alpha>1 & R_v(t)\to\int a^{-1}\,dF_v(a).
\end{array}
\]
For \(0<\alpha<1\), substitute \(s=tu\) below a fixed small \(s\) and use an integrable multiple of \(u^\alpha/(1+u)^2\), whose integral is \(\Gamma(1+\alpha)\Gamma(1-\alpha)\). For \(\alpha=1\), upper and lower bounds on \(F_v(s)/s\) and the primitive for \(s/(s+t)^2\) give the logarithm. When \(F_v(0)>0\), bounded convergence against the finite spectral measure gives \(tR_v(t)\to F_v(0)\), hence \(t^{-2}\) growth of covariance. The integral condition also covers non-power tails.

A finite leading \(1/t\) coefficient and an isolated meromorphic simple pole require different tests. The remainder after subtracting the leading term is \(-\int[a(a+t)]^{-1}\,dF_v(a)\), and it has a finite limit exactly when the second inverse moment is finite. If visible positive support accumulates at zero, \(R_v\) cannot be analytic there. For \(t>0\), its \(n\)-th derivative divided by \((-1)^n n!\) is \(\int(a+t)^{-n-1}\,dF_v(a)\). Analyticity at zero would give coefficients at zero by monotone convergence. Positive mass in \((0,\varepsilon]\) makes their magnitudes at least \(\varepsilon^{-n-1}F_v(\varepsilon)\), and arbitrarily small such \(\varepsilon\) force zero convergence radius. A positive visible spectral gap permits analytic expansion at zero. This Euclidean calculation leaves Lorentzian continuation, spectral positivity, spin projection and Ward identities to be derived. When “two gravitons” denotes a two-particle channel, the relevant object is instead an interacting four-point function with momentum or spectral convolution. Even for a centered scalar Gaussian mixture the connected fourth cumulant is \(3\operatorname{Var}_\nu(c_x)\) for conditional variance \(c_x\), when its second moment is finite.

For a fixed-law scalar static readout using \(1/[t(a+t)]\) for all spatial momenta, Coulomb and Yukawa transforms give \(V(r)=-g_1g_2\mathbf E_\nu[(1-e^{-r\sqrt a})/a]/(4\pi r)\) at \(r>0\). With \(\mathbf E_\nu a^{-1}<\infty\), averaging and radial differentiation give the force
\[
 -\frac{g_1g_2}{4\pi r^2}\mathbf E_\nu[(1-(1+r\sqrt a)e^{-r\sqrt a})/a] .
\]
The large-\(r\) coefficient follows by dominated convergence. Using only a leading small-momentum asymptotic instead requires control of the Fourier transform and its derivative for the remaining momenta.

### Determinant reweighting of a soft tail

Take \(A_t=(a+t)I_d\), \(a\ge0\), zero force, and fixed finite base law \(\mu\) absorbing all remaining factors. Set \(q=d/2>0\) and \(I_p(t)=\int(a+t)^{-p}d\mu\). Then
\[
 t\mathcal G_t=\frac{I_{q+1}(t)}{I_q(t)}I_d .
\]
A finite nonzero leading residue exists exactly when \(I_{q+1}(0)<\infty\). If \(I_q(0)<\infty\), both integrals have their monotone limits. If \(I_q(0)=\infty\), the probability above any \(\varepsilon>0\) tends to zero because the corresponding unnormalized mass is bounded by \(\varepsilon^{-q}\mu(X)\). The ratio then tends to infinity. Without the additive regularizer, \(I_q(0)=\infty\) prevents normalization even at nonzero \(t\), and finite \(I_q(0)\) with infinite \(I_{q+1}(0)\) gives infinite connected response there.

For a base cumulative weight \(F(s)\sim cs^\alpha\), \(c,\alpha>0\), the finite-residue threshold is \(\alpha>q+1\). For \(p>\alpha\) the layer formula \(p\int F(s)/(s+t)^{p+1}\,ds\) gives
\[
 I_p(t)\sim c\,\frac{\Gamma(1+\alpha)\Gamma(p-\alpha)}{\Gamma(p)}
                t^{\alpha-p}.
\]
For \(p=\alpha\) the same formula gives \(I_p(t)\sim cp\log(1/t)\). The ratio grows as \((q-\alpha)/(qt)\) for \(\alpha<q\), as \(1/[qt\log(1/t)]\) for \(\alpha=q\), and as positive constants times \(t^{\alpha-q-1}\) and \(\log(1/t)\) for \(q<\alpha<q+1\) and \(\alpha=q+1\), respectively. A base atom at zero gives a ratio asymptotic to \(1/t\). The case of two real coordinates softening together uses \(q=1\). A gapped second polarization, correlated eigenvalues, other determinants and force weights change the integrability criterion through the actual weights and visible inverse eigenvalues.

For a finite leading residue in this model, the remainder after subtracting the \(1/t\) term has a finite limit exactly when \(I_{q+2}(0)<\infty\). Indeed if \(R=I_{q+1}/I_q\), then \(R'=-(q+1)I_{q+2}/I_q+qR^2\). The derivative has a finite limit or tends to \(-\infty\) according to that moment, and the mean value theorem applies to the continuous extension of \(R\) at zero. An analytic extension of \(R\) would give an analytic extension of \(I_q\) by \(I_q'=-qR I_q\) and \(0<I_q(0)<\infty\). Its Taylor coefficient magnitudes would be \((q)_n I_{q+n}(0)/n!\), by differentiation for \(t>0\) and monotone convergence at zero, where \((q)_n=q(q+1)\cdots(q+n-1)\). For all \(\varepsilon>0\) with positive mass on \((0,\varepsilon]\) these grow at least as \((q)_n\mu((0,\varepsilon])\varepsilon^{-q-n}/n!\). Since \((q)_n/n!\) has \(n\)-th root tending to one, support extending to zero rules out an isolated meromorphic pole even with determinant reweighting. A positive support gap supplies analyticity and a positive residue.

## Proper-time cutoff and the pinned Chapter 39 inputs

At each \(t>0\), a positive law for \(X=Q^2/M_P^2\) permits Tonelli for nonnegative proper-time integrands. For signed integrands one can use ordinary Fubini if \(\int d\nu_t(X)\int_{\tau\ge1/X}|f_t(\tau,X)|\,d\tau<\infty\). If \(f_t\) is independent of \(X\) apart from the lower endpoint, the averaged multiplier is \(\nu_t(X\ge1/\tau)\). This is a linear identity. Inversion, partition normalization and source derivatives need the conditions above. To expand in momentum, apply them to each actual normalized difference quotient, using
\[
 (A_t^{-1}-A^{-1})/t=-A^{-1}[(A_t-A)/t]A_t^{-1}.
\]
A Taylor remainder of integrated absolute norm \(o(t^n)\) suffices to integrate an order-\(n\) expansion. The pinned fixed-spectrum heat coefficients grow as positive constants times \(X\) and \(X^2\) at large \(X\), so finite respective coefficients require finite first and second cutoff moments. These ultraviolet moments give no bound on soft inverse stiffness or determinant concentration. [Fixed-spectrum bounds and common cutoff][regge] · [Charged-resolution sign][charged]

The grounded site preparation sees eigenvalues \(1,19\) and has return \(P_{19}(\gamma)=145/162+(17/162)\cos(\gamma\log19)\). Both prescribed base weights \(W(\gamma)\) and \(W(\gamma)P_{19}(\gamma)\), on actual positive ordinates counted with multiplicity, have tail order \(\gamma^{-4}\). Indeed \(64/81\le P_{19}\le1\). The two sinc arguments differ by 16, which is not an integer multiple of \(\pi\), so the sum of their two periodic \(\sin^4\) numerators has a positive minimum. At large heights the corresponding denominators are comparable to \(\gamma^4\). The Riemann–von Mangoldt asymptotic gives order \(H\log H\) ordinates in \([H,2H]\), so both weights normalize and their \(\gamma^\beta\) moments are integrable exactly when \(\beta<3\). Thus for an illustrative unregularized branch with all \(d\) eigenvalues comparable at high ordinates to \(\gamma^{-\beta}\), \(\beta>0\), positive finite-height blocks, other weights bounded above and below, fixed source map and zero force, normalization requires \(q\beta<3\), and finite residue requires \((q+1)\beta<3\). In the pinned bare Regge trial, \(b\) instead grows like \(\gamma^2\) while the induced coefficient has a uniform lower bound from the square-completion estimate. Increasing the ordinate indefinitely in \(a=b+A_{\rm ind}(X)/(2\pi)\) cannot create soft stiffness even if \(X\) depends on height. These are conditional tests on an identified trial coefficient. The shell and zero data leave \(K_t,b_t\), physical source normalization and gravitational weight undetermined. [Grounded return and window][window] · [Harmonic and zero certificates][harmonics] · [Bare and induced coefficients][regge]

The fixed central-input Regge exclusion applies at each fixed height to averaged local heat coefficients using any common positive cutoff law under its hypotheses. A positive normalizable determinant tilt remains within this statement if both coefficients still use the tilted law and the same local formulas. A connected response or local coefficients derived from the full dynamical log partition have additional terms. The phase-integrated flux example likewise has a uniform prior and a sector-dependent Boltzmann factor. Its prescribed phase coupling and flux weights supply no gravitational block. [Central-input exclusion][regge] · [Phase-integrated flux free energy][flux]

## Scope against the original four questions

1. **Gauge and Higgs.** The result constrains common probability laws. Microscopic charged thresholds, higher-loop closure and Higgs calibration remain open.
2. **Chiral families.** The interacting four-dimensional chiral measure and unique three-family generation require their own derivation.
3. **Flavor and baryon stability.** Charged Yukawa and neutrino matrix elements, mixing and baryon-number selection remain open.
4. **Gravity and vacuum.** The calculation identifies finite-block normalization, visible spectral-tail and uniform limit obligations. The common microscopic action must furnish the block, force and regulator, the Lorentzian helicity-two and Ward identities, the physical \(G_N\), and the absolute vacuum energy and curved saddle. [Original four questions][four]

## Replay

Run the following command from this directory.

    python3 -B replay.py

The standard-library checker verifies exact examples of determinant reweighting, the noncommuting matrix gap, the force variance, the moving-tail counterexample, and logarithmic integral identities for three distributions in the two-coordinate trial. The written arguments give the general limits.

[regge]: https://github.com/the-omega-institute/trureturing-experiments/blob/4c266e926d0d54246296dd8eaa7aae0e52ff6aff/experiments/ch39-omega-research/standalone/ch39-regge-all-actual-zeros/README.md
[window]: https://github.com/the-omega-institute/trureturing-experiments/blob/31a3360bbac4e72767b4f10b344f66482c8b2904/experiments/ch39-omega-research/standalone/ch39-grounded-site-prime19-window/README.md
[harmonics]: https://github.com/the-omega-institute/trureturing-experiments/blob/9bd5bcfd6bb658fb7e0073b43ed64951e22b86bb/experiments/ch39-omega-research/standalone/ch39-grounded-return-smooth-hypercharge/README.md
[charged]: https://github.com/the-omega-institute/trureturing-experiments/blob/5e4ed143878eca989ef57b31f850d7e9e16f9584/experiments/ch39-omega-research/standalone/ch39-common-charged-resolution/README.md
[flux]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-flux-origin-integral.md
[four]: https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
