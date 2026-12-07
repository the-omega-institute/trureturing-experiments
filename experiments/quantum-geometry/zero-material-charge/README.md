# Exact zero-charge reduction of the gravitating material reference

On a periodic slab the positive-pressure material action has a scalar description at zero material relabeling charge. The reduced scalar is a global velocity potential, with fixed total particle number and with a constant shift identified. The equivalence preserves the stress tensor and the Cauchy symplectic form before imposing the same spacetime gauge quotient on both descriptions. [Research issue #1852](https://github.com/the-omega-institute/trureturing-experiments/issues/1852)

## All relabeling charges detect exactness

Let \(M=I\times\mathbb T^3\) and assume the smooth material chart \(Z|_{\Sigma_t}\) is an orientation-preserving diffeomorphism onto the material torus with fixed positive volume form \(\omega\). Assume \(J=nU\) is future timelike, \(n>0\), the acoustic equation of state is \(\rho(n)=Cn^{1+w}\) with \(C>0,\ 0<w<1\), and \(h=\rho'(n)\). Set \(\alpha=hU^\flat\). On a Cauchy torus the number volume form is \(Z^*\omega=\mathcal D\,d^3x\). The canonical identity \(\Pi_A\partial_i Z^A=-\mathcal D\alpha_i\) gives, for each \(\mathcal L_\eta\omega=0\),
\[
 Q_\eta=-\int_{\mathbb T^3_{\mathrm{mat}}} \beta(\eta)\,\omega,qquad
 \beta=(Z|_{\Sigma_t}^{-1})^*(\alpha|_{\Sigma_t}).
\]
This formula applies with dynamical metric, and uses any Cauchy lapse and shift. The charges are conserved on shell by the material symmetry. [Variational pressure reference](https://github.com/the-omega-institute/trureturing-experiments/tree/019029860e400d18ae8fbcc5d50592b11d6d9632/experiments/quantum-geometry/material-action)

For any auxiliary flat material metric let \(d^3y\) be its coordinate volume and write \(\omega=a(y)d^3y\). Hodge decomposition of \(\beta\) gives \(\beta=d\varphi_{\mathrm{mat}}+\beta_\perp\) with \(\operatorname{div}(\beta_\perp^\sharp)=0\). The remainder includes the harmonic component. The admissible vector \(\eta=a^{-1}\beta_\perp^\sharp\) makes the pairing equal to \(-\|\beta_\perp\|_{L^2(d^3y)}^2\) by integration by parts. Thus all charges vanish exactly when \(\beta\) is exact. Conversely exactness pairs to zero with every volume-preserving vector field. In particular, a closed one-form with a nonzero period has nonzero charge against some allowed generator.

The Euler equation gives \(\iota_U d\alpha=0\). The two-form \(d\alpha\) is Lie transported by \(U\). On the zero-charge initial slice its pullback vanishes by spatial exactness. Its contractions with \(U\) also vanish, so the entire two-form vanishes there, and transport makes it vanish on the slab. Pull back by the flow to compare all slice periods, or use that the initial torus is a deformation retract of the slab. All periods of \(\alpha\) vanish. There is a real single-valued \(\phi\) with \(d\phi=\alpha\), unique up to a constant. The argument uses all relabeling charges, including those that pair with harmonic one-forms.

## The scalar pressure action and the number sector

For \(H=\sqrt{-g^{-1}(d\phi,d\phi)}>0\), define
\[
 n(H)=\left(\frac{H}{(1+w)C}\right)^{1/w},\qquad
 P(H)=w C\,n(H)^{1+w},\qquad
 S_\phi=\int_M P(H)\,d{\rm vol}_g .
\]
One has \(P'(H)=n(H)\), \(Hn-P=\rho\), and \(d\phi=HU^\flat\) determines \(U\) on the chosen future branch. The first variation at fixed metric is \(-\int n U^\mu\partial_\mu\delta\phi\,d{\rm vol}_g\), so its equation is number conservation. Metric variation gives \(T^{\mu\nu}=nH U^\mu U^\nu+P g^{\mu\nu}\), the same stress as in the parent action. The fluid equation follows from \(d(HU^\flat)=0\). These identities retain the original coupling to Einstein–æther and the mediators. [Schutz's velocity-potential action](https://doi.org/10.1103/PhysRevD.2.2762) · [Brown's gravitating variational principles](https://arxiv.org/abs/gr-qc/9407008)

A scalar solution lifts to the parent action on the same slab if it is on this timelike branch and its total number is \(\int_{\Sigma_t}\iota_{nU}{\rm vol}_g=\int\omega\). On an initial torus the two positive forms have the same total, so a degree-one initial diffeomorphism (Z_0) with \(Z_0^*\omega=\iota_{nU}{\rm vol}_g|_{\Sigma_0}\) exists by Moser's theorem. Advect (Z_0) along \(U\). Both number forms are closed and annihilate \(U\), hence their equality propagates. The resulting labels satisfy the parent equation, and the charge criterion gives zero charge. Two lifts of the same scalar class differ by one volume-preserving target diffeomorphism. Their initial chart composition preserves \(\omega\), and advection makes the same composition hold throughout the slab. [Moser's theorem on volume forms](https://doi.org/10.1090/S0002-9947-1965-0182927-5)

## Cauchy symplectic forms and acoustic speed

In canonical Cauchy data set \(\xi^i=\bigl((dZ|_\Sigma)^{-1}\bigr)^i{}_A\delta Z^A\). Then \(\delta\mathcal D=\partial_i(\mathcal D\xi^i)\). Along the zero-charge sector, with \(\alpha_i=\partial_i\phi\), the label one-form is
\[
 \Theta_Z=\int\Pi_A\delta Z^A\,d^3x
          =-\int\mathcal D\,\partial_i\phi\,\xi^i\,d^3x
          =\int\phi\,\delta\mathcal D\,d^3x.
\]
The scalar momentum is \(-\mathcal D\), giving \(\Theta_\phi=-\int\mathcal D\,\delta\phi\,d^3x\). The difference is \(\delta\int\phi\mathcal D\,d^3x\), so the two symplectic forms agree after pullback. A change of the constant in \(\phi\) adds only a term proportional to \(\delta\int\mathcal D\), which vanishes at fixed number. Every mean-zero density variation is attained by solving a divergence equation on the torus. Hence at fixed number the constant scalar direction is the entire radical of the matter symplectic form. The corresponding material radical is the relabeling direction, whose infinitesimal generators are exactly the variations preserving \(\mathcal D\) at fixed potential. Both matter actions have no derivatives of the metric, æther or mediator fields. Their contributions do not change the common gravitational and mediator canonical one-forms. Hence the comparison also holds on the common gravitational constraint surface and descends through its spacetime diffeomorphism quotient wherever the canonical reduction is defined.

The differential of \(n U^\mu\) with respect to \(\partial_\nu\phi\) at fixed metric is
\[
 A^{\mu\nu}=\frac{n}{H}\left(g^{\mu\nu}+(1-w^{-1})U^\mu U^\nu\right).
\]
In the fluid rest frame its characteristic speed is \(\sqrt w\). This gives a scalar acoustic mode on the nonlinear zero-charge reference branch and identifies precisely the matter degrees of freedom it retains. Material label strains that transform under a relabeling are removed by this reduction. A quantum state of the reduced coupled algebra and its allowed wavefront relation remain to be constructed. [Marked vorticity problem](https://github.com/the-omega-institute/trureturing-experiments/issues/1850)

## Replay

Run the standard-library script with Python 3.

    python3 -B ch39-zero-material-charge.py

It checks the pressure Legendre identities and acoustic speed on a rational equation of state, a closed constant momentum form with nonzero charge, and a normalized nonzero Fourier pairing of the two canonical descriptions.
