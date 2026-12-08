# A discarded mediator pair in the marked density bracket

A sharp Fourier cutoff of the actual marked pressure density has a nonzero residual in the second nonlinear commutation identity. A single discarded transverse mediator pair accounts for it on explicit data. This calculation uses the original Taylor rows restricted to the cutoff. [Research issue #2034](https://github.com/the-omega-institute/trureturing-experiments/issues/2034) · [Discarded-pair identity](https://github.com/the-omega-institute/trureturing-experiments/pull/2033)

## The quadratic mediator density

At one slice of the aligned expanding comoving radiation background, take scale \(\ell>0\), \(K_{ij}=h\gamma_{ij}\) with \(h>0\), and one modified polar covector mediator of mass \(M>0\) and speed \(c_X>0\). Write \(\beta\) for its acceleration coupling in the convention \(\beta M_P\sqrt{c_{14}}\,X^\mu u^\rho\nabla_\rho u_\mu\). Consider variations with only the transverse covector \(b_y=b(x)\) and its canonical momentum density \(p_b^y=p(x)\) excited. Hold the metric and all other canonical variables at their background values.

The electric, curl and divergence terms vanish on the background. Their linearizations are mediator-only. The transverse choice has zero linear divergence and curl with component \(\partial_x b\). The affine coupling shifts the æther momentum. At fixed zero æther momentum, the æther Legendre square contributes \(\ell\beta^2 b^2/2\) to the quadratic Hamiltonian density. In detail, the æther velocity in this direction has quadratic coefficient \(\ell M_P^2c_{14}\) and affine coefficient \(\ell\beta M_P\sqrt{c_{14}}\,b\). The mediator momentum is \(p=\ell V_{b,y}\). The resulting quadratic density is
\[
\mathcal H_{2,X}
=\frac12\left(\frac{p^2}{\ell}+\frac{c_X^2(\partial_x b)^2}{\ell}
+\ell(M^2+\beta^2)b^2\right).
\]
The shift density from the mediator starts at second perturbative order because its background covector and canonical momentum both vanish. Thus the squared other-field momentum norm in the pressure energy starts at fourth order on these data. The pressure density equation gives a quadratic density coefficient \(-\mathcal H_{2,X}/h_D\), where \(h_D>0\) is the background derivative of material energy with respect to \(D\). The linear normalization of the density row is \(\kappa=-2h/h_D\). For a test \(e_i\), its normalized quadratic row on the mediator sector is therefore
\[
F_i=\frac{1}{4h}\int_\Sigma e_i
\left(\frac{p^2}{\ell}+\frac{c_X^2(\partial_x b)^2}{\ell}
+\ell(M^2+\beta^2)b^2\right).
\]
The linear density row has zero mediator derivative. The adapted linear canonical change thus fixes these mediator pairs and preserves Fourier supports in the other fields. [Regular ADM chart](https://github.com/the-omega-institute/trureturing-experiments/pull/2027) · [Modified mediator action](https://github.com/the-omega-institute/trureturing-experiments/pull/1702) · [Linear pairing normalization](https://github.com/the-omega-institute/trureturing-experiments/pull/2031)

## Fourier selection

Use an \(x\) circle of period \(2\pi\) and denote the coordinate volume of the torus by \(V\). Let \(e_j=(2/V)^{1/2}\cos(jx)\) for \(j>0\). Keep every Fourier canonical pair with integer wave-vector length at most \(K\), where \(K\ge4\). Test \(F_1,F_2\) at retained data \(b=B_0 e_K,\ p=\Pi_0 e_{K-1}\), with \(B_0,\Pi_0\) nonzero. The mass and gradient terms in \(F_1\) have a derivative in the discarded coordinate \(b_{K+1}\). The kinetic term in \(F_2\) has a derivative in its conjugate \(p_{K+1}\). They share this frequency because \(1+K=2+(K-1)\).

The reverse pairing has none. The momentum derivative of \(F_1\) has frequencies \(K\) and \(K-2\), both retained. The coordinate derivative of \(F_2\) can reach \(K+2\), which cannot pair with a momentum derivative of \(F_1\). The data and tests are independent of the other coordinates, and the same-polarization sine variations vanish by parity. At the background the other mediator polarizations have diagonal kinetic and mass forms. Curl and divergence are diagonal in longitudinal and transverse components for these wave vectors.

For the other canonical fields, any mixed quadratic derivative with one mediator leg comes from the acceleration interaction or its Legendre square. Its mediator leg is \(b\). The linear mediator kinetic, curl and divergence forms are independent of other fields. The lapse divergence contributes no quadratic mixed term involving \(p\), since the reconstructed normal mediator component is quadratic in tilt and mediator. Terms from the density root use the linear scalar and momentum densities, which have zero mediator differential. It follows that other-field mixed derivatives at the specified data are supported only at sums and differences of the test frequency with \(K\). The two discarded supports there are \(K+1\) and \(K+2\), respectively. They cannot make a discarded canonical pairing even after the adapted linear change.

For the one shared omitted pair,
\[
\int e_1e_Ke_{K+1}=\int e_2e_{K-1}e_{K+1}=\frac{1}{\sqrt{2V}},
\qquad
\int e_1 e_K'e_{K+1}'=\frac{K(K+1)}{\sqrt{2V}}.
\]
Hence at these data the actual discarded bracket equals
\[
\{F_1,F_2\}_{\rm discarded}
=\frac{B_0\Pi_0}{8h^2V}
  \left(M^2+\beta^2+\frac{c_X^2K(K+1)}{\ell^2}\right).
\]
The retained bracket with the true restricted cubic terms has the opposite residual in the order-\(s^2\) identity, because the full bracket vanishes and the linear trace derivatives survive restriction. The corresponding Weyl commutator coefficient on the finite-mode Schwartz core is \(i\hbar\) times the Weyl operator of this residual symbol. Evaluation at the displayed data shows the symbol is nonzero. Any correction preserving these quadratic rows must compensate this missing contribution at the next degree. The test varies with the cutoff and establishes a failure of this finite restriction. The continuum nonlinear representation remains open. [Weyl order and the retained cubic terms](https://github.com/the-omega-institute/trureturing-experiments/pull/2033)

## Replay

    python3 -B ch39-mediator-cutoff-density.py

The exact rational replay uses coordinate volume two, so the normalized positive cosine modes have unit amplitude. It checks every candidate discarded overlap in several sharp cutoffs and compares the accumulated canonical bracket to the closed expression.
