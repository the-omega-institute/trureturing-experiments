# Nonlinear stability from vacuum pairs and filtered light rays

Let \(Q\) be a real smooth compact spacetime potential on \(\mathbb R^{1+3}\) with a fixed finite interaction time band \([a,b]\). Let \(\beta(Q)\) be the exact vacuum pair-creation block of \(\partial_t^2-\Delta-Q\), with free states normalized as in the radiation scattering calculation. Let \(\mathcal L Q(y,\omega)=\int Q(t,y+t\omega)\,dt\) with angular probability measure. Define the combined data magnitude
\[
 D(Q)=\left(16\pi\|\beta(Q)\|_{\mathrm{HS}}^2+
       \pi^{-1}\big\||D_y|^{1/2}\mathcal LQ\big\|_2^2\right)^{1/2}.
\]
On any fixed \(H^\sigma(\mathbb R^{1+3})\) ball with \(\sigma>1/2\),
\[
 |D(Q)-\|Q\|_2|\le C\|Q\|_2^{\,2-1/(2\sigma)}.
\]
In particular, for sufficiently small \(L^2\) norm in that ball, \(\frac12\|Q\|_2\le D(Q)\le\frac32\|Q\|_2\). The same bounds apply to the potential \(Q=(\partial_t^2-\Delta)a/a\) of a positive compact conformal return. The first term of \(D(Q)^2\) is the exact outgoing vacuum particle number times \(16\pi\). The other term uses the filtered ray data of \(Q\). The estimate compares to the zero potential. [Vacuum scattering and number covariance](https://github.com/the-omega-institute/trureturing-experiments/blob/ff4ae06da9c2cccb24a121501a71d016e7884b9a/experiments/quantum-geometry/radiation-vacuum-nonlinear-return/README.md) · [Born Fourier norm](https://github.com/the-omega-institute/trureturing-experiments/pull/3402)

## Interaction evolution and the Born primitive

Write \(\Omega=|D_x|\) on \(L^2(\mathbb R^3)\). The coordinates \((\Omega^{1/2}\chi\pm i\Omega^{-1/2}\partial_t\chi)/\sqrt{2}\), after multiplication by \(e^{\pm it\Omega}\), give the usual two-component interaction evolution \(U'=G_QU\), \(U(a)=I\). In its upper row the diagonal generator is \(A=(i/2)e^{it\Omega}T_Qe^{-it\Omega}\), the off-diagonal generator is \(C=(i/2)e^{it\Omega}T_Qe^{it\Omega}\), and \(T_Q=\Omega^{-1/2}Q(t,\cdot)\Omega^{-1/2}\). The lower row is obtained by conjugation on the real field. Reflecting the Fourier momentum in the conjugate input identifies the off-diagonal block with the convention whose Born kernel uses the sum of the two spatial momenta. This unitary change preserves Hilbert–Schmidt norms.

The Sobolev inequality \(\|\Omega^{-1/2}f\|_3\le c\|f\|_2\) and Hölder's inequality give \(\|T_Q(t)\|_{\mathrm{op}}\le c^2\|Q(t)\|_3\). Set \(m=\int_a^b\|G_Q(t)\|_{\mathrm{op}}dt\). The spatial embedding and Cauchy–Schwarz in time give \(m\le C_{b-a}\|Q\|_{H^{1/2}(\mathbb R^{1+3})}\). The bounded evolution yields \(\sup_t\|U(t)\|_{\mathrm{op}}\le e^m\) and \(\sup_t\|U(t)-I\|_{\mathrm{op}}\le e^m-1\).

Let \(B\) denote the first Born derivative of the pair block in this interaction convention. The operator primitive \(J(t)=\int_a^t C(s)\,ds\) equals \(B(\boldsymbol 1_{[a,t]}Q)\), with the same momentum identification. This equality holds first in matrix elements on test momenta away from zero, by the Duhamel kernel formula, and extends by boundedness. The Born Fourier norm applies to real \(L^2\) potentials by continuity. Hence
\[
 \sup_t\|J(t)\|_{\mathrm{HS}}\le d,\qquad d=\frac{\|Q\|_2}{4\sqrt\pi}.
\]
Continuity of time truncation in \(L^2\) also makes \(J\) Hilbert–Schmidt continuous. Its strong operator derivative is \(C(t)\). The instantaneous block \(C(t)\) enters the proof as a bounded operator.

## The nonlinear remainder in the pair block

Let \(\widetilde\alpha(t)\) be the lower diagonal block of \(U\), and let \(\beta(t)\) be its upper off-diagonal block. Then
\[
 \beta(t)=F(t)+\int_a^t A(s)\beta(s)\,ds,\qquad
 F(t)=\int_a^t C(s)\widetilde\alpha(s)\,ds.
\]
The product rule in the strong operator topology gives
\[
 F(t)=J(t)\widetilde\alpha(t)-\int_a^t J(s)\widetilde\alpha'(s)\,ds .
\]
To justify the right side in Hilbert–Schmidt norm, the generators and their adjoints are strongly continuous on the fixed strip. The integral evolution has the same strong continuity for the blocks, adjoints and derivative blocks. Products of \(J(s)\) with these uniformly bounded families are Hilbert–Schmidt continuous, by finite-rank approximation of \(J(s)\) and strong continuity of their adjoints. The operator evolution gives \(\|\widetilde\alpha'(s)\|_{\mathrm{op}}\le e^m\|G_Q(s)\|_{\mathrm{op}}\). Thus \(\sup_t\|F(t)\|_{\mathrm{HS}}\le d e^m(1+m)\). Solve the displayed Volterra equation in the Hilbert–Schmidt ideal using \(\|A\beta\|_{\mathrm{HS}}\le\|A\|_{\mathrm{op}}\|\beta\|_{\mathrm{HS}}\). Uniqueness in the bounded-operator equation identifies this solution with the exact pair block and gives \(\sup_t\|\beta(t)\|_{\mathrm{HS}}\le d e^{2m}(1+m)\).

At the outgoing endpoint \(J(b)=BQ\). Subtracting it yields
\[
 \beta(Q)-BQ=J(b)\big(\widetilde\alpha(b)-I\big)
       -\int_a^b J(s)\widetilde\alpha'(s)\,ds
       +\int_a^b A(s)\beta(s)\,ds .
\]
The three bounds give \(\|\beta(Q)-BQ\|_{\mathrm{HS}}\le d\,m e^{2m}(3+m)\). The Born norm identity and the reverse triangle inequality on the pair of data spaces give \(|D(Q)-\|Q\|_2|\le4\sqrt\pi\|\beta(Q)-BQ\|_{\mathrm{HS}}\). On the indicated \(H^\sigma\) ball, interpolation bounds \(m\) by a constant times \(\|Q\|_2^{1-1/(2\sigma)}\), proving the result.

## Replay

The companion checks the primitive, the exact scattering block and the remainder bound on a two-mode time-strip fixture with rotating frequency phases. It compares the exact constant-generator evolution in the original coordinates with the elementary first Born integral at four amplitudes. The continuum argument uses the Born norm for time truncations and the ideal estimate above.

    python3 ch39-radiation-nonlinear-cone-stability.py
