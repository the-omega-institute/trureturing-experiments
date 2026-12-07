# Local transport between calibrated clock windows

On the marked axial Fourier ray, two clock windows can be transported to a common strain readout by a second-order spatial differential operator and a vorticity correction. Second order is minimal among translation-invariant differential combinations that retain strain when the gravitational shift moments differ. The corrected pair admits one positive quasifree representation and one mixed Wick density for all the transported windows. Nonnegative spatial smearings give self-adjoint observables, and their Fourier cutoffs converge in strong resolvent sense. [Research issue #1901](https://github.com/the-omega-institute/trureturing-experiments/issues/1901) · [Two-clock shear and variance obstruction](https://github.com/the-omega-institute/trureturing-experiments/tree/75af448cee6c79ef9d7a2a3fb2f865ab0d9db03f/experiments/quantum-geometry/two-clock-wick)

## A local linear readout

Keep the expanding aligned \(c_{13}=0\) marked reference with positive pressure, one axial Fourier ray and one transverse polarization. Use the clock calibration of the two-window calculation, so both real phases of each nonzero mode satisfy \([A_i,V]=-i n^2/D_0\), where \(A_i\) is the strain at window \(i\) and \(V\) is the static vorticity. Take a fixed reference window \(*\). Let \(C_i,K_i\) be the differences from its mean accumulated material shear and gravitational shift correction, as in the two-clock calculation. On each mode,
\[
 A_i=A_*-D_0(C_i+K_i/n^2)V .
\]
This identity follows from the conserved momentum of the axial transverse pair. The zero mode is omitted throughout.

Put \(P=-\partial_x^2\) on the projected material circle. For every window define
\[
 B_i=P A_i+D_0(C_iP+K_i)V .
\]
Then \(B_i=P A_*\) on the full smooth projected linear algebra. The coefficients depend on calibrated window moments of the same background. The operators acting in the remaining spatial coordinate are differential. For the undifferentiated strain, the \(K_i\) term requires an inverse Laplacian when \(K_i\ne0\).

For minimality let the matched readouts take the form \(P_iA_i+R_iV\), with constant-coefficient differential operators \(P_i,R_i\). Their symbols are polynomials in \(in\). Equality for two windows implies \(P_1=P_2=P_{\rm m}\), because \(A_*\) has nonzero bracket with \(V\) at every nonzero mode. Equating the vorticity coefficients gives the polynomial identity
\[
 n^2\bigl(R_1(n)-R_2(n)-D_0(C_1-C_2)P_{\rm m}(n)\bigr)
 =D_0(K_1-K_2)P_{\rm m}(n) .
\]
It holds as an identity because it holds at infinitely many integers. When \(K_1\ne K_2\) and \(P_{\rm m}\ne0\), \(n^2\) divides \(P_{\rm m}\). The second-order operator \(P\) therefore has the least possible order. When \(K_1=K_2\), a zeroth-order vorticity correction suffices. A zero strain coefficient gives a pure vorticity readout.

## The transported Wick density

Keep the original vorticity \(V\) and write \(B=P A_*\). The normalized commutator in each real mode is \([B,V]=-i n^4/D_0\). Choose the centered Gaussian with covariance \(n^4/(2D_0)\) on each diagonal entry and zero symmetric cross covariance. As before, the polynomially controlled canonical modes split from the full smooth marked Cauchy algebra, and a quasifree state of their symplectic complement extends the Gaussian.

Let \(D=-i\partial_x\). Pairing \(B,V\) gives the annihilation field with Fourier coefficients \(D_0^{-1/2}n^2a_n\). For each smooth real spatial test \(f\), the two Wick squares with equal weights cancel their pair creation and annihilation contributions. The exact cutoff on the common Fock factor, extended by identities on other degrees of freedom, is
\[
 \mathsf Q_N(f)=\frac{2}{D_0}\,d\Gamma(P_N D^2 M_f D^2 P_N).
\]
On smooth finite-particle vectors this converges to the untruncated differential expression in every fixed particle sector, because the Fourier projections converge in every Sobolev norm of a smooth vector. Any transported window gives the same pair and hence the same operator there. The construction changes the strain readout by spatial differentiation. The earlier joint variance obstruction applies to the original two strains.

## Positive tests and spectral locality

For \(f\ge0\), put \(a=\sqrt f\). On full \(L^2(\mathbb T)\), the densely defined operator \(T_0=aD^2\) on smooth functions is closable. Its adjoint domain contains functions supported on \(f=0\), where \(a\) kills them, and smooth functions compactly supported in \(f>0\), where \(a\) is smooth. Their direct sum is dense. Write \(T\) for the closure. The form \(\|Tu\|^2\) gives the Friedrichs realization \(L_f\) of \(D^2M_fD^2\), and constants are in its kernel.

On the mean-zero space the cutoff form is \(q_N[u]=\|TP_Nu\|^2\). If \(u_N\rightharpoonup u\) and a subsequence has bounded cutoff energy, then \(P_Nu_N\rightharpoonup u\). A further subsequence of \(TP_Nu_N\) converges weakly. The graph of the closed linear operator \(T\) is a closed linear subspace of the direct sum Hilbert space, hence weakly closed. The weak limit of the derivative part is therefore \(Tu\). This proves the lower-limit inequality by lower semicontinuity. Smooth vectors approximate every form vector in graph norm, and for each fixed smooth vector \(P_N\) converges in \(H^2\). A diagonal recovery sequence proves the upper-limit condition. These two conditions give strong resolvent convergence by the Mosco form theorem. The unitary groups and fixed symmetric tensor powers give the strong resolvent limit on Fock space, \((2/D_0)d\Gamma(L_f|_{H_0})\). [Mosco and resolvent convergence](https://doi.org/10.4310/CAG.2003.v11.n4.a1)

For an open neighborhood \(U\) of the closed support of \(f\), take a smooth \(\chi\) supported in \(U\) and equal to one near that support. On smooth functions \(T_0(\chi u)=T_0u\) and approximation in graph norm gives the same identity on the form domain. The remainder \((1_U-\chi)u\) is supported away from \(\operatorname{supp} f\). Mollifying it with sufficiently small kernels shows it is in the kernel of \(T\). Thus \(1_U\) reduces the form, and its complement has zero operator. Apply this to disjoint neighborhoods for two disjoint supports. The full-space spectral measures commute. Constants give a common reducing mean-zero subspace, and second quantization of the commuting groups preserves the spectral commutation. This is locality on the projected circle. Unprojected spacetime observables and their interactions remain open.

## Replay

The standard-library replay verifies the clock transport, bracket normalization and differential support products with exact rational mode and lattice data.

~~~sh
python3 -B ch39-clock-differential-dressing.py
~~~
